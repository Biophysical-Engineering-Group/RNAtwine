use super::*;
use crate::io::elastic_build::CrossoverRestSource;

/// The shipped `configs/adopted.toml`.
const ADOPTED: &str = r#"
[run]
designs = "/somewhere/designs.py"
out     = "runs/adopted"
trials  = 1
workers = 1

[flags]
kl_register       = true
kl_fixture        = true
kl_release_flank  = true
kl_bend_balance   = true
kl_bend_balance_k = 8.0e4

kl_template_source = "motif"
kl_weld_motif      = true
kl_bkl_motif       = true
twist_axis         = "one_turn"
kl_cage_ramp       = true

curl_term        = true
curl_scale       = 0.0159
propeller_term   = true
propeller_scale  = 0.15
k_diagonal_bend  = 8065.0
k_stack_scale    = 4.0

[constants]
"solve.curl.MIN_AXIS_BP" = 8
"#;

#[test]
fn the_adopted_config_parses_to_the_adopted_effective_values() {
    let c = Config::from_toml(ADOPTED).expect("adopted.toml parses");
    assert_eq!(c.flags, Flags::adopted(), "the embedded copy has drifted from Flags::adopted()");
    assert_eq!(c.flags.curl_scale, 0.0159);
    assert_eq!(c.flags.propeller_scale, 0.15);
    assert_eq!(c.flags.k_diagonal_bend, Some(8065.0));
    assert!((c.flags.k_stack_scale - 4.0).abs() < 1e-15);
    // The 4M ceiling (step K; the shape stop ends most solves well before it).
    assert_eq!(c.flags.plain_maxiter, 4_000_000);
    assert_eq!(c.run.trials, Some(1));
}

#[test]
fn an_out_of_scope_flag_is_a_hard_error_and_not_a_silent_no_op() {
    let e = Config::from_toml("[flags]\ndovetail_braces = true\n").unwrap_err();
    let m = e.to_string();
    assert!(m.contains("dovetail_braces"), "{m}");
    assert!(m.contains("OUT OF SCOPE"), "{m}");
    // A config that names an out-of-scope flag at all, even set to false, is
    // rejected: accepting the false-valued form would make the schema asymmetric.
    assert!(Config::from_toml("[flags]\nkl_seam = false\n").is_err());
}

#[test]
fn every_out_of_scope_flag_is_rejected_by_name() {
    for f in OUT_OF_SCOPE_FLAGS {
        let toml = format!("[flags]\n{f} = false\n");
        let e = Config::from_toml(&toml).unwrap_err().to_string();
        assert!(e.contains(f), "flag {f} was not rejected by name: {e}");
    }
    assert_eq!(OUT_OF_SCOPE_FLAGS.len(), 45, "the out-of-scope contract counts 45");
}

#[test]
fn a_removed_flag_loads_at_its_fixed_value_and_is_refused_at_any_other() {
    // Every run saved before the removal records each removed flag at the value the code now
    // always uses, so that value loads, and is ignored.
    for (name, fixed) in REMOVED_FLAGS {
        let line = match fixed {
            Fixed::Absent => continue,
            f => format!("[flags]\n{name} = {f}\n"),
        };
        let c = Config::from_toml(&line).unwrap_or_else(|e| panic!("{line}: {e}"));
        assert_eq!(c.flags, Flags::adopted(), "{line}");
    }
    // Any other value names the flag and the value the code runs at.
    for line in [
        "[flags]\ncoax_chain = true\n",
        "[flags]\nmin_bp = 7\n",
        "[flags]\nk_rep = 6000.5\n",
        "[flags]\nstack_fit = \"grid\"\n",
        "[flags]\nkl_half_k = 1.0\n",
        "[flags]\nreference_dat = \"a.dat\"\n",
    ] {
        let e = Config::from_toml(line).unwrap_err().to_string();
        let name = line.trim_start_matches("[flags]\n").split(' ').next().expect("a key");
        assert!(e.contains(name) && e.contains("was removed"), "{line}: {e}");
    }
    // An integer reads as the number it states.
    assert!(Config::from_toml("[flags]\nk_rep = 6000\n").is_ok());
    // `kl_bkl_motif = false` was required beside any template but the motif's, and still loads
    // there; under the motif it names a branch that is gone.
    let c = Config::from_toml(
        "[flags]\nkl_template_source = \"coarse\"\nkl_weld_motif = false\nkl_bkl_motif = false\n",
    )
    .expect("coarse with the bKL off");
    assert_eq!(c.flags.kl_template_source.as_str(), "coarse");
    let e = Config::from_toml("[flags]\nkl_bkl_motif = false\n").unwrap_err().to_string();
    assert!(e.contains("kl_bkl_motif"), "{e}");
}

#[test]
fn a_written_table_names_no_removed_flag() {
    let t = Flags::adopted().to_toml_table();
    // every flag, the default-valued ones included
    assert_eq!(t.len(), FLAGS.len());
    for (name, _) in REMOVED_FLAGS {
        assert!(!t.contains_key(name), "{name} is written");
        assert!(flag_spec(name).is_none(), "{name} is still a flag");
    }
}

#[test]
fn the_kl_stem_k_constant_is_routed_onto_the_flag() {
    // `[constants]` overrides for the kissing-loop stem brace stiffness are
    // routed onto the `kl_stem_k` flag, which `build_solve_model` honours.
    let c = Config::from_toml("[constants]\n\"model.kissing_loop.KL_STEM_K\" = 3.0e3\n")
        .expect("the approved 3.0e3 must load");
    assert_eq!(c.flags.kl_stem_k, Some(3.0e3));
    // Two spellings of one setting that disagree is a config error, not
    // something to resolve by precedence.
    let e = Config::from_toml(
        "[flags]\nkl_stem_k = 5.0e4\n\
             [constants]\n\"model.kissing_loop.KL_STEM_K\" = 3.0e3\n",
    )
    .unwrap_err()
    .to_string();
    assert!(e.contains("disagree"), "{e}");
    // Agreeing spellings are fine.
    assert!(Config::from_toml(
        "[flags]\nkl_stem_k = 3.0e3\n\
             [constants]\n\"model.kissing_loop.KL_STEM_K\" = 3.0e3\n",
    )
    .is_ok());
}

#[test]
fn an_unknown_section_or_key_is_a_typo_and_raises() {
    assert!(Config::from_toml("[flagz]\n").is_err());
    assert!(Config::from_toml("[flags]\nkl_registr = true\n").is_err());
}

#[test]
fn a_constant_that_agrees_passes_and_one_that_would_change_behaviour_raises() {
    assert!(Config::from_toml("[constants]\n\"solve.curl.MIN_AXIS_BP\" = 8\n").is_ok());
    let e = Config::from_toml("[constants]\n\"solve.curl.MIN_AXIS_BP\" = 12\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("silently not take effect"), "{e}");
    assert!(Config::from_toml("[constants]\n\"solve.curl.NO_SUCH\" = 1\n").is_err());
}

#[test]
fn the_in_scope_flag_count_matches_the_contract() {
    // 47 flags in scope (41, the four R14 ones and the two of the clasps' closing order) and
    // 45 names refused as out of scope; the removed flags are fixed values, not flags, and no
    // name is in two of the four tables.
    assert_eq!(FLAGS.len() + OUT_OF_SCOPE_FLAGS.len(), 92);
    assert_eq!(REMOVED_FLAGS.len(), 92);
    let mut seen = std::collections::BTreeSet::new();
    let names = FLAGS
        .iter()
        .map(|s| s.name)
        .chain(OUT_OF_SCOPE_FLAGS)
        .chain(REMOVED_FLAGS.iter().map(|(n, _)| *n))
        .chain(RETIRED_FLAGS.iter().map(|(n, _)| *n));
    for n in names {
        assert!(seen.insert(n), "{n} is named twice");
    }
}

/// Every field of `Flags` and its rendered value, read off the derived `Debug`.
///
/// No `Flags` field is itself a struct with named fields, so the top-level
/// `name: value` pairs are exactly the field set. This is the only field
/// enumeration Rust offers without a macro, and the alternative — a
/// hand-written list of 47 names — is the restatement [`FLAGS`] exists to
/// remove. The parse is checked below, so a change to `Debug`'s format fails
/// loudly rather than returning a short map that satisfies every assertion
/// built on it.
fn field_map(f: &Flags) -> BTreeMap<String, String> {
    let s = format!("{f:?}");
    let body = s
        .strip_prefix("Flags { ")
        .and_then(|b| b.strip_suffix(" }"))
        .expect("the derived Debug for Flags renders as `Flags { name: value, ... }`");
    let m: BTreeMap<String, String> = body
        .split(", ")
        .map(|part| {
            let (k, v) = part.split_once(": ").expect("a Debug field renders as `name: value`");
            (k.to_string(), v.to_string())
        })
        .collect();
    assert!(m.contains_key("curl_scale"), "the Debug parse of Flags produced {m:?}");
    m
}

#[test]
fn no_field_of_flags_is_missing_from_the_table() {
    // THE payoff of the one table. A field added to `Flags` and forgotten in
    // `FLAGS` does not parse, does not serialise, and is invisible to the
    // panel — so a saved run reloads it at its default and the run's recorded
    // physics is not the physics it was solved under. Before the table that
    // could happen in any one of four places independently.
    let fields = field_map(&Flags::default());
    for f in fields.keys() {
        assert!(
            flag_spec(f).is_some(),
            "Flags field {f:?} has no FLAGS entry, so it does not parse, does not serialize, \
             and a saved run reloads it at its default"
        );
    }
    for s in FLAGS {
        assert!(
            fields.contains_key(s.name),
            "FLAGS names {:?}, which is not a field of Flags",
            s.name
        );
    }
    assert_eq!(
        FLAGS.len(),
        fields.len(),
        "FLAGS has {} entries against {} fields",
        FLAGS.len(),
        fields.len()
    );
    assert_eq!(fields.len(), 47, "the in-scope flag count moved");
}

#[test]
fn every_table_entry_reads_and_writes_the_field_its_name_points_at() {
    // Catches the copy-paste the seven hand-written sites invited: a `set`
    // that assigns the neighbouring field silently parses one flag into
    // another, and a `get` that reads the wrong one hides it again.
    let base = Flags::default();
    let before = field_map(&base);
    for s in FLAGS {
        let mut f = base.clone();
        let moved = match (s.get)(&base) {
            FlagValue::Bool(b) => FlagValue::Bool(!b),
            FlagValue::Float(x) => FlagValue::Float(x + 1.25),
            FlagValue::OptFloat(x) => FlagValue::OptFloat(x.map_or(Some(1.25), |_| None)),
            FlagValue::Uint(n) => FlagValue::Uint(n + 1),
            FlagValue::Text(t) if s.name == "kl_template_source" => {
                assert_ne!(t, "deposited");
                FlagValue::Text("deposited".to_string())
            }
            FlagValue::Text(t) if s.name == "twist_axis" => {
                assert_ne!(t, "midpoint");
                FlagValue::Text("midpoint".to_string())
            }
            FlagValue::Text(t) if s.name == "crossover_rest_source" => {
                assert_ne!(t, "inferred");
                FlagValue::Text("inferred".to_string())
            }
            FlagValue::Text(t) if s.name == "crossover_unit" => {
                assert_ne!(t, "rotate");
                FlagValue::Text("rotate".to_string())
            }
            FlagValue::Text(t) if s.name == "assembly_junction_states" => {
                assert_ne!(t, "off");
                FlagValue::Text("off".to_string())
            }
            FlagValue::Text(t) if s.name == "clasp_isomer_other" => {
                assert_eq!(t, "", "every clasp closes as drawn by default");
                FlagValue::Text("1".to_string())
            }
            FlagValue::Text(t) if s.name == "kl_close_order" => {
                assert_eq!(t, "together", "clasps close together by default");
                FlagValue::Text("driver_first".to_string())
            }
            FlagValue::Text(t) if s.name == "kl_close_keys" => {
                assert_eq!(t, "", "no order is named by default");
                FlagValue::Text("1,2".to_string())
            }
            FlagValue::Text(t) if s.name == "kl_family" => {
                assert_eq!(t, "", "no family is declared by default");
                FlagValue::Text("1:aKL".to_string())
            }
            FlagValue::Text(t) => FlagValue::Text(t),
            FlagValue::OptText(_) => FlagValue::OptText(Some("sibling.dat".to_string())),
        };
        (s.set)(&mut f, moved.clone()).unwrap_or_else(|e| panic!("{}: {e}", s.name));
        assert_eq!((s.get)(&f), moved, "{}: get does not read back what set wrote", s.name);
        let changed: Vec<&str> =
            before.keys().filter(|k| before[*k] != field_map(&f)[*k]).map(String::as_str).collect();
        assert_eq!(changed, vec![s.name], "{}: set moved {changed:?}", s.name);
    }
}

#[test]
fn flags_round_trip_through_the_real_reader() {
    // The run file records config as TOML and reloads it through `from_toml`,
    // so a reloaded run has exactly the physics it was solved under.
    for f in [Flags::default(), Flags::adopted()] {
        let back = Flags::from_toml(&f.to_toml_table()).expect("re-parses");
        assert_eq!(f, back, "a flag did not survive the round trip");
    }
}

#[test]
fn a_none_valued_flag_round_trips_as_none_not_as_a_number() {
    // `k_diagonal_bend: None` and `Some(8065.0)` are different physics: `None`
    // leaves the builder's emitted value alone, `Some` rescales it.
    let f = Flags { k_diagonal_bend: None, kl_stem_k: None, ..Flags::adopted() };
    let back = Flags::from_toml(&f.to_toml_table()).expect("re-parses");
    assert_eq!(back.k_diagonal_bend, None);
    assert_eq!(back.kl_stem_k, None);
}

#[test]
fn every_in_scope_flag_appears_in_the_rendered_table() {
    // A field added to `Flags` but forgotten in `to_toml_table` would make
    // saved runs silently drop it.
    let t = Flags::adopted().to_toml_table();
    assert_eq!(t.len(), 47, "rendered {} keys; all 47 flags render unconditionally", t.len());
}

#[test]
fn the_weld_cage_flag_is_refused_without_the_motif_and_with_formed_rests() {
    // The weld cage is on by default, so a config that departs from the motif
    // template trips the check without ever writing kl_weld_motif. Refused, and
    // the message says what to write.
    for tpl in ["coarse", "deposited", "deposited+intra", "coarse+intra"] {
        let e = Config::from_toml(&format!("[flags]\nkl_template_source = \"{tpl}\"\n"))
            .unwrap_err()
            .to_string();
        assert!(e.contains("kl_weld_motif") && e.contains("motif"), "{tpl}: {e}");
        assert!(e.contains("kl_weld_motif = false"), "{tpl}: the fix is not named: {e}");
        // With the weld off, every other template loads; key order cannot matter.
        for text in [
            format!("[flags]\nkl_weld_motif = false\nkl_template_source = \"{tpl}\"\n"),
            format!("[flags]\nkl_template_source = \"{tpl}\"\nkl_weld_motif = false\n"),
        ] {
            let c = Config::from_toml(&text).expect("template + weld off loads");
            assert!(!c.flags.kl_weld_motif);
            assert_eq!(c.flags.kl_template_source.as_str(), tpl);
        }
    }
    // Two sources of weld rests never both win: kl_formed_rest alone trips the
    // default weld, with the same fix named.
    let e = Config::from_toml("[flags]\nkl_formed_rest = true\n").unwrap_err().to_string();
    assert!(e.contains("kl_formed_rest") && e.contains("kl_weld_motif = false"), "{e}");
    let e = Config::from_toml(
        "[flags]\nkl_template_source = \"motif\"\nkl_weld_motif = true\nkl_formed_rest = true\n",
    )
    .unwrap_err()
    .to_string();
    assert!(e.contains("kl_formed_rest"), "{e}");
    // Formed rests with the weld off load, under the motif template or not.
    let c = Config::from_toml("[flags]\nkl_formed_rest = true\nkl_weld_motif = false\n")
        .expect("formed rests + weld off");
    assert!(c.flags.kl_formed_rest && !c.flags.kl_weld_motif);
    assert_eq!(c.flags.kl_template_source.as_str(), "motif");
    // The defaults and the adopted set are consistent.
    assert!(Config::from_toml("[flags]\nkl_weld_motif = true\n").is_ok());
    assert!(Flags::default().check_combinations().is_ok());
    assert!(Flags::adopted().check_combinations().is_ok());
}

#[test]
fn the_domain_bend_drive_ships_on() {
    let c = Config::from_toml("[flags]\ndom_bend = true\n").expect("dom_bend alone");
    assert!(c.flags.dom_bend);
    assert!(Flags::default().dom_bend);
    assert!(Flags::adopted().dom_bend);
}

#[test]
fn the_defaults_are_the_motif_with_its_weld_and_the_one_turn_observable() {
    let d = Flags::default();
    assert_eq!(d.kl_template_source, crate::model::build::TemplateChoice::Motif);
    assert!(d.kl_weld_motif);
    assert_eq!(d.twist_axis, crate::solve::twist::TwistAxis::OneTurn);
    assert!(!d.kl_formed_rest);
    // The shipped adopted.toml writes these explicitly, to the same values.
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/adopted.toml");
    // Assert on the parsed values, not the text: the app's writer re-emits this
    // file with its own key spacing, and the physics is what must not drift.
    let flags = Config::load(path).expect("loads").flags;
    assert_eq!(
        flags.kl_template_source,
        crate::model::build::TemplateChoice::Motif,
        "adopted.toml must select the motif"
    );
    assert!(flags.kl_weld_motif, "adopted.toml must keep the weld cage on");
    assert_eq!(
        flags.twist_axis,
        crate::solve::twist::TwistAxis::OneTurn,
        "adopted.toml must read twist about the one-turn chord"
    );
    assert_eq!(flags, Flags::adopted());
    // adopted.toml names no removed flag.
    let text = std::fs::read_to_string(path).expect("readable");
    let table: toml::Table = text.parse().expect("TOML");
    let written = table["flags"].as_table().expect("a [flags] table");
    for (name, _) in REMOVED_FLAGS {
        assert!(!written.contains_key(name), "adopted.toml writes the removed {name}");
    }
}

#[test]
fn the_shipped_coax_off_config_uses_the_built_in_template_and_pins_its_calibration() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/coax_off.toml");
    let c = Config::load(path).expect("configs/coax_off.toml loads");
    assert!(c.flags.kl_formed_rest);
    assert!(!c.flags.kl_weld_motif, "the formed rest and the motif weld cage both rest the welds");
    // The built-in motif, as on the adopted path: no reference design is read.
    assert_eq!(c.flags.kl_template_source, crate::model::build::TemplateChoice::Motif);
    assert!(
        c.flags.clasp_scale == 1.0 && c.flags.stall_kicks == 0 && !c.flags.curl_polish,
        "predates all three"
    );
    assert_eq!(c.flags.twist_axis, crate::solve::twist::TwistAxis::Midpoint);
    assert!(
        c.flags.helix_rise_k == 0.0
            && c.flags.helix_rise_twist_k == 0.0
            && c.flags.axis_bend_lp_scale == 1.0
            && c.flags.twist_complement_k == 0.0,
        "predates the duplex calibration"
    );
}

#[test]
fn the_duplex_calibration_flags_are_range_checked() {
    let ok = Flags::adopted();
    for (f, needle) in [
        (Flags { helix_rise_k: -1.0, ..ok.clone() }, "helix_rise_k"),
        (Flags { helix_rise_k: 0.0, ..ok.clone() }, "helix_rise_twist_k"),
        (Flags { helix_rise_twist_k: f64::NAN, ..ok.clone() }, "helix_rise_twist_k"),
        (Flags { axis_bend_lp_scale: 0.0, ..ok.clone() }, "axis_bend_lp_scale"),
    ] {
        let e = f.check_combinations().unwrap_err().to_string();
        assert!(e.contains(needle), "{e}");
    }
    let off = Flags { helix_rise_k: 0.0, helix_rise_twist_k: 0.0, ..ok };
    assert!(off.check_combinations().is_ok(), "the rise part off");
}

#[test]
fn the_complement_is_refused_on_the_midpoint_read() {
    let f = Flags { twist_axis: crate::solve::twist::TwistAxis::Midpoint, ..Flags::adopted() };
    let e = f.check_combinations().unwrap_err().to_string();
    assert!(e.contains("twist_complement_k needs twist_axis"), "{e}");
    let f = Flags { twist_complement_k: 0.0, ..f };
    assert!(f.check_combinations().is_ok(), "the midpoint read with the complement off");
}

#[test]
fn crossover_rest_source_round_trips_and_refuses_an_unknown_name() {
    // Written by the table, read back by the real reader: the two names survive
    // the trip, the default is deposit, and a typo is a hard error.
    let mut f = Flags::default();
    assert_eq!(f.crossover_rest_source, CrossoverRestSource::Deposit);
    f.crossover_rest_source = CrossoverRestSource::Inferred;
    let t = f.to_toml_table();
    assert_eq!(t["crossover_rest_source"].as_str(), Some("inferred"));
    let back = Flags::from_toml(&t).expect("the written table reads back");
    assert_eq!(back, f);
    let c = Config::from_toml("[flags]\ncrossover_rest_source = \"deposit\"\n").unwrap();
    assert_eq!(c.flags.crossover_rest_source, CrossoverRestSource::Deposit);
    let e = Config::from_toml("[flags]\ncrossover_rest_source = \"median\"\n").unwrap_err();
    assert!(e.to_string().contains("crossover_rest_source"), "{e}");
    assert!(e.to_string().contains("deposit"), "{e}");
}

#[test]
fn crossover_unit_round_trips_and_refuses_an_unknown_name() {
    let mut f = Flags::default();
    assert_eq!(f.crossover_unit, CrossoverUnit::Deposit);
    f.crossover_unit = CrossoverUnit::Rotate;
    let t = f.to_toml_table();
    assert_eq!(t["crossover_unit"].as_str(), Some("rotate"));
    assert_eq!(Flags::from_toml(&t).expect("reads back"), f);
    let e = Config::from_toml("[flags]\ncrossover_unit = \"library\"\n").unwrap_err();
    assert!(e.to_string().contains("crossover_unit"), "{e}");
    for n in CrossoverUnit::NAMES {
        assert_eq!(CrossoverUnit::parse(n).unwrap().as_str(), n);
    }
}

#[test]
fn a_retired_flag_is_refused_with_its_reason() {
    let mut t = toml::Table::new();
    t.insert("min_kl_bp".into(), toml::Value::Integer(4));
    let e = Flags::from_toml(&t).expect_err("a retired flag is not silently accepted");
    let msg = e.to_string();
    assert!(msg.contains("retired") && msg.contains("Delete the line"), "{msg}");
    assert!(flag_spec("min_kl_bp").is_none(), "a retired flag is no longer a flag");
    assert!(!OUT_OF_SCOPE_FLAGS.contains(&"min_kl_bp"), "retired is not out of scope");
}

#[test]
fn every_flag_retired_with_the_experimental_trials_is_refused_by_name() {
    // A config naming any of them is refused with its own reason, whatever value it
    // gives; none is still a flag, and none is out of scope.
    for (name, value) in [
        ("rigid_seed", "true"),
        ("rigid_seed_maxiter", "400000"),
        ("rigid_seed_merge_stacked", "false"),
        ("assembly_clearance", "false"),
        ("assembly_stage_shells", "false"),
        ("assembly_join_parent_frame", "false"),
        ("linker_rebuild", "false"),
        ("backbone_rest_ideal", "false"),
        ("akl_pairing_repair", "true"),
        ("assembly_reference", "\"relaxed\""),
    ] {
        let why = retired_flag(name).unwrap_or_else(|| panic!("{name} is not in RETIRED_FLAGS"));
        let e = Config::from_toml(&format!("[flags]\n{name} = {value}\n"))
            .expect_err("a retired flag is refused");
        let msg = e.to_string();
        assert!(msg.contains(name) && msg.contains(why), "{name}: {msg}");
        assert!(msg.contains("Delete the line"), "{name}: {msg}");
        assert!(flag_spec(name).is_none(), "{name} is still a flag");
        assert!(!OUT_OF_SCOPE_FLAGS.contains(&name), "{name}: retired is not out of scope");
    }
    assert_eq!(RETIRED_FLAGS.len(), 11);
}

#[test]
fn a_config_starts_from_the_adopted_flags_whatever_it_names() {
    // An empty config, and one naming a single flag, are the adopted set (plus that flag):
    // a config that does not name a flag runs the same physics as no config at all.
    assert_eq!(Config::from_toml("").expect("empty").flags, Flags::adopted());
    let c = Config::from_toml("[flags]\naxis_bend = false\n").expect("one flag");
    assert_eq!(c.flags, Flags { axis_bend: false, ..Flags::adopted() });
    let e = Config::from_toml("[flags]\nmin_kl_bp = 4\n").expect_err("retired is still refused");
    assert!(e.to_string().contains("retired"), "{e}");
}

#[test]
fn a_config_carries_its_loop_roles_and_refuses_a_bad_one() {
    use crate::model::loop_roles::Role;
    let c = Config::from_toml("[loops]\n\"1\" = \"close\"\n\"0_2\" = \"join\"\n").expect("loops");
    let l = c.loops.expect("a [loops] table");
    assert_eq!((l["1"], l["0_2"]), (Role::Close, Role::Join));
    assert!(Config::from_toml("[loops]\n\"1\" = \"shut\"\n").is_err());
    assert!(Config::from_toml("").expect("empty").loops.is_none());
}

#[test]
fn junction_states_apply_to_dimers_by_default_and_parse_their_three_names() {
    use crate::config::JunctionStates;
    let a = Flags::adopted().assembly_junction_states;
    assert_eq!(a, JunctionStates::Dimers);
    assert!(a.applies(2) && !a.applies(1) && !a.applies(3), "adopted: two copies only");
    assert!(JunctionStates::All.applies(5) && !JunctionStates::All.applies(1));
    assert!(!JunctionStates::Off.applies(2));
    for n in JunctionStates::NAMES {
        assert_eq!(JunctionStates::parse(n).expect("a name").as_str(), n);
    }
    assert!(JunctionStates::parse("true").is_err());
}

#[test]
fn the_clasp_fold_refuses_a_scale_outside_0_1() {
    assert!(Config::from_toml("[flags]\nclasp_scale = 1.0\n").is_ok(), "the hinge rule turned off");
    for bad in ["0.0", "-0.5", "1.5"] {
        let e =
            Config::from_toml(&format!("[flags]\nclasp_scale = {bad}\n")).unwrap_err().to_string();
        assert!(e.contains("outside (0, 1]"), "{bad}: {e}");
    }
    // Shipped: the clasp stems at 1% through the whole relax.
    assert!((Flags::adopted().clasp_scale - 0.01).abs() < 1e-12);
}

#[test]
fn the_shipped_stall_kicks_and_clasp_isomers() {
    let a = Flags::adopted();
    assert_eq!(a.stall_kicks, 3);
    assert!(a.clasp_isomer_other.is_empty(), "every clasp as drawn unless the user names one");
}

#[test]
fn a_single_numeric_loop_key_is_accepted_for_the_other_isomer() {
    let c = Config::from_toml("[flags]\nclasp_isomer_other = 1\n").expect("a numeric key");
    assert_eq!(c.flags.clasp_isomer_other, "1");
    let c = Config::from_toml("[flags]\nclasp_isomer_other = \"1, 5\"\n").expect("a list");
    assert_eq!(crate::model::clasp::isomer_keys(&c.flags.clasp_isomer_other), ["1", "5"]);
}

#[test]
fn the_final_crossover_stage_changes_the_four_stage_flags_and_nothing_else() {
    let a = Flags::adopted();
    assert!(a.xo_stage && !a.xo_final);
    let f = a.final_stage().expect("adopted runs the final stage");
    assert!(f.xo_final && !f.xo_stage && !f.dom_bend);
    assert_eq!(f.propeller_scale, crate::solve::xobend::XO_PROPELLER_SCALE);
    let back = Flags {
        xo_stage: true,
        xo_final: false,
        dom_bend: a.dom_bend,
        propeller_scale: a.propeller_scale,
        ..f
    };
    assert_eq!(format!("{back:?}"), format!("{a:?}"));
    assert!(Flags { xo_stage: false, ..a }.final_stage().is_none());
}

#[test]
fn a_final_stage_inside_itself_and_bad_stage_values_are_refused() {
    let a = Flags::adopted();
    assert!(Flags { xo_final: true, ..a.clone() }.check_combinations().is_err());
    assert!(Flags { assembly_facing_offset_nm: Some(0.0), ..a.clone() }
        .check_combinations()
        .is_err());
    assert!(Flags { assembly_facing_offset_nm: Some(4.0), ..a.clone() }
        .check_combinations()
        .is_ok());
    assert!(a.check_combinations().is_ok());
}

#[test]
fn the_r14_flags_are_written_and_read_back_at_the_adopted_values() {
    let f = Flags::adopted();
    assert_eq!(
        (
            f.twist_scale,
            f.helix_rise_k,
            f.helix_rise_twist_k,
            f.axis_bend_lp_scale,
            f.twist_complement_k
        ),
        (0.035, 850.0, 45.0, 1.13, 1145.0)
    );
    let t = f.to_toml_table();
    for k in [
        "twist_scale",
        "helix_rise_k",
        "helix_rise_twist_k",
        "axis_bend_lp_scale",
        "twist_complement_k",
    ] {
        assert!(t.contains_key(k), "{k} not written");
    }
    let mut g = f.clone();
    g.helix_rise_k = 0.0;
    g.helix_rise_twist_k = 0.0;
    g.twist_complement_k = 0.0;
    let back = Flags::from_toml(&g.to_toml_table()).expect("reads back");
    assert_eq!((back.helix_rise_k, back.twist_complement_k), (0.0, 0.0));
    assert!(Flags { twist_complement_k: -1.0, ..f.clone() }.check_combinations().is_err());
    assert!(Flags { twist_scale: 0.0, ..f.clone() }.check_combinations().is_err());
    assert!(Flags { twist_scale: 0.0, twist_complement_k: 0.0, ..f }.check_combinations().is_ok());
}

#[test]
fn a_closing_order_is_named_only_for_driver_first() {
    let keys = Flags { kl_close_keys: "1,2,3".into(), ..Flags::adopted() };
    let e = keys.check_combinations().unwrap_err().to_string();
    assert!(e.contains("driver_first"), "{e}");
    let driver = Flags { kl_close_order: KlCloseOrder::DriverFirst, ..keys };
    assert!(driver.check_combinations().is_ok());
    assert_eq!(Flags::adopted().kl_close_order, KlCloseOrder::Together);
    assert!(KlCloseOrder::parse("zipper").is_err());
    for n in KlCloseOrder::NAMES {
        assert_eq!(KlCloseOrder::parse(n).unwrap().as_str(), n);
    }
}
