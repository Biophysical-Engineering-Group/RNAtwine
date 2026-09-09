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
curl_scale       = 0.1
propeller_term   = true
propeller_scale  = 0.25
k_diagonal_bend  = 8065.0
k_stack_scale    = 0.25

[constants]
"solve.curl.MIN_AXIS_BP" = 8
"#;

#[test]
fn the_adopted_config_parses_to_the_adopted_effective_values() {
    let c = Config::from_toml(ADOPTED).expect("adopted.toml parses");
    assert_eq!(c.flags, Flags::adopted(), "the embedded copy has drifted from Flags::adopted()");
    assert!(c.flags.kl_release_flank, "adopted.toml turns this ON");
    assert_eq!(c.flags.curl_scale, 0.1);
    assert_eq!(c.flags.propeller_scale, 0.25);
    assert_eq!(c.flags.k_diagonal_bend, Some(8065.0));
    assert!((c.flags.k_stack_scale - 0.25).abs() < 1e-15);
    assert_eq!(c.flags.kl_bend_balance_k, 8.0e4);
    // From the defaults.
    assert_eq!(c.flags.k_rep, 6000.0);
    assert_eq!(c.flags.min_bp, 6);
    assert_eq!(c.flags.plain_maxiter, 400_000);
    assert_eq!(c.flags.crossover_scale, 8.0);
    assert_eq!(c.flags.kl_coaxial_scale, 6.0);
    assert_eq!(c.run.trials, Some(1));
}

#[test]
fn the_legacy_set_differs_from_the_adopted_set_in_exactly_sixteen_fields() {
    // The Python-parity contract: five template/ramp flags, the crossover rest
    // source, the export crossover closure, the export stack fit, the covalent
    // wall, the seam stack step, the flank cage, the all-atom steric relief and the
    // three physics values the references were generated under. `curvature_wall` is NOT
    // here: it is off in both sets, being opt-in. `duplex_rest_source` IS here: the
    // adopted set takes a grossly misplaced pair's rests from A-form, the legacy set
    // keeps the built lengths. A seventeenth means an adopted default leaked into the
    // legacy set (or the reverse); a missing one means a legacy pin was dropped and a
    // moved default now moves the goldens.
    let (a, l) = (Flags::adopted(), Flags::legacy_python());
    let mut differ: Vec<&str> =
        FLAGS.iter().filter(|s| (s.get)(&a) != (s.get)(&l)).map(|s| s.name).collect();
    differ.sort_unstable();
    assert_eq!(
        differ,
        [
            "backbone_wall",
            "coaxial_seam_stack",
            "crossover_rest_source",
            "crossover_unit",
            "curl_scale",
            "duplex_rest_source",
            "k_diagonal_bend",
            "k_stack_scale",
            "kl_bkl_motif",
            "kl_cage_ramp",
            "kl_flank_motif",
            "kl_template_source",
            "kl_weld_motif",
            "stack_fit",
            "steric_relief",
            "twist_axis",
        ]
    );
    assert_eq!(l.crossover_rest_source, CrossoverRestSource::Inferred);
    assert_eq!(a.crossover_rest_source, CrossoverRestSource::Deposit);
    assert_eq!(l.crossover_unit, CrossoverUnit::Rotate);
    assert_eq!(a.crossover_unit, CrossoverUnit::Deposit);
    // And the legacy physics is pinned at the values the references carry, not
    // inherited from the adopted set.
    assert!((l.k_stack_scale - 1.0 / 30.0).abs() < 1e-15);
    assert_eq!(l.k_diagonal_bend, Some(459.5));
    assert_eq!(l.curl_scale, 0.5);
    assert!((a.k_stack_scale - 0.25).abs() < 1e-15);
    assert_eq!(a.k_diagonal_bend, Some(8065.0));
    assert_eq!(a.curl_scale, 0.1);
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
fn coax_chain_is_accepted_only_as_false() {
    // `false` is accepted since it describes the built model exactly, letting configs load without implementing an unused term.
    let c = Config::from_toml("[flags]\ncoax_chain = false\n").expect("false is accepted");
    assert!(!c.flags.coax_chain);
    // `true` is refused by name: the term is not implemented, and reporting a
    // term that was never built is what the contract prevents.
    let e = Config::from_toml("[flags]\ncoax_chain = true\n").unwrap_err().to_string();
    assert!(e.contains("coax_chain"), "{e}");
    assert!(e.contains("OUT OF SCOPE"), "{e}");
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
    // `kl_template_source` is a `build_case` argument and `twist_axis` selects
    // an observable that has no upstream counterpart; neither moved between
    // scopes, so the total in-scope-plus-out-of-scope count is 91.
    // `kl_weld_motif` (motif weld cage) has no upstream counterpart either: 92.
    // `kl_bkl_motif` (branched motif) has none either: 93.
    // `kl_cage_ramp` (stiffness continuation) has none either: 94.
    // `crossover_rest_source` (deposit crossover rest) has none either: 95.
    // `crossover_unit` (export crossover closure) has none either: 96.
    // `backbone_wall` (covalent step wall) has none either: 97.
    // `coaxial_seam_stack` (seam stack step) has none either: 98.
    // `kl_flank_motif` (flank cage) has none either: 99.
    // `stack_fit` (export stack fit) has none either: 100.
    // `curvature_wall` (per-step curvature harmonic and wall) has none either: 101.
    // `stack_axis_smooth` (propagated-walk axis smoothing) has none either: 102.
    // `export_seam_span` (exporter stacks across a design-coaxial seam) has none either: 103.
    // `curvature_scale` (the scale the curvature rate is read at) has none either: 104.
    // `crossover_rest_target` (what a retargeted crossover rests on) has none either: 105.
    // `segment_split_declared` (split a stack at a declared bulge) has none either: 106.
    // `steric_relief` (all-atom steric relief in the exporter) has none either: 107.
    // `duplex_rest_source` (where a rung and its diagonals rest) has none either: 108.
    assert_eq!(FLAGS.len() + OUT_OF_SCOPE_FLAGS.len(), 108);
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
            "Flags field {f:?} has no FLAGS entry, so it does not parse, does not serialise, \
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
    assert_eq!(fields.len(), 63, "the in-scope flag count moved");
}

#[test]
fn every_table_entry_reads_and_writes_the_field_its_name_points_at() {
    // Catches the copy-paste the seven hand-written sites invited: a `set`
    // that assigns the neighbouring field silently parses one flag into
    // another, and a `get` that reads the wrong one hides it again.
    //
    // `coax_chain` accepts only `false` and `contact_mode` only "quadratic",
    // so those two cannot be moved at all — which is itself the assertion.
    const IMMOVABLE: [&str; 2] = ["coax_chain", "contact_mode"];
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
            FlagValue::Text(t) if s.name == "duplex_rest_source" => {
                // Poked to the NON-adopted value, since `aform` is now the default and
                // writing the value a field already holds would test nothing.
                assert_ne!(t, "built");
                FlagValue::Text("built".to_string())
            }
            FlagValue::Text(t) if s.name == "crossover_unit" => {
                assert_ne!(t, "rotate");
                FlagValue::Text("rotate".to_string())
            }
            FlagValue::Text(t) if s.name == "stack_fit" => {
                assert_ne!(t, "grid");
                FlagValue::Text("grid".to_string())
            }
            FlagValue::Text(t) if s.name == "curvature_scale" => {
                assert_ne!(t, "per_step");
                FlagValue::Text("per_step".to_string())
            }
            FlagValue::Text(t) if s.name == "crossover_rest_target" => {
                assert_ne!(t, "deposit");
                FlagValue::Text("deposit".to_string())
            }
            FlagValue::Text(t) => FlagValue::Text(t),
            FlagValue::OptText(_) => FlagValue::OptText(Some("sibling.dat".to_string())),
        };
        if IMMOVABLE.contains(&s.name) {
            // Refused, or accepted and identical — either way nothing moves.
            drop((s.set)(&mut f, moved));
            assert_eq!(f, base, "{}: it has one legal value and a field still moved", s.name);
            continue;
        }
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
    assert_eq!(
        t.len(),
        61,
        "rendered {} keys; 61 in-scope flags render unconditionally \
             (63 minus the two reference paths, which are None here)",
        t.len()
    );
    let f = Flags {
        reference_dat: Some("a.dat".into()),
        reference_txt: Some("a.txt".into()),
        ..Flags::adopted()
    };
    assert_eq!(f.to_toml_table().len(), 63);
}

#[test]
fn the_weld_cage_flag_is_refused_without_the_motif_and_with_formed_rests() {
    // The weld cage is on by default, so a config that departs from the motif
    // template trips the check without ever writing kl_weld_motif. Refused, and
    // the message says what to write to get the legacy behaviour.
    for tpl in ["coarse", "deposited", "deposited+intra", "coarse+intra"] {
        let e = Config::from_toml(&format!("[flags]\nkl_template_source = \"{tpl}\"\n"))
            .unwrap_err()
            .to_string();
        assert!(e.contains("kl_weld_motif") && e.contains("motif"), "{tpl}: {e}");
        // Both motif-bound defaults are named, with both fixes, in one message.
        assert!(e.contains("kl_weld_motif = false"), "{tpl}: the fix is not named: {e}");
        assert!(e.contains("kl_bkl_motif = false"), "{tpl}: the bKL fix is not named: {e}");
        // With only the weld off the branched motif still trips it, naming itself alone.
        let e = Config::from_toml(&format!(
            "[flags]\nkl_weld_motif = false\nkl_template_source = \"{tpl}\"\n"
        ))
        .unwrap_err()
        .to_string();
        assert!(e.contains("kl_bkl_motif = true (the default)"), "{tpl}: {e}");
        assert!(e.contains("kl_bkl_motif = false") && !e.contains("kl_weld_motif = false"), "{e}");
        // With both off, every other template loads; key order cannot matter.
        for text in [
            format!(
                "[flags]\nkl_weld_motif = false\nkl_bkl_motif = false\nkl_template_source = \"{tpl}\"\n"
            ),
            format!(
                "[flags]\nkl_template_source = \"{tpl}\"\nkl_bkl_motif = false\nkl_weld_motif = false\n"
            ),
        ] {
            let c = Config::from_toml(&text).expect("template + weld and bKL off loads");
            assert!(!c.flags.kl_weld_motif && !c.flags.kl_bkl_motif);
            assert_eq!(c.flags.kl_template_source.as_str(), tpl);
        }
    }
    // The bKL motif alone is fine to turn off under the motif template.
    let c = Config::from_toml("[flags]\nkl_bkl_motif = false\n").expect("loads");
    assert!(!c.flags.kl_bkl_motif && c.flags.kl_weld_motif);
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
    // The defaults, the adopted set and the legacy set are all consistent.
    assert!(Config::from_toml("[flags]\nkl_weld_motif = true\n").is_ok());
    assert!(Flags::default().check_combinations().is_ok());
    assert!(Flags::adopted().check_combinations().is_ok());
    assert!(Flags::legacy_python().check_combinations().is_ok());
}

#[test]
fn the_defaults_are_the_motif_with_its_weld_and_the_one_turn_observable() {
    let d = Flags::default();
    assert_eq!(d.kl_template_source, crate::model::build::TemplateChoice::Motif);
    assert!(d.kl_weld_motif);
    assert!(d.kl_bkl_motif);
    assert_eq!(d.twist_axis, crate::solve::twist::TwistAxis::OneTurn);
    assert!(!d.kl_formed_rest);
    // The shipped adopted.toml writes the four explicitly, to the same values.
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
    assert!(flags.kl_bkl_motif, "adopted.toml must keep the bKL motif on");
    assert_eq!(
        flags.twist_axis,
        crate::solve::twist::TwistAxis::OneTurn,
        "adopted.toml must read twist about the one-turn chord"
    );
    assert_eq!(flags, Flags::adopted());
    // The legacy set differs from the adopted set in those five, the crossover rest
    // source, and the three physics values the Python references were generated under.
    let l = Flags::legacy_python();
    assert_eq!(l.kl_template_source, crate::model::build::TemplateChoice::Coarse);
    assert!(!l.kl_weld_motif);
    assert!(!l.kl_bkl_motif);
    assert_eq!(l.twist_axis, crate::solve::twist::TwistAxis::Midpoint);
    assert!(!l.kl_cage_ramp, "the legacy set has no motif cage to ramp");
    assert_eq!(l.crossover_rest_source, CrossoverRestSource::Inferred);
    assert!(!l.backbone_wall, "the references were generated without the covalent wall");
    assert!(!l.coaxial_seam_stack, "the references were generated with hinged seams");
    assert!(!l.kl_flank_motif, "the references were generated with free flanks");
    assert!(!l.steric_relief, "the references were generated with no steric relief");
    let restored = Flags {
        backbone_wall: true,
        coaxial_seam_stack: true,
        kl_flank_motif: true,
        kl_template_source: crate::model::build::TemplateChoice::Motif,
        kl_weld_motif: true,
        kl_bkl_motif: true,
        twist_axis: crate::solve::twist::TwistAxis::OneTurn,
        kl_cage_ramp: true,
        crossover_rest_source: CrossoverRestSource::Deposit,
        crossover_unit: CrossoverUnit::Deposit,
        duplex_rest_source: crate::io::elastic_build::DuplexRestSource::Aform,
        stack_fit: StackFitMode::Chained,
        steric_relief: true,
        k_stack_scale: crate::units::K_STACK_SCALE,
        k_diagonal_bend: Some(crate::units::K_DIAGONAL_BEND),
        curl_scale: crate::units::CURL_SCALE,
        ..l
    };
    assert_eq!(restored, Flags::adopted());
}

#[test]
fn the_shipped_coax_off_config_pins_the_legacy_geometry_it_was_calibrated_under() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/coax_off.toml");
    let c = Config::load(path).expect("configs/coax_off.toml loads");
    assert!(c.flags.kl_formed_rest);
    assert!(!c.flags.kl_weld_motif);
    assert!(!c.flags.kl_bkl_motif);
    assert_eq!(c.flags.kl_template_source, crate::model::build::TemplateChoice::Coarse);
    assert_eq!(c.flags.twist_axis, crate::solve::twist::TwistAxis::Midpoint);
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
fn duplex_rest_source_round_trips_and_refuses_an_unknown_name() {
    use crate::io::elastic_build::DuplexRestSource;
    let mut f = Flags::default();
    assert_eq!(f.duplex_rest_source, DuplexRestSource::Aform, "the adopted default");
    assert_eq!(
        Flags::legacy_python().duplex_rest_source,
        DuplexRestSource::Built,
        "the parity contract rests duplex edges where the Python references did"
    );
    f.duplex_rest_source = DuplexRestSource::Aform;
    let t = f.to_toml_table();
    assert_eq!(t["duplex_rest_source"].as_str(), Some("aform"));
    let c = Config::from_toml("[flags]\nduplex_rest_source = \"aform\"\n").unwrap();
    assert_eq!(c.flags.duplex_rest_source, DuplexRestSource::Aform);
    let e = Config::from_toml("[flags]\nduplex_rest_source = \"ideal\"\n").unwrap_err();
    assert!(e.to_string().contains("duplex_rest_source"), "{e}");
}

#[test]
fn aform_duplex_rests_without_the_cage_ramp_are_refused() {
    // The continuation rides the ramp's stages; with the ramp off the retarget would be
    // taken in one step, which is a different calculation from the one the flag names.
    let e = Config::from_toml("[flags]\nduplex_rest_source = \"aform\"\nkl_cage_ramp = false\n")
        .unwrap_err();
    let m = e.to_string();
    assert!(m.contains("duplex_rest_source") && m.contains("kl_cage_ramp"), "{m}");
    // Both on is accepted, and the adopted default has the ramp on already.
    assert!(Config::from_toml("[flags]\nduplex_rest_source = \"aform\"\n").is_ok());
}
