use super::*;
use rnatwine_core::config::OUT_OF_SCOPE_FLAGS;

fn names() -> Vec<&'static str> {
    knobs().iter().map(|k| k.name()).collect()
}

#[test]
fn every_in_scope_flag_is_either_a_knob_or_named_as_not_one() {
    // `to_toml_table` emits every field, so its key set is the field set,
    // checked here against the knob list and NOT_KNOBS.
    let emitted: Vec<String> = Flags {
        reference_dat: Some("x".into()),
        reference_txt: Some("y".into()),
        ..Flags::adopted()
    }
    .to_toml_table()
    .keys()
    .cloned()
    .collect();

    let knob_names = names();
    let excused: Vec<&str> = NOT_KNOBS.iter().map(|(n, _)| *n).collect();
    for field in &emitted {
        let f = field.as_str();
        assert!(
            knob_names.contains(&f) || excused.contains(&f),
            "Flags field {f:?} is neither a knob nor listed in NOT_KNOBS with a reason"
        );
    }
    // And nothing is claimed as a knob that is not a field.
    for k in &knob_names {
        assert!(emitted.iter().any(|e| e == k), "knob {k:?} is not a Flags field");
    }
    assert_eq!(
        knob_names.len() + excused.len(),
        emitted.len(),
        "knobs {} + excused {} != fields {}",
        knob_names.len(),
        excused.len(),
        emitted.len()
    );
}

#[test]
fn the_knob_count_is_the_number_this_track_reports() {
    // Reported in the CLI's structured output; must change with the count.
    // 55 + curvature_scale + crossover_rest_target + segment_split_declared
    // + steric_relief + duplex_rest_source = 60, + axis_bend + ss_linker_free
    // + crossover_uncapped = 63, + rigid_seed + rigid_seed_maxiter
    // + rigid_seed_merge_stacked = 66, + twist_band = 67,
    // + rigid_stage + rigid_stage_maxiter + rigid_stage_schedule = 70,
    // + dom_bend + dom_bend_maxiter + dom_bend_schedule = 73,
    // + bend_polish + bend_polish_maxiter = 75,
    // + dom_bend_precondition + dom_bend_stage_stall = 77, + motif_lock = 78,
    // + akl_unit = 79, + dom_bend_copy_domain + assembly_reference = 81,
    // + motif_lock_validate + motif_boundary_brace + motif_capsule = 84,
    // + assembly_expand = 85, + assembly_palindromic_sites = 86,
    // + assembly_join_duplex = 87, + min_kl_bp, + assembly_join_parent_frame, + backbone_rest_ideal, + linker_rebuild, + degenerate_step_repair,
    // + assembly_place_all_joins; - min_kl_bp (retired); + loop_roles_default = 98;
    // - rigid_seed, rigid_seed_maxiter, rigid_seed_merge_stacked, assembly_stage_shells,
    // assembly_join_parent_frame, assembly_clearance, backbone_rest_ideal, linker_rebuild,
    // akl_pairing_repair (retired) = 89; + assembly_junction_states = 90;
    // + propeller_live_shaft = 91; + clasp_scale, clasp_retighten = 93;
    // + axis_bend_onset_deg, stall_kicks, stall_kick_nm = 96 (clasp_isomer_other is not one);
    // + curl_polish = 97, + capsule_chain_local = 98;
    // + junction_state_workers, junction_state_cut = 100;
    // + assembly_facing, assembly_facing_offset_nm, xo_stage, xo_bend_k,
    // xo_propeller_offset_deg, xo_propeller_scale = 106, + aptamer_motif = 107,
    // + seat_drawn_cells = 108, + assembly_symmetric = 109, + assembly_belt,
    // assembly_belt_radius_nm = 111, + kl_cage_ramp_converge = 112, + clasp_joins = 113;
    // - assembly_reference (retired), + assembly_strain_report = 113;
    // + kl_break_test, kl_break_per_copy, kl_break_dg_scale = 116; + assembly_belt_chord = 117;
    // + assembly_join_stack = 118; + kl_context_select = 119; + kl_hih_motif = 120;
    // + assembly_strain_unbraced = 121; + curl_frozen_axis = 122; + natural_junction,
    // nick_bend_scale = 124; + kl_template = 125.
    assert_eq!(knobs().len(), 125, "the editable-knob count moved");
    // + quick_start (set by the Adjust tab): 5; + xo_final (set by xo_stage): 6;
    // + kl_family (per-loop declarations): 7.
    assert_eq!(NOT_KNOBS.len(), 7);
}

#[test]
fn no_knob_names_appear_twice() {
    let mut n = names();
    n.sort_unstable();
    let before = n.len();
    n.dedup();
    assert_eq!(before, n.len(), "a knob name is duplicated");
}

#[test]
fn no_out_of_scope_flag_is_a_knob() {
    // Absent, not greyed out: the term is not implemented, and a config
    // naming one is refused.
    for bad in OUT_OF_SCOPE_FLAGS {
        assert!(!names().contains(&bad), "out-of-scope flag {bad} is exposed as a knob");
    }
}

#[test]
fn the_retracted_and_test_only_export_options_are_not_knobs() {
    for bad in ["kl_relax_ends", "stack_axis_flip", "multistart", "trials", "close_bonds"] {
        assert!(!names().contains(&bad), "{bad} must never be a control");
    }
}

#[test]
fn no_knob_calls_k_rep_a_repulsion_strength() {
    // k_rep's label must not promise a physical repulsion strength.
    let k = knobs().into_iter().find(|k| k.name() == "k_rep").expect("k_rep is a knob");
    let lower = k.label().to_lowercase();
    assert!(
        !lower.contains("repulsion"),
        "the k_rep label must not promise repulsion: {:?}",
        k.label()
    );
    assert!(lower.contains("capsule"), "the label must name the real path: {:?}", k.label());
    assert!(k.term().contains("Capsule"), "the term must be the capsule contact: {:?}", k.term());
    assert!(k.note().contains("not attached to case.model") || k.note().contains("not attached"));
}

#[test]
fn every_knob_names_the_term_it_feeds() {
    for k in knobs() {
        assert!(!k.term().is_empty(), "{} has no term", k.name());
        assert!(!k.label().is_empty(), "{} has no label", k.name());
    }
}

#[test]
fn the_kind_of_every_knob_matches_the_type_of_its_field() {
    // A knob whose Kind disagrees with its field type would give the panel a
    // checkbox over a float. The FLAGS entry's `get` declares the type, so the
    // Kind is checked against the variant it returns — and every OTHER variant
    // must be refused by `set`, which is what keeps one widget per field.
    let f = Flags::adopted();
    let samples = [
        Value::Bool(true),
        Value::Float(1.0),
        Value::OptFloat(Some(1.0)),
        Value::Uint(1),
        Value::Text("quadratic".to_string()),
    ];
    for k in knobs() {
        let want = match k.kind {
            Kind::Bool => 0,
            Kind::Num { .. } => 1,
            Kind::OptNum { .. } => 2,
            Kind::Int { .. } => 3,
            // A Rust-enum-backed combo reads as a string like a `String` one;
            // it differs only in having its own writer.
            Kind::Choice(_) | Kind::EnumChoice(_) => 4,
        };
        let got = get(&f, k.name()).unwrap_or_else(|| panic!("{} has no getter", k.name()));
        assert_eq!(
            std::mem::discriminant(&got),
            std::mem::discriminant(&samples[want]),
            "{}: get returned {got:?} for kind {:?}",
            k.name(),
            k.kind
        );
        for (i, bad) in samples.iter().enumerate() {
            if i == want {
                continue;
            }
            let mut g = f.clone();
            assert!(
                set(&mut g, k.name(), bad.clone()).is_err(),
                "{}: kind {:?} accepted a {bad:?}",
                k.name(),
                k.kind
            );
            assert_eq!(g, f, "{}: a refused value still moved a field", k.name());
        }
    }
}

#[test]
fn contact_mode_offers_only_what_the_reader_accepts() {
    // Every offered value must parse, and any value the reader refuses
    // must actually be refused.
    let k = knobs().into_iter().find(|k| k.name() == "contact_mode").expect("knob");
    let Kind::Choice(opts) = k.kind else { panic!("contact_mode must be a Choice") };
    assert_eq!(opts, &["quadratic"]);
    for o in opts {
        let mut f = Flags::adopted();
        f.contact_mode = (*o).to_string();
        assert!(validate(&f).is_ok(), "the combo offers {o:?}, which the reader refuses");
    }
    let mut f = Flags::adopted();
    f.contact_mode = "linear".to_string();
    let e = validate(&f).expect_err("linear must be refused");
    assert!(e.contains("contact_mode"), "the error must name the key: {e}");
    assert!(e.contains("out of scope"), "the error must say why: {e}");
}

#[test]
fn the_adopted_set_validates_and_shows_no_diff() {
    let a = Flags::adopted();
    validate(&a).expect("the adopted path must be a valid config");
    assert!(diff_from_adopted(&a).is_empty());
    assert_eq!(arm_label(&a), "adopted");
    assert!(is_adopted(&a));
    let lines = provenance_lines(&a);
    assert_eq!(lines.len(), 1);
    assert!(lines[0].contains("ADOPTED-PATH"));
}

#[test]
fn every_scalar_knob_survives_an_edit_and_the_real_round_trip() {
    // Edit every in-scope field through the panel's own setter, serialise it,
    // read it back through `Flags::from_toml`, and require the value to come
    // back unchanged.
    for k in knobs() {
        let mut f = Flags::adopted();
        // The weld cage and the branched motif (both on by default) are legal only
        // with the motif template, the cage also only without formed rests; the reader
        // refuses either combination by design, so an edit that leaves the motif or
        // turns formed rests on is exercised with both off.
        if matches!(k.name(), "kl_template_source" | "kl_formed_rest") {
            f.kl_weld_motif = false;
            f.kl_bkl_motif = false;
        }
        // The declared-motif checks and braces are preconditions on the cage, and the
        // reader refuses one asked for without it; an edit that leaves the cage is
        // exercised with all three off.
        if k.name() == "motif_lock" {
            f.motif_lock_validate = false;
            f.motif_boundary_brace = false;
            f.motif_capsule = false;
        }
        let before = get(&f, k.name()).expect("getter");
        let edit = match (&k.kind, before.clone()) {
            (Kind::Bool, Value::Bool(b)) => Value::Bool(!b),
            (Kind::Num { min, max, .. }, Value::Float(x)) => {
                // A value inside the clamp and different from the standing
                // one, whatever the standing one is.
                let v = (x * 1.5 + 0.125).clamp(*min, *max);
                Value::Float(if (v - x).abs() < 1e-12 { (x * 0.5).clamp(*min, *max) } else { v })
            }
            // Cover both transitions: None -> Some and Some -> None are
            // different code paths in `opt_f64`.
            (Kind::OptNum { min, max, default_value, .. }, Value::OptFloat(p)) => {
                Value::OptFloat(match p {
                    None => Some((default_value * 1.5).clamp(*min, *max)),
                    Some(_) => None,
                })
            }
            (Kind::Int { min, max }, Value::Uint(n)) => Value::Uint((n + 1).clamp(*min, *max)),
            // Any option but the standing one, whichever position it holds.
            (Kind::Choice(opts) | Kind::EnumChoice(opts), Value::Text(cur)) => {
                Value::Text(opts.iter().find(|o| **o != cur).map_or(cur, |o| (*o).to_string()))
            }
            (kind, v) => panic!("{}: kind {kind:?} disagrees with {v:?}", k.name()),
        };
        set(&mut f, k.name(), edit).unwrap_or_else(|e| panic!("{}: {e}", k.name()));

        let after = get(&f, k.name()).expect("getter");
        if k.name() != "contact_mode" {
            assert_ne!(before, after, "{}: the edit did not change the value", k.name());
        }

        // The curvature wall is the one knob whose single edit legitimately produces a
        // refused set: `axis_bend` is adopted, the two price the same
        // observable about different rests, so turning the wall on alone asks for both.
        // A caller that wants the wall turns the harmonic off in the same edit, and the
        // refusal says so.
        if k.name() == "curvature_wall" {
            let e = validate(&f).expect_err("the wall with axis_bend must be refused").to_string();
            assert!(
                e.contains("axis_bend") && e.contains("curvature_wall"),
                "the refusal must name both flags: {e}"
            );
            f.axis_bend = false;
            validate(&f).expect("the wall validates once the harmonic is off");
            continue;
        }
        // The same shape for the older reduced pre-solve. `dom_bend` is adopted and
        // subsumes it, so turning it on alone asks for two pre-solves over the same
        // coordinates and is refused. A caller that wants the older one turns the drive
        // off in the same edit, and the refusal says so. Asserted rather than skipped, so
        // the interaction stays specified here as the others are.
        if k.name() == "rigid_stage" {
            let e = validate(&f)
                .expect_err("a second reduced pre-solve alongside dom_bend must be refused")
                .to_string();
            assert!(
                e.contains("dom_bend") && e.contains(k.name()),
                "the refusal must name both flags: {e}"
            );
            f.dom_bend = false;
            validate(&f).expect("the older pre-solve validates once the drive is off");
            continue;
        }
        // Curl off leaves the adopted polish nothing to polish: refused, and the refusal says
        // to turn the polish off in the same edit.
        if k.name() == "curl_term" && !f.curl_term && f.curl_polish {
            let e = validate(&f).expect_err("the polish without curl must be refused").to_string();
            assert!(
                e.contains("curl_term") && e.contains("curl_polish"),
                "the refusal must name both flags: {e}"
            );
            f.curl_polish = false;
            validate(&f).expect("curl off validates once the polish is off");
            continue;
        }
        // Capsules off leave the chain-local rule nothing to narrow: refused the same way.
        if k.name() == "capsules" && !f.capsules && f.capsule_chain_local {
            let e = validate(&f)
                .expect_err("the chain rule without capsules must be refused")
                .to_string();
            assert!(
                e.contains("capsules = false") && e.contains("capsule_chain_local"),
                "the refusal must name both flags: {e}"
            );
            f.capsule_chain_local = false;
            validate(&f).expect("capsules off validates once the chain rule is off");
            continue;
        }
        validate(&f)
            .unwrap_or_else(|e| panic!("{} failed to validate after an edit: {e}", k.name()));
        let back =
            Flags::from_toml(&f.to_toml_table()).unwrap_or_else(|e| panic!("{}: {e}", k.name()));
        assert_eq!(
            get(&back, k.name()),
            Some(after),
            "{} did not survive to_toml_table -> from_toml",
            k.name()
        );
        assert_eq!(back, f, "{}: another field moved during the round trip", k.name());
    }
}

#[test]
fn the_optional_scalars_round_trip_in_both_directions() {
    // `None` renders as the string "none" and `opt_f64` reads it back.
    for k in knobs().iter().filter(|k| matches!(k.kind, Kind::OptNum { .. })) {
        for v in [None, Some(1.5), Some(0.0), Some(1234.5)] {
            let mut f = Flags::adopted();
            set(&mut f, k.name(), Value::OptFloat(v)).expect("setter");
            if f.check_combinations().is_err() {
                // A value outside the flag's domain (a zero offset, say) is refused on reading
                // back too, by the same check.
                assert!(Flags::from_toml(&f.to_toml_table()).is_err(), "{} = {v:?}", k.name());
                continue;
            }
            let back = Flags::from_toml(&f.to_toml_table()).expect("round trip");
            assert_eq!(get(&back, k.name()), Some(Value::OptFloat(v)), "{}", k.name());
        }
    }
}

#[test]
fn every_out_of_scope_key_is_rejected_by_name() {
    // Rejected with the key named, so the user can see which term the
    // config asked for.
    for bad in OUT_OF_SCOPE_FLAGS {
        let mut t = Flags::adopted().to_toml_table();
        t.insert((*bad).to_string(), toml::Value::Boolean(true));
        let e = Flags::from_toml(&t).expect_err("must be refused").to_string();
        assert!(e.contains(bad), "the rejection of {bad} does not name it: {e}");
        assert!(e.contains("OUT OF SCOPE"), "the rejection of {bad} does not say why: {e}");
    }
}

#[test]
fn an_unknown_key_is_rejected_as_a_typo() {
    let mut t = Flags::adopted().to_toml_table();
    t.insert("kl_registr_scale".to_string(), toml::Value::Float(1.0));
    let e = Flags::from_toml(&t).expect_err("must be refused").to_string();
    assert!(e.contains("kl_registr_scale"), "{e}");
    assert!(e.contains("unknown flag"), "{e}");
}

#[test]
fn a_wrongly_typed_value_is_rejected_by_name() {
    let mut t = Flags::adopted().to_toml_table();
    t.insert("capsules".to_string(), toml::Value::Float(1.0));
    let e = Flags::from_toml(&t).expect_err("must be refused").to_string();
    assert!(e.contains("capsules") && e.contains("boolean"), "{e}");
}

#[test]
fn a_non_finite_value_is_caught_before_it_reaches_the_reader() {
    // The round trip cannot catch this: TOML carries nan and inf, and the
    // reader type-checks rather than range-checks.
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut f = Flags::adopted();
        f.k_stack_scale = bad;
        let e = validate(&f).expect_err("a non-finite scalar must be refused");
        assert!(e.contains("k_stack_scale"), "the error must name the field: {e}");

        let table = f.to_toml_table();
        if let Ok(back) = Flags::from_toml(&table) {
            assert!(
                !back.k_stack_scale.is_finite(),
                "the reader silently accepted {bad} and returned a finite value"
            );
        }
    }
    // And an optional scalar too, which takes the other code path.
    let mut f = Flags::adopted();
    f.k_diagonal_bend = Some(f64::NAN);
    assert!(validate(&f).expect_err("must be refused").contains("k_diagonal_bend"));
}

#[test]
fn the_diff_names_what_moved_and_from_what() {
    let mut f = Flags::adopted();
    f.k_stack_scale = 0.2;
    f.capsules = false;
    let d = diff_from_adopted(&f);
    assert_eq!(d.len(), 2, "{d:?}");
    let by = |n: &str| d.iter().find(|x| x.name == n).unwrap_or_else(|| panic!("{n}"));
    assert_eq!(by("k_stack_scale").current, Value::Float(0.2));
    assert_eq!(
        by("k_stack_scale").adopted,
        Value::Float(rnatwine_core::pipeline::K_STACK_SCALE_DEFAULT)
    );
    assert_eq!(by("capsules").current, Value::Bool(false));
    assert!(by("k_stack_scale").line().contains("0.250000"));
    assert!(by("k_stack_scale").line().contains("0.200000"));
    assert!(!is_adopted(&f));
}

#[test]
fn min_bp_warns_that_it_can_silently_drop_kl_restraints() {
    // Above a loop's own bp count the closing restraint is removed and
    // `check` keeps grading the loop anyway.
    let k = knobs().into_iter().find(|k| k.name() == "min_bp").expect("min_bp");
    assert_eq!(k.provenance, Provenance::ReproducedDefect);
    assert!(k.provenance.warns(), "min_bp must warn");
    assert!(k.departs_from_a_fit());
    for token in ["SILENTLY REMOVES", "unrestrained_loops", "THE RESTRAINTS ARE GONE"] {
        assert!(k.note().contains(token), "the min_bp note omits {token}");
    }
    // And the provenance block an export carries repeats the hazard flag.
    let mut f = Flags::adopted();
    f.min_bp = 8;
    let lines = provenance_lines(&f);
    assert!(lines.iter().any(|l| l.contains("rebuilds the case")), "{lines:?}");
    assert!(lines.iter().any(|l| l.contains("measured/fitted")), "{lines:?}");
}

#[test]
fn only_min_bp_the_template_source_and_the_crossover_rest_rebuild_the_case() {
    // `min_bp`, `min_kl_bp`, `kl_template_source`, `kl_weld_motif`, `kl_template`, `kl_bkl_motif`,
    // `kl_context_select`, `kl_hih_motif`, `kl_flank_motif`, `crossover_rest_source`, `duplex_rest_source`, `motif_lock`,
    // `motif_lock_unpaired`, `aptamer_motif`, `assembly_expand`,
    // `assembly_palindromic_sites`, `assembly_join_duplex`, `assembly_facing` and
    // `assembly_facing_offset_nm` and `assembly_symmetric` (the start and phase gate moved onto
    // the ring, the ring's restraints closed) rebuild the case: all of them reach `build_case`, the
    // assembly ones through the placement inside it. Every other knob
    // only affects the solve.
    let c: Vec<&str> = knobs().iter().filter(|k| k.changes_the_case).map(|k| k.name()).collect();
    // In `knobs()` declaration order, which is panel order — not sorted.
    assert_eq!(
        c,
        vec![
            "min_bp",
            "kl_template_source",
            "kl_weld_motif",
            "kl_template",
            "kl_bkl_motif",
            "kl_context_select",
            "kl_hih_motif",
            "kl_flank_motif",
            "crossover_rest_source",
            "duplex_rest_source",
            "motif_lock",
            "motif_lock_unpaired",
            "motif_lock_validate",
            "aptamer_motif",
            "degenerate_step_repair",
            "seat_drawn_cells",
            "assembly_palindromic_sites",
            "assembly_join_duplex",
            "assembly_place_all_joins",
            "assembly_facing",
            "assembly_facing_offset_nm",
            "assembly_symmetric",
            "assembly_junction_states",
            "assembly_expand",
            "assembly_belt",
            "assembly_belt_radius_nm",
            "assembly_belt_chord",
            "loop_roles_default"
        ],
        "the case-rebuilding knob set changed"
    );
}

#[test]
fn the_template_source_combo_writes_through() {
    // The enum-backed combo's writer: a plain `Value::Text` cannot serve it,
    // since a name outside the offered set must leave the choice in place.
    let mut f = Flags::adopted();
    assert_eq!(template_source(&f), "motif", "motif must stay the default");
    // Every family but the motif is refused while the (default) weld cage or branched
    // motif is on, so the walk over the combo runs with both off.
    f.kl_weld_motif = false;
    f.kl_bkl_motif = false;
    for want in TEMPLATE_SOURCES {
        set_template_source(&mut f, want);
        assert_eq!(template_source(&f), *want);
        // And it survives the config round trip, or a saved run would reload
        // as different physics.
        let back = Flags::from_toml(&f.to_toml_table()).expect("round trip");
        assert_eq!(template_source(&back), *want);
    }
    // A name the combo does not offer leaves the standing choice alone rather
    // than panicking or holding an invalid value.
    set_template_source(&mut f, "deposited");
    assert!(!set_template_source(&mut f, "nonsense"));
    assert_eq!(template_source(&f), "deposited");
    // Selecting the value already in force reports "no change".
    assert!(!set_template_source(&mut f, "deposited"));
}

#[test]
fn the_fitted_and_measured_values_the_brief_names_are_marked_as_such() {
    // A user turning a measured constant must be able to see that is what
    // they are doing.
    for n in ["k_diagonal_bend", "kl_bend_balance_k", "min_bp"] {
        let k = knobs().into_iter().find(|k| k.name() == n).expect(n);
        assert!(k.departs_from_a_fit(), "{n} must be marked as a measured/fitted value");
    }
    // And the values the adopted config merely pins are not miscast as fits.
    for n in ["curl_scale", "propeller_scale", "kl_release_flank"] {
        let k = knobs().into_iter().find(|k| k.name() == n).expect(n);
        assert_eq!(
            k.provenance,
            Provenance::AdoptedConfig,
            "{n} is set by configs/adopted.toml, not fitted"
        );
    }
}

#[test]
fn the_adopted_values_are_the_ones_the_config_file_names() {
    // Independent of `Flags::adopted()`: these are the literals in
    // configs/adopted.toml.
    let a = Flags::adopted();
    assert_eq!(get(&a, "curl_scale"), Some(Value::Float(0.05)));
    assert_eq!(get(&a, "propeller_scale"), Some(Value::Float(0.15)));
    assert_eq!(get(&a, "k_diagonal_bend"), Some(Value::OptFloat(Some(8065.0))));
    assert_eq!(get(&a, "k_stack_scale"), Some(Value::Float(0.25)));
    assert_eq!(get(&a, "kl_bend_balance_k"), Some(Value::Float(8.0e4)));
    assert_eq!(get(&a, "kl_release_flank"), Some(Value::Bool(true)));
    assert_eq!(get(&a, "kl_register"), Some(Value::Bool(true)));
    assert_eq!(get(&a, "kl_fixture"), Some(Value::Bool(true)));
    assert_eq!(get(&a, "kl_bend_balance"), Some(Value::Bool(true)));
    assert_eq!(get(&a, "curl_term"), Some(Value::Bool(true)));
    assert_eq!(get(&a, "propeller_term"), Some(Value::Bool(true)));
    assert_eq!(get(&a, "min_bp"), Some(Value::Uint(6)));
    assert_eq!(get(&a, "k_rep"), Some(Value::Float(6000.0)));
}

#[test]
fn a_non_adopted_set_says_so_in_its_provenance_block() {
    let mut f = Flags::adopted();
    f.capsules = false;
    let lines = provenance_lines(&f);
    assert!(lines[0].contains("NON-ADOPTED"), "{lines:?}");
    assert!(lines[0].contains("NOT an adopted-path result"), "{lines:?}");
    assert!(lines.iter().any(|l| l.contains("capsules") && l.contains("false")), "{lines:?}");
    // And the case-rebuilding note appears only for min_bp.
    let mut g = Flags::adopted();
    g.min_bp = 8;
    assert!(provenance_lines(&g).iter().any(|l| l.contains("rebuilds the case")));
    assert!(!provenance_lines(&f).iter().any(|l| l.contains("rebuilds the case")));
}

#[test]
fn a_saved_parameter_file_reloads_through_the_real_config_reader() {
    // What the app writes, the CLI's --config must read, and it must mean
    // the same flags.
    let mut f = Flags::adopted();
    f.k_stack_scale = 0.2;
    f.capsules = false;
    f.capsule_chain_local = false;
    f.k_diagonal_bend = None;
    f.kl_stem_k = Some(1.0e4);

    let text = to_config_toml(&f);
    assert!(text.contains("[flags]"), "{text}");
    assert!(text.starts_with("# RNAtwine NON-ADOPTED"), "the file must lead with provenance");

    let cfg = rnatwine_core::config::Config::from_toml(&text).expect("must reload");
    assert_eq!(cfg.flags, f, "a saved parameter set changed meaning on reload");

    // And an adopted set round-trips too, still labelled as adopted.
    let a = Flags::adopted();
    let ta = to_config_toml(&a);
    assert!(ta.starts_with("# RNAtwine ADOPTED-PATH"));
    assert_eq!(rnatwine_core::config::Config::from_toml(&ta).expect("reload").flags, a);
}

#[test]
fn a_saved_parameter_file_carries_no_run_or_constants_section() {
    // `[run]` would carry this machine's paths into a shared file, and
    // `[constants]` can only restate a compiled value.
    let text = to_config_toml(&Flags::adopted());
    let doc: toml::Table = text.parse().expect("valid TOML");
    let sections: Vec<&String> = doc.keys().collect();
    assert_eq!(sections, vec!["flags"], "{sections:?}");
}

#[test]
fn every_group_has_at_least_one_knob_and_a_blurb() {
    for g in Group::ALL {
        assert!(
            knobs().iter().any(|k| k.group == g),
            "group {:?} is offered with no knobs in it",
            g
        );
        assert!(!g.title().is_empty() && !g.blurb().is_empty(), "{g:?}");
    }
}

#[test]
fn the_clamp_range_contains_the_adopted_value_for_every_knob() {
    // A range that excludes the standing value would make "reset to adopted"
    // unreachable by dragging.
    let a = Flags::adopted();
    for k in knobs() {
        match (&k.kind, get(&a, k.name())) {
            (Kind::Num { min, max, .. }, Some(Value::Float(v))) => {
                assert!(*min <= v && v <= *max, "{}: adopted {v} outside [{min}, {max}]", k.name());
            }
            (Kind::OptNum { min, max, default_value, .. }, Some(Value::OptFloat(v))) => {
                let v = v.unwrap_or(*default_value);
                assert!(*min <= v && v <= *max, "{}: adopted {v} outside [{min}, {max}]", k.name());
            }
            (Kind::Int { min, max }, Some(Value::Uint(v))) => {
                assert!(*min <= v && v <= *max, "{}: adopted {v} outside [{min}, {max}]", k.name());
            }
            _ => {}
        }
    }
}

#[test]
fn no_assembly_writes_byte_identically_to_the_flags_only_config() {
    // A design with no assembly must save exactly the file it always saved: the new
    // parameter is additive or it is a regression in every existing workflow.
    let f = Flags::adopted();
    assert_eq!(to_config_toml_with(&f, None), to_config_toml(&f));
}

#[test]
fn a_written_assembly_block_reloads_as_the_same_spec() {
    use rnatwine_core::config::Config;
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let spec = AssemblySpec {
        copies: 3,
        joins: (0..3)
            .map(|k| Join {
                a: JoinSite { copy: k, site: "1".into() },
                b: JoinSite { copy: (k + 1) % 3, site: "1".into() },
            })
            .collect(),
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let text = to_config_toml_with(&Flags::adopted(), Some(&spec));
    let back = Config::from_toml(&text).expect("the app's own output must reload");
    assert_eq!(back.assembly.as_ref(), Some(&spec));
    assert_eq!(back.flags, Flags::adopted(), "the flags must survive the extra block");
}
