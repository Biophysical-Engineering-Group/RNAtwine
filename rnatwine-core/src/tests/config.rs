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
curl_scale       = 0.05
propeller_term   = true
propeller_scale  = 0.15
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
    assert_eq!(c.flags.curl_scale, 0.05);
    assert_eq!(c.flags.propeller_scale, 0.15);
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
fn the_legacy_set_differs_from_the_adopted_set_in_exactly_forty_four_fields() {
    // The Python-parity contract: five template/ramp flags, the crossover rest
    // source, the export crossover closure, the export stack fit, the covalent
    // wall, the seam stack step, the flank cage, the all-atom steric relief, the two
    // adopted stiffness-hierarchy terms and the three physics values the references were
    // generated under. `curvature_wall` is NOT here: it is off in both sets, being
    // opt-in, and `ss_linker_free` is off in both for the same reason.
    // `duplex_rest_source` IS here: the adopted set takes a grossly misplaced pair's
    // rests from A-form, the legacy set keeps the built lengths. `dom_bend` IS here: the
    // reduced pre-solve is an adopted default and is pinned OFF in the parity set, since
    // the Python references were generated with no pre-solve. `motif_lock` IS here for
    // the same reason: it is an adopted default and the references predate the design
    // export entirely. `assembly_place_all_joins` IS here: an adopted default, pinned OFF
    // so the earlier placement stays reachable. `loop_roles_default`
    // IS here: the adopted rule asks for a role for loops drawn wider than the clasp, the
    // legacy set closes every loop as the Python did. `assembly_junction_states` IS here: dimers solve their junction
    // states in the adopted set, the legacy set keeps every junction drawn. `clasp_scale` IS
    // here: clasp hinges are weak in the adopted set, uniform in the legacy one.
    // `axis_bend_onset_deg` and `stall_kicks` ARE here: progressive helix stiffening and stall
    // kicks are adopted, the legacy set stays harmonic and never kicks. `curl_polish` IS here:
    // the adopted set polishes a curl stall, the legacy set does not; and `akl_unit`: the
    // adopted export places alpha-kissing-loop arms, the legacy one does not.
    // `propeller_scale` IS here: 0.15 adopted, the legacy set pinned at the 0.25 its
    // references carry. `assembly_facing` and `xo_stage` ARE here: the facing dimer placement
    // and the final crossover stage are adopted, the legacy set places by the join fit and
    // runs one relax. `propeller_live_shaft` IS here: the adopted set reads each propeller
    // shaft from the current coordinates, the references were generated with it fixed at
    // build. `assembly_symmetric` IS here: rings are solved exactly symmetric in the adopted
    // set, the legacy set solves every copy on its own. `assembly_belt` IS here: a ring starts
    // on a belt about its join's axis in the adopted set, at the walk in the legacy one.
    // `kl_cage_ramp_converge` IS here: an assembly's ramp stages converge in the adopted set and
    // stop at their cap in the legacy one. `kl_coax_axis` IS here: the adopted KL coaxial
    // restraint reads the stems' helix axes, the legacy one the centroid angle (unpinned until
    // 2026-10-17, it moved the legacy 3HT off its golden from 2026-09-26). `curl_frozen_axis` is
    // NOT here: off in both, one consistent curl gradient for every set (2026-10-17).
    // `assembly_join_stack` IS here: every inter-copy duplex join stacks across its nicks in the
    // adopted set (2026-10-17), the legacy set keeps each join a helix of its own.
    // `natural_junction` and `nick_bend_scale` ARE here (H1, batch 5b): crossovers at natural
    // junctions leave the crossover family and true nicks bend at 0.1 of the helix's EI in the
    // adopted set; the legacy set keeps every crossover in the family and every seam at the
    // helix's EI, as the references were generated. `kl_template` IS here (H2, batch 5b-2): the
    // adopted six-pair KL motif holds its stems at 7PTQ's tilt on the model's own helix
    // (`tilted`); the legacy set keeps the deposited template (`deposit`). A
    // forty-fifth means an adopted default leaked into the legacy set
    // (or the reverse); a missing one means a legacy pin was dropped and a moved default
    // now moves the goldens.
    let (a, l) = (Flags::adopted(), Flags::legacy_python());
    let mut differ: Vec<&str> =
        FLAGS.iter().filter(|s| (s.get)(&a) != (s.get)(&l)).map(|s| s.name).collect();
    differ.sort_unstable();
    assert_eq!(
        differ,
        [
            "akl_unit",
            "assembly_belt",
            "assembly_expand",
            "assembly_facing",
            "assembly_join_stack",
            "assembly_junction_states",
            "assembly_palindromic_sites",
            "assembly_place_all_joins",
            "assembly_symmetric",
            "axis_bend",
            "axis_bend_onset_deg",
            "backbone_wall",
            "capsule_chain_local",
            "clasp_scale",
            "coaxial_seam_stack",
            "crossover_rest_source",
            "crossover_uncapped",
            "crossover_unit",
            "curl_polish",
            "curl_scale",
            "dom_bend",
            "duplex_rest_source",
            "k_diagonal_bend",
            "k_stack_scale",
            "kl_bkl_motif",
            "kl_cage_ramp",
            "kl_cage_ramp_converge",
            "kl_coax_axis",
            "kl_flank_motif",
            "kl_template",
            "kl_template_source",
            "kl_weld_motif",
            "loop_roles_default",
            "motif_lock",
            "motif_lock_validate",
            "natural_junction",
            "nick_bend_scale",
            "propeller_live_shaft",
            "propeller_scale",
            "stack_fit",
            "stall_kicks",
            "steric_relief",
            "twist_axis",
            "xo_stage",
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
    assert_eq!(a.curl_scale, 0.05);
    assert_eq!(l.propeller_scale, 0.25);
    assert_eq!(a.propeller_scale, 0.15);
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
    // `axis_bend` (two-sided axis-curvature harmonic) has none either: 109.
    // `ss_linker_free` (softened one-sided single-stranded steps) has none either: 110.
    // `crossover_uncapped` (crossover angle term without its cap) has none either: 111.
    // `rigid_seed` (bounded rigid-body seed before the fold) has none either: 112.
    // `rigid_seed_maxiter` (its iteration budget) has none either: 113.
    // `rigid_seed_merge_stacked` (fuse adjacent stacks into one seed body): 114.
    // `twist_band` (harmonic only inside the deposit twist band) has none either: 115.
    // `rigid_stage` (staged rigid-body drive before the fold) has none either: 116.
    // `rigid_stage_maxiter` (its per-stage iteration budget) has none either: 117.
    // `rigid_stage_schedule` (which cage schedule it walks) has none either: 118.
    // `dom_bend` (domain-bend drive before the fold) has none either: 119.
    // `dom_bend_maxiter` (its per-stage iteration budget) has none either: 120.
    // `dom_bend_schedule` (which cage schedule it walks) has none either: 121.
    // `bend_polish` (per-stack bending relax before the continuations): 122.
    // `bend_polish_maxiter` (its iteration budget) has none either: 123.
    // `dom_bend_precondition` (length scales for the reduced solves): 124.
    // `dom_bend_stage_stall` (relative-progress exit for one stage): 125.
    // `motif_lock` (hold a declared motif at its own exported geometry): 126.
    // `motif_lock_unpaired` (widen it to cells declaring no pairing): 127.
    // `akl_unit` (the alpha-kissing-loop half-unit in the export): 128.
    // `dom_bend_copy_domain` (one rigid domain per assembled copy): 129.
    // `assembly_strain_report` (solve one free copy for the per-copy strain figure): 130.
    // `motif_lock_validate` (refuse a cage whose declared geometry is unphysical): 131.
    // `motif_boundary_brace` (ideal-duplex rests where a cage meets its helix): 132.
    // `motif_capsule` (a steric envelope of the caged motif's own width): 133.
    // `assembly_expand` (a single ring starts from the principal-axis ring construction): 134.
    // `assembly_palindromic_sites` (join a half-declared palindromic loop): 135.
    // `assembly_join_duplex` (straight register for a synthesised join): 136.
    // `min_kl_bp` (closing-restraint floor, split off the stack floor): 137.
    // `assembly_join_parent_frame` (place an aKL partner by its parent helix): 138.
    // `akl_pairing_repair` (temporary: restore an alphaKL loop-out's pairing): 143.
    // (`min_kl_bp` retired 2026-09-26 - RETIRED_FLAGS - so the counts below drop by one.)
    // `assembly_clearance` (open seated copies to contact clearance): 144.
    // `kl_coax_axis` (KL stems restrained on their axes at the deposits' angle): 145.
    // `assembly_place_all_joins` (place each copy by all its joins to placed copies): 146.
    // (Nine more retired 2026-09-26 - RETIRED_FLAGS - the three `rigid_seed*`,
    // `assembly_clearance`, `assembly_stage_shells`, `assembly_join_parent_frame`,
    // `linker_rebuild`, `backbone_rest_ideal` and `akl_pairing_repair`: 137.)
    // `assembly_junction_states` (solve every stacking state of the junctions by a join): 138.
    // `propeller_live_shaft` (the propeller shaft read from the current coordinates): 139.
    // `clasp_scale`, `clasp_retighten` (the two-stage clasp fold): 141.
    // `clasp_isomer_other`, `axis_bend_onset_deg`, `stall_kicks`, `stall_kick_nm`: 145.
    // `curl_polish` (a stalled final relax continued with curl's exact gradient): 146.
    // `capsule_chain_local` (only capsules near each other along a chain may overlap): 147.
    // `junction_state_workers`, `junction_state_cut` (the conformer search side by side, and
    // its cut at the end of the rigid-body drive): 149.
    // `quick_start` (a relax from a supplied shape without the start-up stages): 150.
    // `assembly_facing`, `assembly_facing_offset_nm` (the facing dimer placement), `xo_stage`,
    // `xo_final`, `xo_bend_k`, `xo_propeller_offset_deg`, `xo_propeller_scale` (the final
    // crossover stage): 157.
    // `aptamer_motif` (a library aptamer at its reference deposit's geometry): 158.
    // `seat_drawn_cells` (a cell drawn between carried cells moved onto them): 159.
    // `assembly_symmetric` (an assembly solved as an exact ring): 160.
    // `assembly_belt`, `assembly_belt_radius_nm` (a ring started on a belt about its join's
    // axis): 162. `kl_cage_ramp_converge` (an assembly's ramp stages run to convergence): 163.
    // `clasp_joins` (a loop joined between copies counted as a clasp): 164.
    // `assembly_reference` retired, `assembly_strain_report` (the free copy's solve made
    // skippable): 164. `kl_break_test`, `kl_break_per_copy`, `kl_break_dg_scale` (loops that
    // can break): 167. `assembly_belt_chord` (a belt keeping the join fit's chord): 168.
    // `assembly_join_stack` (duplex joins between copies stacked across their nicks): 169.
    // `kl_context_select`, `kl_family` (four-pair loops chosen by context or declaration): 171.
    // `kl_hih_motif` (the pRNA hand-in-hand motif): 172. `assembly_strain_unbraced` (the
    // strain's references without braces at their joined sites): 173. `curl_frozen_axis` (the
    // Python's frozen-axis curl gradient, opt-in): 174. `natural_junction`, `nick_bend_scale`
    // (H1: natural junctions out of the crossover family; the seam bend at true nicks): 176.
    // `kl_template` (H2: the six-pair KL motif's geometry): 177.
    assert_eq!(FLAGS.len() + OUT_OF_SCOPE_FLAGS.len(), 177);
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
    // + curl_polish: 101, + capsule_chain_local: 102;
    // + junction_state_workers, junction_state_cut: 104, + quick_start: 105;
    // + assembly_facing, assembly_facing_offset_nm, xo_stage, xo_final, xo_bend_k,
    // xo_propeller_offset_deg, xo_propeller_scale: 112, + aptamer_motif: 113,
    // + seat_drawn_cells: 114, + assembly_symmetric: 115, + assembly_belt,
    // assembly_belt_radius_nm: 117, + kl_cage_ramp_converge: 118, + clasp_joins: 119;
    // - assembly_reference, + assembly_strain_report: 119; + kl_break_test,
    // kl_break_per_copy, kl_break_dg_scale: 122; + assembly_belt_chord: 123;
    // + assembly_join_stack: 124; + kl_context_select, kl_family: 126; + kl_hih_motif: 127;
    // + assembly_strain_unbraced: 128; + curl_frozen_axis: 129; + natural_junction,
    // nick_bend_scale: 131; + kl_template: 132.
    assert_eq!(fields.len(), 132, "the in-scope flag count moved");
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
            FlagValue::Text(t) if s.name == "kl_template" => {
                assert_ne!(t, "deposit");
                FlagValue::Text("deposit".to_string())
            }
            FlagValue::Text(t) if s.name == "curvature_scale" => {
                assert_ne!(t, "per_step");
                FlagValue::Text("per_step".to_string())
            }
            FlagValue::Text(t) if s.name == "rigid_stage_schedule" => {
                assert_ne!(t, "full");
                FlagValue::Text("full".to_string())
            }
            FlagValue::Text(t) if s.name == "dom_bend_schedule" => {
                assert_ne!(t, "full");
                FlagValue::Text("full".to_string())
            }
            FlagValue::Text(t) if s.name == "crossover_rest_target" => {
                assert_ne!(t, "deposit");
                FlagValue::Text("deposit".to_string())
            }
            FlagValue::Text(t) if s.name == "loop_roles_default" => {
                assert_ne!(t, "close");
                FlagValue::Text("close".to_string())
            }
            FlagValue::Text(t) if s.name == "assembly_junction_states" => {
                assert_ne!(t, "off");
                FlagValue::Text("off".to_string())
            }
            FlagValue::Text(t) if s.name == "clasp_isomer_other" => {
                assert_eq!(t, "", "every clasp closes as drawn by default");
                FlagValue::Text("1".to_string())
            }
            FlagValue::Text(t) if s.name == "kl_family" => {
                assert_eq!(t, "", "no family is declared by default");
                FlagValue::Text("1:aKL".to_string())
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
        130,
        "rendered {} keys; 130 in-scope flags render unconditionally \
             (132 minus the two reference paths, which are None here)",
        t.len()
    );
    let f = Flags {
        reference_dat: Some("a.dat".into()),
        reference_txt: Some("a.txt".into()),
        ..Flags::adopted()
    };
    assert_eq!(f.to_toml_table().len(), 132);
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
fn the_domain_bend_drive_refuses_a_zero_budget_and_a_second_pre_solve() {
    // A zero stage budget hands back the built geometry, which is what the flag being
    // off already expresses.
    let e = Config::from_toml("[flags]\ndom_bend = true\ndom_bend_maxiter = 0\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("dom_bend_maxiter = 0") && e.contains("dom_bend = false"), "{e}");
    // Two reduced pre-solves over overlapping coordinates: only the second's pose
    // reaches the continuations, so one handoff in the report would be dead.
    let e = Config::from_toml("[flags]\ndom_bend = true\nrigid_stage = true\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("dom_bend") && e.contains("rigid_stage"), "{e}");
    let c = Config::from_toml("[flags]\ndom_bend = true\n").expect("dom_bend alone");
    assert!(c.flags.dom_bend);
    assert_eq!(c.flags.dom_bend_maxiter, crate::solve::dombend::DOM_BEND_MAXITER);
    // The measured schedule on this model, not the one the upstream docstring asks for:
    // the three-domain design folds to E 9291 with 10 hard clashes under the ramp against
    // 21280 and 30 going straight to full strength, and on the panel "full" costs up to
    // +102.8% energy where "ramp" costs +5.6% on the same design.
    assert_eq!(c.flags.dom_bend_schedule, crate::solve::rigid::StageSchedule::Ramp);
    assert_eq!(Flags::adopted().dom_bend_schedule, crate::solve::rigid::StageSchedule::Ramp);
    // ON in the shipped sets, and pinned OFF in the parity set: the Python references were
    // generated with no reduced pre-solve.
    assert!(Flags::default().dom_bend);
    assert!(Flags::adopted().dom_bend);
    assert!(!Flags::legacy_python().dom_bend);
    assert_eq!(Flags::legacy_python().dom_bend_schedule, crate::solve::rigid::StageSchedule::Ramp);
}

#[test]
fn the_bending_polish_refuses_a_zero_budget_and_ships_off() {
    // A zero budget does not hand the stage's input back - the driver takes its first
    // iteration before testing the cap - so the run would move the structure by a step no
    // report describes as a stage. That is the refusal's reason.
    let e = Config::from_toml("[flags]\nbend_polish = true\nbend_polish_maxiter = 0\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("bend_polish_maxiter = 0") && e.contains("bend_polish = false"), "{e}");
    // Independent of the drive, as upstream's own hand-off is: it runs whether or not a
    // reduced pre-solve preceded it, so no combination of the two is refused.
    let c = Config::from_toml("[flags]\nbend_polish = true\n").expect("bend_polish alone");
    assert!(c.flags.bend_polish);
    assert_eq!(c.flags.bend_polish_maxiter, crate::solve::dombend::BEND_POLISH_MAXITER);
    // OFF in every shipped set: measured on the panel it raises the energy on four designs
    // and by three decades on one, and its bend block leaves the isometric regime.
    assert!(!Flags::default().bend_polish);
    assert!(!Flags::adopted().bend_polish);
    assert!(!Flags::legacy_python().bend_polish);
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
    // Written explicitly in the file AND true in the compiled defaults. The two have
    // disagreed before, and a file that omits the key reads as whatever the default is,
    // so a moved default would silently redefine what the shipped config means.
    assert!(flags.motif_lock, "adopted.toml must turn the declared-motif cage on");
    assert!(Flags::default().motif_lock, "and the compiled default must agree with it");
    assert!(
        std::fs::read_to_string(path).expect("readable").contains("motif_lock = true"),
        "adopted.toml must write the key, not inherit it from the default"
    );
    assert!(!flags.motif_lock_unpaired, "the population with no declared pairing stays off");
    assert!(!Flags::default().motif_lock_unpaired);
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
    assert!(!l.kl_cage_ramp_converge, "nor converged ramp stages");
    assert_eq!(l.crossover_rest_source, CrossoverRestSource::Inferred);
    assert!(!l.backbone_wall, "the references were generated without the covalent wall");
    assert!(!l.coaxial_seam_stack, "the references were generated with hinged seams");
    assert!(!l.kl_flank_motif, "the references were generated with free flanks");
    assert!(!l.steric_relief, "the references were generated with no steric relief");
    assert!(!l.axis_bend, "the references predate the axis-bend harmonic");
    assert!(!l.crossover_uncapped, "and the uncapped crossover angle term");
    assert!(!l.motif_lock, "and the design export the declared-motif cage reads");
    assert!(!l.propeller_live_shaft, "and each propeller shaft fixed at build");
    let restored = Flags {
        axis_bend: true,
        crossover_uncapped: true,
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
        propeller_scale: crate::units::PROPELLER_SCALE,
        // The last three: adopted defaults, pinned off in the parity set.
        dom_bend: true,
        motif_lock: true,
        motif_lock_validate: true,
        assembly_expand: true,
        assembly_palindromic_sites: true,
        assembly_place_all_joins: true,
        assembly_strain_report: true,
        loop_roles_default: crate::config::LoopRoleDefault::Ask,
        assembly_junction_states: crate::config::JunctionStates::Dimers,
        clasp_scale: 0.01,
        axis_bend_onset_deg: 2.2,
        stall_kicks: 3,
        curl_polish: true,
        akl_unit: true,
        capsule_chain_local: true,
        assembly_facing: true,
        xo_stage: true,
        propeller_live_shaft: true,
        assembly_symmetric: true,
        assembly_belt: true,
        kl_cage_ramp_converge: true,
        kl_coax_axis: true,
        assembly_join_stack: true,
        natural_junction: true,
        nick_bend_scale: 0.1,
        kl_template: crate::model::kl_library::KlTemplate::Tilted,
        ..l
    };
    assert_eq!(restored, Flags::adopted());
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
fn aform_duplex_rests_do_not_need_the_cage_ramp() {
    // The rest walk owns its stages: the pipeline enters the stage loop when a rest moves
    // OR a cage triggers, so a design with no caged loop still rides the fractions. The
    // pair was refused while the dependency was believed to run the other way.
    assert!(
        Config::from_toml("[flags]\nduplex_rest_source = \"aform\"\nkl_cage_ramp = false\n")
            .is_ok(),
        "the rest continuation is independent of the cage ramp"
    );
    assert!(Config::from_toml("[flags]\nduplex_rest_source = \"aform\"\n").is_ok());
}

#[test]
fn axis_bend_together_with_the_curvature_wall_is_refused() {
    // Both price the same observable, and their harmonics rest in different places.
    let e = Config::from_toml("[flags]\naxis_bend = true\ncurvature_wall = true\n").unwrap_err();
    let m = e.to_string();
    assert!(m.contains("axis_bend") && m.contains("curvature_wall"), "{m}");
    assert!(Config::from_toml("[flags]\naxis_bend = true\n").is_ok());
    // `axis_bend` is ON by default, so asking for the wall alone is asking for both and
    // is refused. The message says so, since the default is what the config did not
    // write; a config that wants the wall turns the harmonic off in the same table.
    let e = Config::from_toml("[flags]\ncurvature_wall = true\n").unwrap_err();
    let m = e.to_string();
    assert!(m.contains("axis_bend = false"), "the refusal must name the way out: {m}");
    assert!(Config::from_toml("[flags]\ncurvature_wall = true\naxis_bend = false\n").is_ok());
}

#[test]
fn the_declared_motif_widening_without_the_selection_is_refused() {
    // The widening names a population the selection never reads, so a config asking for
    // it alone would report a set of cells it never held. Refused at load, as every
    // contradictory combination is, and the message says both ways out.
    let e = Config::from_toml("[flags]\nmotif_lock = false\nmotif_lock_unpaired = true\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("motif_lock_unpaired") && e.contains("motif_lock = true"), "{e}");
    // And the pair is legal in the only order that does something.
    let c = Config::from_toml("[flags]\nmotif_lock = true\nmotif_lock_unpaired = true\n")
        .expect("the widening loads with the selection on");
    assert!(c.flags.motif_lock && c.flags.motif_lock_unpaired);
}

#[test]
fn ss_linker_free_without_the_backbone_wall_is_refused() {
    // The wall entry is where the freed step's only lower bound lives.
    let e =
        Config::from_toml("[flags]\nss_linker_free = true\nbackbone_wall = false\n").unwrap_err();
    let m = e.to_string();
    assert!(m.contains("ss_linker_free") && m.contains("backbone_wall"), "{m}");
    assert!(Config::from_toml("[flags]\nss_linker_free = true\n").is_ok());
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
    assert_eq!(Flags::legacy_python().assembly_junction_states, JunctionStates::Off);
    for n in JunctionStates::NAMES {
        assert_eq!(JunctionStates::parse(n).expect("a name").as_str(), n);
    }
    assert!(JunctionStates::parse("true").is_err());
}

#[test]
fn the_clasp_fold_refuses_a_retightening_with_nothing_softened_and_a_scale_outside_0_1() {
    let e = Config::from_toml("[flags]\nclasp_scale = 1.0\nclasp_retighten = true\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("clasp_retighten") && e.contains("clasp_scale"), "{e}");
    assert!(Config::from_toml("[flags]\nclasp_scale = 1.0\n").is_ok(), "the hinge rule turned off");
    for bad in ["0.0", "-0.5", "1.5"] {
        let e =
            Config::from_toml(&format!("[flags]\nclasp_scale = {bad}\nclasp_retighten = false\n"))
                .unwrap_err()
                .to_string();
        assert!(e.contains("outside (0, 1]"), "{bad}: {e}");
    }
    // Shipped: the two-stage fold at a quarter stiffness; the parity set folds in one stage.
    let a = Flags::adopted();
    assert!((a.clasp_scale - 0.01).abs() < 1e-12 && !a.clasp_retighten);
    let l = Flags::legacy_python();
    assert!(l.clasp_scale == 1.0 && !l.clasp_retighten);
}

#[test]
fn the_axis_bend_onset_and_stall_kicks_refuse_values_that_mean_nothing() {
    for bad in ["-1.0", "nan"] {
        let t = format!("[flags]\naxis_bend_onset_deg = {bad}\n");
        if let Ok(tbl) = t.parse::<toml::Table>() {
            let e = Config::from_toml(&t).map(|_| ()).unwrap_err().to_string();
            assert!(e.contains("axis_bend_onset_deg"), "{bad}: {e}");
            drop(tbl);
        }
    }
    let e = Config::from_toml("[flags]\nstall_kicks = 2\nstall_kick_nm = 0.0\n")
        .unwrap_err()
        .to_string();
    assert!(e.contains("stall_kick_nm") && e.contains("stall_kicks"), "{e}");
    assert!(Config::from_toml("[flags]\nstall_kicks = 0\nstall_kick_nm = 0.0\n").is_ok());
    assert!(Config::from_toml("[flags]\naxis_bend_onset_deg = 0.0\n").is_ok(), "0 is harmonic");
    let a = Flags::adopted();
    assert!((a.axis_bend_onset_deg - 2.2).abs() < 1e-12 && a.stall_kicks == 3);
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
fn the_curl_polish_refuses_a_model_without_curl() {
    let e = Config::from_toml("[flags]\ncurl_term = false\n").expect_err("adopted polish, no curl");
    let e = e.to_string();
    assert!(e.contains("curl_polish") && e.contains("curl_term = false"), "{e}");
    assert!(Config::from_toml("[flags]\ncurl_term = false\ncurl_polish = false\n").is_ok());
    assert!(Flags::adopted().curl_polish && !Flags::legacy_python().curl_polish);
}

#[test]
fn the_chain_local_capsule_rule_refuses_a_model_without_capsules() {
    let e =
        Config::from_toml("[flags]\ncapsules = false\n").expect_err("adopted rule, no capsules");
    let e = e.to_string();
    assert!(e.contains("capsule_chain_local") && e.contains("capsules = false"), "{e}");
    assert!(Config::from_toml(
        "[flags]\ncapsules = false\ncapsule_chain_local = false\nmotif_capsule = false\n"
    )
    .is_ok());
}

#[test]
fn the_final_crossover_stage_changes_the_four_stage_flags_and_nothing_else() {
    let a = Flags::adopted();
    assert!(a.xo_stage && !a.xo_final);
    let f = a.final_stage().expect("adopted runs the final stage");
    assert!(f.xo_final && !f.xo_stage && !f.dom_bend);
    assert_eq!(f.propeller_scale, a.xo_propeller_scale);
    let back = Flags {
        xo_stage: true,
        xo_final: false,
        dom_bend: a.dom_bend,
        propeller_scale: a.propeller_scale,
        ..f
    };
    assert_eq!(format!("{back:?}"), format!("{a:?}"));
    assert!(Flags { xo_stage: false, ..a }.final_stage().is_none());
    assert!(Flags::legacy_python().final_stage().is_none(), "the legacy path has no final stage");
}

#[test]
fn a_final_stage_inside_itself_and_bad_stage_values_are_refused() {
    let a = Flags::adopted();
    assert!(Flags { xo_final: true, ..a.clone() }.check_combinations().is_err());
    assert!(Flags { xo_bend_k: -1.0, ..a.clone() }.check_combinations().is_err());
    assert!(Flags { xo_propeller_scale: f64::NAN, ..a.clone() }.check_combinations().is_err());
    assert!(Flags { assembly_facing_offset_nm: Some(0.0), ..a.clone() }
        .check_combinations()
        .is_err());
    assert!(Flags { assembly_facing_offset_nm: Some(4.0), ..a.clone() }
        .check_combinations()
        .is_ok());
    assert!(a.check_combinations().is_ok());
}
