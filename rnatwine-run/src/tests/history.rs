use super::*;
use rnatwine_core::analysis::report::{
    Clash, DomainPose, KlDetail, PoseDomainSource, StepSplit, StepStats,
};

/// A pose over no domains — history cares about the scalar fields, not this one.
fn empty_pose() -> DomainPose {
    DomainPose {
        source: PoseDomainSource::SequenceThirds,
        domains: Vec::new(),
        pair_angles_deg: Vec::new(),
        rg_nm: 0.0,
        span_nm: 0.0,
    }
}

/// A step split over no steps — history cares about the scalar fields, not this one.
fn empty_step_split() -> StepSplit {
    let z = StepStats::of(&mut [], 0.0);
    StepSplit { helical: z, linker: z }
}

fn report(n_nt: usize, energy: f64, term: Termination, kl: Vec<KlDetail>) -> RelaxationReport {
    RelaxationReport {
        pose: empty_pose(),
        pose_built: empty_pose(),
        pose_thirds: (empty_pose(), empty_pose()),
        curvature_deg: Vec::new(),
        curvature_built_deg: Vec::new(),
        curvature_exceed_built: (0, 0),
        curvature_exceed_relaxed: (0, 0),
        n_nt,
        energy_final: energy,
        converged: term == Termination::Converged,
        termination: term,
        grad_inf_pn: 1e-4,
        grad_ratio: 1e-6,
        stalled: false,
        ratio_unmeasured: false,
        n_iter: 1000,
        rmsd_nm: 0.5,
        max_disp_nm: 1.0,
        crossover_min_ang: f64::NAN,
        crossover_max_ang: f64::NAN,
        crossover_n: 0,
        crossover_built_nm: f64::NAN,
        crossover_rest_nm: f64::NAN,
        duplex_rest_retargeted: 0,
        duplex_rest_max_move_nm: 0.0,
        duplex_rest_motif_owned: 0,
        duplex_rest_boundary: 0,
        covalent_n: 0,
        covalent_outside_built: 0,
        covalent_outside_relaxed: 0,
        covalent_max_nm: f64::NAN,
        step_abs_built: empty_step_split(),
        step_abs_relaxed: empty_step_split(),
        kl,
        unpaired_kl: Vec::new(),
        kl_left_open: Vec::new(),
        stacks_total: 8,
        stacks_disturbed: 1,
        worst_rise_change_nm: 0.01,
        rise_change_nm: vec![0.0; 8],
        net_twist_deviation_deg: vec![0.0; 8],
        winding_defects: 0,
        steps: Default::default(),
        n_clashes_045: 2,
        barriers: Vec::new(),
        closest_nonbonded_nm: 0.4,
        clash_pairs: vec![Clash { i: 0, j: 5, d_nm: 0.4 }],
        kl_gap_target_ang: 10.222,
        kl_reference_source: "constants",
    }
}

fn kl_detail(key: &str, gap: f64, twist: f64, formed: bool) -> KlDetail {
    KlDetail {
        key: key.to_string(),
        gap_ang: gap,
        twist_error_deg: twist,
        formed,
        was_closed: false,
        reference: "constants",
        gap_target_ang: 10.222,
    }
}

fn entry(design: &str, flags: Flags, n: usize, energy: f64, term: Termination) -> Entry {
    let rows: Vec<[f64; 3]> = (0..n).map(|i| [i as f64, 0.0, 0.0]).collect();
    let pos = Positions::from_rows(&rows);
    Entry {
        id: 0,
        design: design.to_string(),
        arm: knobs::arm_label(&flags),
        adopted: knobs::is_adopted(&flags),
        flags,
        pos: pos.clone(),
        pos_built: pos,
        report: report(n, energy, term, vec![kl_detail("0_3", 10.031, 17.2, false)]),
        energy,
        build_s: 0.05,
        solve_s: 1.0,
    }
}

#[test]
fn a_re_run_does_not_destroy_the_previous_result() {
    // After a second solve, the first is still retrievable with its own
    // flags, coordinates and report.
    let mut h = History::new();
    let a = h.push(entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged), None);
    let mut f2 = Flags::adopted();
    f2.curl_scale = 1.0;
    let b = h.push(entry("demo", f2, 20, 91.0, Termination::Converged), Some(a));

    assert_eq!(h.len(), 2);
    let first = h.get(a).expect("the first run survived the second");
    assert!((first.energy - 96.1).abs() < 1e-12);
    assert!(knobs::is_adopted(&first.flags));
    let second = h.get(b).expect("second");
    assert!((second.flags.curl_scale - 1.0).abs() < 1e-12);
    assert_eq!(h.previous_to(b).map(|e| e.id), Some(a));
}

#[test]
fn the_ring_is_bounded_and_drops_the_oldest() {
    let mut h = History::new();
    for _ in 0..CAPACITY + 5 {
        h.push(entry("demo", Flags::adopted(), 20, 1.0, Termination::Converged), None);
    }
    assert_eq!(h.len(), CAPACITY);
    assert_eq!(h.evicted, 5);
    // Ids keep counting, so a label a user has read stays meaningful.
    assert_eq!(h.entries().first().expect("first").id, 6);
    assert_eq!(h.latest().expect("latest").id, CAPACITY + 5);
}

#[test]
fn the_pinned_entry_is_never_evicted() {
    // The pinned entry is on screen and must never be evicted.
    let mut h = History::new();
    let pinned = h.push(entry("demo", Flags::adopted(), 20, 1.0, Termination::Converged), None);
    for _ in 0..CAPACITY * 2 {
        h.push(entry("demo", Flags::adopted(), 20, 2.0, Termination::Converged), Some(pinned));
    }
    assert_eq!(h.len(), CAPACITY);
    assert!(h.get(pinned).is_some(), "the pinned entry was evicted");
}

#[test]
fn a_full_history_of_the_largest_design_stays_inside_a_few_megabytes() {
    let mut h = History::new();
    for _ in 0..CAPACITY {
        h.push(entry("big", Flags::adopted(), 2960, 1.0, Termination::Converged), None);
    }
    let mb = h.bytes() as f64 / 1e6;
    assert!(mb < 4.0, "a full history costs {mb:.2} MB, which is more than budgeted");
    assert!(mb > 1.0, "the estimate reads {mb:.2} MB — too low to be measuring the coordinates");
}

#[test]
fn the_comparison_reports_all_four_metrics_for_both_runs() {
    // Energy alone is not a comparison.
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let mut f = Flags::adopted();
    f.k_stack_scale = 0.2;
    let b = entry("demo", f, 20, 91.0, Termination::Converged);
    let c = compare(&a, &b);
    let names: Vec<&str> = c.metrics.iter().map(|m| m.name).collect();
    for want in [
        "KLs formed (twist register)",
        rnatwine_core::analysis::report::HARD_CLASHES_METRIC,
        "RMSD from built, nm",
        "stacks disturbed",
        "termination",
        "energy, pN*nm",
    ] {
        assert!(names.contains(&want), "the comparison omits {want}: {names:?}");
    }
    // Energy is LAST in the reading order.
    assert_eq!(names.last(), Some(&"energy, pN*nm"));
    // The parameter change is named.
    assert_eq!(c.flag_changes.len(), 1);
    assert!(c.flag_changes[0].starts_with("k_stack_scale:"), "{:?}", c.flag_changes);
}

#[test]
fn the_kl_table_shows_gap_and_twist_and_never_the_boolean_alone() {
    // A table showing only `formed` would show two runs looking
    // identically broken when one had moved every gap.
    let a = entry("design_a", Flags::adopted(), 20, 3289.0, Termination::Converged);
    let mut b = entry("design_a", Flags::adopted(), 20, 3200.0, Termination::Converged);
    b.report.kl = vec![kl_detail("0_3", 10.5, 40.0, false)];
    let c = compare(&a, &b);
    assert_eq!(c.kl.len(), 1);
    let k = &c.kl[0];
    assert!((k.gap_a - 10.031).abs() < 1e-9 && (k.gap_b - 10.5).abs() < 1e-9);
    assert!((k.twist_a - 17.2).abs() < 1e-9 && (k.twist_b - 40.0).abs() < 1e-9);
    // Both read `not formed`, and the text must still show the two gaps
    // differ.
    assert!(!k.formed_a && !k.formed_b);
    let t = c.text();
    assert!(t.contains("10.031") && t.contains("10.500"), "{t}");
    assert!(t.contains("17.20") && t.contains("40.00"), "{t}");
    assert!(t.contains("TWIST REGISTER"), "the caveat must be in the text: {t}");
}

#[test]
fn a_capped_or_abnormal_run_is_flagged_as_not_a_minimum() {
    // Capped is not converged.
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let mut f = Flags::adopted();
    f.plain_maxiter = 10;
    let b = entry("demo", f, 20, 500.0, Termination::IterationCap);
    let c = compare(&a, &b);
    let caveat = c.caveat.expect("a capped arm must carry a caveat");
    assert!(caveat.contains("iteration_cap"), "{caveat}");
    assert!(caveat.contains("not a minimum"), "{caveat}");
    // Termination is in the metric table for both.
    let t = c.metrics.iter().find(|m| m.name == "termination").expect("row");
    assert_eq!((t.a.as_str(), t.b.as_str()), ("converged", "iteration_cap"));
    assert!(t.changed);
}

#[test]
fn a_stalled_converged_arm_carries_the_qualifier_and_the_caveat() {
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let mut f = Flags::adopted();
    f.kl_cage_ramp = false;
    // Adopted `aform` requires the ramp (it is what walks a retargeted rest), so pin
    // the built rests here rather than build a flag set the loader would refuse.
    f.duplex_rest_source = rnatwine_core::io::elastic_build::DuplexRestSource::Built;
    let mut b = entry("demo", f, 20, 24957.4, Termination::Converged);
    b.report.stalled = true;
    b.report.grad_ratio = 9.22e-5;
    let c = compare(&a, &b);
    let t = c.metrics.iter().find(|m| m.name == "termination").expect("row");
    assert_eq!(t.a.as_str(), "converged");
    assert_eq!(t.b.as_str(), "converged (stalled: grad ratio 9.2e-5)");
    assert!(t.changed);
    let caveat = c.caveat.expect("a stalled arm must carry a caveat");
    assert!(caveat.contains("stalled"), "{caveat}");
    assert!(caveat.contains("suspect"), "{caveat}");
}

#[test]
fn comparing_two_designs_says_so_rather_than_producing_a_table() {
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let b = entry("design_a", Flags::adopted(), 30, 3289.0, Termination::Converged);
    let c = compare(&a, &b);
    let caveat = c.caveat.expect("caveat");
    assert!(caveat.contains("DIFFERENT DESIGNS"), "{caveat}");
    assert!(caveat.contains("nucleotide counts"), "{caveat}");
}

#[test]
fn a_min_bp_change_is_flagged_as_two_topologies() {
    // The knob that reaches `build_case`. An A/B across it is not a
    // parameter comparison in the same sense as the others.
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let mut f = Flags::adopted();
    f.min_bp = 8;
    let b = entry("demo", f, 20, 90.0, Termination::Converged);
    let caveat = compare(&a, &b).caveat.expect("caveat");
    assert!(caveat.contains("min_bp"), "{caveat}");
    assert!(caveat.contains("TOPOLOGIES"), "{caveat}");
}

#[test]
fn identical_flags_are_called_out_rather_than_left_to_look_like_a_result() {
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let b = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let c = compare(&a, &b);
    assert!(c.flag_changes.is_empty());
    assert!(c.caveat.expect("caveat").contains("IDENTICAL flags"));
}

#[test]
fn loops_are_paired_by_key_not_by_position() {
    // `min_bp` can change which loops are scored. A positional pairing would
    // then compare one loop's gap against a different loop's.
    let mut a = entry("x", Flags::adopted(), 20, 1.0, Termination::Converged);
    a.report.kl = vec![kl_detail("0_3", 10.0, 5.0, true), kl_detail("1_4", 11.0, 30.0, false)];
    let mut b = entry("x", Flags::adopted(), 20, 1.0, Termination::Converged);
    b.report.kl = vec![kl_detail("1_4", 12.0, 31.0, false)];
    let c = compare(&a, &b);
    assert_eq!(c.kl.len(), 1, "only the common loop is paired");
    assert_eq!(c.kl[0].key, "1_4");
    assert!((c.kl[0].gap_a - 11.0).abs() < 1e-9, "paired against the wrong loop");
    assert!(c.caveat.expect("caveat").contains("different loop sets"));
}

#[test]
fn the_arm_label_records_the_deviation_at_solve_time() {
    let mut f = Flags::adopted();
    f.curl_scale = 1.0;
    let e = entry("demo", f, 20, 1.0, Termination::Converged);
    assert!(e.arm.contains("curl_scale"), "{}", e.arm);
    assert!(!e.adopted);
    let a = entry("demo", Flags::adopted(), 20, 1.0, Termination::Converged);
    assert_eq!(a.arm, "adopted");
    assert!(a.adopted);
}

#[test]
fn an_energy_delta_across_two_objectives_is_labelled_as_not_a_ranking() {
    // A physics-flag change can flip the sign of the energy delta vs. the raw value; shown unqualified this would rank the arms backwards.
    let a = entry("design_a", Flags::adopted(), 20, 3289.9887, Termination::Converged);
    let mut f = Flags::adopted();
    f.kl_register_scale = 0.5;
    let b = entry("design_a", f, 20, 3193.8033, Termination::Converged);
    let c = compare(&a, &b);
    assert!(c.energy_incomparable, "a physics-flag change must flag the energy");
    let t = c.text();
    assert!(t.contains("not a quality ranking"), "{t}");
    // The caveat must name the mechanism, not just refuse the number: a
    // rescore under one objective can reverse the sign of the delta.
    assert!(
        t.contains("baseline objective") && t.contains("opposite sign"),
        "the caveat must name the mechanism: {t}"
    );
}

#[test]
fn an_iteration_cap_change_leaves_the_energy_comparable() {
    // `plain_maxiter` moves where the solver stops, not what it minimises,
    // so the two energies are two values of one function.
    let a = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let mut f = Flags::adopted();
    f.plain_maxiter = 100;
    let b = entry("demo", f, 20, 500.0, Termination::IterationCap);
    let c = compare(&a, &b);
    assert!(!c.energy_incomparable, "an iteration-cap change does not change the objective");
    assert!(!c.text().contains("not a quality ranking"));
}

#[test]
fn the_ab_row_comes_from_the_ported_machinery() {
    // The row must be what `AbRow::from_report` produces, and its summary
    // must carry the four metrics.
    let e = entry("demo", Flags::adopted(), 20, 96.1, Termination::Converged);
    let row = e.ab_row();
    let want = AbRow::from_report("demo", &e.arm, e.solve_s, &e.report, &e.pos_built, &e.pos);
    assert_eq!(row, want);
    let s = row.summary();
    for token in ["KLs", "clashes", "RMSD", "stacks", "E "] {
        assert!(s.contains(token), "the ported summary omits {token}: {s}");
    }
}
