use super::*;

#[test]
fn a_fold_runs_through_its_stage_kinds_in_order() {
    let at = |l: &str, w: f32| fold_fraction(l, w);
    assert_eq!(at("(not a stage)", 0.5), 0.0);
    assert!(at("rigid-body drive, stage 1 of 5", 0.0).abs() < 1e-6);
    let drive_end = at("rigid-body drive, stage 5 of 5", 1.0);
    assert!((drive_end - 0.12).abs() < 1e-6, "{drive_end}");
    // Each later kind starts where the earlier ones end, whether or not they ran.
    assert!((at("staged relax, stage 1 of 4", 0.0) - 0.12).abs() < 1e-6);
    assert!((at("final relax", 0.0) - 0.40).abs() < 1e-6);
    assert!((at("final relax", 1.0) - 0.92).abs() < 1e-6);
    assert!((at("negative-curvature check", 1.0) - 1.0).abs() < 1e-6);
    // Within a kind of numbered stages, a stage is its share of the kind.
    let s2 = at("staged relax, stage 2 of 4", 0.5);
    assert!((s2 - (0.12 + 0.12 * 1.5 / 4.0)).abs() < 1e-6, "{s2}");
    // A prefixed label reads as its stage.
    assert_eq!(at("conformer 3 of 8, final relax", 0.5), at("final relax", 0.5));
}

#[test]
fn the_run_never_counts_a_stage_twice_and_reaches_one_at_its_last() {
    let mut g = RunGauge { fold: (0, 2), stage: "final relax".into(), ..RunGauge::default() };
    let first = g.fraction(1.0);
    assert!((first - 0.46).abs() < 1e-6, "the first of two folds is half the solve: {first}");
    g.fold = (1, 2);
    g.stage = "negative-curvature check".into();
    assert!((g.fraction(1.0) - 1.0).abs() < 1e-6);
}

#[test]
fn parts_take_their_weight_and_a_batch_counts_what_has_finished() {
    // Reference solve (1), relax (8), cut-copy reference (1).
    let mut g = RunGauge::default();
    g.declare(vec![(part::REFERENCE, 1.0), (part::RELAX, 8.0), (part::CUT_COPY, 1.0)]);
    g.stage = "final relax".into();
    assert!((g.fraction(1.0) - 0.092).abs() < 1e-6, "{}", g.fraction(1.0));
    g.enter(part::RELAX);
    assert!((g.fraction(0.0) - 0.1).abs() < 1e-6, "the relax begins after the reference");
    // Seven starts, all at once, the lead halfway through its final relax.
    let lead = RunGauge { stage: "final relax".into(), fold: (0, 1), ..RunGauge::default() };
    g.batch = Some(Batch {
        done: 0,
        spent: 0.0,
        n: 7,
        at_once: 7,
        lead: Box::new(lead.clone()),
        running: None,
    });
    let half_fold = fold_fraction("final relax", 0.5);
    assert!((g.fraction(0.5) - (0.1 + 0.8 * half_fold)).abs() < 1e-6);
    // Two at a time, four of seven done, the lead at its start: 4/7 of the batch.
    let fresh = Box::new(RunGauge::default());
    g.batch = Some(Batch { done: 4, spent: 4.0, n: 7, at_once: 2, lead: fresh, running: None });
    assert!((g.fraction(0.0) - (0.1 + 0.8 * 4.0 / 7.0)).abs() < 1e-5);
    // The lead's own parts count: halfway through its second of two equal parts.
    let mut nested = RunGauge::default();
    nested.declare(vec![("a", 1.0), ("b", 1.0)]);
    nested.enter("b");
    g.batch = Some(Batch {
        done: 0,
        spent: 0.0,
        n: 1,
        at_once: 1,
        lead: Box::new(nested),
        running: None,
    });
    assert!((g.fraction(0.0) - (0.1 + 0.8 * 0.5)).abs() < 1e-6);
    g.enter(part::CUT_COPY);
    assert!((g.fraction(0.0) - 0.9).abs() < 1e-6);
    // A part index past the end reads as the last part.
    g.part = 9;
    assert!(g.fraction(0.0) <= 1.0);
}

#[test]
fn the_gauge_measures_decades_of_the_gradient_toward_the_stop() {
    assert_eq!(stage_gauge(100.0, 100.0, 0.01), 0.0);
    assert!((stage_gauge(100.0, 1.0, 0.01) - 0.5).abs() < 1e-6);
    assert_eq!(stage_gauge(100.0, 0.001, 0.01), 1.0);
    assert_eq!(stage_gauge(0.001, 0.001, 0.01), 0.0, "a start already under the stop");
    assert!((one_copy_weight(8) - 1.0 / 8f64.powf(1.5)).abs() < 1e-12);
}

#[test]
fn a_nested_solve_neither_declares_nor_moves_parts() {
    let mut g = RunGauge::default();
    g.declare(vec![(part::REFERENCE, 1.0), (part::RELAX, 8.0)]);
    g.nested = 1;
    g.declare(vec![(part::RELAX, 1.0)]);
    g.enter(part::RELAX);
    assert_eq!((g.parts.len(), g.part), (2, 0));
    g.nested = 0;
    g.enter("(no such part)");
    assert_eq!(g.part, 0);
    g.enter(part::RELAX);
    assert_eq!(g.part, 1);
    // A second declaration keeps the first.
    g.declare(vec![(part::RELAX, 1.0)]);
    assert_eq!(g.parts.len(), 2);
}

#[test]
fn reaching_a_part_keeps_the_fold_and_a_later_batch_counts_the_earlier() {
    let mut g = RunGauge::default();
    g.declare(vec![(part::REFERENCE, 1.0), (part::RELAX, 9.0)]);
    g.fold = (1, 2);
    g.reach(part::RELAX);
    assert_eq!((g.part, g.fold), (1, (1, 2)), "the second fold of the relax");
    g.reach(part::REFERENCE);
    assert_eq!(g.part, 1, "never back");
    // Starts in two batches: 3 run first, then 4 more of 7; halfway is 3.5 of 7.
    let mut s = RunGauge::default();
    s.declare(vec![(part::STARTS, 1.0)]);
    s.batch_of = Some((3, 7));
    let lead = Box::new(RunGauge { stage: "final relax".into(), ..RunGauge::default() });
    s.batch = Some(Batch { done: 0, spent: 0.0, n: 4, at_once: 1, lead, running: None });
    let at = s.fraction(0.0);
    assert!((at - (3.0 + fold_fraction("final relax", 0.0)) / 7.0).abs() < 1e-6, "{at}");
    s.enter(part::STARTS);
    assert_eq!((s.batch.is_none(), s.batch_of), (true, None));
}

#[test]
fn conformers_abandoned_early_count_as_the_work_they_saved() {
    // Nine conformers at once; eight cut after their drive, the ninth halfway through.
    let mut g = RunGauge::default();
    let lead = RunGauge { fold: (1, 2), ..RunGauge::default() };
    let at_half = lead.fraction(0.0);
    assert!((at_half - 0.5).abs() < 1e-6);
    let spent = 8.0 * 0.06;
    g.batch = Some(Batch { done: 8, spent, n: 9, at_once: 9, lead: Box::new(lead), running: None });
    let f = g.fraction(0.0);
    assert!((f - (spent + 0.5) / (spent + 1.0)).abs() < 1e-6, "{f}");
    assert!(f < 0.75, "not the 8/9 that counting solves would show: {f}");
    // Before any is cut, the batch is as far as the lead.
    let lead = RunGauge { fold: (1, 2), ..RunGauge::default() };
    g.batch =
        Some(Batch { done: 0, spent: 0.0, n: 9, at_once: 9, lead: Box::new(lead), running: None });
    assert!((g.fraction(0.0) - 0.5).abs() < 1e-6);
}

#[test]
fn a_batch_followed_solve_by_solve_counts_what_each_has_done() {
    // Seven at once, one finished; the six running at 0.2 each in all (1.2), though the new
    // lead, far along, stands at 0.9: 2.2 of 7 done, not (1 + 6 x 0.9) / 7.
    let lead = RunGauge { stage: "negative-curvature check".into(), ..RunGauge::default() };
    let b =
        Batch { done: 1, spent: 1.0, n: 7, at_once: 7, lead: Box::new(lead), running: Some(1.2) };
    let g = RunGauge { batch: Some(b), ..RunGauge::default() };
    assert!((g.fraction(0.5) - 2.2 / 7.0).abs() < 1e-6, "{}", g.fraction(0.5));
    // A stage's gauge starts again with each stage and never runs back within one.
    let mut f = StageFollow::default();
    assert_eq!(f.update("final relax", 100.0, 0.01), 0.0);
    assert!((f.update("final relax", 1.0, 0.01) - 0.5).abs() < 1e-6);
    assert!((f.update("final relax", 10.0, 0.01) - 0.5).abs() < 1e-6, "never back");
    assert_eq!(f.update("negative-curvature check", 10.0, 0.01), 0.0);
}

#[test]
fn solves_tried_in_turn_share_the_solve() {
    // The second of three facing offsets, halfway through its second fold of two.
    let g = RunGauge { tries: (1, 3), fold: (1, 2), ..RunGauge::default() };
    assert!((g.fraction(0.0) - (1.0 + 0.5) / 3.0).abs() < 1e-6, "{}", g.fraction(0.0));
    let last = RunGauge {
        tries: (2, 3),
        fold: (1, 2),
        stage: "negative-curvature check".into(),
        ..RunGauge::default()
    };
    assert!((last.fraction(1.0) - 1.0).abs() < 1e-6);
}

#[test]
fn tries_share_the_part_when_each_is_a_whole_batch() {
    // The second of three facing offsets, its conformer search half done.
    let lead = Box::new(RunGauge::default());
    let b = Batch { done: 0, spent: 0.0, n: 9, at_once: 9, lead, running: Some(4.5) };
    let g = RunGauge { tries: (1, 3), batch: Some(b), ..RunGauge::default() };
    assert!((g.fraction(0.0) - 1.5 / 3.0).abs() < 1e-6, "{}", g.fraction(0.0));
}

#[test]
fn a_part_reweighed_takes_its_new_share() {
    let mut g = RunGauge::default();
    g.declare(vec![(part::REFERENCE, 1.0), (part::RELAX, 8.0), (part::CUT_COPY, 1.0)]);
    g.reweigh(part::REFERENCE, |_| 0.0);
    g.reweigh(part::RELAX, |w| 3.0 * w);
    // The relax starts the run, and is 24 of 25.
    assert!(g.fraction(0.0).abs() < 1e-6);
    g.enter(part::CUT_COPY);
    assert!((g.fraction(0.0) - 24.0 / 25.0).abs() < 1e-6, "{}", g.fraction(0.0));
}
