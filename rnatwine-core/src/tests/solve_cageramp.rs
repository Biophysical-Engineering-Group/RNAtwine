use super::*;

fn stage(scale: f64, n_iter: usize, energy: f64, t: Termination) -> RampStage {
    RampStage { scale, n_iter, energy, termination: t }
}

#[test]
fn the_stages_soften_in_order_and_stay_below_the_final_stiffness() {
    assert!(CAGE_RAMP_STAGES.windows(2).all(|w| w[0] < w[1]), "ascending");
    assert!(
        CAGE_RAMP_STAGES.iter().all(|&s| s > 0.0 && s < 1.0),
        "strictly softer than the physics"
    );
}

#[test]
fn a_report_with_no_stages_did_not_run() {
    let plan = RampPlan { per_loop: BTreeMap::new(), triggered: Vec::new(), edges: Vec::new() };
    assert!(!plan.runs());
    let r = RampReport::new(&plan, CAGE_RAMP_TRIGGER_NM);
    assert!(!r.ran());
    assert_eq!(r.n_iter(), 0);
    assert!(r.stage_lines().is_empty());
}

#[test]
fn a_report_sums_stage_iterations_and_prints_one_line_per_stage() {
    let mut per_loop = BTreeMap::new();
    per_loop.insert("1".to_string(), 2.5);
    let plan = RampPlan { per_loop, triggered: vec!["1".to_string()], edges: vec![3, 4, 5] };
    assert!(plan.runs());
    let mut r = RampReport::new(&plan, CAGE_RAMP_TRIGGER_NM);
    r.stages.push(stage(1e-3, 300, 1.5, Termination::IterationCap));
    r.stages.push(stage(1e-2, 20, 3.0, Termination::Converged));
    assert!(r.ran());
    assert_eq!(r.n_iter(), 320);
    let lines = r.stage_lines();
    assert_eq!(lines.len(), 2);
    assert!(
        lines[0].contains("0.001")
            && lines[0].contains("300")
            && lines[0].contains("iteration_cap")
    );
    assert!(lines[1].contains("0.01") && lines[1].contains("converged"));
}

#[test]
fn the_rest_fractions_span_the_stages_without_reaching_the_ideal() {
    // The schedule owns its own stage count; nothing here may read it off the cage ramp.
    assert!(!DUPLEX_REST_STAGE_FRACTIONS.is_empty(), "the continuation needs a stage to walk");
    assert!(DUPLEX_REST_STAGE_FRACTIONS.windows(2).all(|w| w[0] < w[1]), "ascending");
    // Strictly inside (0, 1): the ideal is reached by the final relax, not by a stage,
    // and no stage may start at the built value it is meant to leave.
    assert!(DUPLEX_REST_STAGE_FRACTIONS.iter().all(|&f| f > 0.0 && f < 1.0));
    // A fraction is NOT a stiffness scale: read off the same number the ramp would ask
    // for a rest 0.1% of the way to its ideal at the last stage.
    assert!(
        DUPLEX_REST_STAGE_FRACTIONS != CAGE_RAMP_STAGES,
        "the two schedules must stay separate quantities"
    );
}

#[test]
fn an_empty_rest_plan_does_not_run() {
    let p = RestPlan::default();
    assert!(!p.runs());
    assert_eq!(p.max_move_nm, 0.0);
}

#[test]
fn a_staged_rest_walks_from_built_to_the_ideal_and_lands_on_it_exactly() {
    // Two edges moving in opposite directions, so a sign error cannot pass.
    let pos = crate::geom::Positions::from_rows(&[
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 0.5],
    ]);
    let mut model = crate::solve::ElasticModel::new(
        pos,
        vec![(0, 1), (2, 3)],
        &[1.0, 1.0],
        Some(vec![1.0222, 1.0222]),
        Vec::new(),
        &[],
        None,
    )
    .expect("two-edge model");
    let plan = RestPlan {
        edges: vec![0, 1],
        built: vec![5.4223, 0.5],
        ideal: vec![1.0222, 1.0222],
        max_move_nm: 4.4001,
    };
    assert!(plan.runs());
    // Stage 0 leaves the built value behind but does not arrive.
    set_rest_fraction(&mut model, &plan, DUPLEX_REST_STAGE_FRACTIONS[0]);
    let long0 = model.stretch.rest_len[0];
    assert!(long0 < 5.4223 && long0 > 1.0222, "{long0}");
    let short0 = model.stretch.rest_len[1];
    assert!(short0 > 0.5 && short0 < 1.0222, "{short0}");
    // Later stages are monotone towards the ideal.
    set_rest_fraction(&mut model, &plan, DUPLEX_REST_STAGE_FRACTIONS[2]);
    assert!(model.stretch.rest_len[0] < long0);
    assert!(model.stretch.rest_len[1] > short0);
    // The final relax gets the ideal itself, not an interpolation of it: an edge left a
    // rounding step short would rest on a value no constant names.
    set_rest_fraction(&mut model, &plan, 1.0);
    assert_eq!(model.stretch.rest_len[0], 1.0222);
    assert_eq!(model.stretch.rest_len[1], 1.0222);
}

#[test]
fn the_rest_schedule_arrives_only_at_the_final_relax_and_owns_its_stage_count() {
    // The stage loop runs over the UNION of the two schedules and reads each with `get`,
    // so a difference in length is a shorter walk for one of them and never a panic.
    let n = CAGE_RAMP_STAGES.len().max(DUPLEX_REST_STAGE_FRACTIONS.len());
    for s in 0..n {
        let (scale, frac) =
            (CAGE_RAMP_STAGES.get(s).copied(), DUPLEX_REST_STAGE_FRACTIONS.get(s).copied());
        assert!(scale.is_some() || frac.is_some(), "stage {s} moves neither schedule");
    }
    assert!(DUPLEX_REST_STAGE_FRACTIONS.windows(2).all(|w| w[0] < w[1]), "ascending");
    assert!(
        DUPLEX_REST_STAGE_FRACTIONS.iter().all(|&f| f > 0.0 && f < 1.0),
        "no stage arrives at the ideal: that is the final relax's job"
    );
}

#[test]
fn a_rest_report_with_no_cage_still_records_its_own_stages() {
    // The continuation is entered on `rest.runs()` alone, so a design with no caged loop
    // walks the same fractions and the report says so rather than reading as "no ramp".
    let mut r = RestReport {
        n_edges: 35,
        max_move_nm: 10.268,
        fractions: DUPLEX_REST_STAGE_FRACTIONS.to_vec(),
        with_cage: false,
        stages: Vec::new(),
    };
    assert_eq!(r.n_iter(), 0);
    assert!(r.stage_lines().is_empty());
    for (i, &f) in DUPLEX_REST_STAGE_FRACTIONS.iter().enumerate() {
        r.stages.push(RestStage {
            frac: f,
            n_iter: 10 * (i + 1),
            energy: 1.0,
            termination: Termination::Converged,
        });
    }
    assert_eq!(r.n_iter(), 60);
    assert_eq!(r.stage_lines().len(), DUPLEX_REST_STAGE_FRACTIONS.len());
    assert!(r.stage_lines()[0].contains("0.25"), "{:?}", r.stage_lines()[0]);
    assert!(!r.with_cage, "a cage-free continuation must not report as a cage ramp");
}

#[test]
fn an_assemblys_ramp_stage_stops_at_the_plain_phase_and_a_single_copys_at_3000() {
    let single = stage_options(false);
    assert_eq!(
        (single.maxiter, single.maxfun),
        (CAGE_RAMP_STAGE_MAXITER, 2 * CAGE_RAMP_STAGE_MAXITER)
    );
    let plain = crate::solve::lbfgs::Options::default();
    let assembly = stage_options(true);
    assert_eq!(
        (assembly.maxiter, assembly.maxfun, assembly.gtol, assembly.grad_stop),
        (
            CAGE_RAMP_ASSEMBLY_STAGE_MAXITER,
            2 * CAGE_RAMP_ASSEMBLY_STAGE_MAXITER,
            plain.gtol,
            plain.grad_stop
        )
    );
    // At the cap the preconditioner has not been built: its first build waits for this iteration.
    assert_eq!(CAGE_RAMP_ASSEMBLY_STAGE_MAXITER, crate::solve::lbfgs::PRECOND_FROM_ITER);
}
