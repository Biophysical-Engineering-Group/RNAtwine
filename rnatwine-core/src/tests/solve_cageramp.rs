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
