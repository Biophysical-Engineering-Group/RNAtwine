//! The stiffness ramp on real designs: a loop built far from its cage rests triggers
//! it, a design without one solves exactly as without the flag, and the stiffness comes
//! back exactly for the final relax.
//!
//! Every design here is generated, so the checks hold with no registry configured.

use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState, FoldOutcome};
use rnatwine_core::solve::cageramp::{
    self, CAGE_RAMP_STAGES, CAGE_RAMP_STAGE_MAXITER, CAGE_RAMP_TRIGGER_NM,
};

use rnatwine_fixture as fx;

fn case_for(name: &str, flags: &Flags) -> rnatwine_core::model::build::RelaxationCase {
    let d = fx::labelled("cage-ramp", name);
    let mut o = CaseOptions::new();
    o.kl_template_source = flags.kl_template_source;
    o.kl_weld_motif = flags.kl_weld_motif;
    // Without the flank cage: its edges rest a built flank up to 0.6 nm from the motif,
    // which is a far member by the ramp's own rule, and these tests are about the loops.
    o.kl_flank_motif = false;
    o.elastic.crossover_rest_source = flags.crossover_rest_source;
    build_case(&d.dat, &d.forces, &d.txt, &o).expect("builds")
}

fn fold(
    case: &mut rnatwine_core::model::build::RelaxationCase,
    flags: &Flags,
) -> pipeline::FoldResult {
    let mut st = AssemblyState::default();
    match pipeline::fold_plain_observed(
        case,
        flags,
        &mut st,
        None,
        &mut rnatwine_core::solve::lbfgs::NoObserver,
    )
    .expect("folds")
    {
        FoldOutcome::Completed(r) => *r,
        FoldOutcome::Cancelled { .. } => panic!("no observer, so it cannot cancel"),
    }
}

#[test]
fn a_loop_built_far_from_its_cage_triggers_the_ramp_and_the_stiffness_comes_back_exactly() {
    let flags = Flags::adopted();
    let mut case = case_for("open", &flags);
    let plan = cageramp::plan(&case, &case.pos_built, CAGE_RAMP_TRIGGER_NM);
    assert!(plan.runs());
    // The design's one loop, named by the design rather than by this test.
    let key = case.kissing_loops.first().expect("the design declares a loop").key.clone();
    assert_eq!(plan.triggered, vec![key.clone()]);
    assert!(plan.per_loop[&key] > 1.0, "the open loop is built nm away: {:?}", plan.per_loop);
    assert_eq!(plan.edges.len(), case.cage.cage_edges.values().map(Vec::len).sum::<usize>());

    // Assemble first, so the stiffness compared is the one the final relax must run at.
    let mut assembled = case.clone();
    pipeline::build_solve_model(&mut assembled, &flags, &mut AssemblyState::default())
        .expect("assembles");
    let k_before = assembled.model.stretch.k_edge.clone();
    let rest_before = assembled.model.stretch.rest_len.clone();

    let r = fold(&mut case, &flags);
    let rep = r.ramp.as_ref().expect("reported");
    assert!(rep.ran());
    assert_eq!(rep.stages.len(), CAGE_RAMP_STAGES.len());
    for (s, &scale) in rep.stages.iter().zip(CAGE_RAMP_STAGES.iter()) {
        assert_eq!(s.scale, scale);
        assert!(s.n_iter <= CAGE_RAMP_STAGE_MAXITER, "stage {scale}: {} iterations", s.n_iter);
        assert!(s.energy.is_finite());
    }
    // Rest lengths never change; stiffness is back bit for bit.
    assert_eq!(case.model.stretch.k_edge, k_before, "stiffness restored exactly");
    assert_eq!(case.model.stretch.rest_len, rest_before, "rest lengths untouched");
    // The record's start is the built geometry under the full stiffness.
    let e0 = case.model.energy_gradient_full(&case.pos_built, false, false);
    assert_eq!(r.relax.energy0.to_bits(), e0.energy.to_bits());
    assert_eq!(r.relax.grad_norm0.to_bits(), e0.grad_inf().to_bits());
    assert!(r.relax.energy < r.relax.energy0);
}
