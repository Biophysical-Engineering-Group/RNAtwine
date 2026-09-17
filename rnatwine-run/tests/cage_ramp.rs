//! The stiffness ramp on real designs: a loop built far from its cage rests triggers
//! it, a design without one solves exactly as without the flag, and the stiffness comes
//! back exactly for the final relax.
//!
//! Registry-gated: prints a SKIP notice when `RNATWINE_DESIGNS` is unset.

use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState, FoldOutcome};
use rnatwine_core::solve::cageramp::{
    self, CAGE_RAMP_STAGES, CAGE_RAMP_STAGE_MAXITER, CAGE_RAMP_TRIGGER_NM,
};

mod common;

fn case_for(name: &str, flags: &Flags) -> Option<rnatwine_core::model::build::RelaxationCase> {
    let d = common::optional_design(name)?;
    let mut o = CaseOptions::new();
    o.min_kl_bp = Some(flags.min_bp);
    o.kl_template_source = flags.kl_template_source;
    o.kl_weld_motif = flags.kl_weld_motif;
    o.kl_bkl_motif = flags.kl_bkl_motif;
    // Without the flank cage: its edges rest a built flank up to 0.6 nm from the motif,
    // which is a far member by the ramp's own rule, and these tests are about the loops.
    o.kl_flank_motif = false;
    o.elastic.crossover_rest_source = flags.crossover_rest_source;
    Some(build_case(&d.dat, &d.forces, &d.txt, &o).expect("builds"))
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
fn a_design_with_no_far_open_loop_skips_the_ramp_and_solves_identically() {
    let flags = Flags::adopted();
    let mut off = flags.clone();
    off.kl_cage_ramp = false;
    // The ramp is also what walks a retargeted duplex rest to the ideal, so turning it
    // off while `aform` is adopted would compare two different problems, not two
    // ramp settings. Hold the rests at their built lengths for both arms.
    off.duplex_rest_source = rnatwine_core::io::elastic_build::DuplexRestSource::Built;
    let mut seen = 0;
    for name in ["origami_base", "3HT"] {
        let Some(mut a) = case_for(name, &flags) else { continue };
        seen += 1;
        let plan = cageramp::plan(&a, CAGE_RAMP_TRIGGER_NM);
        assert_eq!(plan.per_loop.len(), a.kissing_loops.len(), "{name}: every loop measured");
        assert!(!plan.runs(), "{name}: {:?}", plan.per_loop);
        let mut b = case_for(name, &off).expect("same registry");
        let ra = fold(&mut a, &flags);
        let rb = fold(&mut b, &off);
        let rep = ra.ramp.as_ref().expect("the flag is on, so the plan is reported");
        assert!(!rep.ran(), "{name}");
        assert!(rb.ramp.is_none(), "{name}: the flag is off");
        // Byte-identical: the same minimiser on the same model from the same start.
        assert_eq!(ra.relax.energy.to_bits(), rb.relax.energy.to_bits(), "{name}");
        assert_eq!(ra.relax.n_iter, rb.relax.n_iter, "{name}");
        assert_eq!(ra.relax.termination, rb.relax.termination, "{name}");
        assert_eq!(ra.pos.as_slice(), rb.pos.as_slice(), "{name}: coordinates");
    }
    if seen == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the ramp skip check"));
    }
}

#[test]
fn a_loop_built_far_from_its_cage_triggers_the_ramp_and_the_stiffness_comes_back_exactly() {
    let flags = Flags::adopted();
    let Some(mut case) = case_for("origami_plus2", &flags) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the ramp trigger check"));
        return;
    };
    let plan = cageramp::plan(&case, CAGE_RAMP_TRIGGER_NM);
    assert!(plan.runs());
    assert_eq!(plan.triggered, vec!["1".to_string()]);
    assert!(plan.per_loop["1"] > 1.0, "the open loop is built nm away: {:?}", plan.per_loop);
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

#[test]
fn the_legacy_template_has_no_cage_for_the_ramp_to_measure() {
    let flags = Flags::legacy_python();
    let Some(case) = case_for("origami_plus2", &flags) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the ramp legacy check"));
        return;
    };
    assert!(case.cage.cage_edges.is_empty());
    let plan = cageramp::plan(&case, CAGE_RAMP_TRIGGER_NM);
    assert!(plan.per_loop.is_empty() && !plan.runs());
}
