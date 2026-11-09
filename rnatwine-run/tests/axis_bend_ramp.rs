//! The axis-bend continuation on real designs: the ramp runs whenever the term is
//! attached, the calibrated stiffness comes back exactly for the final relax, and the
//! gradient ratio is measured from the built geometry under that stiffness.
//!
//! Every design here is generated, so the checks hold with no registry configured.

use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState, FoldOutcome};
use rnatwine_core::solve::axisbend::{
    AXIS_BEND_RAMP_STAGES, AXIS_BEND_RAMP_STAGE_MAXITER, K_AXIS_BEND,
};

use rnatwine_fixture as fx;

fn case_for(name: &str, flags: &Flags) -> rnatwine_core::model::build::RelaxationCase {
    let d = fx::labelled("axis-bend-ramp", name);
    let mut o = CaseOptions::new();
    o.kl_template_source = flags.kl_template_source;
    o.kl_weld_motif = flags.kl_weld_motif;
    o.kl_flank_motif = flags.kl_flank_motif;
    o.elastic.crossover_rest_source = flags.crossover_rest_source;
    build_case(&d.dat, &d.forces, &d.txt, &o).expect("builds")
}

fn fold(
    case: &mut rnatwine_core::model::build::RelaxationCase,
) -> (pipeline::FoldResult, AssemblyState) {
    let mut flags = Flags::adopted();
    flags.axis_bend = true;
    let mut st = AssemblyState::default();
    let r = match pipeline::fold_plain_observed(
        case,
        &flags,
        &mut st,
        None,
        &mut rnatwine_core::solve::lbfgs::NoObserver,
    )
    .expect("folds")
    {
        FoldOutcome::Completed(r) => *r,
        FoldOutcome::Cancelled { .. } => panic!("no observer, so it cannot cancel"),
    };
    (r, st)
}

#[test]
fn the_ramp_runs_every_stage_and_hands_back_the_calibrated_stiffness() {
    let mut flags = Flags::adopted();
    flags.axis_bend = true;
    for name in ["closed", "bare"] {
        let mut case = case_for(name, &flags);
        let (r, st) = fold(&mut case);
        assert_eq!(st.axis_bend_ramp.len(), AXIS_BEND_RAMP_STAGES.len(), "{name}");
        for (s, &scale) in st.axis_bend_ramp.iter().zip(AXIS_BEND_RAMP_STAGES.iter()) {
            assert_eq!(s.scale, scale, "{name}");
            assert!(s.n_iter <= AXIS_BEND_RAMP_STAGE_MAXITER, "{name}: {}", s.line());
            assert!(s.energy.is_finite(), "{name}: {}", s.line());
        }
        // The term the caller is handed back carries the calibrated stiffness (the constant
        // at the flags' persistence-length scale), not a stage's scale, so the reported energy
        // is the fully stiff term's.
        let k = case.model.terms.axis_bend.as_ref().expect("attached").k;
        let k_cal = K_AXIS_BEND * flags.axis_bend_lp_scale;
        assert_eq!(k.to_bits(), k_cal.to_bits(), "{name}: stiffness restored exactly");
        // And the ratio's denominator is the built geometry under that stiffness, which
        // is the same denominator the flags-off arm is judged on.
        let e0 = case.model.energy_gradient_full(&case.pos_built, false, false);
        assert_eq!(r.relax.energy0.to_bits(), e0.energy.to_bits(), "{name}");
        assert_eq!(r.relax.grad_norm0.to_bits(), e0.grad_inf().to_bits(), "{name}");
        println!(
            "{name}: {} ramp stage(s), {} iteration(s); final E {:.6} grad ratio {:.2e} [{}]",
            st.axis_bend_ramp.len(),
            st.axis_bend_ramp.iter().map(|s| s.n_iter).sum::<usize>(),
            r.relax.energy,
            r.relax.grad_ratio(),
            r.relax.termination_label()
        );
    }
}

#[test]
fn without_the_flag_there_is_no_term_and_no_ramp() {
    let flags = Flags::adopted();
    let mut off = flags.clone();
    off.axis_bend = false;
    let mut case = case_for("closed", &off);
    let mut st = AssemblyState::default();
    pipeline::fold_plain_observed(
        &mut case,
        &off,
        &mut st,
        None,
        &mut rnatwine_core::solve::lbfgs::NoObserver,
    )
    .expect("folds");
    assert!(case.model.terms.axis_bend.is_none());
    assert!(st.axis_bend_ramp.is_empty());
}
