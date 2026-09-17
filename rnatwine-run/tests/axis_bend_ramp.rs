//! The axis-bend continuation on real designs: the ramp runs whenever the term is
//! attached, the calibrated stiffness comes back exactly for the final relax, and the
//! gradient ratio is measured from the built geometry under that stiffness.
//!
//! Registry-gated: prints a SKIP notice when `RNATWINE_DESIGNS` is unset.

use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState, FoldOutcome};
use rnatwine_core::solve::axisbend::{
    AXIS_BEND_RAMP_STAGES, AXIS_BEND_RAMP_STAGE_MAXITER, K_AXIS_BEND,
};

mod common;

fn case_for(name: &str, flags: &Flags) -> Option<rnatwine_core::model::build::RelaxationCase> {
    let d = common::optional_design(name)?;
    let mut o = CaseOptions::new();
    o.min_kl_bp = Some(flags.min_bp);
    o.kl_template_source = flags.kl_template_source;
    o.kl_weld_motif = flags.kl_weld_motif;
    o.kl_bkl_motif = flags.kl_bkl_motif;
    o.kl_flank_motif = flags.kl_flank_motif;
    o.elastic.crossover_rest_source = flags.crossover_rest_source;
    Some(build_case(&d.dat, &d.forces, &d.txt, &o).expect("builds"))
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
    let mut seen = 0;
    for name in ["origami_base", "3HT"] {
        let Some(mut case) = case_for(name, &flags) else { continue };
        seen += 1;
        let (r, st) = fold(&mut case);
        assert_eq!(st.axis_bend_ramp.len(), AXIS_BEND_RAMP_STAGES.len(), "{name}");
        for (s, &scale) in st.axis_bend_ramp.iter().zip(AXIS_BEND_RAMP_STAGES.iter()) {
            assert_eq!(s.scale, scale, "{name}");
            assert!(s.n_iter <= AXIS_BEND_RAMP_STAGE_MAXITER, "{name}: {}", s.line());
            assert!(s.energy.is_finite(), "{name}: {}", s.line());
        }
        // The term the caller is handed back carries the calibrated constant, not a
        // stage's scale, so the reported energy is the fully stiff term's.
        let k = case.model.terms.axis_bend.as_ref().expect("attached").k;
        assert_eq!(k.to_bits(), K_AXIS_BEND.to_bits(), "{name}: stiffness restored exactly");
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
    if seen == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the axis-bend ramp check"));
    }
}

#[test]
fn without_the_flag_there_is_no_term_and_no_ramp() {
    let flags = Flags::adopted();
    let mut off = flags.clone();
    off.axis_bend = false;
    let Some(mut case) = case_for("origami_base", &off) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the axis-bend ramp off check"));
        return;
    };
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
