//! The motif template source on a real design: the case builds, reports its source,
//! carries the motif references, and scores the formed test against them.
//!
//! Registry-gated: prints a SKIP notice when `RNATWINE_DESIGNS` is unset.

use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Config;
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateChoice, TemplateSource};
use rnatwine_core::model::kl_motif;
use rnatwine_core::pipeline;
use rnatwine_core::solve::elastic::RelaxResult;

mod common;

/// The two-loop fixture that ships with the reference set.
const DESIGN: &str = "origami_plus2";

fn motif_case(weld: bool) -> Option<rnatwine_core::model::RelaxationCase> {
    let d = common::optional_design(DESIGN)?;
    let opts = CaseOptions {
        kl_template_source: TemplateChoice::Motif,
        kl_weld_motif: weld,
        ..CaseOptions::new()
    };
    Some(build_case(&d.dat, &d.forces, &d.txt, &opts).expect("the motif template builds"))
}

#[test]
fn the_design_builds_under_the_motif_config_and_reports_the_source() {
    let Some(case) = motif_case(true) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("building under the motif template"));
        return;
    };
    assert_eq!(case.template_source, Some(TemplateSource::Motif));
    assert_eq!(
        case.template_source.as_ref().map(TemplateSource::describe).as_deref(),
        Some("motif")
    );
    assert_eq!(case.template.len(), kl_motif::N_LOOP_EDGES);
    let refs = case.kl_motif.as_ref().expect("motif references travel with the case");
    assert_eq!(refs.twist_profile_deg, kl_motif::rung_angle_profile().to_vec());
    assert_eq!(refs.register_template.len(), 12);
    // One weld report per restrained loop; the fixture's loop has both stems.
    assert_eq!(refs.welds.len(), case.open_loops.len());
    for w in &refs.welds {
        assert_eq!(w.skipped, None, "{w:?}");
        assert_eq!((w.n_stem_pairs_i, w.n_stem_pairs_j), (2, 2), "{w:?}");
        assert!(w.n_edges > 0);
    }
    // Without the weld flag the same case carries no weld edges and no reports.
    let bare = motif_case(false).expect("same registry");
    assert!(bare.kl_motif.as_ref().is_some_and(|r| r.welds.is_empty()));
    let n_weld: usize = refs.welds.iter().map(|w| w.n_edges).sum();
    assert_eq!(case.model.stretch.len(), bare.model.stretch.len() + n_weld);
}

#[test]
fn the_formed_test_scores_against_the_motif_not_the_constants() {
    let Some(mut case) = motif_case(true) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("scoring under the motif template"));
        return;
    };
    let cfg = Config::load(concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/motif.toml"))
        .expect("configs/motif.toml loads");
    let mut state = pipeline::AssemblyState::default();
    pipeline::build_solve_model(&mut case, &cfg.flags, &mut state).expect("assembles");
    // The register/pose terms took the motif template.
    assert!(state.n_klreg > 0, "register term attached");
    let pos = case.pos_built.clone();
    let eg = case.model.energy_gradient_full(&pos, true, false);
    let relax = RelaxResult {
        ok: true,
        pos: pos.clone(),
        energy: eg.energy,
        energy0: eg.energy,
        grad_norm: eg.grad_inf(),
        grad_norm0: eg.grad_inf(),
        n_iter: 0,
        n_fev: 1,
        message: "built geometry, not relaxed",
        termination: rnatwine_core::model::Termination::Converged,
        per_vertex_energy: eg.per_vertex.clone(),
    };
    let r = check(&case, &relax, None, CheckOptions::default());
    assert_eq!(r.kl_reference_source, "motif");
    assert!((r.kl_gap_target_ang - kl_motif::rung_nm() * 10.0).abs() < 1e-9);
    // An explicit reference still wins over the case's motif.
    let r2 = check(&case, &relax, Some(&[0.0; 6]), CheckOptions::default());
    assert_eq!(r2.kl_reference_source, "constants");
}
