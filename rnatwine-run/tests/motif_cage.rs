//! The motif cage on a loop that is closed at the built geometry: caged at build, and
//! formed under the shipped defaults once solved.
//!
//! Registry-gated: prints a SKIP notice when `RNATWINE_DESIGNS` is unset.

use rnatwine_core::config::Flags;
use rnatwine_run::session::{self, DesignFiles};

mod common;

/// The one-loop fixture whose loop measures closed at build.
const DESIGN: &str = "origami_base";

#[test]
fn a_loop_closed_at_build_is_caged_and_reads_formed_at_the_defaults() {
    let Some(d) = common::optional_design(DESIGN) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the closed-at-build cage solve"));
        return;
    };
    let files = DesignFiles::discover(&d.dat).expect("discover");
    let s = session::solve_blocking(&files, &Flags::adopted(), None, None, None)
        .expect("solve")
        .expect("not cancelled without an observer");

    // Caged although closed at build.
    assert!(s.case.open_loops.is_empty(), "the fixture's loop is meant to be closed at build");
    assert_eq!(s.case.cage.n_caged(), s.case.kissing_loops.len());
    assert_eq!(s.case.cage.closed_at_build.len(), s.case.kissing_loops.len());

    // All four metrics, together. The exit is a minimiser fact, not a success flag:
    // this fixture leaves L-BFGS-B's line search unable to make progress at the
    // numerical floor (|g| ~5e-2 pN, ratio ~1e-6), which the three-valued label reads
    // as `abnormal`. That exit is accepted only at the floor; a capped run is not.
    let r = &s.report;
    assert_ne!(r.termination.as_str(), "iteration_cap", "energy {}", r.energy_final);
    if r.termination.as_str() != "converged" {
        assert!(
            r.grad_ratio < 1e-5,
            "{}: grad ratio {:.2e} is not the numerical floor",
            r.termination.as_str(),
            r.grad_ratio
        );
    }
    assert_eq!(r.n_clashes_045, 0, "hard clashes");
    assert_eq!((r.kl_formed_n(), r.kl_total()), (1, 1));
    for k in &r.kl {
        assert!(k.was_closed, "{}: pre-closed population", k.key);
        assert!(k.formed, "{}: twist error {} deg", k.key, k.twist_error_deg);
        // Reads the motif profile, not merely under the 5-degree tolerance.
        assert!(k.twist_error_deg < 1.5, "{}: twist error {} deg", k.key, k.twist_error_deg);
        assert!((k.gap_ang - r.kl_gap_target_ang).abs() < 0.1, "{}: gap {} A", k.key, k.gap_ang);
    }
    assert_eq!(r.kl_reference_source, "motif");
}
