//! The per-stack fit selector's criterion and its bookkeeping.
//!
//! The selector's whole content is the comparison, so the tests are about the
//! comparison: that the score reads the acceptance test's own quantity, that the
//! ordering is defect-count-then-rmsd, and that a stack with no walk candidate falls
//! through to the chained fit rather than being dropped.

use rnatwine_core::config::StackFitMode;

use crate::export::{chain_failed, score_stack_fit, ExportTimings};
use crate::place::{self, Placed};
use crate::repair::{BOND_TARGET_ANG, BOND_TOL_ANG};
use crate::residues;

/// Two residues `bp` apart along x, with O3' and P placed `gap` apart.
fn two_step(gap: f64) -> (Placed, Vec<(usize, usize)>, Vec<[f64; 3]>) {
    let mut at = Placed::new();
    let mut r0 = residues::Residue::new();
    residues::set_atom(&mut r0, "C1'", [0.0, 0.0, 0.0]);
    residues::set_atom(&mut r0, "O3'", [0.0, 0.0, 0.0]);
    let mut r1 = residues::Residue::new();
    residues::set_atom(&mut r1, "C1'", [0.0, 0.0, 0.0]);
    residues::set_atom(&mut r1, "P", [gap, 0.0, 0.0]);
    at.insert(0, r0);
    at.insert(1, r1);
    // One base pair (0, 1) so both nucleotides are scored for C1' deviation, and the
    // coarse sites sit exactly on the placed C1' so the rmsd term is zero.
    (at, vec![(0, 1)], vec![[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
}

/// The step count and defect count are the acceptance test's, to the tolerance edge.
#[test]
fn the_score_counts_the_steps_the_acceptance_test_counts() {
    for (gap, want) in [
        (BOND_TARGET_ANG, 0usize),
        (BOND_TARGET_ANG + 0.99 * BOND_TOL_ANG, 0),
        (BOND_TARGET_ANG + 1.01 * BOND_TOL_ANG, 1),
        (BOND_TARGET_ANG - 1.01 * BOND_TOL_ANG, 1),
        (4.0, 1),
    ] {
        let (at, seg, pos) = two_step(gap);
        let s = score_stack_fit(&at, &seg, &pos);
        assert_eq!(s.n_step, 1, "gap {gap}: measured {} step(s)", s.n_step);
        assert_eq!(s.n_step_defect, want, "gap {gap}: {} defect(s)", s.n_step_defect);
        assert!(s.rms_c1 < 1.0e-12, "gap {gap}: rmsd {} on coincident sites", s.rms_c1);
    }
}

/// C1' rmsd is measured against the coarse sites, over both strands of every pair.
#[test]
fn the_score_measures_c1_against_the_coarse_sites() {
    let (at, seg, _) = two_step(BOND_TARGET_ANG);
    // Both coarse sites 3 A off in different directions: rms is 3, not 0 and not 6.
    let pos = vec![[3.0, 0.0, 0.0], [0.0, -3.0, 0.0]];
    let s = score_stack_fit(&at, &seg, &pos);
    assert!((s.rms_c1 - 3.0).abs() < 1.0e-12, "rmsd {}", s.rms_c1);
}

/// The walk is taken exactly on the chain's own declared failures.
///
/// Every field of the chain report that can declare a failure is exercised one at a
/// time, so widening or narrowing the criterion cannot pass silently.
#[test]
fn the_walk_is_taken_exactly_where_the_chain_declares_a_failure() {
    let ok = chain_report(1, 0, 0);
    assert!(!chain_failed(Some(&ok)), "a converged one-body fit is not a failure");
    for (label, c) in [
        ("broke into two bodies", chain_report(2, 0, 0)),
        ("a piece at the bend bound", chain_report(1, 1, 0)),
        ("the fit did not converge", chain_report(1, 0, 2)),
    ] {
        assert!(chain_failed(Some(&c)), "{label} must be a failure");
    }
    assert!(chain_failed(None), "no chain report at all is a failure to represent");
}

/// A chain report with the three failure fields set and nothing else meaningful.
fn chain_report(n_bodies: usize, n_at_bound: usize, status: u8) -> place::StackChainFit {
    place::StackChainFit {
        n_bp: 12,
        n_pieces: 1,
        turn_deg: 0.0,
        screw_rise_med: 0.0,
        screw_rise_p90: 0.0,
        screw_rise_max: 0.0,
        arc_excess_ang: 0.0,
        kink_max_deg: 0.0,
        max_bend_deg: 0.0,
        n_kink: 0,
        rms_init: 0.0,
        rms_c1: 0.0,
        rms_one_body: 0.0,
        max_dev_ang: 0.0,
        drift_first_ang: 0.0,
        drift_last_ang: 0.0,
        n_at_bound,
        nit: 0,
        nfev: 0,
        status,
        n_bodies,
    }
}

/// A stack with nothing placed scores as unusable rather than as perfect.
///
/// An empty candidate has zero defects, which would win every comparison if the rmsd
/// did not go to infinity.
#[test]
fn an_empty_placement_does_not_win_by_having_no_defects() {
    let s = score_stack_fit(&Placed::new(), &[(0, 1)], &[[0.0; 3], [0.0; 3]]);
    assert_eq!(s.n_step, 0);
    assert_eq!(s.n_step_defect, 0);
    assert!(s.rms_c1.is_infinite(), "an empty candidate scored rmsd {}", s.rms_c1);
}

/// `select` is a mode of its own and is NOT the default.
#[test]
fn the_selector_is_reachable_by_name_and_is_not_the_default() {
    assert_eq!(StackFitMode::parse("select").unwrap(), StackFitMode::Select);
    assert_eq!(StackFitMode::Select.as_str(), "select");
    assert_ne!(StackFitMode::default(), StackFitMode::Select);
    assert_eq!(crate::ExportOptions::default().stack_fit, StackFitMode::Chained);
}

// ── placement reuse ─────────────────────────────────────────────────────────

#[test]
fn the_reuse_timing_lines_do_not_price_a_placement_this_call_did_not_pay() {
    // The placement stages of a reused structure belong to an earlier call. Put in a
    // percentage against this call's total they would run to thousands of per cent and
    // describe nothing, so the reuse path reports them separately and says so.
    let t = ExportTimings {
        library_ms: 4.0,
        stacks_ms: 112.0,
        relief_ms: 1769.0,
        write_ms: 2.0,
        measure_ms: 3.0,
        pdb_total_ms: 5.0,
        placement_reused: true,
        ..ExportTimings::default()
    };
    let lines = t.lines();
    assert!(lines[0].contains("REUSED"), "{lines:?}");
    assert!(lines[0].contains("total 5 ms"), "{lines:?}");
    assert!(!lines[0].contains("relief 1769"), "the relief cost is not part of this total");
    assert!(lines[1].contains("relief 1769"), "{lines:?}");
    assert!(lines[1].contains("paid earlier"), "{lines:?}");

    // The single-pass path is unchanged: one line, percentages of its own total.
    let single = ExportTimings { placement_reused: false, pdb_total_ms: 1890.0, ..t };
    let lines = single.lines();
    assert!(!lines[0].contains("REUSED"), "{lines:?}");
    assert!(lines[0].contains("relief 1769"), "{lines:?}");
}
