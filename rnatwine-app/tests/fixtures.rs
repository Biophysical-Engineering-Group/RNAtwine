//! The renderer's topology, checked against the metrics it is supposed to draw.
//!
//! Slow: each design is solved. Run with `cargo test --release -p rnatwine-app -- --ignored`.
//! `#[ignore]`d by default; unit tests carry per-function coverage.
//!
//! Two kinds of assertion:
//!
//! - **Invariants**, checked on every design `RNATWINE_DESIGNS` resolves.
//! - **Recorded values**, checked only where the registry declares a
//!   `[goldens.<design>]` entry.
//!
//! With no registry configured, every test here skips.

use rnatwine_app::build_draw::{self, ViewOptions};
use rnatwine_run::loader;
use rnatwine_run::scene::{BondKind, FailureMode};

mod common;

/// Fold every design the registry resolves, or an empty vec if there is none.
///
/// Empty means "skip", and the caller must check for it.
fn solved_all() -> Vec<(String, loader::Loaded)> {
    common::all_names()
        .into_iter()
        .map(|n| {
            let l = loader::load_and_solve(&n).unwrap_or_else(|e| panic!("{n}: {e:#}"));
            (n, l)
        })
        .collect()
}

fn skip(what: &str) -> bool {
    if common::designs().is_some() {
        return false;
    }
    eprintln!("{}", rnatwine_core::registry::skip_notice(what));
    true
}

#[test]
#[ignore = "solves every design in the registry; run explicitly"]
fn every_design_renders_the_topology_its_metrics_describe() {
    if skip("the renderer topology sweep") {
        return;
    }
    let reg = common::designs().expect("checked above");
    let mut compared = 0usize;
    let all = solved_all();
    assert!(!all.is_empty(), "a configured registry must hold designs");

    for (name, l) in &all {
        let name = name.as_str();
        let s = &l.scene;
        let (formed, total) = s.report_summary.kl_formed;

        // Every declared KL must be drawn: a loop the report scores but the
        // renderer omits must fail here.
        assert_eq!(s.kl_units.len(), total, "{name}: KL units drawn");
        assert!(formed <= total, "{name}: formed exceeds total");
        let kl_bonds = s
            .bonds
            .iter()
            .filter(|b| matches!(b.kind, BondKind::KlFormed | BondKind::KlUnformed))
            .count();
        assert!(
            kl_bonds >= total * 6,
            "{name}: only {kl_bonds} KL bonds for {total} loops"
        );

        // Every recovered bulged loop must reach the bond list as a bKL bond.
        let bkl_bonds = s.bonds.iter().filter(|b| b.kind == BondKind::Bkl).count();
        assert_eq!(
            bkl_bonds,
            s.bkl_units.iter().map(|u| u.pairs.len()).sum::<usize>(),
            "{name}: bKL pairs not all drawn as bKL bonds"
        );

        // Drawn units must also reach the instance buffers, not just the scene.
        let data = build_draw::build(s, &ViewOptions::default());
        assert!(
            !data.spheres.is_empty() && !data.cylinders.is_empty(),
            "{name}: nothing drawn"
        );
        assert_eq!(
            data.spheres.len(),
            s.n_nt + 2 * s.clashes.len(),
            "{name}: sphere count"
        );

        // Recorded values, where the registry declares them.
        let Some(g) = reg.golden(name) else {
            println!(
                "{name:<24} {:>6} nt  KL {formed}/{total}  clashes {}  bKL {}  E {:.6}  (no golden)",
                s.n_nt,
                s.report_summary.n_clashes,
                s.bkl_units.len(),
                s.report_summary.energy
            );
            continue;
        };
        compared += 1;
        let _ = g;
        if let Some(n) = reg.golden_usize(name, "n_nt") {
            assert_eq!(s.n_nt, n, "{name}: nucleotide count");
        }
        if let (Some(f), Some(t)) = (
            reg.golden_usize(name, "kl_formed"),
            reg.golden_usize(name, "kl_total"),
        ) {
            assert_eq!((formed, total), (f, t), "{name}: KL formed");
        }
        if let Some(c) = reg.golden_usize(name, "clashes") {
            assert_eq!(s.report_summary.n_clashes, c, "{name}: hard clashes");
        }
        if let Some(d) = reg.golden_usize(name, "stacks_disturbed") {
            assert_eq!(s.report_summary.stacks.0, d, "{name}: stacks disturbed");
        }
        if let Some(b) = reg.golden_usize(name, "n_bkl") {
            assert_eq!(s.bkl_units.len(), b, "{name}: undeclared bKLs");
        }
        if let Some(e) = reg.golden_f64(name, "energy") {
            assert!(
                (s.report_summary.energy - e).abs() < 1e-3,
                "{name}: energy {} vs recorded {e}",
                s.report_summary.energy
            );
        }
    }
    println!(
        "compared {compared} of {} design(s) against a recorded golden",
        all.len()
    );
}

#[test]
#[ignore = "solves every design in the registry; run explicitly"]
fn a_design_that_forms_no_loops_still_has_them_closed_by_gap() {
    // `formed` is a twist-register test, not a distance test: a design can read
    // 0-of-N formed with every rung gap closed. A UI showing the boolean alone
    // would report total failure on loops that are physically in contact.
    if skip("the zero-formed gap rule") {
        return;
    }
    let mut exercised = 0usize;
    for (name, l) in &solved_all() {
        let s = &l.scene;
        let (formed, total) = s.report_summary.kl_formed;
        if total == 0 || formed != 0 {
            continue;
        }
        exercised += 1;
        for u in &s.kl_units {
            assert!(
                u.gap_ang < 10.5,
                "{name} {}: gap {:.3} A is not closed — the premise of the rule fails",
                u.key,
                u.gap_ang
            );
            assert!(
                !u.formed,
                "{name} {}: formed in a 0-of-{total} design",
                u.key
            );
            assert!(
                u.twist_error_deg > 5.0,
                "{name} {}: twist under tolerance yet not formed",
                u.key
            );
        }
    }
    println!("{exercised} design(s) read zero formed with every gap closed");
}

#[test]
#[ignore = "solves every design in the registry; run explicitly"]
fn distinct_failure_modes_are_never_pooled_into_one_population() {
    // A loop that travelled fails differently from one that merely
    // mis-registered; the panel groups by `FailureMode` so the two are never
    // averaged together. Where a design carries both, their mean twist errors
    // must be separated.
    if skip("the failure-mode split") {
        return;
    }
    let mut exercised = 0usize;
    for (name, l) in &solved_all() {
        let stats = l.scene.kl_stats();
        let get = |m: FailureMode| stats.by_mode.iter().find(|x| x.0 == m).copied();
        let (Some(travelled), Some(misreg)) =
            (get(FailureMode::Travelled), get(FailureMode::MisRegistered))
        else {
            continue;
        };
        exercised += 1;
        assert!(
            travelled.3 > misreg.3,
            "{name}: the two populations are not separated — travelled {:.3} deg, \
             mis-registered {:.3} deg",
            travelled.3,
            misreg.3
        );
        assert!(
            travelled.1 > 0 && misreg.1 > 0,
            "{name}: a mode present with an empty population"
        );
    }
    println!("{exercised} design(s) carry both failure modes");
}

#[test]
#[ignore = "solves every design in the registry; run explicitly"]
fn a_loop_open_at_built_is_separated_from_the_formed_ones_by_twist_not_by_gap() {
    // Openness at BUILT is determined by the maximum rung gap, never the mean.
    // Relaxation closes that gap, so at relaxed the open loops are
    // indistinguishable by gap from the ones that formed; twist register is
    // what still separates them.
    if skip("the open-at-built separation") {
        return;
    }
    let mut exercised = 0usize;
    for (name, l) in &solved_all() {
        let s = &l.scene;
        // Only open loops that did NOT form. Relaxation can legitimately bring
        // an open-at-built loop into register, so asserting over all open loops
        // would misreport the solver working as a defect.
        let open: Vec<&_> = s
            .kl_units
            .iter()
            .filter(|u| u.declared_open && !u.formed)
            .collect();
        if open.is_empty() || s.kl_units.iter().all(|u| !u.formed) {
            continue;
        }
        exercised += 1;
        let worst_formed = s
            .kl_units
            .iter()
            .filter(|u| u.formed)
            .map(|u| u.twist_error_deg)
            .fold(f64::NEG_INFINITY, f64::max);
        for u in &open {
            assert!(
                u.gap_ang < 10.5,
                "{name} {}: relaxed gap {:.3} A — the loop did not close after all",
                u.key,
                u.gap_ang
            );
            assert!(
                u.twist_error_deg > worst_formed,
                "{name} {}: twist {:.3} deg does not exceed the worst formed loop's \
                 {worst_formed:.3}",
                u.key,
                u.twist_error_deg
            );
        }
    }
    println!("{exercised} design(s) carry a loop open at the built geometry");
}

#[test]
#[ignore = "solves every design in the registry; run explicitly"]
fn a_bulged_loop_is_told_from_a_standard_one_by_rise_asymmetry() {
    // Rise asymmetry is the classification signal: a pair-distance window alone
    // misclassifies designs whose standard KLs sit below the bKL band, so
    // distance is carried only as corroboration.
    if skip("the bulged-loop signature") {
        return;
    }
    let mut exercised = 0usize;
    for (name, l) in &solved_all() {
        let b = &l.scene.bkl_units;
        if b.is_empty() {
            continue;
        }
        exercised += 1;
        for u in b {
            assert_eq!(u.pairs.len(), 6, "{name}: a bKL binds a 6-bp bulge");
            let mean = u.mean_pair_ang.expect("coordinates were supplied");
            let asym = u.rise_asymmetry_ang.expect("coordinates were supplied");
            assert!(
                (10.5..=11.1).contains(&mean),
                "{name}: bKL mean pair {mean:.3} A outside the bulged band"
            );
            assert!(
                asym > 0.25,
                "{name}: bKL rise asymmetry {asym:.3} A is too symmetric to be bulged"
            );
        }
    }
    println!("{exercised} design(s) carry undeclared bulged loops");
}
