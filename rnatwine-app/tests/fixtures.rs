//! The renderer's topology, pinned against PORT_LOG's recorded parity numbers.
//!
//! These are slow (they solve each design) but they are the assertion that the
//! *picture* agrees with the *metrics* — the requirement step 4 of the renderer
//! brief states. A render that draws KL bonds where the report says there are
//! none, or misses the nanopore's seven undeclared bKLs, fails here rather than
//! being noticed by eye or not at all.
//!
//! Run with `cargo test --release -p rnatwine-app -- --ignored`. They are
//! `#[ignore]`d by default because the nanopore fold is ~1.7 s and the whole set
//! is several seconds; the fast unit tests carry the per-function coverage.

use rnatwine_app::build_draw::{self, ViewOptions};
use rnatwine_run::loader;
use rnatwine_run::scene::{BondKind, FailureMode};

/// Expected topology per fixture, quoted from PORT_LOG.md's **end-to-end fold**
/// table (`fold(route="plain")`, release, rust column).
///
/// `(design, n_nt, kl_formed, kl_total, hard_clashes, stacks_disturbed, n_bkl,
///   energy)`
///
/// `stacks_disturbed` is the numerator only — the denominator in that table is
/// the count of stacks *scored*, not the count that exist, and the two differ.
/// The rows carry the port's own numbers, including the ones that are not
/// flattering: 6HBC_prog disturbs a stack and carries a hard clash, and the
/// nanopore carries 9.
const EXPECTED: &[(&str, usize, usize, usize, usize, usize, usize, f64)] = &[
    ("origami_base", 194, 1, 1, 0, 0, 0, 48.015943),
    ("origami_plus2", 198, 1, 1, 0, 0, 0, 48.189811),
    ("3HT", 262, 2, 2, 0, 0, 0, 96.101070),
    // 0/4 formed with every gap closed at 10.03 A. The boolean is a
    // twist-register test, not a distance test — asserted below.
    ("5HTA", 544, 0, 4, 0, 1, 0, 3289.988723),
    ("6HBC_prog", 720, 0, 5, 1, 1, 0, 4571.573056),
    ("Nanopore_8H_bKL", 2573, 19, 21, 9, 8, 7, 3055.513644),
];

#[test]
#[ignore = "solves every fixture; run explicitly"]
fn every_fixture_renders_the_topology_its_metrics_describe() {
    for &(name, n_nt, formed, total, clashes, dist, n_bkl, energy) in EXPECTED {
        let l = loader::load_and_solve(name).unwrap_or_else(|e| panic!("{name}: {e:#}"));
        let s = &l.scene;

        assert_eq!(s.n_nt, n_nt, "{name}: nucleotide count");
        assert_eq!(
            s.report_summary.kl_formed,
            (formed, total),
            "{name}: KL formed"
        );
        assert_eq!(s.report_summary.n_clashes, clashes, "{name}: hard clashes");
        assert_eq!(s.report_summary.stacks.0, dist, "{name}: stacks disturbed");
        assert!(
            (s.report_summary.energy - energy).abs() < 1e-3,
            "{name}: energy {} vs recorded {energy}",
            s.report_summary.energy
        );

        // Every declared KL must be drawn. A loop the report scores but the
        // renderer omits is the exact failure step 4 exists to catch.
        assert_eq!(s.kl_units.len(), total, "{name}: KL units drawn");
        let kl_bonds = s
            .bonds
            .iter()
            .filter(|b| matches!(b.kind, BondKind::KlFormed | BondKind::KlUnformed))
            .count();
        assert!(
            kl_bonds >= total * 6,
            "{name}: only {kl_bonds} KL bonds for {total} loops"
        );

        // The undeclared bKLs: 7 on the nanopore, 0 everywhere else.
        assert_eq!(s.bkl_units.len(), n_bkl, "{name}: undeclared bKLs");
        let bkl_bonds = s.bonds.iter().filter(|b| b.kind == BondKind::Bkl).count();
        assert_eq!(
            bkl_bonds,
            s.bkl_units.iter().map(|u| u.pairs.len()).sum::<usize>(),
            "{name}: bKL pairs not all drawn as bKL bonds"
        );

        // And they must actually reach the instance buffers, not just the scene.
        let data = build_draw::build(s, &ViewOptions::default());
        assert!(
            !data.spheres.is_empty() && !data.cylinders.is_empty(),
            "{name}: nothing drawn"
        );
        assert_eq!(
            data.spheres.len(),
            n_nt + 2 * s.clashes.len(),
            "{name}: sphere count"
        );
    }
}

#[test]
#[ignore = "solves two fixtures; run explicitly"]
fn the_zero_formed_designs_have_closed_gaps_and_a_split_clasp_population() {
    // The two rules the brief states in full. Asserting them at fixture level
    // rather than on a synthetic scene is what makes them regression-proof.
    for (name, n_loops) in [("5HTA", 4usize), ("6HBC_prog", 5)] {
        let l = loader::load_and_solve(name).unwrap();
        let s = &l.scene;
        assert_eq!(s.report_summary.kl_formed, (0, n_loops));

        // Every gap is closed at ~10.03 A despite 0 formed: the boolean is a
        // 5-degree twist-register test, so a UI showing it alone would report
        // total failure on loops that are all physically in contact.
        for u in &s.kl_units {
            assert!(
                u.gap_ang < 10.5,
                "{name} {}: gap {:.3} A is not closed — the premise of the rule fails",
                u.key,
                u.gap_ang
            );
            assert!(!u.formed);
            assert!(
                u.twist_error_deg > 5.0,
                "{name} {}: twist under tolerance yet not formed",
                u.key
            );
        }
    }

    // 6HBC_prog's clasp loop fails DIFFERENTLY from its four body loops: it had
    // to travel rather than re-register. The two must never be pooled.
    let l = loader::load_and_solve("6HBC_prog").unwrap();
    let stats = l.scene.kl_stats();
    let modes: Vec<FailureMode> = stats.by_mode.iter().map(|x| x.0).collect();
    assert!(
        modes.contains(&FailureMode::Travelled),
        "the clasp loop was pooled with the body loops: {:?}",
        stats.by_mode
    );
    let travelled = stats
        .by_mode
        .iter()
        .find(|x| x.0 == FailureMode::Travelled)
        .unwrap();
    let misreg = stats
        .by_mode
        .iter()
        .find(|x| x.0 == FailureMode::MisRegistered)
        .unwrap();
    assert_eq!((travelled.1, misreg.1), (1, 4), "population sizes");
    assert!(
        travelled.3 > 60.0 && misreg.3 < 20.0,
        "the two populations are not separated: travelled {:.3} deg, mis-registered {:.3} deg",
        travelled.3,
        misreg.3
    );
}

#[test]
#[ignore = "solves the nanopore; run explicitly"]
fn the_nanopore_open_loops_are_the_two_that_do_not_form() {
    // PORT_LOG: the two loops open at BUILT (0_1, 0_4) read max rung gaps
    // 24.18 / 24.63 A against means 15.80 / 16.06 — which is why openness comes
    // from the max and never the mean. But those maxima are a property of the
    // BUILT geometry: the relaxation closes both to 10.229 / 10.273 A, and at
    // relaxed they are indistinguishable from the 19 that formed *by gap*. What
    // separates them at relaxed is the twist register.
    //
    // That is the whole reason the UI shows gap AND twist rather than either
    // alone, and this test pins it: a viewer that flagged openness by relaxed
    // gap would find nothing to flag.
    let l = loader::load_and_solve("Nanopore_8H_bKL").unwrap();
    let s = &l.scene;

    let open: Vec<&_> = s.kl_units.iter().filter(|u| u.declared_open).collect();
    assert_eq!(open.len(), 2, "expected the 2 loops open at built");
    let keys: Vec<&str> = open.iter().map(|u| u.key.as_str()).collect();
    assert!(
        keys.contains(&"0_1") && keys.contains(&"0_4"),
        "wrong loops: {keys:?}"
    );

    // Neither formed, and both are among the design's only two failures.
    assert!(
        open.iter().all(|u| !u.formed),
        "an open-at-built loop reported as formed"
    );
    assert_eq!(s.kl_units.iter().filter(|u| !u.formed).count(), 2);

    // Their relaxed gaps really are within the closed population — the premise
    // above. If this ever stops holding, the reasoning in this test is stale.
    for u in &open {
        assert!(
            u.gap_ang < 10.5,
            "{}: relaxed gap {:.3} A — the loop did not close after all",
            u.key,
            u.gap_ang
        );
    }

    // And they are separated by TWIST, which is what the renderer colours them
    // by. PORT_LOG records 68.806 deg for 0_1 and 9.759 for 0_4 against a
    // 5-degree tolerance.
    let worst_formed = s
        .kl_units
        .iter()
        .filter(|u| u.formed)
        .map(|u| u.twist_error_deg)
        .fold(f64::NEG_INFINITY, f64::max);
    for u in &open {
        assert!(
            u.twist_error_deg > worst_formed,
            "{}: twist {:.3} deg does not exceed the worst formed loop's {worst_formed:.3}",
            u.key,
            u.twist_error_deg
        );
    }
}

#[test]
#[ignore = "solves the nanopore; run explicitly"]
fn the_nanopore_bkls_match_the_recorded_geometry() {
    // PORT_LOG: all seven read 10.79 A mean pair distance and 0.51 A rise
    // asymmetry, against 10.22-10.25 A for the design's closed standard KLs.
    // The rise asymmetry is the robust marker — a pair-distance window alone
    // misclassifies 5HTA and 6HBC_prog, whose standard KLs read 8.31-8.36 A.
    let l = loader::load_and_solve("Nanopore_8H_bKL").unwrap();
    let b = &l.scene.bkl_units;
    assert_eq!(b.len(), 7);
    for u in b {
        assert_eq!(u.pairs.len(), 6, "each nanopore bKL is 6 bp");
        let mean = u.mean_pair_ang.expect("coordinates were supplied");
        let asym = u.rise_asymmetry_ang.expect("coordinates were supplied");
        assert!(
            (mean - 10.79).abs() < 0.01,
            "mean pair {mean:.3} A vs recorded 10.79"
        );
        assert!(
            (asym - 0.51).abs() < 0.01,
            "rise asymmetry {asym:.3} A vs recorded 0.51"
        );
    }
}
