use super::*;
use crate::model::kissing_loop::max_rel_fd_error;

/// A KL flanked by two stems, each long enough to give a direction, with a
/// controllable bend angle on each side.
///
/// Layout along z: stem 1 (0..12), KL, stem 2 (12..24).
fn bent_site(tilt1_deg: f64, tilt2_deg: f64) -> (Positions, Vec<BendSite>) {
    let mut rows: Vec<Vec3> = Vec::new();
    let dir = |deg: f64| -> Vec3 {
        let t = deg.to_radians();
        [t.sin(), 0.0, t.cos()]
    };
    let d1 = dir(tilt1_deg);
    let d2 = dir(tilt2_deg);
    // stem 1: 6 pairs marching in -d1 away from the seam at the origin
    for k in 0..6 {
        let s = 0.34 * k as f64;
        rows.push([-s * d1[0] - 0.5, -1.0, -s * d1[2]]);
        rows.push([-s * d1[0] + 0.5, -1.0, -s * d1[2]]);
    }
    // stem 2: 6 pairs marching in +d2 away from a seam 4 nm along z
    for k in 0..6 {
        let s = 0.34 * k as f64;
        rows.push([s * d2[0] - 0.5, 1.0, 4.0 + s * d2[2]]);
        rows.push([s * d2[0] + 0.5, 1.0, 4.0 + s * d2[2]]);
    }
    let pos = Positions::from_rows(&rows);
    let site = BendSite {
        key: "t".to_string(),
        a1: ((0, 1), (2 * NSTEP, 2 * NSTEP + 1)),
        a2: ((12, 13), (12 + 2 * NSTEP, 13 + 2 * NSTEP)),
    };
    (pos, vec![site])
}

#[test]
fn a_symmetric_bend_reads_zero_and_an_asymmetric_one_does_not() {
    let t = BendBalanceTerm::new(Vec::new(), K_BEND_BALANCE, BEND_TARGET);
    // Equal and opposite tilts: the two stems bend symmetrically about the KL,
    // so `u1·c` and `u2·c` cancel. That is the whole claim of the term.
    let (pos, sites) = bent_site(20.0, -20.0);
    let t_sym = BendBalanceTerm::new(sites, t.k, t.target);
    let s_sym = t_sym.imbalances(&pos)[0].1;
    assert!(s_sym.abs() < 1e-12, "symmetric bend must read 0, got {s_sym:e}");

    // Same TOTAL bend, distributed asymmetrically: must read nonzero.
    let (pos2, sites2) = bent_site(40.0, 0.0);
    let t_asym = BendBalanceTerm::new(sites2, t.k, t.target);
    let s_asym = t_asym.imbalances(&pos2)[0].1;
    assert!(s_asym.abs() > 1e-3, "asymmetric bend must be priced, got {s_asym:e}");
}

#[test]
fn total_bend_is_left_free() {
    // Distinguishing property: bending both stems equally (large total bend, balanced) must not be penalised - else designed curvature would be fought.
    let t0 = BendBalanceTerm::new(Vec::new(), K_BEND_BALANCE, BEND_TARGET);
    for tilt in [5.0, 15.0, 30.0] {
        let (pos, sites) = bent_site(tilt, -tilt);
        let t = BendBalanceTerm::new(sites, t0.k, t0.target);
        let (e, _g) = t.energy_gradient(&pos);
        assert!(e < 1e-18, "balanced bend of {tilt} deg costs {e:e}");
    }
}

#[test]
fn gradient_matches_finite_differences() {
    let (pos, sites) = bent_site(35.0, -8.0);
    let t = BendBalanceTerm::new(sites, K_BEND_BALANCE, BEND_TARGET);
    let touched: Vec<usize> = t
        .sites
        .iter()
        .flat_map(|s| {
            [s.a1.0 .0, s.a1.0 .1, s.a1.1 .0, s.a1.1 .1, s.a2.0 .0, s.a2.0 .1, s.a2.1 .0, s.a2.1 .1]
        })
        .collect();
    let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| t.energy_gradient(p));
    assert!(worst < 1e-6, "analytic gradient must be FD-exact: {worst:e}");
}

#[test]
fn a_degenerate_site_reports_nan_not_zero() {
    // Collapsed anchors make `u1` undefined. Reporting 0.0 there would read as
    // "perfectly balanced" and hide the defect; Python reports NaN.
    let (pos, mut sites) = bent_site(10.0, -10.0);
    sites[0].a1 = ((0, 1), (0, 1)); // P1 == Q1
    let t = BendBalanceTerm::new(sites, K_BEND_BALANCE, BEND_TARGET);
    assert!(t.imbalances(&pos)[0].1.is_nan());
    // ...and it is priced at its worst case, a barrier rather than a NaN total or a free
    // site.
    let (e, g) = t.energy_gradient(&pos);
    assert_eq!(e.to_bits(), t.e_max().to_bits());
    assert!(g.iter().all(|x| x.is_finite()));
}

/// [`bent_site`] with stem 2 translated by `-lam` times the chord `P2 - P1`: the chord is
/// `1 - lam` of what it was, collapsed at `lam = 1`.
fn chord_collapsed(lam: f64) -> (Positions, Vec<BendSite>) {
    let (pos, sites) = bent_site(35.0, -8.0);
    let mid =
        |a: usize, b: usize| crate::linalg::scale(crate::linalg::add(pos.row(a), pos.row(b)), 0.5);
    let ch = crate::geom::sub(mid(12, 13), mid(0, 1));
    let mut rows: Vec<Vec3> = pos.rows().collect();
    for row in rows.iter_mut().skip(12) {
        *row = crate::geom::sub(*row, crate::linalg::scale(ch, lam));
    }
    (Positions::from_rows(&rows), sites)
}

#[test]
fn a_collapsed_chord_rises_to_the_worst_case_without_a_jump() {
    let (_, sites) = chord_collapsed(0.0);
    let t = BendBalanceTerm::new(sites, K_BEND_BALANCE, BEND_TARGET);
    let e_max = t.e_max();
    let (mut last, mut seen_band) = (f64::NAN, 0);
    let n = 4000;
    for k in 0..=n {
        let lam = 0.9 + 0.2 * k as f64 / n as f64;
        let (pos, _) = chord_collapsed(lam);
        let (e, g) = t.energy_gradient(&pos);
        assert!(e.is_finite() && g.iter().all(|x| x.is_finite()), "lam {lam}");
        assert!(e <= e_max * (1.0 + 1e-12), "lam {lam}: {e} above {e_max}");
        let nc = (1.0 - lam).abs() * 4.0_f64.hypot(2.0);
        if nc <= BEND_BALANCE_COND_LO_NM {
            assert_eq!(
                e.to_bits(),
                e_max.to_bits(),
                "lam {lam}: a collapsed chord is the worst case"
            );
        } else if nc < BEND_BALANCE_COND_HI_NM {
            seen_band += 1;
        }
        if k > 0 {
            assert!((e - last).abs() < 0.01 * e_max, "lam {lam}: {last} -> {e}");
        }
        last = e;
    }
    assert!(seen_band > 10, "the scan crosses the taper: {seen_band}");
}

#[test]
fn the_gradient_holds_inside_the_chord_taper() {
    let (_, sites) = chord_collapsed(0.0);
    let t = BendBalanceTerm::new(sites, K_BEND_BALANCE, BEND_TARGET);
    for lam in [0.96, 0.97, 0.98, 1.02, 1.03] {
        let (pos, _) = chord_collapsed(lam);
        let (worst, rel) = crate::solve::termcheck::central_difference_max_abs(
            &pos,
            |p| t.energy_gradient(p),
            1e-6,
            None,
        );
        assert!(rel < 1e-6, "lam {lam}: {worst:e}, {rel:e}");
    }
}

#[test]
fn a_stem_shorter_than_nstep_is_omitted_rather_than_measured_badly() {
    let mut rows: Vec<Vec3> = Vec::new();
    for k in 0..3 {
        rows.push([-0.5, 0.0, -0.34 * k as f64]);
        rows.push([0.5, 0.0, -0.34 * k as f64]);
    }
    for k in 0..6 {
        rows.push([-0.5, 0.0, 2.0 + 0.34 * k as f64]);
        rows.push([0.5, 0.0, 2.0 + 0.34 * k as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let short: Vec<(usize, usize)> = (0..3).map(|k| (2 * k, 2 * k + 1)).collect();
    let long: Vec<(usize, usize)> = (0..6).map(|k| (6 + 2 * k, 7 + 2 * k)).collect();
    let pairs: Vec<(usize, usize)> = short.iter().chain(&long).copied().collect();
    let mut kl = KissingLoop::from_ranges("k", (0, 2), (6, 8), f64::NAN, 0.5);
    kl.pairs = vec![(1, 7), (3, 9), (5, 11)];
    let sites = bend_sites(&pos, &pairs, &[kl], &[short, long], NSTEP);
    assert!(sites.is_empty(), "a 3-bp stem gives a noisy direction; omission is the honest answer");
}
