use super::*;
use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};

/// Two parallel ideal duplexes a helix diameter apart, the second rotated about
/// the shaft by `prop_deg` so the two base-pair vectors differ by that much.
fn propeller_fixture(
    n_bp: usize,
    sep: f64,
    prop_deg: f64,
) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (r_bb, rise, delta, tw) = (0.7553_f64, 0.281_f64, 81.39_f64, 32.73_f64);
    let mut rows: Vec<Vec3> = Vec::new();
    let mut segs = Vec::new();
    for arm in 0..2 {
        let base = rows.len();
        let extra = if arm == 0 { 0.0 } else { prop_deg.to_radians() };
        let cx = if arm == 0 { 0.0 } else { sep };
        for k in 0..n_bp {
            let om = tw.to_radians() * k as f64 + extra;
            rows.push([cx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
        }
        for k in 0..n_bp {
            let om = tw.to_radians() * k as f64 + delta.to_radians() + extra;
            rows.push([cx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
        }
        segs.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
    }
    (Positions::from_rows(&rows), segs)
}

fn term_for(pos: &Positions, segs: &[Vec<(usize, usize)>]) -> PropellerTerm {
    let js = find_junctions(pos, segs, COAXIAL_K_THETA, None, None);
    PropellerTerm::new(
        pos,
        segs,
        &js,
        K_PROPELLER,
        MIN_STACK_BP,
        PROPELLER_SCALE_WITH_CURL,
        PROPELLER_FD_H,
    )
}

#[test]
fn the_derived_stiffness_matches_its_closed_form() {
    // K_PROPELLER is derived, not tuned: a GC/GC stack (3.4 kcal/mol) spent
    // over a 25 deg break angle, twice.
    let want = 2.0 * 3.4 * 6.9477 / (25.0_f64.to_radians()).powi(2);
    assert!((K_PROPELLER - want).abs() < 1e-12, "{K_PROPELLER} vs {want}");
    // ~248, and curl is ~5.6x stiffer before scales.
    assert!((K_PROPELLER - 248.0).abs() < 1.0, "{K_PROPELLER}");
    // 22.5:1 ratio is BARE curl vs EFFECTIVE propeller; `curl_scale` applies to neither term here.
    let ratio = crate::solve::curl::K_CURL / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL);
    assert!(
        (ratio - crate::solve::curl::CURL_TO_PROPELLER_RATIO).abs() < 0.1,
        "curl:effective-propeller ratio {ratio} vs the recorded {}",
        crate::solve::curl::CURL_TO_PROPELLER_RATIO
    );
    // The other two readings, pinned so the asymmetry stays visible.
    let both_scaled = (crate::solve::curl::K_CURL * crate::solve::curl::CURL_SCALE_DEFAULT)
        / (K_PROPELLER * crate::units::PROPELLER_SCALE);
    assert!((both_scaled - 1.880_578_918_579_699).abs() < 1e-9, "{both_scaled}");
    // Adopted, curl still outprices propeller: the rule the two scales keep.
    assert!(both_scaled > 1.0);
    let neither = crate::solve::curl::K_CURL / K_PROPELLER;
    assert!((neither - 5.641_736_755_739_098).abs() < 1e-9, "{neither}");
}

#[test]
fn the_polarity_canonicalisation_folds_the_angle_onto_a_half_turn() {
    // A base-pair vector's sense depends on strand order, so the same geometry
    // reads phi or phi +/- 180. A listed-pair FLIP must give the same angle.
    let (pos, segs) = propeller_fixture(11, 2.3, 30.0);
    let ax = [1.0, 0.0, 0.0];
    let (pa, pb) = (segs[0][5], segs[1][5]);
    let p0 = phi(&pos, pa, pb, ax).expect("defined");
    let flipped = phi(&pos, (pa.1, pa.0), pb, ax).expect("defined");
    assert!(
        (p0 - flipped).abs() < 1e-12,
        "strand order must not change the canonical angle: {p0} vs {flipped}"
    );
    // And the result is inside (-90, 90].
    for p in [p0, flipped] {
        assert!(
            p > -std::f64::consts::FRAC_PI_2 && p <= std::f64::consts::FRAC_PI_2,
            "{p} rad = {} deg is outside the fold",
            p.to_degrees()
        );
    }
}

#[test]
fn the_shaft_requires_both_base_pair_vectors_to_be_transverse() {
    // Every accepted record must clear 45 deg on BOTH vectors.
    let (pos, segs) = propeller_fixture(11, 2.3, 30.0);
    let t = term_for(&pos, &segs);
    assert!(!t.is_empty(), "the fixture must yield a record");
    for r in &t.recs {
        for q in [r.pair_a, r.pair_b] {
            let v = sub(pos.row(q.1), pos.row(q.0));
            let v = scale(v, 1.0 / norm(v));
            let ang = dot(r.axis, v).abs().clamp(0.0, 1.0).acos().to_degrees();
            assert!(
                ang >= TRANSVERSE_MIN_DEG,
                "pair {q:?} sits {ang} deg from the shaft, under the {TRANSVERSE_MIN_DEG} cut"
            );
        }
    }
    // And the shaft is a unit vector, since the angle depends on it.
    for r in &t.recs {
        assert!((norm(r.axis) - 1.0).abs() < 1e-12);
    }
}

#[test]
fn the_term_rests_at_the_built_angle() {
    for prop in [0.0_f64, 30.0, 75.0] {
        let (pos, segs) = propeller_fixture(11, 2.3, prop);
        let t = term_for(&pos, &segs);
        if t.is_empty() {
            continue;
        }
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(e, 0.0, "prop {prop}: built energy should be identically 0");
        // The finite-difference floor at a quadratic minimum: not exactly zero.
        let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        assert!(ginf < 1e-6, "prop {prop}: gradient floor {ginf:e}");
        for d in t.deviation_deg(&pos) {
            assert!(d.abs() < 1e-9, "prop {prop}: deviation {d}");
        }
    }
}

#[test]
fn rotating_one_stack_about_the_shaft_costs_the_harmonic_energy() {
    let (pos, segs) = propeller_fixture(11, 2.3, 0.0);
    let t = term_for(&pos, &segs);
    assert!(!t.is_empty());
    // Rotate stack B about its own axis (+z through its centre) by 12 deg,
    // changing its base-pair vector's azimuth without moving the shaft.
    let th = 12.0_f64.to_radians();
    let mut rot = pos.clone();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = rot.row(x);
            let (dx, dy) = (r[0] - 2.3, r[1]);
            rot.set_row(
                x,
                [2.3 + dx * th.cos() - dy * th.sin(), dx * th.sin() + dy * th.cos(), r[2]],
            );
        }
    }
    let dev = t.deviation_deg(&rot);
    let (e, _) = t.energy_gradient(&rot);
    // The energy must be the harmonic form at the measured deviation; the
    // deviation need not equal 12 deg since the observable is an azimuth.
    let d = dev[0].to_radians();
    let want = 0.5 * t.k * d * d;
    assert!(
        (e - want).abs() < 1e-9 * want.max(1.0),
        "E {e} should be 0.5 k dev^2 = {want} at dev {} deg",
        dev[0]
    );
    assert!(dev[0].abs() > 1.0, "the rotation must move the observable");
}

#[test]
fn the_gradient_matches_a_central_difference_of_its_own_energy() {
    // `rec.axis` is fixed at construction, so finite-difference and exact gradients agree to truncation error.
    let (pos, segs) = propeller_fixture(11, 2.3, 0.0);
    let t = term_for(&pos, &segs);
    let th = 20.0_f64.to_radians();
    let mut p = pos.clone();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = p.row(x);
            let (dx, dy) = (r[0] - 2.3, r[1]);
            p.set_row(
                x,
                [2.3 + dx * th.cos() - dy * th.sin(), dx * th.sin() + dy * th.cos(), r[2]],
            );
        }
    }
    assert!(t.energy_gradient(&p).0 > 0.0, "must be active to test");
    let touched: Vec<usize> =
        t.recs.iter().flat_map(|r| [r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1]).collect();
    let worst = crate::solve::termcheck::central_difference_max_rel(
        &p,
        |q| t.energy_gradient(q),
        1e-6,
        Some(&touched),
    );
    assert!(worst < 1e-5, "max relative gradient error {worst:e}");
}

#[test]
fn this_terms_stack_floor_is_six_not_the_eight_the_other_two_use() {
    let (pos, segs) = propeller_fixture(7, 2.3, 30.0);
    let t = term_for(&pos, &segs);
    assert!(
        !t.is_empty(),
        "7 bp CLEARS this term's floor of 6 — it is curl and crossover that \
             require 8, and conflating the three drops real records"
    );
    // 5 bp is genuinely below it.
    let (pos5, segs5) = propeller_fixture(5, 2.3, 30.0);
    let t5 = term_for(&pos5, &segs5);
    assert!(t5.is_empty(), "5 bp is below MIN_STACK_BP = 6");
    assert_eq!(t5.energy_gradient(&pos5).0, 0.0);
}

#[test]
fn the_stack_axis_here_is_a_different_routine_from_the_other_two() {
    // Three axis routines coexist and give different answers on the same
    // stack; unifying them would silently recalibrate whichever term lost its own.
    let (pos, segs) = propeller_fixture(33, 2.3, 0.0);
    let line = stack_axis(&pos, &segs[0]).expect("33 bp");
    let screw = crate::solve::junction::stack_axis(&pos, &segs[0]);
    let exact = crate::solve::curl::smoothed_axis(&pos, &segs[0], MIN_STACK_BP).expect("33 bp");
    // All three point along +z on an ideal duplex.
    for (name, ax) in [("line", line), ("screw", screw), ("exact", exact)] {
        assert!(ax[2] > 0.99, "{name} axis {ax:?}");
    }
    // The floors differ too, and by the same logic must not be unified.
    assert_eq!(MIN_STACK_BP, 6);
    assert_eq!(crate::solve::curl::MIN_AXIS_BP, 8);
    assert_eq!(crate::solve::crossover::MIN_STACK_BP, 8);
    // ...but they are not the same vector.
    let d_line_exact = (0..3).fold(0.0_f64, |m, k| m.max((line[k] - exact[k]).abs()));
    assert!(
        d_line_exact > 1e-12,
        "the line fit and the closed form should differ, got {d_line_exact:e}"
    );
}

/// `pos` with record 0's first pair turned onto the shaft: its vector's component
/// perpendicular to the shaft is `1 - lam` of what it was.
fn pair_onto_shaft(t: &PropellerTerm, pos: &Positions, lam: f64) -> Positions {
    let r = &t.recs[0];
    let ax = r.axis;
    let v = sub(pos.row(r.pair_a.1), pos.row(r.pair_a.0));
    let perp = sub(v, scale(ax, dot(v, ax)));
    let mut p = pos.clone();
    p.set_row(r.pair_a.1, sub(pos.row(r.pair_a.1), scale(perp, lam)));
    p
}

#[test]
fn a_pair_turned_onto_the_shaft_rises_to_the_worst_case_without_a_jump() {
    // Where a pair vector has no length perpendicular to the shaft the angle takes every
    // value within a vanishing displacement: the record fades to its worst case instead.
    let (pos, segs) = propeller_fixture(11, 2.3, 10.0);
    let t = term_for(&pos, &segs);
    assert!(!t.is_empty());
    let r = &t.recs[0];
    let v = sub(pos.row(r.pair_a.1), pos.row(r.pair_a.0));
    let p0 = norm(sub(v, scale(r.axis, dot(v, r.axis))));
    let (mut last, mut seen_band) = (f64::NAN, 0);
    let n = 4000;
    for k in 0..=n {
        let lam = 0.8 + 0.4 * k as f64 / n as f64;
        let p = pair_onto_shaft(&t, &pos, lam);
        let e0 = t.e_batch(&p)[0];
        assert!(e0.is_finite() && e0 <= t.e_max(0) * (1.0 + 1e-12), "lam {lam}: {e0}");
        let q = (1.0 - lam).abs() * p0;
        if q <= PROPELLER_COND_LO_NM {
            assert_eq!(e0.to_bits(), t.e_max(0).to_bits(), "lam {lam}: the worst case");
        } else if q < PROPELLER_COND_HI_NM {
            seen_band += 1;
        }
        if k > 0 {
            assert!((e0 - last).abs() < 0.02 * t.e_max(0), "lam {lam}: {last} -> {e0}");
        }
        last = e0;
    }
    assert!(seen_band > 10, "the scan crosses the taper: {seen_band}");
}

#[test]
fn the_departure_wraps_on_the_same_half_turn_as_the_fold() {
    use crate::solve::propeller::wrap_half_turn;
    let deg = |x: f64| x.to_radians();
    // inside the half turn: unchanged, bit for bit
    for x in [-89.9, -30.0, 0.0, 12.5, 89.9, 90.0] {
        assert_eq!(wrap_half_turn(deg(x)), deg(x).sin().atan2(deg(x).cos()), "{x}");
    }
    // a pair crossing the fold: rest 60, phi 89 -> -89 is a 2 deg move, not a 149 deg one
    assert!((wrap_half_turn(deg(89.0 - 60.0)).to_degrees() - 29.0).abs() < 1e-9);
    assert!((wrap_half_turn(deg(-89.0 - 60.0)).to_degrees() - 31.0).abs() < 1e-9);
    // continuity of the energy across the fold
    let e = |d: f64| 0.5 * wrap_half_turn(d).powi(2);
    let (a, b) = (e(deg(89.999 - 60.0)), e(deg(-89.999 - 60.0)));
    assert!((a - b).abs() < 1e-3, "{a} vs {b}");
}

// ── The analytic gradient (a probe, off by default) against central differences of the same energy ──

/// One record on four nucleotides: pair_a (0, 1), pair_b (2, 3), shaft along +z.
fn one_record(live: bool, rest: f64) -> PropellerTerm {
    let rec = PropellerRecord {
        body_a: 0,
        body_b: 1,
        pair_a: (0, 1),
        pair_b: (2, 3),
        axis: [0.0, 0.0, 1.0],
        rest,
    };
    PropellerTerm {
        recs: vec![rec],
        k: K_PROPELLER * PROPELLER_SCALE_WITH_CURL,
        live_shaft: live,
        h: PROPELLER_FD_H,
        n_nt: 4,
        weights: Vec::new(),
    }
}

fn lcg(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64 / (1u64 << 53) as f64) - 0.5
}

fn total(t: &PropellerTerm, x: &[f64]) -> f64 {
    t.e_batch(&Positions::from_flat(x.to_vec()).unwrap()).iter().sum()
}

#[test]
fn the_analytic_gradient_matches_central_differences_at_random_states() {
    let mut seed = 7u64;
    for live in [true, false] {
        for trial in 0..40 {
            let rest = 0.6 * lcg(&mut seed);
            let t = one_record(live, rest);
            // Pair a along x at z = 0, pair b turned by a random angle at z = 0.34, both jittered.
            let th = 1.2 * lcg(&mut seed);
            // Odd trials tilt pair b nearly along the shaft, its perpendicular part inside the
            // conditioning taper (0.05-0.20 nm), so the weight and its derivative are exercised.
            let (rb, zb, jit) = if trial % 2 == 0 { (0.5, 0.0, 0.08) } else { (0.065, 0.45, 0.02) };
            let base = [
                [-0.5, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [-rb * th.cos(), -rb * th.sin(), 0.34 - zb],
                [rb * th.cos(), rb * th.sin(), 0.34 + zb],
            ];
            let x: Vec<f64> = base
                .iter()
                .flat_map(|p| p.iter().map(|v| v + jit * lcg(&mut seed)).collect::<Vec<_>>())
                .collect();
            let pos = Positions::from_flat(x.clone()).unwrap();
            let mut g = vec![0.0; 12];
            let e = t.accumulate_analytic(&pos, &mut g);
            let mut gf = vec![0.0; 12];
            assert_eq!(
                e.to_bits(),
                t.accumulate_fd(&pos, &mut gf).to_bits(),
                "the energy is the batched one, bit for bit"
            );
            for k in 0..12 {
                let h = 1e-6;
                let (mut xp, mut xm) = (x.clone(), x.clone());
                xp[k] += h;
                xm[k] -= h;
                let fd = (total(&t, &xp) - total(&t, &xm)) / (2.0 * h);
                assert!(
                    (fd - g[k]).abs() < 1e-5 * (1.0 + fd.abs()),
                    "live {live} trial {trial} coord {k}: analytic {} fd {fd}",
                    g[k]
                );
            }
        }
    }
}

#[test]
fn on_the_conditioning_taper_corner_the_analytic_slope_matches_the_energy() {
    // Pair b's vector has a perpendicular part of exactly the taper's upper corner about the
    // live shaft: the energy is C1 there, its second derivative jumps.
    let t = one_record(true, 0.2);
    let hi = PROPELLER_COND_HI_NM;
    let vb = [hi * 0.8f64.cos(), hi * 0.8f64.sin(), 0.9];
    let mb = [0.0, 0.0, 0.34];
    let x = vec![
        -0.5,
        0.0,
        0.0,
        0.5,
        0.0,
        0.0,
        mb[0] - 0.5 * vb[0],
        mb[1] - 0.5 * vb[1],
        mb[2] - 0.5 * vb[2],
        mb[0] + 0.5 * vb[0],
        mb[1] + 0.5 * vb[1],
        mb[2] + 0.5 * vb[2],
    ];
    let pos = Positions::from_flat(x.clone()).unwrap();
    let mut g = vec![0.0; 12];
    t.accumulate_analytic(&pos, &mut g);
    let mut seed = 11u64;
    for _ in 0..20 {
        let dir: Vec<f64> = (0..12).map(|_| lcg(&mut seed)).collect();
        let nd = dir.iter().map(|v| v * v).sum::<f64>().sqrt();
        let dir: Vec<f64> = dir.iter().map(|v| v / nd).collect();
        let h = 1e-9;
        let xp: Vec<f64> = x.iter().zip(&dir).map(|(a, b)| a + h * b).collect();
        let xm: Vec<f64> = x.iter().zip(&dir).map(|(a, b)| a - h * b).collect();
        let fd = (total(&t, &xp) - total(&t, &xm)) / (2.0 * h);
        let an: f64 = g.iter().zip(&dir).map(|(a, b)| a * b).sum();
        assert!((fd - an).abs() < 1e-4, "slope along a direction: analytic {an} energy {fd}");
    }
}

// ── P8b: the shipped gradient is the batched central difference, one-sided at the taper corners ──

/// Pair a along x at z = 0; pair b's vector has a part `perp` perpendicular to +z (both the
/// construction-time and the live shaft here) and 0.9 nm along it, centred at z = 0.34.
fn corner_state(perp: f64, th: f64) -> Vec<f64> {
    let vb = [perp * th.cos(), perp * th.sin(), 0.9];
    let mb = [0.0, 0.0, 0.34];
    vec![
        -0.5,
        0.0,
        0.0,
        0.5,
        0.0,
        0.0,
        mb[0] - 0.5 * vb[0],
        mb[1] - 0.5 * vb[1],
        mb[2] - 0.5 * vb[2],
        mb[0] + 0.5 * vb[0],
        mb[1] + 0.5 * vb[1],
        mb[2] + 0.5 * vb[2],
    ]
}

#[test]
fn away_from_the_taper_corners_the_gradient_is_the_previous_releases_bit_for_bit() {
    // Random one-record states, inside and outside the taper band but no length within 4 h of a
    // corner, and a two-stack fixture turned off its rest: the default gradient is the previous
    // release's batched central difference, every coordinate bit for bit.
    let corners = [PROPELLER_COND_LO_NM, PROPELLER_COND_HI_NM];
    let mut seed = 23u64;
    let mut tested = 0;
    for live in [true, false] {
        for trial in 0..40 {
            let t = one_record(live, 0.6 * lcg(&mut seed));
            let th = 1.2 * lcg(&mut seed);
            let (rb, zb, jit) = if trial % 2 == 0 { (0.5, 0.0, 0.08) } else { (0.065, 0.45, 0.02) };
            let base = [
                [-0.5, 0.0, 0.0],
                [0.5, 0.0, 0.0],
                [-rb * th.cos(), -rb * th.sin(), 0.34 - zb],
                [rb * th.cos(), rb * th.sin(), 0.34 + zb],
            ];
            let x: Vec<f64> = base
                .iter()
                .flat_map(|p| p.iter().map(|v| v + jit * lcg(&mut seed)).collect::<Vec<_>>())
                .collect();
            let pos = Positions::from_flat(x).unwrap();
            let q = t.cond_lengths(&pos, &t.recs[0]);
            if q.iter().any(|l| corners.iter().any(|c| (l - c).abs() < 4.0 * t.h)) {
                continue;
            }
            let (mut g, mut g6) = (vec![0.0; 12], vec![0.0; 12]);
            let e = t.accumulate_fd(&pos, &mut g);
            let e6 = t.accumulate_fd_central(&pos, &mut g6);
            assert_eq!(e.to_bits(), e6.to_bits());
            for k in 0..12 {
                assert_eq!(
                    g[k].to_bits(),
                    g6[k].to_bits(),
                    "live {live} trial {trial} coord {k}: {} vs {}",
                    g[k],
                    g6[k]
                );
            }
            tested += 1;
        }
    }
    assert!(tested >= 60, "only {tested} states tested");
    let (pos, segs) = propeller_fixture(11, 2.3, 0.0);
    let t = term_for(&pos, &segs);
    let th = 20.0_f64.to_radians();
    let mut p = pos.clone();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = p.row(x);
            let (dx, dy) = (r[0] - 2.3, r[1]);
            p.set_row(
                x,
                [2.3 + dx * th.cos() - dy * th.sin(), dx * th.sin() + dy * th.cos(), r[2]],
            );
        }
    }
    let (mut g, mut g6) = (vec![0.0; p.len() * 3], vec![0.0; p.len() * 3]);
    t.accumulate_fd(&p, &mut g);
    t.accumulate_fd_central(&p, &mut g6);
    assert!(g.iter().zip(&g6).all(|(a, b)| a.to_bits() == b.to_bits()), "fixture gradient differs");
    assert!(g.iter().any(|v| *v != 0.0), "must be active to test");
}

#[test]
fn across_a_taper_corner_the_one_sided_stencil_matches_the_derivative_on_its_side() {
    // A pair's perpendicular length 3e-6 nm either side of each corner (h = 1e-5 nm): the central
    // stencil straddles the corner, where the energy's second derivative jumps, and is biased; the
    // one-sided one stays on the record's side and matches the exact derivative there to its own
    // second-order truncation.
    let (mut worst_central, mut worst_one_sided) = (0.0_f64, 0.0_f64);
    for live in [true, false] {
        for c in [PROPELLER_COND_LO_NM, PROPELLER_COND_HI_NM] {
            for delta in [-3e-6, 3e-6] {
                let t = one_record(live, 0.05);
                assert!((t.h - 1e-5).abs() < 1e-18);
                let x = corner_state(c + delta, 0.8);
                let pos = Positions::from_flat(x).unwrap();
                let (mut ga, mut gf, mut gc) = (vec![0.0; 12], vec![0.0; 12], vec![0.0; 12]);
                t.accumulate_analytic(&pos, &mut ga);
                t.accumulate_fd(&pos, &mut gf);
                t.accumulate_fd_central(&pos, &mut gc);
                for k in 0..12 {
                    worst_one_sided =
                        worst_one_sided.max((gf[k] - ga[k]).abs() / (1.0 + ga[k].abs()));
                    worst_central = worst_central.max((gc[k] - ga[k]).abs() / (1.0 + ga[k].abs()));
                }
            }
        }
    }
    // The one-sided stencil's O(s^2) truncation where the taper's third derivative is largest,
    // against the straddling central difference's O(h) bias.
    eprintln!(
        "corner states: one-sided worst rel error {worst_one_sided:e}, central {worst_central:e}"
    );
    assert!(worst_one_sided < 2e-5, "one-sided worst relative error {worst_one_sided:e}");
    assert!(
        worst_central > 100.0 * worst_one_sided,
        "the states must straddle a corner (central {worst_central:e})"
    );
}
