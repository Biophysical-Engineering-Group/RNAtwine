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
    assert!((both_scaled - 0.598_024_096_108_344_4).abs() < 1e-9, "{both_scaled}");
    // Adopted, both stiffnesses of the final stage come from the deposits' spread and are near
    // equal; in the first relax the propeller outprices curl.
    let final_stage = (crate::solve::curl::K_CURL * crate::solve::curl::CURL_SCALE_DEFAULT)
        / (K_PROPELLER * crate::solve::xobend::XO_PROPELLER_SCALE);
    assert!((final_stage - 0.967_676_530_919_651_1).abs() < 1e-9, "{final_stage}");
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
/// perpendicular to the shaft is `1 - lam` of what it was. Both ends move by half, so the
/// pair's midpoint, and with it the shaft read from the coordinates, stays where it was.
fn pair_onto_shaft(t: &PropellerTerm, pos: &Positions, lam: f64) -> Positions {
    let r = &t.recs[0];
    let ax = t.shaft(pos, r).expect("a shaft");
    let v = sub(pos.row(r.pair_a.1), pos.row(r.pair_a.0));
    let perp = sub(v, scale(ax, dot(v, ax)));
    let mut p = pos.clone();
    p.set_row(r.pair_a.0, crate::linalg::add(pos.row(r.pair_a.0), scale(perp, 0.5 * lam)));
    p.set_row(r.pair_a.1, sub(pos.row(r.pair_a.1), scale(perp, 0.5 * lam)));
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
    let ax = t.shaft(&pos, r).expect("a shaft");
    let v = sub(pos.row(r.pair_a.1), pos.row(r.pair_a.0));
    let p0 = norm(sub(v, scale(ax, dot(v, ax))));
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

// ── P8b: the shipped gradient is the batched central difference, one-sided at the taper corners ──
