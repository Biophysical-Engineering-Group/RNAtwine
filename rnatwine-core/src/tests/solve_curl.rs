use super::*;
use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};
use std::f64::consts::PI;

/// An ideal A-form duplex whose axis is exactly `+z`, plus a second stack
/// offset along `+x` at a controllable azimuth about that axis.
fn crossover_fixture(
    n_bp: usize,
    sep: f64,
    azim_deg: f64,
) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (r_bb, rise, delta, tw) = (0.7553_f64, 0.281_f64, 81.39_f64, 32.73_f64);
    let phi = azim_deg.to_radians();
    let mut rows: Vec<Vec3> = Vec::new();
    let mut segs = Vec::new();
    for arm in 0..2 {
        let base = rows.len();
        // Stack B's centre is placed at `azim_deg` around stack A's axis.
        let (cx, cy) = if arm == 0 { (0.0, 0.0) } else { (sep * phi.cos(), sep * phi.sin()) };
        for k in 0..n_bp {
            let om = tw.to_radians() * k as f64;
            rows.push([cx + r_bb * om.cos(), cy + r_bb * om.sin(), rise * k as f64]);
        }
        for k in 0..n_bp {
            let om = tw.to_radians() * k as f64 + delta.to_radians();
            rows.push([cx + r_bb * om.cos(), cy + r_bb * om.sin(), rise * k as f64 - 0.2732]);
        }
        segs.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
    }
    (Positions::from_rows(&rows), segs)
}

/// The `curl_scale` the Python reference energies below were generated under.
const SCALE: f64 = crate::units::CURL_SCALE_LEGACY;

fn term_for(pos: &Positions, segs: &[Vec<(usize, usize)>]) -> CurlTerm {
    let js = find_junctions(pos, segs, COAXIAL_K_THETA, None, None);
    CurlTerm::new(pos, segs, &js, K_CURL, SCALE, MIN_AXIS_BP, CURL_FD_H)
}

#[test]
fn the_exact_axis_recovers_an_ideal_helix_axis_from_four_midpoints() {
    // Exact on an ideal helix with no one-turn requirement; four midpoints is the minimum (two second differences).
    for n in [4usize, 6, 11, 33] {
        let (pos, segs) = crossover_fixture(n, 2.3, 0.0);
        let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
        let u = exact_axis(&m).expect("n >= 4 midpoints");
        assert!(u[2] > 0.999_999_9, "n={n}: axis should be +z to 7 digits, got {u:?}");
    }
    // Below the floor: None, not a wrong answer.
    let (pos, segs) = crossover_fixture(3, 2.3, 0.0);
    let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
    assert!(exact_axis(&m).is_none());
}

/// Midpoints from a first step `d0` and the second differences `e`, in order.
fn midpoints_from(d0: Vec3, e: &[Vec3]) -> Vec<Vec3> {
    let mut m = vec![[0.0; 3], d0];
    let mut d = d0;
    for &x in e {
        d = crate::linalg::add(d, x);
        let last = m[m.len() - 1];
        m.push(crate::linalg::add(last, d));
    }
    m
}

#[test]
fn a_helix_axis_carries_full_weight() {
    for n in [4usize, 8, 11, 33] {
        let (pos, segs) = crossover_fixture(n, 2.3, 0.0);
        let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
        let (u, w) = exact_axis_weighted(&m).expect("n >= 4 midpoints");
        assert_eq!((u, w), (exact_axis(&m).expect("axis"), 1.0), "n={n}");
    }
}

#[test]
fn an_axis_whose_sign_is_undetermined_has_no_weight() {
    // Second differences in the x-y plane with the mean step along x: their null direction is
    // z, perpendicular to the mean step, so the sign the mean step gives it is undetermined.
    let cycle = [[0.04, 0.1, 0.0], [-0.1, 0.04, 0.0], [-0.04, -0.1, 0.0], [0.1, -0.04, 0.0]];
    let e: Vec<Vec3> = (0..8).map(|k| cycle[k % 4]).collect();
    let m = midpoints_from([0.3, 0.0, 0.0], &e);
    let (u, w) = exact_axis_weighted(&m).expect("an axis");
    assert!(u[2].abs() > 0.999, "{u:?}");
    assert_eq!(w, 0.0);
    // Tilting the mean step out of the plane brings the record into the band, then past it.
    let mut last = 0.0;
    for tilt in [0.02, 0.05, 0.1, 0.3, 1.0] {
        let m = midpoints_from([0.3, 0.0, 0.3 * tilt], &e);
        let w = exact_axis_weighted(&m).expect("an axis").1;
        assert!(w >= last, "tilt {tilt}: weight {w} after {last}");
        last = w;
    }
    assert_eq!(last, 1.0);
}

#[test]
fn an_axis_where_the_two_smallest_singular_values_cross_has_no_weight() {
    // Isotropic second differences: no null direction, and where the two smallest singular
    // values cross the axis swaps between their vectors.
    let a = 0.05;
    let e: Vec<Vec3> = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]]
        .iter()
        .chain([[-a, 0.0, 0.0], [0.0, -a, 0.0], [0.0, 0.0, -a]].iter())
        .copied()
        .collect();
    let m = midpoints_from([0.0, 0.0, 0.3], &e);
    assert_eq!(exact_axis_weighted(&m).expect("an axis").1, 0.0);
}

#[test]
fn a_straight_untwisted_run_falls_back_to_the_step_direction() {
    // Second differences vanish, so the null direction is undefined; the mean step is used as the axis instead of an arbitrary SVD direction.
    let m: Vec<Vec3> = (0..6).map(|k| [0.0, 0.0, 0.281 * k as f64]).collect();
    let u = exact_axis(&m).expect("straight run");
    assert!((u[2] - 1.0).abs() < 1e-15, "{u:?}");
}

#[test]
fn the_exact_axis_beats_a_boxcar_chord_on_a_short_stack() {
    // The closed form does not need a full turn, unlike the boxcar chord.
    let (pos, segs) = crossover_fixture(8, 2.3, 0.0);
    let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
    let exact = exact_axis(&m).expect("8 midpoints");
    // A boxcar window equal to the midpoint count yields one output, so it cannot form a chord.
    let exact_tilt = exact[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    assert!(exact_tilt < 1e-5, "closed form is exact: {exact_tilt} deg");
    // A raw first/last midpoint chord, by contrast, reads the spiral as tilt.
    let chord = normalized(sub(m[m.len() - 1], m[0]), 1e-12).expect("chord");
    let chord_tilt = chord[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    assert!(chord_tilt > 1.0, "an unsmoothed chord should be visibly tilted, got {chord_tilt} deg");
}

#[test]
fn the_azimuth_is_a_pure_roll_unaffected_by_sliding_along_the_axis() {
    // The projection perpendicular to `u` makes curl and propeller independent observables: sliding stack B along the axis must not move the azimuth.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let u = [0.0, 0.0, 1.0];
    let (pa, pb) = (segs[0][5], segs[1][5]);
    let a0 = azimuth(&pos, pa, pb, u).expect("defined");
    let mut slid = pos.clone();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = slid.row(x);
            slid.set_row(x, [r[0], r[1], r[2] + 0.7]);
        }
    }
    let a1 = azimuth(&slid, pa, pb, u).expect("defined");
    assert!((a0 - a1).abs() < 1e-12, "axial slide changed the azimuth: {a0} -> {a1}");
    // But rolling stack B about the axis does move it, by the roll angle.
    let mut rolled = pos.clone();
    let th = 20.0_f64.to_radians();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = rolled.row(x);
            rolled.set_row(
                x,
                [r[0] * th.cos() - r[1] * th.sin(), r[0] * th.sin() + r[1] * th.cos(), r[2]],
            );
        }
    }
    let a2 = azimuth(&rolled, pa, pb, u).expect("defined");
    let shift = wrap180((a2 - a0).to_degrees());
    // The shift is less than the applied roll: rotating stack B by theta about the origin rotates its midpoint `mb` by theta, but the azimuth is the angle of `sh = mb - ma`, and `ma` is not at the origin (it sits on A's spiral at nonzero radius). Rotating one end of a chord about a point off that chord turns the chord by less than the rotation.
    assert!(
        (shift - 15.370_397_070_426_64).abs() < 1e-12,
        "azimuth shift {shift} vs Python's 15.370397070426643"
    );
    // A positive roll gives a positive shift, and it is a large fraction of the roll.
    assert!(shift > 0.7 * 20.0 && shift < 20.0, "shift {shift}");
}

#[test]
fn the_term_rests_at_the_built_azimuth_so_designed_curvature_is_free() {
    for azim in [0.0_f64, 40.0, 130.0, -95.0] {
        let (pos, segs) = crossover_fixture(11, 2.3, azim);
        let t = term_for(&pos, &segs);
        if t.is_empty() {
            continue;
        }
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(e, 0.0, "azim {azim}: built energy should be identically 0");
        assert!(t.energy(&pos) < 1e-20, "refitting energy too");
        // The energy's own derivative is zero at its minimum.
        assert!(g.iter().all(|&x| x == 0.0), "azim {azim}: the analytic gradient at rest");
        // The frozen-axis difference (`curl_frozen_axis`) is not identically zero: at the rest
        // azimuth the energy is a quadratic minimum, so the central-difference gradient cancels
        // only to O(h^2) truncation and O(eps*E/h) rounding, leaving a small nonzero floor.
        let mut frozen = t.clone();
        frozen.frozen_axis = true;
        let (_, g) = frozen.energy_gradient(&pos);
        let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        assert!(
            ginf > 1e-10 && ginf < 1e-6,
            "azim {azim}: built gradient floor {ginf:e} should sit in Python's \
                 1.9e-8 to 3.6e-8 band, not at zero"
        );
    }
}

#[test]
fn rolling_one_helix_about_the_others_axis_costs_energy() {
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    assert!(!t.is_empty(), "the fixture must yield a record");
    // Roll stack B 15 deg about stack A's axis (+z through the origin).
    let mut rolled = pos.clone();
    let th = 15.0_f64.to_radians();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = rolled.row(x);
            rolled.set_row(
                x,
                [r[0] * th.cos() - r[1] * th.sin(), r[0] * th.sin() + r[1] * th.cos(), r[2]],
            );
        }
    }
    let e = t.energy(&rolled);
    let dev = t.deviation_deg(&rolled);
    // The measured deviation exceeds the applied roll: rolling stack B about the origin also changes where its closest-facing midpoint sits relative to stack A's, so the observable moves by more than the applied roll.
    assert!(
        (e - 45.728_872_978_344_405).abs() < 1e-9,
        "roll energy {e} vs Python's 45.728872978344405"
    );
    assert!(
        (dev[0] - 20.710_179_318_544_192).abs() < 1e-9,
        "deviation {} vs Python's 20.710179318544192",
        dev[0]
    );
    // The energy is the harmonic form evaluated at the measured deviation, not the applied roll.
    let d = dev[0].to_radians();
    let harmonic = 0.5 * K_CURL * SCALE * d * d;
    assert!((e - harmonic).abs() < 1e-9, "E {e} should equal 0.5 k dev^2 = {harmonic}");
    let _ = th;
}

#[test]
fn the_deviation_wraps_instead_of_reading_a_full_turn() {
    // A roll of 350 deg is a roll of -10; `wrap180` normalizes this. Rust's `%` gets the negative side wrong, hence `rem_euclid`.
    assert!((wrap180(350.0) + 10.0).abs() < 1e-12);
    assert!((wrap180(-350.0) - 10.0).abs() < 1e-12);
    // Both boundaries map to -180: the range is half-open [-180, 180). `rem_euclid` reproduces this; Rust's `%` would split +180 and -180 into different results.
    assert!((wrap180(180.0) + 180.0).abs() < 1e-12, "{}", wrap180(180.0));
    assert!((wrap180(-180.0) + 180.0).abs() < 1e-12, "{}", wrap180(-180.0));
    assert!((wrap180(0.0)).abs() < 1e-12);
    // Idempotent on an already-wrapped value.
    for d in [-179.0_f64, -90.0, 0.0, 90.0, 179.0] {
        assert!((wrap180(d) - d).abs() < 1e-12, "{d}");
    }
}

/// The geometry the gradient tests share: stack B rolled 12 deg, stack A tilted so its
/// refitted axis moves under perturbation (otherwise frozen and refitting agree trivially).
fn rolled_and_tilted(pos: &Positions, segs: &[Vec<(usize, usize)>]) -> Positions {
    let mut p = pos.clone();
    let th = 12.0_f64.to_radians();
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = p.row(x);
            p.set_row(
                x,
                [r[0] * th.cos() - r[1] * th.sin(), r[0] * th.sin() + r[1] * th.cos(), r[2]],
            );
        }
    }
    for (n, &(i, j)) in segs[0].iter().enumerate() {
        for x in [i, j] {
            let r = p.row(x);
            p.set_row(x, [r[0] + 0.004 * n as f64, r[1], r[2]]);
        }
    }
    p
}

/// Worst absolute difference between `g` and central differences of the true energy over
/// every nucleotide the term reads, and the largest component of `g` there.
fn true_energy_residual(t: &CurlTerm, p: &Positions, g: &[f64], h: f64) -> (f64, f64) {
    let (mut worst, mut scale) = (0.0_f64, 0.0_f64);
    for i in t.touched() {
        for c in 0..3 {
            let mut q = p.clone();
            let orig = q.as_mut_slice()[i * 3 + c];
            q.as_mut_slice()[i * 3 + c] = orig + h;
            let ep = t.energy(&q);
            q.as_mut_slice()[i * 3 + c] = orig - h;
            let em = t.energy(&q);
            worst = worst.max(((ep - em) / (2.0 * h) - g[i * 3 + c]).abs());
            scale = scale.max(g[i * 3 + c].abs());
        }
    }
    (worst, scale)
}

#[test]
fn the_gradient_is_the_true_energys_derivative_axis_nucleotides_included() {
    // The adopted gradient: the axis refitted and differentiated through its fit, so every
    // nucleotide of stack A carries its share, against the true energy's central differences.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    assert!(!t.frozen_axis && !t.is_empty());
    let mut p = rolled_and_tilted(&pos, &segs);
    for (k, v) in p.as_mut_slice().iter_mut().enumerate() {
        *v += 0.01 * (((k * 7919) % 13) as f64 / 6.0 - 1.0);
    }
    let (e, g) = t.energy_gradient(&p);
    assert_eq!(e.to_bits(), t.energy(&p).to_bits(), "the energy is the true energy");
    let (worst, scale) = true_energy_residual(&t, &p, &g, 1e-6);
    assert!(scale > 1e-3, "the fixture must leave the term active, |g| {scale:e}");
    assert!(worst < 1e-6 * scale.max(1.0), "residual {worst:e} of {scale:e}");
    let flank = t.flank();
    assert!(t
        .touched()
        .iter()
        .filter(|i| !flank.contains(i))
        .any(|&i| (0..3).any(|c| g[i * 3 + c].abs() > 1e-3)));
}

#[test]
fn the_gradient_holds_inside_the_axis_tapers() {
    // Stack A's run bent hard enough that its axis's sign or gap enters a taper: the weight's
    // derivative is in the gradient, which still differentiates the true energy.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    let mut seen_band = 0;
    for amp in [0.02, 0.05, 0.08, 0.12, 0.16, 0.2, 0.25, 0.3] {
        for seed in 0..6_usize {
            let mut p = rolled_and_tilted(&pos, &segs);
            for (k, v) in p.as_mut_slice().iter_mut().enumerate() {
                *v += amp * ((((k + 31 * seed) * 7919) % 97) as f64 / 48.0 - 1.0);
            }
            let m = crate::solve::junction::bp_midpoints(&p, &segs[0]);
            let Some((_, w)) = exact_axis_weighted(&m) else { continue };
            if w > 0.0 && w < 1.0 {
                seen_band += 1;
            }
            let (_, g) = t.energy_gradient(&p);
            let (worst, scale) = true_energy_residual(&t, &p, &g, 1e-6);
            assert!(
                worst < 1e-5 * scale.max(1.0),
                "amp {amp}, seed {seed}, weight {w}: residual {worst:e} of {scale:e}"
            );
        }
    }
    assert!(seen_band > 0, "no geometry reached a taper; the test exercises nothing new");
}

/// The record's facing step at `p` and its weight there ([`facing_weight`]).
fn facing_of(t: &CurlTerm, p: &Positions) -> (Vec3, f64) {
    let r = &t.recs[0];
    let u = t.axes(p)[0].expect("an axis");
    let m = |q: (usize, usize)| scale(crate::linalg::add(p.row(q.0), p.row(q.1)), 0.5);
    let sh = sub(m(r.pair_b), m(r.pair_a));
    let rf = sub(p.row(r.pair_a.0), p.row(r.pair_a.1));
    (sub(sh, scale(u, dot(sh, u))), facing_weight(rf, sh, u).0)
}

/// [`rolled_and_tilted`] with stack B translated by `-lam` times the record's facing step
/// perpendicular to A's axis: stack A and its axis stay put, the facing step's perpendicular
/// part is `1 - lam` of what it was, and at `lam = 1` it vanishes.
fn facing_collapsed(
    t: &CurlTerm,
    pos: &Positions,
    segs: &[Vec<(usize, usize)>],
    lam: f64,
) -> Positions {
    let mut p = rolled_and_tilted(pos, segs);
    let (perp, _) = facing_of(t, &p);
    for &(i, j) in &segs[1] {
        for x in [i, j] {
            let r = p.row(x);
            p.set_row(x, sub(r, scale(perp, lam)));
        }
    }
    p
}

#[test]
fn a_record_whose_facing_step_collapses_onto_the_axis_rises_to_its_worst_case_without_a_jump() {
    // Where the facing step has no length perpendicular to A's axis the azimuth takes every
    // value within a vanishing displacement, and across it reverses: the record fades to its
    // worst case instead, so the collapse is a barrier, not a free reading.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    assert_eq!(t.len(), 1, "one record");
    let e_max = t.e_max(0);
    assert!((e_max - 0.5 * t.k * PI * PI).abs() < 1e-9 * e_max);
    let mut last = f64::NAN;
    let (mut seen_band, mut seen_zero) = (0, 0);
    let n = 4000;
    for k in 0..=n {
        let lam = 0.8 + 0.4 * k as f64 / n as f64; // through the collapse at lam = 1
        let p = facing_collapsed(&t, &pos, &segs, lam);
        let e = t.energy(&p);
        assert!(e.is_finite() && e <= e_max * (1.0 + 1e-12), "lam {lam}: {e} above {e_max}");
        let (_, wf) = facing_of(&t, &p);
        if wf == 0.0 {
            seen_zero += 1;
            assert_eq!(
                e.to_bits(),
                e_max.to_bits(),
                "lam {lam}: fully degenerate is the worst case"
            );
        } else if wf < 1.0 {
            seen_band += 1;
        }
        if k > 0 {
            // No jump: a 1e-4 step in lam moves the energy by a bounded fraction of the worst
            // case, where the bare azimuth reverses (a half-turn) at lam = 1.
            assert!((e - last).abs() < 0.01 * e_max, "lam {lam}: {last} -> {e}");
        }
        last = e;
    }
    assert!(seen_band > 10 && seen_zero > 0, "band {seen_band}, degenerate {seen_zero}");
}

#[test]
fn the_gradient_holds_inside_the_facing_taper() {
    // The facing weight's derivative is in the gradient, through the rung, the facing step and
    // the axis, against the true energy's central differences.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    let mut seen = 0;
    for lam in [0.92, 0.94, 0.95, 0.96, 0.97, 1.03, 1.05, 1.07] {
        let mut p = facing_collapsed(&t, &pos, &segs, lam);
        for (k, v) in p.as_mut_slice().iter_mut().enumerate() {
            *v += 0.002 * (((k * 7919) % 13) as f64 / 6.0 - 1.0);
        }
        let (e, g) = t.energy_gradient(&p);
        assert_eq!(e.to_bits(), t.energy(&p).to_bits(), "lam {lam}: the energy is the true energy");
        let (_, wf) = facing_of(&t, &p);
        if wf > 0.0 && wf < 1.0 {
            seen += 1;
        }
        let (worst, scale) = true_energy_residual(&t, &p, &g, 1e-6);
        assert!(
            worst < 1e-5 * scale.max(1.0),
            "lam {lam}, weight {wf}: residual {worst:e} of {scale:e}"
        );
    }
    assert!(seen >= 4, "too few geometries in the facing taper: {seen}");
}

#[test]
fn an_axis_without_weight_prices_the_record_at_its_worst_case() {
    // The axis tapers fade a record toward its worst case, like the facing one: the same form
    // for every degenerate reading.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    let p = rolled_and_tilted(&pos, &segs);
    let u = t.axes(&p)[0].expect("an axis");
    assert_eq!(t.priced(&p, 0, u, 0.0).to_bits(), t.e_max(0).to_bits());
    let e1 = t.priced(&p, 0, u, 1.0);
    let eh = t.priced(&p, 0, u, 0.25);
    assert!((eh - (0.25 * e1 + 0.75 * t.e_max(0))).abs() < 1e-9 * t.e_max(0));
}

#[test]
fn the_opt_in_frozen_axis_gradient_is_exact_for_the_frozen_energy_only() {
    // `curl_frozen_axis` (opt-in, off in every shipped set): the Python's approximation, kept
    // as it was.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let mut t = term_for(&pos, &segs);
    t.frozen_axis = true;
    assert!(!t.is_empty());
    let p = rolled_and_tilted(&pos, &segs);
    let (_e, g) = t.energy_gradient(&p);
    let axes = t.axes(&p);
    let frozen = |q: &Positions| -> f64 { t.e_batch(q, &axes).iter().sum() };

    let flank = t.flank();
    let h = 1e-7;
    let (mut worst_frozen, mut worst_refit) = (0.0_f64, 0.0_f64);
    for &i in &flank {
        for c in 0..3 {
            let mut q = p.clone();
            let orig = q.as_mut_slice()[i * 3 + c];
            q.as_mut_slice()[i * 3 + c] = orig + h;
            let (fp, rp) = (frozen(&q), t.energy(&q));
            q.as_mut_slice()[i * 3 + c] = orig - h;
            let (fm, rm) = (frozen(&q), t.energy(&q));
            let ana = g[i * 3 + c];
            worst_frozen = worst_frozen.max(((fp - fm) / (2.0 * h) - ana).abs());
            worst_refit = worst_refit.max(((rp - rm) / (2.0 * h) - ana).abs());
        }
    }
    // Exact against the frozen energy, to finite-difference precision.
    assert!(
        worst_frozen < 1e-4,
        "the gradient must be exact for the frozen energy, residual {worst_frozen:e}"
    );

    // Against the refitting energy the approximation must show up and must not be small: the gradient assigns zero to an axis-only nucleotide whose displacement moves the refitted axis and therefore the energy.
    let axis_only: Vec<usize> = t.touched().into_iter().filter(|i| !flank.contains(i)).collect();
    assert!(!axis_only.is_empty(), "helix A's interior nucleotides are axis-only");
    let mut worst_axis_only = 0.0_f64;
    for &i in &axis_only {
        for c in 0..3 {
            let mut q = p.clone();
            let orig = q.as_mut_slice()[i * 3 + c];
            q.as_mut_slice()[i * 3 + c] = orig + h;
            let rp = t.energy(&q);
            q.as_mut_slice()[i * 3 + c] = orig - h;
            let rm = t.energy(&q);
            let ana = g[i * 3 + c];
            assert_eq!(ana, 0.0, "the frozen gradient must be zero at nt {i}");
            worst_axis_only = worst_axis_only.max(((rp - rm) / (2.0 * h) - ana).abs());
        }
    }
    assert!(
        worst_axis_only > 1e-3,
        "the axis-only residual IS the approximation; if it is ~0 the fixture \
             does not exercise axis motion, got {worst_axis_only:e}"
    );
    let _ = worst_refit;
}

#[test]
fn a_stack_shorter_than_the_axis_floor_yields_no_record() {
    // MIN_AXIS_BP guards axis trustworthiness: below it the record is dropped rather than fitted from too little.
    let (pos, segs) = crossover_fixture(7, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    assert!(t.is_empty(), "7 bp is below MIN_AXIS_BP = 8");
    assert_eq!(t.energy_gradient(&pos).0, 0.0);
    assert_eq!(t.energy(&pos), 0.0);
}

#[test]
fn stacks_too_far_apart_to_face_each_other_yield_no_record() {
    let (pos, segs) = crossover_fixture(11, 6.0, 0.0);
    let t = term_for(&pos, &segs);
    assert!(t.is_empty(), "a {MAX_FACING_NM} nm facing cut should drop a 6 nm separation");
}

#[test]
fn the_curl_polish_switches_the_frozen_gradient_to_the_exact_one_and_nothing_else() {
    // Under `curl_frozen_axis` the polish's exact mode is the true energy's central difference.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let mut t = term_for(&pos, &segs);
    t.frozen_axis = true;
    let p = rolled_and_tilted(&pos, &segs);
    let (e_frozen, g_frozen) = t.energy_gradient(&p);
    assert!(
        crate::solve::Term::set_consistent_gradient(&mut t, true),
        "a term with records switches"
    );
    let (e, g) = t.energy_gradient(&p);
    assert_eq!(e.to_bits(), t.energy(&p).to_bits(), "the energy is the true energy");
    assert_eq!(e.to_bits(), e_frozen.to_bits(), "only the gradient changes");
    let (worst, scale) = true_energy_residual(&t, &p, &g, 1e-7);
    assert!(scale > 1e-3, "the fixture must leave the term active, |g| {scale:e}");
    assert!(
        worst < 1e-4 * scale.max(1.0),
        "exact for the true energy, residual {worst:e} of {scale:e}"
    );
    // Axis-only nucleotides, zero in the frozen gradient, carry a derivative now.
    let flank = t.flank();
    let axis_only = t.touched().into_iter().filter(|i| !flank.contains(i)).collect::<Vec<_>>();
    assert!(axis_only
        .iter()
        .any(|&i| (0..3).any(|c| g[i * 3 + c].abs() > 1e-3 && g_frozen[i * 3 + c] == 0.0)));
    // And back: the frozen gradient, bit for bit.
    assert!(crate::solve::Term::set_consistent_gradient(&mut t, false));
    let (_, g_back) = t.energy_gradient(&p);
    assert!(g_back.iter().zip(&g_frozen).all(|(a, b)| a.to_bits() == b.to_bits()));
    // A term with no records has nothing to switch, and the adopted gradient has no other mode.
    let mut none = term_for(&crossover_fixture(4, 2.3, 0.0).0, &crossover_fixture(4, 2.3, 0.0).1);
    assert!(none.is_empty() && !crate::solve::Term::set_consistent_gradient(&mut none, true));
    let mut adopted = term_for(&pos, &segs);
    assert!(!crate::solve::Term::set_consistent_gradient(&mut adopted, true));
    let (_, g_a) = adopted.energy_gradient(&p);
    let (_, g_a0) = term_for(&pos, &segs).energy_gradient(&p);
    assert!(g_a.iter().zip(&g_a0).all(|(a, b)| a.to_bits() == b.to_bits()));
}
