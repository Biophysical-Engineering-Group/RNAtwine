use super::*;
use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};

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
        // The force is not identically zero: at the rest azimuth the energy is a quadratic minimum, so the central-difference gradient cancels only to O(h^2) truncation and O(eps*E/h) rounding, leaving a small nonzero floor rather than an analytic zero.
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

#[test]
fn the_gradient_is_exact_for_the_frozen_axis_energy_and_only_that() {
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let t = term_for(&pos, &segs);
    assert!(!t.is_empty());
    // Perturb so the term is active and the axis is no longer the built one.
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
    // Tilt stack A slightly, so its refitted axis moves under perturbation; otherwise frozen and refitting agree trivially.
    for (n, &(i, j)) in segs[0].iter().enumerate() {
        for x in [i, j] {
            let r = p.row(x);
            p.set_row(x, [r[0] + 0.004 * n as f64, r[1], r[2]]);
        }
    }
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
fn the_consistent_gradient_is_the_true_energys_and_the_default_is_untouched() {
    // The frozen-axis test's geometry: stack B rolled, stack A tilted so its refitted axis moves.
    let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
    let mut t = term_for(&pos, &segs);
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
    let (e_frozen, g_frozen) = t.energy_gradient(&p);
    assert!(
        crate::solve::Term::set_consistent_gradient(&mut t, true),
        "a term with records switches"
    );
    let (e, g) = t.energy_gradient(&p);
    assert_eq!(e.to_bits(), t.energy(&p).to_bits(), "the energy is the true energy");
    assert_eq!(e.to_bits(), e_frozen.to_bits(), "only the gradient changes");
    let h = 1e-7;
    let mut worst = 0.0_f64;
    let mut scale = 0.0_f64;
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
    // A term with no records has nothing to switch.
    let mut none = term_for(&crossover_fixture(4, 2.3, 0.0).0, &crossover_fixture(4, 2.3, 0.0).1);
    assert!(none.is_empty() && !crate::solve::Term::set_consistent_gradient(&mut none, true));
}
