//! Calibration and gradient of the curvature observable, at both scales.
//!
//! The synthetic duplexes here are built from `model::aform`'s measured step
//! matrices, so "ideal A-form" means what the rest of the crate means by it.
//! Every calibration runs over `CurvScale::NAMES`, since the two scales share
//! the comb estimator and differ only in the reduction.

use super::*;
use crate::geom::Positions;
use crate::model::aform;

/// Unit vector; the synthetic geometries here are never degenerate.
fn nrm(v: Vec3) -> Vec3 {
    crate::linalg::normalized(v, 1.0e-12).expect("non-degenerate synthetic geometry")
}

/// Sites of an ideal A-form duplex: pair `k` contributes rows `2k` and `2k+1`.
fn ideal_duplex(n_bp: usize) -> (Positions, Vec<(usize, usize)>) {
    let mut frame = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut origin = [0.0; 3];
    let mut rows = Vec::with_capacity(2 * n_bp);
    let mut pairs = Vec::with_capacity(n_bp);
    let (s_fwd, s_flip) = (aform::s_fwd(), aform::s_flip());
    for k in 0..n_bp {
        let b = aform::row_mul(aform::STEP_FLIP_TRANSLATION, &frame);
        rows.push(origin);
        rows.push([origin[0] + b[0], origin[1] + b[1], origin[2] + b[2]]);
        pairs.push((2 * k, 2 * k + 1));
        let _ = s_flip;
        let (f, o) = aform::apply_step(&frame, origin, &s_fwd, aform::STEP_FWD_TRANSLATION);
        frame = f;
        origin = o;
    }
    (Positions::from_rows(&rows), pairs)
}

/// Rotation matrix about `axis` by `t` radians, column convention.
fn rot(axis: Vec3, t: f64) -> [[f64; 3]; 3] {
    let a = nrm(axis);
    let (c, s) = (t.cos(), t.sin());
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = if i == j { c } else { 0.0 } + (1.0 - c) * a[i] * a[j];
        }
    }
    let k = [[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] += s * k[i][j];
        }
    }
    m
}

/// The duplex's own axis, from the observable's rung-difference construction.
fn duplex_axis(pos: &Positions, pairs: &[(usize, usize)]) -> Vec3 {
    let r: Vec<Vec3> = pairs.iter().map(|&(a, b)| sub(pos.row(b), pos.row(a))).collect();
    let mut acc = [0.0; 3];
    for k in 0..r.len() - 2 {
        let c = cross(sub(r[k + 1], r[k]), sub(r[k + 2], r[k + 1]));
        acc = add(acc, nrm(c));
    }
    let mid = |k: usize| {
        let (a, b) = pairs[k];
        scale(add(pos.row(a), pos.row(b)), 0.5)
    };
    let z = nrm(acc);
    if dot(sub(mid(pairs.len() - 1), mid(0)), z) < 0.0 {
        scale(z, -1.0)
    } else {
        z
    }
}

/// Bend a straight duplex into a circular arc at `d` degrees per pair station, with
/// the bend plane at azimuth `psi_deg`. Each pair moves RIGIDLY, so base-pair internal
/// geometry and every truss distance inside a pair are untouched: only the axis turns.
fn bend(pos: &Positions, pairs: &[(usize, usize)], d_deg: f64, psi_deg: f64) -> Positions {
    let z = duplex_axis(pos, pairs);
    let mid = |k: usize| {
        let (a, b) = pairs[k];
        scale(add(pos.row(a), pos.row(b)), 0.5)
    };
    let o = mid(0);
    let zk: Vec<f64> = (0..pairs.len()).map(|k| dot(sub(mid(k), o), z)).collect();
    let rise = (zk[pairs.len() - 1] - zk[0]) / (pairs.len() - 1) as f64;
    let kap = d_deg.to_radians() / rise;
    // Any transverse pair; the azimuth selects which one the arc bends toward.
    let t0 = nrm(cross(z, [1.0, 0.0, 0.0]));
    let t1 = cross(z, t0);
    let p = psi_deg.to_radians();
    let e = nrm(add(scale(t0, p.cos()), scale(t1, p.sin())));
    let n = nrm(cross(e, z));
    let mut rows: Vec<Vec3> = (0..pos.len()).map(|i| pos.row(i)).collect();
    for (k, &(ia, ib)) in pairs.iter().enumerate() {
        let al = kap * zk[k];
        let arc = add(o, scale(add(scale(z, al.sin()), scale(e, 1.0 - al.cos())), 1.0 / kap));
        let base = add(o, scale(z, zk[k]));
        let m = rot(n, al);
        for i in [ia, ib] {
            let v = sub(pos.row(i), base);
            let w = [
                m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
                m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
                m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
            ];
            rows[i] = add(arc, w);
        }
    }
    Positions::from_rows(&rows)
}

/// Rigidly rotate pairs `>= from` about the duplex axis: pure twist, curvature unchanged.
fn retwist(pos: &Positions, pairs: &[(usize, usize)], per_step_deg: f64) -> Positions {
    let z = duplex_axis(pos, pairs);
    let (a0, b0) = pairs[0];
    let o = scale(add(pos.row(a0), pos.row(b0)), 0.5);
    let mut rows: Vec<Vec3> = (0..pos.len()).map(|i| pos.row(i)).collect();
    for (k, &(ia, ib)) in pairs.iter().enumerate() {
        let m = rot(z, (per_step_deg * k as f64).to_radians());
        for i in [ia, ib] {
            let v = sub(pos.row(i), o);
            rows[i] = add(
                o,
                [
                    m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
                    m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
                    m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
                ],
            );
        }
    }
    Positions::from_rows(&rows)
}

/// Rigidly rotate the tail of a duplex about a transverse axis at one step: one kink.
fn kink(pos: &Positions, pairs: &[(usize, usize)], at: usize, deg: f64) -> Positions {
    let z = duplex_axis(pos, pairs);
    let n = nrm(cross(z, [1.0, 0.0, 0.0]));
    let (a, b) = pairs[at];
    let o = scale(add(pos.row(a), pos.row(b)), 0.5);
    let m = rot(n, deg.to_radians());
    let mut rows: Vec<Vec3> = (0..pos.len()).map(|i| pos.row(i)).collect();
    for &(ia, ib) in &pairs[at + 1..] {
        for i in [ia, ib] {
            let v = sub(pos.row(i), o);
            rows[i] = add(
                o,
                [
                    m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
                    m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
                    m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
                ],
            );
        }
    }
    Positions::from_rows(&rows)
}

/// Every window reading of a one-stack case, degrees per step.
fn readings_at(pos: &Positions, pairs: &[(usize, usize)], scale: CurvScale) -> Vec<f64> {
    let segs = vec![pairs.to_vec()];
    curv_windows(&segs, &[], MIN_CURV_BP, scale)
        .into_iter()
        .filter_map(|(w, _)| curvature(pos, &w).map(f64::to_degrees))
        .collect()
}

/// Per-step readings, for the tests that are about the per-step window's extent.
fn readings(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<f64> {
    readings_at(pos, pairs, CurvScale::PerStep)
}

/// Median of a reading list; the list is never empty in these tests.
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Independent isotropic per-site displacement of standard deviation `sd` nm.
///
/// A deterministic generator, so the roughness calibration is reproducible without a
/// dependency; the Gaussian comes from a 12-uniform sum, whose variance is exactly 1.
fn roughen(pos: &Positions, sd_nm: f64, seed: u64) -> Positions {
    let mut s: u64 = seed;
    let mut next = || {
        let mut acc = -6.0;
        for _ in 0..12 {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let u = ((s >> 11) as f64) / ((1u64 << 53) as f64);
            acc += u;
        }
        acc
    };
    let rows: Vec<Vec3> = (0..pos.len())
        .map(|i| {
            let r = pos.row(i);
            [r[0] + sd_nm * next(), r[1] + sd_nm * next(), r[2] + sd_nm * next()]
        })
        .collect();
    Positions::from_rows(&rows)
}

/// Calibration (a): ideal A-form reads zero curvature at every step.
#[test]
fn ideal_a_form_reads_zero_curvature() {
    for scale in [CurvScale::PerStep, CurvScale::Coherent] {
        for n in [11, 12, 20, 35] {
            let (pos, pairs) = ideal_duplex(n);
            let d = readings_at(&pos, &pairs, scale);
            assert_eq!(d.len(), n - scale.window_bp() + 1, "{scale:?} window count at {n} bp");
            let worst = d.iter().fold(0.0_f64, |m, &x| m.max(x));
            assert!(worst < 1.0e-4, "{scale:?} at {n} bp reads {worst} deg/step, want 0");
        }
    }
}

/// Calibration (b): a known uniform bend reads back at unit gain, whatever the bend
/// plane's azimuth. The phase sweep is the test that matters — a single-window axis
/// reads between 0 and 2x here, which is what the three-term comb removes.
#[test]
fn uniform_bend_reads_its_own_rate_at_every_phase() {
    for scale in [CurvScale::PerStep, CurvScale::Coherent] {
        uniform_bend_gain(scale);
    }
}

/// One scale's gain against a known uniform bend rate, swept over bend phase.
fn uniform_bend_gain(scale: CurvScale) {
    let (pos, pairs) = ideal_duplex(20);
    for &d in &[0.5_f64, 1.0, 2.0, 4.0, 8.0] {
        let mut all = Vec::new();
        for p in 0..24 {
            all.extend(readings_at(&bend(&pos, &pairs, d, p as f64 * 15.0), &pairs, scale));
        }
        all.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let med = all[all.len() / 2];
        let (lo, hi) = (all[0], all[all.len() - 1]);
        eprintln!("{scale:?} d={d}: gain median {:.4}, span {:.4}..{:.4}", med / d, lo / d, hi / d);
        // Median gain 0.999 at 0.5 deg/bp, falling to 0.939 at 8. Phase spread widens
        // with the rate: gain 0.993-1.007 at 0.5 deg/bp, 0.843-1.113 at 8, so the
        // bracket below is the WORST case and the flatness claim holds only near the
        // threshold, where the term does its work.
        assert!((med / d - 1.0).abs() < 0.10, "{scale:?} d={d}: median gain {}", med / d);
        assert!(lo / d > 0.80 && hi / d < 1.13, "{scale:?} d={d}: phase spread {lo}..{hi}");
    }
}

/// Calibration (c), first trap: pure twist change reads no curvature. Exact, not
/// approximate — rung DIFFERENCES stay transverse under any twist profile.
#[test]
fn pure_twist_reads_no_curvature() {
    let (pos, pairs) = ideal_duplex(20);
    for scale in [CurvScale::PerStep, CurvScale::Coherent] {
        for &t in &[-5.0_f64, -1.0, 1.0, 3.0, 10.0] {
            let d = readings_at(&retwist(&pos, &pairs, t), &pairs, scale);
            let worst = d.iter().fold(0.0_f64, |m, &x| m.max(x));
            assert!(worst < 1.0e-3, "{scale:?} twist {t} deg/step reads {worst} deg/step");
        }
    }
}

/// Calibration (c), second trap: one sharp kink stays inside its own window and does
/// not smear along the stack.
#[test]
fn a_single_kink_stays_within_its_window() {
    let (pos, pairs) = ideal_duplex(20);
    let at = 10;
    let d = readings(&kink(&pos, &pairs, at, 20.0), &pairs);
    // Window j spans pairs j..j+5, so only windows containing the kinked step read it.
    for (j, &x) in d.iter().enumerate() {
        let touches = j <= at && at < j + CURV_WINDOW_BP - 1;
        if !touches {
            assert!(x < 0.05, "window {j} reads {x} deg/step from a kink at step {at}");
        }
    }
    let inside = d.iter().enumerate().filter(|(j, _)| *j <= at && at < j + 5);
    assert!(inside.clone().count() > 0, "no window covers the kink");
    assert!(
        inside.map(|(_, &x)| x).fold(0.0_f64, f64::max) > 3.0,
        "a 20 deg kink must be priced by the windows that cover it"
    );
}

/// A kinked stack is penalised and an A-form stack is not.
#[test]
fn the_wall_penalises_a_kink_and_not_a_straight_stack() {
    let (pos, pairs) = ideal_duplex(20);
    let segs = vec![pairs.clone()];
    let t = CurvatureTerm::new(pos.len(), &segs, &[], MIN_CURV_BP, 1.0, &pos, CurvScale::PerStep);
    assert!(!t.is_empty());
    let (e0, _) = t.energy_gradient(&pos);
    assert!(e0 < 1.0e-6, "straight stack costs {e0}");
    assert_eq!(t.exceedances(&pos), (0, 0));

    let kinked = kink(&pos, &pairs, 10, 20.0);
    let (e1, _) = t.energy_gradient(&kinked);
    let (over_thr, over_ceil) = t.exceedances(&kinked);
    assert!(e1 > 100.0, "a 20 deg kink costs only {e1} pN*nm");
    assert!(over_thr >= 1 && over_ceil >= 1, "kink exceedances {over_thr}/{over_ceil}");

    // A bend at the threshold is carried by the harmonic alone, at a few tenths of kT.
    let gentle = bend(&pos, &pairs, CURV_THRESHOLD_DEG, 0.0);
    let (e2, _) = t.energy_gradient(&gentle);
    assert!(e2 < 0.5 * KT_PN_NM * t.len() as f64, "threshold bend costs {e2}");
    assert_eq!(t.exceedances(&gentle).1, 0, "a threshold bend must not reach the ceiling");
}

/// The analytic gradient matches central differences on a bent, twisted stack.
#[test]
fn gradient_matches_finite_differences() {
    let (pos, pairs) = ideal_duplex(12);
    let segs = vec![pairs.clone()];
    let t = CurvatureTerm::new(pos.len(), &segs, &[], MIN_CURV_BP, 1.0, &pos, CurvScale::PerStep);
    // Away from the exact zero, and above the threshold so the wall branch is exercised.
    let p = retwist(&bend(&pos, &pairs, 4.0, 37.0), &pairs, 2.0);
    let (_, g) = t.energy_gradient(&p);
    // Three step sizes. The energy here is ~1e3 pN*nm, so central differences are
    // ROUNDOFF-dominated, not truncation-dominated: the error grows as 1/h as the step
    // shrinks. The assertion is on the coarsest step and on that 1/h scaling, which a
    // wrong analytic gradient cannot produce - it would be step-independent.
    let mut worst = [0.0_f64; 3];
    for (s, &h) in [1.0e-5_f64, 1.0e-6, 1.0e-7].iter().enumerate() {
        for i in 0..p.len() {
            for c in 0..3 {
                let mut lo: Vec<Vec3> = (0..p.len()).map(|k| p.row(k)).collect();
                let mut hi = lo.clone();
                lo[i][c] -= h;
                hi[i][c] += h;
                let (e_lo, _) = t.energy_gradient(&Positions::from_rows(&lo));
                let (e_hi, _) = t.energy_gradient(&Positions::from_rows(&hi));
                let fd = (e_hi - e_lo) / (2.0 * h);
                worst[s] = worst[s].max((fd - g[i * 3 + c]).abs() / (1.0 + fd.abs()));
            }
        }
    }
    eprintln!(
        "FD gradient error: h=1e-5 {:.3e}, h=1e-6 {:.3e}, h=1e-7 {:.3e}",
        worst[0], worst[1], worst[2]
    );
    assert!(worst[0] < 1.0e-5, "worst relative gradient error at h=1e-5: {}", worst[0]);
    // Each 10x smaller step must cost roughly 10x more error. A step-independent floor
    // would mean the analytic gradient, not the differencing, is what is wrong.
    for s in 0..2 {
        assert!(
            worst[s + 1] > worst[s] * 3.0,
            "error is not roundoff-dominated ({:.3e} -> {:.3e} at 10x smaller step), so \
             the analytic gradient is wrong",
            worst[s],
            worst[s + 1]
        );
    }
}

/// The wall is C1 at the threshold: it joins with zero value AND zero slope, so only
/// the harmonic's own slope crosses. Tested on the wall alone, the harmonic subtracted.
#[test]
fn the_wall_is_c1_at_the_threshold() {
    let (k, thr, ceil, ec) = (
        K_CURV,
        CURV_THRESHOLD_DEG.to_radians(),
        CURV_CEILING_DEG.to_radians(),
        CURV_WALL_CEIL_PN_NM,
    );
    let wall = |phi: f64| {
        let (e, de) = wall_energy(phi, k, thr, ceil, ec);
        (e - 0.5 * k * phi * phi, de - k * phi)
    };
    for &eps in &[1.0e-6_f64, 1.0e-4, 1.0e-3] {
        let (w_lo, d_lo) = wall(thr - eps);
        let (w_hi, d_hi) = wall(thr + eps);
        assert_eq!((w_lo, d_lo), (0.0, 0.0), "wall is nonzero below the threshold");
        // Quartic overshoot: value ~ eps^4, slope ~ eps^3, both vanishing.
        let span = ceil - thr;
        assert!(w_hi <= ec * (eps / span).powi(4) * 1.001, "wall value {w_hi} at +{eps}");
        assert!(d_hi <= 4.0 * ec * (eps / span).powi(3) / span * 1.001, "wall slope {d_hi}");
    }
    // And C1 at the CEILING join too, where the quartic hands over to the linear tail.
    // The energy legitimately CHANGES across the join at the join's own slope (5.0e4
    // pN*nm/rad), so the test is on the second-order residual: a value jump would show as
    // a residual that does not fall with eps^2, and a slope jump as one that does not
    // fall with eps.
    for &eps in &[1.0e-6_f64, 1.0e-5, 1.0e-4] {
        let (e_lo, d_lo) = wall_energy(ceil - eps, k, thr, ceil, ec);
        let (e_hi, d_hi) = wall_energy(ceil + eps, k, thr, ceil, ec);
        // Trapezoid across the join is exact to O(eps^3) for a C1 function.
        let resid = (e_hi - e_lo - eps * (d_hi + d_lo)).abs();
        assert!(resid < 1.0e-9 + 1.0e7 * eps * eps, "value is not C1: residual {resid} at {eps}");
        // The second derivative jumps here (quartic to linear), so the slope difference
        // is first order in eps and must vanish with it.
        assert!(
            (d_hi - d_lo).abs() < 1.0e-9 + 1.0e7 * eps,
            "slope is not continuous: {} at {eps}",
            d_hi - d_lo
        );
    }
    // And the wall really is a wall: 100 kT at the ceiling on top of the harmonic.
    let (e_ceil, _) = wall_energy(ceil, k, thr, ceil, ec);
    assert!(e_ceil > 90.0 * KT_PN_NM, "wall reaches only {e_ceil} pN*nm at the ceiling");
}

/// The wall is SEARCHABLE: bounded slope and no astronomical value at any curvature.
///
/// The failure this guards against is not over-tightness, it is a trial point the line
/// search cannot descend from. An unbounded quartic reaches 2e9 pN*nm at 95 deg/step; the
/// linear tail keeps the same curvature under 1e5 and the gradient constant.
#[test]
fn the_wall_is_searchable_at_any_curvature() {
    let (k, thr, ceil, ec) = (
        K_CURV,
        CURV_THRESHOLD_DEG.to_radians(),
        CURV_CEILING_DEG.to_radians(),
        CURV_WALL_CEIL_PN_NM,
    );
    let cap = 4.0 * ec / (ceil - thr);
    for &deg in &[3.2_f64, 10.0, 30.0, 94.6, 179.0] {
        let (e, de) = wall_energy(deg.to_radians(), k, thr, ceil, ec);
        assert!(e < 1.0e6, "{deg} deg/step costs {e} pN*nm, which no line search descends");
        // Harmonic slope plus the capped wall slope; the wall part cannot exceed `cap`.
        assert!(
            de <= k * deg.to_radians() + cap * 1.000_001,
            "{deg} deg/step has slope {de}, above the {cap} cap"
        );
    }
}

/// The analytic gradient is right in the WALLED region too, not only the harmonic one.
#[test]
fn gradient_matches_finite_differences_past_the_ceiling() {
    let (pos, pairs) = ideal_duplex(12);
    let segs = vec![pairs.clone()];
    let t = CurvatureTerm::new(pos.len(), &segs, &[], MIN_CURV_BP, 1.0, &pos, CurvScale::PerStep);
    // A 30 deg kink puts several windows far into the linear tail.
    let p = kink(&pos, &pairs, 6, 30.0);
    assert!(t.exceedances(&p).1 > 0, "the test geometry must reach the walled region");
    let (_, g) = t.energy_gradient(&p);
    let h = 1.0e-6;
    let mut worst = 0.0_f64;
    for i in 0..p.len() {
        for c in 0..3 {
            let mut lo: Vec<Vec3> = (0..p.len()).map(|k| p.row(k)).collect();
            let mut hi = lo.clone();
            lo[i][c] -= h;
            hi[i][c] += h;
            let (e_lo, _) = t.energy_gradient(&Positions::from_rows(&lo));
            let (e_hi, _) = t.energy_gradient(&Positions::from_rows(&hi));
            let fd = (e_hi - e_lo) / (2.0 * h);
            worst = worst.max((fd - g[i * 3 + c]).abs() / (1.0 + fd.abs()));
        }
    }
    assert!(worst < 1.0e-4, "worst relative gradient error in the wall {worst}");
}

/// A stack shorter than one window carries no reading, so no term.
#[test]
fn a_stack_shorter_than_a_window_is_unrestrained() {
    let (pos, pairs) = ideal_duplex(5);
    let t =
        CurvatureTerm::new(pos.len(), &[pairs], &[], MIN_CURV_BP, 1.0, &pos, CurvScale::PerStep);
    assert!(t.is_empty());
}

/// The comb weight is exactly the second harmonic of the A-form twist.
///
/// A drifted weight leaves the bend-phase error uncancelled, which is invisible on a
/// straight duplex (every window axis is identical there whatever the weight) and only
/// shows up as phase-dependent gain. So it gets an arithmetic guard, not a geometry one.
#[test]
fn the_comb_weight_is_the_second_harmonic_of_the_a_form_twist() {
    let want = -2.0 * (2.0 * aform::TWIST_DEG.to_radians()).cos();
    assert!(
        (AXIS_COMB_W - want).abs() < 1.0e-9,
        "AXIS_COMB_W is {AXIS_COMB_W}, but -2 cos(2 * {} deg) is {want}",
        aform::TWIST_DEG
    );
}

/// The ceiling sits inside the exporter's representable set, not at it.
///
/// Arc injectivity over 4 to 11 bp is 7.8-8.3 deg/step; compression binds first.
#[test]
fn the_ceiling_is_inside_the_exporters_bound() {
    const { assert!(CURV_THRESHOLD_DEG < CURV_CEILING_DEG) };
    const { assert!(CURV_CEILING_DEG < 7.8, "the ceiling is not inside the bend bound") };
    // The derivation in the constant's doc comment, recomputed.
    let allowance =
        1.0 - crate::units::COVALENT_STEP_LOWER_NM / crate::units::COVALENT_STEP_MEDIAN_NM;
    let ceiling = (allowance / 1.102 * RISE_NM).to_degrees();
    assert!((ceiling - CURV_CEILING_DEG).abs() < 0.01, "derivation gives {ceiling}");
}

/// One coherent window's reading IS the net axis turn over its baseline.
///
/// The per-step readings inside a window are rotation vectors whose sum telescopes to
/// the endpoint difference, so the coherent reading times the baseline must equal the
/// angle between the window's first and last comb — and on a rough stack it must be far
/// below the SUM of that window's per-step magnitudes, which is the whole difference.
#[test]
fn the_coherent_reading_is_the_net_turn_not_the_sum_of_magnitudes() {
    let (pos, pairs) = ideal_duplex(20);
    let segs = vec![pairs.clone()];
    let base = CurvScale::Coherent.baseline_steps() as f64;
    for (label, p) in [
        ("uniform 2 deg/bp bend", bend(&pos, &pairs, 2.0, 37.0)),
        ("0.005 nm site scatter", roughen(&pos, 0.005, 0x2026_0908)),
    ] {
        for (w, _) in curv_windows(&segs, &[], MIN_CURV_BP, CurvScale::Coherent) {
            let coh = curvature(p_ref(&p), &w).unwrap().to_degrees();
            // The same window's per-step readings, summed as magnitudes.
            let mut sum = 0.0;
            for j in 0..w.n_bp - CURV_WINDOW_BP + 1 {
                let mut sub_w =
                    CurvWindow { pairs: [(0, 0); CURV_WINDOW_MAX_BP], n_bp: CURV_WINDOW_BP };
                sub_w.pairs[..CURV_WINDOW_BP].copy_from_slice(&w.bp()[j..j + CURV_WINDOW_BP]);
                sum += curvature(p_ref(&p), &sub_w).unwrap().to_degrees();
            }
            let n_sub = (w.n_bp - CURV_WINDOW_BP + 1) as f64;
            if label.starts_with("uniform") {
                // Coherent bending: the two agree, because every per-step rotation
                // vector points the same way.
                assert!(
                    (coh - sum / n_sub).abs() < 0.15 * coh,
                    "{label}: coherent {coh:.3} vs mean per-step {:.3}",
                    sum / n_sub
                );
            } else {
                // Incoherent scatter: the magnitudes do not cancel, the net turn does.
                assert!(
                    coh * base < 0.4 * sum,
                    "{label}: net turn {:.3} deg is not far below the magnitude sum {sum:.3}",
                    coh * base
                );
            }
        }
    }
}

/// Borrow helper: `curvature` takes a reference and the loops above own their geometry.
fn p_ref(p: &Positions) -> &Positions {
    p
}

/// Calibration (d): independent per-site scatter reads near zero at the coherent scale.
///
/// This is the reason the coherent reduction exists. The per-step reading of the SAME
/// geometry is printed beside it, and the assertion is on both: coherent below the
/// threshold at 0.005 nm, and at least 5x below per-step at every level tested.
#[test]
fn site_roughness_reads_near_zero_at_the_coherent_scale() {
    let (pos, pairs) = ideal_duplex(35);
    // The second decade is printed, not asserted: it is what fixes the roughness table
    // in docs/term_reference.md, whose scatter column was a decade low against the
    // readings beside it.
    for &sd in &[0.005_f64, 0.010, 0.020, 0.050, 0.100, 0.200] {
        let rough = roughen(&pos, sd, 0x2026_0908);
        let per = median(readings_at(&rough, &pairs, CurvScale::PerStep));
        let coh = median(readings_at(&rough, &pairs, CurvScale::Coherent));
        eprintln!("site scatter {sd} nm: per_step {per:.3} deg/step, coherent {coh:.3}");
        if sd > 0.020 {
            continue;
        }
        assert!(coh * 5.0 < per, "scatter {sd} nm: coherent {coh} is not 5x below per_step {per}");
        if sd <= 0.005 {
            assert!(
                coh < CURV_THRESHOLD_DEG,
                "scatter {sd} nm reads {coh} deg/step, above the {CURV_THRESHOLD_DEG} threshold"
            );
        }
    }
}

/// The model's own straight built geometry reads near zero at the coherent scale.
///
/// `ideal_duplex` is the crate's A-form, so this is the calibration floor of the
/// observable rather than a property of any design.
#[test]
fn the_straight_built_geometry_calibration_floor() {
    let (pos, pairs) = ideal_duplex(35);
    for scale in [CurvScale::PerStep, CurvScale::Coherent] {
        let d = readings_at(&pos, &pairs, scale);
        let worst = d.iter().fold(0.0_f64, |m, &x| m.max(x));
        eprintln!("{scale:?} straight-stack floor: median {:.3e}, max {worst:.3e}", median(d));
        assert!(worst < 1.0e-3, "{scale:?} floor {worst} deg/step");
    }
}

/// The coherent wall prices a coherent bend above the ceiling and not a rough stack.
#[test]
fn the_coherent_wall_prices_a_bend_and_not_roughness() {
    let (pos, pairs) = ideal_duplex(35);
    let segs = vec![pairs.clone()];
    let t = CurvatureTerm::new(pos.len(), &segs, &[], MIN_CURV_BP, 1.0, &pos, CurvScale::Coherent);
    assert!(!t.is_empty());
    let (e0, _) = t.energy_gradient(&pos);
    assert!(e0 < 1.0e-6, "straight stack costs {e0}");

    // A coherent bend past the ceiling must reach the wall.
    let bent = bend(&pos, &pairs, 2.0 * CURV_CEILING_DEG, 0.0);
    let (e1, _) = t.energy_gradient(&bent);
    assert!(t.exceedances(&bent).1 > 0, "a 2x-ceiling bend does not reach the ceiling");
    assert!(e1 > 100.0 * KT_PN_NM, "a 2x-ceiling bend costs only {e1} pN*nm");

    // 0.005 nm of site scatter must not.
    let rough = roughen(&pos, 0.005, 0x2026_0908);
    let (e2, _) = t.energy_gradient(&rough);
    let (thr_r, ceil_r) = t.exceedances(&rough);
    eprintln!("0.005 nm scatter: E {e2:.3} pN*nm, {thr_r} over threshold, {ceil_r} over ceiling");
    assert_eq!(ceil_r, 0, "site scatter reaches the ceiling at the coherent scale");
    assert!(e1 > 50.0 * e2, "the bend costs {e1} and the scatter {e2}: not separated");
}

/// The coherent gradient matches central differences, harmonic and walled regions both.
#[test]
fn the_coherent_gradient_matches_finite_differences() {
    let (pos, pairs) = ideal_duplex(14);
    let segs = vec![pairs.clone()];
    let t = CurvatureTerm::new(pos.len(), &segs, &[], MIN_CURV_BP, 1.0, &pos, CurvScale::Coherent);
    for (label, p) in [
        ("harmonic", retwist(&bend(&pos, &pairs, 2.0, 37.0), &pairs, 2.0)),
        ("walled", bend(&pos, &pairs, 6.0, 11.0)),
    ] {
        if label == "walled" {
            assert!(t.exceedances(&p).1 > 0, "the walled case must reach the ceiling");
        }
        let (_, g) = t.energy_gradient(&p);
        let h = 1.0e-6;
        let mut worst = 0.0_f64;
        for i in 0..p.len() {
            for c in 0..3 {
                let mut lo: Vec<Vec3> = (0..p.len()).map(|k| p.row(k)).collect();
                let mut hi = lo.clone();
                lo[i][c] -= h;
                hi[i][c] += h;
                let (e_lo, _) = t.energy_gradient(&Positions::from_rows(&lo));
                let (e_hi, _) = t.energy_gradient(&Positions::from_rows(&hi));
                let fd = (e_hi - e_lo) / (2.0 * h);
                worst = worst.max((fd - g[i * 3 + c]).abs() / (1.0 + fd.abs()));
            }
        }
        eprintln!("coherent FD gradient error ({label}): {worst:.3e}");
        assert!(worst < 1.0e-4, "worst relative gradient error ({label}) {worst}");
    }
}

/// A stack shorter than one coherent window carries no coherent reading.
#[test]
fn a_stack_shorter_than_a_coherent_window_is_unrestrained() {
    let (pos, pairs) = ideal_duplex(CURV_COHERENT_WINDOW_BP - 1);
    let t =
        CurvatureTerm::new(pos.len(), &[pairs], &[], MIN_CURV_BP, 1.0, &pos, CurvScale::Coherent);
    assert!(
        t.is_empty(),
        "a {} bp stack has {} coherent window(s)",
        CURV_COHERENT_WINDOW_BP - 1,
        t.len()
    );
}

/// The coherent window is one helical turn of A-form twist, and its baseline follows.
#[test]
fn the_coherent_window_is_one_helical_turn() {
    let turn = 360.0 / aform::TWIST_DEG;
    assert!(
        (CURV_COHERENT_WINDOW_BP as f64 - turn).abs() < 0.5,
        "{CURV_COHERENT_WINDOW_BP} bp is not one turn of {} deg/bp ({turn})",
        aform::TWIST_DEG
    );
    assert_eq!(CurvScale::Coherent.baseline_steps(), CURV_COHERENT_WINDOW_BP - 5);
    assert_eq!(CurvScale::PerStep.baseline_steps(), 1, "the per-step reduction must stay per-step");
}

/// The conditioning an A-form step of twist `tau_deg` would read, in units of
/// [`AXIS_CROSS_AFORM_NM2`].
///
/// The rung's axial component is common to both rungs of a step and cancels in the
/// difference, so the difference has length `4 r_bb sin(delta/2) sin(tau/2)` and two
/// consecutive differences are separated by `tau`.
fn cond_of_twist(tau_deg: f64) -> f64 {
    use crate::model::helixfit::{AFORM_DELTA_DEG, AFORM_R_BB_NM};
    let t = tau_deg.to_radians();
    let g = 4.0 * AFORM_R_BB_NM * (AFORM_DELTA_DEG.to_radians() / 2.0).sin() * (t / 2.0).sin();
    g * g * t.sin() / AXIS_CROSS_AFORM_NM2
}

#[test]
fn the_a_form_cross_product_is_the_conditioning_unit() {
    use crate::model::helixfit::{ideal_duplex as id, HelixParams};
    let (ia, ib) = id(4, HelixParams::default()).expect("4 bp");
    let rung = |k: usize| crate::geom::sub(ib[k], ia[k]);
    let g0 = crate::geom::sub(rung(1), rung(0));
    let g1 = crate::geom::sub(rung(2), rung(1));
    let measured = crate::geom::norm(crate::linalg::cross(g0, g1));
    let err = (measured - AXIS_CROSS_AFORM_NM2).abs();
    println!(
        "A-form |g| {:.6} nm, |g x g'| {measured:.6} nm^2 vs the constant \
         {AXIS_CROSS_AFORM_NM2:.6}, error {err:.2e}",
        crate::geom::norm(g0)
    );
    assert!(err < 1.0e-5, "the conditioning unit has drifted off the duplex: {err:.3e} nm^2");
    // Self-consistency of the closed form the taper band is derived through.
    let closed = cond_of_twist(crate::model::helixfit::AFORM_TWIST_DEG);
    assert!((closed - 1.0).abs() < 1.0e-4, "A-form must read 1.0 by construction, reads {closed}");
}

#[test]
fn an_untwisted_window_is_priced_at_its_worst_case_without_a_jump() {
    // At zero twist the comb cross products vanish and reverse, and the reading jumps to
    // 180 deg/step: every window fades to its worst case instead, a barrier and not a free
    // reading - the curvature wall's and the axis bend's alike.
    let (pos, pairs) = ideal_duplex(14);
    let tw = crate::model::helixfit::AFORM_TWIST_DEG;
    let curv = CurvatureTerm::new(
        pos.len(),
        std::slice::from_ref(&pairs),
        &[],
        MIN_CURV_BP,
        1.0,
        &pos,
        CurvScale::PerStep,
    );
    let ab = crate::solve::axisbend::AxisBendTerm::new(
        pos.len(),
        std::slice::from_ref(&pairs),
        &[],
        1.0,
        &pos,
    );
    assert!(!curv.windows.is_empty() && !ab.windows.is_empty());
    let curv_max: f64 = (0..curv.windows.len()).map(|i| curv.e_max(i)).sum();
    let ab_max: f64 = (0..ab.windows.len()).map(|i| ab.e_max(i)).sum();
    let eg_ab = |p: &Positions| ab.energy_gradient(p);
    // Exactly untwisted: every window has no axis.
    let flat = retwist(&pos, &pairs, -tw);
    assert!((curv.energy_gradient(&flat).0 - curv_max).abs() <= 1e-9 * curv_max);
    assert!((eg_ab(&flat).0 - ab_max).abs() <= 1e-9 * ab_max);
    // No jump: refining the scan halves the largest step in energy (a jump would keep it).
    let scan = |n: u32| {
        let (mut last, mut worst, mut seen_band) = ((f64::NAN, f64::NAN), (0.0_f64, 0.0_f64), 0);
        for k in 0..=n {
            let x = -tw - 20.0 + 40.0 * f64::from(k) / f64::from(n);
            let p = retwist(&pos, &pairs, x);
            let (ec, gc) = curv.energy_gradient(&p);
            let (ea, ga) = eg_ab(&p);
            assert!(ec.is_finite() && gc.iter().all(|v| v.is_finite()), "twist {x}");
            assert!(ea.is_finite() && ga.iter().all(|v| v.is_finite()), "twist {x}");
            assert!(ec <= curv_max * (1.0 + 1e-12) && ea <= ab_max * (1.0 + 1e-12), "twist {x}");
            let w = window_axes(&p, &curv.windows[0]).map_or(0.0, |a| a.weight());
            if w > 0.0 && w < 1.0 {
                seen_band += 1;
            }
            if k > 0 {
                worst = (worst.0.max((ec - last.0).abs()), worst.1.max((ea - last.1).abs()));
            }
            last = (ec, ea);
        }
        (worst, seen_band)
    };
    let ((c1, a1), seen_band) = scan(800);
    let ((c2, a2), _) = scan(1600);
    assert!(
        c2 < 0.6 * c1 && a2 < 0.6 * a1,
        "a jump: curvature {c1} -> {c2}, axis bend {a1} -> {a2}"
    );
    assert!(seen_band > 10, "the scan crosses the taper: {seen_band}");
    // Inside the band the gradient is the faded energy's derivative.
    for x in [-tw - 3.0, -tw - 2.5, -tw + 2.5, -tw + 3.0] {
        let p = roughen(&retwist(&pos, &pairs, x), 0.002, 3);
        let w = window_axes(&p, &curv.windows[0]).map_or(0.0, |a| a.weight());
        assert!(w > 0.0 && w < 1.0, "twist {x}: weight {w}");
        for (name, rel) in [
            (
                "curvature",
                crate::solve::termcheck::central_difference_max_abs(
                    &p,
                    |q| curv.energy_gradient(q),
                    1e-6,
                    None,
                )
                .1,
            ),
            (
                "axis bend",
                crate::solve::termcheck::central_difference_max_abs(&p, eg_ab, 1e-6, None).1,
            ),
        ] {
            // The faded energy is ~1e6 pN nm here (the worst case of every window), so the
            // difference's rounding alone is ~1e-4 pN at h = 1e-6.
            assert!(rel < 1e-5, "{name} at twist {x}: {rel:e}");
        }
    }
}

#[test]
fn the_taper_band_is_the_thermal_twist_fluctuation() {
    // sqrt(kT h / C) from the twist term's own modulus: the angle a duplex step's
    // twist wanders by at 300 K.
    let sigma_deg = (KT_PN_NM * RISE_NM / crate::solve::twist::C_TORSION).sqrt().to_degrees();
    let (lo, hi) = (cond_of_twist(sigma_deg), cond_of_twist(5.0 * sigma_deg));
    println!(
        "sigma {sigma_deg:.4} deg/step (A-form is {:.2} of them); band {lo:.3e} to {hi:.3e} \
         against the shipped {AXIS_COND_LO:.3e} to {AXIS_COND_HI:.3e}",
        crate::model::helixfit::AFORM_TWIST_DEG / sigma_deg
    );
    assert!(
        (sigma_deg - TWIST_THERMAL_SIGMA_DEG).abs() < 1.0e-3,
        "the thermal twist fluctuation has drifted: {sigma_deg} vs {TWIST_THERMAL_SIGMA_DEG}"
    );
    assert!((lo - AXIS_COND_LO).abs() / lo < 1.0e-3, "AXIS_COND_LO is not one sigma: {lo:.6e}");
    assert!((hi - AXIS_COND_HI).abs() / hi < 1.0e-3, "AXIS_COND_HI is not five sigma: {hi:.6e}");
    // The band must not reach a duplex the design tool drew, or the term would be
    // tapered on geometry it was calibrated against.
    const { assert!(AXIS_COND_HI < 0.5, "the band reaches A-form conditioning, which is 1.0") };
}

#[test]
fn a_run_is_cut_where_its_built_register_does_not_continue() {
    // Two ideal duplexes end to end, the second rotated about the join so the pairing
    // register does not continue through it - what a coaxial-seam merge produces at a
    // junction, and what reads 87-95 deg/step on the panel's largest designs.
    let (pos, pairs) = ideal_duplex(24);
    let mut rows: Vec<Vec3> = (0..pos.len()).map(|i| pos.row(i)).collect();
    let hinge = rows[2 * 12];
    let r = rot(nrm([0.3, 1.0, 0.2]), 60.0_f64.to_radians());
    for row in rows.iter_mut().skip(2 * 12) {
        let d = crate::geom::sub(*row, hinge);
        *row = [
            hinge[0] + r[0][0] * d[0] + r[0][1] * d[1] + r[0][2] * d[2],
            hinge[1] + r[1][0] * d[0] + r[1][1] * d[1] + r[1][2] * d[2],
            hinge[2] + r[2][0] * d[0] + r[2][1] * d[1] + r[2][2] * d[2],
        ];
    }
    let broken = Positions::from_rows(&rows);
    let ceil = crate::solve::axisbend::AXIS_BEND_BUILT_MAX_DEG;

    let before =
        curv_windows(std::slice::from_ref(&pairs), &[], CURV_WINDOW_BP, CurvScale::PerStep);
    let n_over = before
        .iter()
        .filter(|(w, _)| curvature(&broken, w).is_none_or(|p| p.to_degrees() > ceil))
        .count();
    let (split, n_cut) = split_at_register_breaks(std::slice::from_ref(&pairs), &[], &broken, ceil);
    let after = curv_windows(&split, &[], CURV_WINDOW_BP, CurvScale::PerStep);
    let worst_after = after
        .iter()
        .map(|(w, _)| curvature(&broken, w).map_or(f64::INFINITY, |p| p.to_degrees()))
        .fold(0.0_f64, f64::max);
    println!(
        "one 24-bp run broken at pair 12: {} window(s) offered, {n_over} over {ceil:.2} \
         deg/step; after {n_cut} cut(s) {} piece(s) of {:?} bp offer {} window(s), worst \
         {worst_after:.3} deg/step",
        before.len(),
        split.len(),
        split.iter().map(Vec::len).collect::<Vec<_>>(),
        after.len()
    );
    assert!(n_over > 0, "the synthetic break must read over the ceiling, or it is not a break");
    assert!(n_cut > 0, "a run whose register breaks must be cut");
    assert!(split.len() > 1, "the cut must produce more than one piece");
    assert!(
        worst_after <= ceil,
        "no window may still span the break: worst {worst_after:.3} deg/step"
    );
    // An unbroken run is left exactly as it was.
    let (same, n0) = split_at_register_breaks(std::slice::from_ref(&pairs), &[], &pos, ceil);
    assert_eq!((same, n0), (vec![pairs], 0), "an ideal duplex must not be cut");
}
