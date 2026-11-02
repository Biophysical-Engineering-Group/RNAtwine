//! Calibration and gradient of the curvature observable, at both scales.
//!
//! The synthetic duplexes here are built from `model::aform`'s measured step
//! matrices, so "ideal A-form" means what the rest of the crate means by it.
//! Every calibration runs over both `CurvScale` variants, since the two scales share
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
