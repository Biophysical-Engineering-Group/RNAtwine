use super::*;
use crate::geom::norm;

/// A straight P-stick duplex along +z with a cross-section, in Angstrom.
pub(super) fn stick(n_bp: usize) -> Positions {
    let mut rows: Vec<Vec3> = Vec::new();
    for k in 0..n_bp {
        let om = 32.73_f64.to_radians() * k as f64;
        let z = RISE_ANG * k as f64;
        rows.push([7.553 * om.cos(), 7.553 * om.sin(), z]);
        rows.push([
            7.553 * (om + 81.39_f64.to_radians()).cos(),
            7.553 * (om + 81.39_f64.to_radians()).sin(),
            z - 2.732,
        ]);
    }
    Positions::from_rows(&rows)
}

#[test]
fn the_weights_sum_to_one_and_min_frac_one_is_isotropic() {
    let w = bend_weights(22, 1.0, 0.0).expect("valid");
    assert_eq!(w.len(), 22);
    assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-15);
    for x in &w {
        assert!((x - 1.0 / 22.0).abs() < 1e-15, "min_frac = 1 must be uniform, got {x}");
    }
    // Out of range is refused rather than clamped.
    assert!(bend_weights(22, -0.1, 0.0).is_err());
    assert!(bend_weights(22, 1.1, 0.0).is_err());
}

#[test]
fn a_small_min_frac_concentrates_bending_on_one_helical_face() {
    let w = bend_weights(23, 0.20, 0.0).expect("valid");
    assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-15);
    let (lo, hi) = w.iter().fold((f64::MAX, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
    // Realised anisotropy is short of `1 / min_frac`: the grid never hits the exact minimum.
    let ratio = hi / lo;
    assert!(
        (ratio - 4.918_985_947_228_996).abs() < 1e-12,
        "ratio {ratio} vs Python's 4.918985947228996"
    );
    // Independent of n, since the period divides the grid the same way.
    for n in [11usize, 22, 23, 44] {
        let wn = bend_weights(n, MIN_FRAC_SEARCH.0, 0.0).expect("valid");
        let (l, h) = wn.iter().fold((f64::MAX, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
        assert!((h / l - ratio).abs() < 1e-12, "n = {n}: {}", h / l);
    }
    // And the pattern repeats with the helical period: weight k and k + 11 agree.
    for k in 0..12 {
        assert!(
            (w[k] - w[k + 11]).abs() < 1e-15,
            "period should be {BP_PER_TURN} bp, step {k} differs"
        );
    }
    // The other end of the search range gives 1.25:1.
    let w2 = bend_weights(23, MIN_FRAC_SEARCH.1, 0.0).expect("valid");
    let (lo2, hi2) = w2.iter().fold((f64::MAX, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
    // Nominally 1.25:1; realised value is short of the ideal for the same
    // sampling reason.
    assert!(
        (hi2 / lo2 - 1.244_936_621_701_812_3).abs() < 1e-12,
        "{} vs Python's 1.2449366217018123",
        hi2 / lo2
    );
    assert!(hi2 / lo2 < ratio, "0.80 must be more isotropic than 0.20");
}

#[test]
fn the_centreline_is_isometric_arc_length_is_exactly_the_rise() {
    // The defining property: bending redirects the axis and never stretches it.
    for bend in [0.0_f64, 15.0, 45.0, 90.0] {
        let (theta, c) = centreline(22, bend, 0.35, 0.0, RISE_ANG).expect("valid");
        assert_eq!(theta.len(), 22);
        assert_eq!(c.len(), 22);
        for k in 1..c.len() {
            let d = ((c[k][0] - c[k - 1][0]).powi(2) + (c[k][1] - c[k - 1][1]).powi(2)).sqrt();
            assert!(
                (d - RISE_ANG).abs() < 1e-12,
                "bend {bend}, step {k}: arc length {d} must be exactly {RISE_ANG}"
            );
        }
        // Zero bend leaves the centreline straight along +z.
        if bend == 0.0 {
            for p in &c {
                assert!(p[0].abs() < 1e-15, "straight, got x = {}", p[0]);
            }
        }
    }
}

#[test]
fn the_total_turn_is_the_requested_bend_less_the_dropped_last_step() {
    // The last weight is dropped when integrating theta, so the accumulated turn
    // is the requested bend times (1 - w_last), not the bend itself.
    let (theta, _) = centreline(22, 40.0, 0.35, 0.0, RISE_ANG).expect("valid");
    let w = bend_weights(22, 0.35, 0.0).expect("valid");
    let want = 40.0_f64.to_radians() * (1.0 - w[21]);
    assert!((theta[21] - want).abs() < 1e-12, "final theta {} vs {want}", theta[21]);
    assert_eq!(theta[0], 0.0, "the first base pair sets the frame");
}

#[test]
fn zero_bend_is_exactly_the_identity() {
    // Zero bend must be exactly the identity; the map is discontinuous otherwise.
    let p = stick(44);
    let out = apply_bend(&p, 0.0, 0.35, 0.0, 0.0, None, RISE_ANG).expect("valid");
    for (a, b) in p.rows().zip(out.rows()) {
        for k in 0..3 {
            assert_eq!(a[k], b[k], "zero bend must not move anything");
        }
    }
    // And the LIMIT is continuous: an infinitesimal bend moves points
    // infinitesimally. This is what a line search needs.
    let tiny = apply_bend(&p, 1e-6, 0.35, 0.0, 0.0, None, RISE_ANG).expect("valid");
    let worst = p.rows().zip(tiny.rows()).fold(0.0_f64, |m, (a, b)| m.max(norm(sub(a, b))));
    assert!(
        worst < 1e-3,
        "a 1e-6 deg bend displaced a point by {worst} A — the map is discontinuous \
             at the origin, which is the bug the zmin correction fixed"
    );
}

#[test]
fn bending_nearly_preserves_cross_section_width_but_not_exactly() {
    // Centreline is exactly isometric; the point map only approximates across a base pair (shearing).
    let p = stick(30);
    let out = apply_bend(&p, 60.0, 0.30, 0.0, 0.0, None, RISE_ANG).expect("valid");
    let mut moved = 0.0_f64;
    let mut worst = 0.0_f64;
    for k in 0..30 {
        let (i, j) = (2 * k, 2 * k + 1);
        worst =
            worst.max((norm(sub(p.row(i), p.row(j))) - norm(sub(out.row(i), out.row(j)))).abs());
        moved = moved.max(norm(sub(p.row(i), out.row(i))));
    }
    assert!(
        (worst - 0.084_043_388_793_226).abs() < 1e-12,
        "width drift {worst} vs Python's 0.08404338879322637"
    );
    // Small relative to the width, which is what makes the map usable.
    assert!(worst / 10.22 < 0.01, "0.8% of the width, got {}", worst / 10.22);
    // And it DID bend — otherwise the check above is vacuous.
    assert!(moved > 1.0, "a 60 deg bend should move points, max {moved} A");
}

#[test]
fn the_bent_axis_turns_by_the_requested_angle() {
    // End-to-end check on the centreline-only form: the tangent at the far end
    // should have turned by the requested bend, less the dropped last step.
    let bend = 50.0;
    let axis = bend_axis_only(23, bend, 0.35, 0.0, 0.281).expect("valid");
    assert_eq!(axis.len(), 23);
    // Every point lies in the x-z plane.
    for p in &axis {
        assert_eq!(p[1], 0.0);
    }
    let t0 = crate::linalg::normalized(sub(axis[1], axis[0]), 0.0).unwrap();
    let t1 = crate::linalg::normalized(sub(axis[22], axis[21]), 0.0).unwrap();
    let turned = crate::geom::dot(t0, t1).clamp(-1.0, 1.0).acos().to_degrees();
    let (theta, _) = centreline(23, bend, 0.35, 0.0, 0.281).expect("valid");
    // First available tangent is `theta[1]`, not `theta[0]`; measured turn is `theta[22] - theta[1]`.
    let want = (theta[22] - theta[1]).to_degrees();
    assert!(
        (turned - want).abs() < 1e-9,
        "axis turned {turned} deg, expected theta[22] - theta[1] = {want}"
    );
    assert!((turned - 47.697_368_421_053).abs() < 1e-9, "{turned} vs Python's 47.69736842105267");
    // Less than the requested bend, by the two steps that carry no chord.
    assert!(turned < bend, "{turned} < {bend}");
    // Spacing is the nm rise, since this form works in nm.
    for k in 1..axis.len() {
        assert!((norm(sub(axis[k], axis[k - 1])) - 0.281).abs() < 1e-12);
    }
}

#[test]
fn the_phase_chooses_which_face_bends() {
    // `phase0_deg` rotates the cloud before bending, selecting the bend direction.
    let p = stick(30);
    let a = apply_bend(&p, 45.0, 0.30, 0.0, 0.0, None, RISE_ANG).expect("valid");
    let b = apply_bend(&p, 45.0, 0.30, 90.0, 0.0, None, RISE_ANG).expect("valid");
    let worst = a.rows().zip(b.rows()).fold(0.0_f64, |m, (x, y)| m.max(norm(sub(x, y))));
    assert!(worst > 1.0, "phase must change the result, got {worst} A");
    // Both keep cross-section width to well under a percent.
    for out in [&a, &b] {
        let worst = (0..30).fold(0.0_f64, |m, k| {
            let d0 = norm(sub(p.row(2 * k), p.row(2 * k + 1)));
            let d1 = norm(sub(out.row(2 * k), out.row(2 * k + 1)));
            m.max((d0 - d1).abs())
        });
        assert!(worst < 0.1, "width drift {worst} A");
    }
    let worst_b = (0..30).fold(0.0_f64, |m, k| {
        let d0 = norm(sub(p.row(2 * k), p.row(2 * k + 1)));
        let d1 = norm(sub(b.row(2 * k), b.row(2 * k + 1)));
        m.max((d0 - d1).abs())
    });
    assert!(
        (worst_b - 0.076_163_305_678_303).abs() < 1e-12,
        "{worst_b} vs Python's 0.07616330567830687"
    );
}

#[test]
fn an_explicit_axis_overrides_the_pca_estimate() {
    let p = stick(20);
    let pca = apply_bend(&p, 30.0, 0.35, 0.0, 0.0, None, RISE_ANG).expect("valid");
    let given =
        apply_bend(&p, 30.0, 0.35, 0.0, 0.0, Some([0.0, 0.0, 1.0]), RISE_ANG).expect("valid");
    let d = pca.rows().zip(given.rows()).fold(0.0_f64, |m, (a, b)| m.max(norm(sub(a, b))));
    // Strand stagger skews the raw backbone point cloud's PCA axis off the fixture's
    // true +z; callers that know the axis should pass it explicitly rather than rely on PCA.
    assert!(
        d > 0.5 && d < 0.7,
        "PCA and +z should differ by ~0.61 A on a staggered duplex, got {d}"
    );
    let y: Vec<Vec3> = {
        let rows: Vec<Vec3> = p.rows().collect();
        let c = crate::linalg::mean(&rows);
        rows.iter().map(|&r| sub(r, c)).collect()
    };
    let (vt, _) = svd_right_centred(&y);
    let tilt = vt[0][2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    assert!((tilt - 6.229).abs() < 0.01, "PCA axis tilt {tilt} deg vs the measured 6.229");
    // A wrong axis gives a different (and worse) deformation, so the parameter
    // genuinely matters.
    let skew =
        apply_bend(&p, 30.0, 0.35, 0.0, 0.0, Some([1.0, 0.0, 0.2]), RISE_ANG).expect("valid");
    let d2 = pca.rows().zip(skew.rows()).fold(0.0_f64, |m, (a, b)| m.max(norm(sub(a, b))));
    assert!(
        d2 > 10.0 * d,
        "an axis 80 deg off must change the result far more than PCA's 6 deg \
             bias does: {d2} against {d}"
    );
    // Degenerate axis is refused rather than producing NaN.
    assert!(apply_bend(&p, 30.0, 0.35, 0.0, 0.0, Some([0.0, 0.0, 0.0]), RISE_ANG).is_err());
}

/// A short ideal-duplex-like point set already aligned on +z, Angstrom.
fn bend_points() -> Vec<crate::geom::Vec3> {
    let mut v = Vec::new();
    for k in 0..12 {
        let t = k as f64 * RISE_ANG;
        let a = k as f64 * 32.7_f64.to_radians();
        v.push([7.5 * a.cos(), 7.5 * a.sin(), t]);
        v.push([7.5 * (a + 1.42).cos(), 7.5 * (a + 1.42).sin(), t - 2.7]);
    }
    v
}

#[test]
fn the_cartesian_bend_is_the_identity_at_zero_and_continuous_at_the_origin() {
    let p = bend_points();
    let pre = bend_prepare(&p, MIN_FRAC_FIXED, RISE_ANG).expect("prepare");
    let at0 = bend_core(0.0, 0.0, &pre);
    let mut worst = 0.0_f64;
    for (a, b) in at0.iter().zip(p.iter()) {
        worst = worst.max(crate::geom::norm(sub(*a, *b)));
    }
    assert!(worst < 1e-10, "zero bend moved a point by {worst:e} A");
    // `apply_bend` leaves the body rigidly spun by the bend phase, which makes an
    // infinitesimal step in `by` from the origin swing the whole helix; the phase
    // rotation is undone here, so the same step must move nothing.
    let tiny = bend_core(0.0, 1e-6, &pre);
    let mut jump = 0.0_f64;
    for (a, b) in tiny.iter().zip(p.iter()) {
        jump = jump.max(crate::geom::norm(sub(*a, *b)));
    }
    assert!(jump < 1e-6, "a 1e-6 deg step in by displaced a point by {jump:e} A");
}

#[test]
fn the_bend_jacobian_agrees_with_a_finer_central_difference() {
    let p = bend_points();
    let pre = bend_prepare(&p, MIN_FRAC_FIXED, RISE_ANG).expect("prepare");
    for &(bx, by) in &[(0.0, 0.0), (4.0, -2.0), (-9.0, 13.0), (25.0, 0.0)] {
        let (_, dbx, dby) = bend_vector_jac(bx, by, &pre);
        // Probed a decade finer than the Jacobian's own step, which is where truncation
        // and round-off cross for this map.
        let h = 1e-5;
        let (px, mx) = (bend_core(bx + h, by, &pre), bend_core(bx - h, by, &pre));
        let (py, my) = (bend_core(bx, by + h, &pre), bend_core(bx, by - h, &pre));
        let mut worst = 0.0_f64;
        for i in 0..p.len() {
            for c in 0..3 {
                worst = worst.max((dbx[i][c] - (px[i][c] - mx[i][c]) / (2.0 * h)).abs());
                worst = worst.max((dby[i][c] - (py[i][c] - my[i][c]) / (2.0 * h)).abs());
            }
        }
        assert!(worst < 1e-5, "bend Jacobian off by {worst:e} A/deg at ({bx}, {by})");
    }
}

#[test]
fn the_cartesian_bend_preserves_the_contour_it_is_measured_on() {
    // Isometry is the property the map is for: the axial spacing of the centreline is
    // the rise, whatever the bend, so total contour is fixed.
    let p = bend_points();
    let pre = bend_prepare(&p, MIN_FRAC_FIXED, RISE_ANG).expect("prepare");
    let contour = |v: &[crate::geom::Vec3]| -> f64 {
        (1..v.len()).map(|i| crate::geom::norm(sub(v[i], v[i - 1]))).sum()
    };
    let c0 = contour(&bend_core(0.0, 0.0, &pre));
    // At MAX_DEG_PER_BP over an 11-step span the width error upstream measures is 0.3%.
    let c1 = contour(&bend_core(MAX_DEG_PER_BP * 11.0, 0.0, &pre));
    assert!((c1 / c0 - 1.0).abs() < 0.02, "contour changed by {:.3}%", 100.0 * (c1 / c0 - 1.0));
}
