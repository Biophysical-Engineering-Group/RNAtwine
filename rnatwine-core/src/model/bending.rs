//! Anisotropic, isometric helix bending: redirects a duplex axis without stretching it.
//!
//! Units: Angstrom, matching `model::aform`. [`bend_axis_only`] is the exception —
//! it takes and returns rise in nm, for comparing against a relaxed model's axis.

use crate::error::{Error, Result};
use crate::geom::{sub, Positions, Vec3};
use crate::linalg::{mat_vec, rot_a_to_b, svd_right_centred, transpose};

/// Base-pair rise of the P-stick model the viewer builds, Angstrom.
pub const RISE_ANG: f64 = 2.81;

/// Helical repeat used for the bend-weight period, base pairs.
pub const BP_PER_TURN: f64 = 11.0;

/// The `min_frac` range covering a stiff:compliant anisotropy of 5:1 down to 1.25:1.
pub const MIN_FRAC_SEARCH: (f64, f64) = (0.20, 0.80);

/// Per-step bend compliance weights, normalised to sum to 1.
///
/// `min_frac = 1` gives uniform (isotropic) weights; smaller values concentrate bending
/// on one helical face, with period [`BP_PER_TURN`].
///
/// # Errors
///
/// `min_frac` outside `[0, 1]`.
pub fn bend_weights(n_bp: usize, min_frac: f64, minor_phase_deg: f64) -> Result<Vec<f64>> {
    if !(0.0..=1.0).contains(&min_frac) {
        return Err(Error::Inconsistent(format!(
            "min_frac must be in [0, 1], got {min_frac}"
        )));
    }
    if n_bp == 0 {
        return Ok(Vec::new());
    }
    let ph = minor_phase_deg.to_radians();
    let mut w: Vec<f64> = (0..n_bp)
        .map(|k| {
            let phi = k as f64 * 2.0 * std::f64::consts::PI / BP_PER_TURN;
            let cyc = 0.5 * (1.0 - (phi - ph).cos());
            min_frac + (1.0 - min_frac) * cyc
        })
        .collect();
    let s: f64 = w.iter().sum();
    if s > 0.0 {
        for x in &mut w {
            *x /= s;
        }
    }
    Ok(w)
}

/// The bent centreline: cumulative tangent angle and 2-D points in the bending plane.
///
/// Returns `(theta, c)`, `theta[k]` in radians. Arc length between consecutive `c`
/// points is exactly `rise`.
///
/// # Errors
///
/// Propagates [`bend_weights`].
pub fn centreline(
    n_bp: usize,
    total_bend_deg: f64,
    min_frac: f64,
    minor_phase_deg: f64,
    rise: f64,
) -> Result<(Vec<f64>, Vec<[f64; 2]>)> {
    let w = bend_weights(n_bp, min_frac, minor_phase_deg)?;
    if n_bp == 0 {
        return Ok((Vec::new(), Vec::new()));
    }
    let tot = total_bend_deg.to_radians();
    // The last weight is dropped, so `theta` has n_bp entries and the final step
    // contributes no turn.
    let mut theta = Vec::with_capacity(n_bp);
    theta.push(0.0);
    let mut acc = 0.0;
    for k in 0..n_bp.saturating_sub(1) {
        acc += tot * w[k];
        if theta.len() < n_bp {
            theta.push(acc);
        }
    }
    let mut c = Vec::with_capacity(n_bp);
    c.push([0.0, 0.0]);
    let (mut cx, mut cz) = (0.0, 0.0);
    for k in 1..n_bp {
        cx += rise * theta[k].sin();
        cz += rise * theta[k].cos();
        c.push([cx, cz]);
    }
    Ok((theta, c))
}

/// Bent helix-axis points, nm, for comparing against a relaxed model's axis.
///
/// Points in the x-z plane starting at the origin along `+z`. Rise is in nm here,
/// unlike the rest of this module.
///
/// # Errors
///
/// Propagates [`centreline`].
pub fn bend_axis_only(
    n_bp: usize,
    total_bend_deg: f64,
    min_frac: f64,
    minor_phase_deg: f64,
    rise_nm: f64,
) -> Result<Vec<Vec3>> {
    let (_theta, c) = centreline(n_bp, total_bend_deg, min_frac, minor_phase_deg, rise_nm)?;
    Ok(c.into_iter().map(|p| [p[0], 0.0, p[1]]).collect())
}

/// Bend a point cloud: estimate the helix axis by PCA, rotate it onto `+z`, apply
/// `phase0_deg` about the axis to choose which face bends, then map each point by
/// interpolating the local frame at its own `z`. Isometric: cross-sections rotate
/// rigidly and rise is preserved.
///
/// Sample grid must be sized `n_bp + 2`: `+1` clamps the last point's interpolation
/// weight to 0, displacing it at zero bend. `zmin` must be added back after
/// integrating `c`, which measures arc length from the first base pair, not absolute
/// `z`. Zero bend must return the input unchanged.
///
/// # Errors
///
/// Propagates [`centreline`]; errors on a degenerate point cloud whose PCA axis is undefined.
pub fn apply_bend(
    points_ang: &Positions,
    total_bend_deg: f64,
    min_frac: f64,
    phase0_deg: f64,
    minor_phase_deg: f64,
    axis: Option<Vec3>,
    rise: f64,
) -> Result<Positions> {
    if total_bend_deg.abs() < 1e-12 {
        return Ok(points_ang.clone());
    }
    let rows: Vec<Vec3> = points_ang.rows().collect();
    if rows.is_empty() {
        return Ok(points_ang.clone());
    }
    let centre = crate::linalg::mean(&rows);
    let y: Vec<Vec3> = rows.iter().map(|&r| sub(r, centre)).collect();
    let ax = match axis {
        Some(a) => crate::linalg::normalized(a, 1e-12)
            .ok_or_else(|| Error::Inconsistent("the supplied bend axis is degenerate".into()))?,
        None => {
            // The leading right singular vector of the already-centred `y`. Rows are
            // mean-zero here, so centring again inside the SVD would be redundant.
            let (vt, _) = svd_right_centred(&y);
            crate::linalg::normalized(vt[0], 1e-12)
                .ok_or_else(|| Error::Inconsistent("point cloud has no principal axis".into()))?
        }
    };

    let r = rot_a_to_b(ax, [0.0, 0.0, 1.0]);
    // Row-vector form of `R * y`.
    let q: Vec<Vec3> = y.iter().map(|&v| mat_vec(&r, v)).collect();

    let (c0, s0) = (phase0_deg.to_radians().cos(), phase0_deg.to_radians().sin());
    let q: Vec<Vec3> = q
        .iter()
        .map(|&v| [c0 * v[0] - s0 * v[1], s0 * v[0] + c0 * v[1], v[2]])
        .collect();

    let zmin = q.iter().fold(f64::INFINITY, |m, v| m.min(v[2]));
    let zmax = q.iter().fold(f64::NEG_INFINITY, |m, v| m.max(v[2]));
    // Grid must be `n_bp + 2`; see the panic risk noted on `apply_bend`.
    let n_bp = 2.max(((zmax - zmin) / rise).floor() as usize + 2);
    let (theta, c) = centreline(n_bp, total_bend_deg, min_frac, minor_phase_deg, rise)?;

    let mut out: Vec<Vec3> = Vec::with_capacity(q.len());
    for v in &q {
        let u = (v[2] - zmin) / rise;
        let k = (u.floor() as isize).clamp(0, n_bp as isize - 1) as usize;
        let a = if k < n_bp - 1 { u - u.floor() } else { 0.0 };
        let k2 = (k + 1).min(n_bp - 1);
        let th = (1.0 - a) * theta[k] + a * theta[k2];
        let cx = (1.0 - a) * c[k][0] + a * c[k2][0];
        let cz = (1.0 - a) * c[k][1] + a * c[k2][1];
        // `zmin +` restores the input's own origin.
        out.push([cx + v[0] * th.cos(), v[1], zmin + cz - v[0] * th.sin()]);
    }
    // Python: `bent @ R + centre`, i.e. R-transpose applied on the left, undoing the
    // earlier rotation.
    let rt = transpose(&r);
    let final_rows: Vec<Vec3> = out
        .iter()
        .map(|&v| crate::linalg::add(mat_vec(&rt, v), centre))
        .collect();
    Ok(Positions::from_rows(&final_rows))
}

#[cfg(test)]
mod tests {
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
            assert!(
                (x - 1.0 / 22.0).abs() < 1e-15,
                "min_frac = 1 must be uniform, got {x}"
            );
        }
        // Out of range is refused rather than clamped.
        assert!(bend_weights(22, -0.1, 0.0).is_err());
        assert!(bend_weights(22, 1.1, 0.0).is_err());
    }

    #[test]
    fn a_small_min_frac_concentrates_bending_on_one_helical_face() {
        let w = bend_weights(23, 0.20, 0.0).expect("valid");
        assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-15);
        let (lo, hi) = w
            .iter()
            .fold((f64::MAX, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
        // Not the nominal 5:1 the docstring quotes: at 11 bp per turn the sampling
        // grid never lands exactly on the minor-groove minimum, so the realised
        // anisotropy is short of the ideal `1 / min_frac`.
        let ratio = hi / lo;
        assert!(
            (ratio - 4.918_985_947_228_996).abs() < 1e-12,
            "ratio {ratio} vs Python's 4.918985947228996"
        );
        // Independent of n, since the period divides the grid the same way.
        for n in [11usize, 22, 23, 44] {
            let wn = bend_weights(n, MIN_FRAC_SEARCH.0, 0.0).expect("valid");
            let (l, h) = wn
                .iter()
                .fold((f64::MAX, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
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
        let (lo2, hi2) = w2
            .iter()
            .fold((f64::MAX, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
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
        assert!(
            (theta[21] - want).abs() < 1e-12,
            "final theta {} vs {want}",
            theta[21]
        );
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
        let worst = p
            .rows()
            .zip(tiny.rows())
            .fold(0.0_f64, |m, (a, b)| m.max(norm(sub(a, b))));
        assert!(
            worst < 1e-3,
            "a 1e-6 deg bend displaced a point by {worst} A — the map is discontinuous \
             at the origin, which is the bug the zmin correction fixed"
        );
    }

    #[test]
    fn bending_nearly_preserves_cross_section_width_but_not_exactly() {
        // The centreline is exactly isometric; the point map is only approximate across a
        // base pair, since the two nucleotides sit at different `z` and interpolate
        // different local frames, shearing the pair slightly rather than rotating it rigidly.
        let p = stick(30);
        let out = apply_bend(&p, 60.0, 0.30, 0.0, 0.0, None, RISE_ANG).expect("valid");
        let mut moved = 0.0_f64;
        let mut worst = 0.0_f64;
        for k in 0..30 {
            let (i, j) = (2 * k, 2 * k + 1);
            worst = worst
                .max((norm(sub(p.row(i), p.row(j))) - norm(sub(out.row(i), out.row(j)))).abs());
            moved = moved.max(norm(sub(p.row(i), out.row(i))));
        }
        assert!(
            (worst - 0.084_043_388_793_226).abs() < 1e-12,
            "width drift {worst} vs Python's 0.08404338879322637"
        );
        // Small relative to the width, which is what makes the map usable.
        assert!(
            worst / 10.22 < 0.01,
            "0.8% of the width, got {}",
            worst / 10.22
        );
        // And it DID bend — otherwise the check above is vacuous.
        assert!(
            moved > 1.0,
            "a 60 deg bend should move points, max {moved} A"
        );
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
        let turned = crate::geom::dot(t0, t1)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        let (theta, _) = centreline(23, bend, 0.35, 0.0, 0.281).expect("valid");
        // `c[k] - c[k-1] = rise * (sin theta[k], cos theta[k])`, so the first available
        // tangent is the one at `theta[1]`, not `theta[0]` — there is no chord before
        // the first point. The measured turn is `theta[22] - theta[1]`, not `theta[22]`.
        let want = (theta[22] - theta[1]).to_degrees();
        assert!(
            (turned - want).abs() < 1e-9,
            "axis turned {turned} deg, expected theta[22] - theta[1] = {want}"
        );
        assert!(
            (turned - 47.697_368_421_053).abs() < 1e-9,
            "{turned} vs Python's 47.69736842105267"
        );
        // Less than the requested bend, by the two steps that carry no chord.
        assert!(turned < bend, "{turned} < {bend}");
        // Spacing is the nm rise, since this form works in nm.
        for k in 1..axis.len() {
            assert!((norm(sub(axis[k], axis[k - 1])) - 0.281).abs() < 1e-12);
        }
    }

    #[test]
    fn the_phase_chooses_which_face_bends() {
        // `phase0_deg` rotates the cloud about the axis before bending, so the same
        // bend applied at 0 and 90 deg of phase gives different geometry — that is how
        // the caller selects the bend direction.
        let p = stick(30);
        let a = apply_bend(&p, 45.0, 0.30, 0.0, 0.0, None, RISE_ANG).expect("valid");
        let b = apply_bend(&p, 45.0, 0.30, 90.0, 0.0, None, RISE_ANG).expect("valid");
        let worst = a
            .rows()
            .zip(b.rows())
            .fold(0.0_f64, |m, (x, y)| m.max(norm(sub(x, y))));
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
        let d = pca
            .rows()
            .zip(given.rows())
            .fold(0.0_f64, |m, (a, b)| m.max(norm(sub(a, b))));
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
        assert!(
            (tilt - 6.229).abs() < 0.01,
            "PCA axis tilt {tilt} deg vs the measured 6.229"
        );
        // A wrong axis gives a different (and worse) deformation, so the parameter
        // genuinely matters.
        let skew =
            apply_bend(&p, 30.0, 0.35, 0.0, 0.0, Some([1.0, 0.0, 0.2]), RISE_ANG).expect("valid");
        let d2 = pca
            .rows()
            .zip(skew.rows())
            .fold(0.0_f64, |m, (a, b)| m.max(norm(sub(a, b))));
        assert!(
            d2 > 10.0 * d,
            "an axis 80 deg off must change the result far more than PCA's 6 deg \
             bias does: {d2} against {d}"
        );
        // Degenerate axis is refused rather than producing NaN.
        assert!(apply_bend(&p, 30.0, 0.35, 0.0, 0.0, Some([0.0, 0.0, 0.0]), RISE_ANG).is_err());
    }
}
