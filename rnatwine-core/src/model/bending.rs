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
/// Errors if `min_frac` is outside `[0, 1]`.
pub fn bend_weights(n_bp: usize, min_frac: f64, minor_phase_deg: f64) -> Result<Vec<f64>> {
    if !(0.0..=1.0).contains(&min_frac) {
        return Err(Error::Inconsistent(format!("min_frac must be in [0, 1], got {min_frac}")));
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
/// Returns `(theta, c)`; propagates [`bend_weights`] errors.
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
/// Rise is in nm here, unlike the rest of this module.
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

/// Bend a point cloud by PCA-fit axis, `phase0_deg` selecting bend direction; isometric.
///
/// Sample grid must be sized `n_bp + 2`; errors on a degenerate point cloud.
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
    let q: Vec<Vec3> =
        q.iter().map(|&v| [c0 * v[0] - s0 * v[1], s0 * v[0] + c0 * v[1], v[2]]).collect();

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
    let final_rows: Vec<Vec3> =
        out.iter().map(|&v| crate::linalg::add(mat_vec(&rt, v), centre)).collect();
    Ok(Positions::from_rows(&final_rows))
}

#[cfg(test)]
#[path = "../tests/model_bending.rs"]
mod tests;
