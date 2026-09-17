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

// ─── the Cartesian bend vector, for a solver ────────────────────────────────

/// Bending anisotropy held fixed wherever bend is a solver parameter.
///
/// Degenerate at zero bend, so letting it float adds a parameter per stack that the
/// gradient cannot resolve. This is the middle of the viewer's own search range.
pub const MIN_FRAC_FIXED: f64 = 0.5;

/// Largest per-base-pair bend at which the map stays isometric, degrees.
///
/// Measured on a 7-bp stack: at 5 deg/bp base-pair width is off by 0.30% and contour by
/// 1.26%; by 10 deg/bp width error reaches 0.43% and climbs from there.
pub const MAX_DEG_PER_BP: f64 = 5.0;

/// Central-difference step of the bend Jacobian, degrees.
///
/// [`bend_core`]'s only nonlinearity in `(bx, by)` is trigonometric, so truncation and
/// round-off are both far below the gradient tolerance here; a closed form is singular
/// at the origin in the `(magnitude, phase)` variables and is deliberately not used.
pub const BEND_JAC_H_DEG: f64 = 1.0e-4;

/// The `(bx, by)`-independent setup of one stack's bend, precomputed once.
///
/// Holding it apart is what makes the Jacobian four cheap passes over [`bend_core`]
/// rather than four full map evaluations.
#[derive(Debug, Clone, PartialEq)]
pub struct BendPre {
    /// Centred input points, Angstrom.
    y: Vec<Vec3>,
    /// Lower centreline index of each point.
    k: Vec<usize>,
    /// Interpolation weight of each point between `k` and `k2`.
    a: Vec<f64>,
    /// Upper centreline index of each point.
    k2: Vec<usize>,
    /// Cumulative bend weights: `theta = radians(magnitude) * w_cum`.
    w_cum: Vec<f64>,
    /// Least z of the centred points, Angstrom. Restores the input's own origin.
    zmin: f64,
    /// Base-pair rise, Angstrom.
    rise: f64,
    /// Centroid of the input points, Angstrom.
    centre: Vec3,
}

impl BendPre {
    /// Points the map covers.
    #[must_use]
    pub fn len(&self) -> usize {
        self.y.len()
    }

    /// Whether the map covers no points.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.y.is_empty()
    }
}

/// Precompute the bend of one point cloud already in an axis-aligned frame.
///
/// The helix axis must be +z, which is what [`crate::model::helixfit::unplace`] delivers;
/// no axis is estimated here. Errors on an out-of-range `min_frac`.
pub fn bend_prepare(points_ang: &[Vec3], min_frac: f64, rise: f64) -> Result<BendPre> {
    if points_ang.is_empty() {
        return Err(Error::Inconsistent("bend_prepare needs at least one point".into()));
    }
    let centre = crate::linalg::mean(points_ang);
    let y: Vec<Vec3> = points_ang.iter().map(|&r| sub(r, centre)).collect();
    let zmin = y.iter().fold(f64::INFINITY, |m, v| m.min(v[2]));
    let zmax = y.iter().fold(f64::NEG_INFINITY, |m, v| m.max(v[2]));
    // `+ 2`, not `+ 1`: with `+ 1` the far end of the trailing base pair exceeds the last
    // grid sample and is clamped with weight 0, which snaps its z onto the grid and
    // displaces it EVEN AT ZERO BEND. One such point makes the map discontinuous at the
    // origin and stalls a line search.
    let n_bp = 2.max(((zmax - zmin) / rise).floor() as usize + 2);
    let w = bend_weights(n_bp, min_frac, 0.0)?;
    let mut w_cum = vec![0.0; n_bp];
    for i in 1..n_bp {
        w_cum[i] = w_cum[i - 1] + w[i - 1];
    }
    let (mut ks, mut as_, mut k2s) = (Vec::new(), Vec::new(), Vec::new());
    for v in &y {
        let u = (v[2] - zmin) / rise;
        let k = (u.floor() as isize).clamp(0, n_bp as isize - 1) as usize;
        // `u - u.floor()`, not `u - k`: the two differ only where `u` is negative, and
        // the upstream expression is the one the map was measured with.
        as_.push(if k < n_bp - 1 { u - u.floor() } else { 0.0 });
        k2s.push((k + 1).min(n_bp - 1));
        ks.push(k);
    }
    Ok(BendPre { y, k: ks, a: as_, k2: k2s, w_cum, zmin, rise, centre })
}

/// Bend by a Cartesian vector `(bx, by)` in degrees. Angstrom in, Angstrom out.
///
/// The phase rotation is undone, unlike [`apply_bend`], which leaves the body rigidly
/// spun by the bend direction. That spin is a rigid motion and harmless for a one-shot
/// fit, but it makes the map DISCONTINUOUS in `(bx, by)` at the origin; undoing it
/// leaves only the bend, which is smooth and vanishes as `|b| -> 0`.
#[must_use]
pub fn bend_core(bx_deg: f64, by_deg: f64, pre: &BendPre) -> Vec<Vec3> {
    let m_rad = bx_deg.hypot(by_deg).to_radians();
    let p0 = by_deg.atan2(bx_deg);
    let (c0, s0) = (p0.cos(), p0.sin());
    let n = pre.w_cum.len();
    let theta: Vec<f64> = pre.w_cum.iter().map(|w| m_rad * w).collect();
    let (mut cx_g, mut cz_g) = (vec![0.0; n], vec![0.0; n]);
    let (mut ax, mut az) = (0.0_f64, 0.0_f64);
    for (i, t) in theta.iter().enumerate().skip(1) {
        ax += pre.rise * t.sin();
        az += pre.rise * t.cos();
        cx_g[i] = ax;
        cz_g[i] = az;
    }
    let mut out = Vec::with_capacity(pre.y.len());
    for (i, v) in pre.y.iter().enumerate() {
        let (k, k2, a) = (pre.k[i], pre.k2[i], pre.a[i]);
        let x = c0 * v[0] - s0 * v[1];
        let yy = s0 * v[0] + c0 * v[1];
        let th = (1.0 - a) * theta[k] + a * theta[k2];
        let cx = (1.0 - a) * cx_g[k] + a * cx_g[k2];
        let cz = (1.0 - a) * cz_g[k] + a * cz_g[k2];
        let bx_ = cx + x * th.cos();
        let bz_ = pre.zmin + cz - x * th.sin();
        out.push([
            c0 * bx_ + s0 * yy + pre.centre[0],
            -s0 * bx_ + c0 * yy + pre.centre[1],
            bz_ + pre.centre[2],
        ]);
    }
    out
}

/// A bend and its two derivatives: `(value, d/dbx, d/dby)`, Angstrom and Angstrom/degree.
pub type BendJac = (Vec<Vec3>, Vec<Vec3>, Vec<Vec3>);

/// [`bend_core`] and its derivatives with respect to `bx` and `by`, Angstrom per degree.
///
/// Derivatives are central differences over [`bend_core`] at [`BEND_JAC_H_DEG`]; the
/// setup they share is in `pre`, so one call costs the value plus four core passes.
#[must_use]
pub fn bend_vector_jac(bx_deg: f64, by_deg: f64, pre: &BendPre) -> BendJac {
    let value = bend_core(bx_deg, by_deg, pre);
    let h = BEND_JAC_H_DEG;
    let diff = |hi: Vec<Vec3>, lo: Vec<Vec3>| -> Vec<Vec3> {
        hi.iter()
            .zip(lo.iter())
            .map(|(p, q)| {
                [(p[0] - q[0]) / (2.0 * h), (p[1] - q[1]) / (2.0 * h), (p[2] - q[2]) / (2.0 * h)]
            })
            .collect()
    };
    let d_dbx = diff(bend_core(bx_deg + h, by_deg, pre), bend_core(bx_deg - h, by_deg, pre));
    let d_dby = diff(bend_core(bx_deg, by_deg + h, pre), bend_core(bx_deg, by_deg - h, pre));
    (value, d_dbx, d_dby)
}

#[cfg(test)]
#[path = "../tests/model_bending.rs"]
mod tests;
