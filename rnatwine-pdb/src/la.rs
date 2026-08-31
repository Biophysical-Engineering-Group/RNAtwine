//! The small linear algebra this crate needs, on top of `rnatwine_core::linalg`.
//!
//! # The scipy substitutions, and how each was chosen
//!
//! Python's `io/pdb.py` reaches for SciPy in exactly two places, and the task
//! brief asks for both to be measured rather than asserted:
//!
//! * **`scipy.spatial.transform.Rotation.from_rotvec`**, in `refit_kl_bodies`,
//!   to turn three optimiser parameters into a rotation matrix. That is
//!   Rodrigues' formula and nothing else — [`rotvec_to_matrix`] below. Checked
//!   against SciPy's own output on stored reference vectors in
//!   `tests/optimiser_parity.rs`; see PORT_LOG.md for the measured agreement.
//!
//! * **`scipy.optimize.minimize(method="Powell")`**, also in `refit_kl_bodies`.
//!   Ported faithfully in [`crate::powell`] rather than replaced by a different
//!   optimiser — see that module for why a "close enough" minimiser is not close
//!   enough here.
//!
//! `numpy.linalg.svd` appears through `kabsch`, which
//! [`rnatwine_core::analysis::helixfit::kabsch`] already provides with the same
//! reflection guard, so this crate calls that rather than growing a third
//! Kabsch. Core's `linalg` is public, so no dense-LA code is duplicated here;
//! the module holds only what core does not already have.

use rnatwine_core::geom::{dot, norm, sub, Vec3};
use rnatwine_core::linalg::{cross, mat_vec, normalized, Mat3};

/// Rotation matrix of a rotation vector (axis * angle, radians).
///
/// Python: `scipy.spatial.transform.Rotation.from_rotvec(v).as_matrix()`.
/// Rodrigues' formula, with the small-angle branch SciPy also takes — for
/// `|v| -> 0` the direct formula divides by the norm twice and loses precision,
/// so the series is used below `1e-8`, where it is exact to double.
#[must_use]
pub fn rotvec_to_matrix(v: Vec3) -> Mat3 {
    let th = norm(v);
    if th < 1e-8 {
        // SciPy's own small-angle path: second-order in theta, which at
        // theta < 1e-8 is already below the double-precision floor of the
        // full formula.
        let th2 = th * th;
        let a = 1.0 - th2 / 6.0;
        let b = 0.5 - th2 / 24.0;
        let k = skew(v);
        let kk = matmul3(&k, &k);
        let mut m = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] = f64::from(u8::from(i == j)) + a * k[i][j] + b * kk[i][j];
            }
        }
        return m;
    }
    let u = [v[0] / th, v[1] / th, v[2] / th];
    let (c, s) = (th.cos(), th.sin());
    let k = skew(u);
    let kk = matmul3(&k, &k);
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = f64::from(u8::from(i == j)) + s * k[i][j] + (1.0 - c) * kk[i][j];
        }
    }
    m
}

/// The skew-symmetric matrix `[v]_x`, so `[v]_x w == v x w`.
#[must_use]
pub fn skew(v: Vec3) -> Mat3 {
    [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
}

/// Matrix product. Core has this, but only as `linalg::matmul` on its own
/// `Mat3`; aliased here so this module reads without two import paths.
#[must_use]
pub fn matmul3(a: &Mat3, b: &Mat3) -> Mat3 {
    rnatwine_core::linalg::matmul(a, b)
}

/// Rotation taking direction `a` onto direction `b`.
///
/// Python: `io/pdb.py::_rotation_between`. Note this is **not**
/// `linalg::rot_a_to_b`, whose antiparallel branch differs: Python's
/// `_rotation_between` returns `-I` for the antiparallel case, which is an
/// improper transform (determinant -1) — a reflection, not a rotation.
///
/// Reproduced as written. It is reachable: `close_backbone` calls it with
/// `B["P"] - pivot` and `newP - pivot`, and a phosphate that has to swing
/// through 180 deg hits it. Substituting a proper rotation there would change
/// the exported coordinates, so the divergence would be a silent one. Recorded
/// in PORT_LOG.md as an upstream defect rather than fixed.
#[must_use]
pub fn rotation_between(a: Vec3, b: Vec3) -> Mat3 {
    let (na, nb) = (norm(a), norm(b));
    if na < 1e-12 || nb < 1e-12 {
        return eye();
    }
    let a = [a[0] / na, a[1] / na, a[2] / na];
    let b = [b[0] / nb, b[1] / nb, b[2] / nb];
    let v = cross(a, b);
    let c = dot(a, b);
    let s = norm(v);
    if s < 1e-12 {
        if c > 0.0 {
            return eye();
        }
        // Python: `-np.eye(3)`. An improper transform; see the doc comment.
        return [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
    }
    let k = skew(v);
    let kk = matmul3(&k, &k);
    let f = (1.0 - c) / (s * s);
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = f64::from(u8::from(i == j)) + k[i][j] + kk[i][j] * f;
        }
    }
    m
}

/// The identity.
#[must_use]
pub fn eye() -> Mat3 {
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
}

/// Rodrigues rotation of `v` about `axis` (through the origin) by `theta` radians.
///
/// Python: `io/pdb.py::_rotate_about`.
#[must_use]
pub fn rotate_about(v: Vec3, axis: Vec3, theta: f64) -> Vec3 {
    let Some(a) = normalized(axis, 1e-12) else {
        return v;
    };
    let (c, s) = (theta.cos(), theta.sin());
    let x = cross(a, v);
    let d = dot(a, v) * (1.0 - c);
    [
        v[0] * c + x[0] * s + a[0] * d,
        v[1] * c + x[1] * s + a[1] * d,
        v[2] * c + x[2] * s + a[2] * d,
    ]
}

/// A point at `rad` from `pivot` and `bond` from `tgt`, and whether it is exact.
///
/// Python: `io/pdb.py::_sphere_intersect`. Rotating an atom about a pivot moves
/// it on a sphere of fixed radius, so closing a bond means intersecting that
/// sphere with the sphere of radius `bond` about the partner atom. They meet in
/// a circle when `|rad - bond| <= |pivot - tgt| <= rad + bond`; every point of it
/// is equally valid, so one is chosen arbitrarily — **by the same rule Python
/// uses**, since "arbitrary" still has to be the same arbitrary for the
/// coordinates to match.
///
/// Outside that range no rotation can close the bond, and the closest reachable
/// point on the line is returned with `exact = false`. The Python comment
/// records what this replaced: a ray construction that systematically overshot,
/// landing P at ~0.9 A from the target instead of 1.60.
#[must_use]
pub fn sphere_intersect(pivot: Vec3, tgt: Vec3, rad: f64, bond: f64) -> Option<(Vec3, bool)> {
    let dv = sub(tgt, pivot);
    let dd = norm(dv);
    if dd < 1e-9 || rad < 1e-9 {
        return None;
    }
    let u = [dv[0] / dd, dv[1] / dd, dv[2] / dd];
    if dd > rad + bond || dd < (rad - bond).abs() {
        let t = if dd > rad + bond { rad } else { -rad };
        return Some((
            [
                pivot[0] + u[0] * t,
                pivot[1] + u[1] * t,
                pivot[2] + u[2] * t,
            ],
            false,
        ));
    }
    let a = (rad * rad - bond * bond + dd * dd) / (2.0 * dd);
    let h = (rad * rad - a * a).max(0.0).sqrt();
    let centre = [
        pivot[0] + u[0] * a,
        pivot[1] + u[1] * a,
        pivot[2] + u[2] * a,
    ];
    // Python picks e = x-hat unless it is nearly parallel to the axis, then
    // y-hat; the resulting circle point is deterministic, which is what matters.
    let e = if dot([1.0, 0.0, 0.0], u).abs() > 0.9 {
        [0.0, 1.0, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let w = cross(u, e);
    let nw = norm(w);
    let w = [w[0] / nw, w[1] / nw, w[2] / nw];
    Some((
        [
            centre[0] + h * w[0],
            centre[1] + h * w[1],
            centre[2] + h * w[2],
        ],
        true,
    ))
}

/// Apply `x @ R.T + t`, the Python convention throughout `io/pdb.py`.
#[must_use]
pub fn xform(r: &Mat3, t: Vec3, v: Vec3) -> Vec3 {
    let m = mat_vec(r, v);
    [m[0] + t[0], m[1] + t[1], m[2] + t[2]]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_rotation_vector_round_trips_through_its_matrix() {
        // R(v) R(-v) == I, and det == 1, for a spread of magnitudes including
        // the small-angle branch and past pi.
        for &m in &[0.0, 1e-12, 1e-9, 1e-3, 0.5, std::f64::consts::PI, 4.0] {
            let v = [0.3 * m, -0.9 * m, 0.31 * m];
            let a = rotvec_to_matrix(v);
            let b = rotvec_to_matrix([-v[0], -v[1], -v[2]]);
            let p = matmul3(&a, &b);
            for i in 0..3 {
                for j in 0..3 {
                    let want = f64::from(u8::from(i == j));
                    assert!(
                        (p[i][j] - want).abs() < 1e-14,
                        "m={m}: R R^-1 [{i}][{j}] = {}",
                        p[i][j]
                    );
                }
            }
            assert!((rnatwine_core::linalg::det(&a) - 1.0).abs() < 1e-14);
        }
    }

    #[test]
    fn sphere_intersect_hits_both_radii_when_the_spheres_meet() {
        let pivot = [0.0, 0.0, 0.0];
        let tgt = [3.0, 0.0, 0.0];
        let (p, exact) = sphere_intersect(pivot, tgt, 2.0, 1.6).expect("meets");
        assert!(exact);
        assert!((norm(p) - 2.0).abs() < 1e-12, "on the pivot sphere");
        assert!(
            (rnatwine_core::geom::dist(p, tgt) - 1.6).abs() < 1e-12,
            "at the bond length"
        );
    }

    #[test]
    fn sphere_intersect_reports_an_unreachable_gap_rather_than_inventing_one() {
        // 10 A apart, a 2 A arm and a 1.6 A bond: no rotation can bridge it.
        let (p, exact) =
            sphere_intersect([0.0, 0.0, 0.0], [10.0, 0.0, 0.0], 2.0, 1.6).expect("some point");
        assert!(!exact, "must NOT claim an exact closure");
        assert!((norm(p) - 2.0).abs() < 1e-12, "still on the pivot sphere");
    }

    #[test]
    fn rotation_between_reproduces_pythons_improper_antiparallel_branch() {
        // Recorded as an upstream defect and reproduced: -I has determinant -1.
        let m = rotation_between([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        assert!((rnatwine_core::linalg::det(&m) + 1.0).abs() < 1e-15);
        // The ordinary case is a proper rotation and does map a onto b.
        let m = rotation_between([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert!((rnatwine_core::linalg::det(&m) - 1.0).abs() < 1e-14);
        let g = mat_vec(&m, [1.0, 0.0, 0.0]);
        assert!(norm(sub(g, [0.0, 1.0, 0.0])) < 1e-14);
    }
}
