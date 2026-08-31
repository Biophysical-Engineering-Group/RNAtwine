//! The small dense linear algebra the structural terms need, replacing the
//! handful of `numpy.linalg` calls in the Python source.
//!
//! Created by the **Structural terms** track. Every routine here exists because
//! one specific Python line calls it; the doc comment names that line. Scope is
//! deliberately narrow — `(N, 3)` matrices and `3x3` rotations, nothing general.
//!
//! # Why not a linear-algebra crate
//!
//! Phase 0 recorded the no-`nalgebra` decision for the solver's hot loop
//! (gather/scatter over an edge list). It holds here for a different reason: the
//! only decompositions needed are the right singular vectors of an `(m, 3)`
//! matrix and the rotation axis of a `3x3` rotation. Both are ~40 lines, and
//! writing them keeps the *sign and ordering conventions* — which is where
//! parity against `numpy.linalg` actually lives — visible and testable rather
//! than delegated to a library whose conventions could differ.

use crate::geom::{dot, norm, Vec3};

/// Cross product. Python: `np.cross`.
#[must_use]
pub fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `a + b`.
#[must_use]
pub fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// `a * s`.
#[must_use]
pub fn scale(a: Vec3, s: f64) -> Vec3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// `a / |a|`, or `None` when `|a| <= eps`.
#[must_use]
pub fn normalized(a: Vec3, eps: f64) -> Option<Vec3> {
    let n = norm(a);
    if n <= eps {
        None
    } else {
        Some(scale(a, 1.0 / n))
    }
}

/// Mean of a set of rows. Python: `M.mean(0)`.
#[must_use]
pub fn mean(rows: &[Vec3]) -> Vec3 {
    if rows.is_empty() {
        return [0.0; 3];
    }
    let mut s = [0.0; 3];
    for r in rows {
        s[0] += r[0];
        s[1] += r[1];
        s[2] += r[2];
    }
    scale(s, 1.0 / rows.len() as f64)
}

/// Right singular vectors of an `(m, 3)` matrix, columns ordered by **descending**
/// singular value — i.e. the rows of numpy's `Vt`.
///
/// Python: `np.linalg.svd(A, full_matrices=...)[2]`, used in five places
/// (`solve/curl.py::_exact_axis` takes row `-1`, `solve/propeller.py::_stack_axis`
/// and `solve/coaxstack.py` take row `0`, `model/helixfit.py::axis_direction`
/// takes row `0`).
///
/// # Method, and why not `eig(AᵀA)`
///
/// One-sided Jacobi: rotate pairs of *columns* of `A` until they are mutually
/// orthogonal, accumulating the rotations into `V`. With only three columns there
/// are three pairs per sweep, so this is short — and unlike forming `AᵀA` and
/// eigendecomposing it, the condition number is not squared. That matters for
/// `_exact_axis`, which wants the *smallest* singular vector of a matrix of
/// second differences: those are small numbers whose null direction is the
/// answer, exactly the case where the squared-condition route loses digits.
///
/// Returns `(vt_rows, sigma)`, both in descending order of `sigma`. Signs of the
/// singular vectors are arbitrary (as they are in LAPACK); every caller in this
/// port resolves the sign explicitly, and the doc comment of each says how.
#[must_use]
pub fn svd_right(rows: &[Vec3]) -> ([Vec3; 3], [f64; 3]) {
    // Columns of A, as three m-vectors held transposed for cache-friendly dots.
    let m = rows.len();
    let mut a = [vec![0.0; m], vec![0.0; m], vec![0.0; m]];
    for (i, r) in rows.iter().enumerate() {
        a[0][i] = r[0];
        a[1][i] = r[1];
        a[2][i] = r[2];
    }
    // V starts as the identity and accumulates the column rotations.
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    let col_dot = |x: &[f64], y: &[f64]| -> f64 {
        let mut s = 0.0;
        for i in 0..x.len() {
            s += x[i] * y[i];
        }
        s
    };

    // 30 sweeps is far past convergence for a 3-column matrix (Jacobi converges
    // quadratically; 8-10 sweeps is typical). The loop exits on the off-diagonal
    // test, so the bound is only a guard against a non-terminating pathology.
    for _ in 0..30 {
        let mut off: f64 = 0.0;
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let app = col_dot(&a[p], &a[p]);
            let aqq = col_dot(&a[q], &a[q]);
            let apq = col_dot(&a[p], &a[q]);
            let scale_pq = (app * aqq).sqrt();
            if scale_pq > 0.0 {
                off = off.max(apq.abs() / scale_pq);
            }
            // Skip a pair already orthogonal to machine precision.
            if apq.abs() <= 1e-300 || apq.abs() < 1e-17 * scale_pq {
                continue;
            }
            // Exact 2x2 Jacobi angle: tan(2t) = 2 apq / (app - aqq).
            let tau = (aqq - app) / (2.0 * apq);
            let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = c * t;
            for i in 0..m {
                let (xp, xq) = (a[p][i], a[q][i]);
                a[p][i] = c * xp - s * xq;
                a[q][i] = s * xp + c * xq;
            }
            for i in 0..3 {
                let (vp, vq) = (v[i][p], v[i][q]);
                v[i][p] = c * vp - s * vq;
                v[i][q] = s * vp + c * vq;
            }
        }
        if off < 1e-16 {
            break;
        }
    }

    let mut sig = [0usize, 1, 2].map(|k| col_dot(&a[k], &a[k]).max(0.0).sqrt());
    // Descending order, as numpy returns.
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| {
        sig[j]
            .partial_cmp(&sig[i])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let vt = order.map(|k| [v[0][k], v[1][k], v[2][k]]);
    sig = order.map(|k| sig[k]);
    (vt, sig)
}

/// `svd_right` on rows already centred by the caller — the common
/// `np.linalg.svd(M - M.mean(0))` shape.
#[must_use]
pub fn svd_right_centred(rows: &[Vec3]) -> ([Vec3; 3], [f64; 3]) {
    let c = mean(rows);
    let centred: Vec<Vec3> = rows.iter().map(|r| crate::geom::sub(*r, c)).collect();
    svd_right(&centred)
}

/// A `3x3` matrix in row-major order: `m[i][j]` is row `i`, column `j`.
pub type Mat3 = [[f64; 3]; 3];

/// Matrix product `a @ b`.
#[must_use]
pub fn matmul(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    o
}

/// Transpose.
#[must_use]
pub fn transpose(a: &Mat3) -> Mat3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = a[j][i];
        }
    }
    o
}

/// Row-vector product `v @ m`.
#[must_use]
pub fn vec_mat(v: Vec3, m: &Mat3) -> Vec3 {
    [
        v[0] * m[0][0] + v[1] * m[1][0] + v[2] * m[2][0],
        v[0] * m[0][1] + v[1] * m[1][1] + v[2] * m[2][1],
        v[0] * m[0][2] + v[1] * m[1][2] + v[2] * m[2][2],
    ]
}

/// Matrix-vector product `m @ v`.
#[must_use]
pub fn mat_vec(m: &Mat3, v: Vec3) -> Vec3 {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

/// Determinant.
#[must_use]
pub fn det(m: &Mat3) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Rotation axis of a `3x3` rotation matrix, as a unit vector.
///
/// Python: the `np.linalg.eig(R)` / `argmin(|w - 1|)` pair in
/// `solve/junction.py::stack_axis`, which takes the real part of the eigenvector
/// whose eigenvalue is nearest `1`. For a proper rotation that eigenvector *is*
/// real and is the screw axis, so this computes it directly instead of running a
/// complex eigensolver and discarding the imaginary part.
///
/// The skew part of `R` gives `2 sin(theta) * axis`, which is the whole answer
/// away from `theta = 0` and `theta = pi`. Both limits are handled: at
/// `theta ~ 0` the axis is genuinely undefined and `None` is returned; at
/// `theta ~ pi` the skew part vanishes but `R + I = 2 * axis axis^T`, so the
/// axis is recovered from its largest column. `_bp_frames` produces steps of
/// 24-33 degrees, so in practice only the generic branch runs — the other two
/// are there because a degenerate frame pair must not return a silently wrong
/// direction.
///
/// The **sign** is arbitrary here, exactly as it is out of `np.linalg.eig`;
/// `stack_axis` resolves it twice (once against the first step's axis, once
/// against the stack's own end-to-end direction).
#[must_use]
pub fn rotation_axis(r: &Mat3) -> Option<Vec3> {
    let skew = [r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1]];
    if let Some(u) = normalized(skew, 1e-9) {
        return Some(u);
    }
    // theta is 0 or pi. Distinguish by the trace: 3 for identity, -1 for a
    // half turn.
    let tr = r[0][0] + r[1][1] + r[2][2];
    if tr > 1.0 {
        return None; // identity: no defined axis
    }
    // R + I = 2 axis axis^T; take its largest column.
    let s: Mat3 = [
        [r[0][0] + 1.0, r[0][1], r[0][2]],
        [r[1][0], r[1][1] + 1.0, r[1][2]],
        [r[2][0], r[2][1], r[2][2] + 1.0],
    ];
    let cols: [Vec3; 3] = [
        [s[0][0], s[1][0], s[2][0]],
        [s[0][1], s[1][1], s[2][1]],
        [s[0][2], s[1][2], s[2][2]],
    ];
    let best = cols.iter().copied().max_by(|a, b| {
        norm(*a)
            .partial_cmp(&norm(*b))
            .unwrap_or(std::cmp::Ordering::Equal)
    })?;
    normalized(best, 1e-12)
}

/// Kabsch fit: the rotation `r` and translation `t` minimising
/// `sum |src_i @ r^T + t - dst_i|^2`.
///
/// Python: `model/helixfit.py::rigid_align`. Reflection-free — the determinant is
/// corrected — so `r` is a proper rotation. Returned in the same convention as
/// Python: apply as `x @ r.T + t`.
#[must_use]
pub fn rigid_align(src: &[Vec3], dst: &[Vec3]) -> (Mat3, Vec3) {
    let cs = mean(src);
    let cd = mean(dst);
    // H = (src - cs)^T (dst - cd)
    let mut h = [[0.0; 3]; 3];
    for (s, d) in src.iter().zip(dst.iter()) {
        let a = crate::geom::sub(*s, cs);
        let b = crate::geom::sub(*d, cd);
        for i in 0..3 {
            for j in 0..3 {
                h[i][j] += a[i] * b[j];
            }
        }
    }
    // R = Vt^T diag(1, 1, d) U^T. Right singular vectors of H give Vt; the left
    // ones follow from U = H V Sigma^-1, which is well conditioned here because
    // a rank-deficient H means a degenerate point set the caller must not pass.
    let hrows: [Vec3; 3] = [h[0], h[1], h[2]];
    let (vt_of_h, _) = svd_right(&hrows); // right singular vectors of H
                                          // U's columns: u_k = H v_k / sigma_k, computed from H directly.
    let mut u = [[0.0; 3]; 3]; // u[i][k]
    for k in 0..3 {
        let hv = mat_vec(&h, vt_of_h[k]);
        let n = norm(hv);
        let col = if n > 1e-300 {
            scale(hv, 1.0 / n)
        } else {
            [0.0; 3]
        };
        for i in 0..3 {
            u[i][k] = col[i];
        }
    }
    // If a singular value vanished the corresponding U column is zero; fill it
    // with the cross product of the other two so U stays orthonormal.
    for k in 0..3 {
        let col = [u[0][k], u[1][k], u[2][k]];
        if norm(col) < 0.5 {
            let (a, b) = ((k + 1) % 3, (k + 2) % 3);
            let ca = [u[0][a], u[1][a], u[2][a]];
            let cb = [u[0][b], u[1][b], u[2][b]];
            let f = normalized(cross(ca, cb), 1e-12).unwrap_or([0.0, 0.0, 1.0]);
            for i in 0..3 {
                u[i][k] = f[i];
            }
        }
    }
    // V as a matrix with v_k in column k.
    let mut vmat = [[0.0; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            vmat[i][k] = vt_of_h[k][i];
        }
    }
    let ut = transpose(&u);
    let mut r = matmul(&vmat, &ut);
    if det(&r) < 0.0 {
        // Flip the last singular direction: V diag(1,1,-1) U^T.
        let mut vflip = vmat;
        for i in 0..3 {
            vflip[i][2] = -vflip[i][2];
        }
        r = matmul(&vflip, &ut);
    }
    let t = crate::geom::sub(cd, mat_vec(&r, cs));
    (r, t)
}

/// Rotation matrix taking unit vector `a` onto unit vector `b`.
///
/// Python: `model/bending.py::_rot_a_to_b`, including its antiparallel branch
/// (`-I + 2 v v^T` about an axis orthogonal to `a`).
#[must_use]
pub fn rot_a_to_b(a: Vec3, b: Vec3) -> Mat3 {
    let a = normalized(a, 0.0).unwrap_or([0.0, 0.0, 1.0]);
    let b = normalized(b, 0.0).unwrap_or([0.0, 0.0, 1.0]);
    let v = cross(a, b);
    let c = dot(a, b);
    if norm(v) < 1e-12 {
        if c > 0.0 {
            return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        }
        let t = if a[0].abs() > 0.9 {
            [0.0, 1.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let v = normalized(cross(a, t), 0.0).unwrap_or([0.0, 1.0, 0.0]);
        let mut o = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                o[i][j] = 2.0 * v[i] * v[j] - if i == j { 1.0 } else { 0.0 };
            }
        }
        return o;
    }
    let vx: Mat3 = [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]];
    let vx2 = matmul(&vx, &vx);
    let f = 1.0 / (1.0 + c);
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = if i == j { 1.0 } else { 0.0 } + vx[i][j] + vx2[i][j] * f;
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn svd_recovers_a_known_principal_direction() {
        // Points strung along +x with small y, z scatter: the leading right
        // singular vector must be +/- x.
        let rows: Vec<Vec3> = (0..20)
            .map(|k| [k as f64, 0.01 * (k % 3) as f64, -0.02 * (k % 5) as f64])
            .collect();
        let (vt, sig) = svd_right_centred(&rows);
        assert!(sig[0] > sig[1] && sig[1] >= sig[2]);
        assert!(
            vt[0][0].abs() > 0.999,
            "leading direction is x, got {:?}",
            vt[0]
        );
    }

    #[test]
    fn svd_smallest_vector_is_the_null_direction_of_a_planar_set() {
        // Rows spanning only the x-y plane: the smallest singular vector is z.
        let rows: [Vec3; 4] = [
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [3.0, -1.0, 0.0],
            [-2.0, 0.5, 0.0],
        ];
        let (vt, sig) = svd_right(&rows);
        assert!(
            sig[2] < 1e-14,
            "planar set has a zero singular value, got {}",
            sig[2]
        );
        assert!(
            vt[2][2].abs() > 0.999,
            "null direction is z, got {:?}",
            vt[2]
        );
    }

    #[test]
    fn svd_of_two_rows_gives_their_exact_cross_product_direction() {
        // The `_exact_axis` case: two second differences, so the smallest right
        // singular vector is the unique null direction cross(e0, e1).
        let e: [Vec3; 2] = [[1.0, 2.0, 3.0], [-2.0, 0.5, 1.0]];
        let (vt, _) = svd_right(&e);
        let want = normalized(cross(e[0], e[1]), 0.0).unwrap();
        let got = vt[2];
        let al = if dot(got, want) < 0.0 {
            scale(got, -1.0)
        } else {
            got
        };
        for k in 0..3 {
            assert!((al[k] - want[k]).abs() < 1e-14, "{al:?} vs {want:?}");
        }
    }

    #[test]
    fn rotation_axis_recovers_the_generator_of_a_z_rotation() {
        let t = 0.4_f64;
        let r: Mat3 = [
            [t.cos(), -t.sin(), 0.0],
            [t.sin(), t.cos(), 0.0],
            [0.0, 0.0, 1.0],
        ];
        let ax = rotation_axis(&r).unwrap();
        assert!(ax[2].abs() > 0.999999, "axis is z, got {ax:?}");
    }

    #[test]
    fn rotation_axis_handles_the_half_turn_where_the_skew_part_vanishes() {
        // A pi rotation about x: skew part is exactly zero, so the fallback runs.
        let r: Mat3 = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
        let ax = rotation_axis(&r).unwrap();
        assert!(ax[0].abs() > 0.999999, "axis is x, got {ax:?}");
        assert!(rotation_axis(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]).is_none());
    }

    #[test]
    fn rigid_align_recovers_an_applied_rotation_and_translation() {
        let src: Vec<Vec3> = (0..12)
            .map(|k| {
                let a = 0.31 * k as f64;
                [a.cos(), a.sin(), 0.28 * k as f64]
            })
            .collect();
        let rr = rot_a_to_b([0.0, 0.0, 1.0], normalized([0.3, -0.7, 0.6], 0.0).unwrap());
        let tt = [1.5, -2.0, 0.25];
        // dst = src @ rr.T + tt
        let dst: Vec<Vec3> = src.iter().map(|s| add(mat_vec(&rr, *s), tt)).collect();
        let (r, t) = rigid_align(&src, &dst);
        assert!(
            (det(&r) - 1.0).abs() < 1e-12,
            "proper rotation, det = {}",
            det(&r)
        );
        for (s, d) in src.iter().zip(dst.iter()) {
            let got = add(mat_vec(&r, *s), t);
            for k in 0..3 {
                assert!((got[k] - d[k]).abs() < 1e-11, "{got:?} vs {d:?}");
            }
        }
    }

    #[test]
    fn rigid_align_refuses_to_produce_a_reflection() {
        // A mirrored point set: the best proper rotation is not the mirror, and
        // the determinant must still be +1.
        let src: [Vec3; 4] = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let dst: [Vec3; 4] = [
            [0.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let (r, _) = rigid_align(&src, &dst);
        assert!(det(&r) > 0.0, "det = {}", det(&r));
    }
}
