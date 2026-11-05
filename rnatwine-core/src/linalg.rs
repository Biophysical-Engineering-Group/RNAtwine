//! Small dense linear algebra for `(N, 3)` matrices and `3x3` rotations.

use crate::geom::{dot, norm, Vec3};

/// Cross product.
#[must_use]
pub fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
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

/// Mean of a set of rows.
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

/// Rows [`svd_right`] holds on the stack; a taller matrix goes to the heap (same arithmetic).
const SVD_STACK_ROWS: usize = 64;

/// Right singular vectors of an `(m, 3)` matrix — the rows of `Vt`.
///
/// Returns `(vt_rows, sigma)` in descending order of `sigma`; sign of each vector
/// is arbitrary, callers must resolve it explicitly.
#[must_use]
pub fn svd_right(rows: &[Vec3]) -> ([Vec3; 3], [f64; 3]) {
    // Columns of A, as three m-vectors held transposed for cache-friendly dots: on the stack
    // up to SVD_STACK_ROWS rows (every per-evaluation caller), else on the heap.
    let m = rows.len();
    let mut stack = [[0.0; SVD_STACK_ROWS]; 3];
    let mut heap: [Vec<f64>; 3];
    let a: [&mut [f64]; 3] = if m <= SVD_STACK_ROWS {
        let [x, y, z] = &mut stack;
        [&mut x[..m], &mut y[..m], &mut z[..m]]
    } else {
        heap = [vec![0.0; m], vec![0.0; m], vec![0.0; m]];
        let [x, y, z] = &mut heap;
        [x.as_mut_slice(), y.as_mut_slice(), z.as_mut_slice()]
    };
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

    // 30 sweeps is far past convergence for a 3-column matrix; the loop exits
    // on the off-diagonal test, so this bound only guards against non-termination.
    for _ in 0..30 {
        let mut off: f64 = 0.0;
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let app = col_dot(a[p], a[p]);
            let aqq = col_dot(a[q], a[q]);
            let apq = col_dot(a[p], a[q]);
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

    let mut sig = [0usize, 1, 2].map(|k| col_dot(a[k], a[k]).max(0.0).sqrt());
    // Descending singular values.
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| sig[j].partial_cmp(&sig[i]).unwrap_or(std::cmp::Ordering::Equal));
    let vt = order.map(|k| [v[0][k], v[1][k], v[2][k]]);
    sig = order.map(|k| sig[k]);
    (vt, sig)
}

/// [`svd_right`] of a tall `(m, 3)` matrix through its QR factor: Householder reflections take
/// `A` to `Q R` with `R` 3x3 upper triangular, and `R` has `A`'s singular values and right
/// singular vectors (`A^T A = R^T R`), so the Jacobi sweeps run on three rows instead of `m`.
/// Householder QR is backward stable; the result agrees with [`svd_right`] on `A` to rounding
/// (singular values to a few ulps of the largest; vectors up to sign, which is arbitrary in both).
#[must_use]
pub fn svd_right_tall(rows: &[Vec3]) -> ([Vec3; 3], [f64; 3]) {
    let m = rows.len();
    if m <= 3 {
        return svd_right(rows);
    }
    let mut stack = [[0.0; 3]; SVD_STACK_ROWS];
    let mut heap: Vec<Vec3>;
    let a: &mut [Vec3] = if m <= SVD_STACK_ROWS {
        &mut stack[..m]
    } else {
        heap = rows.to_vec();
        &mut heap
    };
    if m <= SVD_STACK_ROWS {
        a.copy_from_slice(rows);
    }
    for k in 0..3 {
        // The reflection taking column k's entries k.. onto a multiple of e_k.
        let xx: f64 = a[k..].iter().map(|r| r[k] * r[k]).sum();
        let nx = xx.sqrt();
        if nx == 0.0 {
            continue;
        }
        let alpha = if a[k][k] > 0.0 { -nx } else { nx };
        // v = x - alpha e_k, |v|^2 = 2 (|x|^2 - alpha x_k).
        let vk = a[k][k] - alpha;
        let vv = 2.0 * (xx - alpha * a[k][k]);
        if vv == 0.0 {
            continue;
        }
        for j in k + 1..3 {
            let vtaj = vk * a[k][j] + a[k + 1..].iter().map(|r| r[k] * r[j]).sum::<f64>();
            let f = 2.0 * vtaj / vv;
            a[k][j] -= f * vk;
            for r in a[k + 1..].iter_mut() {
                r[j] -= f * r[k];
            }
        }
        a[k][k] = alpha;
        for r in a[k + 1..].iter_mut() {
            r[k] = 0.0;
        }
    }
    svd_right(&a[..3])
}

/// `svd_right` on rows already centered by the caller.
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
/// Returns `None` near `theta = 0` (axis undefined); sign is arbitrary, callers
/// must resolve it themselves.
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
    let cols: [Vec3; 3] =
        [[s[0][0], s[1][0], s[2][0]], [s[0][1], s[1][1], s[2][1]], [s[0][2], s[1][2], s[2][2]]];
    let best = cols
        .iter()
        .copied()
        .max_by(|a, b| norm(*a).partial_cmp(&norm(*b)).unwrap_or(std::cmp::Ordering::Equal))?;
    normalized(best, 1e-12)
}

/// A singular value of [`rigid_align`]'s cross-covariance below this fraction of the largest
/// is roundoff, not a direction of the fit: three points always give one, a plane or a line of
/// points more.
pub const RIGID_ALIGN_RANK_TOL: f64 = 1e-12;

/// Kabsch fit: the rotation `r` and translation `t` minimizing
/// `sum |src_i @ r^T + t - dst_i|^2`. Reflection-free (determinant corrected),
/// so `r` is a proper rotation. Apply as `x @ r.T + t`.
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
    // R = Vt^T diag(1, 1, d) U^T. U's columns follow from U = H V Sigma^-1, which
    // is well conditioned unless H is rank-deficient (a degenerate point set).
    let hrows: [Vec3; 3] = [h[0], h[1], h[2]];
    let (vt_of_h, _) = svd_right(&hrows);
    // U's columns: u_k = H v_k / sigma_k, computed from H directly. A sigma_k at roundoff
    // relative to the largest (three points, a plane, a line) leaves H v_k pointing anywhere:
    // that column is dropped and rebuilt below, as an exactly vanished one is.
    let hv: [Vec3; 3] = [0, 1, 2].map(|k| mat_vec(&h, vt_of_h[k]));
    let n_max = hv.iter().map(|&v| norm(v)).fold(0.0_f64, f64::max);
    let mut u = [[0.0; 3]; 3];
    for (k, &v) in hv.iter().enumerate() {
        let n = norm(v);
        let col = if n > 1e-300 && n > RIGID_ALIGN_RANK_TOL * n_max {
            scale(v, 1.0 / n)
        } else {
            [0.0; 3]
        };
        for i in 0..3 {
            u[i][k] = col[i];
        }
    }
    // If a singular value vanished the corresponding U column is zero; fill it
    // with the cross product of the other two so U stays orthonormal.
    let mut filled = false;
    for k in 0..3 {
        let col = [u[0][k], u[1][k], u[2][k]];
        if norm(col) < 0.5 {
            filled = true;
            let (a, b) = ((k + 1) % 3, (k + 2) % 3);
            let ca = [u[0][a], u[1][a], u[2][a]];
            let cb = [u[0][b], u[1][b], u[2][b]];
            let f = normalized(cross(ca, cb), 1e-12).unwrap_or([0.0, 0.0, 1.0]);
            for i in 0..3 {
                u[i][k] = f[i];
            }
        }
    }
    // `H` from fewer than four point pairs is rank-deficient. A fill from a column that is
    // itself a fill (points on a line) need not be perpendicular to the first, and two
    // columns that came back parallel leave `U` singular; either way the result would not
    // be a rotation. The repair runs only when a column was filled or `U` is singular, so a
    // full-rank fit takes the same arithmetic it always did.
    if filled || det(&u).abs() < 0.5 {
        u = orthonormalise(&u);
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

/// [`rigid_align`] of `src` onto `dst`, and the rms distance between `src` so moved and `dst`
/// (in the inputs' units; NaN for empty sets).
#[must_use]
pub fn rigid_fit(src: &[Vec3], dst: &[Vec3]) -> (Mat3, Vec3, f64) {
    let (r, t) = rigid_align(src, dst);
    let ss: f64 = src
        .iter()
        .zip(dst)
        .map(|(s, d)| {
            let e = crate::geom::sub(add(mat_vec(&r, *s), t), *d);
            dot(e, e)
        })
        .sum();
    (r, t, (ss / src.len() as f64).sqrt())
}

/// `src` moved onto `dst` by [`rigid_align`].
#[must_use]
pub fn align_onto(src: &[Vec3], dst: &[Vec3]) -> Vec<Vec3> {
    let (r, t) = rigid_align(src, dst);
    src.iter().map(|&s| add(mat_vec(&r, s), t)).collect()
}

/// The nearest orthonormal frame to a matrix's columns, by Gram-Schmidt.
///
/// A column that collapses against the ones before it is replaced by a direction
/// perpendicular to them, so the result is orthonormal whatever came in. The axis
/// chosen there is arbitrary, which is what a rank-deficient fit leaves undetermined.
#[must_use]
pub fn orthonormalise(m: &Mat3) -> Mat3 {
    let mut cols: [Vec3; 3] = [[0.0; 3]; 3];
    for k in 0..3 {
        let mut c = [m[0][k], m[1][k], m[2][k]];
        for prev in cols.iter().take(k) {
            let d = dot(c, *prev);
            c = crate::geom::sub(c, scale(*prev, d));
        }
        cols[k] = normalized(c, 1e-9).unwrap_or_else(|| {
            let trial = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            let mut best = [0.0; 3];
            let mut best_n = 0.0;
            for t in trial {
                let mut v = t;
                for prev in cols.iter().take(k) {
                    v = crate::geom::sub(v, scale(*prev, dot(v, *prev)));
                }
                if norm(v) > best_n {
                    best_n = norm(v);
                    best = v;
                }
            }
            normalized(best, 1e-12).unwrap_or([0.0, 0.0, 1.0])
        });
    }
    let mut out = [[0.0; 3]; 3];
    for (i, row) in out.iter_mut().enumerate() {
        for (k, v) in row.iter_mut().enumerate() {
            *v = cols[k][i];
        }
    }
    out
}

/// Rotation matrix taking unit vector `a` onto unit vector `b`.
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
        let t = if a[0].abs() > 0.9 { [0.0, 1.0, 0.0] } else { [1.0, 0.0, 0.0] };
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
#[path = "tests/linalg.rs"]
mod tests;
