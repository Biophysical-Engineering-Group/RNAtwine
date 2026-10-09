//! Cyclic symmetry for an assembly of identical copies (`assembly_symmetric`): the solve's
//! variables are copy 0's coordinates, and copy `k` is copy 0 turned `k` times about one axis.
//!
//! Copies are contiguous equal-length index ranges, copy `k` from `k * copy_nt`. Only the turn
//! between neighbouring copies is imposed; copy 0's place and orientation relative to the
//! axis are its own coordinates. Proper rotations only: a reflection would invert the strand.
//!
//! Long-form notes: docs/assembly.md

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{add, mat_vec, mean, normalized, rigid_align, scale, vec_mat, Mat3};

/// An exact cyclic arrangement: copy `k` is copy 0 under [`Self::turn`]`(k)` about the axis.
#[derive(Debug, Clone, PartialEq)]
pub struct CyclicSymmetry {
    pub copies: usize,
    pub copy_nt: usize,
    /// A point on the axis, nm.
    pub origin: Vec3,
    /// Unit axis, oriented so the turn from copy `k` to copy `k + 1` is positive about it.
    pub axis: Vec3,
    /// How many `360 / copies` sectors copy `k + 1` lies from copy `k`: 1 for a ring in order,
    /// another number prime to `copies` for one labelled out of order (a pentagram walk).
    pub sectors: usize,
    /// `rot[k]`: copy 0 to copy `k`, built directly from its angle rather than by powers.
    rot: Vec<Mat3>,
}

/// Largest [`CyclicSymmetry::gradient_asymmetry`] read as copies modelled alike: rounding
/// gives about 1e-10 on assemblies of 1,000-1,500 nt, a term that treats copies differently
/// gives 0.4-1.
pub const ALIKE_TOL: f64 = 1e-6;

/// What [`CyclicSymmetry::fit`] found at the start, for the report.
#[derive(Debug, Clone, PartialEq)]
pub struct SymmetryReport {
    pub copies: usize,
    /// Turn from copy `k` to copy `k + 1`, degrees.
    pub turn_deg: f64,
    pub axis: Vec3,
    pub origin: Vec3,
    /// RMS distance of the start from its nearest exact arrangement, nm: how far the start
    /// was moved before the first solve.
    pub start_offset_nm: f64,
    /// [`CyclicSymmetry::gradient_asymmetry`] at the symmetric start: zero to rounding when
    /// every copy is modelled alike, so the constrained minimum is a stationary point of the
    /// whole assembly too.
    pub gradient_asymmetry: f64,
    /// Why the copies are not modelled alike, when the fold knows; `None` when they are, or
    /// when the cause is not one it recognises.
    pub cause: Option<String>,
    /// After the reduced pre-solves, which move each copy's bodies on their own: the copy whose
    /// own ring the fold continued from, and how far the pre-solves' result was from the ring,
    /// nm rms. `None` when no pre-solve ran.
    pub presolve_copy: Option<(usize, f64)>,
}

impl SymmetryReport {
    /// Whether the copies are modelled alike ([`ALIKE_TOL`]): if not, the symmetric minimum
    /// is a constrained one and not a minimum of the whole assembly.
    #[must_use]
    pub fn alike(&self) -> bool {
        self.gradient_asymmetry <= ALIKE_TOL
    }
}

impl CyclicSymmetry {
    /// The exact arrangement nearest `pos`: the turn from one stacked rigid fit of every copy
    /// onto its successor, rounded to a whole number of sectors; the axis point by least
    /// squares under that exact turn. Any rise along the axis is dropped.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for fewer than two copies, a site count that is not
    /// `copies * copy_nt`, copies that coincide, or a turn that does not visit every copy.
    pub fn fit(pos: &Positions, copies: usize, copy_nt: usize) -> Result<Self> {
        if copies < 2 || copy_nt < 3 {
            return Err(Error::Inconsistent(format!(
                "a cyclic arrangement needs two or more copies of three or more sites; got \
                 {copies} of {copy_nt}"
            )));
        }
        if pos.len() != copies * copy_nt {
            return Err(Error::Inconsistent(format!(
                "{} site(s) are not {copies} copies of {copy_nt}",
                pos.len()
            )));
        }
        let n = copies * copy_nt;
        let src: Vec<Vec3> = pos.rows().collect();
        let dst: Vec<Vec3> = (0..n).map(|i| pos.row((i + copy_nt) % n)).collect();
        let (r, _) = rigid_align(&src, &dst);
        let cos = ((r[0][0] + r[1][1] + r[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0);
        let phi = cos.acos();
        let axis = axis_of(&r, phi).ok_or_else(|| {
            Error::Inconsistent(
                "the copies coincide: no turn takes one onto the next, so there is no axis"
                    .to_string(),
            )
        })?;
        let sectors = (phi * copies as f64 / std::f64::consts::TAU).round() as usize;
        if sectors == 0 || gcd(sectors, copies) != 1 {
            return Err(Error::Inconsistent(format!(
                "copy k + 1 lies {:.1} deg from copy k, {sectors} of {copies} sectors: that turn \
                 does not visit every copy",
                phi.to_degrees()
            )));
        }
        let theta = std::f64::consts::TAU * sectors as f64 / copies as f64;
        let rot: Vec<Mat3> = (0..copies).map(|k| rodrigues(axis, theta * k as f64)).collect();
        // (I - R) o = d has no component along the axis; the axis term pins o's own.
        let r1 = rot[1];
        let d = mean(&(0..n).map(|i| sub(dst[i], mat_vec(&r1, src[i]))).collect::<Vec<_>>());
        let d_perp = sub(d, scale(axis, dot(d, axis)));
        let c = mean(&src);
        let mut a = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let eye = if i == j { 1.0 } else { 0.0 };
                a[i][j] = eye - r1[i][j] + axis[i] * axis[j];
            }
        }
        let origin = solve3(&a, add(d_perp, scale(axis, dot(c, axis)))).ok_or_else(|| {
            Error::Inconsistent("the axis point is undetermined for this turn".to_string())
        })?;
        Ok(Self { copies, copy_nt, origin, axis, sectors, rot })
    }

    /// Turn from copy `k` to copy `k + 1`, degrees.
    #[must_use]
    pub fn turn_deg(&self) -> f64 {
        360.0 * self.sectors as f64 / self.copies as f64
    }

    /// The rotation taking copy 0 to copy `k`.
    #[must_use]
    pub fn turn(&self, k: usize) -> &Mat3 {
        &self.rot[k % self.copies]
    }

    /// Copy 0's rows, flat: the solve's variables.
    #[must_use]
    pub fn copy0(&self, pos: &Positions) -> Vec<f64> {
        pos.as_slice()[..self.copy_nt * 3].to_vec()
    }

    /// Every copy from copy 0's flat coordinates `x`, written into `out`.
    pub fn expand(&self, x: &[f64], out: &mut Positions) {
        let l = self.copy_nt;
        for i in 0..l {
            let v = sub([x[i * 3], x[i * 3 + 1], x[i * 3 + 2]], self.origin);
            out.set_row(i, add(v, self.origin));
            for k in 1..self.copies {
                out.set_row(k * l + i, add(mat_vec(&self.rot[k], v), self.origin));
            }
        }
    }

    /// The gradient with respect to copy 0's coordinates from the whole assembly's: each
    /// copy's rows turned back into copy 0's frame and summed. The transpose of
    /// [`Self::expand`]'s Jacobian, so the minimiser descends the energy of the expansion.
    pub fn fold(&self, grad: &[f64], g: &mut [f64]) {
        let l = self.copy_nt;
        for i in 0..l {
            let mut s = [grad[i * 3], grad[i * 3 + 1], grad[i * 3 + 2]];
            for k in 1..self.copies {
                let o = (k * l + i) * 3;
                s = add(s, vec_mat([grad[o], grad[o + 1], grad[o + 2]], &self.rot[k]));
            }
            g[i * 3..i * 3 + 3].copy_from_slice(&s);
        }
    }

    /// The exact arrangement nearest `pos` about this axis. Copy 0's shape is the mean of every
    /// copy rigidly superposed on copy 0, so no copy's internal geometry is averaged with
    /// another copy's at a different orientation; it is posed by a rigid fit onto the mean of
    /// every copy turned back onto copy 0's place. On an arrangement already near the ring
    /// the two means agree; on one far from it (a placement walk's helix) the shape survives.
    #[must_use]
    pub fn symmetrize(&self, pos: &Positions) -> Positions {
        let l = self.copy_nt;
        let rows = |k: usize| -> Vec<Vec3> { (0..l).map(|i| pos.row(k * l + i)).collect() };
        let c0 = rows(0);
        let mut shape = vec![[0.0; 3]; l];
        let mut place = vec![[0.0; 3]; l];
        for k in 0..self.copies {
            let ck = rows(k);
            let (r, t) = rigid_align(&ck, &c0);
            for i in 0..l {
                shape[i] = add(shape[i], add(mat_vec(&r, ck[i]), t));
                place[i] = add(place[i], vec_mat(sub(ck[i], self.origin), &self.rot[k]));
            }
        }
        let w = 1.0 / self.copies as f64;
        let shape: Vec<Vec3> = shape.iter().map(|&v| scale(v, w)).collect();
        let place: Vec<Vec3> = place.iter().map(|&v| add(scale(v, w), self.origin)).collect();
        let (r, t) = rigid_align(&shape, &place);
        let mut x = vec![0.0; l * 3];
        for i in 0..l {
            x[i * 3..i * 3 + 3].copy_from_slice(&add(mat_vec(&r, shape[i]), t));
        }
        let mut out = pos.clone();
        self.expand(&x, &mut out);
        out
    }

    /// The exact ring made of copy `j`: copy `j` turned back onto copy 0's place, then every
    /// copy its image. Keeps one copy's shape and pose whole, where [`Self::symmetrize`] means
    /// over copies.
    #[must_use]
    pub fn ring_of_copy(&self, pos: &Positions, j: usize) -> Positions {
        let l = self.copy_nt;
        let j = j % self.copies;
        let mut x = vec![0.0; l * 3];
        for i in 0..l {
            let p = add(vec_mat(sub(pos.row(j * l + i), self.origin), &self.rot[j]), self.origin);
            x[i * 3..i * 3 + 3].copy_from_slice(&p);
        }
        let mut out = pos.clone();
        self.expand(&x, &mut out);
        out
    }

    /// RMS distance of `pos` from [`Self::symmetrize`]`(pos)`, nm.
    #[must_use]
    pub fn rms_offset(&self, pos: &Positions) -> f64 {
        let s = self.symmetrize(pos);
        let sq: f64 = pos.rows().zip(s.rows()).map(|(a, b)| norm(sub(a, b)).powi(2)).sum();
        (sq / pos.len().max(1) as f64).sqrt()
    }

    /// Largest departure of a copy's gradient from copy 0's turned onto it, over the largest
    /// gradient component. Zero to rounding when the energy treats every copy alike.
    #[must_use]
    pub fn gradient_asymmetry(&self, grad: &[f64]) -> f64 {
        let l = self.copy_nt;
        let big = grad.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        if big == 0.0 {
            return 0.0;
        }
        let mut worst = 0.0_f64;
        for i in 0..l {
            let g0 = [grad[i * 3], grad[i * 3 + 1], grad[i * 3 + 2]];
            for k in 1..self.copies {
                let o = (k * l + i) * 3;
                let d = sub([grad[o], grad[o + 1], grad[o + 2]], mat_vec(&self.rot[k], g0));
                worst = worst.max(d[0].abs().max(d[1].abs()).max(d[2].abs()));
            }
        }
        worst / big
    }

    /// The ring brought together with every copy rigid: copy 0 is turned and moved as one
    /// body, every other copy following by the ring's turn, to the minimum of `energy` over
    /// those six numbers alone. Nothing inside a copy moves, so the joins close by moving whole
    /// copies, as copies that meet in solution do, rather than by pulling out the joined arms;
    /// where it stops does not depend on how far apart the copies started, once they start
    /// apart. `energy(pos)` returns the energy and its flat `3N` gradient over the whole
    /// assembly. Under `turn = false` copy 0 only moves, keeping the orientation it starts in.
    pub fn approach<F>(
        &self,
        start: &Positions,
        mut energy: F,
        opt: &crate::solve::lbfgs::Options,
        turn: bool,
    ) -> (Positions, ApproachReport)
    where
        F: FnMut(&Positions) -> (f64, Vec<f64>),
    {
        let l = self.copy_nt;
        let rows: Vec<Vec3> = (0..l).map(|i| start.row(i)).collect();
        let c = mean(&rows);
        let v: Vec<Vec3> = rows.iter().map(|&p| sub(p, c)).collect();
        let mut pos = start.clone();
        let mut x = vec![0.0; l * 3];
        let mut g0 = vec![0.0; l * 3];
        // The minimiser's variables: three of turn then three of move, or the move alone.
        let full = |q: &[f64]| -> [f64; 6] {
            if turn {
                [q[0], q[1], q[2], q[3], q[4], q[5]]
            } else {
                [0.0, 0.0, 0.0, q[0], q[1], q[2]]
            }
        };
        let pose = |q: &[f64], pos: &mut Positions, x: &mut [f64]| -> Mat3 {
            let q = full(q);
            let w = [q[0], q[1], q[2]];
            let th = norm(w);
            let r = if th > 1e-12 { rodrigues(scale(w, 1.0 / th), th) } else { IDENTITY };
            for i in 0..l {
                let p = add(add(mat_vec(&r, v[i]), c), [q[3], q[4], q[5]]);
                x[i * 3..i * 3 + 3].copy_from_slice(&p);
            }
            self.expand(x, pos);
            r
        };
        let e0 = energy(start).0;
        let res = crate::solve::lbfgs::minimize(
            |q, g| {
                let r = pose(q, &mut pos, &mut x);
                let (e, grad) = energy(&pos);
                self.fold(&grad, &mut g0);
                let (mut gw, mut gt) = ([0.0; 3], [0.0; 3]);
                for i in 0..l {
                    let gi = [g0[i * 3], g0[i * 3 + 1], g0[i * 3 + 2]];
                    gt = add(gt, gi);
                    gw = add(gw, crate::linalg::cross(mat_vec(&r, v[i]), gi));
                }
                // dE/dw = J_l(w)^T sum (R v_i) x g_i: a turn dw of the exponential coordinates
                // turns the copy by J_l(w) dw on the left.
                if turn {
                    let gw = vec_mat(gw, &left_jacobian([q[0], q[1], q[2]]));
                    g[..3].copy_from_slice(&gw);
                    g[3..].copy_from_slice(&gt);
                } else {
                    g.copy_from_slice(&gt);
                }
                e
            },
            &vec![0.0; if turn { 6 } else { 3 }],
            opt,
        );
        let q = full(&res.x);
        let r = pose(&res.x, &mut pos, &mut x);
        let turned = ((r[0][0] + r[1][1] + r[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0).acos();
        let report = ApproachReport {
            energy_before: e0,
            energy_after: res.fun,
            moved_nm: norm([q[3], q[4], q[5]]),
            turned_deg: turned.to_degrees(),
            n_iter: res.n_iter,
            exit: res.exit.message().to_string(),
        };
        (pos, report)
    }
}

/// What [`CyclicSymmetry::approach`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct ApproachReport {
    pub energy_before: f64,
    pub energy_after: f64,
    /// How far copy 0's centroid moved, nm.
    pub moved_nm: f64,
    /// How far copy 0 turned, degrees.
    pub turned_deg: f64,
    pub n_iter: usize,
    pub exit: String,
}

const IDENTITY: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// The left Jacobian of the rotation group at `w`: `exp([w + dw]x) = exp([J dw]x) exp([w]x)`
/// to first order.
fn left_jacobian(w: Vec3) -> Mat3 {
    let th = norm(w);
    let k = [[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]];
    let (a, b) = if th < 1e-6 {
        (0.5, 1.0 / 6.0)
    } else {
        ((1.0 - th.cos()) / (th * th), (th - th.sin()) / (th * th * th))
    };
    let mut j = IDENTITY;
    for (r, row) in j.iter_mut().enumerate() {
        for (s, cell) in row.iter_mut().enumerate() {
            let k2: f64 = (0..3).map(|m| k[r][m] * k[m][s]).sum();
            *cell += a * k[r][s] + b * k2;
        }
    }
    j
}

/// Rotation by `theta` radians about unit `u` (Rodrigues).
#[must_use]
pub fn rodrigues(u: Vec3, theta: f64) -> Mat3 {
    let (s, c) = theta.sin_cos();
    let t = 1.0 - c;
    [
        [c + t * u[0] * u[0], t * u[0] * u[1] - s * u[2], t * u[0] * u[2] + s * u[1]],
        [t * u[1] * u[0] + s * u[2], c + t * u[1] * u[1], t * u[1] * u[2] - s * u[0]],
        [t * u[2] * u[0] - s * u[1], t * u[2] * u[1] + s * u[0], c + t * u[2] * u[2]],
    ]
}

/// The screw of the rigid motion `x -> r x + t`: its turn (radians, in `(0, pi]`), unit axis
/// (the turn positive about it), rise along the axis (nm) and the axis point nearest the
/// origin. `None` for a motion with no turn.
#[must_use]
pub fn screw_of(r: &Mat3, t: Vec3) -> Option<(f64, Vec3, f64, Vec3)> {
    let phi = (0.5 * (r[0][0] + r[1][1] + r[2][2] - 1.0)).clamp(-1.0, 1.0).acos();
    let u = axis_of(r, phi)?;
    let rise = dot(u, t);
    let across = sub(t, scale(u, rise));
    // (1 - r + u u^T) c = across: r fixes u, so the solution has no part along u.
    let mut a = [[0.0; 3]; 3];
    for (i, row) in a.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = if i == j { 1.0 } else { 0.0 } - r[i][j] + u[i] * u[j];
        }
    }
    Some((phi, u, rise, solve3(&a, across)?))
}

/// Unit axis of rotation `r` by `phi` radians, oriented so the turn is positive about it.
/// Near a half turn the antisymmetric part vanishes, so the axis comes from the symmetric
/// part `(1 - cos phi) u u^T` there and only its sign from the antisymmetric. `None` for no turn.
fn axis_of(r: &Mat3, phi: f64) -> Option<Vec3> {
    if phi < 1e-6 {
        return None;
    }
    let skew = [r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1]];
    if phi < 0.75 * std::f64::consts::PI {
        return normalized(skew, 1e-12);
    }
    let c = phi.cos();
    let cols: Vec<Vec3> = (0..3)
        .map(|j| {
            let mut v = [0.0; 3];
            for (i, vi) in v.iter_mut().enumerate() {
                *vi = 0.5 * (r[i][j] + r[j][i]) - if i == j { c } else { 0.0 };
            }
            v
        })
        .collect();
    let best = cols.into_iter().max_by(|a, b| norm(*a).total_cmp(&norm(*b)))?;
    let u = normalized(best, 1e-12)?;
    Some(if dot(u, skew) < 0.0 { scale(u, -1.0) } else { u })
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// `a x = b` by Cramer's rule; `None` for a singular `a`.
fn solve3(a: &Mat3, b: Vec3) -> Option<Vec3> {
    let d = crate::linalg::det(a);
    if d.abs() < 1e-12 {
        return None;
    }
    let mut x = [0.0; 3];
    for (c, xc) in x.iter_mut().enumerate() {
        let mut m = *a;
        for r in 0..3 {
            m[r][c] = b[r];
        }
        *xc = crate::linalg::det(&m) / d;
    }
    Some(x)
}

#[cfg(test)]
#[path = "../tests/solve_symmetry.rs"]
mod tests;
