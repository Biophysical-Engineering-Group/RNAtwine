//! The **density term**: a cryo-EM map as a smooth potential on the nucleotide sites, for
//! relaxing a model into a map (`rnatwine relax --map`). Off unless a map is given: the slot
//! is empty and every other result is unchanged.
//!
//! `E = -w sum_i y(A x_i + b) + kappa sum_{i<j} f(|x_i - x_j|)`, less its value at the start,
//! with
//!
//! - `y` the map less its solvent level, blurred by one nucleotide's density at the map's
//!   resolution ([`gaussian_blur`]) and interpolated by a cubic B-spline ([`SplineGrid`]), so the
//!   energy is C2 and Newton steps on it stay stable; zero three grid steps beyond the grid;
//! - `A x + b` the model's rigid placement in the map, a proper rotation or, for a map whose
//!   hand is the mirror of the RNA's, an improper one;
//! - `f(r) = exp(-r^2 / (4 sigma^2))`, the overlap of two sites' Gaussians of `sigma`, switched
//!   smoothly to 0 between [`OVERLAP_ON_SD`] and [`OVERLAP_OFF_SD`] of its own spread: the
//!   model's self-overlap, which keeps the sites from piling into the map's peaks;
//! - `w` and `kappa` the weights a Gaussian likelihood of the map gives the two parts, in pN nm
//!   per map unit and pN nm (derived from the map in `rnatwine-run`'s `maprelax`;
//!   docs/physics.md);
//! - the start's value subtracted, so the term reads 0 where the relax into the map begins and
//!   its value is the change since; a constant, it changes no gradient.
//!
//! The map part reads each site alone; the overlap part couples the sites within its cutoff,
//! which its [`couplings`](super::Term::couplings) declares (with a skin) for the Hessian's
//! pattern.
//!
//! Long-form notes: docs/term_reference.md, docs/physics.md

use std::collections::HashSet;
use std::sync::Arc;

use crate::geom::{Positions, Vec3};
use crate::linalg::Mat3;
use crate::solve::neighbor::VerletList;

/// The pole of the cubic B-spline's interpolation prefilter, `sqrt(3) - 2`.
const POLE: f64 = -0.267_949_192_431_122_7;

/// The prefilter's causal sum stops where the pole's power falls below this: the round-off of
/// an `f64` sum.
const PREFILTER_TOL: f64 = 1e-16;

/// A blur kernel is cut where the Gaussian falls to `exp(-KERNEL_SIGMAS^2 / 2)` of its peak
/// (3.4e-4 at 4) and renormalised over what is kept: numerical support, not a model value.
pub const KERNEL_SIGMAS: f64 = 4.0;

/// The overlap part is whole out to this many standard deviations of the pair Gaussian
/// (`sqrt(2) sigma`), where it has fallen to 3.4e-4 of its peak: the blur's own cut
/// ([`KERNEL_SIGMAS`]).
pub const OVERLAP_ON_SD: f64 = KERNEL_SIGMAS;

/// ... and switched to 0 by this many (3.7e-6 of its peak), by a quintic that keeps it C2.
pub const OVERLAP_OFF_SD: f64 = KERNEL_SIGMAS + 1.0;

/// Pairs are listed this far beyond the overlap's cutoff, nm, and the list rebuilt once a site
/// moves half of it; the Hessian's pattern reads the list (the contact margin of
/// [`crate::solve::hessian`]).
pub const OVERLAP_SKIN_NM: f64 = crate::solve::hessian::CONTACT_MARGIN_NM;

/// Values on a regular grid, as the coefficients of the cubic B-spline that interpolates them.
/// The spline is C2 everywhere and is zero three grid steps beyond the grid on every side, where
/// its coefficients are zero.
#[derive(Debug, Clone)]
pub struct SplineGrid {
    /// Points along x, y and z.
    pub n: [usize; 3],
    /// Where point `(0, 0, 0)` lies, nm.
    pub origin: Vec3,
    /// Spacing along x, y and z, nm.
    pub step: Vec3,
    /// Coefficients, x fastest; shared between clones of a term.
    coef: Arc<Vec<f32>>,
}

/// The four cubic B-spline weights at fraction `t` of a step, and their derivatives.
#[inline]
fn bspline(t: f64) -> ([f64; 4], [f64; 4]) {
    let s = 1.0 - t;
    let t2 = t * t;
    let t3 = t2 * t;
    (
        [
            s * s * s / 6.0,
            (3.0 * t3 - 6.0 * t2 + 4.0) / 6.0,
            (-3.0 * t3 + 3.0 * t2 + 3.0 * t + 1.0) / 6.0,
            t3 / 6.0,
        ],
        [-0.5 * s * s, 1.5 * t2 - 2.0 * t, -1.5 * t2 + t + 0.5, 0.5 * t2],
    )
}

/// Convert samples along one line, in place, to the coefficients of the cubic B-spline through
/// them (mirror boundaries; Unser 1999, Thevenaz et al. 2000).
fn prefilter_line(c: &mut [f64]) {
    let n = c.len();
    if n < 2 {
        return;
    }
    let z = POLE;
    let lambda = (1.0 - z) * (1.0 - 1.0 / z);
    for v in c.iter_mut() {
        *v *= lambda;
    }
    // Causal initial value.
    let horizon = (PREFILTER_TOL.ln() / z.abs().ln()).ceil() as usize;
    c[0] = if horizon < n {
        let mut zn = z;
        let mut sum = c[0];
        for v in &c[1..horizon] {
            sum += zn * v;
            zn *= z;
        }
        sum
    } else {
        let iz = 1.0 / z;
        let mut zn = z;
        let mut z2n = z.powi(n as i32 - 1);
        let mut sum = c[0] + z2n * c[n - 1];
        // z^(2n - 3): Thevenaz's `z2n *= z2n * iz`, written out.
        z2n = z2n * z2n * iz;
        for v in &c[1..n - 1] {
            sum += (zn + z2n) * v;
            zn *= z;
            z2n *= iz;
        }
        sum / (1.0 - zn * zn)
    };
    for k in 1..n {
        c[k] += z * c[k - 1];
    }
    // Anti-causal initial value.
    c[n - 1] = (z / (z * z - 1.0)) * (z * c[n - 2] + c[n - 1]);
    for k in (0..n - 1).rev() {
        c[k] = z * (c[k + 1] - c[k]);
    }
}

/// Run `f` over every line of a grid `n` (x fastest) along `axis`.
fn along_axis(data: &mut [f64], n: [usize; 3], axis: usize, mut f: impl FnMut(&mut [f64])) {
    let stride = match axis {
        0 => 1,
        1 => n[0],
        _ => n[0] * n[1],
    };
    let len = n[axis];
    let mut line = vec![0.0; len];
    let (oa, ob) = match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    for j in 0..n[ob] {
        for i in 0..n[oa] {
            let mut base = [0usize; 3];
            base[oa] = i;
            base[ob] = j;
            let start = base[0] + n[0] * (base[1] + n[1] * base[2]);
            for (k, v) in line.iter_mut().enumerate() {
                *v = data[start + k * stride];
            }
            f(&mut line);
            for (k, v) in line.iter().enumerate() {
                data[start + k * stride] = *v;
            }
        }
    }
}

/// Blur values on a grid `n` (x fastest) of spacing `step` (nm) by an isotropic Gaussian of
/// standard deviation `sigma` (nm), one axis at a time; cut at [`KERNEL_SIGMAS`] and
/// renormalised, values beyond the grid taken as 0. `sigma` 0 leaves the values as they are.
pub fn gaussian_blur(data: &mut [f64], n: [usize; 3], step: Vec3, sigma: f64) {
    if sigma <= 0.0 {
        return;
    }
    for axis in 0..3 {
        let s = sigma / step[axis];
        let half = (KERNEL_SIGMAS * s).ceil() as usize;
        let mut k: Vec<f64> =
            (0..=2 * half).map(|j| (-((j as f64 - half as f64) / s).powi(2) / 2.0).exp()).collect();
        let total: f64 = k.iter().sum();
        k.iter_mut().for_each(|v| *v /= total);
        let mut out = vec![0.0; n[axis]];
        along_axis(data, n, axis, |line| {
            let len = line.len();
            for (i, o) in out.iter_mut().enumerate() {
                let mut acc = 0.0;
                let lo = i.saturating_sub(half);
                let hi = (i + half).min(len - 1);
                for j in lo..=hi {
                    acc += k[j + half - i] * line[j];
                }
                *o = acc;
            }
            line.copy_from_slice(&out);
        });
    }
}

impl SplineGrid {
    /// The spline through `values` (x fastest) on a grid `n` with point `(0, 0, 0)` at
    /// `origin` and spacing `step`, nm.
    ///
    /// # Panics
    /// When `values` is not `n[0] * n[1] * n[2]` long or a spacing is not positive.
    #[must_use]
    pub fn interpolating(values: &[f64], n: [usize; 3], origin: Vec3, step: Vec3) -> Self {
        assert_eq!(values.len(), n[0] * n[1] * n[2], "one value per grid point");
        assert!(step.iter().all(|&s| s > 0.0), "a positive spacing");
        let mut c = values.to_vec();
        for axis in 0..3 {
            along_axis(&mut c, n, axis, prefilter_line);
        }
        Self { n, origin, step, coef: Arc::new(c.iter().map(|&v| v as f32).collect()) }
    }

    /// Coefficient `(i, j, k)`: the stored ones, one layer beyond each face mirrored (the
    /// prefilter's boundary, so the spline meets its samples on the faces too), zero beyond.
    #[inline]
    fn coef_at(&self, i: isize, j: isize, k: isize) -> f64 {
        let fold = |i: isize, n: isize| -> Option<isize> {
            if (0..n).contains(&i) {
                Some(i)
            } else if i == -1 && n > 1 {
                Some(1)
            } else if i == n && n > 1 {
                Some(n - 2)
            } else {
                None
            }
        };
        let [nx, ny, nz] = self.n.map(|v| v as isize);
        match (fold(i, nx), fold(j, ny), fold(k, nz)) {
            (Some(i), Some(j), Some(k)) => f64::from(self.coef[(i + nx * (j + ny * k)) as usize]),
            _ => 0.0,
        }
    }

    /// The spline's value at `p` (nm) and its gradient, per nm.
    #[must_use]
    pub fn eval(&self, p: Vec3) -> (f64, Vec3) {
        let mut base = [0isize; 3];
        let mut w = [[0.0; 4]; 3];
        let mut dw = [[0.0; 4]; 3];
        for a in 0..3 {
            let u = (p[a] - self.origin[a]) / self.step[a];
            let fl = u.floor();
            // Three steps off the grid the value is exactly 0: skip the arithmetic.
            if !(fl > -4.0 && fl < self.n[a] as f64 + 2.0) {
                return (0.0, [0.0; 3]);
            }
            base[a] = fl as isize - 1;
            (w[a], dw[a]) = bspline(u - fl);
        }
        let (mut v, mut gx, mut gy, mut gz) = (0.0, 0.0, 0.0, 0.0);
        for c in 0..4 {
            let (wz, dz) = (w[2][c], dw[2][c]);
            for b in 0..4 {
                let (wy, dy) = (w[1][b], dw[1][b]);
                for a in 0..4 {
                    let q = self.coef_at(
                        base[0] + a as isize,
                        base[1] + b as isize,
                        base[2] + c as isize,
                    );
                    if q == 0.0 {
                        continue;
                    }
                    let (wx, dx) = (w[0][a], dw[0][a]);
                    v += q * wx * wy * wz;
                    gx += q * dx * wy * wz;
                    gy += q * wx * dy * wz;
                    gz += q * wx * wy * dz;
                }
            }
        }
        (v, [gx / self.step[0], gy / self.step[1], gz / self.step[2]])
    }

    /// Grid points, all axes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.coef.len()
    }

    /// Whether the grid has no points.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.coef.is_empty()
    }
}

/// Neumaier's compensated sum: the term's sums run to 1e7 pN nm and more, so a plain sum's
/// rounding would put noise into energy differences a line search must resolve.
#[derive(Debug, Clone, Copy, Default)]
struct Sum {
    s: f64,
    c: f64,
}

impl Sum {
    fn from(v: f64) -> Self {
        Self { s: v, c: 0.0 }
    }

    #[inline]
    fn add(&mut self, v: f64) {
        let t = self.s + v;
        if self.s.abs() >= v.abs() {
            self.c += (self.s - t) + v;
        } else {
            self.c += (v - t) + self.s;
        }
        self.s = t;
    }

    fn total(self) -> f64 {
        self.s + self.c
    }
}

/// The model's self-overlap: `kappa sum_{i<j} f(r_ij)` ([module docs](self)).
#[derive(Debug, Clone)]
pub struct SelfOverlap {
    kappa: f64,
    inv_4s2: f64,
    on2: f64,
    off2: f64,
    list: VerletList,
    none: HashSet<(usize, usize)>,
}

impl SelfOverlap {
    /// The overlap of Gaussians of `sigma` (nm), at `kappa` pN nm.
    #[must_use]
    pub fn new(sigma: f64, kappa: f64) -> Self {
        let sd = std::f64::consts::SQRT_2 * sigma;
        let (on, off) = (OVERLAP_ON_SD * sd, OVERLAP_OFF_SD * sd);
        Self {
            kappa,
            inv_4s2: 1.0 / (4.0 * sigma * sigma),
            on2: on * on,
            off2: off * off,
            list: VerletList::new(off, OVERLAP_SKIN_NM),
            none: HashSet::new(),
        }
    }

    /// `f` at squared distance `r2` and its derivative in `r2`.
    #[inline]
    fn pair(&self, r2: f64) -> (f64, f64) {
        if r2 >= self.off2 {
            return (0.0, 0.0);
        }
        let e = (-r2 * self.inv_4s2).exp();
        if r2 <= self.on2 {
            return (e, -self.inv_4s2 * e);
        }
        let span = self.off2 - self.on2;
        let x = (r2 - self.on2) / span;
        let sw = 1.0 - x * x * x * (10.0 - 15.0 * x + 6.0 * x * x);
        let dsw = -30.0 * x * x * (1.0 - x) * (1.0 - x) / span;
        (e * sw, -self.inv_4s2 * e * sw + e * dsw)
    }

    /// `sum_{i<j} f(r_ij) - from`, adding `kappa` times its gradient into `grad` when given.
    fn sum_from(&mut self, pos: &Positions, from: f64, mut grad: Option<&mut [f64]>) -> f64 {
        let mut total = Sum::from(-from);
        let pairs = self.list.pairs(pos, &self.none).to_vec();
        for (i, j) in pairs {
            let (pi, pj) = (pos.row(i), pos.row(j));
            let d = [pj[0] - pi[0], pj[1] - pi[1], pj[2] - pi[2]];
            let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            let (f, df) = self.pair(r2);
            if f == 0.0 && df == 0.0 {
                continue;
            }
            total.add(f);
            if let Some(g) = grad.as_deref_mut() {
                for c in 0..3 {
                    let v = self.kappa * df * 2.0 * d[c];
                    g[3 * j + c] += v;
                    g[3 * i + c] -= v;
                }
            }
        }
        total.total()
    }

    /// `sum_{i<j} f(r_ij)`.
    fn sum(&mut self, pos: &Positions) -> f64 {
        self.sum_from(pos, 0.0, None)
    }
}

/// `sum_{i,j} f(r_ij)` over every ordered pair and each site with itself (`f(0) = 1`): the
/// model's density overlapping itself, in units of one pair Gaussian's peak.
#[must_use]
pub fn overlap_sum(pos: &Positions, sigma: f64) -> f64 {
    let mut o = SelfOverlap::new(sigma, 1.0);
    pos.len() as f64 + 2.0 * o.sum(pos)
}

/// The density term ([module docs](self)).
#[derive(Debug, Clone)]
pub struct DensityTerm {
    grid: SplineGrid,
    /// The placement's linear part: a model site `x` lies at `a x + b` in the map.
    a: Mat3,
    b: Vec3,
    /// pN nm per map unit.
    weight: f64,
    overlap: SelfOverlap,
    /// The map part's site sum and the overlap sum at the start.
    offset: (f64, f64),
}

impl DensityTerm {
    /// The term on `grid` for a model placed by `a x + b`: the map part at `weight` pN nm per
    /// map unit, the overlap of Gaussians of `sigma` (nm) at `kappa` pN nm, reading 0 at
    /// `start`.
    #[must_use]
    pub fn new(
        grid: SplineGrid,
        a: Mat3,
        b: Vec3,
        weight: f64,
        sigma: f64,
        kappa: f64,
        start: &Positions,
    ) -> Self {
        let overlap = SelfOverlap::new(sigma, kappa);
        let mut t = Self { grid, a, b, weight, overlap, offset: (0.0, 0.0) };
        t.offset = (t.map_sum_from(start, 0.0, None), t.overlap.sum(start));
        t
    }

    /// `sum_i y(A x_i + b) - from`, writing `-weight` times its gradient into `grad` when given.
    fn map_sum_from(&self, pos: &Positions, from: f64, mut grad: Option<&mut [f64]>) -> f64 {
        let mut sum = Sum::from(-from);
        for (i, x) in pos.rows().enumerate() {
            let (v, g) = self.grid.eval(self.in_map(x));
            sum.add(v);
            if let Some(grad) = grad.as_deref_mut() {
                // d/dx of y(A x + b) is A' grad y.
                for c in 0..3 {
                    let d = self.a[0][c] * g[0] + self.a[1][c] * g[1] + self.a[2][c] * g[2];
                    grad[3 * i + c] = -self.weight * d;
                }
            }
        }
        sum.total()
    }

    /// The map part and the overlap part at `pos`, pN nm, each less its value at the start.
    pub fn parts(&mut self, pos: &Positions) -> (f64, f64) {
        let map = -self.weight * self.map_sum_from(pos, self.offset.0, None);
        let overlap = self.overlap.kappa * self.overlap.sum_from(pos, self.offset.1, None);
        (map, overlap)
    }

    /// The overlap part's coefficient, pN nm.
    #[must_use]
    pub fn kappa(&self) -> f64 {
        self.overlap.kappa
    }

    /// Where a model site lies in the map, nm.
    #[must_use]
    pub fn in_map(&self, x: Vec3) -> Vec3 {
        let m = crate::linalg::mat_vec(&self.a, x);
        [m[0] + self.b[0], m[1] + self.b[1], m[2] + self.b[2]]
    }

    /// The blurred map at each site, map units.
    #[must_use]
    pub fn site_values(&self, pos: &Positions) -> Vec<f64> {
        pos.rows().map(|x| self.grid.eval(self.in_map(x)).0).collect()
    }

    /// The weight, pN nm per map unit.
    #[must_use]
    pub fn weight(&self) -> f64 {
        self.weight
    }

    /// Sites whose spline reaches beyond the grid's last point on some side (within two steps
    /// of its edge or past it), where the blurred map is cut.
    #[must_use]
    pub fn near_edge(&self, pos: &Positions) -> usize {
        pos.rows()
            .filter(|&x| {
                let p = self.in_map(x);
                (0..3).any(|a| {
                    let u = (p[a] - self.grid.origin[a]) / self.grid.step[a];
                    u < 1.0 || u > self.grid.n[a] as f64 - 2.0
                })
            })
            .count()
    }
}

impl crate::solve::Term for DensityTerm {
    fn name(&self) -> &'static str {
        "density"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        // The map part writes each site's gradient, the overlap part adds to it.
        let map = -self.weight * self.map_sum_from(pos, self.offset.0, Some(grad));
        let overlap = self.overlap.kappa * self.overlap.sum_from(pos, self.offset.1, Some(grad));
        map + overlap
    }

    fn couplings(&mut self, pos: &Positions, out: &mut Vec<Vec<usize>>) {
        // Each site alone (the map part), and every pair the overlap's list holds: within its
        // cutoff and the skin.
        out.extend((0..pos.len()).map(|i| vec![i]));
        let none = HashSet::new();
        out.extend(self.overlap.list.pairs(pos, &none).iter().map(|&(i, j)| vec![i, j]));
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_density.rs"]
mod tests;
