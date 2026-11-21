//! Directional helix bend at a crossover: each helix bends away from the helix it crosses to.
//!
//! One record per helix per crossover: the axis over the [`LEV`] steps before the crossover
//! pair against the [`LEV`] after, read in the plane toward the partner helix's pair, held
//! harmonically about [`XO_BEND_REST_DEG`]. Axes are rung-difference combs as in
//! `solve::curvature`, and a record whose comb cross products are ill-conditioned fades toward
//! its worst case ([`reading_weighted`], [`XoBendTerm::e_max`]): a degenerate reading is a
//! barrier, never an escape. The gradient is exact, by the chain rule from the energy through
//! the `atan2`, the direction to the partner, both axes and their tapers, to the record's 20
//! nucleotides (`XoBendTerm::record_gradient`).
//! The after-axis starts at the crossover pair, so a sharp kink there reads larger than its
//! angle (about 1.7x at 10 degrees); the rest was measured on this same reading.
//!
//! Long-form notes: docs/physics.md

use std::collections::{HashMap, HashSet};

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{add, cross, scale};

/// Steps of helix read on each side of the crossover pair.
pub const LEV: usize = 4;
/// Pairs one record reads on its own helix: [`LEV`] each side of the crossover pair.
pub const N_PAIRS: usize = 2 * LEV + 1;
/// Rest bend toward the partner helix, degrees (negative: away from it). The median of the
/// 36 crossover records in the deposits 7PTL, 7PTK, 7PTQ and 7PTS, read on C1' atoms; the
/// drawings read 0 at every record.
pub const XO_BEND_REST_DEG: f64 = -8.4;
/// Crossover bend stiffness in the final stage, pN nm/rad^2: kT over the variance of the 88
/// crossover-bend records in 7PTL, 7PTK, 7PTQ, 7PTS and 7QDU (SD 10.8 degrees), a lower bound.
pub const XO_BEND_K: f64 = 121.3;
/// Offset on every propeller rest in the final stage, degrees: the mean departure from the
/// drawing of the 32 propeller records in the same five deposits.
pub const XO_PROPELLER_OFFSET_DEG: f64 = 12.2;
/// `propeller_scale` in the final stage: `K_PROPELLER` times this is 23 pN nm/rad^2, kT over
/// the variance of those 32 records (SD 24.7 degrees), a lower bound.
pub const XO_PROPELLER_SCALE: f64 = 0.0927;
/// Unpaired nucleotides allowed between the two paired ends of a crossover step.
pub const MAX_SPACER: usize = 2;
/// Records on the same pair of runs within this many pairs of each other are one crossover.
const SAME_CROSSOVER_PAIRS: usize = 3;

/// One helix at one crossover.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct XoBendRecord {
    /// The helix's pairs along its run, the crossover pair in the middle.
    pub pairs: [(usize, usize); N_PAIRS],
    /// The partner helix's pair at the crossover.
    pub partner: (usize, usize),
}

/// The term: harmonic in the bend toward the partner, about `rest` (radians), stiffness `k`.
#[derive(Debug, Clone)]
pub struct XoBendTerm {
    pub recs: Vec<XoBendRecord>,
    pub rest: f64,
    pub k: f64,
}

/// Records for every crossover between two stacked runs. `runs` are the design's stacks
/// merged across their seams, each pair in strand order along the run; a crossover is a step
/// between paired nucleotides of two different runs through at most [`MAX_SPACER`] unpaired
/// nucleotides, every step of it in `bonded` (`(lo, hi)` backbone and crossover steps). Each
/// side gets a record when its run reaches [`LEV`] pairs both ways from the crossover pair; a
/// second crossover on the same pair of runs within a few pairs adds none.
#[must_use]
pub fn records(
    runs: &[Vec<(usize, usize)>],
    bonded: &HashSet<(usize, usize)>,
    n_nt: usize,
) -> Vec<XoBendRecord> {
    let mut at: HashMap<usize, (usize, usize)> = HashMap::new();
    for (r, run) in runs.iter().enumerate() {
        for (p, &(i, j)) in run.iter().enumerate() {
            at.insert(i, (r, p));
            at.insert(j, (r, p));
        }
    }
    let mut seen: Vec<(usize, usize, usize)> = Vec::new();
    let mut out = Vec::new();
    for i in 0..n_nt.saturating_sub(1) {
        let Some(&ai) = at.get(&i) else { continue };
        let mut j = i + 1;
        while j < n_nt && !at.contains_key(&j) && j - i - 1 < MAX_SPACER {
            j += 1;
        }
        let Some(&aj) = at.get(&j) else { continue };
        if ai.0 == aj.0 || !(i..j).all(|x| bonded.contains(&(x, x + 1))) {
            continue;
        }
        for ((ra, pa), (rb, pb)) in [(ai, aj), (aj, ai)] {
            let run = &runs[ra];
            if pa < LEV || pa + LEV >= run.len() {
                continue;
            }
            if seen
                .iter()
                .any(|&(a, p, b)| a == ra && b == rb && p.abs_diff(pa) <= SAME_CROSSOVER_PAIRS)
            {
                continue;
            }
            seen.push((ra, pa, rb));
            let mut pairs = [(0, 0); N_PAIRS];
            pairs.copy_from_slice(&run[pa - LEV..=pa + LEV]);
            out.push(XoBendRecord { pairs, partner: runs[rb][pb] });
        }
    }
    out
}

fn unit(v: Vec3) -> Vec3 {
    scale(v, 1.0 / norm(v).max(1e-12))
}

/// Rung-difference axis over pairs `lo..=hi` of a record's local points (pair `t` is points
/// `2t`, `2t + 1`): the normalized sum of unit cross products of consecutive rung differences,
/// and the product of their conditioning tapers. A cross product near zero has no direction (it
/// reverses through zero), so each is tapered on its norm as the curvature term's window axes
/// are ([`crate::solve::curvature::AXIS_COND_LO`], [`crate::solve::curvature::AXIS_COND_HI`],
/// in units of [`crate::solve::curvature::AXIS_CROSS_AFORM_NM2`]).
fn axis(x: &[Vec3], lo: usize, hi: usize) -> (Vec3, f64) {
    let rung = |t: usize| sub(x[2 * t + 1], x[2 * t]);
    let mut s = [0.0; 3];
    let mut w = 1.0;
    for t in lo..hi - 1 {
        let g0 = sub(rung(t + 1), rung(t));
        let g1 = sub(rung(t + 2), rung(t + 1));
        let c = cross(g0, g1);
        w *= crate::solve::curvature::cond_taper(
            norm(c) / crate::solve::curvature::AXIS_CROSS_AFORM_NM2,
        )
        .0;
        s = add(s, unit(c));
    }
    (unit(s), w)
}

/// The bend toward the partner, radians, from a record's local points: its own pairs, then the
/// partner pair's two nucleotides.
#[must_use]
pub fn reading(x: &[Vec3]) -> f64 {
    reading_weighted(x).0
}

/// [`reading`] and the weight the record carries: the product of both axes' tapers, 0 where a
/// comb cross product is under [`crate::solve::curvature::AXIS_COND_LO`] (the axis is not
/// determined there and the reading jumps; the record is priced at its worst case,
/// [`XoBendTerm::e_max`]), 1 where every one is at least
/// [`crate::solve::curvature::AXIS_COND_HI`].
#[must_use]
pub fn reading_weighted(x: &[Vec3]) -> (f64, f64) {
    let (u1, w1) = axis(x, 0, LEV);
    let (u2, w2) = axis(x, LEV, 2 * LEV);
    let mid = |a: Vec3, b: Vec3| scale(add(a, b), 0.5);
    let own = mid(x[2 * LEV], x[2 * LEV + 1]);
    let par = mid(x[2 * N_PAIRS], x[2 * N_PAIRS + 1]);
    let n0 = sub(par, own);
    let n = unit(sub(n0, scale(u1, dot(n0, u1))));
    (dot(u2, n).atan2(dot(u2, u1)), w1 * w2)
}

/// The gradient on `v` from a gradient `gu` on `unit(v)`, as [`unit`] reads it (its floor
/// `1e-12` included).
fn unit_back(v: Vec3, gu: Vec3) -> Vec3 {
    let n = norm(v);
    if n > 1e-12 {
        let u = scale(v, 1.0 / n);
        scale(sub(gu, scale(u, dot(gu, u))), 1.0 / n)
    } else {
        scale(gu, 1.0e12)
    }
}

/// One [`axis`]'s intermediates, for its gradient.
struct AxisParts {
    lo: usize,
    /// The comb cross products, their tapers and the tapers' slopes in the cross product's norm.
    c: [Vec3; LEV - 1],
    taper: [(f64, f64); LEV - 1],
    /// The sum of the unit cross products, and its unit vector (the axis).
    s: Vec3,
    u: Vec3,
    w: f64,
}

/// [`axis`], keeping what its gradient needs (same arithmetic, so the same axis and weight).
fn axis_parts(x: &[Vec3], lo: usize, hi: usize) -> AxisParts {
    debug_assert_eq!(hi - lo, LEV);
    let rung = |t: usize| sub(x[2 * t + 1], x[2 * t]);
    let mut p = AxisParts {
        lo,
        c: [[0.0; 3]; LEV - 1],
        taper: [(0.0, 0.0); LEV - 1],
        s: [0.0; 3],
        u: [0.0; 3],
        w: 1.0,
    };
    for t in lo..hi - 1 {
        let g0 = sub(rung(t + 1), rung(t));
        let g1 = sub(rung(t + 2), rung(t + 1));
        let c = cross(g0, g1);
        let tp = crate::solve::curvature::cond_taper(
            norm(c) / crate::solve::curvature::AXIS_CROSS_AFORM_NM2,
        );
        p.w *= tp.0;
        p.s = add(p.s, unit(c));
        p.c[t - lo] = c;
        p.taper[t - lo] = tp;
    }
    p.u = unit(p.s);
    p
}

/// Carry a gradient `gu` on an axis and `gw` on its weight down to the record's points `gx`.
fn axis_back(x: &[Vec3], p: &AxisParts, gu: Vec3, gw: f64, gx: &mut [Vec3]) {
    let rung = |t: usize| sub(x[2 * t + 1], x[2 * t]);
    let gs = unit_back(p.s, gu);
    let mut grung = [[0.0; 3]; LEV + 1];
    for k in 0..LEV - 1 {
        let c = p.c[k];
        let mut gc = unit_back(c, gs);
        if gw != 0.0 && p.taper[k].1 != 0.0 {
            // d w / d|c_k|: the other tapers times this one's slope, per A-form unit.
            let others: f64 = (0..LEV - 1).filter(|&j| j != k).map(|j| p.taper[j].0).product();
            let dn = gw * others * p.taper[k].1 / crate::solve::curvature::AXIS_CROSS_AFORM_NM2;
            gc = add(gc, scale(c, dn / norm(c)));
        }
        let t = p.lo + k;
        let g0 = sub(rung(t + 1), rung(t));
        let g1 = sub(rung(t + 2), rung(t + 1));
        // c = g0 x g1: d/dg0 = g1 x gc, d/dg1 = gc x g0.
        let gg0 = cross(g1, gc);
        let gg1 = cross(gc, g0);
        grung[k] = sub(grung[k], gg0);
        grung[k + 1] = add(grung[k + 1], sub(gg0, gg1));
        grung[k + 2] = add(grung[k + 2], gg1);
    }
    for (k, gr) in grung.iter().enumerate() {
        let t = p.lo + k;
        gx[2 * t + 1] = add(gx[2 * t + 1], *gr);
        gx[2 * t] = sub(gx[2 * t], *gr);
    }
}

impl XoBendTerm {
    /// One record's energy at its local points `x`, and its gradient on them (`gx`, added to):
    /// `E = W k d^2 / 2 + (1 - W) e_max` with `d` the reading off the rest and `W` the axes'
    /// weight; at `W = 1` exactly `k d^2 / 2`, at `W = 0` the worst case and no force.
    fn record_gradient(&self, x: &[Vec3], e_max: f64, gx: &mut [Vec3]) -> f64 {
        let a1 = axis_parts(x, 0, LEV);
        let a2 = axis_parts(x, LEV, 2 * LEV);
        let w = a1.w * a2.w;
        if w == 0.0 {
            return e_max;
        }
        let (u1, u2) = (a1.u, a2.u);
        let mid = |a: Vec3, b: Vec3| scale(add(a, b), 0.5);
        let own = mid(x[2 * LEV], x[2 * LEV + 1]);
        let par = mid(x[2 * N_PAIRS], x[2 * N_PAIRS + 1]);
        let n0 = sub(par, own);
        let n0u = dot(n0, u1);
        let m = sub(n0, scale(u1, n0u));
        let n = unit(m);
        let (ya, xb) = (dot(u2, n), dot(u2, u1));
        let d = ya.atan2(xb) - self.rest;
        let e0 = 0.5 * self.k * d * d;
        let (e, de_dth, de_dw) = if w == 1.0 {
            (e0, self.k * d, 0.0)
        } else {
            // The energy exactly as `reading_weighted`'s callers price it.
            (w * 0.5 * self.k * d * d + (1.0 - w) * e_max, w * self.k * d, e0 - e_max)
        };
        // theta = atan2(a, b): d theta = (b da - a db) / (a^2 + b^2).
        let r2 = ya * ya + xb * xb;
        let (ga, gb) = (de_dth * xb / r2, -de_dth * ya / r2);
        // a = u2 . n, b = u2 . u1.
        let gu2 = add(scale(n, ga), scale(u1, gb));
        let gn = scale(u2, ga);
        let mut gu1 = scale(u2, gb);
        // n = unit(m), m = n0 - u1 (n0 . u1).
        let gm = unit_back(m, gn);
        let gmu = dot(gm, u1);
        let gn0 = sub(gm, scale(u1, gmu));
        gu1 = sub(gu1, add(scale(gm, n0u), scale(n0, gmu)));
        // n0 = (x_par0 + x_par1) / 2 - (x_own0 + x_own1) / 2.
        let h = scale(gn0, 0.5);
        gx[2 * N_PAIRS] = add(gx[2 * N_PAIRS], h);
        gx[2 * N_PAIRS + 1] = add(gx[2 * N_PAIRS + 1], h);
        gx[2 * LEV] = sub(gx[2 * LEV], h);
        gx[2 * LEV + 1] = sub(gx[2 * LEV + 1], h);
        axis_back(x, &a1, gu1, de_dw * a2.w, gx);
        axis_back(x, &a2, gu2, de_dw * a1.w, gx);
        e
    }

    #[must_use]
    pub fn new(recs: Vec<XoBendRecord>, rest_deg: f64, k: f64) -> Self {
        Self { recs, rest: rest_deg.to_radians(), k }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// A record's worst-case energy: at the reading farthest from the rest, a half-turn plus
    /// the rest's own offset (the reading spans `(-pi, pi]`, the deviation is not wrapped), the
    /// value a record whose axes are not determined is priced at.
    #[must_use]
    pub fn e_max(&self) -> f64 {
        let d = std::f64::consts::PI + self.rest.abs();
        0.5 * self.k * d * d
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    fn local(
        pos: &Positions,
        r: &XoBendRecord,
    ) -> ([Vec3; 2 * N_PAIRS + 2], [usize; 2 * N_PAIRS + 2]) {
        let mut id = [0usize; 2 * N_PAIRS + 2];
        for (t, &(a, b)) in r.pairs.iter().enumerate() {
            id[2 * t] = a;
            id[2 * t + 1] = b;
        }
        id[2 * N_PAIRS] = r.partner.0;
        id[2 * N_PAIRS + 1] = r.partner.1;
        let mut x = [[0.0; 3]; 2 * N_PAIRS + 2];
        for (s, &n) in id.iter().enumerate() {
            x[s] = pos.row(n);
        }
        (x, id)
    }

    /// Records at a conditioning barrier ([`crate::solve::barrier`]): a comb cross product under
    /// [`crate::solve::curvature::AXIS_COND_HI`] A-form units.
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new("xo_bend");
        let hi = crate::solve::curvature::AXIS_COND_HI;
        for r in &self.recs {
            let (x, _) = Self::local(pos, r);
            let rung = |k: usize| sub(x[2 * k + 1], x[2 * k]);
            let mut v = Vec::with_capacity(6);
            for (lo, top) in [(0, LEV), (LEV, 2 * LEV)] {
                for k in lo..top - 1 {
                    let c = cross(sub(rung(k + 1), rung(k)), sub(rung(k + 2), rung(k + 1)));
                    v.push((
                        "comb_cross_aform",
                        norm(c) / crate::solve::curvature::AXIS_CROSS_AFORM_NM2,
                        hi,
                    ));
                }
            }
            t.record(&v);
        }
        t.finish()
    }

    /// Each record's bend toward its partner at `pos`, degrees.
    #[must_use]
    pub fn readings_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs.iter().map(|r| reading(&Self::local(pos, r).0).to_degrees()).collect()
    }
}

impl crate::solve::Term for XoBendTerm {
    fn name(&self) -> &'static str {
        "xo_bend"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let e_max = self.e_max();
        let mut e = 0.0;
        for r in &self.recs {
            let (x, id) = Self::local(pos, r);
            let mut gx = [[0.0; 3]; 2 * N_PAIRS + 2];
            e += self.record_gradient(&x, e_max, &mut gx);
            for (s, g) in gx.iter().enumerate() {
                for c in 0..3 {
                    grad[id[s] * 3 + c] += g[c];
                }
            }
        }
        e
    }

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        for r in &self.recs {
            let mut g: Vec<usize> = r.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
            g.extend([r.partner.0, r.partner.1]);
            out.push(g);
        }
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_xobend.rs"]
mod tests;
