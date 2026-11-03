//! Directional helix bend at a crossover: each helix bends away from the helix it crosses to.
//!
//! One record per helix per crossover: the axis over the [`LEV`] steps before the crossover
//! pair against the [`LEV`] after, read in the plane toward the partner helix's pair, held
//! harmonically about [`XO_BEND_REST_DEG`]. Axes are rung-difference combs as in
//! `solve::curvature`, and a record whose comb cross products are ill-conditioned fades toward
//! its worst case ([`reading_weighted`], [`XoBendTerm::e_max`]): a degenerate reading is a
//! barrier, never an escape; the gradient is a central difference over the
//! record's 20 nucleotides.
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
/// Crossover bend stiffness in the final stage, per rad^2.
pub const XO_BEND_K: f64 = 1000.0;
/// Offset on every propeller rest in the final stage, degrees: the
/// deposits cross on average this much more than the drawing at their crossovers.
pub const XO_PROPELLER_OFFSET_DEG: f64 = 16.0;
/// `propeller_scale` in the final stage.
pub const XO_PROPELLER_SCALE: f64 = 1.5;
/// Unpaired nucleotides allowed between the two paired ends of a crossover step.
pub const MAX_SPACER: usize = 2;
/// Central-difference step, nm.
pub const XO_BEND_FD_H: f64 = 1e-6;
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
    pub h: f64,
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

impl XoBendTerm {
    #[must_use]
    pub fn new(recs: Vec<XoBendRecord>, rest_deg: f64, k: f64) -> Self {
        Self { recs, rest: rest_deg.to_radians(), k, h: XO_BEND_FD_H }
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
            let (mut x, id) = Self::local(pos, r);
            let (rd, w) = reading_weighted(&x);
            if w == 0.0 {
                // Undetermined: the worst case, no force (the weight is flat at 0).
                e += e_max;
                continue;
            }
            let d = rd - self.rest;
            if w == 1.0 {
                // Untapered: priced exactly as without the taper.
                e += 0.5 * self.k * d * d;
                let coef = self.k * d;
                for s in 0..x.len() {
                    for c in 0..3 {
                        let x0 = x[s][c];
                        x[s][c] = x0 + self.h;
                        let fp = reading(&x);
                        x[s][c] = x0 - self.h;
                        let fm = reading(&x);
                        x[s][c] = x0;
                        grad[id[s] * 3 + c] += coef * (fp - fm) / (2.0 * self.h);
                    }
                }
                continue;
            }
            // In the taper: the record's whole energy, faded toward its worst case, differenced.
            let f = |x: &[Vec3]| {
                let (rd, w) = reading_weighted(x);
                let d = rd - self.rest;
                w * 0.5 * self.k * d * d + (1.0 - w) * e_max
            };
            e += w * 0.5 * self.k * d * d + (1.0 - w) * e_max;
            for s in 0..x.len() {
                for c in 0..3 {
                    let x0 = x[s][c];
                    x[s][c] = x0 + self.h;
                    let fp = f(&x);
                    x[s][c] = x0 - self.h;
                    let fm = f(&x);
                    x[s][c] = x0;
                    grad[id[s] * 3 + c] += (fp - fm) / (2.0 * self.h);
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
