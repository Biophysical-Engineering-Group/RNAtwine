//! One steric rule over every bead pair the report's clash finder counts.
//!
//! The pairs are [`crate::analysis::report::clashes_with`]'s: index separation at least
//! [`crate::analysis::report::MIN_CHAIN_SEP`], and no base pair between `i` or a neighbour of it
//! and `j` or a neighbour of it. Each repels as `0.5 k (d0 - d)^2` while closer than the onset
//! [`CONTACT_D0_NM`], and is exactly zero, with zero gradient, at and beyond it. Every class
//! takes the same rule: unpaired, paired, across a nick, within and between copies. The rule reads
//! the pairs and the coordinates alone, so it is the same for any drawing, placement or input order.
//!
//! The report's hard-clash line is [`crate::analysis::report::CLASH_HARD_NM`] =
//! `CONTACT_D0_NM - CONTACT_REPORT_MARGIN_NM`: one constant sets both, so they cannot drift.
//!
//! Neighbours come from a Verlet list over the grid search ([`crate::solve::neighbor::pairs_within`])
//! out to `d0 + skin`, rebuilt only when some bead has moved more than `skin / 2` since the last
//! build. The list is a cache: the energy is a fresh search's to the bit.
use crate::geom::{norm, sub, Positions};
use crate::solve::term::Term;

/// Onset of the steric rule, nm. The ground-truth line: no non-excluded bead pair of the census's
/// deposits (mapped to beads by the import) is closer (closest 0.287 nm, 5HTA_TC).
pub const CONTACT_D0_NM: f64 = 0.28;

/// How far below the onset the report's hard-clash line sits, nm: a pair the rule holds settles at
/// or above the line rather than just under it. Its own literal, not the capsule floor margin.
pub const CONTACT_REPORT_MARGIN_NM: f64 = 0.02;

/// Verlet skin, nm: the library's existing contact skin ([`crate::solve::contact::VERLET_SKIN_NM`]).
pub const CONTACT_SKIN_NM: f64 = crate::solve::contact::VERLET_SKIN_NM;

const UNPAIRED: usize = usize::MAX;

/// The steric rule over a design's base pairs.
#[derive(Debug, Clone)]
pub struct StericTerm {
    /// Onset, nm: no energy or force at or beyond it.
    pub d0: f64,
    /// Stiffness, pN/nm.
    pub k: f64,
    /// Index separation below which a pair is not counted.
    pub min_sep: usize,
    partner: Vec<usize>,
    skin: f64,
    list: Vec<(usize, usize)>,
    built_at: Vec<f64>,
    /// How many times the list was rebuilt.
    pub n_rebuild: usize,
}

impl StericTerm {
    /// The rule for `n` beads paired as `pairs`.
    #[must_use]
    pub fn new(n: usize, pairs: &[(usize, usize)], d0: f64, k: f64) -> Self {
        let mut partner = vec![UNPAIRED; n];
        for &(a, b) in pairs {
            if a < n && b < n {
                partner[a] = b;
                partner[b] = a;
            }
        }
        Self {
            d0,
            k,
            min_sep: crate::analysis::report::MIN_CHAIN_SEP,
            partner,
            skin: CONTACT_SKIN_NM,
            list: Vec::new(),
            built_at: Vec::new(),
            n_rebuild: 0,
        }
    }

    /// Whether the report's clash finder counts the pair `i < j`.
    #[must_use]
    pub fn counted(&self, i: usize, j: usize) -> bool {
        if j - i < self.min_sep {
            return false;
        }
        let n = self.partner.len();
        for a in [i.checked_sub(1), Some(i), Some(i + 1)].into_iter().flatten() {
            if a >= n || self.partner[a] == UNPAIRED {
                continue;
            }
            let p = self.partner[a];
            if p + 1 >= j && p <= j + 1 {
                return false;
            }
        }
        true
    }

    fn stale(&self, pos: &Positions) -> bool {
        let x = pos.as_slice();
        if self.built_at.len() != x.len() {
            return true;
        }
        let lim2 = 0.25 * self.skin * self.skin;
        let b = &self.built_at;
        (0..x.len() / 3).any(|v| {
            let k = 3 * v;
            let (dx, dy, dz) = (x[k] - b[k], x[k + 1] - b[k + 1], x[k + 2] - b[k + 2]);
            dx * dx + dy * dy + dz * dz > lim2
        })
    }

    fn refresh(&mut self, pos: &Positions) {
        if !self.stale(pos) {
            return;
        }
        let cand = crate::solve::neighbor::pairs_within(pos, self.d0 + self.skin);
        self.list = cand.into_iter().filter(|&(i, j)| self.counted(i, j)).collect();
        self.built_at = pos.as_slice().to_vec();
        self.n_rebuild += 1;
    }

    /// The counted pairs closer than the onset at `pos`, with their distances.
    pub fn active(&mut self, pos: &Positions) -> Vec<(usize, usize, f64)> {
        self.refresh(pos);
        self.list
            .iter()
            .filter_map(|&(i, j)| {
                let d = norm(sub(pos.row(j), pos.row(i)));
                (d > 1e-12 && d < self.d0).then_some((i, j, d))
            })
            .collect()
    }
}

impl Term for StericTerm {
    fn name(&self) -> &'static str {
        "contact"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.refresh(pos);
        let mut e = 0.0;
        for &(i, j) in &self.list {
            let dv = sub(pos.row(j), pos.row(i));
            let d = norm(dv);
            if !(d > 1e-12 && d < self.d0) {
                continue;
            }
            let pen = self.d0 - d;
            e += 0.5 * self.k * pen * pen;
            let f = -self.k * pen / d;
            for c in 0..3 {
                grad[j * 3 + c] += f * dv[c];
                grad[i * 3 + c] -= f * dv[c];
            }
        }
        e
    }

    fn per_vertex_energy(&mut self, pos: &Positions, ev: &mut [f64]) {
        for (i, j, d) in self.active(pos) {
            let h = 0.25 * self.k * (self.d0 - d) * (self.d0 - d);
            ev[i] += h;
            ev[j] += h;
        }
    }

    fn couplings(&mut self, pos: &Positions, out: &mut Vec<Vec<usize>>) {
        // The pair list holds every pair within the cutoff and its skin.
        self.refresh(pos);
        out.extend(self.list.iter().map(|&(i, j)| vec![i, j]));
    }

    fn box_clone(&self) -> Box<dyn Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_steric.rs"]
mod tests;
