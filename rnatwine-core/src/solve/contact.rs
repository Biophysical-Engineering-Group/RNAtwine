//! Point steric repulsion over a maintained Verlet neighbour list.
//!
//! `ContactTerm` does not implement `Term` and is not attached to the solved energy; it stays available via `energy_gradient` for diagnostics.
//!
//! Two functional forms: quadratic (bounded overlap cost) and softcore (diverges as separation -> 0).
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{norm, sub, Positions};
use crate::solve::neighbor::{pairs_within, VerletList};
use crate::solve::ElasticModel;
use std::collections::{BTreeMap, HashSet};

/// Repulsion onset, nm.
///
/// Sits below the designed-contact distance so correct geometry is never
/// pushed apart; only closer approaches are penalised. Raise it only together
/// with [`designed_contacts`].
pub const CONTACT_GAP_NM: f64 = 0.42;

/// Repulsion stiffness, pN/nm.
///
/// Deliberately soft compared to the structural terms, so sterics bias between minima without dominating.
pub const K_REPULSION: f64 = 50.0;

/// Verlet skin, nm. Pairs are listed out to `gap + skin` and the list is
/// reused until something moves more than `skin/2`.
pub const VERLET_SKIN_NM: f64 = 0.30;

/// Nucleotides closer than this in the built geometry are treated as designed
/// contacts.
pub const DESIGNED_TOL_NM: f64 = 0.62;

/// Lower edge of the designed-contact band, nm.
///
/// Pairs closer than this are never excluded — treated as a defect, not a designed contact.
pub const DESIGNED_FLOOR_NM: f64 = 0.40;

/// Softcore exponent. See the module docs for why 2 and not 6.
pub const SOFTCORE_N: i32 = 2;

/// Softcore well depth, pN·nm.
///
/// Tuned so relieving a clash by bending costs less than paying it; see docs for the fit.
pub const SOFTCORE_EPS: f64 = 22.3;

/// Distance below which the softcore is linearly extrapolated inward, nm.
///
/// Keeps the capped force finite so a step landing on another nucleotide can't abort the line search.
pub const D_FLOOR_NM: f64 = 0.20;

/// Which functional form the repulsion takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Mode {
    /// `0.5 k (gap - d)^2`. Bounded, the original, and `for_model`'s default.
    #[default]
    Quadratic,
    /// `eps ((gap/d)^n - 1)`, linearised below [`D_FLOOR_NM`]. Divergent, so
    /// overlap is unreachable rather than merely expensive.
    Softcore,
}

/// Close pairs present in the as-built structure, as an exclusion set.
///
/// Returns `(i, j)` with `i < j`; pairs below `floor_nm` are never excluded.
#[must_use]
pub fn designed_contacts(
    pos_built: &Positions,
    tol_nm: f64,
    floor_nm: f64,
) -> HashSet<(usize, usize)> {
    pairs_within(pos_built, tol_nm)
        .into_iter()
        .filter(|&(a, b)| pos_built.dist(a, b) >= floor_nm)
        .collect()
}

/// Designed close pairs with each one's own built separation as its onset.
///
/// Returns `(pair, onset)`; squeezing tighter than the built separation costs energy.
#[must_use]
pub fn designed_onsets(
    pos_built: &Positions,
    tol_nm: f64,
    floor_nm: f64,
) -> Vec<((usize, usize), f64)> {
    pairs_within(pos_built, tol_nm)
        .into_iter()
        .filter_map(|(a, b)| {
            let d = pos_built.dist(a, b);
            (d >= floor_nm).then_some(((a, b), d))
        })
        .collect()
}

/// How designed contacts are handled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DesignedMode {
    /// Add them to the exclusion set. Nothing in the set is ever repelled.
    #[default]
    Exclude,
    /// Keep them repellable but give each its own onset, so a designed contact
    /// is free at its built separation and pays if squeezed tighter.
    Floor,
}

/// Soft steric repulsion over a maintained neighbour list.
///
/// Does not implement [`crate::solve::term::Term`]; cannot attach to an [`ElasticModel`]. Caching is a pure optimisation, checked by [`Self::verify_cache`].
#[derive(Debug, Clone)]
pub struct ContactTerm {
    /// Repulsion onset, nm.
    pub gap: f64,
    /// Repulsion stiffness, pN/nm.
    pub k_rep: f64,
    /// Verlet skin, nm.
    pub skin: f64,
    /// Pairs never repelled: the model's bonded/triple pairs and, in
    /// [`DesignedMode::Exclude`], its designed contacts.
    pub exclude: HashSet<(usize, usize)>,
    /// Which functional form.
    pub mode: Mode,
    /// Softcore exponent.
    pub n_soft: i32,
    /// Softcore well depth.
    pub eps_soft: f64,
    /// Softcore inward linearisation distance.
    pub d_floor: f64,
    /// Designed pairs with their own onsets, in [`DesignedMode::Floor`].
    /// A `BTreeMap` rather than a hash map: iteration order affects the last
    /// bits of the summed total.
    pub floors: BTreeMap<(usize, usize), f64>,
    verlet: VerletList,
}

impl ContactTerm {
    /// A term with the library constants and an explicit exclusion set.
    #[must_use]
    pub fn new(gap: f64, k_rep: f64, skin: f64, exclude: HashSet<(usize, usize)>) -> Self {
        Self {
            gap,
            k_rep,
            skin,
            exclude,
            mode: Mode::Quadratic,
            n_soft: SOFTCORE_N,
            eps_soft: SOFTCORE_EPS,
            d_floor: D_FLOOR_NM,
            floors: BTreeMap::new(),
            verlet: VerletList::new(gap, skin),
        }
    }

    /// Assemble the exclusion set from a model and its built geometry.
    ///
    /// In [`DesignedMode::Floor`], pairs already excluded by `model.exclusions()` get no floor — it would fight the bonded terms.
    #[must_use]
    pub fn for_model(
        model: &ElasticModel,
        pos_built: &Positions,
        mode: Mode,
        designed_mode: DesignedMode,
    ) -> Self {
        let mut ex = model.exclusions();
        let mut floors = BTreeMap::new();
        match designed_mode {
            DesignedMode::Floor => {
                for (pair, onset) in designed_onsets(pos_built, DESIGNED_TOL_NM, DESIGNED_FLOOR_NM)
                {
                    if !ex.contains(&pair) {
                        floors.insert(pair, onset);
                    }
                }
            }
            DesignedMode::Exclude => {
                ex.extend(designed_contacts(pos_built, DESIGNED_TOL_NM, DESIGNED_FLOOR_NM));
            }
        }
        let mut t = Self::new(CONTACT_GAP_NM, K_REPULSION, VERLET_SKIN_NM, ex);
        t.mode = mode;
        t.floors = floors;
        t
    }

    /// The current candidate pair list, rebuilt if the skin was breached.
    pub fn pairs(&mut self, pos: &Positions) -> &[(usize, usize)] {
        self.verlet.pairs(pos, &self.exclude)
    }

    /// Rebuild count.
    #[must_use]
    pub fn n_rebuild(&self) -> usize {
        self.verlet.n_rebuild
    }

    /// Evaluation count.
    #[must_use]
    pub fn n_eval(&self) -> usize {
        self.verlet.n_eval
    }

    /// Drop the cache. Call after moving atoms by something other than an
    /// optimiser step.
    pub fn reset(&mut self) {
        self.verlet.reset();
    }

    /// Repulsion energy and its analytic gradient, as a flat `3N` gradient.
    ///
    /// Every return path applies the designed-contact floor, not only the final one, or excluded pairs go unpenalised.
    pub fn energy_gradient(&mut self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        if self.k_rep <= 0.0 && self.mode == Mode::Quadratic {
            // A zero-stiffness term contributes nothing at all, including no floor.
            return (0.0, g);
        }
        let mut e = 0.0;
        let (gap, mode, n_soft, eps_soft, d_floor) =
            (self.gap, self.mode, self.n_soft, self.eps_soft, self.d_floor);
        let k_rep = self.k_rep;

        // Collect first: `pairs` borrows self mutably through the Verlet list.
        let prs: Vec<(usize, usize)> = self.pairs(pos).to_vec();
        for (p, q) in prs {
            let dv = sub(pos.row(q), pos.row(p));
            let mut dd = norm(dv);
            let mut dvv = dv;
            match mode {
                Mode::Softcore => {
                    // Coincident nucleotides are nudged onto an axis so a divergent potential can't score them as free.
                    if dd <= 1e-12 {
                        dvv = [1e-13, 0.0, 0.0];
                        dd = 1e-13;
                    }
                    if dd >= gap {
                        continue;
                    }
                }
                Mode::Quadratic => {
                    if !(dd > 1e-12 && dd < gap) {
                        continue;
                    }
                }
            }
            let (e_pair, de_dd) = match mode {
                Mode::Quadratic => {
                    let pen = gap - dd;
                    (0.5 * k_rep * pen * pen, -k_rep * pen)
                }
                Mode::Softcore => {
                    // E = eps*((sigma/d)^n - 1), dE/dd = -n*eps*sigma^n / d^(n+1).
                    // Below d_floor the form is linearised in d, C1 at the floor.
                    let de = dd.max(d_floor);
                    let sn = gap.powi(n_soft);
                    let de_dd = -f64::from(n_soft) * eps_soft * sn / de.powi(n_soft + 1);
                    let e_at = eps_soft * ((gap / de).powi(n_soft) - 1.0);
                    if dd < d_floor {
                        (e_at + de_dd * (dd - d_floor), de_dd)
                    } else {
                        (e_at, de_dd)
                    }
                }
            };
            e += e_pair;
            let f = de_dd / dd;
            for c in 0..3 {
                g[q * 3 + c] += f * dvv[c];
                g[p * 3 + c] -= f * dvv[c];
            }
        }
        let (ef, gf) = self.floor_energy(pos);
        for (a, b) in g.iter_mut().zip(gf.iter()) {
            *a += *b;
        }
        (e + ef, g)
    }

    /// Quadratic penalty for a designed pair squeezed below its built separation.
    ///
    /// Always quadratic, even in softcore mode: divergent forms are poorly scaled at the onset.
    fn floor_energy(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        if self.floors.is_empty() {
            return (0.0, g);
        }
        let mut e = 0.0;
        // BTreeMap iteration is sorted, so summation order is deterministic.
        for (&(p, q), &onset) in &self.floors {
            let dv = sub(pos.row(q), pos.row(p));
            let dd = norm(dv);
            if !(dd > 1e-12 && dd < onset) {
                continue;
            }
            let pen = onset - dd;
            e += 0.5 * self.k_rep * pen * pen;
            let f = (-self.k_rep * pen) / dd;
            for c in 0..3 {
                g[q * 3 + c] += f * dv[c];
                g[p * 3 + c] -= f * dv[c];
            }
        }
        (e, g)
    }

    /// Non-excluded pairs closer than `cutoff` (default the repulsion onset).
    #[must_use]
    pub fn count(&self, pos: &Positions, cutoff: Option<f64>) -> usize {
        let cut = cutoff.unwrap_or(self.gap);
        pairs_within(pos, cut).into_iter().filter(|pair| !self.exclude.contains(pair)).count()
    }

    /// Does the cached list give the same answer as a fresh one?
    ///
    /// Checks that the Verlet skin logic isn't silently dropping contacts.
    #[must_use]
    pub fn verify_cache(&mut self, pos: &Positions, tol: f64) -> bool {
        let (e_cached, g_cached) = self.energy_gradient(pos);
        let mut fresh = Self::new(self.gap, self.k_rep, self.skin, self.exclude.clone());
        fresh.mode = self.mode;
        fresh.n_soft = self.n_soft;
        fresh.eps_soft = self.eps_soft;
        fresh.d_floor = self.d_floor;
        fresh.floors = self.floors.clone();
        let (e_fresh, g_fresh) = fresh.energy_gradient(pos);
        (e_cached - e_fresh).abs() <= tol * e_fresh.abs().max(1.0)
            && g_cached.iter().zip(g_fresh.iter()).all(|(a, b)| (a - b).abs() <= 1e-10)
    }
}

#[cfg(test)]
#[path = "../tests/solve_contact.rs"]
mod tests;
