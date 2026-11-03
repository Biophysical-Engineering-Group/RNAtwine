//! The **exact sparse-Hessian preconditioner** of a relax ([`crate::solve::lbfgs::Preconditioner`]).
//!
//! At each build: the coupling pattern at the current positions
//! ([`crate::solve::hessian::PatternSource`]), the Hessian on it by coloured central
//! differences of the solve's own objective ([`crate::solve::hessian::coloured_hessian`]),
//! a small ridge on its diagonal for the six rigid motions, and its LDLᵀ factorisation with
//! every pivot taken by its size (`P = L |D| L'`, [`crate::solve::sparse_ldlt::Ldlt::modified`]).
//! `P^-1` is then one sparse solve. Where the Hessian is positive definite `P` is the Hessian;
//! where a floppy loop is not at a minimum its negative pivots are flipped, so every step
//! descends.

use std::time::Instant;

use crate::geom::Positions;
use crate::solve::hessian::{coloured_hessian, PatternSource, SitePattern, FD_STEP_NM};
use crate::solve::sparse_ldlt::Ldlt;

/// Ridge on the Hessian's diagonal, pN/nm: lifts the rigid motions (exact zeros) and the
/// softest chain modes (about 4e-5 pN/nm on LZB13) to a curvature the step can take. With
/// 1e-8 the step along those modes is thousands of nm long and the gradient jumps tenfold in
/// the first preconditioned iterations; the cost is a Newton decrement that under-reads the
/// energy held in the softest modes (on LZB13 at R2's mid state 0.12 against 1.34 pN·nm at
/// 1e-8), which the stop's energy confirmation covers.
pub const PRECOND_RIDGE: f64 = 1e-4;

/// The smallest pivot kept, pN/nm ([`Ldlt::modified`]): a negative pivot becomes its size, a
/// smaller one this.
pub const PRECOND_PIVOT_FLOOR: f64 = 1e-4;

/// How the solver's variables map onto the model's sites.
#[derive(Debug, Clone)]
pub enum SiteMap {
    /// Each model site to its variable site; `None` for a fixed one.
    Free(Vec<Option<usize>>),
    /// A symmetric ring: model site `s` is copy 0's site `s % copy_nt`.
    Copy0 { copy_nt: usize },
}

impl SiteMap {
    fn get(&self, s: usize) -> Option<usize> {
        match self {
            Self::Free(m) => m.get(s).copied().flatten(),
            Self::Copy0 { copy_nt } => Some(s % copy_nt),
        }
    }
}

/// The model positions of a solver's variables.
pub type PositionsOf<'a> = Box<dyn FnMut(&[f64]) -> Positions + 'a>;

/// The preconditioner of one relax.
pub struct ModelPrecond<'a> {
    source: PatternSource,
    map: SiteMap,
    n_sites: usize,
    /// The model positions of the solver's variables, for the contact pairs.
    positions: PositionsOf<'a>,
    factor: Option<Ldlt>,
    fev: usize,
    builds: usize,
    hess_s: f64,
    factor_s: f64,
    last: Option<(usize, usize, usize, usize)>,
    failures: Vec<String>,
}

impl std::fmt::Debug for ModelPrecond<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ModelPrecond")
            .field("n_sites", &self.n_sites)
            .field("builds", &self.builds)
            .finish()
    }
}

impl<'a> ModelPrecond<'a> {
    /// For a solve over `n_sites` variable sites mapped by `map`, its variables placed as model
    /// positions by `positions`.
    pub fn new(
        source: PatternSource,
        map: SiteMap,
        n_sites: usize,
        positions: PositionsOf<'a>,
    ) -> Self {
        Self {
            source,
            map,
            n_sites,
            positions,
            factor: None,
            fev: 0,
            builds: 0,
            hess_s: 0.0,
            factor_s: 0.0,
            last: None,
            failures: Vec::new(),
        }
    }

    /// The coupling pattern at `x`.
    pub fn pattern(&mut self, x: &[f64]) -> SitePattern {
        let pos = (self.positions)(x);
        let groups = self.source.groups(&pos);
        let map = &self.map;
        SitePattern::from_groups(self.n_sites, &groups, &|s| map.get(s))
    }
}

impl crate::solve::lbfgs::Preconditioner for ModelPrecond<'_> {
    fn build(
        &mut self,
        x: &[f64],
        f: &mut dyn FnMut(&[f64], &mut [f64]) -> f64,
    ) -> std::result::Result<(), String> {
        let t0 = Instant::now();
        let pattern = self.pattern(x);
        let (_, n_colours) = pattern.colouring();
        let (mut h, evals) = coloured_hessian(&pattern, x, f, FD_STEP_NM);
        self.fev += evals;
        h.shift_diagonal(PRECOND_RIDGE);
        let t1 = Instant::now();
        self.hess_s += (t1 - t0).as_secs_f64();
        let out = Ldlt::modified(&h, PRECOND_PIVOT_FLOOR, faer::Par::Seq);
        self.factor_s += t1.elapsed().as_secs_f64();
        self.builds += 1;
        match out {
            Ok(fac) => {
                self.last =
                    Some((n_colours, h.values.len(), fac.factor_nnz(), fac.n_regularized()));
                self.factor = Some(fac);
                Ok(())
            }
            Err(e) => {
                self.factor = None;
                let why = format!("{e:?}");
                if !self.failures.contains(&why) {
                    self.failures.push(why.clone());
                }
                Err(why)
            }
        }
    }

    fn apply(&self, r: &mut [f64]) {
        if let Some(fac) = &self.factor {
            fac.solve_in_place(r);
        }
    }

    fn n_fev(&self) -> usize {
        self.fev
    }

    fn summary(&self) -> String {
        let last = self.last.map_or(String::new(), |(c, nnz, fnnz, reg)| {
            format!(
                "; last build {c} colours, {nnz} Hessian entries, {fnnz} in the factor, {reg} pivot(s) held positive"
            )
        });
        let failed = if self.failures.is_empty() {
            String::new()
        } else {
            format!("; failed: {}", self.failures.join(", "))
        };
        format!(
            "{} build(s), {} gradient evaluations, {:.1} s Hessian + {:.1} s factorisation{last}{failed}",
            self.builds, self.fev, self.hess_s, self.factor_s
        )
    }
}

#[cfg(test)]
#[path = "../tests/solve_precond.rs"]
mod tests;
