//! Watching an export in flight: stage boundaries, and the steric relief rounds.
//!
//! The same shape as the solver's observer ([`rnatwine_core::solve::lbfgs::Observer`])
//! and it reuses that [`Control`], so a front end polls one mechanism for both. Relief
//! is reported per round AND per iterate inside a round: it is the great majority of an
//! export's wall time, and a single end-of-pass report leaves the caller with nothing
//! to show for most of the wait.
//!
//! Long-form notes: docs/pdb_export.md

pub use rnatwine_core::solve::lbfgs::Control;

/// Which export stage has just finished.
///
/// In the order [`crate::export::export`] runs them; `Write` and `Measure` belong to
/// [`crate::export::write_placed_pdb`] and are not reached by a placement-only call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    /// Residue library, chain table and variant table.
    Library,
    /// The helical-stack fit pass.
    Stacks,
    /// Short runs, KL units, bulges, loop-outs, hairpins and linkers.
    Motifs,
    /// The rigid whole-KL refit.
    Refit,
    /// The deposit-prior crossover closure.
    Crossover,
    /// The backbone closure pass.
    Closure,
    /// The crossover linkage repair.
    Linkage,
    /// The all-atom steric relief pass.
    Relief,
    /// The PDB writer.
    Write,
    /// Backbone defects, steric contacts and crossover bond angles.
    Measure,
}

impl Stage {
    /// The words a progress line uses.
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Library => "residue library",
            Self::Stacks => "helical stacks",
            Self::Motifs => "motifs and linkers",
            Self::Refit => "KL refit",
            Self::Crossover => "crossover closure",
            Self::Closure => "backbone closure",
            Self::Linkage => "linkage repair",
            Self::Relief => "steric relief",
            Self::Write => "writing",
            Self::Measure => "measuring",
        }
    }
}

/// Where the steric relief pass has got to.
///
/// `energy` is the restrained objective of [`crate::relief`], not a physical energy, and
/// it is not comparable with the coarse model's. A `round` report (`round_end`) carries
/// the round's own final numbers; an iterate report carries the live ones.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReliefProgress {
    /// Round index, from zero.
    pub round: usize,
    /// Rounds the pass will run; see [`crate::relief::RELIEF_ROUNDS`].
    pub n_rounds: usize,
    /// Non-bonded pairs in this round's list.
    pub n_pairs: usize,
    /// Iterations completed in this round.
    pub n_iter: usize,
    /// The restrained objective at this iterate.
    pub energy: f64,
    /// Infinity norm of its gradient — the norm the solver's own reports use.
    pub grad_inf: f64,
    /// `true` on the one report that closes a round.
    pub round_end: bool,
}

impl ReliefProgress {
    /// A one-line readout, for a status bar.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "steric relief round {}/{}: {} iteration(s), {} pair(s), objective {:.3e}, \
             |grad|inf {:.3e}{}",
            self.round + 1,
            self.n_rounds,
            self.n_iter,
            self.n_pairs,
            self.energy,
            self.grad_inf,
            if self.round_end { " (round done)" } else { "" }
        )
    }
}

/// Watches an export in flight.
///
/// Both methods default to [`Control::Continue`], so an observer that only wants relief
/// rounds implements one of them. [`Control::Stop`] ends the export with no result: a
/// half-placed structure is not a structure and must not be written.
pub trait Observer {
    /// Called as each stage finishes, in stage order.
    fn on_stage(&mut self, _stage: Stage) -> Control {
        Control::Continue
    }

    /// Called during the steric relief pass; see [`ReliefProgress`].
    fn on_relief(&mut self, _p: &ReliefProgress) -> Control {
        Control::Continue
    }
}

/// An observer that watches nothing, for the plain export path.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoObserver;

impl Observer for NoObserver {}

/// Iterations between relief progress reports inside one round.
///
/// A round runs up to [`crate::relief::RELIEF_MAXITER`] iterations; reporting every one
/// of them would cost more than the channel behind the observer is worth.
pub const RELIEF_REPORT_EVERY: usize = 20;

#[cfg(test)]
#[path = "tests/progress.rs"]
mod tests;
