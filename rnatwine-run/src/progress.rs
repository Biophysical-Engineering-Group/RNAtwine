//! How far a whole run has come, 0 to 1, for a progress bar: from what the run says of itself
//! as it goes, never from a clock.
//!
//! A run is a sequence of parts (an assembly's one-copy reference solve, its relax, its
//! cut-copy reference solve; on the bent-copy path the relax is a short chain, its seeds and
//! the starts), each with a weight, its expected share of the run's time. A part is one solve
//! or a batch of solves side by side. A solve is one or two folds, and a fold runs through
//! stages of a few kinds, each kind with its share of the fold. The fraction is where the
//! running stage sits in all of that, its own advance given by the caller (the gradient's
//! fall, [`stage_gauge`]). A kind, a fold or a part that does not run is skipped, so the
//! fraction can jump; a display holds the largest fraction it has shown.
//!
//! The shares are a compromise between measured runs: the final relax took 37 and 54 % of
//! 5HTA's two folds (544 nt) and 80 and 84 % of a chain of eight Strip_3x copies' (3928 nt),
//! the start-up stages the rest; it is given 52 %.
//!
//! Long-form notes: docs/app.md

/// The stage kinds of a fold, in the order they run, by the start of their label, and each
/// kind's share of a fold.
pub const STAGE_KINDS: [(&[&str], f32); 6] = [
    (&["rigid-body drive"], 0.12),
    (&["staged relax"], 0.12),
    (&["axis-bend ramp"], 0.08),
    (&["bend-stiffening phase-in"], 0.08),
    (&["final relax"], 0.52),
    (&["curl polish", "stall kick", "negative-curvature check"], 0.08),
];

/// What a run says of where it is. Kept in the run's live state; read by the display.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RunGauge {
    /// The parts, in order, by name, with their weights (any scale). Empty: the run is one
    /// part.
    pub parts: Vec<(&'static str, f64)>,
    /// The part running.
    pub part: usize,
    /// How deep the running solve is inside another solve of the same run (the one-copy
    /// reference solve inside an assembly's build). A nested solve reports its folds and
    /// stages but neither declares parts nor moves between them.
    pub nested: usize,
    /// When the part is a batch of solves side by side, its count; the fold and stage below
    /// are then unused.
    pub batch: Option<Batch>,
    /// When the batch is the later share of a larger one (the bent-copy starts past the first
    /// of each minimum): how many solves ran before it, and how many in all.
    pub batch_of: Option<(usize, usize)>,
    /// The fold running, and how many the solve has (0-based, at least 1).
    pub fold: (usize, usize),
    /// When the part is one of several runs of the same build tried in turn (a facing dimer's
    /// offsets, each a solve or a whole conformer search): which, 0-based, and how many; and
    /// what the one running is, for the stage line ("facing offset 1.0 nm, 1 of 3").
    pub tries: (usize, usize),
    pub try_label: String,
    /// The running stage's label, as the fold names it ("staged relax, stage 2 of 5").
    pub stage: String,
}

/// "stage k of n" in a label, as (k, n).
fn k_of_n(label: &str) -> Option<(usize, usize)> {
    let rest = &label[label.find("stage ")? + 6..];
    let (k, n) = rest.split_once(" of ")?;
    let n: String = n.chars().take_while(char::is_ascii_digit).collect();
    let (k, n) = (k.trim().parse().ok()?, n.parse().ok()?);
    (k >= 1 && n >= k).then_some((k, n))
}

/// How far a fold has come at the stage `label`, that stage `within` (0 to 1) done.
/// A label of no known kind is the fold's start.
#[must_use]
pub fn fold_fraction(label: &str, within: f32) -> f32 {
    let within = within.clamp(0.0, 1.0);
    let mut before = 0.0;
    for (prefixes, share) in STAGE_KINDS {
        if prefixes.iter().any(|p| label.contains(p)) {
            let inner = k_of_n(label).map_or(within, |(k, n)| (k as f32 - 1.0 + within) / n as f32);
            return (before + share * inner).min(1.0);
        }
        before += share;
    }
    0.0
}

/// How far a stage has come: the fall of the gradient's infinity norm from `start` toward
/// `stop`, in decades.
#[must_use]
pub fn stage_gauge(start: f64, now: f64, stop: f64) -> f32 {
    if !(start > stop && now > 0.0 && stop > 0.0) {
        return 0.0;
    }
    ((start / now).ln() / (start / stop).ln()).clamp(0.0, 1.0) as f32
}

/// A batch of solves side by side: how many have finished and the work they took, in whole
/// solves (each finished solve as far as it had come when it stopped: a conformer cut after
/// its drive counts as that share), how many there are, how many run at once, and where the
/// lead one (the lowest-numbered still running, the one shown) is. The others running are
/// taken to be as far along as the lead, and those waiting to take a whole solve each; the
/// fraction is the work done of the work done and left, so a solve stopped early moves it on
/// by the work it saved.
///
/// When the batch's monitor follows every solve running (`running`: the sum of their
/// fractions, each by its own stage gauge, [`StageFollow`]), that sum stands in for the lead's
/// fraction times their count: a finished solve's place taken by one far along then moves the
/// bar by what that one has done, not by where it stands.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Batch {
    pub done: usize,
    pub spent: f32,
    pub n: usize,
    pub at_once: usize,
    pub lead: Box<RunGauge>,
    pub running: Option<f32>,
}

/// A solve's stage gauge followed from its progress messages, as the app follows the run's:
/// it starts again with each stage and never runs back within one.
#[derive(Debug, Clone, Default)]
pub struct StageFollow {
    stage: String,
    start: f64,
    within: f32,
}

impl StageFollow {
    /// The gauge at stage `stage`, the gradient's infinity norm now `grad_inf`, toward `stop`.
    pub fn update(&mut self, stage: &str, grad_inf: f64, stop: f64) -> f32 {
        if stage != self.stage || self.start <= 0.0 {
            self.stage = stage.to_string();
            self.start = grad_inf;
            self.within = 0.0;
        }
        self.within = self.within.max(stage_gauge(self.start, grad_inf, stop));
        self.within
    }
}

impl RunGauge {
    /// How far the run has come, the running stage `within` (0 to 1) done.
    #[must_use]
    pub fn fraction(&self, within: f32) -> f32 {
        let part = match &self.batch {
            Some(b) if b.n > 0 => {
                let done = b.done.min(b.n);
                let running = b.at_once.max(1).min(b.n - done);
                let waiting = b.n - done - running;
                let (before, all) = self.batch_of.unwrap_or((0, b.n));
                let after = all.saturating_sub(before + b.n);
                let on = b.running.map_or_else(
                    || running as f32 * b.lead.fraction(within),
                    |r| r.clamp(0.0, running as f32),
                );
                let spent = before as f32 + b.spent.clamp(0.0, done as f32) + on;
                let left = (waiting + after) as f32 + running as f32 - on;
                if spent + left > 0.0 {
                    spent / (spent + left)
                } else {
                    1.0
                }
            }
            _ => {
                let folds = self.fold.1.max(1);
                let fold = self.fold.0.min(folds - 1);
                (fold as f32 + fold_fraction(&self.stage, within)) / folds as f32
            }
        };
        // Runs tried in turn share the part, whatever each is.
        let tries = self.tries.1.max(1);
        let part = (self.tries.0.min(tries - 1) as f32 + part) / tries as f32;
        let total: f64 = self.parts.iter().map(|p| p.1).sum();
        if self.parts.is_empty() || total <= 0.0 {
            return part.clamp(0.0, 1.0);
        }
        let k = self.part.min(self.parts.len() - 1);
        let before: f64 = self.parts[..k].iter().map(|p| p.1).sum();
        ((before + self.parts[k].1 * f64::from(part)) / total).clamp(0.0, 1.0) as f32
    }

    /// Declare the run's parts, once, at its outermost solve: a later or nested call keeps
    /// the parts already declared.
    pub fn declare(&mut self, parts: Vec<(&'static str, f64)>) {
        if self.parts.is_empty() && self.nested == 0 {
            self.parts = parts;
            self.begin_part(0);
        }
    }

    /// Enter the part named `name`, a single solve at its first fold. A name not declared,
    /// or a nested solve, leaves the part as it is.
    pub fn enter(&mut self, name: &str) {
        if self.nested > 0 {
            return;
        }
        if let Some(k) = self.parts.iter().position(|p| p.0 == name) {
            self.begin_part(k);
        }
    }

    /// Move on to the part named `name` when it is later than the running one, keeping the
    /// fold and stage: a solve reaching its relax past the reference solve in its build.
    pub fn reach(&mut self, name: &str) {
        if self.nested > 0 {
            return;
        }
        if let Some(k) = self.parts.iter().position(|p| p.0 == name).filter(|&k| k > self.part) {
            self.part = k;
            self.batch = None;
            self.batch_of = None;
        }
    }

    /// Weigh the part named `name` anew (`weigh` of its weight): a part a run finds it does
    /// not run as declared (the one-copy reference solve, run inside each solve of a search
    /// instead: 0), or that turns out several times the work (a relax tried at three offsets:
    /// times 3). A nested solve, or a name not declared, changes nothing.
    pub fn reweigh(&mut self, name: &str, weigh: impl FnOnce(f64) -> f64) {
        if self.nested > 0 {
            return;
        }
        if let Some(p) = self.parts.iter_mut().find(|p| p.0 == name) {
            p.1 = weigh(p.1).max(0.0);
        }
    }

    /// Begin part `k`: a single solve at its first fold.
    pub fn begin_part(&mut self, k: usize) {
        self.part = k;
        self.batch = None;
        self.batch_of = None;
        self.tries = (0, 1);
        self.try_label.clear();
        self.fold = (0, 1);
        self.stage.clear();
    }
}

/// The parts' names, as the session declares and enters them.
pub mod part {
    /// An assembly's one-copy reference solve, before its relax.
    pub const REFERENCE: &str = "one-copy reference";
    /// The relax itself.
    pub const RELAX: &str = "relax";
    /// The bent-copy path: the short chain's relax.
    pub const SHORT_CHAIN: &str = "short chain";
    /// The bent-copy path: the short chain from its other seeds.
    pub const SEEDS: &str = "short-chain seeds";
    /// The bent-copy path: the whole chain from each start.
    pub const STARTS: &str = "bent-copy starts";
    /// The cut-copy reference solve, after the relax.
    pub const CUT_COPY: &str = "cut-copy reference";
}

/// The weight of a one-copy solve against the assembly's of `copies` copies: the time of a
/// relax grows about as the nucleotide count to the 1.5.
#[must_use]
pub fn one_copy_weight(copies: usize) -> f64 {
    (1.0 / copies.max(1) as f64).powf(1.5)
}

/// The bent-copy path's three parts, the short chain, its seeds and the starts, as shares of
/// the relax they make up (measured on a chain of eight: 6, 15 and 73 % of the run).
pub const BENT_PATH_SHARES: [f64; 3] = [0.07, 0.16, 0.77];

#[cfg(test)]
#[path = "tests/progress.rs"]
mod tests;
