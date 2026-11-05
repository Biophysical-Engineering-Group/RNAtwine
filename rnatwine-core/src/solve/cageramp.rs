//! Stiffness continuation for kissing loops built far from their cage rests.
//!
//! When any caged loop's built geometry is farther than [`CAGE_RAMP_TRIGGER_NM`] from a
//! cage rest, the cage, weld and branch stiffnesses are scaled through [`CAGE_RAMP_STAGES`],
//! then restored exactly; rests never change. An independent continuation walks `aform`
//! duplex rests from built to ideal over [`DUPLEX_REST_STAGE_FRACTIONS`], cage or not.
//!
//! Long-form notes: docs/numerics.md

use std::collections::BTreeMap;

use crate::geom::Positions;
use crate::model::build::RelaxationCase;
use crate::model::Termination;

/// Largest |built - rest| over a loop's cage edges, nm, above which the ramp runs: the
/// geometric midpoint of the gap between pre-closed and coarse-built loops in the reference designs.
pub const CAGE_RAMP_TRIGGER_NM: f64 = 0.4;

/// Stiffness scale of each ramp stage, in order; the final relax runs at 1.
pub const CAGE_RAMP_STAGES: [f64; 3] = [1e-3, 1e-2, 1e-1];

/// Iteration cap of one ramp stage of a single copy. A stage is a warm start, not a result.
pub const CAGE_RAMP_STAGE_MAXITER: usize = 3000;

/// Iteration cap of one ramp stage of an assembly: the plain phase's length
/// ([`crate::solve::lbfgs::PRECOND_FROM_ITER`]), so an intermediate stage never builds the
/// preconditioner. Past it a stage polished its scaled-cage minimum at 3-5 ms an iteration
/// against 0.45 in the plain phase, which the next stage moves anyway (R8 seed study: 79 % of
/// the staged relax's time, 43-52 % of each stage's after it was within 1 kT of its end).
pub const CAGE_RAMP_ASSEMBLY_STAGE_MAXITER: usize = crate::solve::lbfgs::PRECOND_FROM_ITER;

/// The minimizer's options for one ramp stage: the plain fold's, capped at
/// [`CAGE_RAMP_ASSEMBLY_STAGE_MAXITER`] for an assembly and at [`CAGE_RAMP_STAGE_MAXITER`] for
/// a single copy.
#[must_use]
pub fn stage_options(assembly: bool) -> crate::solve::lbfgs::Options {
    let cap = if assembly { CAGE_RAMP_ASSEMBLY_STAGE_MAXITER } else { CAGE_RAMP_STAGE_MAXITER };
    crate::solve::lbfgs::Options {
        maxiter: cap,
        maxfun: cap * 2,
        ..crate::solve::lbfgs::Options::default()
    }
}

/// Fraction of the built -> ideal duplex rest move applied at each stage, in order; the
/// final relax runs at 1. Linear, because a rest travelling up to 4.4 nm needs the distance
/// spread evenly, and its own length, since a design with no cage walks it alone.
pub const DUPLEX_REST_STAGE_FRACTIONS: [f64; 3] = [0.25, 0.50, 0.75];

/// Which duplex rests the continuation moves, and between which values.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RestPlan {
    /// Edge indices, in edge order.
    pub edges: Vec<usize>,
    /// Built length of each edge, nm — the value the continuation starts from.
    pub built: Vec<f64>,
    /// Ideal rest of each edge, nm — the value it ends at.
    pub ideal: Vec<f64>,
    /// Largest `|built - ideal|` over the plan, nm.
    pub max_move_nm: f64,
}

impl RestPlan {
    /// Whether any rest moves.
    #[must_use]
    pub fn runs(&self) -> bool {
        !self.edges.is_empty()
    }
}

/// The continuation plan for a case's retargeted duplex rests: from the built length in the
/// retarget record to the ideal already on the model. An edge recorded twice keeps its first
/// BUILT start and is written once.
#[must_use]
pub fn rest_plan(case: &RelaxationCase) -> RestPlan {
    let m = &case.model.stretch;
    let mut p = RestPlan::default();
    let mut seen = std::collections::BTreeSet::new();
    for &(i, built) in &case.duplex_retarget.from_built {
        if !seen.insert(i) {
            continue;
        }
        let ideal = m.rest_len[i];
        p.edges.push(i);
        p.built.push(built);
        p.ideal.push(ideal);
        p.max_move_nm = p.max_move_nm.max((built - ideal).abs());
    }
    p
}

/// Put every planned rest at `built + frac * (ideal - built)`; `frac = 1.0` writes the
/// ideal exactly.
pub fn set_rest_fraction(model: &mut crate::solve::ElasticModel, plan: &RestPlan, frac: f64) {
    for (k, &i) in plan.edges.iter().enumerate() {
        model.stretch.rest_len[i] = if frac >= 1.0 {
            plan.ideal[k]
        } else {
            plan.built[k] + frac * (plan.ideal[k] - plan.built[k])
        };
    }
}

/// One stage of the rest continuation as it ran.
#[derive(Debug, Clone, PartialEq)]
pub struct RestStage {
    /// Fraction of the built -> ideal move applied at this stage.
    pub frac: f64,
    pub n_iter: usize,
    /// Energy at the stage's end, under the interpolated rests — not comparable to the
    /// final energy.
    pub energy: f64,
    /// How the stage's relax ended.
    pub termination: Termination,
}

/// What the rest continuation did for one fold.
#[derive(Debug, Clone, PartialEq)]
pub struct RestReport {
    /// Edges whose rest was staged.
    pub n_edges: usize,
    /// Largest built -> ideal move, nm.
    pub max_move_nm: f64,
    /// Fractions applied, in stage order; the final relax's 1.0 is not listed.
    pub fractions: Vec<f64>,
    /// Whether a motif cage ramp shared these stage boundaries. False means the
    /// continuation ran on its own, which is the case for a design with no caged loop.
    pub with_cage: bool,
    /// Stages taken, in order; empty when no rest moved.
    pub stages: Vec<RestStage>,
}

impl RestReport {
    /// Iterations over every stage, excluding the final relax.
    #[must_use]
    pub fn n_iter(&self) -> usize {
        self.stages.iter().map(|s| s.n_iter).sum()
    }

    /// One line per stage: fraction, iterations, energy, termination.
    #[must_use]
    pub fn stage_lines(&self) -> Vec<String> {
        self.stages
            .iter()
            .map(|s| {
                format!(
                    "frac {:<6} {:>6} iteration(s)  E {:>14.3}  {}",
                    s.frac,
                    s.n_iter,
                    s.energy,
                    s.termination.as_str()
                )
            })
            .collect()
    }
}

/// Which loops trigger the ramp and which edges it scales.
#[derive(Debug, Clone, PartialEq)]
pub struct RampPlan {
    /// Per caged loop, the largest |built - rest| over its cage edges, nm.
    pub per_loop: BTreeMap<String, f64>,
    /// Loops above the trigger, in `per_loop` order.
    pub triggered: Vec<String>,
    /// Every cage edge of every caged loop: the set the ramp scales.
    pub edges: Vec<usize>,
}

impl RampPlan {
    /// Whether any loop triggers.
    #[must_use]
    pub fn runs(&self) -> bool {
        !self.triggered.is_empty()
    }
}

/// Measure every caged loop's cage against `at`, the coordinates the solve starts from (a
/// supplied start, else the built geometry): the ramp is a schedule, run for a loop that starts
/// far from its cage, and a start already at the cage needs none. Reads the case only.
#[must_use]
pub fn plan(case: &RelaxationCase, at: &Positions, trigger_nm: f64) -> RampPlan {
    let m = &case.model.stretch;
    let mut per_loop = BTreeMap::new();
    let mut edges = Vec::new();
    for (key, idx) in &case.cage.cage_edges {
        let worst = idx
            .iter()
            .map(|&i| {
                let (u, v) = m.edges[i];
                (at.dist(u, v) - m.rest_len[i]).abs()
            })
            .fold(0.0_f64, f64::max);
        per_loop.insert(key.clone(), worst);
        edges.extend_from_slice(idx);
    }
    let triggered =
        per_loop.iter().filter(|(_, &d)| d > trigger_nm).map(|(k, _)| k.clone()).collect();
    RampPlan { per_loop, triggered, edges }
}

/// One ramp stage as it ran.
#[derive(Debug, Clone, PartialEq)]
pub struct RampStage {
    /// Stiffness scale on the cage edges.
    pub scale: f64,
    pub n_iter: usize,
    /// Energy at the stage's end, under the scaled stiffness — not comparable to the
    /// final energy.
    pub energy: f64,
    /// How the stage's relax ended.
    pub termination: Termination,
}

/// What the ramp did for one fold.
#[derive(Debug, Clone, PartialEq)]
pub struct RampReport {
    /// The trigger the plan was measured against, nm.
    pub trigger_nm: f64,
    /// Per caged loop, the largest |built - rest| over its cage edges, nm.
    pub per_loop: BTreeMap<String, f64>,
    /// Loops above the trigger.
    pub triggered: Vec<String>,
    /// Stages taken, in order; empty when no loop triggered.
    pub stages: Vec<RampStage>,
}

impl RampReport {
    /// A report for a plan, before any stage runs.
    #[must_use]
    pub fn new(plan: &RampPlan, trigger_nm: f64) -> Self {
        Self {
            trigger_nm,
            per_loop: plan.per_loop.clone(),
            triggered: plan.triggered.clone(),
            stages: Vec::new(),
        }
    }

    /// Whether any stage ran.
    #[must_use]
    pub fn ran(&self) -> bool {
        !self.stages.is_empty()
    }

    /// Iterations over every stage, excluding the final relax.
    #[must_use]
    pub fn n_iter(&self) -> usize {
        self.stages.iter().map(|s| s.n_iter).sum()
    }

    /// One line per stage: scale, iterations, energy, termination.
    #[must_use]
    pub fn stage_lines(&self) -> Vec<String> {
        self.stages
            .iter()
            .map(|s| {
                format!(
                    "scale {:<6} {:>6} iteration(s)  E {:>14.3}  {}",
                    s.scale,
                    s.n_iter,
                    s.energy,
                    s.termination.as_str()
                )
            })
            .collect()
    }
}

#[cfg(test)]
#[path = "../tests/solve_cageramp.rs"]
mod tests;
