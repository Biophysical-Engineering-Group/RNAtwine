//! Stiffness continuation for kissing loops built far from their cage rests.
//!
//! A motif cage on a loop built 1-2 nm open starts near 1e6 pN nm and its gradient
//! dominates the first L-BFGS-B steps. When any caged loop's built geometry is farther
//! than [`CAGE_RAMP_TRIGGER_NM`] from one of its cage rests, the cage, weld and branch
//! stiffnesses are scaled through [`CAGE_RAMP_STAGES`] with a bounded relax per stage,
//! then restored exactly for the final relax. Cage rest lengths never change.
//!
//! A second, independent continuation runs over the same loop: a duplex rest retargeted
//! by `duplex_rest_source = "aform"` walks from its built length to the ideal across
//! [`DUPLEX_REST_STAGE_FRACTIONS`]. That schedule is a fraction of a DISTANCE, not a
//! stiffness scale, and it owns its own stage count — the loop runs over the union of the
//! two and moves whichever still has a stage. The rest walk does not need a cage: on a
//! design with no caged loop the stages run for the rests alone.
//!
//! Long-form notes: docs/numerics.md

use std::collections::BTreeMap;

use crate::model::build::RelaxationCase;
use crate::model::Termination;

/// Largest |built - rest| over a loop's cage edges, nm, above which the ramp runs.
///
/// On the reference panel a loop pre-closed on the KL motif sits at 0.286-0.292 nm,
/// a coarse-built loop at 0.55 nm, a pre-closed bKL at 0.82 nm and an open loop at
/// 1.7-11 nm; 0.4 nm is the geometric midpoint of the first gap.
pub const CAGE_RAMP_TRIGGER_NM: f64 = 0.4;

/// Stiffness scale of each ramp stage, in order; the final relax runs at 1.
pub const CAGE_RAMP_STAGES: [f64; 3] = [1e-3, 1e-2, 1e-1];

/// Iteration cap of one ramp stage. A stage is a warm start, not a result.
pub const CAGE_RAMP_STAGE_MAXITER: usize = 3000;

/// Fraction of the built -> ideal duplex rest move applied at each stage of this
/// continuation, in order; the final relax runs at 1.
///
/// A **different quantity** from the cage ramp's stiffness scale, and deliberately not
/// derived from it: the stiffness scale spans three decades because a cage gradient is
/// what has to be tamed, whereas a rest that has to travel up to 4.4 nm needs the
/// distance spread evenly, so this is linear in the stage index. Its LENGTH is its own
/// too — a design with no cage walks these fractions alone, so the count is written here
/// rather than borrowed from [`CAGE_RAMP_STAGES`]. The two schedules run over the union
/// of their stages; where only one of them has a stage, the other simply does not move.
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

/// The continuation plan for a case's retargeted duplex rests, plus `extra`.
///
/// Reads the ideal off the model, where `build_elastic` already wrote it, and the built
/// length off the case's retarget record: the plan is the interval between them, not a
/// re-measurement. Empty under `duplex_rest_source = "built"` with an empty `extra`.
///
/// `extra` carries any other `(edge, length it rested at before)` move the assembly made
/// — the cage-boundary brace's, today. An edge already in the retarget record keeps that
/// record's starting length, which is its BUILT one, so a rest two passes moved still
/// walks from where the design drew it and is written once.
#[must_use]
pub fn rest_plan(case: &RelaxationCase, extra: &[(usize, f64)]) -> RestPlan {
    let m = &case.model.stretch;
    let mut p = RestPlan::default();
    let mut seen = std::collections::BTreeSet::new();
    for &(i, built) in case.duplex_retarget.from_built.iter().chain(extra) {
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

/// Put every planned rest at `built + frac * (ideal - built)`.
///
/// `frac = 1.0` writes the ideal exactly rather than an interpolation of it, so the final
/// relax runs on the assembled value the way the stiffness ramp does.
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
    /// Iterations the stage took.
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

/// Measure every caged loop's cage against the built geometry.
///
/// Reads the case only; a plan that does not run leaves the fold untouched.
#[must_use]
pub fn plan(case: &RelaxationCase, trigger_nm: f64) -> RampPlan {
    let m = &case.model.stretch;
    let mut per_loop = BTreeMap::new();
    let mut edges = Vec::new();
    for (key, idx) in &case.cage.cage_edges {
        let worst = idx
            .iter()
            .map(|&i| {
                let (u, v) = m.edges[i];
                (case.pos_built.dist(u, v) - m.rest_len[i]).abs()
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
    /// Iterations the stage took.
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
