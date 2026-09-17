//! Two-sided harmonic on helix-axis curvature, resting at the BUILT curvature.
//!
//! Reuses [`crate::solve::curvature`]'s calibrated comb observable and its gradient
//! chain; only the energy wrapped around them differs from the wall's. Read at
//! [`crate::solve::curvature::CurvScale::PerStep`] whatever `curvature_scale` says,
//! because the rod energy is a sum over STEPS.
//!
//! Stiffness is a persistence length the truss does not already supply, not the whole
//! 60 nm of dsRNA: energy terms add at fixed deformation. The relax reaches full
//! stiffness through [`AXIS_BEND_RAMP_STAGES`], so a reported stage energy is a scaled
//! one and only the final relax carries the calibrated constant.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::Positions;
use crate::solve::curvature::{
    curvature, curvature_from_axes, scatter_gradient, scatter_weight_gradient, window_axes,
    CurvScale, CurvWindow, CURV_OBS_GAIN, KT_PN_NM, RISE_NM,
};

/// Persistence length this term ADDS, nm.
///
/// The calibration target is the persistence length of the WHOLE model, 60 nm, and the
/// stack truss already supplies part of it: constrained relaxation of a straight 44-bp
/// stack at the adopted `k_stack_scale` reads 14.4 nm. Energy terms add at fixed
/// deformation, so the DERIVED value is the remainder, `60 - 14.4 = 45.6`.
///
/// Shipped at 38.9, which is 15% below that, because the two contributions are not
/// additive in practice: the term also suppresses the cheap local mode, so the truss
/// delivers more under it than it does alone. Measured totals are 67.0 nm at the derived
/// value against 60.4 nm here, both at a 5-degree bend; the number that is asserted is
/// the measured total, at two amplitudes, by
/// `the_axis_bend_term_delivers_the_dsrna_persistence_length`.
///
/// Raising the truss instead does not work: `k_stack_scale` rescales the rung and both
/// diagonals but not [`crate::units::K_BACKBONE`], which becomes limiting, so 4x the
/// truss stiffness buys about 1.8x the bending stiffness.
pub const AXIS_BEND_LP_NM: f64 = 38.9;

/// Bending modulus this term adds, pN*nm^2: `EI = Lp * kT`.
pub const AXIS_BEND_EI: f64 = AXIS_BEND_LP_NM * KT_PN_NM;

/// Per-step axis-bend stiffness, pN*nm/rad^2: `EI / h`, in the observable's coordinate.
///
/// Divided by the squared observable gain, as [`crate::solve::curvature::K_CURV`] is.
pub const K_AXIS_BEND: f64 = (AXIS_BEND_EI / RISE_NM) / (CURV_OBS_GAIN * CURV_OBS_GAIN);

/// The reduction the term reads the observable at, and it is not configurable.
///
/// Elastic-rod energy is `sum_steps 0.5 (EI/h) kappa_step^2`, so one reading per step is
/// the sum the calibration is a persistence length of. The coherent reduction spans six
/// steps per reading over overlapping windows, which would count each step about six
/// times and leave the constant no longer an `EI`. It is also LOW-PASS, and a local kink
/// — the deformation this term exists to price — is exactly what it averages away.
pub const AXIS_BEND_SCALE: CurvScale = CurvScale::PerStep;

/// Stiffness scale of each stage the harmonic is softened through before the final relax.
///
/// Same shape and the same three decades as
/// [`crate::solve::curvature::CURV_RAMP_STAGES`] and
/// [`crate::solve::cageramp::CAGE_RAMP_STAGES`], for the reason the wall's constant
/// records: a curvature restraint at full strength is stiff enough that a structure which
/// has to reorganise globally cannot do it — the line search collapses at the first step
/// and the run exits near its built coordinates. Measured, on the one panel design that
/// travels: 136 iterations against 56418 for a design of comparable size that does not.
///
/// The final relax runs at [`K_AXIS_BEND`] exactly, so the reported energy and the
/// persistence-length calibration are the fully stiff term's, not a stage's.
pub const AXIS_BEND_RAMP_STAGES: [f64; 3] = [1e-3, 1e-2, 1e-1];

/// Iteration cap of one ramp stage, as
/// [`crate::solve::curvature::CURV_RAMP_STAGE_MAXITER`]. A stage is a warm start, not a
/// result, so a stage that hits the cap is reported rather than retried.
pub const AXIS_BEND_RAMP_STAGE_MAXITER: usize = 3000;

/// What one axis-bend continuation stage did, mirroring
/// [`crate::solve::curvature::CurvRampStage`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisBendRampStage {
    /// Multiplier on [`K_AXIS_BEND`] this stage ran at.
    pub scale: f64,
    /// Iterations the stage took.
    pub n_iter: usize,
    /// Energy at the end of the stage, pN*nm. Under the SCALED stiffness, so it is not
    /// comparable to the final energy or to another stage's.
    pub energy: f64,
    /// How the stage terminated. Reported per stage, so a stage that stalled at the cap
    /// is visible instead of being hidden by the final relax's own label.
    pub termination: crate::model::Termination,
}

impl AxisBendRampStage {
    /// One report line: scale, iterations, energy, termination — the cage ramp's shape.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "k x{:<9} {:>6} iteration(s)  E {:>16.3}  {}",
            self.scale,
            self.n_iter,
            self.energy,
            self.termination.as_str()
        )
    }
}

/// Harmonic on per-step axis curvature about the built curvature.
#[derive(Debug, Clone, PartialEq)]
pub struct AxisBendTerm {
    /// The restrained windows.
    pub windows: Vec<CurvWindow>,
    /// The base-pair step each window is attributed to, as pair indices in its stack.
    pub steps: Vec<(usize, usize)>,
    /// Rest curvature per window, radians per step — the BUILT reading.
    pub rest: Vec<f64>,
    /// Stiffness, pN*nm/rad^2, already multiplied by the caller's scale.
    pub k: f64,
    /// Nucleotide count, for gradient sizing.
    pub n_nt: usize,
    /// Windows NOT restrained because their built reading is not a duplex bend, as
    /// `(window index in the offered set, built curvature deg/step)`.
    pub dropped: Vec<(usize, f64)>,
}

/// Built curvature above which a window is dropped rather than rested, degrees per step.
///
/// A rod energy describes a duplex, and no duplex step bends this far: the reading comes
/// from a window straddling a junction that the coaxial-seam merge stitched into one
/// segment, or from a splayed pair the unformed-loop exclusion did not reach. Resting a
/// two-sided harmonic there would hold that geometry in place at full stiffness, and the
/// near-degenerate rung cross products give it a gradient large enough to break the line
/// search — measured, on two panel designs, as an abnormal termination at 100x the
/// flags-off energy with built rests reading 87-95 deg/step.
///
/// One value with the curvature wall's ceiling, which is the same statement about the
/// same observable. The wall meets these windows by moving its onset to the built value
/// ([`crate::solve::curvature::CurvatureTerm::exempt`]); a harmonic has no onset to move,
/// so it drops them and reports how many.
pub const AXIS_BEND_BUILT_MAX_DEG: f64 = crate::solve::curvature::CURV_CEILING_DEG;

/// Built curvature below which a window rests at ZERO rather than at its built reading,
/// degrees per step.
///
/// Two reasons, and both are load-bearing.
///
/// Physically this is the curvature wall's roughness threshold: below it a reading is the
/// observable's own scatter on a straight built stack, not a bend the design drew, and
/// resting there would rest on noise.
///
/// Numerically it is what keeps the term differentiable. The observable is an UNSIGNED
/// magnitude, so `(kappa - kappa_rest)^2` is smooth at `kappa = 0` only when
/// `kappa_rest = 0`; with any nonzero rest the chain carries `d(theta)/d(cos) = -1/sin
/// theta` against a numerator that no longer vanishes, and the gradient diverges as a
/// window passes through zero curvature. Every window of a pyFuRNAce design starts there.
/// Measured: with rests left at their built values (largest 0.001 deg/step, i.e. numerically
/// nonzero), two panel designs terminated abnormally with a torn backbone — on one, helical
/// steps reaching 2.240 nm against a 1.016 nm deposit envelope; on the other, helical steps
/// stayed inside the envelope at 0.806 nm and the tearing was in its LINKER steps, which
/// reached 2.576 nm. The failure persisted at 1/100th of the stiffness — a diagnosis of the
/// gradient, not of the constant. A window that genuinely builds above this threshold keeps
/// its rest and sits far from the singular point.
pub const AXIS_BEND_REST_FLOOR_DEG: f64 = crate::solve::curvature::CURV_THRESHOLD_DEG;

impl AxisBendTerm {
    /// Build over `segments`, resting each window at its built curvature.
    ///
    /// Rest is the BUILT curvature, not zero. pyFuRNAce draws straight helices, so the
    /// two coincide to 1.3e-3 deg/step on a straight stack and the choice is invisible
    /// there; where they differ the design has drawn a bend, and a term resting at zero
    /// would fight the input rather than price departures from it. It is also what keeps
    /// the term from behaving as a second copy of the curvature wall, whose harmonic
    /// rests at zero — a config asking for both is refused.
    #[must_use]
    pub fn new(
        n_nt: usize,
        segments: &[Vec<(usize, usize)>],
        exclude_pairs: &[(usize, usize)],
        scale_factor: f64,
        pos_built: &Positions,
    ) -> Self {
        let ws = crate::solve::curvature::curv_windows(
            segments,
            exclude_pairs,
            AXIS_BEND_SCALE.window_bp(),
            AXIS_BEND_SCALE,
        );
        let (mut windows, mut steps, mut rest, mut dropped) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (idx, (w, s)) in ws.iter().enumerate() {
            // A degenerate window has no reading to rest on, so it is dropped with the
            // implausible ones rather than rested at zero — a rest of zero on a window
            // that is merely degenerate at build would fight it the moment it is not.
            let Some(r) = curvature(pos_built, w) else {
                dropped.push((idx, f64::NAN));
                continue;
            };
            if r.to_degrees() > AXIS_BEND_BUILT_MAX_DEG {
                dropped.push((idx, r.to_degrees()));
                continue;
            }
            windows.push(*w);
            steps.push(*s);
            rest.push(if r.to_degrees() > AXIS_BEND_REST_FLOOR_DEG { r } else { 0.0 });
        }
        Self { windows, steps, rest, k: K_AXIS_BEND * scale_factor, n_nt, dropped }
    }

    /// Number of restrained windows.
    #[must_use]
    pub fn len(&self) -> usize {
        self.windows.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.windows.is_empty()
    }

    /// Largest built rest curvature, degrees per step — 0.0 when there are no windows.
    ///
    /// Reported beside the term's window count: a large value says the design drew a
    /// bend the term is now holding, which is not the same claim as a straight stack.
    #[must_use]
    pub fn max_rest_deg(&self) -> f64 {
        self.rest.iter().copied().fold(0.0_f64, |m, r| m.max(r.to_degrees()))
    }

    /// Conditioning of the axis estimate at `pos`: `(windows tapered, windows fully
    /// off, smallest axis conditioning, smallest comb norm)`.
    ///
    /// The first two are the windows the term is holding at less than, and at none of,
    /// full stiffness because their duplex register has untwisted. Both are zero on
    /// built geometry a design tool drew, and a nonzero count after a relax says how
    /// much of the stack set the term let go of.
    #[must_use]
    pub fn conditioning(&self, pos: &Positions) -> (usize, usize, f64, f64) {
        let (mut tapered, mut off) = (0, 0);
        let (mut min_axis, mut min_comb) = (f64::INFINITY, f64::INFINITY);
        for w in &self.windows {
            let Some(a) = window_axes(pos, w) else {
                off += 1;
                min_axis = 0.0;
                continue;
            };
            let wt = a.weight();
            if wt <= 0.0 {
                off += 1;
            } else if wt < 1.0 {
                tapered += 1;
            }
            min_axis = min_axis.min(a.min_cond(w));
            min_comb = min_comb.min(a.min_comb(w));
        }
        (tapered, off, min_axis, min_comb)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    pub fn accumulate(&self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let mut e_tot = 0.0;
        for (idx, w) in self.windows.iter().enumerate() {
            let Some(a) = window_axes(pos, w) else { continue };
            let d = curvature_from_axes(&a, w) - self.rest[idx];
            let e = 0.5 * self.k * d * d;
            // The conditioning taper multiplies the window's energy, so the gradient
            // carries both halves of the product rule.
            let wt = a.weight();
            e_tot += wt * e;
            if wt > 0.0 {
                scatter_gradient(&a, w, wt * self.k * d, grad);
            }
            scatter_weight_gradient(&a, w, e, grad);
        }
        e_tot
    }

    /// Energy and gradient, allocating the gradient.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }
}

impl crate::solve::Term for AxisBendTerm {
    fn name(&self) -> &'static str {
        "axis_bend"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_axisbend.rs"]
mod tests;
