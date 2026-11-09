//! Two-sided harmonic on helix-axis curvature, resting at the BUILT curvature.
//!
//! Reuses [`crate::solve::curvature`]'s comb observable and gradient chain, always at
//! [`crate::solve::curvature::CurvScale::PerStep`]. Stiffness is the persistence length the
//! truss does not already supply; the relax reaches it through [`AXIS_BEND_RAMP_STAGES`], so
//! only the final relax carries the calibrated constant.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::Positions;
use crate::solve::curvature::{
    curvature, curvature_from_axes, scatter_gradient, scatter_weight_gradient, window_axes,
    window_axes_into, CurvScale, CurvWindow, WindowAxes, CURV_OBS_GAIN, KT_PN_NM, RISE_NM,
};

/// Persistence length this term ADDS, nm.
///
/// The whole model targets dsRNA's 60 nm and the truss alone gives 14.4 nm, so the derived
/// remainder is 45.6; 38.9 is used because the term also suppresses the truss's cheap local
/// mode. The measured total (60.4 nm at a 5-degree bend) is asserted by
/// `the_axis_bend_term_delivers_the_dsrna_persistence_length`.
pub const AXIS_BEND_LP_NM: f64 = 38.9;

/// Bending modulus this term adds, pN*nm^2: `EI = Lp * kT`.
pub const AXIS_BEND_EI: f64 = AXIS_BEND_LP_NM * KT_PN_NM;

/// Per-step axis-bend stiffness, pN*nm/rad^2: `EI / h`, in the observable's coordinate.
///
/// Divided by the squared observable gain ([`crate::solve::curvature::CURV_OBS_GAIN`]).
pub const K_AXIS_BEND: f64 = (AXIS_BEND_EI / RISE_NM) / (CURV_OBS_GAIN * CURV_OBS_GAIN);

/// The reduction the term reads the observable at, not configurable: rod energy is
/// `sum_steps 0.5 (EI/h) kappa_step^2`, one reading per step, and the coherent reduction is
/// low-pass and would average away the local kinks this term prices.
pub const AXIS_BEND_SCALE: CurvScale = CurvScale::PerStep;

/// Stiffness scale of each stage the harmonic is softened through before the final relax; the
/// final relax runs at the built stiffness ([`K_AXIS_BEND`] times `axis_bend_lp_scale`) exactly.
pub const AXIS_BEND_RAMP_STAGES: [f64; 3] = [1e-3, 1e-2, 1e-1];

/// Iteration cap of one ramp stage; a stage that hits it is reported, not retried.
pub const AXIS_BEND_RAMP_STAGE_MAXITER: usize = 3000;

/// What one axis-bend continuation stage did.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisBendRampStage {
    /// Multiplier on [`K_AXIS_BEND`] this stage ran at.
    pub scale: f64,
    pub n_iter: usize,
    /// Energy at the end of the stage, pN*nm, under the SCALED stiffness.
    pub energy: f64,
    /// How the stage terminated, reported per stage.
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
    /// `1 / onset^2`, rad^-2, for the progressive law; 0 keeps the harmonic one. Set from
    /// [`AXIS_BEND_ONSET_DEG`].
    pub onset_inv2: f64,
    /// Multiplier on the onset while it is phased in: `INFINITY` is harmonic, 1 the target law.
    pub onset_mul: f64,
}

/// Bend rate at which the axis-bend term starts to stiffen, degrees per step: the onset of
/// the progressive law.
pub const AXIS_BEND_ONSET_DEG: f64 = 2.2;

/// Beyond this multiple of the onset the progressive law continues linearly at the slope it
/// reached there (C1), so a window built far off cannot dominate the line search.
pub const AXIS_BEND_LINEAR_BEYOND: f64 = 3.0;

/// The onset multipliers the progressive law is phased in through at full stiffness, after the
/// stiffness ramp and before the final relax at the target onset.
pub const AXIS_BEND_ONSET_PHASE_IN: [f64; 3] = [8.0, 4.0, 2.0];

/// Built curvature above which a window is dropped rather than rested, degrees per step
/// ([`crate::solve::curvature::CURV_CEILING_DEG`]). No duplex step bends this far; such a
/// reading straddles a junction or a splayed pair, and a harmonic resting there breaks the
/// line search.
pub const AXIS_BEND_BUILT_MAX_DEG: f64 = crate::solve::curvature::CURV_CEILING_DEG;

/// Built curvature below which a window rests at ZERO rather than at its built reading,
/// degrees per step ([`crate::solve::curvature::CURV_THRESHOLD_DEG`]).
///
/// Load-bearing numerically: the observable is an UNSIGNED magnitude, so
/// `(kappa - kappa_rest)^2` is smooth at `kappa = 0` only when `kappa_rest = 0`; any nonzero
/// rest makes the gradient diverge as a window passes through zero curvature.
pub const AXIS_BEND_REST_FLOOR_DEG: f64 = crate::solve::curvature::CURV_THRESHOLD_DEG;

impl AxisBendTerm {
    /// Build over `segments`, resting each window at its built curvature, not zero: where a
    /// design draws a bend, a zero rest would fight the input.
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
            // A degenerate window has no reading to rest on, so it is dropped rather than rested at
            // zero.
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
        Self {
            windows,
            steps,
            rest,
            k: K_AXIS_BEND * scale_factor,
            n_nt,
            dropped,
            onset_inv2: 0.0,
            onset_mul: 1.0,
        }
    }

    /// Append another term's windows, built on other stacks (or on other rest coordinates) with
    /// the same stiffness, so one term restrains both sets.
    pub fn append(&mut self, other: Self) {
        let n = self.windows.len() + self.dropped.len();
        self.windows.extend(other.windows);
        self.steps.extend(other.steps);
        self.rest.extend(other.rest);
        self.dropped.extend(other.dropped.into_iter().map(|(i, d)| (i + n, d)));
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.windows.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.windows.is_empty()
    }

    /// Largest built rest curvature, degrees per step; 0.0 when there are no windows.
    #[must_use]
    pub fn max_rest_deg(&self) -> f64 {
        self.rest.iter().copied().fold(0.0_f64, |m, r| m.max(r.to_degrees()))
    }

    /// Conditioning of the axis estimate at `pos`: `(windows tapered, windows fully off,
    /// smallest axis conditioning, smallest comb norm)`. The counts are zero on drawn geometry;
    /// after a relax they say how much of the stack set the term let go of.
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

    /// Energy and its derivative for a window `d` rad/step off its rest. Harmonic,
    /// `k d^2 / 2`, unless an onset is set: then `k (d^2/2 + d^4 / (4 ks^2))` with `ks` the
    /// onset times [`Self::onset_mul`], so bending costs what it did up to about the onset and
    /// stiffens beyond it, linear past [`AXIS_BEND_LINEAR_BEYOND`] onsets.
    #[must_use]
    pub fn law(&self, d: f64) -> (f64, f64) {
        let inv = if self.onset_mul.is_finite() {
            self.onset_inv2 / (self.onset_mul * self.onset_mul)
        } else {
            0.0
        };
        if inv == 0.0 {
            return (0.5 * self.k * d * d, self.k * d);
        }
        let k = self.k;
        let dc = AXIS_BEND_LINEAR_BEYOND / inv.sqrt();
        let ad = d.abs();
        if ad <= dc {
            (k * (0.5 * d * d + 0.25 * d * d * d * d * inv), k * (d + d * d * d * inv))
        } else {
            let ec = k * (0.5 * dc * dc + 0.25 * dc * dc * dc * dc * inv);
            let sc = k * (dc + dc * dc * dc * inv);
            (ec + sc * (ad - dc), sc * d.signum())
        }
    }

    /// Windows at a conditioning barrier ([`crate::solve::barrier`]).
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        crate::solve::curvature::window_barrier("axis_bend", &self.windows, pos)
    }

    /// Window `idx`'s worst-case energy: its energy at the reading farthest from its rest,
    /// zero or a half-turn between its end combs over its baseline.
    #[must_use]
    pub fn e_max(&self, idx: usize) -> f64 {
        let top = std::f64::consts::PI / self.windows[idx].baseline_steps() as f64;
        let rest = self.rest[idx];
        self.law(rest).0.max(self.law(top - rest).0)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer. A window whose axes are not
    /// determined fades toward its worst case ([`Self::e_max`]): a degenerate reading is a
    /// barrier, never an escape.
    pub fn accumulate(&self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let mut e_tot = 0.0;
        // One buffer for every window's axes.
        let mut axes = WindowAxes::ZERO;
        for (idx, w) in self.windows.iter().enumerate() {
            if !window_axes_into(pos, w, &mut axes) {
                // No axis at all: the worst case, no force.
                e_tot += self.e_max(idx);
                continue;
            }
            let a = &axes;
            let d = curvature_from_axes(a, w) - self.rest[idx];
            let (e, de) = self.law(d);
            // The conditioning taper fades the window's energy toward its worst case, so the
            // gradient carries both halves of the product rule.
            let wt = a.weight();
            let de_dw = if wt == 1.0 {
                e_tot += e;
                e
            } else {
                let e_max = self.e_max(idx);
                e_tot += wt * e + (1.0 - wt) * e_max;
                e - e_max
            };
            if wt > 0.0 {
                scatter_gradient(a, w, wt * de, grad);
            }
            scatter_weight_gradient(a, w, de_dw, grad);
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

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        for w in &self.windows {
            out.push(w.pairs[..w.n_bp].iter().flat_map(|&(a, b)| [a, b]).collect());
        }
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_axisbend.rs"]
mod tests;
