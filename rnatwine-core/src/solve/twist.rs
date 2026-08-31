//! Ported from Python `solve/twist.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! Per-step twist, priced rather than bounded: each base-pair step rests at the
//! twist it was built with and pays for deviation.
//!
//! # Why this term is not optional
//!
//! The stack truss has **no torsional stiffness without it**. An `n`-bp stack
//! built from rungs and cross-diagonals is a mechanism, not a rigid body: by the
//! Maxwell count it retains `n - 2` internal zero-energy modes, and coherent
//! over/under-twist is one of them. The measurement in `ElasticModel`'s docs is
//! blunt — re-winding a stack costs **0.0000 kT** with this term off. Rescaling
//! `k_diagonal` cannot fix it; the missing constraint is a penalty on base-pair
//! azimuth, and no amount of stretch stiffness supplies one.
//!
//! Rest angles come from the built geometry, so the term contributes exactly zero
//! at the input — which is why its absence is invisible until something twists.

use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::{cross, scale};

/// Rise per base pair, nm — the A-form step used throughout the project.
pub const RISE_NM: f64 = 0.281;

/// dsRNA torsional modulus, pN*nm^2.
///
/// **Self-flagged as unsourced in the Python source**, like the other calibration
/// targets in that project; the comment says to verify against a primary source
/// before publishing. Carried across unchanged — this port reproduces the live
/// constant, it does not adjudicate it.
pub const C_TORSION: f64 = 428.0;

/// Gain of the measured twist observable relative to true helical twist.
///
/// Reading twist between midpoint-to-midpoint axes rather than about the true
/// helical axis over-reads by a fixed factor: 1.4312 degrees observed per 1.000
/// degree/bp of true twist. Only the *gain* affects energy, not the absolute
/// offset, which is why a single multiplier suffices.
pub const TWIST_OBS_GAIN: f64 = 1.4312;

/// Per-step twist stiffness, pN*nm/rad^2. **Derived, not tuned.**
///
/// A stack of `n` steps twisted by `dphi_true` per step costs `0.5 (C/h)
/// dphi_true^2` per step. The observable moves by `GAIN * dphi_true`, so
/// calibrating in the observable's own coordinate needs `k = (C/h) / GAIN^2`,
/// which makes `0.5 k dphi_obs^2` equal the true cost exactly.
///
/// **Skipping the `GAIN^2` makes the term 2.05x too stiff** — verified in Python
/// against the closed form `0.5 C Phi^2 / L` on a 33-bp stack. That is the one
/// mistake available here, so it is stated rather than left to the formula.
pub const K_TWIST: f64 = (C_TORSION / RISE_NM) / (TWIST_OBS_GAIN * TWIST_OBS_GAIN);

/// Minimum stack length to restrain, base pairs.
///
/// A 1-bp "stack" has no step; 2 bp gives a single step whose local axis is poorly
/// defined.
pub const MIN_STACK_BP: usize = 3;

/// Perpendicular rung length below which a step is DEGENERATE and exerts no force, nm.
///
/// A base-pair rung's component perpendicular to the local helix axis is 0.871 nm
/// in ideal A-form. Below this threshold the rung is effectively parallel to the
/// axis, the twist angle about it is undefined, and the analytic gradient
/// diverges. At 0.005 nm the threshold is 0.6% of the ideal value, so it fires
/// only at a genuine singularity.
///
/// Measured in Python on `Box_straight_lids`: one step reached 0.00000 A and
/// carried 2.9e7 pN against 555 pN at its neighbours, putting the whole-model
/// gradient at 6.15e8 and making the design unfoldable.
pub const TWIST_DEGENERATE_PERP_NM: f64 = 0.005;

/// Asymmetry between under- and overtwist. `1.0` is the symmetric harmonic.
///
/// A multiplier on the undertwist side only. Must be swept empirically rather than
/// derived: undertwisting opens backbone separation while overtwisting merely
/// shortens the helix, so the two sides are not physically equivalent. The adopted
/// path runs at 1.0.
pub const TWIST_UNDER_PENALTY: f64 = 1.0;

/// One restrained base-pair step: `(a1, b1, a2, b2)` nucleotide indices.
pub type TwistStep = (usize, usize, usize, usize);

/// Base-pair steps to restrain.
///
/// Python: `twist_steps`. `exclude_pairs` drops any step touching a listed base
/// pair — used for the pairs of a kissing loop that has **not** closed yet.
/// Welding such a step at built geometry is the defect that kept a hinged clasp
/// from closing (domain rule 3), so the exclusion is not optional in that case.
#[must_use]
pub fn twist_steps(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    min_bp: usize,
) -> Vec<TwistStep> {
    let ex: std::collections::HashSet<(usize, usize)> = exclude_pairs
        .iter()
        .map(|&(i, j)| (i.min(j), i.max(j)))
        .collect();
    let mut out = Vec::new();
    for seg in segments {
        if seg.len() < min_bp {
            continue;
        }
        for k in 0..seg.len() - 1 {
            let (a1, b1) = seg[k];
            let (a2, b2) = seg[k + 1];
            if ex.contains(&(a1.min(b1), a1.max(b1))) || ex.contains(&(a2.min(b2), a2.max(b2))) {
                continue;
            }
            out.push((a1, b1, a2, b2));
        }
    }
    out
}

/// Twist angle of one step, and `d(phi)/d(position)` for its four nucleotides.
///
/// Python: `_phi_and_grad`, vectorised there over all steps; here one step at a
/// time, since the Rust loop is the vectorisation.
///
/// The angle is `atan2(s, c)` with `s = uhat . (v1 x v2)` and
/// `c = v1.v2 - (v1.uhat)(v2.uhat)` — i.e. the signed rotation of the rung vector
/// about the local step axis `uhat`, which is the base-pair-midpoint direction.
///
/// Returns `(phi, grad)` with `grad` ordered `(a1, b1, a2, b2)`. `grad` is all
/// zeros at a degenerate step; see [`TWIST_DEGENERATE_PERP_NM`] for why zeroing is
/// correct there and a reciprocal floor on `1/den` is not — at a singularity the
/// force *direction* is undefined, not merely large.
#[must_use]
pub fn phi_and_grad(pos: &Positions, step: TwistStep) -> (f64, [Vec3; 4]) {
    let (i_a1, i_b1, i_a2, i_b2) = step;
    let (a1, b1, a2, b2) = (pos.row(i_a1), pos.row(i_b1), pos.row(i_a2), pos.row(i_b2));
    let v1 = sub(b1, a1);
    let v2 = sub(b2, a2);
    let u = [
        0.5 * (a2[0] + b2[0]) - 0.5 * (a1[0] + b1[0]),
        0.5 * (a2[1] + b2[1]) - 0.5 * (a1[1] + b1[1]),
        0.5 * (a2[2] + b2[2]) - 0.5 * (a1[2] + b1[2]),
    ];
    let un = norm(u);
    let uh = scale(u, 1.0 / un);
    let cx = cross(v1, v2);
    let s = crate::geom::dot(uh, cx);
    let d1 = crate::geom::dot(v1, uh);
    let d2 = crate::geom::dot(v2, uh);
    let c = crate::geom::dot(v1, v2) - d1 * d2;
    let phi = s.atan2(c);

    let den = s * s + c * c;
    // `sqrt(den)` is the perpendicular rung length: the singular case.
    let perp = den.max(0.0).sqrt();
    if perp < TWIST_DEGENERATE_PERP_NM {
        return (phi, [[0.0; 3]; 4]);
    }
    let w = 1.0 / den;

    let ds_v1 = cross(v2, uh);
    let ds_v2 = cross(uh, v1);
    let ds_uh = cx;
    let dc_v1 = sub(v2, scale(uh, d2));
    let dc_v2 = sub(v1, scale(uh, d1));
    let dc_uh = scale(crate::linalg::add(scale(v2, d1), scale(v1, d2)), -1.0);
    let kk = c * w;
    let ll = s * w;
    let comb = |dsx: Vec3, dcx: Vec3| -> Vec3 {
        [
            kk * dsx[0] - ll * dcx[0],
            kk * dsx[1] - ll * dcx[1],
            kk * dsx[2] - ll * dcx[2],
        ]
    };
    let dphi_v1 = comb(ds_v1, dc_v1);
    let dphi_v2 = comb(ds_v2, dc_v2);
    let dphi_uh = comb(ds_uh, dc_uh);
    // uh = u/|u|  ->  d/du = (I - uh uh^T)/|u|
    let proj = crate::geom::dot(dphi_uh, uh);
    let dphi_u = scale(sub(dphi_uh, scale(uh, proj)), 1.0 / un);

    // v1 = b1 - a1, v2 = b2 - a2, u = (a2 + b2)/2 - (a1 + b1)/2
    let half = scale(dphi_u, 0.5);
    let g = [
        scale(crate::linalg::add(dphi_v1, half), -1.0), // a1: -dphi_v1 - half
        sub(dphi_v1, half),                             // b1
        sub(half, dphi_v2),                             // a2: -dphi_v2 + half
        crate::linalg::add(dphi_v2, half),              // b2
    ];
    (phi, g)
}

/// Restraint on per-step twist, resting at the built geometry.
///
/// Python: `TwistTerm`. Harmonic by default; with `under_penalty > 1` the
/// undertwist side is stiffer, so a stack that must absorb a phase error prefers
/// to overwind.
#[derive(Debug, Clone, PartialEq)]
pub struct TwistTerm {
    /// The restrained steps, `(a1, b1, a2, b2)`.
    pub steps: Vec<TwistStep>,
    /// Stiffness, pN*nm/rad^2, already multiplied by the caller's `scale`.
    pub k: f64,
    /// Built twist per step, radians.
    pub phi0: Vec<f64>,
    /// Nucleotide count, for gradient sizing.
    pub n_nt: usize,
    /// Undertwist multiplier; see [`TWIST_UNDER_PENALTY`].
    pub under_penalty: f64,
}

impl TwistTerm {
    /// Build from the built geometry. Python: `TwistTerm.__init__`.
    #[must_use]
    pub fn new(
        pos_built: &Positions,
        segments: &[Vec<(usize, usize)>],
        k: f64,
        exclude_pairs: &[(usize, usize)],
        min_bp: usize,
        scale_factor: f64,
        under_penalty: f64,
    ) -> Self {
        let steps = twist_steps(segments, exclude_pairs, min_bp);
        let phi0 = steps
            .iter()
            .map(|&s| phi_and_grad(pos_built, s).0)
            .collect();
        Self {
            steps,
            k: k * scale_factor,
            phi0,
            n_nt: pos_built.len(),
            under_penalty,
        }
    }

    /// Number of restrained steps. Python: `__len__`.
    #[must_use]
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    /// Per-step twist in degrees (absolute, not the deviation). Python: `twist_deg`.
    #[must_use]
    pub fn twist_deg(&self, pos: &Positions) -> Vec<f64> {
        self.steps
            .iter()
            .map(|&s| phi_and_grad(pos, s).0.to_degrees())
            .collect()
    }

    /// Per-step deviation from the built twist, wrapped to `(-180, 180]`, degrees.
    ///
    /// Python: `deviation_deg`.
    #[must_use]
    pub fn deviation_deg(&self, pos: &Positions) -> Vec<f64> {
        self.steps
            .iter()
            .zip(self.phi0.iter())
            .map(|(&s, &p0)| {
                let d = phi_and_grad(pos, s).0 - p0;
                d.sin().atan2(d.cos()).to_degrees()
            })
            .collect()
    }

    /// Energy and gradient, allocating the gradient. Python:
    /// `TwistTerm.energy_gradient`.
    ///
    /// Convenience wrapper over [`Self::accumulate`] for tests and direct callers;
    /// the solver goes through the [`Term`] trait, which passes a reused buffer.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// The deviation is **wrapped** before it is squared, so a step whose twist
    /// crosses `+/-pi` does not read as a full turn of error.
    ///
    /// The asymmetric branch stays C1 at `d = 0`: both sides are `0.5 k d^2` with
    /// different `k`, so value and slope vanish there and the solver sees no kink.
    /// Only the curvature jumps — which is what a direction preference is.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.steps.is_empty() {
            return 0.0;
        }
        let mut e = 0.0;
        for (idx, &step) in self.steps.iter().enumerate() {
            let (phi, dphi) = phi_and_grad(pos, step);
            let raw = phi - self.phi0[idx];
            let d = raw.sin().atan2(raw.cos());
            let kk = if d < 0.0 {
                self.k * self.under_penalty
            } else {
                self.k
            };
            e += 0.5 * kk * d * d;
            let coef = kk * d;
            let slots = [step.0, step.1, step.2, step.3];
            for (slot, nt) in slots.iter().enumerate() {
                for c in 0..3 {
                    g[nt * 3 + c] += coef * dphi[slot][c];
                }
            }
        }
        e
    }
}

impl crate::solve::Term for TwistTerm {
    fn name(&self) -> &'static str {
        "twist"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::termcheck::central_difference_max_rel;

    fn duplex(n_bp: usize, twist_deg: f64) -> (Positions, Vec<Vec<(usize, usize)>>) {
        let (r_bb, rise, delta) = (0.7553_f64, 0.281_f64, 81.39_f64.to_radians());
        let mut rows = Vec::new();
        for k in 0..n_bp {
            let om = twist_deg.to_radians() * k as f64;
            rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
        }
        for k in 0..n_bp {
            let om = twist_deg.to_radians() * k as f64 + delta;
            rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
        }
        let seg: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
        (Positions::from_rows(&rows), vec![seg])
    }

    #[test]
    fn k_twist_carries_the_gain_squared_correction() {
        // The documented mistake: dropping GAIN^2 makes the term 2.05x too stiff.
        let naive = C_TORSION / RISE_NM;
        assert!(
            (naive / K_TWIST - 2.048).abs() < 0.01,
            "ratio {} should be ~2.05",
            naive / K_TWIST
        );
        assert!((K_TWIST - 743.595_570_356_877_4).abs() < 1e-9, "{K_TWIST}");
    }

    #[test]
    fn steps_are_one_per_base_pair_step_and_short_stacks_are_skipped() {
        let segs = vec![
            (0..5).map(|k| (k, 10 + k)).collect::<Vec<_>>(), // 5 bp -> 4 steps
            vec![(20, 21), (22, 23)],                        // 2 bp -> skipped
        ];
        let st = twist_steps(&segs, &[], MIN_STACK_BP);
        assert_eq!(st.len(), 4);
        assert_eq!(st[0], (0, 10, 1, 11));
    }

    #[test]
    fn excluding_an_unformed_kl_pair_drops_both_steps_that_touch_it() {
        // Domain rule 3 in miniature: the excluded pair must not be welded at its
        // as-built twist, so BOTH the step entering it and the step leaving it go.
        let segs = vec![(0..5).map(|k| (k, 10 + k)).collect::<Vec<_>>()];
        let all = twist_steps(&segs, &[], MIN_STACK_BP);
        // Exclude the middle pair (2, 12), written in the opposite order to check
        // the min/max normalisation.
        let kept = twist_steps(&segs, &[(12, 2)], MIN_STACK_BP);
        assert_eq!(all.len(), 4);
        assert_eq!(kept.len(), 2, "steps 1-2 and 2-3 both touch the pair");
        assert!(kept.iter().all(|s| s.0 != 2 && s.2 != 2));
    }

    #[test]
    fn built_geometry_costs_exactly_zero() {
        let (pos, segs) = duplex(11, 32.73);
        let t = TwistTerm::new(&pos, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(t.len(), 10);
        assert_eq!(e, 0.0, "rest is the built twist, so E is identically 0");
        assert!(g.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn overtwisting_a_stack_costs_the_closed_form_energy() {
        // Build at 32.73 deg/bp, evaluate at 34.73: every step is 2 deg over, so
        // the observable deviation is 2 deg and the cost is n * 0.5 * k * d^2.
        let (built, segs) = duplex(11, 32.73);
        let (over, _) = duplex(11, 34.73);
        let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
        let (e, _) = t.energy_gradient(&over);
        let dev = t.deviation_deg(&over);
        // Uniform: every step sees the same deviation.
        let d0 = dev[0];
        assert!(dev.iter().all(|d| (d - d0).abs() < 1e-9), "{dev:?}");
        let want = 0.5 * K_TWIST * d0.to_radians().powi(2) * t.len() as f64;
        assert!(
            (e - want).abs() < 1e-9 * want.abs().max(1.0),
            "E {e} vs closed form {want}"
        );
        assert!(e > 0.0);
    }

    #[test]
    fn the_gradient_matches_a_central_difference() {
        let (built, segs) = duplex(11, 32.73);
        let (mut probe, _) = duplex(11, 33.9);
        // Break the symmetry so no coordinate sits at a stationary point.
        for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
            *v += 0.004 * ((i % 7) as f64 - 3.0);
        }
        let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
        let worst = central_difference_max_rel(&probe, |p| t.energy_gradient(p), 1e-6, None);
        // Python's own `check_gradient` uses h = 1e-6 and treats above ~1e-5 as a
        // real bug; its docstring warns that this project's objective has eleven
        // digits of cancellation, so a tighter h is not automatically better.
        assert!(worst < 1e-7, "max relative gradient error {worst:e}");
    }

    #[test]
    fn undertwist_penalty_prices_only_the_undertwist_side() {
        let (built, segs) = duplex(11, 32.73);
        let (under, _) = duplex(11, 30.73);
        let (over, _) = duplex(11, 34.73);
        let sym = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
        let asym = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 3.0);
        // Overtwist is untouched by the penalty; undertwist scales with it.
        assert!(
            (asym.energy_gradient(&over).0 - sym.energy_gradient(&over).0).abs() < 1e-12,
            "the penalty must not touch the overtwist side"
        );
        let (eu_s, eu_a) = (
            sym.energy_gradient(&under).0,
            asym.energy_gradient(&under).0,
        );
        assert!(
            (eu_a / eu_s - 3.0).abs() < 1e-9,
            "undertwist should cost 3x, got {}",
            eu_a / eu_s
        );
        // C1 at d = 0: both branches vanish there, so the built geometry has no
        // kink regardless of the penalty.
        assert_eq!(asym.energy_gradient(&built).0, 0.0);
    }

    #[test]
    fn a_degenerate_rung_exerts_no_force_instead_of_diverging() {
        // Collapse one rung onto the step axis: the twist angle about that axis is
        // undefined, and the documented failure was 2.9e7 pN on one step.
        let (built, segs) = duplex(11, 32.73);
        let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
        let mut bad = built.clone();
        // Put nt 5 and nt 16 (a pair) at the same place, so v1 = 0 exactly.
        let r = bad.row(5);
        bad.set_row(16, r);
        let (_e, g) = t.energy_gradient(&bad);
        let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        assert!(
            ginf.is_finite() && ginf < 1e5,
            "degenerate step must be zeroed, not clamped; gradient inf-norm {ginf:e}"
        );
    }

    #[test]
    fn deviation_wraps_instead_of_reading_a_full_turn() {
        // A step built near +pi and evaluated just past it: the unwrapped
        // difference is ~2 pi, the wrapped one is small.
        let (built, segs) = duplex(11, 179.0);
        let (past, _) = duplex(11, 181.0);
        let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
        for d in t.deviation_deg(&past) {
            assert!(d.abs() < 90.0, "wrapped deviation should be small, got {d}");
        }
    }
}
