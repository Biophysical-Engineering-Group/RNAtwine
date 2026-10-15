//! Per-step twist restraint: rests at the built twist, pays a harmonic penalty for deviation;
//! without it an `n`-bp stack truss keeps `n - 2` zero-energy modes, coherent twist among them.
//!
//! Two observables, by [`TwistAxis`]: rung rotation about a chord spanning one A-form turn
//! (`OneTurn`, adopted, [`K_TWIST_ONE_TURN`], floor [`MIN_ONE_TURN_BP`]) or about the step's
//! own midpoint chord (`Midpoint`, legacy, [`K_TWIST`]).
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::{cross, scale};
use crate::{Error, Result};

/// Rise per base pair, nm — the A-form step used throughout this crate.
pub const RISE_NM: f64 = 0.281;

/// dsRNA torsional modulus, pN*nm^2.
pub const C_TORSION: f64 = 428.0;

/// Gain of the measured twist observable relative to true helical twist; only the gain
/// affects energy (reading between midpoint axes over-reads by this factor).
pub const TWIST_OBS_GAIN: f64 = 1.4312;

/// Per-step twist stiffness, pN*nm/rad^2, calibrated in the observable's own coordinate:
/// `k = (C/h) / GAIN^2` (dropping `GAIN^2` makes the term too stiff by that factor).
pub const K_TWIST: f64 = (C_TORSION / RISE_NM) / (TWIST_OBS_GAIN * TWIST_OBS_GAIN);

/// Per-step twist stiffness for the one-turn-chord observable, pN*nm/rad^2: unit gain, so `k = C/h`.
pub const K_TWIST_ONE_TURN: f64 = C_TORSION / RISE_NM;

/// Steps spanned by the one-turn axis chord: eleven A-form steps make one turn, so the midpoint spiral cancels along the chord.
pub const ONE_TURN_STEPS: usize = 11;

/// Shortest stack the one-turn observable restrains at unit gain, bp; shorter stacks are
/// restrained about their whole-stack chord with [`short_stack_gain`] in the stiffness.
pub const MIN_ONE_TURN_BP: usize = 8;

/// Shortest stack the whole-stack chord restrains, bp; a 3-bp chord reads a rigid twist at
/// gain 1.158 and is left to the midpoint mode's floor.
pub const MIN_SHORT_STACK_BP: usize = 4;

/// Gain of the whole-stack-chord observable against true helical twist for stacks of 4, 5,
/// 6 and 7 bp: the mean change read for a rigid 1 deg/step twist of an ideal A-form helix.
/// A stack of [`MIN_ONE_TURN_BP`] or more has gain 0.995-1.009 and is left at unit gain.
pub const SHORT_STACK_GAIN: [f64; 4] = [1.045, 0.973, 0.953, 0.969];

/// The observable's gain for an `n_bp` stack: [`SHORT_STACK_GAIN`] below
/// [`MIN_ONE_TURN_BP`], 1.0 at or above it.
#[must_use]
pub fn short_stack_gain(n_bp: usize) -> f64 {
    if n_bp >= MIN_ONE_TURN_BP {
        1.0
    } else {
        SHORT_STACK_GAIN[n_bp.saturating_sub(MIN_SHORT_STACK_BP).min(SHORT_STACK_GAIN.len() - 1)]
    }
}

/// Which chord a step's rung rotation is measured about.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TwistAxis {
    /// The chord between the step's two rung midpoints. The legacy observable.
    Midpoint,
    /// The chord between rung midpoints [`ONE_TURN_STEPS`] steps apart, centered on the step.
    /// The adopted observable.
    #[default]
    OneTurn,
}

impl TwistAxis {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["midpoint", "one_turn"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Midpoint => Self::NAMES[0],
            Self::OneTurn => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "midpoint" => Ok(Self::Midpoint),
            "one_turn" => Ok(Self::OneTurn),
            other => Err(Error::Inconsistent(format!(
                "twist_axis = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// Minimum stack length to restrain, bp (a 2-bp step has a poorly defined axis).
pub const MIN_STACK_BP: usize = 3;

/// Perpendicular rung length below which a step is degenerate and exerts no force, nm: twist
/// is undefined there and the analytic gradient diverges.
pub const TWIST_DEGENERATE_PERP_NM: f64 = 0.005;

/// Asymmetry between under- and overtwist (`1.0` symmetric), multiplying the undertwist side
/// only: undertwisting opens backbone separation, overtwist merely shortens the helix.
pub const TWIST_UNDER_PENALTY: f64 = 1.0;

/// Half-width of the harmonic band on the UNDERTWIST side, degrees of true twist: the central
/// 98% of per-step twist over 391 in-stack steps of two deposited RNA origami (median 33.176,
/// 1st/99th percentiles 29.075/41.116 deg/step), applied as a deviation from the step's own
/// rest. The thermal one-sigma, 3.0372 deg/step, is of the same order.
pub const TWIST_BAND_UNDER_DEG: f64 = 4.10;

/// Half-width of the harmonic band on the OVERTWIST side, degrees of true twist: the 99th
/// percentile of the same steps (see [`TWIST_BAND_UNDER_DEG`]).
pub const TWIST_BAND_OVER_DEG: f64 = 7.94;

/// `d(diagB)/d(twist)` of an ideal A-form step, nm per radian: the bend-sensitive
/// cross-diagonal is the only rigid-step distance that changes at first order with twist.
/// Central difference at [`crate::model::helixfit::AFORM_TWIST_DEG`]; the sign is dropped
/// since only the square enters.
pub const DIAGB_PER_TWIST_NM: f64 = 0.514_384;

/// Per-step twist stiffness the term reaches one band half-width past the band edge,
/// pN*nm/rad^2, by the [`crate::units::K_COVALENT_WALL`] rule: leaving the envelope costs what
/// UNPAIRING costs, carried into twist by [`DIAGB_PER_TWIST_NM`]. Must exceed
/// [`K_TWIST_ONE_TURN`] or the cubic continuation stops being monotone (unit-tested).
pub const K_TWIST_WALL: f64 =
    crate::units::K_COVALENT_WALL * DIAGB_PER_TWIST_NM * DIAGB_PER_TWIST_NM;

/// Width multiplier of each stage the band is narrowed through before the final relax: a
/// continuation in the band's own coordinate (softening the wall leaves ladder steps outside
/// the band when restored). Stage one bands nothing reachable; each stage then halves.
pub const TWIST_BAND_RAMP_WIDTHS: [f64; 3] = [8.0, 4.0, 2.0];

/// Iteration cap of one band continuation stage. A stage is a warm start, not a result.
pub const TWIST_BAND_RAMP_STAGE_MAXITER: usize = 3000;

/// The band a step's twist stays harmonic inside, and the stiffness it reaches beyond.
/// Half-widths are TRUE twist; an observable of gain `g` measures them at `g * w`, so one
/// construction serves both [`TwistAxis`] observables.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TwistBand {
    /// Undertwist half-width, radians of true twist.
    pub under: f64,
    /// Overtwist half-width, radians.
    pub over: f64,
    /// Stiffness one half-width past the edge, pN*nm/rad^2, in true-twist coordinates.
    pub k_wall: f64,
}

impl TwistBand {
    /// The deposit band ([`TWIST_BAND_UNDER_DEG`], [`TWIST_BAND_OVER_DEG`]) at
    /// [`K_TWIST_WALL`].
    #[must_use]
    pub fn deposits() -> Self {
        Self {
            under: TWIST_BAND_UNDER_DEG.to_radians(),
            over: TWIST_BAND_OVER_DEG.to_radians(),
            k_wall: K_TWIST_WALL,
        }
    }

    /// Half-width on the side deviation `d` lies on, radians.
    #[must_use]
    pub fn half_width(&self, d: f64) -> f64 {
        if d < 0.0 {
            self.under
        } else {
            self.over
        }
    }
}

/// Energy and `dE/d|d|` of one step's deviation `d` at stiffness `k`, banded at half-width
/// `w` with wall stiffness `k_wall`. Inside the band the plain harmonic; beyond it the
/// stiffness rises LINEARLY to `k_wall` one half-width out, so the energy is a cubic with a
/// C2 join and no clamp or kink.
fn banded(d: f64, k: f64, w: f64, k_wall: f64) -> (f64, f64) {
    let a = d.abs();
    if a <= w {
        return (0.5 * k * a * a, k * a);
    }
    let x = a - w;
    let rise = (k_wall - k) / w;
    let e = 0.5 * k * w * w + k * w * x + 0.5 * k * x * x + rise / 6.0 * x * x * x;
    let de = k * w + k * x + 0.5 * rise * x * x;
    (e, de)
}

/// What one band continuation stage did, mirroring
/// [`crate::solve::axisbend::AxisBendRampStage`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TwistBandRampStage {
    /// Width multiplier on both band half-widths this stage ran at.
    pub scale: f64,
    pub n_iter: usize,
    /// Energy at the end of the stage, pN*nm. Under the softened wall, so it is not
    /// comparable to the final energy or to another stage's.
    pub energy: f64,
    /// How the stage terminated. Reported per stage, so a stage that stalled at the cap
    /// is visible instead of being hidden by the final relax's own label.
    pub termination: crate::model::Termination,
}

impl TwistBandRampStage {
    /// One report line: scale, iterations, energy, termination — the cage ramp's shape.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "band width x{:<7} {:>6} iteration(s)  E {:>16.3}  {}",
            self.scale,
            self.n_iter,
            self.energy,
            self.termination.as_str()
        )
    }
}

/// One restrained base-pair step: `(a1, b1, a2, b2)` nucleotide indices.
pub type TwistStep = (usize, usize, usize, usize);

/// Base-pair steps to restrain; `exclude_pairs` drops steps touching an unclosed kissing-loop
/// pair, which a built-geometry weld would block from closing.
#[must_use]
pub fn twist_steps(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    min_bp: usize,
) -> Vec<TwistStep> {
    let ex: std::collections::HashSet<(usize, usize)> =
        exclude_pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))).collect();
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

/// Signed rotation from rung `v1` to `v2` about the chord `u`, and `d(phi)/d(v1, v2, u)`;
/// `None` gradient at a degenerate step (do not substitute a reciprocal floor on `1/den`).
fn rotation_about(v1: Vec3, v2: Vec3, u: Vec3) -> (f64, Option<[Vec3; 3]>) {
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
        return (phi, None);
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
        [kk * dsx[0] - ll * dcx[0], kk * dsx[1] - ll * dcx[1], kk * dsx[2] - ll * dcx[2]]
    };
    let dphi_v1 = comb(ds_v1, dc_v1);
    let dphi_v2 = comb(ds_v2, dc_v2);
    let dphi_uh = comb(ds_uh, dc_uh);
    // uh = u/|u|  ->  d/du = (I - uh uh^T)/|u|
    let proj = crate::geom::dot(dphi_uh, uh);
    let dphi_u = scale(sub(dphi_uh, scale(uh, proj)), 1.0 / un);
    (phi, Some([dphi_v1, dphi_v2, dphi_u]))
}

/// Half the difference of two pair midpoints, `mid(hi) - mid(lo)`, from four site rows.
fn midpoint_chord(lo_a: Vec3, lo_b: Vec3, hi_a: Vec3, hi_b: Vec3) -> Vec3 {
    [
        0.5 * (hi_a[0] + hi_b[0]) - 0.5 * (lo_a[0] + lo_b[0]),
        0.5 * (hi_a[1] + hi_b[1]) - 0.5 * (lo_a[1] + lo_b[1]),
        0.5 * (hi_a[2] + hi_b[2]) - 0.5 * (lo_a[2] + lo_b[2]),
    ]
}

/// Twist angle of one step about its midpoint chord, and `d(phi)/d(position)` for its four
/// nucleotides (all zero at a degenerate step).
#[must_use]
pub fn phi_and_grad(pos: &Positions, step: TwistStep) -> (f64, [Vec3; 4]) {
    let (i_a1, i_b1, i_a2, i_b2) = step;
    let (a1, b1, a2, b2) = (pos.row(i_a1), pos.row(i_b1), pos.row(i_a2), pos.row(i_b2));
    let v1 = sub(b1, a1);
    let v2 = sub(b2, a2);
    let u = midpoint_chord(a1, b1, a2, b2);
    let (phi, d) = rotation_about(v1, v2, u);
    let Some([dphi_v1, dphi_v2, dphi_u]) = d else {
        return (phi, [[0.0; 3]; 4]);
    };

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

/// One step with its one-turn chord: the rung step, then the `lo` and `hi` pairs whose midpoints end the chord.
pub type ChordStep = (TwistStep, (usize, usize), (usize, usize));

/// Pair indices `(lo, hi)` ending the one-turn chord for step `k` of an `n`-bp stack: centered,
/// `hi - lo = ONE_TURN_STEPS`, shifted inside the stack (whole chord if shorter). `n >= 2`.
#[must_use]
pub fn one_turn_chord(k: usize, n: usize) -> (usize, usize) {
    let last = n - 1;
    let lo = k.saturating_sub(ONE_TURN_STEPS / 2);
    let hi = lo + ONE_TURN_STEPS;
    if hi > last {
        (last.saturating_sub(ONE_TURN_STEPS), last)
    } else {
        (lo, hi)
    }
}

/// Base-pair steps to restrain about the one-turn chord: as [`twist_steps`], floor
/// [`MIN_SHORT_STACK_BP`]; a stack shorter than [`MIN_ONE_TURN_BP`] measures about its
/// whole-stack chord. `exclude_pairs` applies to the rung pairs, not the chord ends.
#[must_use]
pub fn one_turn_steps(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    min_bp: usize,
) -> Vec<ChordStep> {
    one_turn_steps_with_len(segments, exclude_pairs, min_bp).into_iter().map(|(s, _)| s).collect()
}

/// [`one_turn_steps`] with each step's stack length in base pairs, for the gain.
#[must_use]
pub fn one_turn_steps_with_len(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    min_bp: usize,
) -> Vec<(ChordStep, usize)> {
    let ex: std::collections::HashSet<(usize, usize)> =
        exclude_pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))).collect();
    let mut out = Vec::new();
    for seg in segments {
        if seg.len() < min_bp.max(MIN_SHORT_STACK_BP) {
            continue;
        }
        for k in 0..seg.len() - 1 {
            let (a1, b1) = seg[k];
            let (a2, b2) = seg[k + 1];
            if ex.contains(&(a1.min(b1), a1.max(b1))) || ex.contains(&(a2.min(b2), a2.max(b2))) {
                continue;
            }
            let (lo, hi) = one_turn_chord(k, seg.len());
            out.push((((a1, b1, a2, b2), seg[lo], seg[hi]), seg.len()));
        }
    }
    out
}

/// Twist angle of one step about its one-turn chord, and `d(phi)/d(position)` for its eight
/// sites `(a1, b1, a2, b2, lo_a, lo_b, hi_a, hi_b)`; coinciding slots are summed by the caller.
#[must_use]
pub fn phi_and_grad_one_turn(pos: &Positions, step: ChordStep) -> (f64, [Vec3; 8]) {
    let ((i_a1, i_b1, i_a2, i_b2), (i_la, i_lb), (i_ha, i_hb)) = step;
    let (a1, b1, a2, b2) = (pos.row(i_a1), pos.row(i_b1), pos.row(i_a2), pos.row(i_b2));
    let v1 = sub(b1, a1);
    let v2 = sub(b2, a2);
    let u = midpoint_chord(pos.row(i_la), pos.row(i_lb), pos.row(i_ha), pos.row(i_hb));
    let (phi, d) = rotation_about(v1, v2, u);
    let Some([dphi_v1, dphi_v2, dphi_u]) = d else {
        return (phi, [[0.0; 3]; 8]);
    };

    // v1 = b1 - a1, v2 = b2 - a2, u = (hi_a + hi_b)/2 - (lo_a + lo_b)/2
    let half = scale(dphi_u, 0.5);
    let neg_half = scale(half, -1.0);
    let g = [
        scale(dphi_v1, -1.0), // a1
        dphi_v1,              // b1
        scale(dphi_v2, -1.0), // a2
        dphi_v2,              // b2
        neg_half,             // lo_a
        neg_half,             // lo_b
        half,                 // hi_a
        half,                 // hi_b
    ];
    (phi, g)
}

/// Restraint on per-step twist, resting at the built geometry; `under_penalty > 1` stiffens
/// the undertwist side, so a stack absorbing phase error prefers to overwind.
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
    /// Which chord the rung rotation is measured about.
    pub axis: TwistAxis,
    /// Chord end pairs `(lo, hi)` per step; empty under [`TwistAxis::Midpoint`].
    pub chords: Vec<((usize, usize), (usize, usize))>,
    /// Per-step stiffness factor: `1 / gain^2` of the observable for the step's stack
    /// ([`short_stack_gain`]); all 1.0 under [`TwistAxis::Midpoint`].
    pub k_scale: Vec<f64>,
    /// Band the harmonic holds inside; `None` is the unbounded quadratic (`twist_band = false`).
    pub band: Option<TwistBand>,
}

impl TwistTerm {
    /// Build from the built geometry, measuring about the midpoint chord.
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
        let phi0 = steps.iter().map(|&s| phi_and_grad(pos_built, s).0).collect();
        Self {
            steps,
            k: k * scale_factor,
            phi0,
            n_nt: pos_built.len(),
            under_penalty,
            axis: TwistAxis::Midpoint,
            chords: Vec::new(),
            k_scale: Vec::new(),
            band: None,
        }
    }

    /// Build from the built geometry about the chosen chord; `k` is that observable's stiffness
    /// ([`K_TWIST`] or [`K_TWIST_ONE_TURN`]). `band`'s wall stiffness takes the same
    /// `scale_factor` as `k`, so the ratio the wall is derived from holds.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn with_axis(
        pos_built: &Positions,
        segments: &[Vec<(usize, usize)>],
        k: f64,
        exclude_pairs: &[(usize, usize)],
        min_bp: usize,
        scale_factor: f64,
        under_penalty: f64,
        axis: TwistAxis,
        band: Option<TwistBand>,
    ) -> Self {
        let band = band.map(|b| TwistBand { k_wall: b.k_wall * scale_factor, ..b });
        debug_assert!(
            band.is_none_or(|b| b.k_wall > k * scale_factor),
            "the band's wall stiffness must exceed the harmonic's or the continuation is not monotone"
        );
        match axis {
            TwistAxis::Midpoint => Self {
                band,
                ..Self::new(
                    pos_built,
                    segments,
                    k,
                    exclude_pairs,
                    min_bp,
                    scale_factor,
                    under_penalty,
                )
            },
            TwistAxis::OneTurn => {
                let with_len = one_turn_steps_with_len(segments, exclude_pairs, min_bp);
                let phi0 =
                    with_len.iter().map(|&(s, _)| phi_and_grad_one_turn(pos_built, s).0).collect();
                let steps = with_len.iter().map(|&((s, _, _), _)| s).collect();
                let chords = with_len.iter().map(|&((_, lo, hi), _)| (lo, hi)).collect();
                let k_scale = with_len.iter().map(|&(_, n)| short_stack_gain(n).powi(-2)).collect();
                Self {
                    steps,
                    k: k * scale_factor,
                    phi0,
                    n_nt: pos_built.len(),
                    under_penalty,
                    axis,
                    chords,
                    k_scale,
                    band,
                }
            }
        }
    }

    /// Append another term's steps, built with the same stiffness, observable and band on other
    /// stacks (or on other rest coordinates), so one term restrains both sets.
    pub fn append(&mut self, other: Self) {
        self.steps.extend(other.steps);
        self.phi0.extend(other.phi0);
        self.chords.extend(other.chords);
        self.k_scale.extend(other.k_scale);
    }

    /// Twist angle of step `idx` and its gradient as `(site, d(phi)/d(site))` slots; `n` slots are valid.
    fn step_phi_grad(&self, pos: &Positions, idx: usize) -> (f64, [(usize, Vec3); 8], usize) {
        let step = self.steps[idx];
        let mut slots = [(0usize, [0.0; 3]); 8];
        match self.axis {
            TwistAxis::Midpoint => {
                let (phi, g) = phi_and_grad(pos, step);
                let nts = [step.0, step.1, step.2, step.3];
                for (slot, (&nt, &gi)) in slots.iter_mut().zip(nts.iter().zip(g.iter())) {
                    *slot = (nt, gi);
                }
                (phi, slots, 4)
            }
            TwistAxis::OneTurn => {
                let (lo, hi) = self.chords[idx];
                let (phi, g) = phi_and_grad_one_turn(pos, (step, lo, hi));
                let nts = [step.0, step.1, step.2, step.3, lo.0, lo.1, hi.0, hi.1];
                for (slot, (&nt, &gi)) in slots.iter_mut().zip(nts.iter().zip(g.iter())) {
                    *slot = (nt, gi);
                }
                (phi, slots, 8)
            }
        }
    }

    /// Twist angle of step `idx`, radians.
    fn step_phi(&self, pos: &Positions, idx: usize) -> f64 {
        match self.axis {
            TwistAxis::Midpoint => phi_and_grad(pos, self.steps[idx]).0,
            TwistAxis::OneTurn => {
                let (lo, hi) = self.chords[idx];
                phi_and_grad_one_turn(pos, (self.steps[idx], lo, hi)).0
            }
        }
    }

    /// Gain of step `idx`'s observable against true twist: `k_scale` holds `1 / gain^2` for the
    /// one-turn chord, while the midpoint chord's gain sits in [`K_TWIST`].
    fn obs_gain(&self, idx: usize) -> f64 {
        match self.axis {
            TwistAxis::Midpoint => TWIST_OBS_GAIN,
            TwistAxis::OneTurn => self.k_scale.get(idx).copied().unwrap_or(1.0).sqrt().recip(),
        }
    }

    /// Steps whose deviation leaves the band, as `(undertwisted, overtwisted)`; zeros without a band.
    #[must_use]
    pub fn outside_band(&self, pos: &Positions) -> (usize, usize) {
        let Some(b) = self.band else { return (0, 0) };
        let mut out = (0, 0);
        for (i, d) in self.deviation_deg(pos).iter().enumerate() {
            let d = d.to_radians();
            if d.abs() > b.half_width(d) * self.obs_gain(i) {
                if d < 0.0 {
                    out.0 += 1;
                } else {
                    out.1 += 1;
                }
            }
        }
        out
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    /// Per-step twist in degrees (absolute, not the deviation).
    #[must_use]
    pub fn twist_deg(&self, pos: &Positions) -> Vec<f64> {
        (0..self.steps.len()).map(|i| self.step_phi(pos, i).to_degrees()).collect()
    }

    /// Per-step deviation from the built twist, wrapped to `(-180, 180]`, degrees.
    #[must_use]
    pub fn deviation_deg(&self, pos: &Positions) -> Vec<f64> {
        self.phi0
            .iter()
            .enumerate()
            .map(|(i, &p0)| {
                let d = self.step_phi(pos, i) - p0;
                d.sin().atan2(d.cos()).to_degrees()
            })
            .collect()
    }

    /// Energy and gradient, allocating the gradient (the solver uses [`Self::accumulate`]).
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer. The deviation is wrapped before
    /// squaring, and the asymmetric branch stays C1 at `d = 0`.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.steps.is_empty() {
            return 0.0;
        }
        let mut e = 0.0;
        for idx in 0..self.steps.len() {
            let (phi, slots, n) = self.step_phi_grad(pos, idx);
            let raw = phi - self.phi0[idx];
            let d = raw.sin().atan2(raw.cos());
            let scale = self.k_scale.get(idx).copied().unwrap_or(1.0);
            let k_step = self.k * scale;
            let kk = if d < 0.0 { k_step * self.under_penalty } else { k_step };
            let (e_step, de) = match self.band {
                None => (0.5 * kk * d * d, kk * d.abs()),
                Some(b) => {
                    // The gain carries the band edge and wall stiffness into this step's coordinate (edge UP by
                    // the gain, stiffness DOWN by its square); read from the gain, not `k_scale`, which is empty
                    // under the midpoint chord.
                    let gain = self.obs_gain(idx);
                    let kw =
                        b.k_wall / (gain * gain) * if d < 0.0 { self.under_penalty } else { 1.0 };
                    banded(d, kk, b.half_width(d) * gain, kw)
                }
            };
            e += e_step;
            let coef = de * d.signum();
            // Slots sharing a site (a chord end on a rung pair) sum, as the chain rule requires.
            for &(nt, dphi) in &slots[..n] {
                for c in 0..3 {
                    g[nt * 3 + c] += coef * dphi[c];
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
#[path = "../tests/solve_twist.rs"]
mod tests;
