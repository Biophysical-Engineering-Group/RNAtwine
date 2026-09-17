//! Per-step twist restraint: rests at the built twist, pays a harmonic penalty for deviation.
//!
//! Without this term an `n`-bp stack truss retains `n - 2` internal
//! zero-energy modes, including coherent over/under-twist.
//!
//! Two observables, chosen by [`TwistAxis`]: the rung rotation about a chord
//! spanning one A-form turn of midpoints (`OneTurn`, the adopted one, stiffness
//! [`K_TWIST_ONE_TURN`], floor [`MIN_ONE_TURN_BP`]), or about the chord between
//! the step's two rung midpoints (`Midpoint`, the legacy one, stiffness [`K_TWIST`]).
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::{cross, scale};
use crate::{Error, Result};

/// Rise per base pair, nm — the A-form step used throughout this crate.
pub const RISE_NM: f64 = 0.281;

/// dsRNA torsional modulus, pN*nm^2.
pub const C_TORSION: f64 = 428.0;

/// Gain of the measured twist observable relative to true helical twist.
///
/// Only the gain affects energy, not the absolute offset - reading between midpoint axes over-reads by this fixed factor.
pub const TWIST_OBS_GAIN: f64 = 1.4312;

/// Per-step twist stiffness, pN*nm/rad^2.
///
/// Calibrated in the observable's own coordinate: `k = (C/h) / GAIN^2`; omitting `GAIN^2` makes the term too stiff by that factor and must not be dropped.
pub const K_TWIST: f64 = (C_TORSION / RISE_NM) / (TWIST_OBS_GAIN * TWIST_OBS_GAIN);

/// Per-step twist stiffness for the one-turn-chord observable, pN*nm/rad^2.
///
/// That observable has unit gain against true helical twist, so `k = C/h` with no gain correction.
pub const K_TWIST_ONE_TURN: f64 = C_TORSION / RISE_NM;

/// Steps spanned by the one-turn axis chord: eleven A-form steps make one turn, so the midpoint spiral cancels along the chord.
pub const ONE_TURN_STEPS: usize = 11;

/// Shortest stack the one-turn observable restrains at unit gain, base pairs.
///
/// Below this the chord is too short for the spiral to cancel and the axis error grows sharply, as in `curl::MIN_AXIS_BP`; such a stack is restrained about its whole-stack chord with the gain of [`short_stack_gain`] folded into its stiffness.
pub const MIN_ONE_TURN_BP: usize = 8;

/// Shortest stack the whole-stack chord restrains, base pairs.
///
/// A 3-bp stack's chord spans two steps and reads a rigid twist at gain 1.158; it is left to the midpoint mode's floor, unrestrained here.
pub const MIN_SHORT_STACK_BP: usize = 4;

/// Gain of the whole-stack-chord observable against true helical twist for stacks of
/// 4, 5, 6 and 7 bp, in that order.
///
/// Mean over the stack's steps of the change read for a rigid 1 deg/step twist of an ideal
/// A-form helix (radius 0.9 nm, 32.73 deg/step, the `off_axis_helix` of the twist tests):
/// per-step spread 0.98-1.18 (4 bp), 0.87-1.08 (5), 0.88-1.06 (6), 0.94-1.00 (7); the same
/// helix reads 34.24 / 33.43 / 32.89 / 32.64 deg/step against 32.73 at built. A stack of
/// [`MIN_ONE_TURN_BP`] or more has gain 0.995-1.009 and is left at unit gain.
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
    /// The chord between the step's two rung midpoints. The legacy observable, the one
    /// the Python references were generated under.
    Midpoint,
    /// The chord between rung midpoints [`ONE_TURN_STEPS`] steps apart, centred on the step.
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

/// Minimum stack length to restrain, base pairs.
///
/// A 1-bp "stack" has no step; 2 bp gives a step with a poorly defined axis.
pub const MIN_STACK_BP: usize = 3;

/// Perpendicular rung length below which a step is degenerate and exerts no force, nm.
///
/// Below this the rung is effectively parallel to the axis, twist is undefined, and the analytic gradient diverges.
pub const TWIST_DEGENERATE_PERP_NM: f64 = 0.005;

/// Asymmetry between under- and overtwist; `1.0` is the symmetric harmonic.
///
/// Multiplies the undertwist side only - undertwisting opens backbone separation while overtwist merely shortens the helix, so the two are not equivalent.
pub const TWIST_UNDER_PENALTY: f64 = 1.0;

/// Half-width of the harmonic band on the UNDERTWIST side, degrees of true twist.
///
/// Measured: per-step twist of every in-stack base-pair step of two deposited RNA
/// origami (391 steps, [`crate::model::helixfit::fit_segment`]'s derived axis) has median
/// 33.176 deg/step and 1st/99th percentiles 29.075/41.116. The band is that central 98%
/// interval expressed about the deposit median, which is the convention
/// [`crate::pipeline::covalent_wall_band`] uses for the covalent step envelope, and it is
/// applied the same way: as a deviation from the step's own rest. The model's ideal
/// 32.730 sits 0.446 deg below that median, so centring on the ideal instead would move
/// either edge by less than half a degree.
///
/// The spread is ASYMMETRIC, and the asymmetry is the physics: a deposited origami duplex
/// overtwists nearly twice as far as it undertwists. The thermal figure
/// `sqrt(kT h / C_TORSION)` = 3.0372 deg/step ([`crate::solve::curvature`]'s conditioning
/// taper uses it) is the free-dsRNA one-sigma, 1.35x narrower than this side of the band —
/// the same order, so the band does not forbid a thermal fluctuation.
pub const TWIST_BAND_UNDER_DEG: f64 = 4.10;

/// Half-width of the harmonic band on the OVERTWIST side, degrees of true twist.
///
/// The 99th percentile of the same 391 deposited steps, about the same median; see
/// [`TWIST_BAND_UNDER_DEG`] for the measurement. Nearly twice the undertwist side.
pub const TWIST_BAND_OVER_DEG: f64 = 7.94;

/// `d(diagB)/d(twist)` of an ideal A-form step, nm per radian.
///
/// The bend-sensitive cross-diagonal is the coordinate a base-pair step unwinds along:
/// six fixed distances make the step rigid, and of those only this diagonal changes at
/// first order with twist. Central difference of the ideal duplex's `diagB` at
/// [`crate::model::helixfit::AFORM_TWIST_DEG`]; the sign is dropped since only the square
/// enters. `the_diagonal_lever_is_the_ideal_duplexs_own_derivative` asserts it against
/// that geometry.
pub const DIAGB_PER_TWIST_NM: f64 = 0.514_384;

/// Per-step twist stiffness the term reaches one band half-width past the band edge,
/// pN*nm/rad^2.
///
/// Derived, not chosen, and by the rule [`crate::units::K_COVALENT_WALL`] already sets:
/// a deformation leaving its deposit-derived envelope costs what UNPAIRING costs. That
/// currency is the effective base-pair rung stiffness, and [`DIAGB_PER_TWIST_NM`]
/// transports it into the twist coordinate through the geometry that couples the two.
/// Reads 19844 pN*nm/rad^2, 13.03x [`K_TWIST_ONE_TURN`] — the model's standing defect is
/// the reverse of RNA's, charging 9.3x less to unwind a duplex than to unpair it.
///
/// Must exceed [`K_TWIST_ONE_TURN`] or the cubic continuation's coefficient turns
/// negative and the term stops being monotone; both are compile-time constants and
/// `the_wall_stiffness_exceeds_the_harmonic_one` asserts it.
pub const K_TWIST_WALL: f64 =
    crate::units::K_COVALENT_WALL * DIAGB_PER_TWIST_NM * DIAGB_PER_TWIST_NM;

/// Width multiplier of each stage the band is narrowed through before the final relax.
///
/// A continuation in the band's own coordinate, not in a stiffness — the shape
/// [`crate::solve::cageramp::DUPLEX_REST_STAGE_FRACTIONS`] uses for the same reason, that
/// what has to travel is a DISTANCE. Softening the wall instead does not work and was
/// measured doing so: with the wall's excess scaled 1e-3, 1e-2, 1e-1 the stages are
/// the plain harmonic, the structure reaches the ladders inside them, and restoring the
/// full wall then finds every ladder step a quarter of a turn outside the band. On the
/// 4251-nt design that run exits its final relax after ONE iteration at grad ratio
/// 1.2e-2 with 21 ladder stacks — worse than no band, and the same exit the curvature
/// wall shipped off for.
///
/// The first stage's undertwist edge is `8 * 4.10` = 32.80 deg, 0.07 deg above
/// [`crate::model::helixfit::AFORM_TWIST_DEG`] = 32.730: a step cannot undertwist further than
/// its own twist without counter-winding, so stage one bands nothing the model can
/// reach and is the unbanded term. Each stage then halves, so no stage finds a step more
/// than its own half-width outside the band.
pub const TWIST_BAND_RAMP_WIDTHS: [f64; 3] = [8.0, 4.0, 2.0];

/// Iteration cap of one band continuation stage. A stage is a warm start, not a result.
pub const TWIST_BAND_RAMP_STAGE_MAXITER: usize = 3000;

/// The band a step's twist stays harmonic inside, and the stiffness it reaches beyond.
///
/// Half-widths are TRUE twist; a step whose observable has gain `g` measures them at
/// `g * w`, so the band and the stiffness transform together and one construction serves
/// both [`TwistAxis`] observables.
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

/// Energy and `dE/d|d|` of one step's deviation `d` at stiffness `k`, banded at
/// half-width `w` with wall stiffness `k_wall`.
///
/// Inside the band this is the plain harmonic. Beyond it the stiffness rises LINEARLY in
/// the overshoot, from `k` at the edge to `k_wall` one half-width out, which makes the
/// energy a cubic in the overshoot and the join C2: value, slope and curvature all match
/// the harmonic's at the edge. No clamp and no kink, so the gradient stays finite and
/// smooth everywhere — a one-sided barrier with a jump in either is what made the
/// curvature wall unsearchable.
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
    /// Iterations the stage took.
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

/// Base-pair steps to restrain.
///
/// `exclude_pairs` drops steps touching an unclosed kissing-loop pair, since welding one at built geometry would block it from closing.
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

/// Signed rotation from rung `v1` to rung `v2` about the chord `u`, and `d(phi)/d(v1, v2, u)`.
///
/// `None` gradient at a degenerate step (see [`TWIST_DEGENERATE_PERP_NM`]) - the force direction is undefined there, so do not use a reciprocal floor on `1/den` instead.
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

/// Twist angle of one step about its midpoint chord, and `d(phi)/d(position)` for its four nucleotides.
///
/// `grad` is all zero at a degenerate step (see [`TWIST_DEGENERATE_PERP_NM`]).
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

/// Pair indices `(lo, hi)` ending the one-turn chord for step `k` of an `n`-bp stack.
///
/// Centred on the step, `hi - lo = ONE_TURN_STEPS`, shifted to stay inside the stack; a stack shorter than a turn uses its whole chord. Requires `n >= 2`.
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

/// Base-pair steps to restrain about the one-turn chord.
///
/// As [`twist_steps`], with the stack floor raised to [`MIN_SHORT_STACK_BP`]: a stack of
/// [`MIN_ONE_TURN_BP`] or more measures about the one-turn chord, a shorter one about its
/// whole-stack chord ([`one_turn_chord`] clamps to the stack). `exclude_pairs` applies to
/// the rung pairs, not the chord ends.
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

/// Twist angle of one step about its one-turn chord, and `d(phi)/d(position)` for its eight sites.
///
/// `grad` is ordered `(a1, b1, a2, b2, lo_a, lo_b, hi_a, hi_b)`; a chord end may coincide with a rung pair, in which case the caller sums the two slots. All zero at a degenerate step.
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

/// Restraint on per-step twist, resting at the built geometry.
///
/// Harmonic by default; `under_penalty > 1` stiffens the undertwist side, so a stack absorbing phase error prefers to overwind.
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
    /// Band the harmonic holds inside; `None` is the unbounded quadratic, which is what
    /// the term was before the band existed and what `twist_band = false` reproduces.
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

    /// Build from the built geometry about the chosen chord.
    ///
    /// `k` is the stiffness for that observable ([`K_TWIST`] or [`K_TWIST_ONE_TURN`]); the caller picks it, since the two are calibrated in different coordinates.
    ///
    /// `band`'s wall stiffness takes the same `scale_factor` as `k`, so scaling the term
    /// scales the band's steepness with it and the ratio the wall is derived from holds.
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

    /// Gain of step `idx`'s observable against true twist.
    ///
    /// `k_scale` holds `1 / gain^2` for the one-turn chord, and the midpoint chord's gain
    /// sits in [`K_TWIST`] instead of in `k_scale`, so the two cases read differently.
    fn obs_gain(&self, idx: usize) -> f64 {
        match self.axis {
            TwistAxis::Midpoint => TWIST_OBS_GAIN,
            TwistAxis::OneTurn => self.k_scale.get(idx).copied().unwrap_or(1.0).sqrt().recip(),
        }
    }

    /// Steps whose deviation leaves the band, as `(undertwisted, overtwisted)`.
    ///
    /// Both zero when no band is set, which is not the same statement as "every step is
    /// inside a band": there is no band to be outside of.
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

    /// Number of restrained steps.
    #[must_use]
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    /// Whether the term restrains nothing.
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

    /// Energy and gradient, allocating the gradient.
    ///
    /// Convenience wrapper over [`Self::accumulate`]; the solver uses that directly with a reused buffer.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// The deviation is wrapped before squaring, so crossing `+/-pi` doesn't read as a full turn; the asymmetric branch stays C1 at `d = 0` since only curvature differs between sides.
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
                    // The observable's gain carries the band edge and the wall stiffness
                    // into the coordinate this step is measured in: a deviation reads
                    // `gain * d_true`, so an edge scales UP by the gain and a stiffness
                    // DOWN by its square, which is the same transform `k` itself took.
                    // Read from the gain and not from `k_scale`: under the one-turn chord
                    // the two agree (`k_scale = 1 / gain^2`), but the midpoint chord's
                    // gain sits in [`K_TWIST`] with `k_scale` left empty, and scaling the
                    // wall by that would leave it gain^2 = 2.05x too stiff.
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
