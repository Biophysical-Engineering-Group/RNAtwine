//! Per-step twist restraint: rests at the built twist, pays a harmonic penalty for deviation;
//! without it an `n`-bp stack truss keeps `n - 2` zero-energy modes, coherent twist among them.
//!
//! Two observables, by [`TwistAxis`]: rung rotation about a chord spanning one A-form turn
//! (`OneTurn`, adopted, [`K_TWIST_ONE_TURN`], floor [`MIN_ONE_TURN_BP`]) or about the step's
//! own midpoint chord (`Midpoint`, legacy, [`K_TWIST`]).
//!
//! Each step also carries its rise (refactor step R14; off with `helix_rise_k` and
//! `helix_rise_twist_k` both 0), rested at the built value:
//! `E = k_w/2 dw^2 + k_h/2 dh^2 + k_hw dh dw` ([`TwistTerm::k_h`],
//! [`TwistTerm::k_hw`]). On a stack of [`RISE_STENCIL_BP`] or more the rise is read on three
//! one-turn chords half a turn apart ([`rise_stencil`], [`stencil_rise`]), weighted so the 0.57 nm
//! bp-midpoint offsets cancel and a bend does not read as rise; a shorter stack reads its twist
//! chord's length over the steps it spans.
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

/// Length at and below which one of the three vectors a step's twist is read from leaves it
/// undefined, nm: either rung's component perpendicular to the chord, or the chord itself. A
/// step with any of the three this short is priced at its worst case ([`TwistTerm::e_max`]) and
/// exerts no force; `d(phi)/d(v)` is
/// `1/|v_perp|` for a rung and grows as `1/|u|` for the chord, so each is tapered on its own
/// length, not on a product another vector can hold up.
pub const TWIST_COND_LO_NM: f64 = 0.05;

/// Length at and above which each of the three is priced at full stiffness, nm: below every
/// rung's perpendicular length (0.328 nm at least) and every chord (0.248 nm at least) over
/// 136,632 rungs of the healthy regression and fixture geometries (relaxed, built and relaxed +
/// 0.05 nm), so none is tapered there; the steps tapered are rungs turned onto the chord (down to
/// 0.001 nm, on three 24-copy chains, a 24-tile tube and one fixture) and collapsed chords.
pub const TWIST_COND_HI_NM: f64 = 0.20;

/// Asymmetry between under- and overtwist (`1.0` symmetric), multiplying the undertwist side
/// only: undertwisting opens backbone separation, overtwist merely shortens the helix.
pub const TWIST_UNDER_PENALTY: f64 = 1.0;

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

/// Smoothstep taper on one vector's length, and its derivative: 0 at and below
/// [`TWIST_COND_LO_NM`], 1 at and above [`TWIST_COND_HI_NM`], C1 at both. Also the crossover
/// arms' ([`crate::solve::crossover::XO_ARM_COND_LO_NM`]).
pub(crate) fn cond_taper(len: f64) -> (f64, f64) {
    if len <= TWIST_COND_LO_NM {
        return (0.0, 0.0);
    }
    if len >= TWIST_COND_HI_NM {
        return (1.0, 0.0);
    }
    let span = TWIST_COND_HI_NM - TWIST_COND_LO_NM;
    let x = (len - TWIST_COND_LO_NM) / span;
    (x * x * (3.0 - 2.0 * x), 6.0 * x * (1.0 - x) / span)
}

/// One step's twist read: the angle, the weight its energy is priced at (the product of the
/// tapers on its two perpendicular rungs and its chord), and the gradient of each in the
/// read's `N` sites. Both gradients are zero where the weight is zero, and `dweight` is zero
/// where it is one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepRead<const N: usize> {
    /// Signed rotation from the first rung to the second about the chord, radians.
    pub phi: f64,
    /// Conditioning weight in `[0, 1]`.
    pub weight: f64,
    /// `d(phi)/d(site)`.
    pub dphi: [Vec3; N],
    /// `d(weight)/d(site)`.
    pub dweight: [Vec3; N],
}

/// Signed rotation from rung `v1` to `v2` about the chord `u`, its conditioning weight, and the
/// derivatives of both in `(v1, v2, u)`; zero derivatives at weight zero (do not substitute a
/// reciprocal floor on `1/den`).
pub(crate) fn rotation_about(v1: Vec3, v2: Vec3, u: Vec3) -> (f64, f64, [Vec3; 3], [Vec3; 3]) {
    let un = norm(u);
    let uh = scale(u, 1.0 / un);
    let cx = cross(v1, v2);
    let s = crate::geom::dot(uh, cx);
    let d1 = crate::geom::dot(v1, uh);
    let d2 = crate::geom::dot(v2, uh);
    let c = crate::geom::dot(v1, v2) - d1 * d2;
    let phi = s.atan2(c);

    // Each rung's component perpendicular to the chord, and the chord: the three lengths the
    // read is conditioned on.
    let p1 = sub(v1, scale(uh, d1));
    let p2 = sub(v2, scale(uh, d2));
    let (q1, q2) = (norm(p1), norm(p2));
    let (t1, dt1) = cond_taper(q1);
    let (t2, dt2) = cond_taper(q2);
    let (tu, dtu) = cond_taper(un);
    let weight = t1 * t2 * tu;
    let zero = [[0.0; 3]; 3];
    if weight == 0.0 {
        return (phi, 0.0, zero, zero);
    }

    // `den = |p1|^2 |p2|^2`, bounded below by `TWIST_COND_LO_NM^4` wherever the weight is not
    // zero.
    let den = s * s + c * c;
    let inv_den = 1.0 / den;
    let ds_v1 = cross(v2, uh);
    let ds_v2 = cross(uh, v1);
    let ds_uh = cx;
    let dc_v1 = sub(v2, scale(uh, d2));
    let dc_v2 = sub(v1, scale(uh, d1));
    let dc_uh = scale(crate::linalg::add(scale(v2, d1), scale(v1, d2)), -1.0);
    let kk = c * inv_den;
    let ll = s * inv_den;
    let comb = |dsx: Vec3, dcx: Vec3| -> Vec3 {
        [kk * dsx[0] - ll * dcx[0], kk * dsx[1] - ll * dcx[1], kk * dsx[2] - ll * dcx[2]]
    };
    let dphi_v1 = comb(ds_v1, dc_v1);
    let dphi_v2 = comb(ds_v2, dc_v2);
    let dphi_uh = comb(ds_uh, dc_uh);
    // uh = u/|u|  ->  d/du = (I - uh uh^T)/|u|
    let proj = crate::geom::dot(dphi_uh, uh);
    let dphi_u = scale(sub(dphi_uh, scale(uh, proj)), 1.0 / un);
    let dphi = [dphi_v1, dphi_v2, dphi_u];
    if weight == 1.0 {
        return (phi, 1.0, dphi, zero);
    }

    // d|p|/dv = p/|p|; d|p|/du = -(v . uh) p / (|p| |u|) (p is perpendicular to uh); d|u|/du = uh.
    let (w1, w2, wu) = (dt1 * t2 * tu, t1 * dt2 * tu, t1 * t2 * dtu);
    let dw_v1 = scale(p1, w1 / q1);
    let dw_v2 = scale(p2, w2 / q2);
    let dw_u = crate::linalg::add(
        crate::linalg::add(scale(p1, -w1 * d1 / (q1 * un)), scale(p2, -w2 * d2 / (q2 * un))),
        scale(uh, wu),
    );
    (phi, weight, dphi, [dw_v1, dw_v2, dw_u])
}

/// Half the difference of two pair midpoints, `mid(hi) - mid(lo)`, from four site rows.
fn midpoint_chord(lo_a: Vec3, lo_b: Vec3, hi_a: Vec3, hi_b: Vec3) -> Vec3 {
    [
        0.5 * (hi_a[0] + hi_b[0]) - 0.5 * (lo_a[0] + lo_b[0]),
        0.5 * (hi_a[1] + hi_b[1]) - 0.5 * (lo_a[1] + lo_b[1]),
        0.5 * (hi_a[2] + hi_b[2]) - 0.5 * (lo_a[2] + lo_b[2]),
    ]
}

/// Site gradients of a read whose rungs are `b - a` for each pair and whose chord is
/// `mid(hi) - mid(lo)`: `-d/dv1, d/dv1, -d/dv2, d/dv2` on the rung sites and `-+ d/du / 2` on
/// the chord ends, in the order [`phi_and_grad`] (chord ends on the rung pairs, summed) or
/// [`phi_and_grad_one_turn`] (chord ends as four more slots) uses.
fn midpoint_sites(d: [Vec3; 3]) -> [Vec3; 4] {
    let [dv1, dv2, du] = d;
    // v1 = b1 - a1, v2 = b2 - a2, u = (a2 + b2)/2 - (a1 + b1)/2
    let half = scale(du, 0.5);
    [
        scale(crate::linalg::add(dv1, half), -1.0), // a1: -dphi_v1 - half
        sub(dv1, half),                             // b1
        sub(half, dv2),                             // a2: -dphi_v2 + half
        crate::linalg::add(dv2, half),              // b2
    ]
}

/// As [`midpoint_sites`] for the one-turn read's eight sites
/// `(a1, b1, a2, b2, lo_a, lo_b, hi_a, hi_b)`.
fn one_turn_sites(d: [Vec3; 3]) -> [Vec3; 8] {
    let [dv1, dv2, du] = d;
    // v1 = b1 - a1, v2 = b2 - a2, u = (hi_a + hi_b)/2 - (lo_a + lo_b)/2
    let half = scale(du, 0.5);
    let neg_half = scale(half, -1.0);
    [
        scale(dv1, -1.0), // a1
        dv1,              // b1
        scale(dv2, -1.0), // a2
        dv2,              // b2
        neg_half,         // lo_a
        neg_half,         // lo_b
        half,             // hi_a
        half,             // hi_b
    ]
}

/// Twist read of one step about its midpoint chord, with gradients for its four nucleotides
/// (all zero where the weight is).
#[must_use]
pub fn phi_and_grad(pos: &Positions, step: TwistStep) -> StepRead<4> {
    let (i_a1, i_b1, i_a2, i_b2) = step;
    let (a1, b1, a2, b2) = (pos.row(i_a1), pos.row(i_b1), pos.row(i_a2), pos.row(i_b2));
    let v1 = sub(b1, a1);
    let v2 = sub(b2, a2);
    let u = midpoint_chord(a1, b1, a2, b2);
    let (phi, weight, dphi, dweight) = rotation_about(v1, v2, u);
    StepRead { phi, weight, dphi: midpoint_sites(dphi), dweight: midpoint_sites(dweight) }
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

/// Weight of the step's own one-turn chord in the offset-cancelling rise read; the two chords
/// 5 and 6 steps on share the rest equally. `cos(d/2) / (1 + cos(d/2))` at the A-form twist
/// `d = 32.73 deg`: the 5- and 6-step chords' bp-midpoint offsets sit 163.6 and 196.4 deg round
/// the axis from the first chord's and sum to `-2 cos(d/2)` of it, so the weighted offsets
/// cancel and a bend's first-order stretch of an off-axis chord drops out of the read.
pub const RISE_CANCEL_ALPHA: f64 = 0.4897;

/// Largest relative difference between a step's built rise read and the same read on the
/// ideal A-form duplex for the rise part to restrain it (refactor step R14). Built
/// reads are bimodal: helical ones within 2-15% of ideal (drawn, imported, short-stack chords),
/// and one-turn chords on stacks merged across a seam drawn with a gap, +40% to +880%.
pub const RISE_HELICAL_TOL: f64 = 0.2;

/// Shortest stack read on the offset-cancelling stencil, bp: three one-turn chords, the last
/// starting 6 steps on, span 17 steps. A shorter stack reads its twist chord's length.
pub const RISE_STENCIL_BP: usize = ONE_TURN_STEPS + 7;

/// Pair indices of the offset-cancelling rise read for step `k` of an `n`-bp stack:
/// `[lo0, hi0, lo1, hi1, lo2, hi2]` for the chords `(i, i+11)`, `(i+5, i+16)`, `(i+6, i+17)`,
/// the 17-step stencil centred on step `k`'s one-turn chord and shifted inside the stack;
/// `None` below [`RISE_STENCIL_BP`].
#[must_use]
pub fn rise_stencil(k: usize, n: usize) -> Option<[usize; 6]> {
    if n < RISE_STENCIL_BP {
        return None;
    }
    let (lo, _) = one_turn_chord(k, n);
    let i = lo.saturating_sub(3).min(n - RISE_STENCIL_BP);
    let t = ONE_TURN_STEPS;
    Some([i, i + t, i + 5, i + 5 + t, i + 6, i + 6 + t])
}

/// Offset-cancelling rise read on the stencil's three chords ([`rise_stencil`], as pairs):
/// `(alpha |u0| + (1 - alpha)/2 (|u1| + |u2|)) / 11`, nm, `alpha` [`RISE_CANCEL_ALPHA`], and
/// `(site, d(rise)/d(site))` for the twelve chord-end sites.
#[must_use]
pub fn stencil_rise(pos: &Positions, st: &[(usize, usize); 6]) -> (f64, [(usize, Vec3); 12]) {
    let side = 0.5 * (1.0 - RISE_CANCEL_ALPHA);
    let w = [RISE_CANCEL_ALPHA, side, side];
    #[allow(clippy::cast_precision_loss)]
    let span = ONE_TURN_STEPS as f64;
    let mut h = 0.0;
    let mut slots = [(0usize, [0.0; 3]); 12];
    for c in 0..3 {
        let (lo, hi) = (st[2 * c], st[2 * c + 1]);
        let (r, d) = chord_rise(pos.row(lo.0), pos.row(lo.1), pos.row(hi.0), pos.row(hi.1), span);
        h += w[c] * r;
        for (s, (&nt, dv)) in [lo.0, lo.1, hi.0, hi.1].iter().zip(d).enumerate() {
            slots[4 * c + s] = (nt, scale(dv, w[c]));
        }
    }
    (h, slots)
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
    one_turn_steps_with_stencil(segments, exclude_pairs, min_bp)
        .into_iter()
        .map(|(s, n, _)| (s, n))
        .collect()
}

/// The offset-cancelling rise stencil of one step, as pairs ([`rise_stencil`]).
pub type RiseStencil = [(usize, usize); 6];

/// [`one_turn_steps_with_len`] with each step's rise stencil ([`rise_stencil`]; `None` on a
/// stack shorter than [`RISE_STENCIL_BP`]).
#[must_use]
pub fn one_turn_steps_with_stencil(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    min_bp: usize,
) -> Vec<(ChordStep, usize, Option<RiseStencil>)> {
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
            let st = rise_stencil(k, seg.len()).map(|ix| ix.map(|i| seg[i]));
            out.push((((a1, b1, a2, b2), seg[lo], seg[hi]), seg.len(), st));
        }
    }
    out
}

/// Twist read of one step about its one-turn chord, with gradients for its eight sites
/// `(a1, b1, a2, b2, lo_a, lo_b, hi_a, hi_b)`; coinciding slots are summed by the caller.
#[must_use]
pub fn phi_and_grad_one_turn(pos: &Positions, step: ChordStep) -> StepRead<8> {
    let ((i_a1, i_b1, i_a2, i_b2), (i_la, i_lb), (i_ha, i_hb)) = step;
    let (a1, b1, a2, b2) = (pos.row(i_a1), pos.row(i_b1), pos.row(i_a2), pos.row(i_b2));
    let v1 = sub(b1, a1);
    let v2 = sub(b2, a2);
    let u = midpoint_chord(pos.row(i_la), pos.row(i_lb), pos.row(i_ha), pos.row(i_hb));
    let (phi, weight, dphi, dweight) = rotation_about(v1, v2, u);
    StepRead { phi, weight, dphi: one_turn_sites(dphi), dweight: one_turn_sites(dweight) }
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
    /// Rise stiffness, pN/nm: `k_h/2 (h - h0)^2` per step, `h` the offset-cancelling read on
    /// the step's [`Self::rise_stencil`], or without one the chord's length over the steps it
    /// spans ([`Self::span`]). 0 (off) unless `helix_rise_k` is set.
    pub k_h: f64,
    /// Rise-twist coupling, pN/rad: `k_hw (h - h0) (phi - phi0)` per step. 0 (off) unless
    /// `helix_rise_twist_k` is set.
    pub k_hw: f64,
    /// Built rise per step, nm (read as [`Self::k_h`]'s `h`).
    pub h0: Vec<f64>,
    /// Steps each step's chord spans: 1 under [`TwistAxis::Midpoint`], `hi - lo` under
    /// [`TwistAxis::OneTurn`].
    pub span: Vec<f64>,
    /// Per step, the offset-cancelling rise stencil ([`rise_stencil`]) its rise is read on, or
    /// `None` to read the twist chord's length over [`Self::span`] (a stack shorter than
    /// [`RISE_STENCIL_BP`], or [`TwistAxis::Midpoint`]).
    pub rise_stencil: Vec<Option<RiseStencil>>,
    /// Per step, whether the rise part restrains it (all `true` as built). The pipeline turns it
    /// off on a step whose rise read leaves one cWW segment (across a seam or a joint), where
    /// the chord is not a helix rise.
    pub rise_on: Vec<bool>,
    /// Steps whose rise part the pipeline's helical gate turned off ([`RISE_HELICAL_TOL`]).
    /// Never silent: the run log and its provenance print it ([`Self::rise_summary`]).
    pub rise_masked: usize,
    /// Motif re-rests that kept a step's incoming rise rest because its rise read reaches past
    /// the motif. Printed with [`Self::rise_masked`].
    pub rise_motif_kept: usize,
}

/// Rise read on a chord between pair midpoints `lo` and `hi`, `span` steps apart: `|u| / span`,
/// and `d(rise)/d(site)` for `(lo_a, lo_b, hi_a, hi_b)`. Zero gradient on a collapsed chord.
#[must_use]
pub fn chord_rise(lo_a: Vec3, lo_b: Vec3, hi_a: Vec3, hi_b: Vec3, span: f64) -> (f64, [Vec3; 4]) {
    let u = midpoint_chord(lo_a, lo_b, hi_a, hi_b);
    let un = norm(u);
    if un == 0.0 {
        return (0.0, [[0.0; 3]; 4]);
    }
    let d = scale(u, 0.5 / (un * span));
    (un / span, [scale(d, -1.0), scale(d, -1.0), d, d])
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
        let phi0 = steps.iter().map(|&s| phi_and_grad(pos_built, s).phi).collect();
        let n = steps.len();
        let mut t = Self {
            steps,
            k: k * scale_factor,
            phi0,
            n_nt: pos_built.len(),
            under_penalty,
            axis: TwistAxis::Midpoint,
            chords: Vec::new(),
            k_scale: Vec::new(),
            k_h: 0.0,
            k_hw: 0.0,
            h0: vec![0.0; n],
            span: vec![1.0; n],
            rise_stencil: vec![None; n],
            rise_on: vec![true; n],
            rise_masked: 0,
            rise_motif_kept: 0,
        };
        for i in 0..n {
            t.h0[i] = t.step_rise(pos_built, i);
        }
        t
    }

    /// Build from the built geometry about the chosen chord; `k` is that observable's stiffness
    /// ([`K_TWIST`] or [`K_TWIST_ONE_TURN`]).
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
    ) -> Self {
        match axis {
            TwistAxis::Midpoint => Self::new(
                pos_built,
                segments,
                k,
                exclude_pairs,
                min_bp,
                scale_factor,
                under_penalty,
            ),
            TwistAxis::OneTurn => {
                let with_st = one_turn_steps_with_stencil(segments, exclude_pairs, min_bp);
                let phi0 = with_st
                    .iter()
                    .map(|&(s, _, _)| phi_and_grad_one_turn(pos_built, s).phi)
                    .collect();
                let steps = with_st.iter().map(|&((s, _, _), _, _)| s).collect();
                let chords = with_st.iter().map(|&((_, lo, hi), _, _)| (lo, hi)).collect();
                let k_scale =
                    with_st.iter().map(|&(_, n, _)| short_stack_gain(n).powi(-2)).collect();
                let rise_stencil = with_st.iter().map(|&(_, _, st)| st).collect();
                // `one_turn_chord`: `hi - lo` is a turn, or the whole stack when shorter.
                #[allow(clippy::cast_precision_loss)]
                let span: Vec<f64> =
                    with_st.iter().map(|&(_, n, _)| ONE_TURN_STEPS.min(n - 1) as f64).collect();
                let m = span.len();
                let mut t = Self {
                    steps,
                    k: k * scale_factor,
                    phi0,
                    n_nt: pos_built.len(),
                    under_penalty,
                    axis,
                    chords,
                    k_scale,
                    k_h: 0.0,
                    k_hw: 0.0,
                    h0: vec![0.0; m],
                    span,
                    rise_stencil,
                    rise_on: vec![true; m],
                    rise_masked: 0,
                    rise_motif_kept: 0,
                };
                for i in 0..m {
                    t.h0[i] = t.step_rise(pos_built, i);
                }
                t
            }
        }
    }

    /// Append another term's steps, built with the same stiffness and observable on other
    /// stacks (or on other rest coordinates), so one term restrains both sets.
    pub fn append(&mut self, other: Self) {
        self.steps.extend(other.steps);
        self.phi0.extend(other.phi0);
        self.chords.extend(other.chords);
        self.k_scale.extend(other.k_scale);
        self.h0.extend(other.h0);
        self.span.extend(other.span);
        self.rise_stencil.extend(other.rise_stencil);
        self.rise_on.extend(other.rise_on);
        self.rise_masked += other.rise_masked;
        self.rise_motif_kept += other.rise_motif_kept;
    }

    /// One line on the rise part for the run log and the provenance, `None` while it is off:
    /// how many steps carry it, on the stencil and on the chord fallback, how many the helical
    /// gate masked and how many motif re-rests kept the incoming rise rest.
    #[must_use]
    pub fn rise_summary(&self) -> Option<String> {
        if !self.has_rise() {
            return None;
        }
        let on: Vec<usize> = (0..self.len()).filter(|&i| self.step_has_rise(i)).collect();
        let st = on.iter().filter(|&&i| matches!(self.rise_stencil.get(i), Some(Some(_)))).count();
        let s = format!(
            "{} of {} twist step(s) carry the rise part ({} on the offset-cancelling stencil, {} on \
             the chord fallback); {} masked by the helical gate (built rest more than {:.0}% off \
             the ideal read); {} motif re-rest(s) kept the incoming rise rest",
            on.len(),
            self.len(),
            st,
            on.len() - st,
            self.rise_masked,
            100.0 * RISE_HELICAL_TOL,
            self.rise_motif_kept
        );
        Some(s)
    }

    /// Rest step `idx` on `pos` instead of the coordinates it was built on: its twist and its
    /// rise (a caged motif's template rows).
    pub fn rest_on(&mut self, idx: usize, pos: &Positions) {
        self.phi0[idx] = self.step_phi(pos, idx);
        self.h0[idx] = self.step_rise(pos, idx);
    }

    /// The chord step `idx` reads its twist about, as its end pairs.
    fn chord_ends(&self, idx: usize) -> ((usize, usize), (usize, usize)) {
        match self.axis {
            TwistAxis::Midpoint => {
                let (a1, b1, a2, b2) = self.steps[idx];
                ((a1, b1), (a2, b2))
            }
            TwistAxis::OneTurn => self.chords[idx],
        }
    }

    /// Rise of step `idx`, nm: the offset-cancelling read on its stencil, or (no stencil) its
    /// chord's length over [`Self::span`].
    #[must_use]
    pub fn step_rise(&self, pos: &Positions, idx: usize) -> f64 {
        self.rise_read(pos, idx).0
    }

    /// Rise of step `idx` and `(site, d(rise)/d(site))` slots; `n` slots are valid (12 on a
    /// stencil, 4 on a chord).
    fn rise_read(&self, pos: &Positions, idx: usize) -> (f64, [(usize, Vec3); 12], usize) {
        if let Some(Some(st)) = self.rise_stencil.get(idx) {
            let (h, slots) = stencil_rise(pos, st);
            return (h, slots, 12);
        }
        let ((la, lb), (ha, hb)) = self.chord_ends(idx);
        let span = self.span.get(idx).copied().unwrap_or(1.0);
        let (h, d) = chord_rise(pos.row(la), pos.row(lb), pos.row(ha), pos.row(hb), span);
        let mut slots = [(0usize, [0.0; 3]); 12];
        for (k, (&nt, dv)) in [la, lb, ha, hb].iter().zip(d).enumerate() {
            slots[k] = (nt, dv);
        }
        (h, slots, 4)
    }

    /// The base pairs step `idx`'s rise read touches: its rise stencil's pairs, or (no stencil)
    /// its chord ends.
    #[must_use]
    pub fn rise_pairs(&self, idx: usize) -> Vec<(usize, usize)> {
        if let Some(Some(st)) = self.rise_stencil.get(idx) {
            return st.to_vec();
        }
        let (lo, hi) = self.chord_ends(idx);
        vec![lo, hi]
    }

    /// Whether step `idx` carries the rise part: it is on ([`Self::has_rise`]) and the step's
    /// read is not masked off ([`Self::rise_on`]).
    #[must_use]
    pub fn step_has_rise(&self, idx: usize) -> bool {
        self.has_rise() && self.rise_on.get(idx).copied().unwrap_or(true)
    }

    /// Every base pair step `idx`'s twist and rise reads touch: its two rung pairs, its chord
    /// ends and its rise stencil's pairs.
    #[must_use]
    pub fn read_pairs(&self, idx: usize) -> Vec<(usize, usize)> {
        let (a1, b1, a2, b2) = self.steps[idx];
        let mut out = vec![(a1, b1), (a2, b2)];
        if self.axis == TwistAxis::OneTurn {
            let (lo, hi) = self.chords[idx];
            out.extend([lo, hi]);
        }
        if let Some(Some(st)) = self.rise_stencil.get(idx) {
            out.extend(st.iter().copied());
        }
        out
    }

    /// Whether the rise part is on.
    #[must_use]
    pub fn has_rise(&self) -> bool {
        self.k_h != 0.0 || self.k_hw != 0.0
    }

    /// Energy of the rise part alone (`k_h/2 dh^2 + k_hw dh dw`, weighted as the step is), for
    /// reports; 0 when it is off.
    #[must_use]
    pub fn rise_energy(&self, pos: &Positions) -> f64 {
        if !self.has_rise() {
            return 0.0;
        }
        let mut e = 0.0;
        for idx in 0..self.steps.len() {
            let (phi, weight, _, _) = self.step_phi_grad(pos, idx);
            if weight == 0.0 {
                continue;
            }
            if !self.step_has_rise(idx) {
                continue;
            }
            let raw = phi - self.phi0[idx];
            let d = raw.sin().atan2(raw.cos());
            let dh = self.step_rise(pos, idx) - self.h0[idx];
            e += weight * (0.5 * self.k_h * dh * dh + self.k_hw * dh * d);
        }
        e
    }

    /// Twist read of step `idx`: its angle, its weight, and `(site, d(phi)/d(site),
    /// d(weight)/d(site))` slots; `n` slots are valid.
    fn step_phi_grad(
        &self,
        pos: &Positions,
        idx: usize,
    ) -> (f64, f64, [(usize, Vec3, Vec3); 8], usize) {
        let step = self.steps[idx];
        let mut slots = [(0usize, [0.0; 3], [0.0; 3]); 8];
        match self.axis {
            TwistAxis::Midpoint => {
                let r = phi_and_grad(pos, step);
                let nts = [step.0, step.1, step.2, step.3];
                for (k, slot) in slots.iter_mut().take(4).enumerate() {
                    *slot = (nts[k], r.dphi[k], r.dweight[k]);
                }
                (r.phi, r.weight, slots, 4)
            }
            TwistAxis::OneTurn => {
                let (lo, hi) = self.chords[idx];
                let r = phi_and_grad_one_turn(pos, (step, lo, hi));
                let nts = [step.0, step.1, step.2, step.3, lo.0, lo.1, hi.0, hi.1];
                for (k, slot) in slots.iter_mut().enumerate() {
                    *slot = (nts[k], r.dphi[k], r.dweight[k]);
                }
                (r.phi, r.weight, slots, 8)
            }
        }
    }

    /// Twist angle of step `idx`, radians.
    fn step_phi(&self, pos: &Positions, idx: usize) -> f64 {
        match self.axis {
            TwistAxis::Midpoint => phi_and_grad(pos, self.steps[idx]).phi,
            TwistAxis::OneTurn => {
                let (lo, hi) = self.chords[idx];
                phi_and_grad_one_turn(pos, (self.steps[idx], lo, hi)).phi
            }
        }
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

    /// Steps at a conditioning barrier ([`crate::solve::barrier`]): a rung's length
    /// perpendicular to the chord, or the chord's, under [`TWIST_COND_HI_NM`].
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new("twist");
        for idx in 0..self.steps.len() {
            let (i_a1, i_b1, i_a2, i_b2) = self.steps[idx];
            let (a1, b1, a2, b2) = (pos.row(i_a1), pos.row(i_b1), pos.row(i_a2), pos.row(i_b2));
            let (v1, v2) = (sub(b1, a1), sub(b2, a2));
            let u = match self.axis {
                TwistAxis::Midpoint => midpoint_chord(a1, b1, a2, b2),
                TwistAxis::OneTurn => {
                    let (lo, hi) = self.chords[idx];
                    midpoint_chord(pos.row(lo.0), pos.row(lo.1), pos.row(hi.0), pos.row(hi.1))
                }
            };
            let un = norm(u);
            let (q1, q2) = if un > 0.0 {
                let uh = scale(u, 1.0 / un);
                let perp = |v: Vec3| norm(sub(v, scale(uh, crate::geom::dot(v, uh))));
                (perp(v1), perp(v2))
            } else {
                (0.0, 0.0)
            };
            let hi = TWIST_COND_HI_NM;
            t.record(&[("rung_perp_nm", q1, hi), ("rung_perp_nm", q2, hi), ("chord_nm", un, hi)]);
        }
        t.finish()
    }

    /// Energy and gradient, allocating the gradient (the solver uses [`Self::accumulate`]).
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// Step `idx`'s energy at the wrapped deviation `d` and `dE/d|d|`.
    fn step_energy(&self, idx: usize, d: f64) -> (f64, f64) {
        let scale = self.k_scale.get(idx).copied().unwrap_or(1.0);
        let k_step = self.k * scale;
        let kk = if d < 0.0 { k_step * self.under_penalty } else { k_step };
        (0.5 * kk * d * d, kk * d.abs())
    }

    /// Step `idx`'s worst-case energy: its energy a half-turn from its built twist, on the
    /// costlier side (undertwist under a penalty above 1), the value a step whose read is not
    /// determined is priced at.
    #[must_use]
    pub fn e_max(&self, idx: usize) -> f64 {
        let pi = std::f64::consts::PI;
        self.step_energy(idx, -pi).0.max(self.step_energy(idx, pi).0)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer. The deviation is wrapped before
    /// squaring, and the asymmetric branch stays C1 at `d = 0`. A step whose read is not
    /// determined fades toward its worst case: `E = w E(d) + (1 - w) e_max`, `w` its read's
    /// weight ([`TWIST_COND_LO_NM`], [`TWIST_COND_HI_NM`]) and `e_max` [`Self::e_max`], so a step
    /// whose rung lies along its chord, or whose chord has collapsed, is a barrier, never an
    /// escape, and one entering the taper does so continuously.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.steps.is_empty() {
            return 0.0;
        }
        if self.has_rise() {
            return self.accumulate_with_rise(pos, g);
        }
        let mut e = 0.0;
        for idx in 0..self.steps.len() {
            let (phi, weight, slots, n) = self.step_phi_grad(pos, idx);
            if weight == 0.0 {
                // Undetermined: the worst case, no force (the weight is flat at 0).
                e += self.e_max(idx);
                continue;
            }
            let raw = phi - self.phi0[idx];
            let d = raw.sin().atan2(raw.cos());
            let (e_step, de) = self.step_energy(idx, d);
            let coef = de * d.signum();
            // Slots sharing a site (a chord end on a rung pair) sum, as the chain rule requires.
            if weight == 1.0 {
                // Untapered: the step exactly as it is priced without the taper.
                e += e_step;
                for &(nt, dphi, _) in &slots[..n] {
                    for c in 0..3 {
                        g[nt * 3 + c] += coef * dphi[c];
                    }
                }
            } else {
                let e_max = self.e_max(idx);
                e += weight * e_step + (1.0 - weight) * e_max;
                let wc = weight * coef;
                let de_dw = e_step - e_max;
                for &(nt, dphi, dw) in &slots[..n] {
                    for c in 0..3 {
                        g[nt * 3 + c] += wc * dphi[c] + de_dw * dw[c];
                    }
                }
            }
        }
        e
    }
}

impl TwistTerm {
    /// [`Self::accumulate`] with the rise part on: per step
    /// `E = k_w/2 d^2 + k_h/2 dh^2 + k_hw dh d`, `d` the wrapped twist deviation, priced under
    /// the twist read's weight like the twist alone (`w E + (1 - w) e_max`).
    fn accumulate_with_rise(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let mut e = 0.0;
        for idx in 0..self.steps.len() {
            let (phi, weight, slots, n) = self.step_phi_grad(pos, idx);
            if weight == 0.0 {
                e += self.e_max(idx);
                continue;
            }
            let raw = phi - self.phi0[idx];
            let d = raw.sin().atan2(raw.cos());
            let (e_tw, de) = self.step_energy(idx, d);
            let (dh, dh_slots, n_h) = if self.step_has_rise(idx) {
                let (h, sl, n) = self.rise_read(pos, idx);
                (h - self.h0[idx], sl, n)
            } else {
                (0.0, [(0usize, [0.0; 3]); 12], 0)
            };
            let e_step = e_tw + 0.5 * self.k_h * dh * dh + self.k_hw * dh * d;
            // dE/dphi and dE/dh
            let c_phi = de * d.signum() + self.k_hw * dh;
            let c_h = self.k_h * dh + self.k_hw * d;
            let (wf, de_dw) = if weight == 1.0 {
                (1.0, 0.0)
            } else {
                let e_max = self.e_max(idx);
                (weight, e_step - e_max)
            };
            e += if weight == 1.0 {
                e_step
            } else {
                weight * e_step + (1.0 - weight) * self.e_max(idx)
            };
            for &(nt, dphi, dw) in &slots[..n] {
                for c in 0..3 {
                    g[nt * 3 + c] += wf * c_phi * dphi[c] + de_dw * dw[c];
                }
            }
            for &(nt, dv) in &dh_slots[..n_h] {
                for c in 0..3 {
                    g[nt * 3 + c] += wf * c_h * dv[c];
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

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        for (idx, s) in self.steps.iter().enumerate() {
            let mut g = vec![s.0, s.1, s.2, s.3];
            if self.axis == TwistAxis::OneTurn {
                let (lo, hi) = self.chords[idx];
                g.extend([lo.0, lo.1, hi.0, hi.1]);
            }
            if self.step_has_rise(idx) {
                if let Some(Some(st)) = self.rise_stencil.get(idx) {
                    g.extend(st.iter().flat_map(|&(a, b)| [a, b]));
                }
            }
            out.push(g);
        }
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

/// The per-step torsional complement's ridge on the network Hessian's diagonal, pN/nm: the
/// rigid-body modes' eigenvalue in the solve. A step's twist read is invariant under rigid
/// motions, so its gradient has no component along them and the ridge does not enter its
/// compliance; along a floppy mode of the network it caps the compliance at `|b.v|^2 / ridge`,
/// which reads as no torsional hold (a full complement).
pub const COMPLEMENT_RIDGE: f64 = 1e-4;

/// Pivot floor of the complement's factorization: a pivot `d` becomes `max(|d|, floor)`, so a
/// direction the built geometry holds under tension (a negative curvature) counts at `|d|`.
pub const COMPLEMENT_PIVOT_FLOOR: f64 = 1e-4;

/// A step counts as at the full `K*` when the network holds less than this share of it.
pub const COMPLEMENT_FULL_SHARE: f64 = 0.01;

/// The per-step torsional complement's distribution, for the run log.
#[derive(Debug, Clone, Default)]
pub struct ComplementStats {
    /// `K*`, pN*nm/rad^2.
    pub k_star: f64,
    /// Steps complemented.
    pub n: usize,
    /// `k_tw` min, median, max, pN*nm/rad^2.
    pub k_min: f64,
    pub k_median: f64,
    pub k_max: f64,
    /// Steps at the full `K*` (the network holds under [`COMPLEMENT_FULL_SHARE`] of it), and at 0
    /// (the network alone holds `K*` or more).
    pub n_full: usize,
    pub n_zero: usize,
    /// Median of the network's own stiffness `K_truss` (a step's share of its stack's series
    /// compliance, inverted), pN*nm/rad^2; and of the step-local `1 / (b' H^-1 b)`.
    pub truss_median: f64,
    /// Pivots of the truss factorization that were negative (0 for a PSD truss) and floored.
    pub n_negative_pivots: usize,
    pub n_floored: usize,
    /// The model's terms the truss leaves out.
    pub outside: Vec<String>,
    /// On a ring solved as one: its copies, and the largest spread of `K_truss` over a step's
    /// images before they were averaged (max - min over the mean).
    pub copies_alike: Option<(usize, f64)>,
    /// Wall time of the Hessian, factorization and solves, s.
    pub seconds: f64,
    /// Steps across a stack of two helices, complemented to their class's stiffness
    /// ([`crate::model::stacking::SeamClass::twist_stiffness`]) instead of `K*`, by class; and
    /// how many of them the network alone already holds stiffer than that.
    pub stack_steps: [usize; 3],
    pub stack_stiffer: usize,
}

impl ComplementStats {
    /// The run log's line.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "K* {:.1} pN·nm/rad² on {} step(s): k_tw min/median/max {:.1}/{:.1}/{:.1}, {} at the full \
             K* (truss < {:.0}%), {} at 0; truss K_truss median {:.1}; {:.2} s (truss J'KJ on the \
             stacks' ideal duplexes superposed on the built geometry, ridge {:.0e} pN/nm, pivot \
             floor {:.0e}: {} negative, {} floored; not in the truss: {}){}",
            self.k_star,
            self.n,
            self.k_min,
            self.k_median,
            self.k_max,
            self.n_full,
            COMPLEMENT_FULL_SHARE * 100.0,
            self.n_zero,
            self.truss_median,
            self.seconds,
            COMPLEMENT_RIDGE,
            COMPLEMENT_PIVOT_FLOOR,
            self.n_negative_pivots,
            self.n_floored,
            if self.outside.is_empty() { "none".to_string() } else { self.outside.join(", ") },
            self.copies_alike.map_or_else(String::new, |(n, s)| format!(
                "; K_truss averaged over each step's images in the ring's {n} copies (largest \
                 spread {:.2}%)",
                100.0 * s
            ))
        ) + &self.stack_line()
    }

    /// The steps across a stack of two helices, for [`Self::line`]; empty without one.
    fn stack_line(&self) -> String {
        use crate::model::stacking::SeamClass;
        if self.stack_steps.iter().sum::<usize>() == 0 {
            return String::new();
        }
        let k = SeamClass::ALL.map(SeamClass::twist_stiffness);
        format!(
            "; {} step(s) across a stack of two helices are complemented to the stiffness \
             measured there instead: {} at a junction or nick ({:.0}), {} over a one-nucleotide \
             bulge ({:.0}), {} over a longer bulge ({:.0} pN·nm/rad²), {} held stiffer than \
             that by the truss alone",
            self.stack_steps.iter().sum::<usize>(),
            self.stack_steps[0],
            k[0],
            self.stack_steps[1],
            k[1],
            self.stack_steps[2],
            k[2],
            self.stack_stiffer
        )
    }
}

fn median(v: &[f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    s[s.len() / 2]
}

impl TwistTerm {
    /// Step `idx`'s twist-read gradient at `pos` as `(site, d(phi)/d(site))`, one entry per site.
    #[must_use]
    pub fn phi_gradient_sparse(&self, pos: &Positions, idx: usize) -> Vec<(usize, Vec3)> {
        let (_, _, slots, n) = self.step_phi_grad(pos, idx);
        let mut out: Vec<(usize, Vec3)> = Vec::with_capacity(n);
        for &(nt, d, _) in &slots[..n] {
            if let Some(e) = out.iter_mut().find(|(s, _)| *s == nt) {
                for c in 0..3 {
                    e.1[c] += d[c];
                }
            } else {
                out.push((nt, d));
            }
        }
        out
    }

    /// Give step `i` the twist stiffness `max(0, k_star g_i^-2 - k_truss[i])` through its
    /// per-step factor (the under-twist penalty still applies on top); the distribution, without
    /// timing. `k_star` is a stiffness against true helical twist and `k_truss[i]` one against
    /// the step's read, which on a stack shorter than [`MIN_ONE_TURN_BP`] has the gain
    /// `g_i` = [`short_stack_gain`] against it; the factor the term was built with, `g_i^-2`,
    /// carries `k_star` onto the read.
    ///
    /// # Panics
    /// If `k_truss` is not one value per step, the term's `k` is not positive, or the term is
    /// not on the one-turn observable (the only one built with per-step factors).
    pub fn set_complement(&mut self, k_truss: &[f64], k_star: f64) -> ComplementStats {
        assert_eq!(k_truss.len(), self.steps.len(), "one K_truss per step");
        assert!(self.k > 0.0, "the complement rides on a positive k");
        assert!(
            self.axis == TwistAxis::OneTurn && self.k_scale.len() == self.steps.len(),
            "the complement is set on the one-turn observable's per-step factors (axis {:?}, {} \
             factor(s) for {} step(s))",
            self.axis,
            self.k_scale.len(),
            self.steps.len()
        );
        let target: Vec<f64> = self.k_scale.iter().map(|&s| k_star * s).collect();
        let k_tw: Vec<f64> =
            k_truss.iter().zip(&target).map(|(&kt, &ks)| (ks - kt).max(0.0)).collect();
        for (s, &k) in self.k_scale.iter_mut().zip(&k_tw) {
            *s = k / self.k;
        }
        ComplementStats {
            k_star,
            n: k_tw.len(),
            k_min: k_tw.iter().copied().fold(f64::INFINITY, f64::min),
            k_median: median(&k_tw),
            k_max: k_tw.iter().copied().fold(0.0, f64::max),
            n_full: k_truss
                .iter()
                .zip(&target)
                .filter(|&(&kt, &ks)| kt < COMPLEMENT_FULL_SHARE * ks)
                .count(),
            n_zero: k_tw.iter().filter(|&&k| k == 0.0).count(),
            truss_median: median(k_truss),
            n_negative_pivots: 0,
            n_floored: 0,
            outside: Vec::new(),
            copies_alike: None,
            seconds: 0.0,
            stack_steps: [0; 3],
            stack_stiffer: 0,
        }
    }
}

#[cfg(test)]
#[path = "../tests/solve_twist.rs"]
mod tests;
