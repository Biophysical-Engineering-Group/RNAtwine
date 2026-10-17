//! Curl restrains a helix's roll about its own axis - where on the
//! circumference a crossover leaves - harmonically at the built azimuth,
//! leaving propeller twist comparatively free.
//!
//! The gradient is the energy's own derivative: the axis is refitted per evaluation and
//! differentiated through the singular-value decomposition that fits it
//! ([`CurlTerm::accumulate_analytic`]). A record whose reading is not determined - an axis whose
//! sign or null direction is ill-conditioned ([`exact_axis_weighted`]), or a facing step or rung
//! with no length perpendicular to it ([`facing_weight`]) - fades, C1, to its worst-case energy:
//! a degenerate reading is a barrier, never an escape. Until 2026-10-17 it froze the axis per call
//! and differenced the four flanking nucleotides, an approximation every result descended and
//! where a relax stalled; that path is kept, as the Python computed it, under the opt-in flag
//! `curl_frozen_axis` ([`CurlTerm::frozen_axis`], off in every shipped set), with the curl
//! polish's exact difference ([`CurlTerm::consistent`]).
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeMap;
use std::f64::consts::PI;

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{cross, normalized, scale, svd_right};

/// Curl stiffness, pN*nm/rad^2.
///
/// Do not raise without checking a kissing loop can still close.
pub const K_CURL: f64 = 1400.0;

/// Adopted `curl_scale`, one value with [`crate::units::CURL_SCALE`].
///
/// KL rung separation and twist error are unaffected by it.
pub const CURL_SCALE_DEFAULT: f64 = crate::units::CURL_SCALE;

/// Stiffness ratio, curl to effective propeller.
pub const CURL_TO_PROPELLER_RATIO: f64 = 22.5;

/// Minimum stack length, bp, for a trustworthy axis fit.
///
/// Applies to both flanking stacks per crossover; below it, axis error grows sharply.
pub const MIN_AXIS_BP: usize = 8;

/// Minimum midpoints for the exact axis construction (4 = two second differences).
///
/// Do not collapse other modules' stack-length floors to this value.
pub const MIN_EXACT_MIDPOINTS: usize = 4;

/// Default finite-difference step for the frozen-axis gradient, nm.
pub const CURL_FD_H: f64 = 1e-5;

/// Maximum midpoint separation, nm, for two stacks to count as facing.
pub const MAX_FACING_NM: f64 = 4.0;

/// `|cos|` between the fitted axis and the stack's mean step at and below which the axis's
/// sign, taken from the mean step, is not determined (84 deg apart): the record is priced at
/// its worst case ([`CurlTerm`]), since the axis reverses there and the azimuth with it. At its
/// built and relaxed geometries every record of the dev-test fixtures and the references, and
/// of the regression set outside three 24-copy chains and a 24-tile tube, reads 0.83 or more,
/// every deposit record 0.88 or more; under 0.5 read only records of the chains and the tube.
pub const CURL_SIGN_COND_LO: f64 = 0.1;

/// `|cos|` at and above which a record is priced at full stiffness (60 deg apart).
pub const CURL_SIGN_COND_HI: f64 = 0.5;

/// Relative gap `1 - sigma_3 / sigma_2` between the two smallest singular values of the
/// second differences at and below which their null direction, the axis, is not determined: it
/// swaps with the other where the two cross, and the azimuth jumps; the record is priced at its
/// worst case. At its built and relaxed geometries every record of the fixtures and the
/// references, and of the regression set outside the 24-copy chains and the tube, reads 0.27 or
/// more, every deposit record 0.53 or more; under 0.15 read only records of the chains and the
/// tube.
pub const CURL_GAP_COND_LO: f64 = 0.03;

/// Relative gap at and above which a record is priced at full stiffness.
pub const CURL_GAP_COND_HI: f64 = 0.15;

/// Length, nm, at and below which the azimuth's two vectors perpendicular to the axis - the
/// facing step between the two pairs' midpoints, and the flanking pair's rung on A - no longer
/// determine it: where either vanishes the azimuth takes every value within a vanishing
/// displacement, so the record is priced at its worst case. Twist's rung threshold
/// ([`crate::solve::twist::TWIST_COND_LO_NM`]), the same perpendicular length. Every record of
/// the fixtures, the regression set and the references reads 0.26 nm or more (facing) and
/// 0.41 nm or more (rung) at its built and relaxed geometries, every deposit record 0.90 and
/// 0.98 nm or more.
pub const CURL_FACING_COND_LO_NM: f64 = crate::solve::twist::TWIST_COND_LO_NM;

/// Length, nm, at and above which both vectors determine the azimuth fully
/// ([`crate::solve::twist::TWIST_COND_HI_NM`]).
pub const CURL_FACING_COND_HI_NM: f64 = crate::solve::twist::TWIST_COND_HI_NM;

/// Smoothstep from 0 at and below `lo` to 1 at and above `hi`, and its derivative; C1 at both.
fn taper(x: f64, lo: f64, hi: f64) -> (f64, f64) {
    if x <= lo {
        return (0.0, 0.0);
    }
    if x >= hi {
        return (1.0, 0.0);
    }
    let span = hi - lo;
    let t = (x - lo) / span;
    (t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t) / span)
}

/// Helix axis from base-pair midpoints, via the null direction of second
/// differences - exact from four midpoints, no one-turn requirement.
/// Returns `None` with too few midpoints; falls back to the mean step if second differences vanish.
#[must_use]
pub fn exact_axis(m: &[Vec3]) -> Option<Vec3> {
    exact_axis_weighted(m).map(|(u, _)| u)
}

/// [`exact_axis`] and how well it is determined, as the weight a record read about it carries
/// ([`CurlTerm::priced`]): the product of a taper on its sign's conditioning ([`CURL_SIGN_COND_LO`],
/// [`CURL_SIGN_COND_HI`]) and one on the singular gap ([`CURL_GAP_COND_LO`],
/// [`CURL_GAP_COND_HI`]). The mean-step fallbacks are determined, weight 1.
#[must_use]
pub fn exact_axis_weighted(m: &[Vec3]) -> Option<(Vec3, f64)> {
    match exact_fit(m)? {
        Fit::Exact(f) => Some((f.u, f.w_sign * f.w_gap)),
        Fit::MeanStep(u) => Some((u, 1.0)),
    }
}

/// The singular-value fit [`exact_axis_weighted`] reads, with what its derivative needs.
struct ExactFit {
    /// Second differences of the midpoints.
    e: Vec<Vec3>,
    /// Mean step and its norm.
    md: Vec3,
    nmd: f64,
    /// Right singular vectors (descending) and singular values.
    vt: [Vec3; 3],
    sig: [f64; 3],
    /// The sign the mean step gives the null direction, and the signed axis.
    s: f64,
    u: Vec3,
    /// `|cos|` between the null direction and the mean step.
    cos_abs: f64,
    /// The two tapers and their derivatives.
    w_sign: f64,
    dw_sign: f64,
    w_gap: f64,
    dw_gap: f64,
}

/// An exact fit, or the mean step where second differences vanish.
enum Fit {
    Exact(Box<ExactFit>),
    MeanStep(Vec3),
}

fn exact_fit(m: &[Vec3]) -> Option<Fit> {
    if m.len() < MIN_EXACT_MIDPOINTS {
        return None;
    }
    let d: Vec<Vec3> = m.windows(2).map(|w| sub(w[1], w[0])).collect();
    let md = crate::linalg::mean(&d);
    let nmd = norm(md);
    if nmd < 1e-12 {
        return None;
    }
    let e: Vec<Vec3> = d.windows(2).map(|w| sub(w[1], w[0])).collect();
    let emax = e.iter().flat_map(|v| v.iter()).fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    if e.len() < 2 || emax < 1e-9 {
        return Some(Fit::MeanStep(scale(md, 1.0 / nmd)));
    }
    // Smallest right singular vector: `svd_right` orders by DESCENDING singular
    // value, so index 2 is the smallest here.
    let (vt, sig) = svd_right(&e);
    let u = vt[2];
    let n = norm(u);
    if n < 1e-12 {
        return Some(Fit::MeanStep(scale(md, 1.0 / nmd)));
    }
    let u = scale(u, 1.0 / n);
    let along = dot(u, md);
    let cos_abs = along.abs() / nmd;
    let (w_sign, dw_sign) = taper(cos_abs, CURL_SIGN_COND_LO, CURL_SIGN_COND_HI);
    let gap = if sig[1] > 0.0 { 1.0 - sig[2] / sig[1] } else { 0.0 };
    let (w_gap, dw_gap) = taper(gap, CURL_GAP_COND_LO, CURL_GAP_COND_HI);
    // Sign fix-up against the mean step, so the axis follows the stack's own
    // progression rather than the arbitrary sign the decomposition returns.
    let s = if along > 0.0 { 1.0 } else { -1.0 };
    let u = if along > 0.0 { u } else { scale(u, -1.0) };
    let vt = [vt[0], vt[1], scale(vt[2], 1.0 / n)];
    Some(Fit::Exact(Box::new(ExactFit {
        e,
        md,
        nmd,
        vt,
        sig,
        s,
        u,
        cos_abs,
        w_sign,
        dw_sign,
        w_gap,
        dw_gap,
    })))
}

/// Signed rotation from `v1` to `v2` about the unit axis `u`, and its derivatives in `v1`, `v2`
/// and `u` (the last tangent to the unit sphere), as [`azimuth`] reads it.
fn rotation_gradient(v1: Vec3, v2: Vec3, u: Vec3) -> (f64, [Vec3; 3]) {
    let cx = cross(v1, v2);
    let s = dot(u, cx);
    let d1 = dot(v1, u);
    let d2 = dot(v2, u);
    let c = dot(v1, v2) - d1 * d2;
    let inv = 1.0 / (s * s + c * c);
    let comb = |ds: Vec3, dc: Vec3| -> Vec3 {
        [
            (c * ds[0] - s * dc[0]) * inv,
            (c * ds[1] - s * dc[1]) * inv,
            (c * ds[2] - s * dc[2]) * inv,
        ]
    };
    let dv1 = comb(cross(v2, u), sub(v2, scale(u, d2)));
    let dv2 = comb(cross(u, v1), sub(v1, scale(u, d1)));
    let du = comb(cx, scale(crate::linalg::add(scale(v2, d1), scale(v1, d2)), -1.0));
    let du = sub(du, scale(u, dot(du, u)));
    (s.atan2(c), [dv1, dv2, du])
}

/// The weight the azimuth's two vectors give a record read about the unit axis `u`: the
/// product of tapers on the lengths of the rung `rf` and the facing step `sh` perpendicular to
/// `u` ([`CURL_FACING_COND_LO_NM`], [`CURL_FACING_COND_HI_NM`]), and its derivatives in `rf`,
/// `sh` and `u` (the last tangent to the unit sphere).
#[must_use]
pub fn facing_weight(rf: Vec3, sh: Vec3, u: Vec3) -> (f64, [Vec3; 3]) {
    let (ar, as_) = (dot(rf, u), dot(sh, u));
    let (pr, ps) = (sub(rf, scale(u, ar)), sub(sh, scale(u, as_)));
    let (nr, ns) = (norm(pr), norm(ps));
    let (tr, dtr) = taper(nr, CURL_FACING_COND_LO_NM, CURL_FACING_COND_HI_NM);
    let (ts, dts) = taper(ns, CURL_FACING_COND_LO_NM, CURL_FACING_COND_HI_NM);
    let w = tr * ts;
    if dtr == 0.0 && dts == 0.0 {
        return (w, [[0.0; 3]; 3]);
    }
    // d|p| = p . dv / |p| - (u . v)(p . du) / |p| for p = v - (u . v) u, du tangent.
    let g_r = if dtr == 0.0 { [0.0; 3] } else { scale(pr, dtr * ts / nr) };
    let g_s = if dts == 0.0 { [0.0; 3] } else { scale(ps, tr * dts / ns) };
    let g_u = scale(crate::linalg::add(scale(g_r, ar), scale(g_s, as_)), -1.0);
    (w, [g_r, g_s, g_u])
}

/// Helix axis for one stack: the closed form, with a boxcar-smoothed chord as
/// fallback for runs the exact form cannot resolve — too short, or second
/// differences that vanish numerically.
#[must_use]
pub fn smoothed_axis(pos: &Positions, seg: &[(usize, usize)], turn_bp: usize) -> Option<Vec3> {
    smoothed_axis_weighted(pos, seg, turn_bp).map(|(u, _)| u)
}

/// [`smoothed_axis`] and its weight ([`exact_axis_weighted`]; the boxcar chord's is 1).
#[must_use]
pub fn smoothed_axis_weighted(
    pos: &Positions,
    seg: &[(usize, usize)],
    turn_bp: usize,
) -> Option<(Vec3, f64)> {
    if seg.len() < turn_bp {
        return None;
    }
    let m = crate::solve::junction::bp_midpoints(pos, seg);
    if let Some(uw) = exact_axis_weighted(&m) {
        return Some(uw);
    }
    let w = turn_bp.min(m.len());
    // Valid-mode convolution: len(M) - w + 1 outputs.
    if m.len() < w || m.len() - w + 1 < 2 {
        return None;
    }
    let n_out = m.len() - w + 1;
    let smooth = |k: usize| -> Vec3 {
        let mut s = [0.0; 3];
        for j in 0..w {
            let p = m[k + j];
            s[0] += p[0];
            s[1] += p[1];
            s[2] += p[2];
        }
        scale(s, 1.0 / w as f64)
    };
    let v = sub(smooth(n_out - 1), smooth(0));
    normalized(v, 1e-9).map(|u| (u, 1.0))
}

/// Angle (rad) of the inter-helix direction about axis `u`, referenced to A's base-pair vector.
///
/// A pure roll: both vectors are projected perpendicular to `u`, unaffected by propeller twist or sliding along the axis.
#[must_use]
pub fn azimuth(pos: &Positions, pa: (usize, usize), pb: (usize, usize), u: Vec3) -> Option<f64> {
    let ma = scale(crate::linalg::add(pos.row(pa.0), pos.row(pa.1)), 0.5);
    let mb = scale(crate::linalg::add(pos.row(pb.0), pos.row(pb.1)), 0.5);
    let sh = sub(mb, ma);
    let sh = sub(sh, scale(u, dot(sh, u)));
    let rf = sub(pos.row(pa.0), pos.row(pa.1));
    let rf = sub(rf, scale(u, dot(rf, u)));
    let (ns, nr) = (norm(sh), norm(rf));
    if ns < 1e-9 || nr < 1e-9 {
        return None;
    }
    let sh = scale(sh, 1.0 / ns);
    let rf = scale(rf, 1.0 / nr);
    Some(dot(cross(rf, sh), u).atan2(dot(rf, sh)))
}

/// Record `r`'s flanking rung on A, the vector [`azimuth`] references.
fn rung(pos: &Positions, r: &CurlRecord) -> Vec3 {
    sub(pos.row(r.pair_a.0), pos.row(r.pair_a.1))
}

/// Record `r`'s facing step, between its two pairs' midpoints.
fn facing(pos: &Positions, r: &CurlRecord) -> Vec3 {
    let mid = |p: (usize, usize)| scale(crate::linalg::add(pos.row(p.0), pos.row(p.1)), 0.5);
    sub(mid(r.pair_b), mid(r.pair_a))
}

/// One curl record: the defining nucleotides and the built curl azimuth.
#[derive(Debug, Clone, PartialEq)]
pub struct CurlRecord {
    /// Stack whose axis is fitted.
    pub body_a: usize,
    /// The other stack of the crossover.
    pub body_b: usize,
    /// Flanking base pair on stack A.
    pub pair_a: (usize, usize),
    /// Flanking base pair on stack B.
    pub pair_b: (usize, usize),
    /// Every nucleotide of stack A — the axis is fitted from all of them, so the
    /// energy depends on all of them.
    pub axis_nt: Vec<usize>,
    /// The built azimuth, radians.
    pub rest: f64,
}

/// The closest base-pair midpoint distance across two stacks, and the pair of each giving it.
type FacingPairs = (f64, (usize, usize), (usize, usize));

/// One record per crossover: defining nucleotides plus the built curl azimuth.
///
/// Requires helix A long enough to fit an axis plus the two flanking base pairs.
#[must_use]
pub fn curl_pairs(
    pos_built: &Positions,
    segments: &[Vec<(usize, usize)>],
    junctions: &[crate::solve::junction::Junction],
    min_bp: usize,
) -> Vec<CurlRecord> {
    let mut out = Vec::new();
    for j in junctions {
        if j.kind != crate::solve::junction::JunctionKind::Crossover {
            continue;
        }
        let (ba, bb) = (j.body_a, j.body_b);
        if ba >= segments.len() || bb >= segments.len() {
            continue;
        }
        let (sa, sb) = (&segments[ba], &segments[bb]);
        let Some(u) = smoothed_axis(pos_built, sa, min_bp) else {
            continue;
        };
        if sb.len() < 2 {
            continue;
        }
        // The facing base pairs: closest midpoint across the two stacks.
        let mut best: Option<FacingPairs> = None;
        for &pa in sa {
            let ma = scale(crate::linalg::add(pos_built.row(pa.0), pos_built.row(pa.1)), 0.5);
            for &pb in sb {
                let mb = scale(crate::linalg::add(pos_built.row(pb.0), pos_built.row(pb.1)), 0.5);
                let d = norm(sub(mb, ma));
                if best.is_none_or(|(bd, _, _)| d < bd) {
                    best = Some((d, pa, pb));
                }
            }
        }
        let Some((d, pa, pb)) = best else { continue };
        if d > MAX_FACING_NM {
            continue;
        }
        let Some(rest) = azimuth(pos_built, pa, pb, u) else {
            continue;
        };
        let mut axis_nt: Vec<usize> = sa.iter().flat_map(|&(x, y)| [x, y]).collect();
        axis_nt.sort_unstable();
        axis_nt.dedup();
        out.push(CurlRecord { body_a: ba, body_b: bb, pair_a: pa, pair_b: pb, axis_nt, rest });
    }
    out
}

/// Harmonic restraint on curl azimuth, resting at the built geometry. A record whose reading is
/// not determined fades toward its worst case ([`Self::priced`]).
#[derive(Debug, Clone, PartialEq)]
pub struct CurlTerm {
    /// The records.
    pub recs: Vec<CurlRecord>,
    /// Segments, needed to refit axes in [`Self::energy`].
    pub segments: Vec<Vec<(usize, usize)>>,
    /// Stiffness times scale.
    pub k: f64,
    /// Finite-difference step, nm.
    pub h: f64,
    /// Axis-fit floor, bp.
    pub min_bp: usize,
    /// Nucleotide count.
    pub n_nt: usize,
    /// Rest azimuths in degrees, precomputed.
    rest_deg: Vec<f64>,
    /// Per-record stiffness factors, empty for all 1: set by
    /// [`crate::model::clasp::weights`] on a clasp's stems.
    pub weights: Vec<f64>,
    /// Under [`Self::frozen_axis`], differentiate the true energy by central differences
    /// instead of the frozen-axis energy: the curl polish only. False from [`Self::new`].
    pub consistent: bool,
    /// Descend the frozen-axis approximation the Python did (`curl_frozen_axis`, opt-in, off in
    /// every shipped set): the axis fitted once per call and held while the four flanking
    /// nucleotides are differenced. Not the energy's derivative. False from [`Self::new`]: the
    /// gradient is [`Self::accumulate_analytic`].
    pub frozen_axis: bool,
}

impl CurlTerm {
    /// Build from a built geometry and its junctions.
    #[must_use]
    pub fn new(
        pos_built: &Positions,
        segments: &[Vec<(usize, usize)>],
        junctions: &[crate::solve::junction::Junction],
        k: f64,
        scale_factor: f64,
        min_bp: usize,
        h: f64,
    ) -> Self {
        let recs = curl_pairs(pos_built, segments, junctions, min_bp);
        let rest_deg = recs.iter().map(|r| r.rest.to_degrees()).collect();
        Self {
            recs,
            segments: segments.to_vec(),
            k: k * scale_factor,
            h,
            min_bp,
            n_nt: pos_built.len(),
            rest_deg,
            weights: Vec::new(),
            consistent: false,
            frozen_axis: false,
        }
    }

    /// Number of records.
    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// Nucleotides whose displacement can change the energy: the four flanking
    /// nucleotides plus all of helix A's, since the axis is fitted from them.
    #[must_use]
    pub fn touched(&self) -> Vec<usize> {
        let mut m: BTreeMap<usize, ()> = BTreeMap::new();
        for r in &self.recs {
            for x in [r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1] {
                m.insert(x, ());
            }
            for &x in &r.axis_nt {
                m.insert(x, ());
            }
        }
        m.into_keys().collect()
    }

    /// The four flanking nucleotides per record — the only ones the frozen-axis
    /// gradient differences.
    #[must_use]
    pub fn flank(&self) -> Vec<usize> {
        let mut m: BTreeMap<usize, ()> = BTreeMap::new();
        for r in &self.recs {
            for x in [r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1] {
                m.insert(x, ());
            }
        }
        m.into_keys().collect()
    }

    /// One refitted axis per record.
    #[must_use]
    pub fn axes(&self, pos: &Positions) -> Vec<Option<Vec3>> {
        self.recs
            .iter()
            .map(|r| smoothed_axis(pos, &self.segments[r.body_a], self.min_bp))
            .collect()
    }

    /// One refitted axis per record with its weight ([`exact_axis_weighted`]).
    #[must_use]
    pub fn axes_weighted(&self, pos: &Positions) -> Vec<Option<(Vec3, f64)>> {
        self.recs
            .iter()
            .map(|r| smoothed_axis_weighted(pos, &self.segments[r.body_a], self.min_bp))
            .collect()
    }

    /// Current azimuth per record, degrees; `NaN` where the axis or azimuth is
    /// undefined.
    #[must_use]
    pub fn azimuths_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .map(|r| {
                smoothed_axis(pos, &self.segments[r.body_a], self.min_bp)
                    .and_then(|u| azimuth(pos, r.pair_a, r.pair_b, u))
                    .map_or(f64::NAN, f64::to_degrees)
            })
            .collect()
    }

    /// Signed departure from the built azimuth, wrapped to `(-180, 180]`.
    #[must_use]
    pub fn deviation_deg(&self, pos: &Positions) -> Vec<f64> {
        self.azimuths_deg(pos)
            .into_iter()
            .zip(self.rest_deg.iter())
            .map(|(a, &r)| wrap180(a - r))
            .collect()
    }

    /// Per-record energy for all records at once, against given axes, each at weight 1.
    #[must_use]
    pub fn e_batch(&self, pos: &Positions, axes: &[Option<Vec3>]) -> Vec<f64> {
        let w: Vec<Option<(Vec3, f64)>> = axes.iter().map(|a| a.map(|u| (u, 1.0))).collect();
        self.e_batch_weighted(pos, &w)
    }

    /// Per-record energy for all records at once, against given axes and their weights
    /// ([`Self::priced`]); a record whose stack has no axis at all is priced at its worst case.
    ///
    /// Both the frozen-axis gradient and any per-term gradient check difference this.
    #[must_use]
    pub fn e_batch_weighted(&self, pos: &Positions, axes: &[Option<(Vec3, f64)>]) -> Vec<f64> {
        let mut out = vec![0.0; self.recs.len()];
        for (i, r) in self.recs.iter().enumerate() {
            out[i] = match axes[i] {
                Some((u, w)) => self.priced(pos, i, u, w),
                None if self.segments[r.body_a].len() >= self.min_bp => self.e_max(i),
                None => 0.0,
            };
        }
        out
    }

    /// Record `i`'s worst-case energy, at a half-turn from its built azimuth: `k pi^2 / 2`
    /// times its weight.
    #[must_use]
    pub fn e_max(&self, i: usize) -> f64 {
        0.5 * self.k * self.weights.get(i).copied().unwrap_or(1.0) * PI * PI
    }

    /// Record `i`'s energy read about the axis `u` of weight `w_axis`: `W e + (1 - W) e_max`,
    /// its harmonic energy `e` faded by its conditioning `W` - the axis weight times
    /// [`facing_weight`] - toward its worst case [`Self::e_max`]. Fully conditioned (`W = 1`,
    /// every healthy record) it is `e` exactly.
    #[must_use]
    pub fn priced(&self, pos: &Positions, i: usize, u: Vec3, w_axis: f64) -> f64 {
        let r = &self.recs[i];
        let e_max = self.e_max(i);
        if w_axis == 0.0 {
            return e_max;
        }
        let (wf, _) = facing_weight(rung(pos, r), facing(pos, r), u);
        let w = w_axis * wf;
        if w == 0.0 {
            return e_max;
        }
        let Some(a) = azimuth(pos, r.pair_a, r.pair_b, u) else {
            return e_max;
        };
        let d = wrap180(a.to_degrees() - self.rest_deg[i]).to_radians();
        let e = 0.5 * self.k * d * d * self.weights.get(i).copied().unwrap_or(1.0);
        if w == 1.0 {
            e
        } else {
            w * e + (1.0 - w) * e_max
        }
    }

    /// Energy with the axis refitted per evaluation - the term's true energy.
    ///
    /// [`Self::energy_gradient`] does not differentiate this; see the module docs.
    #[must_use]
    pub fn energy(&self, pos: &Positions) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        let axes = self.axes_weighted(pos);
        self.e_batch_weighted(pos, &axes).iter().sum()
    }

    /// Energy and gradient: the energy's own derivative ([`Self::accumulate_analytic`]), or
    /// under [`Self::frozen_axis`] the frozen-axis finite difference (or, polishing, the true
    /// energy's central difference).
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        if !self.frozen_axis {
            return self.accumulate_analytic(pos, g);
        }
        if self.consistent {
            return self.accumulate_consistent(pos, g);
        }
        self.accumulate_frozen(pos, g)
    }

    /// Energy and gradient by the frozen-axis finite difference (`curl_frozen_axis`).
    ///
    /// `h = 1e-5` (1e-6 cancels worse); batching double-counts a shared nucleotide's derivative across records by design - preserve this.
    pub fn accumulate_frozen(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let axes = self.axes_weighted(pos);
        let e: f64 = self.e_batch_weighted(pos, &axes).iter().sum();
        let h = self.h;
        let mut pw = pos.clone();
        for slot in 0..4 {
            let idx: Vec<usize> = self
                .recs
                .iter()
                .map(|r| match slot {
                    0 => r.pair_a.0,
                    1 => r.pair_a.1,
                    2 => r.pair_b.0,
                    _ => r.pair_b.1,
                })
                .collect();
            for a in 0..3 {
                // Save, perturb all of this slot's nucleotides, evaluate, restore.
                let sav: Vec<f64> = idx.iter().map(|&i| pw.as_mut_slice()[i * 3 + a]).collect();
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] + h;
                }
                let ep = self.e_batch_weighted(&pw, &axes);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] - h;
                }
                let em = self.e_batch_weighted(&pw, &axes);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n];
                }
                // Accumulate: a nucleotide appearing twice in this slot gets its
                // derivative added twice.
                for (n, &i) in idx.iter().enumerate() {
                    g[i * 3 + a] += (ep[n] - em[n]) / (2.0 * h);
                }
            }
        }
        e
    }

    /// The true energy and its exact gradient: per record, the axis refitted and the azimuth
    /// differentiated through it. The azimuth is a rotation about the axis (its derivative
    /// `rotation_gradient`); the axis is the null right singular vector `v3` of the midpoint
    /// second differences `E`, whose first-order change is
    /// `dv3 = sum_k v_k (v_k^T dM v3) / (l3 - l_k)` for `M = E^T E` and its eigenvalues `l`,
    /// bounded where it is read since the gap taper takes the record to its worst case before
    /// `l2` meets `l3`; the conditioning weight's own derivative completes it. A record whose axis the closed form
    /// cannot fit (a mean-step or boxcar fallback, degenerate stacks only) is differenced.
    pub fn accumulate_analytic(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let mut e = 0.0;
        for i in 0..self.recs.len() {
            e += self.record_analytic(pos, i, g);
        }
        e
    }

    /// One record of [`Self::accumulate_analytic`].
    fn record_analytic(&self, pos: &Positions, i: usize, g: &mut [f64]) -> f64 {
        let r = &self.recs[i];
        let seg = &self.segments[r.body_a];
        if seg.len() < self.min_bp {
            return 0.0;
        }
        let m = crate::solve::junction::bp_midpoints(pos, seg);
        let Some(Fit::Exact(f)) = exact_fit(&m) else {
            return self.record_difference(pos, i, g);
        };
        let e_max = self.e_max(i);
        let wa = f.w_sign * f.w_gap;
        if wa == 0.0 {
            // Both tapers are flat where either reads 0: the worst case, no force.
            return e_max;
        }
        // The azimuth: rf the flanking pair's rung on A, sh the step between the two pairs'
        // midpoints.
        let (rf, sh) = (rung(pos, r), facing(pos, r));
        let (wf, [gf_rf, gf_sh, gf_u]) = facing_weight(rf, sh, f.u);
        let w = wa * wf;
        if w == 0.0 {
            return e_max;
        }
        let Some(a) = azimuth(pos, r.pair_a, r.pair_b, f.u) else {
            return e_max;
        };
        let d = wrap180(a.to_degrees() - self.rest_deg[i]).to_radians();
        let kw = self.k * self.weights.get(i).copied().unwrap_or(1.0);
        let e0 = 0.5 * kw * d * d;
        // dE/dW for E = W e0 + (1 - W) e_max, W = w_sign w_gap w_facing.
        let de_dw = e0 - e_max;

        let (_, [d_rf, d_sh, d_u]) = rotation_gradient(rf, sh, f.u);
        let c0 = w * kw * d;
        let add_to = |g: &mut [f64], nt: usize, v: Vec3, s: f64| {
            for k in 0..3 {
                g[nt * 3 + k] += s * v[k];
            }
        };
        add_to(g, r.pair_a.0, d_rf, c0);
        add_to(g, r.pair_a.1, d_rf, -c0);
        for nt in [r.pair_b.0, r.pair_b.1] {
            add_to(g, nt, d_sh, 0.5 * c0);
        }
        for nt in [r.pair_a.0, r.pair_a.1] {
            add_to(g, nt, d_sh, -0.5 * c0);
        }
        let cf = wa * de_dw;
        if wf < 1.0 {
            // The facing weight's own derivative, through the rung and the facing step.
            add_to(g, r.pair_a.0, gf_rf, cf);
            add_to(g, r.pair_a.1, gf_rf, -cf);
            for nt in [r.pair_b.0, r.pair_b.1] {
                add_to(g, nt, gf_sh, 0.5 * cf);
            }
            for nt in [r.pair_a.0, r.pair_a.1] {
                add_to(g, nt, gf_sh, -0.5 * cf);
            }
        }

        // Through the axis: dE/dv3 from the azimuth, the facing weight and the sign taper
        // (`|cos| = s (v3 . md) / |md|`), carried onto the second differences.
        let mut g_v3 = scale(d_u, f.s * c0);
        if wf < 1.0 {
            g_v3 = crate::linalg::add(g_v3, scale(gf_u, f.s * cf));
        }
        if f.dw_sign != 0.0 {
            g_v3 = crate::linalg::add(
                g_v3,
                scale(f.md, de_dw * wf * f.w_gap * f.dw_sign * f.s / f.nmd),
            );
        }
        let lam = [f.sig[0] * f.sig[0], f.sig[1] * f.sig[1], f.sig[2] * f.sig[2]];
        let v3 = f.vt[2];
        let ck = [0, 1].map(|k| dot(g_v3, f.vt[k]) / (lam[2] - lam[k]));
        let mut gm = vec![[0.0; 3]; m.len()];
        let gap_coef = if f.dw_gap != 0.0 { de_dw * wf * f.w_sign * f.dw_gap } else { 0.0 };
        for (row, er) in f.e.iter().enumerate() {
            let p3 = dot(v3, *er);
            let mut gr = [0.0; 3];
            for k in 0..2 {
                let pk = dot(f.vt[k], *er);
                gr = crate::linalg::add(gr, scale(f.vt[k], ck[k] * p3));
                gr = crate::linalg::add(gr, scale(v3, ck[k] * pk));
            }
            if gap_coef != 0.0 {
                // gap = 1 - s3/s2, ds_k/de = v_k (v_k . e) / s_k.
                let p2 = dot(f.vt[1], *er);
                let dgap = crate::linalg::add(
                    scale(v3, -p3 / (f.sig[1] * f.sig[2])),
                    scale(f.vt[1], f.sig[2] * p2 / (f.sig[1] * f.sig[1] * f.sig[1])),
                );
                gr = crate::linalg::add(gr, scale(dgap, gap_coef));
            }
            // e_row = m[row + 2] - 2 m[row + 1] + m[row]
            gm[row] = crate::linalg::add(gm[row], gr);
            gm[row + 1] = sub(gm[row + 1], scale(gr, 2.0));
            gm[row + 2] = crate::linalg::add(gm[row + 2], gr);
        }
        if f.dw_sign != 0.0 {
            // md = (m[last] - m[0]) / (n - 1); d|cos|/d(md) = s v3 / |md| - |cos| md / |md|^2.
            let g_md = scale(
                sub(scale(v3, f.s / f.nmd), scale(f.md, f.cos_abs / (f.nmd * f.nmd))),
                de_dw * wf * f.w_gap * f.dw_sign / (m.len() - 1) as f64,
            );
            let last = m.len() - 1;
            gm[last] = crate::linalg::add(gm[last], g_md);
            gm[0] = sub(gm[0], g_md);
        }
        for (j, &(x, y)) in seg.iter().enumerate() {
            add_to(g, x, gm[j], 0.5);
            add_to(g, y, gm[j], 0.5);
        }
        if w == 1.0 {
            e0
        } else {
            w * e0 + (1.0 - w) * e_max
        }
    }

    /// Record `i`'s true energy by central differences over every nucleotide it reads.
    fn record_difference(&self, pos: &Positions, i: usize, g: &mut [f64]) -> f64 {
        let r = &self.recs[i];
        let h = self.h;
        let mut pw = pos.clone();
        let mut nts = r.axis_nt.clone();
        nts.extend([r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1]);
        nts.sort_unstable();
        nts.dedup();
        for &x in &nts {
            for a in 0..3 {
                let k = x * 3 + a;
                let s = pw.as_mut_slice()[k];
                pw.as_mut_slice()[k] = s + h;
                let ep = self.e_one(&pw, i);
                pw.as_mut_slice()[k] = s - h;
                let em = self.e_one(&pw, i);
                pw.as_mut_slice()[k] = s;
                g[k] += (ep - em) / (2.0 * h);
            }
        }
        self.e_one(pos, i)
    }

    /// Record `i`'s true energy, its axis refitted.
    fn e_one(&self, pos: &Positions, i: usize) -> f64 {
        let r = &self.recs[i];
        match smoothed_axis_weighted(pos, &self.segments[r.body_a], self.min_bp) {
            Some((u, w)) => self.priced(pos, i, u, w),
            None if self.segments[r.body_a].len() >= self.min_bp => self.e_max(i),
            None => 0.0,
        }
    }

    /// The true energy's gradient: per record, central differences (step `h`) over every
    /// nucleotide its energy reads, the four flanking ones and those its axis is fitted from.
    /// About ten times the frozen-axis cost; run only by the curl polish.
    pub fn accumulate_consistent(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let h = self.h;
        let mut pw = pos.clone();
        let mut e = 0.0;
        for (i, r) in self.recs.iter().enumerate() {
            e += self.e_one(pos, i);
            let mut nts = r.axis_nt.clone();
            nts.extend([r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1]);
            nts.sort_unstable();
            nts.dedup();
            for &x in &nts {
                for a in 0..3 {
                    let k = x * 3 + a;
                    let s = pw.as_mut_slice()[k];
                    pw.as_mut_slice()[k] = s + h;
                    let ep = self.e_one(&pw, i);
                    pw.as_mut_slice()[k] = s - h;
                    let em = self.e_one(&pw, i);
                    pw.as_mut_slice()[k] = s;
                    g[k] += (ep - em) / (2.0 * h);
                }
            }
        }
        e
    }

    /// Energy and gradient, allocating the gradient.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }
}

impl CurlTerm {
    /// Records at a conditioning barrier ([`crate::solve::barrier`]): an axis whose `|cos|`
    /// or gap is under its band's top, or a facing step or rung under
    /// [`CURL_FACING_COND_HI_NM`] perpendicular to it.
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new("curl");
        for r in &self.recs {
            let seg = &self.segments[r.body_a];
            if seg.len() < self.min_bp {
                continue;
            }
            let m = crate::solve::junction::bp_midpoints(pos, seg);
            let mut v = Vec::with_capacity(4);
            let u = match exact_fit(&m) {
                Some(Fit::Exact(f)) => {
                    let gap = if f.sig[1] > 0.0 { 1.0 - f.sig[2] / f.sig[1] } else { 0.0 };
                    v.push(("axis_cos", f.cos_abs, CURL_SIGN_COND_HI));
                    v.push(("axis_gap", gap, CURL_GAP_COND_HI));
                    Some(f.u)
                }
                _ => smoothed_axis(pos, seg, self.min_bp),
            };
            match u {
                Some(u) => {
                    let (rf, sh) = (rung(pos, r), facing(pos, r));
                    let perp = |w: Vec3| norm(sub(w, scale(u, dot(w, u))));
                    v.push(("facing_perp_nm", perp(sh), CURL_FACING_COND_HI_NM));
                    v.push(("rung_perp_nm", perp(rf), CURL_FACING_COND_HI_NM));
                }
                None => v.push(("axis_cos", 0.0, CURL_SIGN_COND_HI)),
            }
            t.record(&v);
        }
        t.finish()
    }
}

impl crate::solve::Term for CurlTerm {
    fn name(&self) -> &'static str {
        "curl"
    }

    fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        CurlTerm::barrier(self, pos)
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }

    fn clear_weights(&mut self) -> usize {
        let n = self.weights.iter().filter(|&&w| w != 1.0).count();
        self.weights.clear();
        n
    }

    fn set_consistent_gradient(&mut self, on: bool) -> bool {
        // Only the frozen-axis approximation has an exact mode to switch to; the analytic
        // gradient already is the energy's.
        let changed = self.frozen_axis && self.consistent != on && !self.recs.is_empty();
        self.consistent = on;
        changed
    }
}

/// Wrap a degree value to `(-180, 180]`.
///
/// Uses `rem_euclid`, not `%` - Rust's `%` follows the dividend's sign and would put negative deviations 360 deg out.
#[must_use]
pub fn wrap180(d: f64) -> f64 {
    (d + 180.0).rem_euclid(360.0) - 180.0
}

#[cfg(test)]
#[path = "../tests/solve_curl.rs"]
mod tests;
