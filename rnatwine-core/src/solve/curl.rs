//! Curl restrains a helix's roll about its own axis - where on the
//! circumference a crossover leaves - harmonically at the built azimuth,
//! leaving propeller twist comparatively free.
//!
//! The gradient freezes the helix axis per call; this must not be "fixed": every result
//! descends it. It is only an approximation of the energy, and where the approximation is
//! most of what is left a relax stalls. The curl polish ([`crate::pipeline`]) then continues
//! a stalled final relax with the exact gradient ([`CurlTerm::consistent`]); a relax that
//! converges never sees it.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeMap;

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

/// Helix axis from base-pair midpoints, via the null direction of second
/// differences - exact from four midpoints, no one-turn requirement.
/// Returns `None` with too few midpoints; falls back to the mean step if second differences vanish.
#[must_use]
pub fn exact_axis(m: &[Vec3]) -> Option<Vec3> {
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
        return Some(scale(md, 1.0 / nmd));
    }
    // Smallest right singular vector: `svd_right` orders by DESCENDING singular
    // value, so index 2 is the smallest here.
    let (vt, _) = svd_right(&e);
    let u = vt[2];
    let n = norm(u);
    if n < 1e-12 {
        return Some(scale(md, 1.0 / nmd));
    }
    let u = scale(u, 1.0 / n);
    // Sign fix-up against the mean step, so the axis follows the stack's own
    // progression rather than the arbitrary sign the decomposition returns.
    Some(if dot(u, md) > 0.0 { u } else { scale(u, -1.0) })
}

/// Helix axis for one stack: the closed form, with a boxcar-smoothed chord as
/// fallback for runs the exact form cannot resolve — too short, or second
/// differences that vanish numerically.
#[must_use]
pub fn smoothed_axis(pos: &Positions, seg: &[(usize, usize)], turn_bp: usize) -> Option<Vec3> {
    if seg.len() < turn_bp {
        return None;
    }
    let m = crate::solve::junction::bp_midpoints(pos, seg);
    if let Some(u) = exact_axis(&m) {
        return Some(u);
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
    normalized(v, 1e-9)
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

/// Harmonic restraint on curl azimuth, resting at the built geometry.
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
    /// Differentiate the true energy, the axis refitted per evaluation, instead of the
    /// frozen-axis energy: the curl polish only. False from [`Self::new`].
    pub consistent: bool,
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

    /// Per-record energy for all records at once, against given axes.
    ///
    /// Both the frozen-axis gradient and any per-term gradient check difference this.
    #[must_use]
    pub fn e_batch(&self, pos: &Positions, axes: &[Option<Vec3>]) -> Vec<f64> {
        let mut out = vec![0.0; self.recs.len()];
        for (i, r) in self.recs.iter().enumerate() {
            let Some(u) = axes[i] else { continue };
            let Some(a) = azimuth(pos, r.pair_a, r.pair_b, u) else {
                continue;
            };
            let d = wrap180(a.to_degrees() - self.rest_deg[i]).to_radians();
            out[i] = 0.5 * self.k * d * d * self.weights.get(i).copied().unwrap_or(1.0);
        }
        out
    }

    /// Energy with the axis refitted per evaluation - the term's true energy.
    ///
    /// [`Self::energy_gradient`] does not differentiate this; see the module docs.
    #[must_use]
    pub fn energy(&self, pos: &Positions) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        let axes = self.axes(pos);
        self.e_batch(pos, &axes).iter().sum()
    }

    /// Energy and gradient by the frozen-axis finite difference.
    ///
    /// `h = 1e-5` (1e-6 cancels worse); batching double-counts a shared nucleotide's derivative across records by design - preserve this.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        if self.consistent {
            return self.accumulate_consistent(pos, g);
        }
        let axes = self.axes(pos);
        let e: f64 = self.e_batch(pos, &axes).iter().sum();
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
                let ep = self.e_batch(&pw, &axes);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] - h;
                }
                let em = self.e_batch(&pw, &axes);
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

    /// Record `i`'s true energy, its axis refitted.
    fn e_one(&self, pos: &Positions, i: usize) -> f64 {
        let r = &self.recs[i];
        let Some(u) = smoothed_axis(pos, &self.segments[r.body_a], self.min_bp) else {
            return 0.0;
        };
        let Some(a) = azimuth(pos, r.pair_a, r.pair_b, u) else {
            return 0.0;
        };
        let d = wrap180(a.to_degrees() - self.rest_deg[i]).to_radians();
        0.5 * self.k * d * d * self.weights.get(i).copied().unwrap_or(1.0)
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

impl crate::solve::Term for CurlTerm {
    fn name(&self) -> &'static str {
        "curl"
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
        let changed = self.consistent != on && !self.recs.is_empty();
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
