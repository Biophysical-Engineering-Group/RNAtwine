//! Ported from Python `solve/curl.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! **Curl** is a helix's roll about its own axis — specifically, where on the
//! circumference a crossover leaves. This term restrains it harmonically at the
//! design's built azimuth, leaving propeller twist comparatively free.
//!
//! # The anisotropy, and the version that had it backwards
//!
//! An earlier revision restrained the wrong mode. Measured built to that revision:
//! curl swung 105.4 -> 58.9 deg on one design while propeller was pinned 9.1 ->
//! 2.4 — the mode that should be rigid ran free, and the mode that should be soft
//! was flattened. A flat sheet already holds propeller tens of degrees from the ~25
//! deg a free crossover prefers, so restraining propeller adds a second lever
//! fighting the same deflection. Curl is what fixes where a crossover leaves the
//! circumference, and it is what rolls a sheet or kinks a loop out of plane.
//!
//! Rest angle is the **built** azimuth, so designed curvature is free. Pair with
//! `propeller_scale` well below 1 (the adopted path uses 0.25 against curl's 0.5).
//!
//! # THE GRADIENT IS A DELIBERATE APPROXIMATION — do not "fix" it
//!
//! [`CurlTerm::energy_gradient`] freezes the helix axis for the duration of one
//! gradient call and central-differences only the four flanking nucleotides per
//! record. It is therefore the exact derivative of the *frozen-axis* energy, and
//! only an approximation of [`CurlTerm::energy`], which refits the axis on every
//! evaluation.
//!
//! That approximation is **the entire full-model gradient residual** on the adopted
//! path: 1.4e-10 at the built geometry, 1.7e-3 at 0.02 nm perturbation and 7.6e-2
//! at 0.10 nm on `origami_base`, against every other term being exact to <=1e-9.
//! An analytic axis-tracking gradient would be *more* correct and would follow a
//! **different descent path**, so every reference number downstream would change.
//! Reproduce the approximation.
//!
//! # Known failure, carried across
//!
//! `curl_term = true` stalls or fails to converge on box-type designs;
//! `curl_term = false` converges normally there. The default stays on because it is
//! the largest improvement on bundle designs — box runs set the flag off in their
//! own config. **Do not change the default to work around it**: that silently
//! changes every other design too.

use std::collections::BTreeMap;

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{cross, normalized, scale, svd_right};

/// Curl stiffness, pN*nm/rad^2.
///
/// Calibrated from base stacking — the interaction that actually fixes where a
/// crossover leaves the circumference: two GC stacks (2 x 3.4 kcal/mol = 47.2
/// pN*nm) spent over a 15 deg roll gives `k = 2E/theta^2 = 1376`, rounded to 1400.
///
/// For scale, `propeller::K_PROPELLER` is 248: curl is ~5.6x stiffer, which is the
/// anisotropy the designer describes. **Do not raise this** without re-checking
/// that a kissing loop can still close — a loop pays ~7 kT per rung per nm, and a
/// term that outprices loop closure reproduces an old failure in a new place.
pub const K_CURL: f64 = 1400.0;

/// Adopted `curl_scale`.
///
/// A compromise between the radius/eccentricity/separation fit (best near 0.5) and
/// cross-section shape. KL rung separation and twist error are unaffected by it.
/// Python: `CURL_SCALE_DEFAULT`.
pub const CURL_SCALE_DEFAULT: f64 = 0.5;

/// Stiffness ratio, curl to effective propeller, recorded so the intent survives a
/// later change to either constant. Python: `CURL_TO_PROPELLER_RATIO`.
pub const CURL_TO_PROPELLER_RATIO: f64 = 22.5;

/// Minimum stack length, bp, for a trustworthy axis fit.
///
/// Lowered from 11 to 8 once the axis was built exactly from second differences
/// ([`exact_axis`]), which needs only 4 midpoints instead of a one-turn line fit.
/// A floor is still needed: on a deposited structure a 4-bp window gives 11.71 deg
/// mean and 25.16 deg worst error against the full fit; 8 bp is where this reaches
/// the 10-12 bp plateau (3.45 against 2.97 deg).
///
/// The floor applies to **both** flanking stacks per crossover, which is why the
/// value matters for coverage: at 11 only 2 of 12 crossovers qualified on one
/// design (and stiffness cannot compensate for missing records); at 8 it reaches
/// 12 of 12. Python: `MIN_AXIS_BP`.
pub const MIN_AXIS_BP: usize = 8;

/// Minimum midpoints for the exact axis construction (4 = two second differences).
///
/// [`exact_axis`] is exact on ideal helices but on deformed structures needs >=8
/// midpoints to stay within ~2 deg. Other modules' stack-length floors (6, 8, 3)
/// must **not** all be collapsed to this value. Python: `MIN_EXACT_MIDPOINTS`.
pub const MIN_EXACT_MIDPOINTS: usize = 4;

/// Default finite-difference step for the frozen-axis gradient, nm.
pub const CURL_FD_H: f64 = 1e-5;

/// Maximum midpoint separation, nm, for two stacks to count as facing.
pub const MAX_FACING_NM: f64 = 4.0;

/// Helix axis from base-pair midpoints, in closed form rather than by line fitting.
///
/// Python: `_exact_axis`. For an ideal helix the midpoint steps `d_i = m_{i+1} -
/// m_i` share one axial component and differ only by a rotation about the axis, so
/// every second difference `d_{i+1} - d_i` lies in the plane **perpendicular** to
/// it. The axis is therefore the null direction of those second differences —
/// exact from four midpoints, with no one-turn requirement.
///
/// Taking the smallest singular vector of the whole set, rather than one cross
/// product, averages real deformation instead of trusting a single pair.
///
/// Returns `None` when there is not enough stack to form two second differences,
/// and falls back to the mean step for a straight run whose second differences
/// vanish — for an untwisted run the step direction *is* the axis.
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
    let emax = e
        .iter()
        .flat_map(|v| v.iter())
        .fold(0.0_f64, |acc, &x| acc.max(x.abs()));
    if e.len() < 2 || emax < 1e-9 {
        return Some(scale(md, 1.0 / nmd));
    }
    // Smallest right singular vector: `svd_right` orders by DESCENDING singular
    // value, so numpy's `[2][-1]` is row 2 here.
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
/// fallback.
///
/// Python: `_smoothed_axis`. The boxcar averages the midpoint spiral out, which is
/// why it needed a full turn; the second-difference null direction is exact on an
/// ideal helix from four midpoints. The smoothed form is kept for runs the exact
/// one cannot resolve — too short, or second differences that vanish numerically.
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
    // numpy `convolve(..., mode="valid")`: len(M) - w + 1 outputs.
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

/// Angle (rad) of the inter-helix direction about axis `u`, referenced to A's own
/// base-pair vector.
///
/// Python: `_azimuth`. Both vectors are projected perpendicular to `u`, so this is
/// a **pure roll** — unaffected by propeller twist or by sliding along the axis.
/// That separation is what lets curl and propeller be priced independently.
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
///
/// Python: the record dicts from `curl_pairs`.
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

/// One record per crossover: defining nucleotides plus the built curl azimuth.
///
/// Python: `curl_pairs`. A record needs helix A long enough to fit an axis plus the
/// two flanking base pairs. `axis_nt` stores the nucleotide indices whose midpoints
/// define A's axis, **so the gradient knows every coordinate the observable depends
/// on** — even though the frozen-axis gradient then chooses not to difference them.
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
        let mut best: Option<(f64, (usize, usize), (usize, usize))> = None;
        for &pa in sa {
            let ma = scale(
                crate::linalg::add(pos_built.row(pa.0), pos_built.row(pa.1)),
                0.5,
            );
            for &pb in sb {
                let mb = scale(
                    crate::linalg::add(pos_built.row(pb.0), pos_built.row(pb.1)),
                    0.5,
                );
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
        out.push(CurlRecord {
            body_a: ba,
            body_b: bb,
            pair_a: pa,
            pair_b: pb,
            axis_nt,
            rest,
        });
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
    /// Rest azimuths in DEGREES, precomputed — Python keeps `_rest_deg` and does
    /// the wrap arithmetic in degrees, so the conversion order is preserved.
    rest_deg: Vec<f64>,
}

impl CurlTerm {
    /// Build from a built geometry and its junctions. Python: `CurlTerm.__init__`.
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
    ///
    /// Python: `_touched` / `_owner`.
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

    /// The four flanking nucleotides per record — the **only** ones the frozen-axis
    /// gradient differences. Python: `_flank`.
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

    /// One refitted axis per record. Python: `_axes`.
    #[must_use]
    pub fn axes(&self, pos: &Positions) -> Vec<Option<Vec3>> {
        self.recs
            .iter()
            .map(|r| smoothed_axis(pos, &self.segments[r.body_a], self.min_bp))
            .collect()
    }

    /// Current azimuth per record, degrees; `NaN` where the axis or azimuth is
    /// undefined. Python: `azimuths_deg`.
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
    /// Python: `deviation_deg`.
    #[must_use]
    pub fn deviation_deg(&self, pos: &Positions) -> Vec<f64> {
        self.azimuths_deg(pos)
            .into_iter()
            .zip(self.rest_deg.iter())
            .map(|(a, &r)| wrap180(a - r))
            .collect()
    }

    /// Per-record energy for all records at once, against **given** axes.
    ///
    /// Python: `_e_batch`. This is the function the frozen-axis gradient
    /// differences, and the one a per-term gradient check must difference too.
    #[must_use]
    pub fn e_batch(&self, pos: &Positions, axes: &[Option<Vec3>]) -> Vec<f64> {
        let mut out = vec![0.0; self.recs.len()];
        for (i, r) in self.recs.iter().enumerate() {
            let Some(u) = axes[i] else { continue };
            let Some(a) = azimuth(pos, r.pair_a, r.pair_b, u) else {
                continue;
            };
            let d = wrap180(a.to_degrees() - self.rest_deg[i]).to_radians();
            out[i] = 0.5 * self.k * d * d;
        }
        out
    }

    /// Energy with the axis **refitted** per evaluation. Python: `energy`.
    ///
    /// This is the term's true energy. [`Self::energy_gradient`] does *not*
    /// differentiate it — see the module docs.
    #[must_use]
    pub fn energy(&self, pos: &Positions) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        let axes = self.axes(pos);
        self.e_batch(pos, &axes).iter().sum()
    }

    /// Energy and gradient by the **frozen-axis finite difference**.
    ///
    /// Python: `CurlTerm.energy_gradient`. The mechanism, reproduced exactly:
    ///
    /// 1. Refit every record's axis **once** and freeze it.
    /// 2. Energy is the frozen-axis energy at `pos`.
    /// 3. For each of the 4 flanking slots and each of 3 coordinates, perturb every
    ///    record's slot nucleotide by `+/-h` **simultaneously** and central-difference
    ///    the frozen-axis energy. 24 batched evaluations plus the 1 at `pos` — the
    ///    25 the contract names.
    ///
    /// Two details that are not free to change:
    ///
    /// - **Batching across records is observable.** Perturbing all records' slot-0
    ///   nucleotides together is only equivalent to doing them one at a time if no
    ///   nucleotide appears in two records' same slot. Where one does, the batched
    ///   form differences their *sum*, and `np.add.at` accumulates the shared
    ///   derivative twice. Python does this, so this port does.
    /// - **`h = 1e-5`, not the 1e-6 used elsewhere.** The energy is a wrapped
    ///   arctangent of projected vectors; at 1e-6 the cancellation is worse than the
    ///   truncation error it saves.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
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
                // `np.add.at(g, (idx, a), ...)`: accumulate, so a nucleotide
                // appearing twice in this slot gets its derivative added twice.
                for (n, &i) in idx.iter().enumerate() {
                    g[i * 3 + a] += (ep[n] - em[n]) / (2.0 * h);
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
}

/// Wrap a degree value to `(-180, 180]`. Python: `(d + 180.0) % 360.0 - 180.0`.
///
/// Rust's `%` is a remainder (sign follows the dividend) where Python's is a
/// modulo (sign follows the divisor), so `rem_euclid` is the correct operator here.
/// Using `%` would put negative deviations 360 deg out.
#[must_use]
pub fn wrap180(d: f64) -> f64 {
    (d + 180.0).rem_euclid(360.0) - 180.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};

    /// An ideal A-form duplex whose axis is exactly `+z`, plus a second stack
    /// offset along `+x` at a controllable azimuth about that axis.
    fn crossover_fixture(
        n_bp: usize,
        sep: f64,
        azim_deg: f64,
    ) -> (Positions, Vec<Vec<(usize, usize)>>) {
        let (r_bb, rise, delta, tw) = (0.7553_f64, 0.281_f64, 81.39_f64, 32.73_f64);
        let phi = azim_deg.to_radians();
        let mut rows: Vec<Vec3> = Vec::new();
        let mut segs = Vec::new();
        for arm in 0..2 {
            let base = rows.len();
            // Stack B's centre is placed at `azim_deg` around stack A's axis.
            let (cx, cy) = if arm == 0 {
                (0.0, 0.0)
            } else {
                (sep * phi.cos(), sep * phi.sin())
            };
            for k in 0..n_bp {
                let om = tw.to_radians() * k as f64;
                rows.push([cx + r_bb * om.cos(), cy + r_bb * om.sin(), rise * k as f64]);
            }
            for k in 0..n_bp {
                let om = tw.to_radians() * k as f64 + delta.to_radians();
                rows.push([
                    cx + r_bb * om.cos(),
                    cy + r_bb * om.sin(),
                    rise * k as f64 - 0.2732,
                ]);
            }
            segs.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
        }
        (Positions::from_rows(&rows), segs)
    }

    fn term_for(pos: &Positions, segs: &[Vec<(usize, usize)>]) -> CurlTerm {
        let js = find_junctions(pos, segs, COAXIAL_K_THETA, None);
        CurlTerm::new(
            pos,
            segs,
            &js,
            K_CURL,
            CURL_SCALE_DEFAULT,
            MIN_AXIS_BP,
            CURL_FD_H,
        )
    }

    #[test]
    fn the_exact_axis_recovers_an_ideal_helix_axis_from_four_midpoints() {
        // The closed-form claim: exact on an ideal helix with no one-turn
        // requirement. Four midpoints is the minimum (two second differences).
        for n in [4usize, 6, 11, 33] {
            let (pos, segs) = crossover_fixture(n, 2.3, 0.0);
            let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
            let u = exact_axis(&m).expect("n >= 4 midpoints");
            assert!(
                u[2] > 0.999_999_9,
                "n={n}: axis should be +z to 7 digits, got {u:?}"
            );
        }
        // Below the floor: None, not a wrong answer.
        let (pos, segs) = crossover_fixture(3, 2.3, 0.0);
        let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
        assert!(exact_axis(&m).is_none());
    }

    #[test]
    fn a_straight_untwisted_run_falls_back_to_the_step_direction() {
        // Second differences vanish, so the null direction is undefined and the
        // mean step IS the axis. Without this branch the SVD would return an
        // arbitrary direction from a zero matrix.
        let m: Vec<Vec3> = (0..6).map(|k| [0.0, 0.0, 0.281 * k as f64]).collect();
        let u = exact_axis(&m).expect("straight run");
        assert!((u[2] - 1.0).abs() < 1e-15, "{u:?}");
    }

    #[test]
    fn the_exact_axis_beats_a_boxcar_chord_on_a_short_stack() {
        // Why the floor could drop from 11 to 8: the closed form does not need a
        // full turn, where the boxcar chord does.
        let (pos, segs) = crossover_fixture(8, 2.3, 0.0);
        let m = crate::solve::junction::bp_midpoints(&pos, &segs[0]);
        let exact = exact_axis(&m).expect("8 midpoints");
        // The boxcar path with an 8-bp window over 8 midpoints yields ONE output,
        // so it cannot form a chord at all — which is the fallback's limitation.
        let exact_tilt = exact[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        assert!(exact_tilt < 1e-5, "closed form is exact: {exact_tilt} deg");
        // A raw first/last midpoint chord, by contrast, reads the spiral as tilt.
        let chord = normalized(sub(m[m.len() - 1], m[0]), 1e-12).expect("chord");
        let chord_tilt = chord[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        assert!(
            chord_tilt > 1.0,
            "an unsmoothed chord should be visibly tilted, got {chord_tilt} deg"
        );
    }

    #[test]
    fn the_azimuth_is_a_pure_roll_unaffected_by_sliding_along_the_axis() {
        // The projection perpendicular to `u` is what makes curl and propeller
        // independent observables. Sliding stack B along the axis must not move it.
        let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
        let u = [0.0, 0.0, 1.0];
        let (pa, pb) = (segs[0][5], segs[1][5]);
        let a0 = azimuth(&pos, pa, pb, u).expect("defined");
        let mut slid = pos.clone();
        for &(i, j) in &segs[1] {
            for x in [i, j] {
                let r = slid.row(x);
                slid.set_row(x, [r[0], r[1], r[2] + 0.7]);
            }
        }
        let a1 = azimuth(&slid, pa, pb, u).expect("defined");
        assert!(
            (a0 - a1).abs() < 1e-12,
            "axial slide changed the azimuth: {a0} -> {a1}"
        );
        // But ROLLING stack B about the axis does move it, by the roll angle.
        let mut rolled = pos.clone();
        let th = 20.0_f64.to_radians();
        for &(i, j) in &segs[1] {
            for x in [i, j] {
                let r = rolled.row(x);
                rolled.set_row(
                    x,
                    [
                        r[0] * th.cos() - r[1] * th.sin(),
                        r[0] * th.sin() + r[1] * th.cos(),
                        r[2],
                    ],
                );
            }
        }
        let a2 = azimuth(&rolled, pa, pb, u).expect("defined");
        let shift = wrap180((a2 - a0).to_degrees());
        // 15.3704 deg, NOT 20. Rotating stack B by 20 deg about the origin rotates
        // its midpoint `mb` by 20 deg, but the azimuth is the angle of
        // `sh = mb - ma`, and `ma` — stack A's own base-pair midpoint — is NOT at
        // the origin (it sits on A's spiral at radius 0.755 nm). Rotating one end
        // of a chord about a point off that chord turns the chord by less than the
        // rotation. So the test asserts the MEASURED value: Python gives
        // 15.370397070426643 on this fixture and this port gives
        // 15.370397070426634 — agreement to 15 digits.
        assert!(
            (shift - 15.370_397_070_426_64).abs() < 1e-12,
            "azimuth shift {shift} vs Python's 15.370397070426643"
        );
        // The sign and sense are still right: a positive roll gives a positive
        // shift, and it is a large fraction of the roll.
        assert!(shift > 0.7 * 20.0 && shift < 20.0, "shift {shift}");
    }

    #[test]
    fn the_term_rests_at_the_built_azimuth_so_designed_curvature_is_free() {
        for azim in [0.0_f64, 40.0, 130.0, -95.0] {
            let (pos, segs) = crossover_fixture(11, 2.3, azim);
            let t = term_for(&pos, &segs);
            if t.is_empty() {
                continue;
            }
            let (e, g) = t.energy_gradient(&pos);
            assert_eq!(e, 0.0, "azim {azim}: built energy should be identically 0");
            assert!(t.energy(&pos) < 1e-20, "refitting energy too");
            // The FORCE is not identically zero, and that is the finite-difference
            // gradient showing through rather than a bug. At the rest azimuth the
            // energy is a quadratic minimum, so `(E(+h) - E(-h)) / 2h` cancels only
            // to O(h^2) in the truncation and O(eps*E/h) in the rounding; with
            // h = 1e-5 and k = 700 that floor is ~1e-8. Python measures 1.86e-8 to
            // 3.61e-8 across these four fixtures, so this port must land in the same
            // band — a port whose built gradient were EXACTLY zero would have
            // written an analytic gradient and diverged.
            let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
            assert!(
                ginf > 1e-10 && ginf < 1e-6,
                "azim {azim}: built gradient floor {ginf:e} should sit in Python's \
                 1.9e-8 to 3.6e-8 band, not at zero"
            );
        }
    }

    #[test]
    fn rolling_one_helix_about_the_others_axis_costs_energy() {
        let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
        let t = term_for(&pos, &segs);
        assert!(!t.is_empty(), "the fixture must yield a record");
        // Roll stack B 15 deg about stack A's axis (+z through the origin).
        let mut rolled = pos.clone();
        let th = 15.0_f64.to_radians();
        for &(i, j) in &segs[1] {
            for x in [i, j] {
                let r = rolled.row(x);
                rolled.set_row(
                    x,
                    [
                        r[0] * th.cos() - r[1] * th.sin(),
                        r[0] * th.sin() + r[1] * th.cos(),
                        r[2],
                    ],
                );
            }
        }
        let e = t.energy(&rolled);
        let dev = t.deviation_deg(&rolled);
        // PARITY VALUES. Python gives E = 45.728872978344405 and a deviation of
        // 20.710179318544192 deg on this fixture; this port reproduces the energy
        // bit-for-bit.
        //
        // Note the deviation is 20.71 deg for a 15 deg roll, not 15 — the same
        // lever-arm effect as in `the_azimuth_is_a_pure_roll_...`, in the other
        // direction: rolling stack B about the ORIGIN also changes where its
        // closest-facing midpoint is relative to stack A's, so the observable moves
        // by more than the applied roll. `0.5 k (15 deg)^2 = 23.99` is therefore the
        // wrong predictor; `0.5 k (20.7102 deg)^2 = 45.73` is the right one, which is
        // what the assertion below checks.
        assert!(
            (e - 45.728_872_978_344_405).abs() < 1e-9,
            "roll energy {e} vs Python's 45.728872978344405"
        );
        assert!(
            (dev[0] - 20.710_179_318_544_192).abs() < 1e-9,
            "deviation {} vs Python's 20.710179318544192",
            dev[0]
        );
        // And the energy IS the harmonic form evaluated at the measured deviation —
        // so the discrepancy is entirely in the observable, not in the pricing.
        let d = dev[0].to_radians();
        let harmonic = 0.5 * K_CURL * CURL_SCALE_DEFAULT * d * d;
        assert!(
            (e - harmonic).abs() < 1e-9,
            "E {e} should equal 0.5 k dev^2 = {harmonic}"
        );
        let _ = th;
    }

    #[test]
    fn the_deviation_wraps_instead_of_reading_a_full_turn() {
        // A roll of 350 deg is a roll of -10, and `wrap180` is what says so. Rust's
        // `%` would get this wrong on the negative side, hence `rem_euclid`.
        assert!((wrap180(350.0) + 10.0).abs() < 1e-12);
        assert!((wrap180(-350.0) - 10.0).abs() < 1e-12);
        // BOTH boundaries give -180, not +180: Python's `(d + 180) % 360 - 180`
        // maps 180 -> (360 % 360) - 180 = -180 and -180 -> (0 % 360) - 180 = -180.
        // So the range is half-open [-180, 180), and the docstring's "(-180, 180]"
        // describes the intent rather than the arithmetic. Verified against Python
        // directly. `rem_euclid` reproduces it; Rust's `%` would give +180 for the
        // first and -180 for the second, splitting a case Python treats alike.
        assert!((wrap180(180.0) + 180.0).abs() < 1e-12, "{}", wrap180(180.0));
        assert!(
            (wrap180(-180.0) + 180.0).abs() < 1e-12,
            "{}",
            wrap180(-180.0)
        );
        assert!((wrap180(0.0)).abs() < 1e-12);
        // And it is idempotent on an already-wrapped value.
        for d in [-179.0_f64, -90.0, 0.0, 90.0, 179.0] {
            assert!((wrap180(d) - d).abs() < 1e-12, "{d}");
        }
    }

    #[test]
    fn the_gradient_is_exact_for_the_frozen_axis_energy_and_only_that() {
        // THE defining property, as two measurements rather than a comment.
        let (pos, segs) = crossover_fixture(11, 2.3, 40.0);
        let t = term_for(&pos, &segs);
        assert!(!t.is_empty());
        // Perturb so the term is active and the axis is no longer the built one.
        let mut p = pos.clone();
        let th = 12.0_f64.to_radians();
        for &(i, j) in &segs[1] {
            for x in [i, j] {
                let r = p.row(x);
                p.set_row(
                    x,
                    [
                        r[0] * th.cos() - r[1] * th.sin(),
                        r[0] * th.sin() + r[1] * th.cos(),
                        r[2],
                    ],
                );
            }
        }
        // Tilt stack A slightly, so its refitted axis actually moves under
        // perturbation — otherwise frozen and refitting agree trivially.
        for (n, &(i, j)) in segs[0].iter().enumerate() {
            for x in [i, j] {
                let r = p.row(x);
                p.set_row(x, [r[0] + 0.004 * n as f64, r[1], r[2]]);
            }
        }
        let (_e, g) = t.energy_gradient(&p);
        let axes = t.axes(&p);
        let frozen = |q: &Positions| -> f64 { t.e_batch(q, &axes).iter().sum() };

        let flank = t.flank();
        let h = 1e-7;
        let (mut worst_frozen, mut worst_refit) = (0.0_f64, 0.0_f64);
        for &i in &flank {
            for c in 0..3 {
                let mut q = p.clone();
                let orig = q.as_mut_slice()[i * 3 + c];
                q.as_mut_slice()[i * 3 + c] = orig + h;
                let (fp, rp) = (frozen(&q), t.energy(&q));
                q.as_mut_slice()[i * 3 + c] = orig - h;
                let (fm, rm) = (frozen(&q), t.energy(&q));
                let ana = g[i * 3 + c];
                worst_frozen = worst_frozen.max(((fp - fm) / (2.0 * h) - ana).abs());
                worst_refit = worst_refit.max(((rp - rm) / (2.0 * h) - ana).abs());
            }
        }
        // Against the FROZEN energy: exact, to finite-difference precision.
        assert!(
            worst_frozen < 1e-4,
            "the gradient must be exact for the frozen energy, residual {worst_frozen:e}"
        );

        // Against the REFITTING energy, probing every touched coordinate: the
        // approximation shows up, and it must NOT be small. The gradient assigns
        // exactly zero to an axis-only nucleotide whose displacement does move the
        // refitted axis and therefore the energy.
        let axis_only: Vec<usize> = t
            .touched()
            .into_iter()
            .filter(|i| !flank.contains(i))
            .collect();
        assert!(
            !axis_only.is_empty(),
            "helix A's interior nucleotides are axis-only"
        );
        let mut worst_axis_only = 0.0_f64;
        for &i in &axis_only {
            for c in 0..3 {
                let mut q = p.clone();
                let orig = q.as_mut_slice()[i * 3 + c];
                q.as_mut_slice()[i * 3 + c] = orig + h;
                let rp = t.energy(&q);
                q.as_mut_slice()[i * 3 + c] = orig - h;
                let rm = t.energy(&q);
                let ana = g[i * 3 + c];
                assert_eq!(ana, 0.0, "the frozen gradient must be zero at nt {i}");
                worst_axis_only = worst_axis_only.max(((rp - rm) / (2.0 * h) - ana).abs());
            }
        }
        assert!(
            worst_axis_only > 1e-3,
            "the axis-only residual IS the approximation; if it is ~0 the fixture \
             does not exercise axis motion, got {worst_axis_only:e}"
        );
        let _ = worst_refit;
    }

    #[test]
    fn a_stack_shorter_than_the_axis_floor_yields_no_record() {
        // MIN_AXIS_BP is about the AXIS being trustworthy, so the record is dropped
        // rather than fitted from too little.
        let (pos, segs) = crossover_fixture(7, 2.3, 40.0);
        let t = term_for(&pos, &segs);
        assert!(t.is_empty(), "7 bp is below MIN_AXIS_BP = 8");
        assert_eq!(t.energy_gradient(&pos).0, 0.0);
        assert_eq!(t.energy(&pos), 0.0);
    }

    #[test]
    fn stacks_too_far_apart_to_face_each_other_yield_no_record() {
        let (pos, segs) = crossover_fixture(11, 6.0, 0.0);
        let t = term_for(&pos, &segs);
        assert!(
            t.is_empty(),
            "a {MAX_FACING_NM} nm facing cut should drop a 6 nm separation"
        );
    }
}
