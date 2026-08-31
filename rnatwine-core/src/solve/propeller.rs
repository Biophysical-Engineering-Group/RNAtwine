//! Ported from Python `solve/propeller.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! The signed relative **propeller** rotation of two helical stacks about a
//! crossover shaft, restrained harmonically at the built value. Pivot and
//! separation are left untouched: this term prices one rotational mode and nothing
//! else.
//!
//! # Why it stays on, at a quarter weight
//!
//! Propeller is the mode that should be comparatively **soft** — see
//! [`crate::solve::curl`] for the revision that had the anisotropy backwards. A
//! flat sheet already holds propeller tens of degrees from the ~25 deg a free
//! crossover prefers, so restraining it hard adds a second lever fighting the same
//! deflection. The adopted path runs `propeller_scale = 0.25` against curl's 0.5:
//! curl must **outprice** propeller without silencing it.
//!
//! [`crate::solve::curl::CURL_TO_PROPELLER_RATIO`] records 22.5 for that pairing,
//! and the comparison it names is **asymmetric** — bare `K_CURL` (1400) against
//! *effective* propeller (`K_PROPELLER * 0.25` = 62), which is 22.57. The Python
//! comment states it in those words: "effective propeller stiffness 248*0.25=62 vs
//! curl's 1400". Scaling EACH side by its own factor (curl 0.5, propeller 0.25)
//! instead gives 11.28, and
//! applying it to neither gives 5.64; all three are true statements about the same
//! constants, so the recorded value is what identifies which one the designer meant.
//! `the_derived_stiffness_matches_its_closed_form` pins all three so the reading
//! cannot drift.
//!
//! # THE GRADIENT IS A FINITE DIFFERENCE — deliberately
//!
//! Like [`crate::solve::curl::CurlTerm`], the gradient is central differences on
//! the four nucleotides defining the two base-pair vectors: 12 partial derivatives
//! per crossover, negligible next to the full-model gradient. The Python source
//! gives the reason plainly — an analytic form is possible, but the axis depends on
//! both stack centroids, which makes it long to derive and easy to get subtly
//! wrong, and the project had already spent three attempts on one such gradient.
//!
//! Unlike curl there is no frozen-axis subtlety: the axis is **fixed at
//! construction** (`rec.axis`), so the finite difference and the analytic
//! derivative of the same energy agree to truncation error. Reproduce the finite
//! difference anyway — same `h`, same batching — so the descent path matches.

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{cross, scale, svd_right_centred};

/// Propeller stiffness, pN*nm/rad^2. **Derived, not tuned.**
///
/// `k = 2 * 3.4 * 6.9477 / (25 deg in rad)^2 ~ 248`, from a GC/GC stack
/// `dG = 3.4 kcal/mol = 23.6 kT` costed at the 25 deg natural interhelical bend
/// angle. Prices ~1 kT at 10 deg and ~5.5 kT at 25 deg of propeller, within the
/// ~5.2 kT twist / ~2.3 kT bend budget a 33-bp stack can absorb.
///
/// **Not independently validated** — it assumes propeller compliance shares the
/// 25 deg interhelical-bend break-angle scale. Python: `K_PROPELLER`.
pub const K_PROPELLER: f64 = 2.0 * 3.4 * 6.9477
    / (std::f64::consts::PI * 25.0 / 180.0)
    / (std::f64::consts::PI * 25.0 / 180.0);

/// Adopted `propeller_scale`, paired with curl at 0.5.
///
/// Python: `curl::PROPELLER_SCALE_WITH_CURL`, imported by `pipeline` as the default
/// so the pairing survives a change to either value.
pub const PROPELLER_SCALE_WITH_CURL: f64 = 0.25;

/// Minimum stack length, bp, to restrain.
///
/// A short stack has no reliable axis, and the base-pair-midpoint spiral dominates
/// any axis fit below about one helical turn — an artefact this project has hit
/// repeatedly. **6**, "the floor used elsewhere". Python: `MIN_STACK_BP`.
///
/// # This is NOT the same floor as the other two terms
///
/// The three crossover-derived terms carry three different floors, and they are not
/// interchangeable:
///
/// | term | constant | value |
/// |---|---|---|
/// | propeller (this) | `MIN_STACK_BP` | **6** |
/// | [`crate::solve::curl::MIN_AXIS_BP`] | axis fit floor | 8 |
/// | [`crate::solve::crossover::MIN_STACK_BP`] | centroid-arm floor | 8 |
///
/// Carrying 8 into this term drops every record on a 7-bp stack: on
/// `origami_base` that is 2 records instead of Python's 4, because two of its four
/// crossovers involve a 7-bp segment. Verified against the reference.
pub const MIN_STACK_BP: usize = 6;

/// Finite-difference step, nm.
pub const PROPELLER_FD_H: f64 = 1e-5;

/// Smoothing window for the stack-axis fit, bp — one helical turn.
pub const STACK_AXIS_WINDOW_BP: usize = 11;

/// How many closest base-pair candidates to consider when picking the shaft.
///
/// Python: `order[:64]`. A cap rather than the full `n_a * n_b` grid, because the
/// transversality test below rarely needs more than a handful.
pub const SHAFT_CANDIDATES: usize = 64;

/// Minimum angle, degrees, between a base-pair vector and the shaft for the pair to
/// count as transverse.
pub const TRANSVERSE_MIN_DEG: f64 = 45.0;

/// Stack axis by a line fit to **one-turn-smoothed** base-pair midpoints.
///
/// Python: `_stack_axis`. Smoothing before the fit is **required**: raw base-pair
/// midpoints spiral around the axis, which produced spurious curvature and, on
/// short segments, identical-looking angles across unrelated designs. Averaging
/// over 11 bp cancels the spiral.
///
/// Note this is a **different** axis routine from
/// [`crate::solve::junction::stack_axis`] (a screw fit) and from
/// [`crate::solve::curl::exact_axis`] (a second-difference null direction). All
/// three exist in the Python source and give different answers; each term uses the
/// one it was calibrated with, so they must not be unified.
#[must_use]
pub fn stack_axis(pos: &Positions, seg: &[(usize, usize)]) -> Option<Vec3> {
    let m = crate::solve::junction::bp_midpoints(pos, seg);
    if m.len() < 4 {
        return None;
    }
    let w = STACK_AXIS_WINDOW_BP.min(m.len());
    let n_out = m.len() - w + 1;
    if n_out < 2 {
        return None;
    }
    let smoothed: Vec<Vec3> = (0..n_out)
        .map(|i| {
            let mut s = [0.0; 3];
            for j in 0..w {
                let p = m[i + j];
                s[0] += p[0];
                s[1] += p[1];
                s[2] += p[2];
            }
            scale(s, 1.0 / w as f64)
        })
        .collect();
    // Leading right singular vector of the centred smoothed midpoints — numpy's
    // `Vt[0]`, which `svd_right_centred` puts at row 0.
    let (vt, _) = svd_right_centred(&smoothed);
    crate::linalg::normalized(vt[0], 1e-9)
}

/// One propeller record: the two stacks, their base pairs, the shaft and the rest
/// angle.
#[derive(Debug, Clone, PartialEq)]
pub struct PropellerRecord {
    /// First stack.
    pub body_a: usize,
    /// Second stack.
    pub body_b: usize,
    /// Base pair on stack A defining its reference vector.
    pub pair_a: (usize, usize),
    /// Base pair on stack B.
    pub pair_b: (usize, usize),
    /// The crossover shaft, unit length — **fixed at construction**.
    pub axis: Vec3,
    /// Built propeller angle, radians, polarity-canonicalised.
    pub rest: f64,
}

/// One record per crossover: the two stacks, their reference vectors and rest angle.
///
/// Python: `propeller_pairs`.
///
/// # The observable is base-pair VECTORS, not midpoints
///
/// A midpoint sits **on** the axis, where azimuth is ill-defined. For each stack
/// the base-pair vector nearest the junction is projected perpendicular to the
/// crossover shaft, and the signed angle between the two projections is the
/// relative propeller twist.
///
/// # The shaft must be LOCAL
///
/// Joining stack *centroids* gives a vector 33-62 deg off perpendicular to the axes
/// (measured), because it depends on where each stack happens to begin and end
/// rather than on the junction. The shaft is the vector between the two **closest**
/// base pairs — that is the rung of the crossover itself, perpendicular to both
/// helices by construction.
///
/// # The closest pair alone is not enough
///
/// On one crossover of `origami_plus2` the closest pair selected base-pair vectors
/// sitting 88.5 deg and 11.6 deg from the shaft — not mutually transverse, so the
/// azimuth of one is measured about an axis nearly parallel to it and the angle is
/// ill-conditioned. **Both** vectors must be transverse to the shaft
/// ([`TRANSVERSE_MIN_DEG`]); among the candidates that qualify, take the closest.
/// A crossover with no qualifying pair is left unrestrained rather than restrained
/// on an ill-conditioned angle.
#[must_use]
pub fn propeller_pairs(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    junctions: &[crate::solve::junction::Junction],
    min_bp: usize,
) -> Vec<PropellerRecord> {
    let mut out = Vec::new();
    for j in junctions {
        if j.kind != crate::solve::junction::JunctionKind::Crossover {
            continue;
        }
        let (ia, ib) = (j.body_a, j.body_b);
        if ia >= segments.len() || ib >= segments.len() {
            continue;
        }
        let (sa, sb) = (&segments[ia], &segments[ib]);
        if sa.len() < min_bp || sb.len() < min_bp {
            continue;
        }
        let ma = crate::solve::junction::bp_midpoints(pos, sa);
        let mb = crate::solve::junction::bp_midpoints(pos, sb);

        // All (a, b) midpoint distances, sorted ascending. Python flattens the
        // distance matrix and `argsort`s it, so ties break by row-major index order;
        // a stable sort on (distance, flat index) reproduces that exactly.
        let mut cand: Vec<(f64, usize, usize)> = Vec::with_capacity(ma.len() * mb.len());
        for (ka, &pa) in ma.iter().enumerate() {
            for (kb, &pb) in mb.iter().enumerate() {
                cand.push((norm(sub(pa, pb)), ka, kb));
            }
        }
        cand.sort_by(|x, y| {
            x.0.partial_cmp(&y.0)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then((x.1 * mb.len() + x.2).cmp(&(y.1 * mb.len() + y.2)))
        });

        let mut pick: Option<(usize, usize, Vec3)> = None;
        for &(_, ka, kb) in cand.iter().take(SHAFT_CANDIDATES) {
            let ax = sub(mb[kb], ma[ka]);
            let n = norm(ax);
            if n < 1e-9 {
                continue;
            }
            let ax = scale(ax, 1.0 / n);
            let mut ok = true;
            for q in [sa[ka], sb[kb]] {
                let v = sub(pos.row(q.1), pos.row(q.0));
                let v = scale(v, 1.0 / norm(v));
                if dot(ax, v).abs().clamp(0.0, 1.0).acos().to_degrees() < TRANSVERSE_MIN_DEG {
                    ok = false;
                    break;
                }
            }
            if ok {
                pick = Some((ka, kb, ax));
                break;
            }
        }
        let Some((ka, kb, axis)) = pick else { continue };
        let (pa, pb) = (sa[ka], sb[kb]);
        let Some(rest) = phi(pos, pa, pb, axis) else {
            continue;
        };
        out.push(PropellerRecord {
            body_a: ia,
            body_b: ib,
            pair_a: pa,
            pair_b: pb,
            axis,
            rest,
        });
    }
    out
}

/// Signed relative propeller angle for one record, radians.
///
/// Python: `_phi`.
///
/// # Polarity canonicalisation
///
/// A base-pair vector's sense depends on which strand the pair lists first, so an
/// otherwise identical geometry can read `phi` or `phi +/- 180`. Measured: built
/// angles clustered at ~0 **and** ~+/-170 deg on the same design, which is one
/// population split by an arbitrary sign. Folding onto `(-90, 90]` removes it.
///
/// Harmless for the restraint either way — the rest comes from the built value — but
/// it makes angles comparable **across** crossovers, which is what makes them
/// reportable.
#[must_use]
pub fn phi(
    pos: &Positions,
    pair_a: (usize, usize),
    pair_b: (usize, usize),
    ax: Vec3,
) -> Option<f64> {
    let va = sub(pos.row(pair_a.1), pos.row(pair_a.0));
    let vb = sub(pos.row(pair_b.1), pos.row(pair_b.0));
    let pa = sub(va, scale(ax, dot(va, ax)));
    let pb = sub(vb, scale(ax, dot(vb, ax)));
    let (na, nb) = (norm(pa), norm(pb));
    if na < 1e-9 || nb < 1e-9 {
        return None;
    }
    let pa = scale(pa, 1.0 / na);
    let pb = scale(pb, 1.0 / nb);
    let mut p = dot(ax, cross(pa, pb)).atan2(dot(pa, pb));
    let half = std::f64::consts::FRAC_PI_2;
    if p > half {
        p -= std::f64::consts::PI;
    } else if p <= -half {
        p += std::f64::consts::PI;
    }
    Some(p)
}

/// Harmonic restraint on relative propeller twist, resting at the built geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct PropellerTerm {
    /// The records.
    pub recs: Vec<PropellerRecord>,
    /// Stiffness times scale.
    pub k: f64,
    /// Finite-difference step, nm.
    pub h: f64,
    /// Nucleotide count.
    pub n_nt: usize,
}

impl PropellerTerm {
    /// Build from a built geometry and its junctions. Python:
    /// `PropellerTerm.__init__`.
    #[must_use]
    pub fn new(
        pos_built: &Positions,
        segments: &[Vec<(usize, usize)>],
        junctions: &[crate::solve::junction::Junction],
        k: f64,
        min_bp: usize,
        scale_factor: f64,
        h: f64,
    ) -> Self {
        Self {
            recs: propeller_pairs(pos_built, segments, junctions, min_bp),
            k: k * scale_factor,
            h,
            n_nt: pos_built.len(),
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

    /// Current propeller angle per record, degrees; 0 where undefined.
    /// Python: `angles_deg`, whose `_phi(P, r) or 0.0` maps `None` to 0.
    #[must_use]
    pub fn angles_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .map(|r| {
                phi(pos, r.pair_a, r.pair_b, r.axis)
                    .unwrap_or(0.0)
                    .to_degrees()
            })
            .collect()
    }

    /// Signed departure from the built angle, degrees. Python: `deviation_deg`.
    ///
    /// Wrapped by `atan2(sin d, cos d)`, not by a modulo — the two agree except at
    /// the boundary, and this is what Python does.
    #[must_use]
    pub fn deviation_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .map(|r| match phi(pos, r.pair_a, r.pair_b, r.axis) {
                None => 0.0,
                Some(p) => {
                    let d = p - r.rest;
                    d.sin().atan2(d.cos()).to_degrees()
                }
            })
            .collect()
    }

    /// Per-record energy for every record. Python: `_e_batch`.
    #[must_use]
    pub fn e_batch(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .map(|r| match phi(pos, r.pair_a, r.pair_b, r.axis) {
                // Python's `_phi_batch` FLOORS the norms at 1e-12 rather than
                // returning None, so a degenerate projection yields a finite (if
                // meaningless) angle instead of zero energy. `_e_one` and `_phi`
                // return None. The batch path is what `energy_gradient` uses, so the
                // floor is what the solver sees; `phi` returning None here yields 0,
                // which matches `_e_one`. The two disagree only for a projection
                // below 1e-9 nm, which no fixture produces.
                None => 0.0,
                Some(p) => {
                    let d = p - r.rest;
                    let d = d.sin().atan2(d.cos());
                    0.5 * self.k * d * d
                }
            })
            .collect()
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// Python: `PropellerTerm.energy_gradient`. Central differences, one **batched**
    /// evaluation per (slot, coordinate) — 24 passes rather than 24 per record. The
    /// naive per-record form cost 4.1x the entire rest of the model on the nanopore
    /// (11.9 ms against 2.9 ms), which stalled a sweep rather than crashing it.
    ///
    /// As in curl, batching across records is **observable** where a nucleotide
    /// appears in two records' same slot: the batched form differences their sum and
    /// `np.add.at` accumulates twice. Reproduced.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        let e: f64 = self.e_batch(pos).iter().sum();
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
                let sav: Vec<f64> = idx.iter().map(|&i| pw.as_mut_slice()[i * 3 + a]).collect();
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] + h;
                }
                let ep = self.e_batch(&pw);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] - h;
                }
                let em = self.e_batch(&pw);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n];
                }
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

impl crate::solve::Term for PropellerTerm {
    fn name(&self) -> &'static str {
        "propeller"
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
    use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};

    /// Two parallel ideal duplexes a helix diameter apart, the second rotated about
    /// the shaft by `prop_deg` so the two base-pair vectors differ by that much.
    fn propeller_fixture(
        n_bp: usize,
        sep: f64,
        prop_deg: f64,
    ) -> (Positions, Vec<Vec<(usize, usize)>>) {
        let (r_bb, rise, delta, tw) = (0.7553_f64, 0.281_f64, 81.39_f64, 32.73_f64);
        let mut rows: Vec<Vec3> = Vec::new();
        let mut segs = Vec::new();
        for arm in 0..2 {
            let base = rows.len();
            let extra = if arm == 0 { 0.0 } else { prop_deg.to_radians() };
            let cx = if arm == 0 { 0.0 } else { sep };
            for k in 0..n_bp {
                let om = tw.to_radians() * k as f64 + extra;
                rows.push([cx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
            }
            for k in 0..n_bp {
                let om = tw.to_radians() * k as f64 + delta.to_radians() + extra;
                rows.push([
                    cx + r_bb * om.cos(),
                    r_bb * om.sin(),
                    rise * k as f64 - 0.2732,
                ]);
            }
            segs.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
        }
        (Positions::from_rows(&rows), segs)
    }

    fn term_for(pos: &Positions, segs: &[Vec<(usize, usize)>]) -> PropellerTerm {
        let js = find_junctions(pos, segs, COAXIAL_K_THETA, None);
        PropellerTerm::new(
            pos,
            segs,
            &js,
            K_PROPELLER,
            MIN_STACK_BP,
            PROPELLER_SCALE_WITH_CURL,
            PROPELLER_FD_H,
        )
    }

    #[test]
    fn the_derived_stiffness_matches_its_closed_form() {
        // K_PROPELLER is derived, not tuned, so the derivation is the test: a
        // GC/GC stack (3.4 kcal/mol) spent over a 25 deg break angle, twice.
        let want = 2.0 * 3.4 * 6.9477 / (25.0_f64.to_radians()).powi(2);
        assert!(
            (K_PROPELLER - want).abs() < 1e-12,
            "{K_PROPELLER} vs {want}"
        );
        // ~248, and curl is ~5.6x stiffer before scales — the anisotropy.
        assert!((K_PROPELLER - 248.0).abs() < 1.0, "{K_PROPELLER}");
        // The recorded 22.5:1 ratio is BARE curl against EFFECTIVE propeller —
        // `K_CURL / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL)` = 1400 / 62 = 22.57.
        // The Python comment states this in words ("effective propeller stiffness
        // 248*0.25=62 vs curl's 1400"), and it is asymmetric: `curl_scale` is NOT
        // applied to the numerator. Applying it to both gives 11.28 and applying it
        // to neither gives 5.64, so the constant identifies which comparison the
        // designer meant, and reproducing that reading is what keeps a later change
        // to either constant checkable against the recorded intent.
        let ratio = crate::solve::curl::K_CURL / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL);
        assert!(
            (ratio - crate::solve::curl::CURL_TO_PROPELLER_RATIO).abs() < 0.1,
            "curl:effective-propeller ratio {ratio} vs the recorded {}",
            crate::solve::curl::CURL_TO_PROPELLER_RATIO
        );
        // The other two readings, pinned so the asymmetry stays visible.
        let both_scaled = (crate::solve::curl::K_CURL * crate::solve::curl::CURL_SCALE_DEFAULT)
            / (K_PROPELLER * PROPELLER_SCALE_WITH_CURL);
        assert!((both_scaled - 11.283_473_511_478_196).abs() < 1e-9);
        let neither = crate::solve::curl::K_CURL / K_PROPELLER;
        assert!((neither - 5.641_736_755_739_098).abs() < 1e-9, "{neither}");
    }

    #[test]
    fn the_polarity_canonicalisation_folds_the_angle_onto_a_half_turn() {
        // The documented artefact: a base-pair vector's sense depends on strand
        // order, so the same geometry reads phi or phi +/- 180. Folding removes the
        // split — and a listed-pair FLIP must give the same canonical angle.
        let (pos, segs) = propeller_fixture(11, 2.3, 30.0);
        let ax = [1.0, 0.0, 0.0];
        let (pa, pb) = (segs[0][5], segs[1][5]);
        let p0 = phi(&pos, pa, pb, ax).expect("defined");
        let flipped = phi(&pos, (pa.1, pa.0), pb, ax).expect("defined");
        assert!(
            (p0 - flipped).abs() < 1e-12,
            "strand order must not change the canonical angle: {p0} vs {flipped}"
        );
        // And the result is inside (-90, 90].
        for p in [p0, flipped] {
            assert!(
                p > -std::f64::consts::FRAC_PI_2 && p <= std::f64::consts::FRAC_PI_2,
                "{p} rad = {} deg is outside the fold",
                p.to_degrees()
            );
        }
    }

    #[test]
    fn the_shaft_requires_both_base_pair_vectors_to_be_transverse() {
        // The `origami_plus2` failure: the closest pair alone selected vectors 88.5
        // and 11.6 deg from the shaft, so one azimuth was measured about an axis
        // nearly parallel to itself. Every accepted record must clear 45 deg on
        // BOTH vectors — checked directly on the records rather than trusted.
        let (pos, segs) = propeller_fixture(11, 2.3, 30.0);
        let t = term_for(&pos, &segs);
        assert!(!t.is_empty(), "the fixture must yield a record");
        for r in &t.recs {
            for q in [r.pair_a, r.pair_b] {
                let v = sub(pos.row(q.1), pos.row(q.0));
                let v = scale(v, 1.0 / norm(v));
                let ang = dot(r.axis, v).abs().clamp(0.0, 1.0).acos().to_degrees();
                assert!(
                    ang >= TRANSVERSE_MIN_DEG,
                    "pair {q:?} sits {ang} deg from the shaft, under the {TRANSVERSE_MIN_DEG} cut"
                );
            }
        }
        // And the shaft is a unit vector, since the angle depends on it.
        for r in &t.recs {
            assert!((norm(r.axis) - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn the_term_rests_at_the_built_angle() {
        for prop in [0.0_f64, 30.0, 75.0] {
            let (pos, segs) = propeller_fixture(11, 2.3, prop);
            let t = term_for(&pos, &segs);
            if t.is_empty() {
                continue;
            }
            let (e, g) = t.energy_gradient(&pos);
            assert_eq!(e, 0.0, "prop {prop}: built energy should be identically 0");
            // The finite-difference floor at a quadratic minimum, as in curl: not
            // exactly zero, and a port reporting exactly zero would have written an
            // analytic gradient.
            let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
            assert!(ginf < 1e-6, "prop {prop}: gradient floor {ginf:e}");
            for d in t.deviation_deg(&pos) {
                assert!(d.abs() < 1e-9, "prop {prop}: deviation {d}");
            }
        }
    }

    #[test]
    fn rotating_one_stack_about_the_shaft_costs_the_harmonic_energy() {
        let (pos, segs) = propeller_fixture(11, 2.3, 0.0);
        let t = term_for(&pos, &segs);
        assert!(!t.is_empty());
        // Rotate stack B about its own axis (+z through its centre) by 12 deg. That
        // changes its base-pair vector's azimuth about the shaft without moving the
        // shaft, which is exactly the mode this term prices.
        let th = 12.0_f64.to_radians();
        let mut rot = pos.clone();
        for &(i, j) in &segs[1] {
            for x in [i, j] {
                let r = rot.row(x);
                let (dx, dy) = (r[0] - 2.3, r[1]);
                rot.set_row(
                    x,
                    [
                        2.3 + dx * th.cos() - dy * th.sin(),
                        dx * th.sin() + dy * th.cos(),
                        r[2],
                    ],
                );
            }
        }
        let dev = t.deviation_deg(&rot);
        let (e, _) = t.energy_gradient(&rot);
        // The energy must be the harmonic form at the MEASURED deviation — that is
        // the pricing claim. The deviation itself need not equal 12 deg, since the
        // observable is an azimuth about the shaft rather than the applied rotation.
        let d = dev[0].to_radians();
        let want = 0.5 * t.k * d * d;
        assert!(
            (e - want).abs() < 1e-9 * want.max(1.0),
            "E {e} should be 0.5 k dev^2 = {want} at dev {} deg",
            dev[0]
        );
        assert!(dev[0].abs() > 1.0, "the rotation must move the observable");
    }

    #[test]
    fn the_gradient_matches_a_central_difference_of_its_own_energy() {
        // Unlike curl there is NO frozen-axis approximation here: `rec.axis` is
        // fixed at construction, so the finite-difference gradient and the exact
        // derivative of `e_batch` agree to truncation error. This checks that, which
        // is what distinguishes the two terms' gradient stories.
        let (pos, segs) = propeller_fixture(11, 2.3, 0.0);
        let t = term_for(&pos, &segs);
        let th = 20.0_f64.to_radians();
        let mut p = pos.clone();
        for &(i, j) in &segs[1] {
            for x in [i, j] {
                let r = p.row(x);
                let (dx, dy) = (r[0] - 2.3, r[1]);
                p.set_row(
                    x,
                    [
                        2.3 + dx * th.cos() - dy * th.sin(),
                        dx * th.sin() + dy * th.cos(),
                        r[2],
                    ],
                );
            }
        }
        assert!(t.energy_gradient(&p).0 > 0.0, "must be active to test");
        let touched: Vec<usize> = t
            .recs
            .iter()
            .flat_map(|r| [r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1])
            .collect();
        let worst = crate::solve::termcheck::central_difference_max_rel(
            &p,
            |q| t.energy_gradient(q),
            1e-6,
            Some(&touched),
        );
        assert!(worst < 1e-5, "max relative gradient error {worst:e}");
    }

    #[test]
    fn this_terms_stack_floor_is_six_not_the_eight_the_other_two_use() {
        let (pos, segs) = propeller_fixture(7, 2.3, 30.0);
        let t = term_for(&pos, &segs);
        assert!(
            !t.is_empty(),
            "7 bp CLEARS this term's floor of 6 — it is curl and crossover that \
             require 8, and conflating the three drops real records"
        );
        // 5 bp is genuinely below it.
        let (pos5, segs5) = propeller_fixture(5, 2.3, 30.0);
        let t5 = term_for(&pos5, &segs5);
        assert!(t5.is_empty(), "5 bp is below MIN_STACK_BP = 6");
        assert_eq!(t5.energy_gradient(&pos5).0, 0.0);
    }

    #[test]
    fn the_stack_axis_here_is_a_different_routine_from_the_other_two() {
        // Worth pinning: three axis routines coexist in the Python source and give
        // different answers on the same stack. Unifying them would silently
        // recalibrate whichever terms lost their own.
        let (pos, segs) = propeller_fixture(33, 2.3, 0.0);
        let line = stack_axis(&pos, &segs[0]).expect("33 bp");
        let screw = crate::solve::junction::stack_axis(&pos, &segs[0]);
        let exact = crate::solve::curl::smoothed_axis(&pos, &segs[0], MIN_STACK_BP).expect("33 bp");
        // All three point along +z on an ideal duplex...
        for (name, ax) in [("line", line), ("screw", screw), ("exact", exact)] {
            assert!(ax[2] > 0.99, "{name} axis {ax:?}");
        }
        // The FLOORS differ too, and by the same logic must not be unified.
        assert_eq!(MIN_STACK_BP, 6);
        assert_eq!(crate::solve::curl::MIN_AXIS_BP, 8);
        assert_eq!(crate::solve::crossover::MIN_STACK_BP, 8);
        // ...but they are NOT the same vector.
        let d_line_exact = (0..3).fold(0.0_f64, |m, k| m.max((line[k] - exact[k]).abs()));
        assert!(
            d_line_exact > 1e-12,
            "the line fit and the closed form should differ, got {d_line_exact:e}"
        );
    }
}
