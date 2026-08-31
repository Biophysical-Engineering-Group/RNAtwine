//! Ported from Python `solve/crossover.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! A saturating three-point angle restraint at every crossover, pulling each
//! toward the natural out-of-plane angle a free crossover prefers.
//!
//! # The one term that is NOT zero at the built geometry
//!
//! Every other term in the adopted set rests at the input geometry and therefore
//! contributes nothing there. This one does not, **by design**: an RNA origami
//! forces its crossovers parallel, so the folded state is strained, and
//! representing that stored tension is the entire point. It is 96.62 of 3HT's
//! 238.23 kT built energy and 401.13 of the nanopore's.
//!
//! A port that "fixed" this by resting at the built angle would silently delete
//! the only term that knows the input is strained.
//!
//! # Two instances, one type
//!
//! [`CrossoverAngle`] is instantiated twice on the adopted path:
//!
//! 1. as the **crossover** term, over junctions classified `crossover` by
//!    [`crate::solve::junction::find_junctions`], with the flat-bottom band on;
//! 2. as the **kl_coax** term via [`kl_coaxial_term`], over `stemA | KL | stemB`
//!    triples, with no band and a rest angle *measured* from the design's own
//!    formed loops.
//!
//! The second is not a separate physics — it is the same restraint applied to a
//! different triple set, which is why Python reuses the class and this port reuses
//! the type.

use std::collections::BTreeSet;

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{mean, scale};
use crate::solve::junction::{Junction, JunctionKind};

/// Base pairs at each end used to define a centroid.
///
/// One helical turn is 11 bp; 6 averages out most of the base-pair-midpoint spiral
/// (the artefact that makes short-stem axis fits unreliable) while still leaving a
/// usable lever arm on a 13-bp stem. Python: `N_REF_BP`.
pub const N_REF_BP: usize = 6;

/// Skip stacks shorter than this.
///
/// Below ~8 bp a centroid pair does not define a direction well enough to restrain
/// an angle to a few degrees. Python: `MIN_STACK_BP`.
pub const MIN_STACK_BP: usize = 8;

/// Maximum built bend, degrees, before a crossover triple is rejected as invalid.
///
/// Python: the `max_built_bend_deg` default. Generous on purpose — real
/// forced-parallel crossovers measured 2.3-2.6 deg and even the loosest genuine
/// ones sat near 58.
pub const MAX_BUILT_BEND_DEG: f64 = 75.0;

/// Lower edge of the flat-bottom band, degrees of bend away from collinear.
///
/// Band is the measured 10th-90th percentile over n=52 crossovers in six
/// sheet/bundle RNA structures. **Must not include PX/aptamer tiles** — a different
/// motif, non-parallel. Python: `NATURAL_BEND_LO_DEG`.
pub const NATURAL_BEND_LO_DEG: f64 = 8.2;

/// Upper edge of the flat-bottom band, degrees.
pub const NATURAL_BEND_HI_DEG: f64 = 33.6;

/// Stiffness outside the band, pN*nm/rad^2.
///
/// The geometric mean of two independent estimates, neither authoritative alone:
/// the stacking-derived 409 and an equipartition estimate of 3732 from the
/// within-position motion of the experimental table (sd 1.3-4.3 deg, median 2.0).
/// `sqrt(409 * 3732) = 1235`. The 3732 is an **upper** bound — 3DVA components are
/// the dominant refinement modes, not a full thermal ensemble, so the observed sd
/// understates real motion. Python: `CROSSOVER_K_BAND`.
pub const CROSSOVER_K_BAND: f64 = 1235.0;
/// Stiffness of the KL coaxial-alignment restraint, pN*nm/rad^2.
///
/// Set at the continuous-duplex value, because that is the claim being modelled: a
/// **formed** kissing loop plus its two flanking stems is one helix, not three
/// pieces. Python: `KL_COAX_K`.
pub const KL_COAX_K: f64 = 979.0;

/// Saturation cap for the KL coaxial term, kcal/mol.
///
/// Same reasoning as the crossover term: an unbounded harmonic invents strain no
/// real stack could store. Python: `KL_COAX_CAP_KCAL`.
pub const KL_COAX_CAP_KCAL: f64 = 3.4;

/// Default saturation cap for the crossover term, kcal/mol.
pub const CROSSOVER_CAP_KCAL: f64 = 3.4;

/// pN*nm per kcal/mol. Python: the `6.9477` factor, a project constant.
pub const PN_NM_PER_KCAL: f64 = 6.9477;

/// One three-point restraint: two distal centroid groups and the junction group.
///
/// Python: the record dicts from `find_crossover_angles` / `kl_coaxial_records`.
#[derive(Debug, Clone, PartialEq)]
pub struct AngleRecord {
    /// Nucleotides of stack A's distal end.
    pub far_a: Vec<usize>,
    /// Nucleotides at the junction (two base pairs from each stack).
    pub mid: Vec<usize>,
    /// Nucleotides of stack B's distal end.
    pub far_b: Vec<usize>,
    /// The three-point angle at the built geometry, degrees.
    pub built_angle_deg: f64,
    /// Source stacks, for the crossover instance.
    pub bodies: Option<(usize, usize)>,
    /// Source kissing loop and whether it was formed, for the `kl_coax` instance.
    pub kl: Option<(usize, bool)>,
}

/// A rejected crossover triple, kept so the census is auditable.
#[derive(Debug, Clone, PartialEq)]
pub struct RejectedRecord {
    /// Source stacks.
    pub bodies: (usize, usize),
    /// The built angle that failed the test, degrees.
    pub built_angle_deg: f64,
    /// Why it was rejected.
    pub reason: String,
}

/// Sorted, deduplicated nucleotide indices of a set of base pairs.
fn flatten(pairs: &[(usize, usize)]) -> Vec<usize> {
    let s: BTreeSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    s.into_iter().collect()
}

/// Locate crossovers and build the three centroid groups for each.
///
/// Python: `find_crossover_angles`. Returns `(accepted, rejected)`.
///
/// # The antiparallel test, and why it rejects rather than clamps
///
/// A crossover joins two stacks running roughly antiparallel along the lattice, so
/// the three-point angle `far_a - junction - far_b` should be near 180 deg (forced
/// parallel) and never far below it. Measured built bends of 119-126 deg on some
/// designs are **not** crossovers bending: they are cases where the two centroid
/// arms point the same way, so the angle opens on the other side of the junction
/// and the construction is invalid. Restraining that quantity would restrain
/// something other than what the name says, so it is rejected.
///
/// This is why the nanopore has 7 accepted and 8 rejected triples out of 92
/// `crossover`-class junctions — the census is real, not a bug.
#[must_use]
pub fn find_crossover_angles(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    n_ref: usize,
    min_bp: usize,
    junctions: &[Junction],
    max_built_bend_deg: f64,
) -> (Vec<AngleRecord>, Vec<RejectedRecord>) {
    let mids: Vec<Vec<Vec3>> = segments
        .iter()
        .map(|s| crate::solve::junction::bp_midpoints(pos, s))
        .collect();

    let mut out = Vec::new();
    let mut rejected = Vec::new();
    for j in junctions {
        if j.kind != JunctionKind::Crossover {
            continue;
        }
        let (a, b) = (j.body_a, j.body_b);
        if a >= segments.len() || b >= segments.len() {
            continue;
        }
        let (sa, sb) = (&segments[a], &segments[b]);
        if sa.len() < min_bp || sb.len() < min_bp {
            continue;
        }
        let (ma, mb) = (&mids[a], &mids[b]);

        // Which end of each stack faces the other stack?
        let cb = mean(mb);
        let ca = mean(ma);
        let a_head = norm(sub(ma[0], cb)) < norm(sub(ma[ma.len() - 1], cb));
        let b_head = norm(sub(mb[0], ca)) < norm(sub(mb[mb.len() - 1], ca));

        let na = n_ref.min(sa.len());
        let nb = n_ref.min(sb.len());
        // Proximal: the two base pairs nearest the junction. Distal: `n_ref` pairs
        // at the other end, which is where the lever arm comes from.
        let prox_a: &[(usize, usize)] = if a_head {
            &sa[..2]
        } else {
            &sa[sa.len() - 2..]
        };
        let prox_b: &[(usize, usize)] = if b_head {
            &sb[..2]
        } else {
            &sb[sb.len() - 2..]
        };
        let far_a: &[(usize, usize)] = if a_head {
            &sa[sa.len() - na..]
        } else {
            &sa[..na]
        };
        let far_b: &[(usize, usize)] = if b_head {
            &sb[sb.len() - nb..]
        } else {
            &sb[..nb]
        };

        let mut mid_pairs: Vec<(usize, usize)> = prox_a.to_vec();
        mid_pairs.extend_from_slice(prox_b);
        let rec_far_a = flatten(far_a);
        let rec_mid = flatten(&mid_pairs);
        let rec_far_b = flatten(far_b);

        let p_a = centroid_of(pos, &rec_far_a);
        let p_j = centroid_of(pos, &rec_mid);
        let p_b = centroid_of(pos, &rec_far_b);
        let u = sub(p_a, p_j);
        let v = sub(p_b, p_j);
        let (nu, nv) = (norm(u), norm(v));
        if nu < 1e-9 || nv < 1e-9 {
            continue;
        }
        let cosang = (dot(scale(u, 1.0 / nu), scale(v, 1.0 / nv))).clamp(-1.0, 1.0);
        let built_angle_deg = cosang.acos().to_degrees();

        if 180.0 - built_angle_deg > max_built_bend_deg {
            rejected.push(RejectedRecord {
                bodies: (a, b),
                built_angle_deg,
                // Python formats with "%.0f", which rounds half to even; Rust's
                // `{:.0}` rounds half away from zero. The strings differ only on an
                // exact .5, and the field is diagnostic, so the difference is
                // recorded here rather than worked around.
                reason: format!(
                    "arms not antiparallel (bend {:.0} deg)",
                    180.0 - built_angle_deg
                ),
            });
            continue;
        }
        out.push(AngleRecord {
            far_a: rec_far_a,
            mid: rec_mid,
            far_b: rec_far_b,
            built_angle_deg,
            bodies: Some((a, b)),
            kl: None,
        });
    }
    (out, rejected)
}

/// Mean position of a nucleotide group.
fn centroid_of(pos: &Positions, idx: &[usize]) -> Vec3 {
    let mut s = [0.0; 3];
    for &i in idx {
        let p = pos.row(i);
        s[0] += p[0];
        s[1] += p[1];
        s[2] += p[2];
    }
    scale(s, 1.0 / idx.len() as f64)
}

/// Saturating three-point angle restraint. Python: `CrossoverAngle`.
///
/// `rest` is the restrained three-point angle in radians (`pi - rest_bend`), so a
/// rest *bend* of 24.1 deg means a rest angle of 155.9 deg.
///
/// # The saturation, and why it is not a plain harmonic
///
/// `E = cap * (1 - exp(-x))` with `x = 0.5 k d^2 / cap`. For small `d` this is
/// `0.5 k d^2` — an ordinary harmonic — and it saturates smoothly at `cap` for
/// large `d`. The reason is physical: an unbounded harmonic invents strain that no
/// real stack could store, and the cap is set at a stacking free energy (3.4
/// kcal/mol) because that is what a crossover can actually give up.
///
/// The gradient inherits `exp(-x)`, so a fully saturated crossover exerts almost
/// **no** force. That interacts with the band form in a way the Python source
/// records as a measured negative result; see [`Self::band`].
#[derive(Debug, Clone, PartialEq)]
pub struct CrossoverAngle {
    /// The restrained triples.
    pub recs: Vec<AngleRecord>,
    /// Triples rejected at construction.
    pub rejected: Vec<RejectedRecord>,
    /// Rest angle, radians (`pi - rest_bend`).
    pub rest: f64,
    /// Flat-bottom band in **bend** radians, `(lo, hi)`, when active.
    ///
    /// Inside the band the energy is exactly zero and so is the gradient.
    ///
    /// **Measured worse than the single-angle form** on the one criterion tied to
    /// experiment, which is worth knowing before treating the band as an
    /// improvement: over 17 designs and 94 crossovers scored against the
    /// experimental band 9.2-26.7 deg, the single angle at 24.1 deg (k=409) hit
    /// 64/94 (68%) while the flat band (k=1235) hit only 39/94 (41%). The flat
    /// bottom has zero gradient inside the band, so it only pushes crossovers to
    /// the nearest *edge*, and with the saturation cap far-outside crossovers feel
    /// almost no force — edge-parked crossovers then get pushed back out by the
    /// lattice. Clash and planarity do not separate the two forms, so the band
    /// criterion is the only discriminator and it favours the single angle.
    ///
    /// The band's premise (theta is per-site, 84% of variance between sites) is
    /// still correct, but acting on it needs per-crossover rest angles, which is
    /// unsolved. **The adopted path runs with the band ON**, so that is what this
    /// port reproduces.
    pub band: Option<(f64, f64)>,
    /// Stiffness, pN*nm/rad^2, times the caller's scale.
    pub k: f64,
    /// Saturation cap in pN*nm, times the caller's scale.
    pub cap: f64,
    /// Nucleotide count, for gradient sizing.
    pub n_nt: usize,
    /// The Python slot name — `"crossover"` or `"kl_coax"`.
    slot: &'static str,
}

impl CrossoverAngle {
    /// Build over junction-derived crossover triples. Python:
    /// `CrossoverAngle.__init__` with `recs=None`.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn new(
        pos0: &Positions,
        segments: &[Vec<(usize, usize)>],
        rest_bend_deg: f64,
        band_deg: Option<(f64, f64)>,
        k_theta: f64,
        cap_kcal: f64,
        n_ref: usize,
        min_bp: usize,
        junctions: &[Junction],
        max_built_bend_deg: f64,
        scale_factor: f64,
    ) -> Self {
        let (recs, rejected) =
            find_crossover_angles(pos0, segments, n_ref, min_bp, junctions, max_built_bend_deg);
        Self::from_records(
            recs,
            rejected,
            rest_bend_deg,
            band_deg,
            k_theta,
            cap_kcal,
            scale_factor,
            pos0.len(),
            "crossover",
        )
    }

    /// Build from pre-computed records. Python: `CrossoverAngle.__init__` with
    /// `recs` supplied, which is how `kl_coaxial_term` constructs the second
    /// instance.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn from_records(
        recs: Vec<AngleRecord>,
        rejected: Vec<RejectedRecord>,
        rest_bend_deg: f64,
        band_deg: Option<(f64, f64)>,
        k_theta: f64,
        cap_kcal: f64,
        scale_factor: f64,
        n_nt: usize,
        slot: &'static str,
    ) -> Self {
        Self {
            recs,
            rejected,
            rest: std::f64::consts::PI - rest_bend_deg.to_radians(),
            band: band_deg.map(|(a, b)| (a.min(b).to_radians(), a.max(b).to_radians())),
            k: k_theta * scale_factor,
            cap: cap_kcal * PN_NM_PER_KCAL * scale_factor,
            n_nt,
            slot,
        }
    }

    /// Number of restrained triples. Python: `self.n`.
    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// The three centroids of each record. Python: `_centroids`.
    #[must_use]
    pub fn centroids(&self, pos: &Positions) -> Vec<(Vec3, Vec3, Vec3)> {
        self.recs
            .iter()
            .map(|r| {
                (
                    centroid_of(pos, &r.far_a),
                    centroid_of(pos, &r.mid),
                    centroid_of(pos, &r.far_b),
                )
            })
            .collect()
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// Python: `CrossoverAngle.energy_gradient`. The gradient distributes each
    /// centroid's force **evenly over that centroid's nucleotides** (`g[ia] += gA /
    /// len(ia)`), which is the derivative of the mean — not a per-nucleotide
    /// weighting.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() || self.k <= 0.0 || self.cap <= 0.0 {
            return 0.0;
        }
        let mut e = 0.0;
        for r in &self.recs {
            let p_a = centroid_of(pos, &r.far_a);
            let p_j = centroid_of(pos, &r.mid);
            let p_b = centroid_of(pos, &r.far_b);
            let u = sub(p_a, p_j);
            let v = sub(p_b, p_j);
            let (nu, nv) = (norm(u), norm(v));
            if nu < 1e-9 || nv < 1e-9 {
                continue;
            }
            let uh = scale(u, 1.0 / nu);
            let vh = scale(v, 1.0 / nv);
            // Python clamps to +/-(1 - 1e-12), NOT to +/-1: at exactly +/-1 the
            // `1/sin` factor in the gradient is singular, so the clamp keeps the
            // derivative finite. Reproduced exactly — clamping to 1.0 would give a
            // NaN gradient on a perfectly collinear triple.
            let c = dot(uh, vh).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
            let th = c.acos();
            let d = match self.band {
                None => th - self.rest,
                Some((lo, hi)) => {
                    let bend = std::f64::consts::PI - th; // 0 = collinear
                    if lo <= bend && bend <= hi {
                        continue; // inside the observed band: free
                    }
                    th - (std::f64::consts::PI - if bend < lo { lo } else { hi })
                }
            };
            let x = 0.5 * self.k * d * d / self.cap;
            let ex = (-x).exp();
            e += self.cap * (1.0 - ex);
            let de_dth = self.k * d * ex; // smooth, -> 0 when saturated
            let s = (1.0 - c * c).max(1e-12).sqrt();
            let dth_dc = -1.0 / s;
            // d(cos)/d(pA) and d(cos)/d(pB) for a unit-vector dot product.
            let dc_dpa = scale(sub(vh, scale(uh, c)), 1.0 / nu);
            let dc_dpb = scale(sub(uh, scale(vh, c)), 1.0 / nv);
            let f = de_dth * dth_dc;
            let ga = scale(dc_dpa, f);
            let gb = scale(dc_dpb, f);
            // pJ enters through both u and v.
            let gj = scale(crate::linalg::add(ga, gb), -1.0);
            for (idx, force) in [(&r.far_a, ga), (&r.far_b, gb), (&r.mid, gj)] {
                let w = 1.0 / idx.len() as f64;
                for &i in idx {
                    g[i * 3] += force[0] * w;
                    g[i * 3 + 1] += force[1] * w;
                    g[i * 3 + 2] += force[2] * w;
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

    /// The Python slot name this instance reports through [`crate::solve::Term`].
    ///
    /// Exposed because the two instances differ ONLY in this label plus their
    /// records, and the reference dumps are keyed by it — a swap would make both
    /// terms parity-check against the wrong slot.
    #[must_use]
    pub fn slot_name(&self) -> &'static str {
        self.slot
    }
}

impl crate::solve::Term for CrossoverAngle {
    fn name(&self) -> &'static str {
        self.slot
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

/// One kissing loop, as much of it as the coaxial term needs.
#[derive(Debug, Clone, PartialEq)]
pub struct KlSpec {
    /// The loop's base pairs, ordered rung 0..n-1 along the interface.
    pub pairs: Vec<(usize, usize)>,
}

/// What [`kl_coaxial_records`] found, for the parity record and the skip decision.
#[derive(Debug, Clone, PartialEq)]
pub struct KlCoaxInfo {
    /// Records built.
    pub n_recs: usize,
    /// How many loops were geometrically formed.
    pub n_formed: usize,
    /// Median built angle over the formed loops, degrees — `None` when there are
    /// none, in which case the caller must **skip** the term.
    pub rest_deg: Option<f64>,
    /// Built angle per record, degrees.
    pub built: Vec<f64>,
}

/// Build `stemA | KL | stemB` triples, one per kissing loop.
///
/// Python: `kl_coaxial_records`. Returns `(records, info)`.
///
/// # The physics
///
/// When a KL forms, the KL-KL interface and both flanking helices become
/// essentially **one unit**, so the phase at the interface has to match and any
/// offset must be averaged out over the helix length by over/under-twisting rather
/// than by kinking at the bulge.
///
/// # The rest angle is MEASURED, not assumed
///
/// It is the median built angle over the design's already-formed loops. A nominal
/// 180 deg would be wrong — it would fight whatever alignment the exporter's own
/// formed loops have, which is an error already made once in this project with the
/// KL-stem braces. Taking it from a formed loop in the same design makes the term
/// add ~0 energy where the input is already correct, and drives an open loop toward
/// the alignment its formed siblings have. Measured values cluster near 148.6 deg,
/// not 180.
///
/// # Anchoring is per NUCLEOTIDE, not per base-pair midpoint
///
/// For an **open** loop the two halves are far apart (2.213 nm measured), so the
/// pair midpoint lands in empty space and no bulge is within 1.0 nm of it. A
/// midpoint-anchored search therefore silently skipped exactly the loop that needs
/// to close — the term became a no-op on the failing case, and scaling it 16x moved
/// the register by 1.3 deg because it was only ever restraining loops that were
/// already correct.
///
/// `bulge_pairs` are the trans-WC non-canonical pairs from
/// `model::kissing_loop::bulge_pairs`, passed in because that module belongs to the
/// KL track.
#[must_use]
pub fn kl_coaxial_records(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KlSpec],
    bulge_pairs: &[(usize, usize)],
    n_stem: usize,
    kl_target_nm: f64,
    formed_tol_nm: f64,
) -> (Vec<AngleRecord>, KlCoaxInfo) {
    let mut pm = std::collections::HashMap::new();
    for &(a, b) in pairs {
        pm.insert(a, b);
        pm.insert(b, a);
    }
    let mut aa = std::collections::BTreeMap::new();
    for &(i, j) in bulge_pairs {
        aa.insert(i, j);
        aa.insert(j, i);
    }

    // `n_stem` base pairs walking away from bulge nucleotide `c`, on c's OWN
    // strand. Python tries -1 then +1 and takes the first direction yielding at
    // least 3 paired steps.
    let stem_run = |c: usize| -> Option<Vec<(usize, usize)>> {
        for step in [-1i64, 1] {
            let mut r = Vec::new();
            for k in 1..=n_stem as i64 {
                let idx = c as i64 + step * k;
                if idx < 0 {
                    continue;
                }
                let idx = idx as usize;
                if let Some(&p) = pm.get(&idx) {
                    r.push((idx, p));
                }
            }
            if r.len() >= 3 {
                return Some(r);
            }
        }
        None
    };

    let mut recs = Vec::new();
    let mut built_formed = Vec::new();
    let mut built_all = Vec::new();
    for (ki, kl) in kissing_loops.iter().enumerate() {
        if kl.pairs.is_empty() {
            continue;
        }
        let kp = &kl.pairs;
        let gap = norm(sub(pos.row(kp[0].0), pos.row(kp[0].1)));
        let formed = (gap - kl_target_nm).abs() < formed_tol_nm;

        // Anchor on the closest individual nucleotide, which finds the bulge on
        // each hairpin whether or not the interface has formed.
        let mut ends: Vec<usize> = Vec::new();
        for nt in [kp[0].0, kp[0].1, kp[kp.len() - 1].0, kp[kp.len() - 1].1] {
            let mut best: Option<(f64, usize)> = None;
            for (&c, &partner) in &aa {
                let d = norm(sub(pos.row(c), pos.row(nt)))
                    .min(norm(sub(pos.row(partner), pos.row(nt))));
                if d < 1.2 && best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, c));
                }
            }
            if let Some((_, c)) = best {
                if !ends.contains(&c) {
                    ends.push(c);
                }
            }
        }
        ends.truncate(2);
        if ends.len() != 2 {
            continue;
        }
        let (Some(sa), Some(sb)) = (stem_run(ends[0]), stem_run(ends[1])) else {
            continue;
        };

        let far_a = flatten(&sa);
        let mid = flatten(kp);
        let far_b = flatten(&sb);
        let p_a = centroid_of(pos, &far_a);
        let p_j = centroid_of(pos, &mid);
        let p_b = centroid_of(pos, &far_b);
        let u = sub(p_a, p_j);
        let v = sub(p_b, p_j);
        let (nu, nv) = (norm(u), norm(v));
        if nu < 1e-9 || nv < 1e-9 {
            continue;
        }
        let ang = dot(scale(u, 1.0 / nu), scale(v, 1.0 / nv))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        built_all.push(ang);
        if formed {
            built_formed.push(ang);
        }
        recs.push(AngleRecord {
            far_a,
            mid,
            far_b,
            built_angle_deg: ang,
            bodies: None,
            kl: Some((ki, formed)),
        });
    }

    let rest_deg = median(&built_formed);
    let info = KlCoaxInfo {
        n_recs: recs.len(),
        n_formed: built_formed.len(),
        rest_deg,
        built: built_all,
    };
    (recs, info)
}

/// Median, matching `numpy.median`: the mean of the two central values on an even
/// count. `None` for an empty slice (numpy returns NaN with a warning; the caller
/// here must skip instead).
fn median(v: &[f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = s.len();
    Some(if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    })
}

/// [`CrossoverAngle`] configured as a KL coaxial-alignment restraint.
///
/// Python: `kl_coaxial_term`. Returns `(term, info)`; `term` is `None` when the
/// design has no formed loop to take the rest angle from — **skip rather than
/// guess**. `origami_plus2` is exactly that case among the six fixtures, and its
/// reference records no `kl_coax` slot at all.
///
/// Note the rest is passed as a *bend* of `180 - rest_deg`, which
/// [`CrossoverAngle::from_records`] converts back to an angle. That round trip is
/// Python's and is kept so the two agree bit-for-bit on the rest value.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn kl_coaxial_term(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KlSpec],
    bulge_pairs: &[(usize, usize)],
    k: f64,
    cap_kcal: f64,
    scale_factor: f64,
    n_stem: usize,
    kl_target_nm: f64,
) -> (Option<CrossoverAngle>, KlCoaxInfo) {
    let (recs, info) = kl_coaxial_records(
        pos,
        pairs,
        kissing_loops,
        bulge_pairs,
        n_stem,
        kl_target_nm,
        0.5,
    );
    let Some(rest) = info.rest_deg else {
        return (None, info);
    };
    if recs.is_empty() {
        return (None, info);
    }
    let n_nt = pos.len();
    let t = CrossoverAngle::from_records(
        recs,
        Vec::new(),
        180.0 - rest,
        None,
        k,
        cap_kcal,
        scale_factor,
        n_nt,
        "kl_coax",
    );
    (Some(t), info)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};
    use crate::solve::termcheck::central_difference_max_rel;

    /// Two side-by-side stacks joined at one end — the geometry of a real
    /// lattice crossover.
    ///
    /// Getting this right matters more than it looks. The obvious construction —
    /// two arms radiating from a shared point — builds a **coaxial** junction, not
    /// a crossover: its ends are ~0.1 nm apart, well inside
    /// `COAXIAL_END_SEP_NM`, so `find_junctions` classifies it `coaxial` and this
    /// term never sees it. A crossover is two stacks one helix diameter apart
    /// (~2.3 nm) whose *proximal* ends are sequence-adjacent while their distal
    /// ends run away in opposite directions. That is why the three-point angle
    /// `far_a - junction - far_b` sits near 180 deg when the lattice forces the two
    /// helices parallel: the two arms point apart.
    ///
    /// Stack A runs from `z = 0` down to `z = -L` at `x = 0`; stack B runs from
    /// `z = 0` up to `z = +L` at `x = sep`, tilted by `bend_deg` so the arms are
    /// `180 - bend_deg` apart. Indices interleave the two stacks' proximal ends so
    /// they are sequence-adjacent.
    pub(super) fn crossover_pair(
        n_bp: usize,
        bend_deg: f64,
        sep: f64,
    ) -> (Positions, Vec<Vec<(usize, usize)>>) {
        let rise = 0.281_f64;
        let th = bend_deg.to_radians();
        let mut rows: Vec<Vec3> = vec![[0.0; 3]; 4 * n_bp];
        let mut segs: Vec<Vec<(usize, usize)>> = Vec::new();
        // Arm directions: A straight down -z, B up +z rotated by `bend_deg` in x-z,
        // so the angle between (A - J) and (B - J) is 180 - bend_deg.
        let dirs = [[0.0, 0.0, -1.0], [th.sin(), 0.0, th.cos()]];
        let origins = [[0.0, 0.0, 0.0], [sep, 0.0, 0.0]];
        for arm in 0..2 {
            let (d, o) = (dirs[arm], origins[arm]);
            // Rung offset perpendicular to the arm and to x-z, so each pair has
            // width and `stack_axis` has a frame to work with.
            let perp = [0.0, 1.0, 0.0];
            let mut seg = Vec::with_capacity(n_bp);
            for k in 0..n_bp {
                // Interleave: proximal pairs of the two stacks get adjacent indices.
                let i = 2 * (arm + 2 * k);
                let t = rise * k as f64;
                rows[i] = [
                    o[0] + d[0] * t - 0.51 * perp[0],
                    o[1] + d[1] * t - 0.51 * perp[1],
                    o[2] + d[2] * t - 0.51 * perp[2],
                ];
                rows[i + 1] = [
                    o[0] + d[0] * t + 0.51 * perp[0],
                    o[1] + d[1] * t + 0.51 * perp[1],
                    o[2] + d[2] * t + 0.51 * perp[2],
                ];
                seg.push((i, i + 1));
            }
            segs.push(seg);
        }
        (Positions::from_rows(&rows), segs)
    }

    fn term_for(
        pos: &Positions,
        segs: &[Vec<(usize, usize)>],
        band: Option<(f64, f64)>,
    ) -> CrossoverAngle {
        let js = find_junctions(pos, segs, COAXIAL_K_THETA, None);
        CrossoverAngle::new(
            pos,
            segs,
            crate::units::NATURAL_CROSSOVER_ANGLE_DEG,
            band,
            CROSSOVER_K_BAND,
            CROSSOVER_CAP_KCAL,
            N_REF_BP,
            MIN_STACK_BP,
            &js,
            MAX_BUILT_BEND_DEG,
            1.0,
        )
    }

    #[test]
    fn the_rest_angle_is_the_supplement_of_the_rest_bend() {
        let (pos, segs) = crossover_pair(11, 0.0, 2.3);
        let t = term_for(&pos, &segs, None);
        // 24.1 deg of bend means a 155.9 deg three-point angle.
        assert!(
            (t.rest.to_degrees() - (180.0 - 24.1)).abs() < 1e-12,
            "rest {} deg",
            t.rest.to_degrees()
        );
    }

    /// The measured three-point angle of the fixture, degrees.
    ///
    /// NOT `180 - bend_deg`. The angle is between *centroid* arms: `far_a` is the
    /// mean of 6 distal base pairs and `mid` the mean of the 4 proximal ones from
    /// both stacks, so the arms start from a point offset toward stack B rather
    /// than from stack A's own axis. Measured on this fixture: `bend = 0` gives
    /// exactly 180.0, `24.1` gives 163.53, `100` gives 115.92. Tests read the angle
    /// from the record rather than assuming it.
    fn built_angle(t: &CrossoverAngle) -> f64 {
        assert_eq!(t.len(), 1, "fixture should yield exactly one record");
        t.recs[0].built_angle_deg
    }

    #[test]
    fn a_forced_parallel_crossover_is_strained_at_the_built_geometry() {
        // THE defining property (module docs): unlike every other adopted term,
        // this one is NOT zero at the input, because an origami holds its
        // crossovers near collinear while a free one prefers 24.1 deg of bend.
        let (pos, segs) = crossover_pair(11, 0.0, 2.3);
        let t = term_for(&pos, &segs, None);
        assert!(
            (built_angle(&t) - 180.0).abs() < 1e-9,
            "the fixture at bend=0 is exactly collinear, got {}",
            built_angle(&t)
        );
        let (e, g) = t.energy_gradient(&pos);
        assert!(
            e > 0.0,
            "a forced-parallel crossover must cost energy, got {e}"
        );
        assert!(
            g.iter().any(|&x| x.abs() > 1e-9),
            "and must exert a restoring force"
        );

        // And a crossover already AT its rest angle costs nothing. Rather than
        // hunting a fixture bend that lands on 155.9 deg, set the rest to the
        // fixture's own measured angle — same term, same code path.
        let at_rest = CrossoverAngle::from_records(
            t.recs.clone(),
            Vec::new(),
            180.0 - built_angle(&t),
            None,
            CROSSOVER_K_BAND,
            CROSSOVER_CAP_KCAL,
            1.0,
            pos.len(),
            "crossover",
        );
        let (e_rest, _) = at_rest.energy_gradient(&pos);
        // NOT zero, and the residual is a PARITY VALUE. The fixture is exactly
        // collinear, and the cosine is clamped to `1 - 1e-12` rather than 1 to keep
        // the `1/sin` gradient factor finite (see `accumulate`). So even at rest the
        // term reads an angle of `acos(-1 + 1e-12)` instead of pi, off by
        // -1.4141979196580223e-6 rad, and pays `0.5 k d^2` on it.
        //
        // Python's measured output here is 1.2349718267623545e-09, and this port
        // reproduces it BIT-FOR-BIT (hex 0x1.53776aa2a1b5dp-30). Two mechanisms
        // compose to make that the value, and asserting it pins both:
        //
        //   1. The CLAMP. `d = acos(-1 + 1e-12) - pi = -1.4141979196580223e-6`,
        //      not 0. A port that clamped at exactly 1.0 would give E = 0 here and
        //      NaN in the gradient.
        //   2. `1 - exp(-x)` CANCELLATION. `x = 0.5 k d^2 / cap = 5.228e-11`, so
        //      `exp(-x) = 0.999999999947...` and the subtraction keeps only ~6
        //      significant digits. The closed form `0.5 k d^2` gives
        //      1.2349726793084357e-9 — different in the 7th digit. Both codebases
        //      land on the same value because they do the same arithmetic in the
        //      same order, which is the point of asserting the term's output
        //      rather than a closed form.
        const PY_COLLINEAR_AT_REST: f64 = 1.234_971_826_762_354_5e-9;
        assert!(
            (e_rest - PY_COLLINEAR_AT_REST).abs() < 1e-25,
            "collinear-at-rest residual {e_rest:e} vs Python's {PY_COLLINEAR_AT_REST:e}"
        );
    }

    #[test]
    fn the_energy_saturates_at_the_cap_instead_of_growing_quadratically() {
        // A plain harmonic would invent unbounded strain; the exponential form
        // cannot exceed `cap`, and its gradient goes to zero as it saturates.
        let (pos, segs) = crossover_pair(11, 0.0, 2.3);
        let t = term_for(&pos, &segs, None);
        let (e, _) = t.energy_gradient(&pos);
        assert!(e < t.cap, "energy {e} must stay under the cap {}", t.cap);
        // The fixture is 24.1 deg from rest, which is most of the way to
        // saturation, so check the shape at both ends instead of just one point.
        let ang = built_angle(&t);
        for (delta_deg, tol) in [(0.5_f64, 0.02), (2.0, 0.05)] {
            let small = CrossoverAngle::from_records(
                t.recs.clone(),
                Vec::new(),
                180.0 - (ang - delta_deg),
                None,
                CROSSOVER_K_BAND,
                CROSSOVER_CAP_KCAL,
                1.0,
                pos.len(),
                "crossover",
            );
            let (e_small, _) = small.energy_gradient(&pos);
            let d = delta_deg.to_radians();
            let harmonic = 0.5 * CROSSOVER_K_BAND * d * d;
            assert!(
                (e_small - harmonic).abs() < tol * harmonic,
                "at {delta_deg} deg from rest: {e_small} should be harmonic {harmonic}"
            );
        }
        // Far from rest: saturated, so the energy approaches the cap and the force
        // dies away. That is the property that makes a far-outside crossover feel
        // almost nothing — the mechanism behind the band form's measured 41%.
        let far = CrossoverAngle::from_records(
            t.recs.clone(),
            Vec::new(),
            180.0 - 60.0, // rest at 60 deg, ~120 deg from the fixture
            None,
            CROSSOVER_K_BAND,
            CROSSOVER_CAP_KCAL,
            1.0,
            pos.len(),
            "crossover",
        );
        let (e_far, g_far) = far.energy_gradient(&pos);
        assert!(
            e_far > 0.999 * far.cap,
            "energy {e_far} should be saturated at the cap {}",
            far.cap
        );
        let ginf_far = g_far.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        let ginf_near = t
            .energy_gradient(&pos)
            .1
            .iter()
            .fold(0.0_f64, |m, &x| m.max(x.abs()));
        assert!(
            ginf_far < 0.01 * ginf_near,
            "a saturated crossover exerts almost no force: {ginf_far:e} vs {ginf_near:e}"
        );
    }

    #[test]
    fn the_band_is_free_inside_and_penalised_outside() {
        let band = Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG));
        // The band is on BEND (180 - angle). The fixture's bend is not the knob
        // `bend_deg` (see `built_angle`), so sweep the knob and classify by the
        // measured bend rather than by the input.
        let mut saw_inside = false;
        let mut saw_outside = false;
        for knob in [0.0_f64, 10.0, 20.0, 30.0, 40.0, 50.0] {
            let (pos, segs) = crossover_pair(11, knob, 2.3);
            let t = term_for(&pos, &segs, band);
            let bend = 180.0 - built_angle(&t);
            let (e, g) = t.energy_gradient(&pos);
            if bend >= NATURAL_BEND_LO_DEG && bend <= NATURAL_BEND_HI_DEG {
                saw_inside = true;
                // Inside: EXACTLY zero energy and EXACTLY zero gradient. The flat
                // bottom is what the measured 41%-vs-68% result is about.
                assert_eq!(e, 0.0, "bend {bend} is inside the band");
                assert!(g.iter().all(|&x| x == 0.0), "and exerts no force");
            } else {
                saw_outside = true;
                assert!(e > 0.0, "bend {bend} is outside the band, E = {e}");
                // The penalty is measured to the NEAREST EDGE, not to a single
                // rest angle.
                let edge = if bend < NATURAL_BEND_LO_DEG {
                    NATURAL_BEND_LO_DEG
                } else {
                    NATURAL_BEND_HI_DEG
                };
                let d = (bend - edge).to_radians();
                let harmonic = 0.5 * CROSSOVER_K_BAND * d * d;
                // Saturating, so at or below the harmonic and never above it.
                assert!(
                    e <= harmonic * 1.000_001,
                    "bend {bend}: {e} must not exceed the harmonic {harmonic}"
                );
            }
        }
        assert!(
            saw_inside && saw_outside,
            "the sweep must cover both regimes"
        );
    }

    #[test]
    fn arms_pointing_the_same_way_are_rejected_not_restrained() {
        // The documented invalid construction: when both centroid arms point the
        // same way the angle opens on the wrong side of the junction, giving built
        // bends beyond `MAX_BUILT_BEND_DEG` that are not crossovers bending at all.
        // Knob 140 gives a measured angle of 89.86 deg, i.e. 90 deg of bend.
        let (pos, segs) = crossover_pair(11, 140.0, 2.3);
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        let (accepted, rejected) =
            find_crossover_angles(&pos, &segs, N_REF_BP, MIN_STACK_BP, &js, MAX_BUILT_BEND_DEG);
        assert!(accepted.is_empty(), "a 90 deg bend must not be restrained");
        assert_eq!(rejected.len(), 1);
        assert!(
            rejected[0].reason.starts_with("arms not antiparallel"),
            "{}",
            rejected[0].reason
        );
        assert!(
            180.0 - rejected[0].built_angle_deg > MAX_BUILT_BEND_DEG,
            "bend {} should exceed {MAX_BUILT_BEND_DEG}",
            180.0 - rejected[0].built_angle_deg
        );
        // Just inside the threshold is still accepted: the cut is a real boundary,
        // not a blanket rejection of bent crossovers.
        let (pos_ok, segs_ok) = crossover_pair(11, 100.0, 2.3);
        let t_ok = term_for(&pos_ok, &segs_ok, None);
        assert_eq!(t_ok.len(), 1, "a 64 deg bend is generous but genuine");
        assert!(t_ok.rejected.is_empty());
    }

    #[test]
    fn a_stack_shorter_than_min_bp_yields_no_record() {
        // The junction still exists — it is the ANGLE that is unreliable below
        // 8 bp, so the triple is skipped without being recorded as rejected.
        let (pos, segs) = crossover_pair(7, 0.0, 2.3);
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        assert_eq!(js.len(), 1, "the junction is found");
        let t = term_for(&pos, &segs, None);
        assert_eq!(t.len(), 0, "no reliable direction from a 7-bp stack");
        assert!(t.rejected.is_empty(), "skipped, not rejected");
        assert_eq!(t.energy_gradient(&pos).0, 0.0);
    }

    #[test]
    fn the_gradient_matches_a_central_difference_in_both_forms() {
        // Single-angle form, and band form OUTSIDE the band (inside it the gradient
        // is identically zero and there is nothing to check).
        // OFF-COLLINEAR fixture, deliberately. At exactly collinear the angle is a
        // CUSP — `theta = acos(u.v)` has infinite slope there, so a central
        // difference straddles the vertex and reports ~1.0 relative error on a
        // correct gradient. Verified against Python on the identical configuration:
        // its `check_gradient` reports 0.6024 at collinear and 5.2e-4 just off it,
        // so this is a property of the term, not of the port. `bend_deg = 10`
        // (measured angle ~176 deg) is off the cusp while still in the
        // forced-parallel regime the term is about.
        for band in [None, Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG))] {
            let (pos, segs) = crossover_pair(11, 10.0, 2.3);
            let t = term_for(&pos, &segs, band);
            assert!(t.energy_gradient(&pos).0 > 0.0, "must be active to test");
            let touched: Vec<usize> = t
                .recs
                .iter()
                .flat_map(|r| {
                    r.far_a
                        .iter()
                        .chain(r.mid.iter())
                        .chain(r.far_b.iter())
                        .copied()
                })
                .collect();
            let worst =
                central_difference_max_rel(&pos, |p| t.energy_gradient(p), 1e-6, Some(&touched));
            assert!(worst < 1e-7, "band={band:?}: max relative error {worst:e}");
        }
    }

    #[test]
    fn the_cosine_clamp_keeps_the_gradient_finite_on_a_collinear_triple() {
        // At exactly collinear the 1/sin factor is singular. Python clamps the
        // cosine to 1 - 1e-12 rather than 1, which is what keeps this finite — and
        // the fixture at bend=0 is collinear to machine precision, so this is the
        // singular case rather than an approximation of it.
        let (pos, segs) = crossover_pair(11, 0.0, 2.3);
        let t = term_for(&pos, &segs, None);
        assert!((built_angle(&t) - 180.0).abs() < 1e-9);
        let (e, g) = t.energy_gradient(&pos);
        assert!(e.is_finite() && e > 0.0, "E = {e}");
        assert!(
            g.iter().all(|x| x.is_finite()),
            "a collinear triple must not produce a NaN gradient"
        );
    }

    #[test]
    fn the_kl_coaxial_rest_is_the_median_of_the_formed_loops_and_absent_without_one() {
        // A straight stem-KL-stem chain along +z: 6 bp of stem either side of a
        // 6-rung KL, with an A-A bulge pair at each stem/KL boundary.
        let rise = 0.281_f64;
        let mut rows: Vec<Vec3> = Vec::new();
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        let mut kl_pairs: Vec<(usize, usize)> = Vec::new();
        let mut bulges: Vec<(usize, usize)> = Vec::new();
        for k in 0..18 {
            let z = rise * k as f64;
            let a = rows.len();
            rows.push([-0.51, 0.0, z]);
            rows.push([0.51, 0.0, z]);
            match k {
                6 | 13 => bulges.push((a, a + 1)),
                7..=12 => {
                    kl_pairs.push((a, a + 1));
                    pairs.push((a, a + 1));
                }
                _ => pairs.push((a, a + 1)),
            }
        }
        let pos = Positions::from_rows(&rows);
        let kl = KlSpec {
            pairs: kl_pairs.clone(),
        };
        let (t, info) = kl_coaxial_term(
            &pos,
            &pairs,
            std::slice::from_ref(&kl),
            &bulges,
            KL_COAX_K,
            KL_COAX_CAP_KCAL,
            6.0,
            6,
            1.02, // KL_TARGET_NM; the fixture's rung gap is 1.02
        );
        assert_eq!(info.n_recs, 1, "{info:?}");
        assert_eq!(info.n_formed, 1, "the rung gap is at target, so formed");
        let t = t.expect("a formed loop supplies the rest angle");
        // The rest is the MEASURED median, not a nominal 180 — the round trip
        // through `180 - rest_deg` and back must be exact.
        assert!(
            (t.rest.to_degrees() - info.rest_deg.unwrap()).abs() < 1e-12,
            "rest {} vs measured {:?}",
            t.rest.to_degrees(),
            info.rest_deg
        );
        // So the term adds no meaningful energy on the design it was calibrated
        // from — only the cosine-clamp floor, since this fixture is a straight chain
        // and therefore exactly collinear. Same mechanism as
        // `a_forced_parallel_crossover_is_strained_at_the_built_geometry`; the value
        // differs because this instance carries `KL_COAX_K * 6.0` rather than
        // `CROSSOVER_K_BAND`. Bounded rather than pinned: the point here is that the
        // measured rest leaves the term at its floor, and that floor is ~1e-9 kT
        // against built energies of tens to thousands.
        let (e_cal, _) = t.energy_gradient(&pos);
        assert!(
            e_cal < 1e-8,
            "the calibrated design should sit at the clamp floor, got {e_cal:e}"
        );
        // No band on this instance: it is a single-angle restraint.
        assert!(t.band.is_none());
        assert_eq!(t.slot_name(), "kl_coax");

        // No formed loop: SKIP. Widen the rung gap past the 0.5 nm tolerance.
        let mut open = pos.clone();
        for &(_, b) in &kl_pairs {
            let r = open.row(b);
            open.set_row(b, [r[0] + 2.0, r[1], r[2]]);
        }
        let (t2, info2) = kl_coaxial_term(
            &open,
            &pairs,
            std::slice::from_ref(&kl),
            &bulges,
            KL_COAX_K,
            KL_COAX_CAP_KCAL,
            6.0,
            6,
            1.02,
        );
        assert!(info2.rest_deg.is_none(), "no formed loop to calibrate on");
        assert!(t2.is_none(), "the term must be SKIPPED, not guessed at 180");
    }

    #[test]
    fn median_matches_numpy_on_even_and_odd_counts() {
        assert_eq!(median(&[3.0, 1.0, 2.0]), Some(2.0));
        assert_eq!(median(&[4.0, 1.0, 3.0, 2.0]), Some(2.5));
        assert_eq!(median(&[]), None);
    }
}
