//! Saturating three-point angle restraint at every crossover, pulling each toward
//! the natural out-of-plane angle a free crossover prefers.
//!
//! The only adopted term nonzero at the built geometry: origami lattices force
//! crossovers parallel, so the folded state carries real strain by design.
//!
//! Instantiated twice, as the crossover term and the KL coaxial-alignment term.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeSet;

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{mean, scale};
use crate::solve::junction::{Junction, JunctionKind};

/// Base pairs at each end used to define a centroid.
///
/// 6 bp averages out the base-pair-midpoint spiral while leaving a usable lever arm.
pub const N_REF_BP: usize = 6;

/// Skip stacks shorter than this.
///
/// Below ~8 bp a centroid pair does not define a direction reliably.
pub const MIN_STACK_BP: usize = 8;

/// Maximum built bend, degrees, before a crossover triple is rejected as invalid.
///
/// Forced-parallel crossovers bend only a few degrees; genuine ones stay well under this.
pub const MAX_BUILT_BEND_DEG: f64 = 75.0;

/// Lower edge of the flat-bottom band, degrees of bend away from collinear.
///
/// Must not include PX/aptamer tiles - a different motif, non-parallel.
pub const NATURAL_BEND_LO_DEG: f64 = 8.2;

/// Upper edge of the flat-bottom band, degrees.
pub const NATURAL_BEND_HI_DEG: f64 = 33.6;

/// Stiffness outside the band, pN*nm/rad^2.
///
/// Geometric mean of two independent estimates; the equipartition one is an upper bound.
pub const CROSSOVER_K_BAND: f64 = 1235.0;
/// Stiffness of the KL coaxial-alignment restraint, pN*nm/rad^2.
///
/// Set at the continuous-duplex value: a formed KL plus its flanking stems is modeled as one helix.
pub const KL_COAX_K: f64 = 979.0;

/// Saturation cap for the KL coaxial term, kcal/mol.
///
/// Same reasoning as the crossover term: bounds invented strain no real stack could store.
pub const KL_COAX_CAP_KCAL: f64 = 3.4;

/// Default saturation cap for the crossover term, kcal/mol.
pub const CROSSOVER_CAP_KCAL: f64 = 3.4;

/// pN*nm per kcal/mol.
pub const PN_NM_PER_KCAL: f64 = 6.9477;

/// One three-point restraint: two distal centroid groups and the junction group.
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
/// Returns `(accepted, rejected)`; a large built bend means the arms point the
/// same way rather than the crossover itself bending, so it is rejected, not clamped.
#[must_use]
pub fn find_crossover_angles(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    n_ref: usize,
    min_bp: usize,
    junctions: &[Junction],
    max_built_bend_deg: f64,
) -> (Vec<AngleRecord>, Vec<RejectedRecord>) {
    let mids: Vec<Vec<Vec3>> =
        segments.iter().map(|s| crate::solve::junction::bp_midpoints(pos, s)).collect();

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
        let prox_a: &[(usize, usize)] = if a_head { &sa[..2] } else { &sa[sa.len() - 2..] };
        let prox_b: &[(usize, usize)] = if b_head { &sb[..2] } else { &sb[sb.len() - 2..] };
        let far_a: &[(usize, usize)] = if a_head { &sa[sa.len() - na..] } else { &sa[..na] };
        let far_b: &[(usize, usize)] = if b_head { &sb[sb.len() - nb..] } else { &sb[..nb] };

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
                // Python rounds half-to-even, Rust half-away-from-zero here; diagnostic field only.
                reason: format!("arms not antiparallel (bend {:.0} deg)", 180.0 - built_angle_deg),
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

/// Saturating three-point angle restraint; `rest` is the target angle in radians
/// (`pi - rest_bend`). Energy saturates smoothly at `cap`, so a fully
/// saturated crossover exerts almost no force.
#[derive(Debug, Clone, PartialEq)]
pub struct CrossoverAngle {
    /// The restrained triples.
    pub recs: Vec<AngleRecord>,
    /// Triples rejected at construction.
    pub rejected: Vec<RejectedRecord>,
    /// Rest angle, radians (`pi - rest_bend`).
    pub rest: f64,
    /// Flat-bottom band in **bend** radians, `(lo, hi)`, when active; zero
    /// energy and gradient inside it. Measured worse than the single-angle
    /// form empirically, but the adopted path runs with the band ON.
    pub band: Option<(f64, f64)>,
    /// Stiffness, pN*nm/rad^2, times the caller's scale.
    pub k: f64,
    /// Saturation cap in pN*nm, times the caller's scale; `None` is a pure quadratic
    /// outside the band, with restoring torque at every deviation.
    ///
    /// Per instance, which is how the two instances are kept apart: the KL coaxial term
    /// is constructed with its own [`KL_COAX_CAP_KCAL`] and never reads the crossover
    /// flag.
    pub cap: Option<f64>,
    /// Nucleotide count, for gradient sizing.
    pub n_nt: usize,
    /// The slot name — `"crossover"` or `"kl_coax"`.
    slot: &'static str,
}

impl CrossoverAngle {
    /// Build over junction-derived crossover triples.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn new(
        pos0: &Positions,
        segments: &[Vec<(usize, usize)>],
        rest_bend_deg: f64,
        band_deg: Option<(f64, f64)>,
        k_theta: f64,
        cap_kcal: Option<f64>,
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

    /// Build from pre-computed records, which is how `kl_coaxial_term` constructs
    /// the second instance.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn from_records(
        recs: Vec<AngleRecord>,
        rejected: Vec<RejectedRecord>,
        rest_bend_deg: f64,
        band_deg: Option<(f64, f64)>,
        k_theta: f64,
        cap_kcal: Option<f64>,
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
            cap: cap_kcal.map(|c| c * PN_NM_PER_KCAL * scale_factor),
            n_nt,
            slot,
        }
    }

    /// Number of restrained triples.
    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// The three centroids of each record.
    #[must_use]
    pub fn centroids(&self, pos: &Positions) -> Vec<(Vec3, Vec3, Vec3)> {
        self.recs
            .iter()
            .map(|r| {
                (centroid_of(pos, &r.far_a), centroid_of(pos, &r.mid), centroid_of(pos, &r.far_b))
            })
            .collect()
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// Distributes each centroid's force evenly over its nucleotides (the mean's derivative).
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() || self.k <= 0.0 || self.cap.is_some_and(|c| c <= 0.0) {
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
            // Clamped to +/-(1 - 1e-12), not +/-1, to avoid a NaN gradient at exact collinearity.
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
            // Uncapped is the pure quadratic the cap is an exponential softening of, so
            // the restoring torque grows with the deviation instead of vanishing.
            let de_dth = match self.cap {
                Some(cap) => {
                    let x = 0.5 * self.k * d * d / cap;
                    let ex = (-x).exp();
                    e += cap * (1.0 - ex);
                    self.k * d * ex // smooth, -> 0 when saturated
                }
                None => {
                    e += 0.5 * self.k * d * d;
                    self.k * d
                }
            };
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

    /// The slot name this instance reports through [`crate::solve::Term`].
    ///
    /// The two instances differ only in this label plus their records.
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
/// Rest angle is measured from formed loops (not assumed 180 deg); anchoring is per nucleotide, not per base-pair midpoint.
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

    // Walks `n_stem` bp away from bulge nucleotide `c` on its own strand, trying -1 then +1.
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
        let ang = dot(scale(u, 1.0 / nu), scale(v, 1.0 / nv)).clamp(-1.0, 1.0).acos().to_degrees();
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
    let info =
        KlCoaxInfo { n_recs: recs.len(), n_formed: built_formed.len(), rest_deg, built: built_all };
    (recs, info)
}

/// Median, matching `numpy.median` (mean of two central values on even count).
/// Returns `None` for an empty slice (numpy returns NaN with a warning).
fn median(v: &[f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = s.len();
    Some(if n % 2 == 1 { s[n / 2] } else { 0.5 * (s[n / 2 - 1] + s[n / 2]) })
}

/// [`CrossoverAngle`] configured as a KL coaxial-alignment restraint.
///
/// `term` is `None` when no formed loop exists; rest is passed as a bend (`180 - rest_deg`).
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn kl_coaxial_term(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KlSpec],
    bulge_pairs: &[(usize, usize)],
    k: f64,
    cap_kcal: Option<f64>,
    scale_factor: f64,
    n_stem: usize,
    kl_target_nm: f64,
) -> (Option<CrossoverAngle>, KlCoaxInfo) {
    let (recs, info) =
        kl_coaxial_records(pos, pairs, kissing_loops, bulge_pairs, n_stem, kl_target_nm, 0.5);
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
#[path = "../tests/solve_crossover.rs"]
mod tests;
