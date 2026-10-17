//! Saturating three-point angle restraint at every crossover, pulling each toward
//! the natural out-of-plane angle a free crossover prefers.
//!
//! The only adopted term nonzero at the built geometry (lattices force crossovers parallel).
//! Instantiated twice: the crossover term and the KL coaxial-alignment term.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeSet;

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{mean, scale};
use crate::solve::junction::{Junction, JunctionKind};

/// Base pairs at each end used to define a centroid (averages out the midpoint spiral).
pub const N_REF_BP: usize = 6;

/// Skip stacks shorter than this: below ~8 bp a centroid pair does not define a direction.
pub const MIN_STACK_BP: usize = 8;

/// Maximum built bend, degrees, before a crossover triple is rejected; forced-parallel
/// crossovers bend only a few degrees.
pub const MAX_BUILT_BEND_DEG: f64 = 75.0;

/// Lower edge of the flat-bottom band, degrees of bend away from collinear. Must not include
/// PX/aptamer tiles (a different, non-parallel motif).
pub const NATURAL_BEND_LO_DEG: f64 = 8.2;

/// Upper edge of the flat-bottom band, degrees.
pub const NATURAL_BEND_HI_DEG: f64 = 33.6;

/// Stiffness outside the band, pN*nm/rad^2: geometric mean of two independent estimates
/// (the equipartition one is an upper bound).
pub const CROSSOVER_K_BAND: f64 = 1235.0;
/// Stiffness of the KL coaxial-alignment restraint, pN*nm/rad^2, at the continuous-duplex
/// value: a formed KL plus its flanking stems is modeled as one helix.
pub const KL_COAX_K: f64 = 979.0;

/// Saturation cap for the KL coaxial term, kcal/mol (bounds strain no real stack could store).
pub const KL_COAX_CAP_KCAL: f64 = 3.4;

/// Default saturation cap for the crossover term, kcal/mol.
pub const CROSSOVER_CAP_KCAL: f64 = 3.4;

/// pN*nm per kcal/mol.
pub const PN_NM_PER_KCAL: f64 = 6.9477;

/// Arm length, nm, at and below which a record's angle is not determined: where either arm -
/// the step from the junction's centroid to a far centroid - vanishes, the angle takes every
/// value within a vanishing displacement, so the record is priced at its worst case
/// ([`CrossoverAngle::e_max`]). Twist's threshold ([`crate::solve::twist::TWIST_COND_LO_NM`]),
/// one length below which a vector gives no direction.
pub const XO_ARM_COND_LO_NM: f64 = crate::solve::twist::TWIST_COND_LO_NM;

/// Arm length, nm, at and above which both arms determine the angle fully
/// ([`crate::solve::twist::TWIST_COND_HI_NM`]).
pub const XO_ARM_COND_HI_NM: f64 = crate::solve::twist::TWIST_COND_HI_NM;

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
                // Rounds half away from zero; diagnostic field only.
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
/// saturated crossover exerts almost no force. A record whose arms do not determine its angle
/// fades, C1, toward its worst case: `E = W E(theta) + (1 - W) e_max`, `W` the product of
/// tapers on the two arms' lengths ([`XO_ARM_COND_LO_NM`], [`XO_ARM_COND_HI_NM`]) and `e_max`
/// the record's energy at its worst angle ([`Self::e_max`]), so a collapsed arm is a barrier,
/// never an escape.
#[derive(Debug, Clone, PartialEq)]
pub struct CrossoverAngle {
    /// The restrained triples.
    pub recs: Vec<AngleRecord>,
    /// Triples rejected at construction.
    pub rejected: Vec<RejectedRecord>,
    /// Rest angle, radians (`pi - rest_bend`).
    pub rest: f64,
    /// Flat-bottom band in **bend** radians, `(lo, hi)`, when active: zero energy and gradient
    /// inside it. The adopted path runs with the band ON.
    pub band: Option<(f64, f64)>,
    /// Stiffness, pN*nm/rad^2, times the caller's scale.
    pub k: f64,
    /// Saturation cap in pN*nm, times the caller's scale; `None` is a pure quadratic outside the
    /// band. Per instance: the KL coaxial term is built with its own [`KL_COAX_CAP_KCAL`] and
    /// never reads the crossover flag.
    pub cap: Option<f64>,
    /// Nucleotide count, for gradient sizing.
    pub n_nt: usize,
    /// Per-record stiffness factors (scaling `k` and `cap` together), empty for all 1: set
    /// by [`crate::model::clasp::weights`] on a clasp's stems.
    pub weights: Vec<f64>,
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
            weights: Vec::new(),
            slot,
        }
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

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

    /// The deviation from the rest, or from the band's nearer edge, at the angle `th`; `None`
    /// inside the band.
    fn deviation(&self, th: f64) -> Option<f64> {
        match self.band {
            None => Some(th - self.rest),
            Some((lo, hi)) => {
                let bend = std::f64::consts::PI - th; // 0 = collinear
                if lo <= bend && bend <= hi {
                    return None; // inside the observed band: free
                }
                Some(th - (std::f64::consts::PI - if bend < lo { lo } else { hi }))
            }
        }
    }

    /// A unit-weight record's energy at deviation `d` and its derivative in the angle.
    fn energy_at(&self, d: f64) -> (f64, f64) {
        // Uncapped is the pure quadratic the cap is an exponential softening of, so
        // the restoring torque grows with the deviation instead of vanishing.
        match self.cap {
            Some(cap) => {
                let x = 0.5 * self.k * d * d / cap;
                let ex = (-x).exp();
                (cap * (1.0 - ex), self.k * d * ex) // smooth, -> 0 when saturated
            }
            None => (0.5 * self.k * d * d, self.k * d),
        }
    }

    /// A unit-weight record's worst-case energy: its energy at the angle farthest from its rest
    /// or band (collinear or folded back, `theta` = pi or 0), the value a record whose arms do
    /// not determine its angle is priced at.
    #[must_use]
    pub fn e_max(&self) -> f64 {
        let d = match self.band {
            None => self.rest.max(std::f64::consts::PI - self.rest),
            Some((lo, hi)) => lo.max(std::f64::consts::PI - hi),
        };
        self.energy_at(d).0
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer; each centroid's force is spread
    /// evenly over its nucleotides.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() || self.k <= 0.0 || self.cap.is_some_and(|c| c <= 0.0) {
            return 0.0;
        }
        let e_max = self.e_max();
        let mut e = 0.0;
        for (ri, r) in self.recs.iter().enumerate() {
            let w = self.weights.get(ri).copied().unwrap_or(1.0);
            let p_a = centroid_of(pos, &r.far_a);
            let p_j = centroid_of(pos, &r.mid);
            let p_b = centroid_of(pos, &r.far_b);
            let u = sub(p_a, p_j);
            let v = sub(p_b, p_j);
            let (nu, nv) = (norm(u), norm(v));
            let (tu, dtu) = crate::solve::twist::cond_taper(nu);
            let (tv, dtv) = crate::solve::twist::cond_taper(nv);
            let wc = tu * tv;
            if wc == 0.0 {
                // An arm collapsed: the worst case, no force (both tapers flat there).
                e += w * e_max;
                continue;
            }
            let uh = scale(u, 1.0 / nu);
            let vh = scale(v, 1.0 / nv);
            // Clamped to +/-(1 - 1e-12), not +/-1, to avoid a NaN gradient at exact collinearity.
            let c = dot(uh, vh).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
            let th = c.acos();
            let dev = self.deviation(th);
            let (e_th, de_dth) = dev.map_or((0.0, 0.0), |d| self.energy_at(d));
            let (mut ga, mut gb) = ([0.0; 3], [0.0; 3]);
            if wc == 1.0 {
                if dev.is_none() {
                    continue;
                }
                e += w * e_th;
                let s = (1.0 - c * c).max(1e-12).sqrt();
                let dth_dc = -1.0 / s;
                // d(cos)/d(pA) and d(cos)/d(pB) for a unit-vector dot product.
                let dc_dpa = scale(sub(vh, scale(uh, c)), 1.0 / nu);
                let dc_dpb = scale(sub(uh, scale(vh, c)), 1.0 / nv);
                let f = w * de_dth * dth_dc;
                ga = scale(dc_dpa, f);
                gb = scale(dc_dpb, f);
            } else {
                // Faded: E = wc E(theta) + (1 - wc) e_max, each arm's taper on its length.
                e += w * (wc * e_th + (1.0 - wc) * e_max);
                if de_dth != 0.0 {
                    let s = (1.0 - c * c).max(1e-12).sqrt();
                    let f = -w * wc * de_dth / s;
                    ga = scale(sub(vh, scale(uh, c)), f / nu);
                    gb = scale(sub(uh, scale(vh, c)), f / nv);
                }
                let de_dw = w * (e_th - e_max);
                ga = crate::linalg::add(ga, scale(uh, de_dw * dtu * tv));
                gb = crate::linalg::add(gb, scale(vh, de_dw * tu * dtv));
            }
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
    #[must_use]
    pub fn slot_name(&self) -> &'static str {
        self.slot
    }
}

impl CrossoverAngle {
    /// Records at a conditioning barrier ([`crate::solve::barrier`]): an arm under
    /// [`XO_ARM_COND_HI_NM`].
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new(self.slot);
        for r in &self.recs {
            let p_j = centroid_of(pos, &r.mid);
            t.record(&[
                ("arm_nm", norm(sub(centroid_of(pos, &r.far_a), p_j)), XO_ARM_COND_HI_NM),
                ("arm_nm", norm(sub(centroid_of(pos, &r.far_b), p_j)), XO_ARM_COND_HI_NM),
            ]);
        }
        t.finish()
    }
}

impl crate::solve::Term for CrossoverAngle {
    fn name(&self) -> &'static str {
        self.slot
    }

    fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        CrossoverAngle::barrier(self, pos)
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
}

/// One kissing loop, as much of it as the coaxial term needs.
#[derive(Debug, Clone, PartialEq)]
pub struct KlSpec {
    /// The loop's base pairs, ordered rung 0..n-1 along the interface.
    pub pairs: Vec<(usize, usize)>,
}

/// What [`kl_coaxial_records`] found, for the diagnostic record and the skip decision.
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

/// Whether the KL coaxial term restrains the loop `key` of `n_bp` pairs: every loop the term
/// was fitted on (180KL, 120KL, bKL) except an alpha kissing loop
/// ([`crate::model::akl_motif::N_BP`] pairs; its arms kiss side by side on their host helices,
/// with no coaxial stack) and a join on the plain duplex register (`duplex`, an assembly's
/// [`crate::model::assembly::AssemblyPlan::unstacked_loops`]: a sticky end or an inverted cap,
/// whose stems continue as one duplex).
#[must_use]
pub fn kl_coax_restrains(n_bp: usize, key: &str, duplex: &[String]) -> bool {
    n_bp != crate::model::akl_motif::N_BP && !duplex.iter().any(|d| d == key)
}

/// Build `stemA | KL | stemB` triples, one per kissing loop. The rest angle is measured from
/// formed loops (not assumed 180 deg); anchoring is per nucleotide, not per midpoint. A stem is
/// walked along its own strand only: the walk stops at a strand end (`strands`).
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn kl_coaxial_records(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KlSpec],
    bulge_pairs: &[(usize, usize)],
    strands: &crate::model::Strands,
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
                // The next index past a strand end is another strand's nucleotide.
                if idx >= strands.n_nt() || !strands.same_strand(c, idx) {
                    break;
                }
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
        // each hairpin whether or not the interface has formed. Only a bulge of this
        // loop's own hairpins qualifies (within the half's length plus its two flanks
        // along the strand): in an assembly another hairpin's bulge can sit within
        // reach, and anchoring there restrains two stems that do not flank the loop.
        let window = kp.len() + 2;
        let mut ends: Vec<usize> = Vec::new();
        for nt in [kp[0].0, kp[0].1, kp[kp.len() - 1].0, kp[kp.len() - 1].1] {
            let mut best: Option<(f64, usize)> = None;
            for (&c, &partner) in &aa {
                if c.abs_diff(nt) > window && partner.abs_diff(nt) > window {
                    continue;
                }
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
        // A half whose flank pair the geometry does not show (a deposit's flanks are rarely
        // within the pair tolerance) is anchored where the secondary structure puts that
        // flank: the nucleotide just inside its hairpin's closing pair. That is the nucleotide
        // a flank pair anchors on when there is one, so designs whose flanks pair are unchanged.
        if ends.len() < 2 {
            let halves = [
                (kp[0].0.min(kp[kp.len() - 1].0), kp[0].0.max(kp[kp.len() - 1].0)),
                (kp[0].1.min(kp[kp.len() - 1].1), kp[0].1.max(kp[kp.len() - 1].1)),
            ];
            for (s0, e0) in halves {
                let covered = ends.iter().any(|&c| {
                    let near = |x: usize| x + window >= s0 && x <= e0 + window;
                    near(c) || aa.get(&c).is_some_and(|&q| near(q))
                });
                if covered || ends.len() >= 2 {
                    continue;
                }
                if let Some(c) = closing_flank(&pm, s0, e0) {
                    ends.push(c);
                }
            }
        }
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

/// The nucleotide just inside the closing pair of the hairpin holding loop half `s..=e`: the
/// 5' partner of the innermost stem pair enclosing the half, plus one. `None` when no pair
/// encloses the half or the half starts right at its closing pair.
fn closing_flank(
    pm: &std::collections::HashMap<usize, usize>,
    s: usize,
    e: usize,
) -> Option<usize> {
    let p = (0..s).rev().find(|i| pm.get(i).is_some_and(|&q| q > e))?;
    (p + 1 < s).then_some(p + 1)
}

/// Median (mean of the two central values on an even count); `None` for an empty slice.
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
    strands: &crate::model::Strands,
    k: f64,
    cap_kcal: Option<f64>,
    scale_factor: f64,
    n_stem: usize,
    kl_target_nm: f64,
) -> (Option<CrossoverAngle>, KlCoaxInfo) {
    let (recs, info) = kl_coaxial_records(
        pos,
        pairs,
        kissing_loops,
        bulge_pairs,
        strands,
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

/// Rest of the KL stem-axis angle, degrees: the angle between the two hairpin stems' helix
/// axes, each pointing away from the loop (180 = coaxial). Measured with [`stem_axis`] on 18
/// kissing loops on the heavy-atom center-of-mass footing: PDB 7PTQ (4 loops, mean 168.0),
/// 7PTS (4, 168.8), 7PTL (5, 164.4) and 7PTK (5, 164.2); pooled 166.1. The layout draws
/// every such loop straight (180.0).
pub const KL_COAX_AXIS_REST_DEG: f64 = 166.1;

/// A stem's helix axis from its base pairs, innermost (next to the loop) first.
///
/// Consecutive rung differences `d_k = r_{k+1} - r_k` are perpendicular to the axis of an
/// ideal helix whatever the base-pair inclination, so `S = sum_k d_k x d_{k+1}` lies along
/// it. Returns `S`, unnormalised; `None` below three pairs.
#[must_use]
pub fn stem_axis(pos: &Positions, stem: &[(usize, usize)]) -> Option<Vec3> {
    if stem.len() < 3 {
        return None;
    }
    let r: Vec<Vec3> = stem.iter().map(|&(i, j)| sub(pos.row(j), pos.row(i))).collect();
    let d: Vec<Vec3> = r.windows(2).map(|w| sub(w[1], w[0])).collect();
    let mut s = [0.0; 3];
    for w in d.windows(2) {
        s = crate::linalg::add(s, crate::linalg::cross(w[0], w[1]));
    }
    Some(s)
}

/// A hairpin stem's stacked pairs, walked outward from `inner` (the pair closing the loop,
/// `i < j`): each next pair is `(i - 1, j + 1)` paired to each other. Stops at the first
/// break - a bulge, a crossover, a junction or the stem's end - or at `max_pairs`.
#[must_use]
pub fn stacked_stem(
    pm: &std::collections::HashMap<usize, usize>,
    inner: (usize, usize),
    max_pairs: usize,
) -> Vec<(usize, usize)> {
    let mut out = vec![inner];
    let (mut i, mut j) = inner;
    while out.len() < max_pairs && i > 0 {
        if pm.get(&(i - 1)) != Some(&(j + 1)) {
            break;
        }
        i -= 1;
        j += 1;
        out.push((i, j));
    }
    out
}

/// One kissing loop's two hairpin stems, as [`KlAxisTerm`] restrains them.
#[derive(Debug, Clone, PartialEq)]
pub struct KlAxisRecord {
    /// Stem A's base pairs, innermost first.
    pub a: Vec<(usize, usize)>,
    /// Stem B's base pairs, innermost first.
    pub b: Vec<(usize, usize)>,
    /// Sign that turns stem A's [`stem_axis`] to point away from the loop, read from the stem
    /// alone at build (its innermost pair toward its outermost).
    pub sign_a: f64,
    /// The same for stem B.
    pub sign_b: f64,
}

/// KL coaxial restraint on the stem AXES, held at [`KL_COAX_AXIS_REST_DEG`]. Replaces the
/// centroid angle of [`kl_coaxial_term`], which reads a sideways offset of the loop duplex as
/// a bend (a layout-straight loop reads 151.3 there).
#[derive(Debug, Clone)]
pub struct KlAxisTerm {
    /// One record per loop.
    pub recs: Vec<KlAxisRecord>,
    /// Rest angle, rad.
    pub rest: f64,
    /// Stiffness, pN*nm/rad^2.
    pub k: f64,
    /// Saturation cap, pN*nm; `None` is the pure quadratic.
    pub cap: Option<f64>,
    /// Loops left unrestrained because a stem has fewer than three stacked pairs.
    pub n_short: usize,
}

impl KlAxisTerm {
    /// A record's worst-case energy: at the angle farthest from the rest, collinear or folded
    /// back. A record whose stem axes are not determined is priced here.
    #[must_use]
    pub fn e_max(&self) -> f64 {
        let d = self.rest.max(std::f64::consts::PI - self.rest);
        match self.cap {
            Some(cap) => cap * (1.0 - (-0.5 * self.k * d * d / cap).exp()),
            None => 0.5 * self.k * d * d,
        }
    }

    /// Build from the centroid records' stems: each stem is its STACKED pairs outward from the
    /// loop, at most `n_stem` ([`stacked_stem`]); `pos` fixes each axis's orientation once,
    /// from the stem itself: the axis is turned to point from the stem's innermost pair toward
    /// its outermost. The loop's own position is not read, so a loop whose hairpins are apart
    /// at build (an assembly's joining loop, still to travel) is oriented as a formed one. A
    /// loop with a stem under three stacked pairs is skipped and counted in `n_short`.
    #[must_use]
    pub fn from_records(
        pos: &Positions,
        pairs: &[(usize, usize)],
        recs: &[AngleRecord],
        n_stem: usize,
        k_theta: f64,
        cap_kcal: Option<f64>,
        scale_factor: f64,
    ) -> Self {
        let pm: std::collections::HashMap<usize, usize> =
            pairs.iter().flat_map(|&(a, b)| [(a, b), (b, a)]).collect();
        let stem = |far: &[usize]| -> Vec<(usize, usize)> {
            far.iter()
                .filter_map(|&i| pm.get(&i).and_then(|&j| (i < j).then_some((i, j))))
                .min_by_key(|&(i, j)| (j - i, i))
                .map(|inner| stacked_stem(&pm, inner, n_stem))
                .unwrap_or_default()
        };
        let mut out = Vec::new();
        let mut n_short = 0;
        for r in recs {
            let (a, b) = (stem(&r.far_a), stem(&r.far_b));
            if a.len() < 3 || b.len() < 3 {
                n_short += 1;
                continue;
            }
            let orient = |st: &[(usize, usize)]| -> Option<f64> {
                let s = stem_axis(pos, st)?;
                if norm(s) < 1e-9 {
                    return None;
                }
                let mid = |&(i, j): &(usize, usize)| {
                    scale(crate::linalg::add(pos.row(i), pos.row(j)), 0.5)
                };
                let out = sub(mid(st.last()?), mid(st.first()?));
                Some(if dot(s, out) >= 0.0 { 1.0 } else { -1.0 })
            };
            if let (Some(sa), Some(sb)) = (orient(&a), orient(&b)) {
                out.push(KlAxisRecord { a, b, sign_a: sa, sign_b: sb });
            }
        }
        Self {
            recs: out,
            n_short,
            rest: KL_COAX_AXIS_REST_DEG.to_radians(),
            k: k_theta * scale_factor,
            cap: cap_kcal.map(|c| c * PN_NM_PER_KCAL * scale_factor),
        }
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// The stem-axis angle of every record at `pos`, degrees.
    #[must_use]
    pub fn angles_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .filter_map(|r| {
                let u = scale(stem_axis(pos, &r.a)?, r.sign_a);
                let v = scale(stem_axis(pos, &r.b)?, r.sign_b);
                let c = (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0);
                Some(c.acos().to_degrees())
            })
            .collect()
    }

    /// Add `dE/dS` for one stem's axis sum back onto its sites.
    fn scatter(pos: &Positions, stem: &[(usize, usize)], g_s: Vec3, g: &mut [f64]) {
        let r: Vec<Vec3> = stem.iter().map(|&(i, j)| sub(pos.row(j), pos.row(i))).collect();
        let d: Vec<Vec3> = r.windows(2).map(|w| sub(w[1], w[0])).collect();
        let mut gd = vec![[0.0; 3]; d.len()];
        // g.(a x b) = a.(b x g) = b.(g x a)
        for k in 0..d.len().saturating_sub(1) {
            gd[k] = crate::linalg::add(gd[k], crate::linalg::cross(d[k + 1], g_s));
            gd[k + 1] = crate::linalg::add(gd[k + 1], crate::linalg::cross(g_s, d[k]));
        }
        let mut gr = vec![[0.0; 3]; r.len()];
        for (k, v) in gd.iter().enumerate() {
            gr[k + 1] = crate::linalg::add(gr[k + 1], *v);
            gr[k] = sub(gr[k], *v);
        }
        for (&(i, j), v) in stem.iter().zip(&gr) {
            for a in 0..3 {
                g[3 * j + a] += v[a];
                g[3 * i + a] -= v[a];
            }
        }
    }
}

impl KlAxisTerm {
    /// Records at a conditioning barrier ([`crate::solve::barrier`]): a stem axis whose mean
    /// cross product is under [`crate::solve::curvature::AXIS_COND_HI`] A-form units.
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new("kl_coax");
        let hi = crate::solve::curvature::AXIS_COND_HI;
        let cond = |s: &[(usize, usize)]| {
            stem_axis(pos, s).map(|a| {
                norm(a) / ((s.len() - 2) as f64 * crate::solve::curvature::AXIS_CROSS_AFORM_NM2)
            })
        };
        for r in &self.recs {
            let (Some(a), Some(b)) = (cond(&r.a), cond(&r.b)) else { continue };
            t.record(&[("stem_axis_aform", a, hi), ("stem_axis_aform", b, hi)]);
        }
        t.finish()
    }
}

impl crate::solve::Term for KlAxisTerm {
    fn name(&self) -> &'static str {
        "kl_coax"
    }

    fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        KlAxisTerm::barrier(self, pos)
    }

    fn energy_gradient(&mut self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() || self.k <= 0.0 || self.cap.is_some_and(|c| c <= 0.0) {
            return 0.0;
        }
        let e_max = self.e_max();
        let mut e = 0.0;
        for r in &self.recs {
            let (Some(sa), Some(sb)) = (stem_axis(pos, &r.a), stem_axis(pos, &r.b)) else {
                continue;
            };
            let (na, nb) = (norm(sa), norm(sb));
            // Each stem axis is a sum of cross products of rung differences, conditioned on its
            // mean cross product in A-form units as the curvature windows are: where they
            // cancel or vanish the axis is not determined, and the record fades toward its
            // worst case.
            let unit_a = (r.a.len() - 2) as f64 * crate::solve::curvature::AXIS_CROSS_AFORM_NM2;
            let unit_b = (r.b.len() - 2) as f64 * crate::solve::curvature::AXIS_CROSS_AFORM_NM2;
            let (ta, dta) = crate::solve::curvature::cond_taper(na / unit_a);
            let (tb, dtb) = crate::solve::curvature::cond_taper(nb / unit_b);
            let wc = ta * tb;
            if wc == 0.0 || na < 1e-12 || nb < 1e-12 {
                e += e_max;
                continue;
            }
            let u = scale(sa, r.sign_a / na);
            let v = scale(sb, r.sign_b / nb);
            let c = dot(u, v).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
            let d = c.acos() - self.rest;
            let (e_th, de_dth) = match self.cap {
                Some(cap) => {
                    let ex = (-0.5 * self.k * d * d / cap).exp();
                    (cap * (1.0 - ex), self.k * d * ex)
                }
                None => (0.5 * self.k * d * d, self.k * d),
            };
            let f = de_dth * (-1.0 / (1.0 - c * c).max(1e-12).sqrt());
            // c = u.v with u = sign_a * S_a/|S_a|: dc/dS_a = sign_a (v - c u) / |S_a|
            let (g_sa, g_sb) = if wc == 1.0 {
                e += e_th;
                (
                    scale(sub(v, scale(u, c)), f * r.sign_a / na),
                    scale(sub(u, scale(v, c)), f * r.sign_b / nb),
                )
            } else {
                e += wc * e_th + (1.0 - wc) * e_max;
                let de_dw = e_th - e_max;
                // d|S| / dS = S / |S|.
                (
                    crate::linalg::add(
                        scale(sub(v, scale(u, c)), wc * f * r.sign_a / na),
                        scale(sa, de_dw * dta * tb / (unit_a * na)),
                    ),
                    crate::linalg::add(
                        scale(sub(u, scale(v, c)), wc * f * r.sign_b / nb),
                        scale(sb, de_dw * ta * dtb / (unit_b * nb)),
                    ),
                )
            };
            Self::scatter(pos, &r.a, g_sa, g);
            Self::scatter(pos, &r.b, g_sb, g);
        }
        e
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_crossover.rs"]
mod tests;
