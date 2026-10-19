//! Builds kissing-loop templates (16 distance constraints) from a formed KL and applies
//! them to other KLs, plus twist diagnostics and stem/fixture cage builders.
//!
//! KL connectivity must be read from the `Pseudoknots info:` block, never from geometry.
//!
//! Template source must not be an open KL - its register is undefined.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::error::{Error, Result};
use crate::geom::{sub, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::build::{Strand, TemplateEntry};
use crate::solve::elastic::{ElasticModel, MaxDev};
use crate::units::{KL_TARGET_NM, K_KL_PHYSICAL};

/// Cumulative twist profile of a correctly formed 6-bp KL, degrees, by [`kl_geometry`]'s
/// unsigned angle to rung 1 (saturates at 180 deg).
pub const KL_REFERENCE_TWIST_DEG: [f64; 6] = [0.0, 31.5, 62.8, 93.5, 122.5, 145.0];

/// Phase gate tolerance, nm: rungs must be within it before the phase-locking diagonals engage.
pub const PHASE_LOCK_TOL_NM: f64 = 0.15;

/// Rung-distance spread above which a loop is HINGED; gates on hinge, not openness, since
/// diagonals on a hinged loop prevent closure.
pub const HINGE_SPREAD_NM: f64 = 0.70;

/// Unused by this model; distinct from the solver (1.636 nm) and exporter (1.500 nm)
/// thresholds, and must stay separate.
pub const KL_FORMED_MAX_NM: f64 = 1.15;

/// Stiffness of KL-to-stem interface braces, pN/nm, at A-form helix rigidity (below `K_STACK`).
pub const KL_STEM_K: f64 = 5.0e4;

/// Stem base pairs braced back from the interface: two fix the orientation, one lets the KL pivot.
pub const KL_STEM_DEPTH: usize = 2;

/// Brace length above which `long_scale` applies, nm.
pub const LONG_BRACE_NM: f64 = 1.5;

/// Energy an open-loop brace may store in the as-built geometry, pN·nm (1 kT = 4.28); a few
/// kT means the brace altered the input structure.
pub const OPEN_BRACE_E_CAP: f64 = 12.0;

/// Deviation from `KL_TARGET_NM` above which brace rests stop trusting a loop's own geometry;
/// equal to [`PHASE_LOCK_TOL_NM`], as a wider bar would weld the interface open.
pub const SELF_REST_TOL_NM: f64 = PHASE_LOCK_TOL_NM;

/// Separation at which two unpaired nucleotides facing each other across a
/// helix are treated as a non-canonical pair, nm.
pub const NONCANONICAL_PAIR_TOL_NM: f64 = 0.12;

/// Stiffness for the intra-half braces of [`add_kl_half_rigid`], pN/nm; numerically equal
/// to [`KL_STEM_K`], so select on the edge block, never on `k` alone.
pub const KL_HALF_K: f64 = 5.0e4;

/// Accepted KL half lengths, nt: the loop's six plus its A:A-paired flank nucleotides. 9 nt
/// for a hairpin half (two flanks 5', one 3') and 6 nt for a bKL's bulge half, which has no
/// flank member. An alpha kissing loop's halves are braced as whole units instead
/// ([`akl_units`]).
pub const HALF_NT_ACCEPTED: [usize; 2] = [6, 9];

/// The halves of every alpha kissing loop (a loop of [`crate::model::akl_motif::N_BP`] pairs)
/// as rigid units, sorted: each half's four pairing positions sit inside a nine-nucleotide
/// bulge of one duplex, one nucleotide 5' of them and four 3', and the unit is that bulge
/// with its two closing pairs, thirteen nucleotides, the exporter's template span. Held as
/// one body it keeps the arm's shape and its pose on its own helix, with no weld to the
/// stacks beyond. Read on topology alone, the loop's own pairs not counted as pairing: the
/// unpaired run around a half must be exactly that bulge, closed on both sides by pairs to
/// adjacent partners. A half of any other shape gives no unit. Open or closed, a loop's
/// halves are listed: its role decides its pairs, not its shape.
#[must_use]
pub fn akl_units(
    n: usize,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Vec<Vec<usize>> {
    akl_arm_units(n, pairs, kissing_loops, &[])
}

/// [`akl_units`], and after them the arm of every half-declared site in `sites` (its
/// four-nucleotide core, inclusive) that has the same bulge shape: a connector declared on one
/// side only (a self-complementary aKL core) is braced as the halves of a declared loop are,
/// joined or not. An arm a loop already lists (a site joined through that loop) is listed once.
#[must_use]
pub fn akl_arm_units(
    n: usize,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    sites: &[(usize, usize)],
) -> Vec<Vec<usize>> {
    let akl: Vec<&KissingLoop> =
        kissing_loops.iter().filter(|k| k.pairs.len() == crate::model::akl_motif::N_BP).collect();
    if akl.is_empty() && sites.is_empty() {
        return Vec::new();
    }
    let norm = |a: usize, b: usize| (a.min(b), a.max(b));
    let own: HashSet<(usize, usize)> =
        akl.iter().flat_map(|k| k.pairs.iter().map(|&(a, b)| norm(a, b))).collect();
    let mut partner = vec![usize::MAX; n];
    for &(a, b) in pairs {
        if a < n && b < n && !own.contains(&norm(a, b)) {
            partner[a] = b;
            partner[b] = a;
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for k in akl {
        for core in [k.fwd_range, k.rev_range] {
            out.extend(akl_arm_at(core, &partner));
        }
    }
    for &core in sites {
        if let Some(unit) = akl_arm_at(core, &partner) {
            if !out.contains(&unit) {
                out.push(unit);
            }
        }
    }
    out
}

/// The thirteen-nucleotide arm around one four-nucleotide core, sorted, or `None` when the
/// unpaired run about it is not the aKL bulge (one nucleotide 5', four 3', closed on both sides
/// by pairs to adjacent partners). `partner` is `usize::MAX` where unpaired.
fn akl_arm_at((c0, c1): (usize, usize), partner: &[usize]) -> Option<Vec<usize>> {
    let n = partner.len();
    let paired = |i: usize| partner[i] != usize::MAX;
    if c1 >= n || c1 < c0 || c1 - c0 + 1 != crate::model::akl_motif::N_BP {
        return None;
    }
    if (c0..=c1).any(paired) {
        return None;
    }
    let (mut lo, mut hi) = (c0, c1);
    while lo > 0 && !paired(lo - 1) {
        lo -= 1;
    }
    while hi + 1 < n && !paired(hi + 1) {
        hi += 1;
    }
    if lo + 1 != c0 || hi != c1 + 4 || lo == 0 || hi + 1 >= n {
        return None;
    }
    let (p5, p3) = (partner[lo - 1], partner[hi + 1]);
    if p5.abs_diff(p3) != 1 {
        return None;
    }
    let mut unit: Vec<usize> = (lo - 1..=hi + 1).chain([p5, p3]).collect();
    unit.sort_unstable();
    Some(unit)
}

/// The cores of the half-declared sites [`akl_arm_units`] reads, on every copy: each site whose
/// declared range is exactly four nucleotides, shifted by `k * copy_nt` for copy `k` of
/// `copies`. A half-declared site is read from the tile's own declaration, so an assembly lists
/// it once per copy; the shape test, not this list, decides which arms are braced.
#[must_use]
pub fn akl_site_cores(
    unpaired: &[crate::io::pyfurnace_pk::UnpairedKl],
    copies: usize,
    copy_nt: usize,
) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for k in 0..copies.max(1) {
        for u in unpaired {
            let Some((a, b)) = u.range else { continue };
            if b < a || b - a + 1 != crate::model::akl_motif::N_BP {
                continue;
            }
            out.push((a + k * copy_nt, b + k * copy_nt));
        }
    }
    out
}

/// Terminal stem base pairs a KL unit is welded to: two is the minimum fixing all six DOF.
pub const KL_FIXTURE_TERMINAL_BP: usize = 2;

/// Stiffness of the fixture welds, pN/nm, deliberately off-round to stay outside the 2% match
/// window of `K_STACK`/`K_DIAGONAL_BEND`.
pub const KL_FIXTURE_K: f64 = 4.8e4;

/// Bulge backbone rest length, short step, nm.
pub const BULGE_REST_SHORT_NM: f64 = 0.700;
/// Bulge backbone rest length, long step, nm.
pub const BULGE_REST_LONG_NM: f64 = 0.830;
/// Only steps longer than this are corrected, nm: between the 0.557 nm stacked step and the
/// 0.861 nm bulge step, so correct bulges are untouched.
pub const BULGE_REST_MIN_NM: f64 = 0.60;

/// KL library rung separation from the 3HT control, nm.
pub const KL_CONTROL_RUNG_NM: f64 = 1.02216;
/// KL library axial rise from the 3HT control, nm.
pub const KL_CONTROL_RISE_NM: f64 = 0.27999;
/// KL library offset from the stem axis, nm.
pub const KL_CONTROL_OFFSET_NM: f64 = 0.58235;

/// Deposited KL rung distance, nm.
pub const KL_DEPOSITED_RUNG_NM: f64 = 1.058;
/// Deposited KL diagonal A, nm.
pub const KL_DEPOSITED_DIAG_A_NM: f64 = 1.369;
/// Deposited KL diagonal B, nm.
pub const KL_DEPOSITED_DIAG_B_NM: f64 = 0.790;

/// Rung separation of the baked 3HT motif, nm, the built-in default template: a rest length,
/// not [`crate::units::KL_TARGET_NM`] (the formed-test target).
pub const KL_3HT_RUNG_NM: f64 = 1.022_160_000_000_002;
/// Diagonal A (`(i,k)-(j,k+1)`) of the baked 3HT motif, nm: the longer family; the A/B
/// asymmetry is the handedness.
pub const KL_3HT_DIAG_A_NM: f64 = 1.267_819_763_859_528_5;
/// Diagonal B (`(i,k+1)-(j,k)`) of the baked 3HT motif, nm: the shorter family.
pub const KL_3HT_DIAG_B_NM: f64 = 0.832_646_181_981_227_2;

/// Intra-half separations along one loop half, nm, from `d = 1`; order fixes append order in
/// [`kl_template_intra`], negative means compression.
pub const KL_DEPOSITED_INTRA_NM: [(usize, f64); 5] =
    [(1, 0.5511), (2, 1.0628), (3, 1.5078), (4, 1.8629), (5, 2.1019)];

/// Twist per step in the deposits, degrees.
pub const KL_TWIST_PER_STEP_DEPOSITED_DEG: f64 = 29.0;
/// Twist per step in the coarse model, degrees; its gap against
/// [`KL_TWIST_PER_STEP_DEPOSITED_DEG`] caps the coarse template's twist.
pub const KL_TWIST_PER_STEP_MODEL_DEG: f64 = 22.5;

/// Uses the live constant `units::K_KL_PHYSICAL` (3.0e4 pN/nm), not
/// `units::K_KL_ENERGY_DERIVED` (30 pN/nm).
#[must_use]
pub fn stiffness_note() -> &'static str {
    "A kissing loop is a handful of hydrogen bonds. Setting its spring constant \
     to the base-pair value (3e4 pN/nm, more than ten times the backbone's \
     2.6e3) makes it pull with force ~ k * gap; at a 2.5 nm gap that is ~74000 \
     pN, stiffer than a covalent bond. Nothing in the network resists it, so \
     instead of the arms bending, the nearest short stem telescopes: measured \
     rise went from 0.281 to 0.368 nm/bp (+31%) on the two 7-bp stems flanking \
     the KL. Deriving k from the annotated free energy (-8.5 kcal/mol over a \
     ~0.3 nm bond range) gives ~1300 pN/nm, which is an upper bound. A sweep \
     over 300 / 100 / 30 / 10 pN/nm closed the KL to 10.22 A at every value, \
     but only 30 and below left the flanking stems at their A-form rise. \
     Hence 30."
}

/// Lift the full intra-KL geometry from a design where the KL is formed.
///
/// Returns 16 entries in fixed order (float summation isn't associative); `kl_ref` must
/// come from [`KissingLoop::pairs`], never a distance search, and must not be an open KL.
#[must_use]
pub fn kl_template(pos_ref: &Positions, kl_ref: &[(usize, usize)]) -> Vec<TemplateEntry> {
    let n = kl_ref.len();
    let mut t = Vec::with_capacity(if n == 0 { 0 } else { n + 2 * (n - 1) });
    for k in 0..n {
        t.push(TemplateEntry::new(
            (Strand::I, k),
            (Strand::J, k),
            pos_ref.dist(kl_ref[k].0, kl_ref[k].1),
        ));
    }
    for k in 0..n.saturating_sub(1) {
        // diagonal family A: (i,k) -> (j,k+1)
        t.push(TemplateEntry::new(
            (Strand::I, k),
            (Strand::J, k + 1),
            pos_ref.dist(kl_ref[k].0, kl_ref[k + 1].1),
        ));
        // diagonal family B: (i,k+1) -> (j,k). DIFFERENT length from A — that
        // asymmetry is the handedness.
        t.push(TemplateEntry::new(
            (Strand::I, k + 1),
            (Strand::J, k),
            pos_ref.dist(kl_ref[k + 1].0, kl_ref[k].1),
        ));
    }
    t
}

/// A template from deposited-structure geometry rather than a coarse lift, shaped like
/// [`kl_template`] so [`apply_template`] maps it unchanged.
#[must_use]
pub fn kl_template_deposited(n_bp: usize) -> Vec<TemplateEntry> {
    let mut t = Vec::new();
    for k in 0..n_bp {
        t.push(TemplateEntry::new((Strand::I, k), (Strand::J, k), KL_DEPOSITED_RUNG_NM));
    }
    for k in 0..n_bp.saturating_sub(1) {
        t.push(TemplateEntry::new((Strand::I, k), (Strand::J, k + 1), KL_DEPOSITED_DIAG_A_NM));
        t.push(TemplateEntry::new((Strand::I, k + 1), (Strand::J, k), KL_DEPOSITED_DIAG_B_NM));
    }
    t
}

/// The baked 3HT motif as a template: the built-in default, needing no design. Not
/// bit-identical to [`kl_template`].
#[must_use]
pub fn kl_template_3ht(n_bp: usize) -> Vec<TemplateEntry> {
    let mut t = Vec::with_capacity(if n_bp == 0 { 0 } else { n_bp + 2 * (n_bp - 1) });
    for k in 0..n_bp {
        t.push(TemplateEntry::new((Strand::I, k), (Strand::J, k), KL_3HT_RUNG_NM));
    }
    for k in 0..n_bp.saturating_sub(1) {
        t.push(TemplateEntry::new((Strand::I, k), (Strand::J, k + 1), KL_3HT_DIAG_A_NM));
        t.push(TemplateEntry::new((Strand::I, k + 1), (Strand::J, k), KL_3HT_DIAG_B_NM));
    }
    t
}

/// A template with intra-half entries added, pinning each half's own length.
///
/// `base` is the cross-half template to append to (`None` uses [`kl_template_deposited`]);
/// entries append in `(tag, d, offset)` order since float summation isn't associative.
#[must_use]
pub fn kl_template_intra(n_bp: usize, base: Option<&[TemplateEntry]>) -> Vec<TemplateEntry> {
    let mut t: Vec<TemplateEntry> = match base {
        Some(b) => b.to_vec(),
        None => kl_template_deposited(n_bp),
    };
    for tag in [Strand::I, Strand::J] {
        // `KL_DEPOSITED_INTRA_NM` is already in ascending `d` order.
        for &(d, rest) in &KL_DEPOSITED_INTRA_NM {
            for k in 0..n_bp.saturating_sub(d) {
                t.push(TemplateEntry::new((tag, k), (tag, k + d), rest));
            }
        }
    }
    t
}

/// The first `n_bp` base pairs of a template, as a template.
/// # Errors
/// [`Error::Inconsistent`] when no constraint survives.
pub fn truncate_template(template: &[TemplateEntry], n_bp: usize) -> Result<Vec<TemplateEntry>> {
    let out: Vec<TemplateEntry> =
        template.iter().copied().filter(|t| t.a.1.max(t.b.1) < n_bp).collect();
    if out.is_empty() {
        return Err(Error::Inconsistent(format!(
            "no template constraints survive truncation to {n_bp} bp"
        )));
    }
    Ok(out)
}

/// Separate a template into `(rungs, diagonals)`, in template order: a rung joins the same
/// base-pair index on both strands, a diagonal different ones.
#[must_use]
pub fn split_template(template: &[TemplateEntry]) -> (Vec<TemplateEntry>, Vec<TemplateEntry>) {
    let rungs = template.iter().copied().filter(|t| t.a.1 == t.b.1).collect();
    let diags = template.iter().copied().filter(|t| t.a.1 != t.b.1).collect();
    (rungs, diags)
}

#[must_use]
pub fn template_span(template: &[TemplateEntry]) -> usize {
    template.iter().map(|t| t.a.1.max(t.b.1)).max().map_or(0, |m| m + 1)
}

/// Resolve one template site to a nucleotide index.
#[inline]
fn site(kl: &[(usize, usize)], s: Strand, k: usize) -> usize {
    match s {
        Strand::I => kl[k].0,
        Strand::J => kl[k].1,
    }
}

/// One edge produced by [`apply_template`] or a cage builder, as a tuple so the caller
/// controls append order (see [`append_edges`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KlEdge {
    /// Lower-index endpoint as emitted (not normalized — edge order is part of the contract).
    pub u: usize,
    /// Other endpoint.
    pub v: usize,
    /// Rest length, nm.
    pub rest_nm: f64,
    /// Stiffness, pN/nm.
    pub k: f64,
}

/// Map a template onto one KL's nucleotide indices.
///
/// Returns edges in template order, ready to append to an [`ElasticModel`].
/// # Errors
/// [`Error::Inconsistent`] when the KL has fewer pairs than the template spans.
pub fn apply_template(
    kl: &[(usize, usize)],
    template: &[TemplateEntry],
    k_kl: f64,
) -> Result<Vec<KlEdge>> {
    let n_needed = template_span(template);
    if kl.len() < n_needed {
        return Err(Error::Inconsistent(format!(
            "template spans {n_needed} bp but this KL has {}",
            kl.len()
        )));
    }
    Ok(template
        .iter()
        .map(|t| KlEdge {
            u: site(kl, t.a.0, t.a.1),
            v: site(kl, t.b.0, t.b.1),
            rest_nm: t.rest_nm,
            k: k_kl * t.k_scale,
        })
        .collect())
}

/// [`apply_template`] at the adopted stiffness [`K_KL_PHYSICAL`].
pub fn apply_template_default(
    kl: &[(usize, usize)],
    template: &[TemplateEntry],
) -> Result<Vec<KlEdge>> {
    apply_template(kl, template, K_KL_PHYSICAL)
}

// ─── diagnostics ────────────────────────────────────────────────────────────

/// A KL's measured geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct KlGeometry {
    /// Per-pair distance, nm. A formed 6-bp KL reads ~1.022.
    pub pair_distances: Vec<f64>,
    /// Strand rise along the `i` side, nm. ~0.509 when formed.
    pub rise_i: Vec<f64>,
    /// Strand rise along the `j` side, nm.
    pub rise_j: Vec<f64>,
    /// Cumulative twist: the **unsigned** angle of each rung to rung 1, degrees; saturates at 180
    /// (cannot distinguish +170 from -170).
    pub twist_deg: Vec<f64>,
}

impl KlGeometry {
    /// Worst rung gap, nm: the MAX, since a mean can report a partially open loop as closed.
    #[must_use]
    pub fn max_gap_nm(&self) -> f64 {
        self.pair_distances.iter().copied().fold(0.0_f64, f64::max)
    }

    /// Mean rung gap, nm. For reporting only; see [`Self::max_gap_nm`].
    #[must_use]
    pub fn mean_gap_nm(&self) -> f64 {
        if self.pair_distances.is_empty() {
            return f64::NAN;
        }
        self.pair_distances.iter().sum::<f64>() / self.pair_distances.len() as f64
    }

    /// Spread of rung gaps, nm — the quantity [`is_hinged`] tests.
    #[must_use]
    pub fn spread_nm(&self) -> f64 {
        if self.pair_distances.is_empty() {
            return 0.0;
        }
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &d in &self.pair_distances {
            lo = lo.min(d);
            hi = hi.max(d);
        }
        hi - lo
    }
}

/// `|v|` with **plain** arithmetic.
///
/// Differs from [`crate::geom::norm`] (fused multiply-add) by up to 1 ulp, amplified near
/// `acos(1.0)` to `~sqrt(eps)` — [`kl_geometry`]'s twist relies on this distinction.
#[inline]
#[must_use]
fn norm_np(v: Vec3) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Distance between two rows with [`norm_np`]'s arithmetic.
#[inline]
#[must_use]
fn dist_np(pos: &Positions, i: usize, j: usize) -> f64 {
    norm_np(sub(pos.row(j), pos.row(i)))
}

/// Diagnose whether a KL is a proper antiparallel duplex from pair distances and twist:
/// rungs can be right while twist is off by tens of degrees.
#[must_use]
pub fn kl_geometry(pos: &Positions, kl: &[(usize, usize)]) -> KlGeometry {
    let pair_distances: Vec<f64> = kl.iter().map(|&(i, j)| dist_np(pos, i, j)).collect();
    let rise_i: Vec<f64> = kl.windows(2).map(|w| dist_np(pos, w[0].0, w[1].0)).collect();
    let rise_j: Vec<f64> = kl.windows(2).map(|w| dist_np(pos, w[0].1, w[1].1)).collect();

    // Rung unit vectors, then the unsigned angle of each to the first.
    let units: Vec<Vec3> = kl
        .iter()
        .map(|&(i, j)| {
            let v = sub(pos.row(j), pos.row(i));
            let n = norm_np(v);
            [v[0] / n, v[1] / n, v[2] / n]
        })
        .collect();
    let twist_deg: Vec<f64> = if units.is_empty() {
        Vec::new()
    } else {
        let v0 = units[0];
        units
            .iter()
            .map(|u| {
                // PLAIN arithmetic, not `geom::dot`: its FMA shifts `acos` near 1.0 by ~sqrt(eps).
                let c = (u[0] * v0[0] + u[1] * v0[1] + u[2] * v0[2]).clamp(-1.0, 1.0);
                c.acos().to_degrees()
            })
            .collect()
    };

    KlGeometry { pair_distances, rise_i, rise_j, twist_deg }
}

/// RMS deviation of a KL's twist profile from a formed reference, degrees: below ~5 formed,
/// above ~20 closed at the right distance in the wrong register.
#[must_use]
pub fn twist_error_with(pos: &Positions, kl: &[(usize, usize)], reference: &[f64]) -> f64 {
    let tw = kl_geometry(pos, kl).twist_deg;
    let n = tw.len().min(reference.len());
    if n == 0 {
        return f64::NAN;
    }
    let ss: f64 = (0..n).map(|i| (tw[i] - reference[i]).powi(2)).sum();
    (ss / n as f64).sqrt()
}

/// [`twist_error_with`] against [`KL_REFERENCE_TWIST_DEG`].
#[must_use]
pub fn twist_error(pos: &Positions, kl: &[(usize, usize)]) -> f64 {
    twist_error_with(pos, kl, &KL_REFERENCE_TWIST_DEG)
}

/// True when a loop is HINGED (closed at one end, splayed at the other), judged on rung-distance
/// **spread** ([`HINGE_SPREAD_NM`]); fewer than 3 pairs is never hinged.
#[must_use]
pub fn is_hinged_with(pos: &Positions, kl_pairs: &[(usize, usize)], spread_nm: f64) -> bool {
    if kl_pairs.len() < 3 {
        return false;
    }
    kl_geometry(pos, kl_pairs).spread_nm() > spread_nm
}

/// [`is_hinged_with`] at [`HINGE_SPREAD_NM`].
#[must_use]
pub fn is_hinged(pos: &Positions, kl_pairs: &[(usize, usize)]) -> bool {
    is_hinged_with(pos, kl_pairs, HINGE_SPREAD_NM)
}

/// True when every RUNG of `template` is satisfied within `tol_nm`: "connected" is distance
/// only, and phase may still be wrong.
#[must_use]
pub fn template_is_connected(
    pos: &Positions,
    kl_pairs: &[(usize, usize)],
    template: &[TemplateEntry],
    tol_nm: f64,
) -> bool {
    let (rungs, _) = split_template(template);
    if rungs.is_empty() {
        return false;
    }
    let n_needed = template_span(&rungs);
    if kl_pairs.len() < n_needed {
        return false;
    }
    rungs.iter().all(|t| {
        let u = site(kl_pairs, t.a.0, t.a.1);
        let v = site(kl_pairs, t.b.0, t.b.1);
        (pos.dist(u, v) - t.rest_nm).abs() <= tol_nm
    })
}

/// Find unpaired nucleotides that are geometrically base-paired anyway.
///
/// Returns `(i, j)` pairs, sorted, excluding ones already in `pairs`; detection is geometric,
/// not by sequence, since dot-bracket omits A:A bulge nucleotides from pairing.
/// # Errors
#[must_use]
pub fn bulge_pairs(pos: &Positions, pairs: &[(usize, usize)], tol_nm: f64) -> Vec<(usize, usize)> {
    bulge_pairs_min_sep(pos, pairs, tol_nm, 4)
}

/// [`bulge_pairs`] with `min_sep` exposed.
#[must_use]
pub fn bulge_pairs_min_sep(
    pos: &Positions,
    pairs: &[(usize, usize)],
    tol_nm: f64,
    min_sep: usize,
) -> Vec<(usize, usize)> {
    let n = pos.len();
    let mut partnered: HashSet<usize> = HashSet::new();
    let mut pmap: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partnered.insert(a);
        partnered.insert(b);
        pmap.insert(a, b);
        pmap.insert(b, a);
    }
    let free: Vec<usize> = (0..n).filter(|i| !partnered.contains(i)).collect();
    if free.len() < 2 {
        return Vec::new();
    }

    let (lo, hi) = (KL_TARGET_NM - tol_nm, KL_TARGET_NM + tol_nm);
    // Neighbours of `x` that are themselves paired.
    let nb = |x: usize| -> Vec<usize> {
        let mut v = Vec::new();
        if x > 0 && partnered.contains(&(x - 1)) {
            v.push(x - 1);
        }
        if partnered.contains(&(x + 1)) {
            v.push(x + 1);
        }
        v
    };

    let mut cand: Vec<(usize, usize, f64)> = Vec::new();
    for (ii, &i) in free.iter().enumerate() {
        for &j in &free[ii + 1..] {
            let d = pos.dist(i, j);
            // Strict inequality: `d` must lie strictly inside `(lo, hi)`.
            if !(d > lo && d < hi) {
                continue;
            }
            // Both must be flanked by real pairs — drifting within 1.02 nm alone isn't a base pair.
            let nb_i = nb(i);
            let nb_j = nb(j);
            if nb_i.is_empty() || nb_j.is_empty() {
                continue;
            }
            // A hairpin turn puts two unpaired nucleotides a couple of positions
            // apart at roughly base-pair separation; require sequence separation.
            if j - i < min_sep {
                continue;
            }
            // Flanking pairs must be partners of each other — this is what makes the A:A pair STACKED.
            if !nb_i.iter().any(|a| pmap.get(a).is_some_and(|p| nb_j.contains(p))) {
                continue;
            }
            cand.push((i, j, d));
        }
    }

    // One partner each: keep the closest candidate per nucleotide, breaking ties
    // by enumeration order via a stable sort.
    cand.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));
    let mut used: HashSet<usize> = HashSet::new();
    let mut keep: Vec<(usize, usize)> = Vec::new();
    for (i, j, _) in cand {
        if used.contains(&i) || used.contains(&j) {
            continue;
        }
        used.insert(i);
        used.insert(j);
        keep.push((i, j));
    }
    keep.sort_unstable();
    keep
}

/// Attach [`bulge_pairs`] to a model as rungs.
///
/// Rest lengths come from `pos` (zero energy as-built); idempotent. A rung touching a
/// `governed` site is not added. Returns `(n_added, all_detected_pairs, n_governed_dropped)`.
pub fn add_bulge_pairs(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    k_rung: f64,
    governed: &BTreeSet<usize>,
) -> (usize, Vec<(usize, usize)>, usize) {
    let found = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let have = normalised_edge_set(model);
    let mut dropped = 0usize;
    let new: Vec<KlEdge> = found
        .iter()
        .copied()
        .filter(|&(i, j)| !have.contains(&(i.min(j), i.max(j))))
        .filter(|&(i, j)| {
            let ok = admits(governed, i, j);
            dropped += usize::from(!ok);
            ok
        })
        .map(|(i, j)| KlEdge { u: i, v: j, rest_nm: pos.dist(i, j), k: k_rung })
        .collect();
    let n = new.len();
    append_edges(model, &new);
    (n, found, dropped)
}

/// One rest-length retarget performed by [`correct_bulge_rest`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulgeRestRecord {
    /// Lower endpoint of the retargeted edge.
    pub u: usize,
    pub v: usize,
    /// Rest length before, nm.
    pub before_nm: f64,
    /// Rest length after, nm.
    pub after_nm: f64,
}

/// Retarget over-stretched backbone steps at A:A bulges to library geometry.
///
/// Mutates `model.stretch.rest_len`, over **KL-unit runs** (the two leading steps need
/// different lengths). Steps in `protect` are the motif cage's and are left alone. A step is
/// only ever shortened: one drawn at or under its target keeps its drawn rest (since
/// 2026-10-17), so no drawn step is priced against a length it was never stretched to. Each
/// edge is decided once, by the first target proposed for it.
pub fn correct_bulge_rest(
    model: &mut ElasticModel,
    runs: &[Vec<usize>],
    protect: &BTreeSet<(usize, usize)>,
) -> Vec<BulgeRestRecord> {
    let mut idx: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (n, &(a, b)) in model.stretch.edges.iter().enumerate() {
        idx.insert((a.min(b), a.max(b)), n);
    }

    let mut recs = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for r in runs {
        if r.len() < 3 {
            continue;
        }
        let l = r.len();
        // Targets assigned outward-in from both ends; on short runs the index windows can
        // collide on the same edge, so candidates are deduplicated by edge before assignment.
        let proposals = [
            (r[0], r[1], BULGE_REST_SHORT_NM),
            (r[1], r[2], BULGE_REST_LONG_NM),
            (r[l - 1], r[l - 2], BULGE_REST_SHORT_NM),
            (r[l - 2], r[l - 3], BULGE_REST_LONG_NM),
        ];
        // Keep the FIRST target proposed for each edge, so an edge reachable from
        // both ends takes its leading-end role rather than the later one.
        let mut chosen: BTreeMap<(usize, usize), (usize, f64)> = BTreeMap::new();
        let mut order: Vec<(usize, usize)> = Vec::new();
        for (a, b, tgt) in proposals {
            let key = (a.min(b), a.max(b));
            let Some(&n) = idx.get(&key) else { continue };
            if seen.contains(&key) || protect.contains(&key) {
                continue;
            }
            if model.stretch.rest_len[n] <= BULGE_REST_MIN_NM {
                continue;
            }
            if chosen.insert(key, (n, tgt)).is_none() {
                order.push(key);
            }
        }
        for key in order {
            let (n, tgt) = chosen[&key];
            let before = model.stretch.rest_len[n];
            seen.insert(key);
            // Never lengthen: the library target corrects an over-stretched drawn step only.
            if tgt >= before {
                continue;
            }
            model.stretch.rest_len[n] = tgt;
            recs.push(BulgeRestRecord { u: key.0, v: key.1, before_nm: before, after_nm: tgt });
        }
    }
    recs
}

// ─── stem braces ────────────────────────────────────────────────────────────

/// One braced KL/stem interface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StemSite {
    /// Which end of the KL (`0` or `n_kl - 1`).
    pub end_idx: usize,
    /// The KL nucleotide at that end, on one side.
    pub kl_nt: usize,
    /// First nucleotide of the stem's terminal base pair.
    pub stem_a: usize,
    /// Its partner.
    pub stem_b: usize,
}

/// Nucleotides searched past a loop end for its stem's terminal pair.
pub const KL_STEM_MAX_GAP: usize = 12;

/// Find the stem base pair each end of a kissing loop is stacked on.
///
/// Returns one entry per braced step, empty when none found within `max_gap` nucleotides.
/// **Matching is by sequence proximity along each strand, never by distance** — the two loops
/// of a formed KL are coaxial and adjacent, so nearest-by-distance often picks the wrong stem.
#[must_use]
pub fn kl_stem_pairs(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    max_gap: usize,
) -> Vec<StemSite> {
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }
    let kl_nt: HashSet<usize> = kl_pairs.iter().flat_map(|&(a, b)| [a, b]).collect();

    let mut out = Vec::new();
    let n_kl = kl_pairs.len();
    if n_kl < 2 {
        return out;
    }
    for end_idx in [0usize, n_kl - 1] {
        for side in 0..2 {
            let seed = if side == 0 { kl_pairs[end_idx].0 } else { kl_pairs[end_idx].1 };
            // Walk outward (try +1 then -1) for the first paired nucleotide outside this loop.
            let mut found = None;
            for step in [1i64, -1i64] {
                let mut n = seed as i64 + step;
                for _ in 0..max_gap {
                    if n >= 0 {
                        let nu = n as usize;
                        if let Some(&p) = partner.get(&nu) {
                            if !kl_nt.contains(&nu) {
                                found = Some((nu, p));
                                break;
                            }
                        }
                    }
                    n += step;
                }
                if found.is_some() {
                    break;
                }
            }
            if let Some((a, b)) = found {
                out.push(StemSite { end_idx, kl_nt: seed, stem_a: a, stem_b: b });
            }
        }
    }
    out
}

/// Lift the four KL-stem brace rest lengths from a FORMED loop in this design.
///
/// Returns `(kl-sa, kl-sb, partner-sa, partner-sb)` medians, or `None` when no formed loop
/// exists. **Gated on EVERY rung, not rung 0** — else a wide or hinged loop is admitted as a source.
#[must_use]
pub fn kl_stem_template(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Option<[f64; 4]> {
    let mut acc: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for kl in kissing_loops {
        let kp = &kl.pairs;
        if kp.len() < 2 {
            continue;
        }
        let worst = kp.iter().map(|&(a, b)| pos.dist(a, b)).fold(0.0_f64, f64::max);
        if worst > KL_TARGET_NM + SELF_REST_TOL_NM {
            continue;
        }
        for s in kl_stem_pairs(pairs, kp, KL_STEM_MAX_GAP) {
            let partner_nt =
                if kp[s.end_idx].0 == s.kl_nt { kp[s.end_idx].1 } else { kp[s.end_idx].0 };
            let slots = [
                (s.kl_nt, s.stem_a),
                (s.kl_nt, s.stem_b),
                (partner_nt, s.stem_a),
                (partner_nt, s.stem_b),
            ];
            for (slot, (u, v)) in slots.into_iter().enumerate() {
                let d = pos.dist(u, v);
                if d <= 3.0 {
                    acc[slot].push(d);
                }
            }
        }
    }
    if acc.iter().any(Vec::is_empty) {
        return None;
    }
    let mut out = [0.0; 4];
    for (i, v) in acc.iter_mut().enumerate() {
        out[i] = median(v);
    }
    Some(out)
}

/// Median: the mean of the two middle elements on an even count.
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// Brace each kissing loop to the stem it caps, as a rigid A-form step (an angle term alone
/// leaves twist a zero-energy mode). An open loop sources rest lengths from
/// `template_geometry`, capped by [`OPEN_BRACE_E_CAP`]. A brace touching a `governed` site
/// is not added.
#[allow(clippy::too_many_arguments)]
pub fn add_kl_stem_braces(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    k: f64,
    template_geometry: Option<[f64; 4]>,
    long_scale: f64,
    governed: &BTreeSet<usize>,
) -> CageReport {
    let mut have = normalised_edge_set(model);
    // `have` is symmetric on (min, max), so lookups need not try both orderings.
    let mut new: Vec<KlEdge> = Vec::new();
    let mut dropped = 0usize;

    for kl in kissing_loops {
        let kp = &kl.pairs;
        if kp.len() < 2 {
            continue;
        }
        let worst = kp.iter().map(|&(a, b)| pos.dist(a, b)).fold(0.0_f64, f64::max);

        if worst > KL_TARGET_NM + SELF_REST_TOL_NM {
            // OPEN loop: template rests, softened stiffness, or skip entirely.
            let Some(tmpl) = template_geometry else {
                continue;
            };
            for s in kl_stem_pairs(pairs, kp, KL_STEM_MAX_GAP) {
                let partner_nt =
                    if kp[s.end_idx].0 == s.kl_nt { kp[s.end_idx].1 } else { kp[s.end_idx].0 };
                let slots = [
                    (s.kl_nt, s.stem_a),
                    (s.kl_nt, s.stem_b),
                    (partner_nt, s.stem_a),
                    (partner_nt, s.stem_b),
                ];
                for (slot, (u, v)) in slots.into_iter().enumerate() {
                    if have.contains(&(u.min(v), u.max(v))) || slot >= tmpl.len() {
                        continue;
                    }
                    if !admits(governed, u, v) {
                        dropped += 1;
                        continue;
                    }
                    let d0 = pos.dist(u, v);
                    if d0 > 3.0 {
                        continue;
                    }
                    let dev = (d0 - tmpl[slot]).abs();
                    let soft = k / (1.0 + (dev / 0.02).powi(2));
                    if 0.5 * soft * dev * dev > OPEN_BRACE_E_CAP {
                        continue;
                    }
                    let scale = if tmpl[slot] > LONG_BRACE_NM { long_scale } else { 1.0 };
                    new.push(KlEdge { u, v, rest_nm: tmpl[slot], k: soft * scale });
                    have.insert((u.min(v), u.max(v)));
                }
            }
            continue;
        }

        // FORMED loop: caps two hairpin stems, one per side; bracing both stems chains all three into one rigid unit.
        for s in kl_stem_pairs(pairs, kp, KL_STEM_MAX_GAP) {
            let partner_nt =
                if kp[s.end_idx].0 == s.kl_nt { kp[s.end_idx].1 } else { kp[s.end_idx].0 };
            for (u, v) in [
                (s.kl_nt, s.stem_a),
                (s.kl_nt, s.stem_b),
                (partner_nt, s.stem_a),
                (partner_nt, s.stem_b),
            ] {
                if have.contains(&(u.min(v), u.max(v))) {
                    continue;
                }
                if !admits(governed, u, v) {
                    dropped += 1;
                    continue;
                }
                let d = pos.dist(u, v);
                if d > 3.0 {
                    // Not a real contact; skip rather than pin.
                    continue;
                }
                let scale = if d > LONG_BRACE_NM { long_scale } else { 1.0 };
                new.push(KlEdge { u, v, rest_nm: d, k: k * scale });
                have.insert((u.min(v), u.max(v)));
            }
        }
    }

    let n_edges = new.len();
    append_edges(model, &new);
    CageReport { n_edges, n_flank_released: 0, n_governed_dropped: dropped }
}

/// KL halves as contiguous nucleotide runs, bracketed by the A:A bulge pair.
/// Accepts both lengths in [`HALF_NT_ACCEPTED`].
#[must_use]
pub fn half_runs(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Vec<Vec<usize>> {
    half_runs_want(pos, pairs, kissing_loops, &HALF_NT_ACCEPTED)
}

/// [`half_runs`] with the accepted lengths exposed.
#[must_use]
pub fn half_runs_want(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    want: &[usize],
) -> Vec<Vec<usize>> {
    let bp = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let bp_nt: Vec<usize> = bp.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut runs = Vec::new();
    for kl in kissing_loops {
        let kl_nt: Vec<usize> = {
            let s: BTreeSet<usize> = kl.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
            s.into_iter().collect()
        };
        if kl_nt.is_empty() {
            continue;
        }
        // The loop's own rungs plus any A:A bulge member within 6, grouped by strand.
        // Keying on the loop rather than bulge_pairs also reaches a plain half with no A:A member.
        let near: BTreeSet<usize> = bp_nt
            .iter()
            .copied()
            .filter(|&x| kl_nt.iter().map(|&y| x.abs_diff(y)).min().is_some_and(|m| m < 6))
            .collect();
        let allnt: Vec<usize> = {
            let mut s: BTreeSet<usize> = kl_nt.iter().copied().collect();
            s.extend(near);
            s.into_iter().collect()
        };
        let mut halves: Vec<Vec<usize>> = Vec::new();
        let mut cur = vec![allnt[0]];
        for w in allnt.windows(2) {
            if w[1] - w[0] <= 3 {
                cur.push(w[1]);
            } else {
                halves.push(std::mem::take(&mut cur));
                cur = vec![w[1]];
            }
        }
        halves.push(cur);
        for h in halves {
            let run: Vec<usize> = (h[0]..=h[h.len() - 1]).collect();
            if want.contains(&run.len()) {
                runs.push(run);
            }
        }
    }
    runs
}

/// The contiguous nucleotide runs making up each kissing loop half, unfiltered by
/// length and clamped to the coordinate count.
///
/// Differs from [`half_runs`] (keeps any length >= 6); [`correct_bulge_rest`] must use this list.
#[must_use]
pub fn kl_unit_runs(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Vec<Vec<usize>> {
    let n = pos.len();
    let bp = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let bp_nt: Vec<usize> = bp.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut out = Vec::new();
    for kl in kissing_loops {
        let kl_nt: Vec<usize> = {
            let s: BTreeSet<usize> = kl.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
            s.into_iter().collect()
        };
        if kl_nt.is_empty() {
            continue;
        }
        let near: BTreeSet<usize> = bp_nt
            .iter()
            .copied()
            .filter(|&x| kl_nt.iter().map(|&y| x.abs_diff(y)).min().is_some_and(|m| m < 6))
            .collect();
        let allnt: Vec<usize> = {
            let mut s: BTreeSet<usize> = kl_nt.iter().copied().collect();
            s.extend(near);
            s.into_iter().collect()
        };
        // Group by strand, not contiguity — the outer A:A member can be split off by the loop-out.
        let mut halves: Vec<Vec<usize>> = Vec::new();
        let mut cur = vec![allnt[0]];
        for w in allnt.windows(2) {
            if w[1] - w[0] <= 3 {
                cur.push(w[1]);
            } else {
                halves.push(std::mem::take(&mut cur));
                cur = vec![w[1]];
            }
        }
        halves.push(cur);
        for h in halves {
            if h.len() < 6 {
                continue;
            }
            // Fill the interior so unpaired loop-outs between the ends are
            // included, but do not extend beyond the outermost A:A members.
            out.push((h[0]..=h[h.len() - 1]).filter(|&i| i < n).collect());
        }
    }
    out
}

/// A KL fixture site: the unit's nucleotides and the terminal base pairs it caps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixtureSite {
    /// The KL unit's nucleotide indices, sorted.
    pub unit: Vec<usize>,
    /// The terminal base pairs' nucleotide indices, sorted.
    pub term: Vec<usize>,
}

/// Locate, per KL half, the unit nucleotides and the terminal base pairs they cap.
///
/// The unit's own pairs must be excluded from the terminal-pair search, or it welds the
/// loop to itself; a whole-segment half anchors on the next stack found by walking outward.
#[must_use]
pub fn kl_fixture_sites(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
    n_terminal: usize,
) -> Vec<FixtureSite> {
    let runs: Vec<Vec<usize>> = half_runs(pos, pairs, kissing_loops)
        .into_iter()
        .map(|mut r| {
            r.sort_unstable();
            r
        })
        .collect();
    let mut owner: BTreeMap<usize, usize> = BTreeMap::new();
    for (si, seg) in segments.iter().enumerate() {
        for &(a, b) in seg {
            owner.insert(a, si);
            owner.insert(b, si);
        }
    }

    let mut out = Vec::new();
    for kl in kissing_loops {
        for side in 0..2 {
            let half: HashSet<usize> =
                kl.pairs.iter().map(|&(a, b)| if side == 0 { a } else { b }).collect();
            let mine: Vec<&Vec<usize>> = runs
                .iter()
                .filter(|r| r.iter().filter(|x| half.contains(x)).count() >= 3)
                .collect();
            let unit: Vec<usize> = {
                let mut s: BTreeSet<usize> = mine.iter().flat_map(|r| r.iter().copied()).collect();
                s.extend(half.iter().copied());
                s.into_iter().collect()
            };
            if unit.is_empty() {
                continue;
            }
            let (u_min, u_max) = (unit[0], unit[unit.len() - 1]);

            // The stem this unit caps: the segment owning the most nucleotides
            // just outside it.
            let lo = u_min.saturating_sub(4);
            let near: Vec<usize> =
                (lo..=u_max + 4).filter_map(|i| owner.get(&i).copied()).collect();
            if near.is_empty() {
                continue;
            }
            let si = mode_first_max(&near);

            let uset: HashSet<usize> = unit.iter().copied().collect();
            let mut seg: Vec<(usize, usize)> = segments[si]
                .iter()
                .copied()
                .filter(|&(a, b)| !uset.contains(&a) && !uset.contains(&b))
                .collect();

            if seg.is_empty() {
                // Walk outward for the first pair in a different segment; on a tie, inward wins.
                let mut cand: Vec<usize> = Vec::new();
                for step in 1..40usize {
                    if let Some(i) = u_min.checked_sub(step) {
                        if let Some(&sj) = owner.get(&i) {
                            if sj != si {
                                cand.push(sj);
                            }
                        }
                    }
                    if let Some(&sj) = owner.get(&(u_max + step)) {
                        if sj != si {
                            cand.push(sj);
                        }
                    }
                    if !cand.is_empty() {
                        break;
                    }
                }
                if cand.is_empty() {
                    continue;
                }
                let sj = cand[0];
                seg = segments[sj]
                    .iter()
                    .copied()
                    .filter(|&(a, b)| !uset.contains(&a) && !uset.contains(&b))
                    .collect();
                if seg.is_empty() {
                    continue;
                }
            }

            // Terminal base pairs = those closest in index to the unit, sorted by
            // distance from the pair's first member only, with a stable sort.
            seg.sort_by_key(|bp| {
                unit.iter().map(|&i| bp.0.abs_diff(i)).min().unwrap_or(usize::MAX)
            });
            let take = n_terminal.max(1).min(seg.len());
            let term: Vec<usize> = {
                let s: BTreeSet<usize> = seg[..take].iter().flat_map(|&(a, b)| [a, b]).collect();
                s.into_iter().collect()
            };
            out.push(FixtureSite { unit, term });
        }
    }
    out
}

/// The most frequent value in `near`; on a tie, the smallest value wins.
fn mode_first_max(near: &[usize]) -> usize {
    let mut counts: BTreeMap<usize, usize> = BTreeMap::new();
    for &x in near {
        *counts.entry(x).or_insert(0) += 1;
    }
    let mut best = usize::MAX;
    let mut best_n = 0usize;
    for (&k, &n) in &counts {
        if n > best_n {
            best_n = n;
            best = k;
        }
    }
    best
}

/// Which members of a KL unit the rigid cage terms may pin, and which to release.
///
/// Returns `(pinned, released)`; pins rung and A:A bulge members, releases unpaired flank
/// between them. A half with no detectable bulge stays fully pinned.
#[must_use]
pub fn kl_unit_pinned_members(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    unit: &[usize],
) -> (Vec<usize>, Vec<usize>) {
    let rung: HashSet<usize> =
        kissing_loops.iter().flat_map(|kl| kl.pairs.iter().flat_map(|&(a, b)| [a, b])).collect();
    let bnt: HashSet<usize> = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM)
        .into_iter()
        .flat_map(|(a, b)| [a, b])
        .collect();
    let us: Vec<usize> = {
        let s: BTreeSet<usize> = unit.iter().copied().collect();
        s.into_iter().collect()
    };
    let pinned: Vec<usize> =
        us.iter().copied().filter(|i| rung.contains(i) || bnt.contains(i)).collect();
    let released: Vec<usize> =
        us.iter().copied().filter(|i| !rung.contains(i) && !bnt.contains(i)).collect();
    if pinned.is_empty() {
        return (us, Vec::new());
    }
    (pinned, released)
}

/// What [`add_kl_fixture`], [`add_kl_half_rigid`] and [`add_kl_stem_braces`] report back.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CageReport {
    pub n_edges: usize,
    /// Unpaired flank members left out of the cage (`kl_release_flank`).
    pub n_flank_released: usize,
    /// Edges not appended because an endpoint is a motif-governed site.
    pub n_governed_dropped: usize,
}

/// Whether a built-rest brace `(u, v)` may be appended: neither endpoint is a site the
/// motif governs. Empty `governed` (every template but the motif) admits everything.
fn admits(governed: &BTreeSet<usize>, u: usize, v: usize) -> bool {
    !(governed.contains(&u) || governed.contains(&v))
}

/// Weld every KL unit to the terminal base pairs of the stem it caps.
///
/// Every weld is satisfied at `pos` by construction, storing no strain. Do not close the
/// stem-to-loop register gap by re-resting these welds — that trades the fix for stem strain;
/// close the gap where the unit is posed, not where it's welded. A weld touching a
/// `governed` site is not added: the motif cage already places that member.
#[allow(clippy::too_many_arguments)]
pub fn add_kl_fixture(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
    k: f64,
    scale: f64,
    n_terminal: usize,
    release_flank: bool,
    governed: &BTreeSet<usize>,
) -> CageReport {
    let sites = kl_fixture_sites(pos, pairs, kissing_loops, segments, n_terminal);
    let mut have = normalised_edge_set(model);
    let mut new: Vec<KlEdge> = Vec::new();
    let mut n_released = 0usize;
    let mut dropped = 0usize;

    for s in &sites {
        let pinned = if release_flank {
            let (p, r) = kl_unit_pinned_members(pos, pairs, kissing_loops, &s.unit);
            n_released += r.len();
            p
        } else {
            s.unit.clone()
        };
        for &a in &pinned {
            for &b in &s.term {
                if a == b {
                    continue;
                }
                let (u, v) = (a.min(b), a.max(b));
                if have.contains(&(u, v)) {
                    continue;
                }
                if !admits(governed, u, v) {
                    dropped += 1;
                    continue;
                }
                have.insert((u, v));
                new.push(KlEdge { u, v, rest_nm: pos.dist(u, v), k: k * scale });
            }
        }
    }
    let n_edges = new.len();
    append_edges(model, &new);
    CageReport { n_edges, n_flank_released: n_released, n_governed_dropped: dropped }
}

/// Lock each KL half to its own built (motif) conformation.
///
/// Rest lengths come from `pos`, so the term reads zero at built geometry. Must run BEFORE
/// any force-capped term: that sizes `max_dev` to the edge list, and appending edges after
/// leaves it short, failing with a broadcast error. An edge touching a `governed` site is
/// not added: the motif cage already places that member. `akl_sites` are half-declared aKL
/// cores ([`akl_site_cores`]): their arms are braced as a declared loop's are, partner or not.
#[allow(clippy::too_many_arguments)]
pub fn add_kl_half_rigid(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    akl_sites: &[(usize, usize)],
    k: f64,
    gap_open_nm: f64,
    all_halves: bool,
    release_flank: bool,
    governed: &BTreeSet<usize>,
) -> CageReport {
    // The hairpin and bKL halves, then each alpha kissing loop's arm as one unit.
    let akl = akl_arm_units(pos.len(), pairs, kissing_loops, akl_sites);
    let runs: Vec<Vec<usize>> =
        half_runs(pos, pairs, kissing_loops).into_iter().chain(akl.iter().cloned()).collect();
    if runs.is_empty() {
        return CageReport::default();
    }

    // EVERY half, not just the open ones: a KL is a rigid motif on the end of a
    // flexible helix regardless of whether the loop has paired yet. A half-declared aKL core
    // whose arm matched has no partner to be open against, so it is always a target.
    let mut target_nt: HashSet<usize> = akl_sites
        .iter()
        .filter(|&&(a, b)| akl.iter().any(|u| (a..=b).all(|i| u.binary_search(&i).is_ok())))
        .flat_map(|&(a, b)| a..=b)
        .collect();
    for kl in kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let worst = kl.pairs.iter().map(|&(a, b)| pos.dist(a, b)).fold(0.0_f64, f64::max);
        if all_halves || worst > gap_open_nm {
            target_nt.extend(kl.pairs.iter().flat_map(|&(a, b)| [a, b]));
        }
    }
    if target_nt.is_empty() {
        return CageReport::default();
    }

    let n = pos.len();
    let mut have = normalised_edge_set(model);
    let mut new: Vec<KlEdge> = Vec::new();
    let mut n_released = 0usize;
    let mut dropped = 0usize;

    for run in &runs {
        let mut idx: Vec<usize> = run.iter().copied().filter(|&i| i < n).collect();
        if idx.len() < 4 || !idx.iter().any(|i| target_nt.contains(i)) {
            continue;
        }
        // An alpha kissing loop's arm is its motif whole: nothing in it is a releasable flank.
        if release_flank && !akl.contains(run) {
            // Release the unpaired flank, or this term's all-pairs brace over the run
            // would tie it to all others, freezing the junction register gap.
            let (keep, drop) = kl_unit_pinned_members(pos, pairs, kissing_loops, &idx);
            if keep.len() >= 4 {
                n_released += drop.len();
                idx = keep;
            }
        }
        for ii in 0..idx.len() {
            for jj in ii + 1..idx.len() {
                let (a, b) = (idx[ii].min(idx[jj]), idx[ii].max(idx[jj]));
                if have.contains(&(a, b)) {
                    continue;
                }
                if !admits(governed, a, b) {
                    dropped += 1;
                    continue;
                }
                have.insert((a, b));
                new.push(KlEdge { u: a, v: b, rest_nm: pos.dist(a, b), k });
            }
        }
    }
    let n_edges = new.len();
    append_edges(model, &new);
    CageReport { n_edges, n_flank_released: n_released, n_governed_dropped: dropped }
}

// ─── model mutation helpers ─────────────────────────────────────────────────

/// Every edge on the model as a normalized `(min, max)` pair.
pub fn normalised_edge_set(model: &ElasticModel) -> HashSet<(usize, usize)> {
    model.stretch.edges.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect()
}

/// Append edges, keeping **all four** per-edge arrays the same length. New edges are
/// uncapped, so these braces are purely harmonic.
pub fn append_edges(model: &mut ElasticModel, new: &[KlEdge]) {
    if new.is_empty() {
        return;
    }
    for e in new {
        model.stretch.edges.push((e.u, e.v));
        model.stretch.rest_len.push(e.rest_nm);
        model.stretch.k_edge.push(e.k);
    }
    if let MaxDev::PerEdge(caps) = &mut model.max_dev {
        caps.extend(std::iter::repeat_n(None, new.len()));
    }
}

// ─── the KL-formed metric ───────────────────────────────────────────────────

/// Twist-register tolerance for "formed", degrees.
pub const KL_FORMED_TWIST_TOL_DEG: f64 = 5.0;

/// Worst-rung distance below which a loop counts as already closed in the
/// export, nm.
pub const KL_WAS_CLOSED_MAX_NM: f64 = 1.5;

/// One loop's entry in the KL-formed metric.
#[derive(Debug, Clone, PartialEq)]
pub struct KlFormed {
    pub key: String,
    /// Mean rung distance, **Angstrom** (the metric's own unit).
    pub mean_distance_ang: f64,
    /// Twist error against the reference profile, degrees.
    pub twist_error_deg: f64,
    /// `twist_error_deg < KL_FORMED_TWIST_TOL_DEG`.
    pub formed: bool,
    /// Whether the loop was already paired in the export, judged on the worst
    /// rung at BUILT geometry.
    pub was_closed: bool,
}

/// The per-loop KL-formed metric: a twist-register test (5 deg tolerance), not distance, so
/// judge on gap and twist together. Reporting uses the **mean** rung distance (openness
/// elsewhere uses the max).
#[must_use]
pub fn kl_formed_report(
    pos_relaxed: &Positions,
    pos_built: &Positions,
    kissing_loops: &[KissingLoop],
    reference: &[f64],
    twist_tol_deg: f64,
) -> Vec<KlFormed> {
    kissing_loops
        .iter()
        .map(|kl| {
            let mean_nm = if kl.pairs.is_empty() {
                f64::NAN
            } else {
                kl.pairs.iter().map(|&(i, j)| pos_relaxed.dist(i, j)).sum::<f64>()
                    / kl.pairs.len() as f64
            };
            let err = twist_error_with(pos_relaxed, &kl.pairs, reference);
            let worst = kl.pairs.iter().map(|&(i, j)| pos_built.dist(i, j)).fold(0.0_f64, f64::max);
            KlFormed {
                key: kl.key.clone(),
                mean_distance_ang: mean_nm * 10.0,
                twist_error_deg: err,
                formed: err < twist_tol_deg,
                was_closed: worst <= KL_WAS_CLOSED_MAX_NM,
            }
        })
        .collect()
}

/// `(formed, total)` from a [`kl_formed_report`].
#[must_use]
pub fn kl_formed_count(report: &[KlFormed]) -> (usize, usize) {
    (report.iter().filter(|r| r.formed).count(), report.len())
}

/// Central-difference gradient check, error relative to the largest gradient component.
#[cfg(test)]
pub(crate) fn max_rel_fd_error<F>(
    pos: &Positions,
    touched: &[usize],
    h: f64,
    energy_gradient: F,
) -> f64
where
    F: Fn(&Positions) -> (f64, Vec<f64>),
{
    let (_e0, g) = energy_gradient(pos);
    let mut probe: Vec<usize> = touched.to_vec();
    probe.sort_unstable();
    probe.dedup();

    // Collect the finite differences first, so the scale can fall back to them.
    let mut fds: Vec<(usize, usize, f64)> = Vec::new();
    for &i in &probe {
        for d in 0..3 {
            let mut pp = pos.clone();
            let mut r = pp.row(i);
            r[d] += h;
            pp.set_row(i, r);
            let mut pm = pos.clone();
            let mut r = pm.row(i);
            r[d] -= h;
            pm.set_row(i, r);
            fds.push((i, d, (energy_gradient(&pp).0 - energy_gradient(&pm).0) / (2.0 * h)));
        }
    }

    // Scale on the LARGER of analytic/finite-difference magnitude, or an all-zero analytic gradient scores a perfect 0.0.
    let scale =
        fds.iter().map(|&(i, d, fd)| fd.abs().max(g[i * 3 + d].abs())).fold(0.0_f64, f64::max);
    if scale < 1e-12 {
        return 0.0; // genuinely flat over the probe: nothing to check
    }
    fds.iter().map(|&(i, d, fd)| (fd - g[i * 3 + d]).abs() / scale).fold(0.0_f64, f64::max)
}

#[cfg(test)]
#[path = "../tests/model_kissing_loop.rs"]
mod tests;
