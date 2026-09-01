//! Kissing-loop geometry, templates and cage builders.
//!
//! Two hairpin loops pair antiparallel (`fwd[0]` with `rev[last]`) across an
//! interface; the types here express that pairing to the solver.
//!
//! [`kl_template`] lifts 16 distance constraints from a formed loop: 6 rungs,
//! then 5 + 5 diagonals. A base pair held by a single distance edge has zero
//! torsional and bending rigidity, so rungs alone leave the halves' relative
//! twist a free mode. The two diagonal families differ in length, encoding handedness.
//!
//! KL connectivity must be read from the `Pseudoknots info:` block, never from
//! geometry: a parallel pairing gives a plausible mean distance but a scrambled twist profile.
//! An open KL must not carry stack edges, or its rungs and diagonals cement the loop open.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::error::{Error, Result};
use crate::geom::{sub, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::build::{Strand, TemplateEntry};
use crate::solve::elastic::{ElasticModel, MaxDev};
use crate::units::{KL_TARGET_NM, K_KL_PHYSICAL};

/// Cumulative twist profile of a correctly formed 6-bp KL, degrees.
///
/// Must be measured with [`kl_geometry`]'s fourth return (unsigned angle of each rung to rung 1);
/// unsigned `arccos` saturates at 180 deg, so a replacement value must use the same convention.
pub const KL_REFERENCE_TWIST_DEG: [f64; 6] = [0.0, 31.5, 62.8, 93.5, 122.5, 145.0];

/// Phase gate tolerance, nm.
///
/// An open loop gets rungs only until they are satisfied within this tolerance; diagonals,
/// which lock relative rotation (phase), must not engage before the halves have met.
pub const PHASE_LOCK_TOL_NM: f64 = 0.15;

/// Rung-distance spread above which a loop is HINGED.
///
/// Gates on a hinge, not on openness: a hinged loop's diagonals encode the phase of the
/// geometry it is stuck in, so imposing them prevents closure.
pub const HINGE_SPREAD_NM: f64 = 0.70;

/// Unused by this model; kept for parity with the constant's source.
///
/// The solver threshold (`CLOSED_FACTOR * KL_TARGET_NM` = 1.636 nm) and the exporter
/// threshold (1.500 nm) answer different questions and must stay separate.
pub const KL_FORMED_MAX_NM: f64 = 1.15;

/// Stiffness of KL-to-stem interface braces, pN/nm.
///
/// Calibrated to A-form helix rigidity, not the max available stiffness: at `K_STACK`
/// (3.0e5) the interface would be ~11x stiffer than the helix interior.
pub const KL_STEM_K: f64 = 5.0e4;

/// Stem base pairs braced back from the interface.
///
/// Two fixes relative orientation; one pair leaves the KL free to pivot about it.
pub const KL_STEM_DEPTH: usize = 2;

/// Brace length above which `long_scale` applies, nm. Python: `LONG_BRACE_NM`.
pub const LONG_BRACE_NM: f64 = 1.5;

/// Energy an open-loop brace may store in the as-built geometry, pN·nm.
///
/// 4.28 pN·nm is 1 kT; storing more than a few kT before the solve starts means the
/// brace has changed the input structure.
pub const OPEN_BRACE_E_CAP: f64 = 12.0;

/// Deviation from `KL_TARGET_NM` above which `add_kl_stem_braces` stops trusting a
/// loop's own geometry for brace rest lengths.
///
/// Equal to [`PHASE_LOCK_TOL_NM`]. A wider bar would let braces rest on splayed
/// geometry, welding the interface open at zero stored energy.
pub const SELF_REST_TOL_NM: f64 = PHASE_LOCK_TOL_NM;

/// Separation at which two unpaired nucleotides facing each other across a
/// helix are treated as a non-canonical pair, nm.
pub const NONCANONICAL_PAIR_TOL_NM: f64 = 0.12;

/// Stiffness for the intra-half braces of [`add_kl_half_rigid`], pN/nm.
///
/// Numerically equal to [`KL_STEM_K`]; code must select on the returned edge block,
/// never on `k` alone, since identifying brace families by stiffness conflates the two.
pub const KL_HALF_K: f64 = 5.0e4;

/// Accepted KL half lengths, nt.
///
/// 9 nt (branched bKL half, both KL180 halves) or 6 nt (plain bKL half).
pub const HALF_NT_ACCEPTED: [usize; 2] = [6, 9];

/// Terminal base pairs of the abutting stem that a KL unit is welded to.
///
/// Two is the minimum fixing all six relative degrees of freedom: one base pair
/// gives a hinge line through its two nucleotides.
pub const KL_FIXTURE_TERMINAL_BP: usize = 2;

/// Stiffness of the fixture welds, pN/nm.
///
/// Deliberately off-round: edge families get rescaled by matching stiffness
/// (`isclose(k, K_STACK, rtol=0.02)` or `K_DIAGONAL_BEND`), so this must stay outside
/// the 2% match window of both or it will be silently rescaled.
pub const KL_FIXTURE_K: f64 = 4.8e4;

/// Bulge backbone rest length, short step, nm.
pub const BULGE_REST_SHORT_NM: f64 = 0.700;
/// Bulge backbone rest length, long step, nm.
pub const BULGE_REST_LONG_NM: f64 = 0.830;
/// Only steps longer than this are corrected, nm.
///
/// Above the reference duplex's 0.557 nm stacked step, far below the 0.861 nm the
/// exporter produces at bulges, so a correctly spaced bulge is not perturbed.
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

/// Rung separation of the baked 3HT motif, nm. The built-in default template.
///
/// Not [`crate::units::KL_TARGET_NM`]: they differ by 4.0e-5 nm and are never
/// interchangeable — `KL_TARGET_NM` is the formed-test target, this is a rest length.
pub const KL_3HT_RUNG_NM: f64 = 1.022_160_000_000_002;
/// Diagonal A (`(i,k)-(j,k+1)`) of the baked 3HT motif, nm.
///
/// The longer of the two diagonal families; the A/B asymmetry is the handedness.
pub const KL_3HT_DIAG_A_NM: f64 = 1.267_819_763_859_528_5;
/// Diagonal B (`(i,k+1)-(j,k)`) of the baked 3HT motif, nm.
///
/// The shorter of the two diagonal families.
pub const KL_3HT_DIAG_B_NM: f64 = 0.832_646_181_981_227_2;

/// Intra-half separations along one loop half, nm, indexed by step `d`.
///
/// Kept as an array indexed from `d = 1`: iteration order decides append order in
/// [`kl_template_intra`], which decides float summation.
///
/// Units are nm, not Angstrom/10: a genuine half-length compression must read negative.
pub const KL_DEPOSITED_INTRA_NM: [(usize, f64); 5] = [
    (1, 0.5511),
    (2, 1.0628),
    (3, 1.5078),
    (4, 1.8629),
    (5, 2.1019),
];

/// Twist per step in the deposits, degrees.
pub const KL_TWIST_PER_STEP_DEPOSITED_DEG: f64 = 29.0;
/// Twist per step in the coarse model, degrees.
///
/// The gap against [`KL_TWIST_PER_STEP_DEPOSITED_DEG`] is why the coarse template
/// cannot reach the correct twist however hard it is pulled.
pub const KL_TWIST_PER_STEP_MODEL_DEG: f64 = 22.5;

/// Why `K_KL_PHYSICAL` is documented as 30 pN/nm while the live constant is 3.0e4.
///
/// The two readings are recorded side by side in `units::K_KL_PHYSICAL` /
/// `units::K_KL_ENERGY_DERIVED`; this module uses the live 3.0e4.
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
/// Returns 16 entries for a 6-bp KL: `n` rungs, then the two diagonal families
/// interleaved (`(i,k)-(j,k+1)` then `(i,k+1)-(j,k)`, for each `k`). Order matters:
/// floating-point summation is not associative, so a permuted list will not
/// reproduce a total bit-for-bit.
///
/// `kl_ref` must be the antiparallel pair list from [`KissingLoop::pairs`], never
/// from a distance search. Must not be lifted from an open KL: its register is undefined.
#[must_use]
pub fn kl_template(pos_ref: &Positions, kl_ref: &[(usize, usize)]) -> Vec<TemplateEntry> {
    let n = kl_ref.len();
    let mut t = Vec::with_capacity(if n == 0 { 0 } else { n + 2 * (n - 1) });
    for k in 0..n {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k),
            rest_nm: pos_ref.dist(kl_ref[k].0, kl_ref[k].1),
        });
    }
    for k in 0..n.saturating_sub(1) {
        // diagonal family A: (i,k) -> (j,k+1)
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k + 1),
            rest_nm: pos_ref.dist(kl_ref[k].0, kl_ref[k + 1].1),
        });
        // diagonal family B: (i,k+1) -> (j,k). DIFFERENT length from A — that
        // asymmetry is the handedness.
        t.push(TemplateEntry {
            a: (Strand::I, k + 1),
            b: (Strand::J, k),
            rest_nm: pos_ref.dist(kl_ref[k + 1].0, kl_ref[k].1),
        });
    }
    t
}

/// A template from deposited-structure geometry rather than a coarse lift.
///
/// Same shape and slot vocabulary as [`kl_template`], so [`apply_template`] maps it
/// unchanged. Selected via [`crate::model::build::TemplateChoice::Deposited`].
#[must_use]
pub fn kl_template_deposited(n_bp: usize) -> Vec<TemplateEntry> {
    let mut t = Vec::new();
    for k in 0..n_bp {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k),
            rest_nm: KL_DEPOSITED_RUNG_NM,
        });
    }
    for k in 0..n_bp.saturating_sub(1) {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k + 1),
            rest_nm: KL_DEPOSITED_DIAG_A_NM,
        });
        t.push(TemplateEntry {
            a: (Strand::I, k + 1),
            b: (Strand::J, k),
            rest_nm: KL_DEPOSITED_DIAG_B_NM,
        });
    }
    t
}

/// The baked 3HT motif as a template — the built-in default, needing no design.
///
/// Same shape, slot vocabulary and entry order as [`kl_template`]: `n_bp` rungs, then
/// the two diagonal families interleaved A,B,A,B per `k`.
///
/// Used as the terminal fallback when a design has no closed kissing loop of its own
/// and no `--reference` is given. `build_case` must rank it below both an explicit
/// reference and a self-sourced loop; `tests/phase9_baked_motif.rs` pins that ordering.
///
/// Not bit-identical to `kl_template`: a live lift's 16 rest lengths are not all equal
/// within a family, while this builder emits one value per family. A parity check must
/// assert agreement to a few ULPs, not bitwise equality.
#[must_use]
pub fn kl_template_3ht(n_bp: usize) -> Vec<TemplateEntry> {
    let mut t = Vec::with_capacity(if n_bp == 0 { 0 } else { n_bp + 2 * (n_bp - 1) });
    for k in 0..n_bp {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k),
            rest_nm: KL_3HT_RUNG_NM,
        });
    }
    for k in 0..n_bp.saturating_sub(1) {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k + 1),
            rest_nm: KL_3HT_DIAG_A_NM,
        });
        t.push(TemplateEntry {
            a: (Strand::I, k + 1),
            b: (Strand::J, k),
            rest_nm: KL_3HT_DIAG_B_NM,
        });
    }
    t
}

/// A template with intra-half entries added, pinning each half's own length.
///
/// `base` is the cross-half template to append to; `None` uses [`kl_template_deposited`].
/// [`kl_template`]/[`kl_template_deposited`] carry only cross-half distances, which pin the
/// halves to each other but leave each free to compress along its own axis.
///
/// Entries are appended per `tag in (i, j)`, then ascending `d`, then increasing offset;
/// float summation is not associative, so a permuted list does not reproduce the same total.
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
                t.push(TemplateEntry {
                    a: (tag, k),
                    b: (tag, k + d),
                    rest_nm: rest,
                });
            }
        }
    }
    t
}

/// The first `n_bp` base pairs of a template, as a template.
///
/// Keeps constraints whose endpoints both fall inside the first `n_bp` steps.
/// # Errors
/// [`Error::Inconsistent`] when no constraint survives.
pub fn truncate_template(template: &[TemplateEntry], n_bp: usize) -> Result<Vec<TemplateEntry>> {
    let out: Vec<TemplateEntry> = template
        .iter()
        .copied()
        .filter(|t| t.a.1.max(t.b.1) < n_bp)
        .collect();
    if out.is_empty() {
        return Err(Error::Inconsistent(format!(
            "no template constraints survive truncation to {n_bp} bp"
        )));
    }
    Ok(out)
}

/// Separate a template into `(rungs, diagonals)`, both in template order.
///
/// A rung joins the same base-pair index on both strands; a diagonal joins different indices.
#[must_use]
pub fn split_template(template: &[TemplateEntry]) -> (Vec<TemplateEntry>, Vec<TemplateEntry>) {
    let rungs = template
        .iter()
        .copied()
        .filter(|t| t.a.1 == t.b.1)
        .collect();
    let diags = template
        .iter()
        .copied()
        .filter(|t| t.a.1 != t.b.1)
        .collect();
    (rungs, diags)
}

/// How many base pairs a template spans.
#[must_use]
pub fn template_span(template: &[TemplateEntry]) -> usize {
    template
        .iter()
        .map(|t| t.a.1.max(t.b.1))
        .max()
        .map_or(0, |m| m + 1)
}

/// Resolve one template site to a nucleotide index.
#[inline]
fn site(kl: &[(usize, usize)], s: Strand, k: usize) -> usize {
    match s {
        Strand::I => kl[k].0,
        Strand::J => kl[k].1,
    }
}

/// One edge produced by [`apply_template`] or a cage builder.
///
/// A tuple rather than an append onto a model, so the caller controls order; see [`append_edges`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KlEdge {
    /// Lower-index endpoint as emitted (not normalised — edge order is part of the contract).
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
/// Returns edges ready to append to an [`ElasticModel`], in template order.
///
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
            k: k_kl,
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
    /// Cumulative twist: the **unsigned** angle of each rung to rung 1, degrees.
    ///
    /// Compare only against [`KL_REFERENCE_TWIST_DEG`] — the unsigned `arccos` saturates at
    /// 180 deg and cannot distinguish +170 from -170.
    pub twist_deg: Vec<f64>,
}

impl KlGeometry {
    /// Worst rung gap, nm.
    ///
    /// Uses the MAX, never the mean: a mean-distance test can report a partially open loop as closed.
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

/// `|v|` with **plain** arithmetic, matching `numpy.linalg.norm`.
///
/// [`crate::geom::norm`] uses a fused multiply-add and differs from this by up to 1 ulp; near an
/// `acos` argument of 1.0 that is amplified to `~sqrt(eps)`, so [`kl_geometry`]'s twist
/// computation uses this instead.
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

/// Diagnose whether a KL is a proper antiparallel duplex.
///
/// **Check both pair distances and twist** — rungs can sit at the target distance with tens of
/// degrees of twist error.
#[must_use]
pub fn kl_geometry(pos: &Positions, kl: &[(usize, usize)]) -> KlGeometry {
    let pair_distances: Vec<f64> = kl.iter().map(|&(i, j)| dist_np(pos, i, j)).collect();
    let rise_i: Vec<f64> = kl
        .windows(2)
        .map(|w| dist_np(pos, w[0].0, w[1].0))
        .collect();
    let rise_j: Vec<f64> = kl
        .windows(2)
        .map(|w| dist_np(pos, w[0].1, w[1].1))
        .collect();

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
                // PLAIN arithmetic, deliberately not `geom::dot`: its fused multiply-add changes
                // whether `acos` near rung 0 (true value 1.0) returns 0 or a small nonzero value,
                // amplified by `acos` to a `sqrt(eps)`-sized output difference.
                let c = (u[0] * v0[0] + u[1] * v0[1] + u[2] * v0[2]).clamp(-1.0, 1.0);
                c.acos().to_degrees()
            })
            .collect()
    };

    KlGeometry {
        pair_distances,
        rise_i,
        rise_j,
        twist_deg,
    }
}

/// RMS deviation of a KL's twist profile from a formed reference, degrees.
///
/// Below ~5 deg the loop has formed correctly; above ~20 deg it has closed to the right distance
/// in the wrong register.
///
/// Compared over `min(len(twist), len(reference))` entries.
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

/// True when a loop is HINGED — closed at one end, splayed at the other.
///
/// Judged on the **spread** of rung distances (see [`HINGE_SPREAD_NM`]), not on openness.
/// A loop with fewer than 3 pairs is never hinged.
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

/// True when every RUNG of `template` is satisfied within `tol_nm`.
///
/// "Connected" means the halves have met at the right distance; phase may still be wrong.
/// Judged on rungs alone, deliberately, so the test isn't circular with what it gates.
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
/// Returns `(i, j)` with `i < j`, sorted, excluding pairs already in `pairs`.
///
/// A 180-degree kissing loop is one continuous coaxial helix through the A:A bulge, but the
/// dot-bracket calls the bulge nucleotides unpaired, so `build_elastic` gives them no rung/
/// diagonals and severs the elastic network exactly where the stem meets the loop.
///
/// Detection is geometric rather than by sequence, so any non-canonical pair holding a coaxial
/// stack together is found the same way.
///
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
            // Both must be flanked by real pairs: a genuine bulge pair sits
            // INSIDE a helix. Two unpaired nucleotides that merely drift within
            // 1.02 nm of each other in a loop are not a base pair.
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
            // The flanking pairs must themselves be partners, i.e. the candidate
            // continues an existing helix rather than bridging two unrelated
            // strands. This is the test that makes the A:A a STACKED pair.
            if !nb_i
                .iter()
                .any(|a| pmap.get(a).is_some_and(|p| nb_j.contains(p)))
            {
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
/// Rest lengths come from `pos`, so the term is zero in the as-built structure. Idempotent.
/// Returns `(n_added, all_detected_pairs)`.
pub fn add_bulge_pairs(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    k_rung: f64,
) -> (usize, Vec<(usize, usize)>) {
    let found = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let have = normalised_edge_set(model);
    let new: Vec<KlEdge> = found
        .iter()
        .copied()
        .filter(|&(i, j)| !have.contains(&(i.min(j), i.max(j))))
        .map(|(i, j)| KlEdge {
            u: i,
            v: j,
            rest_nm: pos.dist(i, j),
            k: k_rung,
        })
        .collect();
    let n = new.len();
    append_edges(model, &new);
    (n, found)
}

/// One rest-length retarget performed by [`correct_bulge_rest`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulgeRestRecord {
    /// Lower endpoint of the retargeted edge.
    pub u: usize,
    /// Upper endpoint.
    pub v: usize,
    /// Rest length before, nm.
    pub before_nm: f64,
    /// Rest length after, nm.
    pub after_nm: f64,
}

/// Retarget over-stretched backbone steps at A:A bulges to library geometry.
///
/// Mutates `model.stretch.rest_len`; returns the records.
///
/// The two backbone steps into a kissing loop are built far wider than a real backbone step;
/// since rest lengths come from built geometry, `K_BACKBONE` pins the bulge there through every
/// relaxation. Invisible in coarse metrics; shows up on atomistic rebuild as over-long O3'-P
/// "bonds" on one side of every bKL.
///
/// Operates on **KL-unit runs**, not isolated bulge nucleotides: within a run the two leading
/// steps get different library lengths and a per-nucleotide scan can't distinguish them, since
/// each bulge nucleotide borders only one of the two steps.
///
/// `bend.l_avg` is untouched: it is computed from `pos0`, independent of `rest_len`.
pub fn correct_bulge_rest(model: &mut ElasticModel, runs: &[Vec<usize>]) -> Vec<BulgeRestRecord> {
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
            if seen.contains(&key) {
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
            model.stretch.rest_len[n] = tgt;
            seen.insert(key);
            recs.push(BulgeRestRecord {
                u: key.0,
                v: key.1,
                before_nm: before,
                after_nm: tgt,
            });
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

/// Find the stem base pair each end of a kissing loop is stacked on.
///
/// Returns one entry per braced step, or empty when no stem is found within `max_gap`
/// nucleotides.
///
/// A kissing loop's terminal base pair continues the stem's helical axis as a base-pair step,
/// but the model has no term for it, leaving the loop to hinge on single-strand bending
/// stiffness where it should be rigid.
///
/// **Matching is by sequence proximity along each strand, never by distance**: the two loops of
/// a formed KL are coaxial and adjacent, so the nearest base pair to one loop's terminus is
/// often from the other loop's stem.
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
            let seed = if side == 0 {
                kl_pairs[end_idx].0
            } else {
                kl_pairs[end_idx].1
            };
            // Walk outward along the backbone for the first paired nucleotide that
            // is NOT part of this kissing loop: that is the stem terminus,
            // trying +1 first, then -1, keeping the first hit.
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
                out.push(StemSite {
                    end_idx,
                    kl_nt: seed,
                    stem_a: a,
                    stem_b: b,
                });
            }
        }
    }
    out
}

/// Lift the four KL-stem brace rest lengths from a FORMED loop in this design.
///
/// Returns the 4-vector `(kl-sa, kl-sb, partner-sa, partner-sb)` of medians, or `None` when the
/// design has no formed loop to learn from.
///
/// Averages over the design's formed loops (all sharing the same A-form interface geometry) to
/// give rest lengths for bracing loops closed by the solver.
///
/// **Sourcing is gated on EVERY rung, not on rung 0** — gating on one rung would admit a merely
/// wide or hinged loop as a template source.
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
        let worst = kp
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0_f64, f64::max);
        if worst > KL_TARGET_NM + SELF_REST_TOL_NM {
            continue;
        }
        for s in kl_stem_pairs(pairs, kp, 12) {
            let partner_nt = if kp[s.end_idx].0 == s.kl_nt {
                kp[s.end_idx].1
            } else {
                kp[s.end_idx].0
            };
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

/// `np.median` — the mean of the two middle elements on an even count.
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

/// Brace each kissing loop to the stem it caps, as a rigid A-form step.
///
/// Adds both cross-diagonals and both same-strand rails per interface, fixing relative position
/// AND orientation (an angle term alone would leave relative twist a zero-energy mode). Returns
/// the number of edges added.
///
/// An open loop (worst rung beyond `KL_TARGET_NM + SELF_REST_TOL_NM`) takes rest lengths from
/// `template_geometry` instead of its own geometry, scaled by `1 / (1 + (dev / 0.02)^2)`; a
/// brace exceeding [`OPEN_BRACE_E_CAP`] is skipped rather than deforming the input.
///
/// Rest lengths come from as-built geometry, so any pre-existing KL-to-stem angle is frozen
/// as-is, not corrected toward A-form.
pub fn add_kl_stem_braces(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    k: f64,
    template_geometry: Option<[f64; 4]>,
    long_scale: f64,
) -> usize {
    let mut have = normalised_edge_set(model);
    // `have` is symmetric on (min, max), so lookups need not try both orderings.
    let mut new: Vec<KlEdge> = Vec::new();

    for kl in kissing_loops {
        let kp = &kl.pairs;
        if kp.len() < 2 {
            continue;
        }
        let worst = kp
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0_f64, f64::max);

        if worst > KL_TARGET_NM + SELF_REST_TOL_NM {
            // OPEN loop: template rests, softened stiffness, or skip entirely.
            let Some(tmpl) = template_geometry else {
                continue;
            };
            for s in kl_stem_pairs(pairs, kp, 12) {
                let partner_nt = if kp[s.end_idx].0 == s.kl_nt {
                    kp[s.end_idx].1
                } else {
                    kp[s.end_idx].0
                };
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
                    let d0 = pos.dist(u, v);
                    if d0 > 3.0 {
                        continue;
                    }
                    let dev = (d0 - tmpl[slot]).abs();
                    let soft = k / (1.0 + (dev / 0.02).powi(2));
                    if 0.5 * soft * dev * dev > OPEN_BRACE_E_CAP {
                        continue;
                    }
                    let scale = if tmpl[slot] > LONG_BRACE_NM {
                        long_scale
                    } else {
                        1.0
                    };
                    new.push(KlEdge {
                        u,
                        v,
                        rest_nm: tmpl[slot],
                        k: soft * scale,
                    });
                    have.insert((u.min(v), u.max(v)));
                }
            }
            continue;
        }

        // FORMED loop: caps two hairpin stems, one per side; bracing both stems chains all three into one rigid unit.
        for s in kl_stem_pairs(pairs, kp, 12) {
            let partner_nt = if kp[s.end_idx].0 == s.kl_nt {
                kp[s.end_idx].1
            } else {
                kp[s.end_idx].0
            };
            for (u, v) in [
                (s.kl_nt, s.stem_a),
                (s.kl_nt, s.stem_b),
                (partner_nt, s.stem_a),
                (partner_nt, s.stem_b),
            ] {
                if have.contains(&(u.min(v), u.max(v))) {
                    continue;
                }
                let d = pos.dist(u, v);
                if d > 3.0 {
                    // Not a real contact; skip rather than pin.
                    continue;
                }
                let scale = if d > LONG_BRACE_NM { long_scale } else { 1.0 };
                new.push(KlEdge {
                    u,
                    v,
                    rest_nm: d,
                    k: k * scale,
                });
                have.insert((u.min(v), u.max(v)));
            }
        }
    }

    let n = new.len();
    append_edges(model, &new);
    n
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
            .filter(|&x| {
                kl_nt
                    .iter()
                    .map(|&y| x.abs_diff(y))
                    .min()
                    .is_some_and(|m| m < 6)
            })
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
/// Differs from [`half_runs`]: keeps a half of any length >= 6, and is the run
/// list [`correct_bulge_rest`] must use since per-bulge windows can't distinguish
/// the short leading step from the long one.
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
            .filter(|&x| {
                kl_nt
                    .iter()
                    .map(|&y| x.abs_diff(y))
                    .min()
                    .is_some_and(|m| m < 6)
            })
            .collect();
        let allnt: Vec<usize> = {
            let mut s: BTreeSet<usize> = kl_nt.iter().copied().collect();
            s.extend(near);
            s.into_iter().collect()
        };
        // Group by strand, not by contiguity. A half is contiguous except that
        // its outer A:A member can be separated from the KL pairs by the
        // loop-out, which is unpaired and so absent from both sets.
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
/// The unit's own pairs must be excluded from the terminal-pair search, or the
/// search returns a pair made of the loop's own nucleotides and welds it to itself.
/// When a half is its own whole segment, the anchor is the next stack along the
/// strand, found by walking outward in index to the first pair in a different segment.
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
            let half: HashSet<usize> = kl
                .pairs
                .iter()
                .map(|&(a, b)| if side == 0 { a } else { b })
                .collect();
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
            let near: Vec<usize> = (lo..=u_max + 4)
                .filter_map(|i| owner.get(&i).copied())
                .collect();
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
                // The half is its own whole segment. Walk outward in index for the
                // first pair in a different segment — the helix the loop actually
                // caps. On a tie, the inward (`min - step`) side wins.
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
                unit.iter()
                    .map(|&i| bp.0.abs_diff(i))
                    .min()
                    .unwrap_or(usize::MAX)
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
/// Returns `(pinned, released)`, both sorted. Pins pseudoknot rung members and A:A
/// bulge members; releases any remaining unpaired flank between the bulge and the
/// first rung. A half with no detectable bulge stays fully pinned.
#[must_use]
pub fn kl_unit_pinned_members(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    unit: &[usize],
) -> (Vec<usize>, Vec<usize>) {
    let rung: HashSet<usize> = kissing_loops
        .iter()
        .flat_map(|kl| kl.pairs.iter().flat_map(|&(a, b)| [a, b]))
        .collect();
    let bnt: HashSet<usize> = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM)
        .into_iter()
        .flat_map(|(a, b)| [a, b])
        .collect();
    let us: Vec<usize> = {
        let s: BTreeSet<usize> = unit.iter().copied().collect();
        s.into_iter().collect()
    };
    let pinned: Vec<usize> = us
        .iter()
        .copied()
        .filter(|i| rung.contains(i) || bnt.contains(i))
        .collect();
    let released: Vec<usize> = us
        .iter()
        .copied()
        .filter(|i| !rung.contains(i) && !bnt.contains(i))
        .collect();
    if pinned.is_empty() {
        return (us, Vec::new());
    }
    (pinned, released)
}

/// What [`add_kl_fixture`] / [`add_kl_half_rigid`] report back.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CageReport {
    /// Edges appended.
    pub n_edges: usize,
    /// Unpaired flank members left out of the cage (`kl_release_flank`).
    pub n_flank_released: usize,
}

/// Weld every KL unit to the terminal base pairs of the stem it caps.
///
/// `release_flank` controls whether unpaired flank members are excluded from the
/// weld set (see [`kl_unit_pinned_members`]).
///
/// Every weld is satisfied at `pos` by construction, so this stores no strain in
/// the built structure. Do not close the stem-to-loop register gap by re-resting
/// these welds; that trades the junction fix for stem strain or clashes — the gap
/// must be closed where the unit is posed, not where the stem is welded.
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
) -> CageReport {
    let sites = kl_fixture_sites(pos, pairs, kissing_loops, segments, n_terminal);
    let mut have = normalised_edge_set(model);
    let mut new: Vec<KlEdge> = Vec::new();
    let mut n_released = 0usize;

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
                have.insert((u, v));
                new.push(KlEdge {
                    u,
                    v,
                    rest_nm: pos.dist(u, v),
                    k: k * scale,
                });
            }
        }
    }
    let n_edges = new.len();
    append_edges(model, &new);
    CageReport {
        n_edges,
        n_flank_released: n_released,
    }
}

/// Lock each KL half to its own built (motif) conformation.
///
/// An open half is left internally floppy by [`add_kl_stem_braces`] (which uses
/// `only_formed` so a travelling loop isn't welded shut across the interface); this
/// adds all intra-half distances at their BUILT separation, keeping a half's shape
/// while the two halves stay free to travel, rotate and register. Rest lengths come
/// from `pos`, so the term reads exactly zero at built geometry and stores no strain.
///
/// Locking the halves can push mis-registration into the pose, which [`KLPoseTerm`]
/// is responsible for closing.
///
/// Must run BEFORE any force-capped term: that sizes `max_dev` to the edge list, and
/// appending edges after leaves it short, failing with a broadcast error.
pub fn add_kl_half_rigid(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    k: f64,
    gap_open_nm: f64,
    all_halves: bool,
    release_flank: bool,
) -> CageReport {
    let runs = half_runs(pos, pairs, kissing_loops);
    if runs.is_empty() {
        return CageReport::default();
    }

    // EVERY half, not just the open ones: a KL is a rigid motif on the end of a
    // flexible helix regardless of whether the loop has paired yet.
    let mut target_nt: HashSet<usize> = HashSet::new();
    for kl in kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let worst = kl
            .pairs
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0_f64, f64::max);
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

    for run in &runs {
        let mut idx: Vec<usize> = run.iter().copied().filter(|&i| i < n).collect();
        if idx.len() < 4 || !idx.iter().any(|i| target_nt.contains(i)) {
            continue;
        }
        if release_flank {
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
                have.insert((a, b));
                new.push(KlEdge {
                    u: a,
                    v: b,
                    rest_nm: pos.dist(a, b),
                    k,
                });
            }
        }
    }
    let n_edges = new.len();
    append_edges(model, &new);
    CageReport {
        n_edges,
        n_flank_released: n_released,
    }
}

// ─── model mutation helpers ─────────────────────────────────────────────────

/// Every edge on the model as a normalised `(min, max)` pair.
fn normalised_edge_set(model: &ElasticModel) -> HashSet<(usize, usize)> {
    model
        .stretch
        .edges
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect()
}

/// Append edges, keeping **all four** per-edge arrays the same length.
///
/// Forgetting to extend `max_dev` here surfaces as a broadcast error only once some
/// other term has created a `max_dev` array.
///
/// New edges are appended as **uncapped** (`inf`), so these braces are purely harmonic.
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
    /// The loop's assignment key.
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

/// The per-loop KL-formed metric.
///
/// A twist-register test with a 5 deg tolerance, not a distance test: correct rung
/// spacing can still show open. Judge on gap and twist error, never the boolean alone.
///
/// Reporting uses the **mean** rung distance; openness elsewhere uses the max.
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
                kl.pairs
                    .iter()
                    .map(|&(i, j)| pos_relaxed.dist(i, j))
                    .sum::<f64>()
                    / kl.pairs.len() as f64
            };
            let err = twist_error_with(pos_relaxed, &kl.pairs, reference);
            let worst = kl
                .pairs
                .iter()
                .map(|&(i, j)| pos_built.dist(i, j))
                .fold(0.0_f64, f64::max);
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

/// Central-difference gradient check, shared by the term tests.
///
/// Reports the worst error relative to the largest gradient component over the
/// probe, not per-coordinate: at an exact minimum a per-coordinate ratio is
/// meaningless since both values sit at the noise floor.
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
            fds.push((
                i,
                d,
                (energy_gradient(&pp).0 - energy_gradient(&pm).0) / (2.0 * h),
            ));
        }
    }

    // Scale on the larger of the analytic and finite-difference magnitudes:
    // scaling on the analytic magnitude alone would let an all-zero analytic
    // gradient score a perfect 0.0 relative error against any finite difference.
    let scale = fds
        .iter()
        .map(|&(i, d, fd)| fd.abs().max(g[i * 3 + d].abs()))
        .fold(0.0_f64, f64::max);
    if scale < 1e-12 {
        return 0.0; // genuinely flat over the probe: nothing to check
    }
    fds.iter()
        .map(|&(i, d, fd)| (fd - g[i * 3 + d]).abs() / scale)
        .fold(0.0_f64, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::dist;

    /// Axial stagger between the two strands of the synthetic loop, nm.
    /// Zero stagger gives `diagA == diagB` exactly, carrying no register information.
    const STAGGER_NM: f64 = 0.30;

    /// A synthetic 6-bp KL duplex: two helical strands at radius `r`, twisting
    /// `0.35 rad` per step, with strand `j` staggered `stagger` along the axis.
    fn synthetic_kl_staggered(stagger: f64) -> (Positions, Vec<(usize, usize)>) {
        let n = 6;
        let rise = 0.51;
        let r = 0.5 * KL_TARGET_NM;
        let mut rows = Vec::new();
        // strand i: indices 0..6
        for k in 0..n {
            let th = 0.35 * k as f64;
            rows.push([-r * th.cos(), -r * th.sin(), rise * k as f64]);
        }
        // strand j: indices 6..12, paired with i at the same k, staggered in z
        for k in 0..n {
            let th = 0.35 * k as f64;
            rows.push([r * th.cos(), r * th.sin(), rise * k as f64 + stagger]);
        }
        let pos = Positions::from_rows(&rows);
        let pairs: Vec<(usize, usize)> = (0..n).map(|k| (k, n + k)).collect();
        (pos, pairs)
    }

    fn synthetic_kl() -> (Positions, Vec<(usize, usize)>) {
        synthetic_kl_staggered(STAGGER_NM)
    }

    #[test]
    fn template_has_sixteen_entries_six_rungs_and_two_diagonal_families() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert_eq!(t.len(), 16, "6 rungs + 5 + 5 diagonals");
        let (rungs, diags) = split_template(&t);
        assert_eq!(rungs.len(), 6);
        assert_eq!(diags.len(), 10);
        // The two families must be interleaved A, B, A, B, ... in template order.
        for (n, d) in diags.iter().enumerate() {
            if n % 2 == 0 {
                assert_eq!(d.b.1, d.a.1 + 1, "family A is (i,k)-(j,k+1)");
            } else {
                assert_eq!(d.a.1, d.b.1 + 1, "family B is (i,k+1)-(j,k)");
            }
        }
    }

    #[test]
    fn the_two_diagonal_families_differ_which_is_the_handedness() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        let (_, diags) = split_template(&t);
        let a: Vec<f64> = diags.iter().step_by(2).map(|d| d.rest_nm).collect();
        let b: Vec<f64> = diags.iter().skip(1).step_by(2).map(|d| d.rest_nm).collect();
        let mean_a = a.iter().sum::<f64>() / a.len() as f64;
        let mean_b = b.iter().sum::<f64>() / b.len() as f64;
        assert!(
            (mean_a - mean_b).abs() > 0.1,
            "diagonal families must differ; got {mean_a} vs {mean_b}. \
             A symmetric template has no chirality and leaves twist a free mode."
        );
    }

    #[test]
    fn a_mirror_image_lifts_the_identical_template() {
        // A reflection is an isometry, so it preserves every pairwise distance and
        // `kl_template` cannot see it; the 16 constraints encode strand register, not handedness.
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        let mirrored =
            Positions::from_rows(&pos.rows().map(|r| [r[0], -r[1], r[2]]).collect::<Vec<_>>());
        let tm = kl_template(&mirrored, &kl);
        for (a, b) in t.iter().zip(&tm) {
            assert!((a.rest_nm - b.rest_nm).abs() < 1e-15);
        }
    }

    #[test]
    fn the_diagonals_are_the_only_channel_that_carries_strand_stagger() {
        // Flip the sign of the axial stagger: rung lengths are unchanged, so a rungs-only
        // restraint can't tell the registers apart, while the two diagonal families exchange values.
        let (p_plus, kl) = synthetic_kl_staggered(STAGGER_NM);
        let (p_minus, _) = synthetic_kl_staggered(-STAGGER_NM);
        let (r_plus, d_plus) = split_template(&kl_template(&p_plus, &kl));
        let (r_minus, d_minus) = split_template(&kl_template(&p_minus, &kl));

        for (a, b) in r_plus.iter().zip(&r_minus) {
            assert!(
                (a.rest_nm - b.rest_nm).abs() < 1e-14,
                "rungs are blind to the stagger: {} vs {}",
                a.rest_nm,
                b.rest_nm
            );
        }
        for n in (0..d_plus.len()).step_by(2) {
            assert!(
                (d_plus[n].rest_nm - d_minus[n + 1].rest_nm).abs() < 1e-14,
                "flipping the stagger must swap family A entry {n} with family B"
            );
        }
        // With zero stagger the two families collapse onto each other, i.e. the
        // template carries no register information at all.
        let (p_flat, _) = synthetic_kl_staggered(0.0);
        let (_, d_flat) = split_template(&kl_template(&p_flat, &kl));
        for n in (0..d_flat.len()).step_by(2) {
            assert!((d_flat[n].rest_nm - d_flat[n + 1].rest_nm).abs() < 1e-14);
        }
    }

    #[test]
    fn apply_template_resolves_sites_and_preserves_order() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        let e = apply_template_default(&kl, &t).unwrap();
        assert_eq!(e.len(), 16);
        for (n, ed) in e.iter().enumerate() {
            assert!((dist(pos.row(ed.u), pos.row(ed.v)) - t[n].rest_nm).abs() < 1e-12);
            assert_eq!(ed.k, K_KL_PHYSICAL);
        }
        // rung 0 must join fwd[0] with its antiparallel partner
        assert_eq!((e[0].u, e[0].v), kl[0]);
    }

    #[test]
    fn apply_template_errors_when_the_loop_is_shorter_than_the_template() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert!(apply_template_default(&kl[..4], &t).is_err());
        // ...and succeeds once truncated, which is what a mixed-length design needs.
        let t4 = truncate_template(&t, 4).unwrap();
        assert_eq!(t4.len(), 4 + 3 + 3);
        assert!(apply_template_default(&kl[..4], &t4).is_ok());
    }

    #[test]
    fn truncate_template_errors_when_nothing_survives() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert!(truncate_template(&t, 0).is_err());
    }

    #[test]
    fn twist_error_is_zero_against_the_profile_the_loop_itself_measures() {
        let (pos, kl) = synthetic_kl();
        let g = kl_geometry(&pos, &kl);
        assert!(twist_error_with(&pos, &kl, &g.twist_deg).abs() < 1e-12);
        assert_eq!(g.twist_deg[0], 0.0, "rung 1 is the reference, so exactly 0");
        assert_eq!(g.pair_distances.len(), 6);
        assert_eq!(g.rise_i.len(), 5);
    }

    #[test]
    fn twist_error_compares_only_the_overlapping_prefix() {
        let (pos, kl) = synthetic_kl();
        // A 4-bp loop scored against the 6-entry default uses 4 entries.
        let e4 = twist_error(&pos, &kl[..4]);
        let g4 = kl_geometry(&pos, &kl[..4]);
        let want: f64 = (0..4)
            .map(|i| (g4.twist_deg[i] - KL_REFERENCE_TWIST_DEG[i]).powi(2))
            .sum::<f64>()
            / 4.0;
        assert!((e4 - want.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn openness_uses_the_max_gap_not_the_mean() {
        // A partially zipped loop: first pairs formed, last splayed. The mean
        // reports it closed; the max does not.
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            let gap = 1.0 + 0.28 * k as f64; // 1.00 .. 2.40 nm
            rows.push([gap, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let kl: Vec<(usize, usize)> = (0..6).map(|k| (k, 6 + k)).collect();
        let g = kl_geometry(&pos, &kl);
        assert!(
            (g.mean_gap_nm() - KL_TARGET_NM).abs() < 0.72,
            "the mean is misleadingly close to target"
        );
        assert!(g.max_gap_nm() > 2.3, "the max sees the splayed end");
        assert!(g.spread_nm() > HINGE_SPREAD_NM);
        assert!(
            is_hinged(&pos, &kl),
            "closed at one end, splayed at the other"
        );
    }

    #[test]
    fn a_uniformly_open_loop_is_not_hinged_and_keeps_its_diagonals() {
        // A uniformly open loop: rungs-only closes it at 82.5 deg of twist error,
        // so it must keep its diagonals.
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([2.65 - 0.072 * k as f64, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let kl: Vec<(usize, usize)> = (0..6).map(|k| (k, 6 + k)).collect();
        assert!((kl_geometry(&pos, &kl).spread_nm() - 0.36).abs() < 1e-9);
        assert!(!is_hinged(&pos, &kl));
    }

    #[test]
    fn a_two_pair_loop_is_never_hinged() {
        let (pos, kl) = synthetic_kl();
        assert!(
            !is_hinged(&pos, &kl[..2]),
            "fewer than 3 pairs: Python returns False"
        );
    }

    #[test]
    fn template_is_connected_judges_rungs_only() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert!(template_is_connected(&pos, &kl, &t, PHASE_LOCK_TOL_NM));
        // Break a diagonal only, by rotating one strand about the rung axis: the
        // rungs still measure right, so the gate must still say connected.
        let mut rows: Vec<Vec3> = pos.rows().collect();
        for k in 0..6 {
            let r = rows[6 + k];
            rows[6 + k] = [r[0], r[1], r[2] + 0.0];
        }
        assert!(template_is_connected(
            &Positions::from_rows(&rows),
            &kl,
            &t,
            PHASE_LOCK_TOL_NM
        ));
        // ...and a loop shorter than the rung span is not connected.
        assert!(!template_is_connected(
            &pos,
            &kl[..3],
            &t,
            PHASE_LOCK_TOL_NM
        ));
    }

    #[test]
    fn deposited_template_is_more_asymmetric_than_a_coarse_lift() {
        let t = kl_template_deposited(6);
        assert_eq!(t.len(), 16);
        let asym = KL_DEPOSITED_DIAG_A_NM - KL_DEPOSITED_DIAG_B_NM;
        assert!((asym - 0.579).abs() < 1e-9, "deposited asymmetry 0.579 nm");
        let (pos, kl) = synthetic_kl();
        let c = kl_template(&pos, &kl);
        let (_, cd) = split_template(&c);
        let coarse_asym = cd[0].rest_nm - cd[1].rest_nm;
        assert!(
            coarse_asym.abs() < asym,
            "the coarse lift is less asymmetric, i.e. underwound"
        );
    }

    #[test]
    fn median_matches_numpy_on_even_counts() {
        assert!((median(&mut [1.0, 2.0, 3.0, 4.0]) - 2.5).abs() < 1e-15);
        assert!((median(&mut [3.0, 1.0, 2.0]) - 2.0).abs() < 1e-15);
        assert!(median(&mut []).is_nan());
    }

    #[test]
    fn mode_first_max_breaks_ties_toward_the_smaller_index() {
        assert_eq!(mode_first_max(&[3, 3, 7, 7]), 3);
        assert_eq!(mode_first_max(&[9, 4, 4]), 4);
    }

    #[test]
    fn kl_formed_reports_gap_closed_and_register_wrong_as_not_formed() {
        // Every rung at target, twist profile flat: a distance test passes but the
        // metric must not.
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([KL_TARGET_NM, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let kl = KissingLoop::from_ranges("x", (0, 5), (6, 11), f64::NAN, 1.0);
        // from_ranges pairs antiparallel, so rebuild the parallel list this
        // synthetic geometry describes.
        let mut flat = kl.clone();
        flat.pairs = (0..6).map(|k| (k, 6 + k)).collect();
        let rep = kl_formed_report(&pos, &pos, &[flat], &KL_REFERENCE_TWIST_DEG, 5.0);
        assert!(
            (rep[0].mean_distance_ang - 10.222).abs() < 1e-9,
            "gap is at target"
        );
        assert!(rep[0].twist_error_deg > 90.0, "but the register is flat");
        assert!(!rep[0].formed);
        assert_eq!(kl_formed_count(&rep), (0, 1));
    }
}
