//! The export driver: the placement passes in order, then the repairs.
//!
//! Python: `io/pdb.py::export` and `export_pdb`.
//!
//! # The order is the algorithm
//!
//! Helical stacks first — they carry most of the structure and every other
//! placement references them. Then the passes that need a placed neighbour to
//! anchor against, then the ones that only need a coarse coordinate, then the
//! repairs. Each pass may claim only nucleotides no earlier pass took, so
//! reordering two passes silently changes which one owns a contested
//! nucleotide.

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::RelaxationCase;

use crate::error::{Error, Result};
use crate::kl::{self, KlPlacement, KlRefit};
use crate::place::{self, Placed, StackFit, STACK_ARC_MAX_BP};
use crate::repair::{self, ClosureReport, LinkageRecord};
use crate::residues::{self, Residue};
use crate::seq::RandomSequenceReport;

/// Knobs on [`export`]. Python: `export`'s keyword arguments.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExportOptions {
    /// Run the backbone closure pass. Python default `True`.
    pub close_bonds: bool,
    /// Rigidly refit each whole-KL body before closure. Python default `True`.
    pub kl_refit: bool,
    /// **RETRACTED — leave `false`.** See [`kl::place_kl_rigid`]: it fixes
    /// overlaps by breaking flanking-nucleotide-to-rung bonds instead, taking
    /// backbone in-tolerance from 97.1% to 94.7% on 6HBC. Overlaps are a cost of
    /// the junction correction, not a bug to relax away.
    ///
    /// Exposed only because it cannot default on if it is a field with a
    /// `Default` of `false`; a GUI must not surface it as a checkbox.
    pub kl_relax_ends: bool,
    /// Invert the stack bend axis. **Not a modelling option — leave `false`.**
    ///
    /// `stack_atoms` bends each helical piece about its leading principal axis,
    /// whose sign an SVD does not determine. This flag exists solely so the
    /// parity test can attribute a coordinate deviation to that ambiguity, by
    /// exporting under both signs and checking each atom matches Python under
    /// one of them. A GUI must not surface it.
    pub stack_axis_flip: bool,
    /// Seed for the pair-consistent random sequence used when a design carries
    /// N/K placeholders. `None` restores the all-G behaviour, which gives every
    /// pyrimidine position a purine ring and a wrong C1'-N1 glycosidic bond —
    /// so it is wrong, and is kept only for bug-for-bug comparison.
    pub random_sequence_seed: Option<u64>,
}

impl Default for ExportOptions {
    fn default() -> Self {
        Self {
            close_bonds: true,
            kl_refit: true,
            kl_relax_ends: false,
            stack_axis_flip: false,
            random_sequence_seed: Some(0),
        }
    }
}

/// Everything [`export`] measured. Python: the `report` dict.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportReport {
    /// Nucleotides in the design.
    pub n_nt: usize,
    /// Claimed by the helical-stack pass.
    pub n_from_stacks: usize,
    /// Claimed by the short-paired-run pass.
    pub n_from_short_runs: usize,
    /// Short runs placed.
    pub n_short_runs: usize,
    /// Claimed by the rigid whole-KL pass.
    pub n_kl_units: usize,
    /// A:A bulges placed.
    pub n_aa_bulges: usize,
    /// Loop-outs placed.
    pub n_loop_outs: usize,
    /// Claimed by the hairpin-motif pass.
    pub n_from_loops: usize,
    /// Claimed by the generic linker pass. **Nonzero is normal** — these are
    /// unpaired nucleotides with no library motif. KL coverage must be checked
    /// per design via `n_kl_units` against `kl_unit_runs`, never inferred from
    /// this count.
    pub n_from_linkers: usize,
    /// Placed in total.
    pub n_placed: usize,
    /// Bodies moved by the rigid refit.
    pub n_kl_refit: usize,
    /// Backbone steps the closure pass adjusted.
    pub n_closed: usize,
    /// Steps the closure pass could not reach.
    pub n_unreachable: usize,
    /// Crossover linkages rebuilt into tolerance.
    pub n_linkage_repaired: usize,
    /// Crossover steps found broken.
    pub n_linkage_broken: usize,
    /// Helical stacks in the design.
    pub n_stacks: usize,
    /// Per-piece stack fits.
    pub stack_fit: Vec<StackFit>,
    /// Per-KL placement diagnostics.
    pub kl_report: Vec<KlPlacement>,
    /// Per-body refit diagnostics.
    pub kl_refit: Vec<KlRefit>,
    /// The closure pass's own report.
    pub closure: ClosureReport,
    /// Per-step linkage decisions.
    pub linkage: Vec<LinkageRecord>,
}

/// Full-atom coordinates for a whole design, in one call.
///
/// Python: `io/pdb.py::export`. Returns `(atoms_by_index, report)`.
///
/// # Errors
///
/// Propagates the residue library, the duplex builder and `apply_bend`.
#[allow(clippy::too_many_lines)] // mirrors Python's `export` pass for pass
pub fn export(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    opts: &ExportOptions,
) -> Result<(Placed, ExportReport)> {
    let lib = residues::rnalib()?;
    let chains = residues::library_chains(residues::RNA_LIB_FULL_PDB, None)?;
    let variants = residues::library_variants(residues::RNA_LIB_FULL_PDB)?;
    let n = pos_ang.len();

    // ── 1. helical stacks ───────────────────────────────────────────────────
    let mut placed = Placed::new();
    let mut fit: Vec<StackFit> = Vec::new();
    for seg in &case.segments {
        // A long stack must be split before fitting: a single circular arc
        // cannot follow a helix that curves substantially, and the grid search
        // fails SILENTLY. Pieces target ~11 bp (one helical turn) and are cut on
        // base-pair-step boundaries.
        let mut pieces: Vec<&[(usize, usize)]> = vec![&seg[..]];
        if seg.len() > STACK_ARC_MAX_BP {
            let npc = seg.len().div_ceil(STACK_ARC_MAX_BP);
            let size = seg.len().div_ceil(npc);
            let cut: Vec<&[(usize, usize)]> = (0..npc)
                .map(|k| &seg[k * size..((k + 1) * size).min(seg.len())])
                .filter(|p| p.len() >= 4)
                .collect();
            if !cut.is_empty() {
                pieces = cut;
            }
        }
        for pc in pieces {
            let (at, f) = place::stack_atoms(pc, pos_ang, seq, &lib, opts.stack_axis_flip)?;
            placed.extend(at);
            if let Some(f) = f {
                fit.push(f);
            }
        }
    }
    let n_stack = placed.len();

    // ── 2. short paired runs ────────────────────────────────────────────────
    // Before the free/linker pass, so those nucleotides are claimed with an
    // inherited helix frame instead of no frame at all.
    let (short_at, n_short) = place::place_short_paired_runs(case, &placed, pos_ang, seq, &lib)?;
    let n_from_short = short_at.len();
    placed.extend(short_at);

    // ── 3. kissing loops, as rigid library units ────────────────────────────
    // This overwrites `stack_atoms` duplex atoms with real KL geometry where the
    // two overlap — intended, and the reason the KL pass runs after the stacks
    // rather than before them.
    let (ku, kl_rep) = kl::place_kl_rigid(case, pos_ang, seq, &variants, opts.kl_relax_ends);
    let n_klunit = ku.len();
    placed.extend(ku);

    // ── 4. bulges and loop-outs ─────────────────────────────────────────────
    let aa = kl::place_aa_bulges(case, &placed, pos_ang, seq, &lib, &variants)?;
    let n_aa = aa.len();
    placed.extend(aa);
    let lo = place::place_loop_outs(&placed, pos_ang, seq, &lib)?;
    let n_lo = lo.len();
    placed.extend(lo);

    // ── 5. hairpins, then everything else ───────────────────────────────────
    let mut paired: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in &case.pairs {
        paired.insert(a, b);
        paired.insert(b, a);
    }
    let free: Vec<usize> = (0..n).filter(|i| !placed.contains_key(i)).collect();
    let mut n_loop = 0usize;
    let mut leftover: Vec<Vec<usize>> = Vec::new();
    for r in place::contiguous_runs(&free) {
        let (i, j) = (r[0].checked_sub(1), r[r.len() - 1] + 1);
        let closed = i.is_some_and(|i| paired.get(&i) == Some(&j));
        if closed {
            let got = place::place_hairpin(
                &r,
                (i.expect("checked"), j),
                &placed,
                &chains,
                pos_ang,
                seq,
                &lib,
            );
            if !got.is_empty() {
                n_loop += got.len();
                placed.extend(got);
                continue;
            }
        }
        leftover.push(r);
    }
    let mut n_other = 0usize;
    for r in &leftover {
        let got = place::place_linker(
            r,
            r[0].checked_sub(1),
            Some(r[r.len() - 1] + 1),
            pos_ang,
            seq,
            &placed,
            &lib,
        )?;
        n_other += got.len();
        placed.extend(got);
    }

    // ── 6. whole-KL rigid refit, BEFORE closure ─────────────────────────────
    // So the closure pass works on the improved poses. Measured upstream: worst
    // flanking bond 12.41 -> 8.08 A, bad bonds 31 -> 24, at the cost of the bond
    // median rising 1.60 -> 1.80 A.
    let mut n_refit = 0usize;
    let mut refit_rep: Vec<KlRefit> = Vec::new();
    if opts.kl_refit {
        let bodies = kl::kl_bodies(case, pos_ang);
        let (moved, rep) = kl::refit_kl_bodies(&placed, pos_ang, &bodies);
        n_refit = moved.len();
        refit_rep = rep;
        placed.extend(moved);
    }

    // ── 7. backbone closure ─────────────────────────────────────────────────
    // Bases are where the helix and the motifs put them; only the flexible
    // backbone turns to reach across junctions. Python records, on Nanopore_bKL_2_2:
    // 86% -> 98% of steps within tolerance, with base ring atoms moving 0.00 A.
    let mut closure = ClosureReport {
        n_adjusted: 0,
        n_unreachable: 0,
        unreachable: Vec::new(),
        median_before: None,
        median_after: None,
    };
    if opts.close_bonds {
        let list: Vec<Option<Residue>> = (0..n).map(|i| placed.get(&i).cloned()).collect();
        let (list, crep) = repair::close_backbone(list);
        for (i, r) in list.into_iter().enumerate() {
            if let Some(r) = r {
                placed.insert(i, r);
            }
        }
        closure = crep;
    }

    // ── 8. crossover linkage ────────────────────────────────────────────────
    let (n_link, link_recs) = repair::repair_crossover_linkage(&mut placed, case, (1.45, 1.75));

    let report = ExportReport {
        n_nt: n,
        n_from_stacks: n_stack,
        n_from_short_runs: n_from_short,
        n_short_runs: n_short,
        n_kl_units: n_klunit,
        n_aa_bulges: n_aa,
        n_loop_outs: n_lo,
        n_from_loops: n_loop,
        n_from_linkers: n_other,
        n_placed: placed.len(),
        n_kl_refit: n_refit,
        n_closed: closure.n_adjusted,
        n_unreachable: closure.n_unreachable,
        n_linkage_repaired: n_link,
        n_linkage_broken: link_recs.len(),
        n_stacks: case.segments.len(),
        stack_fit: fit,
        kl_report: kl_rep,
        kl_refit: refit_rep,
        closure,
        linkage: link_recs,
    };
    Ok((placed, report))
}

/// Where the exported sequence came from. Python: `export_pdb`'s `seq_src`.
#[derive(Debug, Clone, PartialEq)]
pub enum SequenceSource {
    /// The `.top` beside the `.dat`.
    Topology,
    /// The design `.txt`'s `Sequence:` block.
    TxtSequenceBlock,
    /// A random pair-consistent draw, because the design is sequence-degenerate.
    RandomPairConsistent(Box<RandomSequenceReport>),
    /// All G — **wrong**, and warned about. Reachable only with
    /// `random_sequence_seed: None`.
    AllG,
}

/// What [`export_pdb`] produced.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportPdbReport {
    /// The placement report.
    pub export: ExportReport,
    /// The resolved sequence.
    pub seq: Vec<char>,
    /// Where it came from.
    pub seq_source: SequenceSource,
    /// Atoms written.
    pub n_atoms: usize,
    /// Median O3'-P over every step, Angstrom.
    pub o3p_median_ang: f64,
    /// Fraction of steps in `(1.45, 1.75)` — **the headline number**.
    pub o3p_in_tolerance: f64,
    /// Steps outside `1.60 +- 0.15`.
    pub n_backbone_defects: usize,
}

/// Resolve the sequence by `export_pdb`'s preference order.
///
/// Python tries, in order: `case.sequence` (which `build_case` never sets, so it
/// is dead), the `.top` beside the `.dat`, the design `.txt`'s `Sequence:`
/// block, a template PDB's residue names, and finally a random pair-consistent
/// draw. The `case.sequence` and template steps are omitted here: the Rust
/// `RelaxationCase` has no `sequence` field, and template mode is not on this
/// crate's adopted path.
///
/// # Errors
///
/// Never — the random fallback always succeeds. `Result` is kept so a future
/// stricter policy (refusing to invent bases) has somewhere to report.
pub fn resolve_sequence(
    case: &RelaxationCase,
    top_text: Option<&str>,
    txt_text: Option<&str>,
    n_expected: usize,
    seed: Option<u64>,
) -> Result<(Vec<char>, SequenceSource)> {
    if let Some(t) = top_text {
        let s = crate::seq::read_sequence(t);
        if s.len() == n_expected {
            return Ok((s, SequenceSource::Topology));
        }
    }
    if let Some(t) = txt_text {
        if let Some(s) = crate::seq::sequence_block(t, n_expected) {
            return Ok((s, SequenceSource::TxtSequenceBlock));
        }
    }
    match seed {
        Some(seed) => {
            let (s, rep) = crate::seq::random_sequence(case, seed, 0.5);
            Ok((s, SequenceSource::RandomPairConsistent(Box::new(rep))))
        }
        // The all-G path is WRONG and Python warns loudly on it; kept only so a
        // bug-for-bug comparison is possible.
        None => Ok((vec!['G'; n_expected], SequenceSource::AllG)),
    }
}

/// Write an atomistic PDB for a design, WITHOUT running a relaxation.
///
/// Python: `io/pdb.py::export_pdb`. The standalone path — hand it a built case
/// and the coordinates to export, and it resolves the sequence, places every
/// atom, writes the file and measures the result.
///
/// `pos_ang` may be the design's own built coordinates or a relaxed set
/// (Python's `positions_from`); the topology comes from `case` either way. This
/// is the app's "export PDB" entry point and it must work from both, since the
/// app can export before or after solving.
///
/// # Errors
///
/// [`Error::Inconsistent`] when the coordinate count disagrees with the
/// topology's — that means `pos_ang` is a configuration of a DIFFERENT design,
/// which would otherwise corrupt every placement silently. Otherwise propagates
/// [`export`] and the writer.
pub fn export_pdb(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    out_path: impl AsRef<std::path::Path>,
    top_text: Option<&str>,
    txt_text: Option<&str>,
    title: &str,
    opts: &ExportOptions,
) -> Result<ExportPdbReport> {
    if pos_ang.len() != case.pos_built.len() {
        return Err(Error::Inconsistent(format!(
            "coordinate count {} does not match the topology's {} — are these \
             coordinates of a DIFFERENT design?",
            pos_ang.len(),
            case.pos_built.len()
        )));
    }
    let (seq, seq_source) = resolve_sequence(
        case,
        top_text,
        txt_text,
        pos_ang.len(),
        opts.random_sequence_seed,
    )?;
    let (placed, rep) = export(case, pos_ang, &seq, opts)?;

    let atoms: Vec<Option<Residue>> = (0..pos_ang.len())
        .map(|i| placed.get(&i).cloned())
        .collect();
    let n_atoms = crate::write::write_pdb(out_path, &atoms, &seq, &[], title, &BTreeMap::new())?;
    let (steps, bad) = repair::backbone_defects(&atoms, &[], 0.15);
    let (median, in_tol) = repair::o3p_statistics(&steps);

    Ok(ExportPdbReport {
        export: rep,
        seq,
        seq_source,
        n_atoms,
        o3p_median_ang: median,
        o3p_in_tolerance: in_tol,
        n_backbone_defects: bad.len(),
    })
}

/// Nucleotides no pass placed. Empty on a healthy export.
#[must_use]
pub fn unplaced(placed: &Placed, n: usize) -> Vec<usize> {
    let have: BTreeSet<usize> = placed.keys().copied().collect();
    (0..n).filter(|i| !have.contains(i)).collect()
}
