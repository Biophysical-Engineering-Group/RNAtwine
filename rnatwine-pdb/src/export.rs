//! Runs the PDB export placement passes in order, then the repairs.
//!
//! Passes run stacks first, then neighbour-anchored passes, then coarse
//! placements, then repairs; each pass claims only nucleotides no earlier
//! pass took, so reordering passes changes ownership of contested nucleotides.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::RelaxationCase;

use rnatwine_core::config::CrossoverUnit;

use crate::crossover_unit::{self, CrossoverUnitReport, InternalTargets};
use crate::error::{Error, Result};
use crate::kl::{self, KlPlacement, KlRefit};
use crate::place::{self, Placed, StackFit, STACK_ARC_MAX_BP};
use crate::repair::{self, ClosureReport, LinkageRecord};
use crate::residues::{self, Residue};
use crate::seq::RandomSequenceReport;

/// Knobs on [`export`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExportOptions {
    /// Run the backbone closure pass.
    pub close_bonds: bool,
    /// Rigidly refit each whole-KL body before closure.
    pub kl_refit: bool,
    /// **RETRACTED — leave `false`.** Overlaps are a cost of the junction
    /// correction (see [`kl::place_kl_rigid`]), not a bug to relax away.
    /// A GUI must not surface this as a checkbox.
    pub kl_relax_ends: bool,
    /// Invert the stack bend axis. **Not a modelling option — leave `false`.**
    /// Exists so a parity test can attribute a coordinate deviation to the
    /// bend-axis sign ambiguity; a GUI must not surface it.
    pub stack_axis_flip: bool,
    /// Seed for the pair-consistent random sequence filling N/K placeholders.
    /// `None` restores the all-G behaviour — every pyrimidine gets a purine
    /// ring and a wrong C1'-N1 bond, kept only for bug-for-bug comparison.
    pub random_sequence_seed: Option<u64>,
    /// How crossover linkages are closed: the deposit-prior refit with the phosphate
    /// rotation as fallback (default), or the rotation alone (legacy).
    pub crossover_unit: CrossoverUnit,
}

impl Default for ExportOptions {
    fn default() -> Self {
        Self {
            close_bonds: true,
            kl_refit: true,
            kl_relax_ends: false,
            stack_axis_flip: false,
            random_sequence_seed: Some(0),
            crossover_unit: CrossoverUnit::Deposit,
        }
    }
}

impl ExportOptions {
    /// The defaults the Python references were generated under: the phosphate rotation
    /// alone at crossovers. Parity tests build on it; it is not the adopted export.
    #[must_use]
    pub fn legacy_python() -> Self {
        Self { crossover_unit: CrossoverUnit::Rotate, ..Self::default() }
    }
}

/// Everything [`export`] measured.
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
    /// Claimed by the generic linker pass. **Nonzero is normal.** KL coverage
    /// must be checked via `n_kl_units` against `kl_unit_runs`, never inferred
    /// from this count.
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
    /// The deposit-prior crossover closure's report; empty (`n_steps = 0`) under
    /// `CrossoverUnit::Rotate`.
    pub crossover_unit: CrossoverUnitReport,
}

/// Full-atom coordinates for a whole design, in one call.
///
/// # Errors: propagates the residue library, duplex builder, and `apply_bend`.
#[allow(clippy::too_many_lines)]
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
        // Long stacks are split before fitting - the grid search fails silently on one that curves too much; pieces target ~11 bp, cut on step boundaries.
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

    // Runs before the free/linker pass so these nucleotides inherit a helix frame.
    let (short_at, n_short) = place::place_short_paired_runs(case, &placed, pos_ang, seq, &lib)?;
    let n_from_short = short_at.len();
    placed.extend(short_at);

    // Overwrites stack_atoms duplex atoms with real KL geometry where they overlap - intended, hence KL runs after stacks.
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
    // Runs before closure so the closure pass works on the improved poses.
    let mut n_refit = 0usize;
    let mut refit_rep: Vec<KlRefit> = Vec::new();
    if opts.kl_refit {
        let bodies = kl::kl_bodies(case, pos_ang);
        let (moved, rep) = kl::refit_kl_bodies(&placed, pos_ang, &bodies);
        n_refit = moved.len();
        refit_rep = rep;
        placed.extend(moved);
    }

    // ── 7a. crossover linkage from the deposit prior ─────────────────────────
    // Before the closure pass, so a step the fit closes is left alone by it and a step
    // the fit rejects is handled exactly as before.
    let mut cx_rep = CrossoverUnitReport::default();
    if opts.crossover_unit == CrossoverUnit::Deposit {
        let monomer = residues::monomer_primed(&lib, 'G')?;
        let targets = InternalTargets::from_monomer(&monomer).ok_or_else(|| {
            Error::Library("the monomer library lacks an atom the crossover fit restrains".into())
        })?;
        cx_rep = crossover_unit::close_crossovers(&mut placed, case, &targets);
    }

    // Bases stay where the helix/motifs put them; only the backbone bends to close junctions.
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
    crossover_unit::settle(&mut cx_rep, &placed);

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
        crossover_unit: cx_rep,
    };
    Ok((placed, report))
}

/// Where the exported sequence came from.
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

/// Resolves the sequence by preference: `.top` beside `.dat`, then the
/// design's `Sequence:` block, then a random pair-consistent draw.
///
/// # Errors: never - `Result` is kept for a future stricter policy.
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
        // The all-G path is WRONG; kept only so a bug-for-bug comparison is
        // possible.
        None => Ok((vec!['G'; n_expected], SequenceSource::AllG)),
    }
}

/// Writes an atomistic PDB for a design, without running a relaxation.
///
/// # Errors: [`Error::Inconsistent`] when `pos_ang`'s coordinate count disagrees with `case`'s topology (a different design); otherwise propagates [`export`] and the writer.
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
    let (seq, seq_source) =
        resolve_sequence(case, top_text, txt_text, pos_ang.len(), opts.random_sequence_seed)?;
    let (placed, rep) = export(case, pos_ang, &seq, opts)?;

    let atoms: Vec<Option<Residue>> = (0..pos_ang.len()).map(|i| placed.get(&i).cloned()).collect();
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
