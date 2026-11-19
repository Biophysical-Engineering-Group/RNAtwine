//! Runs the PDB export placement passes in order, then the repairs.
//!
//! Passes run stacks first, then neighbor-anchored passes, then coarse
//! placements, then repairs; each pass claims only nucleotides no earlier
//! pass took, so reordering passes changes ownership of contested nucleotides.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::RelaxationCase;

use rnatwine_core::config::CrossoverUnit;

use crate::aform_unit;
use crate::akl_unit::{self, AklReport};
use crate::crossover_unit::{self, CrossoverUnitReport};
use crate::error::{Error, Result};
use crate::hih_unit;
use crate::kl::{self, KlPlacement, KlRefit};
use crate::kl120_unit;
use crate::par;
use crate::place::{self, Placed, StackChainFit, StackFit, StackJoin};
use crate::repair::{self, ClosureReport, LinkageRecord};
use crate::residues::{self, Residue};
use crate::seq::RandomSequenceReport;

/// Knobs on [`export`].
#[derive(Debug, Clone, PartialEq)]
pub struct ExportOptions {
    /// Run the backbone closure pass.
    pub close_bonds: bool,
    /// Rigidly refit each whole-KL body before closure.
    pub kl_refit: bool,
    /// Leave `false`: overlaps are a cost of the junction correction (see [`kl::place_kl_rigid`]),
    /// not a bug to relax away; a GUI must not surface this as a checkbox.
    pub kl_relax_ends: bool,
    /// Invert the stack bend axis. **Not a modeling option — leave `false`**; a test hook a
    /// GUI must not surface.
    pub stack_axis_flip: bool,
    /// Seed for the pair-consistent random sequence filling N/K placeholders. `None` gives all
    /// G: every pyrimidine gets a purine ring and a wrong C1'-N1 bond.
    pub random_sequence_seed: Option<u64>,
    /// How crossover linkages are closed: the deposit-prior refit with the phosphate
    /// rotation as fallback (default), or the rotation alone (legacy).
    pub crossover_unit: CrossoverUnit,
    /// Register each KL half against the deposited motif's site order, so loop and caged flank
    /// nucleotides take the matching library residues; off, the residues are laid on in order.
    pub kl_flank_motif: bool,
    /// Open heavy-atom overlaps after placement and closure; see [`crate::relief`]. On
    /// by default. Off leaves the structure exactly as the closure passes left it.
    pub steric_relief: bool,
    /// Residues whose atoms are given rather than built: an imported motif locked at its
    /// geometry ([`crate::place::place_graft`]). Empty for a pyFuRNAce design.
    pub grafts: Vec<crate::place::Graft>,
    /// An imported design's residues outside its stems, as read ([`crate::place::SourceAtoms`]):
    /// a run whose sites still fit the input is placed from them over any template, and a run
    /// no template places always is. `None` for a pyFuRNAce design or an oxRNA configuration.
    pub loop_source: Option<crate::place::SourceAtoms>,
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
            kl_flank_motif: true,
            steric_relief: true,
            grafts: Vec::new(),
            loop_source: None,
        }
    }
}

/// Wall-clock cost of each export stage on the calling thread, milliseconds. `stage_sum` is
/// reported beside `total_ms`, not asserted equal (report construction and clones differ).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ExportTimings {
    /// Residue library, chain table and variant table.
    pub library_ms: f64,
    /// The helical-stack fit pass, including the seam-spanned stack definition.
    pub stacks_ms: f64,
    /// Short paired runs, KL units, A:A bulges, loop-outs, hairpins and linkers.
    pub motifs_ms: f64,
    /// The rigid whole-KL refit.
    pub refit_ms: f64,
    /// The deposit-prior crossover closure, plus its `settle` re-measure.
    pub crossover_ms: f64,
    /// The backbone closure pass.
    pub closure_ms: f64,
    /// The crossover linkage repair.
    pub linkage_ms: f64,
    /// The all-atom steric relief pass.
    pub relief_ms: f64,
    /// [`export`] end to end.
    pub total_ms: f64,
    /// Sequence resolution. Filled by [`export_pdb`] only.
    pub sequence_ms: f64,
    /// The PDB writer. Filled by [`export_pdb`] only.
    pub write_ms: f64,
    /// Backbone defects, O3'-P statistics, residue roles, steric contacts and
    /// crossover bond angles. Filled by [`export_pdb`] only.
    pub measure_ms: f64,
    /// [`export_pdb`] end to end, filled by [`export_pdb`] only; on the [`write_placed_pdb`] path
    /// the write-and-measure call alone (see `placement_reused`).
    pub pdb_total_ms: f64,
    /// `true` when the placement stages above were reused rather than re-run.
    pub placement_reused: bool,
}

impl ExportTimings {
    /// Sum of the stages [`export`] itself times.
    #[must_use]
    pub fn stage_sum_ms(&self) -> f64 {
        self.library_ms
            + self.stacks_ms
            + self.motifs_ms
            + self.refit_ms
            + self.crossover_ms
            + self.closure_ms
            + self.linkage_ms
            + self.relief_ms
    }

    /// One line per timed level: the placement stages, then the whole-file stages.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let pct =
            |v: f64| if self.pdb_total_ms > 0.0 { 100.0 * v / self.pdb_total_ms } else { 0.0 };
        // A reused placement's stage figures belong to a different call, so they get no
        // percentage against this one's total.
        if self.placement_reused {
            return vec![
                format!(
                    "export timing: total {:.0} ms = measure {:.0} ({:.0}%) + write {:.0} \
                     ({:.0}%); the placement was REUSED, not re-run",
                    self.pdb_total_ms,
                    self.measure_ms,
                    pct(self.measure_ms),
                    self.write_ms,
                    pct(self.write_ms),
                ),
                format!(
                    "  reused stages (paid earlier): library {:.0} | stacks {:.0} | motifs \
                     {:.0} | kl refit {:.0} | crossover {:.0} | closure {:.0} | linkage {:.0} \
                     | relief {:.0} | sequence {:.0} | stage sum {:.0} ms",
                    self.library_ms,
                    self.stacks_ms,
                    self.motifs_ms,
                    self.refit_ms,
                    self.crossover_ms,
                    self.closure_ms,
                    self.linkage_ms,
                    self.relief_ms,
                    self.sequence_ms,
                    self.stage_sum_ms(),
                ),
            ];
        }
        vec![
            format!(
                "export timing: total {:.0} ms = placement {:.0} ({:.0}%) + closure/repair {:.0} \
                 ({:.0}%) + relief {:.0} ({:.0}%) + measure {:.0} ({:.0}%) + write {:.0} ({:.0}%)",
                self.pdb_total_ms,
                self.library_ms + self.stacks_ms + self.motifs_ms + self.refit_ms,
                pct(self.library_ms + self.stacks_ms + self.motifs_ms + self.refit_ms),
                self.crossover_ms + self.closure_ms + self.linkage_ms,
                pct(self.crossover_ms + self.closure_ms + self.linkage_ms),
                self.relief_ms,
                pct(self.relief_ms),
                self.measure_ms,
                pct(self.measure_ms),
                self.write_ms,
                pct(self.write_ms),
            ),
            format!(
                "  stages: library {:.0} | stacks {:.0} | motifs {:.0} | kl refit {:.0} | \
                 crossover {:.0} | closure {:.0} | linkage {:.0} | relief {:.0} | sequence {:.0} \
                 | stage sum {:.0} of export {:.0} ms",
                self.library_ms,
                self.stacks_ms,
                self.motifs_ms,
                self.refit_ms,
                self.crossover_ms,
                self.closure_ms,
                self.linkage_ms,
                self.relief_ms,
                self.sequence_ms,
                self.stage_sum_ms(),
                self.total_ms,
            ),
        ]
    }
}

/// Everything [`export`] measured.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportReport {
    pub n_nt: usize,
    /// Claimed by the helical-stack pass.
    pub n_from_stacks: usize,
    /// Claimed by the short-paired-run pass.
    pub n_from_short_runs: usize,
    /// Short runs placed.
    pub n_short_runs: usize,
    /// Claimed by the rigid whole-KL pass.
    pub n_kl_units: usize,
    /// Claimed by the seven-pair (KL120) unit pass, [`crate::kl120_unit`].
    pub n_kl120_units: usize,
    /// Claimed by the hand-in-hand unit pass, [`crate::hih_unit`].
    pub n_hih_units: usize,
    /// Claimed by the A-form pass, [`crate::aform_unit`].
    pub n_aform_units: usize,
    /// A:A bulges placed.
    pub n_aa_bulges: usize,
    /// Loop-outs placed.
    pub n_loop_outs: usize,
    /// Claimed by the hairpin-motif pass.
    pub n_from_loops: usize,
    /// Claimed by the generic linker pass. **Nonzero is normal**: check KL coverage via
    /// `n_kl_units` against `kl_unit_runs`, never this count.
    pub n_from_linkers: usize,
    /// Leftover runs placed from an imported design's own atoms instead of the linker.
    pub n_from_input: usize,
    /// Template-placed residues of an imported design replaced by its own atoms, their sites
    /// still fitting the input ([`crate::place::SOURCE_FIT_TOL_ANG`]).
    pub n_input_over_templates: usize,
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
    /// Per-stack chained fits.
    pub stack_chain: Vec<StackChainFit>,
    /// Every backbone step crossing a piece boundary inside a chained stack, and whether the
    /// chain broke there.
    pub stack_joins: Vec<StackJoin>,
    /// Exporter stacks after seam spanning: `(n_bp, n_segments_joined)`; above one, the stack
    /// spans that many design-coaxial seams plus one.
    pub stack_runs: Vec<(usize, usize)>,
    /// Where a coarse segment was cut into two exporter stacks because both strands end at
    /// that step: `(last pair before, first pair after)`, in stack order. Empty unless the
    /// design numbers two duplexes so their pairs run on ([`place::cut_at_double_nicks`]).
    pub stack_cuts: Vec<((usize, usize), (usize, usize))>,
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
    /// The alpha-kissing-loop unit pass's report; `ran = false` when no alpha loop was placed.
    pub akl_unit: AklReport,
    /// The steric relief pass's report; `ran = false` under `steric_relief = false`.
    pub relief: crate::relief::ReliefReport,
    /// Wall-clock cost per stage. The `export_pdb`-only fields are zero when
    /// [`export`] was called directly.
    pub timings: ExportTimings,
}

/// One stack's placement, kept in its own slot so the merge order is the stack order
/// rather than the order the fits finished in.
struct StackPlacement {
    at: place::Placed,
    fit: Vec<StackFit>,
    chain: Vec<StackChainFit>,
    joins: Vec<StackJoin>,
}

/// Place one exporter stack, reading and writing only its own segment (which makes the stack
/// pass safe to fan out). The stack is split on turning and every join pinned, so a curved
/// stack comes out as one continuous helix; see [`place::stack_chain`].
///
/// # Errors: propagates the duplex builder and the bend fit.
fn fit_one_stack(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    opts: &ExportOptions,
) -> Result<StackPlacement> {
    let (at, fit, chain, joins) = place::stack_chain(seg, pos_ang, seq, lib, opts.stack_axis_flip)?;
    Ok(StackPlacement { at, fit, chain: chain.into_iter().collect(), joins })
}

pub fn export(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    opts: &ExportOptions,
) -> Result<(Placed, ExportReport)> {
    // `NoObserver` never stops, so the `None` arm cannot be reached.
    let out = export_observed(case, pos_ang, seq, opts, &mut crate::progress::NoObserver)?;
    out.ok_or_else(|| Error::Inconsistent("NoObserver cannot cancel an export".into()))
}

/// [`export`] with a [`crate::progress::Observer`] watching its stages. `Ok(None)` when the
/// observer asked to stop; bit-identical to [`export`] otherwise.
///
/// # Errors: as [`export`].
#[allow(clippy::too_many_lines)]
pub fn export_observed(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    opts: &ExportOptions,
    obs: &mut dyn crate::progress::Observer,
) -> Result<Option<(Placed, ExportReport)>> {
    use crate::progress::{Control, Stage};
    let t_start = std::time::Instant::now();
    let mut mark = std::time::Instant::now();
    // Elapsed since the previous call, restarting the clock: one `lap()` per stage
    // boundary, in stage order.
    let mut lap = || {
        let d = mark.elapsed().as_secs_f64() * 1.0e3;
        mark = std::time::Instant::now();
        d
    };
    let mut timings = ExportTimings::default();
    let lib = residues::rnalib()?;
    let chains = residues::library_chains(residues::RNA_LIB_FULL_PDB, None)?;
    let variants = residues::library_variants(residues::RNA_LIB_FULL_PDB)?;
    let n = pos_ang.len();
    timings.library_ms = lap();
    if obs.on_stage(Stage::Library) == Control::Stop {
        return Ok(None);
    }

    // ── 1. helical stacks ───────────────────────────────────────────────────
    let mut placed = Placed::new();
    let mut fit: Vec<StackFit> = Vec::new();
    let mut chain: Vec<StackChainFit> = Vec::new();
    let mut joins: Vec<StackJoin> = Vec::new();
    // The exporter's stacks are the coarse model's segments, one run each, cut where both
    // strands end at one step (`place::cut_at_double_nicks`).
    let mut stack_cuts: Vec<((usize, usize), (usize, usize))> = Vec::new();
    let mut runs: Vec<(Vec<(usize, usize)>, usize)> = Vec::new();
    for s in &case.segments {
        let parts = place::cut_at_double_nicks(s, &case.strands);
        for w in parts.windows(2) {
            if let (Some(&before), Some(&after)) = (w[0].last(), w[1].first()) {
                stack_cuts.push((before, after));
            }
        }
        runs.extend(parts.into_iter().map(|p| (p, 1usize)));
    }
    let stack_runs: Vec<(usize, usize)> = runs.iter().map(|(r, k)| (r.len(), *k)).collect();
    // One fan-out over the stacks, merged in stack order: each fit reads only shared inputs and
    // claims only its own nucleotides, so merging by index keeps the results sequential.
    let fitted =
        par::map_indexed(runs.len(), |k| fit_one_stack(&runs[k].0, pos_ang, seq, &lib, opts));
    for out in fitted {
        let out = out?;
        placed.extend(out.at);
        fit.extend(out.fit);
        chain.extend(out.chain);
        joins.extend(out.joins);
    }
    let n_stack = placed.len();
    timings.stacks_ms = lap();
    if obs.on_stage(Stage::Stacks) == Control::Stop {
        return Ok(None);
    }

    // Runs before the free/linker pass so these nucleotides inherit a helix frame.
    let (short_at, n_short) = place::place_short_paired_runs(case, &placed, pos_ang, seq, &lib)?;
    let n_from_short = short_at.len();
    placed.extend(short_at);

    // Overwrites the stack fit's duplex atoms with real KL geometry where they overlap - intended, hence KL runs after stacks.
    let (ku, mut kl_rep) =
        kl::place_kl_rigid(case, pos_ang, seq, &variants, opts.kl_relax_ends, opts.kl_flank_motif);
    let n_klunit = ku.len();
    placed.extend(ku);
    // Seven-pair loops, which the library unit's register leaves out: the 2BJ2 core.
    let (k120, k120_rep) = kl120_unit::place_kl120_units(case, pos_ang, seq, &lib)?;
    let n_kl120 = k120.len();
    let k120_nt: BTreeSet<usize> = k120.keys().copied().collect();
    placed.extend(k120);
    kl_rep.extend(k120_rep);
    // Hand-in-hand loops, which the library unit lays as a plain run: the 7JQQ interface.
    let (hih, hih_rep) = hih_unit::place_hih_units(case, pos_ang, seq, &lib)?;
    let n_hih = hih.len();
    let hih_nt: BTreeSet<usize> = hih.keys().copied().collect();
    placed.extend(hih);
    kl_rep.extend(hih_rep);
    // Loops on the A-form family, which no deposit unit describes: one stack each, as a stem.
    let (af, af_rep) = aform_unit::place_aform_units(case, pos_ang, |seg| {
        fit_one_stack(seg, pos_ang, seq, &lib, opts).map(|p| p.at)
    })?;
    let n_aform = af.len();
    placed.extend(af);
    kl_rep.extend(af_rep);

    // Before the bulge, hairpin and linker passes, which would otherwise claim the
    // connector's loop; after the KL units, which own any nucleotide they share.
    let akl_ctx = akl_unit::AklContext::of(case);
    let (akl_at, akl_rep) = akl_unit::place_akl_units(&akl_ctx, &placed, seq, &lib)?;
    placed.extend(akl_at);

    // Imported motifs locked at their geometry: after the stacks and loop units, which keep
    // their own residues, and before the loop and linker passes, which would rebuild these.
    let mut grafted = std::collections::BTreeSet::new();
    // A grafted residue whose atoms carry another base than the design (an input read under a
    // replaced sequence) gets the design's base on its own glycosidic frame.
    let retype = |got: Placed| -> Placed {
        got.into_iter()
            .map(|(i, a)| match seq.get(i).map(char::to_ascii_uppercase) {
                Some(w @ ('A' | 'C' | 'G' | 'U')) => (i, place::retype_in_frame(&a, w, &lib)),
                _ => (i, a),
            })
            .collect()
    };
    for g in &opts.grafts {
        let got = retype(place::place_graft(g, &placed, pos_ang));
        grafted.extend(got.keys().copied());
        placed.extend(got);
    }

    // ── 4. bulges and loop-outs ─────────────────────────────────────────────
    let aa =
        kl::place_aa_bulges(case, &placed, pos_ang, seq, &lib, &variants, opts.kl_flank_motif)?;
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
    // A free run that spans a molecule boundary is two runs: anchoring one half on the other's
    // neighbours would place it against a nucleotide it is not bonded to.
    let runs_free: Vec<Vec<usize>> =
        place::contiguous_runs(&free).iter().flat_map(|r| case.strands.split_run(r)).collect();
    for r in runs_free {
        let (i, j) = (case.strands.prev(r[0]), case.strands.next(r[r.len() - 1]));
        let closed = matches!((i, j), (Some(i), Some(j)) if paired.get(&i) == Some(&j));
        if let (true, Some(i), Some(j)) = (closed, i, j) {
            let got = place::place_hairpin(&r, (i, j), &placed, &chains, pos_ang, seq, &lib);
            if !got.is_empty() {
                n_loop += got.len();
                placed.extend(got);
                continue;
            }
        }
        leftover.push(r);
    }
    let mut n_other = 0usize;
    let mut n_input = 0usize;
    let mut from_input = std::collections::BTreeSet::new();
    for r in &leftover {
        // An imported design's run, carried from its atoms by the run's sites and its flanks'.
        if let Some(src) =
            opts.loop_source.as_ref().filter(|s| r.iter().all(|i| s.residues.contains_key(i)))
        {
            let g = place::source_graft(src, r, &case.strands, false);
            let got = retype(place::place_graft(&g, &placed, pos_ang));
            if got.len() == r.len() {
                n_input += got.len();
                from_input.extend(got.keys().copied());
                placed.extend(got);
                continue;
            }
        }
        let got = place::place_linker(
            r,
            case.strands.prev(r[0]),
            case.strands.next(r[r.len() - 1]),
            pos_ang,
            seq,
            &placed,
            &lib,
        )?;
        n_other += got.len();
        placed.extend(got);
    }
    timings.motifs_ms = lap();
    if obs.on_stage(Stage::Motifs) == Control::Stop {
        return Ok(None);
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
    // An imported design's loops where their sites still sit as read (before a relax, all of
    // them): its own atoms over the templates, after the refit so nothing moves them.
    let mut n_over = 0usize;
    if let Some(src) = &opts.loop_source {
        // A seven-pair core the import never read as one body (a join, or a loop the relax
        // reshaped) keeps the 2BJ2 atoms; one still sitting as read gets the input's own.
        let k120_own = kl120_unit::cores_off_source(case, &k120_nt, &src.built_ang, pos_ang);
        let hih_own = hih_unit::cores_off_source(case, &hih_nt, &src.built_ang, pos_ang);
        let idx: Vec<usize> = src
            .residues
            .keys()
            .copied()
            .filter(|i| {
                *i < n && !grafted.contains(i) && !k120_own.contains(i) && !hih_own.contains(i)
            })
            .collect();
        let runs: Vec<Vec<usize>> =
            place::contiguous_runs(&idx).iter().flat_map(|r| case.strands.split_run(r)).collect();
        for r in runs {
            let sites = place::run_with_flanks(&r, &case.strands);
            let then: Vec<Vec3> =
                sites.iter().filter_map(|&i| src.built_ang.get(i).copied()).collect();
            let now: Vec<Vec3> = sites.iter().filter_map(|&i| pos_ang.get(i).copied()).collect();
            if place::fit_residual(&then, &now) > place::SOURCE_FIT_TOL_ANG {
                continue;
            }
            let got = retype(place::place_graft(
                &place::source_graft(src, &r, &case.strands, true),
                &placed,
                pos_ang,
            ));
            if got.len() == r.len() {
                n_over += got.keys().filter(|i| !from_input.contains(*i)).count();
                placed.extend(got);
            }
        }
    }
    timings.refit_ms = lap();
    if obs.on_stage(Stage::Refit) == Control::Stop {
        return Ok(None);
    }

    // ── 7a. crossover linkage from the deposit prior ─────────────────────────
    // Before the closure pass, so a step the fit closes is left alone by it.
    let mut cx_rep = CrossoverUnitReport::default();
    if opts.crossover_unit == CrossoverUnit::Deposit {
        let targets = crossover_unit::library_targets()?;
        cx_rep = crossover_unit::close_crossovers(&mut placed, case, &targets);
    }
    timings.crossover_ms = lap();
    if obs.on_stage(Stage::Crossover) == Control::Stop {
        return Ok(None);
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
        let (list, crep) = repair::close_backbone(list, case.strands.starts());
        for (i, r) in list.into_iter().enumerate() {
            if let Some(r) = r {
                placed.insert(i, r);
            }
        }
        closure = crep;
    }
    timings.closure_ms = lap();
    if obs.on_stage(Stage::Closure) == Control::Stop {
        return Ok(None);
    }

    // ── 8. crossover linkage ────────────────────────────────────────────────
    let (n_link, link_recs) = repair::repair_crossover_linkage(&mut placed, case, (1.45, 1.75));
    timings.linkage_ms = lap();
    if obs.on_stage(Stage::Linkage) == Control::Stop {
        return Ok(None);
    }

    // ── 9. all-atom steric relief ───────────────────────────────────────────
    // Last, so it works on the delivered geometry, and before `settle`, so the
    // crossover records report the O3'-P the file carries.
    let relief = if opts.steric_relief {
        // Grafted residues are measured geometry around what the model does not see (a ligand):
        // relief moves the rest around them. The 2BJ2 cores are not held: a mismatch the design
        // puts in a loop (a G.G) clashes on the unit's pair geometry until relief moves it.
        match crate::relief::relieve_holding(&mut placed, seq, &lib, &case.strands, &grafted, obs) {
            Some(r) => r,
            None => return Ok(None),
        }
    } else {
        crate::relief::off()
    };
    timings.relief_ms = lap();
    if obs.on_stage(Stage::Relief) == Control::Stop {
        return Ok(None);
    }
    crossover_unit::settle(&mut cx_rep, &placed);
    timings.crossover_ms += lap();
    timings.total_ms = t_start.elapsed().as_secs_f64() * 1.0e3;

    let report = ExportReport {
        n_nt: n,
        n_from_stacks: n_stack,
        n_from_short_runs: n_from_short,
        n_short_runs: n_short,
        n_kl_units: n_klunit,
        n_kl120_units: n_kl120,
        n_hih_units: n_hih,
        n_aform_units: n_aform,
        n_aa_bulges: n_aa,
        n_loop_outs: n_lo,
        n_from_loops: n_loop,
        n_from_linkers: n_other,
        n_from_input: n_input,
        n_input_over_templates: n_over,
        n_placed: placed.len(),
        n_kl_refit: n_refit,
        n_closed: closure.n_adjusted,
        n_unreachable: closure.n_unreachable,
        n_linkage_repaired: n_link,
        n_linkage_broken: link_recs.len(),
        n_stacks: stack_runs.len(),
        stack_fit: fit,
        stack_runs,
        stack_cuts,
        stack_chain: chain,
        stack_joins: joins,
        kl_report: kl_rep,
        kl_refit: refit_rep,
        closure,
        linkage: link_recs,
        crossover_unit: cx_rep,
        akl_unit: akl_rep,
        relief,
        timings,
    };
    Ok(Some((placed, report)))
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
    /// Heavy-atom contacts on the coordinates written, with the role-pair breakdown.
    pub steric: crate::steric::StericReport,
    /// Restrained bond-angle statistics of the crossover steps, on the same coordinates.
    pub angles: crate::steric::AngleStats,
    /// Per-nucleotide role, parallel to the design's nucleotides; the breakdown's key.
    pub roles: Vec<crate::steric::Role>,
}

/// Resolves the sequence by preference: `.top` beside `.dat`, then the
/// design's `Sequence:` block, then a random pair-consistent draw.
///
/// An assembly's `.top` and `.txt` are the design's, one copy; its copies are laid out one
/// after another (`AssemblyPlan::layout`), so one copy's letters are repeated for each copy of
/// the design. A copy with letters of its own (`AssemblyPlan::copy_sequences`: declared, or
/// its own design's) then takes them, whatever the other copies' source; a copy of another
/// design with none takes the random pair-consistent draw's.
///
/// # Errors: never - `Result` is kept for a future stricter policy.
pub fn resolve_sequence(
    case: &RelaxationCase,
    top_text: Option<&str>,
    txt_text: Option<&str>,
    n_expected: usize,
    seed: Option<u64>,
) -> Result<(Vec<char>, SequenceSource)> {
    let (mut seq, source) = resolve_design_sequence(case, top_text, txt_text, n_expected, seed)?;
    if let Some(a) = case.assembly.as_ref().filter(|a| a.layout.total() == seq.len()) {
        for (&k, letters) in &a.copy_sequences {
            seq[a.layout.range(k)].copy_from_slice(letters);
        }
        let bare: Vec<usize> =
            a.copy_designs.keys().copied().filter(|k| !a.copy_sequences.contains_key(k)).collect();
        if let (false, Some(seed)) = (bare.is_empty(), seed) {
            let (draw, _) = crate::seq::random_sequence(case, seed, 0.5);
            for k in bare {
                let r = a.layout.range(k);
                seq[r.clone()].copy_from_slice(&draw[r]);
            }
        }
    }
    Ok((seq, source))
}

/// What the copies with letters of their own took, for the export's sequence line: which copies,
/// and how many declared pairs with an end in one of them are neither Watson-Crick nor G-U under
/// `seq`. `None` when no copy declares letters.
#[must_use]
pub fn copy_sequence_note(case: &RelaxationCase, seq: &[char]) -> Option<String> {
    let a = case.assembly.as_ref().filter(|a| !a.copy_sequences.is_empty())?;
    let own =
        |i: usize| !a.layout.is_empty() && a.copy_sequences.contains_key(&a.layout.copy_of(i));
    let pairs_ok = |x: char, y: char| {
        matches!(
            (x, y),
            ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G') | ('G', 'U') | ('U', 'G')
        )
    };
    let bad = case
        .pairs
        .iter()
        .filter(|&&(i, j)| own(i) || own(j))
        .filter(|&&(i, j)| match (seq.get(i), seq.get(j)) {
            (Some(&x), Some(&y)) => !pairs_ok(x, y),
            _ => false,
        })
        .count();
    let keys: Vec<String> = a.copy_sequences.keys().map(ToString::to_string).collect();
    Some(format!(
        "copies {} their own letters ([[assembly.copy]]); {bad} declared pair(s) with an end in them \
         neither Watson-Crick nor G-U",
        keys.join(", ")
    ))
}

/// The design's letters for every copy, before any copy's own: [`resolve_sequence`]'s
/// preference order.
fn resolve_design_sequence(
    case: &RelaxationCase,
    top_text: Option<&str>,
    txt_text: Option<&str>,
    n_expected: usize,
    seed: Option<u64>,
) -> Result<(Vec<char>, SequenceSource)> {
    // The design's own copies and its length; a copy of another design is filled with `N`
    // here and takes its own letters in [`resolve_sequence`].
    let plan = case.assembly.as_ref().filter(|a| a.copies > 1 && a.layout.total() == n_expected);
    let copies = plan.and_then(|a| {
        let first = (0..a.copies).find(|k| !a.copy_designs.contains_key(k))?;
        Some((a, a.layout.len(first)))
    });
    let fit = |s: Vec<char>| -> Option<Vec<char>> {
        if s.len() == n_expected {
            return Some(s);
        }
        match copies {
            Some((a, n1)) if s.len() == n1 => Some(
                (0..a.copies)
                    .flat_map(|k| {
                        if a.copy_designs.contains_key(&k) {
                            vec!['N'; a.layout.len(k)]
                        } else {
                            s.clone()
                        }
                    })
                    .collect(),
            ),
            _ => None,
        }
    };
    if let Some(t) = top_text {
        if let Some(s) = fit(crate::seq::read_sequence(t)) {
            return Ok((s, SequenceSource::Topology));
        }
    }
    if let Some(t) = txt_text {
        let one = copies.map_or(n_expected, |(_, n1)| n1);
        let block = crate::seq::sequence_block(t, n_expected)
            .or_else(|| crate::seq::sequence_block(t, one));
        if let Some(s) = block.and_then(fit) {
            return Ok((s, SequenceSource::TxtSequenceBlock));
        }
    }
    match seed {
        Some(seed) => {
            let (s, rep) = crate::seq::random_sequence(case, seed, 0.5);
            Ok((s, SequenceSource::RandomPairConsistent(Box::new(rep))))
        }
        // The all-G path is WRONG; reachable only with no seed.
        None => Ok((vec!['G'; n_expected], SequenceSource::AllG)),
    }
}

/// A finished placement, kept so a PDB can be written from it without placing again. It
/// carries the coordinates it was placed from, which the write path measures against.
#[derive(Debug, Clone, PartialEq)]
pub struct PlacedStructure {
    /// The coarse coordinates the placement read, Angstrom.
    pub pos_ang: Vec<Vec3>,
    pub placed: Placed,
    pub report: ExportReport,
    /// The sequence the placement used.
    pub seq: Vec<char>,
    /// Where that sequence came from.
    pub seq_source: SequenceSource,
}

/// Run every placement pass for a design, stopping short of the file: the expensive half
/// of [`export_pdb`]. Write from a held [`PlacedStructure`] with [`write_placed_pdb`].
///
/// # Errors: [`Error::Inconsistent`] when `pos_ang`'s coordinate count disagrees with
/// `case`'s topology; otherwise propagates [`export`].
pub fn place_for_pdb(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    top_text: Option<&str>,
    txt_text: Option<&str>,
    opts: &ExportOptions,
) -> Result<PlacedStructure> {
    let out = place_for_pdb_observed(
        case,
        pos_ang,
        top_text,
        txt_text,
        opts,
        &mut crate::progress::NoObserver,
    )?;
    out.ok_or_else(|| Error::Inconsistent("NoObserver cannot cancel a placement".into()))
}

/// [`place_for_pdb`] with a [`crate::progress::Observer`] watching its stages; `Ok(None)` when
/// the observer asked to stop.
///
/// # Errors: as [`place_for_pdb`].
pub fn place_for_pdb_observed(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    top_text: Option<&str>,
    txt_text: Option<&str>,
    opts: &ExportOptions,
    obs: &mut dyn crate::progress::Observer,
) -> Result<Option<PlacedStructure>> {
    if pos_ang.len() != case.pos_built.len() {
        return Err(Error::Inconsistent(format!(
            "coordinate count {} does not match the topology's {} — are these \
             coordinates of a DIFFERENT design?",
            pos_ang.len(),
            case.pos_built.len()
        )));
    }
    let t_seq = std::time::Instant::now();
    let (seq, seq_source) =
        resolve_sequence(case, top_text, txt_text, pos_ang.len(), opts.random_sequence_seed)?;
    let sequence_ms = t_seq.elapsed().as_secs_f64() * 1.0e3;
    let Some((placed, mut report)) = export_observed(case, pos_ang, &seq, opts, obs)? else {
        return Ok(None);
    };
    report.timings.sequence_ms = sequence_ms;
    Ok(Some(PlacedStructure { pos_ang: pos_ang.to_vec(), placed, report, seq, seq_source }))
}

/// Write an already-placed structure as a PDB, and measure what was written: the only writer,
/// so a reused placement writes byte-identical output. Sets `ExportTimings::placement_reused`.
///
/// # Errors: [`Error::Inconsistent`] when `ps` was placed against a different topology;
/// otherwise propagates the writer and the crossover target library.
pub fn write_placed_pdb(
    case: &RelaxationCase,
    ps: &PlacedStructure,
    out_path: impl AsRef<std::path::Path>,
    title: &str,
) -> Result<ExportPdbReport> {
    if ps.pos_ang.len() != case.pos_built.len() {
        return Err(Error::Inconsistent(format!(
            "this placement holds {} coordinates and the topology has {} — it was \
             placed against a DIFFERENT design",
            ps.pos_ang.len(),
            case.pos_built.len()
        )));
    }
    let t_start = std::time::Instant::now();
    let mut mark = std::time::Instant::now();
    let mut lap = || {
        let d = mark.elapsed().as_secs_f64() * 1.0e3;
        mark = std::time::Instant::now();
        d
    };
    let n = ps.pos_ang.len();
    let atoms: Vec<Option<Residue>> = (0..n).map(|i| ps.placed.get(&i).cloned()).collect();
    // One chain per strand, and no O3'-P measured across a boundary: the step there is
    // numbering, not a bond, and scoring it would price a defect that does not exist.
    let breaks = case.strands.starts();
    // `.cif` selects mmCIF, the only faithful choice for a large assembly: PDB chain, residue
    // and atom serial fields clamp or wrap.
    let out_path = out_path.as_ref();
    let want_cif = out_path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("cif"));
    let n_atoms = if want_cif {
        crate::write::write_cif(out_path, &atoms, &ps.seq, breaks, title, &BTreeMap::new())?
    } else {
        crate::write::write_pdb(out_path, &atoms, &ps.seq, breaks, title, &BTreeMap::new())?
    };
    let write_ms = lap();
    let (steps, bad) = repair::backbone_defects(&atoms, breaks, 0.15);
    let (median, in_tol) = repair::o3p_statistics(&steps);
    // Measured on the atoms as written, after every placement and repair pass.
    let roles = crate::steric::residue_roles(case, &ps.pos_ang);
    let steric = crate::steric::contacts(&atoms, &roles, &case.strands);
    let angles =
        crate::steric::crossover_angle_stats(&atoms, case, &crossover_unit::library_targets()?);
    let mut rep = ps.report.clone();
    rep.timings.write_ms = write_ms;
    rep.timings.measure_ms = lap();
    rep.timings.pdb_total_ms = t_start.elapsed().as_secs_f64() * 1.0e3;
    rep.timings.placement_reused = true;

    Ok(ExportPdbReport {
        export: rep,
        seq: ps.seq.clone(),
        seq_source: ps.seq_source.clone(),
        n_atoms,
        o3p_median_ang: median,
        o3p_in_tolerance: in_tol,
        n_backbone_defects: bad.len(),
        steric,
        angles,
        roles,
    })
}

/// Writes an atomistic PDB for a design without running a relaxation: [`place_for_pdb`] then
/// [`write_placed_pdb`], timed as one call.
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
    let t_start = std::time::Instant::now();
    let ps = place_for_pdb(case, pos_ang, top_text, txt_text, opts)?;
    let mut out = write_placed_pdb(case, &ps, out_path, title)?;
    // One call, so the placement is this call's own cost.
    out.export.timings.placement_reused = false;
    out.export.timings.pdb_total_ms = t_start.elapsed().as_secs_f64() * 1.0e3;
    Ok(out)
}

#[cfg(test)]
#[path = "tests/export.rs"]
mod tests;

/// Nucleotides no pass placed. Empty on a healthy export.
#[must_use]
pub fn unplaced(placed: &Placed, n: usize) -> Vec<usize> {
    let have: BTreeSet<usize> = placed.keys().copied().collect();
    (0..n).filter(|i| !have.contains(i)).collect()
}
