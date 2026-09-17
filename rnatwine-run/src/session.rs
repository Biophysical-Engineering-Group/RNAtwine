//! What the shell does when you press a button: find a design's files, solve it
//! off the UI thread, save the run, write a relaxed `.dat`, export a PDB.
//!
//! Headless and unit-tested - nothing here depends on egui.
//!
//! Solving stays single-threaded across designs: parallel gradient reduction
//! would change floating-point summation order that the parity suite depends on.
//!
//! Long-form notes: docs/app.md

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::Receiver;
use std::sync::{mpsc, Arc, Mutex};

use anyhow::{bail, Context, Result};
use rnatwine_core::analysis::report::{check, CheckOptions, RelaxationReport};
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::model::RelaxationCase;
use rnatwine_core::pipeline::{self, AssemblyState, FoldOutcome};
use rnatwine_core::solve::lbfgs::{Control, Observer, Progress as LbfgsProgress};

use crate::runfile::{RampRow, RunFile, Summary};

/// The file triple (plus optional `.top`) that defines a design.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DesignFiles {
    /// Design name, from the stem.
    pub name: String,
    /// `<stem>.dat` — the coordinates.
    pub dat: PathBuf,
    /// `<stem>_forces.txt` — the mutual traps.
    pub forces: PathBuf,
    /// `<stem>.txt` — the structure and pseudoknot block.
    pub txt: PathBuf,
    /// `<stem>.top` — the topology, **optional**. `origami_plus2` has none, and
    /// the export falls back to the `.txt` sequence block or a random
    /// pair-consistent draw.
    pub top: Option<PathBuf>,
}

impl DesignFiles {
    /// Find a design's siblings from any one of its files.
    ///
    /// Missing required files are all named at once, not just the first.
    pub fn discover(picked: &Path) -> Result<Self> {
        let dir = picked.parent().unwrap_or_else(|| Path::new("."));
        let file = picked.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();

        // Strip the extension, then `_forces` if the pick was the forces file.
        let stem = file.rsplit_once('.').map_or(file.as_str(), |(s, _)| s).to_string();
        let stem = stem.strip_suffix("_forces").unwrap_or(&stem).to_string();
        if stem.is_empty() {
            bail!("{} has no filename stem to work from", picked.display());
        }

        let dat = dir.join(format!("{stem}.dat"));
        let forces = dir.join(format!("{stem}_forces.txt"));
        let txt = dir.join(format!("{stem}.txt"));
        let top = dir.join(format!("{stem}.top"));

        let mut missing = Vec::new();
        for (label, p) in
            [("<stem>.dat", &dat), ("<stem>_forces.txt", &forces), ("<stem>.txt", &txt)]
        {
            if !p.exists() {
                missing.push(format!("{label} ({})", p.display()));
            }
        }
        if !missing.is_empty() {
            bail!(
                "design {stem:?} in {}: missing {}. A PyfuRNAce export is the \
                 .dat plus _forces.txt plus .txt triple; the .top is optional.",
                dir.display(),
                missing.join(", ")
            );
        }

        Ok(Self {
            name: stem,
            dat,
            forces,
            txt,
            // Absent is normal, not an error.
            top: top.exists().then_some(top),
        })
    }

    /// The sequence recovered from the `.top`, or empty when there is none.
    ///
    /// Uses the placeholder-aware reader: the plain reader silently returns `[]` for N/K placeholders.
    #[must_use]
    pub fn sequence(&self) -> Vec<char> {
        self.top
            .as_ref()
            .map_or_else(Vec::new, |p| rnatwine_core::io::top::read_sequence_with_placeholders(p))
    }

    /// Whether the recovered sequence carries N/K placeholders — meaning the
    /// design is sequence-degenerate and an export will draw a random
    /// pair-consistent sequence rather than use a designed one.
    #[must_use]
    pub fn has_placeholders(&self) -> bool {
        self.sequence().iter().any(|c| matches!(c, 'N' | 'K' | 'n' | 'k'))
    }

    /// Read the `.top` and `.txt` as text, for the exporter's sequence
    /// resolution.
    #[must_use]
    pub fn texts(&self) -> (Option<String>, Option<String>) {
        (
            self.top.as_ref().and_then(|p| std::fs::read_to_string(p).ok()),
            std::fs::read_to_string(&self.txt).ok(),
        )
    }
}

/// A progress report from the solver.
#[derive(Debug, Clone, Copy)]
pub struct Progress {
    /// Iterations completed.
    pub n_iter: usize,
    /// Objective evaluations.
    pub n_fev: usize,
    /// Energy at this iterate.
    pub energy: f64,
    /// **Infinity** norm of the gradient — the same norm the final report uses,
    /// so a reader is not comparing two different quantities.
    pub grad_inf: f64,
}

/// What the worker produced.
pub enum SolveOutcome {
    /// The solve finished. Carries everything the UI needs.
    Done(Box<Solved>),
    /// The user cancelled. **No geometry** — see the module docs.
    Cancelled {
        /// Iterations completed before the stop.
        n_iter: usize,
    },
    /// The solve failed. The message is shown, not swallowed.
    Failed(String),
}

/// A finished solve.
pub struct Solved {
    /// The design's files.
    pub files: DesignFiles,
    /// The flags it ran under.
    pub flags: Flags,
    /// The case, rebuilt and assembled — kept so an export needs no second build.
    pub case: RelaxationCase,
    /// The relaxed coordinates, nm.
    pub pos: Positions,
    /// The report.
    pub report: RelaxationReport,
    /// Per-vertex truss strain at the relaxed geometry.
    pub per_vertex: Vec<f64>,
    /// Total energy at the relaxed geometry, from the same evaluation as
    /// `per_vertex` — so the map and its caption cannot describe different
    /// geometries.
    pub energy: f64,
    /// `build_case` wall time, seconds.
    pub build_s: f64,
    /// Fold wall time, seconds.
    pub solve_s: f64,
    /// What the assembly actually built, including the delivered KL-diagonal
    /// stiffness and whether the formed-rest pose converged. Neither fact is
    /// recoverable from the coordinates or flags alone.
    pub state: AssemblyState,
    /// What the stiffness ramp measured and did; `None` under `kl_cage_ramp = false`.
    pub ramp: Option<rnatwine_core::solve::cageramp::RampReport>,
}

impl Solved {
    /// A run file for this solve.
    #[must_use]
    pub fn to_runfile(&self, reference: Option<(PathBuf, PathBuf)>) -> RunFile {
        RunFile {
            design: self.files.name.clone(),
            dat: self.files.dat.clone(),
            forces: self.files.forces.clone(),
            txt: self.files.txt.clone(),
            reference,
            flags: self.flags.clone(),
            pos: self.pos.clone(),
            pos_built: self.case.pos_built.clone(),
            summary: {
                let mut sum = Summary::from_report(&self.report, self.solve_s);
                sum.ramp = self
                    .ramp
                    .iter()
                    .flat_map(|r| r.stages.iter().map(RampRow::from_stage))
                    .collect();
                sum
            },
        }
    }
}

/// The observer the worker installs: polls the cancel flag, publishes progress
/// and periodically snapshots the geometry for the live preview.
struct WorkerObserver {
    cancel: Arc<AtomicBool>,
    tx: mpsc::Sender<Progress>,
    /// Free-vertex coordinates at the last snapshot, for the live preview.
    preview: Arc<Mutex<Option<Vec<f64>>>>,
    /// Iterations between preview snapshots.
    every: usize,
    /// Iterations between progress messages. A 22916-iteration solve would send
    /// 22916 messages otherwise, which costs more than the solve.
    report_every: usize,
    counter: Arc<AtomicUsize>,
}

impl Observer for WorkerObserver {
    fn on_iterate(&mut self, p: &LbfgsProgress<'_>) -> Control {
        if self.cancel.load(Ordering::Relaxed) {
            return Control::Stop;
        }
        if p.n_iter.is_multiple_of(self.report_every) {
            // A closed channel means the UI is gone; the send result is
            // deliberately ignored rather than treated as a reason to stop.
            let _ = self.tx.send(Progress {
                n_iter: p.n_iter,
                n_fev: p.n_fev,
                energy: p.energy,
                grad_inf: p.grad_inf,
            });
        }
        if p.n_iter.is_multiple_of(self.every) {
            if let Ok(mut g) = self.preview.lock() {
                *g = Some(p.x.to_vec());
            }
            self.counter.fetch_add(1, Ordering::Relaxed);
        }
        Control::Continue
    }
}

/// Default iterations between live-preview snapshots.
pub const PREVIEW_EVERY: usize = 200;
/// Default iterations between progress messages.
pub const REPORT_EVERY: usize = 25;

/// A solve running on a worker thread.
pub struct SolveHandle {
    progress: Receiver<Progress>,
    result: Receiver<SolveOutcome>,
    cancel: Arc<AtomicBool>,
    preview: Arc<Mutex<Option<Vec<f64>>>>,
    snapshots: Arc<AtomicUsize>,
    /// The most recent progress seen, so a UI that polls at frame rate does not
    /// lose messages between frames.
    pub last: Option<Progress>,
    /// Set once the result has been taken.
    finished: bool,
}

impl SolveHandle {
    /// Start a solve on a worker thread.
    ///
    /// Returns immediately. Poll with [`SolveHandle::poll`].
    #[must_use]
    pub fn spawn(files: DesignFiles, flags: Flags, reference: Option<(PathBuf, PathBuf)>) -> Self {
        let (ptx, prx) = mpsc::channel();
        let (rtx, rrx) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let preview = Arc::new(Mutex::new(None));
        let snapshots = Arc::new(AtomicUsize::new(0));

        let c = Arc::clone(&cancel);
        let pv = Arc::clone(&preview);
        let sn = Arc::clone(&snapshots);
        std::thread::spawn(move || {
            let out = run_solve(&files, &flags, reference.as_ref(), &ptx, &c, &pv, &sn);
            let _ = rtx.send(out);
        });

        Self { progress: prx, result: rrx, cancel, preview, snapshots, last: None, finished: false }
    }

    /// Ask the solve to stop at its next iterate.
    pub fn cancel(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    /// Whether cancellation has been requested.
    #[must_use]
    pub fn cancelling(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }

    /// Drain progress messages and check for a result. Non-blocking.
    ///
    /// Returns `Some` exactly once, when the worker finishes.
    pub fn poll(&mut self) -> Option<SolveOutcome> {
        // Drain every queued progress message, keeping only the newest. A
        // disconnected channel ends the drain like an empty one.
        while let Ok(p) = self.progress.try_recv() {
            self.last = Some(p);
        }
        if self.finished {
            return None;
        }
        match self.result.try_recv() {
            Ok(r) => {
                self.finished = true;
                Some(r)
            }
            Err(_) => None,
        }
    }

    /// The most recent mid-solve geometry snapshot, if any.
    ///
    /// Not a result: an unscored free-variable vector from some iterate - callers must label it as a preview.
    #[must_use]
    pub fn preview(&self) -> Option<Vec<f64>> {
        self.preview.lock().ok().and_then(|g| g.clone())
    }

    /// How many preview snapshots have been taken.
    #[must_use]
    pub fn n_snapshots(&self) -> usize {
        self.snapshots.load(Ordering::Relaxed)
    }
}

fn case_options(flags: &Flags, reference: Option<&(PathBuf, PathBuf)>) -> CaseOptions {
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = reference {
        opts = opts.with_reference(rd.clone(), rt.clone());
    }
    opts.min_kl_bp = Some(flags.min_bp);
    // Carried on `Flags` since the CLI, app and run file all pass it around; if
    // it did not reach this call it would silently fall back to `coarse`.
    opts.kl_template_source = flags.kl_template_source;
    opts.kl_weld_motif = flags.kl_weld_motif;
    opts.kl_bkl_motif = flags.kl_bkl_motif;
    opts.kl_flank_motif = flags.kl_flank_motif;
    opts.elastic.crossover_rest_source = flags.crossover_rest_source;
    opts.elastic.duplex_rest_source = flags.duplex_rest_source;
    opts
}

#[allow(clippy::too_many_arguments)]
fn run_solve(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    tx: &mpsc::Sender<Progress>,
    cancel: &Arc<AtomicBool>,
    preview: &Arc<Mutex<Option<Vec<f64>>>>,
    snapshots: &Arc<AtomicUsize>,
) -> SolveOutcome {
    match solve_blocking(files, flags, reference, None, Some((tx, cancel, preview, snapshots))) {
        Ok(Some(s)) => SolveOutcome::Done(Box::new(s)),
        Ok(None) => SolveOutcome::Cancelled { n_iter: 0 },
        Err(e) => SolveOutcome::Failed(format!("{e:#}")),
    }
}

type Wiring<'a> = (
    &'a mpsc::Sender<Progress>,
    &'a Arc<AtomicBool>,
    &'a Arc<Mutex<Option<Vec<f64>>>>,
    &'a Arc<AtomicUsize>,
);

/// Build, assemble, fold and score a design, on the calling thread.
///
/// Shared by the worker thread, CLI and tests. Returns `Ok(None)` if cancelled.
pub fn solve_blocking(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    start_from: Option<&rnatwine_core::geom::Positions>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    let t0 = std::time::Instant::now();
    let mut case =
        build_case(&files.dat, &files.forces, &files.txt, &case_options(flags, reference))
            .with_context(|| format!("build_case({})", files.name))?;
    let build_s = t0.elapsed().as_secs_f64();

    let t1 = std::time::Instant::now();
    let mut state = AssemblyState::default();
    let outcome = if let Some((tx, cancel, preview, snapshots)) = wiring {
        let mut obs = WorkerObserver {
            cancel: Arc::clone(cancel),
            tx: tx.clone(),
            preview: Arc::clone(preview),
            every: PREVIEW_EVERY,
            report_every: REPORT_EVERY,
            counter: Arc::clone(snapshots),
        };
        pipeline::fold_plain_observed(&mut case, flags, &mut state, start_from, &mut obs)
    } else {
        pipeline::fold_plain_observed(
            &mut case,
            flags,
            &mut state,
            start_from,
            &mut rnatwine_core::solve::lbfgs::NoObserver,
        )
    }
    .with_context(|| format!("fold_plain({})", files.name))?;
    let solve_s = t1.elapsed().as_secs_f64();

    let out = match outcome {
        FoldOutcome::Completed(f) => f,
        FoldOutcome::Cancelled { .. } => return Ok(None),
    };

    // The report must describe the same reduction the wall priced.
    let report = check(
        &case,
        &out.relax,
        None,
        CheckOptions { curvature_scale: flags.curvature_scale, ..CheckOptions::default() },
    );
    // One evaluation supplies both, so the strain map and the energy it is
    // captioned with cannot come from different geometries.
    let eg = case.model.energy_gradient_full(&out.pos, true, false);

    Ok(Some(Solved {
        files: files.clone(),
        flags: flags.clone(),
        case,
        pos: out.pos.clone(),
        report,
        per_vertex: eg.per_vertex.clone().unwrap_or_default(),
        energy: eg.energy,
        build_s,
        solve_s,
        // Assembly record carries the delivered KL-diagonal stiffness and formed-rest convergence.
        state,
        ramp: out.ramp,
    }))
}

/// Write the relaxed structure as an oxDNA `.dat`, copying the header and box line
/// from the design's own `.dat` verbatim.
///
/// Writes a STANDARD oxDNA configuration, with the flags recorded in a sidecar.
///
/// The configuration carries no provenance of its own: it has no comment syntax
/// to carry it in, and an earlier version that appended a comment to the `E =`
/// header made the file unreadable to oxView and to `oxDNA_analysis_tools`.
/// See [`crate::provenance`]. The flags land in
/// `<out>.provenance.txt` instead.
pub fn write_relaxed_dat(solved: &Solved, out: impl AsRef<Path>) -> Result<()> {
    let out = out.as_ref();
    let text = rnatwine_core::io::write_config::render_configuration(
        &solved.pos,
        &solved.files.dat,
        Some(&solved.case.pos_built),
        &solved.case.pairs,
    )
    .with_context(|| format!("rendering {}", out.display()))?;
    std::fs::write(out, text).with_context(|| format!("writing {}", out.display()))?;
    // After the configuration, so a failure here cannot cost the structure —
    // and reported, so a missing sidecar is never silent.
    crate::provenance::write_dat_provenance(out, &solved.flags).with_context(|| {
        format!("writing {}", crate::provenance::dat_provenance_path(out).display())
    })?;
    Ok(())
}

/// The four numbers an export must be judged by.
///
/// Never the atom count alone: a torn backbone has the same atom count as a correct structure.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportSummary {
    /// Atoms written.
    pub n_atoms: usize,
    /// Fraction of O3'-P steps inside 1.45-1.75 A — **the headline number**.
    pub in_tolerance: f64,
    /// Median O3'-P, Angstrom. Should be 1.600.
    pub median_o3p_ang: f64,
    /// Steps outside 1.60 +- 0.15 A.
    pub n_defects: usize,
    /// Where the sequence came from, as a display string. A randomly-drawn
    /// sequence is a different molecule from a designed one and the UI says so.
    pub seq_source: String,
    /// Crossover steps: (total, closed by the deposit prior, closed by the phosphate
    /// rotation, unreachable). Under `crossover_unit = rotate` the total is 0.
    pub crossover_steps: (usize, usize, usize, usize),
    /// One line per crossover step the prior did not close: nucleotide, O3'-P before and
    /// after, the best fit's family, objective and closest contact, and the reason.
    pub crossover_notes: Vec<String>,
    /// Per-piece helical-stack fits, in export order.
    pub stack_fit: Vec<rnatwine_pdb::place::StackFit>,
    /// Per-stack chained fits, in export order. Empty under `stack_fit = "grid"`.
    pub stack_chain: Vec<rnatwine_pdb::place::StackChainFit>,
    /// Every in-stack backbone step crossing a piece boundary, with whether the
    /// chain broke there.
    pub stack_joins: Vec<rnatwine_pdb::place::StackJoin>,
    /// Per-stack frame-propagated fits, in export order. Empty unless
    /// `stack_fit = "propagated"`.
    pub stack_prop: Vec<rnatwine_pdb::propagate::PropFit>,
    /// Exporter stacks as `(n_bp, coarse segments joined)`; an entry above one
    /// spans that many design-coaxial seams plus one.
    pub stack_runs: Vec<(usize, usize)>,
    /// Per-stack fit choices. Empty unless `stack_fit = "select"`.
    pub stack_picks: Vec<rnatwine_pdb::export::StackFitPick>,
    /// Heavy-atom steric contacts on the coordinates written.
    pub steric: rnatwine_pdb::steric::StericReport,
    /// Crossover restrained bond-angle statistics on the same coordinates.
    pub angles: rnatwine_pdb::steric::AngleStats,
    /// What the steric relief pass did, and what it cost.
    pub relief: rnatwine_pdb::relief::ReliefReport,
    /// Wall-clock cost of each export stage.
    pub timings: rnatwine_pdb::export::ExportTimings,
}

impl ExportSummary {
    /// One line carrying all four numbers, so they cannot be reported apart.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "{} atoms | backbone in-tolerance {:.4} | median O3'-P {:.3} A | {} defects | sequence: {}",
            self.n_atoms, self.in_tolerance, self.median_o3p_ang, self.n_defects, self.seq_source
        )
    }

    /// The helical-stack fit, aggregated: how the stacks were cut, and how far the
    /// placed C1' atoms sit from the coarse sites they were fitted to.
    ///
    /// The per-piece rmsd is the number to watch. A piece far from its sites is a
    /// piece the arc could not represent, whatever the backbone tolerance says.
    #[must_use]
    pub fn stack_line(&self) -> String {
        if self.stack_fit.is_empty() {
            return "stack fit: no stack longer than one base pair".to_string();
        }
        let np = self.stack_fit.len();
        let worst = self.stack_fit.iter().map(|f| f.rms_bent).fold(0.0f64, f64::max);
        let mean = self.stack_fit.iter().map(|f| f.rms_bent).sum::<f64>() / np as f64;
        let bend = self.stack_fit.iter().map(|f| f.bend_deg.abs()).fold(0.0f64, f64::max);
        let chained = self.stack_chain.iter().filter(|c| c.n_bodies == 1).count();
        let mut s = format!(
            "stack fit: {np} piece(s) | per-piece C1' rms {mean:.2} A (worst {worst:.2}) | largest bend {bend:.1} deg | {chained} stack(s) chained end to end"
        );
        if let Some(c) = self.stack_chain.iter().max_by(|a, b| a.turn_deg.total_cmp(&b.turn_deg)) {
            let capped = self.stack_chain.iter().filter(|c| c.status != 0).count();
            let held = self.stack_chain.iter().map(|c| c.n_at_bound).sum::<usize>();
            let broken: usize = self.stack_chain.iter().map(|c| c.n_bodies - 1).sum();
            // Local screw rise, not a windowed chord: the chord over-reads
            // wherever a stack holds one anomalous step. `arc_excess` is what
            // actually obstructs a chain — the arc length the coarse trace asks
            // for beyond RISE_ANG per step, summed over the stack.
            let excess = self
                .stack_chain
                .iter()
                .filter(|c| c.n_bodies > 1)
                .map(|c| c.arc_excess_ang)
                .fold(0.0f64, f64::max);
            let rise_max = self
                .stack_chain
                .iter()
                .filter(|c| c.n_bodies > 1)
                .map(|c| c.screw_rise_max)
                .fold(0.0f64, f64::max);
            s.push_str(&format!(
                "\n  chained: {} stack(s); most curved turns {:.0} deg over {} bp in {} piece(s), local screw rise {:.2} A/bp median, whole-stack C1' rms {:.2} A (greedy start {:.2}, max dev {:.2}), end drift {:.2}/{:.2} A | {held} piece(s) held at the bend bound | {capped} fit(s) hit the evaluation cap | {broken} join(s) broken: an unbroken chain missed those stacks' sites by more than {:.1} A, needing up to {excess:.1} A more arc length than RISE_ANG per step delivers (isolated steps reach {rise_max:.2} A/bp; the 7PTQ deposit reaches 4.51 by the same measure)",
                self.stack_chain.len(),
                c.turn_deg,
                c.n_bp,
                c.n_pieces,
                c.screw_rise_med,
                c.rms_c1,
                c.rms_init,
                c.max_dev_ang,
                c.drift_first_ang,
                c.drift_last_ang,
                rnatwine_pdb::place::CHAIN_REJECT_RMS_ANG,
            ));
        }
        s
    }

    /// What the per-stack fit selector chose, aggregated by stack length and by how
    /// far the stack's coarse axis turns. Empty string in every other fit mode.
    ///
    /// The criterion is `rnatwine_pdb::export::score_stack_fit`'s: fewer in-stack
    /// backbone steps outside the export tolerance wins, whole-stack C1' rmsd breaks
    /// the tie.
    #[must_use]
    pub fn stack_pick_line(&self) -> String {
        if self.stack_picks.is_empty() {
            return String::new();
        }
        let p = &self.stack_picks;
        let walk = p.iter().filter(|x| x.took_walk).count();
        let unavail = p.iter().filter(|x| !x.walk_available).count();
        let bucket = |sel: &dyn Fn(&rnatwine_pdb::export::StackFitPick) -> bool| {
            let g: Vec<_> = p.iter().filter(|x| sel(x)).collect();
            let w = g.iter().filter(|x| x.took_walk).count();
            format!("{w}/{}", g.len())
        };
        let mut s = format!(
            "stack fit select: {} stack(s), {walk} took the propagated walk, {} the chained \
             fit ({unavail} had no walk candidate)",
            p.len(),
            p.len() - walk
        );
        s.push_str(&format!(
            "\n  walk taken by length bp   <=11: {}, 12-24: {}, >=25: {}",
            bucket(&|x| x.n_bp <= 11),
            bucket(&|x| x.n_bp > 11 && x.n_bp < 25),
            bucket(&|x| x.n_bp >= 25)
        ));
        s.push_str(&format!(
            "\n  walk taken by axis turn   <10 deg: {}, 10-45: {}, >=45: {}",
            bucket(&|x| x.turn_deg < 10.0),
            bucket(&|x| x.turn_deg >= 10.0 && x.turn_deg < 45.0),
            bucket(&|x| x.turn_deg >= 45.0)
        ));
        let (wd, cd): (usize, usize) = p
            .iter()
            .fold((0, 0), |(a, b), x| (a + x.walk.n_step_defect, b + x.chain.n_step_defect));
        let taken: usize = p
            .iter()
            .map(|x| if x.took_walk { x.walk.n_step_defect } else { x.chain.n_step_defect })
            .sum();
        s.push_str(&format!(
            "\n  in-stack step defects     walk-everywhere {wd}, chain-everywhere {cd}, \
             selected {taken}"
        ));
        s
    }

    /// The per-piece and per-stack fit as CSV, for a diagnostic dump.
    ///
    /// Three row kinds share the header: `piece`, `stack`, and `join` (one per
    /// in-stack backbone step crossing a piece boundary, `index` its 5'
    /// nucleotide and `n_bodies` 1 when the chain broke there, 0 when the step
    /// is continuous by construction).
    #[must_use]
    pub fn stack_fit_csv(&self) -> String {
        let mut s = String::from(
            "kind,index,n_bp,n_pieces,turn_deg,rms_straight,rms_bent,bend_deg,\
             phase_deg,rms_init,max_dev,drift_first,drift_last,n_at_bound,nit,nfev,status,\
             n_bodies,screw_med,screw_p90,screw_max,arc_excess,kink_max,n_kink,rms_c1,rms_one_body,\
             kink_deg,screw_rise,axis_len,smooth_move,dev_med,dev_p90,n_segments\n",
        );
        for (k, f) in self.stack_fit.iter().enumerate() {
            s.push_str(&format!(
                "piece,{k},{},,,{:.6},{:.6},{:.6},{:.6},,,,,,,,,,,,,,,,,,,,,,,,\n",
                f.n_bp, f.rms_straight, f.rms_bent, f.bend_deg, f.phase_deg
            ));
        }
        for (k, c) in self.stack_chain.iter().enumerate() {
            s.push_str(&format!(
                "stack,{k},{},{},{:.6},,,,,{:.6},{:.6},{:.6},{:.6},{},{},{},{},{},\
                 {:.6},{:.6},{:.6},{:.6},{:.6},{},{:.6},{:.6},,,,,,,\n",
                c.n_bp,
                c.n_pieces,
                c.turn_deg,
                c.rms_init,
                c.max_dev_ang,
                c.drift_first_ang,
                c.drift_last_ang,
                c.n_at_bound,
                c.nit,
                c.nfev,
                c.status,
                c.n_bodies,
                c.screw_rise_med,
                c.screw_rise_p90,
                c.screw_rise_max,
                c.arc_excess_ang,
                c.kink_max_deg,
                c.n_kink,
                c.rms_c1,
                c.rms_one_body
            ));
        }
        for j in &self.stack_joins {
            s.push_str(&format!(
                "join,{},,,,,,,,,,,,,,,,{},,,,,,,,,{:.6},{:.6},,,,,\n",
                j.nt5,
                u8::from(j.broke),
                j.kink_deg,
                j.screw_rise_ang
            ));
        }
        // `screw_*` on a `prop` row is the coarse axis arc length per base-pair
        // step, which is what the walk is compared against, not a fitted rise.
        for (k, f) in self.stack_prop.iter().enumerate() {
            s.push_str(&format!(
                "prop,{k},{},1,{:.6},,,,,,{:.6},{:.6},{:.6},,,,,,{:.6},{:.6},{:.6},,,,{:.6},,,,\
                 {:.6},{:.6},{:.6},{:.6},{}\n",
                f.n_bp,
                f.turn_deg,
                f.dev_max,
                f.drift_first_ang,
                f.drift_last_ang,
                f.rise_med,
                f.rise_p90,
                f.rise_max,
                f.rms_c1,
                f.axis_len_ang,
                f.smooth_move_ang,
                f.dev_med,
                f.dev_p90,
                self.stack_runs.get(k).map_or(1, |r| r.1)
            ));
        }
        s
    }

    /// The steric criteria: contact counts with their densities and the closest
    /// approach, then the role-pair breakdown, then the crossover bond angles.
    ///
    /// Reported together with `line()`, never instead of it: the O3'-P tolerance and
    /// the contact count are independent failure modes and a structure can pass one
    /// while failing the other.
    #[must_use]
    pub fn steric_lines(&self) -> Vec<String> {
        let mut v = vec![self.steric.line()];
        v.extend(self.steric.role_lines().into_iter().map(|l| format!("  {l}")));
        v.push(self.angles.line());
        v.push(self.relief.line());
        v.extend(self.relief.round_lines().into_iter().map(|l| format!("  {l}")));
        v.extend(self.timings.lines());
        v
    }

    /// The per-step crossover method counts with the seam defect count they go with.
    #[must_use]
    pub fn crossover_line(&self) -> String {
        let (n, p, r, u) = self.crossover_steps;
        format!(
            "crossover steps {n}: closed-by-prior {p} / closed-by-rotation {r} / unreachable {u} | \
             {} seam defects",
            self.n_defects
        )
    }
}

/// Describe a [`rnatwine_pdb::export::SequenceSource`] for display.
#[must_use]
pub fn describe_sequence_source(s: &rnatwine_pdb::export::SequenceSource) -> String {
    use rnatwine_pdb::export::SequenceSource as S;
    match s {
        S::Topology => "from the .top".into(),
        S::TxtSequenceBlock => "from the .txt Sequence: block".into(),
        S::RandomPairConsistent(_) => {
            "RANDOM pair-consistent draw (the design is sequence-degenerate)".into()
        }
        S::AllG => "ALL-G — wrong, and only reachable with no seed".into(),
    }
}

/// Which coordinates an export uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Geometry {
    /// The design's as-built coordinates. Available before a solve.
    Built,
    /// The relaxed coordinates.
    Relaxed,
}

/// Export an atomistic PDB; refuses coordinates that don't match the topology.
///
/// `flags` is required - pass `Flags::adopted()` when exporting unsolved coordinates,
/// since the written file's `REMARK 250` records name the parameter set used.
pub fn export_pdb(
    files: &DesignFiles,
    case: &RelaxationCase,
    pos_nm: &Positions,
    flags: &Flags,
    out: impl AsRef<Path>,
) -> Result<ExportSummary> {
    let pos_ang = to_angstrom(pos_nm);
    let (top, txt) = files.texts();
    // Defaults only: `kl_relax_ends` is RETRACTED, `stack_axis_flip` is test-only.
    let opts = rnatwine_pdb::ExportOptions {
        crossover_unit: flags.crossover_unit,
        stack_fit: flags.stack_fit,
        stack_axis_smooth: flags.stack_axis_smooth,
        export_seam_span: flags.export_seam_span,
        kl_flank_motif: flags.kl_flank_motif,
        steric_relief: flags.steric_relief,
        ..Default::default()
    };
    let rep = rnatwine_pdb::export_pdb(
        case,
        &pos_ang,
        out.as_ref(),
        top.as_deref(),
        txt.as_deref(),
        &format!("RNAtwine {}", files.name),
        &opts,
    )
    .with_context(|| format!("exporting {}", out.as_ref().display()))?;

    // Added after the writer, not inside: `render_pdb` output is byte-parity tested.
    crate::provenance::stamp_pdb_file(out.as_ref(), flags)
        .with_context(|| format!("adding provenance records to {}", out.as_ref().display()))?;

    Ok(ExportSummary {
        n_atoms: rep.n_atoms,
        in_tolerance: rep.o3p_in_tolerance,
        median_o3p_ang: rep.o3p_median_ang,
        n_defects: rep.n_backbone_defects,
        seq_source: describe_sequence_source(&rep.seq_source),
        crossover_steps: {
            let c = &rep.export.crossover_unit;
            (c.n_steps, c.n_prior, c.n_rotation, c.n_unreachable)
        },
        crossover_notes: rep
            .export
            .crossover_unit
            .records
            .iter()
            .filter(|r| r.method != rnatwine_pdb::crossover_unit::StepMethod::Prior)
            .map(|r| {
                format!(
                    "nt {} O3'-P {:.2} -> {:.2} A [{:?}] fit {} obj {:.0} angle rms {:.1} deg: {}",
                    r.nt,
                    r.before,
                    r.after,
                    r.method,
                    r.family.unwrap_or("-"),
                    r.objective,
                    r.angle_rms_deg,
                    r.note
                )
            })
            .collect(),
        stack_fit: rep.export.stack_fit.clone(),
        stack_prop: rep.export.stack_prop.clone(),
        stack_runs: rep.export.stack_runs.clone(),
        stack_picks: rep.export.stack_picks.clone(),
        stack_chain: rep.export.stack_chain.clone(),
        stack_joins: rep.export.stack_joins.clone(),
        steric: rep.steric.clone(),
        angles: rep.angles.clone(),
        relief: rep.export.relief.clone(),
        timings: rep.export.timings,
    })
}

/// Positions in nm as an Angstrom point list, the unit `rnatwine-pdb` takes.
#[must_use]
pub fn to_angstrom(pos_nm: &Positions) -> Vec<[f64; 3]> {
    (0..pos_nm.len())
        .map(|i| {
            let r = pos_nm.row(i);
            [r[0] * 10.0, r[1] * 10.0, r[2] * 10.0]
        })
        .collect()
}

/// Build the ball-and-stick structure for the viewer.
///
/// Propagates the exporter's errors.
pub fn atomistic_for(
    files: &DesignFiles,
    case: &RelaxationCase,
    pos_nm: &Positions,
) -> Result<crate::pdb_source::AtomisticBuild> {
    let (top, txt) = files.texts();
    crate::pdb_source::build_atomistic(
        case,
        &to_angstrom(pos_nm),
        top.as_deref(),
        txt.as_deref(),
        &rnatwine_pdb::ExportOptions::default(),
    )
}

#[cfg(test)]
#[path = "tests/session.rs"]
mod tests;
