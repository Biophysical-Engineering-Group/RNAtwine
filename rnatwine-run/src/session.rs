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
    opts.elastic.crossover_rest_source = flags.crossover_rest_source;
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
    match solve_blocking(files, flags, reference, Some((tx, cancel, preview, snapshots))) {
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
        pipeline::fold_plain_observed(&mut case, flags, &mut state, &mut obs)
    } else {
        pipeline::fold_plain_observed(
            &mut case,
            flags,
            &mut state,
            &mut rnatwine_core::solve::lbfgs::NoObserver,
        )
    }
    .with_context(|| format!("fold_plain({})", files.name))?;
    let solve_s = t1.elapsed().as_secs_f64();

    let out = match outcome {
        FoldOutcome::Completed(f) => f,
        FoldOutcome::Cancelled { .. } => return Ok(None),
    };

    let report = check(&case, &out.relax, None, CheckOptions::default());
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
/// Stamps the `E =` header line with the flags this structure was solved under - see [`crate::provenance`].
pub fn write_relaxed_dat(solved: &Solved, out: impl AsRef<Path>) -> Result<()> {
    let out = out.as_ref();
    // Render, stamp, write — not write-then-rewrite — so a failure to stamp
    // cannot leave a half-written file behind.
    let text = rnatwine_core::io::write_config::render_configuration(
        &solved.pos,
        &solved.files.dat,
        Some(&solved.case.pos_built),
        &solved.case.pairs,
    )
    .with_context(|| format!("rendering {}", out.display()))?;
    let stamped = crate::provenance::stamp_dat(&text, &solved.flags);
    std::fs::write(out, stamped).with_context(|| format!("writing {}", out.display()))?;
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
    let opts =
        rnatwine_pdb::ExportOptions { crossover_unit: flags.crossover_unit, ..Default::default() };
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
