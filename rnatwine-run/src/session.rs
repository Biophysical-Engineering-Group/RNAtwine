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
use rnatwine_core::model::build::{build_case, build_case_assembled, CaseInputs, CaseOptions};
use rnatwine_core::model::AssemblySpec;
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

        // `_forces.txt` is NOT required: it holds one mutual trap per base pair at a
        // single stiffness, and the `.txt` dot-bracket carries the same pairing, so
        // `io::elastic_build::mutual_traps` derives it when the file is absent. An
        // export without it is a complete input.
        let mut missing = Vec::new();
        for (label, p) in [("<stem>.dat", &dat), ("<stem>.txt", &txt)] {
            if !p.exists() {
                missing.push(format!("{label} ({})", p.display()));
            }
        }
        if !missing.is_empty() {
            bail!(
                "design {stem:?} in {}: missing {}. A PyfuRNAce export needs the \
                 .dat plus the .txt; _forces.txt and .top are both optional.",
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
    /// Uses the IUPAC reader: the four-base reader silently returns `[]` for a design
    /// whose topology carries any degenerate code.
    #[must_use]
    pub fn sequence(&self) -> Vec<char> {
        self.top.as_ref().map_or_else(Vec::new, rnatwine_core::io::top::read_sequence_iupac)
    }

    /// Whether the recovered sequence carries a placeholder — meaning the
    /// design is sequence-degenerate and an export will draw a random
    /// pair-consistent sequence rather than use a designed one.
    ///
    /// Every degenerate code counts, not just `N` and `K`: a design carrying `R` or `S`
    /// is as undetermined at that position as one carrying `N`.
    #[must_use]
    pub fn has_placeholders(&self) -> bool {
        self.sequence().iter().copied().any(rnatwine_core::io::top::is_placeholder)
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
    /// What the duplex rest continuation did; `None` when no rest was retargeted.
    pub duplex_rest: Option<rnatwine_core::solve::cageramp::RestReport>,
    /// The single copy the placement fitted from and the per-copy strain is measured
    /// against; `None` for every run that assembles nothing.
    pub copy_baseline: Option<CopyBaseline>,
}

/// ONE copy relaxed under the run's own flags with the joined sites left unrestrained.
///
/// Two things read it and both need the same solve, so it is run once: the placement fits
/// the copies from this geometry under `assembly_reference = "relaxed"`, and the per-copy
/// strain figure subtracts its energy as `E_1`. The copy carries its own internal
/// restraints and nothing pulls a joined site anywhere, so the corners hold their motif
/// angles while the connectors stay free.
#[derive(Debug, Clone)]
pub struct CopyBaseline {
    /// Relaxed coordinates of the one copy, nm, in the design's own nucleotide order.
    pub pos: Positions,
    /// Its energy — the `E_1` of the per-copy strain.
    pub energy: f64,
    /// Its report, for the termination and gradient ratio that say whether `E_1` is a
    /// minimum or a stall.
    pub report: RelaxationReport,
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
        Self::spawn_assembled(files, flags, reference, None)
    }

    /// [`SolveHandle::spawn`] with an `[assembly]` block applied to the design first.
    ///
    /// `None` is [`SolveHandle::spawn`] exactly, so a run that names no assembly is
    /// unchanged down to the last bit.
    #[must_use]
    pub fn spawn_assembled(
        files: DesignFiles,
        flags: Flags,
        reference: Option<(PathBuf, PathBuf)>,
        assembly: Option<AssemblySpec>,
    ) -> Self {
        let (ptx, prx) = mpsc::channel();
        let (rtx, rrx) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let preview = Arc::new(Mutex::new(None));
        let snapshots = Arc::new(AtomicUsize::new(0));

        let c = Arc::clone(&cancel);
        let pv = Arc::clone(&preview);
        let sn = Arc::clone(&snapshots);
        std::thread::spawn(move || {
            let out = run_solve(
                &files,
                &flags,
                reference.as_ref(),
                assembly.as_ref(),
                &ptx,
                &c,
                &pv,
                &sn,
            );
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
    opts.motif_lock = flags.motif_lock;
    opts.motif_lock_unpaired = flags.motif_lock_unpaired;
    opts.motif_lock_validate = flags.motif_lock_validate;
    opts
}

#[allow(clippy::too_many_arguments)]
fn run_solve(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    tx: &mpsc::Sender<Progress>,
    cancel: &Arc<AtomicBool>,
    preview: &Arc<Mutex<Option<Vec<f64>>>>,
    snapshots: &Arc<AtomicUsize>,
) -> SolveOutcome {
    let wiring = Some((tx, cancel, preview, snapshots));
    match solve_blocking_assembled(files, flags, reference, assembly, None, wiring) {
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
    solve_blocking_spec(files, flags, reference, &BuildSpec::Design, start_from, wiring)
}

/// [`solve_blocking`] with an `[assembly]` block applied to the design first.
///
/// `None` — no block in the config — is [`solve_blocking`] exactly.
///
/// # Errors
/// As [`solve_blocking`], plus the assembly's own checks.
pub fn solve_blocking_assembled(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    start_from: Option<&rnatwine_core::geom::Positions>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    let spec = assembly.map_or(BuildSpec::Design, BuildSpec::Assembled);
    solve_blocking_spec(files, flags, reference, &spec, start_from, wiring)
}

/// What to build before folding.
#[derive(Debug, Clone, Copy)]
pub enum BuildSpec<'a> {
    /// The design exactly as it is declared. Every run that names no assembly.
    Design,
    /// Several copies of the design, joined through its own pseudoknot sites.
    Assembled(&'a AssemblySpec),
    /// ONE copy with these pseudoknot keys left unrestrained. The strain-free
    /// reference an assembly's per-copy figure is measured against: the copy carries its
    /// own internal restraints and nothing pulls the joined sites anywhere, so its
    /// relaxed energy is what one copy costs before any join.
    Unrestrained(&'a [String]),
}

/// Relax ONE copy under `flags` with every joined site left unrestrained.
///
/// `None` whenever there is nothing an assembly could read it for — a single copy, for
/// which the total energy is already per-copy and the design's own coordinates are the
/// only geometry there is.
///
/// # Errors
/// As [`solve_blocking_spec`] on the one-copy build.
pub fn copy_baseline(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
) -> Result<Option<CopyBaseline>> {
    if spec.copies < 2 {
        return Ok(None);
    }
    let mut keys: Vec<String> =
        spec.joins.iter().flat_map(|j| [j.a.site.clone(), j.b.site.clone()]).collect();
    keys.sort_unstable();
    keys.dedup();
    // No wiring: this solve is one copy of a design the caller is about to solve N of, so
    // its iterates are not the run's progress and cancelling it would report the
    // assembly as cancelled.
    let solved =
        solve_blocking_spec(files, flags, reference, &BuildSpec::Unrestrained(&keys), None, None)?
            .context("the one-copy reference solve was cancelled, which needs an observer")?;
    Ok(Some(CopyBaseline {
        pos: solved.pos.clone(),
        energy: solved.energy,
        report: solved.report.clone(),
    }))
}

/// Which single-copy geometry the placement reads, from the flags and what was solved.
///
/// The baseline is passed whether or not it is in force, so the placement can measure the
/// transform the geometry it did NOT use implies and report the two side by side. No
/// baseline means one copy, which has nothing to place: the flag then names a choice that
/// does not arise rather than one that was ignored.
#[must_use]
pub fn copy_reference<'a>(
    flags: &Flags,
    baseline: Option<&'a CopyBaseline>,
) -> rnatwine_core::model::assembly::PlacementOptions<'a> {
    use rnatwine_core::config::AssemblyReference;
    rnatwine_core::model::assembly::PlacementOptions {
        use_relaxed: flags.assembly_reference == AssemblyReference::Relaxed && baseline.is_some(),
        relaxed: baseline.map(|b| &b.pos),
        expand: flags.assembly_expand,
    }
}

/// [`solve_blocking`] over an explicit [`BuildSpec`].
///
/// # Errors
/// As [`solve_blocking`], plus the assembly's own checks.
pub fn solve_blocking_spec(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start_from: Option<&rnatwine_core::geom::Positions>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    // Ahead of the build, because the placement inside it fits the copies onto this
    // geometry. `None` for everything that assembles nothing, which is every design run.
    let baseline = match build {
        BuildSpec::Assembled(spec) => copy_baseline(files, flags, reference, spec)?,
        BuildSpec::Design | BuildSpec::Unrestrained(_) => None,
    };

    let t0 = std::time::Instant::now();
    let mut opts = case_options(flags, reference);
    let mut case = match build {
        BuildSpec::Design => build_case(&files.dat, &files.forces, &files.txt, &opts),
        BuildSpec::Unrestrained(keys) => {
            opts.skip_kl_keys = (*keys).to_vec();
            build_case(&files.dat, &files.forces, &files.txt, &opts)
        }
        BuildSpec::Assembled(spec) => {
            let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
            build_case_assembled(&inputs, spec, &opts, copy_reference(flags, baseline.as_ref()))
        }
    }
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
        duplex_rest: out.duplex_rest,
        copy_baseline: baseline,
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
    /// What the alpha-kissing-loop unit pass did. `ran = false` when the flag is off.
    pub akl: rnatwine_pdb::akl_unit::AklReport,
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

    /// What the alpha-kissing-loop pass placed, skipped and assumed.
    ///
    /// Empty when the flag is off. The bound-state-on-unpaired count is printed on the
    /// same line as the placements it qualifies: the template evidences the interface
    /// bound, and a free connector on a folded tile is not in that state, so a placement
    /// on one is an assumption and must not read as a measurement.
    #[must_use]
    pub fn akl_lines(&self) -> Vec<String> {
        if !self.akl.ran {
            return Vec::new();
        }
        let a = &self.akl;
        let mut v = vec![format!(
            "aKL units        {} of {} sites placed, {} nt | {} bound-state-on-UNPAIRED \
             (assumed, not measured) | core rebuilt from ideal A-form, fit {:.3} A",
            a.n_placed, a.n_candidates, a.n_nt, a.n_bound_state_on_unpaired, a.core_fit_rmsd_ang
        )];
        if a.n_placed > 0 {
            v.push(format!(
                "  worst anchor fit {:.3} A | worst seam O3'-P error {:.3} A",
                a.worst_anchor_rmsd_ang(),
                a.worst_seam_err_ang()
            ));
        }
        for (k, n) in &a.skipped_overlap {
            v.push(format!("  skipped {k}: {n} nt already inside a loop/branched/motif cage"));
        }
        for (k, n) in &a.skipped_claimed {
            v.push(format!("  skipped {k}: {n} nt already claimed by an earlier pass"));
        }
        for k in &a.skipped_unplaced_flank {
            v.push(format!("  skipped {k}: a flanking nucleotide the fit needs is unplaced"));
        }
        if !a.bound_declarations.is_empty() {
            v.push(format!(
                "  {} fully-declared loop(s) carry this scaffold and are left to the KL passes: {}",
                a.bound_declarations.len(),
                a.bound_declarations.join(", ")
            ));
        }
        for f in &a.fits {
            v.push(format!(
                "  {} nt {} anchor fit {:.3} A seams {:.2} / {:.2} A",
                f.key, f.n_nt, f.anchor_rmsd_ang, f.seam5_ang, f.seam3_ang
            ));
        }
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
    let opts = export_options(flags);
    let rep = rnatwine_pdb::export_pdb(
        case,
        &pos_ang,
        out.as_ref(),
        top.as_deref(),
        txt.as_deref(),
        &export_title(files),
        &opts,
    )
    .with_context(|| format!("exporting {}", out.as_ref().display()))?;

    // Added after the writer, not inside: `render_pdb` output is byte-parity tested.
    crate::provenance::stamp_pdb_file(out.as_ref(), flags)
        .with_context(|| format!("adding provenance records to {}", out.as_ref().display()))?;

    Ok(summarise_export(&rep))
}

/// The `TITLE` record's text for a design.
#[must_use]
pub fn export_title(files: &DesignFiles) -> String {
    format!("RNAtwine {}", files.name)
}

/// The export options a run's flags imply.
///
/// The one place the mapping lives, so the structure the 3D view builds and the one the
/// Export button writes cannot be placed under different options. Everything else stays
/// at its default: `kl_relax_ends` is RETRACTED and `stack_axis_flip` is test-only, and
/// neither is a modelling choice a front end may surface.
#[must_use]
pub fn export_options(flags: &Flags) -> rnatwine_pdb::ExportOptions {
    rnatwine_pdb::ExportOptions {
        crossover_unit: flags.crossover_unit,
        stack_fit: flags.stack_fit,
        stack_axis_smooth: flags.stack_axis_smooth,
        export_seam_span: flags.export_seam_span,
        kl_flank_motif: flags.kl_flank_motif,
        steric_relief: flags.steric_relief,
        akl_unit: flags.akl_unit,
        ..Default::default()
    }
}

/// Write a PDB from a structure that has already been placed, and summarise it.
///
/// The Export button's path when the 3D view already holds a current structure: it runs
/// the writer and the measurements and nothing else. `key` must have been checked
/// against the live one first — see [`ExportKey`].
///
/// # Errors
/// As [`export_pdb`], minus the placement's own failures.
pub fn export_pdb_from_placed(
    files: &DesignFiles,
    case: &RelaxationCase,
    placed: &rnatwine_pdb::PlacedStructure,
    flags: &Flags,
    out: impl AsRef<Path>,
) -> Result<ExportSummary> {
    let rep = rnatwine_pdb::write_placed_pdb(case, placed, out.as_ref(), &export_title(files))
        .with_context(|| format!("exporting {}", out.as_ref().display()))?;
    crate::provenance::stamp_pdb_file(out.as_ref(), flags)
        .with_context(|| format!("adding provenance records to {}", out.as_ref().display()))?;
    Ok(summarise_export(&rep))
}

/// The four export numbers and their company, from the exporter's own report.
fn summarise_export(rep: &rnatwine_pdb::export::ExportPdbReport) -> ExportSummary {
    ExportSummary {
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
        akl: rep.export.akl_unit.clone(),
        relief: rep.export.relief.clone(),
        timings: rep.export.timings,
    }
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
/// Under the run's own [`export_options`], so the structure on screen is the one the
/// Export button would write. Propagates the exporter's errors.
pub fn atomistic_for(
    files: &DesignFiles,
    case: &RelaxationCase,
    pos_nm: &Positions,
    flags: &Flags,
) -> Result<crate::pdb_source::AtomisticBuild> {
    let (top, txt) = files.texts();
    crate::pdb_source::build_atomistic(
        case,
        &to_angstrom(pos_nm),
        top.as_deref(),
        txt.as_deref(),
        &export_options(flags),
    )
}

// ── reusing the viewed structure for the export ──────────────────────────────

/// What a built atomistic structure is a valid export of.
///
/// The Export button writes the structure the 3D view already holds only when this key
/// matches the live one, so a stale view can never reach a file. Between them the
/// fields and [`ViewStructure::is_current_for`]'s coordinate test cover everything the
/// written bytes are a function of:
///
/// - `solve` is a serial the front end increments for each completed solve, so equal
///   serials mean the very same [`Solved`] — hence the very same [`RelaxationCase`],
///   which supplies the pairs, segments, strands and KL declarations the placement
///   reads and the chain breaks the writer emits.
/// - `design` is the name the `TITLE` record carries.
/// - `opts` is every export option that moves an atom; see [`export_options`].
/// - `flags` is the parameter set the `REMARK 250` provenance records name.
/// - `seq` is the resolved sequence, re-resolved from the design's files at export
///   time, so an edited `.top` or a redrawn degenerate sequence invalidates the key.
///
/// What it does NOT cover is anything that mutates a `Solved` in place under a fixed
/// serial. Nothing in the app does: the case's topology is read-only after the build,
/// and the only `&mut` use of it re-evaluates the model's scratch buffers.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportKey {
    /// Which completed solve the coordinates came from.
    pub solve: u64,
    /// The design's name.
    pub design: String,
    /// Every export option that moves an atom.
    pub opts: rnatwine_pdb::ExportOptions,
    /// The flags the provenance records name.
    pub flags: Flags,
    /// The resolved sequence.
    pub seq: Vec<char>,
}

impl ExportKey {
    /// The key a structure built from `case` under `flags` must carry to be written.
    ///
    /// Re-reads the design's `.top` and `.txt` and re-resolves the sequence, which is
    /// the cheap part of an export — under a millisecond on the designs measured.
    ///
    /// # Errors
    /// Propagates the exporter's sequence resolution.
    pub fn of(
        files: &DesignFiles,
        case: &RelaxationCase,
        flags: &Flags,
        solve: u64,
    ) -> Result<Self> {
        let (top, txt) = files.texts();
        let opts = export_options(flags);
        let (seq, _) = rnatwine_pdb::export::resolve_sequence(
            case,
            top.as_deref(),
            txt.as_deref(),
            case.pos_built.len(),
            opts.random_sequence_seed,
        )
        .context("resolving the export sequence")?;
        Ok(Self { solve, design: files.name.clone(), opts, flags: flags.clone(), seq })
    }
}

/// A ball-and-stick structure, the placement behind it, and what it is valid for.
pub struct ViewStructure {
    /// What the renderer draws.
    pub build: crate::pdb_source::AtomisticBuild,
    /// The placement the renderer's atoms came from, kept so an export needs no
    /// second pipeline run.
    pub placed: rnatwine_pdb::PlacedStructure,
    /// What this structure is a valid export of.
    pub key: ExportKey,
}

impl ViewStructure {
    /// Whether this structure may be written as the export of these coordinates.
    ///
    /// Two tests, both exact. The key must match, and the coordinates the placement
    /// actually read must be bitwise identical to the ones being exported — the second
    /// holds even if a caller mismanages the solve serial.
    #[must_use]
    pub fn is_current_for(&self, key: &ExportKey, pos_nm: &Positions) -> bool {
        &self.key == key && self.placed.pos_ang == to_angstrom(pos_nm)
    }
}

/// A progress report from the export pipeline.
#[derive(Debug, Clone)]
pub struct ExportProgress {
    /// The stage that has just finished.
    pub stage: rnatwine_pdb::progress::Stage,
    /// Where steric relief has got to, when that is the stage running.
    pub relief: Option<rnatwine_pdb::progress::ReliefProgress>,
}

impl ExportProgress {
    /// One line for a status bar.
    #[must_use]
    pub fn line(&self) -> String {
        match &self.relief {
            Some(r) => r.line(),
            None => format!("building atoms: {} done", self.stage.label()),
        }
    }
}

/// What the atomistic worker produced.
pub enum AtomisticOutcome {
    /// The structure, with its validity key.
    Done(Box<ViewStructure>),
    /// The user cancelled. **No structure** — a half-placed one must not be drawn or
    /// written.
    Cancelled,
    /// The build failed. The message is shown, not swallowed.
    Failed(String),
}

/// The observer the atomistic worker installs: polls the cancel flag and publishes
/// stage and relief progress.
struct BuildObserver {
    cancel: Arc<AtomicBool>,
    tx: mpsc::Sender<ExportProgress>,
}

impl rnatwine_pdb::progress::Observer for BuildObserver {
    fn on_stage(
        &mut self,
        stage: rnatwine_pdb::progress::Stage,
    ) -> rnatwine_pdb::progress::Control {
        if self.cancel.load(Ordering::Relaxed) {
            return rnatwine_pdb::progress::Control::Stop;
        }
        // A closed channel means the UI is gone; ignored rather than treated as a
        // reason to stop, exactly as the solve observer does.
        let _ = self.tx.send(ExportProgress { stage, relief: None });
        rnatwine_pdb::progress::Control::Continue
    }

    fn on_relief(
        &mut self,
        p: &rnatwine_pdb::progress::ReliefProgress,
    ) -> rnatwine_pdb::progress::Control {
        if self.cancel.load(Ordering::Relaxed) {
            return rnatwine_pdb::progress::Control::Stop;
        }
        let _ = self.tx.send(ExportProgress {
            stage: rnatwine_pdb::progress::Stage::Relief,
            relief: Some(*p),
        });
        rnatwine_pdb::progress::Control::Continue
    }
}

/// A ball-and-stick build running on a worker thread.
///
/// The same shape as [`SolveHandle`]: spawn, poll once a frame, read `last` for the
/// status line. The build is off the UI thread because steric relief alone is seconds
/// to minutes, and a synchronous build gives the user a frozen window with nothing to
/// read.
pub struct AtomisticHandle {
    progress: Receiver<ExportProgress>,
    result: Receiver<AtomisticOutcome>,
    cancel: Arc<AtomicBool>,
    /// The most recent progress seen, so a UI polling at frame rate loses nothing.
    pub last: Option<ExportProgress>,
    /// Set once the result has been taken.
    finished: bool,
}

impl AtomisticHandle {
    /// Start a build on a worker thread.
    ///
    /// `solve` is the serial that goes into the structure's [`ExportKey`].
    #[must_use]
    pub fn spawn(job: AtomisticJob, solve: u64) -> Self {
        let (ptx, prx) = mpsc::channel();
        let (rtx, rrx) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let c = Arc::clone(&cancel);
        std::thread::spawn(move || {
            let _ = rtx.send(run_atomistic(&job, solve, &ptx, &c));
        });
        Self { progress: prx, result: rrx, cancel, last: None, finished: false }
    }

    /// Ask the build to stop at its next stage or relief report.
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
    pub fn poll(&mut self) -> Option<AtomisticOutcome> {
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
}

/// Everything a ball-and-stick build needs, owned.
///
/// The case is CLONED out of the [`Solved`] rather than shared: `Box<dyn Term>` is
/// `Send` but not `Sync`, so a worker thread can own a case and cannot borrow one. A
/// clone is also what makes the worker's case value-identical to the solved one — a
/// rebuild from the design files would be a different object whenever the files moved
/// under it.
pub struct AtomisticJob {
    /// The design's files.
    pub files: DesignFiles,
    /// The case the solve built.
    pub case: RelaxationCase,
    /// The relaxed coordinates, nm.
    pub pos: Positions,
    /// The flags the solve ran under.
    pub flags: Flags,
}

impl AtomisticJob {
    /// Clone the inputs a build needs out of a finished solve.
    #[must_use]
    pub fn of(solved: &Solved) -> Self {
        Self {
            files: solved.files.clone(),
            case: solved.case.clone(),
            pos: solved.pos.clone(),
            flags: solved.flags.clone(),
        }
    }
}

fn run_atomistic(
    job: &AtomisticJob,
    solve: u64,
    tx: &mpsc::Sender<ExportProgress>,
    cancel: &Arc<AtomicBool>,
) -> AtomisticOutcome {
    let mut obs = BuildObserver { cancel: Arc::clone(cancel), tx: tx.clone() };
    match view_structure(job, solve, &mut obs) {
        Ok(Some(v)) => AtomisticOutcome::Done(Box::new(v)),
        Ok(None) => AtomisticOutcome::Cancelled,
        Err(e) => AtomisticOutcome::Failed(format!("{e:#}")),
    }
}

/// Place a solved design for the viewer, watched by `obs`.
///
/// `Ok(None)` when the observer asked to stop. Shared by the worker and the tests.
///
/// # Errors
/// Propagates the exporter's sequence resolution and placement passes.
pub fn view_structure(
    job: &AtomisticJob,
    solve: u64,
    obs: &mut dyn rnatwine_pdb::progress::Observer,
) -> Result<Option<ViewStructure>> {
    let key = ExportKey::of(&job.files, &job.case, &job.flags, solve)?;
    let (top, txt) = job.files.texts();
    let placed = rnatwine_pdb::export::place_for_pdb_observed(
        &job.case,
        &to_angstrom(&job.pos),
        top.as_deref(),
        txt.as_deref(),
        &key.opts,
        obs,
    )
    .context("atomistic export")?;
    let Some(placed) = placed else { return Ok(None) };
    let build = crate::pdb_source::from_placed(&placed, job.case.pos_built.len());
    Ok(Some(ViewStructure { build, placed, key }))
}

#[cfg(test)]
#[path = "tests/session.rs"]
mod tests;
