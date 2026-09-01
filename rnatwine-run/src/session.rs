//! What the shell does when you press a button: find a design's files, solve it
//! off the UI thread, save the run, write a relaxed `.dat`, export a PDB.
//!
//! Everything here is headless and unit-tested: nothing in this file knows about
//! egui, so the whole load/solve/export path can be exercised without a window.
//! # The worker thread and the cancel button
//!
//! [`SolveHandle::spawn`] runs the fold on a `std::thread` and streams
//! [`Progress`] through an `mpsc` channel. Cancellation is a shared
//! `AtomicBool` the observer polls once per iterate.
//!
//! A cancelled solve returns **no geometry**. That is
//! [`rnatwine_core::solve::lbfgs::Outcome`]'s guarantee and this module keeps
//! it: `SolveOutcome::Cancelled` has no positions field. The live preview is a
//! separate thing — it is a *copy* taken at intervals and explicitly labelled
//! mid-solve, never promoted to a result.
//!
//! # Why not rayon
//!
//! Not cost: a small design's iterate is tens of microseconds, close enough to a
//! rayon fork-join that the overhead would eat the gain, but a large one's is
//! ~1 ms, where intra-iterate parallelism could pay.
//!
//! The reason is determinism. Parallelising the gradient reduction changes the
//! summation order, and floating-point addition is not associative: every energy
//! recorded is the output of one specific sequence of iterates, and the parity
//! suite is written against them. A parallel reduction would move the last digits,
//! leaving no way to tell a real regression from reassociation.
//!
//! The parallelism free of this problem is across *designs* — each solve is
//! independent — which belongs in a batch driver, not in the solver.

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

use crate::runfile::{RunFile, Summary};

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
    /// The user picks `design.dat` (or the forces file, or the `.txt`) and the
    /// rest are located from the stem. Both `<stem>_forces.txt` and `<stem>.txt`
    /// end in `.txt`, so a picked `.txt` is disambiguated by whether its stem
    /// ends in `_forces`.
    ///
    /// # Errors
    ///
    /// Names every required file that is missing, rather than the first — a user
    /// who is short two files should learn that in one message.
    pub fn discover(picked: &Path) -> Result<Self> {
        let dir = picked.parent().unwrap_or_else(|| Path::new("."));
        let file = picked
            .file_name()
            .map(|f| f.to_string_lossy().into_owned())
            .unwrap_or_default();

        // Strip the extension, then `_forces` if the pick was the forces file.
        let stem = file
            .rsplit_once('.')
            .map_or(file.as_str(), |(s, _)| s)
            .to_string();
        let stem = stem.strip_suffix("_forces").unwrap_or(&stem).to_string();
        if stem.is_empty() {
            bail!("{} has no filename stem to work from", picked.display());
        }

        let dat = dir.join(format!("{stem}.dat"));
        let forces = dir.join(format!("{stem}_forces.txt"));
        let txt = dir.join(format!("{stem}.txt"));
        let top = dir.join(format!("{stem}.top"));

        let mut missing = Vec::new();
        for (label, p) in [
            ("<stem>.dat", &dat),
            ("<stem>_forces.txt", &forces),
            ("<stem>.txt", &txt),
        ] {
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
    /// Uses [`rnatwine_core::io::top::read_sequence_with_placeholders`], **not**
    /// the plain reader: designs here carry `N`/`K` placeholders, and the plain
    /// reader returns `[]` for them silently.
    #[must_use]
    pub fn sequence(&self) -> Vec<char> {
        self.top.as_ref().map_or_else(Vec::new, |p| {
            rnatwine_core::io::top::read_sequence_with_placeholders(p)
        })
    }

    /// Whether the recovered sequence carries N/K placeholders — meaning the
    /// design is sequence-degenerate and an export will draw a random
    /// pair-consistent sequence rather than use a designed one.
    #[must_use]
    pub fn has_placeholders(&self) -> bool {
        self.sequence()
            .iter()
            .any(|c| matches!(c, 'N' | 'K' | 'n' | 'k'))
    }

    /// Read the `.top` and `.txt` as text, for the exporter's sequence
    /// resolution.
    #[must_use]
    pub fn texts(&self) -> (Option<String>, Option<String>) {
        (
            self.top
                .as_ref()
                .and_then(|p| std::fs::read_to_string(p).ok()),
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
            summary: Summary::from_report(&self.report, self.solve_s),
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

        Self {
            progress: prx,
            result: rrx,
            cancel,
            preview,
            snapshots,
            last: None,
            finished: false,
        }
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
    /// **This is not a result.** It is the free-variable vector at some iterate,
    /// which is not a minimum and has not been scored. A UI showing it must say
    /// so; `rnatwine_app::app` labels it "mid-solve preview".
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
    match solve_blocking(
        files,
        flags,
        reference,
        Some((tx, cancel, preview, snapshots)),
    ) {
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
/// This is the single solve path shared by the worker thread, the CLI and the
/// tests. Returns `Ok(None)` when the observer cancelled.
///
/// # Errors
///
/// Propagates `build_case`, the assembly and the relaxation.
pub fn solve_blocking(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    let t0 = std::time::Instant::now();
    let mut case = build_case(
        &files.dat,
        &files.forces,
        &files.txt,
        &case_options(flags, reference),
    )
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
        // The assembly record travels with the result: it carries the delivered
        // KL-diagonal stiffness and formed-rest pose convergence, both facts
        // about the model this structure was solved under.
        state,
    }))
}

/// Write the relaxed structure as an oxDNA `.dat`.
///
/// The design's own `.dat` is the template — its header and box line are copied
/// verbatim and the orientation vectors are rotated to follow the relaxed
/// geometry.
///
/// The written file carries a one-line stamp on its `E =` header line naming the
/// run as adopted-path or listing its deviations — see [`crate::provenance`].
/// The flags come from `solved.flags`, the set this structure was actually
/// solved under, so a stamp cannot describe a different run from the
/// coordinates beneath it.
///
/// # Errors
/// Propagates the writer, including a particle-count mismatch, and the write
/// itself.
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
/// **Never the atom count alone.** A torn backbone has the same atom count as a
/// correct structure; the in-tolerance fraction and the defect count are what
/// separate them.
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

/// Export an atomistic PDB.
///
/// `export_pdb` refuses a coordinate array that does not match the topology, so
/// "export before solving" and "export after solving" safely share this one
/// entry point.
///
/// # `flags` is required, not optional
///
/// The written file gets `REMARK 250` records naming the parameter set it
/// came from. Taking the flags as a parameter rather than an ambient
/// default means a caller cannot forget to say which flags it exported
/// under. Pass `&rnatwine_core::config::Flags::adopted()` when exporting
/// from built coordinates that no solve touched.
///
/// # Errors
/// Propagates the exporter, and the re-write that adds the records.
pub fn export_pdb(
    files: &DesignFiles,
    case: &RelaxationCase,
    pos_nm: &Positions,
    flags: &Flags,
    out: impl AsRef<Path>,
) -> Result<ExportSummary> {
    let pos_ang = to_angstrom(pos_nm);
    let (top, txt) = files.texts();
    // Options are DEFAULTS, not configurable from the UI: `kl_relax_ends` is
    // RETRACTED, and `stack_axis_flip` is a test hook for the
    // coordinate-attribution test. Neither is a modelling choice.
    let opts = rnatwine_pdb::ExportOptions::default();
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

    // Added AFTER the writer, not inside it: `rnatwine_pdb::write::render_pdb`'s
    // output is asserted byte-identical against a reference in
    // `writer_parity.rs`, and inserting records there would break that test.
    // REMARK records are not atoms and do not affect the measurements below.
    crate::provenance::stamp_pdb_file(out.as_ref(), flags)
        .with_context(|| format!("adding provenance records to {}", out.as_ref().display()))?;

    Ok(ExportSummary {
        n_atoms: rep.n_atoms,
        in_tolerance: rep.o3p_in_tolerance,
        median_o3p_ang: rep.o3p_median_ang,
        n_defects: rep.n_backbone_defects,
        seq_source: describe_sequence_source(&rep.seq_source),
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
/// # Errors
/// Propagates the exporter.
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
mod tests {
    use super::*;

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("rnatwine_session_{name}"));
        std::fs::create_dir_all(&d).expect("scratch dir");
        d
    }

    fn touch(dir: &Path, name: &str) -> PathBuf {
        let p = dir.join(name);
        std::fs::write(&p, b"x").expect("write");
        p
    }

    #[test]
    fn picking_any_sibling_finds_the_whole_triple() {
        let d = scratch("siblings");
        let dat = touch(&d, "demo.dat");
        let forces = touch(&d, "demo_forces.txt");
        let txt = touch(&d, "demo.txt");
        let top = touch(&d, "demo.top");
        // All four entry points must agree.
        for pick in [&dat, &forces, &txt, &top] {
            let f = DesignFiles::discover(pick).expect("discover");
            assert_eq!(f.name, "demo");
            assert_eq!(f.dat, dat);
            assert_eq!(f.forces, forces);
            assert_eq!(f.txt, txt, "picked {}", pick.display());
            assert_eq!(f.top.as_ref(), Some(&top));
        }
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_forces_pick_is_not_mistaken_for_the_structure_txt() {
        // Both end in `.txt`; the `_forces` suffix disambiguates. Get this
        // wrong and the stem becomes "demo_forces", which finds nothing.
        let d = scratch("forcespick");
        touch(&d, "demo.dat");
        let forces = touch(&d, "demo_forces.txt");
        touch(&d, "demo.txt");
        let f = DesignFiles::discover(&forces).expect("discover");
        assert_eq!(f.name, "demo");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_missing_top_is_normal_and_a_missing_triple_member_is_not() {
        let d = scratch("notop");
        let dat = touch(&d, "plus2.dat");
        touch(&d, "plus2_forces.txt");
        touch(&d, "plus2.txt");
        // A design without a .top must load anyway.
        let f = DesignFiles::discover(&dat).expect("a missing .top is not an error");
        assert!(f.top.is_none());
        assert!(f.sequence().is_empty());

        std::fs::remove_file(d.join("plus2_forces.txt")).expect("remove");
        let e = DesignFiles::discover(&dat).expect_err("a missing forces file IS an error");
        let m = format!("{e}");
        assert!(m.contains("_forces.txt"), "{m}");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn every_missing_file_is_named_at_once_not_just_the_first() {
        let d = scratch("allmissing");
        let dat = d.join("ghost.dat");
        let e = DesignFiles::discover(&dat).expect_err("nothing exists");
        let m = format!("{e}");
        assert!(
            m.contains(".dat") && m.contains("_forces.txt") && m.contains(".txt"),
            "{m}"
        );
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn the_export_summary_line_carries_all_four_numbers() {
        // A torn backbone has the same atom count as a correct structure, so the
        // atom count must never travel alone.
        let s = ExportSummary {
            n_atoms: 15337,
            in_tolerance: 0.9638,
            median_o3p_ang: 1.600,
            n_defects: 26,
            seq_source: "from the .top".into(),
        };
        let l = s.line();
        for token in ["15337", "0.9638", "1.600", "26"] {
            assert!(l.contains(token), "{token} missing from {l:?}");
        }
    }

    #[test]
    fn nanometres_become_angstrom_for_the_exporter() {
        let p = Positions::from_rows(&[[1.0, -2.5, 0.0]]);
        assert_eq!(to_angstrom(&p), vec![[10.0, -25.0, 0.0]]);
    }
}
