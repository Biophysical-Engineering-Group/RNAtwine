//! What the shell does when you press a button: find a design's files, solve it
//! off the UI thread, save the run, write a relaxed `.dat`, export a PDB.
//! Headless and unit-tested - nothing here depends on egui.
//!
//! Long-form notes: docs/app.md

use std::collections::{BTreeMap, BTreeSet};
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

use crate::progress::part;
use crate::runfile::{RampRow, RunFile, Summary};

/// The file triple (plus optional `.top`) that defines a design.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DesignFiles {
    pub name: String,
    /// `<stem>.dat` — the coordinates.
    pub dat: PathBuf,
    /// `<stem>_forces.txt` — the mutual traps.
    pub forces: PathBuf,
    /// `<stem>.txt` — the structure and pseudoknot block.
    pub txt: PathBuf,
    /// `<stem>.top`, the topology, **optional**: without it the export falls back to the `.txt`
    /// sequence block or a random pair-consistent draw.
    pub top: Option<PathBuf>,
    /// Loop roles GIVEN for this run - a config's `[loops]` table, or the app's edits. Per loop
    /// they take precedence over the design's saved roles file.
    pub roles: Option<rnatwine_core::model::loop_roles::Roles>,
}

impl DesignFiles {
    /// Find a design's siblings from any one of its files, naming every missing one at once.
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

        // `_forces.txt` is NOT required: `io::elastic_build::mutual_traps` derives the same
        // traps from the `.txt` dot-bracket.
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
            roles: None,
        })
    }

    /// The sequence recovered from the `.top`, or empty when there is none. Uses the IUPAC
    /// reader, which keeps a degenerate code the four-base reader would drop.
    #[must_use]
    pub fn sequence(&self) -> Vec<char> {
        self.top.as_ref().map_or_else(Vec::new, rnatwine_core::io::top::read_sequence_iupac)
    }

    /// Whether the recovered sequence carries a placeholder (any degenerate code): the design is
    /// sequence-degenerate and an export draws a random pair-consistent sequence.
    #[must_use]
    pub fn has_placeholders(&self) -> bool {
        self.sequence().iter().copied().any(rnatwine_core::io::top::is_placeholder)
    }

    /// Read the `.top` and `.txt` as text, for the exporter's sequence resolution.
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
    pub n_iter: usize,
    pub n_fev: usize,
    pub energy: f64,
    /// **Infinity** norm of the gradient — the same norm the final report uses,
    /// so a reader is not comparing two different quantities.
    pub grad_inf: f64,
    /// The last shape test's rms change over its window, nm (`lbfgs::ShapeStop`).
    pub shape_change_nm: Option<f64>,
}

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
    /// A growth run finished. Carries the per-unit table and the join list it
    /// PRODUCED, which is what makes the structure reproducible.
    Grew(Box<Grown>),
    /// The design has no self-complementary free arm to grow through.
    NothingToGrow,
}

pub struct Solved {
    pub files: DesignFiles,
    /// Every declared loop and the role it was solved under.
    pub loops: Vec<rnatwine_core::model::loop_roles::LoopInfo>,
    pub flags: Flags,
    /// The case, rebuilt and assembled — kept so an export needs no second build.
    pub case: RelaxationCase,
    /// The relaxed coordinates, nm.
    pub pos: Positions,
    pub report: RelaxationReport,
    /// Per-vertex truss strain at the relaxed geometry.
    pub per_vertex: Vec<f64>,
    /// Total energy at the relaxed geometry, from the same evaluation as `per_vertex`, so the
    /// map and its caption describe one geometry.
    pub energy: f64,
    /// `build_case` wall time, seconds.
    pub build_s: f64,
    /// Fold wall time, seconds.
    pub solve_s: f64,
    /// What the assembly built, including the delivered KL-diagonal stiffness and whether the
    /// formed-rest pose converged; neither is recoverable from coordinates or flags.
    pub state: AssemblyState,
    /// What the stiffness ramp measured and did; `None` when it did not run.
    pub ramp: Option<rnatwine_core::solve::cageramp::RampReport>,
    /// What the duplex rest continuation did; `None` when no rest was retargeted.
    pub duplex_rest: Option<rnatwine_core::solve::cageramp::RestReport>,
    /// The single copy the placement fitted from and the per-copy strain is measured
    /// against; `None` for every run that assembles nothing.
    pub copy_baseline: Option<CopyBaseline>,
    /// The junction state this assembly was built in: the pivots named (empty for the drawn
    /// state, and for a run that assembles nothing). After a conformer search, the kept one's.
    pub pivots: Vec<rnatwine_core::model::junction_state::JunctionPivot>,
    /// The assembly this run built, its `pivots` the kept junction state; `None` for a run that
    /// assembles nothing. What a run file records, so an export from it rebuilds the assembly.
    pub assembly: Option<AssemblySpec>,
    /// The relax before the final crossover stage (`xo_stage`), when there was one.
    pub first_stage: Option<FirstStage>,
    /// Without `xo_stage`, the relax before the final solve with every cage whole, when the
    /// phase gate held a loop in it.
    pub gate_first: Option<FirstStage>,
    /// The loops the first solve's phase gate held to rungs (key, edges held off): the
    /// schedule. The final solve, and so the energy, carries every cage whole.
    pub phase_scheduled: BTreeMap<String, usize>,
    /// The kissing-loop break test (`kl_break_test`); when a loop broke, the structure above
    /// is the tested one.
    pub kl_break: Option<crate::klbreak::BreakReport>,
    /// The ring-start search, when it ran: each start, its energy, and the one kept.
    pub ring_starts: Option<RingStarts>,
    /// A supplied start already at a minimum of the run's final model: the stages skipped, the
    /// start's gradient and the threshold. `None` for a run that took its schedule.
    pub start_at_minimum: Option<crate::runfile::StartAtMinimum>,
    /// The clasps' closing order under `kl_close_order = "driver_first"`: the order and each
    /// stage before the usual solves. `None` under `together`.
    pub kl_close: Option<crate::kl_close::KlClose>,
}

/// What an export of a run reads. A finished solve lends its own ([`Solved::parts`]); an earlier
/// run lends its record over a case rebuilt for it, the case a score of it builds ([`score`]).
#[derive(Clone, Copy)]
pub struct RunParts<'a> {
    pub files: &'a DesignFiles,
    pub case: &'a RelaxationCase,
    /// The relaxed coordinates, nm.
    pub pos: &'a Positions,
    pub flags: &'a Flags,
    pub report: &'a RelaxationReport,
}

/// Final energies of a ring's starts within this of the lowest are tied, pN·nm: a tenth of the
/// thermal energy at 37 °C ([`crate::ring_scan::KT_PN_NM`]). Tied starts are reported as a set,
/// and the first of them in search order is kept.
pub const RING_START_TIE_PN_NM: f64 = 0.1 * crate::ring_scan::KT_PN_NM;

/// Which start of a single ring's search ([`RingStart`]) a relax kept, and every start tried.
#[derive(Debug, Clone, PartialEq)]
pub struct RingStarts {
    /// Every start in search order, with its final energy; `None` for a start not relaxed.
    pub tried: Vec<(RingStart, Option<f64>)>,
    /// The start kept: the first in search order of [`Self::tied`].
    pub kept: RingStart,
    /// The starts whose final energies lie within [`RING_START_TIE_PN_NM`] of the lowest, in
    /// search order: one start when nothing ties.
    pub tied: Vec<RingStart>,
    /// The join fit's own belt radius and the chord radius at this size, nm; `None` when the
    /// copies gave no belt.
    pub radii_nm: Option<(f64, f64)>,
}

/// One start of a single ring's search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RingStart {
    /// The belt about the join fit's axis at the fit's own radius.
    BeltFit,
    /// The belt at the radius keeping the fit's copy-to-copy chord (`assembly_belt_chord`).
    BeltChord,
    /// The ring construction about the copy's smallest principal axis (`assembly_expand`).
    Ring,
    /// The belt of a relaxed short chain's bent middle unit about its screw's axis
    /// (`assembly_bent_start`, `model::bent_start`).
    Bent,
}

impl RingStart {
    /// A short word for a table.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::BeltFit => "belt-fit",
            Self::BeltChord => "belt-chord",
            Self::Ring => "ring",
            Self::Bent => "bent-belt",
        }
    }

    /// What the start is.
    #[must_use]
    pub fn describe(self) -> &'static str {
        match self {
            Self::BeltFit => "belt at the join fit's radius",
            Self::BeltChord => "belt at the chord radius",
            Self::Ring => "ring about the copy's principal axis",
            Self::Bent => "belt of the short chain's bent copy",
        }
    }

    /// The flags that relax from this start alone.
    #[must_use]
    pub fn alone(self) -> &'static str {
        match self {
            Self::BeltFit => "assembly_expand = false, assembly_bent_start = false",
            Self::BeltChord => {
                "assembly_expand = false, assembly_belt_chord = true, assembly_bent_start = false"
            }
            Self::Ring => "assembly_belt = false",
            Self::Bent => "assembly_expand = false",
        }
    }
}

/// The relax the final crossover stage started from.
#[derive(Debug, Clone)]
pub struct FirstStage {
    /// Its energy, under its own model (no crossover bend).
    pub energy: f64,
    /// Its termination label.
    pub termination: String,
    /// Its iterations.
    pub iterations: usize,
    /// Its build and fold wall times, seconds.
    pub build_s: f64,
    pub solve_s: f64,
}

/// ONE copy relaxed under the run's own flags with the joined sites unrestrained: the per-copy
/// strain's lone-copy reference (`assembly_strain_report`). Nothing is placed from it. The
/// strain's `E_1` is the lower of it and the copies cut from the relaxed assembly ([`Self::e1`]).
#[derive(Debug, Clone)]
pub struct CopyBaseline {
    /// Relaxed coordinates of the one copy, nm, in the design's own nucleotide order.
    pub pos: Positions,
    /// Its energy, the lone-copy reference.
    pub energy: f64,
    /// Its report, for the termination and gradient ratio that say whether `E_1` is a
    /// minimum or a stall.
    pub report: RelaxationReport,
    /// The copies cut from the relaxed assembly and relaxed again alone
    /// ([`cut_copy_references`]); empty until the assembly is relaxed.
    pub cut: Vec<CutCopy>,
}

/// One copy cut from the relaxed assembly and relaxed again alone under the run's flags, its
/// joined sites unrestrained: the per-copy strain's second reference. It starts at its
/// in-assembly geometry and loses only the joins' restraints.
#[derive(Debug, Clone)]
pub struct CutCopy {
    /// The copy cut, from 0.
    pub copy: usize,
    /// How many copies it stands for: all of an assembly whose copies are alike, else one.
    pub stands_for: usize,
    /// Its energy after the relax.
    pub energy: f64,
    /// Its report, for the termination and gradient ratio.
    pub report: RelaxationReport,
}

/// Which reference the per-copy strain's `E_1` is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrainReference {
    /// The lone copy relaxed from the drawn tile ([`CopyBaseline::energy`]).
    Lone,
    /// The cut copy at this index of [`CopyBaseline::cut`].
    Cut(usize),
}

impl CopyBaseline {
    /// The per-copy strain's `E_1`: the lower of the lone copy and every cut copy, and which it
    /// is. A tie keeps the lone copy.
    #[must_use]
    pub fn e1(&self) -> (f64, StrainReference) {
        self.cut.iter().enumerate().fold((self.energy, StrainReference::Lone), |best, (i, c)| {
            if c.energy < best.0 {
                (c.energy, StrainReference::Cut(i))
            } else {
                best
            }
        })
    }

    /// The report of the reference [`Self::e1`] chose.
    #[must_use]
    pub fn e1_report(&self) -> &RelaxationReport {
        match self.e1().1 {
            StrainReference::Lone => &self.report,
            StrainReference::Cut(i) => &self.cut[i].report,
        }
    }

    /// `(E_N - N * E_1) / N` for an assembly of `copies` copies at energy `e_n`, pN·nm.
    #[must_use]
    pub fn per_copy_strain(&self, e_n: f64, copies: usize) -> f64 {
        let n = copies as f64;
        (e_n - n * self.e1().0) / n
    }

    /// Whether the strain is only a lower bound: `E_N / N` below even the lower reference,
    /// which then did not reach as low an internal energy as a copy does in the assembly.
    #[must_use]
    pub fn is_lower_bound(&self, e_n: f64, copies: usize) -> bool {
        self.per_copy_strain(e_n, copies) < 0.0
    }
}

impl Solved {
    /// The interior score of a relaxed tube or sheet; `None` for anything else.
    #[must_use]
    pub fn lattice_score(
        &self,
    ) -> Option<rnatwine_core::error::Result<rnatwine_core::analysis::lattice_score::LatticeScore>>
    {
        let lat = self.case.assembly.as_ref()?.lattice.as_ref()?;
        Some(rnatwine_core::analysis::lattice_score::score_lattice(
            lat,
            &self.pos,
            self.copy_baseline.as_ref().map(|b| &b.pos),
            &self.report.kl,
        ))
    }

    /// What an export of this solve reads.
    #[must_use]
    pub fn parts(&self) -> RunParts<'_> {
        RunParts {
            files: &self.files,
            case: &self.case,
            pos: &self.pos,
            flags: &self.flags,
            report: &self.report,
        }
    }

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
            assembly: self.assembly.clone(),
            roles: self.files.roles.clone(),
            phase_held: Some(self.phase_scheduled.keys().cloned().collect()),
            start_at_minimum: self.start_at_minimum.clone(),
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

/// What a running solve tells the view besides its iterates: the stage it is in, and for an
/// assembly the model its iterates are positions of (several copies, which the one-copy
/// drawing on screen is not).
/// One finished conformer of a conformer search.
#[derive(Debug, Clone, PartialEq)]
pub struct StateScore {
    /// Its place in the search, from 1.
    pub k: usize,
    pub label: String,
    /// The energy conformers are ranked on: the soft-clasp fold's when the clasp rule ran,
    /// else the final energy. `NaN` when abandoned.
    pub energy: f64,
    /// Its gradient ratio is at most the stall threshold; only converged conformers can be
    /// kept while any converged.
    pub converged: bool,
    /// Abandoned at the end of the rigid-body drive, this many times the lowest energy there
    /// among it and the conformers before it ([`JUNCTION_STATE_CUT`]); never scored.
    pub abandoned: Option<f64>,
}

/// A conformer (junction-state) search in progress: every stacking state is solved, several
/// at once, and the lowest-energy converged one is kept ([`solve_junction_states`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StateSearch {
    /// Conformers to solve.
    pub n: usize,
    /// Those solving now, by place (from 1); the view follows the first.
    pub running: Vec<usize>,
    /// The label of the one the view follows.
    pub label: String,
    /// Every conformer finished so far, in place order.
    pub done: Vec<StateScore>,
    /// The abandon ratio in force, 0 for none.
    pub cut: f64,
}

impl StateSearch {
    /// The best conformer so far under the search's own rule: the lowest energy among the
    /// converged scored ones, or among all scored when none converged yet.
    #[must_use]
    pub fn best(&self) -> Option<&StateScore> {
        let scored = || self.done.iter().filter(|s| s.abandoned.is_none());
        let any = scored().any(|s| s.converged);
        scored().filter(|s| !any || s.converged).min_by(|a, b| a.energy.total_cmp(&b.energy))
    }

    /// Short form for the line over the view: `conformer 3 of 8`, the one drawn.
    #[must_use]
    pub fn short(&self) -> String {
        format!("conformer {} of {}", self.running.first().copied().unwrap_or(0), self.n)
    }

    /// The status line: what is solving, how many are scored or abandoned, the best so far,
    /// and the rule.
    #[must_use]
    pub fn line(&self) -> String {
        let run = match self.running.as_slice() {
            [] => "none solving".to_string(),
            [k] => format!("solving {k} ({})", self.label),
            ks => format!(
                "solving {} at once ({}; the view follows {})",
                ks.len(),
                ks.iter().map(ToString::to_string).collect::<Vec<_>>().join(", "),
                ks[0]
            ),
        };
        let mut t = format!("conformer search, {} conformers: {run}; ", self.n);
        let scored = self.done.iter().filter(|s| s.abandoned.is_none()).count();
        let abandoned = self.done.len() - scored;
        let stalled = self.done.iter().filter(|s| s.abandoned.is_none() && !s.converged).count();
        match self.best() {
            None => t.push_str("none scored yet"),
            Some(b) => t.push_str(&format!(
                "{scored} scored{}, lowest so far {} (E {:.3}{})",
                if stalled > 0 { format!(", {stalled} stalled") } else { String::new() },
                b.label,
                b.energy,
                if b.converged { "" } else { ", not converged" }
            )),
        }
        if abandoned > 0 {
            t.push_str(&format!(
                "; {abandoned} abandoned (over {}x the lowest after the rigid-body drive)",
                self.cut
            ));
        }
        t.push_str(&format!(
            "; after all {}, the lowest-energy converged conformer is kept",
            self.n
        ));
        t
    }
}

/// Asked at the end of a fold's rigid-body drive with the drive's last energy; `false`
/// abandons the fold ([`solve_junction_states`]'s cut).
pub type Gate = Arc<dyn Fn(f64) -> bool + Send + Sync>;

#[derive(Default)]
pub struct Live {
    /// The checkpoint gate, when a conformer search installed one.
    pub gate: Option<Gate>,
    /// A conformer search's progress, when the relax is one (`None` otherwise).
    pub search: Option<StateSearch>,
    /// Build [`Self::start`] for an assembly: a view is watching. The CLI's progress printer
    /// leaves it off and pays nothing for it.
    pub want_start: bool,
    /// The fold's current stage ("final relax"); empty before the first.
    pub phase: String,
    /// The assembled model at the geometry its fold starts from, drawn as the reference
    /// ([`crate::scene::Scene::pos_built`]) its live iterates are superposed on. Taken once.
    pub start: Option<Box<crate::scene::Scene>>,
    /// Where the run is, for its progress bar ([`crate::progress`]).
    pub gauge: crate::progress::RunGauge,
    /// The name of a solve nested in the run's (the one-copy reference solve), shown before
    /// its stage; empty otherwise.
    pub prefix: String,
}

impl Live {
    /// The stage line: the fold's stage, after a nested solve's name.
    #[must_use]
    pub fn stage_line(&self) -> String {
        match (self.prefix.is_empty(), self.phase.is_empty()) {
            (true, _) => self.phase.clone(),
            (false, true) => self.prefix.clone(),
            (false, false) => format!("{} \u{b7} {}", self.prefix, self.phase),
        }
    }
}

/// The observer the worker installs: polls the cancel flag, publishes progress
/// and periodically snapshots the geometry for the live preview.
struct WorkerObserver {
    live: Arc<Mutex<Live>>,
    cancel: Arc<AtomicBool>,
    tx: mpsc::Sender<Progress>,
    /// Free-vertex coordinates at the last snapshot, for the live preview.
    preview: Arc<Mutex<Option<Vec<f64>>>>,
    /// Iterations between preview snapshots.
    every: usize,
    /// Iterations between progress messages; one message per iterate costs more than the solve.
    report_every: usize,
    counter: Arc<AtomicUsize>,
    /// The last iterate's energy, which a checkpoint gate is asked about.
    last_energy: f64,
}

impl Observer for WorkerObserver {
    fn on_iterate(&mut self, p: &LbfgsProgress<'_>) -> Control {
        if self.cancel.load(Ordering::Relaxed) {
            return Control::Stop;
        }
        self.last_energy = p.energy;
        if p.n_iter.is_multiple_of(self.report_every) {
            // A closed channel means the UI is gone; the send result is
            // deliberately ignored rather than treated as a reason to stop.
            let _ = self.tx.send(Progress {
                n_iter: p.n_iter,
                n_fev: p.n_fev,
                energy: p.energy,
                grad_inf: p.grad_inf,
                shape_change_nm: p.shape_change_nm,
            });
        }
        if p.n_iter.is_multiple_of(self.every) && !p.x.is_empty() {
            if let Ok(mut g) = self.preview.lock() {
                *g = Some(p.x.to_vec());
            }
            self.counter.fetch_add(1, Ordering::Relaxed);
        }
        Control::Continue
    }

    fn wants_x(&self, n_iter: usize) -> bool {
        n_iter.is_multiple_of(self.every)
    }

    fn on_phase(&mut self, phase: &str) {
        if let Ok(mut l) = self.live.lock() {
            l.phase = phase.to_string();
            l.gauge.stage = phase.to_string();
        }
    }

    fn on_checkpoint(&mut self, _name: &str) -> Control {
        // Taken out of the lock: the gate may wait on the conformers before this one.
        let gate = self.live.lock().ok().and_then(|l| l.gate.clone());
        match gate {
            Some(g) if !g(self.last_energy) => Control::Stop,
            _ => Control::Continue,
        }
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
    live: Arc<Mutex<Live>>,
    /// The most recent progress seen, so a UI polling at frame rate loses nothing.
    pub last: Option<Progress>,
    /// Set once the result has been taken.
    finished: bool,
}

impl SolveHandle {
    /// Start a solve on a worker thread; returns immediately, poll with [`SolveHandle::poll`].
    #[must_use]
    pub fn spawn(files: DesignFiles, flags: Flags, reference: Option<(PathBuf, PathBuf)>) -> Self {
        Self::spawn_assembled(files, flags, reference, None)
    }

    /// [`SolveHandle::spawn`] with an `[assembly]` block applied first; `None` is `spawn` exactly.
    #[must_use]
    pub fn spawn_assembled(
        files: DesignFiles,
        flags: Flags,
        reference: Option<(PathBuf, PathBuf)>,
        assembly: Option<AssemblySpec>,
    ) -> Self {
        Self::spawn_inner(files, flags, reference, assembly, None)
    }

    /// [`SolveHandle::spawn`] starting from `start` (nm, the solver's frame, one row per
    /// nucleotide) instead of the drawing. The energy minimized is the same: every rest still
    /// comes from the drawing.
    #[must_use]
    pub fn spawn_from(
        files: DesignFiles,
        flags: Flags,
        reference: Option<(PathBuf, PathBuf)>,
        start: Positions,
    ) -> Self {
        Self::spawn_inner(files, flags, reference, None, Some(start))
    }

    /// [`SolveHandle::spawn_from`] for an assembly: `start` holds every copy, in assembled
    /// order. The assembly is built as `assembly` says, in the junction state its pivots name;
    /// pass the flags with the junction search off to relax that one state from `start`.
    #[must_use]
    pub fn spawn_assembled_from(
        files: DesignFiles,
        flags: Flags,
        reference: Option<(PathBuf, PathBuf)>,
        assembly: Option<AssemblySpec>,
        start: Positions,
    ) -> Self {
        Self::spawn_inner(files, flags, reference, assembly, Some(start))
    }

    fn spawn_inner(
        files: DesignFiles,
        flags: Flags,
        reference: Option<(PathBuf, PathBuf)>,
        assembly: Option<AssemblySpec>,
        start: Option<Positions>,
    ) -> Self {
        let (ptx, prx) = mpsc::channel();
        let (rtx, rrx) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let preview = Arc::new(Mutex::new(None));
        let snapshots = Arc::new(AtomicUsize::new(0));
        let live = Arc::new(Mutex::new(Live { want_start: true, ..Live::default() }));

        let c = Arc::clone(&cancel);
        let pv = Arc::clone(&preview);
        let sn = Arc::clone(&snapshots);
        let lv = Arc::clone(&live);
        std::thread::spawn(move || {
            let out = run_solve(
                &files,
                &flags,
                reference.as_ref(),
                assembly.as_ref(),
                start.as_ref(),
                (&ptx, &c, &pv, &sn, &lv),
            );
            let _ = rtx.send(out);
        });

        Self {
            progress: prx,
            result: rrx,
            cancel,
            preview,
            snapshots,
            live,
            last: None,
            finished: false,
        }
    }

    /// Spawn a GROWTH run, units added one at a time and relaxed between, reporting like
    /// [`Self::spawn_assembled`]; the result carries the join list the run PRODUCED.
    #[must_use]
    pub fn spawn_grown(
        files: DesignFiles,
        flags: Flags,
        reference: Option<(PathBuf, PathBuf)>,
        params: GrowthParams,
    ) -> Self {
        let (ptx, prx) = mpsc::channel();
        let (rtx, rrx) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let preview = Arc::new(Mutex::new(None));
        let snapshots = Arc::new(AtomicUsize::new(0));
        let live = Arc::new(Mutex::new(Live { want_start: true, ..Live::default() }));

        let c = Arc::clone(&cancel);
        let pv = Arc::clone(&preview);
        let sn = Arc::clone(&snapshots);
        let lv = Arc::clone(&live);
        std::thread::spawn(move || {
            let out =
                run_grow(&files, &flags, reference.as_ref(), params, (&ptx, &c, &pv, &sn, &lv));
            let _ = rtx.send(out);
        });

        Self {
            progress: prx,
            result: rrx,
            cancel,
            preview,
            snapshots,
            live,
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

    /// Drain progress messages and check for a result, non-blocking; `Some` exactly once.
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

    /// The most recent mid-solve geometry snapshot, if any: an unscored iterate, to be labeled
    /// as a preview.
    #[must_use]
    pub fn preview(&self) -> Option<Vec<f64>> {
        self.preview.lock().ok().and_then(|g| g.clone())
    }

    /// How many preview snapshots have been taken.
    #[must_use]
    pub fn n_snapshots(&self) -> usize {
        self.snapshots.load(Ordering::Relaxed)
    }

    /// The stage the fold is in ("final relax"), prefixed by the conformer when the relax is a
    /// conformer search ("conformer 3 of 8, final relax"); empty before the first.
    #[must_use]
    pub fn phase(&self) -> String {
        self.live
            .lock()
            .map(|l| {
                let stage = l.stage_line();
                let line = match l.search.as_ref().filter(|s| !s.running.is_empty()) {
                    Some(s) if stage.is_empty() => s.short(),
                    Some(s) => format!("{}, {stage}", s.short()),
                    None => stage,
                };
                match (&l.gauge.try_label, line.is_empty()) {
                    (t, _) if t.is_empty() => line,
                    (t, true) => t.clone(),
                    (t, false) => format!("{t} \u{b7} {line}"),
                }
            })
            .unwrap_or_default()
    }

    /// How far the whole run has come, 0 to 1, its running stage `within` (0 to 1) done:
    /// every part, fold and stage counted ([`crate::progress`]). It jumps where a stage or a
    /// part does not run and can fall back where a part reruns, so a display keeps the largest
    /// it has shown.
    #[must_use]
    pub fn progress(&self, within: f32) -> f32 {
        self.live.lock().map(|l| l.gauge.fraction(within)).unwrap_or(0.0)
    }

    /// The run's gauge as it stands: its parts, the batch or fold running, and the stage
    /// ([`crate::progress::RunGauge`]), for a display or a check that reads more than the bar.
    #[must_use]
    pub fn gauge(&self) -> crate::progress::RunGauge {
        self.live.lock().map(|l| l.gauge.clone()).unwrap_or_default()
    }

    /// The conformer search's progress, when the relax is one.
    #[must_use]
    pub fn search(&self) -> Option<StateSearch> {
        self.live.lock().ok().and_then(|l| l.search.clone())
    }

    /// The assembled model the live iterates belong to, once, when an assembly's fold starts
    /// (each unit of a growth run, each junction state of a search, sends its own).
    #[must_use]
    pub fn take_start_scene(&self) -> Option<crate::scene::Scene> {
        self.live.lock().ok().and_then(|mut l| l.start.take()).map(|b| *b)
    }
}

fn case_options(flags: &Flags, reference: Option<&(PathBuf, PathBuf)>) -> CaseOptions {
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = reference {
        opts = opts.with_reference(rd.clone(), rt.clone());
    }
    // Carried on `Flags` since the CLI, app and run file all pass it around; if
    // it did not reach this call it would silently fall back to `coarse`.
    opts.kl_template_source = flags.kl_template_source;
    opts.kl_weld_motif = flags.kl_weld_motif;
    opts.kl_family.clone_from(&flags.kl_family);
    opts.kl_flank_motif = flags.kl_flank_motif;
    opts.elastic.crossover_rest_source = flags.crossover_rest_source;
    opts.symmetric_ring = flags.assembly_symmetric;
    opts
}

/// The design's saved loop-roles file: `<name>.loops.toml` beside its `.dat`.
#[must_use]
pub fn roles_path(files: &DesignFiles) -> PathBuf {
    files.dat.with_file_name(format!("{}.loops.toml", files.name))
}

/// The design's saved loop roles, `None` when it has no roles file.
///
/// # Errors
/// When the file exists but is not a `[loops]` table of roles.
pub fn read_saved_roles(
    files: &DesignFiles,
) -> Result<Option<rnatwine_core::model::loop_roles::Roles>> {
    let p = roles_path(files);
    if !p.exists() {
        return Ok(None);
    }
    let t: toml::Table = std::fs::read_to_string(&p)
        .with_context(|| format!("reading {}", p.display()))?
        .parse()
        .with_context(|| format!("parsing {}", p.display()))?;
    let l = t
        .get("loops")
        .and_then(toml::Value::as_table)
        .with_context(|| format!("{}: no [loops] table", p.display()))?;
    Ok(Some(
        rnatwine_core::model::loop_roles::roles_from_toml(l)
            .with_context(|| p.display().to_string())?,
    ))
}

/// Write `loops`' roles to the design's roles file (only the loops worth writing - see
/// [`rnatwine_core::model::loop_roles::roles_to_save`]).
///
/// # Errors
/// When the file cannot be written.
pub fn save_roles(
    files: &DesignFiles,
    loops: &[rnatwine_core::model::loop_roles::LoopInfo],
) -> Result<PathBuf> {
    let keep = rnatwine_core::model::loop_roles::roles_to_save(loops);
    let mut s = format!(
        "# Kissing-loop roles for {}, written by RNAtwine.\n\
         # close: the halves pair with each other on the tile. open: left free.\n\
         # join: a connector to another copy (free on a lone tile).\n\
         # A loop not listed takes the default rule (loop_roles_default).\n[loops]\n",
        files.name
    );
    for l in loops.iter().filter(|l| keep.contains_key(&l.key)) {
        s.push_str(&format!(
            "{:?} = \"{}\"   # halves drawn {:.1} nm apart\n",
            l.key,
            l.role.as_str(),
            l.drawn_nm
        ));
    }
    let p = roles_path(files);
    std::fs::write(&p, s).with_context(|| format!("writing {}", p.display()))?;
    Ok(p)
}

/// Every declared loop of the design, for one copy alone, and its role: given
/// (`files.roles`), else saved, else the `"ask"` default.
///
/// # Errors
/// When the design cannot be read, its roles file is malformed, or a given or saved role
/// names a loop the design does not declare.
pub fn loop_roles(files: &DesignFiles) -> Result<Vec<rnatwine_core::model::loop_roles::LoopInfo>> {
    loop_roles_joined(files, &BTreeSet::new())
}

/// [`loop_roles`] for a run of `assembly` (`None`: the tile alone): under `"ask"` the loops
/// it joins across copies default to join.
///
/// # Errors
/// As [`loop_roles`].
pub fn loop_roles_for(
    files: &DesignFiles,
    assembly: Option<&AssemblySpec>,
) -> Result<Vec<rnatwine_core::model::loop_roles::LoopInfo>> {
    loop_roles_joined(files, &assembly.map(AssemblySpec::sites_joined_across).unwrap_or_default())
}

/// [`loop_roles`] with the loops a run joins across copies named by key.
///
/// # Errors
/// As [`loop_roles`].
pub fn loop_roles_joined(
    files: &DesignFiles,
    joined: &BTreeSet<String>,
) -> Result<Vec<rnatwine_core::model::loop_roles::LoopInfo>> {
    let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
    let saved = read_saved_roles(files)?;
    rnatwine_core::model::loop_roles::resolve(&inputs, saved.as_ref(), files.roles.as_ref(), joined)
        .with_context(|| format!("loop roles for {}", files.name))
}

/// A solve refused because kissing loops have no role: the
/// design and one line per loop ([`rnatwine_core::model::loop_roles::undecided_lines`]).
/// Its message names the ways to give them one.
#[derive(Debug, Clone, PartialEq)]
pub struct UndecidedLoops {
    /// The design's name.
    pub design: String,
    /// The undecided loops' keys, in declaration order.
    pub keys: Vec<String>,
    /// One line per loop: key, halves, drawn distance.
    pub lines: Vec<String>,
}

impl std::fmt::Display for UndecidedLoops {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        use rnatwine_core::model::loop_roles::CLOSE_LOOP_NM;
        let k = self.keys.first().map_or("KEY", String::as_str);
        writeln!(
            f,
            "{}: {} kissing loop(s) have no role, so the solve was not started. Each is drawn \
             farther apart than {CLOSE_LOOP_NM} nm (the widest clasp a drawn tile closes on \
             itself is drawn 4.148 nm apart) and no join of this run pairs it across copies:",
            self.design,
            self.keys.len()
        )?;
        for l in &self.lines {
            writeln!(f, "  {l}")?;
        }
        writeln!(
            f,
            "Give each one a role - close (the halves pair on the tile), open (left free) or join \
             (a connector to another copy, free on a lone tile) - in any of three ways:"
        )?;
        writeln!(f, "  --role {k}=close on this command (repeatable);")?;
        writeln!(f, "  a [loops] table in the --config file: \"{k}\" = \"close\";")?;
        writeln!(
            f,
            "  saved beside the design: rnatwine loops <design> --role {k}=close --save (writes \
             {}.loops.toml, read by every later run).",
            self.design
        )?;
        Ok(())
    }
}

impl std::error::Error for UndecidedLoops {}

/// Refuse a solve while any loop is undecided ([`UndecidedLoops`]).
///
/// # Errors
/// [`UndecidedLoops`] naming every undecided loop.
pub fn require_roles(
    files: &DesignFiles,
    loops: &[rnatwine_core::model::loop_roles::LoopInfo],
) -> Result<()> {
    use rnatwine_core::model::loop_roles::{undecided, undecided_lines};
    let keys: Vec<String> = undecided(loops).into_iter().map(|l| l.key.clone()).collect();
    if keys.is_empty() {
        return Ok(());
    }
    Err(anyhow::Error::new(UndecidedLoops {
        design: files.name.clone(),
        keys,
        lines: undecided_lines(loops),
    }))
}

/// The build options for `assembly`'s copies of `files` (`None`: the tile alone) under
/// `flags`: the flag-carried choices and the loop roles. The ONE constructor every build goes
/// through. An undecided loop is built with its provisional role: these builds are looked
/// at, validated or exported, not solved; a solve refuses ([`require_roles`]).
///
/// # Errors
/// As [`loop_roles`].
pub fn build_options(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
) -> Result<CaseOptions> {
    let loops = loop_roles_for(files, assembly)?;
    Ok(options_for(flags, reference, &loops, assembly.map_or(1, |a| a.copies)))
}

fn options_for(
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    loops: &[rnatwine_core::model::loop_roles::LoopInfo],
    copies: usize,
) -> CaseOptions {
    let mut o = case_options(flags, reference);
    o.skip_kl_keys = rnatwine_core::model::loop_roles::skip_keys(loops, copies);
    o
}

#[allow(clippy::too_many_arguments)]
fn run_solve(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    start: Option<&Positions>,
    wiring: Wiring<'_>,
) -> SolveOutcome {
    let wiring = Some(wiring);
    match solve_blocking_assembled(files, flags, reference, assembly, start, wiring) {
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
    &'a Arc<Mutex<Live>>,
);

/// Build, assemble, fold and score a design on the calling thread; `Ok(None)` if cancelled.
pub fn solve_blocking(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    start_from: Option<&rnatwine_core::geom::Positions>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    solve_blocking_spec(files, flags, reference, &BuildSpec::Design, start_from, wiring)
}

/// One unit added to a growing assembly.
#[derive(Debug, Clone)]
pub struct GrowthStep {
    /// How many copies the assembly has after this step.
    pub copies: usize,
    /// The arm the unit attached through: parent copy, parent site, the unit's own site. The
    /// parent copy says whether growth branches or extends a chain.
    pub attached: (usize, String, String),
    /// Free arms trial-placed before one was accepted.
    pub tried: usize,
    /// Free arms rejected because the unit would have overlapped what is already there.
    pub blocked: usize,
    /// Radius of gyration after this unit was added and relaxed, nm. Growth prefers the
    /// candidate that keeps it smallest.
    pub rg_nm: f64,
    /// Overlapping nucleotides the ACCEPTED placement started with; zero is a clear fit.
    pub accepted: usize,
    /// The SMALLEST overlap among the placements this step rejected, or zero.
    pub min_blocked: usize,
    /// Zero when the unit was placed clear; otherwise every site rejected it and this is the
    /// overlap of the least-bad placement, taken so growth can continue.
    pub forced: usize,
    /// Free arms available at the start of this step.
    pub free_arms: usize,
    /// The relaxed energy after the unit was added.
    pub energy: f64,
    /// Gradient ratio - read THIS, not the termination label.
    pub grad_ratio: f64,
    /// Hard clashes after relaxing.
    pub clashes: usize,
    /// Placements relaxed this round before one reached a minimum (or the cap was hit);
    /// 1 when the best-scored placement relaxed cleanly.
    pub attempts: usize,
    /// Wall time for the step, seconds.
    pub secs: f64,
}

/// The result of growing an assembly one unit at a time.
pub struct Grown {
    /// The last relaxed state.
    pub solved: Solved,
    /// The join list the growth PRODUCED: which arm each unit actually attached to.
    pub spec: AssemblySpec,
    pub steps: Vec<GrowthStep>,
    /// Whether growth stopped because NO free arm could take a unit without overlapping
    /// the structure. That is a physical result - steric arrest - and not an error.
    pub arrested: bool,
    /// Why growth stopped, for the report.
    pub stopped: String,
}

/// Whether two half-declared arms may pair: a uniquely partnered arm pairs its declared
/// partner only; two palindromic arms pair when they carry the same core, compared by run
/// length and flanks as a proxy for equal sequence.
fn may_pair(
    a: &str,
    b: &str,
    uniq: &std::collections::BTreeMap<String, String>,
    pal: &std::collections::BTreeMap<String, (usize, (usize, usize))>,
) -> bool {
    if let Some(p) = uniq.get(a) {
        return p == b;
    }
    if let Some(p) = uniq.get(b) {
        return p == a;
    }
    match (pal.get(a), pal.get(b)) {
        (Some(x), Some(y)) => x == y,
        _ => false,
    }
}

/// The growth worker, mirroring [`run_solve`].
fn run_grow(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    p: GrowthParams,
    wiring: Wiring<'_>,
) -> SolveOutcome {
    let wiring = Some(wiring);
    let target = match p.target_mg_ml {
        Some(c) => match occupancy_target_for_design(files, c) {
            Ok((occ, _)) => Some(occ),
            Err(e) => return SolveOutcome::Failed(format!("{e:#}")),
        },
        None => p.target_occupancy,
    };
    let start = match &p.resume {
        Some((jp, fp)) => match read_growth_start(jp, fp) {
            Ok((s, _)) => Some(s),
            Err(e) => return SolveOutcome::Failed(format!("{e:#}")),
        },
        None => None,
    };
    match grow_units(
        files,
        flags,
        reference,
        p.copies,
        p.seconds,
        p.seed,
        p.max_overlap,
        p.site_sample,
        p.density_weight,
        target,
        p.conformers,
        p.chunk,
        p.snapshot.as_ref().map(|(d, n)| (d.as_path(), *n)),
        wiring,
        start,
    ) {
        Ok(Some(g)) => SolveOutcome::Grew(Box::new(g)),
        Ok(None) => SolveOutcome::NothingToGrow,
        Err(e) => SolveOutcome::Failed(format!("{e:#}")),
    }
}

/// What a growth run is asked to do.
#[derive(Debug, Clone)]
pub struct GrowthParams {
    /// Stop at this many copies.
    pub copies: usize,
    /// Stop after this many seconds, whichever comes first.
    pub seconds: Option<f64>,
    /// The seed: a run is reproducible from it.
    pub seed: u64,
    /// Overlap a site's best orientation may start with, as a fraction of a unit.
    pub max_overlap: f64,
    /// How many free sites a round scores before choosing.
    pub site_sample: usize,
    /// 1.0 most compact, 0.0 least strained.
    pub density_weight: f64,
    /// How many conformations a new unit may arrive in.
    pub conformers: usize,
    /// Hold the occupied volume fraction here instead of minimizing the radius of
    /// gyration. `None` keeps the one-sided compactness objective.
    pub target_occupancy: Option<f64>,
    /// Units added per relaxation: 1 relaxes after every unit.
    pub chunk: usize,
    /// A density target in mg/mL, converted to an occupancy from the design's own
    /// sequence at run time; takes the place of `target_occupancy` when set.
    pub target_mg_ml: Option<f64>,
    /// Write a structure, its join list and exact positions every `n` copies into this
    /// folder.
    pub snapshot: Option<(PathBuf, usize)>,
    /// Resume from a snapshot: its join list (`.toml`) and positions (`.pos` exact, or an
    /// exported `.cif`, approximate).
    pub resume: Option<(PathBuf, PathBuf)>,
}

impl Default for GrowthParams {
    fn default() -> Self {
        Self {
            copies: 20,
            seconds: None,
            seed: 0,
            max_overlap: 0.25,
            site_sample: 16,
            density_weight: 0.3,
            conformers: 1,
            target_occupancy: None,
            chunk: 1,
            target_mg_ml: None,
            snapshot: None,
            resume: None,
        }
    }
}

/// The join list a growth run produced, as a config the CLI reads back; written beside a
/// snapshot, it makes that snapshot independently reproducible.
#[must_use]
pub fn joins_toml(spec: &AssemblySpec) -> String {
    let mut t = format!(
        "# Written by `rnatwine grow`: which arm each unit actually attached to.\n\n\
         [assembly]\ncopies = {}\n",
        spec.copies
    );
    for j in &spec.joins {
        t.push_str(&format!(
            "\n[[assembly.join]]\na = {{ copy = {}, site = \"{}\" }}\n\
             b = {{ copy = {}, site = \"{}\" }}\n",
            j.a.copy, j.a.site, j.b.copy, j.b.site
        ));
    }
    t
}

/// Where a RESUMED growth run starts: an assembly already grown.
pub struct GrowthStart {
    /// Units in the assembly.
    pub copies: usize,
    /// The join list it was grown with, in order.
    pub joins: Vec<rnatwine_core::model::assembly::Join>,
    /// Its positions, nm, copy-major (`copy * unit + nucleotide`).
    pub pos: rnatwine_core::geom::Positions,
}

/// Write coarse positions, nm, one `x y z` line per nucleotide in model order.
pub fn write_positions_nm(
    path: &std::path::Path,
    pos: &rnatwine_core::geom::Positions,
    copies: usize,
    unit: usize,
) -> std::io::Result<()> {
    let mut t = format!(
        "# rnatwine coarse positions, nm, model order; {copies} copies of {unit} nucleotides\n"
    );
    for r in pos.rows() {
        t.push_str(&format!("{:.6} {:.6} {:.6}\n", r[0], r[1], r[2]));
    }
    std::fs::write(path, t)
}

/// Coordinates to start from or to score, in nm: a run file's relaxed positions (`.rtrun`,
/// exact), an oxDNA configuration (`.dat`, oxDNA length units to 6 decimals, the design's
/// order; an assembly's copies one after another), or positions written by
/// [`write_positions_nm`].
///
/// # Errors
/// The file does not read.
pub fn read_coords_nm(path: &std::path::Path) -> Result<rnatwine_core::geom::Positions> {
    if path.extension().is_some_and(|e| e == "rtrun") {
        Ok(crate::runfile::RunFile::load(path)?.pos)
    } else if path.extension().is_some_and(|e| e == "dat") {
        let c = rnatwine_core::io::elastic_build::read_configuration(path)?;
        let f = rnatwine_core::units::OXU_TO_NM;
        Ok(rnatwine_core::geom::Positions::from_rows(
            &(0..c.com.len()).map(|i| c.com.row(i).map(|x| x * f)).collect::<Vec<_>>(),
        ))
    } else {
        read_positions_nm(path)
    }
}

/// The FNV-1a 64-bit digest of a file's bytes, in hex: names the exact coordinates a run
/// started from or scored. Identifies a file; not a security check.
///
/// # Errors
/// The file does not read.
pub fn file_digest(path: &std::path::Path) -> Result<String> {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in std::fs::read(path).with_context(|| format!("reading {}", path.display()))? {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    Ok(format!("{h:016x}"))
}

/// Read positions written by [`write_positions_nm`].
pub fn read_positions_nm(path: &std::path::Path) -> Result<rnatwine_core::geom::Positions> {
    let text = std::fs::read_to_string(path)?;
    let mut rows = Vec::new();
    for (k, l) in text.lines().enumerate() {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let v: Vec<f64> = l
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()
            .map_err(|e| anyhow::anyhow!("{}: line {}: {e}", path.display(), k + 1))?;
        if v.len() != 3 {
            anyhow::bail!("{}: line {}: expected x y z", path.display(), k + 1);
        }
        rows.push([v[0], v[1], v[2]]);
    }
    Ok(rnatwine_core::geom::Positions::from_rows(&rows))
}

/// Approximate coarse positions, nm, from an exported mmCIF: each nucleotide's C1' atom,
/// in model order. Accurate only to the export's fit residual; a snapshot's `.pos` file
/// is exact, so resume from that whenever there is one.
pub fn positions_from_cif_c1(path: &std::path::Path) -> Result<rnatwine_core::geom::Positions> {
    let text = std::fs::read_to_string(path)?;
    let mut cols: Vec<&str> = Vec::new();
    let mut rows = Vec::new();
    for l in text.lines() {
        if let Some(c) = l.strip_prefix("_atom_site.") {
            cols.push(c.trim());
            continue;
        }
        if cols.is_empty() || !(l.starts_with("ATOM") || l.starts_with("HETATM")) {
            continue;
        }
        let f: Vec<&str> = l.split_whitespace().collect();
        let at = |name: &str| cols.iter().position(|c| *c == name).and_then(|i| f.get(i).copied());
        let atom = at("label_atom_id").or_else(|| at("auth_atom_id")).unwrap_or("");
        // `C1*` is the older spelling of `C1'`.
        if rnatwine_pdb::pdbread::normalize_name(atom.trim_matches('"')) != "C1'" {
            continue;
        }
        let xyz: Vec<f64> = ["Cartn_x", "Cartn_y", "Cartn_z"]
            .iter()
            .map(|c| {
                at(c)
                    .ok_or_else(|| anyhow::anyhow!("{}: no {c} column", path.display()))
                    .and_then(|v| v.parse::<f64>().map_err(Into::into))
            })
            .collect::<Result<_>>()?;
        rows.push([xyz[0] / 10.0, xyz[1] / 10.0, xyz[2] / 10.0]);
    }
    if rows.is_empty() {
        anyhow::bail!("{}: no C1' atoms", path.display());
    }
    Ok(rnatwine_core::geom::Positions::from_rows(&rows))
}

/// A density target in mg/mL as the occupancy growth holds, from the design's own
/// sequence: `(occupancy, mean residue mass g/mol)`.
///
/// # Errors
/// When the design's `.txt` cannot be read or carries no sequence.
pub fn occupancy_target_for_design(files: &DesignFiles, mg_ml: f64) -> Result<(f64, f64)> {
    let text = std::fs::read_to_string(&files.txt)
        .with_context(|| format!("reading {}", files.txt.display()))?;
    let seq = rnatwine_core::io::pyfurnace_pk::sequence_from_text(&text)
        .context("a density target in mg/mL needs the design's sequence, and its .txt has none")?;
    let m = mean_residue_mass(&seq).context("the design's sequence is empty")?;
    Ok((occupancy_for_mg_ml(mg_ml, m), m))
}

/// Where a resumed growth starts, from a snapshot's join list and positions. The flag is
/// whether the positions are exact (`.pos`) rather than an export's C1' sites.
///
/// # Errors
/// When either file cannot be read or the join list has no `[assembly]` table.
pub fn read_growth_start(joins: &Path, from: &Path) -> Result<(GrowthStart, bool)> {
    let t: toml::Table = std::fs::read_to_string(joins)
        .with_context(|| format!("reading {}", joins.display()))?
        .parse()
        .with_context(|| format!("parsing {}", joins.display()))?;
    let a = t
        .get("assembly")
        .and_then(|v| v.as_table())
        .with_context(|| format!("{}: no [assembly] table", joins.display()))?;
    let spec = rnatwine_core::model::assembly::AssemblySpec::from_toml(a)?;
    let exact = from.extension().is_some_and(|e| e == "pos");
    let pos = if exact { read_positions_nm(from)? } else { positions_from_cif_c1(from)? };
    Ok((GrowthStart { copies: spec.copies, joins: spec.joins, pos }, exact))
}

/// Seconds one growth relax takes per attempt at `nt` nucleotides, `C * nt^B`, fitted on 825
/// growth steps (985-28,224 nt); scatter about it is a factor ~1.33 per step.
pub const GROWTH_STEP_C: f64 = 2.730e-4;
/// The exponent of [`GROWTH_STEP_C`].
pub const GROWTH_STEP_B: f64 = 1.480;
/// Mean placement attempts per growth step in the same runs.
pub const GROWTH_ATTEMPTS_MEAN: f64 = 1.06;

/// A growth run's time, estimated before it starts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrowthEstimate {
    /// Relaxations the run will do.
    pub relaxes: usize,
    /// Central estimate, seconds.
    pub seconds: f64,
    /// Low and high ends (x0.7, x1.4): the tile-to-tile spread of the calibration.
    pub low_s: f64,
    /// See `low_s`.
    pub high_s: f64,
}

/// Estimate the wall time to grow from `from` copies to `to`, relaxing every `chunk`
/// units, for a tile of `copy_nt` nucleotides. See [`GROWTH_STEP_C`] for what it rests on.
#[must_use]
pub fn growth_time_estimate(
    copy_nt: usize,
    from: usize,
    to: usize,
    chunk: usize,
) -> GrowthEstimate {
    let chunk = chunk.max(1);
    let (mut n, mut t, mut k) = (from.max(1), 0.0, 0usize);
    while n < to {
        n = (n + chunk).min(to);
        t += GROWTH_STEP_C * ((n * copy_nt) as f64).powf(GROWTH_STEP_B) * GROWTH_ATTEMPTS_MEAN;
        k += 1;
    }
    GrowthEstimate { relaxes: k, seconds: t, low_s: 0.7 * t, high_s: 1.4 * t }
}

/// How many copies a run reaches in `seconds` (central estimate), from `from`.
#[must_use]
pub fn growth_copies_within(copy_nt: usize, from: usize, seconds: f64, chunk: usize) -> usize {
    let chunk = chunk.max(1);
    let (mut n, mut t) = (from.max(1), 0.0);
    loop {
        let next = n + chunk;
        let dt =
            GROWTH_STEP_C * ((next * copy_nt) as f64).powf(GROWTH_STEP_B) * GROWTH_ATTEMPTS_MEAN;
        if t + dt > seconds || next > 100_000 {
            return n;
        }
        t += dt;
        n = next;
    }
}

/// Mean residue mass, g/mol, of an RNA sequence: nucleoside monophosphates in the chain
/// (A 329.21, G 345.21, C 305.18, U 306.17). Letters outside ACGU (N, T) count at the
/// mean of the four. `None` for an empty sequence.
#[must_use]
pub fn mean_residue_mass(seq: &str) -> Option<f64> {
    let (mut m, mut n) = (0.0, 0usize);
    for c in seq.chars().filter(|c| c.is_ascii_alphabetic()) {
        m += match c.to_ascii_uppercase() {
            'A' => 329.21,
            'G' => 345.21,
            'C' => 305.18,
            'U' => 306.17,
            _ => (329.21 + 345.21 + 305.18 + 306.17) / 4.0,
        };
        n += 1;
    }
    (n > 0).then(|| m / n as f64)
}

/// The occupied volume fraction equivalent to an RNA concentration of `mg_ml` for residues
/// of mean mass `residue_da` g/mol. Both are read over the same Rg-matched sphere, so the
/// 0.5 nm^3 per nucleotide cancels out of any comparison made in mg/mL.
#[must_use]
pub fn occupancy_for_mg_ml(mg_ml: f64, residue_da: f64) -> f64 {
    const AVOGADRO: f64 = 6.022_140_76e23;
    // mg/mL = g/L, and 1 L = 1e24 nm^3.
    mg_ml * 1e-24 * 0.5 * AVOGADRO / residue_da
}

/// Occupied volume fraction: 0.5 nm^3 per nucleotide inside the uniform sphere whose radius
/// of gyration matches the structure's (R = Rg * sqrt(5/3)).
fn occupancy(pos: &rnatwine_core::geom::Positions) -> f64 {
    let n = pos.rows().count() as f64;
    let r = radius_of_gyration(pos) * (5.0f64 / 3.0).sqrt();
    let v = 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
    if v > 0.0 {
        0.5 * n / v
    } else {
        0.0
    }
}

/// Radius of gyration, nm - the compactness measure growth is steered by.
fn radius_of_gyration(pos: &rnatwine_core::geom::Positions) -> f64 {
    let n = pos.len();
    if n == 0 {
        return 0.0;
    }
    let mut c = [0.0f64; 3];
    for i in 0..n {
        let r = pos.row(i);
        c[0] += r[0];
        c[1] += r[1];
        c[2] += r[2];
    }
    for v in &mut c {
        *v /= n as f64;
    }
    let mut s2 = 0.0;
    for i in 0..n {
        let r = pos.row(i);
        s2 += (r[0] - c[0]).powi(2) + (r[1] - c[1]).powi(2) + (r[2] - c[2]).powi(2);
    }
    (s2 / n as f64).sqrt()
}

/// A seeded xorshift, so a growth run is reproducible from its seed.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        // Zero is a fixed point of xorshift, so it must not be the state.
        Self(
            seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407)
                | 1,
        )
    }
    fn next_u64(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    /// Fisher-Yates, so every arm order is equally likely.
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = (self.next_u64() % (i as u64 + 1)) as usize;
            v.swap(i, j);
        }
    }
}

/// How many nucleotides of `newc` sit within the report's clash cutoff of `existing`;
/// zero means the unit can be placed there without starting inside the structure.
fn overlap_count(
    existing: &rnatwine_core::geom::Positions,
    newc: &[rnatwine_core::geom::Vec3],
) -> usize {
    use rnatwine_core::analysis::report::CLASH_CUTOFF_NM;
    let c2 = CLASH_CUTOFF_NM * CLASH_CUTOFF_NM;
    let mut n = 0;
    for &a in newc {
        for j in 0..existing.len() {
            let b = existing.row(j);
            let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < c2 {
                n += 1;
                break;
            }
        }
    }
    n
}

/// Placements a growth round relaxes before settling for the best of them.
pub const GROWTH_ATTEMPTS: usize = 4;

/// A growth relax whose final/starting gradient ratio is at or below this reached a
/// minimum; the same criterion the reports use to read a stall.
pub const GROWTH_OK_GRAD_RATIO: f64 = 6e-5;

/// A growth round's candidate join: parent copy, parent site, child site.
type GrowthArm = (usize, String, String);
/// A candidate placement: its density measure (then its combined score), its overlap count,
/// its join and the positions with the new unit placed.
type ScoredPlacement = (f64, usize, GrowthArm, Positions);
/// A placement to try, in order: its overlap count, the overlap it is accepted at when forced
/// (0 otherwise), its join and its positions.
type OrderedPlacement = (usize, usize, GrowthArm, Positions);
/// A tried placement: the relaxed result, its join, its overlap count and forced overlap.
type GrowthAttempt = (Solved, GrowthArm, usize, usize);

/// Grow an assembly ONE UNIT AT A TIME, relaxing between units, each unit attaching to an
/// accessible free arm. When no free arm can take a unit without overlap, growth stops with
/// `arrested` set: steric arrest, a physical result and a lower bound, not a failure.
///
/// # Errors
/// As [`solve_blocking_spec`].
pub fn grow_units(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    max_copies: usize,
    seconds: Option<f64>,
    seed: u64,
    max_overlap_frac: f64,
    site_sample: usize,
    density_weight: f64,
    target_occupancy: Option<f64>,
    conformers: usize,
    chunk: usize,
    snapshot: Option<(&std::path::Path, usize)>,
    wiring: Option<Wiring<'_>>,
    start: Option<GrowthStart>,
) -> Result<Option<Grown>> {
    use rnatwine_core::geom::Positions;
    use rnatwine_core::io::pyfurnace_pk as pk;

    let t_start = std::time::Instant::now();
    // The arms a unit can bind through: half-declared loops whose sequence locates a duplex.
    // A PALINDROMIC arm can take any arm carrying the same core; a UNIQUELY PARTNERED arm
    // pairs exactly one other loop.
    let pkf = pk::read_pseudoknots(&files.txt)?;
    let classified = pk::classify_unpaired(&pkf);
    let mut uniq: std::collections::BTreeMap<String, String> = std::collections::BTreeMap::new();
    let mut pal: std::collections::BTreeMap<String, (usize, (usize, usize))> =
        std::collections::BTreeMap::new();
    for u in &classified {
        match u.seq_match.as_ref() {
            Some(pk::UnpairedKlMatch::Unique { partner, .. }) => {
                uniq.insert(u.key.clone(), partner.clone());
            }
            Some(pk::UnpairedKlMatch::SelfComplementary { bp, flanks }) => {
                pal.insert(u.key.clone(), (*bp, *flanks));
            }
            _ => {}
        }
    }
    let sites_all: Vec<String> = classified
        .iter()
        .filter(|u| uniq.contains_key(&u.key) || pal.contains_key(&u.key))
        .map(|u| u.key.clone())
        .collect();
    if sites_all.is_empty() {
        return Ok(None);
    }
    // (parent arm, child arm) -> the parent's arm and the child's whole copy, as BUILT.
    // At most nine entries for a three-armed tile, built on demand and then reused.
    let mut register: std::collections::BTreeMap<
        (String, String),
        (Vec<rnatwine_core::geom::Vec3>, Vec<rnatwine_core::geom::Vec3>),
    > = std::collections::BTreeMap::new();

    // Each arm's nucleotide range within ONE copy, so a unit can be carried to its
    // parent's relaxed INTERFACE rather than to the parent's average pose.
    let ranges: std::collections::BTreeMap<String, (usize, usize)> = pkf
        .incomplete
        .iter()
        .filter_map(|(k, v)| {
            v.ind_fwd.first().or_else(|| v.ind_rev.first()).map(|&r| (k.clone(), r))
        })
        .collect();

    // A resumed run offsets the seed by its starting size, so it does not replay the
    // site order the original run drew for its first units.
    let mut rng = Rng::new(seed.wrapping_add(start.as_ref().map_or(0, |s| s.copies as u64)));
    let inputs =
        rnatwine_core::model::build::CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
    let l = inputs.conf.com.len();

    let tolerance = (max_overlap_frac.clamp(0.0, 1.0) * l as f64).round() as usize;

    // One copy, relaxed: the structure the first unit attaches to.
    let Some(first) = solve_blocking_spec(files, flags, reference, &BuildSpec::Design, None, None)?
    else {
        return Ok(None);
    };
    let mut prev: Positions = first.pos.clone();
    let mut solved = first;
    let mut joins: Vec<rnatwine_core::model::assembly::Join> = Vec::new();
    let mut steps: Vec<GrowthStep> = Vec::new();
    let mut arrested = false;
    let mut stopped = format!("reached the requested {max_copies} copies");

    // A RESUMED run starts from an assembly already grown, relaxed once from those positions
    // so the first new unit attaches to a minimum even when the positions are approximate.
    let mut n_first = 2usize;
    if let Some(st) = start {
        if st.pos.len() != st.copies * l {
            anyhow::bail!(
                "resume: {} positions for {} copies of a {l}-nucleotide unit (expected {})",
                st.pos.len(),
                st.copies,
                st.copies * l
            );
        }
        let spec = AssemblySpec {
            copies: st.copies,
            joins: st.joins.clone(),
            lattice: None,
            pivots: Vec::new(),
            per_copy: Vec::new(),
        };
        let Some(re) = solve_blocking_spec(
            files,
            flags,
            reference,
            &BuildSpec::Assembled(&spec),
            Some(&st.pos),
            wiring,
        )?
        else {
            return Ok(None);
        };
        println!(
            "resumed           {} copies, {} join(s): re-relaxed to energy {:.6}, grad ratio {:.2e}, {} hard clashes",
            st.copies,
            st.joins.len(),
            re.energy,
            re.report.grad_ratio,
            re.report.n_clashes_045
        );
        prev = re.pos.clone();
        solved = re;
        joins = st.joins;
        n_first = st.copies + 1;
    }
    // `max_copies` 0 grows without a copy limit; a time budget, if given, still applies.
    let n_last = if max_copies == 0 { usize::MAX } else { max_copies };
    // CHUNKED growth: `chunk` units are placed one after another, each against the structure
    // including the chunk's earlier units, and relaxed once at the last. Units inside a chunk
    // carry NaN energy and gradient in the step table.
    let chunk = chunk.max(1);
    let mut pending = 0usize;
    let mut last_snap = n_first.saturating_sub(1);
    let mut csv_rows = 0usize;

    for n in n_first..=n_last {
        let t_step = std::time::Instant::now();
        // Every arm not already carrying a join. The unit's OWN arm is a free choice too:
        // all of these loops share a sequence, so any arm can pair any other.
        let used: std::collections::BTreeSet<(usize, &str)> = joins
            .iter()
            .flat_map(|j| [(j.a.copy, j.a.site.as_str()), (j.b.copy, j.b.site.as_str())])
            .collect();

        // Candidates are scored by the RADIUS OF GYRATION THEY PRODUCE and the most compact
        // acceptable one taken. A kissing loop forms in REGISTER, so the tile's arms are the only
        // orientational freedom.
        let mut sites: Vec<(usize, String)> = Vec::new();
        for kk in 0..n - 1 {
            for ss in &sites_all {
                if !used.contains(&(kk, ss.as_str())) {
                    sites.push((kk, ss.clone()));
                }
            }
        }
        let free_arms = sites.len();
        rng.shuffle(&mut sites);

        // Arrival conformations: `None` is the BUILT tile; the others are relaxed copies already in
        // the assembly, reused as starting points to widen the search.
        let mut donors: Vec<Option<usize>> = vec![None];
        if conformers > 1 {
            let mut pool: Vec<usize> = (0..n - 1).collect();
            rng.shuffle(&mut pool);
            pool.truncate(conformers - 1);
            donors.extend(pool.into_iter().map(Some));
        }
        // Bounded because the structure gains free arms as it grows: sampling keeps the per-round
        // cost flat and the choice random; a larger sample buys a more compact pick.
        sites.truncate(site_sample.max(1));

        let mut tried = 0usize;
        let mut blocked = 0usize;
        let mut min_blocked: Option<usize> = None;
        // Every acceptable placement, scored once the round's range is known: the two measures
        // are normalised across this round's candidates so the weight balances the rankings.
        let mut cands: Vec<ScoredPlacement> = Vec::new();
        let mut fallback: Option<(usize, GrowthArm, Positions)> = None;

        for (kk, psite) in &sites {
            for csite in &sites_all {
                if !may_pair(psite, csite, &uniq, &pal) {
                    continue;
                }
                tried += 1;
                // The child's geometry relative to a parent arm depends only on which arm pairs with
                // which, so the nine combinations are built once and reused.
                let key = (psite.clone(), csite.clone());
                if !register.contains_key(&key) {
                    let probe = AssemblySpec {
                        copies: 2,
                        joins: vec![rnatwine_core::model::assembly::Join {
                            a: rnatwine_core::model::assembly::JoinSite {
                                copy: 0,
                                site: psite.clone(),
                            },
                            b: rnatwine_core::model::assembly::JoinSite {
                                copy: 1,
                                site: csite.clone(),
                            },
                        }],
                        lattice: None,
                        pivots: Vec::new(),
                        per_copy: Vec::new(),
                    };
                    let opts = build_options(files, flags, reference, Some(&probe))?;
                    match rnatwine_core::model::build::build_case_assembled(
                        &inputs,
                        &probe,
                        &opts,
                        placement_options(flags),
                    ) {
                        Ok(c) => {
                            let (a, b) = ranges.get(psite.as_str()).copied().unwrap_or((0, l - 1));
                            let arm: Vec<_> = (a..=b).map(|i| c.pos_built.row(i)).collect();
                            let child: Vec<_> = (l..2 * l).map(|i| c.pos_built.row(i)).collect();
                            register.insert(key.clone(), (arm, child));
                        }
                        Err(_) => continue,
                    }
                }
                let Some((arm_built, child_built)) = register.get(&key) else { continue };
                let (a, b) = ranges.get(psite.as_str()).copied().unwrap_or((0, l - 1));
                let (ca, cb) = ranges.get(csite.as_str()).copied().unwrap_or((0, l - 1));
                let dst: Vec<_> = (kk * l + a..=kk * l + b).map(|i| prev.row(i)).collect();
                let (rot, tr) = rnatwine_core::linalg::rigid_align(arm_built, &dst);
                for &donor in &donors {
                    // A donor copy is re-seated by superimposing ITS OWN PAIRING ARM on the built child's arm,
                    // so the duplex lands where the probe put it and the REGISTER stays exact.
                    let body: Vec<rnatwine_core::geom::Vec3> = match donor {
                        None => child_built.clone(),
                        Some(j) => {
                            let d: Vec<_> = (j * l..(j + 1) * l).map(|i| prev.row(i)).collect();
                            let d_arm: Vec<_> = (ca..=cb).map(|i| d[i]).collect();
                            let c_arm: Vec<_> = (ca..=cb).map(|i| child_built[i]).collect();
                            let (r2, t2) = rnatwine_core::linalg::rigid_align(&d_arm, &c_arm);
                            d.iter()
                                .map(|&q| {
                                    let v = rnatwine_core::linalg::mat_vec(&r2, q);
                                    [v[0] + t2[0], v[1] + t2[1], v[2] + t2[2]]
                                })
                                .collect()
                        }
                    };
                    let unit: Vec<_> = body
                        .iter()
                        .map(|&q| {
                            let v = rnatwine_core::linalg::mat_vec(&rot, q);
                            [v[0] + tr[0], v[1] + tr[1], v[2] + tr[2]]
                        })
                        .collect();
                    let ov = overlap_count(&prev, &unit);
                    let mut rows: Vec<_> = prev.rows().collect();
                    rows.extend(unit);
                    let pos = Positions::from_rows(&rows);
                    let pick = (*kk, psite.clone(), csite.clone());
                    if ov <= tolerance {
                        // With a target, the density term is the DISTANCE from the target occupancy; without one
                        // it is the radius of gyration.
                        let d = match target_occupancy {
                            Some(t) => (occupancy(&pos) - t).abs(),
                            None => radius_of_gyration(&pos),
                        };
                        cands.push((d, ov, pick, pos));
                    } else {
                        blocked += 1;
                        min_blocked = min_blocked.map_or(Some(ov), |m: usize| Some(m.min(ov)));
                        if fallback.as_ref().is_none_or(|(b, _, _)| ov < *b) {
                            fallback = Some((ov, pick, pos));
                        }
                    }
                }
            }
        }

        // Interior preference against the strain of getting there (a one-sided density objective
        // has no equilibrium). `order` is every placement this round may try, best first; a failed
        // relax is dropped and the next tried, up to GROWTH_ATTEMPTS.
        let mut order: Vec<OrderedPlacement> = Vec::new();
        if !cands.is_empty() {
            let w = density_weight.clamp(0.0, 1.0);
            let (rg_lo, rg_hi) =
                cands.iter().fold((f64::MAX, f64::MIN), |(a, b), c| (a.min(c.0), b.max(c.0)));
            let (ov_lo, ov_hi) =
                cands.iter().fold((usize::MAX, 0usize), |(a, b), c| (a.min(c.1), b.max(c.1)));
            // A degenerate range contributes nothing rather than dividing by zero, so a
            // round whose candidates agree on one measure is decided by the other.
            let norm = |v: f64, lo: f64, hi: f64| {
                if hi - lo > 1e-12 {
                    (v - lo) / (hi - lo)
                } else {
                    0.0
                }
            };
            let mut scored: Vec<ScoredPlacement> = cands
                .drain(..)
                .map(|(rg, ov, pick, pos)| {
                    let s = w * norm(rg, rg_lo, rg_hi)
                        + (1.0 - w) * norm(ov as f64, ov_lo as f64, ov_hi as f64);
                    (s, ov, pick, pos)
                })
                .collect();
            // Stable, so ties keep the shuffled site order and a seed stays reproducible.
            scored.sort_by(|a, b| a.0.total_cmp(&b.0));
            order.extend(scored.into_iter().map(|(_, ov, pick, pos)| (ov, 0, pick, pos)));
        } else if let Some((ov, pick, pos)) = fallback.take() {
            // Every site rejected: take the least bad and move on. The relaxation absorbs
            // moderate overlap, and stopping would end a run that can still grow.
            order.push((ov, ov, pick, pos));
        }

        if order.is_empty() {
            arrested = true;
            stopped = format!(
                "STERIC ARREST at {} copies: all {} free arm(s) would put the next unit \
                 inside the structure. A lower bound - accessibility is judged on this \
                 relaxed snapshot, and a fluctuating structure could open one",
                n - 1,
                free_arms
            );
            // Units already placed in an unfinished chunk are relaxed before stopping, so
            // the returned structure is a relaxed one with every recorded join.
            if pending > 0 {
                let spec = AssemblySpec {
                    copies: n - 1,
                    joins: joins.clone(),
                    lattice: None,
                    pivots: Vec::new(),
                    per_copy: Vec::new(),
                };
                if let Some(fin) = solve_blocking_spec(
                    files,
                    flags,
                    reference,
                    &BuildSpec::Assembled(&spec),
                    Some(&prev),
                    wiring,
                )? {
                    if let Some(st) = steps.last_mut() {
                        st.energy = fin.report.energy_final;
                        st.grad_ratio = fin.report.grad_ratio;
                        st.clashes = fin.report.n_clashes_045;
                    }
                    solved = fin;
                }
            }
            break;
        }

        // Inside a chunk: take the best placement, add it unrelaxed, and choose the next
        // unit against the structure as it now stands.
        let relax_now = chunk == 1 || n == n_last || (n + 1 - n_first).is_multiple_of(chunk);
        if !relax_now {
            let (ov, forced_ov, (k, psite, csite), start) =
                order.into_iter().next().expect("order is non-empty here");
            joins.push(rnatwine_core::model::assembly::Join {
                a: rnatwine_core::model::assembly::JoinSite { copy: k, site: psite.clone() },
                b: rnatwine_core::model::assembly::JoinSite { copy: n - 1, site: csite.clone() },
            });
            prev = start;
            pending += 1;
            steps.push(GrowthStep {
                copies: n,
                attached: (k, psite, csite),
                tried,
                blocked,
                accepted: ov,
                rg_nm: radius_of_gyration(&prev),
                min_blocked: min_blocked.unwrap_or(0),
                forced: forced_ov,
                free_arms,
                energy: f64::NAN,
                grad_ratio: f64::NAN,
                clashes: 0,
                secs: t_step.elapsed().as_secs_f64(),
                attempts: 0,
            });
            continue;
        }

        // Relax the best placement, discarding any that does not reach a minimum; when every
        // attempt fails, the closest (lowest gradient ratio) is kept and growth continues.
        let n_try = order.len().min(GROWTH_ATTEMPTS);
        let mut attempts = 0usize;
        let mut best: Option<GrowthAttempt> = None;
        for (ov, forced_ov, pick, start) in order.into_iter().take(n_try) {
            attempts += 1;
            let (k, psite, csite) = pick.clone();
            let mut trial = joins.clone();
            trial.push(rnatwine_core::model::assembly::Join {
                a: rnatwine_core::model::assembly::JoinSite { copy: k, site: psite },
                b: rnatwine_core::model::assembly::JoinSite { copy: n - 1, site: csite },
            });
            let spec = AssemblySpec {
                copies: n,
                joins: trial,
                lattice: None,
                pivots: Vec::new(),
                per_copy: Vec::new(),
            };
            // Wired on every unit: a growth run lasts minutes to hours, and wiring only the
            // final relax leaves a viewer blank and Cancel inert until then.
            let w = wiring;
            let Some(next) = solve_blocking_spec(
                files,
                flags,
                reference,
                &BuildSpec::Assembled(&spec),
                Some(&start),
                w,
            )?
            else {
                return Ok(None);
            };
            let ok = next.report.grad_ratio <= GROWTH_OK_GRAD_RATIO;
            let better =
                best.as_ref().is_none_or(|(b, ..)| next.report.grad_ratio < b.report.grad_ratio);
            if better {
                best = Some((next, pick, ov, forced_ov));
            }
            if ok {
                break;
            }
        }
        let Some((next, (k, psite, csite), ov, forced_ov)) = best else {
            unreachable!("order is non-empty, so at least one attempt ran");
        };
        let accepted = ov;
        let forced = forced_ov;

        // The join the growth CHOSE, recorded now that it is settled.
        joins.push(rnatwine_core::model::assembly::Join {
            a: rnatwine_core::model::assembly::JoinSite { copy: k, site: psite.clone() },
            b: rnatwine_core::model::assembly::JoinSite { copy: n - 1, site: csite.clone() },
        });
        prev = next.pos.clone();
        pending = 0;
        steps.push(GrowthStep {
            copies: n,
            attached: (k, psite, csite),
            tried,
            blocked,
            accepted,
            rg_nm: radius_of_gyration(&next.pos),
            min_blocked: min_blocked.unwrap_or(0),
            forced,
            free_arms,
            energy: next.report.energy_final,
            grad_ratio: next.report.grad_ratio,
            clashes: next.report.n_clashes_045,
            secs: t_step.elapsed().as_secs_f64(),
            attempts,
        });
        // Snapshots carry their own join list and are written as mmCIF (PDB fields overflow at this
        // size); a snapshot failure is reported and stepped over.
        if let Some((dir, every)) = snapshot {
            // Crossing a multiple of `every`, not landing on one: with chunks the relaxed
            // copy counts step by `chunk` and may skip the exact multiple.
            if every > 0 && n / every > last_snap / every {
                last_snap = n;
                let here = AssemblySpec {
                    copies: n,
                    joins: joins.clone(),
                    lattice: None,
                    pivots: Vec::new(),
                    per_copy: Vec::new(),
                };
                let stem = dir.join(format!("copies_{n:04}"));
                if let Err(e) = std::fs::create_dir_all(dir) {
                    eprintln!("snapshot dir {}: {e}", dir.display());
                }
                if let Err(e) = std::fs::write(stem.with_extension("toml"), joins_toml(&here)) {
                    eprintln!("snapshot joins at {n} copies: {e}");
                }
                // The exact coarse positions, so the run can be resumed from this snapshot.
                if let Err(e) = write_positions_nm(&stem.with_extension("pos"), &next.pos, n, l) {
                    eprintln!("snapshot positions at {n} copies: {e}");
                }
                match export_pdb(files, &next.case, &next.pos, flags, stem.with_extension("cif")) {
                    Ok(_) => println!("snapshot          {n} copies -> {}", stem.display()),
                    Err(e) => eprintln!("snapshot cif at {n} copies: {e}"),
                }
            }
            // One CSV row per unit, so progress is readable without parsing the log.
            let csv = dir.join("growth.csv");
            let header = !csv.exists();
            if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(&csv) {
                use std::io::Write;
                if header {
                    let _ = f.write_all(
                        b"copies,onto,parent_site,child_site,tried,blocked,accepted_overlap,forced,rg_nm,energy,grad_ratio,clashes,secs,attempts\n",
                    );
                }
                for st in &steps[csv_rows..] {
                    let _ = f.write_all(
                        format!(
                            "{},{},{},{},{},{},{},{},{:.4},{:.6},{:.3e},{},{:.1},{}\n",
                            st.copies,
                            st.attached.0,
                            st.attached.1,
                            st.attached.2,
                            st.tried,
                            st.blocked,
                            st.accepted,
                            st.forced,
                            st.rg_nm,
                            st.energy,
                            st.grad_ratio,
                            st.clashes,
                            st.secs,
                            st.attempts
                        )
                        .as_bytes(),
                    );
                }
            }
        }

        csv_rows = steps.len();
        solved = next;

        if let Some(budget) = seconds {
            if t_start.elapsed().as_secs_f64() > budget {
                stopped = format!(
                    "wall-clock budget of {budget:.0} s reached at {n} copies, with growth \
                     still possible"
                );
                break;
            }
        }
    }

    let spec = AssemblySpec {
        copies: steps.last().map_or(1, |s| s.copies),
        joins,
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    Ok(Some(Grown { solved, spec, steps, arrested, stopped }))
}

/// [`solve_blocking_assembled`] with a progress line on stderr every `every_s` seconds:
/// elapsed time, iterations, energy and gradient norm. A shorter solve prints nothing.
///
/// # Errors
/// As [`solve_blocking_assembled`].
pub fn solve_with_progress(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    every_s: f64,
) -> Result<Solved> {
    solve_with_progress_from(files, flags, reference, assembly, None, every_s)
}

/// [`solve_with_progress`] from the coordinates `start` (nm, every copy of an assembly in copy
/// order) instead of the built ones, or an assembly's placed copies. The model is built from
/// the design exactly as without it, so the energy minimized is the same.
///
/// # Errors
/// As [`solve_with_progress`], and a start of another nucleotide count.
pub fn solve_with_progress_from(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    start: Option<&rnatwine_core::geom::Positions>,
    every_s: f64,
) -> Result<Solved> {
    let (tx, rx) = mpsc::channel::<Progress>();
    let cancel = Arc::new(AtomicBool::new(false));
    let preview = Arc::new(Mutex::new(None));
    let counter = Arc::new(AtomicUsize::new(0));
    let live = Arc::new(Mutex::new(Live::default()));
    let t0 = std::time::Instant::now();
    let printer = std::thread::spawn(move || {
        let mut last = 0.0f64;
        for p in rx {
            let t = t0.elapsed().as_secs_f64();
            if t - last >= every_s {
                last = t;
                let shape = p.shape_change_nm.map_or(String::new(), |d| {
                    format!(
                        "   shape moved {d:.3} nm / {}",
                        rnatwine_core::solve::lbfgs::SETTLE_WINDOW
                    )
                });
                eprintln!(
                    "progress          {:>7.0} s   iteration {:>7}   energy {:>16.6}   |g| \
                     {:.2e}{shape}",
                    t, p.n_iter, p.energy, p.grad_inf
                );
            }
        }
    });
    let out = solve_blocking_assembled(
        files,
        flags,
        reference,
        assembly,
        start,
        Some((&tx, &cancel, &preview, &counter, &live)),
    );
    drop(tx);
    let _ = printer.join();
    out?.context("the solve reported a cancel nothing requested")
}

/// One relax from `start` with the loops `open` (the case's own keys) released
/// ([`rnatwine_core::model::kl_release`]), under `flags` as given: the break test's warm
/// re-relax. No wiring, no stages beyond what `flags` asks for.
///
/// # Errors
/// As [`solve_blocking`].
pub fn relax_open(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    start: &rnatwine_core::geom::Positions,
    open: &[String],
) -> Result<Solved> {
    let spec = assembly.map_or(BuildSpec::Design, BuildSpec::Assembled);
    solve_one(
        files,
        flags,
        reference,
        &spec,
        Some(start),
        PhaseGate::Off,
        Baseline::Skip,
        None,
        open,
    )?
    .context("a re-relax without wiring cannot be cancelled")
}

/// [`solve_blocking`] with an `[assembly]` block applied first (`None`: unchanged).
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
    if let Some((_, _, _, _, live)) = wiring {
        if let Ok(mut l) = live.lock() {
            let bent = bent_path(flags, &spec, start_from).is_ok();
            l.gauge.declare(run_parts(flags, &spec, bent, true));
        }
    }
    let Some(mut s) = solve_blocking_spec(files, flags, reference, &spec, start_from, wiring)?
    else {
        return Ok(None);
    };
    // The run's last word, so a free copy or a conformer candidate is never tested.
    if flags.kl_break_test {
        let (tested, report) =
            crate::klbreak::kl_break_test(files, flags, reference, assembly, &s)?;
        if let Some(t) = tested {
            s.case = t.case;
            s.pos = t.pos;
            s.report = t.report;
            s.per_vertex = t.per_vertex;
            s.energy = t.energy;
        }
        s.solve_s += report.wall_s;
        s.kl_break = Some(report);
    }
    // The per-copy strain's second reference, from the structure the run reports: each copy
    // cut from it and relaxed again with its joins released (one, when the copies are alike).
    if let (Some(spec), true) = (assembly, s.copy_baseline.is_some()) {
        let cancel = wiring.map(|w| w.1);
        let cut = match wiring {
            Some(w) => {
                if let Ok(mut l) = w.4.lock() {
                    l.phase = CUT_COPY_SOLVE.into();
                    l.gauge.enter(crate::progress::part::CUT_COPY);
                }
                cut_copies_by(spec, &s, |b, start| {
                    solve_shown(files, flags, reference, b, Some(start), w, OneCopy::CutCopy)
                })
            }
            None => cut_copy_references(files, flags, reference, spec, &s, None),
        };
        match cut {
            Ok(cut) => {
                if let Some(b) = s.copy_baseline.as_mut() {
                    b.cut = cut;
                }
            }
            Err(_) if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) => return Ok(None),
            Err(e) => return Err(e),
        }
    }
    Ok(Some(s))
}

/// What to build before folding.
#[derive(Debug, Clone, Copy)]
pub enum BuildSpec<'a> {
    /// The design exactly as it is declared. Every run that names no assembly.
    Design,
    /// Several copies of the design, joined through its own pseudoknot sites.
    Assembled(&'a AssemblySpec),
    /// ONE copy with these pseudoknot keys left unrestrained: the strain-free reference an
    /// assembly's per-copy figure is measured against.
    Unrestrained(&'a [String], &'a [rnatwine_core::model::junction_state::JunctionPivot]),
}

/// `clasp_isomer_other` once `next` is opened after `previous`: kept for the same design,
/// cleared for another, since its keys name the previous design's loops (a loop of the same
/// name in the next design is a different loop). Returns the value and, when something was
/// cleared, the keys that were.
#[must_use]
pub fn isomers_on_open(value: &str, previous: Option<&str>, next: &str) -> (String, Vec<String>) {
    if previous == Some(next) {
        return (value.to_string(), Vec::new());
    }
    let keys = rnatwine_core::model::clasp::isomer_keys(value);
    (String::new(), keys.into_iter().map(str::to_string).collect())
}

/// Relax ONE copy under `flags` with every joined site left unrestrained; `None` for a
/// single copy, which has nothing to measure against.
///
/// # Errors
/// As [`solve_blocking_spec`] on the one-copy build.
pub fn copy_baseline(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
) -> Result<Option<CopyBaseline>> {
    copy_baseline_cancellable(files, flags, reference, spec, None)
}

/// [`copy_baseline`] stopped by `cancel` (an error once it is set: the reference is not
/// reached). Its iterates are not the run's progress and are never published.
///
/// # Errors
/// As [`copy_baseline`], or cancelled.
pub fn copy_baseline_cancellable(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<Option<CopyBaseline>> {
    copy_baseline_by(spec, |b| solve_aside(files, flags, reference, b, None, cancel))
}

/// [`copy_baseline`] on the run's wiring: shown as the run's [`REFERENCE_SOLVE`], its stages
/// and the progress bar with it, its iterates drawn on the copy on screen, and stopped by the
/// run's Cancel.
fn copy_baseline_shown(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    wiring: Wiring<'_>,
) -> Result<Option<CopyBaseline>> {
    copy_baseline_by(spec, |b| {
        solve_shown(files, flags, reference, b, None, wiring, OneCopy::Reference)
    })
}

/// [`copy_baseline`], its one solve by `solve`.
fn copy_baseline_by(
    spec: &AssemblySpec,
    solve: impl FnOnce(&BuildSpec<'_>) -> Result<Solved>,
) -> Result<Option<CopyBaseline>> {
    if spec.copies < 2 {
        return Ok(None);
    }
    let keys = joined_site_keys(spec);
    let solved = solve(&BuildSpec::Unrestrained(&keys, &spec.pivots))?;
    Ok(Some(CopyBaseline {
        pos: solved.pos.clone(),
        energy: solved.energy,
        report: solved.report.clone(),
        cut: Vec::new(),
    }))
}

/// Largest rms, nm, at which two copies of a relaxed assembly count as alike: an exactly
/// symmetric solve gives them to rounding.
pub const COPIES_ALIKE_NM: f64 = 1e-6;

/// Whether every copy of `pos` (`copies` blocks of `copy_nt` nucleotides) superposes on copy 0
/// within [`COPIES_ALIKE_NM`] rms, as the copies of an exactly symmetric ring do.
#[must_use]
pub fn copies_alike(pos: &Positions, copies: usize, copy_nt: usize) -> bool {
    let block = |c: usize| -> Vec<rnatwine_core::geom::Vec3> {
        (c * copy_nt..(c + 1) * copy_nt).map(|i| pos.row(i)).collect()
    };
    let first = block(0);
    (1..copies).all(|c| {
        let other = block(c);
        rnatwine_core::linalg::rigid_fit(&other, &first).2 <= COPIES_ALIKE_NM
    })
}

/// The copies of the relaxed assembly `solved`, each cut out and relaxed again alone under
/// `flags` from where it sits, its joined sites unrestrained: the per-copy strain's second
/// reference. One copy stands for all when the copies are alike ([`copies_alike`], an exactly
/// symmetric ring), and every copy is cut otherwise, a lattice's included. Empty for anything
/// that assembles fewer than two copies.
///
/// # Errors
/// As [`solve_blocking_spec`] on the one-copy builds, or cancelled by `cancel`.
pub fn cut_copy_references(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    solved: &Solved,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<Vec<CutCopy>> {
    cut_copies_by(spec, solved, |b, start| {
        solve_aside(files, flags, reference, b, Some(start), cancel)
    })
}

/// [`cut_copy_references`], each copy's solve by `solve` from the copy cut.
fn cut_copies_by(
    spec: &AssemblySpec,
    solved: &Solved,
    mut solve: impl FnMut(&BuildSpec<'_>, &Positions) -> Result<Solved>,
) -> Result<Vec<CutCopy>> {
    let Some(plan) = solved.case.assembly.as_ref() else { return Ok(Vec::new()) };
    // Copies of different designs have no one reference copy (the report says so at the build).
    let Some(l) = plan.layout.uniform_len() else { return Ok(Vec::new()) };
    let n = plan.copies;
    if n < 2 || solved.pos.len() != n * l {
        return Ok(Vec::new());
    }
    let keys = joined_site_keys(spec);
    let alike = copies_alike(&solved.pos, n, l);
    let cut: Vec<usize> = if alike { vec![0] } else { (0..n).collect() };
    let mut out = Vec::with_capacity(cut.len());
    for c in cut {
        let start = Positions::from_rows(
            &(c * l..(c + 1) * l).map(|i| solved.pos.row(i)).collect::<Vec<_>>(),
        );
        let one = solve(&BuildSpec::Unrestrained(&keys, &solved.pivots), &start)?;
        out.push(CutCopy {
            copy: c,
            stands_for: if alike { n } else { 1 },
            energy: one.energy,
            report: one.report,
        });
    }
    Ok(out)
}

/// Every site a join of `spec` names, sorted: the keys a one-copy reference leaves unrestrained.
fn joined_site_keys(spec: &AssemblySpec) -> Vec<String> {
    let mut keys: Vec<String> =
        spec.joins.iter().flat_map(|j| [j.a.site.clone(), j.b.site.clone()]).collect();
    keys.sort_unstable();
    keys.dedup();
    keys
}

/// One solve on its own wiring, sharing only the run's cancel flag: its iterates are not the
/// run's progress, and nothing of it is published.
fn solve_aside(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start: Option<&Positions>,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<Solved> {
    let (tx, _rx) = mpsc::channel();
    let (preview, snapshots) = (Arc::new(Mutex::new(None)), Arc::new(AtomicUsize::new(0)));
    let live = Arc::new(Mutex::new(Live::default()));
    let quiet = Arc::new(AtomicBool::new(false));
    let c = cancel.unwrap_or(&quiet);
    solve_blocking_spec(
        files,
        flags,
        reference,
        build,
        start,
        Some((&tx, c, &preview, &snapshots, &live)),
    )?
    .context("the one-copy reference solve was canceled")
}

/// The one-copy reference solve before an assembly's relax, by its name in the view.
pub const REFERENCE_SOLVE: &str = "one-copy reference solve";
/// The cut-copy reference solve after an assembly's relax, by its name in the view.
pub const CUT_COPY_SOLVE: &str = "cut-copy reference solve";

/// A one-copy solve inside an assembly's run, shown as the run's while it runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OneCopy {
    /// Before the relax: its iterates are the run's, drawn on the copy on screen (the
    /// assembly's own start replaces it when its fold begins).
    Reference,
    /// After the relax: named, its iterates not drawn over the assembly on screen.
    CutCopy,
}

impl OneCopy {
    fn label(self) -> &'static str {
        match self {
            Self::Reference => REFERENCE_SOLVE,
            Self::CutCopy => CUT_COPY_SOLVE,
        }
    }
}

/// [`solve_aside`] on the run's wiring: its progress and stages the run's, shown under its
/// name ([`nested_in`]); its iterates drawn as [`OneCopy`] says (a view draws an iterate only
/// on a scene of its size).
fn solve_shown(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start: Option<&Positions>,
    wiring: Wiring<'_>,
    which: OneCopy,
) -> Result<Solved> {
    let (tx, cancel, run_preview, run_snapshots, live) = wiring;
    let (preview, snapshots) = (Arc::new(Mutex::new(None)), Arc::new(AtomicUsize::new(0)));
    let w = match which {
        OneCopy::Reference => (tx, cancel, run_preview, run_snapshots, live),
        OneCopy::CutCopy => (tx, cancel, &preview, &snapshots, live),
    };
    let label = which.label();
    nested_in(live, label, || solve_blocking_spec(files, flags, reference, build, start, Some(w)))?
        .with_context(|| format!("the {label} was canceled"))
}

/// Run `solve`, a solve nested in the run's, on the run's live state: shown under `label`,
/// its folds and stages on the gauge (which neither declares nor moves between parts while
/// nested), and the checkpoint gate out of its reach. The live state is as it was
/// afterwards.
fn nested_in<T>(live: &Arc<Mutex<Live>>, label: &str, solve: impl FnOnce() -> T) -> T {
    let saved = live.lock().ok().map(|mut l| {
        let saved = (l.gauge.clone(), l.prefix.clone(), l.phase.clone(), l.gate.take());
        l.prefix = label.to_string();
        l.phase.clear();
        l.gauge.nested += 1;
        l.gauge.batch = None;
        l.gauge.tries = (0, 1);
        l.gauge.try_label.clear();
        l.gauge.fold = (0, 1);
        l.gauge.stage.clear();
        saved
    });
    let out = solve();
    if let (Some((gauge, prefix, phase, gate)), Ok(mut l)) = (saved, live.lock()) {
        l.gauge = gauge;
        l.prefix = prefix;
        l.phase = phase;
        l.gate = gate;
    }
    out
}

/// A lattice's staged template (`template = "staged"`, the lattice style's exception to the
/// drawn start): one copy through its pre-relax ramps only, the final relax cut to one
/// iteration. `None` for any other assembly.
///
/// # Errors
/// As [`copy_baseline`].
pub fn staged_template(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
) -> Result<Option<CopyBaseline>> {
    if !spec
        .lattice
        .as_ref()
        .is_some_and(|l| l.template == rnatwine_core::model::lattice::Template::Staged)
    {
        return Ok(None);
    }
    // The staged tile places the lattice, so it keeps the braces it was built with.
    let f1 = Flags { plain_maxiter: 1, assembly_strain_unbraced: false, ..flags.clone() };
    copy_baseline(files, &f1, reference, spec)
}

/// The designs `spec`'s `[[assembly.copy]]` tables name, read, by copy: what
/// [`PlacementOptions::copy_designs`](rnatwine_core::model::assembly::PlacementOptions) takes.
///
/// # Errors
/// A named design whose files are not all there, or do not read.
pub fn read_copy_designs(spec: &AssemblySpec) -> Result<Vec<(usize, CaseInputs)>> {
    spec.copy_design_paths()
        .map(|(k, p)| {
            let f = DesignFiles::discover(p)
                .with_context(|| format!("copy {k}'s design ([[assembly.copy]] design)"))?;
            let inputs = CaseInputs::read(&f.dat, &f.forces, &f.txt)
                .with_context(|| format!("reading copy {k}'s design {}", f.name))?;
            Ok((k, inputs))
        })
        .collect()
}

/// The placement options the flags ask for. Every assembly is cut from the drawn tile, so no
/// solved copy is passed; a lattice's staged template is set by the caller.
#[must_use]
pub fn placement_options(flags: &Flags) -> rnatwine_core::model::assembly::PlacementOptions<'_> {
    rnatwine_core::model::assembly::PlacementOptions {
        expand: flags.assembly_expand,
        join_duplex: flags.assembly_join_duplex,
        lattice_template: None,
        isomer_other: &flags.clasp_isomer_other,
        facing_offset_nm: flags.assembly_facing_offset_nm,
        belt: flags.assembly_belt,
        belt_radius: belt_radius(flags),
        kl_context_select: true,
        kl_family: &flags.kl_family,
        kl_bkl_motif: true,
        copy_designs: &[],
    }
}

/// The belt radius the flags ask for: the chord radius under `assembly_belt_chord`, else the
/// join fit's own.
#[must_use]
pub fn belt_radius(flags: &Flags) -> rnatwine_core::model::assembly::BeltRadius {
    use rnatwine_core::model::assembly::BeltRadius;
    if flags.assembly_belt_chord {
        BeltRadius::Chord
    } else {
        BeltRadius::Fit
    }
}

/// The stacking states worth solving for an assembly: every combination of the terminal
/// four-way junctions with a moving piece that carries a joined site, each drawn or pivoted
/// (one way, or both when the two turns differ). The drawn state comes first. A junction whose
/// pivot would open a loop the drawing closes within the copy is kept as drawn
/// (`junction_options`). One entry (the drawn state) when no junction qualifies.
///
/// # Errors
/// The design does not read.
pub fn junction_states(
    files: &DesignFiles,
    spec: &AssemblySpec,
) -> Result<Vec<Vec<rnatwine_core::model::junction_state::JunctionPivot>>> {
    Ok(junction_states_noted(files, spec)?.0)
}

/// [`junction_states`], and a line for each junction kept as drawn because its pivot would
/// open a loop the drawing closes within the copy (its two halves in pieces the pivot moves
/// apart).
///
/// # Errors
/// As [`junction_states`].
pub fn junction_states_noted(
    files: &DesignFiles,
    spec: &AssemblySpec,
) -> Result<(Vec<Vec<rnatwine_core::model::junction_state::JunctionPivot>>, Vec<String>)> {
    use rnatwine_core::model::junction_state::{closed_loops_split, pivot, JunctionPivot};
    let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
    let drawn_nm = Positions::from_rows(
        &(0..inputs.conf.com.len())
            .map(|i| inputs.conf.com.row(i).map(|x| x * rnatwine_core::units::OXU_TO_NM))
            .collect::<Vec<_>>(),
    );
    let mut opens = Vec::new();
    let sites: std::collections::BTreeSet<&str> =
        spec.joins.iter().flat_map(|j| [j.a.site.as_str(), j.b.site.as_str()]).collect();
    let mut joined: Vec<usize> = Vec::new();
    for k in inputs.pkf.kissing_loops.iter().filter(|k| sites.contains(k.key.as_str())) {
        joined.extend(k.fwd_range.0..=k.fwd_range.1);
        joined.extend(k.rev_range.0..=k.rev_range.1);
    }
    for (key, raw) in inputs.pkf.incomplete.iter().filter(|(k, _)| sites.contains(k.as_str())) {
        let _ = key;
        for &(a, b) in raw.ind_fwd.iter().chain(raw.ind_rev.iter()) {
            joined.extend(a..=b);
        }
    }
    let mut per_junction: Vec<Vec<Option<JunctionPivot>>> = Vec::new();
    for j in inputs.four_way_junctions() {
        if !j.terminal || !joined.iter().any(|&i| j.moves(i)) {
            continue;
        }
        let within = inputs.pkf.kissing_loops.iter().filter(|k| !sites.contains(k.key.as_str()));
        let opened = closed_loops_split(&j, within, &drawn_nm);
        // The two turns coincide for a junction drawn two-fold symmetric, as layouts draw them.
        let (mut plus, mut minus) = (inputs.conf.com.clone(), inputs.conf.com.clone());
        pivot(&mut plus, None, &j, 1)?;
        pivot(&mut minus, None, &j, -1)?;
        let differ =
            plus.as_slice().iter().zip(minus.as_slice()).any(|(a, b)| (a - b).abs() > 1e-6);
        let (opts, note) = junction_options(j.steps, differ, &opened);
        opens.extend(note);
        if opts.len() > 1 {
            per_junction.push(opts);
        }
    }
    let mut states: Vec<Vec<JunctionPivot>> = vec![Vec::new()];
    for opts in &per_junction {
        states = states
            .iter()
            .flat_map(|s| {
                opts.iter().map(move |o| {
                    let mut t = s.clone();
                    t.extend(o.iter().copied());
                    t
                })
            })
            .collect();
    }
    Ok((states, opens))
}

/// The stackings a junction is solved in: drawn, and pivoted one way, or both when the turns
/// differ. A junction whose pivot would open a loop the drawing closes (`opened`, the loops'
/// keys) is kept as drawn, with a line saying so: the drawn (ground) stacking is the one the
/// design means, and a state that breaks a closed loop is not one it can fold to.
fn junction_options(
    steps: [usize; 4],
    differ: bool,
    opened: &[&str],
) -> (Vec<Option<rnatwine_core::model::junction_state::JunctionPivot>>, Option<String>) {
    use rnatwine_core::model::junction_state::JunctionPivot;
    if !opened.is_empty() {
        let note = format!(
            "junction {steps:?} kept as drawn, not searched: pivoting it would open loop(s) {} \
             (closed in the drawing, halves in pieces the pivot moves apart)",
            opened.join(", ")
        );
        return (vec![None], Some(note));
    }
    let mut opts = vec![None, Some(JunctionPivot { steps, turn: 1 })];
    if differ {
        opts.push(Some(JunctionPivot { steps, turn: -1 }));
    }
    (opts, None)
}

/// Where a conformer stands at the rigid-body checkpoint, for the cut.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Checkpoint {
    /// Not reached yet.
    Pending,
    /// Reached, at this energy.
    At(f64),
    /// Finished (or failed, or was cancelled) without reaching it.
    Never,
}

/// Each conformer's checkpoint and whether it is solving (0 waiting, 1 solving, 2 finished),
/// shared by the search's workers, its gates and its monitor.
type Board = Arc<(Mutex<(Vec<Checkpoint>, Vec<u8>)>, std::sync::Condvar)>;

/// The cut's decision for conformer `k` once every conformer before it has reached the
/// checkpoint or finished: `Some(ratio)` to abandon it, its energy over the lowest among it and
/// those before it. `cut` 0 abandons nothing, and neither does a non-positive lowest energy.
fn cut_ratio(at: &[Checkpoint], k: usize, cut: f64) -> Option<f64> {
    let Checkpoint::At(e) = at[k] else { return None };
    let lo = at[..=k]
        .iter()
        .filter_map(|c| if let Checkpoint::At(x) = c { Some(*x) } else { None })
        .fold(f64::INFINITY, f64::min);
    let r = e / lo;
    (cut > 0.0 && lo > 0.0 && r > cut).then_some(r)
}

/// Assembled size, nucleotides, from which a junction-state search solves its conformers one
/// at a time, each spreading its terms over the standing threads ([`rnatwine_core::solve::pool`]),
/// rather than several at once on one core each.
pub const CONFORMERS_ONE_AT_A_TIME_NT: usize = 4000;

/// A junction-state conformer whose energy after the rigid-body drive exceeds this multiple of
/// the lowest so far is abandoned before its relax.
pub const JUNCTION_STATE_CUT: f64 = 3.0;

/// How many conformers of `n` to solve at once, and why: one at a time for an assembled model
/// of `nt` nucleotides at or above [`CONFORMERS_ONE_AT_A_TIME_NT`], and below it as many as
/// the thread budget allows ([`rnatwine_core::solve::pool::thread_budget`]: half of `cores`,
/// or the thread cap `cap` when one is set, above or below that). With more than one at once,
/// each conformer's solve is serial ([`rnatwine_core::solve::pool::set_serial_on_this_thread`]).
#[must_use]
pub fn conformer_workers(n: usize, nt: usize, cores: usize, cap: Option<usize>) -> (usize, String) {
    let n = n.max(1);
    if nt >= CONFORMERS_ONE_AT_A_TIME_NT {
        return (
            1,
            format!("one at a time: each solve of {nt} nt already runs on several threads"),
        );
    }
    let w = rnatwine_core::solve::pool::thread_budget(cores, cap).min(n);
    let why = match cap {
        Some(c) => format!(
            "{w} at once: the thread budget of {c} ({}, --threads or the app's CPU setting)",
            rnatwine_core::solve::pool::THREADS_ENV
        ),
        None => {
            format!("{w} at once: {nt}-nt solves take one core each, at most half of {cores} cores")
        }
    };
    (w, why)
}

/// Solve an assembly once per junction state (a conformer) and keep the lowest energy among
/// the solves that converged (the lowest overall, with a notice, when none did). The kept
/// result carries a notice listing every conformer and its energy.
///
/// Conformers solve several at a time ([`conformer_workers`]), each an independent solve, so
/// the result does not depend on how many. With [`JUNCTION_STATE_CUT`] above 0, a
/// conformer whose energy at the end of the rigid-body drive exceeds that many times the lowest
/// there among it and the conformers BEFORE it is abandoned: it waits for those, so which are
/// abandoned depends on neither timing nor the worker count. The view is fed from the
/// lowest-numbered conformer still solving.
///
/// # Errors
/// As [`solve_blocking_spec`] on any conformer (the first, by place, that failed).
pub fn solve_junction_states(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    states: &[Vec<rnatwine_core::model::junction_state::JunctionPivot>],
    start_from: Option<&rnatwine_core::geom::Positions>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    use std::sync::Condvar;
    let mut inner = flags.clone();
    inner.assembly_junction_states = rnatwine_core::config::JunctionStates::Off;
    // Every conformer runs the start-up stages: a supplied start is in at most one of the
    // states searched, and the others move to theirs through the stages.
    inner.quick_start = false;
    let n = states.len();
    let cut = JUNCTION_STATE_CUT;
    // The assembled size, from the drawing's one line per nucleotide; unreadable counts as large.
    let nt = std::fs::read_to_string(&files.dat).map_or(usize::MAX, |t| {
        t.lines().skip(3).filter(|l| !l.trim().is_empty()).count() * spec.copies.max(1)
    });
    let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    let (workers, why) = conformer_workers(n, nt, cores, rnatwine_core::solve::pool::thread_cap());
    let stall = rnatwine_core::solve::elastic::STALL_GRAD_RATIO;
    let converged = |s: &Solved| s.report.ratio_unmeasured || s.report.grad_ratio <= stall;
    let rank = |s: &Solved| s.energy;
    let labels: Vec<String> = states
        .iter()
        .map(|st| {
            if st.is_empty() {
                "as drawn".to_string()
            } else {
                st.iter()
                    .map(|p| format!("{:?} {:+}", p.steps, p.turn))
                    .collect::<Vec<_>>()
                    .join(", ")
            }
        })
        .collect();

    // Each conformer's own wiring: its cancel (set by the run's), channel, preview and live
    // state, which the monitor below forwards to the run's for the one the view follows.
    let want_start = wiring.is_some_and(|(_, _, _, _, l)| l.lock().is_ok_and(|l| l.want_start));
    let cancels: Vec<Arc<AtomicBool>> = (0..n).map(|_| Arc::new(AtomicBool::new(false))).collect();
    let (txs, rxs): (Vec<_>, Vec<_>) = (0..n).map(|_| mpsc::channel::<Progress>()).unzip();
    let previews: Vec<Arc<Mutex<Option<Vec<f64>>>>> =
        (0..n).map(|_| Arc::new(Mutex::new(None))).collect();
    let counters: Vec<Arc<AtomicUsize>> = (0..n).map(|_| Arc::new(AtomicUsize::new(0))).collect();
    let board: Board =
        Arc::new((Mutex::new((vec![Checkpoint::Pending; n], vec![0; n])), Condvar::new()));
    let abandoned: Arc<Mutex<Vec<Option<f64>>>> = Arc::new(Mutex::new(vec![None; n]));
    let lives: Vec<Arc<Mutex<Live>>> = (0..n)
        .map(|k| {
            let (b, ab) = (Arc::clone(&board), Arc::clone(&abandoned));
            let gate: Gate = Arc::new(move |e: f64| {
                let (m, cv) = &*b;
                let Ok(mut g) = m.lock() else { return true };
                g.0[k] = Checkpoint::At(e);
                cv.notify_all();
                if cut <= 0.0 {
                    return true;
                }
                while g.0[..k].contains(&Checkpoint::Pending) {
                    let Ok(next) = cv.wait(g) else { return true };
                    g = next;
                }
                match cut_ratio(&g.0, k, cut) {
                    Some(r) => {
                        if let Ok(mut a) = ab.lock() {
                            a[k] = Some(r);
                        }
                        false
                    }
                    None => true,
                }
            });
            Arc::new(Mutex::new(Live { want_start, gate: Some(gate), ..Live::default() }))
        })
        .collect();
    let next = AtomicUsize::new(0);
    let results: Vec<Mutex<Option<Result<Option<Solved>>>>> =
        (0..n).map(|_| Mutex::new(None)).collect();

    std::thread::scope(|sc| {
        for _ in 0..workers {
            sc.spawn(|| loop {
                // Several conformers at once take a core each: their terms stay on it.
                rnatwine_core::solve::pool::set_serial_on_this_thread(workers > 1);
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= n {
                    break;
                }
                if let Ok(mut g) = board.0.lock() {
                    g.1[k] = 1;
                }
                let mut s = spec.clone();
                s.pivots = states[k].clone();
                let out = solve_blocking_spec(
                    files,
                    &inner,
                    reference,
                    &BuildSpec::Assembled(&s),
                    start_from,
                    Some((&txs[k], &cancels[k], &previews[k], &counters[k], &lives[k])),
                );
                if let Ok(mut r) = results[k].lock() {
                    *r = Some(out);
                }
                if let Ok(mut g) = board.0.lock() {
                    if g.0[k] == Checkpoint::Pending {
                        g.0[k] = Checkpoint::Never;
                    }
                    g.1[k] = 2;
                }
                board.1.notify_all();
            });
        }
        // The monitor: the run's Cancel reaches every conformer, and the view is fed from the
        // lowest-numbered one solving.
        let mut seen = vec![0usize; n];
        let mut focus = usize::MAX;
        let mut grads: Vec<Option<f64>> = vec![None; n];
        let mut follows = vec![crate::progress::StageFollow::default(); n];
        let mut reached = vec![0.0_f32; n];
        loop {
            let (status, done_all) = match board.0.lock() {
                Ok(g) => (g.1.clone(), g.1.iter().all(|&x| x == 2)),
                Err(_) => break,
            };
            if let Some((tx, cancel, preview, snapshots, live)) = wiring {
                if cancel.load(Ordering::Relaxed) {
                    cancels.iter().for_each(|c| c.store(true, Ordering::Relaxed));
                }
                let running: Vec<usize> = (0..n).filter(|&k| status[k] == 1).collect();
                let f = running.first().copied();
                for (k, rx) in rxs.iter().enumerate() {
                    let mut last = None;
                    while let Ok(p) = rx.try_recv() {
                        last = Some(p);
                    }
                    if let Some(p) = &last {
                        grads[k] = Some(p.grad_inf);
                    }
                    if let (Some(p), Some(fk)) = (last, f) {
                        if k == fk {
                            let _ = tx.send(p);
                        }
                    }
                }
                if let Some(fk) = f {
                    let c = counters[fk].load(Ordering::Relaxed);
                    if c != seen[fk] || fk != focus {
                        seen[fk] = c;
                        if let (Ok(src), Ok(mut dst)) = (previews[fk].lock(), preview.lock()) {
                            if src.is_some() {
                                dst.clone_from(&src);
                                snapshots.fetch_add(1, Ordering::Relaxed);
                            }
                        }
                    }
                    focus = fk;
                }
                let (phase, start, lead) = match f.map(|fk| lives[fk].lock()) {
                    Some(Ok(mut l)) => (l.stage_line(), l.start.take(), l.gauge.clone()),
                    _ => (String::new(), None, crate::progress::RunGauge::default()),
                };
                let finished = status.iter().filter(|&&x| x == 2).count();
                let (spent, on) = batch_work(
                    &lives,
                    |k| status[k] == 1,
                    |k| status[k] == 2,
                    &grads,
                    &mut follows,
                    &mut reached,
                );
                let ab = abandoned.lock().map(|a| a.clone()).unwrap_or_default();
                let res: Vec<Option<StateScore>> = (0..n)
                    .map(|k| {
                        if status[k] != 2 {
                            return None;
                        }
                        if let Some(r) = ab[k] {
                            return Some(StateScore {
                                k: k + 1,
                                label: labels[k].clone(),
                                energy: f64::NAN,
                                converged: false,
                                abandoned: Some(r),
                            });
                        }
                        let g = results[k].lock().ok()?;
                        match g.as_ref()? {
                            Ok(Some(out)) => Some(StateScore {
                                k: k + 1,
                                label: labels[k].clone(),
                                energy: rank(out),
                                converged: converged(out),
                                abandoned: None,
                            }),
                            _ => None,
                        }
                    })
                    .collect();
                if let Ok(mut l) = live.lock() {
                    l.phase = phase;
                    if start.is_some() {
                        l.start = start;
                    }
                    l.gauge.batch = Some(crate::progress::Batch {
                        done: finished,
                        spent,
                        n,
                        at_once: running.len().max(1),
                        lead: Box::new(lead),
                        running: Some(on),
                    });
                    l.search = Some(StateSearch {
                        n,
                        running: running.iter().map(|k| k + 1).collect(),
                        label: f.map(|fk| labels[fk].clone()).unwrap_or_default(),
                        done: res.into_iter().flatten().collect(),
                        cut,
                    });
                }
            }
            if done_all {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
    });

    if wiring.is_some_and(|(_, c, _, _, _)| c.load(Ordering::Relaxed)) {
        return Ok(None);
    }
    let ab = abandoned.lock().map(|a| a.clone()).unwrap_or_default();
    let mut solved: Vec<(usize, Solved)> = Vec::new();
    for (k, r) in results.into_iter().enumerate() {
        match r.into_inner().ok().flatten() {
            Some(Ok(Some(out))) => solved.push((k, out)),
            Some(Ok(None)) if ab[k].is_some() => {}
            Some(Ok(None)) | None => return Ok(None),
            Some(Err(e)) => return Err(e.context(format!("conformer {} ({})", k + 1, labels[k]))),
        }
    }
    let any_converged = solved.iter().any(|(_, s)| converged(s));
    let best = (0..solved.len())
        .filter(|&i| !any_converged || converged(&solved[i].1))
        .min_by(|&a, &b| rank(&solved[a].1).total_cmp(&rank(&solved[b].1)))
        .unwrap_or(0);
    let n_ab = ab.iter().filter(|a| a.is_some()).count();
    let mut lines = vec![format!(
        "junction states: {} solved{} (terminal four-way junctions whose moving pieces carry a \
         joined site, each drawn or pivoted; {why}); kept the lowest energy{}",
        solved.len(),
        if n_ab > 0 {
            format!(
                ", {n_ab} abandoned over {cut}x the lowest energy after the rigid-body drive \
                 among themselves and the conformers before them"
            )
        } else {
            String::new()
        },
        if any_converged {
            " among the converged solves"
        } else {
            " - NONE CONVERGED, read it as unconverged"
        }
    )];
    let kept = solved[best].0;
    for k in 0..n {
        if let Some(r) = ab[k] {
            lines.push(format!(
                "  {:<44} abandoned after the rigid-body drive at {r:.2}x",
                labels[k]
            ));
            continue;
        }
        let Some((_, s)) = solved.iter().find(|(i, _)| *i == k) else { continue };
        lines.push(format!(
            "  {:<44} E {:>12.3}  grad ratio {:.2e}{}{}",
            labels[k],
            s.energy,
            s.report.grad_ratio,
            if converged(s) { "" } else { "  (stalled)" },
            if k == kept { "  <- kept" } else { "" }
        ));
    }
    let (_, mut out) = solved.swap_remove(best);
    out.flags = flags.clone();
    if let Some(plan) = out.case.assembly.as_mut() {
        plan.notices.extend(lines);
    }
    Ok(Some(out))
}

/// Write an assembly's STARTING structure, built and placed but not relaxed, for checking
/// a start by eye before paying for the relax.
///
/// # Errors
/// When the build fails or the export cannot be written.
pub fn export_assembly_start(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    out: &Path,
) -> Result<ExportSummary> {
    let staged = staged_template(files, flags, reference, spec)?;
    let mut opts = build_options(files, flags, reference, Some(spec))?;
    opts.junction_pivots = spec.pivots.clone();
    let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
    let copy_inputs = read_copy_designs(spec)?;
    let mut popts = placement_options(flags);
    popts.lattice_template = staged.as_ref().map(|b| &b.pos);
    popts.copy_designs = &copy_inputs;
    let case = build_case_assembled(&inputs, spec, &opts, popts)
        .with_context(|| format!("build_case({})", files.name))?;
    let start = case
        .assembly
        .as_ref()
        .and_then(|p| p.start_nm.clone())
        .unwrap_or_else(|| case.pos_built.clone());
    export_pdb(files, &case, &start, flags, out)
}

/// What [`solve_blocking_spec`] builds before folding, and [`score`] before scoring.
struct Built {
    case: RelaxationCase,
    loops: Vec<rnatwine_core::model::loop_roles::LoopInfo>,
    baseline: Option<CopyBaseline>,
    build_s: f64,
    /// Where an assembly's fold starts when no start is supplied, when the placement gives one.
    assembled_start: Option<rnatwine_core::geom::Positions>,
}

/// Which loops a solve's phase gate holds to rungs. The gate sets the schedule only: the final
/// solve of every run has none, so the energy a run minimises is one function of the
/// coordinates, and the gate is read where the solve starts, so a relax from a shape whose
/// loops are formed (its own result, say) runs the final solve alone.
#[derive(Debug, Clone, Copy)]
pub(crate) enum PhaseGate<'a> {
    /// Loops unmet where the solve starts are held to rungs: the coordinates the solve is given,
    /// else the build's own start (an assembly's placement, a design's drawn tile).
    Start(Option<&'a rnatwine_core::geom::Positions>),
    /// No gate: every cage whole. The final solve of every run, the break test's re-relaxes,
    /// and what a score evaluates.
    Off,
}

/// When a build runs an assembly's one-copy reference solve ([`copy_baseline`], under
/// `assembly_strain_report`): only for a solve whose result the run reports. The reference is
/// a solve of its own, the same whatever follows, so skipping it elsewhere changes no result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Baseline {
    /// The result is reported (a run's last fold): run it.
    Run,
    /// The result is not reported with it (a first fold a final stage follows, a score, a
    /// gradient check, the break test's re-relaxes): skip it.
    Skip,
    /// A run's first fold with no final stage set: run it unless the build's phase gate frees
    /// loops, when a final solve follows and runs its own.
    UnlessFreed,
}

/// The case for `build`: the placement for an assembly, then the build, its phase gate read as
/// `gate` says and its start lines describing `start` (the coordinates the fold is given, when
/// it is given any), then the one-copy reference solve as `baseline` says. `None` when
/// cancelled.
#[allow(clippy::too_many_arguments)]
fn build_for(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    gate: PhaseGate<'_>,
    baseline_when: Baseline,
    wiring: Option<Wiring<'_>>,
    extra_open: &[String],
    start: Option<&rnatwine_core::geom::Positions>,
) -> Result<Option<Built>> {
    // Every loop needs a role before anything is solved, the free copy included. The free copy
    // (`Unrestrained`) leaves the assembly's joined sites free, so they are its joined loops.
    let joined: BTreeSet<String> = match build {
        BuildSpec::Assembled(spec) => spec.sites_joined_across(),
        BuildSpec::Unrestrained(keys, _) => keys.iter().cloned().collect(),
        BuildSpec::Design => BTreeSet::new(),
    };
    let loops = loop_roles_joined(files, &joined)?;
    require_roles(files, &loops)?;
    // A lattice's Staged template: the same one-copy solve through its pre-relax ramps only (the
    // final relax cut to one iteration).
    let staged = match build {
        BuildSpec::Assembled(spec) => staged_template(files, flags, reference, spec)?,
        _ => None,
    };

    let t0 = std::time::Instant::now();
    let copies = match build {
        BuildSpec::Assembled(s) => s.copies,
        _ => 1,
    };
    let mut opts = options_for(flags, reference, &loops, copies);
    // Loops the break test releases, by the case's own keys (a copy's `k#c`, a join's
    // `a#c->b#d`): built closed, the coupling across them removed.
    opts.release_kl_keys.extend(extra_open.iter().cloned());
    match gate {
        PhaseGate::Off => opts.phase_gate = false,
        // Read where the solve starts; with no start given the build reads its own.
        PhaseGate::Start(at) => opts.phase_gate_at = at.cloned(),
    }
    // The report's start lines describe the start the fold is given.
    opts.start_at = start.cloned();
    let case = match build {
        BuildSpec::Design => build_case(&files.dat, &files.forces, &files.txt, &opts),
        BuildSpec::Unrestrained(keys, pivots) => {
            opts.skip_kl_keys.extend(keys.iter().cloned());
            // The joined sites carry no braces on the assembly's copies, so neither here.
            if flags.assembly_strain_unbraced {
                opts.unbraced_kl_keys.extend(keys.iter().cloned());
            }
            opts.junction_pivots = pivots.to_vec();
            build_case(&files.dat, &files.forces, &files.txt, &opts)
        }
        BuildSpec::Assembled(spec) => {
            let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
            let copy_inputs = read_copy_designs(spec)?;
            let mut popts = placement_options(flags);
            popts.lattice_template = staged.as_ref().map(|b| &b.pos);
            popts.copy_designs = &copy_inputs;
            opts.junction_pivots = spec.pivots.clone();
            build_case_assembled(&inputs, spec, &opts, popts)
        }
    }
    .with_context(|| format!("build_case({})", files.name))?;
    let mut case = case;
    if let (BuildSpec::Assembled(spec), Some(plan)) = (build, case.assembly.as_mut()) {
        if spec.has_copy_designs() && flags.assembly_strain_report {
            plan.notices.push(
                "the per-copy strain is not reported: it is measured against one lone copy of \
                 one design, and these copies are cut from different designs"
                    .to_string(),
            );
        }
    }
    let build_s = t0.elapsed().as_secs_f64();
    // The free copy the per-copy strain figure subtracts (`assembly_strain_report`); nothing is
    // placed from it, so it runs after the build, and only for a result the run reports
    // ([`Baseline`]). `None` for everything that assembles nothing, which is every design run.
    // Shown in the view by name, with its stages and the run's progress bar, its iterates drawn
    // on the copy on screen, and stopped by the run's Cancel.
    let wanted = match baseline_when {
        Baseline::Run => true,
        Baseline::Skip => false,
        Baseline::UnlessFreed => case.phase_free_loops.is_empty(),
    };
    let baseline = match build {
        BuildSpec::Assembled(spec)
            if wanted && flags.assembly_strain_report && !spec.has_copy_designs() =>
        {
            let cancel = wiring.map(|w| w.1);
            let got = match wiring {
                Some(w) => copy_baseline_shown(files, flags, reference, spec, w),
                None => copy_baseline_cancellable(files, flags, reference, spec, None),
            };
            match got {
                Ok(b) => b,
                Err(_) if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) => return Ok(None),
                Err(e) => return Err(e),
            }
        }
        _ => None,
    };
    // A placed start (facing, belt, swung arms, a turned isomer, a lattice); rests stay drawn.
    let assembled_start = case.assembly.as_ref().and_then(|p| p.start_nm.clone());
    Ok(Some(Built { case, loops, baseline, build_s, assembled_start }))
}

/// [`solve_blocking`] over an explicit [`BuildSpec`]. Under `xo_stage`, two relaxes: the relax,
/// then the final crossover stage ([`Flags::final_stage`]) from its result, the second returned
/// with the first's times added and its summary in [`Solved::first_stage`]. Without it, a relax
/// whose phase gate held a loop is followed the same way by a final solve with every cage whole
/// ([`Solved::gate_first`]). The first solve's gate is the schedule ([`Solved::phase_scheduled`]);
/// the final solve has none. Each is a whole relax, an assembly's junction-state search included.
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
    // The bent-copy start: a chain or ring whose joins repeat starts from a relaxed short chain
    // of the same joins. A chain, or a belt started alone, takes it here; the ring-start search
    // relaxes it as one more start. Any other assembly starts as before, and says why.
    let mut bent_notes = Vec::new();
    let path = bent_path(flags, build, start_from);
    if let Some((_, _, _, _, live)) = wiring {
        if let Ok(mut l) = live.lock() {
            l.gauge.declare(run_parts(flags, build, path.is_ok(), false));
        }
    }
    if let BuildSpec::Assembled(spec) = build {
        match path {
            Ok((period, ring)) => match bent_start(files, flags, spec, period, ring, wiring)? {
                None => return Ok(None),
                Some(Ok((starts, note, secs))) => {
                    return solve_bent_starts(
                        files, flags, reference, build, spec, period, starts, note, secs, wiring,
                    );
                }
                Some(Err(why)) => {
                    bent_notes.push(format!("bent-copy start not used: {why}"));
                    // The relax runs as any other: its parts are the plain run's.
                    if let Some((_, _, _, _, live)) = wiring {
                        if let Ok(mut l) = live.lock() {
                            if l.gauge.nested == 0 {
                                let cut = l.gauge.parts.iter().any(|p| p.0 == part::CUT_COPY);
                                l.gauge.parts.clear();
                                l.gauge.declare(run_parts(flags, build, false, cut));
                            }
                        }
                    }
                }
            },
            Err(Some(why)) => bent_notes.push(format!("bent-copy start not used: {why}")),
            Err(None) => {}
        }
    }
    let out = solve_blocking_spec_placed(files, flags, reference, build, start_from, wiring)?;
    Ok(out.map(|s| if bent_notes.is_empty() { s } else { with_notices(s, bent_notes) }))
}

/// Whether a run of `build` from `start_from` takes the bent-copy start, as its period and
/// whether it closes a ring; `Err(Some(why))` when it would but does not, `Err(None)` when the
/// start is not its case (a design, a start given, the start off, a ring the search starts).
fn bent_path(
    flags: &Flags,
    build: &BuildSpec<'_>,
    start_from: Option<&Positions>,
) -> std::result::Result<(usize, bool), Option<String>> {
    use rnatwine_core::model::bent_start::{repeat_pattern, Pattern};
    let (BuildSpec::Assembled(spec), None, true) = (build, start_from, flags.assembly_bent_start)
    else {
        return Err(None);
    };
    let searched = flags.assembly_belt && flags.assembly_expand && ring_of_three_or_more(spec);
    match repeat_pattern(spec) {
        Pattern::Chain { period } => Ok((period, false)),
        Pattern::Ring { period } if period > 1 => Ok((period, true)),
        Pattern::Ring { .. } if searched => Err(None),
        Pattern::Ring { period } if flags.assembly_belt => Ok((period, true)),
        Pattern::Ring { .. } => {
            Err(Some("the ring starts from the ring construction (assembly_belt off)".to_string()))
        }
        Pattern::Other(why) => Err(Some(why)),
    }
}

/// The parts of a run of `build`, for its progress bar ([`crate::progress`]): the bent-copy
/// path's three (`bent`) or one relax after the one-copy reference solve when the run has one,
/// and the cut-copy reference solve after them when the run has one and says its last word
/// here (`cut`).
fn run_parts(
    flags: &Flags,
    build: &BuildSpec<'_>,
    bent: bool,
    cut: bool,
) -> Vec<(&'static str, f64)> {
    use crate::progress::{one_copy_weight, BENT_PATH_SHARES};
    let copy = match build {
        BuildSpec::Assembled(s)
            if flags.assembly_strain_report && !s.has_copy_designs() && s.copies > 1 =>
        {
            Some(one_copy_weight(s.copies))
        }
        _ => None,
    };
    let mut parts = Vec::new();
    if bent {
        parts.extend(
            [part::SHORT_CHAIN, part::SEEDS, part::STARTS].into_iter().zip(BENT_PATH_SHARES),
        );
    } else {
        parts.extend(copy.map(|w| (part::REFERENCE, w)));
        parts.push((part::RELAX, 1.0));
    }
    if cut {
        parts.extend(copy.map(|w| (part::CUT_COPY, w)));
    }
    parts
}

/// A batch's work for its progress ([`crate::progress::Batch`]): the fractions done of the
/// solves still running (`running`), summed, each by its own live gauge and its stage's gauge
/// from its last gradient, and the work the finished took, each as far as it had come when
/// last seen running (`seen`, kept by the caller), so a solve stopped early counts as what it ran.
fn batch_work(
    lives: &[Arc<Mutex<Live>>],
    running: impl Fn(usize) -> bool,
    finished: impl Fn(usize) -> bool,
    grads: &[Option<f64>],
    follows: &mut [crate::progress::StageFollow],
    seen: &mut [f32],
) -> (f32, f32) {
    let stop = rnatwine_core::solve::lbfgs::GRAD_STOP_PN;
    let mut on = 0.0;
    for k in (0..lives.len()).filter(|&k| running(k)) {
        let Ok(l) = lives[k].lock() else { continue };
        let within = grads[k].map_or(0.0, |g| follows[k].update(&l.stage_line(), g, stop));
        seen[k] = seen[k].max(l.gauge.fraction(within));
        on += seen[k];
    }
    let spent = (0..lives.len()).filter(|&k| finished(k)).map(|k| seen[k]).sum();
    (spent, on)
}

/// One start's solve, as [`solve_side_by_side`] returns it: the result and its wall seconds,
/// `None` for a solve that did not report.
type StartSolve = Option<(Result<Option<Solved>>, f64)>;

/// Independent solves of one build from several starts, several at once, each serial on its own
/// thread, at most the run's thread cap (half the cores without one). A solve's result does not
/// depend on its threads, so neither does any result here. The run's Cancel reaches every solve;
/// the progress shown is the lowest-numbered solve's still relaxing, and the live phase reads
/// `what: k of n relaxed`. Returns each start's result and wall seconds in start order (`None`
/// for a solve that did not report), the wall time of all, and the solves run at once.
#[allow(clippy::type_complexity)]
fn solve_side_by_side(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    starts: &[&Positions],
    what: &str,
    wiring: Option<Wiring<'_>>,
) -> (Vec<StartSolve>, f64, usize) {
    let n = starts.len();
    // The starts are independent solves: several at once, each serial on its own thread, at
    // most the run's thread cap (half the cores without one). A solve's result does not depend
    // on its threads, so neither does the kept start.
    let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    let workers =
        rnatwine_core::solve::pool::thread_budget(cores, rnatwine_core::solve::pool::thread_cap())
            .min(n.max(1));
    let cancels: Vec<Arc<AtomicBool>> = (0..n).map(|_| Arc::new(AtomicBool::new(false))).collect();
    let (txs, rxs): (Vec<_>, Vec<_>) = (0..n).map(|_| mpsc::channel::<Progress>()).unzip();
    let previews: Vec<Arc<Mutex<Option<Vec<f64>>>>> =
        (0..n).map(|_| Arc::new(Mutex::new(None))).collect();
    let counters: Vec<Arc<AtomicUsize>> = (0..n).map(|_| Arc::new(AtomicUsize::new(0))).collect();
    let want_start = wiring.is_some_and(|(_, _, _, _, l)| l.lock().is_ok_and(|l| l.want_start));
    let lives: Vec<Arc<Mutex<Live>>> =
        (0..n).map(|_| Arc::new(Mutex::new(Live { want_start, ..Live::default() }))).collect();
    let status: Vec<AtomicUsize> = (0..n).map(|_| AtomicUsize::new(0)).collect();
    let next = AtomicUsize::new(0);
    #[allow(clippy::type_complexity)]
    let results: Vec<Mutex<Option<(Result<Option<Solved>>, f64)>>> =
        (0..n).map(|_| Mutex::new(None)).collect();
    let t_all = std::time::Instant::now();
    std::thread::scope(|sc| {
        for _ in 0..workers {
            sc.spawn(|| {
                rnatwine_core::solve::pool::set_serial_on_this_thread(workers > 1);
                loop {
                    let k = next.fetch_add(1, Ordering::SeqCst);
                    if k >= n {
                        break;
                    }
                    status[k].store(1, Ordering::SeqCst);
                    let t0 = std::time::Instant::now();
                    let w = wiring
                        .map(|_| (&txs[k], &cancels[k], &previews[k], &counters[k], &lives[k]));
                    let out =
                        solve_blocking_spec(files, flags, reference, build, Some(starts[k]), w);
                    if let Ok(mut r) = results[k].lock() {
                        *r = Some((out, t0.elapsed().as_secs_f64()));
                    }
                    status[k].store(2, Ordering::SeqCst);
                }
            });
        }
        // The monitor: the run's Cancel reaches every start, and the progress shown is the
        // lowest-numbered start's still relaxing: its messages, its iterates, its assembled
        // start once, and its stage after the batch's count.
        if let Some((tx, cancel, preview, snapshots, live)) = wiring {
            let mut seen = vec![0usize; n];
            let mut shown = None;
            let mut grads: Vec<Option<f64>> = vec![None; n];
            let mut follows = vec![crate::progress::StageFollow::default(); n];
            let mut reached = vec![0.0_f32; n];
            loop {
                let st: Vec<usize> = status.iter().map(|s| s.load(Ordering::SeqCst)).collect();
                if st.iter().all(|&x| x == 2) {
                    if let Ok(mut l) = live.lock() {
                        if let Some(b) = l.gauge.batch.as_mut() {
                            b.done = b.n;
                        }
                    }
                    break;
                }
                if cancel.load(Ordering::Relaxed) {
                    cancels.iter().for_each(|c| c.store(true, Ordering::Relaxed));
                }
                let focus = st.iter().position(|&x| x == 1);
                for (k, rx) in rxs.iter().enumerate() {
                    let mut last = None;
                    while let Ok(m) = rx.try_recv() {
                        last = Some(m);
                    }
                    if let Some(m) = &last {
                        grads[k] = Some(m.grad_inf);
                    }
                    if let (Some(m), Some(f)) = (last, focus) {
                        if k == f {
                            let _ = tx.send(m);
                        }
                    }
                }
                let (spent, on) = batch_work(
                    &lives,
                    |k| st[k] == 1,
                    |k| st[k] == 2,
                    &grads,
                    &mut follows,
                    &mut reached,
                );
                if let Some(f) = focus {
                    let c = counters[f].load(Ordering::Relaxed);
                    if c != seen[f] || shown != Some(f) {
                        seen[f] = c;
                        if let (Ok(src), Ok(mut dst)) = (previews[f].lock(), preview.lock()) {
                            if src.is_some() {
                                dst.clone_from(&src);
                                snapshots.fetch_add(1, Ordering::Relaxed);
                            }
                        }
                    }
                    shown = Some(f);
                }
                let (start, lead, stage) = match focus.map(|f| lives[f].lock()) {
                    Some(Ok(mut l)) => (l.start.take(), l.gauge.clone(), l.stage_line()),
                    _ => (None, crate::progress::RunGauge::default(), String::new()),
                };
                let done = st.iter().filter(|&&x| x == 2).count();
                if let Ok(mut l) = live.lock() {
                    let count = format!("{what}: {done} of {n} relaxed, {workers} at once");
                    l.phase =
                        if stage.is_empty() { count } else { format!("{count} \u{b7} {stage}") };
                    if start.is_some() {
                        l.start = start;
                    }
                    let lead = Box::new(lead);
                    l.gauge.batch = Some(crate::progress::Batch {
                        done,
                        spent,
                        n,
                        at_once: workers,
                        lead,
                        running: Some(on),
                    });
                }
                std::thread::sleep(std::time::Duration::from_millis(100));
            }
        }
    });
    let wall_all = t_all.elapsed().as_secs_f64();
    let out = results.into_iter().map(|r| r.into_inner().ok().flatten()).collect();
    (out, wall_all, workers)
}

/// Each bent-copy start relaxed, the lowest final energy kept: a chain's turn scan
/// ([`rnatwine_core::model::bent_start::TURN_SCAN_DEG`]), a ring's one belt. Starts within
/// [`RING_START_TIE_PN_NM`] of the lowest are tied and the first in search order is kept. The
/// notice lists every start's turn, final energy, final interior turn and wall time; the kept
/// solve's time is the short chain's and the starts' wall together. The starts relax several
/// at once, each serial on its own thread, at most the run's thread cap
/// ([`rnatwine_core::solve::pool::thread_cap`]); the result does not depend on how many.
#[allow(clippy::too_many_arguments)]
fn solve_bent_starts(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    spec: &AssemblySpec,
    period: usize,
    starts: Vec<(usize, f64, f64, Positions)>,
    note: String,
    short_s: f64,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    use rnatwine_core::model::bent_start::{interior_turn, SHORT_CHAIN_KEEP_MINIMA};
    let copy_nt = starts.first().map_or(0, |s| s.3.len() / spec.copies.max(1));
    let n_min = starts.iter().map(|s| s.0 + 1).max().unwrap_or(0);
    // Minimum first: past SHORT_CHAIN_KEEP_MINIMA minima, each minimum's first start alone,
    // then the rest of the scan of the minima whose first start ends lowest.
    let firsts: Vec<usize> = (0..starts.len())
        .filter(|&k| n_min <= SHORT_CHAIN_KEEP_MINIMA || k == 0 || starts[k].0 != starts[k - 1].0)
        .collect();
    let mut results: Vec<StartSolve> = (0..starts.len()).map(|_| None).collect();
    // The bar counts both batches as one: the second's size, until the first ranks the
    // minima, as the share of the rest the kept minima would take.
    let count_from = |before: usize, all: usize| {
        if let Some((_, _, _, _, live)) = wiring {
            if let Ok(mut l) = live.lock() {
                if before == 0 {
                    l.gauge.enter(part::STARTS);
                }
                l.gauge.batch_of = Some((before, all));
            }
        }
    };
    let rest_guess =
        (starts.len() - firsts.len()) * SHORT_CHAIN_KEEP_MINIMA.min(n_min) / n_min.max(1);
    count_from(0, firsts.len() + rest_guess);
    let run = |ks: &[usize], results: &mut Vec<StartSolve>| {
        let refs: Vec<&Positions> = ks.iter().map(|&k| &starts[k].3).collect();
        let (got, wall, workers) =
            solve_side_by_side(files, flags, reference, build, &refs, "bent-copy starts", wiring);
        for (&k, r) in ks.iter().zip(got) {
            results[k] = r;
        }
        (wall, workers)
    };
    let (mut wall_all, workers) = run(&firsts, &mut results);
    let mut ranked_minima: Vec<usize> = Vec::new();
    if firsts.len() < starts.len() {
        let mut ranked: Vec<(f64, usize)> = Vec::new();
        for &k in &firsts {
            match &results[k] {
                Some((Ok(Some(s)), _)) => ranked.push((s.energy, starts[k].0)),
                Some((Ok(None), _)) | None => return Ok(None),
                Some((Err(_), _)) => {}
            }
        }
        ranked.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        ranked_minima = ranked.iter().map(|r| r.1).collect();
        let kept: Vec<usize> =
            ranked_minima.iter().take(SHORT_CHAIN_KEEP_MINIMA).copied().collect();
        let rest: Vec<usize> = (0..starts.len())
            .filter(|k| !firsts.contains(k) && kept.contains(&starts[*k].0))
            .collect();
        count_from(firsts.len(), firsts.len() + rest.len());
        wall_all += run(&rest, &mut results).0;
    }
    let mut solved: Vec<(f64, f64, Solved, f64)> = Vec::new();
    let mut words = Vec::new();
    let many = starts.iter().any(|s| s.0 > 0);
    for (k, (minimum, delta, turn, _)) in starts.iter().enumerate() {
        let from = if many { format!("short chain {} ", minimum + 1) } else { String::new() };
        let Some((out, wall)) = results[k].take() else {
            if firsts.len() < starts.len() && !firsts.contains(&k) {
                let rank = ranked_minima.iter().position(|m| m == minimum).map_or(0, |r| r + 1);
                words.push(format!(
                    "{from}turn {turn:.2} ({delta:+.1}) not relaxed: its first start ranked {rank} \
                     of {n_min}"
                ));
                continue;
            }
            return Ok(None);
        };
        let Some(s) = out? else { return Ok(None) };
        save_start(&s, reference, &format!("start_m{}_d{delta:+.1}", minimum + 1))?;
        let end = interior_turn(&s.pos, copy_nt, period)
            .map_or(String::new(), |(m, sd)| format!(", ends at {m:.2} ± {sd:.2} degrees"));
        words.push(format!(
            "{from}turn {turn:.2} ({delta:+.1}) E {:.6}{end}, {wall:.0} s",
            s.energy
        ));
        solved.push((*delta, *turn, s, wall));
    }
    let Some(lowest) = solved.iter().map(|x| x.2.energy).min_by(f64::total_cmp) else {
        return Ok(None);
    };
    let tied: Vec<usize> = (0..solved.len())
        .filter(|&k| solved[k].2.energy - lowest <= RING_START_TIE_PN_NM)
        .collect();
    let kept = tied[0];
    let total: f64 = short_s + wall_all;
    let n = solved.len();
    let (_, turn, mut s, _) = solved.swap_remove(kept);
    s.solve_s = total;
    let first_note = if firsts.len() < starts.len() {
        format!(
            "; {n_min} short-chain minima, more than {SHORT_CHAIN_KEEP_MINIMA}: each minimum's first \
             start relaxed, then the rest of the scan of the {SHORT_CHAIN_KEEP_MINIMA} whose first start \
             ended lowest"
        )
    } else {
        String::new()
    };
    let line = if n == 1 {
        format!("{note}{first_note}; relaxed: {}", words.join("; "))
    } else {
        format!(
            "{note}{first_note}; {n} starts relaxed, {workers} at once in {wall_all:.0} s: {}; kept \
             the turn {turn:.2} start, the lowest final energy{}",
            words.join("; "),
            if tied.len() > 1 {
                format!(
                    " ({} starts within {RING_START_TIE_PN_NM:.2} pN·nm, 0.1 kT, of it: the first \
                     in search order is kept)",
                    tied.len()
                )
            } else {
                String::new()
            }
        )
    };
    Ok(Some(with_notices(s, vec![line])))
}

/// Run-level settings of the bent-copy start, not physics: how many short-chain seeds, where
/// short chains are shared between runs, and where every start's result is saved.
#[derive(Debug, Clone, Default)]
pub struct StartSettings {
    /// Seeds of the short chain ([`rnatwine_core::model::bent_start::SHORT_CHAIN_SEED_LEVELS`]);
    /// `None` takes [`rnatwine_core::model::bent_start::SHORT_CHAIN_SEEDS_DEFAULT`].
    pub seeds: Option<usize>,
    /// A directory short chains are read from and written to, one file per design, joins, flags
    /// and seed set, so runs of one design relax them once ([`short_chain_file`]).
    pub short_chain_dir: Option<PathBuf>,
    /// A directory every relaxed start of a chain is saved in as a run file, for the minima
    /// a search found beside the one it kept.
    pub save_starts: Option<PathBuf>,
}

static START_SETTINGS: Mutex<StartSettings> =
    Mutex::new(StartSettings { seeds: None, short_chain_dir: None, save_starts: None });

/// Set this process's [`StartSettings`].
///
/// # Errors
/// A seed count that is not one of the levels.
pub fn set_start_settings(s: StartSettings) -> Result<()> {
    use rnatwine_core::model::bent_start::SHORT_CHAIN_SEED_LEVELS;
    if let Some(n) = s.seeds {
        if !SHORT_CHAIN_SEED_LEVELS.contains(&n) {
            bail!("short-chain seeds {n}: one of {SHORT_CHAIN_SEED_LEVELS:?}");
        }
    }
    if let Ok(mut g) = START_SETTINGS.lock() {
        *g = s;
    }
    Ok(())
}

fn start_settings() -> StartSettings {
    START_SETTINGS.lock().map(|g| g.clone()).unwrap_or_default()
}

/// The seeds this process's short chains are relaxed from, in order.
#[must_use]
pub fn short_chain_seeds() -> &'static [f64] {
    use rnatwine_core::model::bent_start::{SHORT_CHAIN_SEEDS_DEFAULT, SHORT_CHAIN_SEED_TURNS_DEG};
    let n = start_settings().seeds.unwrap_or(SHORT_CHAIN_SEEDS_DEFAULT);
    &SHORT_CHAIN_SEED_TURNS_DEG[..n.min(SHORT_CHAIN_SEED_TURNS_DEG.len())]
}

/// Save a relaxed start under this process's `save_starts` directory, named `name`; nothing
/// without one.
pub(crate) fn save_start(
    s: &Solved,
    reference: Option<&(PathBuf, PathBuf)>,
    name: &str,
) -> Result<()> {
    if let Some(d) = start_settings().save_starts {
        std::fs::create_dir_all(&d).with_context(|| format!("creating {}", d.display()))?;
        s.to_runfile(reference.cloned()).save(d.join(format!("{name}.rtrun")))?;
    }
    Ok(())
}

/// The key a short chain set is shared under: the design's files, the short chain, the flags,
/// the seeds, and every loop's role as the short chain's build resolves it. The roles are the
/// resolved ones, not the ones a config states: two configs that state roles differently but
/// resolve them alike build the same short chain, and share it.
///
/// # Errors
/// As [`loop_roles_for`].
pub fn short_chain_key(
    files: &DesignFiles,
    short: &AssemblySpec,
    flags: &Flags,
    seed_turns: &[f64],
) -> Result<String> {
    let roles: Vec<(String, rnatwine_core::model::loop_roles::Role)> =
        loop_roles_for(files, Some(short))?.into_iter().map(|l| (l.key, l.role)).collect();
    let design = DesignFiles { roles: None, ..files.clone() };
    Ok(format!(
        "{design:?}|roles {roles:?}|{short:?}|{flags:?}|seeds {seed_turns:?}|drawn-copy seeds"
    ))
}

/// The file a short chain set is shared in, under `dir`: named by a 64-bit FNV-1a hash of its
/// key ([`short_chain_key`]), which the file also holds whole and is checked against on
/// reading.
#[must_use]
pub fn short_chain_file(dir: &Path, key: &str) -> PathBuf {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in key.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    dir.join(format!("short_{h:016x}.bin"))
}

const SHORT_CHAIN_MAGIC: &[u8] = b"RNATWINE-SHORT 1\n";

/// Write a short chain set: magic, key, the relaxes tried, then each minimum's label, energy
/// and positions, little-endian; to a temporary name, then renamed, so a reader never sees half.
fn write_short_chains(path: &Path, key: &str, tried: usize, minima: &[ShortChain]) -> Result<()> {
    let mut b = SHORT_CHAIN_MAGIC.to_vec();
    let put = |b: &mut Vec<u8>, n: usize| b.extend_from_slice(&(n as u64).to_le_bytes());
    put(&mut b, key.len());
    b.extend_from_slice(key.as_bytes());
    put(&mut b, tried);
    put(&mut b, minima.len());
    for m in minima {
        put(&mut b, m.label.len());
        b.extend_from_slice(m.label.as_bytes());
        b.extend_from_slice(&m.energy.to_le_bytes());
        put(&mut b, m.pos.as_slice().len());
        for v in m.pos.as_slice() {
            b.extend_from_slice(&v.to_le_bytes());
        }
    }
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).with_context(|| format!("creating {}", d.display()))?;
    }
    let tmp = path.with_extension(format!("tmp{}", std::process::id()));
    std::fs::write(&tmp, &b).with_context(|| format!("writing {}", tmp.display()))?;
    std::fs::rename(&tmp, path).with_context(|| format!("renaming to {}", path.display()))?;
    Ok(())
}

/// Read a short chain set [`write_short_chains`] wrote for `key`; `None` when there is none, or
/// the file is another key's or not whole.
fn read_short_chains(path: &Path, key: &str) -> Option<(usize, Vec<ShortChain>)> {
    struct Cursor<'a> {
        b: &'a [u8],
        at: usize,
    }
    impl<'a> Cursor<'a> {
        fn bytes(&mut self, n: usize) -> Option<&'a [u8]> {
            let s = self.b.get(self.at..self.at.checked_add(n)?)?;
            self.at += n;
            Some(s)
        }
        fn word(&mut self) -> Option<usize> {
            usize::try_from(u64::from_le_bytes(self.bytes(8)?.try_into().ok()?)).ok()
        }
        fn real(&mut self) -> Option<f64> {
            Some(f64::from_le_bytes(self.bytes(8)?.try_into().ok()?))
        }
    }
    let b = std::fs::read(path).ok()?;
    let mut c = Cursor { b: &b, at: 0 };
    if c.bytes(SHORT_CHAIN_MAGIC.len())? != SHORT_CHAIN_MAGIC {
        return None;
    }
    let klen = c.word()?;
    if c.bytes(klen)? != key.as_bytes() {
        return None;
    }
    let tried = c.word()?;
    let n = c.word()?;
    let mut minima = Vec::with_capacity(n);
    for _ in 0..n {
        let llen = c.word()?;
        let label = String::from_utf8(c.bytes(llen)?.to_vec()).ok()?;
        let energy = c.real()?;
        let m = c.word()?;
        let flat: Vec<f64> = (0..m).map(|_| c.real()).collect::<Option<_>>()?;
        minima.push(ShortChain { label, pos: Positions::from_flat(flat).ok()?, energy });
    }
    (c.at == b.len() && !minima.is_empty()).then_some((tried, minima))
}

/// Short chains relaxed in this process, by design, joins and flags: every distinct minimum
/// (label, positions, energy), the drawn relax's first.
#[allow(clippy::type_complexity)]
static SHORT_CHAINS: Mutex<Vec<(String, usize, Vec<(String, Positions, f64)>)>> =
    Mutex::new(Vec::new());

/// A relaxed short chain: where it was started from, its positions and energy.
struct ShortChain {
    label: String,
    pos: Positions,
    energy: f64,
}

/// Relax `spec`'s short chain from the drawing and every seed (the first step of its bent-copy
/// starts) and leave its distinct minima where [`StartSettings::short_chain_dir`] points, for
/// the runs of the same design, joins, flags and seeds; the notice the starts would carry.
///
/// # Errors
/// An assembly whose joins do not repeat along a chain or ring; a failed relax.
pub fn relax_short_chains(
    files: &DesignFiles,
    flags: &Flags,
    spec: &AssemblySpec,
) -> Result<String> {
    use rnatwine_core::model::bent_start::{repeat_pattern, Pattern};
    let (period, ring) = match repeat_pattern(spec) {
        Pattern::Chain { period } => (period, false),
        Pattern::Ring { period } => (period, true),
        Pattern::Other(why) => bail!("no short chain: {why}"),
    };
    match bent_start(files, flags, spec, period, ring, None)? {
        Some(Ok((_, note, _))) => Ok(note),
        Some(Err(why)) => bail!("no short chain: {why}"),
        None => bail!("the short chain's relax was cancelled"),
    }
}

/// The bent-copy start (`assembly_bent_start`, [`rnatwine_core::model::bent_start`]): the
/// open chain of `3 p + 1` copies with `spec`'s joins relaxed under `flags`, and
/// `spec.copies` copies placed from its bent middle unit: along its screw for a chain, once
/// for each turn of the scan ([`rnatwine_core::model::bent_start::TURN_SCAN_DEG`]); on the belt
/// about the screw's axis for a ring (at [`belt_radius`]; its closure sets the turn, so there is
/// no scan). Returns the starts (offset, turn, positions), the notice and the short chain's
/// wall time; `Some(Err)` says why there is none; `None` is a cancelled solve.
#[allow(clippy::type_complexity)]
fn bent_start(
    files: &DesignFiles,
    flags: &Flags,
    spec: &AssemblySpec,
    period: usize,
    ring: bool,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<std::result::Result<(Vec<(usize, f64, f64, Positions)>, String, f64), String>>> {
    use rnatwine_core::model::bent_start as bs;
    let short = bs::short_chain_spec(spec, period);
    // The short chain is open: the ring-placement flags (expand, belt chord) do not reach it, so
    // a ring's bent belt and the open chain of the same joins relax, and share, one short chain.
    // Nor does the per-copy strain's reference solve, which places nothing.
    let ring_flags = flags;
    let flags = &Flags {
        assembly_expand: false,
        assembly_belt_chord: false,
        assembly_strain_report: false,
        ..flags.clone()
    };
    let seed_turns = short_chain_seeds();
    if let Some((_, _, _, _, live)) = wiring {
        if let Ok(mut l) = live.lock() {
            l.phase = format!("bent-copy start: the {}-copy chain", short.copies);
            l.gauge.enter(part::SHORT_CHAIN);
        }
    }
    let t0 = std::time::Instant::now();
    // The same short chains serve every size of a ring scan: relaxed once per design, joins,
    // flags and seeds in a process, and once for every run sharing a short-chain directory.
    let key = short_chain_key(files, &short, flags, seed_turns)?;
    let file = start_settings().short_chain_dir.map(|d| short_chain_file(&d, &key));
    let cached = SHORT_CHAINS
        .lock()
        .ok()
        .and_then(|c| c.iter().find(|e| e.0 == key).map(|e| (e.1, e.2.clone())))
        .map(|(tried, m)| {
            (
                m.into_iter()
                    .map(|(label, pos, energy)| ShortChain { label, pos, energy })
                    .collect(),
                tried,
                "relaxed earlier in this process".to_string(),
            )
        })
        .or_else(|| {
            let f = file.as_ref()?;
            let (tried, m) = read_short_chains(f, &key)?;
            Some((m, tried, format!("read from {}", f.display())))
        });
    let (minima, tried, reused): (Vec<ShortChain>, usize, Option<String>) = match cached {
        Some((m, tried, from)) => {
            if let Ok(mut c) = SHORT_CHAINS.lock() {
                if !c.iter().any(|e| e.0 == key) {
                    c.push((
                        key.clone(),
                        tried,
                        m.iter().map(|x| (x.label.clone(), x.pos.clone(), x.energy)).collect(),
                    ));
                }
            }
            (m, tried, Some(from))
        }
        None => {
            let Some(s) = solve_blocking_spec(
                files,
                flags,
                None,
                &BuildSpec::Assembled(&short),
                None,
                wiring,
            )?
            else {
                return Ok(None);
            };
            let mut relaxed =
                vec![ShortChain { label: "the drawing".to_string(), pos: s.pos, energy: s.energy }];
            let copy_nt = relaxed[0].pos.len() / short.copies.max(1);
            if copy_nt > 0 && copy_nt * short.copies == relaxed[0].pos.len() {
                let b0 = bs::bent_unit(&relaxed[0].pos, copy_nt, period);
                // The relaxed middle unit's copies keep the minimum's conformation; the same
                // screw carrying the drawn copy gives a second set of seeds, the screw's own
                // turn first.
                let drawn = rnatwine_core::model::build::CaseInputs::read(
                    &files.dat,
                    &files.forces,
                    &files.txt,
                )
                .ok()
                .and_then(|inp| bs::with_drawn_copies(&b0, &inp.conf.pos_nm()));
                let mut seed_units: Vec<(String, &bs::BentUnit, f64)> =
                    seed_turns.iter().map(|&d| (format!("{d:+.0} deg"), &b0, d)).collect();
                if let Some(d) = drawn.as_ref() {
                    seed_units.extend(
                        std::iter::once(0.0)
                            .chain(seed_turns.iter().copied())
                            .map(|t| (format!("drawn copies {t:+.0} deg"), d, t)),
                    );
                }
                // The seeds are independent relaxes of the short chain: side by side.
                let seeds: Vec<(String, Positions)> = seed_units
                    .iter()
                    .filter_map(|(label, u, delta)| {
                        u.turned(*delta)
                            .and_then(|t| bs::place(&t, short.copies, false, belt_radius(flags)))
                            .map(|p| (label.clone(), p))
                    })
                    .collect();
                let refs: Vec<&Positions> = seeds.iter().map(|s| &s.1).collect();
                if let Some((_, _, _, _, live)) = wiring {
                    if let Ok(mut l) = live.lock() {
                        l.gauge.enter(part::SEEDS);
                    }
                }
                let (results, _, _) = solve_side_by_side(
                    files,
                    flags,
                    None,
                    &BuildSpec::Assembled(&short),
                    &refs,
                    "short-chain seeds",
                    wiring,
                );
                for ((label, _), got) in seeds.iter().zip(results) {
                    let Some((out, _)) = got else { return Ok(None) };
                    let Some(s) = out? else { return Ok(None) };
                    relaxed.push(ShortChain { label: label.clone(), pos: s.pos, energy: s.energy });
                }
            }
            let tried = relaxed.len();
            let minima = distinct_short_chains(relaxed, copy_nt, period);
            if let Some(f) = &file {
                write_short_chains(f, &key, tried, &minima)?;
            }
            if let Ok(mut c) = SHORT_CHAINS.lock() {
                c.push((
                    key,
                    tried,
                    minima.iter().map(|m| (m.label.clone(), m.pos.clone(), m.energy)).collect(),
                ));
            }
            (minima, tried, None)
        }
    };
    let secs = t0.elapsed().as_secs_f64();
    let copy_nt = minima[0].pos.len() / short.copies;
    if copy_nt == 0 || copy_nt * short.copies != minima[0].pos.len() {
        return Ok(Some(Err(format!(
            "the short chain's {} sites do not split into {} copies",
            minima[0].pos.len(),
            short.copies
        ))));
    }
    let units: Vec<bs::BentUnit> =
        minima.iter().map(|m| bs::bent_unit(&m.pos, copy_nt, period)).collect();
    let mut starts = Vec::new();
    // Starts whose rise the pitch clearance changed: (rise before, after, pairs before, after).
    let mut cleared: Vec<(f64, f64, usize, usize)> = Vec::new();
    for (k, b) in units.iter().enumerate() {
        if ring {
            let Some(pos) = bs::place(b, spec.copies, true, belt_radius(ring_flags)) else {
                if k == 0 {
                    return Ok(Some(Err("the short chain's screw gives no belt".to_string())));
                }
                continue;
            };
            starts.push((k, 0.0, 360.0 / spec.copies.div_ceil(period) as f64, pos));
        } else {
            for delta in bs::TURN_SCAN_DEG {
                let Some(t) = b.turned(delta) else {
                    if k == 0 {
                        return Ok(Some(Err("the short chain's screw has no turn".to_string())));
                    }
                    break;
                };
                if let Some(pos) = bs::place(&t, spec.copies, false, belt_radius(ring_flags)) {
                    let joined = |a: usize, b: usize| {
                        spec.joins.iter().any(|j| {
                            (j.a.copy == a && j.b.copy == b) || (j.a.copy == b && j.b.copy == a)
                        })
                    };
                    match bs::clear_pitch(&t, spec.copies, belt_radius(ring_flags), joined) {
                        Some((c, p, before, after)) => {
                            cleared.push((t.rise_nm, c.rise_nm, before, after));
                            starts.push((k, delta, c.turn_deg, p));
                        }
                        None => starts.push((k, delta, t.turn_deg, pos)),
                    }
                }
            }
        }
    }
    let b = &units[0];
    let s = &minima[0];
    let seeds = format!(
        "; relaxed again from {} seeds, its middle {} turned {} degrees more a unit, and from the \
         same turns of the screw carrying the drawn copy (its own turn too): {} distinct \
         minimum/minima of {tried} relaxes",
        seed_turns.len(),
        if period == 1 { "copy" } else { "unit" },
        seed_turns.iter().map(|d| format!("{d:+.0}")).collect::<Vec<_>>().join(", "),
        minima.len()
    );
    let others = if minima.len() > 1 {
        format!(
            "; the other short-chain minima: {}",
            minima[1..]
                .iter()
                .zip(&units[1..])
                .map(|(m, u)| format!(
                    "from {} E {:.6}, turned {:.2} degrees, {:.3} nm",
                    m.label, m.energy, u.turn_deg, u.rise_nm
                ))
                .collect::<Vec<_>>()
                .join("; ")
        )
    } else {
        String::new()
    };
    let unit = if period == 1 { "copy".to_string() } else { format!("{period}-copy unit") };
    let each = if minima.len() > 1 { ", from each short-chain minimum" } else { "" };
    let placed = if ring {
        format!(
            "{} of them on the belt about its screw's axis, 360/{} degrees apart{each}",
            spec.copies.div_ceil(period),
            spec.copies.div_ceil(period)
        )
    } else {
        format!(
            "{} of them along its screw, turned {} degrees more a unit{each}",
            spec.copies.div_ceil(period),
            bs::TURN_SCAN_DEG.map(|d| format!("{d:+.1}")).join(", ")
        )
    };
    let pitch = match cleared.first() {
        None => String::new(),
        Some(&(r0, r1, b0, a0)) => format!(
            "; in {} of the starts copies not joined to each other passed through each other, so \
             the screw's rise was changed (the first: {r0:.3} -> {r1:.3} nm a unit, {b0} -> {a0} \
             pair(s) within {:.2} nm)",
            cleared.len(),
            rnatwine_core::analysis::report::CLASH_CUTOFF_NM
        ),
    };
    let note = format!(
        "bent-copy start: the {}-copy chain of the same joins {} (E {:.6} \
         pN·nm), its middle {unit} turned {:.2} degrees and moved {:.3} nm along the axis to the \
         next{seeds}{others}; {placed}{pitch}",
        short.copies,
        reused.unwrap_or_else(|| format!("relaxed in {secs:.1} s")),
        s.energy,
        b.turn_deg,
        b.rise_nm
    );
    Ok(Some(Ok((starts, note, secs))))
}

/// The relaxed short chains that start the long chain: the distinct minima within
/// [`rnatwine_core::model::bent_start::SHORT_CHAIN_WINDOW_KT`] of the lowest, in search order
/// (the drawing's first). One is the same as an earlier when their energies are within
/// [`RING_START_TIE_PN_NM`] and their middle units' screws turn within
/// [`rnatwine_core::model::bent_start::SHORT_CHAIN_SAME_TURN_DEG`].
fn distinct_short_chains(
    relaxed: Vec<ShortChain>,
    copy_nt: usize,
    period: usize,
) -> Vec<ShortChain> {
    use rnatwine_core::model::bent_start as bs;
    let lowest = relaxed.iter().map(|c| c.energy).fold(f64::INFINITY, f64::min);
    let window = bs::SHORT_CHAIN_WINDOW_KT * rnatwine_core::solve::curvature::KT_PN_NM;
    let mut kept: Vec<(ShortChain, f64)> = Vec::new();
    for c in relaxed {
        if c.energy - lowest > window || !c.energy.is_finite() {
            continue;
        }
        let turn = if copy_nt > 0 && c.pos.len() == copy_nt * (3 * period + 1) {
            bs::bent_unit(&c.pos, copy_nt, period).turn_deg
        } else {
            f64::NAN
        };
        let same = kept.iter().any(|(k, t)| {
            (k.energy - c.energy).abs() <= RING_START_TIE_PN_NM
                && (t - turn).abs() <= bs::SHORT_CHAIN_SAME_TURN_DEG
        });
        if !same {
            kept.push((c, turn));
        }
    }
    kept.into_iter().map(|(c, _)| c).collect()
}

/// [`solve_blocking_spec`] past the bent-copy start: the facing, ring-start and junction-state
/// searches, then the staged solve.
fn solve_blocking_spec_placed(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start_from: Option<&rnatwine_core::geom::Positions>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    // A facing dimer's offset is chosen by relaxing from each and keeping the lowest final
    // energy. A supplied start replaces the placement, so there is nothing to choose.
    if let BuildSpec::Assembled(spec) = build {
        // Both searches vary a start copies of different designs do not take.
        let one_design = !spec.has_copy_designs();
        if one_design
            && flags.assembly_facing_offset_nm.is_none()
            && start_from.is_none()
            && rnatwine_core::model::assembly::facing_site(spec).is_some()
        {
            return solve_facing_offsets(files, flags, reference, build, wiring);
        }
        // A single ring has three symmetric starts, the belt about its join's axis at the fit's
        // radius and at the chord radius, and the ring about the copy's principal axis; each
        // suits a different kind of ring, so each is relaxed and the lowest final energy kept.
        if flags.assembly_belt
            && one_design
            && flags.assembly_expand
            && start_from.is_none()
            && ring_of_three_or_more(spec)
        {
            return solve_ring_starts(files, flags, reference, build, wiring);
        }
    }
    // Junction states: solve each stacking state of the junctions next to the joined sites
    // and keep the lowest. Each state is an ordinary assembled solve with its pivots named,
    // through both stages of its own: the search runs once, ahead of the stages, so the final
    // stage never re-searches from another state's geometry.
    let mut search_notes = Vec::new();
    if let BuildSpec::Assembled(spec) = build {
        if flags.assembly_junction_states.applies(spec.copies)
            && spec.pivots.is_empty()
            && spec.lattice.is_none()
            && !spec.has_copy_designs()
        {
            let (states, opens) = junction_states_noted(files, spec)?;
            if states.len() > 1 {
                // Each conformer runs the reference solve in its own build.
                set_gauge(wiring, |g| {
                    g.reweigh(part::REFERENCE, |_| 0.0);
                    g.reach(part::RELAX);
                });
                let out = solve_junction_states(
                    files, flags, reference, spec, &states, start_from, wiring,
                )?;
                return Ok(out.map(|s| with_notices(s, opens)));
            }
            search_notes = opens;
        }
        if flags.assembly_junction_states.applies(spec.copies) && spec.has_copy_designs() {
            search_notes.push(
                "the junction-state search reads one design's junctions, and these copies are \
                 cut from different designs, so it was not run"
                    .to_string(),
            );
        }
    }
    // The phase gate sets the schedule only: the first solve holds a loop unmet where the build
    // starts to its rungs, so its halves can turn into register, and the final solve carries
    // every cage whole. The final energy is therefore one function of the coordinates, whatever
    // the start, the placement or the path. Under `xo_stage` the final solve is the final
    // crossover stage; without it, a final solve runs when the first held anything.
    // A supplied start already at a minimum of the energy the run minimises needs no schedule:
    // its gradient under the final model (every cage whole, the model a score evaluates) within
    // the solver's gradient stop, the final relax alone runs from it, without its start-up
    // stages, so a relax from its own result returns that result.
    let staged = flags.final_stage();
    if let Some(start) = start_from {
        if let Some(g) = start_gradient_under_final_model(files, flags, reference, build, start)?
            .filter(|&g| g <= rnatwine_core::solve::lbfgs::GRAD_STOP_PN)
        {
            let last = staged.clone().unwrap_or_else(|| Flags { dom_bend: false, ..flags.clone() });
            let quick = Flags { quick_start: true, ..last };
            set_gauge(wiring, |g| g.fold = (0, 1));
            let out = solve_one(
                files,
                &quick,
                reference,
                build,
                Some(start),
                PhaseGate::Off,
                Baseline::Run,
                wiring,
                &[],
            )?;
            return Ok(out.map(|mut s| {
                let mut skipped = vec![if staged.is_some() {
                    "first crossover stage (crossovers off, phase gate)".to_string()
                } else {
                    "phase gate".to_string()
                }];
                skipped.extend(s.state.quick_skipped.iter().map(|k| (*k).to_string()));
                s.start_at_minimum = Some(crate::runfile::StartAtMinimum {
                    grad_inf_pn: g,
                    stop_pn: rnatwine_core::solve::lbfgs::GRAD_STOP_PN,
                    skipped,
                });
                // The run is described by the flags it was asked for.
                s.flags = flags.clone();
                with_notices(s, search_notes)
            }));
        }
    }
    // Driver-first: the clasps close one stage at a time before the usual solves, which then
    // start where the last stage ended (`kl_close`). The schedule only.
    let tail = if staged.is_some() { 2 } else { 1 };
    let mut kl_close = None;
    let mut pre = (0.0, 0.0, None::<Positions>);
    if flags.kl_close_order == rnatwine_core::config::KlCloseOrder::DriverFirst {
        let Some((record, secs)) =
            close_in_order(files, flags, reference, build, start_from, tail, wiring)?
        else {
            return Ok(None);
        };
        pre = secs;
        kl_close = Some(record);
    }
    let (pre_build_s, pre_solve_s, pre_end) = pre;
    let n_pre = kl_close.as_ref().map_or(0, |k: &crate::kl_close::KlClose| k.stages.len());
    let start_from = pre_end.as_ref().or(start_from);
    let finish = |mut s: Solved| -> Solved {
        s.build_s += pre_build_s;
        s.solve_s += pre_solve_s;
        s.kl_close.clone_from(&kl_close);
        s
    };
    let first = Flags { xo_stage: false, ..flags.clone() };
    // One fold, or two when a final stage follows (the second is known for loops the phase
    // gate frees only once the first is built: [`solve_one`]).
    set_gauge(wiring, |g| g.fold = (n_pre, n_pre + tail));
    // The first fold runs the one-copy reference solve only when it is the result: a final
    // stage, or a final solve after a gate that frees loops, runs its own ([`Baseline`]).
    let first_baseline = if staged.is_some() { Baseline::Skip } else { Baseline::UnlessFreed };
    let Some(s1) = solve_one(
        files,
        &first,
        reference,
        build,
        start_from,
        PhaseGate::Start(start_from),
        first_baseline,
        wiring,
        &[],
    )?
    else {
        return Ok(None);
    };
    let last = match &staged {
        Some(last) => last.clone(),
        None if s1.case.phase_free_loops.is_empty() => {
            return Ok(Some(with_notices(finish(s1), search_notes)));
        }
        // From a relaxed shape, as the final crossover stage: the domain-bend drive is off.
        None => Flags { dom_bend: false, ..flags.clone() },
    };
    if let Some((_, _, _, _, live)) = wiring {
        if let Ok(mut l) = live.lock() {
            l.phase = if staged.is_some() {
                "final crossover stage".into()
            } else {
                "final solve, every cage whole".into()
            };
            l.gauge.fold = (n_pre + 1, n_pre + 2);
            l.gauge.stage.clear();
        }
    }
    let Some(mut s2) = solve_one(
        files,
        &last,
        reference,
        build,
        Some(&s1.pos),
        PhaseGate::Off,
        Baseline::Run,
        wiring,
        &[],
    )?
    else {
        return Ok(None);
    };
    s2.build_s += s1.build_s;
    s2.solve_s += s1.solve_s;
    // The final stage starts from an exact ring with no pre-solve, so the move onto it and the
    // pre-solves' projection are the first stage's.
    if let (Some(a), Some(b)) = (s1.state.symmetry.as_ref(), s2.state.symmetry.as_mut()) {
        b.start_offset_nm = a.start_offset_nm;
        b.presolve_copy = a.presolve_copy;
    }
    // Its own build places a start from its own single copy, which the stage does not use:
    // the start the run's report describes is the first stage's.
    if let (Some(a), Some(b)) = (s1.case.assembly.as_ref(), s2.case.assembly.as_mut()) {
        if let (Some(first), Some(last)) = (a.start_notice.as_ref(), b.start_notice.take()) {
            for n in b.notices.iter_mut().filter(|n| **n == last) {
                n.clone_from(first);
            }
            b.start_notice = Some(first.clone());
        }
        // A lattice's stage builds its start from its own staged copy: the lattice line, any
        // clearance and the start overlap are the first stage's, in the places the stage's stood.
        if a.start_lines != b.start_lines {
            let at = b.notices.iter().position(|n| b.start_lines.contains(n));
            let stage = std::mem::take(&mut b.start_lines);
            b.notices.retain(|n| !stage.contains(n));
            let at = at.unwrap_or(b.notices.len()).min(b.notices.len());
            b.notices.splice(at..at, a.start_lines.iter().cloned());
            b.start_lines.clone_from(&a.start_lines);
        }
    }
    let record = FirstStage {
        energy: s1.energy,
        termination: s1.report.termination.as_str().to_string(),
        iterations: s1.report.n_iter,
        build_s: s1.build_s,
        solve_s: s1.solve_s,
    };
    if staged.is_some() {
        s2.first_stage = Some(record);
    } else {
        s2.gate_first = Some(record);
    }
    s2.phase_scheduled = s1.case.phase_free_loops.clone();
    // The run is described by the flags it was asked for; the stage's own are derived.
    s2.flags = flags.clone();
    Ok(Some(with_notices(finish(s2), search_notes)))
}

/// The driver-first record, and the stages' build and solve seconds with where they ended.
type PreStages = (crate::kl_close::KlClose, (f64, f64, Option<Positions>));

/// The driver-first stages before a relax's usual solves (`kl_close_order =
/// "driver_first"`): with the clasps in order ([`crate::kl_close::clasp_order`]), one solve
/// per clasp but the last, the first with only the driver closing and each next with one
/// more, the clasps still to come given the role open. Each stage starts where the one before
/// ended, gated where it starts, so a seated clasp is caged whole and the newly closing one
/// held to its rungs; stages after the first are warm starts, without the domain-bend drive
/// and capped at [`crate::kl_close::FOLLOWER_MAXITER`] iterations. A driver not seated after
/// its stage sets the stages aside: the usual solves then start from the run's start, every
/// clasp closing together. Returns the record and the stages' build and solve seconds with
/// where they ended (`None`: the run's own start stands); `None` when cancelled. `tail`: the
/// usual solves to come, for the progress bar.
///
/// # Errors
/// A `kl_close_keys` key that is not a clasp, or a stage's solve failing.
#[allow(clippy::too_many_arguments)]
fn close_in_order(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start: Option<&Positions>,
    tail: usize,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<PreStages>> {
    use crate::kl_close::{
        clasp_order, halves_apart_nm, KlClose, Stage, FOLLOWER_MAXITER, SEATED_GAP_TOL_ANG,
    };
    use rnatwine_core::model::loop_roles::Role;
    let assembly = match build {
        BuildSpec::Assembled(spec) => Some(*spec),
        _ => None,
    };
    let loops = loop_roles_for(files, assembly)?;
    let apart = |l: &rnatwine_core::model::loop_roles::LoopInfo| {
        start.and_then(|p| halves_apart_nm(p, l.halves)).unwrap_or(l.drawn_nm)
    };
    let (order, chosen_by) = clasp_order(&loops, &apart, &flags.kl_close_keys)?;
    let mut record = KlClose { order: order.clone(), chosen_by, stages: Vec::new(), note: None };
    if order.len() < 2 {
        record.note = Some(format!(
            "{} clasp(s) to order: the loops close together, as under \"together\"",
            order.len()
        ));
        return Ok(Some((record, (0.0, 0.0, None))));
    }
    let keys: Vec<String> = order.into_iter().map(|o| o.0).collect();
    let n = keys.len() - 1;
    let (mut build_s, mut solve_s) = (0.0, 0.0);
    let mut at: Option<Positions> = None;
    for k in 0..n {
        let mut stage_files = files.clone();
        let mut roles = stage_files.roles.clone().unwrap_or_default();
        for later in &keys[k + 1..] {
            roles.insert(later.clone(), Role::Open);
        }
        stage_files.roles = Some(roles);
        let stage_flags = Flags {
            xo_stage: false,
            assembly_strain_report: false,
            dom_bend: flags.dom_bend && k == 0,
            plain_maxiter: if k == 0 {
                flags.plain_maxiter
            } else {
                flags.plain_maxiter.min(FOLLOWER_MAXITER)
            },
            stall_kicks: if k == 0 { flags.stall_kicks } else { 0 },
            ..flags.clone()
        };
        if let Some((_, _, _, _, live)) = wiring {
            if let Ok(mut l) = live.lock() {
                l.phase = format!(
                    "closing loops one at a time: stage {} of {} ({} closing)",
                    k + 1,
                    n,
                    keys[..=k].join(", ")
                );
                l.gauge.fold = (k, n + tail);
                l.gauge.stage.clear();
            }
        }
        let from = at.as_ref().or(start);
        let Some(s) = solve_one(
            &stage_files,
            &stage_flags,
            reference,
            build,
            from,
            PhaseGate::Start(from),
            Baseline::Skip,
            wiring,
            &[],
        )?
        else {
            return Ok(None);
        };
        build_s += s.build_s;
        solve_s += s.solve_s;
        // The clasp the stage added, in every copy: the worst copy's.
        let added = &keys[k];
        let copies = format!("{added}#");
        let mine: Vec<&rnatwine_core::analysis::report::KlDetail> =
            s.report.kl.iter().filter(|d| d.key == *added || d.key.starts_with(&copies)).collect();
        let worst = |f: fn(&rnatwine_core::analysis::report::KlDetail) -> f64| {
            mine.iter().map(|d| f(d)).fold(0.0, f64::max)
        };
        let (gap, target) = (worst(|d| d.gap_ang), worst(|d| d.gap_target_ang));
        let twist = worst(|d| d.twist_error_deg);
        let formed = !mine.is_empty() && mine.iter().all(|d| d.formed);
        let met = mine.iter().all(|d| (d.gap_ang - d.gap_target_ang).abs() <= SEATED_GAP_TOL_ANG);
        let seated = !mine.is_empty() && (formed || met);
        record.stages.push(Stage {
            active: keys[..=k].to_vec(),
            energy: s.energy,
            termination: s.report.termination.as_str().to_string(),
            iterations: s.report.n_iter,
            solve_s: s.solve_s,
            gap_ang: gap,
            gap_target_ang: target,
            twist_error_deg: twist,
            formed,
            seated,
        });
        if k == 0 && !seated {
            record.note = Some(format!(
                "the driver {added} was not seated after its stage (gap {gap:.2} A against \
                 {target:.2}, register {twist:.2} deg off): the clasps closed together from the \
                 run's start"
            ));
            return Ok(Some((record, (build_s, solve_s, None))));
        }
        at = Some(s.pos);
    }
    Ok(Some((record, (build_s, solve_s, at))))
}

/// A per-term finite-difference check of the model a [`score`] evaluates, at one geometry.
#[derive(Debug, Clone)]
pub struct GradientCheck {
    /// Nucleotides in the case.
    pub n_nt: usize,
    /// The model's energy at the checked geometry.
    pub energy: f64,
    /// One probe per term, in the itemisation's order.
    pub probes: Vec<rnatwine_core::solve::gradcheck::TermProbe>,
    /// Build time, seconds.
    pub build_s: f64,
    /// Probe time, seconds.
    pub check_s: f64,
}

/// Central-difference every term of the model a relax's last solve minimises (the model
/// [`score`] builds: every cage whole) at `at` (the built geometry when `None`), displaced by a
/// seeded Gaussian of `perturb.0` nm when that is positive, over `sample` coordinates spread
/// over the structure (every one at 0), each term against its own analytic gradient
/// ([`rnatwine_core::solve::gradcheck::term_gradient_probe`]). A dev tool: it reports where a
/// term's gradient is not the derivative of its energy, or its energy jumps.
///
/// # Errors
/// As the build, and coordinates of another nucleotide count.
#[allow(clippy::too_many_arguments)]
pub fn gradient_check(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    at: Option<&rnatwine_core::geom::Positions>,
    perturb: (f64, u64),
    sample: usize,
    eps: f64,
    rel_tol: f64,
) -> Result<GradientCheck> {
    let build = assembly.map_or(BuildSpec::Design, BuildSpec::Assembled);
    let model = final_model(flags);
    let Some(Built { mut case, build_s, .. }) = build_for(
        files,
        &model,
        reference,
        &build,
        PhaseGate::Off,
        Baseline::Skip,
        None,
        &[],
        None,
    )?
    else {
        anyhow::bail!("the build was cancelled");
    };
    let base = at.cloned().unwrap_or_else(|| case.pos_built.clone());
    let at = if perturb.0 > 0.0 {
        rnatwine_core::solve::gradcheck::perturbed(&base, perturb.0, perturb.1)
    } else {
        base
    };
    // Assembles the model exactly as a score does, and checks the coordinate count.
    let scored = pipeline::score_at(&mut case, &model, &mut AssemblyState::default(), &at)
        .with_context(|| format!("checking {}", files.name))?;
    // `sample` coordinates spread over the structure, or every one.
    let coords = if sample == 0 {
        Vec::new()
    } else {
        rnatwine_core::solve::gradcheck::sample_indices(at.len() * 3, sample)
    };
    let t = std::time::Instant::now();
    let probes = rnatwine_core::solve::gradcheck::term_gradient_probe(
        &mut case.model,
        &at,
        &coords,
        eps,
        rel_tol,
    );
    Ok(GradientCheck {
        n_nt: at.len(),
        energy: scored.energy,
        probes,
        build_s,
        check_s: t.elapsed().as_secs_f64(),
    })
}

fn final_model(flags: &Flags) -> Flags {
    flags.final_stage().unwrap_or_else(|| flags.clone())
}

/// The inf-norm gradient of `start` under the run's final model with every cage whole
/// ([`final_model`], [`PhaseGate::Off`]): what a [`score`] of `start` reads. `None` when the
/// build was cancelled or `start` does not fit it.
fn start_gradient_under_final_model(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start: &rnatwine_core::geom::Positions,
) -> Result<Option<f64>> {
    let model = final_model(flags);
    let Some(Built { mut case, .. }) = build_for(
        files,
        &model,
        reference,
        build,
        PhaseGate::Off,
        Baseline::Skip,
        None,
        &[],
        None,
    )?
    else {
        return Ok(None);
    };
    Ok(pipeline::score_at(&mut case, &model, &mut AssemblyState::default(), start)
        .ok()
        .map(|sc| sc.grad_inf))
}

/// The facing dimer relaxed from each of [`FACING_OFFSETS_NM`], the lowest final energy kept,
/// every offset's energy in the notices.
///
/// [`FACING_OFFSETS_NM`]: rnatwine_core::model::assembly::FACING_OFFSETS_NM
fn solve_facing_offsets(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    let mut best: Option<(f64, Solved)> = None;
    let mut tried = Vec::new();
    let offsets = rnatwine_core::model::assembly::FACING_OFFSETS_NM;
    // Each try runs the reference solve in its own build, and the relax is the tries' work.
    set_gauge(wiring, |g| {
        g.reweigh(part::REFERENCE, |_| 0.0);
        g.reweigh(part::RELAX, |w| w * offsets.len() as f64);
        g.reach(part::RELAX);
    });
    for (k, d) in offsets.into_iter().enumerate() {
        if let Some((_, _, _, _, live)) = wiring {
            if let Ok(mut l) = live.lock() {
                l.phase = format!("facing offset {d:.1} nm");
                l.gauge.tries = (k, offsets.len());
                l.gauge.try_label =
                    format!("facing offset {d:.1} nm, {} of {}", k + 1, offsets.len());
            }
        }
        let f = Flags { assembly_facing_offset_nm: Some(d), ..flags.clone() };
        let Some(s) = solve_blocking_spec(files, &f, reference, build, None, wiring)? else {
            return Ok(None);
        };
        tried.push(format!("{d:.1} nm E {:.6}", s.energy));
        if best.as_ref().is_none_or(|(_, b)| s.energy < b.energy) {
            best = Some((d, s));
        }
    }
    let Some((d, mut s)) = best else { return Ok(None) };
    s.flags = flags.clone();
    Ok(Some(with_notices(
        s,
        vec![format!(
            "facing offsets relaxed: {}; kept {d:.1} nm, the lowest final energy",
            tried.join(", ")
        )],
    )))
}

/// Whether `spec` is a single ring of three or more copies joined alike, the assemblies
/// that start on a belt (`assembly_belt`) or the ring construction (`assembly_expand`).
fn ring_of_three_or_more(spec: &rnatwine_core::model::assembly::AssemblySpec) -> bool {
    spec.lattice.is_none()
        && spec.is_single_ring()
        && rnatwine_core::model::assembly::not_a_ring(
            spec.copies,
            false,
            spec.joins.iter().map(|j| (&j.a, &j.b)),
        )
        .is_none()
}

/// A single ring relaxed from each of its starts ([`RingStart`]), the lowest final energy kept,
/// every start's energy in the notices: the belt about the join fit's axis at the fit's own
/// radius, the belt at the radius keeping the fit's copy-to-copy chord, and the ring
/// construction about the copy's smallest principal axis. The chord start is not relaxed when
/// its radius is the fit's within [`BELT_CHORD_SKIP_FRAC`], nor when the copies give no belt.
/// Each start turns the others off, so none searches again.
///
/// [`BELT_CHORD_SKIP_FRAC`]: rnatwine_core::model::assembly::BELT_CHORD_SKIP_FRAC
fn solve_ring_starts(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    wiring: Option<Wiring<'_>>,
) -> Result<Option<Solved>> {
    use rnatwine_core::model::assembly::{chord_is_fit, BELT_CHORD_SKIP_FRAC};
    let classic = Flags { assembly_bent_start: false, ..flags.clone() };
    let flags_for = |start: RingStart| match start {
        RingStart::BeltFit => {
            Flags { assembly_expand: false, assembly_belt_chord: false, ..classic.clone() }
        }
        RingStart::BeltChord => {
            Flags { assembly_expand: false, assembly_belt_chord: true, ..classic.clone() }
        }
        RingStart::Ring => Flags { assembly_belt: false, ..classic.clone() },
        RingStart::Bent => {
            Flags { assembly_expand: false, assembly_belt_chord: false, ..flags.clone() }
        }
    };
    let mut starts = vec![RingStart::BeltFit, RingStart::BeltChord, RingStart::Ring];
    if flags.assembly_bent_start {
        starts.push(RingStart::Bent);
    }
    let mut solved: Vec<(RingStart, Solved)> = Vec::new();
    let mut tried: Vec<(RingStart, Option<f64>)> = Vec::new();
    let mut words = Vec::new();
    let mut radii_nm: Option<(f64, f64)> = None;
    for start in starts {
        if start == RingStart::BeltChord {
            let skip = match radii_nm {
                None => Some("the copies give no belt".to_string()),
                Some((fit, chord)) if chord_is_fit(fit, chord) => Some(format!(
                    "its radius {chord:.2} nm is within {:.0} % of the fit's {fit:.2} nm",
                    100.0 * BELT_CHORD_SKIP_FRAC
                )),
                Some(_) => None,
            };
            if let Some(why) = skip {
                tried.push((start, None));
                words.push(format!("{} not relaxed: {why}", start.describe()));
                continue;
            }
        }
        if let Some((_, _, _, _, live)) = wiring {
            if let Ok(mut l) = live.lock() {
                l.phase = format!("ring start: {}", start.describe());
            }
        }
        let f = flags_for(start);
        let Some(s) = solve_blocking_spec(files, &f, reference, build, None, wiring)? else {
            return Ok(None);
        };
        if start == RingStart::BeltFit {
            radii_nm = s
                .case
                .assembly
                .as_ref()
                .and_then(|a| a.belt)
                .map(|b| (b.natural_radius_nm, b.chord_radius_nm));
        }
        let radius = match (start, radii_nm) {
            (RingStart::BeltFit, Some((fit, _))) => format!(" ({fit:.2} nm)"),
            (RingStart::BeltChord, Some((_, chord))) => format!(" ({chord:.2} nm)"),
            _ => String::new(),
        };
        words.push(format!("{}{radius} E {:.6}", start.describe(), s.energy));
        tried.push((start, Some(s.energy)));
        solved.push((start, s));
    }
    let Some(lowest) = solved.iter().map(|(_, s)| s.energy).min_by(f64::total_cmp) else {
        return Ok(None);
    };
    // Starts within the tie of the lowest are one result as far as the energy can tell: the
    // first of them in search order is kept, so rounding does not choose among them.
    let tied: Vec<RingStart> = solved
        .iter()
        .filter(|(_, s)| s.energy - lowest <= RING_START_TIE_PN_NM)
        .map(|(k, _)| *k)
        .collect();
    let kept = tied[0];
    let Some((_, mut s)) = solved.into_iter().find(|(k, _)| *k == kept) else {
        return Ok(None);
    };
    s.flags = flags.clone();
    let line = if tied.len() > 1 {
        format!(
            "ring starts relaxed: {}; {} starts are tied, their final energies within {:.2} pN·nm \
             (0.1 kT) of the lowest: {}; kept the first of them in search order, the {} \
             (alone: {}), and the choice among them is not one the energy makes",
            words.join("; "),
            tied.len(),
            RING_START_TIE_PN_NM,
            tied.iter().map(|t| t.describe()).collect::<Vec<_>>().join(", "),
            kept.describe(),
            kept.alone()
        )
    } else {
        format!(
            "ring starts relaxed: {}; kept the {}, the lowest final energy (alone: {})",
            words.join("; "),
            kept.describe(),
            kept.alone()
        )
    };
    s.ring_starts = Some(RingStarts { tried, kept, tied, radii_nm });
    Ok(Some(with_notices(s, vec![line])))
}

/// One relax: [`solve_blocking_spec`] without the final crossover stage, from `start_from`
/// (the build's own start when `None`), its phase gate read as `gate` says.
/// Change the run's gauge, when there is a run.
fn set_gauge(wiring: Option<Wiring<'_>>, change: impl FnOnce(&mut crate::progress::RunGauge)) {
    if let Some((_, _, _, _, live)) = wiring {
        if let Ok(mut l) = live.lock() {
            change(&mut l.gauge);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_one(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    build: &BuildSpec<'_>,
    start_from: Option<&rnatwine_core::geom::Positions>,
    gate: PhaseGate<'_>,
    baseline_when: Baseline,
    wiring: Option<Wiring<'_>>,
    extra_open: &[String],
) -> Result<Option<Solved>> {
    let Some(Built { mut case, loops, baseline, build_s, assembled_start }) = build_for(
        files,
        flags,
        reference,
        build,
        gate,
        baseline_when,
        wiring,
        extra_open,
        start_from,
    )?
    else {
        return Ok(None);
    };
    // Past its build (and the reference solve in it), the run is at its relax; a first fold
    // whose gate frees loops has a second ([`solve_blocking_spec_placed`]).
    let freed = matches!(gate, PhaseGate::Start(_)) && !case.phase_free_loops.is_empty();
    set_gauge(wiring, |g| {
        g.reach(part::RELAX);
        if freed {
            g.fold.1 = g.fold.1.max(2);
        }
    });
    // `quick_start` is for a start the caller supplies, a shape already relaxed; the copies
    // placed here are a start of the fold's own, which the start-up stages are for.
    let quick_flags;
    let flags = if flags.quick_start && start_from.is_none() {
        quick_flags = Flags { quick_start: false, ..flags.clone() };
        &quick_flags
    } else {
        flags
    };
    let start_from = start_from.or(assembled_start.as_ref());
    // An assembly's iterates are positions of every copy, so the view needs the assembled
    // model to draw them on: built here, at the fold's start, on the worker. Not for one copy,
    // which the drawing on screen already is.
    if let Some((_, _, _, _, live)) = wiring {
        let wanted = live.lock().is_ok_and(|l| l.want_start);
        if wanted && case.assembly.as_ref().is_some_and(|a| a.copies > 1) {
            let start = start_from.cloned().unwrap_or_else(|| case.pos_built.clone());
            if let Ok(s) = crate::loader::scene_at(&files.name, &case, flags, &start) {
                if let Ok(mut l) = live.lock() {
                    l.start = Some(Box::new(s));
                }
            }
        }
    }

    let t1 = std::time::Instant::now();
    let mut state = AssemblyState::default();
    let outcome = if let Some((tx, cancel, preview, snapshots, live)) = wiring {
        let mut obs = WorkerObserver {
            live: Arc::clone(live),
            cancel: Arc::clone(cancel),
            tx: tx.clone(),
            preview: Arc::clone(preview),
            every: PREVIEW_EVERY,
            report_every: REPORT_EVERY,
            counter: Arc::clone(snapshots),
            last_energy: f64::NAN,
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
    let report = check(&case, &out.relax, None, CheckOptions::default());
    // One evaluation supplies both, so the strain map and the energy it is
    // captioned with cannot come from different geometries.
    let eg = case.model.energy_gradient_full(&out.pos, true, false);

    Ok(Some(with_notices(
        Solved {
            loops,
            files: files.clone(),
            flags: flags.clone(),
            case,
            pos: out.pos.clone(),
            report,
            per_vertex: eg.per_vertex.clone().unwrap_or_default(),
            energy: eg.energy,
            build_s,
            solve_s,
            state,
            ramp: out.ramp,
            duplex_rest: out.duplex_rest,
            copy_baseline: baseline,
            pivots: match build {
                BuildSpec::Assembled(spec) => spec.pivots.clone(),
                BuildSpec::Design | BuildSpec::Unrestrained(..) => Vec::new(),
            },
            assembly: match build {
                BuildSpec::Assembled(spec) => Some((*spec).clone()),
                BuildSpec::Design | BuildSpec::Unrestrained(..) => None,
            },
            first_stage: None,
            gate_first: None,
            phase_scheduled: BTreeMap::new(),
            kl_break: None,
            ring_starts: None,
            start_at_minimum: None,
            kl_close: None,
        },
        Vec::new(),
    )))
}

/// Stacked-step handedness of a supplied start against the build a relax from it uses, before
/// anything is solved ([`rnatwine_core::analysis::report::step_handedness`], build first): the
/// case is built as the relax builds it, without an assembly's one-copy reference solve and
/// with a lattice's copies cut from the drawn tile, so it costs a build only. Its
/// [`StepHandedness::new_left`](rnatwine_core::analysis::report::StepHandedness::new_left) are
/// the start's mirrored steps.
///
/// # Errors
/// As the build, and a start of another nucleotide count.
pub fn start_handedness(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    start: &rnatwine_core::geom::Positions,
) -> Result<rnatwine_core::analysis::report::StepHandedness> {
    let flags = Flags { assembly_strain_report: false, ..flags.clone() };
    let spec = assembly.map(|s| {
        let mut s = s.clone();
        if let Some(l) = s.lattice.as_mut() {
            l.template = rnatwine_core::model::lattice::Template::Drawn;
        }
        s
    });
    let build = spec.as_ref().map_or(BuildSpec::Design, BuildSpec::Assembled);
    let Some(Built { case, .. }) = build_for(
        files,
        &flags,
        reference,
        &build,
        PhaseGate::Start(None),
        Baseline::Skip,
        None,
        &[],
        None,
    )?
    else {
        bail!("the build was cancelled");
    };
    if start.len() != case.n_nt() {
        bail!(
            "the start carries {} nucleotide(s) and the build {}: not the same structure",
            start.len(),
            case.n_nt()
        );
    }
    Ok(rnatwine_core::analysis::report::StepHandedness {
        copies: case.assembly.as_ref().map(|a| a.layout.clone()),
        ..rnatwine_core::analysis::report::step_handedness(&case.pos_built, start, &case.segments)
    })
}

/// The energy at given coordinates, under the model a relax of the same design and flags
/// minimises: what [`score`] returns.
pub struct ScoredRun {
    /// The design scored.
    pub files: DesignFiles,
    /// The flags the model was built under.
    pub flags: Flags,
    /// The case, its model in the state the relax's last solve leaves it in.
    pub case: RelaxationCase,
    /// The coordinates scored, nm.
    pub pos: rnatwine_core::geom::Positions,
    /// Energy, per-term energies and gradient.
    pub scored: rnatwine_core::pipeline::Scored,
    /// The relax report's measures at these coordinates: loops, clashes, geometry. Its
    /// termination is not a solve's (nothing was solved).
    pub report: RelaxationReport,
    /// The loop roles the build used.
    pub loops: Vec<rnatwine_core::model::loop_roles::LoopInfo>,
    /// Seconds to build, including an assembly's one-copy reference solve.
    pub build_s: f64,
}

/// Score `at` (nm; an assembly's copies in copy order) without solving: the case is built as
/// for a relax (an assembly's one-copy reference solve and placement included, in the junction
/// state its spec names, without the search), and the energy evaluated under the model the
/// relax's last solve minimizes: every cage whole, as the final solve carries them, whatever
/// gate scheduled the solve that `at` came from.
///
/// # Errors
/// As the build, and coordinates of another nucleotide count.
pub fn score(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    assembly: Option<&AssemblySpec>,
    at: &rnatwine_core::geom::Positions,
) -> Result<ScoredRun> {
    let build = assembly.map_or(BuildSpec::Design, BuildSpec::Assembled);
    let model = final_model(flags);
    let model_flags = &model;
    let Some(Built { mut case, loops, build_s, .. }) = build_for(
        files,
        model_flags,
        reference,
        &build,
        PhaseGate::Off,
        Baseline::Skip,
        None,
        &[],
        None,
    )?
    else {
        anyhow::bail!("the build was cancelled");
    };
    let mut state = AssemblyState::default();
    let scored = pipeline::score_at(&mut case, model_flags, &mut state, at)
        .with_context(|| format!("scoring {}", files.name))?;
    let relax = rnatwine_core::solve::elastic::RelaxResult {
        ok: true,
        pos: at.clone(),
        energy: scored.energy,
        energy0: scored.energy_built,
        grad_norm: scored.grad_inf,
        grad_norm0: scored.grad_inf_built,
        n_iter: 0,
        n_fev: 1,
        message: "scored, not solved",
        termination: rnatwine_core::model::Termination::Abnormal,
        stalled: false,
        per_vertex_energy: None,
        precond: None,
    };
    let report = check(&case, &relax, None, CheckOptions::default());
    Ok(ScoredRun {
        files: files.clone(),
        flags: flags.clone(),
        case,
        pos: at.clone(),
        scored,
        report,
        loops,
        build_s,
    })
}

/// `s` with `notes` added to its assembly's notices.
fn with_notices(mut s: Solved, notes: Vec<String>) -> Solved {
    if let Some(plan) = s.case.assembly.as_mut() {
        plan.notices.extend(notes);
    }
    s
}

/// Write the relaxed structure as a STANDARD oxDNA `.dat`, header and box line copied from
/// the design's own `.dat`, every copy of an assembly in its order
/// ([`rnatwine_core::io::write_config::render_copies_from_str`]), and beside it the matching
/// topology, `<out>` with extension `.top`: the design's own, its strands repeated once per
/// copy ([`rnatwine_core::io::top::replicate_topology`]). A comment in the `E =` header makes
/// the file unreadable to oxView, so the flags land in `<out>.provenance.txt` (see
/// [`crate::provenance`]). Returns the topology written: `None` when the design has no
/// `.top`, or when that path is the design's own `.top` and the structure is one copy of it.
///
/// # Errors
/// Before anything is written, when an assembly's topology would replace the design's own;
/// then as the rendering and the writes fail.
pub fn write_relaxed_dat(solved: &Solved, out: impl AsRef<Path>) -> Result<Option<PathBuf>> {
    write_relaxed_dat_of(solved.parts(), out)
}

/// [`write_relaxed_dat`] of any run's parts: an earlier run's, over its rebuilt case.
///
/// # Errors
/// As [`write_relaxed_dat`].
pub fn write_relaxed_dat_of(run: RunParts<'_>, out: impl AsRef<Path>) -> Result<Option<PathBuf>> {
    let out = out.as_ref();
    if run.case.assembly.as_ref().is_some_and(|a| !a.copy_designs.is_empty()) {
        bail!(
            "a relaxed .dat holds copies of one design (its rows repeat the design's own), and \
             this assembly's copies are cut from different designs; export the PDB instead"
        );
    }
    let frame = &run.case.copy_frame;
    let copies = if frame.com.is_empty() { 1 } else { run.pos.len() / frame.com.len() };
    let top_out = out.with_extension("top");
    let own = run.files.top.as_ref().is_some_and(|t| {
        top_out.exists() && std::fs::canonicalize(&top_out).ok() == std::fs::canonicalize(t).ok()
    });
    if own && copies > 1 {
        bail!(
            "{} would replace the design's own topology with one for {copies} copies; write the \
             .dat under another name",
            top_out.display()
        );
    }
    let template = std::fs::read_to_string(&run.files.dat)
        .with_context(|| format!("reading {}", run.files.dat.display()))?;
    let text = rnatwine_core::io::write_config::render_copies_from_str(
        run.pos,
        &template,
        frame,
        &run.case.pairs,
    )
    .map_err(|m| anyhow::anyhow!("{}: {m}", run.files.dat.display()))
    .with_context(|| format!("rendering {}", out.display()))?;
    std::fs::write(out, text).with_context(|| format!("writing {}", out.display()))?;
    // After the configuration, so a failure here cannot cost the structure —
    // and reported, so a missing sidecar is never silent.
    crate::provenance::write_dat_provenance(out, run.flags)
        .and_then(|()| crate::provenance::append_helix_provenance(out, run.case))
        .and_then(|()| crate::provenance::append_termination_provenance(out, run.report))
        .with_context(|| {
            format!("writing {}", crate::provenance::dat_provenance_path(out).display())
        })?;
    let Some(top) = run.files.top.as_ref().filter(|_| !own) else { return Ok(None) };
    let topo =
        std::fs::read_to_string(top).with_context(|| format!("reading {}", top.display()))?;
    let topo = rnatwine_core::io::top::replicate_topology(&topo, copies)
        .map_err(|m| anyhow::anyhow!("{}: {m}", top.display()))?;
    std::fs::write(&top_out, topo).with_context(|| format!("writing {}", top_out.display()))?;
    Ok(Some(top_out))
}

/// The four numbers an export must be judged by, never the atom count alone.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportSummary {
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
    /// Which placement pass claimed how many nucleotides, in pass order; each takes only what
    /// earlier ones left, except the KL passes, which overwrite.
    pub placement_census: Vec<(&'static str, usize)>,
    /// Per-piece helical-stack fits, in export order.
    pub stack_fit: Vec<rnatwine_pdb::place::StackFit>,
    /// Per-stack chained fits, in export order.
    pub stack_chain: Vec<rnatwine_pdb::place::StackChainFit>,
    /// In-stack backbone steps crossing a piece boundary, and whether the chain broke there.
    pub stack_joins: Vec<rnatwine_pdb::place::StackJoin>,
    /// Exporter stacks as `(n_bp, coarse segments joined)`; an entry above one
    /// spans that many design-coaxial seams plus one.
    pub stack_runs: Vec<(usize, usize)>,
    /// Coarse segments cut into two exporter stacks where both strands end at one step:
    /// `(last pair before, first pair after)`.
    pub stack_cuts: Vec<((usize, usize), (usize, usize))>,
    /// Heavy-atom steric contacts on the coordinates written.
    pub steric: rnatwine_pdb::steric::StericReport,
    /// Crossover restrained bond-angle statistics on the same coordinates.
    pub angles: rnatwine_pdb::steric::AngleStats,
    /// Per kissing loop, the unit it was placed as and how well it fitted.
    pub kl_units: Vec<rnatwine_pdb::kl::KlPlacement>,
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

    /// The kissing-loop units as one line: how many loops each unit placed, the KL120 halves'
    /// worst fit and site deviation, the hih and A-form units where any, and every loop left to
    /// a fallback or not placed.
    #[must_use]
    pub fn kl_unit_line(&self) -> String {
        let placed = |u: &str| self.kl_units.iter().filter(|p| p.unit == u && p.n_nt > 0).count();
        let kl120: Vec<&rnatwine_pdb::kl::KlPlacement> =
            self.kl_units.iter().filter(|p| p.unit == "KL120" && p.n_nt > 0).collect();
        let worst = |f: fn(&rnatwine_pdb::kl::KlPlacement) -> Option<f64>| {
            kl120.iter().filter_map(|p| f(p)).fold(f64::NAN, f64::max)
        };
        let mut t = format!(
            "kissing-loop units: 6-bp {}, KL120 {}{}, fallback {}",
            placed("6-bp"),
            placed("KL120"),
            if kl120.is_empty() {
                String::new()
            } else {
                format!(
                    " (half fit rms <= {:.2} A, site deviation <= {:.2} A)",
                    worst(|p| p.iface_rmsd),
                    worst(|p| p.worst_dev)
                )
            },
            placed("fallback")
        );
        let hih = placed("hih");
        if hih > 0 {
            t.push_str(&format!(", hih {hih}"));
        }
        let aform = placed(rnatwine_pdb::aform_unit::UNIT);
        if aform > 0 {
            t.push_str(&format!(", aform {aform}"));
        }
        let fallback: Vec<&str> = self
            .kl_units
            .iter()
            .filter(|p| p.unit == "fallback" && p.n_nt > 0)
            .map(|p| p.key.as_str())
            .collect();
        if !fallback.is_empty() {
            t.push_str(&format!(" [laid on the run in order: {}]", fallback.join(", ")));
        }
        let open = self.kl_units.iter().filter(|p| p.skipped_gap_ang.is_some()).count();
        if open > 0 {
            t.push_str(&format!("; {open} open, not placed as a unit"));
        }
        for p in self.kl_units.iter().filter(|p| p.note.is_some()) {
            t.push_str(&format!("; {}: {}", p.key, p.note.as_deref().unwrap_or("")));
        }
        t
    }

    /// The placement census as one line: which pass owns the atoms. A residue the linker
    /// pass claimed carries no pairing, whatever `case.pairs` says.
    #[must_use]
    pub fn placement_line(&self) -> String {
        let parts: Vec<String> =
            self.placement_census.iter().map(|(n, c)| format!("{n} {c}")).collect();
        format!("placement: {}", parts.join(" | "))
    }

    /// The helical-stack fit, aggregated: how the stacks were cut and how far the placed C1'
    /// atoms sit from their coarse sites. The per-piece rmsd is the number to watch.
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
            // Local screw rise, not a windowed chord (which over-reads one anomalous step); `arc_excess`
            // is the arc length the coarse trace asks for beyond RISE_ANG per step, summed.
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
        if !self.stack_cuts.is_empty() {
            let at: Vec<String> = self
                .stack_cuts
                .iter()
                .map(|((a, b), (c, d))| format!("{a}-{b} | {c}-{d}"))
                .collect();
            s.push_str(&format!(
                "\n  {} stack(s) cut where both strands end at one step, each side fitted as its own helix: pairs {}",
                at.len(),
                at.join(", ")
            ));
        }
        s
    }

    /// The per-piece and per-stack fit as CSV, for a diagnostic dump. Row kinds `piece`, `stack`
    /// and `join` (one per in-stack backbone step crossing a piece boundary, `index` its 5'
    /// nucleotide, `n_bodies` 1 when the chain broke there, 0 when continuous by
    /// construction).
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
        s
    }

    /// The steric criteria: contact counts and densities, closest approach, role-pair
    /// breakdown and crossover bond angles. Reported with `line()`, never instead of it: the
    /// two are independent failure modes.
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

    /// What the alpha-kissing-loop pass placed, skipped and assumed; empty when the flag is
    /// off. Placements on an unpaired connector are an assumption (the template evidences the
    /// bound state) and are counted on the same line.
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
        if !a.unmatched_declarations.is_empty() {
            v.push(format!(
                "  {} declared four-pair loop(s) with a half off the aKL scaffold, not placed as aKL units: {}",
                a.unmatched_declarations.len(),
                a.unmatched_declarations.join(", ")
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

/// One value per [`Geometry`]: the full-atom view keeps a structure for each, so the Relaxed /
/// Initial switch shows one already built instead of placing the atoms again. Whoever holds it
/// clears both when the solve they came from is replaced.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PerGeometry<T> {
    relaxed: Option<T>,
    built: Option<T>,
}

impl<T> Default for PerGeometry<T> {
    fn default() -> Self {
        Self { relaxed: None, built: None }
    }
}

impl<T> PerGeometry<T> {
    fn slot(&mut self, g: Geometry) -> &mut Option<T> {
        match g {
            Geometry::Relaxed => &mut self.relaxed,
            Geometry::Built => &mut self.built,
        }
    }

    /// The value held for `g`.
    #[must_use]
    pub fn get(&self, g: Geometry) -> Option<&T> {
        match g {
            Geometry::Relaxed => self.relaxed.as_ref(),
            Geometry::Built => self.built.as_ref(),
        }
    }

    /// Hold `v` for `g`, replacing what was held for it; the other geometry's is kept.
    pub fn put(&mut self, g: Geometry, v: T) {
        *self.slot(g) = Some(v);
    }

    /// Drop and return what is held for `g` alone.
    pub fn take(&mut self, g: Geometry) -> Option<T> {
        self.slot(g).take()
    }

    /// Drop both.
    pub fn clear(&mut self) {
        self.relaxed = None;
        self.built = None;
    }

    /// How many geometries hold a value.
    #[must_use]
    pub fn len(&self) -> usize {
        usize::from(self.relaxed.is_some()) + usize::from(self.built.is_some())
    }

    /// Whether neither holds one.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// Export an atomistic PDB; refuses coordinates that don't match the topology.
///
/// `flags` is required - pass `Flags::adopted()` when exporting unsolved coordinates,
/// since the written file's `REMARK 250` records name the parameter set used. The records
/// after them name each kissing loop's family (`provenance::kl_lines`).
/// The harmonic thermal spread of `s` on its final model at its relaxed positions
/// ([`rnatwine_core::solve::modes::thermal_spread`]), with its wall time, s.
pub fn thermal_spread(s: &mut Solved) -> Result<(rnatwine_core::solve::modes::Spread, f64)> {
    let t0 = std::time::Instant::now();
    s.case.model.symmetry = None;
    let (h, _) = rnatwine_core::solve::hessian::model_hessian(&mut s.case.model, &s.pos);
    let spread = rnatwine_core::solve::modes::thermal_spread(&h, &s.pos)
        .map_err(|e| anyhow::anyhow!("the thermal spread's factorisation failed: {e:?}"))?;
    Ok((spread, t0.elapsed().as_secs_f64()))
}

/// A relaxed structure's thermal spread with the soft modes behind it, for the view.
#[derive(Debug, Clone)]
pub struct Flexibility {
    pub spread: rnatwine_core::solve::modes::Spread,
    /// The modes the idle motion draws, softest first: positive, not a rigid motion, and
    /// moving at least [`crate::breathe::COLLECTIVE_SHARE`] of the nucleotides
    /// ([`crate::breathe::collective`]), from the [`Self::searched`] lowest.
    pub modes: Vec<rnatwine_core::solve::modes::Mode>,
    /// How many of the lowest modes were searched: [`crate::breathe::search_size`], widened
    /// ([`crate::breathe::widened`]) while fewer than [`crate::breathe::MIXED_MAX`] were found.
    pub searched: usize,
    /// Wall time, s.
    pub secs: f64,
}

/// The thermal spread of `model` at `pos` ([`thermal_spread`]) and the soft motions of the
/// whole the idle motion draws, for a structure of `copies` copies. The model is taken by
/// value: the Hessian is of the model without its symmetry, which the caller's own model must
/// keep.
///
/// # Errors
/// When a factorisation fails.
pub fn flexibility(
    mut model: rnatwine_core::solve::ElasticModel,
    pos: &Positions,
    copies: usize,
) -> Result<Flexibility> {
    use rnatwine_core::solve::modes;
    let t0 = std::time::Instant::now();
    model.symmetry = None;
    let (h, _) = rnatwine_core::solve::hessian::model_hessian(&mut model, pos);
    let spread = modes::thermal_spread(&h, pos)
        .map_err(|e| anyhow::anyhow!("the thermal spread's factorisation failed: {e:?}"))?;
    // A wider search than the spread's: an assembly's loose ends fill the lowest modes, and
    // a design with many loose loops fills them with loop modes and unstable ones; widened
    // until enough motions of the whole are found to draw, or the cap.
    let rigid = modes::rigid_basis(pos);
    let mut searched = crate::breathe::search_size(copies);
    let modes = loop {
        let (found, _) = modes::lowest_modes(&h, searched)
            .map_err(|e| anyhow::anyhow!("the mode search's factorisation failed: {e:?}"))?;
        let kept = found.into_iter().filter(|m| modes::mode_kind(m, &rigid) == '+').collect();
        let modes = crate::breathe::collective(kept);
        match crate::breathe::widened(searched) {
            Some(k) if modes.len() < crate::breathe::MIXED_MAX => searched = k,
            _ => break modes,
        }
    };
    Ok(Flexibility { spread, modes, searched, secs: t0.elapsed().as_secs_f64() })
}

/// The PDB B-factor column's value that marks a nucleotide whose RMSF it does not hold: one
/// the spread does not determine ([`rnatwine_core::solve::modes::Spread::undetermined`]), or
/// one whose RMSF reaches the column's width (100 nm). Also the column's largest value.
pub const PDB_RMSF_SENTINEL_A: f64 = 999.99;

/// The per-nucleotide thermal spread as CSV: nucleotide, copy, RMSF (nm and A), and whether the
/// spread determines it (`undetermined` 1: it carries a share of a mode left out).
pub fn write_spread_csv(
    path: &Path,
    spread: &rnatwine_core::solve::modes::Spread,
    copy_nt: Option<usize>,
) -> Result<()> {
    let mut out = String::from("nt,copy,rmsf_nm,rmsf_a,undetermined\n");
    for (i, r) in spread.rmsf_nm.iter().enumerate() {
        let copy = copy_nt.map_or(0, |c| i / c.max(1));
        let u = u8::from(spread.undetermined.get(i).copied().unwrap_or(false));
        out.push_str(&format!("{i},{copy},{r:.6},{:.3},{u}\n", 10.0 * r));
    }
    std::fs::write(path, out).with_context(|| format!("writing {}", path.display()))
}

/// The B-factor column of the PDB at `path` set to each nucleotide's harmonic RMSF in A
/// (residues in the order written are the nucleotides in order), with a REMARK saying it is not
/// a B-factor. [`PDB_RMSF_SENTINEL_A`] marks an undetermined nucleotide and one beyond the
/// column. An mmCIF file (one with an `_atom_site` loop) gets the same values in
/// `B_iso_or_equiv` (`set_cif_rmsf_column`). Returns the nucleotides so marked.
pub fn set_pdb_rmsf_column(
    path: &Path,
    spread: &rnatwine_core::solve::modes::Spread,
) -> Result<usize> {
    let rmsf_nm = &spread.rmsf_nm;
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    // The PDB pass reads fixed columns, which an mmCIF row does not have: it would match no
    // atom and leave every B-factor at zero.
    if text.lines().any(|l| l.starts_with("_atom_site.")) {
        return set_cif_rmsf_column(path, &text, spread);
    }
    let mut out = String::with_capacity(text.len() + 200);
    let mut residue: Option<String> = None;
    let mut k: usize = 0;
    let mut capped = std::collections::BTreeSet::new();
    let mut remark_done = false;
    for line in text.lines() {
        let is_atom = line.starts_with("ATOM  ") || line.starts_with("HETATM");
        if is_atom && !remark_done {
            out.push_str(
                "REMARK   3 B-FACTOR COLUMN: HARMONIC RMSF AT 310 K IN ANGSTROM, NOT A B-FACTOR\n",
            );
            out.push_str(&format!(
                "REMARK   3 {PDB_RMSF_SENTINEL_A:.2}: NOT DETERMINED (A LOOSE MODE BELOW 1E-4 PN/NM, OR RMSF >= 100 NM)\n"
            ));
            remark_done = true;
        }
        if is_atom && line.len() >= 66 {
            let key = line[17..27].to_string();
            if residue.as_ref() != Some(&key) {
                if residue.is_some() {
                    k += 1;
                }
                residue = Some(key);
            }
            let Some(&r) = rmsf_nm.get(k) else {
                anyhow::bail!(
                    "{} has more residues than the {} nucleotides",
                    path.display(),
                    rmsf_nm.len()
                );
            };
            let mut b = 10.0 * r;
            if b >= PDB_RMSF_SENTINEL_A || spread.undetermined.get(k).copied().unwrap_or(false) {
                b = PDB_RMSF_SENTINEL_A;
                capped.insert(k);
            }
            out.push_str(&line[..60]);
            out.push_str(&format!("{b:6.2}"));
            out.push_str(&line[66..]);
        } else {
            out.push_str(line);
        }
        out.push('\n');
    }
    if residue.is_some() && k + 1 != rmsf_nm.len() {
        anyhow::bail!(
            "{} has {} residues for {} nucleotides",
            path.display(),
            k + 1,
            rmsf_nm.len()
        );
    }
    std::fs::write(path, out).with_context(|| format!("writing {}", path.display()))?;
    Ok(capped.len())
}

/// [`set_pdb_rmsf_column`] for mmCIF: each atom row's `B_iso_or_equiv` set to the RMSF of the
/// nucleotide its `label_seq_id` names (the writer's index plus one), with comment lines before
/// the atom loop saying the column is not a B-factor. Rows are rejoined with single spaces, as
/// [`rnatwine_pdb::write::write_cif`] writes them.
fn set_cif_rmsf_column(
    path: &Path,
    text: &str,
    spread: &rnatwine_core::solve::modes::Spread,
) -> Result<usize> {
    let lines: Vec<&str> = text.lines().collect();
    let Some(first) = lines.iter().position(|l| l.starts_with("_atom_site.")) else {
        bail!("{} has no _atom_site loop", path.display());
    };
    let mut cols: Vec<&str> = Vec::new();
    let mut body = first;
    while body < lines.len() && lines[body].starts_with("_atom_site.") {
        cols.push(&lines[body].trim()["_atom_site.".len()..]);
        body += 1;
    }
    let col = |name: &str| {
        cols.iter()
            .position(|c| *c == name)
            .with_context(|| format!("{} has no _atom_site.{name}", path.display()))
    };
    let (i_b, i_seq) = (col("B_iso_or_equiv")?, col("label_seq_id")?);
    // A comment inside the loop would end it for a reader that stops at `#`, so the note goes
    // before the loop's own `loop_`.
    let note_at =
        lines[..first].iter().rposition(|l| l.trim_start().starts_with("loop_")).unwrap_or(first);
    let mut out = String::with_capacity(text.len() + 200);
    let mut seen = BTreeSet::new();
    let mut capped = BTreeSet::new();
    for (j, line) in lines.iter().enumerate() {
        if j == note_at {
            out.push_str("# B_iso_or_equiv: HARMONIC RMSF AT 310 K IN ANGSTROM, NOT A B-FACTOR\n");
            out.push_str(&format!(
                "# {PDB_RMSF_SENTINEL_A:.2}: NOT DETERMINED (A LOOSE MODE BELOW 1E-4 PN/NM, OR RMSF >= 100 NM)\n"
            ));
        }
        let t = line.trim_start();
        if j < body || !(t.starts_with("ATOM ") || t.starts_with("HETATM ")) {
            out.push_str(line);
            out.push('\n');
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != cols.len() {
            bail!(
                "{}: an atom row of {} fields for {} columns",
                path.display(),
                f.len(),
                cols.len()
            );
        }
        let i =
            f[i_seq].parse::<usize>().ok().and_then(|s| s.checked_sub(1)).with_context(|| {
                format!("{}: label_seq_id {:?} is not a residue", path.display(), f[i_seq])
            })?;
        let Some(&r) = spread.rmsf_nm.get(i) else {
            bail!("{} names nucleotide {} of {}", path.display(), i + 1, spread.rmsf_nm.len());
        };
        let mut b = 10.0 * r;
        if b >= PDB_RMSF_SENTINEL_A || spread.undetermined.get(i).copied().unwrap_or(false) {
            b = PDB_RMSF_SENTINEL_A;
            capped.insert(i);
        }
        let value = format!("{b:.2}");
        let row: Vec<&str> =
            f.iter().enumerate().map(|(c, v)| if c == i_b { value.as_str() } else { *v }).collect();
        seen.insert(i);
        out.push_str(&row.join(" "));
        out.push('\n');
    }
    if seen.len() != spread.rmsf_nm.len() {
        bail!(
            "{} has {} residues for {} nucleotides",
            path.display(),
            seen.len(),
            spread.rmsf_nm.len()
        );
    }
    std::fs::write(path, out).with_context(|| format!("writing {}", path.display()))?;
    Ok(capped.len())
}

pub fn export_pdb(
    files: &DesignFiles,
    case: &RelaxationCase,
    pos_nm: &Positions,
    flags: &Flags,
    out: impl AsRef<Path>,
) -> Result<ExportSummary> {
    let pos_ang = to_angstrom(pos_nm);
    let (top, txt) = files.texts();
    let opts = export_options_for(files, case, flags);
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

    // Added after the writer, not inside it: `render_pdb` output is tested byte for byte.
    crate::provenance::stamp_pdb_file_for(out.as_ref(), flags, case)
        .with_context(|| format!("adding provenance records to {}", out.as_ref().display()))?;

    Ok(summarise_export(&rep, case))
}

/// [`export_pdb`] of `pos_nm` moved rigidly: the structure placed in the model's frame, as
/// [`export_pdb`] places it, and every atom then moved to `a x + b` (`a` a proper rotation, `b`
/// nm). The atoms are the model frame's export moved, atom for atom: the placement's passes
/// read the frame they run in, so placing the moved sites would build a slightly different
/// structure.
///
/// # Errors
/// As [`export_pdb`].
pub fn export_pdb_moved(
    files: &DesignFiles,
    case: &RelaxationCase,
    pos_nm: &Positions,
    flags: &Flags,
    motion: (rnatwine_core::linalg::Mat3, rnatwine_core::geom::Vec3),
    out: impl AsRef<Path>,
) -> Result<ExportSummary> {
    let pos_ang = to_angstrom(pos_nm);
    let (top, txt) = files.texts();
    let opts = export_options_for(files, case, flags);
    let mut ps = rnatwine_pdb::place_for_pdb(case, &pos_ang, top.as_deref(), txt.as_deref(), &opts)
        .with_context(|| format!("exporting {}", out.as_ref().display()))?;
    let (a, b) = motion;
    let moved = |x: rnatwine_core::geom::Vec3| {
        let v = rnatwine_core::linalg::mat_vec(&a, x);
        [v[0] + 10.0 * b[0], v[1] + 10.0 * b[1], v[2] + 10.0 * b[2]]
    };
    for res in ps.placed.values_mut() {
        for (_, x) in res.iter_mut() {
            *x = moved(*x);
        }
    }
    for x in &mut ps.pos_ang {
        *x = moved(*x);
    }
    export_pdb_from_placed(files, case, &ps, flags, out)
}

/// The `TITLE` record's text for a design.
#[must_use]
pub fn export_title(files: &DesignFiles) -> String {
    format!("RNAtwine {}", files.name)
}

/// [`export_options`] plus the grafts of an imported design: its locked motifs'
/// (`<stem>.locks.toml`) residues from the atoms read (`<stem>.locked_atoms.pdb`), carried
/// onto the current sites. A design with no lock file gets [`export_options`] unchanged.
#[must_use]
pub fn export_options_for(
    files: &DesignFiles,
    case: &RelaxationCase,
    flags: &Flags,
) -> rnatwine_pdb::ExportOptions {
    let mut o = export_options(flags);
    o.grafts = import_grafts(&files.dat, case);
    o.loop_source = import_loop_atoms(&files.dat, case);
    o
}

/// Residues of an import's atom side file by design index, numbered as
/// [`rnatwine_core::io::side_atoms`] says (the file's remark names its block).
fn atoms_by_index(
    text: &str,
) -> std::collections::BTreeMap<usize, rnatwine_pdb::residues::Residue> {
    let mut by_res: std::collections::BTreeMap<usize, rnatwine_pdb::residues::Residue> =
        Default::default();
    use rnatwine_core::io::side_atoms;
    let block = side_atoms::block_of(text.lines());
    for l in text.lines().filter(|l| l.starts_with("ATOM") && l.len() >= 54) {
        let (Some(i), Ok(x), Ok(y), Ok(z)) = (
            side_atoms::index_of(l, block),
            l[30..38].trim().parse::<f64>(),
            l[38..46].trim().parse::<f64>(),
            l[46..54].trim().parse::<f64>(),
        ) else {
            continue;
        };
        let name = rnatwine_pdb::pdbread::normalize_name(&l[12..16]);
        by_res.entry(i).or_default().push((name, [x, y, z]));
    }
    by_res
}

/// Where every site of `case` sat when an import's side files were read, A, with the
/// nucleotides of one copy and the number of copies. The side files hold one copy, in the
/// import's own frame: a single design's built sites are that frame; an assembly's are its
/// placed copies (moved, their arms swung, junctions pivoted), so each copy takes the
/// design's own configuration instead. `None` when an assembly's configuration does not read
/// or does not match its copies.
fn reading_frame(
    dat: &Path,
    case: &RelaxationCase,
) -> Option<(Vec<rnatwine_core::geom::Vec3>, usize, usize)> {
    let n = case.pos_built.len();
    let Some(plan) = case.assembly.as_ref() else {
        return Some(((0..n).map(|i| case.pos_built.row(i).map(|v| v * 10.0)).collect(), n, 1));
    };
    let one = read_coords_nm(dat).ok()?;
    let n1 = plan.layout.uniform_len()?;
    if n1 == 0 || one.len() != n1 || n != n1 * plan.copies {
        return None;
    }
    let frame = (0..n).map(|i| one.row(i % n1).map(|v| v * 10.0)).collect();
    Some((frame, n1, plan.copies))
}

/// An imported design's residues outside its stems as read (`<stem>.loop_atoms.pdb`), with
/// every site as imported, for every copy of an assembly; `None` when the design has no such
/// file.
#[must_use]
pub fn import_loop_atoms(
    dat: &Path,
    case: &RelaxationCase,
) -> Option<rnatwine_pdb::place::SourceAtoms> {
    let stem = dat.file_stem()?.to_string_lossy().into_owned();
    let text =
        std::fs::read_to_string(dat.with_file_name(format!("{stem}.loop_atoms.pdb"))).ok()?;
    let (built_ang, n1, copies) = reading_frame(dat, case)?;
    let mut residues: std::collections::BTreeMap<usize, rnatwine_pdb::residues::Residue> =
        Default::default();
    for (i, a) in atoms_by_index(&text).into_iter().filter(|(i, a)| *i < n1 && !a.is_empty()) {
        for k in 0..copies {
            residues.insert(k * n1 + i, a.clone());
        }
    }
    (!residues.is_empty()).then_some(rnatwine_pdb::place::SourceAtoms { residues, built_ang })
}

/// The grafts declared beside an imported design; empty when there are none or they do not read.
#[must_use]
pub fn import_grafts(dat: &Path, case: &RelaxationCase) -> Vec<rnatwine_pdb::place::Graft> {
    let locks = rnatwine_core::io::locks::path_beside(dat);
    let stem = dat.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let atoms_path = dat.with_file_name(format!("{stem}.locked_atoms.pdb"));
    let (Ok(lt), Ok(at)) = (std::fs::read_to_string(&locks), std::fs::read_to_string(&atoms_path))
    else {
        return Vec::new();
    };
    let Ok(table) = lt.parse::<toml::Table>() else { return Vec::new() };
    let Some((frame, n1, copies)) = reading_frame(dat, case) else { return Vec::new() };
    let by_res = atoms_by_index(&at);
    let n = case.pos_built.len();
    let idx =
        |v: &toml::Value| v.as_integer().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < n);
    // A ligand's contact residues and their pair partners keep their measured atoms.
    let mut partner = vec![usize::MAX; n];
    for &(i, j) in &case.pairs {
        if i < n && j < n {
            partner[i] = j;
            partner[j] = i;
        }
    }
    let manifest = crate::source_numbering::manifest_beside(dat);
    let contacts: std::collections::BTreeSet<usize> = std::fs::read_to_string(&manifest)
        .ok()
        .and_then(|t| t.parse::<toml::Table>().ok())
        .and_then(|t| t.get("ligand").and_then(toml::Value::as_array).cloned())
        .into_iter()
        .flatten()
        .flat_map(|e| {
            let c = e.get("contacts").and_then(toml::Value::as_array).cloned().unwrap_or_default();
            c.iter().filter_map(idx).collect::<Vec<_>>()
        })
        .flat_map(|i| (0..copies).map(move |k| k * n1 + i))
        .flat_map(|i| [i, partner[i]])
        .filter(|&i| i < n)
        .collect();
    table
        .get("lock")
        .and_then(toml::Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|e| {
            let sites: Vec<usize> =
                e.get("sites")?.as_array()?.iter().map(idx).collect::<Option<_>>()?;
            (sites.iter().all(|&i| i < n1)).then_some(sites)
        })
        // One graft per copy: the side file holds copy 0's atoms, in the import's frame.
        .flat_map(|sites| {
            (0..copies).map(move |k| sites.iter().map(|&i| k * n1 + i).collect::<Vec<_>>())
        })
        .map(|sites| rnatwine_pdb::place::Graft {
            frame_at_ang: sites.iter().map(|&i| frame[i]).collect(),
            residues: sites
                .iter()
                .filter_map(|&i| by_res.get(&(i % n1)).map(|a| (i, a.clone())))
                .collect(),
            replace: sites.iter().copied().filter(|i| contacts.contains(i)).collect(),
            frame_sites: sites,
        })
        .collect()
}

/// The export options a run's flags imply, the one place the mapping lives so the 3D view
/// and Export place alike. `kl_relax_ends` and `stack_axis_flip` stay at their defaults.
#[must_use]
pub fn export_options(flags: &Flags) -> rnatwine_pdb::ExportOptions {
    rnatwine_pdb::ExportOptions {
        crossover_unit: flags.crossover_unit,
        kl_flank_motif: flags.kl_flank_motif,
        steric_relief: flags.steric_relief,
        ..Default::default()
    }
}

/// Write a PDB from an already-placed structure and summarize it. `key` must have been
/// checked against the live one first; see [`ExportKey`].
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
    crate::provenance::stamp_pdb_file_for(out.as_ref(), flags, case)
        .with_context(|| format!("adding provenance records to {}", out.as_ref().display()))?;
    Ok(summarise_export(&rep, case))
}

/// The four export numbers and their company, from the exporter's own report.
fn summarise_export(
    rep: &rnatwine_pdb::export::ExportPdbReport,
    case: &RelaxationCase,
) -> ExportSummary {
    let mut seq_source = describe_sequence_source(&rep.seq_source);
    if let Some(note) = rnatwine_pdb::export::copy_sequence_note(case, &rep.seq) {
        seq_source = format!("{seq_source}; {note}");
    }
    ExportSummary {
        n_atoms: rep.n_atoms,
        in_tolerance: rep.o3p_in_tolerance,
        median_o3p_ang: rep.o3p_median_ang,
        n_defects: rep.n_backbone_defects,
        seq_source,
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
        placement_census: {
            let e = &rep.export;
            let mut c = vec![
                ("stacks", e.n_from_stacks),
                ("short paired runs", e.n_from_short_runs),
                ("rigid KL units", e.n_kl_units),
                ("KL120 units", e.n_kl120_units),
                ("aKL units", e.akl_unit.n_nt),
                ("AA bulges", e.n_aa_bulges),
                ("loop-outs", e.n_loop_outs),
                ("hairpins", e.n_from_loops),
                ("from input atoms", e.n_from_input),
                ("input atoms over templates", e.n_input_over_templates),
                ("linkers", e.n_from_linkers),
            ];
            // Named only where the pass placed residues, so a census without hih or A-form loops
            // reads as before.
            if e.n_hih_units > 0 {
                c.insert(4, ("hih units", e.n_hih_units));
            }
            if e.n_aform_units > 0 {
                let at = c.iter().position(|(k, _)| *k == "aKL units").expect("listed above");
                c.insert(at, ("aform units", e.n_aform_units));
            }
            c
        },
        stack_fit: rep.export.stack_fit.clone(),
        stack_runs: rep.export.stack_runs.clone(),
        stack_cuts: rep.export.stack_cuts.clone(),
        stack_chain: rep.export.stack_chain.clone(),
        stack_joins: rep.export.stack_joins.clone(),
        steric: rep.steric.clone(),
        angles: rep.angles.clone(),
        kl_units: rep.export.kl_report.clone(),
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

/// Build the ball-and-stick structure for the viewer under the run's own
/// [`export_options`], so it is the structure the Export button would write.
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
        &export_options_for(files, case, flags),
    )
}

// ── reusing the viewed structure for the export ──────────────────────────────

/// What a built atomistic structure is a valid export of: the Export button writes the
/// structure the 3D view holds only when this key matches the live one. With
/// [`ViewStructure::is_current_for`]'s coordinate test it covers every byte written: `solve`
/// (one serial per completed solve), `design`, `opts`, `flags` and `seq`. Nothing may mutate
/// a `Solved` in place under a fixed serial.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportKey {
    pub solve: u64,
    pub design: String,
    pub opts: rnatwine_pdb::ExportOptions,
    pub flags: Flags,
    pub seq: Vec<char>,
}

impl ExportKey {
    /// The key a structure built from `case` under `flags` must carry to be written; re-reads
    /// the design's `.top` and `.txt`.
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
        let opts = export_options_for(files, case, flags);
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
    /// Whether this structure may be written as the export of these coordinates: the key must
    /// match and the coordinates the placement read must be bitwise identical to these.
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

/// A ball-and-stick build on a worker thread, shaped like [`SolveHandle`]: steric relief
/// alone takes seconds to minutes.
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
    /// Start a build on a worker thread; `solve` is the serial for the structure's [`ExportKey`].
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

    /// Drain progress messages and check for a result, non-blocking; `Some` exactly once.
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

/// Everything a ball-and-stick build needs, owned. The case is CLONED out of the
/// [`Solved`]: `Box<dyn Term>` is `Send` but not `Sync`, so a worker can own a case but
/// not borrow one.
pub struct AtomisticJob {
    pub files: DesignFiles,
    /// The case the solve built.
    pub case: RelaxationCase,
    /// The relaxed coordinates, nm.
    pub pos: Positions,
    pub flags: Flags,
}

impl AtomisticJob {
    /// Clone the inputs a build needs out of a finished solve.
    #[must_use]
    pub fn of(solved: &Solved) -> Self {
        Self::of_geometry(solved, Geometry::Relaxed)
    }

    /// The build of `solved` from its relaxed coordinates, or from the as-built ones the relax
    /// started from (the pre-relax structure, rebuilt at the design's own positions).
    #[must_use]
    pub fn of_geometry(solved: &Solved, geometry: Geometry) -> Self {
        Self {
            files: solved.files.clone(),
            case: solved.case.clone(),
            pos: match geometry {
                Geometry::Built => solved.case.pos_built.clone(),
                Geometry::Relaxed => solved.pos.clone(),
            },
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

/// Place a solved design for the viewer, watched by `obs`; `Ok(None)` when the observer asked
/// to stop.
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
