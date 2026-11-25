//! Inspect > Compare's **Relax into map**: the run on screen relaxed into the density map open
//! as the reference, on a worker as Relax runs, through the pipeline `rnatwine relax --map` runs
//! ([`rnatwine_run::maprelax`]). The result is a run of the session, measured against the map
//! where the relax placed it; its structures are written in the map's frame, with the records
//! the command line writes. A run file does not store the map stage.
//!
//! Long-form notes: docs/app.md

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, TryRecvError};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use egui::RichText;
use rnatwine_core::analysis::report::RelaxationReport;
use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::RelaxationCase;
use rnatwine_core::solve::lbfgs::{Control, Observer, Progress};
use rnatwine_run::experiment::{self, Hand, MapPlacement};
use rnatwine_run::maprelax::{self, MapFrame, MapInput, MapOptions, MapRecord, NoiseFrom};
use rnatwine_run::session::{DesignFiles, ExportSummary, RunParts};
use rnatwine_run::shown::Shown;

use super::{file_label, history, Loaded, Representation, RnatwineApp};
use crate::theme;

/// Report lines as one status line: each line's runs of spaces closed up, `; ` between lines.
fn one_line(lines: &[String]) -> String {
    let one = |l: &String| l.split_whitespace().collect::<Vec<_>>().join(" ");
    lines.iter().map(one).collect::<Vec<_>>().join("; ")
}

/// What set the hand, as the report says it.
const HAND_SET_BY: &str = "the Hand menu";

/// Where a resolution typed in comes from, as the report and the records say it.
const RESOLUTION_ENTERED: &str = "the value entered in Compare";

/// The form's settings for the map open in Compare.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct MapRelaxUi {
    /// The map they are for.
    pub(crate) map: Option<PathBuf>,
    /// The resolution the map states without being told (an EMDB header beside it, a header
    /// label), A, and where.
    pub(crate) found: Option<(f64, String)>,
    /// The resolution to relax at, A, as typed.
    pub(crate) resolution: String,
    pub(crate) hand: Hand,
    pub(crate) weight_scale: f64,
    pub(crate) noise: NoiseFrom,
    /// A second map in the first's frame (the other half map), never read by the relax.
    pub(crate) check: Option<PathBuf>,
}

impl Default for MapRelaxUi {
    fn default() -> Self {
        Self {
            map: None,
            found: None,
            resolution: String::new(),
            hand: Hand::Auto,
            weight_scale: 1.0,
            noise: NoiseFrom::Residual,
            check: None,
        }
    }
}

impl MapRelaxUi {
    /// The form for the map at `path`, its resolution filled in when the map states one.
    pub(crate) fn for_map(path: &Path) -> Self {
        let found = maprelax::resolution_of(path);
        let resolution = found.as_ref().map(|f| format!("{}", f.0)).unwrap_or_default();
        Self { map: Some(path.to_path_buf()), found, resolution, ..Self::default() }
    }

    /// The resolution to relax at: `None` to read the one the map states, or the value typed,
    /// with where it comes from; why there is none.
    pub(crate) fn resolution(&self) -> Result<(Option<f64>, String), String> {
        let t = self.resolution.trim();
        if t.is_empty() {
            return Err("give the map's resolution: neither an EMDB header beside the map \
                        (emd-N.xml) nor a header label states one"
                .into());
        }
        let r: f64 = t.parse().map_err(|_| format!("the resolution {t:?} is not a number"))?;
        if !(r.is_finite() && r > 0.0) {
            return Err(format!("a resolution of {r} A"));
        }
        match &self.found {
            Some((v, from)) if *v == r => Ok((None, from.clone())),
            _ => Ok((Some(r), RESOLUTION_ENTERED.to_string())),
        }
    }

    fn options(&self) -> MapOptions {
        MapOptions {
            weight_scale: self.weight_scale,
            noise: self.noise,
            hand: self.hand,
            frame: MapFrame::Map,
            hand_set_by: HAND_SET_BY.to_string(),
        }
    }
}

/// A run relaxed into a map: everything its exports and its drawing read.
pub(crate) struct MapRun {
    /// The run it was relaxed from, by history id.
    pub(crate) source: usize,
    pub(crate) map: PathBuf,
    /// The map, for measuring the PDB written (the reference's own, shared).
    reference: Arc<experiment::Reference>,
    files: DesignFiles,
    case: Box<RelaxationCase>,
    flags: Flags,
    /// The structure fitted, nm, in the model's frame, and its report.
    pub(crate) pos: Positions,
    report: RelaxationReport,
    /// The placement the relax kept: Compare measures the run there.
    pub(crate) placement: MapPlacement,
    pub(crate) record: MapRecord,
    /// The report's `relax into map` block.
    pub(crate) lines: Vec<String>,
}

impl MapRun {
    fn parts(&self) -> RunParts<'_> {
        RunParts {
            files: &self.files,
            case: &self.case,
            pos: &self.pos,
            flags: &self.flags,
            report: &self.report,
        }
    }

    /// The map's name.
    pub(crate) fn map_name(&self) -> String {
        file_label(&self.map)
    }
}

/// What the worker hands back: the source's case and the stage's result.
struct MapDone {
    files: DesignFiles,
    case: Box<RelaxationCase>,
    flags: Flags,
    pos: Positions,
    pos_built: Positions,
    report: RelaxationReport,
    energy: f64,
    solve_s: f64,
    placement: MapPlacement,
    record: MapRecord,
    lines: Vec<String>,
}

/// The latest iterate (iteration, energy, |g|inf) and what the worker is doing.
type Gauge = Arc<Mutex<(Option<(usize, f64, f64)>, String)>>;

/// A relax into a map running on a worker.
pub(crate) struct MapJob {
    source: usize,
    map: PathBuf,
    reference: Arc<experiment::Reference>,
    cancel: Arc<AtomicBool>,
    progress: Gauge,
    rx: Receiver<Result<Box<MapDone>, String>>,
    started: Instant,
}

/// A fitted PDB being written: the run, and the report's lines with its numbers.
type PdbJob = (usize, Receiver<Result<(Vec<String>, Option<ExportSummary>), String>>);

/// The relaxes into a map of this session, the one running, and a PDB being written.
#[derive(Default)]
pub(crate) struct MapRelaxState {
    pub(crate) ui: MapRelaxUi,
    pub(crate) job: Option<MapJob>,
    pub(crate) runs: std::collections::BTreeMap<usize, MapRun>,
    pdb: Option<PdbJob>,
}

impl MapRelaxState {
    /// Whether a relax into a map or a fitted PDB is being made.
    pub(crate) fn busy(&self) -> bool {
        self.job.is_some() || self.pdb.is_some()
    }
}

/// Polls the cancel flag and keeps the latest iterate for the panel.
struct MapObserver {
    cancel: Arc<AtomicBool>,
    progress: Gauge,
}

impl Observer for MapObserver {
    fn on_iterate(&mut self, p: &Progress<'_>) -> Control {
        if self.cancel.load(Ordering::Relaxed) {
            return Control::Stop;
        }
        if p.n_iter.is_multiple_of(25) {
            if let Ok(mut g) = self.progress.lock() {
                g.0 = Some((p.n_iter, p.energy, p.grad_inf));
            }
        }
        Control::Continue
    }

    fn wants_x(&self, _n_iter: usize) -> bool {
        false
    }
}

/// The source run, owned by the worker.
struct Source {
    files: DesignFiles,
    case: Box<RelaxationCase>,
    flags: Flags,
    pos: Positions,
    report: RelaxationReport,
}

/// Read the map, make it ready, relax into it and measure: what `rnatwine relax --map` does
/// after its solve.
fn run_job(
    src: Source,
    map: &Path,
    resolution: (Option<f64>, String),
    check: Option<&Path>,
    opts: &MapOptions,
    obs: &mut MapObserver,
) -> anyhow::Result<Box<MapDone>> {
    let progress = Arc::clone(&obs.progress);
    let say = |s: &str| {
        if let Ok(mut g) = progress.lock() {
            g.1 = s.to_string();
        }
    };
    say("reading the map");
    let mut input = MapInput::read(map, resolution.0)?;
    input.resolution_from = resolution.1;
    let check = match check {
        Some(c) => Some(MapInput::read(c, Some(input.resolution_ang))?),
        None => None,
    };
    say("placing the model and measuring the map");
    let ready = maprelax::ready(&input, &src.pos, opts)?;
    say("relaxing into the map");
    let parts = RunParts {
        files: &src.files,
        case: &src.case,
        pos: &src.pos,
        flags: &src.flags,
        report: &src.report,
    };
    let stage = maprelax::relax_into_map(parts, &ready.mm, obs)?;
    say("measuring the fit");
    let done = maprelax::finish(&input, &ready, stage, check.as_ref(), &src.pos, opts)?;
    let mut lines = ready.lines.clone();
    lines.extend(done.lines.iter().cloned());
    Ok(Box::new(MapDone {
        pos_built: src.case.pos_built.clone(),
        files: src.files,
        case: src.case,
        flags: src.flags,
        energy: done.stage.elastic_after,
        solve_s: done.stage.solve_s,
        report: done.stage.report,
        pos: done.stage.pos,
        placement: ready.mm.placement.clone(),
        record: done.record,
        lines,
    }))
}

impl RnatwineApp {
    /// The map run on screen, by history id.
    pub(super) fn map_run_on_screen(&self) -> Option<usize> {
        self.run_on_screen().filter(|id| self.maps.runs.contains_key(id))
    }

    /// The map open in Compare, with its path, when there is one.
    fn compare_map(&self) -> Option<(PathBuf, Arc<experiment::Reference>)> {
        let c = self.exp_ref.as_ref()?;
        match (&*c.reference, &c.path) {
            (experiment::Reference::Map(_), Some(p)) => Some((p.clone(), Arc::clone(&c.reference))),
            _ => None,
        }
    }

    /// Set Compare's form for the map open as a script's shot asks.
    pub(super) fn set_map_form(&mut self, m: &super::capture::script::MapRelaxSpec) {
        if let Some((path, _)) = self.compare_map() {
            if self.maps.ui.map.as_deref() != Some(path.as_path()) {
                self.maps.ui = MapRelaxUi::for_map(&path);
            }
        }
        let f = &mut self.maps.ui;
        if let Some(r) = m.resolution {
            f.resolution = format!("{r}");
        }
        f.hand = m.hand.unwrap_or(f.hand);
        f.weight_scale = m.weight_scale.unwrap_or(f.weight_scale);
        f.noise = m.noise.unwrap_or(f.noise);
        if m.check.is_some() {
            f.check.clone_from(&m.check);
        }
    }

    /// Why Relax into map cannot start now, or `None` when it can.
    pub(super) fn map_relax_blocked(&self) -> Option<String> {
        if self.compare_map().is_none() {
            return Some("Open a density map to relax into.".into());
        }
        let Some(run) = self.compared_run() else {
            return Some("Show a relaxed run to relax it into the map.".into());
        };
        if let Some(m) = self.maps.runs.get(&run) {
            return Some(format!(
                "Run #{run} is already relaxed into {}: show run #{} to relax again.",
                m.map_name(),
                m.source
            ));
        }
        if self.job.is_some() || self.maps.job.is_some() {
            return Some("Waiting for the relax running to finish.".into());
        }
        if self.export_parts().is_none() {
            return Some(format!("Restoring run #{run}'s model from its record..."));
        }
        self.maps.ui.resolution().err()
    }

    /// Start relaxing the run on screen into the map open in Compare, with the form's settings.
    pub(super) fn start_map_relax(&mut self) {
        if let Some(id) = self.compared_run() {
            if !self.maps.runs.contains_key(&id) {
                self.prepare_exports();
            }
        }
        if let Some(why) = self.map_relax_blocked() {
            self.status = format!("Not relaxed into the map: {why}");
            return;
        }
        let (Some((map, reference)), Some(source), Some(run)) =
            (self.compare_map(), self.compared_run(), self.export_parts())
        else {
            return;
        };
        let src = Source {
            files: run.files.clone(),
            case: Box::new(run.case.clone()),
            flags: run.flags.clone(),
            pos: run.pos.clone(),
            report: run.report.clone(),
        };
        let resolution = match self.maps.ui.resolution() {
            Ok(r) => r,
            Err(e) => {
                self.status = format!("Not relaxed into the map: {e}");
                return;
            }
        };
        let (opts, check) = (self.maps.ui.options(), self.maps.ui.check.clone());
        let cancel = Arc::new(AtomicBool::new(false));
        let progress = Arc::new(Mutex::new((None, "starting".to_string())));
        let mut obs = MapObserver { cancel: Arc::clone(&cancel), progress: Arc::clone(&progress) };
        let (tx, rx) = std::sync::mpsc::channel();
        let at = map.clone();
        std::thread::spawn(move || {
            let r = run_job(src, &at, resolution, check.as_deref(), &opts, &mut obs)
                .map_err(|e| format!("{e:#}"));
            let _ = tx.send(r);
        });
        self.status = format!("relaxing run #{source} into {}...", file_label(&map));
        self.load_error = None;
        self.maps.job =
            Some(MapJob { source, map, reference, cancel, progress, rx, started: Instant::now() });
    }

    /// Once per frame: a relax into a map finished, or a fitted PDB written.
    pub(super) fn poll_map_relax(&mut self) {
        if let Some((id, rx)) = &self.maps.pdb {
            let id = *id;
            let got = match rx.try_recv() {
                Err(TryRecvError::Empty) => None,
                Ok(r) => Some(r),
                Err(TryRecvError::Disconnected) => Some(Err("the export stopped".into())),
            };
            if let Some(r) = got {
                self.maps.pdb = None;
                match r {
                    Ok((lines, e)) => {
                        self.status = format!("run #{id}: {}", one_line(&lines));
                        if let Some(e) = e {
                            self.last_export = Some(e);
                        }
                    }
                    Err(e) => {
                        self.load_error = Some(e);
                        self.status = format!("run #{id}: the fitted PDB was not written");
                    }
                }
            }
        }
        let Some(job) = &self.maps.job else { return };
        let got = match job.rx.try_recv() {
            Err(TryRecvError::Empty) => {
                if let Ok(g) = job.progress.lock() {
                    self.status = match g.0 {
                        Some((n, e, gi)) => format!(
                            "relaxing run #{} into the map: iteration {n}, energy {e:.3}, |g| \
                             {gi:.2e}",
                            job.source
                        ),
                        None => format!("relaxing run #{} into the map: {}", job.source, g.1),
                    };
                }
                return;
            }
            Ok(r) => r,
            Err(TryRecvError::Disconnected) => Err("the relax into the map stopped".into()),
        };
        let job = self.maps.job.take().expect("checked above");
        let cancelled = job.cancel.load(Ordering::Relaxed);
        match got {
            Ok(done) => self.adopt_map_run(job, *done),
            Err(_) if cancelled => {
                self.status = "Relax into map canceled; no result is kept.".into();
            }
            Err(e) => {
                self.load_error = Some(format!("Not relaxed into the map: {e}"));
                self.status = "relax into the map failed".into();
            }
        }
    }

    /// A finished relax into a map becomes a run of the session, on screen.
    fn adopt_map_run(&mut self, job: MapJob, d: MapDone) {
        let name = file_label(&job.map);
        let design =
            self.history.get(job.source).map_or_else(|| d.files.name.clone(), |e| e.design.clone());
        let entry = history::Entry {
            id: 0,
            design,
            arm: format!("relaxed into {name} from run #{}", job.source),
            adopted: false,
            flags: d.flags.clone(),
            pos: d.pos.clone(),
            pos_built: d.pos_built,
            report: d.report.clone(),
            energy: d.energy,
            build_s: 0.0,
            solve_s: d.solve_s,
        };
        let id = self.history.push(entry, self.showing);
        let (before, after) = d.record.fit_ang;
        self.maps.runs.insert(
            id,
            MapRun {
                source: job.source,
                map: job.map,
                reference: job.reference,
                files: d.files,
                case: d.case,
                flags: d.flags,
                pos: d.pos,
                report: d.report,
                placement: d.placement,
                record: d.record,
                lines: d.lines,
            },
        );
        self.show_map_run(id);
        self.status = format!(
            "run #{id}: run #{} relaxed into {name} in {:.0} s: mean site distance {before:.2} \
             -> {after:.2} A",
            self.maps.runs[&id].source,
            job.started.elapsed().as_secs_f64()
        );
    }

    /// Show map run `id`: drawn on its source's case, measured against the map where the relax
    /// placed it.
    pub(super) fn show_map_run(&mut self, id: usize) {
        let Some(e) = self.history.get(id).cloned() else { return };
        let Some(m) = self.maps.runs.get_mut(&id) else { return };
        let eg = m.case.model.energy_gradient_full(&m.pos, true, false);
        let per_vertex = eg.per_vertex.clone().unwrap_or_default();
        let scene = rnatwine_run::scene::build_scene(
            &e.design,
            &m.case,
            &m.pos,
            &m.report,
            eg.energy,
            &per_vertex,
            &[],
        );
        let copies = m.case.assembly.as_ref().map_or(1, |a| a.copies);
        if self.loaded.as_ref().is_none_or(|l| l.scene.n_nt != scene.n_nt) {
            self.camera = rnatwine_run::camera::Camera::framing(&scene.bounds, 42_f32.to_radians());
        }
        self.showing_start = false;
        self.shown =
            Some(Shown::Relaxed { run: e.id, copies, settings: None, quick: e.flags.quick_start });
        self.loaded = Some(Loaded { scene, build_s: e.build_s, solve_s: e.solve_s });
        self.showing = Some(id);
        self.selection = None;
        self.status = format!("showing run #{id}: {}", e.arm);
        self.draw_state.mark_dirty();
        self.atoms.clear();
        if self.representation == Representation::Atomistic {
            self.representation = Representation::Coarse;
            self.status.push_str("  (coarse view: choose Full atom to build this run's atoms)");
        }
    }

    /// The map run on screen's design, case, flags and fitted coordinates (the model's frame):
    /// what the full-atom view builds while it is on screen.
    pub(super) fn map_atoms_source(
        &self,
    ) -> Option<(&DesignFiles, &RelaxationCase, &Flags, &Positions)> {
        let m = self.maps.runs.get(&self.map_run_on_screen()?)?;
        Some((&m.files, &*m.case, &m.flags, &m.pos))
    }

    /// The placement a map run on screen keeps, when the reference is the map it was relaxed
    /// into: Compare measures it there rather than fitting it again.
    pub(super) fn map_placement_for(
        &self,
        run: usize,
        reference: Option<&Path>,
    ) -> Option<MapPlacement> {
        let m = self.maps.runs.get(&run)?;
        (Some(m.map.as_path()) == reference).then(|| m.placement.clone())
    }

    /// Write map run `id`'s fitted `.dat` (its `.top` beside) in the map's frame, now.
    pub(super) fn write_map_dat(&mut self, id: usize, path: &Path) -> Result<(), String> {
        let m = self.maps.runs.get(&id).ok_or_else(|| format!("run #{id} is not a map run"))?;
        let experiment::Reference::Map(map) = &*m.reference else {
            return Err("the map is not a map".into());
        };
        let w = maprelax::write_fitted(m.parts(), &m.pos, map, &m.record, Some(path), None)
            .map_err(|e| format!("{e:#}"))?;
        self.status = format!("run #{id}: {}", one_line(&w.lines));
        Ok(())
    }

    /// Write map run `id`'s fitted full-atom PDB (or mmCIF) in the map's frame, on a worker.
    pub(super) fn start_map_pdb(&mut self, id: usize, path: PathBuf) {
        let Some(m) = self.maps.runs.get(&id) else { return };
        if self.maps.pdb.is_some() {
            return;
        }
        let (files, case, flags) = (m.files.clone(), m.case.clone(), m.flags.clone());
        let (pos, report, record) = (m.pos.clone(), m.report.clone(), m.record.clone());
        let reference = Arc::clone(&m.reference);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let experiment::Reference::Map(map) = &*reference else { return };
            let run =
                RunParts { files: &files, case: &case, pos: &pos, flags: &flags, report: &report };
            let r = maprelax::write_fitted(run, &pos, map, &record, None, Some(&path))
                .map(|w| (w.lines, w.pdb))
                .map_err(|e| format!("{e:#}"));
            let _ = tx.send(r);
        });
        self.maps.pdb = Some((id, rx));
        self.status = format!("run #{id}: writing its fitted full-atom structure...");
    }

    /// Write the map run on screen's fitted `.dat` and PDB into `dir`, as
    /// `<design>_run<id>.fitted.dat` and `.pdb`: the PDB on a worker. For a script.
    pub(super) fn map_export_to(&mut self, dir: &Path) -> Result<(PathBuf, PathBuf), String> {
        let id = self.map_run_on_screen().ok_or("no run relaxed into a map on screen")?;
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        let name = self.maps.runs[&id].files.name.clone();
        let dat = dir.join(format!("{name}_run{id}.fitted.dat"));
        let pdb = dir.join(format!("{name}_run{id}.fitted.pdb"));
        self.write_map_dat(id, &dat)?;
        self.start_map_pdb(id, pdb.clone());
        Ok((dat, pdb))
    }

    /// Export's structures of a map run: the fitted `.dat` and PDB, in the map's frame.
    pub(super) fn map_structures(&mut self, ui: &mut egui::Ui, id: usize) {
        let pal = theme::of(ui);
        let Some(m) = self.maps.runs.get(&id) else { return };
        let name = m.files.name.clone();
        ui.label(
            RichText::new(format!(
                "Run #{} relaxed into {}. Its structures are written in {}.",
                m.source,
                m.map_name(),
                m.record.frame.describe()
            ))
            .small()
            .color(pal.text_dim),
        );
        let mut dat_to = None;
        if ui
            .button("Write fitted .dat")
            .on_hover_text("The oxDNA configuration in the map's frame, its .top beside.")
            .clicked()
        {
            dat_to = rfd::FileDialog::new()
                .add_filter("oxDNA configuration", &["dat"])
                .set_file_name(format!("{name}_run{id}.fitted.dat"))
                .save_file();
        }
        let pdb = ui
            .add_enabled(self.maps.pdb.is_none(), egui::Button::new("Export fitted PDB"))
            .on_hover_text(
                "The full-atom structure in the map's frame, as .pdb or mmCIF (.cif), its REMARK \
                 records naming the map, resolution, hand, frame, weight, contour and fit.",
            )
            .clicked();
        let mut pdb_to = None;
        if pdb {
            pdb_to = rfd::FileDialog::new()
                .add_filter("PDB", &["pdb"])
                .add_filter("mmCIF", &["cif"])
                .set_file_name(format!("{name}_run{id}.fitted.pdb"))
                .save_file();
        }
        if self.maps.pdb.is_some() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(format!("Writing run #{id}'s fitted full-atom structure..."));
            });
        }
        if let Some(p) = dat_to {
            if let Err(e) = self.write_map_dat(id, &p) {
                self.load_error = Some(e);
            }
        }
        if let Some(p) = pdb_to {
            self.start_map_pdb(id, p);
        }
    }

    /// Compare's Relax into map: the form, the action, and the block of the map run on screen.
    pub(super) fn map_relax_panel(&mut self, ui: &mut egui::Ui) {
        let Some((path, _)) = self.compare_map() else { return };
        if self.maps.ui.map.as_deref() != Some(path.as_path()) {
            self.maps.ui = MapRelaxUi::for_map(&path);
        }
        let pal = theme::of(ui);
        ui.add_space(8.0);
        theme::section(ui, "Relax into map");
        ui.label(
            RichText::new(
                "Relaxes the run on screen into this map, as rnatwine relax --map does: the map \
                 becomes a term of the energy, its weight measured on the map. The result is a new \
                 run, measured where the relax placed it; Export writes its structures in the \
                 map's frame.",
            )
            .small()
            .color(pal.text_dim),
        );
        if let Some(id) = self.map_run_on_screen() {
            let m = &self.maps.runs[&id];
            ui.add_space(4.0);
            ui.label(
                RichText::new(format!(
                    "Run #{id}: run #{} relaxed into {}",
                    m.source,
                    m.map_name()
                ))
                .strong()
                .color(pal.accent_text),
            );
            let lines = m.lines.clone();
            for l in &lines {
                ui.add(egui::Label::new(RichText::new(l.trim()).small()).wrap());
            }
            if ui.button("Copy").clicked() {
                ui.ctx().copy_text(lines.join("\n"));
            }
            ui.add_space(4.0);
        }
        let mut form = self.maps.ui.clone();
        egui::Grid::new("map_relax_form").num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
            ui.label("Resolution (\u{c5})");
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut form.resolution).desired_width(56.0));
                let note = match (&form.found, form.resolution()) {
                    (_, Err(_)) if form.resolution.trim().is_empty() => {
                        RichText::new("required: the map states none").color(theme::warn(ui))
                    }
                    (_, Err(e)) => RichText::new(e).color(theme::alert(ui)),
                    (_, Ok((None, from))) => {
                        RichText::new(format!("from {from}")).color(pal.text_dim)
                    }
                    (Some((v, from)), Ok(_)) => {
                        RichText::new(format!("entered ({from} states {v})")).color(pal.text_dim)
                    }
                    (None, Ok(_)) => RichText::new("entered").color(pal.text_dim),
                };
                ui.label(note.small());
            });
            ui.end_row();
            ui.label("Hand");
            egui::ComboBox::from_id_salt("map_relax_hand")
                .selected_text(match form.hand {
                    Hand::Auto => "auto",
                    Hand::AsRead => "as read",
                    Hand::Mirror => "mirror",
                })
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut form.hand, Hand::Auto, "auto")
                        .on_hover_text("The map's mirror image when it fits clearly better.");
                    ui.selectable_value(&mut form.hand, Hand::AsRead, "as read");
                    ui.selectable_value(&mut form.hand, Hand::Mirror, "mirror");
                });
            ui.end_row();
            ui.label("Weight scale");
            ui.add(
                egui::DragValue::new(&mut form.weight_scale)
                    .speed(0.01)
                    .range(0.01..=100.0)
                    .max_decimals(3),
            )
            .on_hover_text("Multiplies the weight measured on the map; 1 is the measured weight.");
            ui.end_row();
            ui.label("Noise");
            ui.horizontal(|ui| {
                ui.radio_value(&mut form.noise, NoiseFrom::Residual, "residual").on_hover_text(
                    "What the placed model leaves of the map within its reach: noise and model \
                     error together (the default).",
                );
                ui.radio_value(&mut form.noise, NoiseFrom::Solvent, "solvent").on_hover_text(
                    "Every voxel beyond the model's reach: noise alone, a stronger weight.",
                );
            });
            ui.end_row();
            ui.label("Check map");
            ui.horizontal(|ui| {
                let shown = form.check.as_deref().map_or_else(|| "none".to_string(), file_label);
                ui.label(RichText::new(shown).small());
                if ui
                    .small_button("Choose...")
                    .on_hover_text(
                        "A second map in this one's frame, typically the other half map: the fit \
                         to it before and after. The relax never reads it.",
                    )
                    .clicked()
                {
                    if let Some(p) = rfd::FileDialog::new()
                        .add_filter("Density map (MRC, CCP4)", &["mrc", "map", "ccp4", "mrcs"])
                        .pick_file()
                    {
                        form.check = Some(p);
                    }
                }
                if form.check.is_some() && ui.small_button("\u{d7}").clicked() {
                    form.check = None;
                }
            });
            ui.end_row();
        });
        self.maps.ui = form;
        ui.add_space(4.0);
        if let Some(j) = &self.maps.job {
            let (it, what) = match j.progress.lock() {
                Ok(g) => (g.0, g.1.clone()),
                Err(_) => (None, String::new()),
            };
            let line = match it {
                Some((n, e, g)) => {
                    format!("iteration {n}, energy {e:.3} pN nm, |g| {g:.2e} pN")
                }
                None => what,
            };
            let mut cancel = false;
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(format!("Relaxing run #{} into the map: {line}", j.source));
                cancel = ui.button("Cancel").clicked();
            });
            if cancel {
                j.cancel.store(true, Ordering::Relaxed);
            }
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(200));
            return;
        }
        let blocked = self.map_relax_blocked();
        let go = ui
            .add_enabled(blocked.is_none(), egui::Button::new("Relax into map"))
            .on_hover_text("Relax the run on screen into this map, on a worker.")
            .on_disabled_hover_text(blocked.clone().unwrap_or_default())
            .clicked();
        if let Some(why) = blocked {
            if self.compared_run().is_some_and(|r| !self.maps.runs.contains_key(&r)) {
                self.prepare_exports();
            }
            ui.label(RichText::new(why).small().color(pal.text_dim));
        }
        if go {
            self.start_map_relax();
        }
    }
}

#[cfg(test)]
#[path = "../tests/app_maprelax.rs"]
mod tests;
