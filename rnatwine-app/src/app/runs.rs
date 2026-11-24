//! This session's runs and opening files: Export's list of runs, each saved as it was solved,
//! the structures of the run on screen, and Open's one button that reads what a file is.
//!
//! Each run's run file is taken as it finishes. The latest run's case is in memory; an earlier
//! run solved under another model, and a run file opened, are restored on a worker: the case built
//! as a score builds it and measured at the run's coordinates ([`opening::restore`]), not solved
//! again. An earlier run's exports always use its own case, never the latest run's.
//!
//! Long-form notes: docs/app.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, TryRecvError};

use egui::RichText;
use rnatwine_core::geom::Positions;
use rnatwine_run::open::{self as opening, Opens};
use rnatwine_run::runfile::RunFile;
use rnatwine_run::scene::build_scene;
use rnatwine_run::session::{self, DesignFiles, ExportSummary, RunParts, Solved};
use rnatwine_run::shown::Shown;

use super::{
    geometry_word, short, AtomisticIntent, Loaded, Representation, RnatwineApp, SAVE_KEYS,
};
use crate::theme;

/// Each run's run file, by history id, taken as the run finished.
#[derive(Debug, Default)]
pub(crate) struct RunRecords {
    by_id: BTreeMap<usize, RunFile>,
}

impl RunRecords {
    pub(crate) fn capture(&mut self, id: usize, run: RunFile) {
        self.by_id.insert(id, run);
    }

    pub(crate) fn get(&self, id: usize) -> Option<&RunFile> {
        self.by_id.get(&id)
    }

    /// Keep the runs `live` names (the history's ids): a run dropped from the history, or
    /// cleared with its design, takes its record with it.
    pub(crate) fn prune(&mut self, live: &[usize]) {
        self.by_id.retain(|id, _| live.contains(id));
    }

    #[cfg(test)]
    pub(crate) fn ids(&self) -> Vec<usize> {
        self.by_id.keys().copied().collect()
    }
}

/// An earlier run restored on its own case, its report the one its solve made.
pub(crate) struct RunCase {
    solved: Solved,
    /// The coordinates it started from, as its run recorded them.
    pos_built: Positions,
    /// Its energy at its coordinates on the restored case, and as its run recorded it.
    energy: (f64, f64),
}

/// An earlier run's case: being restored, restored, or why not.
pub(crate) enum CaseJob {
    Building(Receiver<Result<Box<RunCase>, String>>),
    Ready(Box<RunCase>),
    Failed(String),
}

/// A run file being opened: where, what it holds, and its restored run once that lands.
struct Reopening {
    path: PathBuf,
    run: RunFile,
    rx: Receiver<Result<Box<Solved>, String>>,
    got: Option<Box<Solved>>,
}

/// What the worker writing an earlier run's PDB reports.
enum PdbNews {
    Written(Result<Box<ExportSummary>, String>),
    /// The B-factor column's line, once the run's flexibility is known.
    Bfactor(String),
}

/// An earlier run's full-atom PDB being written.
struct PdbJob {
    id: usize,
    rx: Receiver<PdbNews>,
}

/// The runs' state beyond the history.
#[derive(Default)]
pub(crate) struct RunsState {
    pub(crate) records: RunRecords,
    reopening: Option<Reopening>,
    /// The run file a restored run being adopted came from.
    adopting: Option<(PathBuf, RunFile)>,
    /// The run whose case is restored, and the restore.
    pub(crate) case: Option<(usize, CaseJob)>,
    /// The run to show once its case is restored.
    view_when_ready: Option<usize>,
    pdb: Option<PdbJob>,
}

impl RunsState {
    /// Whether a restore or a PDB is being made.
    pub(crate) fn busy(&self) -> bool {
        matches!(self.case, Some((_, CaseJob::Building(_))))
            || self.pdb.is_some()
            || self.reopening.is_some()
    }
}

impl RnatwineApp {
    /// The run the view draws, relaxed or at its start; `None` for a drawing or a live relax.
    pub(super) fn run_on_screen(&self) -> Option<usize> {
        match &self.shown {
            Some(Shown::Relaxed { run, .. } | Shown::RelaxStart { run, .. }) => Some(*run),
            _ => None,
        }
    }

    /// Whether run `id` is the latest solve, whose case is in memory.
    fn is_latest(&self, id: usize) -> bool {
        self.solved.is_some() && self.solved_run == Some(id)
    }

    /// After a finished solve is adopted as run `id`: its run file is kept. A run restored from
    /// a run file keeps that file as its record, counts as saved, and says how its energy
    /// under this version compares with the one saved.
    pub(super) fn runs_adopted(&mut self, id: usize, s: &Solved) {
        let Some((path, run)) = self.runs.adopting.take() else {
            self.runs.records.capture(id, s.to_runfile(self.reference.clone()));
            self.prune_records();
            return;
        };
        let (now, then) = (s.report.energy_final, run.summary.energy);
        let energy = if (now - then).abs() <= 1e-9 * then.abs().max(1.0) {
            format!("E {now:.6}, as saved")
        } else {
            format!("E scored {now:.6} under this version (saved {then:.6})")
        };
        self.status = format!(
            "{}: {} opened as run #{id}: {energy}; {}",
            s.files.name,
            super::file_label(&path),
            run.summary.termination_label()
        );
        // The file itself: the restore records no ramp or schedule, which a save would drop.
        self.runs.records.capture(id, run);
        self.prune_records();
        self.saved_runs.insert(id);
    }

    /// Drop the records and the restored case of runs the history no longer holds.
    /// History ids are not reused within a session, so a record never passes to another run.
    fn prune_records(&mut self) {
        let live: Vec<usize> = self.history.entries().iter().map(|e| e.id).collect();
        self.runs.records.prune(&live);
        self.maps.runs.retain(|id, _| live.contains(id));
        if self.runs.case.as_ref().is_some_and(|(id, _)| !live.contains(id)) {
            self.runs.case = None;
        }
    }

    /// Once per frame: a run file being restored, an earlier run's case, and its PDB.
    pub(super) fn poll_runs(&mut self) {
        self.prune_records();
        self.poll_reopen();
        let built = match &self.runs.case {
            Some((id, CaseJob::Building(rx))) => match rx.try_recv() {
                Ok(Ok(c)) => Some((*id, CaseJob::Ready(c))),
                Ok(Err(e)) => Some((*id, CaseJob::Failed(e))),
                Err(TryRecvError::Empty) => None,
                Err(TryRecvError::Disconnected) => {
                    Some((*id, CaseJob::Failed("the restore stopped without a result".into())))
                }
            },
            _ => None,
        };
        if let Some((id, c)) = built {
            let failed = match &c {
                CaseJob::Failed(e) => Some(e.clone()),
                _ => None,
            };
            self.runs.case = Some((id, c));
            if self.runs.view_when_ready == Some(id) {
                self.runs.view_when_ready = None;
                match failed {
                    None => self.show_run_restored(id),
                    Some(e) => self.load_error = Some(format!("run #{id} not shown: {e}")),
                }
            }
        }
        let Some(job) = &self.runs.pdb else { return };
        let (id, mut news, mut ended) = (job.id, Vec::new(), false);
        loop {
            match job.rx.try_recv() {
                Ok(n) => news.push(n),
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => {
                    ended = true;
                    break;
                }
            }
        }
        for n in news {
            match n {
                PdbNews::Written(Ok(e)) => {
                    self.status = format!("run #{id}: {}", e.line());
                    self.last_export = Some(*e);
                }
                PdbNews::Written(Err(e)) => {
                    self.load_error = Some(e);
                    self.status = format!("run #{id}: the full-atom structure was not written");
                }
                PdbNews::Bfactor(line) => self.status.push_str(&format!(". {line}")),
            }
        }
        if ended {
            self.runs.pdb = None;
        }
    }

    // ── the list of runs ────────────────────────────────────────────────

    /// Every run of this session: its number, energy and how it ended, whether it is saved and
    /// on screen, with View and Save; then Save all unsaved.
    pub(super) fn runs_list(&mut self, ui: &mut egui::Ui) {
        theme::section(ui, "Runs");
        if self.history.is_empty() {
            ui.label("No runs yet. Relax the design to make one.");
            return;
        }
        let pal = theme::of(ui);
        if self.history.evicted > 0 {
            let line = format!(
                "The latest {} runs are kept; {} earlier one(s) were dropped.",
                rnatwine_run::history::CAPACITY,
                self.history.evicted
            );
            ui.label(RichText::new(line).small().color(pal.text_dim));
        }
        let here = self.run_on_screen();
        let (mut view, mut save) = (None, None);
        for e in self.history.entries() {
            let on_screen = here == Some(e.id);
            let recorded = self.runs.records.get(e.id).is_some();
            let in_map = self.maps.runs.contains_key(&e.id);
            ui.horizontal_wrapped(|ui| {
                let tag = RichText::new(format!("#{}", e.id)).monospace();
                ui.label(if on_screen { tag.strong() } else { tag });
                let r = &e.report;
                let gap = r.kl.iter().map(|k| k.gap_ang).fold(0.0, f64::max);
                let twist = r.kl.iter().map(|k| k.twist_error_deg).fold(0.0, f64::max);
                ui.label(RichText::new(format!("E {:.4}", e.energy)).monospace()).on_hover_text(
                    format!(
                        "{} hard clash(es); kissing loops formed {}/{}, largest gap {gap:.2} \
                         \u{c5}, largest twist error {twist:.1} deg",
                        r.n_clashes_045,
                        r.kl_formed_n(),
                        r.kl_total()
                    ),
                );
                let ended = matches!(
                    r.termination,
                    rnatwine_core::model::Termination::Converged
                        | rnatwine_core::model::Termination::NewtonConverged
                ) && !r.stalled;
                let colour = if ended { ui.visuals().text_color() } else { theme::warn(ui) };
                ui.colored_label(colour, r.termination_label());
                if on_screen {
                    ui.label(RichText::new("on screen").strong().color(pal.accent_text));
                } else if ui
                    .button("View")
                    .on_hover_text("Show this run; the structures below are then its own.")
                    .clicked()
                {
                    view = Some(e.id);
                }
                let hint = if on_screen {
                    format!("Write this run to a run file. Also {SAVE_KEYS}.")
                } else {
                    "Write this run to a run file.".to_string()
                };
                let not_recorded = if in_map {
                    "A run file does not store the relax into a map: Export > Structures writes \
                     its fitted .dat and PDB, in the map's frame."
                } else {
                    "No run file was recorded for this run."
                };
                if ui
                    .add_enabled(recorded, egui::Button::new("Save..."))
                    .on_hover_text(hint)
                    .on_disabled_hover_text(not_recorded)
                    .clicked()
                {
                    save = Some(e.id);
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.add_space(6.0);
                if in_map {
                    ui.label(RichText::new(&e.arm).small().color(pal.accent_text));
                    ui.label(
                        RichText::new("not stored in a run file: export its structures")
                            .small()
                            .color(pal.text_dim),
                    );
                    return;
                }
                if e.adopted {
                    ui.label(RichText::new("standard parameters").small().color(pal.text_dim));
                } else {
                    let arm = RichText::new(short(&e.arm, 44)).small().color(theme::warn(ui));
                    ui.label(arm).on_hover_text(&e.arm);
                }
                if self.saved_runs.contains(&e.id) {
                    ui.label(RichText::new("saved").small().color(pal.text_dim));
                } else {
                    ui.label(RichText::new("not saved").small().color(pal.gold_text));
                }
            });
            ui.add_space(3.0);
        }
        let n = self.unsaved();
        let all = ui
            .add_enabled(n > 0, egui::Button::new(format!("Save all unsaved ({n})...")))
            .on_hover_text(
                "Write each unsaved run to a folder as <design>_run<number>.rtrun. A file already \
                 there is kept, and the run is written beside it under a new name.",
            )
            .clicked();
        if let Some(id) = view {
            self.show_run(id);
        }
        if let Some(id) = save {
            self.save_run_as(id);
        }
        if all {
            self.save_all_dialog();
        }
    }

    /// Ask where to write run `id`, and write it.
    pub(super) fn save_run_as(&mut self, id: usize) {
        let Some(r) = self.runs.records.get(id) else { return };
        let mut dlg = rfd::FileDialog::new()
            .add_filter("RNAtwine run", &["rtrun"])
            .set_file_name(opening::run_file_name(&r.design, id));
        if let Some(d) = r.dat.parent().filter(|d| d.is_dir()) {
            dlg = dlg.set_directory(d);
        }
        let Some(p) = dlg.save_file() else { return };
        match self.save_run_to(id, &p) {
            Ok(()) => self.status = format!("run #{id} saved to {}", p.display()),
            Err(e) => self.load_error = Some(e),
        }
    }

    /// Write run `id`'s run file to `path`; the run then counts as saved.
    ///
    /// # Errors
    /// When the run has no record, or the file cannot be written.
    pub(super) fn save_run_to(&mut self, id: usize, path: &Path) -> Result<(), String> {
        let r = self.runs.records.get(id).ok_or_else(|| format!("run #{id} has no run file"))?;
        r.save(path).map_err(|e| format!("run #{id} not saved: {e:#}"))?;
        self.saved_runs.insert(id);
        Ok(())
    }

    /// Ask for a folder, and write every unsaved run into it.
    fn save_all_dialog(&mut self) {
        let mut dlg = rfd::FileDialog::new().set_title("Save the unsaved runs into");
        if let Some(d) = self.files.as_ref().and_then(|f| f.dat.parent()).filter(|d| d.is_dir()) {
            dlg = dlg.set_directory(d);
        }
        let Some(dir) = dlg.pick_folder() else { return };
        let (written, renamed, failed) = self.save_all_to(&dir);
        self.status = format!("{} run(s) saved to {}", written.len(), dir.display());
        if !renamed.is_empty() {
            self.status.push_str(&format!(
                "; written beside a file already there: {}",
                renamed.join(", ")
            ));
        }
        if !failed.is_empty() {
            self.load_error = Some(failed.join("\n"));
        }
    }

    /// Write every unsaved run into `dir`, each as its [`opening::run_file_name`], or beside a
    /// file of that name under [`opening::unused_path`]'s. The runs written and their paths;
    /// the names taken instead of a file already there; the failures.
    pub(super) fn save_all_to(
        &mut self,
        dir: &Path,
    ) -> (Vec<(usize, PathBuf)>, Vec<String>, Vec<String>) {
        let ids: Vec<usize> = self
            .history
            .entries()
            .iter()
            .map(|e| e.id)
            .filter(|id| !self.saved_runs.contains(id) && !self.maps.runs.contains_key(id))
            .collect();
        let (mut written, mut renamed, mut failed) = (Vec::new(), Vec::new(), Vec::new());
        for id in ids {
            let Some(name) =
                self.runs.records.get(id).map(|r| opening::run_file_name(&r.design, id))
            else {
                failed.push(format!("run #{id} has no run file"));
                continue;
            };
            // Checked after the last file was written, so two runs never take one name.
            let path = opening::unused_path(dir, &name, Path::exists);
            match self.save_run_to(id, &path) {
                Ok(()) => {
                    if path.file_name() != Some(std::ffi::OsStr::new(&name)) {
                        renamed.push(super::file_label(&path));
                    }
                    written.push((id, path));
                }
                Err(e) => failed.push(e),
            }
        }
        (written, renamed, failed)
    }

    // ── the structures of the run on screen ────────────────────────────

    /// What an export of the run on screen reads: the latest solve's, or an earlier run's on its
    /// restored case once that is restored.
    pub(super) fn export_parts(&self) -> Option<RunParts<'_>> {
        let id = self.run_on_screen()?;
        if self.is_latest(id) {
            return self.solved.as_ref().map(|s| s.parts());
        }
        match &self.runs.case {
            Some((k, CaseJob::Ready(c))) if *k == id => Some(c.solved.parts()),
            _ => None,
        }
    }

    /// Start restoring the case of the run on screen when it is an earlier run without one.
    pub(super) fn prepare_exports(&mut self) {
        if let Some(id) = self.run_on_screen().filter(|id| !self.is_latest(*id)) {
            self.restore_case(id);
        }
    }

    /// Start restoring run `id`'s case on a worker, unless it is restored or being restored.
    fn restore_case(&mut self, id: usize) {
        if self.runs.case.as_ref().is_some_and(|(k, _)| *k == id) {
            return;
        }
        let (Some(run), Some(entry)) = (self.runs.records.get(id), self.history.get(id)) else {
            self.runs.case = Some((id, CaseJob::Failed(format!("run #{id} has no run file"))));
            return;
        };
        let (run, report, recorded) = (run.clone(), entry.report.clone(), entry.energy);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let r = opening::restore(&run).map_err(|e| format!("{e:#}")).map(|mut solved| {
                let scored = solved.energy;
                // The report its solve made, termination and all, measured on the same case.
                solved.report = report;
                Box::new(RunCase { solved, pos_built: run.pos_built, energy: (scored, recorded) })
            });
            // A closed channel: another run was put on screen meanwhile.
            let _ = tx.send(r);
        });
        self.runs.case = Some((id, CaseJob::Building(rx)));
    }

    /// Whether run `id` shares the latest run's case ([`opening::shares_case`]), so it may be
    /// measured and drawn on it.
    pub(super) fn shares_latest_case(&self, id: usize) -> bool {
        let (Some(_), Some(latest)) = (&self.solved, self.solved_run) else { return false };
        if latest == id {
            return true;
        }
        match (self.runs.records.get(id), self.runs.records.get(latest)) {
            (Some(a), Some(b)) => opening::shares_case(a, b),
            _ => false,
        }
    }

    /// Show run `id`, solved under another model than the latest run's, on its own restored
    /// case; when that is not restored yet, restore it and show the run when it lands.
    pub(super) fn show_run_restored(&mut self, id: usize) {
        let Some(e) = self.history.get(id).cloned() else { return };
        let Some((_, CaseJob::Ready(c))) = self.runs.case.as_ref().filter(|(k, _)| *k == id) else {
            if !matches!(&self.runs.case, Some((k, CaseJob::Building(_))) if *k == id) {
                self.runs.case = None;
                self.restore_case(id);
            }
            self.runs.view_when_ready = Some(id);
            self.status = format!("run #{id}: restoring its own model to show it...");
            return;
        };
        let s = &c.solved;
        let scene =
            build_scene(&e.design, &s.case, &e.pos, &e.report, s.energy, &s.per_vertex, &[]);
        let copies = s.case.assembly.as_ref().map_or(1, |a| a.copies);
        // Another assembly is another size, which the camera framed for the last one would cut.
        if self.loaded.as_ref().is_none_or(|l| l.scene.n_nt != scene.n_nt) {
            self.camera = rnatwine_run::camera::Camera::framing(&scene.bounds, 42_f32.to_radians());
        }
        self.status = format!("showing run #{}: {}, on its own model", e.id, e.arm);
        self.showing_start = false;
        self.shown =
            Some(Shown::Relaxed { run: e.id, copies, settings: None, quick: e.flags.quick_start });
        self.loaded = Some(Loaded { scene, build_s: e.build_s, solve_s: e.solve_s });
        self.showing = Some(id);
        self.selection = None;
        self.draw_state.mark_dirty();
        self.atoms.clear();
        if self.representation == Representation::Atomistic {
            self.representation = Representation::Coarse;
            self.status.push_str("  (coarse view: full atoms are built for the latest relax)");
        }
    }

    /// The structures of the run on screen: relaxed .dat, relaxed pyFuRNAce .json, full-atom
    /// PDB, and the last PDB's four numbers.
    pub(super) fn structures(&mut self, ui: &mut egui::Ui) {
        let Some(id) = self.run_on_screen() else {
            theme::section(ui, "Structures");
            ui.label(if self.history.is_empty() {
                "Relax the design to write its structures."
            } else {
                "The drawing is on screen. View a run to write its structures."
            });
            return;
        };
        let latest = self.is_latest(id);
        theme::section(ui, format!("Structures of run #{id}"));
        if self.maps.runs.contains_key(&id) {
            self.map_structures(ui, id);
            self.export_numbers(ui);
            return;
        }
        if !latest {
            self.prepare_exports();
            match &self.runs.case {
                Some((_, CaseJob::Ready(c))) => {
                    let (now, then) = c.energy;
                    let same = (now - then).abs() <= 1e-9 * then.abs().max(1.0);
                    let line = format!(
                        "Its own model, restored from its record: E {now:.6} at its coordinates{}",
                        if same { String::new() } else { format!(", recorded {then:.6}") }
                    );
                    let pal = theme::of(ui);
                    let colour = if same { pal.text_dim } else { theme::warn(ui) };
                    ui.label(RichText::new(line).small().color(colour));
                }
                Some((_, CaseJob::Building(_))) => {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label(format!("Restoring run #{id}'s model from its record..."));
                    });
                    return;
                }
                Some((_, CaseJob::Failed(e))) => {
                    let e = e.clone();
                    ui.colored_label(theme::alert(ui), format!("Not restored: {e}"));
                    if ui.button("Try again").clicked() {
                        self.runs.case = None;
                    }
                    return;
                }
                None => return,
            }
        }
        let python = self.prefs.pyfurnace_python.clone();
        let geometry = self.atoms_geometry();
        // Out of `self` while `export_parts` borrows it; put back below.
        let mut json = std::mem::take(&mut self.relaxed_json_button);
        let (mut wrote, mut pdb_to) = (None, None);
        if let Some(run) = self.export_parts() {
            let name = run.files.name.clone();
            if ui.button("Write relaxed .dat").clicked() {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter("oxDNA configuration", &["dat"])
                    .set_file_name(format!("{name}_run{id}.relaxed.dat"))
                    .save_file()
                {
                    wrote = Some((session::write_relaxed_dat_of(run, &p), p));
                }
            }
            json.show_relaxed(ui, run, python.as_deref());
            ui.label(
                RichText::new(format!(
                    "Atoms of the {} structure, as chosen over the view.",
                    geometry_word(geometry)
                ))
                .small(),
            );
            let cached = latest && self.atoms.get(geometry).is_some();
            let export = ui
                .add_enabled(
                    self.runs.pdb.is_none(),
                    egui::Button::new(format!(
                        "Export full-atom PDB ({})",
                        geometry_word(geometry)
                    )),
                )
                .on_hover_text(if cached {
                    "Writes the full-atom structure already built for this run, as .pdb or as \
                     mmCIF (.cif), which an assembly too large for PDB's columns needs."
                } else {
                    "Builds the full-atom structure of this run and writes it, as .pdb or as \
                     mmCIF (.cif), which an assembly too large for PDB's columns needs."
                })
                .clicked();
            if export {
                // The name's extension picks the format; mmCIF is offered first when PDB's
                // chain, residue or atom fields would clamp or wrap on this structure.
                let fits =
                    rnatwine_pdb::write::pdb_holds(run.case.strands.n_nt(), run.case.strands.len());
                let (ext, first, second) = if fits {
                    ("pdb", ("PDB", "pdb"), ("mmCIF", "cif"))
                } else {
                    ("cif", ("mmCIF", "cif"), ("PDB", "pdb"))
                };
                pdb_to = rfd::FileDialog::new()
                    .add_filter(first.0, &[first.1])
                    .add_filter(second.0, &[second.1])
                    .set_file_name(match geometry {
                        session::Geometry::Built => format!("{name}_run{id}.initial.{ext}"),
                        session::Geometry::Relaxed => format!("{name}_run{id}.{ext}"),
                    })
                    .save_file();
            }
        }
        self.relaxed_json_button = json;
        if let Some(j) = &self.runs.pdb {
            let line = format!("Writing run #{}'s full-atom structure...", j.id);
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(line);
            });
        }
        match wrote {
            Some((Ok(top), p)) => {
                self.status = match top {
                    Some(t) => format!(
                        "run #{id}: relaxed .dat written to {}, its topology to {}",
                        p.display(),
                        t.display()
                    ),
                    None => format!("run #{id}: relaxed .dat written to {}", p.display()),
                };
            }
            Some((Err(e), _)) => self.load_error = Some(format!("{e:#}")),
            None => {}
        }
        if let Some(p) = pdb_to {
            if latest {
                self.start_atomistic(AtomisticIntent::Export(p));
            } else {
                self.start_run_pdb(id, p);
            }
        }
        self.export_numbers(ui);
    }

    /// Write an earlier run's full-atom PDB on a worker, on its restored case, from the
    /// geometry the view's switch chooses; then fill its B-factor column with the run's RMSF.
    pub(super) fn start_run_pdb(&mut self, id: usize, path: PathBuf) {
        let Some((_, CaseJob::Ready(c))) = self.runs.case.as_ref().filter(|(k, _)| *k == id) else {
            return;
        };
        let relaxed = self.atoms_geometry() == session::Geometry::Relaxed;
        let s = &c.solved;
        let pos = if relaxed { s.pos.clone() } else { c.pos_built.clone() };
        let (files, case, flags) = (s.files.clone(), s.case.clone(), s.flags.clone());
        let copies = case.assembly.as_ref().map_or(1, |a| a.copies);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let written = session::export_pdb(&files, &case, &pos, &flags, &path)
                .map(Box::new)
                .map_err(|e| format!("{e:#}"));
            let ok = written.is_ok();
            let _ = tx.send(PdbNews::Written(written));
            if !(ok && relaxed) {
                return;
            }
            let line = match session::flexibility(case.model, &pos, copies)
                .and_then(|f| Ok((session::set_pdb_rmsf_column(&path, &f.spread)?, f)))
            {
                Ok((marked, f)) => format!(
                    "B-factor column of {}: RMSF at 310 K, in \u{c5}; {marked} of {} nucleotides \
                     not determined ({:.2})",
                    super::file_label(&path),
                    f.spread.rmsf_nm.len(),
                    session::PDB_RMSF_SENTINEL_A
                ),
                Err(e) => format!("B-factor column left empty: {e:#}"),
            };
            let _ = tx.send(PdbNews::Bfactor(line));
        });
        self.runs.pdb = Some(PdbJob { id, rx });
        self.status = format!("run #{id}: building its full-atom structure...");
    }

    /// The last PDB's four numbers, together: a torn backbone has the same atom count as a
    /// correct structure.
    fn export_numbers(&self, ui: &mut egui::Ui) {
        let Some(e) = &self.last_export else { return };
        ui.separator();
        egui::Grid::new("export").striped(true).show(ui, |ui| {
            ui.label("atoms");
            ui.label(e.n_atoms.to_string());
            ui.end_row();
            ui.label("backbone in-tolerance");
            ui.label(
                RichText::new(format!("{:.4}", e.in_tolerance)).color(if e.in_tolerance < 0.90 {
                    theme::alert(ui)
                } else {
                    theme::good(ui)
                }),
            );
            ui.end_row();
            ui.label("median O3'-P (A)");
            ui.label(format!("{:.3}", e.median_o3p_ang));
            ui.end_row();
            ui.label("backbone defects");
            ui.label(e.n_defects.to_string());
            ui.end_row();
            ui.label("sequence");
            ui.label(&e.seq_source);
            ui.end_row();
        });
    }

    // ── opening ────────────────────────────────────────────────────────

    /// Ask for any file the app reads, and open it as what it is.
    pub(super) fn open_any_dialog(&mut self) {
        let all = opening::extensions();
        let mut dlg = rfd::FileDialog::new()
            .set_title("Open a design, a structure or a run")
            .add_filter("Every file RNAtwine reads", &all);
        for f in &opening::FORMATS {
            dlg = dlg.add_filter(f.what, f.extensions);
        }
        let start =
            self.prefs.last_folder.clone().filter(|p| p.is_dir()).or_else(|| self.library.clone());
        if let Some(d) = start {
            dlg = dlg.set_directory(d);
        }
        if let Some(p) = dlg.pick_file() {
            self.open_path(&p);
        }
    }

    /// Open `path` as what it is ([`opening::classify`]): a design, a pyFuRNAce design, a
    /// structure or configuration to import, or a saved run.
    pub(super) fn open_path(&mut self, path: &Path) {
        match opening::classify(path, Path::is_file) {
            Ok(Opens::Design(p)) => self.adopt(&p),
            Ok(Opens::Pyfurnace(p)) => self.open_json(&p),
            Ok(Opens::Import(input)) => {
                let mut d = crate::import_ui::ImportUi::start(input);
                d.python.clone_from(&self.prefs.pyfurnace_python);
                self.import_ui = Some(d);
            }
            Ok(Opens::Run(p)) => self.reopen_run(&p),
            Err(e) => {
                self.load_error = Some(format!("{e:#}"));
                self.status = "not opened".into();
            }
        }
    }

    /// The kinds of file Open reads, under its button.
    pub(super) fn open_formats(ui: &mut egui::Ui) {
        let dim = theme::of(ui).text_dim;
        let row = ui.text_style_height(&egui::TextStyle::Small);
        let grid = egui::Grid::new("open_formats").num_columns(2).spacing([10.0, 2.0]);
        grid.min_row_height(row).show(ui, |ui| {
            for f in &opening::FORMATS {
                ui.label(RichText::new(f.what).small().color(dim));
                let exts: Vec<String> = f.extensions.iter().map(|e| format!(".{e}")).collect();
                let mut line = exts.join(" ");
                if !f.note.is_empty() {
                    line.push_str(&format!("  ({})", f.note));
                }
                ui.label(RichText::new(line).small().color(dim));
                ui.end_row();
            }
        });
    }

    /// Open the run file at `path`: its design opens under the run's flags, reference, assembly
    /// and loop roles, and the run is restored on a worker ([`opening::restore`]) and joins the
    /// runs as saved. The open design's runs stay when the run is of it.
    pub(super) fn reopen_run(&mut self, path: &Path) {
        let run = match RunFile::load(path) {
            Ok(r) => r,
            Err(e) => {
                self.load_error = Some(format!("{e:#}"));
                self.status = "run file not opened".into();
                return;
            }
        };
        // The design is found now, so a run file of a design since moved says so at once.
        let files = match DesignFiles::discover(&run.dat) {
            Ok(mut f) => {
                f.roles.clone_from(&run.roles);
                f
            }
            Err(e) => {
                self.load_error = Some(format!(
                    "{}: the design of this run is no longer where it was saved from: {e:#}",
                    super::file_label(path)
                ));
                self.status = "run file not opened".into();
                return;
            }
        };
        let name = files.name.clone();
        // The same design keeps its runs; another clears them, as any open does.
        let same = self.files.as_ref().is_some_and(|f| f.dat == files.dat);
        let mut note = String::new();
        if !same {
            note = self.forget_design(&name);
        }
        self.assembly.for_design(&files);
        if let Some(l) = run.assembly.as_ref().and_then(|a| a.lattice.clone()) {
            self.lattice_ui = crate::assemble::LatticeUi::from_lattice(&l);
            self.assemble_mode = crate::assemble::AssembleMode::Lattice;
        } else {
            self.assemble_mode = crate::assemble::AssembleMode::Copies;
            self.assembly.adopt(run.assembly.clone());
        }
        self.assemble_started = true;
        self.files = Some(files);
        self.reference.clone_from(&run.reference);
        self.flags = run.flags.clone();
        self.flag_error = rnatwine_run::knobs::validate(&self.flags).err();
        self.load_error = None;
        self.status = format!(
            "{name}: opening {}, its model built and measured at its coordinates{note}",
            super::file_label(path)
        );
        if !same {
            self.draw_on_open();
        }
        let (tx, rx) = std::sync::mpsc::channel();
        let record = run.clone();
        std::thread::spawn(move || {
            let r = opening::restore(&record).map(Box::new).map_err(|e| format!("{e:#}"));
            // A closed channel: another file was opened meanwhile.
            let _ = tx.send(r);
        });
        self.runs.reopening = Some(Reopening { path: path.to_path_buf(), run, rx, got: None });
    }

    /// A run file's restored run: adopted as a run once no relax or drawing is under way, for
    /// the design it was opened for.
    fn poll_reopen(&mut self) {
        let Some(r) = self.runs.reopening.as_mut() else { return };
        if r.got.is_none() {
            match r.rx.try_recv() {
                Ok(Ok(s)) => r.got = Some(s),
                Ok(Err(e)) => {
                    let file = super::file_label(&r.path);
                    self.runs.reopening = None;
                    self.load_error = Some(format!("{file} not opened: {e}"));
                    self.status = format!("{file}: not opened");
                    return;
                }
                Err(TryRecvError::Empty) => return,
                Err(TryRecvError::Disconnected) => {
                    self.runs.reopening = None;
                    self.load_error = Some("the run file's restore stopped".into());
                    return;
                }
            }
        }
        // A drawing that lands drops the solve on screen, so it lands first; adopting a run
        // ends a relax's live view, so a relax under way finishes first.
        if self.job.is_some() || self.drawing.is_some() {
            return;
        }
        let Some(Reopening { path, run, got: Some(s), .. }) = self.runs.reopening.take() else {
            return;
        };
        if self.files.as_ref().map(|f| &f.dat) != Some(&s.files.dat) {
            return;
        }
        self.runs.adopting = Some((path, run));
        self.adopt_solved(s);
    }

    /// Whether a run file is being opened, and which.
    pub(super) fn opening_line(&self) -> Option<String> {
        self.runs
            .reopening
            .as_ref()
            .map(|r| format!("Opening {}: building its model...", super::file_label(&r.path)))
    }
}

#[cfg(test)]
#[path = "../tests/app_runs.rs"]
mod tests;
