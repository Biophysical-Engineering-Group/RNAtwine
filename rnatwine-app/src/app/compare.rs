//! Inspect > Compare: the relaxed run on screen against a structure, a density map or another
//! run (one of this session's, or a run file), compared on a worker thread
//! ([`rnatwine_run::experiment`]). A comparison is keyed by the run on screen and the contour,
//! so a run put on screen from the Runs list is compared in its turn.
//!
//! Long-form notes: docs/app.md

use super::*;
use experiment::How;

/// The comparison's figure in a line; a run's after its name.
fn headline(label: &str, r: &experiment::Comparison) -> String {
    let rmsd = r.rmsd_ang.unwrap_or(f64::NAN);
    match r.how {
        How::ByIndex | How::ByResidue if r.of_run => {
            format!("{label}: RMSD {rmsd:.2} \u{c5} over {} nt", r.matched)
        }
        How::ByIndex | How::ByResidue => format!("C1' RMSD {rmsd:.2} \u{c5}"),
        How::ByShape => format!("fitted by shape, mean distance {:.2} \u{c5}", r.mean_ang),
        How::Map => format!(
            "mean distance {:.2} \u{c5}, {:.0}% inside",
            r.mean_ang,
            100.0 * r.inside.unwrap_or(0.0)
        ),
    }
}

impl RnatwineApp {
    /// The relaxed run on screen, by history id: the model Compare compares.
    pub(super) fn compared_run(&self) -> Option<usize> {
        match &self.shown {
            Some(Shown::Relaxed { run, .. })
                if self.solved.is_some() && self.history.get(*run).is_some() =>
            {
                Some(*run)
            }
            _ => None,
        }
    }

    /// Ask for a structure or a density map, or a run file (`run_file`), and read it on a
    /// worker thread.
    pub(super) fn open_reference(&mut self, run_file: bool) {
        let dialog = if run_file {
            rfd::FileDialog::new().add_filter("RNAtwine run", &["rtrun"])
        } else {
            rfd::FileDialog::new()
                .add_filter(
                    "Structure or density map",
                    &["pdb", "cif", "mmcif", "ent", "mrc", "map", "ccp4", "mrcs"],
                )
                .add_filter("Structure (PDB, mmCIF)", &["pdb", "cif", "mmcif", "ent"])
                .add_filter("Density map (MRC, CCP4)", &["mrc", "map", "ccp4", "mrcs"])
        };
        if let Some(p) = dialog.pick_file() {
            self.read_reference(p);
        }
    }

    /// Read the structure, density map or run file at `p` on a worker thread, as the reference
    /// to compare with ([`Self::poll_reference`] takes it).
    pub(super) fn read_reference(&mut self, p: std::path::PathBuf) {
        // A run file whose design files moved takes the open design's sequence by name.
        let files = self.files.clone();
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let r = experiment::Reference::read(&p)
                .map(|r| match &files {
                    Some(f) => r.for_design(f),
                    None => r,
                })
                .map(|r| (p, r))
                .map_err(|e| format!("{e:#}"));
            let _ = tx.send(r);
        });
        self.reference_open = Some(rx);
        self.status = "Reading the reference...".into();
    }

    /// Compare with run `id` of this session.
    pub(super) fn compare_with_run(&mut self, id: usize) {
        let (Some(e), Some(s)) = (self.history.get(id), &self.solved) else {
            return;
        };
        let n = e.pos.len();
        let whole = s.case.pos_built.len();
        // A run of another copy count takes the topology's strands over its own copies.
        let strands = if whole > 0 && n.is_multiple_of(whole) {
            experiment::copies_of(&s.case.strands.chains(), n)
        } else {
            experiment::design_strands(&s.files, n)
        };
        // A copy of the entry's coordinates: the history may evict the entry later. Not drawn
        // over the model at first (see `poll_reference`).
        let run = experiment::Run {
            label: format!("run #{id}"),
            design: e.design.clone(),
            pos: e.pos.clone(),
            seq: experiment::design_sequence(&s.files, n),
            strands,
            copies: experiment::design_copies(&s.files, n),
            assumed: false,
        };
        self.status = format!("comparing with run #{id}: {}", e.arm);
        self.exp_ref = Some(RefCompare {
            label: run.label.clone(),
            path: None,
            run: Some(id),
            design: s.files.name.clone(),
            reference: Arc::new(experiment::Reference::Run(run)),
            enclose: experiment::ENCLOSE_DEFAULT,
            result: None,
            job: None,
            overlay: false,
        });
        self.draw_state.mark_dirty();
    }

    /// Take a reference read, drop one opened for another design, and compare the relaxed run
    /// on screen with it on a worker thread whenever that run or the contour changes.
    pub(super) fn poll_reference(&mut self) {
        use std::sync::mpsc::TryRecvError;
        let design = self.files.as_ref().map(|f| f.name.clone()).unwrap_or_default();
        if let Some(rx) = &self.reference_open {
            match rx.try_recv() {
                Err(TryRecvError::Empty) => {}
                got => {
                    self.reference_open = None;
                    match got {
                        Ok(Ok((path, r))) => {
                            self.status = format!("{}: {}", file_label(&path), r.describe());
                            // A run lies within a nanometre of the model: its trace, drawn over
                            // the model, hides the distance colors, so it is drawn on request.
                            let overlay = !matches!(r, experiment::Reference::Run(_));
                            self.exp_ref = Some(RefCompare {
                                label: file_label(&path),
                                path: Some(path.clone()),
                                run: None,
                                design: design.clone(),
                                reference: Arc::new(r),
                                enclose: experiment::ENCLOSE_DEFAULT,
                                result: None,
                                job: None,
                                overlay,
                            });
                            self.draw_state.mark_dirty();
                        }
                        Ok(Err(e)) => self.status = format!("Could not read the reference: {e}"),
                        Err(_) => self.status = "Reading the reference stopped.".into(),
                    }
                }
            }
        }
        if self.exp_ref.as_ref().is_some_and(|c| c.design != design) {
            self.exp_ref = None;
            self.draw_state.mark_dirty();
        }
        let on_screen = self.compared_run();
        let solving = self.job.is_some();
        // A run relaxed into this map is measured where the relax placed it, not fitted again.
        let placed = on_screen.and_then(|r| {
            self.map_placement_for(r, self.exp_ref.as_ref().and_then(|c| c.path.as_deref()))
        });
        let Some(c) = self.exp_ref.as_mut() else { return };
        // A finished job is stored before another starts, so a result names the run it is of.
        // History ids are never reused, so that key cannot point at another run.
        if let Some(job) = &c.job {
            let got = match job.rx.try_recv() {
                Err(TryRecvError::Empty) => return,
                Ok(r) => r,
                Err(TryRecvError::Disconnected) => Err("The comparison stopped.".into()),
            };
            c.result = Some((job.run, job.enclose, got));
            c.job = None;
            self.draw_state.mark_dirty();
            return;
        }
        let Some(run) = on_screen else { return };
        let current = matches!(&c.result, Some((r, e, _)) if *r == run && *e == c.enclose);
        if current || solving {
            return;
        }
        let (Some(solved), Some(entry)) = (&self.solved, self.history.get(run)) else { return };
        let pos = entry.pos.clone();
        let n = pos.len();
        // Runs on screen are of the open design (the history is cleared on a design change, and
        // `show_run` refuses another count), so its sequence and strands are theirs.
        let seq = experiment::design_sequence(&solved.files, n);
        let strands = experiment::copies_of(&solved.case.strands.chains(), n);
        let (reference, enclose) = (Arc::clone(&c.reference), c.enclose);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let model = experiment::Model { pos: &pos, seq: &seq, strands: &strands };
            let r = match (&*reference, &placed) {
                (experiment::Reference::Map(m), Some(pl)) => {
                    experiment::compare_placed(m, &model, enclose, pl)
                }
                _ => experiment::compare(&reference, &model, enclose),
            };
            let _ = tx.send(r.map_err(|e| format!("{e:#}")));
        });
        c.job = Some(RefJob { run, enclose, rx });
    }

    /// The comparison with the reference, when it is of the relaxed run on screen.
    pub(super) fn reference_now(&self) -> Option<&experiment::Comparison> {
        let c = self.exp_ref.as_ref()?;
        let run = self.compared_run()?;
        // `per_nt_ang` indexes that run's nucleotides: only it may color the view.
        match &c.result {
            Some((r, e, Ok(x))) if *r == run && *e == c.enclose => Some(x),
            _ => None,
        }
    }

    /// What the reference colors show, or why they show nothing yet.
    pub(super) fn reference_caption(&self) -> String {
        let Some(c) = &self.exp_ref else {
            return "No reference: open one in Inspect > Compare.".to_string();
        };
        let name = &c.label;
        if let Some(r) = self.reference_now() {
            let how = match (r.how, r.of_run) {
                (How::ByIndex, _) => "Nucleotide-site deviation after superposition",
                (How::ByResidue, true) => {
                    "Nucleotide-site deviation after superposition, matched by sequence"
                }
                (How::ByResidue, false) => "C1' deviation after superposition",
                (How::ByShape, true) => "Distance to the run's sites, fitted by shape",
                (How::ByShape, false) => "C1' distance to the fitted C1' cloud",
                (How::Map, _) => "C1' distance to the density contour",
            };
            let gray = if r.how == How::ByIndex { "" } else { "; gray: not matched" };
            return format!(
                "{how} ({name}); scale 0-{:.1} \u{c5} (p95){gray}.",
                r.colour_cap_ang()
            );
        }
        if c.job.is_some() {
            format!("Comparing with {name}...")
        } else if self.compared_run().is_none() {
            "Distances are for a relaxed run: show Relaxed.".to_string()
        } else {
            format!("No comparison with {name}: see Inspect > Compare.")
        }
    }

    /// This session's runs other than the one on screen, to compare with.
    fn run_picker(&mut self, ui: &mut egui::Ui) {
        let pal = theme::of(ui);
        let on_screen = self.compared_run();
        let runs: Vec<(usize, String)> = self
            .history
            .entries()
            .iter()
            .filter(|e| Some(e.id) != on_screen)
            .map(|e| (e.id, e.label()))
            .collect();
        let chosen = self.exp_ref.as_ref().and_then(|c| c.run);
        let mut pick = None;
        ui.horizontal(|ui| {
            ui.label("Run this session");
            if runs.is_empty() || self.solved.is_none() {
                ui.label(RichText::new("no other run yet").small().color(pal.text_dim));
                return;
            }
            let shown = chosen.map_or_else(|| "choose".to_string(), |id| format!("#{id}"));
            egui::ComboBox::from_id_salt("compare_run").selected_text(shown).show_ui(ui, |ui| {
                for (id, label) in &runs {
                    if ui.selectable_label(chosen == Some(*id), label).clicked() {
                        pick = Some(*id);
                    }
                }
            });
        });
        if let Some(id) = pick {
            self.compare_with_run(id);
        }
    }

    /// The relaxed run on screen against a structure, a density map or another run; against a
    /// map, Relax into map below it.
    pub(super) fn experiment_panel(&mut self, ui: &mut egui::Ui) {
        self.reference_panel(ui);
        self.map_relax_panel(ui);
    }

    /// The reference and the comparison with it.
    fn reference_panel(&mut self, ui: &mut egui::Ui) {
        let pal = theme::of(ui);
        theme::section(ui, "Compare");
        ui.label(
            RichText::new(
                "The relaxed run on screen against a structure (PDB / mmCIF), an MRC map or \
                 another run. Same design: RMSD nucleotide for nucleotide. Sequence-matched \
                 chains: RMSD after superposition. Otherwise: rigid fit by shape (ICP).",
            )
            .small()
            .color(pal.text_dim),
        );
        ui.horizontal_wrapped(|ui| {
            if ui.button("Open structure or map...").clicked() {
                self.open_reference(false);
            }
            if ui.button("Open run file...").clicked() {
                self.open_reference(true);
            }
            if self.exp_ref.is_some() && ui.button("Close").clicked() {
                self.exp_ref = None;
                self.draw_state.mark_dirty();
            }
        });
        self.run_picker(ui);
        if self.reference_open.is_some() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label("Reading...");
            });
        }
        let relaxed = self.solved.is_some();
        let on_screen = self.compared_run();
        let Some(c) = self.exp_ref.as_mut() else { return };
        ui.add_space(6.0);
        ui.label(RichText::new(&c.label).strong());
        ui.label(RichText::new(c.reference.describe()).small().color(pal.text_dim));
        let mut dirty = false;
        if matches!(*c.reference, experiment::Reference::Map(_)) {
            let mut e = c.enclose;
            let r = ui
                .add(egui::Slider::new(&mut e, 1.0..=4.0).step_by(0.1).text("x the model's volume"))
                .on_hover_text(
                    "The contour: the density above it encloses this many times the model's \
                     molecular volume (0.30 nm\u{b3} a nucleotide).",
                );
            // Fitted again at the new contour once any fit running ends.
            if r.changed() {
                c.enclose = e;
            }
        }
        if !relaxed {
            ui.label("Relax the design to compare it.");
            return;
        }
        match (&c.job, &c.result) {
            (Some(j), _) => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(format!("Comparing run #{}...", j.run));
                });
            }
            (None, Some((r, _, Err(e)))) if Some(*r) == on_screen => {
                ui.label(RichText::new(e).color(pal.alert_text));
            }
            // A result of a run no longer on screen stays, named, until one on screen replaces it.
            (None, Some((r, e, Ok(x)))) if *e == c.enclose => {
                let lines = x.lines();
                let model = format!("model: run #{r}");
                ui.add_space(4.0);
                ui.label(RichText::new(headline(&c.label, x)).size(16.0).color(pal.accent_text));
                let mark = if Some(*r) == on_screen { " (on screen)" } else { "" };
                ui.label(RichText::new(format!("{model}{mark}")).small().color(pal.text_dim));
                for l in &lines {
                    ui.add(egui::Label::new(RichText::new(l).small()).wrap());
                }
                ui.add_space(4.0);
                dirty |= ui
                    .checkbox(&mut c.overlay, "draw it over the model")
                    .on_hover_text("The reference in pale lilac, in the model's frame.")
                    .changed();
                ui.horizontal(|ui| {
                    if ui.button("Color by distance").clicked() {
                        self.view.colour_mode = ColourMode::Reference;
                        dirty = true;
                    }
                    if ui.button("Copy").clicked() {
                        let mut t = vec![format!("{}: {}", c.label, c.reference.describe()), model];
                        t.extend(lines.iter().cloned());
                        ui.ctx().copy_text(t.join("\n"));
                    }
                });
                if Some(*r) != on_screen {
                    ui.label(
                        RichText::new(format!("Show run #{r} (Relaxed) to see it drawn."))
                            .small()
                            .color(pal.text_dim),
                    );
                }
            }
            _ if on_screen.is_none() => {
                ui.label(
                    RichText::new("Show a relaxed run to compare it.").small().color(pal.text_dim),
                );
            }
            _ => {
                ui.label(
                    RichText::new("Waiting for the relax to finish.").small().color(pal.text_dim),
                );
            }
        }
        if dirty {
            self.draw_state.mark_dirty();
        }
    }
}
