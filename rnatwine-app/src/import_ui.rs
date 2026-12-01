//! The import dialog: a structure or an oxRNA configuration read into a design, with what the
//! importer found laid out to accept or decline before the design opens.
//!
//! Everything it shows and does is the run layer's ([`rnatwine_run::import`]): the dialog
//! only chooses options and re-imports. A loop is declined by clearing its pairs from the
//! dot-bracket ([`import::clear_pairs`]), a lock by [`ImportOptions::unlock`], so a design
//! opened from here is exactly what `rnatwine import` writes with the same choices.
//!
//! Nothing is written until **Import**. The dialog first shows the design folder the import
//! writes, beside the input by default ([`import::out_dir`]), and **Change...** picks another
//! place for it, so a read-only input folder or a shared one need not receive it.

use std::path::{Path, PathBuf};

use egui::RichText;
use rnatwine_core::config::Flags;
use rnatwine_core::io::kl_context::KlClass;
use rnatwine_run::blueprint;
use rnatwine_run::import::{self, ImportHandle, ImportOptions, Imported, Input, Lock};

/// What the dialog asks the app to do.
pub enum Action {
    /// Open the imported design, any file of its folder.
    Open(PathBuf),
}

/// The dialog's state, from the first import to the design opening.
pub struct ImportUi {
    /// False once closed; the app then drops the dialog.
    pub open: bool,
    input: Input,
    opts: ImportOptions,
    /// The design folder the next import writes.
    dest: PathBuf,
    job: Option<ImportHandle>,
    done: Option<Imported>,
    error: Option<String>,
    /// The dot-bracket as edited; starts as the one the import wrote.
    db_text: String,
    keep_loop: Vec<bool>,
    keep_lock: Vec<bool>,
    /// Locks declined on the last import, shown so they can be taken back.
    declined: Vec<Lock>,
    keep_declined: Vec<bool>,
    /// The Python with pyFuRNAce the app is set to use, if any.
    pub python: Option<PathBuf>,
    json_button: PyfurnaceJsonButton,
}

/// "Write pyFuRNAce .json": for an imported design ([`Self::show`]), and for a relaxed one,
/// an import or a pyFuRNAce design, carrying its relaxed coordinates ([`Self::show_relaxed`]).
/// Asks where, writes it on a worker thread ([`blueprint::Job`]) and shows what was written.
/// Used by the import dialog and the Results tab.
#[derive(Default)]
pub struct PyfurnaceJsonButton {
    /// The running job, where it writes, and the scratch folder of its relaxed `.dat`.
    job: Option<(blueprint::Job, PathBuf, Option<PathBuf>)>,
    /// The last result: true when written, and the line to show.
    last: Option<(bool, String)>,
}

impl PyfurnaceJsonButton {
    /// Draw the button and the last result for the design at `dat`.
    pub fn show(&mut self, ui: &mut egui::Ui, dat: &Path, python: Option<&Path>, enabled: bool) {
        self.poll(ui);
        ui.horizontal(|ui| {
            let click = ui
                .add_enabled(
                    enabled && self.job.is_none(),
                    egui::Button::new("Write pyFuRNAce .json"),
                )
                .on_hover_text(
                    "A pyFuRNAce blueprint of this design, to open and edit in pyFuRNAce. \
                         Needs pyFuRNAce.",
                )
                .clicked();
            self.spinner(ui);
            if click {
                if let Some(out) = ask(&blueprint::default_path(dat)) {
                    self.start(python, dat, None, out, None);
                }
            }
        });
        self.show_last(ui);
    }

    /// A relaxed run's coordinates in a pyFuRNAce `.json`: an import drawn as
    /// [`Self::show`] draws it, a pyFuRNAce design in its own drawing. Not for an assembly,
    /// whose relax holds several copies.
    pub fn show_relaxed(
        &mut self,
        ui: &mut egui::Ui,
        run: rnatwine_run::session::RunParts<'_>,
        python: Option<&Path>,
    ) {
        self.poll(ui);
        let dat = &run.files.dat;
        let frame = &run.case.copy_frame;
        let copies = if frame.com.is_empty() { 1 } else { run.pos.len() / frame.com.len() };
        let why_not = if copies > 1 {
            Some(format!("an assembly of {copies} copies: a blueprint is of one design"))
        } else if blueprint::manifest_path(dat).is_none() && !dat.with_extension("json").is_file() {
            Some("neither an import nor a pyFuRNAce design with its own .json".to_string())
        } else {
            None
        };
        ui.horizontal(|ui| {
            let b = ui.add_enabled(
                why_not.is_none() && self.job.is_none(),
                egui::Button::new("Write relaxed pyFuRNAce .json"),
            );
            let b = match &why_not {
                Some(w) => b.on_disabled_hover_text(w.as_str()),
                None => b,
            };
            let click = b
                .on_hover_text(
                    "The relaxed shape as a pyFuRNAce .json, to open in pyFuRNAce. Needs \
                         pyFuRNAce.",
                )
                .clicked();
            self.spinner(ui);
            if click {
                if let Some(out) = ask(&blueprint::relaxed_default_path(dat)) {
                    let tmp = std::env::temp_dir().join(format!(
                        "rnatwine-relaxed-{}-{}",
                        std::process::id(),
                        run.files.name
                    ));
                    let coords = tmp.join(format!("{}.dat", run.files.name));
                    let wrote = std::fs::create_dir_all(&tmp)
                        .map_err(anyhow::Error::from)
                        .and_then(|()| rnatwine_run::session::write_relaxed_dat_of(run, &coords));
                    match wrote {
                        Ok(_) => self.start(python, dat, Some(coords), out, Some(tmp)),
                        Err(e) => {
                            let _ = std::fs::remove_dir_all(&tmp);
                            self.last = Some((false, format!("the relaxed .dat: {e:#}")));
                        }
                    }
                }
            }
        });
        self.show_last(ui);
    }

    fn start(
        &mut self,
        python: Option<&Path>,
        dat: &Path,
        coords: Option<PathBuf>,
        out: PathBuf,
        tmp: Option<PathBuf>,
    ) {
        self.last = None;
        let job = blueprint::Job::spawn(
            python.map(Path::to_path_buf),
            dat.to_path_buf(),
            coords,
            out.clone(),
        );
        self.job = Some((job, out, tmp));
    }

    fn poll(&mut self, ui: &egui::Ui) {
        let Some((job, out, tmp)) = &self.job else { return };
        let Some(result) = job.poll() else {
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(200));
            return;
        };
        self.last = Some(match result {
            Ok((f, r)) => {
                let mut line = format!("{} with {}", r.line(), f.line());
                for l in &r.loops_left {
                    line.push_str(&format!(
                        "\nleft out: {} {:?}/{:?}: {}",
                        l.class, l.fwd, l.rev, l.why
                    ));
                }
                if r.ok {
                    (true, format!("written {}\n{line}", out.display()))
                } else {
                    (false, format!("not written: {}\n{line}", r.problems.join("; ")))
                }
            }
            Err(e) => (false, e),
        });
        if let Some(t) = tmp {
            let _ = std::fs::remove_dir_all(t);
        }
        self.job = None;
    }

    fn spinner(&self, ui: &mut egui::Ui) {
        if self.job.is_some() {
            ui.add(egui::Spinner::new());
            ui.label("writing the blueprint with pyFuRNAce...");
        }
    }

    fn show_last(&self, ui: &mut egui::Ui) {
        if let Some((ok, line)) = &self.last {
            let t = RichText::new(line).small();
            ui.label(if *ok { t } else { t.color(crate::theme::alert(ui)) });
        }
    }
}

/// Where to write, from a save dialog opening at `def`.
fn ask(def: &Path) -> Option<PathBuf> {
    let mut d = rfd::FileDialog::new().add_filter("pyFuRNAce blueprint", &["json"]);
    if let Some(dir) = def.parent() {
        d = d.set_directory(dir);
    }
    if let Some(name) = def.file_name() {
        d = d.set_file_name(name.to_string_lossy());
    }
    d.save_file()
}

impl ImportUi {
    /// Open the dialog on `input` with default options. Nothing is imported or written until
    /// the user presses Import ([`Self::import_now`]).
    #[must_use]
    pub fn new(input: Input) -> Self {
        let opts = ImportOptions::default();
        let dest = import::out_dir(&input, &opts);
        Self {
            open: true,
            input,
            opts,
            dest,
            job: None,
            done: None,
            error: None,
            db_text: String::new(),
            keep_loop: Vec::new(),
            keep_lock: Vec::new(),
            declined: Vec::new(),
            keep_declined: Vec::new(),
            python: None,
            json_button: PyfurnaceJsonButton::default(),
        }
    }

    /// Import into the design folder shown, as the Import button does: for a script, which
    /// imports at once into the default folder, as `rnatwine import` does.
    pub fn import_now(&mut self) {
        if self.job.is_none() && self.done.is_none() {
            self.run();
        }
    }

    /// The design folder the next import writes.
    #[must_use]
    pub fn destination(&self) -> &Path {
        &self.dest
    }

    /// Whether an import is running.
    #[must_use]
    pub fn busy(&self) -> bool {
        self.job.is_some()
    }

    fn run(&mut self) {
        self.error = None;
        self.opts.out_dir = Some(self.dest.clone());
        self.job =
            Some(ImportHandle::spawn(self.input.clone(), self.opts.clone(), Flags::adopted()));
    }

    fn adopt(&mut self, x: Imported) {
        let r = &x.report;
        self.db_text = r.dot_bracket.clone();
        self.keep_loop = vec![true; r.loops.len()];
        self.keep_lock = vec![true; r.locks.len()];
        self.declined = r.locks_declined.clone();
        self.keep_declined = vec![false; self.declined.len()];
        self.done = Some(x);
    }

    /// The options a re-import would use ([`import::options_with`]), writing to the design
    /// folder shown.
    fn next_options(&self) -> ImportOptions {
        let mut next = match &self.done {
            None => self.opts.clone(),
            Some(x) => {
                let c = import::Choices {
                    dot_bracket: self.db_text.clone(),
                    keep_loop: self.keep_loop.clone(),
                    keep_lock: self.keep_lock.clone(),
                    restore_declined: self.keep_declined.clone(),
                };
                import::options_with(&self.opts, &x.report, &c)
            }
        };
        next.out_dir = Some(self.dest.clone());
        next
    }

    /// The design folder line: where the import writes, and Change... to pick another place.
    fn destination_row(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.label("Writes the design folder");
            ui.label(RichText::new(self.dest.display().to_string()).monospace());
            let change = ui
                .add_enabled(self.job.is_none(), egui::Button::new("Change..."))
                .on_hover_text("Choose the folder the design folder is written into.");
            if change.clicked() {
                let mut d = rfd::FileDialog::new()
                    .set_title("Choose where to write the imported design's folder");
                if let Some(parent) = self.dest.parent().filter(|p| p.is_dir()) {
                    d = d.set_directory(parent);
                }
                if let Some(dir) = d.pick_folder() {
                    self.dest = dir.join(import::design_name(&self.input, &self.opts));
                }
            }
        });
        if self.done.is_none() && self.dest.exists() {
            ui.label(
                RichText::new(
                    "That folder exists: the import replaces its files of the same name.",
                )
                .small()
                .color(crate::theme::alert(ui)),
            );
        }
    }

    /// Draw the dialog; call once per frame while [`Self::open`].
    pub fn show(&mut self, ctx: &egui::Context) -> Option<Action> {
        if let Some(job) = &mut self.job {
            match job.poll() {
                Some(Ok(x)) => {
                    self.job = None;
                    self.adopt(x);
                }
                Some(Err(e)) => {
                    self.job = None;
                    self.error = Some(e);
                }
                None => ctx.request_repaint(),
            }
        }
        let mut open = self.open;
        let mut action = None;
        // As tall as the app's window allows: egui's default window height would leave the
        // loops, locks and quality below the dot-bracket out of sight.
        let room = (ctx.content_rect().height() - 100.0).max(200.0);
        egui::Window::new("Import structure").open(&mut open).default_width(760.0).show(
            ctx,
            |ui| {
                let area = egui::ScrollArea::vertical().max_height(room);
                area.min_scrolled_height(room).show(ui, |ui| {
                    action = self.body(ui);
                });
            },
        );
        self.open = open && action.is_none();
        action
    }

    fn body(&mut self, ui: &mut egui::Ui) -> Option<Action> {
        ui.label(RichText::new(self.input_label()).monospace());
        self.destination_row(ui);
        if self.job.is_none() && self.done.is_none() {
            if let Some(e) = &self.error {
                ui.label(
                    RichText::new(format!("import failed: {e}")).color(crate::theme::alert(ui)),
                );
            }
            ui.label("Nothing is written until Import.");
            if ui.button(RichText::new("Import").strong()).clicked() {
                self.run();
            }
            return None;
        }
        if self.job.is_some() {
            ui.horizontal(|ui| {
                ui.add(egui::Spinner::new());
                ui.label("importing...");
            });
            return None;
        }
        if let Some(e) = &self.error {
            ui.label(RichText::new(format!("import failed: {e}")).color(crate::theme::alert(ui)));
        }
        let Some(x) = &self.done else { return None };
        let r = &x.report;
        ui.label(format!(
            "{}: {} nt, {} strand(s), pairs from {}{}{} -> {}",
            r.name,
            r.n_nt,
            r.strand_lengths.len(),
            r.pair_source,
            if r.oxrna_export { ", read as oxRNA's own export" } else { "" },
            r.links
                .map_or(String::new(), |(m, k)| format!(", O3'-P median {m:.2} A, {k} stretched")),
            r.paths.dat.parent().map_or(String::new(), |p| p.display().to_string()),
        ));
        for p in &r.patches {
            ui.label(
                RichText::new(format!("INPUT PATCHED  {p}"))
                    .color(crate::theme::alert(ui))
                    .strong(),
            );
        }
        if !r.patches.is_empty() {
            ui.label("Check a patched import against the input.");
        }
        egui::CollapsingHeader::new(format!("Gaps: {} strand break(s)", r.breaks.len()))
            .default_open(!r.breaks.is_empty() && r.breaks.len() <= 12)
            .show(ui, |ui| {
                for b in &r.breaks {
                    ui.label(
                        RichText::new(format!("after {:>5}  {}", b.after, b.reason)).monospace(),
                    );
                }
            });
        if !r.notes.is_empty() {
            egui::CollapsingHeader::new(format!("Notes ({})", r.notes.len())).show(ui, |ui| {
                for n in &r.notes {
                    ui.label(n);
                }
            });
        }

        ui.separator();
        ui.label(RichText::new("Dot-bracket").strong()).on_hover_text(
            "() stems, other brackets kissing loops, & between strands. Edit it and re-import to \
             change what pairs; its length and breaks must stay the input's.",
        );
        // Four rows, scrolled within, so a long structure's dot-bracket leaves the choices
        // below it in sight.
        let rows = 4.0 * ui.text_style_height(&egui::TextStyle::Monospace) + 12.0;
        egui::ScrollArea::vertical().id_salt("dot_bracket").max_height(rows).show(ui, |ui| {
            ui.add(
                egui::TextEdit::multiline(&mut self.db_text)
                    .code_editor()
                    .desired_rows(4)
                    .desired_width(f32::INFINITY),
            );
        });

        ui.separator();
        ui.label(
            RichText::new(format!("Kissing loops ({}): untick to decline", r.loops.len())).strong(),
        );
        egui::Grid::new("import_loops").striped(true).show(ui, |ui| {
            for h in ["keep", "#", "halves", "class", "from", "drawn", "context"] {
                ui.label(RichText::new(h).small());
            }
            ui.end_row();
            for (k, l) in r.loops.iter().enumerate() {
                ui.checkbox(&mut self.keep_loop[k], "");
                ui.label((k + 1).to_string());
                ui.label(
                    RichText::new(format!("{}-{} / {}-{}", l.fwd.0, l.fwd.1, l.rev.0, l.rev.1))
                        .monospace(),
                );
                ui.label(r.loop_class.get(k).copied().flatten().map_or("none", KlClass::word));
                ui.label(l.source.word());
                ui.label(format!("{:.1} nm", r.loop_drawn_nm.get(k).copied().unwrap_or(f64::NAN)));
                ui.label(r.loop_context.get(k).map_or("", String::as_str));
                ui.end_row();
            }
        });
        let unresolved = r.ambiguous.len()
            + r.seq_ambiguous.len()
            + r.crossing_left.len()
            + r.context_released.len();
        if !r.halves.is_empty() || !r.candidates.is_empty() || unresolved > 0 {
            egui::CollapsingHeader::new(format!(
                "Connector sites {}, candidates {}, unresolved {}",
                r.halves.len(),
                r.candidates.len(),
                unresolved
            ))
            .show(ui, |ui| {
                for h in &r.halves {
                    ui.label(format!("site {}: {}-{}", h.key, h.range.0, h.range.1));
                }
                for c in &r.candidates {
                    ui.label(format!(
                        "candidate connector: {}-{} (name it with a site to use it)",
                        c.0, c.1
                    ));
                }
                for (f, q) in &r.seq_ambiguous {
                    ui.label(format!("ambiguous sequence loop: {}-{} ~ {}-{}", f.0, f.1, q.0, q.1));
                }
                for ((f, q), why) in &r.context_released {
                    ui.label(format!(
                        "not a kissing loop: {}-{} / {}-{}: {why}",
                        f.0, f.1, q.0, q.1
                    ));
                }
                for (h, n) in &r.crossing_left {
                    ui.label(format!("crossing helix at {}-{} left unpaired ({n} bp)", h.0, h.1));
                }
                for a in &r.ambiguous {
                    ui.label(format!("ambiguous pair left out: {}-{}", a.0, a.1));
                }
            });
        }

        ui.separator();
        ui.label(
            RichText::new(format!(
                "Locked regions ({}), kept at their imported geometry",
                r.locks.len() + self.declined.len()
            ))
            .strong(),
        );
        egui::Grid::new("import_locks").striped(true).show(ui, |ui| {
            for (k, l) in r.locks.iter().enumerate() {
                ui.checkbox(&mut self.keep_lock[k], "");
                ui.label(RichText::new(import::site_ranges(&l.sites)).monospace());
                ui.label(format!("{} ({} unexplained contacts)", l.reason, l.contacts.len()));
                ui.end_row();
            }
            for (k, l) in self.declined.iter().enumerate() {
                ui.checkbox(&mut self.keep_declined[k], "");
                ui.label(RichText::new(import::site_ranges(&l.sites)).monospace());
                ui.label(RichText::new(format!("declined: {}", l.reason)).italics());
                ui.end_row();
            }
        });

        ui.separator();
        ui.label(RichText::new("Quality: the rebuilt model against the input").strong());
        match &x.comparison {
            Ok(c) => {
                let mut rows = vec![rnatwine_pdb::quality::Quality::header()];
                if let Some(q) = &c.input {
                    rows.push(q.row("input"));
                }
                rows.push(c.rebuild.row("rebuild (pre-relax)"));
                if let Some(v) = c.c1_rms {
                    rows.push(format!("C1' rms input to rebuild {v:.2} A"));
                }
                ui.label(RichText::new(rows.join("\n")).monospace());
                if let Some(w) = c.untrustworthy_line() {
                    ui.label(RichText::new(w).color(crate::theme::alert(ui)));
                }
                ui.label(RichText::new(c.rebuild_path.display().to_string()).small());
            }
            Err(e) => {
                ui.label(
                    RichText::new(format!("no comparison: {e}")).color(crate::theme::alert(ui)),
                );
            }
        }

        ui.separator();
        let dat = r.paths.dat.clone();
        let next = self.next_options();
        let changed = next != self.opts;
        let (mut reimport, mut open) = (false, false);
        ui.horizontal(|ui| {
            reimport = ui
                .add_enabled(changed, egui::Button::new("Re-import with these choices"))
                .on_disabled_hover_text(
                    "Nothing changed: edit the dot-bracket or untick a loop or lock.",
                )
                .clicked();
            open = ui
                .add_enabled(!changed, egui::Button::new(RichText::new("Open design").strong()))
                .on_disabled_hover_text("Re-import first, so the design written is the one shown.")
                .clicked();
        });
        self.json_button.show(ui, &dat, self.python.as_deref(), !changed);
        if reimport {
            self.opts = next;
            self.run();
        }
        open.then_some(Action::Open(dat))
    }

    fn input_label(&self) -> String {
        match &self.input {
            Input::Structure(p) => p.display().to_string(),
            Input::Oxrna { top, dat } => format!("{} + {}", top.display(), dat.display()),
        }
    }
}
