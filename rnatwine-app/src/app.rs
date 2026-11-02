//! The egui shell: the interactive viewer, its controls, and the panel reporting the metrics.
//!
//! 3D rendering goes through `egui_wgpu::CallbackTrait`: `prepare` uploads uniform and
//! instance buffers; `paint` records the draws. The side panel reports gap and twist error
//! per `FailureMode`, never a bare `formed`; the strain legend says **truss strain**.
//!
//! Long-form notes: docs/app.md

use std::sync::Arc;

use eframe::egui_wgpu;
use egui::{Color32, RichText};

use crate::build_draw::{self, ViewOptions};
use crate::drawstate::{DrawState, UploadDebt};
use crate::prefs::Prefs;
use crate::render::{DrawData, Renderer, SphereMode, Uniforms};
use crate::wgpu;
use rnatwine_core::config::{Config, Flags};
use rnatwine_core::model::AssemblySpec;
use rnatwine_run::assembly_ui::{self, Topology};
use rnatwine_run::camera::{framing_aspects, Camera, ViewPreset};
use rnatwine_run::colour::{self, palette, to_srgb8};
use rnatwine_run::discover::{self, Loadability, Scan};
use rnatwine_run::history::{self, History};
use rnatwine_run::knobs;
use rnatwine_run::loader::{self, Loaded};
use rnatwine_run::params;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::scene::{ColourMode, FailureMode, Scene};
use rnatwine_run::session::{
    self, AtomisticOutcome, DesignFiles, ExportSummary, SolveHandle, SolveOutcome, Solved,
};
use rnatwine_run::shown::Shown;

mod adjust;

/// A one-line description of a selected nucleotide.
/// A KL member reports gap and twist together, never a bare boolean.
fn describe_nucleotide(scene: &Scene, i: u32) -> String {
    let mut parts = vec![format!("nt {i}")];
    if let Some(v) = scene.strain.get(i as usize) {
        parts.push(format!("truss strain {v:.4}"));
    }
    if let Some(d) = scene.displacement_nm.get(i as usize) {
        parts.push(format!("moved {d:.4} nm"));
    }
    // Unmeasured is stated, not shown as zero: a chain end or a nucleotide next
    // to a strand break has no curvature triple.
    if scene.bend_unmeasured.get(i as usize).copied().unwrap_or(true) {
        parts.push("bend change unmeasured (chain end or strand break)".into());
    } else if let Some(b) = scene.bend_change_deg.get(i as usize) {
        parts.push(format!("bend change {b:.2} deg"));
    }
    if let Some(Some(k)) = scene.kl_of.get(i as usize) {
        if let Some(u) = scene.kl_units.get(*k as usize) {
            parts.push(format!("in {}", u.describe()));
        }
    }
    let n_clash = scene.clashes.iter().filter(|c| c.i == i as usize || c.j == i as usize).count();
    if n_clash > 0 {
        parts.push(format!("{n_clash} contact(s)"));
    }
    parts.join(" | ")
}

/// egui color from a linear RGB triple.
fn ui_colour(c: [f32; 3]) -> Color32 {
    let s = to_srgb8(c);
    Color32::from_rgb(s[0], s[1], s[2])
}

/// `s` cut to `n` characters with an ellipsis; the caller puts the full text on hover.
fn short(s: &str, n: usize) -> String {
    if s.chars().count() <= n {
        s.to_string()
    } else {
        format!("{}...", s.chars().take(n.saturating_sub(3)).collect::<String>())
    }
}

fn ui_hex(hex: u32) -> Color32 {
    ui_colour(colour::srgb_hex(hex))
}

/// State shared with the render callback. Lives in egui's paint-callback
/// resources so it survives across frames.
struct GpuState {
    renderer: Renderer,
    // No depth texture here: egui owns the render pass and its depth attachment.
    // The impostor shaders write `frag_depth` into that attachment.
}

/// The paint callback. Carries the frame's data by value — egui may run
/// `prepare` on a different thread than the update that produced it.
struct SceneCallback {
    data: Arc<DrawData>,
    uniforms: Uniforms,
    /// Whether the GPU still owes an upload of `data`. Only `prepare` clears it,
    /// after the upload completes.
    upload: UploadDebt,
}

impl egui_wgpu::CallbackTrait for SceneCallback {
    fn prepare(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        _screen: &egui_wgpu::ScreenDescriptor,
        _encoder: &mut wgpu::CommandEncoder,
        resources: &mut egui_wgpu::CallbackResources,
    ) -> Vec<wgpu::CommandBuffer> {
        let Some(state) = resources.get_mut::<GpuState>() else {
            // No GPU state yet: nothing uploaded, so the debt is left owed.
            // Clearing it here would leave the viewport empty until the
            // user interacts with it.
            return Vec::new();
        };
        state.renderer.set_uniforms(queue, &self.uniforms);
        if self.upload.is_owed() {
            state.renderer.upload(device, queue, &self.data);
            // Settled only after the upload it corresponds to has run.
            self.upload.settle();
        }
        Vec::new()
    }

    fn paint(
        &self,
        _info: egui::PaintCallbackInfo,
        pass: &mut wgpu::RenderPass<'static>,
        resources: &egui_wgpu::CallbackResources,
    ) {
        if let Some(state) = resources.get::<GpuState>() {
            state.renderer.draw(pass);
        }
    }
}

/// Which representation is on screen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Representation {
    /// The elastic model: one sphere per nucleotide.
    Coarse,
    /// Full atoms, drawn ball-and-stick. Available once an [`crate::atomistic::AtomSource`]
    /// is wired up; see that module.
    Atomistic,
}

pub struct RnatwineApp {
    loaded: Option<Loaded>,
    /// Error from the last load attempt, shown rather than swallowed.
    load_error: Option<String>,
    camera: Camera,
    view: ViewOptions,
    representation: Representation,
    selection: Option<u32>,
    /// The Adjust tab: length edits through pyFuRNAce, relaxed live.
    adjust: adjust::AdjustUi,
    /// Cached instance data; rebuilt only when the view options or selection
    /// change, never on a camera move.
    draw: Arc<DrawData>,
    /// Whether the instance data is current, and whether the GPU has it — deliberately
    /// two facts, not one boolean. See [`crate::drawstate`].
    draw_state: DrawState,
    /// The full-atom structures for the current run, one per geometry (relaxed and
    /// initial), each with the placement behind it and the key saying what it is a valid
    /// export of. Cleared on any new solve or run; switching representation or geometry
    /// must not re-solve or re-place, and neither must exporting a structure already built.
    atoms: session::PerGeometry<Box<session::ViewStructure>>,
    /// The running full-atom build, if any, and the geometry it is building.
    atomistic_job: Option<session::AtomisticHandle>,
    atomistic_geometry: session::Geometry,
    /// The import dialog, while open.
    import_ui: Option<crate::import_ui::ImportUi>,
    /// The Results tab's "Write pyFuRNAce .json", for an imported design.
    json_button: crate::import_ui::PyfurnaceJsonButton,
    /// "Write relaxed pyFuRNAce .json" on the Results tab.
    relaxed_json_button: crate::import_ui::PyfurnaceJsonButton,
    /// Why that build is running: to show, or to show and then write to this path.
    atomistic_intent: AtomisticIntent,
    /// The Relaxed / Initial switch moved while the full-atom view was on: rebuild next frame.
    atoms_restart: bool,
    /// Serial of the solve `solved` holds — the identity half of [`session::ExportKey`].
    /// Incremented for each completed solve, so a structure built under an earlier one
    /// can never satisfy a later one's key.
    solve_serial: u64,
    /// The multimer setup: copies, promoted connectors, topology, and the join list
    /// they generate.
    assembly: AssemblyState,
    /// The per-unit table of the last growth run, if any.
    growth: Option<Vec<rnatwine_run::session::GrowthStep>>,
    /// What a growth run would be asked to do.
    growth_params: rnatwine_run::session::GrowthParams,
    /// Dendrimer settings the growth parameters do not carry.
    dendrimer: crate::assemble::DendrimerUi,
    /// Which Assemble setup is showing.
    assemble_mode: crate::assemble::AssembleMode,
    /// The tube/sheet setup.
    lattice_ui: crate::assemble::LatticeUi,
    /// The loop table's UI state.
    loop_ui: crate::assemble::LoopTableUi,
    /// The Assemble tab has left its start screen for the loaded design.
    assemble_started: bool,
    /// The name typed for saving a setup.
    setup_name: String,
    /// Every declared loop of the loaded design with its resolved role.
    loops: Vec<rnatwine_core::model::loop_roles::LoopInfo>,
    /// What `loops` was resolved from; re-resolved when it changes.
    loops_sig: Option<String>,
    /// Why the loop roles could not be resolved.
    loops_error: Option<String>,
    /// The KL unit highlighted in the view (picked in the loop table or the view).
    highlight_kl: Option<u32>,
    /// What the viewport is drawing, for the line above it.
    shown: Option<Shown>,
    /// What was shown before a relax's live frames took over, restored when none was drawn.
    shown_before_live: Option<Shown>,
    /// The settings a running relax started under, for its result's line.
    job_settings: Option<String>,
    /// Live snapshots of the running relax already drawn, and when the last was.
    live_seen: usize,
    live_at: Option<std::time::Instant>,
    /// A relaxed scene is drawing the geometry its relax started from (`Scene::swap_geometry`).
    showing_start: bool,
    /// The drawing being built on a worker thread, when a design opens or on Reset.
    drawing: Option<DrawingJob>,
    /// Whether the Results tab shows the A/B comparison at all.
    compare_open: bool,
    /// How atoms are colored: CPK by element (default), or by the coarse view's
    /// [`ColourMode`] ramp, which lets a strain/shift map survive the switch.
    atom_colouring: crate::atomistic::AtomColouring,
    /// Multiplier on each element's van der Waals ball radius.
    atom_ball_scale: f32,
    /// Which fixture the load menu will open.
    pick: String,
    status: String,

    /// The design triple discovered from a file-dialog pick.
    files: Option<DesignFiles>,
    /// The reference design supplying a KL template, when this design has none.
    reference: Option<(std::path::PathBuf, std::path::PathBuf)>,
    /// The full solve result. `loaded` carries the scene the viewer draws;
    /// this carries the case and coordinates that export and save need.
    solved: Option<Box<Solved>>,
    /// The running solve, if any.
    job: Option<SolveHandle>,
    /// The flags the next solve will use.
    flags: Flags,
    /// The last export's four numbers, kept so the panel can show them after
    /// the modal dialog closes.
    last_export: Option<ExportSummary>,
    /// Atom count and bond-gap count from the last full-atom build.
    atomistic_note: Option<String>,
    /// Which side-panel tab is showing.
    tab: Tab,

    // ── the folder browser ─────────────────────────────────────────────
    /// The scanned folder, when one has been picked. This is the app's primary
    /// entry path; single-file opening is kept as a secondary one.
    scan: Option<Scan>,
    /// Remembered across launches, so the app reopens where the user left off.
    prefs: Prefs,
    /// The repository's design library, found once at startup ([`crate::prefs::repo_library`]).
    library: Option<std::path::PathBuf>,

    /// Every completed solve this session, bounded. A re-run adds to this; it never overwrites.
    history: History,
    /// The history entry the viewer is showing. Pinned against eviction.
    showing: Option<usize>,
    /// The other side of the A/B. `None` compares against the run before the one on screen.
    compare_with: Option<usize>,
    /// The validated state of the live flags: `None` when they are a config the
    /// reader would accept, `Some(reader's own message)` when not.
    flag_error: Option<String>,
    /// Which parameter groups are expanded.
    open_groups: std::collections::BTreeSet<knobs::Group>,
    /// Show only knobs that differ from the adopted path.
    only_changed: bool,
}

/// Why a full-atom build is running.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
enum AtomisticIntent {
    /// To put on screen.
    #[default]
    View,
    /// To put on screen and then write to this path. Export goes through the same
    /// build as the view, so a file is never a second run of the pipeline.
    Export(std::path::PathBuf),
}

/// The Assembly tab's state.
///
/// The controls are a convenience over `[[assembly.join]]`: `spec` is what a solve and a
/// saved config use, and a loaded file the two controls cannot express is kept verbatim
/// rather than rewritten. See [`rnatwine_run::assembly_ui`].
#[derive(Debug, Default)]
struct AssemblyState {
    /// Copies, promoted connectors, ring or chain.
    layout: assembly_ui::Layout,
    /// The join list in force. `None` is no `[assembly]` block at all, which is what
    /// every design has always done.
    spec: Option<AssemblySpec>,
    /// Set when `spec` came from a file whose joins the two controls cannot express —
    /// a branching topology, say. The file wins; moving a control replaces it.
    custom: bool,
    /// The connectors this design declares, and whether it already satisfies them.
    connectors: Vec<assembly_ui::Connector>,
    /// Which design `connectors` was read for. A design that declares none is still
    /// read once, not once per frame.
    read_for: Option<String>,
    /// Every problem found. Solving is refused while this is non-empty.
    errors: Vec<String>,
}

impl AssemblyState {
    /// Adopt the design's own connector list; drops any setup built on the old one.
    fn for_design(&mut self, files: &DesignFiles) {
        *self = Self {
            connectors: assembly_ui::connectors(files).unwrap_or_default(),
            read_for: Some(files.name.clone()),
            ..Self::default()
        };
    }

    /// Rebuild the join list from the controls.
    fn regenerate(&mut self) {
        self.custom = false;
        self.spec = self.layout.to_spec();
        self.revalidate();
    }

    /// Take a join list from a file, recovering the controls from it when they can
    /// express it.
    fn adopt(&mut self, spec: Option<AssemblySpec>) {
        match &spec {
            None => self.layout = assembly_ui::Layout::default(),
            Some(s) => match assembly_ui::infer(s) {
                Some(l) => {
                    self.layout = l;
                    self.custom = false;
                }
                None => {
                    self.layout.copies = s.copies;
                    self.custom = true;
                }
            },
        }
        self.spec = spec;
        self.revalidate();
    }

    /// Re-run the checks. Every problem, not just the first.
    fn revalidate(&mut self) {
        self.errors = match &self.spec {
            None => Vec::new(),
            Some(s) => assembly_ui::validate(s, &self.connectors, self.layout.topology),
        };
    }
}

/// The side panel's tabs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    /// The folder browser and single-design open, the KL template reference and the
    /// solve controls. The app's entry path.
    Designs,
    /// The adopted config and the tuned constants.
    Parameters,
    /// Copies joined by a list, a lattice (tube or sheet), or dendrimer growth.
    Assemble,
    /// Stem, dovetail and linker length edits through pyFuRNAce, relaxed as they are made.
    Adjust,
    /// The current run's metrics and loop table, this session's runs with an opt-in
    /// A/B, and saving and export.
    Results,
    /// Colour mode, visibility and framing.
    View,
}

impl RnatwineApp {
    /// Construct, registering the GPU state with egui's callback resources.
    ///
    /// # Panics
    /// If eframe was built without the wgpu backend.
    #[must_use]
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        // Dark by default, whatever the system theme: the palette is chosen against it. The
        // switch in the top bar changes it for the session.
        cc.egui_ctx.set_theme(egui::ThemePreference::Dark);
        let rs = cc.wgpu_render_state.as_ref().expect("eframe must be built with the wgpu backend");
        // The impostor path: see `render`'s module docs for the vertex-count
        // rationale behind the default.
        let renderer = Renderer::new(&rs.device, rs.target_format, SphereMode::Impostor);
        rs.renderer.write().callback_resources.insert(GpuState { renderer });

        let mut app = Self {
            loaded: None,
            load_error: None,
            camera: Camera::framing(
                &rnatwine_run::camera::Bounds::of(&[[-1.0; 3], [1.0; 3]]),
                42_f32.to_radians(),
            ),
            view: ViewOptions::default(),
            representation: Representation::Coarse,
            selection: None,
            adjust: adjust::AdjustUi::default(),
            draw: Arc::new(DrawData::default()),
            draw_state: DrawState::new(),
            atoms: session::PerGeometry::default(),
            atomistic_geometry: session::Geometry::Relaxed,
            atomistic_job: None,
            import_ui: None,
            json_button: crate::import_ui::PyfurnaceJsonButton::default(),
            relaxed_json_button: crate::import_ui::PyfurnaceJsonButton::default(),
            atomistic_intent: AtomisticIntent::View,
            atoms_restart: false,
            solve_serial: 0,
            assembly: AssemblyState::default(),
            growth: None,
            growth_params: rnatwine_run::session::GrowthParams::default(),
            dendrimer: crate::assemble::DendrimerUi::default(),
            assemble_mode: crate::assemble::AssembleMode::default(),
            lattice_ui: crate::assemble::LatticeUi::default(),
            loop_ui: crate::assemble::LoopTableUi::default(),
            assemble_started: false,
            setup_name: String::new(),
            loops: Vec::new(),
            loops_sig: None,
            loops_error: None,
            highlight_kl: None,
            shown: None,
            shown_before_live: None,
            job_settings: None,
            live_seen: 0,
            live_at: None,
            showing_start: false,
            drawing: None,
            compare_open: false,
            // Default colouring is the nucleotide ramp, not CPK, kept on the constant so it's
            // testable without a GPU.
            atom_colouring: crate::atomistic::ATOM_COLOURING_DEFAULT,
            atom_ball_scale: crate::atomistic::BALL_SCALE_DEFAULT,
            // Whatever `RNATWINE_DESIGNS` resolved first, or nothing.
            pick: loader::names().first().cloned().unwrap_or_default(),
            status: "no design loaded".into(),
            files: None,
            reference: None,
            solved: None,
            job: None,
            flags: Flags::adopted(),
            last_export: None,
            atomistic_note: None,
            tab: Tab::Designs,
            scan: None,
            prefs: Prefs::default(),
            library: None,
            history: History::new(),
            showing: None,
            compare_with: None,
            flag_error: None,
            // The KL groups open by default: closure is the primary objective.
            open_groups: [knobs::Group::KlRegisterPose, knobs::Group::BendingCurl]
                .into_iter()
                .collect(),
            only_changed: false,
        };

        // The last folder scanned, else the repository's design library. A remembered folder
        // that has since been deleted or unmounted is passed over silently.
        app.prefs = Prefs::load();
        app.library = crate::prefs::repo_library();
        let start =
            app.prefs.last_folder.clone().filter(|d| d.is_dir()).or_else(|| app.library.clone());
        if let Some(dir) = start {
            app.scan_folder(&dir, false);
        }
        app
    }

    /// Scan a folder and adopt the result as the browser's contents.
    ///
    /// `remember` false skips rewriting the preferences file, e.g. when reopening a folder already read from it.
    fn scan_folder(&mut self, dir: &std::path::Path, remember: bool) {
        let scan = discover::scan(dir);
        let n = scan.designs.len();
        let n_ref = scan.on_baked_default().len();
        let n_bad = scan
            .designs
            .iter()
            .filter(|d| matches!(d.loadability, Loadability::Blocked { .. }))
            .count();
        self.status = if n == 0 {
            format!(
                "{}: no designs found. A design is a .dat + _forces.txt + .txt triple, \
                 in the folder or one level below it.",
                dir.display()
            )
        } else {
            let mut s = format!("{}: {n} design(s)", dir.display());
            if n_ref > 0 {
                s.push_str(&format!(", {n_ref} needing a reference"));
            }
            if n_bad > 0 {
                s.push_str(&format!(", {n_bad} that will NOT build"));
            }
            if !scan.incomplete.is_empty() {
                s.push_str(&format!(", {} incomplete", scan.incomplete.len()));
            }
            s
        };
        if remember {
            self.prefs.last_folder = Some(scan.root.clone());
            self.prefs.save();
        }
        self.scan = Some(scan);
        self.load_error = None;
        self.tab = Tab::Designs;
    }

    /// Open the folder picker. **This is the app's front door.**
    fn open_folder_dialog(&mut self) {
        let mut dlg = rfd::FileDialog::new().set_title("Choose a folder of RNA origami designs");
        // Start where the user last was, else in the repository's library, not at the
        // process working directory.
        let start =
            self.prefs.last_folder.clone().filter(|p| p.is_dir()).or_else(|| self.library.clone());
        if let Some(d) = start {
            dlg = dlg.set_directory(d);
        }
        if let Some(p) = dlg.pick_folder() {
            self.scan_folder(&p, true);
        }
    }

    /// Adopt a design from the browser, wiring up its reference if it needs one.
    /// The reference decision is made here, from the scan, rather than left for `build_case` to fail on.
    fn adopt_from_browser(&mut self, name: &str) {
        let Some(scan) = &self.scan else { return };
        let Some(d) = scan.get(name) else { return };
        let files = d.files.clone();

        match &d.loadability {
            Loadability::Blocked { reason } => {
                self.load_error = Some(format!(
                    "{name} will not build: {reason}\n\nThis is a defect in the export, \
                     not something a reference design can fix."
                ));
                self.status = format!("{name}: unusable");
                return;
            }
            // A self-contained template family (the default motif, or a deposited
            // family) reads no reference design. Under the coarse family the scan's
            // template chain decides: the design's own closed loop, or the baked
            // default, and the status line reports which.
            Loadability::Ready(t) => {
                if self.flags.kl_template_source.is_self_contained() {
                    self.reference = None;
                    self.status = format!(
                        "{name}: loaded. kl_template_source = {} — no reference design is \
                         read.",
                        self.flags.kl_template_source.as_str()
                    );
                } else if t.is_baked_default() && self.reference.is_some() {
                    self.status =
                        format!("{name}: loaded. Coarse template from the reference you picked.");
                } else if t.is_baked_default() {
                    self.reference = None;
                    self.status = format!(
                        "{name}: loaded. No closed loop of its own, so it uses the BAKED 3HT \
                         MOTIF (built-in default). Override in Parameters or with a reference \
                         design if you have a better motif."
                    );
                } else {
                    self.reference = None;
                    self.status = format!("{name}: loaded. KL template from {}", t.label());
                }
            }
        }

        let cleared = self.forget_design(&files.name);
        if !cleared.is_empty() {
            self.status.push_str(&cleared);
        }
        self.files = Some(files);
        self.prefs.last_design = Some(name.to_string());
        self.prefs.save();
        self.draw_on_open();
    }

    /// The folder browser. Every row states size, declared KL count, and whether a
    /// reference is needed, before the click.
    fn browser_panel(&mut self, ui: &mut egui::Ui) {
        // Captured before the row closures borrow `self`.
        let self_contained = self.flags.kl_template_source.is_self_contained();
        ui.horizontal(|ui| {
            if ui
                .button(RichText::new("Open folder...").strong())
                .on_hover_text("Point at a directory of designs. Scanned one level deep.")
                .clicked()
            {
                self.open_folder_dialog();
            }
            if let Some(lib) = self.library.clone() {
                if ui
                    .button("Library")
                    .on_hover_text(format!(
                        "Open the repository's design library, with its saved setups: {}",
                        lib.display()
                    ))
                    .clicked()
                {
                    self.scan_folder(&lib, true);
                }
            }
            if let Some(s) = &self.scan {
                let root = s.root.clone();
                if ui.button("Rescan").on_hover_text("Re-read the folder from disk").clicked() {
                    self.scan_folder(&root, false);
                }
            }
        });

        let Some(scan) = &self.scan else {
            ui.separator();
            ui.label(
                "No folder open. Choose a directory containing PyfuRNAce exports — either \
                 one design per subdirectory, or several side by side in one directory. \
                 Both layouts are scanned.",
            );
            return;
        };

        ui.separator();
        ui.label(RichText::new(scan.root.display().to_string()).monospace().small());
        ui.label(format!(
            "{} design(s), {} incomplete, {} director{} scanned in {:.3} s",
            scan.designs.len(),
            scan.incomplete.len(),
            scan.dirs_scanned,
            if scan.dirs_scanned == 1 { "y" } else { "ies" },
            scan.elapsed_s
        ));

        let n_ref = scan.on_baked_default().len();
        if n_ref > 0 {
            ui.colored_label(
                ui_hex(palette::AMBER),
                format!(
                    "{n_ref} design(s) have no formed kissing loop of their own, so a coarse \
                     template has nothing in them to lift from. TWO ROUTES, and this app \
                     picks neither: a deposited template (no reference design needed), or a \
                     coarse template lifted off a sibling you choose."
                ),
            );
            ui.label(
                RichText::new(
                    "The choice changes the answer: coarse and deposited give materially \
                     different KL twist errors on the same design, and neither is a \
                     substitute for the other.",
                )
                .small()
                .italics(),
            );
            // The deposited route is one combo away, so the panel points at it.
            ui.horizontal(|ui| {
                ui.label(RichText::new("current:").small());
                ui.label(
                    RichText::new(format!(
                        "kl_template_source = {}",
                        self.flags.kl_template_source.as_str()
                    ))
                    .small()
                    .monospace(),
                );
                if !self.flags.kl_template_source.is_self_contained()
                    && ui
                        .small_button("switch to deposited")
                        .on_hover_text(
                            "Sets kl_template_source = deposited, which needs no reference \
                             design. Rebuilds the case, not only the solve.",
                        )
                        .clicked()
                {
                    knobs::set_template_source(&mut self.flags, "deposited");
                    self.reference = None;
                    self.solved = None;
                }
            });
        }

        ui.separator();
        // Collected first: the row buttons borrow `self` mutably.
        let rows: Vec<(String, String, String, Loadability, bool, String)> = scan
            .designs
            .iter()
            .map(|d| {
                let size = format!("{} nt", d.n_nt);
                let kl = format!(
                    "{} KL declared, {} closed{}{}",
                    d.n_declared_kl,
                    d.n_closed_kl,
                    if d.has_top { "" } else { ", no .top" },
                    if d.has_placeholders { ", N/K placeholders" } else { "" }
                );
                let current = self.prefs.last_design.as_deref() == Some(d.name.as_str());
                // Override candidates, not requirements - non-empty only for a
                // design resolving to the baked default.
                let refs =
                    d.references.iter().map(|r| r.name.as_str()).collect::<Vec<_>>().join(", ");
                (d.name.clone(), size, kl, d.loadability.clone(), current, refs)
            })
            .collect();

        let mut clicked: Option<String> = None;
        egui::ScrollArea::vertical().max_height(420.0).show(ui, |ui| {
            for (name, size, kl, load, current, refs) in &rows {
                ui.group(|ui| {
                    ui.horizontal(|ui| {
                        let label = if *current {
                            RichText::new(format!("* {name}")).strong()
                        } else {
                            RichText::new(name).strong()
                        };
                        ui.label(label);
                        ui.label(RichText::new(size).monospace());
                    });
                    ui.label(RichText::new(kl).small());
                    match load {
                        // Every ready design resolves to a KL template and the row names it; a design
                        // on the built-in default template is shown the same as any other.
                        Loadability::Ready(t) => {
                            // The scan resolves the COARSE family's template chain: this
                            // design's own closed loop, a sibling's, else the baked 3HT
                            // motif. Under a self-contained family none of that is in
                            // use - the template is the deposited motif for every design,
                            // and naming a closed loop here describes a chain the run
                            // will not take. It read as the template switching per
                            // design when it never varies.
                            if self_contained {
                                // Nothing per-design to say: the template is the same
                                // for every one of them, and the family is already on
                                // the Parameters tab.
                                ui.colored_label(ui_hex(palette::BLUE), "ready");
                            } else {
                                ui.colored_label(
                                    ui_hex(palette::BLUE),
                                    format!("ready — KL template from {}", t.label()),
                                );
                                if t.is_baked_default() && !refs.is_empty() {
                                    ui.label(
                                        RichText::new(format!("override available from: {refs}"))
                                            .small()
                                            .weak(),
                                    )
                                    .on_hover_text(
                                        "The baked 3HT motif is the default and needs nothing. \
                                     A sibling's formed loop is an alternative if you have \
                                     reason to prefer one — nothing measured says which \
                                     sibling is right, so none is picked for you.",
                                    );
                                }
                            }
                        }
                        Loadability::Blocked { reason } => {
                            ui.colored_label(
                                ui_hex(palette::RED),
                                format!("WILL NOT BUILD — {reason}"),
                            );
                        }
                    }
                    let enabled = !matches!(load, Loadability::Blocked { .. });
                    if ui
                        .add_enabled(enabled, egui::Button::new("Load"))
                        .on_disabled_hover_text("This export cannot be built at all.")
                        .clicked()
                    {
                        clicked = Some(name.clone());
                    }
                });
            }

            if !scan.incomplete.is_empty() {
                ui.separator();
                ui.label(
                    RichText::new("Incomplete — reported rather than skipped")
                        .strong()
                        .color(ui_hex(palette::AMBER)),
                );
                for i in &scan.incomplete {
                    ui.label(RichText::new(i.line()).small().monospace());
                }
            }
        });

        if let Some(name) = clicked {
            self.adopt_from_browser(&name);
            self.tab = Tab::Designs;
        }
    }

    /// Open a file dialog and adopt whatever design the pick belongs to.
    /// Any one file of the triple works; [`DesignFiles::discover`] finds the rest.
    fn open_dialog(&mut self) {
        let Some(p) = rfd::FileDialog::new()
            .add_filter("oxDNA configuration", &["dat"])
            .add_filter("any design file", &["dat", "txt", "top"])
            .set_title("Open a design (pick any file of the triple)")
            .pick_file()
        else {
            return;
        };
        self.adopt(&p);
    }

    /// Pick a structure or an oxRNA configuration and open the import dialog on it.
    fn import_dialog(&mut self) {
        let Some(p) = rfd::FileDialog::new()
            .add_filter("PDB or mmCIF", &["pdb", "cif", "mmcif", "ent"])
            .add_filter("oxRNA configuration (a .top beside it)", &["dat", "oxdna"])
            .set_title("Import a structure")
            .pick_file()
        else {
            return;
        };
        match rnatwine_run::import::Input::from_paths(&[p]) {
            Ok(input) => {
                let mut d = crate::import_ui::ImportUi::start(input);
                d.python.clone_from(&self.prefs.pyfurnace_python);
                self.import_ui = Some(d);
            }
            Err(e) => {
                self.load_error = Some(format!("{e:#}"));
                self.status = "import failed".into();
            }
        }
    }

    fn adopt(&mut self, path: &std::path::Path) {
        match DesignFiles::discover(path) {
            Ok(f) => {
                let seq = f.sequence();
                let mut s = format!("{}: loaded", f.name);
                if f.top.is_none() {
                    // Normal, not an error — some designs ship without a .top.
                    s.push_str(" (no .top; the sequence comes from the .txt or a random draw)");
                } else if f.has_placeholders() {
                    s.push_str(&format!(
                        " ({} nt, sequence carries N/K placeholders — an export draws a \
                         RANDOM pair-consistent sequence)",
                        seq.len()
                    ));
                }
                s.push_str(&self.forget_design(&f.name));
                self.status = s;
                self.files = Some(f);
                self.load_error = None;
                self.draw_on_open();
            }
            Err(e) => {
                self.load_error = Some(format!("{e:#}"));
                self.status = "load failed".into();
            }
        }
    }

    /// Start the solve on a worker thread. Also the re-run path (same call with
    /// different `self.flags`); the previous result lives in [`Self::history`].
    /// Refuses to start when the live flags would not round-trip through the config reader.
    fn start_solve(&mut self) {
        let Some(f) = self.files.clone() else { return };
        if self.job.is_some() {
            return;
        }
        if let Some(e) = knobs::validate(&self.flags).err() {
            self.flag_error = Some(e.clone());
            self.load_error = Some(format!(
                "not solving: these flags are not a config the reader would accept — {e}"
            ));
            self.tab = Tab::Parameters;
            return;
        }
        if !self.assembly.errors.is_empty() {
            self.load_error = Some(format!(
                "not solving: this assembly setup is contradictory — {}",
                self.assembly.errors.join("; ")
            ));
            self.tab = Tab::Assemble;
            return;
        }
        let assembly = self.assembly.spec.clone();
        if self.refuse_undecided(assembly.as_ref()) {
            return;
        }
        self.spawn_solve(f, assembly);
    }

    /// Spawn a solve of `assembly` (`None`: the tile alone) under the current flags.
    fn spawn_solve(&mut self, f: DesignFiles, assembly: Option<AssemblySpec>) {
        self.status = match &assembly {
            None => format!("solving {} ({})...", f.name, knobs::arm_label(&self.flags)),
            Some(a) => {
                format!("solving {} x{} ({})...", f.name, a.copies, knobs::arm_label(&self.flags))
            }
        };
        self.load_error = None;
        self.job = Some(SolveHandle::spawn_assembled(
            f,
            self.flags.clone(),
            self.reference.clone(),
            assembly,
        ));
    }

    /// Spawn a GROWTH run: units added one at a time, relaxed between.
    ///
    /// Unlike a solve this needs no join list - growth PRODUCES one - so the assembly
    /// panel's setup is not consulted and its errors do not block it.
    fn start_growth(&mut self) {
        let Some(f) = self.files.clone() else { return };
        if self.job.is_some() {
            return;
        }
        if let Some(e) = knobs::validate(&self.flags).err() {
            self.flag_error = Some(e.clone());
            self.load_error = Some(format!(
                "not growing: these flags are not a config the reader would accept - {e}"
            ));
            self.tab = Tab::Parameters;
            return;
        }
        if self.refuse_undecided(None) {
            return;
        }
        let g = self.growth_params.clone();
        self.status = format!(
            "growing {} to {} copies, seed {}, density weight {:.2} ({})...",
            f.name,
            if g.copies == 0 { "unlimited".to_string() } else { g.copies.to_string() },
            g.seed,
            g.density_weight,
            knobs::arm_label(&self.flags)
        );
        self.load_error = None;
        self.job = Some(SolveHandle::spawn_grown(f, self.flags.clone(), self.reference.clone(), g));
    }

    /// Show a recorded run in the viewer.
    ///
    /// Rebuilds the scene from the stored coordinates and report, reusing the case
    /// from the current `solved` (valid only until `History::clear` runs on design
    /// change). A run whose coordinates do not fit the current case is refused.
    fn show_run(&mut self, id: usize) {
        let Some(e) = self.history.get(id).cloned() else {
            return;
        };
        let Some(s) = self.solved.as_mut() else {
            return;
        };
        if e.pos.len() != s.case.pos_built.len() {
            self.load_error = Some(format!(
                "run #{id} has {} vertices and the loaded design builds {} — it was solved \
                 against a different topology and cannot be drawn against this one",
                e.pos.len(),
                s.case.pos_built.len()
            ));
            return;
        }
        // Strain is re-evaluated at this run's coordinates, not carried over from the
        // previous run on screen. `energy_gradient_full` takes `&mut self` for scratch
        // buffers but is otherwise a pure function of the positions.
        let eg = s.case.model.energy_gradient_full(&e.pos, true, false);
        let per_vertex = eg.per_vertex.clone().unwrap_or_default();
        let scene = rnatwine_run::scene::build_scene(
            &e.design,
            &s.case,
            &e.pos,
            &e.report,
            eg.energy,
            &per_vertex,
            &[],
        );
        self.status = format!("showing run #{} — {}", e.id, e.arm);
        let copies = s.case.assembly.as_ref().map_or(1, |a| a.copies);
        self.showing_start = false;
        self.shown =
            Some(Shown::Relaxed { run: e.id, copies, settings: None, quick: e.flags.quick_start });
        self.loaded = Some(Loaded { scene, build_s: e.build_s, solve_s: e.solve_s });
        self.showing = Some(id);
        self.selection = None;
        self.draw_state.mark_dirty();
        // Cached atoms describe the previous run's geometry, so they are dropped.
        // Not rebuilt here: atomistic geometry is only reachable against the current
        // solve's `solved.pos`, not this history entry's `e.pos`. The atomistic view
        // falls back to coarse until this run is re-solved.
        self.atoms.clear();
        if self.representation == Representation::Atomistic {
            self.representation = Representation::Coarse;
            self.status.push_str(
                "  [coarse view: full atoms are built against the live solve's \
                 coordinates, not a stored run's]",
            );
        }
    }

    /// Adopt a finished solve: scene, history entry, caches, tab.
    ///
    /// Shared by a plain solve and by a growth run, so a grown structure cannot end up
    /// half-adopted - showing new geometry against the previous run's metrics, say.
    fn adopt_solved(&mut self, s: Box<rnatwine_run::session::Solved>) {
        self.adjust_note_solved(&s);
        let scene = rnatwine_run::scene::build_scene(
            &s.files.name,
            &s.case,
            &s.pos,
            &s.report,
            s.energy,
            &s.per_vertex,
            &[],
        );
        // An Adjust relax keeps the view where it is: the camera follows the scene into its
        // new frame. Any other relax frames the result.
        let adjusting = std::mem::take(&mut self.adjust.relaxing);
        let followed = adjusting
            && self.loaded.as_ref().is_some_and(|old| {
                old.scene.n_nt == scene.n_nt
                    && rnatwine_run::adjust::scene_motion(
                        &old.scene.pos,
                        &scene.pos,
                        (0..scene.n_nt).map(|i| (i, i)),
                    )
                    .map(|(r, t)| self.camera.follow(r, t))
                    .is_some()
            });
        if !followed {
            self.camera = Camera::framing(&scene.bounds, 42_f32.to_radians());
        }

        // Recorded before adopting, so the previous run survives this one. The
        // flags recorded are `s.flags` — the set this solve actually ran under,
        // not the live ones, which may have since been edited.
        let entry = history::Entry {
            id: 0,
            design: s.files.name.clone(),
            arm: knobs::arm_label(&s.flags),
            adopted: knobs::is_adopted(&s.flags),
            flags: s.flags.clone(),
            pos: s.pos.clone(),
            pos_built: s.case.pos_built.clone(),
            report: s.report.clone(),
            energy: s.energy,
            build_s: s.build_s,
            solve_s: s.solve_s,
        };
        let previous = self.history.latest().map(|e| e.id);
        let id = self.history.push(entry, self.showing);

        self.status = format!(
            "{}: run #{id} ({}) — built in {:.2} s, solved in {:.2} s. {} run(s) kept.",
            s.files.name,
            knobs::arm_label(&s.flags),
            s.build_s,
            s.solve_s,
            self.history.len()
        );
        let copies = s.case.assembly.as_ref().map_or(1, |a| a.copies);
        // Whether the start-up stages were skipped: the header calls the result approximate.
        let quick = s.state.quick_start;
        self.loaded = Some(Loaded { scene, build_s: s.build_s, solve_s: s.solve_s });
        self.solved = Some(s);
        let settings = self.job_settings.take();
        self.end_live("done", 0);
        self.showing_start = false;
        self.shown = Some(Shown::Relaxed { run: id, copies, settings, quick });
        // A structure built against an earlier solve can never satisfy this
        // one's export key, whatever else happens to match.
        self.solve_serial += 1;
        self.showing = Some(id);
        // The A/B is opt-in: a new run never switches it on. `previous` only offers the
        // last run as the one-click comparison in the runs list.
        let _ = previous;
        if !adjusting {
            self.selection = None;
        }
        self.draw_state.mark_dirty();
        // These atoms belong to the previous coordinates; dropping the cache stops
        // the atomistic view showing the last run's geometry under this run's metrics.
        self.atoms.clear();
        // Fall back to the coarse view: a full-atom rebuild costs several times the
        // solve it follows. The view is one click away, and Export builds its own atoms.
        if self.representation == Representation::Atomistic {
            self.representation = Representation::Coarse;
            self.atomistic_note = Some(
                "Switched to the coarse view for this run — the atomistic rebuild \
                     costs several times the solve. Pick Atomistic again to rebuild it."
                    .to_string(),
            );
        }
        if !adjusting {
            self.tab = Tab::Results;
        }
        self.job = None;
    }

    /// Drain the worker. Called once per frame.
    fn poll_solve(&mut self) {
        let Some(job) = &mut self.job else { return };
        // Keep repainting while a solve runs, or the progress readout freezes at
        // whatever the last input event left on screen.
        let outcome = job.poll();
        let last = job.last;
        let search = job.search();
        if self.job_settings.is_none() {
            // The first frame after the relax started: nothing could have changed in between.
            self.job_settings = Some(self.settings_sig());
        }
        match outcome {
            None => {
                if let Some(p) = last {
                    let now = format!(
                        "iteration {}, E = {:.6}, |grad|inf = {:.3e}",
                        p.n_iter, p.energy, p.grad_inf
                    );
                    self.status = match search {
                        Some(s) => format!("{}  |  {now}", s.line()),
                        None => format!("solving: {now}"),
                    };
                }
                self.live_update();
            }
            Some(SolveOutcome::Done(s)) => self.adopt_solved(s),
            Some(SolveOutcome::Cancelled { n_iter }) => {
                self.adjust.relaxing = false;
                self.end_live("canceled", n_iter);
                // No geometry, and the panel says so rather than showing the previous
                // result as though it were this run's.
                self.status = format!(
                    "CANCELED after {n_iter} iterations. No result: the iterate reached is \
                     not a minimum and has not been scored."
                );
                self.job = None;
            }
            Some(SolveOutcome::Failed(e)) => {
                self.adjust.relaxing = false;
                self.end_live("failed", last.map_or(0, |p| p.n_iter));
                self.load_error = Some(e);
                self.status = "solve FAILED".into();
                self.job = None;
            }
            Some(SolveOutcome::Grew(g)) => {
                let g = *g;
                // Growth PRODUCED this connectivity, so it becomes the live join list:
                // the panel and the structure on screen then describe the same assembly,
                // and Export writes something reproducible. `infer` fails for a tree,
                // which is not an error - it is what `custom` is for.
                self.assembly.spec = Some(g.spec.clone());
                self.assembly.custom = true;
                if let Some(l) = assembly_ui::infer(&g.spec) {
                    self.assembly.layout = l;
                    self.assembly.custom = false;
                }
                let mut deg: std::collections::BTreeMap<usize, usize> =
                    std::collections::BTreeMap::new();
                for j in &g.spec.joins {
                    *deg.entry(j.a.copy).or_insert(0) += 1;
                    *deg.entry(j.b.copy).or_insert(0) += 1;
                }
                let branch = deg.values().filter(|&&d| d >= 3).count();
                let tips = deg.values().filter(|&&d| d == 1).count();
                let (n, njoin) = (g.spec.copies, g.spec.joins.len());
                let stopped = g.stopped.clone();
                self.growth = Some(g.steps.clone());
                self.adopt_solved(Box::new(g.solved));
                // Written AFTER adoption, which sets its own status: a chain is called a
                // chain, because a viewer cannot tell one from a tree by eye at this size.
                self.status = format!(
                    "grew {n} copies: {njoin} join(s), {branch} branch point(s), \
                     {tips} tip(s){}. {stopped}",
                    if branch == 0 { "  [A CHAIN, not a tree]" } else { "" }
                );
            }
            Some(SolveOutcome::NothingToGrow) => {
                self.end_live("stopped", 0);
                self.status = "this design has no self-complementary free arm to grow \
                               through: growth needs a half-declared loop whose own \
                               sequence is palindromic"
                    .into();
                self.job = None;
            }
        }
    }

    /// The design panel: pick files, see what was found, solve, save, export.
    fn design_panel(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            if ui.button(RichText::new("Open folder...").strong()).clicked() {
                self.open_folder_dialog();
            }
            // Opening one file of a triple works directly, without needing a folder
            // of its peers.
            if ui
                .button("Open single design...")
                .on_hover_text("Pick any one file of a .dat / _forces.txt / .txt triple.")
                .clicked()
            {
                self.open_dialog();
            }
            if ui
                .button("Import structure...")
                .on_hover_text(
                    "Read a PDB or mmCIF, or an oxRNA .top + .dat, into a design: pairs, loops and \
                     locks inferred for you to accept or decline, then opened.",
                )
                .clicked()
            {
                self.import_dialog();
            }
        });
        // The registry picker. Empty unless `RNATWINE_DESIGNS` names a folder of
        // designs; the folder browser above is the way in otherwise.
        let known = loader::names();
        ui.horizontal(|ui| {
            if known.is_empty() {
                ui.label("No design registry.")
                    .on_hover_text(rnatwine_core::registry::skip_notice("the fixture picker"));
                return;
            }
            egui::ComboBox::from_id_salt("fixture").selected_text(&self.pick).show_ui(ui, |ui| {
                for f in &known {
                    ui.selectable_value(&mut self.pick, f.clone(), f);
                }
            });
            if ui.button("Open fixture").clicked() {
                if let Some((dat, _, _, refs)) = loader::paths(&self.pick.clone()) {
                    self.reference = refs;
                    self.adopt(&dat);
                } else {
                    self.status = format!("{}: no longer in the registry", self.pick);
                }
            }
        });

        let Some(f) = self.files.clone() else {
            ui.label(
                "No design. Open a folder and pick one from the Browser tab, or open any \
                 single file of a .dat / _forces.txt / .txt triple.",
            );
            return;
        };

        ui.separator();
        ui.heading(&f.name);
        egui::Grid::new("files").striped(true).show(ui, |ui| {
            for (label, p) in [
                ("coordinates (.dat)", Some(f.dat.clone())),
                ("mutual traps (_forces.txt)", Some(f.forces.clone())),
                ("structure (.txt)", Some(f.txt.clone())),
                ("topology (.top)", f.top.clone()),
            ] {
                ui.label(label);
                match p {
                    Some(p) => {
                        let name = p.file_name().map(|s| s.to_string_lossy().into_owned());
                        ui.label(name.unwrap_or_default());
                    }
                    None => {
                        ui.colored_label(
                            ui_hex(palette::AMBER),
                            "absent — normal; sequence falls back to the .txt or a random draw",
                        );
                    }
                }
                ui.end_row();
            }
        });
        if f.has_placeholders() {
            ui.colored_label(
                ui_hex(palette::AMBER),
                "The sequence carries N/K placeholders. An export draws a RANDOM \
                 pair-consistent sequence — a different molecule from a designed one.",
            );
        }

        // Which design supplied the KL template is shown, never left implicit: it
        // sets the rest geometry every open loop is closed against.
        ui.separator();
        ui.heading("KL template");
        match &self.reference {
            Some((rd, _)) => {
                let name = rd
                    .file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_else(|| rd.display().to_string());
                ui.colored_label(
                    ui_hex(palette::AMBER),
                    format!("from the REFERENCE design {name}"),
                );
                ui.label(
                    RichText::new(format!(
                        "This design has no formed kissing loop of its own, so its open \
                         loops are closed against {name}'s geometry. Changing the \
                         reference changes the template and therefore the result.\n{}",
                        rd.display()
                    ))
                    .small()
                    .italics(),
                );
                if ui.button("Choose a different reference...").clicked() {
                    if let Some(p) = rfd::FileDialog::new()
                        .add_filter("oxDNA configuration", &["dat"])
                        .set_title("Reference design (.dat) supplying the KL template")
                        .pick_file()
                    {
                        let txt = p.with_extension("txt");
                        if txt.exists() {
                            self.reference = Some((p, txt));
                            self.solved = None;
                            self.status = "reference changed; solve again".into();
                        } else {
                            self.load_error = Some(format!(
                                "the reference needs both {} and its sibling .txt; {} is \
                                 absent",
                                p.display(),
                                txt.display()
                            ));
                        }
                    }
                }
                if ui.button("Clear the reference").clicked() {
                    self.reference = None;
                    self.solved = None;
                    self.status =
                        "reference cleared — a design with no formed KL will now fail to build"
                            .into();
                }
            }
            None => {
                ui.label(
                    RichText::new(
                        "self-sourced: build_case takes the template from this design's own \
                         first closed kissing loop, or from a closed helix in its \
                         dot-bracket structure.",
                    )
                    .small(),
                );
            }
        }

        ui.separator();
        // Which parameters the next run will use, stated where the button is.
        let arm = knobs::arm_label(&self.flags);
        if knobs::is_adopted(&self.flags) {
            ui.label(RichText::new("parameters: adopted path").small());
        } else {
            ui.colored_label(ui_hex(palette::AMBER), format!("parameters: {arm}"));
        }
        ui.horizontal(|ui| {
            let running = self.job.is_some();
            let ok = self.flag_error.is_none();
            let first = self.history.is_empty();
            let label = self.relax_label();
            if ui
                .add_enabled(!running && ok, egui::Button::new(label))
                .on_disabled_hover_text(if running {
                    "A solve is already running."
                } else {
                    "The parameters are not a config the reader would accept — see the \
                     Parameters tab."
                })
                .on_hover_text(
                    "The same as the Relax button at the top: relaxes what the Assemble tab is \
                     set up for. Every result is kept in the runs list in Results.",
                )
                .clicked()
            {
                self.start_relax();
            }
            if !first {
                ui.label(
                    RichText::new(format!("{} run(s) kept this session", self.history.len()))
                        .small()
                        .weak(),
                );
            }
            if let Some(job) = &self.job {
                if ui.add_enabled(!job.cancelling(), egui::Button::new("Cancel")).clicked() {
                    job.cancel();
                }
                if job.cancelling() {
                    ui.label("stopping at the next iterate...");
                }
            }
        });
        if let Some(job) = &self.job {
            if let Some(s) = job.search() {
                ui.label(s.line());
                for d in &s.done {
                    let what = match d.abandoned {
                        Some(r) => format!("abandoned after the rigid-body drive ({r:.1}x)"),
                        None => format!(
                            "E {:>12.3}{}",
                            d.energy,
                            if d.converged { "" } else { "  (stalled)" }
                        ),
                    };
                    ui.label(
                        RichText::new(format!("  {}. {:<36} {what}", d.k, d.label))
                            .monospace()
                            .small(),
                    );
                }
            }
            if let Some(p) = job.last {
                ui.label(format!(
                    "iteration {}  E = {:.6}  |grad|inf = {:.3e}  ({} evaluations)",
                    p.n_iter, p.energy, p.grad_inf, p.n_fev
                ));
            }
            ui.label(
                RichText::new(format!(
                    "{} live-geometry snapshots taken. A mid-solve preview is NOT a result: \
                     the iterate is not a minimum and has not been scored.",
                    job.n_snapshots()
                ))
                .small()
                .italics(),
            );
            ui.spinner();
        }
    }

    /// Saving the run and exporting structures: the Results tab.
    fn export_panel(&mut self, ui: &mut egui::Ui) {
        // An imported design's pyFuRNAce blueprint needs no relax, only the design.
        let import = self
            .files
            .as_ref()
            .map(|f| f.dat.clone())
            .filter(|d| rnatwine_run::blueprint::manifest_path(d).is_some());
        if let Some(dat) = import {
            ui.heading("pyFuRNAce blueprint");
            let python = self.prefs.pyfurnace_python.clone();
            self.json_button.show(ui, &dat, python.as_deref(), true);
            ui.separator();
        }
        let Some(solved) = &self.solved else {
            ui.label("Nothing to save or export yet.");
            return;
        };
        ui.heading("Save and export");
        if ui.button("Save run (.rtrun)").clicked() {
            if let Some(p) = rfd::FileDialog::new()
                .add_filter("RNAtwine run", &["rtrun"])
                .set_file_name(format!("{}.rtrun", solved.files.name))
                .save_file()
            {
                match solved.to_runfile(self.reference.clone()).save(&p) {
                    Ok(()) => self.status = format!("run saved to {}", p.display()),
                    Err(e) => self.load_error = Some(format!("{e:#}")),
                }
            }
        }
        if ui.button("Load run (.rtrun)").clicked() {
            if let Some(p) =
                rfd::FileDialog::new().add_filter("RNAtwine run", &["rtrun"]).pick_file()
            {
                match RunFile::load(&p) {
                    Ok(r) => {
                        self.status = format!(
                            "{}: {} nt, E = {:.6}, {} — reloaded WITHOUT re-solving",
                            r.design,
                            r.summary.n_nt,
                            r.summary.energy,
                            r.summary.termination_label()
                        );
                    }
                    Err(e) => self.load_error = Some(format!("{e:#}")),
                }
            }
        }
        if ui.button("Write relaxed .dat").clicked() {
            if let Some(p) = rfd::FileDialog::new()
                .add_filter("oxDNA configuration", &["dat"])
                .set_file_name(format!("{}.relaxed.dat", solved.files.name))
                .save_file()
            {
                match session::write_relaxed_dat(solved, &p) {
                    Ok(top) => {
                        self.status = match top {
                            Some(t) => format!(
                                "relaxed .dat written to {}, its topology to {}",
                                p.display(),
                                t.display()
                            ),
                            None => format!("relaxed .dat written to {}", p.display()),
                        };
                    }
                    Err(e) => self.load_error = Some(format!("{e:#}")),
                }
            }
        }
        {
            let python = self.prefs.pyfurnace_python.clone();
            self.relaxed_json_button.show_relaxed(ui, solved, python.as_deref());
        }
        // Writes the structure the 3D view already holds when that structure is
        // current, and otherwise builds one and writes that. Either way the pipeline
        // runs at most once per set of coordinates, not once per button.
        // The wording only, so it reads the cheap fact. The authoritative check — the
        // key, which re-resolves the sequence from disk — runs once, in
        // `start_atomistic`, not once per frame.
        let cached = self.atoms.get(self.atoms_geometry()).is_some();
        ui.label(
            RichText::new(format!(
                "atoms from the {} geometry (the Relaxed / Initial switch on the top bar)",
                geometry_word(self.atoms_geometry())
            ))
            .small(),
        );
        let export = ui
            .button(format!("Export full-atom PDB ({})", geometry_word(self.atoms_geometry())))
            .on_hover_text(if cached {
                "A full-atom structure is built for this run, so this writes it \
                 directly — no second pipeline run — unless it has gone stale."
            } else {
                "Builds the full-atom structure, shows it, and writes it. Progress is \
                 reported while it runs."
            })
            .clicked();
        if export {
            let name = solved.files.name.clone();
            if let Some(p) = rfd::FileDialog::new()
                .add_filter("PDB", &["pdb"])
                .set_file_name(match self.atoms_geometry() {
                    session::Geometry::Built => format!("{name}.initial.pdb"),
                    session::Geometry::Relaxed => format!("{name}.pdb"),
                })
                .save_file()
            {
                self.start_atomistic(AtomisticIntent::Export(p));
            }
        }
        if let Some(e) = &self.last_export {
            ui.separator();
            // All four numbers together: a torn backbone has the same atom count as a
            // correct structure.
            egui::Grid::new("export").striped(true).show(ui, |ui| {
                ui.label("atoms");
                ui.label(e.n_atoms.to_string());
                ui.end_row();
                ui.label("backbone in-tolerance");
                ui.label(RichText::new(format!("{:.4}", e.in_tolerance)).color(
                    if e.in_tolerance < 0.90 {
                        ui_hex(palette::RED)
                    } else {
                        ui_hex(palette::BLUE)
                    },
                ));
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
            ui.label(
                RichText::new(
                    "Read all four together: a torn backbone has the same atom count as a \
                     correct structure.",
                )
                .small()
                .italics(),
            );
        }
    }

    /// The parameter panel: editable knobs bound to the flags the next solve will
    /// use, plus read-only compiled constants beneath them.
    ///
    /// Every edit calls [`knobs::validate`], which round-trips the flags through
    /// `to_toml_table` -> `Flags::from_toml`; solve is disabled while an error stands.
    fn parameter_panel(&mut self, ui: &mut egui::Ui) {
        let adopted_now = knobs::is_adopted(&self.flags);

        ui.horizontal(|ui| {
            if ui
                .add_enabled(!adopted_now, egui::Button::new("Reset to adopted"))
                .on_hover_text(
                    "configs/adopted.toml's [flags] block — the baseline the reference energies \
                     are measured at.",
                )
                .on_disabled_hover_text("Already on the adopted path.")
                .clicked()
            {
                self.flags = Flags::adopted();
                self.flag_error = None;
                self.status = "flags reset to the adopted path".into();
            }
            // One config path for both tabs: a file the app writes is a file the app
            // reads, `[assembly]` block included.
            if ui
                .button("Load .toml...")
                .on_hover_text("Reads [flags] and [assembly]; see the Assembly tab.")
                .clicked()
            {
                self.load_config_dialog();
            }
            if ui
                .button("Save .toml...")
                .on_hover_text(
                    "configs/adopted.toml's own schema, so the set is reusable with \
                     `rnatwine relax --config` and shareable.",
                )
                .clicked()
            {
                self.save_config_dialog();
            }
        });

        // The validity line, shown as the reader words it.
        match &self.flag_error {
            Some(e) => {
                ui.colored_label(
                    ui_hex(palette::RED),
                    format!("This is NOT a config the reader would accept:\n{e}"),
                );
                ui.label(
                    RichText::new(
                        "Solving is disabled until this is fixed. The check is the real \
                         validated path — to_toml_table -> Flags::from_toml — not a second \
                         opinion about what is legal.",
                    )
                    .small()
                    .italics(),
                );
            }
            None => {
                ui.colored_label(
                    ui_hex(palette::BLUE),
                    "Valid: these flags round-trip through the same reader a config file goes \
                     through.",
                );
            }
        }

        // ── the live diff from adopted ──────────────────────────────────────
        ui.separator();
        let diff = knobs::diff_from_adopted(&self.flags);
        if diff.is_empty() {
            ui.label(
                RichText::new("ADOPTED PATH — no knob has been moved.")
                    .strong()
                    .color(ui_hex(palette::BLUE)),
            );
        } else {
            ui.label(
                RichText::new(format!("{} knob(s) moved from the adopted path", diff.len()))
                    .strong()
                    .color(ui_hex(palette::AMBER)),
            );
            egui::Grid::new("diff").striped(true).num_columns(4).show(ui, |ui| {
                for d in &diff {
                    ui.label(RichText::new(d.name).monospace().strong());
                    ui.label(RichText::new(d.adopted.to_string()).monospace());
                    ui.label(RichText::new(format!("-> {}", d.current)).monospace().strong());
                    let mut marks = Vec::new();
                    if d.changes_the_case {
                        marks.push("rebuilds the case");
                    }
                    if d.departs_from_a_fit {
                        marks.push("departs from a fit");
                    }
                    if marks.is_empty() {
                        ui.label("");
                    } else {
                        ui.colored_label(ui_hex(palette::AMBER), marks.join(", "));
                    }
                    ui.end_row();
                }
            });
            ui.label(
                RichText::new(
                    "Anything written from these flags — run file, PDB, relaxed .dat — says so \
                     in the file. An artifact that looked like an adopted-path result would be \
                     read as one months from now.",
                )
                .small()
                .italics(),
            );
        }

        // ── the knobs ───────────────────────────────────────────────────────
        ui.separator();
        ui.checkbox(&mut self.only_changed, "show only what I have changed");
        let mut changed = false;
        for g in knobs::Group::ALL {
            let rows: Vec<knobs::Knob> = knobs::knobs()
                .into_iter()
                .filter(|k| k.group == g)
                .filter(|k| !self.only_changed || diff.iter().any(|d| d.name == k.name()))
                .collect();
            if rows.is_empty() {
                continue;
            }
            let n_moved = rows.iter().filter(|k| diff.iter().any(|d| d.name == k.name())).count();
            let title = if n_moved > 0 {
                format!("{}  ({n_moved} changed)", g.title())
            } else {
                g.title().to_string()
            };
            let open = self.open_groups.contains(&g) || self.only_changed;
            let head =
                egui::CollapsingHeader::new(RichText::new(title).strong().color(if n_moved > 0 {
                    ui_hex(palette::AMBER)
                } else {
                    ui.visuals().text_color()
                }))
                .id_salt(g.title())
                .open(Some(open));
            let resp = head.show(ui, |ui| {
                ui.label(RichText::new(g.blurb()).small().italics());
                for k in &rows {
                    changed |= Self::knob_row(ui, &mut self.flags, k);
                }
            });
            if resp.header_response.clicked() {
                if open {
                    self.open_groups.remove(&g);
                } else {
                    self.open_groups.insert(g);
                }
            }
        }
        if changed {
            // Recomputed on every edit rather than on Solve: an error the user
            // discovers when they press the button has already cost them the
            // click.
            self.flag_error = knobs::validate(&self.flags).err();
        }

        // ── the compiled constants, unchanged: still not controls ───────────
        ui.separator();
        ui.heading("Compiled constants");
        ui.label(RichText::new(params::CONSTANTS_ARE_COMPILE_TIME).small().italics());
        Self::param_rows(ui, &params::constants());

        ui.separator();
        ui.label(
            RichText::new(
                "Out-of-scope terms are absent, not disabled: they are not implemented, and a \
                 config naming one is refused rather than silently ignored. The RETRACTED \
                 kl_relax_ends export option and the stack_axis_flip test hook are not exposed \
                 anywhere; the approved route is one deterministic relax from the built geometry.",
            )
            .small()
            .italics(),
        );
        for (name, why) in knobs::NOT_KNOBS {
            ui.label(RichText::new(format!("{name}: not here — {why}")).small().italics());
        }
    }

    /// One knob row. Returns true when the value changed. Widget is chosen from the
    /// knob's own `Kind`, which must agree with the field type.
    ///
    /// Each widget binds to a local copy and writes back through
    /// [`knobs::set`], the same setter the config reader uses, so the panel
    /// cannot reach a field by a route the reader does not have. The
    /// `expect`s are unreachable: `the_kind_of_every_knob_matches_the_type_of_its_field`
    /// pins the variant.
    fn knob_row(ui: &mut egui::Ui, flags: &mut Flags, k: &knobs::Knob) -> bool {
        let mut changed = false;
        // The tooltip carries the term first, then the hazard.
        let tip = if k.note().is_empty() {
            format!("feeds: {}", k.term())
        } else {
            format!("feeds: {}\n\n{}", k.term(), k.note())
        };
        let name = k.name();
        let read = |flags: &Flags| knobs::get(flags, name).expect("every knob is a flag");
        let write = |flags: &mut Flags, v: knobs::Value| {
            knobs::set(flags, name, v).expect("no knob offers a value the reader refuses");
        };

        ui.horizontal(|ui| {
            let r = match &k.kind {
                knobs::Kind::Bool => {
                    let mut b = read(flags).boolean().expect("a Bool knob reads as a boolean");
                    let r = ui.checkbox(&mut b, k.label());
                    if r.changed() {
                        write(flags, knobs::Value::Bool(b));
                    }
                    r
                }
                knobs::Kind::Num { min, max, speed } => {
                    ui.label(RichText::new(k.label()).monospace());
                    let mut x = read(flags).float().expect("a Num knob reads as a number");
                    let r = ui.add(egui::DragValue::new(&mut x).speed(*speed).range(*min..=*max));
                    if r.changed() {
                        write(flags, knobs::Value::Float(x));
                    }
                    r
                }
                knobs::Kind::Int { min, max } => {
                    ui.label(RichText::new(k.label()).monospace());
                    let mut n = read(flags).uint().expect("an Int knob reads as a count");
                    let r = ui.add(egui::DragValue::new(&mut n).range(*min..=*max));
                    if r.changed() {
                        write(flags, knobs::Value::Uint(n));
                    }
                    r
                }
                knobs::Kind::OptNum { min, max, speed, default_value, default_name } => {
                    ui.label(RichText::new(k.label()).monospace());
                    let mut cur =
                        read(flags).opt_float().expect("an OptNum knob reads as an optional");
                    // A checkbox for "use the compiled default", and the number
                    // beside it when overridden, showing the default's value
                    // rather than the word "none".
                    let mut over = cur.is_some();
                    let mut resp = ui.checkbox(&mut over, "override");
                    if resp.changed() {
                        cur = if over { Some(*default_value) } else { None };
                    }
                    match &mut cur {
                        Some(v) => {
                            resp |=
                                ui.add(egui::DragValue::new(v).speed(*speed).range(*min..=*max));
                        }
                        None => {
                            resp |= ui
                                .label(
                                    RichText::new(format!("{default_value} (default)"))
                                        .monospace()
                                        .weak(),
                                )
                                .on_hover_text(format!("from {default_name}"));
                        }
                    }
                    if resp.changed() {
                        write(flags, knobs::Value::OptFloat(cur));
                    }
                    resp
                }
                knobs::Kind::Choice(opts) => {
                    ui.label(RichText::new(k.label()).monospace());
                    let cur = read(flags).text().expect("a Choice knob reads as a string");
                    let mut pick = cur.clone();
                    let mut r = ui.label("");
                    egui::ComboBox::from_id_salt(name).selected_text(cur.as_str()).show_ui(
                        ui,
                        |ui| {
                            for o in *opts {
                                r |= ui.selectable_value(&mut pick, (*o).to_string(), *o);
                            }
                        },
                    );
                    if pick != cur {
                        write(flags, knobs::Value::Text(pick));
                    }
                    r
                }
                knobs::Kind::EnumChoice(opts) => {
                    // An enum-backed combo: writes through the setter rather than binding a `&mut
                    // String`, since the setter refuses a name outside `opts` and leaves the
                    // standing choice in place otherwise.
                    ui.label(RichText::new(k.label()).monospace());
                    let cur = knobs::template_source(flags).to_string();
                    let mut pick = cur.clone();
                    let mut r = ui.label("");
                    egui::ComboBox::from_id_salt(name).selected_text(cur.as_str()).show_ui(
                        ui,
                        |ui| {
                            for o in *opts {
                                r |= ui.selectable_value(&mut pick, (*o).to_string(), *o);
                            }
                        },
                    );
                    if pick != cur {
                        changed |= knobs::set_template_source(flags, &pick);
                    }
                    // The two deposited variants need no reference design.
                    if let Ok(c) = rnatwine_core::model::build::TemplateChoice::parse(&pick) {
                        if c.is_self_contained() {
                            ui.label(
                                RichText::new("no reference needed")
                                    .small()
                                    .color(ui_hex(palette::CROSSOVER)),
                            )
                            .on_hover_text(
                                "Index-free: built from the three deposited constants, so it \
                                 applies to any design without a formed loop anywhere in it. \
                                 The reference chooser is optional under this setting.",
                            );
                        } else {
                            ui.label(
                                RichText::new("needs a formed loop or a reference").small().weak(),
                            )
                            .on_hover_text(
                                "Lifts its cross-half distances off a formed loop — this \
                                 design's own, or a sibling reference design's.",
                            );
                        }
                    }
                    r
                }
            };
            changed |= r.changed();
            r.on_hover_text(&tip);

            if !k.unit.is_empty() {
                ui.label(RichText::new(k.unit).small().weak());
            }
            // Provenance on every row, so turning a measured constant is visible.
            ui.label(RichText::new(k.provenance.tag()).small().color(if k.provenance.warns() {
                ui_hex(palette::AMBER)
            } else {
                ui.visuals().weak_text_color()
            }))
            .on_hover_text(&tip);
            if k.changes_the_case {
                ui.colored_label(ui_hex(palette::AMBER), "rebuilds the case").on_hover_text(
                    "This flag reaches build_case, so changing it gives a different \
                         topology — an A/B across it compares two structures, not one \
                         structure under two parameter sets.",
                );
            }
        });
        changed
    }

    fn param_rows(ui: &mut egui::Ui, rows: &[params::Row]) {
        for r in rows {
            ui.horizontal(|ui| {
                ui.label(RichText::new(r.name).strong().monospace());
                ui.label(format!("{:.6} {}", r.value, r.unit));
                ui.label(RichText::new(r.provenance.tag()).small().color(
                    if r.provenance.warns() {
                        ui_hex(palette::AMBER)
                    } else {
                        ui_hex(palette::BLUE)
                    },
                ));
            });
            if !r.note.is_empty() {
                ui.label(RichText::new(r.note).small().italics().color(if r.provenance.warns() {
                    ui_hex(palette::AMBER)
                } else {
                    ui.visuals().weak_text_color()
                }));
            }
        }
    }

    /// Start a full-atom build on a worker thread, unless one is current already.
    ///
    /// `intent` says what to do when it lands. Off the UI thread because steric relief
    /// alone runs for seconds to minutes: a synchronous build gives a frozen window,
    /// which is what the user reads as a hang.
    fn start_atomistic(&mut self, intent: AtomisticIntent) {
        if self.atomistic_job.is_some() {
            self.status = "a full-atom build is already running; it will land in this view".into();
            return;
        }
        let Some(s) = &self.solved else { return };
        // Already built for these coordinates and options. The toggle is a draw change
        // and the export is a write.
        if self.atoms_are_current() {
            self.draw_state.mark_dirty();
            if let AtomisticIntent::Export(p) = intent {
                self.write_cached_pdb(&p);
            }
            return;
        }
        // Only this geometry's structure is stale; the other one stays.
        self.atoms.take(self.atoms_geometry());
        self.atomistic_intent = intent;
        self.atomistic_geometry = self.atoms_geometry();
        self.atomistic_note = None;
        self.status = format!(
            "building full atoms for {} ({})...",
            s.files.name,
            geometry_word(self.atoms_geometry())
        );
        self.atomistic_job = Some(session::AtomisticHandle::spawn(
            session::AtomisticJob::of_geometry(s, self.atoms_geometry()),
            self.solve_serial,
        ));
    }

    /// Which coordinates the full-atom view and its export are built from: the ones the
    /// Relaxed / Initial switch draws.
    fn atoms_geometry(&self) -> session::Geometry {
        if self.showing_start {
            session::Geometry::Built
        } else {
            session::Geometry::Relaxed
        }
    }

    /// The coordinates the full-atom view and the export are built from.
    fn atoms_pos<'a>(&self, s: &'a session::Solved) -> &'a rnatwine_core::geom::Positions {
        match self.atoms_geometry() {
            session::Geometry::Built => &s.case.pos_built,
            session::Geometry::Relaxed => &s.pos,
        }
    }

    /// Whether the cached structure may be drawn and written as this run's export.
    ///
    /// Both halves of the key: the identity of the solve, the design name, the export
    /// options, the flags and the resolved sequence, and then a bitwise comparison of
    /// the coordinates the placement actually read. See [`session::ExportKey`].
    fn atoms_are_current(&self) -> bool {
        let (Some(v), Some(s)) = (self.atoms.get(self.atoms_geometry()), &self.solved) else {
            return false;
        };
        match session::ExportKey::of(&s.files, &s.case, &s.flags, self.solve_serial) {
            Ok(k) => v.is_current_for(&k, self.atoms_pos(s)),
            // The key could not be computed — the design's files have moved or stopped
            // parsing. Refusing to reuse is the safe answer.
            Err(_) => false,
        }
    }

    /// Write the cached placement to `path`. Runs the writer and the measurements and
    /// nothing else.
    fn write_cached_pdb(&mut self, path: &std::path::Path) {
        let (Some(v), Some(s)) = (self.atoms.get(self.atoms_geometry()), &self.solved) else {
            return;
        };
        match session::export_pdb_from_placed(&s.files, &s.case, &v.placed, &s.flags, path) {
            Ok(e) => {
                self.status = format!(
                    "PDB written to {} — from the structure already on screen, in {:.0} ms; \
                     the placement was NOT re-run",
                    path.display(),
                    e.timings.pdb_total_ms
                );
                self.last_export = Some(e);
            }
            Err(e) => self.load_error = Some(format!("{e:#}")),
        }
    }

    /// Drain the full-atom worker. Called once per frame.
    fn poll_atomistic(&mut self) {
        if std::mem::take(&mut self.atoms_restart)
            && self.representation == Representation::Atomistic
            && self.solved.is_some()
        {
            self.start_atomistic(AtomisticIntent::View);
        }
        let Some(job) = &mut self.atomistic_job else { return };
        let outcome = job.poll();
        let last = job.last.clone();
        match outcome {
            None => {
                if let Some(p) = last {
                    self.status = p.line();
                }
            }
            Some(AtomisticOutcome::Done(v)) => {
                self.atomistic_job = None;
                self.adopt_atomistic(*v);
            }
            Some(AtomisticOutcome::Cancelled) => {
                self.atomistic_job = None;
                self.atomistic_intent = AtomisticIntent::View;
                self.representation = Representation::Coarse;
                self.status = "full-atom build CANCELED. No structure: a placement \
                               stopped part-way is not one that may be drawn or written."
                    .into();
            }
            Some(AtomisticOutcome::Failed(e)) => {
                self.atomistic_job = None;
                self.atomistic_intent = AtomisticIntent::View;
                self.representation = Representation::Coarse;
                self.load_error = Some(e);
                self.status = "full-atom build FAILED".into();
            }
        }
    }

    /// Adopt a finished build, then honour whatever it was started for.
    fn adopt_atomistic(&mut self, v: session::ViewStructure) {
        let Some(s) = &self.solved else { return };
        let b = &v.build;
        self.atomistic_note = Some(format!(
            "{} atoms, {} bonds over {} residues, {}{}",
            b.structure.atoms.len(),
            b.structure.bonds.len(),
            b.structure.n_residues(),
            if b.n_backbone_gaps == 0 {
                "backbone continuous".to_string()
            } else {
                format!(
                    "{} O3'-P step(s) too long to draw — shown as GAPS, not as long sticks",
                    b.n_backbone_gaps
                )
            },
            // A residue index past the coarse model would make per-residue colouring
            // read the wrong nucleotide. `draw_atoms` falls back to the element colour
            // rather than panicking, but silently.
            if b.structure.residues_within(s.case.pos_built.len()) {
                ""
            } else {
                ". SOME RESIDUE INDICES EXCEED THE COARSE MODEL — per-residue coloring \
                 falls back to element colors for those atoms"
            }
        ));
        self.load_error = None;
        let relief = v.placed.report.timings.relief_ms;
        let total = v.placed.report.timings.stage_sum_ms();
        self.atoms.put(self.atomistic_geometry, Box::new(v));
        // The switch moved while this built: build the geometry now on screen too.
        if self.atomistic_geometry != self.atoms_geometry() {
            self.atoms_restart = true;
        }
        self.draw_state.mark_dirty();
        self.status = format!(
            "full atoms built in {total:.0} ms ({relief:.0} ms of steric relief). \
             An export of this run now writes from it."
        );
        match std::mem::take(&mut self.atomistic_intent) {
            AtomisticIntent::View => {}
            AtomisticIntent::Export(p) => self.write_cached_pdb(&p),
        }
    }

    #[allow(clippy::too_many_lines)]
    /// The Assemble tab: one of three setups.
    fn assemble_panel(&mut self, ui: &mut egui::Ui) {
        use crate::assemble::{AssembleMode, LatticeAction};
        let Some(files) = self.files.clone() else {
            ui.label("No design loaded.");
            return;
        };
        let saved = rnatwine_run::setups::list_setups(&files);
        if !self.assemble_started {
            if let Some(c) = crate::assemble::start_screen(ui, &files.name, &saved) {
                self.assemble_started = true;
                self.apply_start_choice(c);
            }
            return;
        }
        ui.horizontal(|ui| {
            if ui.small_button("<").on_hover_text("Back to: what are you building?").clicked() {
                self.assemble_started = false;
            }
            ui.selectable_value(&mut self.assemble_mode, AssembleMode::Copies, "Tile / copies");
            ui.selectable_value(&mut self.assemble_mode, AssembleMode::Lattice, "Tube / sheet");
            ui.selectable_value(&mut self.assemble_mode, AssembleMode::Dendrimer, "Dendrimer");
        });
        let can_save = match self.assemble_mode {
            AssembleMode::Dendrimer => {
                Err("A dendrimer run is not a config: its settings are not saved as a setup yet.")
            }
            AssembleMode::Lattice => self
                .lattice_ui
                .to_lattice()
                .map(|_| ())
                .map_err(|_| "The lattice settings are not valid yet."),
            AssembleMode::Copies => Ok(()),
        };
        if let Some(c) = crate::assemble::setups_row(ui, &saved, &mut self.setup_name, can_save) {
            self.apply_start_choice(c);
        }
        ui.separator();
        if self.assembly.read_for.as_ref() != Some(&files.name) {
            self.assembly.for_design(&files);
        }
        let copy_nt = self.copy_nt();
        let busy = self.job.is_some();
        match self.assemble_mode {
            AssembleMode::Copies => self.assembly_panel(ui),
            AssembleMode::Lattice => {
                let sites: Vec<String> =
                    self.assembly.connectors.iter().map(|c| c.key.clone()).collect();
                match crate::assemble::lattice_controls(
                    ui,
                    &mut self.lattice_ui,
                    &sites,
                    copy_nt,
                    busy,
                ) {
                    LatticeAction::None => {}
                    LatticeAction::Relax => self.start_lattice_relax(),
                    LatticeAction::ExportStart => self.export_lattice_start(),
                }
            }
            AssembleMode::Dendrimer => {
                if crate::assemble::dendrimer_controls(
                    ui,
                    &mut self.growth_params,
                    &mut self.dendrimer,
                    copy_nt,
                    busy,
                ) {
                    self.start_growth();
                }
                self.growth_summary(ui);
            }
        }
    }

    /// Nucleotides in one copy of the loaded design.
    fn copy_nt(&self) -> Option<usize> {
        if let Some(s) = &self.solved {
            if s.files.name == self.files.as_ref()?.name {
                return Some(
                    s.case.assembly.as_ref().map_or(s.case.pos_built.len(), |p| p.design_nt()),
                );
            }
        }
        let dat = std::fs::read_to_string(&self.files.as_ref()?.dat).ok()?;
        Some(dat.lines().filter(|l| l.split_whitespace().count() == 9).count())
    }

    /// Relax the lattice the tube/sheet panel describes.
    fn start_lattice_relax(&mut self) {
        match self
            .lattice_ui
            .to_lattice()
            .and_then(|l| AssemblySpec::from_lattice(l).map_err(|e| e.to_string()))
        {
            // Solved directly: the lattice's join list is not the Tile / copies setup, and
            // adopting it there would leave that panel holding a tube.
            Ok(spec) => {
                let Some(f) = self.files.clone() else { return };
                if self.job.is_some() {
                    return;
                }
                if let Some(e) = knobs::validate(&self.flags).err() {
                    self.flag_error = Some(e.clone());
                    self.load_error = Some(format!(
                        "not relaxing: these flags are not a config the reader would accept — {e}"
                    ));
                    return;
                }
                if self.refuse_undecided(Some(&spec)) {
                    return;
                }
                self.spawn_solve(f, Some(spec));
            }
            Err(e) => self.load_error = Some(format!("not relaxing: {e}")),
        }
    }

    /// Write the lattice's starting structure, unrelaxed.
    fn export_lattice_start(&mut self) {
        let Some(f) = self.files.clone() else { return };
        let spec = match self
            .lattice_ui
            .to_lattice()
            .and_then(|l| AssemblySpec::from_lattice(l).map_err(|e| e.to_string()))
        {
            Ok(s) => s,
            Err(e) => {
                self.load_error = Some(format!("not exporting: {e}"));
                return;
            }
        };
        let Some(out) = rfd::FileDialog::new()
            .add_filter("mmCIF", &["cif"])
            .set_file_name(format!("{}_lattice_start.cif", f.name))
            .save_file()
        else {
            return;
        };
        self.status = "building the lattice start...".into();
        match rnatwine_run::session::export_assembly_start(
            &f,
            &self.flags,
            self.reference.as_ref(),
            &spec,
            &out,
        ) {
            Ok(_) => self.status = format!("lattice start written to {}", out.display()),
            Err(e) => self.load_error = Some(format!("lattice start: {e:#}")),
        }
    }

    fn assembly_panel(&mut self, ui: &mut egui::Ui) {
        let Some(files) = self.files.clone() else {
            ui.label("No design loaded.");
            return;
        };
        if self.assembly.read_for.as_ref() != Some(&files.name) {
            self.assembly.for_design(&files);
        }
        self.refresh_loops();
        if let Some(e) = &self.loops_error {
            ui.colored_label(ui_hex(palette::RED), format!("loop roles: {e}"));
        }
        let saved = rnatwine_run::session::roles_path(&files);
        let saved = saved.exists().then_some(saved);
        let edited = self.roles_edited();
        let acts = crate::assemble::loop_table(
            ui,
            &mut self.loop_ui,
            &self.loops,
            saved.as_deref(),
            edited,
            &self.flags.clasp_isomer_other,
        );
        let mut changed = false;
        let roles_moved = acts.iter().any(|a| {
            matches!(a, crate::assemble::LoopAction::Set(..) | crate::assemble::LoopAction::Revert)
        });
        if !acts.is_empty() {
            self.apply_loop_actions(acts);
        }
        // Half-declared sites: a connector with no partner in the design, so it can only
        // join another copy.
        let halves: Vec<(String, String)> = self
            .assembly
            .connectors
            .iter()
            .filter(|c| matches!(c.status, assembly_ui::ConnectorStatus::Unpaired(_)))
            .map(|c| (c.key.clone(), c.line()))
            .collect();
        let half_keys: Vec<String> = halves.iter().map(|(k, _)| k.clone()).collect();
        let mut halves_moved = false;
        if !halves.is_empty() {
            ui.separator();
            ui.label(
                RichText::new(format!(
                    "Half-declared sites ({}): connectors only, joined between copies when ticked",
                    halves.len()
                ))
                .strong(),
            );
            egui::ScrollArea::vertical().id_salt("halves").max_height(140.0).show(ui, |ui| {
                for (key, line) in &halves {
                    let mut on = self.assembly.layout.promoted.iter().any(|s| s == key);
                    if ui.checkbox(&mut on, line).changed() {
                        if on {
                            self.assembly.layout.promoted.push(key.clone());
                        } else {
                            self.assembly.layout.promoted.retain(|s| s != key);
                        }
                        halves_moved = true;
                    }
                }
            });
        }
        // The joined sites ARE the loops whose role is join, plus the ticked halves; only
        // re-derived on an edit, so a join list loaded from a file is not replaced by looking.
        if roles_moved || halves_moved {
            let mut want: Vec<String> = self
                .loops
                .iter()
                .filter(|l| l.role == rnatwine_core::model::loop_roles::Role::Join)
                .map(|l| l.key.clone())
                .collect();
            want.extend(
                self.assembly.layout.promoted.iter().filter(|k| half_keys.contains(k)).cloned(),
            );
            if want != self.assembly.layout.promoted || halves_moved {
                self.assembly.layout.promoted = want;
                self.assembly.layout.partners.retain(|a, b| {
                    self.assembly.layout.promoted.contains(a)
                        && self.assembly.layout.promoted.contains(b)
                });
                changed = true;
            }
        }

        ui.separator();
        ui.heading("Copies and topology");
        let mut copies = self.assembly.layout.copies;
        if ui
            .add(egui::Slider::new(&mut copies, 1..=24).text("copies"))
            .on_hover_text(
                "1 is the tile alone (join loops stay free). Above 1, the join loops and \
                 ticked sites connect each copy to the next.",
            )
            .changed()
        {
            self.assembly.layout.copies = copies;
            changed = true;
        }
        ui.horizontal(|ui| {
            for (t, label, hint) in [
                (Topology::Ring, "Ring", "The last copy joins back to the first."),
                (
                    Topology::Chain,
                    "Chain",
                    "No wrap: the two end connectors are left free and unpaired.",
                ),
                (
                    Topology::Strip,
                    "Strip",
                    "Alternating 2-fold: copy k joins copy k + 1 through the next joined site in \
                     turn, both ways. For a tile whose two connectors point different ways, \
                     where a chain folds back onto itself.",
                ),
            ] {
                if ui
                    .selectable_label(self.assembly.layout.topology == t, label)
                    .on_hover_text(hint)
                    .clicked()
                    && self.assembly.layout.topology != t
                {
                    self.assembly.layout.topology = t;
                    changed = true;
                }
            }
        });
        let joined = self.assembly.layout.promoted.clone();
        if self.assembly.layout.copies > 1 && joined.len() > 1 {
            ui.label(RichText::new("Each joined site pairs with, on the next copy:").strong())
                .on_hover_text(
                    "Usually itself. A different site on the next copy makes a cross-site join.",
                );
            for k in &joined {
                let cur =
                    self.assembly.layout.partners.get(k).cloned().unwrap_or_else(|| k.clone());
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("{k:>6}  ->")).monospace());
                    egui::ComboBox::from_id_salt(("partner", k.as_str()))
                        .selected_text(&cur)
                        .show_ui(ui, |ui| {
                            for p in &joined {
                                if ui.selectable_label(&cur == p, p).clicked() && &cur != p {
                                    if p == k {
                                        self.assembly.layout.partners.remove(k);
                                    } else {
                                        self.assembly.layout.partners.insert(k.clone(), p.clone());
                                    }
                                    changed = true;
                                }
                            }
                        });
                });
            }
        }
        if changed {
            self.assembly.regenerate();
        }

        ui.separator();
        if self.assembly.custom {
            ui.colored_label(
                ui_hex(palette::AMBER),
                "This join list came from a file and the two controls above do not \
                 describe it — a branching topology, or joins the ring/chain generator \
                 does not emit. The FILE is what will be solved and saved. Moving a \
                 control replaces it with a generated list.",
            );
        }
        match &self.assembly.spec {
            None => {
                ui.label(
                    RichText::new(
                        "No [assembly] block: one copy, connectors exactly as the design \
                         declares them. Solve and export are byte-identical to a run with \
                         no assembly at all.",
                    )
                    .strong(),
                );
            }
            Some(spec) => {
                ui.label(
                    RichText::new(format!(
                        "{} copies, {} join(s) — {}",
                        spec.copies,
                        spec.joins.len(),
                        self.assembly.layout.topology.as_str()
                    ))
                    .strong(),
                );
                egui::ScrollArea::vertical().max_height(180.0).id_salt("joins").show(ui, |ui| {
                    for j in &spec.joins {
                        ui.label(
                            RichText::new(format!(
                                "copy {} site {:?}  <->  copy {} site {:?}",
                                j.a.copy, j.a.site, j.b.copy, j.b.site
                            ))
                            .monospace()
                            .small(),
                        );
                    }
                });
            }
        }

        if !self.assembly.errors.is_empty() {
            ui.separator();
            ui.colored_label(
                ui_hex(palette::RED),
                "This is NOT a setup the build would accept, so solving is disabled:",
            );
            for e in &self.assembly.errors {
                ui.colored_label(ui_hex(palette::RED), format!("  {e}"));
            }
        }

        ui.separator();
        ui.horizontal(|ui| {
            if ui
                .button("Load config (.toml)...")
                .on_hover_text(
                    "Reads [flags] AND [assembly] — the same file the CLI's --config \
                     takes, so a run set up here reproduces headless and back.",
                )
                .clicked()
            {
                self.load_config_dialog();
            }
            if ui
                .button("Save config (.toml)...")
                .on_hover_text(
                    "Writes the join list as [[assembly.join]], editable by hand: the \
                     generator is a convenience over the list, not a replacement.",
                )
                .clicked()
            {
                self.save_config_dialog();
            }
        });
    }

    /// The last growth run's summary.
    fn growth_summary(&self, ui: &mut egui::Ui) {
        if let Some(steps) = &self.growth {
            ui.separator();
            ui.label(format!("last growth: {} unit(s) added", steps.len()));
            let genuine = steps.iter().filter(|st| st.grad_ratio < 1e-5).count();
            ui.label(format!(
                "  {genuine} of {} reached a genuine minimum (gradient ratio under 1e-5)",
                steps.len()
            ));
            let forced = steps.iter().filter(|st| st.forced > 0).count();
            if forced > 0 {
                ui.colored_label(
                    ui_hex(palette::RED),
                    format!(
                        "  {forced} unit(s) were FORCED: every site was rejected and the \
                         least bad was taken, so those start with real overlap"
                    ),
                );
            }
        }
    }

    /// What the Relax button would assemble: the lattice, the copies set up, or nothing (the
    /// tile alone, and growth, which joins through half-declared sites only).
    fn run_spec(&self) -> Option<AssemblySpec> {
        use crate::assemble::AssembleMode;
        match self.assemble_mode {
            AssembleMode::Lattice => {
                self.lattice_ui.to_lattice().ok().and_then(|l| AssemblySpec::from_lattice(l).ok())
            }
            AssembleMode::Copies => self.assembly.spec.clone(),
            AssembleMode::Dendrimer => None,
        }
    }

    /// Refuse to relax while a kissing loop has no role: the
    /// message names them and points to the Kissing loops panel. `true` when refused.
    fn refuse_undecided(&mut self, spec: Option<&AssemblySpec>) -> bool {
        let Some(f) = &self.files else { return false };
        let Ok(loops) = rnatwine_run::session::loop_roles_for(f, spec) else {
            // The solve reports a roles file it cannot read.
            return false;
        };
        let keys: Vec<String> = rnatwine_core::model::loop_roles::undecided(&loops)
            .iter()
            .map(|l| format!("{} ({:.1} nm)", l.key, l.drawn_nm))
            .collect();
        if keys.is_empty() {
            return false;
        }
        self.load_error = Some(format!(
            "not relaxing: {} kissing loop(s) have no role: {}. Each is drawn farther apart than \
             the clasp a tile closes on itself and this run joins none of them. Give each a \
             role in Assemble > Kissing loops, under \"Needs a decision\" (close, open or \
             join), or save roles with the design; then Relax.",
            keys.len(),
            keys.join(", ")
        ));
        self.tab = Tab::Assemble;
        true
    }

    /// Re-resolve the loop roles when the design, the default rule, the given roles or the
    /// assembly's joins moved.
    fn refresh_loops(&mut self) {
        let spec = self.run_spec();
        let Some(f) = &self.files else {
            self.loops.clear();
            self.loops_sig = None;
            return;
        };
        let joined = spec.as_ref().map(AssemblySpec::sites_joined_across).unwrap_or_default();
        let sig = format!("{}|{}|{:?}|{:?}", f.dat.display(), "ask", f.roles, joined);
        if self.loops_sig.as_deref() == Some(sig.as_str()) {
            return;
        }
        match rnatwine_run::session::loop_roles_joined(f, &joined) {
            Ok(l) => {
                self.loops = l;
                self.loops_error = None;
            }
            Err(e) => {
                self.loops.clear();
                self.loops_error = Some(format!("{e:#}"));
            }
        }
        self.loops_sig = Some(sig);
    }

    /// Roles edited this session and not yet saved with the design.
    fn roles_edited(&self) -> bool {
        self.files.as_ref().and_then(|f| f.roles.as_ref()).is_some_and(|r| !r.is_empty())
    }

    fn apply_loop_actions(&mut self, acts: Vec<crate::assemble::LoopAction>) {
        use crate::assemble::LoopAction;
        for a in acts {
            match a {
                LoopAction::Set(keys, role) => {
                    if let Some(f) = self.files.as_mut() {
                        let r = f.roles.get_or_insert_with(Default::default);
                        for k in keys {
                            r.insert(k, role);
                        }
                    }
                }
                LoopAction::Focus(k) => self.focus_loop(&k),
                LoopAction::Centre(k) => {
                    self.focus_loop(&k);
                    if let (Some(l), Some(u)) = (&self.loaded, self.highlight_kl) {
                        if let Some(u) = l.scene.kl_units.get(u as usize) {
                            let pts: Vec<[f32; 3]> = u
                                .members
                                .iter()
                                .filter_map(|&m| l.scene.pos.get(m as usize).copied())
                                .collect();
                            if !pts.is_empty() {
                                let n = pts.len() as f32;
                                self.camera.target = [
                                    pts.iter().map(|p| p[0]).sum::<f32>() / n,
                                    pts.iter().map(|p| p[1]).sum::<f32>() / n,
                                    pts.iter().map(|p| p[2]).sum::<f32>() / n,
                                ];
                            }
                        }
                    }
                }
                LoopAction::Save => {
                    self.refresh_loops();
                    if let Some(f) = self.files.clone() {
                        match rnatwine_run::session::save_roles(&f, &self.loops) {
                            Ok(p) => {
                                if let Some(f) = self.files.as_mut() {
                                    f.roles = None;
                                }
                                self.loops_sig = None;
                                self.status = format!("loop roles saved to {}", p.display());
                            }
                            Err(e) => self.load_error = Some(format!("{e:#}")),
                        }
                    }
                }
                LoopAction::Revert => {
                    if let Some(f) = self.files.as_mut() {
                        f.roles = None;
                    }
                }
                LoopAction::Isomer(k, other) => {
                    self.flags.clasp_isomer_other = rnatwine_core::model::clasp::with_isomer(
                        &self.flags.clasp_isomer_other,
                        &k,
                        other,
                    );
                    self.status = format!(
                        "loop {k} closes {} on the next relax",
                        if other { "in its other isomer" } else { "as drawn" }
                    );
                }
            }
        }
        self.refresh_loops();
    }

    /// Each loop's key beside its two halves, over the 3D view, with a line joining the
    /// halves of a loop drawn apart. Every loop on a design with few; otherwise the loops
    /// needing a decision and the focused one. Copy 0's only, in an assembly.
    fn paint_loop_keys(&self, ui: &egui::Ui, rect: egui::Rect) {
        let Some(l) = &self.loaded else { return };
        if self.loop_ui.hide_labels
            || self.representation != Representation::Coarse
            || !self.view.show_relaxed
        {
            return;
        }
        let vp = self.camera.view_projection(rect.aspect_ratio(), l.scene.bounds.radius());
        let to_screen = |p: [f32; 3]| -> Option<egui::Pos2> {
            let q = vp.project_point(p)?;
            (q[0].abs() <= 1.05 && q[1].abs() <= 1.05 && q[2].abs() <= 1.0).then(|| {
                egui::pos2(
                    rect.center().x + q[0] * rect.width() * 0.5,
                    rect.center().y - q[1] * rect.height() * 0.5,
                )
            })
        };
        let painter = ui.painter_at(rect);
        let focus = self.loop_ui.focus.as_deref();
        let few = self.loops.len() <= 40;
        let centroid = |idx: &mut dyn Iterator<Item = u32>| -> Option<[f32; 3]> {
            let (mut c, mut n) = ([0.0f32; 3], 0.0f32);
            for m in idx {
                let p = *l.scene.pos.get(m as usize)?;
                c = [c[0] + p[0], c[1] + p[1], c[2] + p[2]];
                n += 1.0;
            }
            (n > 0.0).then(|| [c[0] / n, c[1] / n, c[2] / n])
        };
        for u in &l.scene.kl_units {
            let (base, copy) = match u.key.split_once('#') {
                Some((b, c)) => (b, Some(c)),
                None => (u.key.as_str(), None),
            };
            if copy.is_some_and(|c| c != "0") {
                continue;
            }
            let info = self.loops.iter().find(|x| x.key == base);
            let is_focus = focus == Some(base);
            let decision = info.is_some_and(|x| x.undecided() || x.drawn_open() || x.changed());
            if !(is_focus || few || decision) {
                continue;
            }
            let (Some(a), Some(b)) = (
                centroid(&mut u.pairs.iter().map(|p| p.0)),
                centroid(&mut u.pairs.iter().map(|p| p.1)),
            ) else {
                continue;
            };
            let open = info.is_some_and(|x| !x.role.closes());
            let col = if is_focus {
                Color32::from_rgb(255, 210, 70)
            } else if open {
                Color32::from_rgb(130, 200, 255)
            } else {
                Color32::from_gray(215)
            };
            let (sa, sb) = (to_screen(a), to_screen(b));
            if let (true, Some(pa), Some(pb)) = (crate::assemble::dist3(a, b) > 2.0, sa, sb) {
                painter.line_segment(
                    [pa, pb],
                    egui::Stroke::new(if is_focus { 2.0 } else { 1.0 }, col.gamma_multiply(0.7)),
                );
            }
            let size = if is_focus { 15.0 } else { 11.5 };
            let spots: Vec<egui::Pos2> = match (sa, sb) {
                (Some(pa), Some(pb)) if pa.distance(pb) < 24.0 => vec![pa.lerp(pb, 0.5)],
                (pa, pb) => [pa, pb].into_iter().flatten().collect(),
            };
            for p in spots {
                let g =
                    painter.layout_no_wrap(base.to_string(), egui::FontId::monospace(size), col);
                let r =
                    egui::Rect::from_center_size(p + egui::vec2(0.0, -14.0), g.size()).expand(2.0);
                painter.rect_filled(r, egui::CornerRadius::same(3), Color32::from_black_alpha(170));
                painter.galley(r.min + egui::vec2(2.0, 2.0), g, col);
            }
        }
    }

    /// Highlight a loop in the view (copy 0's, in an assembly).
    fn focus_loop(&mut self, key: &str) {
        self.loop_ui.focus = Some(key.to_string());
        self.highlight_kl = self
            .loaded
            .as_ref()
            .and_then(|l| {
                l.scene.kl_units.iter().position(|u| {
                    u.key == key || u.key.strip_prefix(key).is_some_and(|r| r.starts_with('#'))
                })
            })
            .and_then(|i| u32::try_from(i).ok());
        self.draw_state.mark_dirty();
    }

    /// What the Relax button will run, in words.
    /// The top bar's first control: Relax what Assemble is set up for, or, while a relax
    /// runs, Cancel it.
    fn relax_button(&mut self, ui: &mut egui::Ui) {
        let size = egui::vec2(150.0, 28.0);
        let text = |t: String| RichText::new(t).strong().size(15.0).color(Color32::WHITE);
        if let Some(job) = &self.job {
            let b = egui::Button::new(text("Cancel relax".into()))
                .fill(ui_hex(palette::RED))
                .min_size(size);
            if ui
                .add_enabled(!job.cancelling(), b)
                .on_hover_text(
                    "Stop the relax at its next iterate. Nothing is kept as a result; the last \
                     live iterate stays on screen, labeled as such.",
                )
                .clicked()
            {
                job.cancel();
            }
            ui.spinner();
            return;
        }
        let b =
            egui::Button::new(text(self.relax_label())).fill(ui_hex(palette::BLUE)).min_size(size);
        if ui
            .add_enabled(self.files.is_some(), b)
            .on_disabled_hover_text("Open a design first.")
            .on_hover_text(
                "Relax what the Assemble tab is set up for: the tile alone, copies, a tube or \
                 sheet, or dendrimer growth.",
            )
            .clicked()
        {
            self.start_relax();
        }
    }

    fn relax_label(&self) -> String {
        use crate::assemble::AssembleMode;
        match self.assemble_mode {
            AssembleMode::Lattice => {
                let l = &self.lattice_ui;
                format!(
                    "Relax {} {} x {}",
                    if l.closed { "tube" } else { "sheet" },
                    l.rows,
                    l.length
                )
            }
            AssembleMode::Dendrimer => "Grow dendrimer".to_string(),
            AssembleMode::Copies => match &self.assembly.spec {
                None => "Relax tile".to_string(),
                Some(s) => format!("Relax {} copies", s.copies),
            },
        }
    }

    /// Relax what the Assemble tab is set up for.
    fn start_relax(&mut self) {
        use crate::assemble::AssembleMode;
        match self.assemble_mode {
            AssembleMode::Lattice => self.start_lattice_relax(),
            AssembleMode::Dendrimer => {
                if self.dendrimer.snapshots && self.dendrimer.snapshot_dir.is_none() {
                    self.load_error = Some(
                        "not growing: choose a snapshot folder in Assemble > Dendrimer, or turn snapshots off"
                            .to_string(),
                    );
                    return;
                }
                self.start_growth();
            }
            AssembleMode::Copies => self.start_solve(),
        }
    }

    /// Show the design as pyFuRNAce drew it, unrelaxed, built under the current flags and
    /// loop roles. Earlier runs stay in the runs list.
    fn reset_to_drawing(&mut self) {
        let name = self.files.as_ref().map(|f| f.name.clone()).unwrap_or_default();
        // The drawing has every clasp in its drawn isomer: the other-isomer choices go.
        let had = std::mem::take(&mut self.flags.clasp_isomer_other);
        self.status = if had.trim().is_empty() {
            format!("{name}: building the drawing...")
        } else {
            format!("{name}: other-isomer choice ({had}) cleared; building the drawing...")
        };
        self.show_drawing(false, true);
    }

    /// Build the open design as drawn, under the current flags and loop roles, on a worker
    /// thread ([`Self::poll_drawing`] draws it): the model loops are picked on before any relax.
    /// A large design takes seconds, which the UI thread must not.
    fn show_drawing(&mut self, frame_camera: bool, reset: bool) {
        let Some(f) = self.files.clone() else { return };
        let (tx, rx) = std::sync::mpsc::channel();
        let (flags, reference) = (self.flags.clone(), self.reference.clone());
        let name = f.name.clone();
        std::thread::spawn(move || {
            let t0 = std::time::Instant::now();
            let r = rnatwine_run::loader::load_built_files(&f, &flags, reference.as_ref())
                .map(|l| (l, t0.elapsed().as_secs_f64()))
                .map_err(|e| format!("{e:#}"));
            // A closed channel means the design was closed or replaced meanwhile.
            let _ = tx.send(r);
        });
        self.drawing =
            Some(DrawingJob { name, frame_camera, reset, settings: self.settings_sig(), rx });
    }

    /// Draw a finished drawing build. One for a design no longer open is dropped.
    fn poll_drawing(&mut self) {
        let Some(d) = &self.drawing else { return };
        let got = match d.rx.try_recv() {
            Ok(r) => r,
            Err(std::sync::mpsc::TryRecvError::Empty) => return,
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                Err("the drawing build stopped without a result".into())
            }
        };
        let Some(d) = self.drawing.take() else { return };
        if self.files.as_ref().map(|f| f.name.as_str()) != Some(d.name.as_str()) {
            return;
        }
        match got {
            Ok((l, t)) => {
                if d.frame_camera {
                    self.camera = Camera::framing(&l.scene.bounds, 42_f32.to_radians());
                }
                self.loaded = Some(l);
                self.solved = None;
                self.atoms.clear();
                self.selection = None;
                self.highlight_kl = None;
                self.representation = Representation::Coarse;
                self.showing_start = false;
                // An import's manifest sits beside its `.dat`: the drawing is the input as read.
                let imported = self
                    .files
                    .as_ref()
                    .is_some_and(|f| f.dat.with_extension("import.toml").is_file());
                self.shown = Some(Shown::Initial { settings: d.settings, imported });
                self.draw_state.mark_dirty();
                if d.reset {
                    self.status = format!(
                        "{}: the pyFuRNAce drawing, not relaxed (built in {t:.2} s)",
                        d.name
                    );
                    self.load_error = None;
                } else {
                    self.status = self.status.replace("; building the drawing...", "");
                    self.status.push_str(&format!("; showing the drawing (built in {t:.2} s)"));
                }
            }
            Err(e) if d.reset => self.load_error = Some(format!("reset: {e}")),
            Err(e) => {
                self.loaded = None;
                self.shown = None;
                self.load_error = Some(format!("opened, but the drawing could not be built: {e}"));
            }
        }
    }

    /// Drop everything that belongs to the open design before `new` replaces it, the same on
    /// every open path: results, runs, exports, the assembly set up (back to a single tile:
    /// mode, joins, tube and growth settings), the loop table and the other-isomer choices (all of which name THIS design's loops or connectors). Reopening
    /// the same design keeps the isomer choices. Returns a note for the status line.
    fn forget_design(&mut self, new: &str) -> String {
        let (iso, cleared) = rnatwine_run::session::isomers_on_open(
            &self.flags.clasp_isomer_other,
            self.files.as_ref().map(|p| p.name.as_str()),
            new,
        );
        self.flags.clasp_isomer_other = iso;
        self.solved = None;
        self.last_export = None;
        self.atoms.clear();
        // Back to a single tile: the Assemble tab's mode and its tube and growth set-ups
        // are this design's too, not only the join list.
        self.assembly = AssemblyState::default();
        self.assemble_mode = crate::assemble::AssembleMode::default();
        self.lattice_ui = crate::assemble::LatticeUi::default();
        self.dendrimer = crate::assemble::DendrimerUi::default();
        self.loop_ui = crate::assemble::LoopTableUi::default();
        self.assemble_started = false;
        self.loops.clear();
        self.loops_sig = None;
        self.loops_error = None;
        self.highlight_kl = None;
        self.selection = None;
        // The design name is part of every history row so comparing arms across two
        // different designs cannot happen silently.
        self.history.clear();
        self.showing = None;
        self.compare_with = None;
        self.compare_open = false;
        self.shown = None;
        self.showing_start = false;
        self.drawing = None;
        if cleared.is_empty() {
            String::new()
        } else {
            format!(
                "; other-isomer choice for loop(s) {} cleared (they named the previous design's \
                 loops)",
                cleared.join(", ")
            )
        }
    }

    /// After a design opens: draw it as drawn, so its loops can be picked before any relax.
    fn draw_on_open(&mut self) {
        self.loaded = None;
        self.shown = None;
        self.status.push_str("; building the drawing...");
        self.show_drawing(true, false);
    }

    /// What the model on screen depends on beyond the design itself (flags, loop roles, the
    /// assembly set up) as one comparable string, so the view can say when it is out of date.
    fn settings_sig(&self) -> String {
        format!(
            "{}|{:?}|{:?}|{:?}",
            knobs::to_config_toml(&self.flags),
            self.files.as_ref().map(|f| &f.roles),
            self.assemble_mode,
            self.assembly.spec
        )
    }

    /// Draw the running relax's latest snapshot, at most four times a second. An iterate that
    /// does not match the model on screen (an assembly relaxed from one copy's drawing) is not
    /// drawn, and the line says so.
    fn live_update(&mut self) {
        const EVERY: std::time::Duration = std::time::Duration::from_millis(250);
        let Some(job) = &self.job else { return };
        let n = job.n_snapshots();
        let n_iter = job.last.map_or(0, |p| p.n_iter);
        let phase = job.phase();
        // An assembly's iterates are positions of every copy: draw them on the assembled
        // model the worker sends as its fold starts (one per growth unit or junction state).
        if let Some(scene) = job.take_start_scene() {
            if !matches!(self.shown, Some(Shown::Live { .. })) {
                self.shown_before_live = self.shown.clone();
            }
            // An Adjust relax keeps the view and the selection: the camera follows the scene
            // into the model's frame. Any other run frames it.
            let kept = self.adjust.relaxing
                && self.loaded.as_ref().is_some_and(|old| {
                    old.scene.n_nt == scene.n_nt
                        && rnatwine_run::adjust::scene_motion(
                            &old.scene.pos,
                            &scene.pos,
                            (0..scene.n_nt).map(|i| (i, i)),
                        )
                        .map(|(r, t)| self.camera.follow(r, t))
                        .is_some()
                });
            if !kept {
                self.camera = Camera::framing(&scene.bounds, 42_f32.to_radians());
                self.selection = None;
            }
            self.loaded = Some(Loaded { scene, build_s: 0.0, solve_s: 0.0 });
            self.atoms.clear();
            self.highlight_kl = None;
            self.showing_start = false;
            self.representation = Representation::Coarse;
            self.shown = Some(Shown::Live { n_iter, drawn: true, phase: phase.clone() });
            self.draw_state.mark_dirty();
        }
        if n == self.live_seen || self.live_at.is_some_and(|t| t.elapsed() < EVERY) {
            if let Some(Shown::Live { n_iter: k, phase: p, .. }) = &mut self.shown {
                *k = n_iter;
                *p = phase;
            }
            return;
        }
        let Some(x) = job.preview() else { return };
        self.live_seen = n;
        self.live_at = Some(std::time::Instant::now());
        if !matches!(self.shown, Some(Shown::Live { .. })) {
            self.shown_before_live = self.shown.clone();
            // Truss strain and bending change are evaluated where the scene was built and
            // would stand still while the structure moves; shift from built follows each iterate.
            if matches!(self.view.colour_mode, ColourMode::Strain | ColourMode::BendChange) {
                self.view.colour_mode = ColourMode::Displacement;
            }
        }
        let mut drawn = false;
        if let Some(l) = self.loaded.as_mut() {
            if self.showing_start {
                l.scene.swap_geometry();
                self.showing_start = false;
            }
            drawn = l.scene.show_iterate(&x);
        }
        if drawn {
            self.representation = Representation::Coarse;
            self.draw_state.mark_dirty();
        }
        self.shown = Some(Shown::Live { n_iter, drawn, phase });
    }

    /// A relax ended without a result: a drawn live iterate stays, labeled as such; otherwise
    /// the view is what it was before the relax.
    fn end_live(&mut self, why: &str, n_iter: usize) {
        self.shown = match self.shown.take() {
            Some(Shown::Live { drawn: true, n_iter: k, .. }) => {
                Some(Shown::Stopped { n_iter: n_iter.max(k), why: why.into() })
            }
            Some(Shown::Live { drawn: false, .. }) => self.shown_before_live.take(),
            other => other,
        };
        self.shown_before_live = None;
        self.job_settings = None;
        self.live_seen = 0;
        self.live_at = None;
    }

    /// Switch a relaxed scene between its relaxed geometry and the one its relax started from.
    fn set_showing_start(&mut self, start: bool) {
        if start == self.showing_start {
            return;
        }
        let Some(l) = self.loaded.as_mut() else { return };
        l.scene.swap_geometry();
        self.showing_start = start;
        // The full-atom view follows the switch.
        self.atoms_restart = true;
        self.shown = match self.shown.take() {
            Some(Shown::Relaxed { run, copies, settings, quick }) if start => {
                Some(Shown::RelaxStart { run, copies, settings, quick })
            }
            Some(Shown::RelaxStart { run, copies, settings, quick }) if !start => {
                Some(Shown::Relaxed { run, copies, settings, quick })
            }
            other => other,
        };
        self.draw_state.mark_dirty();
    }

    /// The line saying what the viewport is drawing, over its top left corner.
    fn paint_view_label(&self, ui: &egui::Ui, rect: egui::Rect) {
        let Some(s) = &self.shown else { return };
        let mut text = s.label(&self.settings_sig());
        if self.representation == Representation::Atomistic {
            text.push_str(&format!("  |  full atom, {}", geometry_word(self.atoms_geometry())));
        }
        let colour =
            if s.provisional() { Color32::from_rgb(255, 196, 84) } else { Color32::from_gray(235) };
        let painter = ui.painter_at(rect);
        let galley = painter.layout_no_wrap(text, egui::FontId::proportional(14.0), colour);
        let at = rect.left_top() + egui::vec2(12.0, 10.0);
        let bg = egui::Rect::from_min_size(
            at - egui::vec2(7.0, 4.0),
            galley.size() + egui::vec2(14.0, 8.0),
        );
        painter.rect_filled(bg, 4.0, Color32::from_black_alpha(170));
        painter.galley(at, galley, colour);
    }

    /// Act on the start screen or the saved-setups row.
    fn apply_start_choice(&mut self, c: crate::assemble::StartChoice) {
        use crate::assemble::{AssembleMode, StartChoice};
        match c {
            StartChoice::Mode(mode, alone) => {
                self.assemble_mode = mode;
                if alone {
                    self.assembly.adopt(None);
                }
            }
            StartChoice::Load(p) => self.load_config_from(&p),
            StartChoice::Save(name) => {
                let Some(f) = self.files.clone() else { return };
                let spec = if self.assemble_mode == AssembleMode::Lattice {
                    match self
                        .lattice_ui
                        .to_lattice()
                        .and_then(|l| AssemblySpec::from_lattice(l).map_err(|e| e.to_string()))
                    {
                        Ok(s) => Some(s),
                        Err(e) => {
                            self.load_error = Some(format!("not saved: {e}"));
                            return;
                        }
                    }
                } else {
                    self.assembly.spec.clone()
                };
                match rnatwine_run::setups::save_setup(
                    &f,
                    &name,
                    &self.flags,
                    spec.as_ref(),
                    f.roles.as_ref(),
                ) {
                    Ok(p) => {
                        self.status = format!("setup saved: {}", p.display());
                        self.load_error = None;
                    }
                    Err(e) => self.load_error = Some(format!("not saved: {e:#}")),
                }
            }
        }
    }

    /// Open a config and adopt its `[flags]` and `[assembly]` blocks.
    fn load_config_dialog(&mut self) {
        let Some(p) = rfd::FileDialog::new().add_filter("TOML", &["toml"]).pick_file() else {
            return;
        };
        self.load_config_from(&p);
    }

    /// Adopt a config file's `[flags]`, `[assembly]` and `[loops]`. A lattice goes to the
    /// Tube / sheet panel, a join list to Tile / copies.
    fn load_config_from(&mut self, p: &std::path::Path) {
        let p = p.to_path_buf();
        match Config::load(&p) {
            Ok(mut c) => {
                if let Some(l) = c.assembly.as_ref().and_then(|a| a.lattice.clone()) {
                    self.lattice_ui = crate::assemble::LatticeUi::from_lattice(&l);
                    self.assemble_mode = crate::assemble::AssembleMode::Lattice;
                    c.assembly = None;
                } else if c.assembly.is_some() {
                    self.assemble_mode = crate::assemble::AssembleMode::Copies;
                }
                self.assemble_started = true;
                self.flags = c.flags;
                self.flag_error = knobs::validate(&self.flags).err();
                if let Some(f) = self.files.clone() {
                    if self.assembly.read_for.as_ref() != Some(&f.name) {
                        self.assembly.for_design(&f);
                    }
                }
                let n = c.assembly.as_ref().map_or(0, |a| a.joins.len());
                // The config's [loops] are this run's given roles; a declared loop its join
                // list joins shows as join.
                let full: Vec<String> = self
                    .assembly
                    .connectors
                    .iter()
                    .filter(|k| k.status == assembly_ui::ConnectorStatus::Internal)
                    .map(|k| k.key.clone())
                    .collect();
                let mut roles = c.loops.clone().unwrap_or_default();
                for j in c.assembly.iter().flat_map(|a| a.joins.iter()) {
                    for site in [&j.a.site, &j.b.site] {
                        if full.contains(site) {
                            roles
                                .insert(site.clone(), rnatwine_core::model::loop_roles::Role::Join);
                        }
                    }
                }
                if let Some(f) = self.files.as_mut() {
                    f.roles = (!roles.is_empty()).then_some(roles);
                }
                self.assembly.adopt(c.assembly);
                self.status = format!(
                    "config loaded from {}: parameters{}",
                    p.display(),
                    if n == 0 {
                        ", no [assembly] block".to_string()
                    } else {
                        format!(", [assembly] with {n} join(s)")
                    }
                );
                self.load_error = None;
            }
            // A config naming an out-of-scope term is an error; the message names the
            // term and the reason.
            Err(e) => self.load_error = Some(format!("{e}")),
        }
    }

    /// Write the live flags and join list as a config the CLI reads.
    fn save_config_dialog(&mut self) {
        let Some(p) = rfd::FileDialog::new()
            .add_filter("TOML", &["toml"])
            .set_file_name("parameters.toml")
            .save_file()
        else {
            return;
        };
        let mut text = knobs::to_config_toml_with(&self.flags, self.assembly.spec.as_ref());
        if let Some(r) =
            self.files.as_ref().and_then(|f| f.roles.as_ref()).filter(|r| !r.is_empty())
        {
            text.push_str("\n[loops]\n");
            for (k, role) in r {
                text.push_str(&format!("{k:?} = \"{}\"\n", role.as_str()));
            }
        }
        match std::fs::write(&p, text) {
            Ok(()) => self.status = format!("config saved to {}", p.display()),
            Err(e) => self.load_error = Some(format!("writing {}: {e}", p.display())),
        }
    }

    /// The results panel: the four metrics, termination, and the KL table.
    fn results_panel(&mut self, ui: &mut egui::Ui) {
        let Some(l) = &self.loaded else {
            ui.label("No result. Load a design and solve it.");
            return;
        };
        let scene = &l.scene;
        ui.heading(&scene.name);
        ui.label(format!("{} nucleotides", scene.n_nt));
        ui.separator();
        ui.heading("Metrics");
        Self::metrics_panel(ui, scene);
        if let Some(sc) = self.solved.as_ref().and_then(|s| s.lattice_score()) {
            ui.separator();
            ui.heading("Lattice");
            match sc {
                Ok(sc) => crate::assemble::score_view(ui, &sc),
                Err(e) => {
                    ui.colored_label(ui_hex(palette::AMBER), format!("not scored: {e}"));
                }
            }
        }
        ui.separator();
        ui.heading("Kissing loops");
        Self::kl_panel(ui, scene);

        // The crossover caveat: a bare "0" would read as a structural fact.
        let n_crossovers = scene
            .bonds
            .iter()
            .filter(|b| b.kind == rnatwine_run::scene::BondKind::Crossover)
            .count();
        if n_crossovers == 0 {
            ui.separator();
            ui.colored_label(
                ui_hex(palette::AMBER),
                "0 crossovers classified. CROSSOVER_THRESHOLD_OXU = 1.2 oU, and a design \
                 whose crossover steps fall just under it has all of them read as backbone. \
                 This reproduces a documented upstream defect and is NOT a statement about \
                 the design.",
            );
        }
        if let Some(n) = &self.atomistic_note {
            ui.separator();
            ui.heading("Full atom");
            ui.label(n);
        }
        self.assembly_results(ui);
    }

    /// What an `[assembly]` run actually built, when the run had one.
    ///
    /// Absent entirely for a design with no assembly block. The per-copy strain is
    /// shown with the termination of its own `E_1` reference, because a reference that
    /// stalled makes the figure a bound rather than a measurement — the number alone
    /// would read as a measurement either way.
    fn assembly_results(&self, ui: &mut egui::Ui) {
        let Some(s) = &self.solved else { return };
        let Some(plan) = &s.case.assembly else { return };
        ui.separator();
        ui.heading("Assembly");
        ui.label(
            RichText::new(format!(
                "{}, {} inter-copy join(s), {} loop(s) left as the design declares them",
                plan.copies_line(),
                plan.joins.len(),
                plan.intra_keys.len()
            ))
            .strong(),
        );
        let Some(b) = &s.copy_baseline else { return };
        let strain = b.per_copy_strain(s.energy, plan.copies);
        let (e1, used) = b.e1();
        if b.cut.is_empty() {
            ui.label(format!(
                "per-copy strain {strain:.3} pN.nm   [(E_N - N*E_1)/N; E_N = {:.3} over {} \
                 copies, E_1 = {:.3} = ONE copy relaxed under the same flags with the joined \
                 sites left unrestrained]",
                s.energy, plan.copies, b.energy
            ));
        } else {
            let cut: Vec<String> = b
                .cut
                .iter()
                .map(|c| {
                    if c.stands_for > 1 {
                        format!(
                            "cut copy {} {:.3} (stands for all {})",
                            c.copy, c.energy, c.stands_for
                        )
                    } else {
                        format!("cut copy {} {:.3}", c.copy, c.energy)
                    }
                })
                .collect();
            ui.label(format!(
                "per-copy strain {strain:.3} pN.nm   [(E_N - N*E_1)/N; E_N = {:.3} over {} \
                 copies, E_1 = {e1:.3} = the lower of the lone copy {:.3} and {}, each ONE copy \
                 relaxed under the same flags with the joined sites left unrestrained; used: {}]",
                s.energy,
                plan.copies,
                b.energy,
                cut.join(", "),
                match used {
                    rnatwine_run::session::StrainReference::Lone => "the lone copy".to_string(),
                    rnatwine_run::session::StrainReference::Cut(i) => {
                        format!("cut copy {}", b.cut[i].copy)
                    }
                }
            ));
        }
        let label = b.e1_report().termination_label();
        if strain < 0.0 || !label.starts_with("converged") {
            ui.colored_label(
                ui_hex(palette::AMBER),
                format!(
                    "The E_1 reference terminated {label} (gradient ratio {:.2e}){}. Read \
                     the strain as a BOUND, not a measurement.",
                    b.e1_report().grad_ratio,
                    if strain < 0.0 {
                        ", and E_N/N is below E_1, so the reference did not reach as low \
                         an internal energy as a copy does in the assembly"
                    } else {
                        ""
                    }
                ),
            );
        }
    }

    /// The Compare panel: this session's runs, and the A/B between two of them.
    /// Reports all four metrics and termination label for both arms, plus per-KL
    /// gap and twist error rather than energy or a bare `formed` boolean.
    #[allow(clippy::too_many_lines)]
    fn compare_panel(&mut self, ui: &mut egui::Ui) {
        if self.history.is_empty() {
            ui.label(
                "No runs yet. Solve a design, change a parameter, and press Re-run — both \
                 results are kept and appear here side by side.",
            );
            return;
        }

        // ── the run list ────────────────────────────────────────────────────
        ui.heading("Runs this session");
        ui.label(
            RichText::new(format!(
                "{} of at most {} kept ({} evicted, oldest first), about {:.1} MB. The run on \
                 screen is never evicted.",
                self.history.len(),
                rnatwine_run::history::CAPACITY,
                self.history.evicted,
                self.history.bytes() as f64 / 1e6
            ))
            .small()
            .italics(),
        );

        let mut show: Option<usize> = None;
        let mut set_a: Option<usize> = None;
        egui::Grid::new("runs").striped(true).num_columns(6).show(ui, |ui| {
            ui.label(RichText::new("run").strong());
            ui.label(RichText::new("parameters").strong());
            ui.label(RichText::new("termination").strong());
            ui.label(RichText::new("energy").strong());
            ui.label(RichText::new("winding").strong());
            ui.label("");
            ui.end_row();
            for e in self.history.entries() {
                let on_screen = self.showing == Some(e.id);
                let mut tag = RichText::new(format!("#{}", e.id)).monospace();
                if on_screen {
                    tag = tag.strong();
                }
                ui.label(tag);
                ui.colored_label(
                    if e.adopted { ui.visuals().text_color() } else { ui_hex(palette::AMBER) },
                    short(&e.arm, 32),
                )
                .on_hover_text(&e.arm);
                let t = e.report.termination;
                ui.colored_label(
                    if t == rnatwine_core::model::Termination::Converged && !e.report.stalled {
                        ui.visuals().text_color()
                    } else {
                        ui_hex(palette::AMBER)
                    },
                    e.report.termination_label(),
                );
                ui.label(RichText::new(format!("{:.4}", e.energy)).monospace());
                let w = e.report.winding_defects;
                ui.colored_label(
                    if w == 0 { ui.visuals().text_color() } else { ui_hex(palette::AMBER) },
                    format!("{w}/{}", e.report.stacks_total),
                );
                ui.horizontal(|ui| {
                    if ui
                        .add_enabled(!on_screen, egui::Button::new("view").small())
                        .on_hover_text("Draw this run's geometry in the viewer.")
                        .clicked()
                    {
                        show = Some(e.id);
                    }
                    if ui
                        .add_enabled(
                            self.compare_with != Some(e.id),
                            egui::Button::new("compare to").small(),
                        )
                        .clicked()
                    {
                        set_a = Some(e.id);
                    }
                });
                ui.end_row();
            }
        });
        if let Some(id) = show {
            self.show_run(id);
        }
        if let Some(id) = set_a {
            self.compare_with = Some(id);
            self.compare_open = true;
        }

        // A/B comparison view: ONLY when asked for, by "compare to" on a run.
        if !self.compare_open {
            ui.label(
                RichText::new(
                    "Press \"compare to\" on a run to compare it with the run on screen.",
                )
                .small()
                .italics(),
            );
            return;
        }
        let Some(b_id) = self.showing.or_else(|| self.history.latest().map(|e| e.id)) else {
            return;
        };
        let Some(a_id) = self.compare_with.filter(|id| *id != b_id) else {
            ui.separator();
            ui.label("The run chosen to compare is the one on screen. View another run, or pick a different one.");
            if ui.button("close comparison").clicked() {
                self.compare_open = false;
                self.compare_with = None;
            }
            return;
        };
        let (Some(a), Some(b)) = (self.history.get(a_id), self.history.get(b_id)) else {
            return;
        };
        let c = rnatwine_run::history::compare(a, b);

        ui.separator();
        ui.horizontal(|ui| {
            ui.heading("Comparison");
            if ui.button("close").clicked() {
                self.compare_open = false;
                self.compare_with = None;
            }
        });
        ui.label(RichText::new(format!("A: {}", short(&c.a_label, 60))).monospace())
            .on_hover_text(&c.a_label);
        ui.label(RichText::new(format!("B: {}", short(&c.b_label, 60))).monospace())
            .on_hover_text(&c.b_label);
        if let Some(cav) = &c.caveat {
            ui.colored_label(ui_hex(palette::AMBER), format!("CAVEAT: {cav}"));
        }

        ui.label(RichText::new("parameter changes A -> B").strong());
        if c.flag_changes.is_empty() {
            ui.label(RichText::new("(none)").italics());
        } else {
            for ch in &c.flag_changes {
                ui.label(RichText::new(ch).monospace());
            }
        }

        ui.separator();
        egui::Grid::new("ab").striped(true).num_columns(4).show(ui, |ui| {
            ui.label(RichText::new("metric").strong());
            ui.label(RichText::new("A").strong());
            ui.label(RichText::new("B").strong());
            ui.label(RichText::new("delta").strong());
            ui.end_row();
            for m in &c.metrics {
                ui.label(m.name.to_string());
                ui.label(RichText::new(&m.a).monospace());
                ui.label(RichText::new(&m.b).monospace().strong());
                if m.changed {
                    ui.colored_label(ui_hex(palette::AMBER), RichText::new(&m.delta).monospace());
                } else {
                    ui.label(RichText::new("=").weak());
                }
                ui.end_row();
            }
        });
        ui.label(
            RichText::new(
                "Read all four together and read the termination first: a low energy with 60 \
                 clashes is not a good structure, and a capped run is not a minimum at all.",
            )
            .small()
            .italics(),
        );
        if c.energy_incomparable {
            ui.colored_label(ui_hex(palette::RED), rnatwine_run::history::ENERGY_NOT_COMPARABLE);
        }

        // Per-KL detail: gap AND twist, never the boolean alone.
        if !c.kl.is_empty() {
            ui.separator();
            ui.heading("Kissing loops");
            egui::Grid::new("abkl").striped(true).num_columns(6).show(ui, |ui| {
                for h in [
                    "loop",
                    "gap A (A)",
                    "gap B (A)",
                    "twist A (deg)",
                    "twist B (deg)",
                    "formed A/B",
                ] {
                    ui.label(RichText::new(h).strong());
                }
                ui.end_row();
                for k in &c.kl {
                    ui.label(RichText::new(&k.key).monospace());
                    ui.label(RichText::new(format!("{:.3}", k.gap_a)).monospace());
                    ui.label(RichText::new(format!("{:.3}", k.gap_b)).monospace());
                    ui.label(RichText::new(format!("{:.2}", k.twist_a)).monospace());
                    ui.label(RichText::new(format!("{:.2}", k.twist_b)).monospace());
                    ui.label(format!(
                        "{}/{}{}",
                        if k.formed_a { "yes" } else { "no" },
                        if k.formed_b { "yes" } else { "no" },
                        if k.was_closed { "  (pre-closed)" } else { "" }
                    ));
                    ui.end_row();
                }
            });
            ui.label(
                RichText::new(
                    "`formed` is a 5-degree TWIST REGISTER test, not a distance test. A design \
                     can read 0 formed with every rung gap closed, because the coarse KL \
                     template is underwound at 19.1 deg/bp against 28-30 in the deposits. \
                     Read the gap and the twist, not the boolean.",
                )
                .small()
                .italics(),
            );
        }

        ui.separator();
        ui.label(RichText::new("Both arms, in full:").strong());
        ui.label(RichText::new(c.a_row.summary()).monospace().small());
        ui.label(RichText::new(c.b_row.summary()).monospace().small());
        if ui.button("Copy this comparison").clicked() {
            ui.ctx().copy_text(c.text());
            self.status = "comparison copied".into();
        }
        ui.label(
            RichText::new(
                "Turn on the built overlay in the View tab to see either run against the \
                 as-built geometry.",
            )
            .small()
            .italics(),
        );
    }

    /// The view panel: color, visibility, framing.
    fn view_panel(&mut self, ui: &mut egui::Ui) {
        let Some(l) = &self.loaded else {
            ui.label("Load a design to begin.");
            return;
        };
        let scene = &l.scene;
        let mut dirty = false;
        egui::ComboBox::from_label("color by")
            .selected_text(self.view.colour_mode.label())
            .show_ui(ui, |ui| {
                for m in ColourMode::all() {
                    dirty |=
                        ui.selectable_value(&mut self.view.colour_mode, m, m.label()).changed();
                }
            });
        // Each ramp states its own quantity, units and cap: a caption reused
        // across them would be wrong for one.
        match self.view.colour_mode {
            ColourMode::Strain => {
                ui.label(RichText::new(scene.strain_caveat()).small().italics());
            }
            ColourMode::Displacement => {
                ui.label(RichText::new(scene.displacement_caveat()).small().italics());
            }
            _ => {}
        }
        // Keyed on `colour_mode` so the caption survives a switch to full-atom view,
        // since the ramp encodes a rank, not nanometres; CPK carries no such map.
        if self.representation == Representation::Atomistic {
            let note = match self.atom_colouring {
                crate::atomistic::AtomColouring::Residue => {
                    "The full-atom view carries this ramp: every atom takes its \
                     nucleotide's color."
                }
                crate::atomistic::AtomColouring::Element => {
                    "NOT APPLIED to the full-atom view, which is currently colored \
                     by element (CPK). The caption above describes the coarse ramp \
                     only."
                }
            };
            ui.label(RichText::new(note).small().italics());
        }
        dirty |= ui.checkbox(&mut self.view.show_relaxed, "relaxed").changed();
        dirty |= ui.checkbox(&mut self.view.show_built, "built overlay").changed();
        dirty |= ui.checkbox(&mut self.view.show_rungs, "base-pair rungs").changed();
        dirty |= ui.checkbox(&mut self.view.show_kl, "KL bonds").changed();
        if !scene.bkl_units.is_empty() {
            dirty |= ui.checkbox(&mut self.view.show_bkl, "undeclared bKLs").changed();
        }
        dirty |= ui.checkbox(&mut self.view.show_crossovers, "crossovers").changed();
        dirty |= ui.checkbox(&mut self.view.show_clashes, "clash markers").changed();
        dirty |= ui
            .checkbox(&mut self.view.dim_unhighlighted, "dim unhighlighted geometry")
            .on_hover_text(
                "At 2573 nt the neutral backbone is ~90% of the ink and competes with the \
                 callouts. Applies only while something is highlighted.",
            )
            .changed();
        if dirty {
            self.draw_state.mark_dirty();
        }

        // Full-atom controls, shown only when that representation is active.
        if self.representation == Representation::Atomistic {
            ui.separator();
            ui.heading("Full atom");
            if let Some(n) = &self.atomistic_note {
                ui.label(RichText::new(n).small().italics());
            }
            let mut adirty = false;
            adirty |= ui
                .selectable_value(
                    &mut self.atom_colouring,
                    crate::atomistic::AtomColouring::Element,
                    "color by element (CPK)",
                )
                .changed();
            adirty |= ui
                .selectable_value(
                    &mut self.atom_colouring,
                    crate::atomistic::AtomColouring::Residue,
                    "color by the nucleotide ramp",
                )
                .on_hover_text(
                    "Carries the color mode above into the atomistic view, so a shift or \
                     strain map survives the representation switch.",
                )
                .changed();
            adirty |= ui
                .add(egui::Slider::new(&mut self.atom_ball_scale, 0.25..=2.5).text("ball scale"))
                .changed();
            if adirty {
                self.draw_state.mark_dirty();
            }
        }

        ui.separator();
        ui.heading("Framing");
        ui.label(
            RichText::new(
                "The canonical frame is the default and is the frame every reference \
                 render used. These presets rotate the camera only — no number changes.",
            )
            .small()
            .italics(),
        );
        let aspects = framing_aspects(&scene.bounds);
        for (p, ratio) in aspects {
            let label = match p {
                ViewPreset::Canonical => "canonical (down the normal)",
                ViewPreset::DownLong => "down the long axis (cross-section)",
                ViewPreset::DownSecond => "down the second axis",
                ViewPreset::RollQuarter => "quarter roll",
            };
            if ui.button(format!("{label} — {ratio:.2}:1")).clicked() {
                self.camera.view_preset(p);
            }
        }
        if ui.button("quarter roll").clicked() {
            self.camera.view_preset(ViewPreset::RollQuarter);
        }
        if ui.button("Reset view").clicked() {
            self.camera = Camera::framing(&scene.bounds, 42_f32.to_radians());
        }

        ui.separator();
        ui.heading("Legend");
        for (label, hex) in [
            ("crossover", palette::CROSSOVER),
            ("KL formed", palette::BLUE),
            ("KL not registered", palette::RED),
            ("undeclared bKL", palette::BKL),
            ("hard clash", palette::RED),
            ("close contact", palette::AMBER),
        ] {
            ui.colored_label(ui_hex(hex), label);
        }
        if let Some(sel) = self.selection {
            ui.separator();
            ui.heading("Selection");
            ui.label(describe_nucleotide(scene, sel));
        }
    }

    /// Turn the scene into instance data, if anything has invalidated it.
    ///
    /// Must be called once per frame before any panel draws, not from the viewport
    /// paint closure — see [`crate::drawstate`]. No-op when nothing is dirty.
    ///
    /// Reads the cached [`Self::atoms`] for the atomistic branch; never builds them,
    /// since that is a solve-time cost. Falls back to coarse view if uncached.
    fn rebuild_if_needed(&mut self) {
        if !self.draw_state.is_dirty() {
            return;
        }
        if let Some(l) = &self.loaded {
            let mut opts = self.view.clone();
            opts.selected = self.selection;
            opts.highlight_kl = self.highlight_kl.or(opts.highlight_kl);
            if self.showing_start {
                opts.show_clashes = false;
            }
            let atomistic = self.representation == Representation::Atomistic;
            self.draw = Arc::new(match (atomistic, self.atoms.get(self.atoms_geometry())) {
                (true, Some(v)) => {
                    let s = &v.build.structure;
                    // Residue colours come from the same ramp the coarse view uses,
                    // so a strain- or displacement-coloured atomistic view agrees
                    // with the nucleotide view it replaced.
                    let cap = opts.strain_cap.unwrap_or_else(|| l.scene.strain_cap());
                    let cols = l.scene.colours(opts.colour_mode, cap);
                    // The scene's frame, so the atoms land in the same space as
                    // the coarse geometry. Omitting it draws the molecule in the
                    // design's raw coordinates.
                    crate::atomistic::draw_atoms(
                        s,
                        self.atom_colouring,
                        &cols,
                        self.atom_ball_scale,
                        crate::atomistic::STICK_RADIUS_NM,
                        Some(&l.scene.frame),
                    )
                }
                _ => build_draw::build(&l.scene, &opts),
            });
        }
        // Clears dirty and raises the upload debt together — see `crate::drawstate`.
        self.draw_state.rebuilt();
    }

    /// The KL table. Never a bare boolean — see the module docs.
    fn kl_panel(ui: &mut egui::Ui, scene: &Scene) {
        let stats = scene.kl_stats();
        ui.label(
            RichText::new(format!(
                "{}/{} formed  (5-degree twist-register test, NOT a distance test)",
                scene.report_summary.kl_formed.0, scene.report_summary.kl_formed.1
            ))
            .strong(),
        );
        for (mode, n, gap, twist) in &stats.by_mode {
            ui.label(
                RichText::new(format!(
                    "  {n} x {}  —  mean gap {gap:.3} A, mean twist error {twist:.3} deg",
                    mode.label()
                ))
                .color(match mode {
                    FailureMode::Formed => ui_hex(palette::BLUE),
                    FailureMode::MisRegistered => ui_hex(palette::AMBER),
                    FailureMode::Travelled => ui_hex(palette::RED),
                    FailureMode::GapOpen => ui_hex(palette::BKL),
                }),
            );
        }
        if stats.by_mode.len() > 1 {
            ui.label(
                RichText::new(
                    "Populations are listed separately, not averaged: a loop that had to \
                     travel and a loop that failed to re-register are different failures.",
                )
                .small()
                .italics(),
            );
        }

        ui.separator();
        egui::ScrollArea::vertical().max_height(220.0).show(ui, |ui| {
            egui::Grid::new("kl_grid").striped(true).show(ui, |ui| {
                ui.label(RichText::new("KL").strong());
                ui.label(RichText::new("gap (A)").strong());
                ui.label(RichText::new("twist err (deg)").strong());
                ui.label(RichText::new("outcome").strong());
                ui.end_row();
                for u in &scene.kl_units {
                    ui.label(&u.key);
                    ui.label(format!("{:.3}", u.gap_ang));
                    ui.label(format!("{:.3}", u.twist_error_deg));
                    let m = u.failure_mode();
                    ui.label(RichText::new(m.label()).color(match m {
                        FailureMode::Formed => ui_hex(palette::BLUE),
                        FailureMode::MisRegistered => ui_hex(palette::AMBER),
                        FailureMode::Travelled => ui_hex(palette::RED),
                        FailureMode::GapOpen => ui_hex(palette::BKL),
                    }));
                    ui.end_row();
                }
            });
        });

        if !scene.bkl_units.is_empty() {
            ui.separator();
            ui.label(
                RichText::new(format!(
                    "{} undeclared bKL(s), recovered from the dot-paren",
                    scene.bkl_units.len()
                ))
                .color(ui_hex(palette::BKL))
                .strong(),
            );
            ui.label(
                RichText::new(
                    "Not in the pseudoknot dict, so check() never scores them: no formed \
                     test exists for these. Their base pairs are restrained as ordinary \
                     base pairs.",
                )
                .small()
                .italics(),
            );
            for (i, b) in scene.bkl_units.iter().enumerate() {
                ui.label(RichText::new(format!("  {}", b.describe(i))).small());
            }
        }
    }

    fn metrics_panel(ui: &mut egui::Ui, scene: &Scene) {
        let r = &scene.report_summary;
        // All four metrics, never energy alone: a low energy with many clashes is
        // not a good structure.
        egui::Grid::new("metrics").striped(true).show(ui, |ui| {
            ui.label("energy");
            ui.label(format!("{:.4}", r.energy));
            ui.end_row();
            ui.label("termination");
            let warn = r.termination != "converged" || r.stalled;
            ui.label(RichText::new(&r.termination_label).color(if warn {
                ui_hex(palette::RED)
            } else {
                ui_hex(palette::BLUE)
            }));
            ui.end_row();
            ui.label("RMSD (nm)");
            ui.label(format!("{:.4}", r.rmsd_nm));
            ui.end_row();
            ui.label("KL formed");
            ui.label(format!("{}/{}", r.kl_formed.0, r.kl_formed.1));
            ui.end_row();
            // Its own row, next to the fraction it is not part of: a KL with no partner
            // is unrestrained by design, not a loop that failed to form.
            if r.kl_unpaired > 0 {
                ui.label("KL unpaired (no partner, unrestrained)");
                let partnered = r.kl_unpaired_partner_in_structure;
                let text = if partnered > 0 {
                    format!("{} — {partnered} WITH A DOT-BRACKET PARTNER", r.kl_unpaired)
                } else {
                    r.kl_unpaired.to_string()
                };
                ui.label(RichText::new(text).color(if partnered > 0 {
                    ui_hex(palette::RED)
                } else {
                    ui_hex(palette::BLUE)
                }));
                ui.end_row();
            }
            ui.label("stacks disturbed");
            ui.label(format!("{}/{}", r.stacks.0, r.stacks.1));
            ui.end_row();
            ui.label("winding defects (|net twist| > 180 deg)");
            ui.label(RichText::new(r.winding_defects.to_string()).color(
                if r.winding_defects > 0 { ui_hex(palette::RED) } else { ui_hex(palette::BLUE) },
            ));
            ui.end_row();
            ui.label(rnatwine_core::analysis::report::HARD_CLASHES_METRIC);
            ui.label(RichText::new(r.n_clashes.to_string()).color(if r.n_clashes > 0 {
                ui_hex(palette::RED)
            } else {
                ui_hex(palette::BLUE)
            }));
            ui.end_row();
            ui.label(format!(
                "close contacts ({:.2}-0.60)",
                rnatwine_core::analysis::report::CLASH_HARD_NM
            ));
            ui.label(r.n_contacts_soft.to_string());
            ui.end_row();
        });
        if r.termination != "converged" {
            ui.label(
                RichText::new(
                    "Termination is not 'converged'. Capped is not converged, settled (the \
                     shape stopped changing) is not a minimum, and an abnormal exit is suspect \
                     whatever the energy.",
                )
                .color(ui_hex(palette::RED))
                .small(),
            );
        } else if r.stalled {
            ui.label(
                RichText::new(format!(
                    "Converged by the function-reduction test only — {}",
                    rnatwine_core::model::Termination::STALL_CAVEAT
                ))
                .color(ui_hex(palette::RED))
                .small(),
            );
        }
    }
}

impl eframe::App for RnatwineApp {
    // egui 0.36's entry point: `App::ui` receives a `&mut Ui` (the whole-window
    // one) and panels nest inside it, rather than `update` receiving a
    // `Context` that panels attach themselves to.
    fn ui(&mut self, root: &mut egui::Ui, _frame: &mut eframe::Frame) {
        // A solve runs on a worker thread; without this the window only
        // repaints on input and the progress readout appears frozen.
        self.poll_solve();
        self.poll_atomistic();
        self.poll_drawing();
        self.poll_adjust();
        self.adjust_track_view(root.ctx());
        let act = self.import_ui.as_mut().and_then(|d| d.show(root.ctx()));
        if self.import_ui.as_ref().is_some_and(|d| !d.open) {
            self.import_ui = None;
        }
        if let Some(crate::import_ui::Action::Open(p)) = act {
            self.adopt(&p);
            self.tab = Tab::Designs;
        }
        if self.job.is_some()
            || self.atomistic_job.is_some()
            || self.drawing.is_some()
            || self.adjust.busy()
        {
            // Four frames a second keep the readout and the live view current without the UI
            // thread competing with the solve; input events still repaint at once.
            root.ctx().request_repaint_after(std::time::Duration::from_millis(250));
        }

        // Geometry is rebuilt here, before any panel draws, so it happens once per frame
        // regardless of tab. `DrawState::rebuilt` signals the upload to the paint site.
        let rebuilt = self.draw_state.is_dirty();
        self.rebuild_if_needed();
        // A solve finishing, or a run being shown, can arrive from a worker thread or a
        // side-panel click, not necessarily an event that schedules another frame.
        if rebuilt {
            root.ctx().request_repaint();
        }

        egui::containers::Panel::top("top").show(root, |ui| {
            ui.horizontal(|ui| {
                egui::widgets::global_theme_preference_switch(ui);
                self.relax_button(ui);
                ui.separator();
                for (t, label) in [
                    (Tab::Designs, "Designs"),
                    (Tab::Parameters, "Parameters"),
                    (Tab::Assemble, "Assemble"),
                    (Tab::Adjust, "Adjust"),
                    (Tab::Results, "Results"),
                    (Tab::View, "View"),
                ] {
                    ui.selectable_value(&mut self.tab, t, label);
                }
                ui.separator();
                let idle = self.job.is_none() && self.files.is_some();
                if ui
                    .add_enabled(
                        idle && self.drawing.is_none(),
                        egui::Button::new("Back to drawing"),
                    )
                    .on_hover_text(
                        "Show the design as pyFuRNAce drew it, unrelaxed. Earlier runs stay in \
                         Results. To recentre the picture instead, use Reset view.",
                    )
                    .clicked()
                {
                    self.reset_to_drawing();
                }
                if ui
                    .add_enabled(self.loaded.is_some(), egui::Button::new("Reset view"))
                    .on_hover_text("Frame the whole design again. Changes the camera only.")
                    .clicked()
                {
                    if let Some(l) = &self.loaded {
                        self.camera = Camera::framing(&l.scene.bounds, 42_f32.to_radians());
                    }
                }
                ui.separator();
                // One switch for the geometry drawn, coarse and full atom alike.
                if self.job.is_none()
                    && matches!(self.shown, Some(Shown::Relaxed { .. } | Shown::RelaxStart { .. }))
                {
                    let mut start = self.showing_start;
                    ui.selectable_value(&mut start, false, "Relaxed").on_hover_text(
                        "Draw the relaxed structure: the coarse model, or full atoms built on it.",
                    );
                    ui.selectable_value(&mut start, true, "Initial").on_hover_text(
                        "Draw the design as built from its drawing, before relaxing, in the same \
                         frame: the coarse model, or full atoms built on it.",
                    );
                    self.set_showing_start(start);
                    ui.separator();
                }
                // Switching representation is a draw change only: it re-solves nothing and
                // re-exports nothing, because the atoms are cached.
                if ui
                    .selectable_value(&mut self.representation, Representation::Coarse, "Coarse")
                    .clicked()
                {
                    self.draw_state.mark_dirty();
                }
                let have = self.solved.is_some();
                let on = self.representation == Representation::Atomistic;
                if ui
                    .add_enabled(have, egui::Button::selectable(on, "Full atom"))
                    .on_disabled_hover_text("Relax a design first.")
                    .on_hover_text(
                        "Full atoms for this run's coordinates, relaxed or initial as the switch \
                         says. Built once and cached, so switching back and forth costs nothing.",
                    )
                    .clicked()
                    && !on
                {
                    self.representation = Representation::Atomistic;
                    self.start_atomistic(AtomisticIntent::View);
                }
                if let Some(job) = &self.atomistic_job {
                    if ui
                        .button("Cancel build")
                        .on_hover_text(
                            "Stops at the next relief round. No structure is kept: a \
                             placement stopped part-way is not one that may be drawn.",
                        )
                        .clicked()
                    {
                        job.cancel();
                    }
                    ui.spinner();
                }
                ui.separator();
                // Truncated to the bar: a long run label must not widen the window's
                // layout. The full text is on hover.
                ui.add(egui::Label::new(&self.status).truncate()).on_hover_text(&self.status);
            });
        });

        // The side panel is bounded: no label, however long, may push the view narrower
        // than the panel's maximum allows.
        egui::containers::Panel::right("side").default_size(420.0).size_range(320.0..=640.0).show(
            root,
            |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    if let Some(e) = &self.load_error {
                        ui.colored_label(ui_hex(palette::RED), format!("FAILED:\n{e}"));
                        ui.separator();
                    }
                    ui.set_max_width(ui.available_width());
                    match self.tab {
                        Tab::Designs => {
                            self.browser_panel(ui);
                            ui.separator();
                            self.design_panel(ui);
                        }
                        Tab::Parameters => self.parameter_panel(ui),
                        Tab::Assemble => self.assemble_panel(ui),
                        Tab::Adjust => self.adjust_panel(ui),
                        Tab::Results => {
                            self.results_panel(ui);
                            ui.separator();
                            self.export_panel(ui);
                            ui.separator();
                            self.compare_panel(ui);
                        }
                        Tab::View => self.view_panel(ui),
                    }
                });
            },
        );

        egui::containers::CentralPanel::default().show(root, |ui| {
            let (rect, response) =
                ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
            if self.loaded.is_none() {
                if self.drawing.is_some() {
                    ui.painter_at(rect).text(
                        rect.center(),
                        egui::Align2::CENTER_CENTER,
                        "Building the drawing...",
                        egui::FontId::proportional(16.0),
                        Color32::from_gray(200),
                    );
                }
                return;
            }

            // Camera interaction. Left-drag orbits, right-drag or shift-drag
            // pans, scroll zooms — matches the 3Dmol.js convention.
            let d = response.drag_delta();
            if response.dragged_by(egui::PointerButton::Primary) && !ui.input(|i| i.modifiers.shift)
            {
                self.camera.orbit(d.x * 0.008, d.y * 0.008);
            } else if response.dragged() {
                self.camera.pan(d.x, d.y);
                self.adjust.centre_paused = true;
            }
            if response.hovered() {
                // Two-finger scroll and a trackpad pinch both zoom; the camera bounds each step.
                let (scroll, pinch) = ui.input(|i| (i.smooth_scroll_delta.y, i.zoom_delta()));
                if scroll.abs() > 0.0 {
                    self.camera.zoom(scroll);
                }
                if pinch != 1.0 {
                    self.camera.zoom_by(pinch);
                }
            }

            // Picking on the CPU: an exact ray cast against the same spheres the
            // GPU draws. This is far cheaper than the GPU round-trip an
            // ID-buffer readback would need.
            if response.clicked() {
                if let (Some(pos), Some(l)) = (response.interact_pointer_pos(), &self.loaded) {
                    let nx = (pos.x - rect.center().x) / (rect.width() * 0.5);
                    let ny = -(pos.y - rect.center().y) / (rect.height() * 0.5);
                    let (o, dir) = self.camera.ray(nx, ny, rect.aspect_ratio());
                    // Tolerance scaled to the drawn sphere radius, so the hit
                    // region matches what is on screen at any zoom level.
                    let tol = self.view.sphere_radius * 1.6;
                    self.selection =
                        crate::build_draw::pick_cpu(&l.scene, o, dir, tol).map(|(i, _)| i);
                    // A nucleotide in a kissing loop finds the loop's row in the loop table.
                    let unit = self
                        .selection
                        .and_then(|i| l.scene.kl_of.get(i as usize).copied().flatten());
                    self.highlight_kl = unit;
                    if let (Some(i), Some(u)) = (self.selection, unit.and_then(|u| l.scene.kl_units.get(u as usize))) {
                        let base = u.key.split('#').next().unwrap_or(&u.key);
                        if let Some(info) = self.loops.iter().find(|x| x.key == base) {
                            let [(a0, a1), (b0, b1)] = info.halves;
                            self.status = format!(
                                "nt {i}: kissing loop {base} ({}), halves nt {a0}-{a1} and {b0}-{b1}, drawn {:.1} nm apart",
                                if info.undecided() { "no role yet" } else { info.role.as_str() },
                                info.drawn_nm
                            );
                        }
                    }
                    if let Some(u) = unit.and_then(|u| l.scene.kl_units.get(u as usize)) {
                        self.loop_ui.focus =
                            Some(u.key.split('#').next().unwrap_or(&u.key).to_string());
                        self.loop_ui.scroll_to_focus = true;
                    }
                    self.draw_state.mark_dirty();
                }
            }

            // A click may have changed the selection since the hoisted rebuild ran
            // this frame, so honour it here rather than delaying the highlight.
            self.rebuild_if_needed();
            // A handle on the upload debt, not a consumed boolean: the callback's `prepare`
            // settles it after `renderer.upload(...)` actually runs, so a skipped or
            // missing prepare leaves the debt owed for the next frame.
            let upload = self.draw_state.upload_debt();

            let Some(l) = &self.loaded else { return };
            let uniforms = Uniforms::new(
                &self.camera.view(),
                &self.camera.projection(rect.aspect_ratio(), l.scene.bounds.radius()),
                rect.width(),
                rect.height(),
            );
            ui.painter().add(egui_wgpu::Callback::new_paint_callback(
                rect,
                SceneCallback {
                    data: Arc::clone(&self.draw),
                    uniforms,
                    // Raised by `rebuild_if_needed`: buffers are re-uploaded only
                    // when the instance data actually changed, so orbiting costs
                    // one small uniform write.
                    upload,
                },
            ));
            self.paint_loop_keys(ui, rect);
            self.paint_view_label(ui, rect);
        });
    }
}

/// The relaxed / pre-relax choice for the full-atom view and the export. True when it moved.
/// A drawing being built on a worker thread ([`RnatwineApp::show_drawing`]).
struct DrawingJob {
    /// The design it is for; a result for a design no longer open is dropped.
    name: String,
    /// Frame the camera on it (a design just opened) or keep the view (Reset).
    frame_camera: bool,
    reset: bool,
    /// The settings it was built under, for the line over the view.
    settings: String,
    rx: std::sync::mpsc::Receiver<Result<(Loaded, f64), String>>,
}

/// The word for a geometry in a status line or a button.
fn geometry_word(g: session::Geometry) -> &'static str {
    match g {
        session::Geometry::Built => "initial",
        session::Geometry::Relaxed => "relaxed",
    }
}
