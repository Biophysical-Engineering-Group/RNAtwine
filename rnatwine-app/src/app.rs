//! The egui shell: the interactive viewer, its controls, and the panel reporting the metrics.
//!
//! 3D rendering goes through `egui_wgpu::CallbackTrait`: `prepare` uploads uniform and
//! instance buffers; `paint` records the draws. The side panel reports gap and twist error
//! per `FailureMode`, never a bare `formed`; the strain legend says **truss strain**.
//!
//! Long-form notes: docs/app.md

use std::sync::Arc;

use eframe::egui_wgpu;
use egui::RichText;

use crate::build_draw::{self, ViewOptions};
use crate::drawstate::{DrawState, UploadDebt};
use crate::handles;
use crate::prefs::Prefs;
use crate::render::{DrawData, Renderer, SphereMode, Uniforms};
use crate::theme;
use crate::wgpu;
use rnatwine_core::config::{Config, Flags};
use rnatwine_core::model::AssemblySpec;
use rnatwine_run::assembly_ui::{self, Topology};
use rnatwine_run::breathe::Breath;
use rnatwine_run::camera::{Camera, ViewPreset};
use rnatwine_run::colour;
use rnatwine_run::discover::{self, Loadability, Scan};
use rnatwine_run::experiment;
use rnatwine_run::history::{self, History};
use rnatwine_run::knobs;
use rnatwine_run::loader::{self, Loaded};
use rnatwine_run::scene::{BondKind, ColourMode, FailureMode, Scene};
use rnatwine_run::session::{
    self, AtomisticOutcome, DesignFiles, ExportSummary, SolveHandle, SolveOutcome, Solved,
};
use rnatwine_run::shown::Shown;

mod adjust;
mod blocks_card;
pub mod capture;
mod compare;
mod maprelax;
mod nt_card;
pub mod render_mode;
mod runs;
pub mod shots;

/// A one-line description of a selected nucleotide.
/// A KL member reports gap and twist together, never a bare boolean.
/// The color modes offered, in menu order. Strain and bend are left out: the strain map
/// carries only the truss's share of the energy, so restrained loops read cold, and the bend
/// map is blank at crossovers, where it would be read.
pub(crate) const COLOUR_MENU: [ColourMode; 5] = [
    ColourMode::Uniform,
    ColourMode::Displacement,
    ColourMode::Flexibility,
    ColourMode::FiveToThree,
    ColourMode::Reference,
];

/// The rail's width, points.
const RAIL_W: f32 = 124.0;

/// The windows over the 3D view, one open at a time.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ViewWindow {
    Options,
    Camera,
}

/// The keys that save the run on screen, as a tooltip names them.
const SAVE_KEYS: &str = if cfg!(target_os = "macos") { "Cmd+S" } else { "Ctrl+S" };
/// The radius of the count of unsaved runs on the Export step, points.
const UNSAVED_BADGE_R: f32 = 9.5;
/// The turntable's speed when the app starts, degrees a second.
const TURNTABLE_DPS: f32 = 23.0;
/// The turntable speeds offered, degrees a second.
const TURNTABLE_RANGE: std::ops::RangeInclusive<f32> = 5.0..=90.0;
/// Where the View options and Camera windows stand from the view's upper left (the view
/// starts under the toolbar), points.
const VIEW_OPTIONS_AT: egui::Vec2 = egui::vec2(12.0, 12.0);
/// A view window's title bar, frame and the margin kept under it, points.
const VIEW_WINDOW_CHROME_PT: f32 = 84.0;
/// The Settings window's id, and its width, points.
const SETTINGS_ID: &str = "settings_window";
const SETTINGS_W: f32 = 340.0;
/// The View options and Camera windows' ids, by which their places are read back.
pub(crate) const VIEW_OPTIONS_ID: &str = "view_options_window";
pub(crate) const CAMERA_ID: &str = "camera_window";
/// The Camera window's width, points: the turntable's row (slider, readout, name) fills it.
const CAMERA_W: f32 = 272.0;
/// The view's label stands this far above the view's foot, points.
const VIEW_LABEL_FOOT: f32 = 14.0;
/// Room at the right end of a menu button for its chevron, points.
const CHEVRON_W: f32 = 10.0;
/// How long the settings the drawing follows must stand before it is rebuilt.
const REDRAW_SETTLE: std::time::Duration = std::time::Duration::from_millis(500);

/// One step of the workflow: which, its name, whether it can be gone to, and why not.
type StepRow = (Step, &'static str, bool, &'static str);

/// The parameters a run uses, for a status line: nothing for the standard ones.
fn arm_note(flags: &Flags) -> String {
    if knobs::is_adopted(flags) {
        String::new()
    } else {
        format!(" ({})", knobs::arm_label(flags))
    }
}

fn describe_nucleotide(scene: &Scene, i: u32) -> String {
    let mut parts = vec![format!("nt {i}")];
    if let Some(v) = scene.strain.get(i as usize) {
        parts.push(format!("strain {v:.4}"));
    }
    if let Some(d) = scene.displacement_nm.get(i as usize) {
        parts.push(format!("moved {d:.4} nm"));
    }
    // Unmeasured is stated, not shown as zero: a chain end or a nucleotide next
    // to a strand break has no curvature triple.
    if scene.bend_unmeasured.get(i as usize).copied().unwrap_or(true) {
        parts.push("bend not measured here (strand end or break)".into());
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

/// `s` cut to `n` characters with an ellipsis; the caller puts the full text on hover.
fn short(s: &str, n: usize) -> String {
    if s.chars().count() <= n {
        s.to_string()
    } else {
        format!("{}...", s.chars().take(n.saturating_sub(3)).collect::<String>())
    }
}

/// The widest of `cells` laid out on one line, each in its text style, points.
fn widest<'a>(ui: &egui::Ui, cells: impl Iterator<Item = (&'a str, &'a egui::TextStyle)>) -> f32 {
    cells.fold(0.0, |w, (t, s)| {
        let font = s.resolve(ui.style());
        w.max(ui.painter().layout_no_wrap(t.to_owned(), font, egui::Color32::WHITE).size().x)
    })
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
    /// The same coordinates with each strand drawn as laid twine: a style for stills.
    Twine,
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
    /// The app's GPU, for the Export step's image.
    gpu: Option<egui_wgpu::RenderState>,
    /// The image's renderer, made at the first export.
    image_gpu: Option<crate::image_export::ImageGpu>,
    /// The image's size, a multiple of the view's, and whether its ground is transparent.
    image_scale: u32,
    image_transparent: bool,
    /// A pyFuRNAce `.json` being written as a design through pyFuRNAce: its name, and the
    /// `.dat` written or why not ([`Self::open_json`]).
    json_open: Option<(String, std::sync::mpsc::Receiver<Result<std::path::PathBuf, String>>)>,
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
    /// Which step's page the side panel shows.
    step: Step,
    /// Which part of the Inspect step.
    inspect: InspectPage,
    /// Whether the About window (the parameters in use, read-only) is open.
    about: bool,
    /// Whether the view-options window is open.
    view_options: bool,
    /// The runs of this session written to a run file.
    saved_runs: std::collections::HashSet<usize>,
    /// The window was asked to close with unsaved runs: the dialog asking is up.
    leaving: bool,
    /// The user chose to quit without saving.
    leave_confirmed: bool,

    // ── the folder browser ─────────────────────────────────────────────
    /// The scanned folder, when one has been picked. This is the app's primary
    /// entry path; single-file opening is kept as a secondary one.
    scan: Option<Scan>,
    /// Remembered across launches, so the app reopens where the user left off.
    prefs: Prefs,
    /// The design library, found once at startup ([`crate::prefs::library`]): a checkout's
    /// `library/designs/`, or the user's copy filled from the app bundle.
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
    /// The history id of `solved`'s run.
    solved_run: Option<usize>,
    /// The thermal spread and soft modes of the current solve, by its `solve_serial`, or why
    /// they could not be had. Computed only once something asks ([`Self::poll_flex`]).
    flex: Option<(u64, Result<session::Flexibility, String>)>,
    flex_job: Option<FlexJob>,
    /// The reference compared with, and its comparison (Inspect > Compare).
    exp_ref: Option<RefCompare>,
    /// The view's lighting (Camera), for the session only.
    view_light: theme::ViewLight,
    /// A reference being read.
    reference_open: Option<RefOpen>,
    /// A PDB of the current solve written before its flexibility was known: its B-factor
    /// column is filled in when that lands.
    flex_pdb: Option<std::path::PathBuf>,
    /// The idle motion: whether it is drawn, and what is drawn.
    breathing: bool,
    breath: Breath,
    /// This frame's offsets of the relaxed structure (scene frame, nm); `None` at rest.
    breath_offsets: Option<Vec<[f32; 3]>>,
    /// How many of the modes drawn are held short of their thermal amplitude.
    breath_held: usize,
    /// Where the loop handles were drawn last frame (loop key, centre), for the next click.
    handle_spots: Vec<(String, egui::Pos2)>,
    /// For each of `handle_spots`, the first nucleotide of the half it marks (of the first
    /// half, for a handle the two halves share): what a click on it selects in Edit.
    handle_nts: Vec<u32>,
    /// Where the 3D view was drawn last frame, points.
    view_rect: egui::Rect,
    /// The nucleotide under the pointer, and its base where known.
    hover: Option<u32>,
    hover_base: Option<char>,
    /// Where the atom clicked is drawn (nm, the view's frame), in the full-atom view.
    picked_atom: Option<[f32; 3]>,
    /// Where the card's Center is gliding the camera's target.
    glide_to: Option<[f32; 3]>,
    /// The design's sequence, read from its `.top` once, keyed by that file.
    seq_cache: Option<(Option<std::path::PathBuf>, Vec<char>)>,
    /// What the card says about the selected nucleotide.
    nt_report: Option<crate::inspect::NtReport>,
    /// Whether the twine model is written with its fibres, or as smooth plies.
    mesh_fibres: bool,
    /// The Open page's search text, and each scanned design's count of saved setups.
    open_filter: String,
    open_setups: Vec<usize>,
    /// How much wider than the side panel its contents were last frame, points: 0 when
    /// they fit, as they are meant to.
    side_overflow: f32,
    /// The twine pictures (logo, busy ring, progress bar), decoded on the first frame.
    art: Option<crate::twine_ui::Art>,
    /// The widths the toolbar's two groups took in the last frame, points.
    toolbar_w: [f32; 2],
    /// How far the rail's steps ran under the buttons at its foot in the last frame,
    /// points: 0 when they fit, as they are meant to.
    rail_overlap: f32,
    /// The times of this computer's finished relaxes, for the estimate.
    timings: crate::estimate::Timings,
    /// The relax started from the Build page that is running: when it began, what it is
    /// (design, what is relaxed, nucleotides in all) and the time expected of it.
    relax_clock: Option<(std::time::Instant, crate::estimate::Record, crate::estimate::Expect)>,
    /// The relax in progress, for the bar: its stage, the gradient the stage began at, the
    /// farthest the stage's gauge has come, and the farthest the whole run has come
    /// ([`rnatwine_run::progress`]).
    gauge: (String, f64, f32, f32),
    /// Turn the view slowly about the vertical.
    turntable: bool,
    /// The turntable's speed, degrees a second.
    turntable_dps: f32,
    /// The Camera window is open.
    camera_dialog: bool,
    /// Each run's run file, an earlier run's case rebuilt for its exports, a run file being
    /// reopened ([`runs`]).
    runs: runs::RunsState,
    /// The Build step's From runs card: blocks, block joins, placement ([`blocks_card`]).
    blocks: blocks_card::BlocksCard,
    /// The Settings window is open.
    settings_open: bool,
    /// The flags and loop roles the drawing on screen was built under ([`Self::drawing_sig`]).
    drawn_under: String,
    /// The settings the drawing is waiting to follow, and since when they have stood.
    redraw_at: Option<(std::time::Instant, String)>,
    /// The capture script driving the app, when it was started with `--capture`.
    capture: Option<Box<capture::Runner>>,
    /// Compare's Relax into map: its form, the relax running, and the runs it made
    /// ([`maprelax`]).
    maps: maprelax::MapRelaxState,
}

/// A thermal spread being computed on a worker thread, for the solve `serial`.
struct FlexJob {
    serial: u64,
    rx: std::sync::mpsc::Receiver<Result<session::Flexibility, String>>,
}

/// A reference opened in Inspect > Compare, and the comparison of the relaxed run on screen
/// with it (`app/compare.rs`).
struct RefCompare {
    /// What it is called: the file's name, or `run #2`.
    label: String,
    /// The file it was read from; `None` for a run of this session.
    path: Option<std::path::PathBuf>,
    /// The run of this session it is, by history id.
    run: Option<usize>,
    /// The design it was opened for: another design drops it.
    design: String,
    reference: Arc<experiment::Reference>,
    /// A map's contour, as a multiple of the model's molecular volume.
    enclose: f64,
    /// The comparison, with the run (history id) and contour it was made for, or why there is
    /// none.
    result: Option<(usize, f64, Result<experiment::Comparison, String>)>,
    job: Option<RefJob>,
    /// Draw the reference over the model.
    overlay: bool,
}

/// A comparison on a worker thread, for the run and contour it was started with.
struct RefJob {
    run: usize,
    enclose: f64,
    rx: std::sync::mpsc::Receiver<Result<experiment::Comparison, String>>,
}

/// A reference file being read on a worker thread.
type RefOpen =
    std::sync::mpsc::Receiver<Result<(std::path::PathBuf, experiment::Reference), String>>;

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

/// The steps of the app, in the order a design goes through them; the rail shows them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Step {
    /// The library and folder browser, and opening one file of any kind: a design, a
    /// structure to import, a saved run.
    Open,
    /// What to build from the design (the tile, copies, a lattice), its loops' roles, and
    /// the relax.
    Build,
    /// The run on screen: its metrics and loop table, this session's runs with an opt-in
    /// A/B, and the model against a deposited structure.
    Inspect,
    /// Length edits: base pairs and nucleotides added or removed at the selected
    /// nucleotide, each relaxed from the shape on screen.
    Edit,
    /// This session's runs, each saved as solved, and the run on screen's structures.
    Export,
}

/// What the Inspect step shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InspectPage {
    Results,
    Runs,
    /// The run on screen against a structure, a density map or another run.
    Experiment,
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
        theme::install(&cc.egui_ctx);
        let rs = cc.wgpu_render_state.as_ref().expect("eframe must be built with the wgpu backend");
        // The impostor path: see `render`'s module docs for the vertex-count
        // rationale behind the default.
        let renderer = Renderer::new(&rs.device, rs.target_format, SphereMode::Impostor);
        rs.renderer.write().callback_resources.insert(GpuState { renderer });

        let mut app = Self::blank();
        app.gpu = Some(rs.clone());
        app.timings = crate::estimate::Timings::load_from(crate::estimate::Timings::path());

        // The last folder scanned, else the design library. A remembered folder that has
        // since been deleted or unmounted is passed over silently.
        app.prefs = Prefs::load();
        app.view.plain_twine = app.prefs.plain_twine;
        // The CPU cores relaxes draw on, as set in Settings (else half the cores).
        if let Some(n) = app.prefs.cpu_cores {
            rnatwine_core::solve::pool::set_thread_cap(n);
        }
        app.library = crate::prefs::library();
        let start =
            app.prefs.last_folder.clone().filter(|d| d.is_dir()).or_else(|| app.library.clone());
        if let Some(dir) = start {
            app.scan_folder(&dir, false);
        }
        app
    }

    /// The app with no folder scanned and no design open. It needs no GPU, so the shell
    /// can be drawn headless ([`shots`]).
    fn blank() -> Self {
        Self {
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
            json_open: None,
            gpu: None,
            image_gpu: None,
            image_scale: 2,
            image_transparent: false,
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
            step: Step::Open,
            inspect: InspectPage::Results,
            about: false,
            view_options: false,
            saved_runs: std::collections::HashSet::new(),
            leaving: false,
            leave_confirmed: false,
            scan: None,
            prefs: Prefs::default(),
            library: None,
            history: History::new(),
            showing: None,
            compare_with: None,
            flag_error: None,
            // The KL groups open by default: closure is the primary objective.
            solved_run: None,
            flex: None,
            flex_job: None,
            exp_ref: None,
            view_light: theme::ViewLight::default(),
            reference_open: None,
            flex_pdb: None,
            breathing: false,
            breath: Breath::default(),
            breath_offsets: None,
            breath_held: 0,
            handle_spots: Vec::new(),
            handle_nts: Vec::new(),
            view_rect: egui::Rect::NOTHING,
            hover: None,
            hover_base: None,
            picked_atom: None,
            glide_to: None,
            seq_cache: None,
            nt_report: None,
            mesh_fibres: true,
            open_filter: String::new(),
            open_setups: Vec::new(),
            side_overflow: 0.0,
            art: None,
            toolbar_w: [0.0, 0.0],
            rail_overlap: 0.0,
            timings: crate::estimate::Timings::load_from(None),
            relax_clock: None,
            gauge: (String::new(), 0.0, 0.0, 0.0),
            turntable: false,
            turntable_dps: TURNTABLE_DPS,
            camera_dialog: false,
            runs: runs::RunsState::default(),
            blocks: blocks_card::BlocksCard::default(),
            settings_open: false,
            drawn_under: String::new(),
            redraw_at: None,
            capture: None,
            maps: maprelax::MapRelaxState::default(),
        }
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
            // Only a template that reads a reference design (not the standard setting) needs one.
            if n_ref > 0 && !self.flags.kl_template_source.is_self_contained() {
                s.push_str(&format!(", {n_ref} needing a reference"));
            }
            if n_bad > 0 {
                s.push_str(&format!(", {n_bad} that cannot be built"));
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
        self.open_setups = scan
            .designs
            .iter()
            .map(|d| rnatwine_run::setups::list_setups(&d.files).len())
            .collect();
        self.scan = Some(scan);
        self.load_error = None;
        self.step = Step::Open;
    }

    /// Open the folder picker. **This is the app's front door.**
    fn open_folder_dialog(&mut self) {
        let mut dlg = rfd::FileDialog::new().set_title("Choose a folder of RNA origami designs");
        // Start where the user last was, else in the design library, not at the process
        // working directory.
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
                self.load_error = Some(format!("{name} cannot be built: {reason}"));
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
                        "{name}: opened (KL template: {})",
                        self.flags.kl_template_source.as_str()
                    );
                } else if t.is_baked_default() && self.reference.is_some() {
                    self.status = format!("{name}: opened, KL template from the reference design");
                } else if t.is_baked_default() {
                    self.reference = None;
                    self.status = format!("{name}: opened, KL template from the built-in motif");
                } else {
                    self.reference = None;
                    self.status = format!("{name}: opened, KL template from {}", t.label());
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
        self.step = Step::Build;
        self.draw_on_open();
    }

    /// The designs of the open folder: each a card with its size, its kissing loops and its
    /// saved setups, found by typing part of its name. One that cannot be built says why.
    fn browser_panel(&mut self, ui: &mut egui::Ui) {
        let Some(scan) = &self.scan else {
            ui.label("No folder open. Choose a folder of designs.");
            return;
        };
        let root = scan.root.clone();
        let mut rescan = false;
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("{} designs", scan.designs.len())).strong());
            rescan = ui.button("Rescan").on_hover_text("Re-read the folder from disk.").clicked();
            let folder =
                RichText::new(root.display().to_string()).small().color(theme::of(ui).text_dim);
            ui.add(egui::Label::new(folder).truncate()).on_hover_text(root.display().to_string());
        });
        ui.add(
            crate::theme::field(egui::TextEdit::singleline(&mut self.open_filter))
                .hint_text("find a design by name")
                .desired_width(f32::INFINITY),
        );

        // Under a template that reads a reference design (not the adopted setting), a design
        // with no formed loop of its own needs one named: say so before the click.
        let self_contained = self.flags.kl_template_source.is_self_contained();
        let n_ref = scan.on_baked_default().len();
        if n_ref > 0 && !self_contained {
            ui.colored_label(
                theme::warn(ui),
                format!(
                    "{n_ref} design(s) have no formed kissing loop to take a template \
                         from. With kl_template_source = {} they use the built-in motif, or a \
                         reference design chosen in Build.",
                    self.flags.kl_template_source.as_str()
                ),
            );
        }
        ui.add_space(4.0);

        let needle = self.open_filter.to_lowercase();
        let mut clicked: Option<String> = None;
        let mut shown = 0;
        for (k, d) in scan.designs.iter().enumerate() {
            if !needle.is_empty() && !d.name.to_lowercase().contains(&needle) {
                continue;
            }
            shown += 1;
            let setups = self.open_setups.get(k).copied().unwrap_or(0);
            let mut line = format!("{} nt, {} kissing loop(s)", d.n_nt, d.n_declared_kl);
            if setups > 0 {
                line.push_str(&format!(", {setups} saved setup(s)"));
            }
            if d.has_placeholders {
                line.push_str(", sequence has N/K placeholders");
            }
            let current = self.files.as_ref().is_some_and(|f| f.name == d.name);
            match &d.loadability {
                Loadability::Ready(t) => {
                    if !self_contained {
                        line.push_str(&format!(". KL template from {}", t.label()));
                    }
                    if crate::assemble::card(ui, &d.name, &line, current.then_some("open")) {
                        clicked = Some(d.name.clone());
                    }
                }
                Loadability::Blocked { reason } => {
                    let why = format!("{line}. Cannot be built: {reason}");
                    crate::assemble::card(ui, &d.name, &why, Some("cannot be opened"));
                }
            }
        }
        if shown == 0 {
            ui.label(RichText::new("No design matches.").italics());
        }
        if !scan.incomplete.is_empty() {
            let title = format!("{} incomplete design(s)", scan.incomplete.len());
            egui::CollapsingHeader::new(title).show(ui, |ui| {
                for i in &scan.incomplete {
                    ui.label(RichText::new(i.line()).small());
                }
            });
        }

        if rescan {
            self.scan_folder(&root, false);
        }
        if let Some(name) = clicked {
            self.adopt_from_browser(&name);
        }
    }

    /// Open the pyFuRNAce design `json`: as its export when one no older than it is beside
    /// it or in its folder, else written as a design into that folder through the user's
    /// pyFuRNAce, on a thread ([`rnatwine_run::adjust::convert_json`]).
    fn open_json(&mut self, json: &std::path::Path) {
        use rnatwine_run::adjust as adj;
        if let Some(dat) = adj::json_export(json) {
            self.adopt(&dat);
            return;
        }
        let name = json.file_name().map_or_else(String::new, |n| n.to_string_lossy().into());
        let (tx, rx) = std::sync::mpsc::channel();
        let (json, configured) = (json.to_path_buf(), self.prefs.pyfurnace_python.clone());
        std::thread::spawn(move || {
            let r = match adj::find_pyfurnace(configured.as_deref()) {
                (Some(found), _) => {
                    adj::convert_json(&found.python, &json).map_err(|e| format!("{e:#}"))
                }
                (None, tried) => Err(format!(
                    "Opening a pyFuRNAce .json needs pyFuRNAce, which draws the design in 3D, \
                     and none was found. Name its Python under Edit, \"Where pyFuRNAce is\", \
                     or open the design's .dat exported from pyFuRNAce. Tried:\n{}",
                    tried
                        .iter()
                        .map(|(p, why)| format!("{}: {why}", p.display()))
                        .collect::<Vec<_>>()
                        .join("\n")
                )),
            };
            let _ = tx.send(r);
        });
        self.status = format!("{name}: drawing it through pyFuRNAce...");
        self.load_error = None;
        self.json_open = Some((name, rx));
    }

    /// Once per frame: the pyFuRNAce `.json` being written as a design, and its result.
    fn poll_json_open(&mut self, ctx: &egui::Context) {
        let Some((name, rx)) = &self.json_open else { return };
        match rx.try_recv() {
            Ok(Ok(dat)) => {
                self.json_open = None;
                self.adopt(&dat);
            }
            Ok(Err(e)) => {
                self.status = format!("{name}: not opened");
                self.load_error = Some(e);
                self.json_open = None;
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {
                ctx.request_repaint_after(std::time::Duration::from_millis(100));
            }
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                self.status = format!("{name}: not opened");
                self.load_error = Some("the pyFuRNAce conversion stopped".into());
                self.json_open = None;
            }
        }
    }

    fn adopt(&mut self, path: &std::path::Path) {
        if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("json")) {
            self.open_json(path);
            return;
        }
        match DesignFiles::discover(path) {
            Ok(f) => {
                let seq = f.sequence();
                let mut s = format!("{}: loaded", f.name);
                if f.top.is_none() {
                    // Normal, not an error — some designs ship without a .top.
                    s.push_str(" (no .top: the sequence comes from the .txt)");
                } else if f.has_placeholders() {
                    s.push_str(&format!(
                        " ({} nt; N/K placeholders are filled at random on export)",
                        seq.len()
                    ));
                }
                s.push_str(&self.forget_design(&f.name));
                self.status = s;
                self.files = Some(f);
                self.load_error = None;
                self.step = Step::Build;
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
            self.load_error = Some(format!("Not relaxed: the loaded settings are not valid ({e})"));
            self.about = true;
            return;
        }
        if !self.assembly.errors.is_empty() {
            self.load_error = Some(format!(
                "Not relaxed: the assembly setup contradicts itself ({})",
                self.assembly.errors.join("; ")
            ));
            self.step = Step::Build;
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
            None => format!("relaxing {}{}...", f.name, arm_note(&self.flags)),
            Some(a) => {
                format!("relaxing {} x{}{}...", f.name, a.copies, arm_note(&self.flags))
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
            self.load_error = Some(format!("Not grown: the loaded settings are not valid ({e})"));
            self.about = true;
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
    /// A run solved under another model (flags beyond the start's, assembly, junction state,
    /// loop roles) is shown on its own case, restored from its record.
    fn show_run(&mut self, id: usize) {
        // A run relaxed into a map is drawn on its source's case, kept with it.
        if self.maps.runs.contains_key(&id) {
            self.show_map_run(id);
            return;
        }
        if !self.shares_latest_case(id) {
            self.show_run_restored(id);
            return;
        }
        let Some(e) = self.history.get(id).cloned() else {
            return;
        };
        let Some(s) = self.solved.as_mut() else {
            return;
        };
        if e.pos.len() != s.case.pos_built.len() {
            self.load_error = Some(format!(
                "run #{id} has {} nucleotides and the open design {}: it belongs to \
                     another design",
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
        self.status = format!("showing run #{}: {}", e.id, e.arm);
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
            self.status.push_str("  (coarse view: full atoms are built for the latest relax)");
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
            "{}: run #{id}{}, built in {:.2} s, relaxed in {:.2} s; {} run(s) this session",
            s.files.name,
            arm_note(&s.flags),
            s.build_s,
            s.solve_s,
            self.history.len()
        );
        self.runs_adopted(id, &s);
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
        // The spread of the solve before this one says nothing about this one.
        self.solved_run = Some(id);
        (self.flex, self.flex_job, self.flex_pdb) = (None, None, None);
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
                "Showing the coarse view of the new run. Choose Full atom to build its \
                     atoms."
                    .to_string(),
            );
        }
        if !adjusting {
            (self.step, self.inspect) = (Step::Inspect, InspectPage::Results);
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
                    let now = format!("iteration {}", p.n_iter);
                    self.status = match (search, &self.blocks.relaxing) {
                        (Some(s), _) => format!("{}  |  {now}", s.line()),
                        (None, Some(what)) => format!("{what}: {now}"),
                        (None, None) => format!("relaxing: {now}"),
                    };
                }
                self.live_update();
            }
            Some(SolveOutcome::Done(s)) => {
                // The wait, from the click to the result, is kept for the next estimate.
                if let Some((began, mut what, _)) = self.relax_clock.take() {
                    what.seconds = began.elapsed().as_secs_f64();
                    self.timings.push(what);
                }
                self.adopt_solved(s);
            }
            Some(SolveOutcome::Cancelled { n_iter }) => {
                self.adjust.relaxing = false;
                self.relax_clock = None;
                self.end_live("canceled", n_iter);
                // No geometry, and the panel says so rather than showing the previous
                // result as though it were this run's.
                self.status = format!("Canceled after {n_iter} iterations; no result is kept.");
                self.job = None;
            }
            Some(SolveOutcome::Failed(e)) => {
                self.adjust.relaxing = false;
                self.relax_clock = None;
                self.end_live("failed", last.map_or(0, |p| p.n_iter));
                self.load_error = Some(e);
                self.status = "relax failed".into();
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
                    if branch == 0 { "  (a chain)" } else { "" }
                );
            }
            Some(SolveOutcome::NothingToGrow) => {
                self.end_live("stopped", 0);
                self.status =
                    "This design has no self-complementary free arm to grow through.".into();
                self.job = None;
            }
        }
    }

    /// The Open step's buttons: the library, a folder, one file of any kind it reads.
    fn open_buttons(&mut self, ui: &mut egui::Ui) {
        theme::section(ui, "Open");
        ui.horizontal_wrapped(|ui| {
            if let Some(lib) = self.library.clone() {
                if ui
                    .button(RichText::new("Library").strong())
                    .on_hover_text(format!(
                        "The design library that comes with RNAtwine, with its saved setups: {}",
                        lib.display()
                    ))
                    .clicked()
                {
                    self.scan_folder(&lib, true);
                }
            }
            if ui
                .button("Folder...")
                .on_hover_text("Open a folder of designs; folders one level down are included.")
                .clicked()
            {
                self.open_folder_dialog();
            }
            if ui
                .button("Open...")
                .on_hover_text(
                    "Open one file: a design, a structure to import, or a saved run, told \
                     apart by its type and the files beside it.",
                )
                .clicked()
            {
                self.open_any_dialog();
            }
        });
        Self::open_formats(ui);
        if let Some(line) = self.opening_line() {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(line);
            });
        }
        // The registry picker. Empty unless `RNATWINE_DESIGNS` names a folder of
        // designs; the folder browser above is the way in otherwise.
        let known = loader::names();
        if known.is_empty() {
            return;
        }
        ui.horizontal(|ui| {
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
    }

    /// The open design's files and where its kissing-loop template comes from.
    fn design_details(&mut self, ui: &mut egui::Ui) {
        let Some(f) = self.files.clone() else { return };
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
                        ui.colored_label(theme::warn(ui), "none: the sequence comes from the .txt");
                    }
                }
                ui.end_row();
            }
        });
        if f.has_placeholders() {
            ui.colored_label(
                theme::warn(ui),
                "The sequence has N/K placeholders: an export fills them with a random \
                     pair-consistent sequence.",
            );
        }

        // Which design supplied the KL template is shown, never left implicit: it
        // sets the rest geometry every open loop is closed against.
        theme::section(ui, "KL template");
        match &self.reference {
            Some((rd, _)) => {
                let name = rd
                    .file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_else(|| rd.display().to_string());
                ui.colored_label(theme::warn(ui), format!("from the reference design {name}"));
                ui.label(
                    RichText::new(format!(
                        "This design has no formed kissing loop of its own, so its loops \
                             close onto the template of {name}.\n{}",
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
                            self.status = "reference changed: relax again".into();
                        } else {
                            self.load_error = Some(format!(
                                "The reference needs {} and its .txt; {} is missing.",
                                p.display(),
                                txt.display()
                            ));
                        }
                    }
                }
                if ui.button("Clear the reference").clicked() {
                    self.reference = None;
                    self.solved = None;
                    self.status = "reference cleared".into();
                }
            }
            None => {
                ui.label(
                    RichText::new(
                        "No reference design: the template is the built-in motif, or this \
                             design's own first closed kissing loop.",
                    )
                    .small(),
                );
            }
        }
    }

    /// The relax, pinned under the Build page. At rest: the button and the wait to expect.
    /// While it runs: the bar, the stage, the time so far against the time expected, Cancel,
    /// and the solver's own numbers folded away under Details.
    fn relax_strip(&mut self, ui: &mut egui::Ui) {
        ui.add_space(8.0);
        let dim = theme::of(ui).text_dim;
        let Some(job) = &self.job else {
            self.relax_button(ui);
            if let Some(e) = &self.flag_error {
                let text = format!("The loaded settings are not valid: {e}");
                ui.colored_label(theme::alert(ui), text);
            }
            ui.horizontal_wrapped(|ui| {
                if let Some((_, e)) = self.relax_expect() {
                    ui.label(RichText::new(crate::estimate::ahead_line(&e)).color(dim))
                        .on_hover_text(
                            "From this computer's earlier relaxes of this setup, or the range the paper's \
                             relaxations of this size took.",
                        );
                }
                if !knobs::is_adopted(&self.flags) {
                    let arm = RichText::new(knobs::arm_label(&self.flags)).small();
                    let note = egui::Label::new(arm.color(theme::warn(ui)))
                        .truncate()
                        .sense(egui::Sense::click());
                    let hint = "This setup changes some of the standard parameters. Click to \
                                see which.";
                    if ui.add(note).on_hover_text(hint).clicked() {
                        self.about = true;
                    }
                }
            });
            ui.add_space(2.0);
            return;
        };
        // What the worker says, read before the button borrows the app.
        let (stage, stopping, last) = (job.phase(), job.cancelling(), job.last);
        let search: Vec<String> = job.search().map_or_else(Vec::new, |s| {
            let done = s.done.iter().map(|d| {
                let what = match d.abandoned {
                    Some(r) => format!("abandoned after the rigid-body drive ({r:.1}x)"),
                    None => {
                        format!("E {:.3}{}", d.energy, if d.converged { "" } else { "  (stalled)" })
                    }
                };
                format!("{}. {}  {what}", d.k, d.label)
            });
            std::iter::once(s.line()).chain(done).collect()
        });
        if let Some(art) = &self.art {
            art.bar(ui, self.gauge.3).on_hover_text(format!(
                "{:.0}% of the relax: each stage and part by its usual share of the time, the \
                 running stage by the fall of its gradient. A stage or part that does not run \
                 is skipped.",
                100.0 * self.gauge.3
            ));
        }
        // What is relaxing, then the stage it is at: "bent-copy starts: 2 of 7 relaxed, 7 at
        // once" over "final relax".
        let (what, at) = stage.split_once(" \u{b7} ").unwrap_or((stage.as_str(), ""));
        let title = match (stopping, what.is_empty()) {
            (true, _) => "Stopping...".to_string(),
            (false, true) => "Relaxing".to_string(),
            (false, false) => format!("Relaxing: {what}"),
        };
        ui.label(RichText::new(title).strong());
        if !at.is_empty() && !stopping {
            ui.label(RichText::new(at).color(dim));
        }
        if let Some((began, _, e)) = &self.relax_clock {
            let line = crate::estimate::progress_line(began.elapsed().as_secs_f64(), e);
            ui.label(RichText::new(line).color(dim));
        }
        self.relax_button(ui);
        egui::CollapsingHeader::new(RichText::new("Details").small().color(dim))
            .id_salt("relax_details")
            .show(ui, |ui| {
                for line in &search {
                    ui.label(RichText::new(line).small());
                }
                if let Some(p) = last {
                    egui::Grid::new("relax_numbers").num_columns(2).spacing([14.0, 2.0]).show(
                        ui,
                        |ui| {
                            for (name, value) in [
                                ("iteration", p.n_iter.to_string()),
                                ("energy", format!("{:.4}", p.energy)),
                                ("gradient", format!("{:.3e} pN", p.grad_inf)),
                            ] {
                                ui.label(RichText::new(name).small().color(dim));
                                ui.label(RichText::new(value).small().monospace());
                                ui.end_row();
                            }
                        },
                    );
                }
            });
        ui.add_space(2.0);
    }

    /// The nucleotides of one tile of the open design: what is on screen, over its copies.
    fn tile_nt(&self) -> Option<usize> {
        let n = self.loaded.as_ref()?.scene.n_nt;
        let copies = match &self.shown {
            Some(
                Shown::Relaxed { copies, .. }
                | Shown::RelaxStart { copies, .. }
                | Shown::Placed { copies, .. },
            ) => *copies,
            Some(Shown::Edited { .. }) => self.adjust.copies,
            _ => 1,
        };
        Some(n / copies.max(1))
    }

    /// What the Relax button would relax (design, what, nucleotides in all) and the time
    /// to expect of it. None with no design open, or for a growth with no size set.
    fn relax_expect(&self) -> Option<(crate::estimate::Record, crate::estimate::Expect)> {
        use crate::assemble::AssembleMode;
        let design = self.files.as_ref()?.name.clone();
        let tiles = match self.assemble_mode {
            AssembleMode::Copies => self.assembly.spec.as_ref().map_or(1, |s| s.copies),
            AssembleMode::Lattice => self.lattice_ui.rows * self.lattice_ui.length,
            AssembleMode::Dendrimer => return None,
            AssembleMode::Blocks => self.blocks.n_copies(),
        };
        let nt = self.tile_nt()? * tiles.max(1);
        let what = self.relax_label();
        let e = crate::estimate::expect(&design, &what, nt, &self.timings.records);
        Some((crate::estimate::Record { design, what, nt, seconds: 0.0 }, e))
    }

    /// The Export step: this session's runs, then the structures of the run on screen.
    fn export_panel(&mut self, ui: &mut egui::Ui) {
        // An imported design's pyFuRNAce blueprint needs no relax, only the design.
        let import = self
            .files
            .as_ref()
            .map(|f| f.dat.clone())
            .filter(|d| rnatwine_run::blueprint::manifest_path(d).is_some());
        if let Some(dat) = import {
            theme::section(ui, "pyFuRNAce blueprint");
            let python = self.prefs.pyfurnace_python.clone();
            self.json_button.show(ui, &dat, python.as_deref(), true);
            ui.separator();
        }
        self.runs_list(ui);
        ui.separator();
        self.structures(ui);
    }

    /// Start a full-atom build on a worker thread, unless one is current already.
    ///
    /// `intent` says what to do when it lands. Off the UI thread because steric relief
    /// alone runs for seconds to minutes: a synchronous build gives a frozen window,
    /// which is what the user reads as a hang.
    fn start_atomistic(&mut self, intent: AtomisticIntent) {
        if self.atomistic_job.is_some() {
            self.status = "A full-atom build is already running.".into();
            return;
        }
        let Some((files, case, flags, pos)) = self.atoms_source() else { return };
        let job = session::AtomisticJob {
            files: files.clone(),
            case: case.clone(),
            pos: pos.clone(),
            flags: flags.clone(),
        };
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
            job.files.name,
            geometry_word(self.atoms_geometry())
        );
        self.atomistic_job = Some(session::AtomisticHandle::spawn(job, self.solve_serial));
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

    /// What the full-atom view and its export are built from: the design, the case, the flags
    /// and the coordinates the Relaxed / Initial switch draws. For a run relaxed into a map on
    /// screen, its fitted structure (in the model's frame); otherwise the latest relax.
    #[allow(clippy::type_complexity)]
    fn atoms_source(
        &self,
    ) -> Option<(
        &rnatwine_run::session::DesignFiles,
        &rnatwine_core::model::RelaxationCase,
        &rnatwine_core::config::Flags,
        &rnatwine_core::geom::Positions,
    )> {
        let (files, case, flags, relaxed) = match self.map_atoms_source() {
            Some(m) => m,
            None => {
                let s = self.solved.as_deref()?;
                (&s.files, &s.case, &s.flags, &s.pos)
            }
        };
        let pos = match self.atoms_geometry() {
            session::Geometry::Built => &case.pos_built,
            session::Geometry::Relaxed => relaxed,
        };
        Some((files, case, flags, pos))
    }

    /// Whether the cached structure may be drawn and written as this run's export.
    ///
    /// Both halves of the key: the identity of the solve, the design name, the export
    /// options, the flags and the resolved sequence, and then a bitwise comparison of
    /// the coordinates the placement actually read. See [`session::ExportKey`].
    fn atoms_are_current(&self) -> bool {
        let (Some(v), Some((files, case, flags, pos))) =
            (self.atoms.get(self.atoms_geometry()), self.atoms_source())
        else {
            return false;
        };
        match session::ExportKey::of(files, case, flags, self.solve_serial) {
            Ok(k) => v.is_current_for(&k, pos),
            // The key could not be computed — the design's files have moved or stopped
            // parsing. Refusing to reuse is the safe answer.
            Err(_) => false,
        }
    }

    /// Write the cached placement to `path`. Runs the writer and the measurements and
    /// nothing else.
    fn write_cached_pdb(&mut self, path: &std::path::Path) {
        let (Some(v), Some((files, case, flags, _))) =
            (self.atoms.get(self.atoms_geometry()), self.atoms_source())
        else {
            return;
        };
        match session::export_pdb_from_placed(files, case, &v.placed, flags, path) {
            Ok(e) => {
                self.status = format!(
                    "Full-atom structure written to {} ({:.0} ms)",
                    path.display(),
                    e.timings.pdb_total_ms
                );
                self.last_export = Some(e);
                if self.atoms_geometry() == session::Geometry::Relaxed {
                    self.flex_pdb = Some(path.to_path_buf());
                    self.fill_pdb_rmsf();
                    if self.flex_pdb.is_some() {
                        self.status.push_str(
                            "Flexibility is being computed and will be added to its \
                                 B-factor column.",
                        );
                    }
                }
            }
            Err(e) => self.load_error = Some(format!("{e:#}")),
        }
    }

    /// Whether the view shows the current solve's relaxed geometry: the one its thermal
    /// spread and soft modes are of.
    fn relaxed_on_screen(&self) -> bool {
        self.solved.is_some()
            && matches!(&self.shown, Some(Shown::Relaxed { run, .. }) if Some(*run) == self.solved_run)
    }

    /// The current solve's flexibility, once computed.
    fn flex_now(&self) -> Option<&session::Flexibility> {
        match &self.flex {
            Some((serial, Ok(f))) if *serial == self.solve_serial => Some(f),
            _ => None,
        }
    }

    /// Start the current solve's flexibility on a worker thread once the flexibility colours,
    /// the idle motion or a PDB's B-factor column asks for it, and take its result. The
    /// worker gets its own copy of the model: the Hessian is of the model without its symmetry.
    fn poll_flex(&mut self) {
        if let Some(job) = &self.flex_job {
            let got = match job.rx.try_recv() {
                Ok(r) => r,
                Err(std::sync::mpsc::TryRecvError::Empty) => return,
                Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                    Err("The flexibility calculation stopped without a result.".into())
                }
            };
            let serial = job.serial;
            self.flex_job = None;
            if serial == self.solve_serial {
                self.flex = Some((serial, got));
                self.draw_state.mark_dirty();
                self.fill_pdb_rmsf();
            }
            return;
        }
        let wanted = self.view.colour_mode == ColourMode::Flexibility
            || self.breathing
            || self.flex_pdb.is_some();
        let have = matches!(&self.flex, Some((serial, _)) if *serial == self.solve_serial);
        let (true, false, None, Some(s)) = (wanted, have, &self.job, &self.solved) else { return };
        let (model, pos) = (s.case.model.clone(), s.pos.clone());
        let copies = s.case.assembly.as_ref().map_or(1, |p| p.copies);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            // A closed channel means another solve replaced this one meanwhile.
            let f = session::flexibility(model, &pos, copies).map_err(|e| format!("{e:#}"));
            let _ = tx.send(f);
        });
        self.flex_job = Some(FlexJob { serial: self.solve_serial, rx });
    }

    /// Fill the B-factor column of the PDB waiting for it with the harmonic RMSF, and say so.
    fn fill_pdb_rmsf(&mut self) {
        let Some(path) = &self.flex_pdb else { return };
        let note = match &self.flex {
            Some((serial, Ok(f))) if *serial == self.solve_serial => {
                match session::set_pdb_rmsf_column(path, &f.spread) {
                    Ok(marked) => format!(
                        "B-factor column of {}: RMSF at 310 K, in \u{c5}; {marked} of {} \
                             nucleotides not determined ({:.2}).",
                        path.file_name().map(|n| n.to_string_lossy()).unwrap_or_default(),
                        f.spread.rmsf_nm.len(),
                        session::PDB_RMSF_SENTINEL_A
                    ),
                    Err(e) => format!("  B-factor column left empty: {e:#}"),
                }
            }
            Some((serial, Err(e))) if *serial == self.solve_serial => {
                format!("  B-factor column left empty: {e}")
            }
            _ => return,
        };
        self.flex_pdb = None;
        self.status.push_str(&note);
    }

    /// This frame's idle motion: the relaxed coarse structure displaced along its soft modes.
    /// Only the picture moves; the scene, its colours and the metrics stay the relaxed ones.
    fn breathe(&mut self, ctx: &egui::Context) {
        let drawn = self.breathing
            && self.representation != Representation::Atomistic
            && self.job.is_none()
            && self.relaxed_on_screen();
        let mut held = 0;
        let offsets = match (self.flex_now().filter(|_| drawn), &self.loaded) {
            (Some(f), Some(l))
                if f.modes.first().is_some_and(|m| m.vector.len() == 3 * l.scene.n_nt) =>
            {
                // The backbone, for the limit on a mode too soft to draw as a straight swing.
                let steps: Vec<(usize, usize)> = l
                    .scene
                    .bonds
                    .iter()
                    .filter(|b| matches!(b.kind, BondKind::Backbone | BondKind::Crossover))
                    .map(|b| (b.i as usize, b.j as usize))
                    .collect();
                held = self.breath.held(&f.modes, &steps);
                let dx = self.breath.displacement(&f.modes, &steps, ctx.input(|i| i.time));
                let ax = l.scene.frame.axes;
                let turned = |d: &[f64; 3]| {
                    [0, 1, 2].map(|r| (ax[r][0] * d[0] + ax[r][1] * d[1] + ax[r][2] * d[2]) as f32)
                };
                Some(dx.as_chunks::<3>().0.iter().map(turned).collect())
            }
            _ => None,
        };
        if offsets.is_some() {
            ctx.request_repaint_after(std::time::Duration::from_millis(33));
        }
        if offsets.is_some() || self.breath_offsets.is_some() {
            self.draw_state.mark_dirty();
        }
        self.breath_offsets = offsets;
        self.breath_held = held;
    }

    /// Follow the relax in progress for the bar: the stage's gauge starts again with each
    /// stage and never runs back within one; the run's, every part, fold and stage counted
    /// with the stage's gauge, never runs back at all.
    fn track_gauge(&mut self) {
        let Some(job) = &self.job else {
            self.gauge = (String::new(), 0.0, 0.0, 0.0);
            return;
        };
        let Some(p) = job.last else { return };
        let phase = job.phase();
        if phase != self.gauge.0 || self.gauge.1 <= 0.0 {
            self.gauge = (phase, p.grad_inf, 0.0, self.gauge.3);
        }
        let stop = rnatwine_core::solve::lbfgs::GRAD_STOP_PN;
        let now = crate::twine_ui::gauge(self.gauge.1, p.grad_inf, stop);
        self.gauge.2 = self.gauge.2.max(now);
        self.gauge.3 = self.gauge.3.max(job.progress(self.gauge.2));
    }

    /// Whether something is being computed: a relax, a full-atom build, a drawing, or an
    /// earlier run's case or PDB.
    fn busy(&self) -> bool {
        self.job.is_some()
            || self.atomistic_job.is_some()
            || self.drawing.is_some()
            || self.runs.busy()
            || self.maps.busy()
    }

    /// The turntable: a slow turn about the vertical.
    fn turn(&mut self, ctx: &egui::Context) {
        if !self.turntable || self.loaded.is_none() {
            return;
        }
        let dt = ctx.input(|i| i.unstable_dt).clamp(1e-4, 1.0);
        self.camera.orbit(self.turntable_dps.to_radians() * dt, 0.0);
        ctx.request_repaint();
    }

    /// The plain colours of the twine style (`twine`) or the coarse one, and the one chosen.
    fn plains(&self, twine: bool) -> (&'static [(&'static str, u32)], [f32; 3]) {
        if twine {
            (&colour::TWINES, self.view.twine)
        } else {
            (&colour::PLAINS, self.view.coarse)
        }
    }

    /// For an assembly in `scene` (drawn, relaxing or relaxed), each copy's first nucleotide
    /// and the plain colour of the twine style (`twine`) or the coarse one it is drawn in:
    /// copies joined to each other differ, starting from the colour chosen. Empty for a lone
    /// tile, or when the copies are not to alternate.
    fn plain_by_copy(&self, scene: &Scene, twine: bool) -> Vec<(usize, [f32; 3])> {
        if !self.view.alternate_copies || scene.copy_starts.len() < 2 {
            return Vec::new();
        }
        let (list, chosen) = self.plains(twine);
        let first = list.iter().position(|t| colour::srgb_hex(t.1) == chosen).unwrap_or(0);
        colour::cycle_of_copies(first, scene.copy_starts.len(), &scene.copy_joins, list.len())
            .into_iter()
            .zip(&scene.copy_starts)
            .map(|(t, &start)| (start, colour::srgb_hex(list[t].1)))
            .collect()
    }

    /// A new geometry has no atoms built on it: the full-atom view falls back to the coarse
    /// one. The coarse and twine views draw any geometry and stay as they are.
    fn leave_full_atom(&mut self) {
        if self.representation == Representation::Atomistic {
            self.representation = Representation::Coarse;
        }
    }

    /// A click on loop `key`'s handle, which marks the half whose first nucleotide is `nt`: it
    /// pins the loop, or lets it go ([`Self::pin_loop`]). In Edit it selects `nt` and keeps the
    /// loop pinned, so the panel offers the loop's slide.
    fn click_handle(&mut self, key: &str, nt: Option<u32>) {
        match nt.filter(|_| self.step == Step::Edit) {
            Some(nt) => {
                if self.loop_ui.focus.as_deref() != Some(key) {
                    self.pin_loop(key);
                }
                self.select_nt(Some(nt), None);
            }
            None => self.pin_loop(key),
        }
    }

    /// Pin the loop `key` (its bubble stays up and its row is found in the loop table), or
    /// let it go if it is the pinned one.
    fn pin_loop(&mut self, key: &str) {
        if self.loop_ui.focus.as_deref() == Some(key) {
            self.loop_ui.focus = None;
            self.highlight_kl = None;
            self.draw_state.mark_dirty();
            return;
        }
        self.focus_loop(key);
        self.loop_ui.scroll_to_focus = true;
        if let Some(info) = self.loops.iter().find(|x| x.key == key) {
            let [(a0, a1), (b0, b1)] = info.halves;
            self.status = format!(
                "kissing loop {key} ({}), halves nt {a0}-{a1} and {b0}-{b1}, drawn {:.1} nm apart",
                if info.undecided() { "no role yet" } else { info.role.as_str() },
                info.drawn_nm
            );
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
                self.status = "Full-atom build canceled.".into();
            }
            Some(AtomisticOutcome::Failed(e)) => {
                self.atomistic_job = None;
                self.atomistic_intent = AtomisticIntent::View;
                self.representation = Representation::Coarse;
                self.load_error = Some(e);
                self.status = "Full-atom build failed.".into();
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
                format!("{} O3'-P step(s) too long: drawn as gaps", b.n_backbone_gaps)
            },
            // A residue index past the coarse model would make per-residue colouring
            // read the wrong nucleotide. `draw_atoms` falls back to the element colour
            // rather than panicking, but silently.
            if b.structure.residues_within(s.case.pos_built.len()) {
                ""
            } else {
                ". Some residues are outside the coarse model and are colored by element."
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
        self.status =
            format!("Full atoms built in {total:.0} ms ({relief:.0} ms of steric relief).");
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
            // The loop handles over the view show the roles: resolved here as on a setup's
            // panel, so a design just opened marks the loops that still need one.
            self.refresh_loops();
            // Each setup with what it builds: read from its own config, so the line cannot
            // disagree with what loading it does.
            let described: Vec<(String, std::path::PathBuf, String, usize)> = saved
                .iter()
                .map(|(name, p)| {
                    let (what, moved) = rnatwine_run::setups::read_setup(p).map_or_else(
                        |e| (format!("not readable: {e:#}"), 0),
                        |c| rnatwine_run::setups::describe(&c),
                    );
                    (name.clone(), p.clone(), what, moved)
                })
                .collect();
            if let Some(c) = crate::assemble::start_screen(ui, &files.name, &described) {
                self.assemble_started = true;
                self.apply_start_choice(c);
            }
            return;
        }
        // What is being set up, named as on the setups list, which is the one place it is
        // chosen: the button goes back there. (Dendrimer growth is not offered in this release,
        // `rnatwine grow` has it; a saved setup that asks for it still opens its panel.)
        ui.horizontal(|ui| {
            if ui
                .button("\u{2039}  Setups")
                .on_hover_text("Back to the setups: the tile alone, copies, or a tube or sheet.")
                .clicked()
            {
                self.assemble_started = false;
            }
            let title = match self.assemble_mode {
                AssembleMode::Copies if self.assembly.layout.copies <= 1 => "The tile alone",
                AssembleMode::Copies => "Dimer, ring or chain",
                AssembleMode::Lattice => "Tube or sheet",
                AssembleMode::Dendrimer => "Dendrimer growth",
                AssembleMode::Blocks => "From runs",
            };
            let pal = theme::of(ui);
            ui.label(RichText::new(title).heading().strong().color(pal.text_strong));
        });
        let can_save = match self.assemble_mode {
            AssembleMode::Dendrimer => Err("Dendrimer growth cannot be saved as a setup."),
            AssembleMode::Lattice => self
                .lattice_ui
                .to_lattice()
                .map(|_| ())
                .map_err(|_| "The lattice settings are not valid yet."),
            AssembleMode::Copies => Ok(()),
            AssembleMode::Blocks if self.blocks.entries.is_empty() => {
                Err("Add a run as a block first.")
            }
            AssembleMode::Blocks => Ok(()),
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
            AssembleMode::Blocks => self.blocks_panel(ui),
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
                    self.load_error =
                        Some(format!("Not relaxed: the loaded settings are not valid ({e})"));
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
            ui.colored_label(theme::alert(ui), format!("loop roles: {e}"));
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

        theme::section(ui, "Copies and topology");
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
        theme::segmented(ui, |ui| {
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
                    "Alternating two-fold: each copy joins the next through the joined \
                         sites in turn. For a tile whose two connectors point different ways.",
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
                theme::warn(ui),
                "This join list was loaded from a file and is not a ring or chain. It is \
                     relaxed and saved as loaded; moving a control above replaces it.",
            );
        }
        match &self.assembly.spec {
            None => {
                ui.label(
                    RichText::new("One copy: the tile alone, with its connectors free.").strong(),
                );
            }
            Some(spec) => {
                ui.label(
                    RichText::new(format!(
                        "{} copies, {} join(s): {}",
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
            ui.colored_label(theme::alert(ui), "This setup cannot be built:");
            for e in &self.assembly.errors {
                ui.colored_label(theme::alert(ui), format!("  {e}"));
            }
        }

        ui.separator();
        ui.horizontal(|ui| {
            if ui
                .button("Load config (.toml)...")
                .on_hover_text(
                    "Load a run config (.toml): the file `rnatwine relax --config` takes.",
                )
                .clicked()
            {
                self.load_config_dialog();
            }
            if ui
                .button("Save config (.toml)...")
                .on_hover_text("Save this setup as a run config (.toml) for the command line.")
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
            ui.label(format!("  {genuine} of {} relaxed to a minimum", steps.len()));
            let forced = steps.iter().filter(|st| st.forced > 0).count();
            if forced > 0 {
                ui.colored_label(
                    theme::alert(ui),
                    format!(
                        "{forced} unit(s) had no acceptable site and were placed with some \
                             overlap"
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
            AssembleMode::Blocks => self.blocks_spec(),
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
            "Not relaxed: {} kissing loop(s) need a role: {}. Choose close, open or join \
                 for each in Build, then Relax.",
            keys.len(),
            keys.join(", ")
        ));
        self.step = Step::Build;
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

    /// The kissing-loop handles over the 3D view ([`crate::handles`]): a numbered circle on
    /// each loop half, and for the loop under the pointer, or else the pinned one, a bubble
    /// with its role and a dashed arc to its other half. Nearer handles lie over farther
    /// ones. Every loop in view when they are
    /// few; otherwise those with a reason to be marked ([`handles::Need`]); during a relax,
    /// the pinned one alone. A handle crowded by others is a dot. Copy 0's only, in an
    /// assembly. Returns where the handles are, nearest first, for the next click, and the
    /// nucleotide each selects in Edit ([`Self::handle_nts`]).
    fn paint_loop_keys(
        &self,
        ui: &egui::Ui,
        rect: egui::Rect,
    ) -> (Vec<(String, egui::Pos2)>, Vec<u32>) {
        let Some(l) = &self.loaded else { return (Vec::new(), Vec::new()) };
        if self.loop_ui.hide_labels
            || self.representation == Representation::Atomistic
            || !self.view.show_relaxed
        {
            return (Vec::new(), Vec::new());
        }
        let vp = self.camera.view_projection(rect.aspect_ratio(), l.scene.bounds.radius());
        // Where a point lands in the view, and its depth (0 at the near plane, 1 at the far).
        let to_screen = |p: [f32; 3]| -> Option<(egui::Pos2, f32)> {
            let q = vp.project_point(p)?;
            (q[0].abs() <= 1.05 && q[1].abs() <= 1.05 && q[2].abs() <= 1.0).then(|| {
                let at = egui::pos2(
                    rect.center().x + q[0] * rect.width() * 0.5,
                    rect.center().y - q[1] * rect.height() * 0.5,
                );
                (at, q[2])
            })
        };
        // The handles ride on the structure as drawn, breathing included.
        let moved = self.breath_offsets.as_deref().filter(|o| o.len() == l.scene.n_nt);
        let at = |i: usize| -> Option<[f32; 3]> {
            let p = *l.scene.pos.get(i)?;
            Some(moved.map_or(p, |o| [p[0] + o[i][0], p[1] + o[i][1], p[2] + o[i][2]]))
        };
        let centroid = |idx: &mut dyn Iterator<Item = u32>| -> Option<[f32; 3]> {
            let (mut c, mut n) = ([0.0f32; 3], 0.0f32);
            for m in idx {
                let p = at(m as usize)?;
                c = [c[0] + p[0], c[1] + p[1], c[2] + p[2]];
                n += 1.0;
            }
            (n > 0.0).then(|| [c[0] / n, c[1] / n, c[2] / n])
        };
        let focus = self.loop_ui.focus.as_deref();
        // A closing loop that a relax left unformed is one to look at; before a relax
        // every closing loop is unformed, and that says nothing.
        let relaxed = self.relaxed_on_screen();
        // Each loop on screen: its key, what its handle says, its one or two spots with their
        // depths, and why it would be marked however many loops there are.
        // Where on screen, its depth, and the first nucleotide of the half it marks.
        type Spot = (egui::Pos2, f32, u32);
        let mut found: Vec<(&str, handles::State, Vec<Spot>, handles::Need)> = Vec::new();
        for u in &l.scene.kl_units {
            let (base, copy) = match u.key.split_once('#') {
                Some((b, c)) => (b, Some(c)),
                None => (u.key.as_str(), None),
            };
            if copy.is_some_and(|c| c != "0") {
                continue;
            }
            let info = self.loops.iter().find(|x| x.key == base);
            let need = handles::Need {
                undecided: info.is_some_and(|x| x.undecided()),
                joins: info.is_some_and(|x| {
                    !x.undecided() && x.role == rnatwine_core::model::loop_roles::Role::Join
                }),
                edited: info.is_some_and(|x| x.changed()),
                unformed: relaxed && !u.left_open && !u.formed,
                pinned: focus == Some(base),
            };
            // While a relax runs the view is for watching it: only the pinned loop is marked.
            if self.job.is_some() && !need.pinned {
                continue;
            }
            let spot = |half: fn(&(u32, u32)) -> u32| -> Option<Spot> {
                let (p, z) = centroid(&mut u.pairs.iter().map(half)).and_then(to_screen)?;
                Some((p, z, u.pairs.iter().map(half).min()?))
            };
            let spots: Vec<Spot> = match (spot(|p| p.0), spot(|p| p.1)) {
                (Some((pa, za, na)), Some((pb, zb, _))) if pa.distance(pb) < handles::MERGE => {
                    vec![(pa.lerp(pb, 0.5), 0.5 * (za + zb), na)]
                }
                (pa, pb) => [pa, pb].into_iter().flatten().collect(),
            };
            if spots.is_empty() {
                continue;
            }
            let state = match info {
                Some(x) => handles::State::of(x),
                None if u.left_open => handles::State::Open,
                None => handles::State::Closes,
            };
            found.push((base, state, spots, need));
        }
        // Few enough in view and each is marked; more, and only those with a reason are.
        let needs: Vec<handles::Need> = found.iter().map(|f| f.3).collect();
        let marked = handles::marked(&needs);
        let shown: Vec<(&str, handles::State, Vec<Spot>)> = found
            .into_iter()
            .zip(marked)
            .filter(|(_, keep)| *keep)
            .map(|((key, state, spots, _), _)| (key, state, spots))
            .collect();
        // Every handle, nearest first: the order they are picked in, and the reverse of the
        // order they are painted in, so that a nearer handle lies over a farther one.
        let mut ordered: Vec<(&str, handles::State, Spot)> = shown
            .iter()
            .flat_map(|(key, state, spots)| spots.iter().map(|sp| (*key, *state, *sp)))
            .collect();
        ordered.sort_by(|a, b| a.2 .1.total_cmp(&b.2 .1));
        let all: Vec<(String, egui::Pos2)> =
            ordered.iter().map(|(key, _, sp)| ((*key).to_string(), sp.0)).collect();
        let nts: Vec<u32> = ordered.iter().map(|(_, _, sp)| sp.2).collect();

        // The loop with the bubble: the one under the pointer, else the pinned one.
        let pointer = ui.input(|i| i.pointer.hover_pos()).filter(|p| rect.contains(*p));
        let hovered = pointer.and_then(|p| handles::under(&all, p));
        if hovered.is_some() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        }
        let active: Option<(&str, egui::Pos2)> = match hovered {
            Some(k) => Some((all[k].0.as_str(), all[k].1)),
            None => focus.and_then(|f| {
                shown.iter().find(|(key, ..)| *key == f).map(|(key, _, spots)| (*key, spots[0].0))
            }),
        };

        let pal = theme::of(ui);
        let painter = ui.painter_at(rect);
        // A handle among others too near to be read is a dot, so that a large design is not
        // hidden under its own loops; a loop still waiting for a role keeps its full handle.
        for (k, ((key, at), (_, state, _))) in all.iter().zip(&ordered).enumerate().rev() {
            if active.map(|a| a.0) == Some(key.as_str()) {
                continue;
            }
            if *state != handles::State::Decide && handles::crowded(&all, k) {
                handles::dot(&painter, *at, *state, pal);
            } else {
                handles::resting(&painter, *at, key, *state, pal, false);
            }
        }
        if let Some((key, anchor)) = active {
            let Some((_, state, spots)) = shown.iter().find(|(k, ..)| *k == key) else {
                return (all, nts);
            };
            let dots: Vec<egui::Pos2> = (0..l.scene.n_nt)
                .filter_map(|i| at(i).and_then(to_screen))
                .map(|sp| sp.0)
                .collect();
            let occ = handles::Occupancy::new(rect, &dots, handles::MARGIN);
            let partner = spots.iter().map(|sp| sp.0).find(|p| *p != anchor);
            let arc = partner.map(|b| handles::route(anchor, b, &occ, rect).0).unwrap_or_default();
            if let Some(b) = partner {
                handles::connector(&painter, &arc, pal);
                handles::resting(&painter, b, key, *state, pal, true);
            }
            let others: Vec<egui::Pos2> =
                all.iter().filter(|(k, _)| k != key).map(|(_, p)| *p).chain(partner).collect();
            let size = handles::bubble_size(&painter, key, *state);
            let centre = handles::place(anchor, size, &occ, &arc, &others, rect);
            handles::bubble(&painter, anchor, centre, key, *state, pal);
        }
        (all, nts)
    }

    /// Move the model `d` points across the view `rect`, as a drag does. The camera takes a
    /// drag as a share of the view's height, and of the field drawn in a view of this shape:
    /// the structure then stays under the pointer.
    pub(crate) fn pan_view(&mut self, d: egui::Vec2, rect: egui::Rect) {
        let tall = self.camera.fov_for(rect.aspect_ratio()) * 0.5;
        let per_point = tall.tan() / (self.camera.fov_y * 0.5).tan() / rect.height().max(1.0);
        self.camera.pan(d.x * per_point, d.y * per_point);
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
        let size = egui::vec2(ui.available_width().min(560.0), 44.0);
        // The label in the middle of a button as wide as the strip.
        let wide = |ui: &mut egui::Ui, on: bool, b: egui::Button<'_>| {
            let layout = egui::Layout::centered_and_justified(egui::Direction::LeftToRight);
            ui.allocate_ui_with_layout(size, layout, |ui| ui.add_enabled(on, b)).inner
        };
        let pal = theme::of(ui);
        let text = |t: String| RichText::new(t).strong().size(18.0).color(pal.on_accent);
        if let Some(job) = &self.job {
            let b = egui::Button::new(text("Cancel relax".into())).fill(pal.alert_fill);
            if wide(ui, !job.cancelling(), b)
                .on_hover_text("Stop the relax. No result is kept.")
                .clicked()
            {
                job.cancel();
            }
            return;
        }
        let b = egui::Button::new(text(self.relax_label())).fill(pal.accent_fill);
        if wide(ui, self.files.is_some(), b)
            .on_disabled_hover_text("Open a design first.")
            .on_hover_text(
                "Relax what this page is set up for: the tile alone, copies, a tube or sheet, \
                 or blocks from runs.",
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
            AssembleMode::Blocks => self.blocks_relax_label(),
            AssembleMode::Copies => match &self.assembly.spec {
                None => "Relax tile".to_string(),
                Some(s) => format!("Relax {} copies", s.copies),
            },
        }
    }

    /// Relax what the Assemble tab is set up for.
    fn start_relax(&mut self) {
        let ahead = if self.job.is_none() { self.relax_expect() } else { None };
        self.start_relax_as_set_up();
        // The clock runs for a relax that did start.
        if self.job.is_some() {
            if let Some((what, e)) = ahead {
                self.relax_clock = Some((std::time::Instant::now(), what, e));
            }
        }
    }

    fn start_relax_as_set_up(&mut self) {
        use crate::assemble::AssembleMode;
        match self.assemble_mode {
            AssembleMode::Lattice => self.start_lattice_relax(),
            AssembleMode::Dendrimer => {
                if self.dendrimer.snapshots && self.dendrimer.snapshot_dir.is_none() {
                    self.load_error = Some(
                        "Not grown: choose a snapshot folder, or turn snapshots off.".to_string(),
                    );
                    return;
                }
                self.start_growth();
            }
            AssembleMode::Copies => self.start_solve(),
            AssembleMode::Blocks => self.start_blocks_relax(),
        }
    }

    /// The drawing on screen, before any relax, follows the flags and loop roles it is built
    /// under: rebuilt on a worker a moment after they change ([`REDRAW_SETTLE`]), never while
    /// a relax or another build runs. The design's own choices (an other isomer) stay.
    /// (Formerly a Drawing button rebuilt it and cleared the other-isomer choices.)
    ///
    /// Show the design as pyFuRNAce drew it, unrelaxed, built under the current flags and
    /// loop roles. Earlier runs stay in the runs list.
    fn follow_drawing(&mut self, ctx: &egui::Context) {
        let now = self.drawing_sig();
        let stale = matches!(self.shown, Some(Shown::Initial { .. }))
            && self.drawing.is_none()
            && self.job.is_none()
            && !self.drawn_under.is_empty()
            && self.drawn_under != now;
        if !stale {
            self.redraw_at = None;
            return;
        }
        // A burst of edits builds once, from the last.
        match &self.redraw_at {
            Some((since, sig)) if *sig == now => {
                let waited = since.elapsed();
                if waited < REDRAW_SETTLE {
                    ctx.request_repaint_after(REDRAW_SETTLE - waited);
                    return;
                }
            }
            _ => {
                self.redraw_at = Some((std::time::Instant::now(), now));
                ctx.request_repaint_after(REDRAW_SETTLE);
                return;
            }
        }
        self.redraw_at = None;
        let name = self.files.as_ref().map(|f| f.name.clone()).unwrap_or_default();
        self.status = format!("{name}: settings changed; building the drawing...");
        self.show_drawing(false, true);
    }

    /// The flags and loop roles a drawing is built under: what the drawing on screen follows.
    fn drawing_sig(&self) -> String {
        format!(
            "{}|{:?}",
            knobs::to_config_toml(&self.flags),
            self.files.as_ref().map(|f| &f.roles)
        )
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
        self.drawing = Some(DrawingJob {
            name,
            frame_camera,
            reset,
            settings: self.settings_sig(),
            drawn: self.drawing_sig(),
            rx,
        });
    }

    /// Draw a finished drawing build. One for a design no longer open is dropped.
    fn poll_drawing(&mut self) {
        let Some(d) = &self.drawing else { return };
        let got = match d.rx.try_recv() {
            Ok(r) => r,
            Err(std::sync::mpsc::TryRecvError::Empty) => return,
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                Err("The drawing could not be built.".into())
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
                self.drawn_under = d.drawn;
                self.solved = None;
                self.atoms.clear();
                self.selection = None;
                self.highlight_kl = None;
                self.leave_full_atom();
                self.showing_start = false;
                // An import's manifest sits beside its `.dat`: the drawing is the input as read.
                let imported = self
                    .files
                    .as_ref()
                    .is_some_and(|f| f.dat.with_extension("import.toml").is_file());
                self.shown = Some(Shown::Initial { settings: d.settings, imported });
                self.draw_state.mark_dirty();
                if d.reset {
                    self.status = format!("{}: as drawn (built in {t:.2} s)", d.name);
                    self.load_error = None;
                } else {
                    self.status = self.status.replace("; building the drawing...", "");
                    self.status.push_str(&format!("; as drawn (built in {t:.2} s)"));
                }
            }
            Err(e) if d.reset => {
                self.load_error = Some(format!("the drawing could not be rebuilt: {e}"));
                // Not tried again until the settings change again.
                self.drawn_under = d.drawn;
            }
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
        self.solved_run = None;
        (self.flex, self.flex_job, self.flex_pdb) = (None, None, None);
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
        self.blocks.forget_design();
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
            format!("; other-isomer choice for loop(s) {} cleared", cleared.join(", "))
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
        let mut s = format!(
            "{}|{:?}|{:?}|{:?}",
            knobs::to_config_toml(&self.flags),
            self.files.as_ref().map(|f| &f.roles),
            self.assemble_mode,
            self.assembly.spec
        );
        if self.assemble_mode == crate::assemble::AssembleMode::Blocks {
            s.push_str(&self.blocks.setup_sig());
        }
        s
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
            if self.representation == Representation::Atomistic {
                self.representation = Representation::Coarse;
            }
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
            if matches!(
                self.view.colour_mode,
                ColourMode::Strain | ColourMode::BendChange | ColourMode::Flexibility
            ) {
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
            self.leave_full_atom();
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

    /// The line saying what the viewport is drawing, over its lower left corner.
    fn paint_view_label(&self, ui: &egui::Ui, rect: egui::Rect) {
        let Some(s) = &self.shown else { return };
        let mut text = s.label(&self.settings_sig());
        if self.representation == Representation::Atomistic {
            text.push_str(&format!("  |  full atom, {}", geometry_word(self.atoms_geometry())));
        }
        if self.breath_offsets.is_some() {
            text.push_str(&format!("  |  thermal motion, {:.0}%", 100.0 * self.breath.gain));
        }
        let pal = theme::of(ui);
        let colour = if s.provisional() { pal.gold_text } else { pal.text };
        let painter = ui.painter_at(rect);
        let galley = painter.layout_no_wrap(text, egui::FontId::proportional(16.0), colour);
        // Along the foot of the view, level with the Relax strip's bar; the top is the
        // toolbar's.
        let at = egui::pos2(rect.left() + 12.0, rect.bottom() - VIEW_LABEL_FOOT - galley.size().y);
        let bg = egui::Rect::from_min_size(
            at - egui::vec2(7.0, 4.0),
            galley.size() + egui::vec2(14.0, 8.0),
        );
        painter.rect_filled(bg, 6.0, pal.raised.gamma_multiply(0.92));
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
            StartChoice::Save(name) if self.assemble_mode == AssembleMode::Blocks => {
                self.save_blocks_setup(&name);
            }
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
                if let Some(b) = c.blocks.take() {
                    self.load_block_config(c, b, &p);
                    return;
                }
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
            ui.label("No result yet. Relax the design.");
            return;
        };
        let scene = &l.scene;
        theme::section(ui, &scene.name);
        ui.label(format!("{} nucleotides", scene.n_nt));
        theme::section(ui, "Metrics");
        Self::metrics_panel(ui, scene);
        if let Some(sc) = self.solved.as_ref().and_then(|s| s.lattice_score()) {
            theme::section(ui, "Lattice");
            match sc {
                Ok(sc) => crate::assemble::score_view(ui, &sc),
                Err(e) => {
                    ui.colored_label(theme::warn(ui), format!("not scored: {e}"));
                }
            }
        }
        theme::section(ui, "Kissing loops");
        Self::kl_panel(ui, scene);

        // The crossover caveat: a bare "0" would read as a structural fact.
        let n_crossovers = scene.bonds.iter().filter(|b| b.kind == BondKind::Crossover).count();
        if n_crossovers == 0 {
            ui.separator();
            ui.colored_label(
                theme::warn(ui),
                "No crossovers were found. With crossover_rest_source = \"inferred\", \
                     crossover steps shorter than 1.2 oxDNA units are read as backbone.",
            );
        }
        if let Some(n) = &self.atomistic_note {
            theme::section(ui, "Full atom");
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
        theme::section(ui, "Assembly");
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
                "strain per copy {strain:.3} pN nm: (E_N - N E_1)/N, with E_N = {:.3} over \
                     {} copies and E_1 = {:.3} for one copy relaxed alone, its joining loops \
                     free",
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
                "strain per copy {strain:.3} pN nm: (E_N - N E_1)/N, with E_N = {:.3} over \
                     {} copies and E_1 = {e1:.3}, the lower of the lone copy ({:.3}) and {}; \
                     used: {}",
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
                theme::warn(ui),
                format!(
                    "The single-copy reference ended {label} (gradient ratio {:.2e}){}, so \
                         the strain per copy is a bound.",
                    b.e1_report().grad_ratio,
                    if strain < 0.0 { ", and E_N/N is below E_1" } else { "" }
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
            ui.label("No runs yet.");
            return;
        }

        // ── the run list ────────────────────────────────────────────────────
        theme::section(ui, "Runs this session");
        if self.history.evicted > 0 {
            ui.label(
                RichText::new(format!(
                    "The latest {} runs are kept; {} earlier one(s) were dropped.",
                    rnatwine_run::history::CAPACITY,
                    self.history.evicted
                ))
                .small()
                .color(theme::of(ui).text_dim),
            );
        }

        let mut show: Option<usize> = None;
        let mut set_a: Option<usize> = None;
        // A run is two lines: its number, energy and how it ended, with the actions; then
        // the parameters it ran under and its winding count.
        for e in self.history.entries() {
            let on_screen = self.showing == Some(e.id);
            let pal = theme::of(ui);
            ui.horizontal(|ui| {
                let mut tag = RichText::new(format!("#{}", e.id)).monospace();
                if on_screen {
                    tag = tag.strong();
                }
                ui.label(tag);
                ui.label(RichText::new(format!("{:.4}", e.energy)).monospace());
                let t = e.report.termination;
                ui.colored_label(
                    if matches!(
                        t,
                        rnatwine_core::model::Termination::Converged
                            | rnatwine_core::model::Termination::NewtonConverged
                    ) && !e.report.stalled
                    {
                        ui.visuals().text_color()
                    } else {
                        theme::warn(ui)
                    },
                    e.report.termination_label(),
                );
                if ui
                    .add_enabled(!on_screen, egui::Button::new("view"))
                    .on_hover_text("Show this run.")
                    .clicked()
                {
                    show = Some(e.id);
                }
                if ui
                    .add_enabled(self.compare_with != Some(e.id), egui::Button::new("compare to"))
                    .clicked()
                {
                    set_a = Some(e.id);
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.add_space(6.0);
                if !e.adopted {
                    let arm = RichText::new(short(&e.arm, 44)).small();
                    ui.label(arm.color(theme::warn(ui))).on_hover_text(&e.arm);
                }
                let w = e.report.winding_defects;
                let winding =
                    RichText::new(format!("winding {w}/{}", e.report.stacks_total)).small();
                ui.label(winding.color(if w == 0 { pal.text_dim } else { theme::warn(ui) }));
                if !self.saved_runs.contains(&e.id) {
                    ui.label(RichText::new("not saved").small().color(pal.gold_text));
                }
            });
            ui.add_space(3.0);
        }
        if let Some(id) = show {
            self.show_run(id);
        }
        if let Some(id) = set_a {
            self.compare_with = Some(id);
            self.compare_open = true;
        }

        // A/B comparison view: ONLY when asked for, by "compare to" on a run.
        if !self.compare_open {
            return;
        }
        let Some(b_id) = self.showing.or_else(|| self.history.latest().map(|e| e.id)) else {
            return;
        };
        let Some(a_id) = self.compare_with.filter(|id| *id != b_id) else {
            ui.separator();
            ui.label("That run is the one on screen. View another run to compare the two.");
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
            theme::section(ui, "Comparison");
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
            ui.colored_label(theme::warn(ui), cav.as_str());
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
        // The tables fit the panel: values keep their width and the longest cells, the
        // metrics' names and the loop table's headings, wrap in the room left.
        let (body, mono) = (egui::TextStyle::Body, egui::TextStyle::Monospace);
        let delta = |m: &rnatwine_run::history::MetricPair| {
            if m.changed {
                m.delta.clone()
            } else {
                "=".to_string()
            }
        };
        let deltas: Vec<String> = c.metrics.iter().map(delta).collect();
        let widths = [
            widest(ui, c.metrics.iter().map(|m| (m.name, &body)).chain([("metric", &body)])),
            widest(ui, c.metrics.iter().map(|m| (m.a.as_str(), &mono)).chain([("A", &body)])),
            widest(ui, c.metrics.iter().map(|m| (m.b.as_str(), &mono)).chain([("B", &body)])),
            widest(ui, deltas.iter().map(|d| (d.as_str(), &mono)).chain([("delta", &body)])),
        ];
        let gap = ui.spacing().item_spacing.x;
        let bound = theme::column_bound(ui.available_width(), gap, &widths);
        egui::Grid::new("ab").striped(true).num_columns(4).max_col_width(bound).show(ui, |ui| {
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
                    ui.colored_label(theme::warn(ui), RichText::new(&m.delta).monospace());
                } else {
                    ui.label(RichText::new("=").weak());
                }
                ui.end_row();
            }
        });
        if c.energy_incomparable {
            ui.colored_label(theme::alert(ui), rnatwine_run::history::ENERGY_NOT_COMPARABLE);
        }

        // Per-KL detail: gap AND twist, never the boolean alone.
        if !c.kl.is_empty() {
            theme::section(ui, "Kissing loops");
            let heads =
                ["loop", "gap A (A)", "gap B (A)", "twist A (deg)", "twist B (deg)", "formed A/B"];
            let yes = |f: bool| if f { "yes" } else { "no" };
            let rows: Vec<[String; 6]> =
                c.kl.iter()
                    .map(|k| {
                        [
                            k.key.clone(),
                            format!("{:.3}", k.gap_a),
                            format!("{:.3}", k.gap_b),
                            format!("{:.2}", k.twist_a),
                            format!("{:.2}", k.twist_b),
                            format!(
                                "{}/{}{}",
                                yes(k.formed_a),
                                yes(k.formed_b),
                                if k.was_closed { "  (pre-closed)" } else { "" }
                            ),
                        ]
                    })
                    .collect();
            // Every column monospace but the last, which is words.
            let style = |j: usize| if j == 5 { &body } else { &mono };
            let widths: Vec<f32> = (0..6)
                .map(|j| {
                    let cells = rows.iter().map(|r| (r[j].as_str(), style(j)));
                    widest(ui, cells.chain([(heads[j], &body)]))
                })
                .collect();
            let bound = theme::column_bound(ui.available_width(), gap, &widths);
            egui::Grid::new("abkl").striped(true).num_columns(6).max_col_width(bound).show(
                ui,
                |ui| {
                    for h in heads {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    for r in &rows {
                        for (j, cell) in r.iter().enumerate() {
                            if j == 5 {
                                ui.label(cell);
                            } else {
                                ui.label(RichText::new(cell).monospace());
                            }
                        }
                        ui.end_row();
                    }
                },
            );
            ui.label(
                RichText::new("A loop is formed when its halves are within 5 degrees of register.")
                    .small()
                    .italics(),
            );
        }

        ui.separator();
        ui.label(RichText::new("Both runs:").strong());
        ui.label(RichText::new(c.a_row.summary()).monospace().small());
        ui.label(RichText::new(c.b_row.summary()).monospace().small());
        if ui.button("Copy this comparison").clicked() {
            ui.ctx().copy_text(c.text());
            self.status = "comparison copied".into();
        }
    }

    /// The view's options: the loop handles, the motion, the camera.
    fn view_panel(&mut self, ui: &mut egui::Ui) {
        let Some(l) = &self.loaded else {
            ui.label("Open a design first.");
            return;
        };
        let scene = &l.scene;
        let dim = theme::of(ui).text_dim;
        // Each ramp states its own quantity and units.
        let caption = match self.view.colour_mode {
            ColourMode::Displacement => Some(scene.displacement_caveat()),
            ColourMode::Flexibility => Some(match (&self.flex, &self.flex_job) {
                (_, Some(_)) => "Flexibility is being computed...".to_string(),
                (Some((_, Err(e))), _) => format!("Flexibility could not be computed: {e}"),
                _ => scene.flexibility_caveat(),
            }),
            ColourMode::FiveToThree => {
                Some("Position along each strand: 5' blue, 3' gold.".to_string())
            }
            ColourMode::Reference => Some(self.reference_caption()),
            _ => None,
        };
        if let Some(c) = caption {
            ui.label(RichText::new(c).small().color(dim));
            ui.add_space(4.0);
        }

        // The model: the same rows in every view, each meaning that view's own.
        ui.separator();
        let (model, size_hint) = match self.representation {
            Representation::Coarse => ("Coarse", "Nucleotide sphere radius."),
            Representation::Twine => ("Twine", "Tube thickness, relative to the default."),
            Representation::Atomistic => ("Full atom", "Atom size, relative to the default."),
        };
        ui.label(RichText::new(model).strong());
        let mut vdirty = false;
        egui::Grid::new("view_model_rows").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            ui.label("size");
            let r = match self.representation {
                Representation::Coarse => ui.add(
                    egui::Slider::new(&mut self.view.sphere_radius, 0.05..=0.40)
                        .suffix(" nm")
                        .fixed_decimals(2),
                ),
                Representation::Twine => ui.add(
                    egui::Slider::new(&mut self.view.twine_width, 0.4..=1.6)
                        .suffix("\u{d7}")
                        .fixed_decimals(2),
                ),
                Representation::Atomistic => ui.add(
                    egui::Slider::new(&mut self.atom_ball_scale, 0.25..=2.5)
                        .suffix("\u{d7}")
                        .fixed_decimals(2),
                ),
            };
            vdirty |= r.on_hover_text(size_hint).changed();
            ui.end_row();
            ui.label("style");
            match self.representation {
                Representation::Coarse => {
                    ui.label(RichText::new("spheres and rods").color(dim));
                }
                Representation::Twine => {
                    let mut plain = self.view.plain_twine;
                    theme::segmented(ui, |ui| {
                        ui.selectable_value(&mut plain, false, "rope")
                            .on_hover_text("Laid plies and fibres.");
                        ui.selectable_value(&mut plain, true, "tube")
                            .on_hover_text("A smooth tube along each strand.");
                    });
                    if plain != self.view.plain_twine {
                        self.view.plain_twine = plain;
                        self.prefs.plain_twine = plain;
                        self.prefs.save();
                        vdirty = true;
                    }
                }
                Representation::Atomistic => {
                    theme::segmented(ui, |ui| {
                        for (c, name) in [
                            (crate::atomistic::AtomColouring::Element, "element"),
                            (crate::atomistic::AtomColouring::Residue, "nucleotide"),
                        ] {
                            vdirty |=
                                ui.selectable_value(&mut self.atom_colouring, c, name).changed();
                        }
                    });
                }
            }
            ui.end_row();
        });
        if self.representation == Representation::Atomistic {
            if let Some(n) = &self.atomistic_note {
                ui.label(RichText::new(n).small().color(dim));
            }
        }

        // What is drawn: the same in every view.
        ui.separator();
        ui.label(RichText::new("Show").strong());
        let mut handles = !self.loop_ui.hide_labels;
        egui::Grid::new("view_show_rows").num_columns(2).spacing([12.0, 4.0]).show(ui, |ui| {
            if ui
                .checkbox(&mut handles, "loop labels")
                .on_hover_text("Kissing-loop keys (0_1, 0_2, ...) over the view.")
                .changed()
            {
                self.loop_ui.hide_labels = !handles;
            }
            let v = &mut self.view;
            let rows: [(&mut bool, &str, &str); 7] = [
                (&mut v.show_rungs, "base pairs", "A rod across each base pair."),
                (&mut v.show_kl, "loop bonds", "Kissing-loop pairs, colored by outcome."),
                (&mut v.show_bkl, "bKL bonds", "Undeclared branched-kissing-loop pairs."),
                (&mut v.show_crossovers, "crossovers", "Crossover steps in their own color."),
                (&mut v.show_clashes, "clashes", "Markers between clashing nucleotides."),
                (&mut v.show_built, "drawn model", "The design as drawn, as a pale overlay."),
                (&mut v.dim_unhighlighted, "dim the rest", "Fade all but a selection."),
            ];
            for (k, (flag, name, hint)) in rows.into_iter().enumerate() {
                if k % 2 == 1 {
                    ui.end_row();
                }
                vdirty |= ui.checkbox(flag, name).on_hover_text(hint).changed();
            }
            ui.end_row();
        });
        if vdirty {
            self.draw_state.mark_dirty();
        }

        ui.separator();
        ui.label(RichText::new("Thermal motion").strong());
        // One knob: the amount of motion, as a share of the thermal swing at 310 K.
        // Temperature and amplitude scaled the same swing, so they are one.
        // One big knob, centered, its name and setting under it. Turning it up sets the
        // structure moving.
        let free = self.breathe_blocked().is_none();
        ui.vertical_centered(|ui| {
            let gain = self.breath.gain;
            let turned = ui.add(crate::knob::Knob::new(
                &mut self.breath.gain,
                KNOB_PT,
                rnatwine_run::breathe::Breath::default().gain,
                "amount of motion",
            ));
            if turned.changed() && self.breath.gain > gain && !self.breathing && free {
                self.breathing = true;
            }
            let _ = turned.on_hover_text(knob_hint(self.breath.gain));
            ui.label(
                RichText::new(format!(
                    "amplitude {:.0}% of thermal (310 K)",
                    100.0 * self.breath.gain
                ))
                .small()
                .color(dim),
            );
        });
        // Why it cannot play, or that it is getting ready. How far very soft modes are held
        // (`breathe::reach`) is a drawing safeguard, not something to act on: not shown.
        let state = match (&self.flex, &self.flex_job) {
            (_, Some(_)) if self.breathing => Some("Computing normal modes...".to_string()),
            (Some((_, Err(e))), _) => Some(format!("Normal modes failed: {e}")),
            _ => self.breathe_blocked().map(str::to_string),
        };
        if let Some(t) = state {
            ui.label(RichText::new(t).small().color(dim));
        }

        if let Some(sel) = self.selection {
            ui.separator();
            ui.label(RichText::new(describe_nucleotide(scene, sel)).small());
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
        // The scene carries the flexibility only while it is the geometry that was computed at.
        let spread = match &self.flex {
            Some((serial, Ok(f))) if *serial == self.solve_serial && self.relaxed_on_screen() => {
                Some(&f.spread)
            }
            _ => None,
        };
        if let Some(l) = self.loaded.as_mut() {
            if spread.is_some() == l.scene.rmsf_nm.is_empty() {
                l.scene.set_flexibility(spread);
            }
        }
        // And the distances from the reference only while they are of the structure drawn.
        let per_nt = self.reference_now().map(|r| (r.per_nt_ang.clone(), r.colour_cap_ang()));
        if let Some(l) = self.loaded.as_mut() {
            match &per_nt {
                Some((d, cap)) => l.scene.set_reference(Some((d, *cap))),
                None if !l.scene.reference_ang.is_empty() => l.scene.set_reference(None),
                None => {}
            }
        }
        if let Some(l) = &self.loaded {
            let mut opts = self.view.clone();
            let twine = self.representation == Representation::Twine;
            opts.plain_by_copy = self.plain_by_copy(&l.scene, twine);
            opts.selected = self.selection;
            opts.highlight_kl = self.highlight_kl.or(opts.highlight_kl);
            if self.showing_start {
                opts.show_clashes = false;
            }
            let atomistic = self.representation == Representation::Atomistic;
            let mut data = match (atomistic, self.atoms.get(self.atoms_geometry())) {
                (true, Some(v)) => {
                    let s = &v.build.structure;
                    // Residue colours come from the same ramp the coarse view uses,
                    // so a strain- or displacement-coloured atomistic view agrees
                    // with the nucleotide view it replaced.
                    let cap = opts.strain_cap.unwrap_or_else(|| l.scene.strain_cap());
                    let cols = crate::build_draw::coarse_colours(&l.scene, &opts, cap);
                    // The scene's frame, so the atoms land in the same space as
                    // the coarse geometry. Omitting it draws the molecule in the
                    // design's raw coordinates.
                    crate::atomistic::draw_atoms_focused(
                        s,
                        self.atom_colouring,
                        &cols,
                        self.atom_ball_scale,
                        crate::atomistic::STICK_RADIUS_NM,
                        Some(&l.scene.frame),
                        &build_draw::atom_focus(&l.scene, &opts),
                    )
                }
                _ if self.representation == Representation::Twine => {
                    build_draw::build_twine(&l.scene, &opts, self.breath_offsets.as_deref())
                }
                _ => build_draw::build_displaced(&l.scene, &opts, self.breath_offsets.as_deref()),
            };
            let shown = self.exp_ref.as_ref().is_some_and(|c| c.overlay);
            if let (true, Some(r)) = (shown, self.reference_now()) {
                build_draw::add_reference(&mut data, &r.overlay, &l.scene.frame);
            }
            self.draw = Arc::new(data);
        }
        // Clears dirty and raises the upload debt together — see `crate::drawstate`.
        self.draw_state.rebuilt();
        // The card follows what is drawn: a new selection, geometry or breath.
        self.refresh_nt_report();
    }

    /// Runs of this session not yet written to a run file.
    fn unsaved(&self) -> usize {
        // A run relaxed into a map has no run file to save: its structures are its record.
        self.history
            .entries()
            .iter()
            .filter(|e| !self.saved_runs.contains(&e.id) && !self.maps.runs.contains_key(&e.id))
            .count()
    }

    /// The steps in order: each with its name, whether it can be gone to, and why not. With
    /// them, whether a design is open and whether there is a run.
    fn steps(&self) -> ([StepRow; 5], bool, bool) {
        let has_design = self.files.is_some();
        let has_run = self.solved.is_some() || !self.history.is_empty();
        let steps = [
            (Step::Open, "Open", true, ""),
            (Step::Build, "Build", has_design, "Open a design first."),
            (Step::Inspect, "Inspect", has_run || has_design, "Open a design first."),
            (Step::Edit, "Edit", has_design, "Open a design first."),
            (Step::Export, "Export", has_run || has_design, "Open a design first."),
        ];
        (steps, has_design, has_run)
    }

    /// The rail down the left of every page: the logo (turning while anything is computed),
    /// the steps down a cord that is in color as far as the step that is on (Export counting
    /// the runs not yet saved), and at the foot Settings, About and the light / dark switch.
    fn rail(&mut self, root: &mut egui::Ui) {
        let (steps, _, _) = self.steps();
        let (ground, ink) = theme::rail_ground();
        let margin = egui::vec2(8.0, 14.0);
        let (art, busy) = (self.art.clone(), self.busy());
        let current = steps.iter().position(|x| x.0 == self.step).unwrap_or(0);
        let frame = egui::Frame::side_top_panel(root.style())
            .fill(ground[0])
            .inner_margin(egui::Margin::symmetric(margin.x as i8, margin.y as i8));
        let rail = egui::containers::Panel::left("rail")
            .frame(frame)
            .resizable(false)
            .default_size(RAIL_W)
            .size_range(RAIL_W..=RAIL_W);
        rail.show(root, |ui| {
            theme::paint_rail(ui.painter(), ui.max_rect().expand2(margin), ground);
            ui.vertical_centered(|ui| {
                let pal = theme::of(ui);
                ui.spacing_mut().item_spacing.y = 0.0;
                // What the rail holds is of fixed height but for the logo and the threads,
                // which take what room the window leaves: large in a tall window.
                let foot = 3.0 * (theme::CONTROL_H + 8.0);
                let fixed = 5.0 * theme::STEP_H + foot + 30.0 + 24.0;
                let room = (ui.available_height() - fixed).max(0.0);
                // In the shortest window the name goes and the logo stands alone.
                let short = room < 100.0;
                let logo = if short { 44.0 } else { (room * 0.42).clamp(56.0, 100.0) };
                let thread = if short { 5.0 } else { ((room - logo) / 4.0).clamp(12.0, 44.0) };
                if let Some(art) = &art {
                    art.ring(ui, logo, busy);
                }
                if short {
                    ui.add_space(4.0);
                } else {
                    ui.label(RichText::new("RNAtwine").strong().size(18.0).color(ink));
                    ui.add_space(12.0);
                }
                let mut steps_end = 0.0f32;
                for (k, (step, name, on, why)) in steps.into_iter().enumerate() {
                    if k > 0 {
                        let (r, _) =
                            ui.allocate_exact_size(egui::vec2(20.0, thread), egui::Sense::hover());
                        if let Some(art) = &art {
                            art.thread_down(ui.painter(), r, k <= current);
                        }
                    }
                    let chosen = self.step == step;
                    let tile = |ui: &mut egui::Ui| theme::step_tile(ui, k + 1, name, chosen, ink);
                    let tile = ui.add_enabled(on, tile);
                    steps_end = tile.rect.bottom();
                    // Runs not yet saved, counted on the step that saves them: the one way to
                    // Export is its step.
                    let unsaved = if step == Step::Export { self.unsaved() } else { 0 };
                    let tile = if unsaved > 0 {
                        let c = egui::pos2(tile.rect.center().x + 17.0, tile.rect.top() + 8.0);
                        let ring = egui::Stroke::new(2.0, ground[0]);
                        ui.painter().circle(c, UNSAVED_BADGE_R, pal.wood_fill, ring);
                        let digits = egui::FontId::proportional(11.5);
                        let n = unsaved.to_string();
                        ui.painter().text(c, egui::Align2::CENTER_CENTER, n, digits, pal.on_wood);
                        tile.on_hover_text(format!(
                            "Save and export. {unsaved} run(s) not saved yet; {SAVE_KEYS} saves \
                             the one on screen."
                        ))
                    } else {
                        tile
                    };
                    if tile.on_disabled_hover_text(why).clicked() {
                        self.step = step;
                    }
                }
                ui.with_layout(egui::Layout::bottom_up(egui::Align::Center), |ui| {
                    // Three buttons of one size. (Export is reached by its step, which counts
                    // the runs not yet saved.)
                    ui.spacing_mut().item_spacing.y = 8.0;
                    let (word, to) = if ui.visuals().dark_mode {
                        ("Light", egui::ThemePreference::Light)
                    } else {
                        ("Dark", egui::ThemePreference::Dark)
                    };
                    if ui
                        .add_sized(theme::RAIL_BUTTON, egui::Button::new(word))
                        .on_hover_text("Switch between dark and light.")
                        .clicked()
                    {
                        ui.ctx().set_theme(to);
                    }
                    let about = egui::Button::new("About").selected(self.about);
                    if ui.add_sized(theme::RAIL_BUTTON, about).clicked() {
                        self.about = !self.about;
                    }
                    let settings = egui::Button::new("Settings").selected(self.settings_open);
                    let settings = ui
                        .add_sized(theme::RAIL_BUTTON, settings)
                        .on_hover_text("The CPU cores relaxes use.");
                    // How far the steps run under the foot: nothing, in a window that fits.
                    self.rail_overlap = (steps_end - settings.rect.top()).max(0.0);
                    if settings.clicked() {
                        self.settings_open = !self.settings_open;
                    }
                });
            });
        });
    }

    /// The open design in one line: its name, size, and how many loops still need a role.
    fn design_line(&self) -> String {
        let Some(f) = &self.files else { return "no design open".into() };
        let mut line = f.name.clone();
        // The size of what is on screen: the tile, or all the copies of an assembly.
        if let Some(l) = &self.loaded {
            line.push_str(&format!("  \u{b7}  {} nt", l.scene.n_nt));
        }
        let ask = self.loops.iter().filter(|l| l.undecided()).count();
        if ask > 0 {
            line.push_str(&format!("  \u{b7}  {ask} loop(s) need a role"));
        }
        line
    }

    /// The status line, along the bottom: the last thing that happened, in full on hover.
    fn status_bar(&mut self, root: &mut egui::Ui) {
        egui::containers::Panel::bottom("status").show(root, |ui| {
            ui.horizontal(|ui| {
                // The open design is named here, first.
                let line = RichText::new(self.design_line()).small().strong();
                ui.label(line.color(theme::of(ui).text_strong));
                ui.separator();
                let text = RichText::new(&self.status).small().color(theme::of(ui).text_dim);
                ui.add(egui::Label::new(text).truncate()).on_hover_text(&self.status);
            });
        });
    }

    /// The side panel: the page of the step in the header.
    fn side_panel(&mut self, root: &mut egui::Ui) {
        // The side panel is bounded: no label, however long, may push the view narrower
        // than the panel's maximum allows. Its contents are meant to wrap to its width; what
        // does not is reached by scrolling sideways and never widens the panel, since a right
        // panel wider than its bound is drawn with its left edge under the view.
        let mut overflow = 0.0;
        let margin = egui::Margin { left: 16, right: 8, top: 10, bottom: 8 };
        let frame = egui::Frame::side_top_panel(root.style()).inner_margin(margin);
        let side = egui::containers::Panel::right("side")
            .frame(frame)
            .default_size(470.0)
            .size_range(400.0..=680.0);
        side.show(root, |ui| {
            if self.step == Step::Build && self.files.is_some() {
                egui::containers::Panel::bottom("relax").show(ui, |ui| self.relax_strip(ui));
            }
            let area = egui::ScrollArea::both().auto_shrink([false, false]);
            let out = area.show(ui, |ui| {
                if let Some(e) = &self.load_error {
                    ui.colored_label(theme::alert(ui), format!("Failed:\n{e}"));
                    ui.separator();
                }
                ui.set_max_width(ui.available_width());
                match self.step {
                    Step::Open => {
                        self.open_buttons(ui);
                        ui.separator();
                        self.browser_panel(ui);
                    }
                    Step::Build => {
                        self.assemble_panel(ui);
                        ui.separator();
                        egui::CollapsingHeader::new("Design files and kissing-loop template")
                            .show(ui, |ui| self.design_details(ui));
                    }
                    Step::Inspect => self.inspect_page(ui),
                    Step::Edit => {
                        theme::section(ui, "Edit lengths");
                        self.adjust_panel(ui);
                    }
                    Step::Export => {
                        self.export_panel(ui);
                        ui.separator();
                        self.image_section(ui);
                        ui.separator();
                        self.twine_export(ui);
                    }
                }
            });
            overflow = (out.content_size.x - out.inner_rect.width()).max(0.0);
        });
        self.side_overflow = overflow;
    }

    /// The view as an image: its size, its ground, and the button that writes it.
    fn image_section(&mut self, ui: &mut egui::Ui) {
        use crate::image_export::{sizes, SCALES};
        theme::section(ui, "Image");
        if self.loaded.is_none() || !self.view_rect.is_positive() {
            ui.label("Open a design first.");
            return;
        }
        let dim = theme::of(ui).text_dim;
        ui.label(
            RichText::new(
                "The view as drawn, in its colors and from its camera, at a multiple of its \
                 size, drawn twice as fine and smoothed down.",
            )
            .small()
            .color(dim),
        );
        let max_side =
            self.gpu.as_ref().map_or(8192, |g| g.device.limits().max_texture_dimension_2d);
        let (w, h) = (self.view_rect.width(), self.view_rect.height());
        ui.horizontal_wrapped(|ui| {
            for s in SCALES {
                let ((pw, ph), _) = sizes(w, h, s, max_side);
                let label = format!("{s}\u{d7} ({pw} \u{d7} {ph})");
                if ui.selectable_label(self.image_scale == s, label).clicked() {
                    self.image_scale = s;
                }
            }
        });
        ui.checkbox(&mut self.image_transparent, "transparent background");
        if ui.button("Export image (.png)...").clicked() {
            let name = self.loaded.as_ref().map_or_else(String::new, |l| l.scene.name.clone());
            let pick = rfd::FileDialog::new()
                .add_filter("PNG image", &["png"])
                .set_file_name(format!("{name}.png"))
                .save_file();
            if let Some(path) = pick {
                self.status = match self.export_image(&path, theme::of(ui)) {
                    Ok((pw, ph, how)) => {
                        format!("image written to {} ({pw} \u{d7} {ph}{how})", path.display())
                    }
                    Err(e) => format!("image not written: {e:#}"),
                };
            }
        }
    }

    /// Write the view as a PNG at `path`, lit for the palette `pal`: its size and how it was
    /// drawn. The GPU draws it as the view does; the CPU rasteriser stands in if that fails
    /// ([`crate::image_export::draw`], which the render mode draws with too).
    fn export_image(
        &mut self,
        path: &std::path::Path,
        pal: &theme::Palette,
    ) -> anyhow::Result<(u32, u32, &'static str)> {
        use crate::image_export::{draw, sizes, Drawer, ImageGpu, Request};
        let l = self.loaded.as_ref().ok_or_else(|| anyhow::anyhow!("no design on screen"))?;
        let max_side =
            self.gpu.as_ref().map_or(8192, |g| g.device.limits().max_texture_dimension_2d);
        let (vw, vh) = (self.view_rect.width(), self.view_rect.height());
        let ((w, h), ss) = sizes(vw, vh, self.image_scale, max_side);
        // The ground as the window shows it: the target, like the window's surface, stores
        // the values it is given, so the clear is the panel's color, not its linear value.
        let [r, g, b, _] = pal.window.to_normalized_gamma_f32();
        let request = Request {
            data: &self.draw,
            camera: &self.camera,
            scene_radius: l.scene.bounds.radius(),
            light: &self.view_light,
            dark: std::ptr::eq(pal, theme::for_dark(true)),
            ground: [r, g, b],
            transparent: self.image_transparent,
            size: (w, h),
            supersample: ss,
        };
        let gpu = match (&self.gpu, &mut self.image_gpu) {
            (Some(rs), image) => Some((
                &rs.device,
                &rs.queue,
                image.get_or_insert_with(|| ImageGpu::new(&rs.device)),
            )),
            (None, _) => None,
        };
        let (rgba, drawer, _) = draw(&request, gpu);
        crate::offscreen::write_png(path, &rgba, w, h)?;
        Ok((w, h, if drawer == Drawer::Cpu { ", drawn on the CPU" } else { "" }))
    }

    /// The twine model of what is on screen, as a mesh another renderer can open.
    fn twine_export(&mut self, ui: &mut egui::Ui) {
        theme::section(ui, "Twine model");
        let Some(l) = &self.loaded else {
            ui.label("Open a design first.");
            return;
        };
        ui.label(
            RichText::new(
                "The structure on screen as a twine mesh, in the colors on screen, for \
                     ChimeraX, Blender and other renderers. It is in \u{e5}ngstr\u{f6}m and lies on the \
                     exported PDB.",
            )
            .small()
            .color(theme::of(ui).text_dim),
        );
        ui.checkbox(&mut self.mesh_fibres, "with fibers").on_hover_text(
            "Each ply as a core with seven fibers. Without them the plies are smooth and \
                 the file is about a quarter of the size.",
        );
        if ui.button("Write twine model (.glb)").clicked() {
            let name = format!("{}.twine.glb", l.scene.name);
            let pick =
                rfd::FileDialog::new().add_filter("glTF binary", &["glb"]).set_file_name(name);
            if let Some(path) = pick.save_file() {
                let mut opts = self.view.clone();
                opts.plain_by_copy = self.plain_by_copy(&l.scene, true);
                match crate::twine_mesh::export(&path, &l.scene, &opts, self.mesh_fibres) {
                    Ok((vertices, triangles)) => {
                        let mb = std::fs::metadata(&path).map_or(0.0, |m| m.len() as f64 / 1e6);
                        self.status = format!(
                            "twine model written to {}: {vertices} vertices, {triangles} \
                             triangles, {mb:.1} MB",
                            path.display()
                        );
                    }
                    Err(e) => {
                        self.load_error = Some(format!("the twine model was not written: {e}"))
                    }
                }
            }
        }
    }

    /// The Inspect step: the run on screen, this session's runs, or the model against a
    /// deposited structure.
    fn inspect_page(&mut self, ui: &mut egui::Ui) {
        theme::segmented(ui, |ui| {
            ui.selectable_value(&mut self.inspect, InspectPage::Results, "This run");
            ui.selectable_value(&mut self.inspect, InspectPage::Experiment, "Compare");
            ui.selectable_value(
                &mut self.inspect,
                InspectPage::Runs,
                format!("Runs ({})", self.history.len()),
            );
        });
        ui.separator();
        match self.inspect {
            InspectPage::Results => self.results_panel(ui),
            InspectPage::Runs => self.compare_panel(ui),
            InspectPage::Experiment => self.experiment_panel(ui),
        }
    }

    /// The toolbar over the 3D view, an island across its width: on the left what is drawn
    /// (which geometry, which representation), on the right how (colors, motion, options,
    /// the camera reset). In a window too narrow for one row the two groups take a row each.
    fn view_toolbar(&mut self, ui: &mut egui::Ui) {
        let pal = theme::of(ui);
        let frame = egui::Frame::NONE
            .fill(pal.raised)
            .stroke(egui::Stroke::new(1.0, pal.line))
            .corner_radius(theme::RADIUS + 8)
            .outer_margin(egui::Margin::symmetric(10, 8))
            .inner_margin(egui::Margin::symmetric(10, 8));
        frame.show(ui, |ui| {
            // Each group's width is the one it took in the last frame.
            let [what, how] = self.toolbar_w;
            let one_row = what + how + 24.0 <= ui.available_width();
            let mut took = [0.0, 0.0];
            if one_row {
                // One row spans the view; two rows are an island as wide as the longer.
                ui.set_width(ui.available_width());
                ui.horizontal(|ui| {
                    took[0] = ui.scope(|ui| self.toolbar_what(ui)).response.rect.width();
                    ui.add_space((ui.available_width() - how).max(0.0));
                    took[1] = ui.scope(|ui| self.toolbar_how(ui)).response.rect.width();
                });
            } else {
                took[0] = ui.horizontal(|ui| self.toolbar_what(ui)).response.rect.width();
                took[1] = ui.horizontal(|ui| self.toolbar_how(ui)).response.rect.width();
            }
            self.toolbar_w = took;
        });
    }

    /// The toolbar's left group: the drawn or the relaxed geometry, and the representation.
    fn toolbar_what(&mut self, ui: &mut egui::Ui) {
        // One switch between the shape a relax started from and its result, coarse and full
        // atom alike; always there, so the toolbar keeps its layout, and live once there is
        // a relax to compare.
        let (drawn, relaxed) = match &self.shown {
            Some(Shown::Initial { .. } | Shown::RelaxStart { .. }) => (true, false),
            Some(Shown::Relaxed { .. }) => (false, true),
            _ => (false, false),
        };
        let why = match &self.shown {
            _ if self.job.is_some() => Some("A relax is running."),
            Some(Shown::Relaxed { .. } | Shown::RelaxStart { .. }) => None,
            Some(Shown::Edited { .. }) => Some("The edited design, not relaxed since its edit."),
            Some(Shown::Placed { .. }) => Some("The blocks as placed, before any relax."),
            Some(Shown::Stopped { .. }) => Some("The relax stopped without a result."),
            _ => Some("Relax the design to compare it with the drawing."),
        };
        theme::segmented(ui, |ui| {
            let on = why.is_none();
            if ui
                .add_enabled(on, egui::Button::selectable(drawn, "Drawn"))
                .on_hover_text("The design as drawn: the shape the relax started from.")
                .on_disabled_hover_text(why.unwrap_or_default())
                .clicked()
            {
                self.set_showing_start(true);
            }
            if ui
                .add_enabled(on, egui::Button::selectable(relaxed, "Relaxed"))
                .on_hover_text("The relaxed structure.")
                .on_disabled_hover_text(why.unwrap_or_default())
                .clicked()
            {
                self.set_showing_start(false);
            }
        });
        // Switching representation is a draw change only: it re-solves nothing and
        // re-exports nothing, because the atoms are cached.
        theme::segmented(ui, |ui| {
            if ui
                .selectable_value(&mut self.representation, Representation::Coarse, "Coarse")
                .clicked()
            {
                self.draw_state.mark_dirty();
            }
            if ui
                .selectable_value(&mut self.representation, Representation::Twine, "Twine")
                .on_hover_text("Each strand drawn as laid twine.")
                .clicked()
            {
                self.draw_state.mark_dirty();
            }
            let have = self.solved.is_some();
            let on = self.representation == Representation::Atomistic;
            if ui
                .add_enabled(have, egui::Button::selectable(on, "Full atom"))
                .on_disabled_hover_text("Relax a design first.")
                .on_hover_text("Full atoms for this run, built once.")
                .clicked()
                && !on
            {
                self.representation = Representation::Atomistic;
                self.start_atomistic(AtomisticIntent::View);
            }
        });
        if let Some(job) = &self.atomistic_job {
            if ui.button("Cancel build").on_hover_text("Stop the full-atom build.").clicked() {
                job.cancel();
            }
            if let Some(art) = &self.art {
                art.ring(ui, 34.0, true);
            }
        }
    }

    /// The toolbar's right group: the colors, the idle motion, the view's options and the
    /// camera. Every control keeps its width whatever is chosen, so the group never moves.
    fn toolbar_how(&mut self, ui: &mut egui::Ui) {
        self.colour_menu(ui);
        let blocked = self.breathe_blocked();
        if ui
            .add_enabled(
                blocked.is_none(),
                egui::Button::new("Thermal motion").selected(self.breathing && blocked.is_none()),
            )
            .on_hover_text(
                "Animate the softest collective normal modes of the relaxed structure. \
                 Amplitude: View options.",
            )
            .on_disabled_hover_text(blocked.unwrap_or_default())
            .clicked()
        {
            self.breathing = !self.breathing;
        }
        if ui
            .add(egui::Button::new("View options").selected(self.view_options))
            .on_hover_text("Loop labels, the twine's look, full-atom style, amount of motion.")
            .clicked()
        {
            self.open_view_window(ViewWindow::Options);
        }
        if ui
            .add(egui::Button::new("Camera").selected(self.camera_dialog))
            .on_hover_text("Reset the view, look along the structure's axes, and the turntable.")
            .clicked()
        {
            self.open_view_window(ViewWindow::Camera);
        }
    }

    /// The color menu: one button, as wide for every mode, and the modes under it; in the
    /// twine view plain's twines are a submenu of plain.
    fn colour_menu(&mut self, ui: &mut egui::Ui) {
        let label = |m: ColourMode| format!("Color: {}", m.label());
        let font = egui::TextStyle::Button.resolve(ui.style());
        let widest = COLOUR_MENU
            .iter()
            .map(|&m| {
                let g = ui.painter().layout_no_wrap(label(m), font.clone(), egui::Color32::WHITE);
                g.size().x
            })
            .fold(0.0, f32::max);
        let gap = ui.spacing().icon_spacing;
        let width = widest + 2.0 * ui.spacing().button_padding.x + 2.0 * gap + CHEVRON_W + 2.0;
        let chevron = egui::Atom::custom(egui::Id::new("colour_menu_chevron"), [CHEVRON_W, 8.0]);
        let button = egui::Button::new((
            egui::Atom::from(label(self.view.colour_mode)),
            egui::Atom::grow(),
            chevron,
        ))
        .min_size(egui::vec2(width, 0.0));
        let twine = self.representation == Representation::Twine;
        let copies = self.loaded.as_ref().map_or(0, |l| l.scene.copy_starts.len());
        let mut dirty = false;
        let (r, _) = egui::containers::menu::MenuButton::from_button(button).ui(ui, |ui| {
            for m in COLOUR_MENU {
                let on = self.view.colour_mode == m;
                if m == ColourMode::Uniform {
                    ui.menu_button(m.label(), |ui| {
                        let (list, chosen) = self.plains(twine);
                        for &(name, hex) in list {
                            let c = colour::srgb_hex(hex);
                            if ui.selectable_label(on && chosen == c, name).clicked() {
                                self.view.colour_mode = m;
                                if twine {
                                    self.view.twine = c;
                                } else {
                                    self.view.coarse = c;
                                }
                                dirty = true;
                                ui.close();
                            }
                        }
                        if copies > 1 {
                            ui.separator();
                            let alt = ui
                                .checkbox(&mut self.view.alternate_copies, "alternate copies")
                                .on_hover_text(
                                    "Copies joined to each other take the colors in turn.",
                                );
                            if alt.changed() {
                                self.view.colour_mode = m;
                                dirty = true;
                            }
                        }
                    });
                } else if ui.selectable_label(on, m.label()).clicked() {
                    self.view.colour_mode = m;
                    dirty = true;
                    ui.close();
                }
            }
        });
        let r = r.on_hover_text("What the colors show.");
        // The chevron, painted in the room kept for it at the button's right end.
        let ink = ui.style().interact(&r).fg_stroke.color;
        let c = egui::pos2(
            r.rect.right() - ui.spacing().button_padding.x - CHEVRON_W / 2.0,
            r.rect.center().y,
        );
        let h = CHEVRON_W * 0.32;
        ui.painter().add(egui::Shape::convex_polygon(
            vec![
                c + egui::vec2(-h, -h * 0.55),
                c + egui::vec2(h, -h * 0.55),
                c + egui::vec2(0.0, h * 0.75),
            ],
            ink,
            egui::Stroke::NONE,
        ));
        if dirty {
            self.draw_state.mark_dirty();
        }
    }

    /// Why the thermal motion cannot be shown now, if it cannot: it moves the latest relaxed
    /// structure, coarse or twine, while nothing is relaxing.
    fn breathe_blocked(&self) -> Option<&'static str> {
        if self.solved.is_none() {
            Some("Needs a relaxed structure.")
        } else if self.job.is_some() {
            Some("Unavailable while a relax runs.")
        } else if self.representation == Representation::Atomistic {
            Some("Coarse and twine views only.")
        } else if !self.relaxed_on_screen() {
            Some("Show the latest relaxed structure (Relaxed).")
        } else if self.flex_now().is_some_and(|f| f.modes.is_empty()) {
            Some("No collective soft mode: the softest modes are local (loops, ends).")
        } else {
            None
        }
    }

    /// A corner of the 3D view (as laid out last frame; the window's before the first),
    /// offset by `by`: where a window over the view is pinned.
    fn view_corner(&self, corner: egui::Align2, by: egui::Vec2, ctx: &egui::Context) -> egui::Pos2 {
        let r = if self.view_rect.is_positive() { self.view_rect } else { ctx.content_rect() };
        corner.pos_in_rect(&r) + by
    }

    /// Save the run on screen to a run file the user names: the save shortcut, from any page.
    fn save_run(&mut self) {
        match self.run_on_screen() {
            Some(id) if self.maps.runs.contains_key(&id) => self.status = map_run_not_saved(id),
            Some(id) => self.save_run_as(id),
            None if !self.history.is_empty() => {
                self.status = "No run on screen to save. Export lists this session's runs.".into();
            }
            None => {}
        }
    }

    /// The app's keyboard shortcuts: Cmd+S (Ctrl+S) saves the run on screen.
    fn shortcuts(&mut self, ctx: &egui::Context) {
        let save = egui::KeyboardShortcut::new(egui::Modifiers::COMMAND, egui::Key::S);
        if ctx.input_mut(|i| i.consume_shortcut(&save)) {
            self.save_run();
        }
    }

    /// Open the window over the view `which` names, closing the other (both stand under the
    /// toolbar at the view's upper left), or close it if it is open.
    fn open_view_window(&mut self, which: ViewWindow) {
        let open = match which {
            ViewWindow::Options => !self.view_options,
            ViewWindow::Camera => !self.camera_dialog,
        };
        self.view_options = open && which == ViewWindow::Options;
        self.camera_dialog = open && which == ViewWindow::Camera;
    }

    /// The app's settings, in a window over the middle: the CPU cores relaxes draw on.
    fn settings_window(&mut self, ctx: &egui::Context) {
        let mut open = self.settings_open;
        egui::Window::new("Settings")
            .id(egui::Id::new(SETTINGS_ID))
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO)
            .show(ctx, |ui| {
                ui.set_width(SETTINGS_W);
                let dim = theme::of(ui).text_dim;
                ui.label(RichText::new("Performance").strong());
                let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
                // The default: the environment's count when it sets one, else half the cores.
                let env = std::env::var(rnatwine_core::solve::pool::THREADS_ENV)
                    .ok()
                    .and_then(|v| v.trim().parse::<usize>().ok())
                    .filter(|&v| v > 0);
                let default = rnatwine_core::solve::pool::thread_budget(cores, env);
                let mut n = self.prefs.cpu_cores.unwrap_or(default).clamp(1, cores);
                let slider =
                    egui::Slider::new(&mut n, 1..=cores).text(format!("of {cores} CPU cores"));
                if ui.add(slider).changed() {
                    self.set_cpu_cores(Some(n));
                }
                let from = if env.is_some() {
                    format!("{} sets {default}", rnatwine_core::solve::pool::THREADS_ENV)
                } else {
                    format!("half of them, {default}")
                };
                ui.label(
                    RichText::new(format!(
                        "Default: {from}. More lets the searches that relax several starts or \
                         conformers side by side run more at once; fewer leaves the computer \
                         free for other work. Results are the same for any count; only the time \
                         changes. A relax running takes it up at its next stage."
                    ))
                    .small()
                    .color(dim),
                );
                let custom = self.prefs.cpu_cores.is_some();
                if ui.add_enabled(custom, egui::Button::new("Use the default")).clicked() {
                    self.set_cpu_cores(None);
                }
            });
        self.settings_open = open;
    }

    /// Set the CPU cores relaxes draw on (`None`: the default), for this session and the next.
    fn set_cpu_cores(&mut self, n: Option<usize>) {
        self.prefs.cpu_cores = n;
        rnatwine_core::solve::pool::set_thread_cap(n.unwrap_or(0));
        self.prefs.save();
    }

    /// Frame the whole design.
    fn reset_view(&mut self) {
        if let Some(l) = &self.loaded {
            self.camera = Camera::framing(&l.scene.bounds, 42_f32.to_radians());
        }
    }

    /// The camera: the framing, views along the structure's axes, the turntable and the
    /// lighting ([`crate::lamp`]), in a window where View options stands, which it replaces
    /// ([`Self::open_view_window`]). It scrolls, as View options does, in a short view.
    fn camera_window(&mut self, ctx: &egui::Context) {
        let mut open = self.camera_dialog;
        let top = self.view_corner(egui::Align2::LEFT_TOP, VIEW_OPTIONS_AT, ctx).y;
        let bottom = self.view_corner(egui::Align2::LEFT_BOTTOM, egui::Vec2::ZERO, ctx).y;
        let room = (bottom - top - VIEW_WINDOW_CHROME_PT).max(200.0);
        egui::Window::new("Camera")
            .id(egui::Id::new(CAMERA_ID))
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .pivot(egui::Align2::LEFT_TOP)
            .fixed_pos(self.view_corner(egui::Align2::LEFT_TOP, VIEW_OPTIONS_AT, ctx))
            .show(ctx, |ui| {
                ui.set_width(CAMERA_W);
                let dim = theme::of(ui).text_dim;
                // Without a minimum height the area stays small in a window that sizes itself.
                let area = egui::ScrollArea::vertical().max_height(room).min_scrolled_height(room);
                area.show(ui, |ui| {
                    ui.add_enabled_ui(self.loaded.is_some(), |ui| {
                        if ui
                            .add_sized([CAMERA_W, 0.0], egui::Button::new("Reset view"))
                            .on_hover_text("Frame the whole design.")
                            .clicked()
                        {
                            self.reset_view();
                        }
                        ui.add_space(4.0);
                        ui.label(RichText::new("Look").small().color(dim));
                        ui.horizontal_wrapped(|ui| {
                            for (p, label, tip) in [
                                (ViewPreset::Canonical, "Front", "The structure's front, upright."),
                                (
                                    ViewPreset::DownLong,
                                    "Long axis",
                                    "Down the structure's long axis.",
                                ),
                                (
                                    ViewPreset::DownSecond,
                                    "Second axis",
                                    "Down the structure's second axis.",
                                ),
                                (
                                    ViewPreset::RollQuarter,
                                    "Quarter roll",
                                    "Roll the view a quarter turn.",
                                ),
                            ] {
                                if ui.button(label).on_hover_text(tip).clicked() {
                                    self.camera.view_preset(p);
                                }
                            }
                        });
                        ui.separator();
                        ui.checkbox(&mut self.turntable, "Turntable")
                            .on_hover_text("Turn the view slowly about the vertical.");
                        ui.add_enabled(
                            self.turntable,
                            egui::Slider::new(&mut self.turntable_dps, TURNTABLE_RANGE)
                                .fixed_decimals(0)
                                .suffix(" °/s")
                                .text("speed"),
                        );
                        // The lighting, for the session only: the direction is shared, the knobs
                        // set the ground in use.
                        ui.separator();
                        ui.label(RichText::new("Lighting").small().color(dim));
                        if crate::lamp::panel(ui, &mut self.view_light, CAMERA_W).changed() {
                            ui.ctx().request_repaint();
                        }
                    });
                });
            });
        self.camera_dialog = open;
    }

    /// The rest of the view's options, in a window over the view.
    fn view_options_window(&mut self, ctx: &egui::Context) {
        let mut open = self.view_options;
        // Its scrolled part ends above the view's bottom edge, so the window never outgrows the
        // view and is never pushed up over the toolbar.
        let top = self.view_corner(egui::Align2::LEFT_TOP, VIEW_OPTIONS_AT, ctx).y;
        let bottom = self.view_corner(egui::Align2::LEFT_BOTTOM, egui::Vec2::ZERO, ctx).y;
        let room = (bottom - top - VIEW_WINDOW_CHROME_PT).max(200.0);
        egui::Window::new("View options")
            .id(egui::Id::new(VIEW_OPTIONS_ID))
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            // Over the view's upper left, under the toolbar, never over the rail.
            .pivot(egui::Align2::LEFT_TOP)
            .fixed_pos(self.view_corner(egui::Align2::LEFT_TOP, VIEW_OPTIONS_AT, ctx))
            .show(ctx, |ui| {
                ui.set_width(300.0);
                egui::ScrollArea::vertical()
                    .max_height(room)
                    .min_scrolled_height(room.min(560.0))
                    .show(ui, |ui| self.view_panel(ui));
            });
        self.view_options = open;
    }

    /// What RNAtwine is, its model in brief and its credits ([`crate::about`]); below them,
    /// only when a setup or config that was loaded changes the parameters, which ones.
    fn about_window(&mut self, ctx: &egui::Context) {
        let mut open = self.about;
        let about = egui::Window::new("About RNAtwine")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO);
        // As tall as its text where the window allows, and scrolled where it does not.
        let room = (ctx.content_rect().height() - 150.0).max(200.0);
        about.show(ctx, |ui| {
            ui.set_width(crate::about::WIDTH);
            egui::ScrollArea::vertical()
                .max_height(room)
                .min_scrolled_height(room.min(700.0))
                .show(ui, |ui| self.about_panel(ui));
        });
        self.about = open;
    }

    fn about_panel(&mut self, ui: &mut egui::Ui) {
        crate::about::show(ui, self.art.as_ref());
        let diff = knobs::diff_from_adopted(&self.flags);
        if diff.is_empty() && self.flag_error.is_none() {
            return;
        }
        ui.add_space(6.0);
        ui.separator();
        ui.label(RichText::new("Parameters of this setup").strong());
        if let Some(e) = &self.flag_error {
            ui.colored_label(theme::alert(ui), format!("The loaded settings are not valid: {e}"));
        }
        if !diff.is_empty() {
            ui.label(
                RichText::new(format!(
                    "The loaded setup changes {} of the standard parameters:",
                    diff.len()
                ))
                .color(theme::warn(ui)),
            );
            egui::Grid::new("diff").striped(true).num_columns(3).show(ui, |ui| {
                for d in &diff {
                    ui.label(RichText::new(d.name).monospace());
                    ui.label(RichText::new(d.adopted.to_string()).monospace());
                    ui.label(RichText::new(format!("-> {}", d.current)).monospace().strong());
                    ui.end_row();
                }
            });
        }
        if ui.button("Back to the standard parameters").clicked() {
            self.flags = Flags::adopted();
            self.flag_error = None;
            self.status = "standard parameters restored".into();
        }
    }

    /// A close request with unsaved runs is held back once, and the dialog asks.
    fn leave_guard(&mut self, ctx: &egui::Context) {
        if ctx.input(|i| i.viewport().close_requested())
            && self.unsaved() > 0
            && !self.leave_confirmed
        {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.leaving = true;
        }
    }

    /// "N runs are not saved": go and save them, quit anyway, or stay.
    fn leave_dialog(&mut self, ctx: &egui::Context) {
        if !self.leaving {
            return;
        }
        let unsaved: Vec<String> = self
            .history
            .entries()
            .iter()
            .filter(|e| !self.saved_runs.contains(&e.id))
            .map(history::Entry::label)
            .collect();
        egui::Window::new("Quit RNAtwine?")
            .collapsible(false)
            .resizable(false)
            .anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO)
            .show(ctx, |ui| {
                ui.label(format!("{} run(s) are not saved:", unsaved.len()));
                for l in &unsaved {
                    ui.label(RichText::new(format!("  {l}")).small());
                }
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if ui.button("Go to Export").clicked() {
                        (self.leaving, self.step) = (false, Step::Export);
                    }
                    let quit = egui::Button::new(
                        RichText::new("Quit without saving").color(theme::of(ui).on_accent),
                    )
                    .fill(theme::of(ui).alert_fill);
                    if ui.add(quit).clicked() {
                        self.leave_confirmed = true;
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                    if ui.button("Cancel").clicked() {
                        self.leaving = false;
                    }
                });
            });
    }

    /// The KL table. Never a bare boolean — see the module docs.
    fn kl_panel(ui: &mut egui::Ui, scene: &Scene) {
        let stats = scene.kl_stats();
        ui.label(
            RichText::new(format!(
                "{}/{} formed",
                scene.report_summary.kl_formed.0, scene.report_summary.kl_formed.1
            ))
            .strong(),
        );
        for (mode, n, gap, twist) in &stats.by_mode {
            ui.label(
                RichText::new(format!(
                    "  {n} x {}{}",
                    mode.label(),
                    if *mode == FailureMode::LeftOpen {
                        "  (not asked to close)".to_string()
                    } else {
                        format!("  (mean gap {gap:.3} \u{c5}, twist error {twist:.3}°)")
                    }
                ))
                .color(match mode {
                    FailureMode::LeftOpen => theme::of(ui).text_dim,
                    FailureMode::Formed => theme::good(ui),
                    FailureMode::MisRegistered => theme::warn(ui),
                    FailureMode::Travelled => theme::alert(ui),
                    FailureMode::GapOpen => theme::alert(ui),
                }),
            );
        }

        ui.separator();
        egui::ScrollArea::vertical().max_height(220.0).show(ui, |ui| {
            egui::Grid::new("kl_grid").striped(true).show(ui, |ui| {
                ui.label(RichText::new("KL").strong());
                ui.label(RichText::new("gap (\u{c5})").strong());
                ui.label(RichText::new("twist error (°)").strong());
                ui.label(RichText::new("outcome").strong());
                ui.end_row();
                for u in &scene.kl_units {
                    ui.label(&u.key);
                    let m = u.failure_mode();
                    let number = |x: f64| {
                        if x.is_finite() {
                            format!("{x:.3}")
                        } else {
                            "—".to_string()
                        }
                    };
                    ui.label(number(u.gap_ang));
                    ui.label(number(u.twist_error_deg));
                    ui.label(RichText::new(m.label()).color(match m {
                        FailureMode::LeftOpen => theme::of(ui).text_dim,
                        FailureMode::Formed => theme::good(ui),
                        FailureMode::MisRegistered => theme::warn(ui),
                        FailureMode::Travelled => theme::alert(ui),
                        FailureMode::GapOpen => theme::alert(ui),
                    }));
                    ui.end_row();
                }
            });
        });

        if !scene.bkl_units.is_empty() {
            ui.separator();
            ui.label(
                RichText::new(format!(
                    "{} branched kissing loop(s) found in the structure, not declared",
                    scene.bkl_units.len()
                ))
                .color(theme::alert(ui))
                .strong(),
            );
            ui.label(
                RichText::new("They are held as ordinary base pairs and are not scored as loops.")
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
            let converged = matches!(r.termination.as_str(), "converged" | "converged_newton");
            let warn = !converged || r.stalled;
            ui.label(RichText::new(&r.termination_label).color(if warn {
                theme::alert(ui)
            } else {
                theme::good(ui)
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
                ui.label("KL without a partner");
                let partnered = r.kl_unpaired_partner_in_structure;
                let text = if partnered > 0 {
                    format!("{} ({partnered} paired in the dot-bracket)", r.kl_unpaired)
                } else {
                    r.kl_unpaired.to_string()
                };
                ui.label(RichText::new(text).color(if partnered > 0 {
                    theme::alert(ui)
                } else {
                    theme::good(ui)
                }));
                ui.end_row();
            }
            ui.label("stacks disturbed");
            ui.label(format!("{}/{}", r.stacks.0, r.stacks.1));
            ui.end_row();
            ui.label("winding defects");
            ui.label(
                RichText::new(r.winding_defects.to_string()).color(if r.winding_defects > 0 {
                    theme::alert(ui)
                } else {
                    theme::good(ui)
                }),
            );
            ui.end_row();
            ui.label(rnatwine_core::analysis::report::HARD_CLASHES_METRIC);
            ui.label(RichText::new(r.n_clashes.to_string()).color(if r.n_clashes > 0 {
                theme::alert(ui)
            } else {
                theme::good(ui)
            }));
            ui.end_row();
            ui.label(format!(
                "close contacts ({:.2}-0.60)",
                rnatwine_core::analysis::report::CLASH_HARD_NM
            ));
            ui.label(r.n_contacts_soft.to_string());
            ui.end_row();
        });
        if !matches!(r.termination.as_str(), "converged" | "converged_newton") {
            ui.label(
                RichText::new("The relax ended before it converged.")
                    .color(theme::alert(ui))
                    .small(),
            );
        } else if r.stalled {
            ui.label(
                RichText::new(
                    "The energy stopped falling with the gradient above its stop: check the \
                     clashes and the kissing loops.",
                )
                .color(theme::alert(ui))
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
        if self.art.is_none() {
            self.art = Some(crate::twine_ui::Art::load(root.ctx()));
        }
        self.capture_frame(root.ctx());
        self.poll_solve();
        self.poll_runs();
        self.track_gauge();
        self.poll_atomistic();
        self.poll_drawing();
        self.poll_blocks();
        self.follow_drawing(root.ctx());
        self.shortcuts(root.ctx());
        self.poll_adjust();
        self.poll_flex();
        self.poll_reference();
        self.poll_map_relax();
        self.poll_json_open(root.ctx());
        self.breathe(root.ctx());
        self.turn(root.ctx());
        self.glide(root.ctx());
        self.adjust_track_view(root.ctx());
        self.nt_keys(root.ctx());
        // The model is drawn for the ground it sits on, so a theme switch redraws it.
        if theme::model_on_ground(&mut self.view, theme::of(root)) {
            self.draw_state.mark_dirty();
        }
        let act = self.import_ui.as_mut().and_then(|d| d.show(root.ctx()));
        if self.import_ui.as_ref().is_some_and(|d| !d.open) {
            self.import_ui = None;
        }
        if let Some(crate::import_ui::Action::Open(p)) = act {
            self.adopt(&p);
        }
        if self.job.is_some()
            || self.atomistic_job.is_some()
            || self.drawing.is_some()
            || self.flex_job.is_some()
            || self.reference_open.is_some()
            || self.exp_ref.as_ref().is_some_and(|c| c.job.is_some())
            || self.adjust.busy()
            || self.runs.busy()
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

        self.leave_guard(root.ctx());
        self.rail(root);
        self.status_bar(root);
        self.side_panel(root);
        self.about_window(root.ctx());
        self.view_options_window(root.ctx());
        self.camera_window(root.ctx());
        self.settings_window(root.ctx());
        self.leave_dialog(root.ctx());

        let ground = egui::Frame::NONE.fill(theme::of(root).window);
        egui::containers::CentralPanel::default().frame(ground).show(root, |ui| {
            self.view_toolbar(ui);
            let (rect, response) =
                ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
            self.view_rect = rect;
            if self.loaded.is_none() {
                if self.drawing.is_some() {
                    ui.painter_at(rect).text(
                        rect.center(),
                        egui::Align2::CENTER_CENTER,
                        "Building the drawing...",
                        egui::FontId::proportional(16.0),
                        theme::of(ui).text_dim,
                    );
                }
                return;
            }

            // Camera interaction. Left-drag orbits, right-drag or shift-drag
            // pans, scroll zooms — matches the 3Dmol.js convention.
            let d = response.drag_delta();
            if response.dragged() {
                // A drag takes the view back from the card's Center.
                self.glide_to = None;
            }
            if response.dragged_by(egui::PointerButton::Primary) && !ui.input(|i| i.modifiers.shift)
            {
                self.camera.orbit(d.x * 0.008, d.y * 0.008);
            } else if response.dragged() {
                self.pan_view(d, rect);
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

            // Picking on the CPU, against what is drawn: the front bead or bond, the twine's
            // own thickness, the front atom or stick (`nt_card::pick_at`). Far cheaper than
            // the GPU round-trip an ID-buffer readback would need.
            // A click on a loop handle pins that loop (in Edit, selects it); anywhere else it
            // picks a nucleotide.
            let on_handle = response
                .interact_pointer_pos()
                .filter(|_| response.clicked())
                .and_then(|pos| handles::under(&self.handle_spots, pos))
                .map(|k| (self.handle_spots[k].0.clone(), self.handle_nts.get(k).copied()));
            if let Some((key, nt)) = &on_handle {
                self.click_handle(key, *nt);
            } else if response.clicked() {
                if let Some(pos) = response.interact_pointer_pos() {
                    let hit = self.pick_at(pos, rect);
                    self.select_nt(hit.map(|h| h.0), hit.and_then(|h| h.1));
                }
            }
            self.track_hover(ui, &response, rect);

            // A click may have changed the selection since the hoisted rebuild ran
            // this frame, so honour it here rather than delaying the highlight.
            self.rebuild_if_needed();
            // A handle on the upload debt, not a consumed boolean: the callback's `prepare`
            // settles it after `renderer.upload(...)` actually runs, so a skipped or
            // missing prepare leaves the debt owed for the next frame.
            let upload = self.draw_state.upload_debt();

            let Some(l) = &self.loaded else { return };
            // Lit for the ground it is drawn on, as Camera sets it (`theme::ViewLight`).
            let uniforms = self.view_light.apply(
                Uniforms::new(
                    &self.camera.view(),
                    &self.camera.projection(rect.aspect_ratio(), l.scene.bounds.radius()),
                    rect.width(),
                    rect.height(),
                ),
                ui.visuals().dark_mode,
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
            (self.handle_spots, self.handle_nts) = self.paint_loop_keys(ui, rect);
            self.paint_view_label(ui, rect);
            self.paint_focus(ui, rect);
            self.nt_card(ui, rect);
        });
    }

    /// Under a capture script the user's input is dropped and the script's pointer put in.
    fn raw_input_hook(&mut self, _ctx: &egui::Context, raw: &mut egui::RawInput) {
        if let Some(c) = self.capture.as_mut() {
            c.input(raw);
        }
    }
}

/// The relaxed / pre-relax choice for the full-atom view and the export. True when it moved.
/// A drawing being built on a worker thread ([`RnatwineApp::show_drawing`]).
struct DrawingJob {
    /// The design it is for; a result for a design no longer open is dropped.
    name: String,
    /// Frame the camera on it (a design just opened) or keep the view (a rebuild).
    frame_camera: bool,
    /// A rebuild of the drawing on screen, which stays if the build fails.
    reset: bool,
    /// The settings it was built under, for the line over the view.
    settings: String,
    /// The flags and loop roles it was built under ([`App::drawing_sig`]).
    drawn: String,
    rx: std::sync::mpsc::Receiver<Result<(Loaded, f64), String>>,
}

/// The word for a geometry in a status line or a button.
fn geometry_word(g: session::Geometry) -> &'static str {
    match g {
        session::Geometry::Built => "initial",
        session::Geometry::Relaxed => "relaxed",
    }
}

/// The thermal motion's knob across, with its printed scale, points.
const KNOB_PT: f32 = 150.0;

/// What the thermal motion's knob says on hover, at amount `gain`.
fn knob_hint(gain: f64) -> String {
    format!(
        "Mode amplitude {:.0}% of sqrt(kT/\u{3bb}) at 310 K. Drag or scroll; double-click: {:.0}%.",
        100.0 * gain,
        100.0 * rnatwine_run::breathe::Breath::default().gain
    )
}

/// A file's name, for a label.
/// Why a run relaxed into a map is not saved to a run file, and what writes it instead.
fn map_run_not_saved(id: usize) -> String {
    format!(
        "Run #{id} is not saved: a run file does not store the relax into a map. Export > \
         Structures writes its fitted .dat and PDB, in the map's frame."
    )
}

fn file_label(p: &std::path::Path) -> String {
    p.file_name().map_or_else(|| p.display().to_string(), |n| n.to_string_lossy().into_owned())
}
