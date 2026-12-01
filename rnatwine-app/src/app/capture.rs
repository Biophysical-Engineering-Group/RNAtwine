//! Capture mode: `RNAtwine --capture <script.toml> <out dir>` opens the app's own window at the
//! script's size and scale, puts each shot's state on screen ([`script`]), waits until nothing
//! is computing and the drawing has reached the GPU, and writes the window as the GPU drew it
//! (`ViewportCommand::Screenshot`) to `<out>/<name>.png`, with `manifest.json` and `capture.log`.
//! The CPU harness drives the same runner ([`super::shots::script`]) and pictures the frame with
//! its raster instead. The user's input is dropped while it runs; Esc stops it.
//!
//! Long-form notes: docs/app.md

pub mod script;

use std::collections::VecDeque;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use anyhow::{bail, Context, Result};
use rnatwine_run::shown::Shown;

use super::{AtomisticIntent, InspectPage, Representation, RnatwineApp, Step};
use crate::assemble::{AssembleMode, StartChoice};
pub use script::Script;
use script::{Apply, Design, Handle, MapRelaxSpec, Page, Panel, Select, Shot, Theme, View};

/// Frames in a row with nothing computing before a state counts as settled.
const QUIET_FRAMES: u32 = 3;
/// The least time from the last change to the picture, for egui's fades and the view's redraw.
const QUIET_BEFORE_PICTURE: Duration = Duration::from_millis(500);
/// Frames to wait for the GPU's picture before the shot is given up.
const SHOOT_FRAMES: u32 = 240;
/// Frames to wait for the window to take the script's size.
const SIZE_FRAMES: u32 = 180;

/// The capture asked for on the command line, `--capture <script.toml> <out dir>`, or `None`.
///
/// # Errors
/// When `--capture` lacks its two arguments or the script is not valid.
pub fn from_args(args: &[String]) -> Result<Option<(Script, PathBuf)>> {
    let Some(k) = args.iter().position(|a| a == "--capture") else { return Ok(None) };
    let (Some(script), Some(out)) = (args.get(k + 1), args.get(k + 2)) else {
        bail!("usage: RNAtwine --capture <script.toml> <out dir>");
    };
    Ok(Some((Script::load(Path::new(script))?, PathBuf::from(out))))
}

/// What the session was opened with: a shot naming the same keeps it, one naming other state
/// opens afresh, so each shot's picture depends on its own keys only.
#[derive(Debug, Clone, PartialEq)]
struct Held {
    design: Option<Design>,
    setup: Option<String>,
    run: Option<PathBuf>,
    relaxed: bool,
}

impl Held {
    fn of(s: &Shot) -> Self {
        Self {
            design: s.design.clone(),
            setup: s.setup.clone(),
            run: s.run.clone(),
            relaxed: s.relax && s.relax_capture_s.is_none(),
        }
    }
}

/// One change to the app; the next is made once the app has settled after it.
#[derive(Debug, Clone)]
enum Act {
    /// The theme, and what the shot before left: a relax still running is stopped, an editing
    /// session ended, the pointer taken away.
    Clear,
    /// Everything closed, the parameters back at the adopted set.
    Fresh,
    Open(Design),
    Setup(String),
    Run(PathBuf),
    Relax,
    Reference(PathBuf),
    /// Relax into map, with the reference map, the form set so.
    MapRelax(MapRelaxSpec),
    /// The map run's fitted structures written into this folder.
    MapExport(PathBuf),
    /// The step, page, drawing, colours and windows.
    Page,
    Edit,
    /// The full-atom structure built; drawn when the shot's view is full atom.
    Atoms,
    /// The run on screen as a block of From runs, this many times.
    Blocks(usize),
    Apply(Apply),
    /// The side panel scrolled down this many points.
    Scroll(f32),
    /// Relax pressed once, a refusal being the picture.
    PressRelax,
    /// The camera and the lighting.
    Camera,
    Select(Select),
    Handle(Handle),
    OpenFile(PathBuf),
    Wait(f64),
    /// Start a relax, to be pictured this many seconds in.
    RelaxLive(f64),
}

impl Act {
    /// What it does, for the log.
    fn word(&self) -> String {
        let file = |p: &Path| super::file_label(p);
        match self {
            Self::Clear => "clear".into(),
            Self::Fresh => "close all".into(),
            Self::Open(d) => format!("open {}", d.name()),
            Self::Setup(n) => format!("setup {n}"),
            Self::Run(p) => format!("open {}", file(p)),
            Self::Relax => "relax".into(),
            Self::Reference(p) => format!("compare with {}", file(p)),
            Self::MapRelax(_) => "relax into the map".into(),
            Self::MapExport(p) => format!("write the fitted structures into {}", p.display()),
            Self::Page => "page".into(),
            Self::Edit => "start editing".into(),
            Self::Atoms => "full atoms".into(),
            Self::Blocks(n) => format!("{n} block(s)"),
            Self::Apply(a) => format!("edit {a:?}"),
            Self::Scroll(n) => format!("scroll {n} pt"),
            Self::PressRelax => "press Relax".into(),
            Self::Camera => "camera".into(),
            Self::Select(_) => "select".into(),
            Self::Handle(_) => "loop handle".into(),
            Self::OpenFile(p) => format!("open {}", file(p)),
            Self::Wait(s) => format!("wait {s} s"),
            Self::RelaxLive(s) => format!("relax, pictured {s} s in"),
        }
    }
}

enum Phase {
    /// The window taking the script's size (GPU only), then the library scanned; `asked` once
    /// the size has been asked for.
    Begin {
        frames: u32,
        asked: bool,
    },
    /// The next shot to start.
    Next,
    /// The shot's changes being made, each once the one before has settled.
    Acts,
    /// A fixed wait: a shot's `wait_s`, or a relax's first seconds.
    Wait(Instant),
    /// The picture asked of the GPU this many frames ago.
    Shoot {
        frames: u32,
    },
    Done,
}

/// One picture taken, as the manifest records it.
struct Entry {
    name: String,
    file: String,
    section: String,
    caption: String,
    design: String,
    theme: Theme,
    pixels: [u32; 2],
    /// The 3D view within the picture: left, top, width, height, pixels.
    view: [u32; 4],
    seconds: f64,
    problems: Vec<String>,
}

/// How a script went: shots pictured, and those with a problem.
#[derive(Debug, Clone, Default)]
pub struct Summary {
    pub shots: usize,
    /// Each shot with a problem, and what it was.
    pub failed: Vec<(String, Vec<String>)>,
    pub seconds: f64,
}

/// A script being run: in the app, called once a frame from its `ui`.
pub struct Runner {
    script: Script,
    out: PathBuf,
    /// Pictures come from the GPU; else the harness paints the frame ([`Self::take_paint`]).
    gpu: bool,
    /// The harness writes pictures (else it checks the states only).
    pictures: bool,
    /// Run for the render mode ([`super::render_mode`]): the pictures and the manifest are the
    /// render's, and the window's layout is not checked.
    still: bool,
    /// The shot being taken, by index: also the tag on its GPU picture.
    at: usize,
    phase: Phase,
    /// The shot's changes not made yet.
    acts: VecDeque<Act>,
    /// What the session was opened with; `None` after a shot that changed it (an edit, a
    /// relax pictured under way), so the next opens afresh.
    held: Option<Held>,
    /// The reference read for the session, so a shot naming it again does not reread it.
    reference: Option<PathBuf>,
    /// The relax into the reference map made in the session, so a shot naming it again keeps
    /// its run.
    map_relaxed: Option<MapRelaxSpec>,
    /// Frames in a row with nothing computing ([`Self::settled`]).
    quiet: u32,
    /// The shot ran past its `timeout_s`: the rest of its changes do not wait.
    gave_up: bool,
    /// The shot pictures a relax under way.
    live: bool,
    /// The change last made and when, for the log.
    last: Option<(String, Instant)>,
    /// When the last change was made: the picture waits [`QUIET_BEFORE_PICTURE`] after it.
    since: Instant,
    shot_t0: Instant,
    started: Instant,
    /// The shot's problems so far, moved into its entry when it is pictured.
    problems: Vec<String>,
    entries: Vec<Entry>,
    log: Option<std::fs::File>,
    /// The pointer the shot puts on screen, and whether one was there last frame.
    pointer: Option<egui::Pos2>,
    pointer_was: bool,
    /// A scroll of the side panel for the next frame: where, and how far (points).
    scroll: Option<(egui::Pos2, f32)>,
    /// The harness's picture of this frame, to be painted once it has run.
    paint: Option<PathBuf>,
    /// Why the run stops before its last shot (Esc).
    stop: Option<String>,
    /// The window the shots were taken in: points and pixels per point.
    actual: Option<([f32; 2], f32)>,
    /// The design library scanned, rescanned when a shot opens afresh.
    library: Option<PathBuf>,
}

impl Runner {
    /// A runner for `script`, writing into `out`; `gpu` for the app's window, else the harness.
    ///
    /// # Errors
    /// When `out` or its log cannot be made.
    pub fn new(script: Script, out: &Path, gpu: bool) -> Result<Self> {
        let mut r = Self::open(script, out, gpu, Some("capture.log"), false)?;
        let (w, n) = (r.script.window, r.script.shots.len());
        r.say(&format!(
            "{}: {n} shot(s), window {} x {} points at {} pixels per point, into {}{}",
            r.script.path.display(),
            w.width,
            w.height,
            w.ppp,
            out.display(),
            if gpu { "" } else { " (CPU raster)" }
        ));
        Ok(r)
    }

    /// A runner for the render mode: each state put on the headless app as the harness puts
    /// it, the picture left to the render ([`Self::take_paint`]), which writes the manifest.
    /// The log is `<out>/<log>`, or the terminal alone for `None`.
    ///
    /// # Errors
    /// When `out` or its log cannot be made.
    pub(in crate::app) fn for_render(
        script: Script,
        out: &Path,
        log: Option<&str>,
    ) -> Result<Self> {
        Self::open(script, out, false, log, true)
    }

    fn open(script: Script, out: &Path, gpu: bool, log: Option<&str>, still: bool) -> Result<Self> {
        std::fs::create_dir_all(out).with_context(|| format!("making {}", out.display()))?;
        let log = match log {
            Some(name) => Some(std::fs::File::create(out.join(name)).context(name.to_string())?),
            None => None,
        };
        let now = Instant::now();
        Ok(Self {
            script,
            out: out.to_path_buf(),
            gpu,
            pictures: true,
            still,
            at: 0,
            phase: Phase::Begin { frames: 0, asked: false },
            acts: VecDeque::new(),
            held: None,
            reference: None,
            map_relaxed: None,
            quiet: 0,
            gave_up: false,
            live: false,
            last: None,
            since: now,
            shot_t0: now,
            started: now,
            problems: Vec::new(),
            entries: Vec::new(),
            log,
            pointer: None,
            pointer_was: false,
            scroll: None,
            paint: None,
            stop: None,
            actual: None,
            library: None,
        })
    }

    /// In the harness: check the states without writing pictures.
    #[must_use]
    pub fn without_pictures(mut self) -> Self {
        self.pictures = false;
        self
    }

    /// The window the script asks for, points.
    #[must_use]
    pub fn window_points(&self) -> [f32; 2] {
        [self.script.window.width, self.script.window.height]
    }

    /// In the harness: where to write the picture of the frame just run, once.
    pub fn take_paint(&mut self) -> Option<PathBuf> {
        self.paint.take()
    }

    /// Whether every shot has been taken, or the run stopped.
    #[must_use]
    pub fn finished(&self) -> bool {
        matches!(self.phase, Phase::Done)
    }

    #[must_use]
    pub fn summary(&self) -> Summary {
        let failed = self.entries.iter().filter(|e| !e.problems.is_empty());
        Summary {
            shots: self.entries.len(),
            failed: failed.map(|e| (e.name.clone(), e.problems.clone())).collect(),
            seconds: self.started.elapsed().as_secs_f64(),
        }
    }

    /// Write `line` to the terminal and the log, after the time since the start.
    pub(in crate::app) fn say(&mut self, line: &str) {
        let t = self.started.elapsed().as_secs();
        let line = format!("[{:02}:{:02}] {line}", t / 60, t % 60);
        eprintln!("{line}");
        if let Some(f) = self.log.as_mut() {
            let _ = writeln!(f, "{line}");
        }
    }

    /// The shot last pictured: its name and its problems.
    pub(in crate::app) fn last_entry(&self) -> Option<(&str, &[String])> {
        self.entries.last().map(|e| (e.name.as_str(), e.problems.as_slice()))
    }

    fn problem(&mut self, p: String) {
        self.say(&format!("  PROBLEM: {p}"));
        self.problems.push(p);
    }

    fn shot(&self) -> &Shot {
        &self.script.shots[self.at]
    }

    /// The frame's input: the user's is dropped (Esc stops the run), the shot's pointer put in.
    pub(super) fn input(&mut self, raw: &mut egui::RawInput) {
        let esc = |e: &egui::Event| {
            matches!(e, egui::Event::Key { key: egui::Key::Escape, pressed: true, .. })
        };
        if raw.events.iter().any(esc) && self.stop.is_none() {
            self.stop = Some("stopped: Esc pressed".into());
        }
        // Only the GPU's pictures pass: a pointer or a key from the user could change the state
        // between its check and its picture.
        raw.events.retain(|e| matches!(e, egui::Event::Screenshot { .. }));
        raw.hovered_files.clear();
        raw.dropped_files.clear();
        // egui keeps a pointer until told it has gone: PointerGone once, when the shot's goes.
        if let Some((at, by)) = self.scroll.take() {
            raw.events.push(egui::Event::PointerMoved(at));
            raw.events.push(egui::Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: egui::vec2(0.0, -by),
                phase: egui::TouchPhase::Move,
                modifiers: egui::Modifiers::default(),
            });
            self.pointer_was = true;
            return;
        }
        match self.pointer {
            Some(p) => {
                raw.events.push(egui::Event::PointerMoved(p));
                self.pointer_was = true;
            }
            None if self.pointer_was => {
                raw.events.push(egui::Event::PointerGone);
                self.pointer_was = false;
            }
            None => {}
        }
    }

    /// One frame: take a picture the GPU sent back, or move the script on.
    fn frame(&mut self, app: &mut RnatwineApp, ctx: &egui::Context) {
        // A picture asked for in frame N is of frame N + 1 (eframe takes the command after N's
        // paint) and comes back a frame or more later. It carries its shot's index, so a late
        // picture of an earlier shot is dropped.
        let back: Vec<(usize, std::sync::Arc<egui::ColorImage>)> = ctx.input(|i| {
            i.raw
                .events
                .iter()
                .filter_map(|e| match e {
                    egui::Event::Screenshot { user_data, image, .. } => {
                        let k = user_data.data.as_ref()?.downcast_ref::<usize>()?;
                        Some((*k, image.clone()))
                    }
                    _ => None,
                })
                .collect()
        });
        for (k, img) in back {
            if k == self.at && matches!(self.phase, Phase::Shoot { .. }) {
                self.save_gpu(app, &img);
            }
        }
        if let Some(why) = self.stop.take() {
            self.say(&why);
            self.finish(app, ctx);
        }
        match &mut self.phase {
            Phase::Done => return,
            Phase::Begin { frames, asked } => {
                *frames += 1;
                let (f, a) = (*frames, *asked);
                match self.begin(app, ctx, f, a) {
                    Some(true) => self.phase = Phase::Next,
                    Some(false) => self.phase = Phase::Begin { frames: f, asked: true },
                    None => {}
                }
            }
            Phase::Next => self.next_shot(app, ctx),
            Phase::Acts => self.acts(app, ctx),
            Phase::Wait(until) => {
                if Instant::now() >= *until {
                    // A relax pictured under way is not waited for: it is the picture.
                    if self.live {
                        self.shoot(app, ctx);
                    } else {
                        (self.phase, self.since, self.quiet) = (Phase::Acts, Instant::now(), 0);
                    }
                }
            }
            Phase::Shoot { frames } => {
                *frames += 1;
                // None back: macOS stops eframe painting a hidden or minimised window.
                if *frames > SHOOT_FRAMES {
                    self.problem("the GPU sent no picture back".into());
                    self.record(app, [0, 0], String::new());
                    self.phase = Phase::Next;
                }
            }
        }
        // Frames keep coming while the script runs (egui otherwise draws only on input), more
        // slowly while a worker runs so the UI thread does not compete with it.
        if app.working() || matches!(self.phase, Phase::Wait(_)) {
            ctx.request_repaint_after(Duration::from_millis(60));
        } else {
            ctx.request_repaint();
        }
    }

    /// The window at the script's size (GPU), then the library scanned: `Some(true)` when
    /// done, `Some(false)` once the size has been asked for (`asked`), `None` meanwhile.
    fn begin(
        &mut self,
        app: &mut RnatwineApp,
        ctx: &egui::Context,
        frames: u32,
        asked: bool,
    ) -> Option<bool> {
        let w = self.script.window;
        if self.gpu {
            // The screen's own scale is known once the window is up.
            let native = match ctx.native_pixels_per_point() {
                Some(n) => n,
                None if frames < SIZE_FRAMES => return None,
                None => 1.0,
            };
            // Points are the script's whatever the screen's scale: egui is zoomed by the ratio,
            // and the window asked for in the screen's points.
            let zoom = w.ppp / native;
            if !asked {
                ctx.set_zoom_factor(zoom);
                let size = egui::vec2(w.width, w.height) * zoom;
                ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(size));
                return Some(false);
            }
            let got = ctx.content_rect().size();
            let fits = (got.x - w.width).abs() < 1.0 && (got.y - w.height).abs() < 1.0;
            if !fits && frames < SIZE_FRAMES {
                return None;
            }
            let ppp = ctx.pixels_per_point();
            self.actual = Some(([got.x, got.y], ppp));
            self.say(&format!(
                "window: {:.0} x {:.0} points at {ppp} pixels per point (screen {native})",
                got.x, got.y
            ));
            if !fits {
                self.say(&format!(
                    "  WARNING: asked for {} x {} points; the screen may be too small, and every \
                     picture is the size above",
                    w.width, w.height
                ));
            }
        } else {
            self.actual = Some(([w.width, w.height], w.ppp));
        }
        let lib = self.script.library.clone().or_else(crate::prefs::library);
        self.library = lib.filter(|l| l.is_dir());
        match &self.library {
            Some(l) => {
                app.scan_folder(l, false);
                let line = format!("library {}: {}", l.display(), app.status);
                self.say(&line);
            }
            None => self.say("no design library found: shots naming a design by name will fail"),
        }
        Some(true)
    }

    fn next_shot(&mut self, app: &mut RnatwineApp, ctx: &egui::Context) {
        if self.at >= self.script.shots.len() {
            self.finish(app, ctx);
            return;
        }
        let s = self.shot().clone();
        self.say(&format!("shot {}/{}: {}", self.at + 1, self.script.shots.len(), s.name));
        self.acts = self.plan(&s);
        (self.shot_t0, self.since) = (Instant::now(), Instant::now());
        (self.quiet, self.gave_up, self.live) = (0, false, false);
        self.problems.clear();
        self.phase = Phase::Acts;
    }

    /// The changes that put shot `s` on screen, in order.
    fn plan(&self, s: &Shot) -> VecDeque<Act> {
        // The order matters. The session opens before the page is set (opening moves the step
        // and frames the camera); the camera follows everything that reframes it; a selection
        // and a loop handle follow the camera, as both read where the last frame drew things;
        // a relax pictured under way comes last, as nothing after it waits.
        let mut a = VecDeque::from([Act::Clear]);
        let held = Held::of(s);
        let fresh = self.held.as_ref() != Some(&held);
        if fresh {
            a.push_back(Act::Fresh);
            a.extend(s.design.clone().map(Act::Open));
            a.extend(s.setup.clone().map(Act::Setup));
            a.extend(s.run.clone().map(Act::Run));
            if held.relaxed {
                a.push_back(Act::Relax);
            }
        }
        let mut new_reference = false;
        if let Some(r) = &s.reference {
            if fresh || self.reference.as_ref() != Some(r) {
                a.push_back(Act::Reference(r.clone()));
                new_reference = true;
            }
        }
        if let Some(m) = &s.map_relax {
            if fresh || new_reference || self.map_relaxed.as_ref() != Some(m) {
                a.push_back(Act::MapRelax(m.clone()));
            }
        }
        a.extend(s.map_export.clone().map(Act::MapExport));
        a.push_back(Act::Page);
        a.extend(s.blocks.map(Act::Blocks));
        if s.edit {
            a.push_back(Act::Edit);
        }
        if s.view == View::Atom || s.atoms {
            a.push_back(Act::Atoms);
        }
        a.push_back(Act::Camera);
        a.extend(s.select.map(Act::Select));
        a.extend(s.apply.map(Act::Apply));
        a.extend(s.handle.map(Act::Handle));
        a.extend(s.open.clone().map(Act::OpenFile));
        if s.scroll > 0.0 {
            a.push_back(Act::Scroll(s.scroll));
        }
        if s.press_relax {
            a.push_back(Act::PressRelax);
        }
        if s.wait_s > 0.0 {
            a.push_back(Act::Wait(s.wait_s));
        }
        a.extend(s.relax_capture_s.map(Act::RelaxLive));
        a
    }

    /// Whether the app has settled since the last change; counted once a frame.
    fn settled(&mut self, app: &RnatwineApp) -> bool {
        // On the GPU the drawing must also have been uploaded and drawn once.
        // Three quiet frames, not one: a result lands in a poll that can start the next job (a
        // drawing that lands lets a run's restore be adopted; coloring by flexibility starts
        // its computation), and a drawing waits half a second after its settings change.
        let drawing = self.gpu
            && app.loaded.is_some()
            && (app.draw_state.is_dirty() || app.draw_state.needs_upload());
        // A drawing waiting for its settings to stand is about to start (`redraw_at`); the
        // harness's own settle does not wait for it, so it is checked here.
        if app.working() || app.redraw_at.is_some() || drawing {
            self.quiet = 0;
        } else {
            self.quiet += 1;
        }
        self.gave_up || self.quiet >= QUIET_FRAMES
    }

    fn acts(&mut self, app: &mut RnatwineApp, ctx: &egui::Context) {
        // Clearing is what stops the work the shot before left running: it does not wait.
        let clear = matches!(self.acts.front(), Some(Act::Clear));
        if !clear && !self.settled(app) {
            let t = self.shot().timeout_s;
            // A shot that has waited `timeout_s` is pictured as it stands, with its problem.
            if self.shot_t0.elapsed().as_secs_f64() > t {
                self.problem(format!("still {} after {t:.0} s; going on", app.working_on()));
                self.gave_up = true;
            } else {
                return;
            }
        }
        if let Some((what, t0)) = self.last.take() {
            let t = t0.elapsed().as_secs_f64();
            if t >= 1.0 {
                self.say(&format!("  {what}: {t:.1} s"));
            }
        }
        match self.acts.pop_front() {
            None if self.since.elapsed() >= QUIET_BEFORE_PICTURE || self.gave_up => {
                self.shoot(app, ctx);
            }
            None => {}
            Some(Act::Wait(s)) => {
                self.phase = Phase::Wait(Instant::now() + Duration::from_secs_f64(s));
            }
            Some(Act::RelaxLive(s)) => {
                app.start_relax();
                if app.job.is_none() {
                    self.problem(format!("the relax did not start: {}", app.status));
                }
                self.live = true;
                self.phase = Phase::Wait(Instant::now() + Duration::from_secs_f64(s));
            }
            Some(act) => {
                self.last = Some((act.word(), Instant::now()));
                self.apply(&act, app, ctx);
                (self.since, self.quiet) = (Instant::now(), 0);
            }
        }
    }

    /// Make one change.
    fn apply(&mut self, act: &Act, app: &mut RnatwineApp, ctx: &egui::Context) {
        let s = self.shot().clone();
        match act {
            Act::Clear => {
                // The theme first, so the model is redrawn for its ground while the rest settles.
                ctx.set_theme(match s.theme {
                    Theme::Light => egui::ThemePreference::Light,
                    Theme::Dark => egui::ThemePreference::Dark,
                });
                if let Some(j) = &app.job {
                    j.cancel();
                }
                if !s.edit {
                    app.adjust.end();
                }
                (app.breathing, app.turntable, self.pointer) = (false, false, None);
                // The shot before's refusal or failure is not this shot's.
                app.load_error = None;
            }
            Act::Fresh => {
                // Back to what a launch shows: the runs, loop roles, assembly and parameters a
                // setup or run file set are all cleared, so no shot inherits them.
                app.adjust.end();
                app.forget_design("");
                app.flags = rnatwine_core::config::Flags::adopted();
                app.flag_error = None;
                (app.exp_ref, app.reference_open, self.reference) = (None, None, None);
                self.map_relaxed = None;
                (app.files, app.loaded, app.import_ui) = (None, None, None);
                app.load_error = None;
                app.step = Step::Open;
                // As the app starts: the library scanned, its line in the status bar.
                match &self.library {
                    Some(l) => app.scan_folder(l, false),
                    None => app.status = "no design loaded".into(),
                }
                app.draw_state.mark_dirty();
                self.held = Some(Held::of(&s));
            }
            Act::Open(d) => match d {
                Design::Library(name) => {
                    if app.scan.as_ref().and_then(|x| x.get(name)).is_none() {
                        self.problem(format!("no design named '{name}' in the library"));
                    } else {
                        app.adopt_from_browser(name);
                    }
                }
                Design::Dat(p) => app.adopt(p),
            },
            Act::Setup(name) => {
                let Some(f) = app.files.clone() else {
                    self.problem(format!("setup '{name}' needs a design open"));
                    return;
                };
                let list = rnatwine_run::setups::list_setups(&f);
                match list.iter().find(|x| &x.0 == name) {
                    Some((_, p)) => app.apply_start_choice(StartChoice::Load(p.clone())),
                    None => {
                        let names: Vec<&str> = list.iter().map(|x| x.0.as_str()).collect();
                        self.problem(format!(
                            "{} has no setup '{name}' (it has: {})",
                            f.name,
                            names.join(", ")
                        ));
                    }
                }
            }
            Act::Run(p) => {
                if p.is_file() {
                    app.open_path(p);
                } else {
                    self.problem(format!("no run file at {}", p.display()));
                }
            }
            Act::Relax => {
                app.start_relax();
                if app.job.is_none() {
                    self.problem(format!("the relax did not start: {}", app.status));
                }
            }
            Act::Reference(p) => {
                if p.is_file() {
                    app.read_reference(p.clone());
                    self.reference = Some(p.clone());
                    self.map_relaxed = None;
                } else {
                    self.problem(format!("no reference at {}", p.display()));
                }
            }
            Act::MapRelax(m) => {
                // A run relaxed into a map is not relaxed again: its source is.
                if let Some(src) = app.map_run_on_screen().map(|id| app.maps.runs[&id].source) {
                    app.show_run(src);
                }
                app.set_map_form(m);
                app.start_map_relax();
                if app.maps.job.is_none() {
                    self.problem(format!("the relax into the map did not start: {}", app.status));
                } else {
                    self.map_relaxed = Some(m.clone());
                }
            }
            Act::MapExport(dir) => match app.map_export_to(dir) {
                Ok((dat, pdb)) => {
                    let line = format!("  writing {} and {}", dat.display(), pdb.display());
                    self.say(&line);
                }
                Err(e) => self.problem(format!("no fitted structures written: {e}")),
            },
            Act::Page => self.page(&s, app),
            Act::Edit => {
                if !app.begin_editing() {
                    self.problem("an editing session needs a design open".into());
                }
                // Editing changes the session: the next shot opens afresh.
                self.held = None;
            }
            Act::Atoms => {
                if app.solved.is_none() {
                    self.problem("full atom needs a relaxed run".into());
                } else {
                    if s.view == View::Atom {
                        app.representation = Representation::Atomistic;
                    }
                    app.start_atomistic(AtomisticIntent::View);
                }
            }
            Act::Blocks(n) => match app.compared_run() {
                None => self.problem("From runs needs a relaxed run on screen".into()),
                Some(id) => {
                    // One block, the run on screen, used `n` times: added once per session.
                    if app.blocks.n_blocks() == 0 {
                        app.add_session_run(id);
                    }
                    app.blocks.set_count(0, *n);
                }
            },
            Act::Apply(Apply::Slide(grow_first)) => app.adjust_slide(*grow_first),
            Act::Apply(Apply::Length(delta, unpaired)) => app.adjust_click(*delta, *unpaired),
            Act::Scroll(by) => {
                // At the side panel's right edge, over its own scroll bar rather than a table
                // inside it that would take the wheel.
                let r = ctx.content_rect();
                self.scroll = Some((egui::pos2(r.max.x - 10.0, r.center().y), *by));
            }
            Act::PressRelax => {
                app.start_relax();
                let said = app.load_error.clone().unwrap_or_else(|| app.status.clone());
                self.say(&format!("  Relax pressed: {said}"));
            }
            Act::Camera => {
                if s.camera.pan != [0.0, 0.0] && !app.view_rect.is_positive() {
                    self.problem("the camera's pan needs the view on screen".into());
                }
                camera(&s, app, s.theme == Theme::Dark);
            }
            Act::Select(Select::Nt(n)) => app.select_nt(Some(*n), None),
            Act::Select(Select::Front) => match super::shots::front_paired(app) {
                Some((nt, _)) => app.select_nt(Some(nt), None),
                None => self.problem("no paired nucleotide near the view's middle".into()),
            },
            Act::Handle(h) => match app.farthest_handle() {
                None => self.problem("no loop handle on screen".into()),
                Some(k) => match h {
                    Handle::Hover => self.pointer = Some(app.handle_spots[k].1),
                    Handle::Pin => {
                        let key = app.handle_spots[k].0.clone();
                        app.pin_loop(&key);
                    }
                },
            },
            Act::OpenFile(p) => {
                if p.is_file() {
                    app.open_path(p);
                    // A script imports at once, into the default folder, as `rnatwine import`
                    // does; the dialog's Import button is for a person.
                    if let Some(d) = app.import_ui.as_mut() {
                        d.import_now();
                    }
                } else {
                    self.problem(format!("nothing to open at {}", p.display()));
                }
            }
            Act::Wait(_) | Act::RelaxLive(_) => {}
        }
    }

    /// The step, page, drawing, colours and windows of shot `s`.
    fn page(&mut self, s: &Shot, app: &mut RnatwineApp) {
        app.step = s.step;
        match s.page {
            Some(Page::Start) => app.assemble_started = false,
            Some(Page::Setup) => app.assemble_started = true,
            Some(Page::Mode(mode, alone)) => {
                app.assemble_started = true;
                app.apply_start_choice(StartChoice::Mode(mode, alone));
                // The kind of build stays chosen (an edit would start on a lattice): the next
                // shot opens afresh.
                self.held = None;
            }
            Some(Page::Inspect(p)) => app.inspect = p,
            None if s.step == Step::Inspect => app.inspect = InspectPage::Results,
            None => {}
        }
        app.representation = match s.view {
            View::Twine | View::Tube => Representation::Twine,
            View::Coarse | View::Atom => Representation::Coarse,
        };
        app.view.plain_twine = s.view == View::Tube;
        // The Drawn switch exists for a relaxed run only: a drawing's geometry swapped would be
        // swapped with nothing.
        let relaxed = matches!(app.shown, Some(Shown::Relaxed { .. } | Shown::RelaxStart { .. }));
        if relaxed {
            app.set_showing_start(s.drawn);
        } else if s.drawn {
            self.problem("geometry = \"drawn\" needs a relaxed run on screen".into());
        }
        let colour = s.colour.unwrap_or(crate::build_draw::ViewOptions::default().colour_mode);
        app.view.colour_mode = colour;
        app.view_options = s.window == Some(Panel::ViewOptions);
        app.camera_dialog = s.window == Some(Panel::Camera);
        app.about = s.window == Some(Panel::About);
        app.settings_open = s.window == Some(Panel::Settings);
        app.breathing = s.thermal;
        app.leaving = s.window == Some(Panel::Quit);
        app.view.show_built = s.drawn_model;
        if let Some(v) = s.show {
            app.loop_ui.hide_labels = !v.loop_labels;
            app.view.show_rungs = v.base_pairs;
            app.view.show_kl = v.loop_bonds;
            app.view.show_bkl = v.bkl_bonds;
            app.view.show_crossovers = v.crossovers;
            app.view.show_clashes = v.clashes;
            app.view.dim_unhighlighted = v.dim_rest;
        }
        // Runs: "compare to" on the session's other run.
        let other =
            app.history.entries().iter().map(|e| e.id).find(|&id| Some(id) != app.compared_run());
        (app.compare_with, app.compare_open) = match other.filter(|_| s.compare_runs) {
            Some(id) => (Some(id), true),
            None => (None, false),
        };
        if s.reference.is_none() {
            app.exp_ref = None;
            self.reference = None;
        } else if let (Some(c), Some(o)) = (app.exp_ref.as_mut(), s.overlay) {
            c.overlay = o;
        }
        app.select_nt(None, None);
        app.loop_ui.focus = None;
        app.highlight_kl = None;
        app.draw_state.mark_dirty();
    }

    /// Ask for the picture: of the GPU, or of the harness after this frame.
    fn shoot(&mut self, app: &mut RnatwineApp, ctx: &egui::Context) {
        let s = self.shot().clone();
        // Checked before the picture is asked for; on the GPU the picture is of the next frame,
        // which the runner leaves alone.
        self.verify(&s, app);
        if self.gpu {
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::new(self.at)));
            self.phase = Phase::Shoot { frames: 0 };
            return;
        }
        let w = self.script.window;
        let px = |x: f32| (x * w.ppp).round() as u32;
        let file = if self.pictures { format!("{}.png", s.name) } else { String::new() };
        if self.pictures {
            self.paint = Some(self.out.join(&file));
        }
        self.record(app, [px(w.width), px(w.height)], file);
        self.phase = Phase::Next;
    }

    /// Write the GPU's picture of the window.
    fn save_gpu(&mut self, app: &RnatwineApp, img: &egui::ColorImage) {
        let [w, h] = img.size;
        // The surface is opaque: alpha is set whole so no premultiplied edge darkens the PNG.
        let rgba: Vec<u8> = img
            .pixels
            .iter()
            .flat_map(|c| {
                let [r, g, b, _] = c.to_array();
                [r, g, b, 255]
            })
            .collect();
        let file = format!("{}.png", self.shot().name);
        let (w, h) = (w as u32, h as u32);
        let file = match crate::offscreen::write_png(&self.out.join(&file), &rgba, w, h) {
            Ok(()) => file,
            Err(e) => {
                self.problem(format!("{file} not written: {e:#}"));
                String::new()
            }
        };
        self.record(app, [w, h], file);
        self.phase = Phase::Next;
    }

    /// Note the picture in the manifest and move to the next shot.
    fn record(&mut self, app: &RnatwineApp, pixels: [u32; 2], file: String) {
        let s = self.shot().clone();
        let design = match (&s.design, &s.run) {
            (Some(d), _) => d.name(),
            (None, Some(_)) => app.files.as_ref().map(|f| f.name.clone()).unwrap_or_default(),
            (None, None) => String::new(),
        };
        let seconds = self.shot_t0.elapsed().as_secs_f64();
        let ppp = self.actual.map_or(self.script.window.ppp, |a| a.1);
        let r = app.view_rect;
        let px = |x: f32| (x * ppp).round().max(0.0) as u32;
        let view = if r.is_positive() {
            [px(r.min.x), px(r.min.y), px(r.width()), px(r.height())]
        } else {
            [0; 4]
        };
        let ok = if self.problems.is_empty() { "ok" } else { "WITH PROBLEMS" };
        self.say(&format!("  {} {ok}, {seconds:.1} s: {}", s.name, app.status));
        self.entries.push(Entry {
            name: s.name.clone(),
            file,
            section: s.section.clone(),
            caption: s.caption.clone(),
            design,
            theme: s.theme,
            pixels,
            view,
            seconds,
            problems: std::mem::take(&mut self.problems),
        });
        // A relax pictured under way is stopped by the next shot, which opens afresh.
        if self.live {
            self.held = None;
        }
        if !self.still {
            if let Err(e) = self.write_manifest() {
                self.say(&format!("manifest.json not written: {e:#}"));
            }
        }
        self.at += 1;
    }

    /// Check the state on screen is the one shot `s` asked for; each miss is a problem.
    fn verify(&mut self, s: &Shot, app: &RnatwineApp) {
        let mut p = Vec::new();
        if app.step != s.step {
            p.push(format!("on the {:?} step, not {:?}", app.step, s.step));
        }
        match s.page {
            Some(Page::Start) if app.assemble_started => p.push("not on the start screen".into()),
            Some(Page::Setup | Page::Mode(..)) if !app.assemble_started => {
                p.push("on the start screen, not a setup".into());
            }
            Some(Page::Mode(m, _)) if app.assemble_mode != m => {
                p.push(format!("setting up {:?}, not {m:?}", app.assemble_mode));
            }
            Some(Page::Mode(AssembleMode::Copies, true)) if app.assembly.layout.copies > 1 => {
                p.push("copies set up, not the tile alone".into());
            }
            Some(Page::Inspect(i)) if app.inspect != i => {
                p.push(format!("on {:?}, not {i:?}", app.inspect));
            }
            _ => {}
        }
        // A Relax pressed to be refused leaves the refusal as the app's error.
        if let Some(e) = app.load_error.as_ref().filter(|_| !s.press_relax) {
            p.push(format!("the app reports: {e}"));
        }
        if let Some(d) = &s.design {
            if app.files.as_ref().map(|f| f.name.clone()) != Some(d.name()) {
                p.push(format!("{} is not open", d.name()));
            }
            if app.loaded.is_none() {
                p.push("nothing drawn".into());
            }
        }
        let live = s.relax_capture_s.is_some();
        if live && app.job.is_none() {
            p.push("the relax ended before the picture: lower relax_capture_s".into());
        }
        if (s.run.is_some() || (s.relax && !live)) && app.compared_run().is_none() && !s.drawn {
            p.push("no relaxed run on screen".into());
        }
        if let Some(r) = app.history.latest().filter(|_| s.run.is_some() || s.relax) {
            let m = &r.report;
            let line = format!(
                "  run #{}: E {:.6}, {}, {} hard clash(es), KL formed {}/{}",
                r.id,
                m.energy_final,
                m.termination_label(),
                m.n_clashes_045,
                m.kl_formed_n(),
                m.kl_total()
            );
            self.say(&line);
        }
        if s.reference.is_some() {
            match app.reference_now() {
                Some(c) => self.say(&format!("  compared: {}", c.lines().join(" | "))),
                None => p.push("no comparison with the reference".into()),
            }
        }
        if let Some(sel) = s.select {
            match (app.selection, sel) {
                (None, _) => p.push("nothing selected".into()),
                // An edit renumbers the nucleotides after it.
                (Some(a), Select::Nt(b)) if a != b && s.apply.is_none() => {
                    p.push(format!("nt {a} selected, not {b}"));
                }
                _ => {}
            }
            if s.step == Step::Inspect && app.nt_report.is_none() {
                p.push("no nucleotide card".into());
            }
            if s.step == Step::Edit && s.edit && app.adjust.cell.is_none() {
                p.push("Edit describes nothing at the selection".into());
            }
        }
        let window = [
            (Panel::ViewOptions, app.view_options),
            (Panel::Camera, app.camera_dialog),
            (Panel::About, app.about),
            (Panel::Settings, app.settings_open),
            (Panel::Quit, app.leaving),
        ];
        for (w, open) in window {
            if open != (s.window == Some(w)) {
                p.push(format!("{w:?} window {}", if open { "open" } else { "not open" }));
            }
        }
        let want = match s.view {
            View::Coarse => Representation::Coarse,
            View::Twine | View::Tube => Representation::Twine,
            View::Atom => Representation::Atomistic,
        };
        if app.representation != want {
            p.push(format!("drawn {:?}, not {want:?}", app.representation));
        }
        if s.window == Some(Panel::Quit) && app.unsaved() == 0 {
            p.push("the dialog asks about no unsaved run".into());
        }
        if s.compare_runs && !app.compare_open {
            p.push("no other run to compare to".into());
        }
        if s.blocks.is_some_and(|n| app.blocks.n_blocks() != n) {
            p.push(format!("{} block(s) on From runs", app.blocks.n_blocks()));
        }
        if s.drawn_model && !app.view.show_built {
            p.push("the drawing is not drawn over the model".into());
        }
        if s.apply.is_some() && app.adjust.edits == 0 {
            p.push(format!("no edit in force: {:?}", app.adjust.error));
        }
        if (s.view == View::Atom || s.atoms) && !app.atoms_are_current() {
            p.push("the full-atom structure is not built".into());
        }
        let colour = s.colour.unwrap_or(crate::build_draw::ViewOptions::default().colour_mode);
        if app.view.colour_mode != colour {
            p.push(format!("colored by {}", app.view.colour_mode.label()));
        }
        if colour == rnatwine_run::scene::ColourMode::Flexibility && app.flex_now().is_none() {
            p.push("no flexibility to color by".into());
        }
        if s.thermal && (!app.breathing || app.breathe_blocked().is_some()) {
            p.push(format!("no thermal motion: {}", app.breathe_blocked().unwrap_or("off")));
        }
        if s.open.is_some() && app.import_ui.is_none() && app.loaded.is_none() {
            p.push("the file opened nothing".into());
        }
        // As the harness checks: contents wider than the side panel scroll sideways, and a
        // picture cuts them. A render pictures the view alone.
        if app.side_overflow > 0.5 && !self.still {
            p.push(format!("side panel contents {:.0} pt too wide", app.side_overflow));
        }
        if app.rail_overlap > 0.5 && !self.still {
            p.push(format!("rail steps {:.0} pt under its foot", app.rail_overlap));
        }
        for x in p {
            self.problem(x);
        }
    }

    /// Every shot taken: write the manifest, say how it went, and close the window.
    fn finish(&mut self, app: &mut RnatwineApp, ctx: &egui::Context) {
        if matches!(self.phase, Phase::Done) {
            return;
        }
        self.phase = Phase::Done;
        let s = self.summary();
        let line = format!(
            "done: {} of {} shot(s) in {:.0} s, {} with problems{}",
            s.shots,
            self.script.shots.len(),
            s.seconds,
            s.failed.len(),
            if s.failed.is_empty() { String::new() } else { format!(": {}", names(&s)) }
        );
        self.say(&line);
        if !self.still {
            if let Err(e) = self.write_manifest() {
                self.say(&format!("manifest.json not written: {e:#}"));
            }
        }
        if self.gpu {
            app.leave_confirmed = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }

    /// `manifest.json`: the script, the window and one record per picture.
    fn write_manifest(&self) -> Result<()> {
        let w = self.script.window;
        let ([aw, ah], appp) = self.actual.unwrap_or(([w.width, w.height], w.ppp));
        let mut s = String::from("{\n");
        s.push_str(&format!("  \"script\": {},\n", json(&self.script.path.to_string_lossy())));
        s.push_str(&format!(
            "  \"renderer\": {},\n",
            json(if self.gpu { "gpu" } else { "cpu raster" })
        ));
        s.push_str(&format!(
            "  \"window\": {{\"width\": {}, \"height\": {}, \"ppp\": {}, \"actual\": [{aw}, {ah}, \
             {appp}]}},\n",
            w.width, w.height, w.ppp
        ));
        s.push_str("  \"shots\": [");
        for (k, e) in self.entries.iter().enumerate() {
            let problems: Vec<String> = e.problems.iter().map(|p| json(p)).collect();
            s.push_str(if k == 0 { "\n" } else { ",\n" });
            s.push_str(&format!(
                "    {{\"name\": {}, \"file\": {}, \"section\": {}, \"caption\": {}, \
                 \"design\": {}, \"theme\": {}, \"size\": [{aw}, {ah}], \"ppp\": {appp}, \
                 \"pixels\": [{}, {}], \"view\": [{}, {}, {}, {}], \"seconds\": {:.1}, \"ok\": {}, \
                 \"problems\": [{}]}}",
                json(&e.name),
                json(&e.file),
                json(&e.section),
                json(&e.caption),
                json(&e.design),
                json(e.theme.word()),
                e.pixels[0],
                e.pixels[1],
                e.view[0],
                e.view[1],
                e.view[2],
                e.view[3],
                e.seconds,
                e.problems.is_empty(),
                problems.join(", ")
            ));
        }
        s.push_str("\n  ]\n}\n");
        std::fs::write(self.out.join("manifest.json"), s).context("manifest.json")
    }
}

/// The shots of `s` with problems, by name.
fn names(s: &Summary) -> String {
    s.failed.iter().map(|f| f.0.as_str()).collect::<Vec<_>>().join(", ")
}

/// `s` as a JSON string.
pub(in crate::app) fn json(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// The camera of shot `s` from the framing of the model, and its lighting on the ground drawn.
fn camera(s: &Shot, app: &mut RnatwineApp, dark: bool) {
    let c = s.camera;
    app.glide_to = None;
    app.reset_view();
    app.camera.view_preset(c.preset);
    // `orbit` turns by fractions of half a turn, as a drag across the view's height does.
    app.camera.orbit(c.yaw / 180.0, c.pitch / 180.0);
    app.camera.roll(c.roll.to_radians());
    // The camera moves at most a step a call: as many as the factor takes.
    let mut left = c.zoom;
    let most = rnatwine_run::camera::ZOOM_STEP_MAX;
    for _ in 0..200 {
        if (left - 1.0).abs() < 1e-4 {
            break;
        }
        let step = left.clamp(1.0 / most, most);
        app.camera.zoom_by(step);
        left /= step;
    }
    // The pan last, at the zoom it is seen at.
    let r = app.view_rect;
    if c.pan != [0.0, 0.0] && r.is_positive() {
        app.pan_view(egui::vec2(c.pan[0], c.pan[1]), r);
    }
    let mut light = crate::theme::ViewLight::default();
    if let Some(l) = s.lamp {
        light.azimuth_deg = l.azimuth.unwrap_or(light.azimuth_deg);
        light.elevation_deg = l.elevation.unwrap_or(light.elevation_deg);
        let g = if dark { &mut light.dark } else { &mut light.light };
        g.ambient = l.ambient.unwrap_or(g.ambient);
        g.rim = l.rim.unwrap_or(g.rim);
        g.edge = l.edge.unwrap_or(g.edge);
    }
    app.view_light = light;
}

impl RnatwineApp {
    /// The app run by a capture script from its first frame ([`Runner`]).
    #[must_use]
    pub fn with_capture(mut self, r: Runner) -> Self {
        self.capture = Some(Box::new(r));
        // The runs a capture makes are not the user's to save: closing the window ends it.
        self.leave_confirmed = true;
        self
    }

    /// Move the capture on, once a frame, before anything is drawn.
    pub(super) fn capture_frame(&mut self, ctx: &egui::Context) {
        let Some(mut r) = self.capture.take() else { return };
        r.frame(self, ctx);
        self.capture = Some(r);
    }

    /// Whether anything is being computed or loaded: a relax, a drawing, a full-atom build, a
    /// run file or reference being read, a comparison, the flexibility, an edit, a placement or
    /// an import. Pictures wait for none.
    pub(super) fn working(&self) -> bool {
        !self.working_on().is_empty()
    }

    /// What is being computed, in words, for a log.
    pub(super) fn working_on(&self) -> String {
        let jobs = [
            (self.job.is_some(), "relaxing"),
            (self.atomistic_job.is_some(), "building full atoms"),
            (self.drawing.is_some(), "drawing"),
            (self.runs.busy(), "restoring a run"),
            (self.blocks.busy(), "placing blocks"),
            (self.flex_job.is_some(), "computing the flexibility"),
            (self.adjust.busy(), "editing"),
            (self.reference_open.is_some(), "reading the reference"),
            (self.exp_ref.as_ref().is_some_and(|c| c.job.is_some()), "comparing"),
            (self.maps.job.is_some(), "relaxing into a map"),
            (self.maps.busy() && self.maps.job.is_none(), "writing a fitted structure"),
            (self.import_ui.as_ref().is_some_and(crate::import_ui::ImportUi::busy), "importing"),
            (self.json_open.is_some(), "writing a pyFuRNAce design"),
        ];
        jobs.iter().filter(|j| j.0).map(|j| j.1).collect::<Vec<_>>().join(", ")
    }

    /// The loop handle, of those drawn last frame, whose loop's two handles stand farthest
    /// apart on screen: the one a picture of a handle is clearest on.
    pub(super) fn farthest_handle(&self) -> Option<usize> {
        let spots = &self.handle_spots;
        let far = |k: usize| {
            let (key, p) = &spots[k];
            spots.iter().filter(|x| &x.0 == key).map(|x| x.1.distance(*p)).fold(0.0, f32::max)
        };
        (0..spots.len()).max_by(|a, b| far(*a).total_cmp(&far(*b)))
    }

    /// Start an editing session on the open design, as Edit's start button does with
    /// RNAtwine's own edits. False with no design open.
    pub(super) fn begin_editing(&mut self) -> bool {
        let Some(f) = self.files.clone() else { return false };
        self.adjust_begin(rnatwine_run::adjust::Engine::Native, None, f);
        true
    }
}

#[cfg(test)]
#[path = "../tests/app_capture.rs"]
mod tests;
