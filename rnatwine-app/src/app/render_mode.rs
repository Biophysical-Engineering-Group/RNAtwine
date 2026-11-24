//! Render mode: `RNAtwine --render <script.toml> <out dir>` and `RNAtwine --render-one <input>
//! <out.png> [options]` draw the 3D view alone, with no window and no UI over it. The app runs
//! headless in the shell ([`super::shots::Shell`]), capture's runner puts each image's state
//! on it ([`super::capture`]), and [`crate::image_export::draw`] draws the view as Export image
//! does: on a GPU device made without a surface ([`crate::offscreen::Headless`]), or on the CPU
//! when there is no adapter, whose twine is plain tubes. The loop handles are drawn on request.
//!
//! Long-form notes: docs/app.md

pub mod script;

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use anyhow::{bail, ensure, Context, Result};
use egui::TextureId;
use rnatwine_run::camera::Camera;
use rnatwine_run::math::{add, dot, scale, sub, Vec3};

use super::capture::script::{Page, Shot, Theme, ViewShow, WindowSize, COLOURS, PRESETS, VIEWS};
use super::capture::{json, Runner};
use super::shots::{Canvas, Shell, Texture};
use super::{InspectPage, RnatwineApp, Step};
use crate::image_export::{self, Drawer, ImageGpu, Request};
use crate::offscreen::Headless;
pub use script::{Background, Image, Script, Show, Size};

/// Pixels to a point in an image, as on a screen of twice the density: a camera `pan` and the
/// loop handles are measured in points.
pub const POINT_PX: f32 = 2.0;

/// How the script form is written.
pub const USAGE: &str = "usage: RNAtwine --render <script.toml> <out dir> [--only a,b] [--cpu]";

/// Where the view is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Backend {
    /// A GPU adapter when there is one, else the CPU.
    Auto,
    /// The CPU rasteriser, whatever the machine has.
    Cpu,
}

/// A render asked for on the command line.
#[derive(Debug, Clone)]
pub struct Job {
    pub script: Script,
    pub out: PathBuf,
    /// The images kept, by name; a name without its theme keeps both. Empty keeps all.
    pub only: Vec<String>,
    pub backend: Backend,
    /// One image from flags: its manifest is `<name>.json` beside it, and there is no log file.
    pub single: bool,
}

/// How a render went.
#[derive(Debug, Clone, Default)]
pub struct Summary {
    pub images: usize,
    /// Each image with a problem, and what it was.
    pub failed: Vec<(String, Vec<String>)>,
    /// What drew the images: `gpu`, or `cpu` and why.
    pub renderer: String,
    pub seconds: f64,
}

/// The render asked for by `args` (the whole command line), or `None` when it asks for none.
///
/// # Errors
/// On a missing or unknown argument, or a script that is not valid.
pub fn from_args(args: &[String]) -> Result<Option<Job>> {
    let backend = if args.iter().any(|a| a == "--cpu") { Backend::Cpu } else { Backend::Auto };
    if let Some(k) = args.iter().position(|a| a == "--render") {
        let (Some(script), Some(out)) = (args.get(k + 1), args.get(k + 2)) else { bail!(USAGE) };
        let mut only = Vec::new();
        let mut i = k + 3;
        while i < args.len() {
            match args[i].as_str() {
                "--cpu" => i += 1,
                "--only" => {
                    let list = args.get(i + 1).context("--only needs names: --only a,b")?;
                    only.extend(list.split(',').filter(|s| !s.is_empty()).map(str::to_string));
                    i += 2;
                }
                a => bail!("unknown option {a}\n{USAGE}"),
            }
        }
        let script = Script::load(Path::new(script))?;
        return Ok(Some(Job { script, out: PathBuf::from(out), only, backend, single: false }));
    }
    if let Some(k) = args.iter().position(|a| a == "--render-one") {
        let cwd = std::env::current_dir().context("the current folder")?;
        let (script, out) = script::one(&args[k + 1..], &cwd)?;
        return Ok(Some(Job { script, out, only: Vec::new(), backend, single: true }));
    }
    Ok(None)
}

/// The GPU an image is drawn on: a device with no surface, and the image renderer on it.
struct Gpu {
    headless: Headless,
    image: ImageGpu,
}

/// A GPU for `backend`, or `None` and why not.
fn gpu_for(backend: Backend) -> (Option<Gpu>, String) {
    if backend == Backend::Cpu {
        return (None, "cpu (asked for with --cpu)".into());
    }
    // A broken driver stack can panic inside the adapter query: the CPU stands in for it too.
    match std::panic::catch_unwind(Headless::new) {
        Ok(Ok(h)) => {
            let line = format!("gpu ({}, {})", h.adapter_name, h.backend);
            let image = ImageGpu::new(&h.device);
            (Some(Gpu { headless: h, image }), line)
        }
        Ok(Err(e)) => (None, format!("cpu (no GPU: {e:#})")),
        Err(_) => (None, "cpu (no GPU: the adapter query panicked)".into()),
    }
}

/// The capture shot that puts `im`'s state on the app: Inspect, or Compare with a reference,
/// with View options as `im` shows them. The framing, its zoom and the pan are the render's,
/// as they depend on the image's size.
fn shot(im: &Image) -> Shot {
    let s = &im.show;
    let page = if im.reference.is_some() { InspectPage::Experiment } else { InspectPage::Results };
    let mut camera = im.camera;
    camera.pan = [0.0, 0.0];
    if im.fit.is_some() {
        camera.zoom = 1.0;
    }
    Shot {
        name: im.name.clone(),
        section: String::new(),
        caption: String::new(),
        theme: im.theme,
        design: im.design.clone(),
        setup: im.setup.clone(),
        run: im.run.clone(),
        relax: im.relax,
        relax_capture_s: None,
        press_relax: false,
        step: Step::Inspect,
        page: Some(Page::Inspect(page)),
        view: im.view,
        drawn: im.drawn,
        drawn_model: s.drawn_model,
        show: Some(ViewShow {
            loop_labels: s.loop_labels,
            base_pairs: s.base_pairs,
            loop_bonds: s.loop_bonds,
            bkl_bonds: s.bkl_bonds,
            crossovers: s.crossovers,
            clashes: s.clashes,
            dim_rest: s.dim_rest,
        }),
        atoms: false,
        colour: im.colour,
        camera,
        lamp: im.lamp,
        select: None,
        window: None,
        reference: im.reference.clone(),
        map_relax: None,
        map_export: None,
        overlay: im.reference.as_ref().map(|_| im.overlay),
        edit: false,
        apply: None,
        compare_runs: false,
        blocks: None,
        scroll: 0.0,
        thermal: false,
        handle: None,
        open: None,
        wait_s: 0.0,
        timeout_s: im.timeout_s,
    }
}

/// The run on screen when an image was drawn: its four numbers, and the app's status line,
/// which says whether a run file's energy is as saved or was scored again by this version.
struct RunLine {
    id: usize,
    energy: f64,
    termination: String,
    hard_clashes: usize,
    kl: (usize, usize),
    status: String,
}

impl RunLine {
    fn of(app: &RnatwineApp) -> Option<Self> {
        let id = app.run_on_screen()?;
        let r = &app.history.get(id)?.report;
        Some(Self {
            id,
            energy: r.energy_final,
            termination: r.termination_label(),
            hard_clashes: r.n_clashes_045,
            kl: (r.kl_formed_n(), r.kl_total()),
            status: app.status.clone(),
        })
    }

    fn json(&self) -> String {
        format!(
            "{{\"id\": {}, \"energy\": {}, \"termination\": {}, \"hard_clashes\": {}, \
             \"kl_formed\": [{}, {}], \"status\": {}}}",
            self.id,
            if self.energy.is_finite() { self.energy.to_string() } else { "null".into() },
            json(&self.termination),
            self.hard_clashes,
            self.kl.0,
            self.kl.1,
            json(&self.status)
        )
    }
}

/// One image drawn, as the manifest records it.
struct Record {
    image: Image,
    file: String,
    pixels: (u32, u32),
    design: String,
    run: Option<RunLine>,
    drawer: Option<Drawer>,
    handles: usize,
    seconds: f64,
    problems: Vec<String>,
}

/// Render every image of `job` into its folder: `<name>.png` each, with `manifest.json` and
/// `render.log` (one image: `<name>.json`, and the log on the terminal alone).
///
/// # Errors
/// When the folder cannot be written or `only` names no image. An image that cannot be drawn
/// is a problem in the manifest, and the rest are drawn.
pub fn run(job: Job) -> Result<Summary> {
    let Job { mut script, out, only, backend, single } = job;
    if !only.is_empty() {
        let kept = |n: &str| {
            only.iter().any(|o| {
                n == o || n.strip_prefix(o.as_str()).is_some_and(|t| t == "-light" || t == "-dark")
            })
        };
        script.images.retain(|i| kept(&i.name));
        ensure!(
            !script.images.is_empty(),
            "no image of {} is named {only:?}",
            script.path.display()
        );
    }
    let (log, manifest) = match single {
        true => (None, format!("{}.json", script.images[0].name)),
        false => (Some("render.log"), "manifest.json".to_string()),
    };
    let capture = super::capture::Script {
        path: script.path.clone(),
        window: WindowSize::default(),
        library: script.library.clone(),
        shots: script.images.iter().map(shot).collect(),
    };
    let mut runner = Runner::for_render(capture, &out, log)?;
    let started = Instant::now();
    let (mut gpu, renderer) = gpu_for(backend);
    runner.say(&format!(
        "{}: {} image(s) into {}, drawn on the {renderer}",
        script.path.display(),
        script.images.len(),
        out.display()
    ));
    let w = WindowSize::default();
    let mut shell = Shell::new([w.width, w.height], 1.0);
    shell.app.capture = Some(Box::new(runner));
    let mut records: Vec<Record> = Vec::new();
    let mut since = Instant::now();
    loop {
        shell.frame();
        // The runner asks for a picture in the frame its state settled in, and starts the next
        // image's changes only in the next frame: the view is drawn here, between the two.
        let r = shell.app.capture.as_mut().context("the capture runner is gone")?;
        if let Some(path) = r.take_paint() {
            let (name, problems) =
                r.last_entry().map(|(n, p)| (n.to_string(), p.to_vec())).context("no shot")?;
            let image = script.images.iter().find(|i| i.name == name).context("no image")?;
            let mut rec = Record {
                image: image.clone(),
                file: String::new(),
                pixels: (0, 0),
                design: shell.app.files.as_ref().map(|f| f.name.clone()).unwrap_or_default(),
                run: RunLine::of(&shell.app),
                drawer: None,
                handles: 0,
                seconds: 0.0,
                problems,
            };
            let line = match draw_image(&mut shell.app, image, gpu.as_mut(), &path) {
                Ok(d) => {
                    rec.file = format!("{name}.png");
                    (rec.pixels, rec.drawer, rec.handles) = (d.pixels, Some(d.drawer), d.handles);
                    if let Some(e) = d.gpu_error {
                        rec.problems.push(format!("the GPU failed, drawn on the CPU: {e}"));
                    }
                    format!(
                        "{} x {} px on the {}{}",
                        d.pixels.0,
                        d.pixels.1,
                        d.drawer.word(),
                        if d.handles > 0 {
                            format!(", {} loop handle(s)", d.handles)
                        } else {
                            String::new()
                        }
                    )
                }
                Err(e) => {
                    rec.problems.push(format!("not drawn: {e:#}"));
                    "not drawn".to_string()
                }
            };
            rec.seconds = since.elapsed().as_secs_f64();
            since = Instant::now();
            let r = shell.app.capture.as_mut().context("the capture runner is gone")?;
            for p in rec
                .problems
                .iter()
                .filter(|p| p.starts_with("not drawn") || p.starts_with("the GPU"))
            {
                r.say(&format!("  PROBLEM: {p}"));
            }
            r.say(&format!("  {name}: {line}, {:.1} s", rec.seconds));
            records.push(rec);
            write_manifest(&out.join(&manifest), &script.path, &renderer, &records)?;
        }
        if shell.app.capture.as_ref().is_some_and(|r| r.finished()) {
            break;
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    write_manifest(&out.join(&manifest), &script.path, &renderer, &records)?;
    let failed: Vec<(String, Vec<String>)> = records
        .iter()
        .filter(|r| !r.problems.is_empty())
        .map(|r| (r.image.name.clone(), r.problems.clone()))
        .collect();
    Ok(Summary {
        images: records.len(),
        failed,
        renderer,
        seconds: started.elapsed().as_secs_f64(),
    })
}

/// What drawing an image came to.
struct Drawn {
    pixels: (u32, u32),
    drawer: Drawer,
    /// Why the GPU failed, when the CPU stood in.
    gpu_error: Option<String>,
    /// The loop handles painted over it.
    handles: usize,
}

/// Every drawn sphere, tube end and twine end of `app`'s drawing: its center and radius, nm.
/// The reference and the drawn overlay are in the drawing, so a framing takes them in too.
fn drawn_points(app: &RnatwineApp) -> Vec<(Vec3, f32)> {
    let d = &app.draw;
    let mut pts: Vec<(Vec3, f32)> = d.spheres.iter().map(|s| (s.centre, s.radius)).collect();
    pts.extend(d.cylinders.iter().flat_map(|c| [(c.a, c.radius), (c.b, c.radius)]));
    pts.extend(d.twines.iter().flat_map(|t| [(t.a, t.radius), (t.b, t.radius)]));
    pts
}

/// The points `pts` in the camera's right, up and forward axes about its target, with radii.
fn in_view(camera: &Camera, pts: &[(Vec3, f32)]) -> Vec<[f32; 4]> {
    let (right, up, fwd) = camera.basis();
    pts.iter()
        .map(|(p, r)| {
            let d = sub(*p, camera.target);
            [dot(d, right), dot(d, up), dot(d, fwd), *r]
        })
        .collect()
}

/// The shape (width over height) of `pts` seen along the camera, between 1/4 and 4.
#[must_use]
pub fn shape_of(camera: &Camera, pts: &[(Vec3, f32)]) -> f32 {
    let mut e = [f32::MAX, f32::MIN, f32::MAX, f32::MIN];
    for [x, y, _, r] in in_view(camera, pts) {
        e = [e[0].min(x - r), e[1].max(x + r), e[2].min(y - r), e[3].max(y + r)];
    }
    ((e[1] - e[0]) / (e[3] - e[2]).max(1e-6)).clamp(0.25, 4.0)
}

/// Move `camera` across and along its view, its turn kept, until `pts` (centers and radii, nm)
/// fill a view of `aspect` but for `margin` at each side, a share of the side: centred, and
/// touching the margin along the side that binds.
pub fn fit(camera: &mut Camera, pts: &[(Vec3, f32)], aspect: f32, margin: f32) {
    if pts.is_empty() {
        return;
    }
    let (right, up, _) = camera.basis();
    let tan_y = (camera.fov_for(aspect) * 0.5).tan();
    let tan_x = tan_y * aspect;
    let room = (1.0 - 2.0 * margin).max(0.05);
    let rel = in_view(camera, pts);
    // Where each lands across the view, in units of the half-width and half-height, seen
    // from `d` behind the target moved (cx, cy) across: left, right, bottom, top.
    let spans = |cx: f32, cy: f32, d: f32| {
        let mut e = [f32::MAX, f32::MIN, f32::MAX, f32::MIN];
        for &[x, y, z, r] in &rel {
            // The eye stands `d` behind the target along forward, so a point's depth is d + z.
            let depth = (d + z).max(1e-6);
            let (sx, sy) = ((x - cx) / (depth * tan_x), (y - cy) / (depth * tan_y));
            let (rx, ry) = (r / (depth * tan_x), r / (depth * tan_y));
            e = [e[0].min(sx - rx), e[1].max(sx + rx), e[2].min(sy - ry), e[3].max(sy + ry)];
        }
        e
    };
    let half = |e: [f32; 4]| (0.5 * (e[1] - e[0])).max(0.5 * (e[3] - e[2]));
    // Every point stays in front of the eye.
    let nearest = rel.iter().map(|p| p[3] - p[2]).fold(0.0f32, f32::max) + 1e-3;
    let (mut cx, mut cy, mut d) = (0.0f32, 0.0f32, camera.distance);
    // The spans narrow as the eye backs off; the centre moves with the distance, so the two
    // are found in turn until they agree.
    for _ in 0..8 {
        let (mut lo, mut hi) = (nearest, nearest.max(d) * 2.0);
        while half(spans(cx, cy, hi)) > room && hi < 1e7 {
            hi *= 2.0;
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if half(spans(cx, cy, mid)) > room {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        d = hi;
        let e = spans(cx, cy, d);
        cx += 0.5 * (e[0] + e[1]) * d * tan_x;
        cy += 0.5 * (e[2] + e[3]) * d * tan_y;
    }
    camera.target = add(camera.target, add(scale(right, cx), scale(up, cy)));
    camera.distance = d;
}

/// Draw `im`'s view of the state on `app` to `path`: framed, zoomed and panned for the image's
/// size, on its ground, with the loop handles over it when they are shown.
fn draw_image(
    app: &mut RnatwineApp,
    im: &Image,
    gpu: Option<&mut Gpu>,
    path: &Path,
) -> Result<Drawn> {
    let radius = app.loaded.as_ref().context("nothing is drawn")?.scene.bounds.radius();
    let pts = drawn_points(app);
    ensure!(!pts.is_empty(), "the drawing is empty");
    let (w, h) = match im.size {
        Size::Pixels(w, h) => (w, h),
        Size::Width(w) => {
            let (lo, hi) = script::SIDE;
            (w, ((w as f32 / shape_of(&app.camera, &pts)).round() as u32).clamp(lo, hi))
        }
    };
    // The order is capture's: framing, then the zoom from it, then the pan at the zoom it is
    // seen at. Without `fit` the runner has already zoomed from the app's framing.
    if let Some(m) = im.fit {
        fit(&mut app.camera, &pts, w as f32 / h as f32, m);
        app.camera.distance /= im.camera.zoom;
    }
    if im.camera.pan != [0.0, 0.0] {
        let rect =
            egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(w as f32, h as f32) / POINT_PX);
        app.pan_view(egui::vec2(im.camera.pan[0], im.camera.pan[1]), rect);
    }
    let dark = im.theme == Theme::Dark;
    let ground = match im.background {
        Background::Colour(c) => c.map(|v| f32::from(v) / 255.0),
        // The ground as the window shows it, as Export image clears to it.
        _ => {
            let [r, g, b, _] = crate::theme::for_dark(dark).window.to_normalized_gamma_f32();
            [r, g, b]
        }
    };
    let request = Request {
        data: &app.draw,
        camera: &app.camera,
        scene_radius: radius,
        light: &app.view_light,
        dark,
        ground,
        transparent: im.background == Background::Transparent,
        size: (w, h),
        supersample: im.supersample,
    };
    let gpu = gpu.map(|g| (&g.headless.device, &g.headless.queue, &mut g.image));
    let (mut rgba, drawer, failed) = image_export::draw(&request, gpu);
    let handles =
        if app.loop_ui.hide_labels { 0 } else { paint_handles(app, dark, (w, h), &mut rgba) };
    crate::offscreen::write_png(path, &rgba, w, h)?;
    Ok(Drawn { pixels: (w, h), drawer, gpu_error: failed.map(|e| format!("{e:#}")), handles })
}

/// Paint the loop handles over `rgba`, an image of `size` pixels, as the view paints them over
/// itself, a point being [`POINT_PX`] pixels: how many were painted. Painted on the CPU, in
/// gamma space on premultiplied values, as egui's backends blend.
fn paint_handles(app: &RnatwineApp, dark: bool, (w, h): (u32, u32), rgba: &mut [u8]) -> usize {
    let ctx = egui::Context::default();
    ctx.set_theme(if dark { egui::ThemePreference::Dark } else { egui::ThemePreference::Light });
    crate::theme::install(&ctx);
    let rect =
        egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(w as f32, h as f32) / POINT_PX);
    let mut raw = egui::RawInput { screen_rect: Some(rect), ..Default::default() };
    if let Some(v) = raw.viewports.get_mut(&egui::ViewportId::ROOT) {
        v.native_pixels_per_point = Some(POINT_PX);
    }
    let mut painted = 0;
    let out = ctx.run_ui(raw, |ui| painted = app.paint_loop_keys(ui, rect).0.len());
    let mut textures: HashMap<TextureId, Texture> = HashMap::new();
    for (id, deltas) in &out.textures_delta.set {
        let t = textures.entry(*id).or_default();
        deltas.iter().for_each(|d| t.set(d));
    }
    let prims = ctx.tessellate(out.shapes, out.pixels_per_point);
    let mut c = Canvas::clear(w as usize, h as usize);
    c.paint(&prims, &textures, out.pixels_per_point, |_, _, _| {});
    // The overlay over the image: the overlay's values are premultiplied, the image's are
    // straight alpha, as a PNG holds them. A pixel with no overlay is left byte for byte.
    for (p, o) in rgba.as_chunks_mut::<4>().0.iter_mut().zip(&c.px) {
        if o[3] <= 0.0 {
            continue;
        }
        let under = f32::from(p[3]) / 255.0;
        let a = o[3] + under * (1.0 - o[3]);
        for k in 0..3 {
            let v = (o[k] + f32::from(p[k]) / 255.0 * under * (1.0 - o[3])) / a;
            p[k] = (v.clamp(0.0, 1.0) * 255.0).round() as u8;
        }
        p[3] = (a.clamp(0.0, 1.0) * 255.0).round() as u8;
    }
    painted
}

/// `manifest.json`: the script, what drew, and one record per image. Written by hand, as
/// capture's is: the crate takes no serializer. Rewritten after every image, so a run stopped
/// part way leaves the record of what it drew.
fn write_manifest(file: &Path, script: &Path, renderer: &str, records: &[Record]) -> Result<()> {
    let num = |x: f32| if x.is_finite() { format!("{x}") } else { "null".into() };
    let mut s = String::from("{\n");
    s.push_str(&format!("  \"script\": {},\n", json(&script.to_string_lossy())));
    s.push_str(&format!("  \"renderer\": {},\n", json(renderer)));
    s.push_str("  \"images\": [");
    for (k, r) in records.iter().enumerate() {
        let im = &r.image;
        let c = &im.camera;
        let opt =
            |p: &Option<PathBuf>| p.as_ref().map_or("null".into(), |p| json(&p.to_string_lossy()));
        let problems: Vec<String> = r.problems.iter().map(|p| json(p)).collect();
        let colour = im.colour.map_or("null".into(), |c| json(word(COLOURS, c)));
        let preset = word(PRESETS, c.preset);
        s.push_str(if k == 0 { "\n" } else { ",\n" });
        s.push_str(&format!(
            "    {{\"name\": {}, \"file\": {}, \"pixels\": [{}, {}], \"design\": {}, \"run\": {}, \
             \"setup\": {}, \"relax\": {}, \"view\": {}, \"geometry\": {}, \"colour\": {colour}, \
             \"theme\": {}, \"camera\": {{\"preset\": {}, \"yaw\": {}, \"pitch\": {}, \"roll\": {}, \
             \"zoom\": {}, \"pan\": [{}, {}], \"fit\": {}}}, \"background\": {}, \"reference\": {}, \
             \"renderer\": {}, \"supersample\": {}, \"loop_handles\": {}, \"run\": {}, \
             \"seconds\": {:.1}, \"ok\": {}, \"problems\": [{}]}}",
            json(&im.name),
            json(&r.file),
            r.pixels.0,
            r.pixels.1,
            json(&r.design),
            opt(&im.run),
            im.setup.as_deref().map_or("null".into(), json),
            im.relax,
            json(word(VIEWS, im.view)),
            json(if im.drawn { "drawn" } else { "relaxed" }),
            json(im.theme.word()),
            json(preset),
            num(c.yaw),
            num(c.pitch),
            num(c.roll),
            num(c.zoom),
            num(c.pan[0]),
            num(c.pan[1]),
            im.fit.map_or("false".into(), num),
            json(&im.background.word()),
            opt(&im.reference),
            r.drawer.map_or("null".into(), |d| json(d.word())),
            im.supersample,
            r.handles,
            r.run.as_ref().map_or("null".into(), RunLine::json),
            r.seconds,
            r.problems.is_empty(),
            problems.join(", ")
        ));
    }
    s.push_str("\n  ]\n}\n");
    std::fs::write(file, s).with_context(|| format!("writing {}", file.display()))
}

/// `v` as a script names it, from the script reader's table of `choices`.
fn word<T: PartialEq>(choices: &[(&'static str, T)], v: T) -> &'static str {
    choices.iter().find(|c| c.1 == v).map_or("", |c| c.0)
}

#[cfg(test)]
#[path = "../tests/app_render_mode.rs"]
mod tests;
