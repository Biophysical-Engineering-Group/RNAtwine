//! Pictures of the shell without a window: the app's egui pass is run headless, its output is
//! rasterised on the CPU, and the 3D view is drawn by [`crate::raster`] where the paint
//! callback sits. No GPU is used, so a picture shows the layout and the colours and says
//! nothing about the wgpu pipelines. Colours blend in gamma space on premultiplied values, as
//! egui's own backends do.
//!
//! Long-form notes: docs/app.md

use std::collections::HashMap;
use std::path::Path;
use std::time::Duration;

use anyhow::{ensure, Context, Result};
use egui::epaint::{ClippedPrimitive, ImageData, ImageDelta, Primitive, Vertex};
use egui::{Color32, TextureId, ThemePreference};

use super::capture::Summary;
use super::{InspectPage, RnatwineApp, Step};
use crate::raster;
use crate::render::Uniforms;

/// A texture egui has handed out: the font atlas, mostly.
#[derive(Default)]
pub(super) struct Texture {
    size: [usize; 2],
    px: Vec<Color32>,
    /// Whether the picture repeats outside 0..1 (the twine tile) or stops at its edge.
    repeat: bool,
}

impl Texture {
    /// Write a whole image or a patch of one.
    pub(super) fn set(&mut self, d: &ImageDelta) {
        let ImageData::Color(img) = &d.image;
        let [w, h] = img.size;
        match d.pos {
            None => {
                let repeat = d.options.wrap_mode == egui::TextureWrapMode::Repeat;
                *self = Self { size: img.size, px: img.pixels.clone(), repeat };
            }
            Some([x, y]) => {
                for row in 0..h {
                    let at = (y + row) * self.size[0] + x;
                    self.px[at..at + w].copy_from_slice(&img.pixels[row * w..(row + 1) * w]);
                }
            }
        }
    }

    /// Bilinear sample at a position in 0..1: premultiplied RGBA in 0..1.
    fn sample(&self, u: f32, v: f32) -> [f32; 4] {
        let [w, h] = self.size;
        let (x, y) = (u * w as f32 - 0.5, v * h as f32 - 0.5);
        let (x0, y0) = (x.floor(), y.floor());
        let (fx, fy) = (x - x0, y - y0);
        let at = |i: f32, j: f32| {
            let i = if self.repeat {
                (i as i64).rem_euclid(w as i64) as usize
            } else {
                (i.max(0.0) as usize).min(w - 1)
            };
            let j = (j.max(0.0) as usize).min(h - 1);
            self.px[j * w + i].to_array().map(|c| f32::from(c) / 255.0)
        };
        let (a, b) = (at(x0, y0), at(x0 + 1.0, y0));
        let (c, d) = (at(x0, y0 + 1.0), at(x0 + 1.0, y0 + 1.0));
        std::array::from_fn(|k| {
            (a[k] * (1.0 - fx) + b[k] * fx) * (1.0 - fy) + (c[k] * (1.0 - fx) + d[k] * fx) * fy
        })
    }
}

/// A picture being painted: gamma-encoded premultiplied RGBA in 0..1, row by row. The shell's
/// is opaque once its panels are painted; an overlay's starts clear.
pub(super) struct Canvas {
    pub(super) w: usize,
    pub(super) h: usize,
    pub(super) px: Vec<[f32; 4]>,
}

impl Canvas {
    /// A clear canvas of `w` x `h` pixels.
    pub(super) fn clear(w: usize, h: usize) -> Self {
        Self { w, h, px: vec![[0.0; 4]; w * h] }
    }

    /// Paint egui's tessellated output `prims`, at `ppp` pixels per point, with the textures
    /// it uses; a paint callback is left to `view`, given its rectangle and clip.
    pub(super) fn paint(
        &mut self,
        prims: &[ClippedPrimitive],
        textures: &HashMap<TextureId, Texture>,
        ppp: f32,
        mut view: impl FnMut(&mut Self, egui::Rect, [usize; 4]),
    ) {
        let (w, h) = (self.w, self.h);
        let px = |x: f32, max: usize| ((x * ppp).round().max(0.0) as usize).min(max);
        for ClippedPrimitive { clip_rect: r, primitive } in prims {
            let clip = [px(r.min.x, w), px(r.min.y, h), px(r.max.x, w), px(r.max.y, h)];
            match primitive {
                Primitive::Mesh(m) => {
                    let Some(tex) = textures.get(&m.texture_id) else { continue };
                    for t in m.indices.as_chunks::<3>().0 {
                        let v = [0, 1, 2].map(|k| &m.vertices[t[k] as usize]);
                        self.triangle(v, tex, clip, ppp);
                    }
                }
                Primitive::Callback(cb) => view(self, cb.rect, clip),
            }
        }
    }

    /// Fill one triangle of an egui mesh inside `clip` (x0, y0, x1, y1 in pixels).
    fn triangle(&mut self, mut v: [&Vertex; 3], tex: &Texture, clip: [usize; 4], ppp: f32) {
        let edge = |a: [f32; 2], b: [f32; 2], c: [f32; 2]| {
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        };
        let at = |v: &Vertex| [v.pos.x * ppp, v.pos.y * ppp];
        if edge(at(v[0]), at(v[1]), at(v[2])) < 0.0 {
            v.swap(1, 2);
        }
        let p = v.map(at);
        let area = edge(p[0], p[1], p[2]);
        if area <= 0.0 {
            return;
        }
        let lo = |k: usize| p.iter().map(|q| q[k]).fold(f32::MAX, f32::min).floor().max(0.0);
        let hi = |k: usize| p.iter().map(|q| q[k]).fold(f32::MIN, f32::max).ceil().max(0.0);
        let (x0, x1) = ((lo(0) as usize).max(clip[0]), (hi(0) as usize).min(clip[2]));
        let (y0, y1) = ((lo(1) as usize).max(clip[1]), (hi(1) as usize).min(clip[3]));
        // A pixel centre exactly on an edge two triangles share is painted by one of them:
        // the two walk the edge in opposite directions, and only one direction owns it.
        let owns = |a: [f32; 2], b: [f32; 2]| b[1] > a[1] || (b[1] == a[1] && b[0] < a[0]);
        let own = [owns(p[1], p[2]), owns(p[2], p[0]), owns(p[0], p[1])];
        let col = v.map(|v| v.color.to_array().map(|c| f32::from(c) / 255.0));
        for y in y0..y1 {
            for x in x0..x1 {
                let c = [x as f32 + 0.5, y as f32 + 0.5];
                let w = [edge(p[1], p[2], c), edge(p[2], p[0], c), edge(p[0], p[1], c)];
                if (0..3).any(|k| w[k] < 0.0 || (w[k] == 0.0 && !own[k])) {
                    continue;
                }
                let b = w.map(|x| x / area);
                let mix = |f: &dyn Fn(usize) -> f32| b[0] * f(0) + b[1] * f(1) + b[2] * f(2);
                let t = tex.sample(mix(&|k| v[k].uv.x), mix(&|k| v[k].uv.y));
                let src: [f32; 4] = std::array::from_fn(|k| mix(&|i| col[i][k]) * t[k]);
                let dst = &mut self.px[y * self.w + x];
                for k in 0..4 {
                    dst[k] = src[k] + dst[k] * (1.0 - src[3]);
                }
            }
        }
    }
}

/// The app, a context to draw it in, and the textures that context has handed out.
pub struct Shell {
    pub(super) ctx: egui::Context,
    pub(super) app: RnatwineApp,
    /// Window size in points, and pixels per point.
    size: [f32; 2],
    ppp: f32,
    time: f64,
    /// Pointer events for the next frame.
    events: Vec<egui::Event>,
    textures: HashMap<TextureId, Texture>,
}

impl Shell {
    /// An app with nothing open, in a window of `size` points at `ppp` pixels per point.
    #[must_use]
    pub fn new(size: [f32; 2], ppp: f32) -> Self {
        let ctx = egui::Context::default();
        ctx.set_theme(ThemePreference::Dark);
        crate::theme::install(&ctx);
        let (app, textures) = (RnatwineApp::blank(), HashMap::new());
        Self { ctx, app, size, ppp, time: 0.0, events: Vec::new(), textures }
    }

    /// Run one frame of the app, a quarter of a second after the last.
    pub(super) fn frame(&mut self) -> Vec<ClippedPrimitive> {
        let mut raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, self.size.into())),
            time: Some(self.time),
            ..Default::default()
        };
        if let Some(v) = raw.viewports.get_mut(&egui::ViewportId::ROOT) {
            v.native_pixels_per_point = Some(self.ppp);
        }
        raw.events.append(&mut self.events);
        self.time += 0.25;
        eframe::App::raw_input_hook(&mut self.app, &self.ctx, &mut raw);
        let mut frame = eframe::Frame::_new_kittest();
        let app = &mut self.app;
        let out = self.ctx.run_ui(raw, |ui| eframe::App::ui(app, ui, &mut frame));
        for (id, deltas) in &out.textures_delta.set {
            let t = self.textures.entry(*id).or_default();
            deltas.iter().for_each(|d| t.set(d));
        }
        self.ctx.tessellate(out.shapes, out.pixels_per_point)
    }

    /// Run frames until no worker is running, then a few more for the layout to settle.
    fn settle(&mut self) -> Vec<ClippedPrimitive> {
        loop {
            self.frame();
            if !self.app.working() {
                break;
            }
            std::thread::sleep(Duration::from_millis(50));
        }
        self.frame();
        self.frame();
        self.frame()
    }

    /// Paint one frame's output.
    fn paint(&self, prims: &[ClippedPrimitive]) -> raster::Image {
        let px = |x: f32| (x * self.ppp).round().max(0.0) as usize;
        let (w, h) = (px(self.size[0]), px(self.size[1]));
        let mut c = Canvas::clear(w, h);
        c.paint(prims, &self.textures, self.ppp, |c, rect, clip| self.paint_view(c, rect, clip));
        let rgba = c.px.iter().flat_map(|p| {
            let [r, g, b] = [p[0], p[1], p[2]].map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8);
            [r, g, b, 255]
        });
        raster::Image { width: w as u32, height: h as u32, rgba: rgba.collect() }
    }

    /// The 3D view where the app's paint callback sits, over the panel colour already there.
    fn paint_view(&self, c: &mut Canvas, rect: egui::Rect, clip: [usize; 4]) {
        let Some(l) = &self.app.loaded else { return };
        let cam = &self.app.camera;
        let proj = cam.projection(rect.aspect_ratio(), l.scene.bounds.radius());
        let dark = self.ctx.global_style().visuals.dark_mode;
        let u = self
            .app
            .view_light
            .apply(Uniforms::new(&cam.view(), &proj, rect.width(), rect.height()), dark);
        let px = |x: f32| (x * self.ppp).round().max(0.0) as usize;
        let (x0, y0, w, h) = (px(rect.min.x), px(rect.min.y), px(rect.width()), px(rect.height()));
        if w == 0 || h == 0 || x0 >= c.w || y0 >= c.h {
            return;
        }
        let bg = c.px[y0 * c.w + x0];
        let img = raster::render(&self.app.draw, &u, w as u32, h as u32, [bg[0], bg[1], bg[2]]);
        for y in y0.max(clip[1])..(y0 + h).min(clip[3]) {
            for x in x0.max(clip[0])..(x0 + w).min(clip[2]) {
                let s = &img.rgba[((y - y0) * w + (x - x0)) * 4..][..3];
                let [r, g, b] = [s[0], s[1], s[2]].map(|v| f32::from(v) / 255.0);
                c.px[y * c.w + x] = [r, g, b, 1.0];
            }
        }
    }

    /// Write a picture of the app as it stands, once its workers have finished.
    ///
    /// # Errors
    /// When the file cannot be written.
    pub fn shot(&mut self, path: &Path) -> Result<()> {
        let prims = self.settle();
        if self.app.side_overflow > 0.5 {
            let name = path.file_name().unwrap_or_default().to_string_lossy();
            println!(
                "OVERFLOW {name}: side panel contents {:.0} pt too wide",
                self.app.side_overflow
            );
        }
        let img = self.paint(&prims);
        crate::offscreen::write_png(path, &img.rgba, img.width, img.height)
    }
}

/// One picture per page, dark and light, into `out`: `design` is opened from the folder
/// `library`, and relaxed before the Inspect and Export pictures.
///
/// # Errors
/// When the design does not open or relax, or a picture cannot be written.
pub fn pages(library: &Path, design: &str, out: &Path, size: [f32; 2], ppp: f32) -> Result<()> {
    let themes = [(ThemePreference::Dark, "dark"), (ThemePreference::Light, "light")];
    let mut s = Shell::new(size, ppp);
    s.app.scan_folder(library, false);
    s.shot(&out.join("0_open_nothing_dark.png"))?;
    s.app.adopt_from_browser(design);
    s.settle();
    ensure!(s.app.loaded.is_some(), "{design} did not open: {}", s.app.status);
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.assemble_started = false;
        for (step, name) in
            [(Step::Open, "1_open"), (Step::Build, "2_build_start"), (Step::Build, "3_build_setup")]
        {
            s.app.step = step;
            s.shot(&out.join(format!("{name}_{word}.png")))?;
            s.app.assemble_started = step == Step::Build;
        }
    }
    s.app.start_relax();
    s.settle();
    ensure!(s.app.solved.is_some(), "{design} did not relax: {}", s.app.status);
    println!("{}", s.app.status);
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.step = Step::Inspect;
        for (page, name) in [
            (InspectPage::Results, "4_inspect_run"),
            (InspectPage::Runs, "5_inspect_runs"),
            (InspectPage::Experiment, "6_inspect_experiment"),
        ] {
            s.app.inspect = page;
            s.shot(&out.join(format!("{name}_{word}.png")))?;
        }
        s.app.inspect = InspectPage::Results;
        s.app.step = Step::Edit;
        s.shot(&out.join(format!("6_edit_{word}.png")))?;
        s.app.step = Step::Export;
        s.shot(&out.join(format!("7_export_{word}.png")))?;
        s.app.view_options = true;
        s.shot(&out.join(format!("8_view_options_{word}.png")))?;
        (s.app.view_options, s.app.camera_dialog) = (false, true);
        s.shot(&out.join(format!("8_camera_{word}.png")))?;
        (s.app.camera_dialog, s.app.about) = (false, true);
        s.shot(&out.join(format!("9_about_{word}.png")))?;
        s.app.about = false;
        // The lamp moved low on the left, the fill down and the rim and outline up.
        s.app.camera_dialog = true;
        let mut lamp = crate::theme::ViewLight {
            azimuth_deg: 165.0,
            elevation_deg: 25.0,
            ..Default::default()
        };
        (lamp.dark.ambient, lamp.dark.rim) = (0.16, 0.45);
        (lamp.light.ambient, lamp.light.edge) = (0.34, 0.85);
        s.app.view_light = lamp;
        s.shot(&out.join(format!("8_camera_lamp_{word}.png")))?;
        s.app.view_light = crate::theme::ViewLight::default();
        s.app.camera_dialog = false;
    }
    s.app.step = Step::Inspect;
    // Every colour mode of the view, then the idle motion, on the relaxed design.
    s.ctx.set_theme(ThemePreference::Dark);
    for (k, m) in super::COLOUR_MENU.into_iter().enumerate() {
        s.app.view.colour_mode = m;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join(format!("10_color_{k}.png")))?;
    }
    let Some(f) = s.app.flex_now() else {
        anyhow::bail!("no flexibility: {:?}", s.app.flex.as_ref().map(|f| f.1.as_ref().err()))
    };
    let mut r = f.spread.rmsf_nm.clone();
    r.sort_by(f64::total_cmp);
    println!(
        "flexibility: RMSF min {:.3}, median {:.3}, max {:.3} nm; {} modes kept; {:.1} s",
        r[0],
        r[r.len() / 2],
        r[r.len() - 1],
        f.modes.len(),
        f.secs
    );
    // The softest modes: stiffness, and the farthest any nucleotide swings at 310 K.
    let kt = rnatwine_core::solve::modes::KT_PN_NM;
    for (j, m) in f.modes.iter().take(rnatwine_run::breathe::MIXED_MAX).enumerate() {
        let reach =
            m.vector.as_chunks::<3>().0.iter().map(|v| v.iter().map(|x| x * x).sum::<f64>());
        let reach = reach.fold(0.0, f64::max).sqrt() * (kt / m.lambda).sqrt();
        println!("mode {j}: lambda {:.3e} pN/nm, farthest nucleotide {reach:.2} nm", m.lambda);
    }
    s.app.breathing = true;
    s.shot(&out.join("11_breathing.png"))?;
    let peak = s
        .app
        .breath_offsets
        .iter()
        .flatten()
        .map(|o| (o[0] * o[0] + o[1] * o[1] + o[2] * o[2]).sqrt())
        .fold(0.0, f32::max);
    println!("breathing: largest offset in the frame drawn {peak:.3} nm");
    s.app.breathing = false;
    // The comparison with a reference, when one is named: drawn over the model, then as colors.
    if let Some(p) = std::env::var_os("RNATWINE_SHOT_REFERENCE").map(std::path::PathBuf::from) {
        s.app.read_reference(p);
        s.settle();
        ensure!(s.app.exp_ref.is_some(), "the reference was not read: {}", s.app.status);
        s.app.inspect = InspectPage::Experiment;
        s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Uniform;
        s.app.draw_state.mark_dirty();
        s.settle();
        if let Some(c) = &s.app.exp_ref {
            if let Some((_, _, r)) = &c.result {
                match r {
                    Ok(r) => println!("compare: {}", r.lines().join(" | ")),
                    Err(e) => println!("compare failed: {e}"),
                }
            }
        }
        s.shot(&out.join("14_compare_overlay.png"))?;
        s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Reference;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join("14_compare_colors.png"))?;
        s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Displacement;
        s.app.exp_ref = None;
        s.app.draw_state.mark_dirty();
    }
    // The loop handles at rest, under the pointer and pinned; then the twine style.
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.representation = super::Representation::Coarse;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join(format!("12_handles_rest_{word}.png")))?;
        // The loop whose two handles are farthest apart on screen. A large design with no loop
        // asking for attention has no handle to point at.
        let spots = s.app.handle_spots.clone();
        if let Some(k) = s.app.farthest_handle() {
            s.events.push(egui::Event::PointerMoved(spots[k].1));
            s.shot(&out.join(format!("13_handles_hover_{word}.png")))?;
            s.events.push(egui::Event::PointerGone);
            s.app.pin_loop(&spots[k].0);
            s.shot(&out.join(format!("14_handles_pinned_{word}.png")))?;
            s.app.pin_loop(&spots[k].0);
        }
        // From far off the handles crowd each other and are drawn as dots.
        let near = s.app.camera.clone();
        for _ in 0..5 {
            s.app.camera.zoom_by(0.8);
        }
        s.shot(&out.join(format!("16_handles_far_{word}.png")))?;
        s.app.camera = near.clone();
        // Turned until the handles of the near side lie over those of the far side.
        s.app.camera.orbit(0.44, 0.06);
        s.shot(&out.join(format!("17_handles_turned_{word}.png")))?;
        s.app.camera = near;
        s.app.representation = super::Representation::Twine;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join(format!("15_twine_{word}.png")))?;
        // The twine's options, then its tube style.
        s.app.view_options = true;
        s.shot(&out.join(format!("15_twine_options_{word}.png")))?;
        s.app.view.plain_twine = true;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join(format!("15_twine_tube_{word}.png")))?;
        s.app.view.plain_twine = false;
        s.app.view_options = false;
        s.app.draw_state.mark_dirty();
        println!(
            "{word}: {} handles; twine style {} segments, {} rods",
            spots.len(),
            s.app.draw.twines.len(),
            s.app.draw.cylinders.len()
        );
    }
    s.app.representation = super::Representation::Coarse;
    s.ctx.set_theme(ThemePreference::Dark);
    // The twine model of the relaxed structure, as the Export page writes it.
    if let Some(l) = &s.app.loaded {
        let glb = out.join(format!("{design}.twine.glb"));
        let (v, t) = crate::twine_mesh::export(&glb, &l.scene, &s.app.view, true)?;
        println!(
            "twine model: {v} vertices, {t} triangles, {} bytes",
            std::fs::metadata(&glb)?.len()
        );
    }
    // The full-atom PDB of the relaxed structure, as the Export button writes it.
    let pdb = out.join(format!("{design}.pdb"));
    s.app.start_atomistic(super::AtomisticIntent::Export(pdb));
    s.settle();
    println!("{}", s.app.status);
    // A paired nucleotide near the middle of the view under the pointer, then clicked, in
    // each style, with its card; the full-atom view uses the atoms the export just built.
    s.app.step = Step::Inspect;
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        for (rep, name) in [
            (super::Representation::Coarse, "coarse"),
            (super::Representation::Twine, "twine"),
            (super::Representation::Atomistic, "atom"),
        ] {
            s.app.representation = rep;
            s.app.select_nt(None, None);
            s.settle();
            let Some((nt, at)) = front_paired(&s.app) else {
                println!("pick ({name}, {word}): no paired nucleotide in front near the middle");
                continue;
            };
            s.events.push(egui::Event::PointerMoved(at));
            s.shot(&out.join(format!("19_hover_{name}_{word}.png")))?;
            for pressed in [true, false] {
                s.events.push(egui::Event::PointerButton {
                    pos: at,
                    button: egui::PointerButton::Primary,
                    pressed,
                    modifiers: egui::Modifiers::default(),
                });
                s.frame();
            }
            s.events.push(egui::Event::PointerGone);
            s.shot(&out.join(format!("20_picked_{name}_{word}.png")))?;
            println!("pick ({name}, {word}): aimed at nt {nt}, selected {:?}", s.app.selection);
            if let Some(r) = s.app.nt_report.as_ref().filter(|_| word == "dark") {
                println!("  {r:?}");
            }
        }
    }
    s.app.select_nt(None, None);
    s.app.representation = super::Representation::Coarse;
    // A relax in progress, two seconds in: the bar, its stage and the ring turning.
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.step = Step::Build;
        s.app.start_relax();
        let began = std::time::Instant::now();
        let mut prims = s.frame();
        while s.app.job.is_some() && began.elapsed() < Duration::from_millis(2000) {
            std::thread::sleep(Duration::from_millis(50));
            prims = s.frame();
        }
        println!(
            "relaxing ({word}): stage {:?}, gauge {:.2}, run {:.2}",
            s.app.gauge.0, s.app.gauge.2, s.app.gauge.3
        );
        let img = s.paint(&prims);
        let path = out.join(format!("18_relaxing_{word}.png"));
        crate::offscreen::write_png(&path, &img.rgba, img.width, img.height)?;
        s.settle();
    }
    compare_runs(&mut s, out)?;
    s.ctx.set_theme(ThemePreference::Dark);
    Ok(())
}

/// The Edit step on `design` (opened from `library`) with an editing session started: one
/// picture with each nucleotide of `nts` selected, then one after a click on each loop
/// handle keyed in `handles`, into `out`.
///
/// # Errors
/// When the design does not open or a picture cannot be written.
pub fn edit(
    library: &Path,
    design: &str,
    out: &Path,
    size: [f32; 2],
    ppp: f32,
    nts: &[u32],
    handles: &[String],
) -> Result<()> {
    let mut s = Shell::new(size, ppp);
    s.app.scan_folder(library, false);
    s.app.adopt_from_browser(design);
    s.settle();
    ensure!(s.app.loaded.is_some(), "{design} did not open: {}", s.app.status);
    s.app.step = Step::Edit;
    s.settle();
    ensure!(s.app.begin_editing(), "no design open");
    s.settle();
    let say = |s: &Shell, what: &str| match &s.app.adjust.cell {
        Some(c) => println!("{what}: nt {}, slide {:?}, no slide {:?}", c.nt, c.slide, c.no_slide),
        None => println!("{what}: nothing described ({:?})", s.app.adjust.error),
    };
    for &nt in nts {
        s.app.select_nt(Some(nt), None);
        s.settle();
        say(&s, &format!("nt {nt}"));
        s.shot(&out.join(format!("edit_nt{nt}.png")))?;
    }
    for key in handles {
        s.app.select_nt(None, None);
        s.settle();
        let Some(k) = s.app.handle_spots.iter().position(|x| &x.0 == key) else {
            println!("handle {key}: not on screen");
            continue;
        };
        let at = s.app.handle_spots[k].1;
        s.events.push(egui::Event::PointerMoved(at));
        s.frame();
        for pressed in [true, false] {
            let button = egui::PointerButton::Primary;
            let modifiers = egui::Modifiers::default();
            s.events.push(egui::Event::PointerButton { pos: at, button, pressed, modifiers });
            s.frame();
        }
        s.events.push(egui::Event::PointerGone);
        s.settle();
        say(&s, &format!("handle {key} clicked (selected {:?})", s.app.selection));
        s.shot(&out.join(format!("edit_handle_{key}.png")))?;
    }
    Ok(())
}

/// Every shot of the capture script at `path` through the shell, as the app's capture mode
/// takes them ([`super::capture`]): each state put on screen and checked, and with `pictures`
/// pictured by the raster, into `out` with the same manifest and log. `only` keeps the shots
/// so named (a name given without its theme keeps both themes); empty keeps all.
///
/// # Errors
/// When the script is not valid, `out` cannot be written, or `only` names no shot.
pub fn script(path: &Path, out: &Path, only: &[String], pictures: bool) -> Result<Summary> {
    let mut script = super::capture::Script::load(path)?;
    if !only.is_empty() {
        let kept = |n: &str| {
            only.iter().any(|o| {
                n == o || n.strip_prefix(o.as_str()).is_some_and(|t| t == "-light" || t == "-dark")
            })
        };
        script.shots.retain(|s| kept(&s.name));
        ensure!(!script.shots.is_empty(), "no shot of {} is named {only:?}", path.display());
    }
    let w = script.window;
    let mut s = Shell::new([w.width, w.height], w.ppp);
    let r = super::capture::Runner::new(script, out, false)?;
    s.app.capture = Some(Box::new(if pictures { r } else { r.without_pictures() }));
    loop {
        let prims = s.frame();
        let r = s.app.capture.as_mut().context("the capture runner is gone")?;
        if let Some(p) = r.take_paint() {
            let img = s.paint(&prims);
            crate::offscreen::write_png(&p, &img.rgba, img.width, img.height)?;
        }
        if let Some(r) = s.app.capture.as_ref().filter(|r| r.finished()) {
            return Ok(r.summary());
        }
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// Compare with another run of this session: a relax at twice the curl scale against the first
/// run, drawn over it and as colors; then the first run put on screen, compared in its turn.
fn compare_runs(s: &mut Shell, out: &Path) -> Result<()> {
    let say = |s: &Shell, what: &str| match s.app.exp_ref.as_ref().and_then(|c| c.result.as_ref()) {
        Some((run, _, Ok(r))) => {
            println!("compare {what}: model run #{run}: {}", r.lines().join(" | "))
        }
        Some((run, _, Err(e))) => println!("compare {what}: model run #{run} failed: {e}"),
        None => println!("compare {what}: no result"),
    };
    let Some(first) = s.app.history.entries().first().map(|e| e.id) else {
        anyhow::bail!("no run to compare with");
    };
    let curl = s.app.flags.curl_scale;
    s.app.flags.curl_scale = 2.0 * curl;
    s.app.start_relax();
    s.settle();
    s.app.flags.curl_scale = curl;
    let Some(now) = s.app.compared_run() else { anyhow::bail!("no relaxed run on screen") };
    println!("{}", s.app.status);
    s.app.step = Step::Inspect;
    s.app.inspect = InspectPage::Experiment;
    s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Uniform;
    s.app.compare_with_run(first);
    s.settle();
    say(s, &format!("run #{now} vs run #{first}"));
    println!("overlay at first: {}", s.app.exp_ref.as_ref().is_some_and(|c| c.overlay));
    if let Some(c) = s.app.exp_ref.as_mut() {
        c.overlay = true;
    }
    for (theme, word) in [(ThemePreference::Dark, "dark"), (ThemePreference::Light, "light")] {
        s.ctx.set_theme(theme);
        s.shot(&out.join(format!("21_compare_run_{word}.png")))?;
    }
    s.ctx.set_theme(ThemePreference::Dark);
    // The colors with the trace off, as a run is first shown: it lies over the model.
    if let Some(c) = s.app.exp_ref.as_mut() {
        c.overlay = false;
    }
    s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Reference;
    s.app.draw_state.mark_dirty();
    s.shot(&out.join("21_compare_run_colors.png"))?;
    println!("caption: {}", s.app.reference_caption());
    // The first run on screen: the comparison follows it, against itself and then the other.
    s.app.show_run(first);
    s.settle();
    say(s, &format!("run #{first} vs run #{first}"));
    s.app.compare_with_run(now);
    s.settle();
    say(s, &format!("run #{first} vs run #{now}"));
    s.shot(&out.join("21_compare_run_swapped.png"))?;
    s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Displacement;
    s.app.exp_ref = None;
    s.app.draw_state.mark_dirty();
    Ok(())
}

/// The Open page, then the Export page with three runs of `design` (opened from `library`)
/// relaxed under different stiffnesses: the latest on screen, then an earlier one on its own
/// restored model; then a saved run opened from its run file, here and in a new session. Each
/// run's relaxed .dat is written as the latest, and the earlier run's again from its restored
/// model; the two are compared.
///
/// # Errors
/// When the design does not open or relax, or a picture or file cannot be written.
pub fn runs(library: &Path, design: &str, out: &Path, size: [f32; 2], ppp: f32) -> Result<()> {
    use rnatwine_core::config::Flags;
    use rnatwine_run::open::run_file_name;
    let themes = [(ThemePreference::Dark, "dark"), (ThemePreference::Light, "light")];
    let mut s = Shell::new(size, ppp);
    s.app.scan_folder(library, false);
    s.app.adopt_from_browser(design);
    s.settle();
    ensure!(s.app.loaded.is_some(), "{design} did not open: {}", s.app.status);
    s.app.step = Step::Open;
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.shot(&out.join(format!("runs_1_open_{word}.png")))?;
    }
    s.ctx.set_theme(ThemePreference::Dark);
    let adopted = Flags::adopted();
    let arms = [
        adopted.clone(),
        Flags { k_stack_scale: 0.5 * adopted.k_stack_scale, ..adopted.clone() },
        Flags { curl_scale: 0.5 * adopted.curl_scale, ..adopted.clone() },
    ];
    let dat = |s: &Shell, name: String| -> Result<Vec<u8>> {
        let p = out.join(name);
        let run = s.app.export_parts().ok_or_else(|| anyhow::anyhow!("no run to export"))?;
        rnatwine_run::session::write_relaxed_dat_of(run, &p)?;
        Ok(std::fs::read(p)?)
    };
    let mut latest = Vec::new();
    for (k, f) in arms.into_iter().enumerate() {
        s.app.flags = f;
        s.app.start_relax();
        s.settle();
        let Some(e) = s.app.history.latest().filter(|_| s.app.history.len() == k + 1) else {
            anyhow::bail!("{design} did not relax: {}", s.app.status);
        };
        let r = &e.report;
        println!(
            "run #{}: {}; E {:.6}, {}, {} hard clash(es), loops formed {}/{}",
            e.id,
            e.arm,
            r.energy_final,
            r.termination_label(),
            r.n_clashes_045,
            r.kl_formed_n(),
            r.kl_total()
        );
        latest.push((e.id, dat(&s, format!("check_run{}_latest.dat", e.id))?));
    }
    s.app.flags = adopted;
    let (first, earlier) = (latest[0].0, latest[1].0);
    s.app
        .save_run_to(first, &out.join(run_file_name(design, first)))
        .map_err(anyhow::Error::msg)?;
    s.app.step = Step::Export;
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.shot(&out.join(format!("runs_2_export_latest_{word}.png")))?;
    }
    // An earlier run on screen: shown, and exported, on its own restored model.
    s.app.show_run(earlier);
    s.settle();
    println!("{}", s.app.status);
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.shot(&out.join(format!("runs_3_export_earlier_{word}.png")))?;
    }
    let again = dat(&s, format!("check_run{earlier}_earlier.dat"))?;
    println!(
        "run #{earlier}'s relaxed .dat from its restored model is byte-identical to the one \
         written when it was the latest: {}",
        again == latest[1].1
    );
    // A saved run opened from its run file: in this session, then in a new one.
    let file = out.join(run_file_name(design, earlier));
    s.app.save_run_to(earlier, &file).map_err(anyhow::Error::msg)?;
    let t0 = std::time::Instant::now();
    s.app.open_path(&file);
    s.settle();
    println!("this session ({:.1} s): {}", t0.elapsed().as_secs_f64(), s.app.status);
    s.ctx.set_theme(ThemePreference::Dark);
    s.app.step = Step::Export;
    s.shot(&out.join("runs_4_export_opened_dark.png"))?;
    let mut fresh = Shell::new(size, ppp);
    let t0 = std::time::Instant::now();
    fresh.app.open_path(&file);
    fresh.settle();
    println!("new session ({:.1} s): {}", t0.elapsed().as_secs_f64(), fresh.app.status);
    fresh.app.step = Step::Export;
    fresh.shot(&out.join("runs_5_opened_new_session_dark.png"))?;
    Ok(())
}

/// The Build step's start screen and its From runs card with the block config `config` loaded
/// (its design opened from the blocks' runs), then placed, dark and light, into `out`. With `relax` the blocks are
/// relaxed through the card, a picture taken a few seconds in and of the result, and the run's
/// numbers printed.
///
/// # Errors
/// When the config does not load, the blocks are not placed or relaxed, or a picture cannot
/// be written.
pub fn blocks(config: &Path, out: &Path, size: [f32; 2], ppp: f32, relax: bool) -> Result<()> {
    let themes = [(ThemePreference::Dark, "dark"), (ThemePreference::Light, "light")];
    let mut s = Shell::new(size, ppp);
    s.app.load_config_from(config);
    ensure!(s.app.load_error.is_none(), "{}: {:?}", config.display(), s.app.load_error);
    s.settle();
    println!("{}", s.app.status);
    // The Build step's start screen, the From runs card among the setups.
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.assemble_started = false;
        s.shot(&out.join(format!("blocks_0_build_start_{word}.png")))?;
    }
    s.app.assemble_started = true;
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.shot(&out.join(format!("blocks_1_loaded_{word}.png")))?;
    }
    let t0 = std::time::Instant::now();
    s.app.place_blocks(false);
    s.settle();
    let placed = s.app.blocks.placed.as_ref().with_context(|| {
        format!("not placed: {}", s.app.blocks.error.clone().unwrap_or_default())
    })?;
    println!("placed in {:.1} s: {}", t0.elapsed().as_secs_f64(), s.app.status);
    println!("{}", super::blocks_card::placement_summary(&placed.start));
    for line in placed.start.lines() {
        println!("  {line}");
    }
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.shot(&out.join(format!("blocks_2_placed_{word}.png")))?;
    }
    // Strain at the start: the block joins left apart pull hardest.
    s.ctx.set_theme(ThemePreference::Dark);
    let mode = s.app.view.colour_mode;
    s.app.view.colour_mode = rnatwine_run::scene::ColourMode::Strain;
    s.app.draw_state.mark_dirty();
    s.shot(&out.join("blocks_2_placed_strain_dark.png"))?;
    s.app.view.colour_mode = mode;
    s.app.draw_state.mark_dirty();
    if !relax {
        return Ok(());
    }
    s.ctx.set_theme(ThemePreference::Dark);
    let t0 = std::time::Instant::now();
    s.app.start_relax();
    ensure!(s.app.job.is_some(), "not relaxed: {:?} {:?}", s.app.blocks.error, s.app.load_error);
    println!("{}", s.app.status);
    let mut prims = s.frame();
    while s.app.job.is_some() && t0.elapsed() < Duration::from_secs(6) {
        std::thread::sleep(Duration::from_millis(50));
        prims = s.frame();
    }
    println!("{:.1} s in: {}", t0.elapsed().as_secs_f64(), s.app.status);
    let img = s.paint(&prims);
    let path = out.join("blocks_3_relaxing_dark.png");
    crate::offscreen::write_png(&path, &img.rgba, img.width, img.height)?;
    while s.app.job.is_some() {
        std::thread::sleep(Duration::from_millis(100));
        s.frame();
    }
    let wall = t0.elapsed().as_secs_f64();
    let e = s.app.history.latest().context("no run")?;
    let r = &e.report;
    let worst = |f: fn(&rnatwine_core::analysis::report::KlDetail) -> f64| {
        r.kl.iter().map(f).fold(0.0_f64, f64::max)
    };
    println!(
        "run #{}: E {:.6}, {}, {} hard clash(es), KL formed {}/{} (worst gap {:.3} A, worst \
         twist error {:.3} deg); solve {:.1} s, wall {wall:.1} s from Relax",
        e.id,
        r.energy_final,
        r.termination_label(),
        r.n_clashes_045,
        r.kl_formed_n(),
        r.kl_total(),
        worst(|k| k.gap_ang),
        worst(|k| k.twist_error_deg),
        e.solve_s
    );
    for k in r.kl.iter().filter(|k| k.key.contains("->")) {
        println!(
            "  {:<10} gap {:.3} A  twist error {:.3} deg  {}",
            k.key,
            k.gap_ang,
            k.twist_error_deg,
            if k.formed { "formed" } else { "not formed" }
        );
    }
    println!("{}", s.app.status);
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.step = Step::Build;
        s.shot(&out.join(format!("blocks_4_relaxed_build_{word}.png")))?;
    }
    s.ctx.set_theme(ThemePreference::Dark);
    Ok(())
}

/// A paired nucleotide that a click at its drawn center picks, nearest the middle of the view,
/// and where that is, points; never under a loop handle, where a click pins the loop.
pub(crate) fn front_paired(app: &RnatwineApp) -> Option<(u32, egui::Pos2)> {
    let l = app.loaded.as_ref()?;
    let rect = app.view_rect;
    let n = u32::try_from(l.scene.n_nt).ok()?;
    (0..n)
        .filter(|&i| rnatwine_run::scene::pair_partner(&l.scene.bonds, i as usize).is_some())
        .filter_map(|i| {
            let (at, _) = app.on_screen(app.drawn_at(i)?, 0.1, rect)?;
            let clear = crate::handles::under(&app.handle_spots, at).is_none();
            (clear && app.pick_at(at, rect)?.0 == i).then_some((i, at))
        })
        .min_by(|a, b| a.1.distance(rect.center()).total_cmp(&b.1.distance(rect.center())))
}

#[cfg(test)]
#[path = "../tests/app_shots.rs"]
mod tests;
