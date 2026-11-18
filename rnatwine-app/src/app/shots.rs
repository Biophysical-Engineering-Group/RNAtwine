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

use anyhow::{ensure, Result};
use egui::epaint::{ClippedPrimitive, ImageData, ImageDelta, Primitive, Vertex};
use egui::{Color32, TextureId, ThemePreference};

use super::{InspectPage, RnatwineApp, Step};
use crate::raster;
use crate::render::Uniforms;
use rnatwine_run::colour;

/// A texture egui has handed out: the font atlas, mostly.
struct Texture {
    size: [usize; 2],
    px: Vec<Color32>,
    /// Whether the picture repeats outside 0..1 (the twine tile) or stops at its edge.
    repeat: bool,
}

impl Texture {
    /// Write a whole image or a patch of one.
    fn set(&mut self, d: &ImageDelta) {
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

/// An opaque picture being painted: gamma-encoded RGB in 0..1, row by row.
struct Canvas {
    w: usize,
    h: usize,
    rgb: Vec<[f32; 3]>,
}

impl Canvas {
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
                let dst = &mut self.rgb[y * self.w + x];
                for k in 0..3 {
                    dst[k] = src[k] + dst[k] * (1.0 - src[3]);
                }
            }
        }
    }
}

/// The app, a context to draw it in, and the textures that context has handed out.
pub struct Shell {
    ctx: egui::Context,
    app: RnatwineApp,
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
    fn frame(&mut self) -> Vec<ClippedPrimitive> {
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
        let mut frame = eframe::Frame::_new_kittest();
        let app = &mut self.app;
        let out = self.ctx.run_ui(raw, |ui| eframe::App::ui(app, ui, &mut frame));
        for (id, deltas) in &out.textures_delta.set {
            let t = self.textures.entry(*id).or_insert(Texture {
                size: [0, 0],
                px: Vec::new(),
                repeat: false,
            });
            deltas.iter().for_each(|d| t.set(d));
        }
        self.ctx.tessellate(out.shapes, out.pixels_per_point)
    }

    /// Run frames until no worker is running, then a few more for the layout to settle.
    fn settle(&mut self) -> Vec<ClippedPrimitive> {
        loop {
            self.frame();
            let a = &self.app;
            let busy = a.job.is_some() || a.atomistic_job.is_some() || a.drawing.is_some();
            if !busy && a.flex_job.is_none() && !a.adjust.busy() {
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
        let px = |x: f32, max: usize| ((x * self.ppp).round().max(0.0) as usize).min(max);
        let (w, h) = (px(self.size[0], usize::MAX), px(self.size[1], usize::MAX));
        let mut c = Canvas { w, h, rgb: vec![[0.0; 3]; w * h] };
        for ClippedPrimitive { clip_rect: r, primitive } in prims {
            let clip = [px(r.min.x, w), px(r.min.y, h), px(r.max.x, w), px(r.max.y, h)];
            match primitive {
                Primitive::Mesh(m) => {
                    let Some(tex) = self.textures.get(&m.texture_id) else { continue };
                    for t in m.indices.as_chunks::<3>().0 {
                        let v = [0, 1, 2].map(|k| &m.vertices[t[k] as usize]);
                        c.triangle(v, tex, clip, self.ppp);
                    }
                }
                Primitive::Callback(cb) => self.paint_view(&mut c, cb.rect, clip),
            }
        }
        let rgba = c.rgb.iter().flat_map(|p| {
            let [r, g, b] = p.map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8);
            [r, g, b, 255]
        });
        raster::Image { width: w as u32, height: h as u32, rgba: rgba.collect() }
    }

    /// The 3D view where the app's paint callback sits, over the panel colour already there.
    fn paint_view(&self, c: &mut Canvas, rect: egui::Rect, clip: [usize; 4]) {
        let Some(l) = &self.app.loaded else { return };
        let cam = &self.app.camera;
        let proj = cam.projection(rect.aspect_ratio(), l.scene.bounds.radius());
        let u = Uniforms::new(&cam.view(), &proj, rect.width(), rect.height());
        let px = |x: f32| (x * self.ppp).round().max(0.0) as usize;
        let (x0, y0, w, h) = (px(rect.min.x), px(rect.min.y), px(rect.width()), px(rect.height()));
        if w == 0 || h == 0 || x0 >= c.w || y0 >= c.h {
            return;
        }
        let under = c.rgb[y0 * c.w + x0].map(|x| (x * 255.0).round() as u32);
        let bg = colour::srgb_hex((under[0] << 16) | (under[1] << 8) | under[2]);
        let img = raster::render(&self.app.draw, &u, w as u32, h as u32, bg);
        for y in y0.max(clip[1])..(y0 + h).min(clip[3]) {
            for x in x0.max(clip[0])..(x0 + w).min(clip[2]) {
                let s = &img.rgba[((y - y0) * w + (x - x0)) * 4..][..3];
                c.rgb[y * c.w + x] = [s[0], s[1], s[2]].map(|v| f32::from(v) / 255.0);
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
        (s.app.view_options, s.app.about) = (false, true);
        s.shot(&out.join(format!("9_about_{word}.png")))?;
        s.app.about = false;
    }
    s.app.step = Step::Inspect;
    // Every colour mode of the view, then the idle motion, on the relaxed design.
    s.ctx.set_theme(ThemePreference::Dark);
    for (k, m) in super::COLOUR_MENU.into_iter().enumerate() {
        s.app.view.colour_mode = m;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join(format!("10_colour_{k}.png")))?;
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
    // The loop handles at rest, under the pointer and pinned; then the twine style.
    for (theme, word) in themes {
        s.ctx.set_theme(theme);
        s.app.representation = super::Representation::Coarse;
        s.app.draw_state.mark_dirty();
        s.shot(&out.join(format!("12_handles_rest_{word}.png")))?;
        // The loop whose two handles are farthest apart on screen.
        let spots = s.app.handle_spots.clone();
        let far = |k: &usize| {
            let (key, p) = &spots[*k];
            spots.iter().filter(|x| &x.0 == key).map(|x| x.1.distance(*p)).fold(0.0, f32::max)
        };
        // A large design with no loop asking for attention has no handle to point at.
        if let Some(k) = (0..spots.len()).max_by(|a, b| far(a).total_cmp(&far(b))) {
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
        println!("relaxing ({word}): stage {:?}, gauge {:.2}", s.app.gauge.0, s.app.gauge.2);
        let img = s.paint(&prims);
        let path = out.join(format!("18_relaxing_{word}.png"));
        crate::offscreen::write_png(&path, &img.rgba, img.width, img.height)?;
        s.settle();
    }
    s.ctx.set_theme(ThemePreference::Dark);
    Ok(())
}

#[cfg(test)]
#[path = "../tests/app_shots.rs"]
mod tests;
