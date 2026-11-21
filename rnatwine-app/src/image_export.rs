//! The 3D view as an image, for the Export step and the render mode: the view as drawn,
//! through the renderer the view uses, on a GPU. It is drawn [`SUPERSAMPLE`] times finer
//! along each side and filtered down in linear light, so edges are smooth. The CPU
//! rasteriser ([`crate::raster`]) stands in when there is no GPU or the GPU path fails, and
//! draws the twine as plain tubes.
//!
//! Long-form notes: docs/app.md

use anyhow::Result;
use rnatwine_run::camera::Camera;

use crate::offscreen::OffscreenTarget;
use crate::render::{DrawData, Renderer, SphereMode, Uniforms, OFFSCREEN_FORMAT};
use crate::theme::ViewLight;
use crate::wgpu;

/// Samples along each side of an output pixel.
pub const SUPERSAMPLE: u32 = 2;

/// The sizes offered, as multiples of the view's size in points.
pub const SCALES: [u32; 3] = [1, 2, 4];

/// The image's size in pixels for a view of `w` x `h` points at `scale`, and the supersampling
/// that keeps the drawing within the device's largest texture side `max_side`. An image wider
/// than `max_side` is shrunk to it, keeping the view's shape.
#[must_use]
pub fn sizes(w: f32, h: f32, scale: u32, max_side: u32) -> ((u32, u32), u32) {
    let (w, h) = ((w * scale as f32).round().max(1.0), (h * scale as f32).round().max(1.0));
    let k = max_side as f32 / w.max(h);
    let out = match (k < 1.0, w >= h) {
        (false, _) => (w as u32, h as u32),
        (true, true) => (max_side, ((h * k).round() as u32).max(1)),
        (true, false) => (((w * k).round() as u32).max(1), max_side),
    };
    (out, supersample_within(out, SUPERSAMPLE, max_side))
}

/// The most samples along each side of a pixel, up to `want`, that keep an image of `size`
/// pixels within the device's largest texture side `max_side`.
#[must_use]
pub fn supersample_within(size: (u32, u32), want: u32, max_side: u32) -> u32 {
    (1..=want.max(1)).rev().find(|s| size.0.max(size.1) * s <= max_side).unwrap_or(1)
}

fn to_linear(c: u8) -> f32 {
    let c = f32::from(c) / 255.0;
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

fn to_srgb(l: f32) -> u8 {
    let l = l.clamp(0.0, 1.0);
    let c = if l <= 0.003_130_8 { 12.92 * l } else { 1.055 * l.powf(1.0 / 2.4) - 0.055 };
    (c * 255.0).round() as u8
}

/// `big`, sRGB RGBA8 rows of `w * ss` x `h * ss` pixels, filtered down to `w` x `h`: each
/// `ss` x `ss` block averaged in linear light, weighted by its alpha, so a transparent
/// ground does not darken the edges drawn over it.
#[must_use]
pub fn downsample(big: &[u8], w: u32, h: u32, ss: u32) -> Vec<u8> {
    let (w, h, ss) = (w as usize, h as usize, ss.max(1) as usize);
    let row = w * ss * 4;
    let lut: Vec<f32> = (0..=255u8).map(to_linear).collect();
    let mut out = Vec::with_capacity(w * h * 4);
    for y in 0..h {
        for x in 0..w {
            let (mut rgb, mut a) = ([0.0f32; 3], 0.0f32);
            for sy in 0..ss {
                for sx in 0..ss {
                    let p = (y * ss + sy) * row + (x * ss + sx) * 4;
                    let alpha = f32::from(big[p + 3]) / 255.0;
                    for k in 0..3 {
                        rgb[k] += lut[big[p + k] as usize] * alpha;
                    }
                    a += alpha;
                }
            }
            let n = (ss * ss) as f32;
            for c in rgb {
                out.push(if a > 0.0 { to_srgb(c / a) } else { 0 });
            }
            out.push((a / n * 255.0).round() as u8);
        }
    }
    out
}

/// The renderer and target the image is drawn with, kept between exports.
pub struct ImageGpu {
    renderer: Renderer,
    target: Option<OffscreenTarget>,
}

impl ImageGpu {
    /// A renderer for the offscreen format on `device`.
    #[must_use]
    pub fn new(device: &wgpu::Device) -> Self {
        Self {
            renderer: Renderer::new(device, OFFSCREEN_FORMAT, SphereMode::Impostor),
            target: None,
        }
    }

    /// Draw `data` under `uniforms` on `width` x `height` pixels cleared to `clear` (the
    /// ground as the window shows it, 0..1 a channel, and alpha): RGBA8 rows with the bytes
    /// the screen would show.
    ///
    /// # Errors
    /// When the readback fails.
    pub fn render(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        data: &DrawData,
        uniforms: &Uniforms,
        clear: [f64; 4],
        (width, height): (u32, u32),
    ) -> Result<Vec<u8>> {
        let fits = self.target.as_ref().is_some_and(|t| t.width == width && t.height == height);
        if !fits {
            self.target = Some(OffscreenTarget::new(device, width, height));
        }
        let target = self.target.as_mut().expect("made above");
        target.render_on(device, queue, &mut self.renderer, data, uniforms, clear)
    }
}

/// What an image of the view is drawn from: the drawing, the camera and lighting it is seen
/// with, the ground, and the size.
pub struct Request<'a> {
    pub data: &'a DrawData,
    pub camera: &'a Camera,
    /// The scene's radius, nm, which sets the depth range as the view's does.
    pub scene_radius: f32,
    pub light: &'a ViewLight,
    /// Lit for the dark ground, else the light one.
    pub dark: bool,
    /// The ground as the window shows it, 0..1 a channel.
    pub ground: [f32; 3],
    /// Leave the ground transparent: alpha 0 wherever nothing is drawn.
    pub transparent: bool,
    /// Pixels.
    pub size: (u32, u32),
    /// Samples along each side of a pixel.
    pub supersample: u32,
}

/// What drew an image.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Drawer {
    Gpu,
    /// The CPU rasteriser: the twine as plain tubes.
    Cpu,
}

impl Drawer {
    /// Its name in a manifest.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Gpu => "gpu",
            Self::Cpu => "cpu",
        }
    }
}

/// The uniforms `r` is drawn under at `pw` x `ph` pixels, as the view's paint callback builds
/// them.
#[must_use]
pub fn uniforms(r: &Request<'_>, pw: u32, ph: u32) -> Uniforms {
    let (w, h) = r.size;
    let proj = r.camera.projection(w as f32 / h as f32, r.scene_radius);
    r.light.apply(Uniforms::new(&r.camera.view(), &proj, pw as f32, ph as f32), r.dark)
}

/// Draw `r` as RGBA8 rows: on `gpu` (a device, its queue and the image renderer) when given,
/// else, or when the GPU path fails, on the CPU. Returns the rows, what drew them, and the
/// GPU's error when the CPU stood in for it.
pub fn draw(
    r: &Request<'_>,
    gpu: Option<(&wgpu::Device, &wgpu::Queue, &mut ImageGpu)>,
) -> (Vec<u8>, Drawer, Option<anyhow::Error>) {
    let (w, h) = r.size;
    let g = r.ground;
    let alpha = if r.transparent { 0.0 } else { 1.0 };
    let clear = [f64::from(g[0]), f64::from(g[1]), f64::from(g[2]), alpha];
    let mut failed = None;
    if let Some((device, queue, image)) = gpu {
        let ss =
            supersample_within(r.size, r.supersample, device.limits().max_texture_dimension_2d);
        let u = uniforms(r, w * ss, h * ss);
        match image.render(device, queue, r.data, &u, clear, (w * ss, h * ss)) {
            Ok(big) => return (downsample(&big, w, h, ss), Drawer::Gpu, None),
            Err(e) => failed = Some(e),
        }
    }
    let img = crate::raster::render_with(
        r.data,
        &uniforms(r, w, h),
        r.size,
        g,
        r.supersample,
        r.transparent,
    );
    (img.rgba, Drawer::Cpu, failed)
}

#[cfg(test)]
#[path = "tests/image_export.rs"]
mod tests;
