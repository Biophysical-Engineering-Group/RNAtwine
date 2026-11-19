//! The Export step's image: the 3D view as drawn, at a multiple of its size, through the
//! renderer the view uses, on the app's own GPU. It is drawn [`SUPERSAMPLE`] times finer
//! along each side and filtered down in linear light, so edges are smooth. The CPU
//! rasteriser ([`crate::raster`]) stands in when the GPU path fails.
//!
//! Long-form notes: docs/app.md

use anyhow::Result;

use crate::offscreen::OffscreenTarget;
use crate::render::{DrawData, Renderer, SphereMode, Uniforms, OFFSCREEN_FORMAT};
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
    let ss = (1..=SUPERSAMPLE).rev().find(|s| out.0.max(out.1) * s <= max_side).unwrap_or(1);
    (out, ss)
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

#[cfg(test)]
#[path = "tests/image_export.rs"]
mod tests;
