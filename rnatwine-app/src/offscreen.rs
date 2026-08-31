//! Headless rendering to a PNG, and GPU picking readback.
//!
//! This is the evidence path for step 4 of the renderer brief, and it doubles as
//! the app's screenshot feature. It shares [`crate::render::Renderer`] and
//! [`crate::build_draw::build`] with the interactive path, so a reference render
//! is evidence about the app rather than about a second, parallel implementation
//! that happens to draw something similar.
//!
//! # The 256-byte row alignment
//!
//! `copy_texture_to_buffer` requires `bytes_per_row` to be a multiple of 256.
//! For an RGBA8 target that means widths that are not multiples of 64 need a
//! padded staging buffer and a per-row copy on readback. Getting this wrong
//! produces an image that is progressively sheared — recognisable, which is why
//! it is easy to ship by accident.

use anyhow::{Context, Result};

use crate::wgpu;

use crate::build_draw::{self, ViewOptions};
use crate::render::{
    depth_attachment, DepthTarget, DrawData, Renderer, SphereMode, Uniforms, OFFSCREEN_FORMAT,
    PICK_FORMAT,
};
use rnatwine_run::camera::Camera;
use rnatwine_run::math::Mat4;
use rnatwine_run::scene::Scene;

/// wgpu's required row alignment for texture-to-buffer copies.
const COPY_ALIGN: u32 = 256;

fn padded_bytes_per_row(width: u32, bytes_per_pixel: u32) -> u32 {
    let unpadded = width * bytes_per_pixel;
    unpadded.div_ceil(COPY_ALIGN) * COPY_ALIGN
}

/// A device and queue with no surface, for headless work.
pub struct Headless {
    /// The wgpu device.
    pub device: wgpu::Device,
    /// Its queue.
    pub queue: wgpu::Queue,
    /// Backend the adapter resolved to, reported so a run on a software
    /// rasteriser is not mistaken for a run on Metal.
    pub backend: String,
    /// Adapter name.
    pub adapter_name: String,
}

impl Headless {
    /// Create a headless device, preferring a hardware adapter.
    ///
    /// # Errors
    /// If no adapter or device can be acquired.
    pub fn new() -> Result<Self> {
        // Metal on this machine; leaving it at PRIMARY rather than forcing
        // METAL keeps the same code working on a Linux CI box.
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
            backends: wgpu::Backends::PRIMARY,
            flags: wgpu::InstanceFlags::default(),
            memory_budget_thresholds: wgpu::MemoryBudgetThresholds::default(),
            backend_options: wgpu::BackendOptions::default(),
            display: None,
        });
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
            apply_limit_buckets: false,
        }))
        .context("no wgpu adapter available")?;
        let info = adapter.get_info();
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("rnatwine.headless"),
            required_features: wgpu::Features::empty(),
            required_limits: wgpu::Limits::default(),
            experimental_features: wgpu::ExperimentalFeatures::disabled(),
            memory_hints: wgpu::MemoryHints::default(),
            trace: wgpu::Trace::Off,
        }))
        .context("could not create a wgpu device")?;
        Ok(Self {
            device,
            queue,
            backend: format!("{:?}", info.backend),
            adapter_name: info.name,
        })
    }
}

/// An offscreen colour+depth target that can be read back as RGBA8.
pub struct OffscreenTarget {
    colour: wgpu::Texture,
    /// The colour view to render into.
    pub view: wgpu::TextureView,
    depth: DepthTarget,
    readback: wgpu::Buffer,
    /// Width in pixels.
    pub width: u32,
    /// Height in pixels.
    pub height: u32,
    padded_row: u32,
}

impl OffscreenTarget {
    /// Allocate a target of the given size.
    #[must_use]
    pub fn new(device: &wgpu::Device, width: u32, height: u32) -> Self {
        let (width, height) = (width.max(1), height.max(1));
        let colour = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("offscreen.colour"),
            size: wgpu::Extent3d {
                width,
                height,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: OFFSCREEN_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let view = colour.create_view(&wgpu::TextureViewDescriptor::default());
        let padded_row = padded_bytes_per_row(width, 4);
        let readback = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("offscreen.readback"),
            size: u64::from(padded_row) * u64::from(height),
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        Self {
            colour,
            view,
            depth: DepthTarget::new(device, width, height),
            readback,
            width,
            height,
            padded_row,
        }
    }

    /// Render `data` and return the image as tightly-packed RGBA8 rows.
    ///
    /// # Errors
    /// If the buffer mapping fails.
    pub fn render(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        renderer: &mut Renderer,
        data: &DrawData,
        uniforms: &Uniforms,
        clear: [f64; 3],
    ) -> Result<Vec<u8>> {
        renderer.upload(device, queue, data);
        renderer.set_uniforms(queue, uniforms);

        let mut enc =
            device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("off") });
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("offscreen.pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &self.view,
                    depth_slice: None,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color {
                            r: clear[0],
                            g: clear[1],
                            b: clear[2],
                            a: 1.0,
                        }),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: Some(depth_attachment(&self.depth.view)),
                timestamp_writes: None,
                occlusion_query_set: None,
                multiview_mask: None,
            });
            renderer.draw(&mut pass);
        }
        enc.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &self.colour,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &self.readback,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(self.padded_row),
                    rows_per_image: Some(self.height),
                },
            },
            wgpu::Extent3d {
                width: self.width,
                height: self.height,
                depth_or_array_layers: 1,
            },
        );
        queue.submit([enc.finish()]);

        let slice = self.readback.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        device
            .poll(wgpu::PollType::Wait {
                submission_index: None,
                timeout: None,
            })
            .map_err(|e| anyhow::anyhow!("device poll failed: {e:?}"))?;
        rx.recv()
            .context("map callback dropped")?
            .context("buffer map failed")?;

        // Un-pad. Every row of the staging buffer is `padded_row` bytes; the
        // image wants `width * 4`.
        let mapped = slice
            .get_mapped_range()
            .map_err(|e| anyhow::anyhow!("{e:?}"))?;
        let row = (self.width * 4) as usize;
        let mut out = Vec::with_capacity(row * self.height as usize);
        for y in 0..self.height as usize {
            let start = y * self.padded_row as usize;
            out.extend_from_slice(&mapped[start..start + row]);
        }
        drop(mapped);
        self.readback.unmap();
        Ok(out)
    }
}

/// Write tightly-packed RGBA8 rows to a PNG.
///
/// # Errors
/// On any IO or encoding failure.
pub fn write_png(path: &std::path::Path, rgba: &[u8], width: u32, height: u32) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).ok();
    }
    let file =
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), width, height);
    enc.set_color(png::ColorType::Rgba);
    enc.set_depth(png::BitDepth::Eight);
    // The offscreen target is Rgba8UnormSrgb, so the bytes read back are already
    // sRGB-encoded. Tagging the PNG sRGB makes a viewer display exactly what the
    // interactive window shows.
    enc.set_source_srgb(png::SrgbRenderingIntent::RelativeColorimetric);
    let mut w = enc.write_header().context("png header")?;
    w.write_image_data(rgba).context("png data")?;
    Ok(())
}

/// Render a scene to a PNG at the given path, framing it with a fresh camera.
///
/// Returns the pixel data as well, so a caller can assert on it without
/// re-reading the file.
///
/// # Errors
/// On device, render or IO failure.
pub fn render_scene_to_png(
    hl: &Headless,
    scene: &Scene,
    opts: &ViewOptions,
    path: &std::path::Path,
    width: u32,
    height: u32,
    camera: Option<&Camera>,
) -> Result<Vec<u8>> {
    let mut renderer = Renderer::new(&hl.device, OFFSCREEN_FORMAT, SphereMode::Impostor);
    let mut target = OffscreenTarget::new(&hl.device, width, height);
    let owned;
    let cam = match camera {
        Some(c) => c,
        None => {
            owned = Camera::framing(&scene.bounds, 42_f32.to_radians());
            &owned
        }
    };
    let aspect = width as f32 / height as f32;
    let radius = scene.bounds.radius();
    let u = Uniforms::new(
        &cam.view(),
        &cam.projection(aspect, radius),
        width as f32,
        height as f32,
    );
    let data = build_draw::build(scene, opts);
    let bg = rnatwine_run::colour::srgb_hex(rnatwine_run::colour::palette::BACKGROUND);
    let rgba = target.render(
        &hl.device,
        &hl.queue,
        &mut renderer,
        &data,
        &u,
        [f64::from(bg[0]), f64::from(bg[1]), f64::from(bg[2])],
    )?;
    write_png(path, &rgba, width, height)?;
    Ok(rgba)
}

/// A single-pixel GPU pick.
///
/// Renders the pick pass at full viewport size and reads back one pixel. Doing
/// the whole viewport rather than a 1x1 scissor keeps the pick geometry exactly
/// the geometry that was drawn — a scissored pass with a modified projection is
/// where "the highlight is one nucleotide off" comes from.
pub struct PickTarget {
    texture: wgpu::Texture,
    view: wgpu::TextureView,
    depth: DepthTarget,
    readback: wgpu::Buffer,
    width: u32,
    height: u32,
    padded_row: u32,
}

impl PickTarget {
    /// Allocate for a viewport size.
    #[must_use]
    pub fn new(device: &wgpu::Device, width: u32, height: u32) -> Self {
        let (width, height) = (width.max(1), height.max(1));
        let texture = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("pick.id"),
            size: wgpu::Extent3d {
                width,
                height,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: PICK_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let view = texture.create_view(&wgpu::TextureViewDescriptor::default());
        let padded_row = padded_bytes_per_row(width, 4);
        let readback = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("pick.readback"),
            size: u64::from(padded_row) * u64::from(height),
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        Self {
            texture,
            view,
            depth: DepthTarget::new(device, width, height),
            readback,
            width,
            height,
            padded_row,
        }
    }

    /// Resize if needed.
    pub fn ensure(&mut self, device: &wgpu::Device, width: u32, height: u32) {
        if (self.width, self.height) != (width.max(1), height.max(1)) {
            *self = Self::new(device, width, height);
        }
    }

    /// Render the id pass and read back the id at `(x, y)` in physical pixels.
    ///
    /// Returns `None` where nothing was drawn. Ids are stored offset by one in
    /// the shader so that zero can mean "nothing".
    ///
    /// # Errors
    /// On map or poll failure.
    pub fn pick(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        renderer: &Renderer,
        x: u32,
        y: u32,
    ) -> Result<Option<u32>> {
        if x >= self.width || y >= self.height {
            return Ok(None);
        }
        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("pick"),
        });
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("pick.pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &self.view,
                    depth_slice: None,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: Some(depth_attachment(&self.depth.view)),
                timestamp_writes: None,
                occlusion_query_set: None,
                multiview_mask: None,
            });
            renderer.draw_pick(&mut pass);
        }
        enc.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &self.texture,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &self.readback,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(self.padded_row),
                    rows_per_image: Some(self.height),
                },
            },
            wgpu::Extent3d {
                width: self.width,
                height: self.height,
                depth_or_array_layers: 1,
            },
        );
        queue.submit([enc.finish()]);

        let slice = self.readback.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        device
            .poll(wgpu::PollType::Wait {
                submission_index: None,
                timeout: None,
            })
            .map_err(|e| anyhow::anyhow!("device poll failed: {e:?}"))?;
        rx.recv()
            .context("map callback dropped")?
            .context("buffer map failed")?;

        let mapped = slice
            .get_mapped_range()
            .map_err(|e| anyhow::anyhow!("{e:?}"))?;
        let offset = y as usize * self.padded_row as usize + x as usize * 4;
        let id = u32::from_le_bytes(mapped[offset..offset + 4].try_into().unwrap());
        drop(mapped);
        self.readback.unmap();
        Ok(if id == 0 { None } else { Some(id - 1) })
    }
}

/// Projection helper for the headless renders: an orthographic camera framing
/// the scene, which makes two designs directly comparable in scale.
#[must_use]
pub fn ortho_projection(scene: &Scene, aspect: f32) -> Mat4 {
    let r = scene.bounds.radius();
    Mat4::orthographic(r * 1.1, aspect, 0.01, r * 8.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn row_padding_rounds_up_to_the_copy_alignment() {
        // Getting this wrong shears the image progressively — a recognisable
        // failure, and easy to ship because it only bites at widths that are not
        // multiples of 64.
        assert_eq!(padded_bytes_per_row(64, 4), 256);
        assert_eq!(padded_bytes_per_row(65, 4), 512);
        assert_eq!(padded_bytes_per_row(100, 4), 512);
        assert_eq!(padded_bytes_per_row(1, 4), 256);
        for w in [1u32, 7, 63, 64, 65, 320, 800, 1023, 1024] {
            let p = padded_bytes_per_row(w, 4);
            assert_eq!(p % COPY_ALIGN, 0, "width {w}");
            assert!(p >= w * 4, "width {w}: padded {p} < unpadded {}", w * 4);
        }
    }
}
