//! The wgpu layer: pipelines, instance buffers, the offscreen target and the
//! GPU pick buffer.
//!
//! Everything here is representation-agnostic — it knows about spheres,
//! cylinders and ids. What a sphere *means* is [`rnatwine_run::scene`]'s business.
//!
//! # Why impostors
//!
//! Two instanced paths are implemented and measured (`bench_instancing`):
//! ray-traced impostors (4 vertices per sphere, 14 per bond, analytic
//! intersection in the fragment shader) and instanced low-poly meshes. The
//! measurement is in PORT_LOG.md; the impostor path is the default because it
//! carries two orders of magnitude fewer vertices at the sizes that matter here
//! and, unlike a mesh, does not facet at close zoom. The mesh path is kept
//! rather than deleted so the comparison can be re-run when the hardware
//! changes.
//!
//! # Depth format
//!
//! `Depth32Float`. `Depth24Plus` is the more common choice, but the impostor
//! shaders write `frag_depth` explicitly and a 24-bit fixed-point target
//! quantises those writes visibly at the sphere-cylinder joints on the larger
//! designs, where the depth range spans ~36 nm.

use std::borrow::Cow;

use crate::wgpu;
use bytemuck::{Pod, Zeroable};
use wgpu::util::DeviceExt;

use rnatwine_run::math::Mat4;

/// The depth format used by every pipeline in this crate. See the module docs.
pub const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;

/// Texture format of the GPU pick target: a single `u32` per pixel.
pub const PICK_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::R32Uint;

/// Colour format for offscreen (headless) rendering.
///
/// `Rgba8UnormSrgb` so the shader's linear output is encoded on write, matching
/// what the interactive surface does. Reading back a non-sRGB target and writing
/// it into a PNG (which is sRGB by convention) is the classic way to produce a
/// render that is visibly darker than the one on screen.
pub const OFFSCREEN_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;

/// Camera and lighting block. **Layout must match `shaders/common.wgsl`'s
/// `Uniforms`** — see the contract comment there.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Uniforms {
    /// View matrix, column-major.
    pub view: [[f32; 4]; 4],
    /// Projection matrix.
    pub proj: [[f32; 4]; 4],
    /// Their product.
    pub view_proj: [[f32; 4]; 4],
    /// `(width, height, 1/width, 1/height)` in physical pixels.
    pub viewport: [f32; 4],
    /// View-space direction toward the light, `w` unused.
    pub light_dir: [f32; 4],
    /// `(ambient, 0, 0, 0)`.
    pub params: [f32; 4],
}

impl Uniforms {
    /// Build from a view and projection pair.
    #[must_use]
    pub fn new(view: &Mat4, proj: &Mat4, width: f32, height: f32) -> Self {
        Self {
            view: view.cols,
            proj: proj.cols,
            view_proj: proj.mul(view).cols,
            viewport: [width, height, 1.0 / width.max(1.0), 1.0 / height.max(1.0)],
            // Fixed in VIEW space, so the lighting does not swing around as the
            // camera orbits. A world-fixed light makes a rotating structure look
            // like it is changing colour, which competes with the ramp.
            light_dir: [0.35, 0.55, 0.76, 0.0],
            params: [0.28, 0.0, 0.0, 0.0],
        }
    }
}

/// One sphere instance. 32 bytes.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct SphereInstance {
    /// World-space centre, nm.
    pub centre: [f32; 3],
    /// Radius, nm.
    pub radius: f32,
    /// Linear RGB.
    pub colour: [f32; 3],
    /// Nucleotide index, for picking.
    pub id: u32,
}

/// One cylinder instance. 64 bytes: 12+4 (a, radius), 12+4 (b, pad),
/// 12+4 (colour_a, id_a), 12+4 (colour_b, id_b).
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct CylinderInstance {
    /// First endpoint, nm.
    pub a: [f32; 3],
    /// Radius, nm.
    pub radius: f32,
    /// Second endpoint, nm.
    pub b: [f32; 3],
    /// Padding to keep `colour_a` 16-byte aligned.
    pub _pad: f32,
    /// Colour at `a`.
    pub colour_a: [f32; 3],
    /// Nucleotide index at `a`.
    pub id_a: u32,
    /// Colour at `b`.
    pub colour_b: [f32; 3],
    /// Nucleotide index at `b`.
    pub id_b: u32,
}

const SPHERE_ATTRS: [wgpu::VertexAttribute; 4] = wgpu::vertex_attr_array![
    0 => Float32x3,  // centre
    1 => Float32,    // radius
    2 => Float32x3,  // colour
    3 => Uint32,     // id
];

const CYLINDER_ATTRS: [wgpu::VertexAttribute; 8] = wgpu::vertex_attr_array![
    0 => Float32x3,  // a
    1 => Float32,    // radius
    2 => Float32x3,  // b
    3 => Float32,    // pad
    4 => Float32x3,  // colour_a
    5 => Uint32,     // id_a
    6 => Float32x3,  // colour_b
    7 => Uint32,     // id_b
];

const MESH_VERT_ATTRS: [wgpu::VertexAttribute; 1] = wgpu::vertex_attr_array![0 => Float32x3];
const MESH_INST_ATTRS: [wgpu::VertexAttribute; 4] = wgpu::vertex_attr_array![
    1 => Float32x3,
    2 => Float32,
    3 => Float32x3,
    4 => Uint32,
];

fn sphere_layout() -> wgpu::VertexBufferLayout<'static> {
    wgpu::VertexBufferLayout {
        array_stride: std::mem::size_of::<SphereInstance>() as u64,
        step_mode: wgpu::VertexStepMode::Instance,
        attributes: &SPHERE_ATTRS,
    }
}

fn cylinder_layout() -> wgpu::VertexBufferLayout<'static> {
    wgpu::VertexBufferLayout {
        array_stride: std::mem::size_of::<CylinderInstance>() as u64,
        step_mode: wgpu::VertexStepMode::Instance,
        attributes: &CYLINDER_ATTRS,
    }
}

/// Which instancing strategy a [`Renderer`] uses for spheres.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SphereMode {
    /// Ray-traced billboard impostors. 4 vertices per sphere, exact silhouette.
    Impostor,
    /// Instanced icosphere mesh at the given subdivision level.
    Mesh(u32),
}

impl SphereMode {
    /// Label for the benchmark table.
    #[must_use]
    pub fn label(self) -> String {
        match self {
            Self::Impostor => "impostor".into(),
            Self::Mesh(s) => format!("mesh-sub{s}"),
        }
    }
}

/// A growable GPU buffer that reallocates only when it needs to grow.
///
/// Recreating the buffer every frame is the obvious implementation and it is
/// what makes an interactive recolour stutter at 2960 nucleotides: the colour is
/// in the instance data, so a recolour rewrites the whole buffer. Growing
/// geometrically and then only writing means a recolour is a `write_buffer` into
/// existing storage.
struct GrowBuffer {
    buffer: wgpu::Buffer,
    capacity: u64,
    label: &'static str,
    usage: wgpu::BufferUsages,
}

impl GrowBuffer {
    fn new(device: &wgpu::Device, label: &'static str, bytes: u64) -> Self {
        let capacity = bytes.max(256);
        Self {
            buffer: device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size: capacity,
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            }),
            capacity,
            label,
            usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
        }
    }

    fn upload<T: Pod>(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, data: &[T]) {
        let bytes: &[u8] = bytemuck::cast_slice(data);
        let need = (bytes.len() as u64).max(256);
        if need > self.capacity {
            // Geometric growth: a scene that grows by one bond must not
            // reallocate.
            self.capacity = need.next_power_of_two();
            self.buffer = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(self.label),
                size: self.capacity,
                usage: self.usage,
                mapped_at_creation: false,
            });
        }
        if !bytes.is_empty() {
            queue.write_buffer(&self.buffer, 0, bytes);
        }
    }
}

/// Instance data for one frame.
#[derive(Debug, Clone, Default)]
pub struct DrawData {
    /// Spheres, drawn first.
    pub spheres: Vec<SphereInstance>,
    /// Cylinders.
    pub cylinders: Vec<CylinderInstance>,
}

impl DrawData {
    /// Total instance count, for the benchmark and the stats panel.
    #[must_use]
    pub fn len(&self) -> usize {
        self.spheres.len() + self.cylinders.len()
    }

    /// Whether there is anything to draw.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.spheres.is_empty() && self.cylinders.is_empty()
    }
}

/// GPU resources: pipelines, bind group, instance buffers.
pub struct Renderer {
    uniform_buffer: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    sphere_impostor: wgpu::RenderPipeline,
    sphere_impostor_pick: wgpu::RenderPipeline,
    cylinder: wgpu::RenderPipeline,
    cylinder_pick: wgpu::RenderPipeline,
    sphere_mesh: Option<wgpu::RenderPipeline>,
    mesh_vertices: Option<wgpu::Buffer>,
    mesh_indices: Option<wgpu::Buffer>,
    mesh_index_count: u32,
    sphere_instances: GrowBuffer,
    cylinder_instances: GrowBuffer,
    n_spheres: u32,
    n_cylinders: u32,
    /// Which sphere path is active.
    pub mode: SphereMode,
}

fn shader_source(body: &str) -> Cow<'static, str> {
    // One definition of the uniform block, prepended to every shader. A second
    // copy that drifted from the Rust struct would produce a wrong picture
    // rather than a compile error, which is the worst kind of bug to have here.
    Cow::Owned(format!("{}\n{}", include_str!("shaders/common.wgsl"), body))
}

impl Renderer {
    /// Build every pipeline. `colour_format` is the target the interactive or
    /// offscreen pass writes to.
    #[must_use]
    pub fn new(
        device: &wgpu::Device,
        colour_format: wgpu::TextureFormat,
        mode: SphereMode,
    ) -> Self {
        let uniform_buffer = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("rnatwine.uniforms"),
            size: std::mem::size_of::<Uniforms>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("rnatwine.bgl"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });
        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("rnatwine.bg"),
            layout: &bgl,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: uniform_buffer.as_entire_binding(),
            }],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("rnatwine.layout"),
            // wgpu 30: entries are Option<&BindGroupLayout> (a None slot leaves
            // that set unbound) and push constants became `immediate_size`.
            bind_group_layouts: &[Some(&bgl)],
            immediate_size: 0,
        });

        let sph = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("sphere_impostor"),
            source: wgpu::ShaderSource::Wgsl(shader_source(include_str!(
                "shaders/sphere_impostor.wgsl"
            ))),
        });
        let cyl = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("cylinder_impostor"),
            source: wgpu::ShaderSource::Wgsl(shader_source(include_str!(
                "shaders/cylinder_impostor.wgsl"
            ))),
        });

        let depth = Some(wgpu::DepthStencilState {
            format: DEPTH_FORMAT,
            // wgpu 30 made both optional: None means "no depth write / no depth
            // test" rather than a default, so they must be stated explicitly.
            depth_write_enabled: Some(true),
            depth_compare: Some(wgpu::CompareFunction::Less),
            stencil: wgpu::StencilState::default(),
            bias: wgpu::DepthBiasState::default(),
        });

        // Culling is OFF for the impostor paths. The billboard quad and the
        // cylinder hull box are proxy geometry whose winding depends on the view
        // direction; back-face culling silently removes bonds seen from one
        // side, which looks like a topology bug and is not one.
        let primitive_strip = wgpu::PrimitiveState {
            topology: wgpu::PrimitiveTopology::TriangleStrip,
            cull_mode: None,
            ..Default::default()
        };

        let make = |label: &str,
                    module: &wgpu::ShaderModule,
                    vs: &str,
                    fs: &str,
                    inst: wgpu::VertexBufferLayout<'static>,
                    target: Option<wgpu::ColorTargetState>| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&layout),
                vertex: wgpu::VertexState {
                    module,
                    entry_point: Some(vs),
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                    buffers: &[Some(inst)],
                },
                primitive: primitive_strip,
                depth_stencil: depth.clone(),
                multisample: wgpu::MultisampleState::default(),
                fragment: Some(wgpu::FragmentState {
                    module,
                    entry_point: Some(fs),
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                    targets: &[target],
                }),
                multiview_mask: None,
                cache: None,
            })
        };

        let colour_target = Some(wgpu::ColorTargetState {
            format: colour_format,
            blend: None,
            write_mask: wgpu::ColorWrites::ALL,
        });
        let pick_target = Some(wgpu::ColorTargetState {
            format: PICK_FORMAT,
            blend: None,
            write_mask: wgpu::ColorWrites::ALL,
        });

        let sphere_impostor = make(
            "sphere.impostor",
            &sph,
            "vs_main",
            "fs_main",
            sphere_layout(),
            colour_target.clone(),
        );
        let sphere_impostor_pick = make(
            "sphere.impostor.pick",
            &sph,
            "vs_main",
            "fs_pick",
            sphere_layout(),
            pick_target.clone(),
        );
        let cylinder = make(
            "cylinder",
            &cyl,
            "vs_main",
            "fs_main",
            cylinder_layout(),
            colour_target.clone(),
        );
        let cylinder_pick = make(
            "cylinder.pick",
            &cyl,
            "vs_main",
            "fs_pick",
            cylinder_layout(),
            pick_target,
        );

        // The mesh path, built only when selected — compiling it always would
        // cost the icosphere upload on every startup for a path the default does
        // not use.
        let (sphere_mesh, mesh_vertices, mesh_indices, mesh_index_count) =
            if let SphereMode::Mesh(sub) = mode {
                let (verts, idx) = icosphere(sub);
                let m = device.create_shader_module(wgpu::ShaderModuleDescriptor {
                    label: Some("sphere_mesh"),
                    source: wgpu::ShaderSource::Wgsl(shader_source(include_str!(
                        "shaders/sphere_mesh.wgsl"
                    ))),
                });
                let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                    label: Some("sphere.mesh"),
                    layout: Some(&layout),
                    vertex: wgpu::VertexState {
                        module: &m,
                        entry_point: Some("vs_main"),
                        compilation_options: wgpu::PipelineCompilationOptions::default(),
                        buffers: &[
                            Some(wgpu::VertexBufferLayout {
                                array_stride: 12,
                                step_mode: wgpu::VertexStepMode::Vertex,
                                attributes: &MESH_VERT_ATTRS,
                            }),
                            Some(wgpu::VertexBufferLayout {
                                array_stride: std::mem::size_of::<SphereInstance>() as u64,
                                step_mode: wgpu::VertexStepMode::Instance,
                                attributes: &MESH_INST_ATTRS,
                            }),
                        ],
                    },
                    primitive: wgpu::PrimitiveState {
                        topology: wgpu::PrimitiveTopology::TriangleList,
                        cull_mode: Some(wgpu::Face::Back),
                        ..Default::default()
                    },
                    depth_stencil: depth.clone(),
                    multisample: wgpu::MultisampleState::default(),
                    fragment: Some(wgpu::FragmentState {
                        module: &m,
                        entry_point: Some("fs_main"),
                        compilation_options: wgpu::PipelineCompilationOptions::default(),
                        targets: &[colour_target],
                    }),
                    multiview_mask: None,
                    cache: None,
                });
                let vb = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("icosphere.v"),
                    contents: bytemuck::cast_slice(&verts),
                    usage: wgpu::BufferUsages::VERTEX,
                });
                let ib = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("icosphere.i"),
                    contents: bytemuck::cast_slice(&idx),
                    usage: wgpu::BufferUsages::INDEX,
                });
                (Some(pipeline), Some(vb), Some(ib), idx.len() as u32)
            } else {
                (None, None, None, 0)
            };

        Self {
            uniform_buffer,
            bind_group,
            sphere_impostor,
            sphere_impostor_pick,
            cylinder,
            cylinder_pick,
            sphere_mesh,
            mesh_vertices,
            mesh_indices,
            mesh_index_count,
            sphere_instances: GrowBuffer::new(device, "inst.sphere", 1 << 16),
            cylinder_instances: GrowBuffer::new(device, "inst.cylinder", 1 << 16),
            n_spheres: 0,
            n_cylinders: 0,
            mode,
        }
    }

    /// Upload instance data. Cheap to call every frame — the buffers only
    /// reallocate when the scene grows.
    pub fn upload(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, data: &DrawData) {
        self.sphere_instances.upload(device, queue, &data.spheres);
        self.cylinder_instances
            .upload(device, queue, &data.cylinders);
        self.n_spheres = data.spheres.len() as u32;
        self.n_cylinders = data.cylinders.len() as u32;
    }

    /// Update the camera block.
    pub fn set_uniforms(&self, queue: &wgpu::Queue, u: &Uniforms) {
        queue.write_buffer(&self.uniform_buffer, 0, bytemuck::bytes_of(u));
    }

    /// Record the colour pass. The render pass, its target and its depth buffer
    /// belong to the caller — the interactive path draws into egui's pass, the
    /// headless path into its own.
    // wgpu 30's `RenderPass<'encoder>` lifetime protects the CommandEncoder
    // only; the resource setters take independent lifetimes, so the pass does
    // not need to borrow the Renderer for its whole life. That matters here:
    // egui hands the paint callback a `RenderPass<'static>`, and a `&'a self`
    // binding would demand `'static` resources.
    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>) {
        pass.set_bind_group(0, &self.bind_group, &[]);

        // Cylinders first. They are the bulk of the picture and mostly opaque to
        // each other; drawing the spheres after lets the joints resolve by depth
        // rather than by draw order.
        if self.n_cylinders > 0 {
            pass.set_pipeline(&self.cylinder);
            pass.set_vertex_buffer(0, self.cylinder_instances.buffer.slice(..));
            pass.draw(0..14, 0..self.n_cylinders);
        }

        if self.n_spheres > 0 {
            match (self.mode, &self.sphere_mesh) {
                (SphereMode::Mesh(_), Some(p)) => {
                    let (Some(vb), Some(ib)) = (&self.mesh_vertices, &self.mesh_indices) else {
                        return;
                    };
                    pass.set_pipeline(p);
                    pass.set_vertex_buffer(0, vb.slice(..));
                    pass.set_vertex_buffer(1, self.sphere_instances.buffer.slice(..));
                    pass.set_index_buffer(ib.slice(..), wgpu::IndexFormat::Uint32);
                    pass.draw_indexed(0..self.mesh_index_count, 0, 0..self.n_spheres);
                }
                _ => {
                    pass.set_pipeline(&self.sphere_impostor);
                    pass.set_vertex_buffer(0, self.sphere_instances.buffer.slice(..));
                    pass.draw(0..4, 0..self.n_spheres);
                }
            }
        }
    }

    /// Record the pick pass, which writes nucleotide ids into an `R32Uint`
    /// target. Always uses the impostor geometry: the pick must agree with the
    /// picture pixel for pixel, and the impostor silhouette is the exact one.
    pub fn draw_pick(&self, pass: &mut wgpu::RenderPass<'_>) {
        pass.set_bind_group(0, &self.bind_group, &[]);
        if self.n_cylinders > 0 {
            pass.set_pipeline(&self.cylinder_pick);
            pass.set_vertex_buffer(0, self.cylinder_instances.buffer.slice(..));
            pass.draw(0..14, 0..self.n_cylinders);
        }
        if self.n_spheres > 0 {
            pass.set_pipeline(&self.sphere_impostor_pick);
            pass.set_vertex_buffer(0, self.sphere_instances.buffer.slice(..));
            pass.draw(0..4, 0..self.n_spheres);
        }
    }

    /// Vertices submitted for the current instance counts — the number the
    /// instancing comparison actually turns on.
    #[must_use]
    pub fn vertex_count(&self) -> u64 {
        let per_sphere = match self.mode {
            SphereMode::Impostor => 4,
            SphereMode::Mesh(_) => u64::from(self.mesh_index_count),
        };
        u64::from(self.n_spheres) * per_sphere + u64::from(self.n_cylinders) * 14
    }
}

/// A depth texture sized to a target.
pub struct DepthTarget {
    /// The view to attach.
    pub view: wgpu::TextureView,
    /// Its size, so a resize can be detected.
    pub size: (u32, u32),
}

impl DepthTarget {
    /// Create for a given size.
    #[must_use]
    pub fn new(device: &wgpu::Device, width: u32, height: u32) -> Self {
        let t = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("rnatwine.depth"),
            size: wgpu::Extent3d {
                width: width.max(1),
                height: height.max(1),
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: DEPTH_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
            view_formats: &[],
        });
        Self {
            view: t.create_view(&wgpu::TextureViewDescriptor::default()),
            size: (width.max(1), height.max(1)),
        }
    }

    /// Recreate if the size changed. Returns whether it did.
    pub fn ensure(&mut self, device: &wgpu::Device, width: u32, height: u32) -> bool {
        let want = (width.max(1), height.max(1));
        if self.size != want {
            *self = Self::new(device, want.0, want.1);
            true
        } else {
            false
        }
    }
}

/// A depth-clearing attachment for the given view.
#[must_use]
pub fn depth_attachment(view: &wgpu::TextureView) -> wgpu::RenderPassDepthStencilAttachment<'_> {
    wgpu::RenderPassDepthStencilAttachment {
        view,
        depth_ops: Some(wgpu::Operations {
            load: wgpu::LoadOp::Clear(1.0),
            store: wgpu::StoreOp::Store,
        }),
        stencil_ops: None,
    }
}

/// Unit icosphere at a subdivision level, as `(positions, indices)`.
///
/// Level 0 is the 20-face icosahedron; each level quadruples the face count.
/// Level 2 (320 faces, 960 indices) is the mesh path's default — below that a
/// sphere is visibly faceted at the radii used here.
#[must_use]
pub fn icosphere(subdivisions: u32) -> (Vec<[f32; 3]>, Vec<u32>) {
    let t = (1.0 + 5.0f32.sqrt()) / 2.0;
    let mut verts: Vec<[f32; 3]> = vec![
        [-1.0, t, 0.0],
        [1.0, t, 0.0],
        [-1.0, -t, 0.0],
        [1.0, -t, 0.0],
        [0.0, -1.0, t],
        [0.0, 1.0, t],
        [0.0, -1.0, -t],
        [0.0, 1.0, -t],
        [t, 0.0, -1.0],
        [t, 0.0, 1.0],
        [-t, 0.0, -1.0],
        [-t, 0.0, 1.0],
    ];
    for v in &mut verts {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        *v = [v[0] / n, v[1] / n, v[2] / n];
    }
    let mut faces: Vec<[u32; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];

    for _ in 0..subdivisions {
        let mut cache: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::new();
        let mut next: Vec<[u32; 3]> = Vec::with_capacity(faces.len() * 4);
        for f in &faces {
            let mut mid = [0u32; 3];
            for k in 0..3 {
                let (a, b) = (f[k], f[(k + 1) % 3]);
                let key = if a < b { (a, b) } else { (b, a) };
                mid[k] = *cache.entry(key).or_insert_with(|| {
                    let (pa, pb) = (verts[a as usize], verts[b as usize]);
                    let m = [
                        (pa[0] + pb[0]) * 0.5,
                        (pa[1] + pb[1]) * 0.5,
                        (pa[2] + pb[2]) * 0.5,
                    ];
                    let n = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
                    verts.push([m[0] / n, m[1] / n, m[2] / n]);
                    (verts.len() - 1) as u32
                });
            }
            next.push([f[0], mid[0], mid[2]]);
            next.push([f[1], mid[1], mid[0]]);
            next.push([f[2], mid[2], mid[1]]);
            next.push([mid[0], mid[1], mid[2]]);
        }
        faces = next;
    }

    let indices: Vec<u32> = faces.into_iter().flatten().collect();
    (verts, indices)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_block_matches_the_wgsl_layout_contract() {
        // 3 mat4 (192) + 3 vec4 (48) = 240 bytes, every member 16-B aligned.
        assert_eq!(std::mem::size_of::<Uniforms>(), 240);
        assert_eq!(std::mem::align_of::<Uniforms>() % 4, 0);
        // The shader source must actually declare the members this struct
        // provides — a silent drift here yields a wrong picture, not an error.
        let src = include_str!("shaders/common.wgsl");
        for member in [
            "view:",
            "proj:",
            "view_proj:",
            "viewport:",
            "light_dir:",
            "params:",
        ] {
            assert!(src.contains(member), "common.wgsl is missing `{member}`");
        }
    }

    #[test]
    fn instance_strides_match_their_vertex_attribute_layouts() {
        // The attribute offsets are generated by `vertex_attr_array!`, so the
        // check that matters is that the declared stride covers every attribute
        // and that the struct has no trailing padding the shader cannot see.
        assert_eq!(std::mem::size_of::<SphereInstance>(), 32);
        assert_eq!(std::mem::size_of::<CylinderInstance>(), 64);
        let s = sphere_layout();
        let last = s.attributes.last().unwrap();
        assert!(last.offset + 4 <= s.array_stride);
        let c = cylinder_layout();
        let last = c.attributes.last().unwrap();
        assert_eq!(
            last.offset + 4,
            c.array_stride,
            "cylinder stride has dead padding"
        );
    }

    #[test]
    fn instances_are_plain_old_data_with_no_padding_holes() {
        // `Pod` already forbids padding, but the explicit `_pad` field is easy to
        // drop in an edit and the failure is a garbled picture.
        let c = CylinderInstance {
            a: [1.0, 2.0, 3.0],
            radius: 0.1,
            b: [4.0, 5.0, 6.0],
            _pad: 0.0,
            colour_a: [1.0, 0.0, 0.0],
            id_a: 7,
            colour_b: [0.0, 1.0, 0.0],
            id_b: 9,
        };
        let bytes = bytemuck::bytes_of(&c);
        assert_eq!(bytes.len(), 64);
        // id_a follows colour_a at 32..44, so it sits at 44..48; id_b is the
        // last 4 bytes. These offsets are what CYLINDER_ATTRS declares, so a
        // mismatch here is a mismatch with the shader's `@location` bindings.
        assert_eq!(u32::from_ne_bytes(bytes[44..48].try_into().unwrap()), 7);
        assert_eq!(u32::from_ne_bytes(bytes[60..64].try_into().unwrap()), 9);
    }

    #[test]
    fn the_icosphere_is_a_closed_unit_sphere_at_every_subdivision() {
        for sub in 0..=3 {
            let (v, i) = icosphere(sub);
            assert_eq!(i.len() % 3, 0);
            assert_eq!(i.len() / 3, 20 * 4usize.pow(sub), "face count at sub {sub}");
            for p in &v {
                let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                assert!((n - 1.0).abs() < 1e-5, "vertex off the unit sphere: {n}");
            }
            // Every edge must be shared by exactly two faces, or the mesh has a
            // hole and back-face culling will show through it.
            let mut edges: std::collections::HashMap<(u32, u32), usize> =
                std::collections::HashMap::new();
            for f in i.chunks_exact(3) {
                for k in 0..3 {
                    let (a, b) = (f[k], f[(k + 1) % 3]);
                    let key = if a < b { (a, b) } else { (b, a) };
                    *edges.entry(key).or_default() += 1;
                }
            }
            assert!(
                edges.values().all(|&c| c == 2),
                "sub {sub}: mesh is not closed"
            );
        }
    }

    #[test]
    fn icosphere_faces_wind_outward() {
        // Back-face culling is ON for the mesh path, so inward-wound faces make
        // spheres render inside-out — which reads as a lighting bug.
        let (v, idx) = icosphere(1);
        for f in idx.chunks_exact(3) {
            let (a, b, c) = (v[f[0] as usize], v[f[1] as usize], v[f[2] as usize]);
            let ab = rnatwine_run::math::sub(b, a);
            let ac = rnatwine_run::math::sub(c, a);
            let n = rnatwine_run::math::cross(ab, ac);
            let centroid = [
                (a[0] + b[0] + c[0]) / 3.0,
                (a[1] + b[1] + c[1]) / 3.0,
                (a[2] + b[2] + c[2]) / 3.0,
            ];
            assert!(
                rnatwine_run::math::dot(n, centroid) > 0.0,
                "inward-facing triangle"
            );
        }
    }

    #[test]
    fn the_mesh_path_costs_orders_of_magnitude_more_vertices_than_the_impostor() {
        // The number behind the default. At 2960 nucleotides:
        let n = 2960u64;
        let impostor = n * 4;
        let (_, idx) = icosphere(2);
        let mesh = n * idx.len() as u64;
        assert_eq!(impostor, 11_840);
        assert_eq!(mesh, 2_841_600);
        assert!(mesh / impostor > 200, "ratio {}", mesh / impostor);
    }
}
