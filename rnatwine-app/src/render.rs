//! GPU layer: pipelines, instance buffers, offscreen target, pick buffer. Knows spheres,
//! cylinders and ids only; meaning lives in `rnatwine_run::scene`.
//!
//! Spheres default to ray-traced impostors (4 verts/sphere, 14/bond, analytic intersection
//! in the fragment shader; an instanced mesh path via [`SphereMode`]). Depth is
//! `Depth32Float`: impostors write `frag_depth`, which a 24-bit target visibly quantises.
//!
//! Long-form notes: docs/app.md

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
/// `Rgba8Unorm`, as the window's surface: egui-wgpu picks `Rgba8Unorm` or `Bgra8Unorm` for it,
/// never an sRGB format, so the shaders' output is stored as it is and an offscreen image has
/// the bytes the screen shows. An sRGB target would encode that output a second time and the
/// picture would come out paler and flatter than the view.
pub const OFFSCREEN_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8Unorm;

/// The view-space direction toward the light the view has always had: from the upper right,
/// in front (about 57 degrees round from the right and 50 up toward the viewer).
pub const LIGHT_DIR: [f32; 3] = [0.35, 0.55, 0.76];

/// Camera and lighting block. Layout must match `shaders/common.wgsl`'s `Uniforms` (see contract comment there).
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Uniforms {
    /// View matrix, column-major.
    pub view: [[f32; 4]; 4],
    pub proj: [[f32; 4]; 4],
    /// Their product.
    pub view_proj: [[f32; 4]; 4],
    /// `(width, height, 1/width, 1/height)` in physical pixels.
    pub viewport: [f32; 4],
    /// View-space direction toward the light, `w` unused.
    pub light_dir: [f32; 4],
    /// `(ambient, rim, edge, 0)`: [`Lighting`]'s three terms.
    pub params: [f32; 4],
}

/// How the model is lit for the ground it is drawn on: the share of light that reaches the
/// side turned away, a rim of light added at the outline, and a darkening of the outline.
///
/// On a dark ground a lit outline lifts the model off the ground. On a light ground the same
/// outline melts into it and the side turned away reads as mud, so there the side turned away
/// gets more light and the outline is darkened instead, as a pen line would draw it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lighting {
    /// Share of the light reaching a surface turned away from it, 0..1.
    pub ambient: f32,
    /// Light added at the outline (a rim), 0..1.
    pub rim: f32,
    /// Share of its color the outline loses, 0..1.
    pub edge: f32,
}

impl Lighting {
    /// For the dark ground: the lighting the view has always had.
    pub const DARK_GROUND: Self = Self { ambient: 0.28, rim: 0.18, edge: 0.0 };
    /// For the light ground: brighter shadows and a drawn outline, no rim.
    pub const LIGHT_GROUND: Self = Self { ambient: 0.46, rim: 0.0, edge: 0.62 };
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
            // Fixed in VIEW space so the lighting does not swing as the camera
            // orbits; a world-fixed light would make a rotating structure appear
            // to change colour.
            light_dir: [LIGHT_DIR[0], LIGHT_DIR[1], LIGHT_DIR[2], 0.0],
            params: [0.0; 4],
        }
        .lit(Lighting::DARK_GROUND)
    }

    /// These uniforms under `l`.
    #[must_use]
    pub fn lit(mut self, l: Lighting) -> Self {
        self.params = [l.ambient, l.rim, l.edge, 0.0];
        self
    }
}

/// One sphere instance. 32 bytes.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct SphereInstance {
    /// World-space center, nm.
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
    pub colour_a: [f32; 3],
    /// Nucleotide index at `a`.
    pub id_a: u32,
    pub colour_b: [f32; 3],
    /// Nucleotide index at `b`.
    pub id_b: u32,
}

/// One twine segment: a capsule of a strand's tube, shaded as laid twine (`twine_impostor.wgsl`).
/// 96 bytes, six `vec4`: (a, radius), (b, s_a), (colour_a, s_b), (colour_b, -), (n_a, -),
/// (n_b, -). `s` is arc length along the strand and `n` the normal of a frame carried along
/// it without twist, so the pattern runs unbroken from one segment to the next.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct TwineInstance {
    pub a: [f32; 3],
    pub radius: f32,
    pub b: [f32; 3],
    pub s_a: f32,
    pub colour_a: [f32; 3],
    pub s_b: f32,
    pub colour_b: [f32; 3],
    pub _pad0: f32,
    pub n_a: [f32; 3],
    pub _pad1: f32,
    pub n_b: [f32; 3],
    pub _pad2: f32,
}

impl TwineInstance {
    /// The segment as a plain capsule: a tube from `a` to `b` and a ball at each end, in the
    /// segment's colors. How the CPU rasteriser draws a twine segment, and the twine view's
    /// plain tubes ([`crate::build_draw::ViewOptions::plain_twine`]).
    #[must_use]
    pub fn capsule(&self) -> (CylinderInstance, [SphereInstance; 2]) {
        let ball =
            |centre, colour| SphereInstance { centre, radius: self.radius, colour, id: u32::MAX };
        (
            CylinderInstance {
                a: self.a,
                radius: self.radius,
                b: self.b,
                _pad: 0.0,
                colour_a: self.colour_a,
                id_a: u32::MAX,
                colour_b: self.colour_b,
                id_b: u32::MAX,
            },
            [ball(self.a, self.colour_a), ball(self.b, self.colour_b)],
        )
    }
}

const TWINE_ATTRS: [wgpu::VertexAttribute; 6] = wgpu::vertex_attr_array![
    0 => Float32x4,
    1 => Float32x4,
    2 => Float32x4,
    3 => Float32x4,
    4 => Float32x4,
    5 => Float32x4,
];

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

fn twine_layout() -> wgpu::VertexBufferLayout<'static> {
    wgpu::VertexBufferLayout {
        array_stride: std::mem::size_of::<TwineInstance>() as u64,
        step_mode: wgpu::VertexStepMode::Instance,
        attributes: &TWINE_ATTRS,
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
/// Recolouring rewrites the whole buffer via `write_buffer` in place, avoiding a reallocation.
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
    pub cylinders: Vec<CylinderInstance>,
    /// Twine segments. Not in the pick pass: the app picks on the CPU.
    pub twines: Vec<TwineInstance>,
}

impl DrawData {
    /// Total instance count, for the benchmark and the stats panel.
    #[must_use]
    pub fn len(&self) -> usize {
        self.spheres.len() + self.cylinders.len() + self.twines.len()
    }

    /// Whether there is anything to draw.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.spheres.is_empty() && self.cylinders.is_empty() && self.twines.is_empty()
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
    twine: wgpu::RenderPipeline,
    sphere_mesh: Option<wgpu::RenderPipeline>,
    mesh_vertices: Option<wgpu::Buffer>,
    mesh_indices: Option<wgpu::Buffer>,
    mesh_index_count: u32,
    sphere_instances: GrowBuffer,
    cylinder_instances: GrowBuffer,
    twine_instances: GrowBuffer,
    n_spheres: u32,
    n_cylinders: u32,
    n_twines: u32,
    /// Which sphere path is active.
    pub mode: SphereMode,
}

fn shader_source(body: &str) -> Cow<'static, str> {
    // One definition of the uniform block, prepended to every shader. A second
    // copy that drifted from the Rust struct would produce a wrong picture
    // rather than a compile error.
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

        let twine_module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("twine_impostor"),
            source: wgpu::ShaderSource::Wgsl(shader_source(include_str!(
                "shaders/twine_impostor.wgsl"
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

        // Culling is OFF: impostor proxy geometry (billboard quad, cylinder hull box) has view-dependent winding, so back-face culling would drop bonds seen from one side.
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
                    target: Option<wgpu::ColorTargetState>,
                    cull: Option<wgpu::Face>| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&layout),
                vertex: wgpu::VertexState {
                    module,
                    entry_point: Some(vs),
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                    buffers: &[Some(inst)],
                },
                primitive: wgpu::PrimitiveState { cull_mode: cull, ..primitive_strip },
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
            None,
        );
        let sphere_impostor_pick = make(
            "sphere.impostor.pick",
            &sph,
            "vs_main",
            "fs_pick",
            sphere_layout(),
            pick_target.clone(),
            None,
        );
        let cylinder = make(
            "cylinder",
            &cyl,
            "vs_main",
            "fs_main",
            cylinder_layout(),
            colour_target.clone(),
            None,
        );
        // The twine's fragment shader is the dear one: one face of each box, so it runs once a
        // pixel. The far faces, so a camera inside a box still sees its twine.
        let twine = make(
            "twine",
            &twine_module,
            "vs_main",
            "fs_main",
            twine_layout(),
            colour_target.clone(),
            Some(wgpu::Face::Back),
        );
        let cylinder_pick =
            make("cylinder.pick", &cyl, "vs_main", "fs_pick", cylinder_layout(), pick_target, None);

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
            twine,
            sphere_mesh,
            mesh_vertices,
            mesh_indices,
            mesh_index_count,
            sphere_instances: GrowBuffer::new(device, "inst.sphere", 1 << 16),
            cylinder_instances: GrowBuffer::new(device, "inst.cylinder", 1 << 16),
            twine_instances: GrowBuffer::new(device, "inst.twine", 1 << 16),
            n_spheres: 0,
            n_cylinders: 0,
            n_twines: 0,
            mode,
        }
    }

    /// Upload instance data. Cheap to call every frame — the buffers only
    /// reallocate when the scene grows.
    pub fn upload(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, data: &DrawData) {
        self.sphere_instances.upload(device, queue, &data.spheres);
        self.cylinder_instances.upload(device, queue, &data.cylinders);
        self.twine_instances.upload(device, queue, &data.twines);
        self.n_spheres = data.spheres.len() as u32;
        self.n_cylinders = data.cylinders.len() as u32;
        self.n_twines = data.twines.len() as u32;
    }

    /// Update the camera block.
    pub fn set_uniforms(&self, queue: &wgpu::Queue, u: &Uniforms) {
        queue.write_buffer(&self.uniform_buffer, 0, bytemuck::bytes_of(u));
    }

    /// Records the color pass. The pass, its target and depth buffer belong to the caller (interactive: egui's pass; headless: its own).
    ///
    /// Borrows resources independently rather than `&self`, since callers may hand it a `'static` pass.
    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>) {
        pass.set_bind_group(0, &self.bind_group, &[]);

        if self.n_twines > 0 {
            pass.set_pipeline(&self.twine);
            pass.set_vertex_buffer(0, self.twine_instances.buffer.slice(..));
            pass.draw(0..14, 0..self.n_twines);
        }

        // Cylinders draw first so joints resolve by depth rather than draw order.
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
/// Level 0 is the 20-face icosahedron; each level quadruples face count. Mesh path default is level 2 (320 faces).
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
                    let m = [(pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5, (pa[2] + pb[2]) * 0.5];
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
#[path = "tests/render.rs"]
mod tests;
