// Shared uniform block and lighting. Prepended to every shader in this crate by
// `render.rs` so there is exactly one definition of the camera block; a WGSL
// struct that drifts from its Rust `#[repr(C)]` counterpart is a class of bug
// that produces a plausible-looking wrong picture rather than an error.
//
// LAYOUT CONTRACT with `render::Uniforms`:
//   view        mat4x4<f32>   64 B
//   proj        mat4x4<f32>   64 B
//   view_proj   mat4x4<f32>   64 B
//   viewport    vec4<f32>     16 B   (w, h, 1/w, 1/h)
//   light_dir   vec4<f32>     16 B   (view-space direction toward the light)
//   params      vec4<f32>     16 B   (ambient, unused, unused, unused)
// Total 240 B, every member 16-B aligned, so std140 padding is a no-op.

struct Uniforms {
    view: mat4x4<f32>,
    proj: mat4x4<f32>,
    view_proj: mat4x4<f32>,
    viewport: vec4<f32>,
    light_dir: vec4<f32>,
    params: vec4<f32>,
};

@group(0) @binding(0) var<uniform> U: Uniforms;

// Two-sided Lambert plus a rim term. Deliberately simple: this is a diagram, not
// a rendering, and a strong specular highlight competes with the colour ramp for
// attention when the ramp is the data.
fn shade(base: vec3<f32>, normal_view: vec3<f32>, view_pos: vec3<f32>) -> vec3<f32> {
    let n = normalize(normal_view);
    let l = normalize(U.light_dir.xyz);
    let ambient = U.params.x;
    let diffuse = max(dot(n, l), 0.0);
    // A weak fill from the opposite side keeps the underside of a curved duplex
    // off flat ambient, where the colour ramp becomes unreadable.
    let fill = max(dot(n, normalize(vec3<f32>(-l.x, -l.y, 0.35))), 0.0) * 0.25;
    let v = normalize(-view_pos);
    let rim = pow(1.0 - max(dot(n, v), 0.0), 3.0) * 0.18;
    return base * (ambient + (1.0 - ambient) * (diffuse + fill)) + vec3<f32>(rim);
}

// Depth in wgpu clip space (0..1) for a view-space point.
fn depth_of(view_pos: vec3<f32>) -> f32 {
    let clip = U.proj * vec4<f32>(view_pos, 1.0);
    return clip.z / clip.w;
}
