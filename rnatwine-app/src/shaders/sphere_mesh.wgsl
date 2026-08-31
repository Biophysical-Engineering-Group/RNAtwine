// Instanced low-poly sphere mesh — the alternative to the impostor path, kept
// so the choice between them rests on a measurement rather than an assertion.
// `bench_instancing` renders the same scene through both and reports frame times
// at 194 / 720 / 2573 / 2960 nucleotides.
//
// One icosphere is uploaded once as a shared vertex+index buffer; each instance
// supplies a centre, radius and colour. This is the conventional approach and it
// has one real advantage over impostors: no per-fragment `frag_depth` write, so
// the GPU keeps early-Z rejection. Whether that beats the impostor's much lower
// vertex count is exactly what the benchmark decides.

struct MeshVert {
    @location(0) pos: vec3<f32>,      // unit sphere
};

struct SphereInst {
    @location(1) centre: vec3<f32>,
    @location(2) radius: f32,
    @location(3) colour: vec3<f32>,
    @location(4) id: u32,
};

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) normal_view: vec3<f32>,
    @location(1) view_pos: vec3<f32>,
    @location(2) colour: vec3<f32>,
};

@vertex
fn vs_main(v: MeshVert, inst: SphereInst) -> VsOut {
    let world = inst.centre + v.pos * inst.radius;
    let view_pos = (U.view * vec4<f32>(world, 1.0)).xyz;
    var out: VsOut;
    out.clip = U.proj * vec4<f32>(view_pos, 1.0);
    // The unit-sphere position IS the object-space normal; only rotation
    // matters, and the view matrix is a rigid transform, so no inverse-transpose
    // is needed.
    out.normal_view = (U.view * vec4<f32>(v.pos, 0.0)).xyz;
    out.view_pos = view_pos;
    out.colour = inst.colour;
    return out;
}

@fragment
fn fs_main(in: VsOut) -> @location(0) vec4<f32> {
    return vec4<f32>(shade(in.colour, in.normal_view, in.view_pos), 1.0);
}
