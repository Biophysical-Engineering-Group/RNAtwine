// Ray-traced capped-cylinder impostors, for bonds.
//
// One instance per bond: a 14-vertex triangle-strip box oriented along the bond
// axis, with the fragment shader intersecting the ray against the analytic
// cylinder. Same argument as the sphere impostor — pixel-exact silhouette at
// constant vertex cost, and a true depth write so a bond meets its end spheres
// without a seam.
//
// The two endpoint colours are interpolated across the bond, reproducing the
// HTML viewer's behaviour where "a stick is drawn as two halves, each taking its
// own atom's colour, so a gradient along the chain comes out for free". Classes
// with a fixed colour simply pass the same value twice.

struct CylInst {
    @location(0) a: vec3<f32>,
    @location(1) radius: f32,
    @location(2) b: vec3<f32>,
    @location(3) _pad: f32,
    @location(4) colour_a: vec3<f32>,
    @location(5) id_a: u32,
    @location(6) colour_b: vec3<f32>,
    @location(7) id_b: u32,
};

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) ray_view: vec3<f32>,     // view-space position on the box hull
    @location(1) a_view: vec3<f32>,
    @location(2) b_view: vec3<f32>,
    @location(3) radius: f32,
    @location(4) colour_a: vec3<f32>,
    @location(5) colour_b: vec3<f32>,
    @location(6) @interpolate(flat) id_a: u32,
    @location(7) @interpolate(flat) id_b: u32,
};

// A 14-vertex triangle strip covering a unit box [-1,1]^3. Cheaper than an
// indexed draw and needs no index buffer.
fn box_corner(vi: u32) -> vec3<f32> {
    var lut = array<vec3<f32>, 14>(
        vec3<f32>(-1.0,  1.0,  1.0), vec3<f32>( 1.0,  1.0,  1.0),
        vec3<f32>(-1.0, -1.0,  1.0), vec3<f32>( 1.0, -1.0,  1.0),
        vec3<f32>( 1.0, -1.0, -1.0), vec3<f32>( 1.0,  1.0,  1.0),
        vec3<f32>( 1.0,  1.0, -1.0), vec3<f32>(-1.0,  1.0,  1.0),
        vec3<f32>(-1.0,  1.0, -1.0), vec3<f32>(-1.0, -1.0,  1.0),
        vec3<f32>(-1.0, -1.0, -1.0), vec3<f32>( 1.0, -1.0, -1.0),
        vec3<f32>(-1.0,  1.0, -1.0), vec3<f32>( 1.0,  1.0, -1.0),
    );
    return lut[vi];
}

@vertex
fn vs_main(@builtin(vertex_index) vi: u32, inst: CylInst) -> VsOut {
    let a_view = (U.view * vec4<f32>(inst.a, 1.0)).xyz;
    let b_view = (U.view * vec4<f32>(inst.b, 1.0)).xyz;

    let mid = 0.5 * (a_view + b_view);
    let axis = b_view - a_view;
    let half_len = 0.5 * length(axis);
    // A zero-length bond would produce a NaN basis. Degenerate bonds do occur:
    // PORT_LOG records `classify_edges` emitting zero-length self-diagonals for
    // vertex-adjacent pairs, reproduced deliberately from Python.
    let z = select(vec3<f32>(0.0, 0.0, 1.0), axis / (2.0 * half_len), half_len > 1e-9);
    let ref_v = select(vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0), abs(z.x) >= 0.9);
    let x = normalize(cross(ref_v, z));
    let y = cross(z, x);

    let c = box_corner(vi);
    // Pad the box by the radius laterally and lengthways so the hull always
    // contains the capped cylinder even under perspective foreshortening.
    let r = inst.radius * 1.05;
    let local = x * (c.x * r) + y * (c.y * r) + z * (c.z * (half_len + r));
    let p = mid + local;

    var out: VsOut;
    out.clip = U.proj * vec4<f32>(p, 1.0);
    out.ray_view = p;
    out.a_view = a_view;
    out.b_view = b_view;
    out.radius = inst.radius;
    out.colour_a = inst.colour_a;
    out.colour_b = inst.colour_b;
    out.id_a = inst.id_a;
    out.id_b = inst.id_b;
    return out;
}

// Ray-cylinder intersection with flat caps. Returns (point.xyz, t_along_axis) in
// .xyz/.w, plus a hit flag encoded by returning w < -1 on a miss.
struct Hit {
    p: vec3<f32>,
    n: vec3<f32>,
    s: f32,      // 0..1 along the axis, for the colour gradient
    ok: bool,
};

fn hit_cylinder(ray_pt: vec3<f32>, a: vec3<f32>, b: vec3<f32>, radius: f32) -> Hit {
    var out: Hit;
    out.ok = false;
    out.p = vec3<f32>(0.0);
    out.n = vec3<f32>(0.0, 0.0, 1.0);
    out.s = 0.0;

    let dir = normalize(ray_pt);          // eye is the view-space origin
    let ba = b - a;
    let len2 = dot(ba, ba);
    if (len2 < 1e-18) { return out; }
    let axis = ba * inverseSqrt(len2);
    let len = sqrt(len2);

    let oc = -a;                           // eye - a
    // Components perpendicular to the axis.
    let d_perp = dir - axis * dot(dir, axis);
    let o_perp = oc - axis * dot(oc, axis);
    let qa = dot(d_perp, d_perp);
    let qb = dot(o_perp, d_perp);
    let qc = dot(o_perp, o_perp) - radius * radius;

    var best_t = 1e30;
    var best_p = vec3<f32>(0.0);
    var best_n = vec3<f32>(0.0);
    var found = false;

    if (qa > 1e-12) {
        let disc = qb * qb - qa * qc;
        if (disc >= 0.0) {
            let t = (-qb - sqrt(disc)) / qa;
            if (t > 0.0) {
                let p = dir * t;
                let s = dot(p - a, axis);
                if (s >= 0.0 && s <= len) {
                    best_t = t;
                    best_p = p;
                    best_n = normalize(p - (a + axis * s));
                    found = true;
                }
            }
        }
    }

    // Flat end caps. Without them a bond viewed end-on shows a hollow tube, and
    // at a KL — where bonds are thick and often nearly end-on — that reads as a
    // hole in the structure.
    for (var i = 0u; i < 2u; i = i + 1u) {
        let cap_p = select(a, b, i == 1u);
        let cap_n = select(-axis, axis, i == 1u);
        let denom = dot(dir, cap_n);
        if (abs(denom) > 1e-9) {
            let t = dot(cap_p, cap_n) / denom;
            if (t > 0.0 && t < best_t) {
                let p = dir * t;
                if (length(p - cap_p) <= radius) {
                    best_t = t;
                    best_p = p;
                    best_n = cap_n;
                    found = true;
                }
            }
        }
    }

    if (!found) { return out; }
    out.ok = true;
    out.p = best_p;
    out.n = best_n;
    out.s = clamp(dot(best_p - a, axis) / len, 0.0, 1.0);
    return out;
}

struct FsOut {
    @location(0) colour: vec4<f32>,
    @builtin(frag_depth) depth: f32,
};

@fragment
fn fs_main(in: VsOut) -> FsOut {
    let h = hit_cylinder(in.ray_view, in.a_view, in.b_view, in.radius);
    if (!h.ok) { discard; }
    let base = mix(in.colour_a, in.colour_b, h.s);
    var out: FsOut;
    out.colour = vec4<f32>(shade(base, h.n, h.p), 1.0);
    out.depth = depth_of(h.p);
    return out;
}

struct PickOut {
    @location(0) id: u32,
    @builtin(frag_depth) depth: f32,
};

@fragment
fn fs_pick(in: VsOut) -> PickOut {
    let h = hit_cylinder(in.ray_view, in.a_view, in.b_view, in.radius);
    if (!h.ok) { discard; }
    var out: PickOut;
    // A bond picks as its NEARER ENDPOINT, so clicking anywhere on a stick
    // selects a nucleotide. The selection model is per-nucleotide throughout —
    // the report's clash pairs, KL members and strain are all indexed that way —
    // so returning a bond id here would need a second id space that nothing else
    // speaks. `h.s` is the fraction along the axis the ray actually hit.
    out.id = select(in.id_a, in.id_b, h.s > 0.5) + 1u;
    out.depth = depth_of(h.p);
    return out;
}
