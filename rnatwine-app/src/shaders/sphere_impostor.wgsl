// Ray-traced sphere impostors.
//
// Each instance draws a screen-facing quad (4 vertices, triangle-strip) sized to
// the sphere's projected extent, and the fragment shader intersects a ray with
// the analytic sphere, discarding misses and writing a true per-pixel depth. The
// result is a pixel-exact sphere at 4 vertices per instance against the 100-400
// a comparable mesh needs, and it does not degrade at close zoom the way a
// low-poly mesh does.
//
// The depth write is what makes impostors correct rather than merely fast: with
// interpolated quad depth, a sphere would intersect a neighbouring cylinder along
// the quad's flat plane and the joints would show as visible seams.

struct SphereInst {
    @location(0) centre: vec3<f32>,
    @location(1) radius: f32,
    @location(2) colour: vec3<f32>,
    @location(3) id: u32,
};

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) quad: vec2<f32>,        // -1..1 across the impostor quad
    @location(1) centre_view: vec3<f32>,
    @location(2) radius: f32,
    @location(3) colour: vec3<f32>,
    @location(4) @interpolate(flat) id: u32,
};

@vertex
fn vs_main(@builtin(vertex_index) vi: u32, inst: SphereInst) -> VsOut {
    // Triangle-strip corners: (-1,-1) (1,-1) (-1,1) (1,1).
    let corner = vec2<f32>(
        select(-1.0, 1.0, (vi & 1u) == 1u),
        select(-1.0, 1.0, (vi & 2u) == 2u),
    );

    let centre_view = (U.view * vec4<f32>(inst.centre, 1.0)).xyz;

    // The quad must cover the sphere's SILHOUETTE, which for a perspective
    // camera is larger than the radius: the visible outline is the tangent cone,
    // not the great circle. Scaling by r alone clips the edge of every sphere
    // that is close to the camera. This is the exact tangent-cone factor,
    // guarded for the case where the eye is inside the sphere.
    let d = max(length(centre_view), inst.radius * 1.0001);
    let scale = inst.radius * d / sqrt(max(d * d - inst.radius * inst.radius, 1e-8));

    var out: VsOut;
    let offset = vec3<f32>(corner * scale, 0.0);
    out.clip = U.proj * vec4<f32>(centre_view + offset, 1.0);
    out.quad = corner * scale;
    out.centre_view = centre_view;
    out.radius = inst.radius;
    out.colour = inst.colour;
    out.id = inst.id;
    return out;
}

struct FsOut {
    @location(0) colour: vec4<f32>,
    @builtin(frag_depth) depth: f32,
};

// Ray-sphere intersection in view space. The ray from the eye (origin) through
// the fragment's position on the quad plane.
fn hit_sphere(quad: vec2<f32>, centre_view: vec3<f32>, radius: f32) -> vec4<f32> {
    let point_on_quad = centre_view + vec3<f32>(quad, 0.0);
    let dir = normalize(point_on_quad);
    let oc = -centre_view;
    let b = dot(oc, dir);
    let c = dot(oc, oc) - radius * radius;
    let disc = b * b - c;
    if (disc < 0.0) {
        return vec4<f32>(0.0, 0.0, 0.0, -1.0);
    }
    let t = -b - sqrt(disc);
    if (t <= 0.0) {
        return vec4<f32>(0.0, 0.0, 0.0, -1.0);
    }
    return vec4<f32>(dir * t, 1.0);
}

@fragment
fn fs_main(in: VsOut) -> FsOut {
    let h = hit_sphere(in.quad, in.centre_view, in.radius);
    if (h.w < 0.0) { discard; }
    let p = h.xyz;
    let n = (p - in.centre_view) / in.radius;

    var out: FsOut;
    out.colour = vec4<f32>(shade(in.colour, n, p), 1.0);
    out.depth = depth_of(p);
    return out;
}

// Picking variant: same geometry and same discard, but writes the instance id as
// an unsigned integer instead of a colour. Sharing the vertex stage is what makes
// the pick agree with the picture — a separate approximation would pick a
// different sphere than the one drawn at the cursor.
struct PickOut {
    @location(0) id: u32,
    @builtin(frag_depth) depth: f32,
};

@fragment
fn fs_pick(in: VsOut) -> PickOut {
    let h = hit_sphere(in.quad, in.centre_view, in.radius);
    if (h.w < 0.0) { discard; }
    var out: PickOut;
    // 0 is reserved for "nothing here", so ids are stored offset by one.
    out.id = in.id + 1u;
    out.depth = depth_of(h.xyz);
    return out;
}
