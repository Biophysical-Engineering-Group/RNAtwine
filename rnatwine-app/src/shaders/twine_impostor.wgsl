// Twine impostors: a strand drawn as laid twine on a smooth tube, with no twine geometry.
//
// One instance per tube segment (a capsule). The fragment shader finds where the eye ray
// enters the capsule, then steps through it until the ray is under the twine's surface: a
// height over the strand axis made of plies wound about the axis and fibres wound about each
// ply. The hit point gives the normal, a groove shade and a fibre tone, so the outline is the
// twine's own and the grooves are real. A ray that leaves the capsule without a hit passed
// through a groove at the outline and is discarded.
//
// `s` is arc length along the strand and `n` the normal of a frame carried along it without
// twist, both given at each end of the segment, so the pattern is continuous from one
// segment to the next. Lengths are nm.

const PI: f32 = 3.14159265;
const TAU: f32 = 6.2831853;

// The twine: plies, their radius and offset from the axis, the length of one turn of the plies
// (negative: laid against the duplex), fibres round each ply, the length of one turn of the
// fibres, and the brightness spread between fibres. Scaled so `TWINE_D + TWINE_RP` is the
// instance's radius.
const TWINE_K: f32 = 3.0;
const TWINE_RP: f32 = 0.17;
const TWINE_D: f32 = 0.196;
const TWINE_LAY: f32 = -3.0;
const TWINE_FIB: f32 = 7.0;
const TWINE_FIB_LAY: f32 = 1.4;
const TWINE_FIB_VAR: f32 = 0.10;

struct TwineInst {
    @location(0) a_r: vec4<f32>,      // first end, radius
    @location(1) b_sa: vec4<f32>,     // second end, arc length at the first end
    @location(2) ca_sb: vec4<f32>,    // colour at the first end, arc length at the second
    @location(3) cb: vec4<f32>,       // colour at the second end
    @location(4) na: vec4<f32>,       // frame normal at the first end
    @location(5) nb: vec4<f32>,       // frame normal at the second end
};

struct VsOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) ray_view: vec3<f32>,
    @location(1) a_r: vec4<f32>,      // view-space first end, radius
    @location(2) b_sa: vec4<f32>,
    @location(3) ca_sb: vec4<f32>,
    @location(4) cb: vec3<f32>,
    @location(5) na: vec3<f32>,
    @location(6) nb: vec3<f32>,
};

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
fn vs_main(@builtin(vertex_index) vi: u32, inst: TwineInst) -> VsOut {
    let a_view = (U.view * vec4<f32>(inst.a_r.xyz, 1.0)).xyz;
    let b_view = (U.view * vec4<f32>(inst.b_sa.xyz, 1.0)).xyz;
    let mid = 0.5 * (a_view + b_view);
    let axis = b_view - a_view;
    let half_len = 0.5 * length(axis);
    let z = select(vec3<f32>(0.0, 0.0, 1.0), axis / (2.0 * half_len), half_len > 1e-9);
    let ref_v = select(vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0), abs(z.x) >= 0.9);
    let x = normalize(cross(ref_v, z));
    let y = cross(z, x);
    let c = box_corner(vi);
    let r = inst.a_r.w * 1.05;
    let p = mid + x * (c.x * r) + y * (c.y * r) + z * (c.z * (half_len + r));

    var out: VsOut;
    out.clip = U.proj * vec4<f32>(p, 1.0);
    out.ray_view = p;
    out.a_r = vec4<f32>(a_view, inst.a_r.w);
    out.b_sa = vec4<f32>(b_view, inst.b_sa.w);
    out.ca_sb = inst.ca_sb;
    out.cb = inst.cb.xyz;
    out.na = (U.view * vec4<f32>(inst.na.xyz, 0.0)).xyz;
    out.nb = (U.view * vec4<f32>(inst.nb.xyz, 0.0)).xyz;
    return out;
}

// Where a ray from the eye (the view-space origin) along `rd` enters the capsule from `pa`
// to `pb` of radius `r`; negative on a miss.
fn hit_capsule(rd: vec3<f32>, pa: vec3<f32>, pb: vec3<f32>, r: f32) -> f32 {
    let ba = pb - pa;
    let oa = -pa;
    let baba = dot(ba, ba);
    let bard = dot(ba, rd);
    let baoa = dot(ba, oa);
    let rdoa = dot(rd, oa);
    let oaoa = dot(oa, oa);
    let qa = max(baba - bard * bard, 1e-12);
    let qb = baba * rdoa - baoa * bard;
    let qc = baba * oaoa - baoa * baoa - r * r * baba;
    let h = qb * qb - qa * qc;
    if (h < 0.0) { return -1.0; }
    let t = (-qb - sqrt(h)) / qa;
    let y = baoa + t * bard;
    if (y > 0.0 && y < baba) { return t; }
    // One of the round ends.
    let oc = select(oa, -pb, y > 0.0);
    let sb = dot(rd, oc);
    let sh = sb * sb - (dot(oc, oc) - r * r);
    if (sh > 0.0) { return -sb - sqrt(sh); }
    return -1.0;
}

// A circle of radius `r` whose centre is `d` off the axis, seen from the axis at angle
// `delta` from its centre: the distance to its surface (x) and the angle of that point on
// the circle (y).
fn lobe(d: f32, r: f32, delta: f32) -> vec2<f32> {
    let side = d * sin(delta);
    let rho = d * cos(delta) + sqrt(max(r * r - side * side, 0.0));
    return vec2<f32>(rho, atan2(rho * sin(delta), rho * cos(delta) - d));
}

struct Height {
    h: f32,       // distance of the twine's surface from the axis
    ply: f32,     // 0 at the bottom of the groove between plies, 1 on a ply's crest
    fibre: f32,   // the same between fibres
    id: f32,      // names the fibre
};

fn twine_height(sc: f32, phi: f32, s: f32) -> Height {
    let d = TWINE_D * sc;
    let rp = TWINE_RP * sc;
    let seg = TAU / TWINE_K;
    let across = (phi - TAU * s / TWINE_LAY) / seg;
    let delta = (across - floor(across) - 0.5) * seg;
    let ply = lobe(d, rp, delta);
    let ply_lo = lobe(d, rp, seg * 0.5).x;
    // Fibres that just touch, round the ply: the ply's radius here is the fibre's surface.
    let half = PI / TWINE_FIB;
    let fr = rp * sin(half) / (1.0 + sin(half));
    let fu = (ply.y - TAU * s / TWINE_FIB_LAY) / (2.0 * half) + 0.5;
    let th = (fu - floor(fu) - 0.5) * 2.0 * half;
    let rf = lobe(rp - fr, fr, th).x;
    let fibre_lo = lobe(rp - fr, fr, half).x;
    let which_ply = floor(across) - TWINE_K * floor(floor(across) / TWINE_K);
    let which_fibre = floor(fu) - TWINE_FIB * floor(floor(fu) / TWINE_FIB);

    var out: Height;
    out.h = lobe(d, rf, delta).x;
    out.ply = (ply.x - ply_lo) / (d + rp - ply_lo);
    out.fibre = (rf - fibre_lo) / (rp - fibre_lo);
    out.id = which_ply * 7.0 + which_fibre * 13.0;
    return out;
}

struct Probe {
    rr: f32,          // distance from the axis segment
    phi: f32,         // angle round the strand, from the carried frame
    s: f32,           // arc length along the strand
    e: vec3<f32>,     // outward unit vector
};

fn probe(p: vec3<f32>, in: VsOut, ax: vec3<f32>, len: f32) -> Probe {
    let q = p - in.a_r.xyz;
    let ya = dot(q, ax);
    let v = q - ax * clamp(ya, 0.0, len);
    let e = normalize(v - ax * dot(v, ax));
    let n0_raw = mix(in.na, in.nb, clamp(ya / len, 0.0, 1.0));
    let n0 = normalize(n0_raw - ax * dot(n0_raw, ax));

    var out: Probe;
    out.rr = length(v);
    out.phi = atan2(dot(e, cross(ax, n0)), dot(e, n0));
    out.s = in.b_sa.w + ya / len * (in.ca_sb.w - in.b_sa.w);
    out.e = e;
    return out;
}

struct FsOut {
    @location(0) colour: vec4<f32>,
    @builtin(frag_depth) depth: f32,
};

@fragment
fn fs_main(in: VsOut) -> FsOut {
    let rd = normalize(in.ray_view);
    let a = in.a_r.xyz;
    let r = in.a_r.w;
    let ba = in.b_sa.xyz - a;
    let len = length(ba);
    let t0 = hit_capsule(rd, a, in.b_sa.xyz, r);
    if (t0 <= 0.0 || len < 1e-6) { discard; }
    let ax = ba / len;
    let sc = r / (TWINE_D + TWINE_RP);

    // Step through the capsule until the ray is under the surface, then close in on it.
    let step = r / 5.0;
    var lo = t0;
    var hi = t0;
    var found = false;
    for (var i = 0; i < 28; i = i + 1) {
        let pr = probe(rd * hi, in, ax, len);
        if (i > 0 && pr.rr > r * 1.002) { break; }
        if (pr.rr <= twine_height(sc, pr.phi, pr.s).h + 1e-4) {
            found = true;
            break;
        }
        lo = hi;
        hi = hi + step;
    }
    if (!found) { discard; }
    for (var k = 0; k < 5; k = k + 1) {
        let mid = 0.5 * (lo + hi);
        let pr = probe(rd * mid, in, ax, len);
        if (pr.rr <= twine_height(sc, pr.phi, pr.s).h) { hi = mid; } else { lo = mid; }
    }

    let p = rd * hi;
    let pr = probe(p, in, ax, len);
    let hgt = twine_height(sc, pr.phi, pr.s);
    // The surface's own normal, from its slopes round the strand and along it.
    let dp = 0.02;
    let ds = 0.01;
    let hp = (twine_height(sc, pr.phi + dp, pr.s).h - twine_height(sc, pr.phi - dp, pr.s).h) / (2.0 * dp);
    let hs = (twine_height(sc, pr.phi, pr.s + ds).h - twine_height(sc, pr.phi, pr.s - ds).h) / (2.0 * ds);
    var n = normalize(pr.e - cross(ax, pr.e) * (hp / max(hgt.h, 1e-4)) - ax * hs);
    let away = dot(n, rd);
    if (away > 0.0) { n = normalize(n - rd * (away * 1.05)); }

    let groove = (0.22 + 0.78 * smoothstep(0.0, 0.7, hgt.ply)) * (0.45 + 0.55 * smoothstep(0.0, 0.7, hgt.fibre));
    let tone = 1.0 + TWINE_FIB_VAR * sin(hgt.id * 2.399);
    let along = clamp(dot(p - a, ax) / len, 0.0, 1.0);
    let base = mix(in.ca_sb.xyz, in.cb, along) * tone;

    var out: FsOut;
    out.colour = vec4<f32>(shade(base, n, p) * groove, 1.0);
    out.depth = depth_of(p);
    return out;
}
