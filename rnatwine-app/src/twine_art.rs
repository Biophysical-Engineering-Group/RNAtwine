//! The progress bar's pictures, rendered on the CPU: the model's own duplex, the ideal A-form
//! of the logo with its major and minor grooves, straightened out and drawn as twine, gold and
//! blue, seen side on through an orthographic camera, one strip as long as the widest bar for
//! each frame of the duplex turning about its axis.
//!
//! A straight helix turned about its axis is the same helix moved along it, so its outline and
//! shading slide as it turns; the twine on it does not slide with them but turns with the
//! strands. The bar's old single picture, slid along the bar, slid the twine too, and read as
//! a scroll; the frames are the duplex turned, so the twine turns.
//!
//! The twine's surface is the GPU shader's (`shaders/twine_impostor.wgsl`), ported term for
//! term: a capsule per strand segment, the eye ray stepped through it to the twine's height
//! over the strand axis, the normal from its slopes.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::model::helixfit::{ideal_duplex, HelixParams};
use rnatwine_run::colour;
use rnatwine_run::math::{add, cross, dot, length, normalize_or, scale, sub, Vec3};
use std::f32::consts::{PI, TAU};

/// The twine's make-up, as the shader's constants: plies, their radius and offset from the
/// strand's axis (nm at unit scale, so `d + rp` is the strand's radius), the length of one turn
/// of the plies (negative: laid against the duplex), fibres round each ply, the length of one
/// turn of the fibres, and the brightness spread between fibres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Twine {
    pub k: f32,
    pub rp: f32,
    pub d: f32,
    pub lay: f32,
    pub fib: f32,
    pub fib_lay: f32,
    pub fib_var: f32,
}

/// The 3D view's twine (`twine_impostor.wgsl`).
pub const SHADER_TWINE: Twine =
    Twine { k: 3.0, rp: 0.17, d: 0.196, lay: -3.0, fib: 7.0, fib_lay: 1.4, fib_var: 0.10 };

/// The bar's strands' radius, nm: the 3D view's twine ([`crate::build_draw::TWINE_RADIUS_NM`]).
pub const BAR_STRAND_R: f32 = crate::build_draw::TWINE_RADIUS_NM;
/// Base pairs of the duplex drawn: twenty turns, the strip clear of both ends.
const BAR_BP: usize = 220;
/// Frames over one turn of the duplex, and each frame's size, pixels: twice the bar's height
/// in points ([`crate::twine_ui::BAR_H`]), and long enough for the widest bar.
pub const BAR_FRAMES: usize = 24;
pub const BAR_W: usize = 1440;
pub const BAR_H_PX: usize = 72;
/// The height a frame shows, nm: the duplex's (twice the helix and strand radii) with a margin.
const BAR_VIEW_NM: f32 = 2.70;
/// The strands' colours, sRGB: the first picture's gold and blue.
pub const BAR_GOLD: u32 = 0xf2_be_5c;
pub const BAR_BLUE: u32 = 0x5c_95_ea;

/// The bar's duplex: the model's ideal A-form, at its defaults.
fn bar_helix() -> HelixParams {
    HelixParams::default()
}

/// One turn of the bar's helix along its axis, nm.
#[must_use]
pub fn bar_pitch() -> f32 {
    let h = bar_helix();
    (h.rise * 360.0 / h.twist_deg) as f32
}

/// The length of strand in one turn of the bar's helix, nm.
#[must_use]
pub fn bar_turn_length() -> f32 {
    (TAU * bar_helix().r_bb as f32).hypot(bar_pitch())
}

/// A circle of radius `r` whose centre is `d` off the axis, seen from the axis at angle
/// `delta` from its centre: the distance to its surface, and the angle of that point on it.
fn lobe(d: f32, r: f32, delta: f32) -> (f32, f32) {
    let side = d * delta.sin();
    let rho = d * delta.cos() + (r * r - side * side).max(0.0).sqrt();
    (rho, (rho * delta.sin()).atan2(rho * delta.cos() - d))
}

/// The twine's surface over the strand axis at angle `phi` round it and arc length `s`.
struct Height {
    /// Distance of the surface from the axis.
    h: f32,
    /// 0 at the bottom of the groove between plies, 1 on a ply's crest.
    ply: f32,
    /// The same between fibres.
    fibre: f32,
    /// Names the fibre.
    id: f32,
}

fn height(t: &Twine, sc: f32, phi: f32, s: f32) -> Height {
    let d = t.d * sc;
    let rp = t.rp * sc;
    let seg = TAU / t.k;
    let across = (phi - TAU * s / t.lay) / seg;
    let delta = (across - across.floor() - 0.5) * seg;
    let ply = lobe(d, rp, delta);
    let ply_lo = lobe(d, rp, seg * 0.5).0;
    // Fibres that just touch, round the ply: the ply's radius here is the fibre's surface.
    let half = PI / t.fib;
    let fr = rp * half.sin() / (1.0 + half.sin());
    let fu = (ply.1 - TAU * s / t.fib_lay) / (2.0 * half) + 0.5;
    let th = (fu - fu.floor() - 0.5) * 2.0 * half;
    let rf = lobe(rp - fr, fr, th).0;
    let fibre_lo = lobe(rp - fr, fr, half).0;
    let which_ply = across.floor().rem_euclid(t.k);
    let which_fibre = fu.floor().rem_euclid(t.fib);
    Height {
        h: lobe(d, rf, delta).0,
        ply: (ply.0 - ply_lo) / (d + rp - ply_lo),
        fibre: (rf - fibre_lo) / (rp - fibre_lo),
        id: which_ply * 7.0 + which_fibre * 13.0,
    }
}

/// One strand segment, as a twine instance: its ends, radius, arc lengths and colours at the
/// ends, and the frame normal carried along the strand.
#[derive(Debug, Clone, Copy)]
pub struct Segment {
    pub a: Vec3,
    pub b: Vec3,
    pub r: f32,
    pub sa: f32,
    pub sb: f32,
    pub ca: [f32; 3],
    pub cb: [f32; 3],
    pub na: Vec3,
    pub nb: Vec3,
}

/// Where a ray from `o` along unit `rd` enters the capsule from `pa` to `pb` of radius `r`.
fn hit_capsule(o: Vec3, rd: Vec3, pa: Vec3, pb: Vec3, r: f32) -> Option<f32> {
    let ba = sub(pb, pa);
    let oa = sub(o, pa);
    let baba = dot(ba, ba);
    let bard = dot(ba, rd);
    let baoa = dot(ba, oa);
    let rdoa = dot(rd, oa);
    let oaoa = dot(oa, oa);
    let qa = (baba - bard * bard).max(1e-12);
    let qb = baba * rdoa - baoa * bard;
    let qc = baba * oaoa - baoa * baoa - r * r * baba;
    let h = qb * qb - qa * qc;
    if h < 0.0 {
        return None;
    }
    let t = (-qb - h.sqrt()) / qa;
    let y = baoa + t * bard;
    if y > 0.0 && y < baba {
        return Some(t);
    }
    // One of the round ends.
    let oc = if y > 0.0 { sub(o, pb) } else { oa };
    let sb = dot(rd, oc);
    let sh = sb * sb - (dot(oc, oc) - r * r);
    (sh > 0.0).then(|| -sb - sh.sqrt())
}

/// A point's place about a segment: distance from its axis, angle round it from the carried
/// frame, arc length, and the outward unit vector.
struct Probe {
    rr: f32,
    phi: f32,
    s: f32,
    e: Vec3,
}

fn probe(p: Vec3, g: &Segment, ax: Vec3, len: f32) -> Probe {
    let q = sub(p, g.a);
    let ya = dot(q, ax);
    let v = sub(q, scale(ax, ya.clamp(0.0, len)));
    let e = normalize_or(sub(v, scale(ax, dot(v, ax))), [0.0, 0.0, 1.0]);
    let w = (ya / len).clamp(0.0, 1.0);
    let n0_raw = add(scale(g.na, 1.0 - w), scale(g.nb, w));
    let n0 = normalize_or(sub(n0_raw, scale(ax, dot(n0_raw, ax))), [0.0, 1.0, 0.0]);
    Probe {
        rr: length(v),
        phi: dot(e, cross(ax, n0)).atan2(dot(e, n0)),
        s: g.sa + ya / len * (g.sb - g.sa),
        e,
    }
}

fn smoothstep(e0: f32, e1: f32, x: f32) -> f32 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// The light the bar's pictures are lit by, toward the light: the 3D view's.
const LIGHT: Vec3 = [0.35, 0.55, 0.76];
/// Ambient share of the light (no rim, no edge darkening: the pictures sit in a well).
const AMBIENT: f32 = 0.42;

/// Where a ray from `o` along `rd` meets the twine of segment `g`, and the colour there
/// (linear), as the shader finds and shades it.
fn hit_twine(o: Vec3, rd: Vec3, g: &Segment, t: &Twine) -> Option<(f32, [f32; 3])> {
    let ba = sub(g.b, g.a);
    let len = length(ba);
    if len < 1e-6 {
        return None;
    }
    let t0 = hit_capsule(o, rd, g.a, g.b, g.r)?;
    let ax = scale(ba, 1.0 / len);
    let sc = g.r / (t.d + t.rp);
    let at = |tt: f32| add(o, scale(rd, tt));
    // Step through the capsule until the ray is under the surface, then close in on it.
    let step = g.r / 5.0;
    let (mut lo, mut hi) = (t0, t0);
    let mut found = false;
    for i in 0..28 {
        let pr = probe(at(hi), g, ax, len);
        if i > 0 && pr.rr > g.r * 1.002 {
            break;
        }
        if pr.rr <= height(t, sc, pr.phi, pr.s).h + 1e-4 {
            found = true;
            break;
        }
        lo = hi;
        hi += step;
    }
    if !found {
        return None;
    }
    for _ in 0..5 {
        let mid = 0.5 * (lo + hi);
        let pr = probe(at(mid), g, ax, len);
        if pr.rr <= height(t, sc, pr.phi, pr.s).h {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let p = at(hi);
    let pr = probe(p, g, ax, len);
    let hgt = height(t, sc, pr.phi, pr.s);
    // The surface's own normal, from its slopes round the strand and along it.
    let (dp, ds) = (0.02, 0.01);
    let hp = (height(t, sc, pr.phi + dp, pr.s).h - height(t, sc, pr.phi - dp, pr.s).h) / (2.0 * dp);
    let hs = (height(t, sc, pr.phi, pr.s + ds).h - height(t, sc, pr.phi, pr.s - ds).h) / (2.0 * ds);
    let mut n = sub(sub(pr.e, scale(cross(ax, pr.e), hp / hgt.h.max(1e-4))), scale(ax, hs));
    n = normalize_or(n, pr.e);
    let away = dot(n, rd);
    if away > 0.0 {
        n = normalize_or(sub(n, scale(rd, away * 1.05)), pr.e);
    }
    let groove = (0.22 + 0.78 * smoothstep(0.0, 0.7, hgt.ply))
        * (0.45 + 0.55 * smoothstep(0.0, 0.7, hgt.fibre));
    let tone = 1.0 + t.fib_var * (hgt.id * 2.399).sin();
    let along = (dot(sub(p, g.a), ax) / len).clamp(0.0, 1.0);
    let l = normalize_or(LIGHT, [0.0, 0.0, 1.0]);
    let diffuse = dot(n, l).max(0.0);
    let fill = dot(n, normalize_or([-l[0], -l[1], 0.35], [0.0, 0.0, 1.0])).max(0.0) * 0.25;
    let lit = (AMBIENT + (1.0 - AMBIENT) * (diffuse + fill)) * groove * tone;
    let c = [0, 1, 2].map(|k| (g.ca[k] * (1.0 - along) + g.cb[k] * along) * lit);
    Some((hi, c))
}

/// The bar's duplex at frame `frame` of `frames` over one turn about its axis: the model's
/// ideal A-form duplex ([`ideal_duplex`]), each strand smoothed as the 3D view smooths it
/// (`build_draw::smooth`), its axis along x and the eye along -z, turned rigidly
/// about the axis by the frame's share of a turn. The twine is tied to the strands (arc length
/// as the axial place at rest, both strands 5' to 3') and the strands' frame is the helix's own
/// (toward the axis).
#[must_use]
pub fn bar_segments(frame: usize, frames: usize) -> Vec<Segment> {
    use crate::build_draw::{smooth, TWINE_SEGMENTS};
    let (pitch, l) = (bar_pitch(), bar_turn_length());
    let Ok((a, b)) = ideal_duplex(BAR_BP, bar_helix()) else { return Vec::new() };
    // The model's axis (z) along x, a proper rotation so the helix keeps its hand.
    let world = |p: &[f64; 3]| -> Vec3 { [p[2] as f32, p[1] as f32, -(p[0] as f32)] };
    let turn = TAU * frame as f32 / frames.max(1) as f32;
    let turned = |v: Vec3| -> Vec3 {
        let (sn, cs) = turn.sin_cos();
        [v[0], v[1] * cs - v[2] * sn, v[1] * sn + v[2] * cs]
    };
    let strand_a: Vec<Vec3> = a.iter().map(world).collect();
    // The partner strand runs the other way, 5' to 3'.
    let strand_b: Vec<Vec3> = b.iter().rev().map(world).collect();
    let mut out = Vec::new();
    for (strand, colour, sense) in [(strand_a, BAR_GOLD, 1.0_f32), (strand_b, BAR_BLUE, -1.0)] {
        let c = colour::srgb_hex(colour);
        let path = smooth(&strand, TWINE_SEGMENTS);
        let at = |k: usize| -> (Vec3, Vec3, f32) {
            let p = path[k];
            let t = normalize_or(
                sub(path[(k + 1).min(path.len() - 1)], path[k.saturating_sub(1)]),
                [sense, 0.0, 0.0],
            );
            let inward = scale([0.0, p[1], p[2]], -1.0);
            let n = normalize_or(sub(inward, scale(t, dot(inward, t))), [0.0, 1.0, 0.0]);
            (turned(p), turned(n), sense * p[0] * l / pitch)
        };
        for k in 1..path.len() {
            let ((a, na, sa), (b, nb, sb)) = (at(k - 1), at(k));
            out.push(Segment { a, b, r: BAR_STRAND_R, sa, sb, ca: c, cb: c, na, nb });
        }
    }
    out
}

/// Render `segments` through an orthographic camera onto `w` x `h` pixels covering x from
/// `x0` over `span` (the image's height in proportion), the eye along -z, `ss` x `ss` samples
/// a pixel: RGBA, sRGB, transparent where no twine is.
#[must_use]
pub fn render_ortho(
    segments: &[Segment],
    twine: &Twine,
    w: usize,
    h: usize,
    x0: f32,
    span: f32,
    ss: usize,
) -> Vec<u8> {
    let px = span / w as f32;
    let top = 0.5 * h as f32 * px;
    let ss = ss.max(1);
    // Segments by the columns they can cover, for each ray to try only its own.
    let reach = |g: &Segment| (g.a[0].min(g.b[0]) - g.r, g.a[0].max(g.b[0]) + g.r);
    let row = |y: usize| -> Vec<u8> {
        let mut out = vec![0u8; 4 * w];
        for x in 0..w {
            let (mut sum, mut cover) = ([0.0_f32; 3], 0.0_f32);
            for sy in 0..ss {
                for sx in 0..ss {
                    let wx = x0 + (x as f32 + (sx as f32 + 0.5) / ss as f32) * px;
                    let wy = top - (y as f32 + (sy as f32 + 0.5) / ss as f32) * px;
                    let (o, rd) = ([wx, wy, 10.0], [0.0, 0.0, -1.0]);
                    let mut best: Option<(f32, [f32; 3])> = None;
                    for g in segments {
                        let (lo, hi) = reach(g);
                        if wx < lo || wx > hi {
                            continue;
                        }
                        if let Some((t, c)) = hit_twine(o, rd, g, twine) {
                            if best.is_none_or(|b| t < b.0) {
                                best = Some((t, c));
                            }
                        }
                    }
                    if let Some((_, c)) = best {
                        let s = colour::to_srgb8(c);
                        for k in 0..3 {
                            sum[k] += f32::from(s[k]);
                        }
                        cover += 1.0;
                    }
                }
            }
            if cover > 0.0 {
                for k in 0..3 {
                    out[4 * x + k] = (sum[k] / cover).round() as u8;
                }
                out[4 * x + 3] = (255.0 * cover / (ss * ss) as f32).round() as u8;
            }
        }
        out
    };
    let mut rows: Vec<Vec<u8>> = vec![Vec::new(); h];
    let threads = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    std::thread::scope(|sc| {
        for (k, chunk) in rows.chunks_mut(h.div_ceil(threads).max(1)).enumerate() {
            let start = k * h.div_ceil(threads).max(1);
            let row = &row;
            sc.spawn(move || {
                for (j, r) in chunk.iter_mut().enumerate() {
                    *r = row(start + j);
                }
            });
        }
    });
    rows.concat()
}

/// Frame `frame` of the bar's turn, `BAR_W` x `BAR_H_PX` pixels, `ss` x `ss` samples a pixel.
#[must_use]
pub fn bar_frame(frame: usize, ss: usize) -> Vec<u8> {
    let segments = bar_segments(frame, BAR_FRAMES);
    // From the duplex's second turn, clear of its ends.
    let span = BAR_VIEW_NM * BAR_W as f32 / BAR_H_PX as f32;
    render_ortho(&segments, &SHADER_TWINE, BAR_W, BAR_H_PX, bar_pitch(), span, ss)
}

#[cfg(test)]
#[path = "tests/twine_art.rs"]
mod tests;
