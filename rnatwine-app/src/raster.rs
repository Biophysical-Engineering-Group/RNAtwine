//! CPU rasteriser mirroring the GPU impostor path: same [`DrawData`], analytic
//! intersections, and 0..1 depth convention, so results should match the GPU
//! output. Does not verify the wgpu pipelines themselves run correctly.
//!
//! Colors are written as they come out of the shading, as the window's surface (not an sRGB
//! format, see [`crate::render::OFFSCREEN_FORMAT`]) stores the shaders' output, so a picture
//! has the bytes the screen shows. The `background` is likewise the ground as shown.

use crate::render::{CylinderInstance, DrawData, SphereInstance, Uniforms};
use rnatwine_run::colour::{self, to_srgb8};
use rnatwine_run::math::{add, dot, length, normalize_or, scale, sub, Mat4, Vec3};

/// Supersampling factor per axis; N means each output pixel averages N^2 samples.
/// the zoom where a whole design fits the frame.
pub const SUPERSAMPLE: u32 = 2;

/// Screen-space tile edge, in supersampled pixels. 32 keeps the bin lists short
/// without the binning pass itself dominating on a small design.
const TILE: u32 = 32;

/// An RGBA8 image.
pub struct Image {
    /// Width in pixels.
    pub width: u32,
    /// Height in pixels.
    pub height: u32,
    /// Tightly packed RGBA8 rows.
    pub rgba: Vec<u8>,
}

impl Image {
    /// Fraction of pixels differing from the background by more than `tol` in
    /// any channel — the "is anything drawn" measure the render tests use.
    #[must_use]
    pub fn ink_fraction(&self, background: [u8; 3], tol: u8) -> f64 {
        let mut n = 0usize;
        for px in self.rgba.as_chunks::<4>().0 {
            if (0..3).any(|k| px[k].abs_diff(background[k]) > tol) {
                n += 1;
            }
        }
        n as f64 / (self.width as f64 * self.height as f64)
    }

    /// Bounding box of non-background pixels, as `(x0, y0, x1, y1)` inclusive.
    #[must_use]
    pub fn ink_bounds(&self, background: [u8; 3], tol: u8) -> Option<(u32, u32, u32, u32)> {
        let (mut x0, mut y0, mut x1, mut y1) = (u32::MAX, u32::MAX, 0u32, 0u32);
        let mut any = false;
        for y in 0..self.height {
            for x in 0..self.width {
                let i = ((y * self.width + x) * 4) as usize;
                let px = &self.rgba[i..i + 3];
                if (0..3).any(|k| px[k].abs_diff(background[k]) > tol) {
                    any = true;
                    x0 = x0.min(x);
                    y0 = y0.min(y);
                    x1 = x1.max(x);
                    y1 = y1.max(y);
                }
            }
        }
        any.then_some((x0, y0, x1, y1))
    }
}

/// A hit record from one primitive.
struct Hit {
    /// View-space position.
    p: Vec3,
    /// View-space normal.
    n: Vec3,
    /// Base color before shading.
    base: [f32; 3],
}

/// Ray-sphere intersection, matching `sphere_impostor.wgsl::hit_sphere`.
fn hit_sphere(dir: Vec3, centre: Vec3, radius: f32) -> Option<f32> {
    let oc = scale(centre, -1.0);
    let b = dot(oc, dir);
    let c = dot(oc, oc) - radius * radius;
    let disc = b * b - c;
    if disc < 0.0 {
        return None;
    }
    let t = -b - disc.sqrt();
    (t > 0.0).then_some(t)
}

/// Ray-capped-cylinder intersection, matching
/// `cylinder_impostor.wgsl::hit_cylinder`. Returns `(t, normal, s)` where `s` is
/// the fraction along the axis.
fn hit_cylinder(dir: Vec3, a: Vec3, b: Vec3, radius: f32) -> Option<(f32, Vec3, f32)> {
    let ba = sub(b, a);
    let len2 = dot(ba, ba);
    if len2 < 1e-18 {
        return None;
    }
    let len = len2.sqrt();
    let axis = scale(ba, 1.0 / len);

    let oc = scale(a, -1.0);
    let d_perp = sub(dir, scale(axis, dot(dir, axis)));
    let o_perp = sub(oc, scale(axis, dot(oc, axis)));
    let qa = dot(d_perp, d_perp);
    let qb = dot(o_perp, d_perp);
    let qc = dot(o_perp, o_perp) - radius * radius;

    let mut best: Option<(f32, Vec3)> = None;
    if qa > 1e-12 {
        let disc = qb * qb - qa * qc;
        if disc >= 0.0 {
            let t = (-qb - disc.sqrt()) / qa;
            if t > 0.0 {
                let p = scale(dir, t);
                let s = dot(sub(p, a), axis);
                if (0.0..=len).contains(&s) {
                    best = Some((t, normalize_or(sub(p, add(a, scale(axis, s))), [0.0, 0.0, 1.0])));
                }
            }
        }
    }
    for (cap_p, cap_n) in [(a, scale(axis, -1.0)), (b, axis)] {
        let denom = dot(dir, cap_n);
        if denom.abs() > 1e-9 {
            let t = dot(cap_p, cap_n) / denom;
            if t > 0.0 && best.is_none_or(|(bt, _)| t < bt) {
                let p = scale(dir, t);
                if length(sub(p, cap_p)) <= radius {
                    best = Some((t, cap_n));
                }
            }
        }
    }
    let (t, n) = best?;
    let s = (dot(sub(scale(dir, t), a), axis) / len).clamp(0.0, 1.0);
    Some((t, n, s))
}

/// WGSL's `smoothstep`.
fn smoothstep(e0: f32, e1: f32, x: f32) -> f32 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Lighting, matching `common.wgsl::shade` term for term. `params` is the uniform block's:
/// ambient, rim and edge ([`crate::render::Lighting`]).
pub(crate) fn shade(
    base: [f32; 3],
    n: Vec3,
    view_pos: Vec3,
    light: Vec3,
    params: [f32; 4],
) -> [f32; 3] {
    let [ambient, rim_k, edge_k, _] = params;
    let n = normalize_or(n, [0.0, 0.0, 1.0]);
    let l = normalize_or(light, [0.0, 0.0, 1.0]);
    let diffuse = dot(n, l).max(0.0);
    let fill = dot(n, normalize_or([-l[0], -l[1], 0.35], [0.0, 0.0, 1.0])).max(0.0) * 0.25;
    let v = normalize_or(scale(view_pos, -1.0), [0.0, 0.0, 1.0]);
    let grazing = 1.0 - dot(n, v).max(0.0);
    let rim = grazing.powi(3) * rim_k;
    let edge = smoothstep(0.45, 1.0, grazing) * edge_k;
    let lit = (ambient + (1.0 - ambient) * (diffuse + fill)) * (1.0 - edge);
    [base[0] * lit + rim, base[1] * lit + rim, base[2] * lit + rim]
}

/// Transform an instance's world-space points into view space once, up front.
struct ViewSphere {
    centre: Vec3,
    radius: f32,
    colour: [f32; 3],
}

struct ViewCylinder {
    a: Vec3,
    b: Vec3,
    radius: f32,
    colour_a: [f32; 3],
    colour_b: [f32; 3],
}

fn to_view(m: &Mat4, p: Vec3) -> Vec3 {
    [
        m.at(0, 0) * p[0] + m.at(0, 1) * p[1] + m.at(0, 2) * p[2] + m.at(0, 3),
        m.at(1, 0) * p[0] + m.at(1, 1) * p[1] + m.at(1, 2) * p[2] + m.at(1, 3),
        m.at(2, 0) * p[0] + m.at(2, 1) * p[1] + m.at(2, 2) * p[2] + m.at(2, 3),
    ]
}

/// Render `data` under `uniforms` at the given size.
///
/// The projection comes from `uniforms`, the same struct the GPU path uses.
#[must_use]
pub fn render(
    data: &DrawData,
    uniforms: &Uniforms,
    width: u32,
    height: u32,
    background: [f32; 3],
) -> Image {
    render_with(data, uniforms, (width, height), background, SUPERSAMPLE, false)
}

/// [`render`] with `ss` samples along each side of a pixel, and with `clear` on a transparent
/// ground: a pixel's alpha is the share of its samples that hit the model and its color the
/// average of theirs, so an edge is not mixed with `background`.
#[must_use]
pub fn render_with(
    data: &DrawData,
    uniforms: &Uniforms,
    (width, height): (u32, u32),
    background: [f32; 3],
    ss: u32,
    clear: bool,
) -> Image {
    let view = Mat4 { cols: uniforms.view };
    let proj = Mat4 { cols: uniforms.proj };
    let light = [uniforms.light_dir[0], uniforms.light_dir[1], uniforms.light_dir[2]];
    let params = uniforms.params;

    // Recover the frustum from the projection matrix rather than passing the
    // camera separately — one source of truth for the ray directions.
    let sx = proj.at(0, 0);
    let sy = proj.at(1, 1);

    // A twine segment is drawn here as its plain capsule: the twine pattern is the GPU shader's.
    let (twine_tubes, twine_ends): (Vec<CylinderInstance>, Vec<[SphereInstance; 2]>) =
        data.twines.iter().map(crate::render::TwineInstance::capsule).unzip();
    let all_spheres: Vec<SphereInstance> =
        data.spheres.iter().copied().chain(twine_ends.into_iter().flatten()).collect();
    let all_cylinders: Vec<CylinderInstance> =
        data.cylinders.iter().copied().chain(twine_tubes).collect();
    let spheres: Vec<ViewSphere> = all_spheres
        .iter()
        .map(|s: &SphereInstance| ViewSphere {
            centre: to_view(&view, s.centre),
            radius: s.radius,
            colour: s.colour,
        })
        .collect();
    let cylinders: Vec<ViewCylinder> = all_cylinders
        .iter()
        .map(|c: &CylinderInstance| ViewCylinder {
            a: to_view(&view, c.a),
            b: to_view(&view, c.b),
            radius: c.radius,
            colour_a: c.colour_a,
            colour_b: c.colour_b,
        })
        .collect();

    let ss = ss.max(1);
    let (sw, sh) = (width * ss, height * ss);
    let mut accum = vec![[0.0f32; 3]; (width * height) as usize];
    // Samples of each pixel that hit the model: its coverage on a transparent ground.
    let mut hits = vec![0u32; (width * height) as usize];

    // Screen-space tile binning: each instance is binned into the tiles its
    // screen-space bounding box covers, so the per-pixel loop is proportional
    // to local depth complexity instead of to the whole scene.
    let tiles_x = sw.div_ceil(TILE);
    let tiles_y = sh.div_ceil(TILE);
    let mut sphere_bins: Vec<Vec<u32>> = vec![Vec::new(); (tiles_x * tiles_y) as usize];
    let mut cyl_bins: Vec<Vec<u32>> = vec![Vec::new(); (tiles_x * tiles_y) as usize];

    // Project a view-space sphere to a screen-space AABB, inflating the radius
    // by the tangent-cone factor: the perspective silhouette is larger than the
    // great circle, and a tight box clips the edge of every sphere near the camera.
    let bin = |bins: &mut Vec<Vec<u32>>, centre: Vec3, radius: f32, idx: u32| {
        let d = length(centre).max(radius * 1.0001);
        let r = radius * d / (d * d - radius * radius).max(1e-8).sqrt();
        // Behind or straddling the eye plane: cannot be bounded in screen space,
        // so put it in every tile rather than lose it.
        if centre[2] > -r {
            for b in bins.iter_mut() {
                b.push(idx);
            }
            return;
        }
        let inv_z = -1.0 / centre[2];
        let (cx, cy) = (centre[0] * inv_z * sx, centre[1] * inv_z * sy);
        let (rx, ry) = (r * inv_z * sx, r * inv_z * sy);
        let to_px = |ndc: f32, n: u32| ((ndc + 1.0) * 0.5 * n as f32).floor();
        let to_py = |ndc: f32, n: u32| ((1.0 - ndc) * 0.5 * n as f32).floor();
        let x0 = (to_px(cx - rx, sw).max(0.0) as u32 / TILE).min(tiles_x - 1);
        let x1 = (to_px(cx + rx, sw).max(0.0) as u32 / TILE).min(tiles_x - 1);
        let y0 = (to_py(cy + ry, sh).max(0.0) as u32 / TILE).min(tiles_y - 1);
        let y1 = (to_py(cy - ry, sh).max(0.0) as u32 / TILE).min(tiles_y - 1);
        for ty in y0..=y1 {
            for tx in x0..=x1 {
                bins[(ty * tiles_x + tx) as usize].push(idx);
            }
        }
    };

    for (i, s) in spheres.iter().enumerate() {
        bin(&mut sphere_bins, s.centre, s.radius, i as u32);
    }
    for (i, c) in cylinders.iter().enumerate() {
        // Bound a cylinder by the sphere enclosing both caps — loose, but a
        // bond spans at most ~1.3 nm here so the waste is small.
        let mid = scale(add(c.a, c.b), 0.5);
        let r = length(sub(c.b, c.a)) * 0.5 + c.radius;
        bin(&mut cyl_bins, mid, r, i as u32);
    }

    for py in 0..sh {
        let ty = py / TILE;
        for px in 0..sw {
            let tile = (ty * tiles_x + px / TILE) as usize;
            // NDC at the sample centre, y up.
            let ndc_x = (px as f32 + 0.5) / sw as f32 * 2.0 - 1.0;
            let ndc_y = 1.0 - (py as f32 + 0.5) / sh as f32 * 2.0;
            // Undo the projection scales: the view-space ray through this pixel.
            let dir = normalize_or([ndc_x / sx, ndc_y / sy, -1.0], [0.0, 0.0, -1.0]);

            let mut best_t = f32::INFINITY;
            let mut hit: Option<Hit> = None;

            for &ci in &cyl_bins[tile] {
                let c = &cylinders[ci as usize];
                if let Some((t, n, s)) = hit_cylinder(dir, c.a, c.b, c.radius) {
                    if t < best_t {
                        best_t = t;
                        let base = [
                            c.colour_a[0] + (c.colour_b[0] - c.colour_a[0]) * s,
                            c.colour_a[1] + (c.colour_b[1] - c.colour_a[1]) * s,
                            c.colour_a[2] + (c.colour_b[2] - c.colour_a[2]) * s,
                        ];
                        hit = Some(Hit { p: scale(dir, t), n, base });
                    }
                }
            }
            for &si in &sphere_bins[tile] {
                let s = &spheres[si as usize];
                if let Some(t) = hit_sphere(dir, s.centre, s.radius) {
                    if t < best_t {
                        best_t = t;
                        let p = scale(dir, t);
                        hit = Some(Hit {
                            p,
                            n: scale(sub(p, s.centre), 1.0 / s.radius),
                            base: s.colour,
                        });
                    }
                }
            }

            let out = ((py / ss) * width + (px / ss)) as usize;
            let c = match hit {
                Some(h) => {
                    hits[out] += 1;
                    shade(h.base, h.n, h.p, light, params)
                }
                None if clear => continue,
                None => background,
            };
            let inv = 1.0 / (ss * ss) as f32;
            for k in 0..3 {
                accum[out][k] += c[k] * inv;
            }
        }
    }

    let n = (ss * ss) as f32;
    let mut rgba = Vec::with_capacity((width * height * 4) as usize);
    for (c, &k) in accum.iter().zip(&hits) {
        // On a transparent ground the sum covers the hits alone: rescaled to their average.
        let (c, a) = match (clear, k) {
            (false, _) => (*c, 255),
            (true, 0) => ([0.0; 3], 0),
            (true, k) => (c.map(|v| v * n / k as f32), (k as f32 / n * 255.0).round() as u8),
        };
        let s = c.map(|v| (v.clamp(0.0, 1.0) * 255.0 + 0.5) as u8);
        rgba.extend_from_slice(&[s[0], s[1], s[2], a]);
    }
    Image { width, height, rgba }
}

/// The background color the renders use, as an sRGB byte triple.
#[must_use]
pub fn background_srgb8() -> [u8; 3] {
    to_srgb8(colour::srgb_hex(colour::palette::BACKGROUND))
}

#[cfg(test)]
#[path = "tests/raster.rs"]
mod tests;
