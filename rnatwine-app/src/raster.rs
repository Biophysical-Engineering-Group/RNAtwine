//! A CPU rasteriser for the same [`DrawData`] the GPU pipelines consume.
//!
//! # Why this exists
//!
//! This sandbox has **no GPU**: `MTLCreateSystemDefaultDevice()` returns NULL,
//! so wgpu finds no Metal adapter and no wgpu code can execute here — the
//! `Headless` path in [`crate::offscreen`] is written and compiled but cannot
//! be run until the app is launched on a machine with a display server. The
//! renderer brief nevertheless requires headless PNGs of every fixture as the
//! evidence that KL halves, crossovers and open loops appear where the metrics
//! say they are.
//!
//! This module supplies that evidence without a GPU, and it is careful about
//! what it is:
//!
//! * It consumes **the same [`DrawData`]** that
//!   [`crate::build_draw::build`] hands to the GPU — the same instances, the
//!   same colours, the same ids. So it verifies the *scene*, which is where
//!   every topology decision lives.
//! * It uses **the same analytic intersections** as the impostor shaders
//!   (ray-sphere, ray-capped-cylinder) and the same 0..1 depth convention, so a
//!   sphere occludes a bond here exactly as it would on the GPU.
//! * It is **not** a claim that the wgpu pipelines execute correctly. Those are
//!   verified as far as this machine allows — WGSL parsed, validated and
//!   translated to Metal Shading Language by naga, the same front end wgpu uses
//!   (see `tests/shaders.rs`) — and their first real execution will be on the
//!   user's machine. PORT_LOG.md records this split honestly.
//!
//! The rasteriser is deliberately simple (no antialiasing beyond 2x2
//! supersampling, one directional light plus fill matching `common.wgsl`),
//! because its job is to answer "is the crossover drawn between those two
//! helices" and not to be pretty.

use crate::render::{CylinderInstance, DrawData, SphereInstance, Uniforms};
use rnatwine_run::colour::{self, to_srgb8};
use rnatwine_run::math::{add, dot, length, normalize_or, scale, sub, Mat4, Vec3};

/// Supersampling factor per axis. 2 means each output pixel is the mean of 4
/// samples — enough to keep a 0.03 nm rung from aliasing into invisibility at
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
        for px in self.rgba.chunks_exact(4) {
            if (0..3).any(|k| px[k].abs_diff(background[k]) > tol) {
                n += 1;
            }
        }
        n as f64 / (self.width as f64 * self.height as f64)
    }

    /// Count pixels whose colour is within `tol` of `want` in every channel.
    ///
    /// This is how a render test asserts that a *class* of geometry appears: KL
    /// bonds are drawn in a specific red, crossovers in a specific green, so
    /// counting those pixels asks whether that class was drawn at all.
    #[must_use]
    pub fn count_near(&self, want: [u8; 3], tol: u8) -> usize {
        self.rgba
            .chunks_exact(4)
            .filter(|px| (0..3).all(|k| px[k].abs_diff(want[k]) <= tol))
            .count()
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
    /// Base colour before shading.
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
                    best = Some((
                        t,
                        normalize_or(sub(p, add(a, scale(axis, s))), [0.0, 0.0, 1.0]),
                    ));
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

/// Lighting, matching `common.wgsl::shade` term for term.
fn shade(base: [f32; 3], n: Vec3, view_pos: Vec3, light: Vec3, ambient: f32) -> [f32; 3] {
    let n = normalize_or(n, [0.0, 0.0, 1.0]);
    let l = normalize_or(light, [0.0, 0.0, 1.0]);
    let diffuse = dot(n, l).max(0.0);
    let fill = dot(n, normalize_or([-l[0], -l[1], 0.35], [0.0, 0.0, 1.0])).max(0.0) * 0.25;
    let v = normalize_or(scale(view_pos, -1.0), [0.0, 0.0, 1.0]);
    let rim = (1.0 - dot(n, v).max(0.0)).powi(3) * 0.18;
    [
        base[0] * (ambient + (1.0 - ambient) * (diffuse + fill)) + rim,
        base[1] * (ambient + (1.0 - ambient) * (diffuse + fill)) + rim,
        base[2] * (ambient + (1.0 - ambient) * (diffuse + fill)) + rim,
    ]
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
/// The projection is read back out of the uniform block, so this rasteriser and
/// the GPU path cannot disagree about the camera: they are handed the identical
/// struct.
#[must_use]
pub fn render(
    data: &DrawData,
    uniforms: &Uniforms,
    width: u32,
    height: u32,
    background: [f32; 3],
) -> Image {
    let view = Mat4 {
        cols: uniforms.view,
    };
    let proj = Mat4 {
        cols: uniforms.proj,
    };
    let light = [
        uniforms.light_dir[0],
        uniforms.light_dir[1],
        uniforms.light_dir[2],
    ];
    let ambient = uniforms.params[0];

    // Recover the frustum from the projection matrix rather than passing the
    // camera separately — one source of truth for the ray directions.
    let sx = proj.at(0, 0);
    let sy = proj.at(1, 1);

    let spheres: Vec<ViewSphere> = data
        .spheres
        .iter()
        .map(|s: &SphereInstance| ViewSphere {
            centre: to_view(&view, s.centre),
            radius: s.radius,
            colour: s.colour,
        })
        .collect();
    let cylinders: Vec<ViewCylinder> = data
        .cylinders
        .iter()
        .map(|c: &CylinderInstance| ViewCylinder {
            a: to_view(&view, c.a),
            b: to_view(&view, c.b),
            radius: c.radius,
            colour_a: c.colour_a,
            colour_b: c.colour_b,
        })
        .collect();

    let ss = SUPERSAMPLE;
    let (sw, sh) = (width * ss, height * ss);
    let mut accum = vec![[0.0f32; 3]; (width * height) as usize];

    // Screen-space tile binning. Testing every instance against every pixel is
    // O(pixels x instances): at 2573 nt that is 1.4M pixels x ~9k instances,
    // which measured 55 s for the 194-nt fixture alone and would be tens of
    // minutes for the nanopore. Binning each instance into the tiles its
    // screen-space bounding box covers makes the per-pixel loop proportional to
    // local depth complexity instead of to the whole scene.
    let tiles_x = sw.div_ceil(TILE);
    let tiles_y = sh.div_ceil(TILE);
    let mut sphere_bins: Vec<Vec<u32>> = vec![Vec::new(); (tiles_x * tiles_y) as usize];
    let mut cyl_bins: Vec<Vec<u32>> = vec![Vec::new(); (tiles_x * tiles_y) as usize];

    // Project a view-space sphere to a screen-space AABB. The radius is inflated
    // by the tangent-cone factor for the same reason the impostor quad is: the
    // perspective silhouette is larger than the great circle, and a tight box
    // clips the edge of every sphere near the camera.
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
                        hit = Some(Hit {
                            p: scale(dir, t),
                            n,
                            base,
                        });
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

            let c = match hit {
                Some(h) => shade(h.base, h.n, h.p, light, ambient),
                None => background,
            };
            let out = ((py / ss) * width + (px / ss)) as usize;
            let inv = 1.0 / (ss * ss) as f32;
            for k in 0..3 {
                accum[out][k] += c[k] * inv;
            }
        }
    }

    let mut rgba = Vec::with_capacity((width * height * 4) as usize);
    for c in &accum {
        let s = to_srgb8(*c);
        rgba.extend_from_slice(&[s[0], s[1], s[2], 255]);
    }
    Image {
        width,
        height,
        rgba,
    }
}

/// The background colour the renders use, as an sRGB byte triple.
#[must_use]
pub fn background_srgb8() -> [u8; 3] {
    to_srgb8(colour::srgb_hex(colour::palette::BACKGROUND))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnatwine_run::camera::{Bounds, Camera};

    fn uniforms_for(cam: &Camera, r: f32, w: u32, h: u32) -> Uniforms {
        Uniforms::new(
            &cam.view(),
            &cam.projection(w as f32 / h as f32, r),
            w as f32,
            h as f32,
        )
    }

    #[test]
    fn a_single_sphere_renders_centred_and_round() {
        let data = DrawData {
            spheres: vec![SphereInstance {
                centre: [0.0, 0.0, 0.0],
                radius: 1.0,
                colour: [1.0, 1.0, 1.0],
                id: 0,
            }],
            cylinders: vec![],
        };
        let b = Bounds {
            min: [-1.0; 3],
            max: [1.0; 3],
        };
        let cam = Camera::framing(&b, 0.8);
        let img = render(
            &data,
            &uniforms_for(&cam, b.radius(), 128, 128),
            128,
            128,
            [0.0; 3],
        );
        let bounds = img.ink_bounds([0, 0, 0], 8).expect("nothing drawn");
        let (x0, y0, x1, y1) = bounds;
        // Round: the ink bounding box must be square to within a pixel.
        assert!(
            ((x1 - x0) as i32 - (y1 - y0) as i32).abs() <= 2,
            "{bounds:?}"
        );
        // Centred: its midpoint is the image centre.
        assert!((((x0 + x1) / 2) as i32 - 64).abs() <= 2, "{bounds:?}");
        assert!((((y0 + y1) / 2) as i32 - 64).abs() <= 2, "{bounds:?}");
    }

    #[test]
    fn a_nearer_sphere_occludes_a_farther_one() {
        // Depth ordering is the property that makes the picture readable, and it
        // is independent of draw order — the far sphere is submitted second.
        let data = DrawData {
            spheres: vec![
                SphereInstance {
                    centre: [0.0, 0.0, 2.0],
                    radius: 1.0,
                    colour: [1.0, 0.0, 0.0],
                    id: 0,
                },
                SphereInstance {
                    centre: [0.0, 0.0, -2.0],
                    radius: 1.0,
                    colour: [0.0, 1.0, 0.0],
                    id: 1,
                },
            ],
            cylinders: vec![],
        };
        let b = Bounds {
            min: [-1.0, -1.0, -3.0],
            max: [1.0, 1.0, 3.0],
        };
        let cam = Camera::framing(&b, 0.8);
        let img = render(
            &data,
            &uniforms_for(&cam, b.radius(), 96, 96),
            96,
            96,
            [0.0; 3],
        );
        let centre = ((48 * 96 + 48) * 4) as usize;
        let px = &img.rgba[centre..centre + 3];
        assert!(
            px[0] > px[1],
            "the near (red) sphere did not occlude the far one: {px:?}"
        );
    }

    #[test]
    fn a_cylinder_renders_as_a_bar_along_its_axis() {
        let data = DrawData {
            spheres: vec![],
            cylinders: vec![CylinderInstance {
                a: [-3.0, 0.0, 0.0],
                radius: 0.2,
                b: [3.0, 0.0, 0.0],
                _pad: 0.0,
                colour_a: [1.0, 1.0, 1.0],
                id_a: 0,
                colour_b: [1.0, 1.0, 1.0],
                id_b: 1,
            }],
        };
        let b = Bounds {
            min: [-3.0, -0.2, -0.2],
            max: [3.0, 0.2, 0.2],
        };
        let cam = Camera::framing(&b, 0.8);
        let img = render(
            &data,
            &uniforms_for(&cam, b.radius(), 200, 200),
            200,
            200,
            [0.0; 3],
        );
        let (x0, y0, x1, y1) = img.ink_bounds([0, 0, 0], 8).expect("nothing drawn");
        // Much wider than tall: a 6 x 0.4 bar seen face-on.
        assert!(
            (x1 - x0) > 5 * (y1 - y0),
            "not a bar: {:?}",
            (x0, y0, x1, y1)
        );
    }

    #[test]
    fn the_colour_gradient_runs_along_the_bond() {
        // The HTML viewer gets a chain gradient free from 3Dmol's two-half
        // sticks; the impostor reproduces it by interpolating endpoint colours,
        // and this is the assertion that it actually varies.
        let data = DrawData {
            spheres: vec![],
            cylinders: vec![CylinderInstance {
                a: [-3.0, 0.0, 0.0],
                radius: 0.4,
                b: [3.0, 0.0, 0.0],
                _pad: 0.0,
                colour_a: [1.0, 0.0, 0.0],
                id_a: 0,
                colour_b: [0.0, 0.0, 1.0],
                id_b: 1,
            }],
        };
        let b = Bounds {
            min: [-3.0, -0.4, -0.4],
            max: [3.0, 0.4, 0.4],
        };
        let cam = Camera::framing(&b, 0.8);
        let img = render(
            &data,
            &uniforms_for(&cam, b.radius(), 200, 200),
            200,
            200,
            [0.0; 3],
        );
        let at = |x: u32| {
            let i = ((100 * 200 + x) * 4) as usize;
            [img.rgba[i], img.rgba[i + 1], img.rgba[i + 2]]
        };
        let (l, r) = (at(60), at(140));
        assert!(l[0] > l[2], "left end should be red-dominant: {l:?}");
        assert!(r[2] > r[0], "right end should be blue-dominant: {r:?}");
    }

    #[test]
    fn an_empty_scene_renders_pure_background() {
        let img = render(
            &DrawData::default(),
            &Uniforms::new(&Mat4::identity(), &Mat4::identity(), 32.0, 32.0),
            32,
            32,
            [0.0; 3],
        );
        assert_eq!(img.ink_fraction([0, 0, 0], 2), 0.0);
    }
}
