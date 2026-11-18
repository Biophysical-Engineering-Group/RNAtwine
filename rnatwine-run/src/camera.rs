//! Arcball camera, and the framing transform that makes a design's default view reproducible.
//!
//! [`canonical_frame`] fixes `principal_frame`'s arbitrary axis signs: each axis is oriented so the 5' terminus is non-negative on it, then axis 3 is re-flipped if that leaves a mirrored frame.
//!
//! A near-zero coordinate falls back to the first nucleotide clearing the sign deadband.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::analysis::report::principal_frame;
use rnatwine_core::geom::Positions;

use crate::math::{
    add, cross, dot, length, normalize_or, quat_axis_angle, quat_mul, quat_normalize, scale, sub,
    Mat4, Vec3,
};

/// A coordinate closer to zero than this (nm) is not a usable sign reference.
pub const SIGN_DEADBAND: f64 = 1e-6;

/// Zoom per scroll point: `exp(0.0015)` closer per point scrolled up.
pub const ZOOM_PER_SCROLL_POINT: f32 = 0.0015;

/// Largest zoom factor one input event applies, either way.
pub const ZOOM_STEP_MAX: f32 = 1.25;

/// Farthest a pan carries the orbit target from the framing's, in framing distances.
pub const PAN_REACH: f32 = 1.0;

/// Closest the eye comes to the target, as a fraction of the framing distance.
pub const ZOOM_NEAR_FRACTION: f32 = 0.05;

/// Farthest the eye goes from the target, as a multiple of the framing distance.
pub const ZOOM_FAR_MULTIPLE: f32 = 20.0;

/// The result of [`canonical_frame`]: principal-axis coordinates with a
/// reproducible sign, plus the flips that were applied.
#[derive(Debug, Clone)]
pub struct CanonicalFrame {
    /// The projected coordinates, sign-fixed.
    pub pos: Positions,
    /// `+1.0` or `-1.0` per axis, as applied to `principal_frame`'s output.
    pub flips: [f64; 3],
    /// Index of the nucleotide that decided each axis' sign. `None` when the
    /// design is degenerate on that axis and the sign defaulted to `+1`.
    pub reference_nt: [Option<usize>; 3],
    /// The centroid subtracted before projection, in the input frame, nm; with `axes` it maps
    /// other points (e.g. PDB atoms) into this frame.
    pub centre: [f64; 3],
    /// The sign-fixed principal axes as ROWS, so `y = axes * (x - centre)`.
    pub axes: [[f64; 3]; 3],
}

impl CanonicalFrame {
    /// Map a point from the input frame into this canonical frame.
    #[must_use]
    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let d = [p[0] - self.centre[0], p[1] - self.centre[1], p[2] - self.centre[2]];
        [
            self.axes[0][0] * d[0] + self.axes[0][1] * d[1] + self.axes[0][2] * d[2],
            self.axes[1][0] * d[0] + self.axes[1][1] * d[1] + self.axes[1][2] * d[2],
            self.axes[2][0] * d[0] + self.axes[2][1] * d[1] + self.axes[2][2] * d[2],
        ]
    }
}

/// Project onto principal axes with a **reproducible** sign convention (see module docs).
///
/// `reference` passes through to `principal_frame` unchanged; supply built geometry to share a frame across an overlay.
#[must_use]
pub fn canonical_frame(pos: &Positions, reference: Option<&Positions>) -> CanonicalFrame {
    let projected = principal_frame(pos, reference);
    let n = projected.len();
    let mut flips = [1.0f64; 3];
    let mut reference_nt: [Option<usize>; 3] = [None; 3];

    for (axis, flip) in flips.iter_mut().enumerate() {
        // Scan 5'->3' for the first nucleotide that clears the deadband.
        for i in 0..n {
            let v = projected.row(i)[axis];
            if v.abs() > SIGN_DEADBAND {
                *flip = if v < 0.0 { -1.0 } else { 1.0 };
                reference_nt[axis] = Some(i);
                break;
            }
        }
    }

    // Recomputed exactly as `principal_frame` does (centroid/axes from `reference` when given) so the two can't drift.
    let refp = reference.unwrap_or(pos);
    let rrows: Vec<rnatwine_core::geom::Vec3> = refp.rows().collect();
    let centre = rnatwine_core::linalg::mean(&rrows);
    let centred: Vec<rnatwine_core::geom::Vec3> =
        rrows.iter().map(|&r| [r[0] - centre[0], r[1] - centre[1], r[2] - centre[2]]).collect();
    let (vt, _sig) = rnatwine_core::linalg::svd_right(&centred);

    // RNA is chiral, so a left-handed frame renders a mirror image. Two things can make the
    // frame left-handed and both must be counted: an odd number of sign flips above, and
    // `svd_right` itself, whose descending sort of the columns can be an odd permutation
    // (`det(vt) = -1`) depending on the design's own extents. Fold both parities in and
    // reflip axis 3.
    if flips[0] * flips[1] * flips[2] * rnatwine_core::linalg::det(&vt) < 0.0 {
        flips[2] = -flips[2];
        reference_nt[2] = None;
    }

    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let r = projected.row(i);
            [r[0] * flips[0], r[1] * flips[1], r[2] * flips[2]]
        })
        .collect();

    let axes = [
        [vt[0][0] * flips[0], vt[0][1] * flips[0], vt[0][2] * flips[0]],
        [vt[1][0] * flips[1], vt[1][1] * flips[1], vt[1][2] * flips[1]],
        [vt[2][0] * flips[2], vt[2][1] * flips[2], vt[2][2] * flips[2]],
    ];

    CanonicalFrame { pos: Positions::from_rows(&rows), flips, reference_nt, centre, axes }
}

/// An axis-aligned bounding box in world space, with a center and a radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bounds {
    pub min: Vec3,
    pub max: Vec3,
}

impl Bounds {
    /// Bounds of a point cloud. An empty cloud gives a unit box at the origin
    /// rather than infinities, so a camera built from it is still finite.
    #[must_use]
    pub fn of(points: &[Vec3]) -> Self {
        if points.is_empty() {
            return Self { min: [-0.5; 3], max: [0.5; 3] };
        }
        let mut min = points[0];
        let mut max = points[0];
        for p in points {
            for k in 0..3 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        Self { min, max }
    }

    #[must_use]
    pub fn centre(&self) -> Vec3 {
        scale(add(self.min, self.max), 0.5)
    }

    /// Radius of the enclosing sphere, floored so a degenerate cloud still
    /// yields a usable camera distance.
    #[must_use]
    pub fn radius(&self) -> f32 {
        (0.5 * length(sub(self.max, self.min))).max(1e-3)
    }
}

/// A named camera orientation. See [`Camera::view_preset`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ViewPreset {
    /// Down the canonical normal — the default.
    Canonical,
    /// Along the longest principal axis. Readable when the canonical frame is
    /// edge-on.
    DownLong,
    /// Along the second principal axis.
    DownSecond,
    /// Canonical, rolled a quarter turn.
    RollQuarter,
}

/// Aspect ratio of each preset's view, so the UI can preview them (measurements only).
#[must_use]
pub fn framing_aspects(bounds: &Bounds) -> [(ViewPreset, f32); 3] {
    let e = [
        (bounds.max[0] - bounds.min[0]).max(1e-6),
        (bounds.max[1] - bounds.min[1]).max(1e-6),
        (bounds.max[2] - bounds.min[2]).max(1e-6),
    ];
    // Each preset views two of the three axes; the aspect is the longer over the
    // shorter, so 1.0 is a square view and larger is more slab-like.
    let ratio = |a: f32, b: f32| (a / b).max(b / a);
    [
        // Canonical looks down z, showing x against y.
        (ViewPreset::Canonical, ratio(e[0], e[1])),
        // DownLong looks down x, showing y against z — the cross-section.
        (ViewPreset::DownLong, ratio(e[1], e[2])),
        // DownSecond looks down y, showing x against z.
        (ViewPreset::DownSecond, ratio(e[0], e[2])),
    ]
}

/// Time constant of [`Camera::glide_to`], s: most of a recentring is done in a third of a second.
pub const GLIDE_TAU_S: f32 = 0.1;

/// Turntable/arcball camera orbiting a target point. Orientation is a quaternion: Euler
/// angles gimbal-lock looking straight down a flat structure's normal.
#[derive(Debug, Clone)]
pub struct Camera {
    /// Point the camera orbits.
    pub target: Vec3,
    /// Orientation of the camera basis relative to world axes.
    pub rotation: [f32; 4],
    /// Eye distance from `target`.
    pub distance: f32,
    /// Vertical field of view, radians.
    pub fov_y: f32,
    /// The framing this camera was reset to, so `reset` needs no scene access.
    home: (Vec3, f32),
}

impl Camera {
    /// Frame a bounding box: target its center, back off far enough that the
    /// enclosing sphere fits the vertical field of view with a small margin.
    #[must_use]
    pub fn framing(bounds: &Bounds, fov_y: f32) -> Self {
        let target = bounds.centre();
        let distance = Self::fit_distance(bounds.radius(), fov_y);
        Self {
            target,
            // Identity looks down -Z at the xy plane, which after
            // `canonical_frame` is the plane a flat origami lies in.
            rotation: [0.0, 0.0, 0.0, 1.0],
            distance,
            fov_y,
            home: (target, distance),
        }
    }

    /// The vertical field of view drawn in a viewport of `aspect` (width over height):
    /// [`Self::fov_y`] in one at least as wide as it is high, and opened up in a narrower one
    /// so that the horizontal field is `fov_y`. A framing therefore fits a view of any shape:
    /// its sphere is fitted to the field of the shorter side.
    #[must_use]
    pub fn fov_for(&self, aspect: f32) -> f32 {
        if aspect >= 1.0 {
            self.fov_y
        } else {
            2.0 * ((self.fov_y * 0.5).tan() / aspect.max(1e-3)).atan()
        }
    }

    fn fit_distance(radius: f32, fov_y: f32) -> f32 {
        // 1.25 leaves a margin so spheres at the silhouette are not clipped by
        // the frustum edge; their radius is not in `bounds`.
        (radius / (fov_y * 0.5).tan() * 1.25).max(1e-2)
    }

    /// Return to the framing this camera was constructed with.
    pub fn reset(&mut self) {
        self.target = self.home.0;
        self.distance = self.home.1;
        self.rotation = [0.0, 0.0, 0.0, 1.0];
    }

    /// Glide the orbit target toward `to`: over `dt` seconds it closes `1 - e^(-dt / tau)` of
    /// the gap, [`GLIDE_TAU_S`] being tau, and it lands on `to` once the gap is under a
    /// thousandth of the eye distance. Rotation and distance are untouched. Returns whether it
    /// is still moving, i.e. another frame is wanted.
    pub fn glide_to(&mut self, to: Vec3, dt: f32) -> bool {
        let gap = sub(to, self.target);
        if length(gap) <= 1e-3 * self.distance.max(1e-6) {
            self.target = to;
            return false;
        }
        let k = 1.0 - (-dt.max(0.0) / GLIDE_TAU_S).exp();
        self.target = add(self.target, scale(gap, k));
        true
    }

    /// Move with the scene: when every drawn point moves by `x -> r x + t` (`r` a rotation,
    /// rows `r[row][col]`), the camera moves the same way, so the picture on screen does not
    /// change. For a scene rebuilt in a different frame, e.g. after an edit.
    pub fn follow(&mut self, r: [[f32; 3]; 3], t: Vec3) {
        let apply = |p: Vec3| {
            [
                r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2] + t[0],
                r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2] + t[1],
                r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2] + t[2],
            ]
        };
        self.target = apply(self.target);
        self.home.0 = apply(self.home.0);
        self.rotation = quat_normalize(quat_mul(crate::math::quat_from_mat3(r), self.rotation));
    }

    /// Re-fit to new bounds, keeping the current orientation.
    pub fn refit(&mut self, bounds: &Bounds) {
        self.home = (bounds.centre(), Self::fit_distance(bounds.radius(), self.fov_y));
        self.target = self.home.0;
        self.distance = self.home.1;
    }

    /// World-space camera basis: right, up, forward (forward points at the
    /// target).
    #[must_use]
    pub fn basis(&self) -> (Vec3, Vec3, Vec3) {
        let m = Mat4::from_quat(self.rotation);
        let right = m.transform_dir([1.0, 0.0, 0.0]);
        let up = m.transform_dir([0.0, 1.0, 0.0]);
        let forward = m.transform_dir([0.0, 0.0, -1.0]);
        (right, up, forward)
    }

    #[must_use]
    pub fn eye(&self) -> Vec3 {
        let (_, _, fwd) = self.basis();
        sub(self.target, scale(fwd, self.distance))
    }

    #[must_use]
    pub fn view(&self) -> Mat4 {
        let (_, up, _) = self.basis();
        Mat4::look_at(self.eye(), self.target, up)
    }

    /// Near and far planes from the current distance and scene radius; near stays >= `distance/1000`.
    #[must_use]
    pub fn depth_range(&self, scene_radius: f32) -> (f32, f32) {
        let far = (self.distance + scene_radius * 2.0).max(1.0);
        let near = (self.distance - scene_radius * 2.0).max(self.distance / 1000.0).max(1e-3);
        (near, far)
    }

    #[must_use]
    pub fn projection(&self, aspect: f32, scene_radius: f32) -> Mat4 {
        let (near, far) = self.depth_range(scene_radius);
        Mat4::perspective(self.fov_for(aspect), aspect.max(1e-3), near, far)
    }

    #[must_use]
    pub fn view_projection(&self, aspect: f32, scene_radius: f32) -> Mat4 {
        self.projection(aspect, scene_radius).mul(&self.view())
    }

    /// Orbit by a screen drag `(dx, dy)`, in fractions of viewport height, about the camera's
    /// own right/up axes so a drag stays attached to the object.
    pub fn orbit(&mut self, dx: f32, dy: f32) {
        let (right, up, _) = self.basis();
        let qy = quat_axis_angle(up, -dx * std::f32::consts::PI);
        let qx = quat_axis_angle(right, -dy * std::f32::consts::PI);
        self.rotation = quat_normalize(quat_mul(quat_mul(qy, qx), self.rotation));
        self.keep_finite();
    }

    /// Pan by a screen drag, in fractions of viewport height, scaled by the world height at
    /// the target plane so a drag tracks the cursor at any zoom.
    ///
    /// The target stays within [`PAN_REACH`] framing distances of the framing's own, so a
    /// drag, however long, cannot carry the design out of reach of the view.
    pub fn pan(&mut self, dx: f32, dy: f32) {
        let (right, up, _) = self.basis();
        let world_per_frac = 2.0 * self.distance * (self.fov_y * 0.5).tan();
        let moved = add(
            self.target,
            add(scale(right, -dx * world_per_frac), scale(up, dy * world_per_frac)),
        );
        let (off, far) = (sub(moved, self.home.0), self.home.1 * PAN_REACH);
        let d = length(off);
        self.target = if d > far { add(self.home.0, scale(off, far / d)) } else { moved };
        self.keep_finite();
    }

    /// Zoom by a scroll delta. Multiplicative, so each notch is the same
    /// perceived step whether the camera is near or far.
    pub fn zoom(&mut self, delta: f32) {
        if delta.is_finite() {
            // Bound the exponent first: a large burst would overflow `exp` to infinity.
            let most = ZOOM_STEP_MAX.ln();
            self.zoom_by((delta * ZOOM_PER_SCROLL_POINT).clamp(-most, most).exp());
        }
    }

    /// Zoom by a factor, `> 1` moving closer: a trackpad pinch. One call moves at most
    /// [`ZOOM_STEP_MAX`] either way, so a fast flick or a scroll burst cannot throw the
    /// design out of view in a single frame, and the distance stays within
    /// [`ZOOM_NEAR_FRACTION`]..[`ZOOM_FAR_MULTIPLE`] of the framing distance.
    pub fn zoom_by(&mut self, factor: f32) {
        if !factor.is_finite() || factor <= 0.0 {
            return;
        }
        let step = factor.clamp(1.0 / ZOOM_STEP_MAX, ZOOM_STEP_MAX);
        let home = self.home.1;
        self.distance =
            (self.distance / step).clamp(home * ZOOM_NEAR_FRACTION, home * ZOOM_FAR_MULTIPLE);
        self.keep_finite();
    }

    /// Return to the framing when any camera value is not finite, so a bad input can never
    /// leave the viewport blank until the view is reset by hand.
    pub fn keep_finite(&mut self) {
        let ok = self.distance.is_finite()
            && self.distance > 0.0
            && self.target.iter().all(|v| v.is_finite())
            && self.rotation.iter().all(|v| v.is_finite());
        if !ok {
            self.reset();
        }
    }

    /// Snap to a named view. Rotates the camera only; geometry and reported numbers are untouched.
    pub fn view_preset(&mut self, preset: ViewPreset) {
        // The canonical frame is x = longest principal axis, y = second,
        // z = normal, and identity looks down -Z.
        let h = std::f32::consts::FRAC_PI_4;
        self.rotation = match preset {
            ViewPreset::Canonical => [0.0, 0.0, 0.0, 1.0],
            // 90 deg about Y: the eye moves onto the X axis, so the view runs
            // ALONG the longest principal axis.
            ViewPreset::DownLong => [0.0, h.sin(), 0.0, h.cos()],
            // 90 deg about X: the eye moves onto the Y axis.
            ViewPreset::DownSecond => [-h.sin(), 0.0, 0.0, h.cos()],
            // A quarter roll about the view axis: the same view, turned upright,
            // for a wide-flat design in a tall-narrow panel.
            ViewPreset::RollQuarter => [0.0, 0.0, h.sin(), h.cos()],
        };
    }

    /// Roll about the view direction, radians.
    pub fn roll(&mut self, angle: f32) {
        let (_, _, fwd) = self.basis();
        self.rotation = quat_normalize(quat_mul(quat_axis_angle(fwd, angle), self.rotation));
    }

    /// World-space ray `(origin, unit direction)` through a viewport point in normalized device
    /// coordinates (`x`, `y` in `-1..1`, `y` up), for CPU picking.
    #[must_use]
    pub fn ray(&self, ndc_x: f32, ndc_y: f32, aspect: f32) -> (Vec3, Vec3) {
        let (right, up, fwd) = self.basis();
        let t = (self.fov_for(aspect) * 0.5).tan();
        let dir = add(fwd, add(scale(right, ndc_x * t * aspect), scale(up, ndc_y * t)));
        (self.eye(), normalize_or(dir, fwd))
    }
}

/// Distance from a point to a ray, and the closest-approach parameter along it.
/// Returns `None` when the closest approach is behind the origin — not pickable.
#[must_use]
pub fn ray_point_distance(origin: Vec3, dir: Vec3, p: Vec3) -> Option<(f32, f32)> {
    let w = sub(p, origin);
    let t = dot(w, dir);
    if t <= 0.0 {
        return None;
    }
    let closest = add(origin, scale(dir, t));
    Some((length(sub(p, closest)), t))
}

/// Determinant contributed by the three axis flips alone, for tests. NOT the frame's
/// determinant: `svd_right`'s sort contributes its own parity, so assert on
/// `det(frame.axes)` for handedness.
#[must_use]
#[cfg(test)]
fn frame_det(flips: [f64; 3]) -> f64 {
    flips[0] * flips[1] * flips[2]
}

/// Right-handedness check on an explicit basis, for tests.
#[must_use]
pub fn is_right_handed(a: Vec3, b: Vec3, c: Vec3) -> bool {
    dot(cross(a, b), c) > 0.0
}

#[cfg(test)]
#[path = "tests/camera.rs"]
mod tests;
