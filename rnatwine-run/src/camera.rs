//! Arcball camera, and the framing transform that makes a design's default view
//! reproducible.
//!
//! # The axis-sign problem, and how this module fixes it
//!
//! `rnatwine_core::analysis::report::principal_frame` projects a structure onto
//! its principal axes so a flat origami lies in the xy plane — exactly the
//! transform a default camera framing wants. But its doc comment records that
//! **the axis signs are arbitrary and do not match numpy**: a singular vector is
//! defined only up to sign, LAPACK and the port's Jacobi SVD resolve it
//! differently, and here (unlike in `kabsch_rotation`, where the signs cancel)
//! the ambiguity reaches the output.
//!
//! No metric reads it, so the physics is unaffected — but a viewer that framed
//! straight off `principal_frame` would show the same design mirrored about a
//! principal plane from one run to the next, and a screenshot could not be
//! compared against an earlier one. PORT_LOG.md hands this to whoever needs a
//! reproducible sign.
//!
//! [`canonical_frame`] fixes it with a rule that depends only on the structure,
//! never on the SVD's internal tie-breaking:
//!
//! 1. Each axis is oriented so the **5' terminus** (nucleotide 0) has a
//!    non-negative coordinate on it. Nucleotide 0 is a property of the design,
//!    identical in both codebases.
//! 2. If two axes are flipped the handedness is preserved; if one or three are,
//!    the frame becomes left-handed and the structure renders mirrored. So after
//!    step 1 the **third** axis is flipped again whenever the determinant is
//!    negative, restoring a right-handed frame.
//! 3. A coordinate within `SIGN_DEADBAND` of zero cannot be used as a sign
//!    reference — the comparison would be decided by float noise. The rule then
//!    falls through to the first nucleotide (scanning 5'->3') whose coordinate on
//!    that axis clears the band, and to `+1` if the whole design is degenerate
//!    on that axis.
//!
//! Rule 3 matters in practice: a symmetric design can place nucleotide 0 almost
//! exactly on a principal plane, and there the raw rule would be a coin flip.

use rnatwine_core::analysis::report::principal_frame;
use rnatwine_core::geom::Positions;

use crate::math::{
    add, cross, dot, length, normalize_or, quat_axis_angle, quat_mul, quat_normalize, scale, sub,
    Mat4, Vec3,
};

/// A coordinate closer to zero than this (nm) is not a usable sign reference.
///
/// 1e-6 nm is 1e-5 A: four orders below the 0.34 nm rise, so no real structural
/// feature falls inside it, and far above the ~1e-13 nm noise of the projection
/// itself.
pub const SIGN_DEADBAND: f64 = 1e-6;

/// The result of [`canonical_frame`]: principal-axis coordinates with a
/// reproducible sign, plus the flips that were applied.
#[derive(Debug, Clone)]
pub struct CanonicalFrame {
    /// The projected coordinates, sign-fixed.
    pub pos: Positions,
    /// `+1.0` or `-1.0` per axis, as applied to `principal_frame`'s output.
    /// Recorded so a caller can report *that* a flip happened rather than
    /// silently producing a different picture.
    pub flips: [f64; 3],
    /// Index of the nucleotide that decided each axis' sign. `None` when the
    /// design is degenerate on that axis and the sign defaulted to `+1`.
    pub reference_nt: [Option<usize>; 3],
    /// The centroid that was subtracted before projection, in the input frame, nm.
    ///
    /// Kept with `axes` so the transform itself — not only its result on the
    /// nucleotide cloud — can be applied to OTHER points in the input frame. The
    /// atomistic view needs exactly that: PDB atoms arrive in the design's own
    /// coordinates, and drawing them beside a canonically framed coarse structure
    /// without this transform puts a correct-looking molecule in the wrong place.
    pub centre: [f64; 3],
    /// The sign-fixed principal axes as ROWS, so `y = axes * (x - centre)`.
    pub axes: [[f64; 3]; 3],
}

impl CanonicalFrame {
    /// Map a point from the input frame into this canonical frame.
    ///
    /// The same map `canonical_frame` applied to the nucleotide cloud, exposed for
    /// callers holding other points in the same input frame (atoms, in practice).
    #[must_use]
    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let d = [
            p[0] - self.centre[0],
            p[1] - self.centre[1],
            p[2] - self.centre[2],
        ];
        [
            self.axes[0][0] * d[0] + self.axes[0][1] * d[1] + self.axes[0][2] * d[2],
            self.axes[1][0] * d[0] + self.axes[1][1] * d[1] + self.axes[1][2] * d[2],
            self.axes[2][0] * d[0] + self.axes[2][1] * d[1] + self.axes[2][2] * d[2],
        ]
    }
}

/// Project onto principal axes with a **reproducible** sign convention.
///
/// See the module docs for the rule. `reference` is passed through to
/// `principal_frame` unchanged — supplying the built geometry there is what
/// makes a built/relaxed overlay share one frame.
#[must_use]
pub fn canonical_frame(pos: &Positions, reference: Option<&Positions>) -> CanonicalFrame {
    let projected = principal_frame(pos, reference);
    let n = projected.len();
    let mut flips = [1.0f64; 3];
    let mut reference_nt: [Option<usize>; 3] = [None; 3];

    for (axis, flip) in flips.iter_mut().enumerate() {
        // Scan 5'->3' for the first nucleotide that clears the deadband. On a
        // well-formed design that is nucleotide 0 and the loop runs once.
        for i in 0..n {
            let v = projected.row(i)[axis];
            if v.abs() > SIGN_DEADBAND {
                *flip = if v < 0.0 { -1.0 } else { 1.0 };
                reference_nt[axis] = Some(i);
                break;
            }
        }
    }

    // Restoring handedness. An odd number of flips is a reflection, which would
    // render the structure as its own mirror image — and RNA handedness is
    // physical: the port has a whole `chirality` term about it. Flipping the
    // third axis again costs the least (it is the least-extended direction, so
    // the framing changes least) and always restores det = +1.
    if flips[0] * flips[1] * flips[2] < 0.0 {
        flips[2] = -flips[2];
        reference_nt[2] = None;
    }

    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let r = projected.row(i);
            [r[0] * flips[0], r[1] * flips[1], r[2] * flips[2]]
        })
        .collect();

    // The transform itself, recomputed the same way `principal_frame` does so the
    // two cannot drift: the centroid comes from the REFERENCE cloud when one was
    // supplied (that is what makes a built/relaxed overlay share a frame), and the
    // axes are the right singular vectors of the centred reference, with this
    // frame's flips folded in.
    let refp = reference.unwrap_or(pos);
    let rrows: Vec<rnatwine_core::geom::Vec3> = refp.rows().collect();
    let centre = rnatwine_core::linalg::mean(&rrows);
    let centred: Vec<rnatwine_core::geom::Vec3> = rrows
        .iter()
        .map(|&r| [r[0] - centre[0], r[1] - centre[1], r[2] - centre[2]])
        .collect();
    let (vt, _sig) = rnatwine_core::linalg::svd_right(&centred);
    let axes = [
        [
            vt[0][0] * flips[0],
            vt[0][1] * flips[0],
            vt[0][2] * flips[0],
        ],
        [
            vt[1][0] * flips[1],
            vt[1][1] * flips[1],
            vt[1][2] * flips[1],
        ],
        [
            vt[2][0] * flips[2],
            vt[2][1] * flips[2],
            vt[2][2] * flips[2],
        ],
    ];

    CanonicalFrame {
        pos: Positions::from_rows(&rows),
        flips,
        reference_nt,
        centre,
        axes,
    }
}

/// An axis-aligned bounding box in world space, with a centre and a radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bounds {
    /// Componentwise minimum.
    pub min: Vec3,
    /// Componentwise maximum.
    pub max: Vec3,
}

impl Bounds {
    /// Bounds of a point cloud. An empty cloud gives a unit box at the origin
    /// rather than infinities, so a camera built from it is still finite.
    #[must_use]
    pub fn of(points: &[Vec3]) -> Self {
        if points.is_empty() {
            return Self {
                min: [-0.5; 3],
                max: [0.5; 3],
            };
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

    /// Box centre.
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
    /// Down the canonical normal — the default, and the frame every fixture PNG
    /// was rendered in.
    Canonical,
    /// Along the longest principal axis. The readable view of a bundle whose
    /// canonical frame is edge-on.
    DownLong,
    /// Along the second principal axis.
    DownSecond,
    /// Canonical, rolled a quarter turn.
    RollQuarter,
}

/// The aspect ratio of each preset's view, so the UI can show the user what
/// each button would give them.
///
/// # Why this reports rather than recommends
///
/// The renderer track asked for a framing affordance because
/// `Nanopore_8H_bKL`'s canonical view is an unreadable slab, and noted it as
/// "~1400x120 px". **That figure overstates it.** Measured on the built
/// geometry in the canonical frame (`examples/framing_probe`), the nanopore's
/// extents are 39.4 x 19.3 x 17.2 nm — a 2.04:1 bounding box, rising to 4.29:1
/// at a 10-90 percentile trim because two hairpins protrude perpendicular to
/// the bundle and inflate the box. The ink in `renders/Nanopore_8H_bKL_kl.png`
/// spans roughly 690x140 px, so about 4.9:1. The finding is real — the bundle
/// interior genuinely cannot be read edge-on — but the number was not.
///
/// An automatic "you should reframe this" rule was written and then removed: on
/// six designs it could not be made to fire on the nanopore without also firing
/// on `origami_plus2`, a 198-nt rod where the alternative view shows less. Six
/// designs is not enough to fit a threshold, and a recommendation that is wrong
/// a third of the time is worse than a number the user can read. So this
/// returns the measurements and the UI offers all the presets.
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

/// Turntable/arcball camera orbiting a target point.
///
/// The orientation is a quaternion rather than Euler angles: an Euler camera
/// gimbal-locks looking straight down a design's normal, which for a flat
/// origami is the single most useful view there is.
#[derive(Debug, Clone)]
pub struct Camera {
    /// Point the camera orbits.
    ///
    /// See [`Camera::view_preset`] for the framing affordance the renderer track
    /// asked for on edge-on designs.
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
    /// Frame a bounding box: target its centre, back off far enough that the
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

    /// Re-fit to new bounds, keeping the current orientation.
    pub fn refit(&mut self, bounds: &Bounds) {
        self.home = (
            bounds.centre(),
            Self::fit_distance(bounds.radius(), self.fov_y),
        );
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

    /// World-space eye position.
    #[must_use]
    pub fn eye(&self) -> Vec3 {
        let (_, _, fwd) = self.basis();
        sub(self.target, scale(fwd, self.distance))
    }

    /// The view matrix.
    #[must_use]
    pub fn view(&self) -> Mat4 {
        let (_, up, _) = self.basis();
        Mat4::look_at(self.eye(), self.target, up)
    }

    /// Near and far planes chosen from the current distance and scene radius.
    ///
    /// Both are derived rather than constant because these designs span 23 to
    /// 36 nm and a fixed near plane either clips the front of a large one or
    /// wastes the whole depth range on a small one. The near plane is kept at
    /// `distance/1000` at worst, which keeps 24-bit depth precision comfortable.
    #[must_use]
    pub fn depth_range(&self, scene_radius: f32) -> (f32, f32) {
        let far = (self.distance + scene_radius * 2.0).max(1.0);
        let near = (self.distance - scene_radius * 2.0)
            .max(self.distance / 1000.0)
            .max(1e-3);
        (near, far)
    }

    /// The projection matrix for a viewport of this aspect ratio.
    #[must_use]
    pub fn projection(&self, aspect: f32, scene_radius: f32) -> Mat4 {
        let (near, far) = self.depth_range(scene_radius);
        Mat4::perspective(self.fov_y, aspect.max(1e-3), near, far)
    }

    /// Combined view-projection.
    #[must_use]
    pub fn view_projection(&self, aspect: f32, scene_radius: f32) -> Mat4 {
        self.projection(aspect, scene_radius).mul(&self.view())
    }

    /// Orbit by a screen drag of `(dx, dy)` in **fractions of viewport height**.
    ///
    /// Rotation happens about the camera's own right and up axes, not world
    /// axes, which is what makes a drag feel attached to the object regardless
    /// of the current orientation.
    pub fn orbit(&mut self, dx: f32, dy: f32) {
        let (right, up, _) = self.basis();
        let qy = quat_axis_angle(up, -dx * std::f32::consts::PI);
        let qx = quat_axis_angle(right, -dy * std::f32::consts::PI);
        self.rotation = quat_normalize(quat_mul(quat_mul(qy, qx), self.rotation));
    }

    /// Pan by a screen drag in fractions of viewport height.
    ///
    /// Scaled by the world height visible at the target plane, so a drag moves
    /// the structure by the distance under the cursor at any zoom level.
    pub fn pan(&mut self, dx: f32, dy: f32) {
        let (right, up, _) = self.basis();
        let world_per_frac = 2.0 * self.distance * (self.fov_y * 0.5).tan();
        self.target = add(
            self.target,
            add(
                scale(right, -dx * world_per_frac),
                scale(up, dy * world_per_frac),
            ),
        );
    }

    /// Zoom by a scroll delta. Multiplicative, so each notch is the same
    /// perceived step whether the camera is near or far.
    pub fn zoom(&mut self, delta: f32) {
        self.distance = (self.distance * (-delta * 0.0015).exp()).clamp(1e-2, 1e6);
    }

    /// Snap to a named view.
    ///
    /// The canonical frame is correct and stays the default. This exists because
    /// correct is not always readable: `Nanopore_8H_bKL`'s principal axes put
    /// its 8-helix bundle nearly **in-plane**, so the canonical view is a
    /// ~1400x120 px slab whose interior cannot be read. [`ViewPreset::DownLong`]
    /// looks along the long axis and turns that slab into a cross-section
    /// through the bundle.
    ///
    /// A preset rotates the camera and nothing else. The geometry, the canonical
    /// frame and every reported number are untouched — this is a framing
    /// affordance, not a change of model.
    pub fn view_preset(&mut self, preset: ViewPreset) {
        // The canonical frame is x = longest principal axis, y = second,
        // z = normal, and identity looks down -Z.
        let h = std::f32::consts::FRAC_PI_4; // half of 90 degrees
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

    /// A world-space ray through a viewport point given in **normalised device
    /// coordinates** (`x`, `y` each in `-1..1`, `y` up).
    ///
    /// Returns `(origin, unit direction)`. Used by CPU picking.
    #[must_use]
    pub fn ray(&self, ndc_x: f32, ndc_y: f32, aspect: f32) -> (Vec3, Vec3) {
        let (right, up, fwd) = self.basis();
        let t = (self.fov_y * 0.5).tan();
        let dir = add(
            fwd,
            add(scale(right, ndc_x * t * aspect), scale(up, ndc_y * t)),
        );
        (self.eye(), normalize_or(dir, fwd))
    }
}

/// Distance from a point to a ray, and the parameter along the ray at the
/// closest approach. Returns `None` when the closest approach is behind the
/// origin — a nucleotide behind the camera must not be pickable.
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

/// Determinant of the frame implied by three axis flips — used by tests and by
/// the handedness guard.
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
mod tests {
    use super::*;

    fn ring(n: usize, r: f64, z_wave: f64) -> Positions {
        // A closed ring with a slight out-of-plane wave: three distinct
        // principal extents, so the axis ordering is unambiguous and only the
        // signs are in question.
        let rows: Vec<[f64; 3]> = (0..n)
            .map(|i| {
                let t = i as f64 / n as f64 * std::f64::consts::TAU;
                [r * t.cos(), 0.6 * r * t.sin(), z_wave * (2.0 * t).sin()]
            })
            .collect();
        Positions::from_rows(&rows)
    }

    #[test]
    fn the_canonical_frame_is_invariant_to_flipping_the_input_axes() {
        // This is the property the whole module exists for. `principal_frame`'s
        // sign is arbitrary; simulate the SVD resolving it the other way by
        // negating an input axis, and require the canonical frame to come out
        // the same up to the deadband.
        let p = ring(64, 8.0, 1.5);
        let mirrored = Positions::from_rows(
            &(0..p.len())
                .map(|i| {
                    let r = p.row(i);
                    [-r[0], r[1], -r[2]]
                })
                .collect::<Vec<_>>(),
        );
        let a = canonical_frame(&p, None);
        let b = canonical_frame(&mirrored, None);
        // A rigid reflection of the input about two axes is a rotation, so the
        // canonical projections must agree coordinate for coordinate.
        for i in 0..p.len() {
            for k in 0..3 {
                let (x, y) = (a.pos.row(i)[k], b.pos.row(i)[k]);
                assert!((x - y).abs() < 1e-9, "nt {i} axis {k}: {x} vs {y}");
            }
        }
    }

    #[test]
    fn the_canonical_frame_stays_right_handed() {
        // An odd number of sign flips is a reflection. RNA handedness is
        // physical — the port has a chirality term — so a mirrored render is a
        // wrong picture, not a different viewpoint.
        for wave in [0.0, 0.5, 1.5, 4.0] {
            let f = canonical_frame(&ring(48, 6.0, wave), None);
            assert!(frame_det(f.flips) > 0.0, "wave {wave}: flips {:?}", f.flips);
        }
    }

    #[test]
    fn the_sign_reference_skips_nucleotides_inside_the_deadband() {
        // `principal_frame` centres the cloud, so a nucleotide projects to zero
        // on every axis exactly when it sits at the CENTROID — not when it sits
        // at the origin. These six coordinates sum to zero, putting nucleotide 0
        // on the centroid while leaving three well-separated principal extents
        // (singular values 10.23 / 5.69 / 2.19, so the axis ORDER is unambiguous
        // and only the signs are in question). Orienting toward nucleotide 0
        // here would be decided by float noise.
        let rows = vec![
            [0.0, 0.0, 0.0],
            [-6.0, -2.0, -1.3],
            [6.5, 2.2, 0.4],
            [-3.2, 2.5, 1.9],
            [3.0, -2.9, -1.4],
            [1.4, 0.6, 2.2],
            [-1.7, -0.4, -1.8],
        ];
        let p = Positions::from_rows(&rows);
        // The premise: nucleotide 0 really is inside the deadband on every axis.
        let raw = rnatwine_core::analysis::report::principal_frame(&p, None);
        for k in 0..3 {
            assert!(
                raw.row(0)[k].abs() <= SIGN_DEADBAND,
                "fixture is wrong: nt 0 projects to {} on axis {k}",
                raw.row(0)[k]
            );
        }

        let f = canonical_frame(&p, None);
        for k in 0..3 {
            assert_ne!(
                f.reference_nt[k],
                Some(0),
                "axis {k} picked a deadband nucleotide"
            );
        }
        assert!(frame_det(f.flips) > 0.0);
    }

    #[test]
    fn canonical_framing_is_bit_reproducible_across_repeated_calls() {
        let p = ring(100, 12.0, 2.0);
        let a = canonical_frame(&p, None);
        let b = canonical_frame(&p, None);
        assert_eq!(a.flips, b.flips);
        assert_eq!(a.pos.as_slice(), b.pos.as_slice());
    }

    #[test]
    fn bounds_of_an_empty_cloud_are_finite() {
        let b = Bounds::of(&[]);
        assert!(b.radius().is_finite() && b.radius() > 0.0);
    }

    #[test]
    fn the_default_camera_frames_the_whole_bounding_sphere() {
        let pts: Vec<Vec3> = (0..50)
            .map(|i| {
                let t = i as f32 * 0.3;
                [t.cos() * 9.0, t.sin() * 5.0, (t * 0.5).sin()]
            })
            .collect();
        let b = Bounds::of(&pts);
        let cam = Camera::framing(&b, 45_f32.to_radians());
        let vp = cam.view_projection(1.0, b.radius());
        for p in &pts {
            let c = vp.project_point(*p).expect("point behind eye");
            assert!(
                c[0].abs() <= 1.0 && c[1].abs() <= 1.0,
                "outside frustum: {c:?}"
            );
            assert!((0.0..=1.0).contains(&c[2]), "outside depth range: {c:?}");
        }
    }

    #[test]
    fn orbit_preserves_the_eye_to_target_distance() {
        let mut cam = Camera::framing(&Bounds::of(&[[-5.0; 3], [5.0; 3]]), 0.8);
        let d0 = cam.distance;
        for _ in 0..40 {
            cam.orbit(0.13, -0.07);
            assert!((length(sub(cam.eye(), cam.target)) - d0).abs() < 1e-3);
        }
        // And the quaternion must not drift off the unit sphere over a long
        // interaction — this is why `orbit` renormalises.
        let n: f32 = cam.rotation.iter().map(|x| x * x).sum();
        assert!((n - 1.0).abs() < 1e-5, "quaternion norm drifted to {n}");
    }

    #[test]
    fn a_ray_through_the_viewport_centre_hits_the_target() {
        let cam = Camera::framing(&Bounds::of(&[[-3.0; 3], [3.0; 3]]), 0.9);
        let (o, d) = cam.ray(0.0, 0.0, 1.6);
        let hit = ray_point_distance(o, d, cam.target).expect("target behind camera");
        assert!(hit.0 < 1e-4, "centre ray missed the target by {}", hit.0);
    }

    #[test]
    fn zoom_is_multiplicative_and_reversible() {
        let mut cam = Camera::framing(&Bounds::of(&[[-1.0; 3], [1.0; 3]]), 0.9);
        let d0 = cam.distance;
        cam.zoom(120.0);
        cam.zoom(-120.0);
        assert!((cam.distance - d0).abs() / d0 < 1e-5);
    }

    #[test]
    fn a_point_behind_the_camera_is_not_pickable() {
        let cam = Camera::framing(&Bounds::of(&[[-2.0; 3], [2.0; 3]]), 0.9);
        let (o, d) = cam.ray(0.0, 0.0, 1.0);
        let behind = add(o, scale(d, -5.0));
        assert!(ray_point_distance(o, d, behind).is_none());
    }

    #[test]
    fn looking_down_the_long_axis_actually_points_along_it() {
        // The preset is only useful if it does what its name says. The canonical
        // frame puts the long axis on X, so DownLong's forward must be +/-X.
        let mut cam = Camera::framing(&Bounds::of(&[[0.0; 3], [10.0, 1.0, 1.0]]), 0.9);
        cam.view_preset(ViewPreset::DownLong);
        let (_, _, fwd) = cam.basis();
        assert!(fwd[0].abs() > 0.999, "forward is {fwd:?}, not along X");

        cam.view_preset(ViewPreset::DownSecond);
        let (_, _, fwd) = cam.basis();
        assert!(fwd[1].abs() > 0.999, "forward is {fwd:?}, not along Y");

        cam.view_preset(ViewPreset::Canonical);
        let (_, _, fwd) = cam.basis();
        assert!(
            fwd[2].abs() > 0.999,
            "canonical must look down Z, got {fwd:?}"
        );
    }

    #[test]
    fn a_quarter_roll_keeps_the_view_direction_and_turns_the_up_vector() {
        let mut cam = Camera::framing(&Bounds::of(&[[0.0; 3], [10.0, 1.0, 1.0]]), 0.9);
        let (_, up0, fwd0) = cam.basis();
        cam.view_preset(ViewPreset::RollQuarter);
        let (_, up1, fwd1) = cam.basis();
        for k in 0..3 {
            assert!(
                (fwd0[k] - fwd1[k]).abs() < 1e-5,
                "a roll changed the view direction"
            );
        }
        let dot: f32 = (0..3).map(|k| up0[k] * up1[k]).sum();
        assert!(dot.abs() < 1e-5, "up did not turn a quarter: dot {dot}");
    }

    #[test]
    fn a_preset_moves_the_camera_and_nothing_else() {
        let b = Bounds::of(&[[0.0; 3], [10.0, 1.0, 1.0]]);
        let mut cam = Camera::framing(&b, 0.9);
        let (t, d) = (cam.target, cam.distance);
        cam.view_preset(ViewPreset::DownLong);
        assert_eq!(cam.target, t, "a preset moved the target");
        assert!(
            (cam.distance - d).abs() < 1e-9,
            "a preset changed the distance"
        );
    }

    #[test]
    fn the_reported_aspects_are_the_ones_each_preset_would_actually_show() {
        // The nanopore's measured extents (examples/framing_probe, canonical
        // frame, built geometry).
        let b = Bounds::of(&[[0.0; 3], [39.4, 19.3, 17.2]]);
        let a: std::collections::HashMap<_, _> = framing_aspects(&b).into_iter().collect();
        // Canonical shows x against y.
        assert!((a[&ViewPreset::Canonical] - 39.4 / 19.3).abs() < 1e-4);
        // DownLong shows the cross-section, y against z — much rounder, which is
        // the whole reason the preset exists.
        assert!((a[&ViewPreset::DownLong] - 19.3 / 17.2).abs() < 1e-4);
        assert!(
            a[&ViewPreset::DownLong] < a[&ViewPreset::Canonical],
            "on the nanopore, looking down the long axis must be the rounder view"
        );
        // DownSecond shows x against z.
        assert!((a[&ViewPreset::DownSecond] - 39.4 / 17.2).abs() < 1e-4);
    }

    #[test]
    fn an_aspect_is_never_reported_below_one() {
        // The ratio is longer-over-shorter, so a tall-narrow design reports the
        // same number as the wide-flat one it is a rotation of.
        for b in [
            Bounds::of(&[[0.0; 3], [10.0, 2.0, 1.0]]),
            Bounds::of(&[[0.0; 3], [2.0, 10.0, 1.0]]),
        ] {
            for (p, r) in framing_aspects(&b) {
                assert!(r >= 1.0 - 1e-6, "{p:?} reported {r}");
            }
        }
    }

    #[test]
    fn a_degenerate_extent_does_not_divide_by_zero() {
        // A single point, and a perfectly planar design.
        for b in [
            Bounds::of(&[[1.0; 3]]),
            Bounds::of(&[[0.0; 3], [10.0, 5.0, 0.0]]),
        ] {
            for (_, r) in framing_aspects(&b) {
                assert!(r.is_finite(), "aspect must stay finite, got {r}");
            }
        }
    }
}
