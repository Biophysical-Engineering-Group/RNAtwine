//! The small amount of `f32` linear algebra the renderer needs.
//!
//! Hand-rolled for the same reason `rnatwine-core` has `linalg.rs` rather than
//! `nalgebra`: this is four operations (perspective, look-at, quaternion
//! rotation, matrix multiply) against a framework's worth of transitive
//! dependencies. Every function here is unit-tested against a property that
//! would catch a transposition or a sign error, because a silently transposed
//! matrix produces a picture that is merely *wrong* rather than blank.
//!
//! # Conventions, stated once
//!
//! * **Right-handed** world and view space, camera looking down **-Z** in view
//!   space. This is the OpenGL/glam convention and the one `look_at` implements.
//! * **Clip depth 0..1**, not -1..1. wgpu (like Metal, D3D and Vulkan) uses a
//!   `0..1` depth range; a GL-style perspective matrix mapping to `-1..1` puts
//!   half the scene behind the near plane and clips it away. [`perspective`]
//!   maps to `0..1`.
//! * **Column-vector convention**: `m * v` transforms `v`. Matrices are stored
//!   **column-major** in [`Mat4::cols`] so the byte layout can be handed to WGSL
//!   `mat4x4<f32>` directly with no transpose at upload.

/// A 3-vector.
pub type Vec3 = [f32; 3];

/// `a - b`.
#[must_use]
pub fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a + b`.
#[must_use]
pub fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// `a * s`.
#[must_use]
pub fn scale(a: Vec3, s: f32) -> Vec3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

/// Dot product.
#[must_use]
pub fn dot(a: Vec3, b: Vec3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product.
#[must_use]
pub fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Euclidean length.
#[must_use]
pub fn length(a: Vec3) -> f32 {
    dot(a, a).sqrt()
}

/// Unit vector, or `fallback` when `a` is shorter than `1e-12`.
#[must_use]
pub fn normalize_or(a: Vec3, fallback: Vec3) -> Vec3 {
    let n = length(a);
    if n < 1e-12 {
        fallback
    } else {
        scale(a, 1.0 / n)
    }
}

/// A 4x4 matrix, stored **column-major**: `cols[c][r]`.
///
/// That storage order is chosen so `bytemuck::cast_slice` of a `Mat4` is
/// directly a WGSL `mat4x4<f32>` — WGSL matrices are column-major too, so an
/// upload needs no transpose and there is no place for one to be forgotten.
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C)]
pub struct Mat4 {
    /// `cols[c][r]` — column `c`, row `r`.
    pub cols: [[f32; 4]; 4],
}

impl Mat4 {
    /// The identity.
    #[must_use]
    pub const fn identity() -> Self {
        Self {
            cols: [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ],
        }
    }

    /// Element at row `r`, column `c`.
    #[must_use]
    pub fn at(&self, r: usize, c: usize) -> f32 {
        self.cols[c][r]
    }

    /// Matrix product `self * rhs`.
    #[must_use]
    pub fn mul(&self, rhs: &Self) -> Self {
        let mut out = [[0.0f32; 4]; 4];
        for (c, oc) in out.iter_mut().enumerate() {
            for (r, e) in oc.iter_mut().enumerate() {
                let mut acc = 0.0;
                for k in 0..4 {
                    acc += self.at(r, k) * rhs.at(k, c);
                }
                *e = acc;
            }
        }
        Self { cols: out }
    }

    /// Transform a point (implicit `w = 1`), returning the perspective divide.
    ///
    /// Returns `None` when `w <= 0`, i.e. the point is at or behind the eye —
    /// dividing there produces a finite but meaningless screen position, which
    /// is exactly the bug that puts a picked nucleotide behind the camera.
    #[must_use]
    pub fn project_point(&self, p: Vec3) -> Option<[f32; 3]> {
        let mut o = [0.0f32; 4];
        for (r, e) in o.iter_mut().enumerate() {
            *e = self.at(r, 0) * p[0] + self.at(r, 1) * p[1] + self.at(r, 2) * p[2] + self.at(r, 3);
        }
        if o[3] <= 1e-9 {
            return None;
        }
        Some([o[0] / o[3], o[1] / o[3], o[2] / o[3]])
    }

    /// Transform a direction (implicit `w = 0`), no divide.
    #[must_use]
    pub fn transform_dir(&self, v: Vec3) -> Vec3 {
        [
            self.at(0, 0) * v[0] + self.at(0, 1) * v[1] + self.at(0, 2) * v[2],
            self.at(1, 0) * v[0] + self.at(1, 1) * v[1] + self.at(1, 2) * v[2],
            self.at(2, 0) * v[0] + self.at(2, 1) * v[1] + self.at(2, 2) * v[2],
        ]
    }

    /// Right-handed look-at: eye at `eye`, looking toward `centre`, `up` hint.
    #[must_use]
    pub fn look_at(eye: Vec3, centre: Vec3, up: Vec3) -> Self {
        // f points from eye toward the target; the camera looks down -Z, so the
        // view basis' third axis is -f.
        let f = normalize_or(sub(centre, eye), [0.0, 0.0, -1.0]);
        let mut s = cross(f, up);
        if length(s) < 1e-9 {
            // `up` is parallel to the view direction. Pick any perpendicular
            // rather than emitting NaNs — an arcball can be driven exactly to
            // the pole, and a NaN view matrix blanks the whole frame silently.
            let alt = if f[0].abs() < 0.9 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            };
            s = cross(f, alt);
        }
        let s = normalize_or(s, [1.0, 0.0, 0.0]);
        let u = cross(s, f);
        Self {
            cols: [
                [s[0], u[0], -f[0], 0.0],
                [s[1], u[1], -f[1], 0.0],
                [s[2], u[2], -f[2], 0.0],
                [-dot(s, eye), -dot(u, eye), dot(f, eye), 1.0],
            ],
        }
    }

    /// Right-handed perspective with a **0..1** clip-depth range (wgpu/Metal).
    ///
    /// `fov_y_rad` is the full vertical field of view.
    #[must_use]
    pub fn perspective(fov_y_rad: f32, aspect: f32, near: f32, far: f32) -> Self {
        let t = (fov_y_rad * 0.5).tan();
        let sy = 1.0 / t;
        let sx = sy / aspect;
        // z_ndc = (far * z_view) / (near - far) ... giving 0 at near, 1 at far
        // for the -Z-forward convention.
        let a = far / (near - far);
        let b = near * far / (near - far);
        Self {
            cols: [
                [sx, 0.0, 0.0, 0.0],
                [0.0, sy, 0.0, 0.0],
                [0.0, 0.0, a, -1.0],
                [0.0, 0.0, b, 0.0],
            ],
        }
    }

    /// Right-handed orthographic with a **0..1** clip-depth range.
    ///
    /// Used by the headless renderer's `--ortho` mode: an orthographic
    /// projection makes two panels of the same design directly comparable in
    /// scale, which a perspective view does not.
    #[must_use]
    pub fn orthographic(half_h: f32, aspect: f32, near: f32, far: f32) -> Self {
        let half_w = half_h * aspect;
        Self {
            cols: [
                [1.0 / half_w, 0.0, 0.0, 0.0],
                [0.0, 1.0 / half_h, 0.0, 0.0],
                [0.0, 0.0, 1.0 / (near - far), 0.0],
                [0.0, 0.0, near / (near - far), 1.0],
            ],
        }
    }

    /// Rotation from a unit quaternion `(x, y, z, w)`.
    #[must_use]
    pub fn from_quat(q: [f32; 4]) -> Self {
        let [x, y, z, w] = q;
        let (x2, y2, z2) = (x + x, y + y, z + z);
        let (xx, xy, xz) = (x * x2, x * y2, x * z2);
        let (yy, yz, zz) = (y * y2, y * z2, z * z2);
        let (wx, wy, wz) = (w * x2, w * y2, w * z2);
        Self {
            cols: [
                [1.0 - (yy + zz), xy + wz, xz - wy, 0.0],
                [xy - wz, 1.0 - (xx + zz), yz + wx, 0.0],
                [xz + wy, yz - wx, 1.0 - (xx + yy), 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ],
        }
    }
}

/// Hamilton product `a * b` of two quaternions in `(x, y, z, w)` order.
#[must_use]
pub fn quat_mul(a: [f32; 4], b: [f32; 4]) -> [f32; 4] {
    let [ax, ay, az, aw] = a;
    let [bx, by, bz, bw] = b;
    [
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
        aw * bw - ax * bx - ay * by - az * bz,
    ]
}

/// Unit quaternion for a rotation of `angle` radians about `axis`.
#[must_use]
pub fn quat_axis_angle(axis: Vec3, angle: f32) -> [f32; 4] {
    let a = normalize_or(axis, [0.0, 1.0, 0.0]);
    let (s, c) = (angle * 0.5).sin_cos();
    [a[0] * s, a[1] * s, a[2] * s, c]
}

/// Renormalise a quaternion, guarding against drift from repeated products.
#[must_use]
pub fn quat_normalize(q: [f32; 4]) -> [f32; 4] {
    let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
    if n < 1e-12 {
        [0.0, 0.0, 0.0, 1.0]
    } else {
        [q[0] / n, q[1] / n, q[2] / n, q[3] / n]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f32, b: f32) -> bool {
        (a - b).abs() < 1e-5
    }

    #[test]
    fn perspective_maps_near_to_zero_and_far_to_one() {
        // The wgpu depth range is 0..1. A GL-style matrix would put the near
        // plane at -1, and everything in the near half of the scene would be
        // clipped away — a failure that looks like "the model is half missing".
        let p = Mat4::perspective(60_f32.to_radians(), 1.0, 0.1, 100.0);
        let at_near = p.project_point([0.0, 0.0, -0.1]).unwrap();
        let at_far = p.project_point([0.0, 0.0, -100.0]).unwrap();
        assert!(close(at_near[2], 0.0), "near -> {}", at_near[2]);
        assert!(close(at_far[2], 1.0), "far -> {}", at_far[2]);
    }

    #[test]
    fn perspective_rejects_points_at_or_behind_the_eye() {
        let p = Mat4::perspective(60_f32.to_radians(), 1.0, 0.1, 100.0);
        assert!(p.project_point([0.0, 0.0, 0.0]).is_none());
        assert!(p.project_point([0.0, 0.0, 5.0]).is_none());
    }

    #[test]
    fn look_at_puts_the_target_at_the_view_origin_axis() {
        let v = Mat4::look_at([0.0, 0.0, 10.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let o = v.project_point([0.0, 0.0, 0.0]).unwrap();
        assert!(close(o[0], 0.0) && close(o[1], 0.0));
        // Camera looks down -Z: a target 10 in front sits at view z = -10.
        assert!(close(o[2], -10.0), "z = {}", o[2]);
    }

    #[test]
    fn look_at_survives_an_up_vector_parallel_to_the_view_direction() {
        // Driving an arcball to the pole reaches this exactly. A naive
        // implementation returns NaNs and the frame goes blank with no error.
        let v = Mat4::look_at([0.0, 10.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        for c in v.cols {
            for e in c {
                assert!(e.is_finite(), "NaN in view matrix: {v:?}");
            }
        }
    }

    #[test]
    fn matrix_product_is_column_major_and_associates_with_point_transform() {
        let a = Mat4::perspective(50_f32.to_radians(), 1.7, 0.5, 50.0);
        let b = Mat4::look_at([3.0, 4.0, 5.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]);
        let p = [1.0, -2.0, 0.5];
        let via_product = a.mul(&b).project_point(p).unwrap();
        // (A*B)p must equal A(Bp). Doing it the long way needs the homogeneous
        // intermediate, so go through the un-divided form.
        let mut bp = [0.0f32; 4];
        for (r, e) in bp.iter_mut().enumerate() {
            *e = b.at(r, 0) * p[0] + b.at(r, 1) * p[1] + b.at(r, 2) * p[2] + b.at(r, 3);
        }
        let mut abp = [0.0f32; 4];
        for (r, e) in abp.iter_mut().enumerate() {
            *e = (0..4).map(|k| a.at(r, k) * bp[k]).sum();
        }
        for i in 0..3 {
            assert!(close(via_product[i], abp[i] / abp[3]), "{via_product:?}");
        }
    }

    #[test]
    fn quaternion_rotation_matches_the_axis_angle_it_came_from() {
        let q = quat_axis_angle([0.0, 0.0, 1.0], std::f32::consts::FRAC_PI_2);
        let m = Mat4::from_quat(q);
        let r = m.transform_dir([1.0, 0.0, 0.0]);
        assert!(
            close(r[0], 0.0) && close(r[1], 1.0) && close(r[2], 0.0),
            "{r:?}"
        );
    }

    #[test]
    fn composed_quaternions_compose_in_the_same_order_as_their_matrices() {
        let a = quat_axis_angle([0.0, 1.0, 0.0], 0.7);
        let b = quat_axis_angle([1.0, 0.0, 0.0], -0.4);
        let m = Mat4::from_quat(quat_normalize(quat_mul(a, b)));
        let mm = Mat4::from_quat(a).mul(&Mat4::from_quat(b));
        for c in 0..4 {
            for r in 0..4 {
                assert!(close(m.at(r, c), mm.at(r, c)), "({r},{c})");
            }
        }
    }

    #[test]
    fn orthographic_also_maps_near_to_zero_and_far_to_one() {
        let p = Mat4::orthographic(5.0, 1.0, 1.0, 21.0);
        let n = p.project_point([0.0, 0.0, -1.0]).unwrap();
        let f = p.project_point([0.0, 0.0, -21.0]).unwrap();
        assert!(close(n[2], 0.0) && close(f[2], 1.0), "{n:?} {f:?}");
    }
}
