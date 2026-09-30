//! The small amount of `f32` linear algebra the renderer needs.
//!
//! Hand-rolled to avoid a heavy dependency; each function is unit-tested against a property that would catch a transposition or sign error.
//!
//! Right-handed world/view space (camera looks down -Z), clip depth 0..1 (wgpu, not GL's -1..1), and matrices are column-major to upload directly to WGSL with no transpose.
//!
//! Long-form notes: docs/app.md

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
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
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
/// Matches WGSL's column-major layout, so `bytemuck::cast_slice` uploads directly with no transpose.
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
    /// Returns `None` when `w <= 0` (point at or behind the eye) instead of dividing into a meaningless position.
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
            // `up` is parallel to view direction; pick any perpendicular instead of emitting NaNs.
            let alt = if f[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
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

/// The unit quaternion, `(x, y, z, w)`, of the rotation matrix `m` (rows: `m[r][c]`), the
/// inverse of [`Mat4::from_quat`]. `m` is taken to be a proper rotation.
#[must_use]
pub fn quat_from_mat3(m: [[f32; 3]; 3]) -> [f32; 4] {
    let trace = m[0][0] + m[1][1] + m[2][2];
    let q = if trace > 0.0 {
        let s = (trace + 1.0).sqrt() * 2.0;
        [(m[2][1] - m[1][2]) / s, (m[0][2] - m[2][0]) / s, (m[1][0] - m[0][1]) / s, 0.25 * s]
    } else if m[0][0] > m[1][1] && m[0][0] > m[2][2] {
        let s = (1.0 + m[0][0] - m[1][1] - m[2][2]).sqrt() * 2.0;
        [0.25 * s, (m[0][1] + m[1][0]) / s, (m[0][2] + m[2][0]) / s, (m[2][1] - m[1][2]) / s]
    } else if m[1][1] > m[2][2] {
        let s = (1.0 + m[1][1] - m[0][0] - m[2][2]).sqrt() * 2.0;
        [(m[0][1] + m[1][0]) / s, 0.25 * s, (m[1][2] + m[2][1]) / s, (m[0][2] - m[2][0]) / s]
    } else {
        let s = (1.0 + m[2][2] - m[0][0] - m[1][1]).sqrt() * 2.0;
        [(m[0][2] + m[2][0]) / s, (m[1][2] + m[2][1]) / s, 0.25 * s, (m[1][0] - m[0][1]) / s]
    };
    quat_normalize(q)
}

#[cfg(test)]
#[path = "tests/math.rs"]
mod tests;
