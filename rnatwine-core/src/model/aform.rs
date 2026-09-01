//! A-form helix geometry built by carrying a rigid-body frame forward from two
//! measured step matrices. Used by full-atom reconstruction only.
//!
//! Matrices act on **row** vectors: `x' = x * S + t`. Use [`row_mul`]/[`apply_step`];
//! `crate::linalg::mat_vec` is column-convention and gives the transposed rotation here.
//! Values are measured constants, not derived from ideal helical parameters.

use crate::geom::{dot, norm, Vec3};
use crate::linalg::{cross, mat_vec, normalized, rotation_axis, transpose, Mat3};

/// Twist per base pair, degrees — the A-form target.
pub const TWIST_DEG: f64 = 32.73;

/// Rise per base pair, Angstrom. This module uses Angstrom, not the crate-wide nm,
/// since the step translations are Angstrom-scale; converting here breaks the recursion.
pub const RISE_ANG: f64 = 2.81;

/// Base-pair-plane angle relative to the helix axis, degrees.
pub const AXIS_ANGLE_DEG: f64 = 139.9;

/// P-P distance across the helix in A-form, Angstrom.
pub const PP_DISTANCE_ANG: f64 = 18.0;

/// Base pairs per full turn, from [`TWIST_DEG`] — 11.0 for RNA.
///
/// Crossover phase spacing depends on this value being exact.
#[must_use]
pub fn bps_per_turn() -> f64 {
    360.0 / TWIST_DEG
}

/// 5'->3' step translation along a strand, Angstrom.
pub const STEP_FWD_TRANSLATION: Vec3 = [5.050_265_31, 0.633_510_20, -2.271_438_78];

/// Euler angles `(a0, a1, a2)` of the forward step, radians.
pub const STEP_FWD_ANGLES: [f64; 3] = [-1.051_525_05, 0.469_182_42, 1.379_541_60];

/// Base-pair dyad translation to the partner strand, Angstrom.
///
/// A dyad has trace -1.0 and zero rise along its axis.
pub const STEP_FLIP_TRANSLATION: Vec3 = [2.2260, 2.0800, -10.4200];

/// Euler angles `(a0, a1, a2)` of the flip step, radians.
pub const STEP_FLIP_ANGLES: [f64; 3] = [2.005_100_13, 2.952_839_32, 1.1652];

/// Rotation about `z`, row-vector convention.
#[must_use]
pub fn rz(t: f64) -> Mat3 {
    let (c, s) = (t.cos(), t.sin());
    [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]
}

/// Rotation about `y`, row-vector convention.
#[must_use]
pub fn ry(t: f64) -> Mat3 {
    let (c, s) = (t.cos(), t.sin());
    [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]]
}

/// Matrix product `a * b`.
#[must_use]
pub fn matmul(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                o[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    o
}

/// Row-vector product `v * m` — the sanctioned product for this module.
/// `crate::linalg::mat_vec` computes `m * v` and gives the transposed result here.
#[must_use]
pub fn row_mul(v: Vec3, m: &Mat3) -> Vec3 {
    [
        v[0] * m[0][0] + v[1] * m[1][0] + v[2] * m[2][0],
        v[0] * m[0][1] + v[1] * m[1][1] + v[2] * m[2][1],
        v[0] * m[0][2] + v[1] * m[1][2] + v[2] * m[2][2],
    ]
}

/// Rotation of a step as a single matrix, row-vector convention.
/// Composition is `Rz(-a2) -> Ry(-a1) -> Rz(-a0)`; the negated angles and order are load-bearing.
#[must_use]
pub fn step_matrix(angles: [f64; 3]) -> Mat3 {
    let [a0, a1, a2] = angles;
    matmul(&matmul(&rz(-a2), &ry(-a1)), &rz(-a0))
}

/// Forward step rotation.
#[must_use]
pub fn s_fwd() -> Mat3 {
    step_matrix(STEP_FWD_ANGLES)
}

/// Dyad (base-pair flip) rotation.
#[must_use]
pub fn s_flip() -> Mat3 {
    step_matrix(STEP_FLIP_ANGLES)
}

/// Advance a frame by one step, translating the origin by `t` expressed in the current frame.
/// Returns the new `(frame, origin)`.
#[must_use]
pub fn apply_step(frame: &Mat3, origin: Vec3, s: &Mat3, t: Vec3) -> (Mat3, Vec3) {
    let f = matmul(frame, s);
    let d = row_mul(t, frame);
    (f, [origin[0] + d[0], origin[1] + d[1], origin[2] + d[2]])
}

/// Exact helical parameters of a screw — **no axis fitting**.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScrewParams {
    /// Rotation per step about the screw axis, degrees.
    pub twist_deg: f64,
    /// Screw axis direction, unit length.
    pub axis: Vec3,
    /// Translation along the axis per step.
    pub rise: f64,
    /// Orbit radius of the point at the local origin.
    pub radius: f64,
    /// A point on the axis.
    pub axis_point: Vec3,
}

/// Exact (unfitted) helical parameters of the screw `x -> x * S + t`: twist from the trace,
/// axis from the unit eigenvector, rise from projecting `t` onto it.
/// Returns `None` for the identity, which has no defined axis.
#[must_use]
pub fn screw_params(s: &Mat3, t: Vec3) -> Option<ScrewParams> {
    let trace = s[0][0] + s[1][1] + s[2][2];
    let th = ((trace - 1.0) / 2.0).clamp(-1.0, 1.0).acos();
    let st = transpose(s);
    let axis = rotation_axis(&st)?;
    let rise = dot(t, axis);
    let t_perp = [
        t[0] - rise * axis[0],
        t[1] - rise * axis[1],
        t[2] - rise * axis[2],
    ];
    // For a rotation about a known axis, the axis-point solve reduces to an exact
    // 2x2 system in the axis-perpendicular plane: build an orthonormal basis
    // (e1, e2) of that plane and solve there.
    let seed = if axis[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let e1 = normalized(
        {
            let p = dot(seed, axis);
            [
                seed[0] - p * axis[0],
                seed[1] - p * axis[1],
                seed[2] - p * axis[2],
            ]
        },
        1e-12,
    )?;
    let e2 = cross(axis, e1);
    // (I - S).T v = v - S.T v, in the column convention, which is what `mat_vec` does.
    let apply = |v: Vec3| -> Vec3 {
        let sv = mat_vec(&st, v);
        [v[0] - sv[0], v[1] - sv[1], v[2] - sv[2]]
    };
    let (c1, c2) = (apply(e1), apply(e2));
    let (a11, a21) = (dot(e1, c1), dot(e2, c1));
    let (a12, a22) = (dot(e1, c2), dot(e2, c2));
    let (b1, b2) = (dot(e1, t_perp), dot(e2, t_perp));
    let d = a11 * a22 - a12 * a21;
    let c = if d.abs() < 1e-12 {
        // A pure translation, or a half-turn where the in-plane system degenerates:
        // no well-defined axis point, so report the origin.
        [0.0; 3]
    } else {
        let x = (b1 * a22 - b2 * a12) / d;
        let y = (a11 * b2 - a21 * b1) / d;
        [
            x * e1[0] + y * e2[0],
            x * e1[1] + y * e2[1],
            x * e1[2] + y * e2[2],
        ]
    };
    let along = dot(c, axis);
    let radial = [
        c[0] - along * axis[0],
        c[1] - along * axis[1],
        c[2] - along * axis[2],
    ];
    Some(ScrewParams {
        twist_deg: th.to_degrees(),
        axis,
        rise,
        radius: norm(radial),
        axis_point: c,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::det;

    fn identity() -> Mat3 {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    }

    #[test]
    fn the_forward_step_is_the_a_form_screw_its_provenance_claims() {
        // Confirms the matrices are in the right convention: a transposed version
        // gives a different axis and rise.
        let sp = screw_params(&s_fwd(), STEP_FWD_TRANSLATION).expect("a real screw");
        assert!(
            (sp.twist_deg - 32.701).abs() < 0.01,
            "twist {} should be 32.701 deg (A-form target {TWIST_DEG})",
            sp.twist_deg
        );
        assert!(
            (sp.rise.abs() - 2.810).abs() < 0.01,
            "rise {} should be 2.810 A (target {RISE_ANG})",
            sp.rise
        );
        // Close to the ideal target but NOT equal to it: these are measured
        // constants, not derived ones.
        assert!((sp.twist_deg - TWIST_DEG).abs() < 0.05);
        assert!(
            (sp.twist_deg - TWIST_DEG).abs() > 1e-6,
            "measured, not ideal"
        );
    }

    #[test]
    fn the_flip_step_is_a_dyad_with_zero_rise() {
        // A dyad is a half-turn, so trace = -1 and the rise along its axis vanishes.
        let s = s_flip();
        let trace = s[0][0] + s[1][1] + s[2][2];
        assert!(
            (trace + 1.0).abs() < 1e-3,
            "dyad trace {trace} should be -1"
        );
        let sp = screw_params(&s, STEP_FLIP_TRANSLATION).expect("a real screw");
        assert!(
            (sp.twist_deg - 179.845).abs() < 0.01,
            "dyad angle {}",
            sp.twist_deg
        );
        assert!(
            sp.rise.abs() < 0.05,
            "a dyad has no rise, got {} A",
            sp.rise
        );
    }

    #[test]
    fn the_row_vector_product_is_not_the_column_one() {
        // `linalg::mat_vec` is the column product and gives the transposed result;
        // using it here breaks bond geometry.
        let s = s_fwd();
        let v: Vec3 = [1.0, 2.0, 3.0];
        let row = row_mul(v, &s);
        let col = mat_vec(&s, v);
        let d = (0..3).fold(0.0_f64, |m, k| m.max((row[k] - col[k]).abs()));
        assert!(
            d > 0.1,
            "the two conventions must give visibly different answers, got {d:e}"
        );
        // The row product equals the column product with the TRANSPOSE.
        let colt = mat_vec(&transpose(&s), v);
        for k in 0..3 {
            assert!((row[k] - colt[k]).abs() < 1e-15);
        }
    }

    #[test]
    fn two_flips_return_to_the_original_strand() {
        // A dyad is its own inverse up to translation, so applying the flip twice
        // restores the frame; this fails if the Euler composition order is wrong.
        let s = s_flip();
        let twice = matmul(&s, &s);
        let id = identity();
        let d = (0..3).fold(0.0_f64, |m, i| {
            (0..3).fold(m, |m2, j| m2.max((twice[i][j] - id[i][j]).abs()))
        });
        assert!(d < 5e-3, "S_FLIP^2 should be the identity, off by {d:e}");
    }

    #[test]
    fn stepping_forward_eleven_times_completes_one_turn() {
        // 11 forward steps at 32.70 deg is 359.7 deg — one turn, giving an
        // 11-residue in-phase nick spacing.
        let (s, t) = (s_fwd(), STEP_FWD_TRANSLATION);
        let sp = screw_params(&s, t).expect("screw");
        let mut frame = identity();
        let mut origin = [0.0; 3];
        for _ in 0..11 {
            let (f, o) = apply_step(&frame, origin, &s, t);
            frame = f;
            origin = o;
        }
        let total = 11.0 * sp.twist_deg;
        assert!(
            (total - 360.0).abs() < 1.0,
            "11 steps give {total} deg, not ~360"
        );
        let id = identity();
        let d = (0..3).fold(0.0_f64, |m, i| {
            (0..3).fold(m, |m2, j| m2.max((frame[i][j] - id[i][j]).abs()))
        });
        assert!(d < 0.05, "the frame should nearly close, off by {d:e}");
        // The origin has advanced ~11 rises along the axis.
        let advance = dot(origin, sp.axis);
        assert!(
            (advance.abs() - 11.0 * sp.rise.abs()).abs() < 0.5,
            "axial advance {advance} vs 11 rises {}",
            11.0 * sp.rise
        );
        assert!(bps_per_turn() > 10.9 && bps_per_turn() < 11.1);
    }

    #[test]
    fn the_axis_point_moves_only_along_the_axis_and_only_by_the_rise() {
        // The defining property of a screw's axis: motion is purely axial and equal to the rise.
        let (s, t) = (s_fwd(), STEP_FWD_TRANSLATION);
        let sp = screw_params(&s, t).expect("screw");
        let moved = {
            let r = row_mul(sp.axis_point, &s);
            [r[0] + t[0], r[1] + t[1], r[2] + t[2]]
        };
        let delta = [
            moved[0] - sp.axis_point[0],
            moved[1] - sp.axis_point[1],
            moved[2] - sp.axis_point[2],
        ];
        let along = dot(delta, sp.axis);
        let perp = norm([
            delta[0] - along * sp.axis[0],
            delta[1] - along * sp.axis[1],
            delta[2] - along * sp.axis[2],
        ]);
        assert!(
            perp < 1e-9,
            "the axis point must move only along the axis, off by {perp:e}"
        );
        assert!(
            (along - sp.rise).abs() < 1e-9,
            "and by exactly the rise: {along} vs {}",
            sp.rise
        );
        assert!(
            sp.radius > 1.0 && sp.radius < 15.0,
            "orbit radius {} A should be helix-scale",
            sp.radius
        );
    }

    #[test]
    fn a_pure_rotation_has_zero_rise_and_the_identity_has_no_axis() {
        let s = rz(0.3);
        let sp = screw_params(&s, [1.0, 2.0, 0.0]).expect("rotation about z");
        assert!(sp.axis[2].abs() > 0.999_999, "axis is z: {:?}", sp.axis);
        assert!(sp.rise.abs() < 1e-15, "no z translation, so no rise");
        assert!((sp.twist_deg - 0.3_f64.to_degrees()).abs() < 1e-12);
        assert!(screw_params(&identity(), [1.0, 0.0, 0.0]).is_none());
    }

    #[test]
    fn the_step_matrices_are_proper_rotations() {
        for (name, s) in [("fwd", s_fwd()), ("flip", s_flip())] {
            let d = det(&s);
            assert!((d - 1.0).abs() < 1e-12, "{name} det {d} should be +1");
            let p = matmul(&s, &transpose(&s));
            for i in 0..3 {
                for j in 0..3 {
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!((p[i][j] - want).abs() < 1e-12, "{name} not orthogonal");
                }
            }
        }
    }
}
