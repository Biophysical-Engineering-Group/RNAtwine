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
    assert!((sp.twist_deg - TWIST_DEG).abs() > 1e-6, "measured, not ideal");
}

#[test]
fn the_flip_step_is_a_dyad_with_zero_rise() {
    // A dyad is a half-turn, so trace = -1 and the rise along its axis vanishes.
    let s = s_flip();
    let trace = s[0][0] + s[1][1] + s[2][2];
    assert!((trace + 1.0).abs() < 1e-3, "dyad trace {trace} should be -1");
    let sp = screw_params(&s, STEP_FLIP_TRANSLATION).expect("a real screw");
    assert!((sp.twist_deg - 179.845).abs() < 0.01, "dyad angle {}", sp.twist_deg);
    assert!(sp.rise.abs() < 0.05, "a dyad has no rise, got {} A", sp.rise);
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
    assert!(d > 0.1, "the two conventions must give visibly different answers, got {d:e}");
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
    let d =
        (0..3).fold(0.0_f64, |m, i| (0..3).fold(m, |m2, j| m2.max((twice[i][j] - id[i][j]).abs())));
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
    assert!((total - 360.0).abs() < 1.0, "11 steps give {total} deg, not ~360");
    let id = identity();
    let d =
        (0..3).fold(0.0_f64, |m, i| (0..3).fold(m, |m2, j| m2.max((frame[i][j] - id[i][j]).abs())));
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
    let delta =
        [moved[0] - sp.axis_point[0], moved[1] - sp.axis_point[1], moved[2] - sp.axis_point[2]];
    let along = dot(delta, sp.axis);
    let perp = norm([
        delta[0] - along * sp.axis[0],
        delta[1] - along * sp.axis[1],
        delta[2] - along * sp.axis[2],
    ]);
    assert!(perp < 1e-9, "the axis point must move only along the axis, off by {perp:e}");
    assert!((along - sp.rise).abs() < 1e-9, "and by exactly the rise: {along} vs {}", sp.rise);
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
