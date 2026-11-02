use super::*;

#[test]
fn helix_segments_groups_a_ladder_and_drops_short_runs() {
    // One 5-bp run and one 2-bp run.
    let pairs: Vec<(usize, usize)> =
        vec![(0, 19), (1, 18), (2, 17), (3, 16), (4, 15), (30, 41), (31, 40)];
    let s3 = helix_segments(&pairs, 3);
    assert_eq!(s3.len(), 1, "the 2-bp run is below the floor");
    assert_eq!(s3[0].len(), 5);
    let s1 = helix_segments(&pairs, 1);
    assert_eq!(s1.len(), 2);
    assert_eq!(s1[1], vec![(30, 41), (31, 40)]);
}

#[test]
fn a_run_start_is_decided_by_the_one_directional_partner_map() {
    // (5, 10) is a run start because (4, 11) is not a key of the pair list,
    // even though nucleotide 4 is paired (recorded as (11, 4), reversed).
    let pairs = vec![(11, 4), (5, 10), (6, 9)];
    let segs = helix_segments(&pairs, 1);
    // (11, 4) starts its own run; (5, 10) starts another and absorbs (6, 9).
    assert_eq!(segs.len(), 2);
    assert_eq!(segs[1], vec![(5, 10), (6, 9)]);
}

#[test]
fn so3_exp_is_a_rotation_and_matches_the_small_angle_truncation() {
    let w = [0.3, -0.2, 0.7];
    let r = so3_exp(w);
    let rt = crate::linalg::transpose(&r);
    let p = crate::linalg::matmul(&r, &rt);
    for i in 0..3 {
        for j in 0..3 {
            let want = if i == j { 1.0 } else { 0.0 };
            assert!((p[i][j] - want).abs() < 1e-14, "R R^T not identity");
        }
    }
    assert!((crate::linalg::det(&r) - 1.0).abs() < 1e-14);
    // Below 1e-9, `I + K + KK/2` is not orthogonal to machine precision;
    // this truncation must not be replaced with an orthogonalizing fix.
    let tiny = [1e-12, 0.0, 0.0];
    let rs = so3_exp(tiny);
    assert!((rs[2][1] - 1e-12).abs() < 1e-24);
}

#[test]
fn the_right_jacobian_is_the_identity_at_zero() {
    let j = so3_right_jacobian([0.0, 0.0, 0.0]);
    for i in 0..3 {
        for k in 0..3 {
            let want = if i == k { 1.0 } else { 0.0 };
            assert!((j[i][k] - want).abs() < 1e-15);
        }
    }
}
