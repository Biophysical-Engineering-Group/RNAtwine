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

/// A ladder whose two runs are one nucleotide apart in sequence, so the merge test
/// (nearest index difference of exactly one) fires on them and on nothing else.
fn ladder_fixture() -> (Positions, Vec<(usize, usize)>, ElasticModel) {
    // Two 3-bp runs: (0,5),(1,4),(2,3) spanning indices 0..=5 and (6,11),(7,10),(8,9)
    // spanning 6..=11. Nucleotide 5 of the first run and 6 of the second are one index
    // apart - the only such pair across the two sets.
    let pairs = vec![(0, 5), (1, 4), (2, 3), (6, 11), (7, 10), (8, 9)];
    let rows: Vec<[f64; 3]> = (0..12).map(|i| [0.5 * i as f64, 0.0, 0.0]).collect();
    let pos = Positions::from_rows(&rows);
    let edges: Vec<(usize, usize)> = (0..11).map(|i| (i, i + 1)).collect();
    let m = ElasticModel::new(
        pos.clone(),
        edges.clone(),
        &[100.0],
        Some(vec![0.5; edges.len()]),
        vec![],
        &[0.0],
        None,
    )
    .unwrap();
    (pos, pairs, m)
}

/// `merge_stacked` fuses the two sequence-adjacent runs into one body, and the free
/// count is untouched either way: merging changes what moves together, not what moves.
#[test]
fn merge_stacked_halves_the_body_count_on_two_adjacent_runs() {
    let (pos, pairs, m) = ladder_fixture();
    let split = build_rigid(m.clone(), &pairs, Some(&pos), 3, false, None);
    let merged = build_rigid(m, &pairs, Some(&pos), 3, true, None);
    assert_eq!(split.n_body(), 2);
    assert_eq!(merged.n_body(), 1);
    assert_eq!(split.free.len(), merged.free.len());
    assert_eq!(split.free.len(), 0, "every nucleotide of this fixture is paired");
}

/// A rigid translation must leave the analytic reduced gradient matching a
/// central finite difference.
#[test]
fn the_reduced_gradient_matches_a_finite_difference() {
    let pos =
        Positions::from_rows(&[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], [1.6, 0.1, 0.0]]);
    let edges = vec![(0, 1), (1, 2), (2, 3)];
    let m = ElasticModel::new(
        pos.clone(),
        edges,
        &[100.0],
        Some(vec![0.5, 0.5, 0.5]),
        vec![],
        &[0.0],
        None,
    )
    .unwrap();
    // Bodies given directly: nucleotides 0-2 rigid, 3 free.
    let mut rm = RigidModel::new(m, vec![vec![0, 1, 2]], vec![3], pos);
    let q: Vec<f64> = vec![0.02, -0.01, 0.03, 0.01, 0.02, -0.02, 0.01, -0.01, 0.02];
    let (_e, g) = rm.energy_gradient(&q);
    let h = 1e-7;
    for k in 0..rm.n_param() {
        let mut qp = q.clone();
        let mut qm = q.clone();
        qp[k] += h;
        qm[k] -= h;
        let num = (rm.energy_gradient(&qp).0 - rm.energy_gradient(&qm).0) / (2.0 * h);
        let den = num.abs().max(g[k].abs()).max(1e-8);
        assert!((num - g[k]).abs() / den < 1e-5, "param {k}: analytic {} vs numeric {num}", g[k]);
    }
}
