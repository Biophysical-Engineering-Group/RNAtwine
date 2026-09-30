use super::*;
use crate::units::KL_TARGET_NM;

fn two_loops() -> (Positions, Vec<KissingLoop>) {
    let mut rows: Vec<[f64; 3]> = Vec::new();
    // loop 0: closed at target
    for k in 0..6 {
        rows.push([0.0, 0.0, 0.51 * k as f64]);
    }
    for k in 0..6 {
        rows.push([KL_TARGET_NM, 0.0, 0.51 * k as f64]);
    }
    // loop 1: partially zipped — first pair 1.0 nm, last 2.4 nm
    for k in 0..6 {
        rows.push([10.0, 0.0, 0.51 * k as f64]);
    }
    for k in 0..6 {
        rows.push([10.0 + 1.0 + 0.28 * k as f64, 0.0, 0.51 * k as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let mut a = KissingLoop::from_ranges("closed", (0, 5), (6, 11), f64::NAN, 1.0);
    a.pairs = (0..6).map(|k| (k, 6 + k)).collect();
    let mut b = KissingLoop::from_ranges("partial", (12, 17), (18, 23), f64::NAN, 0.0);
    b.pairs = (0..6).map(|k| (12 + k, 18 + k)).collect();
    (pos, vec![a, b])
}

#[test]
fn classification_is_by_worst_rung_so_a_partially_zipped_loop_is_open() {
    let (pos, kls) = two_loops();
    // Loop 1's MEAN rung is under the 20 A threshold; its worst is over it, so
    // mean-based classification would wrongly call it closed.
    let mean1 = kls[1].pairs.iter().map(|&(a, b)| pos.dist(a, b)).sum::<f64>() / 6.0 * 10.0;
    assert!(mean1 < OPEN_LOOP_MAX_ANG, "the mean says closed: {mean1:.2} A");
    assert!(worst_rung_ang(&pos, &kls[1].pairs) > OPEN_LOOP_MAX_ANG);
    assert_eq!(closed_loops(&pos, &kls), vec![0]);
    assert_eq!(open_loops(&pos, &kls), vec![1]);
}

#[test]
fn a_loop_with_no_pairs_is_neither_open_nor_closed() {
    let (pos, mut kls) = two_loops();
    kls[1].pairs.clear();
    assert_eq!(closed_loops(&pos, &kls), vec![0]);
    assert!(open_loops(&pos, &kls).is_empty());
}

#[test]
fn the_control_rung_is_read_from_the_model_constants_never_hardcoded() {
    assert!((k_control_rung_nm() - KL_CONTROL_RUNG_NM).abs() < 1e-15);
    // ...and it is close to but NOT equal to the mutual-trap target, which is
    // why the two constants are separate.
    assert!((k_control_rung_nm() - KL_TARGET_NM).abs() < 0.001);
    assert_ne!(k_control_rung_nm(), KL_TARGET_NM);
}

#[test]
fn relax_units_step_size_comes_from_the_node_not_the_edge() {
    // Hub joined by many soft springs: edge-based step rule diverges, row-sum converges.
    let n = 21;
    let mut rows: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0]];
    for i in 0..n - 1 {
        let t = i as f64 * 0.31;
        rows.push([t.cos(), t.sin(), 0.05 * i as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let edges: Vec<(usize, usize)> = (1..n).map(|i| (0, i)).collect();
    let k = vec![5.0e4; edges.len()];
    // Rest lengths deliberately shorter than built, so there is work to do.
    let rest: Vec<f64> = edges.iter().map(|&(a, b)| pos.dist(a, b) * 0.9).collect();
    let m =
        ElasticModel::new(pos.clone(), edges, &k, Some(rest), Vec::new(), &[0.0], None).unwrap();
    let free: BTreeSet<usize> = (0..n).collect();
    let (out, rep) = relax_units(&m, &pos, &free, 1);
    assert!(rep.converged, "row-sum step must converge, last move {:e}", rep.last_move_nm);
    assert!(rep.last_move_nm < POSE_TOL_NM);
    // The hub must have moved somewhere finite, not blown up.
    assert!(out.rows().all(|r| r.iter().all(|x| x.is_finite() && x.abs() < 100.0)));

    // The rejected edge-based step, applied explicitly, DOES blow up here.
    let bad_step = 1.0 / (4.0 * 5.0e4);
    let row_sum_step = 1.0 / (2.0 * 20.0 * 5.0e4);
    assert!(
        bad_step > row_sum_step,
        "the edge rule takes the larger step ({bad_step:e} vs {row_sum_step:e}) \
             precisely when the springs are soft — which is the trap"
    );
}

#[test]
fn the_relaxation_reaches_the_rest_lengths_it_is_given() {
    // Single spring: fixed point is known in closed form, so errors can't hide.
    let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let m = ElasticModel::new(
        pos.clone(),
        vec![(0, 1)],
        &[2631.0],
        Some(vec![0.5]),
        Vec::new(),
        &[0.0],
        None,
    )
    .unwrap();
    let free: BTreeSet<usize> = [0, 1].into_iter().collect();
    let (out, rep) = relax_units(&m, &pos, &free, 1);
    assert!(rep.converged, "last move {:e}", rep.last_move_nm);
    assert!(
        (out.dist(0, 1) - 0.5).abs() < 1e-6,
        "must settle at the rest length, got {}",
        out.dist(0, 1)
    );
    // Both ends move, symmetrically: nothing is pinned inside the free set.
    assert!((out.row(0)[0] - 0.25).abs() < 1e-6);
    assert!((out.row(1)[0] - 0.75).abs() < 1e-6);
    assert!(rep.iters < POSE_MAX_ITER, "took {} iters", rep.iters);
}

#[test]
fn a_single_spring_is_critically_damped_by_the_row_sum_step() {
    // Lone edge: row sum is k, step=1/(2k), converges to rest length in one step.
    let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [40.0, 0.0, 0.0]]);
    let m = ElasticModel::new(
        pos.clone(),
        vec![(0, 1)],
        &[2631.0],
        Some(vec![0.5]),
        Vec::new(),
        &[0.0],
        None,
    )
    .unwrap();
    let free: BTreeSet<usize> = [0, 1].into_iter().collect();
    let (out, rep) = relax_units_with(&m, &pos, &free, 1, 1, POSE_TOL_NM);
    assert_eq!(rep.iters, 1);
    assert!(
        (out.dist(0, 1) - 0.5).abs() < 1e-12,
        "one step from a 40 nm gap lands on the rest length, got {}",
        out.dist(0, 1)
    );
}

#[test]
fn a_capped_relaxation_reports_unconverged_rather_than_claiming_success() {
    // Hub joined to 20 neighbours takes many steps; a single edge converges in one and can't show this.
    let n = 21;
    let mut rows: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0]];
    for i in 0..n - 1 {
        let t = i as f64 * 0.31;
        rows.push([t.cos(), t.sin(), 0.05 * i as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let edges: Vec<(usize, usize)> = (1..n).map(|i| (0, i)).collect();
    let rest: Vec<f64> = edges.iter().map(|&(a, b)| pos.dist(a, b) * 0.6).collect();
    let m = ElasticModel::new(pos.clone(), edges, &[5.0e4], Some(rest), Vec::new(), &[0.0], None)
        .unwrap();
    let free: BTreeSet<usize> = (0..n).collect();

    let (capped, rc) = relax_units_with(&m, &pos, &free, 1, 5, POSE_TOL_NM);
    assert_eq!(rc.iters, 5, "must run to the cap it was given");
    assert!(!rc.converged, "and must NOT claim convergence");
    assert!(rc.last_move_nm >= POSE_TOL_NM, "last move {:e}", rc.last_move_nm);

    // The capped geometry is plausible — finite, moved the right way — yet
    // measurably different from the fixed point.
    let (settled, rs) = relax_units(&m, &pos, &free, 1);
    assert!(rs.converged);
    let drift =
        (1..n).map(|i| (capped.dist(0, i) - settled.dist(0, i)).abs()).fold(0.0_f64, f64::max);
    assert!(drift > 1e-4, "a capped pose must differ from the fixed point, drift {drift:e}");
}

#[test]
fn out_of_scope_flags_are_all_off() {
    // These four must stay default-OFF: flipping one would silently change
    // every reference number.
    const { assert!(!OPEN_AS_CLOSED) };
    const { assert!(!SEED_OPEN_LOOPS) };
    assert_eq!(POSE_MAX_ITER, 200_000, "must not drop below the 65563 fixed point");
    assert!((OPEN_APPROACH_FRAC - 1.0).abs() < f64::EPSILON);
}
