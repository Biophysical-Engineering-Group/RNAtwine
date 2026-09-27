use super::*;

/// A straight hairpin along +x: stem pairs (i, 2m-1-i) for i < stem, the loop between, then
/// an unpaired tail far away standing in for the rest of the tile (an arm is at most half a
/// design).
fn hairpin(stem: usize, loop_nt: usize) -> (Vec<Option<usize>>, Positions) {
    let (n, tail) = (2 * stem + loop_nt, 2 * stem + loop_nt + 4);
    let mut partner = vec![None; n + tail];
    for i in 0..stem {
        partner[i] = Some(n - 1 - i);
        partner[n - 1 - i] = Some(i);
    }
    let rows: Vec<Vec3> = (0..n)
        .map(|i| {
            if i < stem {
                [0.28 * i as f64, 0.5, 0.0]
            } else if i >= stem + loop_nt {
                [0.28 * (n - 1 - i) as f64, -0.5, 0.0]
            } else {
                [0.28 * stem as f64 + 0.3, 0.1 * (i - stem) as f64 - 0.3, 0.0]
            }
        })
        .chain((0..tail).map(|t| [-5.0 - 0.5 * t as f64, 0.0, 0.0]))
        .collect();
    (partner, Positions::from_rows(&rows))
}

#[test]
fn the_arm_runs_from_the_stem_base_through_the_loop() {
    let (partner, pos) = hairpin(5, 7);
    let a = hairpin_arm(&partner, &pos, (6, 10)).expect("an arm");
    assert_eq!(a.idx, 0..=16);
    assert!((a.pivot[0]).abs() < 1e-12 && a.axis[0] > 0.9, "{a:?}");
}

#[test]
fn a_stack_break_ends_the_arm() {
    let (partner, pos) = hairpin(5, 7);
    let mut rows: Vec<Vec3> = pos.rows().collect();
    // Move the outer two pairs 3 nm away: a crossover-like jump between pair 1 and pair 2.
    for i in [0, 1, 15, 16] {
        rows[i][1] += 3.0;
    }
    let a = hairpin_arm(&partner, &Positions::from_rows(&rows), (6, 10)).expect("an arm");
    assert_eq!(a.idx, 2..=14);
}

#[test]
fn a_half_in_no_hairpin_has_no_arm() {
    let partner = vec![None; 12];
    let pos = Positions::from_rows(&vec![[0.0; 3]; 12]);
    assert!(hairpin_arm(&partner, &pos, (4, 6)).is_none());
}

#[test]
fn a_swing_turns_the_arm_a_right_angle_and_keeps_its_shape() {
    let (partner, pos) = hairpin(5, 7);
    let a = hairpin_arm(&partner, &pos, (6, 10)).expect("an arm");
    let s = swung(&pos, std::slice::from_ref(&a), [0.0, 0.0, 1.0]).expect("swung");
    let tip: Vec3 = crate::linalg::mean(&(6..=10).map(|i| s.row(i)).collect::<Vec<_>>());
    let dir = crate::linalg::normalized(sub(tip, a.pivot), 1e-9).expect("dir");
    assert!(dir[2] > 0.99, "the arm now points along +z: {dir:?}");
    for i in 0..17 {
        for j in 0..17 {
            let (d0, d1) = (norm(sub(pos.row(i), pos.row(j))), norm(sub(s.row(i), s.row(j))));
            assert!((d0 - d1).abs() < 1e-9, "rigid: {i}-{j}");
        }
    }
    let along = a.axis;
    assert!(swung(&pos, &[a], along).is_none(), "no turn along the arm itself");
}

#[test]
fn candidates_are_perpendicular_to_the_loop_axis_and_start_out_of_plane() {
    let c = candidate_directions([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    assert_eq!(c.len(), 8);
    assert_eq!(c[0].0, "out of plane");
    assert!(norm(sub(c[0].1, [0.0, 0.0, 1.0])) < 1e-12);
    assert!(c
        .iter()
        .all(|(_, w)| dot(*w, [1.0, 0.0, 0.0]).abs() < 1e-12 && (norm(*w) - 1.0).abs() < 1e-12));
}

#[test]
fn contacts_count_close_pairs_and_honour_the_same_copy_filter() {
    let pos = Positions::from_rows(&[[0.0; 3], [0.3, 0.0, 0.0], [5.0, 0.0, 0.0], [5.2, 0.0, 0.0]]);
    assert_eq!(contacts(&pos, 2, |_, _| false), 2, "one pair inside each copy");
    assert_eq!(contacts(&pos, 2, |_, _| true), 0, "both filtered as own-copy");
    assert_eq!(contacts(&pos, 4, |_, _| true), 0);
    let apart = Positions::from_rows(&[[0.0; 3], [0.3, 0.0, 0.0]]);
    assert_eq!(contacts(&apart, 1, |_, _| true), 1, "different copies always count");
}
