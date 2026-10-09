use super::*;

#[test]
fn one_hinge_leaves_two_bodies_and_two_hinges_weld_them() {
    assert_eq!(rigid_components(2, &[(0, 1, 5)]), vec![0, 1]);
    assert_eq!(rigid_components(2, &[(0, 1, 5), (0, 1, 5)]), vec![0, 0]);
    assert_eq!(rigid_components(2, &[(0, 1, 6)]), vec![0, 0]);
}

#[test]
fn a_hinge_between_two_welded_pairs_splits_them_until_a_ring_closes() {
    let chain = [(0, 1, 6), (1, 2, 5), (2, 3, 6)];
    assert_eq!(rigid_components(4, &chain), vec![0, 0, 1, 1]);
    let mut ring = chain.to_vec();
    ring.push((3, 0, 1));
    assert_eq!(rigid_components(4, &ring), vec![0, 0, 0, 0]);
}

#[test]
fn single_bars_count_and_redundant_bars_do_not() {
    // Five single bars are one short of welding two bodies; a redundant extra between bodies
    // already welded changes nothing.
    let five: Vec<(usize, usize, usize)> = (0..5).map(|_| (1, 2, 1)).collect();
    assert_eq!(rigid_components(3, &[[(0, 1, 6)].as_slice(), &five].concat()), vec![0, 0, 1]);
    assert_eq!(rigid_components(3, &[(0, 1, 6), (0, 1, 3), (1, 2, 6)]), vec![0, 0, 0]);
}

#[test]
fn unconstrained_and_self_bars_leave_bodies_alone() {
    assert_eq!(rigid_components(3, &[(1, 1, 6)]), vec![0, 1, 2]);
    assert!(rigid_components(0, &[]).is_empty());
}
