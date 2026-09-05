use super::*;
use std::collections::HashSet;

/// Brute force, as the oracle the grid is checked against.
fn brute(pos: &Positions, r: f64) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for i in 0..pos.len() {
        for j in (i + 1)..pos.len() {
            if pos.dist(i, j) <= r {
                out.push((i, j));
            }
        }
    }
    out
}

fn lcg_points(n: usize, extent: f64) -> Positions {
    // A deterministic generator so the test is reproducible without a
    // dependency. Not a good PRNG; adequate for filling a box.
    let mut s: u64 = 0x2026_0830;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        let mut c = [0.0; 3];
        for k in 0..3 {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let u = ((s >> 11) as f64) / ((1u64 << 53) as f64);
            c[k] = u * extent;
        }
        v.push(c);
    }
    Positions::from_rows(&v)
}

#[test]
fn grid_matches_brute_force_on_a_random_cloud() {
    let p = lcg_points(400, 5.0);
    for &r in &[0.2, 0.5, 1.0, 2.0] {
        assert_eq!(pairs_within(&p, r), brute(&p, r), "radius {r}");
    }
}

#[test]
fn the_radius_bound_is_inclusive_like_ckdtree() {
    // A pair at exactly d == r must be included.
    let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    assert_eq!(pairs_within(&p, 1.0), vec![(0, 1)], "d == r must be included");
    assert!(pairs_within(&p, 0.999_999_999).is_empty());
}

#[test]
fn pairs_are_sorted_and_lower_indexed_first() {
    // Sorted by construction here; scipy's order is its tree's
    // traversal, which is set-equal but not order-equal.
    let p = lcg_points(60, 1.0);
    let out = pairs_within(&p, 0.5);
    assert!(out.windows(2).all(|w| w[0] < w[1]), "sorted by (i, j)");
    assert!(out.iter().all(|&(i, j)| i < j));
}

#[test]
fn degenerate_inputs_return_nothing_rather_than_panicking() {
    let p = Positions::from_rows(&[[0.0; 3]]);
    assert!(pairs_within(&p, 1.0).is_empty(), "one point makes no pair");
    assert!(pairs_within(&lcg_points(10, 1.0), 0.0).is_empty(), "r = 0");
    assert!(pairs_within(&lcg_points(10, 1.0), -1.0).is_empty(), "r < 0");
}

#[test]
fn coincident_points_pair_with_each_other() {
    // Two points at the same coordinate: d = 0 <= r, so they must pair.
    let p = Positions::from_rows(&[[1.0; 3], [1.0; 3], [9.0; 3]]);
    assert_eq!(pairs_within(&p, 0.5), vec![(0, 1)]);
}

#[test]
fn exclusions_are_applied() {
    let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0], [0.2, 0.0, 0.0]]);
    let all = pairs_within(&p, 1.0);
    assert_eq!(all.len(), 3);
    let ex: HashSet<(usize, usize)> = [(0, 1), (1, 2)].into_iter().collect();
    assert_eq!(pairs_within_excluding(&p, 1.0, &ex), vec![(0, 2)]);
}

#[test]
fn occupancy_is_low_on_a_backbone_like_chain() {
    // Assert the grid's low-occupancy performance argument rather than
    // claim it.
    let pts: Vec<[f64; 3]> = (0..500).map(|i| [0.7 * f64::from(i), 0.0, 0.0]).collect();
    let p = Positions::from_rows(&pts);
    let (n_cells, max, mean) = Grid::build(&p, 0.42).occupancy();
    assert!(max <= 2, "max occupancy {max}");
    assert!(mean < 1.5, "mean occupancy {mean}");
    assert!(n_cells > 400);
}

#[test]
fn verlet_reuses_the_list_within_half_the_skin_and_rebuilds_beyond_it() {
    let p = lcg_points(200, 3.0);
    let ex = HashSet::new();
    let mut vl = VerletList::new(0.42, 0.30); // skin/2 = 0.15
    vl.pairs(&p, &ex);
    assert_eq!(vl.n_rebuild, 1, "first call builds");
    vl.pairs(&p, &ex);
    assert_eq!(vl.n_rebuild, 1, "no movement, no rebuild");

    // Move every vertex by 0.05 in each coordinate: |d| = 0.0866 < 0.15.
    let mut small = p.clone();
    for i in 0..small.len() {
        let r = small.row(i);
        small.set_row(i, [r[0] + 0.05, r[1] + 0.05, r[2] + 0.05]);
    }
    vl.pairs(&small, &ex);
    assert_eq!(vl.n_rebuild, 1, "0.087 nm < skin/2, list must be reused");

    // 0.1 in each coordinate from the build point: |d| = 0.173 > 0.15.
    let mut big = p.clone();
    for i in 0..big.len() {
        let r = big.row(i);
        big.set_row(i, [r[0] + 0.1, r[1] + 0.1, r[2] + 0.1]);
    }
    vl.pairs(&big, &ex);
    assert_eq!(vl.n_rebuild, 2, "0.173 nm > skin/2, list must be rebuilt");
    assert_eq!(vl.n_eval, 4);
}

#[test]
fn a_reused_list_still_gives_the_right_pairs() {
    // The property that makes the cache an optimisation rather than an
    // approximation.
    let p = lcg_points(300, 3.0);
    let ex = HashSet::new();
    let mut vl = VerletList::new(0.42, 0.30);
    vl.pairs(&p, &ex);
    let mut moved = p.clone();
    for i in 0..moved.len() {
        let r = moved.row(i);
        moved.set_row(i, [r[0] + 0.04, r[1] - 0.03, r[2] + 0.02]);
    }
    assert!(vl.verify_against_fresh(&moved, 0.42, &ex));
    assert_eq!(vl.n_rebuild, 1, "the point of the test is that it did NOT rebuild");
}

#[test]
fn reset_forces_a_rebuild() {
    let p = lcg_points(50, 2.0);
    let ex = HashSet::new();
    let mut vl = VerletList::new(0.42, 0.30);
    vl.pairs(&p, &ex);
    vl.reset();
    vl.pairs(&p, &ex);
    assert_eq!(vl.n_rebuild, 2);
}

#[test]
fn a_changed_vertex_count_forces_a_rebuild() {
    let ex = HashSet::new();
    let mut vl = VerletList::new(0.42, 0.30);
    vl.pairs(&lcg_points(50, 2.0), &ex);
    vl.pairs(&lcg_points(51, 2.0), &ex);
    assert_eq!(vl.n_rebuild, 2);
}
