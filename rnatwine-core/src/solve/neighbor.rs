//! Fixed-radius pair search — a grid-based replacement for a k-d tree.
//!
//! A uniform grid of cell size `r` is used instead of a k-d tree: for a
//! fixed-radius query the extent is known in advance, so a grid reduces the
//! query to 27 cell visits with no tree descent. The structure is rebuilt on
//! every call, which is a counting sort — `O(N)` with no allocation per node.
//!
//! # Pair-set equality, order divergence
//!
//! [`pairs_within`] returns pairs `(i, j)` with `i < j` and `d <= r` (the
//! bound is closed: a pair exactly at `r` is included), sorted by `(i, j)`.
//! This is set-equal to `scipy.spatial.cKDTree.query_pairs(r)` but not
//! order-equal — scipy returns its tree's traversal order, which is not
//! sorted. Where pair order affects a floating-point sum over pairs, the two
//! implementations can differ in the last bits.

use crate::geom::{norm, sub, Positions};
use std::collections::HashMap;

/// All index pairs `(i, j)`, `i < j`, whose points are within `r`.
///
/// Set-equal to `scipy.spatial.cKDTree(pos).query_pairs(r, output_type="ndarray")`
/// — the bound is **inclusive** (`d <= r`), as scipy's is — but sorted by
/// `(i, j)`, where scipy returns its tree's traversal order. See the module docs:
/// the difference is order only, and its reach on the adopted path is measured at
/// nil.
///
/// Returns an empty vector for `r <= 0` or fewer than two points.
#[must_use]
pub fn pairs_within(pos: &Positions, r: f64) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    if r <= 0.0 || pos.len() < 2 {
        return out;
    }
    let grid = Grid::build(pos, r);
    let r2 = r * r;
    for i in 0..pos.len() {
        let pi = pos.row(i);
        grid.for_each_candidate(pi, |j| {
            // Each pair is visited once, from its lower index.
            if j > i {
                let d = sub(pos.row(j), pi);
                let d2 = d[0].mul_add(d[0], d[1].mul_add(d[1], d[2] * d[2]));
                if d2 <= r2 {
                    out.push((i, j));
                }
            }
        });
    }
    out.sort_unstable();
    out
}

/// All index pairs within `r` of a point in `pos`, excluding any pair in
/// `exclude` (which must be keyed `(min, max)`).
#[must_use]
pub fn pairs_within_excluding(
    pos: &Positions,
    r: f64,
    exclude: &std::collections::HashSet<(usize, usize)>,
) -> Vec<(usize, usize)> {
    pairs_within(pos, r)
        .into_iter()
        .filter(|&(i, j)| !exclude.contains(&(i, j)))
        .collect()
}

/// A uniform spatial hash with cell size `r`, so a fixed-radius query touches at
/// most the 27 cells around a point.
///
/// Cells are keyed by integer coordinate in a `HashMap` rather than a dense
/// array, so a sparse or unevenly distributed point set has no worst case.
#[derive(Debug)]
pub struct Grid {
    cells: HashMap<(i64, i64, i64), Vec<usize>>,
    inv_r: f64,
}

impl Grid {
    /// Bin every point into cells of side `r`.
    ///
    /// # Panics
    ///
    /// Never. A non-finite coordinate lands in whatever cell `as i64`
    /// saturates to and is then rejected by the distance test, so it cannot
    /// silently produce a false pair.
    #[must_use]
    pub fn build(pos: &Positions, r: f64) -> Self {
        let inv_r = 1.0 / r;
        let mut cells: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
        for i in 0..pos.len() {
            cells.entry(cell_of(pos.row(i), inv_r)).or_default().push(i);
        }
        Self { cells, inv_r }
    }

    /// Call `f` with every point index in the 27 cells around `p`.
    ///
    /// Candidates only — the caller applies the distance test. A cell of side `r`
    /// guarantees every point within `r` of `p` lies in one of these 27.
    pub fn for_each_candidate<F: FnMut(usize)>(&self, p: [f64; 3], mut f: F) {
        let (cx, cy, cz) = cell_of(p, self.inv_r);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(v) = self.cells.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &j in v {
                            f(j);
                        }
                    }
                }
            }
        }
    }

    /// Occupancy statistics: `(n_cells, max_per_cell, mean_per_cell)`.
    #[must_use]
    pub fn occupancy(&self) -> (usize, usize, f64) {
        let n_cells = self.cells.len();
        let max = self.cells.values().map(Vec::len).max().unwrap_or(0);
        let total: usize = self.cells.values().map(Vec::len).sum();
        let mean = if n_cells == 0 {
            0.0
        } else {
            #[allow(clippy::cast_precision_loss)]
            {
                total as f64 / n_cells as f64
            }
        };
        (n_cells, max, mean)
    }
}

#[allow(clippy::cast_possible_truncation)]
fn cell_of(p: [f64; 3], inv_r: f64) -> (i64, i64, i64) {
    (
        (p[0] * inv_r).floor() as i64,
        (p[1] * inv_r).floor() as i64,
        (p[2] * inv_r).floor() as i64,
    )
}

/// A maintained neighbour list with Verlet-style deferred rebuilding.
///
/// Pairs are listed out to `gap + skin` and the list is reused until some
/// point moves more than `skin / 2` since the last rebuild — at which point
/// no pair can have crossed `gap` without already being on the list, which is
/// what makes the reuse exact rather than approximate.
///
/// The cached state is a pure optimisation: the energy is the same whatever
/// the cache contains ([`VerletList::verify_against_fresh`] checks this).
#[derive(Debug, Clone)]
pub struct VerletList {
    /// Pair-listing radius: `gap + skin`.
    list_radius: f64,
    /// Rebuild threshold: `skin / 2`.
    half_skin: f64,
    pairs: Vec<(usize, usize)>,
    pos_at_build: Option<Positions>,
    /// How many times the list has been rebuilt.
    pub n_rebuild: usize,
    /// How many times it has been queried.
    pub n_eval: usize,
}

impl VerletList {
    /// A list that pairs out to `gap + skin` and rebuilds past `skin / 2`.
    #[must_use]
    pub fn new(gap: f64, skin: f64) -> Self {
        Self {
            list_radius: gap + skin,
            half_skin: 0.5 * skin,
            pairs: Vec::new(),
            pos_at_build: None,
            n_rebuild: 0,
            n_eval: 0,
        }
    }

    /// The current candidate pair list, rebuilt if the skin was breached.
    ///
    /// The `exclude` set is applied at rebuild time, so an excluded pair
    /// never enters the list.
    pub fn pairs(
        &mut self,
        pos: &Positions,
        exclude: &std::collections::HashSet<(usize, usize)>,
    ) -> &[(usize, usize)] {
        self.n_eval += 1;
        if self.needs_rebuild(pos) {
            self.pairs = pairs_within_excluding(pos, self.list_radius, exclude);
            self.pos_at_build = Some(pos.clone());
            self.n_rebuild += 1;
        }
        &self.pairs
    }

    /// True if there is no cache, the vertex count changed, or a per-vertex
    /// displacement since the last rebuild exceeds `skin / 2`.
    ///
    /// The displacement is the per-vertex norm's maximum, not the
    /// per-coordinate maximum; a per-coordinate test would under-report by up
    /// to sqrt(3) and could reuse a stale list.
    fn needs_rebuild(&self, pos: &Positions) -> bool {
        let Some(p0) = self.pos_at_build.as_ref() else {
            return true;
        };
        if p0.len() != pos.len() {
            return true;
        }
        (0..pos.len())
            .map(|i| norm(sub(pos.row(i), p0.row(i))))
            .fold(0.0_f64, f64::max)
            > self.half_skin
    }

    /// Drop the cache. Call after moving atoms by something other than an
    /// optimiser step.
    pub fn reset(&mut self) {
        self.pairs.clear();
        self.pos_at_build = None;
    }

    /// Does the cached list give the same pairs a fresh one would?
    ///
    /// Compares the pairs within `gap` — the list itself legitimately
    /// differs, since it was built at an earlier geometry and holds the skin
    /// margin.
    #[must_use]
    pub fn verify_against_fresh(
        &mut self,
        pos: &Positions,
        gap: f64,
        exclude: &std::collections::HashSet<(usize, usize)>,
    ) -> bool {
        let cached: Vec<(usize, usize)> = self
            .pairs(pos, exclude)
            .iter()
            .copied()
            .filter(|&(i, j)| pos.dist(i, j) <= gap)
            .collect();
        let fresh = pairs_within_excluding(pos, gap, exclude);
        cached == fresh
    }
}

#[cfg(test)]
mod tests {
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
                s = s
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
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
        assert_eq!(
            pairs_within(&p, 1.0),
            vec![(0, 1)],
            "d == r must be included"
        );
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
        assert_eq!(
            vl.n_rebuild, 1,
            "the point of the test is that it did NOT rebuild"
        );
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
}
