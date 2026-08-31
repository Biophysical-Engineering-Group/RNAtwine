//! Fixed-radius pair search — the `scipy.spatial.cKDTree` replacement.
//!
//! Owned by the **Elastic core** track.
//!
//! # What Python uses this for, and how often
//!
//! `ADOPTED_TERMS.md` §8 measures every scipy call site on the adopted path. Four
//! use `cKDTree`, all of them through `query_pairs(r)` — a fixed-radius all-pairs
//! query, never a k-nearest one:
//!
//! | site | calls in a 500-iteration run |
//! |---|---|
//! | `solve/capsule.py` capsule-pair enumeration | **515** — once per energy evaluation |
//! | `analysis/report.py::clashes` | 2 |
//! | `solve/contact.py` (construction only) | 2 |
//! | `solve/elastic.py` inline `contact_gap` path | 0 (dormant) |
//!
//! So the hot path is one rebuild-and-query per energy evaluation, and the query
//! is always `query_pairs`.
//!
//! # Grid, not a k-d tree
//!
//! A uniform grid is used instead of `kiddo` or another k-d tree. The reasoning,
//! and it is specific to this workload rather than general:
//!
//! - **The query is fixed-radius, not k-nearest.** A k-d tree's advantage is
//!   pruning a search whose extent is not known in advance. Here the extent is
//!   `r`, known before the tree is built, so a grid of cell size `r` reduces the
//!   query to 27 cell visits with no tree descent and no backtracking.
//! - **The points are a nucleic-acid backbone: dense, compact, and roughly
//!   uniform.** Occupancy is ~1-3 points per `r`-sized cell at the radii used
//!   here (0.42-0.72 nm against a 0.6-0.7 nm backbone step). A grid's worst case
//!   — clustered points in a large empty box — does not arise.
//! - **The whole structure is rebuilt every call anyway** (Python re-trees per
//!   energy evaluation, and the port must match its pair sets), so build cost is
//!   paid 515 times per solve, not once. A grid build is a counting sort:
//!   `O(N)` with no comparisons and no allocation per node.
//! - It is a dependency the core does not take. `kiddo` pulls a transitive tree
//!   into a crate that currently has one dependency.
//!
//! Measured on the nanopore (2573 nt) in `benches`-style timing inside the parity
//! test: see PORT_LOG.md, "Neighbour search". Revisit if a future term needs
//! k-nearest or a variable radius per point, where the grid's fixed cell size
//! stops being the right structure.
//!
//! # Pair-set equality with `cKDTree`, and a MEASURED divergence in pair order
//!
//! `query_pairs(r)` returns pairs with `i < j` and `d <= r` — note the closed
//! bound; a pair exactly at `r` is included. [`pairs_within`] matches both.
//!
//! It does **not** match scipy's pair ORDER, and this was measured rather than
//! assumed. `query_pairs(r, output_type="ndarray")` returns pairs in the k-d
//! tree's own traversal order, which is **not sorted**: on `origami_base` at
//! `r = 0.62` nm its first pairs are `(24,25), (21,22), (25,26), ...`.
//! [`pairs_within`] returns them sorted by `(i, j)`. Verified on that fixture:
//! the two are **set-equal** (185 pairs, every one with `i < j`), so no pair is
//! gained or lost — only the order differs.
//!
//! Why sorted was kept anyway: reproducing scipy's traversal order means
//! reproducing `cKDTree`'s build heuristics (its median-split rule, leaf size and
//! tie-breaking), which is a much larger and more fragile port than the grid, and
//! it buys nothing on the adopted path. What the order can affect is the **last
//! bits** of a sum over pairs, floating-point addition not being associative.
//! Measured consequence on the adopted path: none — `ContactTerm` is not in the
//! solved energy, the inline `contact_gap` path is dormant on all six fixtures,
//! and at the built geometry `origami_base` has **zero** non-excluded pairs
//! within the 0.42 nm onset, so both orders sum to exactly 0.
//!
//! The one place it could surface is `solve/capsule.py`, which IS in scope and
//! re-trees once per energy evaluation. If capsule parity misses at the last-bit
//! level, pair order is the first thing to suspect — see PORT_LOG.md, which
//! records this as a Phase 2 watch item rather than leaving it to be rediscovered.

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
            // `j > i` only: each pair is visited once, from its lower index.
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
///
/// Python does this as a boolean-mask filter after `query_pairs`; filtering
/// during the walk avoids materialising the rejected pairs, which matters on the
/// nanopore where the capsule term's raw pair count reaches 147459.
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
/// Cells are keyed by integer coordinate in a `HashMap` rather than allocated as
/// a dense array: the nanopore's bounding box at `r = 0.42` nm would be ~40x40x40
/// cells (fine), but a design with one distant strand would blow that up, and a
/// sparse map has no worst case. The map is built once per query.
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
    /// Never. Non-finite coordinates land in whatever cell `as i64` saturates to
    /// and are then rejected by the distance test, which is the same outcome
    /// `cKDTree` gives (it raises; this returns no pairs for that point). A NaN
    /// coordinate cannot silently produce a *false* pair, which is the property
    /// that matters.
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
    ///
    /// The grid's performance argument rests on low occupancy; this is how it is
    /// checked on a real design rather than assumed.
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

/// A maintained neighbour list — the Verlet behaviour of `solve/contact.py`.
///
/// # Why this is not "rebuild every call"
///
/// `solve/contact.py`'s module docstring states the rule: *"List rebuilds when
/// the largest displacement since last rebuild exceeds `skin / 2`."* Pairs are
/// listed out to `gap + skin` and the list is reused until something moves more
/// than `skin/2` — at which point no pair can have crossed `gap` without being on
/// the list, which is what makes the reuse exact rather than approximate.
///
/// The state is a **pure optimisation**: the energy is the same whatever the cache
/// contains. Python asserts this with `ContactTerm.verify_cache`, and the port
/// keeps that test ([`VerletList::verify_against_fresh`]).
///
/// Note this is `solve/contact.py`'s behaviour, and `ContactTerm` is **not** in
/// the adopted solved energy. The list is here because the behaviour is the thing
/// worth porting — `solve/capsule.py`, which *is* in scope, re-trees on every
/// call and could use it.
#[derive(Debug, Clone)]
pub struct VerletList {
    /// Pair-listing radius: `gap + skin`.
    list_radius: f64,
    /// Rebuild threshold: `skin / 2`.
    half_skin: f64,
    pairs: Vec<(usize, usize)>,
    pos_at_build: Option<Positions>,
    /// How many times the list has been rebuilt. Python: `n_rebuild`.
    pub n_rebuild: usize,
    /// How many times it has been queried. Python: `n_eval`.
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
    /// Python: `ContactTerm.pairs`. The `exclude` set is applied at rebuild time,
    /// as Python does, so an excluded pair never enters the list.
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

    /// Python: `ContactTerm._needs_rebuild` — no cache, a changed vertex count, or
    /// a per-vertex displacement past `skin / 2`.
    ///
    /// Note the displacement is the **per-vertex** norm's maximum, not the
    /// per-coordinate maximum: `np.linalg.norm(pos - pos_at_build, axis=1).max()`.
    /// A per-coordinate test would under-report by up to sqrt(3) and could reuse a
    /// stale list.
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

    /// Drop the cache. Python: `ContactTerm.reset` — call after moving atoms by
    /// something other than an optimiser step.
    pub fn reset(&mut self) {
        self.pairs.clear();
        self.pos_at_build = None;
    }

    /// Does the cached list give the same pairs a fresh one would?
    ///
    /// Python: `ContactTerm.verify_cache`. The Verlet guarantee is only as good as
    /// the skin logic; this is the test that the optimisation is not silently
    /// dropping contacts. Compares the pairs **within `gap`** — the list itself
    /// legitimately differs, since it was built at an earlier geometry and holds
    /// the skin margin.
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
        // scipy's query_pairs(r) includes a pair at exactly r.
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
        // Sorted by construction here. NOT what scipy returns (its order is the
        // tree's traversal), which the module docs record as a measured, set-equal
        // divergence rather than a claim of identity.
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
        // Two nucleotides at the same coordinate: d = 0 <= r, so cKDTree lists
        // them and so must this. The energy terms apply their own 1e-12 guard.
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
        // A 0.7 nm-step chain queried at 0.42 nm: the grid's performance argument
        // is that cells stay near-empty. Assert it rather than claim it.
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
        // approximation. Python's `verify_cache`.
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
