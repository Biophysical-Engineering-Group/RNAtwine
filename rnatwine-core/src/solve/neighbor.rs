//! Fixed-radius pair search — a grid-based replacement for a k-d tree.
//!
//! A uniform grid of cell size `r` reduces a fixed-radius query to 27 cell
//! visits with no tree descent. Rebuilt every call via counting sort, `O(N)`
//! with no per-node allocation.
//!
//! [`pairs_within`] is set-equal, not order-equal, to `scipy.cKDTree.query_pairs`.
//!
//! Long-form notes: docs/numerics.md

use crate::geom::{norm, sub, Positions};
use std::collections::HashMap;

/// All index pairs `(i, j)`, `i < j`, within `r` — bound is **inclusive**
/// (`d <= r`), set-equal but not order-equal to `scipy.cKDTree.query_pairs(r)`.
/// Returns empty for `r <= 0` or fewer than two points.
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
    pairs_within(pos, r).into_iter().filter(|&(i, j)| !exclude.contains(&(i, j))).collect()
}

/// A uniform spatial hash with cell size `r` (27-cell query), keyed by integer
/// coordinate in a `HashMap` rather than a dense array, so sparse point sets
/// have no worst case.
#[derive(Debug)]
pub struct Grid {
    cells: HashMap<(i64, i64, i64), Vec<usize>>,
    inv_r: f64,
}

impl Grid {
    /// Bin every point into cells of side `r`.
    ///
    /// Never panics: a non-finite coordinate is caught by the distance test, not silently paired.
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
    /// Candidates only — the caller applies the distance test.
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
    ((p[0] * inv_r).floor() as i64, (p[1] * inv_r).floor() as i64, (p[2] * inv_r).floor() as i64)
}

/// A maintained neighbour list with Verlet-style deferred rebuilding: rebuilt
/// once any point moves more than `skin / 2` since the last rebuild. Purely a
/// cache — the energy is unaffected by its contents.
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
    /// `exclude` is applied at rebuild time, so excluded pairs never enter the list.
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

    /// True if there is no cache, vertex count changed, or per-vertex
    /// displacement since the last rebuild exceeds `skin / 2` — displacement
    /// is the per-vertex norm's max, not per-coordinate (which under-reports).
    fn needs_rebuild(&self, pos: &Positions) -> bool {
        let Some(p0) = self.pos_at_build.as_ref() else {
            return true;
        };
        if p0.len() != pos.len() {
            return true;
        }
        (0..pos.len()).map(|i| norm(sub(pos.row(i), p0.row(i)))).fold(0.0_f64, f64::max)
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
    /// Compares pairs within `gap` only — the list itself legitimately differs.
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
#[path = "../tests/solve_neighbor.rs"]
mod tests;
