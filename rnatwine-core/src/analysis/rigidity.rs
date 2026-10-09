//! Rigid components of a body-bar framework: one rigid body per nucleotide, constraints as
//! bars between two bodies, decided by the (6,6) pebble game.
//!
//! Generic rigidity of a body-bar framework depends on the bar count alone (Tay), so no
//! geometry enters: callers choose how many bars each contact is worth. Rigid components
//! partition the bodies, since two rigid sets sharing a body are rigid together.
//!
//! Long-form notes: docs/pdb_import.md

use std::collections::{BTreeMap, BTreeSet};

/// Degrees of freedom of a rigid body, and the pebbles each starts with.
const K: usize = 6;

/// The pebble game state: free pebbles per body and the independent bars inserted so far,
/// each directed away from the body whose pebble covers it.
struct Pebbles {
    free: Vec<usize>,
    out: Vec<BTreeMap<usize, usize>>,
}

impl Pebbles {
    fn new(n: usize) -> Self {
        Self { free: vec![K; n], out: vec![BTreeMap::new(); n] }
    }

    /// Moves one pebble to `start` from a body reachable along directed bars, avoiding
    /// `avoid`, reversing the path it came by. False when none is reachable.
    fn fetch(&mut self, start: usize, avoid: usize) -> bool {
        let mut parent: BTreeMap<usize, usize> = BTreeMap::new();
        let mut seen: BTreeSet<usize> = [start, avoid].into_iter().collect();
        let mut stack = vec![start];
        while let Some(u) = stack.pop() {
            let next: Vec<usize> =
                self.out[u].keys().copied().filter(|w| !seen.contains(w)).collect();
            for w in next {
                seen.insert(w);
                parent.insert(w, u);
                if self.free[w] > 0 {
                    self.free[w] -= 1;
                    let mut x = w;
                    while let Some(&p) = parent.get(&x) {
                        let c = self.out[p].get_mut(&x).expect("path bar");
                        *c -= 1;
                        if *c == 0 {
                            self.out[p].remove(&x);
                        }
                        *self.out[x].entry(p).or_insert(0) += 1;
                        x = p;
                    }
                    self.free[start] += 1;
                    return true;
                }
                stack.push(w);
            }
        }
        false
    }

    /// Gathers `want` free pebbles on `u` and `v` together, if the framework allows.
    fn gather(&mut self, u: usize, v: usize, want: usize) -> bool {
        while self.free[u] + self.free[v] < want {
            if self.free[u] < K && self.fetch(u, v) {
                continue;
            }
            if self.free[v] < K && self.fetch(v, u) {
                continue;
            }
            return false;
        }
        true
    }

    /// Inserts one bar if it is independent of those already in.
    fn add(&mut self, u: usize, v: usize) -> bool {
        if !self.gather(u, v, K + 1) {
            return false;
        }
        let (a, b) = if self.free[u] > 0 { (u, v) } else { (v, u) };
        self.free[a] -= 1;
        *self.out[a].entry(b).or_insert(0) += 1;
        true
    }
}

/// Rigid component of each of `n` bodies, numbered from 0 in order of first appearance.
/// `bars` are `(i, j, count)`: `count` parallel bars between bodies `i` and `j`; a bar from a
/// body to itself is ignored. Two bodies share a component exactly when no further bar
/// between them would be independent of the rest.
#[must_use]
pub fn rigid_components(n: usize, bars: &[(usize, usize, usize)]) -> Vec<usize> {
    let mut pg = Pebbles::new(n);
    for &(i, j, c) in bars {
        if i == j || i >= n || j >= n {
            continue;
        }
        for _ in 0..c {
            pg.add(i, j);
        }
    }
    let mut root: Vec<usize> = (0..n).collect();
    fn find(root: &mut [usize], mut x: usize) -> usize {
        while root[x] != x {
            root[x] = root[root[x]];
            x = root[x];
        }
        x
    }
    let pairs: BTreeSet<(usize, usize)> = bars
        .iter()
        .filter(|&&(i, j, _)| i != j && i < n && j < n)
        .map(|&(i, j, _)| (i.min(j), i.max(j)))
        .collect();
    for (i, j) in pairs {
        let (a, b) = (find(&mut root, i), find(&mut root, j));
        if a != b && !pg.gather(i, j, K + 1) {
            root[a] = b;
        }
    }
    let mut label: BTreeMap<usize, usize> = BTreeMap::new();
    (0..n)
        .map(|x| {
            let r = find(&mut root, x);
            let next = label.len();
            *label.entry(r).or_insert(next)
        })
        .collect()
}

#[cfg(test)]
#[path = "../tests/analysis_rigidity.rs"]
mod tests;
