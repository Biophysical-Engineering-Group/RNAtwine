//! Connected components — the `scipy.sparse.csgraph.connected_components`
//! replacement.
//!
//! Owned by the **Elastic core** track.
//!
//! # Where Python uses this, and how often
//!
//! One site: `solve/junction.py::domain_groups` (line 613), which builds a dense
//! stack-adjacency matrix from `crossov` and inter-stack `backbone` edges plus
//! coaxial junctions, then labels its components.
//!
//! `ADOPTED_TERMS.md` §8 measures that site at **0 calls** on the adopted path —
//! `domain_groups` serves the staged route, not `fold(route="plain")`. So there is
//! no reference number to match here and none is claimed. What is ported is the
//! **label numbering convention**, because downstream code indexes by label and a
//! union-find that numbers components differently would silently permute those
//! indices.
//!
//! # SciPy's numbering, and matching it
//!
//! SciPy's undirected `connected_components` performs a breadth-first sweep over
//! vertices in increasing index order, assigning label 0 to the component of the
//! lowest-numbered vertex, label 1 to the component of the lowest vertex not yet
//! labelled, and so on. So **labels are ordered by each component's minimum
//! vertex**, not by discovery order over edges.
//!
//! That is not what a naive union-find gives. Union-find's representative is
//! whichever root the union heuristic happened to leave on top, and numbering by
//! first-seen root walks the *edge* list rather than the vertex list. Verified
//! against SciPy on a graph built for the purpose (`two_blocks_reversed` in
//! `porting/dump_elastic_core.py`, whose edges link 3-4 before 0-1): SciPy labels
//! the `{0,1,2}` block 0 and the `{3,4,5}` block 1; numbering by discovery order
//! reverses them. [`connected_components`] therefore relabels by minimum vertex as
//! a final pass, and the parity test asserts against the SciPy dump.

/// Disjoint-set union with union-by-size and full path compression.
///
/// `O(n alpha(n))` for the whole build, against SciPy's `O(n + m)` BFS — the same
/// complexity class in practice, and it accepts edges in any order without needing
/// the adjacency structure materialised first, which is what the caller
/// (`domain_groups`, building `A[sa, sb] = A[sb, sa] = 1`) has.
#[derive(Debug, Clone)]
pub struct UnionFind {
    parent: Vec<usize>,
    size: Vec<usize>,
    n_components: usize,
}

impl UnionFind {
    /// `n` singleton sets.
    #[must_use]
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            size: vec![1; n],
            n_components: n,
        }
    }

    /// The number of elements.
    #[must_use]
    pub fn len(&self) -> usize {
        self.parent.len()
    }

    /// True when there are no elements.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.parent.is_empty()
    }

    /// The representative of `i`, compressing the path.
    ///
    /// # Panics
    ///
    /// If `i >= len()`.
    pub fn find(&mut self, i: usize) -> usize {
        let mut root = i;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        // Second pass: point every node on the path straight at the root.
        let mut cur = i;
        while self.parent[cur] != root {
            let next = self.parent[cur];
            self.parent[cur] = root;
            cur = next;
        }
        root
    }

    /// Merge the sets of `a` and `b`. Returns `true` if they were distinct.
    ///
    /// # Panics
    ///
    /// If either index is out of range.
    pub fn union(&mut self, a: usize, b: usize) -> bool {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return false;
        }
        // Union by size. Note this makes the ROOT arbitrary from the caller's
        // point of view, which is exactly why `connected_components` relabels.
        let (big, small) = if self.size[ra] >= self.size[rb] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        self.parent[small] = big;
        self.size[big] += self.size[small];
        self.n_components -= 1;
        true
    }

    /// Are `a` and `b` in the same set?
    ///
    /// # Panics
    ///
    /// If either index is out of range.
    pub fn connected(&mut self, a: usize, b: usize) -> bool {
        self.find(a) == self.find(b)
    }

    /// How many sets remain.
    #[must_use]
    pub fn n_components(&self) -> usize {
        self.n_components
    }
}

/// `(n_components, labels)` for an undirected graph on `n` vertices, matching
/// `scipy.sparse.csgraph.connected_components(A, directed=False)`.
///
/// Labels are ordered by each component's **minimum vertex index** — SciPy's
/// convention, and not what a union-find gives on its own. See the module docs.
/// Self-loops are ignored (they connect a vertex to itself); duplicate edges are
/// harmless.
///
/// # Panics
///
/// If an edge names a vertex `>= n`.
#[must_use]
pub fn connected_components(n: usize, edges: &[(usize, usize)]) -> (usize, Vec<usize>) {
    let mut uf = UnionFind::new(n);
    for &(a, b) in edges {
        assert!(
            a < n && b < n,
            "edge ({a}, {b}) is out of range for {n} vertices"
        );
        if a != b {
            uf.union(a, b);
        }
    }
    // Relabel by first appearance in increasing vertex order, which is the same
    // thing as ordering by each component's minimum vertex.
    let mut label_of_root: std::collections::HashMap<usize, usize> =
        std::collections::HashMap::new();
    let mut labels = vec![0usize; n];
    let mut next = 0usize;
    for i in 0..n {
        let r = uf.find(i);
        let l = *label_of_root.entry(r).or_insert_with(|| {
            let l = next;
            next += 1;
            l
        });
        labels[i] = l;
    }
    (next, labels)
}

/// The components as vertex lists, in label order.
///
/// Python: `[[k for k in range(ns) if lab[k] == c] for c in range(n_comp)]` — the
/// return shape `solve/junction.py::domain_groups` actually produces. Each inner
/// list is in increasing vertex order, as the comprehension gives.
#[must_use]
pub fn component_lists(n: usize, edges: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let (n_comp, labels) = connected_components(n, edges);
    let mut out = vec![Vec::new(); n_comp];
    for (v, &l) in labels.iter().enumerate() {
        out[l].push(v);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_path_is_one_component() {
        let (n, lab) = connected_components(5, &[(0, 1), (1, 2), (2, 3), (3, 4)]);
        assert_eq!(n, 1);
        assert_eq!(lab, vec![0; 5]);
    }

    #[test]
    fn an_edgeless_graph_is_all_singletons() {
        let (n, lab) = connected_components(4, &[]);
        assert_eq!(n, 4);
        assert_eq!(lab, vec![0, 1, 2, 3]);
    }

    #[test]
    fn labels_are_ordered_by_minimum_vertex_not_by_discovery() {
        // The case the numbering convention exists for: edges link {3,4,5} BEFORE
        // {0,1,2}, so a union-find numbering by first-seen root would label the
        // upper block 0. SciPy labels by minimum vertex. Dumped from scipy as
        // `two_blocks_reversed` in porting/dump_elastic_core.py; the parity test
        // asserts against that dump, and this is the unit-level statement of it.
        let (n, lab) = connected_components(6, &[(3, 4), (4, 5), (0, 1), (1, 2)]);
        assert_eq!(n, 2);
        assert_eq!(
            lab,
            vec![0, 0, 0, 1, 1, 1],
            "the {{0,1,2}} block must be label 0"
        );
    }

    #[test]
    fn an_isolated_vertex_between_two_components_keeps_its_place_in_the_numbering() {
        // 0-4 and 1-3 are joined; 2 is alone. SciPy numbers by minimum vertex, so
        // {0,4} is 0, {1,3} is 1, {2} is 2 — the singleton does NOT come last just
        // because it has no edges.
        let (n, lab) = connected_components(5, &[(0, 4), (1, 3)]);
        assert_eq!(n, 3);
        assert_eq!(lab, vec![0, 1, 2, 1, 0]);
    }

    #[test]
    fn self_loops_do_not_merge_anything() {
        let (n, lab) = connected_components(3, &[(0, 0), (1, 1), (2, 2)]);
        assert_eq!(n, 3);
        assert_eq!(lab, vec![0, 1, 2]);
    }

    #[test]
    fn duplicate_edges_are_harmless() {
        let (n, lab) = connected_components(3, &[(0, 1), (0, 1), (1, 0)]);
        assert_eq!(n, 2);
        assert_eq!(lab, vec![0, 0, 1]);
    }

    #[test]
    fn component_lists_match_the_python_comprehension_shape() {
        let out = component_lists(6, &[(3, 4), (4, 5), (0, 1), (1, 2)]);
        assert_eq!(out, vec![vec![0, 1, 2], vec![3, 4, 5]]);
    }

    #[test]
    fn union_find_reports_membership_and_counts() {
        let mut uf = UnionFind::new(6);
        assert_eq!(uf.n_components(), 6);
        assert!(uf.union(0, 1));
        assert!(!uf.union(1, 0), "already joined");
        assert!(uf.connected(0, 1));
        assert!(!uf.connected(0, 2));
        assert_eq!(uf.n_components(), 5);
        assert_eq!(uf.len(), 6);
    }

    #[test]
    fn path_compression_survives_a_long_chain() {
        // A degenerate build order that would make an uncompressed find O(n).
        let mut uf = UnionFind::new(1000);
        for i in 0..999 {
            uf.union(i, i + 1);
        }
        assert_eq!(uf.n_components(), 1);
        assert!(uf.connected(0, 999));
        // After the finds above, every node points directly at the root.
        let root = uf.find(0);
        assert!((0..1000).all(|i| uf.parent[i] == root || i == root));
    }

    #[test]
    fn an_empty_graph_is_handled() {
        let (n, lab) = connected_components(0, &[]);
        assert_eq!(n, 0);
        assert!(lab.is_empty());
        assert!(UnionFind::new(0).is_empty());
    }

    #[test]
    #[should_panic(expected = "out of range")]
    fn an_out_of_range_edge_panics_rather_than_silently_growing_the_graph() {
        let _ = connected_components(3, &[(0, 7)]);
    }
}
