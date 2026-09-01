//! Connected components, matching `scipy.sparse.csgraph.connected_components`.
//!
//! Labels are ordered by each component's minimum vertex index, not by
//! discovery order, because downstream code indexes by label and depends on
//! this numbering.

/// Disjoint-set union with union-by-size and full path compression.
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
        // Union by size; the resulting root is arbitrary, which is why
        // `connected_components` relabels afterward.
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
/// Labels are ordered by each component's minimum vertex index, not by
/// discovery order. Self-loops are ignored; duplicate edges are harmless.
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
    // Relabel by first appearance in increasing vertex order, i.e. by each
    // component's minimum vertex.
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

/// The components as vertex lists, in label order. Each inner list is in
/// increasing vertex order.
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
        // Edges link {3,4,5} before {0,1,2}; labels must still be ordered by
        // minimum vertex, so the {0,1,2} block is label 0.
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
        // 0-4 and 1-3 are joined; 2 is alone. Labels order by minimum vertex, so
        // the singleton does not sort last just because it has no edges.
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
