//! Connected components, matching `scipy.sparse.csgraph.connected_components`.
//!
//! Labels are ordered by each component's minimum vertex index, not by
//! discovery order, because downstream code indexes by label and depends on
//! this numbering.
//!
//! Long-form notes: docs/numerics.md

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
        Self { parent: (0..n).collect(), size: vec![1; n], n_components: n }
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
    /// # Panics if `i >= len()`.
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
    /// # Panics if either index is out of range.
    pub fn union(&mut self, a: usize, b: usize) -> bool {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return false;
        }
        // Union by size; the resulting root is arbitrary, which is why
        // `connected_components` relabels afterward.
        let (big, small) = if self.size[ra] >= self.size[rb] { (ra, rb) } else { (rb, ra) };
        self.parent[small] = big;
        self.size[big] += self.size[small];
        self.n_components -= 1;
        true
    }

    /// Are `a` and `b` in the same set?
    ///
    /// # Panics if either index is out of range.
    pub fn connected(&mut self, a: usize, b: usize) -> bool {
        self.find(a) == self.find(b)
    }

    /// How many sets remain.
    #[must_use]
    pub fn n_components(&self) -> usize {
        self.n_components
    }
}

/// `(n_components, labels)` for an undirected graph, matching `scipy.sparse.csgraph.connected_components`.
///
/// # Panics if an edge names a vertex `>= n`.
#[must_use]
pub fn connected_components(n: usize, edges: &[(usize, usize)]) -> (usize, Vec<usize>) {
    let mut uf = UnionFind::new(n);
    for &(a, b) in edges {
        assert!(a < n && b < n, "edge ({a}, {b}) is out of range for {n} vertices");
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
#[path = "../tests/solve_graph.rs"]
mod tests;
