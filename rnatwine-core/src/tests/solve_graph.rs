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
    assert_eq!(lab, vec![0, 0, 0, 1, 1, 1], "the {{0,1,2}} block must be label 0");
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
