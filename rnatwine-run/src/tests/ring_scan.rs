use super::*;
use rnatwine_core::model::assembly::{strip_joins, Join, JoinSite};

#[test]
fn sizes_read_as_ranges_lists_or_one() {
    assert_eq!(parse_sizes("3-8").unwrap(), vec![3, 4, 5, 6, 7, 8]);
    assert_eq!(parse_sizes("6, 3,5,5").unwrap(), vec![3, 5, 6]);
    assert_eq!(parse_sizes("4").unwrap(), vec![4]);
    assert!(parse_sizes("8-3").is_err());
    assert!(parse_sizes("1-4").is_err(), "a ring has two copies or more");
    assert!(parse_sizes("").is_err());
    assert!(parse_sizes("x").is_err());
}

/// A five-copy ring through sites "1" and "3", each copy joining the next.
fn ring5() -> AssemblySpec {
    let mut joins = Vec::new();
    for k in 0..5 {
        for s in ["1", "3"] {
            joins.push(Join {
                a: JoinSite { copy: k, site: s.into() },
                b: JoinSite { copy: (k + 1) % 5, site: s.into() },
            });
        }
    }
    AssemblySpec { copies: 5, joins, lattice: None, pivots: Vec::new() }
}

#[test]
fn a_ring_layout_is_rebuilt_as_a_ring_and_a_chain_of_any_size() {
    let (ring, chain) = ring_and_chain(&ring5(), 3).unwrap();
    assert_eq!((ring.copies, ring.joins.len()), (3, 6));
    assert_eq!((chain.copies, chain.joins.len()), (3, 4));
    assert!(ring.joins.iter().any(|j| j.a.copy == 2 && j.b.copy == 0), "the ring closes");
    assert!(!chain.joins.iter().any(|j| j.a.copy == 2 && j.b.copy == 0), "the chain does not");
    // from the chain itself, the same two
    let (r2, c2) = ring_and_chain(&chain, 3).unwrap();
    assert_eq!((r2, c2), (ring, chain));
}

#[test]
fn a_strip_has_no_ring_to_scan() {
    let s = ["1".to_string(), "8".to_string()];
    let strip = AssemblySpec {
        copies: 6,
        joins: strip_joins(6, &s, &Default::default()),
        lattice: None,
        pivots: Vec::new(),
    };
    let e = ring_and_chain(&strip, 4).unwrap_err().to_string();
    assert!(e.contains("ring or a chain"), "{e}");
}

#[test]
fn a_chain_whose_sites_join_in_opposite_directions_scans_at_any_size() {
    // An eight-copy chain through sites 1-3 (copy k to k + 1) and 6 (copy k + 1 to copy k), as a
    // ribbon whose site-6 forward half sits on the other edge is written.
    let mut joins = Vec::new();
    for k in 0..7 {
        for s in ["1", "2", "3"] {
            joins.push(Join {
                a: JoinSite { copy: k, site: s.into() },
                b: JoinSite { copy: k + 1, site: s.into() },
            });
        }
        joins.push(Join {
            a: JoinSite { copy: k + 1, site: "6".into() },
            b: JoinSite { copy: k, site: "6".into() },
        });
    }
    let chain8 = AssemblySpec { copies: 8, joins, lattice: None, pivots: Vec::new() };
    let (ring, chain) = ring_and_chain(&chain8, 12).expect("a chain layout");
    assert_eq!((ring.copies, ring.joins.len(), chain.joins.len()), (12, 48, 44));
    let six = |s: &AssemblySpec| -> Vec<(usize, usize)> {
        s.joins.iter().filter(|j| j.a.site == "6").map(|j| (j.a.copy, j.b.copy)).collect()
    };
    assert!(six(&chain).iter().all(|&(a, b)| a == b + 1), "site 6 runs k + 1 -> k");
    assert!(six(&ring).contains(&(0, 11)), "the ring closes site 6 from copy 0 to copy 11");
    assert!(ring.joins.iter().any(|j| j.a.site == "1" && (j.a.copy, j.b.copy) == (11, 0)));
    // The chain rebuilt at its own size is the file's.
    assert_eq!(ring_and_chain(&chain8, 8).unwrap().1, chain8);
}
