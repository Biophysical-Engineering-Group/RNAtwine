use super::*;

fn layout(copies: usize, sites: &[&str], topology: Topology) -> Layout {
    Layout {
        copies,
        promoted: sites.iter().map(|s| (*s).to_string()).collect(),
        topology,
        ..Layout::default()
    }
}

#[test]
fn the_default_layout_is_one_copy_with_nothing_promoted_and_writes_no_assembly() {
    // Callers outside this module fill only the fields they set and take the rest from here,
    // so a field added later reaches them through this one place.
    let l = Layout::default();
    assert_eq!((l.copies, l.topology), (1, Topology::Ring));
    assert!(l.promoted.is_empty() && l.partners.is_empty() && l.reversed.is_empty());
    assert_eq!(l.to_spec(), None, "the identity writes no [assembly] block");
}

fn declared(keys: &[&str]) -> Vec<Connector> {
    keys.iter()
        .map(|k| Connector { key: (*k).to_string(), n_bp: 6, status: ConnectorStatus::Internal })
        .collect()
}

/// `(a.copy, a.site, b.copy, b.site)` for each join, in order.
fn shape(spec: &AssemblySpec) -> Vec<(usize, String, usize, String)> {
    spec.joins.iter().map(|j| (j.a.copy, j.a.site.clone(), j.b.copy, j.b.site.clone())).collect()
}

#[test]
fn a_single_copy_and_an_empty_promotion_list_are_both_the_identity() {
    // The default must write no `[assembly]` block at all: a design that names no
    // assembly has to stay byte-identical on solve and on export.
    assert_eq!(Layout::default().to_spec(), None);
    assert_eq!(layout(1, &["1"], Topology::Ring).to_spec(), None);
    assert_eq!(layout(5, &[], Topology::Ring).to_spec(), None);
}

#[test]
fn a_ring_emits_the_copy_loop_outermost_and_wraps_the_last_copy_to_the_first() {
    // The ordering is the file's, not an arbitrary one: a config written here has to
    // read like a config written by hand, join for join.
    let spec = layout(3, &["1", "2"], Topology::Ring).to_spec().expect("a ring");
    assert_eq!(spec.copies, 3);
    assert_eq!(
        shape(&spec),
        vec![
            (0, "1".into(), 1, "1".into()),
            (0, "2".into(), 1, "2".into()),
            (1, "1".into(), 2, "1".into()),
            (1, "2".into(), 2, "2".into()),
            (2, "1".into(), 0, "1".into()),
            (2, "2".into(), 0, "2".into()),
        ]
    );
}

#[test]
fn a_chain_stops_short_of_the_wrap_and_leaves_the_end_connectors_free() {
    let ring = layout(4, &["1"], Topology::Ring).to_spec().expect("a ring");
    let chain = layout(4, &["1"], Topology::Chain).to_spec().expect("a chain");
    assert_eq!(ring.joins.len(), 4);
    assert_eq!(chain.joins.len(), 3, "one fewer join: no join from the last copy back");
    assert!(!chain.joins.iter().any(|j| j.b.copy == 0), "a chain must not wrap");
    assert_eq!(&shape(&ring)[..3], &shape(&chain)[..]);
}

#[test]
fn a_generated_layout_is_recovered_from_its_own_join_list() {
    // Round-trip in both directions, which is what makes a written config loadable
    // back into the two controls rather than showing up as an opaque list.
    for copies in 2..=8 {
        for topology in [Topology::Ring, Topology::Chain] {
            for sites in [&["1"][..], &["1", "2"][..], &["a", "b", "c"][..]] {
                let l = layout(copies, sites, topology);
                let spec = l.to_spec().expect("a spec");
                assert_eq!(infer(&spec), Some(l), "{copies} copies, {topology:?}, {sites:?}");
            }
        }
    }
}

#[test]
fn a_two_copy_ring_and_chain_are_told_apart_by_the_wrap() {
    // Two copies is the edge: a ring joins them twice (0-1 and 1-0), a chain once.
    let ring = layout(2, &["1"], Topology::Ring).to_spec().expect("ring");
    let chain = layout(2, &["1"], Topology::Chain).to_spec().expect("chain");
    assert_eq!(ring.joins.len(), 2);
    assert_eq!(chain.joins.len(), 1);
    assert_eq!(infer(&ring).map(|l| l.topology), Some(Topology::Ring));
    assert_eq!(infer(&chain).map(|l| l.topology), Some(Topology::Chain));
}

#[test]
fn a_join_list_the_two_controls_cannot_express_is_not_inferred() {
    // The generator is a convenience over the list, so anything outside it must come
    // back as `None` and be kept verbatim rather than silently rewritten.
    let branching = AssemblySpec {
        copies: 3,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: "1".into() },
                b: JoinSite { copy: 1, site: "1".into() },
            },
            Join {
                a: JoinSite { copy: 0, site: "2".into() },
                b: JoinSite { copy: 2, site: "2".into() },
            },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    assert_eq!(infer(&branching), None, "a branch is not a ring or a chain");

    let across_sites = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "1".into() },
            b: JoinSite { copy: 1, site: "2".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    // One site pairing a DIFFERENT one on the next copy is a partner, and is recovered.
    let l = infer(&across_sites).expect("a uniform cross-site join is a partner");
    assert_eq!(l.partners.get("1").map(String::as_str), Some("2"));
    assert_eq!(l.to_spec().as_ref(), Some(&across_sites));
    // A mapping that changes from step to step is not.
    let drifting = AssemblySpec {
        copies: 3,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: "1".into() },
                b: JoinSite { copy: 1, site: "2".into() },
            },
            Join {
                a: JoinSite { copy: 1, site: "1".into() },
                b: JoinSite { copy: 2, site: "3".into() },
            },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    assert_eq!(infer(&drifting), None, "a partner that changes per step is outside the generator");

    // Right joins, wrong order: the comparison is on the list, order included, because
    // the file's order is what a reader sees.
    let mut shuffled = layout(3, &["1", "2"], Topology::Ring).to_spec().expect("spec");
    shuffled.joins.swap(0, 5);
    assert_eq!(infer(&shuffled), None);
}

#[test]
fn a_site_the_design_does_not_declare_is_refused_and_named() {
    let spec = layout(3, &["7"], Topology::Ring).to_spec().expect("spec");
    let errs = validate(&spec, &declared(&["1", "2"]), Topology::Ring);
    assert_eq!(errs.len(), 1, "{errs:?}");
    assert!(errs[0].contains("\"7\""), "{errs:?}");
    assert!(errs[0].contains('1') && errs[0].contains('2'), "it must say what does exist");
}

#[test]
fn a_ring_whose_joins_do_not_close_is_refused_and_the_missing_step_is_named() {
    let mut spec = layout(4, &["1"], Topology::Ring).to_spec().expect("spec");
    // Drop the wrap: copies 3 and 0 are now unconnected, so this is a chain wearing
    // a ring's label.
    spec.joins.retain(|j| !(j.a.copy == 3 && j.b.copy == 0));
    let errs = validate(&spec, &declared(&["1"]), Topology::Ring);
    assert_eq!(errs.len(), 1, "{errs:?}");
    assert!(errs[0].contains("3-0"), "{errs:?}");
    assert!(errs[0].contains("chain"), "the message must offer the setup that is legal");
    // The same joins under the chain topology are correct, and pass.
    assert!(validate(&spec, &declared(&["1"]), Topology::Chain).is_empty());
}

#[test]
fn a_copy_no_join_reaches_is_refused() {
    // Copies 0-1 joined, copy 2 alone: two separate solves wearing one config.
    let spec = AssemblySpec {
        copies: 3,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "1".into() },
            b: JoinSite { copy: 1, site: "1".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let errs = validate(&spec, &declared(&["1"]), Topology::Chain);
    assert!(errs.iter().any(|e| e.contains("copy 2") || e.contains("copies 2")), "{errs:?}");
}

#[test]
fn a_site_promoted_twice_is_refused_by_the_spec_check_itself() {
    // Listing a connector twice makes each copy supply two forward halves of one loop.
    let spec = layout(3, &["1", "1"], Topology::Ring).to_spec().expect("spec");
    let errs = validate(&spec, &declared(&["1"]), Topology::Ring);
    assert!(!errs.is_empty(), "a duplicate promotion must not be accepted");
    assert!(errs.iter().any(|e| e.contains("twice") || e.contains("one partner")), "{errs:?}");
}

#[test]
fn every_problem_is_returned_at_once_rather_than_the_first() {
    // Two faults: an undeclared site and a broken ring. A panel that reports one at a
    // time turns a setup into a puzzle.
    let mut spec = layout(4, &["9"], Topology::Ring).to_spec().expect("spec");
    spec.joins.retain(|j| !(j.a.copy == 3 && j.b.copy == 0));
    let errs = validate(&spec, &declared(&["1"]), Topology::Ring);
    assert!(errs.len() >= 2, "{errs:?}");
    assert!(errs.iter().any(|e| e.contains("\"9\"")), "{errs:?}");
    assert!(errs.iter().any(|e| e.contains("3-0")), "{errs:?}");
}

#[test]
fn a_valid_setup_reports_no_problem() {
    let spec = layout(5, &["1", "2"], Topology::Ring).to_spec().expect("spec");
    assert!(validate(&spec, &declared(&["1", "2"]), Topology::Ring).is_empty());
}

#[test]
fn the_connector_line_says_whether_the_design_already_satisfies_it() {
    let internal = Connector { key: "1".into(), n_bp: 6, status: ConnectorStatus::Internal };
    assert!(internal.line().contains("satisfied internally"));
    let free = Connector {
        key: "2".into(),
        n_bp: 0,
        status: ConnectorStatus::Unpaired(UnpairedKlClass::External),
    };
    assert!(free.line().contains("unpaired"), "{}", free.line());
}

#[test]
fn a_strip_layout_round_trips_through_its_join_list() {
    let layout = Layout {
        copies: 8,
        promoted: vec!["1".into(), "8".into()],
        topology: Topology::Strip,
        ..Layout::default()
    };
    let spec = layout.to_spec().expect("a strip");
    assert_eq!(spec.joins.len(), 14, "two joins per step, seven steps");
    assert_eq!(infer(&spec), Some(layout));
    let declared = vec![
        Connector { key: "1".into(), n_bp: 7, status: ConnectorStatus::Internal },
        Connector { key: "8".into(), n_bp: 7, status: ConnectorStatus::Internal },
    ];
    assert!(
        validate(&spec, &declared, Topology::Strip).is_empty(),
        "{:?}",
        validate(&spec, &declared, Topology::Strip)
    );
}

#[test]
fn a_site_joined_the_other_way_round_is_inferred_and_regenerated() {
    // Sites 1 and 3 join copy k to k + 1; site 6, whose forward half sits on the other edge,
    // joins copy k + 1 to copy k. As a chain and as a ring, of two copies and of five.
    for copies in [2, 5] {
        for topology in [Topology::Chain, Topology::Ring] {
            let mut l = layout(copies, &["1", "3", "6"], topology);
            l.reversed.insert("6".into());
            let spec = l.to_spec().expect("a layout");
            let six: Vec<(usize, usize)> =
                shape(&spec).into_iter().filter(|j| j.1 == "6").map(|j| (j.0, j.2)).collect();
            // In canonical order, so found by content.
            assert!(six.contains(&(1, 0)), "{copies} {topology:?}: k + 1 -> k");
            if topology == Topology::Ring {
                assert!(six.contains(&(0, copies - 1)), "the wrap");
            }
            if copies == 2 && topology == Topology::Ring {
                // A two-copy ring joins each site both ways round, so the reversal names the same
                // joins: the inferred layout regenerates the spec, whichever it reads.
                let back = infer(&spec).expect("a layout");
                assert_eq!(back.to_spec(), Some(spec.clone()), "{copies} {topology:?}");
            } else {
                assert_eq!(infer(&spec), Some(l.clone()), "{copies} {topology:?}");
            }
        }
    }
    // A site joined both ways round is not one layout.
    let mut l = layout(4, &["6"], Topology::Chain);
    l.reversed.insert("6".into());
    let mut spec = l.to_spec().unwrap();
    spec.joins[1] = Join {
        a: JoinSite { copy: 1, site: "6".into() },
        b: JoinSite { copy: 2, site: "6".into() },
    };
    assert_eq!(infer(&spec), None);
}
