use super::*;

use crate::io::elastic_build::Configuration;

const N: usize = 20;

/// A flat 20-nucleotide fixture: a bar in the xy plane, one declared pseudoknot `"x"`
/// whose two halves sit at its two ends, and a second one `"y"` that no join touches.
fn fixture() -> CaseInputs {
    let mut rows = Vec::new();
    for i in 0..N {
        let t = i as f64;
        // Two rows of ten, so the cloud is flat in z and elongated in x.
        rows.push([t % 10.0, if i < 10 { 0.0 } else { 1.0 }, 0.05 * (i % 3) as f64]);
    }
    let com = Positions::from_rows(&rows);
    let conf = Configuration {
        com: com.clone(),
        a1: com.clone(),
        a3: com.clone(),
        box_size: [100.0, 100.0, 100.0],
        time: 0.0,
    };
    let x = KissingLoop::from_ranges("x", (0, 2), (17, 19), -10.0, 1.0);
    let y = KissingLoop::from_ranges("y", (4, 5), (12, 13), -5.0, 1.0);
    let mut pairs: Vec<(usize, usize)> = vec![(6, 11), (7, 10)];
    pairs.extend(x.pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))));
    pairs.extend(y.pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))));
    pairs.sort_unstable();
    CaseInputs {
        conf,
        pairs,
        pkf: pk::PseudoknotFile {
            kissing_loops: vec![x, y],
            incomplete: Vec::new(),
            structure: Some(".".repeat(N)),
            sequence: None,
        },
        strands: Strands::single(N),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
    }
}

fn ring(copies: usize) -> AssemblySpec {
    let joins = (0..copies)
        .map(|k| Join {
            a: JoinSite { copy: k, site: "x".into() },
            b: JoinSite { copy: (k + 1) % copies, site: "x".into() },
        })
        .collect();
    AssemblySpec { copies, joins, lattice: None, pivots: Vec::new(), per_copy: Vec::new() }
}

#[test]
fn one_copy_with_no_joins_is_the_identity() {
    let spec = AssemblySpec::default();
    assert!(spec.is_identity());
    let base = fixture();
    let (out, plan) =
        replicate(&base, &spec, PlacementOptions::default()).expect("the identity replicates");
    assert_eq!(out.conf.n(), N);
    assert_eq!(out.pairs, base.pairs);
    assert_eq!(out.pkf.kissing_loops, base.pkf.kissing_loops, "keys are not renamed");
    assert_eq!(plan.copies, 1);
    assert!(plan.joins.is_empty());
}

#[test]
fn a_ring_of_any_size_replicates_the_design_and_rewrites_only_the_joined_sites() {
    for copies in [2usize, 3, 5, 7] {
        let base = fixture();
        let (out, plan) = replicate(&base, &ring(copies), PlacementOptions::default())
            .expect("a ring of {copies}");
        assert_eq!(out.conf.n(), N * copies, "{copies} copies");
        assert_eq!(out.strands.len(), copies, "one molecule per copy");
        assert_eq!(out.strands.lengths(), vec![N; copies]);
        assert_eq!(plan.joins.len(), copies);
        assert!(plan.joins.iter().all(|j| j.inter_copy));
        assert_eq!(plan.placement.len(), copies, "every copy is placed exactly once");

        // The untouched loop is replicated once per copy, keeping its own key per copy.
        // The joined one is REPLACED: no copy keeps a plain `x#k` of its own, and each
        // copy gains one `x#k->x#k+1` instead. Tested by exact key rather than by
        // prefix, because a join key begins with the site key it was built from and a
        // prefix test cannot tell the replacement from the thing it replaced.
        let keys: Vec<&str> = out.pkf.kissing_loops.iter().map(|k| k.key.as_str()).collect();
        assert_eq!(keys.iter().filter(|k| k.starts_with("y#")).count(), copies);
        for k in 0..copies {
            assert!(
                !keys.contains(&format!("x#{k}").as_str()),
                "copy {k} still carries its own x, which a join claimed: {keys:?}"
            );
        }
        assert_eq!(keys.iter().filter(|k| k.contains("->")).count(), copies);

        // Every join pairs copy k's forward half with copy k+1's reverse half.
        for k in 0..copies {
            let want = ((k + 1) % copies) * N + 19;
            let kl = out
                .pkf
                .kissing_loops
                .iter()
                .find(|l| l.key == format!("x#{k}->x#{}", (k + 1) % copies))
                .expect("the join is on the loop list");
            assert!(
                kl.pairs.contains(&(k * N, want)) || kl.pairs.contains(&(want, k * N)),
                "copy {k}: {:?}",
                kl.pairs
            );
        }
    }
}

#[test]
fn the_joined_sites_intra_copy_pairs_are_gone_and_the_inter_copy_ones_are_present() {
    let base = fixture();
    let copies = 5;
    let (out, _) = replicate(&base, &ring(copies), PlacementOptions::default()).expect("a ring");
    let have: BTreeSet<(usize, usize)> = out.pairs.iter().copied().collect();
    for k in 0..copies {
        // `x`'s own declaration, 0-19 inside copy k, must not survive.
        assert!(!have.contains(&(k * N, k * N + 19)), "copy {k} still closes x internally");
        // Its replacement reaches the next copy.
        let j = ((k + 1) % copies) * N + 19;
        assert!(
            have.contains(&(j.min(k * N), j.max(k * N))),
            "copy {k} does not reach the next copy"
        );
        // `y` is untouched in every copy.
        assert!(have.contains(&(k * N + 4, k * N + 13)), "copy {k} lost y");
    }
}

#[test]
fn the_copies_are_not_placed_on_top_of_each_other() {
    let base = fixture();
    let (out, _) = replicate(&base, &ring(5), PlacementOptions::default()).expect("a ring");
    let pos = out.conf.pos_nm();
    let centroid = |k: usize| {
        let mut s = [0.0f64; 3];
        for i in k * N..(k + 1) * N {
            let p = pos.row(i);
            for c in 0..3 {
                s[c] += p[c] / N as f64;
            }
        }
        s
    };
    let c0 = centroid(0);
    for k in 1..5 {
        let d = crate::geom::norm(crate::geom::sub(centroid(k), c0));
        assert!(d > 0.5, "copy {k} sits {d:.4} nm from copy 0 — the placement is degenerate");
    }
    // A rigid placement cannot change a copy's own internal distances.
    let d0 = base.conf.pos_nm().dist(0, 19);
    for k in 0..5 {
        let dk = pos.dist(k * N, k * N + 19);
        assert!((dk - d0).abs() < 1e-9, "copy {k} was deformed: {dk} vs {d0}");
    }
}

#[test]
fn copy_zero_keeps_the_designs_own_coordinates() {
    let base = fixture();
    let (out, _) = replicate(&base, &ring(4), PlacementOptions::default()).expect("a ring");
    for i in 0..N {
        let (a, b) = (base.conf.com.row(i), out.conf.com.row(i));
        assert!(
            crate::geom::norm(crate::geom::sub(a, b)) < 1e-12,
            "copy 0 nucleotide {i} moved: {a:?} vs {b:?}"
        );
    }
}

#[test]
fn a_placed_join_sits_at_the_motif_separation_and_the_closing_one_is_only_measured() {
    // The construction's defining property: a join it USED holds its two halves at the
    // motif's own rung, and the one it did not use is left wherever the path put it.
    let base = fixture();
    let (_, plan) = replicate(&base, &ring(5), PlacementOptions::default()).expect("a ring");
    assert_eq!(plan.closure.len(), 1, "a five-ring closes on exactly one join");
    let c = &plan.closure[0];
    assert!(
        (plan.placed_rung_nm - c.target_rung_nm).abs() < 0.25,
        "the placed joins rest at {:.3} nm, not the motif's {:.3}",
        plan.placed_rung_nm,
        c.target_rung_nm
    );
    assert!(
        c.mean_rung_nm.is_finite() && c.rmsd_nm.is_finite() && c.turn_deg.is_finite(),
        "the closure residual must be a number: {c:?}"
    );
}

#[test]
fn placing_by_all_joins_seats_the_ring_closing_copy_by_both_of_its_joins() {
    // Without it the walk places each copy from ONE neighbour and the ring's last join is
    // only measured. With it the last copy is fitted to its joins with BOTH placed
    // neighbours at once, so every join places a copy and none is left to measure.
    let base = fixture();
    let old = replicate(&base, &ring(5), PlacementOptions::default()).expect("a ring").1;
    let all = PlacementOptions { place_all_joins: true, ..PlacementOptions::default() };
    let new = replicate(&base, &ring(5), all).expect("a ring").1;
    assert_eq!(old.closure.len(), 1, "the earlier rule measures the closing join");
    assert!(new.closure.is_empty(), "every join places a copy: {:?}", new.closure);
}

#[test]
fn only_an_ordered_single_ring_takes_the_ring_step() {
    assert!(ring(5).is_single_ring());
    assert!(ring(3).is_single_ring());
    // a chain, a tree and a lattice are not rings
    let chain = AssemblySpec {
        per_copy: Vec::new(),
        copies: 4,
        joins: ring(4).joins[..3].to_vec(),
        lattice: None,
        pivots: Vec::new(),
    };
    assert!(!chain.is_single_ring());
    let lat = crate::model::lattice::Lattice {
        rows: 4,
        length: 3,
        closed: true,
        seam: 0,
        up_site: "2".into(),
        down_site: "1".into(),
        face: crate::model::lattice::Face::Back,
        inflate: 1.2,
        template: crate::model::lattice::Template::Staged,
    };
    assert!(!AssemblySpec::from_lattice(lat).expect("a tube").is_single_ring());
    // a ring numbered out of order is not the ring the construction turns copy by copy
    let mut shuffled = ring(5);
    for j in &mut shuffled.joins {
        for s in [&mut j.a, &mut j.b] {
            s.copy = [0, 2, 4, 1, 3][s.copy];
        }
    }
    assert!(!shuffled.is_single_ring());
}

#[test]
fn a_join_graph_with_no_cycle_has_no_closure_to_report() {
    // A branch point with three joins, and no wrap-around. The placement must not
    // require a cycle, and must not invent a residual where there is nothing to close.
    let mut base = fixture();
    base.pkf.kissing_loops.push(KissingLoop::from_ranges("z", (8, 9), (14, 15), -5.0, 1.0));
    base.pairs.push((8, 15));
    base.pairs.push((9, 14));
    base.pairs.sort_unstable();
    let spec = AssemblySpec {
        copies: 4,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: "x".into() },
                b: JoinSite { copy: 1, site: "x".into() },
            },
            Join {
                a: JoinSite { copy: 0, site: "y".into() },
                b: JoinSite { copy: 2, site: "y".into() },
            },
            Join {
                a: JoinSite { copy: 0, site: "z".into() },
                b: JoinSite { copy: 3, site: "z".into() },
            },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (out, plan) = replicate(&base, &spec, PlacementOptions::default()).expect("a branch point");
    assert!(plan.closure.is_empty(), "an acyclic join list closes on nothing: {:?}", plan.closure);
    assert_eq!(plan.placement.len(), 4);
    assert!(plan.placement.iter().filter(|p| p.from == Some(0)).count() == 3, "copy 0 branches");
    // Three joins on one copy is three steps of the same walk, so every one is met.
    let pos = out.conf.pos_nm();
    for (k, site) in [(1usize, (0usize, 19usize)), (2, (4, 13)), (3, (8, 15))] {
        let d = pos.dist(site.0, k * N + site.1);
        assert!(d < 2.0, "join to copy {k} left its halves {d:.3} nm apart");
    }
}

/// Every order of `joins` this test reads: as given, reversed, each rotation, and the last
/// moved to the front (the closing join of a ring first, the order that moved the 3WJ squares'
/// starts).
fn orders(joins: &[Join]) -> Vec<Vec<Join>> {
    let mut out = vec![joins.to_vec()];
    out.push(joins.iter().rev().cloned().collect());
    for r in 1..joins.len() {
        let mut v = joins.to_vec();
        v.rotate_left(r);
        out.push(v);
    }
    let mut v = joins.to_vec();
    v.rotate_right(1);
    out.push(v);
    out
}

#[test]
fn the_walk_and_the_start_do_not_depend_on_the_order_the_joins_are_declared_in() {
    let base = fixture();
    // A four-copy ring, and a branch with a cycle through two sites: copy 0 to 1 and 2 on `x`,
    // copy 1 to 2 and 2 to 3 on `y`.
    let site = |copy: usize, s: &str| JoinSite { copy, site: s.into() };
    let branch = AssemblySpec {
        copies: 4,
        joins: vec![
            Join { a: site(0, "x"), b: site(1, "x") },
            Join { a: site(2, "x"), b: site(0, "x") },
            Join { a: site(1, "y"), b: site(2, "y") },
            Join { a: site(2, "y"), b: site(3, "y") },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    for spec in [ring(4), branch] {
        let (out0, plan0) = replicate(&base, &spec, PlacementOptions::default()).expect("builds");
        let walk0: Vec<(usize, Option<usize>)> =
            plan0.placement.iter().map(|p| (p.copy, p.from)).collect();
        // The lowest-numbered unplaced copy next, from its highest-numbered placed neighbour.
        let mut placed = vec![0usize];
        for &(copy, from) in &walk0[1..] {
            let reach = |k: usize| {
                spec.joins.iter().any(|j| {
                    (j.a.copy == k && placed.contains(&j.b.copy))
                        || (j.b.copy == k && placed.contains(&j.a.copy))
                })
            };
            let next = (0..spec.copies).find(|&k| !placed.contains(&k) && reach(k));
            assert_eq!(Some(copy), next, "{walk0:?}");
            let top = placed.iter().copied().filter(|&p| {
                spec.joins
                    .iter()
                    .any(|j| (j.a.copy, j.b.copy) == (p, copy) || (j.a.copy, j.b.copy) == (copy, p))
            });
            assert_eq!(from, top.max(), "{walk0:?}");
            placed.push(copy);
        }
        let bits0: Vec<u64> = out0.conf.pos_nm().as_slice().iter().map(|v| v.to_bits()).collect();
        for joins in orders(&spec.joins) {
            let permuted = AssemblySpec { joins: joins.clone(), ..spec.clone() };
            let (out, plan) =
                replicate(&base, &permuted, PlacementOptions::default()).expect("builds");
            let walk: Vec<(usize, Option<usize>)> =
                plan.placement.iter().map(|p| (p.copy, p.from)).collect();
            assert_eq!(walk, walk0, "declared {joins:?}");
            let bits: Vec<u64> = out.conf.pos_nm().as_slice().iter().map(|v| v.to_bits()).collect();
            assert!(bits == bits0, "the start moved with the declaration order {joins:?}");
            let keys = |p: &AssemblyPlan| p.joins.iter().map(|j| j.key.clone()).collect::<Vec<_>>();
            assert_eq!(keys(&plan), keys(&plan0), "the joins reach the model in one order");
            assert_eq!(out.pairs, out0.pairs);
        }
    }
}

#[test]
fn a_parsed_spec_carries_its_joins_in_canonical_order_and_refuses_by_the_declared_entry() {
    let text = r#"
copies = 3
[[join]]
a = { copy = 2, site = "x" }
b = { copy = 0, site = "x" }
[[join]]
a = { copy = 0, site = "x" }
b = { copy = 1, site = "x" }
[[join]]
a = { copy = 1, site = "x" }
b = { copy = 2, site = "x" }
"#;
    let spec = AssemblySpec::from_toml(&text.parse::<toml::Table>().unwrap()).expect("parses");
    let order: Vec<(usize, usize)> = spec.joins.iter().map(|j| (j.a.copy, j.b.copy)).collect();
    assert_eq!(order, vec![(0, 1), (1, 2), (2, 0)]);
    let mut again = spec.clone();
    again.sort_joins();
    assert_eq!(again, spec, "idempotent");
    // A refusal still names the entry as written.
    let bad =
        text.replace("copy = 1, site = \"x\" }\n[[join]]", "copy = 7, site = \"x\" }\n[[join]]");
    assert_ne!(bad, text);
    let e = AssemblySpec::from_toml(&bad.parse::<toml::Table>().unwrap()).expect_err("refused");
    assert!(e.to_string().contains("assembly.join[1]"), "{e}");
}

#[test]
fn a_reciprocal_pair_places_one_copy_from_both_of_its_joins() {
    // Both joins between the same two copies enter one fit, so the step is the least
    // squares over everything the two copies are told about each other rather than the
    // first join with the second left over. A pair that disagrees shows it as the fit
    // residual, which is the number the report reads.
    let base = fixture();
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: "x".into() },
                b: JoinSite { copy: 1, site: "x".into() },
            },
            Join {
                a: JoinSite { copy: 1, site: "y".into() },
                b: JoinSite { copy: 0, site: "y".into() },
            },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (_, plan) = replicate(&base, &spec, PlacementOptions::default()).expect("a dimer");
    let step = plan.placement.iter().find(|p| p.copy == 1).expect("copy 1 is placed");
    assert_eq!(step.from, Some(0));
    assert_eq!(step.joins.len(), 2, "both joins enter the fit: {:?}", step.joins);
    assert!(plan.closure.is_empty(), "both joins were used: {:?}", plan.closure);
    assert!(step.fit_nm > 0.0, "two joins that disagree must show a fit residual");
}

#[test]
fn a_copy_reached_by_three_joins_is_placed_by_the_same_step_as_one_reached_by_one() {
    // Valence-indifference, asserted rather than assumed: the walk does not care how
    // many joins land on a copy, so a branch point is not a special case.
    let mut base = fixture();
    base.pkf.kissing_loops.push(KissingLoop::from_ranges("z", (8, 9), (14, 15), -5.0, 1.0));
    base.pairs.push((8, 15));
    base.pairs.push((9, 14));
    base.pairs.sort_unstable();
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: "x".into() },
                b: JoinSite { copy: 1, site: "x".into() },
            },
            Join {
                a: JoinSite { copy: 0, site: "y".into() },
                b: JoinSite { copy: 1, site: "y".into() },
            },
            Join {
                a: JoinSite { copy: 0, site: "z".into() },
                b: JoinSite { copy: 1, site: "z".into() },
            },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (_, plan) =
        replicate(&base, &spec, PlacementOptions::default()).expect("three joins onto one copy");
    let step = plan.placement.iter().find(|p| p.copy == 1).expect("copy 1 is placed");
    assert_eq!(step.from, Some(0));
    assert!(step.joins.len() > 1, "more than one join reaches the step: {:?}", step.joins);
    // Every join is accounted for: admitted to the fit, or measured because admitting
    // it would have carried the fit past the motif's own pair separation. None is
    // dropped, and the walk needed no rule about how many joins a copy may carry.
    assert_eq!(step.joins.len() + plan.closure.len(), 3);
    assert!(step.fit_nm < plan.closure.first().map_or(f64::MAX, |c| c.target_rung_nm));
}

#[test]
fn a_copy_no_join_reaches_is_offset_clear_rather_than_stacked() {
    let base = fixture();
    let spec = AssemblySpec {
        copies: 3,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "x".into() },
            b: JoinSite { copy: 1, site: "x".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (out, plan) =
        replicate(&base, &spec, PlacementOptions::default()).expect("a disconnected spec");
    let orphan = plan.placement.iter().find(|p| p.copy == 2).expect("copy 2 is placed");
    assert_eq!(orphan.from, None);
    let pos = out.conf.pos_nm();
    assert!(pos.dist(0, 2 * N) > 1.0, "copy 2 is stacked on copy 0");
    assert!(
        plan.notices.iter().any(|n| n.contains("no join")),
        "the offset must be declared: {:?}",
        plan.notices
    );
}

#[test]
fn the_contradictory_specs_are_refused_at_load() {
    let bad = [
        ("copies = 0", "copies = 0\n"),
        ("no joins with several copies", "copies = 3\n"),
        (
            "a copy the run does not have",
            "copies = 2\n[[join]]\na = { copy = 0, site = \"x\" }\nb = { copy = 5, site = \"x\" }\n",
        ),
        (
            "a site joined to itself",
            "copies = 2\n[[join]]\na = { copy = 0, site = \"x\" }\nb = { copy = 0, site = \"x\" }\n",
        ),
        (
            "two joins on one forward half",
            "copies = 3\n[[join]]\na = { copy = 0, site = \"x\" }\nb = { copy = 1, site = \"x\" }\n\
             [[join]]\na = { copy = 0, site = \"x\" }\nb = { copy = 2, site = \"x\" }\n",
        ),
        ("an unknown key", "copies = 2\nring = true\n"),
        ("no copies", "[[join]]\na = { copy = 0, site = \"x\" }\nb = { copy = 0, site = \"y\" }\n"),
    ];
    for (why, text) in bad {
        let t: toml::Table = text.parse().expect("the fixture is valid TOML");
        assert!(AssemblySpec::from_toml(&t).is_err(), "{why} was accepted");
    }
}

#[test]
fn a_spec_round_trips_through_toml() {
    let spec = ring(4);
    let back = AssemblySpec::from_toml(&spec.to_toml_table()).expect("the rendering reloads");
    assert_eq!(back, spec);
}

#[test]
fn a_join_naming_a_pseudoknot_the_design_does_not_declare_is_refused() {
    let base = fixture();
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "x".into() },
            b: JoinSite { copy: 1, site: "nowhere".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let e = replicate(&base, &spec, PlacementOptions::default())
        .expect_err("an unknown site must not build");
    assert!(format!("{e}").contains("nowhere"), "{e}");
}

#[test]
fn a_joined_site_is_cleared_from_the_dot_bracket_because_the_format_cannot_name_it() {
    let mut base = fixture();
    base.pkf.structure = Some("[[[..............]]]".into());
    let (out, _) = replicate(&base, &ring(2), PlacementOptions::default()).expect("a ring");
    let s = out.pkf.structure.expect("a replicated structure");
    assert_eq!(s.matches('&').count(), 1, "one separator per boundary: {s}");
    assert!(!s.contains('['), "the joined site's brackets must go: {s}");
    assert_eq!(s.chars().filter(|&c| c != '&').count(), 2 * N);
}

#[test]
fn a_two_copy_dimer_is_two_molecules_with_both_sites_joined() {
    let base = fixture();
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: "x".into() },
                b: JoinSite { copy: 1, site: "x".into() },
            },
            Join {
                a: JoinSite { copy: 1, site: "y".into() },
                b: JoinSite { copy: 0, site: "y".into() },
            },
        ],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (out, plan) = replicate(&base, &spec, PlacementOptions::default()).expect("a dimer");
    assert_eq!(plan.joins.len(), 2);
    assert!(plan.joins.iter().all(|j| j.inter_copy));
    assert_eq!(out.strands.len(), 2);
}

#[test]
fn every_copy_is_cut_from_the_drawn_tile() {
    let base = fixture();
    let (out, plan) = replicate(&base, &ring(4), PlacementOptions::default()).expect("a ring");
    assert_eq!(plan.reference, "drawn tile");
    // Copy 0 is the drawn tile itself, untransformed.
    for i in 0..N {
        let d = crate::geom::norm(sub(out.conf.pos_nm().row(i), base.conf.pos_nm().row(i)));
        assert!(d < 1e-9, "copy 0 nucleotide {i} is {d:e} nm off the drawn tile");
    }
    assert!(plan
        .notices
        .iter()
        .any(|n| n.contains("cut from the drawn tile, no copy relaxed first")));
}

#[test]
fn a_clasp_named_for_its_other_isomer_must_be_a_loop_the_design_declares() {
    let base = fixture();
    let popts = PlacementOptions { isomer_other: "z", ..PlacementOptions::default() };
    let e = replicate(&base, &ring(3), popts).expect_err("loop z is not declared").to_string();
    assert!(e.contains("clasp_isomer_other") && e.contains("\"z\""), "{e}");
}

/// A tile whose only connectors are half-declared palindromic loops: three identical
/// self-complementary arms, nothing declared as a partner. This is the shape that could
/// not be assembled at all before palindromic sites existed.
fn palindromic_tile() -> CaseInputs {
    // AUCGCGAAA: core UCGCGA with ONE flank 5' and TWO 3' - the inverted kissing loop.
    palindromic_tile_arm("AUCGCGAAA")
}

/// The same tile with a caller-chosen 9-nucleotide arm, so the flank arrangement that
/// selects the join register can be varied without changing anything else.
fn palindromic_tile_arm(arm: &str) -> CaseInputs {
    assert_eq!(arm.len(), 9, "the fixture's arms are 9-mers");
    // 30 nucleotides: three 9-mers at 0, 10, 20 with a spacer between.
    const M: usize = 30;
    let rows: Vec<[f64; 3]> =
        (0..M).map(|i| [(i % 10) as f64 * 0.5, (i / 10) as f64, 0.0]).collect();
    let com = Positions::from_rows(&rows);
    let conf = Configuration {
        com: com.clone(),
        a1: com.clone(),
        a3: com.clone(),
        box_size: [100.0, 100.0, 100.0],
        time: 0.0,
    };
    let mut pkf = pk::PseudoknotFile {
        // Each arm is AUCGCGAAA, whose core UCGCGA is a 6 bp palindrome.
        sequence: Some(format!("{arm}A{arm}A{arm}")),
        structure: Some(".".repeat(M)),
        ..Default::default()
    };
    for (n, key) in ["p1", "p2", "p3"].iter().enumerate() {
        let a = n * 10;
        pkf.incomplete.push((
            (*key).to_string(),
            pk::RawPkEntry { ind_fwd: vec![(a, a + 8)], e: Some(-10.9), ..Default::default() },
        ));
    }
    CaseInputs {
        conf,
        pairs: Vec::new(),
        pkf,
        strands: Strands::single(M),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
    }
}

#[test]
fn a_join_on_a_palindromic_half_declaration_is_refused_without_the_flag() {
    // The refusal is the pre-existing behaviour, and it is what made a set of identical
    // connectors unassemblable: there is no reverse half to pair.
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "p1".into() },
            b: JoinSite { copy: 1, site: "p1".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let popts = PlacementOptions {
        expand: false,
        palindromic_sites: false,
        join_duplex: true,
        place_all_joins: false,
        lattice_template: None,
        isomer_other: "",
        ..PlacementOptions::default()
    };
    let err = replicate(&palindromic_tile(), &spec, popts).expect_err("must refuse");
    let msg = format!("{err}");
    assert!(msg.contains("does not declare"), "unexpected refusal: {msg}");
}

#[test]
fn an_inverted_palindromic_cap_takes_the_duplex_register_by_default() {
    // Flanks 1/2: the shorter flank is 5'. An inverted cap does not stack coaxially, so it
    // takes linker + ideal duplex + linker without the override flag. Choosing by length
    // alone gave it the coaxial deposit motif.
    let (inputs, plan) = replicate(&palindromic_tile(), &self_join_p1(), register_opts(false))
        .expect("a palindromic join");
    assert!(
        plan.motif_sources.iter().any(|s| s.starts_with("ideal duplex")),
        "expected the duplex register for an inverted cap, got {:?}",
        plan.motif_sources
    );
    // Its stems do not stack, so the coaxial weld and flank cages must skip it, and so must
    // the KL coaxial term, which reads the plan's list.
    assert_eq!(inputs.unstacked_loops, vec!["p1#0->p1#1".to_string()]);
    assert_eq!(plan.unstacked_loops, inputs.unstacked_loops);
}

#[test]
fn a_coaxial_palindromic_cap_takes_the_library_entry_by_default() {
    // AAUCGCGAA: the same six-pair core with the LONGER flank 5' (2/1), the arrangement of
    // a coaxial 5'-AA-core-A-3' loop. That keeps the library motif for its length.
    let (inputs, plan) =
        replicate(&palindromic_tile_arm("AAUCGCGAA"), &self_join_p1(), register_opts(false))
            .expect("a palindromic join");
    assert!(
        !plan.motif_sources.iter().any(|s| s.starts_with("ideal duplex")),
        "expected the library register for a coaxial cap, got {:?}",
        plan.motif_sources
    );
    assert!(inputs.unstacked_loops.is_empty(), "a coaxial cap keeps its weld");
    assert!(plan.unstacked_loops.is_empty(), "and its KL coaxial record");
}

#[test]
fn the_duplex_override_forces_the_straight_register_on_a_coaxial_cap() {
    let (_, plan) =
        replicate(&palindromic_tile_arm("AAUCGCGAA"), &self_join_p1(), register_opts(true))
            .expect("a palindromic join");
    assert!(
        plan.motif_sources.iter().any(|s| s.starts_with("ideal duplex")),
        "expected the forced duplex register, got {:?}",
        plan.motif_sources
    );
}

fn self_join_p1() -> AssemblySpec {
    AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "p1".into() },
            b: JoinSite { copy: 1, site: "p1".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    }
}

fn register_opts(join_duplex: bool) -> PlacementOptions<'static> {
    PlacementOptions {
        expand: false,
        palindromic_sites: true,
        join_duplex,
        place_all_joins: false,
        lattice_template: None,
        isomer_other: "",
        ..PlacementOptions::default()
    }
}

#[test]
fn a_palindromic_site_pairs_its_core_only_and_gets_a_duplex_register() {
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "p1".into() },
            b: JoinSite { copy: 1, site: "p1".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let popts = PlacementOptions {
        expand: false,
        palindromic_sites: true,
        join_duplex: true,
        place_all_joins: false,
        lattice_template: None,
        isomer_other: "",
        ..PlacementOptions::default()
    };
    let (_, plan) = replicate(&palindromic_tile(), &spec, popts).expect("a palindromic join");
    let j = plan.joins.iter().find(|j| j.key.starts_with("p1#0")).expect("the join");
    // SIX pairs, not nine: the flanking A and AA are linkers, not duplex.
    assert_eq!(j.n_bp, 6, "the pairing is the palindromic core, not the whole loop");
    assert!(j.inter_copy, "the partner is on the other copy");
    // And the register must NOT be a deposit kissing loop: these arms have swapped flanks,
    // so a motif's inter-stem angle would fix a splay they do not have.
    assert!(
        plan.motif_sources.iter().any(|s| s.starts_with("ideal duplex")),
        "expected an ideal-duplex register, got {:?}",
        plan.motif_sources
    );
    assert!(
        !plan.motif_sources.iter().any(|s| s.contains("motif")),
        "a palindromic join must not borrow a KL motif: {:?}",
        plan.motif_sources
    );
}

#[test]
fn a_branch_point_may_carry_a_join_on_every_arm() {
    // Valence three: one parent with a child on each of its three palindromic arms. A
    // dendrimer is this shape repeated, so a placement that assumed one join in and one
    // out per copy could not express it.
    let spec = AssemblySpec {
        per_copy: Vec::new(),
        copies: 4,
        joins: (0..3)
            .map(|i| Join {
                a: JoinSite { copy: 0, site: format!("p{}", i + 1) },
                b: JoinSite { copy: i + 1, site: "p1".into() },
            })
            .collect(),
        lattice: None,
        pivots: Vec::new(),
    };
    let popts = PlacementOptions {
        expand: false,
        palindromic_sites: true,
        join_duplex: true,
        place_all_joins: false,
        lattice_template: None,
        isomer_other: "",
        ..PlacementOptions::default()
    };
    let (out, plan) = replicate(&palindromic_tile(), &spec, popts).expect("a branch point");
    assert_eq!(plan.joins.len(), 3, "three joins on one copy");
    assert_eq!(out.conf.n(), 4 * 30, "four copies of the tile");
    assert!(plan.joins.iter().all(|j| j.inter_copy && j.n_bp == 6));
}

#[test]
fn a_join_through_a_loop_whose_halves_share_one_stem_starts_as_fitted_and_says_why() {
    // The fixture's loops are pair blocks inside one duplex: both halves sit under the same
    // enclosing stem, so there are no two arms to turn and the swung start declines.
    let f = rnatwine_fixture::two_loops("swing-declines", rnatwine_fixture::Declare::Both);
    let base = CaseInputs::read(&f.dat, &f.forces, &f.txt).expect("fixture reads");
    let key = base.pkf.kissing_loops[0].key.clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (_, plan) = replicate(&base, &spec, PlacementOptions::default()).expect("a dimer");
    assert!(
        plan.notices.iter().any(|n| n.contains("no two separate hairpin arms")),
        "{:#?}",
        plan.notices
    );
    // The copies start as fitted, on top of each other, so the only start placed is the
    // clearance moving copy 1 out of copy 0, never a swung one.
    assert!(
        plan.start_nm.is_none()
            || plan.start_lines.iter().any(|n| n.starts_with("start clearance:")),
        "no swung start without arms: {:#?}",
        plan.start_lines
    );
}

#[test]
fn an_assembly_pivot_table_round_trips_and_bad_ones_are_refused() {
    let text = r#"
copies = 2
[[join]]
a = { copy = 0, site = "5" }
b = { copy = 1, site = "5" }
[[pivot]]
steps = [566, 474, 542, 505]
[[pivot]]
steps = [157, 181, 211, 240]
turn = -1
"#;
    let t: toml::Table = toml::from_str(text).expect("toml");
    let spec = AssemblySpec::from_toml(&t).expect("parses");
    assert_eq!(spec.pivots.len(), 2);
    assert_eq!(spec.pivots[0].steps, [474, 505, 542, 566], "steps are sorted");
    assert_eq!((spec.pivots[0].turn, spec.pivots[1].turn), (1, -1));
    assert_eq!(AssemblySpec::from_toml(&spec.to_toml_table()).expect("reloads"), spec);
    for bad in [
        "steps = [1, 2, 3]",
        "steps = [1, 2, 3, 3]",
        "steps = [1, 2, 3, 4]\nturn = 2",
        "steps = [1, 2, 3, 4]\nside = 1",
    ] {
        let t: toml::Table =
            toml::from_str(&format!("copies = 1\n[[pivot]]\n{bad}\n")).expect("toml");
        assert!(AssemblySpec::from_toml(&t).is_err(), "{bad}");
    }
}

fn joins(pairs: &[(usize, &str, usize, &str)]) -> Vec<Join> {
    pairs
        .iter()
        .map(|&(ca, sa, cb, sb)| Join {
            a: JoinSite { copy: ca, site: sa.into() },
            b: JoinSite { copy: cb, site: sb.into() },
        })
        .collect()
}

#[test]
fn only_a_dimer_joined_to_itself_through_one_loop_both_ways_is_placed_facing() {
    let spec = |copies, j| AssemblySpec {
        copies,
        joins: j,
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    assert_eq!(facing_site(&spec(2, joins(&[(0, "p", 1, "p"), (1, "p", 0, "p")]))), Some("p"));
    assert_eq!(facing_site(&spec(2, joins(&[(0, "p", 1, "p")]))), None, "one way only");
    assert_eq!(facing_site(&spec(2, joins(&[(0, "p", 1, "q"), (1, "q", 0, "p")]))), None);
    assert_eq!(facing_site(&spec(2, joins(&[(0, "p", 1, "p"), (0, "p", 1, "p")]))), None);
    assert_eq!(facing_site(&spec(3, joins(&[(0, "p", 1, "p"), (1, "p", 0, "p")]))), None);
}

/// A tile in the xy plane: two straight hairpin arms rising along `+y` from stem bases at
/// `x = 0` and `x = 3`, each with its loop half in its top four sites, over a body below them.
fn facing_tile() -> (Positions, (usize, usize), (usize, usize), [crate::model::arm_swing::Arm; 2]) {
    let mut rows = Vec::new();
    for x0 in [0.0, 3.0] {
        rows.extend((0..10).map(|k| [x0, 0.25 * k as f64, 0.0]));
    }
    rows.extend((0..20).map(|k| [0.2 * k as f64 - 0.5, -3.0, 0.3 * (k % 3) as f64]));
    let arm = |lo: usize, x0: f64| crate::model::arm_swing::Arm {
        idx: lo..=lo + 9,
        pivot: [x0, 0.0, 0.0],
        axis: [0.0, 1.0, 0.0],
    };
    (Positions::from_rows(&rows), (6, 9), (16, 19), [arm(0, 0.0), arm(10, 3.0)])
}

#[test]
fn a_facing_dimer_seats_each_half_the_offset_from_the_other_copys_complementary_half() {
    let (pos, fwd, rev, [fa, ra]) = facing_tile();
    let c = |p: &Positions, r: (usize, usize)| {
        crate::linalg::mean(&(r.0..=r.1).map(|i| p.row(i)).collect::<Vec<_>>())
    };
    for d in FACING_OFFSETS_NM {
        let (t, turns, pose) =
            facing_geometry(&pos, fwd, rev, fa.clone(), ra.clone(), d).expect("two arms");
        assert_eq!(turns.len(), 2);
        assert!(turns.iter().all(|x| x.deg == FACING_SWING_DEG));
        // The turns move the halves apart, along the line joining them.
        let before = norm(sub(c(&pos, rev), c(&pos, fwd)));
        let after = norm(sub(c(&t, rev), c(&t, fwd)));
        assert!(after > before + 1.0, "{before} -> {after}");
        // Copy 1's forward half faces copy 0's reverse half, and the other way round.
        let f1 = apply(pose, c(&t, fwd));
        let r1 = apply(pose, c(&t, rev));
        assert!((norm(sub(f1, c(&t, rev))) - d).abs() < 1e-9, "{d}");
        assert!((norm(sub(r1, c(&t, fwd))) - d).abs() < 1e-9, "{d}");
        // And copy 1 sits out past the loop, away from copy 0's body (along +y here).
        let body1 = apply(pose, c(&t, (20, 39)));
        assert!(body1[1] > c(&t, fwd)[1] + d, "{body1:?}");
    }
}

#[test]
fn every_join_of_a_ring_keeps_its_declared_a_half_as_the_forward_column() {
    // The closing join's `b` copy holds the lower index; the motif's first half must still
    // lie on the `a` copy's forward range, as it does on every other join of the ring.
    let base = fixture();
    let copies = 3;
    let (out, _) = replicate(&base, &ring(copies), PlacementOptions::default()).expect("a ring");
    for k in 0..copies {
        let next = (k + 1) % copies;
        let kl = out
            .pkf
            .kissing_loops
            .iter()
            .find(|l| l.key == format!("x#{k}->x#{next}"))
            .expect("the join is on the loop list");
        assert_eq!(kl.fwd_range, (k * N, k * N + 2), "join {k}: the a half leads");
        assert_eq!(kl.pairs[0], (k * N, next * N + 19), "join {k}: {:?}", kl.pairs);
    }
}

#[test]
fn only_copies_joined_alike_all_round_are_a_ring() {
    use crate::model::assembly::not_a_ring;
    let j = |a: usize, b: usize, s: &str| {
        (JoinSite { copy: a, site: s.into() }, JoinSite { copy: b, site: s.into() })
    };
    fn ends(v: &[(JoinSite, JoinSite)]) -> Vec<(&JoinSite, &JoinSite)> {
        v.iter().map(|(a, b)| (a, b)).collect()
    }
    let ring3 = [j(0, 1, "x"), j(1, 2, "x"), j(2, 0, "x")];
    assert_eq!(not_a_ring(3, false, ends(&ring3)), None, "a closed ring of three");
    let facing = [j(0, 1, "1"), j(1, 0, "1")];
    assert_eq!(not_a_ring(2, false, ends(&facing)), None, "a dimer joined both ways");
    let chain = [j(0, 1, "x"), j(1, 2, "x")];
    let why = not_a_ring(3, false, ends(&chain)).expect("an open chain is not a ring");
    assert!(why.contains("copy 1 loop \"x\" to copy 2"), "names the join with no image: {why}");
    assert!(not_a_ring(2, false, ends(&facing[..1])).is_some(), "a dimer joined one way only");
    assert!(not_a_ring(3, true, ends(&ring3)).is_some(), "a lattice");
    assert!(not_a_ring(1, false, std::iter::empty()).is_some(), "one copy");
}

#[test]
fn a_belt_turns_copy_0_about_the_join_screw_axis_with_no_rise() {
    use crate::solve::symmetry::rodrigues;
    // A lopsided copy, and a join motion that turns 142 deg about a tilted axis through
    // (1, -2, 0.5) and rises -4 nm along it: the walk's copy 1.
    let pos = Positions::from_rows(&[
        [3.0, 0.0, 0.0],
        [4.0, 1.0, 0.5],
        [5.0, -0.5, 1.0],
        [3.5, 2.0, -1.0],
    ]);
    let u = crate::linalg::normalized([0.3, 0.8, 0.52], 1e-12).expect("axis");
    let c = [1.0, -2.0, 0.5];
    let rj = rodrigues(u, 142_f64.to_radians());
    let tj = add(sub(c, mat_vec(&rj, c)), scale(u, -4.0));
    let id = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let poses = vec![(id, [0.0; 3]), (rj, tj)];
    let centroid =
        |pose: (Mat3, Vec3)| apply(pose, crate::linalg::mean(&pos.rows().collect::<Vec<_>>()));
    let radius_of = |p: Vec3| {
        let v = sub(p, c);
        norm(sub(v, scale(u, dot(v, u))))
    };
    for want in [BeltRadius::Fit, BeltRadius::Set(7.5), BeltRadius::Chord] {
        let (belt, info) = belt_poses(&pos, &poses, 3, want).expect("a belt");
        assert!((info.join_turn_deg - 142.0).abs() < 1e-9, "turn {}", info.join_turn_deg);
        assert!((info.join_rise_nm + 4.0).abs() < 1e-9, "rise {}", info.join_rise_nm);
        assert_eq!(info.radius, want);
        let r = match want {
            BeltRadius::Fit => info.natural_radius_nm,
            BeltRadius::Set(r) => r,
            BeltRadius::Chord => info.chord_radius_nm,
        };
        assert!((info.radius_nm - r).abs() < 1e-12);
        let step = rodrigues(u, 120_f64.to_radians());
        for k in 0..3 {
            let g = centroid(belt[k]);
            assert!((radius_of(g) - r).abs() < 1e-9, "copy {k} at {} nm, want {r}", radius_of(g));
            // copy k + 1 is copy k turned 120 deg about the axis: no rise, same orientation
            let next = belt[(k + 1) % 3];
            let want_r = matmul(&step, &belt[k].0);
            for (a, b) in next.0.iter().flatten().zip(want_r.iter().flatten()) {
                assert!((a - b).abs() < 1e-9, "copy {k}: orientation not the turned one");
            }
            let g_next = centroid(next);
            let want_g = add(mat_vec(&step, sub(g, c)), c);
            assert!(norm(sub(g_next, want_g)) < 1e-9, "copy {k}: centroid not the turned one");
        }
        // copy 0 keeps the walk's orientation; only its distance from the axis changes
        for (a, b) in belt[0].0.iter().flatten().zip(id.iter().flatten()) {
            assert!((a - b).abs() < 1e-12);
        }
    }
    assert!(
        belt_poses(&pos, &poses, 2, BeltRadius::Fit).is_none(),
        "a dimer is placed facing, not on a belt"
    );
}

#[test]
fn the_chord_radius_keeps_the_fit_copy_to_copy_distance_at_every_size() {
    // r_n = r_fit sin(turn / 2) / sin(pi / n): a fit turning 85.6 deg at 10.22 nm puts six
    // copies 13.888 nm out.
    assert!((chord_radius_nm(10.22, 85.6, 6) - 13.8876).abs() < 1e-3);
    for (r_fit, turn) in [(10.22, 85.6), (4.02, 142.0), (7.0, 60.0), (3.0, 179.0)] {
        // The fit's chord across the axis: copy 0 to copy 1 at the fit's radius and turn.
        let fit_chord = 2.0 * r_fit * (0.5 * f64::to_radians(turn)).sin();
        for n in 3..=12 {
            let r = chord_radius_nm(r_fit, turn, n);
            let belt_chord = 2.0 * r * (std::f64::consts::PI / n as f64).sin();
            assert!((belt_chord - fit_chord).abs() < 1e-9, "n {n}: {belt_chord} vs {fit_chord}");
        }
        // At the size the fit's own turn closes (360 / turn copies) the two radii agree.
        let n_nat = 360.0 / turn;
        if (n_nat - n_nat.round()).abs() < 1e-9 && n_nat >= 3.0 {
            let n = n_nat.round() as usize;
            assert!((chord_radius_nm(r_fit, turn, n) - r_fit).abs() < 1e-9);
        }
    }
    // Six copies of a 60-degree fit: the chord radius IS the fit's.
    assert!((chord_radius_nm(7.0, 60.0, 6) - 7.0).abs() < 1e-12);
}

#[test]
fn a_chord_radius_within_one_percent_of_the_fit_is_the_fit() {
    assert_eq!(BELT_CHORD_SKIP_FRAC, 0.01);
    assert!(chord_is_fit(10.0, 10.0));
    assert!(chord_is_fit(10.0, 10.099));
    assert!(chord_is_fit(10.0, 9.901));
    assert!(!chord_is_fit(10.0, 10.101));
    assert!(!chord_is_fit(10.0, 9.899));
    // A fit turning 89.5 deg: four copies sit 0.44 % inside the fit's radius, so that start is
    // the fit's. One turning 85.6 deg: four copies 3.9 % inside, five 15.6 % outside.
    let r4 = chord_radius_nm(10.22, 89.5, 4);
    assert!(chord_is_fit(10.22, r4), "n = 4: {r4}");
    assert!(!chord_is_fit(10.22, chord_radius_nm(10.22, 85.6, 4)));
    assert!(!chord_is_fit(10.22, chord_radius_nm(10.22, 85.6, 5)));
}

#[test]
fn a_chord_belt_keeps_the_walk_chord_between_neighbouring_copies() {
    use crate::solve::symmetry::rodrigues;
    // A join turning 85.6 deg about z through the origin with no rise, copy 0 at 10 nm.
    let pos = Positions::from_rows(&[[10.0, 0.0, 0.0], [10.0, 0.2, 0.1], [10.0, -0.2, -0.1]]);
    let u = [0.0, 0.0, 1.0];
    let rj = rodrigues(u, 85.6_f64.to_radians());
    let id = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let poses = vec![(id, [0.0; 3]), (rj, [0.0; 3])];
    let centroid =
        |pose: (Mat3, Vec3)| apply(pose, crate::linalg::mean(&pos.rows().collect::<Vec<_>>()));
    let walk = norm(sub(centroid(poses[1]), centroid(poses[0])));
    for n in [3, 5, 6, 8] {
        let (fit, f) = belt_poses(&pos, &poses, n, BeltRadius::Fit).expect("a belt");
        let (chord, c) = belt_poses(&pos, &poses, n, BeltRadius::Chord).expect("a belt");
        assert!((f.natural_radius_nm - 10.0).abs() < 1e-9);
        assert!((c.chord_radius_nm - chord_radius_nm(10.0, 85.6, n)).abs() < 1e-9);
        let d = |b: &[(Mat3, Vec3)]| norm(sub(centroid(b[1]), centroid(b[0])));
        assert!((d(&chord) - walk).abs() < 1e-9, "n {n}: chord belt {} vs walk {walk}", d(&chord));
        // At the fit's radius the neighbours sit 2 r sin(pi / n) apart instead.
        let want = 20.0 * (std::f64::consts::PI / n as f64).sin();
        assert!((d(&fit) - want).abs() < 1e-9);
    }
}

/// The palindromic fixture with placeholder arms that pair with nothing, each site declared
/// over `len` nucleotides from the arm's second: the shape of a connector site named on import.
fn placeholder_sites(lens: [usize; 3]) -> CaseInputs {
    let mut t = palindromic_tile_arm("AAAAAAAAA");
    for ((_, raw), (n, len)) in t.pkf.incomplete.iter_mut().zip(lens.iter().enumerate()) {
        let a = n * 10 + 1;
        raw.ind_fwd = vec![(a, a + len - 1)];
    }
    t
}

fn join_p1_p2() -> AssemblySpec {
    AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "p1".into() },
            b: JoinSite { copy: 1, site: "p2".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    }
}

#[test]
fn a_join_on_sites_whose_sequence_names_no_partner_pairs_the_declared_ranges() {
    let (inputs, plan) =
        replicate(&placeholder_sites([7, 7, 7]), &join_p1_p2(), register_opts(false))
            .expect("the join list names the partner");
    let j = &plan.joins[0];
    assert_eq!((j.key.as_str(), j.n_bp), ("p1#0->p2#1", 7));
    let kl = inputs.pkf.kissing_loops.iter().find(|k| k.key == j.key).expect("the join's loop");
    // p1's range 1-7 on copy 0 against p2's 11-17 on copy 1 (30 nt per copy), antiparallel.
    assert_eq!(kl.pairs.first(), Some(&(1, 30 + 17)));
    assert_eq!(kl.pairs.last(), Some(&(7, 30 + 11)));
    assert!(plan.notices.iter().any(|n| n.contains("\"p1\"") && n.contains("names no partner")));
}

#[test]
fn a_join_on_sites_of_different_lengths_is_refused() {
    let r = replicate(&placeholder_sites([7, 6, 7]), &join_p1_p2(), register_opts(false));
    assert!(r.is_err(), "a 7-nt half cannot pair a 6-nt half");
}

#[test]
fn a_strip_alternates_its_sites_and_joins_each_step_both_ways() {
    let sites = ["1".to_string(), "8".to_string()];
    let j = strip_joins(4, &sites, &BTreeMap::new());
    let flat: Vec<(usize, &str, usize, &str)> =
        j.iter().map(|j| (j.a.copy, j.a.site.as_str(), j.b.copy, j.b.site.as_str())).collect();
    assert_eq!(
        flat,
        [
            (0, "1", 1, "1"),
            (1, "1", 0, "1"),
            (1, "8", 2, "8"),
            (2, "8", 1, "8"),
            (2, "1", 3, "1"),
            (3, "1", 2, "1")
        ]
    );
    let spec = AssemblySpec {
        copies: 4,
        joins: j,
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    assert!(spec.check().is_ok(), "no half is used twice");
    // the config shorthand writes the same joins, in the canonical order a parsed spec carries
    let mut spec = spec;
    spec.sort_joins();
    let t: toml::Table = "copies = 4\n[strip]\nsites = [\"1\", \"8\"]\n".parse().unwrap();
    assert_eq!(AssemblySpec::from_toml(&t).unwrap(), spec);
    let one: toml::Table = "copies = 4\n[strip]\nsites = [\"1\"]\n".parse().unwrap();
    assert!(AssemblySpec::from_toml(&one).is_err(), "a strip alternates two or more sites");
}

#[test]
fn copies_placed_through_each_other_are_counted_at_the_start() {
    // two 20-nt copies on parallel lines, 0.3 nm apart, then 5 nm apart
    let rows = |gap: f64| -> Vec<[f64; 3]> {
        (0..40).map(|i| [(i % 20) as f64 * 0.6, if i < 20 { 0.0 } else { gap }, 0.0]).collect()
    };
    let close = Positions::from_rows(&rows(0.3));
    let o = start_overlap(&close, &[], &lay(&close, 20), &[]);
    assert_eq!(o.len(), 1);
    assert_eq!(o[0].0, (0, 1));
    assert!(o[0].1 >= 20, "{o:?}");
    assert!(start_overlap_line(&close, &[], &lay(&close, 20), &[]).contains("copies 0-1"));
    let apart = Positions::from_rows(&rows(5.0));
    assert!(start_overlap(&apart, &[], &lay(&apart, 20), &[]).is_empty());
    assert!(
        start_overlap_line(&apart, &[], &lay(&apart, 20), &[]).starts_with("start overlap: none")
    );
}

#[test]
fn a_copys_3_end_against_the_next_copys_5_end_is_counted_at_the_start() {
    // Two 20-nt copies on lines 5 nm apart, but copy 1's first nucleotide (20) drawn 0.17 nm
    // past copy 0's last (19): adjacent indices, two strands.
    let mut rows: Vec<[f64; 3]> =
        (0..40).map(|i| [(i % 20) as f64 * 0.6, if i < 20 { 0.0 } else { 5.0 }, 0.0]).collect();
    rows[20] = [19.0 * 0.6 + 0.17, 0.0, 0.0];
    let pos = Positions::from_rows(&rows);
    // Chain separation read in one numbering skips the pair as neighbours.
    assert!(crate::analysis::report::clashes(&pos, &[]).is_empty());
    assert_eq!(start_overlap(&pos, &[], &lay(&pos, 20), &[]), vec![((0, 1), 1)]);
    let line = start_overlap_line(&pos, &[], &lay(&pos, 20), &[]);
    assert!(line.starts_with("start overlap: 1 nucleotide pair(s)"), "{line}");
    // A base pair's neighbourhood is still left out, each neighbour within its own copy.
    assert!(start_overlap(&pos, &[(18, 21)], &lay(&pos, 20), &[]).is_empty());
    // Within one copy the same two indices are neighbours along its strand, as before.
    let one = CopyLayout::uniform(1, 40);
    assert!(start_overlap(&pos, &[], &one, &[]).is_empty());
}

#[test]
fn a_seated_joins_own_contacts_are_not_overlap() {
    // Copy 0's sites 0-19 and copy 1's 20-39 on parallel lines 0.5 nm apart over sites 8-11
    // only; the join pairs copy 0's 9-10 with copy 1's 29-30.
    let mut rows: Vec<[f64; 3]> = (0..20).map(|i| [i as f64 * 0.7, 0.0, 0.0]).collect();
    rows.extend(
        (0..20).map(|i| [i as f64 * 0.7, if (8..=11).contains(&i) { 0.5 } else { 3.0 }, 0.0]),
    );
    let pos = Positions::from_rows(&rows);
    let all = start_overlap(&pos, &[], &lay(&pos, 20), &[]);
    assert_eq!(all, vec![((0, 1), 4)], "the four facing sites, nothing diagonal");
    let join = JoinHalves {
        fwd: (9, 10),
        rev: (29, 30),
        fwd_nick: Vec::new(),
        rev_nick: Vec::new(),
        fwd_motif: Vec::new(),
        rev_motif: Vec::new(),
        motif_sites: Vec::new(),
        motif_loop: 0,
        motif_helices: Vec::new(),
    };
    assert!(join.owns(8, 28) && join.owns(31, 11), "the halves widened by the motif flanks");
    assert!(!join.owns(8, 34) && !join.owns(5, 29));
    assert!(
        start_overlap(&pos, &[], &lay(&pos, 20), &[join]).is_empty(),
        "every contact is the join's own"
    );
    let narrow = JoinHalves {
        fwd: (14, 15),
        rev: (34, 35),
        fwd_nick: Vec::new(),
        rev_nick: Vec::new(),
        fwd_motif: Vec::new(),
        rev_motif: Vec::new(),
        motif_sites: Vec::new(),
        motif_loop: 0,
        motif_helices: Vec::new(),
    };
    assert_eq!(
        start_overlap(&pos, &[], &lay(&pos, 20), &[narrow]),
        all,
        "another join owns none of them"
    );
}

/// A walk of three 20-site bars: copy 1 crosses copy 0 at right angles 0.3 nm above it, turned
/// 90 degrees about z; copy 2 is placed from copy 1 and touches nothing.
fn crossing_walk() -> (Positions, Vec<PlacedCopy>, Vec<(Mat3, Vec3)>) {
    let bar: Vec<Vec3> = (0..20).map(|i| [i as f64 * 0.6 - 5.7, 0.0, 0.0]).collect();
    let rz: Mat3 = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let id: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let poses = vec![(id, [0.0; 3]), (rz, [0.0, 0.0, 0.3]), (rz, [0.0, 0.0, 30.0])];
    let rows: Vec<Vec3> =
        poses.iter().flat_map(|&p| bar.iter().map(move |&b| apply(p, b))).collect();
    let placed = |copy, from| PlacedCopy {
        copy,
        from,
        joins: Vec::new(),
        fit_nm: 0.0,
        turn_deg: 0.0,
        rise_nm: 0.0,
    };
    (
        Positions::from_rows(&rows),
        vec![placed(0, None), placed(1, Some(0)), placed(2, Some(1))],
        poses,
    )
}

#[test]
fn a_walk_copy_placed_through_another_starts_moved_out_along_its_screw_axis() {
    let (start, placement, poses) = crossing_walk();
    assert!(!start_overlap(&start, &[], &lay(&start, 20), &[]).is_empty(), "the fixture crosses");
    let (out, note) =
        clear_walk(&start, &lay(&start, 20), &placement, &poses, &[], &[]).expect("cleared");
    assert!(start_overlap(&out, &[], &lay(&out, 20), &[]).is_empty(), "{note}");
    assert!(note.starts_with("start clearance:") && note.contains("copy 1 by 0.25 nm"), "{note}");
    // copy 0 stays; copies 1 and 2 move together, straight up the turn's axis (z), by the least
    // step that clears: the nearest sites (x = +-0.3 on copy 0, y = +-0.3 on copy 1) are 0.52 nm
    // apart at 0.3 nm and 0.69 nm at 0.55 nm, past the 0.60 nm cutoff
    for i in 0..60 {
        let d = sub(out.row(i), start.row(i));
        let want = if i < 20 { [0.0; 3] } else { [0.0, 0.0, 0.25] };
        assert!(norm(sub(d, want)) < 1e-12, "site {i} moved by {d:?}");
    }
}

#[test]
fn a_walk_start_that_overlaps_nothing_is_left_as_placed() {
    let (start, placement, mut poses) = crossing_walk();
    // copy 1 lifted clear of copy 0 before the clearance looks
    poses[1].1 = [0.0, 0.0, 2.0];
    let rows: Vec<Vec3> =
        (0..60)
            .map(|i| {
                if (20..40).contains(&i) {
                    add(start.row(i), [0.0, 0.0, 1.7])
                } else {
                    start.row(i)
                }
            })
            .collect();
    let p = Positions::from_rows(&rows);
    assert!(clear_walk(&p, &lay(&p, 20), &placement, &poses, &[], &[]).is_none());
}

#[test]
fn a_joined_self_complementary_alpha_core_is_caged_and_braced_like_a_complementary_loop() {
    // Two duplexes with a nine-nucleotide bulge each (G core CAAU); bulge 1's core CCGG is
    // declared on one side only, as a self-complementary aKL connector is.
    const M: usize = 54;
    let mut pairs = Vec::new();
    for base in [0usize, 27] {
        for k in 0..3 {
            pairs.push((base + k, base + 26 - k));
            pairs.push((base + 12 + k, base + 23 - k));
        }
    }
    pairs.sort_unstable();
    let mut seq: Vec<char> = vec!['A'; M];
    for (i, c) in "GCCGGCAAU".chars().enumerate() {
        seq[3 + i] = c;
    }
    let rows: Vec<[f64; 3]> = (0..M)
        .map(|i| [0.6 * (i % 27) as f64, 2.0 * (i / 27) as f64, 0.1 * (i % 4) as f64])
        .collect();
    let com = Positions::from_rows(&rows);
    let conf = Configuration {
        com: com.clone(),
        a1: com.clone(),
        a3: com.clone(),
        box_size: [100.0, 100.0, 100.0],
        time: 0.0,
    };
    let mut pkf = pk::PseudoknotFile {
        sequence: Some(seq.iter().collect()),
        structure: Some(".".repeat(M)),
        ..Default::default()
    };
    pkf.incomplete.push((
        "sc".to_string(),
        pk::RawPkEntry { ind_fwd: vec![(4, 7)], e: Some(-6.0), ..Default::default() },
    ));
    let tile = CaseInputs {
        conf,
        pairs,
        pkf,
        strands: Strands::single(M),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
    };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "sc".into() },
            b: JoinSite { copy: 1, site: "sc".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (inputs, plan) = replicate(&tile, &spec, register_opts(false)).expect("a palindromic join");
    // Its four core pairs take the aKL entry of the library, not the duplex register.
    assert!(plan.motif_sources.iter().any(|s| s.contains("aKL")), "{:?}", plan.motif_sources);
    assert!(inputs.unstacked_loops.is_empty());
    let join = inputs.pkf.kissing_loops.iter().find(|k| k.key == "sc#0->sc#1").expect("join");
    assert_eq!(join.pairs.len(), crate::model::akl_motif::N_BP);
    // Both arms are braced as thirteen-nucleotide units, as a declared loop's are.
    let units =
        crate::model::kissing_loop::akl_units(2 * M, &inputs.pairs, &inputs.pkf.kissing_loops);
    let arm = |off: usize| {
        let mut v: Vec<usize> = (2..=12).chain([23, 24]).map(|i| i + off).collect();
        v.sort_unstable();
        v
    };
    assert_eq!(units, vec![arm(0), arm(M)]);
}

#[test]
fn a_copy_table_gives_one_copy_its_own_letters_and_refuses_what_cannot_be_one() {
    let base = r#"
copies = 2
[[join]]
a = { copy = 0, site = "1" }
b = { copy = 1, site = "1" }
"#;
    let with = |extra: &str| -> Result<AssemblySpec> {
        AssemblySpec::from_toml(&format!("{base}{extra}").parse::<toml::Table>().expect("toml"))
    };
    let s = with("[[copy]]\ncopy = 1\nsequence = \"gg cu&AU\"\n").expect("reads");
    assert_eq!(
        s.per_copy,
        vec![CopyEntry { copy: 1, sequence: Some("GGCUAU".into()), design: None }],
        "capitals, whitespace and strand breaks dropped"
    );
    let back = AssemblySpec::from_toml(&s.to_toml_table()).expect("round trip");
    assert_eq!(back, s);
    for (extra, why) in [
        ("[[copy]]\ncopy = 2\nsequence = \"A\"\n", "names copy 2"),
        ("[[copy]]\ncopy = 1\nsequence = \"ANA\"\n", "holds 'N'"),
        ("[[copy]]\ncopy = 1\n[[copy]]\ncopy = 1\n", "twice"),
        ("[[copy]]\ncopy = 1\nletters = \"A\"\n", "unknown key \"letters\""),
    ] {
        let e = with(extra).expect_err(extra).to_string();
        assert!(e.contains(why), "{extra}: {e}");
    }
    // A design of N nucleotides takes exactly N letters per copy.
    let n = fixture().conf.n();
    let mut spec = ring(3);
    spec.per_copy = vec![CopyEntry { copy: 2, sequence: Some("A".repeat(n - 1)), design: None }];
    let e = replicate(&fixture(), &spec, PlacementOptions::default()).unwrap_err().to_string();
    assert!(e.contains(&format!("{} letters; its design has {n} nucleotides", n - 1)), "{e}");
    spec.per_copy[0].sequence = Some("C".repeat(n));
    let (_, plan) = replicate(&fixture(), &spec, PlacementOptions::default()).expect("builds");
    assert_eq!(plan.copy_sequences.keys().copied().collect::<Vec<_>>(), vec![2]);
    assert_eq!(plan.copy_sequences[&2], vec!['C'; n]);
}

#[test]
fn a_four_pair_family_declared_on_a_join_on_the_duplex_register_is_refused() {
    // The inverted cap's join is a plain duplex; an aKL declared on it cannot be honoured.
    let popts = PlacementOptions { kl_family: "p1:aKL", ..register_opts(false) };
    let e =
        replicate(&palindromic_tile(), &self_join_p1(), popts).expect_err("refused").to_string();
    assert!(e.contains("KL \"p1#0->p1#1\"") && e.contains("plain duplex register"), "{e}");
    // The A-form family is that duplex's own geometry, and builds.
    let popts = PlacementOptions { kl_family: "p1:aform", ..register_opts(false) };
    assert!(replicate(&palindromic_tile(), &self_join_p1(), popts).is_ok());
}

/// A hairpin whose 3' strand runs on as a palindromic tail, all on one ideal A-form helix: the
/// stem's 5' strand 0-7 (strand b, pairs 7 to 0), a 4-nt loop 8-11, the 3' strand 12-19 (strand
/// a, pairs 0 to 7), and the tail 20-25 (strand a, pairs 8 to 13), half-declared as site "P".
/// Two copies joined tail to tail make one duplex continuing copy 0's stem, the partner tail's
/// 3' end stacked on copy 0's nucleotide 0 across the nick.
fn nick_tile() -> CaseInputs {
    nick_tile_stem(8)
}

/// [`nick_tile`] with a stem of `s` pairs: the tail is the last six nucleotides, `2s+4 ..`.
fn nick_tile_stem(s: usize) -> CaseInputs {
    use crate::model::helixfit::{ideal_duplex, HelixParams};
    let (a, b) = ideal_duplex(s + 6, HelixParams::default()).expect("an ideal duplex");
    let mut rows: Vec<Vec3> = (0..s).map(|i| b[s - 1 - i]).collect();
    for t in 1..=4 {
        let f = t as f64 / 5.0;
        let lift = -0.6 * (std::f64::consts::PI * f).sin();
        rows.push(std::array::from_fn(|k| {
            b[0][k] + (a[0][k] - b[0][k]) * f + if k == 2 { lift } else { 0.0 }
        }));
    }
    rows.extend(a.iter().copied());
    let com = Positions::from_rows(
        &rows.iter().map(|p| p.map(|x| x / crate::units::OXU_TO_NM)).collect::<Vec<_>>(),
    );
    let n = rows.len();
    assert_eq!(n, 2 * s + 10);
    let conf = Configuration {
        com: com.clone(),
        a1: com.clone(),
        a3: com,
        box_size: [100.0; 3],
        time: 0.0,
    };
    let stem5: String = "GCAUGCAUGCAU".chars().take(s).collect();
    let comp = |c: char| match c {
        'A' => 'U',
        'U' => 'A',
        'G' => 'C',
        _ => 'G',
    };
    let stem3: String = stem5.chars().rev().map(comp).collect();
    let mut pkf = pk::PseudoknotFile {
        sequence: Some(format!("{stem5}GAAA{stem3}GGAUCC")),
        structure: Some(format!("{}....{}......", "(".repeat(s), ")".repeat(s))),
        ..Default::default()
    };
    pkf.incomplete.push((
        "P".to_string(),
        pk::RawPkEntry {
            ind_fwd: vec![(2 * s + 4, 2 * s + 9)],
            e: Some(-10.0),
            ..Default::default()
        },
    ));
    CaseInputs {
        conf,
        pairs: (0..s).map(|i| (i, 2 * s + 3 - i)).collect(),
        pkf,
        strands: Strands::single(n),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
    }
}

/// `copies` nick tiles joined tail to tail as a duplex, in pairs: copy 2k's "P" to copy 2k+1's.
fn tail_to_tail() -> AssemblySpec {
    AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "P".into() },
            b: JoinSite { copy: 1, site: "P".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    }
}

#[test]
fn the_nucleotide_stacked_across_a_duplex_joins_nick_is_the_joins_own_contact() {
    let tile = nick_tile();
    for (what, popts) in [
        ("declared aform", PlacementOptions { kl_family: "P:aform", ..register_opts(false) }),
        ("duplex register", register_opts(true)),
    ] {
        let (inputs, plan) = replicate(&tile, &tail_to_tail(), popts).expect(what);
        let h = &plan.join_halves[0];
        assert_eq!((h.fwd, h.rev), ((20, 25), (46, 51)), "{what}");
        // Each tail's flanks 18-19 pair 1-0 in its own copy: the nick partners.
        assert_eq!((h.fwd_nick.as_slice(), h.rev_nick.as_slice()), (&[0, 1][..], &[26, 27][..]));
        // Seated, copy 1's tail end sits on copy 0's nucleotide 0 across the nick ...
        let start = plan.start_nm.clone().unwrap_or_else(|| inputs.conf.pos_nm());
        let d = crate::geom::norm(sub(start.row(51), start.row(0)));
        assert!(d < crate::analysis::report::CLASH_CUTOFF_NM, "{what}: {d:.3} nm");
        // ... which is the join's own contact: no overlap is counted and nothing is moved.
        let pairs: Vec<(usize, usize)> = inputs.pairs.clone();
        assert!(
            start_overlap(&start, &pairs, &lay(&start, 26), &plan.join_halves).is_empty(),
            "{what}"
        );
        assert!(
            plan.start_lines.iter().all(|l| !l.contains("moved")),
            "{what}: {:?}",
            plan.start_lines
        );
        let line = start_overlap_line(&start, &pairs, &lay(&start, 26), &plan.join_halves);
        assert!(line.starts_with("start overlap: none"), "{what}: {line}");
        // Without its nick partners the same contact is an overlap: the rule, not the fixture.
        let bare: Vec<JoinHalves> = plan
            .join_halves
            .iter()
            .map(|h| JoinHalves { fwd_nick: Vec::new(), rev_nick: Vec::new(), ..h.clone() })
            .collect();
        assert!(!start_overlap(&start, &pairs, &lay(&start, 26), &bare).is_empty(), "{what}");
    }
}

/// Copies of `l` sites each over all of `p`.
fn lay(p: &Positions, l: usize) -> CopyLayout {
    CopyLayout::uniform(p.len() / l, l)
}

/// [`tail_to_tail`] with copy 1 cut from its own design, `design`.
fn tail_to_tail_from(design: &str) -> AssemblySpec {
    let mut s = tail_to_tail();
    s.per_copy =
        vec![CopyEntry { copy: 1, sequence: None, design: Some(std::path::PathBuf::from(design)) }];
    s
}

#[test]
fn a_copy_cut_from_a_design_of_its_own_is_laid_out_paired_and_placed_from_that_design() {
    let (base, other) = (nick_tile(), nick_tile_stem(10));
    let given = vec![(1, other.clone())];
    let popts =
        PlacementOptions { kl_family: "P:aform", copy_designs: &given, ..register_opts(false) };
    let (inputs, plan) =
        replicate(&base, &tail_to_tail_from("dir/longer.dat"), popts).expect("builds");
    // Copy 0 is 26 nt, copy 1 30, one after the other.
    assert_eq!((plan.layout.len(0), plan.layout.len(1), plan.layout.total()), (26, 30, 56));
    assert_eq!(plan.layout.uniform_len(), None);
    assert_eq!(inputs.strands.lengths(), vec![26, 30]);
    assert_eq!(plan.copy_designs.get(&1).map(String::as_str), Some("longer"));
    assert!(plan.copies_line().contains("copy 1 of longer (30 nt)"), "{}", plan.copies_line());
    // Each copy's own stem pairs, copy 1's at its own offset.
    for i in 0..8 {
        assert!(inputs.pairs.contains(&(i, 19 - i)), "copy 0 pair {i}");
    }
    for i in 0..10 {
        assert!(inputs.pairs.contains(&(26 + i, 26 + 23 - i)), "copy 1 pair {i}");
    }
    // The join pairs copy 0's tail 20-25 with copy 1's tail 50-55, antiparallel.
    let join = inputs.pkf.kissing_loops.iter().find(|k| k.key == "P#0->P#1").expect("the join");
    assert_eq!(join.pairs, (0..6).map(|t| (20 + t, 55 - t)).collect::<Vec<_>>());
    // Copy 1 is its own design moved rigidly: its internal distances are that design's.
    let pos = inputs.conf.pos_nm();
    let own = other.conf.pos_nm();
    for (i, j) in [(0, 29), (3, 17), (12, 25)] {
        let d = crate::geom::norm(sub(pos.row(26 + i), pos.row(26 + j)));
        let d0 = crate::geom::norm(sub(own.row(i), own.row(j)));
        assert!((d - d0).abs() < 1e-9, "copy 1 {i}-{j}: {d} vs {d0}");
    }
    // Seated tail to tail across the nick, as for one design: nothing to clear.
    assert!(plan.start_lines.iter().all(|l| !l.contains("moved")), "{:?}", plan.start_lines);
    assert_eq!(plan.half_site_cores, Vec::<(usize, usize)>::new(), "no four-nt site");
    // One design's copies keep their layout uniform, and the plan says nothing of designs.
    let (_, one) = replicate(&base, &tail_to_tail(), popts).expect("builds");
    assert_eq!(one.layout.uniform_len(), Some(26));
    assert!(one.copy_designs.is_empty());
    assert_eq!(one.copies_line(), "2 copies of a 26-nt design");
}

#[test]
fn a_copy_design_is_refused_where_it_cannot_be_read_or_cannot_mean_anything() {
    let (base, other) = (nick_tile(), nick_tile_stem(10));
    // The caller did not read the copy's design.
    let e = replicate(&base, &tail_to_tail_from("x.dat"), register_opts(false))
        .expect_err("not given")
        .to_string();
    assert!(e.contains("copy 1 is cut from x.dat") && e.contains("not given"), "{e}");
    // A copy design whose loops the run's design does not have takes no roles.
    let mut odd = other.clone();
    odd.pkf.kissing_loops.push(KissingLoop::from_ranges("Q", (0, 1), (22, 23), -5.0, 1.0));
    let given = vec![(1, odd)];
    let popts = PlacementOptions { copy_designs: &given, ..register_opts(false) };
    let e = replicate(&base, &tail_to_tail_from("odd.dat"), popts).expect_err("Q").to_string();
    assert!(e.contains("odd declares loop(s) [\"Q\"]"), "{e}");
    // A clasp isomer names one design's loops.
    let given = vec![(1, other)];
    let popts =
        PlacementOptions { copy_designs: &given, isomer_other: "P", ..register_opts(false) };
    let e = replicate(&base, &tail_to_tail_from("o.dat"), popts).expect_err("isomer").to_string();
    assert!(e.contains("clasp_isomer_other"), "{e}");
    // A lattice tiles one design, refused when the spec is read.
    let t: toml::Table = "[lattice]\nrows = 2\nlength = 2\nup_site = \"1\"\ndown_site = \"2\"\n\n[[copy]]\ncopy = 1\ndesign = \"o.dat\"\n"
        .parse()
        .expect("toml");
    let e = AssemblySpec::from_toml(&t).expect_err("a lattice").to_string();
    assert!(e.contains("a lattice tiles one design"), "{e}");
}

#[test]
fn a_copy_design_path_round_trips_and_a_config_file_resolves_it_from_its_own_folder() {
    let dir = std::env::temp_dir().join(format!("rnatwine-copy-design-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("scratch");
    let cfg = dir.join("run.toml");
    std::fs::write(
        &cfg,
        "[assembly]\ncopies = 2\n[[assembly.join]]\na = { copy = 0, site = \"P\" }\nb = { copy = 1, site = \"P\" }\n\
         [[assembly.copy]]\ncopy = 1\ndesign = \"tailed/tailed.dat\"\n[[assembly.copy]]\ncopy = 0\nsequence = \"A\"\n",
    )
    .expect("writes");
    let c = crate::config::Config::load(&cfg).expect("loads");
    let a = c.assembly.expect("an assembly");
    assert_eq!(
        a.copy_design_paths().collect::<Vec<_>>(),
        vec![(1, dir.join("tailed/tailed.dat").as_path())]
    );
    assert!(a.has_copy_designs());
    let back = AssemblySpec::from_toml(&a.to_toml_table()).expect("round trip");
    assert_eq!(back, a);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_site_joined_on_every_copy_that_carries_it_is_not_reported_unpaired() {
    use crate::analysis::report::unpaired_outside_joins;
    use crate::model::build::{build_case_assembled, CaseOptions};
    let tile = nick_tile();
    let popts = PlacementOptions { kl_family: "P:aform", ..register_opts(false) };
    let opts = CaseOptions::new();
    let keys = |c: &crate::model::RelaxationCase| -> Vec<String> {
        unpaired_outside_joins(c).into_iter().map(|u| u.key).collect()
    };
    // The tail joined on both copies: the design's half site has its partner across copies.
    let both = build_case_assembled(&tile, &tail_to_tail(), &opts, popts).expect("builds");
    assert_eq!(both.unpaired_loops.iter().map(|u| u.key.as_str()).collect::<Vec<_>>(), ["P"]);
    assert_eq!(both.assembly.as_ref().expect("plan").unpaired_site_copies["P"], [0, 1]);
    assert!(keys(&both).is_empty(), "{:?}", keys(&both));
    // A third copy left free keeps the site listed: one copy's tail has no partner.
    let mut three = tail_to_tail();
    three.copies = 3;
    let open = build_case_assembled(&tile, &three, &opts, popts).expect("builds");
    assert_eq!(keys(&open), ["P"]);
}

#[test]
fn the_start_overlap_line_describes_a_supplied_start_when_the_relax_is_given_one() {
    use crate::model::build::{build_case_assembled, CaseOptions};
    let tile = nick_tile();
    let popts = PlacementOptions { kl_family: "P:aform", ..register_opts(false) };
    let line_of = |c: &crate::model::RelaxationCase| -> String {
        let plan = c.assembly.as_ref().expect("plan");
        plan.start_lines.iter().find(|l| l.starts_with("start overlap")).cloned().expect("a line")
    };
    let placed =
        build_case_assembled(&tile, &tail_to_tail(), &CaseOptions::new(), popts).expect("builds");
    assert!(line_of(&placed).starts_with("start overlap: none"), "{}", line_of(&placed));
    // A start with copy 1 laid on copy 0: every nucleotide of one copy on the other's.
    let n = placed.pos_built.len() / 2;
    let mut through = placed
        .assembly
        .as_ref()
        .and_then(|p| p.start_nm.clone())
        .unwrap_or_else(|| placed.pos_built.clone());
    for i in 0..n {
        let r = through.row(i);
        through.set_row(n + i, r);
    }
    let opts = CaseOptions { start_at: Some(through.clone()), ..CaseOptions::new() };
    let given = build_case_assembled(&tile, &tail_to_tail(), &opts, popts).expect("builds");
    let line = line_of(&given);
    assert!(line.starts_with("start overlap (the supplied start): "), "{line}");
    assert!(!line.contains(": none"), "{line}");
    assert_eq!(
        given.assembly.as_ref().expect("plan").notices.iter().filter(|l| **l == line).count(),
        1
    );
    // A start of another length describes the placement.
    let short = Positions::from_rows(&[[0.0; 3]; 3]);
    let opts = CaseOptions { start_at: Some(short), ..CaseOptions::new() };
    let other = build_case_assembled(&tile, &tail_to_tail(), &opts, popts).expect("builds");
    assert_eq!(line_of(&other), line_of(&placed));
}

#[test]
fn an_assembly_reports_the_contacts_inside_one_copy_beside_its_start_overlap() {
    use crate::model::build::{build_case_assembled, CaseOptions};
    let tile = nick_tile();
    let popts = PlacementOptions { kl_family: "P:aform", ..register_opts(false) };
    let c =
        build_case_assembled(&tile, &tail_to_tail(), &CaseOptions::new(), popts).expect("builds");
    let lines = &c.assembly.as_ref().expect("plan").start_lines;
    let at = |p: &str| lines.iter().position(|l| l.starts_with(p));
    let (tile_at, overlap_at) = (at("drawn tile: "), at("start overlap"));
    assert!(tile_at.is_some() && overlap_at.is_some(), "{lines:?}");
    assert!(tile_at < overlap_at, "{lines:?}");
    // The fixture's drawing has none: the line says so in the count's own words.
    let (n, _) = crate::analysis::report::hard_contacts_within(
        &c.pos_built,
        &c.pairs,
        &c.segments,
        Some(0..c.pos_built.len() / 2),
    );
    assert_eq!(n == 0, lines[tile_at.unwrap()].contains("no hard contact"), "{lines:?}");
}

/// [`fixture`] with one declared loop `"x"` of six pairs (0-5 with 14-19), the length the
/// six-pair KL entry describes, and the same two stem pairs.
fn fixture_six() -> CaseInputs {
    let mut f = fixture();
    let x = KissingLoop::from_ranges("x", (0, 5), (14, 19), -10.0, 1.0);
    let mut pairs: Vec<(usize, usize)> = vec![(7, 12), (8, 11)];
    pairs.extend(x.pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))));
    pairs.sort_unstable();
    f.pairs = pairs;
    f.pkf.kissing_loops = vec![x];
    f
}

#[test]
fn a_six_pair_join_is_placed_on_the_kl_template_its_cage_rests_on() {
    // The placement fits each copy onto the partner half of the join's motif: under
    // `kl_template` the same geometry the build cages the loop on, so a copy starts where the
    // cage holds it (the tilted template by default, the deposited one under its legacy value).
    use crate::model::kl_library::KlTemplate;
    let base = fixture_six();
    let target = |t: KlTemplate| {
        let popts = PlacementOptions { kl_template: t, ..PlacementOptions::default() };
        let (_, plan) = replicate(&base, &ring(5), popts).expect("a ring");
        assert_eq!(plan.closure.len(), 1, "a five-ring closes on exactly one join");
        plan.closure[0].target_rung_nm
    };
    assert_eq!(PlacementOptions::default().kl_template, KlTemplate::Tilted);
    assert_eq!(target(KlTemplate::Tilted), crate::model::kl_motif::rung_nm_tilted());
    assert_eq!(target(KlTemplate::Deposit), crate::model::kl_motif::rung_nm());
}
