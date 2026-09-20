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
        },
        strands: Strands::single(N),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
    }
}

fn ring(copies: usize) -> AssemblySpec {
    let joins = (0..copies)
        .map(|k| Join {
            a: JoinSite { copy: k, site: "x".into() },
            b: JoinSite { copy: (k + 1) % copies, site: "x".into() },
        })
        .collect();
    AssemblySpec { copies, joins }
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
    let (out, plan) = replicate(&base, &ring(5), PlacementOptions::default()).expect("a ring");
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
    };
    let (out, plan) = replicate(&base, &spec, PlacementOptions::default()).expect("a dimer");
    assert_eq!(plan.joins.len(), 2);
    assert!(plan.joins.iter().all(|j| j.inter_copy));
    assert_eq!(out.strands.len(), 2);
}

/// The fixture's own coordinates with the two pseudoknot ends bent out of the plane:
/// a stand-in for a relaxed copy, whose corners have moved and whose connectors have not
/// been pulled onto anything.
fn bent_reference() -> Positions {
    let base = fixture();
    let mut rows: Vec<Vec3> = (0..N).map(|i| base.conf.com.row(i)).collect();
    for (i, r) in rows.iter_mut().enumerate() {
        if i < 3 || i > 16 {
            r[2] += 0.8;
        }
    }
    Positions::from_rows(&rows)
}

#[test]
fn the_relaxed_reference_places_the_copies_and_the_built_one_is_kept_as_a_measurement() {
    let base = fixture();
    let relaxed = bent_reference();
    let popts = PlacementOptions { use_relaxed: true, relaxed: Some(&relaxed), expand: false };
    let (out, plan) = replicate(&base, &ring(4), popts).expect("a ring");
    assert_eq!(plan.reference, "relaxed");
    assert_eq!(plan.alt_reference, "built");
    // Copy 0 is the reference itself, untransformed: the assembly is cut from the
    // geometry it was fitted from, not from the design's own coordinates.
    for i in 0..N {
        let d = crate::geom::norm(sub(out.conf.pos_nm().row(i), relaxed.row(i)));
        assert!(d < 1e-9, "copy 0 nucleotide {i} is {d:e} nm off the reference");
    }
    // The built geometry is still placed from, and it says something different — that
    // difference is the whole reason the reference is a choice.
    assert_eq!(plan.alt_placement.len(), plan.placement.len());
    let turn = |p: &[PlacedCopy]| p.iter().filter_map(|c| c.from.map(|_| c.turn_deg)).sum::<f64>();
    assert!(
        (turn(&plan.placement) - turn(&plan.alt_placement)).abs() > 1e-6,
        "the two references implied the same placement, so the fixture bends nothing"
    );
}

#[test]
fn the_built_reference_keeps_the_relaxed_one_as_the_measurement() {
    let base = fixture();
    let relaxed = bent_reference();
    let popts = PlacementOptions { use_relaxed: false, relaxed: Some(&relaxed), expand: false };
    let (out, plan) = replicate(&base, &ring(4), popts).expect("a ring");
    assert_eq!(plan.reference, "built");
    assert_eq!(plan.alt_reference, "relaxed");
    for i in 0..N {
        let d = crate::geom::norm(sub(out.conf.pos_nm().row(i), base.conf.pos_nm().row(i)));
        assert!(d < 1e-9, "copy 0 nucleotide {i} is {d:e} nm off the built geometry");
    }
    assert!(!plan.alt_placement.is_empty(), "the relaxed placement was not measured");
}

#[test]
fn with_no_reference_at_all_only_the_built_placement_exists() {
    let base = fixture();
    let (_, plan) = replicate(&base, &ring(3), PlacementOptions::default()).expect("a ring");
    assert_eq!(plan.reference, "built");
    assert_eq!(plan.alt_reference, "");
    assert!(plan.alt_placement.is_empty() && plan.alt_closure.is_empty());
}

#[test]
fn asking_to_place_from_a_relaxed_copy_that_was_never_solved_is_refused() {
    let base = fixture();
    let popts = PlacementOptions { use_relaxed: true, relaxed: None, expand: false };
    let e = replicate(&base, &ring(3), popts).expect_err("no geometry to fit onto");
    let e = e.to_string();
    assert!(e.contains("assembly_reference"), "the message does not name the flag: {e}");
}

#[test]
fn a_reference_with_the_wrong_nucleotide_count_is_refused_naming_both() {
    let base = fixture();
    let short = Positions::from_rows(&(0..N - 1).map(|i| base.conf.com.row(i)).collect::<Vec<_>>());
    let popts = PlacementOptions { use_relaxed: true, relaxed: Some(&short), expand: false };
    let e = replicate(&base, &ring(3), popts).expect_err("a mismatched reference").to_string();
    assert!(e.contains("19") && e.contains("20"), "both counts must be named: {e}");
}
