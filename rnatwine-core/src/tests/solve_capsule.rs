use super::*;
use crate::solve::termcheck::central_difference_max_rel;

/// Two parallel ideal duplexes, axes `sep` nm apart along x.
///
/// At `sep = 1.2` the backbones interdigitate, where point repulsion goes to zero but volumetric exclusion must not.
fn two_duplexes(n_bp: usize, sep: f64) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (r_bb, rise, delta) = (0.7553_f64, 0.281_f64, 81.39_f64.to_radians());
    let mut rows: Vec<Vec3> = Vec::new();
    let mut segs = Vec::new();
    for (h, dx) in [0.0, sep].into_iter().enumerate() {
        let base = rows.len();
        for k in 0..n_bp {
            let om = 32.73_f64.to_radians() * k as f64;
            rows.push([dx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
        }
        for k in 0..n_bp {
            let om = 32.73_f64.to_radians() * k as f64 + delta;
            rows.push([dx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
        }
        let _ = h;
        segs.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
    }
    (Positions::from_rows(&rows), segs)
}

fn term(pos: &Positions, segs: &[Vec<(usize, usize)>], floor: bool) -> CapsuleContact {
    CapsuleContact::new(
        pos,
        segs,
        6,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        floor,
        FLOOR_MARGIN_NM,
        false, // no strand capsules: this fixture is all duplex
        SINGLE_STRAND_RADIUS_NM,
        None,
    )
}

#[test]
fn the_smoothing_window_is_odd_clamped_and_normalised() {
    // Each row sums to 1; window capped at odd <= n, so edge weight on index 0 exceeds 1/span.
    for n in [1usize, 4, 11, 12, 30] {
        let m = smoothing_matrix(n, TURN_BP);
        assert_eq!(m.len(), n);
        for row in &m {
            let s: f64 = row.iter().map(|&(_, w)| w).sum();
            assert!((s - 1.0).abs() < 1e-14, "n={n} row sum {s}");
        }
    }
    let m = smoothing_matrix(30, 11);
    let w0 = m[0].iter().find(|&&(j, _)| j == 0).unwrap().1;
    assert!(w0 > 1.0 / 11.0, "edge clamping must pile weight on the boundary node, got {w0}");
    // An interior row is a plain uniform average.
    let interior = m[15].iter().find(|&&(j, _)| j == 15).unwrap().1;
    assert!((interior - 1.0 / 11.0).abs() < 1e-14);
}

#[test]
fn capsules_chain_along_each_helix_and_always_reach_the_last_base_pair() {
    let (pos, segs) = two_duplexes(11, 3.0);
    let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
    // 11 bp sampled every 4 gives nodes at 0, 4, 8, 10 — the last appended
    // because 8 != 10 — so 3 capsules per helix.
    assert_eq!(d.caps.len(), 6, "3 capsules x 2 helices");
    assert_eq!(d.cap_helix, vec![0, 0, 0, 1, 1, 1]);
    // Chained: capsule a's far node is capsule a+1's near node.
    assert_eq!(d.caps[0].1, d.caps[1].0);
    // Every base pair of the helix is under some capsule.
    let covered: HashSet<usize> = d.cap_nt[0..3].iter().flatten().copied().collect();
    for &(i, j) in &segs[0] {
        assert!(covered.contains(&i) && covered.contains(&j), "bp ({i}, {j})");
    }
}

#[test]
fn a_stack_shorter_than_min_bp_gets_no_capsule() {
    let (pos, mut segs) = two_duplexes(11, 3.0);
    segs[1].truncate(3); // a 3-bp stack: no reliable centreline
    let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
    assert!(d.cap_helix.iter().all(|&h| h == 0), "helix 1 must be dropped");
    // That is exactly the coverage gap `uncovered_runs` is for.
    let runs = uncovered_runs(&d, pos.len());
    let uncovered: usize = runs.iter().map(Vec::len).sum();
    assert!(uncovered > 0, "the dropped stack's nucleotides are uncovered");
}

#[test]
fn eligibility_applies_all_three_tests_not_just_different_helix() {
    // Eligibility must apply all three tests: with only the different-helix
    // test, a strand capsule would pair with the helix it is covalently attached to.
    let (pos, segs) = two_duplexes(11, 3.0);
    let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
    // Add a strand capsule on nucleotides adjacent to helix 0's own indices.
    let mut with_strand = d.clone();
    with_strand.w.push(vec![(5, 1.0)]);
    with_strand.w.push(vec![(6, 1.0)]);
    let base = with_strand.w.len() - 2;
    with_strand.caps.push((base, base + 1));
    with_strand.cap_helix.push(99);
    with_strand.cap_nt.push(vec![5, 6]);
    with_strand.radius.push(SINGLE_STRAND_RADIUS_NM);
    let pairs = eligible_pairs(&with_strand, None);
    let strand_idx = with_strand.caps.len() - 1;
    // Nucleotides 5, 6 are IN helix 0, so both the shared-nucleotide test and
    // the separation test reject those pairs; only helix 1 remains eligible.
    for &(a, b) in &pairs {
        if a == strand_idx || b == strand_idx {
            let other = if a == strand_idx { b } else { a };
            assert_eq!(
                with_strand.cap_helix[other], 1,
                "a strand capsule must not pair with its own helix"
            );
        }
    }
    assert!(pairs.iter().any(|&(a, b)| a == strand_idx || b == strand_idx));
}

#[test]
fn a_lone_nucleotide_gets_a_degenerate_point_capsule() {
    let (pos, segs) = two_duplexes(11, 3.0);
    let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
    let n = d.caps.len();
    let out = add_strand_capsules(&d, &[vec![7]], SINGLE_STRAND_RADIUS_NM, 2);
    assert_eq!(out.caps.len(), n + 1);
    let last = out.caps[n];
    assert_eq!(last.0, last.1, "a single nucleotide is a zero-length capsule");
    // And `seg_seg` treats it as a point rather than dividing by zero.
    let nodes_pos = pos.row(7);
    let (dist, _, _, _) = seg_seg(nodes_pos, nodes_pos, [10.0, 0.0, 0.0], [10.0, 1.0, 0.0]);
    assert!(dist.is_finite() && dist > 9.0);
}

#[test]
fn seg_seg_matches_known_configurations() {
    // Parallel offset segments: closest approach is the perpendicular gap.
    let (d, _s, _t, _) =
        seg_seg([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [1.0, 2.0, 0.0]);
    assert!((d - 2.0).abs() < 1e-12, "{d}");
    // Crossing perpendicular segments touching at the origin.
    let (d, _, _, _) =
        seg_seg([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0]);
    assert!(d < 1e-12, "{d}");
    // Endpoint-to-endpoint: clamping must pick the near ends.
    let (d, s, t, _) = seg_seg([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [4.0, 0.0, 0.0]);
    assert!((d - 2.0).abs() < 1e-12, "{d}");
    assert!((s - 1.0).abs() < 1e-12 && t.abs() < 1e-12, "s={s} t={t}");
}

#[test]
fn exclusion_is_monotone_where_point_repulsion_is_not() {
    // Module claim: point repulsion costs 78.8 kT at 1.8 nm but 0 at 1.2 nm; this term must stay MONOTONE, never passing through freely.
    let mut last = -1.0;
    for sep in [2.4_f64, 2.0, 1.8, 1.5, 1.2, 0.9, 0.6] {
        let (pos, segs) = two_duplexes(11, sep);
        // No floor here: this built geometry is the geometry under test, so flooring would zero it by construction.
        let (e, _) = term(&pos, &segs, false).energy_gradient(&pos);
        assert!(
            e >= last,
            "energy must not fall as helices approach: {e} at {sep} nm after {last}"
        );
        last = e;
    }
    assert!(last > 0.0, "the closest separation must cost something");
}

#[test]
fn the_designed_floor_accepts_the_built_packing() {
    // With the floor on, the built geometry costs ~0 however tight it is:
    // the term must not fight the caller's own packing.
    for sep in [1.2_f64, 0.9] {
        let (pos, segs) = two_duplexes(11, sep);
        let t = term(&pos, &segs, true);
        let (e, _) = t.energy_gradient(&pos);
        assert_eq!(e, 0.0, "built geometry must be free at sep {sep}");
        assert!(t.n_floored > 0, "some pair must have been floored at {sep}");
        // And closing further from there still costs.
        let mut closer = pos.clone();
        for i in 0..closer.len() {
            let r = closer.row(i);
            if r[0] > sep * 0.5 {
                closer.set_row(i, [r[0] - 0.25, r[1], r[2]]);
            }
        }
        assert!(t.energy_gradient(&closer).0 > 0.0, "closing must cost");
    }
}

#[test]
fn the_gradient_matches_a_central_difference_through_the_smoothed_centreline() {
    // The gradient goes through W^T, so this also tests that the smoothing
    // operator is differentiated correctly.
    let (pos, segs) = two_duplexes(11, 1.2);
    let t = term(&pos, &segs, false);
    let (e, _) = t.energy_gradient(&pos);
    assert!(e > 0.0, "the fixture must be in contact for this to test anything");
    let worst = central_difference_max_rel(&pos, |p| t.energy_gradient(p), 1e-6, None);
    assert!(worst < 1e-6, "max relative gradient error {worst:e}");
}

#[test]
fn the_finite_difference_residual_tracks_pythons_own_h_sweep() {
    // h regimes: 1e-5 crosses a clamp branch, 1e-7/1e-8 are float cancellation, 1e-6 is the residual's near-zero point.
    let (pos, segs) = two_duplexes(11, 1.2);
    let t = term(&pos, &segs, false);
    let probe = |h: f64| central_difference_max_rel(&pos, |p| t.energy_gradient(p), h, None);

    let (r5, r6, r7, r8) = (probe(1e-5), probe(1e-6), probe(1e-7), probe(1e-8));
    // Clamp-crossing and cancellation ends held to 10%: dominated by real structure, not rounding.
    for (name, got, want) in [("h=1e-5", r5, 9.6233e-1), ("h=1e-7", r7, 3.4759e-6)] {
        assert!((got - want).abs() < 0.1 * want, "{name}: residual {got:e} vs Python's {want:e}");
    }
    assert!((r8 - 2.6590e-5).abs() < 0.2 * 2.6590e-5, "h=1e-8: {r8:e} vs Python's 2.6590e-5");
    // The sweet spot: only that it IS a noise floor, orders below h = 1e-7.
    assert!(r6 < 1e-6, "h=1e-6 should be a noise floor, got {r6:e}");
    // And the cancellation ordering across the small-h tail.
    assert!(r6 < r7 && r7 < r8, "{r6:e} < {r7:e} < {r8:e}");
}

#[test]
fn a_pair_beyond_reach_contributes_nothing_and_costs_no_gradient() {
    let (pos, segs) = two_duplexes(11, 8.0);
    let t = term(&pos, &segs, false);
    let (e, g) = t.energy_gradient(&pos);
    assert_eq!(e, 0.0);
    assert!(g.iter().all(|&x| x == 0.0));
    assert!(!t.data.pairs.is_empty(), "pairs exist, they are just far apart");
}

#[test]
fn same_chain_grouping_removes_pairs_and_an_empty_group_removes_none() {
    let (pos, segs) = two_duplexes(11, 1.2);
    let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
    let n_all = d.pairs.len();
    // Both helices in ONE coaxial chain: every cross-helix pair is same-chain.
    let g_one = capsule_groups(&d, &segs, &[vec![0, 1]]);
    assert_eq!(pairs_excluding_groups(&d, &g_one).len(), 0);
    // Separate chains: nothing is removed.
    let g_two = capsule_groups(&d, &segs, &[vec![0], vec![1]]);
    assert_eq!(pairs_excluding_groups(&d, &g_two).len(), n_all);
    // An EMPTY group must not disable exclusion.
    let empty = vec![BTreeSet::new(); d.caps.len()];
    assert_eq!(pairs_excluding_groups(&d, &empty).len(), n_all);
}

#[test]
fn a_kissing_loop_gets_a_pseudo_segment_only_when_long_enough() {
    let (_pos, segs) = two_duplexes(11, 3.0);
    let kl6: Vec<(usize, usize)> = (0..6).map(|k| (100 + k, 200 + k)).collect();
    let kl3: Vec<(usize, usize)> = (0..3).map(|k| (300 + k, 400 + k)).collect();
    let out = segments_with_closable_loops(&segs, &[kl6.clone(), kl3], 6);
    assert_eq!(out.len(), segs.len() + 1, "the 3-bp loop is below min_bp");
    assert_eq!(out[out.len() - 1], kl6);
}

// ── caged-motif envelopes ────────────────────────────────────────────────────

/// Positions, helix segments and the loose run's nucleotides.
type LooseRunFixture = (Positions, Vec<Vec<(usize, usize)>>, Vec<usize>);

/// Two parallel duplexes plus a loose run of nucleotides threaded between them, which is
/// the shape a caged motif has: no helix covers it, so only the full-coverage pass does.
fn duplexes_with_loose_run(sep: f64) -> LooseRunFixture {
    let (base, segs) = two_duplexes(8, sep);
    let mut rows: Vec<Vec3> = (0..base.len()).map(|i| base.row(i)).collect();
    let first = rows.len();
    // Nine nucleotides down the midline between the two axes.
    for k in 0..9 {
        rows.push([0.5 * sep, 0.0, 0.281 * k as f64]);
    }
    let run = (first..first + 9).collect();
    (Positions::from_rows(&rows), segs, run)
}

fn term_with(
    pos: &Positions,
    segs: &[Vec<(usize, usize)>],
    motifs: &[MotifEnvelope],
) -> CapsuleContact {
    let ungrouped = CapsuleContact::with_motifs(
        pos,
        segs,
        6,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        false,
        FLOOR_MARGIN_NM,
        true,
        SINGLE_STRAND_RADIUS_NM,
        None,
        None,
        motifs,
        &[],
    );
    let groups = capsule_groups(&ungrouped.data, segs, &[]);
    CapsuleContact::with_motifs(
        pos,
        segs,
        6,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        false,
        FLOOR_MARGIN_NM,
        true,
        SINGLE_STRAND_RADIUS_NM,
        Some(groups),
        None,
        motifs,
        &[],
    )
}

#[test]
fn the_radius_is_half_the_motifs_own_closest_non_adjacent_approach() {
    // Sites 0,1,2,3 in a line 0.5 nm apart: the closest NON-ADJACENT approach is 0,2 at
    // 1.0 nm, so the radius is 0.5. The adjacent 0.5 nm steps are a backbone and are
    // meant to touch.
    let sites = [10usize, 11, 12, 13];
    let declared = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], [1.5, 0.0, 0.0]];
    let r = motif_radius_nm(&sites, &declared).expect("four sites");
    assert!((r - 0.5).abs() < 1e-12, "{r}");
}

#[test]
fn a_motif_that_declares_nothing_to_measure_gets_no_envelope() {
    // Two adjacent sites only: every pair is a covalent neighbour, so there is no
    // non-adjacent approach and no radius. A guess would be worse than no envelope.
    assert_eq!(motif_radius_nm(&[4, 5], &[[0.0; 3], [0.5, 0.0, 0.0]]), None);
    // Mismatched lengths are a caller error, not a radius.
    assert_eq!(motif_radius_nm(&[4, 5, 6], &[[0.0; 3], [0.5, 0.0, 0.0]]), None);
}

#[test]
fn an_empty_motif_list_reproduces_the_legacy_constructor_exactly() {
    let (pos, segs, _) = duplexes_with_loose_run(3.0);
    let legacy = CapsuleContact::new(
        &pos,
        &segs,
        6,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        false,
        FLOOR_MARGIN_NM,
        true,
        SINGLE_STRAND_RADIUS_NM,
        None,
    );
    let empty = term_with(&pos, &segs, &[]);
    // `term_with` groups and `new` above does not, so compare the ungrouped capsule
    // geometry, which is what the motif split could have changed.
    assert_eq!(legacy.data.caps, empty.data.caps);
    assert_eq!(legacy.data.cap_nt, empty.data.cap_nt);
    assert_eq!(legacy.data.radius, empty.data.radius);
    assert!(legacy.data.cap_motif.iter().all(Option::is_none));
    assert_eq!(legacy.n_strand_caps, empty.n_strand_caps);
    assert!(empty.motif_caps.is_empty());
    assert_eq!(empty.n_motif_nt, 0);
    assert_eq!(empty.n_motif_pairs, 0);
}

#[test]
fn a_caged_motif_takes_its_nucleotides_off_the_free_strand_and_into_its_own_group() {
    let (pos, segs, run) = duplexes_with_loose_run(3.0);
    let env = MotifEnvelope { sites: run.clone(), radius_nm: 0.4 };
    let plain = term_with(&pos, &segs, &[]);
    let with = term_with(&pos, &segs, std::slice::from_ref(&env));

    // Same nucleotides covered, by the same number of capsules: this is a re-labelling
    // of coverage, not new coverage.
    let covered = |t: &CapsuleContact| -> BTreeSet<usize> {
        t.data.cap_nt.iter().flatten().copied().collect()
    };
    assert_eq!(covered(&plain), covered(&with));
    assert_eq!(plain.data.caps.len(), with.data.caps.len());
    assert_eq!(with.n_motif_nt, run.len());
    assert_eq!(with.motif_caps.len(), 1);
    assert!((with.motif_caps[0].1 - 0.4).abs() < 1e-12);

    // Every capsule over the run carries the motif's radius and tag; no other does.
    for c in 0..with.data.caps.len() {
        let is_run = with.data.cap_nt[c].iter().all(|i| run.contains(i));
        assert_eq!(with.data.cap_motif[c].is_some(), is_run, "capsule {c}");
        if is_run {
            assert!((with.data.radius[c] - 0.4).abs() < 1e-12);
        }
    }
    // And it now repels the helices it is threaded between, which it did not before.
    assert!(
        with.n_motif_pairs > 0,
        "the envelope must reach the helices: {:?}",
        with.n_motif_pairs
    );
    assert!(
        with.data.pairs.len() > plain.data.pairs.len(),
        "{} vs {}",
        with.data.pairs.len(),
        plain.data.pairs.len()
    );
}

#[test]
fn a_motifs_own_capsules_never_repel_each_other() {
    let (pos, segs, run) = duplexes_with_loose_run(3.0);
    let env = MotifEnvelope { sites: run.clone(), radius_nm: 0.4 };
    let t = term_with(&pos, &segs, std::slice::from_ref(&env));
    for &(a, b) in &t.data.pairs {
        assert!(
            !(t.data.cap_motif[a].is_some() && t.data.cap_motif[a] == t.data.cap_motif[b]),
            "capsules {a} and {b} are both the same motif's; the cage already declares \
             every distance inside it"
        );
    }
}

#[test]
fn the_envelope_prices_a_helix_driven_into_it() {
    let (pos, segs, run) = duplexes_with_loose_run(3.0);
    let env = MotifEnvelope { sites: run.clone(), radius_nm: 0.4 };
    let t = term_with(&pos, &segs, std::slice::from_ref(&env));
    let (far, _) = t.energy_gradient(&pos);
    // Slide the loose run onto the first duplex's axis.
    let mut rows: Vec<Vec3> = (0..pos.len()).map(|i| pos.row(i)).collect();
    for &i in &run {
        rows[i][0] = 0.0;
    }
    let near = Positions::from_rows(&rows);
    let (hit, _) = t.energy_gradient(&near);
    assert!(hit > far, "driving the motif into a helix must cost: {hit} vs {far}");
    assert!(hit > 0.0);
}

#[test]
fn the_neighbour_list_gives_the_full_loops_bits_through_small_steps_and_jumps() {
    // Four duplexes: two touching, two far off, so the list holds a strict subset.
    let (p1, mut segs) = two_duplexes(12, 2.1);
    let (p2, s2) = two_duplexes(12, 2.1);
    let n1 = p1.len();
    let mut rows: Vec<[f64; 3]> = (0..n1).map(|i| p1.row(i)).collect();
    rows.extend((0..p2.len()).map(|i| {
        let r = p2.row(i);
        [r[0] + 10.0, r[1], r[2]]
    }));
    segs.extend(s2.iter().map(|sg| sg.iter().map(|&(a, b)| (a + n1, b + n1)).collect::<Vec<_>>()));
    let pos0 = Positions::from_rows(&rows);
    let mut t = term(&pos0, &segs, false);
    let n = pos0.len();
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut rnd = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % 2_000_001) as f64 / 1_000_000.0 - 1.0
    };
    let mut x = rows.clone();
    for step in 0..60 {
        // mostly small moves; every 15th step a jump past the skin; the far pair walks in
        let amp = if step % 15 == 14 { 0.9 } else { 0.02 };
        for (i, r) in x.iter_mut().enumerate() {
            for v in r.iter_mut() {
                *v += amp * rnd();
            }
            if i >= n1 {
                r[0] -= 0.1;
            }
        }
        let pos = Positions::from_rows(&x);
        let mut g_full = vec![0.0; n * 3];
        let mut g_list = vec![0.0; n * 3];
        let e_full = t.accumulate(&pos, &mut g_full);
        let e_list = t.accumulate_listed(&pos, &mut g_list);
        assert_eq!(e_full.to_bits(), e_list.to_bits(), "energy differs at step {step}");
        assert!(
            g_full.iter().zip(&g_list).all(|(a, b)| a.to_bits() == b.to_bits()),
            "gradient differs at step {step}"
        );
    }
    assert!(t.list.n_rebuild >= 4, "the jumps force rebuilds: {}", t.list.n_rebuild);
    assert!(t.list.n_rebuild < t.list.n_eval, "small steps reuse the list");
    assert!(t.list.idx.len() < t.data.pairs.len(), "the list is a strict subset of the pairs");
}

// ── capsules along a chain ───────────────────────────────────────────────────

/// A term over `segs` in ONE coaxial chain, with the chain-local rule when `linked` is given.
fn chain_term(
    pos: &Positions,
    segs: &[Vec<(usize, usize)>],
    linked: Option<&dyn Fn(usize) -> bool>,
) -> CapsuleContact {
    let build = |groups, reach| {
        CapsuleContact::with_motifs(
            pos,
            segs,
            6,
            HELIX_RADIUS_NM,
            K_CYL,
            BP_PER_CAPSULE,
            false,
            FLOOR_MARGIN_NM,
            false,
            SINGLE_STRAND_RADIUS_NM,
            groups,
            reach,
            &[],
            &[],
        )
    };
    let d = build(None, None).data;
    let groups = capsule_groups(&d, segs, &[(0..segs.len()).collect()]);
    let reach = linked.map(|l| chain_reach(&d, segs, l, CHAIN_OVERLAP_STEPS));
    build(Some(groups), reach)
}

#[test]
fn reach_counts_a_pair_as_one_place_and_stops_at_a_strand_break() {
    // A three-pair stem (0, 9) (1, 8) (2, 7) closing a loop 3..=6; one capsule over (0, 9).
    let segs = vec![vec![(0, 9), (1, 8), (2, 7)]];
    let d = CapsuleData {
        cap_nt: vec![vec![0, 9], vec![4], vec![1, 8]],
        cap_motif: vec![None, None, Some(0)],
        n_nt: 10,
        ..CapsuleData::default()
    };
    let all = |_: usize| true;
    let r = chain_reach(&d, &segs, &all, 1);
    assert_eq!(
        r[0],
        Some([0, 1, 8, 9].into_iter().collect()),
        "one step: the next pair, both strands"
    );
    // A strand capsule and a motif capsule take the same reach (2026-10-17): the unpaired
    // nucleotide's covalent neighbours, and the motif's next pairs, both strands.
    assert_eq!(r[1], Some([3, 4, 5].into_iter().collect()), "a strand capsule's reach");
    assert_eq!(r[2], Some([0, 1, 2, 7, 8, 9].into_iter().collect()), "a motif capsule's reach");
    assert_eq!(chain_reach(&d, &segs, &all, 2)[0], Some([0, 1, 2, 7, 8, 9].into_iter().collect()));
    // Broken after 0 and after 8: nothing is reachable from the pair (0, 9).
    let broken = |i: usize| i != 0 && i != 8;
    assert_eq!(chain_reach(&d, &segs, &broken, 3)[0], Some([0, 9].into_iter().collect()));
}

#[test]
fn a_chain_folded_back_on_itself_repels_beyond_its_neighbours() {
    // Two duplexes side by side, 1.2 nm apart (interpenetrating), in one coaxial chain and
    // joined covalently at one end: a chain folded back through itself.
    let n = 11;
    let (pos, segs) = two_duplexes(n, 1.2);
    // Strands 0..n, n..2n (first duplex), 2n..3n, 3n..4n; the fold joins 2n - 1 to 2n.
    let linked = |i: usize| !(i + 1).is_multiple_of(n) || i + 1 == 2 * n;
    let whole = chain_term(&pos, &segs, None);
    assert!(whole.data.pairs.is_empty(), "the whole-chain exemption drops every pair");
    assert_eq!(whole.energy_gradient(&pos).0, 0.0);
    let local = chain_term(&pos, &segs, Some(&linked));
    assert!(local.n_chain_pairs > 0 && local.n_chain_pairs == local.data.pairs.len());
    let (e, _) = local.energy_gradient(&pos);
    assert!(e > 0.0, "the folded chain now repels itself");
    // No eligible pair lies within the reach: next to the fold, the two may still overlap.
    let d = &local.data;
    let r = chain_reach(d, &segs, &linked, CHAIN_OVERLAP_STEPS);
    for &(a, b) in &d.pairs {
        let ra = r[a].as_ref().expect("helix capsule");
        assert!(!d.cap_nt[b].iter().any(|i| ra.contains(i)), "pair {a}-{b} is within reach");
    }
    let rel = central_difference_max_rel(&pos, |p| local.energy_gradient(p), 1e-6, None);
    assert!(rel < 1e-6, "max relative gradient error {rel:e}");
}

#[test]
fn a_straight_helix_gains_eligible_pairs_but_no_energy() {
    // One 40-pair duplex: capsules more than seven steps apart are now eligible, and all of
    // them sit beyond contact.
    let (pos, segs) = two_duplexes(40, 30.0);
    let one = vec![segs[0].clone()];
    let linked = |i: usize| !(i + 1).is_multiple_of(40);
    let t = chain_term(&pos, &one, Some(&linked));
    assert!(t.n_chain_pairs > 0);
    let (e, g) = t.energy_gradient(&pos);
    assert_eq!(e, 0.0);
    assert!(g.iter().all(|&x| x == 0.0));
    assert_eq!(chain_term(&pos, &one, None).data.pairs.len(), 0);
}

#[test]
fn a_strand_capsule_never_bridges_two_strands() {
    // Two free 4-nt strands, 10 nm apart: index 3 ends one molecule, index 4 starts the other.
    let rows: Vec<Vec3> = (0..8)
        .map(|i| {
            let (k, x0) = if i < 4 { (i, 0.0) } else { (i - 4, 10.0) };
            [x0 + 0.6 * k as f64, 0.0, 0.0]
        })
        .collect();
    let pos = Positions::from_rows(&rows);
    let build = |starts: &[usize]| {
        CapsuleContact::with_motifs(
            &pos,
            &[],
            6,
            HELIX_RADIUS_NM,
            K_CYL,
            BP_PER_CAPSULE,
            false,
            FLOOR_MARGIN_NM,
            true,
            SINGLE_STRAND_RADIUS_NM,
            None,
            None,
            &[],
            starts,
        )
    };
    let bridges = |t: &CapsuleContact| {
        t.data.cap_nt.iter().filter(|nt| nt.contains(&3) && nt.contains(&4)).count()
    };
    // Read as one backbone, a capsule spans the 10 nm between the two free ends.
    assert_eq!(bridges(&build(&[])), 1);
    let t = build(&[0, 4]);
    assert_eq!(bridges(&t), 0, "a capsule bridged two strands: {:?}", t.data.cap_nt);
    // Ends of different strands are no backbone distance apart, so they may repel.
    let end_a = t.data.cap_nt.iter().position(|nt| nt.contains(&3)).unwrap();
    let end_b = t.data.cap_nt.iter().position(|nt| nt.contains(&4)).unwrap();
    let pair = (end_a.min(end_b), end_a.max(end_b));
    assert!(t.data.pairs.contains(&pair), "the two strand ends must be an eligible pair");
}

/// A mutual clasp between two copies of 60 nt: copy 0 (0..60) carries helix A (pairs 0..8 with
/// 8..16), copy 1 (60..120) helix B (60..68 with 68..76); join 0 kisses copy 0's 30..34 with
/// copy 1's 110..114, join 1 copy 1's 90..94 with copy 0's 50..54, each kiss a four-pair
/// segment whose capsule covers both copies (an interface capsule). Join 0 seats copy 1 where it
/// was built; join 1 seats it 0.8 nm along y, so the two seats read different separations.
fn mutual_clasp() -> (
    CapsuleContact,
    crate::model::assembly::CopyLayout,
    Positions,
    Vec<(crate::model::assembly::JoinHalves, JoinSeat)>,
) {
    use crate::model::assembly::{CopyLayout, JoinHalves};
    let mut rows: Vec<Vec3> = (0..120).map(|i| [20.0 + 0.1 * i as f64, 20.0, 20.0]).collect();
    let (r_bb, rise) = (0.7553_f64, 0.281_f64);
    for (base, dx) in [(0, 0.0), (60, 2.6)] {
        for k in 0..8 {
            let om = 32.73_f64.to_radians() * k as f64;
            rows[base + k] = [dx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64];
            let om2 = om + 81.39_f64.to_radians();
            rows[base + 8 + k] =
                [dx + r_bb * om2.cos(), r_bb * om2.sin(), rise * k as f64 - 0.2732];
        }
    }
    for k in 0..4 {
        let z = 0.3 * k as f64;
        rows[30 + k] = [1.0, -0.3, z];
        rows[110 + k] = [1.6, -0.3, z];
        rows[90 + k] = [1.2, 1.2, z];
        rows[50 + k] = [0.6, 1.2, z];
    }
    let pos = Positions::from_rows(&rows);
    let segs: Vec<Vec<(usize, usize)>> = vec![
        (0..8).map(|k| (k, 8 + k)).collect(),
        (0..8).map(|k| (60 + k, 68 + k)).collect(),
        (0..4).map(|k| (30 + k, 110 + k)).collect(),
        (0..4).map(|k| (90 + k, 50 + k)).collect(),
    ];
    let t = CapsuleContact::new(
        &pos,
        &segs,
        4,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        true,
        FLOOR_MARGIN_NM,
        false,
        SINGLE_STRAND_RADIUS_NM,
        None,
    );
    let eye = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let half = |fwd: (usize, usize), rev: (usize, usize)| JoinHalves {
        fwd,
        rev,
        fwd_nick: Vec::new(),
        rev_nick: Vec::new(),
        fwd_motif: Vec::new(),
        rev_motif: Vec::new(),
        motif_sites: Vec::new(),
        motif_loop: 0,
        motif_helices: Vec::new(),
    };
    let joins = vec![
        (half((30, 33), (110, 113)), (0, 1, (eye, [0.0, 0.0, 0.0]))),
        (half((90, 93), (50, 53)), (0, 1, (eye, [0.0, 0.8, 0.0]))),
    ];
    (t, CopyLayout::uniform(2, 60), pos, joins)
}

#[test]
fn an_interface_capsule_is_floored_at_its_own_joins_seat_in_whatever_order_the_joins_come() {
    // Two joins between the same two copies (a mutual clasp, as the 6HB-C type-2 dimer's two KL1
    // clasps): each joined loop's interface capsule is floored at the seat of the join it
    // belongs to, so listing the joins the other way round floors every pair alike. (Read at
    // the first join between the copies, the type-2 dimer's C2 images were floored apart, and
    // its C2-symmetric solve stalled on the antisymmetric remainder.)
    let (t, layout, pos, joins) = mutual_clasp();
    let mut listed = t.clone();
    listed.between_copies(&layout, &pos, &joins, FLOOR_MARGIN_NM);
    let mut swapped = t.clone();
    let rev: Vec<_> = joins.iter().rev().cloned().collect();
    swapped.between_copies(&layout, &pos, &rev, FLOOR_MARGIN_NM);
    assert_eq!(listed.rest, swapped.rest, "the floors depend on the order of the joins");
    assert_eq!(listed.d_built, swapped.d_built);
    // Each interface pair is read at its own join's seat; two interface capsules of different
    // joins at the larger of their two seated separations.
    let seated = |shift: [f64; 3]| {
        let rows: Vec<Vec3> = (0..pos.len())
            .map(|x| {
                let p = pos.row(x);
                if layout.copy_of(x) == 1 {
                    add(p, shift)
                } else {
                    p
                }
            })
            .collect();
        t.nodes(&Positions::from_rows(&rows))
    };
    let (n0, n1) = (seated(joins[0].1 .2 .1), seated(joins[1].1 .2 .1));
    let at = |n: &[Vec3], a: usize, b: usize| {
        let ((a0, a1), (b0, b1)) = (t.data.caps[a], t.data.caps[b]);
        seg_seg(n[a0], n[a1], n[b0], n[b1]).0
    };
    let kiss = |c: usize| {
        let nt = &t.data.cap_nt[c];
        if nt.contains(&30) {
            Some(0)
        } else if nt.contains(&90) {
            Some(1)
        } else {
            None
        }
    };
    let mut seen = [0_usize; 3];
    for (i, &(a, b)) in listed.data.pairs.iter().enumerate() {
        let (want, kind) = match (kiss(a), kiss(b)) {
            (Some(0), None) | (None, Some(0)) => (at(&n0, a, b), 0),
            (Some(_), None) | (None, Some(_)) => {
                let d = at(&n1, a, b);
                assert!((d - at(&n0, a, b)).abs() > 0.05, "the two seats must read apart here");
                (d, 1)
            }
            (Some(_), Some(_)) => (at(&n0, a, b).max(at(&n1, a, b)), 2),
            (None, None) => continue,
        };
        assert!((listed.d_built[i] - want).abs() < 1e-12, "pair {a}-{b}: {}", listed.d_built[i]);
        let full = t.data.radius[a] + t.data.radius[b];
        assert_eq!(listed.rest[i], full.min((want - FLOOR_MARGIN_NM).max(0.0)), "pair {a}-{b}");
        seen[kind] += 1;
    }
    assert!(seen.iter().all(|&n| n > 0), "every kind of interface pair is present: {seen:?}");
    assert!(listed.n_floored > 0, "some interface pair is floored below contact");
}

#[test]
fn a_free_strand_capsule_at_a_join_is_floored_only_where_the_joins_motif_places_it() {
    // Two copies of 30 nt: an eight-pair helix (0..8 with 8..16), a four-nucleotide tail
    // 16..20 and ten nucleotides far off, copy 1 drawn 0.3 nm off copy 0, the join pairing the
    // two tails. A tail is a
    // free-strand capsule: with no motif footprint (a duplex or A-form join, whose seat leaves
    // a flank where the drawn tile has it) it keeps the full distance between copies; a motif
    // site on each tail (a bKL's 5' linker, a KL's flanks) floors it on the seat. The helices
    // the join's nick partners sit in are floored on the seat either way.
    use crate::model::assembly::{CopyLayout, JoinHalves};
    let (r_bb, rise) = (0.7553_f64, 0.281_f64);
    let mut rows: Vec<Vec3> = Vec::new();
    for c in 0..2 {
        let dy = 0.3 * c as f64;
        let mut copy: Vec<Vec3> =
            (0..30).map(|k| [40.0 + 0.6 * k as f64, 40.0 + dy, 0.0]).collect();
        for k in 0..8 {
            let om = 32.73_f64.to_radians() * k as f64;
            copy[k] = [r_bb * om.cos(), dy + r_bb * om.sin(), rise * k as f64];
            let om2 = om + 81.39_f64.to_radians();
            copy[15 - k] = [r_bb * om2.cos(), dy + r_bb * om2.sin(), rise * k as f64 - 0.2732];
        }
        for k in 0..4 {
            copy[16 + k] = [1.2 + 0.6 * k as f64, dy, -0.4];
        }
        rows.extend(copy);
    }
    let pos = Positions::from_rows(&rows);
    let segs: Vec<Vec<(usize, usize)>> =
        (0..2).map(|c| (0..8).map(|k| (30 * c + k, 30 * c + 15 - k)).collect()).collect();
    let t = CapsuleContact::new(
        &pos,
        &segs,
        4,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        true,
        FLOOR_MARGIN_NM,
        true,
        SINGLE_STRAND_RADIUS_NM,
        None,
    );
    let layout = CopyLayout::uniform(2, 30);
    let partner: std::collections::BTreeMap<usize, usize> =
        segs.iter().flatten().flat_map(|&(a, b)| [(a, b), (b, a)]).collect();
    let halves = JoinHalves::new((16, 19), (46, 49), &partner, |x, y| x / 30 == y / 30);
    let eye = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let read = |h: JoinHalves| {
        let mut u = t.clone();
        u.between_copies(&layout, &pos, &[(h, (0, 1, (eye, [0.0; 3])))], FLOOR_MARGIN_NM);
        u
    };
    let tail = |c: usize| t.data.cap_nt[c].iter().any(|&x| (16..20).contains(&(x % 30)));
    let between = |a: usize, b: usize| {
        let ca: BTreeSet<usize> = t.data.cap_nt[a].iter().map(|&x| x / 30).collect();
        let cb: BTreeSet<usize> = t.data.cap_nt[b].iter().map(|&x| x / 30).collect();
        ca.len() == 1 && cb.len() == 1 && ca != cb
    };
    let nodes = t.nodes(&pos);
    let d = |a: usize, b: usize| {
        let ((a0, a1), (b0, b1)) = (t.data.caps[a], t.data.caps[b]);
        seg_seg(nodes[a0], nodes[a1], nodes[b0], nodes[b1]).0
    };
    let plain = read(halves.clone());
    let mut motif = halves.clone();
    motif.fwd_motif = (16..20).collect();
    motif.rev_motif = (46..50).collect();
    motif.motif_sites = (16..20).chain(46..50).map(|x| (x, pos.row(x))).collect();
    let sited = read(motif);
    let (mut tails, mut helices) = (0, 0);
    for (i, &(a, b)) in t.data.pairs.iter().enumerate() {
        if !between(a, b) {
            continue;
        }
        let full = t.data.radius[a] + t.data.radius[b];
        let floor = full.min((d(a, b) - FLOOR_MARGIN_NM).max(0.0));
        if a >= t.n_helix_caps && b >= t.n_helix_caps && tail(a) && tail(b) {
            assert!(d(a, b) < full, "the tails are drawn in contact");
            assert_eq!(
                plain.rest[i], full,
                "a flank strand no motif places keeps the full distance"
            );
            assert_eq!(sited.rest[i], floor, "a motif's flank strand is floored on the seat");
            tails += 1;
        } else if a < t.n_helix_caps && b < t.n_helix_caps && plain.rest[i] < full {
            assert_eq!(plain.rest[i], floor);
            assert_eq!(sited.rest[i], floor);
            helices += 1;
        }
    }
    assert!(tails > 0 && helices > 0, "tails {tails}, helices {helices}: the test is vacuous");
}
