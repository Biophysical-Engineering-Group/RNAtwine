use std::collections::HashSet;

use super::*;
use crate::model::kissing_loop::{apply_template, split_template, template_span, KL_STEM_MAX_GAP};
use crate::model::kl_motif::KlMotifRefs;
use crate::units::K_KL_PHYSICAL;

type Pairs = Vec<(usize, usize)>;

/// The 8TVZ instance-1 topology with PDB residue numbers as nucleotide indices: hairpin
/// loop I 131..136, bulge J 60..55, hairpin stem B (128,138),(127,139),(126,140), C5
/// (54,39),(53,40),(52,41), C3 (62,38),(63,37),(64,36); opposite strand 38 -> 39 continuous.
fn deposited_layout() -> (Pairs, Pairs) {
    let kl: Pairs = (0..6).map(|k| (131 + k, 60 - k)).collect();
    let pairs = vec![
        (128, 138),
        (127, 139),
        (126, 140),
        (54, 39),
        (53, 40),
        (52, 41),
        (62, 38),
        (63, 37),
        (64, 36),
        (10, 200),
    ];
    (kl, pairs)
}

/// The same loop declared the other way round: the bulge as the forward half.
fn reversed_layout() -> (Pairs, Pairs) {
    let (_, pairs) = deposited_layout();
    let kl: Pairs = (0..6).map(|k| (55 + k, 136 - k)).collect();
    (kl, pairs)
}

const EXPECTED_SITES: [Option<usize>; 12] = [
    Some(128),
    Some(138),
    Some(127),
    Some(139),
    Some(54),
    Some(39),
    Some(53),
    Some(40),
    Some(62),
    Some(38),
    Some(63),
    Some(37),
];

#[test]
fn the_loop_template_spans_six_pairs_and_cages_all_sixty_six_in_either_orientation() {
    assert_eq!(N_LOOP_EDGES, 66);
    assert_eq!(N_SITE_EDGES, 276);
    assert_eq!(N_SITES, 24);
    for hairpin in [Strand::I, Strand::J] {
        let t = loop_template(hairpin);
        assert_eq!(t.len(), N_LOOP_EDGES);
        assert_eq!(template_span(&t), 6);
        // Every unordered pair of the 12 sites exactly once, at the motif's distance.
        let mut seen: HashSet<(usize, usize)> = HashSet::new();
        for e in &t {
            let (a, b) = (motif_site(e.a.0, e.a.1, hairpin), motif_site(e.b.0, e.b.1, hairpin));
            assert!(seen.insert((a.min(b), a.max(b))), "duplicate entry {e:?}");
            assert!((e.rest_nm - site_dist(a, b)).abs() < 1e-12);
        }
        assert_eq!(seen.len(), 66);
        let (rungs, rest) = split_template(&t);
        assert_eq!(rungs.len(), 6);
        assert_eq!(rest.len(), 60);
    }
    // The reversed orientation reads the loop from its other end: the design's first
    // rung is the motif's sixth.
    let t = loop_template(Strand::J);
    let r0 = t.iter().find(|e| e.a.1 == 0 && e.b.1 == 0).expect("rung at offset 0");
    assert!((r0.rest_nm - site_dist(5, N_BP + 5)).abs() < 1e-12);
}

#[test]
fn applying_the_template_to_a_loop_reproduces_the_motif_distances() {
    for (hairpin, (kl, _)) in [(Strand::I, deposited_layout()), (Strand::J, reversed_layout())] {
        let edges = apply_template(&kl, &loop_template(hairpin), K_KL_PHYSICAL).expect("6-bp");
        assert_eq!(edges.len(), 66);
        let nt = loop_nucleotides(&kl, hairpin);
        // Both declarations name the same nucleotides in motif order.
        assert_eq!(nt, vec![131, 132, 133, 134, 135, 136, 60, 59, 58, 57, 56, 55]);
        for a in 0..N_LOOP {
            for b in a + 1..N_LOOP {
                let (u, v) = (nt[a], nt[b]);
                let e = edges
                    .iter()
                    .find(|e| (e.u == u && e.v == v) || (e.u == v && e.v == u))
                    .unwrap_or_else(|| panic!("no edge for sites {a},{b}"));
                assert!((e.rest_nm - site_dist(a, b)).abs() < 1e-9);
                assert_eq!(e.k, K_KL_PHYSICAL);
            }
        }
    }
}

#[test]
fn the_register_template_has_twelve_centred_rows_in_the_loops_own_order() {
    for hairpin in [Strand::I, Strand::J] {
        let t = register_template(hairpin);
        assert_eq!(t.len(), 12);
        let mut c = [0.0; 3];
        for r in &t {
            for d in 0..3 {
                c[d] += r[d];
            }
        }
        for x in c {
            assert!(x.abs() < 1e-12, "centroid {c:?}");
        }
        // Row k pairs row 6 + k; the rung it reproduces is the motif's rung k, or 6 - k
        // when the loop is read from the other end.
        for k in 0..N_BP {
            let (a, b) = (t[k], t[N_BP + k]);
            let d = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
            let m = if hairpin == Strand::I { k } else { N_BP - 1 - k };
            assert!((d - site_dist(m, N_BP + m)).abs() < 1e-12);
        }
    }
}

#[test]
fn the_formed_profile_is_monotone_and_matches_the_measured_motif() {
    let com = rung_angle_profile(Strand::I);
    assert!(com[0].abs() < 1e-5, "rung 1 against itself: {}", com[0]);
    for w in com.windows(2) {
        assert!(w[1] > w[0] + 20.0 && w[1] < w[0] + 35.0, "step {w:?} outside 20-35 deg");
    }
    // The values read on the deposit's COM sites, within 0.1 deg.
    let measured = [0.0, 32.8, 63.4, 93.9, 125.6, 146.6];
    for (got, want) in com.iter().zip(measured) {
        assert!((got - want).abs() < 0.1, "profile {com:?} vs measured {measured:?}");
    }
    // Steeper than the KL motif at every rung past the first.
    let kl = kl_motif::rung_angle_profile();
    for k in 1..N_BP {
        assert!(com[k] > kl[k], "rung {k}: bKL {} vs KL {}", com[k], kl[k]);
    }
    // Read from the other end the profile starts at zero and ends at the same total.
    let rev = rung_angle_profile(Strand::J);
    assert!(rev[0].abs() < 1e-5);
    assert!((rev[5] - com[5]).abs() < 1e-9);
    for w in rev.windows(2) {
        assert!(w[1] > w[0], "reversed profile not monotone: {rev:?}");
    }
    // The gap target is the motif's rung, not the KL motif's and not KL_TARGET_NM.
    let r = rung_nm();
    assert!((r - 1.0044).abs() < 0.001, "motif rung {r}");
    assert!((r - kl_motif::rung_nm()).abs() > 0.02);
    assert!((r - crate::units::KL_TARGET_NM).abs() > 0.01);
}

#[test]
fn the_loop_sites_follow_the_footing_map_and_the_branch_stiffness_its_derivation() {
    // Loop sites were mapped in the loop's own frame, which is the motif frame to within
    // the two-instance average; the terminal sites were mapped in their helices' frames
    // and are baked, not derived.
    for i in 0..N_LOOP {
        let got = kl_motif::com_from_c1(BKL_MOTIF_C1_SITES_NM[i], BKL_MOTIF_SENSE[i]);
        for d in 0..3 {
            assert!(
                (got[d] - BKL_MOTIF_COM_SITES_NM[i][d]).abs() < 1e-3,
                "site {i} axis {d}: {got:?} vs {:?}",
                BKL_MOTIF_COM_SITES_NM[i]
            );
        }
    }
    let ratio = BKL_MOTIF_LOOP_SPREAD_ANG / BKL_MOTIF_C5_SPREAD_ANG;
    assert!((K_BKL_BRANCH - K_KL_PHYSICAL * ratio * ratio).abs() < 0.1, "{K_BKL_BRANCH}");
    let softer_by = K_KL_PHYSICAL / K_BKL_BRANCH;
    assert!(softer_by > 20.0 && softer_by < 40.0, "branch is {softer_by}x softer");
    assert_eq!(LABELS.len(), N_SITES);
    assert_eq!(LABELS[C5_CLOSING.0], "C5_1_b");
    assert_eq!(LABELS[C3_SECOND.1], "C3_2_o");
    assert_eq!(LABELS[B_CLOSING.1], "B1_3");
    assert!(is_branch_edge(0, C5_SECOND.0) && !is_branch_edge(0, C3_CLOSING.0));
}

#[test]
fn helix_roles_are_read_off_the_pair_list_in_either_declaration() {
    let (kl, pairs) = deposited_layout();
    let s = terminal_sites(&pairs, &kl, Strand::I, KL_STEM_MAX_GAP).expect("maps");
    assert_eq!(s, EXPECTED_SITES);
    let (kl, pairs) = reversed_layout();
    let s = terminal_sites(&pairs, &kl, Strand::J, KL_STEM_MAX_GAP).expect("maps");
    assert_eq!(s, EXPECTED_SITES);
    // The wrong hairpin side does not map: walking 3' from the bulge's "I6" finds C3, whose
    // partner does not close a hairpin.
    let e = terminal_sites(&pairs, &kl, Strand::I, KL_STEM_MAX_GAP).unwrap_err();
    assert!(e.contains("does not close a hairpin"), "{e}");
}

#[test]
fn a_bulge_whose_helix_is_not_continuous_is_refused_with_the_reason() {
    let (kl, mut pairs) = deposited_layout();
    // C3's partner moved by one: the opposite strand is no longer continuous.
    pairs.retain(|&p| p != (62, 38));
    pairs.push((62, 30));
    let e = terminal_sites(&pairs, &kl, Strand::I, KL_STEM_MAX_GAP).unwrap_err();
    assert!(e.contains("not consecutive"), "{e}");
    // No helix 5' of the bulge at all.
    let (kl, pairs) = deposited_layout();
    let none_c5: Pairs = pairs.iter().copied().filter(|&(a, _)| !(52..=54).contains(&a)).collect();
    let e = terminal_sites(&none_c5, &kl, Strand::I, KL_STEM_MAX_GAP).unwrap_err();
    assert!(e.contains("5' of the bulge half"), "{e}");
    // Helices one pair long are caged as far as they exist.
    let short: Pairs = vec![(128, 138), (54, 39), (62, 38)];
    let s = terminal_sites(&short, &kl, Strand::I, KL_STEM_MAX_GAP).expect("maps");
    assert_eq!(
        s,
        [
            Some(128),
            Some(138),
            None,
            None,
            Some(54),
            Some(39),
            None,
            None,
            Some(62),
            Some(38),
            None,
            None
        ]
    );
    // Not a 6-bp loop.
    assert!(terminal_sites(&pairs, &kl[..5], Strand::I, KL_STEM_MAX_GAP).is_err());
    assert!(check_loop_size("k", 6).is_ok());
    for n in [5, 7] {
        let e = check_loop_size("k", n).unwrap_err().to_string();
        assert!(e.contains(&format!("no template for a {n}-bp loop")), "{e}");
    }
}

#[test]
fn the_weld_cage_completes_the_twenty_four_site_cage_with_soft_branch_edges() {
    let (kl, pairs) = deposited_layout();
    let mut have: HashSet<(usize, usize)> = HashSet::new();
    for e in apply_template(&kl, &loop_template(Strand::I), K_KL_PHYSICAL).expect("6-bp") {
        have.insert((e.u.min(e.v), e.u.max(e.v)));
    }
    for &(a, b) in &pairs {
        have.insert((a.min(b), a.max(b)));
    }
    // Backbone steps present on the model too.
    for u in [37, 38, 39, 53, 54, 62, 127, 128, 138] {
        have.insert((u, u + 1));
    }
    let (edges, rep) =
        weld_edges("0_1", &kl, &pairs, &have, Strand::I, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert_eq!(rep.skipped, None);
    assert_eq!(rep.motif, "bKL");
    assert_eq!((rep.n_stem_pairs_i, rep.n_branch_pairs, rep.n_stem_pairs_j), (2, 2, 2));
    // 276 pairs among 24 sites, minus the 66 loop pairs, minus the six base pairs
    // present as stack edges, minus the four backbone steps inside the cage (B1_5-B2_5,
    // B1_3-B2_3 are not consecutive to loop sites; C5_1_b-J6, C5_1_o-C3_1_o, C5_1_b-C5_2_b,
    // C5_1_o-C5_2_o, C3_1_b-C3_2_b, C3_1_o-C3_2_o, B1_5-B2_5, B1_3-B2_3 are).
    let backbone_in_cage =
        [(54, 55), (38, 39), (53, 54), (39, 40), (62, 63), (37, 38), (127, 128), (138, 139)];
    assert_eq!(edges.len(), 276 - 66 - 6 - backbone_in_cage.len());
    assert_eq!(rep.n_edges, edges.len());
    let mut all = have.clone();
    let mut n_branch = 0;
    for e in &edges {
        assert!(all.insert((e.u.min(e.v), e.u.max(e.v))), "duplicate {e:?}");
        let touches_c5 = [54, 39, 53, 40].contains(&e.u) || [54, 39, 53, 40].contains(&e.v);
        if touches_c5 {
            assert_eq!(e.k, K_BKL_BRANCH, "{e:?}");
            n_branch += 1;
        } else {
            assert_eq!(e.k, K_KL_PHYSICAL, "{e:?}");
        }
    }
    // 4 C5 sites x 20 other sites + 6 C5-internal pairs, minus the two base pairs, the
    // two internal backbone steps and the two steps onto J6 and C3_1_o.
    assert_eq!(n_branch, 4 * 20 + 6 - 2 - 2 - 2);
    // One weld rest by hand: C5's bulge-strand closing site to J6, the branch's anchor.
    let w = edges.iter().find(|e| (e.u.min(e.v), e.u.max(e.v)) == (54, 60)).expect("C5_1_b to J1");
    assert!((w.rest_nm - site_dist(C5_CLOSING.0, N_BP)).abs() < 1e-12);
    // The reversed declaration welds the same nucleotides at the same rests.
    let (kl_r, _) = reversed_layout();
    let (edges_r, rep_r) =
        weld_edges("0_1", &kl_r, &pairs, &have, Strand::J, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert_eq!(rep_r.n_edges, rep.n_edges);
    let key = |e: &KlEdge| ((e.u.min(e.v), e.u.max(e.v)), (e.rest_nm * 1e9).round() as i64);
    let a: HashSet<_> = edges.iter().map(key).collect();
    let b: HashSet<_> = edges_r.iter().map(key).collect();
    assert_eq!(a, b);
    // A loop whose roles do not resolve is reported, not silently unwelded.
    let (none, rep) = weld_edges("0_2", &kl, &[], &have, Strand::I, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty());
    assert!(rep.skipped.is_some());
}

/// One standard KL (two hairpins, `[]`) and one bKL (a hairpin, `{`, kissing a bulge in a
/// continuous helix, `}`), as a dot-bracket with nucleotide indices 0..107.
const FIXTURE: &str = "((((((..[[[[[[.))))))...((((((..]]]]]].))))))...((((((..{{{{{{.))))))...((((((((((((....))))))}}}}}}.))))))";

fn fixture_pairs() -> Pairs {
    let chars: Vec<char> = FIXTURE.chars().collect();
    let mut stack = Vec::new();
    let mut out = Vec::new();
    for (i, &c) in chars.iter().enumerate() {
        match c {
            '(' => stack.push(i),
            ')' => out.push((stack.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    out.sort_unstable();
    out
}

#[test]
fn a_synthetic_design_sends_the_bkl_to_the_branched_motif_and_the_kl_to_the_kl_motif() {
    let kl = KissingLoop::from_ranges("0_1", (8, 13), (32, 37), -8.5, 1.0);
    let bkl = KissingLoop::from_ranges("0_2", (56, 61), (94, 99), -8.5, 1.0);
    let loops = vec![kl, bkl];
    let mut pairs = fixture_pairs();
    pairs.extend(loops.iter().flat_map(|k| k.pairs.iter().copied()));

    // The detector: only the asymmetric helix is evidence, with the contexts that make it
    // a bKL, and the evidence reads onto the declared halves.
    let ev = pk::detect_bkls(FIXTURE, &loops, MIN_EVIDENCE_BP, None);
    assert_eq!(ev.len(), 1);
    assert!(ev[0].covers(&loops[1]) && !ev[0].covers(&loops[0]));
    assert!(ev[0].declared);
    assert_eq!(ev[0].contexts_for(&loops[1]), Some((HalfContext::Hairpin, HalfContext::Bulge)));
    assert_eq!(
        pk::half_context(&FIXTURE.chars().collect::<Vec<_>>(), 8, 13, pk::BKL_FLANK_GAP),
        HalfContext::Hairpin
    );
    assert_eq!(
        pk::half_context(&FIXTURE.chars().collect::<Vec<_>>(), 32, 37, pk::BKL_FLANK_GAP),
        HalfContext::Hairpin
    );

    // The classification: the bKL with its hairpin on the forward half, the KL untouched.
    let caged: Vec<&KissingLoop> = loops.iter().collect();
    let cls = classify_loops(Some(FIXTURE), &loops, &caged, &pairs, KL_STEM_MAX_GAP).expect("ok");
    assert_eq!(cls.hairpin_of.len(), 1);
    assert_eq!(cls.hairpin_of.get("0_2"), Some(&Strand::I));
    assert!(cls.fallback.is_empty());
    assert!(cls.note.is_none());
    assert!(cls.refs("0_1").is_none());
    let r = cls.refs("0_2").expect("bKL refs");
    assert_eq!(r.source, "bKL motif");
    assert_eq!(r.twist_profile_deg, rung_angle_profile(Strand::I).to_vec());
    assert_eq!(r.register_template, register_template(Strand::I));
    assert_eq!(r.hairpin, Some(Strand::I));
    // The roles on the fixture: B (53,63),(52,64); C5 (93,78),(92,79); C3 (101,77),(102,76).
    let s = terminal_sites(&pairs, &loops[1].pairs, Strand::I, KL_STEM_MAX_GAP).expect("maps");
    assert_eq!(
        s,
        [
            Some(53),
            Some(63),
            Some(52),
            Some(64),
            Some(93),
            Some(78),
            Some(92),
            Some(79),
            Some(101),
            Some(77),
            Some(102),
            Some(76)
        ]
    );

    // Declared the other way round, the same loop maps with its hairpin on the reverse half.
    let flipped =
        vec![loops[0].clone(), KissingLoop::from_ranges("0_2", (94, 99), (56, 61), -8.5, 1.0)];
    let caged: Vec<&KissingLoop> = flipped.iter().collect();
    let cls = classify_loops(Some(FIXTURE), &flipped, &caged, &pairs, KL_STEM_MAX_GAP).expect("ok");
    assert_eq!(cls.hairpin_of.get("0_2"), Some(&Strand::J));

    // The same loops with the bKL drawn as dots (declared in the dict only, as some
    // exports do): no bracket evidence, but the declared halves still read hairpin/bulge.
    let dots = FIXTURE.replace(['{', '}'], ".");
    assert!(pk::detect_bkls(&dots, &loops, MIN_EVIDENCE_BP, None).is_empty());
    let caged: Vec<&KissingLoop> = loops.iter().collect();
    let cls = classify_loops(Some(&dots), &loops, &caged, &pairs, KL_STEM_MAX_GAP).expect("ok");
    assert_eq!(cls.hairpin_of.get("0_2"), Some(&Strand::I));
    assert!(cls.fallback.is_empty());

    // No structure line: nothing classified, and the note says so.
    let cls = classify_loops(None, &loops, &caged, &pairs, KL_STEM_MAX_GAP).expect("ok");
    assert!(cls.hairpin_of.is_empty() && cls.fallback.is_empty());
    assert!(cls.note.as_deref().is_some_and(|n| n.contains("no dot-bracket")));

    // The bulge's helix broken: classified as a bKL by the brackets, refused by the pair
    // list, and the refusal names the reason.
    let broken: Pairs = pairs.iter().copied().filter(|&p| p != (77, 101)).collect();
    let caged: Vec<&KissingLoop> = loops.iter().collect();
    let cls = classify_loops(Some(FIXTURE), &loops, &caged, &broken, KL_STEM_MAX_GAP).expect("ok");
    assert!(cls.hairpin_of.is_empty());
    assert!(cls.fallback.get("0_2").is_some_and(|w| w.contains("not consecutive")), "{cls:?}");

    // A 5-pair loop the brackets call a bKL is refused outright.
    let short = vec![KissingLoop::from_ranges("0_3", (56, 60), (95, 99), -8.5, 1.0)];
    let s5 = FIXTURE.replacen("{{{{{{", "{{{{{.", 1).replacen("}}}}}}", ".}}}}}", 1);
    let caged: Vec<&KissingLoop> = short.iter().collect();
    let e =
        classify_loops(Some(&s5), &short, &caged, &pairs, KL_STEM_MAX_GAP).unwrap_err().to_string();
    assert!(e.contains("5 pairs"), "{e}");
}

#[test]
fn the_refs_score_a_bkl_loop_by_its_own_motif_and_every_other_by_the_kl_motif() {
    let mut refs = KlMotifRefs::new();
    let cls = BklClassification {
        hairpin_of: [("0_2".to_string(), Strand::I)].into_iter().collect(),
        ..Default::default()
    };
    refs.loops.insert("0_2".into(), cls.refs("0_2").expect("bKL"));
    let a = refs.for_loop("0_1");
    assert_eq!(a.source, "KL motif");
    assert_eq!(a.twist_profile_deg, kl_motif::rung_angle_profile());
    assert_eq!(a.rung_nm, kl_motif::rung_nm());
    let b = refs.for_loop("0_2");
    assert_eq!(b.source, "bKL motif");
    assert_eq!(b.twist_profile_deg, rung_angle_profile(Strand::I));
    assert_eq!(b.rung_nm, rung_nm());
    assert_eq!(b.register_template, register_template(Strand::I));
}

#[test]
fn a_registry_design_with_branched_loops_puts_each_on_its_motif() {
    // Registry-gated: the recorded `n_bkl_motif` / `n_kl_motif` goldens name how many
    // loops each motif should take; a design without them is built and its split printed.
    let Some(reg) = crate::registry::from_env() else {
        println!("{}", crate::registry::skip_notice("the bKL motif split"));
        return;
    };
    let mut checked = 0;
    for name in reg.names() {
        let d = reg.get(name).expect("named design");
        let (dat, forces, txt) = d.triple();
        let case = crate::model::build::build_case(
            dat,
            forces,
            txt,
            &crate::model::build::CaseOptions::new(),
        )
        .expect("builds");
        let c = &case.cage;
        println!(
            "{name}: {} on the bKL motif, {} on the KL motif, fallbacks {:?}",
            c.bkl_motif.len(),
            c.n_kl_motif(),
            c.bkl_fallback
        );
        if let Some(want_bkl) = reg.golden_usize(name, "n_bkl_motif") {
            let want_kl =
                reg.golden_usize(name, "n_kl_motif").expect("n_kl_motif beside n_bkl_motif");
            assert_eq!(c.bkl_motif.len(), want_bkl, "{name}: loops on the bKL motif");
            assert_eq!(c.n_kl_motif(), want_kl, "{name}: loops on the KL motif");
            assert!(c.bkl_fallback.is_empty(), "{name}: {:?}", c.bkl_fallback);
            checked += 1;
        }
        let m = case.kl_motif.as_ref().expect("motif refs");
        // `loops` holds every loop the default entry does not score; the branched ones
        // are a subset of it, and each says so.
        assert!(c.bkl_motif.iter().all(|k| m.loops.contains_key(k)));
        assert_eq!(m.loops.values().filter(|r| r.source == "bKL motif").count(), c.bkl_motif.len());
        // Every loop on the branched motif: scored by it, welded by it with all three
        // helices, and its halves are the runs the half cage accepts, the 9-nt one on
        // the hairpin side and the 6-nt one on the bulge side (`HALF_NT_ACCEPTED`).
        let runs = crate::model::kissing_loop::half_runs(
            &case.pos_built,
            &case.pairs,
            &case.kissing_loops,
        );
        for key in &c.bkl_motif {
            assert_eq!(m.for_loop(key).source, "bKL motif");
            let w = m.welds.iter().find(|w| &w.key == key).expect("weld report");
            assert_eq!(w.motif, "bKL");
            assert_eq!(
                (w.n_stem_pairs_i, w.n_branch_pairs, w.n_stem_pairs_j),
                (2, 2, 2),
                "{name} {key}"
            );
            // 210 non-loop pairs, less the six base pairs and the eight backbone steps the
            // model always has, less whatever stack diagonals the build classified there.
            let ceiling = N_SITE_EDGES - N_LOOP_EDGES - 6 - 8;
            assert!(
                (ceiling - 6..=ceiling).contains(&w.n_edges),
                "{name} {key}: {} edges",
                w.n_edges
            );
            let kl = case.kissing_loops.iter().find(|k| &k.key == key).expect("loop");
            let (hp, bulge) = match m.loops[key].hairpin.expect("bKL orientation") {
                Strand::I => (kl.fwd_range, kl.rev_range),
                Strand::J => (kl.rev_range, kl.fwd_range),
            };
            let len_of =
                |r: (usize, usize)| runs.iter().find(|run| run.contains(&r.0)).map(Vec::len);
            assert_eq!(len_of(hp), Some(9), "{name} {key}: hairpin half run");
            assert_eq!(len_of(bulge), Some(6), "{name} {key}: bulge half run");
        }
        // Branch edges are on the model at K_BKL_BRANCH, and nothing else is — except what
        // the flank cage adds against the C5 sites: each caged flank against the four C5
        // sites (a covalent step keeps its backbone edge and adds nothing).
        let n_branch = case.model.stretch.k_edge.iter().filter(|&&k| k == K_BKL_BRANCH).count();
        let flank_branch: usize =
            m.flanks.iter().filter(|f| f.motif == "bKL").map(|f| 4 * f.n_flank_sites).sum();
        assert_eq!(n_branch, c.bkl_motif.len() * 78 + flank_branch, "{name}: branch edges");
        assert!(
            c.bkl_motif.is_empty() || flank_branch > 0,
            "{name}: the flank cage reached the branched loops"
        );
    }
    if checked == 0 {
        println!("SKIP: no registry design records n_bkl_motif; the bKL motif split was not checked against a golden");
    }
}

// ─── the flank extension ────────────────────────────────────────────────────

#[test]
fn the_bkl_flank_cage_takes_the_three_reproducible_flanks_and_leaves_the_first() {
    assert_eq!(N_SITES_EXT, 28);
    assert_eq!((FLANK_I_5A, FLANK_I_5B, FLANK_I_3, FLANK_J_3), (24, 25, 26, 27));
    // The inverse-variance rule, as K_BKL_BRANCH: 3.0e4 * (0.44 / 2.02)^2.
    let k = K_KL_PHYSICAL * (BKL_MOTIF_LOOP_SPREAD_ANG / BKL_MOTIF_FJ3_SPREAD_ANG).powi(2);
    assert!((k - K_BKL_FLANK_J3).abs() < 0.1, "{k}");
    let (softer, stiffer) = (K_BKL_BRANCH, K_KL_PHYSICAL);
    assert!(k > softer && k < stiffer, "{k}");
    for a in 0..N_SITES {
        for b in 0..N_SITES {
            assert_eq!(site_dist_ext(a, b), site_dist(a, b));
        }
    }
    // The long step into I1 the deposits show (0.73-0.79 nm in the two instances).
    let into_loop = site_dist_ext(FLANK_I_5B, 0);
    assert!(into_loop > 0.70 && into_loop < 0.80, "{into_loop}");

    for (hairpin, (kl, pairs)) in [(Strand::I, deposited_layout()), (Strand::J, reversed_layout())]
    {
        let sites = terminal_sites(&pairs, &kl, hairpin, KL_STEM_MAX_GAP).expect("stems");
        assert_eq!(flank_sites(&pairs, &kl, hairpin, &sites), [Some(130), Some(137), Some(61)]);

        // Loop cage, weld cage, base pairs and backbone steps are on the model.
        let mut have: HashSet<(usize, usize)> = HashSet::new();
        for e in apply_template(&kl, &loop_template(hairpin), K_KL_PHYSICAL).expect("6-bp") {
            have.insert((e.u.min(e.v), e.u.max(e.v)));
        }
        for &(a, b) in &pairs {
            have.insert((a.min(b), a.max(b)));
        }
        let (weld, _) =
            weld_edges("0_1", &kl, &pairs, &have, hairpin, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
        have.extend(weld.iter().map(|e| (e.u.min(e.v), e.u.max(e.v))));
        let mut covalent: HashSet<(usize, usize)> = HashSet::new();
        for n in (125..141).chain(35..65) {
            covalent.insert((n, n + 1));
        }
        have.extend(covalent.iter().copied());

        let (edges, rep) = flank_edges(
            "0_1",
            &kl,
            &pairs,
            &have,
            &covalent,
            hairpin,
            K_KL_PHYSICAL,
            KL_STEM_MAX_GAP,
        );
        assert_eq!(rep.skipped, None, "{hairpin:?}");
        assert_eq!((rep.motif, rep.n_flank_sites), ("bKL", 3));
        assert_eq!(rep.sites.len(), N_SITES_EXT);
        assert_eq!(rep.sites[FLANK_I_5A], None, "fI_5a is not a cage site");
        // Three flanks against 24 baked sites and each other: 3 * 24 + 3 pairs, less the
        // five covalent steps among them (130-131, 136-137, 137-138, 60-61, 61-62).
        assert_eq!(edges.len(), 3 * 24 + 3 - 5, "{hairpin:?}");
        for e in &edges {
            assert!(![129, 128 + 200].contains(&e.u) && e.u != 129 && e.v != 129, "{e:?}");
            let site = |n: usize| rep.sites.iter().position(|s| *s == Some(n)).unwrap();
            let (a, b) = (site(e.u), site(e.v));
            let expect = if is_branch_edge(a, b) {
                K_BKL_BRANCH
            } else if a == FLANK_J_3 || b == FLANK_J_3 {
                K_BKL_FLANK_J3
            } else {
                K_KL_PHYSICAL
            };
            assert_eq!(e.k, expect, "{e:?} sites {a} {b}");
            assert!((e.rest_nm - site_dist_ext(a, b)).abs() < 1e-12);
        }
        assert_eq!(edges.iter().filter(|e| e.k == K_BKL_BRANCH).count(), 12);
        assert_eq!(edges.iter().filter(|e| e.k == K_BKL_FLANK_J3).count(), 24 + 2 - 2 - 4);
        // Covalent steps rested: 10 loop steps, the five flank steps, six stem steps
        // (B, C5, C3: closing -> second on both strands), the C5 -> J6 bulge kink and
        // the C5 -> C3 step on the continuous opposite strand.
        let rested: HashSet<(usize, usize)> =
            rep.covalent_rested.iter().map(|&(u, v, _)| (u.min(v), u.max(v))).collect();
        assert_eq!(rested.len(), 23, "{:?}", rep.covalent_rested);
        assert!(rested.contains(&(38, 39)), "the C5 -> C3 opposite-strand step");
        assert!(rested.contains(&(130, 131)) && rested.contains(&(60, 61)));
        assert!(!rested.contains(&(129, 130)), "a step through fI_5a is not the motif's");
        assert!(rested.contains(&(54, 55)), "the C5 closing -> J6 kink");
        let kink = rep.covalent_rested.iter().find(|r| (r.0.min(r.1), r.0.max(r.1)) == (54, 55));
        assert!(kink.is_some_and(|r| r.2 > 0.80 && r.2 < 0.92), "{kink:?}");
    }
}
