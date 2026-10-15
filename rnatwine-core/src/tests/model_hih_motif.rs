use super::*;

/// Design pairs `(5', 3')`.
type Pairs = Vec<(usize, usize)>;

/// A loop in the template's own numbering as design indices: the bulge strand G39..C49 and its
/// opposite G62..C64 on one duplex, the hairpin G78..C88 on another, 7JQQ residue `r` at index
/// `r`. Stem pairs (39,64), (49,62), (79,87), (78,88) and the duplex around them.
fn native() -> (Pairs, Pairs) {
    let kl: Pairs = (0..N_BP).map(|k| (45 + k, 85 - k)).collect();
    let mut pairs = vec![(38, 65), (39, 64), (49, 62), (50, 61), (78, 88), (79, 87), (77, 89)];
    pairs.extend(kl.iter().copied());
    (kl, pairs)
}

#[test]
fn the_motif_has_sixteen_sites_and_its_references_are_read_off_them() {
    assert_eq!((N_BP, N_LOOP, N_SITES), (4, 8, 16));
    assert_eq!(LABELS.len(), N_SITES);
    assert_eq!((N_LOOP_EDGES, N_SITE_EDGES), (28, 120));
    assert!((rung_nm() - 1.0009).abs() < 1e-4, "{}", rung_nm());
    let want = [0.0, 35.05, 60.42, 93.13];
    let got = rung_angle_profile(Strand::J);
    for k in 0..N_BP {
        assert!((got[k] - want[k]).abs() < 0.01, "rung {k}: {} against {}", got[k], want[k]);
    }
    // Read from the hairpin's end the profile differs, so the orientation matters.
    let flipped = rung_angle_profile(Strand::I);
    assert!((flipped[1] - 32.87).abs() < 0.01 && (flipped[3] - 93.13).abs() < 0.01, "{flipped:?}");
    assert_eq!(refs(Strand::J).twist_tol_deg, Some(HIH_TWIST_TOL_DEG));
    assert_eq!(refs(Strand::I).hairpin, Some(Strand::I));
    // Rungs and the bulge's flank pairs are base pairs; I4 to C49 is one covalent step.
    for k in 0..N_BP {
        let d = site_dist(k, N_BP + k);
        assert!((0.9..1.15).contains(&d), "rung {k}: {d}");
    }
    for (a, b) in [B5, B3, L1, L2] {
        assert!((0.85..1.15).contains(&site_dist(a, b)), "{}-{}", LABELS[a], LABELS[b]);
    }
    assert!((0.45..0.6).contains(&site_dist(3, B3.0)));
}

#[test]
fn the_loop_template_reproduces_the_site_distances_in_either_orientation() {
    for h in [Strand::J, Strand::I] {
        let t = loop_template(h);
        assert_eq!(t.len(), N_LOOP_EDGES);
        for e in &t {
            let (a, b) = (motif_site(e.a.0, e.a.1, h), motif_site(e.b.0, e.b.1, h));
            assert!((e.rest_nm - site_dist(a, b)).abs() < 1e-15, "{h:?} {e:?}");
        }
        // Each design pair is a template rung: `Ik` with `Jk`.
        for k in 0..N_BP {
            let (a, b) = (motif_site(Strand::I, k, h), motif_site(Strand::J, k, h));
            assert_eq!(a.min(b) + N_BP, a.max(b), "{h:?} pair {k}");
        }
        assert_eq!(register_template(h).len(), N_LOOP);
    }
    for s in 0..N_LOOP {
        for h in [Strand::I, Strand::J] {
            let (st, k) = oriented(s, h);
            assert_eq!(motif_site(st, k, h), s, "the orientation map is its own inverse");
        }
    }
    assert_eq!(oriented(0, Strand::I), (Strand::J, 3));
    assert_eq!(oriented(N_BP, Strand::I), (Strand::I, 3));
}

#[test]
fn the_flank_and_stem_sites_are_found_only_at_the_templates_offsets() {
    let (kl, pairs) = native();
    let t = terminal_sites(&pairs, &kl, Strand::J).expect("four pairs");
    assert_eq!(t, [Some(39), Some(64), Some(49), Some(62), Some(79), Some(87), Some(78), Some(88)]);
    // The same loop declared from the hairpin's end reads the same nucleotides.
    let rev: Vec<(usize, usize)> = kl.iter().rev().map(|&(a, b)| (b, a)).collect();
    assert_eq!(loop_nucleotides(&rev, Strand::I), loop_nucleotides(&kl, Strand::J));
    assert_eq!(terminal_sites(&pairs, &rev, Strand::I).expect("four pairs"), t);
    // A six-nt bulge (the 5' flank pair three nucleotides nearer) and a hairpin loop one
    // shorter at its 5' end: those sites are left out, the rest kept.
    let short: Vec<(usize, usize)> = pairs
        .iter()
        .map(|&p| match p {
            (39, 64) => (42, 64),
            (79, 87) => (80, 87),
            (78, 88) => (79, 88),
            q => q,
        })
        .collect();
    let s = terminal_sites(&short, &kl, Strand::J).expect("four pairs");
    assert_eq!(s, [None, None, Some(49), Some(62), None, None, None, None]);
    assert!(terminal_sites(&pairs, &kl[..3], Strand::J).is_err());
}

#[test]
fn the_weld_cage_reaches_every_flank_and_stem_site_and_the_flank_cage_none() {
    let (kl, pairs) = native();
    let (e, rep) = weld_edges("1", &kl, &pairs, &HashSet::new(), Strand::J, 1000.0);
    assert_eq!(e.len(), N_SITE_EDGES - N_LOOP_EDGES, "{rep:?}");
    assert_eq!((rep.n_stem_pairs_i, rep.n_stem_pairs_j, rep.skipped), (2, 2, None));
    let at: BTreeMap<usize, usize> = (0..N_SITES)
        .map(|s| {
            let nt = [45, 46, 47, 48, 85, 84, 83, 82, 39, 64, 49, 62, 79, 87, 78, 88][s];
            (nt, s)
        })
        .collect();
    for x in &e {
        assert!((x.rest_nm - site_dist(at[&x.u], at[&x.v])).abs() < 1e-15);
        assert!((x.k - 1000.0).abs() < 1e-12);
    }
    // The covalent steps between motif sites are rested, and no flank nucleotide is caged.
    let covalent: HashSet<(usize, usize)> = (0..100).map(|i| (i, i + 1)).collect();
    let (f, frep) = flank_edges("1", &kl, &pairs, &HashSet::new(), &covalent, Strand::J, 1000.0);
    assert!(f.is_empty());
    assert_eq!(frep.n_flank_sites, 0);
    let mut steps: Vec<(usize, usize)> =
        frep.covalent_rested.iter().map(|&(u, v, _)| (u.min(v), u.max(v))).collect();
    steps.sort_unstable();
    assert_eq!(
        steps,
        [(45, 46), (46, 47), (47, 48), (48, 49), (78, 79), (82, 83), (83, 84), (84, 85), (87, 88)]
    );
    assert!(frep.skipped.as_deref().is_some_and(|s| s.contains("left free")));
}

#[test]
fn a_loop_at_the_template_geometry_is_at_rest_and_reads_formed() {
    // The 16 sites at the template's own coordinates, in a design numbered as `native()`,
    // and the same loop declared from the hairpin's end.
    let (kl, pairs) = native();
    let mut rows = vec![[0.0; 3]; 100];
    let nts = [45, 46, 47, 48, 85, 84, 83, 82, 39, 64, 49, 62, 79, 87, 78, 88];
    for (s, &nt) in nts.iter().enumerate() {
        rows[nt] = HIH_MOTIF_COM_SITES_NM[s];
    }
    let pos = Positions::from_rows(&rows);
    let rev: Vec<(usize, usize)> = kl.iter().rev().map(|&(a, b)| (b, a)).collect();
    for (loop_pairs, h) in [(&kl, Strand::J), (&rev, Strand::I)] {
        for e in loop_template(h) {
            let nt = |(s, k): (Strand, usize)| match s {
                Strand::I => loop_pairs[k].0,
                Strand::J => loop_pairs[k].1,
            };
            assert!((pos.dist(nt(e.a), nt(e.b)) - e.rest_nm).abs() < 1e-12, "{h:?} {e:?}");
        }
        let (w, _) = weld_edges("1", loop_pairs, &pairs, &HashSet::new(), h, 1.0);
        assert!(w.iter().all(|x| (pos.dist(x.u, x.v) - x.rest_nm).abs() < 1e-12));
        let err =
            crate::model::kissing_loop::twist_error_with(&pos, loop_pairs, &rung_angle_profile(h));
        assert!(err < 1e-6, "{h:?}: twist error {err}");
    }
}
