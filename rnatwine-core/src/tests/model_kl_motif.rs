use std::collections::HashSet;

use super::*;
use crate::model::kissing_loop::{apply_template, split_template, template_span, KL_STEM_MAX_GAP};
use crate::units::K_KL_PHYSICAL;

/// A 6-bp loop laid out like the deposited design: strand I at 301..307, strand J at
/// 235..241 (J1 pairs I1), one unpaired flank 3' of each half, two-pair stems beyond.
type Pairs = Vec<(usize, usize)>;

fn hairpin_layout() -> (Pairs, Pairs) {
    let kl: Pairs = (0..6).map(|k| (301 + k, 240 - k)).collect();
    let pairs =
        vec![(298, 308), (297, 309), (296, 310), (232, 242), (231, 243), (230, 244), (10, 60)];
    (kl, pairs)
}

#[test]
fn the_loop_template_spans_six_pairs_and_cages_all_sixty_six() {
    let t = loop_template();
    assert_eq!(t.len(), N_LOOP_EDGES);
    assert_eq!(N_LOOP_EDGES, 66);
    assert_eq!(N_SITE_EDGES, 190);
    assert_eq!(template_span(&t), 6);
    // Every unordered pair of the 12 sites exactly once.
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for e in &t {
        let (a, b) = (loop_site(e.a.0, e.a.1), loop_site(e.b.0, e.b.1));
        assert!(seen.insert((a.min(b), a.max(b))), "duplicate entry {e:?}");
        assert!((e.rest_nm - site_dist(a, b)).abs() < 1e-12);
    }
    assert_eq!(seen.len(), 66);
    // The phase gate still finds the six rungs, and nothing else, as rungs.
    let (rungs, rest) = split_template(&t);
    assert_eq!(rungs.len(), 6);
    assert_eq!(rest.len(), 60);
}

#[test]
fn applying_the_template_to_a_loop_reproduces_the_motif_distances() {
    let (kl, _) = hairpin_layout();
    let edges = apply_template(&kl, &loop_template(), K_KL_PHYSICAL).expect("6-bp loop");
    assert_eq!(edges.len(), 66);
    let nt = |s: usize| if s < N_BP { kl[s].0 } else { kl[s - N_BP].1 };
    for a in 0..N_LOOP {
        for b in a + 1..N_LOOP {
            let (u, v) = (nt(a), nt(b));
            let e = edges
                .iter()
                .find(|e| (e.u == u && e.v == v) || (e.u == v && e.v == u))
                .unwrap_or_else(|| panic!("no edge for sites {a},{b}"));
            assert!((e.rest_nm - site_dist(a, b)).abs() < 1e-9);
            assert_eq!(e.k, K_KL_PHYSICAL);
        }
    }
}

#[test]
fn the_register_template_has_twelve_centred_rows() {
    let t = register_template();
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
    // Rows keep the site order (half I then half J): the rung k distance survives.
    for k in 0..N_BP {
        let (a, b) = (t[k], t[N_BP + k]);
        let d = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
        assert!((d - site_dist(k, N_BP + k)).abs() < 1e-12);
    }
}

#[test]
fn the_formed_profile_is_monotone_and_matches_the_measured_motif() {
    let com = rung_angle_profile();
    // acos of a unit vector's self-dot lands within sqrt(eps) of zero, not at it.
    assert!(com[0].abs() < 1e-5, "rung 1 against itself: {}", com[0]);
    for w in com.windows(2) {
        assert!(w[1] > w[0] + 20.0 && w[1] < w[0] + 35.0, "step {w:?} outside 20-35 deg");
    }
    // The C1' motif's own profile, through the same observable, against the values
    // measured on the deposit.
    let rows: Vec<[f64; 3]> = KL_MOTIF_C1_SITES_NM[..N_LOOP].to_vec();
    let pairs: Vec<(usize, usize)> = (0..N_BP).map(|k| (k, N_BP + k)).collect();
    let c1 = kl_geometry(&Positions::from_rows(&rows), &pairs).twist_deg;
    let measured_c1 = [0.0, 29.4, 60.7, 89.5, 117.8, 140.3];
    for (got, want) in c1.iter().zip(measured_c1) {
        assert!((got - want).abs() < 5.0, "C1' profile {c1:?} vs measured {measured_c1:?}");
    }
    // The footing map tilts every rung by the same axial offset, so the unsigned
    // rung angle saturates earlier: within 5 deg of the C1' profile through rung 5
    // and lower at rung 6. The twist about the axis is what the map leaves unchanged.
    for k in 0..5 {
        assert!((com[k] - c1[k]).abs() < 5.0, "rung {k}: COM {} vs C1' {}", com[k], c1[k]);
    }
    assert!(com[5] < c1[5] && c1[5] - com[5] < 10.0, "rung 6: COM {} vs C1' {}", com[5], c1[5]);
    // The rung the formed gap is judged against is the motif's, not KL_TARGET_NM.
    let r = rung_nm();
    assert!((r - 1.0289).abs() < 0.001, "motif rung {r}");
    assert!((r - crate::units::KL_TARGET_NM).abs() > 0.005);
}

#[test]
fn the_footing_map_reproduces_the_baked_com_sites_from_the_c1_sites() {
    for i in 0..N_SITES {
        let got = com_from_c1(KL_MOTIF_C1_SITES_NM[i], KL_MOTIF_SENSE[i]);
        for d in 0..3 {
            assert!(
                (got[d] - KL_MOTIF_COM_SITES_NM[i][d]).abs() < 2e-5,
                "site {i} axis {d}: {got:?} vs {:?}",
                KL_MOTIF_COM_SITES_NM[i]
            );
        }
    }
    // Loop sites move inward by the radial scale; the axis is unchanged.
    let r = |p: [f64; 3]| (p[0] * p[0] + p[1] * p[1]).sqrt();
    for i in 0..N_LOOP {
        let ratio = r(KL_MOTIF_COM_SITES_NM[i]) / r(KL_MOTIF_C1_SITES_NM[i]);
        assert!((ratio - KL_MOTIF_COM_RADIAL_SCALE).abs() < 1e-4);
    }
}

#[test]
fn stem_terminal_pairs_are_found_by_sequence_past_the_flank() {
    let (kl, pairs) = hairpin_layout();
    let s = stem_terminal_sites(&pairs, &kl, KL_STEM_MAX_GAP);
    assert_eq!(
        s,
        [Some(298), Some(308), Some(297), Some(309), Some(232), Some(242), Some(231), Some(243)]
    );
    // Stem J with only its closing pair: the second slot pair is absent.
    let one: Vec<(usize, usize)> = pairs.iter().copied().filter(|&p| p != (231, 243)).collect();
    let s = stem_terminal_sites(&one, &kl, KL_STEM_MAX_GAP);
    assert_eq!(&s[4..], &[Some(232), Some(242), None, None]);
    // A partner that is not 5' of the loop is some other helix, not this stem.
    let foreign = vec![(308, 500), (232, 242)];
    let s = stem_terminal_sites(&foreign, &kl, KL_STEM_MAX_GAP);
    assert_eq!(&s[..4], &[None; 4]);
    // Not a 6-bp loop: nothing.
    assert_eq!(stem_terminal_sites(&pairs, &kl[..5], KL_STEM_MAX_GAP), [None; 8]);
}

#[test]
fn the_weld_cage_completes_the_twenty_site_cage_and_reports_what_it_found() {
    let (kl, pairs) = hairpin_layout();
    // The loop cage is already on the model; the stems' own base pairs too.
    let mut have: HashSet<(usize, usize)> = HashSet::new();
    for e in apply_template(&kl, &loop_template(), K_KL_PHYSICAL).expect("6-bp") {
        have.insert((e.u.min(e.v), e.u.max(e.v)));
    }
    for &(a, b) in &pairs {
        have.insert((a.min(b), a.max(b)));
    }
    let (edges, rep) = weld_edges("0_1", &kl, &pairs, &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert_eq!(rep.skipped, None);
    assert_eq!((rep.n_stem_pairs_i, rep.n_stem_pairs_j), (2, 2));
    // 190 pairs among 20 sites, minus the 66 loop pairs, minus the 4 stem base pairs
    // already present as stack edges.
    assert_eq!(edges.len(), 190 - 66 - 4);
    assert_eq!(rep.n_edges, edges.len());
    let mut all = have.clone();
    for e in &edges {
        assert!(all.insert((e.u.min(e.v), e.u.max(e.v))), "duplicate {e:?}");
        assert_eq!(e.k, K_KL_PHYSICAL);
    }
    // One weld rest, checked by hand: stem I 3'-strand closing site to the same-strand loop end.
    let w = edges.iter().find(|e| (e.u, e.v) == (306, 308)).expect("I6 to SI1_3");
    assert!((w.rest_nm - site_dist(5, STEM_I_CLOSING.1)).abs() < 1e-12);
    assert!((w.rest_nm - 1.001).abs() < 0.01, "weld rest {}", w.rest_nm);

    // A truncated loop is not welded, and says so.
    let (none, rep) = weld_edges("0_2", &kl[..5], &pairs, &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty());
    assert!(rep.skipped.as_deref().is_some_and(|s| s.contains("5 pairs")));
    // No stem at all: reported, not silently empty.
    let (none, rep) = weld_edges("0_3", &kl, &[], &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty());
    assert!(rep.skipped.is_some());
    assert_eq!((rep.n_stem_pairs_i, rep.n_stem_pairs_j), (0, 0));
}

#[test]
fn a_loop_longer_than_the_motif_is_refused() {
    assert!(check_loop_size("k", 6).is_ok());
    assert!(check_loop_size("k", 5).is_ok());
    let e = check_loop_size("k", 7).unwrap_err().to_string();
    assert!(e.contains("7 pairs"), "{e}");
}

#[test]
fn the_refs_carry_the_profile_target_and_template() {
    let r = KlMotifRefs::new();
    assert_eq!(r.twist_profile_deg, rung_angle_profile().to_vec());
    assert_eq!(r.rung_nm, rung_nm());
    assert_eq!(r.register_template, register_template());
    assert!(r.welds.is_empty());
}

// ─── the flank extension ────────────────────────────────────────────────────

#[test]
fn the_flank_sites_are_the_footing_map_of_their_c1_sites() {
    for i in 0..N_FLANK {
        let got = com_from_c1(KL_MOTIF_FLANK_C1_SITES_NM[i], KL_MOTIF_FLANK_SENSE[i]);
        for d in 0..3 {
            assert!(
                (got[d] - KL_MOTIF_FLANK_COM_SITES_NM[i][d]).abs() < 1e-5,
                "flank {i} axis {d}: {got:?} vs {:?}",
                KL_MOTIF_FLANK_COM_SITES_NM[i]
            );
        }
    }
    // Strand I flanks carry strand I's sense, strand J flanks strand J's.
    assert_eq!(&KL_MOTIF_FLANK_SENSE[..3], &[1.0; 3]);
    assert_eq!(&KL_MOTIF_FLANK_SENSE[3..], &[-1.0; 3]);
    assert_eq!(KL_MOTIF_SENSE[0], 1.0);
    assert_eq!(KL_MOTIF_SENSE[N_BP], -1.0);
    assert_eq!(N_SITES_EXT, 26);
    assert_eq!((FLANK_I_5, FLANK_I_3, FLANK_J_5, FLANK_J_3), ((20, 21), 22, (23, 24), 25));
}

/// Distances from the extraction's pair table, nm (five decimals, its precision), for
/// the pairs that carry the physics: the step from each second 5' flank into the loop,
/// the helical steps around it, the flank-to-stem rests and one cross-half pair.
const EXTRACTION_TABLE_NM: [(usize, usize, f64); 12] = [
    (FLANK_I_5.1, 0, 0.71208),                // FI5_2 -> I1, the long step
    (FLANK_J_5.1, N_BP + 5, 0.71364),         // FJ5_2 -> J6, its mirror
    (FLANK_I_5.0, FLANK_I_5.1, 0.53742),      // flank -> flank
    (STEM_I_CLOSING.0, FLANK_I_5.0, 0.52075), // stem I 5' closing -> first flank
    (5, FLANK_I_3, 0.50426),                  // I6 -> 3' flank
    (FLANK_I_3, STEM_I_CLOSING.1, 0.51964),   // 3' flank -> stem I 3' closing
    (N_BP, FLANK_J_3, 0.50699),               // J1 -> 3' flank
    (FLANK_J_3, STEM_J_CLOSING.1, 0.51222),   // 3' flank -> stem J 3' closing
    (FLANK_I_5.0, 0, 1.19283),
    (FLANK_I_5.1, 1, 0.88820),
    (FLANK_I_5.0, N_BP + 5, 0.95794),
    (FLANK_I_3, FLANK_J_3, 2.54830),
];

#[test]
fn the_extended_distances_reproduce_the_extraction_table() {
    // The baked block is unchanged: `site_dist_ext` is `site_dist` there, bit for bit.
    for a in 0..N_SITES {
        for b in 0..N_SITES {
            assert_eq!(site_dist_ext(a, b), site_dist(a, b));
        }
    }
    // The constants are printed to 1e-5 nm, so a distance between two of them is good to
    // about 2e-5; the extraction table is checked to that, not tighter.
    for &(a, b, nm) in &EXTRACTION_TABLE_NM {
        let d = site_dist_ext(a, b);
        assert!((d - nm).abs() < 2e-5, "sites {a}-{b}: {d} vs table {nm}");
        assert_eq!(site_dist_ext(b, a), d);
    }
    let into_loop = site_dist_ext(FLANK_I_5.1, 0);
    assert!((into_loop - KL_MOTIF_FLANK_STEP_INTO_LOOP_NM).abs() < 0.005, "{into_loop}");
    assert!(into_loop > 0.70 && into_loop < COVALENT_STEP_UPPER_NM_TEST);
    // The turning angle at the second 5' flank, in the bend term's convention: not straight.
    let th = motif_angle(ext_site, FLANK_I_5.0, FLANK_I_5.1, 0);
    assert!(th > 0.3 && th < 2.0, "{th}");
    assert!((motif_angle(ext_site, 0, 1, 2) - motif_angle(ext_site, 2, 1, 0)).abs() < 1e-12);
}

const COVALENT_STEP_UPPER_NM_TEST: f64 = crate::units::COVALENT_STEP_UPPER_NM;

/// The deposited layout with the motif's flank context on both halves: strand I 5' flank
/// at 299, 300 (stem closing 298), 3' flank at 307 (stem closing 308); strand J 5' flank
/// at 233, 234 (stem closing 232), 3' flank at 241 (stem closing 242).
fn flank_layout() -> (Pairs, Pairs) {
    hairpin_layout()
}

#[test]
fn flank_nucleotides_are_found_by_sequence_in_the_motif_context_only() {
    let (kl, pairs) = flank_layout();
    let stems = stem_terminal_sites(&pairs, &kl, KL_STEM_MAX_GAP);
    assert_eq!(
        flank_sites(&pairs, &kl, &stems),
        [Some(299), Some(300), Some(307), Some(233), Some(234), Some(241)]
    );
    // A paired flank nucleotide is not a flank.
    let mut paired = pairs.clone();
    paired.push((300, 700));
    let s = stem_terminal_sites(&paired, &kl, KL_STEM_MAX_GAP);
    assert_eq!(&flank_sites(&paired, &kl, &s)[..2], &[None, None]);
    // Three unpaired nucleotides 5' of the loop is not the motif's context: no I 5' flank,
    // the other sides untouched.
    let shifted: Pairs = pairs
        .iter()
        .map(|&(a, b)| if a == 298 || a == 297 || a == 296 { (a - 1, b) } else { (a, b) })
        .collect();
    let s = stem_terminal_sites(&shifted, &kl, KL_STEM_MAX_GAP);
    let f = flank_sites(&shifted, &kl, &s);
    assert_eq!(&f[..2], &[None, None]);
    assert_eq!(&f[2..], &[Some(307), Some(233), Some(234), Some(241)]);
    // No stem found on a side: no flank on that side.
    let no_j: Pairs = pairs.iter().copied().filter(|&(a, _)| a > 240).collect();
    let s = stem_terminal_sites(&no_j, &kl, KL_STEM_MAX_GAP);
    let f = flank_sites(&no_j, &kl, &s);
    assert_eq!(&f[..3], &[Some(299), Some(300), Some(307)]);
    assert_eq!(&f[3..], &[None; 3]);
    // Not a 6-bp loop: nothing.
    assert_eq!(flank_sites(&pairs, &kl[..5], &stems), [None; 6]);
}

#[test]
fn the_flank_cage_completes_the_twenty_six_site_cage_and_rests_the_covalent_steps() {
    let (kl, pairs) = flank_layout();
    // The loop cage, the weld cage and the stems' base pairs are on the model; so are the
    // backbone steps along both strands (the covalent set).
    let mut have: HashSet<(usize, usize)> = HashSet::new();
    for e in apply_template(&kl, &loop_template(), K_KL_PHYSICAL).expect("6-bp") {
        have.insert((e.u.min(e.v), e.u.max(e.v)));
    }
    for &(a, b) in &pairs {
        have.insert((a.min(b), a.max(b)));
    }
    let (weld, _) = weld_edges("0_1", &kl, &pairs, &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    have.extend(weld.iter().map(|e| (e.u.min(e.v), e.u.max(e.v))));
    let mut covalent: HashSet<(usize, usize)> = HashSet::new();
    for n in 296..310 {
        covalent.insert((n, n + 1));
    }
    for n in 230..244 {
        covalent.insert((n, n + 1));
    }
    have.extend(covalent.iter().copied());

    let (edges, rep) =
        flank_edges("0_1", &kl, &pairs, &have, &covalent, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert_eq!(rep.skipped, None);
    assert_eq!(rep.n_flank_sites, 6);
    assert_eq!(rep.motif, "KL");
    assert_eq!(rep.sites.len(), N_SITES_EXT);
    // 325 pairs among 26 sites, less the 190 among the 20 baked sites, less the ten
    // covalent flank steps (two stem->flank, two flank->flank, two flank->loop, two
    // loop->flank, two flank->stem), which keep their backbone edge.
    assert_eq!(edges.len(), 325 - 190 - 10);
    assert_eq!(rep.n_edges, edges.len());
    let mut all = have.clone();
    for e in &edges {
        assert!(all.insert((e.u.min(e.v), e.u.max(e.v))), "duplicate {e:?}");
        assert_eq!(e.k, K_KL_PHYSICAL);
        let motif_nt = |n: usize| (296..=310).contains(&n) || (230..=244).contains(&n);
        assert!(motif_nt(e.u) && motif_nt(e.v), "{e:?}");
    }
    // Every covalent step between two motif sites is rested: the ten flank steps, the ten
    // loop steps and the four stem steps, at the motif distance.
    assert_eq!(rep.covalent_rested.len(), 24);
    let rested = |u: usize, v: usize| {
        rep.covalent_rested
            .iter()
            .find(|&&(a, b, _)| (a.min(b), a.max(b)) == (u.min(v), u.max(v)))
            .map(|r| r.2)
            .unwrap_or_else(|| panic!("{u}-{v} not rested"))
    };
    assert!((rested(300, 301) - 0.71208).abs() < 2e-5, "flank -> I1: {}", rested(300, 301));
    assert!((rested(234, 235) - 0.71364).abs() < 2e-5, "flank -> J6: {}", rested(234, 235));
    assert!((rested(301, 302) - site_dist(0, 1)).abs() < 1e-12, "I1 -> I2");
    assert!((rested(298, 299) - 0.52075).abs() < 2e-5, "stem -> flank");
    assert!((rested(297, 298) - site_dist(STEM_I_SECOND.0, STEM_I_CLOSING.0)).abs() < 1e-12);
    for (_, _, r) in &rep.covalent_rested {
        assert!(*r > 0.45 && *r < 0.75, "a covalent rest of {r} nm");
    }

    // A loop without the flank context on either side appends nothing and says so.
    let bare: Pairs = pairs.iter().copied().filter(|&(a, _)| a == 10).collect();
    let (none, rep) =
        flank_edges("0_2", &kl, &bare, &have, &covalent, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty());
    assert_eq!(rep.n_flank_sites, 0);
    assert!(rep.skipped.is_some());
    // Even then the ten loop steps are rested: they are motif steps whatever the stems.
    assert_eq!(rep.covalent_rested.len(), 10);
    // A truncated loop is refused outright.
    let (none, rep) =
        flank_edges("0_3", &kl[..5], &pairs, &have, &covalent, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty() && rep.covalent_rested.is_empty());
    assert!(rep.skipped.as_deref().is_some_and(|s| s.contains("5 pairs")));
}
