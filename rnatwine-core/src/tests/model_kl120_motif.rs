use std::collections::HashSet;

use super::*;
use crate::model::helixfit::AFORM_R_BB_NM;
use crate::model::kissing_loop::{apply_template, split_template, template_span, KL_STEM_MAX_GAP};
use crate::units::{KL_TARGET_NM, K_KL_PHYSICAL};

type Pairs = Vec<(usize, usize)>;

/// A 7-bp loop in the deposit's own context: closing pair directly abutting the loop on
/// both sides, second stem pair present, `((((.......))))`.
fn layout() -> (Pairs, Pairs) {
    let kl: Pairs = (0..7).map(|k| (108 + k, 46 - k)).collect();
    let pairs = vec![(107, 115), (106, 116), (105, 117), (47, 39), (48, 38), (49, 37), (10, 300)];
    (kl, pairs)
}

#[test]
fn the_loop_template_spans_seven_pairs_and_cages_all_ninety_one() {
    assert_eq!(N_LOOP_EDGES, 91);
    assert_eq!(N_SITE_EDGES, 153);
    assert_eq!(N_SITES, 18);
    let t = loop_template();
    assert_eq!(t.len(), N_LOOP_EDGES);
    assert_eq!(template_span(&t), N_BP);
    let (rungs, rest) = split_template(&t);
    assert_eq!(rungs.len(), N_BP);
    assert_eq!(rest.len(), N_LOOP_EDGES - N_BP);
    // Every site pair appears exactly once.
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for e in &t {
        let (a, b) = (loop_site(e.a.0, e.a.1), loop_site(e.b.0, e.b.1));
        assert!(seen.insert((a.min(b), a.max(b))));
        assert!((e.rest_nm - site_dist(a, b)).abs() < 1e-12);
    }
    assert_eq!(seen.len(), N_LOOP_EDGES);
}

#[test]
fn the_motif_rung_is_wider_than_the_a_form_rung_and_than_the_six_bp_motifs() {
    // The deposit's kissing rung is wider than its own ordinary stem rung, and the
    // footing map carries that offset over: +0.18 A against the A-form ideal. Carried as
    // measured, not rounded to the ideal.
    let r = rung_nm();
    assert!((r - 1.0398).abs() < 1e-3, "{r}");
    assert!(r > KL_TARGET_NM, "motif rung {r} should exceed the A-form rung {KL_TARGET_NM}");
    assert!(r > crate::model::kl_motif::rung_nm(), "{r}");
    for k in 0..N_BP {
        let d = site_dist(k, N_BP + k);
        assert!((0.99..1.10).contains(&d), "rung {k} = {d}");
    }
}

#[test]
fn the_sites_sit_at_the_projects_own_duplex_radius() {
    // The footing map's whole job: the deposit's heavy-atom centres sit at 0.840 nm from
    // the helix axis, the project's coarse sites at 0.7553. Read here as the radius of
    // the loop sites about their own least-squares cylinder axis, which for a bent helix
    // is an upper bound rather than an identity.
    let c = centroid(&KL120_MOTIF_COM_SITES_NM[..N_LOOP]);
    let mean_r: f64 = KL120_MOTIF_COM_SITES_NM[..N_LOOP]
        .iter()
        .map(|p| {
            let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
        })
        .sum::<f64>()
        / N_LOOP as f64;
    assert!(mean_r < 1.4 * AFORM_R_BB_NM, "{mean_r}");
    assert!(mean_r > 0.9 * AFORM_R_BB_NM, "{mean_r}");
}

/// Centroid of a site block.
fn centroid(rows: &[[f64; 3]]) -> [f64; 3] {
    let n = rows.len() as f64;
    let mut m = [0.0; 3];
    for r in rows {
        for d in 0..3 {
            m[d] += r[d] / n;
        }
    }
    m
}

#[test]
fn both_halves_are_carried_because_the_interface_is_not_two_fold() {
    // Half I onto half J through the kissing pseudo-dyad. A true 2-fold would superpose
    // them; the deposit's rotation is nowhere near 180 deg and the residual is far above
    // the cage tolerance, so a half-template plus a derived transform cannot stand in.
    let h_i: Vec<[f64; 3]> = std::iter::once(STEM_I_CLOSING.0)
        .chain(0..N_BP)
        .chain([STEM_I_CLOSING.1])
        .map(ext_site)
        .collect();
    let h_j: Vec<[f64; 3]> = std::iter::once(STEM_J_CLOSING.1)
        .chain(N_BP..N_LOOP)
        .chain([STEM_J_CLOSING.0])
        .map(ext_site)
        .collect();
    let (rot, t) = crate::linalg::rigid_align(&h_i, &h_j);
    let sq: f64 = h_i
        .iter()
        .zip(&h_j)
        .map(|(p, q)| {
            let m = crate::linalg::mat_vec(&rot, *p);
            (0..3).map(|d| (m[d] + t[d] - q[d]).powi(2)).sum::<f64>()
        })
        .sum();
    let rmsd = (sq / h_i.len() as f64).sqrt();
    let tr = rot[0][0] + rot[1][1] + rot[2][2];
    let ang = ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees();
    assert!(rmsd > 0.1, "halves superpose to {rmsd} nm; they are not supposed to");
    assert!((40.0..130.0).contains(&ang), "pseudo-dyad rotation {ang} deg");
}

#[test]
fn the_cage_tolerances_stay_inside_the_ensembles_own_ceiling() {
    assert_eq!(KL120_MOTIF_TOL_NM.len(), N_SITE_EDGES);
    let max = KL120_MOTIF_TOL_NM.iter().copied().fold(0.0_f64, f64::max);
    assert!(max <= 0.111, "tolerance ceiling {max} nm");
    let mut sorted = KL120_MOTIF_TOL_NM;
    sorted.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    let med = sorted[N_SITE_EDGES / 2];
    assert!((med - KL120_MOTIF_TOL_MEDIAN_NM).abs() < 1e-5, "{med}");
    // The scale never stiffens above the closing stiffness, and softens where loose.
    let mut at_cap = 0;
    let mut min = 1.0_f64;
    for a in 0..N_SITES {
        for b in a + 1..N_SITES {
            assert_eq!(tol_index(a, b), tol_index(b, a));
            let s = k_scale(a, b);
            assert!(s <= 1.0 + 1e-12, "{a}-{b} scale {s}");
            at_cap += usize::from(s >= 1.0 - 1e-12);
            min = min.min(s);
        }
    }
    assert!(at_cap > 60 && at_cap < 100, "{at_cap} edges at the cap");
    assert!(min > 0.1 && min < 0.2, "softest scale {min}");
}

#[test]
fn the_register_template_has_fourteen_centred_rows() {
    let t = register_template();
    assert_eq!(t.len(), N_LOOP);
    for x in centroid(&t) {
        assert!(x.abs() < 1e-12);
    }
    for k in 0..N_BP {
        let (a, b) = (t[k], t[N_BP + k]);
        let d = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        assert!((d - site_dist(k, N_BP + k)).abs() < 1e-12);
    }
}

#[test]
fn the_twist_profile_is_the_rung_angles_of_the_baked_sites() {
    let pos = crate::geom::Positions::from_rows(&KL120_MOTIF_COM_SITES_NM[..N_LOOP]);
    let pairs: Vec<(usize, usize)> = (0..N_BP).map(|k| (k, N_BP + k)).collect();
    let tw = crate::model::kissing_loop::kl_geometry(&pos, &pairs).twist_deg;
    for (k, (a, b)) in tw.iter().zip(KL120_MOTIF_TWIST_DEG.iter()).enumerate() {
        assert!((a - b).abs() < 0.01, "rung {k}: {a} vs {b}");
    }
    assert_eq!(rung_angle_profile().len(), N_BP);
}

#[test]
fn the_weld_cage_reaches_one_closing_pair_a_side_and_no_flank() {
    let (kl, pairs) = layout();
    let mut have: HashSet<(usize, usize)> = HashSet::new();
    for e in apply_template(&kl, &loop_template(), K_KL_PHYSICAL).expect("7-bp") {
        have.insert((e.u.min(e.v), e.u.max(e.v)));
    }
    let (edges, rep) = weld_edges("0_1", &kl, &pairs, &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert_eq!(rep.motif, "KL120");
    assert_eq!((rep.n_stem_pairs_i, rep.n_stem_pairs_j, rep.n_branch_pairs), (1, 1, 0));
    assert_eq!(rep.skipped, None);
    assert_eq!(edges.len(), N_SITE_EDGES - N_LOOP_EDGES);
    assert_eq!(rep.n_edges, edges.len());
    // Closing pairs found by sequence: (107,115) for stem I, (47,39) for stem J.
    let s: HashSet<(usize, usize)> = edges.iter().map(|e| (e.u.min(e.v), e.u.max(e.v))).collect();
    assert!(s.contains(&(107, 115)) && s.contains(&(39, 47)));
    // Every weld edge carries a measured tolerance, so some are softened.
    assert!(edges.iter().any(|e| e.k < K_KL_PHYSICAL * 0.999));
    assert!(edges.iter().all(|e| e.k <= K_KL_PHYSICAL * (1.0 + 1e-12)));

    let (none, rep) = weld_edges("0_2", &kl[..6], &pairs, &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty());
    assert!(rep.skipped.expect("reason").contains("6 pairs"));
    let (none, rep) = weld_edges("0_3", &kl, &[], &have, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(none.is_empty());
    assert_eq!(rep.skipped.as_deref(), Some("no stem closing pair found on either side"));
}

#[test]
fn the_flank_cage_adds_nothing_and_says_why() {
    let (kl, pairs) = layout();
    let have: HashSet<(usize, usize)> = HashSet::new();
    let covalent: HashSet<(usize, usize)> =
        (100..120).map(|n| (n, n + 1)).chain((35..50).map(|n| (n, n + 1))).collect();
    let (edges, rep) =
        flank_edges("0_1", &kl, &pairs, &have, &covalent, K_KL_PHYSICAL, KL_STEM_MAX_GAP);
    assert!(edges.is_empty());
    assert_eq!(rep.motif, "KL120");
    assert_eq!(rep.n_flank_sites, 0);
    assert!(rep.skipped.expect("reason").contains("no unpaired flank"));
    // The covalent steps between two motif sites are still handed back to be rested.
    assert!(!rep.covalent_rested.is_empty());
    for &(u, v, rest) in &rep.covalent_rested {
        assert!(covalent.contains(&(u.min(v), u.max(v))));
        assert!(rest > 0.4 && rest < 1.0, "{u}-{v} rest {rest}");
    }
}
