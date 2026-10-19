use super::*;
use crate::geom::dist;

/// Axial stagger between the two strands of the synthetic loop, nm.
/// Zero stagger gives `diagA == diagB` exactly, carrying no register information.
const STAGGER_NM: f64 = 0.30;

/// A synthetic 6-bp KL duplex: two helical strands at radius `r`, twisting
/// `0.35 rad` per step, with strand `j` staggered `stagger` along the axis.
fn synthetic_kl_staggered(stagger: f64) -> (Positions, Vec<(usize, usize)>) {
    let n = 6;
    let rise = 0.51;
    let r = 0.5 * KL_TARGET_NM;
    let mut rows = Vec::new();
    // strand i: indices 0..6
    for k in 0..n {
        let th = 0.35 * k as f64;
        rows.push([-r * th.cos(), -r * th.sin(), rise * k as f64]);
    }
    // strand j: indices 6..12, paired with i at the same k, staggered in z
    for k in 0..n {
        let th = 0.35 * k as f64;
        rows.push([r * th.cos(), r * th.sin(), rise * k as f64 + stagger]);
    }
    let pos = Positions::from_rows(&rows);
    let pairs: Vec<(usize, usize)> = (0..n).map(|k| (k, n + k)).collect();
    (pos, pairs)
}

fn synthetic_kl() -> (Positions, Vec<(usize, usize)>) {
    synthetic_kl_staggered(STAGGER_NM)
}

#[test]
fn template_has_sixteen_entries_six_rungs_and_two_diagonal_families() {
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    assert_eq!(t.len(), 16, "6 rungs + 5 + 5 diagonals");
    let (rungs, diags) = split_template(&t);
    assert_eq!(rungs.len(), 6);
    assert_eq!(diags.len(), 10);
    // The two families must be interleaved A, B, A, B, ... in template order.
    for (n, d) in diags.iter().enumerate() {
        if n % 2 == 0 {
            assert_eq!(d.b.1, d.a.1 + 1, "family A is (i,k)-(j,k+1)");
        } else {
            assert_eq!(d.a.1, d.b.1 + 1, "family B is (i,k+1)-(j,k)");
        }
    }
}

#[test]
fn the_two_diagonal_families_differ_which_is_the_handedness() {
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    let (_, diags) = split_template(&t);
    let a: Vec<f64> = diags.iter().step_by(2).map(|d| d.rest_nm).collect();
    let b: Vec<f64> = diags.iter().skip(1).step_by(2).map(|d| d.rest_nm).collect();
    let mean_a = a.iter().sum::<f64>() / a.len() as f64;
    let mean_b = b.iter().sum::<f64>() / b.len() as f64;
    assert!(
        (mean_a - mean_b).abs() > 0.1,
        "diagonal families must differ; got {mean_a} vs {mean_b}. \
             A symmetric template has no chirality and leaves twist a free mode."
    );
}

#[test]
fn a_mirror_image_lifts_the_identical_template() {
    // A reflection is an isometry, so it preserves every pairwise distance and
    // `kl_template` cannot see it; the 16 constraints encode strand register, not handedness.
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    let mirrored =
        Positions::from_rows(&pos.rows().map(|r| [r[0], -r[1], r[2]]).collect::<Vec<_>>());
    let tm = kl_template(&mirrored, &kl);
    for (a, b) in t.iter().zip(&tm) {
        assert!((a.rest_nm - b.rest_nm).abs() < 1e-15);
    }
}

#[test]
fn the_diagonals_are_the_only_channel_that_carries_strand_stagger() {
    // Flip the sign of the axial stagger: rung lengths are unchanged, so a rungs-only
    // restraint can't tell the registers apart, while the two diagonal families exchange values.
    let (p_plus, kl) = synthetic_kl_staggered(STAGGER_NM);
    let (p_minus, _) = synthetic_kl_staggered(-STAGGER_NM);
    let (r_plus, d_plus) = split_template(&kl_template(&p_plus, &kl));
    let (r_minus, d_minus) = split_template(&kl_template(&p_minus, &kl));

    for (a, b) in r_plus.iter().zip(&r_minus) {
        assert!(
            (a.rest_nm - b.rest_nm).abs() < 1e-14,
            "rungs are blind to the stagger: {} vs {}",
            a.rest_nm,
            b.rest_nm
        );
    }
    for n in (0..d_plus.len()).step_by(2) {
        assert!(
            (d_plus[n].rest_nm - d_minus[n + 1].rest_nm).abs() < 1e-14,
            "flipping the stagger must swap family A entry {n} with family B"
        );
    }
    // With zero stagger the two families collapse onto each other, i.e. the
    // template carries no register information at all.
    let (p_flat, _) = synthetic_kl_staggered(0.0);
    let (_, d_flat) = split_template(&kl_template(&p_flat, &kl));
    for n in (0..d_flat.len()).step_by(2) {
        assert!((d_flat[n].rest_nm - d_flat[n + 1].rest_nm).abs() < 1e-14);
    }
}

#[test]
fn apply_template_resolves_sites_and_preserves_order() {
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    let e = apply_template_default(&kl, &t).unwrap();
    assert_eq!(e.len(), 16);
    for (n, ed) in e.iter().enumerate() {
        assert!((dist(pos.row(ed.u), pos.row(ed.v)) - t[n].rest_nm).abs() < 1e-12);
        assert_eq!(ed.k, K_KL_PHYSICAL);
    }
    // rung 0 must join fwd[0] with its antiparallel partner
    assert_eq!((e[0].u, e[0].v), kl[0]);
}

#[test]
fn apply_template_errors_when_the_loop_is_shorter_than_the_template() {
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    assert!(apply_template_default(&kl[..4], &t).is_err());
    // ...and succeeds once truncated, which is what a mixed-length design needs.
    let t4 = truncate_template(&t, 4).unwrap();
    assert_eq!(t4.len(), 4 + 3 + 3);
    assert!(apply_template_default(&kl[..4], &t4).is_ok());
}

#[test]
fn truncate_template_errors_when_nothing_survives() {
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    assert!(truncate_template(&t, 0).is_err());
}

#[test]
fn twist_error_is_zero_against_the_profile_the_loop_itself_measures() {
    let (pos, kl) = synthetic_kl();
    let g = kl_geometry(&pos, &kl);
    assert!(twist_error_with(&pos, &kl, &g.twist_deg).abs() < 1e-12);
    assert_eq!(g.twist_deg[0], 0.0, "rung 1 is the reference, so exactly 0");
    assert_eq!(g.pair_distances.len(), 6);
    assert_eq!(g.rise_i.len(), 5);
}

#[test]
fn twist_error_compares_only_the_overlapping_prefix() {
    let (pos, kl) = synthetic_kl();
    // A 4-bp loop scored against the 6-entry default uses 4 entries.
    let e4 = twist_error(&pos, &kl[..4]);
    let g4 = kl_geometry(&pos, &kl[..4]);
    let want: f64 =
        (0..4).map(|i| (g4.twist_deg[i] - KL_REFERENCE_TWIST_DEG[i]).powi(2)).sum::<f64>() / 4.0;
    assert!((e4 - want.sqrt()).abs() < 1e-12);
}

#[test]
fn openness_uses_the_max_gap_not_the_mean() {
    // A partially zipped loop: first pairs formed, last splayed. The mean
    // reports it closed; the max does not.
    let mut rows: Vec<Vec3> = Vec::new();
    for k in 0..6 {
        rows.push([0.0, 0.0, 0.51 * k as f64]);
    }
    for k in 0..6 {
        let gap = 1.0 + 0.28 * k as f64; // 1.00 .. 2.40 nm
        rows.push([gap, 0.0, 0.51 * k as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let kl: Vec<(usize, usize)> = (0..6).map(|k| (k, 6 + k)).collect();
    let g = kl_geometry(&pos, &kl);
    assert!(
        (g.mean_gap_nm() - KL_TARGET_NM).abs() < 0.72,
        "the mean is misleadingly close to target"
    );
    assert!(g.max_gap_nm() > 2.3, "the max sees the splayed end");
    assert!(g.spread_nm() > HINGE_SPREAD_NM);
    assert!(is_hinged(&pos, &kl), "closed at one end, splayed at the other");
}

#[test]
fn a_uniformly_open_loop_is_not_hinged() {
    // A uniformly open loop: closed at neither end, so not hinged.
    let mut rows: Vec<Vec3> = Vec::new();
    for k in 0..6 {
        rows.push([0.0, 0.0, 0.51 * k as f64]);
    }
    for k in 0..6 {
        rows.push([2.65 - 0.072 * k as f64, 0.0, 0.51 * k as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let kl: Vec<(usize, usize)> = (0..6).map(|k| (k, 6 + k)).collect();
    assert!((kl_geometry(&pos, &kl).spread_nm() - 0.36).abs() < 1e-9);
    assert!(!is_hinged(&pos, &kl));
}

#[test]
fn a_two_pair_loop_is_never_hinged() {
    let (pos, kl) = synthetic_kl();
    assert!(!is_hinged(&pos, &kl[..2]), "fewer than 3 pairs: Python returns False");
}

#[test]
fn template_is_connected_judges_rungs_only() {
    let (pos, kl) = synthetic_kl();
    let t = kl_template(&pos, &kl);
    assert!(template_is_connected(&pos, &kl, &t, PHASE_LOCK_TOL_NM));
    // Break a diagonal only, by rotating one strand about the rung axis: the
    // rungs still measure right, so the gate must still say connected.
    let mut rows: Vec<Vec3> = pos.rows().collect();
    for k in 0..6 {
        let r = rows[6 + k];
        rows[6 + k] = [r[0], r[1], r[2] + 0.0];
    }
    assert!(template_is_connected(&Positions::from_rows(&rows), &kl, &t, PHASE_LOCK_TOL_NM));
    // ...and a loop shorter than the rung span is not connected.
    assert!(!template_is_connected(&pos, &kl[..3], &t, PHASE_LOCK_TOL_NM));
}

#[test]
fn deposited_template_is_more_asymmetric_than_a_coarse_lift() {
    let t = kl_template_deposited(6);
    assert_eq!(t.len(), 16);
    let asym = KL_DEPOSITED_DIAG_A_NM - KL_DEPOSITED_DIAG_B_NM;
    assert!((asym - 0.579).abs() < 1e-9, "deposited asymmetry 0.579 nm");
    let (pos, kl) = synthetic_kl();
    let c = kl_template(&pos, &kl);
    let (_, cd) = split_template(&c);
    let coarse_asym = cd[0].rest_nm - cd[1].rest_nm;
    assert!(coarse_asym.abs() < asym, "the coarse lift is less asymmetric, i.e. underwound");
}

#[test]
fn median_matches_numpy_on_even_counts() {
    assert!((median(&mut [1.0, 2.0, 3.0, 4.0]) - 2.5).abs() < 1e-15);
    assert!((median(&mut [3.0, 1.0, 2.0]) - 2.0).abs() < 1e-15);
    assert!(median(&mut []).is_nan());
}

#[test]
fn mode_first_max_breaks_ties_toward_the_smaller_index() {
    assert_eq!(mode_first_max(&[3, 3, 7, 7]), 3);
    assert_eq!(mode_first_max(&[9, 4, 4]), 4);
}

#[test]
fn kl_formed_reports_gap_closed_and_register_wrong_as_not_formed() {
    // Every rung at target, twist profile flat: a distance test passes but the
    // metric must not.
    let mut rows: Vec<Vec3> = Vec::new();
    for k in 0..6 {
        rows.push([0.0, 0.0, 0.51 * k as f64]);
    }
    for k in 0..6 {
        rows.push([KL_TARGET_NM, 0.0, 0.51 * k as f64]);
    }
    let pos = Positions::from_rows(&rows);
    let kl = KissingLoop::from_ranges("x", (0, 5), (6, 11), f64::NAN, 1.0);
    // from_ranges pairs antiparallel, so rebuild the parallel list this
    // synthetic geometry describes.
    let mut flat = kl.clone();
    flat.pairs = (0..6).map(|k| (k, 6 + k)).collect();
    let rep = kl_formed_report(&pos, &pos, &[flat], &KL_REFERENCE_TWIST_DEG, 5.0);
    assert!((rep[0].mean_distance_ang - 10.222).abs() < 1e-9, "gap is at target");
    assert!(rep[0].twist_error_deg > 90.0, "but the register is flat");
    assert!(!rep[0].formed);
    assert_eq!(kl_formed_count(&rep), (0, 1));
}

/// Two duplexes, each with a nine-nucleotide bulge in its first strand whose middle four are
/// one half of a four-pair loop: `(((` G core AAAU `(((` then the partner strand closing all six
/// pairs, twice; the loop pairs core 1 with core 2. Bulge 1 is 3..=11 (core 4..=7), closed by
/// (2, 24) and (12, 23); bulge 2 is 30..=38 (core 31..=34), closed by (29, 51) and (39, 50).
fn akl_fixture() -> (Vec<(usize, usize)>, KissingLoop) {
    let mut pairs = Vec::new();
    for base in [0usize, 27] {
        for k in 0..3 {
            pairs.push((base + k, base + 26 - k));
            pairs.push((base + 12 + k, base + 23 - k));
        }
    }
    let kl = KissingLoop::from_ranges("a", (4, 7), (31, 34), 0.0, 0.0);
    pairs.extend(kl.pairs.iter().copied());
    (pairs, kl)
}

/// An arm's unit: its bulge, the two closing nucleotides either side, their two partners.
fn unit(bulge: std::ops::RangeInclusive<usize>, partners: [usize; 2]) -> Vec<usize> {
    let mut v: Vec<usize> = (bulge.start() - 1..=bulge.end() + 1).chain(partners).collect();
    v.sort_unstable();
    v
}

#[test]
fn an_alpha_kissing_loop_half_is_its_bulge_and_closing_pairs_open_or_closed() {
    let (pairs, kl) = akl_fixture();
    let n = 54;
    let units = akl_units(n, &pairs, std::slice::from_ref(&kl));
    assert_eq!(units, vec![unit(3..=11, [23, 24]), unit(30..=38, [50, 51])]);
    // Open (its pairs not in the design's list) or closed, the same units.
    let stems: Vec<(usize, usize)> =
        pairs.iter().copied().filter(|p| !kl.pairs.contains(p)).collect();
    assert_eq!(akl_units(n, &stems, std::slice::from_ref(&kl)), units);
    // A six-pair loop is not an alpha kissing loop.
    let six = KissingLoop::from_ranges("s", (3, 8), (30, 35), 0.0, 0.0);
    assert!(akl_units(n, &stems, &[six]).is_empty());
}

#[test]
fn the_half_braces_hold_each_alpha_arm_whole_with_nothing_released() {
    let (pairs, kl) = akl_fixture();
    let n = 54;
    let rows: Vec<[f64; 3]> =
        (0..n).map(|i| [0.6 * i as f64, (i % 3) as f64, 0.2 * (i % 5) as f64]).collect();
    let pos = Positions::from_rows(&rows);
    // One edge, so the model builds; the braces are counted on their own.
    let mut model =
        ElasticModel::new(pos.clone(), vec![(0, 1)], &[1.0], None, Vec::new(), &[], None)
            .expect("model");
    let loops = std::slice::from_ref(&kl);
    let rep = add_kl_half_rigid(
        &mut model,
        &pos,
        &pairs,
        loops,
        &[],
        1.0,
        1.5,
        true,
        true,
        &BTreeSet::new(),
    );
    // Two units of thirteen: 78 braces each, none released as flank.
    assert_eq!((rep.n_edges, rep.n_flank_released), (2 * 78, 0));
}

#[test]
fn a_four_pair_half_outside_the_bulge_shape_gives_no_unit() {
    let (pairs, a) = akl_fixture();
    let stems: Vec<(usize, usize)> =
        pairs.iter().copied().filter(|p| !a.pairs.contains(p)).collect();
    // Core one nucleotide further 3': two unpaired 5' of it, three 3'. The other half fits.
    let off = KissingLoop::from_ranges("b", (5, 8), (31, 34), 0.0, 0.0);
    assert_eq!(akl_units(54, &stems, &[off]), vec![unit(30..=38, [50, 51])]);
    // The same bulge closed as a hairpin (its flanking nucleotides paired to each other).
    let hairpin: Vec<(usize, usize)> = vec![(0, 14), (1, 13), (2, 12)];
    let kl = KissingLoop::from_ranges("h", (4, 7), (31, 34), 0.0, 0.0);
    assert!(akl_units(54, &hairpin, &[kl]).is_empty());
}

#[test]
fn a_half_declared_alpha_site_is_braced_as_an_arm_and_listed_once_when_a_loop_holds_it() {
    let (pairs, kl) = akl_fixture();
    let stems: Vec<(usize, usize)> =
        pairs.iter().copied().filter(|p| !kl.pairs.contains(p)).collect();
    // Core 1 declared on one side only, with no loop: braced as the declared loop's half is.
    assert_eq!(akl_arm_units(54, &stems, &[], &[(4, 7)]), vec![unit(3..=11, [23, 24])]);
    // The same core also held by a loop (a site joined through it): one unit, not two.
    let both = akl_arm_units(54, &pairs, std::slice::from_ref(&kl), &[(4, 7), (31, 34)]);
    assert_eq!(both, vec![unit(3..=11, [23, 24]), unit(30..=38, [50, 51])]);
    // A core outside the bulge shape gives nothing.
    assert!(akl_arm_units(54, &stems, &[], &[(5, 8)]).is_empty());
}

#[test]
fn the_half_braces_hold_a_half_declared_alpha_arm_whole() {
    let (pairs, kl) = akl_fixture();
    let stems: Vec<(usize, usize)> =
        pairs.iter().copied().filter(|p| !kl.pairs.contains(p)).collect();
    let n = 54;
    let rows: Vec<[f64; 3]> =
        (0..n).map(|i| [0.6 * i as f64, (i % 3) as f64, 0.2 * (i % 5) as f64]).collect();
    let pos = Positions::from_rows(&rows);
    let mut model =
        ElasticModel::new(pos.clone(), vec![(0, 1)], &[1.0], None, Vec::new(), &[], None)
            .expect("model");
    // No loop at all: the two cores are half-declared sites, each one arm of thirteen.
    let rep = add_kl_half_rigid(
        &mut model,
        &pos,
        &stems,
        &[],
        &[(4, 7), (31, 34)],
        1.0,
        1.5,
        true,
        true,
        &BTreeSet::new(),
    );
    assert_eq!((rep.n_edges, rep.n_flank_released), (2 * 78, 0));
}

#[test]
fn a_half_declared_site_is_listed_on_every_copy_and_only_as_a_four_nucleotide_core() {
    use crate::io::pyfurnace_pk::{UnpairedKl, UnpairedKlClass};
    let site = |key: &str, range| UnpairedKl {
        key: key.into(),
        range: Some(range),
        class: UnpairedKlClass::External,
        seq_match: None,
    };
    let unpaired = vec![site("sc", (76, 79)), site("long", (10, 18))];
    assert_eq!(akl_site_cores(&unpaired, 1, 0), vec![(76, 79)]);
    assert_eq!(akl_site_cores(&unpaired, 3, 344), vec![(76, 79), (420, 423), (764, 767)]);
}

#[test]
fn the_bulge_rest_retarget_shortens_an_over_stretched_step_and_never_lengthens_one() {
    // One KL-unit run of six nucleotides, five backbone steps. The leading steps from each end
    // are proposed 0.70 / 0.83 nm: step 0-1 drawn 0.85 (shortened to 0.70), step 1-2 drawn 0.80
    // (under its 0.83 target: kept), step 4-5 drawn 0.86 (shortened), step 3-4 drawn 0.50 (under
    // `BULGE_REST_MIN_NM`: not a bulge step, skipped).
    let rows: Vec<[f64; 3]> = (0..6).map(|i| [0.6 * f64::from(i), 0.0, 0.0]).collect();
    let pos = Positions::from_rows(&rows);
    let edges: Vec<(usize, usize)> = (0..5).map(|i| (i, i + 1)).collect();
    let drawn = vec![0.85, 0.80, 0.50, 0.50, 0.86];
    let mut m = crate::solve::elastic::ElasticModel::new(
        pos,
        edges,
        &[100.0],
        Some(drawn.clone()),
        Vec::new(),
        &[1.0],
        None,
    )
    .expect("a model");
    let recs = correct_bulge_rest(&mut m, &[vec![0, 1, 2, 3, 4, 5]], &BTreeSet::new());
    let got: Vec<(usize, usize, f64)> = recs.iter().map(|r| (r.u, r.v, r.after_nm)).collect();
    assert_eq!(got, vec![(0, 1, BULGE_REST_SHORT_NM), (4, 5, BULGE_REST_SHORT_NM)]);
    assert!(recs.iter().all(|r| r.after_nm < r.before_nm), "every retarget shortens");
    assert_eq!(m.stretch.rest_len[1], 0.80, "drawn under its target: kept");
    assert_eq!(m.stretch.rest_len[3], 0.50);
    // Idempotent: a second pass finds nothing over-stretched.
    assert!(correct_bulge_rest(&mut m, &[vec![0, 1, 2, 3, 4, 5]], &BTreeSet::new()).is_empty());
}
