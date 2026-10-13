use super::*;
use rnatwine_core::solve::symmetry::rodrigues;

fn lib() -> BTreeMap<char, Residue> {
    crate::residues::rnalib().expect("library")
}

/// A rigid motion: `angle` degrees about `axis` through the origin, then `shift`.
fn moved(p: &[Vec3], axis: Vec3, angle: f64, shift: Vec3) -> Vec<Vec3> {
    let u = rnatwine_core::linalg::normalized(axis, 1e-12).expect("axis");
    let r = rodrigues(u, angle.to_radians());
    p.iter().map(|&v| xform(&r, shift, v)).collect()
}

#[test]
fn the_unit_dispatches_by_pair_count() {
    assert_eq!(KlUnitKind::of(6), KlUnitKind::Six);
    assert_eq!(KlUnitKind::of(7), KlUnitKind::Kl120);
    for n in [0, 4, 5, 8, 11] {
        assert_eq!(KlUnitKind::of(n), KlUnitKind::Fallback, "{n} pairs");
    }
    // A six-pair loop is the library unit's; only seven pairs register here.
    let six = KissingLoop::from_ranges("6", (20, 25), (60, 65), f64::NAN, 1.0);
    assert_eq!(six.pairs.len(), 6);
    assert!(kl120_register(&[], &six).is_none());
}

#[test]
fn the_asset_is_the_2bj2_core_in_motif_site_order() {
    let u = kl120_unit().expect("asset");
    assert_eq!((u.residues.len(), u.sites.len()), (N_SITES, N_SITES));
    // I1..I7 = A8..A14, J1..J7 = B13 down to B7, then (A7, A15), (B6, B14).
    let s: String = u.bases.iter().collect();
    assert_eq!(s, "GAUGGUUCUACCAAGCGC");
    let pairs =
        |a: char, b: char| matches!((a, b), ('G', 'C') | ('C', 'G') | ('A', 'U') | ('U', 'A'));
    for k in 0..N_BP {
        assert!(pairs(u.bases[k], u.bases[N_BP + k]), "rung {k}");
        let c1 = |s: usize| *atom(&u.residues[s], "C1'").expect("C1'");
        let d = dist(c1(k), c1(N_BP + k));
        assert!((10.0..=11.0).contains(&d), "rung {k}: C1'-C1' {d:.2} A");
    }
    assert!(pairs(u.bases[14], u.bases[15]) && pairs(u.bases[16], u.bases[17]));
    // Every residue has its whole backbone, and an oxRNA site within its own atoms.
    for (s, r) in u.residues.iter().enumerate() {
        for name in CORE_BACKBONE {
            assert!(atom(r, name).is_some(), "site {s} has no {name}");
        }
        let c1 = *atom(r, "C1'").expect("C1'");
        assert!(dist(c1, u.sites[s]) < 6.0, "site {s}");
    }
}

#[test]
fn a_seven_pair_loop_registers_its_loop_and_both_closing_pairs() {
    let kl = KissingLoop::from_ranges("1", (20, 26), (60, 66), f64::NAN, 1.0);
    assert_eq!(kl.pairs.first(), Some(&(20, 66)));
    let stems = [(19, 27), (18, 28), (59, 67), (58, 68)];
    let r = kl120_register(&stems, &kl).expect("registered");
    let want: Vec<usize> = (20..=26).chain((60..=66).rev()).chain([19, 27, 59, 67]).collect();
    assert_eq!(r.iter().map(|x| x.expect("site")).collect::<Vec<_>>(), want);
    // No stems: the loop registers with its closing sites unknown.
    let bare = kl120_register(&[], &kl).expect("registered");
    assert!(bare[..2 * N_BP].iter().all(Option::is_some));
    assert!(bare[2 * N_BP..].iter().all(Option::is_none));
}

#[test]
fn a_loop_at_the_unit_sites_is_written_as_the_unit_with_the_design_bases() {
    let (u, lib) = (kl120_unit().expect("asset"), lib());
    let reg: [Option<usize>; N_SITES] = std::array::from_fn(Some);
    let at = moved(&u.sites, [0.3, -0.5, 0.8], 73.0, [12.0, -4.0, 30.0]);
    // A design whose loop is the other way round: every base its partner's.
    let seq: Vec<char> = "CUACCAAGAUGGUUGCGC".chars().collect();
    let (got, rms, devs) = place_halves(&u, &reg, &at, &seq, &lib).expect("placed");
    assert!(rms[0] < 1e-6 && rms[1] < 1e-6, "{rms:?}");
    assert!(devs.iter().all(|&(_, d)| d < 1e-6));
    let rows: Vec<Residue> = (0..N_SITES).map(|s| got[&s].clone()).collect();
    let core = core_rms(&u, &rows).expect("backbone");
    assert!(core < 1e-6, "core rms {core}");
    for (s, r) in rows.iter().enumerate() {
        assert_eq!(crate::place::base_of(r), Some(seq[s]), "site {s}");
    }
    // The solved pose between the halves is kept: half J turned 8 degrees about its own
    // centroid is written so, and the core then reads that turn.
    let j: Vec<usize> = HALF_SITES[1].to_vec();
    let cj = rnatwine_core::linalg::mean(&j.iter().map(|&s| at[s]).collect::<Vec<_>>());
    let mut at2 = at.clone();
    let turned = moved(
        &j.iter().map(|&s| rnatwine_core::geom::sub(at[s], cj)).collect::<Vec<_>>(),
        [0.0, 0.0, 1.0],
        8.0,
        cj,
    );
    for (k, &s) in j.iter().enumerate() {
        at2[s] = turned[k];
    }
    let (got2, _, devs2) = place_halves(&u, &reg, &at2, &seq, &lib).expect("placed");
    assert!(devs2.iter().all(|&(_, d)| d < 1e-6), "each half lands on its own sites");
    let rows2: Vec<Residue> = (0..N_SITES).map(|s| got2[&s].clone()).collect();
    let core2 = core_rms(&u, &rows2).expect("backbone");
    assert!(core2 > 0.3 && core2 < 3.0, "core rms {core2}");
}

#[test]
fn a_loop_solved_at_the_motif_rest_is_written_as_the_2bj2_core() {
    let (u, lib) = (kl120_unit().expect("asset"), lib());
    let rest: Vec<Vec3> =
        KL120_MOTIF_COM_SITES_NM.iter().map(|p| [10.0 * p[0], 10.0 * p[1], 10.0 * p[2]]).collect();
    // The unit carries the motif's rest, superposed on the asset's own oxRNA sites...
    let ox: Vec<Vec3> = u
        .residues
        .iter()
        .zip(&u.bases)
        .map(|(r, &b)| crate::oxframe::fit(b, r).expect("frame").site)
        .collect();
    let (_, _, e) = kabsch(&rest, &ox);
    assert!(e < 1.0, "motif rest on the asset's oxRNA sites: {e:.3} A");
    // ...which sit closer across every loop pair: fitted on those, the halves would part.
    for k in 0..N_BP {
        assert!(dist(rest[k], rest[N_BP + k]) > dist(ox[k], ox[N_BP + k]), "rung {k}");
    }
    let reg: [Option<usize>; N_SITES] = std::array::from_fn(Some);
    let at = moved(&rest, [-0.2, 0.9, 0.1], -41.0, [3.0, 18.0, -7.0]);
    let (got, rms, _) = place_halves(&u, &reg, &at, &u.bases, &lib).expect("placed");
    assert!(rms[0] < 1e-6 && rms[1] < 1e-6, "{rms:?}");
    let rows: Vec<Residue> = (0..N_SITES).map(|s| got[&s].clone()).collect();
    let core = core_rms(&u, &rows).expect("backbone");
    assert!(core < 1e-6, "core rms {core}");
    for k in 0..N_BP {
        let c1 = |s: usize| *atom(&rows[s], "C1'").expect("C1'");
        let d = dist(c1(k), c1(N_BP + k));
        assert!((10.0..=11.0).contains(&d), "rung {k}: C1'-C1' {d:.2} A");
    }
}
