use super::*;
use crate::residues::atom;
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

/// Consecutive placed steps of the unit, as motif sites `(5', 3')`: the bulge strand A45-C49,
/// the hairpin G82-U85, and the stem steps G78-A79 and U87-C88.
const STEPS: [(usize, usize); 9] =
    [(0, 1), (1, 2), (2, 3), (3, 10), (7, 6), (6, 5), (5, 4), (14, 12), (13, 15)];

#[test]
fn the_asset_is_the_7jqq_interface_in_motif_site_order() {
    let u = hih_unit().expect("asset");
    assert_eq!((u.residues.len(), u.sites.len()), (N_SITES, N_SITES));
    let s: String = u.bases.iter().collect();
    assert_eq!(s, "AACCUUGGGCCGAUGC");
    let pairs =
        |a: char, b: char| matches!((a, b), ('G', 'C') | ('C', 'G') | ('A', 'U') | ('U', 'A'));
    for k in 0..N_BP {
        assert!(pairs(u.bases[k], u.bases[N_BP + k]), "rung {k}");
        let c1 = |s: usize| *atom(&u.residues[s], "C1'").expect("C1'");
        let d = dist(c1(k), c1(N_BP + k));
        assert!((9.5..=11.5).contains(&d), "rung {k}: C1'-C1' {d:.2} A");
    }
    for (a, b) in [hih_motif::B5, hih_motif::B3, hih_motif::L1, hih_motif::L2] {
        assert!(pairs(u.bases[a], u.bases[b]), "{a}-{b}");
    }
    // The deposited backbone is continuous across every step the unit places.
    for (a, b) in STEPS {
        let o3 = *atom(&u.residues[a], "O3'").expect("O3'");
        let p = *atom(&u.residues[b], "P").expect("P");
        assert!(dist(o3, p) < 2.0, "{a}->{b}: O3'-P {:.2} A", dist(o3, p));
    }
    for (s, r) in u.residues.iter().enumerate() {
        let c1 = *atom(r, "C1'").expect("C1'");
        assert!(dist(c1, u.sites[s]) < 6.0, "site {s}");
    }
}

#[test]
fn a_loop_registers_its_kissing_flank_and_stem_nucleotides_from_either_end() {
    // 7JQQ numbering as design indices: kissing A45-C48 with U85-G82.
    let kl = KissingLoop::from_ranges("1", (45, 48), (82, 85), f64::NAN, 1.0);
    let stems = [(38, 65), (39, 64), (49, 62), (50, 61), (78, 88), (79, 87), (77, 89)];
    let r = register_with(&stems, &kl, Strand::J).expect("registered");
    let want = [45, 46, 47, 48, 85, 84, 83, 82, 39, 64, 49, 62, 79, 87, 78, 88];
    assert_eq!(r.map(|x| x.expect("site")), want);
    let back = KissingLoop::from_ranges("1", (82, 85), (45, 48), f64::NAN, 1.0);
    assert_eq!(register_with(&stems, &back, Strand::I), Some(r));
    // Six pairs are not this unit's.
    let six = KissingLoop::from_ranges("6", (20, 25), (60, 65), f64::NAN, 1.0);
    assert!(register_with(&stems, &six, Strand::J).is_none());
}

#[test]
fn a_loop_at_the_unit_sites_is_written_as_the_deposit_with_the_design_bases() {
    let (u, lib) = (hih_unit().expect("asset"), lib());
    let reg: [Option<usize>; N_SITES] = std::array::from_fn(Some);
    let at = moved(&u.sites, [0.4, -0.2, 0.9], 57.0, [-6.0, 14.0, 22.0]);
    // A design of other letters: every kissing pair turned round, the flank pairs as GC.
    let seq: Vec<char> = "UUGGAACCCGCGUACG".chars().collect();
    let (got, rms, devs) = place_halves(&u, &reg, &at, &seq, &lib).expect("placed");
    assert!(rms[0] < 1e-6 && rms[1] < 1e-6, "{rms:?}");
    assert!(devs.iter().all(|&(_, d)| d < 1e-6));
    for s in 0..N_SITES {
        assert_eq!(crate::place::base_of(&got[&s]), Some(seq[s]), "site {s}");
    }
    for (a, b) in STEPS {
        let o3 = *atom(&got[&a], "O3'").expect("O3'");
        let p = *atom(&got[&b], "P").expect("P");
        assert!(dist(o3, p) <= 2.0, "seam {a}->{b}: O3'-P {:.2} A", dist(o3, p));
    }
    // Half J alone turned: each half still lands on its own sites.
    let j: Vec<usize> = HALF_SITES[1].to_vec();
    let cj = rnatwine_core::linalg::mean(&j.iter().map(|&s| at[s]).collect::<Vec<_>>());
    let turned = moved(
        &j.iter().map(|&s| rnatwine_core::geom::sub(at[s], cj)).collect::<Vec<_>>(),
        [0.0, 0.0, 1.0],
        10.0,
        cj,
    );
    let mut at2 = at.clone();
    for (k, &s) in j.iter().enumerate() {
        at2[s] = turned[k];
    }
    let (_, rms2, devs2) = place_halves(&u, &reg, &at2, &seq, &lib).expect("placed");
    assert!(rms2[1] < 1e-6 && devs2.iter().all(|&(_, d)| d < 1e-6));
}

/// A duplex with a 9-nt bulge whose last four nucleotides (9-12) kiss a 7-nt hairpin loop
/// (35-38), built as a case: the loop goes on the hih motif by context.
fn hih_case() -> (RelaxationCase, KissingLoop) {
    use rnatwine_core::io::elastic_build::Configuration;
    use rnatwine_core::io::pyfurnace_pk::PseudoknotFile;
    use rnatwine_core::model::build::{build_case_from, CaseInputs, CaseOptions};
    let db = "((((.........((((....))))))))((((.......))))";
    let n = db.len();
    let mut pairs = Vec::new();
    let mut open = Vec::new();
    for (i, c) in db.chars().enumerate() {
        match c {
            '(' => open.push(i),
            ')' => pairs.push((open.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    let kl = KissingLoop::from_ranges("1", (9, 12), (35, 38), -6.0, 1.0);
    pairs.extend(kl.pairs.iter().copied());
    pairs.sort_unstable();
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 * 0.6;
            [1.2 * t.cos(), 1.2 * t.sin(), 0.35 * i as f64]
        })
        .collect();
    let com = rnatwine_core::geom::Positions::from_rows(&rows);
    let inputs = CaseInputs {
        conf: Configuration {
            com: com.clone(),
            a1: com.clone(),
            a3: com,
            box_size: [100.0, 100.0, 100.0],
            time: 0.0,
        },
        pairs,
        pkf: PseudoknotFile {
            kissing_loops: vec![kl.clone()],
            sequence: Some("A".repeat(n)),
            structure: Some(db.to_string()),
            ..Default::default()
        },
        strands: rnatwine_core::model::Strands::single(n),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
        junction_kept: Vec::new(),
    };
    (build_case_from(&inputs, &CaseOptions::new()).expect("a hih loop by context"), kl)
}

#[test]
fn an_imported_loop_keeps_the_unit_whole_unless_every_site_still_sits_as_read() {
    let (case, kl) = hih_case();
    let reg = hih_register(&case, &kl).expect("on the hih motif");
    assert_eq!(
        reg.map(|x| x.expect("site")),
        [9, 10, 11, 12, 38, 37, 36, 35, 3, 25, 13, 24, 32, 40, 31, 41]
    );
    let placed: BTreeSet<usize> = reg.iter().flatten().copied().collect();
    let built: Vec<Vec3> = (0..44).map(|i| [i as f64, (i % 3) as f64, 0.5 * i as f64]).collect();
    assert!(cores_off_source(&case, &placed, &built, &built).is_empty(), "as read");
    let shifted: Vec<Vec3> = built.iter().map(|&p| [p[0] + 3.0, p[1] - 1.0, p[2] + 2.0]).collect();
    assert!(cores_off_source(&case, &placed, &built, &shifted).is_empty(), "moved rigidly");
    // The hairpin half 3 A off the bulge half, as a relax reshapes a loop: the whole unit stays,
    // the bulge half included.
    let mut bent = built.clone();
    for i in [31, 32, 35, 36, 37, 38, 40, 41] {
        bent[i][0] += 3.0;
    }
    assert_eq!(cores_off_source(&case, &placed, &built, &bent), placed);
    // A unit the pass did not place is not the input's to keep or give.
    assert!(cores_off_source(&case, &BTreeSet::new(), &built, &bent).is_empty());
}
