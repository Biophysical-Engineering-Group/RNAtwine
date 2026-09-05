use super::*;
use crate::residues::rnalib;

#[test]
fn a_base_ring_swap_keeps_the_sugar_and_lands_the_glycosidic_bond() {
    let lib = rnalib().expect("library");
    // Take a G monomer in prime notation and ask for a U.
    let g: Residue = lib[&'G'].iter().map(|(a, v)| (prime(a), *v)).collect();
    let u = swap_base_ring(&g, 'U', &lib).expect("swap");
    // Sugar untouched, bit for bit.
    for (a, v) in g.iter().filter(|(a, _)| is_sugar(a)) {
        assert_eq!(atom(&u, a), Some(v), "{a} moved");
    }
    // A uracil has N1 and no N9, and C1'-N1 is a real glycosidic bond.
    assert!(atom(&u, "N9").is_none(), "a pyrimidine must not carry N9");
    let b = dist(*atom(&u, "C1'").expect("C1'"), *atom(&u, "N1").expect("N1"));
    assert!((b - 1.47).abs() < 0.05, "C1'-N1 glycosidic bond {b:.3} A, want ~1.47");
}

#[test]
fn the_swap_preserves_the_callers_asterisk_notation() {
    let lib = rnalib().expect("library");
    let g = lib[&'G'].clone(); // asterisk form
    let a = swap_base_ring(&g, 'A', &lib).expect("swap");
    assert!(
        uses_asterisk(&a),
        "stack_atoms indexes C1* downstream; returning prime names raises there"
    );
}

#[test]
fn the_hairpin_motifs_are_continuous_and_close_at_the_generators_separation() {
    // Asserts continuity and closure of the hairpin motifs on both chains.
    let ch = crate::residues::library_chains(crate::residues::RNA_LIB_FULL_PDB, None)
        .expect("library parses");
    for (c, hi) in [('T', 1.78), ('U', 1.88)] {
        let rows = &ch[&c];
        assert_eq!(rows.len(), 6, "chain {c}: a 4-nt loop plus its closing pair");
        let mut lo_b = f64::INFINITY;
        let mut hi_b: f64 = 0.0;
        for w in rows.windows(2) {
            let (Some(o3), Some(p)) = (atom(&w[0], "O3'"), atom(&w[1], "P")) else {
                panic!("chain {c}: the motif backbone must be continuous");
            };
            let d = dist(*o3, *p);
            lo_b = lo_b.min(d);
            hi_b = hi_b.max(d);
        }
        assert!(
            (lo_b - 1.60).abs() < 0.02 && (hi_b - hi).abs() < 0.02,
            "chain {c}: O3'-P {lo_b:.2}-{hi_b:.2} A"
        );
        let cp = dist(*atom(&rows[0], "C1'").expect("C1'"), *atom(&rows[5], "C1'").expect("C1'"));
        assert!(
            (cp - 10.84).abs() < 0.01,
            "chain {c}: closing pair C1'-C1' {cp:.2} A, generator gives 10.856"
        );
    }
}

#[test]
fn contiguous_runs_splits_on_a_gap() {
    assert_eq!(contiguous_runs(&[3, 4, 5, 9, 10, 40]), vec![vec![3, 4, 5], vec![9, 10], vec![40]]);
    assert!(contiguous_runs(&[]).is_empty());
}

#[test]
fn the_oriented_axis_sign_follows_the_strand_not_the_svd() {
    let lib = rnalib().expect("library");
    let (a, b) = build_duplex(&lib, "GCGCAUGCAUG").expect("duplex");
    let cloud: Vec<Vec3> =
        a.iter().chain(b.iter().rev()).flat_map(|r| r.iter().map(|(_, v)| *v)).collect();
    let ax = oriented_axis(&cloud, &a).expect("axis");
    let along = sub(*atom(&a[a.len() - 1], "C1*").unwrap(), *atom(&a[0], "C1*").unwrap());
    assert!(
        dot(ax, along) > 0.0,
        "the axis must point 5'->3' along strand A, whatever the SVD returns"
    );
    assert!((norm(ax) - 1.0).abs() < 1e-12);
}
