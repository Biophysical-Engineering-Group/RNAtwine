use super::*;

/// Every bond in the table must be a plausible covalent distance in the
/// ideal monomer. A typo in a name pair — `C4'` where `C4` was meant —
/// would show up here as a 4 A "bond", not as a subtly wrong picture.
#[test]
fn every_table_entry_is_a_covalent_distance_in_the_ideal_monomer() {
    let lib = residues::rnalib().expect("the embedded monomer library");
    let mut checked = 0usize;
    for base in ['A', 'C', 'G', 'U'] {
        let res = residues::monomer_primed(&lib, base).expect("monomer");
        for (a, b) in BondTable::for_base(base) {
            let (Some(pa), Some(pb)) =
                (residues::atom_either(&res, a), residues::atom_either(&res, b))
            else {
                panic!("{base}: bond {a}-{b} names an atom the library does not have");
            };
            let d = ((pa[0] - pb[0]).powi(2) + (pa[1] - pb[1]).powi(2) + (pa[2] - pb[2]).powi(2))
                .sqrt();
            assert!((1.15..=1.85).contains(&d), "{base}: {a}-{b} is {d:.3} A, not a covalent bond");
            checked += 1;
        }
    }
    // 12 backbone + ring + exocyclic, over four bases.
    assert_eq!(checked, 4 * 12 + 2 * 11 + 2 * 7 + 1 + 2 + 2 + 2);
}

/// The table must reach every atom the library has: an atom with no bond
/// renders as a floating ball, which reads as a modeling error.
#[test]
fn no_library_atom_is_left_unbonded() {
    let lib = residues::rnalib().expect("library");
    for base in ['A', 'C', 'G', 'U'] {
        let res = residues::monomer_primed(&lib, base).expect("monomer");
        let table = BondTable::for_base(base);
        for (name, _) in &res {
            let n = residues::prime(name);
            // O3' of the previous residue supplies P's fourth bond; the
            // monomer's own P is bonded to O1P/O2P/O5' here.
            let touched =
                table.iter().any(|(a, b)| residues::prime(a) == n || residues::prime(b) == n);
            assert!(touched, "{base}: atom {n} has no bond in the table");
        }
    }
}

#[test]
fn elements_come_from_the_leading_symbol_of_the_atom_name() {
    assert_eq!(element_of("P"), Element::P);
    assert_eq!(element_of("O1P"), Element::O);
    assert_eq!(element_of("C5'"), Element::C);
    assert_eq!(element_of("N7"), Element::N);
    assert_eq!(element_of(" O3*"), Element::O);
}

fn synthetic_residue(x: f64) -> Residue {
    vec![
        ("P".into(), [x, 0.0, 0.0]),
        ("O1P".into(), [x, 1.5, 0.0]),
        ("O5'".into(), [x + 1.6, 0.0, 0.0]),
        ("C5'".into(), [x + 3.0, 0.0, 0.0]),
        ("O3'".into(), [x + 4.0, 0.0, 0.0]),
    ]
}

#[test]
fn atoms_carry_the_coarse_residue_index_and_nanometre_positions() {
    let mut placed = BTreeMap::new();
    placed.insert(3usize, synthetic_residue(0.0));
    placed.insert(4usize, synthetic_residue(5.5));
    let seq = vec!['G'; 8];
    let b = assemble(&placed, &seq, 8, SequenceSource::AllG);
    // Residue indices are the map's keys, NOT 0-based positions in it.
    assert!(b.structure.atoms.iter().take(5).all(|a| a.residue == 3));
    assert!(b.structure.atoms.iter().skip(5).all(|a| a.residue == 4));
    assert!(b.structure.residues_within(8));
    // Angstrom in, nm out.
    assert!((b.structure.atoms[0].pos[0] - 0.0).abs() < 1e-6);
    assert!((b.structure.atoms[2].pos[0] - 0.16).abs() < 1e-6, "O5' should be at 0.16 nm");
    assert_eq!(b.n_unplaced, 6);
}

#[test]
fn a_torn_backbone_leaves_a_gap_and_the_gap_is_counted() {
    // Residue 0's O3' at 4.0 A, residue 1's P at 5.5 A: a 1.5 A step, bonded.
    let mut ok = BTreeMap::new();
    ok.insert(0usize, synthetic_residue(0.0));
    ok.insert(1usize, synthetic_residue(5.5));
    let seq = vec!['G'; 2];
    let joined = assemble(&ok, &seq, 2, SequenceSource::AllG);
    assert_eq!(joined.n_backbone_gaps, 0);

    // Push the second residue far away: no bond, and the gap is reported.
    let mut torn = BTreeMap::new();
    torn.insert(0usize, synthetic_residue(0.0));
    torn.insert(1usize, synthetic_residue(20.0));
    let broken = assemble(&torn, &seq, 2, SequenceSource::AllG);
    assert_eq!(broken.n_backbone_gaps, 1, "a torn step must be counted");
    assert_eq!(
        broken.structure.bonds.len(),
        joined.structure.bonds.len() - 1,
        "the torn step must not be drawn as a long stick"
    );
}

#[test]
fn a_jump_in_the_index_sequence_is_a_strand_break_not_a_torn_bond() {
    // Residues 0 and 7 are not adjacent in the design, so a large separation
    // between them is a strand boundary and must not be charged as a defect.
    let mut placed = BTreeMap::new();
    placed.insert(0usize, synthetic_residue(0.0));
    placed.insert(7usize, synthetic_residue(50.0));
    let seq = vec!['G'; 8];
    let b = assemble(&placed, &seq, 8, SequenceSource::AllG);
    assert_eq!(b.n_backbone_gaps, 0);
}

/// The atoms half of the seam check; the drawability half lives in
/// `rnatwine-app/tests/atom_seam.rs` under the same test function name.
#[test]
fn the_seam_the_renderer_declared_is_now_implemented() {
    let mut placed = BTreeMap::new();
    placed.insert(0usize, synthetic_residue(0.0));
    let src = PdbAtomSource::new(assemble(&placed, &['G'], 1, SequenceSource::AllG).structure);
    let s = src.atoms().expect("atoms");
    assert_eq!(s.n_residues(), 1);
    assert!(!s.atoms.is_empty(), "the wired source must produce atoms");
}

#[test]
fn phosphate_oxygens_are_bonded_whichever_convention_names_them() {
    // The placement templates write `OP1`/`OP2`; the library `O1P`/`O2P`.
    for (op1, op2) in [("OP1", "OP2"), ("O1P", "O2P")] {
        let res: Residue = vec![
            ("P".into(), [0.0, 0.0, 0.0]),
            (op1.into(), [0.0, 1.5, 0.0]),
            (op2.into(), [0.0, -1.5, 0.0]),
            ("O5*".into(), [1.6, 0.0, 0.0]),
        ];
        let placed: BTreeMap<usize, Residue> = [(0, res)].into_iter().collect();
        let b = assemble(&placed, &['A'], 1, SequenceSource::AllG);
        let bonded: std::collections::BTreeSet<u32> =
            b.structure.bonds.iter().flat_map(|&(x, y)| [x, y]).collect();
        assert_eq!(bonded.len(), 4, "{op1}/{op2}: every atom bonded, {:?}", b.structure.bonds);
    }
}
