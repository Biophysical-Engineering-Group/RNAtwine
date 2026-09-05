use super::*;

#[test]
fn the_monomer_library_has_four_bases_and_c1_at_the_origin() {
    let lib = rnalib().expect("shipped asset parses");
    assert_eq!(lib.len(), 4, "A, C, G, U");
    for (b, res) in &lib {
        let c1 = atom(res, "C1*").unwrap_or_else(|| panic!("{b} has C1*"));
        assert!(
            rnatwine_core::geom::norm(*c1) < 1e-12,
            "{b}: C1' must be AT the origin, that is what makes the helix \
                 recursion work; got {c1:?}"
        );
    }
    // Atom counts per base: A 22, C 20, G 23, U 20.
    assert_eq!(lib[&'A'].len(), 22);
    assert_eq!(lib[&'C'].len(), 20);
    assert_eq!(lib[&'G'].len(), 23);
    assert_eq!(lib[&'U'].len(), 20);
}

#[test]
fn the_full_library_parses_and_chain_k_is_sequence_threaded() {
    let var = library_variants(RNA_LIB_FULL_PDB).expect("shipped asset parses");
    let k = var.get(&'K').expect("chain K, the 180KL");
    // Residues 2-12 carry all four bases; 1 and 13 are single-type anchors.
    for rn in 2..=12 {
        assert_eq!(k[&rn].len(), 4, "chain K residue {rn} must offer all four base variants");
    }
    assert_eq!(k[&1].len(), 1);
    assert_eq!(k[&13].len(), 1);
    // The backbone is bit-identical across variants — that is the property
    // that lets one superposition serve every base choice.
    for rn in 2..=12 {
        let a = &k[&rn]["A"];
        for b in ["C", "G", "U"] {
            let o = &k[&rn][b];
            for (name, v) in a.iter().filter(|(n, _)| is_sugar(n)) {
                let w = atom(o, name).expect("variant shares the backbone");
                assert_eq!(v, w, "chain K {rn} {name} differs between A and {b}");
            }
        }
    }
}

#[test]
fn library_chains_keeps_file_order_and_the_first_variant() {
    let ch = library_chains(RNA_LIB_FULL_PDB, None).expect("parses");
    assert_eq!(ch[&'K'].len(), 13);
    assert_eq!(ch[&'T'].len(), 6);
    assert_eq!(ch[&'U'].len(), 6);
    assert_eq!(ch[&'V'].len(), 11);
    assert_eq!(ch[&'W'].len(), 4);
    // Selecting a base changes the ring at threaded positions and nothing else.
    let ka = library_chains(RNA_LIB_FULL_PDB, Some('A')).expect("parses");
    let kg = library_chains(RNA_LIB_FULL_PDB, Some('G')).expect("parses");
    let (ra, rg) = (&ka[&'K'][2], &kg[&'K'][2]);
    for (n, v) in ra.iter().filter(|(n, _)| is_sugar(n)) {
        assert_eq!(atom(rg, n), Some(v), "{n} must not move with the base choice");
    }
    assert!(atom(ra, "N9").is_some(), "an adenine has N9");
}

#[test]
fn prime_normalisation_is_an_involution_on_the_library() {
    for (_, res) in rnalib().expect("parses") {
        for (a, _) in res {
            assert_eq!(unprime(&prime(&a)), a);
        }
    }
}

#[test]
fn lib_base_defaults_to_a_rather_than_failing() {
    assert_eq!(lib_base('N'), 'A');
    assert_eq!(lib_base('K'), 'G');
    assert_eq!(lib_base('Y'), 'C');
    assert_eq!(lib_base('a'), 'A');
    assert_eq!(lib_base('?'), 'A');
}
