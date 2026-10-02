use super::*;

#[allow(clippy::too_many_arguments)] // one PDB column each
fn pdb_line(
    rec: &str,
    serial: usize,
    name: &str,
    alt: char,
    res: &str,
    chain: char,
    num: i64,
    x: Vec3,
    el: &str,
) -> String {
    format!(
        "{rec:<6}{serial:>5} {name:<4}{alt}{res:>3} {chain}{num:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {el:>2}",
        x[0], x[1], x[2]
    )
}

#[test]
fn a_pdb_reads_normalized_names_first_altloc_first_model_and_drops_water_and_hydrogen() {
    let lines = [
        pdb_line("ATOM", 1, "P", ' ', "G", 'A', 1, [1.0, 2.0, 3.0], "P"),
        pdb_line("ATOM", 2, "O1P", ' ', "G", 'A', 1, [1.5, 2.0, 3.0], "O"),
        pdb_line("ATOM", 3, "C1*", 'A', "G", 'A', 1, [4.0, 0.0, 0.0], "C"),
        pdb_line("ATOM", 4, "C1*", 'B', "G", 'A', 1, [9.0, 0.0, 0.0], "C"),
        pdb_line("ATOM", 5, "H1'", ' ', "G", 'A', 1, [4.5, 0.0, 0.0], "H"),
        pdb_line("HETATM", 6, "C1'", ' ', "PSU", 'A', 2, [5.0, 5.0, 5.0], "C"),
        pdb_line("HETATM", 7, "MG", ' ', "MG", 'A', 101, [0.0, 0.0, 9.0], "MG"),
        pdb_line("HETATM", 8, "O", ' ', "HOH", 'A', 201, [0.0, 9.0, 0.0], "O"),
        "ENDMDL".to_string(),
        pdb_line("ATOM", 9, "P", ' ', "C", 'A', 3, [0.0, 0.0, 0.0], "P"),
    ];
    let s = read_structure(&lines.join("\n")).expect("reads");
    assert_eq!(s.residues.len(), 2, "G1 and the pseudouridine; nothing after ENDMDL");
    let g = &s.residues[0];
    assert_eq!((g.base, g.id.number, g.id.chain.as_str()), ('G', 1, "A"));
    let names: Vec<&str> = g.atoms.iter().map(|(n, _)| n.as_str()).collect();
    assert_eq!(names, ["P", "OP1", "C1'"], "normalized, H dropped, altloc B dropped");
    assert_eq!(g.atoms[2].1, [4.0, 0.0, 0.0], "the first alternate location is the one kept");
    assert_eq!((s.residues[1].base, s.residues[1].id.name.as_str()), ('U', "PSU"));
    assert_eq!(s.ligands.len(), 1, "the ion is a ligand, the water is gone");
    assert_eq!(s.ligands[0].atoms[0].1, "MG");
    assert_eq!(s.modified.get("PSU"), Some(&('U', 1)), "the modified residues are counted by name");
    for want in ["hydrogen", "water", "alternate-location", "PSU read as its parent base"] {
        assert!(s.notes.iter().any(|n| n.contains(want)), "notes {:?} lack {want}", s.notes);
    }
}

#[test]
fn an_mmcif_reads_quoted_names_author_fields_and_the_first_model_only() {
    let text = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n_atom_site.label_atom_id\n\
        _atom_site.label_alt_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.auth_seq_id\n\
        _atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
        _atom_site.auth_asym_id\n_atom_site.pdbx_PDB_model_num\n\
        ATOM C \"C1'\" . A X 5 ? 1.0 2.0 3.0 B 1\n\
        ATOM O \"O3'\" . A X 5 ? 1.5 2.5 3.5 B 1\n\
        ATOM C \"C1'\" . U X 6 ? 7.0 8.0 9.0 B 1\n\
        ATOM C \"C1'\" . U X 6 ? 0.0 0.0 0.0 B 2\n#\n";
    let s = read_structure(text).expect("reads");
    assert_eq!(s.residues.len(), 2);
    assert_eq!(
        (s.residues[0].id.chain.as_str(), s.residues[0].id.number),
        ("B", 5),
        "author chain"
    );
    assert_eq!(s.residues[0].atoms[1].0, "O3'", "a quoted name keeps its prime");
    assert_eq!(s.residues[1].atoms, vec![("C1'".to_string(), [7.0, 8.0, 9.0])], "model 2 ignored");
}

#[test]
fn a_file_with_no_atoms_is_refused() {
    assert!(read_structure("HEADER nothing\nEND\n").is_err());
}

#[test]
fn quoted_tokens_close_only_before_whitespace() {
    assert_eq!(cif_tokens(r#"ATOM "O3'" 'it''s' x"#), ["ATOM", "O3'", "it''s", "x"]);
}

#[test]
fn a_residue_the_table_does_not_name_is_read_by_its_atoms() {
    let sugar = ["P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"];
    let make = |names: &[&str]| -> crate::residues::Residue {
        names.iter().enumerate().map(|(k, n)| ((*n).to_string(), [k as f64, 0.0, 0.0])).collect()
    };
    let with = |base: &[&str]| make(&[&sugar[..], base].concat());
    let pur = ["N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"];
    let pyr = ["N1", "C2", "O2", "N3", "C4", "C5", "C6"];
    assert_eq!(base_from_atoms(&with(&[&pur[..], &["N6"]].concat())), Some('A'));
    assert_eq!(base_from_atoms(&with(&[&pur[..], &["O6", "N2"]].concat())), Some('G'));
    assert_eq!(
        base_from_atoms(&with(&[&pyr[..], &["N4", "F2'"]].concat())),
        Some('C'),
        "a 2'-fluoro C"
    );
    assert_eq!(base_from_atoms(&with(&[&pyr[..], &["O4"]].concat())), Some('U'));
    // not nucleotides: an ion, a base with no sugar, a sugar not in the backbone
    assert_eq!(base_from_atoms(&make(&["MG"])), None);
    assert_eq!(base_from_atoms(&make(&[&pyr[..], &["O4"]].concat())), None);
    assert_eq!(
        base_from_atoms(&make(&[
            "C1'", "C4'", "O4'", "N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"
        ])),
        None
    );
}
