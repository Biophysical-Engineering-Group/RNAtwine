use super::*;

fn numbering(ids: &[(&str, i64, char)]) -> SourceNumbering {
    SourceNumbering {
        residues: ids
            .iter()
            .map(|&(c, n, i)| SourceResidue { chain: c.into(), number: n, icode: i })
            .collect(),
        ligands: Vec::new(),
    }
}

/// Three residues of two atoms each, as the writer lays them out.
const WRITTEN: &str = "TITLE     t
ATOM      1  P     G A   1       1.000   2.000   3.000  1.00  0.00           P
ATOM      2  C1'   G A   1       1.500   2.000   3.000  1.00  0.00           C
ATOM      3  P     A A   2       4.000   2.000   3.000  1.00  0.00           P
ATOM      4  C1'   A A   2       4.500   2.000   3.000  1.00  0.00           C
TER
ATOM      5  P     U B   3       7.000   2.000   3.000  1.00  0.00           P
ATOM      6  C1'   U B   3       7.500   2.000   3.000  1.00  0.00           C
TER
END
";

#[test]
fn origin_entries_read_chain_number_and_insertion_code() {
    assert_eq!(
        parse_origin("A:4000 G"),
        Some(SourceResidue { chain: "A".into(), number: 4000, icode: ' ' })
    );
    assert_eq!(
        parse_origin("AB:-3X U"),
        Some(SourceResidue { chain: "AB".into(), number: -3, icode: 'X' })
    );
    assert_eq!(parse_origin("config 7"), None);
}

#[test]
fn a_pdb_takes_the_input_numbering_and_keeps_its_coordinates() {
    let sn = numbering(&[("C", 4041, ' '), ("C", 4042, 'A'), ("D", 1, ' ')]);
    let (out, a) = renumber_pdb(WRITTEN, &sn, &[]).expect("renumbers");
    assert_eq!(a, Applied { copies: 1, n_residues: 3, n_ligands: 0, n_ligand_atoms: 0 });
    let atoms: Vec<&str> = out.lines().filter(|l| l.starts_with("ATOM")).collect();
    assert_eq!(&atoms[0][21..27], "C4041 ");
    assert_eq!(&atoms[3][21..27], "C4042A");
    assert_eq!(&atoms[5][21..27], "D   1 ");
    for (a, b) in atoms.iter().zip(WRITTEN.lines().filter(|l| l.starts_with("ATOM"))) {
        assert_eq!((&a[..21], &a[27..]), (&b[..21], &b[27..]), "only the identity columns change");
    }
}

#[test]
fn a_pdb_refuses_what_its_columns_cannot_hold_and_a_count_mismatch() {
    assert!(renumber_pdb(
        WRITTEN,
        &numbering(&[("AA", 1, ' '), ("A", 2, ' '), ("A", 3, ' ')]),
        &[]
    )
    .is_err());
    assert!(renumber_pdb(
        WRITTEN,
        &numbering(&[("A", 10_000, ' '), ("A", 2, ' '), ("A", 3, ' ')]),
        &[]
    )
    .is_err());
    assert!(renumber_pdb(WRITTEN, &numbering(&[("A", 1, ' '), ("A", 2, ' ')]), &[]).is_err());
}

#[test]
fn a_ligand_follows_its_pocket_rigidly() {
    // A pocket of four sites turned 90 degrees about z and moved: the ligand turns and moves
    // with it, keeping its distances to the pocket.
    let built =
        Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let turn = |v: [f64; 3]| [-v[1] + 2.0, v[0] - 1.0, v[2] + 0.5];
    let now = Positions::from_rows(&(0..4).map(|i| turn(built.row(i))).collect::<Vec<_>>());
    let lig = CarriedLigand {
        name: "LIG".into(),
        chain: "B".into(),
        number: 1,
        icode: ' ',
        atoms: vec![("C1".into(), "C".into(), [3.0, 4.0, 5.0])],
        pocket: vec![0, 1, 2, 3],
    };
    let got = carry(&[lig], &built, &now);
    // Sites are nm and atoms A: the turn's shift is 10x in A.
    let want = [-4.0 + 20.0, 3.0 - 10.0, 5.0 + 5.0];
    for k in 0..3 {
        assert!((got[0][0].2[k] - want[k]).abs() < 1e-9, "{:?} vs {want:?}", got[0][0].2);
    }
}

#[test]
fn ligands_are_appended_before_end_in_a_pdb_and_as_rows_in_an_mmcif() {
    let mut sn = numbering(&[("A", 1, ' '), ("A", 2, ' '), ("B", 3, ' ')]);
    sn.ligands.push(CarriedLigand {
        name: "ROS".into(),
        chain: "B".into(),
        number: 3000,
        icode: ' ',
        atoms: Vec::new(),
        pocket: Vec::new(),
    });
    let lig = vec![vec![("C1".to_string(), "C".to_string(), [1.0, 2.0, 3.0])]];
    let (pdb, a) = renumber_pdb(WRITTEN, &sn, &lig).expect("pdb");
    assert_eq!((a.n_ligands, a.n_ligand_atoms), (1, 1));
    let tail: Vec<&str> = pdb.lines().rev().take(3).collect();
    assert_eq!(tail[0], "END");
    assert!(tail[2].starts_with("HETATM    7  C1  ROS B3000"), "{:?}", tail[2]);
    let cif = "data_rnatwine\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n\
_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n\
_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_asym_id\n\
_atom_site.auth_seq_id\n_atom_site.pdbx_PDB_model_num\n\
ATOM 1 P P G 1 1 1 1.000 2.000 3.000 1.00 0.00 1 1 1\nATOM 2 P P A 1 1 2 4.000 2.000 3.000 1.00 0.00 1 2 1\n\
ATOM 3 P P U 2 1 3 7.000 2.000 3.000 1.00 0.00 2 3 1\n#\n";
    let (c, _) = renumber_cif(cif, &sn, &lig).expect("cif");
    let rows: Vec<Vec<&str>> = c
        .lines()
        .filter(|l| l.starts_with("ATOM") || l.starts_with("HETATM"))
        .map(|l| l.split_whitespace().collect())
        .collect();
    let n_cols = c.lines().filter(|l| l.starts_with("_atom_site.")).count();
    assert!(rows.iter().all(|r| r.len() == n_cols), "every row matches the header");
    assert_eq!((rows[2][13], rows[2][14], rows[2][15]), ("B", "3", "?"));
    assert_eq!((rows[3][0], rows[3][1], rows[3][13], rows[3][14]), ("HETATM", "4", "B", "3000"));
}

#[test]
fn a_translated_model_takes_its_ligands_along() {
    // The writer moved the model by (100, -200, 0.5) to fit the columns and said so.
    let shifted = WRITTEN.replacen(
        "TITLE     t\n",
        &format!("TITLE     t\n{} 100.000 -200.000 0.500 A\n", rnatwine_pdb::write::SHIFT_REMARK),
        1,
    );
    let mut sn = numbering(&[("A", 1, ' '), ("A", 2, ' '), ("B", 3, ' ')]);
    sn.ligands.push(CarriedLigand {
        name: "ROS".into(),
        chain: "L".into(),
        number: 1,
        icode: ' ',
        atoms: Vec::new(),
        pocket: Vec::new(),
    });
    let lig = vec![vec![("C1".to_string(), "C".to_string(), [1.0, 2.0, 3.0])]];
    let (out, _) = renumber_pdb(&shifted, &sn, &lig).expect("renumbers");
    let h = out.lines().find(|l| l.starts_with("HETATM")).expect("the ligand");
    let x: Vec<f64> =
        (0..3).map(|k| h[30 + 8 * k..38 + 8 * k].trim().parse().expect("number")).collect();
    assert_eq!(x, [101.0, -198.0, 3.5]);
    assert!(
        out.lines().any(|l| l.starts_with(rnatwine_pdb::write::SHIFT_REMARK)),
        "the remark stays"
    );
}

#[test]
fn a_design_imported_from_a_configuration_keeps_its_own_numbering() {
    // An oxRNA configuration's import names each nucleotide `config N`: nothing to restore.
    let dir = std::env::temp_dir().join(format!("rnatwine-sn-config-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let dat = dir.join("x.dat");
    std::fs::write(&dat, "t = 0\n").unwrap();
    std::fs::write(
        dir.join("x.import.toml"),
        "origin = [\"config 0\", \"config 1\", \"config 2\"]\n",
    )
    .unwrap();
    let sn = read(&dat).expect("reads");
    assert!(sn.residues.is_empty() && sn.ligands.is_empty());
    let out = dir.join("x_rebuild.pdb");
    std::fs::write(&out, WRITTEN).unwrap();
    let p = Positions::from_rows(&[[0.0; 3]; 3]);
    assert_eq!(
        apply(&out, std::slice::from_ref(&dat), &p, &p).expect("applies"),
        Applied::default()
    );
    assert_eq!(std::fs::read_to_string(&out).unwrap(), WRITTEN, "the export is left as written");
    // a manifest mixing both forms is still read as an input's numbering, and refused
    std::fs::write(dir.join("x.import.toml"), "origin = [\"config 0\", \"A:1 G\"]\n").unwrap();
    assert!(read(&dat).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// An import's `.dat` and manifest in `dir`: one nucleotide line per origin entry, its x
/// coordinate the entry's index plus `x0`.
fn imported(dir: &Path, stem: &str, origins: &[&str], x0: f64) -> PathBuf {
    let dat = dir.join(format!("{stem}.dat"));
    let mut t = String::from("t = 0\nb = 100 100 100\nE = 0 0 0\n");
    for k in 0..origins.len() {
        t.push_str(&format!("{} 0 0 1 0 0 0 0 1 0 0 0 0 0 0\n", x0 + k as f64));
    }
    std::fs::write(&dat, t).unwrap();
    let list: Vec<String> = origins.iter().map(|o| format!("{o:?}")).collect();
    std::fs::write(
        dir.join(format!("{stem}.import.toml")),
        format!("origin = [{}]\n", list.join(", ")),
    )
    .unwrap();
    dat
}

fn xs(text: &str) -> Vec<f64> {
    text.lines().skip(3).map(|l| l.split_whitespace().next().unwrap().parse().unwrap()).collect()
}

#[test]
fn a_configuration_maps_by_chain_residue_and_name_into_each_copy() {
    let dir = std::env::temp_dir().join(format!("rnatwine-map-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mono = imported(&dir, "mono", &["A:1 G", "A:2 C", "A:3 U"], 0.0);
    // the other import holds chain B first, then A, in its own order
    let dimer =
        imported(&dir, "dimer", &["B:1 G", "B:2 C", "B:3 U", "A:3 U", "A:1 G", "A:2 C"], 10.0);
    let (one, n1) = map_configuration(&mono, &dimer, &[]).unwrap();
    assert_eq!((n1, xs(&one)), (3, vec![14.0, 15.0, 13.0]), "chain A, in this design's order");
    let (two, n2) = map_configuration(&mono, &dimer, &["B".into(), "A".into()]).unwrap();
    assert_eq!((n2, xs(&two)), (6, vec![10.0, 11.0, 12.0, 14.0, 15.0, 13.0]));
    assert!(two.starts_with("t = 0\nb = 100 100 100\nE = 0 0 0\n"));
    // a modified residue matches its nucleotide
    let methylated = imported(&dir, "methylated", &["A:1 G", "A:2 5MC", "A:3 U"], 20.0);
    assert_eq!(xs(&map_configuration(&mono, &methylated, &[]).unwrap().0), vec![20.0, 21.0, 22.0]);
    // a residue of another nucleotide, and one missing, are refused with what failed
    let other = imported(&dir, "other", &["A:1 G", "A:2 A"], 0.0);
    let e = map_configuration(&mono, &other, &[]).unwrap_err().to_string();
    assert!(e.contains("A:2 is A there, C here") && e.contains("A:3 U not there"), "{e}");
    // configurations imported from oxRNA files have nothing to map by
    let conf = imported(&dir, "conf", &["config 0", "config 1", "config 2"], 0.0);
    assert!(map_configuration(&mono, &conf, &[]).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// [`WRITTEN`] twice over, as the writer lays out two copies of a three-residue design.
fn written_twice() -> String {
    let atoms: Vec<&str> = WRITTEN.lines().filter(|l| l.starts_with("ATOM")).collect();
    let mut t = String::from("TITLE     t\n");
    for copy in 0..2 {
        for (k, l) in atoms.iter().enumerate() {
            let res = 3 * copy + k / 2 + 1;
            t.push_str(&format!("{}{:>4}{}\n", &l[..22], res, &l[26..]));
        }
        t.push_str("TER\n");
    }
    t.push_str("END\n");
    t
}

#[test]
fn every_copy_is_numbered_on_chains_of_its_own_and_copy_0_keeps_the_inputs() {
    let mut one = numbering(&[("C", 41, ' '), ("C", 42, 'A'), ("A", 1, ' ')]);
    one.ligands.push(CarriedLigand {
        name: "MG".into(),
        chain: "C".into(),
        number: 101,
        icode: ' ',
        atoms: Vec::new(),
        pocket: vec![0, 1],
    });
    let three = one.for_copies(3);
    let ids: Vec<(String, i64, char)> =
        three.residues.iter().map(|r| (r.chain.clone(), r.number, r.icode)).collect();
    let want: Vec<(String, i64, char)> = [
        ("C", 41, ' '),
        ("C", 42, 'A'),
        ("A", 1, ' '),
        // The input's chains C and A are taken; the fresh IDs run B, D, E, F, ...
        ("B", 41, ' '),
        ("B", 42, 'A'),
        ("D", 1, ' '),
        ("E", 41, ' '),
        ("E", 42, 'A'),
        ("F", 1, ' '),
    ]
    .iter()
    .map(|&(c, n, i)| (c.to_string(), n, i))
    .collect();
    assert_eq!(ids, want);
    let ligs: Vec<(&str, &[usize])> =
        three.ligands.iter().map(|l| (l.chain.as_str(), l.pocket.as_slice())).collect();
    assert_eq!(ligs, vec![("C", &[0, 1][..]), ("B", &[3, 4][..]), ("E", &[6, 7][..])]);
    assert_eq!(one.for_copies(1), one, "one copy is the input's numbering");
    // Past the 62 one-character IDs the pool goes on in two letters, which only mmCIF holds.
    let used = std::collections::BTreeSet::new();
    let pool: Vec<String> = fresh_chains(&used).take(64).collect();
    assert_eq!((pool[61].as_str(), pool[62].as_str(), pool[63].as_str()), ("9", "AA", "AB"));
}

#[test]
fn an_assembly_export_is_renumbered_copy_by_copy_and_each_copy_carries_its_ligand() {
    let dir = std::env::temp_dir().join(format!("rnatwine-sn-copies-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let dat = imported(&dir, "x", &["C:41 G", "C:42A A", "A:1 U"], 0.0);
    std::fs::write(
        dir.join("x.import.toml"),
        "origin = [\"C:41 G\", \"C:42A A\", \"A:1 U\"]\n\n[[ligand]]\nname = \"MG\"\nchain = \"C\"\n\
         number = 101\ncarry_by = [0, 1, 2]\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("x.ligands.pdb"),
        "HETATM    1 MG    MG C 101       1.000   1.000   0.000  1.00  0.00          MG\n",
    )
    .unwrap();
    // Copy 0 where the import sat; copy 1 the same three sites moved 5 nm along x.
    let built = Positions::from_rows(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [5.0, 0.0, 0.0],
        [6.0, 0.0, 0.0],
        [5.0, 1.0, 0.0],
    ]);
    let out = dir.join("x_pair.pdb");
    std::fs::write(&out, written_twice()).unwrap();
    let a = apply(&out, &[dat.clone(), dat.clone()], &built, &built).expect("applies");
    assert_eq!((a.copies, a.n_residues, a.n_ligands), (2, 6, 2));
    let text = std::fs::read_to_string(&out).unwrap();
    let ids: Vec<&str> =
        text.lines().filter(|l| l.starts_with("ATOM")).map(|l| &l[21..27]).collect();
    assert_eq!(
        ids.iter().step_by(2).copied().collect::<Vec<_>>(),
        ["C  41 ", "C  42A", "A   1 ", "B  41 ", "B  42A", "D   1 "]
    );
    let mg: Vec<(String, f64)> = text
        .lines()
        .filter(|l| l.starts_with("HETATM"))
        .map(|l| (l[21..22].to_string(), l[30..38].trim().parse().unwrap()))
        .collect();
    // Each copy's ion sits in its own pocket: copy 1's 50 A on along x.
    assert_eq!(mg, vec![("C".to_string(), 1.0), ("B".to_string(), 51.0)]);
    // The one-copy path refuses the two-copy file, as before.
    std::fs::write(&out, written_twice()).unwrap();
    assert!(apply(&out, std::slice::from_ref(&dat), &built, &built).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn copies_of_two_imported_designs_are_numbered_each_from_its_own_manifest() {
    let dir = std::env::temp_dir().join(format!("rnatwine-sn-two-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // Copy 0: chain C, two residues; copy 1: chain C again, three (the longer design).
    let a = imported(&dir, "a", &["C:41 G", "C:42 A"], 0.0);
    let b = imported(&dir, "b", &["C:41 G", "C:42 A", "C:43 U"], 0.0);
    let written = "TITLE     t\n".to_string()
        + &(0..5)
            .map(|k| {
                format!(
                    "ATOM  {:>5}  P     G A{:>4}       1.000   2.000   3.000  1.00  0.00           P\n",
                    k + 1,
                    k + 1
                )
            })
            .collect::<String>()
        + "END\n";
    let out = dir.join("pair.pdb");
    std::fs::write(&out, &written).unwrap();
    let now = Positions::from_rows(&[[0.0; 3]; 5]);
    let applied = apply(&out, &[a.clone(), b.clone()], &now, &now).expect("applies");
    assert_eq!((applied.copies, applied.n_residues), (2, 5));
    let ids: Vec<String> = std::fs::read_to_string(&out)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("ATOM"))
        .map(|l| l[21..27].to_string())
        .collect();
    assert_eq!(ids, ["C  41 ", "C  42 ", "A  41 ", "A  42 ", "A  43 "]);
    // A copy whose design has no input numbering next to one that has is refused.
    let c = dir.join("c.dat");
    std::fs::copy(&a, &c).unwrap();
    std::fs::write(dir.join("c.import.toml"), "origin = [\"config 0\", \"config 1\"]\n").unwrap();
    std::fs::write(&out, &written).unwrap();
    assert!(apply(&out, &[c, b], &now, &now).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}
