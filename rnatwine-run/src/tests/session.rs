use super::*;

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine_session_{name}"));
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

fn touch(dir: &Path, name: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, b"x").expect("write");
    p
}

#[test]
fn picking_any_sibling_finds_the_whole_triple() {
    let d = scratch("siblings");
    let dat = touch(&d, "demo.dat");
    let forces = touch(&d, "demo_forces.txt");
    let txt = touch(&d, "demo.txt");
    let top = touch(&d, "demo.top");
    // All four entry points must agree.
    for pick in [&dat, &forces, &txt, &top] {
        let f = DesignFiles::discover(pick).expect("discover");
        assert_eq!(f.name, "demo");
        assert_eq!(f.dat, dat);
        assert_eq!(f.forces, forces);
        assert_eq!(f.txt, txt, "picked {}", pick.display());
        assert_eq!(f.top.as_ref(), Some(&top));
    }
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_forces_pick_is_not_mistaken_for_the_structure_txt() {
    // Both end in `.txt`; the `_forces` suffix disambiguates. Get this
    // wrong and the stem becomes "demo_forces", which finds nothing.
    let d = scratch("forcespick");
    touch(&d, "demo.dat");
    let forces = touch(&d, "demo_forces.txt");
    touch(&d, "demo.txt");
    let f = DesignFiles::discover(&forces).expect("discover");
    assert_eq!(f.name, "demo");
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_missing_top_is_normal_and_a_missing_triple_member_is_not() {
    let d = scratch("notop");
    let dat = touch(&d, "plus2.dat");
    touch(&d, "plus2_forces.txt");
    touch(&d, "plus2.txt");
    // A design without a .top must load anyway.
    let f = DesignFiles::discover(&dat).expect("a missing .top is not an error");
    assert!(f.top.is_none());
    assert!(f.sequence().is_empty());

    std::fs::remove_file(d.join("plus2_forces.txt")).expect("remove");
    let e = DesignFiles::discover(&dat).expect_err("a missing forces file IS an error");
    let m = format!("{e}");
    assert!(m.contains("_forces.txt"), "{m}");
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn every_missing_file_is_named_at_once_not_just_the_first() {
    let d = scratch("allmissing");
    let dat = d.join("ghost.dat");
    let e = DesignFiles::discover(&dat).expect_err("nothing exists");
    let m = format!("{e}");
    assert!(m.contains(".dat") && m.contains("_forces.txt") && m.contains(".txt"), "{m}");
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn the_export_summary_line_carries_all_four_numbers() {
    // A torn backbone has the same atom count as a correct structure, so the
    // atom count must never travel alone.
    let s = ExportSummary {
        n_atoms: 15337,
        in_tolerance: 0.9638,
        median_o3p_ang: 1.600,
        n_defects: 26,
        seq_source: "from the .top".into(),
        crossover_steps: (20, 17, 2, 1),
        crossover_notes: Vec::new(),
    };
    let l = s.line();
    for token in ["15337", "0.9638", "1.600", "26"] {
        assert!(l.contains(token), "{token} missing from {l:?}");
    }
    // The method counts travel with the seam defect count they explain.
    let c = s.crossover_line();
    for token in ["20", "prior 17", "rotation 2", "unreachable 1", "26 seam defects"] {
        assert!(c.contains(token), "{token} missing from {c:?}");
    }
}

#[test]
fn nanometres_become_angstrom_for_the_exporter() {
    let p = Positions::from_rows(&[[1.0, -2.5, 0.0]]);
    assert_eq!(to_angstrom(&p), vec![[10.0, -25.0, 0.0]]);
}
