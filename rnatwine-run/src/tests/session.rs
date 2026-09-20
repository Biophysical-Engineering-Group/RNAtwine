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
fn a_missing_top_or_forces_file_is_normal_and_a_missing_txt_is_not() {
    let d = scratch("notop");
    let dat = touch(&d, "plus2.dat");
    touch(&d, "plus2_forces.txt");
    touch(&d, "plus2.txt");
    // A design without a .top must load anyway.
    let f = DesignFiles::discover(&dat).expect("a missing .top is not an error");
    assert!(f.top.is_none());
    assert!(f.sequence().is_empty());

    // A missing forces file is ALSO normal now: it holds one mutual trap per base
    // pair, and `io::elastic_build::mutual_traps` derives that set from the `.txt`
    // dot-bracket instead. An export without it is complete.
    std::fs::remove_file(d.join("plus2_forces.txt")).expect("remove");
    let f = DesignFiles::discover(&dat).expect("a missing forces file is not an error");
    assert!(f.top.is_none());

    // The `.txt` is what cannot be missing: it carries both the pairing and the
    // pseudoknot block, so nothing can stand in for it.
    std::fs::remove_file(d.join("plus2.txt")).expect("remove");
    let e = DesignFiles::discover(&dat).expect_err("a missing .txt IS an error");
    let m = format!("{e}");
    assert!(m.contains(".txt"), "{m}");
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
        // The propagated walk is not the default, so the fixture carries no
        // `prop` row; `stack_runs` is one entry per coarse segment, unspanned.
        stack_prop: Vec::new(),
        stack_runs: vec![(11, 1), (22, 1)],
        stack_picks: Vec::new(),
        stack_fit: vec![rnatwine_pdb::place::StackFit {
            n_bp: 11,
            rms_straight: 0.88,
            rms_bent: 0.91,
            bend_deg: 21.5,
            phase_deg: 135.0,
        }],
        stack_chain: vec![rnatwine_pdb::place::StackChainFit {
            n_bp: 22,
            n_pieces: 2,
            n_bodies: 1,
            screw_rise_med: 2.81,
            screw_rise_p90: 3.10,
            screw_rise_max: 3.42,
            arc_excess_ang: 1.20,
            kink_max_deg: 8.0,
            n_kink: 0,
            rms_one_body: 1.24,
            turn_deg: 12.0,
            rms_c1: 0.94,
            rms_init: 1.31,
            max_dev_ang: 1.42,
            drift_first_ang: 1.05,
            drift_last_ang: 1.11,
            max_bend_deg: 21.5,
            n_at_bound: 0,
            nit: 7,
            nfev: 812,
            status: 0,
        }],
        stack_joins: vec![
            rnatwine_pdb::place::StackJoin {
                nt5: 10,
                broke: false,
                kink_deg: 3.1,
                screw_rise_ang: 2.82,
            },
            rnatwine_pdb::place::StackJoin {
                nt5: 33,
                broke: false,
                kink_deg: 4.4,
                screw_rise_ang: 2.79,
            },
        ],
        // The deposit benchmark this design is judged against: PDB 7PTL reads one
        // contact under 2.6 A, none under 2.2, closest 2.56 A.
        steric: rnatwine_pdb::steric::StericReport {
            n_atoms: 15337,
            n_residues: 720,
            n_near: 1,
            n_severe: 0,
            closest_ang: 2.56,
            by_role: std::collections::BTreeMap::from([(
                (rnatwine_pdb::steric::Role::CoaxialSeam, rnatwine_pdb::steric::Role::Helix),
                (1, 0),
            )]),
            pairs: Vec::new(),
        },
        angles: rnatwine_pdb::steric::AngleStats {
            n_steps: 20,
            n_declared: 20,
            median_deg: 5.0,
            p90_deg: 5.9,
            max_deg: 6.1,
            median_rms_deg: 2.3,
            per_step: Vec::new(),
        },
        // The deposit carries no relief pass, and neither does a legacy export.
        akl: rnatwine_pdb::akl_unit::AklReport::default(),
        relief: rnatwine_pdb::relief::off(),
        timings: rnatwine_pdb::export::ExportTimings::default(),
    };
    let l = s.line();
    for token in ["15337", "0.9638", "1.600", "26"] {
        assert!(l.contains(token), "{token} missing from {l:?}");
    }
    // The steric criteria travel with their densities and the closest approach: a
    // contact count alone does not compare two designs of different size.
    let st = s.steric_lines().join("\n");
    for token in ["720 residues", "1.4/1000", "closest 2.56", "median 5.0", "p90 5.9"] {
        assert!(st.contains(token), "{token} missing from {st:?}");
    }
    assert!(st.contains("steric relief: off"), "the pass's state must be stated: {st:?}");
    // The method counts travel with the seam defect count they explain.
    let c = s.crossover_line();
    for token in ["20", "prior 17", "rotation 2", "unreachable 1", "26 seam defects"] {
        assert!(c.contains(token), "{token} missing from {c:?}");
    }
    // The stack line carries the per-piece deviation, how the stack was cut,
    // and the breaks — the numbers that say whether a curved stack came out
    // continuous.
    let k = s.stack_line();
    for token in ["1 piece(s)", "0.91", "21.5", "1 stack(s) chained end to end", "0 join(s) broken"]
    {
        assert!(k.contains(token), "{token} missing from {k:?}");
    }
    // Three row kinds, one header, every row the same width.
    let csv = s.stack_fit_csv();
    let mut lines = csv.lines();
    let width = lines.next().expect("a header").matches(',').count();
    let mut kinds: Vec<&str> = Vec::new();
    for row in lines {
        assert_eq!(row.matches(',').count(), width, "ragged row {row:?}");
        kinds.push(row.split(',').next().expect("a kind"));
    }
    assert_eq!(kinds, ["piece", "stack", "join", "join"]);
}

#[test]
fn nanometres_become_angstrom_for_the_exporter() {
    let p = Positions::from_rows(&[[1.0, -2.5, 0.0]]);
    assert_eq!(to_angstrom(&p), vec![[10.0, -25.0, 0.0]]);
}

// ── the export validity key ─────────────────────────────────────────────────

fn key_fixture() -> ExportKey {
    ExportKey {
        solve: 7,
        design: "demo".into(),
        opts: rnatwine_pdb::ExportOptions::default(),
        flags: Flags::adopted(),
        seq: vec!['A', 'C', 'G', 'U'],
    }
}

#[test]
fn the_export_key_separates_every_field_it_claims_to_cover() {
    // Each field has to be load-bearing on its own: a key that ignores one of them
    // would let the Export button write a file the view does not describe.
    let base = key_fixture();
    let variants = [
        ExportKey { solve: 8, ..base.clone() },
        ExportKey { design: "other".into(), ..base.clone() },
        ExportKey {
            opts: rnatwine_pdb::ExportOptions {
                steric_relief: !base.opts.steric_relief,
                ..base.opts
            },
            ..base.clone()
        },
        ExportKey {
            flags: Flags { axis_bend: !base.flags.axis_bend, ..base.flags.clone() },
            ..base.clone()
        },
        ExportKey { seq: vec!['A', 'C', 'G', 'A'], ..base.clone() },
    ];
    for (i, v) in variants.iter().enumerate() {
        assert_ne!(&base, v, "variant {i} compares equal, so that field is not in the key");
    }
    assert_eq!(base, base.clone());
}

#[test]
fn the_export_options_a_run_implies_follow_its_flags_and_leave_the_two_test_knobs_alone() {
    let mut f = Flags::adopted();
    f.steric_relief = false;
    f.akl_unit = false;
    let o = export_options(&f);
    assert!(!o.steric_relief);
    assert!(!o.akl_unit);
    assert_eq!(o.crossover_unit, f.crossover_unit);
    assert_eq!(o.stack_fit, f.stack_fit);
    // RETRACTED and test-only respectively: neither is a modelling choice, so no flag
    // may reach them.
    assert!(!o.kl_relax_ends);
    assert!(!o.stack_axis_flip);
}

#[test]
fn the_view_and_the_exporter_ask_for_the_same_options() {
    // The defect this replaces: the view built atoms under `ExportOptions::default()`
    // while the file was written under the run's flags, so the two could differ before
    // any caching question arose.
    let mut f = Flags::adopted();
    f.steric_relief = false;
    assert_ne!(
        export_options(&f),
        rnatwine_pdb::ExportOptions::default(),
        "this test is only meaningful while the two can differ"
    );
}
