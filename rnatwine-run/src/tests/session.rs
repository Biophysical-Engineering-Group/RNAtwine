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
        placement_census: vec![("stacks", 22), ("linkers", 11)],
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
        kl_units: Vec::new(),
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
                ..base.opts.clone()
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

// ── growing an assembly one unit at a time ───────────────────────────────

#[test]
fn a_unit_placed_clear_of_the_structure_reads_no_overlap() {
    // The accessibility test: zero means the unit can go there without starting inside
    // what is already built.
    let existing = Positions::from_rows(&[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]);
    let clear = [[20.0, 0.0, 0.0], [20.5, 0.0, 0.0]];
    assert_eq!(crate::session::overlap_count(&existing, &clear), 0);
}

#[test]
fn a_unit_placed_inside_the_structure_counts_each_buried_nucleotide() {
    // Counted per NUCLEOTIDE of the new unit rather than per pair: what matters is how
    // much of the unit is buried, and one blocking neighbour buries a nucleotide.
    let existing = Positions::from_rows(&[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]);
    let on_top = [[0.0, 0.0, 0.0], [0.1, 0.0, 0.0], [30.0, 0.0, 0.0]];
    assert_eq!(crate::session::overlap_count(&existing, &on_top), 2);
}

#[test]
fn accessibility_uses_the_reports_own_clash_distance() {
    // Reusing the report's constant rather than inventing a radius: a placement the
    // report would call a clash is a placement growth refuses.
    let c = rnatwine_core::analysis::report::CLASH_CUTOFF_NM;
    let existing = Positions::from_rows(&[[0.0, 0.0, 0.0]]);
    assert_eq!(crate::session::overlap_count(&existing, &[[c * 0.99, 0.0, 0.0]]), 1);
    assert_eq!(crate::session::overlap_count(&existing, &[[c * 1.01, 0.0, 0.0]]), 0);
}

#[test]
fn a_growth_run_is_reproducible_from_its_seed() {
    // The arm order is the only randomness in a run, so one seed must give one run.
    let order = |seed: u64| {
        let mut r = crate::session::Rng::new(seed);
        let mut v: Vec<usize> = (0..24).collect();
        r.shuffle(&mut v);
        v
    };
    assert_eq!(order(7), order(7), "the same seed must give the same arm order");
    assert_ne!(order(7), order(8), "different seeds should differ");
    let mut sorted = order(7);
    sorted.sort_unstable();
    assert_eq!(sorted, (0..24).collect::<Vec<_>>(), "a shuffle must be a permutation");
}

#[test]
fn every_arm_is_tried_first_for_some_seed() {
    // The FIRST arm that clears is the one taken, so a shuffle that never moved the first
    // element would quietly bias which arm a unit attaches through.
    let mut first: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
    for seed in 0..200 {
        let mut r = crate::session::Rng::new(seed);
        let mut v: Vec<usize> = (0..5).collect();
        r.shuffle(&mut v);
        first.insert(v[0]);
    }
    assert_eq!(first.len(), 5, "every arm should be tried first for some seed: {first:?}");
}

#[test]
fn mean_residue_mass_reads_the_four_bases_and_averages_unknowns() {
    use crate::session::mean_residue_mass;
    assert!(
        (mean_residue_mass("AGCU").unwrap() - (329.21 + 345.21 + 305.18 + 306.17) / 4.0).abs()
            < 1e-9
    );
    assert!((mean_residue_mass("aaaa").unwrap() - 329.21).abs() < 1e-9);
    assert!((mean_residue_mass("N").unwrap() - mean_residue_mass("AGCU").unwrap()).abs() < 1e-9);
    assert!(mean_residue_mass("").is_none());
}

#[test]
fn a_concentration_converts_to_the_occupancy_over_the_same_sphere() {
    use crate::session::occupancy_for_mg_ml;
    // 1000 nucleotides of 321.44 g/mol in a sphere of V nm^3: concentration N m / (N_A V)
    // and occupancy 0.5 N / V must describe the same structure.
    let (n, m, v) = (1000.0, 321.44, 2.0e6_f64);
    let mg_ml = n * m / 6.022_140_76e23 / (v * 1e-24);
    let occ = occupancy_for_mg_ml(mg_ml, m);
    assert!((occ - 0.5 * n / v).abs() < 1e-12, "{occ} vs {}", 0.5 * n / v);
    // and the round figure the flag help quotes: 50 mg/mL is about 4.7 %
    assert!((occupancy_for_mg_ml(50.0, 321.44) - 0.0468).abs() < 5e-4);
}

#[test]
fn growth_positions_round_trip_through_a_pos_file() {
    use crate::session::{read_positions_nm, write_positions_nm};
    let rows = vec![[1.25, -2.5, 3.0], [0.000_001, 12.345_678, -0.5]];
    let pos = rnatwine_core::geom::Positions::from_rows(&rows);
    let p = scratch("pos_round_trip").join("x.pos");
    write_positions_nm(&p, &pos, 1, 2).expect("write");
    let back = read_positions_nm(&p).expect("read");
    assert_eq!(back.len(), 2);
    for i in 0..2 {
        for k in 0..3 {
            assert!((back.row(i)[k] - pos.row(i)[k]).abs() < 1e-6);
        }
    }
}

#[test]
fn c1_prime_sites_are_read_from_an_mmcif_in_file_order_and_in_nm() {
    use crate::session::positions_from_cif_c1;
    let cif = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n\
_atom_site.label_atom_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
ATOM 1 P P 1.0 2.0 3.0\nATOM 2 C C1' 10.0 20.0 30.0\nATOM 3 C \"C1'\" -5.0 0.0 5.0\n#\n";
    let p = scratch("cif_c1").join("x.cif");
    std::fs::write(&p, cif).expect("write");
    let pos = positions_from_cif_c1(&p).expect("read");
    assert_eq!(pos.len(), 2);
    assert_eq!(pos.row(0), [1.0, 2.0, 3.0]);
    assert_eq!(pos.row(1), [-0.5, 0.0, 0.5]);
}

#[test]
fn the_growth_estimate_matches_the_runs_it_was_fitted_on() {
    use crate::session::{growth_copies_within, growth_time_estimate};
    // 3-arm (197 nt) grown 2 -> 110 one unit at a time took 11.8 h; 4-arm (252 nt) 2 -> 104
    // took 11.8 h. The fit is pooled over both tiles, so each lands within its ~30% spread.
    for (nt, to, hours) in [(197usize, 110usize, 11.8f64), (252, 104, 11.8)] {
        let e = growth_time_estimate(nt, 2, to, 1);
        assert_eq!(e.relaxes, to - 2);
        let h = e.seconds / 3600.0;
        assert!(
            (h / hours - 1.0).abs() < 0.35,
            "{nt} nt to {to}: estimated {h:.1} h against {hours} h"
        );
        assert!(e.low_s < e.seconds && e.seconds < e.high_s);
    }
    // chunking: fewer relaxes, less time
    let (one, five) = (growth_time_estimate(252, 1, 100, 1), growth_time_estimate(252, 1, 100, 5));
    assert!(five.relaxes * 5 >= 99 && five.relaxes < one.relaxes && five.seconds < one.seconds);
    // the inverse agrees with the forward estimate
    let n = growth_copies_within(252, 1, one.seconds, 1);
    assert!((99..=101).contains(&n), "{n}");
    assert_eq!(growth_time_estimate(252, 50, 50, 1).relaxes, 0);
}

#[test]
fn loop_roles_resolve_given_over_saved_over_the_default_and_refuse_a_stranger() {
    use rnatwine_core::model::loop_roles::{Role, Roles, Source};
    // A synthetic design with two declared loops, in a fresh scratch directory so the
    // roles file written beside it starts absent.
    let fx = rnatwine_fixture::labelled("session-loop-roles", "closed");
    let mut f = DesignFiles::discover(&fx.dat).expect("discover");
    let flags = Flags::adopted();
    let base = crate::session::loop_roles(&f, &flags).expect("default roles");
    assert_eq!(base.len(), 2, "both declared loops take a role");
    assert!(base.iter().all(|l| l.source == Source::Default && Some(l.role) == l.default));
    let key = base[0].key.clone();
    let flip = if base[0].role == Role::Close { Role::Open } else { Role::Close };
    // saved beats the default
    let mut saved = base.clone();
    saved[0].role = flip;
    crate::session::save_roles(&f, &saved).expect("save");
    let s = crate::session::loop_roles(&f, &flags).expect("saved roles");
    assert_eq!((s[0].role, s[0].source), (flip, Source::Saved));
    // given beats saved
    let mut g = Roles::new();
    g.insert(key.clone(), Role::Join);
    f.roles = Some(g);
    let s = crate::session::loop_roles(&f, &flags).expect("given roles");
    assert_eq!((s[0].role, s[0].source), (Role::Join, Source::Given));
    // a loop the design does not declare is refused, by name
    let mut bad = Roles::new();
    bad.insert("no_such_loop".into(), Role::Open);
    f.roles = Some(bad);
    let e = crate::session::loop_roles(&f, &flags).expect_err("a stranger is refused");
    assert!(format!("{e:#}").contains("no_such_loop"), "{e:#}");
    // the legacy rule closes every loop nobody named
    f.roles = None;
    std::fs::remove_file(crate::session::roles_path(&f)).expect("remove roles file");
    let legacy = crate::session::loop_roles(&f, &Flags::legacy_python()).expect("legacy");
    assert!(legacy.iter().all(|l| l.role == Role::Close));
}

#[test]
fn an_undecided_loop_stops_every_solve_and_names_the_ways_to_decide() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    use rnatwine_core::model::loop_roles::{Role, Roles, Source, CLOSE_LOOP_NM, OPEN_LOOP_NM};
    // One loop declared across the two helices, drawn between the clasp and the 10 nm rule.
    let fx = rnatwine_fixture::labelled("session-ask", "open");
    let mut f = DesignFiles::discover(&fx.dat).expect("discover");
    let flags = Flags::adopted();
    let loops = crate::session::loop_roles(&f, &flags).expect("roles");
    assert_eq!(loops.len(), 1);
    let (key, drawn) = (loops[0].key.clone(), loops[0].drawn_nm);
    assert!(drawn > CLOSE_LOOP_NM && drawn <= OPEN_LOOP_NM, "drawn {drawn}");
    assert!(loops[0].undecided());
    assert_eq!((loops[0].default, loops[0].role), (None, Role::Close), "provisional: drawn rule");
    // a relax and a score refuse, naming the loop and the three ways to give it a role
    let e = crate::session::solve_blocking(&f, &flags, None, None, None).err().expect("refused");
    let u = e.downcast_ref::<UndecidedLoops>().expect("the typed refusal");
    assert_eq!(u.keys.as_slice(), std::slice::from_ref(&key));
    let msg = e.to_string();
    for want in [
        format!("loop {key:?}"),
        format!("drawn {drawn:.3} nm apart"),
        format!("--role {key}=close"),
        "[loops]".to_string(),
        "--save".to_string(),
        "fixture.loops.toml".to_string(),
    ] {
        assert!(msg.contains(&want), "{want:?} missing from: {msg}");
    }
    let at = crate::session::read_coords_nm(&fx.dat).expect("the drawing");
    let e = crate::session::score(&f, &flags, None, None, &at).err().expect("score refused");
    assert!(e.downcast_ref::<UndecidedLoops>().is_some(), "{e:#}");
    // a given role decides it, whichever it is
    for r in [Role::Close, Role::Open, Role::Join] {
        f.roles = Some(Roles::from([(key.clone(), r)]));
        let l = crate::session::loop_roles(&f, &flags).expect("given");
        assert_eq!((l[0].role, l[0].source), (r, Source::Given));
        crate::session::require_roles(&f, &l).expect("decided");
    }
    f.roles = None;
    // an assembly that joins it across copies makes it a join, and its free copy alike
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: key.clone() },
            b: JoinSite { copy: 1, site: key.clone() },
        }],
        lattice: None,
        pivots: Vec::new(),
    };
    let j = crate::session::loop_roles_for(&f, &flags, Some(&spec)).expect("joined");
    assert_eq!(
        (j[0].role, j[0].source, j[0].default),
        (Role::Join, Source::Joined, Some(Role::Join))
    );
    crate::session::require_roles(&f, &j).expect("a join is a role");
    let free = crate::session::loop_roles_joined(&f, &flags, &spec.sites_joined_across())
        .expect("the free copy's");
    assert_eq!(free[0].source, Source::Joined);
    // the other rules decide every loop, as before
    for (rule, want) in [
        (rnatwine_core::config::LoopRoleDefault::Drawn, Role::Close),
        (rnatwine_core::config::LoopRoleDefault::Close, Role::Close),
    ] {
        let g = Flags { loop_roles_default: rule, ..flags.clone() };
        let l = crate::session::loop_roles(&f, &g).expect("rule");
        assert_eq!((l[0].role, l[0].source), (want, Source::Default));
    }
}

#[test]
fn listing_viewing_and_exporting_the_drawing_keep_working_with_an_undecided_loop() {
    let fx = rnatwine_fixture::labelled("session-ask-read", "open");
    let f = DesignFiles::discover(&fx.dat).expect("discover");
    let flags = Flags::adopted();
    let loops = crate::session::loop_roles(&f, &flags).expect("listing");
    assert!(loops[0].undecided());
    let tsv = rnatwine_core::model::loop_roles::loops_tsv(&loops);
    assert!(
        tsv.lines().nth(1).is_some_and(|r| r.contains("\task\tundecided\tundecided\t")),
        "{tsv}"
    );
    // the builds that are looked at, validated or exported take the provisional role
    let opts = crate::session::build_options(&f, &flags, None, None).expect("built for view");
    assert!(opts.skip_kl_keys.is_empty(), "provisional close: the loop keeps its restraint");
    crate::loader::load_built_files(&f, &flags, None).expect("the viewer's build");
    crate::blueprint::stacks(&fx.dat).expect("the blueprint's build");
}

#[test]
fn a_design_without_a_four_way_junction_has_only_its_drawn_state() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let fx = rnatwine_fixture::labelled("session-junction-states", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let key = CaseInputs::read(&fx.dat, &fx.forces, &fx.txt).expect("reads").pkf.kissing_loops[0]
        .key
        .clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
    };
    let states = junction_states(&files, &spec).expect("enumerates");
    assert_eq!(
        states,
        vec![Vec::new()],
        "two helices joined by one crossover have no four-way junction"
    );
}

#[test]
fn every_term_is_invariant_under_a_rigid_motion_once_the_propeller_shaft_is_live() {
    let fx = rnatwine_fixture::labelled("session-rigid-invariance", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 1;
    flags.propeller_live_shaft = true;
    let solved = solve_blocking_spec(&files, &flags, None, &BuildSpec::Design, None, None)
        .expect("solves")
        .expect("not canceled");
    let mut model = solved.case.model.clone();
    let p = solved.pos.clone();
    let (c, s, c2, s2) = (0.6_f64.cos(), 0.6_f64.sin(), 1.1_f64.cos(), 1.1_f64.sin());
    let rows: Vec<[f64; 3]> = (0..p.len())
        .map(|i| {
            let r = p.row(i);
            let x = [c * r[0] - s * r[1], s * r[0] + c * r[1], r[2]];
            [x[0] + 3.0, c2 * x[1] - s2 * x[2] - 7.0, s2 * x[1] + c2 * x[2] + 11.0]
        })
        .collect();
    let q = Positions::from_rows(&rows);
    let e0 = model.energy_gradient_full(&p, false, true).terms.unwrap_or_default();
    let e1 = model.energy_gradient_full(&q, false, true).terms.unwrap_or_default();
    assert!(
        e0.iter().any(|(n, _)| *n == "propeller"),
        "the fixture carries a propeller term: {e0:?}"
    );
    for ((name, a), (_, b)) in e0.iter().zip(&e1) {
        assert!(
            (a - b).abs() <= 1e-6 * (1.0 + a.abs()),
            "{name}: {a} before, {b} after a rigid motion"
        );
    }
}

#[test]
fn isomer_choices_stay_with_their_design_and_are_cleared_for_another() {
    assert_eq!(isomers_on_open("1, 3", Some("tile"), "tile"), ("1, 3".to_string(), Vec::new()));
    assert_eq!(
        isomers_on_open("1, 3", Some("tile"), "other"),
        (String::new(), vec!["1".to_string(), "3".to_string()])
    );
    // The first design opened: nothing was chosen for it yet.
    assert_eq!(isomers_on_open("1", None, "tile"), (String::new(), vec!["1".to_string()]));
    assert_eq!(isomers_on_open("", Some("tile"), "other"), (String::new(), Vec::new()));
}

#[test]
fn a_conformer_search_names_what_is_solving_and_keeps_the_lowest_converged_as_it_will() {
    let mut s = StateSearch {
        n: 4,
        running: vec![1],
        label: "as drawn".into(),
        done: Vec::new(),
        cut: 3.0,
    };
    assert_eq!(s.short(), "conformer 1 of 4");
    assert!(s.line().contains("solving 1 (as drawn); none scored yet"), "{}", s.line());
    assert!(s.line().ends_with("after all 4, the lowest-energy converged conformer is kept"));
    let sc = |k: usize, e: f64, c: bool| StateScore {
        k,
        label: format!("s{k}"),
        energy: e,
        converged: c,
        abandoned: None,
    };
    // A stalled conformer lower than every converged one is not the best while any converged,
    // and an abandoned one is never scored.
    s.done = vec![
        sc(1, 510.0, true),
        sc(2, 490.0, false),
        StateScore {
            k: 3,
            label: "s3".into(),
            energy: f64::NAN,
            converged: false,
            abandoned: Some(15.5),
        },
    ];
    s.running = vec![4];
    assert_eq!(s.best().map(|b| b.label.as_str()), Some("s1"));
    let l = s.line();
    assert!(l.contains("2 scored, 1 stalled, lowest so far s1 (E 510.000)"), "{l}");
    assert!(l.contains("1 abandoned (over 3x the lowest after the rigid-body drive)"), "{l}");
    // Several at once: the view follows the first.
    s.running = vec![2, 3, 4];
    assert_eq!(s.short(), "conformer 2 of 4");
    assert!(s.line().contains("solving 3 at once (2, 3, 4; the view follows 2)"), "{}", s.line());
    // None converged yet: the lowest overall, called out as unconverged.
    s.done = vec![sc(1, 510.0, false), sc(2, 500.0, false)];
    assert!(s.line().contains("lowest so far s2 (E 500.000, not converged)"), "{}", s.line());
}

#[test]
fn the_cut_compares_a_conformer_only_with_itself_and_those_before_it() {
    use Checkpoint::{At, Never, Pending};
    // Drive energies measured on a dimer search, thousands: conformers 5, 6, 8 and 9 go at 3x,
    // 2 and 3 (2.8x the first) stay, and the later low ones never compare with what follows.
    let e = [65.8, 188.5, 183.9, 38.5, 599.4, 595.4, 38.6, 604.3, 596.8];
    let at: Vec<Checkpoint> = e.iter().map(|&x| At(x)).collect();
    let cut: Vec<usize> = (0..9).filter(|&k| cut_ratio(&at, k, 3.0).is_some()).collect();
    assert_eq!(cut, [4, 5, 7, 8]);
    assert_eq!((0..9).filter(|&k| cut_ratio(&at, k, 2.5).is_some()).count(), 6);
    // Off, not reached, or a conformer before it that never reaches the checkpoint.
    assert!((0..9).all(|k| cut_ratio(&at, k, 0.0).is_none()));
    assert_eq!(cut_ratio(&[At(10.0), Pending], 1, 3.0), None);
    assert_eq!(cut_ratio(&[Never, At(10.0)], 1, 3.0), None);
    assert!(
        cut_ratio(&[At(10.0), Never, At(31.0)], 2, 3.0).is_some_and(|r| (r - 3.1).abs() < 1e-12)
    );
    // A non-positive lowest energy abandons nothing.
    assert_eq!(cut_ratio(&[At(0.0), At(5.0)], 1, 3.0), None);
}

#[test]
fn conformers_solve_side_by_side_only_when_each_solve_takes_one_core() {
    // A small dimer on 18 cores: 9 at once, never more than there are conformers.
    assert_eq!(conformer_workers(0, 9, 1120, 18, None).0, 9);
    assert_eq!(conformer_workers(0, 3, 1120, 18, None).0, 3);
    assert_eq!(conformer_workers(0, 9, 1120, 4, None).0, 2);
    assert_eq!(conformer_workers(0, 9, 1120, 1, None).0, 1);
    // From the one-at-a-time size: one at a time, whatever the cores.
    let big = CONFORMERS_ONE_AT_A_TIME_NT;
    assert_eq!(conformer_workers(0, 9, big, 64, None).0, 1);
    assert!(conformer_workers(0, 9, big, 64, None).1.contains("already runs on several threads"));
    assert_eq!(
        conformer_workers(0, 9, usize::MAX, 64, None).0,
        1,
        "an unreadable size counts as large"
    );
    // A number is used as given, capped at the conformers.
    assert_eq!(conformer_workers(4, 9, big, 64, None).0, 4);
    assert_eq!(conformer_workers(12, 9, 1120, 64, None).0, 9);
    // The thread cap bounds all of these, a number set included, and says so.
    assert_eq!(conformer_workers(0, 9, 1120, 18, Some(3)).0, 3);
    assert!(conformer_workers(0, 9, 1120, 18, Some(3)).1.contains("thread cap"));
    assert_eq!(conformer_workers(12, 9, 1120, 64, Some(2)).0, 2);
    assert_eq!(conformer_workers(0, 9, 1120, 18, Some(64)).0, 9, "a cap never adds");
    assert_eq!(conformer_workers(0, 9, big, 64, Some(1)).0, 1);
}

#[test]
fn a_structure_is_kept_per_geometry_and_cleared_together() {
    let mut c: PerGeometry<u32> = PerGeometry::default();
    assert!(c.is_empty());
    c.put(Geometry::Relaxed, 1);
    c.put(Geometry::Built, 2);
    // Switching reads the other slot; neither put dropped the other.
    assert_eq!((c.get(Geometry::Relaxed), c.get(Geometry::Built)), (Some(&1), Some(&2)));
    // A rebuild of one geometry replaces only that one.
    c.put(Geometry::Built, 3);
    assert_eq!((c.get(Geometry::Relaxed), c.get(Geometry::Built)), (Some(&1), Some(&3)));
    assert_eq!(c.take(Geometry::Relaxed), Some(1));
    assert_eq!((c.len(), c.get(Geometry::Built)), (1, Some(&3)));
    // A new solve clears both.
    c.put(Geometry::Relaxed, 4);
    c.clear();
    assert!(c.is_empty() && c.get(Geometry::Relaxed).is_none() && c.get(Geometry::Built).is_none());
}

#[test]
fn coordinates_read_alike_from_a_configuration_and_a_positions_file() {
    let dir = scratch("coords");
    let rows = [[0.1, -0.2, 0.3], [1.0, 2.0, -3.5]];
    let pos = rnatwine_core::geom::Positions::from_rows(&rows);
    let f = rnatwine_core::units::OXU_TO_NM;
    let dat = dir.join("c.dat");
    let mut t = String::from("t = 0\nb = 10 10 10\nE = 0 0 0\n");
    for r in &rows {
        t.push_str(&format!("{} {} {} 1 0 0 0 0 1 0 0 0 0 0 0\n", r[0] / f, r[1] / f, r[2] / f));
    }
    std::fs::write(&dat, t).unwrap();
    let a = read_coords_nm(&dat).unwrap();
    let txt = dir.join("c.txt");
    write_positions_nm(&txt, &pos, 1, 2).unwrap();
    let b = read_coords_nm(&txt).unwrap();
    for k in 0..2 {
        for d in 0..3 {
            assert!(
                (a.row(k)[d] - rows[k][d]).abs() < 1e-12 && (b.row(k)[d] - rows[k][d]).abs() < 1e-6
            );
        }
    }
}

#[test]
fn the_file_digest_is_fnv1a_and_names_the_bytes() {
    let dir = scratch("digest");
    let p = dir.join("d.txt");
    std::fs::write(&p, b"").unwrap();
    assert_eq!(file_digest(&p).unwrap(), "cbf29ce484222325", "the offset basis");
    std::fs::write(&p, b"a").unwrap();
    assert_eq!(file_digest(&p).unwrap(), "af63dc4c8601ec8c", "FNV-1a 64 of \"a\"");
}

#[test]
fn a_start_at_the_built_geometry_relaxes_bit_for_bit_and_a_score_returns_the_relax_energy() {
    let fx = rnatwine_fixture::labelled("session-start-score", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let flags = Flags::adopted();
    let plain = solve_blocking_assembled(&files, &flags, None, None, None, None).unwrap().unwrap();
    let built = plain.case.pos_built.clone();
    let from =
        solve_blocking_assembled(&files, &flags, None, None, Some(&built), None).unwrap().unwrap();
    assert_eq!(plain.energy.to_bits(), from.energy.to_bits());
    assert_eq!(plain.report.n_iter, from.report.n_iter);
    assert!(plain
        .pos
        .as_slice()
        .iter()
        .zip(from.pos.as_slice())
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    // the relaxed coordinates score at the relax's energy, to the bit
    let s = score(&files, &flags, None, None, &plain.pos).unwrap();
    assert_eq!(
        s.scored.energy.to_bits(),
        plain.energy.to_bits(),
        "{} vs {}",
        s.scored.energy,
        plain.energy
    );
    assert_eq!(s.report.n_nt, plain.report.n_nt);
    // coordinates of another size are refused
    let short = rnatwine_core::geom::Positions::from_rows(&[[0.0; 3]; 3]);
    assert!(score(&files, &flags, None, None, &short).is_err());
}

#[test]
fn an_assembly_places_every_copy_from_the_import_atoms_in_the_import_frame() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let fx = rnatwine_fixture::labelled("session-side-atoms-copies", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let inputs = CaseInputs::read(&fx.dat, &fx.forces, &fx.txt).expect("reads");
    let key = inputs.pkf.kissing_loops[0].key.clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
    };
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 1;
    let case = build_for(&files, &flags, None, &BuildSpec::Assembled(&spec), None, None, &[])
        .expect("builds")
        .expect("not canceled")
        .case;
    let plan = case.assembly.as_ref().expect("an assembly");
    let n1 = plan.copy_nt;
    // a side file holding one copy's atoms for two nucleotides, numbered by design index
    let line = |i: usize, name: &str, x: f64| {
        format!(
            "ATOM  {:5} {name:<4} G   A{:4}    {x:8.3}{:8.3}{:8.3}  1.00  0.00           C",
            i + 1,
            i + 1,
            1.0,
            2.0
        )
    };
    let text = format!("{}\n{}\n", line(0, " P", 10.0), line(1, " P", 20.0));
    std::fs::write(
        fx.dat.with_file_name(format!(
            "{}.loop_atoms.pdb",
            fx.dat.file_stem().unwrap().to_string_lossy()
        )),
        text,
    )
    .expect("writes the side file");
    let src = import_loop_atoms(&fx.dat, &case).expect("reads the side file");
    // every copy carries the atoms, and every copy's reading frame is the import's own sites
    let one = read_coords_nm(&fx.dat).expect("reads the configuration");
    for k in 0..plan.copies {
        for i in 0..2 {
            assert_eq!(src.residues.get(&(k * n1 + i)), src.residues.get(&i), "copy {k} nt {i}");
            let want = one.row(i).map(|v| v * 10.0);
            assert_eq!(
                src.built_ang[k * n1 + i],
                want,
                "copy {k} nt {i} read where the import sat"
            );
        }
    }
    // the placed copies are not that frame: copy 1 was moved
    assert_ne!(case.pos_built.row(n1).map(|v| v * 10.0), src.built_ang[n1]);
}

#[test]
fn an_assembly_export_repeats_the_designs_letters_for_every_copy() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    use rnatwine_pdb::export::{resolve_sequence, SequenceSource};
    let fx = rnatwine_fixture::labelled("session-assembly-sequence", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let inputs = CaseInputs::read(&fx.dat, &fx.forces, &fx.txt).expect("reads");
    let key = inputs.pkf.kissing_loops[0].key.clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
    };
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 1;
    let case = build_for(&files, &flags, None, &BuildSpec::Assembled(&spec), None, None, &[])
        .expect("builds")
        .expect("not canceled")
        .case;
    let plan = case.assembly.as_ref().expect("an assembly");
    let (n1, n) = (plan.copy_nt, plan.copies * plan.copy_nt);
    // one copy's letters, written as a .top and as the .txt's Sequence: block
    let one: String = "ACGU".chars().cycle().take(n1).collect();
    let top = format!("{n1} 1 5->3\n{one} type=RNA circular=false\n");
    let txt = format!("Sequence:\n{one}\nStructure:\n{}\n", ".".repeat(n1));
    let want: Vec<char> = one.repeat(2).chars().collect();
    let (seq, src) = resolve_sequence(&case, Some(&top), None, n, Some(1)).expect("resolves");
    assert_eq!(src, SequenceSource::Topology);
    assert_eq!(seq, want, "copy 0 then copy 1, each the design's letters");
    let (seq, src) = resolve_sequence(&case, None, Some(&txt), n, Some(1)).expect("resolves");
    assert_eq!(src, SequenceSource::TxtSequenceBlock);
    assert_eq!(seq, want);
    // a .top of another length is still not taken
    let short = format!("{} 1 5->3\n{} type=RNA circular=false\n", n1 - 1, &one[1..]);
    let (_, src) = resolve_sequence(&case, Some(&short), None, n, Some(1)).expect("resolves");
    assert!(matches!(src, SequenceSource::RandomPairConsistent(_)));
}

#[test]
fn a_junction_whose_pivot_opens_a_closed_loop_is_kept_as_drawn_and_says_so() {
    use rnatwine_core::model::junction_state::JunctionPivot;
    let steps = [10, 11, 40, 41];
    let (opts, note) = super::junction_options(steps, true, &[]);
    assert_eq!(
        opts,
        vec![None, Some(JunctionPivot { steps, turn: 1 }), Some(JunctionPivot { steps, turn: -1 })],
        "drawn first, then both turns"
    );
    assert!(note.is_none());
    let (opts, _) = super::junction_options(steps, false, &[]);
    assert_eq!(opts.len(), 2, "one turn when the two coincide");
    let (opts, note) = super::junction_options(steps, true, &["3", "4"]);
    assert_eq!(opts, vec![None], "only the drawn stacking");
    let note = note.expect("the junction left unsearched is reported");
    assert!(note.contains("[10, 11, 40, 41]") && note.contains("3, 4"), "{note}");
}

#[test]
fn a_mirrored_start_is_read_left_handed_against_the_build_before_any_solve() {
    let fx = rnatwine_fixture::labelled("start_handedness", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let flags = Flags::default();
    let drawn =
        rnatwine_core::model::build::CaseInputs::read(&files.dat, &files.forces, &files.txt)
            .expect("fixture reads")
            .conf
            .pos_nm();
    let h = start_handedness(&files, &flags, None, None, &drawn).expect("the build");
    assert!(h.n_steps > 0, "the fixture has stacked steps");
    assert!(h.new_left().is_empty(), "the drawing is the build: nothing is mirrored");
    // Mirrored through a plane: every stacked step is left-handed in the start.
    let rows: Vec<[f64; 3]> = drawn.rows().map(|p| [-p[0], p[1], p[2]]).collect();
    let mirror = rnatwine_core::geom::Positions::from_rows(&rows);
    let h = start_handedness(&files, &flags, None, None, &mirror).expect("the build");
    assert_eq!(h.new_left().len(), h.n_steps);
    assert_eq!(h.new_left_lines("x".into()).len(), 1 + h.by_segment().len());
    // A start of another size is refused before anything is built on it.
    let short = rnatwine_core::geom::Positions::from_rows(&rows[1..]);
    assert!(start_handedness(&files, &flags, None, None, &short).is_err());
}

/// The fixture's two copies joined through its loop both ways: the smallest ring.
fn fixture_dimer(tag: &str) -> (DesignFiles, rnatwine_core::model::assembly::AssemblySpec) {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let key = CaseInputs::read(&fx.dat, &fx.forces, &fx.txt).expect("reads").pkf.kissing_loops[0]
        .key
        .clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
    };
    (files, spec)
}

#[test]
fn copies_are_alike_when_each_superposes_on_the_first() {
    use rnatwine_core::geom::Vec3;
    let first: Vec<Vec3> =
        (0..12).map(|i| [i as f64 * 0.3, (i as f64 * 0.7).sin(), (i % 4) as f64 * 0.2]).collect();
    // copy 1: copy 0 turned 72 deg about z and shifted
    let (c, s) = (72f64.to_radians().cos(), 72f64.to_radians().sin());
    let turned: Vec<Vec3> = first
        .iter()
        .map(|p| [c * p[0] - s * p[1] + 4.0, s * p[0] + c * p[1], p[2] - 1.0])
        .collect();
    let rows: Vec<Vec3> = first.iter().chain(&turned).copied().collect();
    assert!(copies_alike(&Positions::from_rows(&rows), 2, 12));
    let mut bent = rows.clone();
    bent[20][1] += 0.01;
    assert!(!copies_alike(&Positions::from_rows(&bent), 2, 12), "0.01 nm off is not alike");
}

#[test]
fn the_strain_reference_is_the_lower_of_the_lone_copy_and_the_copies_cut_from_the_assembly() {
    let (files, spec) = fixture_dimer("session-strain-cut");
    let flags = Flags::adopted();
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    let b = s.copy_baseline.as_ref().expect("the strain report is on");
    let plan = s.case.assembly.as_ref().expect("an assembly");
    let alike = copies_alike(&s.pos, plan.copies, plan.copy_nt);
    // one cut copy stands for both when the copies are alike, else each is cut
    let want: Vec<(usize, usize)> = if alike { vec![(0, 2)] } else { vec![(0, 1), (1, 1)] };
    let got: Vec<(usize, usize)> = b.cut.iter().map(|c| (c.copy, c.stands_for)).collect();
    assert_eq!(got, want);
    let (e1, used) = b.e1();
    let lowest = b.cut.iter().map(|c| c.energy).fold(b.energy, f64::min);
    assert_eq!(e1.to_bits(), lowest.to_bits());
    assert_eq!(used == StrainReference::Lone, e1.to_bits() == b.energy.to_bits());
    // a cut copy starts at its in-assembly geometry and only loses the joins' restraints, so
    // the lower reference is at or below a copy's share of the assembly: the strain is no
    // longer negative
    let share = s.energy / plan.copies as f64;
    assert!(e1 <= share + 1e-6, "E_1 {e1} vs E_N/N {share} (lone {})", b.energy);
    assert!(!b.is_lower_bound(s.energy, plan.copies));
    assert!(b.per_copy_strain(s.energy, plan.copies) >= -1e-6);
    eprintln!(
        "strain-cut: lone {:.6} cut {:?} E_N/N {:.6} alike {alike}",
        b.energy,
        b.cut.iter().map(|c| c.energy).collect::<Vec<_>>(),
        share
    );
    // Under the reference model, the cut copy's start is a copy's share of the assembly less
    // its joins: the reference carries no braces at the joined sites. Braced at the drawn
    // distances (the flag off), the same start pulls its halves back to the drawn pose.
    let keys = vec![spec.joins[0].a.site.clone()];
    let l = plan.copy_nt;
    let cut = Positions::from_rows(&(0..l).map(|i| s.pos.row(i)).collect::<Vec<_>>());
    let score_ref = |f: &Flags| {
        let unrestrained = BuildSpec::Unrestrained(&keys, &[]);
        let mut b = build_for(&files, f, None, &unrestrained, Some(&cut), None, &[])
            .expect("builds")
            .expect("not canceled");
        pipeline::score_at(&mut b.case, f, &mut AssemblyState::default(), &cut)
            .expect("scores")
            .energy
    };
    let mut a =
        build_for(&files, &flags, None, &BuildSpec::Assembled(&spec), Some(&s.pos), None, &[])
            .expect("builds")
            .expect("not canceled");
    let scored_share =
        pipeline::score_at(&mut a.case, &flags, &mut AssemblyState::default(), &s.pos)
            .expect("scores")
            .energy
            / plan.copies as f64;
    let unbraced = score_ref(&flags);
    let braced = score_ref(&Flags { assembly_strain_unbraced: false, ..flags.clone() });
    eprintln!(
        "strain-ref: cut start unbraced {unbraced:.3} braced {braced:.3} share {scored_share:.3}"
    );
    assert!(unbraced <= scored_share, "{unbraced} vs a copy's share {scored_share}");
    assert!(braced > 100.0 * scored_share, "braced {braced} vs {scored_share}");
    // off, no reference solve runs and nothing is cut
    let off = Flags { assembly_strain_report: false, ..flags };
    let o = solve_blocking_assembled(&files, &off, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    assert!(o.copy_baseline.is_none());
    assert_eq!(o.energy.to_bits(), s.energy.to_bits(), "the reference places nothing");
}

#[test]
fn without_cut_copies_the_strain_is_the_lone_copys_as_before() {
    let (files, spec) = fixture_dimer("session-strain-lone");
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 2;
    let b = copy_baseline(&files, &flags, None, &spec).expect("solves").expect("two copies");
    assert!(b.cut.is_empty(), "nothing is cut before the assembly is relaxed");
    assert_eq!(b.e1(), (b.energy, StrainReference::Lone));
    assert!(std::ptr::eq(b.e1_report(), &b.report));
    let e_n = 2.0 * b.energy - 3.0;
    assert_eq!(b.per_copy_strain(e_n, 2).to_bits(), ((e_n - 2.0 * b.energy) / 2.0).to_bits());
    assert!(b.is_lower_bound(e_n, 2), "E_N/N below E_1");
    // a cut copy below the lone one becomes E_1, and the bound is judged against it
    let mut c = b.clone();
    c.cut.push(CutCopy {
        copy: 1,
        stands_for: 1,
        energy: b.energy - 2.0,
        report: b.report.clone(),
    });
    assert_eq!(c.e1(), (b.energy - 2.0, StrainReference::Cut(0)));
    assert!(c.per_copy_strain(e_n, 2) > 0.0 && !c.is_lower_bound(e_n, 2));
    // a cut copy above it leaves the lone copy as E_1
    c.cut[0].energy = b.energy + 1.0;
    assert_eq!(c.e1().1, StrainReference::Lone);
}
