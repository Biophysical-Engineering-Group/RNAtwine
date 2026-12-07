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
        // `stack_runs` is one entry per coarse segment.
        stack_runs: vec![(11, 1), (22, 1)],
        stack_cuts: Vec::new(),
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
    // A cut is named only when the exporter made one.
    assert!(!k.contains("both strands end"), "no cut, no cut note: {k:?}");
    let mut s = s;
    s.stack_cuts = vec![((3, 12), (4, 11))];
    let k = s.stack_line();
    for token in ["1 stack(s) cut where both strands end at one step", "3-12 | 4-11"] {
        assert!(k.contains(token), "{token} missing from {k:?}");
    }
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
    let o = export_options(&f);
    assert!(!o.steric_relief);
    assert_eq!(o.crossover_unit, f.crossover_unit);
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
    let base = crate::session::loop_roles(&f).expect("default roles");
    assert_eq!(base.len(), 2, "both declared loops take a role");
    assert!(base.iter().all(|l| l.source == Source::Default && Some(l.role) == l.default));
    let key = base[0].key.clone();
    let flip = if base[0].role == Role::Close { Role::Open } else { Role::Close };
    // saved beats the default
    let mut saved = base.clone();
    saved[0].role = flip;
    crate::session::save_roles(&f, &saved).expect("save");
    let s = crate::session::loop_roles(&f).expect("saved roles");
    assert_eq!((s[0].role, s[0].source), (flip, Source::Saved));
    // given beats saved
    let mut g = Roles::new();
    g.insert(key.clone(), Role::Join);
    f.roles = Some(g);
    let s = crate::session::loop_roles(&f).expect("given roles");
    assert_eq!((s[0].role, s[0].source), (Role::Join, Source::Given));
    // a loop the design does not declare is refused, by name
    let mut bad = Roles::new();
    bad.insert("no_such_loop".into(), Role::Open);
    f.roles = Some(bad);
    let e = crate::session::loop_roles(&f).expect_err("a stranger is refused");
    assert!(format!("{e:#}").contains("no_such_loop"), "{e:#}");
}

#[test]
fn an_undecided_loop_stops_every_solve_and_names_the_ways_to_decide() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    use rnatwine_core::model::loop_roles::{Role, Roles, Source, CLOSE_LOOP_NM, OPEN_LOOP_NM};
    // One loop declared across the two helices, drawn between the clasp and the 10 nm rule.
    let fx = rnatwine_fixture::labelled("session-ask", "open");
    let mut f = DesignFiles::discover(&fx.dat).expect("discover");
    let flags = Flags::adopted();
    let loops = crate::session::loop_roles(&f).expect("roles");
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
        let l = crate::session::loop_roles(&f).expect("given");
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
        per_copy: Vec::new(),
    };
    let j = crate::session::loop_roles_for(&f, Some(&spec)).expect("joined");
    assert_eq!(
        (j[0].role, j[0].source, j[0].default),
        (Role::Join, Source::Joined, Some(Role::Join))
    );
    crate::session::require_roles(&f, &j).expect("a join is a role");
    let free = crate::session::loop_roles_joined(&f, &spec.sites_joined_across())
        .expect("the free copy's");
    assert_eq!(free[0].source, Source::Joined);
}

#[test]
fn listing_viewing_and_exporting_the_drawing_keep_working_with_an_undecided_loop() {
    let fx = rnatwine_fixture::labelled("session-ask-read", "open");
    let f = DesignFiles::discover(&fx.dat).expect("discover");
    let flags = Flags::adopted();
    let loops = crate::session::loop_roles(&f).expect("listing");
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
        per_copy: Vec::new(),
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
    assert_eq!(conformer_workers(9, 1120, 18, None).0, 9);
    assert_eq!(conformer_workers(3, 1120, 18, None).0, 3);
    assert_eq!(conformer_workers(9, 1120, 4, None).0, 2);
    assert_eq!(conformer_workers(9, 1120, 1, None).0, 1);
    // From the one-at-a-time size: one at a time, whatever the cores.
    let big = CONFORMERS_ONE_AT_A_TIME_NT;
    assert_eq!(conformer_workers(9, big, 64, None).0, 1);
    assert!(conformer_workers(9, big, 64, None).1.contains("already runs on several threads"));
    assert_eq!(
        conformer_workers(9, usize::MAX, 64, None).0,
        1,
        "an unreadable size counts as large"
    );
    // A thread budget sets how many, above or below half the cores, and says so.
    assert_eq!(conformer_workers(9, 1120, 18, Some(3)).0, 3);
    assert!(conformer_workers(9, 1120, 18, Some(3)).1.contains("thread budget"));
    assert_eq!(conformer_workers(9, 1120, 64, Some(2)).0, 2);
    assert_eq!(conformer_workers(20, 1120, 18, Some(16)).0, 16, "above half the cores");
    assert_eq!(conformer_workers(9, 1120, 18, Some(64)).0, 9, "never more than there are");
    assert_eq!(conformer_workers(20, 1120, 18, Some(64)).0, 18, "never more than the cores");
    assert_eq!(conformer_workers(9, big, 64, Some(1)).0, 1);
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
fn a_relax_and_a_score_report_records_held_at_a_conditioning_barrier() {
    let fx = rnatwine_fixture::labelled("session-barrier", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let flags = Flags::adopted();
    let plain = solve_blocking_assembled(&files, &flags, None, None, None, None).unwrap().unwrap();
    let s = score(&files, &flags, None, None, &plain.pos).unwrap();
    assert_eq!(s.report.barriers, plain.report.barriers, "a score reports what the relax did");
    // One rung collapsed onto its first nucleotide: the twist step it opens is undetermined.
    let tw = s.case.model.terms.twist.as_ref().expect("a twist term");
    let (a1, b1, _, _) = tw.steps[0];
    let mut at = plain.pos.clone();
    at.set_row(b1, at.row(a1));
    let c = score(&files, &flags, None, None, &at).unwrap();
    let b =
        c.report.barriers.iter().find(|x| x.term == "twist").expect("a twist step at a barrier");
    assert!(b.n >= 1, "{b:?}");
    assert_eq!((b.reading, b.top), (0.0, rnatwine_core::solve::twist::TWIST_COND_HI_NM));
    assert!(rnatwine_core::solve::barrier::line(&c.report.barriers).contains("twist: "));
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
        per_copy: Vec::new(),
    };
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 1;
    let case = build_for(
        &files,
        &flags,
        None,
        &BuildSpec::Assembled(&spec),
        PhaseGate::Start(None),
        Baseline::Run,
        None,
        &[],
        None,
    )
    .expect("builds")
    .expect("not canceled")
    .case;
    let plan = case.assembly.as_ref().expect("an assembly");
    let n1 = plan.design_nt();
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
        per_copy: Vec::new(),
    };
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 1;
    let case = build_for(
        &files,
        &flags,
        None,
        &BuildSpec::Assembled(&spec),
        PhaseGate::Start(None),
        Baseline::Run,
        None,
        &[],
        None,
    )
    .expect("builds")
    .expect("not canceled")
    .case;
    let plan = case.assembly.as_ref().expect("an assembly");
    let (n1, n) = (plan.design_nt(), plan.copies * plan.design_nt());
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
        per_copy: Vec::new(),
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
    let alike = copies_alike(&s.pos, plan.copies, plan.design_nt());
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
    let l = plan.design_nt();
    let cut = Positions::from_rows(&(0..l).map(|i| s.pos.row(i)).collect::<Vec<_>>());
    let score_ref = |f: &Flags| {
        let unrestrained = BuildSpec::Unrestrained(&keys, &[]);
        let mut b = build_for(
            &files,
            f,
            None,
            &unrestrained,
            PhaseGate::Off,
            Baseline::Run,
            None,
            &[],
            None,
        )
        .expect("builds")
        .expect("not canceled");
        pipeline::score_at(&mut b.case, f, &mut AssemblyState::default(), &cut)
            .expect("scores")
            .energy
    };
    let mut a = build_for(
        &files,
        &flags,
        None,
        &BuildSpec::Assembled(&spec),
        PhaseGate::Off,
        Baseline::Run,
        None,
        &[],
        None,
    )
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
    // A copy's share less its joins, to within the built-rest stretch and bend edges at the
    // joined sites: the reference copy carries no braces there but keeps those edges at their
    // drawn rests, which in the assembly the join's cage replaces (the motif governs the sites).
    // On the tilted KL template (2026-10-23) the cage seats each stem at 7PTQ's
    // tilt, off the drawn rests the reference copy keeps: 235.093 against a share of 216.862
    // (+8.4 %); 194.478 against 192.784 (+0.9 %) on the deposited template, bound 2 % then.
    assert!(
        (unbraced - scored_share).abs() <= 0.10 * scored_share,
        "{unbraced} vs a copy's share {scored_share}"
    );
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

#[test]
fn a_copy_declaring_its_own_letters_is_exported_with_them_and_its_mismatched_pairs_counted() {
    use rnatwine_core::model::assembly::CopyEntry;
    use rnatwine_pdb::export::{copy_sequence_note, resolve_sequence};
    let (files, mut spec) = fixture_dimer("session-copy-letters");
    let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt).expect("reads");
    let n1 = inputs.conf.n();
    // Copy 1's letters: copy 0's complement-free all-A, so every pair touching copy 1 is A-A.
    spec.per_copy = vec![CopyEntry { copy: 1, sequence: Some("A".repeat(n1)), design: None }];
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 1;
    let case = build_for(
        &files,
        &flags,
        None,
        &BuildSpec::Assembled(&spec),
        PhaseGate::Start(None),
        Baseline::Run,
        None,
        &[],
        None,
    )
    .expect("builds")
    .expect("not canceled")
    .case;
    let one: String = "GC".chars().cycle().take(n1).collect();
    let top = format!("{n1} 1 5->3\n{one} type=RNA circular=false\n");
    let (seq, _) = resolve_sequence(&case, Some(&top), None, 2 * n1, Some(1)).expect("resolves");
    assert_eq!(seq[..n1].iter().collect::<String>(), one, "copy 0 keeps the design's letters");
    assert!(seq[n1..].iter().all(|&c| c == 'A'), "copy 1 takes its own");
    let touching = case.pairs.iter().filter(|&&(i, j)| i >= n1 || j >= n1).count();
    let note = copy_sequence_note(&case, &seq).expect("a copy declares letters");
    assert!(note.contains("copies 1 their own letters"), "{note}");
    assert!(note.contains(&format!("{touching} declared pair(s)")), "{note}: {touching}");
    // The written file carries them: copy 1's residues are all adenosine.
    std::fs::write(files.dat.with_extension("top"), &top).expect("writes the .top");
    let files = DesignFiles::discover(&files.dat).expect("rediscovers with the .top");
    let out = files.dat.with_file_name("copy_letters.pdb");
    let e = export_pdb(&files, &case, &case.pos_built, &flags, &out).expect("exports");
    assert!(e.line().contains("copies 1 their own letters"), "{}", e.line());
    let pdb = std::fs::read_to_string(&out).expect("reads the export");
    let mut names: Vec<(String, String)> = Vec::new();
    for l in pdb.lines().filter(|l| l.starts_with("ATOM  ")) {
        let id = l[21..27].to_string();
        if names.last().is_none_or(|(k, _)| *k != id) {
            names.push((id, l[17..20].trim().to_string()));
        }
    }
    assert_eq!(names.len(), 2 * n1);
    assert!(names[n1..].iter().all(|(_, r)| r == "A"), "copy 1: {:?}", &names[n1..n1 + 4]);
    assert_eq!(names[..n1].iter().map(|(_, r)| r.as_str()).collect::<String>(), one);
}

#[test]
fn an_assembly_of_two_designs_relaxes_saves_reloads_and_exports_every_copy_from_its_own_design() {
    use rnatwine_core::model::assembly::CopyEntry;
    let (files, mut spec) = fixture_dimer("session-two-designs");
    // Copy 1 is cut from the same fixture drawn with one stem pair more per stem.
    let longer = rnatwine_fixture::write(
        "session-two-designs-longer",
        &rnatwine_fixture::Plan { stem_bp: rnatwine_fixture::STEM_BP + 1, ..Default::default() },
    );
    let (n0, n1) = (
        CaseInputs::read(&files.dat, &files.forces, &files.txt).expect("reads").conf.n(),
        longer.n_nt,
    );
    assert_ne!(n0, n1);
    spec.per_copy = vec![CopyEntry { copy: 1, sequence: None, design: Some(longer.dat.clone()) }];
    let mut flags = Flags::adopted();
    flags.plain_maxiter = 60;
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    let plan = s.case.assembly.as_ref().expect("an assembly");
    assert_eq!((plan.layout.len(0), plan.layout.len(1)), (n0, n1));
    assert_eq!(s.report.n_nt, n0 + n1);
    assert!(s.copy_baseline.is_none(), "no one lone copy stands for two designs");
    assert!(plan.notices.iter().any(|n| n.contains("per-copy strain is not reported")));
    assert!(plan.notices.iter().any(|n| n.contains("copies of 2 designs")), "{:?}", plan.notices);
    // Both joins measured, as for one design.
    assert_eq!(s.report.kl.iter().filter(|k| k.key.contains("->")).count(), 2);
    // The run file records the copy's design and rebuilds the same case.
    let dir = rnatwine_fixture::scratch("session-two-designs-out");
    let run = dir.join("two.rtrun");
    s.to_runfile(None).save(&run).expect("saves");
    let back = crate::runfile::RunFile::load(&run).expect("loads");
    assert_eq!(back.assembly.as_ref(), Some(&spec));
    let pdb = dir.join("two.pdb");
    let e = export_pdb(&files, &s.case, &s.pos, &s.flags, &pdb).expect("exports");
    assert!(e.n_atoms > 0);
    let text = std::fs::read_to_string(&pdb).expect("reads");
    let mut last = String::new();
    let mut residues = 0;
    for l in text.lines().filter(|l| l.starts_with("ATOM  ")) {
        if l[21..27] != last {
            residues += 1;
            last = l[21..27].to_string();
        }
    }
    assert_eq!(residues, n0 + n1);
    // A relaxed .dat repeats one design's rows, so it is refused with the reason.
    let err = write_relaxed_dat(&s, dir.join("two.dat")).expect_err("refused").to_string();
    assert!(err.contains("export the PDB instead"), "{err}");
}

/// The fixture's three copies joined through its loop round a ring, each join one copy's half
/// with the next copy's: placed on a belt, the joins start apart, so the phase gate holds them
/// where the build starts.
fn fixture_ring3(tag: &str) -> (DesignFiles, rnatwine_core::model::assembly::AssemblySpec) {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let (files, two) = fixture_dimer(tag);
    let key = two.joins[0].a.site.clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 3,
        joins: (0..3).map(|k| Join { a: site(k), b: site((k + 1) % 3) }).collect(),
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    (files, spec)
}

/// RMS, nm, between `a` and `b` after superposing `b` on `a`.
fn rms_nm(a: &Positions, b: &Positions) -> f64 {
    assert_eq!(a.len(), b.len());
    let (p, q): (Vec<_>, Vec<_>) = (b.rows().collect(), a.rows().collect());
    rnatwine_core::linalg::rigid_fit(&p, &q).2
}

/// The ring's flags for the parity tests: the joins declared A-form, and the copies placed by
/// the ring step from the tile's own geometry.
fn ring3_flags(xo_stage: bool) -> Flags {
    let mut flags = Flags::adopted();
    flags.kl_family = "loop1:aform".into();
    flags.xo_stage = xo_stage;
    // The ring step from the tile's own geometry: the belt at the join fit's radius would
    // stack this fixture's copies onto one another.
    flags.assembly_belt = false;
    flags
}

#[test]
fn a_relax_does_not_depend_on_the_order_the_joins_are_declared_in() {
    // Every order of the ring's three joins: the same start and the same result, to the bit,
    // from the belt and from the placement walk.
    let (files, spec) = fixture_ring3("session-join-order");
    let mut walk = ring3_flags(false);
    walk.assembly_expand = false;
    for flags in [ring3_flags(false), walk] {
        let solve = |joins: Vec<rnatwine_core::model::assembly::Join>| {
            let spec = rnatwine_core::model::assembly::AssemblySpec { joins, ..spec.clone() };
            solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
                .expect("relaxes")
                .expect("not canceled")
        };
        let bits = |p: &Positions| p.as_slice().iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        let s0 = solve(spec.joins.clone());
        let j = &spec.joins;
        for joins in [
            vec![j[2].clone(), j[0].clone(), j[1].clone()],
            vec![j[1].clone(), j[2].clone(), j[0].clone()],
            vec![j[2].clone(), j[1].clone(), j[0].clone()],
        ] {
            let s = solve(joins);
            assert!(bits(&s.case.pos_built) == bits(&s0.case.pos_built), "the start moved");
            assert_eq!(s.report.energy_final.to_bits(), s0.report.energy_final.to_bits());
            assert!(bits(&s.pos) == bits(&s0.pos), "the result moved");
        }
    }
}

#[test]
fn a_relax_from_its_own_result_and_a_score_of_it_return_its_energy() {
    let (files, spec) = fixture_ring3("session-start-parity");
    let flags = ring3_flags(false);
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    // The joins start apart on the belt: the first solve holds them to rungs, and the final
    // solve carries every cage whole.
    let held: BTreeSet<String> = s.phase_scheduled.keys().cloned().collect();
    assert_eq!(held.len(), 3, "{:?}", s.phase_scheduled);
    assert!(s.case.phase_free_loops.is_empty(), "{:?}", s.case.phase_free_loops);
    assert!(s.gate_first.is_some());
    assert!(s.state.symmetry.is_some(), "{:?}", s.state.symmetry_declined);
    let again = solve_blocking_assembled(&files, &flags, None, Some(&spec), Some(&s.pos), None)
        .expect("relaxes")
        .expect("not canceled");
    assert!(again.case.phase_free_loops.is_empty());
    let (e0, e1) = (s.report.energy_final, again.report.energy_final);
    let moved = rms_nm(&s.pos, &again.pos);
    eprintln!("start parity: E {e0:.9} again {e1:.9} moved {moved:.2e} nm");
    assert!((e1 - e0).abs() <= 1.0e-6 * e0.abs().max(1.0), "{e1} vs {e0}");
    assert!(moved < 0.05, "moved {moved} nm");
    // Scored: its energy, to the bit.
    let sc = score(&files, &flags, None, Some(&spec), &s.pos).expect("scores");
    assert_eq!(sc.scored.energy.to_bits(), e0.to_bits(), "{} vs {e0}", sc.scored.energy);
    // The run file records the schedule's loops.
    let run = s.to_runfile(None);
    let p = rnatwine_fixture::scratch("session-start-parity-run").join("r.rtrun");
    run.save(&p).expect("saves");
    let rec: BTreeSet<String> = crate::runfile::RunFile::load(&p)
        .expect("loads")
        .phase_held
        .expect("recorded")
        .into_iter()
        .collect();
    assert_eq!(rec, held);
}

#[test]
fn a_relax_of_a_relaxed_output_returns_it_and_records_the_schedule_it_skipped() {
    let (files, spec) = fixture_ring3("session-start-at-minimum");
    let flags = ring3_flags(false);
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    assert!(s.start_at_minimum.is_none(), "a relax from its build takes its schedule");
    let again = solve_blocking_assembled(&files, &flags, None, Some(&spec), Some(&s.pos), None)
        .expect("relaxes")
        .expect("not canceled");
    let m = again.start_at_minimum.as_ref().expect("the start is at a minimum");
    // The test reads the whole-cage model a score evaluates.
    let sc = score(&files, &flags, None, Some(&spec), &s.pos).expect("scores");
    assert_eq!(m.grad_inf_pn.to_bits(), sc.scored.grad_inf.to_bits());
    assert!(m.grad_inf_pn <= m.stop_pn, "{:e} vs {:e}", m.grad_inf_pn, m.stop_pn);
    assert_eq!(m.stop_pn, rnatwine_core::solve::lbfgs::GRAD_STOP_PN);
    assert_eq!(m.skipped.first().map(String::as_str), Some("phase gate"), "{:?}", m.skipped);
    assert!(again.state.quick_start);
    let (e0, e1) = (s.report.energy_final, again.report.energy_final);
    let moved = rms_nm(&s.pos, &again.pos);
    eprintln!("start at minimum: E {e0:.12} again {e1:.12} moved {moved:.2e} nm, {:?}", m.skipped);
    assert!((e1 - e0).abs() <= 1.0e-9 * e0.abs(), "{e1} vs {e0}");
    assert!(moved < 1.0e-3, "moved {moved} nm");
    // The run file says so.
    let p = rnatwine_fixture::scratch("session-start-at-minimum-run").join("r.rtrun");
    again.to_runfile(None).save(&p).expect("saves");
    let back = crate::runfile::RunFile::load(&p).expect("loads");
    assert_eq!(back.start_at_minimum.as_ref(), Some(m));
}

#[test]
fn a_gradient_check_of_the_fixture_ring_reports_every_term_and_flags_none() {
    use rnatwine_core::solve::gradcheck::TERM_REL_TOL;
    let (files, spec) = fixture_ring3("session-gradient-check");
    let flags = ring3_flags(false);
    // The ring's build displaced by 0.05 nm, so no term sits at its rest.
    let g =
        gradient_check(&files, &flags, None, Some(&spec), None, (0.05, 3), 0, 1e-6, TERM_REL_TOL)
            .expect("checks");
    assert_eq!(g.n_nt, 276);
    let sc = score(
        &files,
        &flags,
        None,
        Some(&spec),
        &rnatwine_core::solve::gradcheck::perturbed(
            &build_for(
                &files,
                &final_model(&flags),
                None,
                &BuildSpec::Assembled(&spec),
                PhaseGate::Off,
                Baseline::Run,
                None,
                &[],
                None,
            )
            .expect("builds")
            .expect("not cancelled")
            .case
            .pos_built,
            0.05,
            3,
        ),
    )
    .expect("scores");
    assert_eq!(g.energy.to_bits(), sc.scored.energy.to_bits(), "the model a score evaluates");
    let names: Vec<&str> = g.probes.iter().map(|p| p.term).collect();
    for p in &g.probes {
        assert_eq!(p.n_probe, 276 * 3, "every coordinate");
        // Curl included: its gradient is its energy's own since 2026-10-17 (term_reference.md).
        assert_eq!(p.n_over, 0, "{}: {p:?}", p.term);
    }
    assert!(names.contains(&"curl") && names.contains(&"twist") && names.contains(&"capsule"));
}

#[test]
fn a_start_just_above_the_gradient_stop_takes_the_full_schedule() {
    let (files, spec) = fixture_ring3("session-start-above-stop");
    let flags = ring3_flags(false);
    let stop = rnatwine_core::solve::lbfgs::GRAD_STOP_PN;
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    // One coordinate pushed until the start's gradient under the final model is twice the stop.
    let mut case = build_for(
        &files,
        &flags,
        None,
        &BuildSpec::Assembled(&spec),
        PhaseGate::Off,
        Baseline::Run,
        None,
        &[],
        None,
    )
    .expect("builds")
    .expect("not canceled")
    .case;
    let grad = |case: &mut rnatwine_core::model::RelaxationCase, at: &Positions| {
        pipeline::score_at(case, &flags, &mut AssemblyState::default(), at)
            .expect("scores")
            .grad_inf
    };
    assert!(grad(&mut case, &s.pos) <= stop);
    let (mut d, mut start, mut g) = (1.0e-10, s.pos.clone(), 0.0);
    while g < 2.0 * stop {
        start = s.pos.clone();
        start.as_mut_slice()[0] += d;
        g = grad(&mut case, &start);
        d *= 1.1;
    }
    assert!(g < 2.5 * stop, "{g:e}");
    let again = solve_blocking_assembled(&files, &flags, None, Some(&spec), Some(&start), None)
        .expect("relaxes")
        .expect("not canceled");
    eprintln!(
        "start above stop: |g| {g:.3e}, E {:.9} again {:.9}",
        s.report.energy_final, again.report.energy_final
    );
    assert!(again.start_at_minimum.is_none(), "{:?}", again.start_at_minimum);
    assert!(!again.state.quick_start, "the start-up stages ran");
}

#[test]
fn the_same_coordinates_score_the_same_whatever_gate_the_start_had() {
    let (files, spec) = fixture_ring3("session-gate-parity");
    let flags = ring3_flags(false);
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    assert_eq!(s.phase_scheduled.len(), 3, "the first solve held the joins");
    let at = |gate: PhaseGate| {
        let mut b = build_for(
            &files,
            &flags,
            None,
            &BuildSpec::Assembled(&spec),
            gate,
            Baseline::Run,
            None,
            &[],
            None,
        )
        .expect("builds")
        .expect("not canceled");
        let n = b.case.phase_free_loops.len();
        let e = pipeline::score_at(&mut b.case, &flags, &mut AssemblyState::default(), &s.pos)
            .expect("scores")
            .energy;
        (n, e)
    };
    // The first solve's model (its gate held the three joins) prices the result otherwise;
    // the final energy is the ungated model's, which is what the run minimised and a score
    // evaluates, to the bit.
    let ((n_gated, e_gated), (n_off, e_off)) = (at(PhaseGate::Start(None)), at(PhaseGate::Off));
    assert_eq!((n_gated, n_off), (3, 0));
    assert_ne!(e_gated.to_bits(), e_off.to_bits());
    assert_eq!(
        e_off.to_bits(),
        s.report.energy_final.to_bits(),
        "{e_off} vs {}",
        s.report.energy_final
    );
    let sc = score(&files, &flags, None, Some(&spec), &s.pos).expect("scores");
    assert_eq!(sc.scored.energy.to_bits(), e_off.to_bits());
}

/// The direct API, as a caller writes it (`build_case_assembled` with `symmetric_ring` and no
/// `phase_gate_at`), gates a ring where the session does: both read the start moved onto the
/// exact ring the solve starts from, so both hold the same joins and build the same model.
/// Two starts: the ring about the copy's principal axis (a start only, its own `start_nm`), on
/// which the joins start apart, and the walk, whose copies here coincide, so no ring is fitted
/// and the notice says so.
#[test]
fn a_ring_is_gated_the_same_through_the_direct_api_as_through_the_session() {
    use rnatwine_core::solve::symmetry::CyclicSymmetry;
    let (files, spec) = fixture_ring3("session-direct-gate");
    let ring = ring3_flags(false);
    let walk = Flags { assembly_expand: false, assembly_belt_chord: false, ..ring.clone() };
    for (flags, held, moved) in [(ring, 3, true), (walk, 0, false)] {
        assert!(flags.assembly_symmetric);
        let build = BuildSpec::Assembled(&spec);
        let session = build_for(
            &files,
            &flags,
            None,
            &build,
            PhaseGate::Start(None),
            Baseline::Run,
            None,
            &[],
            None,
        )
        .expect("builds")
        .expect("not canceled")
        .case;
        let loops = loop_roles_joined(&files, &spec.sites_joined_across()).expect("roles");
        let mut opts = options_for(&flags, None, &loops, spec.copies);
        opts.symmetric_ring = true;
        assert!(opts.phase_gate_at.is_none());
        let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt).expect("reads");
        let direct =
            build_case_assembled(&inputs, &spec, &opts, placement_options(&flags)).expect("builds");
        let plan = |c: &RelaxationCase| c.assembly.clone().expect("an assembly");
        let (ps, pd) = (plan(&session), plan(&direct));
        assert_eq!(direct.phase_free_loops.len(), held, "{:?}", direct.phase_free_loops);
        assert_eq!(direct.phase_free_loops, session.phase_free_loops);
        assert_eq!(pd.start_nm, ps.start_nm);
        assert_eq!(direct.pos_built, session.pos_built);
        assert_eq!(pd.notices, ps.notices);
        let note = if moved {
            "symmetric ring: moved onto the nearest exact C3 ring: the start"
        } else {
            "symmetric ring: not moved onto a ring"
        };
        assert!(pd.notices.iter().any(|n| n.starts_with(note)), "{:?}", pd.notices);
        let start = pd.start_nm.clone().unwrap_or_else(|| direct.pos_built.clone());
        let l = pd.layout.uniform_len().expect("one design");
        assert_eq!(CyclicSymmetry::fit(&start, spec.copies, l).is_ok(), moved);
        let e = |mut c: RelaxationCase| {
            pipeline::score_at(&mut c, &flags, &mut AssemblyState::default(), &start)
                .expect("scores")
                .energy
        };
        let (e_direct, e_session) = (e(direct), e(session));
        assert_eq!(e_direct.to_bits(), e_session.to_bits(), "{e_direct} vs {e_session}");
    }
}

#[test]
fn a_relax_through_the_final_stage_from_its_own_result_returns_its_energy() {
    let (files, spec) = fixture_ring3("session-start-parity-xo");
    let flags = ring3_flags(true);
    assert!(flags.final_stage().is_some());
    let first = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    assert!(first.case.phase_free_loops.is_empty(), "the final stage carries every cage whole");
    // A start at a minimum: the first relax's result when it is within the gradient stop, else
    // the result of a relax from it (since the ramp stages stop at 20,000 iterations this
    // fixture's first relax ends abnormal, a line search at the precision floor, above the stop).
    let s = if first.report.grad_inf_pn <= rnatwine_core::solve::lbfgs::GRAD_STOP_PN {
        first
    } else {
        solve_blocking_assembled(&files, &flags, None, Some(&spec), Some(&first.pos), None)
            .expect("relaxes")
            .expect("not canceled")
    };
    assert!(
        s.report.grad_inf_pn <= rnatwine_core::solve::lbfgs::GRAD_STOP_PN,
        "{}",
        s.report.termination_label()
    );
    let again = solve_blocking_assembled(&files, &flags, None, Some(&spec), Some(&s.pos), None)
        .expect("relaxes")
        .expect("not canceled");
    let (e0, e1) = (s.report.energy_final, again.report.energy_final);
    let moved = rms_nm(&s.pos, &again.pos);
    eprintln!("start parity xo: E {e0:.9} again {e1:.9} moved {moved:.2e} nm");
    let m = again.start_at_minimum.as_ref().expect("the start is at a minimum");
    assert!(m.skipped[0].starts_with("first crossover stage"), "{:?}", m.skipped);
    assert!((e1 - e0).abs() <= 1.0e-6 * e0.abs().max(1.0), "{e1} vs {e0}");
    assert!(moved < 0.05, "moved {moved} nm");
    let sc = score(&files, &flags, None, Some(&spec), &s.pos).expect("scores");
    assert_eq!(sc.scored.energy.to_bits(), e0.to_bits(), "{} vs {e0}", sc.scored.energy);
}

#[test]
fn the_same_coordinates_score_the_same_in_every_term_whatever_the_placement() {
    let (files, spec) = fixture_ring3("session-placement-parity");
    // Two starts of one assembly: the ring step, and the placement walk without it. Since
    // 2026-11-04 the ring step places only the start, so the build (the geometry the rests and
    // the contact term are read from) is the walk's under both, and every term agrees to the bit.
    let set = ring3_flags(false);
    let fit = Flags { assembly_expand: false, ..set.clone() };
    let build = |f: &Flags| {
        build_for(
            &files,
            f,
            None,
            &BuildSpec::Assembled(&spec),
            PhaseGate::Off,
            Baseline::Run,
            None,
            &[],
            None,
        )
        .expect("builds")
        .expect("not canceled")
        .case
    };
    let (mut a, mut b) = (build(&set), build(&fit));
    assert_eq!(a.pos_built, b.pos_built, "one build");
    let start = |c: &rnatwine_core::model::build::RelaxationCase| {
        c.assembly.as_ref().and_then(|p| p.start_nm.clone())
    };
    assert!(start(&a).is_some() && start(&a) != start(&b), "two starts");
    let s = solve_blocking_assembled(&files, &set, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    for (k, at) in [&s.pos, &a.pos_built.clone(), &b.pos_built.clone()].into_iter().enumerate() {
        let ea =
            pipeline::score_at(&mut a, &set, &mut AssemblyState::default(), at).expect("scores");
        let eb =
            pipeline::score_at(&mut b, &fit, &mut AssemblyState::default(), at).expect("scores");
        assert_eq!(ea.terms.len(), eb.terms.len());
        let mut worst = (0.0_f64, "");
        for ((na, va), (nb, vb)) in ea.terms.iter().zip(&eb.terms) {
            assert_eq!(na, nb);
            let rel = (va - vb).abs() / va.abs().max(1.0);
            if rel > worst.0 {
                worst = (rel, na);
            }
            assert_eq!(va.to_bits(), vb.to_bits(), "{na}: {va} vs {vb}");
        }
        eprintln!(
            "placement parity at coordinates {k}: worst relative term difference {:.1e} ({})",
            worst.0, worst.1
        );
    }
}

#[test]
fn tied_ring_starts_are_a_set_and_the_first_in_search_order_is_kept() {
    let (files, spec) = fixture_ring3("session-ring-tie");
    let flags = Flags { kl_family: "loop1:aform".into(), xo_stage: false, ..Flags::adopted() };
    let s = solve_blocking_assembled(&files, &flags, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    let r = s.ring_starts.as_ref().expect("the ring-start search ran");
    let lowest = r.tried.iter().filter_map(|(_, e)| *e).fold(f64::INFINITY, f64::min);
    let want: Vec<RingStart> = r
        .tried
        .iter()
        .filter(|(_, e)| e.is_some_and(|e| e - lowest <= RING_START_TIE_PN_NM))
        .map(|(k, _)| *k)
        .collect();
    eprintln!("ring starts: tried {:?} tied {:?} kept {:?}", r.tried, r.tied, r.kept);
    assert_eq!(r.tied, want);
    assert_eq!(r.kept, want[0], "the first tied start in search order");
    let plan = s.case.assembly.as_ref().expect("an assembly");
    let line = plan.notices.iter().find(|n| n.starts_with("ring starts relaxed")).expect("noted");
    assert_eq!(line.contains("are tied"), want.len() > 1, "{line}");
}

// ── P8c: seam braces read in placement-independent frames ──

/// The three ring starts' flags, as `solve_ring_starts` sets them.
fn ring_start_flags(flags: &Flags) -> Vec<(&'static str, Flags)> {
    vec![
        ("belt-fit", Flags { assembly_expand: false, assembly_belt_chord: false, ..flags.clone() }),
        (
            "belt-chord",
            Flags { assembly_expand: false, assembly_belt_chord: true, ..flags.clone() },
        ),
        ("ring", Flags { assembly_belt: false, ..flags.clone() }),
    ]
}

/// The final-solve case built under `flags` for `spec`.
fn final_case_for(
    files: &DesignFiles,
    flags: &Flags,
    spec: &rnatwine_core::model::assembly::AssemblySpec,
) -> rnatwine_core::model::build::RelaxationCase {
    build_for(
        files,
        &final_model(flags),
        None,
        &BuildSpec::Assembled(spec),
        PhaseGate::Off,
        Baseline::Run,
        None,
        &[],
        None,
    )
    .expect("builds")
    .expect("not canceled")
    .case
}

/// Stretch edges, normalised, with their rests.
fn edge_rests(
    case: &rnatwine_core::model::build::RelaxationCase,
) -> BTreeMap<(usize, usize), Vec<f64>> {
    let s = &case.model.stretch;
    let mut m: BTreeMap<(usize, usize), Vec<f64>> = BTreeMap::new();
    for (n, &(a, b)) in s.edges.iter().enumerate() {
        m.entry((a.min(b), a.max(b))).or_default().push(s.rest_len[n]);
    }
    for v in m.values_mut() {
        v.sort_by(f64::total_cmp);
    }
    m
}

#[test]
fn every_ring_start_placement_builds_one_edge_set_and_scores_its_own_relax() {
    // The ring's three starts place the copies differently; the model each start relaxes is
    // the one a score builds: the same edges (rests to rounding), and each start's relax E is
    // its score E under the run's own flags.
    let (files, spec) = fixture_ring3("session-p8c-starts");
    let flags = Flags::adopted();
    let base = edge_rests(&final_case_for(&files, &flags, &spec));
    let plan_case = final_case_for(&files, &flags, &spec);
    let braces = assembly_seam_braces_for_test(&plan_case);
    eprintln!("p8c ring3: {} brace edge(s) on the frames", braces.len());
    for (name, f) in ring_start_flags(&flags) {
        let Ok(Some(b)) = build_for(
            &files,
            &final_model(&f),
            None,
            &BuildSpec::Assembled(&spec),
            PhaseGate::Off,
            Baseline::Run,
            None,
            &[],
            None,
        ) else {
            continue;
        };
        let got = edge_rests(&b.case);
        assert_eq!(
            got.keys().collect::<Vec<_>>(),
            base.keys().collect::<Vec<_>>(),
            "{name}: the edge set moved with the placement"
        );
        for (e, r) in &got {
            let r0 = &base[e];
            assert_eq!(r.len(), r0.len(), "{name} {e:?}");
            for (x, y) in r.iter().zip(r0) {
                assert!((x - y).abs() <= 1e-12 * y.abs().max(1.0), "{name} {e:?}: rest {x} vs {y}");
            }
        }
        let s = solve_blocking_assembled(&files, &f, None, Some(&spec), None, None)
            .expect("relaxes")
            .expect("not canceled");
        let sc = score(&files, &flags, None, Some(&spec), &s.pos).expect("scores");
        assert!(
            (s.energy - sc.scored.energy).abs() <= 1e-6,
            "{name}: relax E {} score E {}",
            s.energy,
            sc.scored.energy
        );
    }
}

/// The assembly brace set of a built case, sorted.
fn assembly_seam_braces_for_test(
    case: &rnatwine_core::model::build::RelaxationCase,
) -> Vec<((usize, usize), f64)> {
    let plan = case.assembly.as_ref().expect("an assembly");
    rnatwine_core::pipeline::assembly_seam_braces(case, plan, &case.pos_built)
}

#[test]
fn the_brace_set_ignores_join_order_and_copy_labels_and_is_ring_symmetric() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let (files, spec) = fixture_ring3("session-p8c-labels");
    let flags = Flags::adopted();
    let case = final_case_for(&files, &flags, &spec);
    let l = case.assembly.as_ref().expect("plan").design_nt();
    let b0 = assembly_seam_braces_for_test(&case);
    // (i) every order of the three joins: bit for bit
    let j = &spec.joins;
    for joins in [
        vec![j[2].clone(), j[0].clone(), j[1].clone()],
        vec![j[1].clone(), j[2].clone(), j[0].clone()],
    ] {
        let c = final_case_for(&files, &flags, &AssemblySpec { joins, ..spec.clone() });
        let b = assembly_seam_braces_for_test(&c);
        assert_eq!(
            b.iter().map(|x| (x.0, x.1.to_bits())).collect::<Vec<_>>(),
            b0.iter().map(|x| (x.0, x.1.to_bits())).collect::<Vec<_>>(),
            "join order"
        );
    }
    // (i) the copies relabelled (0, 1, 2) -> (0, 2, 1): the same ring, so the same braces mapped
    let sigma = [0usize, 2, 1];
    let key = j[0].a.site.clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let relabelled = AssemblySpec {
        joins: (0..3).map(|k| Join { a: site(sigma[k]), b: site(sigma[(k + 1) % 3]) }).collect(),
        ..spec.clone()
    };
    let c = final_case_for(&files, &flags, &relabelled);
    let map = |i: usize| sigma[i / l] * l + i % l;
    let mut mapped: Vec<((usize, usize), f64)> = b0
        .iter()
        .map(|&((u, v), r)| {
            let (a, b) = (map(u), map(v));
            ((a.min(b), a.max(b)), r)
        })
        .collect();
    mapped.sort_by_key(|x| x.0);
    let b1 = assembly_seam_braces_for_test(&c);
    assert_eq!(
        b1.iter().map(|x| x.0).collect::<Vec<_>>(),
        mapped.iter().map(|x| x.0).collect::<Vec<_>>(),
        "copy labels"
    );
    for (x, y) in b1.iter().zip(&mapped) {
        assert!((x.1 - y.1).abs() <= 1e-12, "relabelled rest {} vs {}", x.1, y.1);
    }
    // (ii) C3: copy k's braces are copy 0's turned by k
    let set: BTreeMap<(usize, usize), f64> = b0.iter().copied().collect();
    for (&(u, v), &r) in &set {
        let turn = |i: usize| (i + l) % (3 * l);
        let (a, b) = (turn(u), turn(v));
        let r1 = set
            .get(&(a.min(b), a.max(b)))
            .unwrap_or_else(|| panic!("brace ({u}, {v}) has no image"));
        assert!((r1 - r).abs() <= 1e-12, "image rest {r1} vs {r}");
    }
    eprintln!("p8c ring3 labels: {} brace edge(s)", b0.len());
}

#[test]
fn the_pdb_b_column_holds_the_rmsf_in_angstrom_and_marks_the_undetermined() {
    let d = scratch("rmsf_column");
    let pdb = d.join("three.pdb");
    let atom = |serial: usize, res: usize| {
        format!(
            "ATOM  {serial:5}  P     G A{res:4}    {:8.3}{:8.3}{:8.3}  1.00  0.00           P",
            serial as f64, 0.0, 0.0
        )
    };
    let lines = [atom(1, 1), atom(2, 1), atom(3, 2), atom(4, 3)];
    std::fs::write(&pdb, format!("HEADER    TEST\n{}\nEND\n", lines.join("\n"))).expect("write");
    let spread = rnatwine_core::solve::modes::Spread {
        rmsf_nm: vec![0.123, 0.2, 150.0],
        modes: Vec::new(),
        undetermined: vec![false, true, false],
    };
    let marked = set_pdb_rmsf_column(&pdb, &spread).expect("column");
    assert_eq!(marked, 2);
    let text = std::fs::read_to_string(&pdb).expect("read");
    assert!(text.contains("NOT A B-FACTOR"), "{text}");
    let b: Vec<&str> =
        text.lines().filter(|l| l.starts_with("ATOM")).map(|l| l[60..66].trim()).collect();
    assert_eq!(b, ["1.23", "1.23", "999.99", "999.99"]);
    let csv = d.join("three.rmsf.csv");
    write_spread_csv(&csv, &spread, None).expect("csv");
    let rows: Vec<String> =
        std::fs::read_to_string(&csv).expect("read").lines().map(str::to_string).collect();
    assert_eq!(rows[0], "nt,copy,rmsf_nm,rmsf_a,undetermined");
    assert_eq!(rows[2], "1,0,0.200000,2.000,1");
}

#[test]
fn an_mmcif_b_column_holds_the_rmsf_and_the_file_still_reads() {
    let d = scratch("rmsf_column_cif");
    let cif = d.join("three.cif");
    let at = |names: &[&str], x: f64| {
        Some(names.iter().map(|n| ((*n).to_string(), [x, 0.0, 0.0])).collect::<Vec<_>>())
    };
    let atoms = vec![at(&["P", "C1'"], 0.0), at(&["P", "C1'"], 6.0), at(&["P", "C1'"], 12.0)];
    rnatwine_pdb::write::write_cif(&cif, &atoms, &['G', 'C', 'A'], &[0], "t", &BTreeMap::new())
        .expect("write");
    let spread = rnatwine_core::solve::modes::Spread {
        rmsf_nm: vec![0.123, 0.2, 150.0],
        modes: Vec::new(),
        undetermined: vec![false, true, false],
    };
    let marked = set_pdb_rmsf_column(&cif, &spread).expect("column");
    assert_eq!(marked, 2);
    let text = std::fs::read_to_string(&cif).expect("read");
    assert!(text.contains("NOT A B-FACTOR"), "{text}");
    // B_iso_or_equiv is the thirteenth column the writer declares.
    let b: Vec<&str> = text
        .lines()
        .filter(|l| l.starts_with("ATOM "))
        .map(|l| l.split_whitespace().nth(12).expect("a B column"))
        .collect();
    assert_eq!(b, ["1.23", "1.23", "999.99", "999.99", "999.99", "999.99"]);
    let back = rnatwine_pdb::pdbread::read_structure(&text).expect("still reads as mmCIF");
    assert_eq!(back.residues.len(), 3, "the note before the loop does not cut the atoms");
}

/// The ring start (`assembly_expand`, the ring-start search's `Ring`, run with
/// `assembly_belt = false`) is a start only: its relaxed coordinates score, under the run's
/// own flags (the belt on), to the energy its relax reports. Before 2026-11-04 the ring step
/// replaced the walk's poses in the build, and the rests it reads, so this three-copy ring of
/// the 120KL alphaKL tile relaxed to 541.798 and scored 541.786 (six copies: 1074.67 against
/// 1102.55).
#[test]
fn the_ring_starts_relaxed_coordinates_score_to_its_relax_energy_under_the_runs_flags() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    let dat = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../library/designs/Nanoring_3x_alphaKL_G_CAA/Nanoring_3x_alphaKL_G_CAA.dat");
    let files = DesignFiles::discover(&dat).expect("the library tile discovers");
    let site = |copy| JoinSite { copy, site: "2".to_string() };
    let spec = AssemblySpec {
        copies: 3,
        joins: (0..3).map(|k| Join { a: site(k), b: site((k + 1) % 3) }).collect(),
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    // Short solves: the identity holds wherever the relax stops.
    let run = Flags { plain_maxiter: 3000, ..Flags::adopted() };
    assert!(run.assembly_belt && run.assembly_expand);
    let ring = Flags { assembly_belt: false, assembly_bent_start: false, ..run.clone() };
    let s = solve_blocking_assembled(&files, &ring, None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    let e = s.report.energy_final;
    let sc = score(&files, &run, None, Some(&spec), &s.pos).expect("scores");
    let rel = (sc.scored.energy - e).abs() / e.abs().max(1.0);
    eprintln!("ring start: relax {e:.6}, scored under the run's flags {:.6}", sc.scored.energy);
    assert!(rel <= 1.0e-6, "relax {e} vs score {} (rel {rel:.1e})", sc.scored.energy);
    let plan = s.case.assembly.as_ref().expect("an assembly");
    assert!(
        plan.notices.iter().any(|n| n.contains("START on a ring") && n.contains("assembly_expand")),
        "{:?}",
        plan.notices
    );
}

/// A facing dimer whose joined loop is named in `clasp_isomer_other` starts from that loop's
/// hairpins turned about their own stems, as any clasp named so does, and the facing pose pairs
/// it in that isomer. Before R7 the facing start was cut with the joined loop as drawn, so the
/// name never reached it: on 6HBC_prog the W1 series' 20 dimers came to 11 distinct states.
#[test]
fn a_facing_dimer_named_for_its_other_isomer_starts_from_the_joined_loops_turned_hairpins() {
    use rnatwine_core::model::assembly::{replicate, AssemblySpec, Join, JoinSite};
    let dat =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../library/designs/6HBC_prog/6HBC_prog.dat");
    let files = DesignFiles::discover(&dat).expect("the library tile discovers");
    let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt).expect("the tile reads");
    let site = |copy| JoinSite { copy, site: "5".to_string() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let start = |other: &str| {
        let flags = Flags {
            clasp_isomer_other: other.to_string(),
            assembly_facing_offset_nm: Some(4.0),
            ..Flags::adopted()
        };
        let (_, plan) = replicate(&inputs, &spec, placement_options(&flags)).expect("a dimer");
        let note =
            plan.notices.iter().find(|n| n.contains("placed FACING")).expect("facing").clone();
        (plan.start_nm.expect("a facing start"), note)
    };
    let (drawn, drawn_note) = start("");
    let (other, other_note) = start("5");
    assert!(
        drawn_note.contains("cut from the drawn tile, this loop in its drawn isomer"),
        "{drawn_note}"
    );
    assert!(
        other_note.contains("loop(s) 5 turned for the other isomer, this loop in its other isomer"),
        "{other_note}"
    );
    // Copy 0's half of loop 5 starts elsewhere: its hairpin is turned 180 degrees about its stem.
    let k = inputs.pkf.kissing_loops.iter().find(|k| k.key == "5").expect("loop 5");
    let moved = (k.fwd_range.0..=k.fwd_range.1)
        .map(|i| {
            let (a, b) = (other.row(i), drawn.row(i));
            ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
        })
        .fold(0.0_f64, f64::max);
    assert!(moved > 1.0, "loop 5's forward half moved only {moved:.3} nm");
}

/// A 4-copy short chain (period 1) of 3-site copies, each copy the last turned `turn_deg` about z
/// and raised 1 nm: its middle unit's screw turns `turn_deg`.
fn screw_chain(turn_deg: f64, energy: f64, label: &str) -> ShortChain {
    let copy = [[2.0, 0.0, 0.0], [2.5, 0.8, 0.3], [1.6, 0.4, -0.5]];
    let mut rows = Vec::new();
    for k in 0..4 {
        let a = (turn_deg * k as f64).to_radians();
        let (s, c) = a.sin_cos();
        for p in copy {
            rows.push([c * p[0] - s * p[1], s * p[0] + c * p[1], p[2] + k as f64]);
        }
    }
    ShortChain {
        label: label.to_string(),
        pos: rnatwine_core::geom::Positions::from_rows(&rows),
        energy,
    }
}

#[test]
fn short_chain_minima_drop_what_lies_above_the_window() {
    use rnatwine_core::model::bent_start as bs;
    let window = bs::SHORT_CHAIN_WINDOW_KT * rnatwine_core::solve::curvature::KT_PN_NM;
    let kept = distinct_short_chains(
        vec![
            screw_chain(36.0, 700.0, "drawn"),
            screw_chain(50.0, 700.0 + window + 1.0, "too high"),
            screw_chain(60.0, 700.0 + window - 1.0, "inside"),
        ],
        3,
        1,
    );
    let labels: Vec<&str> = kept.iter().map(|c| c.label.as_str()).collect();
    assert_eq!(labels, ["drawn", "inside"]);
}

#[test]
fn short_chain_minima_merge_one_energy_at_one_turn_only() {
    let kept = distinct_short_chains(
        vec![
            screw_chain(36.0, 700.0, "drawn"),
            // same energy within the tie, same turn within a degree: the drawn's minimum again
            screw_chain(36.5, 700.0 + RING_START_TIE_PN_NM * 0.5, "same"),
            // same energy, another turn: another minimum
            screw_chain(40.0, 700.0, "other turn"),
            // same turn, another energy: another minimum
            screw_chain(36.0, 700.0 + 3.0 * RING_START_TIE_PN_NM, "other energy"),
        ],
        3,
        1,
    );
    let labels: Vec<&str> = kept.iter().map(|c| c.label.as_str()).collect();
    assert_eq!(labels, ["drawn", "other turn", "other energy"]);
}

#[test]
fn the_screw_chain_fixture_turns_as_built() {
    use rnatwine_core::model::bent_start as bs;
    let c = screw_chain(36.0, 0.0, "x");
    let b = bs::bent_unit(&c.pos, 3, 1);
    assert!((b.turn_deg - 36.0).abs() < 1e-9, "turn {}", b.turn_deg);
}

#[test]
fn a_short_chain_set_round_trips_through_its_file_and_only_for_its_key() {
    let d = scratch("short_chain_file");
    let key = "design|short|flags|seeds [-120.0]";
    let f = short_chain_file(&d, key);
    assert_eq!(f, short_chain_file(&d, key), "one key, one file");
    assert_ne!(f, short_chain_file(&d, "another key"));
    let minima =
        vec![screw_chain(36.0, 743.008221, "the drawing"), screw_chain(47.1, 751.4, "+60 deg")];
    write_short_chains(&f, key, 5, &minima).expect("writes");
    let (tried, back) = read_short_chains(&f, key).expect("reads its own key");
    assert_eq!(tried, 5);
    assert_eq!(back.len(), 2);
    for (a, b) in minima.iter().zip(&back) {
        assert_eq!(a.label, b.label);
        assert_eq!(a.energy.to_bits(), b.energy.to_bits());
        assert_eq!(a.pos.as_slice().len(), b.pos.as_slice().len());
        assert!(a
            .pos
            .as_slice()
            .iter()
            .zip(b.pos.as_slice())
            .all(|(x, y)| x.to_bits() == y.to_bits()));
    }
    assert!(read_short_chains(&f, "another key").is_none(), "another key's set is not read");
    std::fs::write(&f, &std::fs::read(&f).expect("read")[..40]).expect("truncate");
    assert!(read_short_chains(&f, key).is_none(), "a cut file is not read");
}

#[test]
fn the_seed_levels_nest_and_unknown_counts_are_refused() {
    use rnatwine_core::model::bent_start::{SHORT_CHAIN_SEED_LEVELS, SHORT_CHAIN_SEED_TURNS_DEG};
    assert_eq!(SHORT_CHAIN_SEED_LEVELS, [4, 10, 20]);
    assert_eq!(&SHORT_CHAIN_SEED_TURNS_DEG[..4], &[-120.0, -60.0, 60.0, 120.0]);
    let mut seen: Vec<i64> = SHORT_CHAIN_SEED_TURNS_DEG.iter().map(|d| *d as i64).collect();
    seen.sort_unstable();
    seen.dedup();
    assert_eq!(seen.len(), 20, "no seed twice");
    assert!(
        set_start_settings(StartSettings { seeds: Some(7), ..StartSettings::default() }).is_err()
    );
}

#[test]
fn flexibility_keeps_the_soft_motions_of_the_whole_and_leaves_the_model_alone() {
    let fx = rnatwine_fixture::labelled("session-flexibility", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let s = solve_blocking(&files, &Flags::adopted(), None, None, None)
        .expect("solves")
        .expect("a result");
    let n = s.pos.len();
    let f = flexibility(s.case.model.clone(), &s.pos, 1).expect("flexibility");
    assert_eq!(f.spread.rmsf_nm.len(), n);
    assert!(!f.modes.is_empty(), "a relaxed design has soft motions of the whole");
    let share = crate::breathe::COLLECTIVE_SHARE * n as f64;
    assert!(f.modes.iter().all(|m| crate::breathe::moved(m) >= share));
    assert!(f.modes.iter().all(|m| m.lambda > 0.0 && m.vector.len() == 3 * n));
    assert!(f.modes.windows(2).all(|w| w[0].lambda <= w[1].lambda), "softest first");
    // The same model again gives the same spread: the first call changed nothing in it.
    let again = flexibility(s.case.model.clone(), &s.pos, 1).expect("flexibility");
    assert_eq!(again.spread, f.spread);
}

#[test]
fn a_loop_left_open_is_its_own_population_and_draws_no_marker_bond() {
    use crate::scene::{BondKind, FailureMode};
    use rnatwine_core::model::loop_roles::{Role, Roles};
    let fx = rnatwine_fixture::labelled("session-left-open", "open");
    let mut f = DesignFiles::discover(&fx.dat).expect("discover");
    let key = crate::session::loop_roles(&f).expect("roles")[0].key.clone();
    let scene_as = |f: &mut DesignFiles, role: Role| {
        let mut given = Roles::new();
        given.insert(key.clone(), role);
        f.roles = Some(given);
        crate::loader::load_built_files(f, &Flags::adopted(), None).expect("the drawing").scene
    };
    let marker = |s: &crate::scene::Scene| {
        s.bonds.iter().filter(|b| b.kl.is_some() && b.kind != BondKind::Rung).count()
    };

    // Left open: no restraint, so no gap or twist to judge and nothing drawn across the gap.
    let open = scene_as(&mut f, Role::Open);
    let u = &open.kl_units[0];
    assert!(u.left_open);
    assert_eq!(u.failure_mode(), FailureMode::LeftOpen);
    assert!(u.describe().contains("left open"), "{}", u.describe());
    assert_eq!(marker(&open), 0, "a loop left open is not a failed closure");
    let modes: Vec<FailureMode> = open.kl_stats().by_mode.iter().map(|m| m.0).collect();
    assert_eq!(modes, [FailureMode::LeftOpen]);

    // The same loop asked to close is judged, and its open gap is marked.
    let close = scene_as(&mut f, Role::Close);
    let u = &close.kl_units[0];
    assert!(!u.left_open);
    assert_ne!(u.failure_mode(), FailureMode::LeftOpen);
    assert!(marker(&close) > 0, "a closing loop drawn open is spanned by a marker");
}

#[test]
fn driver_first_closes_the_clasps_a_stage_at_a_time_under_the_same_energy() {
    use rnatwine_core::config::KlCloseOrder;
    use rnatwine_core::model::loop_roles::Role;
    let fx = rnatwine_fixture::labelled("session-driver-first", "two_open");
    let mut files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    files.roles = Some(fx.keys.iter().map(|k| (k.clone(), Role::Close)).collect());
    let loops = crate::session::loop_roles(&files).expect("roles");
    assert!(loops.iter().all(|l| l.drawn_open()), "both loops are clasps");
    let together = Flags::adopted();
    let driver = Flags {
        kl_close_order: KlCloseOrder::DriverFirst,
        kl_close_keys: "loop2".into(),
        ..together.clone()
    };
    let s = solve_blocking(&files, &driver, None, None, None).expect("solves").expect("a result");
    let k = s.kl_close.as_ref().expect("the order is recorded");
    let order: Vec<&str> = k.order.iter().map(|o| o.0.as_str()).collect();
    assert_eq!((order, k.chosen_by), (vec!["loop2", "loop1"], "kl_close_keys"));
    assert_eq!(k.stages.len(), 1, "one stage before the usual solves");
    assert_eq!(k.stages[0].active, ["loop2"]);
    assert!(k.stages[0].seated || k.note.is_some(), "a driver not seated is reported");
    // The schedule only: the result scores to its own energy under together's flags.
    let scored = score(&files, &together, None, None, &s.pos).expect("scores");
    assert!(
        (scored.scored.energy - s.energy).abs() <= 1e-9 * s.energy.abs().max(1.0),
        "{} against {}",
        scored.scored.energy,
        s.energy
    );
    // Together takes no stage; a key that is no clasp is refused, naming the clasps.
    let t = solve_blocking(&files, &together, None, None, None).expect("solves").expect("a result");
    assert!(t.kl_close.is_none());
    let wrong = Flags { kl_close_keys: "loop9".into(), ..driver };
    let e = solve_blocking(&files, &wrong, None, None, None).err().expect("refused").to_string();
    assert!(e.contains("loop1, loop2"), "{e}");
}

/// The relax of a design with no map is the relax before the density term existed, bit for bit:
/// the energy and every coordinate as cb14c3a (d4eb5db) computes them on this fixture, at
/// `k_diagonal_bend` 8300 (at 8065: 0x4078_9903_8126_62fe and 0x1162_ce00_f8ee_af1d).
#[test]
fn a_relax_without_a_map_is_bit_identical_to_the_one_before_the_map_term() {
    let fx = rnatwine_fixture::labelled("session-no-map-regression", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let solved = crate::session::solve_blocking(&files, &Flags::adopted(), None, None, None)
        .expect("solves")
        .expect("not canceled");
    // FNV-1a over the coordinates' bits.
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in solved.pos.as_slice() {
        for b in v.to_bits().to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    assert_eq!((solved.energy.to_bits(), h), (0x4078_a884_712e_3e68, 0x83b3_7c8b_33e9_2ccb));
}
