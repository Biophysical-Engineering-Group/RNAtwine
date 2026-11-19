use super::*;
use std::collections::HashSet;

use crate::session::solve_blocking_assembled;

/// `classify` against a folder holding exactly `present`.
fn classify_in(path: &str, present: &[&str]) -> Result<Opens> {
    let on_disk: HashSet<PathBuf> = present.iter().map(PathBuf::from).collect();
    classify(Path::new(path), |p| on_disk.contains(p))
}

#[test]
fn a_design_file_opens_as_a_design_whichever_of_its_files_is_picked() {
    let design = ["/d/a.dat", "/d/a.txt", "/d/a_forces.txt", "/d/a.top"];
    for pick in design {
        let got = classify_in(pick, &design).expect("a design");
        assert_eq!(got, Opens::Design(PathBuf::from(pick)), "{pick}");
    }
    // A .dat and its .txt are a design; the .top beside them does not make it an import.
    let got = classify_in("/d/a.DAT", &["/d/a.DAT", "/d/a.txt", "/d/a.top"]).expect("a design");
    assert_eq!(got, Opens::Design(PathBuf::from("/d/a.DAT")));
}

#[test]
fn a_configuration_with_only_its_topology_beside_it_is_imported() {
    let oxrna = |dat: &str, top: &str| {
        Opens::Import(Input::Oxrna { top: PathBuf::from(top), dat: PathBuf::from(dat) })
    };
    let files = ["/d/o.dat", "/d/o.top"];
    assert_eq!(classify_in("/d/o.dat", &files).expect("imports"), oxrna("/d/o.dat", "/d/o.top"));
    // The topology picked finds its configuration.
    assert_eq!(classify_in("/d/o.top", &files).expect("imports"), oxrna("/d/o.dat", "/d/o.top"));
    let files = ["/d/t.oxdna", "/d/t.top"];
    assert_eq!(
        classify_in("/d/t.oxdna", &files).expect("imports"),
        oxrna("/d/t.oxdna", "/d/t.top")
    );
}

#[test]
fn structures_runs_and_pyfurnace_designs_are_told_by_extension() {
    for pick in ["/d/s.pdb", "/d/s.cif", "/d/s.mmCIF", "/d/s.ENT"] {
        let got = classify_in(pick, &[pick]).expect("a structure");
        assert_eq!(got, Opens::Import(Input::Structure(PathBuf::from(pick))), "{pick}");
    }
    assert_eq!(classify_in("/d/r.rtrun", &[]).expect("a run"), Opens::Run("/d/r.rtrun".into()));
    assert_eq!(classify_in("/d/R.RTRUN", &[]).expect("a run"), Opens::Run("/d/R.RTRUN".into()));
    assert_eq!(
        classify_in("/d/p.json", &[]).expect("a pyFuRNAce design"),
        Opens::Pyfurnace("/d/p.json".into())
    );
}

#[test]
fn a_file_that_says_nothing_of_what_it_is_is_refused_with_the_reason() {
    let err = classify_in("/d/lone.dat", &["/d/lone.dat"]).expect_err("refused").to_string();
    assert!(err.contains(".txt") && err.contains(".top"), "{err}");
    let err = classify_in("/d/lone.oxdna", &["/d/lone.oxdna"]).expect_err("refused").to_string();
    assert!(err.contains(".top"), "{err}");
    let err = classify_in("/d/lone.top", &["/d/lone.top"]).expect_err("refused").to_string();
    assert!(err.contains(".dat"), "{err}");
    // An extension the app does not read names every one it does.
    let err = classify_in("/d/picture.png", &[]).expect_err("refused").to_string();
    for e in extensions() {
        assert!(err.contains(&format!(".{e}")), "{e} missing from: {err}");
    }
}

#[test]
fn every_extension_the_list_names_opens_as_something_given_its_companions() {
    let all = extensions();
    let unique: HashSet<&&str> = all.iter().collect();
    assert_eq!(unique.len(), all.len(), "an extension listed twice: {all:?}");
    for e in &all {
        let pick = format!("/d/x.{e}");
        let companions = ["/d/x.dat", "/d/x.txt", "/d/x.top"];
        let mut present: Vec<&str> = companions.to_vec();
        present.push(&pick);
        assert!(classify_in(&pick, &present).is_ok(), ".{e} is listed but not opened");
    }
}

#[test]
fn a_run_is_named_for_its_design_and_number_and_never_replaces_a_file() {
    assert_eq!(run_file_name("tile", 3), "tile_run3.rtrun");
    let dir = Path::new("/out");
    let taken: HashSet<PathBuf> = ["/out/tile_run3.rtrun", "/out/tile_run3_2.rtrun", "/out/plain"]
        .iter()
        .map(PathBuf::from)
        .collect();
    let free = |name: &str| unused_path(dir, name, |p| taken.contains(p));
    assert_eq!(free("tile_run1.rtrun"), PathBuf::from("/out/tile_run1.rtrun"));
    assert_eq!(free("tile_run3.rtrun"), PathBuf::from("/out/tile_run3_3.rtrun"));
    assert_eq!(free("plain"), PathBuf::from("/out/plain_2"));
}

#[test]
fn a_run_whose_design_has_moved_is_refused_by_name() {
    let fx = rnatwine_fixture::labelled("open-moved", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("discovers");
    let s = solve_blocking_assembled(&files, &Flags::adopted(), None, None, None, None)
        .expect("relaxes")
        .expect("not canceled");
    let mut run = s.to_runfile(None);
    run.dat = fx.dir.join("gone").join("fixture.dat");
    let err = format!("{:#}", restore(&run).err().expect("refused"));
    assert!(err.contains("no longer where it was saved from"), "{err}");
    let mut run = s.to_runfile(Some((fx.dir.join("ref.dat"), fx.dir.join("ref.txt"))));
    run.dat.clone_from(&files.dat);
    let err = format!("{:#}", restore(&run).err().expect("refused"));
    assert!(err.contains("reference design file"), "{err}");
}

/// Relax `files` (as `spec` assembles it), save the run, read it back and restore it.
fn save_and_restore(
    files: &DesignFiles,
    spec: Option<&AssemblySpec>,
    tag: &str,
) -> (Solved, RunFile, Solved) {
    let s = solve_blocking_assembled(files, &Flags::adopted(), None, spec, None, None)
        .expect("relaxes")
        .expect("not canceled");
    let path = rnatwine_fixture::scratch(tag).join("run.rtrun");
    s.to_runfile(None).save(&path).expect("saves");
    let run = RunFile::load(&path).expect("loads");
    let back = restore(&run).expect("restores");
    (s, run, back)
}

/// A restored run is the saved one: its coordinates, energy and every recorded metric.
fn assert_restored(what: &str, s: &Solved, run: &RunFile, back: &Solved) {
    let (e0, e1) = (run.summary.energy, back.report.energy_final);
    eprintln!(
        "restored {what}: saved E {e0:.12}, restored E {e1:.12} (bitwise equal: {}), strain-map E \
         {:.12}, {} ({} iteration(s) recorded)",
        e0.to_bits() == e1.to_bits(),
        back.energy,
        back.report.termination_label(),
        back.report.n_iter
    );
    assert!((e1 - e0).abs() <= 1e-12 * e0.abs(), "{e1} vs {e0}");
    assert_eq!(back.pos.as_slice(), run.pos.as_slice(), "the saved coordinates, untouched");
    assert_eq!(back.flags, run.flags);
    assert_eq!(back.assembly, run.assembly);
    assert_eq!(back.report.termination, s.report.termination);
    assert_eq!((back.report.n_iter, back.solve_s), (run.summary.n_iter, run.summary.solve_s));
    assert_eq!(back.report.kl_formed_n(), run.summary.kl_formed.0);
    assert_eq!(back.report.n_clashes_045, run.summary.n_clashes_045);
    for (k, r) in back.report.kl.iter().zip(&run.summary.kl_detail) {
        assert_eq!(k.key, r.key);
        assert!(
            (k.gap_ang - r.gap_ang).abs() < 1e-9,
            "{}: gap {} vs {}",
            k.key,
            k.gap_ang,
            r.gap_ang
        );
    }
    assert_eq!(back.case.pos_built.len(), run.pos.len());
}

#[test]
fn a_restored_tile_is_its_saved_run_without_a_solve() {
    let fx = rnatwine_fixture::labelled("open-restore-tile", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("discovers");
    let (s, run, back) = save_and_restore(&files, None, "open-restore-tile-run");
    assert_restored("tile", &s, &run, &back);
}

#[test]
fn a_restored_assembly_is_built_in_the_junction_state_it_kept() {
    use rnatwine_core::model::assembly::{Join, JoinSite};
    let fx = rnatwine_fixture::labelled("open-restore-dimer", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("discovers");
    let site = |copy| JoinSite { copy, site: fx.first_key().to_string() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let (s, run, back) = save_and_restore(&files, Some(&spec), "open-restore-dimer-run");
    assert_eq!(back.pivots, s.pivots, "the junction state the run kept");
    assert_restored("dimer", &s, &run, &back);
}

#[test]
fn termination_labels_read_back_as_written() {
    use Termination as T;
    for t in
        [T::Converged, T::IterationCap, T::Settled, T::Stalled, T::Abnormal, T::NewtonConverged]
    {
        assert_eq!(termination_of(t.as_str()), t);
    }
    assert_eq!(termination_of("not a label"), T::Abnormal);
}

/// A run file of no coordinates, for the case comparison alone.
fn record() -> RunFile {
    let s = crate::runfile::Summary {
        n_nt: 0,
        energy: 0.0,
        termination: "converged".into(),
        stalled: false,
        grad_ratio: f64::NAN,
        grad_inf_pn: f64::NAN,
        n_iter: 0,
        kl_formed: (0, 0),
        kl_detail: Vec::new(),
        n_clashes_045: 0,
        n_contacts_soft: 0,
        barriers: None,
        rmsd_nm: 0.0,
        stacks: (0, 0),
        winding_defects: None,
        solve_s: 0.0,
        ramp: Vec::new(),
    };
    RunFile {
        design: "d".into(),
        dat: PathBuf::from("/d/d.dat"),
        forces: PathBuf::from("/d/d_forces.txt"),
        txt: PathBuf::from("/d/d.txt"),
        reference: None,
        flags: Flags::adopted(),
        assembly: None,
        roles: None,
        phase_held: None,
        start_at_minimum: None,
        pos: rnatwine_core::geom::Positions::from_rows(&[]),
        pos_built: rnatwine_core::geom::Positions::from_rows(&[]),
        summary: s,
    }
}

#[test]
fn two_runs_share_a_case_only_under_one_model() {
    use rnatwine_core::model::assembly::{Join, JoinSite};
    use rnatwine_core::model::junction_state::JunctionPivot;
    let base = record();
    let with = |f: &dyn Fn(&mut RunFile)| {
        let mut r = record();
        f(&mut r);
        r
    };
    assert!(shares_case(&base, &base));
    // Flags that choose only the start: the same case.
    let start_only: [&dyn Fn(&mut RunFile); 6] = [
        &|r| r.flags.quick_start = !r.flags.quick_start,
        &|r| r.flags.assembly_facing_offset_nm = Some(1.5),
        &|r| r.flags.assembly_belt = !r.flags.assembly_belt,
        &|r| r.flags.assembly_belt_chord = !r.flags.assembly_belt_chord,
        &|r| r.flags.assembly_expand = !r.flags.assembly_expand,
        &|r| r.flags.assembly_bent_start = !r.flags.assembly_bent_start,
    ];
    for (k, f) in start_only.iter().enumerate() {
        assert!(shares_case(&base, &with(f)), "start-only change {k}");
    }
    // Anything else in the model: another case, though the nucleotides are as many.
    let two = |joins: Vec<(usize, usize)>, pivots: Vec<JunctionPivot>| {
        let site = |copy| JoinSite { copy, site: "0_1".into() };
        Some(AssemblySpec {
            copies: 2,
            joins: joins.into_iter().map(|(a, b)| Join { a: site(a), b: site(b) }).collect(),
            lattice: None,
            pivots,
            per_copy: Vec::new(),
        })
    };
    let dimer = with(&|r| r.assembly = two(vec![(0, 1), (1, 0)], Vec::new()));
    let model: [&dyn Fn(&mut RunFile); 5] = [
        &|r| r.flags.k_stack_scale *= 0.5,
        &|r| r.dat = PathBuf::from("/e/d.dat"),
        &|r| r.reference = Some((PathBuf::from("/r.dat"), PathBuf::from("/r.txt"))),
        &|r| {
            r.roles =
                Some([("0_1".to_string(), rnatwine_core::model::loop_roles::Role::Open)].into());
        },
        &|r| r.assembly = two(vec![(0, 1), (1, 0)], Vec::new()),
    ];
    for (k, f) in model.iter().enumerate() {
        assert!(!shares_case(&base, &with(f)), "model change {k}");
    }
    // An assembly's joins in another order are the same assembly; another junction state is not.
    let reordered = with(&|r| r.assembly = two(vec![(1, 0), (0, 1)], Vec::new()));
    assert!(shares_case(&dimer, &reordered));
    let pivoted = with(&|r| {
        r.assembly =
            two(vec![(0, 1), (1, 0)], vec![JunctionPivot { steps: [3, 9, 15, 21], turn: 1 }]);
    });
    assert!(!shares_case(&dimer, &pivoted));
}
