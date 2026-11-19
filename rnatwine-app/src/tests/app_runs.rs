use super::*;
use std::time::{Duration, Instant};

use crate::app::Step;
use rnatwine_core::config::Flags;
use rnatwine_run::provenance::dat_provenance_path;
use rnatwine_run::runfile::Summary;

/// Run the app's workers to the end as frames would: the drawing, the relax, a rebuilt case.
fn drive(app: &mut RnatwineApp) {
    let t0 = Instant::now();
    loop {
        app.poll_drawing();
        app.poll_solve();
        app.poll_runs();
        if app.job.is_none() && app.drawing.is_none() && !app.runs.busy() {
            return;
        }
        assert!(t0.elapsed() < Duration::from_secs(900), "the workers did not end: {}", app.status);
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// The fixture opened in a new session and relaxed once under each flag set, in order.
fn relaxed(tag: &str, arms: &[Flags]) -> (rnatwine_fixture::Fixture, RnatwineApp) {
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let mut app = RnatwineApp::blank();
    app.adopt(&fx.dat);
    drive(&mut app);
    for f in arms {
        app.flags = f.clone();
        app.start_solve();
        assert!(app.job.is_some(), "not started: {:?}", app.load_error);
        drive(&mut app);
        assert!(app.solved.is_some(), "not relaxed: {} {:?}", app.status, app.load_error);
    }
    (fx, app)
}

/// The adopted flags with the stacking stiffness halved: a second run that ends elsewhere.
fn softer() -> Flags {
    Flags { k_stack_scale: 0.5 * Flags::adopted().k_stack_scale, ..Flags::adopted() }
}

/// A run file of no coordinates, for the bookkeeping alone.
fn record(design: &str) -> RunFile {
    RunFile {
        design: design.into(),
        dat: PathBuf::from(format!("/d/{design}.dat")),
        forces: PathBuf::from(format!("/d/{design}_forces.txt")),
        txt: PathBuf::from(format!("/d/{design}.txt")),
        reference: None,
        flags: Flags::adopted(),
        assembly: None,
        roles: None,
        phase_held: None,
        start_at_minimum: None,
        pos: Positions::from_rows(&[]),
        pos_built: Positions::from_rows(&[]),
        summary: Summary {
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
        },
    }
}

#[test]
fn a_record_goes_with_its_run_when_the_history_drops_it() {
    let mut r = RunRecords::default();
    for id in [1, 2, 3] {
        r.capture(id, record(&format!("d{id}")));
    }
    r.prune(&[2, 3, 4]);
    assert_eq!(r.ids(), vec![2, 3]);
    assert_eq!(r.get(2).map(|x| x.design.as_str()), Some("d2"));
    r.prune(&[]);
    assert!(r.ids().is_empty(), "a design closed clears every record");
}

#[test]
fn every_run_is_saved_as_it_was_solved_and_a_file_already_there_is_kept() {
    let (fx, mut app) = relaxed("app-runs-save", &[Flags::adopted(), softer()]);
    assert_eq!(app.runs.records.ids(), vec![1, 2]);
    for id in [1, 2] {
        let (rec, e) = (app.runs.records.get(id).expect("recorded"), app.history.get(id).unwrap());
        assert_eq!(rec.pos.as_slice(), e.pos.as_slice(), "run #{id}'s coordinates");
        assert_eq!(rec.flags, e.flags, "run #{id}'s flags, not the live ones");
        assert_eq!(rec.summary.energy.to_bits(), e.report.energy_final.to_bits());
    }
    assert_ne!(app.history.get(1).unwrap().energy, app.history.get(2).unwrap().energy);
    assert_eq!(app.unsaved(), 2);

    let dir = fx.dir.join("saved");
    std::fs::create_dir_all(&dir).expect("a folder");
    let there = dir.join("fixture_run1.rtrun");
    std::fs::write(&there, "not a run").expect("writes");
    let (written, renamed, failed) = app.save_all_to(&dir);
    assert!(failed.is_empty(), "{failed:?}");
    let names: Vec<String> = written.iter().map(|(_, p)| crate::app::file_label(p)).collect();
    assert_eq!(names, ["fixture_run1_2.rtrun", "fixture_run2.rtrun"]);
    assert_eq!(renamed, ["fixture_run1_2.rtrun"]);
    assert_eq!(std::fs::read_to_string(&there).expect("reads"), "not a run", "kept as it was");
    let back = RunFile::load(dir.join("fixture_run1_2.rtrun")).expect("loads");
    assert_eq!(back.pos.as_slice(), app.history.get(1).unwrap().pos.as_slice());
    assert_eq!(app.unsaved(), 0, "the list and the rail's count agree");
    let (again, _, _) = app.save_all_to(&dir);
    assert!(again.is_empty(), "a saved run is not written again");
}

#[test]
fn an_earlier_run_on_screen_is_exported_over_its_own_case() {
    let (fx, mut app) = relaxed("app-runs-export", &[Flags::adopted()]);
    let write = |app: &RnatwineApp, name: &str| {
        let p = fx.dir.join(name);
        let run = app.export_parts().expect("the run on screen exports");
        session::write_relaxed_dat_of(run, &p).expect("writes");
        let side = std::fs::read_to_string(dat_provenance_path(&p)).expect("a sidecar");
        (std::fs::read(&p).expect("reads"), side)
    };
    assert_eq!(app.run_on_screen(), Some(1));
    let first = write(&app, "first_latest.dat");

    app.flags = softer();
    app.start_solve();
    drive(&mut app);
    assert_eq!((app.run_on_screen(), app.solved_run), (Some(2), Some(2)));
    let second = write(&app, "second.dat");
    assert_ne!(first.0, second.0, "two runs, two structures");

    // Run 1, of another model, back on screen: shown on its own restored case, and exported
    // from it, never from the latest run's.
    assert!(!app.shares_latest_case(1), "another stacking stiffness is another model");
    app.show_run(1);
    assert_eq!(app.run_on_screen(), Some(2), "shown once its case is restored");
    assert!(app.status.contains("restoring"), "{}", app.status);
    drive(&mut app);
    assert_eq!(app.run_on_screen(), Some(1), "{} {:?}", app.status, app.load_error);
    let Some((1, CaseJob::Ready(c))) = &app.runs.case else {
        panic!("not restored: {:?}", app.runs.case.as_ref().map(|c| c.0));
    };
    let (now, then) = c.energy;
    eprintln!("run 1 restored: E {now:.12} at its coordinates, recorded {then:.12}");
    let drawn = app.loaded.as_ref().expect("drawn").scene.energy_total;
    assert_eq!(drawn.to_bits(), now.to_bits(), "the scene's energy is its own model's");
    assert!((now - then).abs() <= 1e-9 * then.abs(), "{now} vs {then}");
    let again = write(&app, "first_on_screen.dat");
    assert_eq!(first.0, again.0, "the .dat of run 1, written while run 2 was the latest");
    assert_eq!(first.1, again.1, "and its sidecar");

    // A PDB of run 1 from its rebuilt case, its B-factors filled with its own RMSF.
    let pdb = fx.dir.join("first.pdb");
    app.start_run_pdb(1, pdb.clone());
    drive(&mut app);
    let e = app.last_export.as_ref().expect("written");
    assert!(e.n_atoms > 0 && pdb.is_file(), "{}", app.status);
    assert!(app.status.contains("B-factor column of first.pdb"), "{}", app.status);

    app.show_run(2);
    assert_eq!(write(&app, "second_again.dat").0, second.0);
}

#[test]
fn a_run_that_differs_only_in_its_start_is_shown_on_the_latest_case_at_once() {
    let belt = Flags { assembly_belt: !Flags::adopted().assembly_belt, ..Flags::adopted() };
    let (_fx, mut app) = relaxed("app-runs-guard", &[Flags::adopted(), belt]);
    assert!(app.shares_latest_case(1));
    app.show_run(1);
    assert_eq!(app.run_on_screen(), Some(1), "no restore for a start-only change");
    assert!(app.runs.case.is_none(), "nothing was restored");
    assert!(app.export_parts().is_none(), "its exports still wait for its own case");
    app.prepare_exports();
    drive(&mut app);
    assert!(app.export_parts().is_some());
}

#[test]
fn a_run_file_reopens_as_a_saved_run_with_its_energy_and_settings() {
    let (fx, mut app) = relaxed("app-runs-reopen", &[softer()]);
    let saved = fx.dir.join("fixture_run1.rtrun");
    app.save_run_to(1, &saved).expect("saves");
    let run = RunFile::load(&saved).expect("loads");

    // Another session: the design opens under the run's settings, and the run is restored.
    let mut b = RnatwineApp::blank();
    b.open_path(&saved);
    assert!(b.runs.busy() && b.job.is_none(), "restored, not solved: {:?}", b.load_error);
    drive(&mut b);
    let s = b.solved.as_ref().expect("reopened");
    let id = b.solved_run.expect("a run");
    let (e0, e1) = (run.summary.energy, s.report.energy_final);
    eprintln!(
        "reopened: saved E {e0:.12} ({}), restored E {e1:.12} ({}), bitwise equal {}; {}",
        run.summary.termination_label(),
        s.report.termination_label(),
        e0.to_bits() == e1.to_bits(),
        b.status
    );
    assert!((e1 - e0).abs() <= 1e-12 * e0.abs(), "{e1} vs {e0}");
    assert_eq!(s.pos.as_slice(), run.pos.as_slice(), "the saved coordinates, untouched");
    assert_eq!(s.report.termination, app.history.get(1).unwrap().report.termination);
    assert!(b.status.contains("as saved"), "{}", b.status);
    assert_eq!(b.flags, run.flags, "the live flags are the run's");
    assert_eq!(s.flags, run.flags);
    assert!(b.saved_runs.contains(&id) && b.unsaved() == 0, "the run is its file");
    assert_eq!(b.runs.records.ids(), vec![id]);
    assert!(b.status.contains("opened as run #"), "{}", b.status);
    assert_eq!(b.runs.records.get(id).map(|r| r.summary.clone()), Some(run.summary.clone()));
    assert_eq!(b.files.as_ref().map(|f| f.name.as_str()), Some("fixture"));

    // In the session the run came from, it joins the runs already there.
    app.open_path(&saved);
    drive(&mut app);
    assert_eq!(app.history.len(), 2, "{}", app.status);
}

#[test]
fn open_reads_what_a_file_is_and_says_why_it_cannot() {
    let fx = rnatwine_fixture::labelled("app-runs-open", "closed");
    let mut app = RnatwineApp::blank();
    let png = fx.dir.join("picture.png");
    app.open_path(&png);
    let e = app.load_error.clone().unwrap_or_default();
    assert!(e.contains("not a file RNAtwine reads") && e.contains(".rtrun"), "{e}");
    app.open_path(&fx.txt);
    assert!(app.load_error.is_none() && app.files.is_some(), "{:?}", app.load_error);
    assert_eq!(app.step, Step::Build);
    // A run file of a design no longer there says so, and nothing is opened.
    let mut gone = record("vanished");
    gone.dat = fx.dir.join("elsewhere").join("vanished.dat");
    let p = fx.dir.join("vanished.rtrun");
    gone.save(&p).expect("saves");
    app.open_path(&p);
    let e = app.load_error.clone().unwrap_or_default();
    assert!(e.contains("no longer where it was saved from"), "{e}");
    assert!(app.job.is_none());
}
