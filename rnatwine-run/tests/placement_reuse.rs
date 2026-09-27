//! Exporting from a structure the 3D view already holds, rather than running the
//! placement pipeline a second time, on a synthetic design.
//!
//! The file must be byte-identical to the one the single-pass path writes, and the
//! validity key has to refuse a structure that no longer describes the coordinates.
//! Solved under the ADOPTED flags, since steric relief is off in the legacy set and relief
//! is the stage the reuse exists to avoid paying twice.

use rnatwine_core::config::Flags;
use rnatwine_pdb::progress::{Control, NoObserver, Observer, ReliefProgress, Stage};
use rnatwine_run::session::{self, AtomisticJob, DesignFiles, ExportKey};

/// A two-loop synthetic design, solved. `tag` keeps each test's scratch files apart.
fn solved(tag: &str) -> session::Solved {
    let f = rnatwine_fixture::labelled(&format!("placement-reuse-{tag}"), "closed");
    let files = DesignFiles::discover(&f.dat).expect("the design triple");
    session::solve_blocking(&files, &Flags::adopted(), None, None, None)
        .expect("solve")
        .expect("no observer, so it cannot cancel")
}

#[test]
fn the_reused_placement_writes_the_same_bytes_as_a_second_pipeline_run() {
    let s = solved("bytes");
    let dir = rnatwine_fixture::scratch("placement-reuse-bytes-out");
    let (two_pass, reused) = (dir.join("two_pass.pdb"), dir.join("reused.pdb"));

    let a = session::export_pdb(&s.files, &s.case, &s.pos, &s.flags, &two_pass)
        .expect("single-pass export");
    let v = session::view_structure(&AtomisticJob::of(&s), 1, &mut NoObserver)
        .expect("view build")
        .expect("NoObserver cannot cancel");
    let b = session::export_pdb_from_placed(&s.files, &s.case, &v.placed, &s.flags, &reused)
        .expect("reused export");

    let x = std::fs::read(&two_pass).expect("read");
    let y = std::fs::read(&reused).expect("read");
    assert!(!x.is_empty());
    assert!(x == y, "the reused placement wrote different bytes");
    assert_eq!((a.n_atoms, a.n_defects), (b.n_atoms, b.n_defects));
    assert!(b.timings.placement_reused, "the report must say the placement was reused");
    assert!(!a.timings.placement_reused);
}

#[test]
fn the_key_refuses_a_structure_the_coordinates_have_moved_under() {
    let s = solved("key");
    let v = session::view_structure(&AtomisticJob::of(&s), 1, &mut NoObserver)
        .expect("view build")
        .expect("NoObserver cannot cancel");

    let live = ExportKey::of(&s.files, &s.case, &s.flags, 1).expect("key");
    assert!(v.is_current_for(&live, &s.pos), "its own key must match");

    // A later solve. Nothing else changes, and the structure is still refused.
    let next = ExportKey { solve: 2, ..live.clone() };
    assert!(!v.is_current_for(&next, &s.pos));

    // Same serial, different export options: the placement would have moved atoms.
    let mut f = s.flags.clone();
    f.steric_relief = !f.steric_relief;
    let other = ExportKey::of(&s.files, &s.case, &f, 1).expect("key");
    assert!(!v.is_current_for(&other, &s.pos));

    // Same key, coordinates nudged: the bitwise test catches it on its own.
    let mut moved = s.pos.clone();
    moved.as_mut_slice()[0] += 1.0e-9;
    assert!(!v.is_current_for(&live, &moved), "a coordinate change slipped past");
}

#[test]
fn the_worker_thread_publishes_progress_and_hands_back_a_writable_structure() {
    // The app's own path, minus egui: spawn, poll, adopt, write. Whether the build
    // outlasts one frame depends on the design's size, so what is asserted is that the
    // worker published progress at all.
    let s = solved("worker");
    let mut h = session::AtomisticHandle::spawn(AtomisticJob::of(&s), 1);
    let v = loop {
        if let Some(o) = h.poll() {
            break match o {
                session::AtomisticOutcome::Done(v) => v,
                session::AtomisticOutcome::Cancelled => panic!("nothing cancelled it"),
                session::AtomisticOutcome::Failed(e) => panic!("{e}"),
            };
        }
        std::thread::sleep(std::time::Duration::from_millis(16));
    };
    assert!(h.last.is_some(), "the worker never published progress");

    let out = rnatwine_fixture::scratch("placement-reuse-worker-out").join("from_worker.pdb");
    let e = session::export_pdb_from_placed(&s.files, &s.case, &v.placed, &s.flags, &out)
        .expect("write from the worker's structure");
    assert!(e.timings.placement_reused);
    assert!(e.n_atoms > 0);
}

#[test]
fn a_cancelled_build_yields_no_structure() {
    /// Stops at the first stage it is told about.
    struct StopAtOnce;
    impl Observer for StopAtOnce {
        fn on_stage(&mut self, _s: Stage) -> Control {
            Control::Stop
        }
    }
    let s = solved("cancel");
    let out = session::view_structure(&AtomisticJob::of(&s), 1, &mut StopAtOnce)
        .expect("a stop is not an error");
    assert!(out.is_none(), "a cancelled build returned a structure");
}

#[test]
fn the_relief_pass_reports_every_round_it_runs() {
    /// Records the stages and the relief reports.
    #[derive(Default)]
    struct Log {
        stages: Vec<Stage>,
        round_ends: Vec<usize>,
        iterates: usize,
    }
    impl Observer for Log {
        fn on_stage(&mut self, s: Stage) -> Control {
            self.stages.push(s);
            Control::Continue
        }
        fn on_relief(&mut self, p: &ReliefProgress) -> Control {
            if p.round_end {
                self.round_ends.push(p.round);
            } else {
                self.iterates += 1;
            }
            Control::Continue
        }
    }
    let s = solved("relief");
    let mut log = Log::default();
    let v = session::view_structure(&AtomisticJob::of(&s), 1, &mut log)
        .expect("view build")
        .expect("it was never asked to stop");
    assert!(log.stages.contains(&Stage::Relief), "the relief stage did not report");
    assert!(v.placed.report.relief.ran, "relief is on under the adopted flags");
    assert_eq!(
        log.round_ends,
        (0..v.placed.report.relief.rounds.len()).collect::<Vec<_>>(),
        "one report per relief round, in order"
    );
    assert!(
        log.iterates > log.round_ends.len(),
        "relief reported only at round boundaries: {} iterate report(s)",
        log.iterates
    );
}
