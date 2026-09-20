//! Exporting from a structure the 3D view already holds, rather than running the
//! placement pipeline a second time.
//!
//! Two things have to hold at once and neither is interesting alone: the file must be
//! byte-identical to the one the single-pass path writes, and the second pass must not
//! be paid. The third test is the one that keeps the first two honest — the validity
//! key has to refuse a structure that no longer describes the coordinates.
//!
//! `#[ignore]`d: each test solves and exports a real design. Run with
//! `cargo test --release -p rnatwine-run --test export_reuse -- --ignored --nocapture`.

use std::path::PathBuf;

use rnatwine_core::config::Flags;
use rnatwine_run::session::{self, AtomisticJob, DesignFiles, ExportKey};

mod common;

fn scratch() -> PathBuf {
    let d = std::env::temp_dir().join("rnatwine_export_reuse");
    std::fs::create_dir_all(&d).expect("scratch");
    d
}

/// The smallest fixture the registry resolves, solved under the ADOPTED flags.
///
/// Adopted rather than legacy because `steric_relief` is off in the legacy set, and
/// relief is the stage this whole change is about: an A/B that skips it would prove
/// nothing about the cost that is actually being paid twice.
fn solve_smallest() -> Option<(session::Solved, String)> {
    // `RNATWINE_REUSE_DESIGN` picks a specific fixture instead, for measuring the
    // saving on a design whose relief dominates rather than on the cheapest one. A
    // value that is a path to an existing file is taken as the design itself, so a
    // design outside the registry can be measured without being named in the source.
    let want = std::env::var("RNATWINE_REUSE_DESIGN").ok();
    if let Some(p) = want.as_ref().map(PathBuf::from).filter(|p| p.is_file()) {
        let files = DesignFiles::discover(&p).expect("the design triple");
        let name = files.name.clone();
        let s = session::solve_blocking(&files, &Flags::adopted(), None, None, None)
            .expect("solve")
            .expect("no observer, so it cannot cancel");
        return Some((s, name));
    }
    let mut best: Option<(usize, String, DesignPaths)> = None;
    for n in common::all_names() {
        if want.as_ref().is_some_and(|w| w != &n) {
            continue;
        }
        let Some(d) = common::optional_design(&n) else { continue };
        let Ok(text) = std::fs::read_to_string(&d.dat) else { continue };
        let n_nt = text.lines().count().saturating_sub(3);
        if best.as_ref().is_none_or(|(m, _, _)| n_nt < *m) {
            best = Some((n_nt, n.clone(), d));
        }
    }
    let (_, name, d) = best?;
    let files = DesignFiles::discover(&d.dat).expect("the design triple");
    let refs = d.reference.map(|(rd, _)| {
        let f = DesignFiles::discover(&rd).expect("reference design");
        (f.dat, f.txt)
    });
    let s = session::solve_blocking(&files, &Flags::adopted(), refs.as_ref(), None, None)
        .expect("solve")
        .expect("no observer, so it cannot cancel");
    Some((s, name))
}

type DesignPaths = common::DesignPaths;

#[test]
#[ignore = "solves and exports a real design; run with --ignored"]
fn the_reused_placement_writes_the_same_bytes_as_a_second_pipeline_run() {
    let Some((solved, name)) = solve_smallest() else {
        println!("SKIP: no design registry configured");
        return;
    };
    let dir = scratch();
    let two_pass = dir.join("two_pass.pdb");
    let reused = dir.join("reused.pdb");

    // The old path: the Export button ran the whole pipeline for itself.
    let t = std::time::Instant::now();
    let a = session::export_pdb(&solved.files, &solved.case, &solved.pos, &solved.flags, &two_pass)
        .expect("single-pass export");
    let single_ms = t.elapsed().as_secs_f64() * 1.0e3;

    // The new path: the view builds it once, the export writes what is already there.
    let t = std::time::Instant::now();
    let v = session::view_structure(
        &AtomisticJob::of(&solved),
        1,
        &mut rnatwine_pdb::progress::NoObserver,
    )
    .expect("view build")
    .expect("NoObserver cannot cancel");
    let view_ms = t.elapsed().as_secs_f64() * 1.0e3;

    let t = std::time::Instant::now();
    let b = session::export_pdb_from_placed(
        &solved.files,
        &solved.case,
        &v.placed,
        &solved.flags,
        &reused,
    )
    .expect("reused export");
    let write_ms = t.elapsed().as_secs_f64() * 1.0e3;

    let x = std::fs::read(&two_pass).expect("read");
    let y = std::fs::read(&reused).expect("read");
    assert_eq!(x.len(), y.len(), "{name}: the two files differ in length");
    assert!(x == y, "{name}: the reused placement wrote different bytes");
    assert_eq!(a.n_atoms, b.n_atoms);
    assert_eq!(a.n_defects, b.n_defects);

    // The point of the change, in the numbers the user feels.
    println!(
        "{name}: single pass {single_ms:.0} ms | view build {view_ms:.0} ms | \
         export from it {write_ms:.0} ms  ({} bytes, identical)",
        x.len()
    );
    println!(
        "  relief was {:.0} ms of the placement and is paid ONCE, not twice",
        v.placed.report.timings.relief_ms
    );
    assert!(
        write_ms < single_ms * 0.5,
        "{name}: the reused write took {write_ms:.0} ms against a {single_ms:.0} ms \
         single pass — the placement is still being re-run"
    );
    assert!(b.timings.placement_reused, "the report must say the placement was reused");
    assert!(!a.timings.placement_reused);
}

#[test]
#[ignore = "solves a real design; run with --ignored"]
fn the_key_refuses_a_structure_the_coordinates_have_moved_under() {
    let Some((solved, name)) = solve_smallest() else {
        println!("SKIP: no design registry configured");
        return;
    };
    let v = session::view_structure(
        &AtomisticJob::of(&solved),
        1,
        &mut rnatwine_pdb::progress::NoObserver,
    )
    .expect("view build")
    .expect("NoObserver cannot cancel");

    let live = ExportKey::of(&solved.files, &solved.case, &solved.flags, 1).expect("key");
    assert!(v.is_current_for(&live, &solved.pos), "{name}: its own key must match");

    // A later solve. Nothing else changes, and the structure is still refused.
    let next = ExportKey { solve: 2, ..live.clone() };
    assert!(!v.is_current_for(&next, &solved.pos));

    // Same serial, different export options: the placement would have moved atoms.
    let mut f = solved.flags.clone();
    f.steric_relief = !f.steric_relief;
    let other = ExportKey::of(&solved.files, &solved.case, &f, 1).expect("key");
    assert!(!v.is_current_for(&other, &solved.pos));

    // Same key, coordinates nudged: the second half of the test catches it on its own,
    // which is what makes a mismanaged serial survivable.
    let mut moved = solved.pos.clone();
    moved.as_mut_slice()[0] += 1.0e-9;
    assert!(
        !v.is_current_for(&live, &moved),
        "{name}: a coordinate change slipped past the bitwise test"
    );
}

#[test]
#[ignore = "solves and exports a real design; run with --ignored"]
fn the_worker_thread_reports_progress_and_hands_back_a_writable_structure() {
    // The app's own path, minus egui: spawn, poll at frame rate, adopt, write. The
    // progress channel has to deliver something during the wait, or the window is
    // still blank while the user waits.
    let Some((solved, name)) = solve_smallest() else {
        println!("SKIP: no design registry configured");
        return;
    };
    let mut h = session::AtomisticHandle::spawn(AtomisticJob::of(&solved), 1);
    let mut polls = 0usize;
    let mut lines = 0usize;
    let v = loop {
        if let Some(o) = h.poll() {
            break match o {
                session::AtomisticOutcome::Done(v) => v,
                session::AtomisticOutcome::Cancelled => panic!("{name}: nothing cancelled it"),
                session::AtomisticOutcome::Failed(e) => panic!("{name}: {e}"),
            };
        }
        if h.last.is_some() {
            lines += 1;
        }
        polls += 1;
        // A UI frame, roughly.
        std::thread::sleep(std::time::Duration::from_millis(16));
    };
    assert!(polls > 1, "{name}: the build finished before a single frame — try a bigger design");
    assert!(lines > 0, "{name}: the worker never published progress, so the window stays blank");
    println!("{name}: {polls} frame(s) polled, progress visible on {lines} of them");

    let out = scratch().join("from_worker.pdb");
    let e = session::export_pdb_from_placed(
        &solved.files,
        &solved.case,
        &v.placed,
        &solved.flags,
        &out,
    )
    .expect("write from the worker's structure");
    assert!(e.timings.placement_reused);
    assert!(e.n_atoms > 0);
}

#[test]
#[ignore = "solves a real design; run with --ignored"]
fn a_cancelled_build_yields_no_structure() {
    let Some((solved, name)) = solve_smallest() else {
        println!("SKIP: no design registry configured");
        return;
    };
    /// Stops at the first stage it is told about.
    struct StopAtOnce;
    impl rnatwine_pdb::progress::Observer for StopAtOnce {
        fn on_stage(
            &mut self,
            _s: rnatwine_pdb::progress::Stage,
        ) -> rnatwine_pdb::progress::Control {
            rnatwine_pdb::progress::Control::Stop
        }
    }
    let out = session::view_structure(&AtomisticJob::of(&solved), 1, &mut StopAtOnce)
        .expect("a stop is not an error");
    assert!(out.is_none(), "{name}: a cancelled build returned a structure");
}

#[test]
#[ignore = "solves and exports a real design; run with --ignored"]
fn the_relief_pass_reports_every_round_it_runs() {
    let Some((solved, name)) = solve_smallest() else {
        println!("SKIP: no design registry configured");
        return;
    };
    /// Records the stages and the relief reports.
    #[derive(Default)]
    struct Log {
        stages: Vec<rnatwine_pdb::progress::Stage>,
        round_ends: Vec<usize>,
        iterates: usize,
    }
    impl rnatwine_pdb::progress::Observer for Log {
        fn on_stage(
            &mut self,
            s: rnatwine_pdb::progress::Stage,
        ) -> rnatwine_pdb::progress::Control {
            self.stages.push(s);
            rnatwine_pdb::progress::Control::Continue
        }
        fn on_relief(
            &mut self,
            p: &rnatwine_pdb::progress::ReliefProgress,
        ) -> rnatwine_pdb::progress::Control {
            if p.round_end {
                self.round_ends.push(p.round);
            } else {
                self.iterates += 1;
            }
            rnatwine_pdb::progress::Control::Continue
        }
    }
    let mut log = Log::default();
    let v = session::view_structure(&AtomisticJob::of(&solved), 1, &mut log)
        .expect("view build")
        .expect("it was never asked to stop");
    assert!(
        log.stages.contains(&rnatwine_pdb::progress::Stage::Relief),
        "{name}: the slow stage did not report"
    );
    if v.placed.report.relief.ran {
        assert_eq!(
            log.round_ends,
            (0..v.placed.report.relief.rounds.len()).collect::<Vec<_>>(),
            "{name}: one report per relief round, in order"
        );
        assert!(
            log.iterates > log.round_ends.len(),
            "{name}: relief reported only at round boundaries, so a round is still an \
             opaque block — {} iterate report(s)",
            log.iterates
        );
        println!(
            "{name}: {} relief round(s), {} intra-round report(s)",
            log.round_ends.len(),
            log.iterates
        );
    }
}
