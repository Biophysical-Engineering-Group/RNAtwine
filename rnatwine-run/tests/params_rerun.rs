//! End-to-end tests: editing a parameter and re-solving reaches the solver,
//! keeps the previous run, and produces artefacts that declare their own
//! provenance and still parse.
//!
//! Heavier cases are `#[ignore]`d and run with
//! `cargo test --release -p rnatwine-app --test params_rerun -- --ignored --nocapture`.

use std::path::{Path, PathBuf};

use rnatwine_core::config::{Config, Flags};
use rnatwine_run::history::{compare, Entry, History};
use rnatwine_run::knobs;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::session::{self, DesignFiles, Solved};

use rnatwine_fixture as fx;

/// A generated design, as a `.dat` path: small enough to solve repeatedly inside a test
/// run, and complete enough for `DesignFiles::discover` to find its siblings.
fn a_design() -> PathBuf {
    // Written once per test binary: `fx::scratch` clears its directory on the way in, so
    // tests running side by side that each wrote it deleted each other's files.
    static DESIGN: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    DESIGN.get_or_init(|| fx::two_loops("params-rerun", fx::Declare::Both).dat).clone()
}

/// Two distinct designs, for the tests that solve one against another's template.
fn a_design_with_a_reference() -> (PathBuf, PathBuf) {
    // Written once per test binary, as `a_design` is.
    static PAIR: std::sync::OnceLock<(PathBuf, PathBuf)> = std::sync::OnceLock::new();
    PAIR.get_or_init(|| {
        let d = fx::two_loops("params-rerun-design", fx::Declare::Both);
        let r = fx::two_loops_without_loop_traps("params-rerun-reference");
        (d.dat, r.dat)
    })
    .clone()
}

fn scratch() -> PathBuf {
    let d = std::env::temp_dir().join("rnatwine-phase7-tests");
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

fn solve(dat: &Path, flags: &Flags, reference: Option<&PathBuf>) -> Solved {
    let files = DesignFiles::discover(dat).expect("discover");
    let refs = reference.map(|r| {
        let f = DesignFiles::discover(r).expect("reference");
        (f.dat, f.txt)
    });
    session::solve_blocking(&files, flags, refs.as_ref(), None, None)
        .expect("solve")
        .expect("not cancelled without an observer")
}

fn entry_from(s: &Solved) -> Entry {
    Entry {
        id: 0,
        design: s.files.name.clone(),
        arm: knobs::arm_label(&s.flags),
        adopted: knobs::is_adopted(&s.flags),
        flags: s.flags.clone(),
        pos: s.pos.clone(),
        pos_built: s.case.pos_built.clone(),
        report: s.report.clone(),
        energy: s.energy,
        build_s: s.build_s,
        solve_s: s.solve_s,
    }
}

#[test]
fn an_edited_flag_reaches_the_solver_and_changes_the_result() {
    // A flag edited through the panel's own accessor must reach the solver and
    // change the result.
    let dat = a_design();
    let base = Flags::adopted();
    let a = solve(&dat, &base, None);

    let mut changed = base.clone();
    knobs::set(&mut changed, "curl_scale", knobs::Value::Float(1.0)).expect("setter");
    assert_ne!(changed, base);
    let b = solve(&dat, &changed, None);

    // The flags each run recorded are the flags it was given.
    assert_eq!(a.flags, base);
    assert_eq!(b.flags, changed);
    // And the solver actually did something different: the energy and the coordinates.
    // (Not the iteration count: at k_diagonal_bend 8300 both solves of this design take 20013.)
    assert_ne!(a.energy.to_bits(), b.energy.to_bits(), "the edit did not reach the solver");
    assert!(a.pos.as_slice() != b.pos.as_slice(), "the edit did not reach the solver");
}

#[test]
fn a_re_run_keeps_the_previous_result_and_compares_the_two() {
    let dat = a_design();
    let a = solve(&dat, &Flags::adopted(), None);
    let mut changed = Flags::adopted();
    changed.curl_scale = 1.0;
    let b = solve(&dat, &changed, None);

    let mut h = History::new();
    let id_a = h.push(entry_from(&a), None);
    let id_b = h.push(entry_from(&b), Some(id_a));

    // Non-destructive: the first run is still there, with its own flags and its
    // own coordinates.
    assert_eq!(h.len(), 2);
    let first = h.get(id_a).expect("the first run survived");
    assert!(knobs::is_adopted(&first.flags));
    assert_eq!(first.pos.as_slice(), a.pos.as_slice());

    let c = compare(first, h.get(id_b).expect("second"));
    assert_eq!(c.flag_changes.len(), 1);
    assert!(c.flag_changes[0].contains("curl_scale"), "{:?}", c.flag_changes);
    // All four metrics for both arms, and the termination.
    let text = c.text();
    for token in
        ["termination", "KLs formed", "hard clashes", "RMSD from built", "stacks disturbed"]
    {
        assert!(text.contains(token), "the comparison omits {token}");
    }
    // The energy is flagged as not a cross-arm ranking.
    assert!(c.energy_incomparable);
    assert!(text.contains("not a quality ranking"));
}

#[test]
fn a_relaxed_dat_written_from_edited_flags_says_so_and_still_parses() {
    // A `.dat` written from non-adopted flags must declare itself as such; a
    // caller must not mistake it for an adopted-path result.
    let dir = scratch();
    let dat = a_design();
    let mut changed = Flags::adopted();
    changed.curl_scale = 1.0;
    changed.twist_scale = 2.0;
    let s = solve(&dat, &changed, None);

    let out = dir.join("edited.relaxed.dat");
    session::write_relaxed_dat(&s, &out).expect("write");
    let text = std::fs::read_to_string(&out).expect("read");

    // The declaration lives in the sidecar, because the configuration format
    // has nowhere legal to put it.
    let side = rnatwine_run::provenance::dat_provenance_path(&out);
    let decl = std::fs::read_to_string(&side).expect("the provenance sidecar must exist");
    assert!(decl.contains("NON-ADOPTED"), "the run does not declare itself: {decl}");
    assert!(decl.contains("curl_scale") && decl.contains("twist_scale"), "{decl}");

    // And the configuration itself stays standard: no comment in the header.
    for (i, line) in text.lines().take(3).enumerate() {
        assert!(!line.contains('#'), "header line {i} carries a comment: {line}");
    }

    // Still a valid configuration to this port's reader, with every particle.
    let cfg = rnatwine_core::io::read_configuration(&out).expect("the .dat must parse");
    assert_eq!(cfg.n(), s.pos.len(), "a header line was parsed as a particle");
    // The `.dat` format is a 3-line header and one body row per nucleotide.
    let body = text.lines().skip(3).filter(|l| !l.trim().is_empty()).count();
    assert_eq!(body, s.pos.len());

    // An ADOPTED run says the opposite.
    let a = solve(&dat, &Flags::adopted(), None);
    let out_a = dir.join("adopted.relaxed.dat");
    session::write_relaxed_dat(&a, &out_a).expect("write");
    let side_a = rnatwine_run::provenance::dat_provenance_path(&out_a);
    let l = std::fs::read_to_string(&side_a).expect("sidecar");
    assert!(l.contains("ADOPTED-PATH") && !l.contains("NON-ADOPTED"), "{l}");

    std::fs::remove_file(&out).ok();
    std::fs::remove_file(&out_a).ok();
    std::fs::remove_file(rnatwine_run::provenance::dat_provenance_path(&out)).ok();
    std::fs::remove_file(rnatwine_run::provenance::dat_provenance_path(&out_a)).ok();
}

#[test]
fn a_pdb_exported_from_edited_flags_carries_its_remarks_and_its_atoms() {
    let dir = scratch();
    let dat = a_design();
    let mut changed = Flags::adopted();
    changed.k_stack_scale = 0.2;
    let s = solve(&dat, &changed, None);

    let out = dir.join("edited.pdb");
    let e = session::export_pdb(&s.files, &s.case, &s.pos, &s.flags, &out).expect("export");
    let text = std::fs::read_to_string(&out).expect("read");

    // REMARK records are present, before the coordinates, and name the
    // deviation.
    let lines: Vec<&str> = text.lines().collect();
    let first_atom = lines.iter().position(|l| l.starts_with("ATOM")).expect("atoms");
    let last_remark = lines.iter().rposition(|l| l.starts_with("REMARK")).expect("remarks");
    assert!(last_remark < first_atom);
    assert!(text.contains("NON-ADOPTED") && text.contains("k_stack_scale"));

    // REMARK records are not atoms, and the summary is taken from the
    // exporter's report.
    let atoms_in_file = text.lines().filter(|l| l.starts_with("ATOM  ")).count();
    assert_eq!(atoms_in_file, e.n_atoms, "the stamp changed the atom count");
    assert!(e.in_tolerance > 0.9, "in-tolerance {}", e.in_tolerance);
    std::fs::remove_file(&out).ok();
}

#[test]
fn a_run_file_records_the_edited_flags_and_reloads_through_the_validated_reader() {
    let dir = scratch();
    let dat = a_design();
    let mut changed = Flags::adopted();
    changed.curl_scale = 1.0;
    changed.kl_stem_k = Some(1.0e4);
    changed.k_diagonal_bend = None;
    let s = solve(&dat, &changed, None);

    let p = dir.join("edited.rtrun");
    s.to_runfile(None).save(&p).expect("save");
    let back = RunFile::load(&p).expect("the run file must reload through Flags::from_toml");

    assert_eq!(back.flags, changed, "the run file did not record the edited flags");
    assert!(!knobs::is_adopted(&back.flags));
    // Coordinates must be bit-identical regardless of which flags they carry.
    for (x, y) in s.pos.as_slice().iter().zip(back.pos.as_slice()) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_parameter_set_saved_by_the_app_is_one_the_cli_can_load() {
    // `Config::load` is exactly what `rnatwine relax --config` calls.
    let dir = scratch();
    let mut f = Flags::adopted();
    f.k_stack_scale = 0.2;
    f.kl_stem_k = Some(5.0e4);

    let p = dir.join("params.toml");
    std::fs::write(&p, knobs::to_config_toml(&f)).expect("write");
    let cfg = Config::load(&p).expect("the CLI must be able to load what the app saves");
    assert_eq!(cfg.flags, f);

    // Solving under the loaded set must give the same result as solving under
    // the in-memory one.
    let dat = a_design();
    let a = solve(&dat, &f, None);
    let b = solve(&dat, &cfg.flags, None);
    assert_eq!(a.energy.to_bits(), b.energy.to_bits(), "the round trip changed the physics");
    assert_eq!(a.report.n_iter, b.report.n_iter);
    std::fs::remove_file(&p).ok();
}

#[test]
fn the_shipped_adopted_config_still_reads_as_the_adopted_path() {
    // The shipped file must keep matching `Flags::adopted()`, or provenance
    // stamps become wrong.
    let p =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("configs").join("adopted.toml");
    let cfg = Config::load(&p).expect("the shipped adopted.toml must load");
    assert_eq!(cfg.flags, Flags::adopted());
    assert!(knobs::is_adopted(&cfg.flags));
    assert!(knobs::diff_from_adopted(&cfg.flags).is_empty());
    assert_eq!(knobs::arm_label(&cfg.flags), "adopted");
}
#[test]
#[ignore = "solves one design twice; run with --ignored"]
fn an_iteration_cap_below_what_the_design_needs_reports_iteration_cap() {
    // A 2000-iteration cap on a design that needs far more must not report as
    // converged.
    let (dat, three) = a_design_with_a_reference();

    let a = solve(&dat, &Flags::adopted(), Some(&three));
    assert_eq!(a.report.termination, rnatwine_core::model::Termination::Converged);
    assert!(a.report.n_iter > 2000, "this design converged in {} iterations", a.report.n_iter);

    let mut capped = Flags::adopted();
    capped.plain_maxiter = 2000;
    let b = solve(&dat, &capped, Some(&three));
    assert_eq!(
        b.report.termination,
        rnatwine_core::model::Termination::IterationCap,
        "a run stopped at the cap must not read as converged"
    );
    assert_eq!(b.report.n_iter, 2000);
    assert!(!b.report.converged);

    // The comparison carries the caveat.
    let c = compare(&entry_from(&a), &entry_from(&b));
    let cav = c.caveat.expect("a capped arm must carry a caveat");
    assert!(cav.contains("iteration_cap") && cav.contains("not a minimum"), "{cav}");
    // This is the one knob whose energy delta is comparable: it does not change
    // the objective.
    assert!(!c.energy_incomparable);
}
