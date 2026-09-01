//! Phase 7, end to end on real fixtures: edit a parameter, re-solve, keep both
//! results, and carry the provenance into every artefact.
//!
//! The unit tests in `knobs`, `history` and `provenance` check those modules in
//! isolation. This file checks the **composition** — that a flag edited in the
//! panel's own representation actually reaches the solver and changes the
//! result, that the previous run survives, and that a file written from edited
//! flags says so and still parses.
//!
//! The heavier cases are `#[ignore]`d and run with
//! `cargo test --release -p rnatwine-app --test params_rerun -- --ignored --nocapture`.

use std::path::PathBuf;

use rnatwine_core::config::{Config, Flags};
use rnatwine_run::history::{compare, Entry, History};
use rnatwine_run::knobs;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::session::{self, DesignFiles, Solved};

mod common;

/// The smallest design the configured registry holds, as a `.dat` path.
///
/// These tests need *a* design to drive the run-file and history machinery,
/// not a particular one — so they take the cheapest available rather than
/// naming one. `None` when `RNATWINE_DESIGNS` resolves nothing, and every test
/// that needs a design then skips.
fn smallest_design() -> Option<PathBuf> {
    let mut all = common::all_designs();
    all.sort_by_key(|d| std::fs::metadata(&d.dat).map(|m| m.len()).unwrap_or(u64::MAX));
    all.into_iter().next().map(|d| d.dat)
}

/// Two designs that cost the most and least to solve, for the A/B tests.
fn a_design_with_a_reference() -> Option<(PathBuf, PathBuf)> {
    let reg = common::designs()?;
    let (name, _) = reg
        .declared_references()
        .into_iter()
        .find(|(d, r)| d != r && reg.get(d).is_some() && reg.get(r).is_some())?;
    let d = common::optional_design(name)?;
    let (rd, _) = d.reference?;
    Some((d.dat, rd))
}

fn scratch() -> PathBuf {
    let d = std::env::temp_dir().join("rnatwine-phase7-tests");
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

fn solve(dat: &PathBuf, flags: &Flags, reference: Option<&PathBuf>) -> Solved {
    let files = DesignFiles::discover(dat).expect("discover");
    let refs = reference.map(|r| {
        let f = DesignFiles::discover(r).expect("reference");
        (f.dat, f.txt)
    });
    session::solve_blocking(&files, flags, refs.as_ref(), None)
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
    // The whole feature in one assertion: a knob moved through the panel's own
    // accessor produces a different structure. A panel bound to a copy of the
    // flags, or to a field the pipeline never reads, would pass every unit test
    // and fail here.
    let Some(dat) = smallest_design() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("this run-file test")
        );
        return;
    };
    let base = Flags::adopted();
    let a = solve(&dat, &base, None);

    let mut changed = base.clone();
    *knobs::num_mut(&mut changed, "curl_scale").expect("accessor") = 1.0;
    assert_ne!(changed, base);
    let b = solve(&dat, &changed, None);

    // The flags each run recorded are the flags it was given.
    assert_eq!(a.flags, base);
    assert_eq!(b.flags, changed);
    // And the solver actually did something different.
    assert_ne!(
        a.report.n_iter, b.report.n_iter,
        "the edit did not reach the solver: identical iteration counts"
    );
}

#[test]
fn a_re_run_keeps_the_previous_result_and_compares_the_two() {
    let Some(dat) = smallest_design() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("this run-file test")
        );
        return;
    };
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
    assert!(
        c.flag_changes[0].contains("curl_scale"),
        "{:?}",
        c.flag_changes
    );
    // All four metrics for both arms, and the termination.
    let text = c.text();
    for token in [
        "termination",
        "KLs formed",
        "hard clashes",
        "RMSD from built",
        "stacks disturbed",
    ] {
        assert!(text.contains(token), "the comparison omits {token}");
    }
    // And the energy is flagged as not a cross-arm ranking.
    assert!(c.energy_incomparable);
    assert!(text.contains("not a quality ranking"));
}

#[test]
fn a_relaxed_dat_written_from_edited_flags_says_so_and_still_parses() {
    // The provenance requirement, on a real solve rather than a synthetic
    // header. An artefact that silently looked like an adopted-path result is
    // the trap this exists to prevent.
    let dir = scratch();
    let Some(dat) = smallest_design() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("this run-file test")
        );
        return;
    };
    let mut changed = Flags::adopted();
    changed.curl_scale = 1.0;
    changed.capsules = false;
    let s = solve(&dat, &changed, None);

    let out = dir.join("edited.relaxed.dat");
    session::write_relaxed_dat(&s, &out).expect("write");
    let text = std::fs::read_to_string(&out).expect("read");

    let e_line = text.lines().nth(2).expect("E line");
    assert!(
        e_line.contains("NON-ADOPTED"),
        "the .dat does not declare itself: {e_line}"
    );
    assert!(
        e_line.contains("curl_scale") && e_line.contains("capsules"),
        "{e_line}"
    );

    // Still a valid configuration to this port's reader, with every particle.
    let cfg = rnatwine_core::io::read_configuration(&out).expect("the stamped .dat must parse");
    assert_eq!(cfg.n(), s.pos.len(), "the stamp was parsed as a particle");
    // The Python reader is exercised separately (PORT_LOG Phase 7); this pins
    // the structural property both readers depend on — a 3-line header and one
    // body row per nucleotide.
    let body = text
        .lines()
        .skip(3)
        .filter(|l| !l.trim().is_empty())
        .count();
    assert_eq!(body, s.pos.len());

    // And an ADOPTED run says the opposite.
    let a = solve(&dat, &Flags::adopted(), None);
    let out_a = dir.join("adopted.relaxed.dat");
    session::write_relaxed_dat(&a, &out_a).expect("write");
    let e_a = std::fs::read_to_string(&out_a).expect("read");
    let l = e_a.lines().nth(2).expect("E line");
    assert!(
        l.contains("ADOPTED-PATH") && !l.contains("NON-ADOPTED"),
        "{l}"
    );

    std::fs::remove_file(&out).ok();
    std::fs::remove_file(&out_a).ok();
}

#[test]
fn a_pdb_exported_from_edited_flags_carries_its_remarks_and_its_atoms() {
    let dir = scratch();
    let Some(dat) = smallest_design() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("this run-file test")
        );
        return;
    };
    let mut changed = Flags::adopted();
    changed.k_stack_scale = 0.2;
    let s = solve(&dat, &changed, None);

    let out = dir.join("edited.pdb");
    let e = session::export_pdb(&s.files, &s.case, &s.pos, &s.flags, &out).expect("export");
    let text = std::fs::read_to_string(&out).expect("read");

    // The REMARK records are present, before the coordinates, and name the
    // deviation.
    let lines: Vec<&str> = text.lines().collect();
    let first_atom = lines
        .iter()
        .position(|l| l.starts_with("ATOM"))
        .expect("atoms");
    let last_remark = lines
        .iter()
        .rposition(|l| l.starts_with("REMARK"))
        .expect("remarks");
    assert!(last_remark < first_atom);
    assert!(text.contains("NON-ADOPTED") && text.contains("k_stack_scale"));

    // And the export's own four numbers are unaffected: REMARK records are not
    // atoms, and the summary is taken from the exporter's report.
    let atoms_in_file = text.lines().filter(|l| l.starts_with("ATOM  ")).count();
    assert_eq!(atoms_in_file, e.n_atoms, "the stamp changed the atom count");
    assert!(e.in_tolerance > 0.9, "in-tolerance {}", e.in_tolerance);
    std::fs::remove_file(&out).ok();
}

#[test]
fn a_run_file_records_the_edited_flags_and_reloads_through_the_validated_reader() {
    let dir = scratch();
    let Some(dat) = smallest_design() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("this run-file test")
        );
        return;
    };
    let mut changed = Flags::adopted();
    changed.curl_scale = 1.0;
    changed.kl_stem_k = Some(1.0e4);
    changed.k_diagonal_bend = None;
    let s = solve(&dat, &changed, None);

    let p = dir.join("edited.rtrun");
    s.to_runfile(None).save(&p).expect("save");
    let back = RunFile::load(&p).expect("the run file must reload through Flags::from_toml");

    assert_eq!(
        back.flags, changed,
        "the run file did not record the edited flags"
    );
    assert!(!knobs::is_adopted(&back.flags));
    // Coordinates still bit-identical — the phase 4b guarantee is not weakened
    // by carrying different flags.
    for (x, y) in s.pos.as_slice().iter().zip(back.pos.as_slice()) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_parameter_set_saved_by_the_app_is_one_the_cli_can_load() {
    // The interop requirement. `Config::load` is exactly what
    // `rnatwine relax --config` calls.
    let dir = scratch();
    let mut f = Flags::adopted();
    f.capsules = false;
    f.k_stack_scale = 0.2;
    f.kl_fixture_k = Some(5.0e4);

    let p = dir.join("params.toml");
    std::fs::write(&p, knobs::to_config_toml(&f)).expect("write");
    let cfg = Config::load(&p).expect("the CLI must be able to load what the app saves");
    assert_eq!(cfg.flags, f);

    // And solving under the loaded set gives the same result as solving under
    // the in-memory one — which is what "reusable from the CLI" has to mean.
    let Some(dat) = smallest_design() else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("this run-file test"));
        return;
    };
    let a = solve(&dat, &f, None);
    let b = solve(&dat, &cfg.flags, None);
    assert_eq!(
        a.energy.to_bits(),
        b.energy.to_bits(),
        "the round trip changed the physics"
    );
    assert_eq!(a.report.n_iter, b.report.n_iter);
    std::fs::remove_file(&p).ok();
}

#[test]
fn the_shipped_adopted_config_still_reads_as_the_adopted_path() {
    // A guard on this whole track: if anything here had shifted what "adopted"
    // means, the shipped file would stop matching `Flags::adopted()` and every
    // provenance stamp in the port would be wrong.
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("configs").join("adopted.toml");
    let cfg = Config::load(&p).expect("the shipped adopted.toml must load");
    assert_eq!(cfg.flags, Flags::adopted());
    assert!(knobs::is_adopted(&cfg.flags));
    assert!(knobs::diff_from_adopted(&cfg.flags).is_empty());
    assert_eq!(knobs::arm_label(&cfg.flags), "adopted");
}

#[test]
#[ignore = "solves 5HTA twice; run with --ignored"]
fn removing_the_only_steric_term_increases_the_clash_count() {
    // A directional check with a mechanism behind it, run on real data:
    // `CapsuleContact` is the only steric term in the adopted solved energy, so
    // turning capsules off must not REDUCE the clash count, and on a design
    // that has clashes to begin with it must increase it.
    //
    // The design is chosen by that property rather than named. Picking the
    // first design with a declared reference is not enough — a design that
    // reads 0 hard clashes with capsules ON has none to gain, and the strict
    // form of this assertion then fails for a reason that is not a defect.
    // That is what the first run of this rewritten test found, on a design
    // outside the original six.
    let Some(reg) = common::designs() else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("this A/B test"));
        return;
    };
    let Some((name, _)) = reg
        .declared_references()
        .into_iter()
        .find(|(d, r)| d != r && reg.golden_usize(d, "clashes").is_some_and(|c| c > 0))
    else {
        eprintln!(
            "SKIP: no design in the registry both declares a reference and \
             records a non-zero `clashes` golden, so there is no design here \
             whose clash count can be made worse."
        );
        return;
    };
    let d = common::optional_design(name).expect("just named");
    let dat = d.dat.clone();
    let three = d.reference.clone().expect("declared").0;

    let a = solve(&dat, &Flags::adopted(), Some(&three));
    let mut off = Flags::adopted();
    off.capsules = false;
    let b = solve(&dat, &off, Some(&three));

    println!(
        "{name} capsules on -> off: hard clashes {} -> {}, soft {} -> {}",
        a.report.n_clashes_045,
        b.report.n_clashes_045,
        a.report.clash_pairs.len(),
        b.report.clash_pairs.len()
    );
    assert!(
        b.report.n_clashes_045 > a.report.n_clashes_045,
        "removing the only steric term did NOT increase hard clashes ({} -> {}) — either the \
         term is not doing what the panel says, or capsules is mislabelled",
        a.report.n_clashes_045,
        b.report.n_clashes_045
    );
}

#[test]
#[ignore = "solves 5HTA twice; run with --ignored"]
fn an_iteration_cap_below_what_the_design_needs_reports_iteration_cap() {
    // Rule 6, exercised rather than asserted about. 5HTA converges in ~22900
    // iterations; a 2000 cap must NOT come back labelled converged.
    let Some((dat, three)) = a_design_with_a_reference() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("this A/B test")
        );
        return;
    };

    let a = solve(&dat, &Flags::adopted(), Some(&three));
    assert_eq!(
        a.report.termination,
        rnatwine_core::model::Termination::Converged
    );
    assert!(
        a.report.n_iter > 2000,
        "5HTA converged in {} iterations",
        a.report.n_iter
    );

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

    // And the comparison carries the caveat.
    let c = compare(&entry_from(&a), &entry_from(&b));
    let cav = c.caveat.expect("a capped arm must carry a caveat");
    assert!(
        cav.contains("iteration_cap") && cav.contains("not a minimum"),
        "{cav}"
    );
    // This is the one knob whose energy delta IS comparable: it does not change
    // the objective.
    assert!(!c.energy_incomparable);
}
