//! The assembled pipeline, end to end, on the real fixtures:
//! load -> solve -> report -> save run -> reload -> write `.dat` -> export PDB.
//!
//! This is the test the CLI's six-fixture run is the manual form of. It is the
//! only place the *composition* is checked — every crate below is separately
//! under parity, and composing them is where a unit mismatch or a stale
//! coordinate array would surface.
//!
//! `#[ignore]`d because it solves every design (about 7 s total, release). Run
//! with `cargo test --release -p rnatwine-app --test pipeline -- --ignored
//! --nocapture`.

use std::path::{Path, PathBuf};

use rnatwine_core::config::Flags;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::session::{self, DesignFiles};

mod common;

/// The repository root, for the shipped `configs/`.
fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..")
}

/// Every design `RNATWINE_DESIGNS` resolves, with its reference assignment.
///
/// Empty when no registry is configured, which is the fresh-clone case: this
/// repository ships no design data, so a table of fixture names and paths would
/// point at nothing. The reference pairing comes from the registry's own
/// `[references]` table — diverging from it changes the KL template and
/// therefore the physics, which is why it travels with the designs rather than
/// being transcribed here.
fn fixtures() -> Vec<(String, PathBuf, Option<PathBuf>)> {
    common::all_names()
        .into_iter()
        .filter_map(|n| {
            let d = common::optional_design(&n)?;
            Some((n, d.dat, d.reference.map(|(rd, _)| rd)))
        })
        .collect()
}

/// The recorded fold result for a design, from the registry's `[goldens]`.
///
/// `(energy, termination, kl_formed, kl_total, clashes, stacks_disturbed)`.
/// `None` when the registry declares none — an energy and a formed-loop count
/// describe a design as surely as its name does, so the port's table travels
/// with the design set and is not transcribed into this public repository. A
/// run without goldens still folds every design, prints all four solve metrics,
/// and asserts the invariants; it just cannot compare against a recorded value.
fn fold_golden(name: &str) -> Option<(f64, String, usize, usize, usize, usize)> {
    let r = common::designs()?;
    Some((
        r.golden_f64(name, "energy")?,
        r.golden_str(name, "termination")?.to_string(),
        r.golden_usize(name, "kl_formed")?,
        r.golden_usize(name, "kl_total")?,
        r.golden_usize(name, "clashes")?,
        r.golden_usize(name, "stacks_disturbed")?,
    ))
}

/// The recorded **built**-geometry export figures: `(atoms, in_tolerance,
/// defects)`. Same reasoning as [`fold_golden`].
fn export_golden(name: &str) -> Option<(usize, f64, usize)> {
    let r = common::designs()?;
    Some((
        r.golden_usize(name, "built_atoms")?,
        r.golden_f64(name, "built_in_tolerance")?,
        r.golden_usize(name, "built_defects")?,
    ))
}

fn scratch() -> PathBuf {
    let d = std::env::temp_dir().join("rnatwine_pipeline_test");
    std::fs::create_dir_all(&d).expect("scratch");
    d
}

fn solve(name: &str, dat: &Path, reference: Option<&PathBuf>) -> session::Solved {
    let files = DesignFiles::discover(dat).unwrap_or_else(|e| panic!("{name}: {e:#}"));
    let refs = reference.map(|r| {
        let f = DesignFiles::discover(r).expect("reference design");
        (f.dat, f.txt)
    });
    session::solve_blocking(&files, &Flags::adopted(), refs.as_ref(), None)
        .unwrap_or_else(|e| panic!("{name}: {e:#}"))
        .expect("no observer, so it cannot cancel")
}

#[test]
#[ignore = "solves every fixture; run with --ignored"]
fn the_whole_pipeline_runs_on_every_fixture_and_reproduces_the_reference_tables() {
    let dir = scratch();
    println!(
        "\n{:<17} {:>13} {:<13} {:>6} {:>7} {:>10} {:>8} {:>7}",
        "design", "energy", "termination", "KL", "clashes", "RMSD nm", "stacks", "solve s"
    );
    let fx = fixtures();
    if fx.is_empty() {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the end-to-end pipeline table")
        );
        return;
    }
    let mut compared = 0usize;
    for (name, dat, reference) in &fx {
        let name = name.as_str();
        let s = solve(name, dat, reference.as_ref());
        let r = &s.report;
        println!(
            "{name:<17} {:>13.6} {:<13} {:>3}/{:<2} {:>7} {:>10.6} {:>4}/{:<3} {:>7.2}",
            r.energy_final,
            r.termination.as_str(),
            r.kl_formed_n(),
            r.kl_total(),
            r.n_clashes_045,
            r.rmsd_nm,
            r.stacks_disturbed,
            r.stacks_total,
            s.solve_s
        );

        // Invariants first: these hold whatever the registry is, and they are
        // the ones the standing rules name — all four metrics reported, a
        // capped run never called success, formed never exceeding total.
        assert!(r.kl_formed_n() <= r.kl_total(), "{name}: formed exceeds total");
        assert!(r.energy_final.is_finite(), "{name}: non-finite energy");

        let Some((e_ref, t_ref, klf, klt, clash, stacks)) = fold_golden(name) else {
            continue;
        };
        compared += 1;
        let t_ref = t_ref.as_str();

        // Energy to 1e-6 relative: PORT_LOG records the table to six decimals.
        let rel = (r.energy_final - e_ref).abs() / e_ref.abs().max(1.0);
        assert!(
            rel < 1e-6,
            "{name}: energy {} vs reference {e_ref} (rel {rel:.2e})",
            r.energy_final
        );
        // Every integer count is asserted EXACTLY — they are counts, not
        // measurements, so a tolerance on them would mean nothing.
        assert_eq!(r.termination.as_str(), t_ref, "{name}: termination");
        assert_eq!(
            (r.kl_formed_n(), r.kl_total()),
            (klf, klt),
            "{name}: KL formed"
        );
        assert_eq!(r.n_clashes_045, clash, "{name}: hard clashes");
        assert_eq!(r.stacks_disturbed, stacks, "{name}: stacks disturbed");

        // ── the run file ────────────────────────────────────────────────────
        let rf = dir.join(format!("{name}.rtrun"));
        let saved = s.to_runfile(None);
        saved
            .save(&rf)
            .unwrap_or_else(|e| panic!("{name}: save: {e:#}"));
        let back = RunFile::load(&rf).unwrap_or_else(|e| panic!("{name}: load: {e:#}"));
        assert_eq!(back.summary, saved.summary, "{name}: run summary changed");
        for (a, b) in saved.pos.as_slice().iter().zip(back.pos.as_slice()) {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "{name}: a coordinate moved on reload"
            );
        }
        assert_eq!(
            back.flags,
            Flags::adopted(),
            "{name}: flags changed on reload"
        );

        // ── the relaxed .dat ────────────────────────────────────────────────
        let dat_out = dir.join(format!("{name}.relaxed.dat"));
        session::write_relaxed_dat(&s, &dat_out)
            .unwrap_or_else(|e| panic!("{name}: write .dat: {e:#}"));
        let text = std::fs::read_to_string(&dat_out).expect("readable");
        let n_body = text
            .lines()
            .skip(3)
            .filter(|l| !l.trim().is_empty())
            .count();
        assert_eq!(
            n_body, r.n_nt,
            "{name}: .dat body has {n_body} rows for {} nt",
            r.n_nt
        );

        std::fs::remove_file(&rf).ok();
        std::fs::remove_file(&dat_out).ok();
    }
    println!("compared {} of {} folded design(s) against a recorded golden", compared, fx.len());
}

#[test]
#[ignore = "exports every fixture; run with --ignored"]
fn exporting_from_built_coordinates_reproduces_the_phase_3_table_exactly() {
    // `pos_built` agrees between the two implementations to 1e-16, so there is
    // no coordinate difference to hide behind: any disagreement here would be a
    // defect in the assembled export path, not a solve-path divergence.
    let dir = scratch();
    println!(
        "\n{:<17} {:>7} {:>14} {:>9} {:>8}",
        "design", "atoms", "in-tolerance", "median A", "defects"
    );
    let fx = fixtures();
    if fx.is_empty() {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the built-geometry export table")
        );
        return;
    }
    let mut exported = 0usize;
    for (name, dat, reference) in &fx {
        let name = name.as_str();
        let files = DesignFiles::discover(&dat).expect("discover");
        let refs = reference.as_ref().map(|r| {
            let f = DesignFiles::discover(r).expect("reference");
            (f.dat, f.txt)
        });
        let mut opts = rnatwine_core::model::build::CaseOptions::new();
        if let Some((rd, rt)) = &refs {
            opts = opts.with_reference(rd.clone(), rt.clone());
        }
        opts.min_kl_bp = Some(Flags::adopted().min_bp);
        let case =
            rnatwine_core::model::build::build_case(&files.dat, &files.forces, &files.txt, &opts)
                .unwrap_or_else(|e| panic!("{name}: {e}"));

        let out = dir.join(format!("{name}.built.pdb"));
        let pos = case.pos_built.clone();
        // Built coordinates that no solve touched: the geometry genuinely is
        // the adopted path's input, so the REMARK records say so truthfully.
        let e = session::export_pdb(&files, &case, &pos, &Flags::adopted(), &out)
            .unwrap_or_else(|err| panic!("{name}: {err:#}"));
        println!(
            "{name:<17} {:>7} {:>14.4} {:>9.3} {:>8}",
            e.n_atoms, e.in_tolerance, e.median_o3p_ang, e.n_defects
        );

        // The invariant, whatever the registry: the closure pass targets the
        // ideal O3'-P and must reach it.
        assert!(
            (e.median_o3p_ang - 1.600).abs() < 1e-3,
            "{name}: median O3'-P is {:.4}, not 1.600",
            e.median_o3p_ang
        );
        let Some((atoms, in_tol, defects)) = export_golden(name) else {
            continue;
        };
        exported += 1;
        assert_eq!(e.n_atoms, atoms, "{name}: atom count");
        // The in-tolerance fraction is a COUNT over steps, so it is asserted to
        // the precision PORT_LOG records it at, not to a loose tolerance.
        assert!(
            (e.in_tolerance - in_tol).abs() < 5e-5,
            "{name}: in-tolerance {:.6} vs reference {in_tol}",
            e.in_tolerance
        );
        assert_eq!(e.n_defects, defects, "{name}: backbone defects");
        assert!(
            (e.median_o3p_ang - 1.600).abs() < 1e-3,
            "{name}: median O3'-P is {:.4}, not 1.600",
            e.median_o3p_ang
        );
        std::fs::remove_file(&out).ok();
    }
    println!("compared {} of {} exported design(s) against a recorded golden", exported, fx.len());
}

/// The three fixtures whose relaxed export differs from PORT_LOG's Phase 3
/// relaxed column, and the attribution.
///
/// PORT_LOG's relaxed column was produced by exporting **Python's** relaxed
/// coordinates. This pipeline exports **Rust's**. Those two geometries are
/// documented (Phase 2) to sit at different points of one basin on some
/// fixtures — origami_plus2, 5HTA and Nanopore_8H_bKL — so their exports
/// legitimately differ, and the difference is a property of the solve path, not
/// of the exporter. The exporter itself is pinned by
/// `rnatwine-pdb/tests/export_parity.rs`, which exports Python's coordinates and
/// reproduces the table exactly.
///
/// This test measures the coordinate difference alongside the export difference
/// so the attribution is a number rather than an assertion.
#[test]
#[ignore = "solves and exports every fixture; run with --ignored"]
fn the_relaxed_export_difference_is_the_solve_path_divergence_not_an_export_defect() {
    let dir = scratch();
    // The Python-side relaxed figures and the RMSD-from-built pair were
    // transcribed here as two per-design tables. They are results OF designs
    // this repository does not ship, so they now live in the registry's
    // `[goldens]` alongside the designs they describe; a run without them still
    // solves, exports and prints every column, and attributes the difference
    // from the measurement rather than from an assertion.
    let reg = common::designs();
    let py_relaxed = |n: &str| -> Option<(f64, usize)> {
        let r = reg?;
        Some((
            r.golden_f64(n, "python_relaxed_in_tolerance")?,
            r.golden_usize(n, "python_relaxed_defects")?,
        ))
    };
    let rmsd_pair = |n: &str| -> Option<(f64, f64)> {
        let r = reg?;
        Some((
            r.golden_f64(n, "rmsd_rust")?,
            r.golden_f64(n, "rmsd_python")?,
        ))
    };

    println!(
        "\n{:<17} {:>10} {:>10} {:>9} | {:>9} {:>9} {:>7} | {:>5} {:>5}",
        "design",
        "rmsd rust",
        "rmsd py",
        "|delta|",
        "in-tol rs",
        "in-tol py",
        "delta",
        "df rs",
        "df py"
    );
    let mut differing = Vec::new();
    let fx = fixtures();
    if fx.is_empty() {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the relaxed-export attribution")
        );
        return;
    }
    for (name, dat, reference) in &fx {
        let name = name.as_str();
        let s = solve(name, dat, reference.as_ref());
        let out = dir.join(format!("{name}.relaxed.pdb"));
        let e = session::export_pdb(&s.files, &s.case, &s.pos, &s.flags, &out)
            .unwrap_or_else(|err| panic!("{name}: {err:#}"));

        let Some((py_tol, py_def)) = py_relaxed(name) else {
            println!(
                "{name:<17} {:>10} {:>10} {:>9} | {:>9.4} {:>9} {:>7} | {:>5} {:>5}",
                "-", "-", "-", e.in_tolerance, "-", "-", e.n_defects, "-"
            );
            continue;
        };
        let (r_rs, r_py) = rmsd_pair(name).unwrap_or((f64::NAN, f64::NAN));

        println!(
            "{name:<17} {r_rs:>10.6} {r_py:>10.6} {:>9.6} | {:>9.4} {py_tol:>9.4} {:>7.4} | {:>5} {py_def:>5}",
            (r_rs - r_py).abs(),
            e.in_tolerance,
            e.in_tolerance - py_tol,
            e.n_defects
        );

        // The atom count must match regardless: it depends on the topology and
        // the sequence, not on where the solver stopped.
        if let Some((atoms, _, _)) = export_golden(name) {
            assert_eq!(
                e.n_atoms, atoms,
                "{name}: atom count must not depend on the geometry"
            );
        }
        // And the median must stay at the ideal: the closure pass targets it.
        assert!(
            (e.median_o3p_ang - 1.600).abs() < 1e-3,
            "{name}: median moved"
        );

        if (e.in_tolerance - py_tol).abs() > 5e-5 || e.n_defects != py_def {
            differing.push((name, (r_rs - r_py).abs()));
        }
        std::fs::remove_file(&out).ok();
    }

    println!("\ndiffering from the Python-coordinate export: {differing:?}");
    // Every fixture whose relaxed export differs must be one whose relaxed
    // COORDINATES differ. A fixture that exports differently from coordinates
    // that agree would be an export defect, and this is the assertion that
    // separates the two explanations.
    for (name, d) in &differing {
        assert!(
            *d > 1e-4,
            "{name}: the export differs but the relaxed coordinates agree to \
             {d:.2e} nm — that is an EXPORT defect, not a solve-path divergence"
        );
    }
}
/// The approved 5-of-5 fold on `6HBC_prog`, end to end through the real solve
/// path — `configs/coax_off.toml` plus the x4 KL-diagonal boost.
///
/// # Why this is a test and not only a PORT_LOG table
///
/// This is the result the user reported as broken, and the diagnosis was that the
/// port reproduced `adopted.toml` faithfully while the approved run came from a
/// different config. Once both configs are in scope, "5 of 5 under `coax_off`" is
/// a claim the tree should keep proving rather than a number in a document.
///
/// Asserted: the KL count, the per-KL twist errors against the 5 deg threshold,
/// the termination label, the DELIVERED diagonal stiffness, and the energy against
/// Python's re-measured 924.893496. The ITERATION COUNT is deliberately not
/// asserted — two L-BFGS-B implementations reach the same basin by different
/// paths, which has been the standing rule since Phase 0 (Rust 9316 against
/// Python 8387).
///
/// The energy tolerance is 1e-4 RELATIVE, which is 0.09 absolute here. Measured
/// agreement is 5.4e-6 relative, so the tolerance is ~20x looser than the
/// observed difference and would still catch a term arriving wrong: dropping the
/// boost alone moves the energy to 917.36, which is 8e-3 relative — eighty times
/// the tolerance.
#[test]
#[ignore = "solves one design under two configs; run with --ignored"]
fn the_coax_off_recipe_closes_every_loop_it_is_declared_to() {
    // The design and the expected outcome both come from the registry: the
    // recipe is `configs/coax_off.toml`, which ships, and the design it was
    // approved on does not. A registry that records `coax_off_kl_formed` for a
    // design elects it for this test.
    let Some(reg) = common::designs() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the coax-off recipe check")
        );
        return;
    };
    let Some(name) = common::all_names()
        .into_iter()
        .find(|n| reg.golden_usize(n, "coax_off_kl_formed").is_some())
    else {
        eprintln!(
            "SKIP: no design in the registry records a `coax_off_kl_formed` golden, \
             so the coax-off recipe has nothing to be checked against."
        );
        return;
    };
    let d = common::optional_design(&name).expect("just named");
    let dat = d.dat.clone();
    let reference = d
        .reference
        .clone()
        .map(|(rd, _)| rd)
        .unwrap_or_else(|| dat.clone());

    let cfg = root().join("configs").join("coax_off.toml");
    let mut flags = rnatwine_core::config::Config::load(&cfg)
        .expect("configs/coax_off.toml must load")
        .flags;
    // The x4 boost is NOT in the config — upstream it was a script constant, and
    // the shipped file is the user's. Supplied here as the recipe supplies it.
    assert_eq!(
        flags.kl_diag_scale, None,
        "coax_off.toml must not carry the boost"
    );
    flags.kl_diag_scale = Some(4.0);

    let files = DesignFiles::discover(&dat).expect("6HBC_prog");
    let rf = DesignFiles::discover(&reference).expect("3HT");
    let solved = session::solve_blocking(&files, &flags, Some(&(rf.dat, rf.txt)), None)
        .expect("solve")
        .expect("no observer, so it cannot cancel");
    let r = &solved.report;

    // ALL FOUR METRICS, never energy alone.
    assert_eq!(
        r.termination.as_str(),
        "converged",
        "a capped or abnormal run is not a success whatever its energy says"
    );
    assert!(
        (r.energy_final - 924.893_496).abs() < 1e-4 * 924.893_496,
        "energy {} against Python's re-measured 924.893496",
        r.energy_final
    );
    assert_eq!(r.kl_formed_n(), 5, "the approved result is 5 of 5");
    assert_eq!(r.kl_total(), 5);

    // Per-KL twist, not the formed boolean alone. The clasp (which had to TRAVEL
    // 42.16 A) is checked separately from the four body loops, which only had to
    // re-register from 8.35-8.39 A — a different failure mode.
    assert_eq!(r.kl.len(), 5);
    // The clasp is the loop that was NOT already paired in the export — it had to
    // travel 42.16 A. Selected on `was_closed` rather than by index, so a change
    // in loop ordering cannot silently swap which loop each threshold applies to.
    let clasp: Vec<&_> = r.kl.iter().filter(|k| !k.was_closed).collect();
    let body: Vec<&_> = r.kl.iter().filter(|k| k.was_closed).collect();
    assert_eq!(
        clasp.len(),
        1,
        "6HBC_prog has one loop the solver had to close"
    );
    assert_eq!(body.len(), 4, "and four that only had to re-register");

    let c = clasp[0];
    assert!(
        c.formed,
        "the clasp must form: twist error {} deg",
        c.twist_error_deg
    );
    assert!(
        (c.twist_error_deg - 3.595).abs() < 0.5,
        "the clasp's twist error {} deg has moved away from Python's 3.595",
        c.twist_error_deg
    );
    for k in &body {
        assert!(
            k.formed,
            "body loop {} must form: {} deg",
            k.key, k.twist_error_deg
        );
        assert!(
            (k.twist_error_deg - 0.765).abs() < 0.2,
            "body loop {}'s twist error {} deg has moved away from Python's ~0.765",
            k.key,
            k.twist_error_deg
        );
        // Gap AND twist together, never the boolean alone.
        assert!(
            (k.gap_ang - 10.20).abs() < 0.1,
            "body loop {} sits at {} A, expected ~10.20",
            k.key,
            k.gap_ang
        );
    }

    // The DELIVERED diagonal stiffness, read back rather than assumed — the
    // approved run record's `diag_k`.
    let dg = solved
        .state
        .kl_diag
        .as_ref()
        .expect("the boost must be recorded");
    assert_eq!(dg.n_edges, 50, "6HBC_prog has 50 KL diagonal edges");
    assert!(
        (dg.k_after.expect("k_after") - 120_000.0).abs() < 1e-6,
        "delivered diag_k {:?} against the record's 120000.0",
        dg.k_after
    );

    // And the formed-rest pose converged, so the retargeted rests DO rest on
    // formed geometry.
    let (pose, weld) = solved
        .state
        .kl_formed_rest
        .as_ref()
        .expect("formed rest ran");
    assert!(pose.converged, "a capped pose is not the formed geometry");
    assert_eq!(weld.n_weld, 365, "welds retargeted, against Python's 365");

    // THE CONTRAST THAT WAS THE WHOLE DIAGNOSIS: the same design under the
    // adopted path gives 0 of 5, and that is correct rather than a defect. If this
    // ever passes, the adopted reference tables are no longer what they claim.
    let adopted = session::solve_blocking(
        &files,
        &Flags::adopted(),
        d.reference.as_ref(),
        None,
    )
    .expect("solve")
    .expect("no observer");
    assert_eq!(
        adopted.report.kl_formed_n(),
        0,
        "6HBC_prog closes 0 of 5 on the ADOPTED path — Python agrees, and the \
         reference tables were generated there"
    );
}
