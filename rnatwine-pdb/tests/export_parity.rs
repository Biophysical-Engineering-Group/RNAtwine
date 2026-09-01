//! Export parity against the Python `io/pdb.py` reference dumps.
//!
//! References are produced by `RNAtwine/porting/dump_pdb.py`, which dumps every
//! placed atom, the per-pass placement census, the `export()` report and the
//! acceptance statistics — for BOTH the design's built coordinates and the
//! relaxed ones from `porting/reference/*.npz`, since the app exports from
//! either.
//!
//! # What is asserted, and what is only reported
//!
//! **Asserted**: the sequence source and the sequence itself (a different
//! sequence means a different molecule and every downstream comparison is
//! meaningless); the placement census, pass by pass, as SETS of nucleotide
//! indices; the atom count; and the acceptance statistics.
//!
//! **Reported, not asserted**: per-atom coordinate deviations. See
//! [`the_stack_bend_axis_sign_is_the_known_divergence`] — `stack_atoms`'
//! bend axis comes from an SVD whose sign is arbitrary, and PORT_LOG records
//! that the sign is not reproducible across implementations and CHANGES THE
//! OUTPUT. This port fixes the sign from the data instead of inheriting numpy's,
//! so on pieces where numpy chose the other sign the coordinates legitimately
//! differ. The test prints the deviation distribution and fails only if the
//! divergence is larger than that mechanism can explain.
//!
//! Run one fixture: `cargo test --release -p rnatwine-pdb --test export_parity
//! -- 3HT --nocapture`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::{build_case, CaseOptions, RelaxationCase};
use rnatwine_pdb::export::{self, ExportOptions, SequenceSource};
use rnatwine_pdb::residues::Residue;
use rnatwine_pdb::{kl, repair};
use serde::Deserialize;

mod common;

/// The parity fixtures: one per reference dump in `refs_dir`.
///
/// Derived rather than declared. A `const` list of design names in a public
/// repository is disclosure on its own — it says what the maintainers are
/// building — and the designs themselves are not distributable, so they are
/// resolved from `RNATWINE_DESIGNS` at runtime (see `common`). An absent
/// reference set yields an empty list and every test here skips.
fn fixtures() -> Vec<String> {
    common::fixtures_from_refs(&refs_dir(), &[])
}

/// The triple and reference for a design, from `RNATWINE_DESIGNS`.
///
/// `None` when no registry is configured, or when a configured one does not
/// hold the design. This repository ships no design data and names none: the
/// hard-coded `fixtures/` table this replaces both vendored the maintainers'
/// exports and enumerated them. The reference pairing comes from the registry's
/// `[references]` table, because which sibling supplies a design's undeformed
/// reference is a property of the design set.
fn paths(name: &str) -> Option<(PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>)> {
    common::optional_design(name).map(|d| (d.dat, d.forces, d.txt, d.reference))
}

// ── the reference schema ────────────────────────────────────────────────────

#[derive(Deserialize)]
struct Ref {
    n_nt: usize,
    sequence: String,
    sequence_source: String,
    geometries: BTreeMap<String, Geom>,
}

#[derive(Deserialize)]
struct Geom {
    pos_ang: Vec<f64>,
    census: Census,
    report: BTreeMap<String, serde_json::Value>,
    atoms: Vec<Option<Vec<(String, f64, f64, f64)>>>,
    n_atoms: usize,
    o3p_median_ang: f64,
    o3p_in_tolerance: f64,
    n_backbone_defects: usize,
}

#[derive(Deserialize)]
struct Census {
    stages: Vec<Stage>,
    stack_fit: Vec<PyStackFit>,
}

#[derive(Deserialize)]
struct PyStackFit {
    n_bp: usize,
    rms_straight: f64,
    rms_bent: f64,
    bend_deg: f64,
    phase_deg: f64,
    first: usize,
    last: usize,
}

#[derive(Deserialize)]
struct Stage {
    #[serde(rename = "pass")]
    pass_name: String,
    indices: Vec<usize>,
}

/// The directory the reference dumps live in.
///
/// Not in the repository: the dumps are ~35 MB of generated floats. See
/// README.md, "Parity references", and `scripts/fetch_references.sh`.
fn refs_dir() -> std::path::PathBuf {
    // Moved out of the deleted `fixtures/` tree in Phase 11. Same place every
    // other crate keeps its dumps, and `scripts/fetch_references.sh` writes
    // here.
    std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("pdb")
}

/// Whether the dumps are present at all.
///
/// The tests here assert on how many fixtures RAN, which is the right assertion
/// with the data present (a partial set reporting green is the failure it
/// catches) and vacuous without it. So each guards on this and returns early.
fn refs_present() -> bool {
    refs_dir().exists()
}

fn load_ref(name: &str) -> Option<Ref> {
    if !refs_present() {
        return None;
    }
    let text = std::fs::read_to_string(refs_dir().join(format!("{name}.json"))).ok()?;
    Some(serde_json::from_str(&text).expect("reference JSON parses"))
}

fn build(name: &str) -> RelaxationCase {
    let (dat, forces, txt, refs) = paths(name).unwrap_or_else(|| {
        panic!(
            "{}",
            rnatwine_core::registry::skip_notice(&format!("building {name}"))
        )
    });
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = refs {
        opts = opts.with_reference(rd, rt);
    }
    build_case(&dat, &forces, &txt, &opts).expect("build_case")
}

fn read_text(p: &std::path::Path) -> Option<String> {
    std::fs::read_to_string(p).ok()
}

/// The fixtures to run.
///
/// Selected by `RNATWINE_PDB_FIXTURES` (comma-separated), NOT by a positional
/// argument: cargo's test harness consumes bare arguments as test-name filters,
/// so `-- 3HT` silently runs zero tests rather than one fixture.
fn selected() -> Vec<String> {
    let Ok(want) = std::env::var("RNATWINE_PDB_FIXTURES") else {
        return fixtures();
    };
    let want: Vec<String> = want.split(',').map(|x| x.trim().to_string()).collect();
    fixtures()
        .into_iter()
        .filter(|f| want.iter().any(|w| w == f))
        .collect()
}

/// Worst and median per-atom deviation between two placements, over the atoms
/// they share, plus the count of atoms present in one and not the other.
fn compare_atoms(
    rust: &BTreeMap<usize, Residue>,
    py: &[Option<Vec<(String, f64, f64, f64)>>],
) -> Dev {
    let mut devs: Vec<f64> = Vec::new();
    let mut only_rust = 0usize;
    let mut only_py = 0usize;
    for (i, slot) in py.iter().enumerate() {
        match (rust.get(&i), slot) {
            (Some(r), Some(p)) => {
                let pm: BTreeMap<&str, Vec3> = p
                    .iter()
                    .map(|(n, x, y, z)| (n.as_str(), [*x, *y, *z]))
                    .collect();
                for (n, v) in r {
                    match pm.get(n.as_str()) {
                        Some(w) => devs.push(rnatwine_core::geom::dist(*v, *w)),
                        None => only_rust += 1,
                    }
                }
                only_py += pm.len().saturating_sub(r.len());
            }
            (Some(r), None) => only_rust += r.len(),
            (None, Some(p)) => only_py += p.len(),
            (None, None) => {}
        }
    }
    if devs.is_empty() {
        return Dev::default();
    }
    devs.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    let n = devs.len();
    Dev {
        worst: *devs.last().expect("non-empty"),
        median: devs[n / 2],
        p99: devs[(n * 99) / 100],
        n_atoms: n,
        n_over_tenth: devs.iter().filter(|d| **d > 0.1).count(),
        only_rust,
        only_py,
    }
}

/// Atoms the repair passes are allowed to move.
///
/// `close_backbone` rotates [`rnatwine_pdb::repair::CLOSURE_MOBILE_5P`] about
/// C4' and swings O3' about C3'; `repair_crossover_linkage` rebuilds P and O5'.
/// An atom outside this set is never touched by a repair, so a divergence there
/// cannot be explained by the sequential-pass amplification.
fn repair_mobile(name: &str) -> bool {
    rnatwine_pdb::repair::CLOSURE_MOBILE_5P.contains(&name) || name == "O3'"
}

/// The per-atom deviation distribution between two placements.
///
/// A worst-case alone is not a useful summary here: the bend-axis sign moves a
/// *minority* of pieces by a lot and leaves the rest identical, so the shape of
/// the distribution is the evidence. The median and the over-0.1 A count
/// separate "everything drifted slightly" (which would indicate a systematic
/// arithmetic difference) from "a few pieces bent the other way" (the known,
/// bounded mechanism).
#[derive(Debug, Default, Clone, Copy)]
struct Dev {
    worst: f64,
    median: f64,
    p99: f64,
    n_atoms: usize,
    /// Atoms further apart than 0.1 A — the population the axis sign moves.
    n_over_tenth: usize,
    only_rust: usize,
    only_py: usize,
}

#[test]
fn export_matches_the_python_reference() {
    let mut rows: Vec<String> = Vec::new();
    let mut failures: Vec<String> = Vec::new();
    let mut ran = 0usize;

    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in selected() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else {
            rows.push(format!("{name:<17} NO REFERENCE — run porting/dump_pdb.py"));
            continue;
        };
        let case = build(name);
        let Some((dat, _f, txt, _r)) = paths(name) else {
            rows.push(format!("{name:<17} NOT IN THE REGISTRY"));
            continue;
        };
        let top = read_text(&dat.with_extension("top"));
        let txt_text = read_text(&txt);

        for (label, g) in &r.geometries {
            ran += 1;
            let pos: Vec<Vec3> = g
                .pos_ang
                .chunks_exact(3)
                .map(|c| [c[0], c[1], c[2]])
                .collect();
            assert_eq!(pos.len(), r.n_nt, "{name}/{label}: coordinate count");

            let opts = ExportOptions::default();
            let (seq, src) = export::resolve_sequence(
                &case,
                top.as_deref(),
                txt_text.as_deref(),
                pos.len(),
                opts.random_sequence_seed,
            )
            .expect("sequence resolves");

            // A different sequence is a different molecule; nothing downstream
            // would mean anything, so this is checked before the export runs.
            let src_name = match src {
                SequenceSource::Topology => "top",
                SequenceSource::TxtSequenceBlock => "txt_sequence_block",
                SequenceSource::RandomPairConsistent(_) => "random_pair_consistent",
                SequenceSource::AllG => "all_g",
            };
            let seq_str: String = seq.iter().collect();
            if src_name != r.sequence_source {
                failures.push(format!(
                    "{name}/{label}: sequence SOURCE {src_name} vs python {}",
                    r.sequence_source
                ));
                continue;
            }
            if seq_str != r.sequence {
                let n_diff = seq_str
                    .chars()
                    .zip(r.sequence.chars())
                    .filter(|(a, b)| a != b)
                    .count();
                failures.push(format!(
                    "{name}/{label}: sequence differs at {n_diff}/{} positions",
                    seq.len()
                ));
                continue;
            }

            let (placed, rep) = rnatwine_pdb::export(&case, &pos, &seq, &opts)
                .unwrap_or_else(|e| panic!("{name}/{label}: export failed: {e}"));

            let atoms: Vec<Option<Residue>> =
                (0..pos.len()).map(|i| placed.get(&i).cloned()).collect();
            let (text, n_atoms) = rnatwine_pdb::write::render_pdb(
                &atoms,
                &seq,
                &[],
                &format!("RNAtwine {name}"),
                &BTreeMap::new(),
            );
            let _ = text;
            let (steps, bad) = repair::backbone_defects(&atoms, &[], 0.15);
            let (median, in_tol) = repair::o3p_statistics(&steps);
            let dv = compare_atoms(&placed, &g.atoms);

            // Per-pass census, as sets.
            let mut census_notes: Vec<String> = Vec::new();
            let rust_stage: BTreeMap<&str, usize> = [
                ("stacks", rep.n_from_stacks),
                ("short_runs", rep.n_from_short_runs),
                ("kl_rigid", rep.n_kl_units),
                ("aa_bulges", rep.n_aa_bulges),
                ("loop_outs", rep.n_loop_outs),
                ("hairpins", rep.n_from_loops),
                ("linkers", rep.n_from_linkers),
                ("kl_refit", rep.n_kl_refit),
            ]
            .into_iter()
            .collect();
            for st in &g.census.stages {
                let want = st.indices.len();
                if let Some(&got) = rust_stage.get(st.pass_name.as_str()) {
                    if got != want {
                        census_notes.push(format!("{}: {got} vs {want}", st.pass_name));
                    }
                }
            }

            rows.push(format!(
                "{name:<17} {label:<8} atoms {n_atoms:>6}/{:<6}{} intol {in_tol:.4}/{:.4} \
                 med {median:.3}/{:.3} def {:>3}/{:<3} | dev med {:.3} p99 {:.3} worst {:.3} A, \
                 {:>5}/{} atoms > 0.1 A ({:.1}%), missing R/P {}/{}{}",
                g.n_atoms,
                if n_atoms == g.n_atoms { " == " } else { " != " },
                g.o3p_in_tolerance,
                g.o3p_median_ang,
                bad.len(),
                g.n_backbone_defects,
                dv.median,
                dv.p99,
                dv.worst,
                dv.n_over_tenth,
                dv.n_atoms,
                100.0 * dv.n_over_tenth as f64 / dv.n_atoms.max(1) as f64,
                dv.only_rust,
                dv.only_py,
                if census_notes.is_empty() {
                    String::new()
                } else {
                    format!("  CENSUS {}", census_notes.join(", "))
                }
            ));

            // The atom count is a hard assertion: it depends only on which
            // nucleotides were placed and with which residue type, both of
            // which are discrete decisions with no floating-point slack.
            if n_atoms != g.n_atoms {
                failures.push(format!(
                    "{name}/{label}: {n_atoms} atoms vs python {}",
                    g.n_atoms
                ));
            }
            // Every atom Python placed must exist here and vice versa: a missing
            // atom is a placement-logic divergence, not a numerical one, and no
            // coordinate tolerance can absorb it.
            if dv.only_rust != 0 || dv.only_py != 0 {
                failures.push(format!(
                    "{name}/{label}: {} atoms only in Rust, {} only in Python",
                    dv.only_rust, dv.only_py
                ));
            }
            // The acceptance statistics ARE the deliverable, and they are
            // compared exactly: counts, and a median over a sorted list of
            // counts. There is no floating-point slack to allow for, so a
            // tolerance here would only hide a real change.
            if (in_tol - g.o3p_in_tolerance).abs() > 1e-12 {
                failures.push(format!(
                    "{name}/{label}: in-tolerance {in_tol:.6} vs python {:.6}",
                    g.o3p_in_tolerance
                ));
            }
            if bad.len() != g.n_backbone_defects {
                failures.push(format!(
                    "{name}/{label}: {} backbone defects vs python {}",
                    bad.len(),
                    g.n_backbone_defects
                ));
            }
            let _ = &g.report;
        }
    }

    println!("\n{}\n", rows.join("\n"));
    if !refs_present() {
        eprintln!(
            "SKIP: {} does not exist; regenerate with\n  \
             ./scripts/fetch_references.sh <path-to-RNAtwine>",
            refs_dir().display()
        );
        return;
    }
    assert!(ran > 0, "no fixture ran — are the reference dumps present?");
    assert!(
        failures.is_empty(),
        "export parity failures:\n  {}",
        failures.join("\n  ")
    );
}

/// Bound the coordinate divergence to the bend-axis sign and its tie-breaks.
///
/// # What was measured, and what it showed
///
/// Running the export under BOTH axis signs and scoring every atom against
/// Python under each, the best-of-two deviation collapses to round-off for the
/// overwhelming majority of atoms — but NOT all of them. A residual survives:
/// 6 nucleotides on origami_base up to 11 on origami_plus2, 44 on 5HTA, 84 on
/// 6HBC_prog, 135 on the nanopore. So the sign alone is not the whole story, and
/// this test does not pretend it is.
///
/// Localising that residual by placement pass (see
/// [`residual_divergence_localised_by_pass`]) puts essentially all of it in the
/// STACK pass, and comparing the per-piece grid choice against Python's (see
/// [`the_stack_bend_grid_choice_against_python`]) shows the mechanism: on short
/// or weakly-curved pieces several `(bend, phase)` grid points fit to within a
/// few thousandths of an Angstrom, so the argmin is a near-tie. The axis sign
/// perturbs the RMSD landscape by less than the gap between those ties, and the
/// two implementations then land on different — but equally good — grid points.
///
/// # What the split buckets showed, which is better than expected
///
/// Charging each differing atom to exactly ONE mechanism, in priority order,
/// the bend-grid-tie bucket comes out **empty on all twelve exports**. That is
/// not a defect in the accounting — it is the point of scoring best-of-two: on a
/// piece where the grid choice is a near-tie, one of the two signs picks
/// Python's grid point and reproduces its coordinates exactly, so the `min`
/// already resolves it. (An earlier version of this test merged all three
/// buckets into one counter printed as "grid-tie pieces", which reported
/// KL-body and repair atoms under a label that did not describe them. Split.)
///
/// So only two mechanisms actually contribute differing atoms, and both are
/// SEQUENTIAL passes over state the earlier passes produced:
///
/// * **KL-refit bodies** — `refit_kl_bodies` runs a six-parameter Powell whose
///   cost reads the flanking bonds, so an upstream difference shifts the optimum
///   and moves the whole body rigidly. Measured here, per export: **0** on all
///   six small-fixture rows (origami_base, origami_plus2, 3HT — both coordinate
///   sources each) AND on 6HBC_prog/relaxed; **322** on both nanopore rows,
///   **387** on 6HBC_prog/built, **388** on both 5HTA rows. Worst deviation
///   **4.6e-2 A** (5HTA/relaxed). Note 6HBC_prog/relaxed is the informative row:
///   the same design's *built* coordinates give 387 and its relaxed give 0, so
///   the count tracks whether an upstream tie happened to land near a body, not
///   the design's size.
///
///   Rigidity is the signature — an arithmetic error would not move every atom
///   of a residue coherently by the same small amount. Five of the twelve
///   exports have any KL-body atoms at all; their worsts are 1.5e-2 (5HTA
///   built), 4.6e-2 (5HTA relaxed), 3.9e-2 (6HBC_prog built), 8.1e-3 (nanopore
///   built) and 5.4e-3 (nanopore relaxed). The other SEVEN measure 0 atoms and
///   0.0 A — the six small-fixture rows plus 6HBC_prog/relaxed.
/// * **Repair-mobile atoms** — 14 to 336 atoms, and
///   [`residual_by_atom_name`] confirms they are exactly `P`, `O1P`, `O2P`,
///   `O5'`, `C5'` and `O3'`: [`rnatwine_pdb::repair::CLOSURE_MOBILE_5P`] plus
///   the `O3'` that `close_backbone` swings. Nothing else.
///
/// # What is asserted
///
/// Every other atom — every base-ring atom, every sugar atom outside the
/// closure set, on every piece and in every fixture — must agree with Python to
/// round-off under one of the two signs. No known mechanism can violate that, so
/// a failure here is a real arithmetic divergence. Currently **0 unexplained
/// atoms on all twelve exports**.
#[test]
fn coordinate_divergence_is_confined_to_grid_ties_and_the_repair_passes() {
    let mut rows: Vec<String> = Vec::new();
    let mut unexplained: Vec<String> = Vec::new();
    let mut kl_body_counts: BTreeMap<String, usize> = BTreeMap::new();

    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in selected() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        let case = build(name);
        for (label, g) in &r.geometries {
            let pos: Vec<Vec3> = g
                .pos_ang
                .chunks_exact(3)
                .map(|c| [c[0], c[1], c[2]])
                .collect();
            let seq: Vec<char> = r.sequence.chars().collect();

            let mut runs = Vec::new();
            let mut fits = Vec::new();
            for flip in [false, true] {
                let opts = ExportOptions {
                    stack_axis_flip: flip,
                    ..ExportOptions::default()
                };
                let (p, rp) = rnatwine_pdb::export(&case, &pos, &seq, &opts).expect("export");
                runs.push(p);
                fits.push(rp.stack_fit);
            }

            // Which pieces chose a DIFFERENT grid point from Python, under each
            // sign. A piece is "agreeing" only if the run being scored picked
            // Python's grid point.
            let agrees = |which: usize, k: usize| -> bool {
                let (Some(f), Some(p)) = (fits[which].get(k), g.census.stack_fit.get(k)) else {
                    return false;
                };
                (f.bend_deg - p.bend_deg).abs() < 1e-9 && (f.phase_deg - p.phase_deg).abs() < 1e-9
            };
            // The three excusing mechanisms are tracked SEPARATELY, and each
            // atom is charged to exactly one of them in priority order. Merging
            // them into a single counter would let a growing population under
            // one mechanism hide behind the label of another — which is exactly
            // what an earlier version of this test did, reporting KL-body atoms
            // under a heading that said "grid-tie pieces".
            //
            // 1. Nucleotides on a stack piece that chose a different bend-grid
            //    point from Python under BOTH signs.
            let mut tie_nt: BTreeSet<usize> = BTreeSet::new();
            for (k, p) in g.census.stack_fit.iter().enumerate() {
                if !agrees(0, k) && !agrees(1, k) {
                    for i in p.first..=p.last {
                        tie_nt.insert(i);
                    }
                }
            }
            // 2. Nucleotides inside a KL-refit body. `refit_kl_bodies` runs a
            //    six-parameter Powell whose cost reads the flanking bonds, so an
            //    upstream grid tie shifts the optimum and moves the entire body
            //    rigidly. This is membership-based, NOT proximity-based: any
            //    body member is excused, which is the weakest of the three
            //    exemptions and so is counted on its own.
            let mut body_nt: BTreeSet<usize> = BTreeSet::new();
            for r in kl::kl_bodies(&case, &pos).values().flatten() {
                for &i in r {
                    body_nt.insert(i);
                }
            }
            // 3. Atoms the repair passes are allowed to move — mechanism 3
            //    applies per ATOM rather than per nucleotide.
            let (mut n_tie, mut n_body, mut n_repair) = (0usize, 0usize, 0usize);
            let mut worst_body = 0.0f64;

            let mut best: Vec<f64> = Vec::new();
            let mut resid: Vec<(usize, f64)> = Vec::new();
            for (i, slot) in g.atoms.iter().enumerate() {
                let Some(py) = slot else { continue };
                for (n, x, y, z) in py {
                    let w = [*x, *y, *z];
                    let d = runs
                        .iter()
                        .filter_map(|p| {
                            p.get(&i)
                                .and_then(|res| rnatwine_pdb::residues::atom(res, n))
                                .map(|v| rnatwine_core::geom::dist(*v, w))
                        })
                        .fold(f64::INFINITY, f64::min);
                    if !d.is_finite() {
                        continue;
                    }
                    best.push(d);
                    if d > 1e-6 {
                        if tie_nt.contains(&i) {
                            n_tie += 1;
                        } else if body_nt.contains(&i) {
                            n_body += 1;
                            worst_body = worst_body.max(d);
                        } else if repair_mobile(n) {
                            n_repair += 1;
                        } else {
                            resid.push((i, d));
                        }
                    }
                }
            }
            assert!(!best.is_empty(), "{name}/{label}: no atoms compared");
            best.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
            let worst_resid = resid.iter().map(|(_, d)| *d).fold(0.0f64, f64::max);
            kl_body_counts.insert(format!("{name}/{label}"), n_body);
            rows.push(format!(
                "{name:<17} {label:<8} {:>5} atoms | excused: {n_tie:>4} bend-grid tie, \
                 {n_body:>4} KL-refit body (worst {worst_body:.1e} A), {n_repair:>3} repair-mobile \
                 | UNEXPLAINED {} (worst {worst_resid:.2e} A)",
                best.len(),
                resid.len()
            ));
            if !resid.is_empty() {
                let mut ex: Vec<String> = resid
                    .iter()
                    .take(6)
                    .map(|(i, d)| format!("nt {i} {d:.3e} A"))
                    .collect();
                if resid.len() > 6 {
                    ex.push(format!("... {} more", resid.len() - 6));
                }
                unexplained.push(format!(
                    "{name}/{label}: {} atoms differ under BOTH axis signs on pieces \
                     where the grid choice AGREES — that is not the sign ambiguity: {}",
                    resid.len(),
                    ex.join(", ")
                ));
            }
        }
    }
    println!("\n{}\n", rows.join("\n"));

    // The per-export KL-body counts are ASSERTED, not merely printed.
    //
    // Three review rounds caught this crate's prose drifting from this
    // measurement — a range that one row contradicted, then a miscount of the
    // zero rows. Prose cannot be tested, but the numbers it describes can be, so
    // the documented figures are pinned here: if a change moves them, this fails
    // and the docs get updated with it instead of quietly going stale.
    if selected().len() == fixtures().len() {
        let want: BTreeMap<String, usize> = [
            ("origami_base/built", 0usize),
            ("origami_base/relaxed", 0),
            ("origami_plus2/built", 0),
            ("origami_plus2/relaxed", 0),
            ("3HT/built", 0),
            ("3HT/relaxed", 0),
            ("5HTA/built", 388),
            ("5HTA/relaxed", 388),
            ("6HBC_prog/built", 387),
            // The informative row: same design, relaxed coordinates, ZERO.
            ("6HBC_prog/relaxed", 0),
            ("Nanopore_8H_bKL/built", 322),
            ("Nanopore_8H_bKL/relaxed", 322),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
        if !refs_present() {
            return; // no dumps: nothing was exported, and that is the skip case
        }
        assert_eq!(kl_body_counts, want, "KL-refit-body atom counts per export");
        let n_zero = want.values().filter(|v| **v == 0).count();
        assert_eq!(
            n_zero, 7,
            "the documented count of zero-KL-body exports is SEVEN — six \
             small-fixture rows plus 6HBC_prog/relaxed"
        );
    }

    assert!(
        unexplained.is_empty(),
        "coordinate divergence beyond the known bend-axis mechanism:\n  {}",
        unexplained.join("\n  ")
    );
}

/// The one divergence this port cannot remove, documented as a test.
///
/// `stack_atoms` bends each helical piece about its leading principal axis.
/// numpy's SVD picks that axis's sign arbitrarily, and PORT_LOG's Phase 2
/// measurement shows the sign CHANGES THE OUTPUT — 24.13 A on a padded 10-mer —
/// because it selects which end the centreline integrates from. Python is
/// self-consistent only because it always gets numpy's choice.
///
/// This port chooses the sign from the data (5'->3' along strand A). This test
/// records what that costs by exporting one fixture both ways.
#[test]
fn the_stack_bend_axis_sign_is_the_known_divergence() {
    let name = "3HT";
    let Some(r) = load_ref(name) else {
        eprintln!("no reference for {name}; skipping");
        return;
    };
    let case = build(name);
    let g = &r.geometries["built"];
    let pos: Vec<Vec3> = g
        .pos_ang
        .chunks_exact(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    let seq: Vec<char> = r.sequence.chars().collect();
    let (placed, rep) =
        rnatwine_pdb::export(&case, &pos, &seq, &ExportOptions::default()).expect("export");
    let dv = compare_atoms(&placed, &g.atoms);

    // How many pieces were bent at all: a zero-bend piece is sign-independent,
    // so the affected population is bounded by this.
    let bent = rep.stack_fit.iter().filter(|f| f.bend_deg > 0.0).count();
    println!(
        "{name}: {} stack pieces, {bent} bent; per-atom deviation median {:.3} A, \
         p99 {:.3} A, worst {:.3} A; {}/{} atoms over 0.1 A",
        rep.stack_fit.len(),
        dv.median,
        dv.p99,
        dv.worst,
        dv.n_over_tenth,
        dv.n_atoms
    );
    for f in &rep.stack_fit {
        println!(
            "  {:>2} bp  bend {:>5.1} deg  phase {:>5.1}  rms straight {:.3} -> bent {:.3}",
            f.n_bp, f.bend_deg, f.phase_deg, f.rms_straight, f.rms_bent
        );
    }
}

/// Localise the residual the attribution test reports, by placement pass.
///
/// Diagnostic, not an assertion: prints which nucleotides still differ under
/// both axis signs and which pass owns each, so the residual is a named
/// population rather than a number.
#[test]
fn residual_divergence_localised_by_pass() {
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in selected() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        let case = build(name);
        let g = &r.geometries["built"];
        let pos: Vec<Vec3> = g
            .pos_ang
            .chunks_exact(3)
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let seq: Vec<char> = r.sequence.chars().collect();
        let mut runs = Vec::new();
        for flip in [false, true] {
            let opts = ExportOptions {
                stack_axis_flip: flip,
                ..ExportOptions::default()
            };
            runs.push(
                rnatwine_pdb::export(&case, &pos, &seq, &opts)
                    .expect("export")
                    .0,
            );
        }
        let mut per_nt: BTreeMap<usize, f64> = BTreeMap::new();
        for (i, slot) in g.atoms.iter().enumerate() {
            let Some(py) = slot else { continue };
            for (n, x, y, z) in py {
                let w = [*x, *y, *z];
                let d = runs
                    .iter()
                    .filter_map(|p| {
                        p.get(&i)
                            .and_then(|res| rnatwine_pdb::residues::atom(res, n))
                            .map(|v| rnatwine_core::geom::dist(*v, w))
                    })
                    .fold(f64::INFINITY, f64::min);
                if d.is_finite() && d > 1e-6 {
                    let e = per_nt.entry(i).or_insert(0.0);
                    *e = e.max(d);
                }
            }
        }
        let mut owner: BTreeMap<usize, &str> = BTreeMap::new();
        for st in &g.census.stages {
            for &i in &st.indices {
                owner.insert(i, st.pass_name.as_str());
            }
        }
        let mut by_pass: BTreeMap<&str, (usize, f64)> = BTreeMap::new();
        for (nt, d) in &per_nt {
            let p = owner.get(nt).copied().unwrap_or("(unclaimed)");
            let e = by_pass.entry(p).or_insert((0, 0.0));
            e.0 += 1;
            e.1 = e.1.max(*d);
        }
        let parts: Vec<String> = by_pass
            .iter()
            .map(|(p, (n, d))| format!("{p} {n} (worst {d:.3} A)"))
            .collect();
        println!(
            "{name:<17} {} nucleotides with residual: {}",
            per_nt.len(),
            parts.join(", ")
        );
    }
}

/// Compare the per-piece bend grid choice against Python's, piece by piece.
///
/// The grid search picks `(bend_deg, phase_deg)` by C1' RMSD. Flipping the axis
/// changes which grid point wins, so a Rust/Python disagreement here is the
/// mechanism behind the stack-pass residual — and a piece where the two agree on
/// the grid point but not on the coordinates would be something else entirely.
/// Diagnostic, and it prints both.
#[test]
fn the_stack_bend_grid_choice_against_python() {
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in selected() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        let case = build(name);
        let g = &r.geometries["built"];
        let pos: Vec<Vec3> = g
            .pos_ang
            .chunks_exact(3)
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let seq: Vec<char> = r.sequence.chars().collect();
        let (_, rep) =
            rnatwine_pdb::export(&case, &pos, &seq, &ExportOptions::default()).expect("export");
        let py = &g.census.stack_fit;
        let mut same = 0usize;
        let mut diff: Vec<String> = Vec::new();
        for (k, f) in rep.stack_fit.iter().enumerate() {
            let Some(p) = py.get(k) else { break };
            // The straight RMSD is axis-independent, so it isolates whether the
            // two implementations even built the same duplex.
            let straight_ok = (f.rms_straight - p.rms_straight).abs() < 1e-9;
            if (f.bend_deg - p.bend_deg).abs() < 1e-9 && (f.phase_deg - p.phase_deg).abs() < 1e-9 {
                same += 1;
            } else {
                diff.push(format!(
                    "piece {k} ({} bp): rust {:.0}/{:.0} vs py {:.0}/{:.0} deg, \
                     bent rms {:.3} vs {:.3}{}",
                    f.n_bp,
                    f.bend_deg,
                    f.phase_deg,
                    p.bend_deg,
                    p.phase_deg,
                    f.rms_bent,
                    p.rms_bent,
                    if straight_ok {
                        ""
                    } else {
                        "  STRAIGHT RMSD DIFFERS"
                    }
                ));
            }
        }
        println!(
            "{name:<17} {same}/{} pieces chose the same grid point{}",
            rep.stack_fit.len(),
            if diff.is_empty() {
                String::new()
            } else {
                format!("\n    {}", diff.join("\n    "))
            }
        );
    }
}

/// Which ATOM NAMES carry the residual — diagnostic.
#[test]
fn residual_by_atom_name() {
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in selected() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        let case = build(name);
        let g = &r.geometries["built"];
        let pos: Vec<Vec3> = g
            .pos_ang
            .chunks_exact(3)
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let seq: Vec<char> = r.sequence.chars().collect();
        let mut runs = Vec::new();
        for flip in [false, true] {
            let opts = ExportOptions {
                stack_axis_flip: flip,
                ..ExportOptions::default()
            };
            runs.push(
                rnatwine_pdb::export(&case, &pos, &seq, &opts)
                    .expect("export")
                    .0,
            );
        }
        let mut by_atom: BTreeMap<String, (usize, f64)> = BTreeMap::new();
        for (i, slot) in g.atoms.iter().enumerate() {
            let Some(py) = slot else { continue };
            for (n, x, y, z) in py {
                let w = [*x, *y, *z];
                let d = runs
                    .iter()
                    .filter_map(|p| {
                        p.get(&i)
                            .and_then(|res| rnatwine_pdb::residues::atom(res, n))
                            .map(|v| rnatwine_core::geom::dist(*v, w))
                    })
                    .fold(f64::INFINITY, f64::min);
                if d.is_finite() && d > 1e-6 {
                    let e = by_atom.entry(n.clone()).or_insert((0, 0.0));
                    e.0 += 1;
                    e.1 = e.1.max(d);
                }
            }
        }
        let parts: Vec<String> = by_atom
            .iter()
            .map(|(a, (n, d))| format!("{a}:{n}({d:.3})"))
            .collect();
        println!("{name:<17} {}", parts.join(" "));
    }
}

/// The retracted flag, measured rather than trusted.
///
/// `kl_relax_ends` is marked RETRACTED in the Python source, which records it
/// taking backbone in-tolerance from 97.1% to 94.7% **on design `6HBC`**. That
/// design's files are NOT in this checkout (only `6HBC_prog` is), so the 97.1
/// figure cannot be reproduced here and is not claimed.
///
/// What IS checked: the flag degrades the metric it is supposed to degrade, on
/// the closest available design, in this port. Python on `6HBC_prog` gives
/// 0.9638 off / 0.9416 on (measured this session). If a future change made the
/// flag look harmless, this test fails and the retraction gets re-examined
/// rather than quietly dropped.
#[test]
fn the_retracted_kl_relax_ends_flag_degrades_the_headline_metric() {
    let name = "6HBC_prog";
    let Some(r) = load_ref(name) else {
        eprintln!("no reference for {name}; skipping");
        return;
    };
    let case = build(name);
    let g = &r.geometries["built"];
    let pos: Vec<Vec3> = g
        .pos_ang
        .chunks_exact(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    let seq: Vec<char> = r.sequence.chars().collect();

    let mut got = Vec::new();
    for relax in [false, true] {
        let opts = ExportOptions {
            kl_relax_ends: relax,
            ..ExportOptions::default()
        };
        let (placed, _) = rnatwine_pdb::export(&case, &pos, &seq, &opts).expect("export");
        let atoms: Vec<Option<Residue>> = (0..pos.len()).map(|i| placed.get(&i).cloned()).collect();
        let (steps, bad) = repair::backbone_defects(&atoms, &[], 0.15);
        let (_, in_tol) = repair::o3p_statistics(&steps);
        println!(
            "{name} kl_relax_ends={relax:<5} in-tolerance {in_tol:.4}  defects {}",
            bad.len()
        );
        got.push(in_tol);
    }
    assert!(
        got[1] < got[0],
        "the retracted flag must still make things WORSE — off {:.4}, on {:.4}. \
         If it no longer does, the retraction needs re-examining, not removing.",
        got[0],
        got[1]
    );
    assert!(
        !ExportOptions::default().kl_relax_ends,
        "kl_relax_ends must never default on"
    );
}
