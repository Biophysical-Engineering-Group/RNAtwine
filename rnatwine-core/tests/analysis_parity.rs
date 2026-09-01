//! The four report metrics, the `.dat` round trip, and helix fitting, against
//! the Python golden dumps.
//!
//! # What is asserted, and at what tolerance
//!
//! Per `ADOPTED_TERMS.md` §6.5 and the Phase-2 brief:
//!
//! * **The integer counts are EXACT** — KLs formed, clashes under 0.45 nm, stacks
//!   disturbed. An integer off by one is a real disagreement about the structure
//!   (which pair clashes, which stack stretched), not a tolerance question, and
//!   the references carry the per-pair and per-stack detail so a disagreement can
//!   be attributed rather than merely observed.
//! * **RMSD to 1e-6**, the brief's figure.
//! * Everything is asserted at **both** geometries — built and relaxed. The built
//!   geometry alone is a weak test for the same reason it is for the energy
//!   terms: `rmsd_nm` is exactly 0 there by construction, so a port that returned
//!   a constant zero would pass.
//!
//! # Regenerating
//!
//! ```text
//! cd RNAtwine
//! OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_report.py --all
//! cp porting/reference_report/*.json ../rnatwine-rs/rnatwine-core/tests/refs/report/
//! ```
//!
//! The dumper reads `porting/reference/*.{json,npz}` for the relaxed coordinates
//! rather than re-folding, and asserts its own aggregate metrics against that
//! reference set, so the two dumps cannot describe different structures.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rnatwine_core::analysis::helixfit as ahf;
use rnatwine_core::analysis::report::{
    self, check, clashes, CheckOptions, KlDetail, RelaxationReport,
};
use rnatwine_core::geom::{Positions, Vec3};
use rnatwine_core::io::elastic_build::EdgeClass;
use rnatwine_core::io::pyfurnace_pk::KissingLoop;
use rnatwine_core::io::write_config::render_configuration_from_str;
use rnatwine_core::model::{RelaxationCase, Termination};
use rnatwine_core::solve::elastic::{ElasticModel, RelaxResult};
use serde_json::Value;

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

/// The brief's RMSD tolerance.
const RMSD_TOL: f64 = 1e-6;

fn refs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("report")
}

/// Load one reference, or `None` with a printed notice.
///
/// Fails loudly rather than skipping when the directory exists but a fixture is
/// missing: a partially regenerated reference set reporting green on five of six
/// designs is worse than a hard error.
fn load(name: &str) -> Option<Value> {
    let dir = refs_dir();
    if !dir.exists() {
        eprintln!(
            "SKIP: {} does not exist. Regenerate with\n  cd RNAtwine && \
             OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_report.py --all",
            dir.display()
        );
        return None;
    }
    let p = dir.join(format!("{name}.json"));
    let txt = std::fs::read_to_string(&p).unwrap_or_else(|e| {
        panic!(
            "{} exists but {name}.json is missing or unreadable: {e}",
            dir.display()
        )
    });
    Some(serde_json::from_str(&txt).expect("reference is valid JSON"))
}

fn f64s(v: &Value) -> Vec<f64> {
    v.as_array()
        .expect("expected an array")
        .iter()
        .map(|x| x.as_f64().expect("expected a float"))
        .collect()
}

fn usizes(v: &Value) -> Vec<usize> {
    v.as_array()
        .expect("expected an array")
        .iter()
        .map(|x| usize::try_from(x.as_i64().expect("expected an int")).unwrap())
        .collect()
}

fn positions(v: &Value) -> Positions {
    Positions::from_flat(f64s(v)).expect("a flat (N,3) coordinate array")
}

fn edge_class(s: &str) -> EdgeClass {
    match s {
        "backbone" => EdgeClass::Backbone,
        "crossov" => EdgeClass::Crossov,
        "rung" => EdgeClass::Rung,
        "diagonalT" => EdgeClass::DiagonalT,
        "diagonalB" => EdgeClass::DiagonalB,
        other => panic!("unknown edge class {other:?}"),
    }
}

fn pair_list(v: &Value) -> Vec<(usize, usize)> {
    let f = usizes(v);
    assert_eq!(f.len() % 2, 0, "a pair list must have an even length");
    f.chunks_exact(2).map(|c| (c[0], c[1])).collect()
}

/// Rebuild the parts of a `RelaxationCase` that `check` reads.
///
/// `check` touches `pos_built`, `edges`, `edge_class`, `pairs`, `kissing_loops`
/// and `segments` — and nothing else. The rest is filled with an empty model, so
/// this test cannot accidentally depend on the Solve-pipeline track's
/// `build_case` while that is still landing. When it lands, the same assertions
/// should be re-run against a real `build_case` result; the reference carries the
/// inputs precisely so both routes can be checked against one target.
fn case_from(v: &Value) -> RelaxationCase {
    let pos_built = positions(&v["pos_built"]);
    let edges = pair_list(&v["edges"]);
    let edge_class: Vec<EdgeClass> = v["edge_class"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| edge_class(s.as_str().unwrap()))
        .collect();
    assert_eq!(
        edges.len(),
        edge_class.len(),
        "edges and classes must be parallel"
    );
    let pairs = pair_list(&v["pairs"]);
    let segments: Vec<Vec<(usize, usize)>> = v["segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            s.as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let a = p.as_array().unwrap();
                    (
                        usize::try_from(a[0].as_i64().unwrap()).unwrap(),
                        usize::try_from(a[1].as_i64().unwrap()).unwrap(),
                    )
                })
                .collect()
        })
        .collect();
    let kissing_loops: Vec<KissingLoop> = v["kissing_loops"]
        .as_array()
        .unwrap()
        .iter()
        .map(|k| {
            let mut kl = KissingLoop::from_ranges(
                k["key"].as_str().unwrap().to_string(),
                (0, 0),
                (0, 0),
                f64::NAN,
                f64::NAN,
            );
            // The dump carries the ORDERED pair list, which is what `check` reads;
            // reconstructing it from ranges would re-derive the antiparallel
            // zip and could differ on an unequal-length declaration.
            kl.pairs = k["pairs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let a = p.as_array().unwrap();
                    (
                        usize::try_from(a[0].as_i64().unwrap()).unwrap(),
                        usize::try_from(a[1].as_i64().unwrap()).unwrap(),
                    )
                })
                .collect();
            kl
        })
        .collect();

    let n = pos_built.len();
    let model = ElasticModel::new(
        pos_built.clone(),
        Vec::new(),
        &[],
        Some(Vec::new()),
        Vec::new(),
        &[],
        Some(Vec::new()),
    )
    .expect("an empty model over N vertices");
    assert_eq!(model.pos0.len(), n);

    RelaxationCase {
        model,
        pos_built,
        edges,
        edge_class,
        pairs,
        kissing_loops,
        open_loops: Vec::new(),
        template: Vec::new(),
        template_source: None,
        reference_kl: None,
        reference_pos: None,
        segments,
        unrestrained_loops: BTreeMap::new(),
        phase_free_loops: BTreeMap::new(),
    }
}

/// A `RelaxResult` at `pos`, matching `dump_report._synthetic_result`.
fn result_at(pos: Positions, energy: f64, termination: Termination) -> RelaxResult {
    RelaxResult {
        ok: true,
        pos,
        energy,
        energy0: energy,
        grad_norm: 0.0,
        grad_norm0: 0.0,
        n_iter: 0,
        n_fev: 1,
        message: "built geometry (no solve)",
        termination,
        per_vertex_energy: None,
    }
}

fn score(v: &Value, key: &str) -> Option<(RelaxationCase, RelaxationReport, Value)> {
    let m = v.get(key)?.clone();
    let case = case_from(v);
    let pos = if key == "metrics_built" {
        case.pos_built.clone()
    } else {
        positions(&v["pos_relaxed"])
    };
    let rep = check(
        &case,
        &result_at(pos, m["energy"].as_f64().unwrap(), Termination::Converged),
        None,
        CheckOptions::default(),
    );
    Some((case, rep, m))
}

/// Assert one geometry's four metrics against the reference. Integers exact.
fn assert_metrics(name: &str, geom: &str, rep: &RelaxationReport, m: &Value) {
    let want_formed = usize::try_from(m["kl_formed_n"].as_i64().unwrap()).unwrap();
    let want_total = usize::try_from(m["kl_total"].as_i64().unwrap()).unwrap();
    let want_clash = usize::try_from(m["clashes"].as_i64().unwrap()).unwrap();
    let want_stacks = usize::try_from(m["stacks_disturbed"].as_i64().unwrap()).unwrap();
    let want_total_stacks = usize::try_from(m["stacks_total"].as_i64().unwrap()).unwrap();
    let want_rmsd = m["rmsd_nm"].as_f64().unwrap();

    // ── the four headline metrics ───────────────────────────────────────────
    assert_eq!(
        (rep.kl_formed_n(), rep.kl_total()),
        (want_formed, want_total),
        "{name}/{geom}: KLs formed"
    );
    assert_eq!(
        rep.n_clashes_045, want_clash,
        "{name}/{geom}: clashes under 0.45 nm"
    );
    assert_eq!(
        (rep.stacks_disturbed, rep.stacks_total),
        (want_stacks, want_total_stacks),
        "{name}/{geom}: stacks disturbed"
    );
    assert!(
        (rep.rmsd_nm - want_rmsd).abs() <= RMSD_TOL * want_rmsd.abs().max(1.0),
        "{name}/{geom}: RMSD {} vs {want_rmsd}",
        rep.rmsd_nm
    );

    // ── the supporting numbers, so a headline disagreement is attributable ──
    let want_max = m["max_disp_nm"].as_f64().unwrap();
    assert!(
        (rep.max_disp_nm - want_max).abs() <= 1e-9 * want_max.abs().max(1.0),
        "{name}/{geom}: max_disp {} vs {want_max}",
        rep.max_disp_nm
    );
    let want_worst = m["worst_rise_change_nm"].as_f64().unwrap();
    assert!(
        (rep.worst_rise_change_nm - want_worst).abs() <= 1e-9 * want_worst.abs().max(1e-6),
        "{name}/{geom}: worst rise change {} vs {want_worst}",
        rep.worst_rise_change_nm
    );

    // The split, which is the whole point on 6HBC_prog: its clasp loop fails
    // differently from its four body loops and a single number describes neither.
    let s = rep.kl_split();
    let ws = &m["kl_split"];
    assert_eq!(
        (
            s.pre_closed_formed,
            s.pre_closed_total,
            s.travelled_formed,
            s.travelled_total
        ),
        (
            usize::try_from(ws["pre_closed_formed"].as_i64().unwrap()).unwrap(),
            usize::try_from(ws["pre_closed_total"].as_i64().unwrap()).unwrap(),
            usize::try_from(ws["travelled_formed"].as_i64().unwrap()).unwrap(),
            usize::try_from(ws["travelled_total"].as_i64().unwrap()).unwrap(),
        ),
        "{name}/{geom}: KL split"
    );

    // Crossover extremes; NaN on the nanopore, which has zero `crossov` edges by
    // the reproduced threshold defect.
    for (got, key) in [
        (rep.crossover_min_ang, "crossover_min_ang"),
        (rep.crossover_max_ang, "crossover_max_ang"),
    ] {
        match m[key].as_f64() {
            Some(w) => assert!(
                (got - w).abs() <= 1e-9 * w.abs().max(1.0),
                "{name}/{geom}: {key} {got} vs {w}"
            ),
            // `_jsonable` writes NaN as null.
            None => assert!(got.is_nan(), "{name}/{geom}: {key} is {got}, expected NaN"),
        }
    }
}

/// Per-loop gap and twist error — the numbers that make `kl_formed` readable.
fn assert_per_kl(name: &str, geom: &str, kl: &[KlDetail], m: &Value) {
    let gaps = m["kl_distance_ang"].as_object().unwrap();
    let errs = m["kl_twist_error_deg"].as_object().unwrap();
    let formed = m["kl_formed_per_loop"].as_object().unwrap();
    let was = m["kl_was_closed"].as_object().unwrap();
    assert_eq!(kl.len(), gaps.len(), "{name}/{geom}: loop count");
    for d in kl {
        let g = gaps[&d.key].as_f64().unwrap();
        let e = errs[&d.key].as_f64().unwrap();
        assert!(
            (d.gap_ang - g).abs() <= 1e-9 * g.abs().max(1.0),
            "{name}/{geom} KL {}: gap {} vs {g}",
            d.key,
            d.gap_ang
        );
        assert!(
            (d.twist_error_deg - e).abs() <= 1e-9 * e.abs().max(1.0),
            "{name}/{geom} KL {}: twist error {} vs {e}",
            d.key,
            d.twist_error_deg
        );
        assert_eq!(
            d.formed,
            formed[&d.key].as_bool().unwrap(),
            "{name}/{geom} KL {}",
            d.key
        );
        assert_eq!(
            d.was_closed,
            was[&d.key].as_bool().unwrap(),
            "{name}/{geom} KL {}",
            d.key
        );
    }
}

#[test]
fn the_four_metrics_match_python_at_both_geometries_on_every_fixture() {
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        for key in ["metrics_built", "metrics_relaxed"] {
            let Some((_case, rep, m)) = score(&v, key) else {
                panic!("{name}: the reference has no {key}");
            };
            assert_metrics(name, key, &rep, &m);
            assert_per_kl(name, key, &rep.kl, &m);
        }
    }
}

#[test]
fn the_per_stack_rise_change_matches_so_a_stack_count_is_attributable() {
    // `stacks_disturbed` is a threshold over this vector. Asserting only the
    // count would let two compensating per-stack errors pass.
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        for key in ["metrics_built", "metrics_relaxed"] {
            let (_case, rep, m) = score(&v, key).unwrap();
            let want = f64s(&m["rise_change_nm"]);
            assert_eq!(
                rep.rise_change_nm.len(),
                want.len(),
                "{name}/{key}: stack count"
            );
            for (k, (&got, &w)) in rep.rise_change_nm.iter().zip(want.iter()).enumerate() {
                assert!(
                    (got - w).abs() <= 1e-9 * w.abs().max(1e-9),
                    "{name}/{key} stack {k}: rise change {got} vs {w}"
                );
            }
        }
    }
}

#[test]
fn the_clash_list_matches_pair_for_pair_not_merely_in_count() {
    // Same argument: an integer count that disagrees by one is a disagreement
    // about a specific pair of nucleotides, and this is what names it.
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        for key in ["metrics_built", "metrics_relaxed"] {
            let (case, _rep, m) = score(&v, key).unwrap();
            let pos = if key == "metrics_built" {
                case.pos_built.clone()
            } else {
                positions(&v["pos_relaxed"])
            };
            let got = clashes(&pos, &case.pairs);
            let want = m["clash_pairs_060"].as_array().unwrap();
            assert_eq!(
                got.len(),
                want.len(),
                "{name}/{key}: clash count under 0.60 nm"
            );
            // Sorted by distance on both sides. Compare as SETS of (i, j) as well
            // as pairwise, so a tie-break difference between two contacts at equal
            // distance reads as an ordering note rather than a false failure.
            let gs: std::collections::BTreeSet<(usize, usize)> =
                got.iter().map(|c| (c.i, c.j)).collect();
            let ws: std::collections::BTreeSet<(usize, usize)> = want
                .iter()
                .map(|r| {
                    let a = r.as_array().unwrap();
                    (
                        usize::try_from(a[0].as_i64().unwrap()).unwrap(),
                        usize::try_from(a[1].as_i64().unwrap()).unwrap(),
                    )
                })
                .collect();
            assert_eq!(gs, ws, "{name}/{key}: the clash SETS differ");
            for (k, (c, r)) in got.iter().zip(want.iter()).enumerate() {
                let a = r.as_array().unwrap();
                let d = a[2].as_f64().unwrap();
                assert!(
                    (c.d_nm - d).abs() <= 1e-12 * d.max(1.0),
                    "{name}/{key} clash {k}: {} vs {d}",
                    c.d_nm
                );
            }
        }
    }
}

#[test]
fn kl_antiparallel_matches_python_on_every_loop() {
    // The metric whose SIGN convention had to be fixed once already: orienting
    // both halves by list position instead of by nucleotide index made every 6HBC
    // loop read parallel. A per-loop assertion against Python is the check that a
    // reintroduced version of that mistake cannot pass.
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        for key in ["metrics_built", "metrics_relaxed"] {
            let (case, _rep, m) = score(&v, key).unwrap();
            let pos = if key == "metrics_built" {
                case.pos_built.clone()
            } else {
                positions(&v["pos_relaxed"])
            };
            let want = m["kl_antiparallel"].as_object().unwrap();
            for kl in &case.kissing_loops {
                let got = report::kl_antiparallel(&pos, &kl.pairs);
                let w = want[&kl.key].as_f64().unwrap();
                assert!(
                    (got - w).abs() <= 1e-9,
                    "{name}/{key} KL {}: antiparallel {got} vs {w}",
                    kl.key
                );
            }
        }
    }
}

#[test]
fn the_report_helpers_match_python_on_real_coordinates() {
    // `kabsch_align`, `principal_frame`, `local_rotations` and `domain_chirality`
    // against Python on each fixture's own coordinates and a deterministic
    // displacement recorded in the dump (no RNG: Rust cannot reproduce numpy's
    // bit stream, so the probe is a shared input).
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        let h = &v["helpers"];
        let built = positions(&v["pos_built"]);
        let probe = positions(&h["probe_pos"]);

        let got = report::kabsch_align(&probe, &built);
        let want = positions(&h["kabsch_align_probe_to_built"]);
        for i in 0..built.len() {
            let d = rnatwine_core::geom::norm(rnatwine_core::geom::sub(got.row(i), want.row(i)));
            assert!(d < 1e-10, "{name}: kabsch_align vertex {i} off by {d}");
        }

        // `principal_frame`'s AXIS SIGNS are arbitrary — a singular vector is
        // defined up to sign and LAPACK and this port resolve it differently, so
        // the two agree up to a per-axis flip. What is asserted is the part that
        // is determined: the magnitude of each coordinate.
        for (probe_pos, want_key) in [
            (&built, "principal_frame_built"),
            (&probe, "principal_frame_probe_vs_built"),
        ] {
            let reference = if want_key == "principal_frame_built" {
                None
            } else {
                Some(&built)
            };
            let g = report::principal_frame(probe_pos, reference);
            let w = positions(&h[want_key]);
            let mut flip = [0.0f64; 3];
            for k in 0..3 {
                // Resolve each axis' sign from the largest-magnitude entry, which
                // is the best-conditioned place to read it.
                let (mut best, mut s) = (0.0f64, 1.0f64);
                for i in 0..g.len() {
                    if w.row(i)[k].abs() > best {
                        best = w.row(i)[k].abs();
                        s = if g.row(i)[k] * w.row(i)[k] < 0.0 {
                            -1.0
                        } else {
                            1.0
                        };
                    }
                }
                flip[k] = s;
            }
            for i in 0..g.len() {
                for k in 0..3 {
                    let d = (flip[k] * g.row(i)[k] - w.row(i)[k]).abs();
                    assert!(
                        d < 1e-9,
                        "{name}: {want_key} vertex {i} axis {k} off by {d}"
                    );
                }
            }
        }

        let pairs = pair_list(&v["pairs"]);
        let rot = report::local_rotations(&built, &probe, &pairs, 2);
        let want = f64s(&h["local_rotations_probe"]);
        assert_eq!(rot.len() * 9, want.len(), "{name}: rotation count");
        let mut worst = 0.0f64;
        for (i, m) in rot.iter().enumerate() {
            for a in 0..3 {
                for b in 0..3 {
                    worst = worst.max((m[a][b] - want[i * 9 + a * 3 + b]).abs());
                }
            }
        }
        // A local Kabsch over 5-10 near-planar points; 1e-9 is far inside the
        // conditioning and well above the ~1e-15 both sides reach on well-posed
        // neighbourhoods.
        assert!(
            worst < 1e-9,
            "{name}: local_rotations worst entry off by {worst}"
        );

        if let Some(w) = h["domain_chirality_built"].as_f64() {
            let domains: Vec<Vec<usize>> = v["segments"]
                .as_array()
                .unwrap()
                .iter()
                .map(|s| {
                    s.as_array()
                        .unwrap()
                        .iter()
                        .map(|p| {
                            usize::try_from(p.as_array().unwrap()[0].as_i64().unwrap()).unwrap()
                        })
                        .collect()
                })
                .collect();
            let g = report::domain_chirality(&built, &domains);
            assert!(
                (g - w).abs() <= 1e-9 * w.abs().max(1.0),
                "{name}: domain_chirality {g} vs {w}"
            );
        }
    }
}

#[test]
fn the_summary_line_spells_out_a_capped_or_abnormal_label() {
    // "Capped" read as "converged" is the specific misreading this contract
    // exists to prevent, so the label must be unmistakable in the one-liner.
    let Some(v) = load("origami_base") else {
        return;
    };
    let case = case_from(&v);
    for (t, needle) in [
        (Termination::Converged, "converged"),
        (Termination::IterationCap, "PLATEAU AT CAP"),
        (Termination::Abnormal, "ABNORMAL TERMINATION"),
    ] {
        let rep = check(
            &case,
            &result_at(case.pos_built.clone(), 1.0, t),
            None,
            CheckOptions::default(),
        );
        let s = rep.summary();
        assert!(s.contains(needle), "{t:?}: {s}");
        // And every one of the four metrics is in it, always.
        for token in ["KLs formed", "clashes<0.45nm", "RMSD", "stacks disturbed"] {
            assert!(s.contains(token), "{token} missing from: {s}");
        }
    }
}

// ── the .dat round trip ─────────────────────────────────────────────────────

/// A design's `.dat`, from `RNATWINE_DESIGNS`. `None` means "skip".
fn design_dat(name: &str) -> Option<PathBuf> {
    common::optional_design(name).map(|d| d.dat)
}

#[test]
fn a_relaxed_structure_round_trips_through_the_dat_format() {
    // Write the relaxed geometry against the design's own template, then read it
    // back with THIS crate's reader and confirm the coordinates survive. The
    // Python reader is exercised by `dat_roundtrip_via_python.rs`'s companion
    // script; this is the in-crate half, which runs without a Python interpreter.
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        let Some(dat) = design_dat(name) else {
            panic!("{name}: no .dat found; the design registry is absent");
        };
        let template = std::fs::read_to_string(&dat).unwrap();
        let built = positions(&v["pos_built"]);
        let relaxed = positions(&v["pos_relaxed"]);
        let pairs = pair_list(&v["pairs"]);

        let text = render_configuration_from_str(&relaxed, &template, Some(&built), &pairs)
            .unwrap_or_else(|e| panic!("{name}: {e}"));

        // Header preserved verbatim, including the box line.
        let tl: Vec<&str> = template.lines().collect();
        let ol: Vec<&str> = text.lines().collect();
        assert_eq!(&ol[..3], &tl[..3], "{name}: the header changed");

        // Read back and compare. `%.6f` in oxDNA units is a 1e-6 oU step, and
        // 1 oU = 0.8518 nm, so the step is 8.518e-7 nm and the worst rounding
        // error is half of it, 4.26e-7 nm. The 1e-6 nm bound below is therefore
        // the FORMAT's quantisation with only ~2.3x headroom — a tight bound, not
        // a loose one: a genuine disagreement would have to be smaller than one
        // format step to pass it.
        let tmp = std::env::temp_dir().join(format!("rnatwine_roundtrip_{name}.dat"));
        std::fs::write(&tmp, &text).unwrap();
        let back = rnatwine_core::io::read_configuration(&tmp).unwrap();
        std::fs::remove_file(&tmp).ok();
        assert_eq!(back.com.len(), relaxed.len(), "{name}: particle count");
        let mut worst = 0.0f64;
        for i in 0..relaxed.len() {
            for k in 0..3 {
                worst = worst
                    .max((back.com.row(i)[k] * rnatwine_core::OXU_TO_NM - relaxed.row(i)[k]).abs());
            }
        }
        assert!(worst < 1e-6, "{name}: worst coordinate drift {worst} nm");

        // Orientation vectors: unit and orthogonal on every nucleotide. oxView
        // draws a left-handed frame wrong, and a length that is not 1 shows up as
        // a stretched base.
        for i in 0..back.a1.len() {
            let (a1, a3) = (back.a1.row(i), back.a3.row(i));
            assert!(
                (rnatwine_core::geom::norm(a1) - 1.0).abs() < 1e-9,
                "{name} nt {i}: |a1| = {}",
                rnatwine_core::geom::norm(a1)
            );
            assert!(
                (rnatwine_core::geom::norm(a3) - 1.0).abs() < 1e-9,
                "{name} nt {i}: |a3| = {}",
                rnatwine_core::geom::norm(a3)
            );
            assert!(
                rnatwine_core::geom::dot(a1, a3).abs() < 1e-9,
                "{name} nt {i}: a1 . a3 = {}",
                rnatwine_core::geom::dot(a1, a3)
            );
        }
    }
}

#[test]
fn writing_the_built_geometry_back_reproduces_the_template_positions() {
    // The identity case: writing the coordinates the template already holds must
    // give back the same numbers to the format's precision, with the orientation
    // rotations being the identity. This is what catches a unit-conversion error
    // that a relaxed-only test would attribute to the solver.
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
    for name in fixtures() {
        let name = name.as_str();
        let Some(v) = load(name) else { return };
        let Some(dat) = design_dat(name) else { return };
        let template = std::fs::read_to_string(&dat).unwrap();
        let built = positions(&v["pos_built"]);
        let pairs = pair_list(&v["pairs"]);
        let text = render_configuration_from_str(&built, &template, Some(&built), &pairs).unwrap();
        let tmp = std::env::temp_dir().join(format!("rnatwine_identity_{name}.dat"));
        std::fs::write(&tmp, &text).unwrap();
        let back = rnatwine_core::io::read_configuration(&tmp).unwrap();
        let orig = rnatwine_core::io::read_configuration(&dat).unwrap();
        std::fs::remove_file(&tmp).ok();
        let mut worst_p = 0.0f64;
        let mut worst_a1 = 0.0f64;
        let mut worst_a3 = 0.0f64;
        let mut worst_skew = 0.0f64;
        for i in 0..orig.com.len() {
            let (o1, o3) = (orig.a1.row(i), orig.a3.row(i));
            worst_skew = worst_skew.max(rnatwine_core::geom::dot(o1, o3).abs());
            for k in 0..3 {
                worst_p = worst_p.max((back.com.row(i)[k] - orig.com.row(i)[k]).abs());
                worst_a1 = worst_a1.max((back.a1.row(i)[k] - o1[k]).abs());
                worst_a3 = worst_a3.max((back.a3.row(i)[k] - o3[k]).abs());
            }
        }
        assert!(worst_p < 1e-6, "{name}: position drift {worst_p} oU");
        // `a1` is only normalised, so it must come back at write precision.
        assert!(worst_a1 < 1e-9, "{name}: a1 drift {worst_a1}");
        // `a3` is deliberately RE-ORTHOGONALISED against `a1` (Python does the
        // same: `a3 -= (a3 @ a1) * a1`), so it moves by however far the template's
        // own frame was off perpendicular — measured 3.794e-4 on origami_base's
        // `.dat`, which is the template's own rounding, not a porting error. The
        // bound is therefore the template's skew, not a fixed epsilon: asserting
        // 1e-9 here would be asserting that the re-orthogonalisation does nothing.
        assert!(
            worst_a3 <= worst_skew * 1.5 + 1e-9,
            "{name}: a3 moved {worst_a3}, more than the template's own \
             non-orthogonality {worst_skew} explains"
        );
        // What the re-orthogonalisation must GUARANTEE, in exchange:
        for i in 0..back.a1.len() {
            assert!(
                rnatwine_core::geom::dot(back.a1.row(i), back.a3.row(i)).abs() < 1e-9,
                "{name} nt {i}: the written frame is not orthogonal"
            );
        }
    }
}

// ── analysis/helixfit.py ────────────────────────────────────────────────────

fn load_named(name: &str) -> Option<Value> {
    let p = refs_dir().join(format!("{name}.json"));
    if !p.exists() {
        eprintln!(
            "SKIP: {} is missing; regenerate the report references",
            p.display()
        );
        return None;
    }
    Some(serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap())
}

#[test]
fn the_observed_geometry_constants_match_python_exactly() {
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let c = &v["constants"];
    let pair = |k: &str| -> (f64, f64) {
        let a = f64s(&c[k]);
        (a[0], a[1])
    };
    assert_eq!(
        pair("BEND_OBSERVED_DEG_PER_BP"),
        ahf::BEND_OBSERVED_DEG_PER_BP
    );
    assert_eq!(pair("BEND_OBSERVED_P10_P90"), ahf::BEND_OBSERVED_P10_P90);
    assert_eq!(pair("TWIST_OBSERVED_DPB"), ahf::TWIST_OBSERVED_DPB);
    assert_eq!(pair("TWIST_OBSERVED_P10_P90"), ahf::TWIST_OBSERVED_P10_P90);
    assert_eq!(pair("BP_PER_TURN_OBSERVED"), ahf::BP_PER_TURN_OBSERVED);
    assert_eq!(
        usize::try_from(c["PAD_5P_NT"].as_i64().unwrap()).unwrap(),
        ahf::PAD_5P_NT
    );
    assert_eq!(c["PAD_5P_SEQ"].as_str().unwrap(), ahf::PAD_5P_SEQ);
    for (k, got) in [
        ("NT_STEP", ahf::NT_STEP),
        ("NT_ANGLES", ahf::NT_ANGLES),
        ("FLIP_STEP", ahf::FLIP_STEP),
        ("FLIP_ANGLES", ahf::FLIP_ANGLES),
    ] {
        let w = f64s(&c[k]);
        for i in 0..3 {
            assert_eq!(got[i], w[i], "{k}[{i}]");
        }
    }

    // STEP_TWIST_DEG / STEP_RISE_ANG are DERIVED from the transforms on both
    // sides, so these are a check on the derivation, not on a transcription.
    let (ax, pt, twist, rise) = ahf::screw_axis();
    let (wt, wr) = (
        c["STEP_TWIST_DEG"].as_f64().unwrap(),
        c["STEP_RISE_ANG"].as_f64().unwrap(),
    );
    assert!((twist - wt).abs() < 1e-11, "STEP_TWIST_DEG {twist} vs {wt}");
    assert!((rise - wr).abs() < 1e-12, "STEP_RISE_ANG {rise} vs {wr}");
    let (wa, wp) = (f64s(&c["AXIS"]), f64s(&c["AXIS_PT"]));
    for i in 0..3 {
        assert!(
            (ax[i] - wa[i]).abs() < 1e-12,
            "AXIS[{i}] {} vs {}",
            ax[i],
            wa[i]
        );
        assert!(
            (pt[i] - wp[i]).abs() < 1e-9,
            "AXIS_PT[{i}] {} vs {}",
            pt[i],
            wp[i]
        );
    }
}

#[test]
fn the_embedded_residue_library_matches_pythons_parse_atom_for_atom() {
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let lib = ahf::load_rnalib().unwrap();
    let r = &v["rnalib"];
    let bases: Vec<String> = r["bases"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap().into())
        .collect();
    let got: Vec<String> = lib.keys().map(std::string::ToString::to_string).collect();
    assert_eq!(got, bases, "the base set differs");
    for b in &bases {
        let ch = b.chars().next().unwrap();
        let names: Vec<&str> = r["atom_names"][b]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s.as_str().unwrap())
            .collect();
        let xyz = f64s(&r["xyz"][b]);
        assert_eq!(lib[&ch].len(), names.len(), "base {b}: atom count");
        for (i, a) in lib[&ch].iter().enumerate() {
            // Order is load-bearing: `build_duplex` emits in this order.
            assert_eq!(a.name, names[i], "base {b} atom {i}");
            for k in 0..3 {
                assert_eq!(a.xyz[k], xyz[i * 3 + k], "base {b} atom {i} coord {k}");
            }
        }
    }
}

fn assert_xyz(name: &str, got: &[Vec3], want: &[f64], tol: f64) {
    assert_eq!(got.len() * 3, want.len(), "{name}: atom count");
    let mut worst = 0.0f64;
    for (i, p) in got.iter().enumerate() {
        for k in 0..3 {
            worst = worst.max((p[k] - want[i * 3 + k]).abs());
        }
    }
    assert!(
        worst <= tol,
        "{name}: worst coordinate off by {worst} A (tol {tol})"
    );
}

#[test]
fn build_duplex_matches_python_atom_for_atom() {
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let b = &v["build_duplex"];
    let seq = b["seq"].as_str().unwrap();
    let d = ahf::build_duplex(seq).unwrap();
    // ~10 chained screws of ~10 A coordinates: 1e-11 A is ~1e-12 relative, which
    // is the accumulated rounding of the transform chain, not a porting margin.
    assert_xyz("build_duplex", &d.xyz, &f64s(&b["xyz"]), 1e-11);
    let names: Vec<&str> = b["names"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap())
        .collect();
    assert_eq!(d.names, names, "atom names");
    let strand: Vec<char> = b["strand"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap().chars().next().unwrap())
        .collect();
    assert_eq!(d.strand, strand, "strand labels");
    assert_eq!(d.resnum, usizes(&b["resnum"]), "residue numbers");
}

#[test]
fn apply_twist_matches_python() {
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let b = &v["build_duplex"];
    let t = &v["apply_twist"];
    let d = ahf::build_duplex(b["seq"].as_str().unwrap()).unwrap();
    let y = ahf::apply_twist(
        &d.xyz,
        &d.strand,
        &d.resnum,
        usize::try_from(t["n_bp"].as_i64().unwrap()).unwrap(),
        t["delta_deg_per_bp"].as_f64().unwrap(),
    );
    // The rotation is about AXIS_PT, ~8.5 A from the origin, so a 1e-9 difference
    // in the axis point reaches the coordinates at the same scale.
    assert_xyz("apply_twist", &y, &f64s(&t["xyz"]), 1e-9);
}

#[test]
fn build_bent_matches_python_with_bend_twist_and_both_phases_on() {
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let b = &v["build_bent"];
    let d = ahf::build_bent_with(
        b["seq"].as_str().unwrap(),
        b["bend_deg"].as_f64().unwrap(),
        b["min_frac"].as_f64().unwrap(),
        b["phase0_deg"].as_f64().unwrap(),
        b["minor_phase_deg"].as_f64().unwrap(),
        b["twist_dpb"].as_f64().unwrap(),
        &ahf::load_rnalib().unwrap(),
    )
    .unwrap();
    assert_eq!(
        d.len(),
        usize::try_from(b["n_atoms"].as_i64().unwrap()).unwrap(),
        "trimmed atom count"
    );
    // Twist about AXIS_PT, then the bend's own PCA axis and frame interpolation:
    // three chained fits, so 1e-8 A on a ~30 A structure.
    assert_xyz("build_bent", &d.xyz, &f64s(&b["xyz"]), 1e-8);

    let z = &v["build_bent_zero"];
    let d0 = ahf::build_bent("GCGCAUGCGC", 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
    assert_xyz("build_bent(zero)", &d0.xyz, &f64s(&z["xyz"]), 1e-11);
}

#[test]
fn fit_ideal_is_exact_agrees_with_python() {
    // The transpose detector, on both sides. Python measures rmsd 5.6e-15.
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let w = &v["fit_ideal_is_exact"];
    let r = ahf::fit_ideal_is_exact("GCGCAUGCGC").unwrap();
    // `_jsonable` coerces this record's ints to floats (it writes 428.0, not 428),
    // so it must be read as one — `as_i64` returns None on a JSON float.
    let want_atoms = w["n_atoms"].as_f64().unwrap();
    assert!(
        want_atoms.fract() == 0.0,
        "n_atoms is not integral: {want_atoms}"
    );
    assert_eq!(r.n_atoms, want_atoms as usize, "matched atom count");
    let wr = w["rmsd"].as_f64().unwrap();
    assert!(wr < 1e-13, "the reference itself should be exact, got {wr}");
    assert!(r.rmsd < 1e-9, "rust rmsd {} (python {wr})", r.rmsd);
    assert_eq!(r.params.bend_deg, w["bend_deg"].as_f64().unwrap(), "bend");
    assert_eq!(
        r.params.min_frac,
        w["min_frac"].as_f64().unwrap(),
        "min_frac"
    );
    assert_eq!(
        r.params.twist_dpb,
        w["twist_dpb"].as_f64().unwrap(),
        "twist"
    );
    // `_jsonable` coerces Python's bool to a float, so `ok` reads as 1.0.
    assert_eq!(
        w["ok"].as_f64().unwrap(),
        1.0,
        "the reference fit did not succeed"
    );
    let wbp = w["bp_per_turn"].as_f64().unwrap();
    assert!(
        (r.bp_per_turn - wbp).abs() < 1e-11,
        "bp_per_turn {} vs {wbp}",
        r.bp_per_turn
    );
}

#[test]
fn fit_fragment_recovers_pythons_parameters_on_a_bent_target() {
    // Grid then coordinate-descent refine, against a known bent/twisted target.
    // The refine is the part most likely to diverge: it is a discrete walk, so a
    // tiny difference in one RMSD can change which step is accepted.
    let Some(v) = load_named("helixfit") else {
        return;
    };
    let f = &v["fit_fragment_bent"];
    let bent = &v["build_bent"];
    let seq = bent["seq"].as_str().unwrap();
    let target = ahf::duplex_as_target(
        &ahf::build_bent_with(
            seq,
            bent["bend_deg"].as_f64().unwrap(),
            bent["min_frac"].as_f64().unwrap(),
            bent["phase0_deg"].as_f64().unwrap(),
            bent["minor_phase_deg"].as_f64().unwrap(),
            bent["twist_dpb"].as_f64().unwrap(),
            &ahf::load_rnalib().unwrap(),
        )
        .unwrap(),
    );
    let opts = ahf::FitOptions {
        bend_grid: f64s(&f["bend_grid"]),
        frac_grid: f64s(&f["frac_grid"]),
        phase_grid: f64s(&f["phase_grid"]),
        minor_grid: f64s(&f["minor_grid"]),
        twist_grid: f64s(&f["twist_grid"]),
        min_atoms: 20,
        refine: f["refine"].as_bool().unwrap(),
        fix: Vec::new(),
    };
    let r = ahf::fit_fragment(&target, seq, None, &opts).unwrap();
    assert_eq!(
        r.n_atoms,
        usize::try_from(f["n_atoms"].as_i64().unwrap()).unwrap(),
        "matched atom count"
    );
    let wr = f["rmsd"].as_f64().unwrap();
    assert!(
        (r.rmsd - wr).abs() <= 1e-6 * wr.max(1e-6),
        "rmsd {} vs {wr}",
        r.rmsd
    );
    for (got, key) in [
        (r.params.bend_deg, "bend_deg"),
        (r.params.min_frac, "min_frac"),
        (r.params.phase0_deg, "phase0_deg"),
        (r.params.minor_phase_deg, "minor_phase_deg"),
        (r.params.twist_dpb, "twist_dpb"),
        (r.bp_per_turn, "bp_per_turn"),
    ] {
        let w = f[key].as_f64().unwrap();
        assert!(
            (got - w).abs() <= 1e-6 * w.abs().max(1e-6),
            "{key}: {got} vs {w}"
        );
    }
}

#[test]
fn the_levenberg_marquardt_reaches_scipys_calibrate_answer() {
    // The measurement behind the LM choice (see `analysis/lm.rs`'s module docs).
    // SciPy runs `least_squares(xtol=1e-14, ftol=1e-14)` on the same five
    // parameters over the same six segments.
    let Some(v) = load_named("calibrate") else {
        return;
    };
    let pos = positions(&v["pos_built"]);
    let segments: Vec<Vec<(usize, usize)>> = v["segments_used"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            s.as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let a = p.as_array().unwrap();
                    (
                        usize::try_from(a[0].as_i64().unwrap()).unwrap(),
                        usize::try_from(a[1].as_i64().unwrap()).unwrap(),
                    )
                })
                .collect()
        })
        .collect();
    let min_bp = usize::try_from(v["min_bp"].as_i64().unwrap()).unwrap();
    let n_use = usize::try_from(v["n_use"].as_i64().unwrap()).unwrap();
    assert_eq!(min_bp, 11, "calibrate's floor is 11 bp, not 8");

    let (p, rmsd) = ahf::calibrate(&pos, &segments, min_bp, n_use).unwrap();
    let want = f64s(&v["solution"]);
    let want_rmsd = v["rmsd_nm"].as_f64().unwrap();
    let got = p.as_vector();
    let mut worst_rel = 0.0f64;
    for k in 0..5 {
        worst_rel = worst_rel.max((got[k] - want[k]).abs() / want[k].abs().max(1e-3));
    }
    // 1e-8 relative. The two solvers take different paths — SciPy's `trf` with a
    // trust region against this Marquardt-damped Gauss-Newton — so they stop at
    // different points of the same basin; what is asserted is that the basin is
    // the same one and the residual agrees.
    assert!(
        worst_rel < 1e-8,
        "worst parameter disagreement {worst_rel} relative: {got:?} vs {want:?}"
    );
    assert!(
        (rmsd - want_rmsd).abs() <= 1e-9 * want_rmsd,
        "pooled RMSD {rmsd} vs {want_rmsd}"
    );
    // And the fit must be as good as SciPy's, not merely close to its parameters:
    // a worse RMSD at similar parameters would mean the port stopped early.
    assert!(
        rmsd <= want_rmsd * (1.0 + 1e-9),
        "rust RMSD {rmsd} is worse than SciPy's {want_rmsd}"
    );
}
