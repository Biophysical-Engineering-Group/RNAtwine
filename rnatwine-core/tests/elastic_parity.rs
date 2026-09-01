//! Energy, gradient and optimiser parity against the Python golden dumps.
//!
//! # What is asserted, and what is deferred
//!
//! The references in `tests/refs/elastic/*.json` carry **two** sets of numbers per
//! geometry, and the distinction is the whole structure of this file:
//!
//! - **`subset_*`** — the model with every optional term detached, so
//!   `energy_gradient` reduces to stretch + bend, which is what the elastic-core
//!   track owns. Asserted now, at 1e-9 relative.
//! - **`full_*`** — the model with all nine adopted terms attached. Asserted by
//!   the `#[ignore]`d tests at the bottom, which Phase 2 turns on once the KL and
//!   Structural tracks have landed their terms. They are written and left in place
//!   deliberately: a test that does not exist yet is a test nobody remembers to
//!   write, and `cargo test -- --ignored` names exactly what is still missing.
//!
//! Regenerate the references with
//!
//! ```text
//! cd RNAtwine
//! OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_elastic_core.py --all
//! PYTHONPATH=src python porting/export_elastic_refs.py
//! ```
//!
//! # Tolerance
//!
//! **1e-9 relative** on the total energy and on the gradient norm, per the brief.
//! In practice the subset agrees far better than that (see PORT_LOG.md for the
//! measured residuals) because both sides evaluate the same closed forms over the
//! same edge list in the same order. Where the measured agreement is materially
//! tighter than 1e-9 the test says so, so a future regression that merely stays
//! inside 1e-9 is still visible.
//!
//! Edge ORDER is preserved from the dump and is load-bearing: floating-point
//! summation is not associative, so a permuted edge list does not reproduce the
//! total bit-for-bit.

use std::path::{Path, PathBuf};

use rnatwine_core::config::Flags;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::build::{build_case, CaseOptions, RelaxationCase};
use rnatwine_core::pipeline::{self, AssemblyState};
use rnatwine_core::solve::elastic::MaxDev;
use rnatwine_core::solve::gradcheck::gradient_probe;
use rnatwine_core::solve::graph::connected_components;
use rnatwine_core::solve::lbfgs::{self, Options};
use rnatwine_core::solve::{contact, ElasticModel};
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
    common::fixtures_from_refs(&refs_dir(), &["lbfgs_probes"])
}

/// The brief's tolerance: 1e-9 relative on the total and on the gradient norm.
const REL_TOL: f64 = 1e-9;

fn refs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("elastic")
}

/// Load one fixture's reference, or `None` with a printed notice.
///
/// Fails loudly rather than skipping when the directory exists but a fixture is
/// missing: a partially regenerated reference set reporting green on five of six
/// designs is worse than a hard error.
fn load(name: &str) -> Option<Value> {
    let dir = refs_dir();
    if !dir.exists() {
        eprintln!(
            "SKIP: {} does not exist. Regenerate with\n  cd RNAtwine && \
             OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_elastic_core.py --all && \
             PYTHONPATH=src python porting/export_elastic_refs.py",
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

fn f64s(v: &Value, key: &str) -> Vec<f64> {
    v[key]
        .as_array()
        .unwrap_or_else(|| panic!("missing array {key}"))
        .iter()
        .map(|x| x.as_f64().expect("number"))
        .collect()
}

fn usizes(v: &Value, key: &str) -> Vec<usize> {
    v[key]
        .as_array()
        .unwrap_or_else(|| panic!("missing array {key}"))
        .iter()
        .map(|x| {
            let n = x.as_i64().expect("integer");
            usize::try_from(n).expect("non-negative index")
        })
        .collect()
}

/// Build the SUBSET model (no optional terms) straight from the dumped arrays.
///
/// Deliberately not built through `build_case` / `build_solve_model` — those are
/// other tracks' work, and going through them would make an energy failure
/// indistinguishable from a model-construction failure.
fn subset_model(r: &Value) -> ElasticModel {
    let pos = Positions::from_flat(f64s(r, "pos_built")).expect("pos_built is a multiple of 3");
    let ei = usizes(r, "edges");
    let edges: Vec<(usize, usize)> = ei.chunks_exact(2).map(|c| (c[0], c[1])).collect();
    let ti = usizes(r, "triples");
    let triples: Vec<(usize, usize, usize)> =
        ti.chunks_exact(3).map(|c| (c[0], c[1], c[2])).collect();
    let m = ElasticModel::new(
        pos,
        edges,
        &f64s(r, "k_edge"),
        Some(f64s(r, "rest_len")),
        triples,
        &f64s(r, "k_bend"),
        Some(f64s(r, "rest_angle")),
    )
    .expect("the dumped arrays are self-consistent");

    // `l_avg` is derived from pos0 in both implementations; assert rather than
    // overwrite, so a divergence in the Voronoi length surfaces here rather than
    // being papered over by the reference.
    let l_ref = f64s(r, "l_avg");
    assert_eq!(m.bend.l_avg.len(), l_ref.len(), "l_avg length");
    for (k, (&got, &want)) in m.bend.l_avg.iter().zip(l_ref.iter()).enumerate() {
        assert!(
            rel(got, want) < 1e-12,
            "l_avg[{k}]: {got} vs {want} — the rest-configuration Voronoi length \
             must be derived from pos0 identically"
        );
    }
    m
}

fn rel(got: f64, want: f64) -> f64 {
    if want == 0.0 {
        got.abs()
    } else {
        (got - want).abs() / want.abs()
    }
}

fn inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
}

// ── the subset assertions, live now ─────────────────────────────────────────

#[test]
fn subset_energy_matches_python_at_all_three_geometries() {
    let mut checked = 0;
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
        let Some(r) = load(name) else { return };
        let mut m = subset_model(&r);
        assert!(
            !r["has_max_dev"].as_bool().unwrap(),
            "{name}: the adopted path produces no max_dev; if this fires, the fixture set changed"
        );

        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, true, true);

            let want = g["subset_energy"].as_f64().unwrap();
            let e = rel(out.energy, want);
            assert!(
                e < REL_TOL,
                "{name}/{label} total: rust {} vs python {want}, rel {e:.3e}",
                out.energy
            );

            // Itemised: a wrong split that happens to sum right is still wrong.
            let ws = g["subset_stretch"].as_f64().unwrap();
            let wb = g["subset_bend"].as_f64().unwrap();
            let es = rel(out.term("stretch").unwrap(), ws);
            let eb = rel(out.term("bend").unwrap(), wb);
            assert!(es < REL_TOL, "{name}/{label} stretch rel {es:.3e}");
            // `bend` is exactly 0.0 at the built geometry by construction (its
            // rests are measured there), so a relative test is vacuous; compare
            // absolutely against the reference's own near-zero.
            if wb.abs() > 1e-12 {
                assert!(eb < REL_TOL, "{name}/{label} bend rel {eb:.3e}");
            } else {
                assert!(
                    out.term("bend").unwrap().abs() < 1e-12,
                    "{name}/{label} bend must be ~0 like python's {wb:e}"
                );
            }

            // The itemisation must reproduce the total exactly, which is the
            // invariant the Python dumper asserts as `itemisation_residual == 0`.
            let sum: f64 = out.terms.as_ref().unwrap().iter().map(|(_, e)| e).sum();
            assert!(
                (sum - out.energy).abs() <= f64::EPSILON * out.energy.abs().max(1.0) * 4.0,
                "{name}/{label} itemisation residual {}",
                sum - out.energy
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 18, "six fixtures x three geometries");
}

#[test]
fn subset_gradient_matches_python_componentwise() {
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
        let Some(r) = load(name) else { return };
        let mut m = subset_model(&r);
        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, false, false);
            let want = f64s(g, "subset_grad");
            assert_eq!(out.grad.len(), want.len(), "{name}/{label} gradient length");

            // The norms first, since the brief asks for agreement on the norm.
            let wi = g["subset_grad_inf"].as_f64().unwrap();
            let wl = g["subset_grad_l2"].as_f64().unwrap();
            assert!(
                rel(out.grad_inf(), wi) < REL_TOL,
                "{name}/{label} |g|_inf: {} vs {wi}",
                out.grad_inf()
            );
            assert!(
                rel(out.grad_l2(), wl) < REL_TOL,
                "{name}/{label} |g|_2: {} vs {wl}",
                out.grad_l2()
            );

            // Then componentwise, scaled by the gradient's own magnitude — a
            // per-component relative test is meaningless on a component that is
            // near zero while its neighbours reach 6e4.
            let scale = wi.max(1.0);
            let mut worst = (0usize, 0.0);
            for (k, (&got, &w)) in out.grad.iter().zip(want.iter()).enumerate() {
                let d = (got - w).abs() / scale;
                if d > worst.1 {
                    worst = (k, d);
                }
            }
            assert!(
                worst.1 < REL_TOL,
                "{name}/{label} worst scaled gradient component diff {:.3e} at flat index {} \
                 (nucleotide {}, axis {})",
                worst.1,
                worst.0,
                worst.0 / 3,
                worst.0 % 3
            );
        }
    }
}

#[test]
fn subset_per_vertex_split_matches_python_and_sums_to_the_total() {
    // The per_vertex split feeds strain-density colouring in the GUI, so a wrong
    // split is a visibly wrong picture rather than a wrong number.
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
        let Some(r) = load(name) else { return };
        let mut m = subset_model(&r);
        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, true, false);
            let ev = out.per_vertex.as_ref().unwrap();
            let want = f64s(g, "subset_per_vertex");
            assert_eq!(ev.len(), want.len(), "{name}/{label}");

            let scale = want.iter().fold(0.0_f64, |m, x| m.max(x.abs())).max(1e-30);
            for (i, (&got, &w)) in ev.iter().zip(want.iter()).enumerate() {
                assert!(
                    (got - w).abs() / scale < REL_TOL,
                    "{name}/{label} per_vertex[{i}]: {got} vs {w}"
                );
            }
            // On the SUBSET model every term (stretch, bend) does split per
            // vertex, so the split IS a partition here and must sum to the total.
            // That stops holding once the object terms attach — see the struct
            // docs on `EnergyGradient::per_vertex`.
            let sum: f64 = ev.iter().sum();
            assert!(
                rel(sum, out.energy) < 1e-12,
                "{name}/{label} per_vertex sums to {sum}, energy is {}",
                out.energy
            );
        }
    }
}

#[test]
fn subset_gradient_passes_its_own_finite_difference_check() {
    // Independent of the reference: the analytic gradient must agree with a
    // central difference of the Rust energy. Catches a case where BOTH the Rust
    // energy and gradient are wrong in the same way and so agree with each other
    // — which the reference comparison above would catch, but only if the
    // reference is present.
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
        let Some(r) = load(name) else { return };
        let mut m = subset_model(&r);
        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let p = gradient_probe(&mut m, &pos, 60, 1e-6);
            assert!(
                p.max_scaled_err < 1e-8,
                "{name}/{label}: stretch+bend must be exact to 1e-8, got {:.3e} \
                 (worst component {:?}: numeric {} vs analytic {})",
                p.max_scaled_err,
                p.worst_component,
                p.worst_numeric,
                p.worst_analytic
            );
        }
    }
}

#[test]
fn stretch_energy_splits_by_edge_class_as_python_reports_it() {
    // `stretch_by_edge_class` is how the Python side localises an anomalous built
    // energy to a population of edges. The classes come from another track's
    // parser, so what is checked here is the ARITHMETIC: the per-class energies
    // must sum to the total stretch, at every geometry.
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
        let Some(r) = load(name) else { return };
        let mut m = subset_model(&r);
        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, false, true);
            let by_class = g["stretch_by_edge_class"].as_object().unwrap();
            let sum: f64 = by_class
                .values()
                .map(|v| v["energy"].as_f64().unwrap())
                .sum();
            let n: usize = by_class
                .values()
                .map(|v| usize::try_from(v["n_edges"].as_i64().unwrap()).unwrap())
                .sum();
            assert_eq!(n, m.stretch.len(), "{name}: every edge must be in a class");
            assert!(
                rel(out.term("stretch").unwrap(), sum) < 1e-12,
                "{name}/{label}: class sum {sum} vs stretch {}",
                out.term("stretch").unwrap()
            );
        }
    }
}

// ── the optimiser assertion ─────────────────────────────────────────────────

#[test]
fn the_optimiser_reaches_pythons_subset_minimum() {
    // The optimiser reference is taken on the SUBSET model, so a disagreement here
    // is the minimiser's and not a term's — which the full-model fold cannot
    // distinguish.
    //
    // The tolerance is NOT 1e-9. L-BFGS-B's iterate sequence depends on the
    // search direction, and this port computes it by the two-loop recursion while
    // scipy's Fortran computes it via `cauchy` + `subsm`. Those are an algebraic
    // identity on an unbounded problem but not bit-identical, so the two walks
    // diverge and land at different points of the same basin. What must agree is
    // the ENERGY REACHED, to the accuracy the basin's flatness allows; the
    // iteration count need not, and the measured spread is recorded in
    // PORT_LOG.md.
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
        let Some(r) = load(name) else { return };
        if r["subset_relax"].is_null() {
            continue;
        }
        let rr = &r["subset_relax"];
        let mut m = subset_model(&r);
        let o = &rr["options"];
        let opt = Options {
            gtol: o["gtol"].as_f64().unwrap(),
            ftol: o["ftol"].as_f64().unwrap(),
            maxcor: usize::try_from(o["maxcor"].as_i64().unwrap()).unwrap(),
            maxiter: usize::try_from(o["maxiter"].as_i64().unwrap()).unwrap(),
            maxfun: usize::try_from(o["maxfun"].as_i64().unwrap()).unwrap(),
            maxls: 20,
            ..Options::default()
        };
        let pos0 = m.pos0.clone();
        let got = rnatwine_core::solve::elastic::relax(&mut m, Some(&pos0), &[], None, &opt, false)
            .expect("relax");

        let e0_want = rr["energy0"].as_f64().unwrap();
        assert!(
            rel(got.energy0, e0_want) < REL_TOL,
            "{name}: starting energy {} vs {e0_want} — this one IS a 1e-9 test, \
             it is the energy function and not the optimiser",
            got.energy0
        );

        let e_want = rr["energy"].as_f64().unwrap();
        let d = rel(got.energy, e_want);
        assert!(
            d < 1e-4,
            "{name}: converged energy {} vs python {e_want}, rel {d:.3e} \
             (rust {} iters / {} f-evals, {:?}; python {} iters, {:?})",
            got.energy,
            got.n_iter,
            got.n_fev,
            got.message,
            rr["n_iter"],
            rr["message"].as_str().unwrap()
        );
        // It must have gone DOWNHILL and driven the force down, whatever path it
        // took. A solve that "converges" without reducing the gradient is the
        // failure the three-way termination label exists to expose.
        assert!(got.energy <= got.energy0, "{name}: energy rose");
        assert!(
            got.grad_ratio() < 1e-3,
            "{name}: gradient ratio {:.3e} — the solve barely moved the force",
            got.grad_ratio()
        );
    }
}

#[test]
fn termination_labels_use_the_three_outcome_contract() {
    use rnatwine_core::model::Termination;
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
        let Some(r) = load(name) else { return };
        if r["subset_relax"].is_null() {
            continue;
        }
        let mut m = subset_model(&r);
        let pos0 = m.pos0.clone();
        let got = rnatwine_core::solve::elastic::relax(
            &mut m,
            Some(&pos0),
            &[],
            None,
            &Options::default(),
            false,
        )
        .expect("relax");
        // "Capped" is not "converged": if the label is IterationCap the message
        // must say so, and vice versa. This is the invariant the Python docs
        // insist on and the one a port is most likely to blur.
        let msg = got.message.to_uppercase();
        let looks_capped = msg.contains("ITERATION") && msg.contains("LIMIT");
        assert_eq!(
            got.termination == Termination::IterationCap,
            looks_capped,
            "{name}: label {:?} against message {:?}",
            got.termination,
            got.message
        );
        assert!(
            matches!(
                got.termination,
                Termination::Converged | Termination::IterationCap | Termination::Abnormal
            ),
            "{name}"
        );
    }
}

// ── the synthetic cases, which the fixtures do not cover ────────────────────

#[test]
fn the_force_capped_stretch_branch_matches_python() {
    // Zero coverage in the reference set — the adopted path produces no `max_dev`
    // array on any fixture — so these are synthetic cases dumped from Python
    // specifically for this branch, including the `np.inf` mixed-cap case whose
    // naive `np.where` implementation returns NaN.
    let Some(r) = load("origami_base") else {
        return;
    };
    let cap = &r["capped"];
    let pos0 = Positions::from_flat(
        cap["pos0"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_f64().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect(),
    )
    .unwrap();
    let pos = Positions::from_flat(
        cap["pos"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_f64().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect(),
    )
    .unwrap();
    let edges: Vec<(usize, usize)> = cap["edges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            let a = e.as_array().unwrap();
            (
                usize::try_from(a[0].as_i64().unwrap()).unwrap(),
                usize::try_from(a[1].as_i64().unwrap()).unwrap(),
            )
        })
        .collect();
    let k: Vec<f64> = cap["k_edge"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    let rest: Vec<f64> = cap["rest_len"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();

    let mut n_cases = 0;
    for (case_name, case) in cap["cases"].as_object().unwrap() {
        let mut m = ElasticModel::new(
            pos0.clone(),
            edges.clone(),
            &k,
            Some(rest.clone()),
            Vec::new(),
            &[],
            None,
        )
        .unwrap();
        m.max_dev = match &case["cap"] {
            Value::Null => MaxDev::None,
            Value::Number(v) => MaxDev::Uniform(v.as_f64().unwrap()),
            Value::Array(a) => {
                // Python's `inf` serialises as the string "inf" through the
                // dumper's `_jsonable`, which is exactly the uncapped entry.
                let caps: Vec<f64> = a
                    .iter()
                    .map(|x| match x {
                        Value::String(s) if s == "inf" => f64::INFINITY,
                        _ => x.as_f64().expect("cap is a number or \"inf\""),
                    })
                    .collect();
                MaxDev::from_maybe_infinite(&caps)
            }
            other => panic!("unexpected cap encoding {other:?}"),
        };

        let out = m.energy_gradient_full(&pos, true, false);
        assert!(
            case["finite"].as_bool().unwrap(),
            "{case_name}: the Python reference itself is non-finite; regenerate"
        );
        assert!(
            out.energy.is_finite() && out.grad.iter().all(|v| v.is_finite()),
            "{case_name}: NaN or inf leaked out. This is the `np.where` hazard the \
             MaxDev enum exists to prevent — an uncapped edge must not enter the \
             linear branch's arithmetic at all"
        );

        let want_e = case["energy"].as_f64().unwrap();
        assert!(
            rel(out.energy, want_e) < 1e-12,
            "{case_name} energy: {} vs {want_e}",
            out.energy
        );
        let want_g: Vec<f64> = case["grad"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_f64().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect();
        for (i, (&got, &w)) in out.grad.iter().zip(want_g.iter()).enumerate() {
            assert!(
                (got - w).abs() <= 1e-12 * w.abs().max(1.0),
                "{case_name} grad[{i}]: {got} vs {w}"
            );
        }
        let want_ev: Vec<f64> = case["per_vertex"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        for (i, (&got, &w)) in out
            .per_vertex
            .as_ref()
            .unwrap()
            .iter()
            .zip(want_ev.iter())
            .enumerate()
        {
            assert!(
                (got - w).abs() <= 1e-12 * w.abs().max(1.0),
                "{case_name} per_vertex[{i}]: {got} vs {w}"
            );
        }
        n_cases += 1;
    }
    assert_eq!(n_cases, 4, "uncapped, scalar, mixed-inf and at-the-knee");
}

#[test]
fn connected_component_labels_match_scipys_numbering() {
    // `solve/junction.py`'s call site is measured at 0 calls on the adopted path,
    // so there is no design-level reference. What matters is the LABEL NUMBERING,
    // because downstream code indexes by label.
    let Some(r) = load("origami_base") else {
        return;
    };
    let mut n_graphs = 0;
    for (gname, g) in r["components"].as_object().unwrap() {
        let n = usize::try_from(g["n"].as_i64().unwrap()).unwrap();
        let edges: Vec<(usize, usize)> = g["edges"]
            .as_array()
            .unwrap()
            .iter()
            .map(|e| {
                let a = e.as_array().unwrap();
                (
                    usize::try_from(a[0].as_i64().unwrap()).unwrap(),
                    usize::try_from(a[1].as_i64().unwrap()).unwrap(),
                )
            })
            .collect();
        let (n_comp, labels) = connected_components(n, &edges);
        let want_n = usize::try_from(g["n_components"].as_i64().unwrap()).unwrap();
        let want_l: Vec<usize> = g["labels"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| usize::try_from(x.as_i64().unwrap()).unwrap())
            .collect();
        assert_eq!(n_comp, want_n, "{gname}: component count");
        assert_eq!(
            labels, want_l,
            "{gname}: SciPy numbers components by minimum vertex"
        );
        n_graphs += 1;
    }
    assert!(n_graphs >= 5, "only {n_graphs} graphs in the reference");
}

#[test]
fn the_contact_term_reproduces_pythons_designed_contact_sets() {
    // `ContactTerm` is NOT in the adopted solved energy, and cannot be attached to
    // an `ElasticModel` — that is enforced at the type level, not here. What this
    // test checks is that the port is nonetheless FAITHFUL, so a future
    // bendable-route port starts from a correct term.
    let Some(r) = load("origami_base") else {
        return;
    };
    let m = subset_model(&r);
    let pos = Positions::from_flat(f64s(&r, "pos_built")).unwrap();

    let want_n = usize::try_from(r["contact"]["designed_contacts_n"].as_i64().unwrap()).unwrap();
    let got =
        contact::designed_contacts(&pos, contact::DESIGNED_TOL_NM, contact::DESIGNED_FLOOR_NM);
    assert_eq!(got.len(), want_n, "designed-contact count");

    let want_pairs = usizes(&r, "contact_designed_pairs");
    for c in want_pairs.chunks_exact(2) {
        assert!(
            got.contains(&(c[0], c[1])),
            "missing designed pair {:?}",
            (c[0], c[1])
        );
    }

    // Onsets: each designed pair keeps its own built separation.
    //
    // Compared as a MAPPING, not positionally. `cKDTree.query_pairs` returns its
    // tree's traversal order — measured on this fixture as `(24,25), (21,22),
    // (25,26), ...` — while the grid in `solve::neighbor` returns sorted pairs.
    // The two are set-equal (asserted below), so a positional comparison would
    // fail on an ordering difference that carries no physics. The order's only
    // reach is the last bits of a sum over pairs, which `solve::neighbor`'s docs
    // record as measured-nil on this path.
    let want_onset = f64s(&r, "contact_onset");
    let want_onset_pairs = usizes(&r, "contact_onset_pairs");
    let want: std::collections::BTreeMap<(usize, usize), f64> = want_onset_pairs
        .chunks_exact(2)
        .zip(want_onset.iter())
        .map(|(c, &o)| ((c[0], c[1]), o))
        .collect();
    let onsets =
        contact::designed_onsets(&pos, contact::DESIGNED_TOL_NM, contact::DESIGNED_FLOOR_NM);
    let got: std::collections::BTreeMap<(usize, usize), f64> = onsets.iter().copied().collect();
    assert_eq!(got.len(), want.len(), "onset count");
    assert_eq!(
        got.keys().collect::<Vec<_>>(),
        want.keys().collect::<Vec<_>>(),
        "the onset PAIR SETS must be identical; only their order may differ"
    );
    for (pair, o) in &got {
        let w = want[pair];
        assert!((o - w).abs() < 1e-12, "onset{pair:?}: {o} vs {w}");
    }

    // Energy and gradient in both modes.
    for mode_name in ["quadratic", "softcore"] {
        let mode = if mode_name == "quadratic" {
            contact::Mode::Quadratic
        } else {
            contact::Mode::Softcore
        };
        let mut t = contact::ContactTerm::for_model(&m, &pos, mode, contact::DesignedMode::Exclude);
        let ref_m = &r["contact"][mode_name];
        assert_eq!(
            t.exclude.len(),
            usize::try_from(ref_m["n_exclude"].as_i64().unwrap()).unwrap(),
            "{mode_name}: exclusion-set size"
        );
        let n_pairs = t.pairs(&pos).len();
        assert_eq!(
            n_pairs,
            usize::try_from(ref_m["n_pairs"].as_i64().unwrap()).unwrap(),
            "{mode_name}: Verlet pair count"
        );
        let (e, g) = t.energy_gradient(&pos);
        let want_e = ref_m["energy"].as_f64().unwrap();
        assert!(rel(e, want_e) < 1e-9, "{mode_name} energy: {e} vs {want_e}");
        let want_g = f64s(&r, &format!("contact_{mode_name}_grad"));
        let scale = inf_norm(&want_g).max(1.0);
        for (i, (&got, &w)) in g.iter().zip(want_g.iter()).enumerate() {
            assert!(
                (got - w).abs() / scale < 1e-9,
                "{mode_name} grad[{i}]: {got} vs {w}"
            );
        }
        assert!(
            t.verify_cache(&pos, 1e-10),
            "{mode_name}: the Verlet cache changed the answer"
        );
    }
}

#[test]
fn the_verlet_list_rebuilds_where_python_rebuilds() {
    let Some(r) = load("origami_base") else {
        return;
    };
    let m = subset_model(&r);
    let pos = Positions::from_flat(f64s(&r, "pos_built")).unwrap();
    let v = &r["contact"]["verlet"];

    let mut t = contact::ContactTerm::for_model(
        &m,
        &pos,
        contact::Mode::Quadratic,
        contact::DesignedMode::Exclude,
    );
    t.energy_gradient(&pos);
    assert_eq!(
        t.n_rebuild(),
        usize::try_from(v["rebuilds_after_build"].as_i64().unwrap()).unwrap(),
        "first evaluation builds the list once"
    );

    // Python's probe moves every coordinate by +0.01 (|d| = 0.017 < skin/2 = 0.15)
    // and then by +1.0.
    let mut small = pos.clone();
    for i in 0..small.len() {
        let p = small.row(i);
        small.set_row(i, [p[0] + 0.01, p[1] + 0.01, p[2] + 0.01]);
    }
    t.energy_gradient(&small);
    assert_eq!(
        t.n_rebuild(),
        usize::try_from(v["rebuilds_after_small_move"].as_i64().unwrap()).unwrap(),
        "a sub-skin/2 move must REUSE the list, which is the whole optimisation"
    );

    let mut big = pos.clone();
    for i in 0..big.len() {
        let p = big.row(i);
        big.set_row(i, [p[0] + 1.0, p[1] + 1.0, p[2] + 1.0]);
    }
    t.energy_gradient(&big);
    assert_eq!(
        t.n_rebuild(),
        usize::try_from(v["rebuilds_after_large_move"].as_i64().unwrap()).unwrap(),
        "and a large move must rebuild it"
    );
}

#[test]
fn the_lbfgsb_driver_agrees_with_scipy_on_the_probe_set() {
    // Nine synthetic objectives run through scipy's L-BFGS-B at the adopted
    // options, dumped by porting/dump_elastic_core.py. Asserts the ENERGY reached
    // and the EXIT CLASS, not the iterate path — see the module docs on why the
    // direction computation is an algebraic identity rather than bit-identical.
    let dir = refs_dir();
    let p = dir.join("lbfgs_probes.json");
    if !p.exists() {
        eprintln!("SKIP: {} is absent", p.display());
        return;
    }
    let probes: Value = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();

    // Objectives, keyed as the dumper names them.
    #[allow(clippy::type_complexity)]
    let objectives: Vec<(&str, Box<dyn Fn(&[f64], &mut [f64]) -> f64>)> = vec![
        (
            "quad",
            Box::new(|x: &[f64], g: &mut [f64]| {
                let mut e = 0.0;
                for i in 0..x.len() {
                    #[allow(clippy::cast_precision_loss)]
                    let (t, k) = (i as f64, 1.0 + i as f64);
                    let d = x[i] - t;
                    e += k * d * d;
                    g[i] = 2.0 * k * d;
                }
                e
            }),
        ),
        (
            "rosen",
            Box::new(|x: &[f64], g: &mut [f64]| {
                g.iter_mut().for_each(|v| *v = 0.0);
                let mut e = 0.0;
                for i in 0..x.len() - 1 {
                    let a = x[i + 1] - x[i] * x[i];
                    let b = 1.0 - x[i];
                    e += 100.0 * a * a + b * b;
                    g[i] += -400.0 * x[i] * a - 2.0 * b;
                    g[i + 1] += 200.0 * a;
                }
                e
            }),
        ),
        (
            "quartic",
            Box::new(|x: &[f64], g: &mut [f64]| {
                g[0] = 2.0 * (x[0] - 3.0);
                g[1] = 28.0 * (x[1] + 2.0).powi(3);
                (x[0] - 3.0).powi(2) + 7.0 * (x[1] + 2.0).powi(4)
            }),
        ),
        (
            "linear",
            Box::new(|x: &[f64], g: &mut [f64]| {
                g.iter_mut().for_each(|v| *v = 1e-8);
                1.0 + 1e-8 * x.iter().sum::<f64>()
            }),
        ),
        (
            "uphill",
            Box::new(|x: &[f64], g: &mut [f64]| {
                g[0] = -1.0;
                x[0].abs() * 1e3 + 1.0
            }),
        ),
    ];

    let mut n_checked = 0;
    for (case, rec) in probes.as_object().unwrap() {
        let family = case
            .split(['_', '0', '1', '2', '3', '4', '5', '6', '7', '8', '9'])
            .next()
            .unwrap();
        let Some((_, f)) = objectives.iter().find(|(n, _)| *n == family) else {
            continue;
        };
        let o = &rec["options"];
        let opt = Options {
            gtol: o["gtol"].as_f64().unwrap(),
            ftol: o["ftol"].as_f64().unwrap(),
            maxcor: usize::try_from(o["maxcor"].as_i64().unwrap()).unwrap(),
            maxiter: usize::try_from(o["maxiter"].as_i64().unwrap()).unwrap(),
            maxfun: usize::try_from(o["maxfun"].as_i64().unwrap()).unwrap(),
            maxls: 20,
            ..Options::default()
        };
        let x0: Vec<f64> = rec["x0"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let got = lbfgs::minimize(|x: &[f64], g: &mut [f64]| f(x, g), &x0, &opt);

        let want_f = rec["fun"].as_f64().unwrap();
        let want_msg = rec["message"].as_str().unwrap();

        // The exit CLASS must agree: a converged run must not become a cap, and a
        // cap must not become a convergence. `analysis/report.py::termination`
        // reads exactly this distinction.
        let scipy_capped = want_msg.to_uppercase().contains("ITERATION")
            && want_msg.to_uppercase().contains("LIMIT");
        let rust_capped = got.exit == lbfgs::Exit::IterationLimit;
        assert_eq!(
            rust_capped,
            scipy_capped,
            "{case}: rust {:?} ({}) against scipy {want_msg:?}",
            got.exit,
            got.exit.message()
        );
        assert_eq!(
            got.exit.success(),
            rec["success"].as_bool().unwrap(),
            "{case}: success flag; rust {:?}, scipy {want_msg:?}",
            got.exit
        );

        // The objective value reached. On a capped run the two walks are at
        // different points by construction, so only agreement in ORDER OF
        // MAGNITUDE is meaningful there; on a converged run they must agree to the
        // basin's flatness.
        if got.exit.success() && want_f.abs() > 1e-12 {
            let d = rel(got.fun, want_f);
            assert!(
                d < 1e-3,
                "{case}: f {} vs scipy {want_f}, rel {d:.3e}",
                got.fun
            );
        } else if got.exit.success() {
            assert!(
                got.fun.abs() < 1e-9,
                "{case}: f {} vs scipy {want_f}",
                got.fun
            );
        }
        n_checked += 1;
    }
    assert!(
        n_checked >= 8,
        "only {n_checked} probe cases matched an objective"
    );
}

// ── Phase 2: the full model, once the other tracks land ─────────────────────

/// The workspace root: `rnatwine-core` -> `rnatwine-rs` -> `RNAmodeling`.
///
/// These tests read the ORIGINAL PyfuRNAce exports, not the dumps, because that
/// is what `build_case` takes and building the case from its real inputs is half
/// of what is being asserted. The dumps supply the expected values.
/// `(dat, forces, txt, reference)` for one fixture, from `RNATWINE_DESIGNS`.
///
/// The reference pairing comes from the registry's `[references]` table rather
/// than from a match arm here: which sibling supplies a design's undeformed
/// template is a property of the design set, and a design may legitimately name
/// ITSELF (harmless, since the self-sourcing branch wins before the reference
/// branch is reached).
///
/// Panics when the design is missing while a registry IS configured — a
/// partially available registry must not read green. `None` only when nothing
/// is configured at all.
fn design_paths(name: &str) -> Option<(PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>)> {
    common::require_design(name).map(|d| (d.dat, d.forces, d.txt, d.reference))
}

/// The FULL adopted model for one fixture, built the way the pipeline builds it.
///
/// `build_case` from the real export, then `build_solve_model` with
/// [`Flags::adopted`] — `Default` alone would be the two signature defaults
/// without `configs/adopted.toml`, which is a different model (five flags differ,
/// two of them materially: `kl_release_flank` and `k_diagonal_bend`).
///
/// Returns the case AND the assembly record, since the counters live on the
/// latter and the fold test needs `pairs`, `segments` and `kissing_loops` from
/// the former.
fn full_case_and_state(name: &str) -> Option<(RelaxationCase, AssemblyState)> {
    let (dat, forces, txt, refs) = design_paths(name)?;
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = refs {
        opts = opts.with_reference(rd, rt);
    }
    let mut case = build_case(&dat, &forces, &txt, &opts)
        .unwrap_or_else(|e| panic!("{name}: build_case failed: {e}"));
    let mut st = AssemblyState::default();
    pipeline::build_solve_model(&mut case, &Flags::adopted(), &mut st)
        .unwrap_or_else(|e| panic!("{name}: build_solve_model failed: {e}"));
    Some((case, st))
}

/// The case alone.
fn full_case(name: &str) -> Option<RelaxationCase> {
    full_case_and_state(name).map(|(c, _)| c)
}

/// The model alone, for the tests that only evaluate energy and gradient.
fn full_model(name: &str) -> Option<ElasticModel> {
    full_case(name).map(|c| c.model)
}

/// The `porting/reference/<name>.json` dump — the case-level record, which is a
/// different file from `tests/refs/elastic/<name>.json` and carries the
/// per-term construction counters.
fn case_ref(name: &str) -> Option<Value> {
    // Moved out of the deleted `fixtures/` tree in Phase 11 — same place the
    // rest of this crate's dumps live.
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("case")
        .join(format!("{name}.json"));
    let txt = std::fs::read_to_string(&p).ok()?;
    Some(serde_json::from_str(&txt).expect("reference is valid JSON"))
}

/// Construction parity: every counter `build_solve_model` records, against the
/// Python dump.
///
/// This is a stronger assertion than the energy test and catches a different
/// class of error. A term can price the right total from the wrong records, and
/// two of the three defects found while writing this module were invisible in the
/// energy and visible here: bulge rungs built at the scaled stiffness (so the
/// truss selector missed them), and seam braces installed after the rescales
/// instead of before (so they stayed 30x too stiff).
#[test]
fn model_assembly_reproduces_pythons_term_counters_on_every_fixture() {
    let mut checked = 0;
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
        let Some(v) = case_ref(name) else { return };
        let Some((case, a)) = full_case_and_state(name) else {
            return;
        };
        let tc = &v["model"]["term_counters"];
        let a = &a;
        let pairs: [(&str, usize); 17] = [
            ("_n_seam", a.n_seam),
            ("_n_bulge", a.n_bulge),
            ("_n_bulge_rest", a.n_bulge_rest),
            ("_n_crossover_rest", a.n_crossover_rest),
            ("_n_kl_stem", a.n_kl_stem),
            ("_n_kl_fixture", a.n_kl_fixture),
            ("_n_kl_flank_released", a.n_kl_flank_released),
            ("_n_kl_half", a.n_kl_half),
            ("_n_kl_half_flank_released", a.n_kl_half_flank_released),
            ("_n_k_diag_bend", a.n_k_diag_bend),
            ("_n_k_stack", a.n_k_stack),
            ("_n_klreg", a.n_klreg),
            ("_n_klpose", a.n_klpose),
            ("_n_bend_balance", a.n_bend_balance),
            ("_n_curl", a.n_curl),
            ("_n_propeller", a.n_propeller),
            ("_n_twist", a.n_twist),
        ];
        for (k, got) in pairs {
            let want = tc[k]
                .as_i64()
                .unwrap_or_else(|| panic!("{name}: dump has no {k}"));
            assert_eq!(want, got as i64, "{name}/{k}: rust {got} vs python {want}");
        }
        // The edge count is the summary the counters have to add up to, and the
        // capsule pair count is the one number the coaxial-chain enumeration
        // decides.
        assert_eq!(
            v["model"]["n_edges"].as_i64().unwrap(),
            case.model.stretch.len() as i64,
            "{name}: total edge count"
        );
        assert_eq!(
            v["terms"]["capsule"]["n_pairs"].as_i64().unwrap(),
            a.n_capsule_pairs as i64,
            "{name}: capsule pairs after same-chain exclusion"
        );
        checked += 1;
    }
    assert_eq!(checked, 6);
}

/// `build_case`'s own outputs: the template source string, the open-loop set and
/// the stack decomposition.
#[test]
fn build_case_reproduces_pythons_case_level_record() {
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
        let Some(v) = case_ref(name) else { return };
        let Some(case) = full_case(name) else { return };
        let m = &v["model"];
        assert_eq!(
            m["n_nt"].as_i64().unwrap(),
            case.n_nt() as i64,
            "{name}: n_nt"
        );
        assert_eq!(
            m["segments"].as_array().unwrap().len(),
            case.segments.len(),
            "{name}: segment count"
        );
        assert_eq!(
            m["kissing_loops"].as_array().unwrap().len(),
            case.kissing_loops.len(),
            "{name}: KL count"
        );
        // The open-loop SET, by key. Openness is decided by geometry on the worst
        // rung; the nanopore's `dE` annotation disagrees with it on 7 of 21 loops,
        // so this is the assertion that the right predicate is in use.
        let want_open: Vec<&str> = m["open_loops"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_str().unwrap())
            .collect();
        let got_open: Vec<&str> = case.open_loops.iter().map(|k| k.key.as_str()).collect();
        assert_eq!(want_open, got_open, "{name}: open-loop set");
        // The template source string, verbatim — it names WHICH loop the register
        // and pose terms are calibrated against.
        assert_eq!(
            m["template_source"].as_str().unwrap(),
            case.template_source.as_ref().unwrap().describe(),
            "{name}: template source"
        );
    }
}

/// An OPEN kissing loop's base pairs must not appear in any segment.
///
/// If they do, both halves fuse into one rigid body and their separation is
/// frozen for the whole solve — and neither `converged` nor `abnormal` detects
/// that. Asserted structurally rather than through an energy, because a frozen
/// degree of freedom is invisible in the energy of the geometry it freezes.
#[test]
fn an_open_kissing_loops_pairs_are_excluded_from_every_segment() {
    for name in ["origami_plus2", "5HTA", "6HBC_prog", "Nanopore_8H_bKL"] {
        let Some(case) = full_case(name) else { return };
        assert!(
            !case.open_loops.is_empty(),
            "{name} is meant to have open loops"
        );
        let in_seg: std::collections::HashSet<(usize, usize)> = case
            .segments
            .iter()
            .flatten()
            .map(|&(a, b)| (a.min(b), a.max(b)))
            .collect();
        for kl in &case.open_loops {
            for &(a, b) in &kl.pairs {
                assert!(
                    !in_seg.contains(&(a.min(b), a.max(b))),
                    "{name}: open KL {} pair ({a}, {b}) landed in a segment",
                    kl.key
                );
            }
        }
    }
}

/// Re-running the assembly on a case that already has it must change nothing.
///
/// Several blocks APPEND edges, and callers legitimately build, inspect and
/// rebuild. Python guards each with an attribute on the model; measured there, an
/// unguarded second call took `origami_plus2` from 448 to 453 edges.
#[test]
fn the_model_assembly_is_idempotent() {
    let name = "3HT";
    let Some(mut case) = full_case(name) else {
        return;
    };
    let before_edges = case.model.stretch.len();
    let before_k: Vec<f64> = case.model.stretch.k_edge.clone();
    let before_rest: Vec<f64> = case.model.stretch.rest_len.clone();
    let before_energy = {
        let p = case.pos_built.clone();
        case.model.energy_gradient(&p).0
    };

    // Same record back in, as a caller resuming its own assembly would.
    let Some((_, st0)) = full_case_and_state(name) else {
        return;
    };
    let mut st = st0;
    pipeline::build_solve_model(&mut case, &Flags::adopted(), &mut st).expect("second assembly");

    assert_eq!(case.model.stretch.len(), before_edges, "edge count changed");
    assert_eq!(case.model.stretch.k_edge, before_k, "stiffnesses changed");
    assert_eq!(
        case.model.stretch.rest_len, before_rest,
        "rest lengths changed"
    );
    let after_energy = {
        let p = case.pos_built.clone();
        case.model.energy_gradient(&p).0
    };
    assert_eq!(before_energy, after_energy, "built energy changed");
}

/// The adopted flag set is `Default` PLUS `configs/adopted.toml`, and the
/// difference is not cosmetic.
///
/// Measured while writing this module: assembling with `Flags::default()` gives
/// `_n_kl_fixture` 60 against Python's 52 on `origami_base` (the config turns
/// `kl_release_flank` on) and `_n_k_diag_bend` 0 against 72 (the config supplies
/// `k_diagonal_bend`). Both are silent in a build that only checks it compiles.
#[test]
fn the_adopted_flags_differ_from_the_bare_signature_defaults() {
    let d = Flags::default();
    let a = Flags::adopted();
    assert!(!d.kl_release_flank && a.kl_release_flank);
    assert_eq!(d.k_diagonal_bend, None);
    assert_eq!(a.k_diagonal_bend, Some(459.5));
    // And the three the config pins at values that currently equal the code
    // defaults — a guard against either codebase drifting.
    assert_eq!(a.curl_scale, 0.5);
    assert_eq!(a.propeller_scale, 0.25);
    assert_eq!(a.kl_bend_balance_k, 8.0e4);
}

/// The shipped `configs/adopted.toml` must parse, and must give exactly
/// [`Flags::adopted`].
///
/// `Flags::adopted()` is a hand-written copy of that file's `[flags]` block, for
/// tests that must not depend on a path outside the crate. This is the test that
/// keeps the copy honest.
#[test]
fn the_shipped_adopted_toml_parses_to_the_adopted_flags() {
    // `configs/` at the repository root — moved there in Phase 11 out of the
    // deleted `fixtures/` tree. Parameter files ship; design data does not.
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("workspace parent")
        .join("configs")
        .join("adopted.toml");
    if !p.exists() {
        eprintln!("SKIP: {} is missing", p.display());
        return;
    }
    let c = rnatwine_core::config::Config::load(&p)
        .unwrap_or_else(|e| panic!("adopted.toml does not parse: {e}"));
    assert_eq!(
        c.flags,
        Flags::adopted(),
        "adopted.toml has drifted from Flags::adopted()"
    );
}

#[test]
fn full_model_energy_matches_python_at_all_three_geometries() {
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
        let Some(r) = load(name) else { return };
        let Some(mut m) = full_model(name) else {
            return;
        };
        let want_terms: Vec<String> = r["terms_present"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_str().unwrap().to_string())
            .collect();
        let got_terms = m.terms.attached_names();
        for t in &want_terms {
            assert!(
                got_terms.contains(&t.as_str()),
                "{name}: term {t} is in the reference's terms_present but not attached"
            );
        }

        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, false, true);
            let want = g["full_energy"].as_f64().unwrap();
            assert!(
                rel(out.energy, want) < REL_TOL,
                "{name}/{label}: {} vs {want}",
                out.energy
            );
            // Per term, which is the real test — a term pricing the right physics
            // on the wrong records can still match a total.
            for (term, wv) in g["full_per_term"].as_object().unwrap() {
                let w = wv.as_f64().unwrap();
                let Some(got) = out.term(term.as_str()) else {
                    panic!("{name}/{label}: reference itemises {term}, the port does not");
                };
                if w.abs() > 1e-12 {
                    assert!(rel(got, w) < REL_TOL, "{name}/{label}/{term}: {got} vs {w}");
                } else {
                    assert!(got.abs() < 1e-10, "{name}/{label}/{term}: {got} vs ~0");
                }
            }
        }
    }
}

#[test]
fn full_model_gradient_matches_python_within_curls_frozen_axis_residual() {
    use rnatwine_core::solve::gradcheck::Tolerance;
    let tol = Tolerance::default();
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
        let Some(r) = load(name) else { return };
        let Some(mut m) = full_model(name) else {
            return;
        };
        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, false, false);
            let want = f64s(g, "full_grad");
            let scale = inf_norm(&want).max(1.0);
            let worst = out
                .grad
                .iter()
                .zip(want.iter())
                .map(|(&a, &b)| (a - b).abs() / scale)
                .fold(0.0_f64, f64::max);
            // Against PYTHON's gradient the agreement should be tight even for
            // curl, because both sides compute the same frozen-axis finite
            // difference at the same h — the residual is against a TRUE gradient,
            // not against each other.
            assert!(
                worst < REL_TOL,
                "{name}/{label}: worst scaled diff {worst:.3e}"
            );

            // And the port's own finite-difference residual must land where the
            // reference measured it: not larger (a gradient error) and not much
            // smaller (curl made analytic, which changes the descent path).
            let p = gradient_probe(&mut m, &pos, 60, 1e-6);
            if name == "origami_base" {
                tol.check_full_model(label, &p)
                    .unwrap_or_else(|e| panic!("{name}: {e}"));
            }
        }
    }
}

/// One fixture's MEASURED end-to-end outcome.
///
/// Every field is a measurement from this port, not a target. The point of
/// pinning them is that a future change which moves any of them is a change to
/// the fold, and the table says by how much and in which direction. The two
/// `label` entries that disagree with Python are DIVERGENCES, recorded here
/// rather than hidden behind a loosened assertion — see the module note below.
struct FoldExpect {
    name: &'static str,
    /// The Rust termination label. Where this differs from the reference's, the
    /// difference is the finding.
    label: &'static str,
    /// Bound on `|E_rust - E_python| / |E_python|` at the converged geometry.
    energy_rel_max: f64,
    /// Bound on `|rmsd_rust - rmsd_python|`, nm.
    rmsd_abs_max: f64,
    /// Bound on `|stacks_disturbed_rust - stacks_disturbed_python|`.
    stacks_abs_max: i64,
}

/// The measured table, produced by `cargo run --release --example fold_report`.
///
/// # Two termination-label divergences, both real
///
/// * **`origami_plus2`** — Python `abnormal` @18642 iters, Rust `converged`
///   @18986. Both land at the same minimum (energies agree to 8.9e-5 relative,
///   RMSD 1.1069 against 1.1120 nm). SciPy's line search fails at the minimum
///   with empty correction memory; this driver's satisfies `dcsrch`'s `xtol`
///   test and exits cleanly. Phase 1 measured the SUBSET model with the
///   divergence the OTHER way round (python converged, rust abnormal), so the
///   full term set has flipped it, not removed it.
/// * **`Nanopore_8H_bKL`** — Python `abnormal` @1395, Rust `converged` @1544,
///   energies 3051.79 against 3055.51 (1.2e-3 relative, Rust HIGHER — the
///   unflattering direction). Phase 1's subset had BOTH hitting the 400000
///   iteration cap; with every term attached neither comes close, so this
///   divergence has changed character entirely and the earlier capped-run caveat
///   no longer applies.
///
/// Neither is a failure to reproduce the physics: the built energies agree to
/// 1e-16, and the model itself is identical (every construction counter matches).
/// They are path properties of two different L-BFGS-B implementations walking
/// the same basin, which is exactly what the brief said to judge on energy and
/// metrics rather than coordinates.
const FOLD_EXPECT: [FoldExpect; 6] = [
    // Textbook agreement: same label, energy to 7e-10.
    FoldExpect {
        name: "origami_base",
        label: "converged",
        energy_rel_max: 5e-9,
        rmsd_abs_max: 1e-4,
        stacks_abs_max: 0,
    },
    // DIVERGENT LABEL (see above). Same basin.
    FoldExpect {
        name: "origami_plus2",
        label: "converged",
        energy_rel_max: 5e-4,
        rmsd_abs_max: 0.01,
        stacks_abs_max: 0,
    },
    FoldExpect {
        name: "3HT",
        label: "converged",
        energy_rel_max: 1e-4,
        rmsd_abs_max: 1e-3,
        stacks_abs_max: 0,
    },
    // Rust settles 0.34 LOWER (1.0e-4 relative) after 22916 iters against 10037.
    FoldExpect {
        name: "5HTA",
        label: "converged",
        energy_rel_max: 5e-4,
        rmsd_abs_max: 0.02,
        stacks_abs_max: 0,
    },
    // A DIFFERENT POINT IN THE BASIN, and the widest metric gap in the set: Rust
    // 1.40 lower in energy but 0.087 nm further from built (0.9162 against
    // 0.8289) with one fewer disturbed stack. Recorded as a finding, not smoothed
    // over — 6HBC_prog is the fixture whose clasp loop had to TRAVEL rather than
    // re-register, so its basin is the shallowest in the set.
    FoldExpect {
        name: "6HBC_prog",
        label: "converged",
        energy_rel_max: 1e-3,
        rmsd_abs_max: 0.10,
        stacks_abs_max: 1,
    },
    // DIVERGENT LABEL (see above), and Rust's energy is HIGHER by 3.72.
    FoldExpect {
        name: "Nanopore_8H_bKL",
        label: "converged",
        energy_rel_max: 2e-3,
        rmsd_abs_max: 0.01,
        stacks_abs_max: 3,
    },
];

#[test]
#[ignore = "slow: six full folds. cargo test --release -- --ignored"]
fn full_model_fold_reaches_the_reference_energy_and_metrics() {
    use rnatwine_core::analysis::report::{check, CheckOptions};

    let mut label_divergences: Vec<String> = Vec::new();
    for e in &FOLD_EXPECT {
        let name = e.name;
        let Some(v) = case_ref(name) else { return };
        let Some((mut case, mut st)) = full_case_and_state(name) else {
            return;
        };
        let out = pipeline::fold_plain(&mut case, &Flags::adopted(), &mut st).expect("fold");
        let rep = check(&case, &out.relax, None, CheckOptions::default());

        let pf = &v["fold"];
        let pm = &pf["metrics"];

        // ENERGY — the primary judgement.
        let d = rel(out.relax.energy, pf["energy"].as_f64().unwrap());
        assert!(
            d < e.energy_rel_max,
            "{name}: converged energy {} vs python {}, rel {d:.3e} exceeds {:.0e}",
            out.relax.energy,
            pf["energy"].as_f64().unwrap(),
            e.energy_rel_max
        );

        // TERMINATION — asserted against the MEASURED Rust label, so a change in
        // either implementation's exit path fails this test rather than passing
        // silently. Where it disagrees with Python, that is collected and printed.
        assert_eq!(
            out.relax.termination.as_str(),
            e.label,
            "{name}: this port's termination label changed"
        );
        let py_label = pf["termination"].as_str().unwrap();
        if py_label != e.label {
            label_divergences.push(format!(
                "{name}: rust {} @{} iters vs python {py_label} @{} iters",
                e.label,
                out.relax.n_iter,
                pf["n_iter"].as_i64().unwrap_or(-1)
            ));
        }

        // KL FORMED — exact. The two 0/N fixtures are 0/N in BOTH, and that is
        // the point: judge those on gap and twist error, not the boolean.
        assert_eq!(
            format!("{}/{}", rep.kl_formed_n(), rep.kl_total()),
            pm["kl_formed"].as_str().unwrap(),
            "{name}: KL formed"
        );

        // CLASHES — exact. A clash count is a physical-impossibility count; an
        // off-by-one here is a different structure, not a different path.
        assert_eq!(
            rep.n_clashes_045 as i64,
            pm["clashes"].as_i64().unwrap(),
            "{name}: hard clashes"
        );

        // RMSD and DISTURBED STACKS — bounded by the measured gap.
        let dr = (rep.rmsd_nm - pm["rmsd_nm"].as_f64().unwrap()).abs();
        assert!(
            dr <= e.rmsd_abs_max,
            "{name}: rmsd {} vs python {}, |diff| {dr:.6} exceeds {}",
            rep.rmsd_nm,
            pm["rmsd_nm"].as_f64().unwrap(),
            e.rmsd_abs_max
        );
        let ds = (rep.stacks_disturbed as i64 - pm["stacks_disturbed"].as_i64().unwrap()).abs();
        assert!(
            ds <= e.stacks_abs_max,
            "{name}: stacks_disturbed {} vs python {}, |diff| {ds} exceeds {}",
            rep.stacks_disturbed,
            pm["stacks_disturbed"].as_i64().unwrap(),
            e.stacks_abs_max
        );
        assert_eq!(
            rep.stacks_total as i64,
            pm["stacks_total"].as_i64().unwrap(),
            "{name}: stack count"
        );
    }

    // Not an assertion — the divergences are expected and pinned above. Printing
    // them keeps them visible in the log rather than only in a doc comment.
    assert_eq!(
        label_divergences.len(),
        2,
        "expected exactly the two recorded label divergences, got: {label_divergences:?}"
    );
    for d in &label_divergences {
        eprintln!("TERMINATION DIVERGENCE (expected, see FOLD_EXPECT): {d}");
    }
}
