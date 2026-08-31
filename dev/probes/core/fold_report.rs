//! End-to-end fold parity: run `fold(route="plain")` on every fixture and
//! tabulate the converged energy, the termination label and the four report
//! metrics against the Python golden results.
//!
//! Judge on ENERGY AND METRICS, not on coordinates. Rust's L-BFGS-B does not
//! follow SciPy's iterate path (Phase 1 measured this directly on the subset
//! model), so two runs can land in the same basin by a different route.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example fold_report
//! ```
//! The nanopore alone is ~20 minutes; pass a fixture name to run just one.

use std::path::PathBuf;

use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState};
use serde_json::Value;

const FIXTURES: [&str; 6] = [
    "origami_base",
    "origami_plus2",
    "3HT",
    "5HTA",
    "6HBC_prog",
    "Nanopore_8H_bKL",
];

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
}

fn paths(name: &str) -> (PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>) {
    let r = root();
    let small = r.join("RNAtwine").join("tests").join("data");
    let reg = r.join("Pyfurnace_revised");
    let stem = match name {
        "origami_base" | "origami_plus2" => small.join(name),
        _ => reg.join(name).join(name),
    };
    let base = small.join("origami_base");
    let three = reg.join("3HT").join("3HT");
    let refs = match name {
        "origami_base" | "origami_plus2" => {
            Some((base.with_extension("dat"), base.with_extension("txt")))
        }
        "5HTA" | "6HBC_prog" => Some((three.with_extension("dat"), three.with_extension("txt"))),
        _ => None,
    };
    (
        stem.with_extension("dat"),
        stem.with_file_name(format!("{name}_forces.txt")),
        stem.with_extension("txt"),
        refs,
    )
}

fn rel(got: f64, want: f64) -> f64 {
    if want == 0.0 {
        got.abs()
    } else {
        (got - want).abs() / want.abs()
    }
}

fn main() {
    let only: Vec<String> = std::env::args().skip(1).collect();
    let refdir = root().join("RNAtwine").join("porting").join("reference");
    let mut rows: Vec<String> = Vec::new();

    for name in FIXTURES {
        if !only.is_empty() && !only.iter().any(|x| x == name) {
            continue;
        }
        let (dat, forces, txt, refs) = paths(name);
        let mut opts = CaseOptions::new();
        if let Some((rd, rt)) = refs {
            opts = opts.with_reference(rd, rt);
        }
        let t0 = std::time::Instant::now();
        let mut case = build_case(&dat, &forces, &txt, &opts).expect("build_case");
        let mut st = AssemblyState::default();
        let built = {
            let p = case.pos_built.clone();
            pipeline::build_solve_model(&mut case, &Flags::adopted(), &mut st).expect("assembly");
            case.model.energy_gradient(&p).0
        };
        // Assembly already ran, and it is idempotent, so `fold_plain` re-entering
        // it is a no-op — which is the guard's whole purpose.
        let out = pipeline::fold_plain(&mut case, &Flags::adopted(), &mut st).expect("fold");
        let wall = t0.elapsed().as_secs_f64();
        let rep = check(&case, &out.relax, None, CheckOptions::default());

        let p = refdir.join(format!("{name}.json"));
        let v: Value =
            serde_json::from_str(&std::fs::read_to_string(&p).expect("reference")).expect("json");
        let pf = &v["fold"];
        let pm = &pf["metrics"];
        let pbuilt = v["geometries"][0]["energy"].as_f64().unwrap();

        let we = pf["energy"].as_f64().unwrap();
        let wt = pf["termination"].as_str().unwrap();
        let wkl = pm["kl_formed"].as_str().unwrap();
        let wcl = pm["clashes"].as_i64().unwrap();
        let wrmsd = pm["rmsd_nm"].as_f64().unwrap();
        let wst = pm["stacks_disturbed"].as_i64().unwrap();

        let gkl = format!("{}/{}", rep.kl_formed_n(), rep.kl_total());
        rows.push(format!(
            "{name:<18} built {:>16.6}/{:>16.6} rel {:.2e} | conv {:>14.6}/{:>14.6} rel {:.3e} \
             | term {:>13}/{:<13} | kl {:>5}/{:<5} | clash {:>3}/{:<3} | rmsd {:.6}/{:.6} \
             | stacks {:>3}/{:<3} | iters {:>7}/{:<7} | {wall:.1}s",
            built,
            pbuilt,
            rel(built, pbuilt),
            out.relax.energy,
            we,
            rel(out.relax.energy, we),
            out.relax.termination.as_str(),
            wt,
            gkl,
            wkl,
            rep.n_clashes_045,
            wcl,
            rep.rmsd_nm,
            wrmsd,
            rep.stacks_disturbed,
            wst,
            out.relax.n_iter,
            pf["n_iter"].as_i64().unwrap_or(-1),
        ));
        println!("{}", rows.last().unwrap());
    }

    println!("\n── summary (rust/python) ──");
    for r in &rows {
        println!("{r}");
    }
}