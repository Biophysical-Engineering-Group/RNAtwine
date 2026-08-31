//! The six-fixture report-metric table, Rust beside Python.
//!
//! The parity test asserts; this reports. "Passed" hides whether an RMSD agrees
//! to 1e-9 or 1e-16, and a table of both columns is what the brief asks for.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example metric_table
//! ```

use std::collections::BTreeMap;
use std::path::Path;

use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::geom::Positions;
use rnatwine_core::io::elastic_build::EdgeClass;
use rnatwine_core::io::pyfurnace_pk::KissingLoop;
use rnatwine_core::model::{RelaxationCase, Termination};
use rnatwine_core::solve::elastic::{ElasticModel, RelaxResult};
use serde_json::Value;

const FIXTURES: [&str; 6] = [
    "origami_base",
    "origami_plus2",
    "3HT",
    "5HTA",
    "6HBC_prog",
    "Nanopore_8H_bKL",
];

fn f64s(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

fn pairs_of(v: &Value) -> Vec<(usize, usize)> {
    v.as_array()
        .unwrap()
        .chunks_exact(2)
        .map(|c| {
            (
                usize::try_from(c[0].as_i64().unwrap()).unwrap(),
                usize::try_from(c[1].as_i64().unwrap()).unwrap(),
            )
        })
        .collect()
}

fn case_from(v: &Value) -> RelaxationCase {
    let pos_built = Positions::from_flat(f64s(&v["pos_built"])).unwrap();
    let edges = pairs_of(&v["edges"]);
    let edge_class: Vec<EdgeClass> = v["edge_class"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| match s.as_str().unwrap() {
            "backbone" => EdgeClass::Backbone,
            "crossov" => EdgeClass::Crossov,
            "rung" => EdgeClass::Rung,
            "diagonalT" => EdgeClass::DiagonalT,
            "diagonalB" => EdgeClass::DiagonalB,
            o => panic!("unknown edge class {o}"),
        })
        .collect();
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
    let model = ElasticModel::new(
        pos_built.clone(),
        Vec::new(),
        &[],
        Some(Vec::new()),
        Vec::new(),
        &[],
        Some(Vec::new()),
    )
    .unwrap();
    RelaxationCase {
        model,
        pos_built,
        edges,
        edge_class,
        pairs: pairs_of(&v["pairs"]),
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

fn main() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/refs/report");
    for geom in ["metrics_built", "metrics_relaxed"] {
        println!("\n=== {} geometry ===", geom.trim_start_matches("metrics_"));
        println!(
            "{:<17} {:>11} {:>9} {:>9} {:>13} {:>13} {:>10} {:>9} {:>9}",
            "design", "KL rust/py", "clash", "clash py", "rmsd rust", "rmsd py", "|drmsd|",
            "stacks", "py"
        );
        for name in FIXTURES {
            let v: Value =
                serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap())
                    .unwrap();
            let case = case_from(&v);
            let m = &v[geom];
            let pos = if geom == "metrics_built" {
                case.pos_built.clone()
            } else {
                Positions::from_flat(f64s(&v["pos_relaxed"])).unwrap()
            };
            let res = RelaxResult {
                ok: true,
                pos,
                energy: m["energy"].as_f64().unwrap(),
                energy0: m["energy"].as_f64().unwrap(),
                grad_norm: 0.0,
                grad_norm0: 0.0,
                n_iter: 0,
                n_fev: 1,
                message: "reference geometry",
                termination: Termination::Converged,
                per_vertex_energy: None,
            };
            let r = check(&case, &res, None, CheckOptions::default());
            let (wf, wt) = (
                m["kl_formed_n"].as_i64().unwrap(),
                m["kl_total"].as_i64().unwrap(),
            );
            let wc = m["clashes"].as_i64().unwrap();
            let wr = m["rmsd_nm"].as_f64().unwrap();
            let ws = m["stacks_disturbed"].as_i64().unwrap();
            let s = r.kl_split();
            println!(
                "{:<17} {:>5}/{:<5} {:>9} {:>9} {:>13.9} {:>13.9} {:>10.2e} {:>4}/{:<4} {:>4}/{:<4}   \
                 [pre {}/{}, travelled {}/{}]",
                name,
                format!("{}/{}", r.kl_formed_n(), r.kl_total()),
                format!("{wf}/{wt}"),
                r.n_clashes_045,
                wc,
                r.rmsd_nm,
                wr,
                (r.rmsd_nm - wr).abs(),
                r.stacks_disturbed,
                r.stacks_total,
                ws,
                m["stacks_total"].as_i64().unwrap(),
                s.pre_closed_formed,
                s.pre_closed_total,
                s.travelled_formed,
                s.travelled_total
            );
        }
    }
}