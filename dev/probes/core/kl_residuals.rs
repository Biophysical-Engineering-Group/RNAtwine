//! Per-fixture, per-term KL parity residuals, as a table.
//!
//! `cargo run -p rnatwine-core --example kl_residuals`
//!
//! Prints TSV: term, fixture, geometry, python energy, rust energy, relative
//! residual, gradient infinity-norm difference. Written to `kl_residuals.tsv`
//! alongside stdout so the numbers can go straight into PORT_LOG.md.

use std::fmt::Write as _;

use rnatwine_core::geom::Positions;
use rnatwine_core::io::pyfurnace_pk::KissingLoop;
use rnatwine_core::solve::bendbalance::{self, BendBalanceTerm};
use rnatwine_core::solve::klregister::{KLPoseTerm, KLRegisterTerm, CLOSED_FACTOR, K_POSE, K_REGISTER};
use rnatwine_core::units::KL_TARGET_NM;
use serde_json::Value;

const FIXTURES: [&str; 6] = [
    "origami_base",
    "origami_plus2",
    "3HT",
    "5HTA",
    "6HBC_prog",
    "Nanopore_8H_bKL",
];

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap()
}

fn arr(v: &Value) -> &Vec<Value> {
    v.as_array().unwrap()
}

fn positions(v: &Value) -> Positions {
    let rows: Vec<[f64; 3]> = arr(v)
        .iter()
        .map(|r| {
            let a = arr(r);
            [f(&a[0]), f(&a[1]), f(&a[2])]
        })
        .collect();
    Positions::from_rows(&rows)
}

fn pairs_of(v: &Value) -> Vec<(usize, usize)> {
    arr(v)
        .iter()
        .map(|p| {
            let a = arr(p);
            (a[0].as_u64().unwrap() as usize, a[1].as_u64().unwrap() as usize)
        })
        .collect()
}

fn kls_of(r: &Value) -> Vec<KissingLoop> {
    arr(&r["kls"])
        .iter()
        .map(|k| {
            let mut kl = KissingLoop::from_ranges("x", (0, 0), (0, 0), f64::NAN, 0.0);
            kl.key = k["key"].as_str().unwrap().to_string();
            kl.pairs = pairs_of(&k["pairs"]);
            kl.d_e = f(&k["dE"]);
            kl
        })
        .collect()
}

fn main() {
    let mut out = String::new();
    out.push_str("term\tfixture\tgeometry\tn_sites\tpython_energy\trust_energy\trel_residual\tgrad_inf_diff\n");

    for name in FIXTURES {
        let txt =
            std::fs::read_to_string(format!("rnatwine-core/tests/refs/kl/{name}.json")).unwrap();
        let r: Value = serde_json::from_str(&txt).unwrap();
        let kls = kls_of(&r);
        let pairs = pairs_of(&r["pairs"]);
        let segments: Vec<Vec<(usize, usize)>> =
            arr(&r["segments"]).iter().map(pairs_of).collect();
        let built = positions(&r["geometry_positions"]["built"]);

        let refr = {
            let kv = &r["reference_kl"];
            let pv = &r["reference_pos"];
            if kv.is_null() || pv.is_null() {
                None
            } else {
                let mut kl = KissingLoop::from_ranges("x", (0, 0), (0, 0), f64::NAN, 0.0);
                kl.key = kv["key"].as_str().unwrap().to_string();
                kl.pairs = pairs_of(&kv["pairs"]);
                kl.d_e = f(&kv["dE"]);
                Some((kl, positions(pv)))
            }
        };
        let (ref_kl, ref_pos) = match &refr {
            Some((k, p)) => (Some(k), Some(p)),
            None => (None, None),
        };

        let reg = KLRegisterTerm::new(
            &built, &kls, KL_TARGET_NM, K_REGISTER, 8.0, CLOSED_FACTOR, ref_kl, ref_pos,
        );
        let pose = KLPoseTerm::new(
            &built, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, ref_kl, ref_pos, true,
        );
        let sites = bendbalance::bend_sites(&built, &pairs, &kls, &segments, bendbalance::NSTEP);
        let n_bb = sites.len();
        let bb = BendBalanceTerm::new(sites, bendbalance::K_BEND_BALANCE, bendbalance::BEND_TARGET);

        // Geometry labels in a stable order: built, then the two perturbations.
        let mut labels: Vec<&String> = r["geometry_positions"]
            .as_object()
            .unwrap()
            .keys()
            .collect();
        labels.sort();

        for label in labels {
            let pos = positions(&r["geometry_positions"][label]);
            for (term, n, (e, g), want) in [
                (
                    "kl_register",
                    reg.len(),
                    reg.energy_gradient(&pos),
                    &r["kl_register"]["by_geometry"][label],
                ),
                (
                    "kl_pose",
                    pose.len(),
                    pose.energy_gradient(&pos),
                    &r["kl_pose"]["by_geometry"][label],
                ),
                (
                    "bend_balance",
                    n_bb,
                    bb.energy_gradient(&pos),
                    &r["bend_balance"]["by_geometry"][label],
                ),
            ] {
                let we = f(&want["energy"]);
                let wg = f(&want["grad_inf"]);
                let gi = g.iter().fold(0.0f64, |a, b| a.max(b.abs()));
                let rel = if we.abs() > 0.0 {
                    (e - we).abs() / we.abs()
                } else {
                    (e - we).abs()
                };
                writeln!(
                    out,
                    "{term}\t{name}\t{label}\t{n}\t{we:.12e}\t{e:.12e}\t{rel:.3e}\t{:.3e}",
                    (gi - wg).abs()
                )
                .unwrap();
            }
        }
    }
    std::fs::write("kl_residuals.tsv", &out).unwrap();
    print!("{out}");
}
