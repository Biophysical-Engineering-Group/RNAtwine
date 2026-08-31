//! Print the measured per-fixture parity residuals as a table.
//!
//! The parity test asserts; this reports. "Passed at 1e-9" hides whether the real
//! agreement is 1e-10 or 1e-16, and the difference matters: a regression that
//! moves a residual from 1e-16 to 5e-10 still passes the assertion while telling
//! you something changed.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example parity_report
//! ```

use std::path::Path;

use rnatwine_core::geom::Positions;
use rnatwine_core::solve::gradcheck::gradient_probe;
use rnatwine_core::solve::{lbfgs::Options, ElasticModel};
use serde_json::Value;

const FIXTURES: [&str; 6] = [
    "origami_base",
    "origami_plus2",
    "3HT",
    "5HTA",
    "6HBC_prog",
    "Nanopore_8H_bKL",
];

fn f64s(v: &Value, key: &str) -> Vec<f64> {
    v[key].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

fn usizes(v: &Value, key: &str) -> Vec<usize> {
    v[key]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| usize::try_from(x.as_i64().unwrap()).unwrap())
        .collect()
}

fn rel(got: f64, want: f64) -> f64 {
    if want == 0.0 {
        got.abs()
    } else {
        (got - want).abs() / want.abs()
    }
}

fn build(r: &Value) -> ElasticModel {
    let pos = Positions::from_flat(f64s(r, "pos_built")).unwrap();
    let ei = usizes(r, "edges");
    let ti = usizes(r, "triples");
    ElasticModel::new(
        pos,
        ei.chunks_exact(2).map(|c| (c[0], c[1])).collect(),
        &f64s(r, "k_edge"),
        Some(f64s(r, "rest_len")),
        ti.chunks_exact(3).map(|c| (c[0], c[1], c[2])).collect(),
        &f64s(r, "k_bend"),
        Some(f64s(r, "rest_angle")),
    )
    .unwrap()
}

fn main() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/refs/elastic");
    let do_relax = std::env::args().any(|a| a == "--relax");

    println!(
        "\nstretch+bend subset parity, Rust against Python golden dumps\n\
         tolerance 1e-9 relative on the total and on both gradient norms\n"
    );
    println!(
        "{:<17} {:<18} {:>16} {:>11} {:>11} {:>11} {:>11}",
        "fixture", "geometry", "python E", "E rel", "|g|inf rel", "|g|2 rel", "grad max"
    );
    println!("{}", "-".repeat(100));

    let mut worst_e = 0.0_f64;
    let mut worst_g = 0.0_f64;
    for name in FIXTURES {
        let txt = std::fs::read_to_string(dir.join(format!("{name}.json")))
            .expect("reference present; run porting/export_elastic_refs.py");
        let r: Value = serde_json::from_str(&txt).unwrap();
        let mut m = build(&r);
        for g in r["geometries"].as_array().unwrap() {
            let label = g["label"].as_str().unwrap();
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let out = m.energy_gradient_full(&pos, false, false);
            let we = g["subset_energy"].as_f64().unwrap();
            let wg = f64s(g, "subset_grad");
            let scale = wg.iter().fold(0.0_f64, |a, x| a.max(x.abs())).max(1.0);
            let gmax = out
                .grad
                .iter()
                .zip(wg.iter())
                .map(|(&a, &b)| (a - b).abs() / scale)
                .fold(0.0_f64, f64::max);
            let er = rel(out.energy, we);
            let gi = rel(out.grad_inf(), g["subset_grad_inf"].as_f64().unwrap());
            let gl = rel(out.grad_l2(), g["subset_grad_l2"].as_f64().unwrap());
            worst_e = worst_e.max(er);
            worst_g = worst_g.max(gmax);
            println!(
                "{:<17} {:<18} {:>16.6e} {:>11.2e} {:>11.2e} {:>11.2e} {:>11.2e}",
                name, label, we, er, gi, gl, gmax
            );
        }
    }
    println!("\nworst energy residual   {worst_e:.3e}");
    println!("worst gradient residual {worst_g:.3e}  (scaled by |g|inf)");

    println!("\nself-consistency: the Rust analytic gradient against a central difference\n");
    println!("{:<17} {:<18} {:>13} {:>13}", "fixture", "geometry", "scaled err", "|g|inf");
    println!("{}", "-".repeat(64));
    for name in FIXTURES {
        let txt = std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap();
        let r: Value = serde_json::from_str(&txt).unwrap();
        let mut m = build(&r);
        for g in r["geometries"].as_array().unwrap() {
            let pos = Positions::from_flat(f64s(g, "pos")).unwrap();
            let p = gradient_probe(&mut m, &pos, 60, 1e-6);
            println!(
                "{:<17} {:<18} {:>13.3e} {:>13.4e}",
                name,
                g["label"].as_str().unwrap(),
                p.max_scaled_err,
                p.grad_inf
            );
        }
    }

    if !do_relax {
        println!("\n(pass --relax for the optimiser comparison; it takes a few minutes)");
        return;
    }

    println!("\noptimiser: L-BFGS-B on the subset model, against scipy's own run\n");
    println!(
        "{:<17} {:>14} {:>14} {:>9} {:>8} {:>8} {:>10} {:>10}",
        "fixture", "python E", "rust E", "rel", "py iter", "rs iter", "|g|inf", "g ratio"
    );
    // Guard so the second table below can reuse the same loop shape.

    println!("{}", "-".repeat(104));
    for name in FIXTURES {
        let txt = std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap();
        let r: Value = serde_json::from_str(&txt).unwrap();
        if r["subset_relax"].is_null() {
            continue;
        }
        let rr = &r["subset_relax"];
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
        let mut m = build(&r);
        let pos0 = m.pos0.clone();
        let got =
            rnatwine_core::solve::elastic::relax(&mut m, Some(&pos0), &[], None, &opt, false).unwrap();
        let we = rr["energy"].as_f64().unwrap();
        println!(
            "{:<17} {:>14.6} {:>14.6} {:>9.2e} {:>8} {:>8} {:>10.3e} {:>10.2e}",
            name,
            we,
            got.energy,
            rel(got.energy, we),
            rr["n_iter"].as_i64().unwrap(),
            got.n_iter,
            got.grad_norm,
            got.grad_ratio()
        );
        println!(
            "{:<17}   python: {:<52} [{}]",
            "",
            rr["message"].as_str().unwrap(),
            rr["termination"].as_str().unwrap()
        );
        println!(
            "{:<17}   rust:   {:<52} [{}]",
            "",
            got.message,
            got.termination.as_str()
        );
    }

    // ── the optimiser comparison the brief asked for ────────────────────────
    //
    // More-Thuente (the Fortran's own, and the shipped default) against a generic
    // Armijo backtracking search, everything else held fixed. This is the
    // measurement that stands in for the crate comparison: `argmin`'s L-BFGS is
    // the same two-loop recursion with a different step rule, and the Fortran
    // binding crate could not be built here. See PORT_LOG.md.
    println!("\nline search: More-Thuente (shipped) against generic Armijo backtracking\n");
    println!(
        "{:<17} {:>14} {:>14} {:>14} {:>10} {:>10} {:>11} {:>11}",
        "fixture", "python E", "More-Thuente", "backtrack E", "MT rel", "BT rel", "MT |g|inf", "BT |g|inf"
    );
    println!("{}", "-".repeat(114));
    for name in FIXTURES {
        let txt = std::fs::read_to_string(dir.join(format!("{name}.json"))).unwrap();
        let r: Value = serde_json::from_str(&txt).unwrap();
        if r["subset_relax"].is_null() {
            continue;
        }
        let rr = &r["subset_relax"];
        let o = &rr["options"];
        let base = Options {
            gtol: o["gtol"].as_f64().unwrap(),
            ftol: o["ftol"].as_f64().unwrap(),
            maxcor: usize::try_from(o["maxcor"].as_i64().unwrap()).unwrap(),
            // Capped for the comparison: the backtracking arm on the two large
            // fixtures would otherwise run for hours to make the same point.
            maxiter: usize::try_from(o["maxiter"].as_i64().unwrap()).unwrap().min(60_000),
            maxfun: usize::try_from(o["maxfun"].as_i64().unwrap()).unwrap(),
            maxls: 20,
            line_search: rnatwine_core::solve::lbfgs::LineSearch::MoreThuente,
        };
        let mut m = build(&r);
        let pos0 = m.pos0.clone();
        let mt = rnatwine_core::solve::elastic::relax(&mut m, Some(&pos0), &[], None, &base, false)
            .unwrap();
        let bt_opt =
            Options { line_search: rnatwine_core::solve::lbfgs::LineSearch::Backtracking, ..base };
        let bt = rnatwine_core::solve::elastic::relax(&mut m, Some(&pos0), &[], None, &bt_opt, false)
            .unwrap();
        let we = rr["energy"].as_f64().unwrap();
        println!(
            "{:<17} {:>14.6} {:>14.6} {:>14.6} {:>10.2e} {:>10.2e} {:>11.3e} {:>11.3e}",
            name,
            we,
            mt.energy,
            bt.energy,
            rel(mt.energy, we),
            rel(bt.energy, we),
            mt.grad_norm,
            bt.grad_norm
        );
    }
}