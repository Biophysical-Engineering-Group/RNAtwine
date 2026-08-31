//! Construction parity for `build_case` + `build_solve_model`, fixture by fixture.
//!
//! The parity TEST asserts; this reports. A counter that is off by one is a
//! disagreement about a specific term, and the table says which.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example case_probe
//! ```

use std::path::PathBuf;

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
    // rnatwine-rs/rnatwine-core -> RNAmodeling
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
}

/// Where each fixture's export lives, and which sibling supplies its template.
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
        "5HTA" | "6HBC_prog" => {
            Some((three.with_extension("dat"), three.with_extension("txt")))
        }
        _ => None,
    };
    (
        stem.with_extension("dat"),
        stem.with_file_name(format!("{name}_forces.txt")),
        stem.with_extension("txt"),
        refs,
    )
}

fn main() {
    let refdir = root().join("RNAtwine").join("porting").join("reference");
    println!(
        "{:<18} {:>6} {:>7} {:>6} {:>5} {:>5}  {}",
        "design", "n_nt", "edges", "segs", "kl", "open", "template_source"
    );
    let mut rows: Vec<(String, Vec<(String, usize, i64)>)> = Vec::new();

    for name in FIXTURES {
        let (dat, forces, txt, refs) = paths(name);
        let mut opts = CaseOptions::new();
        if let Some((rd, rt)) = refs {
            opts = opts.with_reference(rd, rt);
        }
        let mut st = AssemblyState::default();
        let mut case = match build_case(&dat, &forces, &txt, &opts) {
            Ok(c) => c,
            Err(e) => {
                println!("{name:<18} BUILD FAILED: {e}");
                continue;
            }
        };
        let n_base_edges = case.model.stretch.len();
        if let Err(e) = pipeline::build_solve_model(&mut case, &Flags::adopted(), &mut st) {
            println!("{name:<18} ASSEMBLY FAILED: {e}");
            continue;
        }
        println!(
            "{:<18} {:>6} {:>7} {:>6} {:>5} {:>5}  {}",
            name,
            case.n_nt(),
            case.model.stretch.len(),
            case.segments.len(),
            case.kissing_loops.len(),
            case.open_loops.len(),
            case.template_source.as_ref().map_or_else(String::new, |s| s.describe())
        );
        let _ = n_base_edges;

        // Counter comparison against the Python dump.
        let p = refdir.join(format!("{name}.json"));
        let Ok(txt) = std::fs::read_to_string(&p) else { continue };
        let v: Value = serde_json::from_str(&txt).expect("reference json");
        let tc = &v["model"]["term_counters"];
        let a = &st;
        let got: Vec<(&str, usize)> = vec![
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
        let mut bad = Vec::new();
        for (k, g) in got {
            let w = tc[k].as_i64().unwrap_or(-1);
            if w != g as i64 {
                bad.push((k.to_string(), g, w));
            }
        }
        // Edge count and capsule pairs come from elsewhere in the dump.
        let want_edges = v["model"]["n_edges"].as_i64().unwrap_or(-1);
        if want_edges != case.model.stretch.len() as i64 {
            bad.push(("n_edges".into(), case.model.stretch.len(), want_edges));
        }
        let want_caps = v["terms"]["capsule"]["n_pairs"].as_i64().unwrap_or(-1);
        if want_caps != a.n_capsule_pairs as i64 {
            bad.push(("capsule_pairs".into(), a.n_capsule_pairs, want_caps));
        }
        let want_src = v["model"]["template_source"].as_str().unwrap_or("");
        let got_src = case.template_source.as_ref().map_or_else(String::new, |s| s.describe());
        if want_src != got_src {
            println!("    template_source: rust {got_src:?} vs python {want_src:?}");
        }
        rows.push((name.to_string(), bad));
    }

    println!("\n── counter mismatches (rust vs python) ──");
    let mut clean = true;
    for (name, bad) in &rows {
        if bad.is_empty() {
            println!("{name:<18} all match");
        } else {
            clean = false;
            for (k, g, w) in bad {
                println!("{name:<18} {k:<28} rust {g:>7}  python {w:>7}");
            }
        }
    }
    if clean {
        println!("\nconstruction parity: every counter matches on all six fixtures");
    }

    println!("\n── built energy (rust vs python) ──");
    for name in FIXTURES {
        let (dat, forces, txt, refs) = paths(name);
        let mut opts = CaseOptions::new();
        if let Some((rd, rt)) = refs {
            opts = opts.with_reference(rd, rt);
        }
        let Ok(mut case) = build_case(&dat, &forces, &txt, &opts) else { continue };
        let mut st = AssemblyState::default();
        if pipeline::build_solve_model(&mut case, &Flags::adopted(), &mut st).is_err() {
            continue;
        }
        let pos = case.pos_built.clone();
        let out = case.model.energy_gradient_full(&pos, false, true);
        let p = refdir.join(format!("{name}.json"));
        let Ok(t) = std::fs::read_to_string(&p) else { continue };
        let v: Value = serde_json::from_str(&t).expect("json");
        let g0 = &v["geometries"][0];
        let want = g0["energy"].as_f64().unwrap_or(f64::NAN);
        let rel = if want == 0.0 { (out.energy).abs() } else { (out.energy - want).abs() / want.abs() };
        println!("{name:<18} rust {:>18.6}  python {:>18.6}  rel {rel:.3e}", out.energy, want);
        if let Some(terms) = &out.terms {
            let per = &g0["per_term"];
            for (k, e) in terms {
                let w = per[*k].as_f64();
                match w {
                    Some(w) => {
                        let r = if w == 0.0 { e.abs() } else { (e - w).abs() / w.abs() };
                        if r > 1e-9 {
                            println!("     {k:<14} rust {e:>18.6}  python {w:>18.6}  rel {r:.3e}");
                        }
                    }
                    None => println!("     {k:<14} rust {e:>18.6}  python ABSENT", ),
                }
            }
        }
    }
}
