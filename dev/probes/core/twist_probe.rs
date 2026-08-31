//! Diagnostic: how far do Rust and Python disagree on each twist entry?
//!
//! Run from the workspace root:
//! `cargo run -p rnatwine-core --example twist_probe`

use rnatwine_core::geom::Positions;
use rnatwine_core::model::kissing_loop as klm;
use serde_json::Value;

fn main() {
    // Bit-level probe of the rung-0 unit vector, where the disagreement lives.
    {
        let txt =
            std::fs::read_to_string("rnatwine-core/tests/refs/kl/origami_plus2.json").unwrap();
        let r: Value = serde_json::from_str(&txt).unwrap();
        let gv = &r["geometry_positions"]["built"];
        let rows: Vec<[f64; 3]> = gv
            .as_array()
            .unwrap()
            .iter()
            .map(|q| {
                let a = q.as_array().unwrap();
                [
                    a[0].as_f64().unwrap(),
                    a[1].as_f64().unwrap(),
                    a[2].as_f64().unwrap(),
                ]
            })
            .collect();
        let p = r["kls"][0]["pairs"][0].as_array().unwrap();
        let (i, j) = (
            p[0].as_u64().unwrap() as usize,
            p[1].as_u64().unwrap() as usize,
        );
        let v = [
            rows[j][0] - rows[i][0],
            rows[j][1] - rows[i][1],
            rows[j][2] - rows[i][2],
        ];
        println!(
            "P[i] bits {:#x} {:#x} {:#x}",
            rows[i][0].to_bits(),
            rows[i][1].to_bits(),
            rows[i][2].to_bits()
        );
        println!(
            "P[j] bits {:#x} {:#x} {:#x}",
            rows[j][0].to_bits(),
            rows[j][1].to_bits(),
            rows[j][2].to_bits()
        );
        println!(
            "v    bits {:#x} {:#x} {:#x}",
            v[0].to_bits(),
            v[1].to_bits(),
            v[2].to_bits()
        );
        let l_plain = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let l_fma = v[0]
            .mul_add(v[0], v[1].mul_add(v[1], v[2] * v[2]))
            .sqrt();
        println!("L plain = {l_plain:.17e}  bits {:#x}", l_plain.to_bits());
        println!("L fma   = {l_fma:.17e}  bits {:#x}", l_fma.to_bits());
        for (tag, l) in [("plain", l_plain), ("fma", l_fma)] {
            let u = [v[0] / l, v[1] / l, v[2] / l];
            let dp = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
            println!(
                "  {tag}: u.u = {dp:.17e} bits {:#x}  acos_deg = {:e}",
                dp.to_bits(),
                dp.clamp(-1.0, 1.0).acos().to_degrees()
            );
        }
        println!();
    }

    let mut worst_r0 = 0.0f64;
    let mut worst_rest = 0.0f64;
    let mut worst_terr = 0.0f64;
    let mut worst_dist = 0.0f64;
    let mut where_terr = String::new();

    for name in [
        "origami_base",
        "origami_plus2",
        "3HT",
        "5HTA",
        "6HBC_prog",
        "Nanopore_8H_bKL",
    ] {
        let txt =
            std::fs::read_to_string(format!("rnatwine-core/tests/refs/kl/{name}.json")).unwrap();
        let r: Value = serde_json::from_str(&txt).unwrap();
        for kr in r["kls"].as_array().unwrap() {
            let pairs: Vec<(usize, usize)> = kr["pairs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let a = p.as_array().unwrap();
                    (
                        a[0].as_u64().unwrap() as usize,
                        a[1].as_u64().unwrap() as usize,
                    )
                })
                .collect();
            for (label, gv) in r["geometry_positions"].as_object().unwrap() {
                let rows: Vec<[f64; 3]> = gv
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|q| {
                        let a = q.as_array().unwrap();
                        [
                            a[0].as_f64().unwrap(),
                            a[1].as_f64().unwrap(),
                            a[2].as_f64().unwrap(),
                        ]
                    })
                    .collect();
                let pos = Positions::from_rows(&rows);
                let g = klm::kl_geometry(&pos, &pairs);
                let want = &kr["geometry"][label];

                for (n, wv) in want["twist_deg"].as_array().unwrap().iter().enumerate() {
                    let d = (g.twist_deg[n] - wv.as_f64().unwrap()).abs();
                    if n == 0 {
                        worst_r0 = worst_r0.max(d);
                    } else {
                        worst_rest = worst_rest.max(d);
                    }
                }
                for (n, wv) in want["pair_distances_nm"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .enumerate()
                {
                    worst_dist =
                        worst_dist.max((g.pair_distances[n] - wv.as_f64().unwrap()).abs());
                }
                let te = klm::twist_error(&pos, &pairs);
                let wte = want["twist_error_deg"].as_f64().unwrap();
                if (te - wte).abs() > worst_terr {
                    worst_terr = (te - wte).abs();
                    where_terr = format!(
                        "{name}/{}/{label}: Rust {te:.17e} vs Python {wte:.17e}",
                        kr["key"].as_str().unwrap()
                    );
                }
            }
        }
    }
    println!("worst |dtwist| at rung 0  : {worst_r0:e} deg");
    println!("worst |dtwist| rungs 1..  : {worst_rest:e} deg");
    println!("worst |dpair_distance|    : {worst_dist:e} nm");
    println!("worst |dtwist_error|      : {worst_terr:e} deg");
    println!("  at {where_terr}");
}
