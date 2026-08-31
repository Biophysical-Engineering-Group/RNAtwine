//! Write each fixture's relaxed geometry to a `.dat`, for the Python reader.
//!
//! The in-crate half of the round trip lives in `analysis_parity.rs`. This is the
//! cross-codebase half: a `.dat` that PyfuRNAce and the Python tooling cannot read
//! is a broken deliverable however clean the Rust side looks, so the files this
//! writes are read back by `porting/check_rust_dat.py`.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example write_relaxed -- <outdir>
//! ```

use std::path::{Path, PathBuf};

use rnatwine_core::geom::Positions;
use rnatwine_core::io::write_config::render_configuration_from_str;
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

fn main() {
    let out = PathBuf::from(std::env::args().nth(1).expect("usage: write_relaxed <outdir>"));
    std::fs::create_dir_all(&out).unwrap();
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let refs = manifest.join("tests/refs/report");
    // The reference records each design's source `.dat`; use it rather than
    // guessing a layout, so the header and box line come from the real template.
    for name in FIXTURES {
        let v: Value =
            serde_json::from_str(&std::fs::read_to_string(refs.join(format!("{name}.json"))).unwrap())
                .unwrap();
        let dat = v["inputs"]["dat"].as_str().unwrap();
        let template = std::fs::read_to_string(dat)
            .unwrap_or_else(|e| panic!("{name}: cannot read template {dat}: {e}"));
        let built = Positions::from_flat(f64s(&v["pos_built"])).unwrap();
        let relaxed = Positions::from_flat(f64s(&v["pos_relaxed"])).unwrap();
        let pairs: Vec<(usize, usize)> = v["pairs"]
            .as_array()
            .unwrap()
            .chunks_exact(2)
            .map(|c| {
                (
                    usize::try_from(c[0].as_i64().unwrap()).unwrap(),
                    usize::try_from(c[1].as_i64().unwrap()).unwrap(),
                )
            })
            .collect();
        let text = render_configuration_from_str(&relaxed, &template, Some(&built), &pairs)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let p = out.join(format!("{name}.rust.dat"));
        std::fs::write(&p, &text).unwrap();
        println!("{:<17} {:>6} nt -> {}", name, relaxed.len(), p.display());
    }
}