//! Measure the hand-rolled Levenberg-Marquardt against SciPy on `calibrate`.
//!
//! This is the measurement behind the choice recorded in `analysis/lm.rs`'s
//! module docs. The parity test asserts a bound; this reports the number, so a
//! regression that stays inside the bound is still visible.
//!
//! ```text
//! cargo run --release -p rnatwine-core --example lm_measure
//! ```

use rnatwine_core::analysis::helixfit as ahf;
use rnatwine_core::analysis::lm::{least_squares, LmOptions};
use rnatwine_core::geom::Positions;
use rnatwine_core::model::helixfit as mhf;
use serde_json::Value;

fn f64s(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect()
}

fn main() {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/refs/report/calibrate.json");
    let v: Value = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
    let pos = Positions::from_flat(f64s(&v["pos_built"])).unwrap();
    let segments: Vec<Vec<(usize, usize)>> = v["segments_used"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            s.as_array()
                .unwrap()
                .iter()
                .map(|q| {
                    let a = q.as_array().unwrap();
                    (
                        usize::try_from(a[0].as_u64().unwrap()).unwrap(),
                        usize::try_from(a[1].as_u64().unwrap()).unwrap(),
                    )
                })
                .collect()
        })
        .collect();
    let min_bp = usize::try_from(v["min_bp"].as_u64().unwrap()).unwrap();
    let n_use = usize::try_from(v["n_use"].as_u64().unwrap()).unwrap();
    let want = f64s(&v["solution"]);
    let want_rmsd = v["rmsd_nm"].as_f64().unwrap();

    let (pp, rmsd) = ahf::calibrate(&pos, &segments, min_bp, n_use).unwrap();
    let got = pp.as_vector();

    // Re-run the raw solver on the same residual, to read status/iterations.
    let dst: Vec<Vec<[f64; 3]>> = segments
        .iter()
        .map(|s| {
            let (a, b) = mhf::segment_coords(&pos, s);
            let mut v = a;
            v.extend(b);
            v
        })
        .collect();
    let resid = |x: &[f64; 5]| -> rnatwine_core::Result<Vec<f64>> {
        let hp = mhf::HelixParams::from_vector(*x);
        let mut out = Vec::new();
        for (k, s) in segments.iter().enumerate() {
            let (ia, ib) = mhf::ideal_duplex(s.len(), hp)?;
            let mut src = ia;
            src.extend(ib);
            let (r, t) = rnatwine_core::linalg::rigid_align(&src, &dst[k]);
            for (a, b) in src.iter().zip(dst[k].iter()) {
                let m = rnatwine_core::linalg::mat_vec(&r, *a);
                for c in 0..3 {
                    out.push(m[c] + t[c] - b[c]);
                }
            }
        }
        Ok(out)
    };
    let sol = least_squares(
        resid,
        mhf::HelixParams::default().as_vector(),
        LmOptions::default(),
    )
    .unwrap();

    println!("calibrate(origami_base), min_bp {min_bp}, n_use {n_use}, {} residual entries\n", sol.residual.len());
    println!("{:<12} {:>24} {:>24} {:>10}", "parameter", "rust", "scipy", "rel");
    let names = ["r_bb_nm", "delta_rad", "rise_nm", "twist_deg", "stagger_nm"];
    let mut worst = 0.0f64;
    for k in 0..5 {
        let rel = (got[k] - want[k]).abs() / want[k].abs().max(1e-3);
        worst = worst.max(rel);
        println!("{:<12} {:>24.17} {:>24.17} {:>10.2e}", names[k], got[k], want[k], rel);
    }
    println!("\nworst parameter rel : {worst:.3e}");
    println!("rmsd rust           : {rmsd:.12e}");
    println!("rmsd scipy          : {want_rmsd:.12e}");
    println!("rmsd rel            : {:.3e}", (rmsd - want_rmsd).abs() / want_rmsd);
    println!("status {:?}, n_iter {}, n_fev {}", sol.status, sol.n_iter, sol.n_fev);
}