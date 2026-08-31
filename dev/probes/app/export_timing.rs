//! Times `export_pdb` alone on every fixture, from BUILT coordinates.
//!
//! Built coordinates, because they agree between the two implementations to
//! 1e-16 — so this times the exporter and not a difference in where the two
//! solvers stopped. `build_case` runs outside the timer, matching what
//! `porting/dump_pdb.py` brackets.
//!
//! `cargo run --release -p rnatwine-app --example export_timing`

use std::path::PathBuf;
use std::time::Instant;

use rnatwine_app::session::{self, DesignFiles};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..");
    let small = root.join("RNAtwine").join("tests").join("data");
    let reg = root.join("Pyfurnace_revised");
    let base = small.join("origami_base.dat");
    let three = reg.join("3HT").join("3HT.dat");
    let set = [
        ("origami_base", small.join("origami_base.dat"), Some(base.clone())),
        ("origami_plus2", small.join("origami_plus2.dat"), Some(base)),
        ("3HT", three.clone(), None),
        ("5HTA", reg.join("5HTA").join("5HTA.dat"), Some(three.clone())),
        ("6HBC_prog", reg.join("6HBC_prog").join("6HBC_prog.dat"), Some(three)),
        (
            "Nanopore_8H_bKL",
            reg.join("Nanopore_8H_bKL").join("Nanopore_8H_bKL.dat"),
            None,
        ),
    ];

    let dir = std::env::temp_dir().join("rnatwine_export_timing");
    std::fs::create_dir_all(&dir)?;
    println!("{:<17} {:>7} {:>12} {:>10}", "design", "atoms", "export s", "us/atom");
    let mut total = 0.0;
    for (name, dat, reference) in set {
        let f = DesignFiles::discover(&dat)?;
        let mut o = CaseOptions::new();
        if let Some(rp) = reference {
            let rf = DesignFiles::discover(&rp)?;
            o = o.with_reference(rf.dat, rf.txt);
        }
        o.min_kl_bp = Some(Flags::adopted().min_bp);
        let case = build_case(&f.dat, &f.forces, &f.txt, &o)?;
        let pos = case.pos_built.clone();
        let out = dir.join(format!("{name}.pdb"));

        let t = Instant::now();
        let e = session::export_pdb(&f, &case, &pos, &Flags::adopted(), &out)?;
        let s = t.elapsed().as_secs_f64();
        total += s;
        #[allow(clippy::cast_precision_loss)]
        let per = s * 1e6 / e.n_atoms as f64;
        println!("{name:<17} {:>7} {s:>12.3} {per:>10.2}", e.n_atoms);
        std::fs::remove_file(&out).ok();
    }
    println!("{:<17} {:>7} {total:>12.3}", "ALL SIX", "");
    Ok(())
}