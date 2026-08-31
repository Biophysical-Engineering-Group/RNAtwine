//! Which term loses the energy when `min_bp` crosses the KL size? Itemised.
//!
//! Companion to `minbp_probe`, which established that on `5HTA` the scored loop
//! set is **unchanged** (4 loops, all 6 bp) at every `min_bp` from 4 to 10,
//! while the solved energy collapses from 3289.99 to 193.21 between 6 and 7 —
//! exactly where the floor crosses the loops' own 6 bp.
//!
//! This prints the per-term energy decomposition at the BUILT geometry under
//! each setting, so the drop can be attributed to a term rather than guessed at.
//!
//! ```text
//! cargo run --release -p rnatwine-app --example minbp_terms
//! ```

use rnatwine_app::session::DesignFiles;
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState};
use std::collections::BTreeMap;
use std::path::PathBuf;

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from("/Users/cgeary/ClaudeScience/RNAmodeling/Pyfurnace_revised");
    let files = DesignFiles::discover(&root.join("5HTA/5HTA.dat"))?;
    let rf = DesignFiles::discover(&root.join("3HT/3HT.dat"))?;

    let mut rows: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let settings = [6usize, 7, 8];

    for (col, min_bp) in settings.iter().enumerate() {
        let mut opts = CaseOptions::new();
        opts = opts.with_reference(rf.dat.clone(), rf.txt.clone());
        opts.min_kl_bp = Some(*min_bp);
        let mut case = build_case(&files.dat, &files.forces, &files.txt, &opts)?;

        let mut flags = Flags::adopted();
        flags.min_bp = *min_bp;
        // Assemble the model WITHOUT solving: the built-geometry decomposition
        // is what shows which term is present, uncontaminated by where the
        // solver happened to land.
        let mut state = AssemblyState::default();
        pipeline::build_solve_model(&mut case, &flags, &mut state)?;

        let pos = case.pos_built.clone();
        let eg = case.model.energy_gradient_full(&pos, false, true);
        for (name, e) in eg.terms.unwrap_or_default() {
            rows.entry(name.to_string()).or_insert_with(|| vec![0.0; settings.len()])[col] = e;
        }
        rows.entry("TOTAL".to_string()).or_insert_with(|| vec![0.0; settings.len()])[col] =
            eg.energy;
    }

    println!("{:<22} {:>16} {:>16} {:>16}   {}", "term (built geom)", "min_bp=6", "min_bp=7", "min_bp=8", "verdict");
    for (name, v) in &rows {
        let gone = v[0].abs() > 1e-9 && v[1].abs() < 1e-12;
        println!(
            "{name:<22} {:>16.4} {:>16.4} {:>16.4}   {}",
            v[0],
            v[1],
            v[2],
            if gone { "TERM DISAPPEARS" } else { "" }
        );
    }
    Ok(())
}
