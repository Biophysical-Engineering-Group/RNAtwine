//! `min_bp` above a loop's size silently removes its closing restraint while
//! the report still grades it. Measured.
//!
//! Established by `minbp_probe` and `minbp_terms`: on `5HTA`, raising `min_bp`
//! from 6 to 7 leaves the scored loop set completely unchanged (4 loops, all
//! 6 bp) but collapses the solved energy from 3289.99 to 193.21, and the entire
//! difference is in the **stretch** term — 31628.69 -> 283.22 at the built
//! geometry. `build_case` gates the closing restraint on
//! `loop_.pairs.len() < min_bp_kl`, so at 7 every 6 bp loop falls below the
//! floor, its KL edges are never appended to the model, and it is recorded in
//! `unrestrained_loops` instead.
//!
//! The trap is that `analysis::report::check` iterates `case.kissing_loops`
//! **unfiltered**, so it goes on reporting a gap and a twist error for loops the
//! solver is no longer holding. `RelaxationCase::restrained_open_loops()` exists for
//! exactly this and its docstring calls itself "the denominator of the KLs
//! formed / total metric" — but nothing calls it.
//!
//! This is **faithful to Python**, whose `check` also iterates
//! `case.kissing_loops` without consulting `unrestrained_loops`, even though
//! `pipeline.py` does apply the filter in two other places. So it is a
//! reproduced upstream inconsistency, not a port defect — but it makes `min_bp`
//! the most dangerous knob on the panel, and the panel says so.
//!
//! ```text
//! cargo run --release -p rnatwine-app --example minbp_unrestrained
//! ```

use rnatwine_app::session::DesignFiles;
use rnatwine_core::model::build::{build_case, CaseOptions};
use std::path::PathBuf;

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from("/Users/cgeary/ClaudeScience/RNAmodeling/Pyfurnace_revised");
    let files = DesignFiles::discover(&root.join("5HTA/5HTA.dat"))?;
    let rf = DesignFiles::discover(&root.join("3HT/3HT.dat"))?;

    println!(
        "{:>6}  {:>10}  {:>14}  {:>14}  {:>12}",
        "min_bp", "declared", "unrestrained", "restrained_open", "check grades"
    );

    for min_bp in [6usize, 7, 8] {
        let mut opts = CaseOptions::new();
        opts = opts.with_reference(rf.dat.clone(), rf.txt.clone());
        opts.min_kl_bp = Some(min_bp);
        let case = build_case(&files.dat, &files.forces, &files.txt, &opts)?;

        // What `check` actually reports on: `case.kissing_loops`, unfiltered.
        let graded = case.kissing_loops.len();
        println!(
            "{min_bp:>6}  {:>10}  {:>14}  {:>14}  {graded:>12}{}",
            case.kissing_loops.len(),
            case.unrestrained_loops.len(),
            case.restrained_open_loops().len(),
            if graded > case.restrained_open_loops().len() {
                "   <-- grades loops it does not restrain"
            } else {
                ""
            }
        );
    }

    println!(
        "\n`restrained_open_loops()` is the correct denominator and its own docstring says so.\n\
         `check` does not call it — nor does anything else in the port, nor does Python's\n\
         `check`. A design whose loops were already formed would keep reporting them as\n\
         formed after their restraints had been removed."
    );
    Ok(())
}
