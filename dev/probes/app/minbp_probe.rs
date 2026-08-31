//! What does `min_bp` actually change? Measured, because the A/B looked wrong.
//!
//! The phase 7 A/B on `5HTA` with `min_bp: 6 -> 8` reported the energy falling
//! from 3289.99 to 192.36 — a 94% drop — while the KL table still showed **4
//! loops scored** under both arms, with essentially unchanged gaps. An energy
//! that collapses while the reported loop count holds is the signature of a
//! restraint being dropped from the MODEL while the SCORER still measures it,
//! and that is worth resolving before the knob ships as a control.
//!
//! This probe prints, for a range of `min_bp`, what the built case contains and
//! what `check` reports, so the two can be compared directly.
//!
//! ```text
//! cargo run --release -p rnatwine-app --example minbp_probe
//! ```

use rnatwine_app::session::{self, DesignFiles};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use std::path::PathBuf;

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from("/Users/cgeary/ClaudeScience/RNAmodeling/Pyfurnace_revised");
    let dat = root.join("5HTA/5HTA.dat");
    let three = root.join("3HT/3HT.dat");

    let files = DesignFiles::discover(&dat)?;
    let rf = DesignFiles::discover(&three)?;
    let refs = Some((rf.dat.clone(), rf.txt.clone()));

    println!(
        "{:>6}  {:>10}  {:>12}  {:>10}  {:>14}  {:>10}  {:>12}",
        "min_bp", "KLs built", "KL bp sizes", "scored", "solved energy", "term", "stacks"
    );

    for min_bp in [4usize, 5, 6, 7, 8, 10] {
        let mut opts = CaseOptions::new();
        opts = opts.with_reference(rf.dat.clone(), rf.txt.clone());
        opts.min_kl_bp = Some(min_bp);
        let case = build_case(&files.dat, &files.forces, &files.txt, &opts)?;

        let n_kl = case.kissing_loops.len();
        let sizes: Vec<usize> = case.kissing_loops.iter().map(|k| k.pairs.len()).collect();

        let mut flags = Flags::adopted();
        flags.min_bp = min_bp;
        let s = session::solve_blocking(&files, &flags, refs.as_ref(), None)?
            .expect("not cancelled");

        println!(
            "{min_bp:>6}  {n_kl:>10}  {:>12}  {:>10}  {:>14.4}  {:>10}  {:>10}/{}",
            format!("{sizes:?}"),
            s.report.kl.len(),
            s.energy,
            s.report.termination.as_str(),
            s.report.stacks_disturbed,
            s.report.stacks_total
        );
    }

    println!(
        "\n`KLs built` is case.kissing_loops.len() — what the MODEL restrains.\n\
         `scored` is report.kl.len() — what `check` MEASURES.\n\
         If those two columns ever disagree, the solver is not restraining a loop the report\n\
         still grades, and the energy is not comparable across the rows."
    );
    Ok(())
}
