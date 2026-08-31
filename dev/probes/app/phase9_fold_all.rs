//! Phase 9: fold EVERY design with no `--reference` and no template flag.
//!
//! The headline claim of the phase, executed rather than asserted: every design in
//! the registry plus both flat fixtures builds and folds on defaults alone, and the
//! motif each one resolved to is REPORTED rather than inferred.
//!
//! Emits a TSV to stdout alongside the human table, so the numbers in PORT_LOG and
//! the phase report come from one execution rather than being retyped.

use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateSource};
use rnatwine_core::pipeline::{fold_plain, AssemblyState};

/// Every design in both real layouts.
const DESIGNS: [&str; 11] = [
    "origami_base",
    "origami_plus2",
    "3HT",
    "5HTA",
    "5HTB_3X",
    "6HBC_prog",
    "Box_straight_flexible_lids",
    "Box_straight_lids",
    "Nanopore_8H_bKL",
    "interlinked_longer_stem_ss_assembly",
    "multilayer_interlinked",
];

fn main() {
    let root = rnatwine_app::loader::repo_root();
    let flags = Flags::adopted();

    println!(
        "{:<36} {:>6} {:<26} {:>14} {:>12} {:>7} {:>8} {:>10} {:>8}",
        "design", "n_nt", "motif", "energy", "termination", "KL", "clashes", "RMSD nm", "stacks"
    );
    let mut tsv = String::from(
        "design\tn_nt\tmotif\tenergy\ttermination\tkl_formed\tkl_total\tclashes\trmsd_nm\tstacks_disturbed\tstacks_total\n",
    );

    for name in DESIGNS {
        let flat = root.join("RNAtwine").join("tests").join("data");
        let (dat, forces, txt) = if flat.join(format!("{name}.dat")).exists() {
            (
                flat.join(format!("{name}.dat")),
                flat.join(format!("{name}_forces.txt")),
                flat.join(format!("{name}.txt")),
            )
        } else {
            let d = root.join("Pyfurnace_revised").join(name);
            (
                d.join(format!("{name}.dat")),
                d.join(format!("{name}_forces.txt")),
                d.join(format!("{name}.txt")),
            )
        };
        if !dat.exists() {
            println!("{name:<36} {:>6} MISSING", "-");
            continue;
        }

        // DEFAULTS ONLY. No reference, no template family, nothing set.
        let mut case = match build_case(&dat, &forces, &txt, &CaseOptions::new()) {
            Ok(c) => c,
            Err(e) => {
                println!("{name:<36} BUILD FAILED: {e}");
                tsv.push_str(&format!("{name}\t\tBUILD FAILED\t\t\t\t\t\t\t\t\n"));
                continue;
            }
        };
        let motif = case
            .template_source
            .as_ref()
            .map_or_else(|| "(none recorded)".to_string(), |s| {
                if s.is_baked_default() {
                    "baked 3HT (default)".to_string()
                } else {
                    match s {
                        TemplateSource::ThisDesign { key } => format!("own closed KL {key}"),
                        TemplateSource::Reference { key } => format!("reference KL {key}"),
                        TemplateSource::DotBracket { n_closed, n_total } => {
                            format!("dot-bracket {n_closed}/{n_total}")
                        }
                        other => other.describe(),
                    }
                }
            });
        let n_nt = case.pos_built.len();

        let mut st = AssemblyState::default();
        let r = match fold_plain(&mut case, &flags, &mut st) {
            Ok(r) => r,
            Err(e) => {
                println!("{name:<36} {n_nt:>6} {motif:<26} FOLD FAILED: {e}");
                continue;
            }
        };
        let rep = check(&case, &r.relax, None, CheckOptions::default());
        let formed = rep.kl_formed_n();
        let total = rep.kl.len();
        let stacks_bad = rep.stacks_disturbed;
        let stacks_total = rep.stacks_total;
        println!(
            "{name:<36} {n_nt:>6} {motif:<26} {:>14.6} {:>12} {:>3}/{:<3} {:>8} {:>10.6} {:>4}/{:<3}",
            r.relax.energy,
            format!("{:?}", r.relax.termination),
            formed,
            total,
            rep.n_clashes_045,
            rep.rmsd_nm,
            stacks_bad,
            stacks_total
        );
        tsv.push_str(&format!(
            "{name}\t{n_nt}\t{motif}\t{:.6}\t{:?}\t{formed}\t{total}\t{}\t{:.6}\t{stacks_bad}\t{stacks_total}\n",
            r.relax.energy, r.relax.termination, rep.n_clashes_045, rep.rmsd_nm
        ));
    }

    let out = root.join("rnatwine-rs").join("phase9").join("fold_all_no_reference.tsv");
    if let Err(e) = std::fs::write(&out, &tsv) {
        eprintln!("could not write {}: {e}", out.display());
    } else {
        println!("\nwrote {}", out.display());
    }
}
