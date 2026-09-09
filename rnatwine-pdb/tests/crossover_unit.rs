//! The deposit-prior crossover closure against a real design: helix steps untouched,
//! deterministic output, and the legacy path unchanged.
//!
//! Needs design inputs (`RNATWINE_DESIGNS`); prints `SKIP:` and passes without them.

mod common;

use std::collections::BTreeSet;

use rnatwine_core::config::CrossoverUnit;
use rnatwine_core::geom::{dist, Vec3};
use rnatwine_core::model::build::{build_case, CaseOptions, RelaxationCase};
use rnatwine_pdb::crossover_unit::{crossover_steps, StepMethod};
use rnatwine_pdb::export::{self, ExportOptions};
use rnatwine_pdb::residues::atom;
use rnatwine_pdb::Placed;

const NAME: &str = "3HT";

fn case() -> Option<(RelaxationCase, Vec<Vec3>, Vec<char>)> {
    let d = common::optional_design(NAME)?;
    let case = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("build_case");
    let pos: Vec<Vec3> = (0..case.pos_built.len())
        .map(|i| {
            let r = case.pos_built.row(i);
            [r[0] * 10.0, r[1] * 10.0, r[2] * 10.0]
        })
        .collect();
    let top = std::fs::read_to_string(d.dat.with_extension("top")).ok();
    let txt = std::fs::read_to_string(&d.txt).ok();
    let (seq, _) =
        export::resolve_sequence(&case, top.as_deref(), txt.as_deref(), pos.len(), Some(0))
            .expect("sequence");
    Some((case, pos, seq))
}

fn o3p_steps(placed: &Placed) -> Vec<(usize, f64)> {
    placed
        .iter()
        .filter_map(|(&i, a)| {
            let b = placed.get(&(i + 1))?;
            Some((i, dist(*atom(a, "O3'")?, *atom(b, "P")?)))
        })
        .collect()
}

#[test]
fn helix_steps_are_untouched_and_the_output_is_deterministic() {
    let Some((case, pos, seq)) = case() else {
        if common::skip_without_designs("crossover closure on a real design") {
            return;
        }
        panic!("design inputs configured but {NAME} not found");
    };
    // Steric relief is pinned off in BOTH arms for the same reason the stack fit is
    // pinned: it minimises over every atom at once, so it couples a crossover-flank
    // move into every residue in the structure and there would be no untouched
    // residue left to compare. The pass has its own tests.
    let deposit = ExportOptions { steric_relief: false, ..Default::default() };
    assert_eq!(deposit.crossover_unit, CrossoverUnit::Deposit, "deposit is the default");
    let (p1, r1) = rnatwine_pdb::export(&case, &pos, &seq, &deposit).expect("export");
    let (p2, r2) = rnatwine_pdb::export(&case, &pos, &seq, &deposit).expect("export");
    // The comparison baseline flips ONLY the crossover closure. `legacy_python()`
    // also pins the stack fit to the grid, which moves every helical residue and
    // would swamp what this test is isolating.
    let rotate = ExportOptions {
        crossover_unit: CrossoverUnit::Rotate,
        steric_relief: false,
        ..Default::default()
    };
    let (p0, r0) = rnatwine_pdb::export(&case, &pos, &seq, &rotate).expect("export");

    // Determinism: two runs bit-identical, coordinates and report.
    assert_eq!(p1, p2, "two deposit exports must be bit-identical");
    assert_eq!(r1.crossover_unit, r2.crossover_unit);

    // The rotation path reports no crossover-unit work at all, and neither does
    // the full legacy set.
    assert_eq!(r0.crossover_unit.n_steps, 0);
    let (_, rl) =
        rnatwine_pdb::export(&case, &pos, &seq, &ExportOptions::legacy_python()).expect("export");
    assert_eq!(rl.crossover_unit.n_steps, 0);
    assert!(rl.stack_chain.is_empty(), "the legacy stack fit has no chained fit to report");

    // Every residue not flanking a crossover step is identical to the legacy export,
    // and every crossover step was counted exactly once.
    let steps = crossover_steps(&case);
    let cu = &r1.crossover_unit;
    assert_eq!(cu.n_steps, steps.len());
    assert!(cu.n_steps > 0, "{NAME} has crossovers");
    assert_eq!(cu.n_prior + cu.n_rotation + cu.n_unreachable, cu.n_steps);
    let flank: BTreeSet<usize> = steps.iter().flat_map(|&i| [i, i + 1]).collect();
    for (i, r) in &p1 {
        if !flank.contains(i) {
            assert_eq!(Some(r), p0.get(i), "nt {i} is not a crossover flank and must not move");
        }
    }
    // Helix-step O3'-P statistics unchanged to the digit.
    let a: Vec<(usize, f64)> = o3p_steps(&p1)
        .into_iter()
        .filter(|(i, _)| !flank.contains(i) && !flank.contains(&(i + 1)))
        .collect();
    let b: Vec<(usize, f64)> = o3p_steps(&p0)
        .into_iter()
        .filter(|(i, _)| !flank.contains(i) && !flank.contains(&(i + 1)))
        .collect();
    assert_eq!(a, b, "non-crossover O3'-P must be bit-identical");

    // A prior-closed step really is closed, and its two residues did move.
    for rec in &cu.records {
        if rec.method == StepMethod::Prior {
            assert!((rec.after - 1.60).abs() <= 0.15, "nt {}: {:.3}", rec.nt, rec.after);
            assert_ne!(p1.get(&rec.nt), p0.get(&rec.nt));
        }
    }
    println!("{NAME}: {}", cu.counts_line());
    for rec in &cu.records {
        println!(
            "  nt {:>4} O3'-P {:.2} -> {:.2} A  {:?}  {}  angle rms {:.1} deg  {}",
            rec.nt,
            rec.before,
            rec.after,
            rec.method,
            rec.family.unwrap_or("-"),
            rec.angle_rms_deg,
            rec.note
        );
    }
    assert!(cu.n_prior > 0, "the prior must close at least one crossover on {NAME}");
}
