//! The deposit-prior crossover closure through the whole export, on a synthetic design:
//! deterministic output, helix steps untouched, the crossover closed by the prior, and
//! the rotation and legacy paths reporting no crossover-unit work.
//!
//! Steric relief is pinned off in every arm: it minimizes over every atom at once, so it
//! would couple a crossover-flank move into every residue and leave nothing untouched to
//! compare. The pass has its own tests.

use std::collections::BTreeSet;

use rnatwine_core::config::CrossoverUnit;
use rnatwine_core::geom::{dist, Vec3};
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_pdb::crossover_unit::{crossover_steps, StepMethod};
use rnatwine_pdb::export::{self, ExportOptions};
use rnatwine_pdb::residues::atom;
use rnatwine_pdb::Placed;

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
    let f = rnatwine_fixture::labelled("pdb-crossover-export", "closed");
    let case = build_case(&f.dat, &f.forces, &f.txt, &CaseOptions::new()).expect("build_case");
    let pos: Vec<Vec3> =
        case.pos_built.rows().map(|r| [r[0] * 10.0, r[1] * 10.0, r[2] * 10.0]).collect();
    let txt = std::fs::read_to_string(&f.txt).ok();
    let (seq, _) = export::resolve_sequence(&case, None, txt.as_deref(), pos.len(), Some(0))
        .expect("sequence");

    let deposit = ExportOptions { steric_relief: false, ..Default::default() };
    assert_eq!(deposit.crossover_unit, CrossoverUnit::Deposit, "deposit is the default");
    let (p1, r1) = rnatwine_pdb::export(&case, &pos, &seq, &deposit).expect("export");
    let (p2, r2) = rnatwine_pdb::export(&case, &pos, &seq, &deposit).expect("export");
    // The baseline flips ONLY the crossover closure.
    let rotate = ExportOptions {
        crossover_unit: CrossoverUnit::Rotate,
        steric_relief: false,
        ..Default::default()
    };
    let (p0, r0) = rnatwine_pdb::export(&case, &pos, &seq, &rotate).expect("export");

    assert_eq!(p1, p2, "two deposit exports must be bit-identical");
    assert_eq!(r1.crossover_unit, r2.crossover_unit);
    assert_eq!(r0.crossover_unit.n_steps, 0, "the rotation path reports no crossover work");
    let (_, rl) =
        rnatwine_pdb::export(&case, &pos, &seq, &ExportOptions::legacy_python()).expect("export");
    assert_eq!(rl.crossover_unit.n_steps, 0, "nor does the legacy set");
    assert!(rl.stack_chain.is_empty(), "the legacy stack fit has no chained fit to report");

    // Every crossover step counted exactly once, and every residue not flanking one is
    // identical to the rotation export.
    let steps = crossover_steps(&case);
    let cu = &r1.crossover_unit;
    assert!(!steps.is_empty(), "the fixture's two helices are joined by a crossover");
    assert_eq!(cu.n_steps, steps.len());
    assert_eq!(cu.n_prior + cu.n_rotation + cu.n_unreachable, cu.n_steps);
    let flank: BTreeSet<usize> = steps.iter().flat_map(|&i| [i, i + 1]).collect();
    for (i, r) in &p1 {
        if !flank.contains(i) {
            assert_eq!(Some(r), p0.get(i), "nt {i} is not a crossover flank and must not move");
        }
    }
    let helix = |p: &Placed| -> Vec<(usize, f64)> {
        o3p_steps(p)
            .into_iter()
            .filter(|(i, _)| !flank.contains(i) && !flank.contains(&(i + 1)))
            .collect()
    };
    assert_eq!(helix(&p1), helix(&p0), "non-crossover O3'-P must be bit-identical");

    // A prior-closed step really is closed, and its residues did move.
    for rec in &cu.records {
        if rec.method == StepMethod::Prior {
            assert!((rec.after - 1.60).abs() <= 0.15, "nt {}: {:.3}", rec.nt, rec.after);
            assert_ne!(p1.get(&rec.nt), p0.get(&rec.nt));
        }
    }
    assert!(cu.n_prior > 0, "the prior must close the fixture's crossover: {}", cu.counts_line());
}
