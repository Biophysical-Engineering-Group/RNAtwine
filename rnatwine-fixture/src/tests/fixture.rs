use super::*;
use rnatwine_core::io::elastic_build as eb;
use rnatwine_core::io::pyfurnace_pk as pk;
use rnatwine_core::io::pyfurnace_pk::UnpairedKlClass;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::model::helixfit::duplex_rests;

/// Every site distance the fixture claims, measured off the written file rather than the
/// in-memory plan: a generator that writes something other than what it placed is the
/// failure this guards.
fn measured(f: &Fixture) -> (Vec<f64>, Vec<f64>) {
    let conf = eb::read_configuration(&f.dat).expect("the written dat reads");
    assert_eq!(conf.n(), f.n_nt, "the dat carries a different nucleotide count");
    let pos = conf.pos_nm();
    let d = |i: usize, j: usize| {
        let (a, b) = (pos.row(i), pos.row(j));
        norm(sub(a, b))
    };
    let rungs = f.pairs.iter().map(|&(i, j)| d(i, j)).collect();
    let steps = (0..f.n_nt - 1).map(|i| d(i, i + 1)).collect();
    (rungs, steps)
}

#[test]
fn every_declared_pair_rests_at_the_models_own_a_form_rung() {
    let f = two_loops("selfcheck-rungs", Declare::Both);
    let want = duplex_rests(HelixParams::default()).rung_nm;
    let (rungs, _) = measured(&f);
    assert!(!rungs.is_empty(), "a design declares pairs");
    for (n, r) in rungs.iter().enumerate() {
        assert!((r - want).abs() < 1e-12, "pair {n} rests at {r}, not the ideal {want}");
    }
}

#[test]
fn every_covalent_step_is_a_strand_step_but_the_one_that_crosses_between_helices() {
    let f = two_loops("selfcheck-steps", Declare::Both);
    let step = strand_step_nm(HelixParams::default());
    let (_, steps) = measured(&f);
    let long: Vec<(usize, f64)> = steps
        .iter()
        .enumerate()
        .filter(|(_, &s)| (s - step).abs() > 1e-9)
        .map(|(i, &s)| (i, s))
        .collect();
    assert_eq!(long.len(), 1, "exactly one step leaves its helix: {long:?}");
    let (_, crossing) = long[0];
    // The crossing step is a crossover's length, so no edge class rests on round-off and
    // the chain nowhere takes a step no backbone takes.
    assert!(
        (crossing - CROSSOVER_REST_NM).abs() < 0.1,
        "the crossing step is {crossing} nm, not about a crossover rest {CROSSOVER_REST_NM}"
    );
}

#[test]
fn the_two_helices_stay_a_closest_approach_apart() {
    let f = two_loops("selfcheck-clash", Declare::Both);
    let conf = eb::read_configuration(&f.dat).expect("dat");
    let pos = conf.pos_nm();
    // Sites four or more apart along the chain and not a declared pair: nothing else is
    // free to approach.
    let paired: std::collections::HashSet<(usize, usize)> = f.pairs.iter().copied().collect();
    let mut worst = f64::MAX;
    for i in 0..f.n_nt {
        for j in i + 4..f.n_nt {
            if paired.contains(&(i, j)) {
                continue;
            }
            worst = worst.min(norm(sub(pos.row(i), pos.row(j))));
        }
    }
    assert!(worst > 0.45, "two sites approach to {worst} nm, which is a hard clash");
}

#[test]
fn the_design_builds_and_both_loops_are_closed_and_caged() {
    let f = two_loops("selfcheck-build", Declare::Both);
    let case = build_case(&f.dat, &f.forces, &f.txt, &CaseOptions::new())
        .expect("the fixture design must build");
    assert_eq!(case.kissing_loops.len(), 2, "two declared loops");
    assert!(case.unpaired_loops.is_empty(), "both entries declare both halves");
    assert!(case.open_loops.is_empty(), "the loops are built closed");
    let mut caged = case.cage.caged.clone();
    caged.sort();
    assert_eq!(caged, f.keys, "both loops take a cage");
    assert_eq!(case.segments.len(), 2, "one stack per helix");
}

#[test]
fn a_half_declared_entry_keeps_the_partner_the_dot_bracket_gives_it() {
    let f = two_loops("selfcheck-half", Declare::HalfFirst);
    let pkf = pk::read_pseudoknots(&f.txt).expect("txt");
    assert_eq!(pkf.kissing_loops.len(), 1, "one entry still declares both halves");
    assert_eq!(pkf.incomplete.len(), 1, "and one is half-declared");
    let case = build_case(&f.dat, &f.forces, &f.txt, &CaseOptions::new())
        .expect("a half-declared entry must not block the build");
    let u = &case.unpaired_loops[0];
    assert_eq!(u.key, f.first_key());
    assert_eq!(u.range, Some(f.first_range()));
    assert_eq!(u.class, UnpairedKlClass::PartnerInStructure, "the brackets are intact");
}

#[test]
fn removing_the_brackets_makes_the_same_entry_point_out_of_the_design() {
    let f = two_loops("selfcheck-external", Declare::HalfFirstExternal);
    let (lo, hi) = f.first_range();
    assert!(
        f.structure.chars().skip(lo).take(hi - lo + 1).all(|c| c == '.'),
        "the declared range must carry no bracket"
    );
    let case = build_case(&f.dat, &f.forces, &f.txt, &CaseOptions::new())
        .expect("an externally pointing entry must not block the build");
    let u = &case.unpaired_loops[0];
    assert_eq!(u.class, UnpairedKlClass::External, "the range has no partner anywhere");
}

#[test]
fn the_generator_is_deterministic() {
    let a = two_loops("selfcheck-det-a", Declare::Both);
    let b = two_loops("selfcheck-det-b", Declare::Both);
    for (x, y) in [(&a.dat, &b.dat), (&a.txt, &b.txt), (&a.forces, &b.forces)] {
        assert_eq!(
            std::fs::read_to_string(x).expect("a"),
            std::fs::read_to_string(y).expect("b"),
            "two runs wrote different files"
        );
    }
}
