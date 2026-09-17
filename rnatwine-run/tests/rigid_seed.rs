//! The bounded rigid-body seed on real designs: it may only lower the energy, it spends
//! no more than its budget, the fold's rests are untouched by it, and with the flag off
//! it leaves no trace at all.
//!
//! Registry-gated: prints a SKIP notice when `RNATWINE_DESIGNS` is unset.

use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState, FoldOutcome};
use rnatwine_core::solve::rigid::{self, RIGID_SEED_MAXITER};

mod common;

/// Designs small enough to fold twice inside a test run.
const DESIGNS: [&str; 2] = ["origami_base", "3HT"];

fn case_for(name: &str, flags: &Flags) -> Option<rnatwine_core::model::build::RelaxationCase> {
    let d = common::optional_design(name)?;
    let mut o = CaseOptions::new();
    o.min_kl_bp = Some(flags.min_bp);
    o.kl_template_source = flags.kl_template_source;
    o.kl_weld_motif = flags.kl_weld_motif;
    o.kl_bkl_motif = flags.kl_bkl_motif;
    o.kl_flank_motif = flags.kl_flank_motif;
    o.elastic.crossover_rest_source = flags.crossover_rest_source;
    Some(build_case(&d.dat, &d.forces, &d.txt, &o).expect("builds"))
}

fn fold(
    case: &mut rnatwine_core::model::build::RelaxationCase,
    flags: &Flags,
) -> (pipeline::FoldResult, AssemblyState) {
    let mut st = AssemblyState::default();
    let r = match pipeline::fold_plain_observed(
        case,
        flags,
        &mut st,
        None,
        &mut rnatwine_core::solve::lbfgs::NoObserver,
    )
    .expect("folds")
    {
        FoldOutcome::Completed(r) => *r,
        FoldOutcome::Cancelled { .. } => panic!("no observer, so it cannot cancel"),
    };
    (r, st)
}

/// The handoff contract, on the real energy: no higher than the built energy, inside the
/// budget, and accepted — a refused seed on a design that folds is a defect, not a
/// tolerance.
#[test]
fn the_seed_only_ever_lowers_the_energy_and_stays_inside_its_budget() {
    let mut flags = Flags::adopted();
    flags.rigid_seed = true;
    let mut seen = 0;
    for name in DESIGNS {
        let Some(mut case) = case_for(name, &flags) else { continue };
        seen += 1;
        let (r, st) = fold(&mut case, &flags);
        let s = st.rigid_seed.expect("the flag is on, so the seed ran");
        assert!(s.accepted, "{name}: {}", s.line());
        assert!(s.energy_seed <= s.energy_built, "{name}: {}", s.line());
        assert!(s.n_iter <= s.maxiter, "{name}: {}", s.line());
        assert_eq!(s.maxiter, RIGID_SEED_MAXITER, "{name}: the default budget");
        assert!(s.n_body > 0, "{name}: a design of helical stacks has bodies: {}", s.line());
        // The energy the report names is this model's at the built geometry, so the pair
        // is comparable rather than two different functions.
        let e0 = case.model.energy_gradient_full(&case.pos_built, false, false).energy;
        assert_eq!(s.energy_built.to_bits(), e0.to_bits(), "{name}");
        println!(
            "{name}: seed {} | fold E {:.6} grad ratio {:.2e} [{}] {} iter",
            s.line(),
            r.relax.energy,
            r.relax.grad_ratio(),
            r.relax.termination_label(),
            r.relax.n_iter
        );
    }
    if seen == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the rigid-seed handoff check"));
    }
}

/// The seed supplies coordinates and nothing else: the fold's stretch rests after a
/// seeded fold are bit-for-bit the rests of an unseeded one.
#[test]
fn the_seed_does_not_move_a_single_rest() {
    let mut on = Flags::adopted();
    on.rigid_seed = true;
    let off = Flags::adopted();
    let mut seen = 0;
    for name in DESIGNS {
        let (Some(mut a), Some(mut b)) = (case_for(name, &off), case_for(name, &on)) else {
            continue;
        };
        seen += 1;
        fold(&mut a, &off);
        fold(&mut b, &on);
        let (ra, rb) = (&a.model.stretch.rest_len, &b.model.stretch.rest_len);
        assert_eq!(ra.len(), rb.len(), "{name}");
        for (i, (x, y)) in ra.iter().zip(rb.iter()).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "{name}: rest {i} moved, {x} vs {y}");
        }
    }
    if seen == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the rigid-seed rest check"));
    }
}

/// With the flag off there is no seed and no report, and the fold is the one the flag
/// was added beside — checked on the coordinates, not on the absence of a log line.
#[test]
fn without_the_flag_there_is_no_seed_and_the_coordinates_are_unchanged() {
    let off = Flags::adopted();
    let mut off2 = off.clone();
    // A budget the seed never reads, since the flag that reads it is off.
    off2.rigid_seed_maxiter = 1000;
    let Some(mut a) = case_for("origami_base", &off) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the rigid-seed off check"));
        return;
    };
    let mut b = case_for("origami_base", &off2).expect("the same design builds twice");
    let (ra, sa) = fold(&mut a, &off);
    let (rb, sb) = fold(&mut b, &off2);
    assert!(sa.rigid_seed.is_none() && sb.rigid_seed.is_none());
    assert_eq!(ra.relax.energy.to_bits(), rb.relax.energy.to_bits());
    for i in 0..ra.pos.len() {
        for c in 0..3 {
            assert_eq!(ra.pos.row(i)[c].to_bits(), rb.pos.row(i)[c].to_bits(), "vertex {i}");
        }
    }
}

/// `merge_stacked` changes the body count and nothing else about what is free, and both
/// settings satisfy the handoff contract.
#[test]
fn merging_adjacent_stacks_changes_the_body_count_not_the_free_set() {
    let mut split = Flags::adopted();
    split.rigid_seed = true;
    let mut merged = split.clone();
    merged.rigid_seed_merge_stacked = true;
    let mut seen = 0;
    for name in DESIGNS {
        let (Some(mut a), Some(mut b)) = (case_for(name, &split), case_for(name, &merged)) else {
            continue;
        };
        seen += 1;
        let sa = fold(&mut a, &split).1.rigid_seed.expect("ran");
        let sb = fold(&mut b, &merged).1.rigid_seed.expect("ran");
        assert!(sb.n_body <= sa.n_body, "{name}: merging cannot add bodies");
        assert_eq!(sa.n_free, sb.n_free, "{name}: merging moves bodies, not the free set");
        assert!(sa.accepted && sb.accepted, "{name}: {} / {}", sa.line(), sb.line());
        println!("{name}: bodies {} split, {} merged, {} free nt", sa.n_body, sb.n_body, sa.n_free);
    }
    if seen == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the rigid-seed merge check"));
    }
}

/// A larger budget cannot hand on a worse pose than a smaller one.
#[test]
fn a_larger_budget_never_hands_on_a_higher_energy() {
    let mut small = Flags::adopted();
    small.rigid_seed = true;
    small.rigid_seed_maxiter = 5;
    let mut large = small.clone();
    large.rigid_seed_maxiter = 250;
    let Some(mut a) = case_for("3HT", &small) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the rigid-seed budget check"));
        return;
    };
    let mut b = case_for("3HT", &large).expect("the same design builds twice");
    let sa = fold(&mut a, &small).1.rigid_seed.expect("ran");
    let sb = fold(&mut b, &large).1.rigid_seed.expect("ran");
    assert_eq!(sa.n_iter, 5, "{}", sa.line());
    assert!(sb.n_iter >= sa.n_iter, "{} then {}", sa.line(), sb.line());
    assert!(sb.energy_seed <= sa.energy_seed, "{} then {}", sa.line(), sb.line());
    // Same case, so the built energy is the same number either way.
    assert_eq!(sa.energy_built.to_bits(), sb.energy_built.to_bits());
}

/// The module's own default budget is what the flag default carries, so a run that says
/// nothing about the budget is the run this constant describes.
#[test]
fn the_flag_default_is_the_modules_budget() {
    assert_eq!(Flags::default().rigid_seed_maxiter, rigid::RIGID_SEED_MAXITER);
    assert!(!Flags::default().rigid_seed);
    assert!(!Flags::adopted().rigid_seed);
}
