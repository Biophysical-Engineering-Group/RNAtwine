use super::*;
use crate::model::build::{build_case, CaseOptions};
use rnatwine_fixture as fixture;

#[test]
fn the_plain_routes_truss_scale_is_the_default_not_one() {
    // `fold`'s None resolves to K_STACK_SCALE_DEFAULT, which is what reaches
    // build_solve_model — NOT the staged route's 1.0.
    assert!((K_STACK_SCALE_DEFAULT - 0.25).abs() < 1e-15);
    assert!((K_STACK_SCALE_DEFAULT - crate::units::K_STACK_SCALE).abs() < 1e-15);
    assert!((crate::units::K_STACK_SCALE_LEGACY - 1.0 / 30.0).abs() < 1e-15);
    assert!((Flags::default().k_stack_scale - K_STACK_SCALE_DEFAULT).abs() < 1e-15);
    assert!((K_STACK_SCALE_STAGED - 1.0).abs() < f64::EPSILON);
}

#[test]
fn is_close_matches_numpys_relative_only_semantics() {
    // rtol-only: atol is 0, and the asymmetry (rtol multiplies |b|, not |a|) is real.
    assert!(close_rel(459.5, 459.5, 0.02));
    assert!(close_rel(919.0 * 1.01, 919.0, 0.02));
    assert!(!close_rel(919.0 * 1.03, 919.0, 0.02));
    assert!(!close_rel(459.5, crate::units::K_STACK, 0.05));
}

/// The two-loop fixture, with its first loop's role opening it when `open`.
fn two_loops(tag: &str, open: bool) -> RelaxationCase {
    let f = fixture::two_loops(tag, fixture::Declare::Both);
    let mut o = CaseOptions::new();
    if open {
        o.skip_kl_keys = vec![f.first_key().to_string()];
    }
    build_case(&f.dat, &f.forces, &f.txt, &o).expect("build")
}

fn bend_sites_after_build(mut case: RelaxationCase) -> usize {
    let mut st = AssemblyState::default();
    build_solve_model(&mut case, &Flags::adopted(), &mut st).expect("solve model");
    st.n_bend_balance
}

#[test]
fn a_loop_left_open_is_not_a_closing_loop() {
    let closed = two_loops("pipeline-closing-closed", false);
    let open = two_loops("pipeline-closing-open", true);
    assert_eq!(closed.closing_loops().len(), closed.kissing_loops.len());
    let key = open.unrestrained_loops.keys().next().expect("the opened loop").clone();
    let kept: Vec<String> = open.closing_loops().into_iter().map(|k| k.key).collect();
    assert_eq!(kept.len(), open.kissing_loops.len() - 1);
    assert!(!kept.contains(&key));
}

#[test]
fn a_loop_left_open_gets_no_bend_balance_across_it() {
    let closed = two_loops("pipeline-bend-closed", false);
    let open = two_loops("pipeline-bend-open", true);
    let key = open.unrestrained_loops.keys().next().expect("the opened loop").clone();
    let lp = closed.kissing_loops.iter().find(|k| k.key == key).expect("the loop").clone();
    let its_own =
        bb::bend_sites(&closed.pos_built, &closed.pairs, &[lp], &closed.segments, bb::NSTEP).len();
    assert!(its_own > 0, "the fixture's loop should carry a bend-balance site when closed");
    assert_eq!(bend_sites_after_build(open), bend_sites_after_build(closed) - its_own);
}

#[test]
fn a_loop_left_open_adds_no_capsule_pseudo_segment() {
    let (closed, open) =
        (two_loops("pipeline-cap-closed", false), two_loops("pipeline-cap-open", true));
    let min_bp = Flags::adopted().min_bp;
    let (pc, _) = capsule_segments(&closed, &closed.pos_built, min_bp);
    let (po, _) = capsule_segments(&open, &open.pos_built, min_bp);
    assert_eq!(pc.len(), closed.segments.len() + closed.kissing_loops.len());
    assert_eq!(po.len(), open.segments.len() + open.kissing_loops.len() - 1);
    let key = open.unrestrained_loops.keys().next().expect("the opened loop");
    let lp = open.kissing_loops.iter().find(|k| &k.key == key).expect("the loop");
    assert!(
        !po.iter().any(|s| s == &lp.pairs),
        "the open loop's pairs are still a capsule segment"
    );
}

#[test]
fn a_relax_leaves_an_open_loop_s_halves_where_the_layout_puts_them() {
    // One loop declared across the two helices, drawn open, and left open by its role.
    let f = fixture::one_open_loop("pipeline-open-relax");
    let mut o = CaseOptions::new();
    o.skip_kl_keys = vec![f.first_key().to_string()];
    let mut case = build_case(&f.dat, &f.forces, &f.txt, &o).expect("build");
    let lp = case.kissing_loops.iter().find(|k| k.key == f.first_key()).expect("the loop").clone();
    assert!(case.unrestrained_loops.contains_key(&lp.key));
    let centroid = |p: &Positions, r: (usize, usize)| {
        let n = (r.1 - r.0 + 1) as f64;
        let mut c = [0.0; 3];
        for i in r.0..=r.1 {
            let q = p.row(i);
            for k in 0..3 {
                c[k] += q[k] / n;
            }
        }
        c
    };
    let gap = |p: &Positions| {
        let (a, b) = (centroid(p, lp.fwd_range), centroid(p, lp.rev_range));
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    };
    let before = gap(&case.pos_built);
    let mut st = AssemblyState::default();
    let out = fold_plain(&mut case, &Flags::adopted(), &mut st, None).expect("relax");
    let after = gap(&out.pos);
    // Nothing joins the halves: the gap may change with the layout, not collapse toward
    // the loop's formed distance.
    assert!(
        after > 0.9 * before,
        "the open loop's halves closed from {before:.2} to {after:.2} nm"
    );
}
