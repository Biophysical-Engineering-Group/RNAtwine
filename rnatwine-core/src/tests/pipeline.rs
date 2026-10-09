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

/// Whether any start-up stage ran, by what the fold recorded.
fn ran_a_stage(st: &AssemblyState, out: &FoldResult) -> bool {
    st.rigid_stage.is_some()
        || st.dom_bend.is_some()
        || st.bend_polish.is_some()
        || out.ramp.as_ref().is_some_and(cageramp::RampReport::ran)
        || out.duplex_rest.is_some()
        || !st.curvature_ramp.is_empty()
        || !st.axis_bend_ramp.is_empty()
        || !st.twist_band_ramp.is_empty()
}

#[test]
fn quick_start_hands_the_final_relax_the_model_the_stages_leave() {
    let first = {
        let mut case = two_loops("pipeline-quick-first", false);
        let mut st = AssemblyState::default();
        fold_plain(&mut case, &Flags::adopted(), &mut st, None).expect("relax").pos
    };
    // Without the curl polish and the stall kicks, which follow the final relax and may leave
    // curl on its exact gradient, the model a fold leaves is the one its final relax ran on.
    let run = |tag: &str, quick: bool| {
        let mut case = two_loops(tag, false);
        let mut flags = Flags::adopted();
        flags.quick_start = quick;
        flags.curl_polish = false;
        flags.stall_kicks = 0;
        let mut st = AssemblyState::default();
        let out = fold_plain(&mut case, &flags, &mut st, Some(&first)).expect("relax");
        (case, st, out)
    };
    let (mut full_case, full_st, full_out) = run("pipeline-quick-full", false);
    let (mut quick_case, quick_st, quick_out) = run("pipeline-quick-quick", true);
    assert!(
        ran_a_stage(&full_st, &full_out),
        "the fixture should run a start-up stage, or this test is vacuous"
    );
    assert!(!full_st.quick_start);
    assert!(quick_st.quick_start);
    assert!(!ran_a_stage(&quick_st, &quick_out), "a quick start ran a stage: {quick_st:?}");
    // Its gradient ratio is measured against the built geometry, as after the stages, not
    // against the start it was handed (which is already relaxed).
    let g_built = quick_case.model.energy_gradient_full(&quick_case.pos_built, false, false);
    assert_eq!(quick_out.relax.grad_norm0.to_bits(), g_built.grad_inf().to_bits());
    // So the two final relaxes ran on the same model, bit for bit: energy and gradient.
    for x in [&first, &quick_out.pos] {
        let a = full_case.model.energy_gradient_full(x, false, false);
        let b = quick_case.model.energy_gradient_full(x, false, false);
        assert_eq!(a.energy.to_bits(), b.energy.to_bits(), "{} vs {}", a.energy, b.energy);
        assert!(a.grad.iter().zip(&b.grad).all(|(p, q)| p.to_bits() == q.to_bits()));
    }
}

#[test]
fn quick_start_changes_nothing_from_the_drawing() {
    let run = |tag: &str, quick: bool| {
        let mut case = two_loops(tag, false);
        let mut flags = Flags::adopted();
        flags.quick_start = quick;
        let mut st = AssemblyState::default();
        let out = fold_plain(&mut case, &flags, &mut st, None).expect("relax");
        (st, out)
    };
    let (st0, a) = run("pipeline-quick-inert-a", false);
    let (st1, b) = run("pipeline-quick-inert-b", true);
    assert!(!st1.quick_start, "no start shape: nothing to skip");
    assert_eq!(ran_a_stage(&st0, &a), ran_a_stage(&st1, &b));
    assert_eq!(a.relax.energy.to_bits(), b.relax.energy.to_bits());
    assert!(a
        .pos
        .rows()
        .zip(b.pos.rows())
        .all(|(p, q)| p.iter().zip(q).all(|(u, v)| u.to_bits() == v.to_bits())));
}

#[test]
fn ring_closure_gives_every_copy_the_restraints_any_copy_carries() {
    // Three copies of a three-site chain on a ring; a brace present in copy 1 only, a joint
    // edge from copy 2 to copy 0 only, and a triple in copy 0 only.
    let mut rows = Vec::new();
    for k in 0..3 {
        let th = std::f64::consts::TAU * k as f64 / 3.0;
        let (s, c) = th.sin_cos();
        for p in [[2.0, 0.0, 0.0], [2.5, 0.3, 0.0], [3.0, 0.1, 0.2]] {
            rows.push([c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]);
        }
    }
    let p0 = Positions::from_rows(&rows);
    let chain: Vec<(usize, usize)> =
        (0..3).flat_map(|k| [(3 * k, 3 * k + 1), (3 * k + 1, 3 * k + 2)]).collect();
    let mut m =
        crate::solve::ElasticModel::new(p0, chain, &[10.0], None, vec![], &[], None).unwrap();
    append_struts(&mut m, &[(3, 5), (8, 0)], &[0.9, 1.1], &[5.0, 7.0]);
    m.append_bend_triples(&[(0, 1, 2)], &[2.0]).unwrap();
    let (e, t) = ring_close_restraints(&mut m, 3, 3).unwrap();
    assert_eq!((e, t), (4, 2), "two missing images of each edge, two of the triple");
    let has = |a: usize, b: usize| {
        m.stretch
            .edges
            .iter()
            .filter(|&&(i, j)| (i.min(j), i.max(j)) == (a.min(b), a.max(b)))
            .count()
    };
    for (a, b) in [(0, 2), (3, 5), (6, 8), (2, 3), (5, 6), (8, 0)] {
        assert_eq!(has(a, b), 1, "edge {a}-{b}");
    }
    let again = ring_close_restraints(&mut m, 3, 3).unwrap();
    assert_eq!(again, (0, 0), "a closed set gains nothing");
}
