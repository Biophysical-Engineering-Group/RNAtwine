use super::*;
use crate::model::build::{build_case, CaseOptions};
use rnatwine_fixture as fixture;

#[test]
fn the_plain_routes_truss_scale_is_the_default_not_one() {
    // `fold`'s None resolves to K_STACK_SCALE_DEFAULT, which is what reaches
    // build_solve_model — NOT the staged route's 1.0.
    assert!((K_STACK_SCALE_DEFAULT - 4.0).abs() < 1e-15);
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
    let min_bp = MIN_BP;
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
    st.dom_bend.is_some()
        || out.ramp.as_ref().is_some_and(cageramp::RampReport::ran)
        || out.duplex_rest.is_some()
        || !st.axis_bend_ramp.is_empty()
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

/// One duplex of `m` ideal pairs whose two strands run on past its ends as `n`-nucleotide
/// sticky ends, drawn as continuations of the helix: `R` on strand X's 3' end at the right and
/// `L` on strand Y's 3' end at the left. `R` and `L` are complementary, so copy 0's `R` and copy
/// 1's `L` pair as one straight duplex with a nick at each end. Strand X is `0..m + n`, strand
/// Y `m + n..2(m + n)`; `R` is X's last `n`, `L` is Y's last `n`.
fn sticky_end_tile(m: usize, n: usize) -> crate::model::build::CaseInputs {
    use crate::model::helixfit::{ideal_duplex, HelixParams};
    let (a, b) = ideal_duplex(2 * n + m, HelixParams::default()).expect("ideal duplex");
    let lx = m + n;
    // X: the helix then R; Y: the helix from the right end, then L past the left end.
    let mut rows: Vec<[f64; 3]> = (n..2 * n + m).map(|k| a[k]).collect();
    let mut partner: Vec<[f64; 3]> = (n..2 * n + m).map(|k| b[k]).collect();
    rows.extend((0..n + m).rev().map(|k| b[k]));
    partner.extend((0..n + m).rev().map(|k| a[k]));
    let unit = |v: [f64; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let inv = 1.0 / crate::units::OXU_TO_NM;
    let com: Vec<[f64; 3]> = rows.iter().map(|r| [r[0] * inv, r[1] * inv, r[2] * inv]).collect();
    let a1: Vec<[f64; 3]> =
        rows.iter().zip(&partner).map(|(r, q)| unit([q[0] - r[0], q[1] - r[1], 0.0])).collect();
    let a3: Vec<[f64; 3]> =
        (0..2 * lx).map(|i| if i < lx { [0.0, 0.0, 1.0] } else { [0.0, 0.0, -1.0] }).collect();
    let conf = crate::io::elastic_build::Configuration {
        com: Positions::from_rows(&com),
        a1: Positions::from_rows(&a1),
        a3: Positions::from_rows(&a3),
        box_size: [200.0, 200.0, 200.0],
        time: 0.0,
    };
    let pairs: Vec<(usize, usize)> = (0..m).map(|i| (i, lx + m - 1 - i)).collect();
    let r: String = "GACUGAAGCUAC".chars().take(n).collect();
    let l: String = r
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'U',
            'U' => 'A',
            'G' => 'C',
            _ => 'G',
        })
        .collect();
    let seq = format!("{}{r}{}{l}", "A".repeat(m), "U".repeat(m));
    let structure = format!("{}{}{}{}", "(".repeat(m), ".".repeat(n), ")".repeat(m), ".".repeat(n));
    let mut pkf = crate::io::pyfurnace_pk::PseudoknotFile {
        sequence: Some(seq),
        structure: Some(structure),
        ..Default::default()
    };
    for (key, lo) in [("R", m), ("L", lx + m)] {
        pkf.incomplete.push((
            key.to_string(),
            crate::io::pyfurnace_pk::RawPkEntry {
                ind_fwd: vec![(lo, lo + n - 1)],
                e: Some(-8.0),
                ..Default::default()
            },
        ));
    }
    crate::model::build::CaseInputs {
        conf,
        pairs,
        pkf,
        strands: crate::model::Strands::from_lengths(
            &[lx, lx],
            crate::model::StrandSource::Topology,
        )
        .expect("strands"),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
        junction_kept: Vec::new(),
    }
}

/// Two copies of [`sticky_end_tile`], copy 0's `R` joined to copy 1's `L` on the duplex register.
fn sticky_end_dimer(m: usize, n: usize) -> Result<RelaxationCase> {
    sticky_end_dimer_with(m, n, &CaseOptions::new())
}

/// [`sticky_end_dimer`] built under `opts`.
fn sticky_end_dimer_with(m: usize, n: usize, opts: &CaseOptions) -> Result<RelaxationCase> {
    use crate::model::assembly::{AssemblySpec, Join, JoinSite, PlacementOptions};
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "R".into() },
            b: JoinSite { copy: 1, site: "L".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let popts = PlacementOptions { join_duplex: true, ..Default::default() };
    crate::model::build::build_case_assembled(&sticky_end_tile(m, n), &spec, opts, popts)
}

#[test]
fn a_nine_bp_sticky_end_join_builds_on_an_a_form_duplex_of_its_own_length() {
    let case = sticky_end_dimer(10, 9).expect("a 9-bp sticky end builds");
    let key = "R#0->L#1";
    let join = case.kissing_loops.iter().find(|k| k.key == key).expect("the join");
    assert_eq!(join.pairs.len(), 9);
    let refs = case.kl_motif.as_ref().expect("motif references").for_loop(key);
    assert_eq!(refs.source, crate::model::duplex_join::SOURCE);
    assert_eq!(refs.register_template.len(), 18);
    // The seven-pair entry of the library is a kissing loop's; a 7-bp sticky end takes the duplex.
    let seven = sticky_end_dimer(10, 7).expect("a 7-bp sticky end builds");
    let r7 = seven.kl_motif.as_ref().expect("refs").for_loop(key);
    assert_eq!(r7.source, crate::model::duplex_join::SOURCE);
}

#[test]
fn a_relaxed_sticky_end_join_sits_at_a_form_rest_at_seven_and_nine_bp() {
    let key = "R#0->L#1";
    let rung = crate::model::helixfit::duplex_rests(crate::model::helixfit::HelixParams::default())
        .rung_nm;
    for n in [7, 9] {
        let mut case = sticky_end_dimer(10, n).expect("build");
        let join = case.kissing_loops.iter().find(|k| k.key == key).expect("the join").clone();
        let refs = crate::model::duplex_join::refs(n).expect("refs");
        let mut st = AssemblyState::default();
        let out = fold_plain(&mut case, &Flags::adopted(), &mut st, None).expect("relax");
        for &(i, j) in &join.pairs {
            let d = out.pos.dist(i, j);
            assert!((d - rung).abs() < 0.01, "{n} bp: pair {i}:{j} at {d:.4} nm");
        }
        let err = crate::model::kissing_loop::twist_error_with(
            &out.pos,
            &join.pairs,
            &refs.twist_profile_deg,
        );
        assert!(err < 1.0, "{n} bp: twist error {err:.3} deg");
    }
}

/// `pos` with copy 1 (`l..2l`) turned by `deg` about the x axis through `about` and shifted by
/// `shift`, nm: a rigid move of one copy against the other.
fn move_copy_1(pos: &Positions, l: usize, deg: f64, about: [f64; 3], shift: [f64; 3]) -> Positions {
    let (s, c) = deg.to_radians().sin_cos();
    let rows: Vec<[f64; 3]> = (0..pos.len())
        .map(|i| {
            let p = pos.row(i);
            if i < l {
                return p;
            }
            let v = [p[0] - about[0], p[1] - about[1], p[2] - about[2]];
            let r = [v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]];
            [r[0] + about[0] + shift[0], r[1] + about[1] + shift[1], r[2] + about[2] + shift[2]]
        })
        .collect();
    Positions::from_rows(&rows)
}

#[test]
fn a_duplex_joint_meets_its_two_stems_and_is_read_seated_when_it_starts_apart() {
    let case = sticky_end_dimer(10, 6).expect("build");
    let l = case.assembly.as_ref().expect("an assembly").design_nt();
    let p0 = case.pos_built.clone();
    let js = joint_stack(&case, &p0, &[]).expect("a duplex joint");
    assert_eq!(js.joints.len(), 1);
    assert_eq!(js.seams.len(), 2, "one seam at each nick");
    let (plain, framed) = js.runs(&p0);
    assert!(plain.is_empty());
    assert_eq!(framed.len(), 1);
    assert_eq!(framed[0].0.len(), 10 + 6 + 10, "helix, joint and helix are one run");
    // Seated in the build: the frame is the build itself.
    assert_eq!(framed[0].1, p0);
    // Copy 1 moved away: the seams are found all the same, and read with copy 1 seated again.
    let apart = move_copy_1(&p0, l, 40.0, [0.0, 0.0, 3.0], [2.0, -1.0, 4.0]);
    let js2 = joint_stack(&case, &apart, &[]).expect("still a joint");
    assert_eq!(js2.seams.len(), 2);
    let (_, framed2) = js2.runs(&apart);
    let f = &framed2[0].1;
    let worst = (0..p0.len())
        .map(|i| crate::geom::norm(crate::geom::sub(f.row(i), p0.row(i))))
        .fold(0.0_f64, f64::max);
    assert!(worst < 1e-6, "copy 1 reseated within {worst:.2e} nm");
}

/// [`sticky_end_dimer`] with the sticky end written as two adjacent half-site joins, `Ra`/`Lb`
/// (`cut` pairs) and `Rb`/`La` (the rest), declared in reverse order.
fn sticky_end_split_dimer(m: usize, n: usize, cut: usize) -> RelaxationCase {
    use crate::model::assembly::{AssemblySpec, Join, JoinSite, PlacementOptions};
    let lx = m + n;
    let mut tile = sticky_end_tile(m, n);
    let site = |lo: usize, len: usize| crate::io::pyfurnace_pk::RawPkEntry {
        ind_fwd: vec![(lo, lo + len - 1)],
        e: Some(-8.0),
        ..Default::default()
    };
    // R[k] pairs L[n - 1 - k]: R's first `cut` with L's last `cut`, R's rest with L's first.
    tile.pkf.incomplete = vec![
        ("Ra".to_string(), site(m, cut)),
        ("Rb".to_string(), site(m + cut, n - cut)),
        ("La".to_string(), site(lx + m, n - cut)),
        ("Lb".to_string(), site(lx + m + n - cut, cut)),
    ];
    let join = |a: &str, b: &str| Join {
        a: JoinSite { copy: 0, site: a.into() },
        b: JoinSite { copy: 1, site: b.into() },
    };
    let spec = AssemblySpec {
        copies: 2,
        // Written in the other order on purpose: the joint is read in strand order.
        joins: vec![join("Rb", "La"), join("Ra", "Lb")],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let popts = PlacementOptions { join_duplex: true, ..Default::default() };
    crate::model::build::build_case_assembled(&tile, &spec, &CaseOptions::new(), popts)
        .expect("the split sticky end builds")
}

#[test]
fn a_sticky_end_written_as_two_half_site_joins_stacks_as_the_one_written_whole() {
    // A sticky end declared as two adjacent half-site joins (the split nanotube tiles: the motif
    // library refuses joins over 7 bp) is one duplex, so one joint: the joint pairs, segments and
    // seams of the sticky end written as one join. Each half keeps a cage of its own, so the
    // energies of the two wordings are not compared here.
    let (m, n, cut) = (10, 7, 4);
    let whole = sticky_end_dimer(m, n).expect("build");
    let split = sticky_end_split_dimer(m, n, cut);
    assert_eq!(split.kissing_loops.len(), 2, "two joins as written");
    let a = joint_stack(&whole, &whole.pos_built, &[]).expect("whole: a joint");
    let b = joint_stack(&split, &split.pos_built, &[]).expect("split: a joint");
    assert_eq!(b.joints.len(), 1, "two halves, one joint");
    assert_eq!(b.joints[0].key, "Ra#0->Lb#1+Rb#0->La#1");
    assert_eq!(a.joints[0].fwd, b.joints[0].fwd);
    assert_eq!(a.joints[0].rev, b.joints[0].rev);
    assert_eq!(a.pairs(), b.pairs());
    assert_eq!(a.segments, b.segments);
    let seams = |js: &JointStack| {
        js.seams.iter().map(|s| (s.lo, s.hi, s.p1, s.p2, s.continuous_0)).collect::<Vec<_>>()
    };
    assert_eq!(seams(&a), seams(&b));
    assert_eq!(seams(&b).len(), 2, "a seam at each nick, none between the halves");
    // The solve model stacks the same joint seams.
    let flags = Flags::adopted();
    let mut counts = Vec::new();
    for mut case in [whole, split] {
        let mut st = AssemblyState::default();
        build_solve_model(&mut case, &flags, &mut st).expect("solve model");
        counts.push((st.n_seam_stack_joint, st.n_seam_stack_edges, st.n_seam_stack_bends));
    }
    assert_eq!(counts[0], counts[1]);
    assert_eq!(counts[0].0, 2);
}

#[test]
fn a_sticky_end_written_as_two_half_site_joins_is_capsuled_as_the_one_written_whole() {
    // The capsule term covers a closing loop with a helix pseudo-segment only from `min_bp`
    // pairs on; a sticky end written as 4 + 3 half-site joins is one duplex, so it takes the one
    // pseudo-segment and the one set of join floors that the 7-bp join written whole takes.
    // A single join is read as declared (the merge leaves it as it is).
    let (m, n, cut) = (10, 7, 4);
    let whole = sticky_end_dimer(m, n).expect("build");
    let split = sticky_end_split_dimer(m, n, cut);
    let (sw, ss) = (
        capsule_segments(&whole, &whole.pos_built, MIN_BP),
        capsule_segments(&split, &split.pos_built, MIN_BP),
    );
    assert_eq!(sw.0, ss.0, "the same capsule segments, pseudo-segments included");
    let declared: Vec<Vec<(usize, usize)>> =
        whole.closing_loops().iter().map(|k| k.pairs.clone()).collect();
    assert_eq!(
        sw.0,
        crate::solve::capsule::segments_with_closable_loops(&whole.segments, &declared, MIN_BP),
        "a single join as declared"
    );
    assert_eq!(sw.0.len(), whole.segments.len() + 1, "the 7-bp join is covered");
    let radius = crate::solve::capsule::HELIX_RADIUS_NM;
    let (tw, _) = capsule_term(&whole, &whole.pos_built, radius);
    let (ts, _) = capsule_term(&split, &split.pos_built, radius);
    assert_eq!(tw.data.pairs, ts.data.pairs);
    assert_eq!(
        (tw.n_join_contacts, tw.n_seated_between_copies),
        (ts.n_join_contacts, ts.n_seated_between_copies),
        "the same join floors"
    );
    assert_eq!(tw.rest, ts.rest);
}

#[test]
fn a_join_the_phase_gate_reads_open_is_left_unstacked_until_it_forms() {
    // Where the solve starts with copy 1 swung off the join, the gate gives the join rungs only,
    // and its stack records wait with its cage; seated, the same join is stacked.
    let seated = sticky_end_dimer(10, 6).expect("build");
    let l = seated.assembly.as_ref().expect("an assembly").design_nt();
    let apart = move_copy_1(&seated.pos_built, l, 40.0, [0.0, 0.0, 3.0], [2.0, -1.0, 4.0]);
    let opts = CaseOptions { phase_gate_at: Some(apart), ..CaseOptions::new() };
    let open = sticky_end_dimer_with(10, 6, &opts).expect("build");
    assert!(open.phase_free_loops.contains_key("R#0->L#1"), "the gate reads the join open");
    assert!(joint_stack(&open, &open.pos_built, &[]).is_none(), "an open join is not stacked");
    assert!(joint_stack(&seated, &seated.pos_built, &[]).is_some(), "a seated join is");
}

#[test]
fn a_two_copy_duplex_join_is_stacked_as_the_same_duplex_drawn_in_one_design() {
    use crate::model::assembly::{replicate, AssemblySpec, Join, JoinSite, PlacementOptions};
    use crate::solve::term::Term;
    let (m, n) = (10, 6);
    let mut joined = sticky_end_dimer(m, n).expect("the assembly");
    // The same coordinates and pairs as one design: the sticky ends are an ordinary stem with
    // a nick at each end, and no kissing loop.
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "R".into() },
            b: JoinSite { copy: 1, site: "L".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let popts = PlacementOptions { join_duplex: true, ..Default::default() };
    let (mut one, _) = replicate(&sticky_end_tile(m, n), &spec, popts).expect("replicate");
    one.pkf.kissing_loops.clear();
    one.pkf.incomplete.clear();
    one.pkf.structure = None;
    one.unstacked_loops.clear();
    let mut drawn = build_case(&one, &CaseOptions::new());
    fn build_case(i: &crate::model::build::CaseInputs, o: &CaseOptions) -> RelaxationCase {
        crate::model::build::build_case_from(i, o).expect("one design")
    }
    assert_eq!(drawn.pos_built, joined.pos_built, "the same coordinates");
    // The twist records compared at one uniform stiffness: the torsional complement sets each
    // step's from the whole truss, and the joined copies' truss also carries the kissing-loop
    // join's restraints, which the drawn duplex has none of.
    let flags = Flags { twist_complement_k: 0.0, ..Flags::adopted() };
    let (mut sa, mut sb) = (AssemblyState::default(), AssemblyState::default());
    build_solve_model(&mut joined, &flags, &mut sa).expect("solve model");
    build_solve_model(&mut drawn, &flags, &mut sb).expect("solve model");
    assert_eq!(sa.n_seam_stack_joint, 2);
    assert_eq!(sb.n_seam_stack, 2, "the drawn duplex's two nicks are design seams");
    // Copy 1 turned and tilted against copy 0, so every record across the nicks is loaded.
    let l = joined.assembly.as_ref().expect("plan").design_nt();
    let pos = move_copy_1(&joined.pos_built, l, 4.0, [0.0, 0.3, 4.0], [0.02, -0.03, 0.01]);
    let energy = |t: &mut dyn Term| {
        let mut g = vec![0.0; 3 * pos.len()];
        t.energy_gradient(&pos, &mut g)
    };
    let mut ta = joined.model.terms.twist.clone().expect("twist");
    let mut tb = drawn.model.terms.twist.clone().expect("twist");
    let (ea, eb) = (energy(&mut ta), energy(&mut tb));
    assert!(eb > 1e-3, "the perturbation loads the twist across the nicks ({eb:.3e})");
    assert!((ea - eb).abs() <= 1e-9 * eb.abs(), "twist {ea} against {eb}");
    let mut aa = joined.model.terms.axis_bend.clone().expect("axis bend");
    let mut ab = drawn.model.terms.axis_bend.clone().expect("axis bend");
    let (ea, eb) = (energy(&mut aa), energy(&mut ab));
    assert!(eb > 1e-6, "the perturbation loads the axis bend ({eb:.3e})");
    assert!((ea - eb).abs() <= 1e-9 * eb.abs(), "axis bend {ea} against {eb}");
    // The stack diagonals and bend triples across each nick, with their rests and stiffnesses.
    let seams = stk::coaxial_seams(
        &drawn.pos_built,
        &drawn.segments,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    );
    let edge = |c: &RelaxationCase, u: usize, v: usize| {
        let st = &c.model.stretch;
        let k = st.edges.iter().position(|&(a, b)| (a.min(b), a.max(b)) == (u.min(v), u.max(v)));
        k.map(|k| (st.rest_len[k], st.k_edge[k]))
    };
    for sm in &seams {
        for (u, v) in [(sm.p1.0, sm.p2.1), (sm.p2.0, sm.p1.1)] {
            let (a, b) = (edge(&joined, u, v), edge(&drawn, u, v));
            assert!(a.is_some() && a == b, "diagonal {u}-{v}: {a:?} against {b:?}");
        }
    }
    let triple = |c: &RelaxationCase, t: (usize, usize, usize)| {
        let b = &c.model.bend;
        b.triples.iter().position(|&x| x == t).map(|k| (b.rest_angle[k], b.l_avg[k], b.k_bend[k]))
    };
    for t in stk::seam_bend_triples(&seams, &drawn.segments) {
        let (a, b) = (triple(&joined, t), triple(&drawn, t));
        assert!(a.is_some() && a == b, "triple {t:?}: {a:?} against {b:?}");
    }
}

#[test]
fn a_step_across_a_stack_of_two_helices_is_complemented_to_the_stiffness_measured_there() {
    // A sticky-end join's two nicks are stacks of two helices; every other step is a duplex's.
    let off = Flags { twist_complement_k: 0.0, ..Flags::adopted() };
    let k_star = Flags::adopted().twist_complement_k;
    let stack = stk::SeamClass::Junction.twist_stiffness();
    let complemented = |with_stacks: bool| {
        let mut case = sticky_end_dimer(10, 6).expect("the assembly");
        build_solve_model(&mut case, &off, &mut AssemblyState::default()).expect("solve model");
        let p0 = case.pos_built.clone();
        let joint = joint_stack(&case, &p0, &[]).expect("a seated join is stacked");
        let stacks = seam_classes(&case, &[], Some(&joint));
        assert_eq!(stacks.len(), 2, "{stacks:?}");
        assert!(stacks.values().all(|&c| c == stk::SeamClass::Junction), "{stacks:?}");
        let gain = case.model.terms.twist.as_ref().expect("twist").k_scale.clone();
        let none = std::collections::HashMap::new();
        let stats = twist_complement(
            &mut case.model,
            &p0,
            Some(&p0),
            k_star,
            None,
            if with_stacks { &stacks } else { &none },
        )
        .expect("the truss factorizes")
        .expect("a twist term");
        let tw = case.model.terms.twist.as_ref().expect("twist");
        let k: Vec<f64> = tw.k_scale.iter().map(|s| s * tw.k).collect();
        (tw.steps.clone(), k, gain, stacks, stats)
    };
    let (steps, k_duplex, gain, stacks, plain) = complemented(false);
    let (_, k_stack, _, _, stats) = complemented(true);
    assert_eq!(plain.stack_steps, [0; 3]);
    assert!(!plain.line().contains("stack of two helices"), "{}", plain.line());
    assert_eq!((stats.stack_steps, stats.stack_stiffer), ([2, 0, 0], 0));
    assert!(stats.line().contains("2 step(s) across a stack of two helices"), "{}", stats.line());
    let mut seen = 0;
    for (i, &(a1, b1, a2, b2)) in steps.iter().enumerate() {
        let (p, q) = ((a1.min(b1), a1.max(b1)), (a2.min(b2), a2.max(b2)));
        if stacks.contains_key(&(p.min(q), p.max(q))) {
            // The truss alone holds less than the stack's stiffness at a nick, so the step's
            // own stiffness falls by the whole difference of the two targets.
            seen += 1;
            let want = (k_star - stack) * gain[i];
            let got = k_duplex[i] - k_stack[i];
            assert!((got - want).abs() < 1e-6 * want, "step {i}: {got} against {want}");
            assert!(k_stack[i] > 0.0 && k_stack[i] < stack * gain[i]);
        } else {
            assert_eq!(k_stack[i], k_duplex[i], "step {i} is a duplex step either way");
        }
    }
    assert_eq!(seen, 2);
}

// ─── a branched kissing loop between copies ─────────────────────────────────

/// The `()` pairs of a dot-bracket, ascending (`[]` is the loop the tile declares).
fn bracket_pairs(structure: &str) -> Vec<(usize, usize)> {
    let mut stack = Vec::new();
    let mut out = Vec::new();
    for (i, c) in structure.chars().enumerate() {
        match c {
            '(' => stack.push(i),
            ')' => out.push((stack.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    out.sort_unstable();
    out
}

/// A tile drawn at `rows`, nm, as a design: `structure` with its loop `K` declared from the
/// `[` half `i` to the `]` half `j` (both on the tile, so a join `K#a -> K#b` pairs copy a's
/// `i` with copy b's `j`), G/C stems, a non-palindromic loop, `strands` long.
fn bkl_tile_inputs(
    structure: &str,
    strands: &[usize],
    rows: &[[f64; 3]],
    i: (usize, usize),
    j: (usize, usize),
) -> crate::model::build::CaseInputs {
    let n = structure.len();
    assert_eq!(rows.len(), n);
    let pairs = bracket_pairs(structure);
    let kl = crate::io::pyfurnace_pk::KissingLoop::from_ranges("K", i, j, -8.5, 1.0);
    let mut partner = vec![None; n];
    for &(a, b) in pairs.iter().chain(&kl.pairs) {
        partner[a] = Some(b);
        partner[b] = Some(a);
    }
    let seq: String = structure
        .chars()
        .enumerate()
        .map(|(x, c)| match c {
            '(' => 'G',
            ')' => 'C',
            '[' => "GACUGA".as_bytes()[x - i.0] as char,
            ']' => "UCAGUC".as_bytes()[x - j.0] as char,
            _ => 'A',
        })
        .collect();
    let unit = |v: [f64; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let inv = 1.0 / crate::units::OXU_TO_NM;
    let com: Vec<[f64; 3]> = rows.iter().map(|r| [r[0] * inv, r[1] * inv, r[2] * inv]).collect();
    let a3: Vec<[f64; 3]> = (0..n)
        .map(|x| {
            if x + 1 < n {
                unit(sub(rows[x + 1], rows[x]))
            } else {
                unit(sub(rows[x], rows[x - 1]))
            }
        })
        .collect();
    let a1: Vec<[f64; 3]> = (0..n)
        .map(|x| {
            let to = partner[x].map_or(crate::linalg::mean(rows), |p| rows[p]);
            let v = sub(to, rows[x]);
            let along = v[0] * a3[x][0] + v[1] * a3[x][1] + v[2] * a3[x][2];
            unit(sub(v, crate::linalg::scale(a3[x], along)))
        })
        .collect();
    let conf = crate::io::elastic_build::Configuration {
        com: Positions::from_rows(&com),
        a1: Positions::from_rows(&a1),
        a3: Positions::from_rows(&a3),
        box_size: [200.0, 200.0, 200.0],
        time: 0.0,
    };
    let pkf = crate::io::pyfurnace_pk::PseudoknotFile {
        kissing_loops: vec![kl],
        sequence: Some(seq),
        structure: Some(structure.to_string()),
        ..Default::default()
    };
    crate::model::build::CaseInputs {
        conf,
        pairs,
        pkf,
        strands: crate::model::Strands::from_lengths(strands, crate::model::StrandSource::Topology)
            .expect("strands"),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
        junction_kept: Vec::new(),
    }
}

/// Continue a stem A-form from its two placed terminal pairs: `out` its pairs from the
/// terminal pair outward, the first two placed.
fn continue_stem(rows: &mut [Option<[f64; 3]>], out: &[(usize, usize)]) {
    use crate::model::helixfit::{ideal_duplex, HelixParams};
    let m = out.len();
    let (a, b) = ideal_duplex(m, HelixParams::default()).expect("ideal duplex");
    // The nucleotide whose strand steps 5'-ward outward takes strand `a`, read from its 3' end.
    let uv = |p: (usize, usize)| if out[1].0 > out[0].0 { (p.1, p.0) } else { p };
    let ((u0, v0), (u1, v1)) = (uv(out[0]), uv(out[1]));
    let src = [a[m - 1], b[m - 1], a[m - 2], b[m - 2]];
    let dst = [u0, v0, u1, v1].map(|x| rows[x].expect("a terminal site"));
    let (r, t) = crate::linalg::rigid_align(&src, &dst);
    let at = |v: [f64; 3]| crate::linalg::add(crate::linalg::mat_vec(&r, v), t);
    for (k, &p) in out.iter().enumerate().skip(2) {
        let (u, v) = uv(p);
        rows[u] = Some(at(a[m - 1 - k]));
        rows[v] = Some(at(b[m - 1 - k]));
    }
}

/// Unpaired nucleotides strictly between `from` and `to`, on an arc bulging `height` nm along
/// `dir` from the chord.
fn arc(rows: &mut [Option<[f64; 3]>], from: usize, to: usize, dir: [f64; 3], height: f64) {
    let (p, q) = (rows[from].expect("placed"), rows[to].expect("placed"));
    let n = to - from;
    for k in 1..n {
        let t = k as f64 / n as f64;
        let h = height * (std::f64::consts::PI * t).sin();
        rows[from + k] = Some(std::array::from_fn(|c| p[c] + (q[c] - p[c]) * t + dir[c] * h));
    }
}

/// A two-strand tile carrying a branched kissing loop's two halves for copies to join. Strand
/// 1 is a hairpin whose loop holds the hairpin half I on stem B; strand 2 the branch, C3
/// continuous with C5 (closed by a four-nucleotide turn) across the bulge half J. Every
/// nucleotide the bKL motif has a site for is drawn on it, the hairpin's in the motif's frame,
/// the branch's displaced by `shift`, nm, so a copy displaced by `-shift` seats its J on the I
/// as the motif does. The stems continue A-form from their two terminal pairs.
fn bkl_branch_tile(
    shift: [f64; 3],
) -> (crate::model::build::CaseInputs, (usize, usize), (usize, usize)) {
    use crate::model::bkl_motif as bklm;
    let st = "((((((..[[[[[[.))))))((((((((((((....))))))]]]]]].))))))";
    let (n1, n) = (21, st.len());
    let (i, j) = ((8, 13), (43, 48));
    let pairs = bracket_pairs(st);
    let kl = crate::io::pyfurnace_pk::KissingLoop::from_ranges("K", i, j, -8.5, 1.0);
    let none = std::collections::HashSet::new();
    let (_, rep) = bklm::flank_edges(
        "K",
        &kl.pairs,
        &pairs,
        &none,
        &none,
        crate::model::build::Strand::I,
        1.0,
        crate::model::kissing_loop::KL_STEM_MAX_GAP,
    );
    let mut at = rep.sites.clone();
    at[bklm::FLANK_I_5A] = at[bklm::FLANK_I_5B].map(|x| x - 1);
    let j_side = |s: usize| (6..12).contains(&s) || (16..24).contains(&s) || s == bklm::FLANK_J_3;
    let mut rows: Vec<Option<[f64; 3]>> = vec![None; n];
    for (s, x) in at.iter().enumerate() {
        let x = x.unwrap_or_else(|| panic!("motif site {s} has no nucleotide: {at:?}"));
        let v = bklm::ext_site(s);
        rows[x] = Some(if j_side(s) { crate::linalg::add(v, shift) } else { v });
    }
    // B from the loop outward; C5 from the bulge to the turn; C3 from the bulge outward.
    let b: Vec<(usize, usize)> = (0..6).rev().map(|k| (k, n1 - 1 - k)).collect();
    let c5: Vec<(usize, usize)> = (0..6).map(|k| (n1 + 6 + k, n1 + 21 - k)).collect();
    let c3: Vec<(usize, usize)> = (0..6).rev().map(|k| (n1 + k, n - 1 - k)).collect();
    for stem in [&b, &c5, &c3] {
        continue_stem(&mut rows, stem);
    }
    let mid = |p: (usize, usize)| {
        let (x, y) = (rows[p.0].expect("placed"), rows[p.1].expect("placed"));
        [0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1]), 0.5 * (x[2] + y[2])]
    };
    let (e, f) = (mid(c5[5]), mid(c5[4]));
    let out =
        crate::linalg::normalized([e[0] - f[0], e[1] - f[1], e[2] - f[2]], 1e-9).expect("axis");
    arc(&mut rows, n1 + 11, n1 + 16, out, 0.8);
    let rows: Vec<[f64; 3]> = rows
        .iter()
        .enumerate()
        .map(|(x, r)| r.unwrap_or_else(|| panic!("nt {x} unplaced")))
        .collect();
    (bkl_tile_inputs(st, &[n1, n - n1], &rows, i, j), i, j)
}

/// Copies of a bKL tile, copy 1 cut from `other` when given, joined as `joins` lists them,
/// each `(a, b)` copy a's I to copy b's J, under the adopted build.
fn bkl_assembly(
    inputs: &crate::model::build::CaseInputs,
    other: Option<&crate::model::build::CaseInputs>,
    copies: usize,
    joins: &[(usize, usize)],
) -> RelaxationCase {
    use crate::model::assembly::{AssemblySpec, CopyEntry, Join, JoinSite, PlacementOptions};
    let given: Vec<(usize, crate::model::build::CaseInputs)> =
        other.map(|o| (1, o.clone())).into_iter().collect();
    let spec = AssemblySpec {
        copies,
        joins: joins
            .iter()
            .map(|&(a, b)| Join {
                a: JoinSite { copy: a, site: "K".into() },
                b: JoinSite { copy: b, site: "K".into() },
            })
            .collect(),
        lattice: None,
        pivots: Vec::new(),
        per_copy: given
            .iter()
            .map(|(c, _)| CopyEntry {
                copy: *c,
                sequence: None,
                design: Some(std::path::PathBuf::from("other.dat")),
            })
            .collect(),
    };
    let popts = PlacementOptions { copy_designs: &given, ..Default::default() };
    crate::model::build::build_case_assembled(inputs, &spec, &bld::CaseOptions::new(), popts)
        .expect("the bKL assembly builds")
}

/// The 12 loop sites of the bKL motif in the loop's own row order (I then J, `Jk` pairing
/// `Ik`), and their rigid-fit RMS to `rows`, nm.
fn bkl_loop_rms(rows: &[[f64; 3]]) -> f64 {
    use crate::model::bkl_motif as bklm;
    let tpl = bklm::register_template(crate::model::build::Strand::I);
    let (r, t) = crate::linalg::rigid_align(&tpl, rows);
    let ss: f64 = tpl
        .iter()
        .zip(rows)
        .map(|(&p, q)| {
            let v = crate::linalg::add(crate::linalg::mat_vec(&r, p), t);
            (0..3).map(|c| (v[c] - q[c]).powi(2)).sum::<f64>()
        })
        .sum();
    (ss / tpl.len() as f64).sqrt()
}

#[test]
fn a_two_copy_bkl_join_is_seated_on_the_bkl_motif() {
    // A join of a hairpin half with a bulge half is a branched kissing loop: the placement seats
    // it on the bKL motif, as the build cages it, never on the six-pair KL entry its loop length
    // selects. Both halves are drawn on the motif's own sites, so the seat reproduces the
    // motif's loop to rounding.
    let shift = [12.0, 0.0, 0.0];
    let (inputs, i, j) = bkl_branch_tile(shift);
    let case = bkl_assembly(&inputs, None, 2, &[(0, 1)]);
    let plan = case.assembly.as_ref().expect("an assembly");
    assert_eq!(
        plan.motif_sources,
        vec!["bKL motif for 6 bp".to_string()],
        "{:?}",
        plan.motif_sources
    );
    let l = plan.design_nt();
    let (rot, tr) = plan.joins[0].seat_nm;
    let built = |x: usize| case.pos_built.row(x);
    // The register rows: I in order, then J read back (`Jk` pairs `Ik`).
    let mut rows: Vec<[f64; 3]> = (i.0..=i.1).map(built).collect();
    rows.extend(
        (j.0..=j.1)
            .rev()
            .map(|x| crate::linalg::add(crate::linalg::mat_vec(&rot, built(x + l)), tr)),
    );
    let rms = bkl_loop_rms(&rows);
    assert!(rms < 1e-6, "the seated loop is {rms:.6} nm off the bKL motif");
    // The placed copy is the seated one.
    let placed: Vec<[f64; 3]> = (j.0..=j.1).rev().map(|x| built(x + l)).collect();
    assert!(bkl_loop_rms(&[&rows[..6], &placed[..]].concat()) < 1e-6);
}

#[test]
fn a_bkl_motifs_own_geometry_scores_zero_capsule_at_its_seat() {
    // Every contact the bKL motif holds between the two copies it joins (its hairpin's 5'
    // linker against the branch's C5 stem, the stems' terminal pairs, the flanks) is the
    // join's own: at the motif's own geometry the capsule term scores nothing, though those
    // capsules are closer than their full contact distance.
    let shift = [12.0, 0.0, 0.0];
    let (inputs, i, j) = bkl_branch_tile(shift);
    let case = bkl_assembly(&inputs, None, 2, &[(0, 1)]);
    let plan = case.assembly.as_ref().expect("an assembly");
    let l = plan.design_nt();
    // Copy 1 moved rigidly so its J sits on copy 0's I as the motif seats them, whatever the
    // placement did.
    let tpl = crate::model::bkl_motif::register_template(crate::model::build::Strand::I);
    let i0: Vec<[f64; 3]> = (i.0..=i.1).map(|x| case.pos_built.row(x)).collect();
    let (rm, tm) = crate::linalg::rigid_align(&tpl[..6], &i0);
    let want: Vec<[f64; 3]> =
        tpl[6..].iter().map(|&p| crate::linalg::add(crate::linalg::mat_vec(&rm, p), tm)).collect();
    let j1: Vec<[f64; 3]> = (j.0..=j.1).rev().map(|x| case.pos_built.row(x + l)).collect();
    let (r1, t1) = crate::linalg::rigid_align(&j1, &want);
    let rows: Vec<[f64; 3]> = (0..case.pos_built.len())
        .map(|x| {
            let p = case.pos_built.row(x);
            if x < l {
                p
            } else {
                crate::linalg::add(crate::linalg::mat_vec(&r1, p), t1)
            }
        })
        .collect();
    let motif = Positions::from_rows(&rows);
    let mut j_rows: Vec<[f64; 3]> = i0.clone();
    j_rows.extend((j.0..=j.1).rev().map(|x| motif.row(x + l)));
    assert!(bkl_loop_rms(&j_rows) < 1e-6, "the arrangement is the motif's");
    let (t, _) = capsule_term(&case, &case.pos_built, crate::solve::capsule::HELIX_RADIUS_NM);
    let nodes = t.nodes(&motif);
    let copies = |c: usize| -> std::collections::BTreeSet<usize> {
        t.data.cap_nt[c].iter().map(|&x| plan.layout.copy_of(x)).collect()
    };
    let mut touching = 0;
    for &(a, b) in &t.data.pairs {
        let mut both = copies(a);
        both.extend(copies(b));
        if both.len() < 2 {
            continue;
        }
        let ((a0, a1), (b0, b1)) = (t.data.caps[a], t.data.caps[b]);
        let d = crate::solve::capsule::seg_seg(nodes[a0], nodes[a1], nodes[b0], nodes[b1]).0;
        touching += usize::from(d < t.data.radius[a] + t.data.radius[b]);
    }
    assert!(touching > 0, "no capsule pair between the copies is in contact: the test is vacuous");
    let (e, _) = t.energy_gradient(&motif);
    assert!(e.abs() < 1e-12, "the bKL motif's own geometry scores {e:.6} pN nm of capsule");
}

/// A one-strand tile whose stem carries both halves of a bKL: the hairpin half I closes stem
/// B, and the bulge half J sits 3' of the same stem, which is the C5 of J, with C3 past the
/// bulge. In a mutual clasp of two copies a capsule over that stem is both joins' own (B of
/// one, C5 of the other). Drawn as one ideal helix with the loop arched `loop_nm` off its end
/// and the bulge `bulge_nm` off its side.
fn bkl_shared_stem_tile(loop_nm: f64, bulge_nm: f64) -> crate::model::build::CaseInputs {
    use crate::model::helixfit::{ideal_duplex, HelixParams};
    let st = "((((((((((((..[[[[[[.))))))]]]]]].))))))";
    let n = st.len();
    let (a, b) = ideal_duplex(12, HelixParams::default()).expect("ideal duplex");
    let mut rows: Vec<Option<[f64; 3]>> = vec![None; n];
    for k in 0..12 {
        rows[k] = Some(a[k]);
        rows[if k < 6 { n - 1 - k } else { 32 - k }] = Some(b[k]);
    }
    arc(&mut rows, 11, 21, [0.0, 0.0, 1.0], loop_nm);
    let (p, q) = (rows[26].expect("placed"), rows[34].expect("placed"));
    let c = crate::linalg::mean(&a[5..7]);
    let m = [0.5 * (p[0] + q[0]) - c[0], 0.5 * (p[1] + q[1]) - c[1], 0.0];
    let out = crate::linalg::normalized(m, 1e-9).expect("radial");
    arc(&mut rows, 26, 34, out, bulge_nm);
    let rows: Vec<[f64; 3]> = rows
        .iter()
        .enumerate()
        .map(|(x, r)| r.unwrap_or_else(|| panic!("nt {x} unplaced")))
        .collect();
    bkl_tile_inputs(st, &[n], &rows, (14, 19), (27, 32))
}

#[test]
#[ignore = "vacuous since step K1: the fixture's two joins seated apart only because a rigid fit \
            from their six coplanar join sites was a shear (|R^T R - I| up to 0.55), not a \
            rotation; it needs join sites off one plane"]
fn bkl_joins_floor_their_contacts_alike_in_either_order() {
    // A mutual clasp of two bKL joins between the same two copies: each copy's stem is the B
    // of one join and the C5 of the other, so a pair of its capsules is both joins' own. The
    // pair is read at the larger of the two joins' seated separations whichever join is
    // listed first, so the floors and the energy do not depend on the order of the joins.
    // Copy 1 is drawn apart from copy 0 so the two joins seat their copies differently.
    let (a, b) = (bkl_shared_stem_tile(2.0, 2.0), bkl_shared_stem_tile(2.6, 1.4));
    let case = bkl_assembly(&a, Some(&b), 2, &[(0, 1), (1, 0)]);
    let plan = case.assembly.as_ref().expect("an assembly");
    assert_eq!(plan.motif_sources, vec!["bKL motif for 6 bp".to_string()]);
    let p0 = &case.pos_built;
    let (t, _) = capsule_term(&case, p0, crate::solve::capsule::HELIX_RADIUS_NM);
    let joins = capsule_join_halves(&case, plan);
    assert_eq!(joins.len(), 2);
    let read = |js: &[(crate::model::assembly::JoinHalves, crate::solve::capsule::JoinSeat)]| {
        let mut u = t.clone();
        u.between_copies(&plan.layout, p0, js, crate::solve::capsule::FLOOR_MARGIN_NM);
        u
    };
    let listed = read(&joins);
    let rev: Vec<_> = joins.iter().rev().cloned().collect();
    let swapped = read(&rev);
    // The fixture holds what it is for: a pair of helix capsules each join alone floors, and
    // floors differently.
    let (one, other) = (read(&joins[..1]), read(&joins[1..]));
    let full = |p: usize| {
        let (a, b) = t.data.pairs[p];
        t.data.radius[a] + t.data.radius[b]
    };
    let shared = (0..t.data.pairs.len())
        .filter(|&p| {
            let (a, b) = t.data.pairs[p];
            a < t.n_helix_caps
                && b < t.n_helix_caps
                && one.rest[p] < full(p)
                && other.rest[p] < full(p)
                && (one.rest[p] - other.rest[p]).abs() > 1e-3
        })
        .count();
    assert!(shared > 0, "no helix pair is both joins' own, seated apart: the test is vacuous");
    assert_eq!(listed.rest, swapped.rest, "the floors depend on the order of the joins");
    let shake: Vec<[f64; 3]> = (0..p0.len())
        .map(|x| {
            let p = p0.row(x);
            let w = x as f64;
            [
                p[0] + 0.3 * (0.7 * w).sin(),
                p[1] + 0.3 * (1.3 * w).cos(),
                p[2] + 0.3 * (0.4 * w).sin(),
            ]
        })
        .collect();
    let at = Positions::from_rows(&shake);
    let (ea, ga) = listed.energy_gradient(&at);
    let (eb, gb) = swapped.energy_gradient(&at);
    assert!(ea > 0.0, "the loaded pose scores capsule");
    assert_eq!(ea.to_bits(), eb.to_bits(), "{ea} vs {eb}");
    assert_eq!(ga, gb);
}

#[test]
fn template_on_segments_moves_only_the_stacks_onto_the_ideal_duplex() {
    use crate::model::helixfit::{ideal_duplex, HelixParams};
    // a 14-site frame: a 4-bp stack on (1, 8) (2, 7) (3, 6) (4, 5), a 2-bp stack on (10, 13)
    // (11, 12); sites 0 and 9 untouched
    let rows: Vec<crate::geom::Vec3> = (0..14).map(|i| [i as f64, 0.5 * i as f64, -0.25]).collect();
    let p0 = Positions::from_rows(&rows);
    let segs = vec![vec![(1, 8), (2, 7), (3, 6), (4, 5)], vec![(10, 13), (11, 12)]];
    let x = template_on_segments(&p0, &segs);
    for seg in &segs {
        let (a, b) = ideal_duplex(seg.len(), HelixParams::default()).expect("ideal");
        for (k, &(i, j)) in seg.iter().enumerate() {
            assert_eq!((x.row(i), x.row(j)), (a[k], b[k]));
        }
    }
    for i in [0usize, 9] {
        assert_eq!(x.row(i), p0.row(i));
    }
}

#[test]
fn a_ring_s_copies_are_complemented_alike_to_the_bit() {
    // Three copies of four sites; steps 0-2 are one step's images (the last across the wrap),
    // step 3 has none.
    let sites = vec![vec![0, 1, 2], vec![4, 5, 6], vec![8, 9, 10], vec![1, 3]];
    let mut k = vec![1000.0, 1001.0, 999.5, 700.0];
    let spread = alike_over_copies(&mut k, &sites, 3, 4);
    let mean = (1000.0 + 1001.0 + 999.5) / 3.0;
    assert_eq!(k[..3], [mean; 3], "every image the same value");
    assert_eq!(k[3], 700.0, "a step without images keeps its own");
    assert!((spread - 1.5 / mean).abs() < 1e-15, "{spread}");
    // A step across the join from copy 2 to copy 0 is the image of copy 0's to copy 1.
    let sites = vec![vec![3, 4], vec![7, 8], vec![0, 11]];
    let mut k = vec![10.0, 11.0, 12.0];
    alike_over_copies(&mut k, &sites, 3, 4);
    assert_eq!(k, [11.0; 3]);
}
