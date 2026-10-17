use std::path::PathBuf;

use rnatwine_fixture as fixture;

use super::*;
use crate::io::pyfurnace_pk::{UnpairedKl, UnpairedKlClass};

#[test]
fn iteration_cap_wins_over_the_message() {
    let t = Termination::classify(true, "ABNORMAL: line search failed", false, None);
    assert_eq!(t, Termination::IterationCap);
}

#[test]
fn the_stall_qualifier_is_appended_only_when_asked() {
    assert_eq!(Termination::Converged.label_with_stall(false, 9.2e-5), "converged");
    assert_eq!(
        Termination::Converged.label_with_stall(true, 9.22e-5),
        "converged (stalled: grad ratio 9.2e-5)"
    );
    assert_eq!(Termination::Abnormal.label_with_stall(false, 1.0), "abnormal");
    // A stall is its own label: the qualifier is for older files' `converged` only.
    assert_eq!(Termination::Stalled.label_with_stall(true, 9.22e-5), "stalled");
    assert!(Termination::STALL_CAVEAT.contains("suspect"));
}

#[test]
fn abnormal_with_a_stationary_gradient_is_converged() {
    // Abnormal exit with a stationary gradient counts as converged.
    let t = Termination::classify(false, "ABNORMAL: ", true, Some(2.2e-8));
    assert_eq!(t, Termination::Converged);
}

#[test]
fn abnormal_above_the_gradient_stop_stays_abnormal() {
    let t = Termination::classify(false, "ABNORMAL: ", true, Some(3.0e-3));
    assert_eq!(t, Termination::Abnormal);
    // Below the stop the same exit is converged: the label is the gradient's.
    assert_eq!(
        Termination::classify(false, "ABNORMAL: ", true, Some(3.0e-4)),
        Termination::Converged
    );
    // ok=false is abnormal regardless of the message.
    assert_eq!(Termination::classify(false, "CONVERGENCE", false, None), Termination::Abnormal);
}

#[test]
fn a_normal_exit_is_converged_at_the_gradient_stop_and_stalled_above_it() {
    let t = Termination::classify(false, "CONVERGENCE: REL_REDUCTION_OF_F", true, Some(5.0e-4));
    assert_eq!(t, Termination::Converged);
    assert_eq!(t.as_str(), "converged");
    let t = Termination::classify(false, "CONVERGENCE: REL_REDUCTION_OF_F", true, Some(1.0));
    assert_eq!(t, Termination::Stalled);
    assert_eq!(t.as_str(), "stalled");
}

#[test]
fn a_capped_run_at_the_gradient_stop_is_converged() {
    let cap = "STOP: TOTAL NO. OF ITERATIONS REACHED LIMIT";
    assert_eq!(Termination::classify(true, cap, true, Some(1.0e-3)), Termination::Converged);
    assert_eq!(Termination::classify(true, cap, true, Some(1.1e-3)), Termination::IterationCap);
}

/// A scratch directory this test owns, cleared on the way in so a stale fixture cannot
/// look like a result.
fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-unpaired-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

/// The three cases each build test needs: the half-declared build, the same design with
/// the entry deleted outright, the blanked key and its range.
struct Fixtures {
    half: RelaxationCase,
    deleted: RelaxationCase,
    key: String,
    range: (usize, usize),
    n_declared: usize,
}

/// Build the fixtures from the synthetic design. `external` additionally strips the
/// brackets over the declared range, which is what makes the loop point out of the
/// design.
///
/// The two builds differ in one thing only — whether the first entry is half stated or
/// absent — so a cage edge or a register restraint acquired from the half-declaration
/// shows up as a difference between them and nowhere else.
fn fixtures(tag: &str, external: bool) -> Fixtures {
    let declare =
        if external { fixture::Declare::HalfFirstExternal } else { fixture::Declare::HalfFirst };
    let half_design = fixture::two_loops(&format!("{tag}-half"), declare);
    let deleted_design = fixture::two_loops(&format!("{tag}-deleted"), declare.dropped());
    assert_eq!(
        half_design.structure, deleted_design.structure,
        "the two variants must differ in the dict alone"
    );
    let opts = CaseOptions::new();
    let half = build_case(&half_design.dat, &half_design.forces, &half_design.txt, &opts)
        .expect("a half-declared entry must not block the build");
    let deleted =
        build_case(&deleted_design.dat, &deleted_design.forces, &deleted_design.txt, &opts)
            .expect("the same design without the entry builds");
    Fixtures {
        half,
        deleted,
        key: half_design.first_key().to_string(),
        range: half_design.first_range(),
        n_declared: half_design.keys.len(),
    }
}

/// The one unpaired entry of a fixture build.
fn only_unpaired(case: &RelaxationCase) -> &UnpairedKl {
    assert_eq!(case.unpaired_loops.len(), 1, "one half-declared entry: {:?}", case.unpaired_loops);
    &case.unpaired_loops[0]
}

#[test]
fn an_externally_pointing_half_declared_entry_builds_and_is_classified_external() {
    let f = fixtures("external", true);
    let u = only_unpaired(&f.half);
    assert_eq!(u.key, f.key);
    assert_eq!(u.range, Some(f.range));
    assert_eq!(u.class, UnpairedKlClass::External, "the range carries no bracket partner");
    assert!(f.half.unpaired_with_partner().is_empty());
}

#[test]
fn an_unpaired_kl_takes_no_cage_and_no_register_restraint() {
    let f = fixtures("norestraint", true);
    // Nothing in the KL machinery knows the key: it never became a `KissingLoop`, so it
    // is neither caged nor deliberately uncaged, and no template site names it.
    let k = f.key.as_str();
    assert!(!f.half.kissing_loops.iter().any(|x| x.key == k));
    assert!(!f.half.open_loops.iter().any(|x| x.key == k));
    assert!(!f.half.cage.caged.iter().any(|x| x == k));
    assert!(!f.half.cage.uncaged.contains_key(k));
    assert!(!f.half.unrestrained_loops.contains_key(k));
    assert!(!f.half.phase_free_loops.contains_key(k));
    // And the model is the model the design builds without the entry at all — same edges,
    // same cage, same template, same rests. A cage edge or a register restraint acquired
    // from the half-declaration would show up here as a difference.
    assert_eq!(f.half.edges, f.deleted.edges, "an unpaired KL adds no edge");
    assert_eq!(f.half.model.stretch.rest_len, f.deleted.model.stretch.rest_len);
    assert_eq!(f.half.cage.caged, f.deleted.cage.caged);
    assert_eq!(f.half.template, f.deleted.template);
    assert_eq!(f.half.segments, f.deleted.segments);
    assert!(f.deleted.unpaired_loops.is_empty(), "the deleted variant declares no half");
}

#[test]
fn the_kl_formed_denominator_excludes_an_unpaired_kl() {
    let f = fixtures("denominator", true);
    assert_eq!(
        f.half.kissing_loops.len(),
        f.n_declared - 1,
        "the half-declared entry is not a loop"
    );
    // `report::check` builds its per-loop detail from `case.kissing_loops`, so scoring the
    // built geometry against itself is enough to show what the fraction counts.
    let result = crate::solve::elastic::RelaxResult {
        ok: true,
        pos: f.half.pos_built.clone(),
        energy: 0.0,
        energy0: 0.0,
        grad_norm: 0.0,
        grad_norm0: 1.0,
        n_iter: 0,
        n_fev: 1,
        message: "CONVERGENCE",
        termination: Termination::Converged,
        stalled: false,
        per_vertex_energy: None,
    };
    let r = crate::analysis::report::check(
        &f.half,
        &result,
        None,
        crate::analysis::report::CheckOptions::default(),
    );
    assert_eq!(r.kl_total(), f.n_declared - 1);
    assert!(!r.kl_formed_map().contains_key(&f.key), "an unpaired KL is never scored");
    assert_eq!(r.unpaired_kl.len(), 1);
    assert!(r.unpaired_kl_line().is_some());
    assert!(r.unpaired_kl_partner_line().is_none(), "this fixture's loop points outward");
}

#[test]
fn a_half_declared_entry_the_dot_bracket_pairs_is_reported_as_partner_in_structure() {
    // The structure is left as the design wrote it, so the blanked entry's range is still
    // bracket-paired to its partner: the model then omits a declared interaction.
    let f = fixtures("partner", false);
    let u = only_unpaired(&f.half);
    assert_eq!(u.class, UnpairedKlClass::PartnerInStructure);
    assert_eq!(f.half.unpaired_with_partner().len(), 1);
    // The build still succeeds and the loop is still unrestrained — the difference is
    // what the report says about it.
    assert!(!f.half.cage.caged.contains(&f.key));
    let result = crate::solve::elastic::RelaxResult {
        ok: true,
        pos: f.half.pos_built.clone(),
        energy: 0.0,
        energy0: 0.0,
        grad_norm: 0.0,
        grad_norm0: 1.0,
        n_iter: 0,
        n_fev: 1,
        message: "CONVERGENCE",
        termination: Termination::Converged,
        stalled: false,
        per_vertex_energy: None,
    };
    let r = crate::analysis::report::check(
        &f.half,
        &result,
        None,
        crate::analysis::report::CheckOptions::default(),
    );
    let line = r.unpaired_kl_partner_line().expect("the prominent line must fire");
    assert!(line.contains(&f.key), "{line}");
    assert!(line.contains("PARTNER IN THE DOT-BRACKET"), "{line}");
    assert!(
        r.summary().contains("KLs unpaired 1 (1 with a dot-bracket partner)"),
        "{}",
        r.summary()
    );
}

/// Build the donor design's elastic model under one `duplex_rest_source`.
fn build_under(
    dat: &std::path::Path,
    forces: &std::path::Path,
    source: DuplexRestSource,
) -> BuiltElastic {
    let params = ElasticParams { duplex_rest_source: source, ..ElasticParams::default() };
    let n = eb::read_configuration(dat).expect("the donor .dat must read").n();
    build_elastic(dat, forces, &params, None, &[], &Strands::single(n))
        .expect("the donor design must build")
}

#[test]
fn aform_leaves_a_well_built_design_byte_identical_to_built() {
    // The point of the threshold. A design whose pairs are all where A-form says they
    // belong has nothing to repair, so selecting `aform` must not perturb it at all --
    // not by the ~1e-4 nm the ideals differ from its built lengths, which is enough to
    // move a solve's iteration count.
    let d = fixture::two_loops("duplex-rest", fixture::Declare::Both);
    let (dat, forces) = (d.dat.clone(), d.forces.clone());
    let b = build_under(&dat, &forces, DuplexRestSource::Built);
    let a = build_under(&dat, &forces, DuplexRestSource::Aform);

    assert!(
        a.duplex_retarget_pending.is_empty(),
        "a healthy design proposed {} retarget(s)",
        a.duplex_retarget_pending.len()
    );
    // And the plan is a plan: `build_elastic` writes no retargeted rest, whatever the
    // source, because which edges a cage owns is not known until the cages are laid.
    assert_eq!(b.model.stretch.rest_len.len(), a.model.stretch.rest_len.len());
    for (k, (rb, ra)) in
        b.model.stretch.rest_len.iter().zip(a.model.stretch.rest_len.iter()).enumerate()
    {
        assert_eq!(rb, ra, "edge {k} ({:?}) moved: {rb} -> {ra}", b.edge_class[k]);
    }
}

/// The donor `.dat` with one declared pair pulled `extra_nm` further apart, and that pair.
///
/// Only the moved nucleotide's three position columns are rewritten, so orientation
/// columns and the header stay exactly as the export wrote them.
fn dat_with_one_widened_pair(
    dir: &std::path::Path,
    dat: &std::path::Path,
    forces: &std::path::Path,
    extra_nm: f64,
) -> Option<(PathBuf, (usize, usize))> {
    let conf = crate::io::elastic_build::read_configuration(dat).ok()?;
    let pairs = crate::io::elastic_build::read_mutual_traps(forces).ok()?;
    let (i, j) = *pairs.first()?;
    let text = std::fs::read_to_string(dat).ok()?;
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();

    // Push j directly away from i, so the pair's width grows by exactly `extra_nm`.
    let (pi, pj) = (conf.com.row(i), conf.com.row(j));
    let d = [pj[0] - pi[0], pj[1] - pi[1], pj[2] - pi[2]];
    let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let step = extra_nm / crate::units::OXU_TO_NM / n;
    let moved = [pj[0] + d[0] * step, pj[1] + d[1] * step, pj[2] + d[2] * step];

    let row = 3 + j;
    let cols: Vec<String> = lines[row].split_whitespace().map(str::to_string).collect();
    let rest: Vec<String> = cols[3..].to_vec();
    lines[row] = format!("{} {} {} {}", moved[0], moved[1], moved[2], rest.join(" "));

    let out = dir.join("widened.dat");
    std::fs::write(&out, lines.join("\n") + "\n").ok()?;
    Some((out, (i, j)))
}

#[test]
fn aform_retargets_a_misplaced_pair_together_with_its_own_diagonals() {
    // Flagging is per PAIR, not per edge, and this is why: a drifted pair's
    // cross-diagonals are far less wrong than its rung (measured: 0.41-0.45 nm against
    // 0.59-4.40 nm), so an edge-wise test would move the rung to the ideal and leave a
    // diagonal of the same step at its built length. The step would then pull against
    // itself, which is worse than the misplacement it was meant to repair.
    let d = fixture::two_loops("duplex-rest-widened", fixture::Declare::Both);
    let (dat, forces) = (d.dat.clone(), d.forces.clone());
    let dir = scratch("widened");
    // Comfortably past the threshold, and past anything a real export drifts by.
    let (wide, (i, j)) = dat_with_one_widened_pair(&dir, &dat, &forces, 1.5)
        .expect("the fixture declares pairs, so one of them can be widened");

    let b = build_under(&wide, &forces, DuplexRestSource::Built);
    let mut a = build_under(&wide, &forces, DuplexRestSource::Aform);
    // The plan is written here, as `build_case` writes it: nothing is caged in this
    // fixture, so the whole plan applies.
    let a_edges = a.edges.clone();
    let applied = apply_duplex_retarget(
        &mut a.model,
        &a_edges,
        &a.duplex_retarget_pending,
        &BTreeSet::new(),
        BoundaryRule::default(),
    );
    assert_eq!(applied.len(), a.duplex_retarget_pending.len(), "no cage, so nothing is skipped");
    let ideal =
        crate::model::helixfit::duplex_rests(crate::model::helixfit::HelixParams::default());

    let mut saw_rung = false;
    let mut saw_diagonal = false;
    for k in 0..a.edges.len() {
        let (x, y) = a.edges[k];
        let touches = x == i || x == j || y == i || y == j;
        let (rb, ra) = (b.model.stretch.rest_len[k], a.model.stretch.rest_len[k]);
        match a.edge_class[k] {
            EdgeClass::Rung if x.min(y) == i.min(j) && x.max(y) == i.max(j) => {
                assert!(
                    (ra - ideal.rung_nm).abs() < 1e-9,
                    "the widened rung rests at {ra}, not the ideal"
                );
                assert!(rb > ideal.rung_nm + 1.0, "the built arm should still hold it open: {rb}");
                saw_rung = true;
            }
            EdgeClass::DiagonalT | EdgeClass::DiagonalB if touches => {
                let want = if a.edge_class[k] == EdgeClass::DiagonalT {
                    ideal.diagonal_t_nm
                } else {
                    ideal.diagonal_b_nm
                };
                assert!(
                    (ra - want).abs() < 1e-9,
                    "a diagonal of the widened pair's step rests at {ra}, not the ideal {want}"
                );
                saw_diagonal = true;
            }
            // Every edge that does not belong to the flagged pair keeps its built rest.
            _ => assert_eq!(
                rb, ra,
                "edge {k} ({:?}) moved but its pair was healthy",
                a.edge_class[k]
            ),
        }
    }
    assert!(saw_rung, "the widened pair produced no rung edge");
    assert!(saw_diagonal, "the widened pair produced no diagonal edge");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A four-site chain with one edge per consecutive pair, all rested at 5.0 nm, and a plan
/// that would move every one of them to 1.0.
fn retarget_fixture() -> (ElasticModel, Vec<(usize, usize)>, DuplexRetargetPlan) {
    let pos = crate::geom::Positions::from_rows(&[
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [15.0, 0.0, 0.0],
    ]);
    let edges = vec![(0, 1), (1, 2), (2, 3)];
    let model =
        ElasticModel::new(pos, edges.clone(), &[1.0; 3], Some(vec![5.0; 3]), Vec::new(), &[], None)
            .expect("the fixture must build");
    let plan = DuplexRetargetPlan { moves: vec![(0, 5.0, 1.0), (1, 5.0, 1.0), (2, 5.0, 1.0)] };
    (model, edges, plan)
}

#[test]
fn a_rest_inside_a_caged_motif_is_never_retargeted_and_never_released() {
    // One authority per edge, decided once: an edge with both ends in the cage is the
    // cage's, so the retarget skips it at source rather than writing it and taking it
    // back. The distinction is observable — a released edge would have been counted.
    let (mut model, edges, plan) = retarget_fixture();
    let motif: BTreeSet<usize> = [1, 2].into_iter().collect();
    let got = apply_duplex_retarget(&mut model, &edges, &plan, &motif, BoundaryRule::Retarget);
    assert_eq!(got.n_motif_owned, 1, "edge (1,2) has both ends inside");
    assert_eq!(got.n_boundary, 2, "edges (0,1) and (2,3) straddle");
    assert_eq!(model.stretch.rest_len[1], 5.0, "the cage's edge keeps its built rest");
    assert_eq!(got.len(), 2);
    assert!(got.from_built.iter().all(|&(k, _)| k != 1));
}

#[test]
fn the_boundary_rule_decides_only_the_edges_with_one_end_in_the_cage() {
    // Interior is the cage's under either rule; only the straddling edges move.
    let motif: BTreeSet<usize> = [1, 2].into_iter().collect();
    let (mut m_keep, edges, plan) = retarget_fixture();
    let keep = apply_duplex_retarget(&mut m_keep, &edges, &plan, &motif, BoundaryRule::Built);
    assert!(keep.is_empty(), "nothing is retargeted when the boundary is left at built");
    assert_eq!(m_keep.stretch.rest_len, vec![5.0, 5.0, 5.0]);
    let (mut m_move, _, _) = retarget_fixture();
    let moved = apply_duplex_retarget(&mut m_move, &edges, &plan, &motif, BoundaryRule::Retarget);
    assert_eq!(moved.len(), 2);
    assert_eq!(m_move.stretch.rest_len, vec![1.0, 5.0, 1.0]);
    assert_eq!(keep.n_boundary, moved.n_boundary, "the count is of candidates, not of moves");
    assert!((moved.max_move_nm - 4.0).abs() < 1e-12);
}

#[test]
fn with_no_caged_motif_the_plan_is_applied_whole() {
    // The arm every design without a declared motif takes: the split changes nothing.
    let (mut model, edges, plan) = retarget_fixture();
    let got =
        apply_duplex_retarget(&mut model, &edges, &plan, &BTreeSet::new(), BoundaryRule::default());
    assert_eq!(got.len(), 3);
    assert_eq!(got.n_motif_owned, 0);
    assert_eq!(got.n_boundary, 0);
    assert_eq!(model.stretch.rest_len, vec![1.0, 1.0, 1.0]);
}

#[test]
fn a_loop_drawn_closed_whose_role_opens_it_loses_its_pairs() {
    let f = fixture::two_loops("role-opens-a-closed-loop", fixture::Declare::Both);
    let base = build_case(&f.dat, &f.forces, &f.txt, &CaseOptions::new()).expect("build");
    let k = base.kissing_loops.first().expect("a declared loop").clone();
    assert!(!k.open_by_geometry_default(&base.pos_built), "the fixture's loop is drawn closed");
    assert!(base.unrestrained_loops.is_empty() && base.cage.caged.contains(&k.key));

    let mut o = CaseOptions::new();
    o.skip_kl_keys = vec![k.key.clone()];
    let open = build_case(&f.dat, &f.forces, &f.txt, &o).expect("build with the loop open");
    assert!(open.unrestrained_loops.contains_key(&k.key), "reported as left open");
    assert!(open.open_loops.iter().any(|l| l.key == k.key));
    assert!(!open.cage.caged.contains(&k.key));
    for &(i, j) in &k.pairs {
        let joined = open.edges.iter().any(|&(a, b)| (a, b) == (i, j) || (a, b) == (j, i));
        assert!(!joined, "the loop's pair {i}-{j} is still an edge");
        let in_segment =
            open.segments.iter().flatten().any(|&(a, b)| (a, b) == (i, j) || (a, b) == (j, i));
        assert!(!in_segment, "the loop's pair {i}-{j} still joins a helix segment");
    }
    // The other loop is untouched.
    let other = base.kissing_loops.iter().find(|l| l.key != k.key).expect("a second loop");
    assert!(
        open.cage.caged.contains(&other.key) && !open.unrestrained_loops.contains_key(&other.key)
    );
}

#[test]
fn a_loop_closed_in_the_drawing_and_open_in_a_copy_is_listed_for_that_copy() {
    // one 20-nt copy, a 2-pair loop 2-3 / 12-13; two copies
    let k = KissingLoop {
        key: "7".into(),
        pairs: vec![(2, 13), (3, 12)],
        energy_kcal: f64::NAN,
        d_e: 1.0,
        fwd_range: (2, 3),
        rev_range: (12, 13),
    };
    let drawn = Positions::from_rows(&[[0.0; 3]; 20]);
    // Each copy is read on its own offset, as the assembly reads each copy's design.
    let each = |built: &Positions,
                start: Option<&Positions>,
                loops: &[&KissingLoop],
                drawn: &Positions|
     -> Vec<String> {
        (0..2).flat_map(|c| opened_within_copies(loops, drawn, c, 20 * c, built, start)).collect()
    };
    let mut built = Positions::from_rows(&[[0.0; 3]; 40]);
    assert!(each(&built, None, &[&k], &drawn).is_empty());
    // copy 1's half 32-33 moved 4 nm off
    for i in 32..=33 {
        built.set_row(i, [4.0, 0.0, 0.0]);
    }
    let start = Positions::from_rows(&[[0.0; 3]; 40]);
    let lines = each(&built, Some(&start), &[&k], &drawn);
    assert_eq!(lines.len(), 1, "{lines:?}");
    assert!(
        lines[0].starts_with("loop 7#1 ") && lines[0].contains("4.00 nm in the rest geometry"),
        "{lines:?}"
    );
    assert!(lines[0].contains("0.00 nm at the start"), "{lines:?}");
    // a loop already open in the drawing is not one the assembly opened
    let mut open = drawn.clone();
    open.set_row(12, [3.0, 0.0, 0.0]);
    assert!(each(&built, None, &[&k], &open).is_empty());
}

#[test]
fn a_loop_apart_at_the_start_gets_rungs_only_whether_within_a_copy_or_a_join() {
    let d = fixture::two_loops("phase-gate-join", fixture::Declare::Both);
    let built =
        build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("the design builds");
    // One loop's second half moved 2 nm off along each rung, every rung lengthened alike: open,
    // not hinged.
    let kl = &built.kissing_loops[0];
    let mut rows: Vec<[f64; 3]> = built.pos_built.rows().collect();
    for &(a, b) in &kl.pairs {
        let d = crate::geom::sub(rows[b], rows[a]);
        let n = crate::geom::norm(d);
        for c in 0..3 {
            rows[b][c] += 2.0 * d[c] / n;
        }
    }
    let apart = Positions::from_rows(&rows);
    assert!(!crate::model::kissing_loop::is_hinged(&apart, &kl.pairs));
    let within = CaseOptions { phase_gate_at: Some(apart.clone()), ..CaseOptions::new() };
    let w = build_case(&d.dat, &d.forces, &d.txt, &within).expect("the design builds");
    assert!(w.phase_free_loops.contains_key(&kl.key), "{:?}", w.phase_free_loops);
    // Read as a join (a copy boundary between its halves), the same.
    let lo = kl.pairs.iter().map(|&(a, b)| a.min(b)).max().unwrap() + 1;
    assert!(kl.pairs.iter().all(|&(a, b)| a.max(b) >= lo));
    let join = CaseOptions {
        phase_gate_at: Some(apart),
        phase_gate_join_layout: Some(crate::model::assembly::CopyLayout::from_lengths(&[
            lo,
            d.n_nt - lo,
        ])),
        ..CaseOptions::new()
    };
    let j = build_case(&d.dat, &d.forces, &d.txt, &join).expect("the design builds");
    assert_eq!(j.phase_free_loops.get(&kl.key), w.phase_free_loops.get(&kl.key));
}

#[test]
fn a_join_between_copies_is_never_closed_at_build_and_a_loop_within_a_copy_still_can_be() {
    let d = fixture::two_loops("join-never-closed", fixture::Declare::Both);
    let built =
        build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("the design builds");
    let kl = &built.kissing_loops[0];
    assert!(!built.open_loops.iter().any(|k| k.key == kl.key), "within a copy: closed at build");
    // The same loop read as a join (a copy boundary between its halves) travels.
    let lo = kl.pairs.iter().map(|&(a, b)| a.min(b)).max().unwrap() + 1;
    let join = CaseOptions {
        phase_gate_join_layout: Some(crate::model::assembly::CopyLayout::from_lengths(&[
            lo,
            d.n_nt - lo,
        ])),
        ..CaseOptions::new()
    };
    let j = build_case(&d.dat, &d.forces, &d.txt, &join).expect("the design builds");
    assert!(j.open_loops.iter().any(|k| k.key == kl.key), "{:?}", j.open_loops);
    assert!(!j.cage.closed_at_build.contains(&kl.key));
    assert_eq!(j.pos_built, built.pos_built, "the build's geometry is unchanged");
}

#[test]
fn the_phase_gate_reads_the_loops_where_the_solve_starts() {
    let d = fixture::two_loops("phase-gate-at", fixture::Declare::Both);
    let opts = CaseOptions::new();
    let built = build_case(&d.dat, &d.forces, &d.txt, &opts).expect("the design builds");
    assert!(built.phase_free_loops.is_empty(), "both loops are met where they are built");

    // Read at the built geometry itself, the gate changes nothing.
    let same = CaseOptions { phase_gate_at: Some(built.pos_built.clone()), ..CaseOptions::new() };
    let again = build_case(&d.dat, &d.forces, &d.txt, &same).expect("the design builds");
    assert_eq!(again.model.stretch.rest_len, built.model.stretch.rest_len);
    assert!(again.phase_free_loops.is_empty());

    // A start with one loop hinged open: its far end splays, so its rungs no longer meet.
    let kl = &built.kissing_loops[0];
    let mut rows: Vec<[f64; 3]> = built.pos_built.rows().collect();
    for (t, &(_, b)) in kl.pairs.iter().enumerate() {
        rows[b][0] += 0.5 * t as f64;
    }
    let hinged =
        CaseOptions { phase_gate_at: Some(Positions::from_rows(&rows)), ..CaseOptions::new() };
    let gated = build_case(&d.dat, &d.forces, &d.txt, &hinged).expect("the design builds");
    assert!(
        gated.phase_free_loops.contains_key(&kl.key),
        "a loop unmet where the solve starts must get rungs only: {:?}",
        gated.phase_free_loops
    );
    assert_eq!(gated.phase_free_loops.len(), 1, "the other loop is met at the start");
    assert!(gated.model.stretch.len() < built.model.stretch.len(), "its diagonals are held off");
    // The rests the build reads are the built geometry's, whatever the gate read.
    assert_eq!(gated.pos_built, built.pos_built);
}
