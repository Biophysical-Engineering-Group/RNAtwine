use std::path::PathBuf;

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
    assert!(Termination::STALL_CAVEAT.contains("suspect"));
}

#[test]
fn abnormal_with_a_stationary_gradient_is_converged() {
    // Abnormal exit with a stationary gradient counts as converged.
    let t = Termination::classify(false, "ABNORMAL: ", true, Some(2.2e-8));
    assert_eq!(t, Termination::Converged);
}

#[test]
fn abnormal_with_a_large_gradient_stays_abnormal() {
    let t = Termination::classify(false, "ABNORMAL: ", true, Some(3.0e-4));
    assert_eq!(t, Termination::Abnormal);
    // ok=false is abnormal regardless of the message.
    assert_eq!(Termination::classify(false, "CONVERGENCE", false, None), Termination::Abnormal);
}

#[test]
fn normal_exit_is_converged() {
    let t = Termination::classify(false, "CONVERGENCE: REL_REDUCTION_OF_F", true, Some(1.0));
    assert_eq!(t, Termination::Converged);
    assert_eq!(t.as_str(), "converged");
}

/// A scratch directory this test owns, cleared on the way in so a stale fixture cannot
/// look like a result.
fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-unpaired-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

/// The registry design the fixtures are cut from: the smallest `.dat` that declares at
/// least two kissing loops and carries a dot-bracket.
///
/// Two loops so blanking one still leaves an ordinary build to compare against; smallest
/// so the test stays cheap. Chosen by size, never by name.
fn donor() -> Option<(PathBuf, PathBuf, String, String)> {
    let reg = crate::registry::from_env()?;
    let mut best: Option<(u64, PathBuf, PathBuf, String, String)> = None;
    for name in reg.names() {
        let d = reg.get(name)?;
        let Ok(pkf) = pk::read_pseudoknots(&d.txt) else { continue };
        let Some(structure) = pkf.structure.clone() else { continue };
        if pkf.kissing_loops.len() < 2 || !pkf.incomplete.is_empty() {
            continue;
        }
        let Ok(meta) = std::fs::metadata(&d.dat) else { continue };
        let size = meta.len();
        if best.as_ref().is_none_or(|b| size < b.0) {
            best = Some((size, d.dat.clone(), d.forces.clone(), structure, dict_of(&pkf)));
        }
    }
    best.map(|(_, dat, forces, structure, dict)| (dat, forces, structure, dict))
}

/// Re-emit a read pseudoknot dict as the export's own literal. `build_case` reads the
/// `.txt` only through `read_pseudoknots`, so a regenerated file is equivalent to the
/// original and can be edited entry by entry without text surgery on a design file.
fn dict_of(pkf: &pk::PseudoknotFile) -> String {
    let entries: Vec<String> = pkf
        .kissing_loops
        .iter()
        .map(|k| {
            format!(
                "'{}': {{'ind_fwd': [({}, {})], 'ind_rev': [({}, {})], 'E': {}, 'dE': {}}}",
                k.key,
                k.fwd_range.0,
                k.fwd_range.1,
                k.rev_range.0,
                k.rev_range.1,
                num(k.energy_kcal),
                num(k.d_e)
            )
        })
        .collect();
    format!("{{{}}}", entries.join(", "))
}

/// Python's literal for a float the export may have omitted.
fn num(v: f64) -> String {
    if v.is_nan() {
        "None".to_string()
    } else {
        format!("{v}")
    }
}

/// Write a fixture `.txt` carrying `structure` and `dict`.
fn write_txt(dir: &std::path::Path, tag: &str, structure: &str, dict: &str) -> PathBuf {
    let p = dir.join(format!("{tag}.txt"));
    std::fs::write(&p, format!("Structure:\n{structure}\nPseudoknots info:\n{dict}\n"))
        .expect("fixture txt");
    p
}

/// The donor's first entry with its `ind_rev` blanked — the half-declaration — plus the
/// same dict with that entry deleted, and the blanked entry's key and forward range.
fn half_declare_first(
    dict: &str,
    pkf: &pk::PseudoknotFile,
) -> (String, String, String, (usize, usize)) {
    let first = &pkf.kissing_loops[0];
    let whole = format!(
        "'{}': {{'ind_fwd': [({}, {})], 'ind_rev': [({}, {})], 'E': {}, 'dE': {}}}",
        first.key,
        first.fwd_range.0,
        first.fwd_range.1,
        first.rev_range.0,
        first.rev_range.1,
        num(first.energy_kcal),
        num(first.d_e)
    );
    let half = format!(
        "'{}': {{'ind_fwd': [({}, {})], 'ind_rev': [], 'E': {}, 'dE': {}}}",
        first.key,
        first.fwd_range.0,
        first.fwd_range.1,
        num(first.energy_kcal),
        num(first.d_e)
    );
    assert!(dict.contains(&whole), "the regenerated dict must contain the entry it emitted");
    // `, ` cleanup keeps the deleted variant a valid dict whether the entry was first
    // or not.
    let deleted = dict.replace(&format!("{whole}, "), "").replace(&whole, "");
    (dict.replace(&whole, &half), deleted, first.key.clone(), first.fwd_range)
}

/// Replace every bracket over `[lo, hi]` with `.`, so no pseudoknot layer pairs that
/// range: the externally-pointing loop.
fn unbracket(structure: &str, (lo, hi): (usize, usize)) -> String {
    structure.chars().enumerate().map(|(i, c)| if i >= lo && i <= hi { '.' } else { c }).collect()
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

/// Build the fixtures. `external` additionally strips the brackets over the declared
/// range, which is what makes the loop point out of the design.
fn fixtures(tag: &str, external: bool) -> Option<Fixtures> {
    let (dat, forces, structure, dict) = donor()?;
    let pkf = pk::read_pseudoknots({
        // Re-read through the regenerated dict so the fixtures and the assertions agree
        // on the entry order.
        let d = scratch(&format!("{tag}-donor"));
        write_txt(&d, "donor", &structure, &dict)
    })
    .expect("the regenerated dict is readable");
    let n_declared = pkf.kissing_loops.len();
    let (half_dict, deleted_dict, key, range) = half_declare_first(&dict, &pkf);
    let s = if external { unbracket(&structure, range) } else { structure.clone() };
    let d = scratch(tag);
    let opts = CaseOptions::new();
    let half = build_case(&dat, &forces, write_txt(&d, "half", &s, &half_dict), &opts)
        .expect("a half-declared entry must not block the build");
    let deleted = build_case(&dat, &forces, write_txt(&d, "deleted", &s, &deleted_dict), &opts)
        .expect("the same design without the entry builds");
    Some(Fixtures { half, deleted, key, range, n_declared })
}

/// The one unpaired entry of a fixture build.
fn only_unpaired(case: &RelaxationCase) -> &UnpairedKl {
    assert_eq!(case.unpaired_loops.len(), 1, "one half-declared entry: {:?}", case.unpaired_loops);
    &case.unpaired_loops[0]
}

#[test]
fn an_externally_pointing_half_declared_entry_builds_and_is_classified_external() {
    let Some(f) = fixtures("external", true) else {
        eprintln!("{}", crate::registry::skip_notice("the unpaired-KL build fixtures"));
        return;
    };
    let u = only_unpaired(&f.half);
    assert_eq!(u.key, f.key);
    assert_eq!(u.range, Some(f.range));
    assert_eq!(u.class, UnpairedKlClass::External, "the range carries no bracket partner");
    assert!(f.half.unpaired_with_partner().is_empty());
}

#[test]
fn an_unpaired_kl_takes_no_cage_and_no_register_restraint() {
    let Some(f) = fixtures("norestraint", true) else {
        eprintln!("{}", crate::registry::skip_notice("the unpaired-KL build fixtures"));
        return;
    };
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
    let Some(f) = fixtures("denominator", true) else {
        eprintln!("{}", crate::registry::skip_notice("the unpaired-KL build fixtures"));
        return;
    };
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
    let Some(f) = fixtures("partner", false) else {
        eprintln!("{}", crate::registry::skip_notice("the unpaired-KL build fixtures"));
        return;
    };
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
    let Some((dat, forces, _, _)) = donor() else {
        eprintln!("{}", crate::registry::skip_notice("this duplex-rest test"));
        return;
    };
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
    let Some((dat, forces, _, _)) = donor() else {
        eprintln!("{}", crate::registry::skip_notice("this duplex-rest test"));
        return;
    };
    let dir = scratch("widened");
    // Comfortably past the threshold, and past anything a real export drifts by.
    let Some((wide, (i, j))) = dat_with_one_widened_pair(&dir, &dat, &forces, 1.5) else {
        eprintln!("{}", crate::registry::skip_notice("this duplex-rest test"));
        return;
    };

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
