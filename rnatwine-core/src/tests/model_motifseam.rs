use super::*;
use crate::geom::Vec3;
use crate::model::helixfit::ideal_duplex;

/// An ideal `n_bp` duplex, pairs `(k, 2 n_bp - 1 - k)` so the second strand runs back.
fn duplex(n_bp: usize) -> (Positions, Vec<(usize, usize)>) {
    let p = HelixParams::default();
    let (a, b) = ideal_duplex(n_bp, p).expect("in range");
    let mut rows: Vec<Vec3> = a;
    rows.extend(b.into_iter().rev());
    let pairs = (0..n_bp).map(|k| (k, 2 * n_bp - 1 - k)).collect();
    (Positions::from_rows(&rows), pairs)
}

/// The model the builder would hand the brace: rungs, backbone steps, both diagonals and
/// the chain bending triples, every rest and rest angle read off `pos`.
fn model_for(pos: &Positions, pairs: &[(usize, usize)], n_bp: usize) -> ElasticModel {
    let mut edges = Vec::new();
    let mut k_edge = Vec::new();
    for &(i, j) in pairs {
        edges.push((i, j));
        k_edge.push(crate::units::K_STACK);
    }
    for k in 0..n_bp - 1 {
        let (a, b) = (pairs[k], pairs[k + 1]);
        for (u, v, kk) in [
            (a.0, b.0, crate::units::K_BACKBONE),
            (b.1, a.1, crate::units::K_BACKBONE),
            (a.0, b.1, crate::units::K_STACK),
            (b.0, a.1, crate::model::build::K_DIAGONAL_BEND_SOFT),
        ] {
            edges.push((u, v));
            k_edge.push(kk);
        }
    }
    let mut triples = Vec::new();
    for c in 1..2 * n_bp - 1 {
        if c == n_bp - 1 || c == n_bp {
            continue; // the hairpin turn is not a duplex run
        }
        triples.push((c - 1, c, c + 1));
    }
    let k_bend = vec![crate::units::EI_STRAND; triples.len()];
    ElasticModel::new(pos.clone(), edges, &k_edge, None, triples, &k_bend, None).expect("built")
}

/// The caged half drawn 4 nm out along x and widened across the duplex: what a design
/// export produces when it places a motif by its own frame and its own shape rather than
/// the layout's. The widening is what makes the cage's own rungs differ from the ideal,
/// so a test can tell "left alone" from "written to the ideal".
fn displace(pos: &mut Positions) {
    for i in [3, 4, 5, 6, 7, 8] {
        let r = pos.row(i);
        pos.set_row(i, [r[0] + 4.0, r[1] * 1.3, r[2]]);
    }
}

fn braced_at(
    n_bp: usize,
    sites: &[usize],
    min_stage_move_nm: f64,
    distort: impl Fn(&mut Positions),
) -> (ElasticModel, BoundaryBrace, Positions) {
    let (mut pos, pairs) = duplex(n_bp);
    distort(&mut pos);
    let mut model = model_for(&pos, &pairs, n_bp);
    let set: BTreeSet<usize> = sites.iter().copied().collect();
    let rep = brace(
        &mut model,
        &pos,
        &pairs,
        &set,
        HelixParams::default(),
        min_stage_move_nm,
        crate::units::K_BACKBONE,
        crate::units::K_STACK,
        crate::model::build::K_DIAGONAL_BEND_SOFT,
    )
    .expect("brace");
    (model, rep, pos)
}

fn braced(
    n_bp: usize,
    sites: &[usize],
    distort: impl Fn(&mut Positions),
) -> (ElasticModel, BoundaryBrace, Positions) {
    braced_at(n_bp, sites, 0.0, distort)
}

#[test]
fn a_boundary_step_is_the_pair_wholly_caged_beside_the_pair_wholly_free() {
    let (_, pairs) = duplex(6);
    // pairs are (0,11) (1,10) (2,9) (3,8) (4,7) (5,6); cage the last three pairs.
    let sites: BTreeSet<usize> = [3, 4, 5, 6, 7, 8].into_iter().collect();
    let (steps, split) = boundary_steps(&pairs, &sites);
    assert_eq!(split, 0, "no pair has one end caged here");
    assert_eq!(steps.len(), 1, "exactly one step crosses the boundary");
    assert_eq!(steps[0].lo, (2, 9));
    assert_eq!(steps[0].hi, (3, 8));
    assert!(steps[0].inside_is_hi);
}

#[test]
fn a_pair_split_across_the_boundary_is_counted_and_not_braced() {
    let (_, pairs) = duplex(6);
    // 3 is caged and its partner 8 is not: the step has no side to call outside.
    let sites: BTreeSet<usize> = [3, 4, 5, 6, 7].into_iter().collect();
    let (steps, split) = boundary_steps(&pairs, &sites);
    assert_eq!(split, 1);
    assert!(steps.is_empty(), "no step is braced across a split pair: {steps:?}");
}

#[test]
fn the_brace_writes_the_ideal_duplex_onto_the_straddling_members_only() {
    let want_step = crate::model::helixfit::strand_step_nm(HelixParams::default());
    let want = duplex_rests(HelixParams::default());
    // Draw the caged half 4 nm away, which is what a design export does when it places a
    // motif by its own frame: every straddling member is then drawn far off the ideal.
    let (model, rep, pos) = braced(6, &[3, 4, 5, 6, 7, 8], displace);
    assert_eq!(rep.n_steps, 1);
    assert_eq!((rep.n_backbone_rested, rep.n_diagonal_rested), (2, 2));
    assert_eq!((rep.n_diagonal_added, rep.n_triple_added), (0, 0), "the fixture carries both");
    let find = |u: usize, v: usize| {
        model
            .stretch
            .edges
            .iter()
            .position(|&(a, b)| (a, b) == (u, v) || (a, b) == (v, u))
            .map(|k| model.stretch.rest_len[k])
            .expect("edge present")
    };
    // step (2,9) -> (3,8): backbone 2-3 and 8-9, diagonals 2-8 and 3-9.
    assert!((find(2, 3) - want_step).abs() < 1e-12, "{}", find(2, 3));
    assert!((find(8, 9) - want_step).abs() < 1e-12, "{}", find(8, 9));
    assert!((find(2, 8) - want.diagonal_t_nm).abs() < 1e-12, "{}", find(2, 8));
    assert!((find(3, 9) - want.diagonal_b_nm).abs() < 1e-12, "{}", find(3, 9));
    // The two rungs are each wholly one authority's and keep the distorted drawing.
    // The two rungs are each wholly one authority's: the caged one keeps the cage's
    // widened drawing and the free one keeps the ideal it was already drawn at.
    assert!(
        (pos.dist(3, 8) - want.rung_nm).abs() > 0.1,
        "the fixture's cage is not already the ideal, or the test proves nothing"
    );
    assert!((find(3, 8) - pos.dist(3, 8)).abs() < 1e-12, "the boundary rung is the cage's");
    assert!((find(4, 7) - pos.dist(4, 7)).abs() < 1e-12, "a rung inside the cage is the cage's");
    assert!((find(2, 9) - want.rung_nm).abs() < 1e-12, "the free rung is the helix's");
    // Nothing outside the boundary step moved.
    assert!((find(0, 1) - want_step).abs() < 1e-12, "outside the step: {}", find(0, 1));
}

#[test]
fn the_brace_rests_the_bending_triples_that_straddle_on_the_ideal_turning_angle() {
    let turn = crate::model::helixfit::strand_turn_rad(HelixParams::default());
    let step = crate::model::helixfit::strand_step_nm(HelixParams::default());
    let (model, rep, _) = braced(6, &[3, 4, 5, 6, 7, 8], displace);
    // Centres 2, 3 on one strand and 8, 9 on the other: four triples, each with one or
    // two of its three nucleotides caged.
    assert_eq!(rep.n_triple_rested, 4, "{rep:?}");
    assert!(rep.max_angle_move_deg > 10.0, "the distorted drawing was far off: {rep:?}");
    for c in [2usize, 3, 8, 9] {
        let t = model
            .bend
            .triples
            .iter()
            .position(|&(a, b, d)| b == c && a.min(d) == c - 1 && a.max(d) == c + 1)
            .expect("triple present");
        assert!((model.bend.rest_angle[t] - turn).abs() < 1e-12, "center {c}");
        assert!((model.bend.l_avg[t] - step).abs() < 1e-12, "center {c}");
    }
    // A triple wholly inside the cage keeps the cage's geometry.
    let inside = model
        .bend
        .triples
        .iter()
        .position(|&(a, b, d)| (a, b, d) == (3, 4, 5))
        .expect("triple present");
    assert!(
        (model.bend.rest_angle[inside] - turn).abs() > 1e-6,
        "a triple wholly inside the cage is not the ideal duplex's to rest"
    );
}

#[test]
fn a_design_with_no_cage_is_left_exactly_as_it_was() {
    let (pos, pairs) = duplex(6);
    let before = model_for(&pos, &pairs, 6);
    let mut after = before.clone();
    let rep = brace(
        &mut after,
        &pos,
        &pairs,
        &BTreeSet::new(),
        HelixParams::default(),
        0.0,
        crate::units::K_BACKBONE,
        crate::units::K_STACK,
        crate::model::build::K_DIAGONAL_BEND_SOFT,
    )
    .expect("brace");
    assert_eq!(rep, BoundaryBrace::default());
    assert!(!rep.ran());
    assert_eq!(before.stretch, after.stretch);
    assert_eq!(before.bend, after.bend);
}

#[test]
fn only_a_move_past_the_threshold_is_handed_to_the_rest_continuation() {
    // An undistorted duplex is already at the ideal, so nothing needs staging even though
    // every straddling member is rewritten.
    let (_, rep, _) = braced(6, &[3, 4, 5, 6, 7, 8], |_| {});
    assert_eq!(rep.n_stretch(), 4, "all four straddling members were written");
    assert!(rep.max_move_nm < 1e-9, "an ideal duplex is already at the ideal: {rep:?}");
    assert!(rep.from_built.is_empty(), "nothing to walk: {rep:?}");

    // The same fixture drawn 4 nm out: at a zero threshold every move is staged, and a
    // threshold above the smallest of them drops exactly that one.
    let (_, far, _) = braced(6, &[3, 4, 5, 6, 7, 8], displace);
    assert!(far.max_move_nm > 3.0, "{far:?}");
    assert_eq!(far.from_built.len(), 4, "at a zero threshold every move is staged");
    let mut moves: Vec<f64> = far.from_built.iter().map(|&(_, was)| was).collect();
    moves.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    let (_, gated, _) = braced_at(6, &[3, 4, 5, 6, 7, 8], moves[0], displace);
    assert!(
        gated.from_built.len() < far.from_built.len(),
        "a threshold at the smallest move drops it: {gated:?}"
    );
    assert!(
        (gated.max_move_nm - far.max_move_nm).abs() < 1e-12,
        "the threshold gates the STAGING, never the write"
    );
}
