//! Brace the base-pair step where a caged motif meets its flanking helix.
//!
//! A cage declares distances between two of its OWN sites only and the stack machinery
//! rests a step on the design's drawing, so a member with exactly one endpoint inside a
//! cage has no rest from either authority. This module gives those members the ideal
//! A-form duplex: lengths in nm, bend rest angles in radians.
//!
//! Only members that straddle are touched, so a cage keeps every structure wholly inside
//! it and the helix keeps every structure wholly outside it.
//!
//! Long-form notes: docs/physics.md

use std::collections::{BTreeSet, HashMap};

use crate::error::Result;
use crate::geom::Positions;
use crate::model::helixfit::{duplex_rests, strand_step_nm, strand_turn_rad, HelixParams};
use crate::solve::elastic::ElasticModel;

/// A base-pair step with one pair wholly inside a cage and the other wholly outside.
///
/// `lo` and `hi` are in the builder's step orientation, `lo = (i, j)` and
/// `hi = (i + 1, j - 1)`, so the two cross-diagonals are named the same way the builder
/// names them: twist-dominant `(lo.0, hi.1)`, bend-sensitive `(hi.0, lo.1)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BoundaryStep {
    /// The `(i, j)` pair of the step.
    pub lo: (usize, usize),
    /// The `(i + 1, j - 1)` pair.
    pub hi: (usize, usize),
    /// Whether `hi` is the caged pair; `lo` is caged when this is false.
    pub inside_is_hi: bool,
}

/// What the brace did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BoundaryBrace {
    /// Boundary steps found.
    pub n_steps: usize,
    /// Straddling backbone steps re-rested on the ideal strand step.
    pub n_backbone_rested: usize,
    /// Straddling cross-diagonals re-rested on the ideal duplex.
    pub n_diagonal_rested: usize,
    /// Cross-diagonals the model did not carry and this appended.
    pub n_diagonal_added: usize,
    /// Straddling bending triples re-rested on the ideal turning angle.
    pub n_triple_rested: usize,
    /// Bending triples the model did not carry and this appended.
    pub n_triple_added: usize,
    /// Largest `|built rest - ideal|` written over a stretch member, nm.
    pub max_move_nm: f64,
    /// Largest `|built rest - ideal|` written over a bending triple, degrees.
    pub max_angle_move_deg: f64,
    /// `(edge index, the length the rest carried before)` per stretch member written, so
    /// the rest continuation can walk the move rather than applying it at once. A
    /// boundary backbone step can be drawn more than 11 nm long, and pulling it to the
    /// ideal in one go kills the line search at the first iteration.
    pub from_built: Vec<(usize, f64)>,
    /// Pairs with exactly ONE endpoint caged. A cage edge crosses such a pair, so the
    /// step has no side to call outside and is not braced. Never silent.
    pub n_split_pairs: usize,
}

impl BoundaryBrace {
    /// Whether anything was written.
    #[must_use]
    pub fn ran(&self) -> bool {
        self.n_steps > 0
    }

    /// Stretch members written, appended or re-rested.
    #[must_use]
    pub fn n_stretch(&self) -> usize {
        self.n_backbone_rested + self.n_diagonal_rested + self.n_diagonal_added
    }
}

/// Base-pair steps that cross a cage boundary.
///
/// `sites` is the nucleotide set the declared-motif cages govern. A step qualifies when
/// one of its two pairs has both endpoints in `sites` and the other has neither; a pair
/// split across the boundary is counted and skipped, because neither of its sides is the
/// outside.
#[must_use]
pub fn boundary_steps(
    pairs: &[(usize, usize)],
    sites: &BTreeSet<usize>,
) -> (Vec<BoundaryStep>, usize) {
    let norm: BTreeSet<(usize, usize)> = pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let caged =
        |p: (usize, usize)| usize::from(sites.contains(&p.0)) + usize::from(sites.contains(&p.1));
    let n_split = norm.iter().filter(|&&p| caged(p) == 1).count();
    let mut out = Vec::new();
    for &(a, b) in &norm {
        if a + 1 >= b {
            continue;
        }
        let hi = (a + 1, b - 1);
        if !norm.contains(&hi) {
            continue;
        }
        match (caged((a, b)), caged(hi)) {
            (0, 2) => out.push(BoundaryStep { lo: (a, b), hi, inside_is_hi: true }),
            (2, 0) => out.push(BoundaryStep { lo: (a, b), hi, inside_is_hi: false }),
            _ => {}
        }
    }
    (out, n_split)
}

/// Write the ideal duplex onto every straddling member of every boundary step.
///
/// A member whose rest moves further than `min_stage_move_nm` is recorded on
/// [`BoundaryBrace::from_built`] for the rest continuation to walk, on the same threshold
/// and for the same reason the duplex retarget stages its own moves; a shorter move is
/// applied at once, like every other rest correction.
///
/// `pairs` is the design's pair list, `sites` the caged nucleotides, `k_diag_t` and
/// `k_diag_b` the builder's two diagonal stiffnesses and `k_backbone` its backbone
/// stiffness — used only where a member is MISSING and has to be appended, which a
/// design whose boundary step is a complete duplex step never needs.
///
/// # Errors
/// Propagates from [`ElasticModel::append_bend_triples`].
pub fn brace(
    model: &mut ElasticModel,
    pos_built: &Positions,
    pairs: &[(usize, usize)],
    sites: &BTreeSet<usize>,
    p: HelixParams,
    min_stage_move_nm: f64,
    k_backbone: f64,
    k_diag_t: f64,
    k_diag_b: f64,
) -> Result<BoundaryBrace> {
    let (steps, n_split) = boundary_steps(pairs, sites);
    let mut rep =
        BoundaryBrace { n_split_pairs: n_split, n_steps: steps.len(), ..Default::default() };
    if steps.is_empty() {
        return Ok(rep);
    }
    let rests = duplex_rests(p);
    let step_nm = strand_step_nm(p);
    let turn = strand_turn_rad(p);
    let straddles = |u: usize, v: usize| sites.contains(&u) != sites.contains(&v);

    let mut edge_of: HashMap<(usize, usize), usize> = HashMap::new();
    for (k, &(u, v)) in model.stretch.edges.iter().enumerate() {
        edge_of.entry((u.min(v), u.max(v))).or_insert(k);
    }
    // Four straddling stretch members per step: the two backbone steps and the two
    // cross-diagonals. The two rungs are each wholly one authority's and are left alone.
    for s in &steps {
        let members = [
            ((s.lo.0, s.hi.0), step_nm, k_backbone, false),
            ((s.hi.1, s.lo.1), step_nm, k_backbone, false),
            ((s.lo.0, s.hi.1), rests.diagonal_t_nm, k_diag_t, true),
            ((s.hi.0, s.lo.1), rests.diagonal_b_nm, k_diag_b, true),
        ];
        for ((u, v), want, k, is_diag) in members {
            if !straddles(u, v) {
                continue;
            }
            let key = (u.min(v), u.max(v));
            if let Some(&e) = edge_of.get(&key) {
                let was = model.stretch.rest_len[e];
                rep.max_move_nm = rep.max_move_nm.max((was - want).abs());
                if (was - want).abs() > min_stage_move_nm {
                    rep.from_built.push((e, was));
                }
                model.stretch.rest_len[e] = want;
                if is_diag {
                    rep.n_diagonal_rested += 1;
                } else {
                    rep.n_backbone_rested += 1;
                }
            } else {
                let was = pos_built.dist(u, v);
                rep.max_move_nm = rep.max_move_nm.max((was - want).abs());
                if (was - want).abs() > min_stage_move_nm {
                    rep.from_built.push((model.stretch.edges.len(), was));
                }
                model.stretch.edges.push((u, v));
                model.stretch.rest_len.push(want);
                model.stretch.k_edge.push(k);
                edge_of.insert(key, model.stretch.edges.len() - 1);
                // Appended after the case's own edges, so it carries no covalent wall
                // and no single-stranded ceiling; both index the case's edges only.
                rep.n_diagonal_added += usize::from(is_diag);
                rep.n_backbone_rested += usize::from(!is_diag);
            }
        }
    }

    // The bending triples the step's four nucleotides centre, on both strands. A triple
    // is braced only where its three nucleotides are three consecutive base pairs, which
    // is what makes the ideal duplex the authority on its angle.
    let partner: HashMap<usize, usize> =
        pairs.iter().flat_map(|&(a, b)| [(a, b), (b, a)]).collect();
    let mut triple_of: HashMap<(usize, usize, usize), usize> = HashMap::new();
    for (t, &(a, b, c)) in model.bend.triples.iter().enumerate() {
        triple_of.entry((a.min(c), b, a.max(c))).or_insert(t);
    }
    // Three consecutive nucleotides whose partners are also consecutive, in the opposite
    // sense: a three-pair duplex run, which is the geometry the ideal angle describes.
    let run_of_three = |b: usize| -> bool {
        if b == 0 {
            return false;
        }
        let (Some(&pa), Some(&pb), Some(&pc)) =
            (partner.get(&(b - 1)), partner.get(&b), partner.get(&(b + 1)))
        else {
            return false;
        };
        pa.abs_diff(pb) == 1 && pb.abs_diff(pc) == 1 && pa != pc
    };
    let mut centres: Vec<usize> =
        steps.iter().flat_map(|s| [s.lo.0, s.hi.0, s.hi.1, s.lo.1]).filter(|&c| c > 0).collect();
    centres.sort_unstable();
    centres.dedup();
    let mut pending: Vec<(usize, usize, usize)> = Vec::new();
    for b in centres {
        if !run_of_three(b) {
            continue;
        }
        let (a, c) = (b - 1, b + 1);
        let caged = usize::from(sites.contains(&a))
            + usize::from(sites.contains(&b))
            + usize::from(sites.contains(&c));
        if caged == 0 || caged == 3 {
            continue;
        }
        match triple_of.get(&(a, b, c)) {
            Some(&t) => {
                let d = (model.bend.rest_angle[t] - turn).abs().to_degrees();
                rep.max_angle_move_deg = rep.max_angle_move_deg.max(d);
                model.bend.rest_angle[t] = turn;
                model.bend.l_avg[t] = step_nm;
                rep.n_triple_rested += 1;
            }
            None => pending.push((a, b, c)),
        }
    }
    if !pending.is_empty() {
        let base = model.bend.len();
        model.append_bend_triples(&pending, &vec![crate::units::EI_STRAND; pending.len()])?;
        for t in base..model.bend.len() {
            let d = (model.bend.rest_angle[t] - turn).abs().to_degrees();
            rep.max_angle_move_deg = rep.max_angle_move_deg.max(d);
            model.bend.rest_angle[t] = turn;
            model.bend.l_avg[t] = step_nm;
        }
        rep.n_triple_added = pending.len();
    }
    Ok(rep)
}

#[cfg(test)]
#[path = "../tests/model_motifseam.rs"]
mod tests;
