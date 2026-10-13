//! A loop RELEASED for the break test: built and caged as closed, then every non-covalent
//! stretch edge and bending triple between its two sides is given zero stiffness, and the
//! loop-wide terms (register, pose, coaxial alignment, bend balance, the capsule's
//! pseudo-segment) leave it out. Everything within one side keeps the rest it had closed, so
//! opening the loop changes nothing but the coupling across it.
//!
//! A loop opened by its role instead drops its pairs at build, and its stem ends go back to
//! built rests where the closed loop's motif cage had set them: on the single tiles that
//! alone cost 26-32 pN·nm of stretch, which no release measured that way can tell from strain.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeSet, HashSet};

use crate::io::elastic_build::EdgeClass;
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::kissing_loop::{kl_stem_pairs, KL_STEM_MAX_GAP};
use crate::model::RelaxationCase;

/// The two sides of `kl`: each half with the stem it stacks on (every pair of that helix
/// segment, [`kl_stem_pairs`]) and the loop nucleotides between them. A half on no stem
/// keeps the nucleotides within [`KL_STEM_MAX_GAP`] of it along the chain. `Err` names why the
/// sides cannot be told apart (they share a nucleotide: both halves sit on one helix, or one
/// half's loop runs into the other's stem).
///
/// # Errors
/// When the two sides overlap.
pub fn sides(
    kl: &KissingLoop,
    pairs: &[(usize, usize)],
    segments: &[Vec<(usize, usize)>],
    n_nt: usize,
) -> Result<(BTreeSet<usize>, BTreeSet<usize>), String> {
    let in_range = |i: usize, (a, b): (usize, usize)| (a.min(b)..=a.max(b)).contains(&i);
    let mut side = [BTreeSet::new(), BTreeSet::new()];
    for (s, r) in side.iter_mut().zip([kl.fwd_range, kl.rev_range]) {
        s.extend(r.0.min(r.1)..=r.0.max(r.1));
    }
    let mut stemmed = [false, false];
    for st in kl_stem_pairs(pairs, &kl.pairs, KL_STEM_MAX_GAP) {
        let h = usize::from(!in_range(st.kl_nt, kl.fwd_range));
        stemmed[h] = true;
        let p = (st.stem_a.min(st.stem_b), st.stem_a.max(st.stem_b));
        if let Some(seg) =
            segments.iter().find(|sg| sg.iter().any(|&(a, b)| (a.min(b), a.max(b)) == p))
        {
            side[h].extend(seg.iter().flat_map(|&(a, b)| [a, b]));
        } else {
            side[h].extend([st.stem_a, st.stem_b]);
        }
        // The loop between the half's end and its stem, along the chain.
        let near = if st.kl_nt.abs_diff(st.stem_a) <= st.kl_nt.abs_diff(st.stem_b) {
            st.stem_a
        } else {
            st.stem_b
        };
        if st.kl_nt.abs_diff(near) <= KL_STEM_MAX_GAP {
            side[h].extend(st.kl_nt.min(near)..=st.kl_nt.max(near));
        }
    }
    for (h, r) in [kl.fwd_range, kl.rev_range].into_iter().enumerate() {
        if !stemmed[h] {
            let lo = r.0.min(r.1).saturating_sub(KL_STEM_MAX_GAP);
            side[h].extend(lo..=(r.0.max(r.1) + KL_STEM_MAX_GAP).min(n_nt - 1));
        }
    }
    let [a, b] = side;
    let shared = a.intersection(&b).count();
    if shared > 0 {
        return Err(format!(
            "its halves' sides share {shared} nucleotide(s): both sit on one helix, or one \
             half's loop runs into the other's stem"
        ));
    }
    Ok((a, b))
}

/// What releasing one loop did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Released {
    pub key: String,
    /// Stretch edges and bending triples given zero stiffness.
    pub n_edges: usize,
    pub n_triples: usize,
}

/// Give every non-covalent stretch edge and bending triple of `case.model` that has members on
/// both sides of a released loop zero stiffness. Returns one record per loop released and,
/// for each loop the sides could not be told for, its key and why (it is left as built:
/// closed).
#[must_use]
pub fn mask(case: &mut RelaxationCase) -> (Vec<Released>, Vec<(String, String)>) {
    let covalent: HashSet<(usize, usize)> = case
        .edges
        .iter()
        .zip(&case.edge_class)
        .filter(|(_, c)| matches!(c, EdgeClass::Backbone | EdgeClass::Crossov))
        .map(|(&(i, j), _)| (i.min(j), i.max(j)))
        .collect();
    let n_nt = case.pos_built.len();
    let mut done = Vec::new();
    let mut refused = Vec::new();
    let keys: Vec<String> = case.released_loops.iter().cloned().collect();
    for key in keys {
        let Some(kl) = case.kissing_loops.iter().find(|k| k.key == key) else { continue };
        let (a, b) = match sides(kl, &case.pairs, &case.segments, n_nt) {
            Ok(s) => s,
            Err(why) => {
                refused.push((key.clone(), why));
                continue;
            }
        };
        let across =
            |idx: &[usize]| idx.iter().any(|i| a.contains(i)) && idx.iter().any(|i| b.contains(i));
        let st = &mut case.model.stretch;
        let mut n_edges = 0;
        for (e, &(i, j)) in st.edges.iter().enumerate() {
            if st.k_edge[e] != 0.0 && across(&[i, j]) && !covalent.contains(&(i.min(j), i.max(j))) {
                st.k_edge[e] = 0.0;
                n_edges += 1;
            }
        }
        let bt = &mut case.model.bend;
        let mut n_triples = 0;
        for (t, &(i, j, k)) in bt.triples.iter().enumerate() {
            if bt.k_bend[t] != 0.0 && across(&[i, j, k]) {
                bt.k_bend[t] = 0.0;
                n_triples += 1;
            }
        }
        done.push(Released { key, n_edges, n_triples });
    }
    (done, refused)
}

#[cfg(test)]
#[path = "../tests/model_kl_release.rs"]
mod tests;
