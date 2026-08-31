//! Coaxial helix chains: which helices stack end to end along the strand.
//!
//! Python: `solve/coaxstack.py`.
//!
//! # Why this is on the adopted path
//!
//! `CapsuleContact` groups its capsules **by coaxial chain** and drops same-chain
//! pairs, so the chain enumeration decides the capsule pair count — and the
//! capsule term is the only steric term in the adopted solved energy. Phase 1
//! built its capsule terms from the dumped chain list because this module was not
//! yet ported; `pipeline::build_solve_model` needs it for real.
//!
//! # Topology, not proximity
//!
//! The links come from the STRAND WALK, not from geometric proximity of stack
//! ends. A proximity finder misses every stacking relationship that runs THROUGH
//! a motif, including every clasp. Measured coverage of the geometric finder
//! against this topology, found/total: 9/13 on 3HT, 25/83 on Multilayer_AB,
//! 63/110 on the nanopore — and of the clasp bridges it braced **none**: 0 of
//! Multilayer_AB's 2 and 0 of the nanopore's 7. (3HT has no clasp bridges at all;
//! its loops sit inside a coaxial run.)

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::geom::{norm, sub, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;

/// Boundary steps at or above this length (Angstrom) are CROSSOVERS — the strand
/// jumping to the adjacent helix — not coaxial continuations.
pub const CROSSOVER_STEP_ANG: f64 = 9.5;

/// Unpaired nucleotides a walk may pass through and still call the two flanking
/// helices stacked.
///
/// A stem->KL junction carries 2; a hairpin turn carries 4 but returns to the SAME
/// segment and is rejected on that basis rather than by this cap.
pub const MAX_UNPAIRED_GAP: usize = 3;

/// An unpaired run between two different helices is a MOTIF JUNCTION (walked
/// through) if it is ADJACENT to a KL's declared fwd/rev range, else it is a HINGE
/// (breaks the chain). Both are 2 nt long, so [`MAX_UNPAIRED_GAP`] alone cannot
/// distinguish them — PK adjacency must.
pub const HINGE_KL_ADJACENT_NT: usize = 2;

/// A neighbour whose centre offset from a KL segment projects below this fraction
/// onto the KL's own axis is a BRANCH (a bKL's projecting hairpin), not a coaxial
/// continuation. Measured separation is total: continuations 0.729-0.748,
/// branches 0.117.
pub const BRANCH_ALONG_MIN: f64 = 0.45;

/// A clasp whose built gap exceeds this is UNFORMED in the layout, nm.
pub const UNFORMED_CLASP_NM: f64 = 1.5;

/// Segment index owning each nucleotide. Python: `_owner`.
fn owner(segments: &[Vec<(usize, usize)>]) -> HashMap<usize, usize> {
    let mut own = HashMap::new();
    for (si, s) in segments.iter().enumerate() {
        for &(a, b) in s {
            own.insert(a, si);
            own.insert(b, si);
        }
    }
    own
}

/// Base-pair midpoints of one segment. Python: `_mids`.
fn mids(pos: &Positions, seg: &[(usize, usize)]) -> Vec<Vec3> {
    seg.iter()
        .map(|&(a, b)| {
            let (pa, pb) = (pos.row(a), pos.row(b));
            [
                0.5 * (pa[0] + pb[0]),
                0.5 * (pa[1] + pb[1]),
                0.5 * (pa[2] + pb[2]),
            ]
        })
        .collect()
}

fn centroid(rows: &[Vec3]) -> Vec3 {
    crate::linalg::mean(rows)
}

/// `(seg_i, seg_j)` for helices that stack end to end along the strand.
///
/// Python: `coax_links`. `drop_branches` removes a bKL's projecting hairpin from
/// a KL segment that would otherwise sit at degree 3.
#[must_use]
pub fn coax_links(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    drop_branches: bool,
) -> Vec<(usize, usize)> {
    let own = owner(segments);
    let n = pos.len();
    // Nucleotides inside a KL's declared halves, so a junction run can be told
    // from a hinge.
    let mut klspan: BTreeSet<usize> = BTreeSet::new();
    for kl in kissing_loops {
        for (a, b) in [kl.fwd_range, kl.rev_range] {
            for x in a..=b {
                klspan.insert(x);
            }
        }
    }

    let mut raw: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    for i in 0..n.saturating_sub(1) {
        let Some(&a) = own.get(&i) else { continue };
        let (mut j, mut gap) = (i + 1, 0usize);
        while j < n && !own.contains_key(&j) && gap < MAX_UNPAIRED_GAP {
            j += 1;
            gap += 1;
        }
        if j >= n {
            continue;
        }
        let Some(&b) = own.get(&j) else { continue };
        if b == a {
            continue; // hairpin turn back into the same helix
        }
        if gap > 0 {
            let lo = (i + 1).saturating_sub(HINGE_KL_ADJACENT_NT);
            let hi = (j + HINGE_KL_ADJACENT_NT).min(n);
            if !(lo..hi).any(|x| klspan.contains(&x)) {
                continue; // HINGE: unpaired flex point, not a stack
            }
        }
        let step = norm(sub(pos.row(j), pos.row(j - 1))) * 10.0;
        if step >= CROSSOVER_STEP_ANG {
            continue; // lateral crossover, not a stack
        }
        raw.insert((a.min(b), a.max(b)), step);
    }

    if !drop_branches {
        return raw.into_keys().collect();
    }

    // ITERATE: dropping a branch edge can leave the OTHER end of that same branch
    // still over degree 2, because the projecting hairpin attaches to a stem as
    // well as to the KL segment. Each pass removes the worst-scoring edge at every
    // offending node and recomputes.
    let mut keep = raw;
    for _ in 0..8 {
        let mut deg: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &(a, b) in keep.keys() {
            deg.entry(a).or_default().push(b);
            deg.entry(b).or_default().push(a);
        }
        let over: Vec<usize> = deg
            .iter()
            .filter(|(_, nbs)| nbs.len() > 2)
            .map(|(k, _)| *k)
            .collect();
        if over.is_empty() {
            break;
        }
        let mut drop: BTreeSet<(usize, usize)> = BTreeSet::new();
        for k in over {
            let mk = mids(pos, &segments[k]);
            if mk.len() < 3 {
                continue;
            }
            let ax = crate::linalg::svd_right_centred(&mk).0[0];
            let ck = centroid(&mk);
            let nbs = &deg[&k];
            let mut score: BTreeMap<usize, f64> = BTreeMap::new();
            for &nb in nbs {
                let sep = sub(centroid(&mids(pos, &segments[nb])), ck);
                let d = norm(sep);
                let s = if d > 1e-9 {
                    (crate::geom::dot(crate::linalg::scale(sep, 1.0 / d), ax)).abs()
                } else {
                    0.0
                };
                score.insert(nb, s);
            }
            let mut worst: Vec<usize> = nbs.clone();
            worst.sort_by(|a, b| {
                score[a]
                    .partial_cmp(&score[b])
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            for nb in worst {
                let already: usize = nbs
                    .iter()
                    .filter(|&&x| drop.contains(&(k.min(x), k.max(x))))
                    .count();
                if score[&nb] < BRANCH_ALONG_MIN || nbs.len() - already > 2 {
                    drop.insert((k.min(nb), k.max(nb)));
                }
                let remaining = nbs.len()
                    - nbs
                        .iter()
                        .filter(|&&x| drop.contains(&(k.min(x), k.max(x))))
                        .count();
                if remaining <= 2 {
                    break;
                }
            }
        }
        if drop.is_empty() {
            break;
        }
        for ab in drop {
            keep.remove(&ab);
        }
    }
    keep.into_keys().collect()
}

/// One KL that JOINS two otherwise-separate coaxial runs.
#[derive(Debug, Clone, PartialEq)]
pub struct KlBridge {
    /// Lower segment index.
    pub seg_a: usize,
    /// Upper segment index.
    pub seg_b: usize,
    /// The loop's assignment key.
    pub key: String,
    /// The loop's `dE`.
    pub d_e: f64,
}

/// KLs that bridge two otherwise-separate coaxial runs.
///
/// Python: `kl_bridges`. A clasp KL is a real chain link — it stacks the two
/// halves it holds together — so without it each clasped bundle is enumerated as
/// two chains instead of one (the nanopore gives 17 instead of the designer's 15).
///
/// This is a BRIDGE test, not "add every KL": a loop already sitting INSIDE a coax
/// run needs no extra link, and adding one would close a triangle and push its
/// segment to degree 3. Measured: 3HT gets 0 bridges and stays at 3 chains; the
/// nanopore gets 7 and goes 17 -> 15.
#[must_use]
pub fn kl_bridges(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    links: &[(usize, usize)],
) -> Vec<KlBridge> {
    let own = owner(segments);
    let n = pos.len();
    let mut par: Vec<usize> = (0..segments.len()).collect();
    fn find(par: &mut Vec<usize>, mut x: usize) -> usize {
        while par[x] != x {
            par[x] = par[par[x]];
            x = par[x];
        }
        x
    }
    for &(a, b) in links {
        let (ra, rb) = (find(&mut par, a), find(&mut par, b));
        if ra != rb {
            par[ra] = rb;
        }
    }

    let flanking = |range: (usize, usize)| -> BTreeSet<usize> {
        let (a, b) = range;
        let mut out = BTreeSet::new();
        // Python: `(a-1, a-2, a-3, b+1, b+2, b+3)`, guarded by `0 <= x < len(B)`.
        for d in 1..=3usize {
            if let Some(x) = a.checked_sub(d) {
                if let Some(&s) = own.get(&x) {
                    out.insert(s);
                }
            }
            let x = b + d;
            if x < n {
                if let Some(&s) = own.get(&x) {
                    out.insert(s);
                }
            }
        }
        out
    };

    let mut add = Vec::new();
    for kl in kissing_loops {
        let fa = flanking(kl.fwd_range);
        let fb = flanking(kl.rev_range);
        if fa.is_empty() || fb.is_empty() {
            continue;
        }
        let mut cand: Option<(f64, usize, usize)> = None;
        for &p in &fa {
            for &q in &fb {
                if p == q {
                    continue;
                }
                let d = norm(sub(
                    centroid(&mids(pos, &segments[p])),
                    centroid(&mids(pos, &segments[q])),
                ));
                if cand.is_none_or(|(bd, _, _)| d < bd) {
                    cand = Some((d, p, q));
                }
            }
        }
        let Some((_, p, q)) = cand else { continue };
        if find(&mut par, p) != find(&mut par, q) {
            add.push(KlBridge {
                seg_a: p.min(q),
                seg_b: p.max(q),
                key: kl.key.clone(),
                d_e: kl.d_e,
            });
            let (rp, rq) = (find(&mut par, p), find(&mut par, q));
            if rp != rq {
                par[rp] = rq;
            }
        }
    }
    add
}

/// Coaxial chains as lists of segment indices, largest first, plus the segments
/// that stack with nothing.
///
/// Python: `coax_chains`. `kl_join` adds clasp KLs as chain links; without it a
/// clasped bundle is counted twice.
#[must_use]
pub fn coax_chains(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    drop_branches: bool,
    kl_join: bool,
) -> (Vec<Vec<usize>>, Vec<usize>) {
    let mut links = coax_links(pos, segments, kissing_loops, drop_branches);
    if kl_join {
        let br = kl_bridges(pos, segments, kissing_loops, &links);
        let mut set: BTreeSet<(usize, usize)> = links.into_iter().collect();
        for b in br {
            set.insert((b.seg_a, b.seg_b));
        }
        links = set.into_iter().collect();
    }
    let mut adj: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &(a, b) in &links {
        adj.entry(a).or_default().insert(b);
        adj.entry(b).or_default().insert(a);
    }
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut chains: Vec<Vec<usize>> = Vec::new();
    for s0 in 0..segments.len() {
        if seen.contains(&s0) || !adj.contains_key(&s0) {
            continue;
        }
        let mut comp: BTreeSet<usize> = BTreeSet::new();
        let mut stack = vec![s0];
        while let Some(u) = stack.pop() {
            if !comp.insert(u) {
                continue;
            }
            if let Some(nb) = adj.get(&u) {
                stack.extend(nb.iter().copied().filter(|v| !comp.contains(v)));
            }
        }
        seen.extend(comp.iter().copied());
        chains.push(comp.into_iter().collect());
    }
    // Python: `chains.sort(key=lambda c: -sum(len(segs[j]) for j in c))`. Rust's
    // sort is stable, matching CPython's, so ties keep discovery order.
    chains.sort_by_key(|c| std::cmp::Reverse(c.iter().map(|&j| segments[j].len()).sum::<usize>()));
    let unstacked: Vec<usize> = (0..segments.len())
        .filter(|si| !adj.contains_key(si))
        .collect();
    (chains, unstacked)
}

/// Chain links contributed by a clasp that is OPEN at built geometry.
///
/// Python: `unformed_bridges`. `kl_bridges` deliberately reports TOPOLOGY — which
/// helices the design intends to stack — but a term taking rest lengths from built
/// geometry across such a link does not hold the chain straight, it holds the
/// clasp OPEN. Not used by any adopted term; ported for completeness alongside its
/// caller's flag, which is out of scope.
#[must_use]
pub fn unformed_bridges(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
) -> Vec<(usize, usize)> {
    let links = coax_links(pos, segments, kissing_loops, true);
    let mut out = Vec::new();
    for b in kl_bridges(pos, segments, kissing_loops, &links) {
        if let Some(kl) = kissing_loops.iter().find(|k| k.key == b.key) {
            if kl.pairs.is_empty() {
                continue;
            }
            let gap = kl
                .pairs
                .iter()
                .map(|&(x, y)| pos.dist(x, y))
                .fold(0.0f64, f64::max);
            if gap > UNFORMED_CLASP_NM {
                out.push((b.seg_a, b.seg_b));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two 4-bp helices, strand-adjacent with no gap: one chain.
    #[test]
    fn two_strand_adjacent_helices_form_one_chain() {
        let mut rows: Vec<Vec3> = Vec::new();
        for i in 0..16 {
            rows.push([f64::from(i) * 0.1, 0.0, 0.0]);
        }
        let pos = Positions::from_rows(&rows);
        let segs = vec![
            vec![(0, 7), (1, 6), (2, 5), (3, 4)],
            vec![(8, 15), (9, 14), (10, 13), (11, 12)],
        ];
        let links = coax_links(&pos, &segs, &[], true);
        assert_eq!(
            links,
            vec![(0, 1)],
            "step 7->8 is short and paired both sides"
        );
        let (chains, unstacked) = coax_chains(&pos, &segs, &[], true, true);
        assert_eq!(chains, vec![vec![0, 1]]);
        assert!(unstacked.is_empty());
    }

    /// A step at or beyond the crossover length is not a coaxial continuation.
    #[test]
    fn a_long_step_is_a_crossover_and_breaks_the_chain() {
        let mut rows: Vec<Vec3> = Vec::new();
        for i in 0..8 {
            rows.push([f64::from(i) * 0.1, 0.0, 0.0]);
        }
        // Nucleotide 8 sits 1.0 nm = 10 A from 7, above CROSSOVER_STEP_ANG.
        for i in 0..8 {
            rows.push([f64::from(i) * 0.1, 1.6, 0.0]);
        }
        let pos = Positions::from_rows(&rows);
        let segs = vec![
            vec![(0, 7), (1, 6), (2, 5), (3, 4)],
            vec![(8, 15), (9, 14), (10, 13), (11, 12)],
        ];
        assert!(coax_links(&pos, &segs, &[], true).is_empty());
        let (chains, unstacked) = coax_chains(&pos, &segs, &[], true, true);
        assert!(chains.is_empty());
        assert_eq!(unstacked, vec![0, 1]);
    }
}
