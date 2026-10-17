//! Coaxial helix chains: which helices stack end to end along the strand.
//!
//! Chain links come from the strand walk, not geometric proximity of stack ends: a
//! proximity finder misses stacking relationships that run through a motif.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::geom::{norm, sub, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;

/// Boundary steps at or above this length (Angstrom) are CROSSOVERS — the strand
/// jumping to the adjacent helix — not coaxial continuations.
pub const CROSSOVER_STEP_ANG: f64 = 9.5;

/// Unpaired nucleotides a walk may cross and still call two helices stacked.
///
/// A hairpin turn (4 nt) is rejected by segment identity, not this cap.
pub const MAX_UNPAIRED_GAP: usize = 3;

/// An unpaired run is a junction if adjacent to a KL's declared range, else a hinge (breaks the chain).
///
/// Both are 2 nt, so `MAX_UNPAIRED_GAP` alone cannot distinguish them.
pub const HINGE_KL_ADJACENT_NT: usize = 2;

/// A neighbor whose center offset from a KL segment projects below this fraction
/// onto the KL's own axis is a BRANCH, not a coaxial continuation. In the deposited bKL
/// motif (`model::bkl_motif`) the branch is the helix 5' of the bulge, C5, at 118 deg to
/// the loop axis (|cos| 0.47); the hairpin stem B (14 deg) and the helix 3' of the bulge
/// C3 (170 deg) are the continuations. Continuations and branches separate cleanly on
/// this fraction, and the lowest-scoring neighbor goes first whatever its score.
pub const BRANCH_ALONG_MIN: f64 = 0.45;

/// A clasp whose built gap exceeds this is UNFORMED in the layout, nm.
pub const UNFORMED_CLASP_NM: f64 = 1.5;

/// Segment index owning each nucleotide.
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

/// Base-pair midpoints of one segment.
fn mids(pos: &Positions, seg: &[(usize, usize)]) -> Vec<Vec3> {
    seg.iter()
        .map(|&(a, b)| {
            let (pa, pb) = (pos.row(a), pos.row(b));
            [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]), 0.5 * (pa[2] + pb[2])]
        })
        .collect()
}

fn centroid(rows: &[Vec3]) -> Vec3 {
    crate::linalg::mean(rows)
}

/// `(seg_i, seg_j)` pairs for helices that stack end to end along the strand.
///
/// `drop_branches` removes a bKL's projecting helix (the one 5' of its bulge) from a
/// segment that would sit at degree 3.
#[must_use]
pub fn coax_links(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    drop_branches: bool,
) -> Vec<(usize, usize)> {
    coax_links_in(pos, segments, kissing_loops, drop_branches, None)
}

/// [`coax_links`] with the walk kept inside one unit (`unit` names each nucleotide's: an
/// assembly's copy): two helices of different units never stack by the walk, however the
/// units are placed. `None` walks the whole index range.
fn coax_links_in(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    drop_branches: bool,
    unit: Option<&dyn Fn(usize) -> usize>,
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
        if unit.is_some_and(|u| u(i) != u(j)) {
            continue; // consecutive indices of two units: no strand runs between them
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

    // Iterate: dropping a branch can push its OTHER end over degree 2 too.
    let mut keep = raw;
    for _ in 0..8 {
        let mut deg: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &(a, b) in keep.keys() {
            deg.entry(a).or_default().push(b);
            deg.entry(b).or_default().push(a);
        }
        let over: Vec<usize> =
            deg.iter().filter(|(_, nbs)| nbs.len() > 2).map(|(k, _)| *k).collect();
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
                score[a].partial_cmp(&score[b]).unwrap_or(std::cmp::Ordering::Equal)
            });
            for nb in worst {
                let already: usize =
                    nbs.iter().filter(|&&x| drop.contains(&(k.min(x), k.max(x)))).count();
                if score[&nb] < BRANCH_ALONG_MIN || nbs.len() - already > 2 {
                    drop.insert((k.min(nb), k.max(nb)));
                }
                let remaining = nbs.len()
                    - nbs.iter().filter(|&&x| drop.contains(&(k.min(x), k.max(x)))).count();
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
/// A clasp KL is a real link, not "add every KL": one already inside a run needs no extra link.
#[must_use]
pub fn kl_bridges(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    links: &[(usize, usize)],
) -> Vec<KlBridge> {
    kl_bridges_in(pos, segments, kissing_loops, links, None)
}

/// [`kl_bridges`] with each half's flanking helices taken in the half's own unit only
/// (`unit`: an assembly's copy of each nucleotide); `None` reads the whole index range.
fn kl_bridges_in(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    links: &[(usize, usize)],
    unit: Option<&dyn Fn(usize) -> usize>,
) -> Vec<KlBridge> {
    let own = owner(segments);
    let n = pos.len();
    let mut par: Vec<usize> = (0..segments.len()).collect();
    fn find(par: &mut [usize], mut x: usize) -> usize {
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
        // Flanking segments within 3 nt of either end of the range, in its own unit.
        let mine = |x: usize| unit.is_none_or(|u| u(x) == u(a));
        for d in 1..=3usize {
            if let Some(x) = a.checked_sub(d).filter(|&x| mine(x)) {
                if let Some(&s) = own.get(&x) {
                    out.insert(s);
                }
            }
            let x = b + d;
            if x < n && mine(x) {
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

/// Coaxial chains as segment-index lists, largest first, plus segments that stack with nothing.
///
/// `kl_join` adds clasp KLs as links, or a clasped bundle is counted twice.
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
    chains_from_links(segments, &links)
}

/// [`coax_chains`] for an assembly whose units (copies) `unit` names: stacks are walked, and
/// loops bridged, inside each unit only, so each copy's chains come from its own geometry,
/// which a rigid placement does not change. No chain runs between units: what a join between
/// copies exempts is its own contact, read off its declaration by the term that asks
/// ([`crate::solve::capsule::CapsuleContact::between_copies`]).
#[must_use]
pub fn coax_chains_in_units(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
    unit: &dyn Fn(usize) -> usize,
) -> (Vec<Vec<usize>>, Vec<usize>) {
    let links = coax_links_in(pos, segments, kissing_loops, true, Some(unit));
    let within: Vec<KissingLoop> = kissing_loops
        .iter()
        .filter(|k| unit(k.fwd_range.0) == unit(k.rev_range.0))
        .cloned()
        .collect();
    let mut set: BTreeSet<(usize, usize)> = links.iter().copied().collect();
    for b in kl_bridges_in(pos, segments, &within, &links, Some(unit)) {
        set.insert((b.seg_a, b.seg_b));
    }
    chains_from_links(segments, &set.into_iter().collect::<Vec<_>>())
}

/// Chains from `links` over `segments`: connected components, largest first, plus the
/// segments that stack with nothing.
fn chains_from_links(
    segments: &[Vec<(usize, usize)>],
    links: &[(usize, usize)],
) -> (Vec<Vec<usize>>, Vec<usize>) {
    let mut adj: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &(a, b) in links {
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
    // Sort is stable, so ties keep discovery order.
    chains.sort_by_key(|c| std::cmp::Reverse(c.iter().map(|&j| segments[j].len()).sum::<usize>()));
    let unstacked: Vec<usize> = (0..segments.len()).filter(|si| !adj.contains_key(si)).collect();
    (chains, unstacked)
}

/// The widest of a loop's kissing pairs at `pos`, nm (None when it has no pairs): above
/// [`UNFORMED_CLASP_NM`] the loop is not formed there.
#[must_use]
pub fn clasp_gap_nm(pos: &Positions, kl: &KissingLoop) -> Option<f64> {
    (!kl.pairs.is_empty())
        .then(|| kl.pairs.iter().map(|&(x, y)| pos.dist(x, y)).fold(0.0f64, f64::max))
}

/// Chain links contributed by a clasp that is open at built geometry.
///
/// A rest length taken from built geometry across it holds the clasp open, not straight — never use it directly.
#[must_use]
pub fn unformed_bridges(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    kissing_loops: &[KissingLoop],
) -> Vec<(usize, usize)> {
    let links = coax_links(pos, segments, kissing_loops, true);
    let mut out = Vec::new();
    for b in kl_bridges(pos, segments, kissing_loops, &links) {
        let gap =
            kissing_loops.iter().find(|k| k.key == b.key).and_then(|kl| clasp_gap_nm(pos, kl));
        if gap.is_some_and(|g| g > UNFORMED_CLASP_NM) {
            out.push((b.seg_a, b.seg_b));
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
        let segs =
            vec![vec![(0, 7), (1, 6), (2, 5), (3, 4)], vec![(8, 15), (9, 14), (10, 13), (11, 12)]];
        let links = coax_links(&pos, &segs, &[], true);
        assert_eq!(links, vec![(0, 1)], "step 7->8 is short and paired both sides");
        let (chains, unstacked) = coax_chains(&pos, &segs, &[], true, true);
        assert_eq!(chains, vec![vec![0, 1]]);
        assert!(unstacked.is_empty());
    }

    /// The same two helices as two units (an assembly's copies, 0-7 and 8-15): consecutive
    /// indices across the units are no strand, so they do not stack.
    #[test]
    fn helices_of_two_units_stack_only_through_a_join() {
        let rows: Vec<Vec3> = (0..16).map(|i| [f64::from(i) * 0.1, 0.0, 0.0]).collect();
        let pos = Positions::from_rows(&rows);
        let segs =
            vec![vec![(0, 7), (1, 6), (2, 5), (3, 4)], vec![(8, 15), (9, 14), (10, 13), (11, 12)]];
        let unit = |i: usize| i / 8;
        let (chains, unstacked) = coax_chains_in_units(&pos, &segs, &[], &unit);
        assert!(chains.is_empty(), "{chains:?}");
        assert_eq!(unstacked, vec![0, 1]);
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
        let segs =
            vec![vec![(0, 7), (1, 6), (2, 5), (3, 4)], vec![(8, 15), (9, 14), (10, 13), (11, 12)]];
        assert!(coax_links(&pos, &segs, &[], true).is_empty());
        let (chains, unstacked) = coax_chains(&pos, &segs, &[], true, true);
        assert!(chains.is_empty());
        assert_eq!(unstacked, vec![0, 1]);
    }
}
