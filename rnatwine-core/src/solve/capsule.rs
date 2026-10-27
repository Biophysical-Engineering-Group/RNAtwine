//! Volumetric exclusion between helices via chains of capsules (cylinders with
//! hemispherical caps) along each helix centerline, using `0.5 k (R - d)^2` in
//! segment-to-segment distance `d`, monotone in separation.
//!
//! This is the only steric term in the adopted solved energy; point repulsion can
//! reach zero when helices interpenetrate, so it cannot prevent that alone.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeSet, HashMap, HashSet};

use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::{add, scale};

/// Nucleotides a strand-capsule parent search will walk before giving up.
///
/// A linker emerging from a helix inherits that helix's coaxial chain by construction.
pub const STRAND_PARENT_WINDOW: usize = 12;

/// Single-strand capsule radius, nm — a C1'-C1' bound, not a helix's half-width.
pub const SINGLE_STRAND_RADIUS_NM: f64 = 0.30;

/// Nucleotides per single-strand capsule.
///
/// 2 keeps each capsule to one backbone step, since a lone strand is flexible.
pub const NT_PER_STRAND_CAPSULE: usize = 2;

/// Helix capsule radius, nm — the geometric A-form half-width.
///
/// Do not tune to experimental packing distances: this model lacks attractive packing, so fitting would mask a missing attraction as exclusion.
pub const HELIX_RADIUS_NM: f64 = 1.00;

/// Base pairs per capsule along a helix.
///
/// Short enough to track a bent helix well, long enough to limit pair count.
pub const BP_PER_CAPSULE: usize = 4;

/// Smoothing window for centerline extraction, bp.
///
/// One helical turn; cancels the base-pair-midpoint spiral that makes short-stem axis fits unreliable.
pub const TURN_BP: usize = 11;

/// Capsule stiffness, pN/nm.
///
/// Matched to `K_REP_DEFAULT` so volume overlap and point clash are priced comparably.
pub const K_CYL: f64 = 6000.0;

/// Minimum backbone separation, in nucleotides, for two capsules to interact.
///
/// Capsules on coaxially connected helices are skipped: they are meant to touch end to end.
pub const MIN_NT_SEPARATION: usize = 6;

/// Default margin below the built separation for a floored rest distance, nm.
pub const FLOOR_MARGIN_NM: f64 = 0.02;

/// A sparse row of the centerline map `W`: `(nucleotide, weight)` pairs.
///
/// Kept sparse throughout since each node draws on only one helical turn.
pub type WRow = Vec<(usize, f64)>;

/// The capsule chain geometry: nodes, capsules, and which pairs may interact.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CapsuleData {
    /// Centreline map, one sparse row per node: `node_k = sum_i W[k][i] * pos[i]`.
    pub w: Vec<WRow>,
    /// Node index pairs forming each capsule's two endpoints.
    pub caps: Vec<(usize, usize)>,
    /// Which helix (or strand run) each capsule belongs to.
    pub cap_helix: Vec<usize>,
    /// Nucleotide indices under each capsule, sorted and deduplicated.
    pub cap_nt: Vec<Vec<usize>>,
    /// Per-capsule radius, nm.
    pub radius: Vec<f64>,
    /// Which caged motif each capsule belongs to, or `None` for a helix or free-strand
    /// capsule. A motif's capsules share one group, so they never repel each other:
    /// the cage already declares every distance inside it.
    pub cap_motif: Vec<Option<usize>>,
    /// Capsule index pairs eligible to interact.
    pub pairs: Vec<(usize, usize)>,
    /// First nucleotide of each strand, ascending, as `Strands::starts` gives them; empty for
    /// one strand. A strand run, a backbone gap and a strand capsule's parent search all stop
    /// at a start: two molecules are not one backbone.
    pub strand_starts: Vec<usize>,
    /// Nucleotide count the map was built against.
    pub n_nt: usize,
}

/// Moving-average operator with edge clamping, as sparse rows.
///
/// Edge indices clamp to `[0, n-1]`, deliberately duplicating weight at the boundary rather than bending the centerline outward.
#[must_use]
pub fn smoothing_matrix(n: usize, window: usize) -> Vec<WRow> {
    if n == 0 {
        return Vec::new();
    }
    let mut w = window.min(if n % 2 == 1 { n } else { n.saturating_sub(1) });
    if w < 1 {
        w = 1;
    }
    let half = w / 2;
    let span = 2 * half + 1;
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let mut acc: HashMap<usize, f64> = HashMap::new();
        for d in 0..span {
            let raw = k as isize - half as isize + d as isize;
            let j = raw.clamp(0, n as isize - 1) as usize;
            *acc.entry(j).or_insert(0.0) += 1.0 / span as f64;
        }
        let mut row: WRow = acc.into_iter().collect();
        row.sort_by_key(|&(j, _)| j);
        out.push(row);
    }
    out
}

/// Build the capsule chain for every helix, plus the linear map that makes it.
///
/// Stacks shorter than `min_bp` are skipped: too short for a reliable centerline.
#[must_use]
pub fn build_capsules(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    min_bp: usize,
    bp_per_capsule: usize,
    radius_nm: f64,
    turn_bp: usize,
) -> CapsuleData {
    let n_nt = pos.len();
    let mut w: Vec<WRow> = Vec::new();
    let mut caps = Vec::new();
    let mut cap_helix = Vec::new();
    let mut cap_nt: Vec<Vec<usize>> = Vec::new();

    for (h, st) in segments.iter().enumerate() {
        if st.len() < min_bp {
            continue;
        }
        let n_bp = st.len();
        // C = smoothing @ Mid: row k spreads smoothing weights over pair k's midpoint weights.
        let sm = smoothing_matrix(n_bp, turn_bp);
        let centreline: Vec<WRow> = sm
            .iter()
            .map(|srow| {
                let mut acc: HashMap<usize, f64> = HashMap::new();
                for &(bp, sw) in srow {
                    let (i, j) = st[bp];
                    *acc.entry(i).or_insert(0.0) += 0.5 * sw;
                    *acc.entry(j).or_insert(0.0) += 0.5 * sw;
                }
                let mut row: WRow = acc.into_iter().collect();
                row.sort_by_key(|&(i, _)| i);
                row
            })
            .collect();

        // Sample every `bp_per_capsule`, always including the last base pair.
        let mut idx: Vec<usize> = (0..n_bp).step_by(bp_per_capsule).collect();
        if *idx.last().expect("n_bp >= min_bp >= 1") != n_bp - 1 {
            idx.push(n_bp - 1);
        }
        let base = w.len();
        for &k in &idx {
            w.push(centreline[k].clone());
        }
        for a in 0..idx.len().saturating_sub(1) {
            caps.push((base + a, base + a + 1));
            cap_helix.push(h);
            let (lo, hi) = (idx[a], idx[a + 1]);
            let mut nt: Vec<usize> = st[lo..=hi].iter().flat_map(|&(i, j)| [i, j]).collect();
            nt.sort_unstable();
            nt.dedup();
            cap_nt.push(nt);
        }
    }

    let radius = vec![radius_nm; caps.len()];
    let cap_motif = vec![None; caps.len()];
    let mut data = CapsuleData {
        w,
        caps,
        cap_helix,
        cap_nt,
        radius,
        cap_motif,
        pairs: Vec::new(),
        strand_starts: Vec::new(),
        n_nt,
    };
    data.pairs = eligible_pairs(&data, None);
    data
}

/// Capsule pairs allowed to interact, used by every rebuild.
///
/// All three tests (different helix, no shared nucleotides, more than `MIN_NT_SEPARATION` nt apart) must be applied together, or capsule energy gets stuck against covalently attached helices.
#[must_use]
pub fn eligible_pairs(
    data: &CapsuleData,
    groups: Option<&[BTreeSet<usize>]>,
) -> Vec<(usize, usize)> {
    pairs_with(data, groups, None)
}

/// [`eligible_pairs`], with the same-helix and same-group exemptions limited to capsules
/// within `reach` of each other when a reach table is given ([`chain_reach`]).
fn pairs_with(
    data: &CapsuleData,
    groups: Option<&[BTreeSet<usize>]>,
    reach: Option<&[Option<BTreeSet<usize>>]>,
) -> Vec<(usize, usize)> {
    // Whether an exemption holds between two capsules: always without a reach table, and with
    // one only when one lies within the other's reach (helix, strand and motif capsules alike).
    let near = |a: usize, b: usize| match reach.map(|r| (&r[a], &r[b])) {
        Some((Some(ra), Some(_))) => data.cap_nt[b].iter().any(|i| ra.contains(i)),
        _ => true,
    };
    let n = data.caps.len();
    let mut out = Vec::new();
    for a in 0..n {
        let na = &data.cap_nt[a];
        for b in (a + 1)..n {
            if data.cap_helix[a] == data.cap_helix[b] && near(a, b) {
                continue;
            }
            let nb = &data.cap_nt[b];
            if shares_any(na, nb) {
                continue;
            }
            if min_nt_gap(na, nb, &data.strand_starts) <= MIN_NT_SEPARATION {
                continue;
            }
            if let Some(g) = groups {
                let (ga, gb) = (&g[a], &g[b]);
                if !ga.is_empty()
                    && !gb.is_empty()
                    && ga.intersection(gb).next().is_some()
                    && near(a, b)
                {
                    continue;
                }
            }
            out.push((a, b));
        }
    }
    out
}

fn shares_any(a: &[usize], b: &[usize]) -> bool {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Equal => return true,
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
        }
    }
    false
}

/// Minimum `|x - y|` over two sorted index lists.
fn min_nt_gap(a: &[usize], b: &[usize], starts: &[usize]) -> usize {
    if starts.len() > 1 {
        // Nucleotides on different strands are no distance apart along any backbone.
        let on = |i: usize| strand_index(starts, i);
        return a
            .iter()
            .flat_map(|&x| b.iter().filter(move |&&y| on(x) == on(y)).map(move |&y| x.abs_diff(y)))
            .min()
            .unwrap_or(usize::MAX);
    }
    let (mut i, mut j, mut best) = (0, 0, usize::MAX);
    while i < a.len() && j < b.len() {
        best = best.min(a[i].abs_diff(b[j]));
        if best == 0 {
            return 0;
        }
        if a[i] < b[j] {
            i += 1;
        } else {
            j += 1;
        }
    }
    best
}

/// Eligible pairs, additionally dropping any pair sharing a group.
///
/// Delegates to [`eligible_pairs`] so all three tests stay applied together.
#[must_use]
pub fn pairs_excluding_groups(
    data: &CapsuleData,
    groups: &[BTreeSet<usize>],
) -> Vec<(usize, usize)> {
    eligible_pairs(data, Some(groups))
}

/// Stacking steps along a coaxial chain within which two of its helix capsules may overlap.
///
/// Seven steps of the A-form rise ([`crate::solve::twist::RISE_NM`]) make one helix diameter,
/// twice [`HELIX_RADIUS_NM`]: capsules farther apart along a straight or smoothly bent chain
/// never touch, and meet only where the chain folds back on itself.
pub const CHAIN_OVERLAP_STEPS: usize = 7;

/// For each capsule, the nucleotides within `steps` stacking steps of it; `None` only for a
/// capsule with no nucleotides. Helix, strand and motif capsules alike (since 2026-10-17: before,
/// a strand or motif capsule kept its group's whole exemption, so an unpaired run on one
/// coaxial chain never repelled the chain beyond the window).
///
/// A step is one covalent link (`linked(i)`: `i` joins `i + 1`) and a pair of `segments` is one
/// place, so a step along a stack advances one base pair, and a stack stacked end to end on the
/// next through a covalent link is one step further on.
#[must_use]
pub fn chain_reach(
    data: &CapsuleData,
    segments: &[Vec<(usize, usize)>],
    linked: &dyn Fn(usize) -> bool,
    steps: usize,
) -> Vec<Option<BTreeSet<usize>>> {
    let n = data.n_nt;
    let mut partner = vec![usize::MAX; n];
    for &(a, b) in segments.iter().flatten() {
        if a < n && b < n {
            partner[a] = b;
            partner[b] = a;
        }
    }
    let enter = |i: usize, seen: &mut BTreeSet<usize>, next: &mut Vec<usize>| {
        for x in [i, partner[i]] {
            if x != usize::MAX && seen.insert(x) {
                next.push(x);
            }
        }
    };
    data.cap_nt
        .iter()
        .map(|nt| {
            if nt.is_empty() || nt.iter().any(|&i| i >= n) {
                return None;
            }
            let mut seen = BTreeSet::new();
            let mut front = Vec::new();
            for &i in nt {
                enter(i, &mut seen, &mut front);
            }
            for _ in 0..steps {
                let mut next = Vec::new();
                for &i in &front {
                    if i + 1 < n && linked(i) {
                        enter(i + 1, &mut seen, &mut next);
                    }
                    if i > 0 && linked(i - 1) {
                        enter(i - 1, &mut seen, &mut next);
                    }
                }
                front = next;
            }
            Some(seen)
        })
        .collect()
}

/// Eligible pairs with the same-helix and same-group exemptions limited to capsules within
/// `reach` of each other ([`chain_reach`]): farther along its own chain than that, a capsule
/// repels the rest of the chain, so a chain cannot fold back through itself. The other two
/// tests of [`eligible_pairs`] still apply; `reach` holds one entry per capsule.
#[must_use]
pub fn pairs_along_chains(
    data: &CapsuleData,
    groups: &[BTreeSet<usize>],
    reach: &[Option<BTreeSet<usize>>],
) -> Vec<(usize, usize)> {
    pairs_with(data, Some(groups), Some(reach))
}

/// Strand of nucleotide `i` under `starts` ([`CapsuleData::strand_starts`]): any index that is
/// equal for two nucleotides exactly when they share a strand.
fn strand_index(starts: &[usize], i: usize) -> usize {
    starts.partition_point(|&s| s <= i)
}

/// Consecutive runs of nucleotides that no capsule covers, each within one strand.
///
/// Covers unpaired backbone and stacks shorter than `min_bp`; both still occupy space. A run
/// ends at a strand start ([`CapsuleData::strand_starts`]), or one capsule would bridge the
/// gap between two molecules' free ends.
#[must_use]
pub fn uncovered_runs(data: &CapsuleData, n_nt: usize) -> Vec<Vec<usize>> {
    let mut covered = HashSet::new();
    for arr in &data.cap_nt {
        covered.extend(arr.iter().copied());
    }
    let mut runs = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    for i in 0..n_nt {
        if !cur.is_empty() && data.strand_starts.binary_search(&i).is_ok() {
            runs.push(std::mem::take(&mut cur));
        }
        if covered.contains(&i) {
            if !cur.is_empty() {
                runs.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(i);
        }
    }
    if !cur.is_empty() {
        runs.push(cur);
    }
    runs
}

/// Append single-strand capsules over `runs`.
///
/// Nodes are raw nucleotide positions, not smoothed midpoints; a single-nucleotide run still gets a degenerate zero-length capsule, handled by [`seg_seg`] as a point.
#[must_use]
pub fn add_strand_capsules(
    data: &CapsuleData,
    runs: &[Vec<usize>],
    radius_nm: f64,
    nt_per: usize,
) -> CapsuleData {
    add_run_capsules(data, runs, radius_nm, nt_per, None)
}

/// Append capsules over `runs` of one caged motif, at the motif's own radius.
///
/// Same chain as [`add_strand_capsules`]; what differs is the radius, which the motif's
/// declared geometry supplies, and the motif tag, which [`capsule_groups`] turns into a
/// group of the motif's own instead of the flanking helix's coaxial chain.
#[must_use]
pub fn add_motif_capsules(
    data: &CapsuleData,
    runs: &[Vec<usize>],
    radius_nm: f64,
    nt_per: usize,
    motif: usize,
) -> CapsuleData {
    add_run_capsules(data, runs, radius_nm, nt_per, Some(motif))
}

/// Append one capsule chain per run, tagged with the motif it belongs to.
fn add_run_capsules(
    data: &CapsuleData,
    runs: &[Vec<usize>],
    radius_nm: f64,
    nt_per: usize,
    motif: Option<usize>,
) -> CapsuleData {
    let mut out = data.clone();
    let mut h = out.cap_helix.iter().copied().max().map_or(0, |m| m + 1);

    for run in runs {
        if run.is_empty() {
            continue;
        }
        let mut idx: Vec<usize> = (0..run.len()).step_by(nt_per).collect();
        if *idx.last().expect("run is non-empty") != run.len() - 1 {
            idx.push(run.len() - 1);
        }
        let base = out.w.len();
        for &k in &idx {
            out.w.push(vec![(run[k], 1.0)]);
        }
        if idx.len() == 1 {
            out.caps.push((base, base));
            out.cap_helix.push(h);
            out.cap_nt.push(vec![run[0]]);
            out.radius.push(radius_nm);
            out.cap_motif.push(motif);
        } else {
            for a in 0..idx.len() - 1 {
                out.caps.push((base + a, base + a + 1));
                out.cap_helix.push(h);
                out.cap_nt.push(run[idx[a]..=idx[a + 1]].to_vec());
                out.radius.push(radius_nm);
                out.cap_motif.push(motif);
            }
        }
        h += 1;
    }
    out.pairs = eligible_pairs(&out, None);
    out
}

/// One caged motif's steric envelope: which nucleotides it covers and how wide they are.
#[derive(Debug, Clone, PartialEq)]
pub struct MotifEnvelope {
    /// The motif's nucleotides, in any order.
    pub sites: Vec<usize>,
    /// Capsule radius, nm, from [`motif_radius_nm`].
    pub radius_nm: f64,
}

/// A caged motif's capsule radius, nm: half the closest approach between two of its own
/// DECLARED sites that are not covalent neighbors.
///
/// A capsule chain whose nodes are the sites themselves is self-consistent exactly up to
/// this radius; larger would read the motif's own declared geometry as overlapping itself.
/// Covalent neighbors are excluded because a backbone step is meant to touch, the same
/// exclusion [`MIN_NT_SEPARATION`] makes between capsules.
///
/// `None` when the motif declares fewer than two non-adjacent sites, or its closest
/// approach is not positive.
#[must_use]
pub fn motif_radius_nm(sites: &[usize], declared_nm: &[[f64; 3]]) -> Option<f64> {
    if sites.len() != declared_nm.len() {
        return None;
    }
    let mut best = f64::INFINITY;
    for i in 0..sites.len() {
        for j in i + 1..sites.len() {
            if sites[i].abs_diff(sites[j]) <= 1 {
                continue;
            }
            best = best.min(norm(sub(declared_nm[i], declared_nm[j])));
        }
    }
    (best.is_finite() && best > 0.0).then_some(0.5 * best)
}

/// Skin of the capsule neighbor list, nm: a pair is listed when its midpoints are within
/// reach plus this, and the list stands until some node has moved a quarter of it.
pub const PAIR_LIST_SKIN_NM: f64 = 1.2;

/// The pairs that can touch, cached between evaluations.
///
/// A pair contributes only when its capsule midpoints are closer than `half_a + half_b +
/// rest` (the prefilter both evaluation paths apply). A node moving `delta` moves a
/// midpoint and changes a half-length by at most `delta` each, so a pair's midpoint gap
/// shrinks and its reach grows by at most `2 delta` each. Listing every pair within reach
/// plus [`PAIR_LIST_SKIN_NM`] therefore covers every pair that can contribute until some
/// node has moved `skin / 4`; then it is rebuilt. Listed pairs are kept in pair order and
/// evaluated exactly as the full loop does, so energy and gradient are bit-identical.
#[derive(Debug, Clone, Default)]
pub struct PairList {
    /// Node positions the list was built at; empty before the first build.
    built_at: Vec<Vec3>,
    /// Indices into `CapsuleData::pairs`, ascending.
    idx: Vec<usize>,
    pub n_rebuild: usize,
    pub n_eval: usize,
}

impl PartialEq for PairList {
    /// A cache: two terms are equal whatever each has cached.
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// Closest approach between two segments: `(distance, s, t, delta)`.
///
/// Uses Ericson's three-step clamp (solve s, clamp; recompute t, clamp; recompute s, clamp); this exact order is load-bearing since a different order yields a different valid closest pair and gradient.
#[must_use]
pub fn seg_seg(p1: Vec3, q1: Vec3, p2: Vec3, q2: Vec3) -> (f64, f64, f64, Vec3) {
    let d1 = sub(q1, p1);
    let d2 = sub(q2, p2);
    let r = sub(p1, p2);
    let a = crate::geom::dot(d1, d1);
    let e = crate::geom::dot(d2, d2);
    let f = crate::geom::dot(d2, r);
    let c = crate::geom::dot(d1, r);
    let b = crate::geom::dot(d1, d2);
    let den = a * e - b * b;
    let mut s = if den > 1e-12 { ((b * f - c * e) / den).clamp(0.0, 1.0) } else { 0.0 };
    let t = ((b * s + f) / if e > 1e-12 { e } else { 1.0 }).clamp(0.0, 1.0);
    s = ((b * t - c) / if a > 1e-12 { a } else { 1.0 }).clamp(0.0, 1.0);
    let delta = sub(add(p1, scale(d1, s)), add(p2, scale(d2, t)));
    (norm(delta), s, t, delta)
}

/// Volumetric exclusion term.
#[derive(Debug, Clone, PartialEq)]
pub struct CapsuleContact {
    pub data: CapsuleData,
    /// Stiffness, pN/nm.
    pub k: f64,
    /// Per-pair rest distance, nm — normally `r_a + r_b`, floored where the design
    /// is already tighter.
    pub rest: Vec<f64>,
    /// Per-pair separation at the built geometry, nm.
    pub d_built: Vec<f64>,
    /// Coaxial-chain group per capsule, when grouping was applied.
    pub groups: Option<Vec<BTreeSet<usize>>>,
    /// Pairs before group exclusion, for diagnostics.
    pub n_pairs_before_group: usize,
    /// Pairs on one coaxial chain or helix, farther apart than [`CHAIN_OVERLAP_STEPS`], that
    /// the whole-chain exemption would have dropped; zero without a reach table.
    pub n_chain_pairs: usize,
    /// How many rest distances were floored below `r_a + r_b`.
    pub n_floored: usize,
    /// How many floors between copies of an assembly were removed
    /// ([`CapsuleContact::between_copies`]).
    pub n_unfloored_between_copies: usize,
    /// How many pairs between copies were floored at a declared join's seat
    /// ([`CapsuleContact::between_copies`]).
    pub n_seated_between_copies: usize,
    /// How many pairs between copies were two one-copy capsules holding a declared join's two
    /// sides (motif footprint included), read at its seat ([`CapsuleContact::between_copies`]).
    pub n_join_contacts: usize,
    pub n_strand_caps: usize,
    /// Capsules over helices (and kissing-loop pseudo-segments), the first this many: the
    /// free-strand and motif capsules follow them.
    pub n_helix_caps: usize,
    /// Capsules added over caged motifs, and the radius each motif was given, nm.
    pub motif_caps: Vec<(usize, f64)>,
    /// Nucleotides those capsules cover.
    pub n_motif_nt: usize,
    /// Eligible pairs with a motif capsule on one side.
    pub n_motif_pairs: usize,
    /// Nucleotides uncovered before strand capsules were added.
    pub n_uncovered_before: usize,
    pub cover_all: bool,
    pub n_nt: usize,
    /// The neighbor list the solver's evaluations go through.
    pub list: PairList,
}

/// A join between two copies as [`CapsuleContact::between_copies`] reads it: the copy the seat
/// holds still, the copy it moves, and the seat (rotation, translation) taking the second's
/// built rows to the first's frame.
pub type JoinSeat = (usize, usize, (crate::linalg::Mat3, Vec3));

impl CapsuleContact {
    /// The pairs between copies of an assembly (laid out as `layout`, built at `pos0`) as its
    /// declared joins define them, never its placement. A pair within one copy keeps its floor,
    /// read from that copy's own geometry, which a rigid placement does not change. A pair
    /// between two copies a join connects is floored at its separation with the one copy seated
    /// on the other by that join (`joins`: each inter-copy join's halves, its copies and the seat
    /// taking the second copy's built rows to the first's frame,
    /// [`crate::model::assembly::JoinPlan::seat_nm`], placed on the join's own motif) when its
    /// two capsules, each of one copy, hold the join's two sides ([`JoinHalves::owns`]: its
    /// halves, flanks, nick partners and motif footprint: every contact the join's motif
    /// holds), a helix capsule by any nucleotide of a side and a free-strand or motif capsule by
    /// a nucleotide of the join's motif footprint (a flank strand the motif does not place, as a
    /// duplex join's, keeps the full distance: the seat leaves it where the drawn tile has it),
    /// or when it holds the joined loop's interface
    /// capsule (one covering nucleotides of both copies), read at the seat of the join that
    /// capsule belongs to (the one whose two halves it holds; the first join between its copies
    /// only when none does). A pair more than one join holds takes the larger of their seated
    /// separations, whatever order the joins are listed in. Every other pair between copies
    /// takes its full contact distance `r_a + r_b`: a floor read from any arrangement of two
    /// copies would make their overlap there free. Returns how many floors it changed from the
    /// placement's.
    ///
    /// [`JoinHalves::owns`]: crate::model::assembly::JoinHalves::owns
    pub fn between_copies(
        &mut self,
        layout: &crate::model::assembly::CopyLayout,
        pos0: &Positions,
        joins: &[(crate::model::assembly::JoinHalves, JoinSeat)],
        floor_margin_nm: f64,
    ) -> usize {
        if layout.is_empty() {
            return 0;
        }
        let copies_of = |c: usize| -> BTreeSet<usize> {
            self.data.cap_nt[c].iter().map(|&i| layout.copy_of(i)).collect()
        };
        // Each capsule's join sides: (join, fwd side?) for every join one of whose sides
        // ([`JoinHalves::side`]: half, flanks, nick partners and motif footprint) it holds.
        let mut side_of: std::collections::BTreeMap<usize, Vec<(usize, bool)>> =
            std::collections::BTreeMap::new();
        for (s, (h, _)) in joins.iter().enumerate() {
            for fwd_side in [true, false] {
                for x in h.side(fwd_side) {
                    side_of.entry(x).or_default().push((s, fwd_side));
                }
            }
        }
        // The same over each join's motif footprint only: what the motif places on its seat.
        let mut motif_side_of: std::collections::BTreeMap<usize, Vec<(usize, bool)>> =
            std::collections::BTreeMap::new();
        for (s, (h, _)) in joins.iter().enumerate() {
            for (fwd_side, nts) in [(true, &h.fwd_motif), (false, &h.rev_motif)] {
                for &x in nts {
                    motif_side_of.entry(x).or_default().push((s, fwd_side));
                }
            }
        }
        // A helix capsule holds a side by any of its nucleotides; a free-strand or motif capsule
        // only by a motif site, where the join's motif defines its geometry.
        let sides = |c: usize| -> BTreeSet<(usize, bool)> {
            let by = if c < self.n_helix_caps { &side_of } else { &motif_side_of };
            self.data.cap_nt[c].iter().filter_map(|i| by.get(i)).flatten().copied().collect()
        };
        // Every join whose two sides capsules `a` and `b` hold, one each: the join's own
        // contact, read at its seat. Never the listing order of the joins.
        let owners = |a: usize, b: usize| -> Vec<usize> {
            let (sa, sb) = (sides(a), sides(b));
            let mut out: Vec<usize> =
                sa.iter().filter(|&&(s, f)| sb.contains(&(s, !f))).map(|&(s, _)| s).collect();
            out.sort_unstable();
            out.dedup();
            out
        };
        // The join an interface capsule belongs to: the one whose two halves it holds, one
        // nucleotide of each copy. Never the listing order of the joins: two joins between the
        // same two copies (a mutual clasp) each floor their own loop's interface.
        let interface_owner = |c: usize| {
            let n = &self.data.cap_nt[c];
            joins.iter().position(|(h, _)| {
                n.iter().any(|&i| {
                    n.iter().any(|&j| layout.copy_of(i) != layout.copy_of(j) && h.owns(i, j))
                })
            })
        };
        // PROBE C3 (scratch tree only, PROBE_C3=1): each join's motif set. Its footprint capsules
        // (any capsule holding a nucleotide of the join's motif footprint, either copy, and its
        // interface capsules) and the shell (capsules in full contact with a footprint capsule of
        // the other copy at the join's seated geometry). A between-copy pair of the join's two
        // copies is unscored when one capsule is a footprint capsule and the other is a footprint
        // or shell capsule; every other pair keeps the treatment below.
        let c3 = std::env::var("PROBE_C3").is_ok_and(|v| v == "1");
        let seated_nodes = |s: usize| -> Vec<Vec3> {
            let (h, (_, q, pose)) = &joins[s];
            let mut rows: Vec<Vec3> = (0..pos0.len())
                .map(|x| {
                    let p = pos0.row(x);
                    if layout.copy_of(x) == *q {
                        add(crate::linalg::mat_vec(&pose.0, p), pose.1)
                    } else {
                        p
                    }
                })
                .collect();
            if h.motif_loop >= 3 && h.motif_sites.len() >= h.motif_loop {
                let (lp, _) = h.motif_sites.split_at(h.motif_loop);
                let src: Vec<Vec3> = lp.iter().map(|&(_, v)| v).collect();
                let dst: Vec<Vec3> = lp.iter().map(|&(n, _)| rows[n]).collect();
                let (r, t) = crate::linalg::rigid_align(&src, &dst);
                let at = |v: Vec3| add(crate::linalg::mat_vec(&r, v), t);
                for run in &h.motif_helices {
                    let ends: Vec<(usize, Vec3)> = h
                        .motif_sites
                        .iter()
                        .skip(h.motif_loop)
                        .filter(|(n, _)| run.binary_search(n).is_ok())
                        .map(|&(n, v)| (n, at(v)))
                        .collect();
                    if ends.len() < 3 {
                        continue;
                    }
                    let from: Vec<Vec3> = ends.iter().map(|&(n, _)| rows[n]).collect();
                    let to: Vec<Vec3> = ends.iter().map(|&(_, v)| v).collect();
                    let (rh, th) = crate::linalg::rigid_align(&from, &to);
                    for &n in run {
                        rows[n] = add(crate::linalg::mat_vec(&rh, rows[n]), th);
                    }
                }
                for &(n, v) in &h.motif_sites {
                    rows[n] = at(v);
                }
            }
            self.nodes(&Positions::from_rows(&rows))
        };
        let ncap = self.data.cap_nt.len();
        let mut fp_of: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); joins.len()];
        let mut shell_of: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); joins.len()];
        if c3 {
            let mut nt_join: std::collections::BTreeMap<usize, Vec<usize>> =
                std::collections::BTreeMap::new();
            for (s, (h, _)) in joins.iter().enumerate() {
                for &x in h.fwd_motif.iter().chain(&h.rev_motif) {
                    nt_join.entry(x).or_default().push(s);
                }
            }
            for cidx in 0..ncap {
                for i in &self.data.cap_nt[cidx] {
                    for &s in nt_join.get(i).into_iter().flatten() {
                        fp_of[s].insert(cidx);
                    }
                }
                if copies_of(cidx).len() > 1 {
                    let n = &self.data.cap_nt[cidx];
                    for (s, (h, _)) in joins.iter().enumerate() {
                        if n.iter().any(|&i| {
                            n.iter()
                                .any(|&j| layout.copy_of(i) != layout.copy_of(j) && h.owns(i, j))
                        }) {
                            fp_of[s].insert(cidx);
                        }
                    }
                }
            }
            for s in 0..joins.len() {
                let (_, (p, q, _)) = &joins[s];
                let nodes = seated_nodes(s);
                for &(a, b) in &self.data.pairs {
                    let mut ks = copies_of(a);
                    ks.extend(copies_of(b));
                    if ks != BTreeSet::from([*p, *q]) {
                        continue;
                    }
                    let (fa, fb) = (fp_of[s].contains(&a), fp_of[s].contains(&b));
                    if fa == fb {
                        continue;
                    }
                    let (a0, a1) = self.data.caps[a];
                    let (b0, b1) = self.data.caps[b];
                    let d = seg_seg(nodes[a0], nodes[a1], nodes[b0], nodes[b1]).0;
                    if d < self.data.radius[a] + self.data.radius[b] {
                        shell_of[s].insert(if fa { b } else { a });
                    }
                }
            }
        }
        let mut n_c3_unscored = 0usize;
        // Each join's seated geometry: the second copy's rows moved onto the first, the nodes
        // read there; built once per join, when a pair needs it.
        let mut seated: Vec<Option<Vec<Vec3>>> = vec![None; joins.len()];
        let (mut changed, mut at_seat, mut own) = (0, 0, 0);
        for i in 0..self.data.pairs.len() {
            let (a, b) = self.data.pairs[i];
            let mut ks = copies_of(a);
            ks.extend(copies_of(b));
            if ks.len() < 2 {
                continue;
            }
            let full = self.data.radius[a] + self.data.radius[b];
            let single = copies_of(a).len() == 1 && copies_of(b).len() == 1;
            let interface = !single;
            if c3 {
                let skip = joins.iter().enumerate().any(|(s, (_, (p, q, _)))| {
                    ks == BTreeSet::from([*p, *q])
                        && ((fp_of[s].contains(&a)
                            && (fp_of[s].contains(&b) || shell_of[s].contains(&b)))
                            || (fp_of[s].contains(&b)
                                && (fp_of[s].contains(&a) || shell_of[s].contains(&a))))
                });
                if skip {
                    n_c3_unscored += 1;
                    if self.rest[i] != 0.0 {
                        self.rest[i] = 0.0;
                        changed += 1;
                    }
                    continue;
                }
            }
            // The joins that define the pair: for two one-copy capsules, every join whose own
            // contact they are (its two sides, motif footprint included; a free-strand or motif
            // capsule by a motif site); for a pair with an interface capsule, the join that capsule belongs to (both,
            // for two interface capsules of different joins), else the first join between its two
            // copies. Any other pair between copies takes the full distance.
            let seats: Vec<usize> = if single {
                let s = owners(a, b);
                own += usize::from(!s.is_empty());
                s
            } else if interface && ks.len() == 2 {
                let between = |s: &usize| {
                    let (_, (p, q, _)) = &joins[*s];
                    p != q && ks.contains(p) && ks.contains(q)
                };
                let mut s: Vec<usize> = [a, b]
                    .into_iter()
                    .filter(|&c| copies_of(c).len() > 1)
                    .filter_map(&interface_owner)
                    .filter(between)
                    .collect();
                s.sort_unstable();
                s.dedup();
                if s.is_empty() {
                    s.extend((0..joins.len()).find(between));
                }
                s
            } else {
                Vec::new()
            };
            let rest = if seats.is_empty() {
                full
            } else {
                let mut d = f64::NEG_INFINITY;
                for &s in &seats {
                    let nodes = seated[s].get_or_insert_with(|| {
                        let (h, (_, q, pose)) = &joins[s];
                        let mut rows: Vec<Vec3> = (0..pos0.len())
                            .map(|x| {
                                let p = pos0.row(x);
                                if layout.copy_of(x) == *q {
                                    add(crate::linalg::mat_vec(&pose.0, p), pose.1)
                                } else {
                                    p
                                }
                            })
                            .collect();
                        // The join's own motif seats its footprint: the motif's sites, fitted
                        // on the seated loop, stand in for the drawn ones, so its contacts are
                        // read where its cage holds them.
                        // An abutting helix follows its terminal pairs' sites rigidly.
                        if h.motif_loop >= 3 && h.motif_sites.len() >= h.motif_loop {
                            let (lp, _) = h.motif_sites.split_at(h.motif_loop);
                            let src: Vec<Vec3> = lp.iter().map(|&(_, v)| v).collect();
                            let dst: Vec<Vec3> = lp.iter().map(|&(n, _)| rows[n]).collect();
                            let (r, t) = crate::linalg::rigid_align(&src, &dst);
                            let at = |v: Vec3| add(crate::linalg::mat_vec(&r, v), t);
                            for run in &h.motif_helices {
                                let ends: Vec<(usize, Vec3)> = h
                                    .motif_sites
                                    .iter()
                                    .skip(h.motif_loop)
                                    .filter(|(n, _)| run.binary_search(n).is_ok())
                                    .map(|&(n, v)| (n, at(v)))
                                    .collect();
                                if ends.len() < 3 {
                                    continue;
                                }
                                let from: Vec<Vec3> = ends.iter().map(|&(n, _)| rows[n]).collect();
                                let to: Vec<Vec3> = ends.iter().map(|&(_, v)| v).collect();
                                let (rh, th) = crate::linalg::rigid_align(&from, &to);
                                for &n in run {
                                    rows[n] = add(crate::linalg::mat_vec(&rh, rows[n]), th);
                                }
                            }
                            for &(n, v) in &h.motif_sites {
                                rows[n] = at(v);
                            }
                        }
                        self.nodes(&Positions::from_rows(&rows))
                    });
                    let (a0, a1) = self.data.caps[a];
                    let (b0, b1) = self.data.caps[b];
                    d = d.max(seg_seg(nodes[a0], nodes[a1], nodes[b0], nodes[b1]).0);
                }
                self.d_built[i] = d;
                let floor = (d - floor_margin_nm).max(0.0);
                if floor < full {
                    at_seat += 1;
                }
                full.min(floor)
            };
            if rest != self.rest[i] {
                self.rest[i] = rest;
                changed += 1;
            }
        }
        if std::env::var("PROBE_HASH").is_ok() {
            let h = crate::model::motif_rest::probe_hash(
                self.data
                    .pairs
                    .iter()
                    .zip(&self.rest)
                    .flat_map(|(&(a, b), r)| [a as u64, b as u64, r.to_bits()]),
            );
            eprintln!(
                "PROBE HASH capsule {} pairs rest {:016x} (C3 {})",
                self.data.pairs.len(),
                h,
                std::env::var("PROBE_C3").is_ok()
            );
        }
        if let Ok(path) = std::env::var("PROBE_CAPS_DUMP") {
            let mut s = String::from("a\tb\tnts_a\tnts_b\tfull\trest\n");
            for (i, &(a, b)) in self.data.pairs.iter().enumerate() {
                let mut ks = copies_of(a);
                ks.extend(copies_of(b));
                if ks.len() < 2 {
                    continue;
                }
                let na = &self.data.cap_nt[a];
                let nb = &self.data.cap_nt[b];
                let key = |n: &Vec<usize>| {
                    let mut v = n.clone();
                    v.sort_unstable();
                    format!("{:?}", v)
                };
                s.push_str(&format!(
                    "{a}\t{b}\t{}\t{}\t{:.9}\t{:.9}\n",
                    key(na),
                    key(nb),
                    self.data.radius[a] + self.data.radius[b],
                    self.rest[i]
                ));
            }
            let _ = std::fs::write(path, s);
        }
        if c3 {
            eprintln!("PROBE C3: {} between-copy pair(s) unscored in the joins' motif sets; footprint caps {}, shell caps {}",
                n_c3_unscored, fp_of.iter().map(BTreeSet::len).sum::<usize>(), shell_of.iter().map(BTreeSet::len).sum::<usize>());
        }
        self.n_join_contacts += own;
        let radius = &self.data.radius;
        self.n_floored = self
            .data
            .pairs
            .iter()
            .zip(&self.rest)
            .filter(|(&(a, b), &r)| r < radius[a] + radius[b])
            .count();
        self.n_unfloored_between_copies += changed;
        self.n_seated_between_copies += at_seat;
        changed
    }

    /// Build the term.
    ///
    /// `groups` is the coaxial-chain assignment; pass `None` to skip same-chain exclusion — a grouping failure must not silently disable exclusion, which is the caller's responsibility.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn new(
        pos0: &Positions,
        segments: &[Vec<(usize, usize)>],
        min_bp: usize,
        radius_nm: f64,
        k_cyl: f64,
        bp_per_capsule: usize,
        designed_floor: bool,
        floor_margin_nm: f64,
        cover_all: bool,
        strand_radius_nm: f64,
        groups: Option<Vec<BTreeSet<usize>>>,
    ) -> Self {
        Self::with_motifs(
            pos0,
            segments,
            min_bp,
            radius_nm,
            k_cyl,
            bp_per_capsule,
            designed_floor,
            floor_margin_nm,
            cover_all,
            strand_radius_nm,
            groups,
            None,
            &[],
            &[],
        )
    }

    /// Build the term, giving each caged motif in `motifs` an envelope of its own.
    ///
    /// A motif's uncovered nucleotides get capsules at the motif's own radius and in the
    /// motif's own group, instead of the free-strand radius and the flanking helix's
    /// coaxial chain; nucleotides a helix capsule already covers are left to it.
    /// `strand_starts` is [`CapsuleData::strand_starts`]. With an empty `motifs` and one
    /// strand this is [`Self::new`] exactly.
    #[allow(clippy::too_many_arguments, clippy::too_many_lines)]
    #[must_use]
    pub fn with_motifs(
        pos0: &Positions,
        segments: &[Vec<(usize, usize)>],
        min_bp: usize,
        radius_nm: f64,
        k_cyl: f64,
        bp_per_capsule: usize,
        designed_floor: bool,
        floor_margin_nm: f64,
        cover_all: bool,
        strand_radius_nm: f64,
        groups: Option<Vec<BTreeSet<usize>>>,
        reach: Option<Vec<Option<BTreeSet<usize>>>>,
        motifs: &[MotifEnvelope],
        strand_starts: &[usize],
    ) -> Self {
        let mut data = build_capsules(pos0, segments, min_bp, bp_per_capsule, radius_nm, TURN_BP);
        data.strand_starts = strand_starts.to_vec();
        let n_helix_caps = data.caps.len();
        let (mut n_strand_caps, mut n_uncovered_before) = (0, 0);
        let mut motif_caps: Vec<(usize, f64)> = Vec::new();
        let mut n_motif_nt = 0;
        if cover_all {
            let runs = uncovered_runs(&data, pos0.len());
            if !runs.is_empty() {
                n_uncovered_before = runs.iter().map(Vec::len).sum();
                // Split each uncovered run by which motif owns its nucleotides: a motif's part of a
                // run carries the motif's radius and group, the rest carries the free strand's. With no
                // motifs every run passes through whole, and the split is the identity.
                let owner: HashMap<usize, usize> = motifs
                    .iter()
                    .enumerate()
                    .flat_map(|(m, e)| e.sites.iter().map(move |&i| (i, m)))
                    .collect();
                let mut plain: Vec<Vec<usize>> = Vec::new();
                let mut per_motif: Vec<Vec<Vec<usize>>> = vec![Vec::new(); motifs.len()];
                for run in &runs {
                    let mut k = 0;
                    while k < run.len() {
                        let who = owner.get(&run[k]).copied();
                        let mut j = k + 1;
                        while j < run.len() && owner.get(&run[j]).copied() == who {
                            j += 1;
                        }
                        match who {
                            Some(m) => per_motif[m].push(run[k..j].to_vec()),
                            None => plain.push(run[k..j].to_vec()),
                        }
                        k = j;
                    }
                }
                // Count of strand capsules per run: ceil over (nt_per - 1) steps, floored at 1 per run.
                let n_caps = |rs: &[Vec<usize>]| -> usize {
                    rs.iter()
                        .map(|r| {
                            let denom = NT_PER_STRAND_CAPSULE.max(2) - 1;
                            ((r.len() + NT_PER_STRAND_CAPSULE - 2) / denom).max(1)
                        })
                        .sum()
                };
                n_strand_caps = n_caps(&plain);
                if !plain.is_empty() {
                    data =
                        add_strand_capsules(&data, &plain, strand_radius_nm, NT_PER_STRAND_CAPSULE);
                }
                for (m, rs) in per_motif.iter().enumerate() {
                    if rs.is_empty() {
                        continue;
                    }
                    motif_caps.push((n_caps(rs), motifs[m].radius_nm));
                    n_motif_nt += rs.iter().map(Vec::len).sum::<usize>();
                    data = add_motif_capsules(
                        &data,
                        rs,
                        motifs[m].radius_nm,
                        NT_PER_STRAND_CAPSULE,
                        m,
                    );
                }
            }
        }
        let n_pairs_before_group = data.pairs.len();
        let groups = groups.filter(|g| g.len() == data.caps.len());
        let reach = reach.filter(|r| r.len() == data.caps.len());
        let mut n_chain_pairs = 0;
        if let Some(g) = &groups {
            data.pairs = pairs_excluding_groups(&data, g);
            if let Some(r) = &reach {
                let whole = data.pairs.len();
                data.pairs = pairs_along_chains(&data, g, r);
                n_chain_pairs = data.pairs.len() - whole;
            }
        }

        let mut me = Self {
            data,
            k: k_cyl,
            rest: Vec::new(),
            d_built: Vec::new(),
            groups,
            n_pairs_before_group,
            n_chain_pairs,
            n_floored: 0,
            n_unfloored_between_copies: 0,
            n_seated_between_copies: 0,
            n_join_contacts: 0,
            n_strand_caps,
            n_helix_caps,
            motif_caps,
            n_motif_nt,
            n_motif_pairs: 0,
            n_uncovered_before,
            cover_all,
            n_nt: pos0.len(),
            list: PairList::default(),
        };

        // Rest distance is 2r, floored at built separation so already-tight packing isn't penalised.
        let sum_radii: Vec<f64> =
            me.data.pairs.iter().map(|&(a, b)| me.data.radius[a] + me.data.radius[b]).collect();
        me.rest = sum_radii.clone();
        if !me.data.pairs.is_empty() {
            let nodes = me.nodes(pos0);
            me.d_built = me
                .data
                .pairs
                .iter()
                .map(|&(a, b)| {
                    let (a0, a1) = me.data.caps[a];
                    let (b0, b1) = me.data.caps[b];
                    seg_seg(nodes[a0], nodes[a1], nodes[b0], nodes[b1]).0
                })
                .collect();
            if designed_floor {
                for (i, d0) in me.d_built.iter().enumerate() {
                    me.rest[i] = me.rest[i].min((d0 - floor_margin_nm).max(0.0));
                }
            }
            me.n_floored = me.rest.iter().zip(sum_radii.iter()).filter(|(r, s)| r < s).count();
        }
        me.n_motif_pairs = me
            .data
            .pairs
            .iter()
            .filter(|&&(a, b)| me.data.cap_motif[a].is_some() || me.data.cap_motif[b].is_some())
            .count();
        me
    }

    #[must_use]
    pub fn n_capsule(&self) -> usize {
        self.data.caps.len()
    }

    /// Capsule node positions, `nodes = W @ pos`.
    #[must_use]
    pub fn nodes(&self, pos: &Positions) -> Vec<Vec3> {
        self.data
            .w
            .iter()
            .map(|row| {
                let mut n = [0.0; 3];
                for &(i, wt) in row {
                    let p = pos.row(i);
                    n[0] += wt * p[0];
                    n[1] += wt * p[1];
                    n[2] += wt * p[2];
                }
                n
            })
            .collect()
    }

    /// Penetration depth per pair, nm, zero where not overlapping.
    #[must_use]
    pub fn overlaps(&self, pos: &Positions) -> Vec<f64> {
        if self.data.pairs.is_empty() {
            return Vec::new();
        }
        let n = self.nodes(pos);
        self.data
            .pairs
            .iter()
            .enumerate()
            .map(|(i, &(a, b))| {
                let (a0, a1) = self.data.caps[a];
                let (b0, b1) = self.data.caps[b];
                let d = seg_seg(n[a0], n[a1], n[b0], n[b1]).0;
                (self.rest[i] - d).max(0.0)
            })
            .collect()
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// Envelope theorem: `s`/`t` are optimal or clamped, so no `ds/dx` term; node gradient maps back via `W^T`. The midpoint prefilter bound is exact, not approximate.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        self.accumulate_pairs(pos, g, &mut (0..self.data.pairs.len()))
    }

    /// [`Self::accumulate`] through the neighbor list: the same pairs that can contribute,
    /// the same order, the same arithmetic, so the same bits. What the solver calls.
    pub fn accumulate_listed(&mut self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.data.pairs.is_empty() {
            return 0.0;
        }
        let nodes = self.nodes(pos);
        let limit = 0.25 * PAIR_LIST_SKIN_NM;
        let stale = self.list.built_at.len() != nodes.len()
            || nodes.iter().zip(&self.list.built_at).any(|(a, b)| norm(sub(*a, *b)) > limit);
        if stale {
            let (mid, half) = self.mid_half(&nodes);
            self.list.idx = (0..self.data.pairs.len())
                .filter(|&i| {
                    let (a, b) = self.data.pairs[i];
                    norm(sub(mid[a], mid[b])) < half[a] + half[b] + self.rest[i] + PAIR_LIST_SKIN_NM
                })
                .collect();
            self.list.built_at = nodes;
            self.list.n_rebuild += 1;
        }
        self.list.n_eval += 1;
        let idx = std::mem::take(&mut self.list.idx);
        let e = self.accumulate_pairs(pos, g, &mut idx.iter().copied());
        self.list.idx = idx;
        e
    }

    fn mid_half(&self, nodes: &[Vec3]) -> (Vec<Vec3>, Vec<f64>) {
        let mid =
            self.data.caps.iter().map(|&(a, b)| scale(add(nodes[a], nodes[b]), 0.5)).collect();
        let half =
            self.data.caps.iter().map(|&(a, b)| 0.5 * norm(sub(nodes[b], nodes[a]))).collect();
        (mid, half)
    }

    /// Energy over the pairs `which` yields (indices into `data.pairs`, ascending), writing
    /// the gradient into `g`. The one place the per-pair arithmetic lives.
    fn accumulate_pairs(
        &self,
        pos: &Positions,
        g: &mut [f64],
        which: &mut dyn Iterator<Item = usize>,
    ) -> f64 {
        if self.data.pairs.is_empty() {
            return 0.0;
        }
        let nodes = self.nodes(pos);
        let (mid, half) = self.mid_half(&nodes);

        let mut e = 0.0;
        let mut g_node = vec![[0.0; 3]; nodes.len()];
        for i in which {
            let (a, b) = self.data.pairs[i];
            let reach = half[a] + half[b] + self.rest[i];
            if norm(sub(mid[a], mid[b])) >= reach {
                continue;
            }
            let (a0, a1) = self.data.caps[a];
            let (b0, b1) = self.data.caps[b];
            let (d, s, t, delta) = seg_seg(nodes[a0], nodes[a1], nodes[b0], nodes[b1]);
            let r = self.rest[i];
            if d >= r {
                continue;
            }
            // Floor on the distance used for both the gap and the normal, so two coincident
            // capsules give a finite force in an arbitrary but finite direction rather than NaN.
            let d_a = d.max(1e-9);
            let gap = r - d_a;
            e += 0.5 * self.k * gap * gap;
            let de_dd = -self.k * gap;
            let nrm = scale(delta, 1.0 / d_a);
            let w = scale(nrm, de_dd);
            for (node, coef) in [(a0, 1.0 - s), (a1, s), (b0, -(1.0 - t)), (b1, -t)] {
                let c = scale(w, coef);
                g_node[node][0] += c[0];
                g_node[node][1] += c[1];
                g_node[node][2] += c[2];
            }
        }
        if e == 0.0 {
            return 0.0;
        }
        // g_nt = W^T @ g_node
        for (node, row) in self.data.w.iter().enumerate() {
            let gn = g_node[node];
            if gn == [0.0; 3] {
                continue;
            }
            for &(nt, wt) in row {
                g[nt * 3] += wt * gn[0];
                g[nt * 3 + 1] += wt * gn[1];
                g[nt * 3 + 2] += wt * gn[2];
            }
        }
        e
    }

    /// Energy and gradient, allocating the gradient.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }
}

impl crate::solve::Term for CapsuleContact {
    fn name(&self) -> &'static str {
        "capsule"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate_listed(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

/// `case.segments` plus one pseudo-segment per kissing loop, so a travelling clasp carries exclusion volume.
///
/// Kissing-loop nucleotides are unpaired in the input dot-bracket and get no capsule otherwise; pseudo-segments still need `min_bp <= 6` to be covered (the shipped default).
#[must_use]
pub fn segments_with_closable_loops(
    segments: &[Vec<(usize, usize)>],
    kissing_loop_pairs: &[Vec<(usize, usize)>],
    min_bp: usize,
) -> Vec<Vec<(usize, usize)>> {
    let mut out: Vec<Vec<(usize, usize)>> = segments.to_vec();
    for kp in kissing_loop_pairs {
        if kp.len() < min_bp {
            continue;
        }
        // Pairs are already rung 0..n-1, so consecutive entries are consecutive bp steps, as `build_capsules` assumes.
        out.push(kp.clone());
    }
    out
}

/// Which coaxial chain each capsule belongs to; one entry per capsule, may be empty.
///
/// Capsules on different helices are otherwise eligible to repel, so end-to-end stacked helices must share a group or they repel at the coaxial junction; a strand capsule inherits its parent helix's chain.
#[must_use]
pub fn capsule_groups(
    data: &CapsuleData,
    segments: &[Vec<(usize, usize)>],
    chains: &[Vec<usize>],
) -> Vec<BTreeSet<usize>> {
    let mut seg_of: HashMap<usize, usize> = HashMap::new();
    for (si, sg) in segments.iter().enumerate() {
        for &(a, b) in sg {
            seg_of.insert(a, si);
            seg_of.insert(b, si);
        }
    }
    let mut chain_of_seg: HashMap<usize, usize> = HashMap::new();
    for (ci, ch) in chains.iter().enumerate() {
        for &si in ch {
            chain_of_seg.insert(si, ci);
        }
    }
    let mut nxt = chains.len();
    for si in 0..segments.len() {
        chain_of_seg.entry(si).or_insert_with(|| {
            let v = nxt;
            nxt += 1;
            v
        });
    }

    // Motif groups sit above every chain id and every per-segment fallback id, so a
    // motif's capsules share one group with each other and with nothing else.
    let motif_base = nxt + segments.len();

    data.cap_nt
        .iter()
        .enumerate()
        .map(|(c, nt)| {
            if let Some(m) = data.cap_motif.get(c).copied().flatten() {
                return std::iter::once(motif_base + m).collect();
            }
            let hit: BTreeSet<usize> = nt.iter().filter_map(|i| seg_of.get(i).copied()).collect();
            if !hit.is_empty() {
                return hit.iter().map(|s| chain_of_seg[s]).collect();
            }
            // Strand capsule inherits the parent chain by covalent adjacency; search widens one nt at a time so a linker between two helices can inherit both.
            let mut par = BTreeSet::new();
            for &i in nt {
                for d in 1..=STRAND_PARENT_WINDOW {
                    let mut found = false;
                    let mine = strand_index(&data.strand_starts, i);
                    for j in [i.checked_sub(d), Some(i + d)]
                        .into_iter()
                        .flatten()
                        .filter(|&j| strand_index(&data.strand_starts, j) == mine)
                    {
                        if let Some(&s) = seg_of.get(&j) {
                            par.insert(chain_of_seg[&s]);
                            found = true;
                        }
                    }
                    if found {
                        break;
                    }
                }
            }
            par
        })
        .collect()
}

#[cfg(test)]
#[path = "../tests/solve_capsule.rs"]
mod tests;
