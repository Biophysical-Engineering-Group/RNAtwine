//! Ported from Python `solve/capsule.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! Volumetric exclusion between helices, modelled as chains of capsules
//! (cylinders with hemispherical caps) along each helix centreline. The energy is
//! `0.5 k (R - d)^2` in the segment-to-segment distance `d`, so it is **monotone**
//! in separation.
//!
//! # Why volumetric exclusion is needed at all
//!
//! This is the only steric term in the adopted solved energy — `ContactTerm`, the
//! point-repulsion term, attaches to the `BendableModel` that `build_solve_model`
//! returns, not to the `case.model` the plain route relaxes.
//!
//! Capsules are **not an optimisation** of point repulsion. The point term is
//! *non-monotone*: two parallel duplexes cost 78.8 kT at 1.8 nm axis separation
//! but **0.0 kT at 1.2 nm**, where the backbone spirals interdigitate and the
//! cylinders overlap without any two points being close. A term that vanishes as
//! two helices pass through each other cannot prevent them doing so, whatever its
//! stiffness. That is the entire argument for this module.
//!
//! # Full backbone coverage
//!
//! `build_capsules` covers helices only, which left 13-22% of the backbone with no
//! exclusion volume on every design audited (see [`uncovered_runs`] for the
//! per-design table). Those gaps are not merely uncovered — 34-386 uncovered
//! nucleotides per design sit 4.5-5.1 A from an unrelated strand against a 1.0 nm
//! helix radius, i.e. interpenetrating. Two mechanisms close the gap:
//! [`segments_with_closable_loops`] gives a kissing loop a pseudo-segment so a
//! travelling clasp carries volume, and [`add_strand_capsules`] covers everything
//! else at the measured single-strand radius.

use std::collections::{BTreeSet, HashMap, HashSet};

use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::{add, scale};

/// Nucleotides a strand-capsule parent search will walk before giving up.
///
/// A linker emerging from a helix lies against that helix by construction, so it
/// must inherit that helix's coaxial chain; 12 nt covers the unpaired runs
/// measured. Python: `STRAND_PARENT_WINDOW`.
pub const STRAND_PARENT_WINDOW: usize = 12;

/// Single-strand capsule radius, nm — a measured C1'-C1' bound, not a helix's
/// half-width. Python: `SINGLE_STRAND_RADIUS_NM`.
pub const SINGLE_STRAND_RADIUS_NM: f64 = 0.30;

/// Nucleotides per single-strand capsule.
///
/// A lone strand is flexible, so a capsule spanning many nucleotides would cut
/// corners through space the strand does not occupy; 2 keeps each capsule to one
/// backbone step. Python: `NT_PER_STRAND_CAPSULE`.
pub const NT_PER_STRAND_CAPSULE: usize = 2;

/// Helix capsule radius, nm — the geometric A-form half-width.
///
/// **Must not be tuned to experimental packing distances**: matured structures
/// have attractive ribose-zipper packing this model lacks, so fitting to them
/// would compensate for a missing attraction with a wrong exclusion.
pub const HELIX_RADIUS_NM: f64 = 1.00;

/// Base pairs per capsule along a helix.
///
/// Short enough that a bent helix is tracked well by straight segments, long
/// enough to keep the pair count down. Python: `BP_PER_CAPSULE`.
pub const BP_PER_CAPSULE: usize = 4;

/// Smoothing window for centreline extraction, bp.
///
/// One helical turn — which is exactly what cancels the base-pair-midpoint spiral
/// that makes short-stem axis fits unreliable. Python: `TURN_BP`.
pub const TURN_BP: usize = 11;

/// Capsule stiffness, pN/nm.
///
/// Matched to `K_REP_DEFAULT` so a volume overlap and a point clash are priced
/// comparably. Python: `K_CYL`.
pub const K_CYL: f64 = 6000.0;

/// Minimum backbone separation, in nucleotides, for two capsules to interact.
///
/// Capsules on helices connected along the strand path are skipped: coaxial
/// neighbours are **supposed** to touch end to end. Python: `MIN_NT_SEPARATION`.
pub const MIN_NT_SEPARATION: usize = 6;

/// Default margin below the built separation for a floored rest distance, nm.
pub const FLOOR_MARGIN_NM: f64 = 0.02;

/// A sparse row of the centreline map `W`: `(nucleotide, weight)` pairs.
///
/// Python holds `W` as a dense `(n_node, n_nt)` array and converts it to
/// `scipy.sparse.csr_matrix`, noting it is ~1.7% nonzero — each capsule node draws
/// on one helical turn of base pairs out of every nucleotide in the design, so a
/// dense matmul spends 98% of its work multiplying by zero. This port is sparse
/// from the start; no dense intermediate is ever built.
pub type WRow = Vec<(usize, f64)>;

/// The capsule chain geometry: nodes, capsules, and which pairs may interact.
///
/// Python: the dict returned by `build_capsules`.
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
    /// Capsule index pairs eligible to interact.
    pub pairs: Vec<(usize, usize)>,
    /// Nucleotide count the map was built against.
    pub n_nt: usize,
}

/// Moving-average operator with edge clamping, as sparse rows.
///
/// Python: `_smoothing_matrix`, which builds it dense. The window is forced odd
/// (`n` if `n` is odd, else `n - 1`, capped at `window`) so the average is
/// centred; indices are clamped to `[0, n-1]`, which means an edge node averages
/// the boundary value multiple times. That clamping is deliberate — it keeps the
/// centreline from bending outward at the ends — and is reproduced exactly,
/// including the repeated-index accumulation (`M[k, j] += ...`, so a clamped index
/// hit twice gets twice the weight).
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
            // Python: np.clip(np.arange(k - half, k + half + 1), 0, n - 1)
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
/// Python: `build_capsules`. Each node is a smoothed base-pair midpoint; capsules
/// join consecutive sampled nodes. Stacks shorter than `min_bp` are skipped —
/// a short stack has no reliable centreline — which is one of the two causes of
/// the coverage gap [`uncovered_runs`] measures.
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
        // C = smoothing @ Mid, where Mid[k] puts 0.5 on each of pair k's two
        // nucleotides. Composed sparsely: row k of C is the smoothing weights
        // spread over the midpoint weights.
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
    let mut data = CapsuleData {
        w,
        caps,
        cap_helix,
        cap_nt,
        radius,
        pairs: Vec::new(),
        n_nt,
    };
    data.pairs = eligible_pairs(&data, None);
    data
}

/// Capsule pairs allowed to interact. **THE ONE eligibility rule**, used by every
/// rebuild.
///
/// Python: `eligible_pairs`, whose docstring records the regression that made it a
/// single function. There are **three** tests, not one:
///
/// 1. different helix,
/// 2. no shared nucleotides,
/// 3. more than [`MIN_NT_SEPARATION`] nucleotides apart along the backbone.
///
/// Two rebuilds added by the full-coverage work re-derived `pairs` with only test
/// 1, so every strand capsule was paired with the helix it is covalently
/// *attached* to, one or two nucleotides away. Measured consequence: KL twist
/// error went from 0.17 deg to 39-48 deg — the loop closed in distance (rung
/// 10.23 -> 9.86-9.94 A) while its register was destroyed — and 177-667 of capsule
/// energy was left at the minimum, because a linker cannot be pushed off the helix
/// it emerges from and the term was applying an unresolvable torque at the loop.
///
/// `groups` additionally drops pairs within one coaxial chain. A capsule with an
/// **empty** group is kept against everything: an unknown group must not silently
/// disable exclusion.
#[must_use]
pub fn eligible_pairs(
    data: &CapsuleData,
    groups: Option<&[BTreeSet<usize>]>,
) -> Vec<(usize, usize)> {
    let n = data.caps.len();
    let mut out = Vec::new();
    for a in 0..n {
        let na = &data.cap_nt[a];
        for b in (a + 1)..n {
            if data.cap_helix[a] == data.cap_helix[b] {
                continue;
            }
            let nb = &data.cap_nt[b];
            if shares_any(na, nb) {
                continue;
            }
            if min_nt_gap(na, nb) <= MIN_NT_SEPARATION {
                continue;
            }
            if let Some(g) = groups {
                let (ga, gb) = (&g[a], &g[b]);
                if !ga.is_empty() && !gb.is_empty() && ga.intersection(gb).next().is_some() {
                    continue;
                }
            }
            out.push((a, b));
        }
    }
    out
}

/// Whether two sorted index lists share an element. Python: `np.intersect1d(...).size`.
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
///
/// Python: `np.abs(na[:, None] - nb[None, :]).min()`, an `O(n*m)` outer difference;
/// a merge walk over the sorted lists gives the same answer in `O(n + m)`, which
/// matters because this runs over every capsule pair (157335 on the nanopore).
fn min_nt_gap(a: &[usize], b: &[usize]) -> usize {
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

/// Eligible pairs, additionally dropping any pair whose capsules share a group.
///
/// Python: `pairs_excluding_groups`, which delegates to `eligible_pairs` for
/// exactly the reason its docstring gives — an earlier version re-derived the
/// tests and silently dropped the last two, destroying the KL twist register.
/// Delegation is the whole point of the function, so it is preserved rather than
/// inlined.
#[must_use]
pub fn pairs_excluding_groups(
    data: &CapsuleData,
    groups: &[BTreeSet<usize>],
) -> Vec<(usize, usize)> {
    eligible_pairs(data, Some(groups))
}

/// Consecutive runs of nucleotides that no capsule covers.
///
/// Python: `uncovered_runs`. Two causes, needing one fix each:
///
/// - **in no segment**: unpaired backbone (linkers, bulges, loop-outs) the
///   dot-bracket never pairs. [`segments_with_closable_loops`] rescues KL loops
///   specifically; this covers everything else.
/// - **in a segment shorter than `min_bp`**: 3-bp stacks and dovetails, dropped by
///   [`build_capsules`] because a short stack has no reliable centreline. They
///   still occupy space.
///
/// Measured across the nine revised designs at shipped settings, 13-22% of the
/// backbone was uncovered: 3HT 58/262, 5HTA 80/544, 6HBC_prog 126/720,
/// Nanopore_8H_bKL 481/2573, with the split between the two causes running roughly
/// 60/40 in favour of "in no segment".
#[must_use]
pub fn uncovered_runs(data: &CapsuleData, n_nt: usize) -> Vec<Vec<usize>> {
    let mut covered = HashSet::new();
    for arr in &data.cap_nt {
        covered.extend(arr.iter().copied());
    }
    let mut runs = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    for i in 0..n_nt {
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
/// Python: `add_strand_capsules`. A strand capsule's nodes **are** nucleotide
/// positions (weight 1 on one nucleotide), not smoothed base-pair midpoints —
/// there is no duplex to take a centreline through. That keeps `W` exact and the
/// gradient unchanged in form, so the same machinery applies without modification.
///
/// A run of a single nucleotide still gets a capsule, **degenerate in length**
/// (both endpoints the same node). [`seg_seg`] handles a zero-length segment as a
/// point, so a lone bulged nucleotide carries exclusion volume rather than being
/// skipped.
///
/// Each run gets its own synthetic helix index, so strand capsules on different
/// runs are eligible against one another.
#[must_use]
pub fn add_strand_capsules(
    data: &CapsuleData,
    runs: &[Vec<usize>],
    radius_nm: f64,
    nt_per: usize,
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
        } else {
            for a in 0..idx.len() - 1 {
                out.caps.push((base + a, base + a + 1));
                out.cap_helix.push(h);
                out.cap_nt.push(run[idx[a]..=idx[a + 1]].to_vec());
                out.radius.push(radius_nm);
            }
        }
        h += 1;
    }
    out.pairs = eligible_pairs(&out, None);
    out
}

/// Closest approach between two segments: `(distance, s, t, delta)`.
///
/// Python: `_seg_seg`. `s` and `t` are the clamped parameters along
/// `P1 -> Q1` and `P2 -> Q2`; `delta` is the vector between the two closest points,
/// pointing from segment 1 to segment 2.
///
/// The three-step clamp (solve for `s`, clamp; recompute `t`, clamp; recompute `s`,
/// clamp) is Ericson's routine and is reproduced in Python's exact order — the
/// order determines which endpoint wins on a degenerate configuration, and a
/// different order gives a different (still valid) closest pair with a different
/// gradient.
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
    let mut s = if den > 1e-12 {
        ((b * f - c * e) / den).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let t = ((b * s + f) / if e > 1e-12 { e } else { 1.0 }).clamp(0.0, 1.0);
    s = ((b * t - c) / if a > 1e-12 { a } else { 1.0 }).clamp(0.0, 1.0);
    let delta = sub(add(p1, scale(d1, s)), add(p2, scale(d2, t)));
    (norm(delta), s, t, delta)
}

/// Volumetric exclusion term. Python: `CapsuleContact`.
#[derive(Debug, Clone, PartialEq)]
pub struct CapsuleContact {
    /// Capsule geometry and eligibility.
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
    /// Pairs before group exclusion, for the parity record.
    pub n_pairs_before_group: usize,
    /// How many rest distances were floored below `r_a + r_b`.
    pub n_floored: usize,
    /// Strand capsules added for coverage.
    pub n_strand_caps: usize,
    /// Nucleotides uncovered before strand capsules were added.
    pub n_uncovered_before: usize,
    /// Whether full-coverage strand capsules were requested.
    pub cover_all: bool,
    /// Nucleotide count.
    pub n_nt: usize,
}

impl CapsuleContact {
    /// Build the term. Python: `CapsuleContact.__init__`.
    ///
    /// `groups` is the coaxial-chain assignment from [`capsule_groups`]; pass
    /// `None` to skip same-chain exclusion. Python computes it internally from
    /// `case`, guarded by a bare `except` whose comment says "a grouping failure
    /// must not silently disable exclusion; keep every pair" — that fallback is the
    /// caller's job here, since this crate has no exceptions to swallow.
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
        let mut data = build_capsules(pos0, segments, min_bp, bp_per_capsule, radius_nm, TURN_BP);
        let (mut n_strand_caps, mut n_uncovered_before) = (0, 0);
        if cover_all {
            let runs = uncovered_runs(&data, pos0.len());
            if !runs.is_empty() {
                // Python's count, reproduced verbatim including its integer
                // arithmetic: ceil over (nt_per - 1) steps, floored at 1 per run.
                n_strand_caps = runs
                    .iter()
                    .map(|r| {
                        let denom = NT_PER_STRAND_CAPSULE.max(2) - 1;
                        ((r.len() + NT_PER_STRAND_CAPSULE - 2) / denom).max(1)
                    })
                    .sum();
                n_uncovered_before = runs.iter().map(Vec::len).sum();
                data = add_strand_capsules(&data, &runs, strand_radius_nm, NT_PER_STRAND_CAPSULE);
            }
        }
        let n_pairs_before_group = data.pairs.len();
        let groups = groups.filter(|g| g.len() == data.caps.len());
        if let Some(g) = &groups {
            data.pairs = pairs_excluding_groups(&data, g);
        }

        let mut me = Self {
            data,
            k: k_cyl,
            rest: Vec::new(),
            d_built: Vec::new(),
            groups,
            n_pairs_before_group,
            n_floored: 0,
            n_strand_caps,
            n_uncovered_before,
            cover_all,
            n_nt: pos0.len(),
        };

        // Per-pair rest distance. Normally 2r, but FLOORED at the built separation
        // wherever the design is already tighter -- otherwise the term fights
        // PyfuRNAce's own packing (473 such pairs across six designs). A pair that
        // starts at 1.26 nm is allowed to stay there and is penalised only if it
        // closes further.
        let sum_radii: Vec<f64> = me
            .data
            .pairs
            .iter()
            .map(|&(a, b)| me.data.radius[a] + me.data.radius[b])
            .collect();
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
            me.n_floored = me
                .rest
                .iter()
                .zip(sum_radii.iter())
                .filter(|(r, s)| r < s)
                .count();
        }
        me
    }

    /// Number of capsules.
    #[must_use]
    pub fn n_capsule(&self) -> usize {
        self.data.caps.len()
    }

    /// Capsule node positions, `nodes = W @ pos`. Python: `nodes`.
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

    /// Penetration depth per pair, nm, zero where not overlapping. Python: `overlaps`.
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
    /// Python: `CapsuleContact.energy_gradient`. Two things about the gradient:
    ///
    /// - The **envelope theorem** applies: `s` and `t` are optimal (or clamped at a
    ///   boundary), so only the explicit dependence through the four endpoints
    ///   contributes. There is no `ds/dx` term, and adding one would be wrong.
    /// - The node gradient is mapped back to nucleotides by `W^T`, which is what
    ///   makes the smoothed centreline differentiable end to end.
    ///
    /// Python prefilters pairs through a k-d tree on capsule midpoints
    /// (`_active_pairs`). That is an **optimisation with no effect on the answer** —
    /// its own docstring says it "keeps the exact set of pairs that could possibly
    /// interact" — so this port applies the same midpoint bound inline as a cheap
    /// rejection test rather than building a spatial index. The `d < rest` test that
    /// follows is exact either way.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.data.pairs.is_empty() {
            return 0.0;
        }
        let nodes = self.nodes(pos);
        // Midpoint prefilter, matching Python's `_active_pairs` bound: two capsules
        // can only overlap if their midpoints are within half their lengths plus
        // the rest distance.
        let mid: Vec<Vec3> = self
            .data
            .caps
            .iter()
            .map(|&(a, b)| scale(add(nodes[a], nodes[b]), 0.5))
            .collect();
        let half: Vec<f64> = self
            .data
            .caps
            .iter()
            .map(|&(a, b)| 0.5 * norm(sub(nodes[b], nodes[a])))
            .collect();

        let mut e = 0.0;
        let mut g_node = vec![[0.0; 3]; nodes.len()];
        for (i, &(a, b)) in self.data.pairs.iter().enumerate() {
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
            // Python: `d_a = np.maximum(d[act], 1e-9)` — a floor on the distance
            // used for both the gap and the normal, so two coincident capsules give
            // a finite force in an arbitrary but finite direction rather than NaN.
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
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

/// `case.segments` plus one pseudo-segment per kissing loop, so a **travelling**
/// clasp carries exclusion volume.
///
/// Python: `segments_with_closable_loops`. The defect this fixes: a kissing loop's
/// nucleotides are unpaired in the input dot-bracket — the solver pairs them
/// during the fold — so they belong to no segment and get no capsule. Measured on
/// `multilayer_far_connect`, the 12 uncovered KL nucleotides were all in the clasp
/// that travels 127.0 A to 12.4 A to close, and with no capsule it passed straight
/// through a neighbouring helix: all 18 clasp nucleotides ended 0.39-0.89 nm from a
/// stacked nucleotide against a 1.0 nm helix radius, fully interpenetrating.
///
/// **Lowering `min_bp` does not help** — these nucleotides are absent from
/// `segments` at any threshold, because they are unpaired rather than in a short
/// stack. A formed 6-bp loop *is* a duplex, so treating its rungs as base pairs is
/// the same approximation the KL template, the stem braces and the pose term
/// already make.
///
/// Pseudo-segments shorter than `min_bp` are still dropped by [`build_capsules`],
/// so a 6-bp loop needs `min_bp <= 6` to be covered; that is the shipped default.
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
        // Pairs as given are already rung 0..n-1 of the interface, so consecutive
        // entries are consecutive base-pair steps — which is what `build_capsules`
        // assumes of a segment.
        out.push(kp.clone());
    }
    out
}

/// Which coaxial chain each capsule belongs to. One entry per capsule; may be empty.
///
/// Python: `capsule_groups`. The designer's rule is that capsules should cover the
/// whole coax of each coaxial chain, and the consequence for *this* term is the
/// pairing rule: [`build_capsules`] makes a pair eligible whenever two capsules sit
/// on different **helices**, and two helices stacked end to end in one coaxial
/// chain are different helices — so a straight bundle was repelling itself at every
/// coaxial junction, where by design the two stacks nearly touch.
///
/// Classifying 6HBC's overlapping pairs at the folded state, 113 of 201 overlaps
/// were same-chain under the broken rule — including the deepest single overlap
/// (0.888 nm) — and with the rule correct every remaining overlap is a legitimate
/// contact between different chains, at a tenth the penetration (19 overlaps,
/// 0.005-0.104 nm).
///
/// Worth knowing before treating this as load-bearing: the grouping is kept because
/// the pairs it removes are genuinely wrong to include, **not** because it changed
/// a result. [`MIN_NT_SEPARATION`] already excludes almost everything it targets,
/// and its effect on 6HBC's fold is nil to three decimals.
///
/// A **strand** capsule's group is its *parent* chain — the chain of the nearest
/// covalently adjacent helix — because a linker emerging from a helix lies against
/// that helix by construction.
///
/// `chains` is the coaxial-chain enumeration (`solve::coaxstack::coax_chains`);
/// a segment in no chain becomes its own group so it still repels everything else.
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

    data.cap_nt
        .iter()
        .map(|nt| {
            let hit: BTreeSet<usize> = nt.iter().filter_map(|i| seg_of.get(i).copied()).collect();
            if !hit.is_empty() {
                return hit.iter().map(|s| chain_of_seg[s]).collect();
            }
            // Strand capsule: inherit the parent chain by covalent adjacency. The
            // search widens one nucleotide at a time and stops at the first
            // distance that finds ANY segment, so a linker between two helices can
            // inherit both.
            let mut par = BTreeSet::new();
            for &i in nt {
                for d in 1..=STRAND_PARENT_WINDOW {
                    let mut found = false;
                    for j in [i.checked_sub(d), Some(i + d)].into_iter().flatten() {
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
mod tests {
    use super::*;
    use crate::solve::termcheck::central_difference_max_rel;

    /// Two parallel ideal duplexes, axes `sep` nm apart along x.
    ///
    /// Written to be the geometry the module docs describe: at `sep = 1.2` the
    /// backbone spirals interdigitate, which is where point repulsion goes to zero
    /// and volumetric exclusion must not.
    fn two_duplexes(n_bp: usize, sep: f64) -> (Positions, Vec<Vec<(usize, usize)>>) {
        let (r_bb, rise, delta) = (0.7553_f64, 0.281_f64, 81.39_f64.to_radians());
        let mut rows: Vec<Vec3> = Vec::new();
        let mut segs = Vec::new();
        for (h, dx) in [0.0, sep].into_iter().enumerate() {
            let base = rows.len();
            for k in 0..n_bp {
                let om = 32.73_f64.to_radians() * k as f64;
                rows.push([dx + r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
            }
            for k in 0..n_bp {
                let om = 32.73_f64.to_radians() * k as f64 + delta;
                rows.push([
                    dx + r_bb * om.cos(),
                    r_bb * om.sin(),
                    rise * k as f64 - 0.2732,
                ]);
            }
            let _ = h;
            segs.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
        }
        (Positions::from_rows(&rows), segs)
    }

    fn term(pos: &Positions, segs: &[Vec<(usize, usize)>], floor: bool) -> CapsuleContact {
        CapsuleContact::new(
            pos,
            segs,
            6,
            HELIX_RADIUS_NM,
            K_CYL,
            BP_PER_CAPSULE,
            floor,
            FLOOR_MARGIN_NM,
            false, // no strand capsules: this fixture is all duplex
            SINGLE_STRAND_RADIUS_NM,
            None,
        )
    }

    #[test]
    fn the_smoothing_window_is_odd_clamped_and_normalised() {
        // Each row sums to 1 (it is an average), the window is capped at an odd
        // value <= n, and edge rows clamp — so the first row's weight on index 0 is
        // larger than 1/span.
        for n in [1usize, 4, 11, 12, 30] {
            let m = smoothing_matrix(n, TURN_BP);
            assert_eq!(m.len(), n);
            for row in &m {
                let s: f64 = row.iter().map(|&(_, w)| w).sum();
                assert!((s - 1.0).abs() < 1e-14, "n={n} row sum {s}");
            }
        }
        let m = smoothing_matrix(30, 11);
        let w0 = m[0].iter().find(|&&(j, _)| j == 0).unwrap().1;
        assert!(
            w0 > 1.0 / 11.0,
            "edge clamping must pile weight on the boundary node, got {w0}"
        );
        // An interior row is a plain uniform average.
        let interior = m[15].iter().find(|&&(j, _)| j == 15).unwrap().1;
        assert!((interior - 1.0 / 11.0).abs() < 1e-14);
    }

    #[test]
    fn capsules_chain_along_each_helix_and_always_reach_the_last_base_pair() {
        let (pos, segs) = two_duplexes(11, 3.0);
        let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
        // 11 bp sampled every 4 gives nodes at 0, 4, 8, 10 — the last appended
        // because 8 != 10 — so 3 capsules per helix.
        assert_eq!(d.caps.len(), 6, "3 capsules x 2 helices");
        assert_eq!(d.cap_helix, vec![0, 0, 0, 1, 1, 1]);
        // Chained: capsule a's far node is capsule a+1's near node.
        assert_eq!(d.caps[0].1, d.caps[1].0);
        // Every base pair of the helix is under some capsule.
        let covered: HashSet<usize> = d.cap_nt[0..3].iter().flatten().copied().collect();
        for &(i, j) in &segs[0] {
            assert!(
                covered.contains(&i) && covered.contains(&j),
                "bp ({i}, {j})"
            );
        }
    }

    #[test]
    fn a_stack_shorter_than_min_bp_gets_no_capsule() {
        let (pos, mut segs) = two_duplexes(11, 3.0);
        segs[1].truncate(3); // a 3-bp stack: no reliable centreline
        let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
        assert!(
            d.cap_helix.iter().all(|&h| h == 0),
            "helix 1 must be dropped"
        );
        // And that is exactly the coverage gap `uncovered_runs` is for.
        let runs = uncovered_runs(&d, pos.len());
        let uncovered: usize = runs.iter().map(Vec::len).sum();
        assert!(
            uncovered > 0,
            "the dropped stack's nucleotides are uncovered"
        );
    }

    #[test]
    fn eligibility_applies_all_three_tests_not_just_different_helix() {
        // The documented regression: with only the different-helix test, a strand
        // capsule pairs with the helix it is covalently attached to.
        let (pos, segs) = two_duplexes(11, 3.0);
        let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
        // Add a strand capsule on nucleotides adjacent to helix 0's own indices.
        let mut with_strand = d.clone();
        with_strand.w.push(vec![(5, 1.0)]);
        with_strand.w.push(vec![(6, 1.0)]);
        let base = with_strand.w.len() - 2;
        with_strand.caps.push((base, base + 1));
        with_strand.cap_helix.push(99);
        with_strand.cap_nt.push(vec![5, 6]);
        with_strand.radius.push(SINGLE_STRAND_RADIUS_NM);
        let pairs = eligible_pairs(&with_strand, None);
        let strand_idx = with_strand.caps.len() - 1;
        // Nucleotides 5, 6 are IN helix 0, so both the shared-nucleotide test and
        // the separation test reject those pairs; only helix 1 remains eligible.
        for &(a, b) in &pairs {
            if a == strand_idx || b == strand_idx {
                let other = if a == strand_idx { b } else { a };
                assert_eq!(
                    with_strand.cap_helix[other], 1,
                    "a strand capsule must not pair with its own helix"
                );
            }
        }
        assert!(pairs
            .iter()
            .any(|&(a, b)| a == strand_idx || b == strand_idx));
    }

    #[test]
    fn a_lone_nucleotide_gets_a_degenerate_point_capsule() {
        let (pos, segs) = two_duplexes(11, 3.0);
        let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
        let n = d.caps.len();
        let out = add_strand_capsules(&d, &[vec![7]], SINGLE_STRAND_RADIUS_NM, 2);
        assert_eq!(out.caps.len(), n + 1);
        let last = out.caps[n];
        assert_eq!(
            last.0, last.1,
            "a single nucleotide is a zero-length capsule"
        );
        // And `seg_seg` treats it as a point rather than dividing by zero.
        let nodes_pos = pos.row(7);
        let (dist, _, _, _) = seg_seg(nodes_pos, nodes_pos, [10.0, 0.0, 0.0], [10.0, 1.0, 0.0]);
        assert!(dist.is_finite() && dist > 9.0);
    }

    #[test]
    fn seg_seg_matches_known_configurations() {
        // Parallel offset segments: closest approach is the perpendicular gap.
        let (d, _s, _t, _) = seg_seg(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [1.0, 2.0, 0.0],
        );
        assert!((d - 2.0).abs() < 1e-12, "{d}");
        // Crossing perpendicular segments touching at the origin.
        let (d, _, _, _) = seg_seg(
            [-1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0],
        );
        assert!(d < 1e-12, "{d}");
        // Endpoint-to-endpoint: clamping must pick the near ends.
        let (d, s, t, _) = seg_seg(
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
        );
        assert!((d - 2.0).abs() < 1e-12, "{d}");
        assert!((s - 1.0).abs() < 1e-12 && t.abs() < 1e-12, "s={s} t={t}");
    }

    #[test]
    fn exclusion_is_monotone_where_point_repulsion_is_not() {
        // The module docs' central claim, as a test. Point repulsion costs 78.8 kT
        // at 1.8 nm and 0.0 at 1.2 nm; this term must be MONOTONE — closer is
        // always costlier, with no window where two helices pass through freely.
        let mut last = -1.0;
        for sep in [2.4_f64, 2.0, 1.8, 1.5, 1.2, 0.9, 0.6] {
            let (pos, segs) = two_duplexes(11, sep);
            // No designed floor: the floor exists to accept the DESIGN's own
            // packing, and here the built geometry is the geometry under test, so
            // flooring would zero every energy by construction.
            let (e, _) = term(&pos, &segs, false).energy_gradient(&pos);
            assert!(
                e >= last,
                "energy must not fall as helices approach: {e} at {sep} nm after {last}"
            );
            last = e;
        }
        assert!(last > 0.0, "the closest separation must cost something");
    }

    #[test]
    fn the_designed_floor_accepts_the_built_packing() {
        // With the floor on, the built geometry costs ~0 however tight it is —
        // that is the point: the term must not fight PyfuRNAce's own packing.
        for sep in [1.2_f64, 0.9] {
            let (pos, segs) = two_duplexes(11, sep);
            let t = term(&pos, &segs, true);
            let (e, _) = t.energy_gradient(&pos);
            assert_eq!(e, 0.0, "built geometry must be free at sep {sep}");
            assert!(t.n_floored > 0, "some pair must have been floored at {sep}");
            // And closing further from there still costs.
            let mut closer = pos.clone();
            for i in 0..closer.len() {
                let r = closer.row(i);
                if r[0] > sep * 0.5 {
                    closer.set_row(i, [r[0] - 0.25, r[1], r[2]]);
                }
            }
            assert!(t.energy_gradient(&closer).0 > 0.0, "closing must cost");
        }
    }

    #[test]
    fn the_gradient_matches_a_central_difference_through_the_smoothed_centreline() {
        // The gradient goes through W^T, so this also tests that the smoothing
        // operator is differentiated correctly — the part an analytic shortcut
        // would get wrong.
        let (pos, segs) = two_duplexes(11, 1.2);
        let t = term(&pos, &segs, false);
        let (e, _) = t.energy_gradient(&pos);
        assert!(
            e > 0.0,
            "the fixture must be in contact for this to test anything"
        );
        let worst = central_difference_max_rel(&pos, |p| t.energy_gradient(p), 1e-6, None);
        assert!(worst < 1e-6, "max relative gradient error {worst:e}");
    }

    #[test]
    fn the_finite_difference_residual_tracks_pythons_own_h_sweep() {
        // WHY A SWEEP AND NOT A SINGLE TOLERANCE. This term's residual is
        // NON-MONOTONE in h, and each regime has a different cause. Measured on the
        // identical fixture (11-bp duplexes at 1.2 nm, no designed floor), Rust
        // against Python:
        //
        //   h      Python     Rust       agreement
        //   1e-5   9.6233e-1  9.6233e-1  5 digits
        //   1e-6   2.8231e-7  8.8108e-8  3.2x apart
        //   1e-7   3.4759e-6  3.4759e-6  5 digits
        //   1e-8   2.6590e-5  2.7640e-5  4%
        //
        // The two ill-conditioned ends agree to 4-5 digits, and they are the
        // informative ones:
        //
        //   - h = 1e-5 is large enough to move the closest-approach point across a
        //     CLAMP boundary in `seg_seg`, so the central difference straddles two
        //     branches of a piecewise-smooth function. Both implementations
        //     reproduce 0.96 because they clamp in the same places — which is what
        //     makes the three-step clamp order load-bearing.
        //   - h = 1e-7 and 1e-8 are cancellation: E is ~1.1e4 here, so differencing
        //     two nearly-equal energies loses digits as h shrinks. Python's own
        //     docstring names this signature — error that GROWS as h shrinks is
        //     floating-point cancellation, not a gradient fault.
        //
        // h = 1e-6 is the sweet spot and therefore the one point NOT pinned tightly.
        // It is where the true residual is nearest zero, so what remains is
        // last-bit noise whose size depends on summation order — and Rust's
        // per-pair loop sums in a different order from numpy's vectorised
        // reduction. Both are ~1e-7, about an ORDER below the h = 1e-7 value
        // (measured ratios 39.5x in Rust, 12.3x in Python);
        // asserting a 2x window on a noise floor would be asserting that two
        // unrelated roundings agree.
        let (pos, segs) = two_duplexes(11, 1.2);
        let t = term(&pos, &segs, false);
        let probe = |h: f64| central_difference_max_rel(&pos, |p| t.energy_gradient(p), h, None);

        let (r5, r6, r7, r8) = (probe(1e-5), probe(1e-6), probe(1e-7), probe(1e-8));
        // The clamp-crossing and cancellation ends, held to 10%: these are
        // dominated by real structure (clamp geometry, energy magnitude), not by
        // rounding.
        for (name, got, want) in [("h=1e-5", r5, 9.6233e-1), ("h=1e-7", r7, 3.4759e-6)] {
            assert!(
                (got - want).abs() < 0.1 * want,
                "{name}: residual {got:e} vs Python's {want:e}"
            );
        }
        assert!(
            (r8 - 2.6590e-5).abs() < 0.2 * 2.6590e-5,
            "h=1e-8: {r8:e} vs Python's 2.6590e-5"
        );
        // The sweet spot: only that it IS a noise floor, orders below h = 1e-7.
        assert!(r6 < 1e-6, "h=1e-6 should be a noise floor, got {r6:e}");
        // And the cancellation ordering across the small-h tail.
        assert!(r6 < r7 && r7 < r8, "{r6:e} < {r7:e} < {r8:e}");
    }

    #[test]
    fn a_pair_beyond_reach_contributes_nothing_and_costs_no_gradient() {
        let (pos, segs) = two_duplexes(11, 8.0);
        let t = term(&pos, &segs, false);
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(e, 0.0);
        assert!(g.iter().all(|&x| x == 0.0));
        assert!(
            !t.data.pairs.is_empty(),
            "pairs exist, they are just far apart"
        );
    }

    #[test]
    fn same_chain_grouping_removes_pairs_and_an_empty_group_removes_none() {
        let (pos, segs) = two_duplexes(11, 1.2);
        let d = build_capsules(&pos, &segs, 6, BP_PER_CAPSULE, HELIX_RADIUS_NM, TURN_BP);
        let n_all = d.pairs.len();
        // Both helices in ONE coaxial chain: every cross-helix pair is same-chain.
        let g_one = capsule_groups(&d, &segs, &[vec![0, 1]]);
        assert_eq!(pairs_excluding_groups(&d, &g_one).len(), 0);
        // Separate chains: nothing is removed.
        let g_two = capsule_groups(&d, &segs, &[vec![0], vec![1]]);
        assert_eq!(pairs_excluding_groups(&d, &g_two).len(), n_all);
        // An EMPTY group must not disable exclusion — the documented rule.
        let empty = vec![BTreeSet::new(); d.caps.len()];
        assert_eq!(pairs_excluding_groups(&d, &empty).len(), n_all);
    }

    #[test]
    fn a_kissing_loop_gets_a_pseudo_segment_only_when_long_enough() {
        let (_pos, segs) = two_duplexes(11, 3.0);
        let kl6: Vec<(usize, usize)> = (0..6).map(|k| (100 + k, 200 + k)).collect();
        let kl3: Vec<(usize, usize)> = (0..3).map(|k| (300 + k, 400 + k)).collect();
        let out = segments_with_closable_loops(&segs, &[kl6.clone(), kl3], 6);
        assert_eq!(out.len(), segs.len() + 1, "the 3-bp loop is below min_bp");
        assert_eq!(out[out.len() - 1], kl6);
    }
}
