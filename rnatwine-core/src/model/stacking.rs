//! Struts that keep a helical stack behaving like a helix, plus the
//! geometric observables used to tell whether it still is.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeSet;

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::scale;
use crate::solve::junction::{bp_midpoints, stack_axis};

/// A-form rise per base pair, nm.
pub const AFORM_RISE_NM: f64 = 0.281;

/// Stiffness for axial struts, pN/nm, above the backbone's 2.6e3 so a stack bends rather
/// than telescopes.
pub const K_AXIAL: f64 = 3.0e5;

/// Stiffness for coaxial-continuation struts, pN/nm; one order below [`K_AXIAL`].
pub const K_COAXIAL: f64 = 3.0e4;

/// Default rung-midpoint separation cut for a seam brace, nm (not the A-form rise).
pub const SEAM_MAX_RISE_NM: f64 = 0.45;

/// Default rung-vector angle cut for a seam brace, degrees.
pub const SEAM_MAX_ANGLE_DEG: f64 = 35.0;

/// A strut set: edges with rest lengths and stiffnesses.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Struts {
    /// Edge index pairs.
    pub edges: Vec<(usize, usize)>,
    /// Rest length per edge, nm.
    pub rest: Vec<f64>,
    /// Stiffness per edge, pN/nm.
    pub k: Vec<f64>,
}

/// Per-step rise along the frame-derived helix axis, nm.
#[must_use]
pub fn stack_rise(pos: &Positions, seg: &[(usize, usize)]) -> Vec<f64> {
    let m = bp_midpoints(pos, seg);
    if m.len() < 2 {
        return Vec::new();
    }
    let ax = stack_axis(pos, seg);
    let c = crate::linalg::mean(&m);
    let s: Vec<f64> = m.iter().map(|&p| dot(sub(p, c), ax)).collect();
    s.windows(2).map(|w| (w[1] - w[0]).abs()).collect()
}

/// Distance of each base-pair midpoint from the stack's helix axis, nm: guards against
/// radial collapse no strand-local edge can detect.
#[must_use]
pub fn orbit_radius(pos: &Positions, seg: &[(usize, usize)]) -> Vec<f64> {
    let m = bp_midpoints(pos, seg);
    if m.is_empty() {
        return Vec::new();
    }
    let ax = stack_axis(pos, seg);
    let c = crate::linalg::mean(&m);
    m.iter()
        .map(|&p| {
            let d = sub(p, c);
            norm(sub(d, scale(ax, dot(d, ax))))
        })
        .collect()
}

/// Turning angle at consecutive base-pair-midpoint triples, degrees; preferred over
/// [`orbit_radius`] for short stacks, where axis fitting is biased.
#[must_use]
pub fn turning_angle(pos: &Positions, seg: &[(usize, usize)]) -> Vec<f64> {
    let m = bp_midpoints(pos, seg);
    if m.len() < 3 {
        return Vec::new();
    }
    (1..m.len() - 1)
        .map(|k| {
            let u = sub(m[k], m[k - 1]);
            let v = sub(m[k + 1], m[k]);
            (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos().to_degrees()
        })
        .collect()
}

/// End-versus-interior rise excess for one stack, nm: positive means the terminal steps
/// are stretched (fraying); `0.0` with no interior.
#[must_use]
pub fn fraying(pos: &Positions, seg: &[(usize, usize)]) -> f64 {
    let d = stack_rise(pos, seg);
    if d.len() < 3 {
        return 0.0;
    }
    let mut interior: Vec<f64> = d[1..d.len() - 1].to_vec();
    interior.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    // Median: mean of the two central values on an even count.
    let n = interior.len();
    let med =
        if n % 2 == 1 { interior[n / 2] } else { 0.5 * (interior[n / 2 - 1] + interior[n / 2]) };
    0.5 * (d[0] + d[d.len() - 1]) - med
}

/// Struts that hold stack rise constant while leaving bending free; `span < 2` errors, as
/// a one-step chord would resist bending as well as stretch.
pub fn axial_struts(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    k: f64,
    min_bp: usize,
    span: usize,
) -> Result<Struts> {
    if span < 2 {
        return Err(Error::Inconsistent(format!(
            "span must be >= 2 so the strut is bend-insensitive, got {span}"
        )));
    }
    let mut edges = Vec::new();
    for seg in segments {
        if seg.len() < min_bp {
            continue;
        }
        for a in 0..seg.len().saturating_sub(span) {
            let b = a + span;
            edges.push((seg[a].0, seg[b].0));
            edges.push((seg[a].1, seg[b].1));
        }
    }
    Ok(finish_struts(pos, edges, k, false))
}

/// Cross-strand struts that hold a base pair's radial standoff from the axis; `span < 1`
/// errors, and edges are deduplicated and sorted (order affects summation).
pub fn radial_struts(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    k: f64,
    min_bp: usize,
    span: usize,
) -> Result<Struts> {
    if span < 1 {
        return Err(Error::Inconsistent(format!("span must be >= 1, got {span}")));
    }
    let mut edges = Vec::new();
    for seg in segments {
        if seg.len() < min_bp {
            continue;
        }
        for a in 0..seg.len().saturating_sub(span) {
            let ((i, j), (p, q)) = (seg[a], seg[a + span]);
            edges.push((i, q));
            edges.push((j, p));
        }
    }
    Ok(finish_struts(pos, edges, k, true))
}

/// Continuation struts across `coaxial` junctions (not crossovers), to stop end fraying;
/// `pos` must be an unstrained reference configuration.
#[must_use]
pub fn coaxial_struts(
    pos: &Positions,
    junctions: &[crate::solve::junction::Junction],
    segments: &[Vec<(usize, usize)>],
    k: f64,
    n_bp: usize,
) -> Struts {
    let mid = |p: (usize, usize)| scale(crate::linalg::add(pos.row(p.0), pos.row(p.1)), 0.5);
    let mut edges = Vec::new();
    for j in junctions {
        if j.kind != crate::solve::junction::JunctionKind::Coaxial {
            continue;
        }
        if j.body_a >= segments.len() || j.body_b >= segments.len() {
            continue;
        }
        let (sa, sb) = (&segments[j.body_a], &segments[j.body_b]);
        if sa.len() < n_bp || sb.len() < n_bp {
            continue;
        }
        // Four candidate end pairings; ties break toward the first, so order is
        // observable.
        let cands = [
            (sa[sa.len() - 1], sb[0]),
            (sa[0], sb[sb.len() - 1]),
            (sa[sa.len() - 1], sb[sb.len() - 1]),
            (sa[0], sb[0]),
        ];
        let mut which = 0usize;
        let mut best = f64::INFINITY;
        for (n, &(p, q)) in cands.iter().enumerate() {
            let d = norm(sub(mid(p), mid(q)));
            if d < best {
                best = d;
                which = n;
            }
        }
        let ta = if which == 0 || which == 2 { sa[sa.len() - 1] } else { sa[0] };
        let tb = if which == 0 || which == 3 { sb[0] } else { sb[sb.len() - 1] };
        let ia = sa.iter().position(|&x| x == ta).unwrap_or(0);
        let ib = sb.iter().position(|&x| x == tb).unwrap_or(0);
        for u in 0..n_bp {
            // Walk inward from whichever end was chosen.
            let pa = if ia + 1 >= sa.len() {
                sa[ia.saturating_sub(u)]
            } else {
                sa[(ia + u).min(sa.len() - 1)]
            };
            let pb =
                if ib == 0 { sb[(ib + u).min(sb.len() - 1)] } else { sb[ib.saturating_sub(u)] };
            edges.push((pa.0, pb.0));
            edges.push((pa.1, pb.1));
            edges.push((pa.0, pb.1));
        }
    }
    finish_struts(pos, edges, k, true)
}

/// Attach rest lengths and stiffnesses, optionally deduplicating and sorting.
fn finish_struts(pos: &Positions, edges: Vec<(usize, usize)>, k: f64, dedupe: bool) -> Struts {
    let edges: Vec<(usize, usize)> = if dedupe {
        let s: BTreeSet<(usize, usize)> =
            edges.into_iter().map(|(a, b)| (a.min(b), a.max(b))).collect();
        s.into_iter().collect()
    } else {
        edges
    };
    let rest = edges.iter().map(|&(a, b)| norm(sub(pos.row(a), pos.row(b)))).collect();
    let n = edges.len();
    Struts { edges, rest, k: vec![k; n] }
}

/// Cross-braces for base pairs that stack geometrically but not in register. Pass an
/// unformed kissing loop's pairs in `exclude_pairs`, or they are braced at the splayed distance.
#[must_use]
pub fn seam_braces(
    pos: &Positions,
    pairs: &[(usize, usize)],
    segments: &[Vec<(usize, usize)>],
    max_rise_nm: f64,
    max_angle_deg: f64,
    exclude_pairs: &[(usize, usize)],
) -> Vec<(usize, usize)> {
    let pl: Vec<(usize, usize)> = pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    if pl.is_empty() {
        return Vec::new();
    }
    let in_seg: BTreeSet<(usize, usize)> =
        segments.iter().flatten().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let excl: BTreeSet<(usize, usize)> =
        exclude_pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();

    let mid: Vec<Vec3> =
        pl.iter().map(|&(i, j)| scale(crate::linalg::add(pos.row(i), pos.row(j)), 0.5)).collect();
    let vec_n: Vec<Vec3> = pl
        .iter()
        .map(|&(i, j)| {
            let v = sub(pos.row(j), pos.row(i));
            let n = norm(v);
            // A zero-length rung is left unnormalised rather than producing NaN.
            scale(v, 1.0 / if n == 0.0 { 1.0 } else { n })
        })
        .collect();

    let cos_tol = max_angle_deg.to_radians().cos();
    let mut out: Vec<(usize, usize)> = Vec::new();
    for (k, &p) in pl.iter().enumerate() {
        if excl.contains(&p) || in_seg.contains(&p) {
            continue;
        }
        // Nearest other pair by rung midpoint.
        let mut best = (f64::INFINITY, usize::MAX);
        for (m, &mm) in mid.iter().enumerate() {
            if m == k {
                continue;
            }
            let d = norm(sub(mm, mid[k]));
            if d < best.0 {
                best = (d, m);
            }
        }
        let (d, m) = best;
        if m == usize::MAX || d > max_rise_nm {
            continue;
        }
        // Rung vectors near-parallel or near-antiparallel both qualify (abs of the dot).
        if dot(vec_n[k], vec_n[m]).abs() < cos_tol {
            continue;
        }
        let (i, j) = p;
        let (a, b) = pl[m];
        // Orient by proximity so the "side" edges run along the two backbones
        // rather than crossing, which would brace a twisted rest state.
        let straight = norm(sub(pos.row(i), pos.row(a))) + norm(sub(pos.row(j), pos.row(b)));
        let crossed = norm(sub(pos.row(i), pos.row(b))) + norm(sub(pos.row(j), pos.row(a)));
        let quad = if straight <= crossed {
            [(i, a), (j, b), (i, b), (a, j)]
        } else {
            [(i, b), (j, a), (i, a), (j, b)]
        };
        out.extend(quad.into_iter().map(|(u, v)| (u.min(v), u.max(v))));
    }
    // Deduplicate preserving first-seen (insertion) order, not sorted order.
    let mut seen = BTreeSet::new();
    out.into_iter().filter(|e| seen.insert(*e)).collect()
}

/// Seam braces appended to an existing edge set (the caller applies them). `k_brace = None`
/// uses the max existing stiffness; existing edges are dropped so a repeat call adds nothing.
#[must_use]
pub fn add_seam_braces(
    pos_built: &Positions,
    pairs: &[(usize, usize)],
    segments: &[Vec<(usize, usize)>],
    existing_edges: &[(usize, usize)],
    existing_k: &[f64],
    k_brace: Option<f64>,
    max_rise_nm: f64,
    max_angle_deg: f64,
    exclude_pairs: &[(usize, usize)],
) -> Struts {
    let e = seam_braces(pos_built, pairs, segments, max_rise_nm, max_angle_deg, exclude_pairs);
    if e.is_empty() {
        return Struts::default();
    }
    let have: BTreeSet<(usize, usize)> =
        existing_edges.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let e: Vec<(usize, usize)> = e.into_iter().filter(|x| !have.contains(x)).collect();
    if e.is_empty() {
        return Struts::default();
    }
    let k = k_brace.unwrap_or_else(|| existing_k.iter().copied().fold(f64::NEG_INFINITY, f64::max));
    finish_struts(pos_built, e, k, false)
}

/// A design-coaxial seam: a base pair at one end of segment `lo` and one at an end of
/// segment `hi`, joined by a covalent step on one strand and stacked end to end, so the two
/// segments are one helix the builder split. `p1` and `p2` are ORIENTED (`.0` on one strand,
/// `.1` on the other); `lo_rev`, `hi_rev` and `hi_swapped` say how the stored segments map
/// onto that orientation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoaxialSeam {
    /// Segment holding the seam's first pair.
    pub lo: usize,
    /// Segment holding the seam's second pair.
    pub hi: usize,
    /// First pair, oriented.
    pub p1: (usize, usize),
    /// Second pair, oriented.
    pub p2: (usize, usize),
    /// The covalent step runs on the `.0` strand (`p2.0 == p1.0 + 1`); otherwise on the
    /// `.1` strand (`p2.1 == p1.1 + 1`).
    pub continuous_0: bool,
    /// `p1` is the FIRST pair of `segments[lo]`, so that segment is walked backwards
    /// to reach the seam.
    pub lo_rev: bool,
    /// `p2` is the LAST pair of `segments[hi]`, so that segment is walked backwards
    /// away from the seam.
    pub hi_rev: bool,
    /// `p2` is the stored `segments[hi]` tuple with its elements swapped: the continuous
    /// strand sits in the other slot there.
    pub hi_swapped: bool,
    /// Built midpoint separation, nm.
    pub mid_nm: f64,
    /// Built rung-vector angle, degrees.
    pub rung_deg: f64,
}

impl CoaxialSeam {
    /// The pair of `segments[hi]` one step past `p2` away from the seam, oriented like
    /// `p2`; `None` for a one-pair segment.
    fn hi_next(&self, seg: &[(usize, usize)]) -> Option<(usize, usize)> {
        if seg.len() < 2 {
            return None;
        }
        let t = if self.hi_rev { seg[seg.len() - 2] } else { seg[1] };
        Some(if self.hi_swapped { (t.1, t.0) } else { t })
    }

    /// The pair of `segments[lo]` one step before `p1` away from the seam; `None` for a
    /// one-pair segment.
    fn lo_prev(&self, seg: &[(usize, usize)]) -> Option<(usize, usize)> {
        if seg.len() < 2 {
            return None;
        }
        Some(if self.lo_rev { seg[1] } else { seg[seg.len() - 2] })
    }
}

/// Seams between segments: two base pairs at segment ends joined by a covalent step
/// `nt -> nt + 1` on one strand, built midpoints within `mid_nm` and oriented rung
/// vectors within `angle_deg` — the test [`crate::io::elastic_build`]'s topological
/// classifier uses to tell a coaxial step from a crossover. A pair interior to its
/// segment is never a seam pair. A segment end that qualifies against two partners
/// keeps the nearer; the result is sorted by `(lo, hi)`.
#[must_use]
pub fn coaxial_seams(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    mid_nm: f64,
    angle_deg: f64,
) -> Vec<CoaxialSeam> {
    // nucleotide -> (segment, index in segment, slot in the pair)
    let mut where_nt: std::collections::HashMap<usize, (usize, usize, u8)> =
        std::collections::HashMap::new();
    for (si, seg) in segments.iter().enumerate() {
        for (k, &(a, b)) in seg.iter().enumerate() {
            where_nt.insert(a, (si, k, 0));
            where_nt.insert(b, (si, k, 1));
        }
    }
    let mid = |(i, j): (usize, usize)| scale(crate::linalg::add(pos.row(i), pos.row(j)), 0.5);
    let rung = |(i, j): (usize, usize)| sub(pos.row(j), pos.row(i));

    let mut found: Vec<CoaxialSeam> = Vec::new();
    for (&nt, &(x, kx, slot_x)) in &where_nt {
        let Some(&(y, ky, slot_y)) = where_nt.get(&(nt + 1)) else { continue };
        if x == y {
            continue;
        }
        let (sx, sy) = (&segments[x], &segments[y]);
        let at_end = |k: usize, len: usize| k == 0 || k + 1 == len;
        if !at_end(kx, sx.len()) || !at_end(ky, sy.len()) {
            continue;
        }
        // Walk `lo` towards the seam and `hi` away from it.
        let lo_rev = kx == 0 && sx.len() > 1;
        let hi_rev = ky + 1 == sy.len() && sy.len() > 1;
        let hi_swapped = slot_x != slot_y;
        let p1 = sx[kx];
        let raw2 = sy[ky];
        let p2 = if hi_swapped { (raw2.1, raw2.0) } else { raw2 };
        let d = norm(sub(mid(p2), mid(p1)));
        let (r1, r2) = (rung(p1), rung(p2));
        let deg = (dot(r1, r2) / (norm(r1) * norm(r2))).clamp(-1.0, 1.0).acos().to_degrees();
        if d >= mid_nm || deg >= angle_deg {
            continue;
        }
        found.push(CoaxialSeam {
            lo: x,
            hi: y,
            p1,
            p2,
            continuous_0: slot_x == 0,
            lo_rev,
            hi_rev,
            hi_swapped,
            mid_nm: d,
            rung_deg: deg,
        });
    }
    // One seam per segment end, nearest first. A one-pair segment is its own head and
    // tail, so it may sit between two stacks and carry a seam on each side; the second
    // one is recorded against its other end (`hi_rev` / `lo_rev` flipped).
    found.sort_by(|a, b| {
        a.mid_nm
            .partial_cmp(&b.mid_nm)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then((a.lo, a.hi).cmp(&(b.lo, b.hi)))
    });
    let mut ends_taken: BTreeSet<(usize, bool)> = BTreeSet::new();
    let mut kept: Vec<CoaxialSeam> = Vec::new();
    for mut s in found {
        let (mut lo_end, mut hi_end) = (seam_end_lo(&s), seam_end_hi(&s));
        if ends_taken.contains(&lo_end) {
            if segments[s.lo].len() != 1 {
                continue;
            }
            s.lo_rev = !s.lo_rev;
            lo_end = seam_end_lo(&s);
        }
        if ends_taken.contains(&hi_end) {
            if segments[s.hi].len() != 1 {
                continue;
            }
            s.hi_rev = !s.hi_rev;
            hi_end = seam_end_hi(&s);
        }
        if ends_taken.contains(&lo_end) || ends_taken.contains(&hi_end) {
            continue;
        }
        ends_taken.insert(lo_end);
        ends_taken.insert(hi_end);
        kept.push(s);
    }
    kept.sort_by_key(|s| (s.lo, s.hi));
    kept
}

/// The end of `segments[lo]` a seam sits at: `(lo, tail?)`. Walked forwards the seam is
/// at the tail (last pair), reversed at the head.
fn seam_end_lo(s: &CoaxialSeam) -> (usize, bool) {
    (s.lo, !s.lo_rev)
}

/// The end of `segments[hi]` a seam sits at: `(hi, tail?)`. Walked forwards the seam is
/// at the head (first pair), reversed at the tail.
fn seam_end_hi(s: &CoaxialSeam) -> (usize, bool) {
    (s.hi, s.hi_rev)
}

/// Whether a seam's stack runs `p1 -> p2` along strand `p1.0`, 5' to 3': the continuous strand
/// says so where there is one (`p1.0 -> p2.0`, or `p2.1 -> p1.1`, one step), and says the reverse
/// when it runs `p2 -> p1`. Across an interior loop neither strand runs straight through, and the
/// pairs' numbering along that strand decides.
#[must_use]
pub fn seam_runs_forward(p1: (usize, usize), p2: (usize, usize)) -> bool {
    let ((a1, b1), (a2, b2)) = (p1, p2);
    if a2 == a1 + 1 || b2 + 1 == b1 {
        true
    } else if a1 == a2 + 1 || b1 + 1 == b2 {
        false
    } else {
        a2 > a1
    }
}

/// The two stack diagonals across each seam, at built rests, with the roles a
/// within-segment step `(i, j) -> (i + 1, j - 1)` gives `(i, j - 1)` (twist-dominant,
/// `k_diag_t`) and `(i + 1, j)` (bend-sensitive, `k_diag_b`). Which seam pair plays `i` is
/// read from the strand ([`seam_runs_forward`]). Edges
/// are pushed `(p1.0, p2.1)` then `(p2.0, p1.1)` whatever their roles. Edges already in
/// `existing` are dropped and counted, so a seam brace or cage edge is not doubled.
#[must_use]
pub fn seam_stack_struts(
    pos: &Positions,
    seams: &[CoaxialSeam],
    k_diag_t: f64,
    k_diag_b: f64,
    existing: &std::collections::HashSet<(usize, usize)>,
) -> (Struts, usize) {
    let mut st = Struts::default();
    let mut dropped = 0;
    for s in seams {
        let (a1, b1) = s.p1;
        let (a2, b2) = s.p2;
        let forward = seam_runs_forward(s.p1, s.p2);
        let (k12, k21) = if forward { (k_diag_t, k_diag_b) } else { (k_diag_b, k_diag_t) };
        for (u, v, k) in [(a1, b2, k12), (a2, b1, k21)] {
            if existing.contains(&(u.min(v), u.max(v))) {
                dropped += 1;
                continue;
            }
            st.edges.push((u, v));
            st.rest.push(norm(sub(pos.row(u), pos.row(v))));
            st.k.push(k);
        }
    }
    (st, dropped)
}

/// Bending triples the strand chain lacks across each seam: on the strand that is NOT
/// covalently continuous through the seam, the two triples centred on its two seam
/// nucleotides, each reaching one pair into a segment. The continuous strand already
/// has its triples from the chain. A one-pair segment contributes no far neighbour on
/// its side, so that triple is omitted.
#[must_use]
pub fn seam_bend_triples(
    seams: &[CoaxialSeam],
    segments: &[Vec<(usize, usize)>],
) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    for s in seams {
        let side = |p: (usize, usize)| if s.continuous_0 { p.1 } else { p.0 };
        let (m1, m2) = (side(s.p1), side(s.p2));
        if let Some(prev) = s.lo_prev(&segments[s.lo]) {
            out.push((side(prev), m1, m2));
        }
        if let Some(next) = s.hi_next(&segments[s.hi]) {
            out.push((m1, m2, side(next)));
        }
    }
    out
}

/// Segments with the segments a seam chain joins concatenated into one run, oriented so
/// slot 0 is one physical strand along the whole run (each segment walked from the end the
/// chain enters, tuples swapped where needed). Merged runs come first, by lowest segment
/// index, then untouched segments in order; a seam cycle is broken at its lowest-indexed
/// segment.
#[must_use]
pub fn merge_seam_segments(
    segments: &[Vec<(usize, usize)>],
    seams: &[CoaxialSeam],
) -> Vec<Vec<(usize, usize)>> {
    let n = segments.len();
    // (segment, tail?) -> (other segment, its end at the seam (tail?), swap)
    let mut link: std::collections::HashMap<(usize, bool), (usize, bool, bool)> =
        std::collections::HashMap::new();
    for s in seams {
        let (a, b) = (seam_end_lo(s), seam_end_hi(s));
        link.insert(a, (b.0, b.1, s.hi_swapped));
        link.insert(b, (a.0, a.1, s.hi_swapped));
    }
    let in_seam: BTreeSet<usize> = seams.iter().flat_map(|s| [s.lo, s.hi]).collect();
    let mut used = vec![false; n];
    let mut out = Vec::new();
    // Start a chain at a free end (an end with no link) of the lowest unused segment;
    // a pure cycle has none, so start at its head instead.
    let mut order: Vec<usize> = in_seam.iter().copied().collect();
    order.sort_unstable();
    for &seed in &order {
        if used[seed] {
            continue;
        }
        // Enter at the chain's free end, found by walking out of the seed's head: the lowest
        // segment of a chain can be interior, and entering there would cut the chain at it,
        // leaving the joins behind it unrestrained. A pure cycle has no free end: its head.
        let (start, enter_tail) = {
            let (mut cur, mut out_tail, mut steps) = (seed, false, 0usize);
            loop {
                match link.get(&(cur, out_tail)) {
                    None => break (cur, out_tail),
                    Some(&(next, next_end_tail, _)) => {
                        if next == seed || steps > n {
                            break (seed, false);
                        }
                        cur = next;
                        out_tail = !next_end_tail;
                        steps += 1;
                    }
                }
            }
        };
        let mut run = Vec::new();
        let (mut cur, mut entered_at_tail, mut swap) = (start, enter_tail, false);
        loop {
            used[cur] = true;
            let mut v = segments[cur].clone();
            if entered_at_tail {
                v.reverse();
            }
            if swap {
                for p in &mut v {
                    *p = (p.1, p.0);
                }
            }
            run.extend(v);
            // Leave by the other end (for a one-pair segment, the end not entered).
            let exit_tail = !entered_at_tail;
            let Some(&(next, next_end_tail, sw)) = link.get(&(cur, exit_tail)) else { break };
            if used[next] {
                break;
            }
            swap ^= sw;
            entered_at_tail = next_end_tail;
            cur = next;
        }
        out.push(run);
    }
    for (i, seg) in segments.iter().enumerate() {
        if !used[i] {
            out.push(seg.clone());
        }
    }
    out
}

#[cfg(test)]
#[path = "../tests/model_stacking.rs"]
mod tests;
