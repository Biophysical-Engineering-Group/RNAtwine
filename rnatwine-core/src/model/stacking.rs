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

/// Two candidate partner distances within this of each other are one distance, decided by the
/// copy-relative keys of [`seam_braces_framed`] instead: a rigid copy or a seated join read in two
/// placements differs only in rounding (about 1e-15 nm), and a symmetric ring's images tie by
/// construction. A rounding tolerance, not a model parameter.
pub const SEAM_TIE_NM: f64 = 1e-9;

/// One frame a seam brace is read in ([`seam_braces_framed`]): which coordinate set, and the
/// pairs (indices into the pair list) it holds as candidate partners.
#[derive(Debug, Clone, PartialEq)]
pub struct SeamFrame {
    /// Index of the frame's coordinates in the `positions` slice.
    pub pos: usize,
    /// Pairs the frame holds, as indices into the pair list.
    pub members: Vec<usize>,
    /// Order-free, copy-label-free key of the frame itself: `(0, "", "")` for a copy's own rows,
    /// `(1, site a, site b)` for a join's seated pose. Decides which frame's rests a brace edge
    /// two pairs reach in different frames keeps.
    pub key: (u8, String, String),
}

/// A frame holding one pair, with the pair's copy-relative rank of that frame (lower wins a tie
/// of distances): `(0, "", 0)` its copy's own rows; `(1, the join's site on the pair's copy, 0 if
/// the pair's copy is the join's `a` end else 1)` a join's seated pose.
pub type FrameRank = (u8, String, u8);

/// [`seam_braces`] read in placement-independent frames instead of on one placed geometry. Pair
/// `k` (of `pairs`, normalised `(min, max)`) not flagged in `skip` takes its nearest partner by
/// rung midpoint over every frame in `holders[k]` (each frame's own members, `k` excluded). Ties
/// within [`SEAM_TIE_NM`] go to the lower [`FrameRank`], then the lower `partner_key(k, m)` (the
/// partner's side and copy-local indices), never to a list or declaration order. The chosen pair
/// is braced as [`seam_braces`] braces it (rise within `max_rise_nm`, rungs within
/// `max_angle_deg` of parallel or antiparallel, the quad oriented by proximity), with the
/// orientation and every rest read in the frame that won. An edge two quads reach keeps the rest
/// of the nearer quad, then of the frame with the lower [`SeamFrame::key`], then the shorter rest.
/// The result is sorted by edge.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn seam_braces_framed(
    pairs: &[(usize, usize)],
    positions: &[Positions],
    frames: &[SeamFrame],
    holders: &[Vec<(usize, FrameRank)>],
    partner_key: &dyn Fn(usize, usize) -> (u8, usize, usize),
    skip: &[bool],
    max_rise_nm: f64,
    max_angle_deg: f64,
) -> Vec<((usize, usize), f64)> {
    let cos_tol = max_angle_deg.to_radians().cos();
    let mid =
        |p: &Positions, (i, j): (usize, usize)| scale(crate::linalg::add(p.row(i), p.row(j)), 0.5);
    let unit = |p: &Positions, (i, j): (usize, usize)| {
        let v = sub(p.row(j), p.row(i));
        let n = norm(v);
        scale(v, 1.0 / if n == 0.0 { 1.0 } else { n })
    };
    // edge -> (origin distance, frame key, rest)
    type EdgePick = (f64, (u8, String, String), f64);
    // (distance, frame rank, partner key, partner pair, frame)
    type PairPick = (f64, FrameRank, (u8, usize, usize), usize, usize);
    let mut best_edge: std::collections::BTreeMap<(usize, usize), EdgePick> =
        std::collections::BTreeMap::new();
    for (k, &p) in pairs.iter().enumerate() {
        if skip[k] {
            continue;
        }
        let mut best: Option<PairPick> = None;
        for (f, rank) in &holders[k] {
            let fr = &frames[*f];
            let pos = &positions[fr.pos];
            let mk = mid(pos, p);
            for &m in &fr.members {
                if m == k {
                    continue;
                }
                let d = norm(sub(mid(pos, pairs[m]), mk));
                let pk = partner_key(k, m);
                let better = match &best {
                    None => true,
                    Some((bd, br, bpk, _, _)) => {
                        if d < bd - SEAM_TIE_NM {
                            true
                        } else if d <= bd + SEAM_TIE_NM {
                            (rank, &pk) < (br, bpk)
                        } else {
                            false
                        }
                    }
                };
                if better {
                    best = Some((d, rank.clone(), pk, m, *f));
                }
            }
        }
        let Some((d, _, _, m, f)) = best else { continue };
        if d > max_rise_nm {
            continue;
        }
        let pos = &positions[frames[f].pos];
        if dot(unit(pos, p), unit(pos, pairs[m])).abs() < cos_tol {
            continue;
        }
        let (i, j) = p;
        let (a, b) = pairs[m];
        let straight = norm(sub(pos.row(i), pos.row(a))) + norm(sub(pos.row(j), pos.row(b)));
        let crossed = norm(sub(pos.row(i), pos.row(b))) + norm(sub(pos.row(j), pos.row(a)));
        let quad = if straight <= crossed {
            [(i, a), (j, b), (i, b), (a, j)]
        } else {
            [(i, b), (j, a), (i, a), (j, b)]
        };
        for (u, v) in quad {
            let e = (u.min(v), u.max(v));
            let rest = norm(sub(pos.row(e.0), pos.row(e.1)));
            let cand = (d, frames[f].key.clone(), rest);
            let keep = match best_edge.get(&e) {
                None => true,
                Some((od, okey, orest)) => {
                    if d < od - SEAM_TIE_NM {
                        true
                    } else if d <= od + SEAM_TIE_NM {
                        (&cand.1, cand.2) < (okey, *orest)
                    } else {
                        false
                    }
                }
            };
            if keep {
                best_edge.insert(e, cand);
            }
        }
    }
    best_edge.into_iter().map(|(e, (_, _, r))| (e, r)).collect()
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

/// What the strand that is not continuous through a seam does between the seam's two pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SeamClass {
    /// It leaves for another helix or ends there: a junction, a crossover exit, a nick.
    Junction,
    /// It runs on through one unpaired nucleotide.
    Bulge1,
    /// It runs on through 2 to [`SEAM_BULGE_MAX_NT`] unpaired nucleotides.
    BulgeLong,
}

/// Longest unpaired run between a seam's two pairs that is read as a bulge, nucleotides.
pub const SEAM_BULGE_MAX_NT: usize = 10;

/// Spread (1 sd) of the twist across a helix-on-helix stack, degrees, in [`SeamClass`] order:
/// 16 junction, 50 one-nucleotide-bulge and 13 longer-bulge interfaces of five ribosomal RNA
/// chains (the 23S of PDB 1S72, 4YBB and 1VY4, the 16S of 4YBB and 1VY4), each a strand
/// passing straight from one helix into the next, read between two-pair ideal-duplex frames on
/// the idealized sites and kept when stacked (axis bend at most 30 degrees, axis offset at most
/// 0.45 nm, two-step rise 0.35-0.85 nm). The spread is between interfaces, so it bounds the
/// freedom of one from above.
pub const SEAM_TWIST_SD_DEG: [f64; 3] = [8.4, 10.0, 14.7];

impl SeamClass {
    /// Every class, in the order of [`SEAM_TWIST_SD_DEG`].
    pub const ALL: [Self; 3] = [Self::Junction, Self::Bulge1, Self::BulgeLong];

    /// Total twist stiffness of a seam step of this class, pN*nm/rad^2: `kT / sd^2` at
    /// [`SEAM_TWIST_SD_DEG`] (199, 141 and 65, against 1145 for a duplex step).
    #[must_use]
    pub fn twist_stiffness(self) -> f64 {
        let sd = SEAM_TWIST_SD_DEG[self as usize].to_radians();
        crate::solve::curvature::KT_PN_NM / (sd * sd)
    }
}

/// The class of seam `s`: the strand that is not continuous through it is walked from each
/// of its two seam nucleotides toward the other, over unpaired nucleotides only (`paired`
/// by nucleotide), for at most [`SEAM_BULGE_MAX_NT`] of them.
#[must_use]
pub fn seam_class(
    s: &CoaxialSeam,
    strands: &crate::model::strands::Strands,
    paired: &[bool],
) -> SeamClass {
    let (b1, b2) = if s.continuous_0 { (s.p1.1, s.p2.1) } else { (s.p1.0, s.p2.0) };
    for (from, to) in [(b1, b2), (b2, b1)] {
        let mut x = from;
        for gap in 0..=SEAM_BULGE_MAX_NT {
            match strands.next(x) {
                Some(y) if y == to => {
                    return match gap {
                        0 => SeamClass::Junction,
                        1 => SeamClass::Bulge1,
                        _ => SeamClass::BulgeLong,
                    };
                }
                Some(y) if !paired.get(y).copied().unwrap_or(false) => x = y,
                _ => break,
            }
        }
    }
    SeamClass::Junction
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
/// covalently continuous through the seam, the two triples centered on its two seam
/// nucleotides, each reaching one pair into a segment. The continuous strand already
/// has its triples from the chain. A one-pair segment contributes no far neighbor on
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

/// A join between copies on the plain duplex register (a sticky end, an inverted cap), read as a
/// duplex continuing the stems it abuts: `fwd[k]` pairs `rev[k]`, as the join's loop lists them.
#[derive(Debug, Clone, PartialEq)]
pub struct DuplexJoint {
    /// The join's loop key.
    pub key: String,
    /// The forward half, in pair order.
    pub fwd: Vec<usize>,
    /// The reverse half, in pair order.
    pub rev: Vec<usize>,
}

impl DuplexJoint {
    /// The joint's pairs as one helix segment, in the order [`crate::solve::rigid::helix_segments`]
    /// gives a stem; `None` when they do not form one stacked run.
    #[must_use]
    pub fn segment(&self) -> Option<Vec<(usize, usize)>> {
        let pairs: Vec<(usize, usize)> =
            self.fwd.iter().zip(&self.rev).map(|(&a, &b)| (a.min(b), a.max(b))).collect();
        let mut sorted = pairs.clone();
        sorted.sort_unstable();
        let segs = crate::solve::rigid::helix_segments(&sorted, 1);
        (segs.len() == 1 && segs[0].len() == pairs.len()).then(|| segs[0].clone())
    }
}

/// Joints whose pairs continue one another as one stacked run merged into one joint: a duplex
/// declared as several adjacent joins (a sticky end written as two half-site joins) is the same
/// duplex as when declared as one, so the model does not depend on how it is written. Two joints
/// merge when the union of their pairs is one helix run ([`crate::solve::rigid::helix_segments`]);
/// a merged joint keeps its first member's orientation (`fwd` 5' to 3' along the strand its first
/// member's `fwd` lies on) and joins the members' keys with `+` in strand order. A joint that
/// continues no other is returned unchanged, and the order is the joints' own (each merged joint
/// at its first member's place), so the merge is canonical: the same pairs give the same joints
/// whatever the declaration.
#[must_use]
pub fn merge_continuous_joints(joints: Vec<DuplexJoint>) -> Vec<DuplexJoint> {
    let norm = |j: &DuplexJoint| -> Vec<(usize, usize)> {
        let mut v: Vec<(usize, usize)> =
            j.fwd.iter().zip(&j.rev).map(|(&a, &b)| (a.min(b), a.max(b))).collect();
        v.sort_unstable();
        v
    };
    let one_run = |pairs: &[(usize, usize)]| {
        let segs = crate::solve::rigid::helix_segments(pairs, 1);
        segs.len() == 1 && segs[0].len() == pairs.len()
    };
    // Groups of member indices with their pairs, merged until no two groups continue one another.
    type Group = (Vec<usize>, Vec<(usize, usize)>);
    let mut groups: Vec<Group> =
        joints.iter().enumerate().map(|(i, j)| (vec![i], norm(j))).collect();
    loop {
        let mut hit = None;
        'find: for a in 0..groups.len() {
            for b in a + 1..groups.len() {
                let mut u = groups[a].1.clone();
                u.extend_from_slice(&groups[b].1);
                u.sort_unstable();
                u.dedup();
                if u.len() == groups[a].1.len() + groups[b].1.len() && one_run(&u) {
                    hit = Some((a, b, u));
                    break 'find;
                }
            }
        }
        let Some((a, b, u)) = hit else { break };
        let (members, _) = groups.remove(b);
        groups[a].0.extend(members);
        groups[a].1 = u;
    }
    groups
        .into_iter()
        .map(|(mut members, pairs)| {
            if members.len() == 1 {
                return joints[members[0]].clone();
            }
            members.sort_unstable();
            let first = &joints[members[0]];
            let seg = crate::solve::rigid::helix_segments(&pairs, 1).remove(0);
            // `seg` runs the lower nucleotides ascending; the first member's `fwd` says which
            // strand the merged joint's `fwd` lies on.
            let lower = first.fwd[0] < first.rev[0];
            let (fwd, rev): (Vec<usize>, Vec<usize>) = if lower {
                seg.iter().copied().unzip()
            } else {
                seg.iter().rev().map(|&(a, b)| (b, a)).unzip()
            };
            // Keys in strand order: by each member's place along the merged `fwd`.
            let mut keyed: Vec<(usize, &str)> = members
                .iter()
                .map(|&m| {
                    let j = &joints[m];
                    let at = j
                        .fwd
                        .iter()
                        .chain(&j.rev)
                        .filter_map(|n| fwd.iter().position(|f| f == n))
                        .min();
                    (at.unwrap_or(usize::MAX), j.key.as_str())
                })
                .collect();
            keyed.sort_unstable();
            let key = keyed.iter().map(|(_, k)| *k).collect::<Vec<_>>().join("+");
            DuplexJoint { key, fwd, rev }
        })
        .collect()
}

/// The seams from each duplex joint's segment (`segments[n_design..]`, one per joint) to the stem
/// segments it continues. A seam needs a strand to run covalently from a joint end pair into a
/// stem end pair: `nt -> nt + 1` within one molecule, on a step that is not a crossover. The test
/// is topological, so a joint that starts apart gets its seams too. A segment end already in
/// `taken` (a design seam's) keeps that seam. Sorted by `(lo, hi)`.
#[must_use]
pub fn joint_seams(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    n_design: usize,
    strands: &crate::model::Strands,
    crossover_steps: &std::collections::HashSet<(usize, usize)>,
    taken: &BTreeSet<(usize, bool)>,
) -> Vec<CoaxialSeam> {
    let mut end_of: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for (si, seg) in segments.iter().enumerate().take(n_design) {
        for p in [seg.first(), seg.last()].into_iter().flatten() {
            end_of.insert(p.0, si);
            end_of.insert(p.1, si);
        }
    }
    let mut ends = taken.clone();
    let mut out = Vec::new();
    for js in n_design..segments.len() {
        let seg = &segments[js];
        let mut near: BTreeSet<usize> = BTreeSet::new();
        for p in [seg.first(), seg.last()].into_iter().flatten() {
            for nt in [p.0, p.1] {
                for q in [strands.prev(nt), strands.next(nt)].into_iter().flatten() {
                    if let Some(&si) = end_of.get(&q) {
                        near.insert(si);
                    }
                }
            }
        }
        for si in near {
            let pairs = [segments[si].clone(), seg.clone()];
            for mut s in coaxial_seams(pos, &pairs, f64::INFINITY, f64::INFINITY) {
                let (a, b) = if s.continuous_0 { (s.p1.0, s.p2.0) } else { (s.p1.1, s.p2.1) };
                let step = (a.min(b), a.max(b));
                if step.1 != step.0 + 1
                    || !strands.same_strand(step.0, step.1)
                    || crossover_steps.contains(&step)
                {
                    continue;
                }
                let map = [si, js];
                (s.lo, s.hi) = (map[s.lo], map[s.hi]);
                let (lo_end, hi_end) = (seam_end_lo(&s), seam_end_hi(&s));
                if ends.contains(&lo_end) || ends.contains(&hi_end) {
                    continue;
                }
                ends.insert(lo_end);
                ends.insert(hi_end);
                out.push(s);
            }
        }
    }
    out.sort_by_key(|s| (s.lo, s.hi));
    out
}

/// The segment ends a seam set occupies, as [`coaxial_seams`] counts them.
#[must_use]
pub fn seam_ends(seams: &[CoaxialSeam]) -> BTreeSet<(usize, bool)> {
    seams.iter().flat_map(|s| [seam_end_lo(s), seam_end_hi(s)]).collect()
}

/// `pos` with every copy a run passes through posed so that each duplex joint the run crosses is
/// seated: the first copy stays where `pos` has it, and each next copy is moved rigidly onto the
/// joint's ideal A-form duplex ([`crate::model::duplex_join::sites`]) from the copy before it.
/// The rests of a stack record across a joint are read here, so a joint that closes a cycle and
/// starts apart is held as one the placement seated. `None` when the run crosses no joint. A copy
/// reached twice (a run around a cycle) keeps its first pose; a move within 1e-9 of the identity
/// is the identity, so a seated joint's rests are the build's to the bit.
#[must_use]
pub fn seated_frame(
    pos: &Positions,
    run: &[(usize, usize)],
    joints: &[DuplexJoint],
    layout: &crate::model::assembly::CopyLayout,
) -> Option<Positions> {
    use crate::linalg::rigid_align;
    use crate::linalg::{add, mat_vec};
    type Pose = ([[f64; 3]; 3], Vec3);
    if layout.is_empty() {
        return None;
    }
    let copy_of = |n: usize| layout.copy_of(n);
    let ident: Pose = ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3]);
    let apply = |p: &Pose, v: Vec3| add(mat_vec(&p.0, v), p.1);
    let mut of_nt: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for (ji, j) in joints.iter().enumerate() {
        for &nt in j.fwd.iter().chain(&j.rev) {
            of_nt.insert(nt, ji);
        }
    }
    let mut poses: std::collections::BTreeMap<usize, Pose> = std::collections::BTreeMap::new();
    let mut crossed = false;
    for &(i, j) in run {
        let (ci, cj) = (copy_of(i), copy_of(j));
        if ci == cj {
            poses.entry(ci).or_insert(ident);
            continue;
        }
        let Some(&ji) = of_nt.get(&i) else { continue };
        crossed = true;
        let jt = &joints[ji];
        let (ca, cb) = (copy_of(jt.fwd[0]), copy_of(jt.rev[0]));
        if !poses.contains_key(&ca) && !poses.contains_key(&cb) {
            poses.insert(ca, ident);
        }
        let Ok(rows) = crate::model::duplex_join::sites(jt.fwd.len()) else { continue };
        let (ti, tj) = rows.split_at(jt.fwd.len());
        // Seat the unposed copy's half onto the duplex the posed copy's half carries.
        let seat = |from: &[usize], tf: &[Vec3], to: &[usize], tt: &[Vec3], pf: &Pose| {
            let local: Vec<Vec3> = from.iter().map(|&n| apply(pf, pos.row(n))).collect();
            let (r1, t1) = rigid_align(tf, &local);
            let target: Vec<Vec3> = tt.iter().map(|&v| add(mat_vec(&r1, v), t1)).collect();
            let mine: Vec<Vec3> = to.iter().map(|&n| pos.row(n)).collect();
            let (r2, t2) = rigid_align(&mine, &target);
            let off =
                (0..3).flat_map(|a| (0..3).map(move |b| (a, b))).fold(0.0_f64, |m, (a, b)| {
                    m.max((r2[a][b] - if a == b { 1.0 } else { 0.0 }).abs())
                });
            if off < 1e-9 && t2.iter().all(|x| x.abs() < 1e-9) {
                ident
            } else {
                (r2, t2)
            }
        };
        match (poses.get(&ca).copied(), poses.get(&cb).copied()) {
            (Some(pa), None) => {
                poses.insert(cb, seat(&jt.fwd, ti, &jt.rev, tj, &pa));
            }
            (None, Some(pb)) => {
                poses.insert(ca, seat(&jt.rev, tj, &jt.fwd, ti, &pb));
            }
            _ => {}
        }
    }
    if !crossed {
        return None;
    }
    let rows: Vec<Vec3> = (0..pos.len())
        .map(|n| match poses.get(&copy_of(n)) {
            Some(p) if *p != ident => apply(p, pos.row(n)),
            _ => pos.row(n),
        })
        .collect();
    Some(Positions::from_rows(&rows))
}

#[cfg(test)]
#[path = "../tests/model_stacking.rs"]
mod tests;
