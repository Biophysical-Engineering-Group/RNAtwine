//! Struts that keep a helical stack behaving like a helix, plus the
//! geometric observables used to tell whether it still is.
//!
//! [`K_AXIAL`] must exceed the backbone stiffness (2.6e3) so a stack bends
//! rather than telescopes.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeSet;

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::scale;
use crate::solve::junction::{bp_midpoints, stack_axis};

/// A-form rise per base pair, nm.
pub const AFORM_RISE_NM: f64 = 0.281;

/// Stiffness for axial struts, pN/nm.
///
/// Set above the backbone's 2.6e3 so a stack bends rather than telescopes.
pub const K_AXIAL: f64 = 3.0e5;

/// Stiffness for coaxial-continuation struts, pN/nm.
///
/// One order below [`K_AXIAL`] so junctions flex more than stack interiors.
pub const K_COAXIAL: f64 = 3.0e4;

/// Default midpoint-separation cut for a seam brace, nm.
///
/// This is separation between rung midpoints, not the A-form rise.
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

/// Per-step rise along the helix axis, nm.
///
/// Midpoints are projected onto the frame-derived axis, not raw spacing.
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

/// Distance of each base-pair midpoint from the stack's helix axis, nm.
///
/// Guards against radial collapse that no strand-local edge can detect.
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

/// Turning angle at consecutive base-pair-midpoint triples, degrees.
///
/// Preferred over [`orbit_radius`] for short stacks; axis fitting is biased.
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

/// End-versus-interior rise excess for one stack, nm.
///
/// Positive means terminal steps are stretched (fraying); `0.0` if no interior exists.
#[must_use]
pub fn fraying(pos: &Positions, seg: &[(usize, usize)]) -> f64 {
    let d = stack_rise(pos, seg);
    if d.len() < 3 {
        return 0.0;
    }
    let mut interior: Vec<f64> = d[1..d.len() - 1].to_vec();
    interior.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    // numpy median: mean of the two central values on an even count.
    let n = interior.len();
    let med =
        if n % 2 == 1 { interior[n / 2] } else { 0.5 * (interior[n / 2 - 1] + interior[n / 2]) };
    0.5 * (d[0] + d[d.len() - 1]) - med
}

/// Struts that hold stack rise constant while leaving bending free.
///
/// `span < 2` errors: a one-step chord would resist bending as well as stretch.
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

/// Cross-strand struts that hold a base pair's radial standoff from the axis.
///
/// `span < 1` errors; edges are deduplicated and sorted (order affects summation).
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

/// Continuation struts across coaxial junctions, to stop end fraying.
///
/// Only `coaxial` junctions are treated, not crossovers; `pos` must be an
/// unstrained reference configuration.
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

/// Cross-braces for base pairs that stack geometrically but not in register.
///
/// Pairs of an unformed kissing loop must be passed in `exclude_pairs`, or
/// they get braced rigid at the as-built splayed distance.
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

/// Seam braces appended to an existing edge set; caller applies the mutation.
///
/// `k_brace = None` uses the max existing edge stiffness; existing edges are
/// dropped so repeat calls add nothing, but re-invocation still needs guarding.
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

#[cfg(test)]
#[path = "../tests/model_stacking.rs"]
mod tests;
