//! Struts that keep a helical stack behaving like a helix, plus the geometric
//! observables used to tell whether it still is.
//!
//! A base pair modelled as one distance edge has zero torsional and zero bending
//! rigidity: a lone rung fixes backbone distance but leaves the pair free to
//! shear. The cross-diagonals per base-pair step supply duplex twist
//! resistance; [`seam_braces`] adds them for pairs `build_elastic` leaves
//! without them.
//!
//! [`K_AXIAL`] is set at the base-pair scale and must exceed the backbone
//! stiffness (2.6e3) so a stack bends rather than telescopes.
//!
//! Only [`seam_braces`] / [`add_seam_braces`] and the observables reach the
//! solved model; [`axial_struts`], [`radial_struts`] and [`coaxial_struts`]
//! belong to `stack_constraints`, used by the viewer and the staged route.

use std::collections::BTreeSet;

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::scale;
use crate::solve::junction::{bp_midpoints, stack_axis};

/// A-form rise per base pair, nm.
pub const AFORM_RISE_NM: f64 = 0.281;

/// Stiffness for axial struts, pN/nm.
///
/// Set at the base-pair scale, above the backbone's 2.6e3, so a stack bends
/// rather than telescopes.
pub const K_AXIAL: f64 = 3.0e5;

/// Stiffness for coaxial-continuation struts, pN/nm.
///
/// One order below [`K_AXIAL`]: a junction is the legitimate place for the
/// structure to flex, so it should not be as rigid as a stack's interior.
pub const K_COAXIAL: f64 = 3.0e4;

/// Default midpoint-separation cut for a seam brace, nm.
///
/// This is the separation between rung *midpoints* of pairs on either side
/// of a seam, not the A-form rise; reading it as a rise is a mistake.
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
/// oxDNA coordinates are backbone sites, so base-pair midpoints spiral about
/// the axis and raw spacing between them is not the rise. Rise is the axial
/// component: midpoints are projected onto the frame-derived axis and
/// differenced along it.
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
/// Collapse toward zero is the distortion mode [`radial_struts`] exists to
/// prevent; no strand-local edge can detect this collapse since strand-local
/// distances stay put while it happens.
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
/// The axis-free companion to [`orbit_radius`], preferred for short stacks:
/// fitting an axis to few base pairs carries significant bias.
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
            (dot(u, v) / (norm(u) * norm(v)))
                .clamp(-1.0, 1.0)
                .acos()
                .to_degrees()
        })
        .collect()
}

/// End-versus-interior rise excess for one stack, nm.
///
/// Positive means the terminal steps are stretched relative to the
/// interior, which is the fraying signature. `0.0` for stacks too short to
/// have an interior.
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
    let med = if n % 2 == 1 {
        interior[n / 2]
    } else {
        0.5 * (interior[n / 2 - 1] + interior[n / 2])
    };
    0.5 * (d[0] + d[d.len() - 1]) - med
}

/// Struts that hold stack rise constant while leaving bending free.
///
/// For each stack and each base pair `k`, connects both nucleotides of pair
/// `k` to their counterparts `span` steps along.
///
/// Rest lengths come from `pos`, so pass an unstrained configuration.
///
/// # Errors
///
/// `span < 2`: a one-step chord shortens when the stack bends, so it would
/// resist bending as well as stretch, and the two modes could not be priced
/// separately.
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

/// Cross-strand struts that hold the base pair's radial standoff from the axis.
///
/// For pair `(i, j)` and pair `(p, q)` `span` steps along, connects `i -> q`
/// and `j -> p`. Unlike the same-strand chords in [`axial_struts`], these
/// cross the duplex diagonally over two steps, so their length depends on
/// how far the base pairs sit from the helix axis.
///
/// The edge set is deduplicated and sorted, unlike `axial_struts`; edge order
/// determines summation order in the energy.
///
/// # Errors
///
/// `span < 1`.
pub fn radial_struts(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    k: f64,
    min_bp: usize,
    span: usize,
) -> Result<Struts> {
    if span < 1 {
        return Err(Error::Inconsistent(format!(
            "span must be >= 1, got {span}"
        )));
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
/// Links the last `n_bp` base pairs of one stack to the first `n_bp` of its
/// coaxial partner, so the terminal step is braced the way an interior step
/// is. Only `coaxial` junctions are treated; crossovers are genuine hinges
/// and are left alone.
///
/// Three edges per paired step (`a0-b0`, `a1-b1`, `a0-b1`), not two: the
/// third is the cross-diagonal, without which the paired step is a
/// rung-and-rails ladder with no shear resistance. The set is deduplicated
/// and sorted so edge order (and summation order) is deterministic.
///
/// The facing ends are chosen by comparing all four end-to-end midpoint
/// distances and taking the nearest, then walking `n_bp` steps inward from
/// each.
///
/// `pos` must be an unstrained reference configuration; rest lengths taken
/// from a strained export would bake the defect in.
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
        let ta = if which == 0 || which == 2 {
            sa[sa.len() - 1]
        } else {
            sa[0]
        };
        let tb = if which == 0 || which == 3 {
            sb[0]
        } else {
            sb[sb.len() - 1]
        };
        let ia = sa.iter().position(|&x| x == ta).unwrap_or(0);
        let ib = sb.iter().position(|&x| x == tb).unwrap_or(0);
        for u in 0..n_bp {
            // Walk inward from whichever end was chosen.
            let pa = if ia + 1 >= sa.len() {
                sa[ia.saturating_sub(u)]
            } else {
                sa[(ia + u).min(sa.len() - 1)]
            };
            let pb = if ib == 0 {
                sb[(ib + u).min(sb.len() - 1)]
            } else {
                sb[ib.saturating_sub(u)]
            };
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
        let s: BTreeSet<(usize, usize)> = edges
            .into_iter()
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect();
        s.into_iter().collect()
    } else {
        edges
    };
    let rest = edges
        .iter()
        .map(|&(a, b)| norm(sub(pos.row(a), pos.row(b))))
        .collect();
    let n = edges.len();
    Struts {
        edges,
        rest,
        k: vec![k; n],
    }
}

/// Cross-braces for base pairs that stack geometrically but not in register.
///
/// `build_elastic` places a base pair's two cross-diagonals only when the
/// next step continues in antiparallel register. At a seam the helix hands
/// off to a different partner strand, so that test fails and the pair gets a
/// rung with no torsional or bending rigidity at all.
///
/// Candidates are identified geometrically: a pair within `max_rise_nm` of a
/// neighbouring base pair, with rung vectors within `max_angle_deg`, where
/// that neighbour is already braced.
///
/// Pairs of an unformed kissing loop must be passed in `exclude_pairs`, or
/// they get braced rigid at the as-built splayed distance.
///
/// Returns the extra edges bracing each such pair to its stacking neighbour
/// into a rigid tetrahedron: the two rungs plus four connecting edges fully
/// determine four points. Edges already present are not filtered here (the
/// builder dedupes), and rest lengths come from `pos`, so pass BUILT
/// coordinates.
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
    let in_seg: BTreeSet<(usize, usize)> = segments
        .iter()
        .flatten()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect();
    let excl: BTreeSet<(usize, usize)> = exclude_pairs
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect();

    let mid: Vec<Vec3> = pl
        .iter()
        .map(|&(i, j)| scale(crate::linalg::add(pos.row(i), pos.row(j)), 0.5))
        .collect();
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

/// Seam braces appended to an existing edge set.
///
/// Returns the new edges plus their rest lengths and stiffness; the caller
/// applies the mutation.
///
/// `k_brace = None` uses the maximum existing edge stiffness, so a seam pair
/// is not softer than its neighbours.
///
/// Edges already in `existing_edges` are dropped, so calling twice adds
/// nothing, but callers must still guard against re-invocation since this is
/// idempotent by construction, not by design.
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
    let e = seam_braces(
        pos_built,
        pairs,
        segments,
        max_rise_nm,
        max_angle_deg,
        exclude_pairs,
    );
    if e.is_empty() {
        return Struts::default();
    }
    let have: BTreeSet<(usize, usize)> = existing_edges
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect();
    let e: Vec<(usize, usize)> = e.into_iter().filter(|x| !have.contains(x)).collect();
    if e.is_empty() {
        return Struts::default();
    }
    let k = k_brace.unwrap_or_else(|| existing_k.iter().copied().fold(f64::NEG_INFINITY, f64::max));
    finish_struts(pos_built, e, k, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An ideal A-form duplex in backbone-site coordinates: the midpoints
    /// spiral, so raw spacing over-reads the rise.
    fn duplex(n_bp: usize) -> (Positions, Vec<(usize, usize)>) {
        let (r_bb, rise, delta, tw) = (0.7553_f64, AFORM_RISE_NM, 81.39_f64, 32.73_f64);
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..n_bp {
            let om = tw.to_radians() * k as f64;
            rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
        }
        for k in 0..n_bp {
            let om = tw.to_radians() * k as f64 + delta.to_radians();
            rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
        }
        (
            Positions::from_rows(&rows),
            (0..n_bp).map(|k| (k, n_bp + k)).collect(),
        )
    }

    #[test]
    fn rise_is_the_axial_component_not_the_raw_midpoint_spacing() {
        // The documented 50% trap: midpoints spiral, so their raw spacing reads
        // ~0.427 nm where the rise is 0.281.
        let (pos, seg) = duplex(11);
        let rise = stack_rise(&pos, &seg);
        assert_eq!(rise.len(), 10);
        // PARITY VALUES, not ideal ones. Python gives
        // [0.290594, 0.276581, 0.263700, 0.256041, 0.256038, 0.263690, 0.276568,
        //  0.290582, 0.301283, 0.305272], mean 0.27803490188353486.
        //
        // The per-step spread (0.256 to 0.305 against a true 0.281) is NOT noise:
        // `stack_axis` lands 4.47 deg off this fixture's true +z axis — its
        // documented bias, the reason for domain rule 7 — and projecting a spiral
        // onto a tilted axis gives a periodically varying step. The MEAN is close to
        // 0.281 * cos(4.47 deg) = 0.2801, so the observable is doing what it claims;
        // it is the axis that is imperfect, and reproducing that is the requirement.
        let mean = rise.iter().sum::<f64>() / rise.len() as f64;
        assert!(
            (mean - 0.278_034_901_883_534_86).abs() < 1e-12,
            "mean rise {mean} vs Python's 0.27803490188353486"
        );
        for r in &rise {
            assert!(
                (0.25..0.31).contains(r),
                "axial rise {r} should be in Python's 0.256-0.305 band"
            );
        }
        // Still much closer to the A-form rise than the raw spacing is.
        assert!((mean - AFORM_RISE_NM).abs() < 0.01);
        // And the raw spacing over-reads by roughly 50%.
        let m = bp_midpoints(&pos, &seg);
        let raw: f64 =
            m.windows(2).map(|w| norm(sub(w[1], w[0]))).sum::<f64>() / (m.len() - 1) as f64;
        assert!(
            raw > 1.4 * AFORM_RISE_NM,
            "raw midpoint spacing {raw} should over-read the rise"
        );
    }

    #[test]
    fn the_orbit_radius_is_the_mode_no_strand_local_edge_can_see() {
        let (pos, seg) = duplex(11);
        let r0 = orbit_radius(&pos, &seg);
        for r in &r0 {
            assert!(
                (0.35..0.75).contains(r),
                "A-form orbit radius {r} should be sub-nm"
            );
        }
        // Collapse the midpoints toward the axis without changing any rung length:
        // move both nucleotides of each pair inward together.
        let mut collapsed = pos.clone();
        for &(i, j) in &seg {
            let mi = scale(crate::linalg::add(pos.row(i), pos.row(j)), 0.5);
            for x in [i, j] {
                let p = pos.row(x);
                // Shift the pair so its midpoint is 70% closer to the axis.
                collapsed.set_row(x, [p[0] - 0.7 * mi[0], p[1] - 0.7 * mi[1], p[2]]);
            }
            // The rung is unchanged: both ends moved by the same vector.
            let d0 = norm(sub(pos.row(i), pos.row(j)));
            let d1 = norm(sub(collapsed.row(i), collapsed.row(j)));
            assert!((d0 - d1).abs() < 1e-12, "rung length must be preserved");
        }
        let r1 = orbit_radius(&collapsed, &seg);
        let (m0, m1) = (
            r0.iter().sum::<f64>() / r0.len() as f64,
            r1.iter().sum::<f64>() / r1.len() as f64,
        );
        assert!(
            m1 < 0.6 * m0,
            "the orbit must collapse ({m0} -> {m1}) with every rung intact"
        );
    }

    #[test]
    fn the_turning_angle_needs_no_axis_and_reads_the_a_form_value() {
        // The axis-free companion, preferred on short stacks where an axis fit
        // carries up to 12 deg of bias.
        let (pos, seg) = duplex(11);
        let t = turning_angle(&pos, &seg);
        assert_eq!(t.len(), 9);
        for a in &t {
            assert!(
                (20.0..30.0).contains(a),
                "A-form turning angle {a} should be ~24.6 deg"
            );
        }
        // It works on a 3-bp stack, where `stack_axis` would be unusable.
        let (short_pos, short_seg) = duplex(3);
        assert_eq!(turning_angle(&short_pos, &short_seg).len(), 1);
    }

    #[test]
    fn fraying_is_zero_on_a_uniform_stack_and_positive_when_the_ends_stretch() {
        let (pos, seg) = duplex(11);
        // Not ~0 on this fixture: axis tilt makes the projected step vary
        // periodically along the stack, so the terminal steps read higher than the
        // interior median and `fraying` reports a small positive value on a stack
        // that is not frayed at all. Read fraying as a relative measure across
        // designs rather than an absolute threshold.
        let f0 = fraying(&pos, &seg);
        assert!(
            (f0 - 0.027_799_511_081_757_32).abs() < 1e-15,
            "{f0} vs Python's 0.027799511081757322"
        );
        // Stretch both terminal steps along the axis.
        let mut frayed = pos.clone();
        for &(i, j) in [seg[0], seg[seg.len() - 1]].iter() {
            for x in [i, j] {
                let p = frayed.row(x);
                let dz = if p[2] < 1.0 { -0.15 } else { 0.15 };
                frayed.set_row(x, [p[0], p[1], p[2] + dz]);
            }
        }
        // Stretching the ends must move it clearly above the instrumental floor.
        let f1 = fraying(&frayed, &seg);
        assert!(
            f1 > f0 + 0.05,
            "stretched ends {f1} must exceed the unstrained {f0} by a real margin"
        );
        // Too short for an interior: 0.0, not an error.
        let (sp, ss) = duplex(3);
        assert_eq!(fraying(&sp, &ss), 0.0);
    }

    #[test]
    fn axial_struts_refuse_a_bend_sensitive_span() {
        let (pos, seg) = duplex(11);
        let segs = vec![seg];
        assert!(
            axial_struts(&pos, &segs, K_AXIAL, 4, 1).is_err(),
            "span 1 is bend-sensitive"
        );
        assert!(axial_struts(&pos, &segs, K_AXIAL, 4, 0).is_err());
        let s = axial_struts(&pos, &segs, K_AXIAL, 4, 2).expect("span 2");
        // 11 bp, span 2 gives 9 step pairs x 2 strands.
        assert_eq!(s.edges.len(), 18);
        assert!(s.k.iter().all(|&k| k == K_AXIAL));
        // Same-strand chords, by construction.
        for &(a, b) in &s.edges {
            assert_eq!(a < 11, b < 11, "edge ({a}, {b}) must stay on one strand");
        }
        // Bend-insensitive relative to a span-1 chord: bending the stack changes a
        // 2-step chord less, in relative terms, than a 1-step one.
        assert!(radial_struts(&pos, &segs, K_AXIAL, 4, 0).is_err());
        let r = radial_struts(&pos, &segs, K_AXIAL, 4, 2).expect("span 2");
        // Cross-strand and deduped+sorted, unlike the axial set.
        let mut sorted = r.edges.clone();
        sorted.sort_unstable();
        assert_eq!(r.edges, sorted, "radial edges are sorted in Python");
        for &(a, b) in &r.edges {
            assert_ne!(a < 11, b < 11, "edge ({a}, {b}) must cross the duplex");
        }
    }

    #[test]
    fn a_seam_pair_gets_a_rigid_tetrahedron_and_an_excluded_one_gets_nothing() {
        // A pair not in any segment sitting 0.43 nm from a braced neighbour with
        // near-parallel rungs.
        let (pos, seg) = duplex(11);
        let mut rows: Vec<Vec3> = pos.rows().collect();
        // The orphan pair, offset 0.43 nm along +z from pair 5's midpoint, with a
        // rung vector parallel to pair 5's.
        let (i5, j5) = seg[5];
        let (p5, q5) = (pos.row(i5), pos.row(j5));
        let orphan_i = rows.len();
        rows.push([p5[0], p5[1], p5[2] + 0.43]);
        rows.push([q5[0], q5[1], q5[2] + 0.43]);
        let pos2 = Positions::from_rows(&rows);
        let orphan = (orphan_i, orphan_i + 1);
        let mut pairs = seg.clone();
        pairs.push(orphan);
        let segs = vec![seg.clone()];

        let e = seam_braces(
            &pos2,
            &pairs,
            &segs,
            SEAM_MAX_RISE_NM,
            SEAM_MAX_ANGLE_DEG,
            &[],
        );
        assert_eq!(e.len(), 4, "four connecting edges complete the tetrahedron");
        // Every edge touches the orphan, and together with the two rungs they fix
        // all four points.
        for &(a, b) in &e {
            assert!(
                a == orphan.0 || a == orphan.1 || b == orphan.0 || b == orphan.1,
                "edge ({a}, {b}) should brace the orphan"
            );
        }

        // Excluded (an unformed KL's pair): nothing is braced, or it would be
        // cemented rigid at the as-built splayed distance.
        let excluded = seam_braces(
            &pos2,
            &pairs,
            &segs,
            SEAM_MAX_RISE_NM,
            SEAM_MAX_ANGLE_DEG,
            &[orphan],
        );
        assert!(
            excluded.is_empty(),
            "an unformed KL pair must not be braced"
        );
    }

    #[test]
    fn a_pair_too_far_or_too_skew_is_not_braced() {
        let (pos, seg) = duplex(11);
        let (i5, j5) = seg[5];
        let (p5, q5) = (pos.row(i5), pos.row(j5));
        for (dz, rotate, why) in [
            (0.60_f64, false, "beyond the 0.45 nm midpoint cut"),
            (0.43, true, "rung vectors 90 deg apart"),
        ] {
            let mut rows: Vec<Vec3> = pos.rows().collect();
            let oi = rows.len();
            if rotate {
                // Same midpoint separation, rung rotated 90 deg in the xy plane.
                let mid = scale(crate::linalg::add(p5, q5), 0.5);
                let half = 0.5 * norm(sub(q5, p5));
                rows.push([mid[0], mid[1] - half, mid[2] + dz]);
                rows.push([mid[0], mid[1] + half, mid[2] + dz]);
            } else {
                rows.push([p5[0], p5[1], p5[2] + dz]);
                rows.push([q5[0], q5[1], q5[2] + dz]);
            }
            let pos2 = Positions::from_rows(&rows);
            let mut pairs = seg.clone();
            pairs.push((oi, oi + 1));
            let e = seam_braces(
                &pos2,
                &pairs,
                std::slice::from_ref(&seg),
                SEAM_MAX_RISE_NM,
                SEAM_MAX_ANGLE_DEG,
                &[],
            );
            assert!(e.is_empty(), "should be rejected: {why}");
        }
    }

    #[test]
    fn add_seam_braces_takes_the_max_existing_stiffness_and_drops_duplicates() {
        let (pos, seg) = duplex(11);
        let (i5, j5) = seg[5];
        let (p5, q5) = (pos.row(i5), pos.row(j5));
        let mut rows: Vec<Vec3> = pos.rows().collect();
        let oi = rows.len();
        rows.push([p5[0], p5[1], p5[2] + 0.43]);
        rows.push([q5[0], q5[1], q5[2] + 0.43]);
        let pos2 = Positions::from_rows(&rows);
        let mut pairs = seg.clone();
        pairs.push((oi, oi + 1));
        let segs = vec![seg.clone()];

        // No explicit stiffness: takes the max of the existing edges, since a seam
        // pair is as much a base pair as any other.
        let existing_k = vec![2.6e3, 3.0e5, 1.0e4];
        let s = add_seam_braces(
            &pos2,
            &pairs,
            &segs,
            &[],
            &existing_k,
            None,
            SEAM_MAX_RISE_NM,
            SEAM_MAX_ANGLE_DEG,
            &[],
        );
        assert_eq!(s.edges.len(), 4);
        assert!(s.k.iter().all(|&k| k == 3.0e5), "{:?}", s.k);
        assert!(s.rest.iter().all(|&r| r > 0.0));

        // Already present: nothing added, so a second call is a no-op.
        let again = add_seam_braces(
            &pos2,
            &pairs,
            &segs,
            &s.edges,
            &existing_k,
            None,
            SEAM_MAX_RISE_NM,
            SEAM_MAX_ANGLE_DEG,
            &[],
        );
        assert!(again.edges.is_empty(), "adding twice must add nothing");
    }
}
