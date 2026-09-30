//! Junctions between helical stacks: how they are found, classified (`coaxial` /
//! `crossover` / `linker`), and assigned a rest angle. `COAXIAL_K_THETA` is reporting only.
//!
//! A single design's coaxial angles must not be read as strain; pass
//! `reference_angles` from an undeformed sibling, or rest angles fall back to
//! the built angle (crossover/linker) or ideal 0/pi (coaxial).
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeMap;
use std::f64::consts::PI;

use crate::geom::{dist, dot, sub, Positions, Vec3};
use crate::linalg::{matmul, mean, normalized, rotation_axis, scale, transpose, Mat3};

/// A-form stacking prefers a straight continuation through a coaxial nick.
pub const COAXIAL_REST_ANGLE_RAD: f64 = PI;

/// Natural crossover angle, degrees — magnitude only, direction unresolved.
///
/// Re-exported from [`crate::units`] so the two stay one value.
pub const NATURAL_CROSSOVER_ANGLE_DEG: f64 = crate::units::NATURAL_CROSSOVER_ANGLE_DEG;

/// Crossover torsional stiffness from stacking free energy, pN*nm/rad^2.
///
/// Only used when `crossover_band` is off; the default path uses `CROSSOVER_K_BAND` instead.
pub const CROSSOVER_K_THETA_FROM_STACKING: f64 = 409.0;

/// Coaxial-junction angular stiffness, pN*nm/rad^2.
///
/// **REPORTING ONLY — does not enter the energy.** See the module docs.
pub const COAXIAL_K_THETA: f64 = 980.0;

/// Maximum end-to-end separation for two stacks to count as coaxially stacked, nm.
///
/// Roughly one base-pair rise; a crossover sits ~2.3 nm apart, by contrast.
pub const COAXIAL_END_SEP_NM: f64 = 0.60;

/// Terminal base-pair-midpoint separation of two coaxially stacked helices, nm.
///
/// Diagnostic only; passing this as `rest_nm` to `coaxial_stack_edges` is rejected.
pub const COAXIAL_MIDPOINT_SEP_NM: f64 = 0.427;

/// Stiffness of the coaxial end-to-end distance restraint, pN/nm.
///
/// Must not exceed the ~409 pN/nm GC/GC stacking upper bound.
pub const COAXIAL_K_SEP: f64 = 300.0;

/// Angular stiffness of a 1-nt unpaired linker, pN*nm/rad^2.
///
/// Small by design (ssRNA Lp ~ 2 nm): stops free hinging, not holding geometry.
pub const LINKER_K_THETA_1NT: f64 = 40.0;

/// Maximum sequence gap between two stacks' nucleotides for a junction to exist.
pub const MAX_SEQ_GAP: usize = 6;

/// Collinearity window for the coaxial test, degrees.
pub const COAXIAL_COLLINEAR_DEG: f64 = 35.0;

/// How a junction's rest angle is set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum JunctionKind {
    /// Two stacks continuing through a nick: ends nearly touching AND axes
    /// nearly collinear. The one class whose rest angle is **ideal**, not
    /// measured — a property of the chemistry, not of the input file.
    Coaxial,
    /// Sequence-adjacent but not coaxial: a crossover or a hairpin turn, whose
    /// angle is set by the motif, so there is no ideal 180 degrees to fall back on.
    Crossover,
    /// Joined through an unpaired linker; stiffness falls off with its length.
    Linker,
}

impl JunctionKind {
    /// The string form of this kind.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Coaxial => "coaxial",
            Self::Crossover => "crossover",
            Self::Linker => "linker",
        }
    }
}

/// One angular constraint between two helical stacks.
#[derive(Debug, Clone, PartialEq)]
pub struct Junction {
    /// Index of the first stack in `segments`.
    pub body_a: usize,
    /// Index of the second stack.
    pub body_b: usize,
    /// How the rest angle was set.
    pub kind: JunctionKind,
    /// Unit helix axis of stack A in the built frame.
    pub axis_a: Vec3,
    /// Unit helix axis of stack B.
    pub axis_b: Vec3,
    /// Preferred angle between the axes, radians.
    pub rest_angle: f64,
    /// Angular stiffness, pN*nm/rad^2. Reporting only — see the module docs.
    pub k_theta: f64,
    /// Unpaired nucleotides between the two stacks.
    pub n_linker: usize,
    /// The angle actually measured at the input geometry, radians.
    pub built_angle: f64,
    /// Sequence gap that produced the junction.
    pub seq_gap: usize,
    /// Closest approach between the two stacks' ends, nm.
    pub end_sep_nm: f64,
}

/// Base-pair midpoints of one stack.
#[must_use]
pub fn bp_midpoints(pos: &Positions, seg: &[(usize, usize)]) -> Vec<Vec3> {
    seg.iter()
        .map(|&(i, j)| {
            let (a, b) = (pos.row(i), pos.row(j));
            [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
        })
        .collect()
}

/// Orthonormal frame per base pair: `x` across the pair, `z` along the helix.
///
/// Rows are `[x, y, z]` with `y = z x x`; built from pair geometry, not a nucleotide.
#[must_use]
pub fn bp_frames(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<Mat3> {
    let mids = bp_midpoints(pos, pairs);
    let mut out = Vec::with_capacity(pairs.len());
    for (k, &(i, j)) in pairs.iter().enumerate() {
        // A zero-length pair vector yields a zero row rather than NaN.
        let x = normalized(sub(pos.row(j), pos.row(i)), 0.0).unwrap_or([0.0, 0.0, 0.0]);
        let step =
            if k + 1 < pairs.len() { sub(mids[k + 1], mids[k]) } else { sub(mids[k], mids[k - 1]) };
        let proj = dot(step, x);
        let mut z = sub(step, scale(x, proj));
        if crate::geom::norm(z) < 1e-12 {
            // Step parallel to the pair vector: fall back to x cross +z.
            z = crate::linalg::cross(x, [0.0, 0.0, 1.0]);
        }
        let z = normalized(z, 0.0).unwrap_or([0.0, 0.0, 1.0]);
        let y = crate::linalg::cross(z, x);
        out.push([x, y, z]);
    }
    out
}

/// Unit helical axis of a stack, fitted as a screw axis (frame-to-frame rotation). Weak on
/// inter-stack angles: use `reference_angles` rather than reading it as strain.
#[must_use]
pub fn stack_axis(pos: &Positions, pairs: &[(usize, usize)]) -> Vec3 {
    let mids = bp_midpoints(pos, pairs);
    let fallback = || {
        let d = sub(mids[mids.len() - 1], mids[0]);
        let n = crate::geom::norm(d).max(1e-12);
        scale(d, 1.0 / n)
    };
    if pairs.len() < 3 {
        return fallback();
    }
    let frames = bp_frames(pos, pairs);
    let mut axes: Vec<Vec3> = Vec::with_capacity(frames.len().saturating_sub(1));
    for k in 0..frames.len().saturating_sub(1) {
        let r = matmul(&transpose(&frames[k + 1]), &frames[k]);
        if let Some(ax) = rotation_axis(&r) {
            axes.push(ax);
        }
    }
    if axes.is_empty() {
        return fallback();
    }
    // Resolve the eigenvector sign ambiguity against the first estimate, then average.
    let first = axes[0];
    let mut acc = [0.0; 3];
    for a in &axes {
        // A zero dot product zeroes that row (sign 0), reproduced exactly rather than defaulting
        // to +1.
        let s = {
            let d = dot(*a, first);
            if d > 0.0 {
                1.0
            } else if d < 0.0 {
                -1.0
            } else {
                0.0
            }
        };
        acc[0] += s * a[0];
        acc[1] += s * a[1];
        acc[2] += s * a[2];
    }
    let inv = 1.0 / axes.len() as f64;
    let m = [acc[0] * inv, acc[1] * inv, acc[2] * inv];
    let n = crate::geom::norm(m).max(1e-12);
    let mut ax = scale(m, 1.0 / n);
    // Point along the stack's own 5'->3' progression.
    if dot(sub(mids[mids.len() - 1], mids[0]), ax) < 0.0 {
        ax = scale(ax, -1.0);
    }
    ax
}

/// Base-pair midpoints at the two ends of a stack.
#[must_use]
pub fn stack_end_points(pos: &Positions, pairs: &[(usize, usize)]) -> (Vec3, Vec3) {
    let (i0, j0) = pairs[0];
    let (i1, j1) = pairs[pairs.len() - 1];
    let mid = |a: Vec3, b: Vec3| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
    (mid(pos.row(i0), pos.row(j0)), mid(pos.row(i1), pos.row(j1)))
}

/// Angular stiffness of an `n_nt` unpaired linker, pN*nm/rad^2.
///
/// `n_nt == 0` returns [`COAXIAL_K_THETA`], not a linker value.
#[must_use]
pub fn linker_stiffness(n_nt: usize) -> f64 {
    if n_nt == 0 {
        COAXIAL_K_THETA
    } else {
        LINKER_K_THETA_1NT / n_nt as f64
    }
}

/// Enumerate junctions between helical stacks and assign each a rest angle.
///
/// `reference_angles` maps `(body_a, body_b)` to a measured rest angle; without one,
/// angles fall back to the built value. Joins stacks within `MAX_SEQ_GAP` in sequence.
///
/// With `strands`, a crossover or linker needs the two stacks joined along ONE strand: the
/// gap is measured only between nucleotides of the same strand, so two stacks that are merely
/// numbered next to each other across a strand break (one assembly copy's 3' end and the
/// next copy's 5' end, or two strands of a multi-strand design) are not joined. A coaxial
/// junction is a stacking contact, not a strand connection, and is kept across a nick as
/// before. `None` treats the design as one strand.
#[must_use]
pub fn find_junctions(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    coaxial_k: f64,
    reference_angles: Option<&BTreeMap<(usize, usize), f64>>,
    strands: Option<&crate::model::strands::Strands>,
) -> Vec<Junction> {
    let strands = strands.filter(|s| !s.is_single());
    let axes: Vec<Vec3> = segments.iter().map(|s| stack_axis(pos, s)).collect();
    let nts: Vec<Vec<usize>> = segments
        .iter()
        .map(|s| {
            let mut v: Vec<usize> = s.iter().flat_map(|&(a, b)| [a, b]).collect();
            v.sort_unstable();
            v.dedup();
            v
        })
        .collect();
    let ends: Vec<(Vec3, Vec3)> = segments.iter().map(|s| stack_end_points(pos, s)).collect();

    let collinear_tol = COAXIAL_COLLINEAR_DEG.to_radians();
    let mut out = Vec::new();
    for a in 0..segments.len() {
        for b in (a + 1)..segments.len() {
            // Minimum |i - j| over the two nucleotide sets. Both are sorted, so a
            // merge walk replaces an O(n*m) double comprehension.
            let mut gap = min_abs_difference(&nts[a], &nts[b]);
            if gap > MAX_SEQ_GAP {
                continue;
            }
            let mut n_link = gap.saturating_sub(1);
            let ang = dot(axes[a], axes[b]).clamp(-1.0, 1.0).acos();

            let end_sep = min_end_separation(ends[a], ends[b]);
            let collinear = (PI - ang).abs().min(ang) < collinear_tol;
            let is_coaxial = n_link == 0 && end_sep < COAXIAL_END_SEP_NM && collinear;
            if let (false, Some(s)) = (is_coaxial, strands) {
                gap = min_abs_difference_on(&nts[a], &nts[b], |x, y| s.same_strand(x, y));
                if gap > MAX_SEQ_GAP {
                    continue;
                }
                n_link = gap.saturating_sub(1);
            }

            let reference = reference_angles.and_then(|m| m.get(&(a, b)).copied());

            let (kind, k, rest) = if is_coaxial {
                // Reference angle preferred when available; it cancels axis-fit bias.
                let rest =
                    reference.unwrap_or(if ang > PI / 2.0 { COAXIAL_REST_ANGLE_RAD } else { 0.0 });
                (JunctionKind::Coaxial, coaxial_k, rest)
            } else if n_link == 0 {
                (JunctionKind::Crossover, coaxial_k, reference.unwrap_or(ang))
            } else {
                (JunctionKind::Linker, linker_stiffness(n_link), reference.unwrap_or(ang))
            };

            out.push(Junction {
                body_a: a,
                body_b: b,
                kind,
                axis_a: axes[a],
                axis_b: axes[b],
                rest_angle: rest,
                k_theta: k,
                n_linker: n_link,
                built_angle: ang,
                seq_gap: gap,
                end_sep_nm: end_sep,
            });
        }
    }
    out
}

/// Minimum `|x - y|` over two sorted, deduplicated index lists.
fn min_abs_difference(xs: &[usize], ys: &[usize]) -> usize {
    let (mut i, mut j, mut best) = (0usize, 0usize, usize::MAX);
    while i < xs.len() && j < ys.len() {
        let (x, y) = (xs[i], ys[j]);
        best = best.min(x.abs_diff(y));
        if best == 0 {
            return 0;
        }
        if x < y {
            i += 1;
        } else {
            j += 1;
        }
    }
    best
}

/// Minimum `|x - y|` over two sorted, deduplicated index lists, counting only pairs `same`
/// accepts; `usize::MAX` when it accepts none. Exact for a `same` that holds on contiguous
/// index ranges (strands): the closest accepted pair is adjacent in the merged order.
fn min_abs_difference_on(xs: &[usize], ys: &[usize], same: impl Fn(usize, usize) -> bool) -> usize {
    let (mut i, mut j, mut best) = (0usize, 0usize, usize::MAX);
    while i < xs.len() && j < ys.len() {
        let (x, y) = (xs[i], ys[j]);
        if same(x, y) {
            best = best.min(x.abs_diff(y));
        }
        if x < y {
            i += 1;
        } else {
            j += 1;
        }
    }
    best
}

/// Closest approach between the ends of two stacks, nm.
fn min_end_separation(a: (Vec3, Vec3), b: (Vec3, Vec3)) -> f64 {
    let mut best = f64::INFINITY;
    for x in [a.0, a.1] {
        for y in [b.0, b.1] {
            best = best.min(dist(x, y));
        }
    }
    best
}

/// What [`coaxial_stack_edges`] returns: the edges, their rest lengths (nm) and their stiffnesses.
pub type CoaxialStackEdges = (Vec<(usize, usize)>, Vec<f64>, Vec<f64>);

/// The stretch edges that hold coaxially stacked helix ends together.
///
/// Restrains the nearest nucleotide pair, not base-pair midpoints; rejects
/// `rest_nm == COAXIAL_MIDPOINT_SEP_NM`, which would pre-strain every junction.
pub fn coaxial_stack_edges(
    pos_built: &Positions,
    segments: &[Vec<(usize, usize)>],
    rest_nm: Option<f64>,
    k_sep: f64,
    junctions: &[Junction],
) -> crate::Result<CoaxialStackEdges> {
    if let Some(r) = rest_nm {
        if (r - COAXIAL_MIDPOINT_SEP_NM).abs() < 1e-9 {
            return Err(crate::Error::Inconsistent(format!(
                "rest_nm={r:.3} is COAXIAL_MIDPOINT_SEP_NM, the base-pair MIDPOINT \
                 separation. This restraint acts between backbone sites, which rest \
                 ~0.08 nm further apart. Leave rest_nm=None to read each junction's \
                 rest length from the built structure."
            )));
        }
    }
    let mut edges = Vec::new();
    let mut rest = Vec::new();
    for j in junctions {
        if j.kind != JunctionKind::Coaxial {
            continue;
        }
        let ends = |body: usize| -> [usize; 4] {
            let seg = &segments[body];
            let f = seg[0];
            let l = seg[seg.len() - 1];
            [f.0, f.1, l.0, l.1]
        };
        let (a_idx, b_idx) = (ends(j.body_a), ends(j.body_b));
        let mut best = f64::INFINITY;
        let mut pair = (0usize, 0usize);
        for &u in &a_idx {
            for &v in &b_idx {
                let d = dist(pos_built.row(v), pos_built.row(u));
                if d < best {
                    best = d;
                    pair = (u, v);
                }
            }
        }
        edges.push(pair);
        rest.push(rest_nm.unwrap_or(best));
    }
    let k = vec![k_sep; edges.len()];
    Ok((edges, rest, k))
}

/// Measure junction angles on an undeformed design, for use as `reference_angles`.
///
/// Requires identical segmentation (`segments` derived with the same `min_bp`)
/// across the series being compared.
#[must_use]
pub fn junction_reference(
    pos_reference: &Positions,
    segments: &[Vec<(usize, usize)>],
    coaxial_k: f64,
) -> BTreeMap<(usize, usize), f64> {
    find_junctions(pos_reference, segments, coaxial_k, None, None)
        .into_iter()
        .map(|j| ((j.body_a, j.body_b), j.built_angle))
        .collect()
}

/// Per-junction built vs preferred angle, degrees — for spotting the junctions a
/// design tool had to deform.
#[must_use]
pub fn junction_report(junctions: &[Junction]) -> Vec<JunctionReportRow> {
    junctions
        .iter()
        .map(|j| {
            let built = j.built_angle.to_degrees();
            let rest = j.rest_angle.to_degrees();
            // Deviation is vs this junction's own rest angle, not a hardcoded 180.
            let mut dev = (built - rest).abs();
            if j.kind == JunctionKind::Coaxial {
                dev = dev.min((180.0 - (built - rest).abs()).abs());
            }
            JunctionReportRow {
                body_a: j.body_a,
                body_b: j.body_b,
                kind: j.kind,
                n_linker: j.n_linker,
                built_deg: built,
                rest_deg: rest,
                deviation_deg: dev,
                k_theta: j.k_theta,
            }
        })
        .collect()
}

/// One row of [`junction_report`].
#[derive(Debug, Clone, PartialEq)]
pub struct JunctionReportRow {
    pub body_a: usize,
    pub body_b: usize,
    pub kind: JunctionKind,
    /// Unpaired linker length.
    pub n_linker: usize,
    /// Measured angle, degrees.
    pub built_deg: f64,
    /// Preferred angle, degrees.
    pub rest_deg: f64,
    /// Deviation, degrees.
    pub deviation_deg: f64,
    /// Angular stiffness (reporting only).
    pub k_theta: f64,
}

/// Disjoint-set forest over stack indices.
///
/// Path-halving union-find local to this module; callers only need `union`/`find`.
#[derive(Debug, Clone)]
pub struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    /// `n` singleton sets.
    #[must_use]
    pub fn new(n: usize) -> Self {
        Self { parent: (0..n).collect() }
    }

    /// Representative of `x`'s set, with path halving.
    pub fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    /// Merge the sets of `a` and `b`. `b`'s root wins; the direction is not
    /// observable through `find`.
    pub fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[ra] = rb;
        }
    }
}

/// Group helical stacks into rigid domains by mechanical connectivity: crossover
/// and backbone edges, plus coaxial junctions when `include_coaxial` is set.
#[must_use]
pub fn domain_groups(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    edges: &[(usize, usize)],
    edge_class: &[crate::io::elastic_build::EdgeClass],
    include_coaxial: bool,
) -> Vec<Vec<usize>> {
    use crate::io::elastic_build::EdgeClass;
    let ns = segments.len();
    let mut stack_of: BTreeMap<usize, usize> = BTreeMap::new();
    for (k, s) in segments.iter().enumerate() {
        for &(i, j) in s {
            stack_of.insert(i, k);
            stack_of.insert(j, k);
        }
    }
    let mut uf = UnionFind::new(ns);
    let link = |a: usize, b: usize, uf: &mut UnionFind| {
        if let (Some(&sa), Some(&sb)) = (stack_of.get(&a), stack_of.get(&b)) {
            if sa != sb {
                uf.union(sa, sb);
            }
        }
    };
    let n_cls = edges.len().min(edge_class.len());
    for k in 0..n_cls {
        let (a, b) = edges[k];
        if matches!(edge_class[k], EdgeClass::Crossov | EdgeClass::Backbone) {
            link(a, b, &mut uf);
        }
    }
    if include_coaxial {
        // Coaxial only, which strand breaks do not change.
        for j in find_junctions(pos, segments, COAXIAL_K_THETA, None, None) {
            if j.kind == JunctionKind::Coaxial {
                uf.union(j.body_a, j.body_b);
            }
        }
    }
    // Groups are ordered by first-appearance of their root over ascending node
    // index.
    let mut order: Vec<usize> = Vec::new();
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for k in 0..ns {
        let r = uf.find(k);
        if !groups.contains_key(&r) {
            order.push(r);
        }
        groups.entry(r).or_default().push(k);
    }
    order.into_iter().map(|r| groups[&r].clone()).collect()
}

/// Mean of a slice of midpoints.
#[must_use]
pub fn centroid(rows: &[Vec3]) -> Vec3 {
    mean(rows)
}

#[cfg(test)]
#[path = "../tests/solve_junction.rs"]
mod tests;
