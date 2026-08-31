//! Ported from Python `solve/junction.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! Junctions between helical stacks: how they are found, how they are classified
//! (`coaxial` / `crossover` / `linker`), and where each rest angle comes from.
//! Three other terms in this track are built on top of [`find_junctions`] —
//! [`crate::solve::curl`], [`crate::solve::propeller`] and
//! [`crate::solve::crossover`] all enumerate their records over its `crossover`
//! junctions — so a divergence here propagates to all three.
//!
//! # `COAXIAL_K_THETA` is reporting only
//!
//! The Python source is emphatic and it is easy to miss: `COAXIAL_K_THETA`
//! (980.0) does **not** enter the energy. `ElasticModel::energy_gradient` never
//! reads a junction's `k_theta`; the only thing a coaxial junction contributes to
//! the solved model is the *stretch* edge that [`coaxial_stack_edges`] emits at
//! [`COAXIAL_K_SEP`] (300.0). The angular stiffness is carried on the
//! [`Junction`] record for `junction_report`'s benefit and for terms that choose
//! to read it.
//!
//! # Domain rule 7, and why it is not enforced here
//!
//! `stack_axis`'s own bias reaches 12 degrees on a 7-bp stack while real junction
//! deviations across a design series are 0.7-4.1 degrees, so a single design's
//! coaxial angles must not be read as strain. The intended path is
//! [`junction_reference`] on an undeformed sibling, passed back in as
//! `reference_angles`. **The adopted path does not do this**: `find_junctions` is
//! called with `reference_angles = None` at all four call sites in
//! `pipeline.py`, so crossover and linker rest angles fall back to the built
//! angle and coaxial ones to the ideal 0 or pi. That is what the references were
//! produced with, so it is what this port reproduces; the referenced path is
//! implemented and tested because the rule is real, not because the adopted path
//! exercises it.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use crate::geom::{dist, dot, sub, Positions, Vec3};
use crate::linalg::{matmul, mean, normalized, rotation_axis, scale, transpose, Mat3};

/// A-form stacking prefers a straight continuation through a coaxial nick.
///
/// Python: `COAXIAL_REST_ANGLE_RAD`.
pub const COAXIAL_REST_ANGLE_RAD: f64 = PI;

/// Natural crossover angle, degrees — magnitude only, direction unresolved.
///
/// Measured from a full-atom hairpin-ribozyme junction (domains meet at
/// 24.0-24.3 deg, stems collinear to 0.05-0.27 deg); an independent 1M5O estimate
/// gives 23.0. Python: `NATURAL_CROSSOVER_ANGLE_DEG`. Re-exported from
/// [`crate::units`] so the two stay one value.
pub const NATURAL_CROSSOVER_ANGLE_DEG: f64 = crate::units::NATURAL_CROSSOVER_ANGLE_DEG;

/// Crossover torsional stiffness from stacking free energy, pN*nm/rad^2.
///
/// `2 * 3.4 * 6.9477 / 0.34^2 = 409`. Python:
/// `CROSSOVER_K_THETA_FROM_STACKING`. Used by
/// [`crate::solve::crossover::CrossoverAngle`] only when `crossover_band` is off;
/// the adopted path has the band on, so it takes `CROSSOVER_K_BAND` instead.
pub const CROSSOVER_K_THETA_FROM_STACKING: f64 = 409.0;

/// Coaxial-junction angular stiffness, pN*nm/rad^2.
///
/// **REPORTING ONLY — does not enter the energy.** See the module docs. Python:
/// `COAXIAL_K_THETA`, whose comment says the same thing at more length.
pub const COAXIAL_K_THETA: f64 = 980.0;

/// Maximum end-to-end separation for two stacks to count as coaxially stacked, nm.
///
/// One base-pair rise is 0.281 nm and a genuine coaxial stack has its terminal
/// base pairs stacked directly, so the midpoint separation is about one rise; a
/// crossover between adjacent helices puts them ~2.3 nm apart (one helix
/// diameter). Python: `COAXIAL_END_SEP_NM`.
pub const COAXIAL_END_SEP_NM: f64 = 0.60;

/// Terminal base-pair-MIDPOINT separation of two coaxially stacked helices, nm.
///
/// Measured identically at 0.427 nm in the as-built geometry of every design
/// examined — a designed distance, not a fitted one.
///
/// **This is a diagnostic, not the rest length of any restraint.**
/// [`coaxial_stack_edges`] restrains the closest *nucleotide* pair, which sits
/// further apart (0.509 nm on the designs measured) because a backbone site is
/// offset from the base-pair midpoint. Passing this value as `rest_nm` would
/// pre-strain every coaxial junction by ~0.08 nm, which is why
/// [`coaxial_stack_edges`] rejects exactly that argument. Python:
/// `COAXIAL_MIDPOINT_SEP_NM`.
pub const COAXIAL_MIDPOINT_SEP_NM: f64 = 0.427;

/// Stiffness of the coaxial end-to-end distance restraint, pN/nm.
///
/// Sits between the kissing loop and the backbone (2.6e3); 300 pN/nm gives
/// 2.50 kcal/mol at one A-form rise, between an average and the strongest stack,
/// and must not exceed the ~409 pN/nm GC/GC upper bound. Python: `COAXIAL_K_SEP`.
pub const COAXIAL_K_SEP: f64 = 300.0;

/// Angular stiffness of a 1-nt unpaired linker, pN*nm/rad^2.
///
/// One nucleotide of ssRNA is already floppy (Lp ~ 2 nm), so these numbers are
/// small: they exist to stop free hinging, not to hold geometry. Python:
/// `LINKER_K_THETA_1NT`.
pub const LINKER_K_THETA_1NT: f64 = 40.0;

/// Maximum sequence gap between two stacks' nucleotides for a junction to exist.
///
/// Python: the bare `if gap > 6: continue` in `find_junctions`.
pub const MAX_SEQ_GAP: usize = 6;

/// Collinearity window for the coaxial test, degrees.
///
/// Python: the `np.radians(35.0)` literal in `find_junctions`.
pub const COAXIAL_COLLINEAR_DEG: f64 = 35.0;

/// How a junction's rest angle is set.
///
/// Python carries this as a `str` on `Junction.kind`; an enum removes the class of
/// bug where a comparison against a misspelled literal silently never matches.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum JunctionKind {
    /// Two stacks continuing through a nick: ends nearly touching AND axes
    /// nearly collinear. The one class whose rest angle is **ideal**, not
    /// measured — A-form stacking prefers collinear, and that is a property of
    /// the chemistry rather than of the input file.
    Coaxial,
    /// Sequence-adjacent but not coaxial: a crossover or a hairpin turn, whose
    /// angle is set by the motif, so there is no ideal 180 degrees to fall back
    /// on.
    Crossover,
    /// Joined through an unpaired linker; stiffness falls off with its length.
    Linker,
}

impl JunctionKind {
    /// The Python string, for reference comparison.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Coaxial => "coaxial",
            Self::Crossover => "crossover",
            Self::Linker => "linker",
        }
    }
}

/// One angular constraint between two helical stacks. Python: `Junction`.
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
    /// The angle actually measured at the input geometry, radians. Python:
    /// `meta["built_angle"]`.
    pub built_angle: f64,
    /// Sequence gap that produced the junction. Python: `meta["seq_gap"]`.
    pub seq_gap: usize,
    /// Closest approach between the two stacks' ends, nm. Python:
    /// `meta["end_sep_nm"]`.
    pub end_sep_nm: f64,
}

/// Base-pair midpoints of one stack.
#[must_use]
pub fn bp_midpoints(pos: &Positions, seg: &[(usize, usize)]) -> Vec<Vec3> {
    seg.iter()
        .map(|&(i, j)| {
            let (a, b) = (pos.row(i), pos.row(j));
            [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ]
        })
        .collect()
}

/// Orthonormal frame per base pair: `x` across the pair, `z` along the helix.
///
/// Rows of each returned matrix are `[x, y, z]` with `y = z x x`, matching
/// Python's `np.vstack([x, np.cross(z, x), z])`. Built from the pair geometry
/// rather than from any single nucleotide, so it does not depend on which oxDNA
/// site the coordinates refer to.
///
/// Python: `_bp_frames`.
#[must_use]
pub fn bp_frames(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<Mat3> {
    let mids = bp_midpoints(pos, pairs);
    let mut out = Vec::with_capacity(pairs.len());
    for (k, &(i, j)) in pairs.iter().enumerate() {
        let x = normalized(sub(pos.row(j), pos.row(i)), 0.0).unwrap_or_else(|| {
            // Python divides by `max(norm, 1e-12)`, so a zero-length pair vector
            // yields a zero row rather than NaN. Reproduced.
            [0.0, 0.0, 0.0]
        });
        let step = if k + 1 < pairs.len() {
            sub(mids[k + 1], mids[k])
        } else {
            sub(mids[k], mids[k - 1])
        };
        let proj = dot(step, x);
        let mut z = sub(step, scale(x, proj));
        if crate::geom::norm(z) < 1e-12 {
            // Step parallel to the pair vector: Python falls back to x cross +z.
            z = crate::linalg::cross(x, [0.0, 0.0, 1.0]);
        }
        let z = normalized(z, 0.0).unwrap_or([0.0, 0.0, 1.0]);
        let y = crate::linalg::cross(z, x);
        out.push([x, y, z]);
    }
    out
}

/// Unit helical axis of a stack, fitted as a **screw** axis.
///
/// Python: `stack_axis`, whose long docstring records why the two obvious
/// alternatives fail silently and is worth restating because a port is exactly
/// where someone would "simplify" this:
///
/// - **A line (SVD) fit to base-pair midpoints does not work.** An oxDNA
///   coordinate is a *backbone site*, so a base-pair midpoint does not lie on the
///   helix axis — it orbits it. On `origami_base` the midpoints turn by a
///   constant 24.6 deg/step with 0.44 nm of off-axis scatter and an apparent rise
///   of 0.427 nm against A-form's 0.281. A line fit reads that spiral as a bent
///   rod and returns an axis tilted by tens of degrees, surfacing as a spurious
///   30-50 deg "deviation" at junctions that are in fact perfectly stacked.
/// - **Averaging cross products of successive midpoint steps does not fix it.**
///   Those per-step estimates rotate steadily along the stack (dot with the first
///   falls 1.0 -> 0.12 over 11 bp) and leave short-stack junctions ~29 deg off
///   straight in an undeformed design.
///
/// What works is the rotation axis of the frame-to-frame transform, averaged over
/// the stack: `R = F_{k+1}^T F_k`, take its unit-eigenvalue eigenvector. Measured
/// on undeformed `origami_base` this gives rise/bp 0.2770 nm on the 11-bp stacks
/// and 0.2811 on the 7-bp stacks (A-form 0.281), per-step axis consistency
/// 0.95-0.97.
///
/// **Its accuracy on inter-stack ANGLES is much weaker than that suggests** —
/// 0.00 to 11.97 deg of pure method bias on an undeformed design, larger than the
/// real deviations (0.7-4.1 deg) it would be used to measure. See the module docs
/// on domain rule 7.
///
/// Fewer than three pairs falls back to the end-to-end midpoint direction, as
/// Python does.
#[must_use]
pub fn stack_axis(pos: &Positions, pairs: &[(usize, usize)]) -> Vec3 {
    let mids = bp_midpoints(pos, pairs);
    let fallback = || {
        let d = sub(mids[mids.len() - 1], mids[0]);
        // Python: `d / max(norm(d), 1e-12)`.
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
    // Resolve the eigenvector sign ambiguity against the first estimate, then
    // average. Python: `A *= np.sign(A @ A[0])[:, None]`.
    let first = axes[0];
    let mut acc = [0.0; 3];
    for a in &axes {
        // `np.sign(0.0)` is 0.0, which zeroes that row; reproduced exactly rather
        // than defaulting an exactly-orthogonal estimate to +1.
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

/// Base-pair midpoints at the two ends of a stack. Python: `_stack_end_points`.
#[must_use]
pub fn stack_end_points(pos: &Positions, pairs: &[(usize, usize)]) -> (Vec3, Vec3) {
    let (i0, j0) = pairs[0];
    let (i1, j1) = pairs[pairs.len() - 1];
    let mid = |a: Vec3, b: Vec3| {
        [
            0.5 * (a[0] + b[0]),
            0.5 * (a[1] + b[1]),
            0.5 * (a[2] + b[2]),
        ]
    };
    (mid(pos.row(i0), pos.row(j0)), mid(pos.row(i1), pos.row(j1)))
}

/// Angular stiffness of an `n_nt` unpaired linker, pN*nm/rad^2.
///
/// Python: `linker_stiffness`. Note `n_nt == 0` returns [`COAXIAL_K_THETA`], not
/// a linker value.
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
/// Python: `find_junctions`. `reference_angles` maps `(body_a, body_b)` to a rest
/// angle measured on an undeformed sibling; the adopted path passes `None` (see
/// the module docs).
///
/// Two stacks are joined when a nucleotide of one is within [`MAX_SEQ_GAP`]
/// positions in sequence of a nucleotide of the other. The split into
/// coaxial/crossover/linker is then **geometric**, and the Python comment explains
/// why it has to be: in a raster-folded origami the strand leaves one helix and
/// enters the next with the same index step, so sequence adjacency alone cannot
/// tell a coaxial stack from a crossover or a hairpin turn.
#[must_use]
pub fn find_junctions(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    coaxial_k: f64,
    reference_angles: Option<&BTreeMap<(usize, usize), f64>>,
) -> Vec<Junction> {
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
            // merge walk replaces Python's O(n*m) double comprehension; on the
            // nanopore's 125 segments that comprehension is the dominant cost of
            // this function.
            let gap = min_abs_difference(&nts[a], &nts[b]);
            if gap > MAX_SEQ_GAP {
                continue;
            }
            let n_link = gap.saturating_sub(1);
            let ang = dot(axes[a], axes[b]).clamp(-1.0, 1.0).acos();

            let end_sep = min_end_separation(ends[a], ends[b]);
            let collinear = (PI - ang).abs().min(ang) < collinear_tol;
            let is_coaxial = n_link == 0 && end_sep < COAXIAL_END_SEP_NM && collinear;

            let reference = reference_angles.and_then(|m| m.get(&(a, b)).copied());

            let (kind, k, rest) = if is_coaxial {
                // Ideal collinear is the physical preference and is used whenever
                // no reference design is available. With a reference, prefer its
                // measured angle: a coaxial junction in an undeformed design IS at
                // its natural angle by definition, and the measurement cancels the
                // ~12 deg short-stack axis-fit bias that would otherwise read as
                // permanent strain no relaxation can remove.
                let rest = reference.unwrap_or(if ang > PI / 2.0 {
                    COAXIAL_REST_ANGLE_RAD
                } else {
                    0.0
                });
                (JunctionKind::Coaxial, coaxial_k, rest)
            } else if n_link == 0 {
                (JunctionKind::Crossover, coaxial_k, reference.unwrap_or(ang))
            } else {
                (
                    JunctionKind::Linker,
                    linker_stiffness(n_link),
                    reference.unwrap_or(ang),
                )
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

/// Closest approach between the ends of two stacks, nm. Python:
/// `_min_end_separation`.
fn min_end_separation(a: (Vec3, Vec3), b: (Vec3, Vec3)) -> f64 {
    let mut best = f64::INFINITY;
    for x in [a.0, a.1] {
        for y in [b.0, b.1] {
            best = best.min(dist(x, y));
        }
    }
    best
}

/// The stretch edges that hold coaxially stacked helix ends together.
///
/// Python: `coaxial_stack_edges`. Returns `(edges, rest, k)` ready to append to an
/// [`crate::solve::ElasticModel`]'s edge arrays.
///
/// # Why a distance restraint and not only an angle
///
/// Angular alignment is not enough: with only the angle term the two stacks stay
/// collinear while drifting apart, because a crossover elsewhere absorbs the
/// displacement. Measured across the contact ensemble, 51% of coaxial junctions
/// opened by more than 0.1 nm from a built value of 0.427 nm, the worst reaching
/// 1.27 nm.
///
/// The restraint is placed between the two *nucleotides* whose separation is
/// smallest at the built geometry rather than between base-pair midpoints, so it
/// is an ordinary stretch edge and picks up the already-verified analytic
/// gradient.
///
/// # Errors
///
/// Rejects `rest_nm == COAXIAL_MIDPOINT_SEP_NM`, exactly as Python raises there:
/// that constant is the base-pair *midpoint* separation, while this restraint acts
/// between backbone sites which rest ~0.08 nm further apart, so passing it would
/// pre-strain every coaxial junction. Leave `rest_nm` as `None` to read each
/// junction's rest length from the built structure.
pub fn coaxial_stack_edges(
    pos_built: &Positions,
    segments: &[Vec<(usize, usize)>],
    rest_nm: Option<f64>,
    k_sep: f64,
    junctions: &[Junction],
) -> crate::Result<(Vec<(usize, usize)>, Vec<f64>, Vec<f64>)> {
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
/// Python: `junction_reference`. This is how a design *series* should be modelled
/// — PyfuRNAce writes the base member with its crossovers intact, so its junction
/// angles are trustworthy and become the rest state for every strained member,
/// and it cancels the systematic axis-fit bias documented on [`stack_axis`].
///
/// Requires the same segmentation (same body indices) across the series, so the
/// caller must derive `segments` with identical `min_bp`.
#[must_use]
pub fn junction_reference(
    pos_reference: &Positions,
    segments: &[Vec<(usize, usize)>],
    coaxial_k: f64,
) -> BTreeMap<(usize, usize), f64> {
    find_junctions(pos_reference, segments, coaxial_k, None)
        .into_iter()
        .map(|j| ((j.body_a, j.body_b), j.built_angle))
        .collect()
}

/// Per-junction built vs preferred angle, degrees — for spotting the junctions a
/// design tool had to deform. Python: `junction_report`.
#[must_use]
pub fn junction_report(junctions: &[Junction]) -> Vec<JunctionReportRow> {
    junctions
        .iter()
        .map(|j| {
            let built = j.built_angle.to_degrees();
            let rest = j.rest_angle.to_degrees();
            // Deviation is measured against this junction's OWN rest angle,
            // including for coaxial junctions where `rest` is the ideal 0 or 180.
            // Comparing a coaxial junction to a hardcoded 180 would reintroduce
            // the short-stack axis-fit bias `reference_angles` exists to cancel.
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
    /// First stack.
    pub body_a: usize,
    /// Second stack.
    pub body_b: usize,
    /// Classification.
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
/// **Interim.** The Elastic core track owns `solve/graph.rs`, the union-find that
/// replaces `scipy.sparse.csgraph`; at the time this track landed that file was
/// still a stub, and a track must not edit another track's file. This type is
/// therefore local and deliberately minimal — path halving, union by index, no
/// rank — and exists to be **deleted**: when `graph::UnionFind` lands, replace the
/// two uses ([`domain_groups`] and [`crate::solve::coaxstack::coax_chains`]) and
/// remove this. Both callers only need `union` / `find`, so the swap is mechanical.
#[derive(Debug, Clone)]
pub struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    /// `n` singleton sets.
    #[must_use]
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }

    /// Representative of `x`'s set, with path halving.
    pub fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    /// Merge the sets of `a` and `b`. Python's `par[ra] = rb`, so `b`'s root wins
    /// — the direction is not observable through `find` but is kept identical so a
    /// debugger comparison against the Python side matches.
    pub fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[ra] = rb;
        }
    }
}

/// Group helical stacks into rigid domains by mechanical connectivity.
///
/// Python: `domain_groups`, which calls `scipy.sparse.csgraph.connected_components`.
/// **Measured at zero calls on the adopted path** (ADOPTED_TERMS sec 8): it sits
/// in the staged route. Ported because the enumeration is cheap and the staged
/// route may follow, and because the Python docstring records a measurement worth
/// keeping: on the 4251-nt triangle (121 stacks), crossovers alone give 97
/// components, adding inter-stack backbone steps gives 64, and adding coaxial
/// junctions adds no further connectivity on *that* design — a coincidence of the
/// design, not a general rule, which is why they are still included.
///
/// The union-find is taken from [`crate::solve::graph`] (the Elastic core track's
/// `csgraph` replacement) rather than reimplemented here.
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
        for j in find_junctions(pos, segments, COAXIAL_K_THETA, None) {
            if j.kind == JunctionKind::Coaxial {
                uf.union(j.body_a, j.body_b);
            }
        }
    }
    // Python returns one list per component index from `connected_components`,
    // whose labels follow first-appearance order over the node index. Grouping by
    // root in ascending node order reproduces that ordering.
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

/// Mean of a slice of midpoints, exposed for the terms that share this helper.
#[must_use]
pub fn centroid(rows: &[Vec3]) -> Vec3 {
    mean(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An ideal A-form-like duplex in oxDNA backbone-site coordinates: the pair
    /// midpoints orbit the axis, which is the geometry `stack_axis` exists to
    /// handle. `axis` is +z, first pair at the origin.
    fn duplex(
        n_bp: usize,
        twist_deg: f64,
        rise: f64,
        r_bb: f64,
        delta_deg: f64,
    ) -> (Positions, Vec<(usize, usize)>) {
        let mut rows = Vec::new();
        let d = delta_deg.to_radians();
        for k in 0..n_bp {
            let om = twist_deg.to_radians() * k as f64;
            rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
        }
        for k in 0..n_bp {
            let om = twist_deg.to_radians() * k as f64 + d;
            rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
        }
        let pairs: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
        (Positions::from_rows(&rows), pairs)
    }

    /// `stack_axis` on the [`duplex`] fixture, computed by the Python
    /// `solve.junction.stack_axis` this function ports, at `n_bp = 11` and
    /// `n_bp = 7`.
    ///
    /// These are **parity values, not ideal values**: the fixture's true axis is
    /// exactly `+z`, and Python's screw fit lands 4.47 deg off it at 11 bp and
    /// 7.59 deg off at 7 bp. That gap is the documented `stack_axis` bias — the
    /// reason domain rule 7 forbids reading junction angles from a single design —
    /// and reproducing it is the requirement. A Rust implementation that returned
    /// `+z` would be *more accurate* and would still be a port failure, because
    /// every rest angle downstream is set from this function's output.
    ///
    /// # Provenance — read this before editing these numbers
    ///
    /// Extracted with `repr(float(v))` and cross-checked against `float.hex(v)`,
    /// which round-trip every bit of an `f64`. **Do not copy them from a printed
    /// numpy array**: numpy's default repr shows 8 significant digits, and a
    /// constant transcribed from one diverges from the true value at the 8th digit
    /// — enough to fail the 1e-15 assertion below while looking correct on
    /// inspection. That mistake was made and caught here; the tolerance is what
    /// caught it, which is the argument for keeping it tight.
    ///
    /// Regenerate with:
    ///
    /// ```text
    /// cd RNAtwine && PYTHONPATH=src python -c "
    /// import numpy as np; from rnatwine.solve import junction as JN
    /// # ... build the duplex fixture, then:
    /// print([repr(float(v)) for v in JN.stack_axis(P, pairs)])"
    /// ```
    const PY_STACK_AXIS_11: [f64; 3] = [
        0.011_333_599_754_349_085,
        0.077_030_055_058_721_7,
        0.996_964_352_489_224_4,
    ];
    const PY_STACK_AXIS_7: [f64; 3] = [
        0.086_193_069_851_564_62,
        -0.100_173_318_441_033_39,
        0.991_229_570_272_232_5,
    ];

    #[test]
    fn stack_axis_reproduces_pythons_screw_fit_including_its_bias() {
        for (n, want) in [(11usize, PY_STACK_AXIS_11), (7, PY_STACK_AXIS_7)] {
            let (pos, pairs) = duplex(n, 32.73, 0.281, 0.7553, 81.39);
            let ax = stack_axis(&pos, &pairs);
            for k in 0..3 {
                // 1e-15, not 1e-12: this is a different eigen-route to the same
                // rotation axis (skew part vs `np.linalg.eig`), and it agrees with
                // numpy to the last couple of bits. A looser tolerance here would
                // hide a genuine method divergence.
                assert!(
                    (ax[k] - want[k]).abs() < 1e-15,
                    "n={n} component {k}: got {ax:?}, Python {want:?}"
                );
            }
            // It points along the stack's own progression, as the sign fix-up
            // guarantees.
            assert!(ax[2] > 0.0, "n={n}: {ax:?}");
        }
    }

    #[test]
    fn stack_axis_beats_a_midpoint_line_fit_on_the_same_duplex() {
        // Quantifies the docstring's claim rather than asserting it: the leading
        // right singular vector of the centred midpoints reads the base-pair
        // spiral as a bent rod and is tilted an order of magnitude further than
        // the screw fit. Neither is exact -- that is the point of domain rule 7 --
        // but the screw fit is the better of the two by a wide margin.
        let (pos, pairs) = duplex(7, 32.73, 0.281, 0.7553, 81.39);
        let mids = bp_midpoints(&pos, &pairs);
        let (vt, _) = crate::linalg::svd_right_centred(&mids);
        let line_tilt = vt[0][2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        let screw_tilt = stack_axis(&pos, &pairs)[2]
            .abs()
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        assert!(
            screw_tilt < 8.0 && line_tilt > 4.0 * screw_tilt,
            "screw {screw_tilt:.2} deg should beat the line fit {line_tilt:.2} deg by 4x"
        );
    }

    #[test]
    fn a_two_pair_stack_falls_back_to_the_end_to_end_direction() {
        let (pos, pairs) = duplex(2, 32.73, 0.281, 0.7553, 81.39);
        let ax = stack_axis(&pos, &pairs);
        let mids = bp_midpoints(&pos, &pairs);
        let want = normalized(sub(mids[1], mids[0]), 0.0).unwrap();
        for k in 0..3 {
            assert!((ax[k] - want[k]).abs() < 1e-12);
        }
    }

    /// One 12-bp duplex read as **two 6-bp stacks**, which is what a coaxial
    /// junction actually is: the same helix, continuous in phase, with a nick.
    ///
    /// Building two separate duplexes and translating one along `+z` does *not*
    /// give a coaxial junction — it leaves the two halves 6 steps out of phase, so
    /// their terminal base-pair midpoints sit on opposite sides of the orbit and
    /// the end separation lands at 1.17 nm, twice `COAXIAL_END_SEP_NM`. Splitting
    /// one continuous helix is the only way to get the geometry the classifier is
    /// looking for.
    fn split_duplex(n_bp: usize) -> (Positions, Vec<Vec<(usize, usize)>>) {
        let (pos, pairs) = duplex(2 * n_bp, 32.73, 0.281, 0.7553, 81.39);
        let segs = vec![pairs[..n_bp].to_vec(), pairs[n_bp..].to_vec()];
        (pos, segs)
    }

    #[test]
    fn two_collinear_touching_stacks_classify_as_coaxial() {
        let (pos, segs) = split_duplex(6);
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        assert_eq!(js.len(), 1, "one junction between two stacks");
        assert_eq!(js[0].kind, JunctionKind::Coaxial, "{:?}", js[0]);
        assert_eq!(js[0].n_linker, 0, "sequence-adjacent, no linker");
        assert!(
            js[0].end_sep_nm < COAXIAL_END_SEP_NM,
            "end separation {} nm must be under the {} nm cut",
            js[0].end_sep_nm,
            COAXIAL_END_SEP_NM
        );
        // Ideal rest, since no reference was supplied. The axes are parallel so
        // the built angle is near 0, and Python's `ang > pi/2` test therefore picks
        // 0.0 rather than pi.
        assert!(js[0].rest_angle.abs() < 1e-12, "rest {}", js[0].rest_angle);
        assert_eq!(js[0].k_theta, COAXIAL_K_THETA);
    }

    #[test]
    fn a_reference_angle_overrides_the_ideal_coaxial_rest() {
        let (pos, segs) = split_duplex(6);
        let mut refs = BTreeMap::new();
        refs.insert((0usize, 1usize), 0.123_f64);
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, Some(&refs));
        assert_eq!(js[0].kind, JunctionKind::Coaxial);
        assert!((js[0].rest_angle - 0.123).abs() < 1e-15);
        // `junction_reference` round-trips: measuring a design and feeding the
        // result back leaves every junction at zero deviation by construction.
        // This is the mechanism domain rule 7 relies on -- with the sibling's
        // measurement in hand, the axis-fit bias cancels instead of reading as
        // permanent strain.
        let measured = junction_reference(&pos, &segs, COAXIAL_K_THETA);
        let js2 = find_junctions(&pos, &segs, COAXIAL_K_THETA, Some(&measured));
        for r in junction_report(&js2) {
            assert!(r.deviation_deg < 1e-9, "{r:?}");
        }
    }

    #[test]
    fn a_sideways_displaced_stack_classifies_as_crossover_not_coaxial() {
        // The same split duplex with the second half displaced by one helix
        // diameter: still sequence-adjacent and still collinear, but the ends are
        // far apart, so the end-separation test is what rejects `coaxial`.
        let (pos, segs) = split_duplex(6);
        let n1 = segs[0].len();
        let moved: Vec<Vec3> = pos
            .rows()
            .enumerate()
            .map(|(i, r)| {
                let in_b = segs[1].iter().any(|&(a, b)| a == i || b == i);
                if in_b {
                    [r[0] + 2.3, r[1], r[2]]
                } else {
                    r
                }
            })
            .collect();
        let pos = Positions::from_rows(&moved);
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        assert_eq!(js.len(), 1);
        assert_eq!(js[0].kind, JunctionKind::Crossover, "{:?}", js[0]);
        assert!(js[0].end_sep_nm > COAXIAL_END_SEP_NM);
        // Crossover rest is the BUILT angle when no reference is given -- there is
        // no ideal to fall back on, the motif sets it.
        assert!((js[0].rest_angle - js[0].built_angle).abs() < 1e-15);
        assert_eq!(n1, 6);
    }

    #[test]
    fn an_unpaired_gap_classifies_as_a_linker_with_length_scaled_stiffness() {
        // A linker cannot be made by dropping pairs from the middle of
        // `split_duplex`: that fixture numbers its two strands as contiguous
        // blocks (`0..n` then `n..2n`), so whatever is cut, the forward end of one
        // half stays index-adjacent to the reverse end of the other and the gap
        // comes back as 1. Two separately-numbered duplexes with two spare
        // nucleotides between them is the honest construction.
        let (a, apairs) = duplex(6, 32.73, 0.281, 0.7553, 81.39); // nts 0..11
        let mut rows: Vec<Vec3> = a.rows().collect();
        rows.push([0.0, 0.0, 2.0]); // 12: unpaired
        rows.push([0.0, 0.0, 2.3]); // 13: unpaired
        let base = rows.len(); // 14
                               // Second duplex, collinear and further along +z, so only the gap decides.
        for r in a.rows() {
            rows.push([r[0], r[1], r[2] + 2.6]);
        }
        let pos = Positions::from_rows(&rows);
        let segs = vec![
            apairs.clone(),
            apairs.iter().map(|&(i, j)| (base + i, base + j)).collect(),
        ];
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        assert_eq!(js.len(), 1, "{js:?}");
        assert_eq!(js[0].kind, JunctionKind::Linker, "{:?}", js[0]);
        assert_eq!(js[0].seq_gap, 3, "nt 11 to nt 14");
        assert_eq!(js[0].n_linker, 2);
        assert!((js[0].k_theta - LINKER_K_THETA_1NT / 2.0).abs() < 1e-12);
        // Linker rest is the built angle, like a crossover: an unpaired hinge has
        // no ideal angle either.
        assert!((js[0].rest_angle - js[0].built_angle).abs() < 1e-15);
    }

    #[test]
    fn coaxial_stack_edges_restrain_the_closest_nucleotide_pair() {
        let (pos, segs) = split_duplex(6);
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        let (e, r, k) = coaxial_stack_edges(&pos, &segs, None, COAXIAL_K_SEP, &js).unwrap();
        assert_eq!(e.len(), 1, "one coaxial junction, one edge");
        assert_eq!(k, vec![COAXIAL_K_SEP]);
        // The rest length is read off the built geometry and must equal the true
        // minimum over the 4x4 end-nucleotide combinations.
        let mut want = f64::INFINITY;
        for &u in &[segs[0][0].0, segs[0][0].1, segs[0][5].0, segs[0][5].1] {
            for &v in &[segs[1][0].0, segs[1][0].1, segs[1][5].0, segs[1][5].1] {
                want = want.min(dist(pos.row(u), pos.row(v)));
            }
        }
        assert!((r[0] - want).abs() < 1e-15, "rest {} vs min {}", r[0], want);
        // And it is a backbone-site separation, so it is NOT the base-pair midpoint
        // constant -- the trap the error path guards against.
        assert!(
            (r[0] - COAXIAL_MIDPOINT_SEP_NM).abs() > 0.02,
            "rest {} should differ from the midpoint separation {}",
            r[0],
            COAXIAL_MIDPOINT_SEP_NM
        );
    }

    #[test]
    fn coaxial_stack_edges_refuse_the_midpoint_separation_as_a_rest_length() {
        let (pos, pairs) = duplex(6, 32.73, 0.281, 0.7553, 81.39);
        let segs = vec![pairs];
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        let e = coaxial_stack_edges(
            &pos,
            &segs,
            Some(COAXIAL_MIDPOINT_SEP_NM),
            COAXIAL_K_SEP,
            &js,
        );
        assert!(
            e.is_err(),
            "the documented pre-strain trap must be rejected"
        );
        // A different explicit rest length is fine.
        assert!(coaxial_stack_edges(&pos, &segs, Some(0.509), COAXIAL_K_SEP, &js).is_ok());
    }

    #[test]
    fn linker_stiffness_falls_off_with_length_and_zero_means_coaxial() {
        assert_eq!(linker_stiffness(0), COAXIAL_K_THETA);
        assert_eq!(linker_stiffness(1), LINKER_K_THETA_1NT);
        assert!((linker_stiffness(4) - 10.0).abs() < 1e-12);
    }

    #[test]
    fn min_abs_difference_matches_the_quadratic_form() {
        let xs = [3usize, 9, 40];
        let ys = [12usize, 41, 100];
        let mut want = usize::MAX;
        for &x in &xs {
            for &y in &ys {
                want = want.min(x.abs_diff(y));
            }
        }
        assert_eq!(min_abs_difference(&xs, &ys), want);
        assert_eq!(min_abs_difference(&[5], &[5]), 0);
    }
}
