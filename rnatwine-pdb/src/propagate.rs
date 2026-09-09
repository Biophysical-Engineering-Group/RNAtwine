//! Frame-propagated stack placement: walk the stack's own coarse helical axis,
//! placing one base pair per step.
//!
//! The axis is recovered from the LOCAL SCREW of each base-pair step, never from
//! the pair midpoints directly — those spiral about the axis at one turn per
//! eleven pairs and their tangents measure the spiral. Base pairs are inclined
//! to the axis, so the placement carries an inclined pair template rather than a
//! rung perpendicular to the tangent, and the azimuth comes from the coarse rung
//! so the design's own twist is reproduced.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeMap;

use rnatwine_core::analysis::helixfit::kabsch;
use rnatwine_core::geom::{dot, norm, sub, Vec3};
use rnatwine_core::linalg::{cross, mat_vec, normalized, transpose, Mat3};
use rnatwine_core::model::aform::{screw_params, ScrewParams};
use rnatwine_core::model::bending as bnd;

use crate::error::Result;
use crate::place::{piece_cloud, PieceCloud, Placed};
use crate::residues::{prime, set_atom, Residue};

/// Second-difference smoothing weight on the recovered coarse axis.
///
/// The axis nodes are fitted by minimising `sum |node - raw|^2 + lambda * sum
/// |second difference|^2`, so the weight is dimensionless and 0 leaves the raw
/// axis untouched. It is settable (`stack_axis_smooth`) because the value is a
/// measurement, not a preference: it trades coarse-site noise entering base-pair
/// geometry against the export ceasing to follow the model, and the value here
/// is provisional until that sweep is run over the reference set.
pub const AXIS_SMOOTH_LAMBDA: f64 = 4.0;

/// Where along the axis each base pair is placed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rise {
    /// At `a + k * RISE_ANG`, with `a` the least-squares offset against the
    /// coarse pairs' own axial positions: ideal A-form geometry throughout, and
    /// an arc-length mismatch shows as drift split between the two ends.
    Ideal,
    /// At the coarse pair's own axial position on the smoothed axis: no drift,
    /// and the mismatch appears as a stretched or compressed backbone step for
    /// the closure pass to take up.
    Trace,
}

/// Shortest stack, in base pairs, that can be frame-propagated.
///
/// A local screw needs three consecutive pairs, so a two-pair stack has no
/// recoverable axis and falls back to the chained fit.
pub const PROP_MIN_BP: usize = 3;

/// One base-pair step's local screw, as an axis LINE plus its helical parameters.
///
/// Entry `q` of [`screw_axis_steps`] describes the step from pair `q + 1`'s
/// neighbourhood: it is the rigid motion carrying pairs `(q, q + 1)` onto
/// `(q + 1, q + 2)`, so it is centred on pair `q + 1`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisStep {
    /// A point on the screw axis.
    pub point: Vec3,
    /// Axis direction, unit length, signed along the step's own translation.
    pub dir: Vec3,
    /// Translation along the axis, Angstrom.
    pub rise: f64,
    /// Rotation about the axis, degrees.
    pub twist_deg: f64,
}

/// What [`stack_propagate`] measured while walking one stack.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PropFit {
    /// Base pairs in the stack.
    pub n_bp: usize,
    /// Arc length of the smoothed axis, Angstrom.
    pub axis_len_ang: f64,
    /// Total turning of the smoothed axis, degrees.
    pub turn_deg: f64,
    /// RMS distance the smoothing moved an axis node, Angstrom.
    pub smooth_move_ang: f64,
    /// Design-coaxial seams inside this stack: nodes the smoothing does not
    /// couple across.
    pub n_breaks: usize,
    /// Median coarse axis arc length per base-pair step, Angstrom.
    pub rise_med: f64,
    /// 90th percentile of the same.
    pub rise_p90: f64,
    /// Largest of the same.
    pub rise_max: f64,
    /// Median C1' deviation from the coarse site, Angstrom.
    pub dev_med: f64,
    /// 90th percentile of the same.
    pub dev_p90: f64,
    /// Largest of the same.
    pub dev_max: f64,
    /// RMS C1' deviation over the whole stack, Angstrom.
    pub rms_c1: f64,
    /// C1' RMS at the FIRST base pair, Angstrom.
    pub drift_first_ang: f64,
    /// C1' RMS at the LAST base pair, Angstrom.
    pub drift_last_ang: f64,
}

/// Local screw of every base-pair step of a stack, as an axis line.
///
/// A stack of `n` pairs yields `n - 2` entries, entry `q` centred on pair
/// `q + 1`. The rigid motion is the Kabsch fit of the four coarse sites of pairs
/// `(q, q + 1)` onto those of `(q + 1, q + 2)`; [`screw_params`] then gives that
/// motion's axis line exactly, with no axis fitting. On an ideal duplex every
/// entry is the same line, which is what makes the recovered axis exact there.
#[must_use]
pub fn screw_axis_steps(seg: &[(usize, usize)], pos_ang: &[Vec3]) -> Vec<AxisStep> {
    let n = seg.len();
    if n < PROP_MIN_BP {
        return Vec::new();
    }
    (0..n - 2)
        .map(|q| {
            let quad = |k: usize| {
                [pos_ang[seg[k].0], pos_ang[seg[k].1], pos_ang[seg[k + 1].0], pos_ang[seg[k + 1].1]]
            };
            let (from, to) = (quad(q), quad(q + 1));
            let (r, t, _) = kabsch(&from, &to);
            // `screw_params` takes the row-vector convention `x -> x S + t`;
            // Kabsch returns the column convention, so S is the transpose.
            let Some(sp) = screw_params(&transpose(&r), t) else {
                return AxisStep {
                    point: [0.0; 3],
                    dir: [0.0, 0.0, 1.0],
                    rise: 0.0,
                    twist_deg: 0.0,
                };
            };
            let ScrewParams { twist_deg, axis, rise, axis_point, .. } = sp;
            // Sign the axis along the step so a stack's directions agree.
            let (dir, rise) =
                if rise < 0.0 { ([-axis[0], -axis[1], -axis[2]], -rise) } else { (axis, rise) };
            AxisStep { point: axis_point, dir, rise, twist_deg }
        })
        .collect()
}

/// The coarse helical axis of a stack, one point per base pair.
///
/// Pair `k` is projected onto the axis line of the screw centred on it; the two
/// pairs at each end have no centred screw and use the nearest one. `None` for a
/// stack shorter than [`PROP_MIN_BP`].
#[must_use]
pub fn axis_trace(seg: &[(usize, usize)], pos_ang: &[Vec3]) -> Option<Vec<Vec3>> {
    let steps = screw_axis_steps(seg, pos_ang);
    if steps.is_empty() {
        return None;
    }
    let n = seg.len();
    let mid = |k: usize| {
        let (a, b) = (pos_ang[seg[k].0], pos_ang[seg[k].1]);
        [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
    };
    Some(
        (0..n)
            .map(|k| {
                // Screw `q` is centred on pair `q + 1`, so pair `k` reads screw
                // `k - 1`, clamped into the measured range at the two ends.
                let q = k.saturating_sub(1).min(steps.len() - 1);
                let s = steps[q];
                let m = mid(k);
                let d = dot(sub(m, s.point), s.dir);
                [s.point[0] + d * s.dir[0], s.point[1] + d * s.dir[1], s.point[2] + d * s.dir[2]]
            })
            .collect(),
    )
}

/// Second-difference smoothing of a space curve given as nodes.
///
/// Minimises `sum |x_k - y_k|^2 + lambda * sum |x_{k-1} - 2 x_k + x_{k+1}|^2`
/// per component, which is the discrete form of a cubic smoothing spline on
/// equally indexed nodes. A straight or missing second difference is a fixed
/// point, so a straight axis is returned untouched at any weight.
///
/// The penalty is NOT cut at a design-coaxial seam inside a spanned run.
/// Dropping the second difference there — so the curvature either side of the
/// junction is independent — was tried and is worse: on the reference set it
/// took the spanned-run scoreboard from 128 unexplained defects to 148 and put
/// the in-stack helix class back from 0 to 16. Coupling the two segments'
/// curvature is what holds a merged run's ends on their sites.
#[must_use]
pub fn smooth_curve(pts: &[Vec3], lambda: f64) -> Vec<Vec3> {
    let n = pts.len();
    if n < 3 || lambda <= 0.0 {
        return pts.to_vec();
    }
    // Normal equations of the penalised least squares: `I + lambda D^T D`,
    // symmetric positive definite and pentadiagonal.
    let mut a = vec![vec![0.0f64; n]; n];
    for (k, row) in a.iter_mut().enumerate() {
        row[k] = 1.0;
    }
    for r in 0..n - 2 {
        let idx = [r, r + 1, r + 2];
        let w = [1.0, -2.0, 1.0];
        for (u, &iu) in idx.iter().enumerate() {
            for (v, &iv) in idx.iter().enumerate() {
                a[iu][iv] += lambda * w[u] * w[v];
            }
        }
    }
    let chol = cholesky(&a);
    let mut out = vec![[0.0f64; 3]; n];
    for c in 0..3 {
        let b: Vec<f64> = pts.iter().map(|p| p[c]).collect();
        let x = match &chol {
            Some(l) => chol_solve(l, &b),
            None => b,
        };
        for k in 0..n {
            out[k][c] = x[k];
        }
    }
    out
}

/// Lower Cholesky factor, or `None` when the matrix is not positive definite.
fn cholesky(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

/// Solve `L L^T x = b` for a lower Cholesky factor.
fn chol_solve(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut y = vec![0.0f64; n];
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i][k] * y[k];
        }
        y[i] = s / l[i][i];
    }
    let mut x = vec![0.0f64; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in i + 1..n {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// An axis polyline queried by arc length, with a continuous tangent.
struct AxisCurve {
    /// The nodes.
    node: Vec<Vec3>,
    /// Cumulative chord length at each node.
    s: Vec<f64>,
    /// Unit tangent at each node, central difference inside and one-sided at the
    /// ends. Interpolating THESE rather than the segment directions is what
    /// keeps successive base-pair frames from stepping.
    tan: Vec<Vec3>,
}

impl AxisCurve {
    /// Build from nodes; `None` when two nodes coincide so no tangent exists.
    fn new(node: &[Vec3]) -> Option<Self> {
        let n = node.len();
        if n < 2 {
            return None;
        }
        let mut s = vec![0.0f64; n];
        for k in 1..n {
            s[k] = s[k - 1] + norm(sub(node[k], node[k - 1]));
        }
        let mut tan = Vec::with_capacity(n);
        for k in 0..n {
            let (lo, hi) = (k.saturating_sub(1), (k + 1).min(n - 1));
            tan.push(normalized(sub(node[hi], node[lo]), 1e-12)?);
        }
        Some(Self { node: node.to_vec(), s, tan })
    }

    /// Total arc length.
    fn len(&self) -> f64 {
        self.s[self.s.len() - 1]
    }

    /// Position and unit tangent at arc length `t`, extrapolated linearly along
    /// the terminal tangent beyond either end.
    fn at(&self, t: f64) -> (Vec3, Vec3) {
        let n = self.node.len();
        if t <= 0.0 {
            let u = self.tan[0];
            let p = self.node[0];
            return ([p[0] + t * u[0], p[1] + t * u[1], p[2] + t * u[2]], u);
        }
        let total = self.len();
        if t >= total {
            let u = self.tan[n - 1];
            let (p, d) = (self.node[n - 1], t - total);
            return ([p[0] + d * u[0], p[1] + d * u[1], p[2] + d * u[2]], u);
        }
        let mut k = 0usize;
        while k + 2 < n && self.s[k + 1] < t {
            k += 1;
        }
        let span = (self.s[k + 1] - self.s[k]).max(1e-12);
        let f = ((t - self.s[k]) / span).clamp(0.0, 1.0);
        let (p0, p1) = (self.node[k], self.node[k + 1]);
        let p =
            [p0[0] + f * (p1[0] - p0[0]), p0[1] + f * (p1[1] - p0[1]), p0[2] + f * (p1[2] - p0[2])];
        let (t0, t1) = (self.tan[k], self.tan[k + 1]);
        let raw =
            [t0[0] + f * (t1[0] - t0[0]), t0[1] + f * (t1[1] - t0[1]), t0[2] + f * (t1[2] - t0[2])];
        (p, normalized(raw, 1e-12).unwrap_or(t0))
    }
}

/// Frame from an axis point, an axis tangent and a rung direction.
///
/// Columns are `[e1, u x e1, u]` where `e1` is the rung's axis-perpendicular
/// part; the pair's inclination lives in the template, not here.
fn axis_frame(u: Vec3, rung: Vec3) -> Option<Mat3> {
    let p = dot(rung, u);
    let e1 = normalized([rung[0] - p * u[0], rung[1] - p * u[1], rung[2] - p * u[2]], 1e-9)?;
    let e2 = cross(u, e1);
    Some([[e1[0], e2[0], u[0]], [e1[1], e2[1], u[1]], [e1[2], e2[2], u[2]]])
}

/// The ideal duplex's own axis frames, one per base pair, and its atom template.
///
/// The A-form recursion is a CONSTANT screw in world coordinates, so one step
/// fixes the axis line for the whole duplex exactly; each pair's atoms are then
/// expressed in its own axis frame. Reproducing the ideal duplex is placing this
/// template back on these frames, which is the propagation's identity case.
struct Template {
    /// Per row of the piece cloud: the pair's atoms in its own axis frame.
    local: Vec<Vec3>,
}

/// Express every atom of an ideal duplex in its own pair's axis frame.
fn template(pc: &PieceCloud, n: usize) -> Option<Template> {
    // `owner` rows are (strand A?, pair index, atom); C1' rows carry the pair
    // geometry the axis frame is built from.
    let mut c1: Vec<(Option<Vec3>, Option<Vec3>)> = vec![(None, None); n];
    for &row in &pc.c1_rows {
        let (is_a, idx, _) = &pc.owner[row];
        if *is_a {
            c1[*idx].0 = Some(pc.cloud[row]);
        } else {
            c1[*idx].1 = Some(pc.cloud[row]);
        }
    }
    let pair: Vec<(Vec3, Vec3)> =
        c1.iter().map(|&(a, b)| Some((a?, b?))).collect::<Option<Vec<_>>>()?;
    // The constant screw of the ideal duplex, from its first step.
    let quad = |k: usize| [pair[k].0, pair[k].1, pair[k + 1].0, pair[k + 1].1];
    let (r, t, _) = kabsch(&quad(0), &quad(1));
    let sp = screw_params(&transpose(&r), t)?;
    let (axis, point) = if sp.rise < 0.0 {
        ([-sp.axis[0], -sp.axis[1], -sp.axis[2]], sp.axis_point)
    } else {
        (sp.axis, sp.axis_point)
    };
    let mut frames: Vec<(Mat3, Vec3)> = Vec::with_capacity(n);
    for k in 0..n {
        let (a, b) = pair[k];
        let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
        let d = dot(sub(m, point), axis);
        let org = [point[0] + d * axis[0], point[1] + d * axis[1], point[2] + d * axis[2]];
        frames.push((axis_frame(axis, sub(b, a))?, org));
    }
    let local: Vec<Vec3> = pc
        .owner
        .iter()
        .enumerate()
        .map(|(row, (_, idx, _))| {
            let (f, o) = frames[*idx];
            // Frame columns are orthonormal, so the inverse is the transpose.
            mat_vec(&transpose(&f), sub(pc.cloud[row], o))
        })
        .collect();
    Some(Template { local })
}

/// Full-atom coordinates for one helical stack, walked along its coarse axis.
///
/// The axis is recovered with [`axis_trace`], smoothed with [`smooth_curve`] at
/// `lambda`, then queried at arc lengths `a + k * RISE_ANG` with `a` chosen by
/// least squares against the coarse pairs' own axial positions — so the ideal
/// A-form rise is kept exactly and any mismatch with the coarse trace's arc
/// length shows as drift split between the two ends, not as a stretched
/// backbone. Each base pair is placed by its own frame, so there are no pieces,
/// no joins and no bend at all.
///
/// `Ok((empty, None))` for a stack shorter than [`PROP_MIN_BP`], which the
/// caller must fall back on; propagates the duplex builder's errors.
pub fn stack_propagate(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    lambda: f64,
    rise: Rise,
) -> Result<(Placed, Option<PropFit>)> {
    let n = seg.len();
    let Some(raw) = axis_trace(seg, pos_ang) else {
        return Ok((Placed::new(), None));
    };
    // A merged run's segment boundary shows as the non-continuous strand's index
    // jumping instead of stepping by one; counted for the report only, since the
    // smoothing deliberately couples across it.
    let n_breaks = (1..n).filter(|&k| seg[k].1 + 1 != seg[k - 1].1).count();
    let node = smooth_curve(&raw, lambda);
    let Some(curve) = AxisCurve::new(&node) else {
        return Ok((Placed::new(), None));
    };
    let pc = piece_cloud(seg, pos_ang, seq, lib)?;
    let Some(tpl) = template(&pc, n) else {
        return Ok((Placed::new(), None));
    };

    // Axial position of each coarse pair on the smoothed axis, and the ideal
    // walk that best matches it: `a` is the least-squares offset of
    // `a + k * RISE_ANG` against those positions.
    let s_pair: Vec<f64> = (0..n).map(|k| curve.s[k]).collect();
    let mean_s = s_pair.iter().sum::<f64>() / n as f64;
    let mean_k = (n - 1) as f64 / 2.0;
    let a0 = mean_s - bnd::RISE_ANG * mean_k;

    let mut out = Placed::new();
    let mut dev: Vec<f64> = Vec::with_capacity(2 * n);
    let mut per_pair: Vec<(f64, f64)> = Vec::with_capacity(n);
    let mut turn = 0.0f64;
    let mut prev_u: Option<Vec3> = None;
    for k in 0..n {
        let t = match rise {
            Rise::Ideal => a0 + bnd::RISE_ANG * k as f64,
            Rise::Trace => s_pair[k],
        };
        let (p, u) = curve.at(t);
        if let Some(q) = prev_u {
            turn += dot(q, u).clamp(-1.0, 1.0).acos().to_degrees();
        }
        prev_u = Some(u);
        let rung = sub(pos_ang[seg[k].1], pos_ang[seg[k].0]);
        let Some(f) = axis_frame(u, rung) else { continue };
        let (mut da, mut db) = (0.0f64, 0.0f64);
        for (row, (is_a, idx, name)) in pc.owner.iter().enumerate() {
            if *idx != k {
                continue;
            }
            let v = mat_vec(&f, tpl.local[row]);
            let w = [v[0] + p[0], v[1] + p[1], v[2] + p[2]];
            let nt = if *is_a { seg[k].0 } else { seg[k].1 };
            if name == "C1*" {
                let d = norm(sub(w, pos_ang[nt]));
                dev.push(d);
                if *is_a {
                    da = d;
                } else {
                    db = d;
                }
            }
            set_atom(out.entry(nt).or_default(), &prime(name), w);
        }
        per_pair.push((da, db));
    }

    let mut sorted = dev.clone();
    sorted.sort_by(|a, b| a.partial_cmp(b).expect("a deviation is finite"));
    let q = |f: f64| sorted[((sorted.len() - 1) as f64 * f).round() as usize];
    let mut rise: Vec<f64> = (1..n).map(|k| s_pair[k] - s_pair[k - 1]).collect();
    rise.sort_by(|a, b| a.partial_cmp(b).expect("a rise is finite"));
    let qr = |f: f64| rise[((rise.len() - 1) as f64 * f).round() as usize];
    let terminal = |(a, b): (f64, f64)| (0.5 * (a * a + b * b)).sqrt();
    let smooth_move = (raw
        .iter()
        .zip(&node)
        .map(|(a, b)| {
            let d = norm(sub(*a, *b));
            d * d
        })
        .sum::<f64>()
        / n as f64)
        .sqrt();
    let fit = PropFit {
        n_bp: n,
        axis_len_ang: curve.len(),
        turn_deg: turn,
        smooth_move_ang: smooth_move,
        n_breaks,
        rise_med: qr(0.5),
        rise_p90: qr(0.9),
        rise_max: rise[rise.len() - 1],
        dev_med: q(0.5),
        dev_p90: q(0.9),
        dev_max: sorted[sorted.len() - 1],
        rms_c1: (dev.iter().map(|v| v * v).sum::<f64>() / dev.len() as f64).sqrt(),
        drift_first_ang: terminal(per_pair[0]),
        drift_last_ang: terminal(per_pair[per_pair.len() - 1]),
    };
    Ok((out, Some(fit)))
}

#[cfg(test)]
#[path = "tests/propagate.rs"]
mod tests;
