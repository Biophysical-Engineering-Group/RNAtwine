//! The kissing-loop break test's pure parts: which loops are tested together, the rule that
//! breaks or re-closes one, and the stem kink measure its report reads.
//!
//! A loop breaks when re-relaxing with it open releases more elastic energy than its free
//! energy of formation, `|E| * KCAL_PER_MOL_TO_PN_NM`; entropy is ignored. The re-relaxes are
//! the session's (`session::kl_break_test`).
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{sub, Positions, Vec3};
use crate::linalg::{matmul, rigid_align, transpose, Mat3};

/// The free energy assumed for a loop whose export carries none and whose sequence was not
/// folded, kcal/mol. Reported as assumed wherever it is used.
pub const ASSUMED_KL_DG_KCAL: f64 = -6.0;

/// The scale on a loop's free energy the release is compared against (`kl_break_dg_scale`):
/// a loop breaks when its release exceeds `scale x |dG|`.
///
/// Calibrated on deposited tiles, every loop of which is formed: the largest ratio of release
/// to `|dG|` among them is 5.25, the strained loop of a tile's young isomer, which holds for
/// hours before it re-forms as the other isomer. 6 keeps it, under tension, 44 pN·nm from
/// breaking; the next largest ratio is 2.51.
pub const KL_BREAK_DG_SCALE: f64 = 6.0;

/// Loops tested as one: every copy's instance of a loop in an exactly symmetric assembly, or a
/// single loop.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LoopGroup {
    /// The base key: the tile's loop key, or `a->b` for a join through sites `a` and `b`.
    pub key: String,
    /// The case's loop keys in the group, in case order.
    pub members: Vec<String>,
    /// Whether the group's loops join copies.
    pub join: bool,
}

/// A case loop key with its copy markers removed: `"3#2"` -> `"3"`, `"1#0->1#1"` -> `"1->1"`.
#[must_use]
pub fn base_key(key: &str) -> String {
    let strip = |s: &str| s.split_once('#').map_or(s, |(a, _)| a).to_string();
    match key.split_once("->") {
        Some((a, b)) => format!("{}->{}", strip(a), strip(b)),
        None => strip(key),
    }
}

/// The groups the test runs over: by base key when `symmetric` (every copy's instance opened
/// and closed together, so an exactly symmetric ring stays symmetric), else one per loop.
/// `loops` is `(case key, joins copies)` in case order.
#[must_use]
pub fn groups(loops: &[(String, bool)], symmetric: bool) -> Vec<LoopGroup> {
    let mut out: Vec<LoopGroup> = Vec::new();
    for (key, join) in loops {
        let g = if symmetric { base_key(key) } else { key.clone() };
        match out.iter_mut().find(|x| x.key == g) {
            Some(x) => x.members.push(key.clone()),
            None => out.push(LoopGroup { key: g, members: vec![key.clone()], join: *join }),
        }
    }
    out
}

/// One group's test in one round: its release energy against its free energy, pN·nm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Candidate {
    /// Index into the groups.
    pub group: usize,
    /// Whether the group is open now (a test for re-closing) or closed (a test for breaking).
    pub open: bool,
    /// The elastic energy the group's loops hold closed: for a closed group the energy
    /// released by opening it, `E(now) - E(opened)`; for an open group the energy closing it
    /// would cost, `E(closed) - E(now)`.
    pub release_pn_nm: f64,
    /// The group's free energy of formation, summed over its loops, as a positive pN·nm.
    pub dg_pn_nm: f64,
}

impl Candidate {
    /// How far the rule is passed: `release - dG` for breaking, `dG - release` for closing.
    /// Positive means the change lowers the free energy.
    #[must_use]
    pub fn margin(&self) -> f64 {
        if self.open {
            self.dg_pn_nm - self.release_pn_nm
        } else {
            self.release_pn_nm - self.dg_pn_nm
        }
    }
}

/// The change to make this round: the candidate passing its rule by the most, or `None` when
/// none passes. Ties go to the first in order, so the result does not depend on a float's last
/// bit beyond its order.
#[must_use]
pub fn decide(candidates: &[Candidate]) -> Option<Candidate> {
    candidates.iter().filter(|c| c.margin() > 0.0).fold(None, |best: Option<Candidate>, c| {
        match best {
            Some(b) if b.margin() >= c.margin() => Some(b),
            _ => Some(*c),
        }
    })
}

/// The rotation part of a rotation matrix as a unit quaternion `(w, x, y, z)`, `w >= 0`.
fn quaternion(r: &Mat3) -> [f64; 4] {
    let tr = r[0][0] + r[1][1] + r[2][2];
    let q = if tr > 0.0 {
        let s = (tr + 1.0).sqrt() * 2.0;
        [0.25 * s, (r[2][1] - r[1][2]) / s, (r[0][2] - r[2][0]) / s, (r[1][0] - r[0][1]) / s]
    } else if r[0][0] > r[1][1] && r[0][0] > r[2][2] {
        let s = (1.0 + r[0][0] - r[1][1] - r[2][2]).sqrt() * 2.0;
        [(r[2][1] - r[1][2]) / s, 0.25 * s, (r[0][1] + r[1][0]) / s, (r[0][2] + r[2][0]) / s]
    } else if r[1][1] > r[2][2] {
        let s = (1.0 + r[1][1] - r[0][0] - r[2][2]).sqrt() * 2.0;
        [(r[0][2] - r[2][0]) / s, (r[0][1] + r[1][0]) / s, 0.25 * s, (r[1][2] + r[2][1]) / s]
    } else {
        let s = (1.0 + r[2][2] - r[0][0] - r[1][1]).sqrt() * 2.0;
        [(r[1][0] - r[0][1]) / s, (r[0][2] + r[2][0]) / s, (r[1][2] + r[2][1]) / s, 0.25 * s]
    };
    let n = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    let q = q.map(|x| x / n);
    if q[0] < 0.0 {
        q.map(|x| -x)
    } else {
        q
    }
}

/// The angle of `r` once its twist about the unit `axis` is removed (swing-twist), degrees.
#[must_use]
pub fn swing_deg(r: &Mat3, axis: Vec3) -> f64 {
    let [w, x, y, z] = quaternion(r);
    let p = x * axis[0] + y * axis[1] + z * axis[2];
    let n = (w * w + p * p).sqrt();
    if n < 1e-12 {
        // A half turn about an axis normal to `axis`: all swing.
        return 180.0;
    }
    // swing = q * conj(twist), twist = (w, p * axis) / n; its scalar part is (w^2 + p^2) / n.
    let ws = ((w * w + p * p) / n).clamp(-1.0, 1.0);
    (2.0 * ws.abs().acos()).to_degrees()
}

/// The kink at every interior base pair of a stem, degrees: each two-pair step of the stem at
/// `pos` superposed onto the same step at `drawn`, and at each pair the change in that
/// rotation between the steps either side, less its twist about the local helix axis (the
/// line between the midpoints of the pairs either side, at `pos`). `stem` is the stem's pairs
/// in order; a stem of fewer than three pairs has none. A rigid motion and a uniform change of
/// twist read zero.
#[must_use]
pub fn stem_kinks_deg(drawn: &Positions, pos: &Positions, stem: &[(usize, usize)]) -> Vec<f64> {
    if stem.len() < 3 {
        return Vec::new();
    }
    let step = |p: &Positions, s: usize| -> Vec<Vec3> {
        let ((a, b), (c, d)) = (stem[s], stem[s + 1]);
        vec![p.row(a), p.row(b), p.row(c), p.row(d)]
    };
    let rot: Vec<Mat3> =
        (0..stem.len() - 1).map(|s| rigid_align(&step(drawn, s), &step(pos, s)).0).collect();
    let mid = |k: usize| {
        let (a, b) = stem[k];
        let (u, v) = (pos.row(a), pos.row(b));
        [0.5 * (u[0] + v[0]), 0.5 * (u[1] + v[1]), 0.5 * (u[2] + v[2])]
    };
    (1..stem.len() - 1)
        .map(|k| {
            let d = matmul(&rot[k], &transpose(&rot[k - 1]));
            let ax = sub(mid(k + 1), mid(k - 1));
            let n = crate::geom::norm(ax);
            if n < 1e-12 {
                return 0.0;
            }
            swing_deg(&d, [ax[0] / n, ax[1] / n, ax[2] / n])
        })
        .collect()
}

/// The largest of [`stem_kinks_deg`], 0 for a stem with no interior pair.
#[must_use]
pub fn max_stem_kink_deg(drawn: &Positions, pos: &Positions, stem: &[(usize, usize)]) -> f64 {
    stem_kinks_deg(drawn, pos, stem).into_iter().fold(0.0, f64::max)
}

#[cfg(test)]
#[path = "../tests/analysis_kl_break.rs"]
mod tests;
