//! Classifies kissing loops as open or closed, and relaxes formed-pose loop geometry.
//!
//! `apply_formed_rest` and `retarget_welds` are not on the adopted path; `closed_loops` /
//! `open_loops` decide which loops the KL cage terms treat as travelling.
//!
//! [`OPEN_LOOP_MAX_ANG`] classifies on the worst rung, so a partially zipped loop reads open.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeSet;

use crate::geom::Positions;
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::kissing_loop::{kl_fixture_sites, KL_CONTROL_RUNG_NM, KL_FIXTURE_TERMINAL_BP};
use crate::solve::elastic::ElasticModel;

/// A loop whose worst rung exceeds this is OPEN, in **Angstrom**.
pub const OPEN_LOOP_MAX_ANG: f64 = 20.0;

/// Iterations for the local formed-pose relaxation.
///
/// Must not be reduced below the true fixed point; a lower cap yields unconverged geometry.
pub const POSE_MAX_ITER: usize = 200_000;

/// Convergence: max coordinate move per step, nm. Python: `POSE_TOL_NM`.
pub const POSE_TOL_NM: f64 = 1.0e-7;

/// Treat clasp welds like body-loop welds. **Default OFF.**
///
/// Must not be enabled: worsens weld deviation and causes abnormal solve termination.
pub const OPEN_AS_CLOSED: bool = false;

/// Admit open loops by rigid placement of a formed reference. **Default OFF.**
pub const SEED_OPEN_LOOPS: bool = false;

/// How close to bring an open loop's halves before relaxing, as a fraction of the gap.
///
/// 1.0 means all the way to the control rung separation; below 1.0 leaves it partly open.
pub const OPEN_APPROACH_FRAC: f64 = 1.0;

/// A reference loop's rung must be within this of [`KL_CONTROL_RUNG_NM`] to count
/// as FORMED, in **Angstrom**. Python: `REFERENCE_RUNG_TOL_ANG`.
pub const REFERENCE_RUNG_TOL_ANG: f64 = 0.3;

/// The control construct's rung separation, read from the model constants.
///
/// Falls back to `KL_TARGET_NM` if the model lacks the constant.
#[must_use]
pub fn k_control_rung_nm() -> f64 {
    KL_CONTROL_RUNG_NM
}

/// Indices of loops whose interface already exists at `pos`.
#[must_use]
pub fn closed_loops(pos: &Positions, kissing_loops: &[KissingLoop]) -> Vec<usize> {
    kissing_loops
        .iter()
        .enumerate()
        .filter(|(_, kl)| {
            !kl.pairs.is_empty() && worst_rung_ang(pos, &kl.pairs) <= OPEN_LOOP_MAX_ANG
        })
        .map(|(i, _)| i)
        .collect()
}

/// Indices of loops whose interface does NOT yet exist at `pos`.
#[must_use]
pub fn open_loops(pos: &Positions, kissing_loops: &[KissingLoop]) -> Vec<usize> {
    kissing_loops
        .iter()
        .enumerate()
        .filter(|(_, kl)| {
            !kl.pairs.is_empty() && worst_rung_ang(pos, &kl.pairs) > OPEN_LOOP_MAX_ANG
        })
        .map(|(i, _)| i)
        .collect()
}

/// Worst rung separation of a loop, in **Angstrom**.
///
/// The max, never the mean — a partially zipped loop reads closed on the mean.
#[must_use]
pub fn worst_rung_ang(pos: &Positions, pairs: &[(usize, usize)]) -> f64 {
    pairs.iter().map(|&(a, b)| pos.dist(a, b)).fold(0.0_f64, f64::max) * 10.0
}

/// A loop's own nucleotides, plus whatever the fixture treats as its unit.
///
/// Falls back to the rung members alone when the fixture site search fails.
#[must_use]
pub fn unit_members(
    pos_built: &Positions,
    pairs: &[(usize, usize)],
    all_pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
) -> BTreeSet<usize> {
    let want: BTreeSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let sites =
        kl_fixture_sites(pos_built, all_pairs, kissing_loops, segments, KL_FIXTURE_TERMINAL_BP);
    let mut out = want.clone();
    for s in &sites {
        let u: BTreeSet<usize> = s.unit.iter().copied().collect();
        if u.intersection(&want).next().is_some() {
            out.extend(u);
        }
    }
    out
}

/// What a local relaxation did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PoseReport {
    /// Loops whose units were freed.
    pub loops: usize,
    /// Nucleotides freed.
    pub free: usize,
    /// Intra-unit edges in the subsystem.
    pub edges: usize,
    /// Iterations taken.
    pub iters: usize,
    /// Largest coordinate displacement from the input, nm.
    pub max_move_nm: f64,
    /// Whether the max step fell below [`POSE_TOL_NM`].
    ///
    /// **A capped pose is not the formed geometry and must not be read as one.**
    pub converged: bool,
    /// The last step's max move, nm.
    pub last_move_nm: f64,
}

/// Relax the given loops' units against their INTRA-UNIT edges only; stems fixed.
///
/// Step size uses the stiffest NODE's row sum, not the single largest edge `k` —
/// an edge-based rule can take a larger step and diverge.
pub fn relax_units(
    model: &ElasticModel,
    pos: &Positions,
    free: &BTreeSet<usize>,
    n_loops: usize,
) -> (Positions, PoseReport) {
    relax_units_with(model, pos, free, n_loops, POSE_MAX_ITER, POSE_TOL_NM)
}

/// [`relax_units`] with the iteration cap and tolerance exposed, for tests that
/// need to exercise the capped-run branch. Production callers use [`relax_units`].
pub fn relax_units_with(
    model: &ElasticModel,
    pos: &Positions,
    free: &BTreeSet<usize>,
    n_loops: usize,
    max_iter: usize,
    tol_nm: f64,
) -> (Positions, PoseReport) {
    let mut out = pos.clone();
    let mut rep = PoseReport { loops: n_loops, converged: true, ..Default::default() };
    if free.is_empty() {
        return (out, rep);
    }
    rep.free = free.len();

    let sub: Vec<usize> = (0..model.stretch.edges.len())
        .filter(|&k| {
            let (a, b) = model.stretch.edges[k];
            free.contains(&a) && free.contains(&b)
        })
        .collect();
    rep.edges = sub.len();
    if sub.is_empty() {
        return (out, rep);
    }

    let idx: Vec<usize> = free.iter().copied().collect();
    let row: std::collections::BTreeMap<usize, usize> =
        idx.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let ii: Vec<usize> = sub.iter().map(|&k| row[&model.stretch.edges[k].0]).collect();
    let jj: Vec<usize> = sub.iter().map(|&k| row[&model.stretch.edges[k].1]).collect();
    let r0: Vec<f64> = sub.iter().map(|&k| model.stretch.rest_len[k]).collect();
    let kk: Vec<f64> = sub.iter().map(|&k| model.stretch.k_edge[k]).collect();

    let mut x: Vec<[f64; 3]> = idx.iter().map(|&i| pos.row(i)).collect();
    let x0 = x.clone();

    // Step size from the largest node row sum. See the doc comment.
    let mut deg = vec![0.0_f64; idx.len()];
    for e in 0..sub.len() {
        deg[ii[e]] += kk[e];
        deg[jj[e]] += kk[e];
    }
    let step = 1.0 / (2.0 * deg.iter().copied().fold(0.0_f64, f64::max) + 1e-12);

    let mut m = f64::INFINITY;
    for it in 0..max_iter {
        let mut g = vec![[0.0_f64; 3]; idx.len()];
        for e in 0..sub.len() {
            let (a, b) = (ii[e], jj[e]);
            let d = [x[b][0] - x[a][0], x[b][1] - x[a][1], x[b][2] - x[a][2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-12);
            let w = kk[e] * (l - r0[e]) / l;
            for c in 0..3 {
                g[a][c] += w * d[c];
                g[b][c] -= w * d[c];
            }
        }
        m = 0.0;
        for (xi, gi) in x.iter_mut().zip(&g) {
            for c in 0..3 {
                let mv = step * gi[c];
                xi[c] += mv;
                m = m.max(mv.abs());
            }
        }
        rep.iters = it + 1;
        if m < tol_nm {
            rep.converged = true;
            break;
        }
        rep.converged = false;
    }
    rep.last_move_nm = m;
    rep.max_move_nm = x
        .iter()
        .zip(&x0)
        .flat_map(|(a, b)| (0..3).map(move |c| (a[c] - b[c]).abs()))
        .fold(0.0_f64, f64::max);
    for (&i, &v) in idx.iter().zip(&x) {
        out.set_row(i, v);
    }
    (out, rep)
}

/// Relax each closed loop's unit against the intra-loop edges only.
///
/// The returned positions differ from `pos` only at unit members of CLOSED loops.
pub fn formed_pose(
    model: &ElasticModel,
    pos: &Positions,
    all_pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
) -> (Positions, PoseReport) {
    let closed = closed_loops(pos, kissing_loops);
    let mut free: BTreeSet<usize> = BTreeSet::new();
    for &i in &closed {
        free.extend(unit_members(pos, &kissing_loops[i].pairs, all_pairs, kissing_loops, segments));
    }
    relax_units(model, pos, &free, closed.len())
}

/// What [`retarget_welds`] changed.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct WeldReport {
    /// Welds retargeted.
    pub n_weld: usize,
    /// Median rest before, Angstrom.
    pub med_before_ang: f64,
    /// Median rest after, Angstrom.
    pub med_after_ang: f64,
    /// Largest change, Angstrom.
    pub max_change_ang: f64,
}

/// Recompute the loop-to-stem welds' rests from a FORMED pose. Not on the adopted path.
///
/// Idempotent: the new rest is read from `pos_formed`, not the current rest values.
pub fn retarget_welds(
    model: &mut ElasticModel,
    pos_formed: &Positions,
    pos_built: &Positions,
    all_pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
) -> WeldReport {
    let mut free: BTreeSet<usize> = BTreeSet::new();
    for &i in &closed_loops(pos_built, kissing_loops) {
        free.extend(unit_members(
            pos_built,
            &kissing_loops[i].pairs,
            all_pairs,
            kissing_loops,
            segments,
        ));
    }
    // Open loops too: their welds must be retargeted or the seed has no effect.
    for &i in &open_loops(pos_built, kissing_loops) {
        free.extend(kissing_loops[i].pairs.iter().flat_map(|&(a, b)| [a, b]));
    }
    let mut rep = WeldReport::default();
    if free.is_empty() {
        return rep;
    }

    let mut before = Vec::new();
    let mut after = Vec::new();
    for k in 0..model.stretch.edges.len() {
        let (u, v) = model.stretch.edges[k];
        // Exactly one endpoint inside: the crossing set.
        if free.contains(&u) == free.contains(&v) {
            continue;
        }
        before.push(model.stretch.rest_len[k] * 10.0);
        model.stretch.rest_len[k] = pos_formed.dist(u, v);
        after.push(model.stretch.rest_len[k] * 10.0);
    }
    if before.is_empty() {
        return rep;
    }
    rep.n_weld = before.len();
    rep.med_before_ang = median(&mut before.clone());
    rep.med_after_ang = median(&mut after.clone());
    rep.max_change_ang =
        before.iter().zip(&after).map(|(b, a)| (a - b).abs()).fold(0.0_f64, f64::max);
    rep
}

/// Derive the formed pose and retarget the welds on it. Not on the adopted path.
///
/// `SEED_OPEN_LOOPS` and `OPEN_AS_CLOSED` must stay default-OFF; only the closed-loop route is ported.
pub fn apply_formed_rest(
    model: &mut ElasticModel,
    pos_built: &Positions,
    all_pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
) -> (PoseReport, WeldReport) {
    let (formed, rp) = formed_pose(model, pos_built, all_pairs, kissing_loops, segments);
    let rw = retarget_welds(model, &formed, pos_built, all_pairs, kissing_loops, segments);
    (rp, rw)
}

/// `np.median`.
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

#[cfg(test)]
#[path = "../tests/solve_klformed.rs"]
mod tests;
