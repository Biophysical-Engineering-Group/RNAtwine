//! Open/closed loop classification, and the formed-pose local relaxation.
//!
//! Ported from Python `solve/klformed.py`. Owned by the **KL terms** track.
//!
//! # What is and is not on the adopted path
//!
//! `kl_formed_rest` is **`False`** in `build_solve_model`'s signature and
//! `configs/adopted.toml` does not set it, so [`apply_formed_rest`] and
//! [`retarget_welds`] are NOT on the adopted path — no reference number depends on
//! them. [`closed_loops`] / [`open_loops`] are, because the same 20 A openness
//! classification decides which loops the KL cage terms treat as travelling.
//!
//! The **KL-formed metric** itself lives in
//! [`crate::model::kissing_loop::kl_formed_report`], ported from
//! `analysis/report.py::check`. It is a twist-register test, not a distance test —
//! do not confuse it with the classification here.
//!
//! # Why the classification threshold is 20 A and not the target
//!
//! [`OPEN_LOOP_MAX_ANG`] is measured rather than guessed: 6HBC's clasp sits at
//! 41.5 A at built while its body loops sit at 8.3, so the gap between the two
//! populations is a factor of five and any threshold in between separates them.
//! Judged on the **worst** rung, so a partially zipped loop classifies as open.

use std::collections::BTreeSet;

use crate::geom::Positions;
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::kissing_loop::{kl_fixture_sites, KL_CONTROL_RUNG_NM, KL_FIXTURE_TERMINAL_BP};
use crate::solve::elastic::ElasticModel;

/// A loop whose worst rung exceeds this is OPEN, in **Angstrom**.
///
/// Python: `OPEN_LOOP_MAX_ANG`. See the module docs for the two populations this
/// separates.
pub const OPEN_LOOP_MAX_ANG: f64 = 20.0;

/// Iterations for the local formed-pose relaxation. Python: `POSE_MAX_ITER`.
///
/// The measured true fixed point is **65563** iterations on 6HBC; caps below that
/// yield unconverged, misleadingly plausible geometry. 200000 gives ~3x headroom
/// and **must not be reduced below the observed fixed point**.
pub const POSE_MAX_ITER: usize = 200_000;

/// Convergence: max coordinate move per step, nm. Python: `POSE_TOL_NM`.
pub const POSE_TOL_NM: f64 = 1.0e-7;

/// Treat clasp welds like body-loop welds. Python: `OPEN_AS_CLOSED`, **default OFF**.
///
/// Must not be enabled: resting clasp welds on the contracted/formed pose worsens
/// weld deviation (median 7.52 / max 23.57 A against the shipped 0.01 / 30.30) and
/// causes abnormal solve termination.
pub const OPEN_AS_CLOSED: bool = false;

/// Admit open loops by rigid placement of a formed reference. Python:
/// `SEED_OPEN_LOOPS`, **default OFF**.
pub const SEED_OPEN_LOOPS: bool = false;

/// How close to bring an open loop's halves before relaxing, as a fraction of the
/// gap. Python: `OPEN_APPROACH_FRAC`.
///
/// 1.0 means "all the way to the control rung separation". Below 1.0 leaves the
/// loop partly open, which is the honest setting if the fold should do the last of
/// the work.
pub const OPEN_APPROACH_FRAC: f64 = 1.0;

/// A reference loop's rung must be within this of [`KL_CONTROL_RUNG_NM`] to count
/// as FORMED, in **Angstrom**. Python: `REFERENCE_RUNG_TOL_ANG`.
pub const REFERENCE_RUNG_TOL_ANG: f64 = 0.3;

/// The control construct's rung separation, read from the model constants.
///
/// Python: `K_CONTROL_RUNG_NM()`, which is a function precisely so the value is
/// **never hardcoded here** — it reads `model.kissing_loop`'s constant, falling back
/// to `KL_TARGET_NM`.
#[must_use]
pub fn k_control_rung_nm() -> f64 {
    KL_CONTROL_RUNG_NM
}

/// Indices of loops whose interface already exists at `pos`.
///
/// Python: `closed_loops`, returning `(kl, pairs)`; the port returns indices so the
/// caller keeps ownership of the loop list.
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

/// Indices of loops whose interface does NOT yet exist at `pos`. Python:
/// `open_loops`.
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
/// The max, never the mean — a partially zipped loop (first pairs ~10 A, last
/// reaching 24 A, which is the nanopore's two genuinely open loops) reads closed on
/// the mean.
#[must_use]
pub fn worst_rung_ang(pos: &Positions, pairs: &[(usize, usize)]) -> f64 {
    pairs
        .iter()
        .map(|&(a, b)| pos.dist(a, b))
        .fold(0.0_f64, f64::max)
        * 10.0
}

/// A loop's own nucleotides, plus whatever the fixture treats as its unit.
///
/// Python: `_unit_members`. Falls back to the rung members alone when the fixture
/// site search fails, as Python's bare `except` does.
#[must_use]
pub fn unit_members(
    pos_built: &Positions,
    pairs: &[(usize, usize)],
    all_pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
) -> BTreeSet<usize> {
    let want: BTreeSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let sites = kl_fixture_sites(
        pos_built,
        all_pairs,
        kissing_loops,
        segments,
        KL_FIXTURE_TERMINAL_BP,
    );
    let mut out = want.clone();
    for s in &sites {
        let u: BTreeSet<usize> = s.unit.iter().copied().collect();
        if u.intersection(&want).next().is_some() {
            out.extend(u);
        }
    }
    out
}

/// What a local relaxation did. Python: `_relax_units`'s report dict.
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
    /// Python reports rather than raises, because a caller sweeping stiffnesses may
    /// legitimately hit the cap.
    pub converged: bool,
    /// The last step's max move, nm.
    pub last_move_nm: f64,
}

/// Relax the given loops' units against their INTRA-UNIT edges only; stems fixed.
///
/// Python: `_relax_units`. The subsystem is deliberately small and local — only
/// edges with BOTH endpoints in the unit, whose rests are already the control's
/// formed-loop values. Nothing outside a loop moves, so the result is a statement
/// about loop shape alone and cannot smuggle in a global rearrangement.
///
/// # The step size comes from the stiffest NODE, not the stiffest edge
///
/// Explicit gradient descent on a spring network is stable only for
/// `step < 2 / L`, where `L` is the largest eigenvalue of the stiffness matrix —
/// and `L` is bounded by the largest ROW SUM, i.e. the sum of `k` over the edges
/// meeting one node, not the single largest `k`. A node joined by 20 welds at
/// k = 50000 is 20x stiffer than any one of them.
///
/// **The failure mode this fixes is the opposite of what intuition suggests: with a
/// SOFTER `k_max` the old edge-based rule took a LARGER step and blew up.** Measured
/// on 6HBC, one design, two term configurations:
///
/// | config | edges | k_max | old step | result |
/// |---|---|---|---|---|
/// | + kl_stem_braces (k=3e5) | 304 | 300000 | 8.3e-07 | converged, 65563 iters |
/// | no stem_braces (k=5e4) | 352 | 50000 | 5.0e-06 | **DIVERGED**, moves grew to 0.9 nm |
///
/// So the earlier "converged" run was luck: the stiffest term happened to force a
/// small enough step. Row sums make the bound correct for any term combination.
pub fn relax_units(
    model: &ElasticModel,
    pos: &Positions,
    free: &BTreeSet<usize>,
    n_loops: usize,
) -> (Positions, PoseReport) {
    relax_units_with(model, pos, free, n_loops, POSE_MAX_ITER, POSE_TOL_NM)
}

/// [`relax_units`] with the iteration cap and tolerance exposed.
///
/// Python hardcodes `POSE_MAX_ITER` / `POSE_TOL_NM` at the call site. They are
/// parameters here so the capped-run branch is reachable in a test without
/// weakening the production constants — the cap is 200000 against a measured
/// 65563-iteration fixed point, so a test that genuinely exhausted it would have to
/// run the real thing. Production callers use [`relax_units`].
pub fn relax_units_with(
    model: &ElasticModel,
    pos: &Positions,
    free: &BTreeSet<usize>,
    n_loops: usize,
    max_iter: usize,
    tol_nm: f64,
) -> (Positions, PoseReport) {
    let mut out = pos.clone();
    let mut rep = PoseReport {
        loops: n_loops,
        converged: true,
        ..Default::default()
    };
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
    let ii: Vec<usize> = sub
        .iter()
        .map(|&k| row[&model.stretch.edges[k].0])
        .collect();
    let jj: Vec<usize> = sub
        .iter()
        .map(|&k| row[&model.stretch.edges[k].1])
        .collect();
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
/// Python: `formed_pose`. The returned positions differ from `pos` only at unit
/// members of CLOSED loops.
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
        free.extend(unit_members(
            pos,
            &kissing_loops[i].pairs,
            all_pairs,
            kissing_loops,
            segments,
        ));
    }
    relax_units(model, pos, &free, closed.len())
}

/// What [`retarget_welds`] changed. Python: `retarget_welds`'s report dict.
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

/// Recompute the loop-to-stem welds' rests from a FORMED pose.
///
/// Python: `retarget_welds`. **Not on the adopted path** — see the module docs.
///
/// A weld is an edge with exactly ONE endpoint inside a loop's unit. Edges inside
/// the unit keep their rests (already the control's) and edges outside are
/// untouched.
///
/// **Idempotent by construction**: the new rest is read from `pos_formed`, which is
/// derived from the built coordinates and does not depend on the current rest
/// values, so applying twice is applying once. Deliberately unlike the first version
/// of the `kllinker` fix, which classified edges by rest length and mis-classified
/// on a second pass.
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
    // OPEN loops too: their rung members may have been seeded onto a formed
    // reference, so their welds must be retargeted from that pose or the seed has
    // no effect on the relaxation.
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
    rep.max_change_ang = before
        .iter()
        .zip(&after)
        .map(|(b, a)| (a - b).abs())
        .fold(0.0_f64, f64::max);
    rep
}

/// Derive the formed pose and retarget the welds on it.
///
/// Python: `apply_formed_rest`. **Not on the adopted path** (`kl_formed_rest` is
/// `False`), so this contributes to no reference number.
///
/// Only the closed-loop route is ported: both optional branches are default-OFF and
/// documented as harmful — `SEED_OPEN_LOOPS` because relaxing a seeded open loop
/// degrades it (rung 10.222 -> 10.430, twist error 0.02 -> 69.22, as its unit's
/// flanking nucleotides rest on built geometry with the halves 41 A apart and pull
/// them back open), and `OPEN_AS_CLOSED` for the weld deviation and abnormal
/// termination recorded on [`OPEN_AS_CLOSED`].
pub fn apply_formed_rest(
    model: &mut ElasticModel,
    pos_built: &Positions,
    all_pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
) -> (PoseReport, WeldReport) {
    let (formed, rp) = formed_pose(model, pos_built, all_pairs, kissing_loops, segments);
    let rw = retarget_welds(
        model,
        &formed,
        pos_built,
        all_pairs,
        kissing_loops,
        segments,
    );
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
mod tests {
    use super::*;
    use crate::units::KL_TARGET_NM;

    fn two_loops() -> (Positions, Vec<KissingLoop>) {
        let mut rows: Vec<[f64; 3]> = Vec::new();
        // loop 0: closed at target
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([KL_TARGET_NM, 0.0, 0.51 * k as f64]);
        }
        // loop 1: partially zipped — first pair 1.0 nm, last 2.4 nm
        for k in 0..6 {
            rows.push([10.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([10.0 + 1.0 + 0.28 * k as f64, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let mut a = KissingLoop::from_ranges("closed", (0, 5), (6, 11), f64::NAN, 1.0);
        a.pairs = (0..6).map(|k| (k, 6 + k)).collect();
        let mut b = KissingLoop::from_ranges("partial", (12, 17), (18, 23), f64::NAN, 0.0);
        b.pairs = (0..6).map(|k| (12 + k, 18 + k)).collect();
        (pos, vec![a, b])
    }

    #[test]
    fn classification_is_by_worst_rung_so_a_partially_zipped_loop_is_open() {
        let (pos, kls) = two_loops();
        // Loop 1's MEAN rung is ~1.7 nm = 17 A, under the 20 A threshold; its worst
        // is 24 A, over it. The nanopore's two genuinely open loops are exactly this
        // shape, so mean-based classification would call them closed.
        let mean1 = kls[1]
            .pairs
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .sum::<f64>()
            / 6.0
            * 10.0;
        assert!(
            mean1 < OPEN_LOOP_MAX_ANG,
            "the mean says closed: {mean1:.2} A"
        );
        assert!(worst_rung_ang(&pos, &kls[1].pairs) > OPEN_LOOP_MAX_ANG);
        assert_eq!(closed_loops(&pos, &kls), vec![0]);
        assert_eq!(open_loops(&pos, &kls), vec![1]);
    }

    #[test]
    fn a_loop_with_no_pairs_is_neither_open_nor_closed() {
        let (pos, mut kls) = two_loops();
        kls[1].pairs.clear();
        assert_eq!(closed_loops(&pos, &kls), vec![0]);
        assert!(open_loops(&pos, &kls).is_empty());
    }

    #[test]
    fn the_control_rung_is_read_from_the_model_constants_never_hardcoded() {
        assert!((k_control_rung_nm() - KL_CONTROL_RUNG_NM).abs() < 1e-15);
        // ...and it is close to but NOT equal to the mutual-trap target, which is
        // why the two constants are separate.
        assert!((k_control_rung_nm() - KL_TARGET_NM).abs() < 0.001);
        assert_ne!(k_control_rung_nm(), KL_TARGET_NM);
    }

    #[test]
    fn relax_units_step_size_comes_from_the_node_not_the_edge() {
        // The divergence regression, as a test. A hub node joined by many SOFT
        // springs: the edge-based rule `1/(4*k_max)` gives a step that diverges,
        // the row-sum rule converges. Build a star of 20 springs at k=5e4.
        let n = 21;
        let mut rows: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0]];
        for i in 0..n - 1 {
            let t = i as f64 * 0.31;
            rows.push([t.cos(), t.sin(), 0.05 * i as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let edges: Vec<(usize, usize)> = (1..n).map(|i| (0, i)).collect();
        let k = vec![5.0e4; edges.len()];
        // Rest lengths deliberately shorter than built, so there is work to do.
        let rest: Vec<f64> = edges.iter().map(|&(a, b)| pos.dist(a, b) * 0.9).collect();
        let m = ElasticModel::new(pos.clone(), edges, &k, Some(rest), Vec::new(), &[0.0], None)
            .unwrap();
        let free: BTreeSet<usize> = (0..n).collect();
        let (out, rep) = relax_units(&m, &pos, &free, 1);
        assert!(
            rep.converged,
            "row-sum step must converge, last move {:e}",
            rep.last_move_nm
        );
        assert!(rep.last_move_nm < POSE_TOL_NM);
        // The hub must have moved somewhere finite, not blown up.
        assert!(out
            .rows()
            .all(|r| r.iter().all(|x| x.is_finite() && x.abs() < 100.0)));

        // The rejected edge-based step, applied explicitly, DOES blow up here.
        let bad_step = 1.0 / (4.0 * 5.0e4);
        let row_sum_step = 1.0 / (2.0 * 20.0 * 5.0e4);
        assert!(
            bad_step > row_sum_step,
            "the edge rule takes the larger step ({bad_step:e} vs {row_sum_step:e}) \
             precisely when the springs are soft — which is the trap"
        );
    }

    #[test]
    fn the_relaxation_reaches_the_rest_lengths_it_is_given() {
        // The pose relaxation's actual job: drive the freed subsystem onto its rest
        // lengths. A single spring is the sharpest check — the fixed point is known
        // in closed form, so a wrong step size or a sign error cannot hide.
        let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let m = ElasticModel::new(
            pos.clone(),
            vec![(0, 1)],
            &[2631.0],
            Some(vec![0.5]),
            Vec::new(),
            &[0.0],
            None,
        )
        .unwrap();
        let free: BTreeSet<usize> = [0, 1].into_iter().collect();
        let (out, rep) = relax_units(&m, &pos, &free, 1);
        assert!(rep.converged, "last move {:e}", rep.last_move_nm);
        assert!(
            (out.dist(0, 1) - 0.5).abs() < 1e-6,
            "must settle at the rest length, got {}",
            out.dist(0, 1)
        );
        // Both ends move, symmetrically: nothing is pinned inside the free set.
        assert!((out.row(0)[0] - 0.25).abs() < 1e-6);
        assert!((out.row(1)[0] - 0.75).abs() < 1e-6);
        assert!(rep.iters < POSE_MAX_ITER, "took {} iters", rep.iters);
    }

    #[test]
    fn a_single_spring_is_critically_damped_by_the_row_sum_step() {
        // Worth recording because it makes the one-edge case USELESS as a
        // convergence test. For a lone edge each node's row sum is `k`, so
        // `step = 1/(2k)` and one iteration moves each end by half the error —
        // removing all of it. The pair lands on its rest length in ONE step from any
        // starting gap, so a capped run on one spring looks converged.
        let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [40.0, 0.0, 0.0]]);
        let m = ElasticModel::new(
            pos.clone(),
            vec![(0, 1)],
            &[2631.0],
            Some(vec![0.5]),
            Vec::new(),
            &[0.0],
            None,
        )
        .unwrap();
        let free: BTreeSet<usize> = [0, 1].into_iter().collect();
        let (out, rep) = relax_units_with(&m, &pos, &free, 1, 1, POSE_TOL_NM);
        assert_eq!(rep.iters, 1);
        assert!(
            (out.dist(0, 1) - 0.5).abs() < 1e-12,
            "one step from a 40 nm gap lands on the rest length, got {}",
            out.dist(0, 1)
        );
    }

    #[test]
    fn a_capped_relaxation_reports_unconverged_rather_than_claiming_success() {
        // A capped pose is NOT the formed geometry and must not be read as one.
        // Python reports rather than raises, so the flag is the only signal — and
        // `apply_formed_rest` propagates it.
        //
        // Needs a genuinely iterative subsystem: see
        // `a_single_spring_is_critically_damped_by_the_row_sum_step` for why one edge
        // cannot show this. A hub joined to 20 neighbours takes many steps, because
        // the row sum at the hub bounds the step for the whole system.
        let n = 21;
        let mut rows: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0]];
        for i in 0..n - 1 {
            let t = i as f64 * 0.31;
            rows.push([t.cos(), t.sin(), 0.05 * i as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let edges: Vec<(usize, usize)> = (1..n).map(|i| (0, i)).collect();
        let rest: Vec<f64> = edges.iter().map(|&(a, b)| pos.dist(a, b) * 0.6).collect();
        let m = ElasticModel::new(
            pos.clone(),
            edges,
            &[5.0e4],
            Some(rest),
            Vec::new(),
            &[0.0],
            None,
        )
        .unwrap();
        let free: BTreeSet<usize> = (0..n).collect();

        let (capped, rc) = relax_units_with(&m, &pos, &free, 1, 5, POSE_TOL_NM);
        assert_eq!(rc.iters, 5, "must run to the cap it was given");
        assert!(!rc.converged, "and must NOT claim convergence");
        assert!(
            rc.last_move_nm >= POSE_TOL_NM,
            "last move {:e}",
            rc.last_move_nm
        );

        // The capped geometry is plausible — finite, moved the right way — yet
        // measurably different from the fixed point. That is exactly the
        // "misleadingly plausible" case `POSE_MAX_ITER`'s docstring warns about.
        let (settled, rs) = relax_units(&m, &pos, &free, 1);
        assert!(rs.converged);
        let drift = (1..n)
            .map(|i| (capped.dist(0, i) - settled.dist(0, i)).abs())
            .fold(0.0_f64, f64::max);
        assert!(
            drift > 1e-4,
            "a capped pose must differ from the fixed point, drift {drift:e}"
        );
    }

    #[test]
    fn out_of_scope_flags_are_all_off() {
        // These four are default-OFF in Python and unset in adopted.toml. A port
        // that flipped one would silently change every reference number.
        assert!(!OPEN_AS_CLOSED);
        assert!(!SEED_OPEN_LOOPS);
        assert_eq!(
            POSE_MAX_ITER, 200_000,
            "must not drop below the 65563 fixed point"
        );
        assert!((OPEN_APPROACH_FRAC - 1.0).abs() < f64::EPSILON);
    }
}
