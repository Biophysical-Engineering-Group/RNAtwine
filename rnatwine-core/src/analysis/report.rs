//! Post-relaxation assessment. Ported from Python `analysis/report.py`.
//!
//! # The four metrics, and why all four always surface
//!
//! [`check`] returns a [`RelaxationReport`] carrying **KLs formed / total,
//! clashes, RMSD (nm) and stacks disturbed**. These are four *independent*
//! failure modes and the repo's own discipline is that they are reported
//! together, never energy alone: a low energy with 60 clashes is not a good
//! structure. `ADOPTED_TERMS.md` §6.5 states the rule; this module is where it
//! is enforced, by there being no way to obtain one metric without the others.
//!
//! # Two measurements from Phase 1 that shape this API
//!
//! 1. **`kl_formed` is a twist-REGISTER test at 5 deg, not a distance test.**
//!    `5HTA` and `6HBC_prog` close every rung gap to 10.03 A and still read 0/4
//!    and 0/5 formed, because the coarse KL template is underwound (19.1 deg/bp
//!    at built against 28-30 in the deposits). A bare boolean is therefore
//!    unreadable. Every [`KlDetail`] carries its gap and twist error alongside
//!    the boolean, and [`RelaxationReport::summary`] prints the aggregate with
//!    the split — see point 2.
//!
//! 2. **A loop that had to TRAVEL fails differently from one that merely had to
//!    re-register.** On `6HBC_prog` the clasp loop lands at gap 9.780 A / twist
//!    80.707 deg while the four body loops land at 10.031 A / 17.2-17.3 deg. A
//!    mean over those two populations describes neither, so
//!    [`RelaxationReport::kl_split`] reports them separately (Python's
//!    `kl_split`), keyed on whether the loop was already paired in the export.
//!
//! # Deviation from Python: per-loop detail is a Vec, not four parallel dicts
//!
//! Python returns `kl_distance_ang`, `kl_twist_error_deg`, `kl_formed` and
//! `kl_was_closed` as four separate `Dict[str, ...]`. Here they are one
//! `Vec<KlDetail>` in `case.kissing_loops` order, with map accessors
//! ([`RelaxationReport::kl_formed_map`] and friends) for callers that want the
//! Python shape. Four parallel maps can disagree about which keys exist; one
//! record per loop cannot, and the GUI track wants the per-loop rows anyway.
//! Insertion order is preserved, which a `BTreeMap` would not do — Python
//! iterates `case.kissing_loops`, so `"0_10"` follows `"0_9"` rather than
//! sorting between `"0_1"` and `"0_2"`.

use std::collections::HashMap;

use crate::geom::{dot, sub, Positions, Vec3};
use crate::io::elastic_build::EdgeClass;
use crate::linalg::{det, mat_vec, matmul, transpose, Mat3};
use crate::model::kissing_loop::{twist_error_with, KL_REFERENCE_TWIST_DEG};
use crate::model::{RelaxationCase, Termination};
use crate::solve::elastic::RelaxResult;
use crate::solve::junction::stack_axis;

/// Chain separation below which a close pair is a bonded neighbour, not a clash.
///
/// Python: `clashes(..., min_chain_sep=12)`.
pub const MIN_CHAIN_SEP: usize = 12;

/// Reporting cutoff for the non-bonded pair list, nm. Python: `cutoff_nm=0.60`.
pub const CLASH_CUTOFF_NM: f64 = 0.60;

/// Distance below which a non-bonded contact is interpenetration, nm.
///
/// Python: the `c[2] < 0.45` filter inside `check`. The Python docstring records
/// the measurement behind it: on a 2523-nt rectangle these went from 18 in the
/// built structure to 48 after relaxation, closest 0.225 nm.
pub const CLASH_HARD_NM: f64 = 0.45;

/// Twist-register tolerance for [`KlDetail::formed`], degrees.
/// Python: `check(..., twist_tol_deg=5.0)`.
pub const TWIST_TOL_DEG: f64 = 5.0;

/// Per-stack rise change above which a stack counts as disturbed, nm.
///
/// Python: `check(..., rise_tol_nm=0.02)`. A-form rise is 0.281 nm/bp, so 0.02 nm
/// is ~7%; zero means the stack moved as a unit, which is what a real helix does.
pub const RISE_TOL_NM: f64 = 0.02;

/// Worst built rung distance at or below which a loop was ALREADY paired in the
/// export, nm. Python: the `worst <= 1.5` test inside `check`.
///
/// **Max, not mean** — the nanopore's two open loops read mean rung gaps of 15.80
/// and 16.06 A against maxima of 24.18 and 24.63, so a mean-based test calls both
/// closed and the KL cage then braces them at their splayed as-built lengths.
pub const KL_WAS_CLOSED_MAX_NM: f64 = 1.5;

/// Kabsch superposition: `mobile` rotated and translated onto `target`.
///
/// Python: `kabsch_align`. No scaling, and the reflection is corrected, so this is
/// a proper rotation. Returns the moved copy of `mobile`, not the transform.
///
/// The arithmetic follows Python's expression order exactly —
/// `(R @ mc.T).T + target.mean(0)`, i.e. centre the mobile set, rotate, then add
/// the *target*'s centroid — rather than the algebraically equal
/// `mobile @ R.T + t`. The two differ in the last bits.
///
/// # Panics
///
/// Debug-asserts equal lengths. Python broadcasts or fails inside numpy.
#[must_use]
pub fn kabsch_align(mobile: &Positions, target: &Positions) -> Positions {
    debug_assert_eq!(
        mobile.len(),
        target.len(),
        "kabsch_align needs matched sets"
    );
    let mrows: Vec<Vec3> = mobile.rows().collect();
    let trows: Vec<Vec3> = target.rows().collect();
    let mc_centre = crate::linalg::mean(&mrows);
    let tc_centre = crate::linalg::mean(&trows);
    let mc: Vec<Vec3> = mrows.iter().map(|&r| sub(r, mc_centre)).collect();
    let tc: Vec<Vec3> = trows.iter().map(|&r| sub(r, tc_centre)).collect();
    let r = kabsch_rotation(&mc, &tc);
    let moved: Vec<Vec3> = mc
        .iter()
        .map(|&v| {
            let w = mat_vec(&r, v);
            [
                w[0] + tc_centre[0],
                w[1] + tc_centre[1],
                w[2] + tc_centre[2],
            ]
        })
        .collect();
    Positions::from_rows(&moved)
}

/// The rotation carrying already-centred `src` onto already-centred `dst`.
///
/// `R = Vᵀ diag(1, 1, d) Uᵀ` with `d = sign(det(Vᵀ Uᵀ))`, from the SVD of
/// `H = srcᵀ dst`. Apply as `R @ v` for a column vector, equivalently `v @ Rᵀ`
/// for a row.
///
/// Both Python call sites reduce to this: `kabsch_align` writes
/// `Vt.T @ diag(1,1,d) @ U.T`, and `local_rotations` writes
/// `(U @ diag(1,1,d) @ Vt).T`, which is the same matrix — the transpose of a
/// product reverses it, and `diag` is symmetric. One code path, so the two cannot
/// drift apart.
///
/// The singular-vector SIGNS are arbitrary (in LAPACK and in this port's Jacobi
/// SVD alike), but they cancel: `u_k` is computed from `v_k` as `H v_k / σ_k`, so
/// flipping `v_k` flips `u_k` and `R` is unchanged. That is why this function can
/// match numpy without matching numpy's sign convention.
/// [`kabsch_rotation`], for [`crate::analysis::helixfit::kabsch`].
///
/// The same routine, exposed within the crate rather than copied: this port has
/// three Kabsch call sites (`kabsch_align`, `local_rotations`, `helixfit::kabsch`)
/// and Python has three separate implementations of it. One shared core means the
/// rank-deficiency handling documented on [`kabsch_rotation`] cannot be present in
/// one and absent from another.
#[must_use]
pub(crate) fn kabsch_rotation_pub(src_centred: &[Vec3], dst_centred: &[Vec3]) -> Mat3 {
    kabsch_rotation(src_centred, dst_centred)
}

#[must_use]
fn kabsch_rotation(src_centred: &[Vec3], dst_centred: &[Vec3]) -> Mat3 {
    // H = src^T dst, a 3x3.
    let mut h: Mat3 = [[0.0; 3]; 3];
    for (a, b) in src_centred.iter().zip(dst_centred.iter()) {
        for i in 0..3 {
            for j in 0..3 {
                h[i][j] += a[i] * b[j];
            }
        }
    }
    // V from the SVD of H, U from the SVD of Hᵀ — the left singular vectors of a
    // matrix ARE the right singular vectors of its transpose, and both come out
    // orthonormal by construction.
    //
    // **The obvious shortcut `u_k = H v_k / sigma_k` is not usable here.** It is
    // what [`crate::linalg::rigid_align`] does, and it is fine when `H` is well
    // conditioned — but `local_rotations` fits over neighbourhoods of three to
    // five nucleotides, and a short arc of a helix is very nearly *planar*, so
    // `sigma_3 / sigma_1` reaches the noise floor. Dividing rounding noise by a
    // tiny `sigma_3` then produces a `u_3` that is not orthogonal to the others,
    // `U` stops being orthonormal, and the result is not a rotation. Measured on
    // a 12-nt helical probe: the shortcut gives 1.3e-13 worst deviation from the
    // exact rotation against numpy's 1.4e-15, and on an exactly collinear
    // neighbourhood it degrades to 0.13. This route matches numpy's ~1e-15.
    let hrows: [Vec3; 3] = [h[0], h[1], h[2]];
    let ht = transpose(&h);
    let htrows: [Vec3; 3] = [ht[0], ht[1], ht[2]];
    let (vt, _sig) = crate::linalg::svd_right(&hrows);
    let (ut_rows, _sig_t) = crate::linalg::svd_right(&htrows);
    // Singular-vector signs are independent between the two decompositions, so
    // pair them: `u_kᵀ H v_k` must be `+sigma_k`. A degenerate direction leaves
    // this at ~0 and its sign genuinely free — that is the underdetermined case,
    // not an error.
    let mut u: Mat3 = [[0.0; 3]; 3];
    for k in 0..3 {
        let hv = mat_vec(&h, vt[k]);
        let s = if dot(ut_rows[k], hv) < 0.0 { -1.0 } else { 1.0 };
        for i in 0..3 {
            u[i][k] = s * ut_rows[k][i];
        }
    }
    // V with v_k in column k.
    let mut vmat: Mat3 = [[0.0; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            vmat[i][k] = vt[k][i];
        }
    }
    let ut = transpose(&u);
    let r = matmul(&vmat, &ut);
    if det(&r) < 0.0 {
        let mut vflip = vmat;
        for row in vflip.iter_mut() {
            row[2] = -row[2];
        }
        matmul(&vflip, &ut)
    } else {
        r
    }
}

/// Project onto principal axes, so a flat origami lies in the xy plane.
///
/// Python: `principal_frame`. `reference` supplies the frame when given;
/// otherwise `pos` is its own reference.
///
/// **The axis SIGNS are arbitrary and do not match numpy.** A singular vector is
/// defined only up to sign, LAPACK and this port's one-sided Jacobi resolve it
/// differently, and — unlike [`kabsch_rotation`], where the signs cancel — here
/// they reach the output. Two runs therefore agree up to a per-axis sign flip,
/// which is a reflection of the returned coordinates about a principal plane.
/// This is a **viewing transform**: no metric in [`check`] reads it, so the
/// ambiguity has no numerical consequence. A caller that needs a reproducible
/// sign must fix one itself (e.g. by orienting each axis toward a chosen atom).
#[must_use]
pub fn principal_frame(pos: &Positions, reference: Option<&Positions>) -> Positions {
    let refp = reference.unwrap_or(pos);
    let rrows: Vec<Vec3> = refp.rows().collect();
    let c = crate::linalg::mean(&rrows);
    let centred: Vec<Vec3> = rrows.iter().map(|&r| sub(r, c)).collect();
    let (vt, _sig) = crate::linalg::svd_right(&centred);
    // Python: `(pos - c) @ Vt.T`, whose row i is `[vt[0].d, vt[1].d, vt[2].d]`.
    let out: Vec<Vec3> = pos
        .rows()
        .map(|p| {
            let d = sub(p, c);
            [dot(vt[0], d), dot(vt[1], d), dot(vt[2], d)]
        })
        .collect();
    Positions::from_rows(&out)
}

/// One non-bonded contact: the two nucleotide indices and their distance in nm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Clash {
    /// Lower index.
    pub i: usize,
    /// Higher index.
    pub j: usize,
    /// Centre-to-centre distance, nm.
    pub d_nm: f64,
}

/// Non-bonded nucleotide pairs closer than `cutoff_nm`, sorted by distance.
///
/// Python: `clashes`. Excludes chain neighbours within `min_chain_sep`,
/// base-paired partners, and the immediate neighbourhood of a pair — the `d`,`e`
/// in `(-1, 0, 1)` double loop — which are legitimately close inside a duplex.
///
/// # Two implementation notes
///
/// * **`i + d` can be negative.** Python indexes a dict, so `bp.get(-1)` is a
///   miss; here the arithmetic is done in `isize` and an out-of-range key simply
///   fails to match. Reaching for `usize` would panic on `i = 0`.
/// * **Pair ORDER differs from SciPy and it does not matter here.**
///   `cKDTree.query_pairs(r, output_type="ndarray")` returns pairs in the tree's
///   own traversal order; [`crate::solve::neighbor::pairs_within`] returns them
///   sorted. Both are re-sorted by distance before returning, and every quantity
///   `check` reads from this list — the count under 0.45 nm and the minimum
///   distance — is order-independent. Only the tie-break between two contacts at
///   *exactly* equal distance could differ, since both sides sort stably.
#[must_use]
pub fn clashes_with(
    pos: &Positions,
    pairs: &[(usize, usize)],
    min_chain_sep: usize,
    cutoff_nm: f64,
) -> Vec<Clash> {
    let mut bp: HashMap<isize, isize> = HashMap::with_capacity(pairs.len() * 2);
    for &(i, j) in pairs {
        bp.insert(i as isize, j as isize);
        bp.insert(j as isize, i as isize);
    }
    let mut out: Vec<Clash> = Vec::new();
    for (i, j) in crate::solve::neighbor::pairs_within(pos, cutoff_nm) {
        let (i, j) = (i.min(j), i.max(j));
        if j - i < min_chain_sep {
            continue;
        }
        let (ii, jj) = (i as isize, j as isize);
        let paired = (-1isize..=1)
            .any(|d| (-1isize..=1).any(|e| bp.get(&(ii + d)).copied() == Some(jj + e)));
        if paired {
            continue;
        }
        // Python: `np.linalg.norm(pos[j] - pos[i])`.
        out.push(Clash {
            i,
            j,
            d_nm: crate::geom::norm(sub(pos.row(j), pos.row(i))),
        });
    }
    out.sort_by(|a, b| {
        a.d_nm
            .partial_cmp(&b.d_nm)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    out
}

/// [`clashes_with`] at Python's defaults ([`MIN_CHAIN_SEP`], [`CLASH_CUTOFF_NM`]).
#[must_use]
pub fn clashes(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<Clash> {
    clashes_with(pos, pairs, MIN_CHAIN_SEP, CLASH_CUTOFF_NM)
}

/// Per-stack change in rise per base pair, nm.
///
/// Python: `stack_rise_change`. Zero means the stack moved as a unit; nonzero
/// means it stretched or compressed along its own axis, which a real helix does
/// not do. Segments shorter than two base pairs contribute an exact 0.0, as
/// Python does — not a NaN, so they never count as disturbed.
///
/// The axis is [`crate::solve::junction::stack_axis`], **refitted separately in
/// each geometry**, which is what makes the quantity a change in rise rather than
/// a projection onto a stale direction.
#[must_use]
pub fn stack_rise_change(
    pos_built: &Positions,
    pos_relaxed: &Positions,
    segments: &[Vec<(usize, usize)>],
) -> Vec<f64> {
    let mut out = Vec::with_capacity(segments.len());
    for seg in segments {
        if seg.len() < 2 {
            out.push(0.0);
            continue;
        }
        let a0 = stack_axis(pos_built, seg);
        let a1 = stack_axis(pos_relaxed, seg);
        let mid = |p: &Positions, k: usize| -> Vec3 {
            let (i, j) = seg[k];
            let (a, b) = (p.row(i), p.row(j));
            [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ]
        };
        let n = seg.len();
        let r0 = dot(sub(mid(pos_built, n - 1), mid(pos_built, 0)), a0) / (n - 1) as f64;
        let r1 = dot(sub(mid(pos_relaxed, n - 1), mid(pos_relaxed, 0)), a1) / (n - 1) as f64;
        out.push((r1 - r0).abs());
    }
    out
}

/// Everything measured about one kissing loop.
///
/// Python spreads these across four parallel dicts; see the module docs for why
/// they are one record here. **Read `formed` together with `gap_ang` and
/// `twist_error_deg`** — `formed` is a register test, and a loop can close every
/// rung to 10.03 A and still read `false`.
#[derive(Debug, Clone, PartialEq)]
pub struct KlDetail {
    /// The loop's assignment key, e.g. `"0_3"`.
    pub key: String,
    /// Mean rung distance at the scored geometry, **Angstrom** (Python multiplies
    /// the nm mean by 10).
    pub gap_ang: f64,
    /// RMS twist-register deviation from the reference profile, degrees.
    pub twist_error_deg: f64,
    /// `twist_error_deg < twist_tol_deg`. A REGISTER test, not a distance test.
    pub formed: bool,
    /// True when the loop was already paired in the export; false when the solver
    /// had to close it. The two populations fail differently and must not be
    /// averaged — see [`RelaxationReport::kl_split`].
    pub was_closed: bool,
}

/// The counts behind [`RelaxationReport::kl_split`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KlSplit {
    /// Formed, among loops already paired in the export.
    pub pre_closed_formed: usize,
    /// Total already paired in the export.
    pub pre_closed_total: usize,
    /// Formed, among loops the solver had to close.
    pub travelled_formed: usize,
    /// Total the solver had to close.
    pub travelled_total: usize,
}

/// The outcome of one relaxation, scored against the as-built structure.
///
/// Python: `RelaxationReport`. All four headline metrics are fields, and there is
/// no constructor that produces a subset.
#[derive(Debug, Clone)]
pub struct RelaxationReport {
    /// Nucleotide count.
    pub n_nt: usize,
    /// Final energy, pN*nm.
    pub energy_final: f64,
    /// `termination == Converged`. **Not** "the solver returned" — a capped run
    /// is not converged.
    pub converged: bool,
    /// The three-outcome label.
    pub termination: Termination,
    /// Iterations taken.
    pub n_iter: usize,
    /// RMS displacement from the built structure after superposition, nm.
    pub rmsd_nm: f64,
    /// Largest single-nucleotide displacement after superposition, nm.
    pub max_disp_nm: f64,
    /// Shortest crossover edge at the scored geometry, Angstrom; NaN when the
    /// design has no `crossov`-class edge.
    ///
    /// NaN is the expected value on `Nanopore_8H_bKL`, whose 56 genuine
    /// crossovers all fall just under `CROSSOVER_THRESHOLD_OXU` — a reproduced
    /// upstream defect, not a porting gap (PORT_LOG.md, finding 1).
    pub crossover_min_ang: f64,
    /// Longest crossover edge, Angstrom; NaN under the same condition.
    pub crossover_max_ang: f64,
    /// Per-loop detail, in `case.kissing_loops` order.
    pub kl: Vec<KlDetail>,
    /// Number of helix segments.
    pub stacks_total: usize,
    /// Segments whose rise per base pair moved by more than `rise_tol_nm`.
    pub stacks_disturbed: usize,
    /// Largest per-stack rise change, nm; 0.0 when there are no segments.
    pub worst_rise_change_nm: f64,
    /// Per-stack rise change, parallel to `case.segments`. Not in Python's
    /// struct: an integer count that disagrees by one is a disagreement about a
    /// specific stack, and without this vector there is no way to say which.
    pub rise_change_nm: Vec<f64>,
    /// Non-bonded contacts closer than [`CLASH_HARD_NM`].
    pub n_clashes_045: usize,
    /// Closest non-bonded contact, nm; NaN when none is within
    /// [`CLASH_CUTOFF_NM`].
    pub closest_nonbonded_nm: f64,
    /// Every contact within [`CLASH_CUTOFF_NM`], sorted by distance. Not in
    /// Python's struct, for the same reason as `rise_change_nm`.
    pub clash_pairs: Vec<Clash>,
}

impl RelaxationReport {
    /// Loops whose register test passed.
    #[must_use]
    pub fn kl_formed_n(&self) -> usize {
        self.kl.iter().filter(|k| k.formed).count()
    }

    /// Loops scored.
    #[must_use]
    pub fn kl_total(&self) -> usize {
        self.kl.len()
    }

    /// Formed counts split by loop history.
    ///
    /// Python: `kl_split`, returning `(pre_ok, pre_n, trav_ok, trav_n)`. A loop
    /// already paired in the export and one the solver had to travel are
    /// different outcomes; reporting one number for both makes a good result read
    /// as a bad one — and on `6HBC_prog` the travelled loop's twist error is
    /// 80.707 deg against the body loops' 17.2-17.3, so their mean describes
    /// neither.
    #[must_use]
    pub fn kl_split(&self) -> KlSplit {
        let mut s = KlSplit {
            pre_closed_formed: 0,
            pre_closed_total: 0,
            travelled_formed: 0,
            travelled_total: 0,
        };
        for k in &self.kl {
            if k.was_closed {
                s.pre_closed_total += 1;
                s.pre_closed_formed += usize::from(k.formed);
            } else {
                s.travelled_total += 1;
                s.travelled_formed += usize::from(k.formed);
            }
        }
        s
    }

    /// Python's `kl_formed` dict.
    #[must_use]
    pub fn kl_formed_map(&self) -> HashMap<String, bool> {
        self.kl.iter().map(|k| (k.key.clone(), k.formed)).collect()
    }

    /// Python's `kl_distance_ang` dict.
    #[must_use]
    pub fn kl_distance_ang_map(&self) -> HashMap<String, f64> {
        self.kl.iter().map(|k| (k.key.clone(), k.gap_ang)).collect()
    }

    /// Python's `kl_twist_error_deg` dict.
    #[must_use]
    pub fn kl_twist_error_deg_map(&self) -> HashMap<String, f64> {
        self.kl
            .iter()
            .map(|k| (k.key.clone(), k.twist_error_deg))
            .collect()
    }

    /// Python's `kl_was_closed` dict.
    #[must_use]
    pub fn kl_was_closed_map(&self) -> HashMap<String, bool> {
        self.kl
            .iter()
            .map(|k| (k.key.clone(), k.was_closed))
            .collect()
    }

    /// One-line summary, in Python's `summary()` format.
    ///
    /// The label is spelled out — `PLATEAU AT CAP`, `ABNORMAL TERMINATION` —
    /// because "capped" read as "converged" is the specific misreading this
    /// module exists to prevent.
    #[must_use]
    pub fn summary(&self) -> String {
        let label = match self.termination {
            Termination::Converged => "converged",
            Termination::IterationCap => "PLATEAU AT CAP",
            Termination::Abnormal => "ABNORMAL TERMINATION",
        };
        let s = self.kl_split();
        format!(
            "{} nt | E {:.4} ({}, {} iter) | RMSD {:.3} nm | crossovers {:.2}-{:.2} A | \
             KLs formed {}/{} (pre {}/{}, travelled {}/{}) | stacks disturbed {}/{} | \
             clashes<0.45nm {}",
            self.n_nt,
            self.energy_final,
            label,
            self.n_iter,
            self.rmsd_nm,
            self.crossover_min_ang,
            self.crossover_max_ang,
            self.kl_formed_n(),
            self.kl_total(),
            s.pre_closed_formed,
            s.pre_closed_total,
            s.travelled_formed,
            s.travelled_total,
            self.stacks_disturbed,
            self.stacks_total,
            self.n_clashes_045
        )
    }
}

/// Tolerances [`check`] scores against. Python passes these as keyword arguments.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CheckOptions {
    /// Twist-register tolerance, degrees. Default [`TWIST_TOL_DEG`].
    pub twist_tol_deg: f64,
    /// Per-stack rise-change tolerance, nm. Default [`RISE_TOL_NM`].
    pub rise_tol_nm: f64,
}

impl Default for CheckOptions {
    fn default() -> Self {
        Self {
            twist_tol_deg: TWIST_TOL_DEG,
            rise_tol_nm: RISE_TOL_NM,
        }
    }
}

/// Assess a relaxation result against the as-built structure.
///
/// Python: `check`. `twist_reference` supplies a twist profile measured on a
/// closed KL in this design when one is available; `None` uses
/// [`KL_REFERENCE_TWIST_DEG`], as Python's default does.
///
/// The `termination` contract is the load-bearing part of the return value:
/// `'converged' | 'iteration_cap' | 'abnormal'`, and `converged` is true only for
/// the first. Two designs in the development series plateaued at the cap and
/// 600000 further iterations moved their energy by under 0.01 — so a capped run
/// is not necessarily unfinished, but it is not a gradient-converged minimum
/// either and must not be compared against one as though it were. An `abnormal`
/// result is suspect regardless of its energy.
#[must_use]
pub fn check(
    case: &RelaxationCase,
    result: &RelaxResult,
    twist_reference: Option<&[f64]>,
    opts: CheckOptions,
) -> RelaxationReport {
    let pos_b = &case.pos_built;
    let pos_r = &result.pos;

    let aligned = kabsch_align(pos_r, pos_b);
    let disp: Vec<f64> = (0..pos_b.len())
        .map(|i| crate::geom::norm(sub(aligned.row(i), pos_b.row(i))))
        .collect();

    // Crossover edge lengths at the scored geometry, Angstrom.
    let mut cx_min = f64::INFINITY;
    let mut cx_max = f64::NEG_INFINITY;
    let mut any_cx = false;
    for (&(a, b), &cls) in case.edges.iter().zip(case.edge_class.iter()) {
        if cls == EdgeClass::Crossov {
            let l = pos_r.dist(a, b);
            any_cx = true;
            cx_min = cx_min.min(l);
            cx_max = cx_max.max(l);
        }
    }
    let (cx_min, cx_max) = if any_cx {
        (cx_min * 10.0, cx_max * 10.0)
    } else {
        (f64::NAN, f64::NAN)
    };

    let reference = twist_reference.unwrap_or(&KL_REFERENCE_TWIST_DEG);
    let kl: Vec<KlDetail> = case
        .kissing_loops
        .iter()
        .map(|loop_| {
            // Python: `np.mean([...])` — sum in pair order, then divide.
            let sum: f64 = loop_
                .pairs
                .iter()
                .map(|&(i, j)| crate::geom::norm(sub(pos_r.row(j), pos_r.row(i))))
                .sum();
            let d = sum / loop_.pairs.len() as f64;
            let err = twist_error_with(pos_r, &loop_.pairs, reference);
            // Was this loop ALREADY paired in the export, or did the solver have
            // to close it? The WORST rung, never the mean — see
            // `KL_WAS_CLOSED_MAX_NM`.
            let worst = loop_
                .pairs
                .iter()
                .map(|&(i, j)| crate::geom::norm(sub(pos_b.row(i), pos_b.row(j))))
                .fold(f64::NEG_INFINITY, f64::max);
            KlDetail {
                key: loop_.key.clone(),
                gap_ang: d * 10.0,
                twist_error_deg: err,
                formed: err < opts.twist_tol_deg,
                was_closed: worst <= KL_WAS_CLOSED_MAX_NM,
            }
        })
        .collect();

    let rise = stack_rise_change(pos_b, pos_r, &case.segments);
    let cl = clashes(pos_r, &case.pairs);
    let n_hard = cl.iter().filter(|c| c.d_nm < CLASH_HARD_NM).count();

    let mean_sq: f64 = disp.iter().map(|d| d * d).sum::<f64>() / disp.len() as f64;

    RelaxationReport {
        n_nt: pos_b.len(),
        energy_final: result.energy,
        converged: result.termination == Termination::Converged,
        termination: result.termination,
        n_iter: result.n_iter,
        rmsd_nm: mean_sq.sqrt(),
        max_disp_nm: disp.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        crossover_min_ang: cx_min,
        crossover_max_ang: cx_max,
        kl,
        stacks_total: case.segments.len(),
        stacks_disturbed: rise.iter().filter(|&&r| r > opts.rise_tol_nm).count(),
        worst_rise_change_nm: if rise.is_empty() {
            0.0
        } else {
            rise.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        },
        rise_change_nm: rise,
        n_clashes_045: n_hard,
        closest_nonbonded_nm: cl.first().map_or(f64::NAN, |c| c.d_nm),
        clash_pairs: cl,
    }
}

/// Did the solver stop because it ran out of iterations?
///
/// Python: `hit_iteration_cap`. Read from L-BFGS-B's own termination message
/// rather than by comparing `n_iter` against a cap the result does not record — a
/// comparison against an *assumed* cap silently reports every run as converged,
/// which is how a capped plateau got presented as a minimum during development.
#[must_use]
pub fn hit_iteration_cap(message: &str) -> bool {
    let m = message.to_uppercase();
    m.contains("ITERATION") && m.contains("LIMIT")
}

/// Classify how a solve ended: `converged`, `iteration_cap` or `abnormal`.
///
/// Python: `termination`. The decision logic lives in
/// [`Termination::classify`] (ported by the Phase-0 track alongside
/// [`RelaxationCase`]); this is the message-parsing front end Python's function
/// wraps around it, so a caller holding only a raw L-BFGS-B message can classify
/// without duplicating the cap grep.
#[must_use]
pub fn termination(message: &str, ok: bool, grad_norm: Option<f64>) -> Termination {
    Termination::classify(hit_iteration_cap(message), message, ok, grad_norm)
}

/// Per-nucleotide rotation carrying the built neighbourhood onto the new one.
///
/// Python: `local_rotations`. Each nucleotide's rotation is the Kabsch fit over a
/// local neighbourhood — itself, `window` backbone neighbours either side, and
/// its base-pair partner's equivalent window — so a nucleotide inside a body that
/// merely rotated recovers that body's rotation exactly, while one inside a helix
/// that bent recovers the local part of the bend. Fewer than three neighbours
/// falls back to the identity.
///
/// This exists because the orientation vectors in an oxDNA configuration are not
/// derivable from backbone-site positions alone, but they DO transform with the
/// local frame; a solver that moves positions must rotate them to match.
/// [`crate::io::write_config::write_configuration`] is the consumer.
#[must_use]
pub fn local_rotations(
    pos_built: &Positions,
    pos_new: &Positions,
    pairs: &[(usize, usize)],
    window: usize,
) -> Vec<Mat3> {
    let n = pos_built.len();
    let mut partner: HashMap<usize, usize> = HashMap::with_capacity(pairs.len() * 2);
    for &(a, b) in pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }
    const EYE: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut out = vec![EYE; n];
    let mut idx: Vec<usize> = Vec::with_capacity(4 * window + 2);
    for i in 0..n {
        idx.clear();
        idx.extend(i.saturating_sub(window)..n.min(i + window + 1));
        if let Some(&q) = partner.get(&i) {
            idx.extend(q.saturating_sub(window)..n.min(q + window + 1));
        }
        // Python: `sorted(set(idx))`.
        idx.sort_unstable();
        idx.dedup();
        if idx.len() < 3 {
            continue;
        }
        let a: Vec<Vec3> = idx.iter().map(|&k| pos_built.row(k)).collect();
        let b: Vec<Vec3> = idx.iter().map(|&k| pos_new.row(k)).collect();
        let ca = crate::linalg::mean(&a);
        let cb = crate::linalg::mean(&b);
        let ac: Vec<Vec3> = a.iter().map(|&v| sub(v, ca)).collect();
        let bc: Vec<Vec3> = b.iter().map(|&v| sub(v, cb)).collect();
        // Python builds `(U diag(1,1,d) Vt).T` from `svd(A.T @ B)`, which is
        // exactly the Kabsch rotation taking A onto B — see `kabsch_rotation`.
        out[i] = kabsch_rotation(&ac, &bc);
    }
    out
}

/// Signed volume of the first four domain centroids. **UNRELIABLE.**
///
/// Python: `domain_chirality`, whose docstring withdraws the reading it was
/// written to support. Do not gate anything on the sign without first checking
/// that the centroids are not coplanar: on the triangle `s3/s1` of the centroid
/// cloud is 0.055-0.145 and the determinant normalised by the edge lengths is
/// 0.01-0.10, so the sign is dominated by noise. Superposing the centroids with
/// and without reflection gave IDENTICAL RMSD (31.29 vs 31.29 nm), which cannot
/// happen for a genuinely mirrored arrangement.
///
/// Use [`kl_antiparallel`] instead to detect a loop closed in the wrong
/// orientation. Returns NaN with fewer than four domains; the magnitude is a
/// volume in nm^3 and means nothing on its own.
#[must_use]
pub fn domain_chirality(pos: &Positions, domains: &[Vec<usize>]) -> f64 {
    if domains.len() < 4 {
        return f64::NAN;
    }
    let c: Vec<Vec3> = domains[..4]
        .iter()
        .map(|idx| {
            let rows: Vec<Vec3> = idx.iter().map(|&k| pos.row(k)).collect();
            crate::linalg::mean(&rows)
        })
        .collect();
    let m: Mat3 = [sub(c[1], c[0]), sub(c[2], c[0]), sub(c[3], c[0])];
    det(&m)
}

/// Dot product of the two loop halves' axes. A formed KL is near **-1**.
///
/// Python: `kl_antiparallel`. Distance alone cannot see a loop that has closed in
/// the wrong orientation: on the triangle a KL sat at 10 A — on target — with its
/// halves PARALLEL at +0.99. Pair this with the gap when scoring.
///
/// # The sign convention, which had to be fixed once already
///
/// `np.linalg.svd(...)[2][0]` returns a singular vector whose sign is arbitrary,
/// so the raw dot product of two of them is meaningless: on 6HBC it read -0.8044
/// for KL `0_1` and +0.8044 for three geometrically identical loops, and merely
/// reversing the point order flipped it. Each vector is therefore oriented along
/// its own strand's **5'->3' index direction**, which is well defined — and that
/// means increasing NUCLEOTIDE INDEX, not increasing position in the pair list. A
/// KL's pair list runs `(a, b)` with `a` ascending and `b` DESCENDING, so
/// orienting both by list position points them the same way by construction and
/// every loop reads parallel (measured: +0.8044 on all five 6HBC loops).
///
/// This fits a line through ONE STRAND's backbone, which is **not** a helix axis —
/// a single strand spirals around the duplex axis. Acceptable here and only here,
/// because the quantity wanted is the two strands' *relative* orientation and both
/// are fitted identically, so the spiral is common-mode. Do not reuse it to obtain
/// an axis.
#[must_use]
pub fn kl_antiparallel(pos: &Positions, kl_pairs: &[(usize, usize)]) -> f64 {
    let a: Vec<usize> = kl_pairs.iter().map(|&(i, _)| i).collect();
    let b: Vec<usize> = kl_pairs.iter().map(|&(_, j)| j).collect();
    let oriented = |idx: &[usize]| -> Vec3 {
        let rows: Vec<Vec3> = idx.iter().map(|&k| pos.row(k)).collect();
        let centre = crate::linalg::mean(&rows);
        let centred: Vec<Vec3> = rows.iter().map(|&r| sub(r, centre)).collect();
        let (vt, _) = crate::linalg::svd_right(&centred);
        let v = vt[0];
        // `np.argsort` on the index list, then last-minus-first: the 5'->3' run.
        let mut order: Vec<usize> = (0..idx.len()).collect();
        order.sort_by_key(|&k| idx[k]);
        let run = sub(rows[order[order.len() - 1]], rows[order[0]]);
        if dot(v, run) < 0.0 {
            [-v[0], -v[1], -v[2]]
        } else {
            v
        }
    };
    dot(oriented(&a), oriented(&b))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pos(rows: &[[f64; 3]]) -> Positions {
        Positions::from_rows(rows)
    }

    #[test]
    fn kabsch_align_recovers_a_pure_rotation_exactly() {
        // A 90 deg rotation about z, applied to a non-symmetric point set.
        let target = pos(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.3, 0.4, 1.7],
        ]);
        let rot: Vec<Vec3> = target.rows().map(|p| [-p[1], p[0], p[2]]).collect();
        let mobile = Positions::from_rows(&rot);
        let back = kabsch_align(&mobile, &target);
        for i in 0..target.len() {
            let d = crate::geom::norm(sub(back.row(i), target.row(i)));
            assert!(d < 1e-14, "vertex {i} off by {d}");
        }
    }

    #[test]
    fn kabsch_align_never_reflects() {
        // A mirrored copy cannot be superposed by a proper rotation, so the fit
        // must leave residual rather than silently flipping handedness. Without
        // the determinant correction this returns RMSD 0.
        let target = pos(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]);
        let mir: Vec<Vec3> = target.rows().map(|p| [p[0], p[1], -p[2]]).collect();
        let back = kabsch_align(&Positions::from_rows(&mir), &target);
        let worst = (0..target.len())
            .map(|i| crate::geom::norm(sub(back.row(i), target.row(i))))
            .fold(0.0, f64::max);
        assert!(
            worst > 0.1,
            "a reflection was accepted as a rotation ({worst})"
        );
    }

    #[test]
    fn principal_frame_is_an_isometry_of_the_input() {
        // The axis signs are arbitrary (see the doc comment), so what is asserted
        // is the property that does not depend on them: every pairwise distance
        // survives, and the output is centred.
        let p = pos(&[
            [1.0, 0.0, 0.2],
            [2.0, 0.1, -0.3],
            [3.0, -0.2, 0.1],
            [4.0, 0.3, 0.0],
        ]);
        let q = principal_frame(&p, None);
        for i in 0..p.len() {
            for j in 0..p.len() {
                let a = crate::geom::norm(sub(p.row(i), p.row(j)));
                let b = crate::geom::norm(sub(q.row(i), q.row(j)));
                assert!((a - b).abs() < 1e-12, "distance {i}-{j}: {a} vs {b}");
            }
        }
        let rows: Vec<Vec3> = q.rows().collect();
        let c = crate::linalg::mean(&rows);
        assert!(crate::geom::norm(c) < 1e-12);
        // The spread must be ordered: the long axis first.
        let var = |k: usize| rows.iter().map(|r| r[k] * r[k]).sum::<f64>();
        assert!(var(0) >= var(1) && var(1) >= var(2));
    }

    #[test]
    fn clashes_excludes_chain_neighbours_pairs_and_their_neighbourhood() {
        // 0..3 sit on top of each other; 20 sits on 0. Chain separation excludes
        // the first group, the pair map excludes (0, 20).
        let mut rows = vec![[0.0f64, 0.0, 0.0]; 30];
        for (k, r) in rows.iter_mut().enumerate() {
            *r = [k as f64 * 5.0, 0.0, 0.0];
        }
        rows[1] = [0.1, 0.0, 0.0]; // within 12 of vertex 0 -> excluded
        rows[20] = [0.2, 0.0, 0.0]; // paired with 0 -> excluded
        rows[25] = [0.3, 0.0, 0.0]; // genuine clash with 0
        let p = Positions::from_rows(&rows);
        let cl = clashes(&p, &[(0, 20)]);
        let keys: Vec<(usize, usize)> = cl.iter().map(|c| (c.i, c.j)).collect();
        assert!(!keys.contains(&(0, 1)), "chain neighbour reported");
        assert!(!keys.contains(&(0, 20)), "base pair reported");
        assert!(keys.contains(&(0, 25)), "genuine clash missed: {keys:?}");
        // Sorted by distance, ascending.
        for w in cl.windows(2) {
            assert!(w[0].d_nm <= w[1].d_nm);
        }
    }

    #[test]
    fn the_pair_neighbourhood_exclusion_reaches_one_step_either_side() {
        // Python's `any(bp.get(i+d) == j+e for d in (-1,0,1) for e in (-1,0,1))`
        // excludes (i+1, j-1) as well as (i, j): inside a duplex those are
        // legitimately close. Vertex 0's pair is 20, so (1, 19) must be excluded.
        let mut rows = vec![[0.0f64, 0.0, 0.0]; 30];
        for (k, r) in rows.iter_mut().enumerate() {
            *r = [k as f64 * 5.0, 0.0, 0.0];
        }
        rows[1] = [0.0, 0.0, 0.0];
        rows[19] = [0.2, 0.0, 0.0];
        let p = Positions::from_rows(&rows);
        let cl = clashes(&p, &[(0, 20)]);
        assert!(
            !cl.iter().any(|c| (c.i, c.j) == (1, 19)),
            "the diagonal neighbour of a base pair was reported as a clash"
        );
    }

    #[test]
    fn a_negative_neighbour_key_does_not_panic() {
        // `i + d` with d = -1 at i = 0 is -1 in Python (a dict miss). usize would
        // panic here; the port does the arithmetic in isize.
        let p = pos(&[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]]);
        let _ = clashes(&p, &[(0, 1)]);
    }

    #[test]
    fn stack_rise_change_is_zero_for_a_rigid_motion() {
        // A stack translated and rotated as a unit has not stretched.
        let seg: Vec<(usize, usize)> = (0..8).map(|k| (k, 8 + k)).collect();
        let mut rows = Vec::new();
        for k in 0..8 {
            rows.push([0.5, 0.0, 0.281 * k as f64]);
        }
        for k in 0..8 {
            rows.push([-0.5, 0.0, 0.281 * k as f64]);
        }
        let built = Positions::from_rows(&rows);
        // 90 deg about z, then translate.
        let moved: Vec<Vec3> = built
            .rows()
            .map(|p| [-p[1] + 3.0, p[0] - 1.0, p[2] + 0.5])
            .collect();
        let r = stack_rise_change(&built, &Positions::from_rows(&moved), &[seg]);
        assert_eq!(r.len(), 1);
        assert!(
            r[0] < 1e-12,
            "rigid motion reported a rise change of {}",
            r[0]
        );
    }

    #[test]
    fn a_short_segment_contributes_an_exact_zero_not_a_nan() {
        // Python appends 0.0 for len(seg) < 2. A NaN here would make
        // `stacks_disturbed` depend on the comparison's NaN semantics.
        let p = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let r = stack_rise_change(&p, &p, &[vec![(0, 1)]]);
        assert_eq!(r, vec![0.0]);
    }

    #[test]
    fn hit_iteration_cap_needs_both_words() {
        assert!(hit_iteration_cap(
            "STOP: TOTAL NO. of ITERATIONS REACHED LIMIT"
        ));
        assert!(!hit_iteration_cap("ABNORMAL_TERMINATION_IN_LNSRCH"));
        // The specific miss the Python docstring records: an abnormal exit after
        // 0 iterations has no ITERATION LIMIT text, so a cap-only test called it
        // converged.
        assert!(!hit_iteration_cap("ABNORMAL: "));
        assert!(!hit_iteration_cap("CONVERGENCE: REL_REDUCTION_OF_F"));
    }

    #[test]
    fn termination_routes_through_the_three_outcome_contract() {
        assert_eq!(
            termination("STOP: TOTAL NO. of ITERATIONS REACHED LIMIT", true, None),
            Termination::IterationCap
        );
        assert_eq!(
            termination("ABNORMAL_TERMINATION_IN_LNSRCH", true, Some(1.0)),
            Termination::Abnormal
        );
        // abnormal + stationary gradient = converged (the origami_plus2 case).
        assert_eq!(
            termination("ABNORMAL: ", true, Some(2.2e-8)),
            Termination::Converged
        );
        assert_eq!(
            termination("CONVERGENCE: NORM_OF_PROJECTED_GRADIENT", true, Some(1.0)),
            Termination::Converged
        );
    }

    #[test]
    fn local_rotations_recovers_a_rigid_bodys_rotation_everywhere() {
        // A HELICAL backbone, not a straight one. On a straight neighbourhood the
        // problem is genuinely underdetermined — `A.T @ B` has rank 1 (verified
        // in numpy), so rotation about the line is a free parameter and Python
        // and this port pick different members of the same valid family. Real
        // input is never collinear; a nucleotide backbone spirals. Asserting the
        // straight case would be asserting an arbitrary tie-break.
        let n = 12;
        let rows: Vec<Vec3> = (0..n)
            .map(|k| {
                let t = k as f64 * 0.6;
                [t.cos(), t.sin(), 0.281 * k as f64]
            })
            .collect();
        let built = Positions::from_rows(&rows);
        // 30 deg about z.
        let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
        let moved: Vec<Vec3> = rows
            .iter()
            .map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]])
            .collect();
        let r = local_rotations(&built, &Positions::from_rows(&moved), &[], 2);
        let expect: Mat3 = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        // Python's worst deviation on this input is 1.43e-15; the port is held to
        // the same order rather than to a comfortable margin.
        for (k, m) in r.iter().enumerate() {
            for i in 0..3 {
                for j in 0..3 {
                    assert!(
                        (m[i][j] - expect[i][j]).abs() < 1e-13,
                        "vertex {k} entry ({i},{j}): {} vs {}",
                        m[i][j],
                        expect[i][j]
                    );
                }
            }
        }
    }

    #[test]
    fn a_rank_deficient_neighbourhood_still_returns_a_proper_rotation() {
        // Collinear points: `A.T @ B` is rank 1 and the rotation about the line is
        // undetermined. Whatever is returned must at least be a proper rotation —
        // `write_configuration` applies it to orientation vectors, and a
        // reflection or a non-orthogonal matrix there produces a left-handed
        // nucleotide frame that oxView draws wrong.
        let n = 8;
        let rows: Vec<Vec3> = (0..n).map(|k| [k as f64 * 0.7, 0.0, 0.0]).collect();
        let built = Positions::from_rows(&rows);
        let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
        let moved: Vec<Vec3> = rows
            .iter()
            .map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]])
            .collect();
        for (k, m) in local_rotations(&built, &Positions::from_rows(&moved), &[], 2)
            .iter()
            .enumerate()
        {
            assert!(
                (det(m) - 1.0).abs() < 1e-12,
                "vertex {k} determinant {}",
                det(m)
            );
            let mtm = matmul(&transpose(m), m);
            for i in 0..3 {
                for j in 0..3 {
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!(
                        (mtm[i][j] - want).abs() < 1e-12,
                        "vertex {k} not orthogonal"
                    );
                }
            }
            // And it must still carry the line onto its image, which IS determined.
            let v = mat_vec(m, [1.0, 0.0, 0.0]);
            assert!(
                (v[0] - c).abs() < 1e-9 && (v[1] - s).abs() < 1e-9,
                "vertex {k}: {v:?}"
            );
        }
    }

    #[test]
    fn local_rotations_falls_back_to_the_identity_with_too_few_neighbours() {
        // Two vertices, window 2: the neighbourhood has 2 members, below Python's
        // `len(idx) < 3` floor.
        let p = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let q = pos(&[[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
        let r = local_rotations(&p, &q, &[], 2);
        for m in &r {
            assert_eq!(*m, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        }
    }

    #[test]
    fn kl_antiparallel_reads_minus_one_for_two_opposed_strands() {
        // Two straight strands running in opposite index directions, 1 nm apart.
        // The pair list runs (a ascending, b descending), as a real KL's does.
        let mut rows = Vec::new();
        for k in 0..6 {
            rows.push([k as f64 * 0.6, 0.0, 0.0]);
        }
        for k in 0..6 {
            rows.push([k as f64 * 0.6, 1.0, 0.0]);
        }
        let p = Positions::from_rows(&rows);
        let pairs: Vec<(usize, usize)> = (0..6).map(|k| (k, 11 - k)).collect();
        let v = kl_antiparallel(&p, &pairs);
        assert!((v - 1.0).abs() < 1e-9, "co-directional strands read {v}");

        // Now reverse the second strand's coordinates so its 5'->3' run opposes
        // the first: the metric must read -1.
        let mut rows2 = rows.clone();
        for k in 0..6 {
            rows2[6 + k] = [(5 - k) as f64 * 0.6, 1.0, 0.0];
        }
        let v2 = kl_antiparallel(&Positions::from_rows(&rows2), &pairs);
        assert!((v2 + 1.0).abs() < 1e-9, "opposed strands read {v2}");
    }

    #[test]
    fn kl_antiparallel_orients_by_index_not_by_list_position() {
        // The measured Python defect: orienting both halves by list position makes
        // every loop read parallel. Reversing the PAIR LIST must not change the
        // answer, because both halves are oriented by nucleotide index.
        let mut rows = Vec::new();
        for k in 0..6 {
            rows.push([k as f64 * 0.6, 0.0, 0.0]);
        }
        for k in 0..6 {
            rows.push([(5 - k) as f64 * 0.6, 1.0, 0.0]);
        }
        let p = Positions::from_rows(&rows);
        let pairs: Vec<(usize, usize)> = (0..6).map(|k| (k, 11 - k)).collect();
        let mut rev = pairs.clone();
        rev.reverse();
        let a = kl_antiparallel(&p, &pairs);
        let b = kl_antiparallel(&p, &rev);
        assert!(
            (a - b).abs() < 1e-12,
            "list order changed the answer: {a} vs {b}"
        );
    }

    #[test]
    fn domain_chirality_is_nan_below_four_domains() {
        let p = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
        let d = domain_chirality(&p, &[vec![0], vec![1], vec![2]]);
        assert!(d.is_nan());
    }

    #[test]
    fn domain_chirality_is_the_signed_tetrahedron_volume() {
        let p = pos(&[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [0.0, 0.0, 4.0],
        ]);
        let d = domain_chirality(&p, &[vec![0], vec![1], vec![2], vec![3]]);
        assert!((d - 24.0).abs() < 1e-12, "{d}");
    }
}
