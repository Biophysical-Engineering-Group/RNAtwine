//! Residue placement: helical stacks, hairpins, linkers, short paired runs.
//!
//! These passes run in a fixed order inside [`crate::export::export`] and each
//! is allowed to claim only nucleotides no earlier pass took.

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::analysis::helixfit::kabsch;
use rnatwine_core::geom::Positions;
use rnatwine_core::geom::{dist, dot, norm, sub, Vec3};
use rnatwine_core::linalg::{cross, mat_vec, normalized, Mat3};
use rnatwine_core::model::bending as bnd;
use rnatwine_core::model::build::RelaxationCase;

use crate::duplex::build_duplex;
use crate::error::Result;
use crate::la::{matmul3, rotvec_to_matrix, xform};
use crate::residues::{
    atom, is_sugar, lib_base, monomer_primed, prime, set_atom, unprime, uses_asterisk, Residue,
};

/// Placed atoms, nucleotide index -> residue.
pub type Placed = BTreeMap<usize, Residue>;

/// Ideal O3'(i)-P(i+1) bond, Angstrom.
///
/// The acceptance test for any exported chain.
pub const O3P_IDEAL_ANG: f64 = 1.60;

/// Longest stack, in base pairs, that [`crate::export::export`] fits as ONE bent arc.
///
/// Above this it's cut into `ceil(len / 11)` pieces; a single arc can't follow a bend past that, and the grid search fails **silently** otherwise.
pub const STACK_ARC_MAX_BP: usize = 11;

/// A hairpin motif whose placed C1' sites land further than this from the relaxed coordinates is rejected.
///
/// 8.0 Å catches wrong-side-of-closing-pair placements only; good hairpins can sit 5-6 Å away, so don't lower this to "tighten" the export.
pub const HAIRPIN_MAX_SITE_DEV_ANG: f64 = 8.0;

/// How far, in nucleotide index, to look for a donor stack when orienting a
/// short paired run.
pub const SHORT_RUN_DONOR_WINDOW: usize = 4;

/// Hairpin-loop motif chain, by loop length.
///
/// Chain T is `AGAAAU` (GNRA tetraloop), chain U is `AUUCGU` (UUCG); each includes its closing base pair.
#[must_use]
pub fn loop_motif_chain(n: usize) -> Option<char> {
    match n {
        4 => Some('T'),
        _ => None,
    }
}

/// The bend magnitudes [`stack_atoms`] grid-searches.
pub const BEND_GRID: [f64; 6] = [0.0, 5.0, 10.0, 20.0, 30.0, 45.0];

/// The bend phases.
pub const PHASE_GRID: [f64; 8] = [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0];

/// `min_frac` handed to `apply_bend`.
pub const BEND_MIN_FRAC: f64 = 0.5;

/// Longest piece [`stack_pieces`] emits, bp.
///
/// A piece is one PLANAR arc, so one spanning more than a helical turn collects
/// ideal-vs-relaxed twist mismatch no bend can absorb. Equal to
/// [`STACK_ARC_MAX_BP`], which makes a straight stack split into the same pieces
/// the legacy equal-length rule gives it.
pub const STACK_PIECE_MAX_BP: usize = STACK_ARC_MAX_BP;

/// Shortest piece [`stack_pieces`] emits, bp.
///
/// Below four pairs a piece's own C1' cloud no longer pins a bend direction. No
/// piece is dropped for being short, unlike the legacy split.
pub const STACK_PIECE_MIN_BP: usize = 4;

/// Local axis direction change, degrees, at which a stack is a DISCONTINUITY.
///
/// Measured with [`screw_kink_profile`], which reads three base pairs either
/// side. A continuous A-form chain redirects its axis by at most the turning
/// budget spread over several pairs, so a change this large at a single pair is
/// not curvature the chain can follow — on the reference set the joins the fit
/// was forced to break carry 41.5 deg median (max 62.8) here, against 4.0 deg
/// at the joins it kept. 20 degrees sits in that gap, an order of magnitude
/// above the kept-join median.
pub const STACK_KINK_BREAK_DEG: f64 = 20.0;

/// Coarse-axis turning one piece may carry, degrees.
///
/// A planar arc follows a space curve only while the osculating plane holds
/// still, and that plane rotates with the turning; 22.5 deg is half the
/// 45-degree plane rotation past which no single arc can follow the axis.
pub const STACK_PIECE_TURN_BUDGET_DEG: f64 = 22.5;

/// Window of the one-turn average applied to the pair-midpoint trace, bp.
///
/// Raw pair midpoints spiral about the helix axis, so a tangent taken from them
/// measures the spiral and not the bend.
pub const STACK_TURN_WINDOW_BP: usize = 11;

/// Headroom between a piece's tightest arc radius and its cloud radius.
///
/// Read it as inner-face compression. Bending a solid body onto an arc of local
/// radius `R` scales the step of a fibre at radial offset `r` by `(R - r) / R`,
/// so a margin of `R / r_max = 1.25` already squeezes the extreme fibre's
/// backbone step to a fifth of its straight length; at 1.0 that fibre lands on
/// the centre of curvature and the piece folds through itself. Measured against
/// the fold — the first bend at which two atoms three or more pairs apart come
/// within 3 A — this bound sits at 0.6 to 0.9 of the folding bend
/// (`the_bend_bound_is_below_the_fold`). It is deliberately the binding limit
/// rather than a safety net: see `docs/pdb_export.md` for what it costs.
pub const BEND_TUBE_MARGIN: f64 = 1.25;

/// Total bend no piece may exceed whatever its length, degrees.
pub const BEND_ARC_CAP_DEG: f64 = 120.0;

/// Radians per unit on the chained fit's rigid rotation parameters.
///
/// The four `CHAIN_*_SCALE` values put one Powell unit at roughly one Angstrom
/// of cloud motion, which is the scale its initial bracket assumes.
pub const CHAIN_ROT_SCALE_RAD: f64 = 0.01;

/// Angstrom per unit on the chained fit's rigid translation parameters.
pub const CHAIN_TRANS_SCALE_ANG: f64 = 1.0;

/// Degrees per unit on a piece's bend parameter.
pub const CHAIN_BEND_SCALE_DEG: f64 = 1.0;

/// Degrees per unit on a piece's phase parameter.
pub const CHAIN_PHASE_SCALE_DEG: f64 = 5.0;

/// Powell `xtol` for the chained fit, in parameter units.
pub const CHAIN_XTOL: f64 = 1e-3;

/// Powell `ftol` for the chained fit; the objective is an rmsd in Angstrom.
pub const CHAIN_FTOL: f64 = 1e-6;

/// Powell evaluation cap for the chained fit, per parameter.
pub const CHAIN_MAXFEV_PER_PARAM: usize = 400;

/// Objective penalty per degree a piece's bend runs past its bound, Angstrom.
///
/// The bend is CLAMPED to the bound as well, so the penalty only stops Powell
/// exploring a flat region it cannot profit from.
pub const CHAIN_BOUND_PENALTY_ANG_PER_DEG: f64 = 1.0;

/// C1' rmsd, Angstrom, above which a chained body BREAKS at its middle join.
///
/// A chain of ideal A-form pieces has a FIXED arc length of `RISE_ANG` per base
/// pair, so it cannot cover a coarse trace that asks for more. The obstruction
/// is the ACCUMULATED excess, [`StackChainFit::arc_excess_ang`], which reaches
/// +11.7 A across a 35-bp stack on the reference set. The local step rise itself
/// is A-form at the median in every design ([`StackChainFit::screw_rise_med`],
/// 2.78-2.85 A per design; the per-stack 90th percentile has a median of
/// 2.91-3.07 per design and a per-design largest value of 3.31 to 4.26, and the
/// largest single step anywhere is 4.29) while the 7PTQ deposit gives median
/// 2.66 / max 4.51 by the same measure, so this is not a stretch at any one
/// step — it is the accumulation over a long stack. Forcing
/// one chain across it puts the far end tens of Angstrom from its sites: a helix
/// in the wrong place, which is a worse export than a tear at a join. So a body
/// that misses by more than this splits in half and each half is chained on its
/// own free placement, recursively, down to single pieces. Every join inside a
/// body stays continuous, only the breaks the trace forces are paid for, and
/// [`StackChainFit::n_bodies`] counts them.
///
/// [`StackChainFit::rms_one_body`] records the unbroken fit's residual, so every
/// break is auditable against the threshold it tripped. Most trip it by a wide
/// margin (4.0 to 27.4 A across the ten widest on the reference set, the 27.4
/// being a 31-bp stack); two 13-bp stacks land at 3.002
/// and 3.009 A, so two of the 24 breaks there are decided at the margin. This is
/// NOT a tolerance to widen to make those two disappear: a stack that trips it
/// is a coarse-geometry finding, not an exporter one.
pub const CHAIN_REJECT_RMS_ANG: f64 = 3.0;

/// Objective value returned when `apply_bend` fails inside the minimisation.
///
/// The error is kept and raised after Powell returns; this value only keeps the
/// search finite until then.
const CHAIN_FAIL_OBJ: f64 = 1.0e9;

/// One backbone step that crosses a piece boundary inside a chained stack.
///
/// Emitted so the claim "no in-stack defect sits at a continuous join" is
/// checkable against the exported PDB rather than asserted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StackJoin {
    /// The 5' nucleotide of the step, i.e. the one holding the O3'.
    pub nt5: usize,
    /// The chain broke here, so the step is a free rigid join like every join on
    /// the legacy path. `false` means the step is continuous by construction.
    pub broke: bool,
    /// Angle between the local screw axes either side of the join, degrees
    /// ([`screw_kink_deg`]); 0.0 when the join is too near a stack end to
    /// measure. A kink test on local geometry, not on a windowed trace.
    pub kink_deg: f64,
    /// Local screw rise at the join's own step, Angstrom; 0.0 when unmeasurable.
    pub screw_rise_ang: f64,
}

/// What [`stack_atoms`] measured while fitting one helical piece.
///
/// `rms_bent` means different things on the two paths: under [`stack_atoms`] the
/// piece had its own free superposition, so it is a best-case per-piece number;
/// under [`stack_chain`] the piece is pinned to its neighbours, so it is the
/// deviation the whole-stack fit actually leaves there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StackFit {
    /// Base pairs in the piece.
    pub n_bp: usize,
    /// C1' RMSD of the STRAIGHT duplex against the relaxed sites.
    pub rms_straight: f64,
    /// C1' RMSD after the best bend.
    pub rms_bent: f64,
    /// Chosen total bend, degrees.
    pub bend_deg: f64,
    /// Chosen bend phase, degrees.
    pub phase_deg: f64,
}

/// What [`stack_chain`] measured while fitting one whole helical stack.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StackChainFit {
    /// Base pairs in the stack.
    pub n_bp: usize,
    /// Pieces [`stack_pieces`] cut it into.
    pub n_pieces: usize,
    /// Total turning of the coarse axis across the stack, degrees.
    pub turn_deg: f64,
    /// Median local screw rise over the stack's steps, Angstrom
    /// ([`screw_steps`]). This replaced a one-turn windowed-chord estimate,
    /// which was not local — one anomalous step inflated every window
    /// containing it — and was a single sample on a 12-pair stack.
    pub screw_rise_med: f64,
    /// 90th percentile of the local screw rise, Angstrom.
    pub screw_rise_p90: f64,
    /// Largest local screw rise, Angstrom.
    pub screw_rise_max: f64,
    /// `sum_steps(screw rise - RISE_ANG)`, Angstrom: the arc length the coarse
    /// trace asks for beyond what a chain of ideal pieces delivers.
    pub arc_excess_ang: f64,
    /// Largest local axis direction change at any pair, degrees
    /// ([`screw_kink_profile`]).
    pub kink_max_deg: f64,
    /// Pairs whose local axis direction change exceeds
    /// [`STACK_KINK_BREAK_DEG`] — the discontinuities inside this stack.
    pub n_kink: usize,
    /// C1' rmsd of the whole stack fitted as ONE unbroken body, Angstrom.
    ///
    /// This is the number [`CHAIN_REJECT_RMS_ANG`] was compared against, so a
    /// stack with `n_bodies > 1` is auditable: the break was taken because this
    /// exceeded the threshold, and by how much is visible here.
    pub rms_one_body: f64,
    /// Whole-stack C1' RMSD against the coarse sites, Angstrom.
    pub rms_c1: f64,
    /// The same at the greedy starting parameters, before the joint Powell. The
    /// gap between this and `rms_c1` is what fitting the whole stack together
    /// bought over fitting the pieces in order.
    pub rms_init: f64,
    /// Largest single C1' deviation, Angstrom.
    pub max_dev_ang: f64,
    /// C1' deviation at the stack's FIRST base pair, Angstrom, as an rms over its
    /// two C1' atoms. Reported beside `drift_last_ang` because a chained fit that
    /// has drifted shows it at one end.
    pub drift_first_ang: f64,
    /// The same at the stack's LAST base pair.
    pub drift_last_ang: f64,
    /// Largest per-piece total bend, degrees.
    pub max_bend_deg: f64,
    /// Pieces the bend bound held back at the solution.
    pub n_at_bound: usize,
    /// Powell outer iterations.
    pub nit: usize,
    /// Powell objective evaluations.
    pub nfev: usize,
    /// Powell's SciPy `warnflag`: 0 success, 1 maxfev, 2 maxiter, 3 nan.
    pub status: u8,
    /// Chained bodies the stack was fitted as. **1 means one continuous helix**;
    /// more means [`CHAIN_REJECT_RMS_ANG`] forced `n_bodies - 1` breaks, each a
    /// free rigid join and so a candidate backbone defect.
    pub n_bodies: usize,
}

/// Replace a residue's base ring with `want`'s, keeping its sugar exactly.
///
/// Returns `None` if the swap cannot be done, so the caller keeps what it had.
#[must_use]
pub fn swap_base_ring(
    residue: &[(String, Vec3)],
    want: char,
    lib: &BTreeMap<char, Residue>,
) -> Option<Residue> {
    let libres = lib.get(&want)?;
    let libp: Vec<(String, Vec3)> = libres.iter().map(|(a, v)| (prime(a), *v)).collect();
    let resp: Vec<(String, Vec3)> = residue.iter().map(|(a, v)| (prime(a), *v)).collect();

    let frame: Vec<&str> = ["C1'", "O4'", "C2'", "C3'", "C4'"]
        .into_iter()
        .filter(|a| atom(&libp, a).is_some() && atom(&resp, a).is_some())
        .collect();
    if frame.len() < 3 {
        return None;
    }
    let src: Vec<Vec3> = frame.iter().map(|a| *atom(&libp, a).unwrap()).collect();
    let dst: Vec<Vec3> = frame.iter().map(|a| *atom(&resp, a).unwrap()).collect();
    let (r, t, _rms) = kabsch(&src, &dst);

    // The sugar keeps the RESIDUE's atom order and the ring follows in LIBRARY
    // order.
    let mut out: Residue =
        resp.iter().filter(|(a, _)| is_sugar(a)).map(|(a, v)| (a.clone(), *v)).collect();
    for (a, v) in &libp {
        if !is_sugar(a) {
            out.push((a.clone(), xform(&r, t, *v)));
        }
    }
    if uses_asterisk(residue) {
        out = out.into_iter().map(|(a, v)| (unprime(&a), v)).collect();
    }
    Some(out)
}

/// One piece's ideal A-form duplex as a flat atom cloud, with its C1' targets.
///
/// Row order is strand A pair 0 upward then strand B pair 0 upward, and both
/// [`stack_atoms`] and [`stack_chain`] index into it by row: do not reorder it.
pub(crate) struct PieceCloud {
    /// Every atom of both strands, ideal local coordinates.
    pub(crate) cloud: Vec<Vec3>,
    /// Per row: strand A?, pair index inside the piece, atom name.
    pub(crate) owner: Vec<(bool, usize, String)>,
    /// Rows holding a C1'.
    pub(crate) c1_rows: Vec<usize>,
    /// The coarse site each entry of `c1_rows` targets.
    pub(crate) tgt: Vec<Vec3>,
    /// Strand A residues, which fix the bend axis sign.
    pub(crate) residues_a: Vec<Residue>,
}

/// Build one piece's ideal duplex and target list.
///
/// Propagates the duplex builder's errors.
pub(crate) fn piece_cloud(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<PieceCloud> {
    // Sequence for strand a; anything not ACGU becomes G.
    let sa: String = seg
        .iter()
        .map(|&(i, _)| match seq.get(i) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'G',
        })
        .collect();
    let (residues_a, residues_b) = build_duplex(lib, &sa)?;
    let mut resb: Vec<Residue> = residues_b.into_iter().rev().collect(); // index k == pair k

    // Substitute b's designed base where it isn't a's WC complement (non-canonical pairs).
    let sa_chars: Vec<char> = sa.chars().collect();
    for (k, &(_ia, ib)) in seg.iter().enumerate() {
        let Some(&want) = seq.get(ib) else { continue };
        if !matches!(want, 'A' | 'C' | 'G' | 'U') {
            continue;
        }
        if crate::residues::rna_comp(sa_chars[k]) == Some(want) {
            continue;
        }
        if let Some(fixed) = swap_base_ring(&resb[k], want, lib) {
            resb[k] = fixed;
        }
    }

    // Flatten every atom of both strands into ONE cloud, so bending moves atoms
    // and their C1' consistently.
    let mut cloud: Vec<Vec3> = Vec::new();
    let mut owner: Vec<(bool, usize, String)> = Vec::new(); // (is_a, pair index, atom)
    for (idx, r) in residues_a.iter().enumerate() {
        for (a, v) in r {
            cloud.push(*v);
            owner.push((true, idx, a.clone()));
        }
    }
    for (idx, r) in resb.iter().enumerate() {
        for (a, v) in r {
            cloud.push(*v);
            owner.push((false, idx, a.clone()));
        }
    }
    let c1_rows: Vec<usize> =
        owner.iter().enumerate().filter(|(_, (_, _, k))| k == "C1*").map(|(i, _)| i).collect();
    let tgt: Vec<Vec3> = c1_rows
        .iter()
        .map(|&i| {
            let (is_a, idx, _) = &owner[i];
            let nt = if *is_a { seg[*idx].0 } else { seg[*idx].1 };
            pos_ang[nt]
        })
        .collect();

    Ok(PieceCloud { cloud, owner, c1_rows, tgt, residues_a })
}

/// Full-atom coordinates for one helical stack, bent onto its relaxed trace.
///
/// One free superposition per call, so a caller that splits a long stack and
/// calls this per piece leaves the joins unconstrained; [`stack_chain`] is the
/// path that does not.
///
/// Bend axis sign follows `oriented_axis`; propagates the duplex builder and `apply_bend` errors.
pub fn stack_atoms(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    axis_flip: bool,
) -> Result<(Placed, Option<StackFit>)> {
    let n = seg.len();
    if n < 2 {
        // One base pair defines no rise or twist. `place_short_paired_runs`
        // exists to catch these.
        return Ok((Placed::new(), None));
    }
    let PieceCloud { cloud, owner, c1_rows, tgt, residues_a } =
        piece_cloud(seg, pos_ang, seq, lib)?;

    // Deterministic bend axis (see `stack_atoms`); `axis_flip` inverts it for parity tests only, never in production.
    let mut axis = oriented_axis(&cloud, &residues_a);
    if axis_flip {
        axis = axis.map(|a| [-a[0], -a[1], -a[2]]);
    }

    let cloud_pos = Positions::from_rows(&cloud);
    let mut best: Option<(f64, f64, f64, Positions, Mat3, Vec3)> = None;
    for &deg in &BEND_GRID {
        let phases: &[f64] = if deg == 0.0 { &[0.0] } else { &PHASE_GRID };
        for &ph in phases {
            let moved = if deg == 0.0 {
                cloud_pos.clone()
            } else {
                bnd::apply_bend(&cloud_pos, deg, BEND_MIN_FRAC, ph, 0.0, axis, bnd::RISE_ANG)?
            };
            let mv: Vec<Vec3> = c1_rows.iter().map(|&i| moved.row(i)).collect();
            let (r, t, rms) = kabsch(&mv, &tgt);
            if best.as_ref().is_none_or(|b| rms < b.0) {
                best = Some((rms, deg, ph, moved, r, t));
            }
        }
    }
    let (rms_bent, deg, ph, moved, r, t) = best.expect("the grid always has the zero-bend entry");
    let cl: Vec<Vec3> = c1_rows.iter().map(|&i| cloud[i]).collect();
    let (_, _, rms_straight) = kabsch(&cl, &tgt);

    let mut out = Placed::new();
    for (row, (is_a, idx, k)) in owner.iter().enumerate() {
        let nt = if *is_a { seg[*idx].0 } else { seg[*idx].1 };
        let w = xform(&r, t, moved.row(row));
        set_atom(out.entry(nt).or_default(), &prime(k), w);
    }
    Ok((out, Some(StackFit { n_bp: n, rms_straight, rms_bent, bend_deg: deg, phase_deg: ph })))
}

/// The bend axis for a stack's atom cloud, with a **reproducible sign**.
///
/// Magnitude is the leading SVD direction; sign is fixed by pointing from the first strand-A C1' toward the last (the SVD's own sign is arbitrary).
fn oriented_axis(cloud: &[Vec3], residues_a: &[Residue]) -> Option<Vec3> {
    let (vt, _) = rnatwine_core::linalg::svd_right_centred(cloud);
    let ax = normalized(vt[0], 1e-12)?;
    let (Some(first), Some(last)) =
        (atom(&residues_a[0], "C1*"), atom(&residues_a[residues_a.len() - 1], "C1*"))
    else {
        return Some(ax);
    };
    let along = sub(*last, *first);
    if dot(ax, along) < 0.0 {
        Some([-ax[0], -ax[1], -ax[2]])
    } else {
        Some(ax)
    }
}

// ── chained stack fit ───────────────────────────────────────────────────────

/// Local SCREW rise and axis for each base-pair step of a stack.
///
/// Entry `k` describes the step from pair `k` to pair `k + 1`, so a stack of `n`
/// pairs yields `n - 2` entries. The step's rigid motion is the Kabsch fit of
/// `[a_k, b_k, a_k+1, b_k+1]` onto `[a_k+1, b_k+1, a_k+2, b_k+2]`; the axis is
/// that rotation's own axis and the rise is the translation projected on it,
/// signed positive along the axis.
///
/// This is the measurement to trust for rise. It is LOCAL — three consecutive
/// pairs and nothing else — so it cannot be inflated by a kink, a coaxial seam
/// or a stack-definition boundary elsewhere in the stack, and it is immune to
/// the pair-midpoint spiral by construction rather than by averaging it away.
/// A windowed midpoint trace is not: dividing a one-turn CHORD by eleven
/// reports whatever displacement lies between the window's ends, axial or not,
/// and over-reads by up to 0.9 A per base pair on a stack holding one anomalous
/// step. That estimator was removed for exactly that reason.
#[must_use]
pub fn screw_steps(seg: &[(usize, usize)], pos_ang: &[Vec3]) -> Vec<(f64, Vec3)> {
    let n = seg.len();
    if n < 3 {
        return Vec::new();
    }
    (0..n - 2)
        .map(|k| {
            let quad = |q: usize| {
                [pos_ang[seg[q].0], pos_ang[seg[q].1], pos_ang[seg[q + 1].0], pos_ang[seg[q + 1].1]]
            };
            let (from, to) = (quad(k), quad(k + 1));
            let (r, t, _) = kabsch(&from, &to);
            // A rotation's axis is undefined at zero angle; an A-form step turns
            // 32.7 deg, so this only guards a degenerate input.
            let Some(mut ax) = rnatwine_core::linalg::rotation_axis(&r) else {
                return (0.0, [0.0, 0.0, 1.0]);
            };
            if dot(t, ax) < 0.0 {
                ax = [-ax[0], -ax[1], -ax[2]];
            }
            (dot(t, ax), ax)
        })
        .collect()
}

/// Quantiles and arc-length mismatch of a stack's local screw rise.
///
/// Returns `(median, p90, max, arc_excess)`; `arc_excess` is
/// `sum_steps(rise - RISE_ANG)` in Angstrom — the total arc length the coarse
/// trace asks for beyond what a chain of ideal A-form pieces can deliver, which
/// is the quantity that actually obstructs a chained fit. Zeros for a stack
/// shorter than three pairs.
#[must_use]
pub fn screw_rise_stats(seg: &[(usize, usize)], pos_ang: &[Vec3]) -> (f64, f64, f64, f64) {
    let steps = screw_steps(seg, pos_ang);
    if steps.is_empty() {
        return (0.0, 0.0, 0.0, 0.0);
    }
    let mut r: Vec<f64> = steps.iter().map(|&(v, _)| v).collect();
    let excess: f64 = r.iter().map(|v| v - bnd::RISE_ANG).sum();
    r.sort_by(|a, b| a.partial_cmp(b).expect("a rise is finite"));
    let q = |f: f64| r[((r.len() - 1) as f64 * f).round() as usize];
    (q(0.5), q(0.9), r[r.len() - 1], excess)
}

/// Axis direction change at each pair of a stack, degrees, from local screw axes.
///
/// Entry `b` is the angle between the screw axis of the step ENDING at pair `b`
/// and the one STARTING there — steps `b - 2` and `b`, which share no pair, so
/// the two axes are independent. Unmeasurable pairs (the two at each end) are
/// 0.0.
///
/// This is the kink test. It reads three pairs either side and nothing more, so
/// unlike a windowed midpoint trace it cannot mistake a direction change for the
/// midpoint spiral, nor smear a one-step kink across eleven pairs.
#[must_use]
pub fn screw_kink_profile(steps: &[(f64, Vec3)], n: usize) -> Vec<f64> {
    let mut out = vec![0.0f64; n];
    for b in 2..n {
        if let (Some(before), Some(after)) = (steps.get(b - 2), steps.get(b)) {
            out[b] = dot(before.1, after.1).clamp(-1.0, 1.0).acos().to_degrees();
        }
    }
    out
}

/// [`screw_kink_profile`] at one boundary; `None` when it is unmeasurable there.
#[must_use]
pub fn screw_kink_deg(seg: &[(usize, usize)], pos_ang: &[Vec3], boundary: usize) -> Option<f64> {
    let steps = screw_steps(seg, pos_ang);
    let before = steps.get(boundary.checked_sub(2)?)?;
    let after = steps.get(boundary)?;
    Some(dot(before.1, after.1).clamp(-1.0, 1.0).acos().to_degrees())
}

/// Per-pair turning of a stack's coarse axis, degrees, and the pairs it measures.
///
/// The trace is the pair midpoints averaged over a FULL [`STACK_TURN_WINDOW_BP`]
/// window. The average is what makes this a bend measurement at all: raw
/// midpoints spiral about the axis at one turn per window and their tangents
/// measure the spiral, not the bend. The window must be full — a truncated one
/// at a stack end leaves the spiral in, and on a straight 12-bp stack that reads
/// as 165 degrees of turning that is not there.
///
/// So the profile is measurable only at pairs `half + 1 ..= n - half - 2`; the
/// returned vector has one entry per pair and is EXTENDED to the ends with its
/// nearest measured value. The second return is that measured span, inclusive,
/// which is what a caller should sum to report a stack's turning; `None` means
/// the stack is too short to separate bend from spiral and every entry is zero.
#[must_use]
pub fn coarse_turning(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
) -> (Vec<f64>, Option<(usize, usize)>) {
    let n = seg.len();
    let half = STACK_TURN_WINDOW_BP / 2;
    // A measured turn needs two tangents, so three full windows.
    if n < 2 * half + 3 {
        return (vec![0.0; n], None);
    }
    let mid: Vec<Vec3> = seg
        .iter()
        .map(|&(i, j)| {
            let (a, b) = (pos_ang[i], pos_ang[j]);
            [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
        })
        .collect();
    // `avg[j]` is centred on pair `half + j`.
    let m = n - 2 * half;
    let avg: Vec<Vec3> =
        (0..m).map(|j| rnatwine_core::linalg::mean(&mid[j..j + STACK_TURN_WINDOW_BP])).collect();
    let tan: Vec<Option<Vec3>> =
        (0..m - 1).map(|j| normalized(sub(avg[j + 1], avg[j]), 1e-9)).collect();
    let (lo, hi) = (half + 1, n - half - 2);
    let mut out = vec![0.0f64; n];
    for j in 1..m - 1 {
        out[half + j] = match (tan[j - 1], tan[j]) {
            (Some(a), Some(b)) => dot(a, b).clamp(-1.0, 1.0).acos().to_degrees(),
            _ => 0.0,
        };
    }
    for p in 0..lo {
        out[p] = out[lo];
    }
    for p in hi + 1..n {
        out[p] = out[hi];
    }
    (out, Some((lo, hi)))
}

/// Piece boundaries for [`stack_chain`], as half-open pair-index ranges.
///
/// Each pair carries a load `max(turning / STACK_PIECE_TURN_BUDGET_DEG, 1 /
/// STACK_PIECE_MAX_BP)` and the stack is cut at equal CUMULATIVE load. The
/// `max` is what makes one rule serve both limits: a straight stack's load is
/// the length floor alone, so it splits into `ceil(len / 11)` near-equal pieces
/// exactly as the legacy rule does, while a curved region's turning dominates
/// and the pieces there shrink. Lengths stay inside
/// `[STACK_PIECE_MIN_BP, STACK_PIECE_MAX_BP]` and no piece is ever dropped.
#[must_use]
pub fn stack_pieces(seg: &[(usize, usize)], pos_ang: &[Vec3]) -> Vec<(usize, usize)> {
    let n = seg.len();
    if n <= STACK_PIECE_MAX_BP || n < 2 * STACK_PIECE_MIN_BP {
        return vec![(0, n)];
    }
    let (turn, _) = coarse_turning(seg, pos_ang);
    let floor = 1.0 / STACK_PIECE_MAX_BP as f64;
    let mut cum = vec![0.0f64; n + 1];
    for p in 0..n {
        cum[p + 1] = cum[p] + (turn[p] / STACK_PIECE_TURN_BUDGET_DEG).max(floor);
    }
    let max_pieces = n / STACK_PIECE_MIN_BP;
    let mut count = (cum[n] - 1e-9).ceil().max(1.0) as usize;
    count = count.clamp(n.div_ceil(STACK_PIECE_MAX_BP), max_pieces);
    loop {
        let cuts = equal_load_cuts(n, &cum, count);
        let worst = cuts.iter().map(|&(s, e)| cum[e] - cum[s]).fold(0.0f64, f64::max);
        // A load of 1 is one full budget. The length clamps can hold a piece
        // above it, which is why the loop stops at `max_pieces` either way.
        if worst <= 1.0 + 1e-9 || count >= max_pieces {
            return cuts;
        }
        count += 1;
    }
}

/// `count` half-open ranges over `n` pairs, cut at equal cumulative load.
fn equal_load_cuts(n: usize, cum: &[f64], count: usize) -> Vec<(usize, usize)> {
    let total = cum[n];
    let mut out = Vec::with_capacity(count);
    let mut prev = 0usize;
    for j in 1..count {
        let want = total * j as f64 / count as f64;
        let mut b = prev + 1;
        while b < n && cum[b] < want {
            b += 1;
        }
        // Length limits, then the room the `left` pieces after this one need.
        // `count` is inside `[ceil(n / MAX), n / MIN]`, so `lo <= hi` holds.
        let left = count - j;
        let lo = (prev + STACK_PIECE_MIN_BP).max(n.saturating_sub(left * STACK_PIECE_MAX_BP));
        let hi = (prev + STACK_PIECE_MAX_BP).min(n - left * STACK_PIECE_MIN_BP);
        out.push((prev, b.clamp(lo, hi.max(lo))));
        prev = out[out.len() - 1].1;
    }
    out.push((prev, n));
    out
}

/// Largest total bend, degrees, a piece of `n_bp` base pairs may be asked for.
///
/// `bending::apply_bend` offsets every atom NORMAL to the arc, so the map stays
/// injective only while the tightest local radius `RISE_ANG / (bend * peak
/// compliance weight)` exceeds `radial_extent_ang`; at equality the inner face
/// of the helix lands on the centre of curvature and the piece folds through
/// itself. The bound is that equality with [`BEND_TUBE_MARGIN`] of headroom,
/// capped at [`BEND_ARC_CAP_DEG`]. It scales with length, so a short piece is
/// held tighter than a long one.
#[must_use]
pub fn bend_bound_deg(n_bp: usize, radial_extent_ang: f64) -> f64 {
    // Peak of the compliance profile, worst case over the phase grid: the
    // profile is a cosine sampled at the base pairs, so where its peak falls
    // between samples moves the peak value by a few per cent.
    let mut wmax = 0.0f64;
    for &ph in &PHASE_GRID {
        if let Ok(w) = bnd::bend_weights(n_bp, BEND_MIN_FRAC, ph) {
            wmax = wmax.max(w.iter().copied().fold(0.0, f64::max));
        }
    }
    if wmax <= 0.0 || radial_extent_ang <= 1e-9 {
        return BEND_ARC_CAP_DEG;
    }
    (bnd::RISE_ANG / (radial_extent_ang * wmax * BEND_TUBE_MARGIN))
        .to_degrees()
        .min(BEND_ARC_CAP_DEG)
}

/// Largest distance from the cloud's own axis, Angstrom.
fn radial_extent(cloud: &[Vec3], axis: Option<Vec3>) -> f64 {
    let Some(ax) = axis else { return 0.0 };
    let c = rnatwine_core::linalg::mean(cloud);
    cloud.iter().fold(0.0f64, |m, &p| {
        let d = sub(p, c);
        let a = dot(d, ax);
        m.max(norm([d[0] - a * ax[0], d[1] - a * ax[1], d[2] - a * ax[2]]))
    })
}

/// One piece of a chained stack: its ideal duplex, its targets and its join.
struct Piece {
    /// Half-open pair-index range inside the stack.
    span: (usize, usize),
    /// The piece's ideal local duplex.
    pc: PieceCloud,
    /// Rows of the FIRST base pair, both strands: the bend's rigid part there is
    /// what a downstream piece is pinned against.
    head_rows: Vec<usize>,
    /// Rows of the LAST base pair, both strands. The bend's rigid part there,
    /// advanced by one ideal A-form step, is where the next piece starts.
    term_rows: Vec<usize>,
    /// Frame and origin of the ideal pair one A-form step PAST the piece, column
    /// convention (`transpose` of the builder's row-vector frame).
    next_frame: (Mat3, Vec3),
    /// Bend axis, sign from `oriented_axis`.
    axis: Option<Vec3>,
    /// This piece's bend bound, degrees, from [`bend_bound_deg`].
    bound_deg: f64,
    /// C1' rmsd of the straight piece after a free superposition; a diagnostic,
    /// not part of the fit.
    rms_straight: f64,
    /// The grid search's bend and phase, the fit's starting point.
    start: (f64, f64),
}

/// Build one piece of a chained stack.
fn build_piece(
    slice: &[(usize, usize)],
    span: (usize, usize),
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    axis_flip: bool,
) -> Result<Piece> {
    let pc = piece_cloud(slice, pos_ang, seq, lib)?;
    let mut axis = oriented_axis(&pc.cloud, &pc.residues_a);
    if axis_flip {
        axis = axis.map(|a| [-a[0], -a[1], -a[2]]);
    }
    let l = slice.len();
    let rows_of = |pair: usize| -> Vec<usize> {
        pc.owner.iter().enumerate().filter(|(_, (_, k, _))| *k == pair).map(|(i, _)| i).collect()
    };
    let frames = crate::duplex::strand_frames(l + 1);
    let next_frame = (rnatwine_core::linalg::transpose(&frames[l].0), frames[l].1);
    let bound_deg = bend_bound_deg(l, radial_extent(&pc.cloud, axis));
    let cl: Vec<Vec3> = pc.c1_rows.iter().map(|&i| pc.cloud[i]).collect();
    let (_, _, rms_straight) = kabsch(&cl, &pc.tgt);
    let start = grid_start(&pc, axis)?;
    Ok(Piece {
        span,
        head_rows: rows_of(0),
        term_rows: rows_of(l - 1),
        next_frame,
        axis,
        bound_deg,
        rms_straight,
        start,
        pc,
    })
}

/// The grid search's best `(bend, phase)` for one piece: the fit's STARTING
/// point, and only that.
///
/// Same grid `stack_atoms` searches, coarse in phase and capped at 45 degrees in
/// bend, and the free superposition here is only how a starting value is scored.
/// The ceiling does not carry into the answer: the chained fit that decides
/// coordinates treats both parameters as continuous and bounds the bend by
/// [`bend_bound_deg`] alone, so a piece that wants 86 degrees starts at 45 and
/// ends where the geometry allows. Refining each piece continuously here first
/// was tried and is worse on the reference set — 79 defects against 74 on the
/// most curved design — because a piece pre-fitted to its own sites in isolation
/// starts the chain in a pose the whole-stack objective then has to undo.
///
/// `stack_atoms` keeps its own copy of this loop: its coordinates are a parity
/// contract, so it does not share code that could reorder a floating-point
/// operation.
fn grid_start(pc: &PieceCloud, axis: Option<Vec3>) -> Result<(f64, f64)> {
    let cloud_pos = Positions::from_rows(&pc.cloud);
    let mut best: Option<(f64, f64, f64)> = None;
    for &deg in &BEND_GRID {
        let phases: &[f64] = if deg == 0.0 { &[0.0] } else { &PHASE_GRID };
        for &ph in phases {
            let moved = if deg == 0.0 {
                cloud_pos.clone()
            } else {
                bnd::apply_bend(&cloud_pos, deg, BEND_MIN_FRAC, ph, 0.0, axis, bnd::RISE_ANG)?
            };
            let mv: Vec<Vec3> = pc.c1_rows.iter().map(|&i| moved.row(i)).collect();
            let (_, _, rms) = kabsch(&mv, &pc.tgt);
            if best.as_ref().is_none_or(|b| rms < b.0) {
                best = Some((rms, deg, ph));
            }
        }
    }
    let (_, deg, ph) = best.expect("the grid always has the zero-bend entry");
    Ok((deg, ph))
}

/// One evaluation of the chained objective.
struct Chain {
    /// Each piece's bent local cloud.
    bent: Vec<Positions>,
    /// Each piece's world placement, column convention `Q x + c`.
    place: Vec<(Mat3, Vec3)>,
    /// Bend and phase actually used, after the bound clamp.
    used: Vec<(f64, f64)>,
    /// Per piece, the deviation of each `c1_rows` entry from its site, Angstrom.
    dev: Vec<Vec<f64>>,
    /// This body's C1' rmsd, Angstrom.
    rms: f64,
    /// Penalty for bends past their bound, Angstrom, and how many are there.
    penalty: f64,
    n_at_bound: usize,
}

/// Place the first `n_use` pieces of the chain for one parameter vector.
///
/// `x` is `[rotvec(3), translation(3), (bend, phase) per piece]` in the
/// `CHAIN_*_SCALE` units. Piece 0 is placed by the free rigid part on top of
/// `m_init`, rotating about `pivot`; every later piece is pinned by
/// [`join_placement`] and has no rigid freedom of its own. A prefix is what the
/// greedy starting pass scores, since a piece's placement depends on the pieces
/// before it and on nothing after.
fn chain_eval(
    pieces: &[Piece],
    m_init: (Mat3, Vec3),
    pivot: Vec3,
    x: &[f64],
    n_use: usize,
) -> Result<Chain> {
    let pieces = &pieces[..n_use];
    let np = pieces.len();
    let mut bent: Vec<Positions> = Vec::with_capacity(np);
    let mut place: Vec<(Mat3, Vec3)> = Vec::with_capacity(np);
    let mut used: Vec<(f64, f64)> = Vec::with_capacity(np);
    let (mut penalty, mut n_at_bound) = (0.0f64, 0usize);
    for (p, pc) in pieces.iter().enumerate() {
        let raw = x[6 + 2 * p] * CHAIN_BEND_SCALE_DEG;
        let phase = x[7 + 2 * p] * CHAIN_PHASE_SCALE_DEG;
        let over = raw.abs() - pc.bound_deg;
        if over > 0.0 {
            penalty += CHAIN_BOUND_PENALTY_ANG_PER_DEG * over;
        }
        // Counted when the clamp BITES, not only when Powell overshot: a piece
        // sitting exactly on its bound is a piece the bound is holding back.
        if raw.abs() >= pc.bound_deg - 1e-9 {
            n_at_bound += 1;
        }
        let bend = raw.clamp(-pc.bound_deg, pc.bound_deg);
        let cloud = Positions::from_rows(&pc.pc.cloud);
        let moved = if bend.abs() < 1e-12 {
            cloud
        } else {
            bnd::apply_bend(&cloud, bend, BEND_MIN_FRAC, phase, 0.0, pc.axis, bnd::RISE_ANG)?
        };
        let m = if p == 0 {
            let rw = rotvec_to_matrix([
                x[0] * CHAIN_ROT_SCALE_RAD,
                x[1] * CHAIN_ROT_SCALE_RAD,
                x[2] * CHAIN_ROT_SCALE_RAD,
            ]);
            // Rotating about the target centroid keeps the rotation and the
            // translation halves of the rigid block independent.
            let shifted = mat_vec(&rw, sub(m_init.1, pivot));
            (
                matmul3(&rw, &m_init.0),
                [
                    shifted[0] + pivot[0] + x[3] * CHAIN_TRANS_SCALE_ANG,
                    shifted[1] + pivot[1] + x[4] * CHAIN_TRANS_SCALE_ANG,
                    shifted[2] + pivot[2] + x[5] * CHAIN_TRANS_SCALE_ANG,
                ],
            )
        } else {
            join_placement(&pieces[p - 1], &bent[p - 1], place[p - 1], &moved, pc)
        };
        place.push(m);
        used.push((bend, phase));
        bent.push(moved);
    }

    let mut dev: Vec<Vec<f64>> = Vec::with_capacity(np);
    let (mut ss, mut cnt) = (0.0f64, 0usize);
    for (p, pc) in pieces.iter().enumerate() {
        let (q, c) = place[p];
        let d: Vec<f64> = pc
            .pc
            .c1_rows
            .iter()
            .enumerate()
            .map(|(k, &row)| dist(xform(&q, c, bent[p].row(row)), pc.pc.tgt[k]))
            .collect();
        for &v in &d {
            ss += v * v;
            cnt += 1;
        }
        dev.push(d);
    }
    let rms = if cnt == 0 { 0.0 } else { (ss / cnt as f64).sqrt() };
    Ok(Chain { bent, place, used, dev, rms, penalty, n_at_bound })
}

/// Refine each piece's `(bend, phase)` in chain order, one piece at a time.
///
/// A piece is scored on its OWN sites with the chain upstream held, so this is
/// the greedy fit: it buys continuity and lets error accumulate toward the far
/// end. It exists because the joint fit cannot start from the grid values alone
/// — chained, those leave a 35-bp stack tens of Angstrom from its sites, far
/// outside what Powell recovers in twenty parameters — so the joint pass starts
/// here instead and removes the accumulated drift.
///
/// Piece 0 keeps its grid `(bend, phase)` and the free superposition `m_init`
/// was built from.
fn greedy_start(
    pieces: &[Piece],
    m_init: (Mat3, Vec3),
    pivot: Vec3,
    x0: &[f64],
) -> Result<Vec<f64>> {
    let mut x = x0.to_vec();
    let mut err: Option<crate::error::Error> = None;
    for p in 1..pieces.len() {
        let base = x.clone();
        let (i_bend, i_phase) = (6 + 2 * p, 7 + 2 * p);
        let mut f = |v: &[f64]| -> f64 {
            let mut trial = base.clone();
            trial[i_bend] = v[0];
            trial[i_phase] = v[1];
            match chain_eval(pieces, m_init, pivot, &trial, p + 1) {
                Ok(c) => {
                    let d = &c.dev[p];
                    (d.iter().map(|q| q * q).sum::<f64>() / d.len() as f64).sqrt() + c.penalty
                }
                Err(e) => {
                    if err.is_none() {
                        err = Some(e);
                    }
                    CHAIN_FAIL_OBJ
                }
            }
        };
        let base_obj = f(&[base[i_bend], base[i_phase]]);
        let r = crate::powell::minimize_powell(
            &mut f,
            &[base[i_bend], base[i_phase]],
            CHAIN_XTOL,
            CHAIN_FTOL,
            None,
            Some(2 * CHAIN_MAXFEV_PER_PARAM),
        );
        if let Some(e) = err {
            return Err(e);
        }
        // Powell returns NaN coordinates when it hits its evaluation cap
        // mid-line-search (SciPy's call-limit path), so a result is taken only
        // when it is finite AND better than the value it started from.
        if r.x.iter().all(|v| v.is_finite()) && r.fun < base_obj {
            x[i_bend] = r.x[0];
            x[i_phase] = r.x[1];
        }
    }
    Ok(x)
}

/// The world placement that pins `cur` to `prev`'s terminal base-pair frame
/// advanced by one ideal A-form step.
///
/// Both ends are read as the rigid part of the bend at that pair — a Kabsch fit
/// of the pair's ideal atoms onto its bent ones — so the join holds whatever
/// bend either piece carries, and `cur` gets no rigid freedom.
fn join_placement(
    prev: &Piece,
    prev_bent: &Positions,
    prev_place: (Mat3, Vec3),
    cur_bent: &Positions,
    cur: &Piece,
) -> (Mat3, Vec3) {
    let src: Vec<Vec3> = prev.term_rows.iter().map(|&i| prev.pc.cloud[i]).collect();
    let dst: Vec<Vec3> = prev.term_rows.iter().map(|&i| prev_bent.row(i)).collect();
    let (rk, tk, _) = kabsch(&src, &dst);
    // Carry the next ideal frame through the same motion, then into the world.
    let (nf, no) = prev.next_frame;
    let world_rot = matmul3(&prev_place.0, &matmul3(&rk, &nf));
    let world_org = xform(&prev_place.0, prev_place.1, xform(&rk, tk, no));
    // Pair 0's ideal frame is the identity at the origin, so the same fit at the
    // head of `cur` IS that piece's bent pair-0 frame.
    let hsrc: Vec<Vec3> = cur.head_rows.iter().map(|&i| cur.pc.cloud[i]).collect();
    let hdst: Vec<Vec3> = cur.head_rows.iter().map(|&i| cur_bent.row(i)).collect();
    let (ra, ta, _) = kabsch(&hsrc, &hdst);
    let q = matmul3(&world_rot, &rnatwine_core::linalg::transpose(&ra));
    (q, sub(world_org, mat_vec(&q, ta)))
}

/// One chained body's fit: the parameters, the placements and what it measured.
struct Body {
    /// Index of the body's first piece inside the stack's piece list.
    base: usize,
    /// The evaluated chain, at the parameters taken.
    chain: Chain,
    /// C1' rmsd at the greedy start, before the joint minimisation.
    rms_init: f64,
    /// Powell's outcome for the joint minimisation.
    res: crate::powell::PowellResult,
}

/// Fit one contiguous run of pieces as a SINGLE chained body.
///
/// Piece 0 of the run takes a free rigid placement, superposed from its grid
/// bend; every later piece is pinned to its predecessor. The greedy pass sets
/// the starting bends and the joint pass removes the drift it leaves.
fn fit_body(pieces: &[Piece], base: usize) -> Result<Body> {
    let np = pieces.len();
    let mut x0 = vec![0.0f64; 6 + 2 * np];
    for (p, pc) in pieces.iter().enumerate() {
        x0[6 + 2 * p] = pc.start.0 / CHAIN_BEND_SCALE_DEG;
        x0[7 + 2 * p] = pc.start.1 / CHAIN_PHASE_SCALE_DEG;
    }
    let first = &pieces[0];
    let cloud0 = Positions::from_rows(&first.pc.cloud);
    let bent0 = if first.start.0.abs() < 1e-12 {
        cloud0
    } else {
        bnd::apply_bend(
            &cloud0,
            first.start.0,
            BEND_MIN_FRAC,
            first.start.1,
            0.0,
            first.axis,
            bnd::RISE_ANG,
        )?
    };
    let mv: Vec<Vec3> = first.pc.c1_rows.iter().map(|&i| bent0.row(i)).collect();
    let (r0, t0, _) = kabsch(&mv, &first.pc.tgt);
    let m_init = (r0, t0);
    let all_tgt: Vec<Vec3> = pieces.iter().flat_map(|p| p.pc.tgt.iter().copied()).collect();
    let pivot = rnatwine_core::linalg::mean(&all_tgt);

    let x1 = greedy_start(pieces, m_init, pivot, &x0)?;

    // `apply_bend` can only fail on a degenerate axis or cloud, which
    // `build_piece` has already exercised; the error is kept and raised rather
    // than swallowed inside the search.
    let mut err: Option<crate::error::Error> = None;
    let mut f = |x: &[f64]| -> f64 {
        match chain_eval(pieces, m_init, pivot, x, np) {
            Ok(c) => c.rms + c.penalty,
            Err(e) => {
                if err.is_none() {
                    err = Some(e);
                }
                CHAIN_FAIL_OBJ
            }
        }
    };
    let start_obj = f(&x1);
    let res = crate::powell::minimize_powell(
        &mut f,
        &x1,
        CHAIN_XTOL,
        CHAIN_FTOL,
        None,
        Some(CHAIN_MAXFEV_PER_PARAM * x1.len()),
    );
    if let Some(e) = err {
        return Err(e);
    }
    // Powell returns NaN coordinates when it hits its evaluation cap mid-line
    // search (SciPy's call-limit path), so the joint result is taken only when
    // it is finite and an improvement; it can never be worse than greedy.
    let taken: &[f64] =
        if res.x.iter().all(|v| v.is_finite()) && res.fun < start_obj { &res.x } else { &x1 };
    let rms_init = chain_eval(pieces, m_init, pivot, &x1, np)?.rms;
    let chain = chain_eval(pieces, m_init, pivot, taken, np)?;
    Ok(Body { base, chain, rms_init, res })
}

/// Fit a run of pieces, breaking at the middle join when the coarse trace
/// cannot be covered by one chain.
///
/// The acceptance test is the body's C1' rmsd against the coarse sites
/// ([`CHAIN_REJECT_RMS_ANG`]) and nothing else. Policing the raw O3'-P step at
/// each join instead was tried and is worse: `repair::close_backbone` runs after
/// placement and closes the seam deformation a bend leaves, so a body rejected
/// on the raw step gives up a join the export could have held. Measured on the
/// reference set, that variant broke 36 joins instead of 19 on the most curved
/// design and left 80 defects instead of 74.
///
/// Bisection rather than a scan over join positions: the test does not localise
/// which join to break, and halving reaches the few breaks a stack with
/// accumulated arc-length excess needs in `log2(pieces)` fits. A run of one piece is always accepted — there
/// is no join left to break.
fn fit_run(pieces: &[Piece], base: usize, out: &mut Vec<Body>) -> Result<f64> {
    let body = fit_body(pieces, base)?;
    let rms = body.chain.rms;
    if pieces.len() > 1 && rms > CHAIN_REJECT_RMS_ANG {
        let mid = pieces.len() / 2;
        fit_run(&pieces[..mid], base, out)?;
        fit_run(&pieces[mid..], base + mid, out)?;
        return Ok(rms);
    }
    out.push(body);
    Ok(rms)
}

/// Full-atom coordinates for one helical stack, fitted as chained bodies.
///
/// [`stack_pieces`] splits the stack on turning; inside a body, piece 0 takes a
/// rigid placement and every later piece starts from its predecessor's terminal
/// base-pair frame advanced by one ideal A-form step, so a join is continuous by
/// construction rather than by agreement between two independent fits. A body's
/// rigid placement and every piece's `(bend, phase)` are minimised TOGETHER
/// against that body's coarse C1' sites with `powell::minimize_powell`, from a
/// greedy piece-by-piece start. Fitting greedily alone would buy the same
/// continuity and leave drift at the far end, which is why the objective spans
/// the body.
///
/// A stack is ONE body unless [`CHAIN_REJECT_RMS_ANG`] forces a break; see
/// there for why an unrepresentable coarse trace has to be paid for somewhere.
///
/// Propagates the duplex builder and `apply_bend` errors.
pub fn stack_chain(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    axis_flip: bool,
) -> Result<(Placed, Vec<StackFit>, Option<StackChainFit>, Vec<StackJoin>)> {
    let n = seg.len();
    if n < 2 {
        // One base pair defines no rise or twist; `place_short_paired_runs` has
        // these.
        return Ok((Placed::new(), Vec::new(), None, Vec::new()));
    }
    let spans = stack_pieces(seg, pos_ang);
    let mut pieces: Vec<Piece> = Vec::with_capacity(spans.len());
    for &(s, e) in &spans {
        pieces.push(build_piece(&seg[s..e], (s, e), pos_ang, seq, lib, axis_flip)?);
    }
    let np = pieces.len();
    let mut bodies: Vec<Body> = Vec::new();
    // The rms of the WHOLE stack as one unbroken body: the number the break
    // criterion actually tested, kept so a break is auditable against it.
    let rms_one_body = fit_run(&pieces, 0, &mut bodies)?;
    // Local screw geometry, for the report: measured once and read at the stack
    // level and at every join.
    let screw = screw_steps(seg, pos_ang);
    let sr = screw_rise_stats(seg, pos_ang);
    let kinks = screw_kink_profile(&screw, n);
    let kink_max = kinks.iter().copied().fold(0.0, f64::max);
    let n_kink = kinks.iter().filter(|&&v| v > STACK_KINK_BREAK_DEG).count();

    // Every piece boundary, and whether the chain broke there. The two backbone
    // steps crossing a boundary at stack pair `q` are strand A's `seg[q-1].0`
    // and strand B's `seg[q].1`, named by their 5' nucleotide.
    let body_starts: BTreeSet<usize> = bodies.iter().map(|b| b.base).collect();
    let joins: Vec<StackJoin> = (1..np)
        .flat_map(|p| {
            let q = pieces[p].span.0;
            let broke = body_starts.contains(&p);
            let kink = screw_kink_deg(seg, pos_ang, q).unwrap_or(0.0);
            let rise = screw.get(q.saturating_sub(1)).map_or(0.0, |&(v, _)| v);
            [
                StackJoin { nt5: seg[q - 1].0, broke, kink_deg: kink, screw_rise_ang: rise },
                StackJoin { nt5: seg[q].1, broke, kink_deg: kink, screw_rise_ang: rise },
            ]
        })
        .collect();

    // Emit atoms and per-piece fits in stack order; `bodies` is already in it.
    let mut out = Placed::new();
    let mut fits: Vec<StackFit> = Vec::with_capacity(np);
    let (mut ss, mut cnt, mut max_dev) = (0.0f64, 0usize, 0.0f64);
    for b in &bodies {
        for (p, pc) in pieces[b.base..b.base + b.chain.place.len()].iter().enumerate() {
            let (q, c) = b.chain.place[p];
            for (row, (is_a, idx, k)) in pc.pc.owner.iter().enumerate() {
                let pair = pc.span.0 + idx;
                let nt = if *is_a { seg[pair].0 } else { seg[pair].1 };
                set_atom(
                    out.entry(nt).or_default(),
                    &prime(k),
                    xform(&q, c, b.chain.bent[p].row(row)),
                );
            }
            let d = &b.chain.dev[p];
            for &v in d {
                ss += v * v;
                cnt += 1;
                max_dev = max_dev.max(v);
            }
            fits.push(StackFit {
                n_bp: pc.span.1 - pc.span.0,
                rms_straight: pc.rms_straight,
                rms_bent: (d.iter().map(|v| v * v).sum::<f64>() / d.len() as f64).sqrt(),
                bend_deg: b.chain.used[p].0,
                phase_deg: b.chain.used[p].1.rem_euclid(360.0),
            });
        }
    }

    // Row order inside a piece is strand A pair 0 upward then strand B pair 0
    // upward, so a pair's two C1' sit `len` apart in `dev`.
    let terminal_rms = |d: &[f64], k: usize, len: usize| -> f64 {
        (0.5 * (d[k] * d[k] + d[k + len] * d[k + len])).sqrt()
    };
    let l0 = pieces[0].span.1 - pieces[0].span.0;
    let ln = pieces[np - 1].span.1 - pieces[np - 1].span.0;
    let last = &bodies[bodies.len() - 1];
    let chain = StackChainFit {
        n_bp: n,
        n_pieces: np,
        n_bodies: bodies.len(),
        screw_rise_med: sr.0,
        screw_rise_p90: sr.1,
        screw_rise_max: sr.2,
        arc_excess_ang: sr.3,
        kink_max_deg: kink_max,
        n_kink,
        rms_one_body,
        turn_deg: {
            let (t, span) = coarse_turning(seg, pos_ang);
            span.map_or(0.0, |(lo, hi)| t[lo..=hi].iter().sum())
        },
        rms_c1: (ss / cnt as f64).sqrt(),
        // The first body's greedy value, so a fully chained stack reports the
        // greedy-over-the-whole-stack number the joint pass improved on.
        rms_init: bodies[0].rms_init,
        max_dev_ang: max_dev,
        drift_first_ang: terminal_rms(&bodies[0].chain.dev[0], 0, l0),
        drift_last_ang: terminal_rms(&last.chain.dev[last.chain.dev.len() - 1], ln - 1, ln),
        max_bend_deg: fits.iter().map(|f| f.bend_deg.abs()).fold(0.0, f64::max),
        n_at_bound: bodies.iter().map(|b| b.chain.n_at_bound).sum(),
        nit: bodies.iter().map(|b| b.res.nit).sum(),
        nfev: bodies.iter().map(|b| b.res.nfev).sum(),
        status: bodies.iter().map(|b| b.res.status).max().unwrap_or(0),
    };
    Ok((out, fits, Some(chain), joins))
}

/// Place a hairpin loop by superposing a library motif on the closing pair.
///
/// Returns an empty map when no motif exists for the loop length, the closing pair is absent, or a sanity gate rejects a motif on the wrong side.
#[must_use]
pub fn place_hairpin(
    loop_idx: &[usize],
    close: (usize, usize),
    placed: &Placed,
    chains: &BTreeMap<char, Vec<Residue>>,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Placed {
    let n = loop_idx.len();
    let Some(ch) = loop_motif_chain(n) else {
        return Placed::new();
    };
    let (i, j) = close;
    let (Some(pi), Some(pj)) = (placed.get(&i), placed.get(&j)) else {
        return Placed::new();
    };
    if atom(pi, "C1'").is_none() || atom(pj, "C1'").is_none() {
        return Placed::new();
    }
    let Some(mot) = chains.get(&ch) else {
        return Placed::new();
    };
    if mot.len() != n + 2 {
        return Placed::new();
    }

    // Motif residue 0 and -1 are the closing pair; 1..n are the loop.
    let mut src: Vec<Vec3> = Vec::new();
    let mut dst: Vec<Vec3> = Vec::new();
    for (m_res, p) in [(&mot[0], pi), (&mot[mot.len() - 1], pj)] {
        for (at, v) in m_res {
            if let Some(w) = atom(p, at) {
                src.push(*v);
                dst.push(*w);
            }
        }
    }
    if src.len() < 3 {
        return Placed::new();
    }
    let (r, t, _) = kabsch(&src, &dst);

    let mut out = Placed::new();
    for (k, &nt) in loop_idx.iter().enumerate() {
        let mut atoms: Residue =
            mot[k + 1].iter().map(|(a, v)| (a.clone(), xform(&r, t, *v))).collect();
        // Motif carries its own sequence; keep its backbone but substitute the designed base ring.
        if let Some(&want) = seq.get(nt) {
            let want = want.to_ascii_uppercase();
            if matches!(want, 'A' | 'C' | 'G' | 'U') {
                if let Some(fixed) = swap_base_ring(&atoms, want, lib) {
                    atoms = fixed;
                }
            }
        }
        out.insert(nt, atoms);
    }

    // The sanity gate; see the doc comment.
    let dev = loop_idx
        .iter()
        .filter_map(|nt| atom(&out[nt], "C1'").map(|c| dist(*c, pos_ang[*nt])))
        .fold(f64::NEG_INFINITY, f64::max);
    if dev.is_finite() && dev > HAIRPIN_MAX_SITE_DEV_ANG {
        return Placed::new();
    }
    out
}

/// Place unpaired nucleotides between two placed neighbours.
///
/// Superposes one monomer per nucleotide on its relaxed C1' site, oriented toward the neighbours' P/O3'; not a torsion-closing builder (see [`crate::repair::backbone_defects`]).
pub fn place_linker(
    idx: &[usize],
    prev_nt: Option<usize>,
    next_nt: Option<usize>,
    pos_ang: &[Vec3],
    seq: &[char],
    placed: &Placed,
    lib: &BTreeMap<char, Residue>,
) -> Result<Placed> {
    let mut out = Placed::new();
    for &nt in idx {
        let base = lib_base(match seq.get(nt) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'A',
        });
        let mono = monomer_primed(lib, base)?;
        let aft = next_nt.and_then(|k| placed.get(&k)).and_then(|r| atom(r, "P"));
        let bef = prev_nt.and_then(|k| placed.get(&k)).and_then(|r| atom(r, "O3'"));
        let tgt = pos_ang[nt];

        // Local frame: x toward the downstream neighbour, z from the upstream one.
        let x0 = match (aft, bef) {
            (Some(a), _) => sub(*a, tgt),
            (None, Some(b)) => sub(tgt, *b),
            (None, None) => [1.0, 0.0, 0.0],
        };
        let x = normalized(x0, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let refv = bef.map_or([0.0, 0.0, 1.0], |b| sub(tgt, *b));
        let zr = {
            let d = dot(refv, x);
            [refv[0] - x[0] * d, refv[1] - x[1] * d, refv[2] - x[2] * d]
        };
        let z = normalized(zr, 1e-9).unwrap_or_else(|| cross(x, [0.0, 0.0, 1.0]));
        // Rows: x, cross(z, x), z.
        let f: Mat3 = [x, cross(z, x), z];

        // The monomer's own O3' direction from C1', to align with x.
        let c1 = *atom(&mono, "C1'").expect("monomer has C1'");
        let o3 = sub(*atom(&mono, "O3'").expect("monomer has O3'"), c1);
        let mx = normalized(o3, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let p = sub(*atom(&mono, "P").expect("monomer has P"), c1);
        let mzr = {
            let d = dot(p, mx);
            [p[0] - mx[0] * d, p[1] - mx[1] * d, p[2] - mx[2] * d]
        };
        let mz = normalized(mzr, 1e-9).unwrap_or_else(|| cross(mx, [0.0, 0.0, 1.0]));
        let fm: Mat3 = [mx, cross(mz, mx), mz];
        // R maps the monomer frame onto the target frame.
        let r = rnatwine_core::linalg::matmul(&rnatwine_core::linalg::transpose(&f), &fm);

        let res: Residue = mono
            .iter()
            .map(|(a, v)| {
                let d = mat_vec(&r, sub(*v, c1));
                (a.clone(), [d[0] + tgt[0], d[1] + tgt[1], d[2] + tgt[2]])
            })
            .collect();
        out.insert(nt, res);
    }
    Ok(out)
}

/// Place 1-2 bp paired runs by inheriting the base frame of the helix they abut.
///
/// A lone pair has no axis of its own, so the donor pair is chosen by distance (8.0 Å cutoff) from already-placed pairs, not by index, since the index-nearest pair can be across a crossover.
pub fn place_short_paired_runs(
    case: &RelaxationCase,
    placed: &Placed,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<(Placed, usize)> {
    let mut pairs: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in &case.pairs {
        pairs.insert(a, b);
        pairs.insert(b, a);
    }
    let in_stack: BTreeSet<usize> = placed.keys().copied().collect();
    let todo: Vec<usize> = pairs
        .keys()
        .copied()
        .filter(|i| !in_stack.contains(i) && !in_stack.contains(&pairs[i]))
        .collect();

    // Runs of consecutive indices whose partners also step down by one — i.e. a
    // contiguous paired run, not merely contiguous indices.
    let mut runs: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    for &i in &todo {
        let cont = cur.last().is_some_and(|&p| {
            i == p + 1 && pairs.get(&i).copied() == pairs.get(&p).and_then(|v| v.checked_sub(1))
        });
        if cont {
            cur.push(i);
        } else {
            if !cur.is_empty() {
                runs.push(std::mem::take(&mut cur));
            }
            cur = vec![i];
        }
    }
    if !cur.is_empty() {
        runs.push(cur);
    }

    let mut out = Placed::new();
    let mut n_done = 0usize;
    for run in &runs {
        if run.len() > 2 {
            continue; // a real stack; not this function's job
        }
        let mut donor: Option<usize> = None;
        let mut best_d = 1e9f64;
        for d in 1..=SHORT_RUN_DONOR_WINDOW {
            for j in [run[0].checked_sub(d), Some(run[run.len() - 1] + d)].into_iter().flatten() {
                if !placed.contains_key(&j) {
                    continue;
                }
                let Some(&pj) = pairs.get(&j) else { continue };
                if !placed.contains_key(&pj) || j >= pos_ang.len() {
                    continue;
                }
                let near = if j.abs_diff(run[0]) <= j.abs_diff(run[run.len() - 1]) {
                    run[0]
                } else {
                    run[run.len() - 1]
                };
                let sep = dist(pos_ang[j], pos_ang[near]);
                if sep < best_d {
                    best_d = sep;
                    donor = Some(j);
                }
            }
        }
        let (Some(donor), true) = (donor, best_d <= 8.0) else {
            continue;
        };
        let dj = pairs[&donor];
        let (ra, rb) = (&placed[&donor], &placed[&dj]);
        if atom(ra, "C1'").is_none() || atom(rb, "C1'").is_none() {
            continue;
        }

        // A 2-bp ideal duplex: pair 0 goes on the donor, pair 1 becomes the run.
        let sa: String = [donor, run[0]]
            .iter()
            .map(|&i| match seq.get(i) {
                Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
                _ => 'G',
            })
            .collect();
        let (da, db) = build_duplex(lib, &sa)?;
        if da.len() < 2 || db.len() < 2 {
            continue;
        }
        // `tb[0]` is the 5'-most residue of strand b, which partners the LAST
        // residue of a. Not reversed; the superposition below indexes both at 0.
        let ta: Vec<Residue> =
            da.iter().map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect()).collect();
        let tb: Vec<Residue> =
            db.iter().map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect()).collect();

        // Superpose template pair 0 onto the donor pair; atoms missing in either are dropped, not zeroed.
        let mut src: Vec<Vec3> = Vec::new();
        let mut dst: Vec<Vec3> = Vec::new();
        for a in crate::residues::SUGAR_ATOMS {
            if let Some(v) = atom(&ta[0], a) {
                src.push(*v);
            }
        }
        for a in crate::residues::SUGAR_ATOMS {
            if let Some(v) = atom(&tb[0], a) {
                src.push(*v);
            }
        }
        for a in crate::residues::SUGAR_ATOMS {
            if atom(&ta[0], a).is_some() {
                if let Some(v) = atom(ra, a) {
                    dst.push(*v);
                }
            }
        }
        for a in crate::residues::SUGAR_ATOMS {
            if atom(&tb[0], a).is_some() {
                if let Some(v) = atom(rb, a) {
                    dst.push(*v);
                }
            }
        }
        if src.len() != dst.len() || src.len() < 3 {
            continue;
        }
        // Applied in CENTROID form (`R @ (v - sc) + dc`), not `R @ v + t`.
        let sc = rnatwine_core::linalg::mean(&src);
        let dc = rnatwine_core::linalg::mean(&dst);
        let scen: Vec<Vec3> = src.iter().map(|&v| sub(v, sc)).collect();
        let dcen: Vec<Vec3> = dst.iter().map(|&v| sub(v, dc)).collect();
        let (r, _t, _rms) = kabsch(&scen, &dcen);
        let xf = |atoms: &Residue| -> Residue {
            atoms
                .iter()
                .map(|(k, v)| {
                    let d = mat_vec(&r, sub(*v, sc));
                    (k.clone(), [d[0] + dc[0], d[1] + dc[1], d[2] + dc[2]])
                })
                .collect()
        };

        let cand = [(run[0], xf(&ta[1])), (pairs[&run[0]], xf(&tb[1]))];
        let mut wrote = false;
        for (nt, atoms) in cand {
            if placed.contains_key(&nt) || out.contains_key(&nt) {
                continue;
            }
            if let Some(c) = atom(&atoms, "C1'") {
                if nt < pos_ang.len() && dist(*c, pos_ang[nt]) > 6.0 {
                    continue;
                }
            }
            out.insert(nt, atoms);
            wrote = true;
        }
        if wrote {
            n_done += 1;
        }
    }
    Ok((out, n_done))
}

/// Place single-A loop-outs that cross the major groove.
///
/// Each has no partner; it's placed at its relaxed C1' site, oriented to bridge its flanking stack and A:A pair anchors (17.2 Å apart).
pub fn place_loop_outs(
    placed: &Placed,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<Placed> {
    let n = pos_ang.len();
    let mut out = Placed::new();
    for nt in 0..n {
        if placed.contains_key(&nt) {
            continue;
        }
        let (Some(i), j) = (nt.checked_sub(1), nt + 1) else {
            continue;
        };
        if j >= n {
            continue;
        }
        let (Some(pi), Some(pj)) = (placed.get(&i), placed.get(&j)) else {
            continue;
        };
        let (Some(a0), Some(a1)) = (atom(pi, "C1'"), atom(pj, "C1'")) else {
            continue;
        };
        let base = lib_base(match seq.get(nt) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'A',
        });
        let mono = monomer_primed(lib, base)?;

        // Bridge frame: x along anchor-to-anchor, z toward this nucleotide's relaxed site (leans out of the groove).
        let xv = sub(*a1, *a0);
        let Some(x) = normalized(xv, 1e-9) else {
            continue;
        };
        let mid = [0.5 * (a0[0] + a1[0]), 0.5 * (a0[1] + a1[1]), 0.5 * (a0[2] + a1[2])];
        let rad = sub(pos_ang[nt], mid);
        let zr = {
            let d = dot(rad, x);
            [rad[0] - x[0] * d, rad[1] - x[1] * d, rad[2] - x[2] * d]
        };
        let z = normalized(zr, 1e-9).unwrap_or_else(|| cross(x, [0.0, 0.0, 1.0]));
        let f: Mat3 = [x, cross(z, x), z];

        // Monomer frame: x along its own O3'->P span (sign is opposite of
        // `place_linker`'s O3' - C1'), z from C1' toward the base.
        let o3 = sub(
            *atom(&mono, "O3'").expect("monomer has O3'"),
            *atom(&mono, "P").expect("monomer has P"),
        );
        let mx = normalized(o3, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let gl = if base == 'A' || base == 'G' { "N9" } else { "N1" };
        let c1 = *atom(&mono, "C1'").expect("monomer has C1'");
        let bz = sub(*atom(&mono, gl).expect("monomer has its glycosidic N"), c1);
        let mzr = {
            let d = dot(bz, mx);
            [bz[0] - mx[0] * d, bz[1] - mx[1] * d, bz[2] - mx[2] * d]
        };
        let mz = normalized(mzr, 1e-9).unwrap_or_else(|| cross(mx, [0.0, 0.0, 1.0]));
        let fm: Mat3 = [mx, cross(mz, mx), mz];
        let rm = rnatwine_core::linalg::matmul(&rnatwine_core::linalg::transpose(&f), &fm);

        let t = pos_ang[nt];
        out.insert(
            nt,
            mono.iter()
                .map(|(a, v)| {
                    let d = mat_vec(&rm, sub(*v, c1));
                    (a.clone(), [d[0] + t[0], d[1] + t[1], d[2] + t[2]])
                })
                .collect(),
        );
    }
    Ok(out)
}

/// Contiguous runs of the indices in `free`, which must be sorted.
#[must_use]
pub fn contiguous_runs(free: &[usize]) -> Vec<Vec<usize>> {
    let mut runs: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    for &x in free {
        if cur.last().is_some_and(|&p| x == p + 1) {
            cur.push(x);
        } else {
            if !cur.is_empty() {
                runs.push(std::mem::take(&mut cur));
            }
            cur = vec![x];
        }
    }
    if !cur.is_empty() {
        runs.push(cur);
    }
    runs
}

/// Norm helper used by the placement passes' guards.
#[must_use]
pub fn dev(a: Vec3, b: Vec3) -> f64 {
    norm(sub(a, b))
}

#[cfg(test)]
#[path = "tests/place.rs"]
mod tests;
