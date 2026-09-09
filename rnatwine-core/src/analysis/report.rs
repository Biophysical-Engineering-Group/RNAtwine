//! Post-relaxation assessment: reports KL formation, clashes, RMSD, and disturbed stacks together.
//!
//! `kl_formed` is a twist-register test at [`TWIST_TOL_DEG`], not a distance test: a loop can close every rung gap and still read unformed if underwound.
//! [`RelaxationReport::kl_split`] separates loops already paired in the export from loops the solver had to close.
//!
//! Per-loop detail is a `Vec<KlDetail>` in `case.kissing_loops` order, not parallel maps; [`RelaxationReport::kl_formed_map`] recovers a key-to-value view.

use std::collections::HashMap;

use crate::geom::{dot, sub, Positions, Vec3};
use crate::io::elastic_build::EdgeClass;
use crate::io::pyfurnace_pk::{UnpairedKl, UnpairedKlClass};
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
/// Python: the `c[2] < 0.45` filter inside `check`.
pub const CLASH_HARD_NM: f64 = 0.45;

/// Twist-register tolerance for [`KlDetail::formed`], degrees.
/// Python: `check(..., twist_tol_deg=5.0)`.
pub const TWIST_TOL_DEG: f64 = 5.0;

/// Per-stack rise change above which a stack counts as disturbed, nm.
pub const RISE_TOL_NM: f64 = 0.02;

/// Worst built rung distance at or below which a loop was already paired in the export, nm.
///
/// Max, not mean: a mean-based test can call a loop closed while its cage is still braced open.
pub const KL_WAS_CLOSED_MAX_NM: f64 = 1.5;

/// Kabsch superposition: `mobile` rotated and translated onto `target`. No
/// scaling; reflection is corrected, so this is a proper rotation.
///
/// # Panics
///
/// Debug-asserts equal lengths.
#[must_use]
pub fn kabsch_align(mobile: &Positions, target: &Positions) -> Positions {
    debug_assert_eq!(mobile.len(), target.len(), "kabsch_align needs matched sets");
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
            [w[0] + tc_centre[0], w[1] + tc_centre[1], w[2] + tc_centre[2]]
        })
        .collect();
    Positions::from_rows(&moved)
}

/// The rotation carrying already-centred `src` onto already-centred `dst`.
///
/// `R = Vᵀ diag(1, 1, d) Uᵀ` with `d = sign(det(Vᵀ Uᵀ))`, from the SVD of `H = srcᵀ dst`.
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
    // V from SVD of H, U from SVD of Hᵀ - the `H v_k / sigma_k` shortcut is unstable when H is near-singular.
    let hrows: [Vec3; 3] = [h[0], h[1], h[2]];
    let ht = transpose(&h);
    let htrows: [Vec3; 3] = [ht[0], ht[1], ht[2]];
    let (vt, _sig) = crate::linalg::svd_right(&hrows);
    let (ut_rows, _sig_t) = crate::linalg::svd_right(&htrows);
    // Singular-vector signs are independent between the two decompositions, so pair them: `u_kᵀ H v_k` must be `+sigma_k`. A degenerate direction leaves this near 0, which is the underdetermined case, not an error.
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

/// Project onto principal axes, so a flat origami lies in the xy plane. `reference` supplies the frame when given; otherwise `pos` is its own reference.
///
/// Axis signs are arbitrary and not reproducible between runs; this is a viewing transform only, and no metric in [`check`] reads it. A caller needing a reproducible sign must fix one itself.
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

/// Non-bonded nucleotide pairs closer than `cutoff_nm`, sorted by distance. Excludes chain neighbours within `min_chain_sep`, base-paired partners, and the immediate neighbourhood of a pair, which are legitimately close inside a duplex.
///
/// `i + d` can be negative; arithmetic is done in `isize` so an out-of-range key fails to match rather than panicking.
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
        out.push(Clash { i, j, d_nm: crate::geom::norm(sub(pos.row(j), pos.row(i))) });
    }
    out.sort_by(|a, b| a.d_nm.partial_cmp(&b.d_nm).unwrap_or(std::cmp::Ordering::Equal));
    out
}

/// [`clashes_with`] at Python's defaults ([`MIN_CHAIN_SEP`], [`CLASH_CUTOFF_NM`]).
#[must_use]
pub fn clashes(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<Clash> {
    clashes_with(pos, pairs, MIN_CHAIN_SEP, CLASH_CUTOFF_NM)
}

/// Per-stack change in rise per base pair, nm. Zero means the stack moved as a unit; nonzero means it stretched along its own axis.
///
/// Segments shorter than two base pairs return 0.0, never NaN.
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
            [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
        };
        let n = seg.len();
        let r0 = dot(sub(mid(pos_built, n - 1), mid(pos_built, 0)), a0) / (n - 1) as f64;
        let r1 = dot(sub(mid(pos_relaxed, n - 1), mid(pos_relaxed, 0)), a1) / (n - 1) as f64;
        out.push((r1 - r0).abs());
    }
    out
}

/// |net twist deviation| above which a stem is a winding defect, degrees: half a turn,
/// which no elastic relaxation of a stem reaches — a stem that flipped handedness
/// (built +31 deg/step, relaxed -36) reads several hundred.
pub const WINDING_DEFECT_DEG: f64 = 180.0;

/// Axis curvature of every restrained window, degrees per step, at one geometry.
///
/// The observable `solve::curvature` restrains, re-derived here so the report carries it
/// whether or not the term is attached. `scale` must match the term's, or the report
/// describes a different reduction from the one the wall priced. Windows are in
/// `segments` order.
#[must_use]
pub fn stack_curvature_deg(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    scale: crate::solve::curvature::CurvScale,
) -> Vec<f64> {
    use crate::solve::curvature::{curv_windows, curvature, MIN_CURV_BP};
    curv_windows(segments, &[], MIN_CURV_BP, scale)
        .into_iter()
        .filter_map(|(w, _)| curvature(pos, &w).map(f64::to_degrees))
        .collect()
}

/// Median, p90 and max of a curvature list, degrees; all zero for an empty list.
#[must_use]
pub fn curvature_quantiles(deg: &[f64]) -> (f64, f64, f64) {
    if deg.is_empty() {
        return (0.0, 0.0, 0.0);
    }
    let mut v = deg.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let q = |f: f64| v[(((v.len() - 1) as f64) * f).round() as usize];
    (q(0.5), q(0.9), v[v.len() - 1])
}

/// Per-stack net twist deviation, degrees: the sum over the stack's steps of the
/// per-step twist change from built to relaxed, each wrapped to `(-180, 180]`.
///
/// Measured about the one-turn chord for a stack of `twist::MIN_ONE_TURN_BP` or more
/// and about the whole-stack chord below it (`twist::one_turn_chord` clamps), the same
/// observable the adopted twist term restrains, so the number says what the term
/// priced — or, for a stack under the term's floor, what it did not. A stack of fewer
/// than two pairs has no step and reads 0.0.
#[must_use]
pub fn stack_net_twist_deviation(
    pos_built: &Positions,
    pos_relaxed: &Positions,
    segments: &[Vec<(usize, usize)>],
) -> Vec<f64> {
    use crate::solve::twist::{one_turn_chord, phi_and_grad_one_turn};
    segments
        .iter()
        .map(|seg| {
            if seg.len() < 2 {
                return 0.0;
            }
            (0..seg.len() - 1)
                .map(|k| {
                    let (lo, hi) = one_turn_chord(k, seg.len());
                    let step = ((seg[k].0, seg[k].1, seg[k + 1].0, seg[k + 1].1), seg[lo], seg[hi]);
                    let d = phi_and_grad_one_turn(pos_relaxed, step).0
                        - phi_and_grad_one_turn(pos_built, step).0;
                    d.sin().atan2(d.cos()).to_degrees()
                })
                .sum()
        })
        .collect()
}

/// Everything measured about one kissing loop.
/// **Read `formed` together with `gap_ang` and `twist_error_deg`** — `formed`
/// is a register test, and a loop can close every rung and still read `false`.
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
    /// What this loop's twist profile and gap target came from: `"constants"`,
    /// `"KL motif"` or `"bKL motif"`. Loops of one case can differ.
    pub reference: &'static str,
    /// The rung gap this loop is expected to close to, Angstrom.
    pub gap_target_ang: f64,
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
    /// Final over starting L-infinity gradient norm ([`RelaxResult::grad_ratio`]):
    /// how far the minimiser actually got, whatever the label says.
    pub grad_ratio: f64,
    /// A `converged` that is not a minimum ([`RelaxResult::stalled`]): the
    /// function-reduction exit with the ratio above `solve::elastic::STALL_GRAD_RATIO`.
    pub stalled: bool,
    /// Iterations taken.
    pub n_iter: usize,
    /// RMS displacement from the built structure after superposition, nm.
    pub rmsd_nm: f64,
    /// Largest single-nucleotide displacement after superposition, nm.
    pub max_disp_nm: f64,
    /// Shortest crossover edge at the scored geometry, Angstrom; NaN when the design has no `crossov`-class edge, or when every crossover falls just under `CROSSOVER_THRESHOLD_OXU` — a reproduced upstream defect, not a bug here.
    pub crossover_min_ang: f64,
    /// Longest crossover edge, Angstrom; NaN under the same condition.
    pub crossover_max_ang: f64,
    /// Number of `crossov`-class edges.
    pub crossover_n: usize,
    /// Median built span of the crossover edges, nm; NaN when there are none.
    pub crossover_built_nm: f64,
    /// Median rest length of the crossover edges, nm; NaN when there are none.
    pub crossover_rest_nm: f64,
    /// Duplex edges (rung and cross-diagonal) rested off their built length by
    /// `duplex_rest_source = "aform"`. Always 0 under `"built"`.
    ///
    /// Read beside `validate`'s malformed-rung count: that count is how many pairs the
    /// build drew outside the A-form rung band, this is how many rests were moved to
    /// close them, and the two disagree wherever a malformed pair's rung edge was
    /// omitted (a caged kissing loop's pairs) or a cross-diagonal moved without its rung.
    pub duplex_rest_retargeted: usize,
    /// Largest built -> ideal move over those edges, nm; 0.0 when none moved.
    pub duplex_rest_max_move_nm: f64,
    /// Number of backbone-class (covalent, non-crossover) edges.
    pub covalent_n: usize,
    /// Covalent edges whose BUILT length lies outside the wall band around their rest
    /// ([`crate::pipeline::covalent_wall_band`]; `[0.40, 0.75]` nm for a standard step).
    pub covalent_outside_built: usize,
    /// The same count at the scored geometry.
    pub covalent_outside_relaxed: usize,
    /// Longest covalent edge at the scored geometry, nm; NaN when there are none.
    pub covalent_max_nm: f64,
    /// Per-loop detail, in `case.kissing_loops` order.
    pub kl: Vec<KlDetail>,
    /// Half-declared pseudoknot entries, from [`RelaxationCase::unpaired_loops`]: kissing
    /// loops with no partner, restrained by nothing. **Not** in `kl` and so not in
    /// [`Self::kl_total`] — an unpaired KL is not a loop that failed to form.
    pub unpaired_kl: Vec<UnpairedKl>,
    /// Number of helix segments.
    pub stacks_total: usize,
    /// Segments whose rise per base pair moved by more than `rise_tol_nm`.
    pub stacks_disturbed: usize,
    /// Largest per-stack rise change, nm; 0.0 when there are no segments.
    pub worst_rise_change_nm: f64,
    /// Per-stack net twist deviation, degrees, parallel to `case.segments`
    /// ([`stack_net_twist_deviation`]).
    pub net_twist_deviation_deg: Vec<f64>,
    /// Stacks whose |net twist deviation| exceeds [`WINDING_DEFECT_DEG`]: stems that
    /// wound or unwound by more than half a turn, a ladder or a handedness flip.
    pub winding_defects: usize,
    /// Per-stack rise change, parallel to `case.segments`; identifies which
    /// stack an aggregate count disagreement is about.
    pub rise_change_nm: Vec<f64>,
    /// Non-bonded contacts closer than [`CLASH_HARD_NM`].
    pub n_clashes_045: usize,
    /// Closest non-bonded contact, nm; NaN when none is within
    /// [`CLASH_CUTOFF_NM`].
    pub closest_nonbonded_nm: f64,
    /// Every contact within [`CLASH_CUTOFF_NM`], sorted by distance.
    pub clash_pairs: Vec<Clash>,
    /// The rung gap a formed loop is expected to close to, Angstrom: 10 x
    /// `KL_TARGET_NM`, or the KL motif rung when the case carries motif references. A
    /// loop on the bKL motif has its own on [`KlDetail::gap_target_ang`].
    pub kl_gap_target_ang: f64,
    /// Per-window axis curvature at the scored geometry, degrees
    /// ([`stack_curvature_deg`]).
    pub curvature_deg: Vec<f64>,
    /// The same at the as-built geometry.
    pub curvature_built_deg: Vec<f64>,
    /// `(above CURV_THRESHOLD_DEG, above CURV_CEILING_DEG)` at build.
    pub curvature_exceed_built: (usize, usize),
    /// The same counts at the scored geometry.
    pub curvature_exceed_relaxed: (usize, usize),
    /// Where the twist reference and gap target came from: `"constants"` or `"motif"`.
    /// Under `"motif"` each [`KlDetail::reference`] names the motif that scored that loop.
    pub kl_reference_source: &'static str,
}

impl RelaxationReport {
    /// The termination label with the stall qualifier when it applies. Print this,
    /// not `termination.as_str()`, wherever the label reaches a reader.
    #[must_use]
    pub fn termination_label(&self) -> String {
        self.termination.label_with_stall(self.stalled, self.grad_ratio)
    }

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

    /// Formed counts split by loop history: a loop already paired in the export
    /// and one the solver had to travel are different outcomes, and reporting
    /// one number for both can make a good result read as a bad one.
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

    /// The unpaired-KL line for the relax report: how many kissing loops have no partner,
    /// and which. `None` when there are none, so a design without any reports as before.
    ///
    /// Belongs beside the `KL formed` line, never inside its fraction.
    #[must_use]
    pub fn unpaired_kl_line(&self) -> Option<String> {
        if self.unpaired_kl.is_empty() {
            return None;
        }
        let keys: Vec<String> = self
            .unpaired_kl
            .iter()
            .map(|u| match u.range {
                Some((a, b)) => format!("{} [{a}-{b}] {}", u.key, u.class.as_str()),
                None => format!("{} [no range] {}", u.key, u.class.as_str()),
            })
            .collect();
        Some(format!(
            "KL unpaired       {}, unrestrained   ({})   [no partner declared, so no cage, \
             no register restraint and no formed test — NOT part of the KL formed \
             fraction above]",
            self.unpaired_kl.len(),
            keys.join("; ")
        ))
    }

    /// The line for unpaired entries whose range the dot-bracket DOES pair to another
    /// region: this model drops an interaction the design declares. `None` when there are
    /// none.
    ///
    /// Worded so it cannot be read as a restatement of [`Self::unpaired_kl_line`] — a
    /// loop with nowhere to go and a loop whose partner is programmed elsewhere are
    /// different findings.
    #[must_use]
    pub fn unpaired_kl_partner_line(&self) -> Option<String> {
        let with: Vec<&UnpairedKl> = self
            .unpaired_kl
            .iter()
            .filter(|u| u.class == UnpairedKlClass::PartnerInStructure)
            .collect();
        if with.is_empty() {
            return None;
        }
        let keys: Vec<String> = with
            .iter()
            .map(|u| match u.range {
                Some((a, b)) => format!("{} [{a}-{b}]", u.key),
                None => u.key.clone(),
            })
            .collect();
        Some(format!(
            "*** {} UNPAIRED KL(S) HAVE A PARTNER IN THE DOT-BRACKET: {}. The structure \
             pairs that range to another region, so THIS MODEL LEAVES OUT AN INTERACTION \
             THE DESIGN DECLARES. Check whether the partner is programmed under a \
             separate pseudoknot key. ***",
            with.len(),
            keys.join(", ")
        ))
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
        self.kl.iter().map(|k| (k.key.clone(), k.twist_error_deg)).collect()
    }

    /// Python's `kl_was_closed` dict.
    #[must_use]
    pub fn kl_was_closed_map(&self) -> HashMap<String, bool> {
        self.kl.iter().map(|k| (k.key.clone(), k.was_closed)).collect()
    }

    /// One-line summary.
    ///
    /// The label is spelled out — `PLATEAU AT CAP`, `ABNORMAL TERMINATION` — because "capped" read as "converged" is the misreading this module exists to prevent.
    #[must_use]
    pub fn summary(&self) -> String {
        let label = match self.termination {
            Termination::Converged => "converged",
            Termination::IterationCap => "PLATEAU AT CAP",
            Termination::Abnormal => "ABNORMAL TERMINATION",
        };
        let s = self.kl_split();
        // Absent rather than zero: the fragment appears only for a design that has one.
        let unpaired = if self.unpaired_kl.is_empty() {
            String::new()
        } else {
            format!(
                " | KLs unpaired {} ({} with a dot-bracket partner)",
                self.unpaired_kl.len(),
                self.unpaired_kl
                    .iter()
                    .filter(|u| u.class == UnpairedKlClass::PartnerInStructure)
                    .count()
            )
        };
        format!(
            "{} nt | E {:.4} ({}, {} iter) | RMSD {:.3} nm | crossovers {:.2}-{:.2} A | \
             KLs formed {}/{} (pre {}/{}, travelled {}/{}){} | stacks disturbed {}/{}, winding \
             defects {} | clashes<0.45nm {}",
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
            unpaired,
            self.stacks_disturbed,
            self.stacks_total,
            self.winding_defects,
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
    /// Which curvature reduction the report describes. Must match the run's
    /// `curvature_scale` flag, or the two disagree about what a reading means.
    pub curvature_scale: crate::solve::curvature::CurvScale,
}

impl Default for CheckOptions {
    fn default() -> Self {
        Self {
            twist_tol_deg: TWIST_TOL_DEG,
            rise_tol_nm: RISE_TOL_NM,
            curvature_scale: crate::solve::curvature::CurvScale::default(),
        }
    }
}

/// Assess a relaxation result against the as-built structure.
///
/// `termination` must be `'converged' | 'iteration_cap' | 'abnormal'`; only `'converged'` counts - a capped run is not a gradient-converged minimum.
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
    let disp: Vec<f64> =
        (0..pos_b.len()).map(|i| crate::geom::norm(sub(aligned.row(i), pos_b.row(i)))).collect();

    // Crossover edge lengths at the scored geometry, Angstrom, plus the built span and
    // rest each one was given. The case's edges are the model's first edges, in order.
    let mut cx_min = f64::INFINITY;
    let mut cx_max = f64::NEG_INFINITY;
    let mut cx_built = Vec::new();
    let mut cx_rest = Vec::new();
    for (k, (&(a, b), &cls)) in case.edges.iter().zip(case.edge_class.iter()).enumerate() {
        if cls == EdgeClass::Crossov {
            let l = pos_r.dist(a, b);
            cx_min = cx_min.min(l);
            cx_max = cx_max.max(l);
            cx_built.push(pos_b.dist(a, b));
            cx_rest.push(case.model.stretch.rest_len[k]);
        }
    }
    // Covalent steps against the wall band, at both geometries, whether or not the
    // wall is attached: the count is the diagnostic the wall exists to drive down.
    let band = crate::pipeline::covalent_wall_band();
    let mut cov_n = 0;
    let mut cov_out_built = 0;
    let mut cov_out_relaxed = 0;
    let mut cov_max = f64::NAN;
    for (k, (&(a, b), &cls)) in case.edges.iter().zip(case.edge_class.iter()).enumerate() {
        if cls == EdgeClass::Backbone {
            let rest = case.model.stretch.rest_len[k];
            cov_n += 1;
            cov_out_built += usize::from(band.overshoot(pos_b.dist(a, b) - rest) != 0.0);
            let l = pos_r.dist(a, b);
            cov_out_relaxed += usize::from(band.overshoot(l - rest) != 0.0);
            cov_max = if cov_max.is_nan() { l } else { cov_max.max(l) };
        }
    }
    let any_cx = !cx_built.is_empty();
    let (cx_min, cx_max) =
        if any_cx { (cx_min * 10.0, cx_max * 10.0) } else { (f64::NAN, f64::NAN) };
    let crossover_built_nm = crate::io::elastic_build::median(&mut cx_built);
    let crossover_rest_nm = crate::io::elastic_build::median(&mut cx_rest);

    // An explicit reference wins; then the case's motif references, loop by loop (a bKL
    // carries its own); then the constants.
    let (reference, gap_target_nm, reference_source): (&[f64], f64, &'static str) =
        match (twist_reference, case.kl_motif.as_ref()) {
            (Some(r), _) => (r, crate::units::KL_TARGET_NM, "constants"),
            (None, Some(m)) => (&m.twist_profile_deg, m.rung_nm, "motif"),
            (None, None) => (&KL_REFERENCE_TWIST_DEG, crate::units::KL_TARGET_NM, "constants"),
        };
    let per_loop = |key: &str| -> (&[f64], f64, &'static str) {
        match (twist_reference, case.kl_motif.as_ref()) {
            (None, Some(m)) => {
                let r = m.for_loop(key);
                (r.twist_profile_deg, r.rung_nm, r.source)
            }
            _ => (reference, gap_target_nm, reference_source),
        }
    };
    let kl: Vec<KlDetail> = case
        .kissing_loops
        .iter()
        .map(|loop_| {
            let (reference, gap_target_nm, reference_source) = per_loop(&loop_.key);
            // Python: `np.mean([...])` — sum in pair order, then divide.
            let sum: f64 = loop_
                .pairs
                .iter()
                .map(|&(i, j)| crate::geom::norm(sub(pos_r.row(j), pos_r.row(i))))
                .sum();
            let d = sum / loop_.pairs.len() as f64;
            let err = twist_error_with(pos_r, &loop_.pairs, reference);
            // Was this loop already closed? Judged by the WORST rung - see `KL_WAS_CLOSED_MAX_NM`.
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
                reference: reference_source,
                gap_target_ang: gap_target_nm * 10.0,
            }
        })
        .collect();

    let rise = stack_rise_change(pos_b, pos_r, &case.segments);
    let net_twist = stack_net_twist_deviation(pos_b, pos_r, &case.segments);
    let winding_defects = net_twist.iter().filter(|d| d.abs() > WINDING_DEFECT_DEG).count();
    // Axis curvature at both geometries, so the report says what the cap moved.
    let curv_b = stack_curvature_deg(pos_b, &case.segments, opts.curvature_scale);
    let curv_r = stack_curvature_deg(pos_r, &case.segments, opts.curvature_scale);
    let count = |v: &[f64]| {
        (
            v.iter().filter(|&&x| x > crate::solve::curvature::CURV_THRESHOLD_DEG).count(),
            v.iter().filter(|&&x| x > crate::solve::curvature::CURV_CEILING_DEG).count(),
        )
    };
    let (curv_ex_b, curv_ex_r) = (count(&curv_b), count(&curv_r));
    let cl = clashes(pos_r, &case.pairs);
    let n_hard = cl.iter().filter(|c| c.d_nm < CLASH_HARD_NM).count();

    let mean_sq: f64 = disp.iter().map(|d| d * d).sum::<f64>() / disp.len() as f64;

    RelaxationReport {
        n_nt: pos_b.len(),
        energy_final: result.energy,
        converged: result.termination == Termination::Converged,
        termination: result.termination,
        grad_ratio: result.grad_ratio(),
        stalled: result.stalled,
        n_iter: result.n_iter,
        rmsd_nm: mean_sq.sqrt(),
        max_disp_nm: disp.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        crossover_min_ang: cx_min,
        crossover_max_ang: cx_max,
        crossover_n: cx_built.len(),
        crossover_built_nm,
        crossover_rest_nm,
        duplex_rest_retargeted: case.duplex_retarget.len(),
        duplex_rest_max_move_nm: case.duplex_retarget.max_move_nm,
        covalent_n: cov_n,
        covalent_outside_built: cov_out_built,
        covalent_outside_relaxed: cov_out_relaxed,
        covalent_max_nm: cov_max,
        kl,
        unpaired_kl: case.unpaired_loops.clone(),
        stacks_total: case.segments.len(),
        stacks_disturbed: rise.iter().filter(|&&r| r > opts.rise_tol_nm).count(),
        worst_rise_change_nm: if rise.is_empty() {
            0.0
        } else {
            rise.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        },
        rise_change_nm: rise,
        net_twist_deviation_deg: net_twist,
        winding_defects,
        curvature_deg: curv_r,
        curvature_built_deg: curv_b,
        curvature_exceed_built: curv_ex_b,
        curvature_exceed_relaxed: curv_ex_r,
        n_clashes_045: n_hard,
        closest_nonbonded_nm: cl.first().map_or(f64::NAN, |c| c.d_nm),
        clash_pairs: cl,
        kl_gap_target_ang: gap_target_nm * 10.0,
        kl_reference_source: reference_source,
    }
}

/// Did the solver stop because it ran out of iterations?
///
/// Read from L-BFGS-B's own termination message, not by comparing `n_iter` against an assumed cap.
#[must_use]
pub fn hit_iteration_cap(message: &str) -> bool {
    let m = message.to_uppercase();
    m.contains("ITERATION") && m.contains("LIMIT")
}

/// Classify how a solve ended: `converged`, `iteration_cap` or `abnormal`.
#[must_use]
pub fn termination(message: &str, ok: bool, grad_norm: Option<f64>) -> Termination {
    Termination::classify(hit_iteration_cap(message), message, ok, grad_norm)
}

/// Per-nucleotide rotation carrying the built neighbourhood onto the new one.
///
/// Kabsch fit over a local window; fewer than three neighbours falls back to the identity.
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
        // The Kabsch rotation taking A onto B — see `kabsch_rotation`.
        out[i] = kabsch_rotation(&ac, &bc);
    }
    out
}

/// Signed volume of the first four domain centroids. UNRELIABLE: do not gate on the sign without checking the centroids are not coplanar.
///
/// Use [`kl_antiparallel`] instead to detect a loop closed in the wrong orientation. Returns NaN with fewer than four domains.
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

/// Dot product of the two loop halves' axes. A formed KL is near -1.
///
/// Each vector follows its own strand's 5'->3' direction, not pair-list position - the pair list runs `(a, b)` with `a` ascending, `b` descending.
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
        // The 5'->3' run: sort by nucleotide index, then last minus first.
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
#[path = "../tests/analysis_report.rs"]
mod tests;
