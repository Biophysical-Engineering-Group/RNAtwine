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

/// ABSOLUTE backbone step-length distribution of one class, nm.
///
/// Absolute, not a deviation from rest: a step the design drew long carries a long rest,
/// so a rest-relative test reports it as satisfied. That is the population these numbers
/// exist to expose, and it is why they are reported beside the rest-relative band count
/// rather than instead of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepStats {
    /// Steps in the class.
    pub n: usize,
    /// Median length, nm; 0.0 for an empty class.
    pub median: f64,
    /// 90th percentile, nm.
    pub p90: f64,
    /// 99th percentile, nm.
    pub p99: f64,
    /// Longest step, nm.
    pub max: f64,
    /// The deposit envelope [`Self::over`] counts against, nm.
    pub envelope_nm: f64,
    /// Steps longer than [`Self::envelope_nm`].
    pub over: usize,
}

impl StepStats {
    /// Quantiles of `len`, which is sorted in place, against `envelope_nm`.
    #[must_use]
    pub fn of(len: &mut [f64], envelope_nm: f64) -> Self {
        if len.is_empty() {
            return Self { n: 0, median: 0.0, p90: 0.0, p99: 0.0, max: 0.0, envelope_nm, over: 0 };
        }
        len.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let q = |f: f64| len[(((len.len() - 1) as f64) * f).round() as usize];
        Self {
            n: len.len(),
            median: q(0.5),
            p90: q(0.9),
            p99: q(0.99),
            max: len[len.len() - 1],
            envelope_nm,
            over: len.iter().filter(|&&x| x > envelope_nm).count(),
        }
    }
}

/// Backbone step lengths split by whether BOTH endpoints are paired.
///
/// The two classes have different deposit envelopes and different physics — a paired step
/// is a duplex step, an unpaired one is a hinge — so a pooled figure describes neither.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepSplit {
    /// Steps with both endpoints paired in the dot-bracket.
    pub helical: StepStats,
    /// Steps with either endpoint unpaired.
    pub linker: StepStats,
}

/// [`StepSplit`] of the backbone-class edges at `pos`.
#[must_use]
pub fn step_split(
    pos: &Positions,
    edges: &[(usize, usize)],
    edge_class: &[EdgeClass],
    pairs: &[(usize, usize)],
) -> StepSplit {
    let paired: std::collections::HashSet<usize> =
        pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let (mut hel, mut lnk) = (Vec::new(), Vec::new());
    for (&(a, b), &cls) in edges.iter().zip(edge_class.iter()) {
        if cls != EdgeClass::Backbone {
            continue;
        }
        let l = pos.dist(a, b);
        if paired.contains(&a) && paired.contains(&b) {
            hel.push(l);
        } else {
            lnk.push(l);
        }
    }
    StepSplit {
        helical: StepStats::of(&mut hel, crate::units::DEPOSIT_HELICAL_STEP_MAX_NM),
        linker: StepStats::of(&mut lnk, crate::units::SS_LINKER_STEP_UPPER_NM),
    }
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
    /// Candidate rests a caged motif owns outright (both endpoints motif-governed), left
    /// at their built length.
    pub duplex_rest_motif_owned: usize,
    /// Candidate rests straddling a cage boundary (exactly one endpoint motif-governed),
    /// left at their built length under [`crate::model::build::BoundaryRule::Built`].
    pub duplex_rest_boundary: usize,
    /// Number of backbone-class (covalent, non-crossover) edges.
    pub covalent_n: usize,
    /// Covalent edges whose BUILT length lies outside the wall band around their rest
    /// ([`crate::pipeline::covalent_wall_band`]; `[0.40, 0.75]` nm for a standard step).
    pub covalent_outside_built: usize,
    /// The same count at the scored geometry.
    pub covalent_outside_relaxed: usize,
    /// Longest covalent edge at the scored geometry, nm; NaN when there are none.
    pub covalent_max_nm: f64,
    /// ABSOLUTE backbone step lengths at the BUILT geometry, split helical/linker.
    /// Independent of every rest, so it sees the steps the moving band cannot.
    pub step_abs_built: StepSplit,
    /// The same at the scored geometry.
    pub step_abs_relaxed: StepSplit,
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
    /// Domain orientations at the BUILT geometry, on the design's own topology.
    pub pose_built: DomainPose,
    /// The same at the scored geometry. **The fold metric.** An energy that fell while
    /// these angles did not move is not a fold, and a clash count says nothing about it.
    pub pose: DomainPose,
    /// Equal-thirds reduction of the same two geometries, `(built, scored)`: the
    /// fallback partition, reported alongside so a topology split that finds a different
    /// number of bodies can still be compared against a thirds measurement.
    pub pose_thirds: (DomainPose, DomainPose),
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

    // The pose partition is a property of the design, so it is derived once and both
    // geometries are measured on the SAME domains — a split re-derived at the relaxed
    // geometry would move the bodies and the angles together and read as no change.
    let (pose_dom, pose_src) = case_pose_domains(case);
    let thirds = sequence_thirds(pos_b.len());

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
        duplex_rest_motif_owned: case.duplex_retarget.n_motif_owned,
        duplex_rest_boundary: case.duplex_retarget.n_boundary,
        covalent_n: cov_n,
        covalent_outside_built: cov_out_built,
        covalent_outside_relaxed: cov_out_relaxed,
        covalent_max_nm: cov_max,
        step_abs_built: step_split(pos_b, &case.edges, &case.edge_class, &case.pairs),
        step_abs_relaxed: step_split(pos_r, &case.edges, &case.edge_class, &case.pairs),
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
        pose_built: domain_pose(pos_b, &pose_dom, pose_src),
        pose: domain_pose(pos_r, &pose_dom, pose_src),
        pose_thirds: (
            domain_pose(pos_b, &thirds, PoseDomainSource::SequenceThirds),
            domain_pose(pos_r, &thirds, PoseDomainSource::SequenceThirds),
        ),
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

// ─── domain pose ────────────────────────────────────────────────────────────

/// Smallest arc, in nucleotides, that enters the pose metric as a domain.
///
/// Cutting the chain at a travelled loop's own sites leaves the loop arcs themselves
/// behind as 30-40 nt fragments; they are parts of the interface, not bodies whose
/// orientation says anything about the fold.
pub const POSE_DOMAIN_MIN_NT: usize = 100;

/// Ratio of first to second singular value below which a domain's principal axis is
/// not a direction.
///
/// A globular body has no axis, and reporting one as though it did would put a
/// meaningless angle in the acceptance test. Reported as `axis_defined = false`
/// rather than suppressed, so a design whose domains are not rod-like says so.
pub const POSE_AXIS_MIN_RATIO: f64 = 1.5;

/// One domain's principal axis at one geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct DomainAxis {
    /// Nucleotides in the domain.
    pub n_nt: usize,
    /// Lowest and highest nucleotide index in it, so a reader can place it on the chain.
    pub span_nt: (usize, usize),
    /// Unit first principal axis. Sign is arbitrary; every angle below is unsigned.
    pub axis: Vec3,
    /// First over second singular value. Below [`POSE_AXIS_MIN_RATIO`] the axis is
    /// not a direction.
    pub axis_ratio: f64,
    /// Radius of gyration of this domain alone, nm.
    pub rg_nm: f64,
}

impl DomainAxis {
    /// Whether the first principal axis is separated enough from the second to be read
    /// as a direction.
    #[must_use]
    pub fn axis_defined(&self) -> bool {
        self.axis_ratio >= POSE_AXIS_MIN_RATIO
    }
}

/// Domains above which [`DomainPose::compact`] prints angle quantiles instead of the
/// full pairwise list.
///
/// Four domains is six angles, which still reads; the solver's own partition runs to
/// dozens and its full list is not a report line.
pub const POSE_PAIR_LIST_MAX: usize = 4;

/// How the domains entering a [`DomainPose`] were derived.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PoseDomainSource {
    /// Arcs of the chain cut at the sites of every loop that still has to travel, then
    /// re-merged through the cages of the loops already formed and through crossover
    /// edges. The design's own declared interactions, so no geometry enters the split.
    TravelledArcs,
    /// Equal contiguous thirds of the chain. The fallback, and what the first
    /// diagnosis of this design was measured with, so the two are comparable.
    SequenceThirds,
    /// The SOLVER's own partition: helical stacks of at least `min_bp` base pairs,
    /// grouped by mechanical connectivity through
    /// [`crate::solve::junction::domain_groups`]. This is the decomposition the
    /// domain-bend drive moves as rigid bodies, so a pose measured on it is a pose of
    /// the bodies that actually turn.
    SolverDomains,
}

impl PoseDomainSource {
    /// The short label the report prints.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::TravelledArcs => "travelled-loop arcs",
            Self::SequenceThirds => "sequence thirds",
            Self::SolverDomains => "solver domains",
        }
    }
}

/// Domain orientations and structure size at one geometry.
///
/// The pairwise angles are the fold coordinate: a design whose parts must swing
/// together reads near 0 degrees while they are still parallel, whatever its energy.
/// Angles are unsigned and in `[0, 90]`, because a principal axis has no sign.
#[derive(Debug, Clone, PartialEq)]
pub struct DomainPose {
    /// Where the domains came from.
    pub source: PoseDomainSource,
    /// One entry per domain, in chain order.
    pub domains: Vec<DomainAxis>,
    /// `(i, j, angle_deg)` for every domain pair, `i < j`, in index order.
    pub pair_angles_deg: Vec<(usize, usize, f64)>,
    /// Radius of gyration of the whole structure, nm.
    pub rg_nm: f64,
    /// Largest distance between any two nucleotides, nm.
    pub span_nm: f64,
}

impl DomainPose {
    /// One line: the pairwise angles, then Rg and span.
    #[must_use]
    pub fn line(&self) -> String {
        let angles: Vec<String> = self
            .pair_angles_deg
            .iter()
            .map(|&(i, j, a)| format!("D{}-D{} {a:.1}", i + 1, j + 1))
            .collect();
        format!(
            "{} domain(s) [{}]; {}; Rg {:.2} nm, span {:.2} nm",
            self.domains.len(),
            self.source.as_str(),
            if angles.is_empty() { "no domain pair".to_string() } else { angles.join(", ") },
            self.rg_nm,
            self.span_nm
        )
    }

    /// One line, with the pairwise angles reduced to median/p90/max once the partition
    /// has more than [`POSE_PAIR_LIST_MAX`] domains.
    ///
    /// A partition of D domains has D(D-1)/2 angles, so the full list stops being
    /// readable well before it stops being meaningful; the quantiles are over the same
    /// numbers `pair_angles_deg` holds, and the largest pair is named beside them so the
    /// line still identifies WHICH pair is turning.
    #[must_use]
    pub fn compact(&self) -> String {
        if self.domains.len() <= POSE_PAIR_LIST_MAX {
            return self.line();
        }
        let mut a: Vec<f64> = self.pair_angles_deg.iter().map(|&(_, _, x)| x).collect();
        a.sort_by(f64::total_cmp);
        let q = |f: f64| {
            a.get(((a.len() - 1) as f64 * f).round() as usize).copied().unwrap_or(f64::NAN)
        };
        let worst = self.pair_angles_deg.iter().copied().fold((0, 0, f64::NEG_INFINITY), |m, x| {
            if x.2 > m.2 {
                x
            } else {
                m
            }
        });
        format!(
            "{} domain(s) [{}]; {} pair angle(s) median/p90/max {:.1}/{:.1}/{:.1} deg,              worst D{}-D{} {:.1}; Rg {:.2} nm, span {:.2} nm",
            self.domains.len(),
            self.source.as_str(),
            a.len(),
            q(0.5),
            q(0.9),
            q(1.0),
            worst.0 + 1,
            worst.1 + 1,
            worst.2,
            self.rg_nm,
            self.span_nm
        )
    }

    /// Largest pairwise angle, degrees; 0.0 when there is no pair.
    #[must_use]
    pub fn max_angle_deg(&self) -> f64 {
        self.pair_angles_deg.iter().map(|&(_, _, a)| a).fold(0.0_f64, f64::max)
    }
}

/// Radius of gyration about the centroid, nm.
#[must_use]
pub fn radius_of_gyration(pos: &Positions, idx: &[usize]) -> f64 {
    if idx.is_empty() {
        return f64::NAN;
    }
    let rows: Vec<Vec3> = idx.iter().map(|&i| pos.row(i)).collect();
    let c = crate::linalg::mean(&rows);
    let s: f64 = rows.iter().map(|&r| crate::geom::norm(sub(r, c)).powi(2)).sum();
    (s / rows.len() as f64).sqrt()
}

/// Largest distance between any two nucleotides, nm.
///
/// The full pairwise maximum, not twice the largest radius from the centroid: the two
/// differ on a bent structure, and the count this is compared against is the diameter.
#[must_use]
pub fn max_pairwise_nm(pos: &Positions) -> f64 {
    let n = pos.len();
    let mut worst = 0.0_f64;
    for i in 0..n {
        let a = pos.row(i);
        for j in (i + 1)..n {
            let d = crate::geom::norm(sub(pos.row(j), a));
            if d > worst {
                worst = d;
            }
        }
    }
    worst
}

/// Measure the pose of a given domain partition at one geometry.
///
/// Domains with fewer than two nucleotides are dropped rather than given a degenerate
/// axis; the indices in `pair_angles_deg` refer to the domains that survive.
#[must_use]
pub fn domain_pose(
    pos: &Positions,
    domains: &[Vec<usize>],
    source: PoseDomainSource,
) -> DomainPose {
    let mut out: Vec<DomainAxis> = Vec::new();
    for idx in domains {
        if idx.len() < 2 {
            continue;
        }
        let rows: Vec<Vec3> = idx.iter().map(|&i| pos.row(i)).collect();
        let (vt, sig) = crate::linalg::svd_right_centred(&rows);
        let lo = idx.iter().copied().min().unwrap_or(0);
        let hi = idx.iter().copied().max().unwrap_or(0);
        out.push(DomainAxis {
            n_nt: idx.len(),
            span_nt: (lo, hi),
            axis: vt[0],
            axis_ratio: if sig[1] > 0.0 { sig[0] / sig[1] } else { f64::INFINITY },
            rg_nm: radius_of_gyration(pos, idx),
        });
    }
    let mut angles = Vec::new();
    for i in 0..out.len() {
        for j in (i + 1)..out.len() {
            // |dot|, because the sign of a principal axis is arbitrary; the angle is
            // therefore in [0, 90] and an equilateral corner reads 60, not 120.
            let c = dot(out[i].axis, out[j].axis).abs().min(1.0);
            angles.push((i, j, c.acos().to_degrees()));
        }
    }
    let all: Vec<usize> = (0..pos.len()).collect();
    DomainPose {
        source,
        domains: out,
        pair_angles_deg: angles,
        rg_nm: radius_of_gyration(pos, &all),
        span_nm: max_pairwise_nm(pos),
    }
}

/// Equal contiguous thirds of a chain of `n` nucleotides.
///
/// The remainder goes to the last third; an exact split is not what the measurement
/// depends on.
#[must_use]
pub fn sequence_thirds(n: usize) -> Vec<Vec<usize>> {
    if n < 3 {
        return Vec::new();
    }
    let k = n / 3;
    vec![(0..k).collect(), (k..2 * k).collect(), (2 * k..n).collect()]
}

/// Domains for the pose metric, from the design's own declared interactions.
///
/// Cut the chain at every site of every loop that still has to travel, then re-connect
/// what the design already holds together: the cage edges of the loops formed at build,
/// and the crossover edges. The components are the bodies whose relative orientation
/// the travelled loops have to change, and nothing geometric enters the split.
///
/// Returns the components of at least [`POSE_DOMAIN_MIN_NT`] nucleotides, ordered by
/// their lowest nucleotide index. Fewer than two of those means the split says nothing,
/// and the caller should fall back to [`sequence_thirds`] - which is what
/// [`case_pose_domains`] does.
#[must_use]
pub fn travelled_arc_domains(case: &RelaxationCase) -> Vec<Vec<usize>> {
    let n = case.pos_built.len();
    // Which loops still have to travel: openness is the case's own build-time call.
    let travelled: std::collections::HashSet<String> =
        case.open_loops.iter().map(|l| l.key.clone()).collect();
    let mut cut = vec![false; n];
    for loop_ in case.kissing_loops.iter().filter(|l| travelled.contains(&l.key)) {
        for &(i, j) in &loop_.pairs {
            for x in [i, j] {
                if x < n {
                    cut[x] = true;
                }
            }
        }
    }
    let mut uf = crate::solve::junction::UnionFind::new(n);
    // Backbone: consecutive indices, minus the steps that touch a cut site. The chain
    // is one strand per index here, so adjacency in index is adjacency in sequence.
    for i in 1..n {
        if !cut[i] && !cut[i - 1] {
            uf.union(i - 1, i);
        }
    }
    // Base pairs hold a duplex together; a pair is not a cut even at a cut site.
    for &(a, b) in &case.pairs {
        if a < n && b < n {
            uf.union(a, b);
        }
    }
    for (k, &(a, b)) in case.edges.iter().enumerate() {
        if case.edge_class.get(k) == Some(&EdgeClass::Crossov) && a < n && b < n {
            uf.union(a, b);
        }
    }
    // The cages of the loops already formed: those clasps are closed in the input and
    // are what makes two arcs one body.
    for (key, idx) in &case.cage.cage_edges {
        if travelled.contains(key) {
            continue;
        }
        for &e in idx {
            if let Some(&(a, b)) = case.model.stretch.edges.get(e) {
                if a < n && b < n {
                    uf.union(a, b);
                }
            }
        }
    }
    let mut by_root: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for i in 0..n {
        let r = uf.find(i);
        by_root.entry(r).or_default().push(i);
    }
    let mut groups: Vec<Vec<usize>> =
        by_root.into_values().filter(|g| g.len() >= POSE_DOMAIN_MIN_NT).collect();
    groups.sort_by_key(|g| g[0]);
    groups
}

/// The domain partition the report scores, and where it came from.
///
/// [`travelled_arc_domains`] when it separates at least two bodies, and equal thirds
/// otherwise. A design with nothing left to travel has one body by that construction,
/// which is the correct answer and not a failure of the split.
#[must_use]
pub fn case_pose_domains(case: &RelaxationCase) -> (Vec<Vec<usize>>, PoseDomainSource) {
    let arcs = travelled_arc_domains(case);
    if arcs.len() >= 2 {
        (arcs, PoseDomainSource::TravelledArcs)
    } else {
        (sequence_thirds(case.pos_built.len()), PoseDomainSource::SequenceThirds)
    }
}

/// The SOLVER's domain partition, as nucleotide lists.
///
/// Stacks come from [`crate::solve::rigid::helix_segments`] at `min_bp` and are grouped
/// by [`crate::solve::junction::domain_groups`] over THAT list - the same pair of calls
/// the domain-bend drive makes, so the pose is measured on the bodies it moves. Domains
/// of fewer than [`POSE_DOMAIN_MIN_NT`] nucleotides are dropped, which is what keeps a
/// lone short helix out of the pairwise angles.
#[must_use]
pub fn solver_pose_domains(case: &RelaxationCase, min_bp: usize) -> Vec<Vec<usize>> {
    let segs = crate::solve::rigid::helix_segments(&case.pairs, min_bp);
    let groups = crate::solve::junction::domain_groups(
        &case.pos_built,
        &segs,
        &case.edges,
        &case.edge_class,
        true,
    );
    let mut out: Vec<Vec<usize>> = groups
        .iter()
        .map(|g| {
            let set: std::collections::BTreeSet<usize> =
                g.iter().flat_map(|&k| segs[k].iter().flat_map(|&(a, b)| [a, b])).collect();
            set.into_iter().collect::<Vec<usize>>()
        })
        .filter(|g: &Vec<usize>| g.len() >= POSE_DOMAIN_MIN_NT)
        .collect();
    out.sort_by_key(|g| g[0]);
    out
}

/// How far a caged loop sits from the motif geometry its cage rests on.
///
/// The cage's own edges carry the motif's distances, so the deviation of those edges at
/// the relaxed geometry is the misfit between what the design asks of the loop and what
/// the motif prefers — the mechanistic quantity a gap or a register angle is a view of.
#[derive(Debug, Clone, PartialEq)]
pub struct CageMisfit {
    /// The loop key.
    pub key: String,
    /// Cage edges measured.
    pub n_edges: usize,
    /// Root-mean-square deviation from the motif rests, nm.
    pub rms_nm: f64,
    /// Largest single deviation, nm, signed: positive is longer than the motif.
    pub worst_nm: f64,
    /// Which edge that was.
    pub worst_edge: (usize, usize),
}

/// [`CageMisfit`] of every caged loop at `pos`, in cage-map order.
///
/// Empty under a template that lays no cage, which is every template but the motif.
#[must_use]
pub fn cage_misfit(case: &RelaxationCase, pos: &Positions) -> Vec<CageMisfit> {
    let st = &case.model.stretch;
    let mut out = Vec::new();
    for (key, edges) in &case.cage.cage_edges {
        let (mut sq, mut worst, mut worst_edge, mut n) = (0.0f64, 0.0f64, (0, 0), 0usize);
        for &e in edges {
            let (Some(&(i, j)), Some(&rest)) = (st.edges.get(e), st.rest_len.get(e)) else {
                continue;
            };
            let d = pos.dist(i, j) - rest;
            sq += d * d;
            n += 1;
            if d.abs() > worst.abs() {
                worst = d;
                worst_edge = (i, j);
            }
        }
        if n > 0 {
            out.push(CageMisfit {
                key: key.clone(),
                n_edges: n,
                rms_nm: (sq / n as f64).sqrt(),
                worst_nm: worst,
                worst_edge,
            });
        }
    }
    out
}

/// The angle between the two stems a kissing loop joins, degrees; 180 is straight.
///
/// Each stem's direction is the unit vector from the centroid of the base pairs nearest
/// the loop to the centroid of the next ones along, pointing AWAY from the loop, so two
/// coaxial stems read 180 and a folded-back pair reads 0. `n_bp` base pairs go into each
/// centroid; a segment shorter than `2 * n_bp` is not measured, and a loop fewer than two
/// segments reach is not measured at all. Where more than two reach it, the two whose
/// ends sit closest to the loop in sequence are taken.
#[must_use]
pub fn inter_stem_angle_deg(
    case: &RelaxationCase,
    pos: &Positions,
    loop_: &crate::io::pyfurnace_pk::KissingLoop,
    n_bp: usize,
) -> Option<f64> {
    let nts: std::collections::BTreeSet<usize> =
        loop_.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut reach: Vec<(usize, Vec3)> = Vec::new();
    for seg in &case.segments {
        if seg.len() < 2 * n_bp {
            continue;
        }
        // Each end's sequence distance to the nearest loop nucleotide. The closer end is
        // the near end, and the segment counts only if that end is adjacent to the loop
        // rather than merely somewhere else in the design.
        let (d_first, d_last) = (seq_gap(seg[0], &nts), seq_gap(seg[seg.len() - 1], &nts));
        let d = d_first.min(d_last);
        if d > STEM_ADJACENT_NT {
            continue;
        }
        let order: Vec<(usize, usize)> =
            if d_first <= d_last { seg.clone() } else { seg.iter().rev().copied().collect() };
        let near = bp_centroid(pos, &order[..n_bp]);
        let far = bp_centroid(pos, &order[n_bp..2 * n_bp]);
        reach.push((d, sub(far, near)));
    }
    if reach.len() < 2 {
        return None;
    }
    reach.sort_by_key(|&(d, _)| d);
    let (a, b) = (reach[0].1, reach[1].1);
    let (na, nb) = (crate::geom::norm(a), crate::geom::norm(b));
    if na < 1e-9 || nb < 1e-9 {
        return None;
    }
    Some((dot(a, b) / (na * nb)).clamp(-1.0, 1.0).acos().to_degrees())
}

/// How far a stem end sits from a loop in sequence, along whichever of its two
/// nucleotides is nearer. A stem that closes the loop reads 1.
///
/// Sequence distance, not a spatial one: the abutting stem is the one the strand runs
/// into on leaving the loop, and a stem that happens to pass nearby is not it.
fn seq_gap(bp: (usize, usize), nts: &std::collections::BTreeSet<usize>) -> usize {
    [bp.0, bp.1]
        .iter()
        .flat_map(|&x| nts.iter().map(move |&y| x.abs_diff(y)))
        .min()
        .unwrap_or(usize::MAX)
}

/// Sequence separation within which a stem end counts as closing a loop: the loop's own
/// flanking nucleotides, plus the one or two unpaired ones a design may leave between.
const STEM_ADJACENT_NT: usize = 3;

/// One copy of an assembly superposed on the next.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CopyStep {
    /// The copy superposed.
    pub from: usize,
    /// The copy it was superposed onto.
    pub to: usize,
    /// Turn of the rigid transform between them, degrees.
    pub turn_deg: f64,
    /// What the superposition could not absorb, nm — how far the two copies are from
    /// congruent after the solve has flexed them.
    pub rmsd_nm: f64,
}

/// Every copy superposed on the next, cyclically, in whatever geometry is passed.
///
/// A ring's turns sum to a multiple of 360 degrees exactly when it closes, so the sum
/// and its residual are the closure measurement on solved coordinates. The residual is
/// only a closure statement for a join graph that IS a cycle; the caller knows that from
/// the plan and this function does not assume it.
#[must_use]
pub fn copy_steps(pos: &Positions, copies: usize, copy_nt: usize) -> Vec<CopyStep> {
    if copies < 2 || copy_nt == 0 || pos.len() < copies * copy_nt {
        return Vec::new();
    }
    let rows = |k: usize| -> Vec<Vec3> { (0..copy_nt).map(|i| pos.row(k * copy_nt + i)).collect() };
    (0..copies)
        .map(|k| {
            let to = (k + 1) % copies;
            let (a, b) = (rows(k), rows(to));
            let (r, t) = crate::linalg::rigid_align(&a, &b);
            let mut s = 0.0;
            for (p, q) in a.iter().zip(&b) {
                let d = sub(crate::linalg::add(crate::linalg::mat_vec(&r, *p), t), *q);
                s += dot(d, d);
            }
            let turn = (0.5 * (r[0][0] + r[1][1] + r[2][2] - 1.0)).clamp(-1.0, 1.0).acos();
            CopyStep {
                from: k,
                to,
                turn_deg: turn.to_degrees(),
                rmsd_nm: (s / copy_nt as f64).sqrt(),
            }
        })
        .collect()
}

fn bp_centroid(pos: &Positions, bps: &[(usize, usize)]) -> Vec3 {
    let mut s = [0.0f64; 3];
    for &(i, j) in bps {
        let (a, b) = (pos.row(i), pos.row(j));
        for k in 0..3 {
            s[k] += 0.5 * (a[k] + b[k]);
        }
    }
    let n = bps.len().max(1) as f64;
    [s[0] / n, s[1] / n, s[2] / n]
}

#[cfg(test)]
#[path = "../tests/analysis_report.rs"]
mod tests;
