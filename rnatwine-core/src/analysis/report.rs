//! Post-relaxation assessment: KL formation, clashes, RMSD and disturbed stacks together.
//!
//! `kl_formed` is a twist-register test at [`TWIST_TOL_DEG`] (or a motif's own tolerance), not
//! a distance test: a loop can close every rung gap and still read unformed if underwound.
//! [`RelaxationReport::kl_split`] separates pre-closed loops from traveled ones.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::HashMap;

use crate::geom::{dot, sub, Positions, Vec3};
use crate::io::elastic_build::EdgeClass;
use crate::io::pyfurnace_pk::{UnpairedKl, UnpairedKlClass};
use crate::linalg::{det, mat_vec, matmul, transpose, Mat3};
use crate::model::kissing_loop::{twist_error_with, KL_REFERENCE_TWIST_DEG};
use crate::model::{RelaxationCase, Termination};
use crate::solve::elastic::RelaxResult;
use crate::solve::junction::stack_axis;

/// Chain separation below which a close pair is a bonded neighbor, not a clash.
pub const MIN_CHAIN_SEP: usize = 12;

/// Reporting cutoff for the non-bonded pair list, nm.
pub const CLASH_CUTOFF_NM: f64 = 0.60;

/// Distance below which a non-bonded contact is interpenetration, nm.
pub const CLASH_HARD_NM: f64 =
    crate::solve::steric::CONTACT_D0_NM - crate::solve::steric::CONTACT_REPORT_MARGIN_NM;

/// The hard-clash metric's name where a static label is needed (run history, app); a test pins
/// its number to [`CLASH_HARD_NM`].
pub const HARD_CLASHES_METRIC: &str = "hard clashes (<0.26 nm)";

/// Twist-register tolerance for [`KlDetail::formed`], degrees.
pub const TWIST_TOL_DEG: f64 = 5.0;

/// Per-stack rise change above which a stack counts as disturbed, nm.
pub const RISE_TOL_NM: f64 = 0.02;

/// Worst built rung distance at or below which a loop was already paired in the export, nm:
/// max, not mean, since a mean can call a loop closed while its cage is braced open.
pub const KL_WAS_CLOSED_MAX_NM: f64 = 1.5;

/// Kabsch superposition: `mobile` rotated and translated onto `target`, no scaling, reflection
/// corrected.
///
/// # Panics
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

/// The rotation carrying already-centered `src` onto already-centered `dst`:
/// `R = Vᵀ diag(1, 1, d) Uᵀ` with `d = sign(det(Vᵀ Uᵀ))`, from the SVD of `H = srcᵀ dst`.
#[must_use]
pub(crate) fn kabsch_rotation_pub(src_centred: &[Vec3], dst_centred: &[Vec3]) -> Mat3 {
    kabsch_rotation(src_centred, dst_centred)
}

#[must_use]
fn kabsch_rotation(src_centred: &[Vec3], dst_centred: &[Vec3]) -> Mat3 {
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

/// Project onto principal axes, so a flat origami lies in the xy plane (`reference` supplies
/// the frame when given). Axis signs are arbitrary: a viewing transform only, read by no metric.
#[must_use]
pub fn principal_frame(pos: &Positions, reference: Option<&Positions>) -> Positions {
    let refp = reference.unwrap_or(pos);
    let rrows: Vec<Vec3> = refp.rows().collect();
    let c = crate::linalg::mean(&rrows);
    let centred: Vec<Vec3> = rrows.iter().map(|&r| sub(r, c)).collect();
    let (vt, _sig) = crate::linalg::svd_right(&centred);
    // Row i is `[vt[0].d, vt[1].d, vt[2].d]`.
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
    /// Centre-to-center distance, nm.
    pub d_nm: f64,
}

/// Non-bonded nucleotide pairs closer than `cutoff_nm`, sorted by distance. Excludes chain neighbors within `min_chain_sep`, base-paired partners, and the immediate neighbourhood of a pair, which are legitimately close inside a duplex.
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
        out.push(Clash { i, j, d_nm: crate::geom::norm(sub(pos.row(j), pos.row(i))) });
    }
    out.sort_by(|a, b| a.d_nm.partial_cmp(&b.d_nm).unwrap_or(std::cmp::Ordering::Equal));
    out
}

/// [`clashes_with`] at [`MIN_CHAIN_SEP`] and [`CLASH_CUTOFF_NM`].
#[must_use]
pub fn clashes(pos: &Positions, pairs: &[(usize, usize)]) -> Vec<Clash> {
    clashes_with(pos, pairs, MIN_CHAIN_SEP, CLASH_CUTOFF_NM)
}

/// Pairs of nucleotides in different parts (`part_of`: an assembly's copies) closer than
/// `cutoff_nm`, sorted by distance. Two parts are separate strands, so no chain separation
/// applies, however close their indices are (one copy's 3' end and the next copy's 5' end).
/// Base-paired partners and a pair's immediate neighbourhood are excluded as in
/// [`clashes_with`], each neighbour taken within its own part.
#[must_use]
pub fn clashes_between_parts(
    pos: &Positions,
    pairs: &[(usize, usize)],
    cutoff_nm: f64,
    part_of: impl Fn(usize) -> usize,
) -> Vec<Clash> {
    let bp: HashMap<usize, usize> = pairs.iter().flat_map(|&(i, j)| [(i, j), (j, i)]).collect();
    let n = pos.len();
    // `i`'s neighbours within its part: itself and the steps either side.
    let near = |i: usize| -> Vec<usize> {
        [i.checked_sub(1), Some(i), Some(i + 1)]
            .into_iter()
            .flatten()
            .filter(|&k| k < n && part_of(k) == part_of(i))
            .collect()
    };
    let mut out: Vec<Clash> = Vec::new();
    for (i, j) in crate::solve::neighbor::pairs_within(pos, cutoff_nm) {
        let (i, j) = (i.min(j), i.max(j));
        if part_of(i) == part_of(j) {
            continue;
        }
        let (ni, nj) = (near(i), near(j));
        let paired = ni.iter().any(|a| nj.iter().any(|b| bp.get(a) == Some(b)));
        if paired {
            continue;
        }
        out.push(Clash { i, j, d_nm: crate::geom::norm(sub(pos.row(j), pos.row(i))) });
    }
    out.sort_by(|a, b| a.d_nm.partial_cmp(&b.d_nm).unwrap_or(std::cmp::Ordering::Equal));
    out
}

/// Hard contacts inside one structure joining two parts of it: the parts (a stem as its two
/// strands' ranges, or a run of unpaired nucleotides), how many contacts, the closest.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactGroup {
    /// The earlier part, `stem 12-18/40-46` or `nt 20-23`.
    pub a: String,
    /// The later part (the same as `a` for contacts within one part).
    pub b: String,
    /// Contacts between them under [`CLASH_HARD_NM`].
    pub n: usize,
    /// The closest of them, nm.
    pub min_nm: f64,
}

/// Hard contacts under [`CLASH_HARD_NM`] among `nts` (every nucleotide when `None`), by
/// [`clashes_with`]'s exclusions at [`MIN_CHAIN_SEP`], grouped by the parts they join: each
/// stem of `segments` (named by its strands' ranges) and each run of nucleotides no stem
/// holds. The total, and the groups, most contacts first.
#[must_use]
pub fn hard_contacts_within(
    pos: &Positions,
    pairs: &[(usize, usize)],
    segments: &[Vec<(usize, usize)>],
    nts: Option<std::ops::Range<usize>>,
) -> (usize, Vec<ContactGroup>) {
    let n = pos.len();
    // Part of every nucleotide: a stem's index, else its unpaired run's first nucleotide.
    let mut part: Vec<Option<usize>> = vec![None; n];
    let mut label: Vec<String> = Vec::new();
    for seg in segments {
        let (mut f, mut r) = ((usize::MAX, 0), (usize::MAX, 0));
        for &(i, j) in seg {
            let (i, j) = (i.min(j), i.max(j));
            f = (f.0.min(i), f.1.max(i));
            r = (r.0.min(j), r.1.max(j));
            for x in [i, j] {
                if x < n {
                    part[x] = Some(label.len());
                }
            }
        }
        label.push(format!("stem {}-{}/{}-{}", f.0, f.1, r.0, r.1));
    }
    let mut run_of: Vec<usize> = vec![usize::MAX; n];
    let mut i = 0;
    while i < n {
        if part[i].is_some() {
            i += 1;
            continue;
        }
        let s = i;
        while i < n && part[i].is_none() {
            i += 1;
        }
        let id = label.len();
        label.push(if i - s == 1 { format!("nt {s}") } else { format!("nt {s}-{}", i - 1) });
        run_of[s..i].iter_mut().for_each(|x| *x = id);
    }
    let id = |x: usize| part[x].unwrap_or(run_of[x]);
    let within = |x: usize| nts.as_ref().is_none_or(|r| r.contains(&x));
    let hard: Vec<Clash> = clashes_with(pos, pairs, MIN_CHAIN_SEP, CLASH_HARD_NM)
        .into_iter()
        .filter(|c| c.d_nm < CLASH_HARD_NM && within(c.i) && within(c.j))
        .collect();
    let mut groups: std::collections::BTreeMap<(usize, usize), (usize, f64, usize)> =
        std::collections::BTreeMap::new();
    for c in &hard {
        let (p, q) = (id(c.i), id(c.j));
        let key = (p.min(q), p.max(q));
        let first = c.i.min(c.j);
        let e = groups.entry(key).or_insert((0, f64::INFINITY, first));
        e.0 += 1;
        e.1 = e.1.min(c.d_nm);
        e.2 = e.2.min(first);
    }
    let mut out: Vec<(usize, ContactGroup)> = groups
        .into_iter()
        .map(|((p, q), (k, d, first))| {
            (first, ContactGroup { a: label[p].clone(), b: label[q].clone(), n: k, min_nm: d })
        })
        .collect();
    out.sort_by(|x, y| y.1.n.cmp(&x.1.n).then(x.0.cmp(&y.0)));
    (hard.len(), out.into_iter().map(|x| x.1).collect())
}

/// The line [`hard_contacts_within`] gives, after `what` ("drawn tile", say): none, or the
/// count and up to four groups.
#[must_use]
pub fn hard_contacts_line(what: &str, total: usize, groups: &[ContactGroup]) -> String {
    if total == 0 {
        return format!("{what}: no hard contact within it (none under {CLASH_HARD_NM:.2} nm)");
    }
    let shown: Vec<String> = groups
        .iter()
        .take(4)
        .map(|g| {
            let parts = if g.a == g.b {
                format!("{} against itself", g.a)
            } else {
                format!("{} against {}", g.a, g.b)
            };
            format!("{parts} ({}, closest {:.2} nm)", g.n, g.min_nm)
        })
        .collect();
    format!(
        "{what}: {total} hard contact(s) under {CLASH_HARD_NM:.2} nm within it: {}{}; no start \
         clears a contact the drawing has, and parts drawn through each other stay so",
        shown.join(", "),
        if groups.len() > 4 { ", ..." } else { "" }
    )
}

/// Per-stack change in rise per base pair, nm: zero means the stack moved as a unit, nonzero
/// that it stretched; segments shorter than two pairs read 0.0.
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

/// Axis curvature of every restrained window, degrees per step, at one geometry, in
/// `segments` order; re-derived so the report carries it whether or not the term is
/// attached. `scale` must match the term's.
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

/// ABSOLUTE backbone step-length distribution of one class, nm. Absolute because a step
/// drawn long carries a long rest and a rest-relative test reports it satisfied; reported
/// beside the rest-relative band count.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepStats {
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

/// Backbone step lengths split by whether BOTH endpoints are paired: a duplex step and a
/// hinge have different envelopes and physics.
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

/// Per-stack net twist deviation, degrees: the sum over the stack's steps of the per-step
/// twist change from built to relaxed, each wrapped to `(-180, 180]`, about the same chord
/// the twist term restrains (`twist::one_turn_chord`). A stack of fewer than two pairs
/// reads 0.0.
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
                    let d = phi_and_grad_one_turn(pos_relaxed, step).phi
                        - phi_and_grad_one_turn(pos_built, step).phi;
                    d.sin().atan2(d.cos()).to_degrees()
                })
                .sum()
        })
        .collect()
}

/// Sign of `det[r_j - r_i, r_{i+1} - r_i, r_{j-1} - r_i]` on an ideal right-handed A-form
/// duplex. A mirror image flips it and a rigid motion cannot (the determinant is invariant
/// under rotation and translation); a strongly distorted step may also change it, which is why
/// the check reports a change from the build rather than an absolute handedness.
pub const RIGHT_HANDED_STEP_SIGN: f64 = -1.0;

/// One stacked base-pair step whose handedness at the scored geometry differs from the build.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlippedStep {
    /// Index into `case.segments`.
    pub segment: usize,
    /// The step's lower pair `(i, j)`, `i < j`; the step runs to `(i + 1, j - 1)`.
    pub pair: (usize, usize),
    /// Left-handed at the scored geometry, right-handed at the build; `false` for the other
    /// way round.
    pub to_left: bool,
}

/// Handedness of every stacked base-pair step, at the build and at the scored geometry. A
/// report check, not an energy term: a mirrored stem keeps normal pair distances and backbone
/// steps, so neither the energy nor the clash count sees it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StepHandedness {
    /// Stacked steps tested: consecutive pairs `i·j`, `i+1·j-1` of one segment.
    pub n_steps: usize,
    /// Steps left-handed at the build.
    pub left_built: usize,
    /// Steps left-handed at the scored geometry.
    pub left_relaxed: usize,
    /// Steps whose sign changed from the build, in segment order.
    pub flipped: Vec<FlippedStep>,
    /// The copies' layout when the case is an assembly, so a step can be named by copy.
    pub copies: Option<crate::model::assembly::CopyLayout>,
}

/// Flipped steps of one segment: `(segment, first lower pair, last lower pair, count)`.
pub type FlipRun = (usize, (usize, usize), (usize, usize), usize);

impl StepHandedness {
    /// Flipped steps grouped by segment ([`FlipRun`]).
    #[must_use]
    pub fn by_segment(&self) -> Vec<FlipRun> {
        Self::runs(self.flipped.iter())
    }

    /// The steps left-handed at the scored geometry that the build has right-handed.
    #[must_use]
    pub fn new_left(&self) -> Vec<FlippedStep> {
        self.flipped.iter().copied().filter(|f| f.to_left).collect()
    }

    /// `first`, then one line per segment holding a step left-handed at the scored geometry
    /// and right-handed at the build, naming its pairs as [`Self::lines`] does; empty when
    /// there is no such step. The label for a start, or a result, with a mirror defect the
    /// build does not have.
    #[must_use]
    pub fn new_left_lines(&self, first: String) -> Vec<String> {
        let runs = Self::runs(self.flipped.iter().filter(|f| f.to_left));
        if runs.is_empty() {
            return Vec::new();
        }
        let mut out = vec![first];
        out.extend(runs.into_iter().map(|r| self.run_line(r)));
        out
    }

    fn runs<'a>(steps: impl Iterator<Item = &'a FlippedStep>) -> Vec<FlipRun> {
        let mut out: Vec<FlipRun> = Vec::new();
        for f in steps {
            match out.last_mut() {
                Some(last) if last.0 == f.segment => {
                    last.2 = f.pair;
                    last.3 += 1;
                }
                _ => out.push((f.segment, f.pair, f.pair, 1)),
            }
        }
        out
    }

    /// The report line, then one line per segment holding a flipped step, naming the pairs
    /// the flipped steps span. Pairs are 0-based nucleotide indices, within the copy for an
    /// assembly.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut out = vec![format!(
            "flipped steps     {} of {} stacked step(s) changed handedness from the build ({} \
             left-handed at build, {} after)",
            self.flipped.len(),
            self.n_steps,
            self.left_built,
            self.left_relaxed
        )];
        out.extend(self.by_segment().into_iter().map(|r| self.run_line(r)));
        out
    }

    /// One segment's run of flipped steps, named by the pairs it spans (within the copy for
    /// an assembly).
    fn run_line(&self, (seg, lo, last, n): FlipRun) -> String {
        let hi = (last.0 + 1, last.1 - 1);
        let (copy, lo, hi) = match self.copies.as_ref().filter(|l| !l.is_empty()) {
            Some(l) => {
                let k = l.copy_of(lo.0);
                let o = l.start(k);
                (format!("copy {k}, "), (lo.0 - o, lo.1 - o), (hi.0 - o, hi.1 - o))
            }
            None => (String::new(), lo, hi),
        };
        format!(
            "  segment {seg:<5} {copy}pairs {}:{} to {}:{}, {n} step(s)",
            lo.0, lo.1, hi.0, hi.1
        )
    }
}

/// Is the step from pair `(i, j)` to `(i + 1, j - 1)` right-handed at `pos`?
#[must_use]
pub fn step_is_right_handed(pos: &Positions, i: usize, j: usize) -> bool {
    let o = pos.row(i);
    let m: Mat3 = [sub(pos.row(j), o), sub(pos.row(i + 1), o), sub(pos.row(j - 1), o)];
    det(&m) * RIGHT_HANDED_STEP_SIGN > 0.0
}

/// The stacked steps of `segments`, as lower pairs `(segment, (i, j))` with `i < j`. A pair
/// stored either way round counts, and so does a segment listed in either direction; a
/// neighbour that is not `(i + 1, j - 1)` (a bulge, a junction) is not a step.
#[must_use]
pub fn stacked_steps(segments: &[Vec<(usize, usize)>]) -> Vec<(usize, (usize, usize))> {
    let norm = |(a, b): (usize, usize)| (a.min(b), a.max(b));
    let mut out = Vec::new();
    for (s, seg) in segments.iter().enumerate() {
        for w in seg.windows(2) {
            let (p, q) = (norm(w[0]), norm(w[1]));
            if q.0 == p.0 + 1 && q.1 + 1 == p.1 {
                out.push((s, p));
            } else if p.0 == q.0 + 1 && p.1 + 1 == q.1 {
                out.push((s, q));
            }
        }
    }
    out
}

/// Every stacked step's handedness at both geometries ([`StepHandedness`]).
#[must_use]
pub fn step_handedness(
    pos_built: &Positions,
    pos_relaxed: &Positions,
    segments: &[Vec<(usize, usize)>],
) -> StepHandedness {
    let mut h = StepHandedness::default();
    for (segment, (i, j)) in stacked_steps(segments) {
        let (b, r) =
            (step_is_right_handed(pos_built, i, j), step_is_right_handed(pos_relaxed, i, j));
        h.n_steps += 1;
        h.left_built += usize::from(!b);
        h.left_relaxed += usize::from(!r);
        if b != r {
            h.flipped.push(FlippedStep { segment, pair: (i, j), to_left: !r });
        }
    }
    h
}

/// Everything measured about one kissing loop. **Read `formed` together with `gap_ang` and
/// `twist_error_deg`**: a loop can close every rung and still read `false`.
#[derive(Debug, Clone, PartialEq)]
pub struct KlDetail {
    /// The loop's assignment key, e.g. `"0_3"`.
    pub key: String,
    /// Mean rung distance at the scored geometry, **Angstrom**.
    pub gap_ang: f64,
    /// RMS twist-register deviation from the reference profile, degrees.
    pub twist_error_deg: f64,
    /// `twist_error_deg` below the loop's tolerance: the motif's own where it sets one (the hih's
    /// 7.5), else `twist_tol_deg`. A REGISTER test, not a distance test.
    pub formed: bool,
    /// True when the loop was already paired in the export, false when the solver had to close it;
    /// the two populations must not be averaged (see [`RelaxationReport::kl_split`]).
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
    pub n_nt: usize,
    /// Final energy, pN*nm.
    pub energy_final: f64,
    /// `termination == Converged`: the gradient is at or below the gradient stop
    /// (`solve::lbfgs::GRAD_STOP_PN`). **Not** "the solver returned" — a capped run is not
    /// converged.
    pub converged: bool,
    pub termination: Termination,
    /// The final gradient's infinity norm, pN ([`RelaxResult::grad_norm`]): the number the
    /// label is decided by, reported beside every label that is not `converged`.
    pub grad_inf_pn: f64,
    /// Final over starting L-infinity gradient norm ([`RelaxResult::grad_ratio`]):
    /// how far the minimizer actually got, whatever the label says.
    pub grad_ratio: f64,
    /// The `stalled` label ([`RelaxResult::stalled`]): the function-reduction exit above the
    /// gradient stop, every fresh start spent.
    pub stalled: bool,
    /// The gradient the ratio is measured against is at or below
    /// `solve::elastic::STALL_REF_FLOOR` ([`RelaxResult::ratio_measures`] false): the build is
    /// already a minimum, the ratio measures nothing, and no stall is called by it.
    pub ratio_unmeasured: bool,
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
    /// `duplex_rest_source = "aform"`; always 0 under `"built"`. Read beside `validate`'s
    /// malformed-rung count, which it need not equal.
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
    /// Declared loops built WITHOUT a closing restraint (their role is open or join, or an
    /// assembly's reference copy frees a joined site). Not in `kl` and so not in
    /// [`Self::kl_total`]: a loop left open on purpose did not fail to form.
    pub kl_left_open: Vec<String>,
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
    /// Stacked steps whose handedness changed from the build ([`step_handedness`]).
    pub steps: StepHandedness,
    /// Per-stack rise change, parallel to `case.segments`; identifies which
    /// stack an aggregate count disagreement is about.
    pub rise_change_nm: Vec<f64>,
    /// Non-bonded contacts closer than [`CLASH_HARD_NM`].
    pub n_clashes_045: usize,
    /// Records held at a conditioning barrier at the scored geometry, per term
    /// ([`crate::solve::barrier::barriers`]): a degenerate reading is a barrier, and a record
    /// resting on one is reported as such, beside the clash counts.
    pub barriers: Vec<crate::solve::barrier::BarrierCount>,
    /// Closest non-bonded contact, nm; NaN when none is within [`CLASH_CUTOFF_NM`].
    pub closest_nonbonded_nm: f64,
    /// Every contact within [`CLASH_CUTOFF_NM`], sorted by distance.
    pub clash_pairs: Vec<Clash>,
    /// The rung gap a formed loop is expected to close to, Angstrom: 10 x
    /// `KL_TARGET_NM`, or the KL motif rung when the case carries motif references. A
    /// loop on the bKL motif has its own on [`KlDetail::gap_target_ang`].
    pub kl_gap_target_ang: f64,
    /// Per-window axis curvature at the scored geometry, degrees ([`stack_curvature_deg`]).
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
    /// Equal-thirds reduction of the same two geometries, `(built, scored)`, reported so a
    /// topology split with a different body count can still be compared.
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

    #[must_use]
    pub fn kl_total(&self) -> usize {
        self.kl.len()
    }

    /// Formed counts split by loop history: already paired in the export versus traveled, which
    /// are different outcomes.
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

    /// The unpaired-KL line: how many kissing loops have no partner, and which; `None` when
    /// there are none. Belongs beside the `KL formed` line, never inside its fraction.
    #[must_use]
    pub fn kl_left_open_line(&self) -> Option<String> {
        (!self.kl_left_open.is_empty()).then(|| {
            format!(
                "KL left open      {} ({})   [role open or join: no closing restraint, NOT part \
                 of the KL formed fraction above]",
                self.kl_left_open.len(),
                self.kl_left_open.join(", ")
            )
        })
    }

    /// The unpaired loops, one line; `None` when there are none.
    #[must_use]
    pub fn unpaired_kl_line(&self) -> Option<String> {
        if self.unpaired_kl.is_empty() {
            return None;
        }
        let keys: Vec<String> = self
            .unpaired_kl
            .iter()
            .map(|u| {
                // The sequence verdict is appended, not substituted: `class` says whether the range is paired
                // inside THIS copy, the verdict which loop it could pair with at all.
                let seq =
                    u.seq_match.as_ref().map(|m| format!(", {}", m.describe())).unwrap_or_default();
                match u.range {
                    Some((a, b)) => format!("{} [{a}-{b}] {}{seq}", u.key, u.class.as_str()),
                    None => format!("{} [no range] {}{seq}", u.key, u.class.as_str()),
                }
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

    /// The line for unpaired entries whose range the dot-bracket DOES pair to another region:
    /// an interaction the design declares and this model drops. `None` when there are none; a
    /// different finding from [`Self::unpaired_kl_line`].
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

    /// Per-loop `formed`, by key.
    #[must_use]
    pub fn kl_formed_map(&self) -> HashMap<String, bool> {
        self.kl.iter().map(|k| (k.key.clone(), k.formed)).collect()
    }

    /// Per-loop rung gap, Angstrom, by key.
    #[must_use]
    pub fn kl_distance_ang_map(&self) -> HashMap<String, f64> {
        self.kl.iter().map(|k| (k.key.clone(), k.gap_ang)).collect()
    }

    /// Per-loop twist error, degrees, by key.
    #[must_use]
    pub fn kl_twist_error_deg_map(&self) -> HashMap<String, f64> {
        self.kl.iter().map(|k| (k.key.clone(), k.twist_error_deg)).collect()
    }

    /// Per-loop `was_closed`, by key.
    #[must_use]
    pub fn kl_was_closed_map(&self) -> HashMap<String, bool> {
        self.kl.iter().map(|k| (k.key.clone(), k.was_closed)).collect()
    }

    /// One-line summary. The label is spelled out (`PLATEAU AT CAP`, `ABNORMAL TERMINATION`) so
    /// "capped" is never read as "converged".
    #[must_use]
    pub fn summary(&self) -> String {
        let label = match self.termination {
            Termination::Converged => "converged",
            Termination::IterationCap => "PLATEAU AT CAP",
            Termination::Stalled => "STALLED ABOVE THE GRADIENT STOP",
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
             KLs formed {}/{} (pre {}/{}, traveled {}/{}){} | stacks disturbed {}/{}, winding \
             defects {} | clashes<{:.2}nm {}",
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
            CLASH_HARD_NM,
            self.n_clashes_045
        )
    }
}

/// Tolerances [`check`] scores against.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CheckOptions {
    /// Twist-register tolerance, degrees, for loops whose motif sets none. Default
    /// [`TWIST_TOL_DEG`].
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

/// Assess a relaxation result against the as-built structure. `termination` is `'converged' |
/// 'iteration_cap' | 'abnormal'`; only `'converged'` is a gradient-converged minimum.
#[must_use]
pub fn check(
    case: &RelaxationCase,
    result: &RelaxResult,
    twist_reference: Option<&[f64]>,
    opts: CheckOptions,
) -> RelaxationReport {
    let pos_b = &case.pos_built;
    let pos_r = &result.pos;

    // The pose partition is a property of the design, derived once so both geometries are
    // measured on the SAME domains.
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
    // A motif that sets its own formed tolerance (`hih`) is tested at it.
    let per_loop = |key: &str| -> (&[f64], f64, &'static str, f64) {
        match (twist_reference, case.kl_motif.as_ref()) {
            (None, Some(m)) => {
                let r = m.for_loop(key);
                let tol = r.twist_tol_deg.unwrap_or(opts.twist_tol_deg);
                (r.twist_profile_deg, r.rung_nm, r.source, tol)
            }
            _ => (reference, gap_target_nm, reference_source, opts.twist_tol_deg),
        }
    };
    let copies = case.assembly.as_ref().map(|a| &a.layout);
    let kl: Vec<KlDetail> = case
        .kissing_loops
        .iter()
        .filter(|l| !case.unrestrained_loops.contains_key(&l.key))
        .map(|loop_| {
            let (reference, gap_target_nm, reference_source, tol) = per_loop(&loop_.key);
            // Sum in pair order, then divide.
            let sum: f64 = loop_
                .pairs
                .iter()
                .map(|&(i, j)| crate::geom::norm(sub(pos_r.row(j), pos_r.row(i))))
                .sum();
            let d = sum / loop_.pairs.len() as f64;
            let err = twist_error_with(pos_r, &loop_.pairs, reference);
            // Was this loop already closed? Judged by the WORST rung - see `KL_WAS_CLOSED_MAX_NM`.
            // A join between copies never is: the build treats it as travelling.
            let worst = if crate::model::build::is_join(loop_, copies) {
                f64::INFINITY
            } else {
                loop_
                    .pairs
                    .iter()
                    .map(|&(i, j)| crate::geom::norm(sub(pos_b.row(i), pos_b.row(j))))
                    .fold(f64::NEG_INFINITY, f64::max)
            };
            KlDetail {
                key: loop_.key.clone(),
                gap_ang: d * 10.0,
                twist_error_deg: err,
                formed: err < tol,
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
        grad_inf_pn: result.grad_norm,
        grad_ratio: result.grad_ratio(),
        stalled: result.stalled,
        ratio_unmeasured: !result.ratio_measures(),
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
        unpaired_kl: unpaired_outside_joins(case),
        kl_left_open: case.unrestrained_loops.keys().cloned().collect(),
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
        steps: StepHandedness {
            copies: copies.cloned(),
            ..step_handedness(pos_b, pos_r, &case.segments)
        },
        curvature_deg: curv_r,
        curvature_built_deg: curv_b,
        curvature_exceed_built: curv_ex_b,
        curvature_exceed_relaxed: curv_ex_r,
        n_clashes_045: n_hard,
        barriers: crate::solve::barrier::barriers(&case.model.terms, pos_r),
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

/// Did the solver stop because it ran out of iterations? Read from L-BFGS-B's own message.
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

/// Per-nucleotide rotation carrying the built neighbourhood onto the new one: a Kabsch fit over
/// a local window, the identity with fewer than three neighbors.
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
        out[i] = kabsch_rotation(&ac, &bc);
    }
    out
}

/// Signed volume of the first four domain centroids. UNRELIABLE (coplanar centroids); use
/// [`kl_antiparallel`] to detect a wrongly oriented loop. NaN with fewer than four domains.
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

/// Dot product of the two loop halves' axes (a formed KL is near -1), each along its own
/// strand's 5'->3' direction, not pair-list position.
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

/// Smallest arc, in nucleotides, that enters the pose metric as a domain; shorter arcs are
/// interface fragments, not bodies.
pub const POSE_DOMAIN_MIN_NT: usize = 100;

/// Ratio of first to second singular value below which a domain's principal axis is not a
/// direction (reported as `axis_defined = false`).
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

/// Domains above which [`DomainPose::compact`] prints angle quantiles instead of the full
/// pairwise list.
pub const POSE_PAIR_LIST_MAX: usize = 4;

/// How the domains entering a [`DomainPose`] were derived.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PoseDomainSource {
    /// Arcs of the chain cut at the sites of every loop that still has to travel, then
    /// re-merged through the cages of the loops already formed and through crossover
    /// edges. The design's own declared interactions, so no geometry enters the split.
    TravelledArcs,
    /// Equal contiguous thirds of the chain; the fallback.
    SequenceThirds,
    /// The SOLVER's own partition: helical stacks of at least `min_bp` pairs grouped by
    /// [`crate::solve::junction::domain_groups`], the bodies the domain-bend drive moves.
    SolverDomains,
}

impl PoseDomainSource {
    /// The short label the report prints.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::TravelledArcs => "traveled-loop arcs",
            Self::SequenceThirds => "sequence thirds",
            Self::SolverDomains => "solver domains",
        }
    }
}

/// Domain orientations and structure size at one geometry. The pairwise angles, unsigned in
/// `[0, 90]`, are the fold coordinate.
#[derive(Debug, Clone, PartialEq)]
pub struct DomainPose {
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

    /// One line, with the pairwise angles reduced to median/p90/max (largest pair named) once
    /// the partition has more than [`POSE_PAIR_LIST_MAX`] domains.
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

/// Largest distance between any two nucleotides, nm: the full pairwise maximum, not twice
/// the largest radius from the centroid.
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

/// Measure the pose of a given domain partition at one geometry; domains under two nucleotides
/// are dropped, and `pair_angles_deg` indexes the survivors.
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

/// Equal contiguous thirds of a chain of `n` nucleotides; the remainder goes to the last.
#[must_use]
pub fn sequence_thirds(n: usize) -> Vec<Vec<usize>> {
    if n < 3 {
        return Vec::new();
    }
    let k = n / 3;
    vec![(0..k).collect(), (k..2 * k).collect(), (2 * k..n).collect()]
}

/// Domains for the pose metric, from the design's declared interactions: the chain cut at every
/// site of every loop still to travel, re-connected through formed cages and crossover edges.
/// Components of at least [`POSE_DOMAIN_MIN_NT`] by lowest index; fewer than two means fall back.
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

/// The domain partition the report scores, and where it came from: [`travelled_arc_domains`]
/// when it separates at least two bodies, equal thirds otherwise.
#[must_use]
pub fn case_pose_domains(case: &RelaxationCase) -> (Vec<Vec<usize>>, PoseDomainSource) {
    let arcs = travelled_arc_domains(case);
    if arcs.len() >= 2 {
        (arcs, PoseDomainSource::TravelledArcs)
    } else {
        (sequence_thirds(case.pos_built.len()), PoseDomainSource::SequenceThirds)
    }
}

/// The SOLVER's domain partition, as nucleotide lists: the same
/// [`crate::solve::rigid::helix_segments`] and [`crate::solve::junction::domain_groups`]
/// calls the domain-bend drive makes, minus domains under [`POSE_DOMAIN_MIN_NT`].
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

/// How far a caged loop sits from the motif geometry its cage rests on: the deviation of
/// the cage's own edges at the relaxed geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct CageMisfit {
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

/// [`CageMisfit`] of every caged loop at `pos`, in cage-map order (empty without motif cages).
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

/// The angle between the two stems a kissing loop joins, degrees (180 straight): each direction
/// runs between centroids of `n_bp` pairs away from the loop; a segment under `2 * n_bp` is not
/// measured, and of several segments the two closest in sequence are taken.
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
        // Each end's sequence distance to the nearest loop nucleotide: the closer end is the near end,
        // and the segment counts only if it is adjacent to the loop.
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

/// How far a stem end sits from a loop in sequence (not space), along its nearer
/// nucleotide; a stem that closes the loop reads 1.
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

/// Every copy superposed on the next, cyclically. A ring's turns sum to a multiple of 360
/// degrees exactly when it closes; the residual is a closure statement only for a join
/// graph that is a cycle, which the caller knows.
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

/// The design's unpaired loops, less those an assembly joins on every copy that carries them:
/// such a site has its partner across copies, and is caged, registered and tested under its
/// join's key. A site some copy leaves free (an open chain's end, say) is still listed.
pub(crate) fn unpaired_outside_joins(case: &RelaxationCase) -> Vec<UnpairedKl> {
    let Some(plan) = case.assembly.as_ref() else { return case.unpaired_loops.clone() };
    let joined = |c: usize, key: &str| {
        plan.joins
            .iter()
            .any(|j| (j.a.copy == c && j.a.site == key) || (j.b.copy == c && j.b.site == key))
    };
    case.unpaired_loops
        .iter()
        .filter(|u| {
            let all: Vec<usize> = (0..plan.copies).collect();
            let copies = plan.unpaired_site_copies.get(&u.key).unwrap_or(&all);
            copies.is_empty() || !copies.iter().all(|&c| joined(c, &u.key))
        })
        .cloned()
        .collect()
}

#[cfg(test)]
#[path = "../tests/analysis_report.rs"]
mod tests;
