//! The adopted model assembly and the deterministic fold driver.
//!
//! Mutates `case.model` in place (the plain fold relaxes that model, not a return value).
//! Assembly is idempotent, guarded by build flags on `crate::solve::ElasticModel`, and term
//! attachment order matters.
//!
//! Long-form notes: docs/term_reference.md

use crate::analysis::report;
use crate::config::Flags;
use crate::error::Result;
use crate::geom::Positions;
use crate::model::build::{self as bld, RelaxationCase};
use crate::model::{kissing_loop as klmod, kl_diag as kld, motifseam as mseam, stacking as stk};
use crate::solve::elastic::RelaxResult;
use crate::solve::lbfgs::Options;
use crate::solve::{
    axisbend as abm, bendbalance as bb, cageramp, capsule as cap, coaxstack as cst,
    crossover as cx, curl as cu, curvature as cvm, junction as jnc, klformed as kfm,
    klregister as klr, propeller as prp, twist as twm,
};

/// Truss rescale applied on the plain route when the caller leaves it unset.
///
/// One value with [`crate::units::K_STACK_SCALE`]; `Flags::default()` reads it from here.
pub const K_STACK_SCALE_DEFAULT: f64 = crate::units::K_STACK_SCALE;

/// Truss rescale on the staged route.
pub const K_STACK_SCALE_STAGED: f64 = 1.0;

/// The soft stage of a clasp fold, recorded before the full stiffness came back.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ClaspFold {
    /// Energy with the clasp stems softened, pN*nm. The junction-state search ranks on this.
    pub energy: f64,
    /// Its gradient ratio.
    pub grad_ratio: f64,
    /// Its iterations.
    pub n_iter: usize,
}

/// One stall kick: a relax from the stalled result with every site displaced.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StallKick {
    /// Energy and gradient ratio of the result the kick started from.
    pub energy_before: f64,
    pub grad_ratio_before: f64,
    /// Energy and gradient ratio the kicked relax ended at.
    pub energy_after: f64,
    pub grad_ratio_after: f64,
    pub n_iter: usize,
    /// Whether the kicked result replaced the one it started from.
    pub kept: bool,
}

/// The curl polish: a stalled final relax continued with curl's exact gradient.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CurlPolish {
    /// Energy and gradient ratio of the stalled result.
    pub energy_before: f64,
    pub grad_ratio_before: f64,
    /// Energy and gradient ratio the polish ended at.
    pub energy_after: f64,
    pub grad_ratio_after: f64,
    pub n_iter: usize,
    /// Root-mean-square displacement of the sites from the stalled result, nm.
    pub rms_move_nm: f64,
    /// Whether the polished result replaced the stalled one (the stall kicks' rule).
    pub kept: bool,
}

/// Seed of the stall kicks' displacements, so a run is reproducible.
pub const STALL_KICK_SEED: u64 = 1;

/// The stem pairs the natural-junction class reads its loops from (`solve::natural`): every base
/// pair but the kissing loops' (closed or open) and those between two strands (an assembly's
/// joins), which are not a design's own nested stems.
fn natural_stems(case: &RelaxationCase) -> Vec<(usize, usize)> {
    let kl: std::collections::HashSet<(usize, usize)> = case
        .kissing_loops
        .iter()
        .chain(&case.open_loops)
        .flat_map(|k| k.pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))))
        .collect();
    case.pairs
        .iter()
        .copied()
        .filter(|&(i, j)| !kl.contains(&(i.min(j), i.max(j))) && case.strands.same_strand(i, j))
        .collect()
}

/// Whether a coaxial seam is a true nick: the backbone of the strand it breaks is cut there,
/// i.e. a strand terminus on at least one side (a 3' end stacked on a 5' end, or a terminus
/// stacked on a strand that runs on as a flap; inside one design or across a join alike). A
/// crossover exit - the strand runs on, out of the helix, on both sides - is not a nick.
fn seam_is_nick(s: &stk::CoaxialSeam, strands: &crate::model::strands::Strands) -> bool {
    let (b1, b2) = if s.continuous_0 { (s.p1.1, s.p2.1) } else { (s.p1.0, s.p2.0) };
    let end = |i: usize| strands.prev(i).is_none() || strands.next(i).is_none();
    end(b1) || end(b2)
}

/// Idempotence flags and per-term counters for the adopted model assembly.
///
/// Caller-owned: passed in explicitly so re-assembling onto a fresh record can't double-restrain the model.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AssemblyState {
    /// Coaxial junction restraints appended.
    pub coaxial_added: bool,
    /// Released loops' cross-loop coupling removed ([`crate::model::kl_release::mask`]).
    pub released_masked: bool,
    /// What each released loop lost, and the loops whose sides could not be told (left closed).
    pub released: Vec<crate::model::kl_release::Released>,
    pub release_refused: Vec<(String, String)>,
    /// Seam braces appended.
    pub seam_braced: bool,
    /// Bulge rungs appended (and the two rest retargets applied).
    pub bulge_paired: bool,
    /// KL stem braces appended.
    pub kl_stem_braced: bool,
    /// KL fixture cage appended.
    pub kl_fixtured: bool,
    /// Covalent walls set on the backbone-class edges.
    pub walled: bool,

    /// Single-stranded linker edges softened. Not idempotent — the stiffness is
    /// multiplied, so a second application would soften twice.
    pub ss_linker_set: bool,
    /// Design-coaxial seams given stack steps.
    pub seam_stacked: bool,
    /// Cage/helix boundary steps braced.
    pub motif_braced: bool,
    /// The bend-diagonal stiffness actually applied, when overridden.
    pub k_diagonal_bend: Option<f64>,
    /// The truss scale actually applied.
    pub k_stack_scale: Option<f64>,

    pub n_seam: usize,
    /// Coaxial restraint edges.
    pub n_coaxial: usize,
    pub n_bulge: usize,
    pub n_bulge_rest: usize,
    pub n_crossover_rest: usize,
    pub n_kl_stem: usize,
    pub n_kl_fixture: usize,
    pub n_kl_flank_released: usize,
    pub n_kl_half: usize,
    pub n_kl_half_flank_released: usize,
    pub n_k_diag_bend: usize,
    pub n_k_stack: usize,
    pub n_klreg: usize,
    pub n_klpose: usize,
    pub n_bend_balance: usize,
    pub n_curl: usize,
    pub n_propeller: usize,
    pub n_twist: usize,
    /// The band the twist penalty holds inside; `None` under `twist_band = false`.
    pub twist_band: Option<crate::solve::twist::TwistBand>,
    /// `(undertwisted, overtwisted)` restrained steps outside that band at BUILD.
    pub twist_band_built: (usize, usize),
    /// What each band-continuation stage did; empty when no band is set.
    pub twist_band_ramp: Vec<crate::solve::twist::TwistBandRampStage>,
    /// Curvature windows restrained.
    pub n_curvature: usize,
    /// Base-pair length of every stack the curvature term was offered, longest first
    /// (seam-merged unless `segment_split_declared`).
    pub curvature_stacks_bp: Vec<usize>,
    /// `(above threshold, above ceiling)` curvature windows at the built geometry.
    pub curvature_built: (usize, usize),
    /// Curvature windows whose wall onset was moved up to their built value, as
    /// `(window index, built deg/step)`. Reported, never silent.
    pub curvature_exempt: Vec<(usize, f64)>,
    /// What each wall-continuation stage did; empty when the term is not attached.
    pub curvature_ramp: Vec<crate::solve::curvature::CurvRampStage>,
    /// Axis-bend windows restrained.
    pub n_axis_bend: usize,
    /// What each axis-bend continuation stage did; empty when the term is not attached.
    pub axis_bend_ramp: Vec<crate::solve::axisbend::AxisBendRampStage>,
    /// Largest BUILT rest curvature the axis-bend term holds, degrees per step.
    pub axis_bend_max_rest_deg: f64,
    /// Windows the axis-bend term declined, as `(index, built deg/step)`; NaN is a
    /// degenerate window. Never silent: these are stacks the model is NOT holding.
    pub axis_bend_dropped: Vec<(usize, f64)>,
    /// Cuts made where a seam-merged run's BUILT reading says the pairing register does not
    /// continue.
    pub n_register_cuts: usize,
    /// Conditioning of the axis estimate at the BUILT geometry: `(windows tapered, windows off,
    /// smallest axis conditioning, smallest comb norm)`. A design tool's own duplexes read 1.0,
    /// so anything smaller is a stack whose register does not continue.
    pub axis_bend_cond_built: (usize, usize, f64, f64),
    /// Backbone edges softened and given an absolute ceiling as single-stranded linkers.
    pub n_ss_linker: usize,
    /// Those edges' longest BUILT length, nm — the population the absolute ceiling is
    /// for, which a rest-relative band cannot see.
    pub ss_linker_max_built_nm: f64,
    /// Records held by the KL coaxial term.
    pub n_kl_coax: usize,
    /// Records held by the crossover-angle term.
    pub n_crossover: usize,
    /// Capsule pairs after same-chain exclusion.
    pub n_capsule_pairs: usize,
    /// Of those, pairs along one chain beyond [`cap::CHAIN_OVERLAP_STEPS`] that repel only under
    /// `capsule_chain_local`.
    pub n_capsule_chain_pairs: usize,
    /// Capsule floors removed between copies of an assembly.
    pub n_capsule_unfloored: usize,
    /// Capsule pairs between copies floored at a declared join's seat.
    pub n_capsule_seated: usize,
    /// Capsule pairs between copies read at a declared join's seat as its own contact.
    pub n_capsule_join_own: usize,
    /// Keys of the clasps whose stems the fold softened (`model::clasp`).
    pub clasps: Vec<String>,
    /// Crossover, propeller and curl records softened on those stems.
    pub n_clasp_softened: usize,
    /// The fold's result before `clasp_retighten` restored full stiffness; `None` when nothing
    /// was softened or the flag is off.
    pub clasp_fold: Option<ClaspFold>,
    /// The clasp hairpins turned for their other isomer (`clasp_isomer_other`).
    pub clasp_isomer_turns: Vec<crate::model::clasp::HairpinTurn>,
    /// The progressive axis-bend law's phase-in stages; `scale` is the onset multiplier.
    pub axis_bend_phase_in: Vec<crate::solve::axisbend::AxisBendRampStage>,
    /// The curl polish of a stalled final relax, when one ran.
    pub curl_polish: Option<CurlPolish>,
    /// Every stall kick tried on the final relax, in order.
    pub stall_kicks: Vec<StallKick>,
    /// What the cage/helix boundary brace wrote.
    pub motif_brace: crate::model::motifseam::BoundaryBrace,
    /// Caged motifs given a steric envelope of their own.
    pub n_motif_envelope: usize,
    /// Per envelope, `(capsules, radius nm)`.
    pub motif_capsule_caps: Vec<(usize, f64)>,
    /// Nucleotides those capsules cover.
    pub n_motif_capsule_nt: usize,
    /// Eligible capsule pairs with an envelope on one side.
    pub n_motif_capsule_pairs: usize,
    /// Backbone-class edges carrying a covalent wall.
    pub n_wall: usize,
    /// Design-coaxial seams merged into stack steps.
    pub n_seam_stack: usize,
    /// Diagonal edges appended across those seams.
    pub n_seam_stack_edges: usize,
    /// Seam diagonals not appended because the pair already had an edge.
    pub n_seam_stack_dup: usize,
    /// Bending triples appended across those seams.
    pub n_seam_stack_bends: usize,
    /// Crossover bend records (final crossover stage only).
    pub n_xo_bend: usize,
    /// Natural junctions (`solve::natural`) found under `natural_junction`.
    pub natural: crate::solve::natural::NaturalJunctions,
    /// Crossover-bend records left out at natural junctions (final crossover stage only).
    pub n_xo_bend_natural: usize,
    /// Seam bend triples softened by `nick_bend_scale` (true nicks only): at a design's own
    /// seams, and at joins.
    pub n_nick_soft_design: usize,
    /// See `n_nick_soft_design`.
    pub n_nick_soft_joint: usize,
    /// Seams at a clasp stem's crossover, their stacking softened by `clasp_scale`.
    pub n_seam_clasp_softened: usize,
    /// Seams that also carry a coaxial junction strut (`COAXIAL_K_SEP`), which stays.
    pub n_seam_stack_junction: usize,
    /// Seams that were found but left to the KL coaxial term: both pairs lie in one of
    /// its stem runs.
    pub n_seam_stack_klcoax: usize,
    /// Seams whose diagonals the seam-brace finder would also have braced.
    pub n_seam_stack_brace: usize,
    /// Seams across the nicks of duplex joins between copies, given stack steps whose rests are
    /// read where the join is seated ([`JointStack`]).
    pub n_seam_stack_joint: usize,
    /// The formed-pose relaxation's report and the weld retarget's, when `kl_formed_rest` ran.
    /// Check `PoseReport::converged`: a capped pose is not formed geometry, and neither are
    /// the welds retargeted on it.
    pub kl_formed_rest: Option<(kfm::PoseReport, kfm::WeldReport)>,
    /// What the staged rigid-body drive did; `None` under `rigid_stage = false`.
    pub rigid_stage: Option<crate::solve::rigid::StageReport>,
    /// What the domain-bend drive did; `None` under `dom_bend = false`.
    pub dom_bend: Option<crate::solve::dombend::BendStageReport>,
    /// What the bending polish did; `None` under `bend_polish = false`. A refused polish
    /// (`PolishReport::accepted`) handed on the geometry it was given.
    pub bend_polish: Option<crate::solve::dombend::PolishReport>,
    /// RMS displacement, without superposition, of a supplied start from the built coordinates,
    /// nm (the rests did not move with it); `None` when the fold started at built.
    pub start_from_rmsd_nm: Option<f64>,
    /// The start-up stages were skipped: a supplied start under `quick_start`.
    pub quick_start: bool,
    /// Under `quick_start`, the start-up stages the flags and model would otherwise have run,
    /// in pipeline order.
    pub quick_skipped: Vec<&'static str>,
    /// What the KL-diagonal boost delivered, read back off the model; `None` when it did not run.
    pub kl_diag: Option<kld::DiagReport>,
    /// The ring the fold was solved as under `assembly_symmetric`; `None` without it.
    pub symmetry: Option<crate::solve::symmetry::SymmetryReport>,
    /// Under `assembly_symmetric`, the stretch edges and bending triples added so every copy
    /// carries every restraint one of them carries (`ring_close_restraints`); `None`
    /// before that ran or without the flag.
    pub ring_closed: Option<(usize, usize)>,
    /// Under `assembly_symmetric`, why an assembly of two or more copies was solved without
    /// the constraint (not a ring); `None` for a ring, a single copy, or without the flag.
    pub symmetry_declined: Option<String>,
}

/// Segment list for the seam-brace finder, rebuilt at the seam floor.
///
/// Use the strict helix segmentation ([`bld::SEAM_SEGMENT_MIN_BP`]), not `case.segments` ([`bld::SEGMENT_MIN_BP`]) - by the solver's floor every seam candidate is already segmented and braces vanish.
#[must_use]
pub fn seam_segments(case: &RelaxationCase) -> Vec<Vec<(usize, usize)>> {
    crate::solve::rigid::helix_segments(&case.pairs, bld::SEAM_SEGMENT_MIN_BP)
}

/// The stack set the curvature-family terms read, and the number of register cuts: seam-merged
/// runs (unless `segment_split_declared`), cut where the BUILT reading breaks register. Shared
/// by the curvature wall and the axis-bend term.
#[must_use]
pub fn curvature_family_segments(
    case: &RelaxationCase,
    flags: &crate::config::Flags,
    seams: &[stk::CoaxialSeam],
    pos_built: &Positions,
    exclude_pairs: &[(usize, usize)],
) -> (Vec<Vec<(usize, usize)>>, usize) {
    let merged = if seams.is_empty() || flags.segment_split_declared {
        case.segments.clone()
    } else {
        stk::merge_seam_segments(&case.segments, seams)
    };
    crate::solve::curvature::split_at_register_breaks(
        &merged,
        exclude_pairs,
        pos_built,
        crate::solve::axisbend::AXIS_BEND_BUILT_MAX_DEG,
    )
}

/// The stack set carried across the duplex joins between copies (a sticky end, an inverted cap):
/// `case.segments` followed by one segment per joint, the design's seams followed by the joints'
/// own, and the joints. Every stack record that crosses a joint (seam struts and bend triples,
/// twist steps, curvature and axis-bend windows) rests where the joint is seated
/// ([`stk::seated_frame`]), so each joint is stacked as the same duplex drawn in one design.
#[derive(Debug, Clone)]
pub struct JointStack {
    /// The duplex joins, one per segment past `case.segments`.
    pub joints: Vec<stk::DuplexJoint>,
    /// `case.segments`, then each joint's own segment.
    pub segments: Vec<Vec<(usize, usize)>>,
    /// The design's seams, then the joints' ([`stk::joint_seams`]).
    pub seams: Vec<stk::CoaxialSeam>,
    /// How many of `seams` are the design's.
    pub n_design_seams: usize,
    /// Where each copy's nucleotides lie.
    pub layout: crate::model::assembly::CopyLayout,
}

impl JointStack {
    /// The joints' pairs, normalized `(min, max)`.
    #[must_use]
    pub fn pairs(&self) -> std::collections::BTreeSet<(usize, usize)> {
        self.joints
            .iter()
            .flat_map(|j| j.fwd.iter().zip(&j.rev).map(|(&a, &b)| (a.min(b), a.max(b))))
            .collect()
    }

    /// The stack runs (merged across every seam when `merge`), split into those inside one copy
    /// and those crossing a joint, each crossing run with its seated frame.
    #[must_use]
    pub fn runs(&self, p0: &Positions, merge: bool) -> (Vec<Vec<(usize, usize)>>, Vec<FramedRun>) {
        let runs = if merge {
            stk::merge_seam_segments(&self.segments, &self.seams)
        } else {
            self.segments.clone()
        };
        let (mut plain, mut framed) = (Vec::new(), Vec::new());
        for r in runs {
            match stk::seated_frame(p0, &r, &self.joints, &self.layout) {
                Some(f) => framed.push((r, f)),
                None => plain.push(r),
            }
        }
        (plain, framed)
    }

    /// `excl` less the joints' own pairs, which the stack terms read on their seated frames.
    #[must_use]
    pub fn without_joint_pairs(&self, excl: Vec<(usize, usize)>) -> Vec<(usize, usize)> {
        let jp = self.pairs();
        excl.into_iter().filter(|&(a, b)| !jp.contains(&(a.min(b), a.max(b)))).collect()
    }
}

/// A stack run crossing a joint, and the coordinates its rests are read on.
pub type FramedRun = (Vec<(usize, usize)>, Positions);

/// The [`JointStack`] of an assembly whose duplex joins (on the plain duplex register, or
/// through palindromic sites declared on the A-form family) meet stems by covalent steps; `None` for a single copy, an
/// assembly with no such join, a join that meets no stem, or one the phase gate reads open where
/// the solve starts. The solve builds it under
/// [`Flags::assembly_join_stack`](crate::config::Flags::assembly_join_stack), adopted.
#[must_use]
pub fn joint_stack(
    case: &RelaxationCase,
    p0: &Positions,
    design_seams: &[stk::CoaxialSeam],
) -> Option<JointStack> {
    let plan = case.assembly.as_ref()?;
    let (mut joints, mut segments) = (Vec::new(), case.segments.clone());
    for k in &case.kissing_loops {
        // A join the phase gate reads open where the solve starts takes rungs only, and its
        // stack records wait with its cage: a solve from the formed join (the final crossover
        // stage) reads it met and stacks it.
        // A duplex join between copies: one on the plain duplex register (`unstacked_loops`), or
        // one through palindromic sites declared on the A-form family, which is caged as a
        // duplex of its own length. One model: every inter-copy duplex join stacks across its
        // nicks. A kissing loop declared on the A-form family is a loop, not a duplex join.
        let palindromic = plan.joins.iter().find(|j| j.key == k.key).is_some_and(|j| {
            plan.palindromic_sites.contains(&j.a.site) && plan.palindromic_sites.contains(&j.b.site)
        });
        let duplex = plan.unstacked_loops.contains(&k.key)
            || (palindromic && case.cage.aform.contains(&k.key));
        if !duplex
            || !case.restrains(&k.key)
            || !bld::is_join(k, Some(&plan.layout))
            || case.phase_free_loops.contains_key(&k.key)
        {
            continue;
        }
        joints.push(stk::DuplexJoint {
            key: k.key.clone(),
            fwd: k.pairs.iter().map(|p| p.0).collect(),
            rev: k.pairs.iter().map(|p| p.1).collect(),
        });
    }
    // A duplex declared as adjacent joins (a sticky end written as two half-site joins) is one
    // joint, as when declared as one join: one segment, a seam at each nick.
    let joints: Vec<stk::DuplexJoint> = stk::merge_continuous_joints(joints)
        .into_iter()
        .filter_map(|j| {
            let seg = j.segment()?;
            segments.push(seg);
            Some(j)
        })
        .collect();
    if joints.is_empty() {
        return None;
    }
    let crossover: std::collections::HashSet<(usize, usize)> = case
        .edges
        .iter()
        .zip(&case.edge_class)
        .filter(|(_, c)| matches!(c, crate::io::EdgeClass::Crossov))
        .map(|(&(u, v), _)| (u.min(v), u.max(v)))
        .collect();
    let own = stk::joint_seams(
        p0,
        &segments,
        case.segments.len(),
        &case.strands,
        &crossover,
        &stk::seam_ends(design_seams),
    );
    if own.is_empty() {
        return None;
    }
    let mut seams = design_seams.to_vec();
    seams.extend(own);
    Some(JointStack {
        joints,
        segments,
        seams,
        n_design_seams: design_seams.len(),
        layout: plan.layout.clone(),
    })
}

/// One curvature-family group: its stack segments, and the frame its built reading is taken on
/// (`None`: the build itself).
type FamilyGroup = (Vec<Vec<(usize, usize)>>, Option<Positions>);

/// The curvature-family stack groups with the coordinates each group's built reading is taken
/// on: one group at the build for the runs inside one copy, and one per run crossing a joint at
/// its seated frame. Without a [`JointStack`], [`curvature_family_segments`] as one group.
fn curvature_family_groups(
    case: &RelaxationCase,
    flags: &crate::config::Flags,
    seams: &[stk::CoaxialSeam],
    joint: Option<&JointStack>,
    pos_built: &Positions,
    exclude_pairs: &[(usize, usize)],
) -> (Vec<FamilyGroup>, usize) {
    let Some(js) = joint else {
        let (segs, n_cut) = curvature_family_segments(case, flags, seams, pos_built, exclude_pairs);
        return (vec![(segs, None)], n_cut);
    };
    let max = crate::solve::axisbend::AXIS_BEND_BUILT_MAX_DEG;
    let (plain, framed) = js.runs(pos_built, !flags.segment_split_declared);
    let (segs, mut n_cut) =
        crate::solve::curvature::split_at_register_breaks(&plain, exclude_pairs, pos_built, max);
    let mut out = vec![(segs, None)];
    for (r, f) in framed {
        let (segs, n) = crate::solve::curvature::split_at_register_breaks(
            std::slice::from_ref(&r),
            exclude_pairs,
            &f,
            max,
        );
        n_cut += n;
        out.push((segs, Some(f)));
    }
    (out, n_cut)
}

/// The loops the KL coaxial term restrains: those carrying their closing restraints, less the
/// alpha kissing loops and the duplex-register joins ([`cx::kl_coax_restrains`]) and the loops
/// declared on the A-form family, whose stems no deposit fitted the term on. The seam stacking
/// leaves exactly these loops' stem runs to the term.
#[must_use]
/// The stacked non-canonical pairs the KL coaxial term anchors on, read within each copy of an
/// assembly only (a pair across copies is where a start happens to place them), all of them
/// for a single design. PROBE_OLD_KLCOAX=1 reads them across copies as before.
fn kl_coax_bulge_pairs(case: &RelaxationCase, p0: &Positions) -> Vec<(usize, usize)> {
    let bp = klmod::bulge_pairs(p0, &case.pairs, klmod::NONCANONICAL_PAIR_TOL_NM);
    match case.assembly.as_ref().filter(|a| a.copies > 1) {
        Some(a) if std::env::var("PROBE_OLD_KLCOAX").is_err() => {
            bp.into_iter().filter(|&(i, j)| a.layout.same_copy(i, j)).collect()
        }
        _ => bp,
    }
}

pub fn kl_coax_specs(case: &RelaxationCase) -> Vec<cx::KlSpec> {
    let duplex: &[String] = case.assembly.as_ref().map_or(&[], |a| a.unstacked_loops.as_slice());
    case.kissing_loops
        .iter()
        .filter(|k| case.restrains(&k.key) && cx::kl_coax_restrains(k.pairs.len(), &k.key, duplex))
        .filter(|k| !case.cage.aform.contains(&k.key))
        .map(|k| cx::KlSpec { pairs: k.pairs.clone() })
        .collect()
}

/// Base pairs of every kissing loop that is not closed at the built geometry.
///
/// Exclude these from terms whose rests come from built geometry, or a hinged clasp gets welded open at its splayed length.
#[must_use]
pub fn unformed_kl_pairs(case: &RelaxationCase, pos: &Positions) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for kl in &case.kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let worst = kl.pairs.iter().map(|&(a, b)| pos.dist(a, b)).fold(0.0f64, f64::max);
        if worst > 2.0 * crate::units::KL_TARGET_NM {
            out.extend(kl.pairs.iter().copied());
        }
    }
    out
}

/// An assembly's seam braces with their rests ([`stk::seam_braces_framed`]), read in frames no
/// placement changes: each copy's own rows of `p0` (a rigid cut of the drawn tile), and each
/// inter-copy join's seated pose, copy `a`'s rows with copy `b`'s moved by the join's seat
/// ([`crate::model::assembly::JoinPlan::seat_nm`], as the capsule floors and joint seams read
/// it). An intra-copy pair is a candidate in its copy's frame and in every frame of a join
/// touching its copy; a join's own cross-copy pair only in that join's frame. Ties are decided
/// copy-relatively: the copy frame, then the join's site on the pair's copy and that copy's
/// role in it, then the partner's side and copy-local indices. A kissing loop is unformed (its
/// pairs not braced) by the same test as [`unformed_kl_pairs`], read in its own frame. A
/// cross-copy pair no join owns stays on `p0`, as before.
#[must_use]
pub fn assembly_seam_braces(
    case: &RelaxationCase,
    plan: &crate::model::assembly::AssemblyPlan,
    p0: &Positions,
) -> Vec<((usize, usize), f64)> {
    use std::collections::{BTreeMap, BTreeSet};
    let layout = &plan.layout;
    let norm2 = |(a, b): (usize, usize)| (a.min(b), a.max(b));
    let pl: Vec<(usize, usize)> = case.pairs.iter().map(|&p| norm2(p)).collect();
    let intra = |(a, b): (usize, usize)| {
        let (ca, cb) = (layout.copy_of(a), layout.copy_of(b));
        (ca == cb).then_some(ca)
    };
    let local = |i: usize| i - layout.start(layout.copy_of(i));
    let mut positions = vec![p0.clone()];
    let mut frames: Vec<stk::SeamFrame> = (0..layout.copies())
        .map(|c| stk::SeamFrame {
            pos: 0,
            members: (0..pl.len()).filter(|&k| intra(pl[k]) == Some(c)).collect(),
            key: (0, String::new(), String::new()),
        })
        .collect();
    let kl_pairs: BTreeMap<&str, BTreeSet<(usize, usize)>> = case
        .kissing_loops
        .iter()
        .map(|k| (k.key.as_str(), k.pairs.iter().map(|&p| norm2(p)).collect()))
        .collect();
    let mut join_frames: Vec<(usize, &crate::model::assembly::JoinPlan)> = Vec::new();
    for jp in &plan.joins {
        if !jp.inter_copy || jp.a.copy == jp.b.copy {
            continue;
        }
        let (r, t) = &jp.seat_nm;
        let mut rows: Vec<crate::geom::Vec3> = p0.rows().collect();
        for x in layout.range(jp.b.copy) {
            rows[x] = crate::linalg::add(crate::linalg::mat_vec(r, p0.row(x)), *t);
        }
        positions.push(Positions::from_rows(&rows));
        let own = kl_pairs.get(jp.key.as_str());
        let members = (0..pl.len())
            .filter(|&k| match intra(pl[k]) {
                Some(c) => c == jp.a.copy || c == jp.b.copy,
                None => own.is_some_and(|o| o.contains(&pl[k])),
            })
            .collect();
        frames.push(stk::SeamFrame {
            pos: positions.len() - 1,
            members,
            key: (1, jp.a.site.clone(), jp.b.site.clone()),
        });
        join_frames.push((frames.len() - 1, jp));
    }
    frames.push(stk::SeamFrame {
        pos: 0,
        members: (0..pl.len()).collect(),
        key: (2, String::new(), String::new()),
    });
    let global = frames.len() - 1;
    let holders: Vec<Vec<(usize, stk::FrameRank)>> = (0..pl.len())
        .map(|k| match intra(pl[k]) {
            Some(c) => {
                let mut h = vec![(c, (0, String::new(), 0))];
                for (f, jp) in &join_frames {
                    if jp.a.copy == c {
                        h.push((*f, (1, jp.a.site.clone(), 0)));
                    }
                    if jp.b.copy == c {
                        h.push((*f, (1, jp.b.site.clone(), 1)));
                    }
                }
                h
            }
            None => {
                let h: Vec<(usize, stk::FrameRank)> = join_frames
                    .iter()
                    .filter(|(f, _)| frames[*f].members.contains(&k))
                    .map(|(f, _)| (*f, (1, String::new(), 0)))
                    .collect();
                if h.is_empty() {
                    vec![(global, (2, String::new(), 0))]
                } else {
                    h
                }
            }
        })
        .collect();
    let partner_key = |k: usize, m: usize| -> (u8, usize, usize) {
        let side = match (intra(pl[k]), intra(pl[m])) {
            (_, None) => 2,
            (Some(ck), Some(cm)) if ck == cm => 0,
            _ => 1,
        };
        (side, local(pl[m].0), local(pl[m].1))
    };
    // Unformed kissing loops, each read in its own frame.
    let mut excl: BTreeSet<(usize, usize)> = BTreeSet::new();
    for kl in &case.kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let cross = kl.pairs.iter().any(|&p| intra(norm2(p)).is_none());
        let pos = if cross {
            join_frames
                .iter()
                .find(|(_, jp)| jp.key == kl.key)
                .map_or(p0, |(f, _)| &positions[frames[*f].pos])
        } else {
            p0
        };
        let worst = kl.pairs.iter().map(|&(a, b)| pos.dist(a, b)).fold(0.0f64, f64::max);
        if worst > 2.0 * crate::units::KL_TARGET_NM {
            excl.extend(kl.pairs.iter().map(|&p| norm2(p)));
        }
    }
    let in_seg: BTreeSet<(usize, usize)> =
        seam_segments(case).iter().flatten().map(|&p| norm2(p)).collect();
    let skip: Vec<bool> = pl.iter().map(|p| in_seg.contains(p) || excl.contains(p)).collect();
    stk::seam_braces_framed(
        &pl,
        &positions,
        &frames,
        &holders,
        &partner_key,
        &skip,
        stk::SEAM_MAX_RISE_NM,
        stk::SEAM_MAX_ANGLE_DEG,
    )
}

/// Base pairs of every open kissing loop, as `build_case` judged openness.
///
/// Distinct from [`unformed_kl_pairs`] - the two "not closed" predicates differ.
#[must_use]
pub fn open_kl_pairs(case: &RelaxationCase) -> Vec<(usize, usize)> {
    case.open_loops.iter().flat_map(|k| k.pairs.iter().copied()).collect()
}

/// Attaches every adopted physical term to `case.model`, in place.
///
/// Errors propagate from the coaxial-restraint builder and from a truss rescale whose selector matches nothing.
#[allow(clippy::too_many_lines)]
pub fn build_solve_model(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
) -> Result<()> {
    // Bound unconditionally: later blocks depend on this regardless of which gated block ran.
    let p0 = case.pos_built.clone();

    // ── coaxial junction restraints ──
    // Idempotent: appends edges, so a second call would double-restrain.
    if !state.coaxial_added {
        let js = jnc::find_junctions(
            &p0,
            &case.segments,
            jnc::COAXIAL_K_THETA,
            None,
            Some(&case.strands),
        );
        let (e, r, k) =
            jnc::coaxial_stack_edges(&p0, &case.segments, None, jnc::COAXIAL_K_SEP, &js)?;
        append_struts(&mut case.model, &e, &r, &k);
        state.coaxial_added = true;
        state.n_coaxial = e.len();
    }

    // ── covalent wall ──
    // Walls index the case's own edges, which are the model's first edges in order;
    // everything appended below is unwalled by construction.
    if flags.backbone_wall && !state.walled {
        let covalent: Vec<bool> =
            case.edge_class.iter().map(|c| *c == crate::io::EdgeClass::Backbone).collect();
        state.n_wall = case.model.set_covalent_wall(&covalent, covalent_wall_band())?;
        state.walled = true;
    }

    // After the wall, which replaces the whole wall list. A step with ONE unpaired endpoint is
    // the hinge's ANCHOR and keeps the duplex treatment (the ssRNA bend rigidity's `paired` test).
    if flags.ss_linker_free && !state.ss_linker_set {
        let paired: std::collections::HashSet<usize> =
            case.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
        let ss: Vec<bool> = case
            .edges
            .iter()
            .zip(case.edge_class.iter())
            .map(|(&(a, b), &cls)| {
                cls == crate::io::EdgeClass::Backbone
                    && !paired.contains(&a)
                    && !paired.contains(&b)
            })
            .collect();
        state.ss_linker_max_built_nm = case
            .edges
            .iter()
            .zip(ss.iter())
            .filter(|(_, &s)| s)
            .map(|(&(a, b), _)| p0.dist(a, b))
            .fold(0.0_f64, f64::max);
        state.n_ss_linker = case.model.set_ss_linker_edges(
            &ss,
            crate::units::SS_LINKER_K_RATIO,
            crate::units::SS_LINKER_STEP_UPPER_NM,
            crate::units::COVALENT_STEP_LOWER_NM,
            crate::units::K_COVALENT_WALL,
        )?;
        state.ss_linker_set = true;
    }

    // ── design-coaxial seams as stack steps ──
    // Before the seam braces (which skip edges already present) and before the two
    // rescales (which match the builder's raw diagonal stiffnesses, used here too).
    let mut seams: Vec<stk::CoaxialSeam> = Vec::new();
    let mut joint: Option<JointStack> = None;
    if flags.coaxial_seam_stack {
        let found = stk::coaxial_seams(
            &p0,
            &case.segments,
            crate::units::COAXIAL_STEP_MID_NM,
            crate::units::COAXIAL_STEP_RUNG_DEG,
        );
        // A seam inside a KL coaxial stem run is that term's to hold.
        let klcoax_runs: Vec<std::collections::BTreeSet<usize>> = if flags.kl_coaxial {
            let specs = kl_coax_specs(case);
            let bp = kl_coax_bulge_pairs(case, &p0);
            let (recs, _) = cx::kl_coaxial_records(
                &p0,
                &case.pairs,
                &specs,
                &bp,
                &case.strands,
                flags.kl_coaxial_n_stem,
                crate::units::KL_TARGET_NM,
                0.5,
            );
            recs.iter()
                .flat_map(|r| {
                    [r.far_a.iter().copied().collect(), r.far_b.iter().copied().collect()]
                })
                .collect()
        } else {
            Vec::new()
        };
        let in_klcoax = |s: &stk::CoaxialSeam| {
            klcoax_runs
                .iter()
                .any(|run| [s.p1.0, s.p1.1, s.p2.0, s.p2.1].iter().all(|nt| run.contains(nt)))
        };
        let (mine, theirs): (Vec<_>, Vec<_>) = found.into_iter().partition(|s| !in_klcoax(s));
        state.n_seam_stack_klcoax = theirs.len();
        if !state.seam_stacked {
            let have = klmod::normalised_edge_set(&case.model);
            let placed = std::env::var("PROBE_SEAM_PLACED").is_ok_and(|v| v == "1");
            let brace_edges: std::collections::BTreeSet<(usize, usize)> =
                match case.assembly.as_ref().filter(|_| !placed) {
                    Some(plan) => {
                        assembly_seam_braces(case, plan, &p0).into_iter().map(|(e, _)| e).collect()
                    }
                    None => stk::seam_braces(
                        &p0,
                        &case.pairs,
                        &seam_segments(case),
                        stk::SEAM_MAX_RISE_NM,
                        stk::SEAM_MAX_ANGLE_DEG,
                        &unformed_kl_pairs(case, &p0),
                    )
                    .into_iter()
                    .collect(),
                };
            state.n_seam_stack_brace = mine
                .iter()
                .filter(|s| {
                    let (a1, b1) = s.p1;
                    let (a2, b2) = s.p2;
                    brace_edges.contains(&(a1.min(b2), a1.max(b2)))
                        || brace_edges.contains(&(a2.min(b1), a2.max(b1)))
                })
                .count();
            let (st, dup) = stk::seam_stack_struts(
                &p0,
                &mine,
                crate::units::K_STACK,
                bld::K_DIAGONAL_BEND_SOFT,
                &have,
            );
            let mut st = st;
            let triples = stk::seam_bend_triples(&mine, &case.segments);
            let mut ei = vec![crate::units::EI_STRAND; triples.len()];
            if flags.nick_bend_scale != 1.0 {
                // Seam by seam, in `seam_bend_triples`' order: only true nicks.
                let mut k = 0;
                for s in &mine {
                    let m = stk::seam_bend_triples(std::slice::from_ref(s), &case.segments).len();
                    if seam_is_nick(s, &case.strands) {
                        for x in &mut ei[k..k + m] {
                            *x *= flags.nick_bend_scale;
                        }
                        state.n_nick_soft_design += m;
                    }
                    k += m;
                }
                debug_assert_eq!(k, ei.len());
            }
            // The clasp rule: stacking across a seam at a clasp stem's crossover is softened
            // with that crossover's other junction restraints.
            let (_, stems) = clasp_stems(case, flags);
            if stems.iter().any(|&x| x) {
                let n = case.pos_built.len();
                let bonded: std::collections::HashSet<(usize, usize)> = case
                    .edges
                    .iter()
                    .zip(&case.edge_class)
                    .filter(|(_, c)| {
                        matches!(c, crate::io::EdgeClass::Backbone | crate::io::EdgeClass::Crossov)
                    })
                    .map(|(&(u, v), _)| (u.min(v), u.max(v)))
                    .collect();
                let quads: Vec<_> = mine.iter().map(|m| (m.p1.0, m.p1.1, m.p2.0, m.p2.1)).collect();
                let at =
                    crate::model::clasp::seams_at_stems(&quads, &case.segments, &stems, &bonded, n);
                let mut soft_nt = std::collections::HashSet::new();
                for (q, _) in quads.iter().zip(&at).filter(|(_, &a)| a) {
                    let nts = [q.0, q.1, q.2, q.3];
                    soft_nt.extend(nts);
                    for (e, &(u, v)) in st.edges.iter().enumerate() {
                        if nts.contains(&u) && nts.contains(&v) {
                            st.k[e] *= flags.clasp_scale;
                        }
                    }
                }
                for (t, &(_, b, _)) in triples.iter().enumerate() {
                    if soft_nt.contains(&b) {
                        ei[t] *= flags.clasp_scale;
                    }
                }
                state.n_seam_clasp_softened = at.iter().filter(|&&a| a).count();
            }
            append_struts(&mut case.model, &st.edges, &st.rest, &st.k);
            case.model.append_bend_triples(&triples, &ei)?;
            state.n_seam_stack = mine.len();
            state.n_seam_stack_edges = st.edges.len();
            state.n_seam_stack_dup = dup;
            state.n_seam_stack_bends = triples.len();
            // The nicks of each duplex join between copies, stacked as the design's own seams
            // are, at the rests of the seated joint.
            if flags.assembly_join_stack {
                joint = joint_stack(case, &p0, &mine);
            }
            if let Some(js) = &joint {
                let (_, framed) = js.runs(&p0, true);
                let norm2 = |(a, b): (usize, usize)| (a.min(b), a.max(b));
                for sm in &js.seams[js.n_design_seams..] {
                    let frame = framed
                        .iter()
                        .find(|(r, _)| r.iter().any(|&p| norm2(p) == norm2(sm.p1)))
                        .map_or(&p0, |(_, f)| f);
                    let have = klmod::normalised_edge_set(&case.model);
                    let (st, dup) = stk::seam_stack_struts(
                        frame,
                        std::slice::from_ref(sm),
                        crate::units::K_STACK,
                        bld::K_DIAGONAL_BEND_SOFT,
                        &have,
                    );
                    append_struts(&mut case.model, &st.edges, &st.rest, &st.k);
                    let triples = stk::seam_bend_triples(std::slice::from_ref(sm), &js.segments);
                    let mut ei = vec![crate::units::EI_STRAND; triples.len()];
                    if flags.nick_bend_scale != 1.0 && seam_is_nick(sm, &case.strands) {
                        for x in &mut ei {
                            *x *= flags.nick_bend_scale;
                        }
                        state.n_nick_soft_joint += ei.len();
                    }
                    case.model.append_bend_triples_rested(&triples, &ei, frame)?;
                    state.n_seam_stack_edges += st.edges.len();
                    state.n_seam_stack_dup += dup;
                    state.n_seam_stack_bends += triples.len();
                }
                state.n_seam_stack_joint = js.seams.len() - js.n_design_seams;
            }
            state.seam_stacked = true;
        }
        let js = jnc::find_junctions(
            &p0,
            &case.segments,
            jnc::COAXIAL_K_THETA,
            None,
            Some(&case.strands),
        );
        state.n_seam_stack_junction = seams_with_junction_strut(&mine, &js);
        seams = mine;
    }

    // Every built-rest brace below yields to the motif on a governed site.
    let governed = case.cage.governed.clone();

    // Must run before the k_stack_scale rescale, which matches on k_edge == K_STACK and would rescale a later brace too.
    if flags.seam_braces && !state.seam_braced {
        // An assembly's braces are read in placement-independent frames (each copy's own rows,
        // each join's seated pose), so no start or placement changes the model; a design that is
        // not an assembly keeps the one geometry it has, p0, bit for bit as before.
        // PROBE (scratch tree only, census): PROBE_SEAM_PLACED=1 reads an assembly's braces on p0 as before P8c.
        let placed = std::env::var("PROBE_SEAM_PLACED").is_ok_and(|v| v == "1");
        let s = if let Some(plan) = case.assembly.as_ref().filter(|_| !placed) {
            let have: std::collections::BTreeSet<(usize, usize)> =
                case.model.stretch.edges.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
            let kept: Vec<((usize, usize), f64)> = assembly_seam_braces(case, plan, &p0)
                .into_iter()
                .filter(|(e, _)| !have.contains(e))
                .collect();
            let k = case.model.stretch.k_edge.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            stk::Struts {
                edges: kept.iter().map(|x| x.0).collect(),
                rest: kept.iter().map(|x| x.1).collect(),
                k: vec![k; kept.len()],
            }
        } else {
            let excl = unformed_kl_pairs(case, &p0);
            stk::add_seam_braces(
                &p0,
                &case.pairs,
                &seam_segments(case),
                &case.model.stretch.edges,
                &case.model.stretch.k_edge,
                None,
                stk::SEAM_MAX_RISE_NM,
                stk::SEAM_MAX_ANGLE_DEG,
                &excl,
            )
        };
        let keep: Vec<usize> = (0..s.edges.len())
            .filter(|&i| !(governed.contains(&s.edges[i].0) || governed.contains(&s.edges[i].1)))
            .collect();
        let edges: Vec<(usize, usize)> = keep.iter().map(|&i| s.edges[i]).collect();
        let rest: Vec<f64> = keep.iter().map(|&i| s.rest[i]).collect();
        let k: Vec<f64> = keep.iter().map(|&i| s.k[i]).collect();
        append_struts(&mut case.model, &edges, &rest, &k);
        note_dropped(&mut case.cage, "seam_braces", s.edges.len() - edges.len());
        state.seam_braced = true;
        state.n_seam = edges.len();
    }

    // ── A:A bulge rungs, and the two rest-length retargets ──
    // Bulge rungs come BEFORE the rest corrections, which read the edge list.
    if flags.bulge_pairs && !state.bulge_paired {
        // Built at the unscaled K_STACK, so a bulge rung isn't softer than a base pair and the rescale below can match it.
        let (n_bulge, _bg, dropped) = klmod::add_bulge_pairs(
            &mut case.model,
            &p0,
            &case.pairs,
            crate::units::K_STACK,
            &governed,
        );
        note_dropped(&mut case.cage, "bulge_pairs", dropped);
        if flags.bulge_rest {
            // Runs from KL units, not per-bulge windows, so the two leading steps get distinct lengths.
            // Only the loops the model restrains as a kissing complex: the retarget is the
            // complex's bulge geometry, and a loop left open or unrestrained has none.
            let restrained: Vec<_> =
                case.kissing_loops.iter().filter(|k| case.restrains(&k.key)).cloned().collect();
            let runs = klmod::kl_unit_runs(&p0, &case.pairs, &restrained);
            let recs = klmod::correct_bulge_rest(&mut case.model, &runs, &case.cage.motif_rested);
            state.n_bulge_rest = recs.len();
        }
        if flags.crossover_rest {
            let recs = bld::correct_crossover_rest(
                &mut case.model,
                &case.pairs,
                &case.cage.motif_rested,
                flags.crossover_rest_target,
            );
            state.n_crossover_rest = recs.len();
        }
        state.bulge_paired = true;
        state.n_bulge = n_bulge;
    }

    // ── the cage/helix boundary as a stack step ──
    // The ideal duplex on the straddling members, as the seam block does. AFTER the two rest
    // corrections (so it has the last word) and before the two rescales.
    if flags.motif_boundary_brace && !state.motif_braced {
        let sites: std::collections::BTreeSet<usize> =
            case.motif_lock.locked.iter().flat_map(|m| m.sites.iter().copied()).collect();
        state.motif_brace = mseam::brace(
            &mut case.model,
            &p0,
            &case.pairs,
            &sites,
            crate::model::helixfit::HelixParams::default(),
            bld::DUPLEX_RETARGET_MIN_MOVE_NM,
            crate::units::K_BACKBONE,
            crate::units::K_STACK,
            bld::K_DIAGONAL_BEND_SOFT,
        )?;
        state.motif_braced = true;
    }

    // The loops the KL braces reach: all but a strain reference's joined sites, which the
    // assembly's copies carry no braces at (`CaseOptions::unbraced_kl_keys`).
    let braced: Vec<crate::io::pyfurnace_pk::KissingLoop> = case
        .kissing_loops
        .iter()
        .filter(|k| !case.unbraced_loops.contains(&k.key))
        .cloned()
        .collect();

    // ── KL stem braces ──
    if flags.kl_stem_braces && !state.kl_stem_braced {
        let tmpl = klmod::kl_stem_template(&p0, &case.pairs, &braced);
        let rep = klmod::add_kl_stem_braces(
            &mut case.model,
            &p0,
            &case.pairs,
            &braced,
            flags.kl_stem_k.unwrap_or(klmod::KL_STEM_K),
            tmpl,
            flags.brace_long_scale,
            &governed,
        );
        note_dropped(&mut case.cage, "kl_stem_braces", rep.n_governed_dropped);
        state.kl_stem_braced = true;
        state.n_kl_stem = rep.n_edges;
    }

    // ── the KL fixture cage ──
    if flags.kl_fixture && !state.kl_fixtured {
        let rep = klmod::add_kl_fixture(
            &mut case.model,
            &p0,
            &case.pairs,
            &braced,
            &case.segments,
            flags.kl_fixture_k.unwrap_or(klmod::KL_FIXTURE_K),
            1.0,
            klmod::KL_FIXTURE_TERMINAL_BP,
            flags.kl_release_flank,
            &governed,
        );
        note_dropped(&mut case.cage, "kl_fixture", rep.n_governed_dropped);
        state.kl_fixtured = true;
        state.n_kl_fixture = rep.n_edges;
        state.n_kl_flank_released = rep.n_flank_released;
    }

    // Must run before any force-capped term creates max_dev.
    if flags.kl_half_rigid {
        // A half-declared site is read from the tile's declaration, so on every copy.
        // An assembly's copies each read their own design's sites.
        let akl_sites = match case.assembly.as_ref() {
            Some(a) => match a.layout.uniform_len() {
                Some(l) => klmod::akl_site_cores(&case.unpaired_loops, a.copies, l),
                None => a.half_site_cores.clone(),
            },
            None => klmod::akl_site_cores(&case.unpaired_loops, 1, 0),
        };
        let rep = klmod::add_kl_half_rigid(
            &mut case.model,
            &p0,
            &case.pairs,
            &braced,
            &akl_sites,
            flags.kl_half_k,
            crate::units::KL_TARGET_NM,
            flags.kl_half_all,
            flags.kl_release_flank,
            &governed,
        );
        note_dropped(&mut case.cage, "kl_half_rigid", rep.n_governed_dropped);
        state.n_kl_half = rep.n_edges;
        state.n_kl_half_flank_released = rep.n_flank_released;
    }

    // Rescales edges already at their build-time value; never rebuilds.
    if let Some(kdb) = flags.k_diagonal_bend {
        // Matches either build-time value, since the builder emits the softened constant by default.
        let mut n = 0usize;
        for k in &mut case.model.stretch.k_edge {
            if close_rel(*k, crate::units::K_DIAGONAL_BEND_UNSOFTENED, 0.02)
                || close_rel(*k, bld::K_DIAGONAL_BEND_SOFT, 0.02)
            {
                *k = kdb;
                n += 1;
            }
        }
        if n > 0 {
            state.n_k_diag_bend = n;
            state.k_diagonal_bend = Some(kdb);
        }
    }

    if (flags.k_stack_scale - 1.0).abs() > f64::EPSILON {
        let sel: Vec<usize> = (0..case.model.stretch.len())
            .filter(|&i| close_rel(case.model.stretch.k_edge[i], crate::units::K_STACK, 0.05))
            .collect();
        if sel.is_empty() {
            // Idempotent: guard on the recorded scale, not edge counts; error only if neither scaled nor unscaled edges exist.
            let done = state.k_stack_scale;
            let already = done.is_some_and(|d| (d - flags.k_stack_scale).abs() < 1e-12);
            let scaled_present = case
                .model
                .stretch
                .k_edge
                .iter()
                .any(|&k| close_rel(k, crate::units::K_STACK * flags.k_stack_scale, 0.05));
            if !already && !scaled_present {
                return Err(crate::Error::Inconsistent(format!(
                    "k_stack_scale={} requested but no edge sits at K_STACK={} nor at the \
                     scaled value; the selector is wrong",
                    flags.k_stack_scale,
                    crate::units::K_STACK
                )));
            }
        } else {
            for &i in &sel {
                case.model.stretch.k_edge[i] *= flags.k_stack_scale;
            }
            state.k_stack_scale = Some(flags.k_stack_scale);
            state.n_k_stack = sel.len();
        }
    }

    // ── KL register and pose ──
    if flags.kl_register {
        // The motif path supplies the template; otherwise reference_kl/reference_pos borrow a
        // sibling's formed loop. A loop deliberately left free gets no closing restraint of ANY
        // kind: with register and pose but no cage it is still pulled shut.
        let restrained_kls: Vec<_> =
            case.kissing_loops.iter().filter(|k| case.restrains(&k.key)).cloned().collect();
        let fixed = case.kl_motif.as_ref().map(|m| {
            klr::register_templates_fixed(
                &p0,
                &restrained_kls,
                crate::units::KL_TARGET_NM,
                klr::CLOSED_FACTOR,
                &m.register_template,
                "motif",
            )
        });
        // A loop the library put on its own motif - branched, or a length the default
        // entry does not describe - takes that motif's template; the record's template is
        // the default entry's for every other loop.
        let loop_templates: std::collections::BTreeMap<usize, Vec<[f64; 3]>> = case
            .kl_motif
            .as_ref()
            .map(|m| {
                restrained_kls
                    .iter()
                    .enumerate()
                    .filter_map(|(i, k)| {
                        m.loops.get(&k.key).map(|b| (i, b.register_template.clone()))
                    })
                    .collect()
            })
            .unwrap_or_default();
        let rt = match &fixed {
            Some(info) => klr::KLRegisterTerm::from_info_with(
                info.clone(),
                &restrained_kls,
                klr::K_REGISTER,
                flags.kl_register_scale,
                &loop_templates,
            ),
            None => klr::KLRegisterTerm::new(
                &p0,
                &restrained_kls,
                crate::units::KL_TARGET_NM,
                klr::K_REGISTER,
                flags.kl_register_scale,
                klr::CLOSED_FACTOR,
                case.reference_kl.as_ref(),
                case.reference_pos.as_ref(),
            ),
        };
        if !rt.is_empty() {
            state.n_klreg = rt.len();
            case.model.terms.kl_register = Some(Box::new(rt));
        }
        // Anchors half A and restrains half B to the template's ideal spacing, not the as-built pose.
        let pt = match fixed {
            Some(info) => klr::KLPoseTerm::from_info_with(
                info,
                &restrained_kls,
                klr::K_POSE,
                flags.kl_pose_scale,
                true,
                &loop_templates,
            ),
            None => klr::KLPoseTerm::new(
                &p0,
                &restrained_kls,
                crate::units::KL_TARGET_NM,
                klr::K_POSE,
                flags.kl_pose_scale,
                klr::CLOSED_FACTOR,
                case.reference_kl.as_ref(),
                case.reference_pos.as_ref(),
                true,
            ),
        };
        if !pt.is_empty() {
            state.n_klpose = pt.len();
            case.model.terms.kl_pose = Some(Box::new(pt));
        }
    }

    // Must run after every edge-appending term, and at top level, not nested inside another flag's block.
    if flags.kl_formed_rest {
        let (pose, weld) = kfm::apply_formed_rest(
            &mut case.model,
            &p0,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
        );
        // A capped pose is not formed geometry; callers must check PoseReport::converged.
        state.kl_formed_rest = Some((pose, weld));
    }

    // Runs last, since K_KL_PHYSICAL collides with the rescales' match value; the delivered stiffness is read back off the model.
    if let Some(scale) = flags.kl_diag_scale {
        if (scale - 1.0).abs() > f64::EPSILON {
            let rep = kld::boost_kl_diagonals(&mut case.model, &case.kissing_loops, scale);
            state.kl_diag = Some(rep);
        }
    }

    // Must sit at top level, not nested in another flag's block, or the flag no-ops.
    if flags.kl_bend_balance {
        // A loop left open has no motif to balance across: its chord is the gap to its
        // partner, and restraining the stems to it pulls the halves together.
        let sites =
            bb::bend_sites(&p0, &case.pairs, &case.closing_loops(), &case.segments, bb::NSTEP);
        if !sites.is_empty() {
            state.n_bend_balance = sites.len();
            case.model.terms.bend_balance =
                Some(Box::new(bb::BendBalanceTerm::new(sites, flags.kl_bend_balance_k, 0.0)));
        }
    }

    // ── clasps (`model::clasp`): the stems whose junction restraints the fold softens ──
    // The term blocks below rebuild their terms on every call, so the counts start afresh.
    state.clasps.clear();
    state.n_clasp_softened = 0;
    let (keys, clasp_stems) = clasp_stems(case, flags);
    state.clasps = keys;

    // ── natural junctions (`solve::natural`): out of the crossover family ──
    let natural = if flags.natural_junction {
        let js = jnc::find_junctions(
            &p0,
            &case.segments,
            jnc::COAXIAL_K_THETA,
            None,
            Some(&case.strands),
        );
        crate::solve::natural::natural_junctions(&p0, &case.segments, &js, &natural_stems(case))
    } else {
        crate::solve::natural::NaturalJunctions::default()
    };
    // The crossover family's junctions: every one but the natural (all of them, untouched,
    // when there is none).
    let family = |js: Vec<jnc::Junction>| if natural.is_empty() { js } else { natural.keep(&js) };

    // ── curl ──
    if flags.curl_term {
        let js = family(jnc::find_junctions(
            &p0,
            &case.segments,
            jnc::COAXIAL_K_THETA,
            None,
            Some(&case.strands),
        ));
        let mut t = cu::CurlTerm::new(
            &p0,
            &case.segments,
            &js,
            cu::K_CURL,
            flags.curl_scale,
            crate::units::MIN_AXIS_BP,
            cu::CURL_FD_H,
        );
        t.frozen_axis = flags.curl_frozen_axis;
        t.weights = crate::model::clasp::weights(
            &t.recs.iter().map(|r| Some((r.body_a, r.body_b))).collect::<Vec<_>>(),
            &clasp_stems,
            flags.clasp_scale,
        );
        state.n_clasp_softened += t.weights.iter().filter(|&&w| w != 1.0).count();
        if !t.is_empty() {
            state.n_curl = t.len();
            case.model.terms.curl = Some(Box::new(t));
        }
    }

    // ── propeller ──
    if flags.propeller_term {
        let js = family(jnc::find_junctions(
            &p0,
            &case.segments,
            jnc::COAXIAL_K_THETA,
            None,
            Some(&case.strands),
        ));
        let mut t = prp::PropellerTerm::new(
            &p0,
            &case.segments,
            &js,
            prp::K_PROPELLER,
            prp::MIN_STACK_BP,
            flags.propeller_scale,
            prp::PROPELLER_FD_H,
        );
        t.live_shaft = flags.propeller_live_shaft;
        if flags.xo_final {
            // The final crossover stage rests every propeller record off the drawing.
            let off = flags.xo_propeller_offset_deg.to_radians();
            for r in &mut t.recs {
                r.rest += off;
            }
        }
        t.weights = crate::model::clasp::weights(
            &t.recs.iter().map(|r| Some((r.body_a, r.body_b))).collect::<Vec<_>>(),
            &clasp_stems,
            flags.clasp_scale,
        );
        state.n_clasp_softened += t.weights.iter().filter(|&&w| w != 1.0).count();
        if !t.is_empty() {
            state.n_propeller = t.len();
            case.model.terms.propeller = Some(Box::new(t));
        }
    }

    // ── twist ──
    if flags.twist_term {
        // Steps touching an UNFORMED kissing loop are excluded: welding such a step
        // at built geometry is the defect that kept a hinged clasp from closing.
        let excl = unformed_kl_pairs(case, &p0);
        // Each observable carries its own calibration: the midpoint chord is
        // gain-corrected, the one-turn chord reads true twist at unit gain.
        let k = match flags.twist_axis {
            twm::TwistAxis::Midpoint => twm::K_TWIST,
            twm::TwistAxis::OneTurn => twm::K_TWIST_ONE_TURN,
        };
        // Two segments joined by a design-coaxial seam are one helix to the twist term:
        // the seam step and the one-turn chords across it are restrained like any other.
        // The band's wall carries `twist_scale` with the harmonic, so the ratio the wall
        // stiffness is derived from survives a rescale of the term.
        let band = flags.twist_band.then(|| twm::TwistBand {
            k_wall: twm::K_TWIST_WALL * flags.twist_scale,
            ..twm::TwistBand::deposits()
        });
        let build = |pos: &Positions, segs: &[Vec<(usize, usize)>], excl: &[(usize, usize)]| {
            twm::TwistTerm::with_axis(
                pos,
                segs,
                k * flags.twist_scale,
                excl,
                twm::MIN_STACK_BP,
                1.0,
                flags.twist_under_penalty,
                flags.twist_axis,
                band,
            )
        };
        let (t, band_built) = if let Some(js) = &joint {
            // A run across a joint between copies rests on its seated frame.
            let excl = js.without_joint_pairs(excl);
            let (plain, framed) = js.runs(&p0, true);
            let mut t = build(&p0, &plain, &excl);
            let mut built = t.outside_band(&p0);
            for (r, f) in &framed {
                let u = build(f, std::slice::from_ref(r), &excl);
                let b = u.outside_band(f);
                built = (built.0 + b.0, built.1 + b.1);
                t.append(u);
            }
            (t, built)
        } else {
            let twist_segments = if seams.is_empty() {
                case.segments.clone()
            } else {
                stk::merge_seam_segments(&case.segments, &seams)
            };
            let t = build(&p0, &twist_segments, &excl);
            let built = t.outside_band(&p0);
            (t, built)
        };
        // PROBE (scratch tree only): twist rests read on each motif's own geometry
        // (`model::motif_rest`); a held step rests on the template, or leaves the term under
        // PROBE_HELD_TWIST=drop.
        let mut t = t;
        {
            use crate::model::motif_rest::{Class, Plan, RestReport};
            let stage = crate::model::motif_rest::stage();
            if let Ok(path) = std::env::var("PROBE_TWIST_DUMP_DRAWN") {
                // PROBE: the drawn twist rests before the rule, with each step's class (0 held,
                // 1 seated, 2 run interior, by Plan::classify; '-' = everything else).
                let plan = (!case.motif_footprint.is_empty()).then(|| {
                    Plan::new(&case.motif_footprint, &case.cage.governed, &case.pairs)
                        .with_layout(case.assembly.as_ref().map(|a| &a.layout))
                });
                let mut s = String::new();
                for i in 0..t.steps.len() {
                    let (a1, b1, a2, b2) = t.steps[i];
                    let c = plan.as_ref().and_then(|p| p.classify(&[a1, b1, a2, b2]));
                    let c = c.map_or("-".to_string(), |(c, f)| format!("{}:{f}", c as u8));
                    s.push_str(&format!("{a1}\t{b1}\t{a2}\t{b2}\t{:.12}\t{c}\n", t.phi0[i]));
                }
                let _ = std::fs::write(path, s);
            }
            if stage > 0 && !case.motif_footprint.is_empty() && !t.is_empty() {
                let plan = Plan::new(&case.motif_footprint, &case.cage.governed, &case.pairs)
                    .with_layout(case.assembly.as_ref().map(|a| &a.layout));
                // S3c, on the same drawing the stretch and bend pass read ([`Plan::with_conserved_twist`]).
                let plan = if stage >= 3 && crate::model::motif_rest::s3c_on() {
                    plan.with_conserved_twist(&case.pos_built)
                } else {
                    plan
                };
                let drop = crate::model::motif_rest::held_twist_drop();
                let mut rep =
                    RestReport { stage, n_footprints: plan.geoms.len(), ..RestReport::default() };
                let mut rows: std::collections::BTreeMap<usize, Positions> =
                    std::collections::BTreeMap::new();
                let chord_segs: Vec<Vec<(usize, usize)>> = if seams.is_empty() {
                    case.segments.clone()
                } else {
                    stk::merge_seam_segments(&case.segments, &seams)
                };
                let mut keep = vec![true; t.steps.len()];
                for i in 0..t.steps.len() {
                    let (a1, b1, a2, b2) = t.steps[i];
                    let Some((c, f)) = plan.classify(&[a1, b1, a2, b2]) else { continue };
                    if !Plan::in_stage(c, stage) {
                        continue;
                    }
                    if c == Class::Held && drop {
                        keep[i] = false;
                        rep.twist_dropped += 1;
                        continue;
                    }
                    if t.chords.is_empty() {
                        let x = rows.entry(f).or_insert_with(|| plan.rows_on(f, &p0));
                        t.phi0[i] = twm::phi_and_grad(x, t.steps[i]).phi;
                    } else {
                        let ((la, lb), (ha, hb)) = t.chords[i];
                        let missing: Vec<(usize, usize)> = [(la, lb), (ha, hb)]
                            .into_iter()
                            .filter(|&(u, v)| plan.pos(f, u).is_none() || plan.pos(f, v).is_none())
                            .collect();
                        if !missing.is_empty() {
                            let seg = chord_segs.iter().find(|s| {
                                s.iter().any(|&p| {
                                    (p.0.min(p.1), p.0.max(p.1)) == (a1.min(b1), a1.max(b1))
                                })
                            });
                            let virt: Option<Vec<[(usize, crate::geom::Vec3); 2]>> =
                                seg.and_then(|s| {
                                    missing.iter().map(|&m| plan.virtual_pair(f, s, m)).collect()
                                });
                            if let Some(v) = virt {
                                let base = rows.entry(f).or_insert_with(|| plan.rows_on(f, &p0));
                                let mut rr: Vec<crate::geom::Vec3> = base.rows().collect();
                                for pr in &v {
                                    for &(n, x) in pr {
                                        rr[n] = x;
                                    }
                                }
                                let x = Positions::from_rows(&rr);
                                t.phi0[i] = twm::phi_and_grad_one_turn(
                                    &x,
                                    (t.steps[i], (la, lb), (ha, hb)),
                                )
                                .phi;
                                *rep.twist_rested.entry(c).or_default() += 1;
                                rep.twist_chord_virtual += 1;
                                continue;
                            }
                        }
                        if [la, lb, ha, hb].iter().any(|&n| plan.pos(f, n).is_none()) {
                            rep.twist_chord_off_geom += 1;
                            if rep.twist_chord_off_geom <= 6 && std::env::var("PROBE_DEBUG").is_ok()
                            {
                                eprintln!(
                                    "PROBE chord off: fp {} class {:?} step {:?} chord lo ({},{}) hi ({},{}) missing {:?}",
                                    plan.geoms[f].key, c, t.steps[i], la, lb, ha, hb,
                                    [la, lb, ha, hb].iter().filter(|&&n| plan.pos(f, n).is_none()).collect::<Vec<_>>()
                                );
                            }
                            continue;
                        }
                        let x = rows.entry(f).or_insert_with(|| plan.rows_on(f, &p0));
                        t.phi0[i] =
                            twm::phi_and_grad_one_turn(x, (t.steps[i], (la, lb), (ha, hb))).phi;
                    }
                    *rep.twist_rested.entry(c).or_default() += 1;
                }
                if keep.iter().any(|k| !k) {
                    let idx: Vec<usize> = (0..keep.len()).filter(|&i| keep[i]).collect();
                    if !t.chords.is_empty() {
                        t.chords = idx.iter().map(|&i| t.chords[i]).collect();
                    }
                    if !t.k_scale.is_empty() {
                        t.k_scale = idx.iter().map(|&i| t.k_scale[i]).collect();
                    }
                    t.phi0 = idx.iter().map(|&i| t.phi0[i]).collect();
                    t.steps = idx.iter().map(|&i| t.steps[i]).collect();
                }
                if std::env::var("PROBE_HASH").is_ok() {
                    let mut w: Vec<u64> = Vec::new();
                    for i in 0..t.steps.len() {
                        let (a1, b1, a2, b2) = t.steps[i];
                        w.extend([a1 as u64, b1 as u64, a2 as u64, b2 as u64, t.phi0[i].to_bits()]);
                    }
                    let mut cl: Vec<u64> = Vec::new();
                    for &(a1, b1, a2, b2) in &t.steps {
                        if let Some((c, f)) = plan.classify(&[a1, b1, a2, b2]) {
                            cl.extend([a1 as u64, c as u64, f as u64]);
                        }
                    }
                    eprintln!(
                        "PROBE HASH twist {} steps phi0 {:016x} class+footprint {:016x}",
                        t.steps.len(),
                        crate::model::motif_rest::probe_hash(w),
                        crate::model::motif_rest::probe_hash(cl)
                    );
                }
                if let Ok(path) = std::env::var("PROBE_TWIST_DUMP") {
                    let mut s = String::new();
                    for i in 0..t.steps.len() {
                        let (a1, b1, a2, b2) = t.steps[i];
                        let ch = t.chords.get(i).map(|c| format!("{:?}", c)).unwrap_or_default();
                        s.push_str(&format!("{a1}\t{b1}\t{a2}\t{b2}\t{:.12}\t{ch}\n", t.phi0[i]));
                    }
                    let _ = std::fs::write(path, s);
                }
                eprintln!("{}", rep.line());
            }
        }
        if !t.is_empty() {
            state.n_twist = t.len();
            state.twist_band = t.band;
            state.twist_band_built = band_built;
            case.model.terms.twist = Some(t);
        }
    }

    // ── curvature ──
    if flags.curvature_wall {
        // A window over an unformed loop measures a splayed pair, not a duplex.
        let excl = unformed_kl_pairs(case, &p0);
        let excl = match &joint {
            Some(js) => js.without_joint_pairs(excl),
            None => excl,
        };
        let (groups, n_cut) =
            curvature_family_groups(case, flags, &seams, joint.as_ref(), &p0, &excl);
        state.n_register_cuts = n_cut;
        let mut t: Option<cvm::CurvatureTerm> = None;
        let (mut built, mut stacks_bp) = ((0, 0), Vec::new());
        for (segs, frame) in &groups {
            let pos = frame.as_ref().unwrap_or(&p0);
            let u = cvm::CurvatureTerm::new(
                p0.len(),
                segs,
                &excl,
                cvm::MIN_CURV_BP,
                1.0,
                pos,
                flags.curvature_scale,
            );
            let e = u.exceedances(pos);
            built = (built.0 + e.0, built.1 + e.1);
            stacks_bp.extend(segs.iter().map(Vec::len));
            match &mut t {
                Some(t) => t.append(u),
                None => t = Some(u),
            }
        }
        state.curvature_stacks_bp = {
            stacks_bp.sort_unstable_by(|a, b| b.cmp(a));
            stacks_bp
        };
        if let Some(t) = t.filter(|t| !t.is_empty()) {
            state.n_curvature = t.len();
            state.curvature_built = built;
            state.curvature_exempt = t.exempt.clone();
            case.model.terms.curvature = Some(t);
        }
    }

    // ── axis bend ──
    if flags.axis_bend {
        let excl = unformed_kl_pairs(case, &p0);
        let excl = match &joint {
            Some(js) => js.without_joint_pairs(excl),
            None => excl,
        };
        let (groups, n_cut) =
            curvature_family_groups(case, flags, &seams, joint.as_ref(), &p0, &excl);
        state.n_register_cuts = n_cut;
        let mut t: Option<abm::AxisBendTerm> = None;
        let mut cond: Option<(usize, usize, f64, f64)> = None;
        for (segs, frame) in &groups {
            let pos = frame.as_ref().unwrap_or(&p0);
            let u = abm::AxisBendTerm::new(p0.len(), segs, &excl, 1.0, pos);
            let c = u.conditioning(pos);
            cond = Some(match cond {
                None => c,
                Some(a) => (a.0 + c.0, a.1 + c.1, a.2.min(c.2), a.3.min(c.3)),
            });
            match &mut t {
                Some(t) => t.append(u),
                None => t = Some(u),
            }
        }
        let Some(mut t) = t else { unreachable!("there is always one group") };
        if flags.axis_bend_onset_deg > 0.0 {
            let ks = flags.axis_bend_onset_deg.to_radians();
            t.onset_inv2 = 1.0 / (ks * ks);
        }
        if !t.is_empty() {
            state.n_axis_bend = t.len();
            state.axis_bend_max_rest_deg = t.max_rest_deg();
            state.axis_bend_dropped = t.dropped.clone();
            state.axis_bend_cond_built = cond.unwrap_or_else(|| t.conditioning(&p0));
            case.model.terms.axis_bend = Some(t);
        }
    }

    // ── crossover bend (`solve::xobend`): the final crossover stage only ──
    if flags.xo_final {
        let runs = stk::merge_seam_segments(&case.segments, &seams);
        let bonded: std::collections::HashSet<(usize, usize)> = case
            .edges
            .iter()
            .zip(&case.edge_class)
            .filter(|(_, c)| {
                matches!(c, crate::io::EdgeClass::Backbone | crate::io::EdgeClass::Crossov)
            })
            .map(|(&(u, v), _)| (u.min(v), u.max(v)))
            .collect();
        let mut recs = crate::solve::xobend::records(&runs, &bonded, case.pos_built.len());
        if !natural.is_empty() {
            let before = recs.len();
            recs.retain(|r| !natural.same_loop(r.pairs[crate::solve::xobend::LEV], r.partner));
            state.n_xo_bend_natural = before - recs.len();
        }
        state.n_xo_bend = recs.len();
        if !recs.is_empty() {
            case.model.terms.xo_bend = Some(crate::solve::xobend::XoBendTerm::new(
                recs,
                crate::solve::xobend::XO_BEND_REST_DEG,
                flags.xo_bend_k,
            ));
        }
    }

    // The one steric rule (P8d): every pair the report's clash finder counts repels below the
    // onset (`steric::CONTACT_D0_NM`), at `k_rep`; zero at and beyond it. Replaces nick_contact.
    // PROBE (scratch tree): `PROBE_CONTACT=0` detaches it.
    if std::env::var("PROBE_CONTACT").map_or(true, |v| v != "0") {
        case.model.terms.contact = Some(Box::new(crate::solve::steric::StericTerm::new(
            case.pos_built.len(),
            &case.pairs,
            crate::solve::steric::CONTACT_D0_NM,
            flags.k_rep,
        )));
    }

    // Rest angle comes from the design's own already-formed loops; skipped when none exist.
    if flags.kl_coaxial && flags.kl_coax_axis {
        // The stem axes, not the centroids: needs no formed loop, since its rest is the
        // deposits' and not the design's.
        let specs = kl_coax_specs(case);
        // Read on each copy's own geometry (the drawn tile, placed rigidly), never across copies:
        // where a start places the copies must not decide which loops the term restrains.
        let bp = kl_coax_bulge_pairs(case, &p0);
        let (recs, _) = cx::kl_coaxial_records(
            &p0,
            &case.pairs,
            &specs,
            &bp,
            &case.strands,
            flags.kl_coaxial_n_stem,
            crate::units::KL_TARGET_NM,
            0.5,
        );
        let t = cx::KlAxisTerm::from_records(
            &p0,
            &case.pairs,
            &recs,
            flags.kl_coaxial_n_stem,
            cx::KL_COAX_K,
            Some(cx::KL_COAX_CAP_KCAL),
            flags.kl_coaxial_scale,
        );
        state.n_kl_coax = t.len();
        case.model.terms.kl_coax =
            (!t.is_empty()).then(|| Box::new(t) as Box<dyn crate::solve::Term>);
    } else if flags.kl_coaxial {
        let specs = kl_coax_specs(case);
        let bp = kl_coax_bulge_pairs(case, &p0);
        let (t, info) = cx::kl_coaxial_term(
            &p0,
            &case.pairs,
            &specs,
            &bp,
            &case.strands,
            cx::KL_COAX_K,
            // Always capped: the KL coaxial instance shares the code path but not the
            // flag, so `crossover_uncapped` cannot reach it.
            Some(cx::KL_COAX_CAP_KCAL),
            flags.kl_coaxial_scale,
            flags.kl_coaxial_n_stem,
            crate::units::KL_TARGET_NM,
        );
        state.n_kl_coax = info.n_recs;
        case.model.terms.kl_coax = t.map(|x| Box::new(x) as Box<dyn crate::solve::Term>);
    }

    // Not zero at built geometry by design: it carries the lattice's stored tension.
    if flags.crossover_natural {
        let js = family(jnc::find_junctions(
            &p0,
            &case.segments,
            jnc::COAXIAL_K_THETA,
            None,
            Some(&case.strands),
        ));
        let band = if flags.crossover_band {
            Some((cx::NATURAL_BEND_LO_DEG, cx::NATURAL_BEND_HI_DEG))
        } else {
            None
        };
        let k_theta = if flags.crossover_band {
            cx::CROSSOVER_K_BAND
        } else {
            jnc::CROSSOVER_K_THETA_FROM_STACKING
        };
        let mut t = cx::CrossoverAngle::new(
            &p0,
            &case.segments,
            crate::units::NATURAL_CROSSOVER_ANGLE_DEG,
            band,
            k_theta,
            if flags.crossover_uncapped { None } else { Some(cx::CROSSOVER_CAP_KCAL) },
            cx::N_REF_BP,
            cx::MIN_STACK_BP,
            &js,
            cx::MAX_BUILT_BEND_DEG,
            flags.crossover_scale,
        );
        t.weights = crate::model::clasp::weights(
            &t.recs.iter().map(|r| r.bodies).collect::<Vec<_>>(),
            &clasp_stems,
            flags.clasp_scale,
        );
        state.n_clasp_softened += t.weights.iter().filter(|&&w| w != 1.0).count();
        state.n_crossover = t.len();
        case.model.terms.crossover = Some(Box::new(t));
    }

    state.natural = natural;

    // ── volumetric helix exclusion ──
    if flags.capsules {
        let radius = flags.capsule_radius_nm.unwrap_or(cap::HELIX_RADIUS_NM);
        let (t, n_envelope, n_unfloored) = capsule_term(case, flags, &p0, radius);
        state.n_motif_envelope = n_envelope;
        state.n_capsule_unfloored = n_unfloored;
        state.n_capsule_seated = t.n_seated_between_copies;
        state.n_capsule_join_own = t.n_join_contacts;
        state.n_capsule_pairs = t.data.pairs.len();
        state.n_capsule_chain_pairs = t.n_chain_pairs;
        state.motif_capsule_caps = t.motif_caps.clone();
        state.n_motif_capsule_nt = t.n_motif_nt;
        state.n_motif_capsule_pairs = t.n_motif_pairs;
        case.model.terms.capsule = Some(Box::new(t));
    }

    // Released loops (the break test's open state), over every restraint the blocks above
    // appended and before a ring's images are taken of them.
    if !case.released_loops.is_empty() && !state.released_masked {
        let (done, refused) = crate::model::kl_release::mask(case);
        state.released = done;
        state.release_refused = refused;
        state.released_masked = true;
    }

    // Last, over every restraint the blocks above appended.
    if flags.assembly_symmetric && state.ring_closed.is_none() {
        if let Some(a) = case.assembly.as_ref().filter(|a| ring_refusal(a).is_none()) {
            let copy_nt = a.layout.uniform_len().expect("ring_refusal takes copies of one length");
            state.ring_closed = Some(ring_close_restraints(&mut case.model, a.copies, copy_nt)?);
        }
    }

    Ok(())
}

/// Every stretch edge and bending triple of `model` given its image one copy on, as many times
/// as the copy that carries it most, for a ring of `copies` copies of `copy_nt`; the number
/// of edges and triples added. A restraint chosen on the built geometry by a threshold or a
/// tie (a seam, a brace, a junction strut) falls either way by rounding from copy to copy on
/// an ideal drawing, and the copies are then not modeled alike. Added edges are unwalled and
/// uncapped, as appended braces are; added triples rest on the built geometry.
///
/// # Errors
/// As [`crate::solve::ElasticModel::append_bend_triples`].
fn ring_close_restraints(
    model: &mut crate::solve::ElasticModel,
    copies: usize,
    copy_nt: usize,
) -> Result<(usize, usize)> {
    use std::collections::BTreeMap;
    let n = copies * copy_nt;
    let turn = |i: usize, s: usize| (i + s * copy_nt) % n;
    // Matched across copies by stiffness alone: the closure supplies missing restraints and
    // leaves the rests of present ones as built. Equal to within rounding.
    let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0);
    // Per class (its smallest image), each image's restraints: (rest, stiffness) for an edge,
    // the stiffness for a triple.
    type Classes<K, V> = BTreeMap<K, BTreeMap<K, Vec<V>>>;
    let mut by_class: Classes<(usize, usize), (f64, f64)> = BTreeMap::new();
    for (e, &(i, j)) in model.stretch.edges.iter().enumerate() {
        let img = |s: usize| {
            let (a, b) = (turn(i, s), turn(j, s));
            (a.min(b), a.max(b))
        };
        let class = (0..copies).map(img).min().unwrap_or((i.min(j), i.max(j)));
        let entry = by_class.entry(class).or_default();
        for s in 0..copies {
            entry.entry(img(s)).or_default();
        }
        entry
            .entry((i.min(j), i.max(j)))
            .or_default()
            .push((model.stretch.rest_len[e], model.stretch.k_edge[e]));
    }
    let (mut add_e, mut add_r, mut add_k) = (Vec::new(), Vec::new(), Vec::new());
    for images in by_class.values() {
        let Some(most) = images.values().max_by_key(|v| v.len()) else { continue };
        for (&pair, have) in images {
            let mut used = vec![false; have.len()];
            for &(r, k) in most {
                if let Some(u) = (0..have.len()).find(|&u| !used[u] && same(have[u].1, k)) {
                    used[u] = true;
                } else {
                    add_e.push(pair);
                    add_r.push(r);
                    add_k.push(k);
                }
            }
        }
    }
    let n_edges = add_e.len();
    append_struts(model, &add_e, &add_r, &add_k);

    let mut t_class: Classes<(usize, usize, usize), f64> = BTreeMap::new();
    for (t, &(a, b, c)) in model.bend.triples.iter().enumerate() {
        // A triple and its reverse measure the same angle.
        let img = |s: usize| {
            let x = (turn(a, s), turn(b, s), turn(c, s));
            if x.0 <= x.2 {
                x
            } else {
                (x.2, x.1, x.0)
            }
        };
        let class = (0..copies).map(img).min().unwrap_or((a, b, c));
        let entry = t_class.entry(class).or_default();
        for s in 0..copies {
            entry.entry(img(s)).or_default();
        }
        entry.entry(img(0)).or_default().push(model.bend.k_bend[t]);
    }
    let (mut add_t, mut add_tk) = (Vec::new(), Vec::new());
    for images in t_class.values() {
        let Some(most) = images.values().max_by_key(|v| v.len()) else { continue };
        for (&tri, have) in images {
            let mut used = vec![false; have.len()];
            for &k in most {
                if let Some(u) = (0..have.len()).find(|&u| !used[u] && same(have[u], k)) {
                    used[u] = true;
                } else {
                    add_t.push(tri);
                    add_tk.push(k);
                }
            }
        }
    }
    let n_triples = add_t.len();
    model.append_bend_triples(&add_t, &add_tk)?;
    Ok((n_edges, n_triples))
}

/// The closing loops between copies of an assembly as joints, and the merged joint each
/// belongs to ([`stk::merge_continuous_joints`]: a duplex written as adjacent joins is one), as
/// `key -> (merged joint index, its member count)`.
fn continuous_join_groups(
    case: &RelaxationCase,
    closing: &[crate::io::KissingLoop],
) -> std::collections::HashMap<String, (usize, usize)> {
    let Some(plan) = case.assembly.as_ref().filter(|a| a.copies > 1) else {
        return std::collections::HashMap::new();
    };
    let joints: Vec<stk::DuplexJoint> = closing
        .iter()
        .filter(|k| {
            k.pairs.first().is_some_and(|p| plan.layout.copy_of(p.0) != plan.layout.copy_of(p.1))
        })
        .map(|k| stk::DuplexJoint {
            key: k.key.clone(),
            fwd: k.pairs.iter().map(|p| p.0).collect(),
            rev: k.pairs.iter().map(|p| p.1).collect(),
        })
        .collect();
    let mut out = std::collections::HashMap::new();
    for (g, j) in stk::merge_continuous_joints(joints).into_iter().enumerate() {
        let n = j.key.split('+').count();
        for m in j.key.split('+') {
            out.insert(m.to_string(), (g, n));
        }
    }
    out
}

/// Each closing loop's pairs, in loop order, as the capsule term's pseudo-segments take them:
/// joins between copies that continue one helix merged into one run of pairs at their first
/// member's place, as the joint stack merges them; every other loop as it is.
fn capsule_loop_pairs(
    case: &RelaxationCase,
    closing: &[crate::io::KissingLoop],
) -> Vec<Vec<(usize, usize)>> {
    let groups = continuous_join_groups(case, closing);
    let mut runs: std::collections::HashMap<usize, Vec<(usize, usize)>> =
        std::collections::HashMap::new();
    for k in closing {
        if let Some(&(g, _)) = groups.get(&k.key).filter(|&&(_, n)| n > 1) {
            runs.entry(g).or_default().extend_from_slice(&k.pairs);
        }
    }
    // A loop's pseudo-segment is ordered as a stem is, by its lower-index strand 5'->3', so
    // the half a join declares first does not move the capsule nodes sampled along it.
    // Ordered by the strand that comes first within its own copy (copy-relative index, then the
    // global index), so every join of a ring, the closing one included, is cut alike.
    let layout = case.assembly.as_ref().map(|a| &a.layout).filter(|l| !l.is_empty());
    let global_tie = std::env::var("PROBE_GLOBAL_TIE").is_ok();
    let local = |i: usize| -> usize {
        match layout {
            Some(l) if !global_tie => i - l.start(l.copy_of(i)),
            _ => i,
        }
    };
    let orient = |v: Vec<(usize, usize)>| -> Vec<(usize, usize)> {
        // `v` runs along the helix with its first members on one strand; take the strand whose
        // nucleotides come first as the one read 5'->3'.
        let kx = v.iter().map(|&(x, _)| (local(x), x)).min();
        let ky = v.iter().map(|&(_, y)| (local(y), y)).min();
        if ky < kx {
            let mut w: Vec<(usize, usize)> = v.iter().map(|&(x, y)| (y, x)).collect();
            w.sort_unstable();
            w
        } else {
            let mut w = v;
            w.sort_unstable();
            w
        }
    };
    let canon = |p: &[(usize, usize)]| -> Vec<(usize, usize)> { orient(p.to_vec()) };
    let mut out = Vec::new();
    for k in closing {
        match groups.get(&k.key).filter(|&&(_, n)| n > 1) {
            None => out.push(if std::env::var("PROBE_OLD_KL_CAPS").is_ok() {
                k.pairs.clone()
            } else {
                canon(&k.pairs)
            }),
            Some(&(g, _)) => {
                // The merged run, ordered along its helix, at the first member's place.
                if let Some(mut pairs) = runs.remove(&g) {
                    let norm: Vec<(usize, usize)> =
                        pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
                    let seg = crate::solve::rigid::helix_segments(&norm, 1);
                    pairs = if seg.len() == 1 && seg[0].len() == pairs.len() {
                        orient(seg[0].clone())
                    } else {
                        canon(&pairs)
                    };
                    out.push(pairs);
                }
            }
        }
    }
    out
}

/// The inter-copy joins as the capsule term's floors between copies read them (halves, nick
/// partners, seat), with the joins that continue one helix read as one: the union of their
/// halves and nick partners, at the first member's seat. Every other join as declared.
fn capsule_join_halves(
    case: &RelaxationCase,
    plan: &crate::model::assembly::AssemblyPlan,
) -> Vec<(crate::model::assembly::JoinHalves, cap::JoinSeat)> {
    let groups = continuous_join_groups(case, &case.closing_loops());
    let mut out: Vec<(crate::model::assembly::JoinHalves, cap::JoinSeat)> = Vec::new();
    let mut first_at: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for (j, h0) in plan.joins.iter().zip(&plan.join_halves).filter(|(j, _)| j.inter_copy) {
        // The join's own motif footprint joins its sides: every contact its motif holds.
        let h = &match case.motif_footprint.get(&j.key) {
            Some(fp) => h0.clone().with_motif(fp, |i| plan.layout.copy_of(i)),
            None => h0.clone(),
        };
        let group = groups.get(&j.key).filter(|&&(_, n)| n > 1).map(|&(g, _)| g);
        let Some(i) = group.and_then(|g| first_at.get(&g).copied()) else {
            if let Some(g) = group {
                first_at.insert(g, out.len());
            }
            out.push((h.clone(), (j.a.copy, j.b.copy, j.seat_nm)));
            continue;
        };
        // A later member: its halves join the first member's, oriented by copy.
        let (first, (ca, _, _)) = &mut out[i];
        let same = j.a.copy == *ca;
        let (f, r) = if same { (h.fwd, h.rev) } else { (h.rev, h.fwd) };
        let (fnick, rnick) =
            if same { (&h.fwd_nick, &h.rev_nick) } else { (&h.rev_nick, &h.fwd_nick) };
        first.fwd = (first.fwd.0.min(f.0), first.fwd.1.max(f.1));
        first.rev = (first.rev.0.min(r.0), first.rev.1.max(r.1));
        let (fw, rv) = (first.fwd, first.rev);
        let outside = |v: &mut Vec<usize>, extra: &[usize]| {
            v.extend_from_slice(extra);
            v.retain(|&x| !(fw.0..=fw.1).contains(&x) && !(rv.0..=rv.1).contains(&x));
            v.sort_unstable();
            v.dedup();
        };
        outside(&mut first.fwd_nick, fnick);
        outside(&mut first.rev_nick, rnick);
        // Its footprint joins the first member's sides; the seat's geometry stays the first
        // member's motif, each loop's sites being in its own motif's frame.
        let (fm, rm) =
            if same { (&h.fwd_motif, &h.rev_motif) } else { (&h.rev_motif, &h.fwd_motif) };
        for (v, extra) in [(&mut first.fwd_motif, fm), (&mut first.rev_motif, rm)] {
            v.extend_from_slice(extra);
            v.sort_unstable();
            v.dedup();
        }
    }
    out
}

/// [`capsule_segments`]: the capsule segments (pairs), and the coaxial chains over them
/// (segment indices).
pub type CapsuleSegments = (Vec<Vec<(usize, usize)>>, Vec<Vec<usize>>);

/// The capsule term's segments and coaxial chains: the helix segments plus one
/// pseudo-segment per loop that closes (so a clasp travelling to close carries exclusion
/// volume), grouped into chains linked through those loops. A loop left open adds neither:
/// its pairs are no helix, and its two stems repel like any others. Joins between copies that
/// continue one helix take one pseudo-segment (`capsule_loop_pairs`), so a duplex written as
/// two half-site joins is covered as when it is written as one.
#[must_use]
pub fn capsule_segments(case: &RelaxationCase, p0: &Positions, min_bp: usize) -> CapsuleSegments {
    let closing = case.closing_loops();
    let kl_pairs = capsule_loop_pairs(case, &closing);
    let pseudo = cap::segments_with_closable_loops(&case.segments, &kl_pairs, min_bp);
    // An assembly's chains are read inside each copy, so no placement of the copies changes
    // them; between copies the contact term reads the declared joins.
    let (chains, _unstacked) = match case.assembly.as_ref().filter(|a| a.copies > 1) {
        Some(a) => {
            cst::coax_chains_in_units(p0, &case.segments, &closing, &|i| a.layout.copy_of(i))
        }
        None => cst::coax_chains(p0, &case.segments, &closing, true, true),
    };
    (pseudo, chains)
}

/// The volumetric helix exclusion term at helix capsule radius `radius` nm, with the count of
/// motif envelopes it carries and of floors it removed between copies of an assembly.
fn capsule_term(
    case: &RelaxationCase,
    flags: &Flags,
    p0: &Positions,
    radius: f64,
) -> (cap::CapsuleContact, usize, usize) {
    let (pseudo, chains) = capsule_segments(case, p0, flags.min_bp);
    // Each caged motif's own envelope, sized by its own declared geometry. A motif
    // that declares no usable spacing yields no envelope rather than a guessed one.
    let motifs: Vec<cap::MotifEnvelope> = if flags.motif_capsule {
        case.motif_lock
            .locked
            .iter()
            .filter_map(|m| {
                cap::motif_radius_nm(&m.sites, &m.declared_nm)
                    .map(|r| cap::MotifEnvelope { sites: m.sites.clone(), radius_nm: r })
            })
            .collect()
    } else {
        Vec::new()
    };
    // `k_rep` reaches the capsule term as its cylinder stiffness — the
    // only route by which the default touches the solved energy.
    let build = |groups, reach| {
        cap::CapsuleContact::with_motifs(
            p0,
            &pseudo,
            flags.min_bp,
            radius,
            flags.k_rep,
            cap::BP_PER_CAPSULE,
            true,
            cap::FLOOR_MARGIN_NM,
            true,
            cap::SINGLE_STRAND_RADIUS_NM,
            groups,
            reach,
            &motifs,
            case.strands.starts(),
        )
    };
    // Groups are keyed to the capsule list, so build once ungrouped first to get it.
    let ungrouped = build(None, None);
    let groups = cap::capsule_groups(&ungrouped.data, &pseudo, &chains);
    // Along its own chain a capsule is exempt only near itself, so no chain folds through itself.
    let reach = flags.capsule_chain_local.then(|| {
        let n = p0.len();
        let linked = |i: usize| i + 1 < n && case.strands.same_strand(i, i + 1);
        cap::chain_reach(&ungrouped.data, &pseudo, &linked, cap::CHAIN_OVERLAP_STEPS)
    });
    let mut t = build(Some(groups), reach);
    // Copies have no drawn separation to floor at, only a placement: a pair between copies is
    // read at a declared join's seat where the join defines it, else takes its full contact
    // distance.
    let n_unfloored = case.assembly.as_ref().filter(|p| p.copies > 1).map_or(0, |plan| {
        let joins = capsule_join_halves(case, plan);
        t.between_copies(&plan.layout, p0, &joins, cap::FLOOR_MARGIN_NM)
    });
    (t, motifs.len(), n_unfloored)
}

/// Seams whose two segments are also joined by a coaxial junction (which carries one
/// `COAXIAL_K_SEP` strut between their nearest nucleotides).
fn seams_with_junction_strut(seams: &[stk::CoaxialSeam], js: &[jnc::Junction]) -> usize {
    seams
        .iter()
        .filter(|s| {
            js.iter().any(|j| {
                j.kind == jnc::JunctionKind::Coaxial
                    && ((j.body_a, j.body_b) == (s.lo, s.hi)
                        || (j.body_a, j.body_b) == (s.hi, s.lo))
            })
        })
        .count()
}

/// The covalent wall band every backbone-class edge gets: the deposit step envelope
/// ([`crate::units::COVALENT_STEP_LOWER_NM`], [`crate::units::COVALENT_STEP_UPPER_NM`])
/// expressed as deviations from the edge's own rest, at [`crate::units::K_COVALENT_WALL`].
#[must_use]
pub fn covalent_wall_band() -> crate::solve::WallBand {
    crate::solve::WallBand {
        lo: crate::units::COVALENT_STEP_LOWER_NM - crate::units::COVALENT_STEP_MEDIAN_NM,
        hi: crate::units::COVALENT_STEP_UPPER_NM - crate::units::COVALENT_STEP_MEDIAN_NM,
        k: crate::units::K_COVALENT_WALL,
    }
}

/// Record built-rest brace edges a family did not append because an endpoint is a
/// motif-governed site. A family that dropped nothing leaves no entry.
fn note_dropped(cage: &mut bld::CageCoverage, family: &'static str, n: usize) {
    if n > 0 {
        *cage.legacy_dropped.entry(family).or_insert(0) += n;
    }
}

/// Relative-only comparison: `|a - b| <= rtol * |b|`.
fn close_rel(a: f64, b: f64, rtol: f64) -> bool {
    (a - b).abs() <= rtol * b.abs()
}

/// Append plain stretch edges to a model, keeping `max_dev` the same length. New edges are
/// uncapped, so a brace is purely harmonic and cannot yield.
fn append_struts(
    model: &mut crate::solve::ElasticModel,
    edges: &[(usize, usize)],
    rest: &[f64],
    k: &[f64],
) {
    if edges.is_empty() {
        return;
    }
    model.stretch.edges.extend_from_slice(edges);
    model.stretch.rest_len.extend_from_slice(rest);
    model.stretch.k_edge.extend_from_slice(k);
    if let crate::solve::elastic::MaxDev::PerEdge(caps) = &mut model.max_dev {
        caps.extend(std::iter::repeat_n(None, edges.len()));
    }
}

/// One trial's record, as the batch reads it.
///
/// All four metric fields must be present; omitting any is an error.
#[derive(Debug, Clone)]
pub struct Trial {
    /// Always 0 on the plain route: one deterministic start.
    pub trial: usize,
    pub energy: f64,
    pub n_iter: usize,
    /// Infinity norm of the final gradient.
    pub grad_norm: f64,
    /// The minimizer's own success flag.
    pub ok: bool,
    /// The three-outcome label.
    pub termination: crate::model::Termination,
    /// `"plain"`.
    pub route: &'static str,
    /// The truss scale actually applied.
    pub k_stack_applied: f64,
    /// Contacts under 0.45 nm.
    pub clash45: usize,
    /// Contacts under 0.60 nm.
    pub clash60: usize,
    /// RMS displacement from built **without** superposition, unlike
    /// `report::check`'s Kabsch-aligned `rmsd_nm`.
    pub rmsd_nm: f64,
}

/// The plain route's result: the relaxed positions and the trial record.
#[derive(Debug)]
pub struct FoldResult {
    pub pos: Positions,
    /// Index of the winning trial. Always 0 here.
    pub best: usize,
    /// The trial records. Always one here.
    pub trials: Vec<Trial>,
    /// The full relax record, for callers that want the gradient and message.
    pub relax: RelaxResult,
    /// What the stiffness ramp measured and did; `None` under `kl_cage_ramp = false`.
    pub ramp: Option<cageramp::RampReport>,
    /// What the duplex rest continuation did; `None` when no rest was staged, which is
    /// always so under `duplex_rest_source = "built"`.
    pub duplex_rest: Option<cageramp::RestReport>,
}

/// The only route: one deterministic relax from the built geometry.
///
/// Errors propagate from [`build_solve_model`] and from the relaxation.
pub fn fold_plain(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
    start_from: Option<&Positions>,
) -> Result<FoldResult> {
    match fold_plain_observed(case, flags, state, start_from, &mut crate::solve::lbfgs::NoObserver)?
    {
        FoldOutcome::Completed(f) => Ok(*f),
        FoldOutcome::Cancelled { .. } => {
            unreachable!("NoObserver cannot cancel; see lbfgs::Outcome")
        }
    }
}

/// What [`fold_plain_observed`] returns.
///
/// A cancelled fold carries no [`FoldResult`] - see [`crate::solve::elastic::RelaxOutcome`].
#[derive(Debug)]
pub enum FoldOutcome {
    /// The fold finished.
    Completed(Box<FoldResult>),
    /// The observer stopped it.
    Cancelled {
        /// Iterations completed.
        n_iter: usize,
        /// Objective evaluations.
        n_fev: usize,
    },
}

/// Whether the fold ends at full clasp stiffness: [`fold_plain`]'s last solve, and the model
/// [`score_at`] evaluates.
fn retightens(flags: &Flags, state: &AssemblyState) -> bool {
    flags.clasp_retighten && state.n_clasp_softened > 0
}

/// The energy at given coordinates, without solving: what [`score_at`] returns.
#[derive(Debug, Clone)]
pub struct Scored {
    /// Energy at the coordinates, under the model the fold's last solve minimizes.
    pub energy: f64,
    /// Per-term energies at the coordinates.
    pub terms: Vec<(&'static str, f64)>,
    /// Largest gradient component at the coordinates.
    pub grad_inf: f64,
    /// Energy and largest gradient component at the built geometry, under the same model.
    pub energy_built: f64,
    /// See [`Self::energy_built`].
    pub grad_inf_built: f64,
    /// The softened clasps were restored to full stiffness, as the fold restores them.
    pub retightened: bool,
}

impl Scored {
    /// `grad_inf / grad_inf_built`, the ratio a relax reports for its result.
    #[must_use]
    pub fn grad_ratio(&self) -> f64 {
        self.grad_inf / self.grad_inf_built
    }
}

/// The energy of `at` under the model the final solve of [`fold_plain`] minimizes: the same
/// assembly, and the clasps at full stiffness when the fold retightens them. No coordinate
/// moves. Every model choice (clasps, cages, junction states) is the build's, as in a relax;
/// `at` changes none.
///
/// # Errors
/// [`crate::Error::Inconsistent`] when `at` has a different nucleotide count from the design,
/// and from [`build_solve_model`].
pub fn score_at(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
    at: &Positions,
) -> Result<Scored> {
    if at.len() != case.pos_built.len() {
        return Err(crate::Error::Inconsistent(format!(
            "the coordinates carry {} nucleotide(s) and the design has {}: an assembly's cover \
             every copy, in copy order",
            at.len(),
            case.pos_built.len()
        )));
    }
    build_solve_model(case, flags, state)?;
    let retightened = retightens(flags, state);
    if retightened {
        for t in case.model.terms.attached_mut() {
            t.clear_weights();
        }
    }
    let eg = case.model.energy_gradient_full(at, false, true);
    let eg0 = case.model.energy_gradient_full(&case.pos_built, false, false);
    Ok(Scored {
        energy: eg.energy,
        grad_inf: eg.grad_inf(),
        terms: eg.terms.unwrap_or_default(),
        energy_built: eg0.energy,
        grad_inf_built: eg0.grad_inf(),
        retightened,
    })
}

/// [`fold_plain`] with an observer, for progress reporting and cancellation (the model
/// assembly is not observable). `start_from` replaces only the geometry the relaxation STARTS
/// at, so runs differing only in `start_from` minimize the SAME energy.
///
/// # Errors
/// [`crate::Error::Inconsistent`] when `start_from` has a different nucleotide count
/// from the design, and from [`build_solve_model`] and the relaxation.
pub fn fold_plain_observed<O>(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
    start_from: Option<&Positions>,
    obs: &mut O,
) -> Result<FoldOutcome>
where
    O: crate::solve::lbfgs::Observer + ?Sized,
{
    // Idempotent: a caller that already assembled (to inspect the counters, say)
    // passes the same `state` back and every block short-circuits.
    build_solve_model(case, flags, state)?;
    // A ring is fitted per fold, to that fold's start, so none carries in from an earlier one.
    case.model.symmetry = None;

    let p0 = case.pos_built.clone();

    // ── stiffness continuation ──
    // Only a loop built far from its cage rests changes anything here: without one the
    // final relax below starts from the built geometry on the untouched model.
    let mut start = p0.clone();
    if let Some(s) = start_from {
        if s.len() != p0.len() {
            return Err(crate::Error::Inconsistent(format!(
                "start_from carries {} nucleotide(s) and the design has {}: the two are not \
                 the same structure, and relaxing one geometry against another's rests \
                 reports an energy that describes neither",
                s.len(),
                p0.len()
            )));
        }
        // The pre-solves BEGIN at `start`, so a supplied geometry is where they start from. Every
        // REST, template and domain partition still comes from `p0`, so the energy minimised is
        // unchanged.
        start = s.clone();
        state.start_from_rmsd_nm = Some({
            let mut acc = 0.0;
            for i in 0..p0.len() {
                let d = crate::geom::sub(s.row(i), p0.row(i));
                acc += d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            }
            (acc / p0.len() as f64).sqrt()
        });
    }

    // A supplied start is a shape already relaxed: its clasps are in their isomers, and under
    // `quick_start` it is past what the start-up stages do.
    let quick = flags.quick_start && start_from.is_some();
    state.quick_start = quick;
    state.quick_skipped.clear();

    // ── clasp isomers: a named clasp starts with its hairpins turned for its other isomer ──
    // Only on a single copy here; an assembly's copies are turned on the drawn tile before they
    // are placed (`model::assembly::replicate`). The keys are checked on every relax, but a supplied start is
    // not turned: it is a shape relaxed in its isomers already (Adjust's, carried across an
    // edit), and turning it again would put each named clasp back in its drawn isomer.
    if case.assembly.is_none() {
        let keys = crate::model::clasp::isomer_keys(&flags.clasp_isomer_other);
        if !keys.is_empty() {
            let all: Vec<&crate::io::pyfurnace_pk::KissingLoop> =
                case.kissing_loops.iter().chain(case.open_loops.iter()).collect();
            if let Some(k) = keys.iter().find(|k| !all.iter().any(|l| l.key == **k)) {
                let mut declared: Vec<&str> = all.iter().map(|l| l.key.as_str()).collect();
                declared.sort_unstable();
                declared.dedup();
                return Err(crate::Error::Inconsistent(format!(
                    "clasp_isomer_other names loop {k:?}, which the design does not declare; \
                     its loops are {declared:?}"
                )));
            }
            if start_from.is_none() {
                let named: Vec<&crate::io::pyfurnace_pk::KissingLoop> =
                    all.into_iter().filter(|l| keys.contains(&l.key.as_str())).collect();
                let (turned, turns) =
                    crate::model::clasp::other_isomer_start(&start, &case.segments, &named, 180.0);
                start = turned;
                state.clasp_isomer_turns = turns;
            }
        }
    }

    // ── cyclic symmetry: the ring is fitted to the start as given, which the reduced pre-solves
    // then start from on the ring; they move each copy's bodies on their own, so their result is
    // put back on the ring below. Every solve after that runs over copy 0. Whether the ring
    // holds, and its turn, are read on the build's own start (an assembly's placement), as the
    // phase gate reads its loops there, so a supplied start cannot switch the constraint on or
    // off: only the ring's axis is the start's.
    let mut ring = None;
    if flags.assembly_symmetric {
        let own = case.assembly.as_ref().and_then(|a| a.start_nm.as_ref()).unwrap_or(&p0);
        let fitted = match symmetric_ring(case, own) {
            Some(Ok((built, _))) => match symmetric_ring(case, &start) {
                Some(Ok((sym, rep))) if sym.turn_deg() == built.turn_deg() => Some(Ok((sym, rep))),
                Some(Ok((sym, _))) => Some(Err(format!(
                    "the start's copies are turned {:.1} deg one to the next and the build's {:.1} deg",
                    sym.turn_deg(),
                    built.turn_deg()
                ))),
                other => other,
            },
            other => other,
        };
        match fitted {
            Some(Ok((sym, rep))) => {
                start = sym.symmetrize(&start);
                ring = Some((sym, rep));
            }
            Some(Err(why)) => state.symmetry_declined = Some(why),
            None => {}
        }
    }
    // Where the fold begins, for the gradient ratio's reference (`ratio_reference`).
    let start0 = start.clone();

    // Staged rigid-body drive, ahead of every continuation: the reduced solve runs on a copy and
    // returns coordinates only; its cage edges are the ones the stiffness continuation scales.
    if flags.rigid_stage && quick {
        state.quick_skipped.push("rigid stage");
    }
    if flags.rigid_stage && !quick {
        let groups = crate::solve::junction::domain_groups(
            &p0,
            &case.segments,
            &case.edges,
            &case.edge_class,
            true,
        );
        // Nucleotides of every loop still to travel: the attachment tiebreak applies to
        // these, because a loop left loose absorbs its own cage pull.
        let mut travelling: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        for l in &case.open_loops {
            for &(i, j) in &l.pairs {
                travelling.insert(i);
                travelling.insert(j);
            }
        }
        let cage_edges: Vec<usize> =
            case.cage.cage_edges.values().flat_map(|v| v.iter().copied()).collect();
        let (pose_dom, pose_src) = crate::analysis::report::case_pose_domains(case);
        let (staged, rep) = crate::solve::rigid::stage_positions(
            &mut case.model,
            &case.pairs,
            &start,
            flags.min_bp,
            // No sequence-adjacent stack fusion: `groups` supplies the domain bodies.
            false,
            Some(&groups),
            &case.edges,
            &case.edge_class,
            &travelling,
            &cage_edges,
            &flags.rigid_stage_schedule.scales(),
            flags.rigid_stage_maxiter,
            &pose_dom,
            pose_src,
        );
        // The drive ran on a copy, so the relax below must see exactly the stiffnesses
        // the assembly wrote. Asserted rather than trusted: a scaled cage surviving the
        // handoff would make every metric after it describe a different model.
        assert!(
            rep.cage_k_drift == 0.0,
            "rigid_stage changed the fold's own cage stiffness by {:.3e} pN/nm",
            rep.cage_k_drift
        );
        start = staged;
        state.rigid_stage = Some(rep);
    }

    // ── domain-bend drive ──
    // Stacks and domains come from ONE list (helix_segments at min_bp, then domain_groups over
    // it), so a group index names the helix it is applied to.
    if flags.dom_bend && quick {
        state.quick_skipped.push("domain-bend drive");
    }
    if flags.dom_bend && !quick {
        let segs = crate::solve::rigid::helix_segments(&case.pairs, flags.min_bp);
        let groups =
            crate::solve::junction::domain_groups(&p0, &segs, &case.edges, &case.edge_class, true);
        let mut travelling: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        for l in &case.open_loops {
            for &(i, j) in &l.pairs {
                travelling.insert(i);
                travelling.insert(j);
            }
        }
        let cage_edges: Vec<usize> =
            case.cage.cage_edges.values().flat_map(|v| v.iter().copied()).collect();
        // The pose is measured on the SOLVER's own partition here, not on the report's
        // travelled arcs: these are the bodies the drive rotates, so a stage's pose is a
        // pose of what moved.
        let pose_dom = crate::analysis::report::solver_pose_domains(case, flags.min_bp);
        let schedule = flags.dom_bend_schedule.scales();
        // One rigid body per assembled copy, on top of its domains; copies are contiguous in the
        // index range. Empty without an assembly.
        let copies: Vec<Vec<usize>> = match &case.assembly {
            Some(a) if flags.dom_bend_copy_domain && a.copies > 1 => {
                (0..a.copies).map(|k| a.layout.range(k).collect()).collect()
            }
            _ => Vec::new(),
        };
        let Some((driven, rep)) = crate::solve::dombend::dombend_positions(
            &mut case.model,
            &segs,
            &groups,
            &start,
            &case.edges,
            &case.edge_class,
            &travelling,
            &copies,
            &cage_edges,
            &schedule,
            flags.dom_bend_maxiter,
            crate::solve::dombend::DOM_BEND_STAGE_BLOCK,
            flags.dom_bend_stage_stall,
            flags.dom_bend_precondition,
            &pose_dom,
            crate::analysis::report::PoseDomainSource::SolverDomains,
            &mut &mut *obs,
        )?
        else {
            return Ok(FoldOutcome::Cancelled { n_iter: 0, n_fev: 0 });
        };
        // A checkpoint an observer may end the fold at: the conformer search compares
        // conformers here (`session::solve_junction_states`).
        if obs.on_checkpoint("rigid-body drive") == crate::solve::lbfgs::Control::Stop {
            return Ok(FoldOutcome::Cancelled { n_iter: 0, n_fev: 0 });
        }
        // The drive ran on a copy; asserted, as for the staged drive.
        assert!(
            rep.cage_k_drift == 0.0,
            "dom_bend changed the fold's own cage stiffness by {:.3e} pN/nm",
            rep.cage_k_drift
        );
        start = driven;
        state.dom_bend = Some(rep);
    }

    // ── bending polish ──
    // Between the reduced pre-solves and every continuation, and independent of both. Each
    // stack keeps six rigid parameters, so junction and linker strain can relax.
    if flags.bend_polish && quick {
        state.quick_skipped.push("bend polish");
    }
    if flags.bend_polish && !quick {
        let segs = crate::solve::rigid::helix_segments(&case.pairs, flags.min_bp);
        let (polished, rep) = crate::solve::dombend::polish_positions(
            &mut case.model,
            &segs,
            &start,
            flags.bend_polish_maxiter,
            flags.dom_bend_precondition,
        )?;
        start = polished;
        state.bend_polish = Some(rep);
    }

    // The pre-solves' result back on the ring: the copy whose own ring is lowest in energy,
    // rather than a mean of copies the drives moved apart. Not for a copy-less fold.
    if let Some((sym, mut rep)) = ring {
        if state.rigid_stage.is_some() || state.dom_bend.is_some() || state.bend_polish.is_some() {
            let mut best: Option<(usize, f64, Positions)> = None;
            for j in 0..sym.copies {
                let cand = sym.ring_of_copy(&start, j);
                let e = case.model.energy_gradient_full(&cand, false, false).energy;
                if best.as_ref().is_none_or(|b| e < b.1) {
                    best = Some((j, e, cand));
                }
            }
            if let Some((j, _, cand)) = best {
                rep.presolve_copy = Some((j, sym.rms_offset(&start)));
                start = cand;
            }
        }
        ring_alike(case, flags, &sym, &start, &mut rep);
        case.model.symmetry = Some(sym);
        state.symmetry = Some(rep);
    }

    // Report and plan are held apart, not as one pair: the stage loop writes the report
    // while it reads the plan's edge list.
    let cage_plan =
        flags.kl_cage_ramp.then(|| cageramp::plan(case, &start, cageramp::CAGE_RAMP_TRIGGER_NM));
    let mut ramp_report =
        cage_plan.as_ref().map(|p| cageramp::RampReport::new(p, cageramp::CAGE_RAMP_TRIGGER_NM));
    // The second continuation over the same stages: a retargeted duplex rest walks from its
    // built length to the A-form ideal; empty unless `aform` moved a rest past the rung band.
    let rest = cageramp::rest_plan(case, &state.motif_brace.from_built);
    let cage_runs = cage_plan.as_ref().is_some_and(cageramp::RampPlan::runs);
    let cage_edges: &[usize] = cage_plan.as_ref().map_or(&[], |p| p.edges.as_slice());
    let mut rest_report = (rest.runs() && !quick).then(|| cageramp::RestReport {
        n_edges: rest.edges.len(),
        max_move_nm: rest.max_move_nm,
        fractions: Vec::new(),
        with_cage: cage_runs,
        stages: Vec::new(),
    });
    if quick {
        if cage_runs {
            state.quick_skipped.push("cage ramp");
        }
        if rest.runs() {
            state.quick_skipped.push("duplex rest continuation");
        }
        // The values every stage exit writes back.
        restore_continuation(case, cage_runs, cage_edges, &k_assembled(case, cage_edges), &rest);
        ramp_report = None;
    } else if cage_runs || rest.runs() {
        // Stiffness is scaled and restored by copy, never divided back, so the final
        // stage runs on exactly the assembled values.
        let k0: Vec<f64> = if cage_runs {
            cage_edges.iter().map(|&i| case.model.stretch.k_edge[i]).collect()
        } else {
            Vec::new()
        };
        // An assembly's stages run to convergence (`kl_cage_ramp_converge`): capped, where a
        // stage stopped depended on how far apart the copies started.
        let converge =
            flags.kl_cage_ramp_converge && case.assembly.as_ref().is_some_and(|a| a.copies > 1);
        let stage_opt = cageramp::stage_options(converge);
        // Two independent schedules run over the union of their stages: one that has run out stops
        // moving, and neither indexes the other's length.
        let n_stage = (usize::from(cage_runs) * cageramp::CAGE_RAMP_STAGES.len())
            .max(usize::from(rest.runs()) * cageramp::DUPLEX_REST_STAGE_FRACTIONS.len());
        for s in 0..n_stage {
            let scale = cageramp::CAGE_RAMP_STAGES.get(s).copied();
            if let (true, Some(scale)) = (cage_runs, scale) {
                for (j, &i) in cage_edges.iter().enumerate() {
                    case.model.stretch.k_edge[i] = k0[j] * scale;
                }
            }
            let frac = cageramp::DUPLEX_REST_STAGE_FRACTIONS.get(s).copied();
            if let (true, Some(frac)) = (rest.runs(), frac) {
                cageramp::set_rest_fraction(&mut case.model, &rest, frac);
                if let Some(rr) = rest_report.as_mut() {
                    rr.fractions.push(frac);
                }
            }
            obs.on_phase(&format!("staged relax, stage {} of {n_stage}", s + 1));
            let outcome = crate::solve::elastic::relax_observed(
                &mut case.model,
                Some(&start),
                &[],
                None,
                &stage_opt,
                false,
                obs,
            );
            match outcome {
                Ok(crate::solve::elastic::RelaxOutcome::Completed(r)) => {
                    if let (Some(report), Some(scale)) =
                        (ramp_report.as_mut().filter(|_| cage_runs), scale)
                    {
                        report.stages.push(cageramp::RampStage {
                            scale,
                            n_iter: r.n_iter,
                            energy: r.energy,
                            termination: r.termination,
                        });
                    }
                    if let (Some(rr), Some(frac)) = (rest_report.as_mut(), frac) {
                        rr.stages.push(cageramp::RestStage {
                            frac,
                            n_iter: r.n_iter,
                            energy: r.energy,
                            termination: r.termination,
                        });
                    }
                    start = r.pos;
                }
                Ok(crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev }) => {
                    restore_continuation(case, cage_runs, cage_edges, &k0, &rest);
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                }
                Err(e) => {
                    restore_continuation(case, cage_runs, cage_edges, &k0, &rest);
                    return Err(e);
                }
            }
        }
        restore_continuation(case, cage_runs, cage_edges, &k0, &rest);
    }

    // ── curvature wall continuation ──
    // A design needing global reorganisation cannot do it against a rigid wall: soften by three
    // decades, reorganise, restore by copy from the constant.
    let mut curv_ramp: Vec<cvm::CurvRampStage> = Vec::new();
    if quick {
        if let Some(t) = case.model.terms.curvature.as_mut() {
            t.e_ceil = cvm::CURV_WALL_CEIL_PN_NM;
            state.quick_skipped.push("curvature ramp");
        }
    } else if case.model.terms.curvature.is_some() {
        let stage_opt = Options {
            maxiter: cvm::CURV_RAMP_STAGE_MAXITER,
            maxfun: cvm::CURV_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        for &scale in &cvm::CURV_RAMP_STAGES {
            if let Some(t) = case.model.terms.curvature.as_mut() {
                t.e_ceil = cvm::CURV_WALL_CEIL_PN_NM * scale;
            }
            obs.on_phase("curvature ramp");
            match crate::solve::elastic::relax_observed(
                &mut case.model,
                Some(&start),
                &[],
                None,
                &stage_opt,
                false,
                obs,
            ) {
                Ok(crate::solve::elastic::RelaxOutcome::Completed(r)) => {
                    curv_ramp.push(cvm::CurvRampStage {
                        scale,
                        n_iter: r.n_iter,
                        energy: r.energy,
                        termination: r.termination,
                    });
                    start = r.pos;
                }
                Ok(crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev }) => {
                    if let Some(t) = case.model.terms.curvature.as_mut() {
                        t.e_ceil = cvm::CURV_WALL_CEIL_PN_NM;
                    }
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                }
                Err(e) => {
                    if let Some(t) = case.model.terms.curvature.as_mut() {
                        t.e_ceil = cvm::CURV_WALL_CEIL_PN_NM;
                    }
                    return Err(e);
                }
            }
        }
        if let Some(t) = case.model.terms.curvature.as_mut() {
            t.e_ceil = cvm::CURV_WALL_CEIL_PN_NM;
        }
    }
    let curv_ramp_ran = !curv_ramp.is_empty();
    state.curvature_ramp = curv_ramp;

    // ── axis-bend continuation ──
    // As for the wall: soften three decades, let the structure travel, restore by copy from the
    // assembled stiffness.
    let mut axis_ramp: Vec<abm::AxisBendRampStage> = Vec::new();
    if quick {
        if case.model.terms.axis_bend.is_some() {
            set_axis_bend_onset_mul(case, 1.0);
            state.quick_skipped.push("axis-bend ramp");
        }
    } else if let Some(k_full) = case.model.terms.axis_bend.as_ref().map(|t| t.k) {
        let stage_opt = Options {
            maxiter: abm::AXIS_BEND_RAMP_STAGE_MAXITER,
            maxfun: abm::AXIS_BEND_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        // The progressive law is harmonic through the stiffness ramp and phased in after it.
        let phase_in = case.model.terms.axis_bend.as_ref().is_some_and(|t| t.onset_inv2 > 0.0);
        if phase_in {
            set_axis_bend_onset_mul(case, f64::INFINITY);
        }
        for &scale in &abm::AXIS_BEND_RAMP_STAGES {
            set_axis_bend_k(case, k_full * scale);
            obs.on_phase("axis-bend ramp");
            match crate::solve::elastic::relax_observed(
                &mut case.model,
                Some(&start),
                &[],
                None,
                &stage_opt,
                false,
                obs,
            ) {
                Ok(crate::solve::elastic::RelaxOutcome::Completed(r)) => {
                    axis_ramp.push(abm::AxisBendRampStage {
                        scale,
                        n_iter: r.n_iter,
                        energy: r.energy,
                        termination: r.termination,
                    });
                    start = r.pos;
                }
                Ok(crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev }) => {
                    set_axis_bend_k(case, k_full);
                    set_axis_bend_onset_mul(case, 1.0);
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                }
                Err(e) => {
                    set_axis_bend_k(case, k_full);
                    set_axis_bend_onset_mul(case, 1.0);
                    return Err(e);
                }
            }
        }
        set_axis_bend_k(case, k_full);
        if phase_in {
            for &m in &abm::AXIS_BEND_ONSET_PHASE_IN {
                set_axis_bend_onset_mul(case, m);
                obs.on_phase("bend-stiffening phase-in");
                match crate::solve::elastic::relax_observed(
                    &mut case.model,
                    Some(&start),
                    &[],
                    None,
                    &stage_opt,
                    false,
                    obs,
                ) {
                    Ok(crate::solve::elastic::RelaxOutcome::Completed(r)) => {
                        state.axis_bend_phase_in.push(abm::AxisBendRampStage {
                            scale: m,
                            n_iter: r.n_iter,
                            energy: r.energy,
                            termination: r.termination,
                        });
                        start = r.pos;
                    }
                    Ok(crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev }) => {
                        set_axis_bend_onset_mul(case, 1.0);
                        return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                    }
                    Err(e) => {
                        set_axis_bend_onset_mul(case, 1.0);
                        return Err(e);
                    }
                }
            }
            set_axis_bend_onset_mul(case, 1.0);
        }
    }
    let axis_ramp_ran = !axis_ramp.is_empty();
    state.axis_bend_ramp = axis_ramp;

    // ── twist band continuation ──
    // The band is narrowed onto the structure, not faded in, and restored by copy from the
    // assembled band, so the final relax runs on the deposit edges.
    let mut band_ramp: Vec<twm::TwistBandRampStage> = Vec::new();
    if quick {
        if let Some(full) = case.model.terms.twist.as_ref().and_then(|t| t.band) {
            state.quick_skipped.push("twist-band ramp");
            set_twist_band_width(case, &full, 1.0);
        }
    } else if let Some(band_full) = case.model.terms.twist.as_ref().and_then(|t| t.band) {
        let stage_opt = Options {
            maxiter: twm::TWIST_BAND_RAMP_STAGE_MAXITER,
            maxfun: twm::TWIST_BAND_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        for &scale in &twm::TWIST_BAND_RAMP_WIDTHS {
            set_twist_band_width(case, &band_full, scale);
            obs.on_phase("twist-band ramp");
            match crate::solve::elastic::relax_observed(
                &mut case.model,
                Some(&start),
                &[],
                None,
                &stage_opt,
                false,
                obs,
            ) {
                Ok(crate::solve::elastic::RelaxOutcome::Completed(r)) => {
                    band_ramp.push(twm::TwistBandRampStage {
                        scale,
                        n_iter: r.n_iter,
                        energy: r.energy,
                        termination: r.termination,
                    });
                    start = r.pos;
                }
                Ok(crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev }) => {
                    set_twist_band_width(case, &band_full, 1.0);
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                }
                Err(e) => {
                    set_twist_band_width(case, &band_full, 1.0);
                    return Err(e);
                }
            }
        }
        set_twist_band_width(case, &band_full, 1.0);
    }
    let band_ramp_ran = !band_ramp.is_empty();
    state.twist_band_ramp = band_ramp;

    let opt = Options {
        maxiter: flags.plain_maxiter,
        maxfun: flags.plain_maxiter * 2,
        ..Options::default()
    };
    obs.on_phase("final relax");
    let mut r = match crate::solve::elastic::relax_observed(
        &mut case.model,
        Some(&start),
        &[],
        None,
        &opt,
        false,
        obs,
    )? {
        crate::solve::elastic::RelaxOutcome::Completed(r) => *r,
        crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev } => {
            return Ok(FoldOutcome::Cancelled { n_iter, n_fev })
        }
    };
    // After a ramp, or from a supplied start, the record's starting values are the built
    // geometry's under full stiffness, so `grad_ratio` measures the whole solve whichever
    // continuations ran. Measured against a supplied start instead, a start already relaxed
    // (a quick relax, Adjust's) has so small a gradient that a converged result reads as a
    // stall, and the curl polish then runs on it to the iteration cap.
    if start_from.is_some()
        || ramp_report.as_ref().is_some_and(cageramp::RampReport::ran)
        || rest_report.is_some()
        || curv_ramp_ran
        || axis_ramp_ran
        || band_ramp_ran
        || state.rigid_stage.is_some()
        || state.dom_bend.is_some()
        || state.bend_polish.is_some()
    {
        (r.energy0, r.grad_norm0) = ratio_reference(case, &p0, &start0);
        r.stalled = r.is_stall();
    }

    // ── curl polish: continue a stalled final relax with curl's exact gradient ──
    // Descending the frozen-axis gradient, a relax stalls where that approximation is most of
    // the gradient left. Only a stalled result is polished, so a converging run is untouched;
    // a kept polish leaves curl exact for anything after it (the kicks included).
    state.curl_polish = None;
    if flags.curl_polish {
        let eg0 = ratio_reference(case, &p0, &start0);
        // The remedies' own trigger, the gradient ratio; the gradient stop leaves it unchanged.
        let stalled = |x: &crate::solve::elastic::RelaxResult| x.above_stall_ratio();
        // Every term switched, not only the first (so no short-circuiting `any`).
        let mut switched = false;
        if stalled(&r) {
            for t in case.model.terms.attached_mut() {
                switched |= t.set_consistent_gradient(true);
            }
        }
        if switched {
            obs.on_phase("curl polish");
            let mut r2 = match crate::solve::elastic::relax_observed(
                &mut case.model,
                Some(&r.pos),
                &[],
                None,
                &opt,
                false,
                obs,
            )? {
                crate::solve::elastic::RelaxOutcome::Completed(x) => *x,
                crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev } => {
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev })
                }
            };
            (r2.energy0, r2.grad_norm0) = eg0;
            r2.stalled = r2.is_stall();
            let (s1, s2) = (stalled(&r), stalled(&r2));
            let kept = (s1 && !s2) || (s1 == s2 && r2.energy < r.energy);
            let sq: f64 = r
                .pos
                .rows()
                .zip(r2.pos.rows())
                .map(|(a, b)| (0..3).map(|c| (a[c] - b[c]).powi(2)).sum::<f64>())
                .sum();
            state.curl_polish = Some(CurlPolish {
                energy_before: r.energy,
                grad_ratio_before: r.grad_ratio(),
                energy_after: r2.energy,
                grad_ratio_after: r2.grad_ratio(),
                n_iter: r2.n_iter,
                rms_move_nm: (sq / r.pos.len().max(1) as f64).sqrt(),
                kept,
            });
            if kept {
                r = r2;
            } else {
                for t in case.model.terms.attached_mut() {
                    t.set_consistent_gradient(false);
                }
            }
        }
    }

    // ── stall kicks: restart a stalled final relax from its own end, every site displaced ──
    if flags.stall_kicks > 0 {
        let eg0 = ratio_reference(case, &p0, &start0);
        // The remedies' own trigger, the gradient ratio; the gradient stop leaves it unchanged.
        let stalled = |x: &crate::solve::elastic::RelaxResult| x.above_stall_ratio();
        let mut rng = SplitMix64(STALL_KICK_SEED);
        for _ in 0..flags.stall_kicks {
            if !stalled(&r) {
                break;
            }
            let rows: Vec<crate::geom::Vec3> = r
                .pos
                .rows()
                .map(|p| {
                    let mut q = p;
                    for x in &mut q {
                        let (radius, phase) = rng.box_muller();
                        // (sigma * radius) * phase: the association the kicks were validated with.
                        *x += flags.stall_kick_nm * radius * phase;
                    }
                    q
                })
                .collect();
            let kicked = Positions::from_rows(&rows);
            obs.on_phase("stall kick");
            let mut r2 = match crate::solve::elastic::relax_observed(
                &mut case.model,
                Some(&kicked),
                &[],
                None,
                &opt,
                false,
                obs,
            )? {
                crate::solve::elastic::RelaxOutcome::Completed(x) => *x,
                crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev } => {
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev })
                }
            };
            (r2.energy0, r2.grad_norm0) = eg0;
            r2.stalled = r2.is_stall();
            let (s1, s2) = (stalled(&r), stalled(&r2));
            let kept = (s1 && !s2) || (s1 == s2 && r2.energy < r.energy);
            state.stall_kicks.push(StallKick {
                energy_before: r.energy,
                grad_ratio_before: r.grad_ratio(),
                energy_after: r2.energy,
                grad_ratio_after: r2.grad_ratio(),
                n_iter: r2.n_iter,
                kept,
            });
            if kept {
                r = r2;
            }
        }
    }

    // ── clasp retightening: the conformer was chosen soft; mature it at full stiffness ──
    if retightens(flags, state) {
        let fold = ClaspFold { energy: r.energy, grad_ratio: r.grad_ratio(), n_iter: r.n_iter };
        for t in case.model.terms.attached_mut() {
            t.clear_weights();
        }
        obs.on_phase("clasp retightening");
        r = match crate::solve::elastic::relax_observed(
            &mut case.model,
            Some(&r.pos),
            &[],
            None,
            &opt,
            false,
            obs,
        )? {
            crate::solve::elastic::RelaxOutcome::Completed(r2) => *r2,
            crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev } => {
                return Ok(FoldOutcome::Cancelled { n_iter, n_fev })
            }
        };
        // Measured against the built geometry under the full model, like every staged solve,
        // so `grad_ratio` describes the whole fold.
        (r.energy0, r.grad_norm0) = ratio_reference(case, &p0, &start0);
        r.stalled = r.is_stall();
        state.clasp_fold = Some(fold);
    }

    case.model.symmetry = None;
    let clash45 = report::clashes_with(&r.pos, &case.pairs, report::MIN_CHAIN_SEP, 0.45).len();
    let clash60 = report::clashes_with(&r.pos, &case.pairs, report::MIN_CHAIN_SEP, 0.60).len();
    // Computed WITHOUT superposition, unlike `report::check`'s rmsd_nm.
    let n = p0.len();
    let mut acc = 0.0;
    for i in 0..n {
        let d = crate::geom::sub(r.pos.row(i), p0.row(i));
        acc += d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    }
    let rmsd_nm = (acc / n as f64).sqrt();

    let trial = Trial {
        trial: 0,
        energy: r.energy,
        n_iter: r.n_iter,
        grad_norm: r.grad_norm,
        ok: r.ok,
        termination: r.termination,
        route: "plain",
        k_stack_applied: flags.k_stack_scale,
        clash45,
        clash60,
        rmsd_nm,
    };
    Ok(FoldOutcome::Completed(Box::new(FoldResult {
        pos: r.pos.clone(),
        best: 0,
        trials: vec![trial],
        relax: r,
        ramp: ramp_report,
        duplex_rest: rest_report,
    })))
}

/// The ring `assembly_symmetric` solves `case` as, fitted to `start`, and its report; `None`
/// for a case that is not an assembly of two or more copies, and `Some(Err(why))` for an
/// assembly that is not a ring: a lattice, a join whose image one copy on is not itself a join
/// ([`crate::model::assembly::not_a_ring`]), or copies no turn carries onto each other. Such
/// an assembly is solved without the constraint, since the symmetric solve would minimize a
/// different structure.
/// The energy and gradient (`|g|_inf`) a fold's gradient ratio is measured against: the built
/// geometry's under the full model, so the ratio describes the whole solve whatever stages ran.
/// Where the build is already a minimum (its gradient at or below
/// [`crate::solve::elastic::STALL_REF_FLOOR`], which is rounding), the ratio is measured against
/// the gradient where the fold began, `start`, instead; where that is a minimum too, the record
/// says the ratio measures nothing ([`crate::solve::elastic::RelaxResult::ratio_measures`]). The
/// energy is the built geometry's either way.
fn ratio_reference(case: &mut RelaxationCase, p0: &Positions, start: &Positions) -> (f64, f64) {
    let eg0 = case.model.energy_gradient_full(p0, false, false);
    let g0 = eg0.grad_inf();
    if g0 > crate::solve::elastic::STALL_REF_FLOOR || start == p0 {
        return (eg0.energy, g0);
    }
    (eg0.energy, case.model.energy_gradient_full(start, false, false).grad_inf())
}

fn symmetric_ring(
    case: &RelaxationCase,
    start: &Positions,
) -> Option<
    std::result::Result<
        (crate::solve::symmetry::CyclicSymmetry, crate::solve::symmetry::SymmetryReport),
        String,
    >,
> {
    let a = case.assembly.as_ref().filter(|a| a.copies > 1)?;
    if let Some(why) = ring_refusal(a) {
        return Some(Err(why));
    }
    let n = a.copies;
    let copy_nt = a.layout.uniform_len().expect("ring_refusal takes copies of one length");
    let sym = match crate::solve::symmetry::CyclicSymmetry::fit(start, n, copy_nt) {
        Ok(s) => s,
        Err(e) => return Some(Err(format!("no turn carries the copies onto each other: {e}"))),
    };
    let rep = crate::solve::symmetry::SymmetryReport {
        copies: n,
        turn_deg: sym.turn_deg(),
        axis: sym.axis,
        origin: sym.origin,
        start_offset_nm: sym.rms_offset(start),
        gradient_asymmetry: f64::NAN,
        cause: None,
        presolve_copy: None,
    };
    Some(Ok((sym, rep)))
}

/// Why the assembly `a` is not a ring the symmetric solve takes, or `None` when it is.
fn ring_refusal(a: &crate::model::assembly::AssemblyPlan) -> Option<String> {
    if a.layout.uniform_len().is_none() {
        return Some(
            "its copies are cut from different designs, so no turn carries one onto the next"
                .into(),
        );
    }
    crate::model::assembly::not_a_ring(
        a.copies,
        a.lattice.is_some(),
        a.joins.iter().map(|j| (&j.a, &j.b)),
    )
}

/// The ring report's check that the copies are modeled alike, at the start the first solve
/// takes: the gradient asymmetry there, and its cause where the fold knows it.
fn ring_alike(
    case: &RelaxationCase,
    flags: &Flags,
    sym: &crate::solve::symmetry::CyclicSymmetry,
    start: &Positions,
    rep: &mut crate::solve::symmetry::SymmetryReport,
) {
    // An evaluation on a clone: the case's own model is not touched before the solve.
    let eg = case.model.clone().energy_gradient_full(start, false, false);
    rep.gradient_asymmetry = sym.gradient_asymmetry(&eg.grad);
    // The one term known to depend on orientation in space: each crossover read about a shaft
    // fixed at build prices a copy turned onto another's place differently from that copy.
    if !rep.alike() && case.model.terms.propeller.is_some() && !flags.propeller_live_shaft {
        rep.cause = Some(
            "the propeller term reads each crossover about a shaft fixed in space at build \
             (propeller_live_shaft = false)"
                .to_string(),
        );
    }
}

/// End both continuations: cage stiffness back to its assembled values, retargeted duplex
/// rests at the ideal exactly. Called on every exit from the stage loop (error and cancel
/// included), so a returned case never carries a staged value.
/// The cage edges' stiffness as assembled, for a restore when no stage scaled them.
fn k_assembled(case: &RelaxationCase, cage_edges: &[usize]) -> Vec<f64> {
    cage_edges.iter().map(|&i| case.model.stretch.k_edge[i]).collect()
}

fn restore_continuation(
    case: &mut RelaxationCase,
    cage_runs: bool,
    cage_edges: &[usize],
    k0: &[f64],
    rest: &cageramp::RestPlan,
) {
    if cage_runs {
        restore_stiffness(&mut case.model, cage_edges, k0);
    }
    if rest.runs() {
        cageramp::set_rest_fraction(&mut case.model, rest, 1.0);
    }
}

/// Widen the twist band to `scale` times its assembled half-widths, wall stiffness
/// untouched. `scale = 1.0` writes the assembled edges back exactly rather than dividing
/// a widened pair back down.
fn set_twist_band_width(case: &mut RelaxationCase, full: &twm::TwistBand, scale: f64) {
    if let Some(b) = case.model.terms.twist.as_mut().and_then(|t| t.band.as_mut()) {
        b.under = full.under * scale;
        b.over = full.over * scale;
    }
}

/// Put the axis-bend term's stiffness at `k`. Every exit from the stage loop calls this
/// with the assembled value, so a case handed back never carries a staged stiffness.
fn set_axis_bend_k(case: &mut RelaxationCase, k: f64) {
    if let Some(t) = case.model.terms.axis_bend.as_mut() {
        t.k = k;
    }
}

/// Set the axis-bend law's onset multiplier (`INFINITY` harmonic, 1 the target).
fn set_axis_bend_onset_mul(case: &mut RelaxationCase, m: f64) {
    if let Some(t) = case.model.terms.axis_bend.as_mut() {
        t.onset_mul = m;
    }
}

/// Put the ramp's edges back at the stiffness they were assembled with.
fn restore_stiffness(model: &mut crate::solve::ElasticModel, edges: &[usize], k0: &[f64]) {
    for (j, &i) in edges.iter().enumerate() {
        model.stretch.k_edge[i] = k0[j];
    }
}

/// The stall kicks' generator: splitmix64, and a Box-Muller normal from two of its draws.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn uniform(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    /// The two factors of a Box-Muller normal, `sqrt(-2 ln u1)` and `cos(2 pi u2)`.
    fn box_muller(&mut self) -> (f64, f64) {
        let (u1, u2) = (self.uniform(), self.uniform());
        ((-2.0 * u1.ln()).sqrt(), (2.0 * std::f64::consts::PI * u2).cos())
    }
}

#[cfg(test)]
#[path = "tests/pipeline.rs"]
mod tests;

/// The clasps' keys and, per stack, whether it is a clasp stem; both empty when `clasp_scale`
/// is 1, since nothing is then softened.
fn clasp_stems(case: &RelaxationCase, flags: &Flags) -> (Vec<String>, Vec<bool>) {
    if flags.clasp_scale == 1.0 {
        return (Vec::new(), Vec::new());
    }
    let joined: std::collections::HashSet<&str> = case
        .assembly
        .as_ref()
        .map(|a| a.joins.iter().map(|j| j.key.as_str()).collect())
        .unwrap_or_default();
    let found = crate::model::clasp::clasps(
        &case.kissing_loops,
        &case.pos_built,
        &joined,
        flags.clasp_joins,
        |k| case.unrestrained_loops.contains_key(k),
    );
    let keys = found.iter().map(|k| k.key.clone()).collect();
    (keys, crate::model::clasp::stems(case.pos_built.len(), &case.segments, &found))
}
