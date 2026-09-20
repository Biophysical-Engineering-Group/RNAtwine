//! The adopted model assembly and the deterministic fold driver.
//!
//! Mutates `case.model` in place; the plain fold relaxes that model, not this
//! function's return value.
//!
//! Assembly is idempotent, guarded by build flags on `crate::solve::ElasticModel`,
//! and term attachment order matters.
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

/// Idempotence flags and per-term counters for the adopted model assembly.
///
/// Caller-owned: passed in explicitly so re-assembling onto a fresh record can't double-restrain the model.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AssemblyState {
    /// Coaxial junction restraints appended.
    pub coaxial_added: bool,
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

    /// `_n_seam`.
    pub n_seam: usize,
    /// Coaxial restraint edges. Python keeps no counter for these.
    pub n_coaxial: usize,
    /// `_n_bulge`.
    pub n_bulge: usize,
    /// `_n_bulge_rest`.
    pub n_bulge_rest: usize,
    /// `_n_crossover_rest`.
    pub n_crossover_rest: usize,
    /// `_n_kl_stem`.
    pub n_kl_stem: usize,
    /// `_n_kl_fixture`.
    pub n_kl_fixture: usize,
    /// `_n_kl_flank_released`.
    pub n_kl_flank_released: usize,
    /// `_n_kl_half`.
    pub n_kl_half: usize,
    /// `_n_kl_half_flank_released`.
    pub n_kl_half_flank_released: usize,
    /// `_n_k_diag_bend`.
    pub n_k_diag_bend: usize,
    /// `_n_k_stack`.
    pub n_k_stack: usize,
    /// `_n_klreg`.
    pub n_klreg: usize,
    /// `_n_klpose`.
    pub n_klpose: usize,
    /// `_n_bend_balance`.
    pub n_bend_balance: usize,
    /// `_n_curl`.
    pub n_curl: usize,
    /// `_n_propeller`.
    pub n_propeller: usize,
    /// `_n_twist`.
    pub n_twist: usize,
    /// The band the twist penalty holds inside; `None` under `twist_band = false`.
    pub twist_band: Option<crate::solve::twist::TwistBand>,
    /// `(undertwisted, overtwisted)` restrained steps outside that band at BUILD.
    pub twist_band_built: (usize, usize),
    /// What each band-continuation stage did; empty when no band is set.
    pub twist_band_ramp: Vec<crate::solve::twist::TwistBandRampStage>,
    /// Curvature windows restrained.
    pub n_curvature: usize,
    /// Base-pair length of every stack the curvature term was offered, longest first.
    /// The segment set is seam-merged unless `segment_split_declared` is on, so this is
    /// what that flag moves.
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
    /// Cuts made where a seam-merged run's BUILT reading says the pairing register does
    /// not continue. Each one ends a stack the curvature-family terms would otherwise
    /// have read across a junction.
    pub n_register_cuts: usize,
    /// Conditioning of the axis estimate at the BUILT geometry, as
    /// `(windows tapered, windows fully off, smallest axis conditioning, smallest comb
    /// norm)`. A design tool's own duplexes read 1.0, so anything smaller is a stack
    /// whose register does not continue.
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
    /// Seams that also carry a coaxial junction strut (`COAXIAL_K_SEP`), which stays.
    pub n_seam_stack_junction: usize,
    /// Seams that were found but left to the KL coaxial term: both pairs lie in one of
    /// its stem runs.
    pub n_seam_stack_klcoax: usize,
    /// Seams whose diagonals the seam-brace finder would also have braced.
    pub n_seam_stack_brace: usize,
    /// The formed-pose relaxation's report and the weld retarget's, when
    /// `kl_formed_rest` ran.
    ///
    /// Check `PoseReport::converged` before trusting the fold: a capped pose
    /// is not the formed geometry, so the retargeted welds do not rest on
    /// formed geometry either.
    pub kl_formed_rest: Option<(kfm::PoseReport, kfm::WeldReport)>,
    /// What the bounded rigid-body seed did; `None` under `rigid_seed = false`.
    ///
    /// Check `SeedReport::accepted`: a refused seed means the fold started from the built
    /// geometry, so the run is the flags-off run whatever the flag says.
    pub rigid_seed: Option<crate::solve::rigid::SeedReport>,
    /// What the staged rigid-body drive did; `None` under `rigid_stage = false`.
    pub rigid_stage: Option<crate::solve::rigid::StageReport>,
    /// What the domain-bend drive did; `None` under `dom_bend = false`.
    pub dom_bend: Option<crate::solve::dombend::BendStageReport>,
    /// What the bending polish did; `None` under `bend_polish = false`.
    ///
    /// Check `PolishReport::accepted`: a refused polish means the stage handed on the
    /// geometry it was given, so the run is the flag-off run whatever the flag says.
    pub bend_polish: Option<crate::solve::dombend::PolishReport>,
    /// RMS displacement, without superposition, between a supplied starting geometry and
    /// the design's own built coordinates, nm; `None` when the fold started at built.
    ///
    /// Reported because the rests did NOT move with it: this number is how far the start
    /// was from the geometry every rest was derived from.
    pub start_from_rmsd_nm: Option<f64>,
    /// What the KL-diagonal boost delivered, when it ran.
    ///
    /// Carries the stiffness read back off the model, not the constant that
    /// was requested.
    pub kl_diag: Option<kld::DiagReport>,
}

/// Segment list for the seam-brace finder, rebuilt at the seam floor.
///
/// Use the strict helix segmentation ([`bld::SEAM_SEGMENT_MIN_BP`]), not `case.segments` ([`bld::SEGMENT_MIN_BP`]) - by the solver's floor every seam candidate is already segmented and braces vanish.
#[must_use]
pub fn seam_segments(case: &RelaxationCase) -> Vec<Vec<(usize, usize)>> {
    crate::solve::rigid::helix_segments(&case.pairs, bld::SEAM_SEGMENT_MIN_BP)
}

/// The stack set the curvature-family terms read, and the number of register cuts made.
///
/// Two steps. A design-coaxial seam makes two stacks one helix, so the merged run is
/// what a window may span — unless `segment_split_declared` declines the merge. Then
/// every run is cut where its BUILT reading says the register does not continue
/// ([`crate::solve::curvature::split_at_register_breaks`]), which is where the merge
/// joined two stacks that stack end to end without continuing.
///
/// Shared by the curvature wall and the axis-bend term: the two differ in the energy,
/// the rest and the reduction, never in what they are offered.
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
        let js = jnc::find_junctions(&p0, &case.segments, jnc::COAXIAL_K_THETA, None);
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

    // ── single-stranded linker steps ──
    // After the wall, which replaces the whole wall list. A step with ONE unpaired
    // endpoint is the hinge's ANCHOR, not the hinge, and keeps the duplex treatment;
    // this is the same `paired` predicate the ssRNA bend rigidity applies at unpaired
    // triple centres, read from the dot-bracket pair list.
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
    if flags.coaxial_seam_stack {
        let found = stk::coaxial_seams(
            &p0,
            &case.segments,
            crate::units::COAXIAL_STEP_MID_NM,
            crate::units::COAXIAL_STEP_RUNG_DEG,
        );
        // A seam inside a KL coaxial stem run is that term's to hold.
        let klcoax_runs: Vec<std::collections::BTreeSet<usize>> = if flags.kl_coaxial {
            let specs: Vec<cx::KlSpec> =
                case.kissing_loops.iter().map(|k| cx::KlSpec { pairs: k.pairs.clone() }).collect();
            let bp = klmod::bulge_pairs(&p0, &case.pairs, klmod::NONCANONICAL_PAIR_TOL_NM);
            let (recs, _) = cx::kl_coaxial_records(
                &p0,
                &case.pairs,
                &specs,
                &bp,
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
            let brace_edges: std::collections::BTreeSet<(usize, usize)> = stk::seam_braces(
                &p0,
                &case.pairs,
                &seam_segments(case),
                stk::SEAM_MAX_RISE_NM,
                stk::SEAM_MAX_ANGLE_DEG,
                &unformed_kl_pairs(case, &p0),
            )
            .into_iter()
            .collect();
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
            append_struts(&mut case.model, &st.edges, &st.rest, &st.k);
            let triples = stk::seam_bend_triples(&mine, &case.segments);
            case.model
                .append_bend_triples(&triples, &vec![crate::units::EI_STRAND; triples.len()])?;
            state.n_seam_stack = mine.len();
            state.n_seam_stack_edges = st.edges.len();
            state.n_seam_stack_dup = dup;
            state.n_seam_stack_bends = triples.len();
            state.seam_stacked = true;
        }
        let js = jnc::find_junctions(&p0, &case.segments, jnc::COAXIAL_K_THETA, None);
        state.n_seam_stack_junction = seams_with_junction_strut(&mine, &js);
        seams = mine;
    }

    // Every built-rest brace below yields to the motif on a governed site; the set is
    // empty under every other template, so those paths append exactly as before.
    let governed = case.cage.governed.clone();

    // Must run before the k_stack_scale rescale, which matches on k_edge == K_STACK and would rescale a later brace too.
    if flags.seam_braces && !state.seam_braced {
        let excl = unformed_kl_pairs(case, &p0);
        let s = stk::add_seam_braces(
            &p0,
            &case.pairs,
            &seam_segments(case),
            &case.model.stretch.edges,
            &case.model.stretch.k_edge,
            None,
            stk::SEAM_MAX_RISE_NM,
            stk::SEAM_MAX_ANGLE_DEG,
            &excl,
        );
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
            let runs = klmod::kl_unit_runs(&p0, &case.pairs, &case.kissing_loops);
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
    // The same treatment the seam block above gives a design-declared seam, for the same
    // reason: a step the model rests on the drawing, given the ideal duplex. AFTER the
    // two rest corrections, which are generic and read the edge list, so on a straddling
    // member this has the last word and their own reports are what they always were;
    // before the two rescales, which match the builder's raw stiffnesses and would
    // otherwise catch anything appended here.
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

    // ── KL stem braces ──
    if flags.kl_stem_braces && !state.kl_stem_braced {
        let tmpl = klmod::kl_stem_template(&p0, &case.pairs, &case.kissing_loops);
        let rep = klmod::add_kl_stem_braces(
            &mut case.model,
            &p0,
            &case.pairs,
            &case.kissing_loops,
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
            &case.kissing_loops,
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
        let rep = klmod::add_kl_half_rigid(
            &mut case.model,
            &p0,
            &case.pairs,
            &case.kissing_loops,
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
        // sibling design's formed loop, the only template when this design has none of its own.
        let fixed = case.kl_motif.as_ref().map(|m| {
            klr::register_templates_fixed(
                &p0,
                &case.kissing_loops,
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
                case.kissing_loops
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
                &case.kissing_loops,
                klr::K_REGISTER,
                flags.kl_register_scale,
                &loop_templates,
            ),
            None => klr::KLRegisterTerm::new(
                &p0,
                &case.kissing_loops,
                crate::units::KL_TARGET_NM,
                klr::K_REGISTER,
                flags.kl_register_scale,
                klr::CLOSED_FACTOR,
                case.reference_kl.as_ref(),
                case.reference_pos.as_ref(),
            ),
        };
        if rt.len() > 0 {
            state.n_klreg = rt.len();
            case.model.terms.kl_register = Some(Box::new(rt));
        }
        // Anchors half A and restrains half B to the template's ideal spacing, not the as-built pose.
        let pt = match fixed {
            Some(info) => klr::KLPoseTerm::from_info_with(
                info,
                &case.kissing_loops,
                klr::K_POSE,
                flags.kl_pose_scale,
                true,
                &loop_templates,
            ),
            None => klr::KLPoseTerm::new(
                &p0,
                &case.kissing_loops,
                crate::units::KL_TARGET_NM,
                klr::K_POSE,
                flags.kl_pose_scale,
                klr::CLOSED_FACTOR,
                case.reference_kl.as_ref(),
                case.reference_pos.as_ref(),
                true,
            ),
        };
        if pt.len() > 0 {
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
        let sites =
            bb::bend_sites(&p0, &case.pairs, &case.kissing_loops, &case.segments, bb::NSTEP);
        if !sites.is_empty() {
            state.n_bend_balance = sites.len();
            case.model.terms.bend_balance =
                Some(Box::new(bb::BendBalanceTerm::new(sites, flags.kl_bend_balance_k, 0.0)));
        }
    }

    // ── curl ──
    if flags.curl_term {
        let js = jnc::find_junctions(&p0, &case.segments, jnc::COAXIAL_K_THETA, None);
        let t = cu::CurlTerm::new(
            &p0,
            &case.segments,
            &js,
            cu::K_CURL,
            flags.curl_scale,
            crate::units::MIN_AXIS_BP,
            cu::CURL_FD_H,
        );
        if t.len() > 0 {
            state.n_curl = t.len();
            case.model.terms.curl = Some(Box::new(t));
        }
    }

    // ── propeller ──
    if flags.propeller_term {
        let js = jnc::find_junctions(&p0, &case.segments, jnc::COAXIAL_K_THETA, None);
        let t = prp::PropellerTerm::new(
            &p0,
            &case.segments,
            &js,
            prp::K_PROPELLER,
            prp::MIN_STACK_BP,
            flags.propeller_scale,
            prp::PROPELLER_FD_H,
        );
        if t.len() > 0 {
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
        let twist_segments = if seams.is_empty() {
            case.segments.clone()
        } else {
            stk::merge_seam_segments(&case.segments, &seams)
        };
        // The band's wall carries `twist_scale` with the harmonic, so the ratio the wall
        // stiffness is derived from survives a rescale of the term.
        let band = flags.twist_band.then(|| twm::TwistBand {
            k_wall: twm::K_TWIST_WALL * flags.twist_scale,
            ..twm::TwistBand::deposits()
        });
        let t = twm::TwistTerm::with_axis(
            &p0,
            &twist_segments,
            k * flags.twist_scale,
            &excl,
            twm::MIN_STACK_BP,
            1.0,
            flags.twist_under_penalty,
            flags.twist_axis,
            band,
        );
        if t.len() > 0 {
            state.n_twist = t.len();
            state.twist_band = t.band;
            state.twist_band_built = t.outside_band(&p0);
            case.model.terms.twist = Some(t);
        }
    }

    // ── curvature ──
    if flags.curvature_wall {
        // A window over an unformed loop measures a splayed pair, not a duplex.
        let excl = unformed_kl_pairs(case, &p0);
        let (segs, n_cut) = curvature_family_segments(case, flags, &seams, &p0, &excl);
        state.n_register_cuts = n_cut;
        let t = cvm::CurvatureTerm::new(
            p0.len(),
            &segs,
            &excl,
            cvm::MIN_CURV_BP,
            1.0,
            &p0,
            flags.curvature_scale,
        );
        state.curvature_stacks_bp = {
            let mut v: Vec<usize> = segs.iter().map(Vec::len).collect();
            v.sort_unstable_by(|a, b| b.cmp(a));
            v
        };
        if t.len() > 0 {
            state.n_curvature = t.len();
            state.curvature_built = t.exceedances(&p0);
            state.curvature_exempt = t.exempt.clone();
            case.model.terms.curvature = Some(t);
        }
    }

    // ── axis bend ──
    if flags.axis_bend {
        let excl = unformed_kl_pairs(case, &p0);
        let (segs, n_cut) = curvature_family_segments(case, flags, &seams, &p0, &excl);
        state.n_register_cuts = n_cut;
        let t = abm::AxisBendTerm::new(p0.len(), &segs, &excl, 1.0, &p0);
        if !t.is_empty() {
            state.n_axis_bend = t.len();
            state.axis_bend_max_rest_deg = t.max_rest_deg();
            state.axis_bend_dropped = t.dropped.clone();
            state.axis_bend_cond_built = t.conditioning(&p0);
            case.model.terms.axis_bend = Some(t);
        }
    }

    // Rest angle comes from the design's own already-formed loops; skipped when none exist.
    if flags.kl_coaxial {
        let specs: Vec<cx::KlSpec> =
            case.kissing_loops.iter().map(|k| cx::KlSpec { pairs: k.pairs.clone() }).collect();
        let bp = klmod::bulge_pairs(&p0, &case.pairs, klmod::NONCANONICAL_PAIR_TOL_NM);
        let (t, info) = cx::kl_coaxial_term(
            &p0,
            &case.pairs,
            &specs,
            &bp,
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
        let js = jnc::find_junctions(&p0, &case.segments, jnc::COAXIAL_K_THETA, None);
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
        let t = cx::CrossoverAngle::new(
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
        state.n_crossover = t.len();
        case.model.terms.crossover = Some(Box::new(t));
    }

    // ── volumetric helix exclusion ──
    if flags.capsules {
        // Same pseudo-segments as the other attach site, grouped by coaxial chain with same-chain pairs dropped.
        let kl_pairs: Vec<Vec<(usize, usize)>> =
            case.kissing_loops.iter().map(|k| k.pairs.clone()).collect();
        let pseudo = cap::segments_with_closable_loops(&case.segments, &kl_pairs, flags.min_bp);
        let (chains, _unstacked) =
            cst::coax_chains(&p0, &case.segments, &case.kissing_loops, true, true);
        let radius = flags.capsule_radius_nm.unwrap_or(cap::HELIX_RADIUS_NM);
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
        state.n_motif_envelope = motifs.len();
        // `k_rep` reaches the capsule term as its cylinder stiffness — the
        // only route by which the default touches the solved energy.
        let build = |groups| {
            cap::CapsuleContact::with_motifs(
                &p0,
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
                &motifs,
            )
        };
        // Groups are keyed to the capsule list, so build once ungrouped first to get it.
        let ungrouped = build(None);
        let groups = cap::capsule_groups(&ungrouped.data, &pseudo, &chains);
        let t = build(Some(groups));
        state.n_capsule_pairs = t.data.pairs.len();
        state.motif_capsule_caps = t.motif_caps.clone();
        state.n_motif_capsule_nt = t.n_motif_nt;
        state.n_motif_capsule_pairs = t.n_motif_pairs;
        case.model.terms.capsule = Some(Box::new(t));
    }

    Ok(())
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

/// `np.isclose(a, b, rtol=r)` with `atol = 0`: relative-only comparison.
fn close_rel(a: f64, b: f64, rtol: f64) -> bool {
    (a - b).abs() <= rtol * b.abs()
}

/// Append plain stretch edges to a model, keeping `max_dev` the same length.
///
/// New edges are uncapped (`np.inf`), so a brace is purely harmonic and cannot yield.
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
    /// Final energy.
    pub energy: f64,
    /// Iterations taken.
    pub n_iter: usize,
    /// Infinity norm of the final gradient.
    pub grad_norm: f64,
    /// The minimiser's own success flag.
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
    /// The relaxed coordinates.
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

/// `fold(case, route="plain")`: the only route - one deterministic relax from the built geometry.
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

/// [`fold_plain`] with an observer, for progress reporting and cancellation.
///
/// The model assembly step runs first and is not observable.
///
/// `start_from` replaces the geometry the relaxation STARTS at, and nothing else. Every
/// rest length, edge class, segment, cage and reference in `case` was derived from the
/// design file by [`crate::model::build::build_case`] and is left exactly as assembled,
/// so two runs of one design differing only in `start_from` minimise the SAME energy
/// function and their energies are comparable. Deriving rests from the supplied
/// coordinates instead would make every such comparison meaningless, which is why the
/// two are kept apart here and asserted in the tests.
///
/// # Errors
///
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
        if flags.rigid_seed || flags.rigid_stage || flags.dom_bend {
            return Err(crate::Error::Inconsistent(
                "start_from with rigid_seed, rigid_stage or dom_bend supplies a starting \
                 geometry and computes another one: the pre-solve overwrites what was \
                 supplied, so one of the two is discarded and the report names a start the \
                 relax did not use. Pick one"
                    .into(),
            ));
        }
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

    // ── rigid-body seed ──
    // Ahead of every continuation, so each ramp stage starts from the seeded pose rather
    // than re-deriving one. The reduced solve runs on a copy of the model at the
    // assembled stiffness and returns coordinates only: no rest is recomputed from the
    // seeded pose, and `case.model` is what the ramps and the final relax see.
    if flags.rigid_seed {
        let (seeded, rep) = crate::solve::rigid::seed_positions(
            &mut case.model,
            &case.pairs,
            &p0,
            flags.min_bp,
            flags.rigid_seed_merge_stacked,
            flags.rigid_seed_maxiter,
        );
        start = seeded;
        state.rigid_seed = Some(rep);
    }

    // ── staged rigid-body drive ──
    // Same place in the pipeline as the seed, and refused together with it at config
    // load. The domains and the pose partition come from the design's own topology, and
    // the cage edges are the ones the stiffness continuation below also scales - one
    // restraint, two schedules, never a second cage.
    if flags.rigid_stage {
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
            &p0,
            flags.min_bp,
            flags.rigid_seed_merge_stacked,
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
    // The same place in the pipeline as the seed and the staged drive, and refused
    // together with either at config load. Stacks and domains come from ONE list -
    // helix_segments at min_bp, then domain_groups over that list - so a group index names
    // the helix it is applied to.
    if flags.dom_bend {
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
        // One rigid body per assembled copy, on top of its domains. The copies are laid
        // down contiguously, so a copy's nucleotides are one block of the index range.
        // Empty without an assembly, which leaves the drive exactly as it was.
        let copies: Vec<Vec<usize>> = match &case.assembly {
            Some(a) if flags.dom_bend_copy_domain && a.copies > 1 => {
                (0..a.copies).map(|k| (k * a.copy_nt..(k + 1) * a.copy_nt).collect()).collect()
            }
            _ => Vec::new(),
        };
        let (driven, rep) = crate::solve::dombend::dombend_positions(
            &mut case.model,
            &segs,
            &groups,
            &p0,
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
        )?;
        // The drive ran on a copy, so the relax below must see exactly the stiffnesses the
        // assembly wrote. Asserted rather than trusted: a scaled cage surviving the handoff
        // would make every metric after it describe a different model.
        assert!(
            rep.cage_k_drift == 0.0,
            "dom_bend changed the fold's own cage stiffness by {:.3e} pN/nm",
            rep.cage_k_drift
        );
        start = driven;
        state.dom_bend = Some(rep);
    }

    // ── bending polish ──
    // Between the reduced pre-solves and every continuation, and independent of all three
    // of them: upstream runs this hand-off whether or not a reduced pre-solve preceded it.
    // The stacks are the same list the drive's bodies come from, and each keeps its own six
    // rigid parameters here, so the stage relaxes junction and linker strain the drive's
    // shared domain parameters hold fixed.
    if flags.bend_polish {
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

    // Report and plan are held apart, not as one pair: the stage loop writes the report
    // while it reads the plan's edge list.
    let cage_plan =
        flags.kl_cage_ramp.then(|| cageramp::plan(case, cageramp::CAGE_RAMP_TRIGGER_NM));
    let mut ramp_report =
        cage_plan.as_ref().map(|p| cageramp::RampReport::new(p, cageramp::CAGE_RAMP_TRIGGER_NM));
    // The second continuation over the same stages: a retargeted duplex rest walks from
    // its built length to the A-form ideal. Empty unless `duplex_rest_source = "aform"`
    // moved a rest by more than the rung band, which is why the `"built"` arm reaches
    // the stage loop with exactly the state it had before this continuation existed.
    let rest = cageramp::rest_plan(case, &state.motif_brace.from_built);
    let cage_runs = cage_plan.as_ref().is_some_and(cageramp::RampPlan::runs);
    let cage_edges: &[usize] = cage_plan.as_ref().map_or(&[], |p| p.edges.as_slice());
    let mut rest_report = rest.runs().then(|| cageramp::RestReport {
        n_edges: rest.edges.len(),
        max_move_nm: rest.max_move_nm,
        fractions: Vec::new(),
        with_cage: cage_runs,
        stages: Vec::new(),
    });
    if cage_runs || rest.runs() {
        // Stiffness is scaled and restored by copy, never divided back, so the final
        // stage runs on exactly the assembled values.
        let k0: Vec<f64> = if cage_runs {
            cage_edges.iter().map(|&i| case.model.stretch.k_edge[i]).collect()
        } else {
            Vec::new()
        };
        let stage_opt = Options {
            maxiter: cageramp::CAGE_RAMP_STAGE_MAXITER,
            maxfun: cageramp::CAGE_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        // Two independent schedules with their own stage counts, run over the union of
        // their stages: a schedule that has run out simply stops moving, and neither
        // indexes the other's length. They happen to be the same length today, which is
        // exactly the coincidence a shared index would hide.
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
    // The wall is stiff enough that a design needing global reorganisation cannot do it
    // with the wall already rigid: measured, one panel design put 100% of iteration 0's
    // |g|_inf into the curvature term and exited after 4 iterations at its built
    // coordinates. Soften by three decades, reorganise, restore. Restored by copy from
    // the constant, never divided back, so the final relax runs on the assembled value.
    let mut curv_ramp: Vec<cvm::CurvRampStage> = Vec::new();
    if case.model.terms.curvature.is_some() {
        let stage_opt = Options {
            maxiter: cvm::CURV_RAMP_STAGE_MAXITER,
            maxfun: cvm::CURV_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        for &scale in &cvm::CURV_RAMP_STAGES {
            if let Some(t) = case.model.terms.curvature.as_mut() {
                t.e_ceil = cvm::CURV_WALL_CEIL_PN_NM * scale;
            }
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
    // Same argument as the wall's, on the same observable: a harmonic calibrated to
    // dsRNA's persistence length cannot be reorganised against, so soften it by three
    // decades, let the structure travel, and restore. Restored by copy from the
    // assembled stiffness, never divided back, so the final relax runs on the
    // calibrated constant.
    let mut axis_ramp: Vec<abm::AxisBendRampStage> = Vec::new();
    if let Some(k_full) = case.model.terms.axis_bend.as_ref().map(|t| t.k) {
        let stage_opt = Options {
            maxiter: abm::AXIS_BEND_RAMP_STAGE_MAXITER,
            maxfun: abm::AXIS_BEND_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        for &scale in &abm::AXIS_BEND_RAMP_STAGES {
            set_axis_bend_k(case, k_full * scale);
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
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                }
                Err(e) => {
                    set_axis_bend_k(case, k_full);
                    return Err(e);
                }
            }
        }
        set_axis_bend_k(case, k_full);
    }
    let axis_ramp_ran = !axis_ramp.is_empty();
    state.axis_bend_ramp = axis_ramp;

    // ── twist band continuation ──
    // The band is narrowed onto the structure, not faded in: a stage at full width bands
    // nothing reachable, and each halving finds no step more than its own half-width
    // outside. Restored by copy from the assembled band, never widened back, so the final
    // relax runs on the deposit edges.
    let mut band_ramp: Vec<twm::TwistBandRampStage> = Vec::new();
    if let Some(band_full) = case.model.terms.twist.as_ref().and_then(|t| t.band) {
        let stage_opt = Options {
            maxiter: twm::TWIST_BAND_RAMP_STAGE_MAXITER,
            maxfun: twm::TWIST_BAND_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        for &scale in &twm::TWIST_BAND_RAMP_WIDTHS {
            set_twist_band_width(case, &band_full, scale);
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
    // After a ramp the record's starting values are the built geometry's under the full
    // stiffness, so `grad_ratio` measures the whole solve, not the last stage. Every
    // continuation is listed: a ratio whose denominator depended on which of them ran
    // would not be comparable across flag settings, which is what it is read for.
    if ramp_report.as_ref().is_some_and(cageramp::RampReport::ran)
        || rest_report.is_some()
        || curv_ramp_ran
        || axis_ramp_ran
        || band_ramp_ran
        || state.rigid_seed.is_some()
        || state.rigid_stage.is_some()
        || state.dom_bend.is_some()
        || state.bend_polish.is_some()
    {
        let eg0 = case.model.energy_gradient_full(&p0, false, false);
        r.energy0 = eg0.energy;
        r.grad_norm0 = eg0.grad_inf();
        r.stalled = r.stall_by_ratio();
    }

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

/// End both continuations: cage stiffness back to its assembled values, retargeted
/// duplex rests at the ideal exactly.
///
/// Called on every exit from the stage loop, including the error and cancel paths, so a
/// case handed back to a caller never carries a staged value.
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

/// Put the axis-bend term's stiffness at `k`.
///
/// Every exit from the stage loop calls this with the assembled value, including the
/// error and cancel paths, so a case handed back to a caller never carries a staged
/// stiffness.
/// Widen the twist band to `scale` times its assembled half-widths, wall stiffness
/// untouched. `scale = 1.0` writes the assembled edges back exactly rather than dividing
/// a widened pair back down.
fn set_twist_band_width(case: &mut RelaxationCase, full: &twm::TwistBand, scale: f64) {
    if let Some(b) = case.model.terms.twist.as_mut().and_then(|t| t.band.as_mut()) {
        b.under = full.under * scale;
        b.over = full.over * scale;
    }
}

fn set_axis_bend_k(case: &mut RelaxationCase, k: f64) {
    if let Some(t) = case.model.terms.axis_bend.as_mut() {
        t.k = k;
    }
}

/// Put the ramp's edges back at the stiffness they were assembled with.
fn restore_stiffness(model: &mut crate::solve::ElasticModel, edges: &[usize], k0: &[f64]) {
    for (j, &i) in edges.iter().enumerate() {
        model.stretch.k_edge[i] = k0[j];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_plain_routes_truss_scale_is_the_default_not_one() {
        // `fold`'s None resolves to K_STACK_SCALE_DEFAULT, which is what reaches
        // build_solve_model — NOT the staged route's 1.0.
        assert!((K_STACK_SCALE_DEFAULT - 0.25).abs() < 1e-15);
        assert!((K_STACK_SCALE_DEFAULT - crate::units::K_STACK_SCALE).abs() < 1e-15);
        assert!((crate::units::K_STACK_SCALE_LEGACY - 1.0 / 30.0).abs() < 1e-15);
        assert!((Flags::default().k_stack_scale - K_STACK_SCALE_DEFAULT).abs() < 1e-15);
        assert!((K_STACK_SCALE_STAGED - 1.0).abs() < f64::EPSILON);
    }

    #[test]
    fn is_close_matches_numpys_relative_only_semantics() {
        // rtol-only: atol is 0, and the asymmetry (rtol multiplies |b|, not |a|) is real.
        assert!(close_rel(459.5, 459.5, 0.02));
        assert!(close_rel(919.0 * 1.01, 919.0, 0.02));
        assert!(!close_rel(919.0 * 1.03, 919.0, 0.02));
        assert!(!close_rel(459.5, crate::units::K_STACK, 0.05));
    }
}
