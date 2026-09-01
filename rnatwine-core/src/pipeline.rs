//! The adopted model assembly and the deterministic fold driver.
//!
//! # The object that is solved
//!
//! [`build_solve_model`] mutates `case.model` (an `ElasticModel`) in place and
//! returns nothing. The plain fold route relaxes `case.model`, not the return
//! value of this function. `ContactTerm` and `ChiralityTerm` are not attached
//! here: `ContactTerm` does not implement the term trait, and `CapsuleContact`
//! is the only steric term in scope.
//!
//! # Attachment is idempotent
//!
//! Several blocks append edges to `case.model`. Calling the builder twice on
//! one case would double-restrain it, so each edge-appending block is guarded
//! by a flag recorded in [`crate::solve::ElasticModel::built`].
//!
//! # Ordering constraints
//!
//! 1. Seam braces must run before the two rescales: `add_seam_braces` defaults
//!    `k_brace` to `max(existing k_edge)` (the rung stiffness `K_STACK`), and
//!    the `k_stack_scale` rescale matches on that value and scales braces with
//!    the truss. Running braces after leaves them 30x too stiff.
//! 2. `kl_half_rigid` must run before any force-capped term creates `max_dev`,
//!    or appending edges afterward leaves that array short.
//! 3. `k_diagonal_bend`'s selector must match both build-time values: the
//!    builder emits `K_DIAGONAL_BEND_SOFT` by default, so a selector keyed
//!    only on the unsoftened `K_DIAGONAL_BEND` finds nothing and no-ops.

use crate::analysis::report;
use crate::config::Flags;
use crate::error::Result;
use crate::geom::Positions;
use crate::model::build::{self as bld, RelaxationCase};
use crate::model::{kissing_loop as klmod, kl_diag as kld, stacking as stk};
use crate::solve::elastic::RelaxResult;
use crate::solve::lbfgs::Options;
use crate::solve::{
    bendbalance as bb, capsule as cap, coaxstack as cst, crossover as cx, curl as cu,
    junction as jnc, klformed as kfm, klregister as klr, propeller as prp, twist as twm,
};

/// Truss rescale applied on the plain route when the caller leaves it unset.
pub const K_STACK_SCALE_DEFAULT: f64 = 1.0 / 30.0;

/// Truss rescale on the staged route.
pub const K_STACK_SCALE_STAGED: f64 = 1.0;

/// Idempotence flags and per-term counters for the adopted model assembly.
///
/// The caller owns this record and passes it in: the elastic model belongs to
/// another track and must not widen its struct, and an explicit parameter
/// means a caller cannot silently re-assemble onto a fresh record and
/// double-restrain the model. Several assembly blocks append edges, so
/// re-running the builder on one case without reusing its state would
/// double-restrain it.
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
    /// Records held by the KL coaxial term.
    pub n_kl_coax: usize,
    /// Records held by the crossover-angle term.
    pub n_crossover: usize,
    /// Capsule pairs after same-chain exclusion.
    pub n_capsule_pairs: usize,
    /// The formed-pose relaxation's report and the weld retarget's, when
    /// `kl_formed_rest` ran.
    ///
    /// Check `PoseReport::converged` before trusting the fold: a capped pose
    /// is not the formed geometry, so the retargeted welds do not rest on
    /// formed geometry either.
    pub kl_formed_rest: Option<(kfm::PoseReport, kfm::WeldReport)>,
    /// What the KL-diagonal boost delivered, when it ran.
    ///
    /// Carries the stiffness read back off the model, not the constant that
    /// was requested.
    pub kl_diag: Option<kld::DiagReport>,
}

/// Segment list for the seam-brace finder, rebuilt at the seam floor.
///
/// `seam_braces` skips any pair already inside a segment, so it must be given
/// the strict helix segmentation ([`bld::SEAM_SEGMENT_MIN_BP`]), not
/// `case.segments` ([`bld::SEGMENT_MIN_BP`], which exists so the solver gets a
/// body for every paired run) — at the solver's floor every seam candidate is
/// already in a segment and the braces vanish.
#[must_use]
pub fn seam_segments(case: &RelaxationCase) -> Vec<Vec<(usize, usize)>> {
    crate::solve::rigid::helix_segments(&case.pairs, bld::SEAM_SEGMENT_MIN_BP)
}

/// Base pairs of every kissing loop that is not closed at the built geometry.
///
/// Terms whose rests come from built geometry must exclude these: welding a
/// step that touches an unformed loop at its splayed as-built length keeps a
/// hinged clasp from closing.
#[must_use]
pub fn unformed_kl_pairs(case: &RelaxationCase, pos: &Positions) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for kl in &case.kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let worst = kl
            .pairs
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0f64, f64::max);
        if worst > 2.0 * crate::units::KL_TARGET_NM {
            out.extend(kl.pairs.iter().copied());
        }
    }
    out
}

/// Base pairs of every open kissing loop, as `build_case` judged openness.
///
/// Distinct from [`unformed_kl_pairs`]: the two "not closed" predicates differ
/// and must not be conflated.
#[must_use]
pub fn open_kl_pairs(case: &RelaxationCase) -> Vec<(usize, usize)> {
    case.open_loops
        .iter()
        .flat_map(|k| k.pairs.iter().copied())
        .collect()
}

/// Attach every adopted physical term to `case.model`, in place.
///
/// Mutates `case.model` and returns nothing; see the module docs for why the
/// return value is not the solved object.
///
/// # Errors
///
/// Propagates [`crate::Error::Inconsistent`] from the coaxial-restraint
/// builder, and from the truss rescale when its selector matches nothing at
/// either the unscaled or the scaled value.
#[allow(clippy::too_many_lines)]
pub fn build_solve_model(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
) -> Result<()> {
    // Built coordinates, bound unconditionally: several blocks below need
    // them, and reading them only inside one gated block would make later
    // blocks depend on that block having run.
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

    // ── seam braces ──
    //
    // Must run before both rescales: `add_seam_braces` defaults `k_brace` to
    // `max(existing k_edge)`, which at this point is the rung stiffness
    // `K_STACK`. The `k_stack_scale` block below matches on that value and
    // rescales the braces along with the truss, so a seam brace ends up at
    // `K_STACK * k_stack_scale` rather than at the unscaled value.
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
        append_struts(&mut case.model, &s.edges, &s.rest, &s.k);
        state.seam_braced = true;
        state.n_seam = s.edges.len();
    }

    // ── A:A bulge rungs, and the two rest-length retargets ──
    // Bulge rungs come BEFORE the rest corrections, which read the edge list.
    if flags.bulge_pairs && !state.bulge_paired {
        // At the unscaled `K_STACK`: a bulge rung is a base pair and must not
        // be softer than one, and the `k_stack_scale` selector below matches
        // on that value, so a bulge rung built pre-scaled would be invisible
        // to it.
        let (n_bulge, _bg) =
            klmod::add_bulge_pairs(&mut case.model, &p0, &case.pairs, crate::units::K_STACK);
        if flags.bulge_rest {
            // Runs from the KL units, not per-bulge windows: within a run the
            // two leading steps are distinguishable by position and the
            // library assigns them different lengths.
            let runs = klmod::kl_unit_runs(&p0, &case.pairs, &case.kissing_loops);
            let recs = klmod::correct_bulge_rest(&mut case.model, &runs);
            state.n_bulge_rest = recs.len();
        }
        if flags.crossover_rest {
            let recs = bld::correct_crossover_rest(&mut case.model, &case.pairs);
            state.n_crossover_rest = recs.len();
        }
        state.bulge_paired = true;
        state.n_bulge = n_bulge;
    }

    // ── KL stem braces ──
    if flags.kl_stem_braces && !state.kl_stem_braced {
        let tmpl = klmod::kl_stem_template(&p0, &case.pairs, &case.kissing_loops);
        let n = klmod::add_kl_stem_braces(
            &mut case.model,
            &p0,
            &case.pairs,
            &case.kissing_loops,
            flags.kl_stem_k.unwrap_or(klmod::KL_STEM_K),
            tmpl,
            flags.brace_long_scale,
        );
        state.kl_stem_braced = true;
        state.n_kl_stem = n;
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
        );
        state.kl_fixtured = true;
        state.n_kl_fixture = rep.n_edges;
        state.n_kl_flank_released = rep.n_flank_released;
    }

    // ── intra-half rigid cages ──
    // Must run before any force-capped term creates `max_dev` (none does on
    // this path); gated only by the flag, not by an assembly-state guard.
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
        );
        state.n_kl_half = rep.n_edges;
        state.n_kl_half_flank_released = rep.n_flank_released;
    }

    // ── the two match-by-value rescales ──
    // Applied by rescaling edges already at the build-time value, never by
    // rebuilding, so the value reaches the model the caller already holds.
    if let Some(kdb) = flags.k_diagonal_bend {
        // Match either build-time value: the builder emits
        // K_DIAGONAL_BEND_SOFT by default, so a selector keyed only on the
        // unsoftened value finds nothing and the override silently no-ops.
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
            // Idempotent: a second call legitimately finds nothing at the
            // unscaled value. Guard on the recorded scale, not on edge
            // counts, and error only if the model has neither scaled nor
            // unscaled truss edges, which means the selector itself is wrong.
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
        // `reference_kl`/`reference_pos` come from a sibling design and are the
        // ONLY template available when this design has no formed loop of its own.
        // Without them the term is EMPTY on exactly those designs, so their loops
        // close on rung DISTANCE at the wrong orientation.
        let rt = klr::KLRegisterTerm::new(
            &p0,
            &case.kissing_loops,
            crate::units::KL_TARGET_NM,
            klr::K_REGISTER,
            flags.kl_register_scale,
            klr::CLOSED_FACTOR,
            case.reference_kl.as_ref(),
            case.reference_pos.as_ref(),
        );
        if rt.len() > 0 {
            state.n_klreg = rt.len();
            case.model.terms.kl_register = Some(Box::new(rt));
        }
        // Half-to-half pose at the ideal spacing, not the as-built one. The
        // register term's whole-unit fit absorbs a wrong relative pose into
        // its own rigid-body degrees of freedom and under-reports the defect;
        // this anchors on half A and restrains half B to the template.
        let pt = klr::KLPoseTerm::new(
            &p0,
            &case.kissing_loops,
            crate::units::KL_TARGET_NM,
            klr::K_POSE,
            flags.kl_pose_scale,
            klr::CLOSED_FACTOR,
            case.reference_kl.as_ref(),
            case.reference_pos.as_ref(),
            true,
        );
        if pt.len() > 0 {
            state.n_klpose = pt.len();
            case.model.terms.kl_pose = Some(Box::new(pt));
        }
    }

    // ── rest the loop-to-stem welds on a formed pose ──
    //
    // Must run after every term that adds edges (fixture, half_rigid,
    // stem_braces): it mutates `rest_len` on the loop-to-stem welds only, so
    // running it earlier would miss the welds those terms create. Must not be
    // nested inside another flag's block, or the term is never built while
    // the flag reads as on.
    //
    // Idempotent by construction: the new rest is read from a pose derived
    // from the built coordinates and does not depend on the current rests, so
    // no assembly-state guard is needed.
    if flags.kl_formed_rest {
        let (pose, weld) = kfm::apply_formed_rest(
            &mut case.model,
            &p0,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
        );
        // A capped pose is not the formed geometry; callers must check
        // `PoseReport::converged` before treating this as a formed-geometry
        // rest rather than reading a capped pose as one.
        state.kl_formed_rest = Some((pose, weld));
    }

    // ── the x4 KL-diagonal stiffness boost ──
    //
    // Runs at the end of the KL work: the two rescales above match edges by
    // value, and `K_KL_PHYSICAL` collides with one of those match values.
    // Applying the multiplier during construction would make the edges arrive
    // an order of magnitude lower than asked for.
    //
    // The delivered stiffness is read back off the model into the report
    // rather than computed as `K_KL_PHYSICAL * scale`, the standing rule for a
    // stiffness arm on this project.
    if let Some(scale) = flags.kl_diag_scale {
        if (scale - 1.0).abs() > f64::EPSILON {
            let rep = kld::boost_kl_diagonals(&mut case.model, &case.kissing_loops, scale);
            state.kl_diag = Some(rep);
        }
    }

    // ── bend balance across each rigid KL ──
    // Must sit at top level, not inside another flag's block, or the flag is
    // accepted while the term is never built.
    if flags.kl_bend_balance {
        let sites = bb::bend_sites(
            &p0,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
            bb::NSTEP,
        );
        if !sites.is_empty() {
            state.n_bend_balance = sites.len();
            case.model.terms.bend_balance = Some(Box::new(bb::BendBalanceTerm::new(
                sites,
                flags.kl_bend_balance_k,
                0.0,
            )));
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
        let t = twm::TwistTerm::new(
            &p0,
            &case.segments,
            twm::K_TWIST * flags.twist_scale,
            &excl,
            twm::MIN_STACK_BP,
            1.0,
            flags.twist_under_penalty,
        );
        if t.len() > 0 {
            state.n_twist = t.len();
            case.model.terms.twist = Some(Box::new(t));
        }
    }

    // ── KL coaxial alignment ──
    // The rest angle is measured from the design's own already-formed loops,
    // so it adds ~0 energy where the input is already right. Skipped when a
    // design has no formed loop to calibrate from.
    if flags.kl_coaxial {
        let specs: Vec<cx::KlSpec> = case
            .kissing_loops
            .iter()
            .map(|k| cx::KlSpec {
                pairs: k.pairs.clone(),
            })
            .collect();
        let bp = klmod::bulge_pairs(&p0, &case.pairs, klmod::NONCANONICAL_PAIR_TOL_NM);
        let (t, info) = cx::kl_coaxial_term(
            &p0,
            &case.pairs,
            &specs,
            &bp,
            cx::KL_COAX_K,
            cx::KL_COAX_CAP_KCAL,
            flags.kl_coaxial_scale,
            flags.kl_coaxial_n_stem,
            crate::units::KL_TARGET_NM,
        );
        state.n_kl_coax = info.n_recs;
        case.model.terms.kl_coax = t.map(|x| Box::new(x) as Box<dyn crate::solve::Term>);
    }

    // ── the natural crossover angle ──
    // Not zero at the built geometry, by design: it injects the stored
    // tension of the forced-parallel lattice.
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
            cx::CROSSOVER_CAP_KCAL,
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
        // The SAME pseudo-segments as the other attach site: a KL's nucleotides are
        // unpaired in the input, so without this a travelling clasp has no exclusion
        // volume. Grouping is by COAXIAL CHAIN, with same-chain pairs dropped.
        let kl_pairs: Vec<Vec<(usize, usize)>> =
            case.kissing_loops.iter().map(|k| k.pairs.clone()).collect();
        let pseudo = cap::segments_with_closable_loops(&case.segments, &kl_pairs, flags.min_bp);
        let (chains, _unstacked) =
            cst::coax_chains(&p0, &case.segments, &case.kissing_loops, true, true);
        let radius = flags.capsule_radius_nm.unwrap_or(cap::HELIX_RADIUS_NM);
        // `k_rep` reaches the capsule term as its cylinder stiffness — the
        // only route by which the default touches the solved energy.
        let build = |groups| {
            cap::CapsuleContact::new(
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
            )
        };
        // Groups are keyed to the capsule list, so they must be derived from
        // the same data the term will hold: build once ungrouped to get that
        // list, since this crate keeps the term free of the case type.
        let ungrouped = build(None);
        let groups = cap::capsule_groups(&ungrouped.data, &pseudo, &chains);
        let t = build(Some(groups));
        state.n_capsule_pairs = t.data.pairs.len();
        case.model.terms.capsule = Some(Box::new(t));
    }

    Ok(())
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
}

/// `fold(case, route="plain")`: one deterministic relax from the built geometry.
///
/// This is the only route: there is no `route` parameter to get wrong.
///
/// The sequence is: resolve `k_stack_scale`'s sentinel, assemble the model, then
/// relax `case.model` (not the assembly's return value) from `case.pos_built` at
/// `plain_maxiter`.
///
/// # Errors
///
/// Propagates from [`build_solve_model`] and from the relaxation.
pub fn fold_plain(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
) -> Result<FoldResult> {
    match fold_plain_observed(case, flags, state, &mut crate::solve::lbfgs::NoObserver)? {
        FoldOutcome::Completed(f) => Ok(*f),
        FoldOutcome::Cancelled { .. } => {
            unreachable!("NoObserver cannot cancel; see lbfgs::Outcome")
        }
    }
}

/// What [`fold_plain_observed`] returns.
///
/// A cancelled fold carries no [`FoldResult`] — see
/// [`crate::solve::elastic::RelaxOutcome`].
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

/// [`fold_plain`] with an observer, for a GUI's progress readout and cancel
/// button.
///
/// The model assembly runs first and is **not** observable: it is construction,
/// not iteration.
///
/// # Errors
///
/// As [`fold_plain`].
pub fn fold_plain_observed<O>(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
    obs: &mut O,
) -> Result<FoldOutcome>
where
    O: crate::solve::lbfgs::Observer + ?Sized,
{
    // Idempotent: a caller that already assembled (to inspect the counters, say)
    // passes the same `state` back and every block short-circuits.
    build_solve_model(case, flags, state)?;

    let p0 = case.pos_built.clone();
    let opt = Options {
        maxiter: flags.plain_maxiter,
        maxfun: flags.plain_maxiter * 2,
        ..Options::default()
    };
    let r = match crate::solve::elastic::relax_observed(
        &mut case.model,
        Some(&p0),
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
    })))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_plain_routes_truss_scale_is_the_default_not_one() {
        // `fold`'s None resolves to K_STACK_SCALE_DEFAULT, which is what reaches
        // build_solve_model — NOT the staged route's 1.0.
        assert!((K_STACK_SCALE_DEFAULT - 1.0 / 30.0).abs() < 1e-15);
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
