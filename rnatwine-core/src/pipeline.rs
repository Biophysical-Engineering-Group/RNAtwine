//! The adopted model assembly and the deterministic fold driver.
//!
//! Python: the in-scope subset of `pipeline.py` — `build_solve_model`'s 41
//! adopted flags, and `fold(case, route="plain")`.
//!
//! # The object that is solved
//!
//! `build_solve_model` returns a `BendableModel`, and the plain route **does not
//! relax it**: it relaxes `case.model`, the underlying `ElasticModel`. Python's
//! own comment at that line says so ("RELAX `case.model`, NOT
//! build_solve_model's RETURN VALUE"), and the two carry different term sets —
//! `ContactTerm` and `ChiralityTerm` attach only to the return value.
//!
//! So [`build_solve_model`] here returns nothing. Everything it does, it does to
//! `case.model`, and the two bendable-only terms are absent by construction:
//! `ContactTerm` does not implement the term trait and there is no slot for it
//! (PORT_LOG.md, Phase 0). `CapsuleContact` is the only steric term in scope.
//!
//! # Attachment is idempotent, and every guard is deliberate
//!
//! Several blocks APPEND edges to `case.model`. Calling the builder twice on one
//! case would silently double-restrain it (measured: 448 -> 453 edges on the plus2
//! design), so each edge-appending block is guarded by a flag recorded on the
//! model. Python guards with `getattr(model, "_x_added", False)`; the flags live
//! in [`crate::solve::ElasticModel::built`] here.
//!
//! # Ordering constraints, each from a recorded failure
//!
//! 1. **Seam braces must run BEFORE the two rescales**, not after.
//!    `add_seam_braces` defaults `k_brace` to `max(existing k_edge)` — at that
//!    point the rung stiffness `K_STACK` — and the `k_stack_scale` rescale then
//!    matches on that value and scales the braces down with the truss. Running
//!    them after leaves every brace 30x too stiff. Caught by measurement, not by
//!    reading: see the ordering note at the block itself.
//! 2. **`kl_half_rigid` must run BEFORE any force-capped term** creates
//!    `max_dev`, or appending edges after leaves that array short. No adopted term
//!    creates `max_dev`, so this is latent here.
//! 3. **The twist term's repeat retarget must follow the twist term.** Out of
//!    scope (`bp_per_turn`), so not reproduced.
//! 4. **`k_diagonal_bend`'s selector must match BOTH build-time values.** The
//!    builder emits `K_DIAGONAL_BEND_SOFT` by default, so a selector keyed only on
//!    the unsoftened `K_DIAGONAL_BEND` would find nothing and the override would
//!    silently no-op.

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
///
/// Python: `pipeline.K_STACK_SCALE_DEFAULT = 1.0 / 30.0`. `fold`'s own signature
/// default for `k_stack_scale` is `None`, and its plain branch resolves that to
/// this value — so this, not `None`, is what reaches `build_solve_model`
/// (ADOPTED_TERMS.md §1.1).
pub const K_STACK_SCALE_DEFAULT: f64 = 1.0 / 30.0;

/// Truss rescale on the staged route. Not on the adopted path; recorded so the
/// two are visibly different values rather than one being assumed.
pub const K_STACK_SCALE_STAGED: f64 = 1.0;

/// Idempotence flags and per-term counters for the adopted model assembly.
///
/// Python hangs these on the model as underscore attributes
/// (`model._coaxial_added`, `model._n_seam`, ...), each write wrapped in
/// `try/except AttributeError` in case the model is frozen or slotted. Here the
/// CALLER owns the record and passes it in, for two reasons: the elastic model
/// belongs to another track and this track must not widen its struct, and making
/// the state an explicit parameter means a caller cannot silently re-assemble
/// onto a fresh record and double-restrain the model. The flags are not
/// bookkeeping — several assembly blocks APPEND edges, so a second call on one
/// case would silently double-restrain it (measured: 448 -> 453 edges on the
/// plus2 design). Callers legitimately build a model, inspect it and rebuild.
///
/// The counters are what the golden references record under
/// `model.term_counters`, so they are the construction-parity assertion.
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

    /// `_kl_formed_rest`: the formed-pose relaxation's report and the weld
    /// retarget's, when `kl_formed_rest` ran.
    ///
    /// **Read `PoseReport::converged` before trusting the fold.** A capped pose is
    /// not the formed geometry, so the retargeted welds do not rest on formed
    /// geometry either — Python emits a `RuntimeWarning` there and continues.
    pub kl_formed_rest: Option<(kfm::PoseReport, kfm::WeldReport)>,
    /// `_n_kl_diag`: what the KL-diagonal boost delivered, when it ran.
    ///
    /// Carries the stiffness READ BACK off the model, not the constant that was
    /// asked for. The approved 6HBC_prog record's `diag_k = 120000.0` is this.
    pub kl_diag: Option<kld::DiagReport>,
}

/// Segment list for the SEAM BRACE finder, rebuilt at the seam floor.
///
/// Python: `pipeline._seam_segments`. `seam_braces` skips any pair already inside
/// a segment, so it must be given the strict "is this a real helix?"
/// segmentation ([`bld::SEAM_SEGMENT_MIN_BP`]), **not** `case.segments`
/// ([`bld::SEGMENT_MIN_BP`], which exists so the solver gets a body for every
/// paired run). At the solver's floor every seam candidate is already in a
/// segment and the braces vanish.
#[must_use]
pub fn seam_segments(case: &RelaxationCase) -> Vec<Vec<(usize, usize)>> {
    crate::solve::rigid::helix_segments(&case.pairs, bld::SEAM_SEGMENT_MIN_BP)
}

/// Base pairs of every kissing loop that is NOT closed at the built geometry.
///
/// Python: `pipeline._unformed_kl_pairs`. Terms whose rests come from built
/// geometry must exclude these: welding a step that touches an unformed loop at
/// its splayed as-built length is exactly the defect that kept a hinged clasp from
/// closing.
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
        // Python: `worst > 2.0 * KL_TARGET_NM`.
        if worst > 2.0 * crate::units::KL_TARGET_NM {
            out.extend(kl.pairs.iter().copied());
        }
    }
    out
}

/// Base pairs of every OPEN kissing loop, as `build_case` judged openness.
///
/// Python: `pipeline._open_kl_pairs`. Only reached by out-of-scope flags on the
/// adopted path; kept because the two "not closed" predicates are different and
/// conflating them would be a silent behaviour change.
#[must_use]
pub fn open_kl_pairs(case: &RelaxationCase) -> Vec<(usize, usize)> {
    case.open_loops
        .iter()
        .flat_map(|k| k.pairs.iter().copied())
        .collect()
}

/// Attach every adopted physical term to `case.model`, in place.
///
/// Python: `pipeline.build_solve_model`, restricted to the 41 in-scope flags.
/// Returns nothing: see the module docs on why the return value is not the solved
/// object.
///
/// # Errors
///
/// Propagates [`crate::Error::Inconsistent`] from the coaxial-restraint builder,
/// and from the truss rescale when its selector matches nothing at either the
/// unscaled or the scaled value — Python raises `RuntimeError` there, deliberately
/// rather than swallowing it, because the staged twin of that block once no-opped
/// silently while still reporting the scale in the run summary.
#[allow(clippy::too_many_lines)]
pub fn build_solve_model(
    case: &mut RelaxationCase,
    flags: &Flags,
    state: &mut AssemblyState,
) -> Result<()> {
    // Built coordinates, bound unconditionally: several blocks below need them,
    // and reading them inside the first block that happens to be enabled makes
    // every later block depend on that block running. That bit once already.
    let p0 = case.pos_built.clone();

    // ── coaxial junction restraints ──
    // IDEMPOTENT: appends edges, so a second call would double-restrain.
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
    // ORDERING — BEFORE both rescales, and this is load-bearing physics, not
    // bookkeeping. `add_seam_braces` defaults `k_brace` to `max(existing k_edge)`,
    // which at this point is the rung stiffness `K_STACK`. The `k_stack_scale`
    // block below then matches on that value and rescales the braces along with
    // the truss, so a seam brace ends up at `K_STACK * k_stack_scale` = 1e4 rather
    // than at 3e5.
    //
    // This port initially ran the braces AFTER the rescales, reasoning that
    // `k_brace = max(...)` wants the post-rescale maximum. That reasoning was
    // wrong and measurement caught it: `_n_k_stack` came out short by exactly
    // `_n_seam` on every fixture that has seam braces (5HTA 414 against Python's
    // 426 with `_n_seam` 12; the nanopore 2182 against 2185 with `_n_seam` 3; the
    // four fixtures with `_n_seam` 0 matched either way). The braces were landing
    // at 3e5 and staying there — a 30x stiffness error on exactly the edges meant
    // to be the compliant ones. Python's order is correct; keep it.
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
        // At the UNSCALED `K_STACK`, which is Python's `k_rung` default and is
        // load-bearing twice over: a bulge rung is a base pair and must not be
        // softer than one, and the `k_stack_scale` selector below matches on that
        // value — so a bulge rung built pre-scaled is invisible to it. Measured:
        // building these at the scaled stiffness put `_n_k_stack` at 152 against
        // Python's 154 on origami_base, exactly the two bulge rungs.
        let (n_bulge, _bg) =
            klmod::add_bulge_pairs(&mut case.model, &p0, &case.pairs, crate::units::K_STACK);
        if flags.bulge_rest {
            // Runs from the KL UNITS, not per-bulge windows: within a run the two
            // leading steps are distinguishable by position and the library assigns
            // them different lengths. Measured on the nanopore, real runs give 70
            // corrections and the fallback windows give 91.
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
    // Must run BEFORE any force-capped term creates `max_dev` (none does on this
    // path), and NOT guarded in Python — the flag alone gates it.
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
    // Applied by RESCALING edges already at the build-time value, never by
    // rebuilding, so the value reaches the model the caller already holds.
    if let Some(kdb) = flags.k_diagonal_bend {
        // Match EITHER build-time value: the builder emits K_DIAGONAL_BEND_SOFT by
        // default, so a selector keyed only on the unsoftened value finds nothing
        // and the override silently no-ops.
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
            // Idempotent: a second call legitimately finds nothing at the unscaled
            // value. Guard on the SCALE already recorded, not on edge counts, and
            // complain only if the model has neither scaled nor unscaled truss
            // edges — which would mean the selector itself is wrong.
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
        // HALF-TO-HALF POSE at the IDEAL spacing rather than the as-built one. The
        // register term's whole-unit fit absorbs a wrong relative pose into its own
        // rigid-body degrees of freedom and under-reports the defect by more than
        // half; this anchors on half A and restrains half B to the template.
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

    // ── rest the loop-to-stem welds on a FORMED pose ──
    //
    // AT TOP LEVEL, and AFTER every term that ADDS edges (fixture, half_rigid,
    // stem_braces) — it mutates `rest_len` on the loop-to-stem welds only, so
    // running it earlier would miss the welds those terms create. Python's own
    // note is emphatic that it must not be nested inside another flag's block:
    // the bend-balance site records that exact defect, where the term was never
    // built and the tell was byte-identical energy with the flag on and off.
    //
    // Position matches Python (`pipeline.py:1337`, between the KL register block
    // and bend balance). Idempotent by construction — the new rest is read from a
    // pose derived from the BUILT coordinates and does not depend on the current
    // rests — so no assembly-state guard is needed, and Python has none.
    // Verified: applying twice leaves `rest_len` bit-identical on all six
    // fixtures.
    if flags.kl_formed_rest {
        let (pose, weld) = kfm::apply_formed_rest(
            &mut case.model,
            &p0,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
        );
        // A CAPPED POSE IS NOT THE FORMED GEOMETRY. Python warns and continues,
        // because a caller sweeping stiffnesses may legitimately hit the cap;
        // recorded here so the caller can report it rather than read a capped pose
        // as a formed one.
        state.kl_formed_rest = Some((pose, weld));
    }

    // ── the x4 KL-diagonal stiffness boost ──
    //
    // AT THE END OF THE KL WORK, deliberately, and this ordering is load-bearing:
    // the two rescales above match edges BY VALUE, and `K_KL_PHYSICAL` (3.0e4)
    // collides with one of those match values. Applying the multiplier during
    // construction makes the edges arrive an order of magnitude LOWER than asked
    // for. This is the boost the approved 6HBC_prog fold (5/5) was produced with,
    // previously reachable only as `DIAG = 4.0` inside
    // `scripts/series_revised.py` — which is why the batch runner could not
    // reproduce that result from any config file.
    //
    // The delivered stiffness is READ BACK off the model into the report rather
    // than computed as `K_KL_PHYSICAL * scale`, which is the standing rule for a
    // stiffness arm on this project. The approved record's `diag_k = 120000.0` is
    // that read-back value.
    if let Some(scale) = flags.kl_diag_scale {
        if (scale - 1.0).abs() > f64::EPSILON {
            let rep = kld::boost_kl_diagonals(&mut case.model, &case.kissing_loops, scale);
            state.kl_diag = Some(rep);
        }
    }

    // ── bend balance across each rigid KL ──
    // AT TOP LEVEL. A first version of this block sat inside `if chain_term:`,
    // which defaults off, so the flag was accepted and the term never built — the
    // tell was byte-identical built energy with the flag on and off.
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
    // The rest angle is MEASURED from the design's own already-formed loops, so it
    // adds ~0 energy where the input is already right. Skipped when a design has no
    // formed loop to calibrate from: guessing 180 deg would fight the exporter.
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
    // Not zero at the built geometry, by design: it injects the stored tension of
    // the forced-parallel lattice. Any "energy should start near zero" check fires
    // falsely here.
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
        // `k_rep` reaches the capsule term as its cylinder stiffness — this is the
        // only route by which `fold`'s 6000.0 default touches the solved energy,
        // since the point term it also feeds is not on `case.model`.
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
        // Groups are keyed to the capsule list, so they must be derived from the
        // same data the term will hold: build once ungrouped to get that list.
        // Python computes the grouping inside the constructor from `case`; this
        // crate keeps the term free of the case type, so the two passes are here.
        let ungrouped = build(None);
        let groups = cap::capsule_groups(&ungrouped.data, &pseudo, &chains);
        let t = build(Some(groups));
        state.n_capsule_pairs = t.data.pairs.len();
        case.model.terms.capsule = Some(Box::new(t));
    }

    Ok(())
}

/// Python's `np.isclose(a, b, rtol=r)` with `atol = 0` — the selector's semantics.
fn close_rel(a: f64, b: f64, rtol: f64) -> bool {
    (a - b).abs() <= rtol * b.abs()
}

/// Append plain stretch edges to a model, keeping `max_dev` the same length.
///
/// Python: `solve.elastic.append_edges`, reached through each term's own
/// `_extend`. New edges are UNCAPPED (`np.inf`), so a brace is purely harmonic
/// and cannot yield. No adopted fixture produces a `max_dev` array, so that branch
/// has no reference coverage — it exists because other configs need it.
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
/// Python: the `_trial` dict the plain route returns. The four metric fields are
/// present because omitting them raised `KeyError 'clash45'` and failed nine
/// designs — the staged route's result carries them, so the plain route must too.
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
    /// RMS displacement from built **without** superposition — Python computes
    /// this one directly, unlike `report::check`'s Kabsch-aligned `rmsd_nm`.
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
/// Python: the `route == "plain"` branch of `pipeline.fold`. **This is the
/// approved path.** `multistart` was removed upstream and the perturbed-start
/// route is not approved; neither is reachable from here, which is the point —
/// there is no `route` parameter to get wrong.
///
/// The sequence is: resolve `k_stack_scale`'s sentinel, assemble the model, then
/// relax `case.model` (not the assembly's return value) from `case.pos_built` at
/// `plain_maxiter`.
///
/// # Staging
///
/// Python's plain route supports a crossover ramp (`cx_ramp`), which defaults to
/// `None` and is therefore not on the adopted path. It is not reproduced, and two
/// Phase 1 findings say staging would need care if it ever were: curl's
/// frozen-axis gradient is not conservative, so a line search assuming `g·d < 0`
/// implies descent can stall; and both `CrossoverAngle` instances saturate
/// exponentially at their cap, so the loop most needing alignment is the one that
/// term pushes least.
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
/// not iteration, and it is fast (measured under 0.1 s on every fixture,
/// including the 2573-nt nanopore). Only the relaxation reports progress.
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
    // Python computes this WITHOUT superposition, unlike `report.check`'s rmsd_nm.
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
        // ADOPTED_TERMS sec 1.1: `fold`'s None resolves to K_STACK_SCALE_DEFAULT,
        // which is what reaches build_solve_model — NOT the staged route's 1.0.
        assert!((K_STACK_SCALE_DEFAULT - 1.0 / 30.0).abs() < 1e-15);
        assert!((Flags::default().k_stack_scale - K_STACK_SCALE_DEFAULT).abs() < 1e-15);
        assert!((K_STACK_SCALE_STAGED - 1.0).abs() < f64::EPSILON);
    }

    #[test]
    fn is_close_matches_numpys_relative_only_semantics() {
        // Python's selectors pass rtol and leave atol at its default 1e-8, which is
        // negligible against stiffnesses of 1e2-1e5 — but the asymmetry (rtol
        // multiplies |b|, not |a|) is real and reproduced.
        assert!(close_rel(459.5, 459.5, 0.02));
        assert!(close_rel(919.0 * 1.01, 919.0, 0.02));
        assert!(!close_rel(919.0 * 1.03, 919.0, 0.02));
        assert!(!close_rel(459.5, crate::units::K_STACK, 0.05));
    }
}
