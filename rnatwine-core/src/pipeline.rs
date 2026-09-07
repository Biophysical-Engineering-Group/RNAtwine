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
use crate::model::{kissing_loop as klmod, kl_diag as kld, stacking as stk};
use crate::solve::elastic::RelaxResult;
use crate::solve::lbfgs::Options;
use crate::solve::{
    bendbalance as bb, cageramp, capsule as cap, coaxstack as cst, crossover as cx, curl as cu,
    junction as jnc, klformed as kfm, klregister as klr, propeller as prp, twist as twm,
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
/// Use the strict helix segmentation ([`bld::SEAM_SEGMENT_MIN_BP`]), not `case.segments` ([`bld::SEGMENT_MIN_BP`]) - by the solver's floor every seam candidate is already segmented and braces vanish.
#[must_use]
pub fn seam_segments(case: &RelaxationCase) -> Vec<Vec<(usize, usize)>> {
    crate::solve::rigid::helix_segments(&case.pairs, bld::SEAM_SEGMENT_MIN_BP)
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
        // A loop on the bKL motif takes that motif's template, oriented to it; the
        // record's template is the KL motif's for every other loop.
        let bkl_templates: std::collections::BTreeMap<usize, Vec<[f64; 3]>> = case
            .kl_motif
            .as_ref()
            .map(|m| {
                case.kissing_loops
                    .iter()
                    .enumerate()
                    .filter_map(|(i, k)| {
                        m.bkl.get(&k.key).map(|b| (i, b.register_template.clone()))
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
                &bkl_templates,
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
                &bkl_templates,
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
        let t = twm::TwistTerm::with_axis(
            &p0,
            &case.segments,
            k * flags.twist_scale,
            &excl,
            twm::MIN_STACK_BP,
            1.0,
            flags.twist_under_penalty,
            flags.twist_axis,
        );
        if t.len() > 0 {
            state.n_twist = t.len();
            case.model.terms.twist = Some(Box::new(t));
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
            cx::KL_COAX_CAP_KCAL,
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
        // Same pseudo-segments as the other attach site, grouped by coaxial chain with same-chain pairs dropped.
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
        // Groups are keyed to the capsule list, so build once ungrouped first to get it.
        let ungrouped = build(None);
        let groups = cap::capsule_groups(&ungrouped.data, &pseudo, &chains);
        let t = build(Some(groups));
        state.n_capsule_pairs = t.data.pairs.len();
        case.model.terms.capsule = Some(Box::new(t));
    }

    Ok(())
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
}

/// `fold(case, route="plain")`: the only route - one deterministic relax from the built geometry.
///
/// Errors propagate from [`build_solve_model`] and from the relaxation.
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

    // ── stiffness continuation ──
    // Only a loop built far from its cage rests changes anything here: without one the
    // final relax below starts from the built geometry on the untouched model.
    let mut start = p0.clone();
    let mut ramp = flags.kl_cage_ramp.then(|| {
        let plan = cageramp::plan(case, cageramp::CAGE_RAMP_TRIGGER_NM);
        (cageramp::RampReport::new(&plan, cageramp::CAGE_RAMP_TRIGGER_NM), plan)
    });
    if let Some((report, plan)) = ramp.as_mut().filter(|(_, p)| p.runs()) {
        // Stiffness is scaled and restored by copy, never divided back, so the final
        // stage runs on exactly the assembled values.
        let k0: Vec<f64> = plan.edges.iter().map(|&i| case.model.stretch.k_edge[i]).collect();
        let stage_opt = Options {
            maxiter: cageramp::CAGE_RAMP_STAGE_MAXITER,
            maxfun: cageramp::CAGE_RAMP_STAGE_MAXITER * 2,
            ..Options::default()
        };
        for &scale in &cageramp::CAGE_RAMP_STAGES {
            for (j, &i) in plan.edges.iter().enumerate() {
                case.model.stretch.k_edge[i] = k0[j] * scale;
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
                    report.stages.push(cageramp::RampStage {
                        scale,
                        n_iter: r.n_iter,
                        energy: r.energy,
                        termination: r.termination,
                    });
                    start = r.pos;
                }
                Ok(crate::solve::elastic::RelaxOutcome::Cancelled { n_iter, n_fev }) => {
                    restore_stiffness(&mut case.model, &plan.edges, &k0);
                    return Ok(FoldOutcome::Cancelled { n_iter, n_fev });
                }
                Err(e) => {
                    restore_stiffness(&mut case.model, &plan.edges, &k0);
                    return Err(e);
                }
            }
        }
        restore_stiffness(&mut case.model, &plan.edges, &k0);
    }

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
    // stiffness, so `grad_ratio` measures the whole solve, not the last stage.
    if ramp.as_ref().is_some_and(|(rep, _)| rep.ran()) {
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
        ramp: ramp.map(|(rep, _)| rep),
    })))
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
