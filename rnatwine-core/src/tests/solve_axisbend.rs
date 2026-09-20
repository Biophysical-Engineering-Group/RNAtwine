//! Gradient and persistence-length calibration of the axis-bend term.
//!
//! The persistence length is measured by CONSTRAINED RELAXATION through
//! `ElasticModel::energy_gradient`: hold the end-to-end bend, relax everything else. Any
//! fixed deformation mode gives an upper bound on stiffness only — a uniform rigid-frame
//! arc reads about 8x stiffer than the relaxed path on the same stack, and that factor is
//! the soft local mode the term exists to price.
//!
//! The axis is recovered as `model::helixfit::fit_segment` recovers it, never fitted from
//! base-pair midpoints, which spiral about the axis at ~49 deg/step.

use super::*;
use crate::geom::{dot, sub, Positions};
use crate::model::helixfit::{duplex_rests, fit_segment, ideal_duplex, HelixParams};
use crate::solve::elastic::ElasticModel;
use crate::solve::lbfgs;
use crate::units;

/// The model's own duplex rests, nm, as `model::helixfit` derives them.
///
/// The stack this test bends is built from the same five-parameter duplex, so if the
/// construction drifts off these the measurement is meaningless rather than merely wrong.
const DUPLEX_RESTS_NM: [f64; 3] = [1.0222, 1.2678, 0.8326];

/// Base pairs of the reference stack — the longest straight stack of a panel design.
const REF_BP: usize = 44;

/// Base pairs per end the end-to-end bend is fitted over.
const FIT_W: usize = 8;

/// Penalty stiffness holding the bend constraint, pN*nm/rad^2.
///
/// Large enough that the residual bend error is ~1e-4 deg and the penalty's own energy is
/// six orders below the model's, so the reported energy is the model's at the constrained
/// optimum rather than a mixture.
const K_PEN: f64 = 1.0e6;

/// Finite-difference step on the bend constraint, nm.
///
/// The constraint is a Kabsch alignment, so there is no analytic gradient to hand. 1e-5 nm
/// puts the signal ~1e-5 rad against ~1e-8 rad of alignment noise; 1e-6 would put them
/// within a factor of 100.
const FD_H: f64 = 1.0e-5;

/// A straight ideal stack: truss, chain bending, and the pair list.
///
/// Edge classes and stiffnesses are the builder's: rung and twist-dominant diagonal at
/// `K_STACK`, bend-sensitive diagonal at `K_DIAGONAL_BEND`, both rescaled by
/// `k_stack_scale`; backbone at `K_BACKBONE`, which the rescale does NOT touch and which
/// is why raising the rescale does not buy bending stiffness. Rests are the built
/// distances, so the built stack is at zero energy.
fn ideal_stack(n_bp: usize, k_stack_scale: f64) -> (ElasticModel, Vec<(usize, usize)>) {
    let (ia, ib) = ideal_duplex(n_bp, HelixParams::default()).expect("n_bp in range");
    // Pair k occupies rows 2k and 2k+1, so a pair's two sites are adjacent.
    let mut rows = Vec::with_capacity(2 * n_bp);
    for k in 0..n_bp {
        rows.push(ia[k]);
        rows.push(ib[k]);
    }
    let pos0 = Positions::from_rows(&rows);
    let pairs: Vec<(usize, usize)> = (0..n_bp).map(|k| (2 * k, 2 * k + 1)).collect();

    let (mut edges, mut k_edge) = (Vec::new(), Vec::new());
    let k_stack = units::K_STACK * k_stack_scale;
    for &(a, b) in &pairs {
        edges.push((a, b));
        k_edge.push(k_stack);
    }
    for t in 0..n_bp - 1 {
        let ((a1, b1), (a2, b2)) = (pairs[t], pairs[t + 1]);
        edges.push((a1, a2));
        k_edge.push(units::K_BACKBONE);
        edges.push((b2, b1));
        k_edge.push(units::K_BACKBONE);
        edges.push((a1, b2));
        k_edge.push(k_stack);
        edges.push((b1, a2));
        k_edge.push(units::K_DIAGONAL_BEND * k_stack_scale);
    }
    // One chain per strand; strand B runs 3' to 5' against strand A.
    let chain_a: Vec<usize> = pairs.iter().map(|&(a, _)| a).collect();
    let chain_b: Vec<usize> = pairs.iter().rev().map(|&(_, b)| b).collect();
    let triples = ElasticModel::chain_triples(&[chain_a, chain_b]);
    let k_bend = vec![units::EI_STRAND; triples.len()];
    let m = ElasticModel::new(pos0, edges, &k_edge, None, triples, &k_bend, None)
        .expect("synthetic stack is consistent");
    (m, pairs)
}

/// End-to-end bend of the stack, degrees, from the fitted-duplex axis at each end.
fn bend_deg(pos: &Positions, pairs: &[(usize, usize)]) -> f64 {
    let p = HelixParams::default();
    let n = pairs.len();
    let f1 = fit_segment(pos, &pairs[..FIT_W], None, p).expect("fit");
    let f2 = fit_segment(pos, &pairs[n - FIT_W..], None, p).expect("fit");
    let c = crate::geom::dot(f1.axis(), f2.axis()).clamp(-1.0, 1.0);
    c.acos().to_degrees()
}

/// Built end-to-end midpoint separation, nm — the contour length `Lp_eff` divides by.
fn stack_length_nm(pos: &Positions, pairs: &[(usize, usize)]) -> f64 {
    let mid = |k: usize| {
        let (a, b) = pairs[k];
        let (u, v) = (pos.row(a), pos.row(b));
        [0.5 * (u[0] + v[0]), 0.5 * (u[1] + v[1]), 0.5 * (u[2] + v[2])]
    };
    crate::geom::norm(sub(mid(pairs.len() - 1), mid(0)))
}

/// Bend the stack into a uniform isometric arc of `theta_deg` about its own axis.
///
/// The starting point, not the answer: the end-to-end bend is an UNSIGNED angle, so it is
/// not differentiable at zero and a relaxation started from a straight stack has no
/// descent direction to follow — the Python harness reads NaN there, and a penalty walk
/// from that point lands 2.4x above the constrained minimum. Starting on an arc at the
/// target bend puts the walk at a differentiable point, from which it descends to the
/// local path the spec says costs ~8x less than the arc itself.
///
/// The neutral fibre passes through the first pair's midpoint, so the held pairs barely
/// move (1e-3 nm at the boundary, relieved by the first iterations).
fn arc_seed(pos: &Positions, pairs: &[(usize, usize)], theta_deg: f64) -> Positions {
    let mid = |k: usize| {
        let (a, b) = pairs[k];
        let (u, v) = (pos.row(a), pos.row(b));
        [0.5 * (u[0] + v[0]), 0.5 * (u[1] + v[1]), 0.5 * (u[2] + v[2])]
    };
    let (m0, m1) = (mid(0), mid(pairs.len() - 1));
    let l = crate::geom::norm(sub(m1, m0));
    let th = theta_deg.to_radians();
    if th < 1.0e-12 || l < 1.0e-12 {
        return pos.clone();
    }
    let r = l / th;
    let ax = crate::linalg::scale(sub(m1, m0), 1.0 / l);
    // Any perpendicular defines the bending plane; the truss is transversely isotropic
    // to within the strand phase, so the choice does not change the energy measurably.
    let t = if ax[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let xh = crate::linalg::normalized(sub(t, crate::linalg::scale(ax, dot(t, ax))), 1.0e-12)
        .expect("perpendicular exists");
    let yh = crate::linalg::cross(ax, xh);
    let mut out = pos.clone();
    for i in 0..pos.len() {
        let d = sub(pos.row(i), m0);
        let (x, y, s) = (dot(d, xh), dot(d, yh), dot(d, ax));
        // Wrap the axis onto a circle of radius r, keeping arc length: the map is an
        // isometry of the neutral fibre and compresses the inner fibre, as a bend does.
        let (nx, ns) = (r - (r - x) * (s / r).cos(), (r - x) * (s / r).sin());
        let mut p = m0;
        for c in 0..3 {
            p[c] += nx * xh[c] + y * yh[c] + ns * ax[c];
        }
        out.set_row(i, p);
    }
    out
}

/// What one constrained relaxation produced.
struct BendRun {
    /// Effective bending persistence length, nm.
    lp_nm: f64,
    /// Bend actually reached, degrees above built.
    reached_deg: f64,
    /// Model energy at the constrained optimum, pN*nm.
    energy: f64,
}

/// Hold the end-to-end bend `delta_deg` above built, relax everything else, and read the
/// persistence length off the energy: `E = kT * Lp * theta^2 / (2 L)`.
///
/// The first three base pairs are held fixed to remove the rigid-body modes; the bend
/// itself is held by a stiff penalty on the fitted-axis angle, whose gradient is a finite
/// difference because the constraint is an alignment.
fn lp_eff(n_bp: usize, k_stack_scale: f64, axis_bend: bool, delta_deg: f64) -> BendRun {
    lp_eff_with(n_bp, k_stack_scale, axis_bend, delta_deg, |_, _| {})
}

/// [`lp_eff`] with `edit` applied to the stack before the term is attached, so a variant
/// truss — a seam cut into it, that seam braced back — is measured by the same walk.
fn lp_eff_with(
    n_bp: usize,
    k_stack_scale: f64,
    axis_bend: bool,
    delta_deg: f64,
    edit: impl Fn(&mut ElasticModel, &[(usize, usize)]),
) -> BendRun {
    let (mut model, pairs) = ideal_stack(n_bp, k_stack_scale);
    edit(&mut model, &pairs);
    if axis_bend {
        let segs = vec![pairs.clone()];
        let t = AxisBendTerm::new(model.n(), &segs, &[], 1.0, &model.pos0.clone());
        assert!(t.len() > 0, "the reference stack must carry axis-bend windows");
        model.terms.axis_bend = Some(t);
    }
    let pos0 = model.pos0.clone();
    let l_nm = stack_length_nm(&pos0, &pairs);
    let b0 = bend_deg(&pos0, &pairs);
    let target = b0 + delta_deg;

    let free: Vec<usize> = (6..2 * n_bp).collect();
    let unpack = |z: &[f64]| {
        let mut p = pos0.clone();
        for (k, &i) in free.iter().enumerate() {
            p.set_row(i, [z[k * 3], z[k * 3 + 1], z[k * 3 + 2]]);
        }
        p
    };
    let seed = arc_seed(&pos0, &pairs, delta_deg);
    let x0: Vec<f64> = free.iter().flat_map(|&i| seed.row(i).to_vec()).collect();

    let obj = |z: &[f64], g: &mut [f64]| -> f64 {
        let p = unpack(z);
        let (e, gm) = model.energy_gradient(&p);
        let b = bend_deg(&p, &pairs);
        let d = (b - target).to_radians();
        for (k, &i) in free.iter().enumerate() {
            for c in 0..3 {
                g[k * 3 + c] = gm[i * 3 + c];
            }
        }
        // d(penalty)/dx = K_PEN * d * d(bend)/dx, forward difference on the alignment.
        let mut zz = z.to_vec();
        for k in 0..z.len() {
            let keep = zz[k];
            zz[k] = keep + FD_H;
            let db = (bend_deg(&unpack(&zz), &pairs) - b).to_radians() / FD_H;
            zz[k] = keep;
            g[k] += K_PEN * d * db;
        }
        e + 0.5 * K_PEN * d * d
    };
    let opt = lbfgs::Options { maxiter: 2000, gtol: 1.0e-10, ftol: 1.0e-14, ..Default::default() };
    let res = lbfgs::minimize(obj, &x0, &opt);

    let p = unpack(&res.x);
    let reached = bend_deg(&p, &pairs) - b0;
    let (e, _) = model.energy_gradient(&p);
    let th = reached.to_radians();
    BendRun {
        lp_nm: 2.0 * e * l_nm / (th * th) / crate::solve::curvature::KT_PN_NM,
        reached_deg: reached,
        energy: e,
    }
}

#[test]
fn the_reference_stack_is_built_on_the_models_own_duplex_rests() {
    let r = duplex_rests(HelixParams::default());
    let got = [r.rung_nm, r.diagonal_t_nm, r.diagonal_b_nm];
    let err = (0..3).map(|k| (got[k] - DUPLEX_RESTS_NM[k]).abs()).fold(0.0_f64, f64::max);
    println!("duplex rests {got:?} vs {DUPLEX_RESTS_NM:?}, max error {err:.2e} nm");
    assert!(err < 5.0e-4, "the duplex the stack is built from has drifted: {err:.2e} nm");

    let (m, pairs) = ideal_stack(REF_BP, units::K_STACK_SCALE);
    let b0 = bend_deg(&m.pos0, &pairs);
    let fit = fit_segment(&m.pos0, &pairs, None, HelixParams::default()).expect("fit");
    println!(
        "reference stack {} bp, {:.2} nm; whole-stack fit rmsd {:.4} nm; built bend {b0:.4} deg",
        REF_BP,
        stack_length_nm(&m.pos0, &pairs),
        fit.rmsd_nm
    );
    assert!(b0 < 0.01, "the reference stack must be straight, reads {b0} deg");
    assert!(fit.rmsd_nm < 1.0e-3, "the reference stack must be ideal A-form, rmsd {}", fit.rmsd_nm);
}

#[test]
fn the_term_rests_at_the_built_curvature_and_costs_nothing_there() {
    let (m, pairs) = ideal_stack(REF_BP, units::K_STACK_SCALE);
    let t = AxisBendTerm::new(m.n(), &[pairs], &[], 1.0, &m.pos0);
    let (e, g) = t.energy_gradient(&m.pos0);
    let gmax = g.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    println!(
        "{} window(s), max built rest {:.2e} deg/step, energy at built {e:.3e} pN*nm, |g|_inf {gmax:.3e}",
        t.len(),
        t.max_rest_deg()
    );
    assert_eq!(e, 0.0, "resting at the built curvature must cost exactly zero there");
    assert_eq!(gmax, 0.0, "and exert no force there");
}

#[test]
fn the_analytic_gradient_matches_a_finite_difference() {
    let (mut m, pairs) = ideal_stack(20, units::K_STACK_SCALE);
    let t = AxisBendTerm::new(m.n(), &[pairs], &[], 1.0, &m.pos0);
    m.terms.axis_bend = Some(t);
    let p = crate::solve::gradcheck::check_gradient(&mut m, None, 40, 1.0e-7, 0.01, 7);
    println!(
        "axis_bend gradient: mean rel err {:.3e}, worst component {:?}",
        p.mean_rel_err, p.worst_component
    );
    assert!(p.passes(1.0e-4), "gradient probe failed: {p:?}");
}

#[test]
fn the_axis_bend_term_delivers_the_dsrna_persistence_length() {
    let sc = units::K_STACK_SCALE;
    println!(
        "{:>10} {:>8} {:>10} {:>12} {:>10}",
        "axis_bend", "bend", "Lp_eff nm", "energy", "reached"
    );
    let mut on = Vec::new();
    for &delta in &[5.0, 15.0] {
        for &flag in &[false, true] {
            let r = lp_eff(REF_BP, sc, flag, delta);
            println!(
                "{:>10} {:>+8.1} {:>10.2} {:>12.4e} {:>10.4}",
                flag, delta, r.lp_nm, r.energy, r.reached_deg
            );
            assert!(
                (r.reached_deg - delta).abs() < 0.05,
                "the bend constraint did not hold: asked {delta}, reached {}",
                r.reached_deg
            );
            if flag {
                on.push((delta, r.lp_nm));
            }
        }
    }
    println!(
        "target {} nm; term adds Lp {} nm at k = {:.1} pN*nm/rad^2",
        crate::solve::curvature::LP_NM,
        AXIS_BEND_LP_NM,
        K_AXIS_BEND
    );
    // Both amplitudes, not one: closing the amplitude dependence is the point of the
    // term, so a constant that lands on target at 5 deg and half of it at 15 has not
    // worked. The tolerance is not to be widened to pass.
    for (delta, lp) in on {
        let rel = (lp - crate::solve::curvature::LP_NM).abs() / crate::solve::curvature::LP_NM;
        assert!(
            rel < 0.20,
            "Lp_eff at {delta:+} deg is {lp:.2} nm, {:.0}% off the {} nm target",
            100.0 * rel,
            crate::solve::curvature::LP_NM
        );
    }
}

/// Cut the truss at the step between pairs `t` and `t + 1`: drop that step's two
/// cross-diagonals and the two bending triples its four nucleotides centre, leaving the
/// two rungs and the two backbone steps. That is what the model carries where a caged
/// motif meets its flanking helix with nothing bracing the join.
fn cut_seam(model: &mut ElasticModel, pairs: &[(usize, usize)], t: usize) {
    let ((a1, b1), (a2, b2)) = (pairs[t], pairs[t + 1]);
    let drop: [(usize, usize); 2] = [(a1, b2), (b1, a2)];
    let keep: Vec<usize> = (0..model.stretch.len())
        .filter(|&k| {
            let (u, v) = model.stretch.edges[k];
            !drop.iter().any(|&(x, y)| (u, v) == (x, y) || (u, v) == (y, x))
        })
        .collect();
    assert_eq!(keep.len(), model.stretch.len() - 2, "both diagonals must have been there");
    model.stretch.edges = keep.iter().map(|&k| model.stretch.edges[k]).collect();
    model.stretch.k_edge = keep.iter().map(|&k| model.stretch.k_edge[k]).collect();
    model.stretch.rest_len = keep.iter().map(|&k| model.stretch.rest_len[k]).collect();
    let centres = [a1, a2, b1, b2];
    let keep: Vec<usize> =
        (0..model.bend.len()).filter(|&k| !centres.contains(&model.bend.triples[k].1)).collect();
    assert_eq!(keep.len(), model.bend.len() - 4, "all four centres must have been there");
    model.bend.triples = keep.iter().map(|&k| model.bend.triples[k]).collect();
    model.bend.k_bend = keep.iter().map(|&k| model.bend.k_bend[k]).collect();
    model.bend.rest_angle = keep.iter().map(|&k| model.bend.rest_angle[k]).collect();
    model.bend.l_avg = keep.iter().map(|&k| model.bend.l_avg[k]).collect();
}

/// What a seam brace is worth as bending stiffness, and what it does to this stack.
///
/// `#[ignore]`d: it is a measurement, not a contract, and it runs four constrained
/// relaxations. Run with `cargo test --release -- --ignored`.
///
/// The three rows answer the question the axis-bend term's own doc comment raises. That
/// term exists because a straight 44-bp stack on the truss alone reads far below dsRNA's
/// 60 nm, and the remainder was attributed to a truss "whose seams are not braced". This
/// stack is contiguous and fully braced, so the first row is the number the term was
/// derived against; the second cuts one seam into it and the third braces that seam back
/// with `model::motifseam::brace`, which is what the cage-boundary flag does.
#[test]
#[ignore]
fn what_bracing_a_seam_is_worth_as_persistence_length() {
    let sc = units::K_STACK_SCALE;
    let mid = REF_BP / 2 - 1;
    // Put back exactly what `model::motifseam::brace` writes onto a straddling step: the
    // two cross-diagonals at the ideal duplex and the four bending triples at the ideal
    // strand turning angle. The brace itself is exercised on a design-shaped pair list in
    // `model::motifseam::tests`; this fixture interleaves its two strands, so the members
    // are written here directly and the measurement is of the members, not the search.
    let brace_mid = |m: &mut ElasticModel, pairs: &[(usize, usize)]| {
        cut_seam(m, pairs, mid);
        let r = duplex_rests(HelixParams::default());
        let ((a1, b1), (a2, b2)) = (pairs[mid], pairs[mid + 1]);
        for ((u, v), rest, k) in [
            ((a1, b2), r.diagonal_t_nm, units::K_STACK * sc),
            ((b1, a2), r.diagonal_b_nm, units::K_DIAGONAL_BEND * sc),
        ] {
            m.stretch.edges.push((u, v));
            m.stretch.rest_len.push(rest);
            m.stretch.k_edge.push(k);
        }
        let turn = crate::model::helixfit::strand_turn_rad(HelixParams::default());
        let step = crate::model::helixfit::strand_step_nm(HelixParams::default());
        let chain_a: Vec<usize> = pairs.iter().map(|&(a, _)| a).collect();
        let chain_b: Vec<usize> = pairs.iter().rev().map(|&(_, b)| b).collect();
        let want: Vec<(usize, usize, usize)> = ElasticModel::chain_triples(&[chain_a, chain_b])
            .into_iter()
            .filter(|t| [a1, a2, b1, b2].contains(&t.1))
            .collect();
        assert_eq!(want.len(), 4, "four centres, one per nucleotide of the step");
        let base = m.bend.len();
        m.append_bend_triples(&want, &vec![units::EI_STRAND; want.len()]).expect("append");
        for t in base..m.bend.len() {
            m.bend.rest_angle[t] = turn;
            m.bend.l_avg[t] = step;
        }
    };
    println!("{:>26} {:>8} {:>10} {:>12}", "truss", "bend", "Lp_eff nm", "energy");
    for &delta in &[5.0, 15.0] {
        for (label, edit) in [
            (
                "contiguous (reference)",
                &(|_: &mut ElasticModel, _: &[(usize, usize)]| {})
                    as &dyn Fn(&mut ElasticModel, &[(usize, usize)]),
            ),
            ("one seam cut", &|m: &mut ElasticModel, p: &[(usize, usize)]| cut_seam(m, p, mid)),
            ("that seam braced back", &brace_mid),
        ] {
            let r = lp_eff_with(REF_BP, sc, false, delta, edit);
            println!("{label:>26} {delta:>+8.1} {:>10.2} {:>12.4e}", r.lp_nm, r.energy);
            assert!(
                (r.reached_deg - delta).abs() < 0.05,
                "the bend constraint did not hold on {label}: reached {}",
                r.reached_deg
            );
        }
    }
    println!(
        "target {} nm; the term adds {AXIS_BEND_LP_NM} nm on top of whatever the truss gives",
        crate::solve::curvature::LP_NM
    );
}

#[test]
fn the_cage_boundary_brace_cannot_reach_the_reference_stack() {
    // The persistence-length calibration is measured on a contiguous duplex with no cage,
    // so the brace has no boundary step to find and the 14.4 nm figure the axis-bend
    // constant was derived against is untouched by that flag. Asserted, not assumed.
    use crate::model::motifseam;
    let (mut m, pairs) = ideal_stack(REF_BP, units::K_STACK_SCALE);
    let before = m.clone();
    let pos0 = m.pos0.clone();
    let rep = motifseam::brace(
        &mut m,
        &pos0,
        &pairs,
        &std::collections::BTreeSet::new(),
        HelixParams::default(),
        crate::model::build::DUPLEX_RETARGET_MIN_MOVE_NM,
        units::K_BACKBONE,
        units::K_STACK,
        units::K_DIAGONAL_BEND,
    )
    .expect("brace");
    assert!(!rep.ran(), "{rep:?}");
    assert_eq!(before.stretch, m.stretch);
    assert_eq!(before.bend, m.bend);
}

/// A duplex built at `twist_deg` per step: at A-form it is the reference stack, and as
/// the twist falls the consecutive rung differences turn parallel, which is where the
/// axis estimate loses its direction.
fn untwisted_stack(n_bp: usize, twist_deg: f64) -> (Positions, Vec<(usize, usize)>) {
    let p = HelixParams { twist_deg, ..HelixParams::default() };
    let (ia, ib) = ideal_duplex(n_bp, p).expect("n_bp in range");
    let mut rows = Vec::with_capacity(2 * n_bp);
    for k in 0..n_bp {
        rows.push(ia[k]);
        rows.push(ib[k]);
    }
    (Positions::from_rows(&rows), (0..n_bp).map(|k| (2 * k, 2 * k + 1)).collect())
}

/// Displace site `SWEEP_SITE` by `d` nm along x.
fn nudged(pos: &Positions, d: f64) -> Positions {
    let mut q = pos.clone();
    let mut r = q.row(SWEEP_SITE);
    r[0] += d;
    q.set_row(SWEEP_SITE, r);
    q
}

/// The site the continuity sweep moves: interior, so every window reaches it.
const SWEEP_SITE: usize = 10;

/// Local twist of the stack the ill-conditioned tests are built at, degrees per step.
///
/// Inside the taper band (one to five thermal fluctuations) and well above its floor, so
/// the term is live there at partial weight — the regime that must be differentiable,
/// not the one that is switched off.
const BAND_TWIST_DEG: f64 = 8.0;

#[test]
fn the_untwisted_register_does_not_jump_the_energy() {
    use crate::solve::curvature::curvature;
    let (pos, pairs) = untwisted_stack(12, BAND_TWIST_DEG);
    let t = AxisBendTerm::new(pos.len(), &[pairs], &[], 1.0, &pos);
    // Every rest is zero on this stack, so the UNTAPERED energy is recoverable from the
    // public observable and the two can be compared on the same sweep.
    let raw = |q: &Positions| -> f64 {
        t.windows
            .iter()
            .map(|w| {
                let phi = curvature(q, w).unwrap_or(0.0);
                0.5 * t.k * phi * phi
            })
            .sum()
    };
    let (mut jump, mut jump_raw, mut emax, mut gmax) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut prev, mut prev_raw) = (0.0, 0.0);
    let n = 400;
    for s in 0..=n {
        let q = nudged(&pos, 0.04 * f64::from(s) / f64::from(n));
        let (e, g) = t.energy_gradient(&q);
        let r = raw(&q);
        if s > 0 {
            jump = jump.max((e - prev).abs());
            jump_raw = jump_raw.max((r - prev_raw).abs());
        }
        (prev, prev_raw) = (e, r);
        emax = emax.max(e);
        gmax = gmax.max(g.iter().fold(0.0_f64, |a, x| a.max(x.abs())));
    }
    let (tap, off, mc, _) = t.conditioning(&pos);
    println!(
        "{BAND_TWIST_DEG} deg/step register, conditioning {mc:.3e} ({tap} tapered, {off} off): \
         sweeping one site 0.04 nm in {n} steps, tapered E peaks at {emax:.3e} pN*nm with the \
         largest step-to-step change {jump:.3e} and |g|_inf at most {gmax:.3e}; UNTAPERED the \
         same sweep steps by {jump_raw:.3e} pN*nm as the axis reverses"
    );
    // The untapered observable reverses and its energy steps by a barrier the line
    // search cannot cross - the defect. The tapered energy must not.
    assert!(
        jump_raw > 1.0e3,
        "the sweep must cross the reversal, or it does not test anything: {jump_raw:.3e}"
    );
    assert!(jump < 1.0, "the tapered energy stepped by {jump:.3e} pN*nm across the reversal");
    assert!(gmax < 1.0e4, "the tapered gradient reached {gmax:.3e} pN*nm/nm");
}

#[test]
fn the_gradient_matches_a_finite_difference_where_the_register_untwists() {
    // Four twists spanning the taper band and the duplex side of it. A configuration
    // inside the band carries the taper's own derivative, which is the half of the
    // product rule a conditioning floor would omit.
    for &tw in &[BAND_TWIST_DEG, 12.0, 15.19, 20.0] {
        let (pos, pairs) = untwisted_stack(12, tw);
        let t = AxisBendTerm::new(pos.len(), &[pairs], &[], 1.0, &pos);
        // Break every symmetry, or the sites the gradient is largest at are not sampled.
        let mut q = pos.clone();
        for i in 0..q.len() {
            let mut r = q.row(i);
            r[i % 3] += 0.006 * ((i % 7) as f64 - 3.0);
            q.set_row(i, r);
        }
        let (e, g) = t.energy_gradient(&q);
        let (tap, off, mc, _) = t.conditioning(&q);
        let h = 1.0e-7;
        let (mut worst, mut at) = (0.0_f64, 0.0_f64);
        for i in 0..q.len() {
            for c in 0..3 {
                let (mut a, mut b) = (q.clone(), q.clone());
                let (mut ra, mut rb) = (a.row(i), b.row(i));
                ra[c] += h;
                rb[c] -= h;
                a.set_row(i, ra);
                b.set_row(i, rb);
                let fd = (t.energy_gradient(&a).0 - t.energy_gradient(&b).0) / (2.0 * h);
                let an = g[i * 3 + c];
                let rel = (fd - an).abs() / 1.0_f64.max(an.abs().max(fd.abs()));
                if rel > worst {
                    (worst, at) = (rel, an);
                }
            }
        }
        println!(
            "twist {tw:>5.2} deg/step: conditioning {mc:.3e}, {tap} window(s) tapered and \
             {off} off, E {e:.4e} pN*nm; worst FD error {worst:.3e} at |g| {at:.4e}"
        );
        assert!(worst < 1.0e-4, "the gradient is wrong at {tw} deg/step of twist: {worst:.3e}");
    }
}

#[test]
fn the_ramp_stages_soften_in_order_and_never_reach_the_calibrated_stiffness() {
    assert!(AXIS_BEND_RAMP_STAGES.windows(2).all(|w| w[0] < w[1]), "ascending");
    assert!(
        AXIS_BEND_RAMP_STAGES.iter().all(|&s| s > 0.0 && s < 1.0),
        "strictly softer than the calibrated constant, which only the final relax carries"
    );
    // Three decades: the span the wall's continuation needed on the same observable.
    let span = AXIS_BEND_RAMP_STAGES[AXIS_BEND_RAMP_STAGES.len() - 1] / AXIS_BEND_RAMP_STAGES[0];
    println!(
        "stages {AXIS_BEND_RAMP_STAGES:?}, span {span:.0}x, softest 1/{:.0} of k",
        1.0 / AXIS_BEND_RAMP_STAGES[0]
    );
    assert!((1.0 / AXIS_BEND_RAMP_STAGES[0] - 1.0e3).abs() < 1.0e-9, "softest stage");
    assert_eq!(AXIS_BEND_RAMP_STAGES, crate::solve::curvature::CURV_RAMP_STAGES);
    assert_eq!(AXIS_BEND_RAMP_STAGE_MAXITER, crate::solve::curvature::CURV_RAMP_STAGE_MAXITER);
}

#[test]
fn a_ramp_stage_reports_its_scale_iterations_and_termination() {
    // A stage that stops at the cap must say so on its own line: the final relax's label
    // describes the final relax, and a silently stalled stage is what this line is for.
    let capped = AxisBendRampStage {
        scale: 1.0e-3,
        n_iter: AXIS_BEND_RAMP_STAGE_MAXITER,
        energy: 1.5,
        termination: crate::model::Termination::IterationCap,
    };
    let done = AxisBendRampStage {
        scale: 1.0e-1,
        n_iter: 42,
        energy: 3.0,
        termination: crate::model::Termination::Converged,
    };
    println!("{}\n{}", capped.line(), done.line());
    assert!(capped.line().contains("0.001") && capped.line().contains("3000"));
    assert!(capped.line().contains("iteration_cap"));
    assert!(done.line().contains("0.1") && done.line().contains("42"));
    assert!(done.line().contains("converged"));
}

// ── diagnostic probe, not a gate ────────────────────────────────────────────
//
// `the_analytic_gradient_matches_a_finite_difference` above checks the term on a
// lightly perturbed IDEAL stack, where every window's conditioning taper sits at
// weight 1, so the weight's derivative is identically zero and the product rule in
// `accumulate` is never exercised. This probe runs the same check on REAL designs at
// their RELAXED geometry, where windows taper and some fail their axis fit outright.
// `#[ignore]`d: it is a measurement, and it reads a registry that may be absent.
#[test]
#[ignore = "diagnostic: axis-bend gradient at relaxed geometry; run with --ignored"]
fn axis_bend_gradient_at_relaxed_geometry() {
    use crate::model::build::{build_case, CaseOptions};
    let base = std::path::Path::new("/Users/cgeary/ClaudeScience/RNAmodeling/Pyfurnace_revised");
    let cases: [(&str, &str); 4] = [
        ("Pentagon_tile", "Pentagon_tile"),
        ("3armNS", "Origami"),
        ("3HT", "3HT"),
        ("5HTA", "5HTA"),
    ];
    println!(
        "{:<15} {:<4} {:>4} {:>4} {:>4} {:>10} {:>11} {:>11}",
        "design", "term", "win", "tap", "off", "min_axis", "grad_inf", "scaled_err"
    );
    for (name, stem) in cases {
        let dat = base.join(name).join(format!("{stem}.dat"));
        if !dat.exists() {
            println!("{name:<15} missing");
            continue;
        }
        let forces = base.join(name).join(format!("{stem}_forces.txt"));
        let txt = base.join(name).join(format!("{stem}.txt"));
        let Ok(mut case) = build_case(&dat, &forces, &txt, &CaseOptions::new()) else {
            println!("{name:<15} build failed");
            continue;
        };
        for axis_on in [true, false] {
            let mut flags = crate::config::Flags::adopted();
            flags.axis_bend = axis_on;
            let mut st = crate::pipeline::AssemblyState::default();
            let Ok(f) = crate::pipeline::fold_plain(&mut case, &flags, &mut st, None) else {
                println!("{name:<15} fold failed");
                continue;
            };
            let pos = f.pos.clone();
            let (n_win, tap, off, min_axis, min_comb) = match case.model.terms.axis_bend.as_ref() {
                Some(t) => {
                    let c = t.conditioning(&pos);
                    (t.len(), c.0, c.1, c.2, c.3)
                }
                None => (0, 0, 0, f64::NAN, f64::NAN),
            };
            let p = crate::solve::gradcheck::check_gradient(
                &mut case.model,
                Some(&pos),
                80,
                1.0e-7,
                0.0,
                11,
            );
            println!(
                "{:<15} {:<4} {n_win:>4} {tap:>4} {off:>4} {min_axis:>10.2e} {:>11.3e} {:>11.3e}",
                name,
                if axis_on { "ON" } else { "off" },
                p.grad_inf,
                p.max_scaled_err
            );
            if let Some(i) = p.worst_component {
                println!(
                    "                    worst coord {i}: numeric {:.5e} vs analytic {:.5e}",
                    p.worst_numeric, p.worst_analytic
                );
            }
        }
    }
}
