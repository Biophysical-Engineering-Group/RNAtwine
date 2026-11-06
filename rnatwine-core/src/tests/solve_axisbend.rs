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
    stack_on(&ideal_rows(n_bp), k_stack_scale)
}

/// The ideal duplex's sites, pair `k` on rows `2k` (strand A) and `2k + 1` (strand B).
fn ideal_rows(n_bp: usize) -> Vec<crate::geom::Vec3> {
    let (ia, ib) = ideal_duplex(n_bp, HelixParams::default()).expect("n_bp in range");
    // Pair k occupies rows 2k and 2k+1, so a pair's two sites are adjacent.
    let mut rows = Vec::with_capacity(2 * n_bp);
    for k in 0..n_bp {
        rows.push(ia[k]);
        rows.push(ib[k]);
    }
    rows
}

/// [`ideal_stack`]'s truss on given sites (pair `k` on rows `2k`, `2k + 1`), rested there.
fn stack_on(rows: &[crate::geom::Vec3], k_stack_scale: f64) -> (ElasticModel, Vec<(usize, usize)>) {
    let n_bp = rows.len() / 2;
    let pos0 = Positions::from_rows(rows);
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
    lp_eff_with(n_bp, k_stack_scale, axis_bend, delta_deg, |_, _| {}, None)
}

/// [`lp_eff`] with `edit` applied to the stack before the term is attached, so a variant
/// truss — a seam cut into it, that seam braced back — is measured by the same walk.
fn lp_eff_with(
    n_bp: usize,
    k_stack_scale: f64,
    axis_bend: bool,
    delta_deg: f64,
    edit: impl Fn(&mut ElasticModel, &[(usize, usize)]),
    rows: Option<&[crate::geom::Vec3]>,
) -> BendRun {
    let (mut model, pairs) = match rows {
        Some(r) => stack_on(r, k_stack_scale),
        None => ideal_stack(n_bp, k_stack_scale),
    };
    edit(&mut model, &pairs);
    if axis_bend {
        let segs = vec![pairs.clone()];
        let t = AxisBendTerm::new(model.n(), &segs, &[], 1.0, &model.pos0.clone());
        // A stack read with its scatter can lose every window: that is what it measures.
        assert!(
            rows.is_some() || !t.is_empty(),
            "the reference stack must carry axis-bend windows"
        );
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
    // term, so a constant that lands in range at 5 deg and half of it at 15 has not
    // worked. The bounds are the measured dsRNA range, not a tolerance to widen:
    // Lipfert et al. 2014 (magnetic tweezers, 100 mM monovalent) 57 +/- 2 nm; Abels et al.
    // 2005 63.8 +/- 0.7 nm; Kebbekus et al. 1995 (transient electric birefringence)
    // 72 +/- 7 nm. Since P8f (k_stack_scale 4.0) this stack delivers about 73.4 nm.
    const LP_MEASURED_MIN_NM: f64 = 57.0 - 2.0;
    const LP_MEASURED_MAX_NM: f64 = 72.0 + 7.0;
    for (delta, lp) in on {
        assert!(
            (LP_MEASURED_MIN_NM..=LP_MEASURED_MAX_NM).contains(&lp),
            "Lp_eff at {delta:+} deg is {lp:.2} nm, outside the measured dsRNA range \
             {LP_MEASURED_MIN_NM}-{LP_MEASURED_MAX_NM} nm"
        );
    }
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
    // Three decades.
    let span = AXIS_BEND_RAMP_STAGES[AXIS_BEND_RAMP_STAGES.len() - 1] / AXIS_BEND_RAMP_STAGES[0];
    println!(
        "stages {AXIS_BEND_RAMP_STAGES:?}, span {span:.0}x, softest 1/{:.0} of k",
        1.0 / AXIS_BEND_RAMP_STAGES[0]
    );
    assert!((1.0 / AXIS_BEND_RAMP_STAGES[0] - 1.0e3).abs() < 1.0e-9, "softest stage");
    assert_eq!(AXIS_BEND_RAMP_STAGES, [1e-3, 1e-2, 1e-1]);
    assert_eq!(AXIS_BEND_RAMP_STAGE_MAXITER, 3000);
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

#[test]
fn the_progressive_law_is_harmonic_near_rest_stiffer_past_the_onset_and_linear_far_out() {
    let (m, pairs) = ideal_stack(20, units::K_STACK_SCALE);
    let mut t = AxisBendTerm::new(m.n(), &[pairs], &[], 1.0, &m.pos0);
    let (eh, _) = t.law(0.01);
    let ks = 2.2_f64.to_radians();
    t.onset_inv2 = 1.0 / (ks * ks);
    // Well under the onset the law costs what the harmonic does.
    let (e_small, _) = t.law(0.05 * ks);
    let harmonic = 0.5 * t.k * (0.05 * ks) * (0.05 * ks);
    assert!((e_small / harmonic - 1.0).abs() < 0.01, "{e_small} vs {harmonic}");
    // At the onset it is half again the harmonic; at twice the onset, three times.
    for (x, ratio) in [(1.0, 1.5), (2.0, 3.0)] {
        let d = x * ks;
        assert!((t.law(d).0 / (0.5 * t.k * d * d) - ratio).abs() < 1e-9, "at {x} onsets");
    }
    // Beyond the linear threshold the force is constant and continuous, and it is odd.
    let dc = AXIS_BEND_LINEAR_BEYOND * ks;
    let (e_in, f_in) = t.law(dc * (1.0 - 1e-9));
    let (e_out, f_out) = t.law(dc * (1.0 + 1e-9));
    assert!((e_in - e_out).abs() < 1e-6 * e_in && (f_in - f_out).abs() < 1e-6 * f_in);
    assert!((t.law(2.0 * dc).1 - f_out).abs() < 1e-9 * f_out, "linear beyond the threshold");
    assert_eq!(t.law(-dc).1, -t.law(dc).1);
    // An infinite multiplier (the phase-in's first state) is the harmonic exactly.
    t.onset_mul = f64::INFINITY;
    assert_eq!(t.law(0.01).0, eh);
}

#[test]
fn the_gradient_matches_a_finite_difference_under_the_progressive_law() {
    let (mut m, pairs) = ideal_stack(20, units::K_STACK_SCALE);
    let mut t = AxisBendTerm::new(m.n(), std::slice::from_ref(&pairs), &[], 1.0, &m.pos0);
    // An onset low enough that the arc probes all three branches of the law.
    let ks = 0.3_f64.to_radians();
    t.onset_inv2 = 1.0 / (ks * ks);
    m.terms.axis_bend = Some(t);
    m.pos0 = arc_seed(&m.pos0, &pairs, 30.0);
    let p = crate::solve::gradcheck::check_gradient(&mut m, None, 40, 1.0e-7, 0.01, 7);
    assert!(p.passes(1.0e-4), "gradient probe failed: {p:?}");
}

#[test]
fn the_onset_phase_in_walks_down_to_the_target() {
    assert!(AXIS_BEND_ONSET_PHASE_IN.windows(2).all(|w| w[0] > w[1]));
    assert!(AXIS_BEND_ONSET_PHASE_IN.iter().all(|&m| m > 1.0), "the final relax runs at x1");
}

/// Deterministic standard normals (xorshift + Box-Muller).
fn normals(seed: u64, n: usize) -> Vec<f64> {
    let mut s = seed | 1;
    let mut u = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        ((s >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| {
            let (a, b) = (u(), u());
            (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos()
        })
        .collect()
}

#[test]
fn an_idealized_imported_stack_bends_as_the_drawn_one_whatever_its_site_scatter() {
    // R12 (`model::idealize`): an imported stem's base-level scatter reads to the comb as
    // curvature the term drops, so the scattered stack runs on the truss alone. Placed on the
    // ideal duplex first, it bends as the drawn stack does, from 0 to 1 A of scatter.
    //
    // The placed stack keeps a bow of 0.3-1.3 degrees (its windows join with small kinks)
    // that the comb reads below threshold and rests straight. Holding the bend MAGNITUDE
    // above built charges that bow too, so this measure reads the placed stack 3-11% stiffer
    // than the drawn one, rising with the bow. The persistence length is read from the energy
    // difference between two held bends, so the energy each stack carries at its build
    // cancels. The calibrated duplex measure (R12 test 2, bends in every plane) reads the
    // placed stacks within 0.2 nm of each other from 0.03 to 0.10 nm of scatter.
    let sc = units::K_STACK_SCALE;
    let clean = ideal_rows(REF_BP);
    let pairs: Vec<(usize, usize)> = (0..REF_BP).map(|k| (2 * k, 2 * k + 1)).collect();
    let lp_of = |rows: &[crate::geom::Vec3]| {
        let a = lp_eff_with(REF_BP, sc, true, 5.0, |_, _| {}, Some(rows));
        let b = lp_eff_with(REF_BP, sc, true, 15.0, |_, _| {}, Some(rows));
        let l = stack_length_nm(&Positions::from_rows(rows), &pairs);
        let (ta, tb) = (a.reached_deg.to_radians(), b.reached_deg.to_radians());
        2.0 * (b.energy - a.energy) * l / (tb * tb - ta * ta) / crate::solve::curvature::KT_PN_NM
    };
    let lp0 = lp_of(&clean);
    println!("drawn stack Lp_eff {lp0:.2} nm");
    for (k, &sd) in [0.03_f64, 0.06, 0.10].iter().enumerate() {
        let z = normals(0x2026_1106 + k as u64, 3 * clean.len());
        let noisy: Vec<crate::geom::Vec3> = clean
            .iter()
            .enumerate()
            .map(|(i, x)| {
                [x[0] + sd * z[3 * i], x[1] + sd * z[3 * i + 1], x[2] + sd * z[3 * i + 2]]
            })
            .collect();
        let (placed, _) = crate::model::idealize::place_run(&noisy, &pairs, HelixParams::default())
            .expect("a scattered stack is not ideal");
        let mut ideal = noisy.clone();
        for (g, x, _, _) in placed {
            ideal[g] = x;
        }
        let bow = bend_deg(&Positions::from_rows(&ideal), &pairs);
        let (raw, fixed) = (lp_of(&noisy), lp_of(&ideal));
        println!(
            "site scatter {sd} nm: bow {bow:.2} deg; Lp_eff as read {raw:.2} nm, idealized {fixed:.2} nm"
        );
        assert!(bow < 2.0, "scatter {sd} nm: the placed stack bows {bow:.2} deg");
        assert!(
            (fixed - lp0).abs() < 0.12 * lp0,
            "scatter {sd} nm: idealized Lp_eff {fixed:.2} nm against the drawn {lp0:.2} nm"
        );
        assert!(
            raw < 0.5 * lp0,
            "scatter {sd} nm as read should lose the term: Lp_eff {raw:.2} nm"
        );
    }
}
