use super::*;
use std::f64::consts::PI;

fn line3() -> Positions {
    Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]])
}

#[test]
fn rest_lengths_default_to_pos0_distances() {
    let m =
        ElasticModel::new(line3(), vec![(0, 1), (1, 2)], &[1.0], None, vec![], &[], None).unwrap();
    assert_eq!(m.stretch.rest_len, vec![1.0, 1.0]);
    assert_eq!(m.stretch.k_edge, vec![1.0, 1.0], "a scalar stiffness broadcasts");
}

#[test]
fn rest_angles_default_to_pos0_angles() {
    let m = ElasticModel::new(line3(), vec![], &[], None, vec![(0, 1, 2)], &[2.0], None).unwrap();
    // The chain turns through 90 degrees at vertex 1.
    assert!((m.bend.rest_angle[0] - PI / 2.0).abs() < 1e-15);
    assert_eq!(m.bend.l_avg, vec![1.0]);
}

#[test]
fn explicit_rest_state_overrides_the_measured_one() {
    let m = ElasticModel::new(
        line3(),
        vec![(0, 1)],
        &[1.0],
        Some(vec![0.5]),
        vec![(0, 1, 2)],
        &[1.0],
        Some(vec![0.0]),
    )
    .unwrap();
    assert_eq!(m.stretch.rest_len, vec![0.5]);
    assert_eq!(m.bend.rest_angle, vec![0.0]);
}

#[test]
fn degenerate_triple_gets_unit_voronoi_weight() {
    // Two coincident vertices give l_avg = 0, which must be clamped to 1.0
    // rather than dividing by zero in the bending term.
    let p = Positions::from_rows(&[[0.0; 3], [0.0; 3], [0.0; 3]]);
    let m = ElasticModel::new(p, vec![], &[], None, vec![(0, 1, 2)], &[1.0], None).unwrap();
    assert_eq!(m.bend.l_avg, vec![1.0]);
    // And the angle is defined (0), not NaN, thanks to the 1e-300 guard.
    assert!(m.bend.rest_angle[0].is_finite());
}

#[test]
fn out_of_range_indices_are_rejected() {
    assert!(matches!(
        ElasticModel::new(line3(), vec![(0, 7)], &[1.0], None, vec![], &[], None),
        Err(Error::Inconsistent(_))
    ));
    assert!(matches!(
        ElasticModel::new(line3(), vec![], &[], None, vec![(0, 1, 9)], &[1.0], None),
        Err(Error::Inconsistent(_))
    ));
}

#[test]
fn wrong_length_stiffness_is_rejected_not_broadcast() {
    assert!(matches!(
        ElasticModel::new(line3(), vec![(0, 1), (1, 2)], &[1.0, 2.0, 3.0], None, vec![], &[], None),
        Err(Error::Inconsistent(_))
    ));
}

#[test]
fn chain_triples_walks_each_chain() {
    let t = ElasticModel::chain_triples(&[vec![0, 1, 2, 3], vec![7, 8]]);
    assert_eq!(t, vec![(0, 1, 2), (1, 2, 3)], "a 2-vertex chain yields no triple");
}

#[test]
fn exclusions_include_the_triple_end_pair() {
    let m = ElasticModel::new(line3(), vec![(0, 1)], &[1.0], None, vec![(0, 1, 2)], &[1.0], None)
        .unwrap();
    let ex = m.exclusions();
    assert!(ex.contains(&(0, 1)) && ex.contains(&(1, 2)));
    assert!(ex.contains(&(0, 2)), "the (a, c) pair of a triple is excluded too");
}

#[test]
fn max_dev_treats_infinity_as_uncapped_without_nan() {
    // An uncapped edge must not produce NaN; `get` returns None for it.
    let md = MaxDev::from_maybe_infinite(&[0.15, f64::INFINITY]);
    assert_eq!(md.get(0), Some(0.15));
    assert_eq!(md.get(1), None);
    assert!(!md.is_inactive());
    assert!(MaxDev::from_maybe_infinite(&[f64::INFINITY; 3]).is_inactive());
    assert!(MaxDev::None.is_inactive());
    assert_eq!(MaxDev::Uniform(0.2).get(99), Some(0.2), "uniform applies to every edge");
}

#[test]
fn optional_terms_default_to_all_off() {
    let t = OptionalTerms::default();
    assert!(t.twist.is_none() && t.curl.is_none() && t.capsule.is_none());
    assert!(t.contact_gap.is_none());
}

// ── the stall reading ──────────────────────────────────────────────────────

fn record(
    message: &'static str,
    termination: crate::model::Termination,
    ratio: f64,
) -> RelaxResult {
    let mut r = RelaxResult {
        ok: true,
        pos: line3(),
        energy: 1.0,
        energy0: 10.0,
        grad_norm: ratio * 1.0e3,
        grad_norm0: 1.0e3,
        n_iter: 5,
        n_fev: 6,
        message,
        termination,
        stalled: false,
        per_vertex_energy: None,
    };
    r.stalled = r.is_stall();
    r
}

#[test]
fn a_function_reduction_exit_above_the_gradient_stop_is_labelled_stalled() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::{Exit, GRAD_STOP_PN};
    let msg = Exit::ConvergedFunction.message();
    assert_eq!(T::classify(false, msg, true, Some(2.0 * GRAD_STOP_PN)), T::Stalled);
    let r = record(msg, T::Stalled, 2.0 * GRAD_STOP_PN / 1.0e3);
    assert!(r.stalled);
    assert_eq!(r.termination_label(), "stalled", "a stall is its own label, unqualified");
    assert!(r.report().starts_with("elastic relax [stalled"), "{}", r.report());
}

#[test]
fn converged_is_the_gradient_stop_whatever_the_exit() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::{Exit, GRAD_STOP_PN};
    let routes = [
        (false, Exit::ConvergedGradient.message(), T::Stalled),
        (false, Exit::ConvergedFunction.message(), T::Stalled),
        (false, Exit::AbnormalLineSearch.message(), T::Abnormal),
        (true, Exit::IterationLimit.message(), T::IterationCap),
    ];
    for (cap, msg, above) in routes {
        // At or below the stop every route is converged; above it, the exit names itself.
        assert_eq!(T::classify(cap, msg, true, Some(GRAD_STOP_PN)), T::Converged, "{msg}");
        assert_eq!(T::classify(cap, msg, true, Some(0.01 * GRAD_STOP_PN)), T::Converged);
        assert_eq!(T::classify(cap, msg, true, Some(1.0001 * GRAD_STOP_PN)), above, "{msg}");
        // A non-finite energy is never converged, whatever the gradient reads.
        let not_ok = if cap { T::IterationCap } else { T::Abnormal };
        assert_eq!(T::classify(cap, msg, false, Some(0.0)), not_ok, "{msg}");
    }
    // Only the stall label sets the stall flag.
    let high = 2.0 * STALL_GRAD_RATIO;
    assert!(!record(Exit::ConvergedGradient.message(), T::Converged, high).stalled);
    assert!(!record(Exit::AbnormalLineSearch.message(), T::Abnormal, high).stalled);
    assert!(!record(Exit::IterationLimit.message(), T::IterationCap, high).stalled);
    assert!(!record(Exit::ConvergedFunction.message(), T::Converged, high).stalled);
    assert_eq!(
        record(Exit::ConvergedFunction.message(), T::Converged, high).termination_label(),
        "converged",
        "the gradient ratio qualifies no label"
    );
}

#[test]
fn a_start_already_at_a_minimum_triggers_no_stall_remedy_whatever_its_ratio() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::Exit;
    // The floor is far below any force that moves a structure, and far above rounding.
    const { assert!(STALL_REF_FLOOR < 1.0e-5 * 4.1 && STALL_REF_FLOOR > 1.0e3 * f64::EPSILON) };
    // A build at its own minimum: the start's gradient is rounding, and any end over it a
    // ratio far above the stall's; the remedies do not read it as one.
    let mut r = record(Exit::ConvergedFunction.message(), T::Converged, 1.0);
    r.grad_norm0 = 0.5 * STALL_REF_FLOOR;
    r.grad_norm = 3.0e2 * r.grad_norm0;
    assert!(r.grad_ratio() > STALL_GRAD_RATIO);
    assert!(!r.ratio_measures());
    assert!(!r.above_stall_ratio());
    assert!(!r.is_stall());
    assert_eq!(r.termination_label(), "converged");
    // Above the floor the same ratio triggers the remedies; the label is still the stop's.
    r.grad_norm0 = 2.0 * STALL_REF_FLOOR;
    r.grad_norm = 3.0e2 * r.grad_norm0;
    assert!(r.above_stall_ratio());
    assert!(!r.is_stall());
}

#[test]
fn rebasing_the_starting_norm_moves_the_remedy_trigger_not_the_label() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::Exit;
    let mut r = record(Exit::ConvergedFunction.message(), T::Converged, 0.5 * STALL_GRAD_RATIO);
    assert!(!r.above_stall_ratio());
    // A smaller starting norm (the ramp rebases to the built geometry) raises the ratio.
    r.grad_norm0 /= 4.0;
    assert!(r.above_stall_ratio(), "the trigger follows the norms");
    assert!(!r.is_stall(), "the label does not");
}

#[test]
fn the_covalent_wall_is_silent_inside_its_band_and_quadratic_beyond_it() {
    use crate::solve::elastic::WallBand;
    let pos0 = Positions::from_rows(&[[0.0; 3], [0.51, 0.0, 0.0], [1.02, 0.0, 0.0]]);
    let mut m =
        ElasticModel::new(pos0, vec![(0, 1), (1, 2)], &[10.0], None, vec![], &[], None).unwrap();
    let band = WallBand { lo: -0.11, hi: 0.14, k: 1000.0 };
    // Only the first edge is covalent; the second keeps the plain harmonic.
    assert_eq!(m.set_covalent_wall(&[true, false], band).unwrap(), 1);
    assert_eq!(m.wall, vec![Some(band), None]);
    assert!(m.set_covalent_wall(&[true; 3], band).is_err(), "mask longer than the edge list");

    // Inside the band the energy is the harmonic alone, on both edges.
    let inside = Positions::from_rows(&[[0.0; 3], [0.64, 0.0, 0.0], [1.28, 0.0, 0.0]]);
    let e = m.energy_gradient_full(&inside, false, true).energy;
    assert!((e - 2.0 * 0.5 * 10.0 * 0.13 * 0.13).abs() < 1e-12, "{e}");
    assert_eq!(m.wall_violations(&inside), (0, 1));

    // 0.05 nm above the band on the walled edge adds 1/2 k_wall over^2; the unwalled
    // edge at the same stretch does not.
    let above = Positions::from_rows(&[[0.0; 3], [0.70, 0.0, 0.0], [1.40, 0.0, 0.0]]);
    let eg = m.energy_gradient_full(&above, false, false);
    let harm = 0.5 * 10.0 * 0.19 * 0.19;
    assert!((eg.energy - (2.0 * harm + 0.5 * 1000.0 * 0.05 * 0.05)).abs() < 1e-9, "{}", eg.energy);
    assert_eq!(m.wall_violations(&above), (1, 1));
    // The wall adds k_wall * over to the force on the walled edge only.
    let f_walled = eg.grad[0].abs();
    let f_plain = eg.grad[6].abs();
    assert!((f_walled - (10.0 * 0.19 + 1000.0 * 0.05)).abs() < 1e-9, "{f_walled}");
    assert!((f_plain - 10.0 * 0.19).abs() < 1e-9, "{f_plain}");

    // Below the band, symmetrically.
    let below = Positions::from_rows(&[[0.0; 3], [0.35, 0.0, 0.0], [0.86, 0.0, 0.0]]);
    let e = m.energy_gradient_full(&below, false, false).energy;
    assert!((e - (0.5 * 10.0 * 0.16 * 0.16 + 0.5 * 1000.0 * 0.05 * 0.05)).abs() < 1e-9, "{e}");
    assert_eq!(m.wall_violations(&below), (1, 1));

    // A wall list shorter than the edge list leaves the later edges unwalled.
    m.stretch.edges.push((0, 2));
    m.stretch.k_edge.push(10.0);
    m.stretch.rest_len.push(1.02);
    let far = Positions::from_rows(&[[0.0; 3], [1.5, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let e = m.energy_gradient_full(&far, false, false).energy;
    let plain = 0.5 * 10.0 * (0.99_f64).powi(2)
        + 0.5 * 10.0 * (0.01_f64).powi(2)
        + 0.5 * 10.0 * (0.98_f64).powi(2);
    assert!((e - (plain + 0.5 * 1000.0 * (0.99 - 0.14_f64).powi(2))).abs() < 1e-9, "{e}");
}

#[test]
fn an_empty_wall_list_leaves_the_stretch_term_bit_identical() {
    let m0 = ElasticModel::new(line3(), vec![(0, 1), (1, 2)], &[2631.0], None, vec![], &[], None)
        .unwrap();
    let mut a = m0.clone();
    let mut b = m0;
    b.wall = vec![None, None];
    let p = Positions::from_rows(&[[0.0; 3], [1.3, 0.1, 0.0], [0.9, 1.2, 0.0]]);
    let (ea, ga) = a.energy_gradient(&p);
    let (eb, gb) = b.energy_gradient(&p);
    assert_eq!(ea.to_bits(), eb.to_bits());
    assert_eq!(ga, gb);
}

/// One backbone edge resting where a design drew it: far outside the deposit envelope.
fn long_linker() -> ElasticModel {
    let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0198, 0.0, 0.0]]);
    ElasticModel::new(p, vec![(0, 1)], &[crate::units::K_BACKBONE], None, vec![], &[], None)
        .unwrap()
}

/// Energy of the single edge at separation `d`.
fn at(m: &mut ElasticModel, d: f64) -> (f64, f64) {
    let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [d, 0.0, 0.0]]);
    let (e, g) = m.energy_gradient(&p);
    (e, g[3])
}

#[test]
fn an_ss_linker_edge_is_free_below_its_absolute_ceiling_and_quadratic_above() {
    let mut m = long_linker();
    // At rest 1.0198 nm the two-sided spring is at zero and the rest-relative wall band
    // [rest - 0.11, rest + 0.24] does not fire — the defect the flag addresses.
    m.set_covalent_wall(&[true], crate::pipeline::covalent_wall_band()).unwrap();
    let (e_before, g_before) = at(&mut m, 1.0198);
    assert_eq!(e_before, 0.0, "the drawn length is at rest, so nothing prices it");
    assert_eq!(g_before, 0.0);

    let n = m
        .set_ss_linker_edges(
            &[true],
            crate::units::SS_LINKER_K_RATIO,
            crate::units::SS_LINKER_STEP_UPPER_NM,
            crate::units::COVALENT_STEP_LOWER_NM,
            crate::units::K_COVALENT_WALL,
        )
        .unwrap();
    assert_eq!(n, 1);
    // Free anywhere between the covalent floor and the ceiling, whatever the rest says.
    for d in [0.45, 0.51, 0.70, 0.861] {
        let (e, g) = at(&mut m, d);
        assert_eq!(e, 0.0, "a linker at {d} nm must be free");
        assert_eq!(g, 0.0);
    }
    // Above the ceiling: quadratic at the SOFTENED stiffness, not the full backbone one.
    let k_ss = crate::units::K_BACKBONE * crate::units::SS_LINKER_K_RATIO;
    let over = 1.0198 - crate::units::SS_LINKER_STEP_UPPER_NM;
    let (e_long, _) = at(&mut m, 1.0198);
    assert!(
        (e_long - 0.5 * k_ss * over * over).abs() < 1e-9,
        "expected the softened one-sided quadratic, got {e_long}"
    );
    assert!(e_long > 0.0, "the drawn length is now priced: {e_long} pN*nm");
    // Below the ABSOLUTE floor the wall fires, so a freed step cannot collapse.
    let (e_short, g_short) = at(&mut m, 0.30);
    assert!(e_short > 0.0 && g_short != 0.0, "the absolute floor must hold: {e_short}");
}

#[test]
fn no_ss_ceiling_reproduces_the_two_sided_energy_bit_for_bit() {
    let mut a = long_linker();
    let mut b = long_linker();
    b.ss_ceiling = vec![None];
    for d in [0.3, 0.51, 0.9, 1.4] {
        let (ea, ga) = at(&mut a, d);
        let (eb, gb) = at(&mut b, d);
        assert_eq!(ea.to_bits(), eb.to_bits(), "at {d} nm");
        assert_eq!(ga.to_bits(), gb.to_bits(), "at {d} nm");
    }
}

/// A test term with a nonlinear, position-dependent energy spread over every coordinate.
#[derive(Debug, Clone)]
struct Wobble(f64);

impl Term for Wobble {
    fn name(&self) -> &'static str {
        "wobble"
    }
    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let mut e = 0.0;
        for i in 0..pos.len() {
            let p = pos.row(i);
            let s = (self.0 * p[0]).sin() * (p[1] + 0.3 * p[2]);
            e += s * s;
            grad[3 * i] += 2.0 * s * self.0 * (self.0 * p[0]).cos() * (p[1] + 0.3 * p[2]);
            grad[3 * i + 1] += 2.0 * s * (self.0 * p[0]).sin();
            grad[3 * i + 2] += 2.0 * s * 0.3 * (self.0 * p[0]).sin();
        }
        e
    }
    fn box_clone(&self) -> Box<dyn Term> {
        Box::new(self.clone())
    }
}

#[test]
fn terms_evaluated_in_parallel_give_the_serial_bits() {
    let n = PARALLEL_TERMS_MIN_NT + 17;
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 * 0.37;
            [t.cos() * 3.0 + 0.001 * i as f64, t.sin() * 3.0, 0.34 * i as f64]
        })
        .collect();
    let pos0 = Positions::from_rows(&rows);
    let edges: Vec<(usize, usize)> = (0..n - 1).map(|i| (i, i + 1)).collect();
    let k = vec![crate::units::K_BACKBONE; edges.len()];
    let mut m = ElasticModel::new(pos0, edges, &k, None, vec![], &[], None).expect("model");
    m.terms.capsule = Some(Box::new(Wobble(0.7)));
    m.terms.crossover = Some(Box::new(Wobble(1.3)));
    m.terms.kl_coax = Some(Box::new(Wobble(2.9)));
    let moved: Vec<[f64; 3]> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| [r[0] + 0.01 * (i % 7) as f64, r[1] - 0.02, r[2]])
        .collect();
    let pos = Positions::from_rows(&moved);
    // per_vertex forces the serial path; without it this size takes the parallel one.
    let serial = m.energy_gradient_full(&pos, true, true);
    let parallel = m.energy_gradient_full(&pos, false, true);
    assert_eq!(serial.energy.to_bits(), parallel.energy.to_bits());
    assert!(serial.grad.iter().zip(&parallel.grad).all(|(a, b)| a.to_bits() == b.to_bits()));
    assert_eq!(serial.terms, parallel.terms, "the itemization keeps the serial order");
}

#[test]
fn the_evaluator_gives_the_serial_bits_on_standing_threads() {
    let n = crate::solve::pool::POOL_MIN_NT + 17;
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 * 0.37;
            [t.cos() * 3.0 + 0.001 * i as f64, t.sin() * 3.0, 0.34 * i as f64]
        })
        .collect();
    let pos0 = Positions::from_rows(&rows);
    let edges: Vec<(usize, usize)> = (0..n - 1).map(|i| (i, i + 1)).collect();
    let k = vec![crate::units::K_BACKBONE; edges.len()];
    let mut m = ElasticModel::new(pos0, edges, &k, None, vec![], &[], None).expect("model");
    m.terms.capsule = Some(Box::new(Wobble(0.7)));
    m.terms.crossover = Some(Box::new(Wobble(1.3)));
    m.terms.kl_coax = Some(Box::new(Wobble(2.9)));
    let moved: Vec<[f64; 3]> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| [r[0] + 0.01 * (i % 7) as f64, r[1] - 0.02, r[2]])
        .collect();
    let pos = Positions::from_rows(&moved);
    let serial = m.energy_gradient_full(&pos, false, false);
    // This size takes the standing threads wherever the machine has a second core.
    let (pooled, again) = m.with_evaluator(|eval| (eval(&pos), eval(&pos0_like(&rows))));
    assert_eq!(serial.energy.to_bits(), pooled.energy.to_bits());
    assert!(serial.grad.iter().zip(&pooled.grad).all(|(a, b)| a.to_bits() == b.to_bits()));
    let at_rows = m.energy_gradient_full(&pos0_like(&rows), false, false);
    assert_eq!(at_rows.energy.to_bits(), again.energy.to_bits(), "a second evaluation");
    assert!(at_rows.grad.iter().zip(&again.grad).all(|(a, b)| a.to_bits() == b.to_bits()));
    // The terms are back on the model afterwards.
    assert_eq!(m.terms.attached_mut().len(), 3);
    assert_eq!(
        m.energy_gradient_full(&pos, false, false).energy.to_bits(),
        serial.energy.to_bits()
    );
}

fn pos0_like(rows: &[[f64; 3]]) -> Positions {
    Positions::from_rows(rows)
}
