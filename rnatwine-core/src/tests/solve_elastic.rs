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
    r.stalled = r.stall_by_ratio();
    r
}

#[test]
fn a_function_reduction_exit_above_the_ratio_is_a_stall_and_says_so() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::Exit;
    let r = record(Exit::ConvergedFunction.message(), T::Converged, 2.0 * STALL_GRAD_RATIO);
    assert!(r.stalled);
    assert_eq!(r.termination, T::Converged, "the label itself is unchanged");
    assert_eq!(
        r.termination_label(),
        format!("converged (stalled: grad ratio {:.1e})", r.grad_ratio())
    );
    assert!(
        r.report().starts_with("elastic relax [converged (stalled: grad ratio"),
        "{}",
        r.report()
    );
}

#[test]
fn only_the_function_reduction_exit_can_stall() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::Exit;
    let high = 2.0 * STALL_GRAD_RATIO;
    // The same ratio under every other exit reads no stall.
    assert!(!record(Exit::ConvergedGradient.message(), T::Converged, high).stalled);
    assert!(!record(Exit::AbnormalLineSearch.message(), T::Abnormal, high).stalled);
    assert!(!record(Exit::IterationLimit.message(), T::IterationCap, high).stalled);
    // And the function-reduction exit at or below the ratio is a minimum.
    assert!(!record(Exit::ConvergedFunction.message(), T::Converged, STALL_GRAD_RATIO).stalled);
    assert!(
        !record(Exit::ConvergedFunction.message(), T::Converged, 0.1 * STALL_GRAD_RATIO).stalled
    );
    assert_eq!(
        record(Exit::ConvergedFunction.message(), T::Converged, 0.1 * STALL_GRAD_RATIO)
            .termination_label(),
        "converged"
    );
}

#[test]
fn rebasing_the_starting_norm_moves_the_stall_reading() {
    use crate::model::Termination as T;
    use crate::solve::lbfgs::Exit;
    let mut r = record(Exit::ConvergedFunction.message(), T::Converged, 0.5 * STALL_GRAD_RATIO);
    assert!(!r.stalled);
    // A smaller starting norm (the ramp rebases to the built geometry) raises the ratio.
    r.grad_norm0 /= 4.0;
    assert!(r.stall_by_ratio(), "the reading follows the norms, not the stored flag");
    assert!(!r.stalled, "until recomputed");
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
