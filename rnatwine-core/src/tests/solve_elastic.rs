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
