use super::*;
use crate::model::helixfit::ideal_duplex;

/// A cell holding the first `n_bp` base pairs of an ideal A-form duplex: the geometry
/// every bound here is derived from, so it must pass every check.
fn ideal_cell(n_bp: usize) -> MotifCell {
    let p = HelixParams::default();
    let (a, b) = ideal_duplex(n_bp, p).expect("in range");
    // Strand A is 0..n_bp and strand B is 100..100+n_bp, so the two are not covalent
    // neighbours of each other, as two strands of one cell are not.
    let sites: Vec<usize> = (0..n_bp).chain(100..100 + n_bp).collect();
    let mut coords = a;
    coords.extend(b);
    // `ideal_duplex` returns partner-aligned strands, so pair k is (k, n_bp + k) in the
    // concatenated coordinate list, which is the `(min, max)` convention the reader uses.
    let pairs: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
    MotifCell {
        row: 1,
        col: 2,
        motif_type: "Motif".into(),
        autopairing: false,
        sites,
        sequence: "A".repeat(2 * n_bp),
        coords_nm: coords,
        pairs,
        n_missing_coords: 0,
        lock_coords: false,
        measured: false,
    }
}

#[test]
fn the_ideal_duplex_passes_every_check() {
    let v = check(&ideal_cell(6), HelixParams::default());
    assert!(v.passes(), "{}", v.line());
    let (n, med, lo, hi) = v.steps.expect("two strands of six carry ten steps");
    assert_eq!(n, 10);
    let want = crate::model::helixfit::strand_step_nm(HelixParams::default());
    for x in [med, lo, hi] {
        assert!((x - want).abs() < 1e-9, "{x} vs {want}");
    }
    let (pmin, pmax) = v.pairs_nm.expect("six declared pairs");
    let rung = duplex_rests(HelixParams::default()).rung_nm;
    assert!((pmin - rung).abs() < 1e-9 && (pmax - rung).abs() < 1e-9);
    // The closest two unbonded, unpaired sites of an ideal duplex come is the
    // bend-sensitive diagonal, which is exactly the floor a declared pair must clear.
    let want = ideal_closest_non_neighbour_nm(HelixParams::default());
    assert!((v.closest_non_neighbour_nm - want).abs() < 1e-9, "{}", v.closest_non_neighbour_nm);
}

#[test]
fn a_cell_the_export_did_not_finish_placing_is_refused_before_anything_is_measured() {
    let mut c = ideal_cell(6);
    c.n_missing_coords = 4;
    let v = check(&c, HelixParams::default());
    assert_eq!(v.defects, vec![MotifDefect::MissingCoords { n_missing: 4, n_sites: 12 }]);
    assert!(v.steps.is_none(), "no coordinate is read after this check fails");
    assert!(v.line().contains("4 of 12"));

    // A short coordinate list is the same failure by another route.
    let mut c = ideal_cell(6);
    c.coords_nm.truncate(9);
    let v = check(&c, HelixParams::default());
    assert_eq!(v.defects, vec![MotifDefect::MissingCoords { n_missing: 3, n_sites: 12 }]);
}

#[test]
fn a_non_finite_coordinate_is_refused() {
    let mut c = ideal_cell(6);
    c.coords_nm[3] = [f64::NAN; 3];
    let v = check(&c, HelixParams::default());
    assert_eq!(v.defects, vec![MotifDefect::NonFiniteCoord { n: 1 }]);
}

#[test]
fn a_backbone_step_no_bond_can_span_is_refused() {
    // Pull the last site of one strand away: exactly one covalent step is affected, and
    // it leaves the deposit envelope at the long end.
    let mut c = ideal_cell(6);
    c.coords_nm[5][2] += 0.5;
    let v = check(&c, HelixParams::default());
    let Some(MotifDefect::BackboneStep { n_outside, n_steps, max_nm, .. }) =
        v.defects.iter().find(|d| matches!(d, MotifDefect::BackboneStep { .. })).cloned()
    else {
        panic!("expected a backbone-step defect, got {:?}", v.defects);
    };
    assert_eq!((n_outside, n_steps), (1, 10), "the one step that site ends");
    assert!(max_nm > crate::units::COVALENT_STEP_UPPER_NM);
    assert!(!v.passes());
}

#[test]
fn a_declared_pair_wider_than_any_base_pair_is_refused() {
    let mut c = ideal_cell(6);
    // Move one partner across the duplex, keeping its own backbone steps legal by
    // declaring the pair against a site a rung and a step away instead.
    c.pairs[0] = (0, 11);
    let v = check(&c, HelixParams::default());
    assert!(!v.passes(), "{v:?}");
    let Some(MotifDefect::PairWidth { n_outside, n_pairs, max_nm, .. }) =
        v.defects.iter().find(|d| matches!(d, MotifDefect::PairWidth { .. })).cloned()
    else {
        panic!("expected a pair-width defect, got {:?}", v.defects);
    };
    assert_eq!((n_outside, n_pairs), (1, 6));
    assert!(max_nm > widest_pair_nm(HelixParams::default()));
}

#[test]
fn a_declared_geometry_that_clashes_with_itself_is_refused() {
    let mut c = ideal_cell(6);
    // Put two sites that are neither bonded nor paired on top of each other.
    c.coords_nm[9] = c.coords_nm[0];
    let v = check(&c, HelixParams::default());
    let Some(MotifDefect::SelfClash { n, closest_nm }) =
        v.defects.iter().find(|d| matches!(d, MotifDefect::SelfClash { .. })).cloned()
    else {
        panic!("expected a self-clash defect, got {:?}", v.defects);
    };
    assert!(n >= 1);
    assert!(closest_nm < crate::analysis::report::CLASH_HARD_NM);
}

#[test]
fn every_bound_comes_from_the_ideal_duplex_and_they_are_ordered() {
    let p = HelixParams::default();
    let r = duplex_rests(p);
    let floor = ideal_closest_non_neighbour_nm(p);
    let ceil = widest_pair_nm(p);
    assert!((floor - r.diagonal_b_nm).abs() < 1e-12);
    assert!((ceil - (r.rung_nm + crate::model::helixfit::strand_step_nm(p))).abs() < 1e-12);
    // The band has to contain the ideal rung, or the check would reject a plain duplex.
    assert!(floor < r.rung_nm && r.rung_nm < ceil, "{floor} {} {ceil}", r.rung_nm);
    // And the floor has to sit above the clash cutoff, or a clashing pair could pass.
    assert!(floor > crate::analysis::report::CLASH_HARD_NM);
}
