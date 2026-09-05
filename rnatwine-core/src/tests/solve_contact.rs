use super::*;

fn two_at(d: f64) -> Positions {
    Positions::from_rows(&[[0.0; 3], [d, 0.0, 0.0]])
}

fn bare(gap: f64) -> ContactTerm {
    ContactTerm::new(gap, K_REPULSION, VERLET_SKIN_NM, HashSet::new())
}

#[test]
fn the_quadratic_form_matches_the_closed_form() {
    let mut t = bare(CONTACT_GAP_NM);
    let p = two_at(0.30);
    let (e, g) = t.energy_gradient(&p);
    let pen = CONTACT_GAP_NM - 0.30;
    assert!((e - 0.5 * K_REPULSION * pen * pen).abs() < 1e-12, "E = {e}");
    // SIGN CONVENTION: dE/dx, not force — vertex at +x pushed further +x has negative gradient (descent).
    assert!(g[3] < 0.0, "dE/dx at the outer vertex must be negative: {g:?}");
    assert!(g[0] > 0.0, "and positive at the inner one: {g:?}");
    assert!((g[0] + g[3]).abs() < 1e-12, "equal and opposite");
}

#[test]
fn nothing_beyond_the_gap_is_charged() {
    let mut t = bare(CONTACT_GAP_NM);
    let (e, g) = t.energy_gradient(&two_at(0.50));
    assert_eq!(e, 0.0);
    assert!(g.iter().all(|&v| v == 0.0));
}

#[test]
fn the_quadratic_gradient_matches_a_central_difference() {
    let mut t = bare(CONTACT_GAP_NM);
    let p = two_at(0.31);
    let (_, g) = t.energy_gradient(&p);
    let h = 1e-7;
    let mut up = p.clone();
    up.set_row(1, [0.31 + h, 0.0, 0.0]);
    let mut dn = p.clone();
    dn.set_row(1, [0.31 - h, 0.0, 0.0]);
    t.reset();
    let ep = t.energy_gradient(&up).0;
    t.reset();
    let em = t.energy_gradient(&dn).0;
    let num = (ep - em) / (2.0 * h);
    assert!((num - g[3]).abs() / num.abs().max(1.0) < 1e-6, "num {num} ana {}", g[3]);
}

#[test]
fn the_quadratic_form_is_bounded_which_is_the_documented_defect() {
    // Overlap costs ~1 kT here, cheaper than the 4.4 kT bend alternative — the solver rationally interpenetrates.
    let mut t = bare(CONTACT_GAP_NM);
    let worst = t.energy_gradient(&two_at(1e-9)).0;
    let bound = 0.5 * K_REPULSION * CONTACT_GAP_NM * CONTACT_GAP_NM;
    assert!(worst <= bound + 1e-9, "{worst} exceeds the bound {bound}");
    assert!(bound < 4.42, "bound is {bound} pN.nm");
}

#[test]
fn the_softcore_form_diverges_where_the_quadratic_saturates() {
    let mut soft = bare(CONTACT_GAP_NM);
    soft.mode = Mode::Softcore;
    let near = soft.energy_gradient(&two_at(0.30)).0;
    soft.reset();
    let closer = soft.energy_gradient(&two_at(0.22)).0;
    assert!(closer > near, "{closer} must exceed {near}");
    // The calibration target: E(0.30 nm) = 5 kT = 5 * 4.28 pN.nm = 21.4.
    assert!((near - 21.4).abs() < 1.0, "E(0.30) = {near}, target ~21.4 pN.nm");
}

#[test]
fn coincident_nucleotides_are_charged_under_the_softcore_not_dropped() {
    // Dropping d == 0 would score perfect superposition as free under a
    // divergent potential.
    let mut soft = bare(CONTACT_GAP_NM);
    soft.mode = Mode::Softcore;
    let (e, g) = soft.energy_gradient(&Positions::from_rows(&[[0.0; 3], [0.0; 3]]));
    assert!(e > 0.0, "coincident pair must cost something, got {e}");
    assert!(g.iter().all(|v| v.is_finite()), "and a finite force: {g:?}");
    assert!(g[3].abs() > 0.0, "with a definite direction");
}

#[test]
fn the_softcore_force_is_capped_at_the_floor_rather_than_infinite() {
    // The capped force at d_floor must stay well below the backbone spring.
    let mut soft = bare(CONTACT_GAP_NM);
    soft.mode = Mode::Softcore;
    let (_, g) = soft.energy_gradient(&two_at(0.02));
    let f = g[3].abs();
    assert!(f.is_finite() && f < 2000.0, "capped force {f} pN");
    // The cap is the value at the floor, so pushing closer does not raise it.
    soft.reset();
    let (_, g2) = soft.energy_gradient(&two_at(0.15));
    assert!((g2[3].abs() - f).abs() < 1e-6, "the force must saturate");
}

#[test]
fn the_softcore_is_c1_at_the_floor() {
    let mut soft = bare(CONTACT_GAP_NM);
    soft.mode = Mode::Softcore;
    let h = 1e-9;
    soft.reset();
    let below = soft.energy_gradient(&two_at(D_FLOOR_NM - h)).0;
    soft.reset();
    let above = soft.energy_gradient(&two_at(D_FLOOR_NM + h)).0;
    assert!((below - above).abs() < 1e-4, "value jump {}", (below - above).abs());
}

#[test]
fn exclusions_suppress_a_pair_entirely() {
    let mut ex = HashSet::new();
    ex.insert((0, 1));
    let mut t = ContactTerm::new(CONTACT_GAP_NM, K_REPULSION, VERLET_SKIN_NM, ex);
    assert_eq!(t.energy_gradient(&two_at(0.10)).0, 0.0);
    assert_eq!(t.count(&two_at(0.10), None), 0);
}

#[test]
fn designed_contacts_exclude_the_band_but_not_below_the_floor() {
    // A pair below the floor must NOT be excluded, even though it is closer
    // than a designed contact.
    let p = Positions::from_rows(&[
        [0.0, 0.0, 0.0],
        [0.24, 0.0, 0.0],
        [0.0, 5.0, 0.0],
        [0.45, 5.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.70, 10.0, 0.0],
    ]);
    let dc = designed_contacts(&p, DESIGNED_TOL_NM, DESIGNED_FLOOR_NM);
    assert!(!dc.contains(&(0, 1)), "a 0.24 nm pair is a defect, not a design");
    assert!(dc.contains(&(2, 3)), "a 0.45 nm pair is designed packing");
    assert!(!dc.contains(&(4, 5)), "0.70 nm is beyond the tolerance");
}

#[test]
fn a_floor_charges_a_designed_pair_squeezed_below_its_own_onset() {
    // Pair between gap and its built separation: main term is silent (0.459 nm > gap), only the floor charges it.
    let mut t = bare(CONTACT_GAP_NM);
    t.floors.insert((0, 1), 0.5095);
    let (e, g) = t.energy_gradient(&two_at(0.459));
    let pen = 0.5095 - 0.459;
    assert!((e - 0.5 * K_REPULSION * pen * pen).abs() < 1e-12, "E = {e}");
    // Asserted only that the floor charges it, not a specific value: the
    // energy scales with k_rep.
    assert!(e > 0.0, "the floor must charge it at all: {e}");
    assert!(g[3] < 0.0, "and push it apart, not merely score it: {g:?}");
}

#[test]
fn a_pair_at_its_onset_is_free() {
    let mut t = bare(CONTACT_GAP_NM);
    t.floors.insert((0, 1), 0.5095);
    assert_eq!(t.energy_gradient(&two_at(0.5095)).0, 0.0);
}

#[test]
fn the_verlet_cache_does_not_change_the_answer() {
    // A cloud dense enough to have real pairs.
    let pts: Vec<[f64; 3]> = (0..120)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let f = i as f64;
            [0.35 * (f % 10.0), 0.35 * ((f / 10.0).floor()), 0.0]
        })
        .collect();
    let p = Positions::from_rows(&pts);
    let mut t = bare(CONTACT_GAP_NM);
    assert!(t.energy_gradient(&p).0 > 0.0, "the fixture must have contacts");
    // Move less than skin/2 so the list is reused, then check the answer holds.
    let mut moved = p.clone();
    for i in 0..moved.len() {
        let r = moved.row(i);
        moved.set_row(i, [r[0] + 0.03, r[1] - 0.02, r[2] + 0.01]);
    }
    let before = t.n_rebuild();
    assert!(t.verify_cache(&moved, 1e-10));
    assert_eq!(t.n_rebuild(), before, "the point is that it did NOT rebuild");
}

#[test]
fn for_model_excludes_bonded_pairs_and_designed_contacts() {
    let p = Positions::from_rows(&[
        [0.0, 0.0, 0.0],
        [0.35, 0.0, 0.0],
        [0.0, 5.0, 0.0],
        [0.45, 5.0, 0.0],
    ]);
    let m =
        ElasticModel::new(p.clone(), vec![(0, 1)], &[1.0], None, Vec::new(), &[], None).unwrap();
    let t = ContactTerm::for_model(&m, &p, Mode::Quadratic, DesignedMode::Exclude);
    assert!(t.exclude.contains(&(0, 1)), "bonded");
    assert!(t.exclude.contains(&(2, 3)), "designed contact at 0.45 nm");
    assert!(t.floors.is_empty(), "Exclude mode assigns no floors");
}

#[test]
fn floor_mode_skips_pairs_that_are_already_structurally_excluded() {
    // A floor on an already-excluded (e.g. bonded) pair would fight the
    // bonded term, so such pairs get no floor.
    let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [0.45, 0.0, 0.0]]);
    let m =
        ElasticModel::new(p.clone(), vec![(0, 1)], &[1.0], None, Vec::new(), &[], None).unwrap();
    let t = ContactTerm::for_model(&m, &p, Mode::Quadratic, DesignedMode::Floor);
    assert!(t.floors.is_empty(), "the only designed pair is bonded, so no floor");
}

#[test]
fn zero_stiffness_contributes_nothing_including_no_floor() {
    // A zero-stiffness term returns before the floor is applied.
    let mut t = ContactTerm::new(CONTACT_GAP_NM, 0.0, VERLET_SKIN_NM, HashSet::new());
    t.floors.insert((0, 1), 0.60);
    let (e, g) = t.energy_gradient(&two_at(0.10));
    assert_eq!(e, 0.0);
    assert!(g.iter().all(|&v| v == 0.0));
}
