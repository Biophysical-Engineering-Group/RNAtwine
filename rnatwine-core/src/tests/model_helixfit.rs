use super::*;
use crate::linalg::det;

#[test]
fn the_ideal_duplex_has_the_declared_radius_rise_twist_and_stagger() {
    let p = HelixParams::default();
    let (a, b) = ideal_duplex(11, p).expect("11 bp");
    assert_eq!(a.len(), 11);
    // Radius: both strands orbit at r_bb.
    for (x, y) in a.iter().zip(b.iter()) {
        assert!((x[0].hypot(x[1]) - p.r_bb).abs() < 1e-12);
        assert!((y[0].hypot(y[1]) - p.r_bb).abs() < 1e-12);
    }
    // Rise and stagger.
    for k in 0..11 {
        assert!((a[k][2] - p.rise * k as f64).abs() < 1e-12);
        assert!((b[k][2] - (p.rise * k as f64 + p.stagger)).abs() < 1e-12);
    }
    // `atan2` returns (-pi, pi], so consecutive differences must be wrapped: at
    // 32.73 deg/bp the 6th step crosses +180 and reads -327.27 unwrapped.
    let ang = |v: Vec3| v[1].atan2(v[0]);
    let wrap = crate::solve::curl::wrap180;
    for k in 0..10 {
        let d = wrap((ang(a[k + 1]) - ang(a[k])).to_degrees());
        assert!((d - p.twist_deg).abs() < 1e-9, "step {k}: {d}");
    }
    // Strand phase offset.
    let d = wrap((ang(b[0]) - ang(a[0])).to_degrees());
    assert!((d - AFORM_DELTA_DEG).abs() < 1e-9, "{d}");
    assert!(ideal_duplex(0, p).is_err());
}

#[test]
fn this_modules_rise_differs_from_the_energy_terms_rise() {
    // Pinned so a later change cannot silently unify these: one affects
    // the exporter's geometry, the other the solved energy.
    assert_eq!(AFORM_RISE_NM, 0.2800);
    assert_eq!(crate::model::stacking::AFORM_RISE_NM, 0.281);
    assert_eq!(crate::solve::twist::RISE_NM, 0.281);
    assert_ne!(AFORM_RISE_NM, crate::solve::twist::RISE_NM);
}

#[test]
fn fitting_a_transformed_ideal_duplex_recovers_the_transform_exactly() {
    let p = HelixParams::default();
    let (ia, ib) = ideal_duplex(11, p).expect("11 bp");
    // A known rotation and translation.
    let axis = crate::linalg::normalized([0.3, -0.7, 0.6], 0.0).unwrap();
    let r = crate::linalg::rot_a_to_b([0.0, 0.0, 1.0], axis);
    let t = [1.5, -2.0, 0.25];
    let mut rows: Vec<Vec3> = Vec::new();
    for &c in ia.iter().chain(ib.iter()) {
        rows.push(crate::linalg::add(mat_vec(&r, c), t));
    }
    let pos = Positions::from_rows(&rows);
    let seg: Vec<(usize, usize)> = (0..11).map(|k| (k, 11 + k)).collect();
    let fit = fit_segment(&pos, &seg, Some(0), p).expect("fit");
    assert!(fit.rmsd_nm < 1e-12, "exact duplex should fit exactly: {}", fit.rmsd_nm);
    assert_eq!(fit.n_bp, 11);
    assert_eq!(fit.stack, Some(0));
    // The recovered axis is the applied one.
    let got = fit.axis();
    for k in 0..3 {
        assert!((got[k] - axis[k]).abs() < 1e-10, "{got:?} vs {axis:?}");
    }
    // Proper rotation, no reflection — a mirrored duplex must not fit well.
    assert!((det(&fit.rotation) - 1.0).abs() < 1e-12);
}

#[test]
fn a_mirrored_duplex_does_not_fit_because_the_alignment_refuses_reflections() {
    let p = HelixParams::default();
    let (ia, ib) = ideal_duplex(11, p).expect("11 bp");
    // Mirror through the xy plane: same bond lengths, opposite handedness.
    let rows: Vec<Vec3> = ia.iter().chain(ib.iter()).map(|&c| [c[0], c[1], -c[2]]).collect();
    let pos = Positions::from_rows(&rows);
    let seg: Vec<(usize, usize)> = (0..11).map(|k| (k, 11 + k)).collect();
    let fit = fit_segment(&pos, &seg, None, p).expect("fit");
    assert!(
        fit.rmsd_nm > 0.3,
        "a mirrored duplex must NOT fit an ideal one, got rmsd {}",
        fit.rmsd_nm
    );
    assert!((det(&fit.rotation) - 1.0).abs() < 1e-12, "still proper");
}

#[test]
fn place_and_unplace_round_trip() {
    let p = HelixParams::default();
    let (ia, ib) = ideal_duplex(8, p).expect("8 bp");
    let axis = crate::linalg::normalized([0.1, 0.2, 0.97], 0.0).unwrap();
    let r = crate::linalg::rot_a_to_b([0.0, 0.0, 1.0], axis);
    let rows: Vec<Vec3> = ia
        .iter()
        .chain(ib.iter())
        .map(|&c| crate::linalg::add(mat_vec(&r, c), [0.4, 0.5, 0.6]))
        .collect();
    let pos = Positions::from_rows(&rows);
    let seg: Vec<(usize, usize)> = (0..8).map(|k| (k, 8 + k)).collect();
    let fit = fit_segment(&pos, &seg, None, p).expect("fit");
    let back = unplace(&fit, &place(&fit, &ia));
    for (a, b) in ia.iter().zip(back.iter()) {
        for k in 0..3 {
            assert!((a[k] - b[k]).abs() < 1e-10, "{a:?} vs {b:?}");
        }
    }
}

#[test]
fn fit_all_skips_short_segments_and_labels_each_fit_with_its_own_stack() {
    let p = HelixParams::default();
    let (ia, ib) = ideal_duplex(11, p).expect("11 bp");
    let rows: Vec<Vec3> = ia.iter().chain(ib.iter()).copied().collect();
    let pos = Positions::from_rows(&rows);
    let full: Vec<(usize, usize)> = (0..11).map(|k| (k, 11 + k)).collect();
    let segs = vec![full.clone(), full[..3].to_vec(), full.clone()];
    let fits = fit_all(&pos, &segs, 4, p).expect("fits");
    assert_eq!(fits.len(), 2, "the 3-bp segment is skipped");
    assert_eq!(fits[0].stack, Some(0));
    assert_eq!(fits[1].stack, Some(2), "stack index, not position in the result");
}

#[test]
fn axis_direction_spans_a_full_turn_by_default() {
    let p = HelixParams::default();
    let (ia, ib) = ideal_duplex(12, p).expect("12 bp");
    let mids: Vec<Vec3> = ia
        .iter()
        .zip(ib.iter())
        .map(|(&a, &b)| crate::linalg::scale(crate::linalg::add(a, b), 0.5))
        .collect();
    // Over 11 steps — one helical turn — the chord recovers +z closely, because
    // the spiral closes.
    let over_turn = axis_direction(&mids, 0, 11).expect("12 midpoints");
    let turn_tilt = over_turn[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    // Over 3 steps it measures the spiral instead, and is visibly worse.
    let short = axis_direction(&mids, 0, 3).expect("chord");
    let short_tilt = short[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    assert!(
        short_tilt > 2.0 * turn_tilt,
        "a sub-turn chord ({short_tilt:.2} deg) must be worse than a full turn \
             ({turn_tilt:.2} deg) — this is why the default span is 11"
    );
    assert!(axis_direction(&mids, 0, 0).is_none());
    assert!(axis_direction(&[], 0, 11).is_none());
}

#[test]
fn the_derived_rung_agrees_with_the_kissing_loop_target() {
    // The cross-check that makes `duplex_rests` a derivation rather than a third
    // tabulation: `KL_TARGET_NM` is reached by an unrelated route (the formed
    // kissing-loop separation), so agreement means the two describe one geometry on one
    // footing. A failure here says the coarse-site footing moved, and must not be
    // absorbed by widening the bound.
    let r = duplex_rests(HelixParams::default());
    println!(
        "derived rung {:.6} nm, KL_TARGET_NM {:.6}, difference {:.3e} nm; diagonalT {:.6}, \
         diagonalB {:.6}",
        r.rung_nm,
        crate::units::KL_TARGET_NM,
        r.rung_nm - crate::units::KL_TARGET_NM,
        r.diagonal_t_nm,
        r.diagonal_b_nm
    );
    assert!(
        (r.rung_nm - crate::units::KL_TARGET_NM).abs() < 1e-3,
        "rung {} vs KL_TARGET_NM {}",
        r.rung_nm,
        crate::units::KL_TARGET_NM
    );
    // The rung is also what `validate` judges a built pair against.
    assert_eq!(crate::analysis::validate::RUNG_TARGET_NM, crate::units::KL_TARGET_NM);
    // Ordering, which the two diagonal classes exist to distinguish: the twist-dominant
    // diagonal spans the wide groove, the bend-sensitive one the narrow.
    assert!(r.diagonal_t_nm > r.rung_nm && r.rung_nm > r.diagonal_b_nm, "{r:?}");
}

#[test]
fn the_derived_rests_follow_the_shape_parameters() {
    // Derived, not tabulated: widening the duplex widens all three.
    let mut p = HelixParams::default();
    let base = duplex_rests(p);
    p.r_bb += 0.05;
    let wider = duplex_rests(p);
    assert!(wider.rung_nm > base.rung_nm, "{} vs {}", wider.rung_nm, base.rung_nm);
    assert!(wider.diagonal_t_nm > base.diagonal_t_nm);
    assert!(wider.diagonal_b_nm > base.diagonal_b_nm);
}
