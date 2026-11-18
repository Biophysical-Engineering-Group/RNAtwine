use super::*;

fn unit(key: &str, gap: f64, twist: f64, formed: bool) -> KlUnit {
    KlUnit {
        key: key.into(),
        members: vec![],
        pairs: vec![],
        gap_ang: gap,
        twist_error_deg: twist,
        formed,
        was_closed: true,
        declared_open: false,
        left_open: false,
    }
}

#[test]
fn body_loops_closed_in_gap_but_out_of_twist_classify_as_mis_registered_not_open() {
    // Rung gaps closing near 10.03 A with twist errors of 17-18 deg against a
    // 5 deg tolerance must classify as mis-registered, not open or failed.
    for twist in [17.1, 17.2, 17.3] {
        let u = unit("body", 10.031, twist, false);
        assert_eq!(u.failure_mode(), FailureMode::MisRegistered, "twist {twist}");
        assert!(u.describe().contains("gap 10.031"));
        assert!(u.describe().contains("twist err"));
    }
}

#[test]
fn a_clasp_loop_is_a_separate_population_from_the_body_loops() {
    // Clasp loops (small gap, large twist) are a separate population from body loops — don't pool into one mean.
    let clasp = unit("clasp", 9.780, 80.707, false);
    assert_eq!(clasp.failure_mode(), FailureMode::Travelled);

    let scene_kls: Vec<KlUnit> = vec![
        unit("b1", 10.031, 17.2, false),
        unit("b2", 10.031, 17.3, false),
        unit("b3", 10.031, 17.2, false),
        unit("b4", 10.031, 17.3, false),
        clasp,
    ];
    let mut groups: HashMap<FailureMode, usize> = HashMap::new();
    for u in &scene_kls {
        *groups.entry(u.failure_mode()).or_default() += 1;
    }
    assert_eq!(groups.get(&FailureMode::MisRegistered), Some(&4));
    assert_eq!(groups.get(&FailureMode::Travelled), Some(&1));
    // The pooled mean must never be reported alone: it describes neither
    // population it was averaged from.
    let pooled: f64 =
        scene_kls.iter().map(|u| u.twist_error_deg).sum::<f64>() / scene_kls.len() as f64;
    assert!((29.0..31.0).contains(&pooled));
}

#[test]
fn a_genuinely_open_bkl_loop_is_not_called_mis_registered() {
    // A genuinely open loop's max rung gap can exceed what its mean gap would
    // suggest; either way it must not land in the closed-gap population.
    for gap in [24.18, 24.63, 15.80, 16.06] {
        assert_eq!(unit("open", gap, 60.0, false).failure_mode(), FailureMode::GapOpen);
    }
}

#[test]
fn formed_wins_over_every_other_classification() {
    assert_eq!(unit("k", 10.0, 1.0, true).failure_mode(), FailureMode::Formed);
}

#[test]
fn curvature_skips_triples_that_span_a_strand_break() {
    // A break is not a bend: two straight segments meeting at a break must
    // not register as a sharp bend at the join.
    let mut p: Vec<[f64; 3]> = (0..10).map(|i| [f64::from(i) * 0.34, 0.0, 0.0]).collect();
    p.extend((0..10).map(|i| [50.0, f64::from(i) * 0.34, 0.0]));
    let b = break_set(&p);
    assert!(b[9], "the 50 nm jump should be detected as a break");
    let (t, measured) = curvature(&p, &b, BEND_W);
    for i in 0..p.len() {
        if measured[i] {
            assert!(t[i] < 1e-6, "index {i} registered a bend of {} deg", t[i]);
        }
    }
    assert!(!measured[9] && !measured[10], "break-spanning indices measured");
}

#[test]
fn unmeasured_curvature_is_flagged_rather_than_reported_as_zero() {
    let p: Vec<[f64; 3]> = (0..20).map(|i| [f64::from(i) * 0.34, 0.0, 0.0]).collect();
    let (_, measured) = curvature(&p, &break_set(&p), BEND_W);
    for i in 0..BEND_W {
        assert!(!measured[i], "leading index {i} claimed to be measured");
        assert!(!measured[p.len() - 1 - i]);
    }
    assert!(measured[BEND_W], "the first measurable index was skipped");
}

#[test]
fn curvature_measures_a_real_bend() {
    // A 90-degree corner in the chain, well away from the ends.
    let mut p: Vec<[f64; 3]> = (0..12).map(|i| [f64::from(i) * 0.34, 0.0, 0.0]).collect();
    let last = p[11];
    p.extend((1..12).map(|i| [last[0], f64::from(i) * 0.34, 0.0]));
    let (t, m) = curvature(&p, &break_set(&p), BEND_W);
    assert!(m[11] && (t[11] - 90.0).abs() < 1.0, "corner read {} deg", t[11]);
}

#[test]
fn a_cylinder_basis_is_orthonormal_even_for_a_world_axis_bond() {
    // A duplex axis lying exactly on a world axis must not NaN; a fixed
    // [0,1,0] reference would fail here.
    for axis in [
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        crate::math::normalize_or([0.3, -0.5, 0.81], [0.0, 0.0, 1.0]),
    ] {
        let (x, y) = basis_from_axis(axis);
        assert!((length(x) - 1.0).abs() < 1e-5, "axis {axis:?}: |x| = {}", length(x));
        assert!((length(y) - 1.0).abs() < 1e-5);
        assert!(dot(x, y).abs() < 1e-5 && dot(x, axis).abs() < 1e-5);
        assert!(crate::camera::is_right_handed(x, y, axis), "left-handed for {axis:?}");
    }
}

#[test]
fn bond_classes_have_distinct_radii_and_colours() {
    // Rungs and crossovers must be visually separable from backbone.
    let kinds = [
        BondKind::Backbone,
        BondKind::Crossover,
        BondKind::Rung,
        BondKind::KlFormed,
        BondKind::KlUnformed,
    ];
    for (a, b) in kinds.iter().zip(kinds.iter().skip(1)) {
        assert_ne!(a.label(), b.label());
    }
    assert!(BondKind::Rung.radius_nm() < BondKind::Backbone.radius_nm());
    assert!(BondKind::KlFormed.radius_nm() < BondKind::Backbone.radius_nm());
    assert_ne!(BondKind::KlFormed.fixed_colour(), BondKind::KlUnformed.fixed_colour());
    assert_ne!(BondKind::Crossover.fixed_colour(), BondKind::Rung.fixed_colour());
    assert!(BondKind::Backbone.fixed_colour().is_none(), "backbone must take the ramp");
}

#[test]
fn a_live_iterate_is_superposed_on_the_drawing_and_one_of_another_size_is_refused() {
    let built: Vec<crate::math::Vec3> =
        (0..6).map(|i| [i as f32, (i % 2) as f32, (i % 3) as f32 * 0.5]).collect();
    // The drawing turned a quarter turn about z and moved: after the fit it is the drawing.
    let x: Vec<f64> = built
        .iter()
        .flat_map(|p| [-f64::from(p[1]) + 4.0, f64::from(p[0]) - 2.0, f64::from(p[2]) + 1.0])
        .collect();
    let (pos, disp) = live_frame(&built, &x).expect("same size");
    for (a, b) in pos.iter().zip(&built) {
        assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-4), "{a:?} vs {b:?}");
    }
    assert!(disp.iter().all(|&d| d < 1e-4), "{disp:?}");
    // One nucleotide moved 1 nm off a rigid copy: it carries most of the displacement.
    let mut y = x.clone();
    y[3 * 5 + 2] += 1.0;
    let (_, d2) = live_frame(&built, &y).expect("same size");
    let top = d2.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map(|(i, _)| i);
    assert_eq!(top, Some(5));
    // Two copies' iterate against one copy's drawing, or a non-finite one: not drawable.
    assert!(live_frame(&built, &[x.clone(), x.clone()].concat()).is_none());
    y[0] = f64::NAN;
    assert!(live_frame(&built, &y).is_none());
    assert!(live_frame(&[], &[]).is_none());
}

fn bond(i: u32, j: u32, kind: BondKind) -> Bond {
    Bond { i, j, kind, kl: None }
}

#[test]
fn the_view_centres_between_a_nucleotide_and_its_partner() {
    let bonds = vec![
        bond(0, 1, BondKind::Backbone),
        bond(1, 6, BondKind::Rung),
        bond(2, 9, BondKind::KlFormed),
        bond(3, 9, BondKind::Crossover),
    ];
    assert_eq!((pair_partner(&bonds, 1), pair_partner(&bonds, 6)), (Some(6), Some(1)));
    // A kissing-loop pair counts when there is no base pair; covalent steps never do.
    assert_eq!(pair_partner(&bonds, 2), Some(9));
    assert_eq!((pair_partner(&bonds, 0), pair_partner(&bonds, 3)), (None, None));
    let pos: Vec<[f32; 3]> = (0..10).map(|k| [k as f32, 0.0, 2.0 * k as f32]).collect();
    assert_eq!(pair_centre(&pos, 1, Some(6)), Some([3.5, 0.0, 7.0]));
    assert_eq!(pair_centre(&pos, 0, None), Some([0.0, 0.0, 0.0]));
    assert_eq!(pair_centre(&pos, 1, Some(40)), None);
}

#[test]
fn strand_fractions_run_from_each_strands_own_five_prime_end() {
    use rnatwine_core::model::strands::{StrandSource, Strands};
    let two = Strands::from_lengths(&[3, 2], StrandSource::Topology).expect("strands");
    assert_eq!(strand_fractions(&two, 5), vec![0.0, 0.5, 1.0, 0.0, 1.0]);
    // Two copies of the same tile: each copy's strands start again.
    assert_eq!(strand_fractions(&two, 10)[5..], [0.0, 0.5, 1.0, 0.0, 1.0]);
    // A count that is not whole copies is read as one strand.
    assert_eq!(strand_fractions(&two, 3), vec![0.0, 0.5, 1.0]);
    // A one-nucleotide strand has no direction to show.
    let lone = Strands::from_lengths(&[1, 2], StrandSource::Topology).expect("strands");
    assert_eq!(strand_fractions(&lone, 3), vec![0.0, 0.0, 1.0]);
}
