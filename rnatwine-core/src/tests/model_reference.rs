use super::*;

#[test]
fn the_span_table_is_per_gap_and_refuses_to_extrapolate() {
    assert_eq!(crossover_span_nm(0), Some(1.147));
    assert_eq!(crossover_span_nm(1), Some(0.990));
    assert_eq!(crossover_span_nm(4), Some(1.773));
    // No default for an unmeasured gap: interpolating across gap classes is
    // wrong (0 -> 1 drops, 1 -> 2 nearly doubles).
    assert_eq!(crossover_span_nm(5), None);
    // The single-figure constant is the gap-0 value.
    assert_eq!(CROSSOVER_SPAN_NM, crossover_span_nm(0).unwrap());
    // Non-monotone in gap, which is why no formula replaces the table.
    let v: Vec<f64> = (0..5).map(|g| crossover_span_nm(g).unwrap()).collect();
    assert!(v[1] < v[0] && v[2] > v[1], "{v:?}");
}

#[test]
fn the_shortest_crossover_is_the_rest_length_not_the_median() {
    // The shortest span is the rest length, not the median.
    let mut v: Vec<f64> = CROSSOVER_SPAN_NM_BY_GAP.iter().map(|&(_, x)| x).collect();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let shortest = v[0];
    let median = v[v.len() / 2];
    assert!((shortest - 0.990).abs() < 1e-12, "shortest {shortest}");
    // Pin both summary statistics so the doc comments cannot drift from the table.
    assert!((median - 1.773).abs() < 1e-12, "median {median}");
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    assert!((mean - 1.4968).abs() < 1e-12, "mean {mean}");
    // The median is a real table entry; the mean is not.
    assert!(v.iter().any(|&x| (x - median).abs() < 1e-12));
    assert!(!v.iter().any(|&x| (x - mean).abs() < 1e-9));
    assert!(median > shortest, "median {median} exceeds the shortest");
    // The rest-length constant is the shortest span, not the table median.
    assert_eq!(CROSSOVER_SPAN_NM, 1.147);
}

#[test]
fn the_smoothed_axis_needs_a_full_turn_to_beat_the_spiral() {
    // A spiralling midpoint track whose true axis is +z.
    let mids: Vec<Vec3> = (0..24)
        .map(|k| {
            let om = 31.5_f64.to_radians() * k as f64;
            [0.6 * om.cos(), 0.6 * om.sin(), 0.427 * k as f64]
        })
        .collect();
    let (ax11, c11) = smoothed_axis(&mids, 11).expect("24 midpoints");
    let tilt11 = ax11[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    // A 3-bp window leaves most of the spiral in.
    let (ax3, _) = smoothed_axis(&mids, 3).expect("24 midpoints");
    let tilt3 = ax3[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    assert!(
        tilt11 < tilt3,
        "one-turn smoothing ({tilt11:.3} deg) must beat a 3-bp window \
             ({tilt3:.3} deg)"
    );
    assert!(tilt11 < 0.5, "one-turn tilt {tilt11:.3} deg should be small");
    // The centre sits on the axis, mid-track.
    assert!(c11[2] > 0.0 && c11[2] < 0.427 * 23.0);
    // Too few midpoints: None, not a wrong answer.
    assert!(smoothed_axis(&mids[..2], 11).is_none());
    assert!(smoothed_axis(&[], 11).is_none());
}

#[test]
fn a_degenerate_track_yields_no_axis_rather_than_a_nan() {
    let mids = vec![[1.0, 2.0, 3.0]; 12];
    assert!(smoothed_axis(&mids, 11).is_none(), "zero chord");
}

#[test]
fn coaxial_steps_read_midpoint_spacing_not_axial_rise() {
    // Rise must read back as midpoint spacing (~0.427), not axial rise (0.281);
    // conflating the two is a 50% error.
    let mut rows: Vec<Vec3> = Vec::new();
    let mut pairs = Vec::new();
    for k in 0..8 {
        let om = COAXIAL_STEP_TURN_DEG.to_radians() * k as f64;
        let z = COAXIAL_STEP_RISE_NM * k as f64;
        let i = rows.len();
        // Rung along the rotating radial direction, midpoint on the axis.
        rows.push([-0.5 * om.cos(), -0.5 * om.sin(), z]);
        rows.push([0.5 * om.cos(), 0.5 * om.sin(), z]);
        pairs.push((i, i + 1));
    }
    let pos = Positions::from_rows(&rows);
    let (rises, turns) = coaxial_steps(&pos, &pairs);
    assert_eq!(rises.len(), 7);
    assert_eq!(turns.len(), 7);
    for r in &rises {
        assert!((r - COAXIAL_STEP_RISE_NM).abs() < 1e-12, "rise {r} vs {COAXIAL_STEP_RISE_NM}");
    }
    for t in &turns {
        assert!((t - COAXIAL_STEP_TURN_DEG).abs() < 1e-9, "turn {t} vs {COAXIAL_STEP_TURN_DEG}");
    }
    assert!(coaxial_steps(&pos, &pairs[..2]).0.is_empty(), "needs 3 pairs");
}

#[test]
fn stat_uses_the_population_standard_deviation() {
    // Population sd (ddof = 0): sample sd of [1, 2, 3] is 1.0, population is
    // sqrt(2/3) = 0.8165.
    let (mean, sd, n) = stat(&[1.0, 2.0, 3.0]).expect("non-empty");
    assert!((mean - 2.0).abs() < 1e-15);
    assert!((sd - (2.0_f64 / 3.0).sqrt()).abs() < 1e-15, "sd {sd}");
    assert_eq!(n, 3);
    assert!(stat(&[]).is_none());
}
