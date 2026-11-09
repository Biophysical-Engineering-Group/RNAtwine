use super::*;
use crate::solve::termcheck::{central_difference_max_abs, central_difference_max_rel};

fn duplex(n_bp: usize, twist_deg: f64) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (r_bb, rise, delta) = (0.7553_f64, 0.281_f64, 81.39_f64.to_radians());
    let mut rows = Vec::new();
    for k in 0..n_bp {
        let om = twist_deg.to_radians() * k as f64;
        rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
    }
    for k in 0..n_bp {
        let om = twist_deg.to_radians() * k as f64 + delta;
        rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
    }
    let seg: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
    (Positions::from_rows(&rows), vec![seg])
}

#[test]
fn k_twist_carries_the_gain_squared_correction() {
    // Dropping GAIN^2 would make the term stiffer by a factor of GAIN^2.
    let naive = C_TORSION / RISE_NM;
    assert!((naive / K_TWIST - 2.048).abs() < 0.01, "ratio {} should be ~2.05", naive / K_TWIST);
    assert!((K_TWIST - 743.595_570_356_877_4).abs() < 1e-9, "{K_TWIST}");
}

#[test]
fn steps_are_one_per_base_pair_step_and_short_stacks_are_skipped() {
    let segs = vec![
        (0..5).map(|k| (k, 10 + k)).collect::<Vec<_>>(), // 5 bp -> 4 steps
        vec![(20, 21), (22, 23)],                        // 2 bp -> skipped
    ];
    let st = twist_steps(&segs, &[], MIN_STACK_BP);
    assert_eq!(st.len(), 4);
    assert_eq!(st[0], (0, 10, 1, 11));
}

#[test]
fn excluding_an_unformed_kl_pair_drops_both_steps_that_touch_it() {
    // The excluded pair must not be welded at its as-built twist, so both
    // the step entering it and the step leaving it must be dropped.
    let segs = vec![(0..5).map(|k| (k, 10 + k)).collect::<Vec<_>>()];
    let all = twist_steps(&segs, &[], MIN_STACK_BP);
    // Exclude the middle pair, written in the opposite order to check the
    // min/max normalisation.
    let kept = twist_steps(&segs, &[(12, 2)], MIN_STACK_BP);
    assert_eq!(all.len(), 4);
    assert_eq!(kept.len(), 2, "steps 1-2 and 2-3 both touch the pair");
    assert!(kept.iter().all(|s| s.0 != 2 && s.2 != 2));
}

#[test]
fn built_geometry_costs_exactly_zero() {
    let (pos, segs) = duplex(11, 32.73);
    let t = TwistTerm::new(&pos, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    let (e, g) = t.energy_gradient(&pos);
    assert_eq!(t.len(), 10);
    assert_eq!(e, 0.0, "rest is the built twist, so E is identically 0");
    assert!(g.iter().all(|&x| x == 0.0));
}

#[test]
fn overtwisting_a_stack_costs_the_closed_form_energy() {
    // Build at 32.73 deg/bp, evaluate at 34.73: every step is 2 deg over, so
    // the observable deviation is 2 deg and the cost is n * 0.5 * k * d^2.
    let (built, segs) = duplex(11, 32.73);
    let (over, _) = duplex(11, 34.73);
    let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    let (e, _) = t.energy_gradient(&over);
    let dev = t.deviation_deg(&over);
    // Uniform: every step sees the same deviation.
    let d0 = dev[0];
    assert!(dev.iter().all(|d| (d - d0).abs() < 1e-9), "{dev:?}");
    let want = 0.5 * K_TWIST * d0.to_radians().powi(2) * t.len() as f64;
    assert!((e - want).abs() < 1e-9 * want.abs().max(1.0), "E {e} vs closed form {want}");
    assert!(e > 0.0);
}

#[test]
fn the_gradient_matches_a_central_difference() {
    let (built, segs) = duplex(11, 32.73);
    let (mut probe, _) = duplex(11, 33.9);
    // Break the symmetry so no coordinate sits at a stationary point.
    for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
        *v += 0.004 * ((i % 7) as f64 - 3.0);
    }
    let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    let worst = central_difference_max_rel(&probe, |p| t.energy_gradient(p), 1e-6, None);
    // Above ~1e-5 relative error indicates a real bug; this objective has
    assert!(worst < 1e-7, "max relative gradient error {worst:e}");
}

#[test]
fn undertwist_penalty_prices_only_the_undertwist_side() {
    let (built, segs) = duplex(11, 32.73);
    let (under, _) = duplex(11, 30.73);
    let (over, _) = duplex(11, 34.73);
    let sym = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    let asym = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 3.0);
    // Overtwist is untouched by the penalty; undertwist scales with it.
    assert!(
        (asym.energy_gradient(&over).0 - sym.energy_gradient(&over).0).abs() < 1e-12,
        "the penalty must not touch the overtwist side"
    );
    let (eu_s, eu_a) = (sym.energy_gradient(&under).0, asym.energy_gradient(&under).0);
    assert!((eu_a / eu_s - 3.0).abs() < 1e-9, "undertwist should cost 3x, got {}", eu_a / eu_s);
    // C1 at d = 0: both branches vanish there, so the built geometry has no
    // kink regardless of the penalty.
    assert_eq!(asym.energy_gradient(&built).0, 0.0);
}

#[test]
fn a_degenerate_rung_exerts_no_force_instead_of_diverging() {
    // Collapse one rung onto the step axis: the twist angle about that axis
    // is undefined.
    let (built, segs) = duplex(11, 32.73);
    let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    let mut bad = built.clone();
    // Put nt 5 and nt 16 (a pair) at the same place, so v1 = 0 exactly.
    let r = bad.row(5);
    bad.set_row(16, r);
    let (_e, g) = t.energy_gradient(&bad);
    let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
    assert!(
        ginf.is_finite() && ginf < 1e5,
        "a degenerate step must exert no force, not a clamped one; gradient inf-norm {ginf:e}"
    );
}

/// One step read about a chord of its own (sites 4-7, along z, `chord` nm long), the first
/// rung leaning onto the chord so its perpendicular component is `q1` nm, the second rung
/// `len2` nm long and perpendicular to it, turned 15 deg past the rest the term was built at
/// (both rungs 1 nm across, 35 deg apart).
fn chord_step(q1: f64, len2: f64, chord: f64) -> (TwistTerm, Positions) {
    let at = |q1: f64, len2: f64, chord: f64, deg: f64| {
        let (c, s) = (deg.to_radians().cos(), deg.to_radians().sin());
        Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [q1, 0.0, 0.9],
            [0.0, 0.0, 0.3],
            [len2 * c, len2 * s, 0.3],
            [-0.5, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [-0.5, 0.0, chord],
            [0.5, 0.0, chord],
        ])
    };
    let built = at(1.0, 1.0, 3.0, 35.0);
    let segs = vec![vec![(0, 1), (2, 3)]];
    let mut t = one_turn_term(&built, &segs);
    t.steps = vec![(0, 1, 2, 3)];
    t.chords = vec![((4, 5), (6, 7))];
    t.k_scale = vec![1.0];
    t.phi0 = vec![phi_and_grad_one_turn(&built, ((0, 1, 2, 3), (4, 5), (6, 7))).phi];
    t.n_nt = 8;
    (t, at(q1, len2, chord, 50.0))
}

#[test]
fn a_rung_along_the_chord_is_priced_at_its_worst_case_however_long_the_other_rung_is() {
    // The product of the two perpendicular lengths (the rule this replaces) passes a step
    // whose second rung is long: 0.004 x 10 nm = 0.04 nm^2. Each rung is tapered on its own.
    for q1 in [0.0, 0.004, 0.04, TWIST_COND_LO_NM] {
        let (t, pos) = chord_step(q1, 10.0, 3.0);
        let r = phi_and_grad_one_turn(&pos, ((0, 1, 2, 3), (4, 5), (6, 7)));
        assert_eq!(r.weight, 0.0, "q1 {q1}");
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(
            e.to_bits(),
            t.e_max(0).to_bits(),
            "q1 {q1}: a step this degenerate is a barrier"
        );
        assert!(g.iter().all(|&x| x == 0.0), "q1 {q1}: and exerts no force");
    }
    // Inside the taper the gradient stays bounded whatever the other rung's length: here
    // 1/q1 is at most 1/LO, against ~1/q1 unbounded under the product rule.
    for len2 in [1.0, 10.0, 100.0] {
        for q1 in [0.06, 0.1, 0.15, 0.199] {
            let (t, pos) = chord_step(q1, len2, 3.0);
            let (_e, g) = t.energy_gradient(&pos);
            let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
            let bound = t.k * std::f64::consts::PI * 2.0 / TWIST_COND_LO_NM;
            assert!(ginf < bound, "q1 {q1}, len2 {len2}: |g|inf {ginf:e} against {bound:e}");
        }
    }
}

#[test]
fn a_collapsed_chord_is_priced_at_its_worst_case() {
    // The synthetic five-copy hih ring starts with a whole-stack chord 5e-11 nm long under
    // rungs 1.2 to 4.2 nm across: the twist's axis is undefined, and its gradient was ~1e10 pN.
    for chord in [5e-11, 0.01, TWIST_COND_LO_NM] {
        let (t, pos) = chord_step(1.0, 1.0, chord);
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(e.to_bits(), t.e_max(0).to_bits(), "chord {chord}");
        assert!(g.iter().all(|&x| x == 0.0), "chord {chord}");
    }
}

#[test]
fn the_worst_case_is_a_half_turn_on_the_costlier_side() {
    let (built, segs) = duplex(11, 32.73);
    let pi = std::f64::consts::PI;
    for penalty in [1.0, 3.0] {
        let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, penalty);
        assert_eq!(t.e_max(0), 0.5 * t.k * penalty * pi * pi, "penalty {penalty}");
    }
}

#[test]
fn the_taper_is_continuous_and_its_gradient_is_the_derivative_of_its_energy() {
    // Across the band, for the rung's perpendicular length and the chord's: the energy enters
    // from the worst case and leaves at the untapered value continuously, and the analytic
    // gradient, taper included, agrees with central differences.
    let lo = TWIST_COND_LO_NM;
    let hi = TWIST_COND_HI_NM;
    let mut last = None;
    for k in 0..=40 {
        let q1 = lo * 0.5 + (hi * 1.25 - lo * 0.5) * f64::from(k) / 40.0;
        for (q, chord) in [(q1, 3.0), (1.0, q1)] {
            let (t, pos) = chord_step(q, 3.0, chord);
            // The second value is the error over the gradient's infinity norm (floored at 1):
            // near the band's foot the energy is the worst case, and its difference's rounding
            // is that much larger in absolute terms.
            let (err, rel) = central_difference_max_abs(&pos, |p| t.energy_gradient(p), 1e-6, None);
            assert!(rel < 1e-6, "q {q}, chord {chord}: error {err:e}, relative {rel:e}");
        }
        let (t, pos) = chord_step(q1, 3.0, 3.0);
        let e = t.energy_gradient(&pos).0;
        if let Some((q0, e0)) = last {
            let de: f64 = e - e0;
            // The smoothstep's slope is at most 1.5 / (hi - lo), across at most the worst case.
            assert!(
                de.abs() < 1.5 * (q1 - q0) / (hi - lo) * t.e_max(0),
                "a jump at {q0}..{q1}: {e0} to {e}"
            );
        }
        last = Some((q1, e));
    }
    // At and beyond the band's top the step is priced as without the taper.
    let (t, pos) = chord_step(hi, 3.0, 3.0);
    let r = phi_and_grad_one_turn(&pos, ((0, 1, 2, 3), (4, 5), (6, 7)));
    assert_eq!(r.weight, 1.0);
    assert!(r.dweight.iter().all(|v| *v == [0.0; 3]));
    let d = r.phi - t.phi0[0];
    let d = d.sin().atan2(d.cos());
    assert_eq!(t.energy_gradient(&pos).0, 0.5 * t.k * d * d);
}

#[test]
fn every_step_of_a_drawn_or_twisted_stem_carries_full_weight() {
    // A-form rungs are ~0.98 nm across and the chords 0.28 (midpoint) to 2.8 nm (one turn):
    // the taper touches none of them, so no healthy stack's energy changes.
    for twist in [27.0, 32.73, 38.0] {
        let (pos, segs) = duplex(14, twist);
        for s in twist_steps(&segs, &[], MIN_STACK_BP) {
            assert_eq!(phi_and_grad(&pos, s).weight, 1.0, "midpoint, {twist}");
        }
        for s in one_turn_steps(&segs, &[], MIN_STACK_BP) {
            assert_eq!(phi_and_grad_one_turn(&pos, s).weight, 1.0, "one turn, {twist}");
        }
    }
}

#[test]
fn deviation_wraps_instead_of_reading_a_full_turn() {
    // A step built near +pi and evaluated just past it: the unwrapped
    // difference is ~2 pi, the wrapped one is small.
    let (built, segs) = duplex(11, 179.0);
    let (past, _) = duplex(11, 181.0);
    let t = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    for d in t.deviation_deg(&past) {
        assert!(d.abs() < 90.0, "wrapped deviation should be small, got {d}");
    }
}

/// Two-strand helix whose rung midpoints sit off the axis: radius 0.9 nm,
/// rise 0.281 nm, `twist_deg` per step, partners 150 deg apart in azimuth, so
/// each midpoint lies 0.9 cos(75 deg) = 0.23 nm from the axis and the
/// midpoint-to-midpoint chord is tilted. Pair `j` is additionally rotated by
/// `j * extra_deg` about the axis.
fn off_axis_helix(
    n_bp: usize,
    twist_deg: f64,
    extra_deg: f64,
) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (r, rise, delta) = (0.9_f64, 0.281_f64, 150.0_f64.to_radians());
    let mut rows = Vec::new();
    for k in 0..n_bp {
        let om = (twist_deg + extra_deg).to_radians() * k as f64;
        rows.push([r * om.cos(), r * om.sin(), rise * k as f64]);
    }
    for k in 0..n_bp {
        let om = (twist_deg + extra_deg).to_radians() * k as f64 + delta;
        rows.push([r * om.cos(), r * om.sin(), rise * k as f64]);
    }
    let seg: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
    (Positions::from_rows(&rows), vec![seg])
}

fn one_turn_term(built: &Positions, segs: &[Vec<(usize, usize)>]) -> TwistTerm {
    TwistTerm::with_axis(
        built,
        segs,
        K_TWIST_ONE_TURN,
        &[],
        MIN_STACK_BP,
        1.0,
        1.0,
        TwistAxis::OneTurn,
    )
}

#[test]
fn k_twist_one_turn_is_the_bare_torsional_stiffness() {
    // Unit gain: no GAIN^2 correction, so the two stiffnesses differ by exactly it.
    assert!((K_TWIST_ONE_TURN - C_TORSION / RISE_NM).abs() < 1e-12);
    assert!((K_TWIST_ONE_TURN / K_TWIST - TWIST_OBS_GAIN * TWIST_OBS_GAIN).abs() < 1e-9);
}

#[test]
fn twist_axis_names_round_trip_and_anything_else_is_refused() {
    for (name, want) in [("midpoint", TwistAxis::Midpoint), ("one_turn", TwistAxis::OneTurn)] {
        let got = TwistAxis::parse(name).expect("accepted");
        assert_eq!(got, want);
        assert_eq!(got.as_str(), name);
    }
    assert_eq!(TwistAxis::default(), TwistAxis::OneTurn);
    assert!(TwistAxis::parse("Midpoint").is_err(), "names are case-sensitive");
    assert!(TwistAxis::parse("").is_err());
}

#[test]
fn the_one_turn_chord_is_centred_and_clamped_to_the_stack() {
    // Interior: eleven steps centred on the step (k-5 .. k+6).
    assert_eq!(one_turn_chord(8, 20), (3, 14));
    // Near the start the window slides to begin at 0.
    assert_eq!(one_turn_chord(2, 20), (0, 11));
    // Near the end it slides to end at n-1.
    assert_eq!(one_turn_chord(17, 20), (8, 19));
    // Shorter than a turn: the whole stack is the chord.
    assert_eq!(one_turn_chord(3, 8), (0, 7));
    assert_eq!(one_turn_chord(0, 12), (0, 11));
    assert_eq!(one_turn_chord(10, 12), (0, 11));
}

#[test]
fn one_turn_steps_restrain_short_stacks_about_their_whole_chord_and_carry_their_chord_ends() {
    let segs = vec![
        (0..3).map(|k| (k, 100 + k)).collect::<Vec<_>>(), // 3 bp: under MIN_SHORT_STACK_BP
        (0..7).map(|k| (400 + k, 500 + k)).collect::<Vec<_>>(), // 7 bp: whole-stack chord
        (0..8).map(|k| (200 + k, 300 + k)).collect::<Vec<_>>(), // 8 bp: 7 steps, one-turn chord
    ];
    let st = one_turn_steps_with_len(&segs, &[], MIN_STACK_BP);
    assert_eq!(st.len(), 6 + 7);
    // Every step of the 7-bp stack measures about the chord from its first to its last pair.
    for (s, n) in &st[..6] {
        assert_eq!(*n, 7);
        assert_eq!((s.1, s.2), ((400, 500), (406, 506)));
    }
    assert_eq!(st[6], (((200, 300, 201, 301), (200, 300), (207, 307)), 8));
    assert_eq!(one_turn_steps(&segs, &[], MIN_STACK_BP).len(), 13);
    // The midpoint mode restrains the 3-bp stack too, and is not touched by the fallback.
    assert_eq!(twist_steps(&segs, &[], MIN_STACK_BP).len(), 2 + 6 + 7);
    // Excluding a rung pair drops the steps that touch it, as in the midpoint mode.
    let kept = one_turn_steps(&segs, &[(303, 203)], MIN_STACK_BP);
    assert_eq!(kept.len(), 6 + 5);
}

#[test]
fn short_stacks_carry_their_gain_in_the_stiffness_and_long_ones_do_not() {
    assert_eq!(short_stack_gain(3), SHORT_STACK_GAIN[0], "clamped at the table's first entry");
    assert_eq!(short_stack_gain(4), SHORT_STACK_GAIN[0]);
    assert_eq!(short_stack_gain(7), SHORT_STACK_GAIN[3]);
    assert_eq!(short_stack_gain(8), 1.0);
    assert_eq!(short_stack_gain(40), 1.0);
    let (pos, mut segs) = off_axis_helix(5, 32.73, 0.0);
    let (long, lsegs) = off_axis_helix(12, 32.73, 0.0);
    let off = pos.len();
    segs.push(lsegs[0].iter().map(|&(a, b)| (a + off, b + off)).collect());
    let mut rows: Vec<[f64; 3]> = (0..pos.len()).map(|i| pos.row(i)).collect();
    rows.extend((0..long.len()).map(|i| long.row(i)));
    let both = Positions::from_rows(&rows);
    let t = one_turn_term(&both, &segs);
    assert_eq!(t.len(), 4 + 11);
    for s in &t.k_scale[..4] {
        assert!((s - SHORT_STACK_GAIN[1].powi(-2)).abs() < 1e-12, "5 bp: {s}");
    }
    assert!(t.k_scale[4..].iter().all(|&s| s == 1.0), "12 bp: unit gain");
    // The midpoint mode has no per-step factor.
    let mid = TwistTerm::new(&both, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    assert!(mid.k_scale.is_empty());
    assert_eq!(mid.len(), 4 + 11);
}

#[test]
fn the_whole_stack_chord_gain_table_is_what_an_a_form_stem_reads() {
    // A rigid 1 deg/step twist of the synthetic helix, read by the whole-stack chord.
    for n in 4..=8usize {
        let (built, segs) = off_axis_helix(n, 32.73, 0.0);
        let (turned, _) = off_axis_helix(n, 32.73, 1.0);
        let t = one_turn_term(&built, &segs);
        assert_eq!(t.len(), n - 1);
        let dev = t.deviation_deg(&turned);
        // `deviation_deg` is in the observable's coordinate; the gain is its mean per degree.
        let mean = dev.iter().sum::<f64>() / dev.len() as f64;
        let want = if n < MIN_ONE_TURN_BP { SHORT_STACK_GAIN[n - MIN_SHORT_STACK_BP] } else { 1.0 };
        let tol = if n < MIN_ONE_TURN_BP { 0.001 } else { 0.01 };
        assert!((mean - want).abs() < tol, "{n} bp: mean gain {mean:.4} vs table {want}");
        // And the built helix reads within 1.6 deg/step of 32.73 on average.
        let read = t.twist_deg(&built);
        let mean_read = read.iter().sum::<f64>() / read.len() as f64;
        assert!((mean_read - 32.73).abs() < 1.6, "{n} bp: reads {mean_read:.2} deg/step");
    }
}

#[test]
fn a_rigid_rotation_of_a_short_stack_costs_the_gain_corrected_closed_form() {
    // With the gain folded into k, a rigid 1 deg/step twist of a 6-bp stack costs
    // 5 steps x 0.5 k (1 deg)^2 to within the per-step spread of the observable.
    let (built, segs) = off_axis_helix(6, 32.73, 0.0);
    let (turned, _) = off_axis_helix(6, 32.73, 1.0);
    let t = one_turn_term(&built, &segs);
    let (e, _) = t.energy_gradient(&turned);
    let want = 5.0 * 0.5 * K_TWIST_ONE_TURN * 1.0_f64.to_radians().powi(2);
    assert!((e - want).abs() / want < 0.02, "E {e} vs closed form {want}");
    // A stack of the same length under the midpoint observable is untouched by this.
    let mid = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    let (em, _) = mid.energy_gradient(&turned);
    assert!(em > 0.0);
}

#[test]
fn the_whole_stack_chord_gradient_matches_a_central_difference() {
    // 5 and 7 bp: every step's chord ends coincide with the first and last rung pairs,
    // so the summed-slot path is exercised on the edge steps of every short stack.
    for n in [5usize, 7] {
        let (built, segs) = off_axis_helix(n, 32.73, 0.0);
        let (mut probe, _) = off_axis_helix(n, 33.9, 0.0);
        for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
            *v += 0.004 * ((i % 7) as f64 - 3.0);
        }
        let t = one_turn_term(&built, &segs);
        assert_eq!(t.len(), n - 1);
        let (abs, scaled) =
            central_difference_max_abs(&probe, |p| t.energy_gradient(p), 1e-6, None);
        assert!(scaled < 1e-9, "{n} bp: max scaled gradient error {scaled:e} (absolute {abs:e})");
    }
}

#[test]
fn the_one_turn_observable_reads_true_twist_where_the_midpoint_chord_does_not() {
    // On an ideal helix every rung midpoint lies 0.23 nm off the axis, so the
    // chord between two consecutive midpoints is tilted from the axis and the
    // rung rotation about it is not the helical twist. Eleven steps of 32.73
    // deg are one turn, so the one-turn chord runs parallel to the axis.
    let (pos, segs) = off_axis_helix(12, 32.73, 0.0);
    let one = one_turn_term(&pos, &segs);
    let mid = TwistTerm::new(&pos, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    assert_eq!(one.len(), 11);
    for (i, t) in one.twist_deg(&pos).iter().enumerate() {
        assert!((t - 32.73).abs() < 0.1, "step {i}: one-turn observable {t} deg");
    }
    for (i, t) in mid.twist_deg(&pos).iter().enumerate() {
        assert!((t - 32.73).abs() > 1.0, "step {i}: midpoint observable {t} deg should misread");
    }
}

#[test]
fn a_rigid_rotation_of_one_degree_per_pair_reads_one_degree_per_step() {
    let (built, segs) = off_axis_helix(12, 32.73, 0.0);
    let (turned, _) = off_axis_helix(12, 32.73, 1.0);
    let one = one_turn_term(&built, &segs);
    for (i, d) in one.deviation_deg(&turned).iter().enumerate() {
        assert!((d - 1.0).abs() < 0.1, "step {i}: change {d} deg for a 1 deg/step rotation");
    }
}

#[test]
fn the_one_turn_gradient_matches_a_central_difference() {
    // 14 bp so both clamped and centred windows occur, and so a chord end
    // coincides with a rung pair on the edge steps (the summed-slot path).
    let (built, segs) = off_axis_helix(14, 32.73, 0.0);
    let (mut probe, _) = off_axis_helix(14, 33.9, 0.0);
    // Break the symmetry so no coordinate sits at a stationary point.
    for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
        *v += 0.004 * ((i % 7) as f64 - 3.0);
    }
    let t = one_turn_term(&built, &segs);
    assert_eq!(t.len(), 13);
    // Scaled to the gradient inf-norm (~17 pN), as `gradcheck` does. A per-
    // component relative error is not informative here: a rung site does not
    // move the one-turn chord, so its axial component is ~1e-5 of the inf-norm
    // and central-difference rounding (~1e-8 absolute at h = 1e-6) swamps it.
    let (abs, scaled) = central_difference_max_abs(&probe, |p| t.energy_gradient(p), 1e-6, None);
    assert!(scaled < 1e-9, "max scaled gradient error {scaled:e} (absolute {abs:e})");
}

#[test]
fn one_turn_built_geometry_costs_exactly_zero() {
    let (pos, segs) = off_axis_helix(12, 32.73, 0.0);
    let t = one_turn_term(&pos, &segs);
    let (e, g) = t.energy_gradient(&pos);
    assert_eq!(e, 0.0);
    assert!(g.iter().all(|&x| x == 0.0));
}

#[test]
fn built_stems_of_an_ideal_design_read_a_form_twist_in_one_turn_mode() {
    // A-form is 32.7 deg/step (11.0 bp/turn) by construction; the midpoint chord reads
    // several degrees higher on the same stems, which is why the one-turn observable
    // exists. Measured on a design whose stems ARE the model's own ideal duplex, so the
    // reading is the observable's, not a particular export's.
    let f = rnatwine_fixture::two_loops("twist-one-turn", rnatwine_fixture::Declare::Both);
    let case = crate::model::build::build_case(
        &f.dat,
        &f.forces,
        &f.txt,
        &crate::model::build::CaseOptions::new(),
    )
    .expect("builds");
    let long: Vec<Vec<(usize, usize)>> =
        case.segments.iter().filter(|s| s.len() >= MIN_ONE_TURN_BP).cloned().collect();
    assert!(!long.is_empty(), "no stem of {MIN_ONE_TURN_BP} bp or more");
    let t = one_turn_term(&case.pos_built, &long);
    let tw = t.twist_deg(&case.pos_built);
    let mean = tw.iter().sum::<f64>() / tw.len() as f64;
    let want = crate::model::helixfit::AFORM_TWIST_DEG;
    assert!(
        (mean - want).abs() < 0.05,
        "mean one-turn twist {mean} deg over {} steps, against the ideal {want}",
        tw.len()
    );
}

// ── the twist band ──────────────────────────────────────────────────────────

// ── the rise part (refactor step R14) ──

/// An A-form duplex (`duplex`) with every site moved `eps` of its height along the axis.
fn stretched(n_bp: usize, eps: f64) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (mut p, segs) = duplex(n_bp, 32.73);
    for r in p.as_mut_slice().chunks_mut(3) {
        r[2] *= 1.0 + eps;
    }
    (p, segs)
}

fn with_rise(mut t: TwistTerm, k_h: f64, k_hw: f64) -> TwistTerm {
    t.k_h = k_h;
    t.k_hw = k_hw;
    t
}

#[test]
fn the_rise_part_is_off_by_default_and_its_rest_is_the_built_chord() {
    let (built, segs) = duplex(20, 32.73);
    let t = one_turn_term(&built, &segs);
    assert!(!t.has_rise());
    assert_eq!((t.k_h, t.k_hw), (0.0, 0.0));
    assert_eq!(t.h0.len(), t.len());
    assert!(t.span.iter().all(|&s| s == 11.0), "20 bp: every chord spans a turn");
    for (i, &h) in t.h0.iter().enumerate() {
        assert!((h - 0.281).abs() < 1e-3, "step {i}: built chord rise {h}");
        assert_eq!(h.to_bits(), t.step_rise(&built, i).to_bits());
    }
    let (short, ss) = duplex(6, 32.73);
    let ts = one_turn_term(&short, &ss);
    assert!(ts.span.iter().all(|&s| s == 5.0), "a 6-bp stack's chord is the whole stack");
    let mid = TwistTerm::new(&built, &segs, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    assert!(mid.span.iter().all(|&s| s == 1.0));
}

#[test]
fn with_the_rise_part_on_the_built_geometry_still_costs_exactly_zero() {
    let (built, segs) = duplex(20, 32.73);
    let t = with_rise(one_turn_term(&built, &segs), 800.0, 300.0);
    let (e, g) = t.energy_gradient(&built);
    assert_eq!(e, 0.0);
    assert!(g.iter().all(|&x| x == 0.0));
}

#[test]
fn the_rise_part_gradient_matches_a_central_difference() {
    // One-turn (centred and clamped chords), the whole-stack chord of a short stack, and the
    // legacy midpoint chord, each with both the rise and the coupling on.
    for (n, axis) in
        [(16usize, TwistAxis::OneTurn), (6, TwistAxis::OneTurn), (12, TwistAxis::Midpoint)]
    {
        let (built, segs) = duplex(n, 32.73);
        let (mut probe, _) = duplex(n, 33.6);
        for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
            *v +=
                0.004 * ((i % 7) as f64 - 3.0) + if i % 3 == 2 { 0.002 * (i as f64) } else { 0.0 };
        }
        let k = if axis == TwistAxis::OneTurn { K_TWIST_ONE_TURN } else { K_TWIST };
        let t0 = TwistTerm::with_axis(&built, &segs, k, &[], MIN_STACK_BP, 1.0, 1.0, axis);
        let t = with_rise(t0, 800.0, 300.0);
        let (abs, scaled) =
            central_difference_max_abs(&probe, |p| t.energy_gradient(p), 1e-6, None);
        assert!(
            scaled < 1e-9,
            "{n} bp {axis:?}: scaled gradient error {scaled:e} (absolute {abs:e})"
        );
    }
}

#[test]
fn the_rise_part_is_invariant_under_a_rigid_motion() {
    let (built, segs) = duplex(18, 32.73);
    let (mut probe, _) = duplex(18, 33.4);
    for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
        *v += 0.003 * ((i % 5) as f64 - 2.0);
    }
    let t = with_rise(one_turn_term(&built, &segs), 800.0, 300.0);
    let (e, g) = t.energy_gradient(&probe);
    assert!(e > 0.0);
    // rotate 0.7 rad about (1, 2, 3) and translate
    let ax = {
        let n = (1.0f64 + 4.0 + 9.0).sqrt();
        [1.0 / n, 2.0 / n, 3.0 / n]
    };
    let (s, c) = 0.7f64.sin_cos();
    let rotm = |v: Vec3| -> Vec3 {
        let d = ax[0] * v[0] + ax[1] * v[1] + ax[2] * v[2];
        let x = cross(ax, v);
        [
            v[0] * c + x[0] * s + ax[0] * d * (1.0 - c),
            v[1] * c + x[1] * s + ax[1] * d * (1.0 - c),
            v[2] * c + x[2] * s + ax[2] * d * (1.0 - c),
        ]
    };
    let rows: Vec<Vec3> = probe
        .rows()
        .map(|r| {
            let q = rotm(r);
            [q[0] + 3.0, q[1] - 1.5, q[2] + 0.25]
        })
        .collect();
    let moved = Positions::from_rows(&rows);
    let (e2, g2) = t.energy_gradient(&moved);
    assert!((e2 - e).abs() <= 1e-10 * e, "E {e} vs {e2} after a rigid motion");
    for k in 0..probe.len() {
        let want = rotm([g[3 * k], g[3 * k + 1], g[3 * k + 2]]);
        for c in 0..3 {
            assert!(
                (g2[3 * k + c] - want[c]).abs() < 1e-8,
                "site {k}: gradient does not rotate with it"
            );
        }
    }
    // and the gradient of a rigid translation sums to zero
    for c in 0..3 {
        let sum: f64 = (0..probe.len()).map(|k| g[3 * k + c]).sum();
        assert!(sum.abs() < 1e-8, "net force {sum} along axis {c}");
    }
}

#[test]
fn a_uniform_stretch_reads_its_strain_in_the_rise_and_costs_the_closed_form() {
    let (built, segs) = duplex(30, 32.73);
    let eps = 1e-3;
    let (s, _) = stretched(30, eps);
    let t = with_rise(one_turn_term(&built, &segs), 800.0, 0.0);
    for i in 0..t.len() {
        let dh = t.step_rise(&s, i) - t.h0[i];
        assert!(
            (dh / (eps * t.h0[i]) - 1.0).abs() < 0.01,
            "step {i}: rise gain {}",
            dh / (eps * t.h0[i])
        );
    }
    // the twist read does not move under a stretch, so only the rise part costs
    let want: f64 = t.h0.iter().map(|h| 0.5 * 800.0 * (eps * h).powi(2)).sum();
    let (e, _) = t.energy_gradient(&s);
    assert!((e - want).abs() / want < 0.02, "E {e} vs {want}");
}

#[test]
fn an_overtwist_leaves_the_chord_rise_alone_where_the_projected_step_would_read_it() {
    // 0.1 deg/step more twist: the chord's length moves at second order only. A step's
    // projection on the chord would read -0.65 nm/rad (chord tilt across the 0.57 nm
    // bp-midpoint offset), which is why the rise is the chord length.
    let (built, segs) = duplex(30, 32.73);
    let (turned, _) = duplex(30, 32.83);
    let t = one_turn_term(&built, &segs);
    let alpha = 0.1f64.to_radians();
    for i in 0..t.len() {
        let dh = t.step_rise(&turned, i) - t.h0[i];
        assert!(
            (dh / alpha).abs() < 0.01,
            "step {i}: rise moves {dh:e} nm under {alpha:e} rad/step"
        );
    }
}

#[test]
fn a_positive_coupling_makes_stretch_with_overtwist_dearer_than_stretch_with_undertwist() {
    let (built, segs) = duplex(30, 32.73);
    let t = with_rise(one_turn_term(&built, &segs), 800.0, 300.0);
    let eps = 1e-3;
    let mk = |dtw: f64| {
        let (mut p, _) = duplex(30, 32.73 + dtw);
        for r in p.as_mut_slice().chunks_mut(3) {
            r[2] *= 1.0 + eps;
        }
        p
    };
    let (ep, _) = t.energy_gradient(&mk(0.1));
    let (em, _) = t.energy_gradient(&mk(-0.1));
    // E(+) - E(-) = 2 k_hw sum(dh dw): dh = eps h0 per step, dw about the read's 1.31 gain x 0.1 deg
    assert!(ep > em, "E(stretch, overtwist) {ep} vs E(stretch, undertwist) {em}");
    let sum_dh: f64 = t.h0.iter().map(|h| eps * h).sum();
    let ratio = (ep - em) / (2.0 * 300.0 * sum_dh * 0.1f64.to_radians());
    assert!((1.0..1.5).contains(&ratio), "cross term over its unit-gain value: {ratio}");
}

#[test]
fn appending_and_resting_on_other_coordinates_carry_the_rise_rest() {
    let (built, segs) = duplex(20, 32.73);
    let (other, _) = stretched(20, 0.01);
    let mut t = one_turn_term(&built, &segs);
    let u = one_turn_term(&other, &segs);
    let n = t.len();
    t.append(u.clone());
    assert_eq!(t.h0.len(), 2 * n);
    assert_eq!(t.span.len(), 2 * n);
    assert_eq!(t.h0[n..], u.h0[..]);
    let before = (t.phi0[0], t.h0[0]);
    t.rest_on(0, &other);
    assert!((t.h0[0] / before.1 - 1.01).abs() < 1e-6, "rest rise follows the coordinates");
    assert!((t.phi0[0] - before.0).abs() < 1e-9, "a stretch moves no twist rest");
    t.rest_on(0, &built);
    assert_eq!((t.phi0[0].to_bits(), t.h0[0].to_bits()), (before.0.to_bits(), before.1.to_bits()));
}

// ── the offset-cancelling rise read (refactor step R14b) ──

/// `p` bent about the y axis into an arc of radius `rc` nm: plane sections stay plane and
/// rotate, the axis (x = y = 0) keeps its length.
fn bent(p: &Positions, rc: f64) -> Positions {
    let rows: Vec<Vec3> = p
        .rows()
        .map(|r| {
            let th = r[2] / rc;
            [rc - (rc - r[0]) * th.cos(), r[1], (rc - r[0]) * th.sin()]
        })
        .collect();
    Positions::from_rows(&rows)
}

#[test]
fn the_rise_stencil_is_three_one_turn_chords_inside_the_stack_centred_on_the_step() {
    assert_eq!(RISE_STENCIL_BP, 18);
    assert!(
        (RISE_CANCEL_ALPHA - {
            let c = (32.73f64 / 2.0).to_radians().cos();
            c / (1.0 + c)
        })
        .abs()
            < 1e-4
    );
    for n in [3usize, 8, 17] {
        assert!((0..n - 1).all(|k| rise_stencil(k, n).is_none()), "{n} bp has no stencil");
    }
    for n in [18usize, 19, 30, 60] {
        for k in 0..n - 1 {
            let s = rise_stencil(k, n).expect("a stencil");
            assert_eq!((s[1] - s[0], s[3] - s[2], s[5] - s[4]), (11, 11, 11));
            assert_eq!((s[2] - s[0], s[4] - s[0]), (5, 6));
            assert!(s[5] < n, "{n} bp step {k}: stencil {s:?} leaves the stack");
            // centred on the step's one-turn chord wherever the stack leaves room
            let (lo, hi) = one_turn_chord(k, n);
            if lo >= 3 && hi + 3 < n {
                assert_eq!(2 * s[0] + 17, lo + hi, "{n} bp step {k}");
            }
        }
    }
}

#[test]
fn a_stack_of_eighteen_or_more_reads_its_rise_on_the_stencil_and_a_shorter_one_on_its_chord() {
    let (b18, s18) = duplex(18, 32.73);
    let t18 = one_turn_term(&b18, &s18);
    assert!(t18.rise_stencil.iter().all(Option::is_some));
    let (b16, s16) = duplex(16, 32.73);
    let t16 = one_turn_term(&b16, &s16);
    assert!(t16.rise_stencil.iter().all(Option::is_none), "16 bp falls back");
    for i in 0..t16.len() {
        let ((la, lb), (ha, hb)) = t16.chords[i];
        let want = chord_rise(b16.row(la), b16.row(lb), b16.row(ha), b16.row(hb), t16.span[i]).0;
        assert_eq!(t16.step_rise(&b16, i).to_bits(), want.to_bits());
    }
    let mid = TwistTerm::new(&b18, &s18, K_TWIST, &[], MIN_STACK_BP, 1.0, 1.0);
    assert!(mid.rise_stencil.iter().all(Option::is_none), "the midpoint chord has no stencil");
    // every stencil pair is a read pair, and a coupling once the rise is on
    let st = t18.rise_stencil[0].expect("a stencil");
    assert!(st.iter().all(|p| t18.read_pairs(0).contains(p)));
    let mut off = t18.clone();
    let mut groups = Vec::new();
    crate::solve::Term::couplings(&mut off, &b18, &mut groups);
    assert_eq!(groups[0].len(), 8, "rise off: the twist read's eight sites");
    let mut on = with_rise(t18, 800.0, 45.0);
    let mut groups = Vec::new();
    crate::solve::Term::couplings(&mut on, &b18, &mut groups);
    assert_eq!(groups[0].len(), 20, "rise on: and the stencil's twelve");
}

#[test]
fn a_bend_reads_as_rise_on_the_one_turn_chord_but_not_on_the_stencil() {
    // 40 bp bent to a 50 nm radius: the one-turn chord between off-axis bp midpoints stretches
    // or shrinks by kappa r cos(phase) of its length; the stencil's weighted offsets cancel.
    let (built, segs) = duplex(40, 32.73);
    let st = one_turn_term(&built, &segs);
    let mut ch = st.clone();
    ch.rise_stencil = vec![None; ch.len()];
    for i in 0..ch.len() {
        ch.h0[i] = ch.step_rise(&built, i);
    }
    let b = bent(&built, 50.0);
    let rms = |t: &TwistTerm| {
        let s: f64 = (0..t.len()).map(|i| (t.step_rise(&b, i) / t.h0[i] - 1.0).powi(2)).sum();
        (s / t.len() as f64).sqrt()
    };
    let (r_ch, r_st) = (rms(&ch), rms(&st));
    assert!(r_ch > 3e-3, "one-turn chord: rms relative rise {r_ch:e} under the bend");
    assert!(r_st < 0.1 * r_ch, "stencil {r_st:e} vs chord {r_ch:e}");
}

#[test]
fn the_stencil_rise_gradient_matches_a_central_difference_and_its_energy_is_zero_at_built() {
    for n in [18usize, 24, 31] {
        let (built, segs) = duplex(n, 32.73);
        let t = with_rise(one_turn_term(&built, &segs), 800.0, 45.0);
        assert!(t.rise_stencil.iter().all(Option::is_some));
        let (e0, g0) = t.energy_gradient(&built);
        assert_eq!(e0, 0.0);
        assert!(g0.iter().all(|&x| x == 0.0));
        let (mut probe, _) = duplex(n, 33.4);
        for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
            *v +=
                0.004 * ((i % 7) as f64 - 3.0) + if i % 3 == 2 { 0.002 * (i as f64) } else { 0.0 };
        }
        let probe = bent(&probe, 20.0);
        let (abs, scaled) =
            central_difference_max_abs(&probe, |p| t.energy_gradient(p), 1e-6, None);
        assert!(scaled < 1e-9, "{n} bp: scaled gradient error {scaled:e} (absolute {abs:e})");
    }
}

#[test]
fn a_step_with_its_rise_masked_off_keeps_its_twist_part_alone() {
    let (built, segs) = duplex(24, 32.73);
    let (mut probe, _) = duplex(24, 33.4);
    for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
        *v += 0.003 * ((i % 5) as f64 - 2.0);
    }
    let twist_only = one_turn_term(&built, &segs);
    let mut all_off = with_rise(twist_only.clone(), 850.0, 45.0);
    all_off.rise_on = vec![false; all_off.len()];
    let (e0, g0) = twist_only.energy_gradient(&probe);
    let (e1, g1) = all_off.energy_gradient(&probe);
    assert!((e1 - e0).abs() <= 1e-12 * e0.abs().max(1.0), "E {e1} vs twist alone {e0}");
    assert!(g0.iter().zip(&g1).all(|(a, b)| (a - b).abs() < 1e-12));
    assert_eq!(all_off.rise_energy(&probe), 0.0);
    // half masked: still a true gradient, and the masked steps' stencils leave the couplings
    let mut half = with_rise(twist_only, 850.0, 45.0);
    for (i, on) in half.rise_on.iter_mut().enumerate() {
        *on = i % 2 == 0;
    }
    let (abs, scaled) = central_difference_max_abs(&probe, |p| half.energy_gradient(p), 1e-6, None);
    assert!(scaled < 1e-9, "scaled gradient error {scaled:e} (absolute {abs:e})");
    let mut groups = Vec::new();
    crate::solve::Term::couplings(&mut half, &probe, &mut groups);
    assert_eq!((groups[0].len(), groups[1].len()), (20, 8));
}
