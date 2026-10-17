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
        None,
    )
}

/// The same term with the deposit band, at `under_penalty`.
fn banded_term(built: &Positions, segs: &[Vec<(usize, usize)>], under_penalty: f64) -> TwistTerm {
    TwistTerm::with_axis(
        built,
        segs,
        K_TWIST_ONE_TURN,
        &[],
        MIN_STACK_BP,
        1.0,
        under_penalty,
        TwistAxis::OneTurn,
        Some(TwistBand::deposits()),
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

#[test]
fn the_diagonal_lever_is_the_ideal_duplexs_own_derivative() {
    // DIAGB_PER_TWIST_NM claims to be d(diagB)/d(twist) of an ideal A-form step. Take
    // that derivative off the duplex the exporter and the rests come from, so the
    // constant cannot drift away from the geometry it is derived from.
    use crate::model::helixfit::{ideal_duplex, HelixParams, AFORM_TWIST_DEG};
    let diag_b = |twist_deg: f64| -> f64 {
        let p = HelixParams { twist_deg, ..HelixParams::default() };
        let (a, b) = ideal_duplex(2, p).expect("two base pairs");
        crate::geom::dist(a[1], b[0])
    };
    // Central difference in degrees, converted to per-radian.
    let h = 1e-6;
    let d = (diag_b(AFORM_TWIST_DEG + h) - diag_b(AFORM_TWIST_DEG - h)) / (2.0 * h.to_radians());
    assert!(
        (d.abs() - DIAGB_PER_TWIST_NM).abs() < 1e-5,
        "lever {:.6} nm/rad against the constant {DIAGB_PER_TWIST_NM}",
        d.abs()
    );
    // And the rest it is taken at is the one the truss uses.
    assert!(
        (diag_b(AFORM_TWIST_DEG) - 0.8326).abs() < 1e-3,
        "diagB rest {}",
        diag_b(AFORM_TWIST_DEG)
    );
}

#[test]
fn the_wall_stiffness_is_the_unpairing_cost_in_the_twist_coordinate() {
    // K_COVALENT_WALL is the effective rung stiffness; the lever squared carries it into
    // pN*nm/rad^2. The ratio to the harmonic is what makes a ladder cost more than a
    // broken pair, so it is asserted, not just the product.
    let want = crate::units::K_COVALENT_WALL * DIAGB_PER_TWIST_NM * DIAGB_PER_TWIST_NM;
    assert!((K_TWIST_WALL - want).abs() < 1e-9, "{K_TWIST_WALL}");
    let ratio = K_TWIST_WALL / K_TWIST_ONE_TURN;
    assert!((ratio - 13.03).abs() < 0.01, "wall/harmonic {ratio:.4}");
}

#[test]
fn the_wall_stiffness_exceeds_the_harmonic_one() {
    // Below it the cubic continuation's coefficient turns negative and the term stops
    // being monotone in the overshoot.
    // Both are compile-time constants, so the check is too: this fails the BUILD, not
    // the suite, if either moves the wrong way.
    const {
        assert!(K_TWIST_WALL > K_TWIST_ONE_TURN);
        assert!(K_TWIST_WALL > K_TWIST);
    }
}

#[test]
fn the_band_is_the_deposit_interval_and_is_asymmetric() {
    let b = TwistBand::deposits();
    assert!((b.under.to_degrees() - 4.10).abs() < 1e-12);
    assert!((b.over.to_degrees() - 7.94).abs() < 1e-12);
    assert!(b.over > b.under, "deposited origami overtwists further than it undertwists");
    // The side is picked by the SIGN of the deviation, undertwist being negative.
    assert_eq!(b.half_width(-0.1), b.under);
    assert_eq!(b.half_width(0.1), b.over);
    // A thermal fluctuation fits inside the narrow side.
    let sigma = (crate::solve::curvature::KT_PN_NM * RISE_NM / C_TORSION).sqrt().to_degrees();
    assert!(
        b.under.to_degrees() > sigma,
        "band {} vs thermal sigma {sigma:.4}",
        b.under.to_degrees()
    );
}

#[test]
fn inside_the_band_the_banded_term_is_the_unbanded_one_bit_for_bit() {
    // The flag has to be inert where it claims to be, or every flags-off figure moves.
    let (built, segs) = off_axis_helix(12, 32.73, 0.0);
    let plain = one_turn_term(&built, &segs);
    let banded = banded_term(&built, &segs, 1.0);
    for extra in [0.0, 0.5, -0.5, 2.0, -2.0, 4.0] {
        let (probe, _) = off_axis_helix(12, 32.73, extra);
        let (ep, gp) = plain.energy_gradient(&probe);
        let (eb, gb) = banded.energy_gradient(&probe);
        assert_eq!(ep, eb, "{extra} deg/step inside the band: E {ep} vs {eb}");
        assert_eq!(gp, gb, "{extra} deg/step inside the band: gradient differs");
    }
}

#[test]
fn beyond_the_band_the_energy_and_its_first_two_derivatives_are_continuous() {
    // C2 across the edge on BOTH sides: value, slope and curvature of `banded` against
    // the harmonic it continues, by central difference of the analytic pair.
    let k = K_TWIST_ONE_TURN;
    let kw = K_TWIST_WALL;
    for w in [TwistBand::deposits().under, TwistBand::deposits().over] {
        let h = 1e-7;
        // The outside branch against the harmonic CONTINUED past the edge: agreeing in
        // value and slope to third order in h is the C2 statement, since the two branches
        // differ only by the cubic `rise/6 x^3`.
        let (e_out, de_out) = banded(w + h, k, w, kw);
        let a = w + h;
        assert!(
            (e_out - 0.5 * k * a * a).abs() < 1e-12,
            "value jumps: {e_out} vs {}",
            0.5 * k * a * a
        );
        // The slope's residual is not slack: it IS the cubic's `rise/2 x^2` at x = h. The
        // tolerance is the cancellation floor of a 1e-9 residual read off a 109 pN*nm/rad
        // slope, not a margin.
        let rise = (kw - k) / w;
        assert!(
            ((de_out - k * a) - 0.5 * rise * h * h).abs() < 1e-13,
            "slope residual {} is not the cubic's {}",
            de_out - k * a,
            0.5 * rise * h * h
        );
        // Curvature from the analytic slope, either side of the edge.
        let c_in = (banded(w - h, k, w, kw).1 - banded(w - 3.0 * h, k, w, kw).1) / (2.0 * h);
        let c_out = (banded(w + 3.0 * h, k, w, kw).1 - banded(w + h, k, w, kw).1) / (2.0 * h);
        assert!((c_in - k).abs() / k < 1e-4, "inside curvature {c_in} vs {k}");
        assert!((c_out - k).abs() / k < 1e-3, "curvature jumps at the edge: {c_out} vs {k}");
        // One half-width out the stiffness has reached the wall, and it keeps rising.
        let far = (banded(2.0 * w + h, k, w, kw).1 - banded(2.0 * w - h, k, w, kw).1) / (2.0 * h);
        assert!((far - kw).abs() / kw < 1e-3, "stiffness one half-width out {far} vs {kw}");
        // Monotone: no clamp, so the force never stops growing.
        assert!(banded(3.0 * w, k, w, kw).1 > banded(2.0 * w, k, w, kw).1);
    }
}

#[test]
fn the_band_prices_the_measured_ladder_far_above_the_unbounded_quadratic() {
    // A relaxed ladder step reads about 7 deg/step against the built 32.73, a deviation
    // of -25.7 deg. That is the deformation the band exists to forbid.
    let k = K_TWIST_ONE_TURN;
    let b = TwistBand::deposits();
    let d = (-25.73_f64).to_radians();
    let (e_band, _) = banded(d, k, b.under, K_TWIST_WALL);
    let e_harm = 0.5 * k * d * d;
    assert!(
        e_band / e_harm > 10.0,
        "band {e_band:.1} pN*nm vs harmonic {e_harm:.1} — ratio {:.1}",
        e_band / e_harm
    );
    // And it is worth hundreds of kT per step, so a stack of them is unreachable.
    assert!(
        e_band / crate::solve::curvature::KT_PN_NM > 300.0,
        "{} kT",
        e_band / crate::solve::curvature::KT_PN_NM
    );
}

#[test]
fn the_undertwist_penalty_scales_the_band_as_it_scales_the_harmonic() {
    // Asymmetry stays where it is: one mechanism, not a second parameter. Both the
    // harmonic and the wall take the multiplier, so the band's shape is unchanged and
    // only its height moves.
    let (built, segs) = off_axis_helix(12, 32.73, 0.0);
    let (under, _) = off_axis_helix(12, 32.73, -12.0);
    let (over, _) = off_axis_helix(12, 32.73, 12.0);
    let sym = banded_term(&built, &segs, 1.0);
    let asym = banded_term(&built, &segs, 3.0);
    assert!((asym.energy_gradient(&over).0 - sym.energy_gradient(&over).0).abs() < 1e-9);
    let ratio = asym.energy_gradient(&under).0 / sym.energy_gradient(&under).0;
    assert!((ratio - 3.0).abs() < 1e-9, "undertwist ratio {ratio}");
    // Outside the band on the undertwist side, which is where it matters.
    assert_eq!(sym.outside_band(&under).0, sym.len());
}

#[test]
fn the_banded_gradient_matches_a_central_difference_in_every_regime() {
    // Inside the band, straddling the edge, and deep in the stiff region. A gradient bug
    // in a stiffening term is what makes a landscape unsearchable, so all three are
    // probed and the deep one at the tightest tolerance the term can hold.
    let (built, segs) = off_axis_helix(12, 32.73, 0.0);
    for (label, extra) in [("inside", -2.0), ("edge", -4.10), ("deep", -25.0)] {
        let (mut probe, _) = off_axis_helix(12, 32.73, extra);
        for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
            *v += 0.004 * ((i % 7) as f64 - 3.0);
        }
        let t = banded_term(&built, &segs, 1.0);
        let (abs, scaled) =
            central_difference_max_abs(&probe, |p| t.energy_gradient(p), 1e-6, None);
        assert!(scaled < 1e-8, "{label}: max scaled gradient error {scaled:e} (absolute {abs:e})");
    }
    // And with the asymmetry on, so the multiplied branch is probed too.
    let (mut probe, _) = off_axis_helix(12, 32.73, -20.0);
    for (i, v) in probe.as_mut_slice().iter_mut().enumerate() {
        *v += 0.003 * ((i % 5) as f64 - 2.0);
    }
    let t = banded_term(&built, &segs, 3.0);
    let (_abs, scaled) = central_difference_max_abs(&probe, |p| t.energy_gradient(p), 1e-6, None);
    assert!(scaled < 1e-8, "asymmetric deep: max scaled gradient error {scaled:e}");
}

#[test]
fn the_band_edge_moves_with_the_observables_gain() {
    // A short stack's whole-stack chord over-reads or under-reads true twist, and
    // `k_scale` already carries that gain into the stiffness. The edge has to move with
    // it or a 5-bp stack would be banded at the wrong true twist.
    let (built, segs) = off_axis_helix(5, 32.73, 0.0);
    let t = banded_term(&built, &segs, 1.0);
    let gain = SHORT_STACK_GAIN[1];
    assert!((t.k_scale[0] - gain.powi(-2)).abs() < 1e-12);
    // Inside the gain-scaled edge costs the harmonic; outside costs more. The margin is
    // the observable's per-step spread on a 5-bp stack (0.87-1.08 per degree), not a
    // tolerance: at the edge itself some steps of the stack are over it and some are not.
    let edge_true = TWIST_BAND_UNDER_DEG;
    let (inside, _) = off_axis_helix(5, 32.73, -(edge_true - 1.2));
    let (outside, _) = off_axis_helix(5, 32.73, -(edge_true + 3.0));
    let plain = one_turn_term(&built, &segs);
    assert_eq!(plain.energy_gradient(&inside).0, t.energy_gradient(&inside).0);
    assert!(t.energy_gradient(&outside).0 > plain.energy_gradient(&outside).0);
    // The midpoint observable's gain sits in K_TWIST rather than in k_scale.
    let mid = TwistTerm::with_axis(
        &built,
        &segs,
        K_TWIST,
        &[],
        MIN_STACK_BP,
        1.0,
        1.0,
        TwistAxis::Midpoint,
        Some(TwistBand::deposits()),
    );
    assert!(mid.k_scale.is_empty());
    assert!(mid.band.is_some());
}

#[test]
fn the_banded_cost_is_unchanged_by_the_observables_gain() {
    // The band is stated in TRUE twist, so a given true deviation must cost the same in
    // whatever coordinate a step is measured in. Reading a deviation at gain `g` scales
    // the edge UP by `g` and both stiffnesses DOWN by `g^2` — the transform `k` itself
    // takes — and under it the whole banded energy is invariant, harmonic and cubic
    // alike. Scaling the wall by `k_scale` instead breaks this for the midpoint chord,
    // whose gain sits in K_TWIST with `k_scale` left empty: the wall would come out
    // TWIST_OBS_GAIN^2 = 2.05x too stiff.
    let (k, b) = (K_TWIST_ONE_TURN, TwistBand::deposits());
    for g in [1.0, TWIST_OBS_GAIN, 0.973, 1.045, 2.0] {
        for d_true_deg in [1.0_f64, -1.0, 4.0, -4.0, 9.0, -9.0, 25.0, -25.0] {
            let d = d_true_deg.to_radians();
            let w = b.half_width(d);
            let plain = banded(d, k, w, K_TWIST_WALL);
            let scaled = banded(g * d, k / (g * g), g * w, K_TWIST_WALL / (g * g));
            assert!(
                (plain.0 - scaled.0).abs() <= 1e-9 * plain.0.max(1.0),
                "gain {g} at {d_true_deg} deg: energy {} vs {}",
                plain.0,
                scaled.0
            );
            // The force transforms as a force must: dE/d|d| picks up 1/g.
            assert!(
                (plain.1 / g - scaled.1).abs() <= 1e-9 * (plain.1 / g).max(1.0),
                "gain {g} at {d_true_deg} deg: slope {} vs {}",
                plain.1 / g,
                scaled.1
            );
        }
    }
    // And the wiring reads the gain, not `k_scale`: under the midpoint chord the two
    // differ by TWIST_OBS_GAIN^2, so a step deep in the stiff region would cost that much
    // more if the term used `k_scale` (which is empty, hence 1.0) there.
    let (built, segs) = off_axis_helix(14, 32.73, 0.0);
    let mid = TwistTerm::with_axis(
        &built,
        &segs,
        K_TWIST,
        &[],
        MIN_STACK_BP,
        1.0,
        1.0,
        TwistAxis::Midpoint,
        Some(TwistBand::deposits()),
    );
    assert!(mid.k_scale.is_empty());
    let (probe, _) = off_axis_helix(14, 32.73, -25.0);
    let dev = mid.deviation_deg(&probe);
    let d = dev[dev.len() / 2].to_radians();
    let w = TwistBand::deposits().under * TWIST_OBS_GAIN;
    let want = banded(d, K_TWIST, w, K_TWIST_WALL / (TWIST_OBS_GAIN * TWIST_OBS_GAIN)).0;
    let naive = banded(d, K_TWIST, w, K_TWIST_WALL).0;
    let per_step = mid.energy_gradient(&probe).0 / mid.len() as f64;
    assert!(
        (per_step - want).abs() < 0.05 * want,
        "per-step midpoint cost {per_step:.2} against the gain-corrected {want:.2} \
         (uncorrected would be {naive:.2})"
    );
    assert!(naive / want > 1.5, "the correction this guards is only {:.2}x", naive / want);
}

#[test]
fn outside_band_counts_the_two_sides_separately_and_is_zero_without_a_band() {
    let (built, segs) = off_axis_helix(12, 32.73, 0.0);
    let t = banded_term(&built, &segs, 1.0);
    let (under, _) = off_axis_helix(12, 32.73, -10.0);
    let (over, _) = off_axis_helix(12, 32.73, 10.0);
    assert_eq!(t.outside_band(&built), (0, 0));
    assert_eq!(t.outside_band(&under), (t.len(), 0));
    assert_eq!(t.outside_band(&over), (0, t.len()));
    // A 9 deg overtwist is inside the wide side but a 9 deg undertwist is not.
    let (mild_over, _) = off_axis_helix(12, 32.73, 7.0);
    assert_eq!(t.outside_band(&mild_over), (0, 0));
    // No band is not "everything inside a band".
    assert_eq!(one_turn_term(&built, &segs).outside_band(&under), (0, 0));
}
