use super::*;

fn mode(lambda: f64, vector: Vec<f64>) -> Mode {
    Mode { lambda, vector, residual: 0.0 }
}

#[test]
fn one_mode_starts_at_rest_and_peaks_at_its_thermal_amplitude_a_quarter_period_on() {
    let m = [mode(4.0, vec![1.0, 0.0, 0.0])];
    let b = Breath { mixed: 1, kelvin: KELVIN, gain: 1.0 };
    assert!(b.displacement(&m, &[], 0.0)[0].abs() < 1e-12);
    let peak = b.displacement(&m, &[], PERIOD_S / 4.0)[0];
    assert!((peak - (KT_PN_NM / 4.0).sqrt()).abs() < 1e-12, "{peak}");
}

#[test]
fn the_amplitude_goes_as_the_gain_and_as_the_root_of_the_temperature() {
    let m = [mode(2.0, vec![0.0, 1.0, 0.0])];
    let at = |kelvin: f64, gain: f64| {
        Breath { mixed: 1, kelvin, gain }.displacement(&m, &[], PERIOD_S / 4.0)[1]
    };
    assert!((at(KELVIN, 0.25) / at(KELVIN, 1.0) - 0.25).abs() < 1e-12);
    assert!((at(KELVIN / 4.0, 1.0) / at(KELVIN, 1.0) - 0.5).abs() < 1e-12);
    assert_eq!(at(0.0, 1.0), 0.0);
}

#[test]
fn a_mix_repeats_after_one_period_and_takes_only_the_modes_asked_for() {
    let m = [
        mode(1.0, vec![1.0, 0.0, 0.0]),
        mode(2.0, vec![0.0, 1.0, 0.0]),
        mode(3.0, vec![0.0, 0.0, 1.0]),
    ];
    let b = Breath { mixed: 2, ..Breath::default() };
    let (a, later) = (b.displacement(&m, &[], 0.7), b.displacement(&m, &[], 0.7 + PERIOD_S));
    for k in 0..3 {
        assert!((a[k] - later[k]).abs() < 1e-12);
    }
    assert!(a[0] != 0.0 && a[1] != 0.0, "{a:?}");
    assert_eq!(a[2], 0.0, "the third mode was not asked for");
}

#[test]
fn no_modes_is_no_motion() {
    assert!(Breath::default().displacement(&[], &[], 1.0).is_empty());
}

#[test]
fn a_floppy_mode_is_held_where_its_backbone_steps_would_be_torn_and_a_stiff_one_is_not() {
    // Three nucleotides in a row; steps 0-1 and 1-2. The floppy mode swings nucleotide 2 on
    // its own, softly enough for a thermal amplitude of tens of nm.
    let steps = [(0, 1), (1, 2)];
    let floppy = mode(1e-4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0]);
    let b = Breath { mixed: 1, kelvin: KELVIN, gain: 1.0 };
    let free = (KT_PN_NM / 1e-4).sqrt();
    assert!(free > 100.0, "the fixture should be wild: {free} nm");
    assert!((reach(&floppy, &steps) - STEP_CHANGE_MAX_NM).abs() < 1e-12);
    let peak = b.displacement(std::slice::from_ref(&floppy), &steps, PERIOD_S / 4.0);
    assert!((peak[7] - STEP_CHANGE_MAX_NM).abs() < 1e-12, "held: {}", peak[7]);
    assert_eq!(b.held(std::slice::from_ref(&floppy), &steps), 1);
    // Unbonded, nothing holds it: the limit is the backbone's, not a cap on distance.
    assert!(
        (b.displacement(std::slice::from_ref(&floppy), &[], PERIOD_S / 4.0)[7] - free).abs() < 1e-9
    );

    // A mode that carries the three along together changes no step, however far it goes.
    let s = 1.0 / 3.0_f64.sqrt();
    let together = mode(1e-4, vec![s, 0.0, 0.0, s, 0.0, 0.0, s, 0.0, 0.0]);
    assert!(reach(&together, &steps).is_infinite());
    assert_eq!(b.held(std::slice::from_ref(&together), &steps), 0);
    assert!((b.displacement(&[together], &steps, PERIOD_S / 4.0)[0] - free * s).abs() < 1e-9);

    // At a small enough share the floppy mode is inside its reach and is drawn as asked.
    let small = Breath { gain: 1e-3, ..b };
    assert_eq!(small.held(std::slice::from_ref(&floppy), &steps), 0);
    assert!((small.displacement(&[floppy], &steps, PERIOD_S / 4.0)[7] - 1e-3 * free).abs() < 1e-9);
}

#[test]
fn a_loose_end_is_not_drawn_and_a_motion_of_the_whole_is() {
    // Twenty nucleotides: one mode on the first alone, one on all alike, one on three.
    let on = |k: usize| {
        let mut v = vec![0.0; 60];
        (0..k).for_each(|i| v[3 * i] = 1.0 / (k as f64).sqrt());
        v
    };
    let (end, whole, part) = (mode(1e-4, on(1)), mode(1e-2, on(20)), mode(2e-2, on(3)));
    assert!((moved(&end) - 1.0).abs() < 1e-9 && (moved(&whole) - 20.0).abs() < 1e-9);
    let kept = collective(vec![end, whole.clone(), part.clone()]);
    assert_eq!(kept, vec![whole, part]);
    assert_eq!(search_size(1), SPREAD_MODES + LOCAL_PER_COPY);
    assert_eq!(search_size(0), search_size(1));
    assert_eq!(search_size(100), SEARCH_MAX);
    // Widened by doubling to the cap, then no further.
    let mut k = search_size(1);
    let mut seen = vec![k];
    while let Some(w) = widened(k) {
        assert!(w > k);
        k = w;
        seen.push(k);
    }
    assert_eq!(*seen.last().unwrap(), SEARCH_MAX);
    assert_eq!(seen, [52, 104, 208, 320]);
}
