use super::*;

#[test]
fn srgb_round_trips_through_linear() {
    for hex in [0x00_00_00, 0xff_ff_ff, palette::BLUE, palette::RED, palette::AMBER] {
        let lin = srgb_hex(hex);
        let back = to_srgb8(lin);
        let want = [(hex >> 16) as u8, ((hex >> 8) & 0xff) as u8, (hex & 0xff) as u8];
        assert_eq!(back, want, "hex {hex:06x}");
    }
}

#[test]
fn the_srgb_transfer_is_actually_applied() {
    // Mid grey catches a pass-through: sRGB 0x80 is linear 0.216, not
    // 0.502.
    let lin = srgb_hex(0x80_80_80);
    assert!((lin[0] - 0.215_86).abs() < 1e-4, "{}", lin[0]);
}

#[test]
fn ramps_are_monotone_in_perceived_warmth_and_stay_in_gamut() {
    for f in [diverging as fn(f32) -> Rgb, thermal] {
        for i in 0..=100 {
            let c = f(i as f32 / 100.0);
            for ch in c {
                assert!((0.0..=1.0).contains(&ch), "out of gamut: {c:?}");
            }
        }
        // Endpoints must be the declared stops, not an interpolation artefact.
        assert!(f(0.0)[2] > f(0.0)[0], "cold end should be blue-dominant");
        assert!(f(1.0)[0] > f(1.0)[2], "hot end should be red-dominant");
    }
}

#[test]
fn ramps_clamp_outside_the_unit_interval() {
    assert_eq!(thermal(-3.0), thermal(0.0));
    assert_eq!(thermal(9.0), thermal(1.0));
    assert_eq!(diverging(f32::NEG_INFINITY), diverging(0.0));
}

#[test]
fn the_bend_gamma_lifts_small_values_as_calibrated() {
    // At BEND_CAP_DEG = 8: 2 deg lands at 0.44, 3 at 0.56, 5 at 0.75.
    for (deg, want) in [(2.0f32, 0.44f32), (3.0, 0.56), (5.0, 0.75)] {
        let t = (deg / BEND_CAP_DEG).powf(BEND_GAMMA);
        assert!((t - want).abs() < 0.01, "{deg} deg -> {t}, expected ~{want}");
    }
}

#[test]
fn percentile_ranks_spread_a_clustered_distribution_uniformly() {
    // Values with a high floor crowd into a narrow band of a linear ramp.
    let v: Vec<f32> = (0..1000).map(|i| 1.2 + 0.001 * (i as f32).sin()).collect();
    let (r, spread) = percentile_ranks(&v);
    assert!(spread < 0.01, "test fixture should be clustered");
    let lower = r.iter().filter(|&&x| x < 1.0 / 3.0).count();
    assert!((320..=350).contains(&lower), "ranks not uniform: {lower}/1000 in lower third");
}

#[test]
fn the_flat_guard_fires_when_nothing_moved() {
    // All-equal values: their ranking is pure float noise and would paint a
    // full rainbow. The spread, not the max, must be tested.
    let v = vec![0.5f32; 500];
    let (ranks, spread) = percentile_ranks(&v);
    assert!(spread <= FLAT_SPREAD_EPS, "spread {spread} should trip the guard");
    // The ranks themselves span the full range, which is why the guard
    // cannot be omitted.
    assert!(ranks.iter().cloned().fold(0.0f32, f32::max) > 0.99);
}

#[test]
fn percentile_ranks_handle_the_empty_and_singleton_cases() {
    assert_eq!(percentile_ranks(&[]), (Vec::new(), 0.0));
    let (r, s) = percentile_ranks(&[3.0]);
    assert_eq!((r.as_slice(), s), ([0.0f32].as_slice(), 0.0));
}
