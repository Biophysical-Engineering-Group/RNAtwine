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

fn luminance(c: Rgb) -> f32 {
    0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]
}

#[test]
fn the_strand_ramp_lightens_all_the_way_from_the_five_prime_end() {
    // Direction must read without the hue: a colour-blind reader has only the lightness.
    let l: Vec<f32> = (0..=20).map(|k| luminance(strand_ramp(k as f32 / 20.0))).collect();
    assert!(l.windows(2).all(|w| w[1] > w[0]), "{l:?}");
    assert_eq!(strand_ramp(-1.0), strand_ramp(0.0));
    assert_eq!(strand_ramp(2.0), strand_ramp(1.0));
}

#[test]
fn the_flexibility_ramp_spans_its_range_on_a_log_scale_and_is_flat_beyond_it() {
    let near = |a: Rgb, b: Rgb| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-5);
    let (lo, hi) = (0.4, 3.2);
    assert!(near(flexibility(lo, lo, hi), srgb_hex(0x1f_6f_8b)));
    assert!(near(flexibility(hi, lo, hi), srgb_hex(0xe0_1b_00)));
    assert_eq!(flexibility(0.1, lo, hi), flexibility(lo, lo, hi));
    assert_eq!(flexibility(30.0, lo, hi), flexibility(hi, lo, hi));
    // Log: twice the low end is a third of the way up, the second stop itself.
    assert!(near(flexibility(0.8, lo, hi), srgb_hex(0xd6_c9_8f)));
    // No range: everything at the low end.
    assert_eq!(flexibility(2.0, 1.0, 1.0), flexibility(0.0, 1.0, 1.0));
}

#[test]
fn the_coarse_plains_are_distinct_and_cycle_over_copies_as_the_twines_do() {
    let all: std::collections::HashSet<u32> = PLAINS.iter().map(|t| t.1).collect();
    assert_eq!(all.len(), PLAINS.len());
    assert_eq!(PLAINS[0].1, palette::STRAND);
    let ring: Vec<(usize, usize)> = (0..5).map(|k| (k, (k + 1) % 5)).collect();
    assert_eq!(cycle_of_copies(0, 5, &ring, 3), twine_of_copies(0, 5, &ring));
    assert_eq!(cycle_of_copies(1, 4, &[(0, 1), (1, 2), (2, 3)], 2), [1, 0, 1, 0]);
}

#[test]
fn copies_joined_to_each_other_never_share_a_twine() {
    let used = |c: &[usize]| c.iter().collect::<std::collections::BTreeSet<_>>().len();
    let clash = |c: &[usize], joined: &[(usize, usize)]| joined.iter().any(|&(a, b)| c[a] == c[b]);
    for copies in 2..=12 {
        let chain: Vec<(usize, usize)> = (0..copies - 1).map(|k| (k, k + 1)).collect();
        let mut ring = chain.clone();
        ring.push((copies - 1, 0));
        for first in 0..TWINES.len() {
            let c = twine_of_copies(first, copies, &chain);
            assert!(!clash(&c, &chain), "chain of {copies}: {c:?}");
            assert_eq!((c[0], used(&c)), (first, 2), "a chain alternates two, from the first");
            if copies > 2 {
                let r = twine_of_copies(first, copies, &ring);
                assert!(!clash(&r, &ring), "ring of {copies}: {r:?}");
                // An even ring alternates two; an odd one needs the third, once.
                assert_eq!(used(&r), if copies % 2 == 1 { 3 } else { 2 }, "ring of {copies}");
                let third = (first + 2) % TWINES.len();
                assert_eq!(r.iter().filter(|&&x| x == third).count(), copies % 2);
            }
        }
    }
    // A tree grown a copy at a time, each joined to one before it: two twines.
    let tree = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (5, 6)];
    let c = twine_of_copies(0, 7, &tree);
    assert!(!clash(&c, &tree) && used(&c) == 2, "{c:?}");
    // A lattice of three rows of four, each tile joined to two of the next row.
    let rows: Vec<(usize, usize)> = (0..2)
        .flat_map(|r| {
            (0..4).flat_map(move |t| {
                [(r * 4 + t, (r + 1) * 4 + t), (r * 4 + t, (r + 1) * 4 + (t + 1) % 4)]
            })
        })
        .collect();
    let c = twine_of_copies(1, 12, &rows);
    assert!(!clash(&c, &rows), "{c:?}");
    // Nothing joined: every copy the first twine. No copies: nothing.
    assert_eq!(twine_of_copies(2, 3, &[]), [2, 2, 2]);
    assert!(twine_of_copies(0, 0, &[]).is_empty());
}
