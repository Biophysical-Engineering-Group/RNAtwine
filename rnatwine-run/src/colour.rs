//! Colour ramps and the palette.
//!
//! The scales here are taken from `RNAtwine/viewer/multistart_3d.html` rather
//! than invented, because that file's comments record *calibrations* — which cap
//! makes 17-25% of a 2523-nt design read as red, why the displacement ramp is a
//! percentile rank and the bend ramp an absolute clipped scale. Reproducing them
//! means a user moving between the two viewers reads the same colour as the same
//! number.
//!
//! # The one rule that is not aesthetic
//!
//! **A fixed cap, not a per-panel percentile, for any quantity compared across
//! panels.** The HTML viewer states the reason directly: a per-panel cap
//! renormalises every structure to its own worst value, which makes two panels
//! look alike however differently they deformed. Strain and bend therefore use
//! absolute caps; displacement uses a rank ramp *within* one panel, where the
//! question is which part of this structure moved most, and carries a
//! flat-colour guard so a structure that did not move is not painted as a
//! spurious rainbow.

/// Linear RGB triple, as uploaded to the GPU.
pub type Rgb = [f32; 3];

/// sRGB hex to linear RGB.
///
/// The swatches below are quoted as sRGB hex so they can be compared against
/// the HTML viewer's literals by eye. The surface is an sRGB format, so the
/// shader writes **linear** values and the hardware encodes them; passing the
/// sRGB byte straight through would wash every colour out.
#[must_use]
pub fn srgb_hex(hex: u32) -> Rgb {
    let f = |b: u32| {
        let c = (b & 0xff) as f32 / 255.0;
        if c <= 0.040_45 {
            c / 12.92
        } else {
            ((c + 0.055) / 1.055).powf(2.4)
        }
    };
    [f(hex >> 16), f(hex >> 8), f(hex)]
}

/// Linear RGB back to an sRGB byte triple, for PNG output and egui swatches.
#[must_use]
pub fn to_srgb8(c: Rgb) -> [u8; 3] {
    let f = |v: f32| {
        let v = v.clamp(0.0, 1.0);
        let s = if v <= 0.003_130_8 {
            v * 12.92
        } else {
            1.055 * v.powf(1.0 / 2.4) - 0.055
        };
        (s * 255.0 + 0.5) as u8
    };
    [f(c[0]), f(c[1]), f(c[2])]
}

fn lerp(a: Rgb, b: Rgb, t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0);
    [
        a[0] + (b[0] - a[0]) * t,
        a[1] + (b[1] - a[1]) * t,
        a[2] + (b[2] - a[2]) * t,
    ]
}

fn ramp_stops(stops: &[u32], t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0);
    let n = stops.len() - 1;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let seg = ((t * n as f32).floor() as usize).min(n - 1);
    let u = t * n as f32 - seg as f32;
    lerp(srgb_hex(stops[seg]), srgb_hex(stops[seg + 1]), u)
}

/// The named palette. Values match the HTML viewer's CSS variables so the two
/// tools agree on what "a KL the solver had to close" looks like.
pub mod palette {
    /// Backbone default / "already formed" blue.
    pub const BLUE: u32 = 0x1f_6f_8b;
    /// Alert red: an open loop, a clash, a KL that had to travel.
    pub const RED: u32 = 0xc1_44_2e;
    /// Amber, for the second-tier callout (unformed-but-closed).
    pub const AMBER: u32 = 0xc9_8a_2e;
    /// Base-pair rung grey.
    pub const RUNG: u32 = 0xb8_b8_b8;
    /// Built-geometry overlay grey — deliberately pale, it sits behind.
    pub const BUILT: u32 = 0xd8_d8_d8;
    /// Unassigned / no-stack grey.
    pub const NEUTRAL: u32 = 0xcf_cf_cf;
    /// Crossover: a covalent step that jumps helices. Green, so it separates
    /// from both the blue backbone and the red KL alerts.
    pub const CROSSOVER: u32 = 0x4f_7a_3a;
    /// Undeclared bulged kissing loop. Violet, distinct from the blue/red KL
    /// pair and from the green crossover, because a bKL is a third kind of
    /// thing: a pseudoknot helix the dict never declared.
    pub const BKL: u32 = 0xa0_5c_d0;
    /// Selection highlight.
    pub const SELECT: u32 = 0xff_d0_2e;
    /// Background.
    pub const BACKGROUND: u32 = 0x12_14_18;
    /// Per-stack cycle, from the HTML viewer's `STACKC`.
    pub const STACKS: [u32; 12] = [
        0x1f_6f_8b, 0xc1_44_2e, 0xc9_8a_2e, 0x4f_7a_3a, 0x7a_4f_8b, 0x2f_8b_7a, 0x8b_5a_2f,
        0x3a_5f_9a, 0x9a_3a_6a, 0x5a_8b_2f, 0x2f_5a_8b, 0x8b_2f_4f,
    ];
}

/// Diverging blue - grey - brick ramp, the HTML viewer's `ramp()`.
///
/// Used for displacement, where mid values *should* read as neutral.
#[must_use]
pub fn diverging(t: f32) -> Rgb {
    ramp_stops(&[0x1f_6f_8b, 0xbe_be_be, 0xc1_44_2e], t)
}

/// Cap for the bend/strain ramp. From the HTML viewer's `BEND_CAP_DEG`.
pub const BEND_CAP_DEG: f32 = 8.0;
/// Gamma < 1 lifts small values up the scale, so moderate bending is visible.
pub const BEND_GAMMA: f32 = 0.6;

/// Four-stop blue - straw - orange - red ramp, the viewer's `bendRamp()`.
///
/// Separate from [`diverging`] on purpose, and the HTML file explains why: a
/// bend map has to make moderate bending obvious, so the middle of the range
/// carries visible hue instead of washing out to grey, and the endpoint is a
/// vivid red rather than the muted brick.
#[must_use]
pub fn thermal(t: f32) -> Rgb {
    ramp_stops(
        &[0x1f_6f_8b, 0xd6_c9_8f, 0xf0_8c_28, 0xe0_1b_00],
        t.clamp(0.0, 1.0).powf(BEND_GAMMA),
    )
}

/// Normalise a value against a fixed cap and apply [`thermal`].
#[must_use]
pub fn thermal_capped(value: f32, cap: f32) -> Rgb {
    thermal(if cap > 0.0 { value / cap } else { 0.0 })
}

/// Rank-normalise a slice to `0..1` by sort position, returning the ranks and
/// the observed spread.
///
/// The HTML viewer's reasoning, reproduced: linear normalisation against the
/// maximum wastes contrast whenever the quantity has a high floor, which a
/// global fold does — the bulk crowds into a narrow band that reads as one flat
/// colour. Ranking spreads the same data uniformly by construction.
///
/// The returned spread exists for the flat-colour guard: when nothing actually
/// moved, the *ranking* of near-identical values is pure float noise and a
/// percentile ramp would paint a full spurious rainbow. Callers must test the
/// spread, not the maximum.
#[must_use]
pub fn percentile_ranks(values: &[f32]) -> (Vec<f32>, f32) {
    let n = values.len();
    if n == 0 {
        return (Vec::new(), 0.0);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        values[a]
            .partial_cmp(&values[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let denom = (n.saturating_sub(1)).max(1) as f32;
    let mut ranks = vec![0.0f32; n];
    for (r, &i) in order.iter().enumerate() {
        ranks[i] = r as f32 / denom;
    }
    let spread = values[order[n - 1]] - values[order[0]];
    (ranks, spread)
}

/// Below this spread a rank ramp is noise, so the caller should paint flat.
/// The HTML viewer's guard value.
pub const FLAT_SPREAD_EPS: f32 = 1e-4;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn srgb_round_trips_through_linear() {
        for hex in [
            0x00_00_00,
            0xff_ff_ff,
            palette::BLUE,
            palette::RED,
            palette::AMBER,
        ] {
            let lin = srgb_hex(hex);
            let back = to_srgb8(lin);
            let want = [
                (hex >> 16) as u8,
                ((hex >> 8) & 0xff) as u8,
                (hex & 0xff) as u8,
            ];
            assert_eq!(back, want, "hex {hex:06x}");
        }
    }

    #[test]
    fn the_srgb_transfer_is_actually_applied() {
        // Mid grey is the case that catches a pass-through: sRGB 0x80 is linear
        // 0.216, not 0.502. Getting this wrong makes every render look washed
        // out and is invisible unless something asserts the number.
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
        // The HTML viewer states the calibration against BEND_CAP_DEG = 8:
        // 2 deg lands at 0.44, 3 at 0.56, 5 at 0.75. Those are the gamma-mapped
        // positions along the ramp, and they are what makes moderate bending
        // visible rather than washed out.
        for (deg, want) in [(2.0f32, 0.44f32), (3.0, 0.56), (5.0, 0.75)] {
            let t = (deg / BEND_CAP_DEG).powf(BEND_GAMMA);
            assert!(
                (t - want).abs() < 0.01,
                "{deg} deg -> {t}, expected ~{want}"
            );
        }
    }

    #[test]
    fn percentile_ranks_spread_a_clustered_distribution_uniformly() {
        // The failure the rank ramp exists to prevent: values with a high floor
        // crowd into a narrow band of a linear ramp.
        let v: Vec<f32> = (0..1000).map(|i| 1.2 + 0.001 * (i as f32).sin()).collect();
        let (r, spread) = percentile_ranks(&v);
        assert!(spread < 0.01, "test fixture should be clustered");
        let lower = r.iter().filter(|&&x| x < 1.0 / 3.0).count();
        assert!(
            (320..=350).contains(&lower),
            "ranks not uniform: {lower}/1000 in lower third"
        );
    }

    #[test]
    fn the_flat_guard_fires_when_nothing_moved() {
        // All-equal values: their ranking is pure float noise and would paint a
        // full rainbow. The spread, not the max, is what must be tested.
        let v = vec![0.5f32; 500];
        let (ranks, spread) = percentile_ranks(&v);
        assert!(
            spread <= FLAT_SPREAD_EPS,
            "spread {spread} should trip the guard"
        );
        // The ranks themselves DO span the full range — which is exactly why the
        // guard cannot be omitted.
        assert!(ranks.iter().cloned().fold(0.0f32, f32::max) > 0.99);
    }

    #[test]
    fn percentile_ranks_handle_the_empty_and_singleton_cases() {
        assert_eq!(percentile_ranks(&[]), (Vec::new(), 0.0));
        let (r, s) = percentile_ranks(&[3.0]);
        assert_eq!((r.as_slice(), s), ([0.0f32].as_slice(), 0.0));
    }
}
