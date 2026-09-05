//! Colour ramps and the palette.
//!
//! Panels compared across a run use a fixed cap, not a per-panel percentile: a per-panel cap would renormalise each structure to its own worst value, making differently-deformed panels look alike.
//!
//! Strain and bend use absolute caps; displacement uses a rank ramp with a flat-colour guard for structures that did not move.

/// Linear RGB triple, as uploaded to the GPU.
pub type Rgb = [f32; 3];

/// sRGB hex to linear RGB.
///
/// Returns linear values: the surface is sRGB-encoded and expects linear input, not the raw byte.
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
        let s = if v <= 0.003_130_8 { v * 12.92 } else { 1.055 * v.powf(1.0 / 2.4) - 0.055 };
        (s * 255.0 + 0.5) as u8
    };
    [f(c[0]), f(c[1]), f(c[2])]
}

fn lerp(a: Rgb, b: Rgb, t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

fn ramp_stops(stops: &[u32], t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0);
    let n = stops.len() - 1;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let seg = ((t * n as f32).floor() as usize).min(n - 1);
    let u = t * n as f32 - seg as f32;
    lerp(srgb_hex(stops[seg]), srgb_hex(stops[seg + 1]), u)
}

/// The named palette.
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
    /// Undeclared bulged kissing loop — violet, distinct from the KL pair and crossover colours.
    ///
    /// Marks a pseudoknot helix the dict never declared.
    pub const BKL: u32 = 0xa0_5c_d0;
    /// Selection highlight.
    pub const SELECT: u32 = 0xff_d0_2e;
    /// Background.
    pub const BACKGROUND: u32 = 0x12_14_18;
    /// Per-stack cycle.
    pub const STACKS: [u32; 12] = [
        0x1f_6f_8b, 0xc1_44_2e, 0xc9_8a_2e, 0x4f_7a_3a, 0x7a_4f_8b, 0x2f_8b_7a, 0x8b_5a_2f,
        0x3a_5f_9a, 0x9a_3a_6a, 0x5a_8b_2f, 0x2f_5a_8b, 0x8b_2f_4f,
    ];
}

/// Diverging blue - grey - brick ramp.
///
/// Used for displacement, where mid values should read as neutral.
#[must_use]
pub fn diverging(t: f32) -> Rgb {
    ramp_stops(&[0x1f_6f_8b, 0xbe_be_be, 0xc1_44_2e], t)
}

/// Cap for the bend/strain ramp, in degrees.
pub const BEND_CAP_DEG: f32 = 8.0;
/// Gamma < 1 lifts small values up the scale, so moderate bending is visible.
pub const BEND_GAMMA: f32 = 0.6;

/// Four-stop blue - straw - orange - red ramp.
///
/// Keeps visible hue through the middle of the range, unlike [`diverging`], so moderate bending stays visible.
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

/// Rank-normalise a slice to `0..1` by sort position, returning the ranks and the observed spread.
///
/// Ranking avoids linear normalisation wasting contrast on a high-floor quantity; callers must test the returned spread, not the maximum, since near-identical values rank as noise.
#[must_use]
pub fn percentile_ranks(values: &[f32]) -> (Vec<f32>, f32) {
    let n = values.len();
    if n == 0 {
        return (Vec::new(), 0.0);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| values[a].partial_cmp(&values[b]).unwrap_or(std::cmp::Ordering::Equal));
    let denom = (n.saturating_sub(1)).max(1) as f32;
    let mut ranks = vec![0.0f32; n];
    for (r, &i) in order.iter().enumerate() {
        ranks[i] = r as f32 / denom;
    }
    let spread = values[order[n - 1]] - values[order[0]];
    (ranks, spread)
}

/// Below this spread a rank ramp is noise, so the caller should paint flat.
pub const FLAT_SPREAD_EPS: f32 = 1e-4;

#[cfg(test)]
#[path = "tests/colour.rs"]
mod tests;
