//! Colour ramps and the palette.
//!
//! Panels compared across a run use a fixed cap, not a per-panel percentile, which would
//! renormalise each structure to its own worst value. Strain and bend use absolute caps;
//! displacement uses a rank ramp with a flat-color guard for structures that did not move.
//!
//! Long-form notes: docs/app.md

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

/// The undyed twines the twine style offers when nothing is mapped onto the strand: name and
/// colour, the default first.
pub const TWINES: [(&str, u32); 3] =
    [("jute", palette::TWINE), ("sisal", 0xd6_c0_95), ("hemp", 0xb7_a4_80)];

/// The coarse style's strand colours when nothing is mapped onto it, sapphire first; an
/// assembly's copies take them in turn as the twines do ([`cycle_of_copies`]).
pub const PLAINS: [(&str, u32); 3] =
    [("sapphire", palette::STRAND), ("gold", 0xd9_a4_3c), ("jade", 0x2e_9e_7b)];

/// Which twine each copy of an assembly is drawn in, as indices into [`TWINES`], so that
/// copies joined to each other differ where three twines allow it. `joined` is the pairs
/// of copies that share a join. Copies are taken in order, each given the first twine,
/// counting on from `first`, that no copy already joined to it has: two twines alternate
/// along a chain, a tree or a ring of an even number, and a ring of an odd number takes
/// the third for its last copy. A copy joined to all three takes them in turn.
#[must_use]
pub fn twine_of_copies(first: usize, copies: usize, joined: &[(usize, usize)]) -> Vec<usize> {
    cycle_of_copies(first, copies, joined, TWINES.len())
}

/// [`twine_of_copies`] over a list of `n` colours: indices into it.
#[must_use]
pub fn cycle_of_copies(
    first: usize,
    copies: usize,
    joined: &[(usize, usize)],
    n: usize,
) -> Vec<usize> {
    let n = n.max(1);
    let mut out: Vec<usize> = Vec::with_capacity(copies);
    for k in 0..copies {
        let taken = |c: usize| {
            joined.iter().any(|&(a, b)| {
                let other = if a == k { b } else { a };
                (a == k || b == k) && other < k && out[other] == c
            })
        };
        let free = (0..n).map(|d| (first + d) % n).find(|&c| !taken(c));
        out.push(free.unwrap_or((first + k) % n));
    }
    out
}

/// The named palette.
pub mod palette {
    /// Backbone default / "already formed" blue.
    pub const BLUE: u32 = 0x1f_6f_8b;
    /// Undyed jute: the strand colour of the twine style when nothing is mapped onto it.
    pub const TWINE: u32 = 0xbe_9b_63;
    /// The strand colour when nothing is mapped onto it: sapphire.
    pub const STRAND: u32 = 0x2a_7e_d1;
    /// Alert red: an open loop, a clash, a KL that had to travel.
    pub const RED: u32 = 0xc1_44_2e;
    /// Amber, for the second-tier callout (unformed-but-closed).
    pub const AMBER: u32 = 0xc9_8a_2e;
    /// Base-pair rung gray.
    pub const RUNG: u32 = 0xb8_b8_b8;
    /// Built-geometry overlay gray — deliberately pale, it sits behind.
    pub const BUILT: u32 = 0xd8_d8_d8;
    /// Unassigned / no-stack gray.
    pub const NEUTRAL: u32 = 0xcf_cf_cf;
    /// Crossover: a covalent step that jumps helices. Green, so it separates
    /// from both the blue backbone and the red KL alerts.
    pub const CROSSOVER: u32 = 0x4f_7a_3a;
    /// Undeclared bulged kissing loop — violet, distinct from the KL pair and crossover colors.
    ///
    /// Marks a pseudoknot helix the dict never declared.
    pub const BKL: u32 = 0xa0_5c_d0;
    /// Selection highlight.
    pub const SELECT: u32 = 0xff_d0_2e;
    /// Background.
    pub const BACKGROUND: u32 = 0x12_14_18;
}

/// Diverging blue - gray - brick ramp.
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

/// Cap of the flexibility ramp, nm: a harmonic RMSF at or above it is drawn at the ramp's end.
/// A display choice, not a fit.
const FLEX_STOPS: [u32; 4] = [0x1f_6f_8b, 0xd6_c9_8f, 0xf0_8c_28, 0xe0_1b_00];

/// A harmonic RMSF in nm on the flexibility ramp, teal at `lo` to red at `hi`, on a log
/// scale. RMSF spreads by factors, and each design has its own range (a lone tile's runs from
/// about 0.35 to 1.5 nm, a dimer's from 1 to 40), so the ramp spans the design's range
/// ([`crate::scene::Scene::rmsf_range`]) rather than a fixed cap.
#[must_use]
pub fn flexibility(rmsf_nm: f32, lo: f32, hi: f32) -> Rgb {
    let t = if lo > 0.0 && hi > lo { (rmsf_nm.max(lo) / lo).ln() / (hi / lo).ln() } else { 0.0 };
    ramp_stops(&FLEX_STOPS, t)
}

/// Sapphire to sand to gold along a strand, `t` 0 at the 5' end and 1 at the 3' end. Lightness
/// rises with `t`, so the direction reads without the hue.
#[must_use]
pub fn strand_ramp(t: f32) -> Rgb {
    ramp_stops(&[0x24_63_ae, 0x47_84_ad, 0x8d_a2_90, 0xc8_b3_74, 0xf3_c4_43], t)
}

/// Normalise a value against a fixed cap and apply [`thermal`].
#[must_use]
pub fn thermal_capped(value: f32, cap: f32) -> Rgb {
    thermal(if cap > 0.0 { value / cap } else { 0.0 })
}

/// Rank-normalize a slice to `0..1` by sort position, returning the ranks and the observed spread.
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
