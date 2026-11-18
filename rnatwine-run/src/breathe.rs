//! The idle motion of a relaxed structure: its softest modes, each swinging at its harmonic
//! thermal amplitude, as a displacement to draw. A picture of the modes, not a trajectory:
//! the amplitudes are the model's, the speeds and phases are chosen to make a loop that
//! repeats. A mode too soft for a straight-line swing to picture is held to where it can.
//! Lengths in nm, time in seconds.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::solve::modes::{Mode, KT_PN_NM};

/// The temperature [`KT_PN_NM`] is for, K.
pub const KELVIN: f64 = 310.0;

/// The time the softest mode takes for one swing, s. The loop repeats after this long.
pub const PERIOD_S: f64 = 4.0;

/// The most modes mixed.
pub const MIXED_MAX: usize = 8;

/// What is drawn: how many of the softest modes, at what temperature, and at what share of
/// the harmonic amplitude there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Breath {
    pub mixed: usize,
    pub kelvin: f64,
    pub gain: f64,
}

impl Default for Breath {
    fn default() -> Self {
        Self { mixed: MIXED_MAX, kelvin: KELVIN, gain: 0.25 }
    }
}

/// The most a backbone step is drawn changed by one mode, nm: about half a step, which is
/// where a nucleotide carried along a straight line stops looking like one swung on its
/// neighbour.
pub const STEP_CHANGE_MAX_NM: f64 = 0.3;

/// How far along mode `m` its picture holds: the mode coordinate at which the backbone step
/// it changes most (`steps`, pairs of bonded nucleotides) has changed by
/// [`STEP_CHANGE_MAX_NM`]. Infinite for a mode that carries every step along unchanged.
#[must_use]
pub fn reach(m: &Mode, steps: &[(usize, usize)]) -> f64 {
    let at = |i: usize| m.vector.get(3 * i..3 * i + 3);
    let change = steps
        .iter()
        .filter_map(|&(i, j)| {
            let (a, b) = (at(i)?, at(j)?);
            Some((0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt())
        })
        .fold(0.0, f64::max);
    STEP_CHANGE_MAX_NM / change
}

impl Breath {
    /// The amplitude mode `m` is drawn at: `gain * sqrt(kT / lambda)`, the harmonic thermal
    /// amplitude times the share asked for, but no farther than [`reach`]. A mode soft
    /// enough to be cut is one the harmonic estimate does not describe: its nucleotides
    /// would be carried many bond lengths along a straight line.
    #[must_use]
    pub fn amplitude(&self, m: &Mode, steps: &[(usize, usize)]) -> f64 {
        let kt = KT_PN_NM * self.kelvin / KELVIN;
        (self.gain * (kt / m.lambda).sqrt()).min(reach(m, steps))
    }

    /// How many of the modes drawn are cut short by [`reach`].
    #[must_use]
    pub fn held(&self, modes: &[Mode], steps: &[(usize, usize)]) -> usize {
        modes
            .iter()
            .take(self.mixed.max(1))
            .filter(|m| self.amplitude(m, steps) < self.amplitude(m, &[]))
            .count()
    }

    /// The displacement of every coordinate (three per nucleotide) at time `t`. Mode `j`
    /// (softest first) swings at its [`Self::amplitude`], `1 + j / 2` times a period, each
    /// from its own phase so the modes do not all pass through rest together; a single mode
    /// starts from rest.
    #[must_use]
    pub fn displacement(&self, modes: &[Mode], steps: &[(usize, usize)], t: f64) -> Vec<f64> {
        let mut dx = vec![0.0; modes.first().map_or(0, |m| m.vector.len())];
        for (j, m) in modes.iter().take(self.mixed.max(1)).enumerate() {
            let phase = if self.mixed <= 1 { 0.0 } else { j as f64 * 2.399_963 };
            let turns = (1 + j / 2) as f64 * t / PERIOD_S;
            let q = self.amplitude(m, steps) * (std::f64::consts::TAU * turns + phase).sin();
            for (d, v) in dx.iter_mut().zip(&m.vector) {
                *d += q * v;
            }
        }
        dx
    }
}

#[cfg(test)]
#[path = "tests/breathe.rs"]
mod tests;
