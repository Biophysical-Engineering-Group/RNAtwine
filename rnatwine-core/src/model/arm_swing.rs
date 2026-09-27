//! The start for a join through a loop that closes on its own tile.
//!
//! Such a loop's two halves pair with each other in the drawing, so the partner slot a join
//! fits the next copy onto is already filled by the tile's own other half, and the copies
//! would start on top of each other. Instead each half's hairpin arm (the stacked stem run
//! from the loop back to where the pairing or the stack breaks) is turned 90 degrees about
//! its base, toward a common direction, before the copies are placed. Sterics decide the
//! direction: [`candidate_directions`] are scored by the overlap they start with.
//!
//! Only the START moves. Every rest is still read from the drawn copy, so the arms' hinges
//! pull back toward the drawing and the relax settles the angle.
//!
//! Long-form notes: docs/assembly.md

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{add, cross, mat_vec, mean, normalized, scale, Mat3};

/// Largest step between consecutive stem base-pair midpoints still read as stacked, nm.
/// An A-form rise is about 0.28 nm; a crossover or junction jump is well over 1 nm.
pub const STACK_STEP_MAX_NM: f64 = 0.8;

/// Two sites closer than this start in contact, nm: the upper edge of the report's close
/// contacts.
pub const SWING_CLASH_NM: f64 = 0.6;

/// One half's hairpin arm.
#[derive(Debug, Clone, PartialEq)]
pub struct Arm {
    /// Every nucleotide that turns with the arm: the stem's base pair through the loop.
    pub idx: std::ops::RangeInclusive<usize>,
    /// The midpoint of the stem's base pair, the hinge, nm.
    pub pivot: Vec3,
    /// From the pivot toward the half, unit.
    pub axis: Vec3,
}

/// The hairpin arm carrying loop half `half` (inclusive nucleotide range), from the design's
/// base pairs with every kissing-loop pair removed (`partner[i]` is `i`'s partner).
///
/// `None` when the half sits in no hairpin (no pair encloses it), or when the arm would take
/// more than half the design, which is a tile and not an arm.
#[must_use]
pub fn hairpin_arm(
    partner: &[Option<usize>],
    pos: &Positions,
    half: (usize, usize),
) -> Option<Arm> {
    let n = partner.len();
    let (s, e) = half;
    if s == 0 || e + 1 >= n || s > e {
        return None;
    }
    // The closing pair: the first paired nucleotide 5' of the half, paired 3' of it.
    let p = (0..s).rev().find(|&i| partner[i].is_some())?;
    let q = partner[p]?;
    if q <= e {
        return None;
    }
    let mid = |a: usize, b: usize| scale(add(pos.row(a), pos.row(b)), 0.5);
    let mut k = 0usize;
    while p > k && q + k + 1 < n && partner[p - k - 1] == Some(q + k + 1) {
        let step = norm(sub(mid(p - k - 1, q + k + 1), mid(p - k, q + k)));
        if step > STACK_STEP_MAX_NM {
            break;
        }
        k += 1;
    }
    let (lo, hi) = (p - k, q + k);
    if hi - lo + 1 > n / 2 {
        return None;
    }
    let pivot = mid(lo, hi);
    let tip = mean(&(s..=e).map(|i| pos.row(i)).collect::<Vec<_>>());
    let axis = normalized(sub(tip, pivot), 1e-9)?;
    Some(Arm { idx: lo..=hi, pivot, axis })
}

/// A rotation of `phi` radians about unit `r`, by Rodrigues.
fn rotation(r: Vec3, phi: f64) -> Mat3 {
    let (sn, cs) = (phi.sin(), phi.cos());
    let k = 1.0 - cs;
    [
        [cs + r[0] * r[0] * k, r[0] * r[1] * k - r[2] * sn, r[0] * r[2] * k + r[1] * sn],
        [r[1] * r[0] * k + r[2] * sn, cs + r[1] * r[1] * k, r[1] * r[2] * k - r[0] * sn],
        [r[2] * r[0] * k - r[1] * sn, r[2] * r[1] * k + r[0] * sn, cs + r[2] * r[2] * k],
    ]
}

/// One arm's turn: `deg` degrees about its pivot, toward the part of `toward` perpendicular to
/// its axis.
#[derive(Debug, Clone, PartialEq)]
pub struct Turn {
    /// The arm.
    pub arm: Arm,
    /// The direction the arm turns toward (only the part perpendicular to its axis counts).
    pub toward: Vec3,
    /// How far it turns, degrees.
    pub deg: f64,
}

/// `pos` with every turn applied, each arm rigidly about its own pivot. `None` when a turn's
/// direction runs along its arm (no turn is defined).
#[must_use]
pub fn turned(pos: &Positions, turns: &[Turn]) -> Option<Positions> {
    let mut rows: Vec<Vec3> = pos.rows().collect();
    for t in turns {
        let a = &t.arm;
        let wp = normalized(sub(t.toward, scale(a.axis, dot(t.toward, a.axis))), 0.1)?;
        let rot = rotation(normalized(cross(a.axis, wp), 1e-9)?, t.deg.to_radians());
        for i in a.idx.clone() {
            rows[i] = add(a.pivot, mat_vec(&rot, sub(pos.row(i), a.pivot)));
        }
    }
    Some(Positions::from_rows(&rows))
}

/// `pos` with every arm turned 90 degrees toward `w`; see [`turned`].
#[must_use]
pub fn swung(pos: &Positions, arms: &[Arm], w: Vec3) -> Option<Positions> {
    let turns: Vec<Turn> =
        arms.iter().map(|a| Turn { arm: a.clone(), toward: w, deg: 90.0 }).collect();
    turned(pos, &turns)
}

/// Eight swing directions around the loop axis `u`, preferred first: out of the tile's
/// plane (along `normal`) on either side, then in the plane on either side, then the four
/// diagonals. Unit vectors perpendicular to `u`.
#[must_use]
pub fn candidate_directions(u: Vec3, normal: Vec3) -> Vec<(&'static str, Vec3)> {
    let off = normalized(sub(normal, scale(u, dot(normal, u))), 1e-6)
        .or_else(|| normalized(cross(u, [1.0, 0.0, 0.0]), 1e-6))
        .or_else(|| normalized(cross(u, [0.0, 1.0, 0.0]), 1e-6))
        .unwrap_or([0.0, 0.0, 1.0]);
    let side = normalized(cross(off, u), 1e-9).unwrap_or([0.0, 1.0, 0.0]);
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let at = |c: f64, s: f64| add(scale(off, c), scale(side, s));
    vec![
        ("out of plane", at(1.0, 0.0)),
        ("out of plane, other side", at(-1.0, 0.0)),
        ("in plane", at(0.0, 1.0)),
        ("in plane, other side", at(0.0, -1.0)),
        ("diagonal", at(h, h)),
        ("diagonal", at(h, -h)),
        ("diagonal", at(-h, h)),
        ("diagonal", at(-h, -h)),
    ]
}

/// Pairs of sites closer than [`SWING_CLASH_NM`] in `pos`, skipping pairs inside one copy
/// (`copy_nt` nucleotides each) that `same_copy_ok` accepts. A cell grid, so the count stays
/// linear in the number of sites.
#[must_use]
pub fn contacts(
    pos: &Positions,
    copy_nt: usize,
    same_copy_ok: impl Fn(usize, usize) -> bool,
) -> usize {
    use std::collections::HashMap;
    let c = SWING_CLASH_NM;
    let cell =
        |p: Vec3| ((p[0] / c).floor() as i64, (p[1] / c).floor() as i64, (p[2] / c).floor() as i64);
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    for i in 0..pos.len() {
        grid.entry(cell(pos.row(i))).or_default().push(i);
    }
    let mut n = 0usize;
    for i in 0..pos.len() {
        let (x, y, z) = cell(pos.row(i));
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(v) = grid.get(&(x + dx, y + dy, z + dz)) else { continue };
                    for &j in v {
                        if j <= i || norm(sub(pos.row(i), pos.row(j))) >= c {
                            continue;
                        }
                        if i / copy_nt == j / copy_nt && same_copy_ok(i % copy_nt, j % copy_nt) {
                            continue;
                        }
                        n += 1;
                    }
                }
            }
        }
    }
    n
}

#[cfg(test)]
#[path = "../tests/model_arm_swing.rs"]
mod tests;
