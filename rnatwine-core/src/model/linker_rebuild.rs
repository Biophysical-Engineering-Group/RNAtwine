//! Respace an unpaired run the design tool drew with two nucleotides on top of each other.
//!
//! A covalent step drawn at (near) zero length has a zero rest, every bend through it has
//! a zero-length arm, and the energy is discontinuous there. The run is respaced at equal
//! arc length along the path the design drew between its two paired anchors, before any
//! rest is read; anchors and every paired nucleotide stay where they were.
//!
//! Long-form notes: docs/physics.md

use crate::geom::{self, Vec3};
use crate::io::elastic_build::Configuration;
use crate::model::strands::Strands;

/// A covalent step drawn shorter than this, nm, is degenerate: its two nucleotides sit on
/// top of each other, every bend through the step has a zero-length arm, and the energy
/// is discontinuous there. A layout can draw such a step at exactly 0.
pub const DEGENERATE_STEP_NM: f64 = 0.05;

/// Respace every unpaired run that holds a degenerate covalent step, in place.
///
/// The run's nucleotides are redistributed at equal arc length along the polyline the
/// design drew between its two paired anchors, so the drawn path is kept and only the
/// spacing changes; anchors and paired nucleotides do not move. A degenerate step with no
/// unpaired nucleotide on it, or on a run open at a strand end, is left and reported.
/// Idempotent. Returns one report line per degenerate step.
pub fn respace_degenerate_runs(
    conf: &mut Configuration,
    pairs: &[(usize, usize)],
    strands: &Strands,
    oxu_to_nm: f64,
) -> Vec<String> {
    let n = conf.com.len();
    let mut paired = vec![false; n];
    for &(a, b) in pairs {
        if a < n && b < n {
            paired[a] = true;
            paired[b] = true;
        }
    }
    let mut notes = Vec::new();
    let mut done: Vec<(usize, usize)> = Vec::new();
    for k in 0..n.saturating_sub(1) {
        if !strands.is_covalent_step(k) || conf.com.dist(k, k + 1) * oxu_to_nm >= DEGENERATE_STEP_NM
        {
            continue;
        }
        let seed = if !paired[k] {
            k
        } else if !paired[k + 1] {
            k + 1
        } else {
            notes.push(format!("left step {k}-{}: both nucleotides are paired", k + 1));
            continue;
        };
        let mut a = seed;
        while a > 0 && !paired[a - 1] && strands.is_covalent_step(a - 1) {
            a -= 1;
        }
        let mut b = seed;
        while b + 1 < n && !paired[b + 1] && strands.is_covalent_step(b) {
            b += 1;
        }
        if done.contains(&(a, b)) {
            continue;
        }
        if a == 0 || b + 1 >= n || !strands.is_covalent_step(a - 1) || !strands.is_covalent_step(b)
        {
            notes
                .push(format!("left step {k}-{}: its unpaired run is open at a strand end", k + 1));
            continue;
        }
        let (lo, hi) = (a - 1, b + 1);
        let path: Vec<Vec3> = (lo..=hi).map(|i| conf.com.row(i)).collect();
        let mut cum = vec![0.0];
        for w in path.windows(2) {
            cum.push(cum.last().copied().unwrap_or(0.0) + geom::dist(w[0], w[1]));
        }
        let total = *cum.last().unwrap_or(&0.0);
        let m = b - a + 1;
        for j in 1..=m {
            let target = total * j as f64 / (m + 1) as f64;
            let seg = cum.windows(2).position(|c| target <= c[1]).unwrap_or(cum.len() - 2);
            let span = cum[seg + 1] - cum[seg];
            let t = if span > 0.0 { (target - cum[seg]) / span } else { 0.0 };
            conf.com.set_row(a + j - 1, lerp(path[seg], path[seg + 1], t));
        }
        done.push((a, b));
        notes.push(format!(
            "respaced {a}-{b} ({m} nt): drawn step {k}-{} was {:.4} nm; now {:.3} nm per step along the drawn path",
            k + 1,
            geom::dist(path[k - lo], path[k + 1 - lo]) * oxu_to_nm,
            total * oxu_to_nm / (m + 1) as f64
        ));
    }
    notes
}

fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn scale(a: Vec3, s: f64) -> Vec3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn lerp(a: Vec3, b: Vec3, t: f64) -> Vec3 {
    add(scale(a, 1.0 - t), scale(b, t))
}

#[cfg(test)]
#[path = "../tests/model_linker_rebuild.rs"]
mod tests;
