//! Reference geometry constants and measurement helpers.
//!
//! Reference geometry must be measured from an unstrained design, never from the
//! design being relaxed.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{norm, sub, Positions, Vec3};

/// Crossover bond length by linker gap, nucleotides -> nm.
///
/// Span is not monotone in gap; values must not be averaged or interpolated across gaps.
pub const CROSSOVER_SPAN_NM_BY_GAP: [(usize, f64); 5] =
    [(0, 1.147), (1, 0.990), (2, 1.801), (3, 1.773), (4, 1.773)];

/// Shortest crossover span, nm; used as the rest length (not a median). Prefer
/// [`crossover_span_nm`] for a specific gap.
pub const CROSSOVER_SPAN_NM: f64 = 1.147;

/// Deviation of the crossover bond from perpendicular to the local helix axis, deg.
/// A designed crossover sits ~35 deg off perpendicular, not at 90.
pub const CROSSOVER_SKEW_DEG: f64 = 35.0;

/// Rise per base-pair step along a coaxial chain, nm.
/// Midpoint-to-midpoint spacing, larger than the 0.281 nm axial rise; see `model::stacking::stack_rise`.
pub const COAXIAL_STEP_RISE_NM: f64 = 0.427;

/// Turn per base-pair step along a coaxial chain, degrees.
pub const COAXIAL_STEP_TURN_DEG: f64 = 31.5;

/// Crossover span for a given linker gap, nm; `None` for a gap not in the table.
/// Extrapolating across gap classes is invalid, so an unmeasured gap has no default.
#[must_use]
pub fn crossover_span_nm(gap: usize) -> Option<f64> {
    CROSSOVER_SPAN_NM_BY_GAP.iter().find(|&&(g, _)| g == gap).map(|&(_, v)| v)
}

/// Helix axis from base-pair midpoints, smoothed over one helical turn.
///
/// Returns `(axis, centre)`; requires at least one full turn, or the fit measures the spiral rather than the axis.
#[must_use]
pub fn smoothed_axis(mids: &[Vec3], turn_bp: usize) -> Option<(Vec3, Vec3)> {
    if mids.len() < 3 {
        return None;
    }
    let w = turn_bp.min(mids.len());
    if w == 0 || mids.len() < w {
        return None;
    }
    // Valid-mode convolution: len - w + 1 outputs.
    let n_out = mids.len() - w + 1;
    if n_out < 2 {
        return None;
    }
    let smooth = |k: usize| -> Vec3 {
        let mut s = [0.0; 3];
        for j in 0..w {
            let p = mids[k + j];
            s[0] += p[0];
            s[1] += p[1];
            s[2] += p[2];
        }
        crate::linalg::scale(s, 1.0 / w as f64)
    };
    let smoothed: Vec<Vec3> = (0..n_out).map(smooth).collect();
    let v = sub(smoothed[n_out - 1], smoothed[0]);
    let n = norm(v);
    if n < 1e-9 {
        return None;
    }
    Some((crate::linalg::scale(v, 1.0 / n), crate::linalg::mean(&smoothed)))
}

/// Coaxial step rise and turn measured along one chain of base pairs.
///
/// Rise is midpoint spacing (~0.427 nm, not the 0.281 nm axial rise); callers must first filter to closed loops (rung gap within `2 * KL_TARGET_NM`).
#[must_use]
pub fn coaxial_steps(pos: &Positions, pairs: &[(usize, usize)]) -> (Vec<f64>, Vec<f64>) {
    if pairs.len() < 3 {
        return (Vec::new(), Vec::new());
    }
    let mids: Vec<Vec3> = pairs
        .iter()
        .map(|&(a, b)| crate::linalg::scale(crate::linalg::add(pos.row(a), pos.row(b)), 0.5))
        .collect();
    let rises = mids.windows(2).map(|w| norm(sub(w[1], w[0]))).collect();
    let turns = (0..pairs.len() - 1)
        .map(|i| {
            let a = sub(pos.row(pairs[i].0), pos.row(pairs[i].1));
            let b = sub(pos.row(pairs[i + 1].0), pos.row(pairs[i + 1].1));
            let a = crate::linalg::scale(a, 1.0 / norm(a));
            let b = crate::linalg::scale(b, 1.0 / norm(b));
            crate::geom::dot(a, b).clamp(-1.0, 1.0).acos().to_degrees()
        })
        .collect();
    (rises, turns)
}

/// Mean, standard deviation and count of a sample.
///
/// `sd` is the population standard deviation (`ddof = 0`), not the sample one.
#[must_use]
pub fn stat(v: &[f64]) -> Option<(f64, f64, usize)> {
    if v.is_empty() {
        return None;
    }
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let var = v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n;
    Some((mean, var.sqrt(), v.len()))
}

#[cfg(test)]
#[path = "../tests/model_reference.rs"]
mod tests;
