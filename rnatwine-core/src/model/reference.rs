//! Reference geometry constants and measurement helpers.
//!
//! Reference geometry must be measured from an unstrained design, never from the
//! design being relaxed.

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
    CROSSOVER_SPAN_NM_BY_GAP
        .iter()
        .find(|&&(g, _)| g == gap)
        .map(|&(_, v)| v)
}

/// Helix axis from base-pair midpoints, smoothed over one helical turn.
///
/// Returns `(axis, centre)`. Requires at least one full turn of midpoints, since a
/// fit over less measures the spiral rather than the axis.
///
/// Distinct from other axis routines in the crate (`solve::junction::stack_axis`,
/// `solve::propeller::stack_axis`, `solve::curl::exact_axis`, `solve::curl::smoothed_axis`);
/// each is calibrated independently and must not be unified.
#[must_use]
pub fn smoothed_axis(mids: &[Vec3], turn_bp: usize) -> Option<(Vec3, Vec3)> {
    if mids.len() < 3 {
        return None;
    }
    let w = turn_bp.min(mids.len());
    if w == 0 || mids.len() < w {
        return None;
    }
    // numpy `convolve(..., mode="valid")`: len - w + 1 outputs.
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
    Some((
        crate::linalg::scale(v, 1.0 / n),
        crate::linalg::mean(&smoothed),
    ))
}

/// Coaxial step rise and turn measured along one chain of base pairs.
///
/// Returns `(rises_nm, turns_deg)`. Rise is midpoint-to-midpoint spacing (~0.427 nm,
/// not the 0.281 nm axial rise); turn is the angle between consecutive rung vectors.
///
/// Callers must filter to closed loops (worst rung gap within `2 * KL_TARGET_NM`) first.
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
mod tests {
    use super::*;

    #[test]
    fn the_span_table_is_per_gap_and_refuses_to_extrapolate() {
        assert_eq!(crossover_span_nm(0), Some(1.147));
        assert_eq!(crossover_span_nm(1), Some(0.990));
        assert_eq!(crossover_span_nm(4), Some(1.773));
        // No default for an unmeasured gap: interpolating across gap classes is
        // wrong (0 -> 1 drops, 1 -> 2 nearly doubles).
        assert_eq!(crossover_span_nm(5), None);
        // The single-figure constant is the gap-0 value.
        assert_eq!(CROSSOVER_SPAN_NM, crossover_span_nm(0).unwrap());
        // Non-monotone in gap, which is why no formula replaces the table.
        let v: Vec<f64> = (0..5).map(|g| crossover_span_nm(g).unwrap()).collect();
        assert!(v[1] < v[0] && v[2] > v[1], "{v:?}");
    }

    #[test]
    fn the_shortest_crossover_is_the_rest_length_not_the_median() {
        // The shortest span is the rest length, not the median.
        let mut v: Vec<f64> = CROSSOVER_SPAN_NM_BY_GAP.iter().map(|&(_, x)| x).collect();
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let shortest = v[0];
        let median = v[v.len() / 2];
        assert!((shortest - 0.990).abs() < 1e-12, "shortest {shortest}");
        // Pin both summary statistics so the doc comments cannot drift from the table.
        assert!((median - 1.773).abs() < 1e-12, "median {median}");
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        assert!((mean - 1.4968).abs() < 1e-12, "mean {mean}");
        // The median is a real table entry; the mean is not.
        assert!(v.iter().any(|&x| (x - median).abs() < 1e-12));
        assert!(!v.iter().any(|&x| (x - mean).abs() < 1e-9));
        assert!(median > shortest, "median {median} exceeds the shortest");
        // The rest-length constant is the shortest span, not the table median.
        assert_eq!(CROSSOVER_SPAN_NM, 1.147);
    }

    #[test]
    fn the_smoothed_axis_needs_a_full_turn_to_beat_the_spiral() {
        // A spiralling midpoint track whose true axis is +z.
        let mids: Vec<Vec3> = (0..24)
            .map(|k| {
                let om = 31.5_f64.to_radians() * k as f64;
                [0.6 * om.cos(), 0.6 * om.sin(), 0.427 * k as f64]
            })
            .collect();
        let (ax11, c11) = smoothed_axis(&mids, 11).expect("24 midpoints");
        let tilt11 = ax11[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        // A 3-bp window leaves most of the spiral in.
        let (ax3, _) = smoothed_axis(&mids, 3).expect("24 midpoints");
        let tilt3 = ax3[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        assert!(
            tilt11 < tilt3,
            "one-turn smoothing ({tilt11:.3} deg) must beat a 3-bp window \
             ({tilt3:.3} deg)"
        );
        assert!(
            tilt11 < 0.5,
            "one-turn tilt {tilt11:.3} deg should be small"
        );
        // The centre sits on the axis, mid-track.
        assert!(c11[2] > 0.0 && c11[2] < 0.427 * 23.0);
        // Too few midpoints: None, not a wrong answer.
        assert!(smoothed_axis(&mids[..2], 11).is_none());
        assert!(smoothed_axis(&[], 11).is_none());
    }

    #[test]
    fn a_degenerate_track_yields_no_axis_rather_than_a_nan() {
        let mids = vec![[1.0, 2.0, 3.0]; 12];
        assert!(smoothed_axis(&mids, 11).is_none(), "zero chord");
    }

    #[test]
    fn coaxial_steps_read_midpoint_spacing_not_axial_rise() {
        // Rise must read back as midpoint spacing (~0.427), not axial rise (0.281);
        // conflating the two is a 50% error.
        let mut rows: Vec<Vec3> = Vec::new();
        let mut pairs = Vec::new();
        for k in 0..8 {
            let om = COAXIAL_STEP_TURN_DEG.to_radians() * k as f64;
            let z = COAXIAL_STEP_RISE_NM * k as f64;
            let i = rows.len();
            // Rung along the rotating radial direction, midpoint on the axis.
            rows.push([-0.5 * om.cos(), -0.5 * om.sin(), z]);
            rows.push([0.5 * om.cos(), 0.5 * om.sin(), z]);
            pairs.push((i, i + 1));
        }
        let pos = Positions::from_rows(&rows);
        let (rises, turns) = coaxial_steps(&pos, &pairs);
        assert_eq!(rises.len(), 7);
        assert_eq!(turns.len(), 7);
        for r in &rises {
            assert!(
                (r - COAXIAL_STEP_RISE_NM).abs() < 1e-12,
                "rise {r} vs {COAXIAL_STEP_RISE_NM}"
            );
        }
        for t in &turns {
            assert!(
                (t - COAXIAL_STEP_TURN_DEG).abs() < 1e-9,
                "turn {t} vs {COAXIAL_STEP_TURN_DEG}"
            );
        }
        assert!(
            coaxial_steps(&pos, &pairs[..2]).0.is_empty(),
            "needs 3 pairs"
        );
    }

    #[test]
    fn stat_uses_the_population_standard_deviation() {
        // Population sd (ddof = 0): sample sd of [1, 2, 3] is 1.0, population is
        // sqrt(2/3) = 0.8165.
        let (mean, sd, n) = stat(&[1.0, 2.0, 3.0]).expect("non-empty");
        assert!((mean - 2.0).abs() < 1e-15);
        assert!((sd - (2.0_f64 / 3.0).sqrt()).abs() < 1e-15, "sd {sd}");
        assert_eq!(n, 3);
        assert!(stat(&[]).is_none());
    }
}
