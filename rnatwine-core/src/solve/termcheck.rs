//! Finite-difference gradient checking for individual physics terms.
//!
//! Created by the **Structural terms** track. `solve/gradcheck.rs` is the Elastic
//! core track's file and checks the FULL model; a track must not edit another
//! track's file, and the two jobs differ anyway — a per-term check probes only the
//! coordinates that term touches, which is what makes the residual attributable.
//!
//! Python has one of these per term module (`solve/twist.py::check_gradient`,
//! `solve/propeller.py::check_gradient`, ...), each with the same body. One
//! generic function replaces all of them.
//!
//! # Step size
//!
//! `h = 1e-6`, following the Python modules. Their comment is worth restating
//! because the obvious instinct is wrong: this project's full objective has
//! eleven digits of cancellation, and an `h = 1e-8` check *there* reported 12%
//! error on a **correct** gradient. A per-term check is better conditioned, so
//! `1e-6` is appropriate — but if one of these ever reports a large error, sweep
//! `h` before concluding the gradient is wrong.

use crate::geom::Positions;

/// Worst relative error between an analytic gradient and a central difference.
///
/// `energy_gradient` must return `(energy, gradient)` with the gradient flat in
/// `(N, 3)` row-major order — the same layout as [`Positions`].
///
/// `touched` restricts the probe to the nucleotides the term acts on. Pass `None`
/// to probe every nucleotide. Probing untouched coordinates is not merely wasted
/// work: their analytic gradient and their finite difference are both zero, and
/// `max(|fd|, |analytic|, floor)` in the denominator then reports a *perfect*
/// ratio, diluting the maximum and hiding a real error elsewhere.
///
/// The relative error uses Python's denominator, `max(|fd|, |analytic|, 1e-9)`, so
/// the numbers are comparable with the Python `check_gradient` output.
pub fn central_difference_max_rel<F>(
    pos: &Positions,
    energy_gradient: F,
    h: f64,
    touched: Option<&[usize]>,
) -> f64
where
    F: Fn(&Positions) -> (f64, Vec<f64>),
{
    let (_e, g) = energy_gradient(pos);
    let all: Vec<usize> = (0..pos.len()).collect();
    let probe = touched.unwrap_or(&all);
    let mut worst = 0.0_f64;
    let mut p = pos.clone();
    for &i in probe {
        for c in 0..3 {
            let idx = i * 3 + c;
            let orig = p.as_mut_slice()[idx];
            p.as_mut_slice()[idx] = orig + h;
            let ep = energy_gradient(&p).0;
            p.as_mut_slice()[idx] = orig - h;
            let em = energy_gradient(&p).0;
            p.as_mut_slice()[idx] = orig;
            let fd = (ep - em) / (2.0 * h);
            let an = g[idx];
            let den = fd.abs().max(an.abs()).max(1e-9);
            worst = worst.max((fd - an).abs() / den);
        }
    }
    worst
}

/// Worst **absolute** error between an analytic gradient and a central difference.
///
/// The relative form in [`central_difference_max_rel`] is the right default, but it
/// is misleading exactly where a term is deliberately approximate: a component
/// whose analytic value is 0 and whose finite difference is 1e-3 scores a relative
/// error of 1.0 regardless of whether 1e-3 matters. `CurlTerm` and `PropellerTerm`
/// are both in that position, so their parity is asserted on the absolute residual
/// scaled by the gradient's infinity norm — the same quantity
/// `porting/dump_reference.py::gradient_probe` records as `max_scaled_err`.
///
/// Returns `(max_abs, max_scaled)` where `max_scaled` divides by
/// `max(grad_inf, 1.0)`.
pub fn central_difference_max_abs<F>(
    pos: &Positions,
    energy_gradient: F,
    h: f64,
    touched: Option<&[usize]>,
) -> (f64, f64)
where
    F: Fn(&Positions) -> (f64, Vec<f64>),
{
    let (_e, g) = energy_gradient(pos);
    let ginf = g.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
    let all: Vec<usize> = (0..pos.len()).collect();
    let probe = touched.unwrap_or(&all);
    let mut worst = 0.0_f64;
    let mut p = pos.clone();
    for &i in probe {
        for c in 0..3 {
            let idx = i * 3 + c;
            let orig = p.as_mut_slice()[idx];
            p.as_mut_slice()[idx] = orig + h;
            let ep = energy_gradient(&p).0;
            p.as_mut_slice()[idx] = orig - h;
            let em = energy_gradient(&p).0;
            p.as_mut_slice()[idx] = orig;
            worst = worst.max(((ep - em) / (2.0 * h) - g[idx]).abs());
        }
    }
    (worst, worst / ginf.max(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A quadratic whose gradient is exact, so the checker itself is verified
    /// before any term relies on it: `E = sum_i |x_i|^2`, `dE/dx = 2x`.
    fn quadratic(p: &Positions) -> (f64, Vec<f64>) {
        let e = p.as_slice().iter().map(|x| x * x).sum();
        (e, p.as_slice().iter().map(|x| 2.0 * x).collect())
    }

    /// The same energy with a deliberately wrong gradient (factor 2.5, not 2).
    fn quadratic_wrong(p: &Positions) -> (f64, Vec<f64>) {
        let (e, _) = quadratic(p);
        (e, p.as_slice().iter().map(|x| 2.5 * x).collect())
    }

    fn scatter() -> Positions {
        Positions::from_rows(&[[0.3, -0.7, 1.1], [2.0, 0.4, -1.3], [-0.9, 1.8, 0.2]])
    }

    #[test]
    fn a_correct_gradient_passes_and_a_wrong_one_fails() {
        let p = scatter();
        assert!(central_difference_max_rel(&p, quadratic, 1e-6, None) < 1e-9);
        let bad = central_difference_max_rel(&p, quadratic_wrong, 1e-6, None);
        assert!(
            bad > 0.15,
            "a 25% gradient error must be visible, got {bad:e}"
        );
    }

    #[test]
    fn restricting_the_probe_does_not_change_a_uniform_result() {
        let p = scatter();
        let all = central_difference_max_rel(&p, quadratic_wrong, 1e-6, None);
        let some = central_difference_max_rel(&p, quadratic_wrong, 1e-6, Some(&[1]));
        assert!((all - some).abs() < 1e-9, "{all} vs {some}");
    }

    #[test]
    fn the_absolute_form_reports_a_scaled_residual() {
        let p = scatter();
        let (abs, scaled) = central_difference_max_abs(&p, quadratic_wrong, 1e-6, None);
        // Worst component: 0.5 * |2 * x| error at the largest |x| = 2.0.
        assert!((abs - 1.0).abs() < 1e-6, "abs {abs}");
        // grad_inf for the wrong gradient is 2.5 * 2.0 = 5.0.
        assert!((scaled - abs / 5.0).abs() < 1e-9, "scaled {scaled}");
        let (ok_abs, _) = central_difference_max_abs(&p, quadratic, 1e-6, None);
        assert!(ok_abs < 1e-8);
    }
}
