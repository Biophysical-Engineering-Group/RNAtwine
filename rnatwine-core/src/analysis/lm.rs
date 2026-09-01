//! Dense Levenberg-Marquardt solver: solves `(JᵀJ + lambda diag(JᵀJ)) dx = -Jᵀ r`,
//! accepting the step when the sum of squares falls and scaling `lambda` by 10 either way.
//! Jacobian is forward-difference with per-parameter step `eps * max(|x_k|, 1)`.
//!
//! `ftol` bounds the relative reduction in cost; `xtol` bounds the relative step norm.
//! Both default to 1e-14.

use crate::error::{Error, Result};

/// How a [`least_squares`] run ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LmStatus {
    /// The relative reduction in the cost fell below `ftol`. SciPy `status = 2`.
    Ftol,
    /// The relative step norm fell below `xtol`. SciPy `status = 3`.
    Xtol,
    /// The gradient `Jᵀ r` fell below `gtol`. SciPy `status = 1`.
    Gtol,
    /// The iteration budget ran out. SciPy `status = 0` — **not** a converged
    /// fit, and reported distinctly for the same reason
    /// [`crate::model::Termination`] separates `iteration_cap` from `converged`.
    MaxIter,
}

/// Stopping criteria. Defaults are `calibrate`'s: `xtol = ftol = 1e-14`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LmOptions {
    /// Relative reduction in the cost below which to stop.
    pub ftol: f64,
    /// Relative step norm below which to stop.
    pub xtol: f64,
    /// Gradient infinity norm below which to stop. SciPy's default is 1e-8.
    pub gtol: f64,
    /// Iteration cap.
    pub max_iter: usize,
    /// Forward-difference step scale. SciPy's `2-point` default is
    /// `sqrt(eps) ~ 1.49e-8`.
    pub diff_step: f64,
}

impl Default for LmOptions {
    fn default() -> Self {
        Self {
            ftol: 1e-14,
            xtol: 1e-14,
            gtol: 1e-8,
            max_iter: 200,
            diff_step: f64::EPSILON.sqrt(),
        }
    }
}

/// A converged (or capped) least-squares fit.
#[derive(Debug, Clone, PartialEq)]
pub struct LmResult<const N: usize> {
    /// The parameters.
    pub x: [f64; N],
    /// The residual vector at `x`.
    pub residual: Vec<f64>,
    /// `0.5 * sum(residual^2)`, SciPy's `cost`.
    pub cost: f64,
    /// Iterations taken.
    pub n_iter: usize,
    /// Residual evaluations.
    pub n_fev: usize,
    /// Why it stopped.
    pub status: LmStatus,
}

impl<const N: usize> LmResult<N> {
    /// `sqrt(mean(residual^2))` — SciPy's `sqrt(np.mean(sol.fun ** 2))`, which is
    /// what `calibrate` returns as its pooled RMSD.
    #[must_use]
    pub fn rms(&self) -> f64 {
        if self.residual.is_empty() {
            return 0.0;
        }
        (self.residual.iter().map(|r| r * r).sum::<f64>() / self.residual.len() as f64).sqrt()
    }
}

/// Minimise `sum(f(x)^2)` over `N` parameters by Levenberg-Marquardt.
///
/// `f` returns the residual vector, which must have the same length at every `x`.
///
/// # Errors
///
/// [`Error::Inconsistent`] when `f` returns a residual shorter than `N` (the
/// normal equations are then rank-deficient by construction), a residual whose
/// length changes between calls, or a non-finite residual at the starting point.
/// Propagates any error `f` itself returns.
pub fn least_squares<const N: usize, F>(
    mut f: F,
    x0: [f64; N],
    opts: LmOptions,
) -> Result<LmResult<N>>
where
    F: FnMut(&[f64; N]) -> Result<Vec<f64>>,
{
    let mut x = x0;
    let mut r = f(&x)?;
    let m = r.len();
    let mut n_fev = 1;
    if m < N {
        return Err(Error::Inconsistent(format!(
            "least_squares needs at least {N} residual entries, got {m}"
        )));
    }
    if r.iter().any(|v| !v.is_finite()) {
        return Err(Error::Inconsistent(
            "the residual is not finite at the starting point".into(),
        ));
    }
    let cost = |r: &[f64]| -> f64 { 0.5 * r.iter().map(|v| v * v).sum::<f64>() };
    let mut c = cost(&r);
    let mut lambda = 1e-3;
    let mut status = LmStatus::MaxIter;
    let mut n_iter = 0;

    for it in 1..=opts.max_iter {
        n_iter = it;
        // Forward-difference Jacobian, column by column. Column-major (`j[k]` is
        // the k-th parameter's column) because every use below is a column dot.
        let mut j: Vec<Vec<f64>> = Vec::with_capacity(N);
        for k in 0..N {
            let h = opts.diff_step * x[k].abs().max(1.0);
            let mut xp = x;
            xp[k] += h;
            // The ACTUAL step taken, not the requested one: `x[k] + h` rounds, and
            // dividing by the requested `h` biases the derivative.
            let hh = xp[k] - x[k];
            let rp = f(&xp)?;
            n_fev += 1;
            if rp.len() != m {
                return Err(Error::Inconsistent(format!(
                    "the residual length changed from {m} to {} between evaluations",
                    rp.len()
                )));
            }
            j.push((0..m).map(|i| (rp[i] - r[i]) / hh).collect());
        }

        // Normal equations: A = JᵀJ, g = Jᵀ r.
        let mut a = [[0.0f64; N]; N];
        let mut g = [0.0f64; N];
        for p in 0..N {
            for q in p..N {
                let v: f64 = (0..m).map(|i| j[p][i] * j[q][i]).sum();
                a[p][q] = v;
                a[q][p] = v;
            }
            g[p] = (0..m).map(|i| j[p][i] * r[i]).sum();
        }
        if g.iter().all(|v| v.abs() <= opts.gtol) {
            status = LmStatus::Gtol;
            break;
        }

        // Inner loop: raise lambda until the step improves the cost.
        let mut accepted = false;
        for _ in 0..30 {
            let mut damped = a;
            for p in 0..N {
                // Marquardt scaling: damp by the diagonal, so the trust region is
                // elliptical in the parameters' own units. A plain `+ lambda*I`
                // would size the step for the largest parameter and stall on the smallest.
                damped[p][p] += lambda * a[p][p].max(1e-30);
            }
            let Some(dx) = solve_spd(&damped, &g.map(|v| -v)) else {
                lambda *= 10.0;
                continue;
            };
            let mut xn = x;
            for p in 0..N {
                xn[p] += dx[p];
            }
            let rn = f(&xn)?;
            n_fev += 1;
            let cn = cost(&rn);
            if cn.is_finite() && cn < c {
                let dx_norm = dx.iter().map(|v| v * v).sum::<f64>().sqrt();
                let x_norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
                let dc = c - cn;
                let rel_dc = if c > 0.0 { dc / c } else { 0.0 };
                x = xn;
                r = rn;
                c = cn;
                lambda = (lambda * 0.1).max(1e-12);
                accepted = true;
                // Two tests, in order: `ftol` on the relative cost reduction, then
                // `xtol` on the relative step.
                if rel_dc < opts.ftol {
                    status = LmStatus::Ftol;
                } else if dx_norm < opts.xtol * (x_norm + opts.xtol) {
                    status = LmStatus::Xtol;
                }
                break;
            }
            lambda *= 10.0;
            if lambda > 1e12 {
                break;
            }
        }
        if !accepted {
            // No downhill step exists at any damping: this IS a local minimum to
            // the precision of the finite-difference Jacobian.
            status = LmStatus::Xtol;
            break;
        }
        if status != LmStatus::MaxIter {
            break;
        }
    }

    Ok(LmResult {
        x,
        residual: r,
        cost: c,
        n_iter,
        n_fev,
        status,
    })
}

/// Solve `A x = b` for a symmetric positive-definite `A` by Cholesky.
///
/// Returns `None` on a non-positive pivot; caller must raise damping rather than treat
/// this as an error, since `JᵀJ` is only positive semi-definite.
fn solve_spd<const N: usize>(a: &[[f64; N]; N], b: &[f64; N]) -> Option<[f64; N]> {
    let mut l = [[0.0f64; N]; N];
    for i in 0..N {
        for k in 0..=i {
            let mut s = a[i][k];
            for m in 0..k {
                s -= l[i][m] * l[k][m];
            }
            if i == k {
                if s <= 0.0 || !s.is_finite() {
                    return None;
                }
                l[i][k] = s.sqrt();
            } else {
                l[i][k] = s / l[k][k];
            }
        }
    }
    // Forward then back substitution.
    let mut y = [0.0f64; N];
    for i in 0..N {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i][k] * y[k];
        }
        y[i] = s / l[i][i];
    }
    let mut x = [0.0f64; N];
    for i in (0..N).rev() {
        let mut s = y[i];
        for k in (i + 1)..N {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_linear_least_squares_problem_is_solved_exactly() {
        // Fit y = a x + b to points on an exact line: the answer is (2, -1) and
        // the residual is zero, so this tests the normal equations rather than the
        // descent.
        let xs = [0.0, 1.0, 2.0, 3.0, 4.0];
        let ys = xs.map(|x| 2.0 * x - 1.0);
        let r = least_squares(
            |p: &[f64; 2]| {
                Ok(xs
                    .iter()
                    .zip(ys.iter())
                    .map(|(x, y)| p[0] * x + p[1] - y)
                    .collect())
            },
            [0.0, 0.0],
            LmOptions::default(),
        )
        .unwrap();
        assert!((r.x[0] - 2.0).abs() < 1e-9, "{:?}", r.x);
        assert!((r.x[1] + 1.0).abs() < 1e-9, "{:?}", r.x);
        assert!(r.rms() < 1e-9, "rms {}", r.rms());
    }

    #[test]
    fn rosenbrock_converges_from_the_standard_hard_start() {
        // The residual form of Rosenbrock: r = [10(y - x^2), 1 - x], minimum at
        // (1, 1) with cost 0.
        let r = least_squares(
            |p: &[f64; 2]| Ok(vec![10.0 * (p[1] - p[0] * p[0]), 1.0 - p[0]]),
            [-1.2, 1.0],
            LmOptions {
                max_iter: 500,
                ..LmOptions::default()
            },
        )
        .unwrap();
        assert!(
            (r.x[0] - 1.0).abs() < 1e-6,
            "x {:?} after {} iter",
            r.x,
            r.n_iter
        );
        assert!((r.x[1] - 1.0).abs() < 1e-6, "x {:?}", r.x);
        assert_ne!(r.status, LmStatus::MaxIter);
    }

    #[test]
    fn the_marquardt_scaling_survives_badly_scaled_parameters() {
        // Two parameters three orders apart. A plain `+ lambda*I` damping takes
        // steps sized for the large parameter and stalls on the small one.
        let target = [1234.5, 0.0031];
        let r = least_squares(
            |p: &[f64; 2]| {
                Ok((0..20)
                    .map(|k| {
                        let t = k as f64 * 0.1;
                        (p[0] * t + p[1] * t * t) - (target[0] * t + target[1] * t * t)
                    })
                    .collect())
            },
            [1000.0, 1.0],
            LmOptions {
                max_iter: 500,
                ..LmOptions::default()
            },
        )
        .unwrap();
        assert!((r.x[0] - target[0]).abs() / target[0] < 1e-8, "{:?}", r.x);
        assert!((r.x[1] - target[1]).abs() < 1e-6, "{:?}", r.x);
    }

    #[test]
    fn a_residual_shorter_than_the_parameter_vector_is_an_error() {
        let e = least_squares(
            |_p: &[f64; 5]| Ok(vec![1.0, 2.0]),
            [0.0; 5],
            LmOptions::default(),
        )
        .unwrap_err();
        assert!(format!("{e}").contains('5'), "{e}");
    }

    #[test]
    fn a_non_finite_start_is_an_error_not_a_silent_nan_walk() {
        let e = least_squares(
            |_p: &[f64; 2]| Ok(vec![f64::NAN, 1.0, 2.0]),
            [0.0, 0.0],
            LmOptions::default(),
        )
        .unwrap_err();
        assert!(format!("{e}").contains("finite"), "{e}");
    }

    #[test]
    fn the_iteration_cap_is_reported_distinctly_from_convergence() {
        // Rosenbrock with one iteration allowed: not converged, and it must say so
        // rather than returning the best-so-far under a converged label.
        let r = least_squares(
            |p: &[f64; 2]| Ok(vec![10.0 * (p[1] - p[0] * p[0]), 1.0 - p[0]]),
            [-1.2, 1.0],
            LmOptions {
                max_iter: 1,
                ..LmOptions::default()
            },
        )
        .unwrap();
        assert_eq!(r.status, LmStatus::MaxIter);
        assert_eq!(r.n_iter, 1);
    }

    #[test]
    fn solve_spd_rejects_a_singular_matrix_rather_than_returning_garbage() {
        // A rank-1 matrix: the caller raises lambda on `None`. Returning an
        // arbitrary "solution" here would send LM off in a random direction.
        let a = [[1.0, 1.0], [1.0, 1.0]];
        assert!(solve_spd(&a, &[1.0, 1.0]).is_none());
        let ok = [[2.0, 0.5], [0.5, 3.0]];
        let x = solve_spd(&ok, &[1.0, 2.0]).unwrap();
        // Check by substitution.
        for i in 0..2 {
            let lhs = ok[i][0] * x[0] + ok[i][1] * x[1];
            assert!((lhs - [1.0, 2.0][i]).abs() < 1e-12);
        }
    }
}
