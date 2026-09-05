//! Dense Levenberg-Marquardt solver: minimizes a sum of squared residuals via
//! `(JᵀJ + lambda diag(JᵀJ)) dx = -Jᵀ r`, scaling `lambda` by 10 on accept or reject.
//!
//! Jacobian is forward-difference; `ftol` and `xtol` (cost/step tolerances) default to 1e-14.
//!
//! Long-form notes: docs/numerics.md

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
    /// The iteration budget ran out; SciPy reports this as `status = 0`, not a converged fit.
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
        Self { ftol: 1e-14, xtol: 1e-14, gtol: 1e-8, max_iter: 200, diff_step: f64::EPSILON.sqrt() }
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
/// # Errors: [`Error::Inconsistent`] on a too-short, resized, or non-finite residual.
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
        return Err(Error::Inconsistent("the residual is not finite at the starting point".into()));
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
                // Damping by the diagonal (Marquardt scaling) keeps the trust region elliptical in each parameter's own units, unlike a plain `+ lambda*I`.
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

    Ok(LmResult { x, residual: r, cost: c, n_iter, n_fev, status })
}

/// Solve `A x = b` for a symmetric positive-definite `A` by Cholesky.
///
/// Returns `None` on a non-positive pivot; caller must raise damping, not treat it as an error.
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
#[path = "../tests/analysis_lm.rs"]
mod tests;
