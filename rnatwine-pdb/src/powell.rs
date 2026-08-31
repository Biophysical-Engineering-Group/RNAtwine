//! A faithful port of SciPy's `minimize(method="Powell")`, unbounded.
//!
//! Python: `refit_kl_bodies` calls
//! `minimize(cost, np.zeros(6), method="Powell", options={"maxiter": 4000,
//! "xtol": 1e-3, "ftol": 1e-4})`.
//!
//! # Why a faithful port, and not "an equivalent derivative-free minimiser"
//!
//! The refit's objective is `sum(bond error^2) + w * sum(site error^2)` over six
//! rigid-body parameters, and it is **not** convex: the flanking-bond terms are
//! distances to atoms that the same transform moves, so the surface has long
//! shallow valleys and the minimiser's answer depends on the descent path. The
//! exporter's headline metric is then a **count** — how many O3'-P bonds land
//! inside `backbone_defects`' 0.15 A window — so two optimisers that reach
//! near-equal objective values can still disagree on that integer. A different
//! algorithm would therefore have to be argued equivalent structure by
//! structure, which is more work than porting the one Python actually calls.
//!
//! So the algorithm is reproduced rather than replaced: SciPy's modified Powell
//! driver, its `_linesearch_powell`, its `Brent` scalar minimiser and its
//! `bracket` routine, in the same order with the same constants and the same
//! tie-breaks. `tests/optimiser_parity.rs` compares this port against stored
//! SciPy results on five objectives; the measured agreement is recorded in
//! PORT_LOG.md rather than restated here, so the two cannot drift apart.
//!
//! # What is deliberately not ported
//!
//! Bounds. `refit_kl_bodies` passes none, so `_linesearch_powell`'s bounded
//! branches, `_line_for_search` and the `arctan` reparameterisation are all
//! unreachable on this path. Porting dead code would mean porting it untested.
//! [`minimize_powell`] is therefore unbounded by construction rather than by a
//! runtime `None`.

/// Outcome of a Powell minimisation.
#[derive(Debug, Clone, PartialEq)]
pub struct PowellResult {
    /// The minimiser.
    pub x: Vec<f64>,
    /// The objective there.
    pub fun: f64,
    /// Iterations taken (outer loops), SciPy's `nit`.
    pub nit: usize,
    /// Objective evaluations, SciPy's `nfev`.
    pub nfev: usize,
    /// SciPy's `warnflag`: 0 success, 1 maxfev, 2 maxiter, 3 nan.
    pub status: u8,
}

/// SciPy's `_minimize_powell`, unbounded.
///
/// `maxiter` and `maxfev` both default to `N * 1000` when `None`, as SciPy does
/// when neither is set. `refit_kl_bodies` passes `maxiter=4000` only, which in
/// SciPy leaves `maxfun = inf` — reproduced by [`f64::INFINITY`] rather than by
/// a large integer, since the difference is observable when a body's objective
/// is flat.
#[allow(clippy::too_many_lines)] // mirrors SciPy's driver block for block
pub fn minimize_powell<F>(
    f: &mut F,
    x0: &[f64],
    xtol: f64,
    ftol: f64,
    maxiter: Option<usize>,
    maxfev: Option<usize>,
) -> PowellResult
where
    F: FnMut(&[f64]) -> f64,
{
    let n = x0.len();
    // SciPy: if neither is set, both default to N*1000; if one is set, the
    // other becomes infinite.
    let (maxiter, maxfun) = match (maxiter, maxfev) {
        (None, None) => (n * 1000, f64::INFINITY),
        (Some(i), None) => (i, f64::INFINITY),
        (None, Some(v)) => (usize::MAX, v as f64),
        (Some(i), Some(v)) => (i, v as f64),
    };

    let mut nfev = 0usize;
    // SciPy wraps the objective with a call counter that raises
    // `_MaxFuncCallError` past `maxfun`, breaking out of the driver mid-line-search.
    // Modelled with a flag rather than an exception: the wrapper below stops
    // counting down and the driver checks it at the same points SciPy's
    // `except _MaxFuncCallError: break` would fire.
    let mut blown = false;
    let call = |f: &mut F, x: &[f64], nfev: &mut usize, blown: &mut bool| -> f64 {
        if (*nfev as f64) >= maxfun {
            *blown = true;
            return f64::NAN;
        }
        *nfev += 1;
        f(x)
    };

    let mut x: Vec<f64> = x0.to_vec();
    let mut direc: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect())
        .collect();

    let mut fval = call(f, &x, &mut nfev, &mut blown);
    let mut x1 = x.clone();
    let mut iter = 0usize;

    loop {
        let fx = fval;
        let mut bigind = 0usize;
        let mut delta = 0.0f64;
        for i in 0..n {
            let d1 = direc[i].clone();
            let fx2 = fval;
            let (nf, nx, _nd) = linesearch_powell(
                f,
                &x,
                &d1,
                xtol * 100.0,
                fval,
                &mut nfev,
                &mut blown,
                maxfun,
            );
            fval = nf;
            x = nx;
            if (fx2 - fval) > delta {
                delta = fx2 - fval;
                bigind = i;
            }
            if blown {
                break;
            }
        }
        if blown {
            break;
        }
        iter += 1;

        let bnd = ftol * (fx.abs() + fval.abs()) + 1e-20;
        if 2.0 * (fx - fval) <= bnd {
            break;
        }
        if (nfev as f64) >= maxfun {
            break;
        }
        if iter >= maxiter {
            break;
        }
        if fx.is_nan() && fval.is_nan() {
            break;
        }

        // The extrapolated point.
        let mut d1: Vec<f64> = (0..n).map(|k| x[k] - x1[k]).collect();
        x1 = x.clone();
        // Unbounded, so SciPy's `lmax = 1` and `x2 = x + direc1`.
        let x2: Vec<f64> = (0..n).map(|k| x[k] + d1[k]).collect();
        let fx2 = call(f, &x2, &mut nfev, &mut blown);
        if blown {
            break;
        }

        if fx > fx2 {
            let mut t = 2.0 * (fx + fx2 - 2.0 * fval);
            let temp = fx - fval - delta;
            t *= temp * temp;
            let temp = fx - fx2;
            t -= delta * temp * temp;
            if t < 0.0 {
                let (nf, nx, nd) = linesearch_powell(
                    f,
                    &x,
                    &d1,
                    xtol * 100.0,
                    fval,
                    &mut nfev,
                    &mut blown,
                    maxfun,
                );
                fval = nf;
                x = nx;
                d1 = nd;
                if blown {
                    break;
                }
                // SciPy: `if np.any(direc1)` — any nonzero component.
                if d1.iter().any(|v| *v != 0.0) {
                    direc[bigind] = direc[n - 1].clone();
                    direc[n - 1] = d1;
                }
            }
        }
    }

    let status = if (nfev as f64) >= maxfun {
        1
    } else if iter >= maxiter {
        2
    } else if fval.is_nan() || x.iter().any(|v| v.is_nan()) {
        3
    } else {
        0
    };
    PowellResult {
        x,
        fun: fval,
        nit: iter,
        nfev,
        status,
    }
}

/// SciPy's `_linesearch_powell`, unbounded branch.
///
/// Returns `(fval, x, xi)` where `xi` is the *scaled* direction actually taken —
/// which the driver reads to decide whether to replace a direction vector.
#[allow(clippy::too_many_arguments)]
fn linesearch_powell<F>(
    f: &mut F,
    p: &[f64],
    xi: &[f64],
    tol: f64,
    fval: f64,
    nfev: &mut usize,
    blown: &mut bool,
    maxfun: f64,
) -> (f64, Vec<f64>, Vec<f64>)
where
    F: FnMut(&[f64]) -> f64,
{
    // SciPy: `if not np.any(xi)` — a zero direction is not searched.
    if xi.iter().all(|v| *v == 0.0) {
        return (fval, p.to_vec(), xi.to_vec());
    }
    let mut g = |alpha: f64, nfev: &mut usize, blown: &mut bool| -> f64 {
        if (*nfev as f64) >= maxfun {
            *blown = true;
            return f64::NAN;
        }
        *nfev += 1;
        let q: Vec<f64> = p.iter().zip(xi).map(|(a, b)| a + alpha * b).collect();
        f(&q)
    };
    let (alpha, fret) = brent_min(&mut g, tol, nfev, blown);
    let scaled: Vec<f64> = xi.iter().map(|v| alpha * v).collect();
    let np_: Vec<f64> = p.iter().zip(&scaled).map(|(a, b)| a + b).collect();
    (fret, np_, scaled)
}

/// SciPy's `Brent.optimize` with `_recover_from_bracket_error`, on a scalar
/// function of `alpha` starting from the default `bracket(f, xa=0, xb=1)`.
///
/// Returns `(x, f(x))`.
fn brent_min<G>(g: &mut G, tol: f64, nfev: &mut usize, blown: &mut bool) -> (f64, f64)
where
    G: FnMut(f64, &mut usize, &mut bool) -> f64,
{
    const MINTOL: f64 = 1.0e-11;
    const CG: f64 = 0.381_966_0;
    const MAXITER: usize = 500;

    let br = bracket(g, nfev, blown);
    // SciPy's `_recover_from_bracket_error`: on an invalid bracket, return the
    // best of the three probe points with nit = 0 rather than running Brent on
    // garbage. Reproduced — it is reachable on a flat objective, which a KL body
    // already at its optimum produces.
    let (xa, xb, xc, fa, fb, fc, valid) = br;
    if !valid {
        let xs = [xa, xb, xc];
        let fs = [fa, fb, fc];
        if xs.iter().chain(fs.iter()).any(|v| v.is_nan()) {
            return (f64::NAN, f64::NAN);
        }
        let mut k = 0;
        for i in 1..3 {
            if fs[i] < fs[k] {
                k = i;
            }
        }
        return (xs[k], fs[k]);
    }

    let (mut x, mut w, mut v) = (xb, xb, xb);
    let (mut fw, mut fv, mut fx) = (fb, fb, fb);
    let (mut a, mut b) = if xa < xc { (xa, xc) } else { (xc, xa) };
    let mut deltax = 0.0f64;
    let mut rat = 0.0f64;
    let mut iter = 0usize;

    while iter < MAXITER {
        let tol1 = tol * x.abs() + MINTOL;
        let tol2 = 2.0 * tol1;
        let xmid = 0.5 * (a + b);
        if (x - xmid).abs() < (tol2 - 0.5 * (b - a)) {
            break;
        }
        if deltax.abs() <= tol1 {
            deltax = if x >= xmid { a - x } else { b - x };
            rat = CG * deltax;
        } else {
            let tmp1 = (x - w) * (fx - fv);
            let mut tmp2 = (x - v) * (fx - fw);
            let mut p = (x - v) * tmp2 - (x - w) * tmp1;
            tmp2 = 2.0 * (tmp2 - tmp1);
            if tmp2 > 0.0 {
                p = -p;
            }
            tmp2 = tmp2.abs();
            let dx_temp = deltax;
            deltax = rat;
            if p > tmp2 * (a - x) && p < tmp2 * (b - x) && p.abs() < (0.5 * tmp2 * dx_temp).abs() {
                rat = p / tmp2;
                let u = x + rat;
                if (u - a) < tol2 || (b - u) < tol2 {
                    rat = if xmid - x >= 0.0 { tol1 } else { -tol1 };
                }
            } else {
                deltax = if x >= xmid { a - x } else { b - x };
                rat = CG * deltax;
            }
        }

        let u = if rat.abs() < tol1 {
            if rat >= 0.0 {
                x + tol1
            } else {
                x - tol1
            }
        } else {
            x + rat
        };
        let fu = g(u, nfev, blown);
        if *blown {
            break;
        }

        if fu > fx {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                v = w;
                w = u;
                fv = fw;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        } else {
            if u >= x {
                a = x;
            } else {
                b = x;
            }
            v = w;
            w = x;
            x = u;
            fv = fw;
            fw = fx;
            fx = fu;
        }
        iter += 1;
    }
    (x, fx)
}

/// SciPy's `bracket(func, xa=0.0, xb=1.0)`.
///
/// Returns `(xa, xb, xc, fa, fb, fc, valid)`. `valid` is SciPy's three-condition
/// post-check; when false the caller takes the `_recover_from_bracket_error`
/// path rather than running Brent on a non-bracket.
#[allow(clippy::similar_names)]
fn bracket<G>(g: &mut G, nfev: &mut usize, blown: &mut bool) -> (f64, f64, f64, f64, f64, f64, bool)
where
    G: FnMut(f64, &mut usize, &mut bool) -> f64,
{
    const GOLD: f64 = 1.618_034;
    const VERYSMALL: f64 = 1e-21;
    const GROW_LIMIT: f64 = 110.0;
    const MAXITER: usize = 1000;

    let (mut xa, mut xb) = (0.0f64, 1.0f64);
    let mut fa = g(xa, nfev, blown);
    let mut fb = g(xb, nfev, blown);
    if fa < fb {
        std::mem::swap(&mut xa, &mut xb);
        std::mem::swap(&mut fa, &mut fb);
    }
    let mut xc = xb + GOLD * (xb - xa);
    let mut fc = g(xc, nfev, blown);
    let mut iter = 0usize;

    while fc < fb {
        if *blown {
            break;
        }
        let tmp1 = (xb - xa) * (fb - fc);
        let tmp2 = (xb - xc) * (fb - fa);
        let val = tmp2 - tmp1;
        let denom = if val.abs() < VERYSMALL {
            2.0 * VERYSMALL
        } else {
            2.0 * val
        };
        let mut w = xb - ((xb - xc) * tmp2 - (xb - xa) * tmp1) / denom;
        let wlim = xb + GROW_LIMIT * (xc - xb);
        if iter > MAXITER {
            // SciPy raises RuntimeError here. Reaching it means the objective
            // has no minimum along this direction, which for the refit cost
            // (a sum of squares, bounded below) cannot happen; treated as an
            // invalid bracket rather than a panic so a caller sees a result.
            return (xa, xb, xc, fa, fb, fc, false);
        }
        iter += 1;
        let mut fw;
        if (w - xc) * (xb - w) > 0.0 {
            fw = g(w, nfev, blown);
            if fw < fc {
                xa = xb;
                xb = w;
                fa = fb;
                fb = fw;
                break;
            } else if fw > fb {
                xc = w;
                fc = fw;
                break;
            }
            w = xc + GOLD * (xc - xb);
            fw = g(w, nfev, blown);
        } else if (w - wlim) * (wlim - xc) >= 0.0 {
            w = wlim;
            fw = g(w, nfev, blown);
        } else if (w - wlim) * (xc - w) > 0.0 {
            fw = g(w, nfev, blown);
            if fw < fc {
                xb = xc;
                xc = w;
                w = xc + GOLD * (xc - xb);
                fb = fc;
                fc = fw;
                fw = g(w, nfev, blown);
            }
        } else {
            w = xc + GOLD * (xc - xb);
            fw = g(w, nfev, blown);
        }
        xa = xb;
        xb = xc;
        xc = w;
        fa = fb;
        fb = fc;
        fc = fw;
    }

    let cond1 = (fb < fc && fb <= fa) || (fb < fa && fb <= fc);
    let cond2 = (xa < xb && xb < xc) || (xc < xb && xb < xa);
    let cond3 = xa.is_finite() && xb.is_finite() && xc.is_finite();
    (xa, xb, xc, fa, fb, fc, cond1 && cond2 && cond3)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_quadratic_bowl_is_solved_to_the_line_search_tolerance() {
        let mut f = |x: &[f64]| (x[0] - 1.5).powi(2) + 3.0 * (x[1] + 0.25).powi(2);
        let r = minimize_powell(&mut f, &[0.0, 0.0], 1e-3, 1e-4, Some(4000), None);
        assert_eq!(r.status, 0, "must converge, not hit a cap");
        assert!((r.x[0] - 1.5).abs() < 1e-6, "x0 = {}", r.x[0]);
        assert!((r.x[1] + 0.25).abs() < 1e-6, "x1 = {}", r.x[1]);
        assert!(r.fun < 1e-11);
    }

    #[test]
    fn rosenbrock_in_six_dimensions_descends_far() {
        // Not a convergence claim — Powell on Rosenbrock is slow. The point is
        // that the driver, the line search and the bracket all cooperate over
        // many iterations without stalling, which a broken direction-update
        // fails.
        let mut f = |x: &[f64]| {
            (0..x.len() - 1)
                .map(|i| 100.0 * (x[i + 1] - x[i] * x[i]).powi(2) + (1.0 - x[i]).powi(2))
                .sum::<f64>()
        };
        let x0 = [-1.2, 1.0, -1.2, 1.0, -1.2, 1.0];
        let f0 = f(&x0);
        let r = minimize_powell(&mut f, &x0, 1e-3, 1e-4, Some(4000), None);
        assert!(r.fun < f0 * 1e-6, "f: {f0} -> {}", r.fun);
    }

    #[test]
    fn a_flat_objective_returns_the_start_rather_than_wandering() {
        // The bracket is invalid on a constant function; SciPy recovers by
        // taking the best probe point. All three are equal, so nothing moves.
        let mut f = |_x: &[f64]| 7.0;
        let r = minimize_powell(&mut f, &[0.0; 6], 1e-3, 1e-4, Some(4000), None);
        assert!((r.fun - 7.0).abs() < 1e-15);
        assert!(r.x.iter().all(|v| v.abs() < 1e-12), "x = {:?}", r.x);
    }

    #[test]
    fn the_evaluation_cap_is_honoured() {
        let mut f = |x: &[f64]| x.iter().map(|v| v * v).sum::<f64>();
        let r = minimize_powell(&mut f, &[3.0, 3.0], 1e-3, 1e-4, None, Some(12));
        assert!(r.nfev <= 13, "nfev = {}", r.nfev);
        assert_eq!(r.status, 1, "must report the maxfev stop");
    }
}
