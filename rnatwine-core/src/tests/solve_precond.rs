use super::*;
use crate::solve::lbfgs::{
    minimize_preconditioned, NoObserver, Options, Precondition, Preconditioner,
};

/// A stiff-soft quadratic chain: springs of stiffness 1e3 along a chain whose ends are held by
/// a spring of 1e-2, the conditioning plain L-BFGS crawls on.
fn chain(n: usize) -> impl FnMut(&[f64], &mut [f64]) -> f64 {
    move |x: &[f64], g: &mut [f64]| {
        g.iter_mut().for_each(|v| *v = 0.0);
        let mut e = 0.0;
        for i in 0..n {
            for c in 0..3 {
                let k = if i + 1 < n { 1e3 } else { 1e-2 };
                let j = (i + 1) % n;
                let d = x[3 * j + c] - x[3 * i + c] - if c == 0 && i + 1 < n { 1.0 } else { 0.0 };
                e += 0.5 * k * d * d;
                g[3 * j + c] += k * d;
                g[3 * i + c] -= k * d;
            }
        }
        for c in 0..3 {
            e += 0.5 * 1e-3 * x[c] * x[c];
            g[c] += 1e-3 * x[c];
        }
        e
    }
}

/// A preconditioner over the chain's own groups, positions the variables themselves.
fn chain_precond(n: usize) -> ModelPrecond<'static> {
    let groups: Vec<Vec<usize>> = (0..n).map(|i| vec![i, (i + 1) % n]).collect();
    let source = PatternSource::fixed_groups(groups);
    ModelPrecond::new(
        source,
        SiteMap::Free((0..n).map(Some).collect()),
        n,
        Box::new(move |x: &[f64]| Positions::from_flat(x.to_vec()).expect("whole rows")),
    )
}

#[test]
fn the_preconditioned_solve_converges_in_few_iterations() {
    let n = 40;
    let x0: Vec<f64> = (0..3 * n).map(|i| 0.3 * ((i * 13 % 7) as f64) - 0.8).collect();
    let opt = Options {
        precondition: Some(Precondition {
            from_iter: 0,
            refresh: 200,
            newton_stop: 1e-9,
            grad_on: f64::INFINITY,
        }),
        grad_stop: 1e-7,
        gtol: 1e-14,
        ..Options::default()
    };
    let mut pc = chain_precond(n);
    let pre: &mut dyn Preconditioner = &mut pc;
    let out = minimize_preconditioned(chain(n), &x0, &opt, &mut NoObserver, None, Some(pre));
    let crate::solve::lbfgs::Outcome::Completed(r) = out else { panic!("cancelled") };
    assert!(r.exit.success(), "{:?}", r.exit);
    assert!(r.jac.iter().fold(0.0_f64, |m, g| m.max(g.abs())) < 1e-6);
    assert!(r.n_iter <= 20, "{} iterations", r.n_iter);
    let st = r.precond.expect("stats");
    assert_eq!(st.builds, 1);
    // Plain L-BFGS on the same problem takes far more.
    let plain = crate::solve::lbfgs::minimize(
        chain(n),
        &x0,
        &Options { grad_stop: 1e-6, gtol: 1e-14, ..Options::default() },
    );
    assert!(plain.n_iter > 5 * r.n_iter.max(1), "plain {} vs {}", plain.n_iter, r.n_iter);
}
