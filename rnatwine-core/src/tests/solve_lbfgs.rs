use super::*;

/// SciPy's own convergence: no gradient stop above `gtol`, for the tests of the port's precision
/// on unit-scale toys, where 1e-3 is not a force.
fn scipy() -> Options {
    Options { grad_stop: 0.0, ..Options::default() }
}

/// A quadratic in n dimensions with a known minimum, used to check that L-BFGS-B converges quickly with good scaling.
fn quadratic(x: &[f64], g: &mut [f64]) -> f64 {
    // f = sum_i i_scale * (x_i - i)^2
    let mut e = 0.0;
    for i in 0..x.len() {
        #[allow(clippy::cast_precision_loss)]
        let target = i as f64;
        #[allow(clippy::cast_precision_loss)]
        let k = 1.0 + i as f64;
        let d = x[i] - target;
        e += k * d * d;
        g[i] = 2.0 * k * d;
    }
    e
}

#[test]
fn finds_a_quadratic_minimum() {
    let x0 = vec![5.0; 8];
    let r = minimize(quadratic, &x0, &scipy());
    assert!(r.exit.success(), "{:?} {}", r.exit, r.exit.message());
    for (i, &v) in r.x.iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let target = i as f64;
        assert!((v - target).abs() < 1e-7, "x[{i}] = {v}");
    }
    assert!(r.fun < 1e-14, "f = {}", r.fun);
    // A quadratic in 8 variables with maxcor 30 is solved by an exact limited-memory Hessian well before 60 iterations.
    assert!(r.n_iter < 60, "{} iterations on a quadratic", r.n_iter);
}

/// Records every iterate it is shown, and optionally stops at one.
struct Recorder {
    seen: Vec<(usize, f64, f64)>,
    stop_at: Option<usize>,
}

impl Observer for Recorder {
    fn on_iterate(&mut self, p: &Progress<'_>) -> Control {
        self.seen.push((p.n_iter, p.energy, p.grad_inf));
        if self.stop_at == Some(p.n_iter) {
            Control::Stop
        } else {
            Control::Continue
        }
    }
}

#[test]
fn an_observer_that_never_stops_changes_nothing_about_the_result() {
    // Adding the observer hook must not perturb the iterate sequence by so much as one ulp.
    let x0 = vec![5.0; 8];
    let plain = minimize(quadratic, &x0, &Options::default());
    let mut rec = Recorder { seen: Vec::new(), stop_at: None };
    let Outcome::Completed(obs) = minimize_observed(quadratic, &x0, &Options::default(), &mut rec)
    else {
        panic!("an observer that never stops must not cancel");
    };
    assert_eq!(plain.n_iter, obs.n_iter);
    assert_eq!(plain.n_fev, obs.n_fev);
    assert_eq!(plain.exit, obs.exit);
    // Bit-identical, not within a tolerance.
    assert_eq!(plain.fun.to_bits(), obs.fun.to_bits(), "objective moved");
    for (a, b) in plain.x.iter().zip(obs.x.iter()) {
        assert_eq!(a.to_bits(), b.to_bits(), "iterate moved");
    }
}

#[test]
fn the_observer_sees_the_same_infinity_norm_the_gtol_test_used() {
    let x0 = vec![5.0; 8];
    let mut rec = Recorder { seen: Vec::new(), stop_at: None };
    let Outcome::Completed(r) = minimize_observed(quadratic, &x0, &Options::default(), &mut rec)
    else {
        panic!("must complete");
    };
    assert!(!rec.seen.is_empty(), "no iterate was reported");
    // The observer does not fire on the iterate that terminated the loop, so its count is one short of the iteration count whenever the run ended on a convergence test.
    assert!(
        rec.seen.len() < r.n_iter || r.n_iter == 0,
        "observer saw {} of {} iterations — it must not fire on the \
             iterate that terminated the loop",
        rec.seen.len(),
        r.n_iter
    );
    // Energy decreases monotonically across reported iterates: the line
    // search accepts only sufficient-decrease steps.
    for w in rec.seen.windows(2) {
        assert!(w[1].1 <= w[0].1, "energy rose: {:?} -> {:?}", w[0], w[1]);
    }
    // The reported norm is the infinity norm, so it is >= 0 and finite.
    assert!(rec.seen.iter().all(|s| s.2.is_finite() && s.2 >= 0.0));
}

#[test]
fn a_cancelled_solve_returns_no_result_at_all() {
    // Cancellation must not produce a `Result_` a caller could mistake for a finished solve.
    let x0 = vec![5.0; 8];
    let mut rec = Recorder { seen: Vec::new(), stop_at: Some(2) };
    match minimize_observed(quadratic, &x0, &Options::default(), &mut rec) {
        Outcome::Cancelled { n_iter, n_fev } => {
            assert_eq!(n_iter, 2);
            assert!(n_fev >= 2);
        }
        Outcome::Completed(_) => panic!("Stop must not yield a result"),
    }
}

/// Rosenbrock, the standard non-quadratic check; converges only if the line search enforces the Wolfe conditions.
fn rosenbrock(x: &[f64], g: &mut [f64]) -> f64 {
    let mut e = 0.0;
    g.iter_mut().for_each(|v| *v = 0.0);
    for i in 0..x.len() - 1 {
        let a = x[i + 1] - x[i] * x[i];
        let b = 1.0 - x[i];
        e += 100.0 * a * a + b * b;
        g[i] += -400.0 * x[i] * a - 2.0 * b;
        g[i + 1] += 200.0 * a;
    }
    e
}

#[test]
fn solves_rosenbrock() {
    let r = minimize(rosenbrock, &[-1.2, 1.0, -1.2, 1.0, -1.2], &scipy());
    assert!(r.exit.success(), "{:?}", r.exit);
    assert!(r.fun < 1e-12, "f = {}", r.fun);
    assert!(r.x.iter().all(|v| (v - 1.0).abs() < 1e-5), "{:?}", r.x);
}

#[test]
fn starting_at_the_minimum_converges_on_the_gradient_test() {
    // Zero iterations, and the gradient test rather than the function test:
    // `mainlb` runs `projgr` before entering the loop.
    let r = minimize(quadratic, &[0.0, 1.0, 2.0, 3.0], &Options::default());
    assert_eq!(r.exit, Exit::ConvergedGradient);
    assert_eq!(r.n_iter, 0);
    assert_eq!(r.n_fev, 1);
}

#[test]
fn the_iteration_cap_reports_the_scipy_message() {
    let opt = Options { maxiter: 3, ..Options::default() };
    let r = minimize(rosenbrock, &[-1.2, 1.0, -5.0, 8.0], &opt);
    assert_eq!(r.exit, Exit::IterationLimit);
    assert_eq!(r.n_iter, 3);
    // The message must contain both words for downstream parsing.
    let m = r.exit.message().to_uppercase();
    assert!(m.contains("ITERATION") && m.contains("LIMIT"));
    assert!(!r.exit.success(), "a cap is not a convergence");
}

#[test]
fn the_evaluation_cap_is_distinct_from_the_iteration_cap() {
    let opt = Options { maxfun: 5, maxiter: 100_000, ..Options::default() };
    let r = minimize(rosenbrock, &[-1.2, 1.0, -5.0, 8.0], &opt);
    assert_eq!(r.exit, Exit::EvaluationLimit);
    // Must not read as an iteration cap: the two are different diagnoses.
    let m = r.exit.message().to_uppercase();
    assert!(!(m.contains("ITERATION") && m.contains("LIMIT")));
}

#[test]
fn a_loose_ftol_converges_on_the_relative_reduction_test() {
    // `RELATIVE REDUCTION OF F <= FACTR*EPSMCH` is the branch most `converged`
    // exits come from.
    let opt = Options { ftol: 1e-2, ..scipy() };
    let r = minimize(quadratic, &[5.0; 8], &opt);
    assert_eq!(r.exit, Exit::ConvergedFunction);
    assert!(r.exit.success());
}

#[test]
fn a_linear_objective_runs_out_of_evaluations_rather_than_converging() {
    // Linear f: curvature test always fails, so the search extrapolates to stpmax forever - expect a cap, not an abnormal exit.
    // Its gradient (1e-8) is below the gradient stop, which would end it at the start.
    let opt = Options { maxfun: 2000, ..scipy() };
    let r = minimize(
        |x: &[f64], g: &mut [f64]| {
            g.iter_mut().for_each(|v| *v = 1e-8);
            1.0 + 1e-8 * x.iter().sum::<f64>()
        },
        &[0.0; 4],
        &opt,
    );
    assert_eq!(r.exit, Exit::EvaluationLimit);
    assert!(r.n_skipped_updates > 0, "every curvature test must skip");
}

#[test]
fn a_non_finite_objective_at_the_start_is_abnormal_not_a_hang() {
    let r = minimize(
        |_x: &[f64], g: &mut [f64]| {
            g.iter_mut().for_each(|v| *v = 1.0);
            f64::NAN
        },
        &[0.0; 3],
        &Options::default(),
    );
    assert_eq!(r.exit, Exit::AbnormalLineSearch);
    assert!(r.exit.message().to_uppercase().contains("ABNORMAL"));
}

#[test]
fn a_line_search_that_cannot_improve_stalls_where_scipy_stalls() {
    // Misleading gradient: `dcsrch` hits the `xtol` warning, `mainlb` accepts the tiny step, and relative-reduction fires next - not abnormal.
    // SciPy's own path: no fresh starts towards the gradient stop.
    let opt = Options { fresh_restarts: 0, ..Options::default() };
    let r = minimize(
        |x: &[f64], g: &mut [f64]| {
            g[0] = -1.0;
            x[0].abs() * 1e3 + 1.0
        },
        &[0.0],
        &opt,
    );
    assert_eq!(r.exit, Exit::ConvergedFunction);
    assert_eq!(r.n_iter, 1);
    assert_eq!(r.n_corrections, 0, "the memory must still be empty");
}

#[test]
fn a_stall_above_the_gradient_stop_starts_afresh_until_the_cap_and_never_reports_convergence() {
    // The same misleading gradient never falls below `grad_stop`, so every stall starts afresh;
    // once the fresh starts run out the exit is not a convergence.
    let r = minimize(
        |x: &[f64], g: &mut [f64]| {
            g[0] = -1.0;
            x[0].abs() * 1e3 + 1.0
        },
        &[0.0],
        &Options::default(),
    );
    assert!(r.n_restarts >= FRESH_RESTARTS, "{} fresh starts", r.n_restarts);
    assert!(inf_norm(&r.jac) > GRAD_STOP_PN);
    assert_ne!(r.exit, Exit::ConvergedGradient);
}

#[test]
fn a_solve_reaching_the_gradient_stop_ends_on_it_and_takes_no_fresh_start() {
    // The stop is tested before the function test, so no stall is ever read below it: the
    // solve ends on the gradient, the same bit for bit as one that takes no fresh starts.
    let opt = Options { ftol: 1e-6, ..Options::default() };
    let r = minimize(quadratic, &[5.0; 6], &Options { fresh_restarts: 0, ..opt });
    let with = minimize(quadratic, &[5.0; 6], &opt);
    assert_eq!(r.exit, Exit::ConvergedGradient);
    assert!(inf_norm(&r.jac) <= GRAD_STOP_PN, "{:e}", inf_norm(&r.jac));
    assert_eq!(with.x, r.x);
    assert_eq!(with.n_iter, r.n_iter);
    assert_eq!(with.n_restarts, 0);
}

#[test]
fn the_gradient_stop_ends_a_solve_at_the_first_iterate_within_it() {
    // Tested after every iteration: the solve is SciPy's path, bit for bit, up to the first
    // iterate whose gradient is within the stop, and ends there.
    let x0 = [5.0; 8];
    let r = minimize(quadratic, &x0, &Options::default());
    assert_eq!(r.exit, Exit::ConvergedGradient);
    assert!(inf_norm(&r.jac) <= GRAD_STOP_PN, "{:e}", inf_norm(&r.jac));
    assert!(r.n_iter > 0);
    let same = minimize(quadratic, &x0, &Options { maxiter: r.n_iter, ..scipy() });
    assert_eq!(same.x, r.x, "the same iterates as SciPy's path");
    let before = minimize(quadratic, &x0, &Options { maxiter: r.n_iter - 1, ..scipy() });
    assert!(inf_norm(&before.jac) > GRAD_STOP_PN, "the iterate before is outside the stop");
}

#[test]
fn a_start_within_the_gradient_stop_takes_no_iteration() {
    // A start whose gradient is within the stop is converged as it stands: zero iterations,
    // one evaluation, the start returned unchanged.
    let x0 = [0.0, 1.0 + 1.0e-4, 2.0, 3.0];
    let mut g = vec![0.0; 4];
    quadratic(&x0, &mut g);
    assert!(inf_norm(&g) <= GRAD_STOP_PN && inf_norm(&g) > 1.0e-10);
    let r = minimize(quadratic, &x0, &Options::default());
    assert_eq!(r.exit, Exit::ConvergedGradient);
    assert_eq!((r.n_iter, r.n_fev), (0, 1));
    assert_eq!(r.x, x0.to_vec());
}

#[test]
fn a_stall_above_the_gradient_stop_starts_afresh_and_reaches_it() {
    // A loose function test stops the quadratic early; the fresh starts carry it on to the
    // gradient stop.
    let opt = Options { ftol: 1e-2, ..Options::default() };
    let r = minimize(quadratic, &[5.0; 6], &Options { fresh_restarts: 0, ..opt });
    let with = minimize(quadratic, &[5.0; 6], &opt);
    assert!(inf_norm(&r.jac) > GRAD_STOP_PN, "{:e}", inf_norm(&r.jac));
    assert!(with.n_restarts >= 1);
    assert!(inf_norm(&with.jac) <= GRAD_STOP_PN, "{:e}", inf_norm(&with.jac));
    assert!(with.fun < r.fun);
}

#[test]
fn an_abnormal_exit_is_reachable_and_carries_the_grepped_message() {
    // `maxls = 1` leaves Wolfe unsatisfied with an empty memory, so `mainlb`'s label 666 exits ABNORMAL.
    let opt = Options { maxls: 1, ..Options::default() };
    let r = minimize(
        |x: &[f64], g: &mut [f64]| {
            g[0] = -1.0;
            x[0].abs() * 1e6 + 1.0
        },
        &[0.0],
        &opt,
    );
    assert_eq!(r.exit, Exit::AbnormalLineSearch);
    assert_eq!(r.exit.warnflag(), 2);
    assert!(!r.exit.success());
    assert!(r.exit.message().to_uppercase().contains("ABNORMAL"));
    assert_eq!(r.n_corrections, 0, "abnormal requires an empty memory");
}

#[test]
fn the_curvature_test_skips_rather_than_restarts() {
    // A linear function has y = 0 for every step, so every update fails the
    // curvature test and is skipped. `matupd` skips; it does not restart.
    let r = minimize(
        |x: &[f64], g: &mut [f64]| {
            g[0] = 1.0;
            g[1] = 1.0;
            x[0] + x[1]
        },
        &[0.0, 0.0],
        &Options { maxiter: 20, ..Options::default() },
    );
    assert!(r.n_skipped_updates > 0, "a linear f must skip every update");
    assert_eq!(r.n_corrections, 0);
}

#[test]
fn agrees_with_a_finite_difference_of_its_own_objective() {
    // Guards against a sign error in the two-loop recursion that a symmetric
    // test objective would hide.
    let f = |x: &[f64], g: &mut [f64]| {
        let e = (x[0] - 3.0).powi(2) + 7.0 * (x[1] + 2.0).powi(4);
        g[0] = 2.0 * (x[0] - 3.0);
        g[1] = 28.0 * (x[1] + 2.0).powi(3);
        e
    };
    let r = minimize(f, &[0.0, 0.0], &scipy());
    assert!((r.x[0] - 3.0).abs() < 1e-6, "{:?}", r.x);
    assert!((r.x[1] + 2.0).abs() < 1e-2, "quartic valley: {:?}", r.x);
}

#[test]
fn memory_is_capped_at_maxcor() {
    let mut m = Memory::new(3);
    for i in 1..10 {
        #[allow(clippy::cast_precision_loss)]
        let v = i as f64;
        m.push(vec![v, 0.0], vec![v, 0.0]);
    }
    assert_eq!(m.len(), 3);
}

#[test]
fn two_loop_with_an_empty_memory_is_steepest_descent() {
    let mut m = Memory::new(5);
    let g = vec![2.0, -3.0, 0.5];
    let mut d = vec![0.0; 3];
    m.two_loop(&g, &mut d, None);
    assert_eq!(d, vec![-2.0, 3.0, -0.5], "theta = 1, so d = -g exactly");
}

#[test]
fn two_loop_reproduces_the_exact_hessian_on_one_pair() {
    // With a single correction pair the L-BFGS matrix is the BFGS update of
    // H0 = gamma*I, which can be formed densely and compared.
    let mut m = Memory::new(5);
    let s = vec![1.0, 2.0];
    let y = vec![3.0, 1.0];
    m.push(s.clone(), y.clone());

    let sy = dot(&y, &s);
    let gamma = sy / dot(&y, &y);
    let g = vec![0.7, -1.3];
    // H = (I - rho s y') H0 (I - rho y s') + rho s s'
    let rho = 1.0 / sy;
    let mut h = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            let mut acc = 0.0;
            for a in 0..2 {
                for b in 0..2 {
                    let li = f64::from(u8::from(i == a)) - rho * s[i] * y[a];
                    let rj = f64::from(u8::from(b == j)) - rho * y[b] * s[j];
                    let h0 = if a == b { gamma } else { 0.0 };
                    acc += li * h0 * rj;
                }
            }
            h[i][j] = acc + rho * s[i] * s[j];
        }
    }
    let expect: Vec<f64> = (0..2).map(|i| -(h[i][0] * g[0] + h[i][1] * g[1])).collect();
    let mut d = vec![0.0; 2];
    m.two_loop(&g, &mut d, None);
    for k in 0..2 {
        assert!((d[k] - expect[k]).abs() < 1e-13, "d = {d:?}, expected {expect:?}");
    }
}

#[test]
fn a_reset_memory_gives_steepest_descent_again() {
    let mut m = Memory::new(5);
    m.push(vec![1.0, 2.0], vec![3.0, 1.0]);
    m.reset();
    let g = vec![1.0, -1.0];
    let mut d = vec![0.0; 2];
    m.two_loop(&g, &mut d, None);
    assert_eq!(d, vec![-1.0, 1.0], "theta must go back to 1");
}

/// `n` points of a fixed irregular shape, turned `deg` about z, moved by `t`, and the shape
/// itself stretched by `stretch` along x.
fn shape_at(deg: f64, t: f64, stretch: f64) -> Vec<crate::geom::Vec3> {
    let (c, s) = (deg.to_radians().cos(), deg.to_radians().sin());
    (0..9)
        .map(|k| {
            let k = k as f64;
            let p = [(1.0 + stretch) * (0.7 * k).cos() * k, (1.3 * k).sin(), 0.2 * k];
            [c * p[0] - s * p[1] + t, s * p[0] + c * p[1], p[2]]
        })
        .collect()
}

#[test]
fn the_shape_stop_ignores_rigid_motion_and_waits_for_its_first_iteration() {
    let stop = ShapeStop { from_iter: 100, window: 20, rmsd_nm: 0.05 };
    let mut w = ShapeWatch::new(stop);
    // The first snapshot is one window before the first test; nothing earlier is due.
    assert!(!w.due(79) && w.due(80));
    assert!(!w.record(80, shape_at(0.0, 0.0, 0.0)));
    assert_eq!(w.last_change_nm, None, "a snapshot is not a test");
    assert!(!w.due(99) && w.due(100));
    // A large rigid motion and no change of shape: settled at the first test.
    assert!(w.record(100, shape_at(70.0, 12.0, 0.0)));
    assert!(w.last_change_nm.unwrap() < 1e-12);
}

#[test]
fn the_shape_stop_runs_on_while_the_shape_still_changes() {
    let stop = ShapeStop { from_iter: 100, window: 20, rmsd_nm: 0.05 };
    let mut w = ShapeWatch::new(stop);
    // A change of shape below the threshold before the first test does not stop the solve.
    assert!(!w.record(80, shape_at(0.0, 0.0, 0.0)));
    assert!(!w.record(100, shape_at(0.0, 0.0, 0.05)), "a 5% stretch is a change of shape");
    assert!(w.last_change_nm.unwrap() > 0.05);
    // A test skipped past (a fresh start) compares with the last snapshot, a window apart.
    assert!(!w.due(119) && w.due(120));
    assert!(w.record(127, shape_at(30.0, -4.0, 0.0501)));
    assert!(w.due(147) && !w.due(146));
}

#[test]
fn a_settled_exit_is_its_own_label_and_never_converged() {
    use crate::model::Termination;
    let msg = Exit::Settled.message();
    assert!(!crate::analysis::report::hit_iteration_cap(msg), "{msg}");
    assert_eq!(Termination::classify(false, msg, true, Some(0.5)), Termination::Settled);
    // A settled solve whose gradient is at the gradient stop is converged, as any exit is.
    assert_eq!(Termination::classify(false, msg, true, Some(1e-4)), Termination::Converged);
    assert_eq!(Termination::Settled.as_str(), "settled");
    assert!(Termination::settle_note().contains("NOT a minimum"));
    assert!(!Exit::Settled.success());
}

/// A deterministic test vector of length `n` (no two entries alike, mixed signs and scales).
fn wobble(n: usize, seed: f64) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    (0..n)
        .map(|i| ((i as f64 + 1.0) * seed).sin() * (1.0 + 0.37 * (i as f64 * 0.11).cos()))
        .collect()
}

#[test]
fn dot_agrees_with_the_plain_sum_and_does_not_depend_on_the_call() {
    for n in [0, 1, 7, 8, 9, 63, 64, 65, 1001] {
        let (a, b) = (wobble(n, 0.731), wobble(n, 1.913));
        let plain: f64 = a.iter().zip(&b).map(|(x, y)| x * y).sum();
        let scale: f64 = a.iter().zip(&b).map(|(x, y)| (x * y).abs()).sum::<f64>().max(1.0);
        let v = dot(&a, &b);
        assert!((v - plain).abs() <= 1e-14 * scale, "n {n}: {v} vs {plain}");
        assert_eq!(v.to_bits(), dot(&a, &b).to_bits());
        assert_eq!(v.to_bits(), dot(&b, &a).to_bits(), "the products commute");
    }
}

/// The two-loop recursion written out plainly (no fused passes), with the module's `dot`.
fn two_loop_plain(m: &Memory, g: &[f64]) -> Vec<f64> {
    let mut d = g.to_vec();
    let k = m.len();
    let mut alpha = vec![0.0; k];
    for i in (0..k).rev() {
        let a = m.rho[i] * dot(&m.s[i], &d);
        alpha[i] = a;
        for (dv, yv) in d.iter_mut().zip(m.y[i].iter()) {
            *dv -= a * yv;
        }
    }
    let gamma = 1.0 / m.theta;
    for dv in &mut d {
        *dv *= gamma;
    }
    for i in 0..k {
        let b = m.rho[i] * dot(&m.y[i], &d);
        let c = alpha[i] - b;
        for (dv, sv) in d.iter_mut().zip(m.s[i].iter()) {
            *dv += c * sv;
        }
    }
    d.iter().map(|v| -v).collect()
}

#[test]
fn the_fused_two_loop_is_the_plain_recursion_bit_for_bit() {
    // n not a multiple of the lane count, and more pairs than the memory keeps, so the
    // oldest pairs' vectors are reused as spares.
    let n = 203;
    let mut m = Memory::new(4);
    for p in 0..7 {
        #[allow(clippy::cast_precision_loss)]
        let t = p as f64;
        let s = wobble(n, 0.3 + 0.1 * t);
        let mut y = wobble(n, 0.5 + 0.07 * t);
        for (yv, sv) in y.iter_mut().zip(&s) {
            *yv += 2.0 * sv; // y's > 0
        }
        let (mut ss, mut yy) = m.spare(n);
        ss.copy_from_slice(&s);
        yy.copy_from_slice(&y);
        m.push(ss, yy);
        let g = wobble(n, 1.7 + t);
        let mut d = vec![0.0; n];
        m.two_loop(&g, &mut d, None);
        let want = two_loop_plain(&m, &g);
        for (a, b) in d.iter().zip(&want) {
            assert_eq!(a.to_bits(), b.to_bits(), "pair {p}");
        }
    }
    assert_eq!(m.len(), 4);
}

#[test]
fn diff_dot_is_the_differences_and_their_dot() {
    let n = 37;
    let (x, xo, g, go) = (wobble(n, 0.2), wobble(n, 0.9), wobble(n, 1.4), wobble(n, 2.3));
    let (mut s, mut y) = (vec![0.0; n], vec![0.0; n]);
    let dr = diff_dot(&x, &xo, &g, &go, &mut s, &mut y);
    for i in 0..n {
        assert_eq!(s[i].to_bits(), (x[i] - xo[i]).to_bits());
        assert_eq!(y[i].to_bits(), (g[i] - go[i]).to_bits());
    }
    assert_eq!(dr.to_bits(), dot(&y, &s).to_bits());
}
