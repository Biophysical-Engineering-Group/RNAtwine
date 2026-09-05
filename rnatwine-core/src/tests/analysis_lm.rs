use super::*;

#[test]
fn a_linear_least_squares_problem_is_solved_exactly() {
    // Exact-line fit (answer (2, -1), zero residual) tests the normal equations, not the descent.
    let xs = [0.0, 1.0, 2.0, 3.0, 4.0];
    let ys = xs.map(|x| 2.0 * x - 1.0);
    let r = least_squares(
        |p: &[f64; 2]| Ok(xs.iter().zip(ys.iter()).map(|(x, y)| p[0] * x + p[1] - y).collect()),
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
        LmOptions { max_iter: 500, ..LmOptions::default() },
    )
    .unwrap();
    assert!((r.x[0] - 1.0).abs() < 1e-6, "x {:?} after {} iter", r.x, r.n_iter);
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
        LmOptions { max_iter: 500, ..LmOptions::default() },
    )
    .unwrap();
    assert!((r.x[0] - target[0]).abs() / target[0] < 1e-8, "{:?}", r.x);
    assert!((r.x[1] - target[1]).abs() < 1e-6, "{:?}", r.x);
}

#[test]
fn a_residual_shorter_than_the_parameter_vector_is_an_error() {
    let e = least_squares(|_p: &[f64; 5]| Ok(vec![1.0, 2.0]), [0.0; 5], LmOptions::default())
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
        LmOptions { max_iter: 1, ..LmOptions::default() },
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
