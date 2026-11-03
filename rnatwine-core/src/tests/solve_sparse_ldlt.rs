use super::*;
use crate::solve::hessian::SymCsc;

/// The tridiagonal matrix with `diag` on its diagonal and `off` beside it, upper triangle.
fn tridiag(diag: &[f64], off: f64) -> SymCsc {
    let n = diag.len();
    let (mut col_ptr, mut row_idx, mut values) = (vec![0], Vec::new(), Vec::new());
    for j in 0..n {
        if j > 0 {
            row_idx.push(j - 1);
            values.push(off);
        }
        row_idx.push(j);
        values.push(diag[j]);
        col_ptr.push(row_idx.len());
    }
    SymCsc { dim: n, col_ptr, row_idx, values }
}

#[test]
fn a_positive_definite_matrix_solves_exactly() {
    let a = tridiag(&[4.0, 5.0, 6.0, 4.5, 3.0, 7.0], -1.0);
    let f = Ldlt::exact(&a, faer::Par::Seq).expect("factors");
    let b: Vec<f64> = (0..6).map(|i| 1.0 + i as f64).collect();
    let x = f.solve(&b);
    let r = a.mul(&x);
    for i in 0..6 {
        assert!((r[i] - b[i]).abs() < 1e-12, "{i}: {} vs {}", r[i], b[i]);
    }
    assert_eq!(f.n_negative(), 0);
}

#[test]
fn the_exact_factorisation_counts_the_negative_eigenvalues() {
    // Diagonally dominant: the eigenvalues have the diagonal's signs, two negative.
    let a = tridiag(&[4.0, -3.0, 6.0, -5.0, 3.0, 7.0], 0.5);
    let f = Ldlt::exact(&a, faer::Par::Seq).expect("factors");
    assert_eq!(f.n_negative(), 2);
    let b = vec![1.0; 6];
    let x = f.solve(&b);
    let r = a.mul(&x);
    assert!(r.iter().zip(&b).all(|(u, v)| (u - v).abs() < 1e-12));
}

#[test]
fn a_modified_factorisation_takes_each_pivot_by_its_size() {
    // A positive definite matrix is left as it is.
    let a = tridiag(&[4.0, 5.0, 6.0, 4.5, 3.0, 7.0], -1.0);
    let f = Ldlt::modified(&a, 1e-6, faer::Par::Seq).expect("factors");
    assert_eq!(f.n_regularized(), 0);
    let b: Vec<f64> = (0..6).map(|i| 1.0 + i as f64).collect();
    let r = a.mul(&f.solve(&b));
    assert!(r.iter().zip(&b).all(|(u, v)| (u - v).abs() < 1e-12));
    // A diagonal one: P = |A|.
    let d = tridiag(&[-2.0, 3.0, -0.5, 1e-9], 0.0);
    let f = Ldlt::modified(&d, 1e-6, faer::Par::Seq).expect("factors");
    assert_eq!((f.n_negative(), f.n_regularized()), (2, 3));
    let x = f.solve(&[1.0, 1.0, 1.0, 1.0]);
    let want = [0.5, 1.0 / 3.0, 2.0, 1e6];
    for i in 0..4 {
        assert!((x[i] - want[i]).abs() < 1e-9 * want[i], "{i}: {} vs {}", x[i], want[i]);
    }
    // The indefinite one: positive definite after, with its two negative pivots flipped.
    let a = tridiag(&[4.0, -3.0, 6.0, -5.0, 3.0, 7.0], 0.5);
    let f = Ldlt::modified(&a, 1e-6, faer::Par::Seq).expect("factors");
    assert_eq!((f.n_negative(), f.n_regularized()), (2, 2));
    for s in 0..6 {
        let b: Vec<f64> = (0..6).map(|i| ((i * 7 + s * 3) as f64).sin()).collect();
        let x = f.solve(&b);
        assert!(b.iter().zip(&x).map(|(u, v)| u * v).sum::<f64>() > 0.0);
    }
}

#[test]
fn a_regularized_factorisation_holds_every_pivot_positive() {
    let a = tridiag(&[4.0, -3.0, 6.0, -5.0, 3.0, 7.0], 0.5);
    let f = Ldlt::regularized(&a, 1e-8, 1.0, faer::Par::Seq).expect("factors");
    assert_eq!(f.n_regularized(), 2);
    assert_eq!(f.n_negative(), 0);
    // Positive definite: b' P^-1 b > 0 for any b.
    for s in 0..6 {
        let b: Vec<f64> = (0..6).map(|i| ((i * 7 + s * 3) as f64).sin()).collect();
        let x = f.solve(&b);
        assert!(b.iter().zip(&x).map(|(u, v)| u * v).sum::<f64>() > 0.0);
    }
}
