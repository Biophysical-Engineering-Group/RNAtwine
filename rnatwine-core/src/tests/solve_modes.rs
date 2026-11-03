use super::*;

/// The path Laplacian on `n` coordinates shifted by `shift`: eigenvalues
/// `2 - 2 cos(k pi / (n + 1)) + shift`.
fn laplacian(n: usize, shift: f64) -> SymCsc {
    let (mut col_ptr, mut row_idx, mut values) = (vec![0], Vec::new(), Vec::new());
    for j in 0..n {
        if j > 0 {
            row_idx.push(j - 1);
            values.push(-1.0);
        }
        row_idx.push(j);
        values.push(2.0 + shift);
        col_ptr.push(row_idx.len());
    }
    SymCsc { dim: n, col_ptr, row_idx, values }
}

#[test]
fn jacobi_diagonalises_a_small_symmetric_matrix() {
    let a = vec![vec![4.0, 1.0, 0.5], vec![1.0, 3.0, -0.2], vec![0.5, -0.2, 1.0]];
    let (w, v) = jacobi_eigen(a.clone());
    for c in 0..3 {
        for i in 0..3 {
            let av: f64 = (0..3).map(|j| a[i][j] * v[j][c]).sum();
            assert!((av - w[c] * v[i][c]).abs() < 1e-12);
        }
    }
}

#[test]
fn shift_invert_lanczos_finds_the_lowest_modes_negative_ones_included() {
    let n = 300;
    let shift = -0.01;
    let h = laplacian(n, shift);
    let (modes, sigma) = lowest_modes(&h, 8).expect("modes");
    assert!(sigma < modes[0].lambda);
    for (k, m) in modes.iter().enumerate() {
        let want =
            2.0 - 2.0 * (((k + 1) as f64) * std::f64::consts::PI / (n as f64 + 1.0)).cos() + shift;
        assert!((m.lambda - want).abs() < 1e-9, "mode {k}: {} vs {want}", m.lambda);
        assert!(m.residual < 1e-6, "{}", m.residual);
    }
    let neg = negative_modes(&modes);
    assert!(!neg.is_empty() && neg.iter().all(|m| m.lambda < 0.0));
}

#[test]
fn the_rigid_basis_is_orthonormal_and_spans_the_rigid_motions() {
    let pos =
        Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.2, 0.0], [0.3, 1.1, 0.4], [0.9, 0.8, 1.2]]);
    let b = rigid_basis(&pos);
    assert_eq!(b.len(), 6);
    for i in 0..6 {
        for j in 0..6 {
            let d: f64 = b[i].iter().zip(&b[j]).map(|(x, y)| x * y).sum();
            assert!((d - f64::from(u8::from(i == j))).abs() < 1e-12);
        }
    }
    // A small rotation about z through the origin is in the span.
    let mut v: Vec<f64> = pos.rows().flat_map(|p| [-p[1], p[0], 0.0]).collect();
    let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.iter_mut().for_each(|x| *x /= nv);
    assert!((share_in(&v, &b) - 1.0).abs() < 1e-12);
}

#[test]
fn the_thermal_spread_of_a_spring_chain_is_its_pseudo_inverse_diagonal() {
    // Sites on a line joined by isotropic springs: H = L (x) I3 with L the path Laplacian of
    // the sites, k = 10. Its zero modes are the three translations; the chain's rotations are
    // not zero modes of an isotropic network, so the rigid share test removes the translations.
    let ns = 30;
    let k = 10.0;
    let n3 = 3 * ns;
    let (mut col_ptr, mut row_idx, mut values) = (vec![0], Vec::new(), Vec::new());
    for j in 0..n3 {
        let s = j / 3;
        if s > 0 {
            row_idx.push(j - 3);
            values.push(-k);
        }
        row_idx.push(j);
        values.push(k * if s == 0 || s == ns - 1 { 1.0 } else { 2.0 });
        col_ptr.push(row_idx.len());
    }
    let h = SymCsc { dim: n3, col_ptr, row_idx, values };
    let pos = Positions::from_rows(&(0..ns).map(|i| [i as f64, 0.0, 0.0]).collect::<Vec<_>>());
    let sp = thermal_spread(&h, &pos).expect("spread");
    assert_eq!(sp.modes.iter().filter(|m| m.1 == 'r').count(), 3, "{:?}", &sp.modes[..6]);
    assert!(sp.undetermined.iter().all(|&u| !u));
    // The pseudo-inverse of the path Laplacian, from its own eigenpairs.
    let lap: Vec<Vec<f64>> = (0..ns)
        .map(|i| {
            (0..ns)
                .map(|j| {
                    if i == j {
                        k * if i == 0 || i == ns - 1 { 1.0 } else { 2.0 }
                    } else if i.abs_diff(j) == 1 {
                        -k
                    } else {
                        0.0
                    }
                })
                .collect()
        })
        .collect();
    let (w, v) = jacobi_eigen(lap);
    for i in 0..ns {
        let pinv: f64 = (0..ns).filter(|&c| w[c] > 1e-9).map(|c| v[i][c] * v[i][c] / w[c]).sum();
        let want = (KT_PN_NM * 3.0 * pinv).sqrt();
        assert!(
            (sp.rmsf_nm[i] - want).abs() < 2e-3 * want,
            "site {i}: {} vs {want}",
            sp.rmsf_nm[i]
        );
    }
}

#[test]
fn a_site_on_a_spring_too_weak_to_determine_is_flagged_undetermined() {
    // A chain of 20 sites on k = 10 springs, and one more site hung off its end on k = 1e-6,
    // below the spread's floor: the three modes of that site against the chain are left out as
    // undetermined, and only that site carries a share of them.
    let ns = 21;
    let n3 = 3 * ns;
    let k_of = |s: usize| if s == ns - 1 { 1e-6 } else { 10.0 };
    let (mut col_ptr, mut row_idx, mut values) = (vec![0], Vec::new(), Vec::new());
    for j in 0..n3 {
        let s = j / 3;
        let left = if s > 0 { k_of(s) } else { 0.0 };
        let right = if s + 1 < ns { k_of(s + 1) } else { 0.0 };
        if s > 0 {
            row_idx.push(j - 3);
            values.push(-left);
        }
        row_idx.push(j);
        values.push(left + right);
        col_ptr.push(row_idx.len());
    }
    let h = SymCsc { dim: n3, col_ptr, row_idx, values };
    let pos = Positions::from_rows(&(0..ns).map(|i| [i as f64, 0.0, 0.0]).collect::<Vec<_>>());
    let sp = thermal_spread(&h, &pos).expect("spread");
    assert_eq!(sp.modes.iter().filter(|m| m.1 == '0').count(), 3, "{:?}", &sp.modes[..8]);
    assert_eq!(sp.undetermined.len(), ns);
    assert!(sp.undetermined[ns - 1]);
    assert_eq!(sp.undetermined.iter().filter(|&&u| u).count(), 1, "{:?}", sp.undetermined);
}
