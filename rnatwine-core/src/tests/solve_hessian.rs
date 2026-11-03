use super::*;

/// A chain of springs and angle-like quartics over `n` sites, with one long-range pair: its
/// coupling groups, energy and gradient.
#[allow(clippy::type_complexity)]
fn toy(n: usize) -> (Vec<Vec<usize>>, impl FnMut(&[f64], &mut [f64]) -> f64) {
    let mut groups: Vec<Vec<usize>> = (0..n - 1).map(|i| vec![i, i + 1]).collect();
    groups.extend((0..n - 2).map(|i| vec![i, i + 1, i + 2]));
    groups.push(vec![0, n - 1]);
    let f = move |x: &[f64], g: &mut [f64]| -> f64 {
        g.iter_mut().for_each(|v| *v = 0.0);
        let p = |i: usize| [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
        let mut e = 0.0;
        let mut pair = |a: usize, b: usize, k: f64, r0: f64, g: &mut [f64]| {
            let (pa, pb) = (p(a), p(b));
            let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
            let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            e += 0.5 * k * (r - r0).powi(2) + 0.1 * (r - r0).powi(4);
            let de = k * (r - r0) + 0.4 * (r - r0).powi(3);
            for c in 0..3 {
                g[3 * b + c] += de * d[c] / r;
                g[3 * a + c] -= de * d[c] / r;
            }
        };
        for i in 0..n - 1 {
            pair(i, i + 1, 2.0, 1.0, g);
        }
        for i in 0..n - 2 {
            pair(i, i + 2, 0.7, 1.8, g);
        }
        pair(0, n - 1, 0.3, 2.5, g);
        e
    };
    (groups, f)
}

fn start(n: usize) -> Vec<f64> {
    (0..n)
        .flat_map(|i| {
            let t = i as f64;
            [t * 0.9 + 0.05 * (1.7 * t).sin(), 0.4 * (0.8 * t).cos(), 0.3 * (1.3 * t).sin()]
        })
        .collect()
}

#[test]
fn the_colouring_keeps_neighbours_and_their_neighbours_apart() {
    let (groups, _) = toy(12);
    let p = SitePattern::from_groups(12, &groups, &|s| Some(s));
    let (col, nc) = p.colouring();
    assert!((5..12).contains(&nc), "{nc}");
    for i in 0..12 {
        for &j in &p.adj[i] {
            for &k in &p.adj[j] {
                if k != i {
                    assert_ne!(col[i], col[k], "{i} and {k} share {j}");
                }
            }
        }
    }
}

#[test]
fn the_coloured_hessian_is_the_column_by_column_one() {
    let n = 12;
    let (groups, mut f) = toy(n);
    let x = start(n);
    let p = SitePattern::from_groups(n, &groups, &|s| Some(s));
    let (h, evals) = coloured_hessian(&p, &x, &mut f, FD_STEP_NM);
    let dense = dense_hessian(&x, &mut f, FD_STEP_NM);
    assert!(evals < 6 * n, "{evals}");
    // Every entry of the dense matrix, read from the sparse one.
    let mut full = vec![vec![0.0; 3 * n]; 3 * n];
    for j in 0..h.dim {
        for k in h.col_ptr[j]..h.col_ptr[j + 1] {
            let i = h.row_idx[k];
            full[i][j] = h.values[k];
            full[j][i] = h.values[k];
        }
    }
    let scale = dense.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    let worst = (0..3 * n)
        .flat_map(|i| (0..3 * n).map(move |j| (i, j)))
        .map(|(i, j)| (full[i][j] - dense[i][j]).abs())
        .fold(0.0_f64, f64::max);
    assert!(worst < 1e-6 * scale, "worst {worst:e} of {scale:e}");
    // And the product agrees with the dense one.
    let v: Vec<f64> = (0..3 * n).map(|i| (i as f64 * 0.37).sin()).collect();
    let hv = h.mul(&v);
    for i in 0..3 * n {
        let d: f64 = (0..3 * n).map(|j| dense[i][j] * v[j]).sum();
        assert!((hv[i] - d).abs() < 1e-6 * scale);
    }
}

#[test]
fn a_symmetric_map_folds_the_copies_onto_copy_zero() {
    // Two copies of three sites: site 3 is copy 0's site 0, site 5 its site 2.
    let groups = vec![vec![0, 1], vec![3, 5]];
    let p = SitePattern::from_groups(3, &groups, &|s| Some(s % 3));
    assert_eq!(p.adj, vec![vec![0, 1, 2], vec![0, 1], vec![0, 2]]);
    let fixed = SitePattern::from_groups(2, &[vec![0, 1], vec![1, 2]], &|s| (s < 2).then_some(s));
    assert_eq!(fixed.adj, vec![vec![0, 1], vec![0, 1]]);
}
