use super::*;
use crate::solve::Term;

/// A smooth test field: two Gaussian blobs, nm.
fn field(p: Vec3) -> f64 {
    let g = |c: Vec3, s: f64, h: f64| {
        let r2 = (p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2);
        h * (-r2 / (2.0 * s * s)).exp()
    };
    g([1.1, 0.9, 1.3], 0.35, 2.0) + g([1.6, 1.4, 0.8], 0.5, -0.7)
}

/// The field sampled on a grid of spacing `h` over [0, 2.6] nm on each axis.
fn sampled(h: f64) -> (Vec<f64>, [usize; 3], Vec3, Vec3) {
    let m = (2.6 / h).round() as usize + 1;
    let n = [m, m + 1, m - 1];
    let origin = [0.0, -0.05, 0.02];
    let step = [h, h, h * 1.1];
    let mut v = Vec::with_capacity(n[0] * n[1] * n[2]);
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                v.push(field([
                    origin[0] + i as f64 * step[0],
                    origin[1] + j as f64 * step[1],
                    origin[2] + k as f64 * step[2],
                ]));
            }
        }
    }
    (v, n, origin, step)
}

#[test]
fn the_spline_passes_through_its_samples() {
    let (v, n, origin, step) = sampled(0.1);
    let s = SplineGrid::interpolating(&v, n, origin, step);
    let mut worst = 0.0_f64;
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let p = [
                    origin[0] + i as f64 * step[0],
                    origin[1] + j as f64 * step[1],
                    origin[2] + k as f64 * step[2],
                ];
                let want = v[i + n[0] * (j + n[1] * k)];
                worst = worst.max((s.eval(p).0 - want).abs());
            }
        }
    }
    // Coefficients are stored as f32: the interpolant meets its samples to their precision.
    assert!(worst < 2e-6, "worst {worst:e}");
}

#[test]
fn the_spline_reads_a_smooth_field_between_its_samples_and_its_slope() {
    let (v, n, origin, step) = sampled(0.1);
    let s = SplineGrid::interpolating(&v, n, origin, step);
    let mut worst = (0.0_f64, 0.0_f64);
    for t in 0..200 {
        let t = t as f64;
        let p = [
            0.5 + 1.5 * (0.37 * t).sin().abs(),
            0.5 + 1.4 * (0.71 * t).cos().abs(),
            0.4 + 1.5 * (0.23 * t).sin().abs(),
        ];
        let (val, g) = s.eval(p);
        worst.0 = worst.0.max((val - field(p)).abs());
        let h = 1e-5;
        for a in 0..3 {
            let (mut pp, mut pm) = (p, p);
            pp[a] += h;
            pm[a] -= h;
            let exact = (field(pp) - field(pm)) / (2.0 * h);
            worst.1 = worst.1.max((g[a] - exact).abs());
        }
    }
    // A blob of 0.35 nm at 0.1 nm spacing: the cubic spline's error is O(h^4).
    assert!(worst.0 < 2e-3 && worst.1 < 3e-2, "value {:e}, slope {:e}", worst.0, worst.1);
}

#[test]
fn the_spline_falls_to_zero_three_steps_beyond_its_grid() {
    let (v, n, origin, step) = sampled(0.2);
    let s =
        SplineGrid::interpolating(&v.iter().map(|x| x + 1.0).collect::<Vec<_>>(), n, origin, step);
    let far = [origin[0] - 3.01 * step[0], 1.0, 1.0];
    assert_eq!(s.eval(far), (0.0, [0.0; 3]));
    let past = [origin[0] + (n[0] as f64 + 2.01) * step[0], 1.0, 1.0];
    assert_eq!(s.eval(past), (0.0, [0.0; 3]));
    // Inside, the value is the samples'.
    assert!((s.eval([1.0, 1.0, 1.0]).0 - (1.0 + field([1.0, 1.0, 1.0]))).abs() < 1e-2);
}

#[test]
fn a_blur_keeps_the_total_and_widens_a_point_to_its_gaussian() {
    let n = [41, 41, 41];
    let step = [0.1, 0.1, 0.1];
    let mut d = vec![0.0; n[0] * n[1] * n[2]];
    d[20 + 41 * (20 + 41 * 20)] = 1.0;
    gaussian_blur(&mut d, n, step, 0.3);
    let total: f64 = d.iter().sum();
    assert!((total - 1.0).abs() < 1e-12, "{total}");
    // Variance along x: sigma^2 = 0.09 nm^2.
    let mut var = 0.0;
    for k in 0..41 {
        for j in 0..41 {
            for i in 0..41 {
                var += d[i + 41 * (j + 41 * k)] * ((i as f64 - 20.0) * 0.1).powi(2);
            }
        }
    }
    assert!((var - 0.09).abs() < 1e-3, "{var}");
    let mut same = vec![2.0; 8];
    gaussian_blur(&mut same, [2, 2, 2], step, 0.0);
    assert_eq!(same, vec![2.0; 8], "sigma 0 is no blur");
}

/// Positions inside the field's grid, one near its edge and one off it.
fn sites() -> Positions {
    let mut rows: Vec<Vec3> = (0..9)
        .map(|k| {
            let t = k as f64;
            [0.6 + 0.15 * t, 0.7 + 0.1 * (1.3 * t).sin(), 0.9 + 0.12 * (0.7 * t).cos()]
        })
        .collect();
    rows.push([0.05, 1.0, 1.0]);
    rows.push([-1.9, 1.0, 1.0]);
    Positions::from_rows(&rows)
}

fn rotation(mirror: bool) -> Mat3 {
    let (c, s) = (0.4_f64.cos(), 0.4_f64.sin());
    let r = [[c, -s, 0.0], [s * 0.6, c * 0.6, -0.8], [s * 0.8, c * 0.8, 0.6]];
    if mirror {
        [[-r[0][0], -r[0][1], -r[0][2]], r[1], r[2]]
    } else {
        r
    }
}

/// The term in a placement that keeps the sites on the grid: the sites centred, turned, and put
/// back at the grid's middle.
fn term(mirror: bool, start: &Positions) -> DensityTerm {
    let (v, n, origin, step) = sampled(0.1);
    let grid = SplineGrid::interpolating(&v, n, origin, step);
    let a = rotation(mirror);
    let c = [1.2, 1.0, 1.0];
    let ac = crate::linalg::mat_vec(&a, c);
    let b = [1.3 - ac[0], 1.2 - ac[1], 1.3 - ac[2]];
    DensityTerm::new(grid, a, b, 37.5, 0.25, 20.0, start)
}

#[test]
fn the_term_reads_zero_at_its_start_and_its_gradient_is_its_energy_s_own() {
    let p0 = sites();
    for mirror in [false, true] {
        let mut t = term(mirror, &p0);
        let mut g = vec![0.0; 3 * p0.len()];
        assert!(t.energy_gradient(&p0, &mut g).abs() < 1e-9, "zero at the start");
        // Away from the start, so the check reads a gradient and not a minimum.
        let moved = Positions::from_rows(
            &p0.rows()
                .enumerate()
                .map(|(i, x)| [x[0] + 0.03 * (i as f64).sin(), x[1] - 0.02, x[2] + 0.01 * i as f64])
                .collect::<Vec<_>>(),
        );
        let err = crate::solve::termcheck::central_difference_max_rel(
            &moved,
            |p| {
                let mut t = t.clone();
                let mut g = vec![0.0; 3 * p.len()];
                let e = t.energy_gradient(p, &mut g);
                (e, g)
            },
            1e-6,
            None,
        );
        assert!(err < 1e-6, "mirror {mirror}: worst relative error {err:e}");
        // The site off the grid neither feels nor adds anything.
        let mut g = vec![0.0; 3 * moved.len()];
        t.energy_gradient(&moved, &mut g);
        let last = moved.len() - 1;
        assert_eq!(&g[3 * last..], &[0.0; 3]);
        assert!(t.near_edge(&moved) >= 1);
    }
}

#[test]
fn the_term_couples_each_site_with_itself_alone_and_its_coloured_hessian_is_exact() {
    let p0 = sites();
    let mut t = term(true, &p0);
    let mut groups = Vec::new();
    t.couplings(&p0, &mut groups);
    let n = p0.len();
    assert_eq!(groups[..n], (0..n).map(|i| vec![i]).collect::<Vec<_>>()[..]);
    // Every pair the overlap reaches is declared.
    let off = OVERLAP_OFF_SD * std::f64::consts::SQRT_2 * 0.25;
    for (i, j) in crate::solve::neighbor::pairs_within(&p0, off) {
        assert!(groups.contains(&vec![i, j]), "pair {i}, {j} undeclared");
    }
    let pattern = crate::solve::hessian::SitePattern::from_groups(n, &groups, &|s| Some(s));
    let mut f = |x: &[f64], g: &mut [f64]| -> f64 {
        g.iter_mut().for_each(|v| *v = 0.0);
        let p = Positions::from_flat(x.to_vec()).expect("3N coordinates");
        t.energy_gradient(&p, g)
    };
    let x = p0.as_slice().to_vec();
    let (h, evals) = crate::solve::hessian::coloured_hessian(&pattern, &x, &mut f, 1e-5);
    // Every site of this small cluster overlaps every other: one colour per site at most.
    assert!(evals <= 6 * n, "{evals}");
    let dense = crate::solve::hessian::dense_hessian(&x, &mut f, 1e-5);
    let mut full = vec![vec![0.0; 3 * n]; 3 * n];
    for j in 0..h.dim {
        for k in h.col_ptr[j]..h.col_ptr[j + 1] {
            full[h.row_idx[k]][j] = h.values[k];
            full[j][h.row_idx[k]] = h.values[k];
        }
    }
    let scale = dense.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    let worst = (0..3 * n)
        .flat_map(|i| (0..3 * n).map(move |j| (i, j)))
        .map(|(i, j)| (full[i][j] - dense[i][j]).abs())
        .fold(0.0_f64, f64::max);
    assert!(scale > 0.0 && worst < 1e-6 * scale, "worst {worst:e} of {scale:e}");
}

#[test]
fn a_model_with_no_density_term_attached_has_the_same_terms_as_before() {
    assert_eq!(crate::solve::TERM_ORDER.last(), Some(&"density"));
    let t = crate::solve::OptionalTerms::default();
    assert!(t.density.is_none());
}

#[test]
fn the_overlap_part_is_smooth_through_its_switch_and_sums_as_documented() {
    let sigma = 0.3;
    let sd = std::f64::consts::SQRT_2 * sigma;
    let (on, off) = (OVERLAP_ON_SD * sd, OVERLAP_OFF_SD * sd);
    // Two sites: the sum over ordered pairs and the sites themselves is 2 + 2 f(r).
    let two = |r: f64| Positions::from_rows(&[[0.0, 0.0, 0.0], [r, 0.0, 0.0]]);
    let f = |r: f64| (-r * r / (4.0 * sigma * sigma)).exp();
    assert!((overlap_sum(&two(0.4), sigma) - (2.0 + 2.0 * f(0.4))).abs() < 1e-12);
    assert!((overlap_sum(&two(off * 1.01), sigma) - 2.0).abs() < 1e-15, "nothing past the cut");
    // Through the switch, the gradient is the energy's own ...
    let o = SelfOverlap::new(sigma, 1.0);
    for k in 0..=40 {
        let r = on * 0.98 + (off * 1.02 - on * 0.98) * k as f64 / 40.0;
        let d = o.pair(r * r).1;
        let h = 1e-6;
        let fd = (o.pair((r + h).powi(2)).0 - o.pair((r - h).powi(2)).0) / (2.0 * h);
        assert!((fd - 2.0 * r * d).abs() < 1e-8, "r {r}: {fd} against {}", 2.0 * r * d);
    }
    // ... and the curvature continuous where the switch starts and ends: read just inside and
    // just outside each, it differs by far less than a C1 joint (a cubic switch) would leave.
    let curv = |r: f64| {
        let h = 1e-6;
        (o.pair((r + h).powi(2)).0 - 2.0 * o.pair(r * r).0 + o.pair((r - h).powi(2)).0) / (h * h)
    };
    for r in [on, off] {
        let jump = (curv(r + 1e-5) - curv(r - 1e-5)).abs();
        assert!(jump < 1e-2 * f(r) / (sd * sd), "r {r}: curvature jumps {jump:e}");
    }
    let mut o = SelfOverlap::new(sigma, 1.0);
    assert!((o.sum(&two(0.5)) - f(0.5)).abs() < 1e-15);
}
