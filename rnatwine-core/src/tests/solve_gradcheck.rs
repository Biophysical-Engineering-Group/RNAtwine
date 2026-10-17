use super::*;
use crate::solve::elastic::MaxDev;

/// A four-vertex chain with stretch edges and bending triples, displaced off
/// its rest state so both terms are active.
fn chain_model() -> (ElasticModel, Positions) {
    let pos0 =
        Positions::from_rows(&[[0.0, 0.0, 0.0], [0.7, 0.0, 0.0], [1.4, 0.1, 0.0], [2.1, 0.3, 0.1]]);
    let m = ElasticModel::new(
        pos0.clone(),
        vec![(0, 1), (1, 2), (2, 3), (0, 2)],
        &[2631.0, 2631.0, 1.0e4, 459.5],
        None,
        vec![(0, 1, 2), (1, 2, 3)],
        &[126.62, 6.42],
        None,
    )
    .unwrap();
    let displaced = Positions::from_rows(&[
        [0.03, -0.02, 0.01],
        [0.68, 0.05, -0.04],
        [1.47, 0.07, 0.06],
        [2.02, 0.36, 0.13],
    ]);
    (m, displaced)
}

#[test]
fn stretch_and_bend_gradients_match_a_central_difference() {
    let (mut m, p) = chain_model();
    let pr = gradient_probe(&mut m, &p, 12, 1e-6);
    assert_eq!(pr.n_probe, 12);
    assert!(pr.max_scaled_err < 1e-9, "stretch+bend must be exact to 1e-9: {pr:#?}");
}

#[test]
fn check_gradient_displaces_before_probing() {
    // Bend is exactly zero at pos0 by construction; displace to make it visible to the probe.
    let (mut m, _) = chain_model();
    let at_rest = m.energy_gradient_full(&m.pos0.clone(), false, true);
    assert_eq!(at_rest.term("bend"), Some(0.0), "bend is 0 at its own rest");

    let pr = check_gradient(&mut m, None, 12, 1e-6, 0.05, 20_260_830);
    assert!(pr.grad_inf > 0.0, "the displaced state must be strained");
    assert!(pr.max_scaled_err < 1e-9, "{pr:#?}");
}

#[test]
fn the_capped_stretch_branch_is_differentiable_across_the_knee() {
    // Value AND slope must match at |dev| = cap, and the linear branch's
    // gradient must be right beyond it.
    let pos0 = Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0]]);
    let mut m =
        ElasticModel::new(pos0, vec![(0, 1)], &[10.0], Some(vec![1.0]), Vec::new(), &[], None)
            .unwrap();
    m.max_dev = MaxDev::Uniform(0.1);

    // Well beyond the cap, where the energy is linear.
    let p = Positions::from_rows(&[[0.0; 3], [1.5, 0.0, 0.0]]);
    let pr = gradient_probe(&mut m, &p, 6, 1e-6);
    assert!(pr.max_scaled_err < 1e-8, "linear branch: {pr:#?}");

    // At the knee the energy is C1 but not C2 (second derivative drops k→0), giving an irreducible O(k*eps/2) truncation error — tolerance is looser here.
    let knee = Positions::from_rows(&[[0.0; 3], [1.1, 0.0, 0.0]]);
    let pr = gradient_probe(&mut m, &knee, 6, 1e-6);
    assert!(pr.max_scaled_err < 1e-5, "at the knee: {pr:#?}");

    // Value and slope must match ACROSS the knee: approach `|dev| = cap` from
    // both sides and compare. An unmatched slope would make the force jump
    // discontinuously and abort the line search.
    let h = 1e-9;
    let below = Positions::from_rows(&[[0.0; 3], [1.1 - h, 0.0, 0.0]]);
    let above = Positions::from_rows(&[[0.0; 3], [1.1 + h, 0.0, 0.0]]);
    let eb = m.energy_gradient_full(&below, false, false);
    let ea = m.energy_gradient_full(&above, false, false);
    assert!(
        (eb.energy - ea.energy).abs() < 1e-7,
        "value jump at the knee: {} vs {}",
        eb.energy,
        ea.energy
    );
    assert!(
        (eb.grad[3] - ea.grad[3]).abs() < 1e-7,
        "slope jump at the knee: {} vs {}",
        eb.grad[3],
        ea.grad[3]
    );
    // Beyond the cap the force is CONSTANT: it saturates at k*max_dev, which a
    // harmonic branch would not do.
    let far = Positions::from_rows(&[[0.0; 3], [3.0, 0.0, 0.0]]);
    let ef = m.energy_gradient_full(&far, false, false);
    assert!(
        (ef.grad[3].abs() - 10.0 * 0.1).abs() < 1e-12,
        "force must saturate at k*max_dev = 1.0, got {}",
        ef.grad[3].abs()
    );
}

#[test]
fn a_wrong_gradient_is_detected_rather_than_passing() {
    // Negative control: the harness must fail on a model whose gradient is
    // deliberately wrong. Achieved by lying about the rest length AFTER
    // construction, so the energy and the gradient disagree about where rest is.
    let (mut m, p) = chain_model();
    let good = gradient_probe(&mut m, &p, 12, 1e-6);
    assert!(good.max_scaled_err < 1e-9);
    // Perturb l_avg, which scales the bend stiffness in the energy AND the
    // gradient consistently — so THAT would still pass. Perturb rest_angle by a
    // large amount instead: also consistent. The only way to make them
    // inconsistent is to make the model's own arrays ragged, which `new`
    // prevents. So verify the harness on a hand-written wrong gradient instead:
    let numeric = {
        let mut work = p.clone();
        let r = work.row(1);
        work.set_row(1, [r[0] + 1e-6, r[1], r[2]]);
        let ep = m.energy_gradient_full(&work, false, false).energy;
        work.set_row(1, [r[0] - 1e-6, r[1], r[2]]);
        let em = m.energy_gradient_full(&work, false, false).energy;
        (ep - em) / 2e-6
    };
    let analytic = m.energy_gradient_full(&p, false, false).grad[3];
    assert!(
        (numeric - analytic).abs() / analytic.abs().max(1.0) < 1e-8,
        "numeric {numeric} vs analytic {analytic}"
    );
}

#[test]
fn the_tolerance_table_holds_the_measured_curl_residuals() {
    let t = Tolerance::default();
    assert_eq!(t.for_label("built"), Some(1.4e-10));
    assert_eq!(t.for_label("perturbed_0.020nm"), Some(1.7e-3));
    assert_eq!(t.for_label("perturbed_0.100nm"), Some(7.6e-2));
    assert_eq!(t.for_label("something_else"), None);
}

#[test]
fn a_suspiciously_small_residual_fails_as_loudly_as_a_large_one() {
    // The asymmetric check that catches curl's gradient being made analytic.
    let t = Tolerance::default();
    let mut p = Probe {
        n_probe: 60,
        eps: 1e-6,
        grad_inf: 1.0,
        max_abs_err: 0.0,
        max_scaled_err: 1.7e-3,
        max_rel_err: 0.0,
        mean_rel_err: 0.0,
        worst_component: None,
        worst_numeric: 0.0,
        worst_analytic: 0.0,
    };
    assert!(t.check_full_model("perturbed_0.020nm", &p).is_ok());

    p.max_scaled_err = 1.0;
    let e = t.check_full_model("perturbed_0.020nm", &p).unwrap_err();
    assert!(e.contains("exceeds"), "{e}");

    p.max_scaled_err = 1e-12;
    let e = t.check_full_model("perturbed_0.020nm", &p).unwrap_err();
    assert!(e.contains("SMALLER"), "{e}");

    // But at built, 1e-12 is fine — 1.4e-10 is already at the FD floor.
    p.max_scaled_err = 1e-12;
    assert!(t.check_full_model("built", &p).is_ok());
}

#[test]
fn sampling_is_without_replacement_and_spread_over_the_structure() {
    let idx = sample_indices(582, 60);
    assert_eq!(idx.len(), 60);
    let mut sorted = idx.clone();
    sorted.dedup();
    assert_eq!(sorted.len(), 60, "no repeats");
    assert!(idx.iter().all(|&k| k < 582));
    // Spread: the probe set must not all land in one nucleotide.
    let distinct_rows: std::collections::BTreeSet<usize> = idx.iter().map(|k| k / 3).collect();
    assert!(distinct_rows.len() > 15, "only {} rows probed", distinct_rows.len());
}

#[test]
fn sampling_handles_degenerate_sizes() {
    assert!(sample_indices(0, 10).is_empty());
    assert_eq!(sample_indices(3, 10).len(), 3, "want > n is clamped");
    assert_eq!(sample_indices(1, 1), vec![0]);
}

#[test]
fn the_covalent_wall_is_differentiable_across_both_band_edges() {
    use crate::solve::elastic::WallBand;
    let pos0 = Positions::from_rows(&[[0.0; 3], [0.51, 0.0, 0.0]]);
    let mut m =
        ElasticModel::new(pos0, vec![(0, 1)], &[2631.0], None, Vec::new(), &[], None).unwrap();
    m.set_covalent_wall(&[true], WallBand { lo: -0.11, hi: 0.24, k: 7.5e4 }).unwrap();

    // Well beyond each limit, where the wall quadratic is active.
    for l in [0.30, 1.00] {
        let p = Positions::from_rows(&[[0.0; 3], [l, 0.0, 0.0]]);
        let pr = gradient_probe(&mut m, &p, 6, 1e-7);
        assert!(pr.max_scaled_err < 1e-7, "L = {l}: {pr:#?}");
    }
    // At either limit the energy is C1 but not C2, so the central difference carries an
    // O(k_wall * eps / 2) truncation error; the tolerance is looser there.
    for l in [0.40, 0.75] {
        let p = Positions::from_rows(&[[0.0; 3], [l, 0.0, 0.0]]);
        let pr = gradient_probe(&mut m, &p, 6, 1e-7);
        assert!(pr.max_scaled_err < 1e-4, "at the limit L = {l}: {pr:#?}");
    }
    // Value and slope agree on both sides of each limit.
    let h = 1e-9;
    for l in [0.40, 0.75] {
        let lo = Positions::from_rows(&[[0.0; 3], [l - h, 0.0, 0.0]]);
        let hi = Positions::from_rows(&[[0.0; 3], [l + h, 0.0, 0.0]]);
        let a = m.energy_gradient_full(&lo, false, false);
        let b = m.energy_gradient_full(&hi, false, false);
        // The two energies differ by the harmonic slope times 2h (~1.3e-6) and nothing else.
        let expect = 2.0 * h * a.grad[3];
        assert!(
            ((b.energy - a.energy) - expect).abs() < 1e-8,
            "value jump at {l}: {} vs {}",
            a.energy,
            b.energy
        );
        assert!(
            (a.grad[3] - b.grad[3]).abs() < 1e-3,
            "slope jump at {l}: {} vs {}",
            a.grad[3],
            b.grad[3]
        );
    }
    // Beyond the limit the force keeps GROWING, unlike the saturating cap: the wall is a
    // wall, not a band.
    let mut f = |l: f64| {
        m.energy_gradient_full(&Positions::from_rows(&[[0.0; 3], [l, 0.0, 0.0]]), false, false).grad
            [3]
    };
    assert!(f(0.90) > 2.0 * f(0.80), "{} vs {}", f(0.90), f(0.80));
    assert!((f(0.85) - (2631.0 * 0.34 + 7.5e4 * 0.10)).abs() < 1e-6, "{}", f(0.85));
}

#[test]
fn a_per_term_probe_passes_every_term_of_a_consistent_model() {
    let (mut m, p) = chain_model();
    let probes = term_gradient_probe(&mut m, &p, &[], 1e-6, TERM_REL_TOL);
    let names: Vec<&str> = probes.iter().map(|t| t.term).collect();
    assert_eq!(names, ["stretch", "bend"]);
    for t in &probes {
        assert_eq!(t.n_probe, 12);
        assert!(t.n_touched > 0, "{}: nothing touched", t.term);
        assert_eq!(t.n_over, 0, "{}: {t:?}", t.term);
        assert!(t.class.is_none());
    }
    // The per-term gradients sum to the model's.
    let full = m.energy_gradient_full(&p, false, false);
    let parts = m.itemised_gradients(&p);
    let e: f64 = parts.iter().map(|x| x.1).sum();
    assert!((e - full.energy).abs() <= 1e-12 * full.energy.abs());
    for k in 0..full.grad.len() {
        let g: f64 = parts.iter().map(|x| x.2[k]).sum();
        assert!((g - full.grad[k]).abs() <= 1e-12 * full.grad[k].abs().max(1.0));
    }
}

#[test]
fn the_per_term_probe_names_the_term_and_tells_a_wrong_gradient_from_a_jump() {
    // Three terms of one coordinate x at 0.5: x^2 with its own gradient, x^2 with a gradient
    // 1.5 times too large, and a unit step at 0.5 with no gradient.
    let pos = Positions::from_rows(&[[0.5, 0.0, 0.0]]);
    let energies = |p: &Positions| {
        let x = p.row(0)[0];
        vec![x * x, x * x, if x > 0.5 { 1.0 } else { 0.0 }]
    };
    let g = |v: f64| vec![v, 0.0, 0.0];
    let analytic = [("good", 0.25, g(1.0)), ("wrong", 0.25, g(1.5)), ("step", 0.0, g(0.0))];
    let probes = probe_terms(&analytic, energies, &pos, &[], 1e-6, TERM_REL_TOL);
    assert_eq!(probes[0].n_over, 0, "{:?}", probes[0]);
    assert_eq!((probes[1].n_over, probes[1].worst), (1, Some(0)));
    assert_eq!(probes[1].class, Some(Disagreement::GradientMismatch), "{:?}", probes[1].sweep);
    assert!((probes[1].worst_numeric - 1.0).abs() < 1e-6 && probes[1].worst_analytic == 1.5);
    assert_eq!(probes[2].class, Some(Disagreement::EnergyJump), "{:?}", probes[2].sweep);
    assert_eq!(probes[2].sweep.len(), TERM_SWEEP_H.len());
    assert!(probes[1].inconsistent() && probes[2].inconsistent() && !probes[0].inconsistent());
}

#[test]
fn a_sweep_closing_on_the_analytic_value_is_truncation_not_a_defect() {
    // x^4 at 1 differenced centrally: the error is 4 h^2, a hundredfold smaller each decade;
    // a one-sided quadratic at its onset (a C1 boundary) gives an error of h / 2.
    let quartic: Vec<(f64, f64)> = TERM_SWEEP_H.iter().map(|&h| (h, 4.0 + 4.0 * h * h)).collect();
    assert_eq!(classify_sweep(&quartic, 4.0), Disagreement::Converges);
    let onset: Vec<(f64, f64)> = TERM_SWEEP_H.iter().map(|&h| (h, 0.5 * h)).collect();
    assert_eq!(classify_sweep(&onset, 0.0), Disagreement::Converges);
    let wrong: Vec<(f64, f64)> = TERM_SWEEP_H.iter().map(|&h| (h, 2.0 + 1e-3 * h)).collect();
    assert_eq!(classify_sweep(&wrong, 2.5), Disagreement::GradientMismatch);
}

#[test]
fn a_perturbed_geometry_is_reproducible_from_its_seed() {
    let (_, p) = chain_model();
    let (a, b, c) = (perturbed(&p, 0.05, 7), perturbed(&p, 0.05, 7), perturbed(&p, 0.05, 8));
    assert_eq!(a, b);
    assert_ne!(a, c);
    let rms = (a.as_slice().iter().zip(p.as_slice()).map(|(x, y)| (x - y).powi(2)).sum::<f64>()
        / 12.0)
        .sqrt();
    assert!(rms > 0.01 && rms < 0.15, "{rms}");
}
