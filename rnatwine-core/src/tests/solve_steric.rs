use super::*;

use crate::analysis::report::{clashes_with, MIN_CHAIN_SEP};

/// A synthetic cloud: a jittered helix-like chain of `n` beads folded back on itself so that far
/// indices come close, and a pair list over part of it.
fn cloud(n: usize, seed: u64) -> (Positions, Vec<(usize, usize)>) {
    let mut s = seed;
    let mut rnd = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 33) as f64) / f64::from(u32::MAX) - 0.5
    };
    let mut rows = Vec::with_capacity(n);
    for i in 0..n {
        let t = i as f64;
        let fold = if i < n / 2 { t } else { (n - i) as f64 };
        rows.push([
            0.33 * fold + 0.2 * rnd(),
            (0.6 * t).sin() * 0.5 + 0.2 * rnd(),
            if i < n / 2 { 0.0 } else { 0.3 } + 0.2 * rnd(),
        ]);
    }
    let pairs: Vec<(usize, usize)> = (0..n / 4).map(|k| (k, n - 1 - k)).collect();
    (Positions::from_rows(&rows), pairs)
}

#[test]
fn the_rule_counts_exactly_the_pairs_the_report_clash_finder_returns() {
    for seed in 1..6 {
        let (pos, pairs) = cloud(120, seed);
        let t = StericTerm::new(pos.len(), &pairs, CONTACT_D0_NM, 6000.0);
        let want: Vec<(usize, usize)> =
            clashes_with(&pos, &pairs, MIN_CHAIN_SEP, 0.9).iter().map(|c| (c.i, c.j)).collect();
        let mut got: Vec<(usize, usize)> = crate::solve::neighbor::pairs_within(&pos, 0.9)
            .into_iter()
            .filter(|&(i, j)| t.counted(i, j))
            .collect();
        let mut want = want;
        want.sort_unstable();
        got.sort_unstable();
        assert_eq!(got, want, "seed {seed}");
        assert!(!want.is_empty(), "seed {seed}: the cloud must exercise the rule");
    }
}

#[test]
fn the_report_hard_line_sits_one_margin_below_the_onset() {
    assert!(
        (crate::analysis::report::CLASH_HARD_NM - (CONTACT_D0_NM - CONTACT_REPORT_MARGIN_NM)).abs()
            < 1e-15
    );
    const { assert!(crate::analysis::report::CLASH_HARD_NM < CONTACT_D0_NM) };
}

#[test]
fn the_contact_is_zero_beyond_its_onset_repels_below_it_and_matches_finite_differences() {
    // Two counted beads, 20 apart in index, unpaired.
    let mut rows = vec![[0.0; 3]; 30];
    for (i, r) in rows.iter_mut().enumerate() {
        *r = [0.6 * i as f64, 5.0, 0.0];
    }
    rows[0] = [0.0, 0.0, 0.0];
    rows[20] = [0.2, 0.05, -0.03];
    let pos = Positions::from_rows(&rows);
    let mut t = StericTerm::new(pos.len(), &[], CONTACT_D0_NM, 6000.0);
    let mut g = vec![0.0; 3 * pos.len()];
    let e = t.energy_gradient(&pos, &mut g);
    let d = norm(sub(pos.row(20), pos.row(0)));
    assert!(d < CONTACT_D0_NM);
    assert!((e - 0.5 * 6000.0 * (CONTACT_D0_NM - d).powi(2)).abs() < 1e-9, "{e}");
    let h = 1e-6;
    for k in 0..3 * pos.len() {
        let mut xp = pos.as_slice().to_vec();
        let mut xm = xp.clone();
        xp[k] += h;
        xm[k] -= h;
        let mut s = vec![0.0; 3 * pos.len()];
        let ep = StericTerm::new(pos.len(), &[], CONTACT_D0_NM, 6000.0)
            .energy_gradient(&Positions::from_flat(xp).unwrap(), &mut s);
        let mut s = vec![0.0; 3 * pos.len()];
        let em = StericTerm::new(pos.len(), &[], CONTACT_D0_NM, 6000.0)
            .energy_gradient(&Positions::from_flat(xm).unwrap(), &mut s);
        let fd = (ep - em) / (2.0 * h);
        assert!((fd - g[k]).abs() < 1e-4, "coord {k}: fd {fd} analytic {}", g[k]);
    }
    // At and beyond the onset: no energy, no gradient.
    let mut far = rows.clone();
    far[20] = [CONTACT_D0_NM, 0.0, 0.0];
    let mut t2 = StericTerm::new(30, &[], CONTACT_D0_NM, 6000.0);
    let mut g2 = vec![0.0; 90];
    assert_eq!(t2.energy_gradient(&Positions::from_rows(&far), &mut g2), 0.0);
    assert!(g2.iter().all(|x| *x == 0.0));
    // A pair within MIN_CHAIN_SEP, or beside a base pair, is never counted.
    let t3 = StericTerm::new(30, &[(1, 21)], CONTACT_D0_NM, 6000.0);
    assert!(!t3.counted(0, 20), "beside the pair 1-21");
    assert!(!t3.counted(3, 10), "within MIN_CHAIN_SEP");
    assert!(t3.counted(5, 25));
}

#[test]
fn the_verlet_cache_gives_a_fresh_searchs_energy_and_gradient_to_the_bit() {
    let (pos, pairs) = cloud(200, 7);
    let mut cached = StericTerm::new(pos.len(), &pairs, 0.45, 6000.0);
    let mut x = pos.as_slice().to_vec();
    let mut s = 11u64;
    for step in 0..40 {
        for v in &mut x {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *v += 0.01 * (((s >> 33) as f64) / f64::from(u32::MAX) - 0.5);
        }
        let p = Positions::from_flat(x.clone()).unwrap();
        let mut g1 = vec![0.0; x.len()];
        let mut g2 = vec![0.0; x.len()];
        let e1 = cached.energy_gradient(&p, &mut g1);
        let e2 = StericTerm::new(pos.len(), &pairs, 0.45, 6000.0).energy_gradient(&p, &mut g2);
        assert_eq!(e1.to_bits(), e2.to_bits(), "step {step}");
        assert!(g1.iter().zip(&g2).all(|(a, b)| a.to_bits() == b.to_bits()), "step {step}");
    }
    assert!(
        cached.n_rebuild < 40,
        "the list is reused between small moves: {} rebuilds",
        cached.n_rebuild
    );
}

#[test]
fn the_static_hard_clash_label_names_the_shared_line() {
    let want = format!("<{:.2} nm", crate::analysis::report::CLASH_HARD_NM);
    assert!(crate::analysis::report::HARD_CLASHES_METRIC.contains(&want), "{want}");
}
