use super::*;

use crate::model::helixfit::{ideal_duplex, HelixParams};
use crate::solve::Term;

const N_BP: usize = 15;

/// Two ideal A-form helices of `N_BP` pairs, 2.2 nm apart along `x`, with one strand that runs
/// along helix 0's strand A up to pair `xo` and crosses to helix 1's strand B there: indices
/// `xo` and `xo + 1` are the crossover step. Returns the positions, each helix's pairs along its
/// axis, and the covalent steps (the crossover and each strand's own). `bend_deg` turns helix
/// 0's pairs past `at` about the `y` axis through pair `at`, toward helix 1 when positive.
type TwoHelices = (Positions, Vec<Vec<(usize, usize)>>, std::collections::HashSet<(usize, usize)>);

fn two_helices(xo: usize, bend_deg: f64, at: usize) -> TwoHelices {
    let (a, b) = ideal_duplex(N_BP, HelixParams::default()).expect("ideal duplex");
    let site = |h: usize, s: usize, k: usize| -> Vec3 {
        let v = if s == 0 { a[k] } else { b[k] };
        [v[0] + 2.2 * h as f64, v[1], v[2]]
    };
    // Strands as (helix, strand, pairs in order); the first crosses at `xo`.
    let mut strands: Vec<Vec<(usize, usize, usize)>> = vec![
        (0..=xo).map(|k| (0, 0, k)).chain((xo..N_BP).map(|k| (1, 1, k))).collect(),
        (0..xo).map(|k| (1, 1, k)).collect(),
        (xo + 1..N_BP).map(|k| (0, 0, k)).collect(),
    ];
    strands.push((0..N_BP).map(|k| (0, 1, k)).collect());
    strands.push((0..N_BP).map(|k| (1, 0, k)).collect());
    let mut idx = std::collections::HashMap::new();
    let mut rows = Vec::new();
    let mut bonded = std::collections::HashSet::new();
    for st in &strands {
        for (m, &(h, s, k)) in st.iter().enumerate() {
            idx.insert((h, s, k), rows.len());
            if m > 0 {
                bonded.insert((rows.len() - 1, rows.len()));
            }
            rows.push(site(h, s, k));
        }
    }
    let runs: Vec<Vec<(usize, usize)>> =
        (0..2).map(|h| (0..N_BP).map(|k| (idx[&(h, 0, k)], idx[&(h, 1, k)])).collect()).collect();
    let pivot = scale(add(rows[runs[0][at].0], rows[runs[0][at].1]), 0.5);
    let (sn, cs) = bend_deg.to_radians().sin_cos();
    for k in at + 1..N_BP {
        for i in [runs[0][k].0, runs[0][k].1] {
            let d = sub(rows[i], pivot);
            rows[i] = add(pivot, [cs * d[0] + sn * d[2], d[1], -sn * d[0] + cs * d[2]]);
        }
    }
    (Positions::from_rows(&rows), runs, bonded)
}

/// The record on helix `ra` at its pair `k`, toward helix `rb`'s pair `k`.
fn record(runs: &[Vec<(usize, usize)>], ra: usize, rb: usize, k: usize) -> XoBendRecord {
    let mut pairs = [(0, 0); N_PAIRS];
    pairs.copy_from_slice(&runs[ra][k - LEV..=k + LEV]);
    XoBendRecord { pairs, partner: runs[rb][k] }
}

#[test]
fn straight_parallel_helices_read_no_bend() {
    let (pos, runs, _) = two_helices(7, 0.0, 7);
    let t = XoBendTerm::new(vec![record(&runs, 0, 1, 7), record(&runs, 1, 0, 7)], 0.0, 1.0);
    for r in t.readings_deg(&pos) {
        assert!(r.abs() < 1e-6, "{r}");
    }
}

#[test]
fn a_bend_toward_the_partner_reads_positive_away_negative_and_grows_with_the_bend() {
    let read = |deg: f64| {
        let (pos, runs, _) = two_helices(7, deg, 7);
        XoBendTerm::new(vec![record(&runs, 0, 1, 7)], 0.0, 1.0).readings_deg(&pos)[0]
    };
    let r: Vec<f64> = [-10.0, -5.0, 5.0, 10.0].iter().map(|&d| read(d)).collect();
    assert!(r[0] < r[1] && r[1] < 0.0 && 0.0 < r[2] && r[2] < r[3], "{r:?}");
    // A sharp kink AT the crossover pair over-reads (the after-axis takes in the rung difference
    // across the kink); the rest is measured on this same reading.
    for (&d, &x) in [-10.0, -5.0, 5.0, 10.0].iter().zip(&r) {
        assert!(x / d > 1.0 && x / d < 2.5, "{d} deg read {x}");
    }
}

#[test]
fn the_gradient_is_the_derivative_of_the_energy() {
    let (pos, runs, _) = two_helices(7, 4.0, 7);
    let mut t = XoBendTerm::new(vec![record(&runs, 0, 1, 7)], -8.4, 1000.0);
    let n = pos.len();
    let mut g = vec![0.0; 3 * n];
    let e0 = t.energy_gradient(&pos, &mut g);
    assert!(e0 > 0.0);
    let h = 1e-5;
    let mut checked = 0;
    for i in [runs[0][3].0, runs[0][7].1, runs[0][11].0, runs[1][7].0] {
        for c in 0..3 {
            let mut rows: Vec<Vec3> = pos.rows().collect();
            rows[i][c] += h;
            let ep = t.energy_gradient(&Positions::from_rows(&rows), &mut vec![0.0; 3 * n]);
            rows[i][c] -= 2.0 * h;
            let em = t.energy_gradient(&Positions::from_rows(&rows), &mut vec![0.0; 3 * n]);
            let fd = (ep - em) / (2.0 * h);
            assert!(
                (fd - g[3 * i + c]).abs() < 1e-4 * (1.0 + fd.abs()),
                "{i}/{c}: {fd} vs {}",
                g[3 * i + c]
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 12);
}

#[test]
fn every_crossover_step_gets_a_record_on_each_helix() {
    let (pos, runs, bonded) = two_helices(7, 0.0, 7);
    let recs = records(&runs, &bonded, pos.len());
    assert_eq!(recs, vec![record(&runs, 0, 1, 7), record(&runs, 1, 0, 7)]);
}

#[test]
fn a_crossover_too_near_a_helix_end_or_not_bonded_gets_none() {
    // Within LEV pairs of the end: no window of LEV pairs on both sides.
    let (pos, runs, bonded) = two_helices(LEV - 1, 0.0, 7);
    assert!(records(&runs, &bonded, pos.len()).is_empty());
    // Sequence-adjacent but not covalently joined: not a crossover.
    let (pos, runs, mut bonded) = two_helices(7, 0.0, 7);
    let step = (runs[0][7].0, runs[0][7].0 + 1);
    assert!(bonded.remove(&step), "the crossover step is {step:?}");
    assert!(records(&runs, &bonded, pos.len()).is_empty());
}
