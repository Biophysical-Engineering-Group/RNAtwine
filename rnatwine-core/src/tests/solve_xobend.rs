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

/// [`two_helices`] with pair 1 of helix 0's record at pair 7 moved so its rung lies `s` nm
/// along the helix axis (`z`) off the line between the rungs of pairs 0 and 2: the record's
/// first comb cross product is `-s (D x z)`, transverse to the axis, through zero and reversing
/// at `s = 0`, so the comb (the sum of three unit cross products) tilts one way, then the other.
fn collapsing_comb(s: f64) -> (Positions, XoBendRecord) {
    let (pos, runs, _) = two_helices(7, 4.0, 7);
    let rec = record(&runs, 0, 1, 7);
    let rung = |k: usize| sub(pos.row(rec.pairs[k].1), pos.row(rec.pairs[k].0));
    let (r0, r2) = (rung(0), rung(2));
    let d = sub(r2, r0);
    let r1 = add(add(r0, scale(d, 0.5)), scale([0.0, 0.0, 1.0], s));
    let mut rows: Vec<Vec3> = pos.rows().collect();
    rows[rec.pairs[1].1] = add(rows[rec.pairs[1].0], r1);
    (Positions::from_rows(&rows), rec)
}

#[test]
fn a_record_whose_comb_cross_product_vanishes_is_priced_at_its_worst_case_and_does_not_jump() {
    // The cross product reverses through zero, and its unit vector with it: unweighted, the
    // reading and the energy jump at s = 0 (the 24-tile tube's record at 3e-11 nm^2).
    let energy = |s: f64| {
        let (pos, rec) = collapsing_comb(s);
        let mut t = XoBendTerm::new(vec![rec], -8.4, 1000.0);
        t.energy_gradient(&pos, &mut vec![0.0; 3 * pos.len()])
    };
    let read = |s: f64| {
        let (pos, rec) = collapsing_comb(s);
        let (x, _) = XoBendTerm::local(&pos, &rec);
        reading_weighted(&x)
    };
    let (ra, wa) = read(-1e-5);
    let (rb, wb) = read(1e-5);
    assert!((ra - rb).abs() > 0.05, "the reading itself jumps: {ra} to {rb}");
    assert_eq!((wa, wb), (0.0, 0.0));
    let e_max = XoBendTerm::new(Vec::new(), -8.4, 1000.0).e_max();
    assert_eq!((energy(-1e-5), energy(1e-5)), (e_max, e_max), "a barrier, not an escape");
    // Continuous across the taper: no step between neighbours larger than the band allows.
    // The band spans s = 1.3e-4 to 0.016 nm here, the energy ~60 pN nm at its top and the
    // worst case 5,409 at its foot: steps of 1e-4 nm move it by at most the smoothstep's slope
    // across that, about 1.5 x 5,409 x 1e-4 / 0.0159 = 51.
    let mut last = energy(-0.03);
    for k in 1..=600 {
        let s = -0.03 + 0.06 * f64::from(k) / 600.0;
        let e = energy(s);
        assert!(e <= e_max, "s = {s}: {e} above the worst case");
        assert!((e - last).abs() < 0.015 * e_max, "a jump at s = {s}: {last} to {e}");
        last = e;
    }
    // Inside the band the gradient is the weighted energy's derivative.
    let (pos, rec) = collapsing_comb(0.008);
    let (x, _) = XoBendTerm::local(&pos, &rec);
    let w = reading_weighted(&x).1;
    assert!(w > 0.0 && w < 1.0, "in the band: {w}");
    let mut t = XoBendTerm::new(vec![rec], -8.4, 1000.0);
    let n = pos.len();
    let mut g = vec![0.0; 3 * n];
    t.energy_gradient(&pos, &mut g);
    let h = 1e-5;
    for i in 0..n {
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
        }
    }
}

#[test]
fn drawn_and_bent_records_carry_full_weight() {
    for bend in [0.0, 4.0, -10.0] {
        let (pos, runs, _) = two_helices(7, bend, 7);
        for (ra, rb) in [(0, 1), (1, 0)] {
            let (x, _) = XoBendTerm::local(&pos, &record(&runs, ra, rb, 7));
            assert_eq!(reading_weighted(&x).1, 1.0, "bend {bend}, helix {ra}");
        }
    }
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

/// The record's energy as the term priced it before its gradient was exact: from
/// [`reading_weighted`], faded toward the worst case.
fn energy_from_reading(t: &XoBendTerm, x: &[Vec3]) -> f64 {
    let (rd, w) = reading_weighted(x);
    if w == 0.0 {
        return t.e_max();
    }
    let d = rd - t.rest;
    if w == 1.0 {
        0.5 * t.k * d * d
    } else {
        w * 0.5 * t.k * d * d + (1.0 - w) * t.e_max()
    }
}

#[test]
fn the_exact_gradient_matches_a_fine_central_difference_on_every_coordinate() {
    // Bent records (full weight) and a record inside the taper band; every one of the 60
    // coordinates against a central difference of the same energy at h = 1e-7 nm.
    let mut cases: Vec<(Positions, XoBendRecord)> = Vec::new();
    for bend in [4.0, -10.0, 25.0] {
        let (pos, runs, _) = two_helices(7, bend, 7);
        cases.push((pos.clone(), record(&runs, 0, 1, 7)));
        cases.push((pos, record(&runs, 1, 0, 7)));
    }
    cases.push(collapsing_comb(0.008));
    let mut in_band = 0;
    for (pos, rec) in cases {
        let t = XoBendTerm::new(vec![rec.clone()], -8.4, 1000.0);
        let (x, _) = XoBendTerm::local(&pos, &rec);
        let w = reading_weighted(&x).1;
        if w > 0.0 && w < 1.0 {
            in_band += 1;
        }
        let mut gx = [[0.0; 3]; 2 * N_PAIRS + 2];
        let e = t.record_gradient(&x, t.e_max(), &mut gx);
        assert_eq!(e.to_bits(), energy_from_reading(&t, &x).to_bits(), "the energy is unchanged");
        let h = 1e-7;
        let scale_g = gx.iter().flat_map(|v| v.iter()).fold(0.0_f64, |m, v| m.max(v.abs()));
        for s in 0..x.len() {
            for c in 0..3 {
                let mut xp = x;
                xp[s][c] += h;
                let mut xm = x;
                xm[s][c] -= h;
                let fd = (energy_from_reading(&t, &xp) - energy_from_reading(&t, &xm)) / (2.0 * h);
                assert!(
                    (fd - gx[s][c]).abs() <= 2e-6 * scale_g.max(1.0),
                    "point {s}/{c}: fd {fd} vs exact {} (w {w})",
                    gx[s][c]
                );
            }
        }
    }
    assert_eq!(in_band, 1);
}
