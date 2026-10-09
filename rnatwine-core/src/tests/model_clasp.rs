use super::*;

/// A loop pairing `f0..f0+n` with `r0..r0+n` antiparallel.
fn kl(key: &str, f0: usize, r0: usize, n: usize) -> KissingLoop {
    KissingLoop {
        key: key.into(),
        pairs: (0..n).map(|k| (f0 + k, r0 + n - 1 - k)).collect(),
        energy_kcal: f64::NAN,
        d_e: 1.0,
        fwd_range: (f0, f0 + n - 1),
        rev_range: (r0, r0 + n - 1),
    }
}

/// `n` sites along x, 0.4 nm apart, except `far` which sit 5 nm off the axis: a loop with a
/// nucleotide in `far` is drawn open.
fn sites(n: usize, far: &[usize]) -> Positions {
    let rows: Vec<[f64; 3]> =
        (0..n).map(|i| [0.4 * i as f64, if far.contains(&i) { 5.0 } else { 0.0 }, 0.0]).collect();
    Positions::from_rows(&rows)
}

#[test]
fn a_clasp_is_a_loop_drawn_open_or_joined_and_never_one_left_open_on_purpose() {
    // Loops drawn 0.4 nm-per-step apart: pairs (10, 13) and (11, 12) are 1.2 and 0.4 nm,
    // under the 1.5 nm test, so "closed" is drawn closed; "open" pairs 20..22 with 40..42.
    let pos = sites(60, &[40, 41, 42]);
    let loops = vec![kl("closed", 10, 12, 2), kl("open", 20, 40, 3), kl("joined", 30, 32, 2)];
    let joined: HashSet<&str> = ["joined"].into_iter().collect();
    let keys = |got: Vec<&KissingLoop>| got.iter().map(|k| k.key.clone()).collect::<Vec<_>>();
    assert_eq!(keys(clasps(&loops, &pos, &joined, true, |_| false)), ["open", "joined"]);
    // Set to open by its role, a drawn-open loop closes nothing, and neither does a joined one.
    assert_eq!(keys(clasps(&loops, &pos, &joined, true, |k| k == "open")), ["joined"]);
    assert!(clasps(&loops, &pos, &HashSet::new(), true, |k| k == "open").is_empty());
}

#[test]
fn a_joined_loop_is_a_clasp_only_under_clasp_joins_however_it_is_drawn() {
    // "joined" drawn open, as a join's half is: without clasp_joins it is still no clasp.
    let pos = sites(60, &[40, 41, 42]);
    let loops = vec![kl("open", 20, 50, 3), kl("joined", 30, 40, 3)];
    let joined: HashSet<&str> = ["joined"].into_iter().collect();
    let keys = |got: Vec<&KissingLoop>| got.iter().map(|k| k.key.clone()).collect::<Vec<_>>();
    assert_eq!(keys(clasps(&loops, &pos, &joined, false, |_| false)), ["open"]);
    assert_eq!(keys(clasps(&loops, &pos, &joined, true, |_| false)), ["open", "joined"]);
}

#[test]
fn a_clasp_stem_is_the_stack_just_outside_each_half_of_the_loop() {
    // Stacks: 0 holds (2, 9), 1 holds (14, 19), 2 holds (30, 35) far from the loop.
    let segments = vec![vec![(2, 9)], vec![(14, 19)], vec![(30, 35)]];
    // Halves 4..=6 and 11..=12: 4 - 2 = 2 steps to nt 2 (stack 0); 12 + 2 = 14 (stack 1).
    let k = kl("c", 4, 11, 2);
    let k = KissingLoop { fwd_range: (4, 6), ..k };
    assert_eq!(stems(40, &segments, &[&k]), [true, true, false]);
    // Beyond the reach, nothing: halves 23..=25, four or more steps from any paired nucleotide.
    let lone = KissingLoop { fwd_range: (23, 25), rev_range: (23, 25), ..k };
    assert_eq!(stems(40, &segments, &[&lone]), [false, false, false]);
}

#[test]
fn weights_scale_only_records_on_a_clasp_stem_and_are_empty_otherwise() {
    let stems_ = [false, true, false, false];
    let bodies = [Some((0, 1)), Some((2, 3)), None, Some((1, 3))];
    assert_eq!(weights(&bodies, &stems_, 0.25), [0.25, 1.0, 1.0, 0.25]);
    // No clasp, scale 1, or no record at a stem: empty, so the arithmetic is untouched.
    assert!(weights(&bodies, &[false; 4], 0.25).is_empty());
    assert!(weights(&bodies, &stems_, 1.0).is_empty());
    assert!(weights(&[Some((2, 3))], &stems_, 0.25).is_empty());
}

#[test]
fn the_rule_does_not_depend_on_where_the_strand_is_numbered_from() {
    // A clasp and its stems, then the same structure circularly permuted: the old ends 59 and 0
    // joined and the strand broken between 50 and 51 instead, away from the clasp and its
    // stems, so every index moves by 9. The permuted stems are the permuted clasp's.
    let n = 60;
    let rot = |i: usize| (i + 9) % n;
    let pos = sites(n, &[40, 41, 42]);
    let segments = vec![vec![(16, 45)], vec![(24, 36)], vec![(5, 55)]];
    let loops = vec![kl("c", 20, 40, 3)];
    let got = stems(n, &segments, &clasps(&loops, &pos, &HashSet::new(), false, |_| false));
    let rows: Vec<[f64; 3]> = (0..n).map(|i| pos.row((i + n - 9) % n)).collect();
    let pos_r = Positions::from_rows(&rows);
    let seg_r: Vec<Vec<(usize, usize)>> =
        segments.iter().map(|sg| sg.iter().map(|&(i, j)| (rot(i), rot(j))).collect()).collect();
    let k_r = KissingLoop {
        pairs: loops[0].pairs.iter().map(|&(i, j)| (rot(i), rot(j))).collect(),
        fwd_range: (rot(20), rot(22)),
        rev_range: (rot(40), rot(42)),
        ..loops[0].clone()
    };
    let got_r = stems(n, &seg_r, &clasps(&[k_r], &pos_r, &HashSet::new(), false, |_| false));
    assert_eq!(got, got_r);
    assert_eq!(got, [true, true, false]);
}

#[test]
fn the_isomer_list_is_comma_separated_and_trimmed() {
    assert_eq!(isomer_keys(" 1, 5 ,,0_4"), ["1", "5", "0_4"]);
    assert!(isomer_keys("").is_empty());
}

/// An ideal-ish duplex of `n` pairs along z, `fwd[k]` pairing `rev[k]`.
fn loop_duplex(n: usize) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let (r, tw, rise) = (0.9_f64, 32.7_f64.to_radians(), 0.28);
    let at = |ph: f64, z: f64| [r * ph.cos() + 0.3, r * ph.sin() - 0.2, z + 1.0];
    let fwd = (0..n).map(|k| at(tw * k as f64, rise * k as f64)).collect();
    let rev = (0..n).map(|k| at(tw * k as f64 + 2.4, rise * k as f64 - 0.4)).collect();
    (fwd, rev)
}

#[test]
fn the_half_turn_keeps_the_duplex_shape_and_twice_is_the_start() {
    let (fwd, rev) = loop_duplex(6);
    let turned = half_turn(&fwd, &rev);
    let d = |a: [f64; 3], b: [f64; 3]| {
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    };
    // Rigid: every distance within the turned half is kept.
    for i in 0..6 {
        for j in 0..6 {
            assert!((d(rev[i], rev[j]) - d(turned[i], turned[j])).abs() < 1e-9);
        }
    }
    // It moved, and a second half-turn about the same axis puts it back.
    assert!(rev.iter().zip(&turned).any(|(a, b)| d(*a, *b) > 0.1));
    let back = half_turn(&fwd, &turned);
    assert!(rev.iter().zip(&back).all(|(a, b)| d(*a, *b) < 1e-6), "{back:?}");
    // Too short to define an axis: unchanged.
    assert_eq!(half_turn(&fwd[..2], &rev[..2]), rev[..2].to_vec());
}

#[test]
fn the_other_isomer_turns_each_clasp_hairpin_once_about_its_own_stem() {
    // Two hairpins, stack 0 (2, 17)..(5, 14) enclosing the half 7..=12 and stack 1
    // (26, 39)..(27, 38) enclosing the partner half 30..=35; nucleotides 18..=25 belong to
    // neither and stay put. A second loop through the same hairpin does not turn it twice.
    let rows: Vec<[f64; 3]> = (0..40)
        .map(|i| [0.3 * (i as f64).cos(), 0.3 * (i as f64).sin(), 0.25 * i as f64])
        .collect();
    let pos = Positions::from_rows(&rows);
    let segments = vec![vec![(2, 17), (3, 16), (4, 15), (5, 14)], vec![(26, 39), (27, 38)]];
    let k = kl("c", 7, 30, 6);
    let k = KissingLoop { fwd_range: (7, 12), rev_range: (30, 35), ..k };
    let twin = KissingLoop { key: "d".into(), ..k.clone() };
    let (turned, turns) = other_isomer_start(&pos, &segments, &[&k, &twin], 180.0);
    let got: Vec<_> = turns.iter().map(|t| (t.stack, t.first, t.last)).collect();
    assert_eq!(got, [(0, 2, 17), (1, 26, 39)], "{turns:?}");
    for i in 0..40 {
        let moved = (0..3).any(|c| (turned.row(i)[c] - pos.row(i)[c]).abs() > 1e-12);
        let inside = (2..=17).contains(&i) || (26..=39).contains(&i);
        assert!(inside || !moved, "nt {i} is outside both hairpins and moved");
    }
    assert!((8..=11).any(|i| (0..3).any(|c| (turned.row(i)[c] - pos.row(i)[c]).abs() > 1e-6)));
    // Turning 360 degrees is the start again.
    let (full, _) = other_isomer_start(&pos, &segments, &[&k], 360.0);
    assert!((0..40).all(|i| (0..3).all(|c| (full.row(i)[c] - pos.row(i)[c]).abs() < 1e-9)));
}

#[test]
fn the_isomer_list_is_edited_one_key_at_a_time_and_never_repeats_a_key() {
    assert_eq!(with_isomer("", "1", true), "1");
    assert_eq!(with_isomer("1", "5", true), "1, 5");
    assert_eq!(with_isomer("1, 5", "1", true), "5, 1", "re-naming moves it to the end, once");
    assert_eq!(with_isomer("1, 5, 1", "1", false), "5");
    assert_eq!(with_isomer("5", "5", false), "");
    assert_eq!(isomer_keys(&with_isomer(" 1 ,, 5 ", "7", true)), ["1", "5", "7"]);
}

#[test]
fn a_seam_is_at_a_clasp_stems_crossover_when_it_touches_the_stem_or_a_step_onto_it() {
    // Stack 0 (pairs 0-9 .. 3-6) is a clasp stem; stack 1 (20-29 .. 23-26) is not.
    let segments =
        vec![vec![(0, 9), (1, 8), (2, 7), (3, 6)], vec![(20, 29), (21, 28), (22, 27), (23, 26)]];
    let stems = vec![true, false];
    let bonded: HashSet<(usize, usize)> = [(9, 10), (19, 20)].into_iter().collect();
    let seams = [
        (3, 6, 4, 5),     // on the stem itself
        (10, 30, 11, 31), // one bonded step off the stem's nucleotide 9
        (18, 40, 19, 41), // one bonded step off stack 1, which is no stem
        (12, 32, 13, 33), // near nothing
    ];
    assert_eq!(
        seams_at_stems(&seams, &segments, &stems, &bonded, 50),
        vec![true, true, false, false]
    );
    // Without the covalent step, adjacency alone does not count.
    assert_eq!(seams_at_stems(&seams[1..2], &segments, &stems, &HashSet::new(), 50), vec![false]);
}
