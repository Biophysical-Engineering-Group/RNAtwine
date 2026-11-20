use super::*;
use crate::geom::Positions;
use crate::io::pyfurnace_json::MotifCell;
use crate::linalg::rigid_fit;

/// Deterministic standard normals (xorshift + Box-Muller), so a scattered stack is the same
/// on every run.
fn normals(seed: u64, n: usize) -> Vec<f64> {
    let mut s = seed | 1;
    let mut u = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        ((s >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| {
            let (a, b) = (u(), u());
            (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos()
        })
        .collect()
}

/// An `n`-bp ideal duplex as one strand of `2n` nucleotides folded into a hairpin-free
/// layout: strand A is `0..n` (5'->3' up the axis), strand B is `n..2n` (5'->3' down it), so
/// pair `k` is `(k, 2n - 1 - k)` and both strands are covalent runs.
fn duplex_sites(n: usize) -> (Vec<Vec3>, Vec<(usize, usize)>) {
    let (a, b) = ideal_duplex(n, HelixParams::default()).expect("n >= 1");
    let mut rows = vec![[0.0; 3]; 2 * n];
    for k in 0..n {
        rows[k] = a[k];
        rows[2 * n - 1 - k] = b[k];
    }
    (rows, (0..n).map(|k| (k, 2 * n - 1 - k)).collect())
}

/// Two strands (`0..n`, `n..2n`), so only the break between them is not covalent.
fn linked_two(n: usize) -> Vec<bool> {
    (0..2 * n - 1).map(|i| i != n - 1).collect()
}

/// A configuration on `rows` (nm) with the orientations [`place_run`] gives an ideal pair.
fn conf_of(rows: &[Vec3], pairs: &[(usize, usize)]) -> Configuration {
    let mut a1 = vec![[1.0, 0.0, 0.0]; rows.len()];
    let mut a3 = vec![[0.0, 0.0, 1.0]; rows.len()];
    // Orientation only: force placement even though the duplex is already ideal.
    let placed = place_run_min(rows, pairs, HelixParams::default(), -1.0).expect("placed").0;
    for (g, _, u, w) in placed {
        a1[g] = u;
        a3[g] = w;
    }
    Configuration {
        com: Positions::from_rows(
            &rows.iter().map(|&x| scale(x, 1.0 / OXU_TO_NM)).collect::<Vec<_>>(),
        ),
        a1: Positions::from_rows(&a1),
        a3: Positions::from_rows(&a3),
        box_size: [100.0; 3],
        time: 0.0,
    }
}

fn rms_after_fit(a: &[Vec3], b: &[Vec3]) -> f64 {
    rigid_fit(a, b).2
}

#[test]
fn a_cww_run_is_two_or_more_stacked_canonical_pairs_and_g_u_counts() {
    // 0..6 / 6..12 as two strands: pairs (0,11) (1,10) (2,9) (3,8) (4,7) (5,6).
    let seq: Vec<char> = "GGAGUCGAUUCC".chars().collect();
    // pairs: G-C, G-C, A-U, G-U, U-A? index 4 is U, 7 is A; index 5 C, 6 G.
    let pairs: Vec<(usize, usize)> = (0..6).map(|k| (k, 11 - k)).collect();
    let linked = linked_two(6);
    let runs = cww_runs(&pairs, &seq, &linked, MIN_RUN_BP);
    assert_eq!(runs, vec![pairs.clone()], "G-U wobble (3, 8) keeps the run whole");

    // A non-canonical pair (G-A) splits the run; a lone pair is not a helix.
    let mut s2 = seq.clone();
    s2[8] = 'A'; // (3, 8) now G-A
    let runs2 = cww_runs(&pairs, &s2, &linked, MIN_RUN_BP);
    assert_eq!(runs2, vec![pairs[..3].to_vec(), pairs[4..].to_vec()]);
    s2[10] = 'A'; // (1, 10) G-A too: (0, 11) is left alone
    let runs3 = cww_runs(&pairs, &s2, &linked, MIN_RUN_BP);
    assert_eq!(runs3, vec![pairs[4..].to_vec()], "a one-pair run is no helix");

    // A strand break inside the run splits it.
    let mut l2 = linked.clone();
    l2[2] = false;
    let runs4 = cww_runs(&pairs, &seq, &l2, MIN_RUN_BP);
    assert_eq!(runs4, vec![pairs[..3].to_vec(), pairs[3..].to_vec()]);
}

#[test]
fn added_runs_are_the_annotated_runs_the_design_lacks_and_crossing_ones_are_pseudoknots() {
    // One strand of 40: a design stem (0..5)/(15..20) and a stem (20..25)/(35..40).
    let n = 40;
    let mut seq = vec!['A'; n];
    let design: Vec<(usize, usize)> =
        (0..5).map(|k| (k, 19 - k)).chain((0..5).map(|k| (20 + k, 39 - k))).collect();
    for &(i, j) in &design {
        seq[i] = 'G';
        seq[j] = 'C';
    }
    // A pseudoknot: loop 7..9 of the first hairpin with loop 27..29 of the second (crosses).
    let pk: Vec<(usize, usize)> = (0..3).map(|k| (7 + k, 29 - k)).collect();
    // A nested pair run the design forgot, inside the first hairpin's loop: (10,13) (11,12)?
    // too close for a hairpin; use (5,14)/(6,13) instead, stacked on the stem's inner end.
    let nested: Vec<(usize, usize)> = vec![(5, 14), (6, 13)];
    for &(i, j) in pk.iter().chain(&nested) {
        seq[i] = 'C';
        seq[j] = 'G';
    }
    let linked = vec![true; n - 1];
    let mut annotated = design.clone();
    annotated.extend(&pk);
    annotated.extend(&nested);
    annotated.push((30, 33)); // a lone pair: no run
    let none: HashSet<usize> = HashSet::new();
    let added = added_runs(&design, &annotated, &none, &seq, &linked);
    let mut got: Vec<(Vec<(usize, usize)>, bool)> =
        added.iter().map(|a| (a.pairs.clone(), a.crossing)).collect();
    got.sort();
    assert_eq!(got, vec![(nested.clone(), false), (pk.clone(), true)]);

    // A declared kissing loop's nucleotides take part in no run: the template keeps them.
    let kl: HashSet<usize> = (27..30).collect();
    let added_kl = added_runs(&design, &annotated, &kl, &seq, &linked);
    assert_eq!(added_kl.len(), 1);
    assert_eq!(added_kl[0].pairs, nested);
    // A nucleotide the design already pairs is never re-paired.
    let clash = vec![(4, 30), (3, 31)];
    let mut ann2 = design.clone();
    ann2.extend(&clash);
    assert!(added_runs(&design, &ann2, &none, &seq, &linked).is_empty());
}

fn cell(
    sites: Vec<usize>,
    pairs: Vec<(usize, usize)>,
    measured: bool,
    autopairing: bool,
) -> MotifCell {
    MotifCell {
        row: 0,
        col: 0,
        motif_type: "test".into(),
        autopairing,
        coords_nm: sites.iter().map(|&s| [s as f64, 0.0, 0.0]).collect(),
        sequence: sites.iter().map(|_| 'A').collect(),
        sites,
        pairs,
        n_missing_coords: 0,
        lock_coords: true,
        measured,
    }
}

#[test]
fn lock_nucleotides_in_a_run_are_caged_where_the_helix_is_placed_and_the_lock_stays_whole() {
    let mut e = Export {
        version: "test".into(),
        cells: vec![
            // A drawn stem cell (autopairing on) is no lock: left as read.
            cell(vec![0, 1, 2, 3], vec![(0, 3)], false, true),
            // A drawn motif cell (autopairing off) is caged: it is a lock.
            cell(vec![4, 5, 6, 7], vec![(0, 3), (1, 2)], false, false),
            // Carried import locks (the last n_carried cells).
            cell(vec![8, 9, 10, 11, 12], vec![(0, 4), (1, 3)], true, false),
            cell(vec![13, 14, 15], vec![(0, 2)], true, false),
        ],
        n_carried: 2,
        n_nt: 16,
        n_sequence_verified: 4,
        n_sequence_failed: 0,
        seats: Vec::new(),
        carried_nt: (0..16).collect(),
    };
    let before = e.clone();
    let helix: BTreeSet<usize> = [1, 5, 8, 12, 14].into_iter().collect();
    let pos: Vec<Vec3> = (0..16).map(|g| [g as f64, 1.0, -2.0]).collect();
    let placed = place_lock_sites(&mut e, &helix, &pos);
    assert_eq!(placed, vec![5, 8, 12, 14], "the stem cell's nucleotide 1 is not a lock's");
    assert_eq!(e.cells.len(), 4, "no lock is dropped, however few of its sites lie off a helix");
    assert_eq!(e.n_carried, 2);
    assert_eq!(e.cells[0], before.cells[0]);
    for (c, b) in e.cells.iter().zip(&before.cells).skip(1) {
        assert_eq!((&c.sites, &c.pairs, &c.sequence), (&b.sites, &b.pairs, &b.sequence));
        for ((x, x0), g) in c.coords_nm.iter().zip(&b.coords_nm).zip(&c.sites) {
            let want = if helix.contains(g) { pos[*g] } else { *x0 };
            assert_eq!(*x, want, "nucleotide {g}");
        }
    }
}

#[test]
fn an_ideal_duplex_is_kept_as_read_wherever_it_sits() {
    let (rows, pairs) = duplex_sites(14);
    assert!(place_run(&rows, &pairs, HelixParams::default()).is_none());
    // Moved rigidly: still ideal.
    let r = crate::linalg::rot_a_to_b([0.0, 0.0, 1.0], [0.3, -0.5, 0.8]);
    let moved: Vec<Vec3> = rows.iter().map(|&x| add(mat_vec(&r, x), [3.0, -2.0, 7.5])).collect();
    assert!(place_run(&moved, &pairs, HelixParams::default()).is_none());
}

#[test]
fn site_scatter_is_removed_within_bounds_and_the_result_does_not_depend_on_it() {
    let n = 30;
    let (rows, pairs) = duplex_sites(n);
    let mut out: Vec<Vec<Vec3>> = Vec::new();
    for (k, &sd) in [0.03_f64, 0.06, 0.10].iter().enumerate() {
        let z = normals(0x2026_1106 + k as u64, 6 * n);
        let noisy: Vec<Vec3> = rows
            .iter()
            .enumerate()
            .map(|(i, &x)| add(x, scale([z[3 * i], z[3 * i + 1], z[3 * i + 2]], sd)))
            .collect();
        let (placed, fit) = place_run(&noisy, &pairs, HelixParams::default()).expect("scattered");
        let mut ideal = noisy.clone();
        let mut dmax = 0.0_f64;
        for (g, x, _, _) in &placed {
            dmax = dmax.max(norm(sub(*x, noisy[*g])));
            ideal[*g] = *x;
        }
        let rms = rms_after_fit(&ideal, &rows);
        println!("scatter {sd} nm: whole fit {fit:.4} nm, moved max {dmax:.4} nm, result vs clean duplex {rms:.4} nm");
        // The result is the clean duplex to a fraction of the scatter (one turn's average)...
        assert!(rms < 0.35 * sd, "scatter {sd}: result {rms} nm off the clean duplex");
        // ...and no site moves farther than the scatter could have put it.
        assert!(dmax < 5.0 * sd, "scatter {sd}: a site moved {dmax} nm");
        out.push(ideal);
    }
    // The three results agree with each other to the same bound.
    for k in 1..out.len() {
        assert!(rms_after_fit(&out[k], &out[0]) < 0.04);
    }
}

#[test]
fn a_bend_at_the_scale_of_a_turn_survives_idealization() {
    // 44 bp wrapped on an arc of 60 deg about the duplex's own axis, then scattered.
    let n = 44;
    let (rows, pairs) = duplex_sites(n);
    let len = HelixParams::default().rise * (n - 1) as f64;
    let th = 60.0_f64.to_radians();
    let r = len / th;
    // The axis (z, through the origin) wrapped onto a circle of radius r in the x-z plane,
    // keeping arc length: the map `arc_seed` in the axis-bend tests uses.
    let bent: Vec<Vec3> = rows
        .iter()
        .map(|&x| {
            let phi = x[2] / r;
            [r - (r - x[0]) * phi.cos(), x[1], (r - x[0]) * phi.sin()]
        })
        .collect();
    let z = normals(0x0b0e, 6 * n);
    let noisy: Vec<Vec3> = bent
        .iter()
        .enumerate()
        .map(|(i, &x)| add(x, scale([z[3 * i], z[3 * i + 1], z[3 * i + 2]], 0.05)))
        .collect();
    let (placed, _) =
        place_run(&noisy, &pairs, HelixParams::default()).expect("bent and scattered");
    let mut ideal = noisy.clone();
    for (g, x, _, _) in &placed {
        ideal[*g] = *x;
    }
    // Turn of the fitted axis between two 8-bp pieces a window or more from either end, where
    // every pair is placed by a full set of windows: the bend there is kept. Within half a
    // window of an end a pair is placed by fewer windows and the bend is straightened, which
    // is the rule's resolution (one turn), reported here.
    let axis = |p: &[Vec3], lo: usize| {
        let sub_pairs: Vec<(usize, usize)> = pairs[lo..lo + 8].to_vec();
        let (rot, _, _) = fit_run(p, &sub_pairs, HelixParams::default(), false).expect("fit");
        [rot[0][2], rot[1][2], rot[2][2]]
    };
    let turn = |p: &[Vec3], a: usize, b: usize| {
        dot(axis(p, a), axis(p, b)).clamp(-1.0, 1.0).acos().to_degrees()
    };
    let (inner0, inner1) =
        (turn(&bent, WINDOW_BP, n - WINDOW_BP - 8), turn(&ideal, WINDOW_BP, n - WINDOW_BP - 8));
    let (end0, end1) = (turn(&bent, 0, n - 8), turn(&ideal, 0, n - 8));
    println!("arc turn: interior drawn {inner0:.2} deg, idealized {inner1:.2} deg; end to end {end0:.2} -> {end1:.2} deg");
    assert!(
        (inner1 - inner0).abs() < 1.0,
        "the arc's interior turn moved from {inner0} to {inner1} deg"
    );
    assert!(
        end0 - end1 < 0.15 * end0,
        "the ends lost more than half a window each: {end0} -> {end1} deg"
    );
}

#[test]
fn pairs_are_oriented_as_drawn_and_the_import_annotator_reads_them_back() {
    let n = 12;
    let (rows, pairs) = duplex_sites(n);
    let conf = conf_of(&rows, &pairs);
    for &(i, j) in &pairs {
        let (pi, pj) = (rows[i], rows[j]);
        let (a1, a3) = (conf.a1.row(i), conf.a3.row(i));
        assert!((norm(a1) - 1.0).abs() < 1e-12 && (norm(a3) - 1.0).abs() < 1e-12);
        assert!(dot(a1, a3).abs() < 1e-12, "a3 is perpendicular to a1");
        assert!(dot(a1, sub(pj, pi)) > 0.99 * norm(sub(pj, pi)), "a1 points at the partner");
        assert!(a3[2] < -0.9, "strand A's a3 runs down the axis, as pyFuRNAce draws it");
        assert!(conf.a3.row(j)[2] > 0.9);
    }
    let seq: Vec<char> = (0..2 * n).map(|i| if i < n { 'G' } else { 'C' }).collect();
    let linked = linked_two(n);
    let got = annotate(&conf, &seq, &linked, &vec![true; 2 * n]);
    let mut want = pairs.clone();
    want.sort_unstable();
    assert_eq!(got, want, "frame_pairs reads every ideal pair back");
    let none = annotate(&conf, &seq, &linked, &vec![false; 2 * n]);
    assert!(none.is_empty(), "nothing is read where nothing is imported");
}

#[test]
fn a_design_with_nothing_imported_is_left_bit_for_bit() {
    let n = 10;
    let (rows, pairs) = duplex_sites(n);
    // Scatter it: a drawn design is not ideal-checked, it is skipped.
    let z = normals(7, 6 * n);
    let noisy: Vec<Vec3> = rows
        .iter()
        .enumerate()
        .map(|(i, &x)| add(x, scale([z[3 * i], z[3 * i + 1], z[3 * i + 2]], 0.05)))
        .collect();
    let mut conf = conf_of(&noisy, &pairs);
    let before = (conf.com.clone(), conf.a1.clone(), conf.a3.clone());
    let mut p = pairs.clone();
    let seq: Vec<char> = (0..2 * n).map(|i| if i < n { 'G' } else { 'C' }).collect();
    let imported = imported_nucleotides(2 * n, false, None);
    assert!(imported.iter().all(|&x| !x));
    let rep = apply(&mut conf, &mut p, None, &HashSet::new(), &seq, &linked_two(n), &imported);
    assert_eq!(rep, IdealizeReport::default());
    assert_eq!(rep.line(), None);
    assert_eq!(p, pairs);
    assert_eq!(conf.com.as_slice(), before.0.as_slice());
    assert_eq!(conf.a1.as_slice(), before.1.as_slice());
    assert_eq!(conf.a3.as_slice(), before.2.as_slice());
}

#[test]
fn an_imported_design_is_idealized_and_its_annotated_pseudoknot_joins_the_pairs() {
    // Two 6-bp hairpins on one strand whose loops pair 3 bp (a pseudoknot the design lacks).
    let n = 10;
    let (rows, pairs) = duplex_sites(n);
    let z = normals(11, 6 * n);
    let noisy: Vec<Vec3> = rows
        .iter()
        .enumerate()
        .map(|(i, &x)| add(x, scale([z[3 * i], z[3 * i + 1], z[3 * i + 2]], 0.04)))
        .collect();
    let mut conf = conf_of(&noisy, &pairs);
    // Declare only pairs 0..6 of the duplex: the annotator finds (6..10) as an added nested run.
    let mut p: Vec<(usize, usize)> = pairs[..6].to_vec();
    let seq: Vec<char> = (0..2 * n).map(|i| if i < n { 'G' } else { 'C' }).collect();
    let imported = imported_nucleotides(2 * n, true, None);
    let rep = apply(&mut conf, &mut p, None, &HashSet::new(), &seq, &linked_two(n), &imported);
    assert_eq!(rep.imported_nt, 2 * n);
    assert_eq!(rep.added.len(), 1);
    assert_eq!(rep.added[0].pairs, pairs[6..].to_vec());
    assert!(!rep.added[0].crossing);
    assert_eq!(rep.runs, 2);
    assert_eq!(rep.runs_idealized, 2);
    assert_eq!(rep.nt_moved, 2 * n);
    assert_eq!(p.len(), n, "the added run joins the design's pairs");
    assert!(rep.moved_max_nm < 0.25, "moved {} nm", rep.moved_max_nm);
    assert_eq!(rep.junction_kept, (6..14).collect::<Vec<_>>());
    assert!(rep.line().expect("imported").contains("1 added by the annotator (0 crossing"));
}
