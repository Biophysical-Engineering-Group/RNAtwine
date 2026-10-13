use super::*;

/// An ideal right-handed duplex of `n` pairs, nm: strand 1 is `0..n`, pair `k` is
/// `(k, 2n - 1 - k)`.
fn duplex(n: usize) -> (Vec<Vec3>, Vec<(usize, usize)>) {
    let (rise, twist, groove, r) = (0.281_f64, 32.7_f64.to_radians(), 150_f64.to_radians(), 0.85);
    let mut rows = vec![[0.0; 3]; 2 * n];
    for k in 0..n {
        let (a, z) = (k as f64 * twist, k as f64 * rise);
        rows[k] = [r * a.cos(), r * a.sin(), z];
        rows[2 * n - 1 - k] = [r * (a + groove).cos(), r * (a + groove).sin(), z];
    }
    (rows, (0..n).map(|k| (k, 2 * n - 1 - k)).collect())
}

/// `rows` with every pair above `k` turned `deg` about `axis` through the pair `k`'s midpoint.
fn turned_above(rows: &[Vec3], n: usize, k: usize, axis: Vec3, deg: f64) -> Vec<Vec3> {
    let r = crate::solve::symmetry::rodrigues(axis, deg.to_radians());
    let (a, b) = (rows[k], rows[2 * n - 1 - k]);
    let c = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
    let mut out = rows.to_vec();
    for p in (k + 1)..n {
        for v in [p, 2 * n - 1 - p] {
            out[v] = crate::linalg::add(crate::linalg::mat_vec(&r, sub(rows[v], c)), c);
        }
    }
    out
}

#[test]
fn a_rigid_motion_kinks_nothing() {
    let (rows, stem) = duplex(12);
    // A unit axis (0.36^2 + 0.48^2 + 0.8^2 = 1): `rodrigues` does not normalise.
    let r = crate::solve::symmetry::rodrigues([0.36, -0.48, 0.8], 1.1);
    let moved: Vec<Vec3> = rows
        .iter()
        .map(|&p| crate::linalg::add(crate::linalg::mat_vec(&r, p), [4.0, 1.0, -2.0]))
        .collect();
    let k = stem_kinks_deg(&Positions::from_rows(&rows), &Positions::from_rows(&moved), &stem);
    assert_eq!(k.len(), 10);
    assert!(k.iter().all(|&x| x < 1e-5), "{k:?}");
}

#[test]
fn a_kink_at_one_pair_reads_there_and_nowhere_far_from_it() {
    let n = 12;
    let (rows, stem) = duplex(n);
    let bent = turned_above(&rows, n, 5, [1.0, 0.0, 0.0], 40.0);
    let k = stem_kinks_deg(&Positions::from_rows(&rows), &Positions::from_rows(&bent), &stem);
    let (at, max) =
        k.iter().enumerate().fold((0, 0.0), |b, (i, &x)| if x > b.1 { (i + 1, x) } else { b });
    assert!((5..=6).contains(&at), "the kink sits at pair {at}: {k:?}");
    assert!(max > 25.0 && max < 45.0, "{max}");
    for (i, &x) in k.iter().enumerate() {
        if !(4..=7).contains(&(i + 1)) {
            assert!(x < 1e-6, "pair {} reads {x}", i + 1);
        }
    }
}

#[test]
fn a_change_of_twist_alone_is_not_a_kink() {
    let n = 12;
    let (rows, stem) = duplex(n);
    let wound = turned_above(&rows, n, 5, [0.0, 0.0, 1.0], 25.0);
    // The one step spanning the change is fitted between the two twists, which leaves a few
    // degrees of swing there (5.4 at 25 deg of twist); a kink of the same turn reads 27-43.
    let k = max_stem_kink_deg(&Positions::from_rows(&rows), &Positions::from_rows(&wound), &stem);
    assert!(k < 8.0, "{k}");
}

#[test]
fn base_keys_strip_copy_markers() {
    assert_eq!(base_key("3#2"), "3");
    assert_eq!(base_key("1#0->1#1"), "1->1");
    assert_eq!(base_key("xA#4->x1#0"), "xA->x1");
    assert_eq!(base_key("5"), "5");
}

#[test]
fn symmetric_groups_gather_every_copy_and_per_copy_groups_do_not() {
    let loops: Vec<(String, bool)> =
        [("2#0", false), ("1#0->1#1", true), ("2#1", false), ("1#1->1#0", true)]
            .iter()
            .map(|&(k, j)| (k.to_string(), j))
            .collect();
    let g = groups(&loops, true);
    assert_eq!(g.len(), 2);
    assert_eq!(
        g[0],
        LoopGroup { key: "2".into(), members: vec!["2#0".into(), "2#1".into()], join: false }
    );
    assert_eq!(g[1].members, vec!["1#0->1#1".to_string(), "1#1->1#0".to_string()]);
    assert!(g[1].join);
    assert_eq!(groups(&loops, false).len(), 4);
}

#[test]
fn a_loop_breaks_when_its_release_beats_its_free_energy_and_the_largest_margin_goes_first() {
    let c =
        |group, open, release_pn_nm, dg_pn_nm| Candidate { group, open, release_pn_nm, dg_pn_nm };
    assert_eq!(decide(&[c(0, false, 40.0, 59.1), c(1, false, 50.0, 59.1)]), None);
    let best = decide(&[c(0, false, 70.0, 59.1), c(1, false, 90.0, 59.1), c(2, false, 80.0, 41.7)]);
    assert_eq!(best.map(|b| b.group), Some(2), "margin 38.3 beats 30.9");
    // An open loop closes again when closing costs less than it binds.
    let re = decide(&[c(0, true, 20.0, 59.1)]).expect("closes");
    assert!(re.open && (re.margin() - 39.1).abs() < 1e-9);
    assert_eq!(decide(&[c(0, true, 80.0, 59.1)]), None, "still too strained to close");
}
