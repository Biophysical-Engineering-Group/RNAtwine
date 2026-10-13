use super::*;

/// Two hairpins: stems 0..=9 with 30..=39 around loop 10..=29, and 100..=109 with 130..=139
/// around loop 110..=129; the loop's halves are 15..=20 and 117..=122.
type Pairs = Vec<(usize, usize)>;

fn hairpins() -> (KissingLoop, Pairs, Vec<Pairs>) {
    let stem = |a: usize, b: usize| (0..10).map(|k| (a + k, b - k)).collect::<Vec<_>>();
    let (s1, s2) = (stem(0, 39), stem(100, 139));
    let pairs: Vec<(usize, usize)> = s1.iter().chain(&s2).copied().collect();
    let kl = KissingLoop::from_ranges("1", (15, 20), (117, 122), -7.0, 1.0);
    (kl, pairs, vec![s1, s2])
}

#[test]
fn each_side_is_a_half_with_its_stem_and_the_loop_between() {
    let (kl, pairs, segments) = hairpins();
    let (a, b) = sides(&kl, &pairs, &segments, 140).expect("apart");
    // half 15..=20, the stem 0..=9 / 30..=39, and the loop from the stem's last pair (9, 30)
    for i in (0..=9).chain(15..=20).chain(30..=39) {
        assert!(a.contains(&i), "{i} on side a");
    }
    assert!(b.contains(&100) && b.contains(&139) && b.contains(&120));
    assert!(a.is_disjoint(&b));
}

#[test]
fn halves_on_one_helix_cannot_be_told_apart() {
    // One helix: the "halves" pair as blocks of it, each flanked by the same stems.
    let stem: Vec<(usize, usize)> =
        (0..10).map(|k| (k, 49 - k)).chain((16..24).map(|k| (k, 49 - k))).collect();
    let kl = KissingLoop::from_ranges("1", (10, 15), (34, 39), -7.0, 1.0);
    let why = sides(&kl, &stem, std::slice::from_ref(&stem), 50).unwrap_err();
    assert!(why.contains("share"), "{why}");
}
