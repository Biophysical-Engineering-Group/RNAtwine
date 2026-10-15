use super::*;
use crate::io::infer::LoopSource;

/// One strand: stems from `()`, the loop under test from `[` (5' half) and `]` (3' half).
fn case(db: &str) -> (Vec<usize>, InferredLoop, Vec<bool>) {
    let c: Vec<char> = db.chars().collect();
    let mut st = Vec::new();
    let mut stems = Vec::new();
    for (i, &x) in c.iter().enumerate() {
        match x {
            '(' => st.push(i),
            ')' => stems.push((st.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    let run = |b: char| {
        let v: Vec<usize> = (0..c.len()).filter(|&i| c[i] == b).collect();
        (v[0], v[v.len() - 1])
    };
    let l = InferredLoop { fwd: run('['), rev: run(']'), source: LoopSource::Frames };
    (partner_of(c.len(), &stems), l, vec![true; c.len() - 1])
}

fn verdict(db: &str, seq: &str) -> Verdict {
    let (p, l, linked) = case(db);
    let s: Vec<char> = if seq.is_empty() { vec!['N'; db.len()] } else { seq.chars().collect() };
    resolve(&l, &p, &s, &linked)
}

fn class(v: &Verdict) -> Option<KlClass> {
    match v {
        Verdict::Loop { class, .. } => Some(*class),
        Verdict::Released(_) => None,
    }
}

#[test]
fn two_nine_nt_hairpin_loops_make_a_180kl_and_two_seven_nt_a_120kl() {
    let v = verdict("((((..[[[[[[.))))....((((..]]]]]].))))", "");
    assert_eq!(
        v,
        Verdict::Loop {
            class: KlClass::Kl180,
            loop_: case("((((..[[[[[[.))))....((((..]]]]]].))))").1,
            how: Resolution::AsFound
        }
    );
    assert_eq!(class(&verdict("((([[[[[[[)))....(((]]]]]]])))", "")), Some(KlClass::Kl120));
}

#[test]
fn an_h_type_pseudoknot_has_the_same_six_pairs_and_is_released() {
    // A hairpin's loop pairing a strand between two helices: six crossing pairs, no KL context.
    let v = verdict("((((((..[[[[[[))))))..]]]]]]..((((....))))", "");
    assert!(
        matches!(&v, Verdict::Released(why) if why.contains("no kissing-loop context")),
        "{v:?}"
    );
}

#[test]
fn a_bkl_is_a_180kl_half_and_a_seven_nt_strand_between_same_direction_runs() {
    let bkl = "((((..[[[[[[.))))....((((((]]]]]].((((((....))))))))))))";
    assert_eq!(class(&verdict(bkl, "")), Some(KlClass::Bkl));
    // One pair and a bulge after the strand: ROAD's `))[[[[[[.))` does not match, nor does this.
    let short = "((((..[[[[[[.))))....((((((]]]]]].(.(((((....))))))))))))";
    assert_eq!(class(&verdict(short, "")), None);
}

#[test]
fn an_akl_is_two_nine_nt_strands_between_runs_of_four() {
    let akl = "((((.[[[[....((((....))))))))....((((.]]]]....((((....))))))))";
    assert_eq!(class(&verdict(akl, "")), Some(KlClass::Akl));
}

#[test]
fn a_closing_pair_the_input_under_reads_comes_back_when_its_bases_pair() {
    // The 5' loop reads 11 nt with the half at offset 3: one closing pair short of a 180KL.
    let db = "((((...[[[[[[..))))....((((..]]]]]].))))";
    let mut s: Vec<char> = vec!['N'; db.len()];
    (s[4], s[14]) = ('A', 'U');
    let v = verdict(db, &s.iter().collect::<String>());
    assert_eq!(class(&v), Some(KlClass::Kl180));
    assert!(
        matches!(&v, Verdict::Loop { how: Resolution::ClosingAdded(a), .. } if a == &vec![(4, 14)]),
        "{v:?}"
    );
    (s[4], s[14]) = ('A', 'A');
    assert_eq!(class(&verdict(db, &s.iter().collect::<String>())), None, "bases that cannot pair");
}

#[test]
fn a_loop_drawn_one_register_off_takes_the_context_register_unless_real_bases_say_no() {
    // Five pairs at offset 2 of each 9-nt loop, undetermined bases: moved to positions 3-8.
    let db = "((((..[[[[[..))))....((((..]]]]]..))))";
    let v = verdict(db, "");
    let Verdict::Loop { class: KlClass::Kl180, loop_, how: Resolution::Register } = v else {
        panic!("{v:?}")
    };
    assert_eq!((loop_.fwd, loop_.rev), ((6, 11), (27, 32)));
    // The same with a determined non-Watson-Crick pair in the new register: released.
    let mut s: Vec<char> = vec!['N'; db.len()];
    (s[11], s[27]) = ('G', 'G');
    assert_eq!(class(&verdict(db, &s.iter().collect::<String>())), None);
}

#[test]
fn a_half_reaching_a_strand_end_is_released() {
    let (p, l, mut linked) = case("((((..[[[[[[.))))....((((..]]]]]].))))");
    // Nucleotides 4 and 5, in the 5' half's loop, are not joined.
    linked[4] = false;
    let v = resolve(&l, &p, &['N'; 38], &linked);
    assert!(matches!(v, Verdict::Released(_)), "{v:?}");
}

/// A strand's stems from `()`, every nucleotide free that no stem holds, drawn on a line
/// 0.6 nm per nucleotide except where `at` places a run's nucleotides at a point.
fn drawn(
    db: &str,
    at: &[((usize, usize), [f64; 3])],
) -> (Vec<usize>, Vec<bool>, Vec<bool>, Vec<[f64; 3]>) {
    let c: Vec<char> = db.chars().collect();
    let (mut st, mut stems) = (Vec::new(), Vec::new());
    for (i, &x) in c.iter().enumerate() {
        match x {
            '(' => st.push(i),
            ')' => stems.push((st.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    let p = partner_of(c.len(), &stems);
    let free: Vec<bool> = p.iter().map(|&q| q == usize::MAX).collect();
    let mut site: Vec<[f64; 3]> = (0..c.len()).map(|i| [0.6 * i as f64, 0.0, 0.0]).collect();
    for &((a, b), x) in at {
        for s in &mut site[a..=b] {
            *s = x;
        }
    }
    (p, vec![true; c.len() - 1], free, site)
}

/// A 9-nt hairpin loop (its half at 6..=11) and, after it, a 7-nt strand between two
/// closing helices (its half at 37..=42), ROAD's `))[[[[[[.))`: a bKL's context, with no
/// pairs drawn.
const BKL_CONTEXT: &str = "((((.........))))....((((((((....)))).......))))";

#[test]
fn a_bkl_context_drawn_together_is_a_bkl_whatever_its_letters() {
    let db = BKL_CONTEXT;
    let (h, s) = ((6, 11), (37, 42));
    assert_eq!(&db[h.0 - 2..=h.1 + 1], ".........", "hairpin loop");
    assert_eq!(&db[s.0..=s.1 + 1], ".......", "strand");
    let (p, linked, free, site) = drawn(db, &[(h, [5.0, 5.0, 0.0]), (s, [5.0, 5.6, 0.0])]);
    let got = context_loops(&p, &linked, &free, &site);
    assert_eq!(got.len(), 1, "{got:?}");
    let (l, class) = got[0];
    assert_eq!((l.fwd, l.rev, class), (h, s, KlClass::Bkl));
    // The same halves drawn apart are not read: the drawing does not say they meet.
    let (p, linked, free, site) = drawn(db, &[(h, [5.0, 5.0, 0.0]), (s, [5.0, 9.0, 0.0])]);
    assert!(context_loops(&p, &linked, &free, &site).is_empty());
    // Nor a half already taken (not free).
    let (p, linked, mut free, site) = drawn(db, &[(h, [5.0, 5.0, 0.0]), (s, [5.0, 5.6, 0.0])]);
    free[8] = false;
    assert!(context_loops(&p, &linked, &free, &site).is_empty());
}

#[test]
fn a_context_loop_goes_to_the_nearest_of_two_candidates_and_only_when_mutual() {
    // Two 9-nt hairpins and one bKL strand: the strand and the nearer hairpin make a bKL, and
    // the other hairpin, drawn nearer that hairpin than the strand, stays out.
    let db = "((((.........))))....((((.........))))....((((((((....)))).......))))";
    let (h1, h2, s) = ((6, 11), (27, 32), (58, 63));
    assert_eq!(&db[s.0..=s.1 + 1], ".......");
    let (p, linked, free, site) =
        drawn(db, &[(h1, [0.0, 0.0, 0.0]), (h2, [0.0, 1.0, 0.0]), (s, [0.0, 0.3, 0.0])]);
    let got = context_loops(&p, &linked, &free, &site);
    assert_eq!(
        got.iter().map(|(l, c)| (l.fwd, l.rev, *c)).collect::<Vec<_>>(),
        vec![(h1, s, KlClass::Bkl)]
    );
    // Two 9-nt hairpins alone drawn together are not read: open 180KL halves of two layers sit
    // as close.
    let db2 = "((((.........))))....((((.........))))";
    let (p, linked, free, site) = drawn(db2, &[(h1, [0.0, 0.0, 0.0]), (h2, [0.0, 0.7, 0.0])]);
    assert!(context_loops(&p, &linked, &free, &site).is_empty());
}

/// [`verdict`] with the hand-in-hand class on.
fn verdict_hih(db: &str) -> Verdict {
    let (p, l, linked) = case(db);
    resolve_with(&l, &p, &vec!['N'; db.len()], &linked, true)
}

/// The two half sites of a test string.
fn halves(db: &str) -> (HalfSite, HalfSite) {
    let (p, l, linked) = case(db);
    (half_site(l.fwd, &p, &linked).expect("5'"), half_site(l.rev, &p, &linked).expect("3'"))
}

#[test]
fn a_bulge_strand_ending_in_four_kissing_nucleotides_and_a_short_hairpin_loop_are_a_hih() {
    // 7JQQ (9,5,0) + (7,2,1); 3R4F (6,2,0) + (6,1,1); 7JQQ with U80-G86 paired (9,5,0) +
    // (5,1,0); and the hairpin as the 5' half.
    for db in [
        "((((.....[[[[((((....))))))))((((..]]]].))))",
        "((((..[[[[((((....))))))))((((.]]]].))))",
        "((((.....[[[[((((....))))))))((((.]]]]))))",
        "((((..[[[[.))))((((.....]]]]((((....))))))))",
    ] {
        let (f, r) = halves(db);
        assert!(is_hih(&f, &r), "{db}: {f:?} {r:?}");
        assert_eq!(class(&verdict_hih(db)), Some(KlClass::Hih), "{db}");
        // Without the class it is released, as before.
        assert_eq!(class(&verdict(db, "")), None, "{db}");
        assert_eq!(class_of_with(&f, &r, false), None);
    }
    assert_eq!(KlClass::Hih.word(), "hih");
}

#[test]
fn the_hih_shapes_reject_the_akl_bulge_a_tail_on_the_strand_and_other_pair_counts() {
    let reject = [
        // The aKL bulge (9,1,4) is not a hih strand half.
        "((((.[[[[....((((....))))))))((((..]]]].))))",
        // A strand half with one nucleotide after its four.
        "((((....[[[[.((((....))))))))((((..]]]].))))",
        // Three pairs and five pairs.
        "((((......[[[((((....))))))))((((..]]].))))",
        "((((....[[[[[((((....))))))))((((..]]]]].))))",
        // A hairpin loop of 8 nt, and a hairpin half two nucleotides from the stem's end.
        "((((.....[[[[((((....))))))))((((...]]]].))))",
        "((((.....[[[[((((....))))))))((((.]]]]..))))",
        // Two hairpin loops.
        "((((..[[[[.))))((((..]]]].))))",
    ];
    for db in reject {
        let (f, r) = halves(db);
        assert!(!is_hih(&f, &r), "{db}: {f:?} {r:?}");
        assert_ne!(class(&verdict_hih(db)), Some(KlClass::Hih), "{db}");
    }
}

#[test]
fn every_existing_class_keeps_its_verdict_with_the_hih_class_on() {
    let cases = [
        ("((((..[[[[[[.))))....((((..]]]]]].))))", Some(KlClass::Kl180)),
        ("((([[[[[[[)))....(((]]]]]]])))", Some(KlClass::Kl120)),
        ("((((((..[[[[[[))))))..]]]]]]..((((....))))", None),
        ("((((.[[[[....((((....))))))))((((.]]]]....((((....))))))))", Some(KlClass::Akl)),
        ("((((..[[[[[[.))))..((((]]]]]].((((....))))))))", None),
    ];
    for (db, want) in cases {
        assert_eq!(class(&verdict(db, "")), class(&verdict_hih(db)), "{db}");
        if let Some(w) = want {
            assert_eq!(class(&verdict_hih(db)), Some(w), "{db}");
        }
    }
}
