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
