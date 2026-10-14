use super::*;

const ONE_LOOP_PK: &str = "Structure:\n((((..[[[[[[..))))\nPseudoknots info:\n\
         {'1': {'ind_fwd': [(72, 77)], 'ind_rev': [(117, 122)], 'E': -8.5, 'dE': 0.5}}\n\n\
         Blueprint:\n";

fn write(name: &str, body: &str) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!("rnatwine_pk_{name}"));
    std::fs::write(&p, body).unwrap();
    p
}

#[test]
fn parses_a_one_loop_entry() {
    let p = write("base.txt", ONE_LOOP_PK);
    let f = read_pseudoknots(&p).unwrap();
    assert_eq!(f.kissing_loops.len(), 1);
    assert!(f.incomplete.is_empty());
    let k = &f.kissing_loops[0];
    assert_eq!(k.key, "1");
    assert_eq!(k.n_bp(), 6);
    assert_eq!(k.energy_kcal, -8.5);
    assert_eq!(k.d_e, 0.5);
    assert!(k.is_open());
    assert_eq!(f.structure.as_deref(), Some("((((..[[[[[[..))))"));
}

#[test]
fn pairs_antiparallel_fwd0_with_revlast() {
    let k = KissingLoop::from_ranges("1", (72, 77), (117, 122), -8.5, 0.5);
    // Shared rule 2: fwd[0] pairs with rev[-1].
    assert_eq!(k.pairs[0], (72, 122));
    assert_eq!(k.pairs[5], (77, 117));
    check_antiparallel(&k).unwrap();
}

#[test]
fn a_parallel_pairing_is_rejected() {
    // Hand-build the WRONG pairing the Python code would produce if the
    // `[::-1]` were dropped: fwd[0] with rev[0].
    let bad = KissingLoop {
        key: "1".into(),
        pairs: (72..=77).zip(117..=122).collect(),
        energy_kcal: -8.5,
        d_e: 0.5,
        fwd_range: (72, 77),
        rev_range: (117, 122),
    };
    let err = check_antiparallel(&bad).unwrap_err();
    assert!(matches!(err, Error::ParallelPairing { .. }), "got {err:?}");
    // The constructor cannot produce this pairing.
    let good = KissingLoop::from_ranges("1", (72, 77), (117, 122), -8.5, 0.5);
    assert_ne!(good.pairs, bad.pairs);
}

#[test]
fn half_declared_entries_land_in_incomplete() {
    let p = write(
        "half.txt",
        "Pseudoknots info:\n{'1': {'ind_fwd': [(1, 6)], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}}\n",
    );
    let f = read_pseudoknots(&p).unwrap();
    assert!(f.kissing_loops.is_empty());
    assert_eq!(f.incomplete.len(), 1);
    assert_eq!(f.incomplete[0].0, "1");
}

/// One half-declared entry over `[(1, 6)]`, with the dot-bracket supplied by the caller:
/// `paired` brackets the range against a partner, `external` leaves it unbracketed.
fn half_declared(tag: &str, structure: &str) -> PseudoknotFile {
    let p = write(
        tag,
        &format!(
            "Structure:\n{structure}\nPseudoknots info:\n\
             {{'1': {{'ind_fwd': [(1, 6)], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}}}}\n"
        ),
    );
    read_pseudoknots(&p).expect("a half-declared entry is readable")
}

#[test]
fn a_half_declared_entry_whose_range_is_unbracketed_is_external() {
    // Positions 1-6 are unpaired; the `[` run further along has no closing partner, so
    // the layer yields no helix at all.
    let f = half_declared("ext.txt", ".......[[[[[[.......");
    let u = classify_unpaired(&f);
    assert_eq!(u.len(), 1);
    assert_eq!(u[0].key, "1");
    assert_eq!(u[0].range, Some((1, 6)));
    assert_eq!(u[0].class, UnpairedKlClass::External);
}

#[test]
fn a_half_declared_entry_the_dot_bracket_pairs_is_partner_in_structure() {
    let f = half_declared("part.txt", ".[[[[[[.......]]]]]]");
    let u = classify_unpaired(&f);
    assert_eq!(u.len(), 1);
    assert_eq!(u[0].range, Some((1, 6)));
    assert_eq!(
        u[0].class,
        UnpairedKlClass::PartnerInStructure,
        "the structure pairs 1-6 to 14-19, so the loop has a partner the model would drop"
    );
}

#[test]
fn nesting_brackets_over_the_range_are_not_a_partner() {
    // Round brackets are the hairpin stem, not a pseudoknot layer: a KL sitting in a
    // hairpin loop is still partnerless.
    let f = half_declared("nest.txt", "(((((((......)))))))");
    assert_eq!(classify_unpaired(&f)[0].class, UnpairedKlClass::External);
}

#[test]
fn without_a_dot_bracket_or_a_range_the_class_is_unclassified() {
    let p = write(
        "unclass.txt",
        "Pseudoknots info:\n\
         {'1': {'ind_fwd': [(1, 6)], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}, \
          '2': {'ind_fwd': [], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}}\n",
    );
    let f = read_pseudoknots(&p).unwrap();
    let u = classify_unpaired(&f);
    // No `Structure:` line, so neither test applies to the first entry either.
    assert_eq!(u.len(), 2);
    assert!(u.iter().all(|x| x.class == UnpairedKlClass::Unclassified), "{u:?}");
    assert_eq!(u[1].range, None, "an entry declaring neither side has no range");
}

#[test]
fn classification_is_in_file_order_and_covers_both_classes() {
    let p = write(
        "both.txt",
        "Structure:\n.[[[[[[.......]]]]]]{{{{{{...\nPseudoknots info:\n\
         {'ext': {'ind_fwd': [(21, 26)], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}, \
          'part': {'ind_fwd': [], 'ind_rev': [(1, 6)], 'E': -7.0, 'dE': 0.5}}\n",
    );
    let f = read_pseudoknots(&p).unwrap();
    assert!(f.kissing_loops.is_empty(), "neither entry declares both halves");
    let u = classify_unpaired(&f);
    let got: Vec<(&str, UnpairedKlClass)> = u.iter().map(|x| (x.key.as_str(), x.class)).collect();
    assert_eq!(
        got,
        vec![("ext", UnpairedKlClass::External), ("part", UnpairedKlClass::PartnerInStructure)]
    );
    // The declared side is whichever one is non-empty.
    assert_eq!(u[1].range, Some((1, 6)));
}

#[test]
fn missing_section_is_an_error() {
    let p = write("none.txt", "Structure:\n(((...)))\n");
    assert!(matches!(read_pseudoknots(&p), Err(Error::Pseudoknots { .. })));
}

#[test]
fn dict_order_is_file_order() {
    let p = write(
        "order.txt",
        "Pseudoknots info:\n{'0_2': {'ind_fwd': [(1, 6)], 'ind_rev': [(20, 25)], 'E': -7.0, 'dE': 1.0}, \
             '0_1': {'ind_fwd': [(30, 35)], 'ind_rev': [(50, 55)], 'E': -7.0, 'dE': 1.0}}\n",
    );
    let f = read_pseudoknots(&p).unwrap();
    let keys: Vec<&str> = f.kissing_loops.iter().map(|k| k.key.as_str()).collect();
    assert_eq!(keys, vec!["0_2", "0_1"], "must not sort — Python iterates insertion order");
}

#[test]
fn helices_group_consecutive_steps_per_layer() {
    // Two independent 6-bp pseudoknot helices in the same `[]` layer.
    let s = "[[[[[[......]]]]]][[[[[[......]]]]]]";
    let h = pk_helices_from_structure(s, 4);
    assert_eq!(h.len(), 2);
    assert_eq!(h[0].n_bp(), 6);
    assert_eq!(h[0].fwd_range(), (0, 5));
    assert_eq!(h[0].rev_range(), (12, 17));
    // min_bp filters short ones out.
    assert!(pk_helices_from_structure("[[..]]", 4).is_empty());
}

#[test]
fn structure_line_is_read_after_the_header() {
    let s = structure_from_text("Sequence:\nAAA\nStructure:\n(((...)))\nPseudoknots info:\n{}");
    assert_eq!(s.as_deref(), Some("(((...)))"));
}

#[test]
fn detects_a_bkl_by_flanking_asymmetry() {
    // Forward half sits against a stem, reverse half sits inside a loop — the
    // bKL signature.
    let s = "(((((..[[[[[[)))))......]]]]]].....";
    let b = detect_bkls(s, &[], 4, None);
    assert_eq!(b.len(), 1);
    assert!(b[0].fwd_stem_flanked && !b[0].rev_stem_flanked);
    assert!(!b[0].declared);
}

#[test]
fn half_contexts_tell_a_hairpin_from_a_bulge_from_an_open_run() {
    // A hairpin loop kissing a bulge in a continuous helix: the deposited bKL topology.
    let s = "((((((..[[[[[[.))))))...((((((((((((....))))))]]]]]].))))))";
    let chars: Vec<char> = s.chars().collect();
    assert_eq!(half_context(&chars, 8, 13, BKL_FLANK_GAP), HalfContext::Hairpin);
    assert_eq!(half_context(&chars, 46, 51, BKL_FLANK_GAP), HalfContext::Bulge);
    let b = detect_bkls(s, &[], 4, None);
    assert_eq!(b.len(), 1);
    assert_eq!((b[0].fwd_context, b[0].rev_context), (HalfContext::Hairpin, HalfContext::Bulge));
    assert!(b[0].fwd_stem_flanked && b[0].rev_stem_flanked);
    // The same bulge with the helix broken across it (its 5' neighbour's partner is not
    // consecutive with its 3' neighbour's) is flanked but not a bulge in one helix.
    let s2 = "((((((..[[[[[[.))))))...((((((.((((((....))))))]]]]]].))))))";
    let chars: Vec<char> = s2.chars().collect();
    assert_eq!(half_context(&chars, 47, 52, BKL_FLANK_GAP), HalfContext::Flanked);
    // Past the gap on one side: open, whatever the other side has.
    let s3 = "(((((..[[[[[[)))))......]]]]]].....";
    let chars: Vec<char> = s3.chars().collect();
    assert_eq!(half_context(&chars, 7, 12, BKL_FLANK_GAP), HalfContext::Hairpin);
    assert_eq!(half_context(&chars, 24, 29, BKL_FLANK_GAP), HalfContext::Open);
    assert_eq!(HalfContext::Bulge.as_str(), "bulge");
}

#[test]
fn strand_separators_are_not_nucleotides() {
    // The hairpin/bulge layout above with a strand break in the linker between them: the
    // halves keep their nucleotide indices and their contexts.
    let s = "((((((..[[[[[[.))))))..&.((((((((((((....))))))]]]]]].))))))";
    let chars: Vec<char> = s.chars().collect();
    assert_eq!(half_context(&chars, 8, 13, BKL_FLANK_GAP), HalfContext::Hairpin);
    assert_eq!(half_context(&chars, 46, 51, BKL_FLANK_GAP), HalfContext::Bulge);
    let h = pk_helices_from_structure(s, 4);
    assert_eq!((h[0].fwd_range(), h[0].rev_range()), ((8, 13), (46, 51)));
    let b = detect_bkls(s, &[], 4, None);
    assert_eq!(b.len(), 1);
    assert_eq!((b[0].fwd_range, b[0].rev_range), ((8, 13), (46, 51)));
    assert_eq!((b[0].fwd_context, b[0].rev_context), (HalfContext::Hairpin, HalfContext::Bulge));

    // Three copies as an assembly replicates them (`&` between copies, joined halves as
    // dots): every copy's halves read as copy 0's, at its own nucleotide offset.
    let copy =
        "((((((..[[[[[[.))))))...((((((((((((....))))))]]]]]].))))))".replace(['[', ']'], ".");
    let n = copy.len();
    let rep: Vec<char> = [copy.as_str(); 3].join("&").chars().collect();
    for k in 0..3 {
        assert_eq!(half_context(&rep, 8 + k * n, 13 + k * n, BKL_FLANK_GAP), HalfContext::Hairpin);
        assert_eq!(half_context(&rep, 46 + k * n, 51 + k * n, BKL_FLANK_GAP), HalfContext::Bulge);
    }
    assert_eq!(half_context(&rep, 3 * n, 3 * n + 5, BKL_FLANK_GAP), HalfContext::Open);

    // A separator still ends the walk: a half at a strand's 3' end is open.
    let s = "((((((..[[[[[[&]]]]]]..))))))";
    assert_eq!(
        half_context(&s.chars().collect::<Vec<_>>(), 8, 13, BKL_FLANK_GAP),
        HalfContext::Open
    );
}

#[test]
fn evidence_reads_onto_the_declared_halves_either_way_round() {
    let s = "((((((..[[[[[[.))))))...((((((((((((....))))))]]]]]].))))))";
    let declared = KissingLoop::from_ranges("0_1", (46, 51), (8, 13), -8.5, 1.0);
    let b = detect_bkls(s, std::slice::from_ref(&declared), 4, None);
    assert_eq!(b.len(), 1);
    assert!(b[0].declared && b[0].covers(&declared));
    // Bracket order puts the hairpin first; the dict declared the bulge as forward.
    assert_eq!(b[0].fwd_range, (8, 13));
    assert_eq!(b[0].contexts_for(&declared), Some((HalfContext::Bulge, HalfContext::Hairpin)));
    let other = KissingLoop::from_ranges("0_2", (8, 13), (46, 51), -8.5, 1.0);
    assert_eq!(b[0].contexts_for(&other), Some((HalfContext::Hairpin, HalfContext::Bulge)));
    let elsewhere = KissingLoop::from_ranges("0_3", (0, 5), (46, 51), -8.5, 1.0);
    assert_eq!(b[0].contexts_for(&elsewhere), None);
    assert!(!b[0].covers(&elsewhere));
}

#[test]
fn a_symmetric_kl_is_not_a_bkl() {
    // Both halves flanked by stems — the standard 180-degree KL motif.
    let s = "((((((((((..[[[[[[.)))))))))) ((((((((((..]]]]]].))))))))))".replace(' ', "");
    assert!(detect_bkls(&s, &[], 4, None).is_empty());
}

#[test]
fn stiffness_matches_the_documented_worked_example() {
    let k = KissingLoop::from_ranges("1", (0, 5), (10, 15), -8.5, 0.5);
    let got = k.stiffness_pn_per_nm(0.3);
    // 2 * 8.5 * 6.9477 / 0.09 ~ 1312 pN/nm.
    assert!((got - 1_312.343_333_333_333_5).abs() < 1e-9, "got {got}");
}

#[test]
fn kl_pair_list_filters_by_openness() {
    let open = KissingLoop::from_ranges("a", (0, 2), (10, 12), -8.5, 0.5);
    let closed = KissingLoop::from_ranges("b", (20, 22), (30, 32), -7.0, 1.0);
    let all = vec![open, closed];
    assert_eq!(kl_pair_list(&all, false).len(), 6);
    assert_eq!(kl_pair_list(&all, true).len(), 3);
}

#[test]
fn the_sequence_line_is_read_from_the_same_place_as_the_dot_bracket() {
    // Both readers skip blank lines and take the first whitespace-free run, so a file
    // whose two blocks are formatted differently must still pair them correctly.
    let text = "Sequence:\n\n  ACGUACGU  trailing\nStructure:\n((((....))))\n";
    assert_eq!(crate::io::pyfurnace_pk::sequence_from_text(text).as_deref(), Some("ACGUACGU"));
    assert_eq!(crate::io::pyfurnace_pk::structure_from_text(text).as_deref(), Some("((((....))))"));
    assert_eq!(crate::io::pyfurnace_pk::sequence_from_text("Structure:\n....\n"), None);
}

#[test]
fn a_wobble_is_not_a_pair_for_loop_matching() {
    use crate::io::pyfurnace_pk::is_watson_crick;
    assert!(is_watson_crick('A', 'U') && is_watson_crick('G', 'C'));
    assert!(is_watson_crick('u', 'a'), "case is not significant");
    // The instruction this encodes: wobbles in kissing loops are usually too weak to
    // form, so they are not evidence of a partner.
    assert!(!is_watson_crick('G', 'U') && !is_watson_crick('U', 'G'));
}

#[test]
fn the_longest_run_is_antiparallel_and_reports_where_it_starts() {
    use crate::io::pyfurnace_pk::longest_wc_run;
    // A palindromic core inside a longer loop: the run is the core, not the whole loop.
    let (bp, i, _) = longest_wc_run("AUCGCGAAA", "AUCGCGAAA");
    assert_eq!(bp, 6, "UCGCGA is self-complementary");
    assert_eq!(i, 1, "the run starts after the leading A");
    // Two distinct four-mers that are exact complements end to end.
    assert_eq!(longest_wc_run("GCAC", "GUGC").0, 4);
    assert!(longest_wc_run("AAAA", "AAAA").0 < 2, "no complement at all");
}

#[test]
fn an_undetermined_loop_is_refused_rather_than_matched_through_placeholders() {
    use crate::io::pyfurnace_pk::{classify_unpaired, PseudoknotFile, RawPkEntry, UnpairedKlMatch};
    // `N` must not pair anything: a placeholder-bearing loop would otherwise match every
    // other unassigned region in the design and invent partners wholesale.
    let mut pkf = PseudoknotFile {
        sequence: Some("NNNNGCACNNNNGUGC".to_string()),
        structure: Some("................".to_string()),
        ..Default::default()
    };
    for (key, r) in [("a", (0, 3)), ("b", (4, 7)), ("c", (12, 15))] {
        pkf.incomplete
            .push((key.to_string(), RawPkEntry { ind_fwd: vec![r], ..Default::default() }));
    }
    let u = classify_unpaired(&pkf);
    let by = |k: &str| u.iter().find(|x| x.key == k).unwrap().seq_match.clone().unwrap();
    assert!(matches!(by("a"), UnpairedKlMatch::Undetermined { placeholders: 4 }));
    match (by("b"), by("c")) {
        (
            UnpairedKlMatch::Unique { partner: pb, bp: nb, flanks: fb },
            UnpairedKlMatch::Unique { partner: pc, bp: nc, flanks: fc },
        ) => {
            assert_eq!((pb.as_str(), nb), ("c", 4));
            assert_eq!((pc.as_str(), nc), ("b", 4));
            // Whole range is the duplex here, so no linker either side.
            assert_eq!((fb, fc), ((0, 0), (0, 0)));
        }
        other => panic!("expected a unique couple, got {other:?}"),
    }
}

#[test]
fn identical_palindromic_loops_read_as_self_complementary_not_as_a_couple() {
    use crate::io::pyfurnace_pk::{classify_unpaired, PseudoknotFile, RawPkEntry, UnpairedKlMatch};
    // Three identical self-complementary loops. Scoring them against each other would
    // report a tie that says nothing; the palindrome is the finding, and it says the
    // partner is on ANOTHER copy - which is why a single copy leaves them unpaired.
    let mut pkf = PseudoknotFile {
        sequence: Some("AUCGCGAAA".repeat(3)),
        structure: Some(".".repeat(27)),
        ..Default::default()
    };
    for (n, key) in ["x", "y", "z"].iter().enumerate() {
        let a = n * 9;
        pkf.incomplete.push((
            (*key).to_string(),
            RawPkEntry { ind_fwd: vec![(a, a + 8)], ..Default::default() },
        ));
    }
    for u in classify_unpaired(&pkf) {
        match u.seq_match.clone().unwrap() {
            UnpairedKlMatch::SelfComplementary { bp, flanks } => {
                assert_eq!((bp, flanks), (6, (1, 2)), "6 bp core with 1 and 2 nt linkers");
            }
            other => panic!("{}: expected self-complementary, got {other:?}", u.key),
        }
    }
}

#[test]
fn an_absent_sequence_gives_no_verdict_rather_than_no_complement() {
    use crate::io::pyfurnace_pk::{classify_unpaired, PseudoknotFile, RawPkEntry};
    let mut pkf = PseudoknotFile { structure: Some("....".to_string()), ..Default::default() };
    pkf.incomplete
        .push(("a".to_string(), RawPkEntry { ind_fwd: vec![(0, 3)], ..Default::default() }));
    let u = classify_unpaired(&pkf);
    assert!(u[0].seq_match.is_none(), "an absent sequence is an absent measurement");
}

#[test]
fn a_unique_couple_reports_where_its_duplex_sits_inside_the_declared_range() {
    use crate::io::pyfurnace_pk::{classify_unpaired, PseudoknotFile, RawPkEntry, UnpairedKlMatch};
    // The RUN LENGTH alone cannot build anything: a caller needs the offset to know which
    // nucleotides form the duplex and which are linker. Discarding it was what left a
    // uniquely-partnered arm unusable as an assembly join site, so it is pinned here.
    //
    // `a` = AA GCAC, `b` = GUGC CCC: the complementary run is GCAC/GUGC, two bases into
    // `a` and at the very start of `b`.
    //
    // The linker is C rather than A because `GUGCAAA` carries `UGCA`, which is its own
    // complement over four bases - as many as the couple pairs, and a partner wins over the
    // loop's own palindrome only by pairing more, so the classifier would report that loop
    // as palindromic. An accidental palindrome in a linker is a real hazard in fixtures.
    let mut pkf = PseudoknotFile {
        sequence: Some("AAGCACGUGCCCC".to_string()),
        structure: Some(".............".to_string()),
        ..Default::default()
    };
    for (key, r) in [("a", (0, 5)), ("b", (6, 12))] {
        pkf.incomplete
            .push((key.to_string(), RawPkEntry { ind_fwd: vec![r], ..Default::default() }));
    }
    let u = classify_unpaired(&pkf);
    let by = |k: &str| u.iter().find(|x| x.key == k).unwrap().seq_match.clone().unwrap();
    match (by("a"), by("b")) {
        (
            UnpairedKlMatch::Unique { bp: na, flanks: fa, .. },
            UnpairedKlMatch::Unique { bp: nb, flanks: fb, .. },
        ) => {
            assert_eq!((na, fa), (4, (2, 0)), "a: 2 linker bases before a 4 bp core");
            assert_eq!((nb, fb), (4, (0, 3)), "b: a 4 bp core then 3 linker bases");
        }
        other => panic!("expected a unique couple, got {other:?}"),
    }
}

#[test]
fn half_declared_sites_are_read_by_nucleotide_past_a_strand_separator() {
    use crate::io::pyfurnace_pk::{classify_unpaired, PseudoknotFile, RawPkEntry, UnpairedKlMatch};
    // Two strands, both sites on the second: `a` GCAC at 8-11 and `b` GUGC at 16-19. Read by
    // character, every letter after the `&` is taken one nucleotide early.
    let mut pkf = PseudoknotFile {
        sequence: Some("GCGCAA&AAGCACAAAAGUGCAA".to_string()),
        structure: Some("......&................".to_string()),
        ..Default::default()
    };
    for (key, r) in [("a", (8, 11)), ("b", (16, 19))] {
        pkf.incomplete
            .push((key.to_string(), RawPkEntry { ind_fwd: vec![r], ..Default::default() }));
    }
    let u = classify_unpaired(&pkf);
    for (key, partner) in [("a", "b"), ("b", "a")] {
        let x = u.iter().find(|x| x.key == key).unwrap();
        assert_eq!(x.class, UnpairedKlClass::External, "{key}");
        match x.seq_match.clone().unwrap() {
            UnpairedKlMatch::Unique { partner: p, bp, flanks } => {
                assert_eq!((p.as_str(), bp, flanks), (partner, 4, (0, 0)), "{key}");
            }
            other => panic!("{key}: expected the unique couple, got {other:?}"),
        }
    }
    assert_eq!(nucleotides("GC&AU&"), vec!['G', 'C', 'A', 'U']);
}

#[test]
fn a_unique_partner_longer_than_a_loop_s_own_palindrome_is_its_partner() {
    use crate::io::pyfurnace_pk::{classify_unpaired, PseudoknotFile, RawPkEntry, UnpairedKlMatch};
    // Two 9-nt sticky ends, complementary end to end, each carrying the palindrome UGCA: the
    // couple pairs nine bases, the palindrome four.
    let mut pkf = PseudoknotFile {
        sequence: Some("GAUGCAACCAAAAGGUUGCAUC".to_string()),
        structure: Some(".".repeat(22)),
        ..Default::default()
    };
    for (key, r) in [("R5", (0, 8)), ("L5", (13, 21))] {
        pkf.incomplete
            .push((key.to_string(), RawPkEntry { ind_fwd: vec![r], ..Default::default() }));
    }
    for (key, partner) in [("R5", "L5"), ("L5", "R5")] {
        let u = classify_unpaired(&pkf);
        match u.iter().find(|x| x.key == key).unwrap().seq_match.clone().unwrap() {
            UnpairedKlMatch::Unique { partner: p, bp, flanks } => {
                assert_eq!((p.as_str(), bp, flanks), (partner, 9, (0, 0)), "{key}");
            }
            other => panic!("{key}: expected the nine-pair couple, got {other:?}"),
        }
    }
    // A partner no longer than the palindrome leaves the palindrome reported: the same R5
    // against a partner pairing four bases only.
    let mut short = pkf.clone();
    short.sequence = Some("GAUGCAACCAAAAGGUUAAAAA".to_string());
    match classify_unpaired(&short)[0].seq_match.clone().unwrap() {
        UnpairedKlMatch::SelfComplementary { bp, flanks } => assert_eq!((bp, flanks), (4, (2, 3))),
        other => panic!("expected the palindrome, got {other:?}"),
    }
}
