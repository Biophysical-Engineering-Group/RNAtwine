use super::*;

const ORIGAMI_BASE_PK: &str = "Structure:\n((((..[[[[[[..))))\nPseudoknots info:\n\
         {'1': {'ind_fwd': [(72, 77)], 'ind_rev': [(117, 122)], 'E': -8.5, 'dE': 0.5}}\n\n\
         Blueprint:\n";

fn write(name: &str, body: &str) -> std::path::PathBuf {
    let p = std::env::temp_dir().join(format!("rnatwine_pk_{name}"));
    std::fs::write(&p, body).unwrap();
    p
}

#[test]
fn parses_the_origami_base_entry() {
    let p = write("base.txt", ORIGAMI_BASE_PK);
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
    assert!((got - 1312.343_333_333_333_5).abs() < 1e-9, "got {got}");
}

#[test]
fn kl_pair_list_filters_by_openness() {
    let open = KissingLoop::from_ranges("a", (0, 2), (10, 12), -8.5, 0.5);
    let closed = KissingLoop::from_ranges("b", (20, 22), (30, 32), -7.0, 1.0);
    let all = vec![open, closed];
    assert_eq!(kl_pair_list(&all, false).len(), 6);
    assert_eq!(kl_pair_list(&all, true).len(), 3);
}
