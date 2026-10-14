use super::*;

#[test]
fn the_cofold_energy_is_read_from_the_last_parentheses_of_the_second_line() {
    let out = "AGAUGGUUA&AAACCAUCA\n.(((((((.&.))))))). ( -9.90)\n";
    assert_eq!(parse_cofold(out), Some(-9.90));
    assert_eq!(parse_cofold("ACGU\n....\n"), None);
    assert_eq!(parse_cofold(""), None);
}

#[test]
fn a_loop_half_is_read_with_one_flanking_base_either_side_on_its_own_copy() {
    let seq: Vec<char> = "AAGAUGGUUCAAAACCAUCGAA".chars().collect();
    // On a two-copy assembly of this 22-nt tile, copy 1's halves map back onto the tile.
    let (a, b) = halves_with_flanks(&seq, 22, (2, 8), (22 + 12, 22 + 18)).expect("a sequence");
    assert_eq!(a, "AGAUGGUUC");
    assert_eq!(b, "AAACCAUCG");
}

#[test]
fn an_exported_free_energy_is_used_as_given() {
    let kl =
        rnatwine_core::io::pyfurnace_pk::KissingLoop::from_ranges("1", (2, 8), (12, 18), -8.5, 1.0);
    let d = loop_dg(&kl, None, 22);
    assert_eq!(d, LoopDg { kcal: -8.5, source: "export".into() });
}

#[test]
fn with_no_export_energy_and_no_sequence_the_assumed_value_is_named() {
    let kl = rnatwine_core::io::pyfurnace_pk::KissingLoop::from_ranges(
        "1",
        (2, 8),
        (12, 18),
        f64::NAN,
        1.0,
    );
    let d = loop_dg(&kl, None, 22);
    assert_eq!(d.kcal, ASSUMED_KL_DG_KCAL);
    assert_eq!(d.source, "assumed");
}

/// The two-loop fixture's closed design, its loops' exported `E` rewritten to `e` kcal/mol.
fn fixture_with_dg(tag: &str, e: f64) -> DesignFiles {
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let txt = std::fs::read_to_string(&files.txt).unwrap();
    assert!(txt.contains("'E': -20.0"), "the fixture exports E = -20");
    std::fs::write(&files.txt, txt.replace("'E': -20.0", &format!("'E': {e:.1}"))).unwrap();
    files
}

fn closed_count(s: &Solved) -> usize {
    s.case.kissing_loops.iter().filter(|k| !s.case.unrestrained_loops.contains_key(&k.key)).count()
}

#[test]
fn loops_whose_sides_cannot_be_told_apart_are_left_closed_untested_and_the_relax_stands() {
    use crate::session::solve_blocking_assembled;
    // The fixture's two loops are blocks of one duplex each: a half's stems pair with the
    // other half's, so no release can cut one side from the other.
    let files = fixture_with_dg("klbreak-untestable", -20.0);
    let plain = solve_blocking_assembled(&files, &Flags::adopted(), None, None, None, None)
        .unwrap()
        .unwrap();
    assert!(plain.kl_break.is_none(), "off by default");
    let flags = Flags { kl_break_test: true, ..Flags::adopted() };
    let tested = solve_blocking_assembled(&files, &flags, None, None, None, None).unwrap().unwrap();
    let b = tested.kl_break.as_ref().expect("the test ran");
    assert_eq!(closed_count(&plain), 2, "the fixture closes two loops");
    assert_eq!(b.rows.len(), 2, "one group per loop on a single tile");
    assert!(b.rows.iter().all(|r| r.untestable.as_deref().is_some_and(|w| w.contains("share"))));
    assert!(b.changes.is_empty() && b.rows.iter().all(|r| !r.broken));
    assert_eq!(b.relaxes, 1 + 2, "one round: the re-relax and one attempted release per loop");
    assert!(tested
        .pos
        .as_slice()
        .iter()
        .zip(plain.pos.as_slice())
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    assert_eq!(tested.energy.to_bits(), plain.energy.to_bits());
    let lines = b.lines();
    assert!(lines[0].starts_with("KL break test     0 of 2"));
    assert_eq!(lines.iter().filter(|l| l.contains("NOT TESTED, left closed")).count(), 2);
}

#[test]
fn a_placeholder_site_whose_halves_do_not_pair_by_sequence_gets_the_assumed_energy() {
    // GAUGGUU against itself, antiparallel: G-U, A-U, U-G, G-G, G-U, U-A, U-G - two of seven
    // Watson-Crick. Its cofold (-2.4 kcal/mol) describes no loop the design means.
    let seq: Vec<char> = "AGAUGGUUAAAAAGAUGGUUA".chars().collect();
    let kl = rnatwine_core::io::pyfurnace_pk::KissingLoop::from_ranges(
        "1",
        (1, 7),
        (13, 19),
        f64::NAN,
        1.0,
    );
    assert!(!sequence_decides(&kl, &seq, seq.len()));
    let d = loop_dg(&kl, Some(&seq), seq.len());
    assert_eq!(d.kcal, ASSUMED_KL_DG_KCAL);
    assert!(d.source.starts_with("assumed (halves not Watson-Crick"), "{}", d.source);
    // GGGAUC against GAUCCC pairs all six Watson-Crick
    let seq: Vec<char> = "AGGGAUCAAAAGAUCCCA".chars().collect();
    let kl = rnatwine_core::io::pyfurnace_pk::KissingLoop::from_ranges(
        "2",
        (1, 6),
        (11, 16),
        f64::NAN,
        1.0,
    );
    assert!(sequence_decides(&kl, &seq, seq.len()));
}

#[test]
fn the_tile_sequence_is_read_by_nucleotide_past_a_strand_separator() {
    let fx = rnatwine_fixture::labelled("klbreak_seq_sep", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let plain = tile_sequence(&files).expect("the fixture's .txt carries a sequence");
    let txt = std::fs::read_to_string(&files.txt).unwrap();
    let line = txt.lines().skip_while(|l| l.trim() != "Sequence:").nth(1).unwrap().trim();
    // A strand separator after the fifth letter, as a multi-strand export writes one.
    let split = format!("{}&{}", &line[..5], &line[5..]);
    std::fs::write(&files.txt, txt.replacen(line, &split, 1)).unwrap();
    assert_eq!(tile_sequence(&files), Some(plain));
}
