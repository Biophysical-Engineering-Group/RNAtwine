use super::*;

/// One strand cell of a two-strand duplex written the way the exporter writes it.
fn strand(pic: &str, seq: &str, start: &str, dir: &str, coords: &[[f64; 3]]) -> serde_json::Value {
    let arr: Vec<serde_json::Value> = coords
        .iter()
        .map(|c| serde_json::json!([[c[0], c[1], c[2]], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]))
        .collect();
    serde_json::json!({
        "strand": pic, "sequence": seq, "directionality": "53",
        "start": start, "direction": dir,
        "coords": {"array": arr, "dummy_ends": []}
    })
}

#[test]
fn the_walk_puts_one_grid_cell_under_every_character_and_a_site_under_every_base() {
    // Box-drawing characters occupy a column too — the exporter advances on every
    // character — so a cell's width counts its padding and the next cell lands beside it.
    let s = strand("\u{2500}AC\u{2500}GU", "ACGU", "0,0", "1,0", &[]);
    let w = walk_strand(&s).expect("walks");
    assert_eq!(w.seq_pos, vec![(1, 0), (2, 0), (4, 0), (5, 0)]);
    assert_eq!(w.span_x, (0, 5));
    assert_eq!(w.entry, Some(((-1, 0), (0, 0))));
    assert_eq!(w.exit, Some(((1, 0), (5, 0))));
}

#[test]
fn a_terminus_character_is_not_a_junction() {
    // `5` and `3` mark a chain end; the assembly cannot join through one, so the walk
    // must not offer it as a junction or the join graph gains an edge that does not exist.
    let s = strand("5\u{2500}AC", "AC", "0,0", "1,0", &[]);
    let w = walk_strand(&s).expect("walks");
    assert!(w.entry.is_none(), "a 5' terminus is not a junction");
    assert_eq!(w.exit, Some(((1, 0), (3, 0))));
    let s = strand("AC\u{2500}3", "AC", "0,0", "1,0", &[]);
    let w = walk_strand(&s).expect("walks");
    assert_eq!(w.entry, Some(((-1, 0), (0, 0))));
    assert!(w.exit.is_none(), "a 3' terminus is not a junction");
}

#[test]
fn a_corner_turns_the_direction_the_way_the_exporter_turns_it() {
    // `\u{2570}` swaps the direction pair, `\u{256f}` negates the swap. A strand that
    // enters travelling right and meets each corner leaves travelling up or down
    // accordingly, and the positions must follow the turn.
    let s = strand("A\u{2570}A", "AA", "0,0", "1,0", &[]);
    let w = walk_strand(&s).expect("walks");
    // The corner turns AFTER occupying its own cell, so the base past it sits one column
    // along and one row down: the turn moves the walk, it does not relocate the corner.
    assert_eq!(w.seq_pos, vec![(0, 0), (1, 1)]);
    assert_eq!(w.exit, Some(((0, 1), (1, 1))), "swap of (1,0) is (0,1)");
    let s = strand("A\u{256f}A", "AA", "0,0", "0,1", &[]);
    let w = walk_strand(&s).expect("walks");
    assert_eq!(w.exit.expect("exit").0, (-1, 0), "(0,1) negated-swap is (-1,0)");
}

#[test]
fn a_picture_that_disagrees_with_its_sequence_is_refused() {
    // The one invariant every later step rests on. A silent mismatch would shift every
    // global index of the cell, which is the failure mode this reader exists to avoid.
    let s = strand("\u{2500}ACG", "ACGU", "0,0", "1,0", &[]);
    let e = walk_strand(&s).expect_err("must refuse");
    assert!(e.contains('3') && e.contains('4'), "{e}");
}

#[test]
fn a_stripped_dummy_end_pair_is_spliced_back_and_a_bad_count_yields_none() {
    // The exporter writes some strands with the first and last coordinate moved into
    // `dummy_ends` while the sequence still counts them — its own loader refuses such a
    // file. Splice them back when the counts say so, and give up cleanly otherwise so the
    // cell is skipped rather than caged on shifted coordinates.
    let v = serde_json::json!({
        "coords": {
            "array": [[[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]],
            "dummy_ends": [
                [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
                [[2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
            ]
        }
    });
    let c = strand_coords(&v, 3);
    assert_eq!(c.len(), 3, "spliced");
    assert!(
        (c[0][0] - 0.0).abs() < 1e-12 && (c[2][0] - 2.0 * crate::units::OXU_TO_NM).abs() < 1e-9
    );
    assert!(strand_coords(&v, 5).is_empty(), "a count nothing accounts for yields none");
}

#[test]
fn a_missing_export_is_a_notice_and_never_an_error() {
    let (e, notes) = read(std::path::Path::new("/nonexistent/design.dat"));
    assert!(e.is_none());
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].contains("no design export"), "{:?}", notes[0]);
}

#[test]
fn an_unknown_exporter_version_is_declined_rather_than_guessed_at() {
    // The matrix, `strands` and `coords` keys are the exporter's internal serialisation,
    // not a documented interface, so a version this reader was not checked against is
    // declined with a notice.
    let dir = std::env::temp_dir().join("rnatwine_json_version_case");
    std::fs::create_dir_all(&dir).expect("temp dir");
    let dat = dir.join("case.dat");
    std::fs::write(&dat, "").expect("dat");
    std::fs::write(dir.join("case.json"), r#"{"pyfurnace_version": "0.0.0", "matrix": []}"#)
        .expect("json");
    let (e, notes) = read(&dat);
    assert!(e.is_none());
    assert!(notes.iter().any(|n| n.contains("0.0.0")), "{notes:?}");
    assert!(!SUPPORTED_VERSIONS.contains(&"0.0.0"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_two_cell_row_resolves_into_one_run_per_cell_strand() {
    // The smallest complete case: two duplex cells side by side, four cell-strands, one
    // chain. The gate is that the walked runs spell the `.top` sequence, so the fixture
    // writes one whose strand is exactly that.
    let dir = std::env::temp_dir().join("rnatwine_json_two_cell_case");
    std::fs::create_dir_all(&dir).expect("temp dir");
    let dat = dir.join("case.dat");
    std::fs::write(&dat, "").expect("dat");
    let cell = |top: &str, bot: &str| {
        serde_json::json!({
            "motif_type": "Stem", "autopairing": true, "basepair": {},
            "strands": [
                strand(top, top, "0,0", "1,0", &[]),
                strand(bot, bot, &format!("{},2", top.len() - 1), "-1,0", &[]),
            ]
        })
    };
    std::fs::write(
        dir.join("case.json"),
        serde_json::json!({
            "pyfurnace_version": SUPPORTED_VERSIONS[0],
            "matrix": [[cell("AACC", "GGUU"), cell("GGAA", "UUCC")]]
        })
        .to_string(),
    )
    .expect("json");
    // Two strands, not one: nothing closes the row's right end, so the top line and the
    // bottom line are separate chains — which is what the join graph reports.
    std::fs::write(
        dir.join("case.top"),
        "16 2 5->3\nAACCGGAA type=RNA circular=false\nUUCCGGUU type=RNA circular=false\n",
    )
    .expect("top");

    let (e, notes) = read(&dat);
    let e = e.unwrap_or_else(|| panic!("must resolve: {notes:?}"));
    assert_eq!(e.n_nt, 16);
    assert_eq!(e.cells.len(), 2);
    assert_eq!(e.n_sequence_failed, 0, "every cell reads back its own sequence");
    assert_eq!(e.n_sequence_verified, 2);
    let first = &e.cells[0];
    assert_eq!(first.sites, vec![0, 1, 2, 3, 12, 13, 14, 15], "one run per cell-strand");
    assert_eq!(first.sequence, "AACCGGUU");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_iupac_reader_keeps_the_degenerate_codes_the_narrow_readers_drop() {
    // One panel design's topology carries `R` and `S`. The placeholder reader's alphabet
    // stops at N and K, so it returns nothing for that design — a mapping verified
    // against an empty sequence would verify nothing.
    let dir = std::env::temp_dir().join("rnatwine_json_iupac_case");
    std::fs::create_dir_all(&dir).expect("temp dir");
    let p = dir.join("case.top");
    std::fs::write(&p, "8 2 5->3\nACGRSNKU type=RNA\nUUCG circular=false\n").expect("top");
    let s = crate::io::top::read_strand_sequences_iupac(&p);
    assert_eq!(s, vec!["ACGRSNKU".to_string(), "UUCG".to_string()], "per strand, not joined");
    std::fs::remove_dir_all(&dir).ok();
}

/// A cell carrying the tag a blueprint writes: one strand, its import indices, its letters,
/// the lock of each nucleotide (-1 for none), a position for each locked one, and contacts.
fn tagged_cell(nt: &[usize], seq: &str, lock: &[i64], with: &[Vec<usize>]) -> serde_json::Value {
    let nm: Vec<serde_json::Value> = nt
        .iter()
        .zip(lock)
        .map(|(&g, &k)| {
            if k >= 0 {
                serde_json::json!([g as f64 * 0.5, 0.0, 0.0])
            } else {
                serde_json::Value::Null
            }
        })
        .collect();
    serde_json::json!({"rnatwine": {
        "import": "imp", "nt": [nt], "seq": [seq], "lock": [lock], "nm": [nm], "with": [with],
        "sizes": [4, 2]
    }})
}

#[test]
fn a_tag_parses_and_a_malformed_one_is_no_tag() {
    let c = tagged_cell(&[7, 8, 9], "ACG", &[0, 0, -1], &[vec![8], vec![7], vec![]]);
    let t = tag_of(&c).expect("parses");
    assert_eq!(t.import, "imp");
    assert_eq!(t.nt, vec![vec![7, 8, 9]]);
    assert_eq!(t.lock, vec![vec![0, 0, -1]]);
    assert_eq!(t.nm[0][2], None);
    assert_eq!(t.nm[0][1], Some([4.0, 0.0, 0.0]));
    assert_eq!(t.sizes, vec![4, 2]);
    assert!(tag_of(&serde_json::json!({})).is_none(), "an untagged cell");
    let mut bad = c.clone();
    bad["rnatwine"]["seq"] = serde_json::json!(["ACG", "U"]);
    assert!(tag_of(&bad).is_none(), "per-strand lists that disagree in count");
}

#[test]
fn a_strand_carries_its_locked_sites_into_the_edited_numbering() {
    // The cell's strand now starts at 40 and runs backwards: the tag's order is the strand's
    // own, so its first entry lands on the strand's last design index.
    let t = tag_of(&tagged_cell(&[7, 8, 9], "ACG", &[0, 0, -1], &[vec![8], vec![7], vec![]]))
        .expect("parses");
    let s = walk_strand(&strand("\u{2500}AUG\u{2500}", "AUG", "0,0", "1,0", &[])).expect("walks");
    let mut tally = BTreeMap::new();
    let mut seen = HashMap::new();
    carry_strand(&t, 0, &s, 40, false, &mut tally, &mut seen);
    let lk = &tally[&("imp".to_string(), 0)];
    assert_eq!(
        lk.sites.iter().map(|c| (c.import_idx, c.global)).collect::<Vec<_>>(),
        vec![(7, 42), (8, 41)]
    );
    assert_eq!((lk.sites[1].then, lk.sites[1].now), (b'C', b'U'), "re-sequenced, still carried");
    assert_eq!(seen.len(), 3, "every tagged nucleotide is counted, locked or not");
    // The same tag on a strand pyFuRNAce lengthened carries nothing and says so.
    let s5 = walk_strand(&strand("ACGUA", "ACGUA", "0,0", "1,0", &[])).expect("walks");
    let mut tally = BTreeMap::new();
    carry_strand(&t, 0, &s5, 0, true, &mut tally, &mut seen);
    let lk = &tally[&("imp".to_string(), 0)];
    assert!(lk.sites.is_empty());
    assert_eq!(lk.resized, 2, "the two locked sites of the resized strand");
}

#[test]
fn carried_locks_are_measured_cells_and_report_what_an_edit_removed() {
    let site = |g: usize, at: usize, with: Vec<usize>, now: u8| CarriedSite {
        import_idx: g,
        global: at,
        nm: [g as f64, 0.0, 0.0],
        with,
        then: b'A',
        now,
    };
    let mut tally: BTreeMap<(String, usize), CarryTally> = BTreeMap::new();
    // Lock 0: all four sites, one re-lettered, one contact 1-3.
    tally.insert(
        ("imp".into(), 0),
        CarryTally {
            sites: vec![
                site(3, 13, vec![1], b'A'),
                site(1, 11, vec![3], b'G'),
                site(0, 10, vec![], b'A'),
                site(2, 12, vec![], b'A'),
            ],
            ..Default::default()
        },
    );
    // Lock 1: one of two sites left after its other cell was resized.
    tally.insert(
        ("imp".into(), 1),
        CarryTally { sites: vec![site(5, 20, vec![], b'A')], resized: 1, ambiguous: 0 },
    );
    let seen: HashMap<(String, usize), usize> =
        [0, 1, 2, 3, 5].into_iter().map(|g| (("imp".to_string(), g), 1)).collect();
    let sizes: BTreeMap<String, Vec<usize>> = [("imp".to_string(), vec![4, 2])].into();
    let (cells, notes) = carried_locks(tally, &seen, &sizes);
    assert_eq!(cells.len(), 1, "a lock left with one site holds no shape");
    let c = &cells[0];
    assert!(c.measured && !c.autopairing);
    assert_eq!(c.sites, vec![10, 11, 12, 13], "in the edited numbering, ascending");
    assert_eq!(c.coords_nm[3], [3.0, 0.0, 0.0], "the import's positions, not the drawing's");
    assert_eq!(c.pairs, vec![(1, 3)], "the contact, as cell-local indices");
    assert_eq!(c.sequence, "AGAA");
    assert!(notes.iter().any(|n| n.contains("lock 1 of imp: 4 of 4") && n.contains("1 carry new")));
    assert!(notes.iter().any(|n| n.contains("lock 2 of imp: 1 of 2")
        && n.contains("1 in cells pyFuRNAce resized")
        && n.contains("the lock is dropped")));
    // Most of a lock in place but one cell resized: dropped whole, as resizing a locked stem
    // releases its lock.
    let mut resized: BTreeMap<(String, usize), CarryTally> = BTreeMap::new();
    resized.insert(
        ("imp".into(), 0),
        CarryTally {
            sites: (0..3).map(|g| site(g, 10 + g, vec![], b'A')).collect(),
            resized: 1,
            ambiguous: 0,
        },
    );
    let (none, why) = carried_locks(resized, &seen, &sizes);
    assert!(none.is_empty());
    assert!(why.iter().any(|n| n.contains("3 of 4") && n.contains("the lock is dropped")));
    // A nucleotide tagged in two cells (a copied cell) is dropped from its lock.
    let mut tally: BTreeMap<(String, usize), CarryTally> = BTreeMap::new();
    tally.insert(
        ("imp".into(), 0),
        CarryTally {
            sites: (0..4).map(|g| site(g, 10 + g, vec![], b'A')).collect(),
            ..Default::default()
        },
    );
    let mut seen2 = seen.clone();
    seen2.insert(("imp".into(), 2), 2);
    let (cells, notes) = carried_locks(tally, &seen2, &sizes);
    assert_eq!(cells[0].sites, vec![10, 11, 13]);
    assert!(notes.iter().any(|n| n.contains("1 tagged in more than one cell")));
}

/// A strand with a frame per nucleotide and both dummy ends, as pyFuRNAce writes a cell it drew.
fn drawn_strand(pic: &str, seq: &str, start: &str, dir: &str) -> serde_json::Value {
    let f = |x: f64| serde_json::json!([[x, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let arr: Vec<serde_json::Value> = (0..seq.len()).map(|k| f(k as f64)).collect();
    serde_json::json!({
        "strand": pic, "sequence": seq, "directionality": "53",
        "start": start, "direction": dir,
        "coords": {"array": arr, "dummy_ends": [f(-1.0), f(seq.len() as f64)]}
    })
}

#[test]
fn a_cell_drawn_beside_carried_cells_is_a_seat_on_the_carried_nucleotides_it_joins() {
    // The two-cell row again, the left cell carried (any tag, well-formed or not), the right
    // one drawn in pyFuRNAce. Each of its strands has one end on the carried cell, so it is
    // one seat with two anchors; its other ends join each other's chain ends, not carried.
    let dir = std::env::temp_dir().join("rnatwine_json_seat_case");
    std::fs::create_dir_all(&dir).expect("temp dir");
    let dat = dir.join("case.dat");
    std::fs::write(&dat, "").expect("dat");
    let carried = serde_json::json!({
        "motif_type": "Stem", "autopairing": true, "basepair": {}, "rnatwine": {},
        "strands": [strand("AACC", "AACC", "0,0", "1,0", &[]), strand("GGUU", "GGUU", "3,2", "-1,0", &[])]
    });
    let drawn = serde_json::json!({
        "motif_type": "Stem", "autopairing": true, "basepair": {},
        "strands": [drawn_strand("GGAA", "GGAA", "0,0", "1,0"), drawn_strand("UUCC", "UUCC", "3,2", "-1,0")]
    });
    std::fs::write(
        dir.join("case.json"),
        serde_json::json!({"pyfurnace_version": SUPPORTED_VERSIONS[0], "matrix": [[carried, drawn]]})
            .to_string(),
    )
    .expect("json");
    std::fs::write(
        dir.join("case.top"),
        "16 2 5->3\nAACCGGAA type=RNA circular=false\nUUCCGGUU type=RNA circular=false\n",
    )
    .expect("top");
    let (e, notes) = read(&dat);
    let e = e.unwrap_or_else(|| panic!("must resolve: {notes:?}"));
    assert_eq!(e.seats.len(), 1, "only the drawn cell");
    let s = &e.seats[0];
    assert_eq!(s.label, "Stem:0,1");
    assert_eq!(s.sites, vec![4, 5, 6, 7, 8, 9, 10, 11]);
    assert_eq!(s.frames.len(), 8);
    let nb: Vec<usize> = s.anchors.iter().map(|a| a.0).collect();
    assert_eq!(
        nb,
        vec![3, 12],
        "the carried nucleotide before the top strand, after the bottom one"
    );
    assert!((s.anchors[0].1[0][0] + 1.0).abs() < 1e-12, "the first dummy precedes the first frame");
    std::fs::remove_dir_all(&dir).ok();
}
