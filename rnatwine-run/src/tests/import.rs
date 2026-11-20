use super::*;

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-import-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

/// A 5-bp hairpin closing a 7-nt loop, drawn as a ladder (0.4 nm steps, partners 1.02 nm
/// apart on antiparallel `a1`), then a separate 3-nt strand far away. Angstrom.
fn hairpin() -> (Vec<char>, Vec<oxframe::Frame>) {
    let seq: Vec<char> = "GCGCAGAUGGUUUGCGCAAA".chars().collect();
    let mut f = Vec::new();
    let fr =
        |site: Vec3, a1: Vec3, a3: Vec3| oxframe::Frame { site, a1, a3, fit_rms: 0.0, n_fit: 0 };
    for k in 0..5 {
        f.push(fr([0.0, 0.0, 4.0 * k as f64], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]));
    }
    for k in 0..7 {
        let t = std::f64::consts::PI * (k as f64 + 1.0) / 8.0;
        f.push(fr(
            [4.0 * t.sin(), 5.1 - 5.1 * t.cos(), 20.0 + 4.0 * t.sin()],
            [0.0, 0.0, -1.0],
            [0.0, 1.0, 0.0],
        ));
    }
    for k in 0..5 {
        f.push(fr([0.0, 10.2, 4.0 * (4 - k) as f64], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]));
    }
    for k in 0..3 {
        f.push(fr([80.0, 0.0, 4.0 * k as f64], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]));
    }
    (seq, f)
}

fn pdb_text(seq: &[char], frames: &[oxframe::Frame], chains: &[(char, usize)]) -> String {
    let mut s = String::new();
    let (mut serial, mut k) = (0, 0);
    for &(chain, len) in chains {
        for r in 0..len {
            for (name, x) in oxframe::place(seq[k], &frames[k]) {
                serial += 1;
                let nm = if name.len() < 4 { format!(" {name:<3}") } else { name.clone() };
                let _ = writeln!(
                    s,
                    "ATOM  {serial:>5} {nm:<4} {:>3} {chain}{:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {:>2}",
                    seq[k], r + 1, x[0], x[1], x[2], &name[..1]
                );
            }
            k += 1;
        }
    }
    s + "END\n"
}

#[test]
fn a_pdb_imports_to_a_design_folder_with_its_stem_strands_and_a_connector_candidate() {
    let (seq, f) = hairpin();
    let dir = scratch("pdb");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', 17), ('B', 3)])).expect("write");
    let r = import(&Input::Structure(pdb), &ImportOptions::default()).expect("imports");
    assert_eq!(r.strand_lengths, [17, 3], "the chain change is a strand break");
    assert!(r.oxrna_export, "templates placed exactly read as an oxRNA export");
    assert_eq!(r.pair_source, "inferred");
    assert_eq!(r.stems, [(0, 16), (1, 15), (2, 14), (3, 13), (4, 12)]);
    assert!(r.loops.is_empty());
    assert_eq!(r.candidates, [(5, 11)], "the 7-nt hairpin loop");
    let pk = rnatwine_core::io::pyfurnace_pk::read_pseudoknots(&r.paths.txt).expect("txt reads");
    assert_eq!(pk.structure.as_deref(), Some("(((((.......)))))&..."));
    let m = std::fs::read_to_string(&r.manifest).expect("manifest");
    let t: toml::Table = m.parse().expect("manifest is TOML");
    assert_eq!(t["origin"].as_array().expect("origin")[17].as_str(), Some("B:1 A"));
    assert_eq!(
        t["candidate"].as_array().expect("candidates")[0]["sequence"].as_str(),
        Some("GAUGGUU")
    );
}

#[test]
fn a_site_can_be_named_by_the_pdb_numbering_and_a_dot_bracket_overrides_inference() {
    let (seq, f) = hairpin();
    let dir = scratch("site");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', 17), ('B', 3)])).expect("write");
    // 17 + 3 positions, the break where the structure has it; a 4-bp stem this time.
    let opts = ImportOptions {
        sites: vec![("up".into(), "A:7-12".into())],
        dot_bracket: Some("((((.........))))&...".into()),
        ..Default::default()
    };
    let r = import(&Input::Structure(pdb.clone()), &opts).expect("imports");
    assert_eq!(r.pair_source, "dot-bracket");
    assert_eq!(r.stems.len(), 4);
    assert_eq!(r.halves, [HalfLoop { key: "up".into(), range: (6, 11) }]);
    let bad =
        ImportOptions { dot_bracket: Some("((((.........)))).&..".into()), ..Default::default() };
    assert!(import(&Input::Structure(pdb.clone()), &bad).is_err(), "a break in the wrong place");
    let taken = ImportOptions {
        sites: vec![("a".into(), "0-2".into()), ("a".into(), "3-4".into())],
        ..Default::default()
    };
    assert!(import(&Input::Structure(pdb), &taken).is_err(), "duplicate site keys");
}

#[test]
fn a_legacy_oxrna_configuration_imports_the_same_design_as_its_pdb() {
    let (seq, f) = hairpin();
    let dir = scratch("oxrna");
    // Legacy files list each strand 3' to 5': strand 1 is nucleotides 16..0, strand 2 19..17.
    let file_order: Vec<usize> = (0..17).rev().chain((17..20).rev()).collect();
    let mut top = String::from("20 2\n");
    let mut dat = String::from("t = 0\nb = 100 100 100\nE = 0 0 0\n");
    let ox = rnatwine_core::units::OXU_TO_ANG;
    for (row, &i) in file_order.iter().enumerate() {
        let (strand, first, last) = if i < 17 { (1, 0, 16) } else { (2, 17, 19) };
        // 3' neighbour is the previous row of the same strand, 5' neighbour the next.
        let n3 = if i == last { -1 } else { row as i64 - 1 };
        let n5 = if i == first { -1 } else { row as i64 + 1 };
        let _ = writeln!(top, "{strand} {} {n3} {n5}", seq[i]);
        let (s, a1, a3) = (f[i].site, f[i].a1, f[i].a3);
        let _ = writeln!(
            dat,
            "{} {} {} {} {} {} {} {} {} 0 0 0 0 0 0",
            s[0] / ox,
            s[1] / ox,
            s[2] / ox,
            a1[0],
            a1[1],
            a1[2],
            a3[0],
            a3[1],
            a3[2]
        );
    }
    std::fs::write(dir.join("c.top"), top).expect("write");
    std::fs::write(dir.join("c.dat"), dat).expect("write");
    let input = Input::from_paths(&[dir.join("c.dat")]).expect("a .dat with its .top");
    let r = import(&input, &ImportOptions { out_dir: Some(dir.join("out")), ..Default::default() })
        .expect("imports");
    assert_eq!(r.strand_lengths, [17, 3]);
    assert_eq!(r.stems, [(0, 16), (1, 15), (2, 14), (3, 13), (4, 12)], "reordered 5' to 3'");
    assert!(r.notes.iter().any(|n| n.contains("legacy")));
    let conf = rnatwine_core::io::elastic_build::read_configuration(&r.paths.dat).expect("dat");
    let x = conf.com.row(0);
    assert!(
        (x[0] * ox - f[0].site[0]).abs() < 1e-6 && (x[2] * ox - f[0].site[2]).abs() < 1e-6,
        "design index 0 is the 5' end"
    );
}

#[test]
fn numbering_in_sequence_is_within_one_chain_by_number_or_insertion_code() {
    let r = |chain: &str, number: i64, icode: char| pdbread::ReadResidue {
        id: pdbread::SourceId { chain: chain.into(), number, icode, name: "G".into() },
        base: 'G',
        atoms: Vec::new(),
    };
    assert!(in_sequence(&r("A", 9, ' '), &r("A", 10, ' ')));
    assert!(
        in_sequence(&r("A", 10, ' '), &r("A", 10, 'A'))
            && in_sequence(&r("A", 10, 'A'), &r("A", 11, ' '))
    );
    assert!(!in_sequence(&r("A", 154, ' '), &r("A", 1000, ' ')), "a jump in the numbering");
    assert!(!in_sequence(&r("A", 10, ' '), &r("B", 11, ' ')), "chains are never joined");
    assert!(!in_sequence(&r("A", 10, 'B'), &r("A", 10, 'A')));
}

#[test]
fn a_declined_lock_is_not_laid_and_the_report_carries_what_the_txt_has() {
    let (seq, f) = hairpin();
    let dir = scratch("unlock");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', 17), ('B', 3)])).expect("write");
    let r = import(&Input::Structure(pdb.clone()), &ImportOptions::default()).expect("imports");
    let txt = std::fs::read_to_string(&r.paths.txt).expect("txt");
    let lines: Vec<&str> = txt.lines().collect();
    let k = lines.iter().position(|l| *l == "Structure:").expect("structure line");
    assert_eq!(r.dot_bracket, lines[k + 1], "the report's dot-bracket is the file's");
    assert!(r.dot_bracket.contains('&'), "a strand break shows as &: {}", r.dot_bracket);
    // Declining every site declines every lock the fixture has, and never fails the import.
    let all: Vec<usize> = (0..r.n_nt).collect();
    let d = import(&Input::Structure(pdb), &ImportOptions { unlock: all, ..Default::default() })
        .expect("imports");
    assert!(d.locks.is_empty());
    assert_eq!(d.locks_declined.len(), r.locks.len());
}

#[test]
fn clearing_a_loop_leaves_its_sites_unpaired_and_the_strand_breaks_where_they_were() {
    // Design indices 3-5 pair with 12-10 as a loop; the & sits between 7 and 8, not counted.
    let db = "((.[[[..&..]]]..))";
    assert_eq!(clear_pairs(db, &[(3, 12), (4, 11), (5, 10)]), "((......&.......))");
    // The stem stays; indices past the end change nothing.
    assert_eq!(clear_pairs(db, &[(40, 41)]), db);
}

#[test]
fn unlock_ranges_read_and_print_back() {
    assert_eq!(parse_unlock("31-36").expect("range"), [31, 32, 33, 34, 35, 36]);
    assert_eq!(parse_unlock(" 7 ").expect("index"), [7]);
    assert!(parse_unlock("9-3").is_err() && parse_unlock("a-3").is_err());
    assert_eq!(site_ranges(&[31, 32, 33, 40, 1637, 1638]), "31-33, 40, 1637-1638");
    assert_eq!(site_ranges(&[]), "");
}

#[test]
fn choices_become_options_that_decline_exactly_what_was_unticked() {
    let (seq, f) = hairpin();
    let dir = scratch("choices");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', 17), ('B', 3)])).expect("write");
    let base = ImportOptions { sites: vec![("up".into(), "A:7-12".into())], ..Default::default() };
    let mut r = import(&Input::Structure(pdb), &base).expect("imports");
    // Untouched: the same options, still inferring.
    assert_eq!(options_with(&base, &r, &Choices::default()), base);
    // A loop and a lock laid by hand on the report: declining the loop clears its pairs from
    // the dot-bracket, declining the lock names its sites; a declined lock stays declined
    // unless restored.
    r.dot_bracket = "((.[[[..&..]]]..))".into();
    r.loops = vec![InferredLoop { fwd: (3, 5), rev: (10, 12), source: LoopSource::Frames }];
    let lock = Lock { sites: vec![14, 15], contacts: Vec::new(), reason: "test".into() };
    r.locks = vec![lock.clone()];
    r.locks_declined = vec![Lock { sites: vec![0, 1], ..lock }];
    let c = Choices { keep_loop: vec![false], keep_lock: vec![false], ..Default::default() };
    let o = options_with(&base, &r, &c);
    assert_eq!(o.dot_bracket.as_deref(), Some("((......&.......))"));
    assert_eq!(o.unlock, [0, 1, 14, 15]);
    assert_eq!(o.sites, base.sites, "everything else as imported");
    let back = Choices { restore_declined: vec![true], ..Default::default() };
    let o = options_with(&base, &r, &back);
    assert_eq!((o.dot_bracket, o.unlock), (None, Vec::<usize>::new()));
    // A hand edit alone is a new dot-bracket.
    let e = Choices { dot_bracket: "((.[[[..&..]]]..)).".into(), ..Default::default() };
    assert_eq!(options_with(&base, &r, &e).dot_bracket.as_deref(), Some("((.[[[..&..]]]..))."));
}

#[test]
fn cage_schemes_read_and_print_back() {
    for c in [CageScheme::Cores, CageScheme::Contacts, CageScheme::Interactions] {
        assert_eq!(CageScheme::parse(c.name()).expect("reads"), c);
    }
    assert_eq!(CageScheme::default(), CageScheme::Cores);
    let e = CageScheme::parse("rigid").expect_err("unknown scheme");
    assert!(e.to_string().contains("cores, contacts or interactions"), "{e}");
}

#[test]
fn the_fixture_loop_is_one_rigid_interaction_cluster_and_the_stems_stay_free() {
    // The fixture's 7-nt loop is drawn on a 5 A arc, bases 4 A apart, so each stacks on the
    // next two: seven anchored nucleotides, past the module threshold but under the contact
    // scheme's nine unpaired. The stems and the far strand are not locked.
    let (seq, f) = hairpin();
    let dir = scratch("cage");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', 17), ('B', 3)])).expect("write");
    let contacts = ImportOptions { cage: CageScheme::Contacts, ..Default::default() };
    let d = import(&Input::Structure(pdb.clone()), &contacts).expect("imports");
    assert!(d.locks.is_empty(), "contact scheme: {:?}", d.locks);
    let t0: toml::Table =
        std::fs::read_to_string(&d.manifest).expect("manifest").parse().expect("TOML");
    assert!(t0["summary"].get("cage").is_none(), "a contact-scheme manifest is as before");
    let opts = ImportOptions { cage: CageScheme::Interactions, ..Default::default() };
    let r = import(&Input::Structure(pdb), &opts).expect("imports");
    assert_eq!(r.locks.len(), 1, "{:?}", r.locks);
    assert_eq!(r.locks[0].sites, (5..=11).collect::<Vec<_>>());
    assert_eq!(r.cage, CageScheme::Interactions);
    let t: toml::Table =
        std::fs::read_to_string(&r.manifest).expect("manifest").parse().expect("TOML");
    assert_eq!(t["summary"]["cage"].as_str(), Some("interactions"));
}

#[test]
fn every_core_is_locked_by_default_and_a_connector_site_is_left_to_its_join() {
    // The fixture's 7-nt loop is too small for the contact scheme and the interaction scheme
    // takes it at their thresholds only; by default any cluster the structure holds is locked.
    let (seq, f) = hairpin();
    let dir = scratch("cores");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', 17), ('B', 3)])).expect("write");
    let r = import(&Input::Structure(pdb.clone()), &ImportOptions::default()).expect("imports");
    assert_eq!(r.cage, CageScheme::Cores);
    assert_eq!(r.locks.len(), 1, "{:?}", r.locks);
    assert!((5..=11).all(|x| r.locks[0].sites.contains(&x)), "the loop, whole: {:?}", r.locks);
    assert!(r.locks[0].sites.iter().all(|&x| x < 17), "the far strand is not held");
    let t: toml::Table =
        std::fs::read_to_string(&r.manifest).expect("manifest").parse().expect("TOML");
    assert_eq!(t["summary"]["cage"].as_str(), Some("cores"));
    // Named as a connector site, the loop is the join's: no lock reaches into it.
    let site = ImportOptions { sites: vec![("up".into(), "5-11".into())], ..Default::default() };
    let s = import(&Input::Structure(pdb), &site).expect("imports");
    assert_eq!(s.halves, [HalfLoop { key: "up".into(), range: (5, 11) }]);
    assert!(s.locks.is_empty(), "{:?}", s.locks);
}

#[test]
fn overlapping_locks_merge_and_disjoint_ones_stay_apart() {
    let l =
        |s: &[usize], why: &str| Lock { sites: s.to_vec(), contacts: vec![], reason: why.into() };
    let m = merge_locks(vec![l(&[1, 2, 3], "a"), l(&[10, 11], "b")], vec![l(&[3, 4], "pocket")]);
    assert_eq!(m.len(), 2);
    assert_eq!(m[0].sites, [1, 2, 3, 4]);
    assert_eq!(m[0].reason, "a; pocket");
    assert_eq!(m[1].sites, [10, 11]);
}

fn comparison(n_severe: usize, n_residues: usize) -> Comparison {
    let rebuild = rnatwine_pdb::quality::Quality { n_severe, n_residues, ..Default::default() };
    Comparison {
        input: None,
        rebuild,
        c1_rms: None,
        rebuild_path: PathBuf::new(),
        coarse_contacts: (0, Vec::new()),
    }
}

#[test]
fn a_rebuild_with_helices_drawn_through_each_other_is_recorded_and_warned_at_relax() {
    let d = scratch("untrustworthy");
    let dat = d.join("tile.dat");
    let manifest = d.join("tile.import.toml");
    std::fs::write(&manifest, "# header line\nnotes = []\n").expect("manifest");
    // 512 severe clashes in 968 nt: far above the bar.
    let bad = comparison(512, 968);
    assert!(bad.untrustworthy_line().is_some());
    record_rebuild(&manifest, &bad).expect("record");
    let text = std::fs::read_to_string(&manifest).expect("read");
    assert!(text.starts_with("# header line\n"), "the header comment is kept");
    let w = untrustworthy_input(&dat).expect("the relax repeats the warning");
    assert!(w.contains("512 severe atom clashes"), "{w}");
    // A clean rebuild records the count and warns nothing.
    let clean = comparison(2, 158);
    assert!(clean.untrustworthy_line().is_none(), "2 in 158 nt is a deposit's tight packing");
    record_rebuild(&manifest, &clean).expect("record");
    assert!(untrustworthy_input(&dat).is_none());
    // No manifest: not an import.
    assert!(untrustworthy_input(&d.join("other.dat")).is_none());
}

#[test]
fn a_site_keyed_by_digits_is_namespaced_and_others_are_kept() {
    assert_eq!(site_key("1"), "x1");
    assert_eq!(site_key("10"), "x10");
    assert_eq!(site_key("A"), "A");
    assert_eq!(site_key("xA"), "xA");
    assert_eq!(site_key("1a"), "1a");
}

/// Two hairpins on one strand, stems (0-2 / 10-12) and (20-22 / 30-32), loops 3-9 and 23-29,
/// with `pairing` letters at 5, 6 and 26, 27.
fn two_loops(pairing: [char; 4]) -> (Vec<char>, Vec<bool>, Vec<(usize, usize)>) {
    let mut seq = vec!['A'; 33];
    for (i, j) in [(0, 12), (1, 11), (2, 10), (20, 32), (21, 31), (22, 30)] {
        seq[i] = 'G';
        seq[j] = 'C';
    }
    [seq[5], seq[6], seq[26], seq[27]] = pairing;
    let stems = vec![(0, 12), (1, 11), (2, 10), (20, 32), (21, 31), (22, 30)];
    (seq, vec![true; 32], stems)
}

#[test]
fn a_short_watson_crick_pairing_between_two_loops_is_locked_with_both_loops() {
    let none = std::collections::BTreeSet::new();
    let (seq, linked, stems) = two_loops(['G', 'C', 'G', 'C']);
    let helix = vec![vec![(5, 27), (6, 26)]];
    let got = crossing_locks(&seq, &linked, |_| true, &helix, &stems, &none);
    assert_eq!(got.len(), 1);
    // Each loop whole, with the stem pair closing it, so the lock meets the model at stems.
    let want: Vec<usize> = (2..=10).chain(22..=30).collect();
    assert_eq!(got[0].sites, want);
    assert_eq!(got[0].contacts, [(5, 27), (6, 26)]);
    assert!(got[0].reason.starts_with("2 crossing pair(s) 5-6 / 26-27"), "{}", got[0].reason);
    // One pair, a G-U in the run, no atoms, or already locked: nothing new.
    let one = vec![vec![(6, 26)]];
    assert!(crossing_locks(&seq, &linked, |_| true, &one, &stems, &none).is_empty());
    let (wob, _, _) = two_loops(['G', 'U', 'G', 'C']);
    assert!(crossing_locks(&wob, &linked, |_| true, &helix, &stems, &none).is_empty());
    assert!(crossing_locks(&seq, &linked, |i| i != 26, &helix, &stems, &none).is_empty());
    let held: std::collections::BTreeSet<usize> = [5, 6, 26, 27].into_iter().collect();
    assert!(crossing_locks(&seq, &linked, |_| true, &helix, &stems, &held).is_empty());
}

#[test]
fn a_crossing_lock_joins_the_locks_it_touches_and_leaves_the_rest_in_order() {
    let l =
        |s: &[usize], why: &str| Lock { sites: s.to_vec(), contacts: vec![], reason: why.into() };
    // Overlapping found locks stay as found: only a new lock merges.
    let found = vec![l(&[20, 21], "c"), l(&[1, 2, 3], "a"), l(&[3, 4], "b")];
    assert_eq!(add_locks(found.clone(), vec![]), found);
    let got = add_locks(found, vec![l(&[2, 21], "x"), l(&[40, 41], "y")]);
    assert_eq!(got.len(), 3);
    assert_eq!(got[0].sites, [1, 2, 3, 20, 21]);
    assert_eq!(got[0].reason, "c; a; x");
    assert_eq!(got[1].sites, [3, 4]);
    assert_eq!(got[2].sites, [40, 41]);
}

/// A 44-nt strand on a gentle helix (any layout serves a given dot-bracket): a duplex with a
/// 9-nt bulge whose last four nucleotides (9-12) kiss a 7-nt hairpin loop (35-38).
fn bulge_and_hairpin() -> (Vec<char>, Vec<oxframe::Frame>) {
    // Stems G/C, the kissing nucleotides AACC and GGUU, the rest A.
    let mut seq: Vec<char> = HIH_DB
        .chars()
        .map(|c| {
            if c == '(' {
                'G'
            } else if c == ')' {
                'C'
            } else {
                'A'
            }
        })
        .collect();
    for (i, c) in
        [(9, 'A'), (10, 'A'), (11, 'C'), (12, 'C'), (35, 'G'), (36, 'G'), (37, 'U'), (38, 'U')]
    {
        seq[i] = c;
    }
    let f = (0..seq.len())
        .map(|i| {
            let t = i as f64 * 0.6;
            oxframe::Frame {
                site: [12.0 * t.cos(), 12.0 * t.sin(), 3.5 * i as f64],
                a1: [-t.cos(), -t.sin(), 0.0],
                a3: [0.0, 0.0, 1.0],
                fit_rms: 0.0,
                n_fit: 0,
            }
        })
        .collect();
    (seq, f)
}

const HIH_DB: &str = "((((.....[[[[((((....))))))))((((..]]]].)))).";

#[test]
fn a_bulge_kissing_a_hairpin_loop_imports_as_a_hih_loop() {
    let (seq, f) = bulge_and_hairpin();
    assert_eq!(seq.len(), HIH_DB.len());
    let dir = scratch("hih");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', seq.len())])).expect("write");
    let opts = ImportOptions { dot_bracket: Some(HIH_DB.into()), ..Default::default() };
    let r = import(&Input::Structure(pdb.clone()), &opts).expect("imports");
    assert_eq!(r.loops.len(), 1);
    assert_eq!(r.loop_class, [Some(kl_context::KlClass::Hih)]);
}

#[test]
fn a_site_may_name_a_bulge_strands_kissing_nucleotides() {
    // The hand-in-hand loop's bulge half is declared as a site, as its hairpin half is.
    let (seq, f) = bulge_and_hairpin();
    let dir = scratch("hih-site");
    let pdb = dir.join("tile.pdb");
    std::fs::write(&pdb, pdb_text(&seq, &f, &[('A', seq.len())])).expect("write");
    let stems: String = HIH_DB.chars().map(|c| if "[]".contains(c) { '.' } else { c }).collect();
    let opts = ImportOptions {
        dot_bracket: Some(stems),
        sites: vec![("R".into(), "9-12".into()), ("L".into(), "A:36-39".into())],
        ..Default::default()
    };
    let r = import(&Input::Structure(pdb), &opts).expect("imports");
    assert_eq!(
        r.halves,
        [
            HalfLoop { key: "R".into(), range: (9, 12) },
            HalfLoop { key: "L".into(), range: (35, 38) }
        ]
    );
    let pk = rnatwine_core::io::pyfurnace_pk::read_pseudoknots(&r.paths.txt).expect("txt reads");
    let keys: Vec<&str> = pk.incomplete.iter().map(|(k, _)| k.as_str()).collect();
    assert_eq!(keys, ["R", "L"]);
    // On the design's stems the bulge site reads as a hand-in-hand strand half.
    let partner = kl_context::partner_of(seq.len(), &r.stems);
    let linked: Vec<bool> = (0..seq.len()).map(|i| i + 1 < seq.len()).collect();
    let s = kl_context::half_site((9, 12), &partner, &linked).expect("a bulge");
    assert!(kl_context::is_hih_strand_half(&s), "{s:?}");
}

#[test]
fn a_rebuild_too_wide_for_pdb_columns_is_written_as_mmcif() {
    // Positions are nm; the span is read in A (x10). 1200 nm is 12,000 A, past the 10,999.998 A
    // the columns hold; read as oxDNA units (x8.518) it was 10,222 A and went to a PDB the
    // writer then refused.
    let rows = [[0.0, 0.0, 0.0], [1200.0, 1.0, -1.0]];
    let pos = rnatwine_core::geom::Positions::from_rows(&rows);
    assert!((largest_span_a(&pos) - 12_000.0).abs() < 1e-9);
    assert_eq!(rebuild_extension(false, largest_span_a(&pos)), "cif");
    let small = rnatwine_core::geom::Positions::from_rows(&[[0.0; 3], [100.0, 0.0, 0.0]]);
    assert_eq!(rebuild_extension(false, largest_span_a(&small)), "pdb");
    assert_eq!(rebuild_extension(true, largest_span_a(&small)), "cif");
}
