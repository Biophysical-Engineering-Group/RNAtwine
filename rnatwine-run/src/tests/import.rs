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
