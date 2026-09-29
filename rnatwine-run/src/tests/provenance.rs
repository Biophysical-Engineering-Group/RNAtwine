use super::*;

fn edited() -> Flags {
    let mut f = Flags::adopted();
    f.curl_scale = 1.0;
    f.capsules = false;
    f
}

#[test]
fn an_adopted_run_says_adopted_and_a_changed_one_says_it_is_not() {
    assert!(dat_stamp(&Flags::adopted()).contains("ADOPTED-PATH"));
    assert!(!dat_stamp(&Flags::adopted()).contains("NON-ADOPTED"));

    let s = dat_stamp(&edited());
    assert!(s.contains("NON-ADOPTED"), "{s}");
    assert!(s.contains("NOT an adopted-path result"), "{s}");
    assert!(s.contains("curl_scale") && s.contains("capsules"), "{s}");
    assert!(s.contains("1.000000") && s.contains("false"), "{s}");
}

#[test]
fn the_dat_stamp_is_exactly_one_line() {
    // One line so the sidecar's last line is the verdict, readable with `tail -1`.
    for f in [Flags::adopted(), edited()] {
        let s = dat_stamp(&f);
        assert_eq!(s.lines().count(), 1, "the dat stamp must be one line: {s}");
    }
    let mut all = Flags::adopted();
    all.capsules = false;
    all.kl_coaxial = false;
    all.twist_term = false;
    all.curl_term = false;
    all.propeller_term = false;
    all.k_stack_scale = 0.9;
    all.curl_scale = 2.0;
    assert_eq!(dat_stamp(&all).lines().count(), 1);
}

#[test]
fn the_provenance_sidecar_sits_beside_the_dat_and_never_inside_it() {
    let dir = std::env::temp_dir().join("rnatwine-provenance-sidecar");
    std::fs::create_dir_all(&dir).expect("scratch");
    let p = dir.join("relaxed.dat");
    let src = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n";
    std::fs::write(&p, src).expect("write");
    write_dat_provenance(&p, &edited()).expect("sidecar");

    // The configuration is untouched, byte for byte.
    assert_eq!(std::fs::read_to_string(&p).expect("read"), src);

    let side = dat_provenance_path(&p);
    assert_eq!(side.file_name().expect("name"), "relaxed.dat.provenance.txt");
    let text = std::fs::read_to_string(&side).expect("the sidecar must exist");
    assert!(text.contains("NON-ADOPTED"), "{text}");
    assert!(text.contains("curl_scale"), "{text}");
    std::fs::remove_file(&p).ok();
    std::fs::remove_file(&side).ok();
}

#[test]
fn a_rendered_configuration_carries_no_comment_in_its_header() {
    // THE REGRESSION THIS FILE EXISTS FOR. An oxDNA configuration has no
    // comment syntax and its three header lines are positional. A `#` comment
    // appended to the `E =` line made `oxDNA_analysis_tools.describe` report
    // five configurations in a single-frame file, and oxView reject the
    // configuration and topology as incompatible. Nothing may put one back.
    let dir = std::env::temp_dir().join("rnatwine-provenance-header");
    std::fs::create_dir_all(&dir).expect("scratch");
    let p = dir.join("clean.dat");
    let src = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n";
    std::fs::write(&p, src).expect("write");
    write_dat_provenance(&p, &Flags::adopted()).expect("sidecar");

    let text = std::fs::read_to_string(&p).expect("read");
    for (i, line) in text.lines().take(3).enumerate() {
        assert!(!line.contains('#'), "header line {i} carries a comment: {line}");
    }
    // The `E =` line must be exactly its five tokens, or a positional reader
    // mis-measures the frame.
    let e: Vec<&str> = text.lines().nth(2).expect("E line").split_whitespace().collect();
    assert_eq!(e, vec!["E", "=", "0", "0", "0"], "the E line gained tokens");
    std::fs::remove_file(&p).ok();
    std::fs::remove_file(dat_provenance_path(&p)).ok();
}

#[test]
fn rewriting_the_sidecar_replaces_rather_than_accumulates() {
    let dir = std::env::temp_dir().join("rnatwine-provenance-rewrite");
    std::fs::create_dir_all(&dir).expect("scratch");
    let p = dir.join("twice.dat");
    std::fs::write(&p, "t = 0\nb = 1 1 1\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n").expect("w");

    write_dat_provenance(&p, &edited()).expect("first");
    write_dat_provenance(&p, &Flags::adopted()).expect("second");
    let text = std::fs::read_to_string(dat_provenance_path(&p)).expect("read");
    // A stale stamp describing different flags than the file beside it would be
    // worse than none: the second write must leave no trace of the first.
    assert!(text.contains("ADOPTED-PATH"), "{text}");
    assert!(!text.contains("NON-ADOPTED"), "{text}");
    assert!(!text.contains("curl_scale"), "the first write's deviations survived: {text}");

    // Byte-equal to writing the adopted stamp onto a path that never carried
    // another, which is the strongest statement of "replaces, not appends".
    let fresh = dir.join("fresh.dat");
    std::fs::write(&fresh, "t = 0\nb = 1 1 1\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n").expect("w");
    write_dat_provenance(&fresh, &Flags::adopted()).expect("fresh");
    assert_eq!(text, std::fs::read_to_string(dat_provenance_path(&fresh)).expect("read"));
    std::fs::remove_file(&fresh).ok();
    std::fs::remove_file(dat_provenance_path(&fresh)).ok();
    std::fs::remove_file(&p).ok();
    std::fs::remove_file(dat_provenance_path(&p)).ok();
}

#[test]
fn the_pdb_remarks_land_after_the_title_and_before_the_atoms() {
    let pdb = "TITLE     RNAtwine demo\nATOM      1  P    A A   1       1.000   2.000   3.000  1.00  0.00           P\nTER\nEND\n";
    let out = stamp_pdb(pdb, &edited());
    let lines: Vec<&str> = out.lines().collect();
    assert!(lines[0].starts_with("TITLE"), "{:?}", lines[0]);
    assert!(lines[1].starts_with("REMARK 250"), "{:?}", lines[1]);
    let first_atom = lines.iter().position(|l| l.starts_with("ATOM")).expect("atom");
    let last_remark = lines.iter().rposition(|l| l.starts_with("REMARK")).expect("remark");
    assert!(last_remark < first_atom, "a REMARK landed after the coordinates");
    for orig in pdb.lines() {
        assert!(out.contains(orig), "the stamp dropped {orig:?}");
    }
    assert_eq!(out.matches("ATOM  ").count(), 1, "the stamp duplicated an atom");
}

#[test]
fn every_remark_fits_the_pdb_record_width() {
    // A reader that parses columns will mis-split a long record.
    let mut f = Flags::adopted();
    f.k_diagonal_bend = Some(1234.5);
    f.kl_bend_balance_k = 1.0e5;
    f.curl_scale = 3.0;
    f.propeller_scale = 2.0;
    f.min_bp = 9;
    for r in pdb_remarks(&f) {
        assert!(r.len() <= 80, "REMARK is {} chars: {r}", r.len());
        assert!(r.starts_with("REMARK 250 "), "{r}");
    }
}

#[test]
fn the_pdb_and_dat_stamps_cannot_disagree_about_the_run() {
    // Both stamps come from the same provenance lines.
    for f in [Flags::adopted(), edited()] {
        let dat = dat_stamp(&f);
        let pdb = pdb_remarks(&f).join(" ");
        assert_eq!(
            dat.contains("NON-ADOPTED"),
            pdb.contains("NON-ADOPTED"),
            "the two stamps disagree for {f:?}"
        );
        for d in knobs::diff_from_adopted(&f) {
            assert!(dat.contains(d.name), "the .dat stamp omits {}", d.name);
            assert!(pdb.contains(d.name), "the PDB stamp omits {}", d.name);
        }
    }
}

#[test]
fn a_pdb_with_no_title_still_gets_its_remarks() {
    let out = stamp_pdb(
        "ATOM      1  P    A A   1       1.000   2.000   3.000  1.00  0.00           P\nEND\n",
        &edited(),
    );
    assert!(out.starts_with("REMARK 250"), "{out}");
    assert!(out.contains("ATOM"));
}

#[test]
fn wrapping_never_loses_a_word() {
    let s =
        "RNAtwine NON-ADOPTED run: curl_scale: 0.050000 -> 1.000000 and capsules: true -> false";
    let w = wrap(s, 30);
    let rejoined = w.join(" ");
    for word in s.split_whitespace() {
        assert!(rejoined.contains(word), "wrapping lost {word:?}");
    }
    for l in &w {
        assert!(l.len() <= 30, "{l}");
    }
}
