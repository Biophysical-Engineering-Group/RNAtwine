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
    // The E header line is the only placement the Python reader tolerates.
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
fn stamping_a_dat_leaves_the_header_and_every_body_row_untouched() {
    // The stamp must be additive to line 2 and invisible everywhere else.
    let src = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n4.0 5.0 6.0 0 0 1 1 0 0\n";
    let out = stamp_dat(src, &edited());
    let a: Vec<&str> = src.lines().collect();
    let b: Vec<&str> = out.lines().collect();
    assert_eq!(a.len(), b.len(), "the stamp changed the line count");
    assert_eq!(a[0], b[0]);
    assert_eq!(a[1], b[1]);
    assert_eq!(&a[3..], &b[3..], "a body row changed");
    assert!(b[2].starts_with("E = 0 0 0"), "the E line's own content must survive: {}", b[2]);
    assert!(b[2].contains("NON-ADOPTED"));
}

#[test]
fn an_annotated_dat_still_round_trips_through_the_rust_reader() {
    let dir = std::env::temp_dir().join("rnatwine-provenance-test");
    std::fs::create_dir_all(&dir).expect("scratch");
    let p = dir.join("stamped.dat");
    let src = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n1.5 2.5 3.5 0 0 1 1 0 0\n4.5 5.5 6.5 0 0 1 1 0 0\n";
    std::fs::write(&p, stamp_dat(src, &edited())).expect("write");

    let cfg = rnatwine_core::io::read_configuration(&p).expect("the stamped .dat must parse");
    assert_eq!(cfg.n(), 2, "the stamp was read as a particle");
    assert!((cfg.com.row(0)[0] - 1.5).abs() < 1e-15);
    assert!((cfg.com.row(1)[2] - 6.5).abs() < 1e-15);
    assert!((cfg.box_size[0] - 1000.0).abs() < 1e-12);
    std::fs::remove_file(&p).ok();
}

#[test]
fn re_stamping_replaces_rather_than_accumulates() {
    let src = "t = 0\nb = 1 1 1\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n";
    let once = stamp_dat(src, &edited());
    let twice = stamp_dat(&once, &edited());
    assert_eq!(once, twice, "a second stamp accumulated");
    let re = stamp_dat(&once, &Flags::adopted());
    assert!(re.lines().nth(2).expect("E line").contains("ADOPTED-PATH"));
    assert!(!re.lines().nth(2).expect("E line").contains("NON-ADOPTED"));
    assert_eq!(re.matches("# RNAtwine").count(), 1);
}

#[test]
fn the_pdb_remarks_land_after_the_title_and_before_the_atoms() {
    let pdb = "TITLE     RNAtwine 3HT\nATOM      1  P    A A   1       1.000   2.000   3.000  1.00  0.00           P\nTER\nEND\n";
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
        "RNAtwine NON-ADOPTED run: curl_scale: 0.100000 -> 1.000000 and capsules: true -> false";
    let w = wrap(s, 30);
    let rejoined = w.join(" ");
    for word in s.split_whitespace() {
        assert!(rejoined.contains(word), "wrapping lost {word:?}");
    }
    for l in &w {
        assert!(l.len() <= 30, "{l}");
    }
}
