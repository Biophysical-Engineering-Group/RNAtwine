//! What a relax is expected to take, from the law and from earlier relaxes.

use super::*;

fn rec(design: &str, what: &str, nt: usize, seconds: f64) -> Record {
    Record { design: design.into(), what: what.into(), nt, seconds }
}

#[test]
fn the_jobs_timed_again_fall_in_the_range_for_their_size() {
    // Nucleotides and this version's seconds (wall, default threads) for the five paper jobs
    // timed again: 5HTA tile, 6HBC_prog, 5HTB_3X sheet, 6HB-C dimer, Strip chain of eight.
    let timed = [(544, 12.8), (720, 18.5), (1312, 30.0), (1440, 282.4), (3928, 1054.2)];
    for (nt, s) in timed {
        let e = expect("x", "Relax tile", nt, &[]);
        // The range holds 80 % of the paper's runs; these sit in it or within a tenth of it.
        assert!(s > e.low / 1.1 && s < e.high * 1.1, "{nt} nt: {s} s against {e:?}");
    }
}

#[test]
fn with_no_earlier_relax_the_law_stands_with_its_range() {
    let e = expect("a", "Relax tile", 1000, &[]);
    assert!((e.seconds - by_size(1000)).abs() < 1e-9);
    assert!((e.low / e.seconds - LOW).abs() < 1e-9 && (e.high / e.seconds - HIGH).abs() < 1e-9);
    assert_eq!(e.same, 0);
    // The paper's line, for this version.
    let paper = PAPER_BASE_S * 1000f64.powf(EXPONENT);
    assert!((e.seconds / paper - SINCE_PAPER).abs() < 1e-9);
}

#[test]
fn another_designs_relaxes_scale_the_law_to_this_computer() {
    // A computer three times slower than the one the law was fitted on.
    let seen = [
        rec("b", "Relax tile", 400, 3.0 * by_size(400)),
        rec("c", "Relax tile", 900, 3.0 * by_size(900)),
    ];
    let e = expect("a", "Relax tile", 1000, &seen);
    assert!((e.seconds / by_size(1000) - 3.0).abs() < 1e-6);
    assert_eq!(e.same, 0);
}

#[test]
fn the_same_setups_earlier_relaxes_are_the_estimate() {
    let seen = [
        rec("a", "Relax tile", 1000, 40.0),
        rec("a", "Relax tile", 1000, 50.0),
        rec("a", "Relax tile", 1000, 44.0),
        // Not the same setup: more copies, or another design.
        rec("a", "Relax 6 copies", 6000, 900.0),
        rec("b", "Relax tile", 1000, 5.0),
    ];
    let e = expect("a", "Relax tile", 1000, &seen);
    assert_eq!((e.seconds, e.same), (44.0, 3));
    assert!(e.low <= 40.0 && e.high >= 50.0);
}

#[test]
fn a_duration_is_worded_as_coarsely_as_an_estimate_deserves() {
    assert_eq!(words(2.0), "under 5 s");
    assert_eq!(words(23.0), "25 s");
    assert_eq!(words(58.0), "1 min");
    assert_eq!(words(95.0), "1.5 min");
    assert_eq!(words(130.0), "2 min");
    assert_eq!(words(14.0 * 60.0 + 20.0), "14 min");
    assert_eq!(words(3600.0), "1 h");
    assert_eq!(words(4200.0), "1 h 10 min");
    assert_eq!(clock(42.4), "0:42");
    assert_eq!(clock(725.0), "12:05");
    assert_eq!(clock(3730.0), "1:02:10");
}

#[test]
fn a_range_is_worded_with_one_unit_where_it_can() {
    assert_eq!(span_words(30.0, 400.0), "30 s to 6.5 min");
    assert_eq!(span_words(130.0, 540.0), "2 to 9 min");
    assert_eq!(span_words(10.0, 40.0), "10 to 40 s");
    assert_eq!(span_words(2.0, 14.0), "under 15 s");
    assert_eq!(span_words(1000.0, 4600.0), "17 min to 1 h 20 min");
    assert_eq!(span_words(60.0, 62.0), "1 min");
}

#[test]
fn the_lines_say_the_wait_before_and_the_time_against_it_during() {
    let fresh = Expect { seconds: 60.0, low: 15.6, high: 228.0, same: 0 };
    assert_eq!(ahead_line(&fresh), "usually 15 s to 4 min");
    assert_eq!(progress_line(42.0, &fresh), "0:42 so far, usually 15 s to 4 min");
    assert_eq!(progress_line(300.0, &fresh), "5:00 so far, longer than the usual 15 s to 4 min");
    let again = Expect { seconds: 60.0, low: 48.0, high: 75.0, same: 2 };
    assert_eq!(ahead_line(&again), "about 1 min, as last time");
    assert_eq!(progress_line(42.0, &again), "0:42 of about 1 min");
    assert_eq!(progress_line(200.0, &again), "3:20 so far, longer than the 1 min last time");
}

#[test]
fn times_are_kept_across_sessions_and_a_damaged_line_is_passed_over() {
    let dir = std::env::temp_dir().join(format!("rnatwine-timings-{}", std::process::id()));
    let path = dir.join("timings.tsv");
    let mut t = Timings::load_from(Some(path.clone()));
    assert!(t.records.is_empty());
    t.push(rec("a", "Relax tile", 370, 5.5));
    t.push(rec("tab\tin name", "Relax 6 copies", 2220, 71.25));
    let mut text = std::fs::read_to_string(&path).expect("the file was written");
    text.push_str("not a record\n\t\t\t\n");
    std::fs::write(&path, text).expect("writable");
    let back = Timings::load_from(Some(path));
    assert_eq!(back.records.len(), 2);
    assert_eq!(back.records[0], rec("a", "Relax tile", 370, 5.5));
    assert_eq!(back.records[1].design, "tab in name");
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn no_more_than_the_limit_is_kept() {
    let mut t = Timings::load_from(None);
    for k in 0..KEPT + 7 {
        t.push(rec("a", "Relax tile", 100 + k, 1.0));
    }
    assert_eq!(t.records.len(), KEPT);
    assert_eq!(t.records[0].nt, 107);
}
