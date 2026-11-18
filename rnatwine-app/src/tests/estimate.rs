//! What a relax is expected to take, from the law and from earlier relaxes.

use super::*;

fn rec(design: &str, what: &str, nt: usize, seconds: f64) -> Record {
    Record { design: design.into(), what: what.into(), nt, seconds }
}

#[test]
fn the_law_gives_the_times_it_was_fitted_to_within_its_spread() {
    // Nucleotides and seconds of the nine designs timed for the fit.
    let timed = [
        (91, 0.56),
        (118, 0.51),
        (152, 1.76),
        (206, 3.56),
        (317, 4.99),
        (491, 7.67),
        (638, 13.42),
        (968, 32.69),
        (1312, 25.80),
    ];
    for (nt, s) in timed {
        let ratio: f64 = s / by_size(nt);
        assert!(ratio < SPREAD + 0.02 && ratio > 1.0 / (SPREAD + 0.02), "{nt} nt: {ratio:.2}");
    }
}

#[test]
fn with_no_earlier_relax_the_law_stands_with_its_spread() {
    let e = expect("a", "Relax tile", 1000, &[]);
    assert!((e.seconds - by_size(1000)).abs() < 1e-9);
    assert!(
        (e.high / e.seconds - SPREAD).abs() < 1e-9 && (e.seconds / e.low - SPREAD).abs() < 1e-9
    );
    assert_eq!(e.same, 0);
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
fn the_lines_say_the_wait_before_and_the_time_against_it_during() {
    let fresh = Expect { seconds: 60.0, low: 33.0, high: 108.0, same: 0 };
    assert_eq!(ahead_line(&fresh), "about 1 min");
    assert_eq!(progress_line(42.0, &fresh), "0:42 of about 1 min");
    assert_eq!(progress_line(200.0, &fresh), "3:20 so far, longer than the 1 min expected");
    let again = Expect { same: 2, ..fresh };
    assert_eq!(ahead_line(&again), "about 1 min, as last time");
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
