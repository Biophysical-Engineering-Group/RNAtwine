use super::*;

#[test]
fn a_tally_counts_a_record_once_and_keeps_the_reading_lowest_against_its_top() {
    let mut t = BarrierTally::new("curl");
    t.record(&[("axis_cos", 0.9, 0.5), ("facing_perp_nm", 0.3, 0.2)]);
    assert!(t.clone().finish().is_none(), "a record above every top is not at a barrier");
    t.record(&[("axis_cos", 0.45, 0.5), ("facing_perp_nm", 0.1, 0.2)]);
    t.record(&[("axis_gap", f64::NAN, 0.15)]);
    let b = t.finish().expect("two records at a barrier");
    assert_eq!((b.term, b.n), ("curl", 2));
    assert_eq!((b.quantity, b.reading, b.top), ("axis_gap", 0.0, 0.15));
}

#[test]
fn the_line_names_every_term_and_the_total() {
    assert_eq!(line(&[]), "0 records with W < 1");
    let b = [
        BarrierCount { term: "twist", n: 3, quantity: "rung_perp_nm", reading: 0.1994, top: 0.2 },
        BarrierCount { term: "curl", n: 1, quantity: "facing_perp_nm", reading: 0.19998, top: 0.2 },
    ];
    assert_eq!(
        line(&b),
        "4 record(s) with W < 1 (twist: 3, rung_perp_nm 0.1994 vs 0.2000; curl: 1, facing_perp_nm 0.2000 vs 0.2000)"
    );
}
