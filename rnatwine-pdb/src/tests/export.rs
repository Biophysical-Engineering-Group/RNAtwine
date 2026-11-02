//! The export timings' bookkeeping.

use crate::export::ExportTimings;

#[test]
fn the_reuse_timing_lines_do_not_price_a_placement_this_call_did_not_pay() {
    // The placement stages of a reused structure belong to an earlier call. Put in a
    // percentage against this call's total they would run to thousands of per cent and
    // describe nothing, so the reuse path reports them separately and says so.
    let t = ExportTimings {
        library_ms: 4.0,
        stacks_ms: 112.0,
        relief_ms: 1769.0,
        write_ms: 2.0,
        measure_ms: 3.0,
        pdb_total_ms: 5.0,
        placement_reused: true,
        ..ExportTimings::default()
    };
    let lines = t.lines();
    assert!(lines[0].contains("REUSED"), "{lines:?}");
    assert!(lines[0].contains("total 5 ms"), "{lines:?}");
    assert!(!lines[0].contains("relief 1769"), "the relief cost is not part of this total");
    assert!(lines[1].contains("relief 1769"), "{lines:?}");
    assert!(lines[1].contains("paid earlier"), "{lines:?}");

    // The single-pass path is unchanged: one line, percentages of its own total.
    let single = ExportTimings { placement_reused: false, pdb_total_ms: 1890.0, ..t };
    let lines = single.lines();
    assert!(!lines[0].contains("REUSED"), "{lines:?}");
    assert!(lines[0].contains("relief 1769"), "{lines:?}");
}
