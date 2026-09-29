use super::*;
use rnatwine_core::units as u;

#[test]
fn every_displayed_constant_is_the_compiled_one() {
    // Pins each row to its compiled source so a stale hand-typed copy
    // cannot be displayed.
    let rows = constants();
    let get = |n: &str| rows.iter().find(|r| r.name == n).expect(n).value;
    assert!((get("K_KL_PHYSICAL") - u::K_KL_PHYSICAL).abs() < f64::EPSILON);
    assert!((get("K_STACK") - u::K_STACK).abs() < f64::EPSILON);
    assert!((get("K_BACKBONE") - u::K_BACKBONE).abs() < f64::EPSILON);
    assert!((get("EI_STRAND") - u::EI_STRAND).abs() < f64::EPSILON);
    assert!((get("KL_TARGET_NM") - u::KL_TARGET_NM).abs() < f64::EPSILON);
    assert!((get("CROSSOVER_THRESHOLD_OXU") - u::CROSSOVER_THRESHOLD_OXU).abs() < f64::EPSILON);
    assert!((get("CROSSOVER_REST_NM") - u::CROSSOVER_REST_NM).abs() < f64::EPSILON);
}

#[test]
fn the_values_are_the_ones_the_brief_names() {
    // Independent of the constants module, so a drift in both together
    // is still caught.
    let rows = constants();
    let get = |n: &str| rows.iter().find(|r| r.name == n).expect(n).value;
    assert!((get("K_KL_PHYSICAL") - 3.0e4).abs() < 1e-9);
    assert!((get("K_STACK") - 3.0e5).abs() < 1e-9);
    assert!((get("K_BACKBONE") - 2.631e3).abs() < 1e-9);
    assert!((get("EI_STRAND") - 126.62).abs() < 1e-9);
    assert!((get("KL_TARGET_NM") - 1.0222).abs() < 1e-9);
    assert!((get("MIN_BP") - 6.0).abs() < 1e-9);
    assert!((get("CROSSOVER_REST_NM") - 0.920).abs() < 1e-9);

    let f = tuned_flags();
    let g = |n: &str| f.iter().find(|r| r.name == n).expect(n).value;
    assert!((g("curl_scale") - 0.05).abs() < 1e-9);
    assert!((g("propeller_scale") - 0.15).abs() < 1e-9);
    assert!((g("k_diagonal_bend") - 8065.0).abs() < 1e-9);
    assert!((g("k_stack_scale") - 0.25).abs() < 1e-9);
    assert!((g("kl_bend_balance_k") - 8.0e4).abs() < 1e-9);
}

#[test]
fn the_two_untraced_constants_are_flagged_as_such() {
    // Both must carry a warning provenance.
    let rows = constants();
    for n in ["K_BACKBONE", "EI_STRAND"] {
        let r = rows.iter().find(|r| r.name == n).expect(n);
        assert_eq!(
            r.provenance,
            Provenance::FittedUntracedTarget,
            "{n} must be marked as fitted against an untraced target"
        );
        assert!(r.provenance.warns(), "{n} must draw the user's attention");
        assert!(!r.note.is_empty(), "{n} must say why");
    }
}

#[test]
fn the_crossover_threshold_is_marked_as_a_reproduced_defect() {
    let rows = constants();
    let r = rows.iter().find(|r| r.name == "CROSSOVER_THRESHOLD_OXU").expect("row");
    assert_eq!(r.provenance, Provenance::ReproducedDefect);
    // The caveat must carry the consequence and the remedy, not just the
    // word "defect".
    assert!(r.note.contains("zero energy"), "the note must carry the consequence: {}", r.note);
    assert!(
        r.note.contains("1.15"),
        "the note must carry the threshold that classifies them: {}",
        r.note
    );
}

#[test]
fn no_out_of_scope_flag_is_offered_as_a_control() {
    // A config naming one of these is an error, so offering it in the UI
    // would promise something the config layer refuses.
    let names: Vec<&str> = tuned_flags().iter().map(|r| r.name).collect();
    for bad in rnatwine_core::config::OUT_OF_SCOPE_FLAGS {
        assert!(!names.contains(&bad), "out-of-scope flag {bad} is exposed");
    }
}

#[test]
fn the_retracted_and_test_only_export_options_are_not_offered() {
    let names: Vec<&str> = constants().iter().chain(tuned_flags().iter()).map(|r| r.name).collect();
    for bad in ["kl_relax_ends", "stack_axis_flip", "multistart", "trials"] {
        assert!(!names.contains(&bad), "{bad} must not be a control");
    }
}

#[test]
fn k_rep_is_not_offered_and_its_caveat_says_what_it_actually_does() {
    let names: Vec<&str> = tuned_flags().iter().map(|r| r.name).collect();
    assert!(!names.contains(&"k_rep"), "k_rep must not be a tunable row");
    assert!(K_REP_CAVEAT.contains("capsule"), "the caveat must name the real path");
    assert!(K_REP_CAVEAT.contains("NOT"), "the caveat must be unambiguous");
}
