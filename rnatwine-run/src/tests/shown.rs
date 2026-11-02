use super::*;

#[test]
fn the_drawing_says_it_is_not_relaxed_and_says_when_the_settings_moved() {
    let s = Shown::Initial { settings: "a".into(), imported: false };
    assert_eq!(s.label("a"), "INITIAL MODEL (not relaxed)");
    assert!(s.label("b").ends_with("settings changed since: Back to drawing redraws it"));
    assert!(!s.provisional());
}

#[test]
fn a_result_names_its_run_and_copies_and_a_redrawn_one_is_never_called_stale() {
    let one = Shown::Relaxed { run: 3, copies: 1, settings: Some("a".into()), quick: false };
    assert_eq!(one.label("a"), "RELAXED, run #3");
    assert!(one.label("b").ends_with("relax again to apply them"));
    let two = Shown::RelaxStart { run: 4, copies: 2, settings: None, quick: false };
    assert_eq!(two.label("anything"), "INITIAL ASSEMBLY (2 copies) of run #4 (not relaxed)");
}

#[test]
fn a_live_or_stopped_iterate_is_never_called_a_result() {
    let live = Shown::Live { n_iter: 12_400, drawn: true, phase: String::new() };
    assert_eq!(live.label("a"), "RELAXING: iteration 12,400, a live iterate, not a result");
    assert!(live.provisional());
    let staged =
        Shown::Live { n_iter: 400, drawn: true, phase: "rigid-body drive, stage 2 of 3".into() };
    assert_eq!(
        staged.label("a"),
        "RELAXING (rigid-body drive, stage 2 of 3): iteration 400, a live iterate, not a result"
    );
    let off = Shown::Live { n_iter: 7, drawn: false, phase: "final relax".into() };
    assert!(off.label("a").ends_with("does not fit the model shown"));
    let stop = Shown::Stopped { n_iter: 1_234_567, why: "canceled".into() };
    assert_eq!(
        stop.label("x"),
        "CANCELED at iteration 1,234,567: the last live iterate, not a result"
    );
    assert!(stop.provisional());
}

#[test]
fn an_edited_shape_says_it_is_not_relaxed_and_is_provisional() {
    let one = Shown::Edited { edits: 1 };
    assert_eq!(one.label(""), "EDITED (1 edit), not relaxed: the shape carried across the edit");
    assert!(Shown::Edited { edits: 3 }.label("").starts_with("EDITED (3 edits)"));
    assert!(one.provisional());
}

#[test]
fn a_quick_relax_says_it_is_approximate_and_points_to_a_full_relax() {
    let q = Shown::Relaxed { run: 5, copies: 1, settings: Some("a".into()), quick: true };
    assert_eq!(
        q.label("a"),
        "QUICK RELAX, run #5: approximate; Relax on the top bar for the final model"
    );
    let qa = Shown::Relaxed { run: 6, copies: 2, settings: None, quick: true };
    assert!(qa
        .label("a")
        .starts_with("QUICK RELAX OF THE ASSEMBLY (2 copies), run #6: approximate"));
    assert!(!q.provisional(), "a quick relax is a result, only an approximate one");
}

#[test]
fn an_imported_drawing_says_it_is_the_input_not_the_model() {
    let s = Shown::Initial { settings: "a".into(), imported: true };
    assert!(s.label("a").starts_with("AS IMPORTED (not relaxed)"));
    assert!(Shown::Initial { settings: "a".into(), imported: false }
        .label("a")
        .starts_with("INITIAL MODEL"));
}
