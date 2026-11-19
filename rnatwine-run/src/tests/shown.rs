use super::*;

#[test]
fn the_drawing_is_labelled_as_drawn_and_says_when_the_settings_moved() {
    let s = Shown::Initial { settings: "a".into(), imported: false };
    assert_eq!(s.label("a"), "AS DRAWN");
    assert_eq!(s.label("b"), "AS DRAWN  |  settings changed: Drawing redraws it");
    assert!(!s.provisional());
}

#[test]
fn a_result_names_its_run_and_copies_and_says_when_the_settings_moved() {
    let one = Shown::Relaxed { run: 3, copies: 1, settings: Some("a".into()), quick: false };
    assert_eq!(one.label("a"), "RELAXED, run #3");
    assert!(one.label("b").ends_with("settings changed: relax to apply them"));
    let two = Shown::RelaxStart { run: 4, copies: 2, settings: None, quick: false };
    assert_eq!(two.label("anything"), "ASSEMBLY AT ITS START (2 copies), run #4");
    let start = Shown::RelaxStart { run: 4, copies: 1, settings: None, quick: false };
    assert_eq!(start.label("anything"), "AS DRAWN, run #4");
}

#[test]
fn a_relax_in_progress_or_stopped_gives_its_iteration_and_is_provisional() {
    let live = Shown::Live { n_iter: 12_400, drawn: true, phase: String::new() };
    assert_eq!(live.label("a"), "RELAXING: iteration 12,400");
    assert!(live.provisional());
    let staged =
        Shown::Live { n_iter: 400, drawn: true, phase: "rigid-body drive, stage 2 of 3".into() };
    assert_eq!(staged.label("a"), "RELAXING (rigid-body drive, stage 2 of 3): iteration 400");
    let off = Shown::Live { n_iter: 7, drawn: false, phase: "final relax".into() };
    assert!(off.label("a").ends_with("not drawn: another model is on screen"));
    let stop = Shown::Stopped { n_iter: 1_234_567, why: "canceled".into() };
    assert_eq!(stop.label("x"), "CANCELED at iteration 1,234,567");
    assert!(stop.provisional());
}

#[test]
fn an_edited_shape_says_it_is_not_yet_relaxed_and_is_provisional() {
    let one = Shown::Edited { edits: 1 };
    assert_eq!(one.label(""), "EDITED (1 edit), not yet relaxed");
    assert!(Shown::Edited { edits: 3 }.label("").starts_with("EDITED (3 edits)"));
    assert!(one.provisional());
}

#[test]
fn a_quick_relax_is_named_as_one() {
    let q = Shown::Relaxed { run: 5, copies: 1, settings: Some("a".into()), quick: true };
    assert_eq!(q.label("a"), "QUICK RELAX, run #5");
    let qa = Shown::Relaxed { run: 6, copies: 2, settings: None, quick: true };
    assert_eq!(qa.label("a"), "QUICK RELAX OF THE ASSEMBLY (2 copies), run #6");
    assert!(!q.provisional(), "a quick relax is a result");
}

#[test]
fn an_imported_design_is_labelled_as_imported() {
    let s = Shown::Initial { settings: "a".into(), imported: true };
    assert_eq!(s.label("a"), "AS IMPORTED");
}

#[test]
fn no_label_shouts_a_negation_or_names_an_iterate() {
    let all = [
        Shown::Initial { settings: "a".into(), imported: false },
        Shown::Initial { settings: "a".into(), imported: true },
        Shown::Relaxed { run: 1, copies: 3, settings: Some("a".into()), quick: true },
        Shown::RelaxStart { run: 1, copies: 3, settings: None, quick: false },
        Shown::Live { n_iter: 9, drawn: false, phase: "final relax".into() },
        Shown::Stopped { n_iter: 9, why: "failed".into() },
        Shown::Edited { edits: 2 },
        Shown::Placed { blocks: 4, copies: 16 },
    ];
    for s in all {
        let t = s.label("b");
        for word in ["NOT", "iterate", "not a result", "top bar"] {
            assert!(!t.contains(word), "{word:?} in {t:?}");
        }
    }
}

#[test]
fn blocks_placed_name_their_blocks_and_copies_and_are_drawn_as_a_start() {
    let p = Shown::Placed { blocks: 4, copies: 16 };
    assert_eq!(p.label("a"), "BLOCKS PLACED (4 blocks, 16 copies), not yet relaxed");
    assert!(!p.provisional());
}
