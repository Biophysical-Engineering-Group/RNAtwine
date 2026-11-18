//! The About text carries the figures the model uses and none of the words the interface
//! avoids.

use super::*;

#[test]
fn the_distances_shown_are_the_ones_in_use() {
    let shown: std::collections::HashMap<_, _> = figures().into_iter().collect();
    assert_eq!(shown["crossover rest length"], "0.920 nm");
    assert_eq!(shown["helix capsule radius"], "1.00 nm");
    assert_eq!(shown["closest approach of two sites"], "0.28 nm");
    assert_eq!(shown["hard clash"], "below 0.26 nm");
    assert_eq!(shown["kT at 310 K"], "4.28 pN nm");
    assert_eq!(shown["180KL template"], "7PTQ");
    assert_eq!(figures().len(), 12);
}

#[test]
fn the_text_is_plain_prose() {
    let all: Vec<&str> = WHAT.iter().chain(&MODEL).chain(&CREDITS).copied().collect();
    for t in all {
        assert!(!t.contains("  "), "a doubled space, from a wrapped literal: {t:?}");
        assert!(t.ends_with('.') || CREDITS[..2].contains(&t), "a whole sentence: {t:?}");
        for word in ["NOT", "simply", "just ", "note that", "robust"] {
            assert!(!t.contains(word), "{word:?} in {t:?}");
        }
    }
    assert_eq!(CREDITS[0], "Cody Geary");
}
