//! The baked motif constants on their own: the template's entry order and slot pairs,
//! and the rung constant kept apart from the formed-test target it rounds to.
//!
//! The baked motif is `build_case`'s terminal fallback for the coarse family. Order is
//! asserted independently of the values, since a slot pair is an index and float
//! summation is not associative.

use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::units::KL_TARGET_NM;

#[test]
fn the_baked_motif_has_the_pythonic_entry_order() {
    // Six rungs, then A,B,A,B... per k. Float summation is not associative, so
    // order is asserted independently of the values.
    let t = klm::kl_template_3ht(6);
    use rnatwine_core::model::build::Strand::{I, J};
    let want: [((_, usize), (_, usize)); 16] = [
        ((I, 0), (J, 0)),
        ((I, 1), (J, 1)),
        ((I, 2), (J, 2)),
        ((I, 3), (J, 3)),
        ((I, 4), (J, 4)),
        ((I, 5), (J, 5)),
        ((I, 0), (J, 1)),
        ((I, 1), (J, 0)),
        ((I, 1), (J, 2)),
        ((I, 2), (J, 1)),
        ((I, 2), (J, 3)),
        ((I, 3), (J, 2)),
        ((I, 3), (J, 4)),
        ((I, 4), (J, 3)),
        ((I, 4), (J, 5)),
        ((I, 5), (J, 4)),
    ];
    for (i, (e, w)) in t.iter().zip(want.iter()).enumerate() {
        assert_eq!((e.a, e.b), *w, "entry {i}");
    }
    // The three families carry exactly three distinct values, with A longer
    // than B; that asymmetry is the handedness.
    const { assert!(klm::KL_3HT_DIAG_A_NM > klm::KL_3HT_DIAG_B_NM) };
    for k in 0..6 {
        assert_eq!(t[k].rest_nm, klm::KL_3HT_RUNG_NM);
    }
    for k in 0..5 {
        assert_eq!(t[6 + 2 * k].rest_nm, klm::KL_3HT_DIAG_A_NM);
        assert_eq!(t[6 + 2 * k + 1].rest_nm, klm::KL_3HT_DIAG_B_NM);
    }
}

#[test]
fn the_rung_constant_is_not_kl_target_nm() {
    // `KL_TARGET_NM` is the rung rounded to five significant figures; the two
    // serve different roles (formed-test target vs. rest length) and must not
    // be interchanged.
    let d = (klm::KL_3HT_RUNG_NM - KL_TARGET_NM).abs();
    assert!(d > 3.9e-5 && d < 4.1e-5, "expected the rounding gap, got {d:e}");
    assert_ne!(klm::KL_3HT_RUNG_NM, KL_TARGET_NM);
}
