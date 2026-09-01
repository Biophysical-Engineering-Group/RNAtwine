//! Phase 9: the baked 3HT motif as the built-in default KL template.
//!
//! The user's requirement, twice stated, was that the 3HT reference "should not
//! need to be referred to all the time" and that the measured values should simply
//! be hard-coded as the motif. So `--reference` becomes an OVERRIDE and
//! `klm::kl_template_3ht` is `build_case`'s terminal fallback.
//!
//! # What is asserted here, and why each assertion is the one that matters
//!
//! * **The constants against a live lift.** The three baked values are compared
//!   against `kl_template` on 3HT's two closed loops, `0_1` and `0_2`. The
//!   comparison is to a few ULPs and NOT bitwise, which is a measurement rather
//!   than a concession — see `the_baked_motif_matches_a_live_lift_to_a_few_ulps`
//!   for the numbers that rule bit-identity out.
//! * **Precedence.** A design with its own closed loop must keep using it. Five
//!   registry designs have one, and their motifs differ from 3HT's by up to
//!   3.4e-03 nm; if the baked default displaced them, five designs' goldens would
//!   move. This is the test that stops a future change re-baselining them quietly.
//! * **No design errors for want of a template.** Every design in both real
//!   layouts builds with no reference and no template flag.
//!
//! # Tolerances
//!
//! `ULP_TOL_NM` is stated at its definition with the measurement behind it.
//! Geometry elsewhere is compared exactly, because a template entry's slot pair is
//! an integer pair and its order is an index.

use std::path::PathBuf;

use rnatwine_core::io::{elastic_build as eb, pyfurnace_pk as pk};
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateChoice, TemplateSource};
use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::units::{KL_TARGET_NM, OXU_TO_NM};

mod common;

/// Agreement bound between the baked constants and a live `kl_template` lift, nm.
///
/// **Bit-identity is not available and this is the measurement that shows it.**
/// `kl_template` computes each of the 16 rest lengths from its own `norm` over
/// different coordinates, so within one loop a family is not internally uniform:
/// on 3HT's `0_1` the six rungs occupy three distinct bit patterns spanning
/// 4.44e-16 nm, and the two closed loops `0_1` and `0_2` differ by up to
/// 1.33e-15 nm with **0 of 16** entries bitwise equal. The baked builder emits ONE
/// value per family, so the honest assertion is a few-ULP bound. 4e-15 is three
/// times the observed worst case — tight enough that a genuine change of geometry
/// (the smallest real difference in the registry is 5.55e-07 nm, eight orders
/// larger) could not hide under it.
const ULP_TOL_NM: f64 = 4e-15;

/// The triple for a design, from `RNATWINE_DESIGNS`.
fn design_files(name: &str) -> Option<(PathBuf, PathBuf, PathBuf)> {
    common::optional_design(name).map(|d| (d.dat, d.forces, d.txt))
}

/// Every design the configured registry holds; empty when there is none.
///
/// Discovered rather than declared: this crate ships no design data and names
/// no design, so a test that wants "all of them" asks the registry.
fn all_designs() -> Vec<String> {
    common::all_names()
}

/// The motif source design, by the one name this port is allowed to use.
///
/// `3HT` is the design the baked motif was measured from, and the three `f64`
/// constants in `model::kissing_loop` are named after it. Numbers measured from
/// a design are not the design, and those constants ship deliberately — so the
/// name survives here as the identifier of a shipped constant's provenance,
/// which is the only role any design name has in this repository.
const MOTIF_SOURCE: &str = "3HT";

/// The motif source's closed loops, with the coordinates they were measured in.
///
/// `None` when the design is not available, so every test that measures the
/// baked constants against their source skips rather than failing.
fn three_ht_closed() -> Option<(rnatwine_core::geom::Positions, Vec<pk::KissingLoop>)> {
    let d = common::optional_design(MOTIF_SOURCE)?;
    let pos = eb::read_configuration(&d.dat)
        .expect("the registry's motif source must have a readable .dat")
        .com
        .scaled(OXU_TO_NM);
    let pkf = pk::read_pseudoknots(&d.txt)
        .expect("the registry's motif source must have a readable .txt");
    let closed: Vec<pk::KissingLoop> = pkf
        .kissing_loops
        .iter()
        .filter(|k| !k.open_by_geometry_default(&pos))
        .cloned()
        .collect();
    Some((pos, closed))
}

#[test]
fn three_ht_has_exactly_two_closed_loops_and_they_are_the_motif_source() {
    let Some((_, closed)) = three_ht_closed() else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the motif source's closed loops"));
        return;
    };
    let keys: Vec<&str> = closed.iter().map(|k| k.key.as_str()).collect();
    assert_eq!(
        keys,
        vec!["0_1", "0_2"],
        "the provenance names these two keys"
    );
    for k in &closed {
        assert_eq!(
            k.pairs.len(),
            6,
            "KL {} must be 6 bp for a 16-entry template",
            k.key
        );
    }
}

#[test]
fn the_baked_motif_matches_a_live_lift_to_a_few_ulps() {
    // THE PROVENANCE ASSERTION. Both closed loops, every entry, against the baked
    // builder — and the ORDER and SLOT PAIRS exactly, since those are integers.
    let Some((pos, closed)) = three_ht_closed() else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the motif source's closed loops"));
        return;
    };
    let baked = klm::kl_template_3ht(6);
    assert_eq!(baked.len(), 16, "6 rungs + 5 + 5 diagonals");

    let mut worst = 0.0f64;
    for kl in &closed {
        let live = klm::kl_template(&pos, &kl.pairs);
        assert_eq!(live.len(), baked.len(), "KL {}", kl.key);
        for (i, (l, b)) in live.iter().zip(baked.iter()).enumerate() {
            // Entry order and slot pairs are indices: exact.
            assert_eq!(l.a, b.a, "KL {} entry {i}: slot a", kl.key);
            assert_eq!(l.b, b.b, "KL {} entry {i}: slot b", kl.key);
            let d = (l.rest_nm - b.rest_nm).abs();
            worst = worst.max(d);
            assert!(
                d <= ULP_TOL_NM,
                "KL {} entry {i}: baked {} vs live {} differs by {d:e} nm",
                kl.key,
                b.rest_nm,
                l.rest_nm
            );
        }
    }
    // Non-zero, and said so rather than implied away. If this ever reads 0.0 the
    // arithmetic has changed and the comment above needs re-measuring.
    assert!(
        worst > 0.0,
        "bit-identity would contradict the recorded measurement"
    );
    assert!(worst < ULP_TOL_NM);
}

#[test]
fn the_baked_motif_has_the_pythonic_entry_order() {
    // Six rungs, then A,B,A,B... per k. Float summation is not associative, so a
    // permuted list does not reproduce a total bit for bit — which is why the order
    // is asserted independently of the values.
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
    // And the three families carry exactly three distinct values, with A longer
    // than B — that asymmetry IS the handedness.
    assert!(klm::KL_3HT_DIAG_A_NM > klm::KL_3HT_DIAG_B_NM);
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
    // `KL_TARGET_NM` is the rung rounded to five significant figures, and the two
    // are used for different things: one is the formed-test target, the other a
    // rest length. Interchanging them would be a 4e-5 nm error introduced silently.
    let d = (klm::KL_3HT_RUNG_NM - KL_TARGET_NM).abs();
    assert!(
        d > 3.9e-5 && d < 4.1e-5,
        "expected the rounding gap, got {d:e}"
    );
    assert_ne!(klm::KL_3HT_RUNG_NM, KL_TARGET_NM);
}

#[test]
fn a_design_with_no_closed_loop_falls_back_to_the_baked_motif_with_no_error() {
    // THE USER'S CASE. These three have no closed loop of their own and no closed
    // bracket helix either; before Phase 9 each raised "no formed KL available for
    // a template" unless given a reference.
    for name in ["5HTA", "5HTB_3X", "6HBC_prog"] {
        let Some((dat, forces, txt)) = design_files(name) else {
            continue;
        };
        let case = build_case(&dat, &forces, &txt, &CaseOptions::new())
            .unwrap_or_else(|e| panic!("{name} must build with no reference: {e}"));
        assert_eq!(
            case.template_source
                .as_ref()
                .map(TemplateSource::is_baked_default),
            Some(true),
            "{name} should resolve to the baked motif, got {:?}",
            case.template_source
        );
        // And the template it received IS the baked one, entry for entry.
        let baked = klm::kl_template_3ht(6);
        assert_eq!(case.template.len(), baked.len(), "{name}");
        for (i, (g, b)) in case.template.iter().zip(baked.iter()).enumerate() {
            assert_eq!(g.a, b.a, "{name} entry {i}");
            assert_eq!(g.b, b.b, "{name} entry {i}");
            assert_eq!(g.rest_nm, b.rest_nm, "{name} entry {i}");
        }
    }
}

#[test]
fn a_designs_own_closed_loop_wins_over_the_baked_default() {
    // THE PRECEDENCE TEST — the one that stops a future change re-baselining five
    // designs. Each of these has a closed loop of its own whose motif differs from
    // 3HT's by a small but real amount, so "resolved to its own loop" is asserted
    // AND the difference is asserted non-zero: a test that only checked the
    // provenance label would still pass if the values were silently replaced.
    //
    // The deltas, measured at full precision against the baked motif:
    //   Box_straight_lids                    3.425e-03 nm
    //   Nanopore_8H_bKL                      3.044e-03 nm
    //   origami_base                         2.242e-03 nm
    //   interlinked_longer_stem_ss_assembly  5.441e-04 nm
    //   multilayer_interlinked               5.552e-07 nm
    let baked = klm::kl_template_3ht(6);
    for (name, want_min_delta) in [
        ("Box_straight_lids", 3.0e-3),
        ("Nanopore_8H_bKL", 3.0e-3),
        ("origami_base", 2.0e-3),
        ("interlinked_longer_stem_ss_assembly", 5.0e-4),
        ("multilayer_interlinked", 5.0e-7),
    ] {
        let Some((dat, forces, txt)) = design_files(name) else {
            continue;
        };
        let case = build_case(&dat, &forces, &txt, &CaseOptions::new())
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let src = case
            .template_source
            .as_ref()
            .expect("a source is always recorded");
        assert!(
            matches!(src, TemplateSource::ThisDesign { .. }),
            "{name} has its own closed loop and must use it, got {src:?}"
        );
        assert!(!src.is_baked_default(), "{name}");
        // Its motif genuinely differs from the baked one. Compared on the leading
        // entries the two templates share, since a design may declare longer loops.
        let n = case.template.len().min(baked.len());
        let worst = (0..n)
            .map(|i| (case.template[i].rest_nm - baked[i].rest_nm).abs())
            .fold(0.0f64, f64::max);
        assert!(
            worst >= want_min_delta,
            "{name}: expected its own motif to differ from the baked one by at least \
             {want_min_delta:e} nm, measured {worst:e} — if this dropped to ~0 the baked \
             default has displaced the design's own loop"
        );
    }
}

#[test]
fn three_ht_itself_resolves_to_its_own_loop_and_agrees_with_the_baked_motif() {
    // 3HT is the special case that ties the two halves together: it uses its OWN
    // loop (precedence), and that loop is where the baked constants came from, so
    // the two agree to a few ULPs. A regression in either direction shows up here.
    let Some((dat, forces, txt)) = design_files("3HT") else {
        return;
    };
    let case = build_case(&dat, &forces, &txt, &CaseOptions::new()).expect("3HT builds");
    let src = case.template_source.as_ref().expect("source");
    assert!(matches!(src, TemplateSource::ThisDesign { .. }), "{src:?}");
    let baked = klm::kl_template_3ht(6);
    let worst = case
        .template
        .iter()
        .zip(baked.iter())
        .map(|(g, b)| (g.rest_nm - b.rest_nm).abs())
        .fold(0.0f64, f64::max);
    assert!(worst <= ULP_TOL_NM, "3HT vs baked: {worst:e} nm");
}

#[test]
fn every_design_builds_with_no_reference_and_no_template_flag() {
    // The headline claim: no design fails for want of a template. Both real
    // layouts, default options, nothing supplied.
    let mut seen = 0;
    for name in all_designs() {
        let name = name.as_str();
        let Some((dat, forces, txt)) = design_files(name) else {
            continue;
        };
        seen += 1;
        let case = build_case(&dat, &forces, &txt, &CaseOptions::new())
            .unwrap_or_else(|e| panic!("{name} must build with no reference: {e}"));
        assert!(
            case.template_source.is_some(),
            "{name}: provenance must be recorded, never inferred"
        );
        assert!(!case.template.is_empty(), "{name}");
    }
    assert_eq!(
        seen,
        all_designs().len(),
        "every design the registry resolves must have been built"
    );
}

#[test]
fn an_explicit_reference_still_overrides_the_baked_default() {
    // The precedence that matters: a design whose registry entry names an
    // undeformed sibling must take its template from that sibling, not from the
    // baked motif. If the baked default displaced an explicit reference, every
    // golden generated under one would move.
    //
    // The design is chosen by that PROPERTY — "the registry declares a
    // reference for it" — rather than named here, because this repository ships
    // and names no design. Any registry that declares one exercises the rule.
    let Some(reg) = common::designs() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("explicit-reference precedence")
        );
        return;
    };
    let Some((name, _)) = reg
        .declared_references()
        .into_iter()
        .find(|(d, r)| d != r && reg.get(d).is_some() && reg.get(r).is_some())
    else {
        eprintln!(
            "SKIP: the configured registry declares no design-to-sibling reference, \
             so explicit-reference precedence has nothing to exercise. Add a \
             `[references]` entry to the registry file to turn this on."
        );
        return;
    };
    let d = common::optional_design(name).expect("the registry just named it");
    let (rd, rt) = d.reference.clone().expect("a declared reference");

    let bare =
        build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("bare build");
    let bare_src = bare.template_source.clone().expect("source");

    let opts = CaseOptions::new().with_reference(rd, rt);
    let with_ref = build_case(&d.dat, &d.forces, &d.txt, &opts).expect("referenced build");
    let ref_src = with_ref.template_source.clone().expect("source");

    assert!(
        matches!(ref_src, TemplateSource::Reference { .. }),
        "{name}: an explicit reference must win, got {ref_src:?}"
    );
    assert!(!ref_src.is_baked_default(), "{name}");
    // The two routes give DIFFERENT templates, which is why the precedence is
    // load-bearing rather than cosmetic.
    assert!(
        bare_src != ref_src,
        "{name}: the bare and referenced routes must not resolve the same template"
    );
}

#[test]
fn coarse_intra_no_longer_needs_a_reference_either() {
    // `coarse+intra`'s cross-half base is a coarse lift, so it used to refuse a
    // design with no formed loop anywhere. The baked motif IS a coarse lift, so it
    // serves as that base and this variant builds unaided too.
    let Some((dat, forces, txt)) = design_files("6HBC_prog") else {
        return;
    };
    let opts = CaseOptions {
        kl_template_source: TemplateChoice::CoarseIntra,
        ..CaseOptions::new()
    };
    let case =
        build_case(&dat, &forces, &txt, &opts).expect("coarse+intra must build with no reference");
    // Intra-half entries are APPENDED to the 16 cross-half ones, so the template is
    // longer than the baked motif — that is the evidence the base was used rather
    // than substituted for.
    assert!(
        case.template.len() > 16,
        "expected intra-half entries appended, got {}",
        case.template.len()
    );
    let baked = klm::kl_template_3ht(6);
    for (i, b) in baked.iter().enumerate() {
        assert_eq!(case.template[i].rest_nm, b.rest_nm, "cross-half entry {i}");
    }
}
