//! Tests for the baked 3HT motif as the built-in default kissing-loop template.
//!
//! `--reference` overrides the baked default; `klm::kl_template_3ht` is
//! `build_case`'s terminal fallback.
//!
//! The baked constants are compared to a live `kl_template` lift to a few ULPs,
//! not bitwise: `kl_template` computes each rest length from its own `norm`,
//! so the values are not bitwise uniform even within one loop.
//!
//! A design with its own closed loop must keep using it rather than the baked
//! default. Geometry is compared exactly elsewhere, because a template entry's
//! slot pair is an integer pair and its order is an index.

use std::path::PathBuf;

use rnatwine_core::io::{elastic_build as eb, pyfurnace_pk as pk};
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateChoice, TemplateSource};
use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::units::{KL_TARGET_NM, OXU_TO_NM};

mod common;

/// Agreement bound between the baked constants and a live `kl_template` lift, nm.
///
/// `kl_template` computes each rest length from its own `norm` over different
/// coordinates, so entries within one loop are not bitwise uniform; the baked
/// builder emits one value per family, so only a few-ULP bound holds.
const ULP_TOL_NM: f64 = 4e-15;

/// The triple for a design, from `RNATWINE_DESIGNS`.
fn design_files(name: &str) -> Option<(PathBuf, PathBuf, PathBuf)> {
    common::optional_design(name).map(|d| (d.dat, d.forces, d.txt))
}

/// Every design the configured registry holds; empty when there is none.
fn all_designs() -> Vec<String> {
    common::all_names()
}

/// The motif source design, by name.
///
/// The three `f64` constants in `model::kissing_loop` are named after this
/// design; the name is only the identifier of those constants' provenance.
const MOTIF_SOURCE: &str = "3HT";

/// The motif source's closed loops, with the coordinates they were measured in.
///
/// `None` when the design is not available.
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
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the motif source's closed loops")
        );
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
    // Both closed loops, every entry, against the baked builder, including the
    // exact order and slot pairs.
    let Some((pos, closed)) = three_ht_closed() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the motif source's closed loops")
        );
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
    // Must be non-zero: bit-identity would contradict the ULP bound above.
    assert!(
        worst > 0.0,
        "bit-identity would contradict the recorded measurement"
    );
    assert!(worst < ULP_TOL_NM);
}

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
    // `KL_TARGET_NM` is the rung rounded to five significant figures; the two
    // serve different roles (formed-test target vs. rest length) and must not
    // be interchanged.
    let d = (klm::KL_3HT_RUNG_NM - KL_TARGET_NM).abs();
    assert!(
        d > 3.9e-5 && d < 4.1e-5,
        "expected the rounding gap, got {d:e}"
    );
    assert_ne!(klm::KL_3HT_RUNG_NM, KL_TARGET_NM);
}

#[test]
fn a_design_with_no_closed_loop_falls_back_to_the_baked_motif_with_no_error() {
    // These designs have no closed loop of their own and no closed bracket
    // helix either, so they must fall back to the baked motif with no error.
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
        // The template it received IS the baked one, entry for entry.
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
    // A design with its own closed loop must resolve to it, and that loop's
    // motif must differ from the baked one by a nonzero amount: a test that
    // only checked the provenance label would still pass if the values were
    // silently replaced. The minimum expected deltas span 5.5e-7 to 3.4e-3 nm.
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
        // Compared on the leading entries the two templates share, since a
        // design may declare longer loops.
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
    // This design uses its own loop (precedence), and that loop is where the
    // baked constants came from, so the two must agree to a few ULPs.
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
    // No design must fail for want of a template, in either real layout, with
    // default options and nothing supplied.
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
    // A design whose registry entry names an undeformed sibling must take its
    // template from that sibling, not from the baked motif.
    //
    // The design is chosen by the property that the registry declares a
    // reference for it, since this repository ships and names no design.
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

    let bare = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("bare build");
    let bare_src = bare.template_source.clone().expect("source");

    let opts = CaseOptions::new().with_reference(rd, rt);
    let with_ref = build_case(&d.dat, &d.forces, &d.txt, &opts).expect("referenced build");
    let ref_src = with_ref.template_source.clone().expect("source");

    assert!(
        matches!(ref_src, TemplateSource::Reference { .. }),
        "{name}: an explicit reference must win, got {ref_src:?}"
    );
    assert!(!ref_src.is_baked_default(), "{name}");
    // The two routes must give different templates; otherwise the precedence
    // is not load-bearing.
    assert!(
        bare_src != ref_src,
        "{name}: the bare and referenced routes must not resolve the same template"
    );
}

#[test]
fn coarse_intra_no_longer_needs_a_reference_either() {
    // `coarse+intra`'s cross-half base is a coarse lift; the baked motif is a
    // coarse lift, so it can serve as that base with no reference supplied.
    let Some((dat, forces, txt)) = design_files("6HBC_prog") else {
        return;
    };
    let opts = CaseOptions {
        kl_template_source: TemplateChoice::CoarseIntra,
        ..CaseOptions::new()
    };
    let case =
        build_case(&dat, &forces, &txt, &opts).expect("coarse+intra must build with no reference");
    // Intra-half entries are appended to the 16 cross-half ones, so the
    // template is longer than the baked motif when the base was used.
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
