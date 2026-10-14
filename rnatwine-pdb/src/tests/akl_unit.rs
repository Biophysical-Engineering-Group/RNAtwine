//! Tests for the alpha-kissing-loop half-unit: the asset, the core rebuild, base
//! threading, and what the matcher does and does not fire on.

use super::*;
use crate::residues::{atom_either, rnalib};
use rnatwine_core::geom::dist;

/// A pair table as a design's `pairs` list, for the matcher tests.
fn pairs_of(db: &str) -> Vec<(usize, usize)> {
    let mut stack = Vec::new();
    let mut out = Vec::new();
    for (i, c) in db.chars().enumerate() {
        match c {
            '(' => stack.push(i),
            ')' => {
                if let Some(j) = stack.pop() {
                    out.push((j, i));
                }
            }
            _ => {}
        }
    }
    out
}

/// The half-declared entries a design would carry for these connectors.
fn declared(ranges: &[(&str, (usize, usize))]) -> Vec<UnpairedKl> {
    ranges
        .iter()
        .map(|&(k, r)| UnpairedKl {
            key: k.to_string(),
            range: Some(r),
            class: rnatwine_core::io::pyfurnace_pk::UnpairedKlClass::External,
            // These fixtures carry no sequence, and the exporter does not read the
            // verdict: an absent sequence is an absent measurement, not "no complement".
            seq_match: None,
        })
        .collect()
}

/// One molecule, wide enough for every fixture here.
static ONE_STRAND: std::sync::LazyLock<rnatwine_core::model::Strands> =
    std::sync::LazyLock::new(|| rnatwine_core::model::Strands::single(usize::MAX));

/// A context carrying only what the matcher reads.
fn ctx_with<'a>(pairs: &'a [(usize, usize)], unpaired: &'a [UnpairedKl]) -> AklContext<'a> {
    AklContext {
        pairs,
        unpaired,
        declared: &[],
        open: &[],
        caged: BTreeSet::new(),
        strands: &ONE_STRAND,
    }
}

/// A bulge site, as a `(sequence, dot-bracket, declared range)` triple.
///
/// Three stem pairs each side, the nine-nucleotide loop as a BULGE in the first strand:
/// the two nucleotides flanking it pair with an ADJACENT pair of partners on the second
/// strand, which is the topology the unit is for. A hairpin would pair them with each
/// other, and [`negative_control`] builds the near miss.
///
/// Layout: `0..1` stem, `2` wobble side, `3..11` loop, `12` anchor side, `13..14` stem,
/// `15..20` the partner strand.
fn bulge(core: &str, tail: &str) -> (String, String, (usize, usize)) {
    let seq = format!("GGUG{core}{tail}UGGCCAGCC");
    let db = "(((.........((())))))".to_string();
    (seq, db, (4, 3 + core.len()))
}

/// The same site with one unpaired nucleotide inserted between the two partners, so they
/// are no longer adjacent and the loop is no longer a bulge in one duplex.
fn negative_control(core: &str, tail: &str) -> (String, String, (usize, usize)) {
    let seq = format!("GGUG{core}{tail}UGGCCAGACC");
    let db = "(((.........((())).)))".to_string();
    (seq, db, (4, 3 + core.len()))
}

#[test]
fn the_asset_holds_thirteen_residues_and_a_continuous_loop_strand() {
    let (res, _t) = read_pdb_residues(AKL_UNIT_PDB, "").expect("the asset parses");
    assert_eq!(res.len(), AKL_UNIT_NT, "residue count");
    // Residues 2..12 are one 5'->3' run; residues 0..1 are the partner run.
    for k in AKL_IDX_WOBBLE_LOOP..AKL_IDX_ANCHOR_LOOP {
        let o3 = atom_either(&res[k], "O3'").expect("O3'");
        let p = atom_either(&res[k + 1], "P").expect("P");
        let d = dist(*o3, *p);
        assert!((1.55..=1.65).contains(&d), "loop-strand step {k} O3'-P {d:.3} A");
    }
    let o3 = atom_either(&res[AKL_IDX_ANCHOR_PARTNER], "O3'").expect("O3'");
    let p = atom_either(&res[AKL_IDX_WOBBLE_PARTNER], "P").expect("P");
    assert!((1.55..=1.65).contains(&dist(*o3, *p)), "partner-run step");
}

#[test]
fn the_core_is_rebuilt_from_the_ideal_duplex_and_not_copied() {
    let lib = rnalib().expect("library");
    let (raw, _t) = read_pdb_residues(AKL_UNIT_PDB, "").expect("asset");
    let (tmpl, rmsd) = akl_template(&lib).expect("template");
    assert!(rmsd.is_finite() && rmsd < 1.5, "core rebuild residual {rmsd:.3} A");
    // The ideal strand's own prediction: consecutive O3'-P at 1.595 A, which the
    // model's core does not carry to that precision.
    for k in 0..AKL_CORE_NT - 1 {
        let o3 = atom_either(&tmpl[AKL_IDX_CORE_FIRST + k], "O3'").expect("O3'");
        let p = atom_either(&tmpl[AKL_IDX_CORE_FIRST + k + 1], "P").expect("P");
        let d = dist(*o3, *p);
        assert!((d - 1.5947).abs() < 1.0e-3, "rebuilt core step {k} O3'-P {d:.4} A");
    }
    // The scaffold positions are untouched by the rebuild.
    for k in [AKL_IDX_WOBBLE_LOOP, AKL_IDX_LOOP_FIRST, AKL_IDX_ANCHOR_LOOP] {
        let a = atom_either(&raw[k], "C1'").expect("C1'");
        let b = atom_either(&tmpl[k], "C1'").expect("C1'");
        assert!(dist(*a, *b) < 1.0e-9, "scaffold residue {k} moved");
    }
    // At least one core C1' did move: the rebuild is not a no-op.
    let moved = (0..AKL_CORE_NT).any(|k| {
        let a = atom_either(&raw[AKL_IDX_CORE_FIRST + k], "C1'").expect("C1'");
        let b = atom_either(&tmpl[AKL_IDX_CORE_FIRST + k], "C1'").expect("C1'");
        dist(*a, *b) > 1.0e-6
    });
    assert!(moved, "the ideal core landed exactly on the model core, which it should not");
}

#[test]
fn threading_takes_the_base_from_the_design_and_the_sugar_from_the_scaffold() {
    let lib = rnalib().expect("library");
    let (tmpl, _r) = akl_template(&lib).expect("template");
    // The template's first core position carries whatever base the model had; ask for
    // each of the four and check the chemistry follows the request, not the template.
    for (base, want, absent) in
        [('A', "N6", "O6"), ('G', "O6", "N6"), ('C', "N4", "N9"), ('U', "O4", "N9")]
    {
        let r = thread_base(&tmpl[AKL_IDX_CORE_FIRST], base, &lib).expect("threaded");
        assert!(atom_either(&r, want).is_some(), "{base} should carry {want}");
        assert!(atom_either(&r, absent).is_none(), "{base} should not carry {absent}");
        // Sugar is the scaffold's, to the last bit.
        for n in ["C1'", "C3'", "O3'", "P"] {
            let a = atom_either(&tmpl[AKL_IDX_CORE_FIRST], n).expect("scaffold atom");
            let b = atom_either(&r, n).expect("threaded atom");
            assert!(dist(*a, *b) < 1.0e-12, "{base} moved the scaffold's {n}");
        }
        // The glycosidic bond is the library's, so the base sits on the sugar properly.
        let c1 = atom_either(&r, "C1'").expect("C1'");
        let n9 = atom_either(&r, if matches!(base, 'A' | 'G') { "N9" } else { "N1" });
        let d = dist(*c1, *n9.expect("glycosidic nitrogen"));
        assert!((d - 1.48).abs() < 0.05, "{base} glycosidic bond {d:.3} A");
    }
}

#[test]
fn the_matcher_fires_on_the_scaffold_whatever_the_four_variable_positions_hold() {
    let lib_seq = |s: &str| s.chars().collect::<Vec<char>>();
    for core in ["GCAC", "GAGC", "GAGG", "GCGA", "UCGC", "CCUC", "GCUC", "GUGC", "AAAA"] {
        let (seq, db, range) = bulge(core, "AAAU");
        let (p, u) = (pairs_of(&db), declared(&[("k", range)]));
        let (sites, _bound) = akl_sites(&ctx_with(&p, &u), &lib_seq(&seq));
        assert_eq!(sites.len(), 1, "core {core} should match on topology alone");
        assert_eq!(sites[0].core, range);
        assert_eq!(sites[0].loop_span, (range.0 - 1, range.1 + 4));
    }
}

#[test]
fn every_platform_variant_s_closing_tail_is_matched() {
    let seq = |s: &str| s.chars().collect::<Vec<char>>();
    for tail in ["AAAU", "CAAU", "GGAU", "UGAU"] {
        let (s, db, range) = bulge("GCAC", tail);
        let (p, u) = (pairs_of(&db), declared(&[("k", range)]));
        let (sites, _b) = akl_sites(&ctx_with(&p, &u), &seq(&s));
        assert_eq!(sites.len(), 1, "G/{} should match", &tail[..3]);
        assert_eq!(sites[0].loop_span, (range.0 - 1, range.1 + 4));
    }
}

#[test]
fn the_matcher_refuses_a_loop_that_is_not_the_conserved_scaffold() {
    let lib_seq = |s: &str| s.chars().collect::<Vec<char>>();
    // Wrong opening base, wrong closing tail, and a tail that is merely close.
    for (open, tail, why) in [
        ("A", "AAAU", "opening base"),
        ("G", "AAAA", "closing tail"),
        ("G", "AAUU", "closing tail"),
    ] {
        let (mut seq, db, range) = bulge("GCAC", tail);
        seq.replace_range(3..4, open);
        let (p, u) = (pairs_of(&db), declared(&[("k", range)]));
        let (sites, _b) = akl_sites(&ctx_with(&p, &u), &lib_seq(&seq));
        assert!(sites.is_empty(), "{why} {open}/{tail} should not match");
    }
    // A declared run of the wrong length: the template carries four positions only.
    let seq: Vec<char> = "GGUGGCAAAAUUGGCCAGCC".chars().collect();
    let (p, u) = (pairs_of("(((........((())))))"), declared(&[("k", (4, 6))]));
    assert!(
        akl_sites(&ctx_with(&p, &u), &seq).0.is_empty(),
        "a three-position run has no template"
    );
}

#[test]
fn the_matcher_refuses_a_loop_whose_flanking_partners_are_not_adjacent() {
    // Same nine-nucleotide loop, same conserved scaffold, same declared range — but the
    // two flanking nucleotides pair with partners one apart instead of adjacent, so the
    // loop is not a bulge in a single duplex.
    let (seq_s, db, range) = bulge("GCAC", "AAAU");
    let (p, u) = (pairs_of(&db), declared(&[("k", range)]));
    let seq: Vec<char> = seq_s.chars().collect();
    assert_eq!(akl_sites(&ctx_with(&p, &u), &seq).0.len(), 1, "the bulge fixture must match");

    let (seq2_s, db2, range2) = negative_control("GCAC", "AAAU");
    let (p2, u2) = (pairs_of(&db2), declared(&[("k", range2)]));
    let seq2: Vec<char> = seq2_s.chars().collect();
    assert!(
        akl_sites(&ctx_with(&p2, &u2), &seq2).0.is_empty(),
        "partners that are not adjacent are not this bulge"
    );
}

#[test]
fn a_site_inside_a_cage_is_skipped_by_span_and_counted() {
    let lib = rnalib().expect("library");
    let (seq_s, db, range) = bulge("GCAC", "AAAU");
    let seq: Vec<char> = seq_s.chars().collect();
    let (p, u) = (pairs_of(&db), declared(&[("k", range)]));
    let mut ctx = ctx_with(&p, &u);
    // One nucleotide of the bulge governed by a cage is enough.
    ctx.caged.insert(range.0 + 1);
    let (out, rep) = place_akl_units(&ctx, &Placed::new(), &seq, &lib).expect("pass");
    assert!(out.is_empty(), "nothing should be placed");
    assert_eq!(rep.n_candidates, 1);
    assert_eq!(rep.n_placed, 0);
    assert_eq!(rep.skipped_overlap, vec![("k".to_string(), 1)], "skipped by span, with a count");
}

#[test]
fn the_pass_is_inert_when_no_site_matches() {
    let lib = rnalib().expect("library");
    let (seq_s, db, _r) = bulge("GCAC", "AAAU");
    let seq: Vec<char> = seq_s.chars().collect();
    let (p, u) = (pairs_of(&db), Vec::new());
    let (out, rep) = place_akl_units(&ctx_with(&p, &u), &Placed::new(), &seq, &lib).expect("pass");
    assert!(out.is_empty());
    assert!(rep.ran, "the pass ran");
    assert_eq!(rep.n_candidates, 0);
    assert_eq!(rep.n_bound_state_on_unpaired, 0);
}

#[test]
fn a_fully_declared_loop_of_four_pairs_is_placed_arm_by_arm_bound_or_open() {
    // Two bulge sites on one strand, their cores declared as one loop of four pairs.
    let (s1, d1, r1) = bulge("GCAC", "AAAU");
    let (s2, d2, r2) = bulge("GUGC", "CAAU");
    let seq: Vec<char> = format!("{s1}{s2}").chars().collect();
    let off = s1.len();
    let r2 = (r2.0 + off, r2.1 + off);
    let stems = pairs_of(&format!("{d1}{d2}"));
    let kl = KissingLoop::from_ranges("7".to_string(), r1, r2, 0.0, 0.0);
    // Closed or joined: its pairs are the design's, and both arms are bound sites.
    let with_kl: Vec<(usize, usize)> =
        stems.iter().copied().chain(kl.pairs.iter().copied()).collect();
    let loops = [kl.clone()];
    let bound = AklContext { declared: &loops, ..ctx_with(&with_kl, &[]) };
    let (sites, unmatched) = akl_sites(&bound, &seq);
    assert!(unmatched.is_empty(), "{unmatched:?}");
    assert_eq!(
        sites.iter().map(|s| (s.key.as_str(), s.core, s.bound)).collect::<Vec<_>>(),
        [("7 5'", r1, true), ("7 3'", r2, true)]
    );
    // Opened by its role: the pairs are gone, the arms are free sites. A case lists an opened
    // loop among its declared ones too; it is still two arms, not four.
    let open = AklContext { declared: &loops, open: &loops, ..ctx_with(&stems, &[]) };
    let (sites, _) = akl_sites(&open, &seq);
    assert_eq!(sites.iter().map(|s| s.bound).collect::<Vec<_>>(), [false, false]);
    let only_open = AklContext { open: &loops, ..ctx_with(&stems, &[]) };
    assert_eq!(akl_sites(&only_open, &seq).0.len(), 2);
    // A four-pair loop with a half off the scaffold is reported, and neither half placed.
    let (s3, d3, r3) = negative_control("GUGC", "AAAU");
    let seq3: Vec<char> = format!("{s1}{s3}").chars().collect();
    let r3 = (r3.0 + off, r3.1 + off);
    let stems3 = pairs_of(&format!("{d1}{d3}"));
    let off_loop = [KissingLoop::from_ranges("9".to_string(), r1, r3, 0.0, 0.0)];
    let c3 = AklContext { open: &off_loop, ..ctx_with(&stems3, &[]) };
    assert_eq!(akl_sites(&c3, &seq3), (Vec::new(), vec!["9".to_string()]));
}
