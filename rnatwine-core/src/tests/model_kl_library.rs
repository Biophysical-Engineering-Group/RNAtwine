use super::*;
use crate::model::kissing_loop::template_span;

#[test]
fn every_entry_declares_the_length_its_geometry_describes() {
    assert_eq!(lengths(), vec![4, 6, 7]);
    for e in &KL_MOTIFS {
        assert_eq!(template_span(&(e.loop_template)()), e.n_bp, "{}", e.source);
        assert_eq!((e.loop_template)().len(), e.n_bp * (2 * e.n_bp - 1), "{}", e.source);
        assert_eq!((e.register_template)().len(), 2 * e.n_bp, "{}", e.source);
        assert_eq!((e.twist_profile_deg)().len(), e.n_bp, "{}", e.source);
        assert!((e.rung_nm)() > 0.9 && (e.rung_nm)() < 1.2, "{}", e.source);
        assert_eq!(e.n_sites, 2 * e.n_bp + e.n_stem_sites, "{}", e.source);
        assert!(e.n_flank == 0 || e.n_stem_sites > 0, "a flank needs a stem to sit against");
    }
    // Source labels are what a report prints, so they must be distinct.
    let mut s: Vec<&str> = KL_MOTIFS.iter().map(|e| e.source).collect();
    s.sort_unstable();
    s.dedup();
    assert_eq!(s.len(), KL_MOTIFS.len());
}

#[test]
fn selection_is_by_length_and_the_shorter_loop_truncates_the_entry_that_covers_it() {
    assert_eq!(exact(4).expect("4-bp entry").deposit, "author model");
    assert_eq!(exact(6).expect("6-bp entry").deposit, "7PTQ");
    assert_eq!(exact(7).expect("7-bp entry").deposit, "1BJ2");
    assert!(exact(5).is_none());
    assert!(exact(8).is_none());
    // A loop shorter than every entry takes the shortest entry that covers it, which the
    // caller truncates: four pairs and under reach the orphan-helix motif, five and six
    // the deposit's six-base-pair one.
    for n in 1..=4 {
        assert_eq!(covering(n).expect("covered").n_bp, 4, "{n}");
    }
    for n in 5..=6 {
        assert_eq!(covering(n).expect("covered").n_bp, 6, "{n}");
    }
    assert_eq!(covering(7).expect("covered").n_bp, 7);
    assert!(covering(8).is_none());
    // The default is the six-base-pair entry by NAME, not by position: it is no longer
    // the first of the array, and pinning it to index 0 would have handed every
    // unassigned loop the orphan-helix references.
    assert!(std::ptr::eq(default_entry(), exact(6).expect("6-bp entry")));
    assert!(!std::ptr::eq(default_entry(), &KL_MOTIFS[0]));
}

#[test]
fn the_refusal_names_the_missing_length_not_the_present_one() {
    for n in 1..=7 {
        assert!(check_loop_size("k", n).is_ok(), "{n}");
    }
    let e = check_loop_size("1", 8).unwrap_err().to_string();
    assert!(e.contains("no template for a 8-bp loop"), "{e}");
    assert!(e.contains("it describes 4, 6, 7 bp"), "{e}");
    assert!(e.contains("rather than cage part of it"), "{e}");
    // The old message asserted one length was the only one; it must not come back.
    assert!(!e.contains("describes a 6-bp loop"), "{e}");
}

#[test]
fn an_entrys_refs_carry_its_own_profile_and_target() {
    for e in &KL_MOTIFS {
        let r = e.refs();
        assert_eq!(r.source, e.source);
        assert_eq!(r.hairpin, None);
        assert_eq!(r.twist_profile_deg, (e.twist_profile_deg)());
        assert_eq!(r.register_template, (e.register_template)());
        assert!((r.rung_nm - (e.rung_nm)()).abs() < 1e-15);
    }
    // The two entries are genuinely different geometry, not one rescaled: different
    // deposit, different rung, and a twist profile that turns back where the other climbs.
    let (a, b) = (exact(6).expect("6-bp").refs(), exact(7).expect("7-bp").refs());
    assert!((a.rung_nm - b.rung_nm).abs() > 0.005, "{} vs {}", a.rung_nm, b.rung_nm);
    let last = |v: &[f64]| v[v.len() - 1];
    assert!(last(&a.twist_profile_deg) > a.twist_profile_deg[a.twist_profile_deg.len() - 2]);
    assert!(last(&b.twist_profile_deg) < b.twist_profile_deg[b.twist_profile_deg.len() - 2]);
}

// ─── selection by context (`kl_context_select`, `kl_family`) ─────────────────────────────

use crate::io::elastic_build::Configuration;
use crate::io::kl_context::{half_site, partner_of};
use crate::io::pyfurnace_pk::{self as pk, KissingLoop};
use crate::model::build::{build_case_from, CaseInputs, CaseOptions};
use crate::model::Strands;

/// Stem pairs of a dot-bracket's `(` `)` layer.
fn stems_of(db: &str) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut open = Vec::new();
    for (i, c) in db.chars().enumerate() {
        match c {
            '(' => open.push(i),
            ')' => out.push((open.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    out.sort_unstable();
    out
}

/// A loop of a test tile: key, 5' half and 3' half (inclusive).
type TileLoop = (&'static str, (usize, usize), (usize, usize));

/// A one-strand tile: stems from `db`, each loop `(key, fwd, rev)` pairing `fwd` antiparallel
/// with `rev`, sites on a gentle helix so no covalent step is degenerate.
fn tile(db: &str, loops: &[TileLoop]) -> CaseInputs {
    let n = db.chars().count();
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 * 0.6;
            [1.2 * t.cos(), 1.2 * t.sin(), 0.35 * i as f64]
        })
        .collect();
    let com = crate::geom::Positions::from_rows(&rows);
    let conf = Configuration {
        com: com.clone(),
        a1: com.clone(),
        a3: com,
        box_size: [100.0, 100.0, 100.0],
        time: 0.0,
    };
    let mut pairs = stems_of(db);
    let kissing: Vec<KissingLoop> =
        loops.iter().map(|&(k, f, r)| KissingLoop::from_ranges(k, f, r, -6.0, 1.0)).collect();
    pairs.extend(kissing.iter().flat_map(|k| k.pairs.iter().copied()));
    pairs.sort_unstable();
    let pkf = pk::PseudoknotFile {
        kissing_loops: kissing,
        sequence: Some("A".repeat(n)),
        structure: Some(db.to_string()),
        ..Default::default()
    };
    CaseInputs {
        conf,
        pairs,
        pkf,
        strands: Strands::single(n),
        strand_notices: Vec::new(),
        export: None,
        export_notices: Vec::new(),
        unstacked_loops: Vec::new(),
    }
}

/// Two duplexes, each with a 9-nt aKL bulge (one unpaired, the four-nt core 5-8 / 34-37,
/// the 4-nt tail) between 4-pair stems; loop "1" pairs the two cores.
const AKL_DB: &str = "((((.........((((....))))))))((((.........((((....))))))))";
const AKL_LOOP: TileLoop = ("1", (5, 8), (34, 37));
/// The first duplex as above; the second a hairpin with a 7-nt loop holding the core at
/// offset 1 with a 2-nt tail: an aKL bulge kissing a hairpin loop.
const HP7_DB: &str = "((((.........((((....))))))))((((.......))))";
const HP7_LOOP: TileLoop = ("1", (5, 8), (34, 37));

fn context(db: &str, l: TileLoop) -> LoopContext {
    let n = db.chars().count();
    let partner = partner_of(n, &stems_of(db));
    let linked: Vec<bool> = (0..n).map(|i| i + 1 < n).collect();
    LoopContext { fwd: half_site(l.1, &partner, &linked), rev: half_site(l.2, &partner, &linked) }
}

#[test]
fn the_fixtures_read_as_an_akl_pair_and_as_a_bulge_kissing_a_hairpin() {
    let a = context(AKL_DB, AKL_LOOP);
    assert!(a.is_akl(), "{}", a.describe());
    let l = context(HP7_DB, HP7_LOOP);
    assert!(!l.is_akl());
    let r = l.rev.expect("a hairpin loop");
    assert!(r.hairpin && (r.len, r.off, r.tail) == (7, 1, 2), "{r:?}");
    // One pair fewer in the stems leaves the bulge between runs of 3: not the aKL's context.
    let short = "(((.........(((....))))))(((.........(((....))))))";
    let s = context(short, ("1", (4, 7), (29, 32)));
    assert_eq!(s.fwd.map(|h| (h.len, h.off, h.tail, h.run)), Some((9, 1, 4, 3)));
    assert!(!s.is_akl());
}

#[test]
fn a_four_pair_loop_is_caged_on_the_akl_only_where_its_context_is_the_akls() {
    let none = Declarations::new();
    let on = Selection { context: true, declared: &none, hih: true };
    let off = Selection { context: false, declared: &none, hih: true };
    let a = context(AKL_DB, AKL_LOOP);
    let p = select("1", 4, &a, on).expect("sized").expect("fits");
    assert_eq!((p.source(), p.family, p.chosen), ("aKL motif", Some(Family::Akl), Chosen::Context));
    let l = context(HP7_DB, HP7_LOOP);
    let why = select("1", 4, &l, on).expect("sized").expect_err("no family fits");
    assert!(why.contains("strand of 9 nt at offset 1, tail 4"), "{why}");
    assert!(why.contains("hairpin loop of 7 nt at offset 1, tail 2"), "{why}");
    // Off: by length, as before, whatever the context.
    let p = select("1", 4, &l, off).expect("sized").expect("by length");
    assert_eq!((p.source(), p.chosen), ("aKL motif", Chosen::Length));
    // Six and seven pairs keep the entry for their length either way.
    for (n, src) in [(6, "KL motif"), (7, "KL120 motif"), (5, "KL motif")] {
        let p = select("1", n, &l, on).expect("sized").expect("by length");
        assert_eq!((p.source(), p.family, p.chosen), (src, None, Chosen::Length), "{n}");
    }
    // A loop longer than every entry is still refused by its length, before any context.
    assert!(select("1", 8, &l, on).is_err());
}

#[test]
fn a_declaration_decides_a_loop_no_family_fits_and_is_read_off_a_joins_sites() {
    let l = context(HP7_DB, HP7_LOOP);
    let decl = parse_declarations("1:aKL").expect("parses");
    let sel = Selection { context: true, declared: &decl, hih: true };
    let p = select("1", 4, &l, sel).expect("sized").expect("declared");
    assert_eq!((p.source(), p.chosen), ("aKL motif", Chosen::Declared));
    // A join answers to either site and a copy's loop to its own key.
    let sites = parse_declarations(" R:akl, L : aKL ").expect("parses");
    assert_eq!(key_names("R#0->L#1"), vec!["R#0->L#1", "R", "L"]);
    assert_eq!(key_names("3#2"), vec!["3#2", "3"]);
    assert_eq!(declared_family(&sites, "R#0->L#1"), Some(Family::Akl));
    assert_eq!(declared_family(&sites, "3#1"), None);
    let sel = Selection { context: true, declared: &sites, hih: true };
    let p = select("R#0->L#1", 4, &l, sel).expect("sized").expect("declared");
    assert_eq!(p.chosen, Chosen::Declared);
    // Malformed text is refused, by what is wrong with it.
    for (bad, says) in [
        ("1", "is not KEY:FAMILY"),
        (":aKL", "names no key"),
        ("1:KL180", "is not a kissing-loop family"),
        ("1:aKL,1:aKL", "twice"),
    ] {
        let e = parse_declarations(bad).expect_err(bad).to_string();
        assert!(e.contains(says), "{bad}: {e}");
    }
    assert!(parse_declarations("").expect("empty").is_empty());
    let e = check_declared_keys(&decl, ["2", "x#0->x#1"]).expect_err("no loop 1").to_string();
    assert!(e.contains("\"1\"") && e.contains("no loop or site"), "{e}");
    assert!(check_declared_keys(&sites, ["R#0->L#1"]).is_ok());
}

#[test]
fn a_build_refuses_a_four_pair_loop_no_family_fits_and_names_both_halves() {
    let hp7 = tile(HP7_DB, &[HP7_LOOP]);
    let e = build_case_from(&hp7, &CaseOptions::new()).expect_err("refused").to_string();
    assert!(e.contains("KL \"1\"") && e.contains("kl_context_select"), "{e}");
    assert!(e.contains("strand of 9 nt") && e.contains("hairpin loop of 7 nt"), "{e}");
    // By length it builds on the aKL, as before; declared, it builds on the aKL and says so.
    let off = CaseOptions { kl_context_select: false, ..CaseOptions::new() };
    let c = build_case_from(&hp7, &off).expect("by length");
    assert_eq!(c.kl_motif.as_ref().expect("motif").for_loop("1").source, "aKL motif");
    assert!(c.cage.four_pair.is_empty(), "by length is not reported as a choice");
    let decl = CaseOptions { kl_family: "1:aKL".into(), ..CaseOptions::new() };
    let d = build_case_from(&hp7, &decl).expect("declared");
    assert_eq!(d.cage.four_pair.get("1").map(String::as_str), Some("aKL declared"));
    assert_eq!(format!("{:?}", d.model), format!("{:?}", c.model), "the same aKL cage");
    let bad = CaseOptions { kl_family: "9:aKL".into(), ..CaseOptions::new() };
    assert!(build_case_from(&hp7, &bad).is_err(), "a key naming no loop");
}

#[test]
fn an_akl_design_builds_the_same_model_with_the_context_read_or_not() {
    let akl = tile(AKL_DB, &[AKL_LOOP]);
    let on = build_case_from(&akl, &CaseOptions::new()).expect("an aKL by context");
    let off = CaseOptions { kl_context_select: false, ..CaseOptions::new() };
    let off = build_case_from(&akl, &off).expect("an aKL by length");
    assert_eq!(on.cage.four_pair.get("1").map(String::as_str), Some("aKL by context"));
    assert_eq!(format!("{:?}", on.model), format!("{:?}", off.model));
    assert_eq!(format!("{:?}", on.kl_motif), format!("{:?}", off.kl_motif));
    assert_eq!(on.pos_built, off.pos_built);
}

#[test]
fn a_join_between_copies_is_chosen_by_the_context_of_its_two_halves() {
    use crate::model::assembly::{replicate, AssemblySpec, Join, JoinSite, PlacementOptions};
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join {
            a: JoinSite { copy: 0, site: "1".into() },
            b: JoinSite { copy: 1, site: "1".into() },
        }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let on = PlacementOptions { kl_context_select: true, ..PlacementOptions::default() };
    let (_, plan) = replicate(&tile(AKL_DB, &[AKL_LOOP]), &spec, on).expect("an aKL join");
    assert!(plan.motif_sources.iter().any(|s| s.contains("aKL")), "{:?}", plan.motif_sources);
    let hp7 = tile(HP7_DB, &[HP7_LOOP]);
    let e = replicate(&hp7, &spec, on).expect_err("no family fits").to_string();
    assert!(e.contains("KL \"1#0->1#1\"") && e.contains("hairpin loop of 7 nt"), "{e}");
    assert!(replicate(&hp7, &spec, PlacementOptions::default()).is_ok(), "by length, as before");
    let decl = PlacementOptions { kl_family: "1:aKL", ..on };
    assert!(replicate(&hp7, &spec, decl).is_ok(), "declared");
}

// ─── the hand-in-hand family (`kl_hih_motif`) ───────────────────────────────────────────

/// A duplex with a 9-nt bulge whose last four nucleotides (9-12) kiss a 7-nt hairpin loop
/// (core 35-38 at offset 2, one nucleotide after): the 7JQQ shapes (9,5,0) and (7,2,1).
const HIH_DB: &str = "((((.........((((....))))))))((((.......))))";
const HIH_LOOP: TileLoop = ("1", (9, 12), (35, 38));
/// The same pair declared from the hairpin's end: the hairpin first in the strand.
const HIH_REV_DB: &str = "((((.......))))((((.........((((....))))))))";
const HIH_REV_LOOP: TileLoop = ("1", (6, 9), (24, 27));

#[test]
fn a_bulge_kissing_a_hairpin_in_the_deposits_shapes_is_caged_on_the_hih() {
    let none = Declarations::new();
    let on = Selection { context: true, declared: &none, hih: true };
    let c = context(HIH_DB, HIH_LOOP);
    let p = select("1", 4, &c, on).expect("sized").expect("hih");
    assert_eq!((p.source(), p.family, p.chosen), ("hih motif", Some(Family::Hih), Chosen::Context));
    assert_eq!(p.entry.and_then(|e| e.hairpin), Some(Strand::J), "the hairpin is the 3' half");
    let r = context(HIH_REV_DB, HIH_REV_LOOP);
    let q = select("1", 4, &r, on).expect("sized").expect("hih");
    assert_eq!(q.entry.and_then(|e| e.hairpin), Some(Strand::I), "the hairpin is the 5' half");
    assert!(std::ptr::eq(q.entry.expect("an entry"), hih_entry(Strand::I)));
    // The aKL keeps its own loops, and a bulge kissing a 7-nt hairpin is neither.
    let a = select("1", 4, &context(AKL_DB, AKL_LOOP), on).expect("sized").expect("aKL");
    assert_eq!(a.family, Some(Family::Akl));
    let why = select("1", 4, &context(HP7_DB, HP7_LOOP), on).expect("sized").expect_err("neither");
    assert!(why.contains("hairpin loop of 7 nt at offset 1, tail 2"), "{why}");
    // Three or five pairs are not a hand-in-hand loop.
    assert!(select("1", 3, &c, on).expect("sized").is_err());
    assert_eq!(
        select("1", 5, &c, on).expect("sized").expect("by length").entry.map(|e| e.n_bp),
        Some(6)
    );
    // Without the family, the loop is refused as before it existed, and by length is the aKL.
    let off = Selection { context: true, declared: &none, hih: false };
    let why = select("1", 4, &c, off).expect("sized").expect_err("no family");
    assert_eq!(why, format!("4 pairs; {}", c.describe()));
    let len = Selection { context: false, declared: &none, hih: true };
    assert_eq!(select("1", 4, &c, len).expect("sized").expect("aKL").family, Some(Family::Akl));
}

#[test]
fn a_hih_declaration_needs_a_hairpin_and_a_strand_and_never_overrides_another_familys_shape() {
    // A 10-nt bulge is outside the deposits' bounds: hih only by declaration.
    let wide = "((((..........((((....))))))))((((.......))))";
    let w = context(wide, ("1", (10, 13), (36, 39)));
    let none = Declarations::new();
    let on = Selection { context: true, declared: &none, hih: true };
    assert!(select("1", 4, &w, on).expect("sized").is_err(), "outside the bounds");
    let d = parse_declarations("1:hih").expect("parses");
    let sel = Selection { context: true, declared: &d, hih: true };
    let p = select("1", 4, &w, sel).expect("sized").expect("declared");
    assert_eq!(
        (p.family, p.chosen, p.entry.and_then(|e| e.hairpin)),
        (Some(Family::Hih), Chosen::Declared, Some(Strand::J))
    );
    // Declared hih on two aKL bulges, or on two strands, is refused with the reason.
    let e = select("1", 4, &context(AKL_DB, AKL_LOOP), sel).expect("sized").expect_err("aKL");
    assert!(e.contains("both halves lie in aKL bulges"), "{e}");
    let short = "(((.........(((....))))))(((.........(((....))))))";
    let e = select("1", 4, &context(short, ("1", (4, 7), (29, 32))), sel).expect("sized");
    assert!(e.expect_err("two strands").contains("one hairpin-loop half and one strand half"));
    // Declared aKL on a hand-in-hand loop's shapes is refused; with the family off it is
    // the only four-pair family and is taken.
    let a = parse_declarations("1:aKL").expect("parses");
    let sel = Selection { context: true, declared: &a, hih: true };
    let e = select("1", 4, &context(HIH_DB, HIH_LOOP), sel).expect("sized").expect_err("hih");
    assert!(e.contains("a hand-in-hand loop's"), "{e}");
    let off = Selection { context: true, declared: &a, hih: false };
    assert_eq!(
        select("1", 4, &context(HIH_DB, HIH_LOOP), off).expect("s").expect("aKL").family,
        Some(Family::Akl)
    );
    let off = Selection { context: true, declared: &d, hih: false };
    let e = select("1", 4, &w, off).expect("sized").expect_err("off");
    assert!(e.contains("kl_hih_motif is off"), "{e}");
}

#[test]
fn a_hih_loop_builds_on_the_hih_cage_and_is_tested_at_its_own_tolerance() {
    let t = tile(HIH_DB, &[HIH_LOOP]);
    let c = build_case_from(&t, &CaseOptions::new()).expect("a hih loop builds");
    assert_eq!(c.cage.four_pair.get("1").map(String::as_str), Some("hih by context"));
    let refs = c.kl_motif.as_ref().expect("motif refs");
    let r = refs.for_loop("1");
    assert_eq!((r.source, r.twist_tol_deg), ("hih motif", Some(7.5)));
    assert_eq!(refs.loops["1"].hairpin, Some(Strand::J));
    // The weld reached the bulge's two flank pairs and the hairpin's closing and second pairs.
    let w = refs.welds.iter().find(|w| w.key == "1").expect("weld report");
    assert_eq!((w.motif, w.n_stem_pairs_i, w.n_stem_pairs_j), ("hih", 2, 2), "{w:?}");
    assert!(!c.cage.bkl_fallback.contains_key("1"), "not read as a short bKL");
    // Off, the build refuses it as it did before the family existed.
    let off = CaseOptions { kl_hih_motif: false, ..CaseOptions::new() };
    let e = build_case_from(&t, &off).expect_err("no family").to_string();
    let n_tree = super::refusal(
        &[("1".into(), format!("4 pairs; {}", context(HIH_DB, HIH_LOOP).describe()))],
        false,
    );
    assert_eq!(e, n_tree.to_string());
}

#[test]
fn without_a_hih_loop_the_family_changes_no_build() {
    for (db, l) in [(AKL_DB, AKL_LOOP), (HP7_DB, HP7_LOOP)] {
        let t = tile(db, &[l]);
        for ctx in [true, false] {
            let on = CaseOptions { kl_context_select: ctx, ..CaseOptions::new() };
            let off = CaseOptions { kl_hih_motif: false, ..on.clone() };
            match (build_case_from(&t, &on), build_case_from(&t, &off)) {
                (Ok(a), Ok(b)) => {
                    assert_eq!(format!("{:?}", a.model), format!("{:?}", b.model));
                    assert_eq!(format!("{:?}", a.kl_motif), format!("{:?}", b.kl_motif));
                    assert_eq!(format!("{:?}", a.cage), format!("{:?}", b.cage));
                }
                // Off, the refusal is the one before the family existed; on, it adds the
                // family's shapes to the same loop lines.
                (Err(a), Err(b)) => {
                    let why = format!("4 pairs; {}", context(db, l).describe());
                    let before = super::refusal(&[("1".into(), why.clone())], false);
                    assert_eq!(b.to_string(), before.to_string());
                    assert!(a.to_string().contains(&why) && a.to_string().contains("The hih"));
                }
                (a, b) => panic!("{db}: {:?} against {:?}", a.is_ok(), b.is_ok()),
            }
        }
    }
}

#[test]
fn a_ring_of_five_joined_bulge_to_hairpin_is_built_on_the_hih_and_solved_as_an_exact_ring() {
    use crate::model::assembly::{AssemblySpec, Join, JoinSite, PlacementOptions};
    // The hih tile with its two kissing halves declared as sites: R the bulge's four (AACC),
    // L the hairpin loop's four (GGUU), complementary.
    let mut t = tile(HIH_DB, &[]);
    let mut seq: Vec<char> = "A".repeat(HIH_DB.len()).chars().collect();
    for (i, c) in
        [(9, 'A'), (10, 'A'), (11, 'C'), (12, 'C'), (35, 'G'), (36, 'G'), (37, 'U'), (38, 'U')]
    {
        seq[i] = c;
    }
    t.pkf.sequence = Some(seq.iter().collect());
    for (key, range) in [("R", (9, 12)), ("L", (35, 38))] {
        t.pkf.incomplete.push((
            key.to_string(),
            pk::RawPkEntry { ind_fwd: vec![range], e: Some(-6.0), ..Default::default() },
        ));
    }
    let n = 5;
    let spec = AssemblySpec {
        per_copy: Vec::new(),
        copies: n,
        joins: (0..n)
            .map(|k| Join {
                a: JoinSite { copy: k, site: "R".into() },
                b: JoinSite { copy: (k + 1) % n, site: "L".into() },
            })
            .collect(),
        lattice: None,
        pivots: Vec::new(),
    };
    let opts = CaseOptions { symmetric_ring: true, ..CaseOptions::new() };
    let popts = PlacementOptions { palindromic_sites: true, ..PlacementOptions::default() };
    let mut case = crate::model::build::build_case_assembled(&t, &spec, &opts, popts)
        .expect("a ring of hih joins builds");
    let plan = case.assembly.clone().expect("an assembly");
    assert_eq!((plan.copies, plan.joins.len()), (n, n), "one join per copy");
    assert!(plan.motif_sources.iter().any(|s| s.contains("hih motif")), "{:?}", plan.motif_sources);
    let refs = case.kl_motif.clone().expect("motif refs");
    for k in 0..n {
        let key = format!("R#{k}->L#{}", (k + 1) % n);
        assert_eq!(refs.for_loop(&key).source, "hih motif", "{key}");
        assert_eq!(refs.loops[&key].hairpin, Some(Strand::J), "{key}");
        assert_eq!(case.cage.four_pair.get(&key).map(String::as_str), Some("hih by context"));
    }
    // Every copy carries the same join pair, so the solve takes it as an exact C5 ring.
    let flags = crate::config::Flags { plain_maxiter: 20, ..crate::config::Flags::adopted() };
    let mut st = crate::pipeline::AssemblyState::default();
    crate::pipeline::fold_plain(&mut case, &flags, &mut st, None).expect("relax");
    let sym = st.symmetry.expect("solved as a ring");
    assert_eq!(sym.copies, n, "{sym:?}");
    // The turn between copies is a whole multiple of 360/5 (the synthetic tile's walk winds
    // twice), and the copies are modeled alike: every term, twist included, at the start the
    // first solve takes. There a whole-stack chord of each copy is 5e-11 nm long; the twist
    // read about it is not priced (`TWIST_COND_LO_NM`), so its gradient no longer magnifies
    // rounding between copies.
    let steps = sym.turn_deg / 72.0;
    assert!((steps - steps.round()).abs() < 1e-6 && steps.round() != 0.0, "{sym:?}");
    assert!(sym.gradient_asymmetry < 1e-6 && sym.cause.is_none(), "{sym:?}");
}

// ─── the A-form family (`kl_family = "KEY:aform"`) ──────────────────────────────────────

/// A 12-nt bulge whose last seven (9-15) kiss a 10-nt hairpin loop (38-44, two before and one
/// after): a seven-pair bulge-to-hairpin loop, (12,5,0) and (10,2,1).
const BH7_DB: &str = "((((............((((....))))))))((((..........))))";
const BH7_LOOP: TileLoop = ("1", (9, 15), (38, 44));
/// The same with a 9-nt bulge (two before the seven), which the dot-bracket reads as a bulge.
const BH7_LEAD2_DB: &str = "((((.........((((....))))))))((((..........))))";
const BH7_LEAD2_LOOP: TileLoop = ("1", (6, 12), (35, 41));
/// An eight-pair bulge-to-hairpin loop, longer than every library entry.
const BH8_DB: &str = "((((.............((((....))))))))((((...........))))";
const BH8_LOOP: TileLoop = ("1", (9, 16), (39, 46));

fn declared(text: &str) -> CaseOptions {
    CaseOptions { kl_family: text.into(), ..CaseOptions::new() }
}

#[test]
fn aform_is_declared_for_a_loop_of_any_length_and_chosen_by_nothing_else() {
    assert_eq!(Family::parse(" AFORM "), Some(Family::Aform));
    assert_eq!(Family::Aform.word(), "aform");
    let none = Declarations::new();
    let d = parse_declarations("1:aform").expect("parses");
    let (on, sel) = (
        Selection { context: true, declared: &none, hih: true },
        Selection { context: true, declared: &d, hih: true },
    );
    for (db, l) in [(BH7_DB, BH7_LOOP), (HP7_DB, HP7_LOOP), (AKL_DB, AKL_LOOP)] {
        let c = context(db, l);
        // Declared: every length, the four-pair entry's and those past the library's included.
        for n in 1..=9 {
            let p = select("1", n, &c, sel).expect("no length refusal").expect("declared");
            assert_eq!(
                (p.entry.is_none(), p.family, p.chosen, p.source()),
                (true, Some(Family::Aform), Chosen::Declared, duplex_join::AFORM_SOURCE),
                "{n}"
            );
        }
        // Undeclared: the length and context rules as before.
        for n in [6, 7] {
            let p = select("1", n, &c, on).expect("sized").expect("by length");
            assert_eq!((p.family, p.chosen), (None, Chosen::Length), "{n}");
        }
        assert!(select("1", 8, &c, on).is_err(), "eight pairs, undeclared");
    }
    let p = select("1", 7, &context(BH7_DB, BH7_LOOP), on).expect("sized").expect("by length");
    assert_eq!(p.source(), "KL120 motif", "a seven-pair bulge-to-hairpin loop, undeclared");
}

#[test]
fn an_aform_declaration_is_read_off_a_joins_sites_and_refused_where_they_disagree() {
    let c = context(BH7_DB, BH7_LOOP);
    let both = parse_declarations("R:aform, L:AForm").expect("parses");
    let one = parse_declarations("R:aform").expect("parses");
    for d in [&both, &one] {
        let sel = Selection { context: true, declared: d, hih: true };
        let p = select("R#0->L#1", 7, &c, sel).expect("sized").expect("declared");
        assert_eq!((p.family, p.chosen), (Some(Family::Aform), Chosen::Declared));
    }
    let mixed = parse_declarations("R:aform, L:aKL").expect("parses");
    let sel = Selection { context: true, declared: &mixed, hih: true };
    let why = select("R#0->L#1", 4, &c, sel).expect("sized").expect_err("the sites disagree");
    assert!(why.contains("declare different families"), "{why}");
    // The join's own key decides over its sites, either way round.
    let own = parse_declarations("R#0->L#1:aKL, R:aform").expect("parses");
    let sel = Selection { context: true, declared: &own, hih: true };
    let p = select("R#0->L#1", 4, &c, sel).expect("sized").expect("declared");
    assert_eq!(p.family, Some(Family::Akl));
    let own = parse_declarations("R#0->L#1:aform, R:aKL").expect("parses");
    let sel = Selection { context: true, declared: &own, hih: true };
    let p = select("R#0->L#1", 7, &c, sel).expect("sized").expect("declared");
    assert_eq!(p.family, Some(Family::Aform));
    // A refusal names the A-form family as a way out.
    let e = refusal(&[("1".into(), "4 pairs".into())], true).to_string();
    assert!(e.contains("\"KEY:aform\" for an A-form helix of the loop's own length"), "{e}");
}

#[test]
fn a_declared_loop_is_caged_on_the_a_form_duplex_of_its_length_with_no_weld() {
    for (db, l, n) in
        [(BH7_DB, BH7_LOOP, 7), (BH7_LEAD2_DB, BH7_LEAD2_LOOP, 7), (BH8_DB, BH8_LOOP, 8)]
    {
        let c = build_case_from(&tile(db, &[l]), &declared("1:aform")).expect("declared builds");
        let refs = c.kl_motif.as_ref().expect("motif refs");
        assert_eq!(
            format!("{:?}", refs.loops["1"]),
            format!("{:?}", duplex_join::aform_refs(n).expect("refs")),
            "{db}"
        );
        assert_eq!(refs.for_loop("1").twist_tol_deg, None, "the report's default tolerance");
        assert_eq!(c.cage.aform, vec!["1".to_string()]);
        assert!(c.cage.four_pair.is_empty() && c.cage.bkl_motif.is_empty());
        assert!(!c.cage.bkl_fallback.contains_key("1"), "never read by the bKL classifier");
        let w = refs.welds.iter().find(|w| w.key == "1").expect("weld report");
        assert_eq!((w.motif, w.n_edges), ("aform", 0));
        assert!(w.skipped.as_deref().is_some_and(|s| s.contains("welds no stem")), "{w:?}");
        let f = refs.flanks.iter().find(|f| f.key == "1").expect("flank report");
        assert_eq!((f.motif, f.n_edges, &f.skipped), ("aform", 0, &w.skipped));
        // The loop's cage is the duplex template, less the covalent steps it already has and
        // the entries the phase gate holds off a loop unmet at the start.
        let tpl = duplex_join::loop_template(n).expect("template");
        let held = c.phase_free_loops.get("1").copied().unwrap_or(0);
        assert_eq!(c.cage.cage_edges["1"].len() + c.cage.n_covalent_skipped + held, tpl.len());
        // The KL coaxial term, fitted on the deposits' stems, leaves it to the elastics.
        assert!(crate::pipeline::kl_coax_specs(&c).is_empty(), "{db}");
    }
}

#[test]
fn without_a_declaration_a_seven_or_eight_pair_bulge_to_hairpin_loop_is_built_as_before() {
    // By length on the 120KL, the bKL classifier noting the halves it does not take.
    let c = build_case_from(&tile(BH7_DB, &[BH7_LOOP]), &CaseOptions::new()).expect("builds");
    assert_eq!(c.kl_motif.as_ref().expect("refs").for_loop("1").source, "KL120 motif");
    assert_eq!(
        c.cage.bkl_fallback.get("1").map(String::as_str),
        Some("halves are open/hairpin, not hairpin/bulge")
    );
    assert!(c.cage.aform.is_empty());
    assert_eq!(crate::pipeline::kl_coax_specs(&c).len(), 1, "the KL coaxial term restrains it");
    // Refused by the bKL classifier for its size, and by the library for its length.
    let e = build_case_from(&tile(BH7_LEAD2_DB, &[BH7_LEAD2_LOOP]), &CaseOptions::new());
    assert!(e.expect_err("refused").to_string().contains("bKL \"1\" has 7 pairs"));
    let e = build_case_from(&tile(BH8_DB, &[BH8_LOOP]), &CaseOptions::new());
    assert!(e.expect_err("refused").to_string().contains("no template for a 8-bp loop"));
    // A declaration naming another loop's key leaves this one's model as it was.
    let two = |db: &str, l: TileLoop| {
        let mut t = tile(&format!("{db}{AKL_DB}"), &[]);
        let n = db.len();
        let k = |r: (usize, usize)| (r.0 + n, r.1 + n);
        let loops = [l, ("2", k(AKL_LOOP.1), k(AKL_LOOP.2))];
        t.pkf.kissing_loops = loops
            .iter()
            .map(|&(key, f, r)| KissingLoop::from_ranges(key, f, r, -6.0, 1.0))
            .collect();
        t.pairs.extend(t.pkf.kissing_loops.iter().flat_map(|k| k.pairs.iter().copied()));
        t.pairs.sort_unstable();
        t
    };
    let t = two(BH7_DB, BH7_LOOP);
    let a = build_case_from(&t, &CaseOptions::new()).expect("undeclared");
    let b = build_case_from(&t, &declared("1:aform")).expect("loop 1 declared");
    let r = |c: &crate::model::RelaxationCase, k: &str| {
        format!("{:?}", c.kl_motif.as_ref().expect("motif refs").loops[k])
    };
    assert_eq!(r(&a, "2"), r(&b, "2"), "the aKL loop's references");
    let edges = |c: &crate::model::RelaxationCase| {
        let s = &c.model.stretch;
        let e: Vec<((usize, usize), u64, u64)> = c.cage.cage_edges["2"]
            .iter()
            .map(|&i| (s.edges[i], s.rest_len[i].to_bits(), s.k_edge[i].to_bits()))
            .collect();
        e
    };
    assert_eq!(edges(&a), edges(&b), "the aKL loop's cage");
}

/// [`BH7_DB`] with its two kissing halves declared as sites, complementary: R the bulge's seven
/// (AGUGGAC), L the hairpin loop's seven (GUCCACU).
fn bh7_sites() -> CaseInputs {
    let mut t = tile(BH7_DB, &[]);
    let mut seq: Vec<char> = "A".repeat(BH7_DB.len()).chars().collect();
    for (at, s) in [(9, "AGUGGAC"), (38, "GUCCACU")] {
        for (k, c) in s.chars().enumerate() {
            seq[at + k] = c;
        }
    }
    t.pkf.sequence = Some(seq.iter().collect());
    for (key, range) in [("R", (9, 15)), ("L", (38, 44))] {
        t.pkf.incomplete.push((
            key.to_string(),
            pk::RawPkEntry { ind_fwd: vec![range], e: Some(-6.0), ..Default::default() },
        ));
    }
    t
}

#[test]
fn a_ring_of_five_seven_pair_joins_declared_aform_builds_solves_as_a_ring_and_closes_in_register() {
    use crate::model::assembly::{AssemblySpec, Join, JoinSite, PlacementOptions};
    let n = 5;
    let spec = AssemblySpec {
        per_copy: Vec::new(),
        copies: n,
        joins: (0..n)
            .map(|k| Join {
                a: JoinSite { copy: k, site: "R".into() },
                b: JoinSite { copy: (k + 1) % n, site: "L".into() },
            })
            .collect(),
        lattice: None,
        pivots: Vec::new(),
    };
    let opts = CaseOptions { symmetric_ring: true, ..declared("R:aform") };
    let popts = PlacementOptions { palindromic_sites: true, ..PlacementOptions::default() };
    let mut case = crate::model::build::build_case_assembled(&bh7_sites(), &spec, &opts, popts)
        .expect("a ring of A-form joins builds");
    let plan = case.assembly.clone().expect("an assembly");
    assert_eq!((plan.copies, plan.joins.len()), (n, n), "one join per copy");
    assert!(
        plan.motif_sources.iter().all(|s| s.contains(duplex_join::AFORM_SOURCE)),
        "the placement walk reads the joins on the A-form duplex: {:?}",
        plan.motif_sources
    );
    let refs = case.kl_motif.clone().expect("motif refs");
    let want = format!("{:?}", duplex_join::aform_refs(7).expect("refs"));
    for k in 0..n {
        let key = format!("R#{k}->L#{}", (k + 1) % n);
        assert_eq!(format!("{:?}", refs.loops[&key]), want, "{key}");
        assert!(case.cage.aform.contains(&key), "{key}");
    }
    assert!(case.cage.bkl_fallback.is_empty(), "{:?}", case.cage.bkl_fallback);
    // Undeclared, the same ring is caged on the 120KL by length, as before.
    let off = CaseOptions { symmetric_ring: true, ..CaseOptions::new() };
    let c = crate::model::build::build_case_assembled(&bh7_sites(), &spec, &off, popts)
        .expect("undeclared builds");
    assert!(c.cage.aform.is_empty());
    assert_eq!(c.kl_motif.as_ref().expect("refs").for_loop("R#0->L#1").source, "KL120 motif");
    // Every copy carries the same join, so the solve takes it as an exact C5 ring.
    let flags = crate::config::Flags { plain_maxiter: 20, ..crate::config::Flags::adopted() };
    let mut st = crate::pipeline::AssemblyState::default();
    crate::pipeline::fold_plain(&mut case, &flags, &mut st, None).expect("relax");
    let sym = st.symmetry.expect("solved as a ring");
    assert_eq!(sym.copies, n, "{sym:?}");
    let steps = sym.turn_deg / 72.0;
    assert!((steps - steps.round()).abs() < 1e-6 && steps.round() != 0.0, "{sym:?}");
    assert!(sym.gradient_asymmetry < 1e-6 && sym.cause.is_none(), "{sym:?}");
    // Drawn on an A-form strand, the walk seats four joins on the duplex; the solve starts from
    // the walk moved onto the exact ring, and the gate reads it there, so every join is gated
    // alike and the copies are modeled alike. The relax closes all five alike, each at its gap,
    // with no hard clash. (Gated on the walk, only the closing join was held: the run ended
    // at 3829.37 pN nm with the twist met; held alike it ends at 204.19, about 9 deg off.)
    let mut t = bh7_sites();
    let rows: Vec<[f64; 3]> = (0..BH7_DB.len())
        .map(|i| {
            let a = i as f64 * crate::model::helixfit::AFORM_TWIST_DEG.to_radians();
            let r = crate::model::helixfit::AFORM_R_BB_NM;
            [r * a.cos(), r * a.sin(), crate::model::helixfit::AFORM_RISE_NM * i as f64]
        })
        .collect();
    let com = crate::geom::Positions::from_rows(&rows);
    (t.conf.com, t.conf.a1, t.conf.a3) = (com.clone(), com.clone(), com);
    let mut case = crate::model::build::build_case_assembled(&t, &spec, &opts, popts)
        .expect("a ring of A-form joins builds");
    assert_eq!(case.phase_free_loops.len(), n, "{:?}", case.phase_free_loops);
    let held: std::collections::BTreeSet<usize> = case.phase_free_loops.values().copied().collect();
    assert_eq!(held.len(), 1, "each join holds the same entries: {:?}", case.phase_free_loops);
    let flags = crate::config::Flags::adopted();
    let mut st = crate::pipeline::AssemblyState::default();
    let f = crate::pipeline::fold_plain(&mut case, &flags, &mut st, None).expect("relax");
    let sym = st.symmetry.expect("solved as a ring");
    assert!(sym.gradient_asymmetry < 1e-6 && sym.cause.is_none(), "{sym:?}");
    let r = crate::analysis::report::check(
        &case,
        &f.relax,
        None,
        crate::analysis::report::CheckOptions::default(),
    );
    assert_eq!(f.relax.termination, crate::model::Termination::Converged);
    assert_eq!(r.n_clashes_045, 0);
    assert_eq!(r.kl.len(), n);
    let tw0 = r.kl[0].twist_error_deg;
    for k in &r.kl {
        assert!((k.gap_ang - k.gap_target_ang).abs() < 0.1, "{k:?}");
        assert!((k.twist_error_deg - tw0).abs() < 1e-6 && k.formed == r.kl[0].formed, "{k:?}");
    }
}

// ─── a declaration is applied or refused, never dropped ─────────────────────────────────

/// Two duplexes with a 6-nt hairpin loop each; loop "1" pairs the two loops' cores (6 pairs).
const HP6_DB: &str = "((((......))))((((......))))";
const HP6_LOOP: TileLoop = ("1", (4, 9), (18, 23));

#[test]
fn a_four_pair_family_declared_on_a_longer_loop_is_refused_with_the_reason_not_dropped() {
    let l = context(HP6_DB, HP6_LOOP);
    for (decl, family) in [("1:aKL", "aKL"), ("1:hih", "hih"), ("R:aKL,L:aKL", "aKL")] {
        let d = parse_declarations(decl).expect("parses");
        let sel = Selection { context: true, declared: &d, hih: true };
        let key = if decl.starts_with('R') { "R#0->L#1" } else { "1" };
        for n in [5, 6, 7] {
            let why = select(key, n, &l, sel).expect("sized").expect_err(decl);
            assert!(
                why.contains(&format!("declared {family} in kl_family"))
                    && why.contains(&format!("4 pairs or fewer, not {n}")),
                "{decl} on {n} pairs: {why}"
            );
        }
    }
    // Undeclared, and declared on the family that fits any length, as before.
    let none = Declarations::new();
    let sel = Selection { context: true, declared: &none, hih: true };
    let p = select("1", 6, &l, sel).expect("sized").expect("by length");
    assert_eq!((p.source(), p.chosen), ("KL motif", Chosen::Length));
    let a = parse_declarations("1:aform").expect("parses");
    let sel = Selection { context: true, declared: &a, hih: true };
    assert_eq!(select("1", 6, &l, sel).expect("sized").expect("aform").family, Some(Family::Aform));
    // Sites that disagree are reported on a longer loop too.
    let d = parse_declarations("R:aKL,L:hih").expect("parses");
    let sel = Selection { context: true, declared: &d, hih: true };
    let why = select("R#0->L#1", 6, &l, sel).expect("sized").expect_err("disagree");
    assert!(why.contains("declare different families"), "{why}");
}

#[test]
fn a_build_refuses_a_four_pair_family_declared_on_a_six_pair_loop_and_builds_it_undeclared() {
    let hp6 = tile(HP6_DB, &[HP6_LOOP]);
    let plain = build_case_from(&hp6, &CaseOptions::new()).expect("by length");
    assert_eq!(plain.kl_motif.as_ref().expect("motif").for_loop("1").source, "KL motif");
    for decl in ["1:aKL", "1:hih"] {
        let o = CaseOptions { kl_family: decl.into(), ..CaseOptions::new() };
        let e = build_case_from(&hp6, &o).expect_err(decl).to_string();
        assert!(e.contains("KL \"1\"") && e.contains("4 pairs or fewer, not 6"), "{decl}: {e}");
    }
    // A declaration the coarse templates cannot honour is refused at the build, not dropped.
    let coarse = CaseOptions {
        kl_family: "1:aform".into(),
        kl_template_source: crate::model::build::TemplateChoice::Coarse,
        kl_weld_motif: false,
        kl_bkl_motif: false,
        ..CaseOptions::new()
    };
    let e = build_case_from(&hp6, &coarse).expect_err("coarse").to_string();
    assert!(e.contains("kl_template_source") && e.contains("would be dropped"), "{e}");
}

#[test]
fn the_six_pair_entry_reads_the_template_in_force_and_no_other_entry_moves() {
    assert_eq!(KlTemplate::default(), KlTemplate::Tilted, "the adopted geometry");
    for n in KlTemplate::NAMES {
        assert_eq!(KlTemplate::parse(n).expect("a name it lists").as_str(), n);
    }
    let e = KlTemplate::parse("rebuilt").expect_err("not a template");
    assert!(e.to_string().contains("tilted or deposit"), "{e}");
    assert!(std::ptr::eq(kl_entry(KlTemplate::Deposit), default_entry()));
    assert!(std::ptr::eq(kl_entry(KlTemplate::Tilted), &KL_TILTED_ENTRY));
    for t in [KlTemplate::Tilted, KlTemplate::Deposit] {
        assert!(std::ptr::eq(in_force(default_entry(), t), kl_entry(t)));
        for e in KL_MOTIFS.iter().chain(HIH_ENTRIES.iter()) {
            if !std::ptr::eq(e, default_entry()) {
                assert!(std::ptr::eq(in_force(e, t), e), "{} moved", e.source);
            }
        }
    }
    // The tilted entry is the six-pair entry in every field but its geometry.
    let (d, t) = (default_entry(), &KL_TILTED_ENTRY);
    assert_eq!(
        (d.n_bp, d.source, d.deposit, d.n_sites, d.n_stem_sites, d.n_flank),
        (t.n_bp, t.source, t.deposit, t.n_sites, t.n_stem_sites, t.n_flank)
    );
    assert_eq!((d.hairpin, d.twist_tol_deg), (t.hairpin, t.twist_tol_deg));
    assert_eq!((t.loop_template)(), kl_motif::TILTED.loop_template());
    assert_eq!((t.register_template)(), kl_motif::TILTED.register_template());
    assert_eq!((t.ext_site)(kl_motif::N_SITES), kl_motif::TILTED.flank[0]);
    assert_eq!((t.ext_site)(kl_motif::STEM_I_SECOND.0), kl_motif::TILTED.sites[14]);
    assert_eq!(template_span(&(t.loop_template)()), 6);
    assert_ne!((t.loop_template)(), (d.loop_template)());
}

/// Two hairpins on 4-pair stems, each with a 9-nt loop in the deposit's context (two unpaired
/// 5' of the kiss, one 3'); loop "1" kisses 6-11 with 23-28.
const KL6_DB: &str = "((((.........))))((((.........))))";
const KL6_LOOP: TileLoop = ("1", (6, 11), (23, 28));

#[test]
fn a_six_pair_loop_is_caged_and_scored_on_the_template_in_force() {
    // kl_template chooses the six-pair motif's geometry for the whole build: the case's
    // references and the loop, weld and flank rests all come from it, never a mix.
    let t = tile(KL6_DB, &[KL6_LOOP]);
    let build = |k: KlTemplate| {
        build_case_from(&t, &CaseOptions { kl_template: k, ..CaseOptions::new() })
            .expect("a six-pair loop builds")
    };
    assert_eq!(CaseOptions::new().kl_template, KlTemplate::Tilted);
    assert_eq!(CaseOptions::legacy_python().kl_template, KlTemplate::Deposit);
    let (tilted, deposit) = (build(KlTemplate::Tilted), build(KlTemplate::Deposit));
    for (c, g) in [(&tilted, kl_motif::TILTED), (&deposit, kl_motif::DEPOSIT)] {
        let refs = c.kl_motif.as_ref().expect("motif refs");
        let r = refs.for_loop("1");
        assert_eq!(r.source, "KL motif");
        assert_eq!(r.register_template, g.register_template().as_slice());
        assert_eq!(r.rung_nm, g.rung_nm());
        assert_eq!(r.twist_profile_deg, g.rung_angle_profile().as_slice());
        assert_eq!(refs.register_template, g.register_template(), "the case's own references");
    }
    assert_ne!(tilted.model.stretch.rest_len, deposit.model.stretch.rest_len);
}

#[test]
fn a_six_pair_loop_builds_and_relaxes_alike_whichever_half_is_declared_first() {
    // On the tilted template, symmetric under the loop's two-fold, a six-pair loop is read from
    // its lower-numbered half: its two declarations are one model, to the bit, and relax to the
    // same coordinates. The deposited template (legacy) tells its halves apart.
    let (lo, hi) = ((6, 11), (23, 28));
    let as_written = tile(KL6_DB, &[("1", hi, lo)]);
    let mut reversed = tile(KL6_DB, &[("1", lo, hi)]);
    // Only the declaration differs: the design's base pairs are read from its own files.
    reversed.pairs.clone_from(&as_written.pairs);
    let build = |t: &CaseInputs, k: KlTemplate| {
        build_case_from(t, &CaseOptions { kl_template: k, ..CaseOptions::new() })
            .expect("a six-pair loop builds")
    };
    let (a, b) = (build(&as_written, KlTemplate::Tilted), build(&reversed, KlTemplate::Tilted));
    assert_eq!(a.model.stretch.edges, b.model.stretch.edges);
    assert_eq!(a.model.stretch.rest_len, b.model.stretch.rest_len);
    assert_eq!(a.model.bend.rest_angle, b.model.bend.rest_angle);
    let relax = |mut c: crate::model::build::RelaxationCase| {
        let flags = crate::config::Flags { plain_maxiter: 300, ..crate::config::Flags::adopted() };
        let mut st = crate::pipeline::AssemblyState::default();
        crate::pipeline::fold_plain(&mut c, &flags, &mut st, None).expect("relax").relax
    };
    let (ra, rb) = (relax(a), relax(b));
    assert_eq!(ra.energy.to_bits(), rb.energy.to_bits(), "{} against {}", ra.energy, rb.energy);
    assert_eq!(ra.pos, rb.pos);
    let (da, db) = (build(&as_written, KlTemplate::Deposit), build(&reversed, KlTemplate::Deposit));
    assert_ne!(da.model.stretch.rest_len, db.model.stretch.rest_len);
}
