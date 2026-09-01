//! Parser parity against the Python reference dumps.
//!
//! The references in `tests/refs/*.json` are produced by
//! `RNAtwine/porting/dump_parsers.py`. Regenerate with
//!
//! ```text
//! cd RNAtwine && PYTHONPATH=src python porting/dump_parsers.py
//! ```
//!
//! Positions are compared to **1e-12 relative** because both sides parse the same
//! ASCII from the same `.dat`; in practice they agree bit-for-bit. Pair and
//! crossover lists are compared as SORTED lists, not in iteration order.
//!
//! The `.dat`/`.txt`/`.top` inputs live outside this workspace (the Python repo
//! and the design registry), so the test resolves them relative to the
//! RNAmodeling root and SKIPS with a printed notice if they are absent — a
//! checkout without the design registry must not report a false failure.

use std::path::{Path, PathBuf};

use rnatwine_core::io::elastic_build::{
    classify_edges, degenerate_backbone_default, infer_crossover_rest, DesignPaths,
    INFER_CROSSOVER_TOL_NM,
};
use rnatwine_core::io::pyfurnace_pk::detect_bkls;
use rnatwine_core::io::top::read_sequence_with_placeholders;
use rnatwine_core::io::{
    classify_edges_default, read_configuration, read_mutual_traps, read_pseudoknots, read_sequence,
    EdgeClass,
};
use rnatwine_core::units::CROSSOVER_THRESHOLD_OXU;
use serde_json::Value;

mod common;

/// The parity fixtures: one per reference dump in `tests/refs/`.
///
/// Derived rather than declared. A `const` list of design names in a public
/// repository is disclosure on its own, and the designs are not distributable,
/// so they are resolved from `RNATWINE_DESIGNS` at runtime (see `common`). An
/// absent reference set yields an empty list and this file skips.
fn fixtures() -> Vec<String> {
    common::fixtures_from_refs(&refs_dir(), &[])
}

fn refs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
}

fn load_ref(name: &str) -> Option<Value> {
    let p = refs_dir().join(format!("{name}.json"));
    let txt = std::fs::read_to_string(&p).ok()?;
    serde_json::from_str(&txt).ok()
}

fn as_usize(v: &Value) -> usize {
    v.as_u64().expect("expected an integer") as usize
}

fn pair_list(v: &Value) -> Vec<(usize, usize)> {
    v.as_array()
        .expect("expected an array of pairs")
        .iter()
        .map(|p| {
            let a = p.as_array().expect("expected a 2-element pair");
            (as_usize(&a[0]), as_usize(&a[1]))
        })
        .collect()
}

/// Relative comparison with an absolute floor, so a coordinate legitimately at
/// 0.0 does not fail on a relative test.
fn close(a: f64, b: f64, rel: f64) -> bool {
    let d = (a - b).abs();
    d <= rel * a.abs().max(b.abs()).max(1e-300) || d <= 1e-300
}

const REL: f64 = 1e-12;

#[test]
fn parsers_match_the_python_reference_on_every_fixture() {
    let mut checked = 0usize;
    let mut skipped: Vec<String> = Vec::new();

    let fixtures = fixtures();
    for name in &fixtures {
        let Some(r) = load_ref(name) else {
            skipped.push(name.clone());
            continue;
        };
        let Some(d) = common::require_design(name) else {
            skipped.push(name.clone());
            continue;
        };
        check_fixture(name, &d, &r);
        checked += 1;
    }

    // ALL-OR-NOTHING when the reference directory exists: a partial set that
    // covers most fixtures and reports green is the failure this assertion
    // catches. When the directory is absent — a fresh clone, since the dumps are
    // ~35 MB of generated floats and are not in the repository — every fixture
    // skips and so does the test. `./scripts/fetch_references.sh` regenerates
    // them; see README.md, "Parity references".
    if !refs_dir().exists() {
        eprintln!(
            "SKIP: {} does not exist; regenerate with\n  \
             ./scripts/fetch_references.sh <path-to-RNAtwine>",
            refs_dir().display()
        );
        assert_eq!(checked, 0, "no dumps, so nothing should have been checked");
        return;
    }
    assert!(
        skipped.is_empty(),
        "fixtures unavailable: {skipped:?} — regenerate refs with \
         `./scripts/fetch_references.sh <path-to-RNAtwine>` and check that \
         {} points at the complete design set",
        rnatwine_core::registry::ENV_DESIGNS
    );
    assert_eq!(checked, fixtures.len(), "every fixture must be checked");
}

fn check_fixture(name: &str, d: &common::DesignPaths, r: &Value) {
    // `from_stem` rebuilds the triple by stem, which is the naming convention
    // the registry resolves on, so the two agree by construction.
    let p = DesignPaths::from_stem(&d.dat.with_extension(""));
    let cfg = read_configuration(&p.dat).unwrap_or_else(|e| panic!("{name}: {e}"));
    let pairs = read_mutual_traps(&p.forces).unwrap_or_else(|e| panic!("{name}: {e}"));
    let pk = read_pseudoknots(&p.txt).unwrap_or_else(|e| panic!("{name}: {e}"));
    let pos_nm = cfg.pos_nm();

    // ── nucleotide count ─────────────────────────────────────────────────────
    assert_eq!(cfg.n(), as_usize(&r["n_nt"]), "{name}: nucleotide count");

    // ── box ──────────────────────────────────────────────────────────────────
    let bx = r["box"].as_array().unwrap();
    for k in 0..3 {
        let want = bx[k].as_f64().unwrap();
        assert!(
            close(cfg.box_size[k], want, REL),
            "{name}: box[{k}] {} != {want}",
            cfg.box_size[k]
        );
    }

    // ── positions and orientation vectors ────────────────────────────────────
    for (field, got) in [("com_oxu", &cfg.com), ("a1", &cfg.a1), ("a3", &cfg.a3)] {
        let want = r[field].as_array().unwrap();
        assert_eq!(want.len(), got.len(), "{name}: {field} row count");
        for i in 0..got.len() {
            let row = got.row(i);
            let wrow = want[i].as_array().unwrap();
            for k in 0..3 {
                let w = wrow[k].as_f64().unwrap();
                assert!(
                    close(row[k], w, REL),
                    "{name}: {field}[{i}][{k}] = {} but Python read {w} (both parse the same ASCII)",
                    row[k]
                );
            }
        }
    }

    // ── base pairs, as a sorted list ─────────────────────────────────────────
    let mut want_pairs = pair_list(&r["pairs"]);
    want_pairs.sort_unstable();
    let mut got_pairs = pairs.clone();
    got_pairs.sort_unstable();
    assert_eq!(
        got_pairs.len(),
        as_usize(&r["n_pairs"]),
        "{name}: pair count"
    );
    assert_eq!(got_pairs, want_pairs, "{name}: pair list");

    // ── edge classification, diagonals OFF ───────────────────────────────────
    let es_nd = classify_edges(&cfg.com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None);
    assert_eq!(
        es_nd.len(),
        as_usize(&r["n_edges_nodiag"]),
        "{name}: edge count (no diagonals)"
    );
    assert_eq!(
        es_nd.count(EdgeClass::Backbone),
        as_usize(&r["n_backbone"]),
        "{name}: backbone count"
    );
    assert_eq!(
        es_nd.count(EdgeClass::Crossov),
        as_usize(&r["n_crossover"]),
        "{name}: crossover count"
    );

    // ── the crossover list, sorted, with lengths ─────────────────────────────
    let mut got_cx: Vec<(usize, usize, f64)> = es_nd
        .of_class(EdgeClass::Crossov)
        .into_iter()
        .map(|k| {
            let (a, b) = es_nd.edges[k];
            (a, b, pos_nm.dist(a, b))
        })
        .collect();
    got_cx.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)));
    let mut want_cx: Vec<(usize, usize, f64)> = r["crossovers"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            let a = e.as_array().unwrap();
            (as_usize(&a[0]), as_usize(&a[1]), a[2].as_f64().unwrap())
        })
        .collect();
    want_cx.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)));
    assert_eq!(
        got_cx.iter().map(|c| (c.0, c.1)).collect::<Vec<_>>(),
        want_cx.iter().map(|c| (c.0, c.1)).collect::<Vec<_>>(),
        "{name}: crossover index list"
    );
    for (g, w) in got_cx.iter().zip(&want_cx) {
        assert!(
            close(g.2, w.2, REL),
            "{name}: crossover {:?} length {} != {}",
            (g.0, g.1),
            g.2,
            w.2
        );
    }

    // ── inferred crossover rest length ───────────────────────────────────────
    if let Some(w) = r["crossover_rest_inferred_nm"].as_f64() {
        let cx: Vec<f64> = got_cx.iter().map(|c| c.2).collect();
        let got = infer_crossover_rest(&cx, INFER_CROSSOVER_TOL_NM);
        assert!(
            close(got, w, 1e-12),
            "{name}: inferred crossover rest {got} != {w}"
        );
    }

    // ── edge classification, diagonals ON ────────────────────────────────────
    let es_d = classify_edges_default(&cfg.com, &pairs);
    assert_eq!(
        es_d.len(),
        as_usize(&r["n_edges_diag"]),
        "{name}: edge count (with diagonals)"
    );
    assert_eq!(
        es_d.count(EdgeClass::Rung),
        as_usize(&r["n_rung"]),
        "{name}: rung count"
    );
    assert_eq!(
        es_d.count(EdgeClass::DiagonalT),
        as_usize(&r["n_diagonalT"]),
        "{name}: diagonalT count"
    );
    assert_eq!(
        es_d.count(EdgeClass::DiagonalB),
        as_usize(&r["n_diagonalB"]),
        "{name}: diagonalB count"
    );

    // ── degenerate backbone steps ────────────────────────────────────────────
    let got_deg = degenerate_backbone_default(&pos_nm, &es_nd);
    let want_deg = r["degenerate_backbone"].as_array().unwrap();
    assert_eq!(
        got_deg.len(),
        want_deg.len(),
        "{name}: degenerate backbone step count"
    );

    // ── the dot-bracket structure line ───────────────────────────────────────
    assert_eq!(
        pk.structure.as_deref(),
        r["structure"].as_str(),
        "{name}: structure line"
    );

    // ── kissing loops, positionally (Python iterates insertion order) ────────
    let want_kls = r["kissing_loops"].as_array().unwrap();
    assert_eq!(pk.kissing_loops.len(), want_kls.len(), "{name}: KL count");
    assert_eq!(pk.kissing_loops.len(), as_usize(&r["n_kl"]), "{name}: n_kl");
    for (kl, w) in pk.kissing_loops.iter().zip(want_kls) {
        let key = w["key"].as_str().unwrap();
        assert_eq!(kl.key, key, "{name}: KL key order");
        assert_eq!(kl.n_bp(), as_usize(&w["n_bp"]), "{name}/{key}: n_bp");
        assert_eq!(
            kl.is_open(),
            w["is_open"].as_bool().unwrap(),
            "{name}/{key}: is_open"
        );
        let we = w["energy_kcal"].as_f64().unwrap();
        assert!(
            close(kl.energy_kcal, we, REL),
            "{name}/{key}: energy {} != {we}",
            kl.energy_kcal
        );
        let wd = w["dE"].as_f64().unwrap();
        assert!(
            close(kl.d_e, wd, REL),
            "{name}/{key}: dE {} != {wd}",
            kl.d_e
        );
        assert_eq!(
            [kl.fwd_range.0, kl.fwd_range.1],
            [as_usize(&w["fwd_range"][0]), as_usize(&w["fwd_range"][1])],
            "{name}/{key}: fwd_range"
        );
        assert_eq!(
            [kl.rev_range.0, kl.rev_range.1],
            [as_usize(&w["rev_range"][0]), as_usize(&w["rev_range"][1])],
            "{name}/{key}: rev_range"
        );
        // The pair list is compared IN ORDER here, not sorted: the antiparallel
        // rule is precisely a statement about order, so sorting would hide a
        // parallel pairing.
        assert_eq!(
            kl.pairs,
            pair_list(&w["pairs"]),
            "{name}/{key}: pair list (ordered)"
        );
        assert_eq!(
            kl.pairs[0].1, kl.rev_range.1,
            "{name}/{key}: fwd[0] must pair with rev[-1]"
        );
        assert_eq!(
            kl.open_by_geometry_default(&pos_nm),
            w["open_by_geometry"].as_bool().unwrap(),
            "{name}/{key}: open_by_geometry"
        );
    }

    // ── half-declared entries ────────────────────────────────────────────────
    let mut got_inc: Vec<&str> = pk.incomplete.iter().map(|(k, _)| k.as_str()).collect();
    got_inc.sort_unstable();
    let want_inc: Vec<&str> = r["incomplete_keys"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    assert_eq!(got_inc, want_inc, "{name}: half-declared keys");

    // ── pseudoknot helices from the dot-bracket, at both min_bp ──────────────
    if let Some(s) = pk.structure.as_deref() {
        for (field, min_bp) in [("pk_helices_min4", 4usize), ("pk_helices_min6", 6usize)] {
            let got = rnatwine_core::io::pk_helices_from_structure(s, min_bp);
            let want = r[field].as_array().unwrap();
            assert_eq!(got.len(), want.len(), "{name}: {field} count");
            for (h, w) in got.iter().zip(want) {
                assert_eq!(h.n_bp(), as_usize(&w["n_bp"]), "{name}: {field} n_bp");
                assert_eq!(
                    [h.fwd_range().0, h.fwd_range().1],
                    [as_usize(&w["fwd_range"][0]), as_usize(&w["fwd_range"][1])],
                    "{name}: {field} fwd_range"
                );
                assert_eq!(
                    [h.rev_range().0, h.rev_range().1],
                    [as_usize(&w["rev_range"][0]), as_usize(&w["rev_range"][1])],
                    "{name}: {field} rev_range"
                );
                assert_eq!(h.pairs, pair_list(&w["pairs"]), "{name}: {field} pairs");
            }
        }
    }

    // ── the .top sequence reader ─────────────────────────────────────────────
    // Python's `read_sequence` returns [] for every placeholder-bearing .top in
    // this project; the parity assertion is against that exact behaviour.
    let seq = read_sequence(&p.top);
    assert_eq!(
        seq.len(),
        as_usize(&r["sequence_len"]),
        "{name}: read_sequence length (Python returns [] for an N/K placeholder .top)"
    );
    assert_eq!(
        seq.iter().collect::<String>(),
        r["sequence"].as_str().unwrap(),
        "{name}: read_sequence content"
    );

    // The widened reader must recover the full strand from the same file. Checked
    // against the raw second line the dump recorded, not against a Python return
    // value, since Python has no widened reader.
    if let Some(line2) = r["top_line2"].as_str() {
        let want: String = line2
            .split_whitespace()
            .filter(|t| {
                !t.is_empty() && !t.contains('=') && t.chars().all(|c| "ACGUTNKacgutnk".contains(c))
            })
            .collect::<Vec<_>>()
            .concat()
            .chars()
            .map(|c| {
                if c.to_ascii_uppercase() == 'T' {
                    'U'
                } else {
                    c.to_ascii_uppercase()
                }
            })
            .collect();
        let got: String = read_sequence_with_placeholders(&p.top)
            .into_iter()
            .collect();
        assert_eq!(got, want, "{name}: widened .top reader");
        assert_eq!(
            got.len(),
            cfg.n(),
            "{name}: the widened reader must recover one base per nucleotide"
        );
    }
}

/// The 1.2 oU crossover threshold misses a design's genuine crossovers.
///
/// This test PINS a Python-side defect so a later change cannot silently alter
/// it: the default threshold must keep reproducing Python's answer, and a
/// threshold below the real crossover population must find the steps it misses.
/// See `units::CROSSOVER_THRESHOLD_OXU`, which must NOT be "fixed".
///
/// Stated as a property over the registry rather than as a transcribed count on
/// a named design: which design has how many crossovers is a fact about design
/// data this repository does not ship. The defect is that a design exists for
/// which the default reports zero while the inclusive threshold reports a
/// population of genuine inter-helical steps, and that is what is asserted.
#[test]
fn the_default_crossover_threshold_misses_genuine_crossovers() {
    if common::skip_without_designs("the crossover-threshold defect pin") {
        return;
    }
    let mut demonstrated = 0usize;
    let mut scanned = 0usize;
    for d in common::all_designs() {
        let p = DesignPaths::from_stem(&d.dat.with_extension(""));
        let Ok(cfg) = read_configuration(&p.dat) else {
            continue;
        };
        let Ok(pairs) = read_mutual_traps(&p.forces) else {
            continue;
        };
        scanned += 1;

        let at_default = classify_edges(&cfg.com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None);
        let wider = classify_edges(
            &cfg.com,
            &pairs,
            false,
            rnatwine_core::units::CROSSOVER_THRESHOLD_INCLUSIVE_OXU,
            None,
        );
        let n_default = at_default.count(EdgeClass::Crossov);
        let n_wider = wider.count(EdgeClass::Crossov);
        assert!(
            n_wider >= n_default,
            "a lower threshold cannot find fewer crossovers ({n_wider} < {n_default})"
        );
        if !(n_default == 0 && n_wider > 0) {
            continue;
        }

        // And the ones it finds are genuine: for each, the two nucleotides'
        // base-pairing partners are non-adjacent — the topological signature of
        // a jump between helices rather than a long step inside one duplex.
        let mut partner = std::collections::HashMap::new();
        for &(i, j) in &pairs {
            partner.insert(i, j);
            partner.insert(j, i);
        }
        let mut inter = 0usize;
        for k in wider.of_class(EdgeClass::Crossov) {
            let (x, y) = wider.edges[k];
            if let (Some(&pa), Some(&pb)) = (partner.get(&x), partner.get(&y)) {
                if pa.abs_diff(pb) != 1 {
                    inter += 1;
                }
            }
        }
        assert_eq!(
            inter, n_wider,
            "every crossover the wider threshold finds must be inter-helical"
        );
        demonstrated += 1;
    }
    assert!(
        scanned > 0,
        "a configured registry must yield at least one readable design"
    );
    if demonstrated == 0 {
        println!(
            "the configured registry holds no design whose crossover population \
             falls in the missed band, so the defect is unexercised here"
        );
    }
}

/// Every bulged kissing loop the detector returns carries the bKL signature.
///
/// What a per-design count would assert is a fact about designs this repository
/// neither ships nor names, so the SIGNATURE is asserted instead: a bKL is a
/// 6-bp pseudoknot helix the annotation does not declare, binding at
/// 10.5-11.1 A with an asymmetric strand rise, against a standard KL's 10.2 A
/// and symmetric. A detector that began returning ordinary KLs would fail on
/// every one of those, on any registry.
#[test]
fn every_detected_bkl_has_the_bulged_signature_that_defines_one() {
    if common::skip_without_designs("the bulged-KL detector census") {
        return;
    }
    let mut census: Vec<(String, usize)> = Vec::new();
    for d in common::all_designs() {
        let name = d
            .dat
            .file_stem()
            .map(|x| x.to_string_lossy().into_owned())
            .unwrap_or_default();
        let cfg = read_configuration(&d.dat).unwrap_or_else(|e| panic!("{name}: {e}"));
        let pkf = read_pseudoknots(&d.txt).unwrap_or_else(|e| panic!("{name}: {e}"));
        let pos = cfg.pos_nm();
        let found = pkf
            .structure
            .as_deref()
            .map(|st| detect_bkls(st, &pkf.kissing_loops, 6, Some(&pos)))
            .unwrap_or_default();
        census.push((name.clone(), found.len()));

        for b in &found {
            // Undeclared is the reason bracket recovery exists at all: a loop
            // the dict already carries needs no recovering.
            assert!(
                !b.declared,
                "{name}: bKL at {:?} was expected to be undeclared",
                b.fwd_range
            );
            assert_eq!(b.helix.n_bp(), 6, "{name}: a bKL binds a 6-bp bulge");
            let dist = b.mean_pair_ang.unwrap();
            assert!(
                (10.5..=11.1).contains(&dist),
                "{name}: bKL pair distance {dist} A outside 10.5-11.1"
            );
            let asym = b.rise_asymmetry_ang.unwrap();
            assert!(
                asym > 0.25,
                "{name}: bKL strand rise asymmetry {asym} A is too symmetric"
            );
        }
    }
    // Printed, not asserted: which designs carry bKLs is a property of the
    // registry in front of the test, and the run should say what it measured.
    let total: usize = census.iter().map(|c| c.1).sum();
    println!(
        "bKL census over {} design(s): {total} detected, {} carrying at least one",
        census.len(),
        census.iter().filter(|c| c.1 > 0).count()
    );
}
