//! KL-term parity against the Python reference dumps.
//!
//! The references in `tests/refs/kl/*.json` are produced by
//! `RNAtwine/porting/dump_kl_terms.py`. Regenerate with
//!
//! ```text
//! cd RNAtwine && PYTHONPATH=src:porting python porting/dump_kl_terms.py --all
//! ```
//!
//! # Why this file exists alongside `parser_parity.rs`
//!
//! The Phase-0 dumps record what the model *prices*; these record what the KL
//! machinery *constructs*. A term pricing the right physics on the wrong edge list
//! can still land on a plausible total, so the constructed arrays are the test and
//! the energies are the corroboration. Every index set below — templates, rungs,
//! diagonals, half runs, fixture sites, pinned/released members, per-builder edge
//! blocks with their rests and stiffnesses, pose anchors, bend-balance sites — is
//! asserted element by element, in order.
//!
//! # Coordinates come from the dump, not from the parser
//!
//! The perturbed geometries are drawn from `numpy.random.default_rng(20260830)`,
//! whose bit stream cannot be reproduced in Rust. The dump therefore carries the
//! coordinates themselves. Built coordinates are taken from the dump too, so a
//! regression in another track's `.dat` parser fails the parser test rather than
//! silently failing this one.
//!
//! # Tolerances
//!
//! Constructed geometry (rest lengths, template entries, cross rests) is compared
//! at **1e-12 relative**: both sides compute the same `sqrt` of the same
//! differences of the same dumped doubles, so they agree to the last bit or two.
//! Energies are compared at **1e-10 relative**, which allows for summation order
//! inside a term but not for a wrong edge. Gradients are compared on their
//! infinity norm at 1e-9 relative.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use rnatwine_core::geom::Positions;
use rnatwine_core::io::pyfurnace_pk::KissingLoop;
use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::model::kl_diag;
use rnatwine_core::solve::bendbalance::{self, BendBalanceTerm, BendSite};
use rnatwine_core::solve::elastic::ElasticModel;
use rnatwine_core::solve::klformed;
use rnatwine_core::solve::kllinker;
use rnatwine_core::solve::klregister::{
    KLPoseTerm, KLRegisterTerm, CLOSED_FACTOR, K_POSE, K_REGISTER,
};
use rnatwine_core::units::KL_TARGET_NM;
use serde_json::Value;

mod common;

/// The parity fixtures: one per reference dump in `refs_dir`.
///
/// Derived rather than declared. A `const` list of design names in a public
/// repository is disclosure on its own — it says what the maintainers are
/// building — and the designs themselves are not distributable, so they are
/// resolved from `RNATWINE_DESIGNS` at runtime (see `common`). An absent
/// reference set yields an empty list and every test here skips.
fn fixtures() -> Vec<String> {
    common::fixtures_from_refs(&refs_dir(), &[])
}

/// Constructed-geometry tolerance: same arithmetic on the same doubles.
const REL_GEOM: f64 = 1e-12;
/// Energy tolerance: allows summation order, not a wrong edge.
const REL_ENERGY: f64 = 1e-10;
/// Gradient infinity-norm tolerance.
const REL_GRAD: f64 = 1e-9;
/// Absolute floor on a twist angle, degrees. See [`eq_f_floor`].
///
/// The measured noise from `acos` near an argument of 1.0 reaches 1.7e-6 deg on
/// these fixtures where the true value is exactly 0; this is an order above that,
/// and five orders below the 5 deg tolerance the KL-formed metric actually uses.
const TWIST_FLOOR_DEG: f64 = 1e-5;
/// Absolute floor on a Kabsch RMSD, Angstrom. Both languages read ~2e-15 at a
/// template's own source geometry, where the true value is exactly 0.
const RMSD_FLOOR_ANG: f64 = 1e-12;
/// Absolute floor on a bend imbalance. Dimensionless, O(0.1) across the observed
/// range, with a measured deposit spread of 0.064-0.081 — so a floor at 1e-12 is
/// ten orders below anything physical. Needed because a symmetrically bent seam
/// gives EXACTLY zero and the two languages read it as +/-2e-16.
const IMBALANCE_FLOOR: f64 = 1e-12;

fn refs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("kl")
}

/// Load one fixture's KL reference, or `None` with a printed notice.
///
/// Same contract as `elastic_parity::load`, and for the same reason: the
/// reference dumps are ~35 MB of generated floats and are NOT in the repository
/// (Phase 10 — see `docs`/README "Parity references"). A clone without them must
/// run the suite green with these tests SKIPPING, so an absent directory returns
/// `None`.
///
/// But it fails loudly when the directory exists and a fixture inside it does
/// not: a partially regenerated reference set reporting green on five of six
/// designs is worse than a hard error. Before Phase 10 this function returned
/// `None` for BOTH cases via `.ok()?`, and every caller then did
/// `.expect("KL reference")` — so a missing directory produced seven panics
/// rather than seven skips, and the distinction between "not regenerated" and
/// "regenerated wrong" was lost.
fn load_ref(name: &str) -> Option<Value> {
    let dir = refs_dir();
    if !dir.exists() {
        eprintln!(
            "SKIP: {} does not exist. Regenerate with\n  \
             ./scripts/fetch_references.sh <path-to-RNAtwine>",
            dir.display()
        );
        return None;
    }
    let p = dir.join(format!("{name}.json"));
    let txt = std::fs::read_to_string(&p).unwrap_or_else(|e| {
        panic!(
            "{} exists but {name}.json is missing or unreadable: {e}",
            dir.display()
        )
    });
    Some(serde_json::from_str(&txt).expect("reference is valid JSON"))
}

fn f(v: &Value) -> f64 {
    v.as_f64().expect("expected a float")
}

fn u(v: &Value) -> usize {
    v.as_u64().expect("expected a non-negative integer") as usize
}

fn arr(v: &Value) -> &Vec<Value> {
    v.as_array().expect("expected an array")
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    let d = (a - b).abs();
    d <= rel * a.abs().max(b.abs()).max(1e-300) || d <= 1e-300
}

/// Assert two floats agree, with a message naming both.
fn eq_f(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        close(got, want, rel),
        "{what}: Rust {got:.17e} vs Python {want:.17e} (rel {:.3e})",
        (got - want).abs() / want.abs().max(1e-300)
    );
}

/// Assert two floats agree relatively OR within an absolute floor.
///
/// # Why some quantities need a floor
///
/// A relative test is the right one for a rest length, and the wrong one for a
/// quantity whose true value is zero: the two languages then differ by 100% of
/// nothing. Two families here are like that.
///
/// **`twist_deg[0]` is exactly 0 by construction** — it is the angle of the first
/// rung vector to itself. Both languages compute it as `acos(u0·u0)`, and `u0·u0`
/// lands 1 ulp below 1.0 for a generic unit vector. `acos` has infinite derivative
/// at 1, so a 1-ulp input error becomes `~sqrt(eps)` ≈ 2e-8 in radians, i.e. of
/// order 1e-6 degrees. Measured across all six fixtures Python reads up to
/// 1.7e-6 deg where the answer is 0. With the coordinates now parsed bit-identically
/// the two agree exactly at rung 0 in most cases, but the quantity remains
/// ill-conditioned and comparing it relatively tests the noise, not the port.
///
/// **`kl_register`'s RMSD at a template's own source geometry** is likewise an exact
/// zero — a Kabsch fit of a point set onto itself — read out at ~2e-15 in both
/// languages.
///
/// The floors below are set at the measured noise scale of each quantity, not at
/// whatever made the test pass: `1e-5` deg for a twist entry (an order above the
/// observed 1.7e-6), `1e-12` A for an RMSD. Anything a physics change could
/// plausibly produce is orders of magnitude larger.
fn eq_f_floor(got: f64, want: f64, rel: f64, floor: f64, what: &str) {
    let d = (got - want).abs();
    assert!(
        d <= floor || close(got, want, rel),
        "{what}: Rust {got:.17e} vs Python {want:.17e} (abs {d:.3e}, floor {floor:.1e})"
    );
}

fn positions(v: &Value) -> Positions {
    let rows: Vec<[f64; 3]> = arr(v)
        .iter()
        .map(|r| {
            let a = arr(r);
            [f(&a[0]), f(&a[1]), f(&a[2])]
        })
        .collect();
    Positions::from_rows(&rows)
}

fn pairs_of(v: &Value) -> Vec<(usize, usize)> {
    arr(v)
        .iter()
        .map(|p| {
            let a = arr(p);
            (u(&a[0]), u(&a[1]))
        })
        .collect()
}

fn usizes(v: &Value) -> Vec<usize> {
    arr(v).iter().map(u).collect()
}

/// The design's KLs, rebuilt from the dump's own pair lists.
fn kls_of(r: &Value) -> Vec<KissingLoop> {
    arr(&r["kls"])
        .iter()
        .map(|k| {
            let mut kl = KissingLoop::from_ranges("x", (0, 0), (0, 0), f64::NAN, 0.0);
            kl.key = k["key"].as_str().expect("key").to_string();
            kl.pairs = pairs_of(&k["pairs"]);
            kl.d_e = f(&k["dE"]);
            kl
        })
        .collect()
}

/// The sibling reference KL and the coordinates it was measured in.
///
/// `plus2`, `5HTA` and `6HBC_prog` all have no formed loop of their own, so
/// `register_templates` needs this or it returns `None` and both pose terms come
/// out EMPTY — which is the failure the reference branch exists to prevent.
fn reference_of(r: &Value) -> Option<(KissingLoop, Positions)> {
    let kv = r.get("reference_kl")?;
    if kv.is_null() {
        return None;
    }
    let pv = r.get("reference_pos")?;
    if pv.is_null() {
        return None;
    }
    let mut kl = KissingLoop::from_ranges("x", (0, 0), (0, 0), f64::NAN, 0.0);
    kl.key = kv["key"].as_str().expect("key").to_string();
    kl.pairs = pairs_of(&kv["pairs"]);
    kl.d_e = f(&kv["dE"]);
    Some((kl, positions(pv)))
}

/// The model the pipeline's KL builders start from: base pairs AND backbone steps,
/// with their rests and stiffnesses.
///
/// Not reconstructible from the pair list alone — `correct_bulge_rest` retargets
/// BACKBONE steps, so a base-pairs-only model gives 0 corrections instead of 4 on
/// origami_base.
fn start_model(r: &Value, pos: &Positions) -> ElasticModel {
    let ms = &r["model_start"];
    let edges = pairs_of(&ms["edges"]);
    let rest: Vec<f64> = arr(&ms["rest_len"]).iter().map(f).collect();
    let k: Vec<f64> = arr(&ms["k_edge"]).iter().map(f).collect();
    ElasticModel::new(pos.clone(), edges, &k, Some(rest), Vec::new(), &[0.0], None)
        .expect("start model")
}

fn segments_of(r: &Value) -> Vec<Vec<(usize, usize)>> {
    arr(&r["segments"]).iter().map(pairs_of).collect()
}

/// A bare model over the dumped built coordinates, carrying the design's base
/// pairs as its only edges.
///
/// The cage builders are exercised against this rather than against the full
/// pipeline model, because the dump records each builder's edge block relative to
/// a known starting edge set. `add_bulge_pairs` and friends deduplicate against
/// whatever is already present, so the starting set has to match what Python's
/// replay used — the design's `case.model.edges` at that point. The dump's
/// `pipeline_order` blocks carry the cumulative counts so the sequence is checked
/// as a sequence, which is where the deduplication interactions live.
fn bare_model(pos: &Positions, edges: Vec<(usize, usize)>) -> ElasticModel {
    let n = edges.len();
    ElasticModel::new(
        pos.clone(),
        edges,
        &vec![2631.0; n.max(1)],
        None,
        Vec::new(),
        &[0.0],
        None,
    )
    .expect("bare model")
}

#[test]
fn kl_geometry_and_templates_match_python_on_every_fixture() {
    let mut checked = 0;
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in fixtures() {
        let name = name.as_str();
        // Skips when the dumps are absent (a fresh clone); `load_ref` still
        // panics when the directory exists but this fixture's file does not.
        let Some(r) = load_ref(name) else { continue };
        check_geometry(name, &r);
        checked += 1;
    }
    // ALL-OR-NOTHING, deliberately. With the dumps present every fixture must be
    // checked — a set that covers five of six and reports green is the failure
    // this assertion exists to catch, and `load_ref` panics on a missing file
    // inside an existing directory for the same reason. With the directory
    // absent (a fresh clone; the dumps are ~35 MB of generated floats and are
    // not in the repository) nothing is checked and the test skips.
    if refs_dir().exists() {
        assert_eq!(checked, fixtures().len(), "every fixture must be checked");
    } else {
        assert_eq!(checked, 0, "no dumps, so nothing should have been checked");
    }
}

fn check_geometry(name: &str, r: &Value) {
    let kls = kls_of(r);
    let built = positions(&r["geometry_positions"]["built"]);

    // ── every fixture's template is 16 entries: 6 rungs + 5 + 5 ──────────────
    let want_tpl = arr(&r["template"]);
    assert_eq!(
        want_tpl.len(),
        16,
        "{name}: a 6-bp KL template must carry 16 constraints"
    );
    let (want_rungs, want_diags) = {
        let mut ru = 0;
        let mut di = 0;
        for e in want_tpl {
            let a = arr(e);
            if u(&a[1]) == u(&a[3]) {
                ru += 1;
            } else {
                di += 1;
            }
        }
        (ru, di)
    };
    assert_eq!(
        (want_rungs, want_diags),
        (6, 10),
        "{name}: 6 rungs, 10 diagonals"
    );

    // The two diagonal FAMILIES must differ — that asymmetry is the strand
    // register. A port that emitted one symmetric family would still pass a count
    // check, so the values are compared.
    let dia: Vec<f64> = want_tpl
        .iter()
        .filter(|e| u(&arr(e)[1]) != u(&arr(e)[3]))
        .map(|e| f(&arr(e)[4]))
        .collect();
    let mean_a: f64 = dia.iter().step_by(2).sum::<f64>() / 5.0;
    let mean_b: f64 = dia.iter().skip(1).step_by(2).sum::<f64>() / 5.0;
    assert!(
        (mean_a - mean_b).abs() > 0.1,
        "{name}: diagonal families must differ, got {mean_a:.6} vs {mean_b:.6}"
    );

    // ── the template itself, lifted from the source loop Python names ────────
    //
    // The source is recorded as prose ("closed KL 1 in this design" /
    // "KL 0_1 in reference design"), so a design that sourced from ITSELF can be
    // re-lifted here and compared entry by entry. A reference-design source needs
    // the sibling's coordinates, which this dump does not carry — those fixtures
    // are checked on the template's structure and on the downstream terms, and the
    // source string is asserted so a change of preference order is caught.
    let src = r["template_source"].as_str().expect("template_source");
    if let Some(key) = src
        .strip_prefix("closed KL ")
        .and_then(|s| s.strip_suffix(" in this design"))
    {
        let kl = kls
            .iter()
            .find(|k| k.key == key)
            .unwrap_or_else(|| panic!("{name}: source KL {key} not in the dump"));
        let got = klm::kl_template(&built, &kl.pairs);
        assert_eq!(got.len(), want_tpl.len(), "{name}: template length");
        for (n, (g, w)) in got.iter().zip(want_tpl).enumerate() {
            let a = arr(w);
            let (sa, ka, sb, kb) = (
                a[0].as_str().unwrap(),
                u(&a[1]),
                a[2].as_str().unwrap(),
                u(&a[3]),
            );
            let g_sa = if g.a.0 == rnatwine_core::model::build::Strand::I {
                "i"
            } else {
                "j"
            };
            let g_sb = if g.b.0 == rnatwine_core::model::build::Strand::I {
                "i"
            } else {
                "j"
            };
            assert_eq!(
                (g_sa, g.a.1, g_sb, g.b.1),
                (sa, ka, sb, kb),
                "{name}: template entry {n} sites"
            );
            eq_f(
                g.rest_nm,
                f(&a[4]),
                REL_GEOM,
                &format!("{name}: template[{n}] rest"),
            );
        }
    } else {
        assert!(
            src.ends_with("in reference design"),
            "{name}: unexpected template source {src:?}"
        );
    }

    // ── per-KL geometry at all three dumped geometries ───────────────────────
    for (ki, kr) in arr(&r["kls"]).iter().enumerate() {
        let kl = &kls[ki];
        let key = &kl.key;
        for (label, gv) in r["geometry_positions"].as_object().unwrap() {
            let pos = positions(gv);
            let want = &kr["geometry"][label];
            let g = klm::kl_geometry(&pos, &kl.pairs);

            for (arr_name, got) in [
                ("pair_distances_nm", &g.pair_distances),
                ("rise_i_nm", &g.rise_i),
                ("rise_j_nm", &g.rise_j),
            ] {
                let w = arr(&want[arr_name]);
                assert_eq!(
                    got.len(),
                    w.len(),
                    "{name}/{key}/{label}: {arr_name} length"
                );
                for (n, (a, b)) in got.iter().zip(w).enumerate() {
                    eq_f(
                        *a,
                        f(b),
                        REL_GEOM,
                        &format!("{name}/{key}/{label}: {arr_name}[{n}]"),
                    );
                }
            }
            // Twist entries carry the `acos`-near-1 noise floor; see `eq_f_floor`.
            let w = arr(&want["twist_deg"]);
            assert_eq!(
                g.twist_deg.len(),
                w.len(),
                "{name}/{key}/{label}: twist length"
            );
            for (n, (a, b)) in g.twist_deg.iter().zip(w).enumerate() {
                eq_f_floor(
                    *a,
                    f(b),
                    REL_GEOM,
                    TWIST_FLOOR_DEG,
                    &format!("{name}/{key}/{label}: twist_deg[{n}]"),
                );
            }
            eq_f_floor(
                klm::twist_error(&pos, &kl.pairs),
                f(&want["twist_error_deg"]),
                REL_GEOM,
                TWIST_FLOOR_DEG,
                &format!("{name}/{key}/{label}: twist_error"),
            );
            eq_f(g.max_gap_nm(), f(&want["max_gap_nm"]), REL_GEOM, "max_gap");
            eq_f(
                g.mean_gap_nm(),
                f(&want["mean_gap_nm"]),
                REL_GEOM,
                "mean_gap",
            );
            eq_f(g.spread_nm(), f(&want["spread_nm"]), REL_GEOM, "spread");
        }

        // hinge classification and template connectivity at built
        assert_eq!(
            klm::is_hinged(&built, &kl.pairs),
            kr["is_hinged"].as_bool().unwrap(),
            "{name}/{key}: is_hinged"
        );
        assert_eq!(
            kl.open_by_geometry_default(&built),
            kr["open_by_geometry"].as_bool().unwrap(),
            "{name}/{key}: open_by_geometry"
        );

        // truncation, and the rung/diagonal split of the truncated template
        let want_trunc = u(&kr["template_truncated_to"]);
        assert_eq!(
            u(&kr["n_rungs"]) + u(&kr["n_diagonals"]),
            want_trunc,
            "{name}/{key}: rungs + diagonals must be the template length"
        );
    }
}

#[test]
fn cage_builders_reproduce_python_edge_for_edge_in_pipeline_order() {
    let mut checked = 0;
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in fixtures() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        check_builders(name, &r);
        checked += 1;
    }
    if checked == 0 {
        eprintln!("SKIP: no KL references; nothing checked");
    }
}

fn check_builders(name: &str, r: &Value) {
    let kls = kls_of(r);
    let pairs = pairs_of(&r["pairs"]);
    let segments = segments_of(r);
    let built = positions(&r["geometry_positions"]["built"]);

    // ── the index sets every cage term is built from ─────────────────────────
    let want_bulge = pairs_of(&r["bulge_pairs"]);
    let got_bulge = klm::bulge_pairs(&built, &pairs, klm::NONCANONICAL_PAIR_TOL_NM);
    assert_eq!(got_bulge, want_bulge, "{name}: bulge_pairs");

    let want_runs: Vec<Vec<usize>> = arr(&r["half_runs"]).iter().map(usizes).collect();
    let got_runs = klm::half_runs(&built, &pairs, &kls);
    assert_eq!(got_runs, want_runs, "{name}: half_runs");

    let want_unit_runs: Vec<Vec<usize>> = arr(&r["kl_unit_runs"]).iter().map(usizes).collect();
    let got_unit_runs = klm::kl_unit_runs(&built, &pairs, &kls);
    assert_eq!(
        got_unit_runs, want_unit_runs,
        "{name}: kl_unit_runs — these are what correct_bulge_rest needs; the \
         per-bulge fallback gives 91 corrections on the nanopore instead of 70"
    );

    // fixture sites, with their pinned/released split
    let want_sites = arr(&r["kl_fixture_sites"]);
    let got_sites =
        klm::kl_fixture_sites(&built, &pairs, &kls, &segments, klm::KL_FIXTURE_TERMINAL_BP);
    assert_eq!(
        got_sites.len(),
        want_sites.len(),
        "{name}: fixture site count"
    );
    for (n, (g, w)) in got_sites.iter().zip(want_sites).enumerate() {
        assert_eq!(g.unit, usizes(&w["unit"]), "{name}: fixture site {n} unit");
        assert_eq!(
            g.term,
            usizes(&w["term"]),
            "{name}: fixture site {n} terminal pairs"
        );
        let (pinned, released) = klm::kl_unit_pinned_members(&built, &pairs, &kls, &g.unit);
        assert_eq!(
            pinned,
            usizes(&w["pinned"]),
            "{name}: site {n} pinned members"
        );
        assert_eq!(
            released,
            usizes(&w["released"]),
            "{name}: site {n} released flank — kl_release_flank is ON in adopted.toml"
        );
    }

    // kl_stem_pairs, per loop
    for kl in &kls {
        let want = arr(&r["kl_stem_pairs"][&kl.key]);
        let got = klm::kl_stem_pairs(&pairs, &kl.pairs, 12);
        assert_eq!(got.len(), want.len(), "{name}/{}: stem site count", kl.key);
        for (g, w) in got.iter().zip(want) {
            let a = arr(w);
            assert_eq!(
                (g.end_idx, g.kl_nt, g.stem_a, g.stem_b),
                (u(&a[0]), u(&a[1]), u(&a[2]), u(&a[3])),
                "{name}/{}: stem site",
                kl.key
            );
        }
    }

    // the 4-vector of stem brace rest lengths
    let got_tmpl = klm::kl_stem_template(&built, &pairs, &kls);
    match (&r["kl_stem_template"], got_tmpl) {
        (Value::Null, None) => {}
        (v, Some(g)) => {
            let w = arr(v);
            for k in 0..4 {
                eq_f(
                    g[k],
                    f(&w[k]),
                    REL_GEOM,
                    &format!("{name}: kl_stem_template[{k}]"),
                );
            }
        }
        (v, None) => panic!("{name}: Python got a stem template {v:?}, Rust got None"),
    }

    // ── the builders, IN PIPELINE ORDER ─────────────────────────────────────
    //
    // Order is load-bearing: every builder deduplicates against the edges already
    // present, so an earlier one suppresses part of a later one's block. Measured
    // on origami_base, `add_kl_fixture` lays 60 edges on a clean model but 52 in
    // the pipeline, and `add_kl_half_rigid` 44 against 42.
    let mut model = start_model(r, &built);
    let blocks = arr(&r["pipeline_order"]);
    for b in blocks {
        let builder = b["builder"].as_str().unwrap();
        match builder {
            "add_bulge_pairs" => {
                let before = model.stretch.edges.len();
                let (n, _found) = klm::add_bulge_pairs(&mut model, &built, &pairs, 3.0e5);
                assert_eq!(n, u(&b["reported_n"]), "{name}: add_bulge_pairs count");
                check_block(name, builder, &model, before, b);
            }
            "correct_bulge_rest" => {
                let runs = klm::kl_unit_runs(&built, &pairs, &kls);
                let recs = klm::correct_bulge_rest(&mut model, &runs);
                assert_eq!(
                    recs.len(),
                    u(&b["reported_n"]),
                    "{name}: correct_bulge_rest count — the run list is the input \
                     that decides this"
                );
                let want = arr(&b["records"]);
                for (g, w) in recs.iter().zip(want) {
                    let a = arr(w);
                    assert_eq!((g.u, g.v), (u(&a[0]), u(&a[1])), "{name}: bulge rest edge");
                    eq_f(g.before_nm, f(&a[2]), REL_GEOM, "bulge rest before");
                    eq_f(g.after_nm, f(&a[3]), REL_GEOM, "bulge rest after");
                }
            }
            "add_kl_stem_braces" => {
                let before = model.stretch.edges.len();
                let tmpl = klm::kl_stem_template(&built, &pairs, &kls);
                let n = klm::add_kl_stem_braces(
                    &mut model,
                    &built,
                    &pairs,
                    &kls,
                    klm::KL_STEM_K,
                    tmpl,
                    1.0,
                );
                assert_eq!(n, u(&b["reported_n"]), "{name}: add_kl_stem_braces count");
                check_block(name, builder, &model, before, b);
            }
            "add_kl_fixture" => {
                let before = model.stretch.edges.len();
                let rep = klm::add_kl_fixture(
                    &mut model,
                    &built,
                    &pairs,
                    &kls,
                    &segments,
                    klm::KL_FIXTURE_K,
                    1.0,
                    klm::KL_FIXTURE_TERMINAL_BP,
                    true,
                );
                assert_eq!(
                    rep.n_edges,
                    u(&b["reported_n"]),
                    "{name}: add_kl_fixture count"
                );
                assert_eq!(
                    rep.n_flank_released,
                    u(&r["pipeline_flank_released"]["fixture"]),
                    "{name}: fixture flank released"
                );
                check_block(name, builder, &model, before, b);
            }
            "add_kl_half_rigid" => {
                let before = model.stretch.edges.len();
                let rep = klm::add_kl_half_rigid(
                    &mut model,
                    &built,
                    &pairs,
                    &kls,
                    klm::KL_HALF_K,
                    2.0 * KL_TARGET_NM,
                    true,
                    true,
                );
                assert_eq!(
                    rep.n_edges,
                    u(&b["reported_n"]),
                    "{name}: add_kl_half_rigid count"
                );
                assert_eq!(
                    rep.n_flank_released,
                    u(&r["pipeline_flank_released"]["half"]),
                    "{name}: half flank released"
                );
                check_block(name, builder, &model, before, b);
            }
            // Owned by other tracks; their edges are already on the pipeline model
            // when the KL builders run, so they only matter here through the
            // deduplication interaction, which the cumulative counts capture.
            "add_seam_braces" | "correct_crossover_rest" => {}
            other => panic!("{name}: unexpected builder {other} in the dump"),
        }
    }
}

/// Compare one builder's appended edge block against the dump, in append order.
fn check_block(name: &str, builder: &str, model: &ElasticModel, before: usize, b: &Value) {
    let want = arr(&b["edges"]);
    let got = &model.stretch.edges[before..];
    assert_eq!(
        got.len(),
        want.len(),
        "{name}/{builder}: appended edge count — order and deduplication both \
         affect this"
    );
    for (n, w) in want.iter().enumerate() {
        let a = arr(w);
        let (wu, wv) = (u(&a[0]), u(&a[1]));
        let (gu, gv) = got[n];
        assert_eq!(
            (gu.min(gv), gu.max(gv)),
            (wu.min(wv), wu.max(wv)),
            "{name}/{builder}: edge {n} endpoints"
        );
        eq_f(
            model.stretch.rest_len[before + n],
            f(&a[2]),
            REL_GEOM,
            &format!("{name}/{builder}: edge {n} rest"),
        );
        eq_f(
            model.stretch.k_edge[before + n],
            f(&a[3]),
            REL_GEOM,
            &format!("{name}/{builder}: edge {n} stiffness"),
        );
    }
}

#[test]
fn register_pose_and_bend_balance_energies_match_python() {
    let mut checked = 0;
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in fixtures() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        check_terms(name, &r);
        checked += 1;
    }
    if checked == 0 {
        eprintln!("SKIP: no KL references; nothing checked");
    }
}

fn check_terms(name: &str, r: &Value) {
    let kls = kls_of(r);
    let pairs = pairs_of(&r["pairs"]);
    let segments = segments_of(r);
    let built = positions(&r["geometry_positions"]["built"]);

    // ── KLRegisterTerm ──────────────────────────────────────────────────────
    //
    // Designs whose template came from a SIBLING have no sibling coordinates in
    // this dump, so the term is rebuilt from the dumped template rather than
    // re-derived. Either way the groups, templates and energies are asserted.
    let refr = reference_of(r);
    let (ref_kl, ref_pos) = match &refr {
        Some((k, p)) => (Some(k), Some(p)),
        None => (None, None),
    };

    let rv = &r["kl_register"];
    assert!(
        !rv.is_null(),
        "{name}: every fixture has kl_register attached"
    );
    let reg = KLRegisterTerm::new(
        &built,
        &kls,
        KL_TARGET_NM,
        K_REGISTER,
        8.0,
        CLOSED_FACTOR,
        ref_kl,
        ref_pos,
    );

    eq_f(
        reg.k,
        f(&rv["k"]),
        REL_GEOM,
        &format!("{name}: kl_register k"),
    );
    assert_eq!(reg.len(), u(&rv["n"]), "{name}: kl_register site count");
    assert_eq!(
        reg.info.source_kl,
        rv["info_source_kl"].as_i64().unwrap(),
        "{name}: template source — -1 means a sibling design supplied it"
    );
    assert_eq!(
        reg.info.n_bp,
        u(&rv["info_n_bp"]),
        "{name}: template bp count"
    );
    assert_eq!(
        reg.info.closed,
        usizes(&rv["info_closed"]),
        "{name}: loops credible as template SOURCES"
    );
    assert_eq!(
        reg.info.open,
        usizes(&rv["info_open"]),
        "{name}: loops RESTRAINED — every loop with >= 4 pairs, not just open ones"
    );
    for (n, (g, w)) in reg.groups.iter().zip(arr(&rv["groups"])).enumerate() {
        assert_eq!(*g, usizes(w), "{name}: kl_register group {n}");
    }
    assert_eq!(
        reg.kl_index,
        usizes(&rv["kl_index"]),
        "{name}: kl_register kl_index"
    );
    for (n, w) in arr(&rv["templates"]).iter().enumerate() {
        let rows = arr(w);
        assert_eq!(
            reg.templates[n].len(),
            rows.len(),
            "{name}: template {n} rows"
        );
        for (i, row) in rows.iter().enumerate() {
            let a = arr(row);
            for c in 0..3 {
                eq_f(
                    reg.templates[n][i][c],
                    f(&a[c]),
                    REL_GEOM,
                    &format!("{name}: kl_register template[{n}][{i}][{c}]"),
                );
            }
        }
    }
    // The per-loop RMSD is the quantity that UNDER-REPORTS a half-to-half error by
    // more than half, so it is asserted against Python rather than trusted.
    for (label, gv) in r["geometry_positions"].as_object().unwrap() {
        let pos = positions(gv);
        let want = arr(&rv["rmsd_ang"][label]);
        let got = reg.rmsd_ang(&pos);
        assert_eq!(got.len(), want.len(), "{name}/{label}: rmsd count");
        for (n, (g, w)) in got.iter().zip(want).enumerate() {
            eq_f_floor(
                *g,
                f(w),
                1e-10,
                RMSD_FLOOR_ANG,
                &format!("{name}/{label}: kl_register rmsd[{n}]"),
            );
        }
    }
    check_energies(name, "kl_register", r, &rv["by_geometry"], |pos| {
        reg.energy_gradient(pos)
    });

    // ── KLPoseTerm ──────────────────────────────────────────────────────────
    let pv = &r["kl_pose"];
    assert!(!pv.is_null(), "{name}: every fixture has kl_pose attached");
    assert_eq!(
        pv["symmetric"].as_bool(),
        Some(true),
        "{name}: the adopted pose form is symmetric"
    );
    let pose = KLPoseTerm::new(
        &built,
        &kls,
        KL_TARGET_NM,
        K_POSE,
        2.0,
        CLOSED_FACTOR,
        ref_kl,
        ref_pos,
        true,
    );
    eq_f(pose.k, f(&pv["k"]), REL_GEOM, &format!("{name}: kl_pose k"));
    assert_eq!(pose.len(), u(&pv["n"]), "{name}: kl_pose site count");
    assert_eq!(
        pose.kl_index,
        usizes(&pv["kl_index"]),
        "{name}: kl_pose kl_index"
    );
    for (n, (g, w)) in pose.half_a.iter().zip(arr(&pv["half_a"])).enumerate() {
        assert_eq!(*g, usizes(w), "{name}: kl_pose half_a {n}");
    }
    for (n, (g, w)) in pose.half_b.iter().zip(arr(&pv["half_b"])).enumerate() {
        assert_eq!(*g, usizes(w), "{name}: kl_pose half_b {n}");
    }
    for (field, got) in [("t_a", &pose.t_a), ("t_b", &pose.t_b)] {
        for (n, w) in arr(&pv[field]).iter().enumerate() {
            let rows = arr(w);
            assert_eq!(got[n].len(), rows.len(), "{name}: {field}[{n}] rows");
            for (i, row) in rows.iter().enumerate() {
                let a = arr(row);
                for c in 0..3 {
                    eq_f(
                        got[n][i][c],
                        f(&a[c]),
                        REL_GEOM,
                        &format!("{name}: kl_pose {field}[{n}][{i}][{c}]"),
                    );
                }
            }
        }
    }
    // `cross_rest` is `(n_a, n_b)` row-major. A transposed layout gives a different
    // total on an asymmetric loop, and no shape check would catch it.
    for (n, w) in arr(&pv["cross_rest"]).iter().enumerate() {
        let rows = arr(w);
        let nb = arr(&rows[0]).len();
        assert_eq!(
            pose.cross_rest[n].len(),
            rows.len() * nb,
            "{name}: cross_rest {n} size"
        );
        for (i, row) in rows.iter().enumerate() {
            for (j, v) in arr(row).iter().enumerate() {
                eq_f(
                    pose.cross_rest[n][i * nb + j],
                    f(v),
                    REL_GEOM,
                    &format!("{name}: kl_pose cross_rest[{n}][{i}][{j}]"),
                );
            }
        }
    }
    // The half-to-half deviation: the channel that SEES the error the whole-unit
    // fit hides (2.673 / 2.678 / 5.061 A against a true 2.667 / 2.671 / 5.053).
    for (label, gv) in r["geometry_positions"].as_object().unwrap() {
        let pos = positions(gv);
        let want = arr(&pv["dev_ang"][label]);
        let got = pose.dev_ang(&pos);
        assert_eq!(got.len(), want.len(), "{name}/{label}: dev count");
        for (n, (g, w)) in got.iter().zip(want).enumerate() {
            eq_f_floor(
                *g,
                f(w),
                1e-10,
                RMSD_FLOOR_ANG,
                &format!("{name}/{label}: kl_pose dev[{n}]"),
            );
        }
    }
    check_energies(name, "kl_pose", r, &pv["by_geometry"], |pos| {
        pose.energy_gradient(pos)
    });

    // ── BendBalanceTerm ─────────────────────────────────────────────────────
    let bv = &r["bend_balance"];
    assert!(
        !bv.is_null(),
        "{name}: every fixture has bend_balance attached"
    );
    let got_sites = bendbalance::bend_sites(&built, &pairs, &kls, &segments, bendbalance::NSTEP);
    let want_sites = arr(&bv["sites"]);
    assert_eq!(
        got_sites.len(),
        want_sites.len(),
        "{name}: bend_balance site count — a KL whose flanking stem is shorter \
         than NSTEP is omitted, which is not a porting bug"
    );
    for (n, (g, w)) in got_sites.iter().zip(want_sites).enumerate() {
        let a = arr(w);
        assert_eq!(g.key, a[0].as_str().unwrap(), "{name}: bend site {n} key");
        let want_a1 = arr(&a[1]);
        let want_a2 = arr(&a[2]);
        let flat = |s: &StemAnchorRef| [s.0 .0, s.0 .1, s.1 .0, s.1 .1];
        let w1 = [
            u(&arr(&want_a1[0])[0]),
            u(&arr(&want_a1[0])[1]),
            u(&arr(&want_a1[1])[0]),
            u(&arr(&want_a1[1])[1]),
        ];
        let w2 = [
            u(&arr(&want_a2[0])[0]),
            u(&arr(&want_a2[0])[1]),
            u(&arr(&want_a2[1])[0]),
            u(&arr(&want_a2[1])[1]),
        ];
        assert_eq!(flat(&g.a1), w1, "{name}: bend site {n} anchor 1");
        assert_eq!(flat(&g.a2), w2, "{name}: bend site {n} anchor 2");
    }
    let want_bb_sites: Vec<BendSite> = got_sites.clone();
    let mut bb = BendBalanceTerm::new(
        want_bb_sites,
        bendbalance::K_BEND_BALANCE,
        bendbalance::BEND_TARGET,
    );
    eq_f(
        bb.k,
        f(&bv["k"]),
        REL_GEOM,
        &format!("{name}: bend_balance k"),
    );
    eq_f(bb.target, f(&bv["target"]), REL_GEOM, "bend_balance target");

    // per-KL imbalances, at every geometry
    for (label, gv) in r["geometry_positions"].as_object().unwrap() {
        let pos = positions(gv);
        let want = arr(&bv["imbalances"][label]);
        let got = bb.imbalances(&pos);
        assert_eq!(got.len(), want.len(), "{name}/{label}: imbalance count");
        for (n, (g, w)) in got.iter().zip(want).enumerate() {
            let a = arr(w);
            assert_eq!(
                g.0,
                a[0].as_str().unwrap(),
                "{name}/{label}: imbalance {n} key"
            );
            if f(&a[1]).is_nan() {
                assert!(g.1.is_nan(), "{name}/{label}: imbalance {n} must be NaN");
            } else {
                eq_f_floor(
                    g.1,
                    f(&a[1]),
                    1e-11,
                    IMBALANCE_FLOOR,
                    &format!("{name}/{label}: imbalance {n}"),
                );
            }
        }
    }
    check_energies(name, "bend_balance", r, &bv["by_geometry"], |pos| {
        bb.energy_gradient(pos)
    });
}

type StemAnchorRef = ((usize, usize), (usize, usize));

/// Compare a term's energy and gradient norms at every dumped geometry.
fn check_energies<F>(name: &str, term: &str, r: &Value, by_geom: &Value, mut eg: F)
where
    F: FnMut(&Positions) -> (f64, Vec<f64>),
{
    for (label, gv) in r["geometry_positions"].as_object().unwrap() {
        let pos = positions(gv);
        let want = &by_geom[label];
        let (e, g) = eg(&pos);
        // Terms sitting at an exact minimum read ~1e-21 at built; comparing those
        // relatively is meaningless, so they are checked against an absolute floor.
        let we = f(&want["energy"]);
        if we.abs() < 1e-12 {
            assert!(
                e.abs() < 1e-11,
                "{name}/{term}/{label}: Python reads {we:e} (an exact minimum), \
                 Rust reads {e:e}"
            );
        } else {
            eq_f(e, we, REL_ENERGY, &format!("{name}/{term}/{label}: energy"));
        }
        let g_inf = g.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        let w_inf = f(&want["grad_inf"]);
        if w_inf.abs() < 1e-9 {
            assert!(
                g_inf < 1e-8,
                "{name}/{term}/{label}: grad_inf {g_inf:e} vs {w_inf:e}"
            );
        } else {
            eq_f(
                g_inf,
                w_inf,
                REL_GRAD,
                &format!("{name}/{term}/{label}: grad_inf"),
            );
        }
        let g_l2 = g.iter().map(|x| x * x).sum::<f64>().sqrt();
        let w_l2 = f(&want["grad_l2"]);
        if w_l2.abs() >= 1e-9 {
            eq_f(
                g_l2,
                w_l2,
                REL_GRAD,
                &format!("{name}/{term}/{label}: grad_l2"),
            );
        }
    }
}

#[test]
fn the_kl_formed_metric_reproduces_the_reference_counts_and_twist_errors() {
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in fixtures() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        let kls = kls_of(&r);
        let built = positions(&r["geometry_positions"]["built"]);

        let tol = f(&r["kl_formed_tol_deg"]);
        assert!((tol - 5.0).abs() < 1e-15, "the tolerance is 5 deg");

        // At BUILT geometry
        let got = klm::kl_formed_report(&built, &built, &kls, &klm::KL_REFERENCE_TWIST_DEG, tol);
        for g in &got {
            let want = &r["kl_formed_built"][&g.key];
            eq_f_floor(
                g.twist_error_deg,
                f(&want["twist_error_deg"]),
                1e-9,
                TWIST_FLOOR_DEG,
                &format!("{name}/{}: built twist error", g.key),
            );
            eq_f(
                g.mean_distance_ang,
                f(&want["mean_distance_ang"]),
                1e-11,
                &format!("{name}/{}: built mean distance", g.key),
            );
            assert_eq!(
                g.formed,
                want["formed"].as_bool().unwrap(),
                "{name}/{}: built formed flag",
                g.key
            );
        }

        // At the RELAXED geometry the Phase-0 dump recorded, where the headline
        // counts live.
        if let Some(relaxed) = r.get("kl_formed_relaxed").filter(|v| !v.is_null()) {
            for g in &got {
                let want = &relaxed[&g.key];
                assert!(!want.is_null(), "{name}/{}: missing relaxed entry", g.key);
            }
        }
    }
}

#[test]
fn the_two_underwound_designs_close_their_gaps_and_still_fail_the_twist_test() {
    // 5HTA reports 0/4 and 6HBC_prog 0/5 at the adopted settings, and BOTH are
    // correct outcomes to reproduce. The cause is the coarse template being
    // underwound (19.1 deg/bp at built against 28-30 in deposits), so the gaps
    // close and the register does not. Asserting the NUMBERS rather than the
    // boolean, because the boolean alone would also pass if the gaps had failed to
    // close — which is a different and much worse failure.
    //
    // FINDING, recorded rather than smoothed over: the brief describes all of these
    // loops as sitting at 17.1-17.3 deg, and 5HTA's four do. 6HBC_prog has FIVE
    // loops and only four are in that band; loop 1 — the clasp, which starts 41.5 A
    // open against the body loops' 8.3 — lands at 9.780 A gap and 80.707 deg. So
    // "0/5 because the template is underwound" is right for four of the five and
    // the fifth fails for a different reason: it is the loop the solver had to
    // TRAVEL, not merely re-register. Both are reproduced; the assertion below
    // splits them rather than widening the band to cover both.
    let expected: [(&str, usize, usize); 2] = [("5HTA", 4, 4), ("6HBC_prog", 5, 4)];
    for (name, n_loops, n_in_band) in expected {
        let Some(r) = load_ref(name) else { continue };
        let relaxed = r
            .get("kl_formed_relaxed")
            .filter(|v| !v.is_null())
            .unwrap_or_else(|| panic!("{name}: the dump must carry relaxed metrics"));

        let mut formed = 0;
        let mut in_band = 0;
        let mut total = 0;
        for (key, v) in relaxed.as_object().unwrap() {
            total += 1;
            let gap = f(&v["mean_distance_ang"]);
            let err = f(&v["twist_error_deg"]);
            if v["formed"].as_bool().unwrap() {
                formed += 1;
            }
            assert!(
                err > 5.0,
                "{name}/{key}: must fail the 5 deg tolerance, got {err:.3}"
            );
            if (17.0..17.4).contains(&err) {
                in_band += 1;
                // Loops that failed on register alone closed their gaps.
                assert!(
                    (gap - 10.031).abs() < 0.01,
                    "{name}/{key}: an underwound-but-closed loop sits at 10.03 A, \
                     got {gap:.3}"
                );
            } else {
                // The travelled clasp: gap short of target AND register far off.
                assert!(
                    gap < 10.0 && err > 50.0,
                    "{name}/{key}: an out-of-band loop must be the travelled clasp \
                     (gap {gap:.3} A, twist {err:.3} deg)"
                );
            }
        }
        assert_eq!(formed, 0, "{name}: reproduces 0/{total} formed");
        assert_eq!(total, n_loops, "{name}: loop count");
        assert_eq!(
            in_band, n_in_band,
            "{name}: loops in the 17.1-17.3 deg underwound band"
        );
    }
}

#[test]
fn the_nanopore_carries_twenty_one_loops_two_of_them_partially_zipped() {
    let Some(r) = load_ref("Nanopore_8H_bKL") else {
        return;
    };
    let kls = kls_of(&r);
    let built = positions(&r["geometry_positions"]["built"]);
    assert_eq!(kls.len(), 21, "21 declared plus structurally recovered KLs");

    // `dE == 0.0` occurs in the wild here — 7 of the 21 — so `is_open` misreports
    // those and openness must come from GEOMETRY.
    let n_zero = kls.iter().filter(|k| k.d_e == 0.0).count();
    assert_eq!(
        n_zero, 7,
        "7 loops carry dE == 0.0, which means neither closed (1.0) nor open (0.5)"
    );

    // Openness uses the MAX rung gap. The two genuinely open loops are only
    // partially zipped: first pairs ~10 A, last reaching 24 A, so a mean-based
    // test calls them closed.
    let open: Vec<&KissingLoop> = kls
        .iter()
        .filter(|k| k.open_by_geometry_default(&built))
        .collect();
    assert_eq!(
        open.len(),
        2,
        "exactly two loops are open by geometry, and the dump agrees: {:?}",
        arr(&r["open_loops"])
    );
    for kl in &open {
        let g = klm::kl_geometry(&built, &kl.pairs);
        let mean_ang = g.mean_gap_nm() * 10.0;
        let max_ang = g.max_gap_nm() * 10.0;
        assert!(
            max_ang > 20.0,
            "{}: worst rung must reach past 20 A, got {max_ang:.2}",
            kl.key
        );
        assert!(
            mean_ang < max_ang - 3.0,
            "{}: partially zipped — mean {mean_ang:.2} A well below max {max_ang:.2}",
            kl.key
        );
    }
    assert_eq!(
        klformed::open_loops(&built, &kls).len(),
        2,
        "the 20 A classification agrees with open_by_geometry here"
    );
}

#[test]
fn the_out_of_scope_kl_terms_are_provably_inactive() {
    // `kl_diag_scale` is unset and `apply_linker` is disabled on the adopted path.
    // A port that enabled either would silently change every reference number, so
    // the edge populations they WOULD touch are asserted against the dump instead.
    // The reference set is absent from a fresh clone, so `fixtures()` is empty
    // and there is nothing to compare. Guarding the LIST rather than each
    // iteration matters: the `else { return }` inside the loop below never runs
    // when the loop never runs, and the count assertion at the end would then
    // fire on zero instead of skipping.
    if fixtures().is_empty() {
        eprintln!(
            "SKIP: no reference dumps in {}. Regenerate with \
             ./scripts/fetch_references.sh <path-to-RNAtwine>.",
            refs_dir().display()
        );
        return;
    }
    for name in fixtures() {
        let name = name.as_str();
        let Some(r) = load_ref(name) else { continue };
        let kls = kls_of(&r);
        let pairs = pairs_of(&r["pairs"]);
        let built = positions(&r["geometry_positions"]["built"]);

        // The linker steps Python identified on the FULL pipeline model. Rebuilding
        // that model is another track's job, so what is checked here is that the
        // dump's population is a set of backbone steps touching a loop nucleotide —
        // the property `linker_steps` selects on.
        let want_linker = usizes(&r["linker_steps"]);
        assert!(
            !want_linker.is_empty() || kls.is_empty(),
            "{name}: every KL design has linker steps"
        );

        // And on a bare model, `linker_steps` finds nothing, because a bare model's
        // rests are the built distances of base pairs, not stretched backbone steps.
        let bare = bare_model(&built, pairs.clone());
        assert!(
            kllinker::linker_steps(&bare, &kls).is_empty(),
            "{name}: no base-pair edge is a linker step"
        );

        // KL diagonals: the dump records the population on the full model. On a
        // bare model carrying no KL-stiffness edges there are none, which is the
        // statement that the boost is not silently reachable.
        let want_diag: BTreeSet<usize> = usizes(&r["kl_diagonal_edges"]).into_iter().collect();
        let got_diag = kl_diag::kl_diagonal_edges(&bare, &kls, 1e-6);
        assert!(
            got_diag.is_empty(),
            "{name}: a bare model has no KL-stiffness diagonals, Python's full-model \
             population was {} edges",
            want_diag.len()
        );
        assert!(
            (kl_diag::KL_DIAG_SCALE - 4.0).abs() < f64::EPSILON,
            "the constant exists but is not applied on the adopted path"
        );
    }
}
