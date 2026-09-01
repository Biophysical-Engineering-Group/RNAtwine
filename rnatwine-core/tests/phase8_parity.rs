//! Phase 8 parity: `kl_formed_rest`, `kl_diag_scale`, `kl_stem_k`, `coax_chain`,
//! and the four `kl_template_source` variants, against the Python references.
//!
//! References in `tests/refs/phase8/*.json`, produced by
//! `RNAtwine/porting/dump_phase8.py`. Regenerate with
//!
//! ```text
//! cd RNAtwine && PYTHONPATH=src:porting OMP_NUM_THREADS=1 \
//!     python porting/dump_phase8.py --all \
//!     --out ../rnatwine-rs/rnatwine-core/tests/refs/phase8
//! ```
//!
//! # What each part is FOR
//!
//! * **`coax_chain`** — the claim under test is not that a term matches, it is
//!   that a term is UNNECESSARY. Python with `coax_chain=False` is compared
//!   against Python with the kwarg absent, and the assertion is identity: same
//!   edge count, same rest and stiffness sums, same energy at three geometries.
//!   Passing means "never implementing it is faithful to what coax_off.toml
//!   asks", which is a documentation claim backed by numbers rather than a port.
//! * **`kl_diag_scale`** — the DELIVERED stiffness, read back off the model.
//!   Python's own note insists on the read-back because the pipeline rescales edge
//!   stiffness by matching on VALUE and `K_KL_PHYSICAL` collides with a match
//!   value. The approved record's `diag_k = 120000.0` is the target.
//! * **`kl_formed_rest`** — rest lengths and the two reports. The pose relaxation
//!   is iterative and the two L-BFGS-B-free row-sum solvers need not take the same
//!   path, so the ITERATION COUNT is not asserted; the converged pose and the
//!   resulting rests are.
//! * **`kl_stem_k`** — that a config's `[constants]` softening actually reaches
//!   the brace construction, rather than being accepted and dropped.
//! * **templates** — that the four variants produce FOUR DIFFERENT models on a
//!   design that uses the template, which is exactly what Python's
//!   unreachable-branch defect made false.
//!
//! # Tolerances
//!
//! Constructed geometry at 1e-12 relative, energies at 1e-10, matching
//! `kl_parity.rs`. Where a reference records an ITERATIVE result (the formed pose)
//! the tolerance is stated at the assertion with its reason.

use std::path::{Path, PathBuf};

use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateChoice};
use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::model::kl_diag;
use rnatwine_core::pipeline::{build_solve_model, AssemblyState};
use rnatwine_core::solve::klformed;
use serde_json::Value;

mod common;

const REL_GEOM: f64 = 1e-12;
const REL_ENERGY: f64 = 1e-10;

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

/// The repository root, for the shipped `configs/`.
fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("workspace parent")
        .to_path_buf()
}

fn refs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
        .join("phase8")
}

fn load_ref(part: &str) -> Option<Value> {
    let txt = std::fs::read_to_string(refs_dir().join(format!("{part}.json"))).ok()?;
    serde_json::from_str(&txt).ok()
}

/// The triple for a fixture, from `RNATWINE_DESIGNS`.
///
/// `None` only when no registry is configured; a configured registry that is
/// missing a fixture the reference set names panics inside `require_design`.
fn design_files(name: &str) -> Option<(PathBuf, PathBuf, PathBuf)> {
    common::require_design(name).map(|d| (d.dat, d.forces, d.txt))
}

/// The reference assignment the goldens were generated under.
///
/// `dump_reference.design_entry` gave designs with no closed loop of their own
/// an undeformed sibling, and a golden is only comparable to a Rust run that
/// saw the SAME template. That pairing is a property of the design set, so it
/// now travels with the design set — the registry's `[references]` table — and
/// is not transcribed here. A registry that declares none reproduces the
/// no-reference arm, and `build_case` reports which template it used.
fn reference_for(name: &str) -> Option<(PathBuf, PathBuf)> {
    common::require_design(name).and_then(|d| d.reference)
}

/// `coax_off.toml`'s flags, read from the shipped file.
///
/// Read rather than transcribed, exactly as the dumper does, so the two cannot
/// drift. The dumper strips the coax-chain family before calling
/// `build_solve_model`; here the reader has already refused `true` and mapped
/// `false` onto a field the assembly ignores, so nothing needs stripping.
fn coax_off_flags() -> Flags {
    let p = repo_root().join("configs").join("coax_off.toml");
    rnatwine_core::config::Config::load(&p)
        .expect("configs/coax_off.toml must load")
        .flags
}

fn eq_rel(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1.0)
}

fn f(v: &Value) -> f64 {
    v.as_f64().expect("a number")
}

/// Build a case and a solve model at `flags`, with the golden's reference and
/// template choice. Returns the case AND the assembly state, since several
/// assertions read the state's `_n_*` records.
fn built_with_state(
    name: &str,
    flags: &Flags,
) -> Option<(rnatwine_core::model::build::RelaxationCase, AssemblyState)> {
    let (dat, forces, txt) = design_files(name)?;
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = reference_for(name) {
        opts = opts.with_reference(rd, rt);
    }
    opts.kl_template_source = flags.kl_template_source;
    opts.min_kl_bp = Some(flags.min_bp);
    let mut case = build_case(&dat, &forces, &txt, &opts).ok()?;
    let mut state = AssemblyState::default();
    build_solve_model(&mut case, flags, &mut state).ok()?;
    Some((case, state))
}

fn built(name: &str, flags: &Flags) -> Option<rnatwine_core::model::build::RelaxationCase> {
    built_with_state(name, flags).map(|(c, _)| c)
}

// ── coax_chain: the term is unnecessary, and that is measured ───────────────

#[test]
fn coax_chain_false_is_identical_to_the_flag_being_absent() {
    let Some(r) = load_ref("coax_chain") else {
        eprintln!("SKIP: no coax_chain reference");
        return;
    };
    let designs = r["designs"].as_object().expect("designs");
    assert!(
        !designs.is_empty(),
        "the reference must cover at least one design"
    );

    for (name, d) in designs {
        // PYTHON'S OWN TWO ARMS, compared against each other. This is the whole
        // claim: if these differ, `coax_chain=False` does something and the port
        // is unfaithful for not having the term.
        let a = &d["flag_present_false"];
        let b = &d["flag_absent"];
        assert_eq!(
            a, b,
            "{name}: coax_chain=False differs from the flag being absent"
        );
        assert_eq!(
            d["counters_present_false"], d["counters_absent"],
            "{name}: a term count differs between the two arms"
        );
        for (geom, e) in d["energies"].as_object().expect("energies") {
            let (p, q) = (f(&e["present_false"][0]), f(&e["absent"][0]));
            assert!(
                (p - q).abs() == 0.0,
                "{name} at {geom}: energy differs, {p} vs {q} — the term is NOT a no-op"
            );
        }
    }
}

#[test]
fn a_config_may_set_coax_chain_false_but_not_true() {
    use rnatwine_core::config::Config;
    // The asymmetry is earned by the measurement above: `false` builds exactly
    // the model the config describes, `true` asks for a term that is not here.
    assert!(Config::from_toml("[flags]\ncoax_chain = false\n").is_ok());
    let e = Config::from_toml("[flags]\ncoax_chain = true\n")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("coax_chain") && e.contains("OUT OF SCOPE"),
        "{e}"
    );
}

// ── kl_diag_scale ───────────────────────────────────────────────────────────

#[test]
fn the_kl_diagonal_boost_delivers_the_stiffness_the_record_shows() {
    let Some(r) = load_ref("kl_diag") else {
        eprintln!("SKIP: no kl_diag reference");
        return;
    };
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
        let d = &r["designs"][name];
        if d.is_null() {
            continue;
        }
        // The golden is taken at coax_off's flags WITH kl_formed_rest, and the
        // boost applied after — which is where the port applies it too.
        let mut flags = coax_off_flags();
        flags.kl_diag_scale = None; // apply by hand, to read before and after
        let Some(mut case) = built(name, &flags) else {
            panic!("{name}: build failed");
        };

        let want_n = d["n_diag_edges"].as_u64().expect("n") as usize;
        let idx = kl_diag::kl_diagonal_edges(&case.model, &case.kissing_loops, 1e-6);
        assert_eq!(idx.len(), want_n, "{name}: KL-diagonal edge count");

        // The EDGE LIST, not just its length: a term pricing the right physics on
        // the wrong edges can still land on a plausible total.
        let want_edges: Vec<(usize, usize)> = d["diag_edges"]
            .as_array()
            .expect("diag_edges")
            .iter()
            .map(|p| {
                (
                    p[0].as_u64().unwrap() as usize,
                    p[1].as_u64().unwrap() as usize,
                )
            })
            .collect();
        let got: Vec<(usize, usize)> = idx.iter().map(|&i| case.model.stretch.edges[i]).collect();
        assert_eq!(got, want_edges, "{name}: the boosted edge set differs");

        if want_n == 0 {
            // No diagonals: the boost must be a no-op rather than an error, and
            // three of the six fixtures are in this state.
            let before = case.model.energy_gradient(&case.pos_built).0;
            kl_diag::boost_kl_diagonals(&mut case.model, &case.kissing_loops, 4.0);
            let after = case.model.energy_gradient(&case.pos_built).0;
            assert!(
                (before - after).abs() == 0.0,
                "{name}: a boost over zero diagonals changed the energy"
            );
            checked += 1;
            continue;
        }

        let rep = kl_diag::boost_kl_diagonals(&mut case.model, &case.kissing_loops, 4.0);
        // THE DELIVERED STIFFNESS, read back off the model — never
        // `K_KL_PHYSICAL * 4` asserted. 6HBC_prog's is the record's diag_k.
        let want_k = f(&d["k_delivered"]);
        let got_k = case.model.stretch.k_edge[idx[0]];
        assert!(
            eq_rel(got_k, want_k, REL_GEOM),
            "{name}: delivered stiffness {got_k} against Python's {want_k}"
        );
        assert!(
            eq_rel(rep.k_after.expect("k_after"), want_k, REL_GEOM),
            "{name}: the report's k_after disagrees with the model"
        );
        assert!(
            eq_rel(
                rep.k_before.expect("k_before"),
                f(&d["k_before_all"]),
                REL_GEOM
            ),
            "{name}: k_before"
        );

        let want_e = f(&d["energy_after"]["built"][0]);
        let got_e = case.model.energy_gradient(&case.pos_built).0;
        assert!(
            eq_rel(got_e, want_e, REL_ENERGY),
            "{name}: built energy after the boost {got_e} against {want_e}"
        );
        checked += 1;
    }
    assert!(checked >= 5, "only {checked} fixtures checked");
}

#[test]
fn the_boost_target_is_the_approved_records_diag_k() {
    let Some(r) = load_ref("kl_diag") else { return };
    // 30000 x 4 = 120000, and the approved run record for 6HBC_prog carries
    // exactly that. Asserted as a NUMBER against the record rather than as an
    // arithmetic identity, because the point is that what arrives at the edge is
    // what was asked for.
    let k = f(&r["designs"]["6HBC_prog"]["k_delivered"]);
    assert!(
        (k - 120_000.0).abs() < 1e-9,
        "the record says diag_k = 120000.0, golden says {k}"
    );
}

// ── kl_formed_rest ──────────────────────────────────────────────────────────

#[test]
fn the_formed_rest_retarget_matches_python_on_every_fixture() {
    let Some(r) = load_ref("formed_rest") else {
        eprintln!("SKIP: no formed_rest reference");
        return;
    };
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
        let d = &r["designs"][name];
        if d.is_null() {
            continue;
        }
        let mut flags = coax_off_flags();
        flags.kl_formed_rest = false; // apply by hand, to measure before and after
        flags.kl_diag_scale = None;
        let Some(mut case) = built(name, &flags) else {
            panic!("{name}: build failed")
        };

        let want_e_before = f(&d["energy_before"]["built"][0]);
        let got_e_before = case.model.energy_gradient(&case.pos_built).0;
        assert!(
            eq_rel(got_e_before, want_e_before, REL_ENERGY),
            "{name}: energy BEFORE the retarget {got_e_before} against {want_e_before} — \
             the two sides are not starting from the same model"
        );

        let closed = klformed::closed_loops(&case.pos_built, &case.kissing_loops);
        let open = klformed::open_loops(&case.pos_built, &case.kissing_loops);
        assert_eq!(
            closed.len(),
            d["n_closed_loops"].as_u64().unwrap() as usize,
            "{name}: closed-loop count"
        );
        assert_eq!(
            open.len(),
            d["n_open_loops"].as_u64().unwrap() as usize,
            "{name}: open-loop count"
        );

        let pos_built = case.pos_built.clone();
        let (_pose, weld) = klformed::apply_formed_rest(
            &mut case.model,
            &pos_built,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
        );

        // The WELD COUNT, and the median rest before and after. The pose
        // relaxation is iterative, so its iteration count is deliberately not
        // asserted (two row-sum solvers need not take the same path); the
        // CONVERGED result is what parity means here.
        assert_eq!(
            weld.n_weld,
            d["report"]["n_weld"].as_u64().unwrap() as usize,
            "{name}: weld count"
        );
        assert!(
            eq_rel(weld.med_before_ang, f(&d["report"]["med_before_ang"]), 1e-9),
            "{name}: median weld rest BEFORE, {} against {}",
            weld.med_before_ang,
            f(&d["report"]["med_before_ang"])
        );
        // 1e-6 relative on the AFTER median: it is downstream of the iterative
        // pose, whose stopping point differs in the last digits between the two
        // implementations. Five orders tighter than any physical difference.
        assert!(
            eq_rel(weld.med_after_ang, f(&d["report"]["med_after_ang"]), 1e-6),
            "{name}: median weld rest AFTER, {} against {}",
            weld.med_after_ang,
            f(&d["report"]["med_after_ang"])
        );

        // IDEMPOTENCE, which is why the assembly needs no state guard for this
        // term. Python has no guard either.
        let rest_once = case.model.stretch.rest_len.clone();
        klformed::apply_formed_rest(
            &mut case.model,
            &pos_built,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
        );
        let max_delta = rest_once
            .iter()
            .zip(&case.model.stretch.rest_len)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        assert!(
            max_delta < 1e-12,
            "{name}: applying the retarget twice moved a rest by {max_delta:e}"
        );
        assert!(
            d["idempotent"].as_bool().unwrap_or(false),
            "{name}: Python's own arm reports non-idempotent, so this test is wrong"
        );
        checked += 1;
    }
    assert!(checked >= 5, "only {checked} fixtures checked");
}

#[test]
fn the_formed_rest_flag_reaches_the_assembly() {
    // The defect this guards is the one Python's own comments record twice: a
    // block nested inside another flag's conditional, so the flag is accepted and
    // the term never built. The tell there was byte-identical energy with the flag
    // on and off, so that is exactly what is asserted against.
    let mut off = coax_off_flags();
    off.kl_formed_rest = false;
    off.kl_diag_scale = None;
    let mut on = off.clone();
    on.kl_formed_rest = true;

    // Any design with more than one kissing loop exercises this; the flag
    // retargets KL rest lengths, so a design with none would show no change for
    // the right reason and read as a failure for the wrong one.
    let Some(name) = common::all_names().into_iter().find(|n| {
        common::optional_design(n).is_some_and(|d| {
            rnatwine_core::io::pyfurnace_pk::read_pseudoknots(&d.txt)
                .is_ok_and(|pk| pk.kissing_loops.len() >= 2)
        })
    }) else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the kl_formed_rest reachability check")
        );
        return;
    };
    let name = name.as_str();
    let mut a = built(name, &off).expect("off");
    let mut b = built(name, &on).expect("on");
    let (pa, pb) = (a.pos_built.clone(), b.pos_built.clone());
    let ea = a.model.energy_gradient(&pa).0;
    let eb = b.model.energy_gradient(&pb).0;
    assert!(
        (ea - eb).abs() > 1.0,
        "kl_formed_rest changed nothing: {ea} vs {eb} — the flag is not reaching the assembly"
    );
    // And the state record is populated, so a caller can report the pose.
    let (_, st) = built_with_state("6HBC_prog", &on).expect("on");
    assert!(
        st.kl_formed_rest.is_some(),
        "the assembly state must record the pose report"
    );
}

// ── kl_stem_k ───────────────────────────────────────────────────────────────

#[test]
fn the_stem_brace_stiffness_flag_reaches_the_construction() {
    let Some(r) = load_ref("stem_k") else {
        eprintln!("SKIP: no stem_k reference");
        return;
    };
    let mut checked = 0;
    for (name, d) in r["designs"].as_object().expect("designs") {
        let lib = f(&d["KL_STEM_K_library"]);
        assert!(
            (lib - klm::KL_STEM_K).abs() < 1e-9,
            "{name}: the library constant moved — golden {lib}, compiled {}",
            klm::KL_STEM_K
        );
        // Both arms, both explicit. Python's `[constants]` rebind is
        // process-global, so a golden that let one arm read the module attribute
        // would record both at the config's value — which is what the first
        // version of the dumper did.
        for (arm, want_k) in [("library_default", lib), ("coax_off_3e3", 3.0e3)] {
            let a = &d["arms"][arm];
            let mut flags = coax_off_flags();
            flags.kl_stem_k = Some(want_k);
            flags.kl_formed_rest = false;
            flags.kl_diag_scale = None;
            let Some(case) = built(name, &flags) else {
                continue;
            };
            let n_at: usize = case
                .model
                .stretch
                .k_edge
                .iter()
                .filter(|&&k| (k - want_k).abs() < 1e-9)
                .count();
            let want_n = a["n_edges_at_requested_k"].as_u64().unwrap() as usize;
            assert_eq!(
                n_at, want_n,
                "{name}/{arm}: {n_at} edges sit at {want_k}, Python has {want_n}"
            );
            checked += 1;
        }
        // AND THE TWO ARMS MUST DIFFER. A flag that is accepted and dropped would
        // give the same sum for both, which is the failure mode being excluded.
        let s1 = f(&d["arms"]["library_default"]["sum_k"]);
        let s2 = f(&d["arms"]["coax_off_3e3"]["sum_k"]);
        assert!(
            (s1 - s2).abs() > 1.0,
            "{name}: kl_stem_k made no difference to the stiffness sum ({s1} vs {s2})"
        );
    }
    assert!(checked >= 4, "only {checked} arms checked");
}

// ── the four template sources ───────────────────────────────────────────────

#[test]
fn all_four_template_sources_build_and_they_differ() {
    let Some(r) = load_ref("templates") else {
        eprintln!("SKIP: no templates reference");
        return;
    };
    // 6HBC_prog is the design the brief is about, and the one where every KL is
    // open so the template is genuinely load-bearing.
    for name in ["6HBC_prog", "5HTA"] {
        let d = &r["designs"][name];
        if d.is_null() {
            continue;
        }
        let mut energies: Vec<(TemplateChoice, f64)> = Vec::new();
        for c in TemplateChoice::ALL {
            let v = &d["variants"][c.as_str()];
            assert!(!v.is_null(), "{name}: no golden for {}", c.as_str());
            let mut flags = coax_off_flags();
            flags.kl_template_source = c;
            flags.kl_diag_scale = None;
            let Some(mut case) = built(name, &flags) else {
                panic!("{name}/{}: build failed", c.as_str());
            };
            // The template ENTRY COUNT: 16 for a cross-half-only family, 46 once
            // the intra-half entries are appended.
            assert_eq!(
                case.template.len(),
                v["template_n_entries"].as_u64().unwrap() as usize,
                "{name}/{}: template entry count",
                c.as_str()
            );
            let want_e = f(&v["energies"]["built"][0]);
            let pos = case.pos_built.clone();
            let got_e = case.model.energy_gradient(&pos).0;
            assert!(
                eq_rel(got_e, want_e, REL_ENERGY),
                "{name}/{}: built energy {got_e} against Python's {want_e}",
                c.as_str()
            );
            energies.push((c, got_e));
        }
        // THE UNREACHABLE-BRANCH ASSERTION. Python's own defect made three of
        // these arms attach to the handedness block instead of the chain, so every
        // setting produced a byte-identical model — the tell was identical built
        // energy for every source. On a design whose loops are all open, four
        // sources must give four different energies.
        for i in 0..energies.len() {
            for j in (i + 1)..energies.len() {
                let (a, ea) = energies[i];
                let (b, eb) = energies[j];
                assert!(
                    (ea - eb).abs() > 1e-6,
                    "{name}: {} and {} give the same built energy ({ea}) — a template \
                     branch is unreachable",
                    a.as_str(),
                    b.as_str()
                );
            }
        }
    }
}

#[test]
fn the_intra_template_matches_pythons_entries_and_order() {
    // Float summation is not associative, so the APPEND ORDER is part of parity:
    // Python iterates strand i then j, then ascending step d, then position.
    let want_n = 6 + 2 * 5; // 6 rungs + 5 diagA + 5 diagB
    let dep = klm::kl_template_deposited(6);
    assert_eq!(dep.len(), want_n);
    let intra = klm::kl_template_intra(6, None);
    // Two halves x (5+4+3+2+1) = 30 intra entries on top.
    assert_eq!(intra.len(), want_n + 30, "intra entry count");
    // The base is preserved verbatim at the head, so a coarse base keeps its
    // cross-half rests untouched — which is what separates `coarse+intra` from
    // `deposited+intra`.
    assert_eq!(&intra[..want_n], &dep[..]);
    // Every appended entry joins two sites on the SAME strand, which is what
    // "intra-half" means and what makes `split_template` still classify the six
    // rungs — and only those — as rungs.
    for e in &intra[want_n..] {
        assert_eq!(e.a.0, e.b.0, "an intra entry must stay on one half");
        assert!(e.a.1 < e.b.1, "an intra entry must run forwards");
    }
    let (rungs, _diags) = klm::split_template(&intra);
    assert_eq!(
        rungs.len(),
        6,
        "the phase gate reads rungs; intra entries must not be rungs"
    );
}

// ── no reference at all: the user's request ─────────────────────────────────

/// Everything Python can build with no reference, Rust builds identically — and
/// where Rust builds MORE, it is via the Phase 9 baked motif and nothing else.
///
/// Renamed from `..._under_a_deposited_template`: the deposited family is no longer
/// the only route that needs no reference, so a name naming it would understate what
/// is asserted. See the comment at the branch for the one-way contract.
#[test]
fn everything_python_builds_with_no_reference_rust_builds_and_extras_are_the_baked_motif() {
    let Some(r) = load_ref("no_reference") else {
        eprintln!("SKIP: no no_reference reference");
        return;
    };
    let mut checked = 0;
    for (name, d) in r["designs"].as_object().expect("designs") {
        let Some((dat, forces, txt)) = design_files(name) else {
            continue;
        };
        for c in TemplateChoice::ALL {
            let g = &d["sources"][c.as_str()];
            if g.is_null() {
                continue;
            }
            // NO REFERENCE AT ALL, which is the whole point.
            let opts = CaseOptions {
                kl_template_source: c,
                ..CaseOptions::new()
            };
            let got = build_case(&dat, &forces, &txt, &opts);
            let py_built = g["built"].as_bool().unwrap_or(false);

            // PHASE 9 CHANGED THIS ASSERTION, DELIBERATELY.
            //
            // It used to be a two-way equality: Rust must build exactly when Python
            // builds. That is no longer the contract. `build_case`'s terminal
            // fallback is the baked 3HT motif, so a coarse-family build with no
            // reference SUCCEEDS here where Python raises "no formed KL available
            // for a template". The user asked for precisely that.
            //
            // So the surviving assertion is ONE-WAY: everything Python can build,
            // Rust must build, with the same template. Rust building MORE is the
            // recorded divergence and is checked to be exactly the case the baked
            // motif was added for — a coarse-family source resolving to the
            // fallback — rather than a silently wider tolerance.
            if py_built {
                assert!(
                    got.is_ok(),
                    "{name}/{}: Python built but Rust failed — {:?}",
                    c.as_str(),
                    got.as_ref().err().map(std::string::ToString::to_string)
                );
            } else if let Ok(extra) = &got {
                let src = extra
                    .template_source
                    .as_ref()
                    .expect("a source is recorded");
                assert!(
                    src.is_baked_default(),
                    "{name}/{}: Rust built where Python refused, but NOT via the baked \
                     motif ({src:?}) — that is an unexplained divergence, not the \
                     Phase 9 fallback",
                    c.as_str()
                );
                assert!(
                    matches!(c, TemplateChoice::Coarse | TemplateChoice::CoarseIntra),
                    "{name}/{}: only the coarse family reaches the baked fallback",
                    c.as_str()
                );
                continue;
            }
            if !py_built {
                continue;
            }
            let case = got.expect("built");
            assert_eq!(
                case.template.len(),
                g["template_n_entries"].as_u64().unwrap() as usize,
                "{name}/{}: template entries with no reference",
                c.as_str()
            );
            // The two deposited families are exactly the ones that get here, and
            // `is_self_contained` must agree with what actually built.
            assert!(
                c.is_self_contained(),
                "{name}: {} built with no reference but is not marked self-contained",
                c.as_str()
            );
            checked += 1;
        }
    }
    assert!(checked >= 6, "only {checked} no-reference builds checked");
}

#[test]
fn every_design_that_needs_a_reference_folds_without_one() {
    // The user's request stated as a test: a design that cannot source its own
    // kissing-loop template must still build AND assemble a solve model with no
    // sibling design anywhere in play.
    //
    // The designs are those the registry declares a reference FOR — that is
    // exactly the set that would otherwise need one — rather than a list of
    // names, which this repository does not carry.
    let Some(reg) = common::designs() else {
        eprintln!(
            "{}",
            rnatwine_core::registry::skip_notice("the no-reference fold")
        );
        return;
    };
    let needy: Vec<String> = reg
        .declared_references()
        .into_iter()
        .filter(|(d, r)| d != r)
        .map(|(d, _)| d.to_string())
        .collect();
    if needy.is_empty() {
        eprintln!(
            "SKIP: the configured registry declares no design-to-sibling \
             reference, so no design here needs folding without one."
        );
        return;
    }
    let mut flags = Flags::adopted();
    flags.kl_template_source = TemplateChoice::Deposited;
    for name in &needy {
        let name = name.as_str();
        let Some((dat, forces, txt)) = design_files(name) else {
            panic!("{name}: declared in the registry but its files are missing");
        };
        let opts = CaseOptions {
            kl_template_source: TemplateChoice::Deposited,
            min_kl_bp: Some(flags.min_bp),
            ..CaseOptions::new()
        };
        let mut case = build_case(&dat, &forces, &txt, &opts)
            .unwrap_or_else(|e| panic!("{name} with no reference: {e}"));
        assert!(
            case.reference_kl.is_none(),
            "{name}: no reference was supplied, so none may be recorded"
        );
        let mut state = AssemblyState::default();
        build_solve_model(&mut case, &flags, &mut state)
            .unwrap_or_else(|e| panic!("{name}: build_solve_model with no reference: {e}"));
        let pos = case.pos_built.clone();
        let e = case.model.energy_gradient(&pos).0;
        assert!(e.is_finite() && e > 0.0, "{name}: built energy {e}");
    }
}

// ── the approved recipe ─────────────────────────────────────────────────────

#[test]
fn the_coax_off_config_loads_and_carries_the_recipes_flags() {
    let f = coax_off_flags();
    // Every flag the recipe needs, checked against the shipped file rather than
    // against a transcription.
    assert!(f.kl_formed_rest, "coax_off must set kl_formed_rest");
    assert_eq!(
        f.kl_stem_k,
        Some(3.0e3),
        "the [constants] override must route onto the flag"
    );
    assert!(!f.coax_chain, "coax_off sets coax_chain false");
    assert_eq!(
        f.kl_template_source,
        TemplateChoice::Coarse,
        "the approved fold used coarse"
    );
    assert!((f.k_stack_scale - 1.0).abs() < 1e-12);
    assert_eq!(f.k_diagonal_bend, Some(3676.0));
    assert!(f.twist_term && (f.twist_scale - 16.0).abs() < 1e-12);
    assert!(f.kl_half_rigid && f.kl_stem_braces && f.capsules);
    // The boost is NOT in the config — it was a script constant upstream, and it
    // is supplied as a parameter. Recorded here so the recipe is not mistaken for
    // "just load the config".
    assert_eq!(
        f.kl_diag_scale, None,
        "coax_off.toml does not carry the x4 boost; the recipe supplies it"
    );
}

#[test]
fn the_recipe_reproduces_the_approved_energy() {
    let Some(r) = load_ref("recipe") else {
        eprintln!("SKIP: no recipe reference");
        return;
    };
    let d = &r["designs"]["6HBC_prog"];
    if d.is_null() {
        return;
    }
    // BUILT energy, not solved: this test must stay fast, and the solved figure is
    // measured through the CLI and recorded in PORT_LOG. What is asserted here is
    // that the ASSEMBLY the solve starts from is the same one Python assembles —
    // which is the part a unit test can pin.
    let mut flags = coax_off_flags();
    flags.kl_diag_scale = Some(4.0);
    let (mut case, st) = built_with_state("6HBC_prog", &flags).expect("build");
    let want = f(&d["energy_built"]);
    let pos = case.pos_built.clone();
    let got = case.model.energy_gradient(&pos).0;
    assert!(
        eq_rel(got, want, REL_ENERGY),
        "the recipe's BUILT energy {got} against Python's {want}"
    );
    // And the delivered boost, from the state record rather than recomputed.
    let rep = st.kl_diag.expect("the boost must be recorded");
    assert!(
        (rep.k_after.expect("k_after") - 120_000.0).abs() < 1e-9,
        "delivered diag_k {:?} against the record's 120000.0",
        rep.k_after
    );
    assert_eq!(rep.n_edges, d["diag_n_edges"].as_u64().unwrap() as usize);
}
