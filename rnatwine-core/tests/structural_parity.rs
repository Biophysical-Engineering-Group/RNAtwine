//! Structural-term parity against the Python reference dumps.
//!
//! References in `tests/refs/structural/*.json`, produced by
//! `RNAtwine/porting/dump_structural.py`. Regenerate with
//!
//! ```text
//! cd RNAtwine && OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_structural.py --all
//! ```
//!
//! # Why these dumps and not `porting/reference/*.npz`
//!
//! The main reference records each term's ENERGY. That is a weak test: a term can
//! price the right total from the wrong records, and a wrong gradient shows up in
//! the full-model residual mixed with every other term's. These dumps add each
//! term's own gradient as a full array plus the constructed geometry it derives
//! (junction classification, capsule chains, crossover centroid groups, twist
//! steps), so a construction divergence is caught before it becomes an energy
//! divergence.
//!
//! # What is compared, and to what tolerance
//!
//! Construction (index sets, step lists, capsule pairs) is compared **exactly** —
//! these are integers and there is no reason for them to differ. Energies and
//! gradients are compared to a relative tolerance, per term, documented at each
//! assertion. Where Python is deliberately approximate — `CurlTerm`'s and
//! `PropellerTerm`'s frozen finite-difference gradients — the test asserts the
//! port reproduces the APPROXIMATION, including its residual magnitude; see
//! `curls_gradient_residual_reproduces_pythons_frozen_axis_approximation`.
//!
//! Unlike `parser_parity.rs` these tests need no external input files: the dumps
//! carry positions, segments and pairs inline, so terms are constructed from the
//! dump itself. That also means they test the terms in isolation from
//! `build_case`, which the Pipeline track has yet to port.

use std::path::{Path, PathBuf};

use rnatwine_core::geom::Positions;
use rnatwine_core::model::stacking::{coaxial_struts, K_COAXIAL};
use rnatwine_core::solve::capsule::{
    capsule_groups, CapsuleContact, BP_PER_CAPSULE, FLOOR_MARGIN_NM, HELIX_RADIUS_NM, K_CYL,
    SINGLE_STRAND_RADIUS_NM,
};
use rnatwine_core::solve::crossover::{
    kl_coaxial_term, CrossoverAngle, KlSpec, MAX_BUILT_BEND_DEG, MIN_STACK_BP as CX_MIN_STACK_BP,
    N_REF_BP, PN_NM_PER_KCAL,
};
use rnatwine_core::solve::curl::CurlTerm;
use rnatwine_core::solve::junction::{
    coaxial_stack_edges, find_junctions, stack_axis, JunctionKind, COAXIAL_K_SEP, COAXIAL_K_THETA,
};
use rnatwine_core::solve::propeller::{PropellerTerm, MIN_STACK_BP as PROP_MIN_STACK_BP};
use rnatwine_core::solve::twist::{twist_steps, TwistTerm, MIN_STACK_BP};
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

fn refs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/refs/structural")
}

/// One fixture's dump, with the accessors every test needs.
struct Ref {
    name: String,
    v: Value,
}

impl Ref {
    fn load(name: &str) -> Option<Self> {
        let p = refs_dir().join(format!("{name}.json"));
        let text = std::fs::read_to_string(p).ok()?;
        Some(Self {
            name: name.to_string(),
            v: serde_json::from_str(&text).expect("reference dump is valid JSON"),
        })
    }

    fn n_nt(&self) -> usize {
        self.v["n_nt"].as_u64().expect("n_nt") as usize
    }

    /// `segments`, as the solver's per-stack base-pair lists.
    fn segments(&self) -> Vec<Vec<(usize, usize)>> {
        self.v["segments"]
            .as_array()
            .expect("segments")
            .iter()
            .map(|s| {
                s.as_array()
                    .expect("segment")
                    .iter()
                    .map(|p| {
                        let a = p.as_array().expect("pair");
                        (
                            a[0].as_u64().expect("i") as usize,
                            a[1].as_u64().expect("j") as usize,
                        )
                    })
                    .collect()
            })
            .collect()
    }

    /// Positions at one geometry, by label.
    fn geometry(&self, label: &str) -> Positions {
        let g = self.geometry_value(label);
        let flat: Vec<f64> = g["pos"]
            .as_array()
            .expect("pos")
            .iter()
            .map(|x| x.as_f64().expect("float"))
            .collect();
        Positions::from_flat(flat).expect("pos is a multiple of 3")
    }

    fn geometry_value(&self, label: &str) -> &Value {
        self.v["geometries"]
            .as_array()
            .expect("geometries")
            .iter()
            .find(|g| g["label"].as_str() == Some(label))
            .unwrap_or_else(|| panic!("{}: no geometry {label}", self.name))
    }

    /// One term's dumped energy and gradient at a geometry, or `None` when the
    /// term is absent from this fixture.
    fn term_at(&self, label: &str, slot: &str) -> Option<(f64, Vec<f64>)> {
        let per = &self.geometry_value(label)["per_term"];
        let t = per.get(slot)?;
        let e = t["energy"].as_f64().expect("energy");
        let g = t["grad"]
            .as_array()
            .expect("grad")
            .iter()
            .map(|x| x.as_f64().expect("float"))
            .collect();
        Some((e, g))
    }

    /// A term's construction record, or `None` when absent.
    /// The `curl_residual` block for one geometry, when the dump recorded one.
    fn curl_residual(&self, label: &str) -> Option<&Value> {
        self.v["geometries"]
            .as_array()?
            .iter()
            .find(|g| g["label"].as_str() == Some(label))?
            .get("curl_residual")
    }

    fn construction(&self, slot: &str) -> Option<&Value> {
        self.v["terms"].get(slot)
    }
}

/// Geometry labels in the order the dump records them.
const LABELS: [&str; 3] = ["built", "perturbed_0.020nm", "perturbed_0.100nm"];

/// Every fixture that has a dump.
///
/// **Empty when the reference directory does not exist**, which is the state of
/// a fresh clone: the dumps are ~35 MB of generated floats and are not in the
/// repository (see README.md, "Parity references"). Every test here iterates
/// what this returns, so an empty vector makes them all no-ops and the suite
/// runs green without the data. Regenerate with
/// `./scripts/fetch_references.sh <path-to-RNAtwine>`.
///
/// But it still **panics when the directory exists and is empty or partial** — a
/// silently empty parity suite reporting green is worse than a failure, and that
/// is what this assertion was written for. Only the "not regenerated at all"
/// case is now a skip rather than an error.
fn all_refs() -> Vec<Ref> {
    if !refs_dir().exists() {
        eprintln!(
            "SKIP: {} does not exist; regenerate with\n  \
             ./scripts/fetch_references.sh <path-to-RNAtwine>",
            refs_dir().display()
        );
        return Vec::new();
    }
    let v: Vec<Ref> = fixtures().iter().filter_map(|n| Ref::load(n)).collect();
    assert_eq!(
        v.len(),
        fixtures().len(),
        "{} exists but does not hold all {} fixtures — a partial reference set \
         must not report green. Regenerate with \
         ./scripts/fetch_references.sh <path-to-RNAtwine>",
        refs_dir().display(),
        fixtures().len()
    );
    v
}

/// Whether the reference dumps are present at all.
///
/// The tests below fall into two shapes that `all_refs()` returning an empty
/// vector does not by itself make safe: those with a post-loop assertion on how
/// many comparisons ran (`assert!(checked >= 6)`), and those that `.find()` one
/// named fixture. Both are correct assertions WITH the data and vacuous without
/// it, so each guards on this and returns early.
fn refs_present() -> bool {
    refs_dir().exists()
}

/// One named fixture's dump, or `None` when the dumps are absent.
fn ref_named(name: &str) -> Option<Ref> {
    if !refs_present() {
        return None;
    }
    all_refs().into_iter().find(|r| r.name == name)
}

/// Relative difference between two energies, with an absolute floor so that a
/// reference energy of exactly 0 (which several terms have at the built geometry
/// by construction) does not divide by zero.
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(1e-12)
}

/// Whether two angles (radians) agree as closely as `acos` conditioning permits.
///
/// **Why angles cannot be compared on a relative tolerance.** Junction angles are
/// `acos(dot(axis_a, axis_b))`, and `d(acos)/dx = -1/sin(theta)`. Near collinear
/// axes — which is precisely what a coaxial junction is — `sin(theta)` is tiny, so
/// a difference in the dot product at the last bit becomes a large *relative*
/// difference in the angle while remaining the closest possible agreement.
/// Measured on `origami_base` junction (0, 1): `dot = 0.999999999166`, so
/// `sin(theta) = 4.08e-5` and a one-ulp difference in `dot` is `2.7e-12` of angle —
/// which is what Rust and Python actually differ by there, to six digits.
///
/// **Where the error enters, which sets `n_ulp`.** Not the final `dot`: it enters
/// through the axis components themselves. `stack_axis` averages a rotation axis
/// over every base-pair step of a stack (up to 33 on the nanopore), and this port
/// reaches that axis by a different route from numpy — the skew part of the
/// frame-to-frame rotation rather than `np.linalg.eig`. Measured across all six
/// fixtures and every stack, the worst axis component difference is **4.2e-15**,
/// about 19 ulps of a unit vector; propagated through the dot product and `acos`,
/// the worst junction angle difference is equivalent to **19.9 ulps** of `dot`
/// (nanopore junction (84, 85), an 11-bp against a 5-bp stack).
///
/// So `n_ulp = 32` is the measured bound plus ~60% headroom, not a value tuned
/// until the suite passed. In absolute terms, with `n_ulp = 32`, the bound is
/// `32 * EPSILON / sin(theta)`: 5.6e-11 of angle at origami_base's coaxial junction
/// (`sin = 4.084e-5`) and 7.1e-15 at a right angle — orders below the 0.7-4.1 deg real
/// deviations these angles are used to measure, so a genuine method divergence
/// cannot hide underneath it.
fn angle_close(got: f64, want: f64, n_ulp: f64) -> bool {
    let s = want.sin().abs();
    // At theta = 0 or pi exactly, acos is not differentiable; fall back to the
    // sqrt bound, since `1 - dot ~ theta^2/2` there.
    let tol = if s > 1e-8 {
        n_ulp * f64::EPSILON / s
    } else {
        (n_ulp * f64::EPSILON).sqrt()
    };
    (got - want).abs() <= tol.max(1e-15)
}

/// Worst absolute and relative difference between two gradient arrays.
/// Whether two gradients agree, on a MIXED absolute/relative criterion.
///
/// A pure relative test is wrong for the finite-difference terms. At the built
/// geometry `CurlTerm` and `PropellerTerm` rest exactly, so their whole gradient is
/// the central difference's own noise floor — ~1e-8 for curl (`h = 1e-5` against a
/// quadratic minimum) and ~4e-9 for propeller. Dividing one noise floor by another
/// measures rounding, and reports `1.0` when both are legitimately near zero.
///
/// So: pass if the worst component differs by less than `abs_floor`, OR if the
/// relative difference is under `rel_tol`. `abs_floor` must be set from the term's
/// own gradient magnitude at rest, not chosen to make a test pass — the values used
/// below are documented at each call site.
fn grad_close(got: &[f64], want: &[f64], abs_floor: f64, rel_tol: f64) -> (bool, f64, f64) {
    let (abs, rel) = grad_diff(got, want);
    (abs < abs_floor || rel < rel_tol, abs, rel)
}

fn grad_diff(got: &[f64], want: &[f64]) -> (f64, f64) {
    assert_eq!(got.len(), want.len(), "gradient length");
    let scale = want.iter().fold(0.0_f64, |m, &x| m.max(x.abs())).max(1e-12);
    let max_abs = got
        .iter()
        .zip(want)
        .fold(0.0_f64, |m, (&a, &b)| m.max((a - b).abs()));
    (max_abs, max_abs / scale)
}

// ── junction ────────────────────────────────────────────────────────────────

#[test]
fn junction_classification_matches_python_on_every_fixture() {
    for r in all_refs() {
        let segs = r.segments();
        let pos = r.geometry("built");
        let want = r.v["junction"]["junctions"].as_array().expect("junctions");
        let got = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        assert_eq!(
            got.len(),
            want.len(),
            "{}: junction count {} vs Python {}",
            r.name,
            got.len(),
            want.len()
        );
        for (j, w) in got.iter().zip(want) {
            let ctx = format!("{} junction ({}, {})", r.name, j.body_a, j.body_b);
            assert_eq!(j.body_a, w["body_a"].as_u64().unwrap() as usize, "{ctx}");
            assert_eq!(j.body_b, w["body_b"].as_u64().unwrap() as usize, "{ctx}");
            assert_eq!(
                j.kind.as_str(),
                w["kind"].as_str().unwrap(),
                "{ctx}: classification"
            );
            assert_eq!(
                j.n_linker,
                w["n_linker"].as_u64().unwrap() as usize,
                "{ctx}: linker length"
            );
            // ANGLES: bounded by `acos` conditioning, not by a relative tolerance —
            // see `angle_close`. A coaxial junction sits near collinear, where one
            // ulp of the dot product is ~3e-12 of angle.
            for (name, g, wv) in [
                (
                    "rest_angle",
                    j.rest_angle,
                    w["rest_angle"].as_f64().unwrap(),
                ),
                (
                    "built_angle",
                    j.built_angle,
                    w["built_angle"].as_f64().unwrap(),
                ),
            ] {
                assert!(
                    angle_close(g, wv, 32.0),
                    "{ctx}: {name} {g} vs Python {wv} (diff {:e}, sin {:e})",
                    (g - wv).abs(),
                    wv.sin().abs()
                );
            }
            // DISTANCES and STIFFNESSES are well conditioned: a plain relative
            // tolerance is right for them, and it is kept tight.
            for (name, g, wv) in [
                (
                    "end_sep_nm",
                    j.end_sep_nm,
                    w["end_sep_nm"].as_f64().unwrap(),
                ),
                ("k_theta", j.k_theta, w["k_theta"].as_f64().unwrap()),
            ] {
                assert!(
                    rel(g, wv) < 1e-12,
                    "{ctx}: {name} {g} vs Python {wv} (rel {:e})",
                    rel(g, wv)
                );
            }
        }
    }
}

#[test]
fn stack_axes_match_python_including_the_documented_fit_bias() {
    // Domain rule 7's premise: `stack_axis` carries up to 12 deg of method bias on
    // short stacks. The port must reproduce the biased answer, not improve on it,
    // because every junction rest angle is derived from it.
    for r in all_refs() {
        let pos = r.geometry("built");
        let want = r.v["junction"]["stack_axis"]
            .as_array()
            .expect("stack_axis");
        for (k, seg) in r.segments().iter().enumerate() {
            let got = stack_axis(&pos, seg);
            let w = want[k].as_array().expect("axis");
            for c in 0..3 {
                let wv = w[c].as_f64().unwrap();
                // 1e-14 absolute. The measured worst across all six fixtures and
                // every stack is 4.2e-15 (~19 ulps of a unit vector), accumulated
                // by averaging a rotation axis over up to 33 base-pair steps by a
                // different eigen-route from numpy's. This bound is that
                // measurement with headroom — it is the input to `angle_close`'s
                // conditioning argument, so it is asserted directly rather than
                // left implicit in the angle comparison.
                assert!(
                    (got[c] - wv).abs() < 1e-14,
                    "{} stack {k} (n_bp {}) axis component {c}: {} vs Python {wv} (diff {:e})",
                    r.name,
                    seg.len(),
                    got[c],
                    (got[c] - wv).abs()
                );
            }
        }
    }
}

#[test]
fn coaxial_stack_edges_match_python_on_every_fixture() {
    for r in all_refs() {
        let segs = r.segments();
        let pos = r.geometry("built");
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        let (e, rest, k) =
            coaxial_stack_edges(&pos, &segs, None, COAXIAL_K_SEP, &js).expect("no rest_nm given");
        let w = &r.v["junction"]["coaxial_stack_edges"];
        let we: Vec<usize> = w["edges"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        let flat: Vec<usize> = e.iter().flat_map(|&(a, b)| [a, b]).collect();
        assert_eq!(
            flat,
            we,
            "{}: coaxial edge list (got {} edges, Python {})",
            r.name,
            e.len(),
            we.len() / 2
        );
        let wr: Vec<f64> = w["rest"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        for (i, (&g, &wv)) in rest.iter().zip(wr.iter()).enumerate() {
            assert!(
                (g - wv).abs() < 1e-12,
                "{} coaxial edge {i}: rest {g} vs Python {wv}",
                r.name
            );
        }
        assert!(k.iter().all(|&x| x == COAXIAL_K_SEP));
        // The count is worth stating on its own: the coaxial junction census is
        // what `add_coaxial_restraints` appends to the model, and an off-by-one
        // there changes the edge count the Elastic core track asserts.
        let n_coax = js
            .iter()
            .filter(|j| j.kind == JunctionKind::Coaxial)
            .count();
        assert_eq!(n_coax, e.len(), "{}: one edge per coaxial junction", r.name);
    }
}

// ── twist ───────────────────────────────────────────────────────────────────

#[test]
fn twist_steps_match_python_on_every_fixture() {
    for r in all_refs() {
        let c = r
            .construction("twist")
            .unwrap_or_else(|| panic!("{}: twist is on for every adopted fixture", r.name));
        let want: Vec<usize> = c["steps"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        // `exclude_pairs` is empty on the adopted path for these fixtures: the
        // pipeline passes the unformed-KL pairs, and the dump records that list so
        // the assertion below is not assuming it.
        let excl: Vec<(usize, usize)> = r.v["stacking"]["unformed_kl_pairs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                let a = p.as_array().unwrap();
                (
                    a[0].as_u64().unwrap() as usize,
                    a[1].as_u64().unwrap() as usize,
                )
            })
            .collect();
        let got = twist_steps(&r.segments(), &excl, MIN_STACK_BP);
        let flat: Vec<usize> = got.iter().flat_map(|&(a, b, c, d)| [a, b, c, d]).collect();
        assert_eq!(
            flat,
            want,
            "{}: twist step list ({} steps vs Python {})",
            r.name,
            got.len(),
            want.len() / 4
        );
    }
}

#[test]
fn twist_energy_and_gradient_match_python_at_all_three_geometries() {
    for r in all_refs() {
        let c = r.construction("twist").expect("twist present");
        let k = c["k"].as_f64().unwrap();
        let under = c["under_penalty"].as_f64().unwrap();
        let excl: Vec<(usize, usize)> = vec![];
        let built = r.geometry("built");
        // `k` from the dump already includes the adopted `twist_scale`, so the
        // scale argument here is 1.0 — passing both would apply it twice.
        let term = TwistTerm::new(&built, &r.segments(), k, &excl, MIN_STACK_BP, 1.0, under);

        // Rest twist must match before energies are meaningful.
        let want_phi0: Vec<f64> = c["phi0"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        assert_eq!(term.phi0.len(), want_phi0.len(), "{}: phi0 length", r.name);
        for (i, (&g, &w)) in term.phi0.iter().zip(want_phi0.iter()).enumerate() {
            assert!(
                (g - w).abs() < 1e-13,
                "{} step {i}: phi0 {g} vs Python {w}",
                r.name
            );
        }

        for label in LABELS {
            let (we, wg) = r.term_at(label, "twist").expect("twist dumped");
            let pos = r.geometry(label);
            let (e, g) = term.energy_gradient(&pos);
            assert!(
                rel(e, we) < 1e-11,
                "{} {label}: twist energy {e} vs Python {we} (rel {:e})",
                r.name,
                rel(e, we)
            );
            let (abs, relg) = grad_diff(&g, &wg);
            assert!(
                relg < 1e-10,
                "{} {label}: twist gradient max abs diff {abs:e}, relative {relg:e}",
                r.name
            );
            assert_eq!(g.len(), r.n_nt() * 3);
        }
    }
}

// ── capsule ─────────────────────────────────────────────────────────────────

/// Rebuild the capsule term exactly as `build_solve_model` does: over the
/// pseudo-segment list (`segments_with_closable_loops`), with the coaxial-chain
/// grouping applied.
///
/// The chain enumeration itself comes from the dump rather than from
/// `solve::coaxstack`: that module is not yet ported, and taking the chains as
/// given makes this a test of the capsule construction alone. When `coaxstack`
/// lands, its own parity test covers the chains and this can read them from it.
fn build_capsule_term(r: &Ref) -> CapsuleContact {
    let c = r.construction("capsule").expect("capsule present");
    let min_bp = r.v["min_bp"].as_u64().expect("min_bp") as usize;
    let pseudo: Vec<Vec<(usize, usize)>> = c["pseudo_segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            s.as_array()
                .unwrap()
                .iter()
                .map(|p| {
                    let a = p.as_array().unwrap();
                    (
                        a[0].as_u64().unwrap() as usize,
                        a[1].as_u64().unwrap() as usize,
                    )
                })
                .collect()
        })
        .collect();
    let chains: Vec<Vec<usize>> = r.v["coax"]["coax_chains"]
        .as_array()
        .unwrap()
        .iter()
        .map(|ch| {
            ch.as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_u64().unwrap() as usize)
                .collect()
        })
        .collect();
    let pos = r.geometry("built");
    // Groups are keyed to the capsule list, so they have to be derived from the
    // same data the term will hold. Build once ungrouped to get that list.
    let ungrouped = CapsuleContact::new(
        &pos,
        &pseudo,
        min_bp,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        true,
        FLOOR_MARGIN_NM,
        true,
        SINGLE_STRAND_RADIUS_NM,
        None,
    );
    let groups = capsule_groups(&ungrouped.data, &pseudo, &chains);
    CapsuleContact::new(
        &pos,
        &pseudo,
        min_bp,
        HELIX_RADIUS_NM,
        K_CYL,
        BP_PER_CAPSULE,
        true,
        FLOOR_MARGIN_NM,
        true,
        SINGLE_STRAND_RADIUS_NM,
        Some(groups),
    )
}

#[test]
fn capsule_construction_matches_python_on_every_fixture() {
    for r in all_refs() {
        let c = r.construction("capsule").expect("capsule present");
        let t = build_capsule_term(&r);
        let name = &r.name;

        // Capsule chain: node pairs and helix assignment.
        let want_caps: Vec<usize> = c["caps"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        let got_caps: Vec<usize> = t.data.caps.iter().flat_map(|&(a, b)| [a, b]).collect();
        assert_eq!(
            got_caps.len() / 2,
            want_caps.len() / 2,
            "{name}: capsule count {} vs Python {}",
            got_caps.len() / 2,
            want_caps.len() / 2
        );
        assert_eq!(got_caps, want_caps, "{name}: capsule node pairs");

        let want_helix: Vec<usize> = c["cap_helix"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        assert_eq!(t.data.cap_helix, want_helix, "{name}: capsule helix ids");

        // Coverage bookkeeping: these are the numbers the full-coverage work is
        // judged by, so they are asserted rather than merely recorded.
        assert_eq!(
            t.n_strand_caps,
            c["n_strand_caps"].as_u64().unwrap() as usize,
            "{name}: strand capsules added"
        );
        assert_eq!(
            t.n_uncovered_before,
            c["n_uncovered_before"].as_u64().unwrap() as usize,
            "{name}: nucleotides uncovered before strand capsules"
        );

        // Eligibility, before and after the coaxial-chain grouping. The 'before'
        // number is the one the `eligible_pairs` regression was measured on.
        assert_eq!(
            t.n_pairs_before_group,
            c["n_pairs_before_group"].as_u64().unwrap() as usize,
            "{name}: eligible pairs before grouping"
        );
        let want_pairs: Vec<usize> = c["pairs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        let got_pairs: Vec<usize> = t.data.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
        assert_eq!(
            got_pairs.len() / 2,
            want_pairs.len() / 2,
            "{name}: pair count {} vs Python {}",
            got_pairs.len() / 2,
            want_pairs.len() / 2
        );
        assert_eq!(got_pairs, want_pairs, "{name}: eligible pair list");

        // Rest distances and built separations, including the designed floor.
        for (label, got, want_key) in [
            ("rest", &t.rest, "rest"),
            ("d_built", &t.d_built, "d_built"),
        ] {
            let want: Vec<f64> = c[want_key]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect();
            assert_eq!(got.len(), want.len(), "{name}: {label} length");
            for (i, (&g, &w)) in got.iter().zip(want.iter()).enumerate() {
                assert!(
                    (g - w).abs() < 1e-12,
                    "{name} pair {i}: {label} {g} vs Python {w}"
                );
            }
        }
        assert_eq!(
            t.n_floored,
            c["n_floored"].as_u64().unwrap() as usize,
            "{name}: floored pair count"
        );
    }
}

#[test]
fn capsule_smoothing_map_matches_pythons_sparse_triplets() {
    // `W` is where a centreline bug would hide: it is built by composing a
    // clamped moving average with the midpoint operator, and an off-by-one in
    // either factor shifts every capsule node by a fraction of a base pair
    // without changing any count.
    for r in all_refs() {
        let c = r.construction("capsule").expect("capsule present");
        let t = build_capsule_term(&r);
        let rows: Vec<usize> = c["W_row"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        let cols: Vec<usize> = c["W_col"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        let vals: Vec<f64> = c["W_val"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect();
        let shape: Vec<usize> = c["W_shape"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        assert_eq!(
            t.data.w.len(),
            shape[0],
            "{}: node count {} vs Python {}",
            r.name,
            t.data.w.len(),
            shape[0]
        );
        assert_eq!(shape[1], r.n_nt(), "{}: W columns", r.name);

        // Compare as a map: Python emits COO in whatever order the CSR conversion
        // produced, and this port stores sorted sparse rows.
        let mut want: std::collections::HashMap<(usize, usize), f64> =
            std::collections::HashMap::new();
        for i in 0..rows.len() {
            *want.entry((rows[i], cols[i])).or_insert(0.0) += vals[i];
        }
        let mut got: std::collections::HashMap<(usize, usize), f64> =
            std::collections::HashMap::new();
        for (node, row) in t.data.w.iter().enumerate() {
            for &(nt, w) in row {
                *got.entry((node, nt)).or_insert(0.0) += w;
            }
        }
        assert_eq!(
            got.len(),
            want.len(),
            "{}: W nonzero count {} vs Python {}",
            r.name,
            got.len(),
            want.len()
        );
        for (key, &w) in &want {
            let g = got.get(key).copied().unwrap_or(0.0);
            assert!(
                (g - w).abs() < 1e-14,
                "{} W[{}, {}]: {g} vs Python {w}",
                r.name,
                key.0,
                key.1
            );
        }
    }
}

#[test]
fn capsule_energy_and_gradient_match_python_at_all_three_geometries() {
    for r in all_refs() {
        let t = build_capsule_term(&r);
        for label in LABELS {
            let (we, wg) = r.term_at(label, "capsule").expect("capsule dumped");
            let pos = r.geometry(label);
            let (e, g) = t.energy_gradient(&pos);
            // 1e-9 relative: the energy is a sum over active pairs, and Rust's
            // per-pair loop sums in a different order from numpy's vectorised
            // reduction, so the last couple of bits are not portable.
            assert!(
                rel(e, we) < 1e-9,
                "{} {label}: capsule energy {e} vs Python {we} (rel {:e})",
                r.name,
                rel(e, we)
            );
            let (abs, relg) = grad_diff(&g, &wg);
            assert!(
                relg < 1e-8,
                "{} {label}: capsule gradient max abs diff {abs:e}, relative {relg:e}",
                r.name
            );
        }
    }
}

#[test]
fn capsule_is_free_at_the_built_geometry_by_the_designed_floor() {
    // Every fixture reports capsule = 0.0 at built in the reference. That is not a
    // coincidence and not a disabled term: the designed floor accepts whatever
    // packing PyfuRNAce produced, so the term prices only further closure.
    for r in all_refs() {
        let (we, _) = r.term_at("built", "capsule").expect("capsule dumped");
        assert_eq!(we, 0.0, "{}: Python's built capsule energy", r.name);
        let t = build_capsule_term(&r);
        let (e, g) = t.energy_gradient(&r.geometry("built"));
        assert_eq!(e, 0.0, "{}: built capsule energy", r.name);
        assert!(g.iter().all(|&x| x == 0.0), "{}: and no force", r.name);
        // But the floor is doing real work — pairs were floored below 2r.
        assert!(
            t.n_floored > 0,
            "{}: the design's own packing should have floored some pairs",
            r.name
        );
    }
}

// ── crossover and kl_coax ───────────────────────────────────────────────────

/// Read `[[a, b], ...]` pair lists out of the dump.
fn pair_list(v: &Value) -> Vec<(usize, usize)> {
    v.as_array()
        .expect("pair list")
        .iter()
        .map(|p| {
            let a = p.as_array().expect("pair");
            (
                a[0].as_u64().expect("i") as usize,
                a[1].as_u64().expect("j") as usize,
            )
        })
        .collect()
}

fn usize_list(v: &Value) -> Vec<usize> {
    v.as_array()
        .expect("list")
        .iter()
        .map(|x| x.as_u64().expect("usize") as usize)
        .collect()
}

/// The crossover term rebuilt from segments and junctions, as
/// `build_solve_model` does it. Constants come from the DUMP (`k`, `cap`, `rest`,
/// `band`) rather than from `units`, because those already carry the adopted
/// `crossover_scale = 8.0`; re-deriving them here would either duplicate the scale
/// or drop it.
fn build_crossover_term(r: &Ref) -> CrossoverAngle {
    let c = r.construction("crossover").expect("crossover present");
    let pos = r.geometry("built");
    let segs = r.segments();
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
    let band = c["band"].as_array().map(|b| {
        (
            b[0].as_f64().unwrap().to_degrees(),
            b[1].as_f64().unwrap().to_degrees(),
        )
    });
    // The dump stores `rest` as an ANGLE in radians; the constructor takes a BEND
    // in degrees, so invert Python's own conversion.
    let rest_bend_deg = 180.0 - c["rest"].as_f64().unwrap().to_degrees();
    CrossoverAngle::new(
        &pos,
        &segs,
        rest_bend_deg,
        band,
        c["k"].as_f64().unwrap(),
        // `cap` in the dump is already pN*nm and already scaled; divide out the
        // kcal conversion the constructor will re-apply.
        c["cap"].as_f64().unwrap() / PN_NM_PER_KCAL,
        N_REF_BP,
        CX_MIN_STACK_BP,
        &js,
        MAX_BUILT_BEND_DEG,
        1.0,
    )
}

#[test]
fn crossover_records_match_python_on_every_fixture() {
    // Construction first: the centroid GROUPS are what the angle is measured
    // between, so a wrong group set can still give a plausible energy.
    for r in all_refs() {
        let c = r.construction("crossover").expect("crossover present");
        let t = build_crossover_term(&r);
        let name = &r.name;

        let want = c["records"].as_array().expect("records");
        assert_eq!(
            t.len(),
            want.len(),
            "{name}: {} records vs Python {}",
            t.len(),
            want.len()
        );
        for (i, (got, w)) in t.recs.iter().zip(want.iter()).enumerate() {
            assert_eq!(got.far_a, usize_list(&w["far_a"]), "{name} rec {i}: far_a");
            assert_eq!(got.mid, usize_list(&w["mid"]), "{name} rec {i}: mid");
            assert_eq!(got.far_b, usize_list(&w["far_b"]), "{name} rec {i}: far_b");
            assert_eq!(
                got.bodies,
                Some((
                    w["body_a"].as_u64().unwrap() as usize,
                    w["body_b"].as_u64().unwrap() as usize
                )),
                "{name} rec {i}: source stacks"
            );
            let wa = w["built_angle_deg"].as_f64().unwrap();
            assert!(
                angle_close(got.built_angle_deg.to_radians(), wa.to_radians(), 32.0),
                "{name} rec {i}: built angle {} vs Python {wa}",
                got.built_angle_deg
            );
        }

        // REJECTIONS are part of the census, not an error path. The antiparallel
        // test discards a triple whose arms point the same way — that is why the
        // nanopore has 7 accepted against 8 rejected out of 92 crossover-class
        // junctions, and 5HTA/6HBC_prog have 1 accepted against 1 and 3.
        let want_rej = c["rejected"].as_array().expect("rejected");
        assert_eq!(
            t.rejected.len(),
            want_rej.len(),
            "{name}: {} rejected vs Python {}",
            t.rejected.len(),
            want_rej.len()
        );
        for (i, (got, w)) in t.rejected.iter().zip(want_rej.iter()).enumerate() {
            assert_eq!(
                got.bodies,
                (
                    w["body_a"].as_u64().unwrap() as usize,
                    w["body_b"].as_u64().unwrap() as usize
                ),
                "{name} rejected {i}: source stacks"
            );
            let wa = w["built_angle_deg"].as_f64().unwrap();
            assert!(
                angle_close(got.built_angle_deg.to_radians(), wa.to_radians(), 32.0),
                "{name} rejected {i}: angle {} vs Python {wa}",
                got.built_angle_deg
            );
        }
    }
}

#[test]
fn crossover_energy_and_gradient_match_python_at_all_three_geometries() {
    for r in all_refs() {
        let t = build_crossover_term(&r);
        for label in LABELS {
            let (we, wg) = r.term_at(label, "crossover").expect("crossover dumped");
            let pos = r.geometry(label);
            let (e, g) = t.energy_gradient(&pos);
            if we == 0.0 {
                // Inside the band on every triple: exactly zero, not nearly.
                assert_eq!(e, 0.0, "{} {label}: crossover energy should be 0", r.name);
            } else {
                assert!(
                    rel(e, we) < 1e-9,
                    "{} {label}: crossover energy {e} vs Python {we} (rel {:e})",
                    r.name,
                    rel(e, we)
                );
            }
            let (abs, relg) = grad_diff(&g, &wg);
            assert!(
                relg < 1e-8,
                "{} {label}: crossover gradient max abs diff {abs:e}, relative {relg:e}",
                r.name
            );
        }
    }
}

#[test]
fn crossover_is_the_one_term_that_is_strained_at_the_built_geometry() {
    // The module's defining claim, checked against the references rather than
    // asserted. 3HT pays 96.62 of its 238.23 kT built energy here and the nanopore
    // 401.13 — an origami holds its crossovers parallel, so the folded state is
    // strained. A port that rested at the built angle would report 0.0 on all six
    // and look "cleaner" while deleting the physics.
    let mut strained = Vec::new();
    for r in all_refs() {
        let (we, _) = r.term_at("built", "crossover").expect("crossover dumped");
        if we > 0.0 {
            strained.push((r.name.clone(), we));
        }
    }
    if !refs_present() {
        return; // no dumps: nothing was examined, and that is the skip case
    }
    assert!(
        strained.len() >= 3,
        "at least 3HT, 5HTA and the nanopore must be strained at built, got {strained:?}"
    );
    let nano = strained
        .iter()
        .find(|(n, _)| n == "Nanopore_8H_bKL")
        .expect("nanopore is strained at built");
    assert!(
        nano.1 > 100.0,
        "the nanopore's built crossover energy is 401.13, got {}",
        nano.1
    );
}

#[test]
fn the_nanopore_has_crossover_ANGLE_records_despite_zero_crossover_EDGES() {
    // A correction to the plan's step-5 wording, recorded as a test so it cannot
    // drift back. Two INDEPENDENT mechanisms find crossovers:
    //
    //   1. `io::elastic_build::classify_edges` labels an EDGE `crossov` by an oxDNA
    //      distance threshold (CROSSOVER_THRESHOLD_OXU = 1.2). On the nanopore that
    //      threshold misses all 56 genuine crossovers — the reproduced defect of
    //      decision 2 — so the design gets ZERO crossover-class edges.
    //   2. `CrossoverAngle` enumerates geometrically, over junctions classified
    //      `crossover` by `find_junctions`, which never consults the edge classes.
    //
    // So the nanopore's crossover term is NOT empty: 7 accepted records worth
    // 401.13 kT at built. Both facts are correct simultaneously.
    let Some(r) = ref_named("Nanopore_8H_bKL") else {
        return;
    };
    let t = build_crossover_term(&r);
    assert_eq!(t.len(), 7, "seven accepted crossover angle records");
    assert_eq!(
        t.rejected.len(),
        8,
        "eight rejected by the antiparallel test"
    );
    let (e, _) = t.energy_gradient(&r.geometry("built"));
    assert!(e > 100.0, "built crossover energy {e} should be ~401.13");
}

/// The KL coaxial term rebuilt end to end, from pairs, loops and bulge pairs.
///
/// Returns `None` for a fixture Python skipped — `origami_plus2` has no formed
/// loop, so there is no rest angle to take and the reference records no `kl_coax`
/// slot at all. Reproducing the skip is part of parity.
fn build_kl_coax_term(r: &Ref) -> Option<CrossoverAngle> {
    let c = r.construction("kl_coax")?;
    let pos = r.geometry("built");
    let pairs = pair_list(&r.v["pairs"]);
    let bulges = pair_list(&r.v["stacking"]["bulge_pairs"]);
    let kls: Vec<KlSpec> = r.v["kissing_loops"]
        .as_array()
        .expect("kissing_loops")
        .iter()
        .map(|k| KlSpec {
            pairs: pair_list(&k["pairs"]),
        })
        .collect();
    let (t, _info) = kl_coaxial_term(
        &pos,
        &pairs,
        &kls,
        &bulges,
        c["k"].as_f64().unwrap(),
        c["cap"].as_f64().unwrap() / PN_NM_PER_KCAL,
        1.0, // k and cap in the dump already carry kl_coaxial_scale = 6.0
        6,   // kl_coaxial_n_stem
        KL_TARGET_NM,
    );
    t
}

#[test]
fn kl_coaxial_records_and_rest_match_python_on_every_fixture() {
    for r in all_refs() {
        let got = build_kl_coax_term(&r);
        let want = r.construction("kl_coax");
        match (got, want) {
            (None, None) => {
                // `origami_plus2`: no formed loop, so no rest angle. SKIPPED rather
                // than guessed at 180 — the documented behaviour.
                assert_eq!(r.name, "origami_plus2", "only plus2 should skip");
            }
            (Some(t), Some(c)) => {
                let name = &r.name;
                let wr = c["records"].as_array().expect("records");
                assert_eq!(
                    t.len(),
                    wr.len(),
                    "{name}: {} kl_coax records vs Python {}",
                    t.len(),
                    wr.len()
                );
                for (i, (g, w)) in t.recs.iter().zip(wr.iter()).enumerate() {
                    assert_eq!(g.far_a, usize_list(&w["far_a"]), "{name} rec {i}: stem A");
                    assert_eq!(g.mid, usize_list(&w["mid"]), "{name} rec {i}: KL rungs");
                    assert_eq!(g.far_b, usize_list(&w["far_b"]), "{name} rec {i}: stem B");
                    assert_eq!(
                        g.kl,
                        Some((
                            w["kl"].as_u64().unwrap() as usize,
                            w["formed"].as_bool().unwrap()
                        )),
                        "{name} rec {i}: loop index and formed flag"
                    );
                }
                // The rest angle is MEASURED (median over formed loops), so it is a
                // parity value in its own right — a nominal 180 would fight the
                // exporter's own alignment. Python's values cluster near 148.6 deg.
                let wrest = c["rest"].as_f64().unwrap();
                assert!(
                    angle_close(t.rest, wrest, 32.0),
                    "{name}: rest {} rad vs Python {wrest}",
                    t.rest
                );
                assert!(t.band.is_none(), "{name}: this instance carries no band");
                assert_eq!(t.slot_name(), "kl_coax");
            }
            (g, w) => panic!(
                "{}: presence mismatch — port {:?}, Python {:?}",
                r.name,
                g.is_some(),
                w.is_some()
            ),
        }
    }
}

#[test]
fn kl_coaxial_energy_and_gradient_match_python_at_all_three_geometries() {
    for r in all_refs() {
        let Some(t) = build_kl_coax_term(&r) else {
            continue;
        };
        for label in LABELS {
            let (we, wg) = r.term_at(label, "kl_coax").expect("kl_coax dumped");
            let pos = r.geometry(label);
            let (e, g) = t.energy_gradient(&pos);
            // Absolute floor in the denominator: several fixtures sit at ~1e-6 or
            // ~1e-5 here (the term rests where it was measured), and a pure
            // relative test on a near-zero value measures rounding, not agreement.
            let denom = we.abs().max(1e-6);
            assert!(
                (e - we).abs() / denom < 1e-8,
                "{} {label}: kl_coax energy {e} vs Python {we}",
                r.name
            );
            let (abs, relg) = grad_diff(&g, &wg);
            assert!(
                relg < 1e-8,
                "{} {label}: kl_coax gradient max abs diff {abs:e}, relative {relg:e}",
                r.name
            );
        }
    }
}

#[test]
fn the_nanopore_kl_coaxial_energy_is_one_saturated_loop_not_fifteen_strained_ones() {
    // Reading 141.733 kT as "the term is working hard across the design" would be
    // backwards, and the number invites exactly that misreading because it is
    // within 1e-6 relative of the term's own cap
    // (3.4 kcal/mol * 6.9477 * kl_coaxial_scale 6.0 = 141.73308).
    //
    // Measured per record at the built geometry: ONE record contributes 141.7 —
    // fully saturated — and the other fourteen contribute 0 to 2.4e-5 each. So the
    // design has a single badly misaligned kissing loop and fourteen essentially
    // correct ones, and the total lands next to the cap by arithmetic coincidence
    // (`1 * cap + 14 * ~1e-5`), not because everything is capped. The ceiling for
    // 15 records is 15 * cap = 2126 kT.
    //
    // This matters for Phase 2: a saturated restraint exerts almost no force
    // (`dE/dtheta` carries `exp(-x)`), so the one loop that most needs alignment is
    // the one the term pushes least — the same mechanism behind the crossover
    // band's measured 41% hit rate.
    let Some(r) = ref_named("Nanopore_8H_bKL") else {
        return;
    };
    let t = build_kl_coax_term(&r).expect("nanopore has formed loops");
    assert_eq!(t.len(), 15, "fifteen records");
    let pos = r.geometry("built");

    // Per-record energies, by evaluating each record alone.
    let mut per: Vec<f64> = t
        .recs
        .iter()
        .map(|rec| {
            let one = CrossoverAngle::from_records(
                vec![rec.clone()],
                Vec::new(),
                180.0 - t.rest.to_degrees(),
                None,
                t.k,
                t.cap / PN_NM_PER_KCAL,
                1.0,
                pos.len(),
                "kl_coax",
            );
            one.energy_gradient(&pos).0
        })
        .collect();
    per.sort_by(|a, b| b.partial_cmp(a).expect("finite"));
    assert!(
        (per[0] - t.cap).abs() < 1e-3,
        "the worst loop should be saturated at the cap {}, got {}",
        t.cap,
        per[0]
    );
    assert!(
        per[1] < 1e-4,
        "the second-worst loop should be near zero, got {}",
        per[1]
    );
    assert_eq!(
        per.iter().filter(|&&e| e > 0.99 * t.cap).count(),
        1,
        "exactly one saturated record"
    );

    // And the total is just above the cap, which is what makes the coincidence
    // visible: a genuinely capped term could never exceed it.
    let (e, _) = t.energy_gradient(&pos);
    assert!(
        e > t.cap,
        "the total {e} exceeds the cap {} — proof it is a SUM, not a clamp",
        t.cap
    );
    assert!(
        rel(e, t.cap) < 1e-5,
        "but only just: rel {:e}",
        rel(e, t.cap)
    );
}

// ── curl and propeller ──────────────────────────────────────────────────────

fn build_curl_term(r: &Ref) -> Option<CurlTerm> {
    let c = r.construction("curl")?;
    let pos = r.geometry("built");
    let segs = r.segments();
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
    Some(CurlTerm::new(
        &pos,
        &segs,
        &js,
        c["k"].as_f64().unwrap(), // already carries curl_scale
        1.0,
        c["min_bp"].as_u64().unwrap() as usize,
        c["h"].as_f64().unwrap(),
    ))
}

fn build_propeller_term(r: &Ref) -> Option<PropellerTerm> {
    let c = r.construction("propeller")?;
    let pos = r.geometry("built");
    let segs = r.segments();
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
    Some(PropellerTerm::new(
        &pos,
        &segs,
        &js,
        c["k"].as_f64().unwrap(), // already carries propeller_scale
        PROP_MIN_STACK_BP,
        1.0,
        c["h"].as_f64().unwrap(),
    ))
}

#[test]
fn curl_records_match_python_on_every_fixture() {
    for r in all_refs() {
        let Some(c) = r.construction("curl") else {
            continue;
        };
        let t = build_curl_term(&r).expect("curl present");
        let name = &r.name;
        let want = c["records"].as_array().expect("records");
        assert_eq!(
            t.len(),
            want.len(),
            "{name}: {} curl records vs Python {}",
            t.len(),
            want.len()
        );
        for (i, (g, w)) in t.recs.iter().zip(want.iter()).enumerate() {
            assert_eq!(
                g.body_a,
                w["body_a"].as_u64().unwrap() as usize,
                "{name} {i}: body_a"
            );
            assert_eq!(
                g.body_b,
                w["body_b"].as_u64().unwrap() as usize,
                "{name} {i}: body_b"
            );
            let wpa = w["pair_a"].as_array().unwrap();
            let wpb = w["pair_b"].as_array().unwrap();
            assert_eq!(
                g.pair_a,
                (
                    wpa[0].as_u64().unwrap() as usize,
                    wpa[1].as_u64().unwrap() as usize
                ),
                "{name} {i}: flanking pair on A"
            );
            assert_eq!(
                g.pair_b,
                (
                    wpb[0].as_u64().unwrap() as usize,
                    wpb[1].as_u64().unwrap() as usize
                ),
                "{name} {i}: flanking pair on B"
            );
            // `axis_nt` is the whole of helix A: the energy depends on all of it,
            // even though the frozen gradient differences none of it.
            assert_eq!(
                g.axis_nt,
                usize_list(&w["axis_nt"]),
                "{name} {i}: axis nucleotides"
            );
            // The rest azimuth comes from an arctangent of projected vectors, so it
            // is well conditioned away from a degenerate projection — a plain
            // absolute bound is right here.
            let wr = w["rest"].as_f64().unwrap();
            assert!(
                (g.rest - wr).abs() < 1e-12,
                "{name} {i}: rest azimuth {} vs Python {wr}",
                g.rest
            );
        }
    }
}

#[test]
fn curl_energy_and_gradient_match_python_at_all_three_geometries() {
    for r in all_refs() {
        let Some(t) = build_curl_term(&r) else {
            continue;
        };
        for label in LABELS {
            let (we, wg) = r.term_at(label, "curl").expect("curl dumped");
            let pos = r.geometry(label);
            let (e, g) = t.energy_gradient(&pos);
            let denom = we.abs().max(1e-9);
            assert!(
                (e - we).abs() / denom < 1e-7,
                "{} {label}: curl energy {e} vs Python {we}",
                r.name
            );
            // The gradient is a FINITE DIFFERENCE in both codebases, so agreement is
            // limited by the difference's own conditioning, not by an analytic form.
            //
            // `abs_floor = 1e-10`: at the built geometry the term rests exactly, so
            // its entire gradient is the difference's noise floor (Python measures
            // 1.9e-8 to 3.6e-8 inf-norm there), and the two codebases' floors need
            // only be the same SIZE, not the same bits. Away from rest the gradient
            // is orders larger and the 1e-6 relative bound is what binds.
            let (ok, abs, relg) = grad_close(&g, &wg, 1e-10, 1e-6);
            assert!(
                ok,
                "{} {label}: curl gradient max abs diff {abs:e}, relative {relg:e}",
                r.name
            );
        }
    }
}

#[test]
fn curls_gradient_residual_reproduces_pythons_frozen_axis_approximation() {
    // THE headline check for this track. `CurlTerm`'s gradient is the exact
    // derivative of the FROZEN-axis energy and only an approximation of the
    // refitting `energy()`. That approximation is the entire full-model gradient
    // residual on the adopted path, and the reference records both numbers:
    //
    //   `frozen`     -- against the same frozen energy the gradient differences.
    //                   Near machine precision. A port that fails here has the
    //                   frozen mechanism wrong.
    //   `refitting`  -- against `energy()`, over EVERY touched coordinate. This is
    //                   the approximation, and it must NOT be small. Python's
    //                   scaled values on origami_base: 1.4e-10 at built, 1.7e-3 at
    //                   0.02 nm and 7.6e-2 at 0.10 nm — the same three numbers the
    //                   contract reports as the full-model residual, which is the
    //                   evidence that curl is the whole of it.
    //
    // A SMALLER refitting residual than Python's would mean an analytic
    // axis-tracking gradient had been written, which is more correct and follows a
    // DIFFERENT descent path. That is the failure this test exists to catch.
    let mut checked = 0;
    let mut understated = 0;
    for r in all_refs() {
        let Some(t) = build_curl_term(&r) else {
            continue;
        };
        if t.is_empty() {
            continue;
        }
        for label in LABELS {
            let Some(cr) = r.curl_residual(label) else {
                continue;
            };
            let pos = r.geometry(label);
            let (_e, g) = t.energy_gradient(&pos);
            let axes = t.axes(&pos);
            let frozen = |q: &Positions| -> f64 { t.e_batch(q, &axes).iter().sum() };

            // Same deterministic probe the dump uses: the sorted touched list,
            // strided to the same cap, so the two walk identical coordinates.
            let probe = usize_list(&cr["probe_nt"]);
            let h = cr["h_probe"].as_f64().unwrap();
            let full_ginf = cr["full_model_grad_inf"].as_f64().unwrap();
            let (mut w_frozen, mut w_refit) = (0.0_f64, 0.0_f64);
            let mut q = pos.clone();
            for &i in &probe {
                for c in 0..3 {
                    let idx = i * 3 + c;
                    let orig = q.as_mut_slice()[idx];
                    q.as_mut_slice()[idx] = orig + h;
                    let (fp, rp) = (frozen(&q), t.energy(&q));
                    q.as_mut_slice()[idx] = orig - h;
                    let (fm, rm) = (frozen(&q), t.energy(&q));
                    q.as_mut_slice()[idx] = orig;
                    let ana = g[idx];
                    w_frozen = w_frozen.max(((fp - fm) / (2.0 * h) - ana).abs());
                    w_refit = w_refit.max(((rp - rm) / (2.0 * h) - ana).abs());
                }
            }
            let ctx = format!("{} {label}", r.name);

            // FROZEN: matches Python's, and is tiny in absolute terms.
            let py_frozen = cr["frozen"]["max_abs"].as_f64().unwrap();
            assert!(
                w_frozen < 1e-3,
                "{ctx}: the frozen-axis gradient must be near-exact, got {w_frozen:e} \
                 (Python {py_frozen:e})"
            );

            // REFITTING: the approximation. Compared as the SCALED residual the
            // reference reports, so the numbers are the contract's own.
            let py_refit_scaled = cr["refitting"]["max_scaled"].as_f64().unwrap();
            let got_scaled = w_refit / full_ginf.max(1.0);
            if py_refit_scaled > 1e-9 {
                assert!(
                    got_scaled > 0.3 * py_refit_scaled && got_scaled < 3.0 * py_refit_scaled,
                    "{ctx}: refitting residual {got_scaled:e} must REPRODUCE Python's \
                     {py_refit_scaled:e} — a much smaller value means an analytic \
                     axis-tracking gradient was written and the descent path diverged"
                );
            }
            // FLANK-ONLY vs ALL-TOUCHED. The flank set is a subset of the touched
            // set, so its maximum can never exceed the full one — that much is
            // structural and is asserted on every row.
            //
            // Whether it is STRICTLY smaller depends on where the worst coordinate
            // happens to fall, and the dumps show both outcomes: on origami_base at
            // 0.10 nm the split is 2.39e-2 flank against 7.56e-2 all-touched (3.2x),
            // while on origami_plus2 and the nanopore at 0.02 nm the two are equal
            // because the worst coordinate IS a flank one. So a per-row strict
            // inequality would be false; the aggregate below is the honest claim.
            let py_flank = cr["flank_only"]["max_scaled"].as_f64().unwrap();
            assert!(
                py_flank <= py_refit_scaled * (1.0 + 1e-12),
                "{ctx}: flank-only {py_flank:e} cannot exceed all-touched \
                 {py_refit_scaled:e} — it is a subset maximum"
            );
            if py_refit_scaled > 1e-3 && py_flank < py_refit_scaled * 0.9 {
                understated += 1;
            }
            checked += 1;
        }
    }
    if !refs_present() {
        return; // no dumps: nothing was compared, and that is the skip case
    }
    assert!(checked >= 6, "only {checked} curl residual comparisons ran");
    // At least some rows must show the flank-only probe materially understating the
    // real approximation — that is why `dump_structural.py` walks every touched
    // coordinate instead of just the flanks, and if this ever hit zero the probe
    // design would have stopped being justified.
    assert!(
        understated >= 3,
        "only {understated} rows showed flank-only understating all-touched; the \
         all-coordinate probe is what justifies the dump's design"
    );
}

#[test]
fn propeller_records_match_python_on_every_fixture() {
    for r in all_refs() {
        let Some(c) = r.construction("propeller") else {
            continue;
        };
        let t = build_propeller_term(&r).expect("propeller present");
        let name = &r.name;
        let want = c["records"].as_array().expect("records");
        assert_eq!(
            t.len(),
            want.len(),
            "{name}: {} propeller records vs Python {}",
            t.len(),
            want.len()
        );
        for (i, (g, w)) in t.recs.iter().zip(want.iter()).enumerate() {
            let wpa = w["pair_a"].as_array().unwrap();
            let wpb = w["pair_b"].as_array().unwrap();
            assert_eq!(
                g.pair_a,
                (
                    wpa[0].as_u64().unwrap() as usize,
                    wpa[1].as_u64().unwrap() as usize
                ),
                "{name} {i}: pair A — a different pick means the transversality \
                 filter diverged"
            );
            assert_eq!(
                g.pair_b,
                (
                    wpb[0].as_u64().unwrap() as usize,
                    wpb[1].as_u64().unwrap() as usize
                ),
                "{name} {i}: pair B"
            );
            // The SHAFT: fixed at construction, so a divergence here changes the
            // observable at every later geometry.
            let wax = w["axis"].as_array().unwrap();
            for k in 0..3 {
                let wv = wax[k].as_f64().unwrap();
                assert!(
                    (g.axis[k] - wv).abs() < 1e-12,
                    "{name} {i}: shaft component {k} {} vs Python {wv}",
                    g.axis[k]
                );
            }
            let wr = w["rest"].as_f64().unwrap();
            assert!(
                (g.rest - wr).abs() < 1e-12,
                "{name} {i}: rest angle {} vs Python {wr}",
                g.rest
            );
            // Polarity canonicalisation: every rest angle lies in (-90, 90].
            assert!(
                g.rest > -std::f64::consts::FRAC_PI_2 && g.rest <= std::f64::consts::FRAC_PI_2,
                "{name} {i}: rest {} rad is outside the polarity fold",
                g.rest
            );
        }
    }
}

#[test]
fn propeller_energy_and_gradient_match_python_at_all_three_geometries() {
    for r in all_refs() {
        let Some(t) = build_propeller_term(&r) else {
            continue;
        };
        for label in LABELS {
            let (we, wg) = r.term_at(label, "propeller").expect("propeller dumped");
            let pos = r.geometry(label);
            let (e, g) = t.energy_gradient(&pos);
            let denom = we.abs().max(1e-9);
            assert!(
                (e - we).abs() / denom < 1e-7,
                "{} {label}: propeller energy {e} vs Python {we}",
                r.name
            );
            // Same mixed criterion as curl, and for the same reason: at rest the
            // whole gradient is the finite difference's noise floor (~4e-9 measured
            // on origami_base at built).
            let (ok, abs, relg) = grad_close(&g, &wg, 1e-8, 1e-6);
            assert!(
                ok,
                "{} {label}: propeller gradient max abs diff {abs:e}, relative {relg:e}",
                r.name
            );
        }
    }
}

#[test]
fn curl_outprices_propeller_without_silencing_it() {
    // The anisotropy, checked against the references rather than asserted from the
    // constants. Both terms are ON, and curl must dominate — an earlier revision
    // had this backwards, pinning propeller while curl ran free.
    let mut compared = 0;
    for r in all_refs() {
        let (Some(_), Some(_)) = (r.construction("curl"), r.construction("propeller")) else {
            continue;
        };
        for label in ["perturbed_0.020nm", "perturbed_0.100nm"] {
            let (ce, _) = r.term_at(label, "curl").expect("curl dumped");
            let (pe, _) = r.term_at(label, "propeller").expect("propeller dumped");
            if ce <= 0.0 || pe <= 0.0 {
                continue;
            }
            assert!(
                ce > pe,
                "{} {label}: curl {ce} must outprice propeller {pe}",
                r.name
            );
            // But propeller is SOFTENED, not removed: it still carries energy.
            assert!(pe > 0.0, "{} {label}: propeller must not be silent", r.name);
            compared += 1;
        }
    }
    if !refs_present() {
        return; // no dumps: nothing was compared, and that is the skip case
    }
    assert!(
        compared >= 4,
        "only {compared} curl/propeller comparisons ran"
    );
}

#[test]
fn coaxial_struts_match_python_on_every_fixture() {
    // `coaxial_struts` is OFF the adopted path (it belongs to `stack_constraints`,
    // which the plain route never calls), so no reference dump records it. This checks
    // it against values measured directly from Python on the fixtures' own built
    // geometry — the alternative being to ship a ported function whose Python source
    // was read but whose behaviour was never confirmed.
    //
    // Python, on the built geometry with the default `n_bp = 2`:
    //
    //   origami_base   5 coaxial junctions -> 30 edges, k = 30000
    //                  first: (0,97) (0,193) (1,98) (1,192) (9,12) (9,35) (10,11) (10,36)
    //                  rest[..3] = 0.832646, 0.509473, 1.134792
    //   3HT            8 coaxial junctions -> 48 edges
    //                  first: (0,132) (0,261) (1,133) (1,260) (9,12) (9,29) (10,11) (10,30)
    //
    // Three edges per paired step (both rails plus one cross-diagonal), deduplicated
    // and SORTED, so the count and the order are both checked.
    for (name, n_coax, n_edges) in [("origami_base", 5usize, 30usize), ("3HT", 8, 48)] {
        let Some(r) = ref_named(name) else { return };
        let pos = r.geometry("built");
        let segs = r.segments();
        let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None);
        assert_eq!(
            js.iter()
                .filter(|j| j.kind == JunctionKind::Coaxial)
                .count(),
            n_coax,
            "{name}: coaxial junction count"
        );
        let st = coaxial_struts(&pos, &js, &segs, K_COAXIAL, 2);
        assert_eq!(st.edges.len(), n_edges, "{name}: strut count");
        assert!(st.k.iter().all(|&k| k == K_COAXIAL), "{name}: stiffness");
        let mut sorted = st.edges.clone();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(st.edges, sorted, "{name}: edges must be sorted and unique");
        let head: Vec<(usize, usize)> = st.edges.iter().take(8).copied().collect();
        let expect: Vec<(usize, usize)> = if name == "origami_base" {
            vec![
                (0, 97),
                (0, 193),
                (1, 98),
                (1, 192),
                (9, 12),
                (9, 35),
                (10, 11),
                (10, 36),
            ]
        } else {
            vec![
                (0, 132),
                (0, 261),
                (1, 133),
                (1, 260),
                (9, 12),
                (9, 29),
                (10, 11),
                (10, 30),
            ]
        };
        assert_eq!(head, expect, "{name}: leading edges");
        if name == "origami_base" {
            for (i, &w) in [0.832646_f64, 0.509473, 1.134792].iter().enumerate() {
                assert!(
                    (st.rest[i] - w).abs() < 1e-6,
                    "{name}: rest[{i}] {} vs Python {w}",
                    st.rest[i]
                );
            }
        }
    }
}

#[test]
fn the_crossover_band_explains_which_fixtures_are_strained_at_built() {
    // `CrossoverAngle` is the one term deliberately NOT zero at built — an origami
    // forces its crossovers parallel, so the folded state is strained. But it is zero
    // on three of the six fixtures, and the reason is the FLAT-BOTTOMED BAND, not an
    // inactive term.
    //
    // The band is `NATURAL_BEND_LO_DEG` to `NATURAL_BEND_HI_DEG` = 8.2 to 33.6 deg of
    // bend, stored in RADIANS (0.1431 to 0.5864) — reading those numbers as degrees is
    // the obvious mistake and makes every fixture look out of band. A crossover whose
    // built bend lands inside pays NOTHING; one outside pays on the distance to the
    // nearer edge.
    //
    // Per fixture, built bends against the band, and the resulting energy:
    //
    //   origami_base     13.48, 13.48 deg          both inside      ->      0.0
    //   3HT               2.11,  2.11              both BELOW lo    ->     96.6189
    //   5HTA             56.19                     ABOVE hi         ->    185.7350
    //   6HBC_prog        22.33                     inside           ->      0.0
    //   Nanopore     17.11, 69.65, 69.65, 19.92,   2 in, 5 out      ->    401.1291
    //                34.23, 37.54, 34.23
    //
    // So 3HT is strained because its crossovers are TOO STRAIGHT (2.1 deg against a
    // natural 8.2-33.6), and 5HTA because one is too kinked. Both are real strain the
    // term is meant to price, and both would be invisible with a single-angle rest at
    // 24.1 deg, which no fixture sits at.
    let mut checked = 0;
    for r in all_refs() {
        let Some(c) = r.construction("crossover") else {
            continue;
        };
        if c["n"].as_u64() == Some(0) {
            continue;
        }
        let t = build_crossover_term(&r);
        let (lo, hi) = t.band.expect("the adopted path runs with the band ON");
        // The band really is radians: 8.2 to 33.6 degrees.
        assert!(
            (lo.to_degrees() - 8.2).abs() < 0.1 && (hi.to_degrees() - 33.6).abs() < 0.1,
            "{}: band ({}, {}) rad = ({}, {}) deg",
            r.name,
            lo,
            hi,
            lo.to_degrees(),
            hi.to_degrees()
        );
        // Rebuild the per-record energy from the band rule and check it sums to the
        // dumped total — so the band, the saturating cap and the record set are all
        // verified against one number.
        let pos = r.geometry("built");
        let mut total = 0.0;
        let mut n_in = 0;
        for rec in &t.recs {
            let bend = (180.0 - rec.built_angle_deg).to_radians();
            let d = if bend < lo {
                bend - lo
            } else if bend > hi {
                bend - hi
            } else {
                n_in += 1;
                0.0
            };
            let x = 0.5 * t.k * d * d / t.cap;
            total += t.cap * (1.0 - (-x).exp());
        }
        let (we, _) = r.term_at("built", "crossover").expect("crossover dumped");
        assert!(
            (total - we).abs() < 1e-6 * we.abs().max(1.0),
            "{}: band accounting {total} vs Python's {we}",
            r.name
        );
        // And the term evaluated normally agrees, which is the real parity claim.
        let (e, _) = t.energy_gradient(&pos);
        assert!(
            (e - we).abs() < 1e-6 * we.abs().max(1.0),
            "{}: term energy {e} vs {we}",
            r.name
        );
        // Pin the in-band count per fixture, so the table in the comment above cannot
        // drift from the code: origami_base 2/2, 3HT 0/2, 5HTA 0/1, 6HBC_prog 1/1,
        // nanopore 2/7.
        let want_in = match r.name.as_str() {
            "origami_base" => 2,
            "3HT" => 0,
            "5HTA" => 0,
            "6HBC_prog" => 1,
            "Nanopore_8H_bKL" => 2,
            _ => n_in,
        };
        assert_eq!(n_in, want_in, "{}: records inside the band", r.name);
        // A zero built energy means EVERY record is inside the band, never that the
        // term is empty.
        if we == 0.0 {
            assert_eq!(
                n_in,
                t.recs.len(),
                "{}: zero energy must mean all {} records are in band",
                r.name,
                t.recs.len()
            );
            assert!(!t.recs.is_empty(), "{}: and there ARE records", r.name);
        }
        checked += 1;
    }
    if !refs_present() {
        return; // no dumps: nothing was examined, and that is the skip case
    }
    assert!(
        checked >= 5,
        "only {checked} fixtures had crossover records"
    );
}

#[test]
fn twist_is_exactly_zero_at_the_built_geometry_on_every_fixture() {
    // The property that makes the term invisible until something twists — and the
    // reason its absence went unnoticed in Python for as long as it did.
    for r in all_refs() {
        let (we, _) = r.term_at("built", "twist").expect("twist dumped");
        assert_eq!(
            we, 0.0,
            "{}: Python's own built twist energy should be identically 0",
            r.name
        );
        let c = r.construction("twist").unwrap();
        let built = r.geometry("built");
        let term = TwistTerm::new(
            &built,
            &r.segments(),
            c["k"].as_f64().unwrap(),
            &[],
            MIN_STACK_BP,
            1.0,
            c["under_penalty"].as_f64().unwrap(),
        );
        let (e, g) = term.energy_gradient(&built);
        assert_eq!(e, 0.0, "{}: rest is the built twist", r.name);
        assert!(
            g.iter().all(|&x| x == 0.0),
            "{}: and so is the force",
            r.name
        );
    }
}
