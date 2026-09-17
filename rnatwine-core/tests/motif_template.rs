//! The motif template source on a real design: the case builds, reports its source,
//! carries the motif references, and scores the formed test against them.
//!
//! Registry-gated: prints a SKIP notice when `RNATWINE_DESIGNS` is unset.

use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Config;
use rnatwine_core::model::build::{build_case, CaseOptions, TemplateChoice, TemplateSource};
use rnatwine_core::model::kl_motif;
use rnatwine_core::pipeline;
use rnatwine_core::solve::elastic::RelaxResult;

mod common;

/// The two-loop fixture that ships with the reference set.
const DESIGN: &str = "origami_plus2";

fn motif_case(weld: bool) -> Option<rnatwine_core::model::RelaxationCase> {
    let d = common::optional_design(DESIGN)?;
    let opts = CaseOptions {
        kl_template_source: TemplateChoice::Motif,
        kl_weld_motif: weld,
        ..CaseOptions::new()
    };
    Some(build_case(&d.dat, &d.forces, &d.txt, &opts).expect("the motif template builds"))
}

#[test]
fn the_design_builds_under_the_motif_config_and_reports_the_source() {
    let Some(case) = motif_case(true) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("building under the motif template"));
        return;
    };
    assert_eq!(case.template_source, Some(TemplateSource::Motif));
    assert_eq!(
        case.template_source.as_ref().map(TemplateSource::describe).as_deref(),
        Some("motif")
    );
    assert_eq!(case.template.len(), kl_motif::N_LOOP_EDGES);
    let refs = case.kl_motif.as_ref().expect("motif references travel with the case");
    assert_eq!(refs.twist_profile_deg, kl_motif::rung_angle_profile().to_vec());
    assert_eq!(refs.register_template.len(), 12);
    // One weld report per caged loop; the fixture's loop has both stems.
    assert_eq!(refs.welds.len(), case.cage.n_caged());
    assert_eq!(case.cage.n_caged(), case.open_loops.len(), "this fixture's loop is open at build");
    assert!(case.cage.closed_at_build.is_empty());
    for w in &refs.welds {
        assert_eq!(w.skipped, None, "{w:?}");
        assert_eq!((w.n_stem_pairs_i, w.n_stem_pairs_j), (2, 2), "{w:?}");
        assert!(w.n_edges > 0);
    }
    // Without the weld flag the same case carries no weld edges, no flank edges (the
    // flank cage extends the weld cage) and no reports of either.
    let bare = motif_case(false).expect("same registry");
    assert!(bare.kl_motif.as_ref().is_some_and(|r| r.welds.is_empty() && r.flanks.is_empty()));
    let n_weld: usize = refs.welds.iter().map(|w| w.n_edges).sum();
    let n_flank: usize = refs.flanks.iter().map(|f| f.n_edges).sum();
    assert_eq!(refs.flanks.len(), case.cage.n_caged());
    assert_eq!(case.model.stretch.len(), bare.model.stretch.len() + n_weld + n_flank);
}

/// Fixtures whose every loop measures closed at the built geometry. The first exports
/// its loop pairs without mutual traps (so they never were stack edges); the second
/// annotates them, so its built rungs and diagonals are the ones the cage replaces.
const CLOSED_DESIGNS: [&str; 2] = ["origami_base", "3HT"];

#[test]
fn a_loop_closed_at_build_is_caged_on_the_motif_and_its_stack_edges_replaced() {
    let mut seen_designs = 0usize;
    for name in CLOSED_DESIGNS {
        let Some(d) = common::optional_design(name) else { continue };
        seen_designs += 1;
        let case = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new())
            .expect("the motif template builds");
        // Closed at build, so no closing restraint in the legacy sense — and caged anyway.
        assert!(case.open_loops.is_empty(), "{name}: every loop is meant to measure closed");
        let keys: Vec<&str> = case.kissing_loops.iter().map(|k| k.key.as_str()).collect();
        assert_eq!(case.cage.caged, keys, "{name}");
        assert_eq!(case.cage.closed_at_build, keys, "{name}");
        assert!(case.cage.uncaged.is_empty(), "{name}: {:?}", case.cage.uncaged);
        let refs = case.kl_motif.as_ref().expect("motif references");
        assert_eq!(refs.welds.len(), keys.len(), "{name}");
        for w in &refs.welds {
            assert_eq!(w.skipped, None, "{name}: {w:?}");
        }

        let annotated: std::collections::HashSet<(usize, usize)> =
            case.pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
        let in_seg: std::collections::HashSet<(usize, usize)> =
            case.segments.iter().flatten().map(|&(a, b)| (a.min(b), a.max(b))).collect();
        let rung_nm = kl_motif::rung_nm();
        for kl in &case.kissing_loops {
            for &(a, b) in &kl.pairs {
                let key = (a.min(b), a.max(b));
                // The cage REPLACES the built rung: each loop rung is on the model exactly
                // once, at the closing-restraint stiffness and the motif's rest, and the
                // built edge classification carries no rung for it.
                let on_model: Vec<usize> = (0..case.model.stretch.len())
                    .filter(|&i| {
                        let (u, v) = case.model.stretch.edges[i];
                        (u.min(v), u.max(v)) == key
                    })
                    .collect();
                assert_eq!(
                    on_model.len(),
                    1,
                    "{name}: rung {key:?} appears {} times",
                    on_model.len()
                );
                let i = on_model[0];
                assert_eq!(case.model.stretch.k_edge[i], rnatwine_core::units::K_KL_PHYSICAL);
                assert!(
                    (case.model.stretch.rest_len[i] - rung_nm).abs() < 0.02,
                    "{name}: rest {}",
                    case.model.stretch.rest_len[i]
                );
                let built_rung = case.edges.iter().zip(&case.edge_class).any(|(&(u, v), &c)| {
                    (u.min(v), u.max(v)) == key
                        && c == rnatwine_core::io::elastic_build::EdgeClass::Rung
                });
                assert!(!built_rung, "{name}: rung {key:?} still classified as a built stack edge");
                // The open/closed judgement still governs segmentation: an annotated closed
                // loop's pairs stay in the segment list.
                assert_eq!(in_seg.contains(&key), annotated.contains(&key), "{name}: {key:?}");
            }
        }
        // No pair is restrained twice anywhere on the model, backbone steps included:
        // the motif's offset-1 intra-half entries yield to the covalent edge.
        let mut seen = std::collections::HashSet::new();
        for &(u, v) in &case.model.stretch.edges {
            assert!(seen.insert((u.min(v), u.max(v))), "{name}: duplicate edge ({u}, {v})");
        }
        assert_eq!(
            case.cage.n_covalent_skipped,
            10 * case.cage.n_caged(),
            "{name}: five covalent steps per half keep their built edge"
        );

        // Under the legacy template the same loops are left alone, and the record says why.
        let legacy = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::legacy_python())
            .expect("the coarse template builds");
        assert!(legacy.cage.caged.is_empty(), "{name}");
        assert_eq!(legacy.cage.uncaged.len(), keys.len(), "{name}");
        for k in &keys {
            assert!(legacy.cage.uncaged[*k].contains("closed at build"), "{name}");
        }
        let legacy_rungs = legacy
            .edges
            .iter()
            .zip(&legacy.edge_class)
            .filter(|(_, &c)| c == rnatwine_core::io::elastic_build::EdgeClass::Rung)
            .count();
        assert_eq!(legacy_rungs, legacy.pairs.len(), "{name}: the legacy build keeps every rung");
    }
    if seen_designs == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("caging a closed-at-build loop"));
    }
}

#[test]
fn the_formed_test_scores_against_the_motif_not_the_constants() {
    let Some(mut case) = motif_case(true) else {
        eprintln!("{}", rnatwine_core::registry::skip_notice("scoring under the motif template"));
        return;
    };
    let cfg = Config::load(concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/adopted.toml"))
        .expect("configs/motif.toml loads");
    let mut state = pipeline::AssemblyState::default();
    pipeline::build_solve_model(&mut case, &cfg.flags, &mut state).expect("assembles");
    // The register/pose terms took the motif template.
    assert!(state.n_klreg > 0, "register term attached");
    let pos = case.pos_built.clone();
    let eg = case.model.energy_gradient_full(&pos, true, false);
    let relax = RelaxResult {
        ok: true,
        pos: pos.clone(),
        energy: eg.energy,
        energy0: eg.energy,
        grad_norm: eg.grad_inf(),
        grad_norm0: eg.grad_inf(),
        n_iter: 0,
        n_fev: 1,
        message: "built geometry, not relaxed",
        termination: rnatwine_core::model::Termination::Converged,
        stalled: false,
        per_vertex_energy: eg.per_vertex.clone(),
    };
    let r = check(&case, &relax, None, CheckOptions::default());
    assert_eq!(r.kl_reference_source, "motif");
    assert!((r.kl_gap_target_ang - kl_motif::rung_nm() * 10.0).abs() < 1e-9);
    // An explicit reference still wins over the case's motif.
    let r2 = check(&case, &relax, Some(&[0.0; 6]), CheckOptions::default());
    assert_eq!(r2.kl_reference_source, "constants");
}

/// Fixtures with a loop caged on the motif: open at build, closed at build (both kinds).
const CAGED_DESIGNS: [&str; 3] = ["origami_plus2", "origami_base", "3HT"];

/// The stiffnesses that mark a built-rest brace on the assembled model.
fn is_legacy_brace(k: f64) -> bool {
    use rnatwine_core::model::kissing_loop as klmod;
    [klmod::KL_HALF_K, klmod::KL_FIXTURE_K, klmod::KL_STEM_K].iter().any(|&c| (k - c).abs() < 1e-9)
}

#[test]
fn under_the_motif_no_governed_site_carries_a_built_rest_brace() {
    use rnatwine_core::model::kissing_loop as klmod;
    let cfg = Config::load(concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/adopted.toml"))
        .expect("configs/adopted.toml loads");
    let mut seen_designs = 0usize;
    for name in CAGED_DESIGNS {
        let Some(d) = common::optional_design(name) else { continue };
        seen_designs += 1;
        let mut case = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("builds");
        // Every caged loop contributes its 12 loop sites and, with both stems welded, 8
        // stem sites, and the flank cage its flank nucleotides; nothing else is governed.
        let welded: usize = case
            .kl_motif
            .as_ref()
            .expect("motif refs")
            .welds
            .iter()
            .map(|w| 2 * (w.n_stem_pairs_i + w.n_stem_pairs_j + w.n_branch_pairs))
            .sum();
        assert_eq!(
            case.cage.governed.len(),
            12 * case.cage.n_caged() + welded + case.cage.n_flank_sites,
            "{name}"
        );
        for kl in &case.kissing_loops {
            for &(a, b) in &kl.pairs {
                assert!(case.cage.governs(a) && case.cage.governs(b), "{name}: {}", kl.key);
            }
        }
        assert!(case.cage.legacy_dropped.is_empty(), "{name}: build_case drops nothing itself");

        // The same builders, run with nothing governed on a copy assembled up to the
        // point where they attach, append what they used to; the difference is exactly
        // what the assembly reports dropped, so an edge is dropped or appended, never lost.
        let none = std::collections::BTreeSet::new();
        let mut upto = case.clone();
        let mut upto_flags = cfg.flags.clone();
        upto_flags.kl_fixture = false;
        upto_flags.kl_half_rigid = false;
        pipeline::build_solve_model(
            &mut upto,
            &upto_flags,
            &mut pipeline::AssemblyState::default(),
        )
        .expect("assembles");
        let mut plain = upto.model;
        let fixture = klmod::add_kl_fixture(
            &mut plain,
            &case.pos_built,
            &case.pairs,
            &case.kissing_loops,
            &case.segments,
            klmod::KL_FIXTURE_K,
            1.0,
            klmod::KL_FIXTURE_TERMINAL_BP,
            cfg.flags.kl_release_flank,
            &none,
        );
        let half = klmod::add_kl_half_rigid(
            &mut plain,
            &case.pos_built,
            &case.pairs,
            &case.kissing_loops,
            cfg.flags.kl_half_k,
            rnatwine_core::units::KL_TARGET_NM,
            cfg.flags.kl_half_all,
            cfg.flags.kl_release_flank,
            &none,
        );
        // On a design whose every loop has both stems and all six flanks caged, the motif
        // and flank cages already hold every pair the fixture and half-rigid braces would
        // brace, so the ungoverned builders append nothing; the invariant below still holds.
        let fully_caged = case.cage.n_flank_sites == 6 * case.cage.n_caged();
        assert!(
            fully_caged || (fixture.n_edges > 0 && half.n_edges > 0),
            "{name}: the legacy braces are not empty"
        );

        let mut state = pipeline::AssemblyState::default();
        pipeline::build_solve_model(&mut case, &cfg.flags, &mut state).expect("assembles");
        let dropped = &case.cage.legacy_dropped;
        assert_eq!(
            state.n_kl_fixture + dropped.get("kl_fixture").copied().unwrap_or(0),
            fixture.n_edges,
            "{name}: fixture edges appended + dropped"
        );
        assert_eq!(
            state.n_kl_half + dropped.get("kl_half_rigid").copied().unwrap_or(0),
            half.n_edges,
            "{name}: half-rigid edges appended + dropped"
        );
        assert!(
            case.cage.n_legacy_dropped() > 0 || fixture.n_edges + half.n_edges == 0,
            "{name}: {dropped:?}"
        );

        // No built-rest brace touches a governed site, and no pair is restrained twice
        // except the junction coaxial restraints, which sit on built edges by design.
        let m = &case.model.stretch;
        let mut seen = std::collections::HashSet::new();
        for i in 0..m.len() {
            let (u, v) = m.edges[i];
            if is_legacy_brace(m.k_edge[i]) {
                assert!(
                    !(case.cage.governs(u) || case.cage.governs(v)),
                    "{name}: brace ({u}, {v}) k {} on a governed site",
                    m.k_edge[i]
                );
            }
            let jnc = (m.k_edge[i] - rnatwine_core::solve::junction::COAXIAL_K_SEP).abs() < 1e-9;
            assert!(
                seen.insert((u.min(v), u.max(v))) || jnc,
                "{name}: duplicate edge ({u}, {v}) k {}",
                m.k_edge[i]
            );
        }

        // The legacy template governs nothing and drops nothing.
        let mut legacy = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::legacy_python())
            .expect("the coarse template builds");
        assert!(legacy.cage.governed.is_empty(), "{name}");
        assert_eq!(legacy.cage.n_covalent_skipped, 0, "{name}");
        let mut st = pipeline::AssemblyState::default();
        pipeline::build_solve_model(
            &mut legacy,
            &rnatwine_core::config::Flags::legacy_python(),
            &mut st,
        )
        .expect("assembles");
        assert!(legacy.cage.legacy_dropped.is_empty(), "{name}: {:?}", legacy.cage.legacy_dropped);
    }
    if seen_designs == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("motif-first brace precedence"));
    }
}

/// The flank cage on a real design: the six flanks of every loop are found, governed and
/// caged; the covalent step from the second 5' flank into the first loop nucleotide is
/// rested on the motif distance and RELAXES there, not to the helical 0.51 nm; and the
/// legacy path builds without any of it.
#[test]
fn the_flank_cage_holds_the_step_into_the_loop_at_the_deposit_length() {
    use rnatwine_core::config::Flags;
    let cfg = Config::load(concat!(env!("CARGO_MANIFEST_DIR"), "/../configs/adopted.toml"))
        .expect("configs/adopted.toml loads");
    let mut seen = 0usize;
    for name in ["3HT", "origami_base"] {
        let Some(d) = common::optional_design(name) else { continue };
        seen += 1;
        let mut case = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::new()).expect("builds");
        let refs = case.kl_motif.as_ref().expect("motif refs");
        assert_eq!(refs.flanks.len(), case.cage.n_caged(), "{name}");
        for f in &refs.flanks {
            assert_eq!(f.skipped, None, "{name} {}: {f:?}", f.key);
            assert_eq!(f.n_flank_sites, 6, "{name} {}", f.key);
            assert_eq!(f.n_edges, 325 - 190 - 10, "{name} {}", f.key);
            assert_eq!(f.covalent_rested.len(), 24, "{name} {}", f.key);
            assert_eq!(f.bends_rested.len(), 22, "{name} {}", f.key);
            for &n in f.sites.iter().flatten() {
                assert!(case.cage.governs(n), "{name}: site {n} governed");
            }
        }
        assert_eq!(case.cage.n_flank_sites, 6 * case.cage.n_caged());
        assert_eq!(case.cage.n_covalent_rested, 24 * case.cage.n_caged());
        // The long steps, on the model at their motif rest before any solve.
        let long: Vec<(usize, usize, f64)> = refs
            .flanks
            .iter()
            .flat_map(|f| f.covalent_rested.iter().copied())
            .filter(|&(_, _, r)| r > 0.65)
            .collect();
        assert_eq!(long.len(), 2 * case.cage.n_caged(), "{name}: two long steps per loop");
        let model_rest = |case: &rnatwine_core::model::RelaxationCase, u: usize, v: usize| {
            let k = case
                .model
                .stretch
                .edges
                .iter()
                .position(|&(a, b)| (a.min(b), a.max(b)) == (u.min(v), u.max(v)))
                .expect("the backbone edge");
            case.model.stretch.rest_len[k]
        };
        for &(u, v, r) in &long {
            assert!((model_rest(&case, u, v) - r).abs() < 1e-12, "{name}: {u}-{v}");
            assert!(case.cage.motif_rested.contains(&(u.min(v), u.max(v))));
        }

        // Relax under the adopted flags: the long steps end near the deposit length.
        let mut st = pipeline::AssemblyState::default();
        let out = pipeline::fold_plain(&mut case, &cfg.flags, &mut st, None).expect("fold");
        for &(u, v, r) in &long {
            let l = out.pos.dist(u, v);
            assert!((l - r).abs() < 0.03, "{name}: step {u}-{v} relaxed to {l} nm, motif {r}");
            assert!(l > 0.66, "{name}: step {u}-{v} pulled back towards the helical rest: {l}");
        }
        // And the report counts no covalent step outside its band.
        let r = check(&case, &out.relax, None, CheckOptions::default());
        assert_eq!(r.covalent_outside_relaxed, 0, "{name}");

        // Legacy: no flank report, nothing governed, the same case as before this cage.
        let legacy = build_case(&d.dat, &d.forces, &d.txt, &CaseOptions::legacy_python())
            .expect("the coarse template builds");
        assert!(legacy.kl_motif.as_ref().is_none_or(|r| r.flanks.is_empty()), "{name}");
        assert_eq!(legacy.cage.n_flank_sites, 0);
        assert_eq!(legacy.cage.n_covalent_rested, 0);
        assert!(legacy.cage.motif_rested.is_empty());
        assert!(!Flags::legacy_python().kl_flank_motif);
        // The motif without the flank flag: weld cage on, flanks off, nothing rested.
        let opts = CaseOptions { kl_flank_motif: false, ..CaseOptions::new() };
        let bare = build_case(&d.dat, &d.forces, &d.txt, &opts).expect("builds");
        assert!(bare.kl_motif.as_ref().is_some_and(|r| r.flanks.is_empty()));
        assert_eq!(bare.cage.n_covalent_rested, 0);
        for &(u, v, r) in &long {
            let built = bare.pos_built.dist(u, v);
            assert!((model_rest(&bare, u, v) - built).abs() < 1e-9, "{name}: built rest kept");
            assert!((built - r).abs() > 0.05, "{name}: the built step differs from the motif's");
        }
    }
    if seen == 0 {
        eprintln!("{}", rnatwine_core::registry::skip_notice("the flank cage on a design"));
    }
}
