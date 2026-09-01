//! Loading a design and running the adopted fold, producing a [`Scene`].
//!
//! One entry point, [`load_and_solve`], so the app, the headless renderer and
//! the benchmark all go through the same path. Design inputs are resolved
//! through [`rnatwine_core::registry`] from `RNATWINE_DESIGNS`; this crate
//! ships none and names none. The pipeline is exactly the
//! adopted one: `build_case` -> `build_solve_model` under `Flags::adopted()` ->
//! `fold_plain` -> `report::check`. Nothing here reimplements physics; it is
//! plumbing plus the one extra `energy_gradient_full` call the strain map needs.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState};
use rnatwine_core::registry::Registry;

use crate::scene::{build_scene, Scene};

/// The design registry this process is running against, or `None`.
///
/// Re-exported so a caller that already depends on this crate does not also
/// have to name `rnatwine_core::registry`. See that module for what
/// `RNATWINE_DESIGNS` accepts and why no design data ships in this repository.
#[must_use]
pub fn registry() -> Option<&'static Registry> {
    rnatwine_core::registry::from_env()
}

/// Every design name `RNATWINE_DESIGNS` resolves to, sorted; empty when none.
///
/// This is where a fixture list comes from now. Until Phase 11 the crate
/// carried two `const [&str; N]` arrays naming the maintainers' own designs and
/// their nucleotide counts, and `repo_root()` pointed at a `fixtures/` folder
/// those designs had been vendored into. Both are gone: the exports are
/// research objects that are not distributable, and a name list is disclosure
/// on its own — it says what a group is building and how big it is. The list is
/// discovered at runtime instead, so this crate names no design.
#[must_use]
pub fn names() -> Vec<String> {
    registry().map_or_else(Vec::new, |r| {
        r.names().into_iter().map(str::to_string).collect()
    })
}

/// The `.dat`, forces `.txt`, structure `.txt` and optional reference pair for a
/// named design.
///
/// `None` when no registry is configured or it holds no design of that name —
/// the caller says so and skips. It is never a panic: a checkout with no design
/// data is the normal case for anyone who is not the author of the designs.
///
/// The reference pair, when there is one, comes from the registry's own
/// `[references]` table rather than from a mapping in this file. Which sibling
/// supplies a design's undeformed reference is a property of the design set and
/// travels with it; see [`rnatwine_core::registry`].
#[must_use]
pub fn paths(name: &str) -> Option<(PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>)> {
    let r = registry()?;
    let d = r.get(name)?;
    let (dat, forces, txt) = d.triple();
    Some((dat, forces, txt, r.reference_for(name)))
}

/// The message a caller prints when it has to skip for want of design inputs.
#[must_use]
pub fn skip_notice(what: &str) -> String {
    rnatwine_core::registry::skip_notice(what)
}

/// Recover undeclared bulged kissing loops from the design's dot-paren.
///
/// # Why the renderer needs this
///
/// `Nanopore_8H_bKL` declares 21 KLs in its pseudoknot dict and **all 21 are
/// declared** — so a "which case KLs are missing from the dict" difference finds
/// nothing, which is what an earlier version of this function computed and it
/// reported 0 bKLs. The seven bKLs are the other way round: they are pseudoknot
/// helices *in the structure string* that no dict entry covers. Their 42 base
/// pairs reach `case.pairs` and `case.edges` as ordinary base pairs and are
/// restrained as such, so without this recovery they render as 42 of the
/// design's ~1015 identical grey rungs and cannot be found by eye.
///
/// The detector is structural (one half stem-flanked, the other not), which
/// PORT_LOG records as the robust test; the geometric quantities it returns are
/// carried through for display as corroboration, not as the criterion.
///
/// Returns an empty vector when the structure line is absent or unparseable —
/// five of the six fixtures legitimately have no bKLs, so an empty result is the
/// normal case and must not be an error.
#[must_use]
pub fn detect_bkl_units(
    txt: &Path,
    case: &rnatwine_core::model::RelaxationCase,
) -> Vec<crate::scene::BklUnit> {
    let Ok(pk) = rnatwine_core::io::pyfurnace_pk::read_pseudoknots(txt) else {
        return Vec::new();
    };
    let Some(structure) = pk.structure.as_deref() else {
        return Vec::new();
    };
    // Coordinates supplied so `mean_pair_ang` and `rise_asymmetry_ang` are
    // populated: the display states them, and PORT_LOG's separation (0.00 A
    // asymmetry on standard KLs, 0.51 A on the nanopore's bKLs) is the number a
    // reader checks the classification against.
    rnatwine_core::io::pyfurnace_pk::detect_bkls(
        structure,
        &pk.kissing_loops,
        MIN_BKL_BP,
        Some(&case.pos_built),
    )
    .into_iter()
    .filter(|e| !e.declared)
    .map(|e| crate::scene::BklUnit {
        pairs: e
            .helix
            .pairs
            .iter()
            .map(|&(a, b)| (a as u32, b as u32))
            .collect(),
        mean_pair_ang: e.mean_pair_ang,
        rise_asymmetry_ang: e.rise_asymmetry_ang,
    })
    .collect()
}

/// Minimum base pairs for a pseudoknot helix to count as a bKL candidate.
/// PORT_LOG's bKL census used 4, and the nanopore's seven are 6 bp each.
pub const MIN_BKL_BP: usize = 4;

/// What [`load_and_solve`] returns beyond the scene.
pub struct Loaded {
    /// The renderable scene.
    pub scene: Scene,
    /// Wall time for `build_case`, seconds.
    pub build_s: f64,
    /// Wall time for the fold, seconds.
    pub solve_s: f64,
}

/// Build, fold and assess a design by name.
///
/// # Errors
/// Propagates from `build_case`, the assembly and the relaxation.
pub fn load_and_solve(name: &str) -> Result<Loaded> {
    let (dat, forces, txt, refs) =
        paths(name).with_context(|| skip_notice(&format!("loading {name}")))?;
    load_and_solve_paths(name, &dat, &forces, &txt, refs)
}

/// As [`load_and_solve`], with explicit paths.
///
/// # Errors
/// Propagates from the pipeline.
pub fn load_and_solve_paths(
    name: &str,
    dat: &Path,
    forces: &Path,
    txt: &Path,
    refs: Option<(PathBuf, PathBuf)>,
) -> Result<Loaded> {
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = refs {
        opts = opts.with_reference(rd, rt);
    }

    let t0 = std::time::Instant::now();
    let mut case =
        build_case(dat, forces, txt, &opts).with_context(|| format!("build_case({name})"))?;
    let build_s = t0.elapsed().as_secs_f64();

    let bkls = detect_bkl_units(txt, &case);

    let t1 = std::time::Instant::now();
    let mut state = AssemblyState::default();
    let out = pipeline::fold_plain(&mut case, &Flags::adopted(), &mut state)
        .with_context(|| format!("fold_plain({name})"))?;
    let solve_s = t1.elapsed().as_secs_f64();

    let report = check(&case, &out.relax, None, CheckOptions::default());

    // One evaluation supplies both the total and the split, so the strain map
    // and the energy it is captioned with cannot come from different geometries.
    let eg = case.model.energy_gradient_full(&out.pos, true, false);
    let per_vertex = eg.per_vertex.clone().unwrap_or_default();

    let scene = build_scene(
        name,
        &case,
        &out.pos,
        &report,
        eg.energy,
        &per_vertex,
        &bkls,
    );
    Ok(Loaded {
        scene,
        build_s,
        solve_s,
    })
}

/// Build a design and return the scene at the BUILT geometry, without folding.
///
/// Used by the app to show something immediately after a file is opened, and by
/// the benchmark, which measures rendering rather than solving and has no reason
/// to pay for a fold on the five large designs.
///
/// # Errors
/// Propagates from `build_case` and the assembly.
pub fn load_built_only(name: &str) -> Result<Loaded> {
    let (dat, forces, txt, refs) =
        paths(name).with_context(|| skip_notice(&format!("loading {name}")))?;
    let mut opts = CaseOptions::new();
    if let Some((rd, rt)) = refs {
        opts = opts.with_reference(rd, rt);
    }
    let t0 = std::time::Instant::now();
    let mut case =
        build_case(&dat, &forces, &txt, &opts).with_context(|| format!("build_case({name})"))?;
    let mut state = AssemblyState::default();
    pipeline::build_solve_model(&mut case, &Flags::adopted(), &mut state)
        .with_context(|| format!("build_solve_model({name})"))?;
    let build_s = t0.elapsed().as_secs_f64();

    // A synthetic "relax result" at the built geometry: zero iterations, the
    // built energy. `check` is honest about this — RMSD comes out 0 and every
    // metric describes the built structure, which is what the caller asked for.
    let pos = case.pos_built.clone();
    let eg = case.model.energy_gradient_full(&pos, true, false);
    let relax = rnatwine_core::solve::elastic::RelaxResult {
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
        per_vertex_energy: eg.per_vertex.clone(),
    };
    let report = check(&case, &relax, None, CheckOptions::default());
    let scene = build_scene(
        name,
        &case,
        &pos,
        &report,
        eg.energy,
        &eg.per_vertex.clone().unwrap_or_default(),
        &[],
    );
    Ok(Loaded {
        scene,
        build_s,
        solve_s: 0.0,
    })
}
