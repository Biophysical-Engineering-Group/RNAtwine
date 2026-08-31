//! Loading a design and running the adopted fold, producing a [`Scene`].
//!
//! One entry point, [`load_and_solve`], so the app, the headless renderer and
//! the benchmark all go through the same path. The pipeline is exactly the
//! adopted one: `build_case` -> `build_solve_model` under `Flags::adopted()` ->
//! `fold_plain` -> `report::check`. Nothing here reimplements physics; it is
//! plumbing plus the one extra `energy_gradient_full` call the strain map needs.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_core::pipeline::{self, AssemblyState};

use crate::scene::{build_scene, Scene};

/// The six parity fixtures, in the order the port's tables use.
pub const FIXTURES: [&str; 6] = [
    "origami_base",
    "origami_plus2",
    "3HT",
    "5HTA",
    "6HBC_prog",
    "Nanopore_8H_bKL",
];

/// Larger designs, for frame-time measurement. The last is the largest in the
/// registry at 2960 nt and is the renderer brief's performance target.
pub const LARGE: [&str; 5] = [
    "5HTB_3X",
    "Box_straight_lids",
    "Box_straight_flexible_lids",
    "multilayer_interlinked",
    "interlinked_longer_stem_ss_assembly",
];

/// The vendored fixture root: the `RNAtwine/` and `Pyfurnace_revised/` design
/// data that the parity tests and `FIXTURES` read.
///
/// This is `<repo>/fixtures`. Before Phase 10 it was `../..` from the crate
/// manifest — the parent of the Rust tree — because the port was developed inside
/// a larger working directory that also held the Python implementation and the
/// design registry. That made the test suite unrunnable from a clone: `cargo test`
/// in a fresh checkout found no designs and the parity tests silently SKIPPED.
/// The subset the tests actually read (`.dat`, `.txt`, `_forces.txt` per design,
/// plus `RNAtwine/configs/*.toml`) is now vendored into the repo, 4.9 MB, and
/// every helper resolves here.
#[must_use]
pub fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("fixtures")
}

/// The `.dat`, forces `.txt`, structure `.txt` and optional reference pair for a
/// named design.
///
/// The reference assignment reproduces `examples/fold_report.rs` exactly: the
/// two small fixtures reference `origami_base`, 5HTA and 6HBC_prog reference
/// 3HT, and the rest have none. Diverging from that would change the KL template
/// and therefore the physics.
#[must_use]
pub fn paths(name: &str) -> (PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>) {
    let r = repo_root();
    let small = r.join("RNAtwine").join("tests").join("data");
    let reg = r.join("Pyfurnace_revised");
    let stem = match name {
        "origami_base" | "origami_plus2" => small.join(name),
        _ => reg.join(name).join(name),
    };
    let base = small.join("origami_base");
    let three = reg.join("3HT").join("3HT");
    let refs = match name {
        "origami_base" | "origami_plus2" => {
            Some((base.with_extension("dat"), base.with_extension("txt")))
        }
        "5HTA" | "6HBC_prog" => Some((three.with_extension("dat"), three.with_extension("txt"))),
        _ => None,
    };
    (
        stem.with_extension("dat"),
        stem.with_file_name(format!("{name}_forces.txt")),
        stem.with_extension("txt"),
        refs,
    )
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
    let (dat, forces, txt, refs) = paths(name);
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
    let (dat, forces, txt, refs) = paths(name);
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
