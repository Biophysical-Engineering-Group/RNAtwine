//! Loads a design and runs the adopted fold, producing a [`Scene`].
//!
//! One entry point, [`load_and_solve`], so the app, the headless renderer and
//! the benchmark all go through the same path. Design inputs are resolved
//! through [`rnatwine_core::registry`] from `RNATWINE_DESIGNS`; this crate
//! ships none and names none.
//!
//! Long-form notes: docs/registry.md

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rnatwine_core::analysis::report::{check, CheckOptions};
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::build_case;
use rnatwine_core::pipeline::{self, AssemblyState};
use rnatwine_core::registry::Registry;

use crate::scene::{build_scene, Scene};

/// The design registry this process is running against, or `None`.
///
/// Re-exported so callers need not also depend on `rnatwine_core::registry`.
#[must_use]
pub fn registry() -> Option<&'static Registry> {
    rnatwine_core::registry::from_env()
}

/// Every design name `RNATWINE_DESIGNS` resolves to, sorted; empty when none.
#[must_use]
pub fn names() -> Vec<String> {
    registry().map_or_else(Vec::new, |r| r.names().into_iter().map(str::to_string).collect())
}

/// A registered design's `.dat`, forces `.txt`, structure `.txt` and optional reference pair.
pub type RegistryPaths = (PathBuf, PathBuf, PathBuf, Option<(PathBuf, PathBuf)>);

/// The `.dat`, forces `.txt`, structure `.txt` and optional reference pair for a named design.
///
/// Returns `None` when unconfigured or unknown — the caller should skip, not panic.
#[must_use]
pub fn paths(name: &str) -> Option<RegistryPaths> {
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
/// Classification is structural, not geometric; an empty result (absent/unparseable structure) is normal, not an error.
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
    // populated for display alongside the classification.
    rnatwine_core::io::pyfurnace_pk::detect_bkls(
        structure,
        &pk.kissing_loops,
        MIN_BKL_BP,
        Some(&case.pos_built),
    )
    .into_iter()
    .filter(|e| !e.declared)
    .map(|e| crate::scene::BklUnit {
        pairs: e.helix.pairs.iter().map(|&(a, b)| (a as u32, b as u32)).collect(),
        mean_pair_ang: e.mean_pair_ang,
        rise_asymmetry_ang: e.rise_asymmetry_ang,
    })
    .collect()
}

/// Minimum base pairs for a pseudoknot helix to count as a bKL candidate.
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

/// Build, fold and assess a design by name, under [`Flags::adopted`].
///
/// Propagates errors from build, assembly and relaxation.
pub fn load_and_solve(name: &str) -> Result<Loaded> {
    load_and_solve_flags(name, &Flags::adopted())
}

/// As [`load_and_solve`], under an explicit flag set.
///
/// Propagates errors from build, assembly and relaxation.
pub fn load_and_solve_flags(name: &str, flags: &Flags) -> Result<Loaded> {
    let (dat, forces, txt, refs) =
        paths(name).with_context(|| skip_notice(&format!("loading {name}")))?;
    load_and_solve_paths(name, &dat, &forces, &txt, refs, flags)
}

/// As [`load_and_solve_flags`], with explicit paths.
///
/// Propagates pipeline errors.
pub fn load_and_solve_paths(
    name: &str,
    dat: &Path,
    forces: &Path,
    txt: &Path,
    refs: Option<(PathBuf, PathBuf)>,
    flags: &Flags,
) -> Result<Loaded> {
    // The one build-options constructor every solve uses, so the viewer builds the case
    // the solver does.
    let files = crate::session::DesignFiles::discover(dat)?;
    let opts = crate::session::build_options(&files, flags, refs.as_ref(), None)?;

    let t0 = std::time::Instant::now();
    let mut case =
        build_case(dat, forces, txt, &opts).with_context(|| format!("build_case({name})"))?;
    let build_s = t0.elapsed().as_secs_f64();

    let bkls = detect_bkl_units(txt, &case);

    let t1 = std::time::Instant::now();
    let mut state = AssemblyState::default();
    let out = pipeline::fold_plain(&mut case, flags, &mut state, None)
        .with_context(|| format!("fold_plain({name})"))?;
    let solve_s = t1.elapsed().as_secs_f64();

    let report = check(
        &case,
        &out.relax,
        None,
        CheckOptions { curvature_scale: flags.curvature_scale, ..CheckOptions::default() },
    );

    // One evaluation supplies both the total and the split, so the strain map
    // and the energy it is captioned with come from the same geometry.
    let eg = case.model.energy_gradient_full(&out.pos, true, false);
    let per_vertex = eg.per_vertex.clone().unwrap_or_default();

    let scene = build_scene(name, &case, &out.pos, &report, eg.energy, &per_vertex, &bkls);
    Ok(Loaded { scene, build_s, solve_s })
}

/// Build a design and return the scene at the BUILT geometry, without folding.
///
/// Propagates errors from build and assembly.
pub fn load_built_only(name: &str) -> Result<Loaded> {
    let (dat, _, _, refs) = paths(name).with_context(|| skip_notice(&format!("loading {name}")))?;
    let files = crate::session::DesignFiles::discover(&dat)?;
    load_built_files(&files, &Flags::adopted(), refs.as_ref())
}

/// The assembly `spec` of `files`' design as a scene at `pos` (every copy, assembled order,
/// nm), or at the placed drawing when `pos` is `None`, with the positions it is drawn at. The
/// copies are placed from the drawn tile as an assembled relax builds them (a lattice that asks
/// for its staged template solves that one copy first).
///
/// # Errors
/// When the design or the assembly does not build, or `pos` has another nucleotide count.
pub fn assembled_scene_at(
    files: &crate::session::DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &rnatwine_core::model::assembly::AssemblySpec,
    pos: Option<&rnatwine_core::geom::Positions>,
) -> Result<(Loaded, rnatwine_core::geom::Positions)> {
    let t0 = std::time::Instant::now();
    let inputs =
        rnatwine_core::model::build::CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
    let mut opts = crate::session::build_options(files, flags, reference, Some(spec))?;
    opts.junction_pivots = spec.pivots.clone();
    let staged = crate::session::staged_template(files, flags, reference, spec)?;
    let copy_inputs = crate::session::read_copy_designs(spec)?;
    let mut popts = crate::session::placement_options(flags);
    popts.lattice_template = staged.as_ref().map(|b| &b.pos);
    popts.copy_designs = &copy_inputs;
    let case = rnatwine_core::model::build::build_case_assembled(&inputs, spec, &opts, popts)
        .with_context(|| format!("build_case_assembled({})", files.name))?;
    let at = pos.cloned().unwrap_or_else(|| case.pos_built.clone());
    if at.len() != case.n_nt() {
        anyhow::bail!(
            "{} x{}: {} positions for {} nucleotides",
            files.name,
            spec.copies,
            at.len(),
            case.n_nt()
        );
    }
    let scene = scene_at(&files.name, &case, flags, &at)?;
    Ok((Loaded { scene, build_s: t0.elapsed().as_secs_f64(), solve_s: 0.0 }, at))
}

/// `case` drawn at `pos` as a start: the solve model built on a copy of the case, `pos` also
/// the reference ([`crate::scene::Scene::pos_built`]) a live iterate is superposed on, so
/// displacement reads from it. How a running assembly is drawn before its first iterate.
///
/// # Errors
/// Propagates the model build.
pub fn scene_at(
    name: &str,
    case: &rnatwine_core::model::RelaxationCase,
    flags: &Flags,
    pos: &rnatwine_core::geom::Positions,
) -> Result<crate::scene::Scene> {
    let mut case = case.clone();
    let mut state = AssemblyState::default();
    pipeline::build_solve_model(&mut case, flags, &mut state)
        .with_context(|| format!("build_solve_model({name})"))?;
    let eg = case.model.energy_gradient_full(pos, true, false);
    let relax = rnatwine_core::solve::elastic::RelaxResult {
        ok: true,
        pos: pos.clone(),
        energy: eg.energy,
        energy0: eg.energy,
        grad_norm: eg.grad_inf(),
        grad_norm0: eg.grad_inf(),
        n_iter: 0,
        n_fev: 1,
        message: "the start of a running fold, not relaxed",
        termination: rnatwine_core::model::Termination::Converged,
        stalled: false,
        per_vertex_energy: eg.per_vertex.clone(),
    };
    let report = check(
        &case,
        &relax,
        None,
        CheckOptions { curvature_scale: flags.curvature_scale, ..CheckOptions::default() },
    );
    let mut scene = build_scene(
        name,
        &case,
        pos,
        &report,
        eg.energy,
        &eg.per_vertex.clone().unwrap_or_default(),
        &[],
    );
    scene.rebase_on_drawn();
    Ok(scene)
}

/// A design's scene at its BUILT geometry - the layout engine's drawing, not relaxed -
/// built under `flags` and the design's loop roles, as a solve would build it.
///
/// Propagates errors from the build.
pub fn load_built_files(
    files: &crate::session::DesignFiles,
    flags: &Flags,
    refs: Option<&(PathBuf, PathBuf)>,
) -> Result<Loaded> {
    load_built_with_positions(files, flags, refs).map(|(l, _)| l)
}

/// [`load_built_files`], also returning the drawn coordinates in the solver's own frame
/// (nm), which a relax's start geometry is given in; the scene's are in its viewing frame.
///
/// # Errors
/// As [`load_built_files`].
pub fn load_built_with_positions(
    files: &crate::session::DesignFiles,
    flags: &Flags,
    refs: Option<&(PathBuf, PathBuf)>,
) -> Result<(Loaded, rnatwine_core::geom::Positions)> {
    let name = files.name.as_str();
    let opts = crate::session::build_options(files, flags, refs, None)?;
    let t0 = std::time::Instant::now();
    let mut case = build_case(&files.dat, &files.forces, &files.txt, &opts)
        .with_context(|| format!("build_case({name})"))?;
    let mut state = AssemblyState::default();
    pipeline::build_solve_model(&mut case, flags, &mut state)
        .with_context(|| format!("build_solve_model({name})"))?;
    let build_s = t0.elapsed().as_secs_f64();

    // Synthetic "relax result" at built geometry: zero iterations, RMSD 0.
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
        // Not a minimiser exit, so not a stall either.
        stalled: false,
        per_vertex_energy: eg.per_vertex.clone(),
    };
    let report = check(
        &case,
        &relax,
        None,
        CheckOptions { curvature_scale: flags.curvature_scale, ..CheckOptions::default() },
    );
    let scene = build_scene(
        name,
        &case,
        &pos,
        &report,
        eg.energy,
        &eg.per_vertex.clone().unwrap_or_default(),
        &[],
    );
    Ok((Loaded { scene, build_s, solve_s: 0.0 }, case.pos_built))
}
