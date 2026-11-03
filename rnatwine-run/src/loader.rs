//! Loads a design and builds its [`Scene`]: at the built geometry, or at given positions.
//!
//! Design inputs are resolved through [`rnatwine_core::registry`] from `RNATWINE_DESIGNS`;
//! this crate ships none and names none.
//!
//! Long-form notes: docs/registry.md

use std::path::PathBuf;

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

/// A loaded scene and the wall times of its build and its fold (zero when it was not folded).
pub struct Loaded {
    /// The renderable scene.
    pub scene: Scene,
    /// Wall time for `build_case`, seconds.
    pub build_s: f64,
    /// Wall time for the fold, seconds.
    pub solve_s: f64,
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
        precond: None,
    };
    let report = check(&case, &relax, None, CheckOptions::default());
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
        precond: None,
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
    Ok((Loaded { scene, build_s, solve_s: 0.0 }, case.pos_built))
}
