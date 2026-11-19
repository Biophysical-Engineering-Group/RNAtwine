//! Assemblies made of saved runs: each block a relaxed run, the blocks expanded into one flat
//! assembly and each placed rigidly where the join fit seats it.
//!
//! The flat assembly is built from the drawings as any assembly is, in the junction state the
//! blocks kept, with the junction-state search off; the relaxed blocks supply only the start.
//! A run's flags must agree with the blocks' on what shapes a copy (`clasp_isomer_other`,
//! `kl_family`); any other difference is listed.
//!
//! Long-form notes: docs/assembly.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rnatwine_core::config::{Flags, JunctionStates};
use rnatwine_core::geom::Positions;
use rnatwine_core::model::assembly::AssemblySpec;
use rnatwine_core::model::blocks::{self as core_blocks, BlockConfig, BlockJoin, BlockPlacement};
use rnatwine_core::model::build::CaseInputs;
use rnatwine_core::model::loop_roles::Roles;

use crate::runfile::RunFile;
use crate::session::{self, DesignFiles};

/// Flags whose value is part of what a copy is: a block relaxed under another value starts in
/// a shape the run's model does not describe (a clasp in the other isomer, a join on another
/// motif), so a difference is refused rather than listed.
pub const SHAPING_FLAGS: [&str; 2] = ["clasp_isomer_other", "kl_family"];

/// One block: a saved run, or a finished run held in memory, and how messages name it.
#[derive(Debug, Clone)]
pub struct BlockRun {
    /// The run file's path, or the app's name for the run.
    pub label: String,
    /// The run: its design, flags, `[assembly]` with the kept junction state, given loop roles
    /// and relaxed coordinates (nm).
    pub run: RunFile,
}

impl BlockRun {
    /// Read a saved run.
    ///
    /// # Errors
    /// As [`RunFile::load`].
    pub fn load(path: &Path) -> Result<Self> {
        let run =
            RunFile::load(path).with_context(|| format!("reading block {}", path.display()))?;
        Ok(Self { label: path.display().to_string(), run })
    }

    /// The run's assembly as a block: one copy and no joins for a lone tile.
    #[must_use]
    pub fn assembly(&self) -> AssemblySpec {
        self.run.assembly.clone().unwrap_or_default()
    }
}

/// Every block a config names, in block order; a run file named by several blocks is read once.
///
/// # Errors
/// A run file that does not read.
pub fn load_block_runs(cfg: &BlockConfig) -> Result<Vec<BlockRun>> {
    let mut read: BTreeMap<&Path, BlockRun> = BTreeMap::new();
    let mut out = Vec::new();
    for p in cfg.runs() {
        if !read.contains_key(p) {
            read.insert(p, BlockRun::load(p)?);
        }
        out.push(read[p].clone());
    }
    Ok(out)
}

/// An assembly of blocks, ready to relax: the flat assembly, the flags and loop roles to relax
/// it under, and where it starts.
#[derive(Debug, Clone)]
pub struct BlockStart {
    /// Every block's copies, joins and per-copy designs, the block joins, and the blocks'
    /// junction state. What the run file records.
    pub spec: AssemblySpec,
    /// The run's flags with the junction-state search off.
    pub flags: Flags,
    /// The loop roles the run is given: the caller's own, else the blocks' (which agree).
    pub roles: Option<Roles>,
    /// Every copy where its block was placed, nm, in the assembly's copy order.
    pub start: Positions,
    /// Each block's first copy in `spec`.
    pub first_copy: Vec<usize>,
    /// Each block's fit and each block join's residual at the start.
    pub placement: BlockPlacement,
    /// Nucleotide pairs of different copies within the report's clash distance at the start,
    /// per copy pair, most first (`model::assembly::start_overlap`).
    pub overlap: Vec<((usize, usize), usize)>,
    /// What the expansion did and what differs between the blocks and the run.
    pub notices: Vec<String>,
}

impl BlockStart {
    /// The report's lines: the notices, then the placement.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        self.notices.iter().cloned().chain(self.placement.lines()).collect()
    }
}

/// Whether two paths name one file: compared canonical where both resolve, as given otherwise.
fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(x), Ok(y)) => x == y,
        _ => a == b,
    }
}

/// Expand `blocks` joined by `joins` into one assembly of `files` (the run's design, with the
/// roles the caller gives it) and place each block from the join fit.
///
/// The assembly takes `flags` with the junction-state search off. Its loop roles are
/// `files.roles` when given; otherwise the roles the blocks' runs were given, which must
/// agree. The case is built once here, as the relax builds it, for the join fit's halves and
/// motif rows; nothing is solved.
///
/// # Errors
/// What [`core_blocks::expand`] and [`core_blocks::place_blocks`] refuse; a block whose run
/// differs from `flags` in a flag of [`SHAPING_FLAGS`]; blocks given different loop roles with
/// none given to the run; a design that does not read or build.
pub fn assemble_blocks(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    blocks: &[BlockRun],
    joins: &[BlockJoin],
) -> Result<BlockStart> {
    let mut notices = Vec::new();
    // Each distinct design read once: its keys for the expansion's site check.
    let mut designs: Vec<(PathBuf, Vec<String>)> = Vec::new();
    let mut keys_of = |dat: &Path| -> Result<Vec<String>> {
        if let Some((_, k)) = designs.iter().find(|(p, _)| same_file(p, dat)) {
            return Ok(k.clone());
        }
        let f = DesignFiles::discover(dat)?;
        let inputs = CaseInputs::read(&f.dat, &f.forces, &f.txt)
            .with_context(|| format!("reading the design {}", f.name))?;
        let keys = core_blocks::site_keys(&inputs);
        designs.push((dat.to_path_buf(), keys.clone()));
        Ok(keys)
    };
    let mut core = Vec::with_capacity(blocks.len());
    for b in blocks {
        let own = same_file(&b.run.dat, &files.dat);
        core.push(core_blocks::Block {
            label: b.label.clone(),
            assembly: b.assembly(),
            design: (!own).then(|| b.run.dat.clone()),
            sites: keys_of(&b.run.dat)?,
        });
    }
    // What shapes a copy must agree; anything else that differs is listed.
    let run_table = flags.to_toml_table();
    let mut differ: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (k, b) in blocks.iter().enumerate() {
        let theirs = b.run.flags.to_toml_table();
        for key in SHAPING_FLAGS {
            if theirs.get(key) != run_table.get(key) {
                bail!(
                    "block {k} ({}) was relaxed with {key} = {} and this run has {key} = {}; a \
                     block starts in the shape its run relaxed it to, so relax the assembly \
                     with the blocks' value (--set {key}=...) or relax the block again",
                    b.label,
                    theirs.get(key).map_or_else(|| "(unset)".to_string(), ToString::to_string),
                    run_table.get(key).map_or_else(|| "(unset)".to_string(), ToString::to_string)
                );
            }
        }
        for (key, v) in &run_table {
            if key != "assembly_junction_states" && theirs.get(key) != Some(v) {
                differ.entry(key.clone()).or_default().push(k);
            }
        }
    }
    if !differ.is_empty() {
        let list: Vec<String> =
            differ.iter().map(|(key, ks)| format!("{key} (block(s) {ks:?})")).collect();
        notices.push(format!(
            "blocks relaxed under other flags than this run's: {}; the assembly relaxes under \
             this run's, and those blocks only start it",
            list.join(", ")
        ));
    }
    // Loop roles: the run's own when given, else the blocks' when they agree.
    let roles = match &files.roles {
        Some(r) => {
            if blocks.iter().any(|b| b.run.roles.as_ref().is_some_and(|br| br != r)) {
                notices.push(
                    "loop roles: this run's own; a block's run was given other roles".to_string(),
                );
            }
            Some(r.clone())
        }
        None => {
            let given: Vec<(usize, &Roles)> = blocks
                .iter()
                .enumerate()
                .filter_map(|(k, b)| b.run.roles.as_ref().map(|r| (k, r)))
                .collect();
            if let Some(&(k0, r0)) = given.first() {
                if let Some(&(k, _)) = given.iter().find(|(_, r)| *r != r0) {
                    bail!(
                        "blocks {k0} and {k} were relaxed with different loop roles; give this \
                         run its own ([loops] or --role)"
                    );
                }
                if given.len() < blocks.len() {
                    bail!(
                        "block {k0} was relaxed with loop roles of its own and others were not; \
                         give this run its own ([loops] or --role)"
                    );
                }
                notices.push(format!("loop roles: the blocks' own ({} loop(s))", r0.len()));
                Some(r0.clone())
            } else {
                None
            }
        }
    };
    let expanded = core_blocks::expand(&core, joins).map_err(|e| anyhow::anyhow!("{e}"))?;
    let spec = expanded.spec;
    let mut run_flags = flags.clone();
    if run_flags.assembly_junction_states != JunctionStates::Off {
        notices.push(format!(
            "junction states: the blocks' ({} pivot(s)); the search (assembly_junction_states = \
             {}) is off for an assembly of blocks",
            spec.pivots.len(),
            run_flags.assembly_junction_states.as_str()
        ));
        run_flags.assembly_junction_states = JunctionStates::Off;
    }
    let mut f = files.clone();
    f.roles.clone_from(&roles);
    let case = build_flat(&f, &run_flags, reference, &spec)?;
    let plan = case.assembly.as_ref().context("the blocks built no assembly")?;
    let pos: Vec<&Positions> = blocks.iter().map(|b| &b.run.pos).collect();
    let placement =
        core_blocks::place_blocks(&expanded.first_copy, &plan.layout, &pos, &plan.join_geoms)
            .map_err(|e| anyhow::anyhow!("{e}"))?;
    let overlap = rnatwine_core::model::assembly::start_overlap(
        &placement.start_nm,
        &case.pairs,
        &plan.layout,
        &plan.join_halves,
    );
    notices.push(
        rnatwine_core::model::assembly::start_overlap_line(
            &placement.start_nm,
            &case.pairs,
            &plan.layout,
            &plan.join_halves,
        )
        .replacen("start overlap:", "start overlap (the blocks' start):", 1),
    );
    let described: Vec<String> = blocks
        .iter()
        .zip(&expanded.first_copy)
        .enumerate()
        .map(|(k, (b, &f0))| {
            let n = b.assembly().copies;
            format!("block {k} = copies {f0}..{} ({})", f0 + n - 1, b.label)
        })
        .collect();
    notices.insert(
        0,
        format!(
            "{} block(s), {} copies, {} join(s) ({} between blocks): {}. Every rest is the \
             drawing's; the blocks place only the start",
            blocks.len(),
            spec.copies,
            spec.joins.len(),
            joins.len(),
            described.join("; ")
        ),
    );
    Ok(BlockStart {
        spec,
        flags: run_flags,
        roles,
        start: placement.start_nm.clone(),
        first_copy: expanded.first_copy,
        placement,
        overlap,
        notices,
    })
}

/// The case the relax builds for `spec`, for the join fit it carries.
fn build_flat(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
) -> Result<rnatwine_core::model::RelaxationCase> {
    let mut opts = session::build_options(files, flags, reference, Some(spec))?;
    opts.junction_pivots = spec.pivots.clone();
    let inputs = CaseInputs::read(&files.dat, &files.forces, &files.txt)?;
    let copy_inputs = session::read_copy_designs(spec)?;
    let mut popts = session::placement_options(flags);
    popts.copy_designs = &copy_inputs;
    rnatwine_core::model::build::build_case_assembled(&inputs, spec, &opts, popts)
        .with_context(|| format!("building the assembly of blocks ({})", files.name))
}

/// [`assemble_blocks`] for a config given as blocks: its runs read, then expanded and placed.
///
/// # Errors
/// As [`load_block_runs`] and [`assemble_blocks`].
pub fn assemble_config(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    cfg: &BlockConfig,
) -> Result<BlockStart> {
    let runs = load_block_runs(cfg)?;
    assemble_blocks(files, flags, reference, &runs, &cfg.joins)
}

#[cfg(test)]
#[path = "tests/blocks.rs"]
mod tests;
