//! Opening files and keeping runs: what a picked file opens as, a run restored from its run
//! file without solving, whether two runs share one case, and the names runs are saved under.
//!
//! A file is read by its extension, matched without regard to case, and the files beside it: a
//! `.dat` with its `.txt` is a design, one with only its `.top` an oxRNA configuration. A run is
//! restored by building its case as a score does and measuring it at its coordinates.
//!
//! Long-form notes: docs/app.md

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rnatwine_core::config::Flags;
use rnatwine_core::model::assembly::AssemblySpec;
use rnatwine_core::model::Termination;

use crate::import::Input;
use crate::runfile::RunFile;
use crate::session::{DesignFiles, Solved};

/// What a picked file opens as.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Opens {
    /// A design: any one of its files; [`DesignFiles::discover`] finds the rest.
    Design(PathBuf),
    /// A pyFuRNAce design, opened through its export or drawn through pyFuRNAce.
    Pyfurnace(PathBuf),
    /// A structure or an oxRNA configuration, imported as a design.
    Import(Input),
    /// A saved run, restored from its record ([`restore`]).
    Run(PathBuf),
}

/// One kind of file the app reads, for a file dialog's filter and the list under its button.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Format {
    pub what: &'static str,
    pub extensions: &'static [&'static str],
    /// What else it needs, or what is done with it.
    pub note: &'static str,
}

/// Every kind of file the app reads, in the order the list shows them.
pub const FORMATS: [Format; 5] = [
    Format { what: "Design", extensions: &["dat", "txt", "top"], note: "any of its files" },
    Format { what: "pyFuRNAce design", extensions: &["json"], note: "" },
    Format { what: "Structure", extensions: &["pdb", "cif", "mmcif", "ent"], note: "imported" },
    Format {
        what: "oxRNA configuration",
        extensions: &["dat", "oxdna"],
        note: "with its .top; imported",
    },
    Format { what: "RNAtwine run", extensions: &["rtrun"], note: "restored, not solved again" },
];

/// Every extension of [`FORMATS`], once each, in order.
#[must_use]
pub fn extensions() -> Vec<&'static str> {
    let mut all: Vec<&'static str> = Vec::new();
    for e in FORMATS.iter().flat_map(|f| f.extensions) {
        if !all.contains(e) {
            all.push(e);
        }
    }
    all
}

/// What `path` opens as, `is_file` saying which files are beside it.
///
/// # Errors
/// When the extension is none the app reads, or a `.dat`, `.top` or `.oxdna` lacks the file
/// that says what it is.
pub fn classify(path: &Path, is_file: impl Fn(&Path) -> bool) -> Result<Opens> {
    let ext =
        path.extension().map(|e| e.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let beside = |e: &str| path.with_extension(e);
    let oxrna = |dat: PathBuf, top: PathBuf| Opens::Import(Input::Oxrna { top, dat });
    Ok(match ext.as_str() {
        "rtrun" => Opens::Run(path.to_path_buf()),
        "json" => Opens::Pyfurnace(path.to_path_buf()),
        "pdb" | "cif" | "mmcif" | "ent" => Opens::Import(Input::Structure(path.to_path_buf())),
        "txt" => Opens::Design(path.to_path_buf()),
        "dat" if is_file(&beside("txt")) => Opens::Design(path.to_path_buf()),
        "dat" | "oxdna" if is_file(&beside("top")) => oxrna(path.to_path_buf(), beside("top")),
        "dat" => bail!(
            "{name}: neither a design (no .txt of its name beside it) nor an oxRNA \
             configuration (no .top of its name beside it)"
        ),
        "oxdna" => bail!("{name}: an oxRNA configuration needs the .top of its name beside it"),
        "top" if is_file(&beside("dat")) && is_file(&beside("txt")) => {
            Opens::Design(path.to_path_buf())
        }
        "top" if is_file(&beside("dat")) => oxrna(beside("dat"), path.to_path_buf()),
        "top" => bail!("{name}: no .dat of its name beside it"),
        _ => {
            let all: Vec<String> = extensions().iter().map(|e| format!(".{e}")).collect();
            bail!("{name}: not a file RNAtwine reads ({})", all.join(", "))
        }
    })
}

/// The design a run was solved on, with the loop roles it was given.
///
/// # Errors
/// When the design or the reference is no longer where the run was saved from.
fn design_of(run: &RunFile) -> Result<DesignFiles> {
    let mut files = DesignFiles::discover(&run.dat).with_context(|| {
        format!("the design of this run ({}) is no longer where it was saved from", run.design)
    })?;
    files.roles.clone_from(&run.roles);
    for p in run.reference.iter().flat_map(|(d, t)| [d, t]) {
        if !p.is_file() {
            bail!("the run's reference design file {} is no longer there", p.display());
        }
    }
    Ok(files)
}

/// A termination label as a run file stores it; an unknown one reads as `abnormal`.
fn termination_of(label: &str) -> Termination {
    use Termination as T;
    let all =
        [T::Converged, T::IterationCap, T::Settled, T::Stalled, T::Abnormal, T::NewtonConverged];
    all.into_iter().find(|t| t.as_str() == label).unwrap_or(T::Abnormal)
}

/// `run` restored without solving: its case built as a score of it builds one
/// ([`crate::session::score`]: its flags, assembly and junction state, loop roles and reference),
/// its measures and energy taken at its coordinates, and its termination, gradient, iterations
/// and solve time as the file recorded them. The energy is this version's at the coordinates;
/// a file written by another version may record another ([`crate::runfile::Summary::energy`]).
/// Nothing recorded of the schedule (stages, ramp, per-copy reference) is rebuilt.
///
/// # Errors
/// When the design or the reference is no longer where the run was saved from, or no longer
/// builds the run's nucleotides.
pub fn restore(run: &RunFile) -> Result<Solved> {
    let files = design_of(run)?;
    let sc = crate::session::score(
        &files,
        &run.flags,
        run.reference.as_ref(),
        run.assembly.as_ref(),
        &run.pos,
    )
    .context("measuring the run's coordinates on its design as it is now")?;
    let crate::session::ScoredRun { files, mut case, loops, build_s, report, .. } = sc;
    let saved = &run.summary;
    let termination = termination_of(&saved.termination);
    let report = rnatwine_core::analysis::report::RelaxationReport {
        converged: termination == Termination::Converged,
        termination,
        stalled: saved.stalled,
        grad_ratio: saved.grad_ratio,
        grad_inf_pn: if saved.grad_inf_pn.is_finite() {
            saved.grad_inf_pn
        } else {
            report.grad_inf_pn
        },
        n_iter: saved.n_iter,
        ..report
    };
    // One evaluation for the strain map and its energy, as a solve takes them.
    let eg = case.model.energy_gradient_full(&run.pos, true, false);
    let state = rnatwine_core::pipeline::AssemblyState {
        quick_start: run.flags.quick_start,
        ..Default::default()
    };
    Ok(Solved {
        files,
        loops,
        flags: run.flags.clone(),
        case,
        pos: run.pos.clone(),
        report,
        per_vertex: eg.per_vertex.unwrap_or_default(),
        energy: eg.energy,
        build_s,
        solve_s: saved.solve_s,
        state,
        ramp: None,
        duplex_rest: None,
        copy_baseline: None,
        pivots: run.assembly.as_ref().map(|a| a.pivots.clone()).unwrap_or_default(),
        assembly: run.assembly.clone(),
        first_stage: None,
        gate_first: None,
        phase_scheduled: std::collections::BTreeMap::new(),
        kl_break: None,
        ring_starts: None,
        start_at_minimum: run.start_at_minimum.clone(),
        kl_close: None,
    })
}

/// Whether runs `a` and `b` share one case, so one's coordinates may be measured on the
/// other's model: the same design, reference, loop roles and assembly (its joins in any order,
/// its junction state the same), and the same flags but for those that choose only the start.
#[must_use]
pub fn shares_case(a: &RunFile, b: &RunFile) -> bool {
    let start_only = |f: &Flags| Flags {
        quick_start: false,
        assembly_facing_offset_nm: None,
        assembly_belt: false,
        assembly_belt_chord: false,
        assembly_expand: false,
        assembly_bent_start: false,
        ..f.clone()
    };
    let canon = |s: Option<&AssemblySpec>| {
        s.cloned().map(|mut s| {
            s.sort_joins();
            s
        })
    };
    a.dat == b.dat
        && a.reference == b.reference
        && a.roles == b.roles
        && canon(a.assembly.as_ref()) == canon(b.assembly.as_ref())
        && start_only(&a.flags) == start_only(&b.flags)
}

/// A run's file name in a folder of this session's runs.
#[must_use]
pub fn run_file_name(design: &str, id: usize) -> String {
    format!("{design}_run{id}.rtrun")
}

/// `dir/name`, or when `taken` says a file is there, the first `stem_<k>.ext` from k = 2 that is
/// not: a save never replaces a file it was not pointed at.
#[must_use]
pub fn unused_path(dir: &Path, name: &str, taken: impl Fn(&Path) -> bool) -> PathBuf {
    let first = dir.join(name);
    if !taken(&first) {
        return first;
    }
    let (stem, ext) = name.rsplit_once('.').map_or((name, None), |(s, e)| (s, Some(e)));
    (2..)
        .map(|k| match ext {
            Some(e) => dir.join(format!("{stem}_{k}.{e}")),
            None => dir.join(format!("{stem}_{k}")),
        })
        .find(|p| !taken(p))
        .expect("an unbounded range finds a free name")
}

#[cfg(test)]
#[path = "tests/open.rs"]
mod tests;
