//! Fixture resolution shared by the parity tests.
//!
//! Two things can be missing, and they are missing for different reasons:
//!
//! - the **reference dumps** under `tests/refs/`, ~35 MB of floats generated
//!   from the Python implementation. Regenerable with
//!   `./scripts/fetch_references.sh`, and not in the repository.
//! - the **design inputs** — the PyfuRNAce exports the port folds. Not
//!   regenerable and not distributable; they live wherever `RNATWINE_DESIGNS`
//!   points. See [`rnatwine_core::registry`].
//!
//! A checkout that has neither runs the suite green, with every affected test
//! printing a `SKIP:` line. That is deliberate, and the README states the
//! honest asserting-versus-skipping split rather than the flattering pass
//! count.
//!
//! # The all-or-nothing rule
//!
//! What must NOT happen is a *partial* set reading green. So:
//!
//! - The fixture list is **derived from the reference set** — one fixture per
//!   `<name>.json` — rather than written out as a `const`. A `const` list of
//!   the maintainers' design names is disclosure in a public repository, and a
//!   derived list cannot drift from the data it describes.
//! - [`require_design`] **panics** when a registry is configured but does not
//!   hold a fixture the reference set names. Half a registry is a broken
//!   environment, not a reason to skip.

#![allow(dead_code)]

use std::path::{Path, PathBuf};

use rnatwine_core::registry::{self, Registry};

/// Everything `build_case` needs for one design.
pub struct DesignPaths {
    /// Built coordinates.
    pub dat: PathBuf,
    /// The pairing.
    pub forces: PathBuf,
    /// The pseudoknot annotation.
    pub txt: PathBuf,
    /// The undeformed reference pair, when the registry declares one.
    pub reference: Option<(PathBuf, PathBuf)>,
}

/// The fixture names a reference directory carries: one per `<name>.json`.
///
/// Sorted, so a run's fixture order is stable. Empty when the directory is
/// absent, which is the fresh-clone case and means "skip", not "fail".
///
/// `skip` names JSON files in the directory that are not per-fixture dumps
/// (probe sets, SciPy captures), so a reference directory may hold both.
#[must_use]
pub fn fixtures_from_refs(dir: &Path, skip: &[&str]) -> Vec<String> {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return Vec::new();
    };
    let mut v: Vec<String> = rd
        .flatten()
        .filter_map(|e| {
            let n = e.file_name().to_string_lossy().into_owned();
            n.strip_suffix(".json").map(str::to_string)
        })
        .filter(|n| !skip.contains(&n.as_str()))
        .collect();
    v.sort();
    v
}

/// The configured registry, or `None`.
#[must_use]
pub fn designs() -> Option<&'static Registry> {
    registry::from_env()
}

/// Print the standard notice for a test that cannot run without design inputs.
///
/// Returns `true` when the caller should return early, so the call site reads
/// `if common::skip_without_designs("...") { return; }`.
#[must_use]
pub fn skip_without_designs(what: &str) -> bool {
    if designs().is_some() {
        return false;
    }
    eprintln!("{}", registry::skip_notice(what));
    true
}

/// Resolve a fixture the reference set names.
///
/// `None` when no registry is configured at all — the caller has already
/// skipped on the references, and this keeps a bare clone quiet.
///
/// **Panics** when a registry IS configured and does not hold this design: a
/// half-populated registry that quietly folds four of six fixtures and reports
/// green is the failure this exists to prevent.
#[must_use]
pub fn require_design(name: &str) -> Option<DesignPaths> {
    let r = designs()?;
    let d = r.get(name).unwrap_or_else(|| {
        panic!(
            "{} resolves {} design(s) but not {name:?}, which the reference set names. \
             A partially available registry must not read green — point {} at the \
             complete design set, or unset it to skip these tests. Roots scanned: {:?}",
            registry::ENV_DESIGNS,
            r.len(),
            registry::ENV_DESIGNS,
            r.roots,
        )
    });
    let (dat, forces, txt) = d.triple();
    Some(DesignPaths {
        dat,
        forces,
        txt,
        reference: r.reference_for(name),
    })
}

/// As [`require_design`], but for a design NOT named by a reference set — a
/// test that wants some design to exercise a code path with.
#[must_use]
pub fn optional_design(name: &str) -> Option<DesignPaths> {
    let r = designs()?;
    let d = r.get(name)?;
    let (dat, forces, txt) = d.triple();
    Some(DesignPaths {
        dat,
        forces,
        txt,
        reference: r.reference_for(name),
    })
}

/// Every design name in the registry, sorted. Empty when there is no registry.
#[must_use]
pub fn all_names() -> Vec<String> {
    designs().map_or_else(Vec::new, |r| {
        r.names().into_iter().map(str::to_string).collect()
    })
}

/// Every design in the registry, sorted. Empty when there is no registry.
#[must_use]
pub fn all_designs() -> Vec<DesignPaths> {
    all_names()
        .iter()
        .filter_map(|n| optional_design(n))
        .collect()
}
