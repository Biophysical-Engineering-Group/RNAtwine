//! Fixture resolution shared by the parity tests.
//!
//! Two things can be missing: the reference dumps under `tests/refs/`,
//! regenerable with `./scripts/fetch_references.sh`, and the design inputs,
//! which are not distributable and are located via `RNATWINE_DESIGNS`; see
//! [`rnatwine_core::registry`].
//!
//! A checkout with neither runs the suite green, with every affected test
//! printing a `SKIP:` line.
//!
//! # The all-or-nothing rule
//!
//! A partial fixture set must never read green. The fixture list is derived
//! from the reference set (one fixture per `<name>.json`) rather than a
//! `const`, so it cannot drift from the data it describes and does not
//! disclose design names. [`require_design`] panics when a registry is
//! configured but does not hold a fixture the reference set names.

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
/// Sorted for a stable run order. Empty when the directory is absent.
///
/// `skip` excludes JSON files in the directory that are not per-fixture
/// dumps (probe sets, SciPy captures).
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
/// Returns `true` when the caller should return early: use as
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
/// `None` when no registry is configured.
///
/// Panics when a registry IS configured and does not hold this design.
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
