//! Locates design inputs named by the `RNATWINE_DESIGNS` environment variable.
//!
//! Unset or empty means no designs are available, which is not an error:
//! [`from_env`] returns `None` and callers skip. An entry is a directory of
//! designs or a TOML registry file; a file this module cannot parse as TOML is
//! used as a root rather than reported as an error.
//!
//! Long-form notes: docs/registry.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// The environment variable naming the design inputs.
///
/// Same name and same accepted values as the Python implementation's.
pub const ENV_DESIGNS: &str = "RNATWINE_DESIGNS";

/// One design: the triple `build_case` needs, plus the optional `.top`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Design {
    /// The stem every file is named after.
    pub name: String,
    /// The directory the files sit in.
    pub dir: PathBuf,
    /// `<name>.dat` — the built coordinates.
    pub dat: PathBuf,
    /// `<name>_forces.txt` — the pairing.
    pub forces: PathBuf,
    /// `<name>.txt` — the pseudoknot annotation.
    pub txt: PathBuf,
    /// `<name>.top`, when present. Absent is normal, not a defect.
    pub top: Option<PathBuf>,
    /// Which root this design was found under, so a reference is only ever
    /// drawn from the same design set.
    pub root: PathBuf,
}

impl Design {
    /// `(dat, forces, txt)` in the order [`build_case`](crate::model::build::build_case)
    /// takes them.
    #[must_use]
    pub fn triple(&self) -> (PathBuf, PathBuf, PathBuf) {
        (self.dat.clone(), self.forces.clone(), self.txt.clone())
    }
}

/// Every design `RNATWINE_DESIGNS` resolves to, plus the reference mapping.
#[derive(Clone, Debug)]
pub struct Registry {
    /// The roots that were scanned, in the order they were given.
    pub roots: Vec<PathBuf>,
    designs: BTreeMap<String, Design>,
    explicit_refs: BTreeMap<String, String>,
    goldens: BTreeMap<String, toml::value::Table>,
}

impl Registry {
    /// Resolve a `RNATWINE_DESIGNS`-shaped specification.
    ///
    /// Returns `None` when empty; missing entries are skipped, not fatal.
    #[must_use]
    pub fn resolve(spec: &str) -> Option<Self> {
        let spec = spec.trim();
        if spec.is_empty() {
            return None;
        }

        let mut roots: Vec<PathBuf> = Vec::new();
        let mut explicit_refs: BTreeMap<String, String> = BTreeMap::new();
        let mut goldens: BTreeMap<String, toml::value::Table> = BTreeMap::new();

        for entry in spec.split(SEP).map(str::trim).filter(|s| !s.is_empty()) {
            let p = PathBuf::from(entry);
            if p.is_dir() {
                push_unique(&mut roots, p);
            } else if p.is_file() {
                let (file_roots, refs, gold) = read_registry_file(&p);
                for r in file_roots {
                    push_unique(&mut roots, r);
                }
                explicit_refs.extend(refs);
                goldens.extend(gold);
            } else {
                eprintln!("{ENV_DESIGNS}: {entry} is neither a file nor a directory — ignoring it");
            }
        }

        let mut designs: BTreeMap<String, Design> = BTreeMap::new();
        for root in &roots {
            for d in scan_root(root) {
                // First root wins: an earlier entry shadows a later one for the
                // same design name.
                designs.entry(d.name.clone()).or_insert(d);
            }
        }

        if designs.is_empty() {
            return None;
        }
        Some(Self { roots, designs, explicit_refs, goldens })
    }

    /// Resolve from the environment.
    ///
    /// `None` when [`ENV_DESIGNS`] is unset, empty, or resolves to no designs.
    #[must_use]
    pub fn from_env() -> Option<Self> {
        Self::resolve(&std::env::var(ENV_DESIGNS).unwrap_or_default())
    }

    /// Every discovered design name, sorted.
    #[must_use]
    pub fn names(&self) -> Vec<&str> {
        self.designs.keys().map(String::as_str).collect()
    }

    /// How many designs resolved.
    #[must_use]
    pub fn len(&self) -> usize {
        self.designs.len()
    }

    /// Whether the registry resolved to nothing. Never true for a value
    /// returned by [`Registry::resolve`], which returns `None` instead.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.designs.is_empty()
    }

    /// One design by name.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Design> {
        self.designs.get(name)
    }

    /// The `(reference_dat, reference_txt)` pair for a design, if it takes one.
    ///
    /// `None` means `build_case` runs without a reference — correct for a design with its own closed loop.
    #[must_use]
    pub fn reference_for(&self, name: &str) -> Option<(PathBuf, PathBuf)> {
        let d = self.designs.get(name)?;
        if let Some(donor) = self.explicit_refs.get(name) {
            let r = self.designs.get(donor)?;
            return Some((r.dat.clone(), r.txt.clone()));
        }
        let _ = d;
        None
    }

    /// The recorded expectations for a design, from `[goldens.<design>]`.
    ///
    /// `None` means no registry declared one; callers assert invariants, never treat it as "pass".
    #[must_use]
    pub fn golden(&self, name: &str) -> Option<&toml::value::Table> {
        self.goldens.get(name)
    }

    /// A `f64` field of a design's golden.
    #[must_use]
    pub fn golden_f64(&self, name: &str, key: &str) -> Option<f64> {
        self.golden(name)?.get(key)?.as_float()
    }

    /// A `usize` field of a design's golden.
    #[must_use]
    pub fn golden_usize(&self, name: &str, key: &str) -> Option<usize> {
        usize::try_from(self.golden(name)?.get(key)?.as_integer()?).ok()
    }

    /// A string field of a design's golden.
    #[must_use]
    pub fn golden_str(&self, name: &str, key: &str) -> Option<&str> {
        self.golden(name)?.get(key)?.as_str()
    }

    /// How many designs carry a golden.
    #[must_use]
    pub fn n_goldens(&self) -> usize {
        self.goldens.len()
    }

    /// Every explicit `design -> reference design` pair the registry declared.
    ///
    /// Exposed so a caller can report the mapping it is running under: a parity
    /// number that depends on a reference must be able to say which one.
    #[must_use]
    pub fn declared_references(&self) -> Vec<(&str, &str)> {
        self.explicit_refs.iter().map(|(k, v)| (k.as_str(), v.as_str())).collect()
    }
}

/// The process-wide registry, resolved once.
///
/// `RNATWINE_DESIGNS` is read once and cached, since a test binary's environment does not change mid-run.
#[must_use]
pub fn from_env() -> Option<&'static Registry> {
    static CACHE: std::sync::OnceLock<Option<Registry>> = std::sync::OnceLock::new();
    CACHE.get_or_init(Registry::from_env).as_ref()
}

/// The line a caller prints when it must skip for missing design inputs.
///
/// One wording everywhere, so `grep SKIP` finds every occurrence.
#[must_use]
pub fn skip_notice(what: &str) -> String {
    format!(
        "SKIP: {what} needs design inputs, and {ENV_DESIGNS} is unset or resolves to none. \
         This repository ships no design data — the PyfuRNAce exports are not \
         distributable. Point {ENV_DESIGNS} at a folder of designs (one \
         subdirectory each, or a flat folder), or at a registry file. \
         See README.md, \"Pointing RNAtwine at your designs\"."
    )
}

/// The platform's path-list separator, so `RNATWINE_DESIGNS` behaves like every
/// other multi-entry path variable on the machine.
#[cfg(windows)]
const SEP: char = ';';
/// The platform's path-list separator.
#[cfg(not(windows))]
const SEP: char = ':';

fn push_unique(v: &mut Vec<PathBuf>, p: PathBuf) {
    let p = p.canonicalize().unwrap_or(p);
    if !v.contains(&p) {
        v.push(p);
    }
}

/// Read a registry file's `roots` and `[references]`.
///
/// An unparsable file falls back to its own directory as a root, not an error.
#[allow(clippy::type_complexity)]
fn read_registry_file(
    p: &Path,
) -> (Vec<PathBuf>, BTreeMap<String, String>, BTreeMap<String, toml::value::Table>) {
    let here = p.parent().unwrap_or(Path::new(".")).to_path_buf();
    let fallback = (vec![here.clone()], BTreeMap::new(), BTreeMap::new());

    let Ok(text) = std::fs::read_to_string(p) else {
        return fallback;
    };
    let Ok(v) = text.parse::<toml::Value>() else {
        return fallback;
    };

    let mut roots: Vec<PathBuf> = Vec::new();
    if let Some(list) = v.get("roots").and_then(toml::Value::as_array) {
        for r in list.iter().filter_map(toml::Value::as_str) {
            let rp = PathBuf::from(r);
            roots.push(if rp.is_absolute() { rp } else { here.join(rp) });
        }
    }
    if roots.is_empty() {
        roots.push(here);
    }

    let mut refs = BTreeMap::new();
    if let Some(t) = v.get("references").and_then(toml::Value::as_table) {
        for (k, val) in t {
            if let Some(s) = val.as_str() {
                refs.insert(k.clone(), s.to_string());
            }
        }
    }

    let mut goldens = BTreeMap::new();
    if let Some(t) = v.get("goldens").and_then(toml::Value::as_table) {
        for (k, val) in t {
            if let Some(tab) = val.as_table() {
                goldens.insert(k.clone(), tab.clone());
            }
        }
    }
    (roots, refs, goldens)
}

/// A design is complete when the triple is there; the `.top` is optional.
fn design_at(root: &Path, dir: &Path, stem: &str) -> Option<Design> {
    let dat = dir.join(format!("{stem}.dat"));
    let forces = dir.join(format!("{stem}_forces.txt"));
    let txt = dir.join(format!("{stem}.txt"));
    if !(dat.is_file() && forces.is_file() && txt.is_file()) {
        return None;
    }
    let top = dir.join(format!("{stem}.top"));
    Some(Design {
        name: stem.to_string(),
        dir: dir.to_path_buf(),
        dat,
        forces,
        txt,
        top: top.is_file().then_some(top),
        root: root.to_path_buf(),
    })
}

/// This directory plus one level of subdirectories.
///
/// One level only: recursing further would pull `target/` and output dirs into the scan.
fn scan_root(root: &Path) -> Vec<Design> {
    let mut dirs = vec![root.to_path_buf()];
    if let Ok(rd) = std::fs::read_dir(root) {
        let mut subs: Vec<PathBuf> = rd
            .flatten()
            .filter(|e| e.file_type().is_ok_and(|t| t.is_dir()))
            .map(|e| e.path())
            .filter(|p| {
                let n = p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                !n.starts_with('.') && n != "__pycache__" && n != "target" && n != "node_modules"
            })
            .collect();
        subs.sort();
        dirs.extend(subs);
    }

    let mut out = Vec::new();
    for dir in dirs {
        let Ok(rd) = std::fs::read_dir(&dir) else {
            continue;
        };
        let mut stems: Vec<String> = rd
            .flatten()
            .filter_map(|e| {
                let n = e.file_name().to_string_lossy().into_owned();
                n.strip_suffix(".dat").map(str::to_string)
            })
            .collect();
        stems.sort();
        for stem in stems {
            if let Some(d) = design_at(root, &dir, &stem) {
                out.push(d);
            }
        }
    }
    out
}

#[cfg(test)]
#[path = "tests/registry.rs"]
mod tests;
