//! Saved setups: a working assembly, remembered with its design and restored in one click.
//!
//! A setup is an ordinary run config (the flags that differ from the adopted set, the
//! `[assembly]` block and the `[loops]` roles) written to `<name>.setups/<setup>.toml` beside
//! the design, so it is also `rnatwine relax <design> --config <that file>`.
//!
//! Long-form notes: docs/config.md
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use rnatwine_core::config::{Config, Flags};
use rnatwine_core::model::loop_roles::Roles;
use rnatwine_core::model::AssemblySpec;

use crate::session::DesignFiles;

/// The folder a design's setups live in: `<name>.setups` beside its `.dat`.
#[must_use]
pub fn setups_dir(files: &DesignFiles) -> PathBuf {
    files.dat.with_file_name(format!("{}.setups", files.name))
}

/// A setup name made safe as a file stem: letters, digits, `-` and `_` kept, runs of
/// anything else become one `_`, trimmed; `None` when nothing is left.
#[must_use]
pub fn file_stem(name: &str) -> Option<String> {
    let mut out = String::new();
    for c in name.trim().chars() {
        if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
            out.push(c);
        } else if !out.ends_with('_') {
            out.push('_');
        }
    }
    let out = out.trim_matches('_').to_string();
    (!out.is_empty()).then_some(out)
}

/// The config text of a setup: only the flags that differ from the adopted set (a config
/// starts from the adopted flags), then the assembly and the loop roles.
#[must_use]
pub fn setup_toml(
    name: &str,
    flags: &Flags,
    assembly: Option<&AssemblySpec>,
    roles: Option<&Roles>,
) -> String {
    let mine = flags.to_toml_table();
    let base = Flags::adopted().to_toml_table();
    let changed: toml::Table = mine.into_iter().filter(|(k, v)| base.get(k) != Some(v)).collect();
    let mut doc = toml::Table::new();
    if !changed.is_empty() {
        doc.insert("flags".into(), toml::Value::Table(changed));
    }
    if let Some(a) = assembly {
        doc.insert("assembly".into(), toml::Value::Table(a.to_toml_table()));
    }
    if let Some(r) = roles.filter(|r| !r.is_empty()) {
        doc.insert(
            "loops".into(),
            toml::Value::Table(rnatwine_core::model::loop_roles::roles_to_toml(r)),
        );
    }
    let body = toml::to_string_pretty(&doc).unwrap_or_else(|e| format!("# render failed: {e}\n"));
    format!(
        "# Setup {name:?}, saved by RNAtwine. A run config: flags not listed are the adopted\n\
         # set. Loads in the app (Assemble > Saved setups) and with\n\
         #   rnatwine relax <design> --config <this file>\n\n{body}"
    )
}

/// Write a setup beside the design, replacing one of the same name.
///
/// # Errors
/// When the name has nothing usable in it or the file cannot be written.
pub fn save_setup(
    files: &DesignFiles,
    name: &str,
    flags: &Flags,
    assembly: Option<&AssemblySpec>,
    roles: Option<&Roles>,
) -> Result<PathBuf> {
    let stem =
        file_stem(name).with_context(|| format!("setup name {name:?} has no letters or digits"))?;
    let dir = setups_dir(files);
    std::fs::create_dir_all(&dir).with_context(|| format!("creating {}", dir.display()))?;
    let p = dir.join(format!("{stem}.toml"));
    std::fs::write(&p, setup_toml(name, flags, assembly, roles))
        .with_context(|| format!("writing {}", p.display()))?;
    Ok(p)
}

/// The design's saved setups, `(name, path)`, by name; empty when it has none.
#[must_use]
pub fn list_setups(files: &DesignFiles) -> Vec<(String, PathBuf)> {
    let Ok(rd) = std::fs::read_dir(setups_dir(files)) else {
        return Vec::new();
    };
    let mut out: Vec<(String, PathBuf)> = rd
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "toml"))
        .filter_map(|p| Some((p.file_stem()?.to_str()?.to_string(), p)))
        .collect();
    out.sort();
    out
}

/// Read a saved setup back as the config it is.
///
/// # Errors
/// When the file is not a config the reader accepts.
pub fn read_setup(p: &Path) -> Result<Config> {
    Config::load(p).with_context(|| format!("reading setup {}", p.display()))
}

/// What a setup builds, in a few words, and how many of its settings are not the adopted
/// ones: the line under a saved setup's name.
#[must_use]
pub fn describe(cfg: &Config) -> (String, usize) {
    let moved = crate::knobs::diff_from_adopted(&cfg.flags).len();
    if let Some(b) = &cfg.blocks {
        let n: usize = b.blocks.iter().map(|e| e.count).sum();
        return (format!("{n} block(s) from saved runs, {} block join(s)", b.joins.len()), moved);
    }
    let what = match &cfg.assembly {
        None => "single tile".to_string(),
        Some(a) => match &a.lattice {
            Some(l) => format!(
                "{} of {} x {} tiles{}",
                if l.closed { "tube" } else { "sheet" },
                l.rows,
                l.length,
                if l.seam == 0 { String::new() } else { format!(", seam offset {}", l.seam) }
            ),
            None => {
                // A ring joins as many pairs of copies as it has copies, a chain one fewer;
                // a pair may be joined through more than one loop.
                let (n, j) = (a.copies, a.joins.len());
                let pairs: std::collections::BTreeSet<(usize, usize)> = a
                    .joins
                    .iter()
                    .map(|x| (x.a.copy.min(x.b.copy), x.a.copy.max(x.b.copy)))
                    .filter(|(lo, hi)| lo != hi)
                    .collect();
                let mut s = match (n, pairs.len()) {
                    (1, _) => "single tile".to_string(),
                    (2, 1) => format!("dimer, {j} join(s)"),
                    (_, p) if p == n => format!("ring of {n}, {j} joins"),
                    (_, p) if p + 1 == n => format!("chain of {n}, {j} joins"),
                    _ => format!("{n} copies, {j} join(s)"),
                };
                if !a.pivots.is_empty() {
                    s.push_str(&format!(", {} junction(s) in the other state", a.pivots.len()));
                }
                s
            }
        },
    };
    (what, moved)
}

#[cfg(test)]
#[path = "tests/setups.rs"]
mod tests;
