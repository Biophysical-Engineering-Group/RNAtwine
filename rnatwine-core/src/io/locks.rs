//! Motif locks declared beside an imported design (`<stem>.locks.toml`), read into the same
//! form a pyFuRNAce export takes, so [`crate::model::motif_lock`] cages them unchanged.
//!
//! The importer writes one `[[lock]]` per region of the structure no stem, loop or known
//! motif explains (an aptamer core, a ligand pocket): its `sites` (design indices), the
//! base `contacts` the dot-bracket cannot express (design index pairs, held as the cell's
//! declared pairs), and a `reason`. The cage rests are the design's own `.dat` geometry, which
//! for an import is the structure as read. A pyFuRNAce export beside the design wins.
//!
//! A native length edit of a pyFuRNAce design carries the export's cells with their pairing
//! off in the same form ([`crate::io::design_edit`]): the file then names the export's
//! `pyfurnace_version`, which marks the geometry as drawn rather than measured (so the build
//! checks it as it checks the export's), and each lock keeps its cell's `motif` and `cell`
//! and the cell's own shape (`coords_nm`, nm, one point per site in the order written), which
//! the cage then holds instead of the structure's current geometry.
//!
//! Long-form notes: docs/pdb_import.md

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::io::elastic_build::Configuration;
use crate::io::pyfurnace_json::{Export, MotifCell};

/// The lock file beside `dat_path`.
#[must_use]
pub fn path_beside(dat_path: &Path) -> PathBuf {
    let stem = dat_path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    dat_path.with_file_name(format!("{stem}.locks.toml"))
}

/// A non-negative integer of a lock file.
fn idx_any(v: &toml::Value) -> Option<usize> {
    v.as_integer().and_then(|i| usize::try_from(i).ok())
}

/// The version string a lock-file export carries.
pub const LOCKS_VERSION: &str = "rnatwine-import-locks";

/// Read the lock file beside `dat_path` against `conf` and the design's `sequence`
/// (`&` ignored). `None` when there is no lock file; otherwise the export (or `None` if it
/// did not read) and notices.
#[must_use]
pub fn read_beside(
    dat_path: &Path,
    conf: &Configuration,
    sequence: Option<&str>,
) -> Option<(Option<Export>, Vec<String>)> {
    let path = path_beside(dat_path);
    if !path.exists() {
        return None;
    }
    let mut notes = Vec::new();
    let fail = |notes: &mut Vec<String>, m: String| {
        notes.push(format!("{}: {m}; nothing locked", path.display()));
    };
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) => {
            fail(&mut notes, e.to_string());
            return Some((None, notes));
        }
    };
    let table: toml::Table = match text.parse() {
        Ok(t) => t,
        Err(e) => {
            fail(&mut notes, e.to_string());
            return Some((None, notes));
        }
    };
    let n = conf.n();
    // Drawn cells carried from a pyFuRNAce export name its version; measured ones do not.
    let drawn = table.get("pyfurnace_version").and_then(toml::Value::as_str).map(str::to_string);
    let seq: Vec<char> =
        sequence.map(|s| s.chars().filter(|&c| c != '&').collect()).unwrap_or_default();
    let idx =
        |v: &toml::Value| v.as_integer().and_then(|i| usize::try_from(i).ok()).filter(|&i| i < n);
    let mut cells = Vec::new();
    let entries = table.get("lock").and_then(toml::Value::as_array).cloned().unwrap_or_default();
    for (k, e) in entries.iter().enumerate() {
        let sites: Option<Vec<usize>> = e
            .get("sites")
            .and_then(toml::Value::as_array)
            .map(|a| a.iter().map(idx).collect::<Option<Vec<_>>>())
            .unwrap_or(None);
        let Some(mut sites) = sites.filter(|s| !s.is_empty()) else {
            fail(&mut notes, format!("lock {} has no valid sites", k + 1));
            return Some((None, notes));
        };
        // A drawn cell's own shape (nm, in the order `sites` is written), when given.
        let shape: Option<HashMap<usize, [f64; 3]>> =
            e.get("coords_nm").and_then(toml::Value::as_array).and_then(|a| {
                let pts: Option<Vec<[f64; 3]>> = a
                    .iter()
                    .map(|p| {
                        let v: Vec<f64> = p
                            .as_array()?
                            .iter()
                            .map(|x| x.as_float().or_else(|| x.as_integer().map(|i| i as f64)))
                            .collect::<Option<_>>()?;
                        <[f64; 3]>::try_from(v).ok()
                    })
                    .collect();
                pts.filter(|p| p.len() == sites.len())
                    .map(|p| sites.iter().copied().zip(p).collect())
            });
        // A drawn cell keeps its sites in the export's order, so its cage is built as the
        // export's is; a measured lock's are sorted.
        let distinct = sites.iter().collect::<std::collections::HashSet<_>>().len() == sites.len();
        if shape.is_none() || !distinct {
            sites.sort_unstable();
            sites.dedup();
        }
        let at: HashMap<usize, usize> = sites.iter().enumerate().map(|(p, &g)| (g, p)).collect();
        let mut pairs = Vec::new();
        for c in e.get("contacts").and_then(toml::Value::as_array).into_iter().flatten() {
            let ij = c.as_array().map(|a| a.iter().map(idx).collect::<Option<Vec<_>>>());
            match ij {
                Some(Some(v))
                    if v.len() == 2 && at.contains_key(&v[0]) && at.contains_key(&v[1]) =>
                {
                    let (a, b) = (at[&v[0]], at[&v[1]]);
                    pairs.push((a.min(b), a.max(b)));
                }
                _ => {
                    fail(&mut notes, format!("lock {} has a contact outside its sites", k + 1));
                    return Some((None, notes));
                }
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        let ox = crate::units::OXU_TO_NM;
        let cell = e
            .get("cell")
            .and_then(toml::Value::as_array)
            .map(|a| a.iter().map(idx_any).collect::<Vec<_>>());
        let (row, col) = match cell.as_deref() {
            Some([Some(r), Some(c)]) => (*r, *c),
            _ => (k, 0),
        };
        cells.push(MotifCell {
            row,
            col,
            motif_type: e.get("motif").and_then(toml::Value::as_str).map_or_else(
                || {
                    e.get("reason")
                        .and_then(toml::Value::as_str)
                        .map_or("ImportedMotif".into(), |r| format!("ImportedMotif ({r})"))
                },
                str::to_string,
            ),
            autopairing: false,
            coords_nm: match &shape {
                Some(m) if sites.iter().all(|g| m.contains_key(g)) => {
                    sites.iter().map(|g| m[g]).collect()
                }
                _ => sites.iter().map(|&g| conf.com.row(g).map(|x| x * ox)).collect(),
            },
            sequence: sites.iter().map(|&g| seq.get(g).copied().unwrap_or('N')).collect(),
            sites,
            pairs,
            n_missing_coords: 0,
            lock_coords: false,
            measured: drawn.is_none()
                || e.get("measured").and_then(toml::Value::as_bool).unwrap_or(false),
        });
    }
    notes.push(format!("{} imported motif lock(s) read from {}", cells.len(), path.display()));
    let n_cells = cells.len();
    Some((
        Some(Export {
            version: drawn.unwrap_or_else(|| LOCKS_VERSION.into()),
            cells,
            n_carried: 0,
            n_nt: n,
            n_sequence_verified: n_cells,
            n_sequence_failed: 0,
            seats: Vec::new(),
            carried_nt: Vec::new(),
        }),
        notes,
    ))
}

#[cfg(test)]
#[path = "../tests/io_locks.rs"]
mod tests;
