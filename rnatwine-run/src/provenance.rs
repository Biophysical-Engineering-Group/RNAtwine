//! Stamps an exported artefact (PDB or `.dat`) with the parameters it was run under.
//!
//! Both stamps carry the same text as `crate::knobs::provenance_lines`, so a PDB
//! and a `.dat` from one run cannot disagree.
//!
//! The PDB stamp goes inside the file, as `REMARK 250` records — a record type
//! the PDB format defines, so it is legal to every reader.
//!
//! The `.dat` stamp goes in a SIDECAR, `<name>.dat.provenance.txt`, and never
//! in the configuration. An earlier version appended it to the `E =` line, on
//! the reasoning that no parser reads that line. That was wrong, and the
//! failure was not subtle: an oxDNA configuration has no comment syntax, its
//! three header lines are positional, and with the stamp present
//! `oxDNA_analysis_tools.describe` reports **five** configurations in a
//! single-frame file (one, once removed). oxView then pairs a misparsed frame
//! against the topology and rejects the two as incompatible, so a relaxed
//! structure could not be viewed at all.
//!
//! A stamp that makes the artefact unreadable is worse than no stamp, so the
//! configuration a run writes is now exactly what a configuration should be.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::config::Flags;

use crate::knobs;

/// PDB `REMARK` records naming the run's parameter set.
///
/// Emitted as `REMARK 250`, truncated to 80 columns.
#[must_use]
pub fn pdb_remarks(f: &Flags) -> Vec<String> {
    let mut out = Vec::new();
    for l in knobs::provenance_lines(f) {
        for chunk in wrap(&l, 69) {
            out.push(format!("REMARK 250 {chunk}"));
        }
    }
    out
}

/// The single line appended to a `.dat`'s `E =` header line.
///
/// Deviations are semicolon-joined, never dropped.
#[must_use]
pub fn dat_stamp(f: &Flags) -> String {
    let d = knobs::diff_from_adopted(f);
    if d.is_empty() {
        return "# RNAtwine ADOPTED-PATH run (configs/adopted.toml [flags], no deviations)"
            .to_string();
    }
    format!(
        "# RNAtwine NON-ADOPTED run — NOT an adopted-path result. {} deviation(s) from \
         configs/adopted.toml: {}",
        d.len(),
        d.iter().map(knobs::Diff::line).collect::<Vec<_>>().join("; ")
    )
}

/// Where a configuration's provenance sidecar goes: `<dat path>.provenance.txt`.
///
/// Derived by appending rather than by replacing the extension, so it can never
/// collide with another file of the design (`<stem>.top`, `<stem>.txt`).
#[must_use]
pub fn dat_provenance_path(dat_path: &std::path::Path) -> std::path::PathBuf {
    let mut name = dat_path.as_os_str().to_os_string();
    name.push(".provenance.txt");
    std::path::PathBuf::from(name)
}

/// Write the provenance sidecar beside a `.dat`.
///
/// Overwrites, so re-running into the same path cannot leave a stale stamp
/// describing different flags than the configuration next to it.
///
/// # Errors
/// Filesystem failures.
pub fn write_dat_provenance(dat_path: &std::path::Path, f: &Flags) -> std::io::Result<()> {
    // The same lines the PDB carries as `REMARK 250`, so a `.dat` and a PDB
    // from one run cannot disagree. They already state the adopted-or-not
    // verdict and name each deviating flag, so [`dat_stamp`]'s one-line form
    // would only repeat them here.
    let mut body = String::new();
    for l in knobs::provenance_lines(f) {
        body.push_str("# ");
        body.push_str(&l);
        body.push('\n');
    }
    std::fs::write(dat_provenance_path(dat_path), body)
}

/// Insert `REMARK` records into a rendered PDB, directly after `TITLE`.
///
/// Post-processes rendered text since `render_pdb`'s output must stay byte-identical to Python's.
#[must_use]
pub fn stamp_pdb(text: &str, f: &Flags) -> String {
    let remarks = pdb_remarks(f);
    let mut out = String::with_capacity(text.len() + remarks.len() * 80);
    let mut inserted = false;
    for line in text.lines() {
        if !inserted && !line.starts_with("TITLE") {
            for r in &remarks {
                out.push_str(r);
                out.push('\n');
            }
            inserted = true;
        }
        out.push_str(line);
        out.push('\n');
        if line.starts_with("TITLE") && !inserted {
            for r in &remarks {
                out.push_str(r);
                out.push('\n');
            }
            inserted = true;
        }
    }
    if !inserted {
        for r in &remarks {
            out.push_str(r);
            out.push('\n');
        }
    }
    out
}

/// Rewrite a PDB file in place, adding the provenance records.
///
/// # Errors
/// Filesystem failures.
pub fn stamp_pdb_file(path: &std::path::Path, f: &Flags) -> std::io::Result<()> {
    let text = std::fs::read_to_string(path)?;
    std::fs::write(path, stamp_pdb(&text, f))
}

/// Break a line at whitespace to fit `width`, never mid-token.
fn wrap(s: &str, width: usize) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    for word in s.split_whitespace() {
        if cur.is_empty() {
            cur = word.to_string();
        } else if cur.len() + 1 + word.len() <= width {
            cur.push(' ');
            cur.push_str(word);
        } else {
            out.push(std::mem::take(&mut cur));
            cur = word.to_string();
        }
        // A single token longer than the width cannot be split without
        // corrupting it; let it overrun.
        while cur.len() > width {
            let cut = cur.char_indices().nth(width).map_or(cur.len(), |(i, _)| i);
            let head = cur[..cut].to_string();
            cur = cur[cut..].to_string();
            out.push(head);
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    if out.is_empty() {
        out.push(String::new());
    }
    out
}

#[cfg(test)]
#[path = "tests/provenance.rs"]
mod tests;
