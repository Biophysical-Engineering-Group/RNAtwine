//! Stamps an exported artefact (PDB or `.dat`) with the parameters it was run under.
//!
//! Both stamps carry the same text as `crate::knobs::provenance_lines`, so a PDB
//! and a `.dat` from one run cannot disagree.
//!
//! The `.dat` stamp goes on the `E =` line, the one line neither parser reads;
//! oxView and the oxDNA binary are not tested against it.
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

/// Append the stamp to a rendered `.dat`'s `E =` line.
///
/// Text with fewer than three lines is returned unchanged.
#[must_use]
pub fn stamp_dat(text: &str, f: &Flags) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    if lines.len() < 3 {
        return text.to_string();
    }
    // Idempotent: re-stamping a file that already carries a stamp replaces it
    // rather than accumulating.
    let base = lines[2].split("# RNAtwine ").next().unwrap_or(&lines[2]).trim_end().to_string();
    lines[2] = format!("{base}   {}", dat_stamp(f));
    let mut out = lines.join("\n");
    out.push('\n');
    out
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
