//! Stamps an exported artefact (PDB or `.dat`) with the parameters it was run under.
//!
//! Both stamps carry the text of `crate::knobs::provenance_lines`, so a PDB and a `.dat`
//! from one run cannot disagree. The PDB stamp is `REMARK 250` records; the `.dat` stamp is a
//! SIDECAR, `<name>.dat.provenance.txt`, never in the configuration: an oxDNA configuration
//! has no comment syntax and its header lines are positional, so readers misparse a stamped one.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::config::Flags;

use crate::knobs;

/// PDB `REMARK 250` records naming the run's parameter set, truncated to 80 columns.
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

/// The run's parameter set as one line (deviations semicolon-joined, never dropped).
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

/// Where a configuration's provenance sidecar goes: `<dat path>.provenance.txt`, appended
/// rather than replacing the extension so it never collides with another design file.
#[must_use]
pub fn dat_provenance_path(dat_path: &std::path::Path) -> std::path::PathBuf {
    let mut name = dat_path.as_os_str().to_os_string();
    name.push(".provenance.txt");
    std::path::PathBuf::from(name)
}

/// Write the provenance sidecar beside a `.dat`, overwriting so a re-run cannot leave a
/// stale stamp.
///
/// # Errors
/// Filesystem failures.
pub fn write_dat_provenance(dat_path: &std::path::Path, f: &Flags) -> std::io::Result<()> {
    // The same lines the PDB carries as `REMARK 250`; they already name each deviating flag, so
    // [`dat_stamp`]'s one-line form would only repeat them.
    let mut body = String::new();
    for l in knobs::provenance_lines(f) {
        body.push_str("# ");
        body.push_str(&l);
        body.push('\n');
    }
    std::fs::write(dat_provenance_path(dat_path), body)
}

/// Add `# start: <line>` to the provenance sidecar beside a `.dat`: the coordinates the run
/// started from, when they were not the built ones.
///
/// # Errors
/// Filesystem failures.
pub fn append_dat_provenance(dat_path: &std::path::Path, start: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(dat_provenance_path(dat_path))?;
    writeln!(f, "# start: {start}")
}

/// Insert `REMARK` records into a rendered PDB, directly after `TITLE`.
///
/// Post-processes rendered text, since `render_pdb`'s own output must stay byte-stable.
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
    // An mmCIF carries the SAME stamp as a comment block: `REMARK 250` is not legal mmCIF, and
    // a non-adopted run has to say so inside the artefact it produced.
    let is_cif =
        path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("cif"));
    if is_cif {
        let mut lines = text.lines();
        let head = lines.next().unwrap_or("data_rnatwine");
        let mut out = format!("{head}\n");
        for l in pdb_remarks(f) {
            out.push_str("# ");
            out.push_str(l.trim_start_matches("REMARK 250 "));
            out.push('\n');
        }
        for l in lines {
            out.push_str(l);
            out.push('\n');
        }
        return std::fs::write(path, out);
    }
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
