//! Stamps an exported artefact (PDB or `.dat`) with the parameters it was run under.
//!
//! Both stamps carry the text of `crate::knobs::provenance_lines`, so a PDB and a `.dat`
//! from one run cannot disagree. The PDB stamp is `REMARK 250` records, the kissing loops'
//! families after the parameter set ([`kl_lines`]); the `.dat` stamp is a SIDECAR,
//! `<name>.dat.provenance.txt`, never in the configuration: an oxDNA configuration has no
//! comment syntax and its header lines are positional, so readers misparse a stamped one.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::config::Flags;
use rnatwine_core::model::RelaxationCase;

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

/// The kissing-loop provenance of the exported `case`, one item per line: whether
/// `assembly_strain_unbraced` was on, each `kl_family`
/// declaration, `clasp_isomer_other`, and every loop's family and how it was chosen, or why the
/// cage did not reach it. A loop the library refused stops the build, so no export carries one.
#[must_use]
pub fn kl_lines(case: &RelaxationCase, f: &Flags) -> Vec<String> {
    let on = |b: bool| if b { "on" } else { "off" };
    let list = |s: &str| {
        let v = rnatwine_core::model::clasp::isomer_keys(s);
        if v.is_empty() {
            "none".to_string()
        } else {
            v.join(", ")
        }
    };
    let mut out = vec![
        format!("KL FLAG assembly_strain_unbraced: {}", on(f.assembly_strain_unbraced)),
        format!("KL FAMILY DECLARED: {}", list(&f.kl_family)),
        format!("CLASP ISOMER OTHER: {}", list(&f.clasp_isomer_other)),
    ];
    for k in &case.kissing_loops {
        out.push(format!("KL LOOP {}: {}", k.key, loop_family(case, &k.key, k.pairs.len())));
    }
    out
}

/// The rise part's line (refactor step R14): steps on the stencil and the chord
/// fallback, steps the helical gate masked, motif re-rests that kept the incoming rise rest.
/// Empty while the rise part is off.
#[must_use]
pub fn helix_lines(case: &RelaxationCase) -> Vec<String> {
    case.model
        .terms
        .twist
        .as_ref()
        .and_then(rnatwine_core::solve::twist::TwistTerm::rise_summary)
        .map(|s| format!("HELIX RISE: {s}"))
        .into_iter()
        .collect()
}

/// Add the rise part's line ([`helix_lines`]) to the provenance sidecar beside a `.dat`;
/// nothing while the rise part is off.
///
/// # Errors
/// Filesystem failures.
pub fn append_helix_provenance(
    dat_path: &std::path::Path,
    case: &RelaxationCase,
) -> std::io::Result<()> {
    use std::io::Write;
    let lines = helix_lines(case);
    if lines.is_empty() {
        return Ok(());
    }
    let mut f = std::fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(dat_provenance_path(dat_path))?;
    for l in lines {
        writeln!(f, "# {l}")?;
    }
    Ok(())
}

/// The final solve's stop and its Newton decrement, as the run log's `termination` line gives
/// them, for the provenance sidecar beside a `.dat`.
///
/// # Errors
/// Filesystem failures.
pub fn append_termination_provenance(
    dat_path: &std::path::Path,
    report: &rnatwine_core::analysis::report::RelaxationReport,
) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(dat_provenance_path(dat_path))?;
    writeln!(
        f,
        "# TERMINATION: {}{}, |g|inf {:.2e} pN",
        report.termination_label(),
        report.decrement_fragment(),
        report.grad_inf_pn
    )
}

/// One loop's family, pair count and how it was chosen, as [`kl_lines`] writes it.
fn loop_family(case: &RelaxationCase, key: &str, n_bp: usize) -> String {
    if let Some(why) = case.cage.uncaged.get(key) {
        return format!("not caged, {n_bp} bp ({why})");
    }
    let Some(refs) = case.kl_motif.as_ref() else {
        return format!("caged on a coarse template, {n_bp} bp, by length");
    };
    let source = refs.for_loop(key).source;
    let how = if let Some(h) = case.cage.four_pair.get(key) {
        h.split_once(' ').map_or(h.as_str(), |(_, how)| how).to_string()
    } else if case.cage.aform.iter().any(|a| a == key) {
        "declared".into()
    } else if case.cage.bkl_motif.iter().any(|b| b == key) {
        "by the bKL classifier".into()
    } else if let Some(why) = case.cage.bkl_fallback.get(key) {
        format!("by length; the bKL classifier did not take it ({why})")
    } else {
        "by length".into()
    };
    format!("{}, {n_bp} bp, {how}", family_of(source))
}

/// The family name of a scoring source.
fn family_of(source: &str) -> &str {
    match source {
        "KL motif" => "180KL",
        "KL120 motif" => "120KL",
        "aKL motif" => "aKL",
        "hih motif" => "hih",
        "bKL motif" => "bKL",
        "A-form duplex" => "duplex join",
        "A-form motif" => "aform",
        other => other,
    }
}

/// [`pdb_remarks`] followed by the kissing-loop lines of `case` ([`kl_lines`]), as `REMARK 250`
/// records: the parameter set's records are unchanged, and the new ones come after them.
#[must_use]
pub fn pdb_remarks_for(f: &Flags, case: &RelaxationCase) -> Vec<String> {
    let mut out = pdb_remarks(f);
    for l in kl_lines(case, f).into_iter().chain(helix_lines(case)) {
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
    stamp_pdb_with(text, &pdb_remarks(f))
}

/// [`stamp_pdb`] with the given records.
#[must_use]
pub fn stamp_pdb_with(text: &str, remarks: &[String]) -> String {
    let mut out = String::with_capacity(text.len() + remarks.len() * 80);
    let mut inserted = false;
    for line in text.lines() {
        if !inserted && !line.starts_with("TITLE") {
            for r in remarks {
                out.push_str(r);
                out.push('\n');
            }
            inserted = true;
        }
        out.push_str(line);
        out.push('\n');
        if line.starts_with("TITLE") && !inserted {
            for r in remarks {
                out.push_str(r);
                out.push('\n');
            }
            inserted = true;
        }
    }
    if !inserted {
        for r in remarks {
            out.push_str(r);
            out.push('\n');
        }
    }
    out
}

/// Stamp the exported PDB (or mmCIF) at `path` with the provenance REMARK lines: the parameter
/// set followed by the kissing-loop lines of the exported `case` ([`pdb_remarks_for`]).
///
/// # Errors
/// Filesystem failures.
pub fn stamp_pdb_file_for(
    path: &std::path::Path,
    f: &Flags,
    case: &RelaxationCase,
) -> std::io::Result<()> {
    stamp_pdb_file_with(path, &pdb_remarks_for(f, case))
}

/// `lines` as `REMARK 250` records, each wrapped to 80 columns.
#[must_use]
pub fn remark_records(lines: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    for l in lines {
        for chunk in wrap(l, 69) {
            out.push(format!("REMARK 250 {chunk}"));
        }
    }
    out
}

/// Add `lines` to the provenance sidecar beside a `.dat`, each as `# <line>`.
///
/// # Errors
/// Filesystem failures.
pub fn append_dat_lines(dat_path: &std::path::Path, lines: &[String]) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(dat_provenance_path(dat_path))?;
    for l in lines {
        writeln!(f, "# {l}")?;
    }
    Ok(())
}

/// Stamp the exported PDB (or mmCIF) at `path` with `remarks`, directly after its title (an
/// mmCIF takes them as a comment block).
///
/// # Errors
/// Filesystem failures.
pub fn stamp_pdb_file_with(path: &std::path::Path, remarks: &[String]) -> std::io::Result<()> {
    let text = std::fs::read_to_string(path)?;
    // An mmCIF carries the SAME stamp as a comment block: `REMARK 250` is not legal mmCIF, and
    // a non-adopted run has to say so inside the artefact it produced.
    let is_cif =
        path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("cif"));
    if is_cif {
        let mut lines = text.lines();
        let head = lines.next().unwrap_or("data_rnatwine");
        let mut out = format!("{head}\n");
        for l in remarks {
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
    std::fs::write(path, stamp_pdb_with(&text, remarks))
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
