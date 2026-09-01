//! Stamping an exported artefact with the parameters it was produced under.
//!
//! A PDB or a relaxed `.dat` written from edited flags that looks like an
//! adopted-path result will be read months later as if it came from the standing
//! configuration. Both stamps carry the same text, from
//! [`crate::knobs::provenance_lines`], so a PDB and a `.dat` from one run cannot
//! disagree about what that run was.
//!
//! # The `.dat` stamp goes on the `E` line, and nowhere else
//!
//! An oxDNA `.dat` has **no comment syntax**: readers take the three-line header
//! positionally and `float` every token of the body, so a line added anywhere in
//! the body or the header shifts the body or fails to parse. Line index 2 — the
//! `E` line — is read by neither this port's reader nor the Python one, so the
//! stamp is appended there. That constrains it to **one line**, which is why
//! [`dat_stamp`] flattens the deviation list; the PDB has real `REMARK` records
//! and gets the full block.
//!
//! **oxView and the oxDNA C++ binary are not tested against the stamp.** The
//! header line is a place they may read more strictly than either reader here.

use rnatwine_core::config::Flags;

use crate::knobs;

/// PDB `REMARK` records naming the run's parameter set.
///
/// Emitted as `REMARK 250`. Every line is truncated to the 80-column PDB record
/// width; a reader that parses columns will mis-split a longer one.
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
/// Deviations are joined with semicolons rather than dropped, so a non-adopted
/// stamp always says how the run deviated, not just that it did.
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
        d.iter()
            .map(knobs::Diff::line)
            .collect::<Vec<_>>()
            .join("; ")
    )
}

/// Append the stamp to a rendered `.dat`'s `E =` line.
///
/// Takes rendered text rather than a path so it is testable without the
/// filesystem and leaves the `.dat` writer untouched.
///
/// A text with fewer than three lines is returned unchanged.
#[must_use]
pub fn stamp_dat(text: &str, f: &Flags) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    if lines.len() < 3 {
        return text.to_string();
    }
    // Idempotent: re-stamping a file that already carries a stamp replaces it
    // rather than accumulating.
    let base = lines[2]
        .split("# RNAtwine ")
        .next()
        .unwrap_or(&lines[2])
        .trim_end()
        .to_string();
    lines[2] = format!("{base}   {}", dat_stamp(f));
    let mut out = lines.join("\n");
    out.push('\n');
    out
}

/// Insert `REMARK` records into a rendered PDB, directly after the `TITLE`.
///
/// Post-processes the writer's output rather than changing
/// `rnatwine_pdb::write::render_pdb`, whose output is asserted byte-identical
/// against Python's.
///
/// A text with no `TITLE` gets the remarks at the top, which is still legal —
/// `REMARK` has no required predecessor.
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
mod tests {
    use super::*;

    fn edited() -> Flags {
        let mut f = Flags::adopted();
        f.curl_scale = 1.0;
        f.capsules = false;
        f
    }

    #[test]
    fn an_adopted_run_says_adopted_and_a_changed_one_says_it_is_not() {
        assert!(dat_stamp(&Flags::adopted()).contains("ADOPTED-PATH"));
        assert!(!dat_stamp(&Flags::adopted()).contains("NON-ADOPTED"));

        let s = dat_stamp(&edited());
        assert!(s.contains("NON-ADOPTED"), "{s}");
        assert!(s.contains("NOT an adopted-path result"), "{s}");
        assert!(s.contains("curl_scale") && s.contains("capsules"), "{s}");
        assert!(s.contains("1.000000") && s.contains("false"), "{s}");
    }

    #[test]
    fn the_dat_stamp_is_exactly_one_line() {
        // The E header line is the only placement the Python reader tolerates.
        for f in [Flags::adopted(), edited()] {
            let s = dat_stamp(&f);
            assert_eq!(s.lines().count(), 1, "the dat stamp must be one line: {s}");
        }
        let mut all = Flags::adopted();
        all.capsules = false;
        all.kl_coaxial = false;
        all.twist_term = false;
        all.curl_term = false;
        all.propeller_term = false;
        all.k_stack_scale = 0.9;
        all.curl_scale = 2.0;
        assert_eq!(dat_stamp(&all).lines().count(), 1);
    }

    #[test]
    fn stamping_a_dat_leaves_the_header_and_every_body_row_untouched() {
        // The stamp must be additive to line 2 and invisible everywhere else.
        let src = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n4.0 5.0 6.0 0 0 1 1 0 0\n";
        let out = stamp_dat(src, &edited());
        let a: Vec<&str> = src.lines().collect();
        let b: Vec<&str> = out.lines().collect();
        assert_eq!(a.len(), b.len(), "the stamp changed the line count");
        assert_eq!(a[0], b[0]);
        assert_eq!(a[1], b[1]);
        assert_eq!(&a[3..], &b[3..], "a body row changed");
        assert!(
            b[2].starts_with("E = 0 0 0"),
            "the E line's own content must survive: {}",
            b[2]
        );
        assert!(b[2].contains("NON-ADOPTED"));
    }

    #[test]
    fn an_annotated_dat_still_round_trips_through_the_rust_reader() {
        let dir = std::env::temp_dir().join("rnatwine-provenance-test");
        std::fs::create_dir_all(&dir).expect("scratch");
        let p = dir.join("stamped.dat");
        let src = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n1.5 2.5 3.5 0 0 1 1 0 0\n4.5 5.5 6.5 0 0 1 1 0 0\n";
        std::fs::write(&p, stamp_dat(src, &edited())).expect("write");

        let cfg = rnatwine_core::io::read_configuration(&p).expect("the stamped .dat must parse");
        assert_eq!(cfg.n(), 2, "the stamp was read as a particle");
        assert!((cfg.com.row(0)[0] - 1.5).abs() < 1e-15);
        assert!((cfg.com.row(1)[2] - 6.5).abs() < 1e-15);
        assert!((cfg.box_size[0] - 1000.0).abs() < 1e-12);
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn re_stamping_replaces_rather_than_accumulates() {
        let src = "t = 0\nb = 1 1 1\nE = 0 0 0\n1.0 2.0 3.0 0 0 1 1 0 0\n";
        let once = stamp_dat(src, &edited());
        let twice = stamp_dat(&once, &edited());
        assert_eq!(once, twice, "a second stamp accumulated");
        let re = stamp_dat(&once, &Flags::adopted());
        assert!(re.lines().nth(2).expect("E line").contains("ADOPTED-PATH"));
        assert!(!re.lines().nth(2).expect("E line").contains("NON-ADOPTED"));
        assert_eq!(re.matches("# RNAtwine").count(), 1);
    }

    #[test]
    fn the_pdb_remarks_land_after_the_title_and_before_the_atoms() {
        let pdb = "TITLE     RNAtwine 3HT\nATOM      1  P    A A   1       1.000   2.000   3.000  1.00  0.00           P\nTER\nEND\n";
        let out = stamp_pdb(pdb, &edited());
        let lines: Vec<&str> = out.lines().collect();
        assert!(lines[0].starts_with("TITLE"), "{:?}", lines[0]);
        assert!(lines[1].starts_with("REMARK 250"), "{:?}", lines[1]);
        let first_atom = lines
            .iter()
            .position(|l| l.starts_with("ATOM"))
            .expect("atom");
        let last_remark = lines
            .iter()
            .rposition(|l| l.starts_with("REMARK"))
            .expect("remark");
        assert!(
            last_remark < first_atom,
            "a REMARK landed after the coordinates"
        );
        for orig in pdb.lines() {
            assert!(out.contains(orig), "the stamp dropped {orig:?}");
        }
        assert_eq!(
            out.matches("ATOM  ").count(),
            1,
            "the stamp duplicated an atom"
        );
    }

    #[test]
    fn every_remark_fits_the_pdb_record_width() {
        // A reader that parses columns will mis-split a long record.
        let mut f = Flags::adopted();
        f.k_diagonal_bend = Some(1234.5);
        f.kl_bend_balance_k = 1.0e5;
        f.curl_scale = 3.0;
        f.propeller_scale = 2.0;
        f.min_bp = 9;
        for r in pdb_remarks(&f) {
            assert!(r.len() <= 80, "REMARK is {} chars: {r}", r.len());
            assert!(r.starts_with("REMARK 250 "), "{r}");
        }
    }

    #[test]
    fn the_pdb_and_dat_stamps_cannot_disagree_about_the_run() {
        // Both stamps come from the same provenance lines.
        for f in [Flags::adopted(), edited()] {
            let dat = dat_stamp(&f);
            let pdb = pdb_remarks(&f).join(" ");
            assert_eq!(
                dat.contains("NON-ADOPTED"),
                pdb.contains("NON-ADOPTED"),
                "the two stamps disagree for {f:?}"
            );
            for d in knobs::diff_from_adopted(&f) {
                assert!(dat.contains(d.name), "the .dat stamp omits {}", d.name);
                assert!(pdb.contains(d.name), "the PDB stamp omits {}", d.name);
            }
        }
    }

    #[test]
    fn a_pdb_with_no_title_still_gets_its_remarks() {
        let out = stamp_pdb(
            "ATOM      1  P    A A   1       1.000   2.000   3.000  1.00  0.00           P\nEND\n",
            &edited(),
        );
        assert!(out.starts_with("REMARK 250"), "{out}");
        assert!(out.contains("ATOM"));
    }

    #[test]
    fn wrapping_never_loses_a_word() {
        let s = "RNAtwine NON-ADOPTED run: curl_scale: 0.500000 -> 1.000000 and capsules: true -> false";
        let w = wrap(s, 30);
        let rejoined = w.join(" ");
        for word in s.split_whitespace() {
            assert!(rejoined.contains(word), "wrapping lost {word:?}");
        }
        for l in &w {
            assert!(l.len() <= 30, "{l}");
        }
    }
}
