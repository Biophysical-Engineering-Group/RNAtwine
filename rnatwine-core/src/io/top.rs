//! oxDNA topology reader.

use std::fs;
use std::path::Path;

/// Reads bases from an oxDNA topology file, handling both file formats.
///
/// **New format**: line 1 is a header, line 2 is the sequence, strands
/// separated by whitespace. **Legacy format**: one nucleotide per line, base
/// in column 2. Returns an empty vec when neither shape parses, so an
/// unreadable file yields an empty vec rather than an error.
///
/// The new-format line looks like
///
/// ```text
/// GGGACUCAUCC...GGGUUCC type=RNA circular=false
/// ```
///
/// so joining *all* whitespace-separated tokens would drag `type=RNA` and
/// `circular=false` into the sequence and fail the base-set check. Only
/// tokens that are entirely bases are kept; multi-strand files repeat that
/// pattern per strand and concatenate in file order.
///
/// A design's sequence may carry `N`/`K` placeholders. Those are **not**
/// bases under this filter, so a placeholder-bearing token is dropped
/// whole — see [`read_sequence_with_placeholders`].
#[must_use]
pub fn read_sequence(top_path: impl AsRef<Path>) -> Vec<char> {
    read_sequence_impl(top_path, "ACGUTacgut")
}

/// Bases accepted by [`read_sequence_with_placeholders`]: the four RNA bases,
/// `T`, and the degenerate codes `N` (any) and `K` (G/U).
pub const PLACEHOLDER_ALPHABET: &str = "ACGUTNKacgutnk";

/// [`read_sequence`] widened to accept the `N`/`K` placeholders used before
/// sequence design.
///
/// A placeholder-bearing `.top` (e.g. `NNNKNNN...UUCG...`) makes
/// [`read_sequence`] return `[]`: the new-format branch rejects the token as
/// non-base, then the legacy branch finds no single-character column 2.
/// Callers that only need `N` as "unknown base" should use this.
#[must_use]
pub fn read_sequence_with_placeholders(top_path: impl AsRef<Path>) -> Vec<char> {
    read_sequence_impl(top_path, PLACEHOLDER_ALPHABET)
}

fn read_sequence_impl(top_path: impl AsRef<Path>, alphabet: &str) -> Vec<char> {
    let Ok(text) = fs::read_to_string(top_path) else {
        return Vec::new();
    };
    // Blank lines are dropped before indexing, so `lines[1]` is the second
    // non-blank line.
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    if lines.len() < 2 {
        return Vec::new();
    }

    let is_base = |t: &str| !t.is_empty() && t.chars().all(|c| alphabet.contains(c));
    let toks: Vec<&str> = lines[1]
        .split_whitespace()
        .filter(|t| is_base(t) && !t.contains('='))
        .collect();
    if !toks.is_empty() {
        return toks
            .concat()
            .chars()
            .map(|c| {
                let u = c.to_ascii_uppercase();
                if u == 'T' {
                    'U'
                } else {
                    u
                }
            })
            .collect();
    }

    // legacy: `strand_id base 3' 5'` per line
    let mut out = Vec::new();
    for l in &lines[1..] {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() >= 2 && f[1].chars().count() == 1 {
            let c = f[1].chars().next().unwrap().to_ascii_uppercase();
            if "ACGUT".contains(c) {
                out.push(if c == 'T' { 'U' } else { c });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(name: &str, body: &str) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("rnatwine_top_{name}"));
        std::fs::write(&p, body).unwrap();
        p
    }

    #[test]
    fn new_format_strips_the_key_value_annotations() {
        let p = write("new.top", "10 1 5->3\nGGGACUUUC type=RNA circular=false \n");
        assert_eq!(read_sequence(&p), "GGGACUUUC".chars().collect::<Vec<_>>());
    }

    #[test]
    fn t_is_mapped_to_u() {
        let p = write("dna.top", "4 1 5->3\nGATC type=DNA\n");
        assert_eq!(read_sequence(&p), vec!['G', 'A', 'U', 'C']);
    }

    #[test]
    fn multi_strand_tokens_concatenate_in_file_order() {
        let p = write("multi.top", "6 2 5->3\nGGG type=RNA CCC type=RNA\n");
        assert_eq!(read_sequence(&p), "GGGCCC".chars().collect::<Vec<_>>());
    }

    #[test]
    fn a_legacy_topology_returns_one_base_not_the_whole_strand() {
        // Reproduces an upstream bug: must not be fixed. The new-format branch
        // keeps the base-only token `G` from the legacy line `0 G -1 1`, returning
        // a one-character sequence instead of running the legacy loop.
        let p = write("legacy.top", "3 1\n0 G -1 1\n0 A 0 2\n0 U 1 -1\n");
        assert_eq!(read_sequence(&p), vec!['G']);
    }

    #[test]
    fn the_legacy_branch_is_reachable_only_when_line_2_has_no_base_token() {
        // Legacy branch runs only when line 2 has no all-base token. It then
        // iterates lines[1:], which still includes line 2, filtered by its own
        // ACGUT check; the first nucleotide is lost either way.
        let p = write("legacy_x.top", "3 1\n0 X -1 1\n0 A 0 2\n0 U 1 -1\n");
        assert_eq!(read_sequence(&p), vec!['A', 'U']);
    }

    #[test]
    fn unreadable_file_is_empty_not_an_error() {
        assert!(read_sequence("/nonexistent/x.top").is_empty());
    }

    #[test]
    fn placeholders_are_rejected_by_the_python_reader_and_kept_by_the_widened_one() {
        let p = write(
            "placeholder.top",
            "8 1 5->3\nNNNKUUCG type=RNA circular=false \n",
        );
        assert!(
            read_sequence(&p).is_empty(),
            "Python's base-set check rejects an N/K token, so the sequence is empty"
        );
        assert_eq!(
            read_sequence_with_placeholders(&p),
            "NNNKUUCG".chars().collect::<Vec<_>>()
        );
    }
}
