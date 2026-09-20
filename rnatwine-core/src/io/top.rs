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
/// A design's sequence may carry degenerate placeholders. Those are **not**
/// bases under this filter, so a placeholder-bearing token is dropped
/// whole — see [`read_sequence_iupac`].
///
/// This reader exists for parity and reproduces the upstream reader exactly, bugs
/// included; it is not the one to read a real design's sequence with.
#[must_use]
pub fn read_sequence(top_path: impl AsRef<Path>) -> Vec<char> {
    read_sequence_impl(top_path, "ACGUTacgut")
}

/// Every IUPAC symbol an exported sequence may carry: the four bases, `T`, the degenerate
/// codes, and `X` for an external kissing loop.
pub const IUPAC_ALPHABET: &str = "ACGUTWMRYKSDHVBNXacgutwmrykshdvbnx";

/// Whether a symbol read over [`IUPAC_ALPHABET`] is a placeholder rather than a
/// determined base.
///
/// The predicate, not a third alphabet: one reader accepts every symbol the exporter can
/// write, and a caller that cares whether the design is sequence-degenerate asks here. A
/// narrower reader answers the same question by returning NOTHING for a design carrying a
/// code it does not list, which reads as "no sequence" rather than "degenerate".
#[must_use]
pub fn is_placeholder(base: char) -> bool {
    !matches!(base.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'U')
}

/// A design's sequence over [`IUPAC_ALPHABET`], strands concatenated in file order,
/// `T` folded to `U`.
///
/// The reader to use on a real design. [`read_sequence`]'s four-base filter drops a
/// placeholder-bearing token whole, and a filter listing only `N` and `K` does the same
/// to one panel design carrying `R` and `S` — in both cases returning an empty sequence
/// rather than a short one.
#[must_use]
pub fn read_sequence_iupac(top_path: impl AsRef<Path>) -> Vec<char> {
    read_strand_sequences_iupac(top_path).concat().chars().collect()
}

/// One string per strand of the topology, over [`IUPAC_ALPHABET`], `T` folded to `U`.
///
/// Unlike [`read_sequence`] this keeps the strands apart and accepts the full degenerate
/// alphabet, both of which a grid mapping needs: it is resolved strand by strand, and one
/// panel design carries `R` and `S`, which the four-base reader drops — returning an empty
/// sequence for that design rather than a short one. [`read_sequence_iupac`] is this
/// reader with the strands concatenated. Returns an empty vec when nothing parses.
#[must_use]
pub fn read_strand_sequences_iupac(top_path: impl AsRef<Path>) -> Vec<String> {
    let Ok(text) = fs::read_to_string(top_path) else {
        return Vec::new();
    };
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let mut out = Vec::new();
    for l in lines.iter().skip(1) {
        let toks: Vec<&str> = l
            .split_whitespace()
            .filter(|t| {
                !t.is_empty() && !t.contains('=') && t.chars().all(|c| IUPAC_ALPHABET.contains(c))
            })
            .collect();
        if toks.is_empty() {
            continue;
        }
        out.push(
            toks.concat()
                .chars()
                .map(|c| {
                    let u = c.to_ascii_uppercase();
                    if u == 'T' {
                        'U'
                    } else {
                        u
                    }
                })
                .collect(),
        );
    }
    out
}

/// The strand declaration of a topology file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StrandHeader {
    /// The header line's second field, the declared strand count. `None` when the line
    /// carries no second field.
    pub declared: Option<usize>,
    /// Nucleotides per strand, in file order.
    pub lengths: Vec<usize>,
}

/// Read a topology file's strand lengths.
///
/// **New format**: one sequence line per strand, so a line's base tokens give that
/// strand's length. **Legacy format**: `strand_id base 3' 5'` per line, so a run of one
/// strand id gives its length; ids are taken in first-seen order, matching the
/// continuous nucleotide numbering the coordinates use.
///
/// `None` when the file cannot be read or declares no nucleotides at all — absent is
/// normal for a design whose export omitted it, and the caller falls back.
#[must_use]
pub fn read_strand_header(top_path: impl AsRef<Path>) -> Option<StrandHeader> {
    let text = fs::read_to_string(top_path).ok()?;
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let first = lines.first()?;
    let declared = first.split_whitespace().nth(1).and_then(|t| t.parse::<usize>().ok());

    // Legacy first: its rows are `strand_id base 3' 5'`, and the single-character base
    // column would otherwise read as a one-nucleotide sequence line.
    let legacy = lines.len() > 1
        && lines.iter().skip(1).all(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            f.len() >= 3 && f[1].chars().count() == 1
        });
    if legacy {
        let mut runs: Vec<(String, usize)> = Vec::new();
        for l in lines.iter().skip(1) {
            let f: Vec<&str> = l.split_whitespace().collect();
            match runs.last_mut() {
                Some((id, n)) if id == f[0] => *n += 1,
                _ => runs.push((f[0].to_string(), 1)),
            }
        }
        let lengths: Vec<usize> = runs.into_iter().map(|(_, n)| n).collect();
        return (!lengths.is_empty()).then_some(StrandHeader { declared, lengths });
    }

    let mut lengths: Vec<usize> = Vec::new();
    for l in lines.iter().skip(1) {
        let n: usize = l
            .split_whitespace()
            .filter(|t| {
                !t.is_empty() && !t.contains('=') && t.chars().all(|c| IUPAC_ALPHABET.contains(c))
            })
            .map(|t| t.chars().count())
            .sum();
        if n > 0 {
            lengths.push(n);
        }
    }
    (!lengths.is_empty()).then_some(StrandHeader { declared, lengths })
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
    let toks: Vec<&str> =
        lines[1].split_whitespace().filter(|t| is_base(t) && !t.contains('=')).collect();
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
        // Reproduces an upstream bug, must not be fixed: returns a one-character sequence.
        let p = write("legacy.top", "3 1\n0 G -1 1\n0 A 0 2\n0 U 1 -1\n");
        assert_eq!(read_sequence(&p), vec!['G']);
    }

    #[test]
    fn the_legacy_branch_is_reachable_only_when_line_2_has_no_base_token() {
        // Legacy branch also loses the first nucleotide (line 2 is re-filtered by its ACGUT check).
        let p = write("legacy_x.top", "3 1\n0 X -1 1\n0 A 0 2\n0 U 1 -1\n");
        assert_eq!(read_sequence(&p), vec!['A', 'U']);
    }

    #[test]
    fn unreadable_file_is_empty_not_an_error() {
        assert!(read_sequence("/nonexistent/x.top").is_empty());
    }

    #[test]
    fn placeholders_are_rejected_by_the_python_reader_and_kept_by_the_iupac_one() {
        let p = write("placeholder.top", "8 1 5->3\nNNNKUUCG type=RNA circular=false \n");
        assert!(
            read_sequence(&p).is_empty(),
            "Python's base-set check rejects an N/K token, so the sequence is empty"
        );
        assert_eq!(read_sequence_iupac(&p), "NNNKUUCG".chars().collect::<Vec<_>>());
    }

    #[test]
    fn a_degenerate_code_outside_n_and_k_still_reads_as_a_sequence() {
        // The defect the single reader removes: a narrower alphabet drops the whole token
        // and the design reads as having no sequence at all.
        let p = write("iupac.top", "6 1 5->3\nGRSUUC type=RNA\n");
        assert_eq!(read_sequence_iupac(&p), "GRSUUC".chars().collect::<Vec<_>>());
        assert!(read_sequence(&p).is_empty());
        assert_eq!(read_sequence_iupac(&p).iter().filter(|&&c| is_placeholder(c)).count(), 2);
    }
}
