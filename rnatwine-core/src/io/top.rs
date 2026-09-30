//! oxDNA topology reader.

use std::fs;
use std::path::Path;

/// Reads bases from an oxDNA topology file, handling both file formats.
///
/// **New format**: line 1 is a header, line 2 the sequence, strands separated by whitespace;
/// only tokens that are entirely bases are kept, so `type=RNA circular=false` never enters
/// the sequence. **Legacy format**: one nucleotide per line, base in column 2. Returns an
/// empty vec when neither shape parses.
///
/// A placeholder-bearing token is dropped whole (see [`read_sequence_iupac`]). Reproduces
/// the upstream reader exactly, bugs included; not the one to read a real design's sequence
/// with.
#[must_use]
pub fn read_sequence(top_path: impl AsRef<Path>) -> Vec<char> {
    read_sequence_impl(top_path, "ACGUTacgut")
}

/// Every IUPAC symbol an exported sequence may carry: the four bases, `T`, the degenerate
/// codes, and `X` for an external kissing loop.
pub const IUPAC_ALPHABET: &str = "ACGUTWMRYKSDHVBNXacgutwmrykshdvbnx";

/// Whether a symbol read over [`IUPAC_ALPHABET`] is a placeholder rather than a determined
/// base. A predicate, not a third alphabet: a narrower reader would return NOTHING for a
/// code it does not list, reading as "no sequence" rather than "degenerate".
#[must_use]
pub fn is_placeholder(base: char) -> bool {
    !matches!(base.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'U')
}

/// A design's sequence over [`IUPAC_ALPHABET`], strands concatenated in file order, `T`
/// folded to `U`: the reader to use on a real design. A narrower filter drops a
/// placeholder-bearing token whole, returning an empty sequence rather than a short one.
#[must_use]
pub fn read_sequence_iupac(top_path: impl AsRef<Path>) -> Vec<char> {
    read_strand_sequences_iupac(top_path).concat().chars().collect()
}

/// One string per strand of the topology, over [`IUPAC_ALPHABET`], `T` folded to `U`; the
/// strands kept apart for a grid mapping. [`read_sequence_iupac`] is this reader with the
/// strands concatenated. Returns an empty vec when nothing parses.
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

/// Read a topology file's strand lengths. **New format**: one sequence line per strand;
/// **legacy format**: `strand_id base 3' 5'` per line, ids in first-seen order (the
/// coordinates' continuous numbering).
///
/// `None` when the file cannot be read or declares no nucleotides; the caller falls back.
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

/// A topology's nucleotides, strand by strand from 5' to 3', as indices into the
/// configuration that goes with it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TopologyOrder {
    /// Base per configuration index, over [`IUPAC_ALPHABET`] (upper case).
    pub bases: Vec<char>,
    /// Each strand's configuration indices, 5' to 3'.
    pub strands: Vec<Vec<usize>>,
    /// The legacy one-nucleotide-per-line format, which lists strands 3' to 5'.
    pub legacy: bool,
    /// Strands closed on themselves, by their index in `strands`; opened at their lowest index.
    pub circular: Vec<usize>,
}

impl TopologyOrder {
    /// Configuration indices in 5'-to-3' strand order: position `k` of the reordered design
    /// holds configuration nucleotide `order()[k]`.
    #[must_use]
    pub fn order(&self) -> Vec<usize> {
        self.strands.iter().flatten().copied().collect()
    }
}

/// Read a topology's strand order, new or legacy format.
///
/// # Errors
/// [`crate::Error::Format`] when the file reads as neither format, or a legacy file's
/// neighbour columns do not describe strands.
pub fn read_topology_order(top_path: impl AsRef<Path>) -> crate::Result<TopologyOrder> {
    let path = top_path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| crate::Error::io(path, e))?;
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let bad = |m: &str| crate::Error::format(path, m.to_string());
    let header = lines.first().ok_or_else(|| bad("empty topology"))?;
    let rows: Vec<Vec<&str>> =
        lines.iter().skip(1).map(|l| l.split_whitespace().collect()).collect();
    let legacy = !rows.is_empty() && rows.iter().all(|f| f.len() >= 4 && f[1].chars().count() == 1);
    if !legacy {
        if !header.contains("5->3") && header.split_whitespace().count() < 2 {
            return Err(bad("neither a legacy nor a new-format topology"));
        }
        let (mut bases, mut strands, mut next) = (Vec::new(), Vec::new(), 0usize);
        for f in &rows {
            let seq: String = f
                .iter()
                .filter(|t| !t.contains('=') && t.chars().all(|c| IUPAC_ALPHABET.contains(c)))
                .copied()
                .collect();
            if seq.is_empty() {
                continue;
            }
            let n = seq.chars().count();
            bases.extend(seq.chars().map(|c| c.to_ascii_uppercase()));
            strands.push((next..next + n).collect());
            next += n;
        }
        if bases.is_empty() {
            return Err(bad("no sequence lines"));
        }
        return Ok(TopologyOrder { bases, strands, legacy: false, circular: Vec::new() });
    }
    // Legacy rows: `strand base n3 n5`, neighbours as configuration indices, -1 for none.
    let n = rows.len();
    let idx = |t: &str| t.parse::<i64>().map_err(|_| bad("a neighbour column is not an index"));
    let (mut bases, mut n3, mut n5) = (Vec::with_capacity(n), vec![None; n], vec![None; n]);
    for (k, f) in rows.iter().enumerate() {
        bases.push(f[1].chars().next().unwrap_or('N').to_ascii_uppercase());
        let (a, b) = (idx(f[2])?, idx(f[3])?);
        n3[k] = usize::try_from(a).ok().filter(|&v| v < n);
        n5[k] = usize::try_from(b).ok().filter(|&v| v < n);
    }
    let mut seen = vec![false; n];
    let (mut strands, mut circular) = (Vec::new(), Vec::new());
    let walk = |start: usize, seen: &mut Vec<bool>| -> crate::Result<Vec<usize>> {
        let mut s = vec![start];
        seen[start] = true;
        while let Some(nx) = n3[*s.last().expect("non-empty")] {
            if seen[nx] {
                if nx == start {
                    break;
                }
                return Err(bad("a nucleotide is on two strands"));
            }
            seen[nx] = true;
            s.push(nx);
        }
        Ok(s)
    };
    for k in 0..n {
        if n5[k].is_none() && !seen[k] {
            strands.push(walk(k, &mut seen)?);
        }
    }
    for k in 0..n {
        if !seen[k] {
            circular.push(strands.len());
            strands.push(walk(k, &mut seen)?);
        }
    }
    Ok(TopologyOrder { bases, strands, legacy: true, circular })
}

/// An oxDNA topology for `copies` copies of the design `text` describes, laid out copy after
/// copy as an assembly's nucleotides are: the header's counts multiplied, and the strands
/// repeated, in the file's own format. In the new format (`N S 5->3`, a strand per line)
/// each strand line is repeated as written, so one copy is the file itself; in the legacy one (`strand base 3' 5'` per
/// nucleotide) the strand ids and neighbour indices of copy `k` move up by `k` times the
/// strand and nucleotide counts, `-1` (no neighbour) kept.
///
/// # Errors
/// A header without the two counts, or a legacy row whose ids or neighbours are not integers.
pub fn replicate_topology(text: &str, copies: usize) -> Result<String, String> {
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let head: Vec<&str> = lines.first().map(|l| l.split_whitespace().collect()).unwrap_or_default();
    let count = |k: usize| head.get(k).and_then(|t| t.parse::<i64>().ok());
    let (Some(n), Some(s)) = (count(0), count(1)) else {
        return Err("the topology's first line is not `<nucleotides> <strands> ...`".into());
    };
    let c = i64::try_from(copies).map_err(|_| "too many copies".to_string())?;
    let mut out = String::new();
    out.push_str(&format!("{} {}", n * c, s * c));
    for t in head.iter().skip(2) {
        out.push(' ');
        out.push_str(t);
    }
    out.push('\n');
    // Legacy rows are `strand_id base 3' 5'`, as `read_strand_header` tells them apart.
    let legacy = lines.len() > 1
        && lines.iter().skip(1).all(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            f.len() >= 3 && f[1].chars().count() == 1
        });
    for k in 0..c {
        for (ln, l) in lines.iter().enumerate().skip(1) {
            if !legacy {
                out.push_str(l);
                out.push('\n');
                continue;
            }
            let f: Vec<&str> = l.split_whitespace().collect();
            let int = |i: usize| {
                f.get(i).and_then(|t| t.parse::<i64>().ok()).ok_or_else(|| {
                    format!("topology line {}: column {} is not an integer", ln + 1, i + 1)
                })
            };
            let shift = |v: i64| if v < 0 { v } else { v + k * n };
            let mut row = format!("{} {}", int(0)? + k * s, f[1]);
            for i in 2..4.min(f.len()) {
                row.push_str(&format!(" {}", shift(int(i)?)));
            }
            for t in f.iter().skip(4) {
                row.push(' ');
                row.push_str(t);
            }
            out.push_str(&row);
            out.push('\n');
        }
    }
    Ok(out)
}

#[cfg(test)]
#[path = "../tests/io_top.rs"]
mod tests;
