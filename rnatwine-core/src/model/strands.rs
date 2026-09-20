//! Where one molecule ends and the next begins.
//!
//! Index adjacency is not covalent connectivity: a design exported as several strands
//! numbers its nucleotides continuously, so the step across a boundary looks exactly
//! like an intra-strand step and is not one. Every covalent structure — backbone edges,
//! bending triples, the exporter's chains, the O3'-P measurements — is cut here; every
//! pairing-derived structure (rungs, diagonals, helix segments, kissing-loop cages) is
//! not, because a duplex may legitimately span two molecules.
//!
//! Long-form notes: docs/strands.md

use std::path::Path;

use crate::error::{Error, Result};

/// Which input declared the boundaries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrandSource {
    /// The `.top` header's strand count and its per-strand sequence lines. The authority.
    Topology,
    /// The `.txt` dot-bracket's `&` separators, when no topology file is present.
    DotBracket,
    /// Nothing declared a boundary, so the design is one molecule.
    Single,
}

impl StrandSource {
    /// The name a report prints.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Topology => "topology",
            Self::DotBracket => "dot-bracket",
            Self::Single => "single",
        }
    }
}

/// The strand boundaries of one design.
///
/// `starts` is the first nucleotide index of each strand, always beginning at 0 and
/// strictly increasing. A design with one strand has `starts == [0]`, which is what
/// every single-molecule design resolves to and what makes the boundary machinery inert
/// for it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Strands {
    starts: Vec<usize>,
    n_nt: usize,
    source: StrandSource,
}

impl Default for Strands {
    /// One empty strand — the identity a caller with no nucleotides yet holds.
    fn default() -> Self {
        Self::single(0)
    }
}

impl Strands {
    /// One molecule of `n_nt` nucleotides.
    #[must_use]
    pub fn single(n_nt: usize) -> Self {
        Self { starts: vec![0], n_nt, source: StrandSource::Single }
    }

    /// Build from per-strand lengths, in 5'->3' file order.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] when the list is empty or any strand is empty: a
    /// zero-length strand would give two strands the same start index and make
    /// [`Self::strand_of`] ambiguous.
    pub fn from_lengths(lengths: &[usize], source: StrandSource) -> Result<Self> {
        if lengths.is_empty() {
            return Err(Error::Inconsistent("a design has at least one strand".into()));
        }
        if let Some(k) = lengths.iter().position(|&l| l == 0) {
            return Err(Error::Inconsistent(format!("strand {k} declares 0 nucleotides")));
        }
        let mut starts = Vec::with_capacity(lengths.len());
        let mut acc = 0usize;
        for &l in lengths {
            starts.push(acc);
            acc += l;
        }
        Ok(Self { starts, n_nt: acc, source })
    }

    /// Build from the first index of each strand, which must start at 0 and increase.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] when the list is empty, does not begin at 0, is not
    /// strictly increasing, or names an index at or past `n_nt`.
    pub fn from_starts(starts: &[usize], n_nt: usize, source: StrandSource) -> Result<Self> {
        if starts.first() != Some(&0) {
            return Err(Error::Inconsistent(format!(
                "strand starts must begin at 0, got {starts:?}"
            )));
        }
        if starts.windows(2).any(|w| w[1] <= w[0]) {
            return Err(Error::Inconsistent(format!(
                "strand starts must be strictly increasing, got {starts:?}"
            )));
        }
        if starts.last().is_some_and(|&s| s >= n_nt) && n_nt > 0 {
            return Err(Error::Inconsistent(format!(
                "strand start {} is past the last of {n_nt} nucleotide(s)",
                starts.last().copied().unwrap_or(0)
            )));
        }
        Ok(Self { starts: starts.to_vec(), n_nt, source })
    }

    /// How many strands.
    #[must_use]
    pub fn len(&self) -> usize {
        self.starts.len()
    }

    /// Never true: a design always has at least one strand. Present for the lint.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.starts.is_empty()
    }

    /// Whether this is one molecule, for which every boundary test is inert.
    #[must_use]
    pub fn is_single(&self) -> bool {
        self.starts.len() == 1
    }

    /// Total nucleotides.
    #[must_use]
    pub fn n_nt(&self) -> usize {
        self.n_nt
    }

    /// Where the boundaries came from.
    #[must_use]
    pub fn source(&self) -> StrandSource {
        self.source
    }

    /// The first nucleotide index of each strand — also the exporter's chain breaks.
    #[must_use]
    pub fn starts(&self) -> &[usize] {
        &self.starts
    }

    /// Nucleotide count of each strand.
    #[must_use]
    pub fn lengths(&self) -> Vec<usize> {
        (0..self.starts.len())
            .map(|k| self.starts.get(k + 1).copied().unwrap_or(self.n_nt) - self.starts[k])
            .collect()
    }

    /// Which strand a nucleotide belongs to. Out-of-range indices report the last strand.
    #[must_use]
    pub fn strand_of(&self, i: usize) -> usize {
        match self.starts.binary_search(&i) {
            Ok(k) => k,
            // `starts[0] == 0` and `i >= 0`, so the insertion point is never 0.
            Err(k) => k - 1,
        }
    }

    /// Whether two nucleotides sit in one molecule.
    #[must_use]
    pub fn same_strand(&self, i: usize, j: usize) -> bool {
        self.is_single() || self.strand_of(i) == self.strand_of(j)
    }

    /// Whether the step `i -> i + 1` is a covalent bond rather than a molecule boundary.
    #[must_use]
    pub fn is_covalent_step(&self, i: usize) -> bool {
        self.is_single() || !self.starts.contains(&(i + 1))
    }

    /// Nucleotide index lists, one per strand, for anything that walks a chain.
    #[must_use]
    pub fn chains(&self) -> Vec<Vec<usize>> {
        (0..self.starts.len())
            .map(|k| {
                let hi = self.starts.get(k + 1).copied().unwrap_or(self.n_nt);
                (self.starts[k]..hi).collect()
            })
            .collect()
    }

    /// Split a sorted index list wherever it crosses a boundary.
    ///
    /// A run of free nucleotides spanning two molecules must not be anchored or placed as
    /// one: its two halves have different neighbours.
    #[must_use]
    pub fn split_run(&self, run: &[usize]) -> Vec<Vec<usize>> {
        let mut out: Vec<Vec<usize>> = Vec::new();
        for &i in run {
            match out.last_mut() {
                Some(cur) if cur.last().is_some_and(|&p| self.same_strand(p, i)) => cur.push(i),
                _ => out.push(vec![i]),
            }
        }
        out
    }

    /// The 5' neighbour of `i` within its own molecule, or `None` at a strand start.
    #[must_use]
    pub fn prev(&self, i: usize) -> Option<usize> {
        let p = i.checked_sub(1)?;
        self.same_strand(p, i).then_some(p)
    }

    /// The 3' neighbour of `i` within its own molecule, or `None` at a strand end.
    #[must_use]
    pub fn next(&self, i: usize) -> Option<usize> {
        let q = i + 1;
        (q < self.n_nt && self.same_strand(i, q)).then_some(q)
    }

    /// Read the boundaries of a design, `.top` first and `.txt` as the cross-check.
    ///
    /// The topology's header declares the strand count and its sequence lines give the
    /// lengths, so it is the authority; the dot-bracket's `&` separators are checked
    /// against it and a disagreement is an error rather than a silent choice. With no
    /// topology the dot-bracket is used alone, and with neither the design is one
    /// molecule. Notices record which path was taken and what was checked.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] when a declared boundary set does not sum to `n_nt`, or
    /// when the two files disagree about where the boundaries are.
    pub fn resolve(
        top: Option<&Path>,
        txt: Option<&Path>,
        n_nt: usize,
    ) -> Result<(Self, Vec<String>)> {
        let mut notices = Vec::new();
        let header = top.filter(|p| p.exists()).and_then(crate::io::top::read_strand_header);
        let db_starts = txt.filter(|p| p.exists()).and_then(dot_bracket_starts);

        let Some(h) = header else {
            let Some(starts) = db_starts else {
                return Ok((Self::single(n_nt), notices));
            };
            if starts.len() > 1 {
                notices.push(format!(
                    "no topology file; {} strand(s) taken from the dot-bracket's separators",
                    starts.len()
                ));
            }
            let s = Self::from_starts(&starts, n_nt, StrandSource::DotBracket)?;
            return Ok((s, notices));
        };

        let total: usize = h.lengths.iter().sum();
        if total != n_nt {
            return Err(Error::Inconsistent(format!(
                "the topology declares {} nucleotide(s) in {} strand(s) but the coordinates \
                 carry {n_nt}; these are not the same design",
                total,
                h.lengths.len()
            )));
        }
        if let Some(d) = h.declared {
            if d != h.lengths.len() {
                return Err(Error::Inconsistent(format!(
                    "the topology header declares {d} strand(s) but carries {} sequence line(s)",
                    h.lengths.len()
                )));
            }
        }
        let s = Self::from_lengths(&h.lengths, StrandSource::Topology)?;
        if let Some(db) = db_starts {
            if db != s.starts {
                return Err(Error::Inconsistent(format!(
                    "the topology puts strand starts at {:?} and the dot-bracket's separators \
                     put them at {db:?}; one of the two files is not this design's",
                    s.starts
                )));
            }
            if !s.is_single() {
                notices.push(format!(
                    "{} strand(s) from the topology, confirmed by the dot-bracket's separators; \
                     lengths {:?}",
                    s.len(),
                    s.lengths()
                ));
            }
        } else if !s.is_single() {
            notices.push(format!(
                "{} strand(s) from the topology, unchecked (no dot-bracket); lengths {:?}",
                s.len(),
                s.lengths()
            ));
        }
        Ok((s, notices))
    }
}

/// Strand start indices implied by the `&` separators of a `.txt` dot-bracket.
///
/// `&` is a separator, not a particle, so the index of the nucleotide after it is the
/// count of real characters seen so far.
fn dot_bracket_starts(txt: &Path) -> Option<Vec<usize>> {
    let text = std::fs::read_to_string(txt).ok()?;
    let db = crate::io::pyfurnace_pk::structure_from_text(&text)?;
    let mut starts = vec![0usize];
    let mut n = 0usize;
    for c in db.chars() {
        if c == '&' {
            starts.push(n);
        } else {
            n += 1;
        }
    }
    Some(starts)
}

#[cfg(test)]
#[path = "../tests/model_strands.rs"]
mod tests;
