//! Writing a design folder: the four files a pyFuRNAce design provides, so an imported
//! structure loads, relaxes and exports like any design.
//!
//! - `<name>.dat`: oxDNA configuration, sites in oxDNA units, `a1`/`a3` unit vectors.
//! - `<name>.top`: new-format topology, one strand per line, 5' to 3'.
//! - `<name>.txt`: `Sequence:`, `Structure:` (dot-bracket, `&` between strands) and
//!   `Pseudoknots info:` (one entry per kissing loop, half-entries for connector sites).
//! - `<name>_forces.txt`: a mutual trap each way for every stem and loop pair.
//!
//! Long-form notes: docs/pdb_import.md

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use crate::geom::Vec3;
use crate::io::infer::InferredLoop;
use crate::{Error, Result};

/// A connector half: a loop site whose partner is on another copy, `(first, last)` inclusive.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HalfLoop {
    pub key: String,
    pub range: (usize, usize),
}

/// Everything a design folder holds, in the written order (strands 5' to 3', consecutive).
#[derive(Debug, Clone, Copy)]
pub struct DesignOut<'a> {
    pub name: &'a str,
    /// One base per nucleotide; `N` and other IUPAC codes for undetermined bases.
    pub seq: &'a [char],
    /// Nucleotides per strand, summing to `seq.len()`.
    pub strand_lengths: &'a [usize],
    pub site_nm: &'a [Vec3],
    pub a1: &'a [Vec3],
    pub a3: &'a [Vec3],
    /// Stem pairs, nested.
    pub stems: &'a [(usize, usize)],
    /// Kissing loops, keyed `1`, `2`, ... in this order.
    pub loops: &'a [InferredLoop],
    /// Connector halves, after the loops.
    pub halves: &'a [HalfLoop],
}

/// The four paths written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DesignPaths {
    pub dat: PathBuf,
    pub top: PathBuf,
    pub txt: PathBuf,
    pub forces: PathBuf,
}

impl DesignOut<'_> {
    fn check(&self) -> Result<()> {
        let n = self.seq.len();
        let bad = |what: &str| Err(Error::Inconsistent(format!("design {}: {what}", self.name)));
        if self.site_nm.len() != n || self.a1.len() != n || self.a3.len() != n {
            return bad("frames and sequence differ in length");
        }
        if self.strand_lengths.iter().sum::<usize>() != n || self.strand_lengths.contains(&0) {
            return bad("strand lengths do not cover the sequence");
        }
        if self
            .stems
            .iter()
            .chain(self.loops.iter().flat_map(|l| l.pairs()).collect::<Vec<_>>().iter())
            .any(|&(i, j)| i >= n || j >= n)
        {
            return bad("a pair beyond the last nucleotide");
        }
        Ok(())
    }

    /// `linked[i]`: `i` and `i + 1` are on one strand.
    #[must_use]
    pub fn linked(&self) -> Vec<bool> {
        let mut l = vec![true; self.seq.len().saturating_sub(1)];
        let mut end = 0;
        for &len in self.strand_lengths {
            end += len;
            if end < self.seq.len() {
                l[end - 1] = false;
            }
        }
        l
    }

    fn with_breaks(&self, text: &str) -> String {
        let chars: Vec<char> = text.chars().collect();
        let mut s = String::new();
        let mut end = 0;
        for (k, &len) in self.strand_lengths.iter().enumerate() {
            if k > 0 {
                s.push('&');
            }
            s.extend(&chars[end..end + len]);
            end += len;
        }
        s
    }
}

/// Write the design folder into `dir` (created if missing), files named after `d.name`.
///
/// # Errors
/// [`Error::Inconsistent`] for inconsistent inputs; [`Error::Io`] for a failed write.
pub fn write_design(dir: &Path, d: &DesignOut) -> Result<DesignPaths> {
    d.check()?;
    std::fs::create_dir_all(dir).map_err(|e| Error::io(dir, e))?;
    let p = |ext: &str| dir.join(format!("{}{ext}", d.name));
    let paths =
        DesignPaths { dat: p(".dat"), top: p(".top"), txt: p(".txt"), forces: p("_forces.txt") };
    let put =
        |path: &Path, text: String| std::fs::write(path, text).map_err(|e| Error::io(path, e));
    put(&paths.dat, render_dat(d))?;
    put(&paths.top, render_top(d))?;
    put(&paths.txt, render_txt(d))?;
    put(&paths.forces, render_forces(d))?;
    Ok(paths)
}

/// The `.dat`: a box three times the structure's extent (at least 100 oxDNA units).
#[must_use]
pub fn render_dat(d: &DesignOut) -> String {
    let inv = 1.0 / crate::units::OXU_TO_NM;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for s in d.site_nm {
        for k in 0..3 {
            lo[k] = lo[k].min(s[k] * inv);
            hi[k] = hi[k].max(s[k] * inv);
        }
    }
    let extent = (0..3).map(|k| hi[k] - lo[k]).fold(0.0_f64, f64::max);
    let b = (3.0 * extent).max(100.0).ceil();
    let mut s = format!("t = 0\nb = {b} {b} {b}\nE = 0 0 0\n");
    let unit = |v: Vec3| {
        let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / m, v[1] / m, v[2] / m]
    };
    for i in 0..d.seq.len() {
        let (x, a1, a3) = (d.site_nm[i], unit(d.a1[i]), unit(d.a3[i]));
        let _ = writeln!(
            s,
            "{:.9} {:.9} {:.9} {:.9} {:.9} {:.9} {:.9} {:.9} {:.9} 0 0 0 0 0 0",
            x[0] * inv,
            x[1] * inv,
            x[2] * inv,
            a1[0],
            a1[1],
            a1[2],
            a3[0],
            a3[1],
            a3[2]
        );
    }
    s
}

/// The new-format `.top`.
#[must_use]
pub fn render_top(d: &DesignOut) -> String {
    let mut s = format!("{} {} 5->3\n", d.seq.len(), d.strand_lengths.len());
    let mut end = 0;
    for &len in d.strand_lengths {
        let strand: String = d.seq[end..end + len].iter().collect();
        let _ = writeln!(s, "{strand} type=RNA circular=false");
        end += len;
    }
    s
}

/// The `.txt`: sequence, dot-bracket and the pseudoknot dictionary.
#[must_use]
pub fn render_txt(d: &DesignOut) -> String {
    let seq: String = d.seq.iter().collect();
    let db = crate::io::infer::dot_bracket(d.seq.len(), d.stems, d.loops, &d.linked());
    let mut pk = String::from("{");
    let mut first = true;
    let mut entry = |pk: &mut String, key: &str, fwd: String, rev: String| {
        if !first {
            pk.push_str(", ");
        }
        first = false;
        let _ = write!(pk, "'{key}': {{'ind_fwd': {fwd}, 'ind_rev': {rev}, 'dE': 1.0}}");
    };
    for (k, l) in d.loops.iter().enumerate() {
        entry(
            &mut pk,
            &(k + 1).to_string(),
            format!("[({}, {})]", l.fwd.0, l.fwd.1),
            format!("[({}, {})]", l.rev.0, l.rev.1),
        );
    }
    for h in d.halves {
        entry(&mut pk, &h.key, format!("[({}, {})]", h.range.0, h.range.1), "[]".into());
    }
    pk.push('}');
    format!(
        ">{}\nSequence:\n{}\nStructure:\n{db}\nPseudoknots info:\n{pk}\n",
        d.name,
        d.with_breaks(&seq)
    )
}

/// The `_forces.txt`: a mutual trap each way per pair, in pyFuRNAce's block form.
#[must_use]
pub fn render_forces(d: &DesignOut) -> String {
    let mut pairs: Vec<(usize, usize)> = d.stems.to_vec();
    pairs.extend(d.loops.iter().flat_map(InferredLoop::pairs));
    pairs.sort_unstable();
    let mut s = String::new();
    for (i, j) in pairs {
        for (a, b) in [(i, j), (j, i)] {
            let _ = write!(
                s,
                "{{\ntype = mutual_trap\nparticle = {a}\nref_particle = {b}\nstiff = 0.09\nstiff_rate = 0\nr0 = 1.2\nrate = 0\nPBC = 1\n}}\n\n"
            );
        }
    }
    s
}

#[cfg(test)]
#[path = "../tests/io_write_design.rs"]
mod tests;
