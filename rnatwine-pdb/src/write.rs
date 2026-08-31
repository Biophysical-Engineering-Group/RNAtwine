//! The PDB writer.
//!
//! Python: `io/pdb.py::write_pdb`. Fixed-column PDB, chain letters, TER records.
//!
//! # The occupancy and B-factor columns carry a QRNAS restraint
//!
//! Read from QRNAS's source (`tatom.cpp:133-152`) rather than from its manual.
//! With `POSRESTRAINTS=1` in the config, QRNAS reads the two columns as:
//!
//! | occupancy | meaning |
//! |---|---|
//! | 0.00 | atom COMPLETELY FIXED |
//! | 1.00 (> 0.9999) | atom COMPLETELY FREE |
//! | 0 < occ < 1 | spring of stiffness `1/B` kcal/mol/A^2, anchored at the input position |
//!
//! The default write (occupancy 1.00, B 0.00) therefore leaves EVERY atom free,
//! which Python records as wrong for handing a structure to QRNAS: the helices
//! are already correct (upstream figure: 0 of 1794 within-stack steps out of
//! tolerance) and must not be re-minimised, while the junction geometry is
//! exactly what needs refining. [`Restraint`] emits the per-nucleotide weight
//! that says so.
//!
//! The QRNAS column semantics and that 1794 count are UPSTREAM findings
//! transcribed from `io/pdb.py`; this port has not re-measured either.

use std::collections::BTreeMap;
use std::io::Write;

use crate::error::{Error, Result};
use crate::residues::Residue;

/// A per-nucleotide QRNAS positional restraint. Python: the `restraint` dict.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Restraint {
    /// Completely fixed. Written as occupancy 0.00.
    Fixed,
    /// A spring of this stiffness, kcal/mol/A^2. Written as occupancy 0.50 with
    /// B = 1/k.
    Spring(f64),
}

/// The chain letters, in Python's order: upper case, then lower, then digits.
///
/// 62 of them, and the index is clamped rather than wrapped — a design with more
/// than 62 strands writes every strand past the 62nd as `9`, which is Python's
/// behaviour (`min(ci + 1, len(letters) - 1)`) and is reproduced rather than
/// fixed: silently renumbering would break correspondence with a Python export
/// of the same design.
pub const CHAIN_LETTERS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";

/// Render the ATOM records to a string; returns `(text, n_atoms)`.
///
/// Split from [`write_pdb`] so a caller can hash or compare the bytes without
/// touching the filesystem — which is what the parity test does.
///
/// `atoms` is one residue per nucleotide in design order, already in world
/// coordinates and with `'` prime names. `chain_breaks` gives the FIRST index of
/// each new chain, so a multi-strand design is not written as one impossible
/// chain.
#[must_use]
pub fn render_pdb(
    atoms: &[Option<Residue>],
    seq: &[char],
    chain_breaks: &[usize],
    title: &str,
    restraint: &BTreeMap<usize, Restraint>,
) -> (String, usize) {
    let mut s = String::new();
    // Python: `"TITLE     %s\n" % title[:60]` — a CHARACTER slice, and titles
    // here are ASCII paths, so a byte slice would agree; `chars()` is used
    // anyway so a non-ASCII path cannot split a code point.
    let t: String = title.chars().take(60).collect();
    s.push_str(&format!("TITLE     {t}\n"));

    let mut ci = 0usize;
    let mut n = 0usize;
    for (i, a) in atoms.iter().enumerate() {
        let Some(a) = a else { continue };
        if chain_breaks.contains(&i) && i != 0 {
            s.push_str("TER\n");
            ci = (ci + 1).min(CHAIN_LETTERS.len() - 1);
        }
        let base = seq.get(i).copied().unwrap_or('A');
        // occupancy/B carry the QRNAS restraint; 1.00/0.00 is "free".
        let (occ, bfac) = match restraint.get(&i) {
            None => (1.00, 0.00),
            Some(Restraint::Fixed) => (0.00, 0.00),
            Some(Restraint::Spring(k)) if *k > 0.0 => (0.50, 1.0 / k),
            // Python's `elif k_r > 0.0` leaves a non-positive spring at the
            // default; reproduced.
            Some(Restraint::Spring(_)) => (1.00, 0.00),
        };
        for (name, xyz) in a {
            n += 1;
            // Python: `"".join(ch for ch in name if ch.isalpha())[:1]`.
            let el: String = name
                .chars()
                .filter(char::is_ascii_alphabetic)
                .take(1)
                .collect();
            // Python: `(" %-3s" % name) if len(name) < 4 else name`, i.e. a
            // leading space plus left-justified in 3, which is the PDB rule for
            // element-symbol-in-column-14 atom names.
            let nm = if name.chars().count() < 4 {
                format!(" {name:<3}")
            } else {
                name.clone()
            };
            s.push_str(&format!(
                "ATOM  {:5} {:<4} {:>3} {}{:4}    {:8.3}{:8.3}{:8.3}{:6.2}{:6.2}          {:>2}\n",
                n % 100_000,
                nm,
                base,
                CHAIN_LETTERS[ci] as char,
                (i + 1) % 10_000,
                xyz[0],
                xyz[1],
                xyz[2],
                occ,
                bfac,
                el
            ));
        }
    }
    s.push_str("TER\nEND\n");
    (s, n)
}

/// Write ATOM records to `path`; returns the atom count.
///
/// Python: `io/pdb.py::write_pdb`.
///
/// # Errors
///
/// [`Error::Io`] when the file cannot be created or written.
pub fn write_pdb(
    path: impl AsRef<std::path::Path>,
    atoms: &[Option<Residue>],
    seq: &[char],
    chain_breaks: &[usize],
    title: &str,
    restraint: &BTreeMap<usize, Restraint>,
) -> Result<usize> {
    let path = path.as_ref();
    let (text, n) = render_pdb(atoms, seq, chain_breaks, title, restraint);
    let mut fh = std::fs::File::create(path).map_err(|source| Error::Io {
        path: path.display().to_string(),
        source,
    })?;
    fh.write_all(text.as_bytes()).map_err(|source| Error::Io {
        path: path.display().to_string(),
        source,
    })?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one(name: &str, v: [f64; 3]) -> Residue {
        vec![(name.to_string(), v)]
    }

    #[test]
    fn the_atom_record_lands_in_the_right_columns() {
        let atoms = vec![Some(one("C1'", [1.234, -5.678, 90.123]))];
        let (t, n) = render_pdb(&atoms, &['G'], &[], "t", &BTreeMap::new());
        assert_eq!(n, 1);
        let line = t.lines().nth(1).expect("the ATOM record");
        // PDB fixed columns, 0-based: name 12..16, resname 17..20, chain 21,
        // resnum 22..26, x/y/z 30..38/38..46/46..54, occ 54..60, B 60..66.
        assert_eq!(&line[0..6], "ATOM  ");
        assert_eq!(&line[12..16], " C1'");
        assert_eq!(&line[17..20], "  G");
        assert_eq!(&line[21..22], "A");
        assert_eq!(&line[22..26], "   1");
        assert_eq!(&line[30..38], "   1.234");
        assert_eq!(&line[38..46], "  -5.678");
        assert_eq!(&line[46..54], "  90.123");
        assert_eq!(&line[54..60], "  1.00");
        assert_eq!(&line[60..66], "  0.00");
        assert_eq!(line.trim_end().chars().last(), Some('C'), "element symbol");
        assert!(t.ends_with("TER\nEND\n"));
    }

    #[test]
    fn a_chain_break_emits_ter_and_advances_the_letter() {
        let atoms = vec![
            Some(one("P", [0.0; 3])),
            Some(one("P", [1.0, 0.0, 0.0])),
            Some(one("P", [2.0, 0.0, 0.0])),
        ];
        let (t, n) = render_pdb(&atoms, &['A'; 3], &[0, 2], "t", &BTreeMap::new());
        assert_eq!(n, 3);
        let chains: Vec<char> = t
            .lines()
            .filter(|l| l.starts_with("ATOM"))
            .map(|l| l.as_bytes()[21] as char)
            .collect();
        // A break at index 0 is ignored (`and i`), so nucleotides 0-1 are chain
        // A and the break at 2 starts chain B.
        assert_eq!(chains, vec!['A', 'A', 'B']);
        assert_eq!(
            t.matches("TER\n").count(),
            2,
            "one break plus the final TER"
        );
    }

    #[test]
    fn the_restraint_columns_encode_fixed_free_and_spring() {
        let atoms = vec![
            Some(one("P", [0.0; 3])),
            Some(one("P", [0.0; 3])),
            Some(one("P", [0.0; 3])),
        ];
        let mut r = BTreeMap::new();
        r.insert(0, Restraint::Fixed);
        r.insert(2, Restraint::Spring(4.0));
        let (t, _) = render_pdb(&atoms, &['A'; 3], &[], "t", &r);
        let cols: Vec<(String, String)> = t
            .lines()
            .filter(|l| l.starts_with("ATOM"))
            .map(|l| (l[54..60].to_string(), l[60..66].to_string()))
            .collect();
        assert_eq!(cols[0], ("  0.00".into(), "  0.00".into()), "fixed");
        assert_eq!(cols[1], ("  1.00".into(), "  0.00".into()), "free");
        assert_eq!(cols[2], ("  0.50".into(), "  0.25".into()), "spring 1/k");
    }

    #[test]
    fn an_unplaced_nucleotide_is_skipped_without_shifting_the_numbering() {
        let atoms = vec![Some(one("P", [0.0; 3])), None, Some(one("P", [0.0; 3]))];
        let (t, n) = render_pdb(&atoms, &['A'; 3], &[], "t", &BTreeMap::new());
        assert_eq!(n, 2);
        let nums: Vec<&str> = t
            .lines()
            .filter(|l| l.starts_with("ATOM"))
            .map(|l| &l[22..26])
            .collect();
        assert_eq!(
            nums,
            vec!["   1", "   3"],
            "residue numbers follow the index"
        );
    }
}
