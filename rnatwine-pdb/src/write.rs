//! The PDB writer: fixed-column PDB, chain letters, TER records.
//!
//! Occupancy/B-factor columns carry a QRNAS restraint: occupancy 0.00 fixes an
//! atom, 1.00 (> 0.9999) frees it, and 0 < occ < 1 gives a spring of stiffness
//! `1/B` kcal/mol/A^2. Default write (1.00, 0.00) leaves every atom free.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeMap;
use std::io::Write;

use crate::error::{Error, Result};
use crate::residues::Residue;

/// A per-nucleotide QRNAS positional restraint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Restraint {
    /// Completely fixed. Written as occupancy 0.00.
    Fixed,
    /// A spring of this stiffness, kcal/mol/A^2. Written as occupancy 0.50 with
    /// B = 1/k.
    Spring(f64),
}

/// The chain letters, in order: upper case, then lower, then digits.
///
/// 62 entries; the index is clamped, not wrapped, so strand 63+ all write as `9`.
pub const CHAIN_LETTERS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";

/// Render the ATOM records to a string; returns `(text, n_atoms)`.
///
/// `chain_breaks` gives the FIRST index of each new chain.
#[must_use]
pub fn render_pdb(
    atoms: &[Option<Residue>],
    seq: &[char],
    chain_breaks: &[usize],
    title: &str,
    restraint: &BTreeMap<usize, Restraint>,
) -> (String, usize) {
    let mut s = String::new();
    // Title is truncated to 60 characters (not bytes), matching the file's
    // ASCII assumption.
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
            // A non-positive spring constant is left at the default (free).
            Some(Restraint::Spring(_)) => (1.00, 0.00),
        };
        for (name, xyz) in a {
            n += 1;
            // Element symbol: first alphabetic character of the atom name.
            let el: String = name.chars().filter(char::is_ascii_alphabetic).take(1).collect();
            // Leading space plus left-justify in 3 for names under 4 chars,
            // per the PDB rule for element-symbol-in-column-14 atom names.
            let nm = if name.chars().count() < 4 { format!(" {name:<3}") } else { name.clone() };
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

/// Render the same atoms as mmCIF; returns `(text, n_atoms)`.
///
/// mmCIF because the PDB format cannot represent a large assembly: its chain field is a
/// SINGLE character and [`CHAIN_LETTERS`] clamps at 62, so copy 63 onwards all write as
/// `9` and merge into one chain; its residue field is four digits and wraps at 10000; its
/// atom serial is five and wraps at 100000. A large assembly can hit all three at once,
/// and a reader then sees two copies spliced into one chain with restarted numbering.
///
/// Here the chain label is an arbitrary-length string and both counters are unbounded, so
/// nothing is lost however large the assembly gets. Only coordinates and the chain/residue
/// identity are written; the occupancy/B restraint convention is carried across unchanged
/// so a CIF and a PDB of the same structure say the same thing.
#[must_use]
pub fn render_cif(
    atoms: &[Option<Residue>],
    seq: &[char],
    chain_breaks: &[usize],
    title: &str,
    restraint: &BTreeMap<usize, Restraint>,
) -> (String, usize) {
    let mut s = String::from("data_rnatwine\n#\n");
    let t: String = title.chars().take(200).collect();
    s.push_str(&format!("_struct.title '{}'\n#\n", t.replace('\'', "")));
    s.push_str("loop_\n");
    s.push_str("_atom_site.group_PDB\n");
    s.push_str("_atom_site.id\n");
    s.push_str("_atom_site.type_symbol\n");
    s.push_str("_atom_site.label_atom_id\n");
    s.push_str("_atom_site.label_comp_id\n");
    s.push_str("_atom_site.label_asym_id\n");
    s.push_str("_atom_site.label_entity_id\n");
    s.push_str("_atom_site.label_seq_id\n");
    s.push_str("_atom_site.Cartn_x\n");
    s.push_str("_atom_site.Cartn_y\n");
    s.push_str("_atom_site.Cartn_z\n");
    s.push_str("_atom_site.occupancy\n");
    s.push_str("_atom_site.B_iso_or_equiv\n");
    s.push_str("_atom_site.auth_asym_id\n");
    s.push_str("_atom_site.auth_seq_id\n");
    s.push_str("_atom_site.pdbx_PDB_model_num\n");
    // The chain index is not clamped here: it counts as far as the assembly goes.
    let mut ci = 0usize;
    let mut n = 0usize;
    for (i, a) in atoms.iter().enumerate() {
        let Some(a) = a else { continue };
        if chain_breaks.contains(&i) && i != 0 {
            ci += 1;
        }
        let base = seq.get(i).copied().unwrap_or('A');
        let (occ, bfac) = match restraint.get(&i) {
            None => (1.00, 0.00),
            Some(Restraint::Fixed) => (0.00, 0.00),
            Some(Restraint::Spring(k)) if *k > 0.0 => (0.50, 1.0 / k),
            Some(Restraint::Spring(_)) => (1.00, 0.00),
        };
        // A label that stays unique past 62 chains and reads as the copy it is.
        let asym = format!("{}", ci + 1);
        for (name, xyz) in a {
            n += 1;
            let el: String = name.chars().filter(char::is_ascii_alphabetic).take(1).collect();
            s.push_str(&format!(
                "ATOM {n} {el} {name} {base} {asym} 1 {} {:.3} {:.3} {:.3} {:.2} {:.2} {asym} {} 1\n",
                i + 1,
                xyz[0],
                xyz[1],
                xyz[2],
                occ,
                bfac,
                i + 1
            ));
        }
    }
    s.push_str("#\n");
    (s, n)
}

/// Write mmCIF to `path`; returns the atom count.
///
/// # Errors: [`Error::Io`] if the file cannot be created or written.
pub fn write_cif(
    path: impl AsRef<std::path::Path>,
    atoms: &[Option<Residue>],
    seq: &[char],
    chain_breaks: &[usize],
    title: &str,
    restraint: &BTreeMap<usize, Restraint>,
) -> Result<usize> {
    let path = path.as_ref();
    let (text, n) = render_cif(atoms, seq, chain_breaks, title, restraint);
    let mut fh = std::fs::File::create(path)
        .map_err(|source| Error::Io { path: path.display().to_string(), source })?;
    fh.write_all(text.as_bytes())
        .map_err(|source| Error::Io { path: path.display().to_string(), source })?;
    Ok(n)
}

/// Write ATOM records to `path`; returns the atom count.
///
/// # Errors: [`Error::Io`] if the file cannot be created or written.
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
    let mut fh = std::fs::File::create(path)
        .map_err(|source| Error::Io { path: path.display().to_string(), source })?;
    fh.write_all(text.as_bytes())
        .map_err(|source| Error::Io { path: path.display().to_string(), source })?;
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
        let chains: Vec<char> =
            t.lines().filter(|l| l.starts_with("ATOM")).map(|l| l.as_bytes()[21] as char).collect();
        // A break at index 0 is ignored, so nucleotides 0-1 are chain A and
        // the break at 2 starts chain B.
        assert_eq!(chains, vec!['A', 'A', 'B']);
        assert_eq!(t.matches("TER\n").count(), 2, "one break plus the final TER");
    }

    #[test]
    fn the_restraint_columns_encode_fixed_free_and_spring() {
        let atoms =
            vec![Some(one("P", [0.0; 3])), Some(one("P", [0.0; 3])), Some(one("P", [0.0; 3]))];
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
        let nums: Vec<&str> =
            t.lines().filter(|l| l.starts_with("ATOM")).map(|l| &l[22..26]).collect();
        assert_eq!(nums, vec!["   1", "   3"], "residue numbers follow the index");
    }
}
