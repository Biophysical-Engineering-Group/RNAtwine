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

/// Heavy atoms of the heaviest RNA nucleotide (guanosine with its phosphate), the per-residue
/// bound [`pdb_holds`] counts with.
pub const MAX_HEAVY_ATOMS_PER_NT: usize = 23;

/// Whether the PDB format holds a structure of `n_nt` nucleotides on `n_strands` strands with
/// no field clamped or wrapped (see [`render_cif`] for the three limits): one chain letter per
/// strand from [`CHAIN_LETTERS`], residue numbers below 10000, and atom serials below 100000
/// even if every nucleotide were the heaviest and each strand ended with a TER record. When
/// this is false, write mmCIF.
#[must_use]
pub fn pdb_holds(n_nt: usize, n_strands: usize) -> bool {
    n_strands <= CHAIN_LETTERS.len()
        && n_nt < 10_000
        && n_nt * MAX_HEAVY_ATOMS_PER_NT + n_strands < 100_000
}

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
            // The modern names whatever the template or library wrote: `OP1`, `C1'`.
            let name = crate::pdbread::normalize_name(name);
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
            // The modern names, a primed one quoted as PDBx writes it: `OP1`, `"C1'"`.
            let modern = crate::pdbread::normalize_name(name);
            let el: String = modern.chars().filter(char::is_ascii_alphabetic).take(1).collect();
            let name = if modern.contains('\'') { format!("\"{modern}\"") } else { modern };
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

/// The range a PDB coordinate column holds at three decimals (`{:8.3}`), A.
pub const PDB_COORD_RANGE: (f64, f64) = (-999.999, 9999.999);

/// The line a PDB carries when its model was translated to fit the coordinate columns,
/// followed by the translation in A. [`read_shift`] reads it back.
pub const SHIFT_REMARK: &str = "REMARK 999 MODEL TRANSLATED TO FIT THE PDB COLUMNS BY";

/// The translation that fits every coordinate of `atoms` in the PDB columns: `None` when they
/// already fit, as they are; otherwise the one centring the bounding box on the origin, or,
/// along an axis where that does not fit (a span over about 2000 A), on the middle of the
/// columns' range, which holds spans up to about 11000 A.
///
/// # Errors
/// [`Error::Inconsistent`] when the model spans more than the columns hold at all: write
/// `.cif`, which has no such limit.
pub fn pdb_shift(atoms: &[Option<Residue>]) -> Result<Option<[f64; 3]>> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (_, x) in atoms.iter().flatten().flatten() {
        for k in 0..3 {
            lo[k] = lo[k].min(x[k]);
            hi[k] = hi[k].max(x[k]);
        }
    }
    let (min, max) = PDB_COORD_RANGE;
    // Compared at the precision written, so a value that prints as -999.999 fits.
    let fits =
        |v: f64| (v * 1000.0).round() / 1000.0 >= min && (v * 1000.0).round() / 1000.0 <= max;
    if (0..3).all(|k| !lo[k].is_finite() || (fits(lo[k]) && fits(hi[k]))) {
        return Ok(None);
    }
    let mut d: [f64; 3] =
        std::array::from_fn(|k| if lo[k].is_finite() { -0.5 * (lo[k] + hi[k]) } else { 0.0 });
    for k in 0..3 {
        if lo[k].is_finite() && !(fits(lo[k] + d[k]) && fits(hi[k] + d[k])) {
            d[k] = 0.5 * (min + max) - 0.5 * (lo[k] + hi[k]);
        }
    }
    if let Some(k) = (0..3).find(|&k| !(fits(lo[k] + d[k]) && fits(hi[k] + d[k]))) {
        return Err(Error::Inconsistent(format!(
            "the model spans {:.0} A along axis {k}, more than a PDB's coordinate columns hold \
             ({:.0} A); write .cif instead",
            hi[k] - lo[k],
            max - min
        )));
    }
    Ok(Some(d))
}

/// The translation a PDB's [`SHIFT_REMARK`] records, if it carries one.
#[must_use]
pub fn read_shift(text: &str) -> Option<[f64; 3]> {
    let line = text.lines().find(|l| l.starts_with(SHIFT_REMARK))?;
    let v: Vec<f64> =
        line[SHIFT_REMARK.len()..].split_whitespace().filter_map(|t| t.parse().ok()).collect();
    (v.len() >= 3).then(|| [v[0], v[1], v[2]])
}

/// Write ATOM records to `path`; returns the atom count. A model with a coordinate beyond
/// what the columns hold is translated to fit ([`pdb_shift`]) and says so in a
/// [`SHIFT_REMARK`] line after the title.
///
/// # Errors: [`Error::Io`] if the file cannot be created or written; [`Error::Inconsistent`]
/// if the model is too large for a PDB even centered.
pub fn write_pdb(
    path: impl AsRef<std::path::Path>,
    atoms: &[Option<Residue>],
    seq: &[char],
    chain_breaks: &[usize],
    title: &str,
    restraint: &BTreeMap<usize, Restraint>,
) -> Result<usize> {
    let path = path.as_ref();
    let (text, n) = match pdb_shift(atoms)? {
        None => render_pdb(atoms, seq, chain_breaks, title, restraint),
        Some(d) => {
            let moved: Vec<Option<Residue>> = atoms
                .iter()
                .map(|a| {
                    a.as_ref().map(|r| {
                        r.iter()
                            .map(|(n, x)| (n.clone(), std::array::from_fn(|k| x[k] + d[k])))
                            .collect()
                    })
                })
                .collect();
            let (t, n) = render_pdb(&moved, seq, chain_breaks, title, restraint);
            let cut = t.find('\n').map_or(0, |i| i + 1);
            let remark = format!(
                "{SHIFT_REMARK} {:.3} {:.3} {:.3} A; the .cif keeps the model's own frame\n",
                d[0], d[1], d[2]
            );
            (format!("{}{remark}{}", &t[..cut], &t[cut..]), n)
        }
    };
    let mut fh = std::fs::File::create(path)
        .map_err(|source| Error::Io { path: path.display().to_string(), source })?;
    fh.write_all(text.as_bytes())
        .map_err(|source| Error::Io { path: path.display().to_string(), source })?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pdb_holds_a_tile_and_not_an_assembly_past_any_of_its_three_fields() {
        assert!(pdb_holds(720, 1), "a tile");
        assert!(pdb_holds(4_300, 62), "4300 nt on 62 strands fits every field");
        assert!(!pdb_holds(720, 63), "a 63rd strand has no chain letter");
        assert!(!pdb_holds(10_000, 1), "residue 10000 wraps");
        assert!(!pdb_holds(4_400, 1), "4400 nt can pass 99999 atoms");
    }

    #[test]
    fn a_model_beyond_the_columns_is_centred_and_says_so_and_one_within_is_untouched() {
        let at = |v: [f64; 3]| Some(vec![("P".to_string(), v)]);
        let inside = vec![at([-999.999, 0.0, 12.5]), at([9999.999, 3.0, 4.0])];
        assert_eq!(pdb_shift(&inside).expect("fits"), None);
        // Past the columns: 1160 A along y, reaching -1104 A.
        let big = vec![at([-333.1, -1104.4, -132.2]), at([86.4, 55.9, 232.4])];
        let d = pdb_shift(&big).expect("fits once centred").expect("a shift");
        assert!((d[1] - 524.25).abs() < 1e-9 && (d[0] - 123.35).abs() < 1e-9);
        let dir = std::env::temp_dir().join(format!("rnatwine_shift_{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("dir");
        let f = dir.join("big.pdb");
        write_pdb(&f, &big, &['G', 'G'], &[], "t", &BTreeMap::new()).expect("written");
        let text = std::fs::read_to_string(&f).expect("read");
        assert_eq!(text.lines().nth(1).map(|l| l.starts_with(SHIFT_REMARK)), Some(true));
        let back = read_shift(&text).expect("the remark reads back");
        assert!((0..3).all(|k| (back[k] - d[k]).abs() < 1e-3));
        // Every coordinate field is a well-formed number in its own columns.
        for l in text.lines().filter(|l| l.starts_with("ATOM")) {
            for k in 0..3 {
                let s = &l[30 + 8 * k..38 + 8 * k];
                assert!(
                    s.trim().parse::<f64>().is_ok() && s.starts_with(' ') || s.starts_with('-'),
                    "{l}"
                );
            }
        }
        // Too large to centre on the origin: centred in the columns' range instead.
        let wide = vec![at([-1500.0, 0.0, 0.0]), at([1500.0, 0.0, 0.0])];
        let d = pdb_shift(&wide).expect("fits in the range").expect("a shift");
        assert!((d[0] - 0.5 * (PDB_COORD_RANGE.0 + PDB_COORD_RANGE.1)).abs() < 1e-9 && d[1] == 0.0);
        // Larger than the columns hold at all: refused, pointing at .cif.
        let huge = vec![at([-6000.0, 0.0, 0.0]), at([6000.0, 0.0, 0.0])];
        assert!(pdb_shift(&huge).is_err_and(|e| e.to_string().contains(".cif")));
        std::fs::remove_dir_all(&dir).ok();
    }

    fn one(name: &str, v: [f64; 3]) -> Residue {
        vec![(name.to_string(), v)]
    }

    #[test]
    fn atom_names_are_written_in_the_modern_convention_whatever_they_came_in_as() {
        let res: Residue = ["P", "O1P", "O2P", "OP3", "C1*", "O3'"]
            .iter()
            .enumerate()
            .map(|(k, n)| (n.to_string(), [k as f64, 0.0, 0.0]))
            .collect();
        let atoms = vec![Some(res)];
        let (pdb, _) = render_pdb(&atoms, &['A'], &[], "t", &BTreeMap::new());
        let names: Vec<&str> = pdb.lines().skip(1).take(6).map(|l| l[12..16].trim()).collect();
        assert_eq!(names, ["P", "OP1", "OP2", "OP3", "C1'", "O3'"]);
        let (cif, _) = render_cif(&atoms, &['A'], &[], "t", &BTreeMap::new());
        assert!(cif.contains(" OP1 ") && cif.contains(" \"C1'\" ") && !cif.contains("O1P"));
        assert!(!pdb.contains("O1P") && !pdb.contains('*'));
        // And it reads back to the same names.
        let back = crate::pdbread::read_structure(&cif).expect("the CIF reads");
        let read: Vec<&str> = back.residues[0].atoms.iter().map(|(n, _)| n.as_str()).collect();
        assert!(read.contains(&"C1'") && read.contains(&"OP1"), "{read:?}");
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
