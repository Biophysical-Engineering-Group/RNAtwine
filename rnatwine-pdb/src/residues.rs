//! The residue libraries, embedded — no filesystem dependency.
//!
//! Sources: the C1'-centered monomer table and two vendored PDB files, pulled
//! in via `include_str!` so a missing asset fails the build, not a lookup at
//! runtime.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeMap;

use rnatwine_core::analysis::helixfit::{load_rnalib, RNA_LIB_PDB};
use rnatwine_core::geom::Vec3;

use crate::error::{Error, Result};

/// The full-atom motif library: hairpins, kissing loops, crossovers, aptamers.
pub const RNA_LIB_FULL_PDB: &str = include_str!("../../rnatwine-core/assets/RNA_lib_full.pdb");

/// The monomer library, re-exported so a caller need not know it lives in core.
pub const RNA_LIB_PDB_TEXT: &str = RNA_LIB_PDB;

/// One residue: atom name -> coordinate, **in insertion order**.
///
/// Order is load-bearing: ATOM records emit in insertion order.
pub type Residue = Vec<(String, Vec3)>;

/// Normalise `*` to `'` in an atom name.
///
/// Library uses `C1*`, deposited files use `C1'`; an exact-match filter on
/// the wrong form returns nothing silently.
#[must_use]
pub fn prime(name: &str) -> String {
    name.replace('*', "'")
}

/// Inverse of [`prime`], for the one caller that needs it.
///
/// Converts back to `*` form where a downstream index expects `C1*`.
#[must_use]
pub fn unprime(name: &str) -> String {
    name.replace('\'', "*")
}

/// Map a sequence character to a library residue key, defaulting to `A` for
/// characters in neither the library nor the ambiguity table.
#[must_use]
pub fn lib_base(base: char) -> char {
    let b = base.to_ascii_uppercase();
    match b {
        'A' | 'C' | 'G' | 'U' => b,
        'N' | 'R' | 'M' | 'W' => 'A',
        'K' | 'S' => 'G',
        'Y' => 'C',
        _ => 'A',
    }
}

/// Watson-Crick complement.
///
/// Ambiguity codes map to themselves (`N -> N`), never raising.
#[must_use]
pub fn rna_comp(base: char) -> Option<char> {
    match base.to_ascii_uppercase() {
        'A' => Some('U'),
        'U' => Some('A'),
        'G' => Some('C'),
        'C' => Some('G'),
        'N' => Some('N'),
        'K' => Some('K'),
        _ => None,
    }
}

/// Sugar and backbone atoms, shared by every base.
///
/// Everything else is base ring; both prime notations are listed so membership
/// tests work pre-normalisation.
pub const SUGAR_ATOMS: [&str; 23] = [
    "P", "O1P", "O2P", "OP1", "OP2", "O5*", "C5*", "C4*", "O4*", "C3*", "O3*", "C2*", "O2*", "C1*",
    "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'",
];

/// True when `name` is a sugar/backbone atom rather than base ring.
#[must_use]
pub fn is_sugar(name: &str) -> bool {
    SUGAR_ATOMS.contains(&name)
}

/// Base ring atoms, for planarity checks and centroid comparisons.
#[must_use]
pub fn ring(base: char) -> &'static [&'static str] {
    match base {
        'A' | 'G' => &["N9", "C8", "N7", "C5", "C4", "N3", "C2", "N1", "C6"],
        'C' | 'U' => &["N1", "C2", "N3", "C4", "C5", "C6"],
        _ => &[],
    }
}

/// The C1'-centered monomer library, in `*` notation and library atom order.
///
/// Cannot fail for the shipped asset (a test asserts this).
pub fn rnalib() -> Result<BTreeMap<char, Residue>> {
    let lib = load_rnalib().map_err(Error::Core)?;
    let mut out: BTreeMap<char, Residue> = BTreeMap::new();
    for (b, atoms) in lib {
        // `load_rnalib` normalises names to `'`; the monomer table's own
        // notation is `*`, and `stack_atoms` indexes `C1*`, so restore it here.
        out.insert(b, atoms.into_iter().map(|a| (unprime(&a.name), a.xyz)).collect());
    }
    Ok(out)
}

/// The monomer for `base`, with `'` prime names, as the placement passes want it.
///
/// Propagates [`rnalib`]'s errors.
pub fn monomer_primed(lib: &BTreeMap<char, Residue>, base: char) -> Result<Residue> {
    let b = lib_base(base);
    lib.get(&b)
        .map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect())
        .ok_or_else(|| Error::Library(format!("base {b:?} is not in the monomer library")))
}

/// Look an atom up in a residue by name. `None` when absent.
#[must_use]
pub fn atom<'a>(res: &'a [(String, Vec3)], name: &str) -> Option<&'a Vec3> {
    res.iter().find(|(a, _)| a == name).map(|(_, v)| v)
}

/// Look an atom up under either prime notation, so a missed site cannot
/// silently read `None`.
#[must_use]
pub fn atom_either<'a>(res: &'a [(String, Vec3)], name: &str) -> Option<&'a Vec3> {
    atom(res, name).or_else(|| atom(res, &prime(name))).or_else(|| atom(res, &unprime(name)))
}

/// Insert or overwrite an atom, preserving insertion order for new names.
pub fn set_atom(res: &mut Residue, name: &str, v: Vec3) {
    if let Some(slot) = res.iter_mut().find(|(a, _)| a == name) {
        slot.1 = v;
    } else {
        res.push((name.to_string(), v));
    }
}

/// True when any atom name in `res` carries the `*` notation.
#[must_use]
pub fn uses_asterisk(res: &[(String, Vec3)]) -> bool {
    res.iter().any(|(a, _)| a.contains('*'))
}

// ── the full-atom motif library ─────────────────────────────────────────────
/// Every threaded variant: `chain -> resnum -> base_type -> residue`.
pub type LibraryVariants = BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>;

/// Every threaded variant: `chain -> resnum -> base_type -> residue`.
///
/// Keyed by `(chain, resnum, restype)`, not `(chain, resnum)`, to avoid merging.
pub fn library_variants(text: &str) -> Result<LibraryVariants> {
    let mut per: LibraryVariants = BTreeMap::new();
    for (ln, line) in text.lines().enumerate() {
        let Some((ch, rn, rt, name, xyz)) = parse_atom_line(line, ln)? else {
            continue;
        };
        let slot = per.entry(ch).or_default().entry(rn).or_default().entry(rt).or_default();
        set_atom(slot, &name, xyz);
    }
    Ok(per)
}

/// `chain -> [residue]` in FILE ORDER, one residue per residue number.
///
/// `base` picks the variant at multi-variant positions; default keeps the
/// first type seen in the file, not alphabetical order.
pub fn library_chains(text: &str, base: Option<char>) -> Result<BTreeMap<char, Vec<Residue>>> {
    // (chain, resnum) -> types in first-seen order; and the residues themselves.
    let mut per: BTreeMap<char, BTreeMap<i32, Vec<(String, Residue)>>> = BTreeMap::new();
    let mut order: BTreeMap<char, Vec<i32>> = BTreeMap::new();
    for (ln, line) in text.lines().enumerate() {
        let Some((ch, rn, rt, name, xyz)) = parse_atom_line(line, ln)? else {
            continue;
        };
        let by_rn = per.entry(ch).or_default().entry(rn).or_default();
        if let Some(slot) = by_rn.iter_mut().find(|(t, _)| *t == rt) {
            set_atom(&mut slot.1, &name, xyz);
        } else {
            by_rn.push((rt, vec![(name, xyz)]));
        }
        let ord = order.entry(ch).or_default();
        if !ord.contains(&rn) {
            ord.push(rn);
        }
    }
    let mut out: BTreeMap<char, Vec<Residue>> = BTreeMap::new();
    for (ch, rns) in order {
        let by_rn = &per[&ch];
        let mut rows = Vec::with_capacity(rns.len());
        for rn in rns {
            let variants = &by_rn[&rn];
            let pick = base
                .and_then(|b| {
                    let key = b.to_string();
                    variants.iter().find(|(t, _)| *t == key)
                })
                .unwrap_or(&variants[0]);
            rows.push(pick.1.clone());
        }
        out.insert(ch, rows);
    }
    Ok(out)
}

/// Residues in FILE ORDER as `(residues, base_types)`, filtered to `keep`.
///
/// Order of appearance, not residue number.
pub fn read_pdb_residues(text: &str, keep: &str) -> Result<(Vec<Residue>, Vec<String>)> {
    let mut res: Vec<Residue> = Vec::new();
    let mut typ: Vec<String> = Vec::new();
    let mut seen: Vec<(char, i32)> = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let Some((ch, rn, rt, name, xyz)) = parse_atom_line(line, ln)? else {
            continue;
        };
        // `keep` matches as a substring, so a residue name can be excluded if it's a substring of `keep`.
        if !keep.is_empty() && !keep.contains(&rt) {
            continue;
        }
        let key = (ch, rn);
        if !seen.contains(&key) {
            seen.push(key);
            res.push(Vec::new());
            typ.push(rt);
        }
        let last = res.len() - 1;
        set_atom(&mut res[last], &name, xyz);
    }
    Ok((res, typ))
}

/// The residues of a named KL motif, in chain order.
///
/// Returns the FULL chain; callers split anchor pair vs motif body via [`crate::kl::KL_MOTIFS`].
#[must_use]
pub fn motif_residues<'a>(
    name: &str,
    chains: &'a BTreeMap<char, Vec<Residue>>,
) -> Option<&'a Vec<Residue>> {
    let (ch, _, _) = crate::kl::kl_motif(name)?;
    chains.get(&ch)
}

/// One ATOM/HETATM record: chain, residue number, residue name, atom name and position.
type AtomRecord = (char, i32, String, String, Vec3);

/// Parse one PDB ATOM/HETATM record. `Ok(None)` for any other line.
///
/// Fixed-column per the PDB spec, byte-indexed since PDB is ASCII by definition.
fn parse_atom_line(line: &str, ln: usize) -> Result<Option<AtomRecord>> {
    if !(line.starts_with("ATOM") || line.starts_with("HETATM")) {
        return Ok(None);
    }
    let b = line.as_bytes();
    if b.len() < 54 {
        return Err(Error::Library(format!(
            "line {}: {} columns, need >= 54 for x/y/z",
            ln + 1,
            b.len()
        )));
    }
    let f = |lo: usize, hi: usize| -> Result<f64> {
        std::str::from_utf8(&b[lo..hi])
            .ok()
            .and_then(|s| s.trim().parse::<f64>().ok())
            .ok_or_else(|| Error::Library(format!("line {}: bad float in cols {lo}..{hi}", ln + 1)))
    };
    let ch = b[21] as char;
    let rn = std::str::from_utf8(&b[22..26])
        .ok()
        .and_then(|s| s.trim().parse::<i32>().ok())
        .ok_or_else(|| Error::Library(format!("line {}: bad residue number", ln + 1)))?;
    let rt = String::from_utf8_lossy(&b[17..20]).trim().to_string();
    let name = prime(String::from_utf8_lossy(&b[12..16]).trim());
    Ok(Some((ch, rn, rt, name, [f(30, 38)?, f(38, 46)?, f(46, 54)?])))
}

#[cfg(test)]
#[path = "tests/residues.rs"]
mod tests;
