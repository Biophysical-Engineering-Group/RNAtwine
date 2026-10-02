//! Reading an atomistic RNA structure, PDB or mmCIF, into residues for import.
//!
//! Atom names are normalized to the modern convention (`O3*` -> `O3'`, `O1P` -> `OP1`). Only
//! the first model and each atom's first alternate location are kept, hydrogens and waters are
//! dropped, and common modified nucleotides read as their parent base. Everything else is kept
//! as a ligand, so it can travel with the structure. Residues stay in file order.
//!
//! Long-form notes: docs/pdb_import.md

use rnatwine_core::geom::Vec3;

use crate::residues::Residue;
use crate::{Error, Result};

/// Where a residue came from: enough to write it back under its own numbering.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceId {
    /// Chain identifier (author chain in mmCIF).
    pub chain: String,
    /// Residue number (author numbering in mmCIF).
    pub number: i64,
    /// Insertion code, blank when none.
    pub icode: char,
    /// Residue name as written.
    pub name: String,
}

/// A nucleotide as read: its parent base and heavy atoms under normalized names.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadResidue {
    pub id: SourceId,
    /// `A`, `C`, `G` or `U`.
    pub base: char,
    pub atoms: Residue,
}

/// A non-nucleotide residue kept as a passenger: atom name, element, position.
#[derive(Debug, Clone, PartialEq)]
pub struct Ligand {
    pub id: SourceId,
    pub atoms: Vec<(String, String, Vec3)>,
}

/// A structure as read.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReadStructure {
    /// Nucleotides, in file order.
    pub residues: Vec<ReadResidue>,
    /// Everything else except water.
    pub ligands: Vec<Ligand>,
    /// What the reader changed or dropped, one line each.
    pub notes: Vec<String>,
    /// Modified nucleotides read as their parent base: residue name -> (parent base, count).
    /// Names the table does not know are identified from their atoms ([`base_from_atoms`]).
    pub modified: std::collections::BTreeMap<String, (char, usize)>,
}

/// One atom record, whichever format it came from.
struct Atom {
    name: String,
    element: String,
    alt: char,
    resname: String,
    chain: String,
    number: i64,
    icode: char,
    x: Vec3,
}

/// The parent base of a residue name, and whether the name is a modified nucleotide.
#[must_use]
pub fn parent_base(resname: &str) -> Option<(char, bool)> {
    let r = resname.trim().to_ascii_uppercase();
    let std = match r.as_str() {
        "A" | "RA" | "ADE" | "RA5" | "RA3" => Some('A'),
        "C" | "RC" | "CYT" | "RC5" | "RC3" => Some('C'),
        "G" | "RG" | "GUA" | "RG5" | "RG3" => Some('G'),
        "U" | "RU" | "URA" | "URI" | "RU5" | "RU3" => Some('U'),
        _ => None,
    };
    if let Some(b) = std {
        return Some((b, false));
    }
    // Modified nucleotides and 5' nucleotide phosphates common in deposits.
    let m = match r.as_str() {
        "1MA" | "2MA" | "6MA" | "A2M" | "MIA" | "ATP" | "ADP" | "AMP" => 'A',
        "5MC" | "OMC" | "CTP" | "CDP" | "CMP" => 'C',
        "1MG" | "2MG" | "7MG" | "M2G" | "OMG" | "GTP" | "GDP" | "GMP" | "YYG" => 'G',
        // B8H: N1-methylpseudouridine
        "PSU" | "B8H" | "5MU" | "H2U" | "4SU" | "OMU" | "UTP" | "UDP" | "UMP" => 'U',
        _ => return None,
    };
    Some((m, true))
}

/// Whether a residue is a pseudouridine: a C-nucleoside whose base joins C1' at C5, uridine
/// turned over about its N3-C6 axis (PSU; B8H, N1-methylpseudouridine).
#[must_use]
pub fn is_pseudouridine(resname: &str) -> bool {
    matches!(resname.trim().to_ascii_uppercase().as_str(), "PSU" | "B8H")
}

/// An atom name in the modern convention.
#[must_use]
pub fn normalize_name(name: &str) -> String {
    let n = name.trim().replace('*', "'");
    match n.as_str() {
        "O1P" => "OP1".to_string(),
        "O2P" => "OP2".to_string(),
        "O3P" => "OP3".to_string(),
        _ => n,
    }
}

fn is_hydrogen(name: &str, element: &str) -> bool {
    let e = element.trim();
    if !e.is_empty() {
        return e.eq_ignore_ascii_case("H") || e.eq_ignore_ascii_case("D");
    }
    name.trim_start_matches(|c: char| c.is_ascii_digit()).starts_with(['H', 'D'])
}

fn is_water(resname: &str) -> bool {
    matches!(resname.trim().to_ascii_uppercase().as_str(), "HOH" | "WAT" | "DOD" | "H2O")
}

/// Read a structure, PDB or mmCIF by content.
///
/// # Errors
/// [`Error::Inconsistent`] when the text holds no atom records or a coordinate does not parse.
pub fn read_structure(text: &str) -> Result<ReadStructure> {
    let is_cif = text.lines().any(|l| l.starts_with("_atom_site."));
    let atoms = if is_cif { cif_atoms(text)? } else { pdb_atoms(text)? };
    if atoms.is_empty() {
        return Err(Error::Inconsistent("no atom records".into()));
    }
    Ok(group(atoms))
}

fn pdb_atoms(text: &str) -> Result<Vec<Atom>> {
    let mut out = Vec::new();
    for (k, l) in text.lines().enumerate() {
        if l.starts_with("ENDMDL") {
            break;
        }
        if !(l.starts_with("HETATM") || l.starts_with("ATOM")) || l.len() < 54 {
            continue;
        }
        let col = |a: usize, b: usize| l.get(a..b.min(l.len())).unwrap_or("");
        let f = |a: usize, b: usize| {
            col(a, b).trim().parse::<f64>().map_err(|_| {
                Error::Inconsistent(format!("line {}: coordinate {:?}", k + 1, col(a, b)))
            })
        };
        out.push(Atom {
            name: col(12, 16).trim().to_string(),
            element: col(76, 78).trim().to_string(),
            alt: col(16, 17).chars().next().unwrap_or(' '),
            resname: col(17, 20).trim().to_string(),
            chain: col(21, 22).trim().to_string(),
            number: col(22, 26).trim().parse().unwrap_or(0),
            icode: col(26, 27).chars().next().unwrap_or(' '),
            x: [f(30, 38)?, f(38, 46)?, f(46, 54)?],
        });
    }
    Ok(out)
}

/// Whitespace-separated mmCIF tokens with `'...'` and `"..."` quoting: a quote closes only
/// when whitespace or the end of the line follows it, so `"O3'"` is one token.
fn cif_tokens(line: &str) -> Vec<String> {
    let b: Vec<char> = line.chars().collect();
    let (mut out, mut i) = (Vec::new(), 0);
    while i < b.len() {
        if b[i].is_whitespace() {
            i += 1;
            continue;
        }
        if b[i] == '\'' || b[i] == '"' {
            let q = b[i];
            let mut j = i + 1;
            while j < b.len() && !(b[j] == q && (j + 1 == b.len() || b[j + 1].is_whitespace())) {
                j += 1;
            }
            out.push(b[i + 1..j.min(b.len())].iter().collect());
            i = j + 1;
        } else {
            let mut j = i;
            while j < b.len() && !b[j].is_whitespace() {
                j += 1;
            }
            out.push(b[i..j].iter().collect());
            i = j;
        }
    }
    out
}

fn cif_atoms(text: &str) -> Result<Vec<Atom>> {
    let lines: Vec<&str> = text.lines().collect();
    let Some(first) = lines.iter().position(|l| l.starts_with("_atom_site.")) else {
        return Ok(Vec::new());
    };
    let mut cols = Vec::new();
    let mut k = first;
    while k < lines.len() && lines[k].starts_with("_atom_site.") {
        cols.push(lines[k].trim()["_atom_site.".len()..].to_string());
        k += 1;
    }
    let ix = |names: &[&str]| names.iter().find_map(|n| cols.iter().position(|c| c == n));
    let need = |names: &[&str]| {
        ix(names).ok_or_else(|| Error::Inconsistent(format!("mmCIF atom_site lacks {}", names[0])))
    };
    let (i_x, i_y, i_z) = (need(&["Cartn_x"])?, need(&["Cartn_y"])?, need(&["Cartn_z"])?);
    let i_name = need(&["auth_atom_id", "label_atom_id"])?;
    let i_res = need(&["auth_comp_id", "label_comp_id"])?;
    let i_chain = need(&["auth_asym_id", "label_asym_id"])?;
    let i_num = need(&["auth_seq_id", "label_seq_id"])?;
    let (i_el, i_alt) = (ix(&["type_symbol"]), ix(&["label_alt_id"]));
    let (i_ins, i_model) = (ix(&["pdbx_PDB_ins_code"]), ix(&["pdbx_PDB_model_num"]));
    let (mut out, mut row, mut model0) = (Vec::new(), Vec::<String>::new(), None::<String>);
    for l in &lines[k..] {
        let t = l.trim_start();
        if t.starts_with('_')
            || t.starts_with("loop_")
            || t.starts_with('#')
            || t.starts_with("data_")
        {
            break;
        }
        row.extend(cif_tokens(l));
        if row.len() < cols.len() {
            continue;
        }
        let r = std::mem::take(&mut row);
        let get = |i: Option<usize>| i.map(|i| r[i].as_str()).filter(|v| *v != "?" && *v != ".");
        if let Some(m) = get(i_model) {
            if model0.get_or_insert_with(|| m.to_string()) != m {
                continue;
            }
        }
        let f = |i: usize| {
            r[i].parse::<f64>()
                .map_err(|_| Error::Inconsistent(format!("mmCIF coordinate {:?}", r[i])))
        };
        out.push(Atom {
            name: r[i_name].clone(),
            element: get(i_el).unwrap_or("").to_string(),
            alt: get(i_alt).and_then(|a| a.chars().next()).unwrap_or(' '),
            resname: r[i_res].clone(),
            chain: r[i_chain].clone(),
            number: r[i_num].parse().unwrap_or(0),
            icode: get(i_ins).and_then(|a| a.chars().next()).unwrap_or(' '),
            x: [f(i_x)?, f(i_y)?, f(i_z)?],
        });
    }
    Ok(out)
}

/// Atoms into residues, in file order: a new residue wherever chain, number, insertion code
/// or name changes.
fn group(atoms: Vec<Atom>) -> ReadStructure {
    let mut s = ReadStructure::default();
    let (mut n_h, mut n_water, mut n_alt) = (0usize, 0usize, 0usize);
    let mut modified: std::collections::BTreeMap<String, (char, usize)> = Default::default();
    let mut key: Option<(String, i64, char, String)> = None;
    let mut alt_kept: Option<char> = None;
    // File order across nucleotides and ligands: (is a nucleotide, index in its list).
    let mut order: Vec<(bool, usize)> = Vec::new();
    for a in atoms {
        if is_water(&a.resname) {
            n_water += 1;
            continue;
        }
        if is_hydrogen(&a.name, &a.element) {
            n_h += 1;
            continue;
        }
        let k = (a.chain.clone(), a.number, a.icode, a.resname.clone());
        let fresh = key.as_ref() != Some(&k);
        if fresh {
            key = Some(k);
            alt_kept = None;
            let id = SourceId {
                chain: a.chain.clone(),
                number: a.number,
                icode: a.icode,
                name: a.resname.clone(),
            };
            match parent_base(&a.resname) {
                Some((base, m)) => {
                    if m {
                        modified.entry(a.resname.clone()).or_insert((base, 0)).1 += 1;
                    }
                    order.push((true, s.residues.len()));
                    s.residues.push(ReadResidue { id, base, atoms: Vec::new() });
                }
                None => {
                    order.push((false, s.ligands.len()));
                    s.ligands.push(Ligand { id, atoms: Vec::new() });
                }
            }
        }
        if a.alt != ' ' && *alt_kept.get_or_insert(a.alt) != a.alt {
            n_alt += 1;
            continue;
        }
        let polymer = parent_base(&a.resname).is_some();
        if polymer {
            let r = s.residues.last_mut().expect("opened above");
            let name = normalize_name(&a.name);
            if r.atoms.iter().any(|(n, _)| *n == name) {
                n_alt += 1;
                continue;
            }
            r.atoms.push((name, a.x));
        } else {
            let lg = s.ligands.last_mut().expect("opened above");
            lg.atoms.push((a.name.clone(), a.element.clone(), a.x));
        }
    }
    // A residue the table does not name but whose atoms make a nucleotide (a sugar with its
    // phosphate link and a base the atoms identify) is that nucleotide, modified.
    let mut inferred: std::collections::BTreeMap<String, (char, usize)> = Default::default();
    let (residues, ligands) = (std::mem::take(&mut s.residues), std::mem::take(&mut s.ligands));
    let mut residues: Vec<Option<ReadResidue>> = residues.into_iter().map(Some).collect();
    let mut ligands: Vec<Option<Ligand>> = ligands.into_iter().map(Some).collect();
    for (is_nt, i) in order {
        if is_nt {
            s.residues.push(residues[i].take().expect("each once"));
            continue;
        }
        let lg = ligands[i].take().expect("each once");
        let mut atoms: Residue = Vec::new();
        for (n, _, x) in &lg.atoms {
            let name = normalize_name(n);
            if !atoms.iter().any(|(m, _)| *m == name) {
                atoms.push((name, *x));
            }
        }
        match base_from_atoms(&atoms) {
            Some(base) => {
                inferred.entry(lg.id.name.clone()).or_insert((base, 0)).1 += 1;
                s.residues.push(ReadResidue { id: lg.id, base, atoms });
            }
            None => s.ligands.push(lg),
        }
    }
    if n_h > 0 {
        s.notes.push(format!("{n_h} hydrogen atoms dropped"));
    }
    if n_water > 0 {
        s.notes.push(format!("{n_water} water atoms dropped"));
    }
    if n_alt > 0 {
        s.notes.push(format!("{n_alt} alternate-location atoms dropped (the first kept)"));
    }
    for (name, (base, n)) in &modified {
        s.notes.push(format!("{n} {name} read as its parent base ({base})"));
    }
    for (name, (base, n)) in &inferred {
        s.notes.push(format!(
            "{n} {name} read as {base}: not a known modification, identified from its atoms"
        ));
    }
    modified.extend(inferred);
    s.modified = modified;
    s
}

/// The base a residue's atoms make, when they make a nucleotide: a furanose (C1', C4', O4')
/// joined into the backbone (P or O3'), on a purine (N9, C8, N7; A by N6, G by O6) or a
/// pyrimidine ring (N1, C2, N3, C4, C5, C6; C by N4, U by O4). Names are normalized. `None`
/// for anything else, so ions, ligands and caps stay ligands.
#[must_use]
pub fn base_from_atoms(atoms: &Residue) -> Option<char> {
    let has = |n: &str| atoms.iter().any(|(m, _)| m == n);
    let sugar = has("C1'") && has("C4'") && has("O4'") && (has("P") || has("O3'"));
    if !sugar {
        return None;
    }
    if has("N9") && has("C8") && has("N7") {
        return match (has("N6"), has("O6")) {
            (true, false) => Some('A'),
            (_, true) => Some('G'),
            _ => None,
        };
    }
    let ring = ["N1", "C2", "N3", "C4", "C5", "C6"].iter().all(|n| has(n));
    if !ring {
        return None;
    }
    match (has("N4"), has("O4")) {
        (true, _) => Some('C'),
        (false, true) => Some('U'),
        _ => None,
    }
}

#[cfg(test)]
#[path = "tests/pdbread.rs"]
mod tests;
