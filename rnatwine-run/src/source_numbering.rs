//! Write an imported design's own chain IDs and residue numbers back into an exported
//! structure, and carry its ligands with their pockets, so the rebuild compares residue for
//! residue with the input in ChimeraX or ISOLDE.
//!
//! Reads the manifest beside the design (`<stem>.import.toml`: `origin`, one `"chain:number
//! name"` per design index, and `[[ligand]]` with each ligand's `contacts` and `carry_by`) and
//! the ligand side file (`<stem>.ligands.pdb`, the input frame). A ligand is carried by the
//! superposition of its `carry_by` sites (its lock's, the frame its pocket's grafted atoms use)
//! from their imported positions to the exported ones, so it moves with the pocket. Applied after the writer, like the provenance stamp:
//! the writer's own output stays byte for byte what its tests pin.
//!
//! Long-form notes: docs/pdb_import.md

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rnatwine_core::geom::{Positions, Vec3};

/// One residue's identity in the input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceResidue {
    pub chain: String,
    pub number: i64,
    pub icode: char,
}

/// A ligand as read, with its pocket's design indices.
#[derive(Debug, Clone, PartialEq)]
pub struct CarriedLigand {
    pub name: String,
    pub chain: String,
    pub number: i64,
    pub icode: char,
    /// `(atom name, element, input-frame A)`.
    pub atoms: Vec<(String, String, Vec3)>,
    /// The design indices whose superposition carries it: its lock's sites, or its contacts.
    pub pocket: Vec<usize>,
}

/// What an imported design's manifest says about its numbering and ligands.
#[derive(Debug, Clone, PartialEq)]
pub struct SourceNumbering {
    pub residues: Vec<SourceResidue>,
    pub ligands: Vec<CarriedLigand>,
}

/// What [`apply`] did.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Applied {
    pub n_residues: usize,
    pub n_ligands: usize,
    pub n_ligand_atoms: usize,
}

/// The manifest beside `dat`.
#[must_use]
pub fn manifest_beside(dat: &Path) -> PathBuf {
    let stem = dat.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    dat.with_file_name(format!("{stem}.import.toml"))
}

/// Parse `"chain:number[icode] name"`.
fn parse_origin(s: &str) -> Option<SourceResidue> {
    let id = s.split_whitespace().next()?;
    let (chain, rest) = id.rsplit_once(':')?;
    let digits_end = rest
        .char_indices()
        .find(|&(k, c)| !(c.is_ascii_digit() || (k == 0 && c == '-')))
        .map_or(rest.len(), |(k, _)| k);
    let number = rest[..digits_end].parse().ok()?;
    let icode = rest[digits_end..].chars().next().unwrap_or(' ');
    Some(SourceResidue { chain: chain.to_string(), number, icode })
}

/// Read the numbering and ligands of the imported design whose `.dat` is `dat`. A design
/// imported from an oxRNA configuration has neither.
///
/// # Errors
/// No manifest beside the design (it was not imported), or a manifest or ligand file that
/// does not read.
pub fn read(dat: &Path) -> Result<SourceNumbering> {
    let mpath = manifest_beside(dat);
    if !mpath.exists() {
        bail!("{} is not an imported design: no {} beside it", dat.display(), mpath.display());
    }
    let text =
        std::fs::read_to_string(&mpath).with_context(|| format!("reading {}", mpath.display()))?;
    let t: toml::Table = text.parse().with_context(|| format!("parsing {}", mpath.display()))?;
    let origin = t
        .get("origin")
        .and_then(toml::Value::as_array)
        .context("the manifest has no origin map")?;
    // An oxRNA configuration's import names each nucleotide by its place in the
    // configuration (`config N`): there is no input numbering to restore, and no ligands.
    if !origin.is_empty()
        && origin.iter().all(|v| v.as_str().is_some_and(|s| s.starts_with("config ")))
    {
        return Ok(SourceNumbering { residues: Vec::new(), ligands: Vec::new() });
    }
    let residues = origin
        .iter()
        .enumerate()
        .map(|(k, v)| {
            v.as_str()
                .and_then(parse_origin)
                .with_context(|| format!("origin entry {k} does not read"))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut ligands = Vec::new();
    let entries = t.get("ligand").and_then(toml::Value::as_array).cloned().unwrap_or_default();
    if !entries.is_empty() {
        let stem = dat.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        let lpath = dat.with_file_name(format!("{stem}.ligands.pdb"));
        let ltext = std::fs::read_to_string(&lpath)
            .with_context(|| format!("reading {}", lpath.display()))?;
        // Ligands are written in manifest order, one residue after another.
        let mut groups: Vec<Vec<(String, String, Vec3)>> = Vec::new();
        let mut last = String::new();
        for l in ltext.lines().filter(|l| l.starts_with("HETATM") && l.len() >= 54) {
            let key = l[17..27].to_string();
            if key != last {
                groups.push(Vec::new());
                last = key;
            }
            let x =
                [l[30..38].trim().parse()?, l[38..46].trim().parse()?, l[46..54].trim().parse()?];
            let el = l.get(76..78).unwrap_or("").trim().to_string();
            groups.last_mut().expect("pushed").push((l[12..16].trim().to_string(), el, x));
        }
        if groups.len() != entries.len() {
            bail!(
                "{} holds {} ligands, the manifest {}",
                lpath.display(),
                groups.len(),
                entries.len()
            );
        }
        for (e, atoms) in entries.iter().zip(groups) {
            let s = |k: &str| e.get(k).and_then(toml::Value::as_str).unwrap_or("").to_string();
            let pocket: Vec<usize> = e
                .get("carry_by")
                .or_else(|| e.get("contacts"))
                .and_then(toml::Value::as_array)
                .map(|a| {
                    a.iter()
                        .filter_map(|v| v.as_integer().and_then(|i| usize::try_from(i).ok()))
                        .collect()
                })
                .unwrap_or_default();
            ligands.push(CarriedLigand {
                name: s("name"),
                chain: s("chain"),
                number: e.get("number").and_then(toml::Value::as_integer).unwrap_or(0),
                icode: s("icode").chars().next().unwrap_or(' '),
                atoms,
                pocket,
            });
        }
    }
    Ok(SourceNumbering { residues, ligands })
}

/// Each ligand's atoms carried from the imported frame to the exported one: the pocket's sites
/// at `built_nm` (as imported) superposed onto `now_nm`. A pocket of fewer than three sites
/// carries by translation alone.
#[must_use]
pub fn carry(
    ligs: &[CarriedLigand],
    built_nm: &Positions,
    now_nm: &Positions,
) -> Vec<Vec<(String, String, Vec3)>> {
    let ang = |p: &Positions, i: usize| p.row(i).map(|x| x * 10.0);
    ligs.iter()
        .map(|l| {
            let sites: Vec<usize> = l
                .pocket
                .iter()
                .copied()
                .filter(|&i| i < built_nm.len() && i < now_nm.len())
                .collect();
            if sites.is_empty() {
                return l.atoms.clone();
            }
            let p: Vec<Vec3> = sites.iter().map(|&i| ang(built_nm, i)).collect();
            let q: Vec<Vec3> = sites.iter().map(|&i| ang(now_nm, i)).collect();
            let place: Box<dyn Fn(Vec3) -> Vec3> = if sites.len() >= 3 {
                let (r, c) = rnatwine_core::solve::klregister::kabsch(&p, &q);
                Box::new(move |v: Vec3| {
                    std::array::from_fn(|k| r[k][0] * v[0] + r[k][1] * v[1] + r[k][2] * v[2] + c[k])
                })
            } else {
                let d: Vec3 = std::array::from_fn(|k| {
                    q.iter().map(|x| x[k]).sum::<f64>() / q.len() as f64
                        - p.iter().map(|x| x[k]).sum::<f64>() / p.len() as f64
                });
                Box::new(move |v: Vec3| std::array::from_fn(|k| v[k] + d[k]))
            };
            l.atoms.iter().map(|(n, e, x)| (n.clone(), e.clone(), place(*x))).collect()
        })
        .collect()
}

fn pdb_name(name: &str) -> String {
    if name.len() < 4 {
        format!(" {name:<3}")
    } else {
        name.to_string()
    }
}

/// Renumber a PDB the writer produced (one residue per design index, in order) and append the
/// carried ligands before `END`.
///
/// # Errors
/// A chain ID longer than one character or a residue number outside four columns (write
/// `.cif` instead), or a residue count that differs from the numbering's.
pub fn renumber_pdb(
    text: &str,
    sn: &SourceNumbering,
    ligand_atoms: &[Vec<(String, String, Vec3)>],
) -> Result<(String, Applied)> {
    let mut out = String::with_capacity(text.len() + 4096);
    let mut k = 0usize;
    let mut last = String::new();
    let mut serial = 0usize;
    let mut ended = false;
    // A model the writer translated to fit the PDB columns takes its ligands along.
    let d = rnatwine_pdb::write::read_shift(text).unwrap_or([0.0; 3]);
    let ligands_pdb = |serial: &mut usize| -> Result<String> {
        let mut s = String::new();
        for (l, atoms) in sn.ligands.iter().zip(ligand_atoms) {
            let chain = pdb_chain(&l.chain)?;
            let num = pdb_number(l.number)?;
            for (name, el, x) in atoms {
                *serial += 1;
                let _ = writeln!(
                    s,
                    "HETATM{:>5} {:<4} {:>3} {chain}{num:>4}{}   {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {el:>2}",
                    *serial % 100_000, pdb_name(name), l.name, l.icode, x[0] + d[0], x[1] + d[1], x[2] + d[2]
                );
            }
            s.push_str("TER\n");
        }
        Ok(s)
    };
    for line in text.lines() {
        if line.starts_with("ATOM  ") && line.len() >= 27 {
            let key = &line[21..26];
            if key != last {
                k += 1;
                last = key.to_string();
            }
            let Some(id) = sn.residues.get(k - 1) else {
                bail!(
                    "the structure has more residues than the design's numbering ({})",
                    sn.residues.len()
                );
            };
            serial += 1;
            let _ = writeln!(
                out,
                "{}{}{:>4}{}{}",
                &line[..21],
                pdb_chain(&id.chain)?,
                pdb_number(id.number)?,
                id.icode,
                &line[27..]
            );
            continue;
        }
        if line == "END" && !ended {
            out.push_str(&ligands_pdb(&mut serial)?);
            ended = true;
        }
        out.push_str(line);
        out.push('\n');
    }
    if !ended {
        out.push_str(&ligands_pdb(&mut serial)?);
    }
    if k != sn.residues.len() {
        bail!("the structure has {k} residues, the design's numbering {}", sn.residues.len());
    }
    let n_ligand_atoms = ligand_atoms.iter().map(Vec::len).sum();
    Ok((out, Applied { n_residues: k, n_ligands: sn.ligands.len(), n_ligand_atoms }))
}

fn pdb_chain(c: &str) -> Result<char> {
    let mut it = c.chars();
    match (it.next(), it.next()) {
        (Some(ch), None) => Ok(ch),
        _ => {
            bail!("chain ID {c:?} does not fit the PDB format's one column; export to .cif instead")
        }
    }
}

fn pdb_number(n: i64) -> Result<i64> {
    if (-999..=9999).contains(&n) {
        Ok(n)
    } else {
        bail!(
            "residue number {n} does not fit the PDB format's four columns; export to .cif instead"
        )
    }
}

/// Renumber an mmCIF the writer produced: the author chain and residue columns, plus an
/// insertion-code column; the carried ligands are appended as `HETATM` rows.
///
/// # Errors
/// As [`renumber_pdb`], minus the column limits.
pub fn renumber_cif(
    text: &str,
    sn: &SourceNumbering,
    ligand_atoms: &[Vec<(String, String, Vec3)>],
) -> Result<(String, Applied)> {
    let mut out = String::with_capacity(text.len() + 4096);
    let mut cols: Vec<String> = Vec::new();
    let mut in_header = false;
    let mut k = 0usize;
    let mut last = (String::new(), String::new());
    let mut serial = 0usize;
    let mut appended = false;
    let col = |cols: &[String], n: &str| cols.iter().position(|c| c == n);
    let lines: Vec<&str> = text.lines().collect();
    for (li, line) in lines.iter().enumerate() {
        if line.starts_with("_atom_site.") {
            in_header = true;
            cols.push(line.trim().to_string());
            out.push_str(line);
            out.push('\n');
            if line.trim() == "_atom_site.auth_seq_id" {
                out.push_str("_atom_site.pdbx_PDB_ins_code\n");
            }
            continue;
        }
        if in_header && line.starts_with("ATOM ") {
            let (Some(ca), Some(cs), Some(la), Some(ls)) = (
                col(&cols, "_atom_site.auth_asym_id"),
                col(&cols, "_atom_site.auth_seq_id"),
                col(&cols, "_atom_site.label_asym_id"),
                col(&cols, "_atom_site.label_seq_id"),
            ) else {
                bail!("the mmCIF has no author chain and residue columns");
            };
            let mut f: Vec<String> = line.split_whitespace().map(str::to_string).collect();
            if f.len() != cols.len() {
                bail!("an atom row does not match the atom_site columns");
            }
            let key = (f[la].clone(), f[ls].clone());
            if key != last {
                k += 1;
                last = key;
            }
            let Some(id) = sn.residues.get(k - 1) else {
                bail!(
                    "the structure has more residues than the design's numbering ({})",
                    sn.residues.len()
                );
            };
            f[ca] = id.chain.clone();
            f[cs] = id.number.to_string();
            f.insert(cs + 1, if id.icode == ' ' { "?".into() } else { id.icode.to_string() });
            if let Some(ci) = col(&cols, "_atom_site.id") {
                serial = serial.max(f[ci].parse().unwrap_or(0));
            }
            out.push_str(&f.join(" "));
            out.push('\n');
            let next_is_atom = lines.get(li + 1).is_some_and(|n| n.starts_with("ATOM "));
            if !next_is_atom && !appended {
                for (m, (l, atoms)) in sn.ligands.iter().zip(ligand_atoms).enumerate() {
                    for (name, el, x) in atoms {
                        serial += 1;
                        // Same columns, in order: the ligand's own label chain, entity 2, no seq id.
                        let mut row: Vec<String> = cols
                            .iter()
                            .map(|c| match c.as_str() {
                                "_atom_site.group_PDB" => "HETATM".into(),
                                "_atom_site.id" => serial.to_string(),
                                "_atom_site.type_symbol" => {
                                    if el.is_empty() {
                                        name.chars().take(1).collect()
                                    } else {
                                        el.clone()
                                    }
                                }
                                "_atom_site.label_atom_id" => name.clone(),
                                "_atom_site.label_comp_id" => l.name.clone(),
                                "_atom_site.label_asym_id" => format!("L{}", m + 1),
                                "_atom_site.label_entity_id" => "2".into(),
                                "_atom_site.label_seq_id" => ".".into(),
                                "_atom_site.Cartn_x" => format!("{:.3}", x[0]),
                                "_atom_site.Cartn_y" => format!("{:.3}", x[1]),
                                "_atom_site.Cartn_z" => format!("{:.3}", x[2]),
                                "_atom_site.occupancy" => "1.00".into(),
                                "_atom_site.B_iso_or_equiv" => "0.00".into(),
                                "_atom_site.auth_asym_id" => l.chain.clone(),
                                "_atom_site.auth_seq_id" => l.number.to_string(),
                                _ => "1".into(),
                            })
                            .collect();
                        row.insert(
                            cs + 1,
                            if l.icode == ' ' { "?".into() } else { l.icode.to_string() },
                        );
                        out.push_str(&row.join(" "));
                        out.push('\n');
                    }
                }
                appended = true;
            }
            continue;
        }
        out.push_str(line);
        out.push('\n');
    }
    if k != sn.residues.len() {
        bail!("the structure has {k} residues, the design's numbering {}", sn.residues.len());
    }
    let n_ligand_atoms = ligand_atoms.iter().map(Vec::len).sum();
    Ok((out, Applied { n_residues: k, n_ligands: sn.ligands.len(), n_ligand_atoms }))
}

/// Rewrite the exported file `out` of the imported design at `dat` with its source numbering
/// and carried ligands. `built_nm` is the design's as-imported sites, `now_nm` the exported.
///
/// # Errors
/// As [`read`], [`renumber_pdb`] and [`renumber_cif`], and file I/O.
pub fn apply(out: &Path, dat: &Path, built_nm: &Positions, now_nm: &Positions) -> Result<Applied> {
    let sn = read(dat)?;
    if sn.residues.is_empty() && sn.ligands.is_empty() {
        // Imported from a configuration: the export keeps its own numbering.
        return Ok(Applied::default());
    }
    let lig = carry(&sn.ligands, built_nm, now_nm);
    let text =
        std::fs::read_to_string(out).with_context(|| format!("reading {}", out.display()))?;
    let is_cif =
        out.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("cif"));
    let (new, applied) =
        if is_cif { renumber_cif(&text, &sn, &lig)? } else { renumber_pdb(&text, &sn, &lig)? };
    std::fs::write(out, new).with_context(|| format!("writing {}", out.display()))?;
    Ok(applied)
}

#[cfg(test)]
#[path = "tests/source_numbering.rs"]
mod tests;
