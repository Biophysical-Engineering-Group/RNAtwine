//! The residue libraries, embedded — no filesystem dependency of any kind.
//!
//! Python: `data/residues.py` (the C1'-centred monomer table) plus the two
//! vendored PDB files `data/RNA_lib.pdb` and `data/RNA_lib_full.pdb`.
//!
//! # Why embedding, not reading
//!
//! The Python `pyproject.toml` records the failure this removes: a missing
//! `package-data` entry made the wheel install and import cleanly and then raise
//! `FileNotFoundError` on the first `build_duplex()` call. That is invisible from
//! a source checkout and shows up only from an installed wheel — exactly the
//! configuration a shipped desktop binary is in. `include_str!` makes it
//! unreproducible: the asset is in the executable or the build fails.
//!
//! # `RNALIB` is not a second copy of `RNA_lib.pdb`
//!
//! MEASURED before deciding: `data/residues.py`'s `_RNALIB_RAW` and the four
//! residues of `data/RNA_lib.pdb` are **bit-identical**, atom for atom and in the
//! same per-residue atom order (checked with `read_pdb_residues` against
//! `RNALIB`; zero differing coordinates, zero differing orders). So the monomer
//! table is *derived* here from
//! [`rnatwine_core::analysis::helixfit::RNA_LIB_PDB`], the copy Phase 2 already
//! embedded, rather than transcribed. Transcribing it would be a second copy
//! that can drift, which the core's module docs explicitly ask this crate not to
//! create.
//!
//! `RNA_lib_full.pdb` (788 KB) has no prior home, so it is added to the same
//! `rnatwine-core/assets/` directory and embedded here — one directory, two
//! assets, no filesystem reads.

use std::collections::BTreeMap;

use rnatwine_core::analysis::helixfit::{load_rnalib, RNA_LIB_PDB};
use rnatwine_core::geom::Vec3;

use crate::error::{Error, Result};

/// The full-atom motif library: hairpins, kissing loops, crossovers, aptamers.
///
/// Python: `data/RNA_lib_full.pdb`, reached by `library_chains` /
/// `library_variants` through an `os.path.join` on `__file__`.
pub const RNA_LIB_FULL_PDB: &str = include_str!("../../rnatwine-core/assets/RNA_lib_full.pdb");

/// The monomer library, re-exported so a caller need not know it lives in core.
///
/// Python: `data/RNA_lib.pdb`.
pub const RNA_LIB_PDB_TEXT: &str = RNA_LIB_PDB;

/// One residue: atom name -> coordinate, **in insertion order**.
///
/// Order is load-bearing rather than incidental. Python residues are dicts,
/// `write_pdb` iterates `a.items()` directly, and the emitted ATOM records
/// therefore follow insertion order — so a port keyed on a `BTreeMap` writes a
/// correctly-shaped file with its atoms permuted, which no coordinate test
/// catches but every diff does.
pub type Residue = Vec<(String, Vec3)>;

/// Normalise `*` to `'` in an atom name. Python: `data/residues.py::prime`.
///
/// The monomer library uses the older `C1*` notation and deposited files use
/// `C1'`. An exact-match atom filter on the wrong one returns nothing
/// **silently**; the Python module docstring records that this has cost
/// debugging time in that project more than once. Normalise at every boundary.
#[must_use]
pub fn prime(name: &str) -> String {
    name.replace('*', "'")
}

/// Inverse of [`prime`], for the one caller that needs it.
///
/// `stack_atoms` works in the generator's `*` form and indexes `r["C1*"]`
/// downstream, so `_swap_base_ring` converts back when its input used asterisks.
#[must_use]
pub fn unprime(name: &str) -> String {
    name.replace('\'', "*")
}

/// Map a sequence character to a library residue key.
///
/// Python: `data/residues.py::_lib_base`, including its default-to-`A` tail for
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

/// Watson-Crick complement. Python: `data/residues.py::RNA_COMP`.
///
/// Note the Python table maps `N -> N` and `K -> K`, i.e. an ambiguity code is
/// its own "complement". Reproduced: `build_duplex` calls this before
/// `_lib_base`, so the identity mapping is what puts an `A` (via `_lib_base`) on
/// the partner strand rather than raising.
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
/// Python: `io/pdb.py::SUGAR_ATOMS`. Anything **not** in this set is base ring,
/// which is what [`crate::place::swap_base_ring`] replaces. Both notations are
/// listed, as in Python, so a membership test is correct before normalisation.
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
///
/// Python: `io/pdb.py::RING`.
#[must_use]
pub fn ring(base: char) -> &'static [&'static str] {
    match base {
        'A' | 'G' => &["N9", "C8", "N7", "C5", "C4", "N3", "C2", "N1", "C6"],
        'C' | 'U' => &["N1", "C2", "N3", "C4", "C5", "C6"],
        _ => &[],
    }
}

/// The C1'-centred monomer library, in `*` notation and library atom order.
///
/// Python: `data/residues.py::RNALIB`. Derived from the embedded
/// `RNA_lib.pdb` — see the module docs for the measurement that licenses it.
///
/// # Errors
///
/// Propagates the core parser; cannot fail for the shipped asset, which a test
/// asserts.
pub fn rnalib() -> Result<BTreeMap<char, Residue>> {
    let lib = load_rnalib().map_err(Error::Core)?;
    let mut out: BTreeMap<char, Residue> = BTreeMap::new();
    for (b, atoms) in lib {
        // `load_rnalib` normalises names to `'`; the monomer table's own
        // notation is `*`, and `stack_atoms` indexes `C1*`, so restore it here.
        out.insert(
            b,
            atoms
                .into_iter()
                .map(|a| (unprime(&a.name), a.xyz))
                .collect(),
        );
    }
    Ok(out)
}

/// The monomer for `base`, with `'` prime names, as the placement passes want it.
///
/// Python: `{prime(k): v for k, v in RNALIB[_lib_base(b)].items()}`, a pattern
/// repeated verbatim in `place_linker` and `place_loop_outs`.
///
/// # Errors
///
/// Propagates [`rnalib`].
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

/// Look an atom up under either prime notation.
///
/// Python does this ad hoc (`ra.get("C1'", ra.get("C1*"))`); centralised so a
/// missed site cannot silently read `None`.
#[must_use]
pub fn atom_either<'a>(res: &'a [(String, Vec3)], name: &str) -> Option<&'a Vec3> {
    atom(res, name)
        .or_else(|| atom(res, &prime(name)))
        .or_else(|| atom(res, &unprime(name)))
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
///
/// Python: `io/pdb.py::library_variants`.
///
/// # Sequence-threaded chains, and the corruption a naive reader produces
///
/// Several chains are not ordinary PDB strands but small libraries: the designer
/// threaded A, U, C and G through every position with Rosetta so a KL can be
/// placed with a specific connector sequence. Chain K, the 180KL, carries all
/// four bases at residue numbers 2-12 — 85 ATOM lines per residue number instead
/// of ~23 — with **identical** backbone coordinates and only the base differing.
///
/// A reader keyed on `(chain, resnum)` merges those four into one residue: the
/// backbone overwrites harmlessly since it is identical, but base atoms from all
/// four types coexist in one dict. That is a corrupt residue, and it is what an
/// earlier Python version produced. Keying on `(chain, resnum, restype)` — as
/// here — keeps them apart.
///
/// # Errors
///
/// [`Error::Library`] on an ATOM record too short for the fixed-column
/// coordinate fields, or a coordinate that does not parse.
pub fn library_variants(
    text: &str,
) -> Result<BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>> {
    let mut per: BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>> = BTreeMap::new();
    for (ln, line) in text.lines().enumerate() {
        let Some((ch, rn, rt, name, xyz)) = parse_atom_line(line, ln)? else {
            continue;
        };
        let slot = per
            .entry(ch)
            .or_default()
            .entry(rn)
            .or_default()
            .entry(rt)
            .or_default();
        set_atom(slot, &name, xyz);
    }
    Ok(per)
}

/// `chain -> [residue]` in FILE ORDER, one residue per residue number.
///
/// Python: `io/pdb.py::library_chains`. `base` selects which variant to return
/// at multi-variant positions; the default keeps the **first type encountered**
/// per position, which is only safe for single-variant chains and is reproduced
/// exactly — Python's `next(iter(variants.values()))` over a dict built in file
/// order.
///
/// Note this is where the port's data structure has to be careful: Python's
/// `variants` dict is insertion-ordered by first appearance of the *residue
/// type*, so "first type encountered" means first in the file, not first
/// alphabetically. A `BTreeMap` keyed on the type string would silently answer
/// `A` where the file's first record is `G`. The first-seen order is therefore
/// tracked explicitly.
///
/// # Errors
///
/// As [`library_variants`].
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
/// Python: `io/pdb.py::read_pdb_residues`. Order of appearance, **not** residue
/// number: the Python docstring records that the 6HBC/7ptk correspondence lands
/// only this way — offset 0 by appearance puts 301 of 315 pairs at canonical
/// C1'-C1', while indexing by residue number and offsetting +1 gives 8 of 314.
///
/// # Errors
///
/// As [`library_variants`].
pub fn read_pdb_residues(text: &str, keep: &str) -> Result<(Vec<Residue>, Vec<String>)> {
    let mut res: Vec<Residue> = Vec::new();
    let mut typ: Vec<String> = Vec::new();
    let mut seen: Vec<(char, i32)> = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let Some((ch, rn, rt, name, xyz)) = parse_atom_line(line, ln)? else {
            continue;
        };
        // Python's `if keep and t not in keep`: a SUBSTRING test on the joined
        // string, so a three-letter residue name like "ALA" is excluded from
        // "ACGU" but so is any name that happens to be a substring. Reproduced
        // as written rather than as intended.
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
/// Python: `io/pdb.py::motif_residues`. Returns the FULL library chain — callers
/// decide which residues are the anchor pair and which the motif body, using
/// [`crate::kl::KL_MOTIFS`].
#[must_use]
pub fn motif_residues<'a>(
    name: &str,
    chains: &'a BTreeMap<char, Vec<Residue>>,
) -> Option<&'a Vec<Residue>> {
    let (ch, _, _) = crate::kl::kl_motif(name)?;
    chains.get(&ch)
}

/// Parse one PDB ATOM/HETATM record. `Ok(None)` for any other line.
///
/// Fixed-column, as PDB is: chain 21, resnum 22..26, resname 17..20, atom name
/// 12..16, coordinates 30..38 / 38..46 / 46..54. Byte-indexed rather than
/// char-indexed because a PDB record is ASCII by specification and byte offsets
/// are what the format defines.
fn parse_atom_line(line: &str, ln: usize) -> Result<Option<(char, i32, String, String, Vec3)>> {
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
    Ok(Some((
        ch,
        rn,
        rt,
        name,
        [f(30, 38)?, f(38, 46)?, f(46, 54)?],
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_monomer_library_has_four_bases_and_c1_at_the_origin() {
        let lib = rnalib().expect("shipped asset parses");
        assert_eq!(lib.len(), 4, "A, C, G, U");
        for (b, res) in &lib {
            let c1 = atom(res, "C1*").unwrap_or_else(|| panic!("{b} has C1*"));
            assert!(
                rnatwine_core::geom::norm(*c1) < 1e-12,
                "{b}: C1' must be AT the origin, that is what makes the helix \
                 recursion work; got {c1:?}"
            );
        }
        // Atom counts, MEASURED against Python's `RNALIB`: A 22, C 20, G 23, U 20.
        assert_eq!(lib[&'A'].len(), 22);
        assert_eq!(lib[&'C'].len(), 20);
        assert_eq!(lib[&'G'].len(), 23);
        assert_eq!(lib[&'U'].len(), 20);
    }

    #[test]
    fn the_full_library_parses_and_chain_k_is_sequence_threaded() {
        let var = library_variants(RNA_LIB_FULL_PDB).expect("shipped asset parses");
        let k = var.get(&'K').expect("chain K, the 180KL");
        // Residues 2-12 carry all four bases; 1 and 13 are single-type anchors.
        for rn in 2..=12 {
            assert_eq!(
                k[&rn].len(),
                4,
                "chain K residue {rn} must offer all four base variants"
            );
        }
        assert_eq!(k[&1].len(), 1);
        assert_eq!(k[&13].len(), 1);
        // The backbone is bit-identical across variants — that is the property
        // that lets one superposition serve every base choice.
        for rn in 2..=12 {
            let a = &k[&rn]["A"];
            for b in ["C", "G", "U"] {
                let o = &k[&rn][b];
                for (name, v) in a.iter().filter(|(n, _)| is_sugar(n)) {
                    let w = atom(o, name).expect("variant shares the backbone");
                    assert_eq!(v, w, "chain K {rn} {name} differs between A and {b}");
                }
            }
        }
    }

    #[test]
    fn library_chains_keeps_file_order_and_the_first_variant() {
        let ch = library_chains(RNA_LIB_FULL_PDB, None).expect("parses");
        // From the file: chain K is 13 residues, T and U are 6 (a tetraloop plus
        // its closing pair), V is 11 and W is 4 (the bKL halves).
        assert_eq!(ch[&'K'].len(), 13);
        assert_eq!(ch[&'T'].len(), 6);
        assert_eq!(ch[&'U'].len(), 6);
        assert_eq!(ch[&'V'].len(), 11);
        assert_eq!(ch[&'W'].len(), 4);
        // Selecting a base changes the ring at threaded positions and nothing else.
        let ka = library_chains(RNA_LIB_FULL_PDB, Some('A')).expect("parses");
        let kg = library_chains(RNA_LIB_FULL_PDB, Some('G')).expect("parses");
        let (ra, rg) = (&ka[&'K'][2], &kg[&'K'][2]);
        for (n, v) in ra.iter().filter(|(n, _)| is_sugar(n)) {
            assert_eq!(
                atom(rg, n),
                Some(v),
                "{n} must not move with the base choice"
            );
        }
        assert!(atom(ra, "N9").is_some(), "an adenine has N9");
    }

    #[test]
    fn prime_normalisation_is_an_involution_on_the_library() {
        for (_, res) in rnalib().expect("parses") {
            for (a, _) in res {
                assert_eq!(unprime(&prime(&a)), a);
            }
        }
    }

    #[test]
    fn lib_base_defaults_to_a_rather_than_failing() {
        assert_eq!(lib_base('N'), 'A');
        assert_eq!(lib_base('K'), 'G');
        assert_eq!(lib_base('Y'), 'C');
        assert_eq!(lib_base('a'), 'A');
        assert_eq!(lib_base('?'), 'A');
    }
}
