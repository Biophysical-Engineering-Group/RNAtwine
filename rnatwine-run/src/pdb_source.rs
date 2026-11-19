//! [`AtomSource`] implementation backed by `rnatwine-pdb`'s exporter.
//!
//! Keyed by nucleotide index in the coarse model's numbering, not by the written
//! file's residue serials (which wrap `(i + 1) % 10000`). `rnatwine-pdb` works
//! in Angstrom; the renderer and coarse model work in nm.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeMap;

use anyhow::{Context, Result};
use rnatwine_core::model::RelaxationCase;
use rnatwine_pdb::export::{ExportOptions, SequenceSource};
use rnatwine_pdb::pdbread::normalize_name;
use rnatwine_pdb::residues::{self, Residue};

use crate::atomistic::{Atom, AtomSource, AtomicStructure, Element};

/// Angstrom to nanometre. The exporter's unit is A; the renderer's is nm.
pub const ATOMS_ANG_TO_NM: f32 = 0.1;

/// Longest O3'(i)-P(j) separation still drawn as a bond, Angstrom. Looser than
/// the 1.45-1.75 A repair band: a stretched bond renders as a bond, not a gap.
pub const INTER_RESIDUE_MAX_ANG: f64 = 2.5;

/// Intra-residue covalent bonds by atom name.
///
/// Lookup normalises `'` vs `*` prime notation, so either resolves identically.
pub struct BondTable;

impl BondTable {
    /// Sugar and phosphate bonds, shared by all four bases.
    pub const BACKBONE: [(&'static str, &'static str); 12] = [
        ("P", "O1P"),
        ("P", "O2P"),
        ("P", "O5'"),
        ("O5'", "C5'"),
        ("C5'", "C4'"),
        ("C4'", "O4'"),
        ("C4'", "C3'"),
        ("O4'", "C1'"),
        ("C1'", "C2'"),
        ("C2'", "C3'"),
        ("C2'", "O2'"),
        ("C3'", "O3'"),
    ];

    /// The purine ring plus its glycosidic bond, shared by A and G.
    pub const PURINE: [(&'static str, &'static str); 11] = [
        ("C1'", "N9"),
        ("N9", "C8"),
        ("C8", "N7"),
        ("N7", "C5"),
        ("C5", "C4"),
        ("C4", "N9"),
        ("C4", "N3"),
        ("N3", "C2"),
        ("C2", "N1"),
        ("N1", "C6"),
        ("C6", "C5"),
    ];

    /// The pyrimidine ring plus its glycosidic bond, shared by C and U.
    pub const PYRIMIDINE: [(&'static str, &'static str); 7] = [
        ("C1'", "N1"),
        ("N1", "C2"),
        ("C2", "N3"),
        ("N3", "C4"),
        ("C4", "C5"),
        ("C5", "C6"),
        ("C6", "N1"),
    ];

    /// Exocyclic substituents, per base.
    #[must_use]
    pub fn exocyclic(base: char) -> &'static [(&'static str, &'static str)] {
        match base {
            'A' => &[("C6", "N6")],
            'G' => &[("C6", "O6"), ("C2", "N2")],
            'C' => &[("C2", "O2"), ("C4", "N4")],
            'U' => &[("C2", "O2"), ("C4", "O4")],
            _ => &[],
        }
    }

    /// Every intra-residue bond for `base`, as name pairs.
    #[must_use]
    pub fn for_base(base: char) -> Vec<(&'static str, &'static str)> {
        let b = residues::lib_base(base);
        let ring: &[(&str, &str)] = match b {
            'A' | 'G' => &Self::PURINE,
            'C' | 'U' => &Self::PYRIMIDINE,
            // An unrecognised base gets backbone only: guessing a ring would draw
            // bonds between atoms that may not exist.
            _ => &[],
        };
        Self::BACKBONE.iter().chain(ring.iter()).chain(Self::exocyclic(b).iter()).copied().collect()
    }
}

/// Element from a PDB atom name, by its leading element symbol.
///
/// Names are single-element-prefixed (`P`, `O1P`, `C5*`, `N7`); mirrors the
/// fallback used when the element column is absent.
#[must_use]
pub fn element_of(name: &str) -> Element {
    let c = name.trim().chars().find(char::is_ascii_alphabetic).unwrap_or('C');
    Element::parse(&c.to_string())
}

/// What [`build_atomistic`] produced, beyond the structure itself.
pub struct AtomisticBuild {
    /// The drawable structure, in nm.
    pub structure: AtomicStructure,
    /// The sequence the exporter resolved.
    pub seq: Vec<char>,
    /// Where that sequence came from.
    pub seq_source: SequenceSource,
    /// Nucleotides no placement pass claimed. Empty on a healthy export.
    pub n_unplaced: usize,
    /// Consecutive placed residues left unbonded because their O3'-P step
    /// exceeded [`INTER_RESIDUE_MAX_ANG`]. Not the export's backbone-defect
    /// count, which uses the tighter 1.60 +- 0.15 A band.
    pub n_backbone_gaps: usize,
}

/// Build the ball-and-stick structure for a design at given coordinates.
///
/// `pos_ang` is in **Angstrom**, matching what `export_pdb` expects; propagates the exporter's `Inconsistent` error on topology mismatch.
pub fn build_atomistic(
    case: &RelaxationCase,
    pos_ang: &[[f64; 3]],
    top_text: Option<&str>,
    txt_text: Option<&str>,
    opts: &ExportOptions,
) -> Result<AtomisticBuild> {
    let ps = rnatwine_pdb::place_for_pdb(case, pos_ang, top_text, txt_text, opts)
        .context("atomistic export")?;
    Ok(from_placed(&ps, pos_ang.len()))
}

/// The drawable structure of a placement already in hand.
///
/// The view and the exporter read one placement, so the atoms on screen and the atoms
/// in the file are the same atoms rather than two runs of the same pipeline.
#[must_use]
pub fn from_placed(ps: &rnatwine_pdb::PlacedStructure, n_nt: usize) -> AtomisticBuild {
    assemble(&ps.placed, &ps.seq, n_nt, ps.seq_source.clone())
}

/// Turn a `Placed` map into a drawable structure. Split out so it is testable
/// without running a full export.
#[must_use]
pub fn assemble(
    placed: &BTreeMap<usize, Residue>,
    seq: &[char],
    n_nt: usize,
    seq_source: SequenceSource,
) -> AtomisticBuild {
    let mut atoms: Vec<Atom> = Vec::new();
    let mut bonds: Vec<(u32, u32)> = Vec::new();
    // Per residue: atom name -> index into `atoms`. Kept only for the residue
    // being built and its predecessor, which is all the O3'-P link needs.
    let mut prev: Option<(usize, BTreeMap<String, u32>)> = None;
    let mut n_gaps = 0usize;

    for (&i, res) in placed {
        let mut index: BTreeMap<String, u32> = BTreeMap::new();
        for (name, xyz) in res {
            #[allow(clippy::cast_possible_truncation)]
            let pos = [
                xyz[0] as f32 * ATOMS_ANG_TO_NM,
                xyz[1] as f32 * ATOMS_ANG_TO_NM,
                xyz[2] as f32 * ATOMS_ANG_TO_NM,
            ];
            #[allow(clippy::cast_possible_truncation)]
            let residue = i as u32;
            // By the modern name: the placement templates write `OP1`/`OP2` where the table
            // and the monomer library say `O1P`/`O2P`, and a lookup by the name as written
            // left both phosphate oxygens of every residue unbonded.
            index.insert(normalize_name(name), u32::try_from(atoms.len()).unwrap_or(u32::MAX));
            atoms.push(Atom { pos, element: element_of(name), residue });
        }

        let base = seq.get(i).copied().unwrap_or('G');
        for (a, b) in BondTable::for_base(base) {
            if let (Some(&x), Some(&y)) =
                (index.get(&normalize_name(a)), index.get(&normalize_name(b)))
            {
                bonds.push((x, y));
            }
        }

        // Inter-residue link, drawn only within INTER_RESIDUE_MAX_ANG.
        if let Some((pi, pidx)) = &prev {
            if let (Some(&o3), Some(&p)) = (pidx.get("O3'"), index.get("P")) {
                let d = dist(atoms[o3 as usize].pos, atoms[p as usize].pos)
                    / f64::from(ATOMS_ANG_TO_NM);
                if d <= INTER_RESIDUE_MAX_ANG {
                    bonds.push((o3, p));
                } else if i == pi + 1 {
                    // Only counts gaps between nucleotides adjacent in the design's numbering.
                    n_gaps += 1;
                }
            }
        }
        prev = Some((i, index));
    }

    AtomisticBuild {
        structure: AtomicStructure { atoms, bonds },
        seq: seq.to_vec(),
        seq_source,
        n_unplaced: n_nt.saturating_sub(placed.len()),
        n_backbone_gaps: n_gaps,
    }
}

fn dist(a: [f32; 3], b: [f32; 3]) -> f64 {
    let d = [f64::from(a[0] - b[0]), f64::from(a[1] - b[1]), f64::from(a[2] - b[2])];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// An [`AtomSource`] over an already-built structure.
///
/// Work happens in [`build_atomistic`], not in the trait method, to avoid re-exporting every frame.
pub struct PdbAtomSource {
    structure: AtomicStructure,
}

impl PdbAtomSource {
    /// Wrap a built structure.
    #[must_use]
    pub fn new(structure: AtomicStructure) -> Self {
        Self { structure }
    }
}

impl AtomSource for PdbAtomSource {
    fn atoms(&self) -> Result<AtomicStructure> {
        Ok(self.structure.clone())
    }
}

#[cfg(test)]
#[path = "tests/pdb_source.rs"]
mod tests;
