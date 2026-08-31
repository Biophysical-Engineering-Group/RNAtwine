//! The join: `rnatwine-pdb`'s exporter as an [`AtomSource`] for the viewer.
//!
//! This is the one `impl AtomSource` the renderer track's [`crate::atomistic`]
//! module was designed around. Nothing in the renderer, camera, picking or PNG
//! path changes to accommodate it.
//!
//! # Why this calls `export`, not `export_pdb`
//!
//! [`rnatwine_pdb::export`] returns `Placed`, a `BTreeMap<usize, Residue>` keyed
//! by **nucleotide index in the coarse model's numbering** — precisely the
//! mapping [`crate::atomistic::Atom::residue`] requires, and the one thing
//! `atomistic`'s module docs say an implementor must not invent. Going through
//! `export_pdb` and re-parsing the written file would throw that key away and
//! force it to be reconstructed from residue serial numbers, which are
//! `(i + 1) % 10000` in the writer — so on any design above 9999 nucleotides the
//! reconstruction would silently alias. Reading the map directly cannot.
//!
//! `export_pdb` remains the export path; this is the *view* path, and both call
//! the same `export`.
//!
//! # Units
//!
//! `rnatwine-pdb` works in **Angstrom**; the renderer and the coarse model work
//! in **nm**. The conversion happens here, once, in [`ATOMS_ANG_TO_NM`].
//!
//! # Bonds are inferred, and the inference is stated
//!
//! A PDB file carries no bond records here — the writer emits `ATOM` and `TER`
//! only, no `CONECT`. Covalent connectivity is therefore reconstructed from
//! **atom names** through [`BondTable`], which is exact for the four standard
//! ribonucleotides this exporter places (the residue library has no hydrogens
//! and no modified bases; a test asserts every table entry is a plausible
//! covalent distance in the ideal monomer).
//!
//! The **inter-residue** O3'(i)-P(j) bond is the one that cannot come from a
//! name table, because whether two residues are chain-consecutive is a property
//! of the structure, not of the library. It is drawn only when the measured
//! distance is under [`INTER_RESIDUE_MAX_ANG`]. That means **a torn backbone
//! renders as a visible gap rather than as a long stick**, which is the
//! behaviour this port wants: the export's headline metric is a count of
//! in-tolerance O3'-P bonds, and a viewer that draws every step regardless would
//! make a 26-defect structure look identical to a clean one.
//! [`AtomisticBuild::n_backbone_gaps`] reports how many were left undrawn so the
//! number is visible rather than merely depicted.

use std::collections::BTreeMap;

use anyhow::{Context, Result};
use rnatwine_core::model::RelaxationCase;
use rnatwine_pdb::export::{ExportOptions, SequenceSource};
use rnatwine_pdb::residues::{self, Residue};

use crate::atomistic::{Atom, AtomSource, AtomicStructure, Element};

/// Angstrom to nanometre. The exporter's unit is A; the renderer's is nm.
pub const ATOMS_ANG_TO_NM: f32 = 0.1;

/// Longest O3'(i)-P(j) separation still drawn as a bond, Angstrom.
///
/// The ideal is 1.60 A and `rnatwine_pdb::repair::BOND_TOL_ANG` accepts
/// 1.45-1.75. This is deliberately looser than the acceptance band — a step at
/// 1.9 A is a defect but is still a bond, and hiding it would understate the
/// structure's connectivity. Past 2.5 A the two residues are not bonded in any
/// reading and the gap is the honest depiction.
pub const INTER_RESIDUE_MAX_ANG: f64 = 2.5;

/// Intra-residue covalent bonds by atom name.
///
/// Names are given in `'` (prime) notation; lookup normalises, so a residue
/// carrying the library's `*` notation resolves identically.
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
            // An unrecognised base gets backbone only. Guessing a ring for a
            // base whose geometry is not in the library would draw bonds
            // between atoms that may not exist.
            _ => &[],
        };
        Self::BACKBONE
            .iter()
            .chain(ring.iter())
            .chain(Self::exocyclic(b).iter())
            .copied()
            .collect()
    }
}

/// Element from a PDB atom name, by its leading element symbol.
///
/// The library's names are all single-element-prefixed (`P`, `O1P`, `C5*`,
/// `N7`), so the first alphabetic character is the element. This is the standard
/// fallback when the element column is absent, and the writer's own element
/// field is derived the same way.
#[must_use]
pub fn element_of(name: &str) -> Element {
    let c = name
        .trim()
        .chars()
        .find(char::is_ascii_alphabetic)
        .unwrap_or('C');
    Element::parse(&c.to_string())
}

/// What [`build_atomistic`] produced, beyond the structure itself.
pub struct AtomisticBuild {
    /// The drawable structure, in nm.
    pub structure: AtomicStructure,
    /// The sequence the exporter resolved.
    pub seq: Vec<char>,
    /// Where that sequence came from — shown in the UI, because a
    /// randomly-drawn sequence is a different molecule from a designed one.
    pub seq_source: SequenceSource,
    /// Nucleotides no placement pass claimed. Empty on a healthy export.
    pub n_unplaced: usize,
    /// Consecutive placed residues whose O3'-P step exceeded
    /// [`INTER_RESIDUE_MAX_ANG`] and were therefore left unbonded.
    ///
    /// **Not the same number as the export's backbone-defect count**, which uses
    /// the tighter 1.60 +- 0.15 A band. This one counts breaks so wide that no
    /// bond is drawn at all, so it is a subset and is labelled as such.
    pub n_backbone_gaps: usize,
}

/// Build the ball-and-stick structure for a design at given coordinates.
///
/// `pos_ang` is in **Angstrom**, as `rnatwine-pdb` expects — the same array
/// `export_pdb` takes, so the viewer and the exported file describe the same
/// atoms.
///
/// # Errors
///
/// Propagates the exporter, including its `Inconsistent` refusal when `pos_ang`
/// does not match the topology.
pub fn build_atomistic(
    case: &RelaxationCase,
    pos_ang: &[[f64; 3]],
    top_text: Option<&str>,
    txt_text: Option<&str>,
    opts: &ExportOptions,
) -> Result<AtomisticBuild> {
    let (seq, seq_source) = rnatwine_pdb::export::resolve_sequence(
        case,
        top_text,
        txt_text,
        pos_ang.len(),
        opts.random_sequence_seed,
    )
    .context("resolving the export sequence")?;
    let (placed, _report) =
        rnatwine_pdb::export::export(case, pos_ang, &seq, opts).context("atomistic export")?;

    Ok(assemble(&placed, &seq, pos_ang.len(), seq_source))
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
            index.insert(
                residues::prime(name),
                u32::try_from(atoms.len()).unwrap_or(u32::MAX),
            );
            atoms.push(Atom {
                pos,
                element: element_of(name),
                residue,
            });
        }

        let base = seq.get(i).copied().unwrap_or('G');
        for (a, b) in BondTable::for_base(base) {
            if let (Some(&x), Some(&y)) = (index.get(a), index.get(b)) {
                bonds.push((x, y));
            }
        }

        // The inter-residue link, by measured distance — see the module docs.
        if let Some((pi, pidx)) = &prev {
            if let (Some(&o3), Some(&p)) = (pidx.get("O3'"), index.get("P")) {
                let d = dist(atoms[o3 as usize].pos, atoms[p as usize].pos)
                    / f64::from(ATOMS_ANG_TO_NM);
                if d <= INTER_RESIDUE_MAX_ANG {
                    bonds.push((o3, p));
                } else if i == pi + 1 {
                    // Only count a gap between nucleotides that are adjacent in
                    // the design's numbering. A jump in the key sequence is a
                    // strand boundary or an unplaced nucleotide, not a torn bond.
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
    let d = [
        f64::from(a[0] - b[0]),
        f64::from(a[1] - b[1]),
        f64::from(a[2] - b[2]),
    ];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// An [`AtomSource`] over an already-built structure.
///
/// The trait is what `atomistic` asked for; the work happens in
/// [`build_atomistic`], because a `&self`-taking trait method that ran a full
/// export on every call would re-export on every frame.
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
mod tests {
    use super::*;

    /// Every bond in the table must be a plausible covalent distance in the
    /// ideal monomer. A typo in a name pair — `C4'` where `C4` was meant —
    /// would show up here as a 4 A "bond", not as a subtly wrong picture.
    #[test]
    fn every_table_entry_is_a_covalent_distance_in_the_ideal_monomer() {
        let lib = residues::rnalib().expect("the embedded monomer library");
        let mut checked = 0usize;
        for base in ['A', 'C', 'G', 'U'] {
            let res = residues::monomer_primed(&lib, base).expect("monomer");
            for (a, b) in BondTable::for_base(base) {
                let (Some(pa), Some(pb)) = (
                    residues::atom_either(&res, a),
                    residues::atom_either(&res, b),
                ) else {
                    panic!("{base}: bond {a}-{b} names an atom the library does not have");
                };
                let d =
                    ((pa[0] - pb[0]).powi(2) + (pa[1] - pb[1]).powi(2) + (pa[2] - pb[2]).powi(2))
                        .sqrt();
                assert!(
                    (1.15..=1.85).contains(&d),
                    "{base}: {a}-{b} is {d:.3} A, not a covalent bond"
                );
                checked += 1;
            }
        }
        // 12 backbone + ring + exocyclic, over four bases.
        assert_eq!(checked, 4 * 12 + 2 * 11 + 2 * 7 + 1 + 2 + 2 + 2);
    }

    /// The table must reach every atom the library has: an atom with no bond
    /// renders as a floating ball, which reads as a modelling error.
    #[test]
    fn no_library_atom_is_left_unbonded() {
        let lib = residues::rnalib().expect("library");
        for base in ['A', 'C', 'G', 'U'] {
            let res = residues::monomer_primed(&lib, base).expect("monomer");
            let table = BondTable::for_base(base);
            for (name, _) in &res {
                let n = residues::prime(name);
                // O3' of the previous residue supplies P's fourth bond; the
                // monomer's own P is bonded to O1P/O2P/O5' here.
                let touched = table
                    .iter()
                    .any(|(a, b)| residues::prime(a) == n || residues::prime(b) == n);
                assert!(touched, "{base}: atom {n} has no bond in the table");
            }
        }
    }

    #[test]
    fn elements_come_from_the_leading_symbol_of_the_atom_name() {
        assert_eq!(element_of("P"), Element::P);
        assert_eq!(element_of("O1P"), Element::O);
        assert_eq!(element_of("C5'"), Element::C);
        assert_eq!(element_of("N7"), Element::N);
        assert_eq!(element_of(" O3*"), Element::O);
    }

    fn synthetic_residue(x: f64) -> Residue {
        vec![
            ("P".into(), [x, 0.0, 0.0]),
            ("O1P".into(), [x, 1.5, 0.0]),
            ("O5'".into(), [x + 1.6, 0.0, 0.0]),
            ("C5'".into(), [x + 3.0, 0.0, 0.0]),
            ("O3'".into(), [x + 4.0, 0.0, 0.0]),
        ]
    }

    #[test]
    fn atoms_carry_the_coarse_residue_index_and_nanometre_positions() {
        let mut placed = BTreeMap::new();
        placed.insert(3usize, synthetic_residue(0.0));
        placed.insert(4usize, synthetic_residue(5.5));
        let seq = vec!['G'; 8];
        let b = assemble(&placed, &seq, 8, SequenceSource::AllG);
        // Residue indices are the map's keys, NOT 0-based positions in it.
        assert!(b.structure.atoms.iter().take(5).all(|a| a.residue == 3));
        assert!(b.structure.atoms.iter().skip(5).all(|a| a.residue == 4));
        assert!(b.structure.residues_within(8));
        // Angstrom in, nm out.
        assert!((b.structure.atoms[0].pos[0] - 0.0).abs() < 1e-6);
        assert!(
            (b.structure.atoms[2].pos[0] - 0.16).abs() < 1e-6,
            "O5' should be at 0.16 nm"
        );
        assert_eq!(b.n_unplaced, 6);
    }

    #[test]
    fn a_torn_backbone_leaves_a_gap_and_the_gap_is_counted() {
        // Residue 0's O3' at 4.0 A, residue 1's P at 5.5 A: a 1.5 A step, bonded.
        let mut ok = BTreeMap::new();
        ok.insert(0usize, synthetic_residue(0.0));
        ok.insert(1usize, synthetic_residue(5.5));
        let seq = vec!['G'; 2];
        let joined = assemble(&ok, &seq, 2, SequenceSource::AllG);
        assert_eq!(joined.n_backbone_gaps, 0);

        // Push the second residue far away: no bond, and the gap is reported.
        let mut torn = BTreeMap::new();
        torn.insert(0usize, synthetic_residue(0.0));
        torn.insert(1usize, synthetic_residue(20.0));
        let broken = assemble(&torn, &seq, 2, SequenceSource::AllG);
        assert_eq!(broken.n_backbone_gaps, 1, "a torn step must be counted");
        assert_eq!(
            broken.structure.bonds.len(),
            joined.structure.bonds.len() - 1,
            "the torn step must not be drawn as a long stick"
        );
    }

    #[test]
    fn a_jump_in_the_index_sequence_is_a_strand_break_not_a_torn_bond() {
        // Residues 0 and 7 are not adjacent in the design, so a large separation
        // between them is a strand boundary and must not be charged as a defect.
        let mut placed = BTreeMap::new();
        placed.insert(0usize, synthetic_residue(0.0));
        placed.insert(7usize, synthetic_residue(50.0));
        let seq = vec!['G'; 8];
        let b = assemble(&placed, &seq, 8, SequenceSource::AllG);
        assert_eq!(b.n_backbone_gaps, 0);
    }

    /// The atoms half of the seam check. `draw_atoms` moved to `rnatwine-app`
    /// with the rest of the GPU instance building in Phase 10, so the
    /// "...and they are drawable" half lives there, in
    /// `rnatwine-app/tests/atom_seam.rs`, under the SAME test function name.
    #[test]
    fn the_seam_the_renderer_declared_is_now_implemented() {
        let mut placed = BTreeMap::new();
        placed.insert(0usize, synthetic_residue(0.0));
        let src = PdbAtomSource::new(assemble(&placed, &['G'], 1, SequenceSource::AllG).structure);
        let s = src.atoms().expect("atoms");
        assert_eq!(s.n_residues(), 1);
        assert!(!s.atoms.is_empty(), "the wired source must produce atoms");
    }
}
