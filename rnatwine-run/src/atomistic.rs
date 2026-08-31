//! The seam for the atomistic (ball-and-stick) representation.
//!
//! # Why this is a seam and not an implementation
//!
//! The PDB-export track owns `rnatwine-pdb` and is running concurrently with
//! this one, so there is no atom-producing API to call yet. Rather than block,
//! the atomistic path is defined here as a trait plus a concrete
//! [`AtomicStructure`] type that the renderer can already draw. When
//! `rnatwine-pdb` lands, wiring it up means writing one `impl AtomSource` — the
//! renderer, the camera, the picking and the PNG path need no changes, because
//! they consume [`AtomicStructure`], not a PDB.
//!
//! `rnatwine_app::atomistic::draw_atoms` turns an [`AtomicStructure`] into GPU
//! instances. It lives in the app crate rather than here because it emits the
//! renderer's instance structs; this module is the atom data and the seam, so it
//! stays free of GUI dependencies and the CLI can reach it (Phase 10).
//!
//! # What the implementor has to supply
//!
//! Atoms with **element**, **position in nm**, and a **residue index**, plus a
//! bond list. The residue index is load-bearing: it is what lets a click on an
//! atom resolve to the nucleotide the rest of the UI is indexed by, and what
//! lets the coarse model's per-nucleotide strain colour an atomistic view.
//! An implementor that cannot supply it should say so rather than inventing one
//! — a wrong residue mapping produces a viewer where selection silently points
//! at the wrong nucleotide.

use crate::colour::{self, Rgb};

/// A chemical element, to the extent the renderer cares.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Element {
    /// Carbon.
    C,
    /// Nitrogen.
    N,
    /// Oxygen.
    O,
    /// Phosphorus.
    P,
    /// Hydrogen.
    H,
    /// Anything else.
    Other,
}

impl Element {
    /// Parse from a PDB element field or an atom name's leading character.
    #[must_use]
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_uppercase().as_str() {
            "C" => Self::C,
            "N" => Self::N,
            "O" => Self::O,
            "P" => Self::P,
            "H" => Self::H,
            _ => Self::Other,
        }
    }

    /// CPK colour, the convention every molecular viewer uses. Deviating from it
    /// makes a structure unreadable to anyone who has seen one before.
    #[must_use]
    pub fn colour(self) -> Rgb {
        colour::srgb_hex(match self {
            Self::C => 0x90_90_90,
            Self::N => 0x30_50_f8,
            Self::O => 0xff_0d_0d,
            Self::P => 0xff_80_00,
            Self::H => 0xff_ff_ff,
            Self::Other => 0xbf_bf_bf,
        })
    }

    /// Ball radius in nm for ball-and-stick. Not the van der Waals radius —
    /// these are the reduced radii ball-and-stick conventionally uses, scaled so
    /// bonds remain visible.
    #[must_use]
    pub fn ball_radius_nm(self) -> f32 {
        match self {
            Self::H => 0.025,
            Self::C | Self::N | Self::O => 0.040,
            Self::P => 0.055,
            Self::Other => 0.040,
        }
    }
}

/// Default multiplier on [`Element::ball_radius_nm`].
///
/// 1.0 draws the reduced radii that method documents. Exposed as a named constant
/// because the app carries it as a live setting and a magic 1.0 at the call site
/// reads as "no scaling implemented" rather than "scaling defaults to identity".
pub const BALL_SCALE_DEFAULT: f32 = 1.0;

/// Bond cylinder radius for ball-and-stick, nm.
///
/// Thinner than the smallest ball radius (hydrogen's 0.025) so a stick reads as a
/// bond between atoms rather than as a fused tube.
pub const STICK_RADIUS_NM: f32 = 0.018;

/// How the full-atom view is coloured on first solve.
///
/// [`AtomColouring::Residue`] — the nucleotide ramp, which under the default
/// `ColourMode::Displacement` is the "shift from start" map. **Not CPK**, which
/// was the default until Phase 10 and which the user reported as unreadable at
/// full-atom scale.
///
/// The reason is that element composition does not vary between RNA origami
/// designs: CPK draws every fold in the same red/orange/blue speckle, and at the
/// nanopore's 54,866 atoms it becomes a uniform pink-violet mass in which no
/// helix, seam or pore neck is distinguishable. The displacement ramp instead
/// localises where this run moved relative to its built coordinates, which is the
/// question a relaxation viewer exists to answer. Measured side by side at 3HT,
/// 6HBC_prog and Nanopore_8H_bKL (`examples/atomistic_renders.rs`, renders in
/// `renders/`); PORT_LOG Phase 10 records the comparison.
///
/// A named constant rather than a literal at the app's construction site so the
/// choice is testable without a GPU — `RnatwineApp` cannot be built in a test.
/// CPK remains selectable in the View tab.
pub const ATOM_COLOURING_DEFAULT: AtomColouring = AtomColouring::Residue;

/// One atom.
#[derive(Debug, Clone, Copy)]
pub struct Atom {
    /// Position, **nm** — the same unit as the coarse model, so the two
    /// representations superimpose without a scale factor. A PDB file is in
    /// Angstrom; the implementor converts.
    pub pos: [f32; 3],
    /// Element.
    pub element: Element,
    /// Index of the nucleotide this atom belongs to, in the coarse model's
    /// numbering. See the module docs — this is what ties the two
    /// representations together.
    pub residue: u32,
}

/// An atomistic structure ready to draw.
#[derive(Debug, Clone, Default)]
pub struct AtomicStructure {
    /// Atoms.
    pub atoms: Vec<Atom>,
    /// Covalent bonds as index pairs into `atoms`.
    pub bonds: Vec<(u32, u32)>,
}

impl AtomicStructure {
    /// Number of distinct residues referenced.
    #[must_use]
    pub fn n_residues(&self) -> usize {
        let mut v: Vec<u32> = self.atoms.iter().map(|a| a.residue).collect();
        v.sort_unstable();
        v.dedup();
        v.len()
    }

    /// Whether every atom's residue index is inside `n_nt`.
    ///
    /// Worth checking before drawing: an out-of-range index means the atomistic
    /// and coarse models disagree about the design, and per-residue colouring
    /// would silently index the wrong nucleotide.
    #[must_use]
    pub fn residues_within(&self, n_nt: usize) -> bool {
        self.atoms.iter().all(|a| (a.residue as usize) < n_nt)
    }
}

/// The seam. Implement this in a crate that can produce atoms — the PDB track's
/// exporter is the intended implementor.
pub trait AtomSource {
    /// Produce the atomistic structure for a design, in nm.
    ///
    /// # Errors
    /// Implementation-defined.
    fn atoms(&self) -> anyhow::Result<AtomicStructure>;
}

/// How atoms are coloured.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AtomColouring {
    /// CPK by element.
    Element,
    /// Per-residue colour supplied by the caller — this is how the coarse
    /// model's strain map is carried into the atomistic view.
    Residue,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::colour::Rgb;

    /// Two residues, four atoms each, chained.
    fn synthetic() -> AtomicStructure {
        let mut atoms = Vec::new();
        for r in 0..2u32 {
            for (k, e) in [Element::P, Element::O, Element::C, Element::N]
                .iter()
                .enumerate()
            {
                atoms.push(Atom {
                    pos: [r as f32 * 0.34 + k as f32 * 0.05, 0.0, 0.0],
                    element: *e,
                    residue: r,
                });
            }
        }
        let bonds = (0..atoms.len() as u32 - 1).map(|i| (i, i + 1)).collect();
        AtomicStructure { atoms, bonds }
    }

    #[test]
    fn the_full_atom_view_defaults_to_the_nucleotide_ramp_not_cpk() {
        // Phase 10, at the user's request: "CPK coloring looks bad in full-atom,
        // default to the shift from start coloring please."
        //
        // `AtomColouring::Residue` takes its colours from the caller's
        // `residue_colours`, which `app.rs` fills from
        // `scene.colours(opts.colour_mode, cap)` — so with `ViewOptions`'
        // `colour_mode` defaulting to `Displacement`, the full-atom view shows the
        // shift-from-built map. CPK carries no fold information: RNA's element
        // composition is the same in every design.
        assert_eq!(
            ATOM_COLOURING_DEFAULT,
            AtomColouring::Residue,
            "the full-atom default must be the nucleotide ramp, not CPK"
        );
        assert_ne!(
            ATOM_COLOURING_DEFAULT,
            AtomColouring::Element,
            "CPK is an override, not the default"
        );
    }

    #[test]
    fn residue_colouring_uses_the_supplied_ramp_and_element_colouring_ignores_it() {
        // The mechanism behind the default: under `Residue` the caller's ramp wins,
        // which is what carries the coarse view's displacement map into the atoms.
        // Under `Element` the same ramp is ignored. If these two ever agreed, the
        // default would be cosmetic rather than a change of what is encoded.
        let s = synthetic();
        let ramp: Vec<Rgb> = vec![[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        // Residue 0's atoms are P, O, C, N — four DIFFERENT CPK colours, but one
        // ramp colour.
        let per_atom_residue: Vec<Rgb> = s.atoms.iter().map(|a| ramp[a.residue as usize]).collect();
        let per_atom_element: Vec<Rgb> = s.atoms.iter().map(|a| a.element.colour()).collect();
        assert_eq!(
            per_atom_residue[0], per_atom_residue[1],
            "one colour per residue"
        );
        assert_ne!(
            per_atom_element[0], per_atom_element[1],
            "CPK varies within a residue, so it cannot encode a per-nucleotide map"
        );
        assert_ne!(
            per_atom_residue[0], per_atom_element[0],
            "the two modes must encode different things"
        );
    }

    #[test]
    fn element_colours_follow_the_cpk_convention() {
        // Deviating from CPK makes a structure unreadable to anyone who has seen
        // one before. Oxygen red, nitrogen blue, phosphorus orange.
        assert!(Element::O.colour()[0] > Element::O.colour()[2]);
        assert!(Element::N.colour()[2] > Element::N.colour()[0]);
        assert!(Element::P.colour()[0] > Element::P.colour()[2]);
        assert_eq!(Element::parse(" p "), Element::P);
        assert_eq!(Element::parse("SE"), Element::Other);
    }

    #[test]
    fn a_residue_index_past_the_coarse_model_is_detectable_before_drawing() {
        let mut s = synthetic();
        assert!(s.residues_within(2));
        s.atoms[0].residue = 99;
        assert!(
            !s.residues_within(2),
            "out-of-range residue went undetected"
        );
    }

    #[test]
    fn the_seam_is_implementable_without_touching_this_crate() {
        // The point of the trait: a downstream crate supplies atoms and the
        // renderer needs no change. If this compiles, the seam holds.
        struct Fake;
        impl AtomSource for Fake {
            fn atoms(&self) -> anyhow::Result<AtomicStructure> {
                Ok(synthetic())
            }
        }
        let s = Fake.atoms().unwrap();
        assert_eq!(s.n_residues(), 2);
    }
}
