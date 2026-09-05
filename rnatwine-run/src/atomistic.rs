//! Defines the seam between an atomistic (ball-and-stick) atom source and the renderer.
//!
//! An [`AtomSource`] implementation supplies atoms without the renderer,
//! camera, or picking code needing to change.
//!
//! Each atom needs an element, a position in nm, and a residue index matching
//! the coarse model's nucleotide numbering - a wrong index silently mispoints
//! selection and per-nucleotide strain colouring.
//!
//! Long-form notes: docs/app.md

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

    /// Ball radius in nm for ball-and-stick — the reduced radii convention uses,
    /// not the van der Waals radius, scaled so bonds remain visible.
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

/// Default multiplier on [`Element::ball_radius_nm`]; 1.0 draws the reduced
/// radii unscaled.
///
/// Named rather than a literal 1.0 since the app carries it as a live setting.
pub const BALL_SCALE_DEFAULT: f32 = 1.0;

/// Bond cylinder radius for ball-and-stick, nm — thinner than the smallest
/// ball radius (hydrogen's 0.025) so sticks read as bonds, not fused tubes.
pub const STICK_RADIUS_NM: f32 = 0.018;

/// Default full-atom colouring on first solve: [`AtomColouring::Residue`],
/// the displacement ramp, not CPK - CPK can't distinguish fold features since
/// element composition doesn't vary between designs. CPK stays selectable in View.
pub const ATOM_COLOURING_DEFAULT: AtomColouring = AtomColouring::Residue;

/// One atom.
#[derive(Debug, Clone, Copy)]
pub struct Atom {
    /// Position, **nm** - matches the coarse model. PDB files are in Angstrom;
    /// the implementor must convert.
    pub pos: [f32; 3],
    /// Element.
    pub element: Element,
    /// Index of the nucleotide this atom belongs to, in the coarse model's
    /// numbering (see module docs).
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
    /// Check before drawing - an out-of-range index means the models disagree and colouring would silently index the wrong nucleotide.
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
    /// # Errors: implementation-defined.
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
#[path = "tests/atomistic.rs"]
mod tests;
