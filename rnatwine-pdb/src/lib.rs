//! Builds atomistic (all-atom PDB) structures from a relaxed RNAtwine model, pass by pass.
//!
//! Each pass may claim only nucleotides no earlier pass took; residue libraries are embedded via `include_str!`.
//!
//! Judge an export by `repair::backbone_defects`, not atom count alone.
//!
//! Long-form notes: docs/pdb_export.md

#![forbid(unsafe_code)]

pub mod aform_unit;
pub mod akl_unit;
pub mod contacts;
pub mod crossover_unit;
pub mod duplex;
pub mod error;
pub mod export;
pub mod hih_unit;
pub mod kl;
pub mod kl120_unit;
pub mod la;
pub mod oxframe;
pub mod par;
pub mod pdbread;
pub mod place;
pub mod powell;
pub mod progress;
pub mod propagate;
pub mod quality;
pub mod relief;
pub mod repair;
pub mod residues;
pub mod seq;
pub mod steric;
pub mod write;

pub use error::{Error, Result};
pub use export::{
    export, export_pdb, place_for_pdb, write_placed_pdb, ExportOptions, ExportReport,
    PlacedStructure,
};
pub use place::Placed;
pub use write::write_pdb;
