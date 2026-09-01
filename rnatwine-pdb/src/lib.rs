//! Atomistic (all-atom PDB) export of a relaxed RNAtwine coarse-grained model.
//!
//! The elastic solver produces one coordinate per nucleotide. This crate turns
//! that into atoms by generating geometry that is correct by construction and
//! placing it onto the coarse trace:
//!
//! 1. **Helical stacks** ([`place::stack_atoms`]) — generate an ideal A-form
//!    duplex per stack, bend it onto the relaxed centreline, superpose on C1'.
//!    This carries most of the structure and everything else references it.
//! 2. **Short paired runs** ([`place::place_short_paired_runs`]) — 1-2 bp runs
//!    that have no axis of their own inherit the frame of the helix they abut.
//! 3. **Kissing loops** ([`kl::place_kl_rigid`]) — placed as ONE rigid library
//!    unit per loop, so the motif's two-fold interface survives exactly and the
//!    accumulated difference from the coarse trace appears at the outer ends.
//! 4. **Bulges and loop-outs** ([`kl::place_aa_bulges`],
//!    [`place::place_loop_outs`]).
//! 5. **Hairpins** ([`place::place_hairpin`]) — a library motif superposed on
//!    its closing pair.
//! 6. **Everything else** ([`place::place_linker`]) — one monomer at its relaxed
//!    C1', oriented at its neighbours.
//! 7. **Repair** ([`kl::refit_kl_bodies`], [`repair::close_backbone`],
//!    [`repair::repair_crossover_linkage`]) — rigid refit of each KL body, then
//!    backbone rotation to close junction bonds without moving any base.
//!
//! Each pass may claim only nucleotides no earlier pass took.
//!
//! # No filesystem dependency
//!
//! Both residue libraries are `include_str!`'d — see [`residues`]. A built
//! binary carries its own geometry.
//!
//! # Judging an export
//!
//! [`repair::backbone_defects`] gives the acceptance test: O3'(i)-P(i+1) should
//! be 1.60 A, and the fraction inside 1.45-1.75 A is the headline number. Never
//! read the atom count alone — a file with every atom present and a torn
//! backbone has the same count as a correct one.

#![forbid(unsafe_code)]

pub mod duplex;
pub mod error;
pub mod export;
pub mod kl;
pub mod la;
pub mod place;
pub mod powell;
pub mod repair;
pub mod residues;
pub mod seq;
pub mod write;

pub use error::{Error, Result};
pub use export::{export, export_pdb, ExportOptions, ExportReport};
pub use place::Placed;
pub use write::write_pdb;
