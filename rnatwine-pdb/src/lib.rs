//! Atomistic (all-atom PDB) export of a relaxed RNAtwine coarse-grained model.
//!
//! Python: `rnatwine/io/pdb.py` (2351 lines), plus `model/aform.py`'s duplex
//! generator and `data/residues.py`'s monomer table, which it depends on.
//!
//! # What the exporter does
//!
//! The elastic solver produces one coordinate per nucleotide. This crate turns
//! that into atoms, by generating geometry that is correct by construction and
//! then placing it onto the coarse trace:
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
//! The order is the algorithm: each pass may claim only nucleotides no earlier
//! pass took.
//!
//! # No filesystem dependency
//!
//! Both residue libraries are `include_str!`'d — see [`residues`] for the
//! packaging failure that removes. A built binary carries its own geometry.
//!
//! # Judging an export
//!
//! [`repair::backbone_defects`] gives the acceptance test: O3'(i)-P(i+1) should
//! be 1.60 A, and the fraction inside 1.45-1.75 A is the headline number. Never
//! read the atom count alone — a file with every atom present and a torn
//! backbone has the same count as a correct one.
//!
//! # Reading the numbers in these docs
//!
//! **Provenance convention, and it matters.** Two kinds of measurement appear in
//! this crate's documentation and they are not interchangeable:
//!
//! * **Upstream findings**, phrased *"Python records"* / *"measured upstream"* /
//!   *"recorded in `io/pdb.py`"*. These are transcribed from the Python source's
//!   own comments — the deposited-structure surveys (7ptk, 7ptl, 7ptq, 7pts,
//!   7qdu), the per-design counts, the rejected-approach post-mortems. They are
//!   quoted because they are the *reasons* the algorithm is shaped the way it
//!   is, and losing them would make the port's odd-looking branches
//!   unmaintainable. **This port has NOT independently reproduced them**; they
//!   are as trustworthy as the upstream repo and no more.
//! * **This port's own measurements**, phrased *"measured here"* and always
//!   backed by a test in `tests/` or a number recorded in `PORT_LOG.md` with the
//!   command that produced it.
//!
//! When a doc comment quotes a figure without saying which kind it is, treat it
//! as upstream. Do not cite either kind as a property of the Rust exporter
//! without re-running the measurement.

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
