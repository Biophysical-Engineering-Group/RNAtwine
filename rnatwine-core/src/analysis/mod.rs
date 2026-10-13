//! Post-solve analysis: the four report metrics, helix fitting, A/B comparison, and the
//! build-time validation of the as-built coordinates.
//!
//! `analysis::helixfit` and `model::helixfit` are distinct modules.
//! `analysis::validate` scores geometry against absolute covalent limits, where
//! `analysis::report` scores a solve against its own model.
//!
//! Long-form notes: docs/term_reference.md

pub mod ab;
pub mod helixfit;
pub mod kl_break;
pub mod lattice_score;
pub mod lm;
pub mod report;
pub mod rigidity;
pub mod validate;
