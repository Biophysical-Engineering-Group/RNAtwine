//! Post-solve analysis: the four report metrics, helix fitting, A/B comparison.
//!
//! Note `analysis::helixfit` is a DIFFERENT module from `model::helixfit` in the
//! Python source; both are ported, under their original names.

pub mod ab;
pub mod helixfit;
pub mod lm;
pub mod report;
