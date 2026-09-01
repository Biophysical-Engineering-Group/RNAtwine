//! Post-solve analysis: the four report metrics, helix fitting, A/B comparison.
//!
//! `analysis::helixfit` and `model::helixfit` are distinct modules.

pub mod ab;
pub mod helixfit;
pub mod lm;
pub mod report;
