//! `rnatwine-core` — elastic relaxation of RNA origami designs.
//!
//! Implements the physics terms `configs/adopted.toml` activates, plus the defaults-ON
//! settings of `pipeline.build_solve_model`. Relaxation is one deterministic pass; there is
//! no multistart.
//!
//! Long-form notes: docs/term_reference.md

#![forbid(unsafe_code)]

pub mod analysis;
pub mod config;
pub mod error;
pub mod geom;
pub mod io;
pub mod linalg;
pub mod model;
pub mod pipeline;
// Resolves design inputs via `RNATWINE_DESIGNS`; this crate ships no design data.
pub mod registry;
pub mod solve;
pub mod units;

pub use error::{Error, Result};
pub use units::{OXU_TO_ANG, OXU_TO_NM};
