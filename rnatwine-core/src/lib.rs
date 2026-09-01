//! `rnatwine-core` — elastic relaxation of RNA origami designs.
//!
//! Implements the physics terms activated by `configs/adopted.toml` plus the
//! defaults-ON settings of `pipeline.build_solve_model`: dovetail, junctwist,
//! smoothbend, stackjoin, cxlinker, dxbalance, coaxchain, nick steps, bulgestep,
//! twistrepeat, klseam, bkl_elbow, bulge_kl and branch_kl templates are not
//! implemented. Relaxation is one deterministic pass; there is no multistart.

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
