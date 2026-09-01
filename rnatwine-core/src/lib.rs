//! `rnatwine-core` — elastic relaxation of RNA origami designs, ported from the
//! Python `rnatwine` package (v0.44.0).
//!
//! # Scope
//!
//! This is the **adopted path only**: the physics terms that `configs/adopted.toml`
//! plus the defaults-ON settings of `pipeline.build_solve_model` actually activate.
//! Terms the Python repo documents as default-OFF or as rejected experiments
//! (dovetail, junctwist, smoothbend, stackjoin, cxlinker, dxbalance, coaxchain,
//! nick steps, bulgestep, twistrepeat, klseam, bkl_elbow, bulge_kl and branch_kl
//! templates) are deliberately absent. `solve/multistart.py` is gone upstream; the
//! approved route is one deterministic relax from the built geometry.
//!
//! # Naming
//!
//! Ported functions and constants keep their Python names (`read_configuration`,
//! `classify_edges`, `OXU_TO_ANG`, `K_KL_PHYSICAL`, ...) so the two codebases can
//! be read side by side. Where Rust conventions would rename something, the
//! Python name is given in the doc comment.

#![forbid(unsafe_code)]

pub mod analysis;
pub mod config;
pub mod error;
pub mod geom;
pub mod io;
pub mod linalg;
pub mod model;
pub mod pipeline;
// Where design inputs come from. Not physics: this crate ships no design data,
// and every consumer resolves `RNATWINE_DESIGNS` through here so there is one
// answer to "where are the designs" rather than one per test file.
pub mod registry;
pub mod solve;
pub mod units;

pub use error::{Error, Result};
pub use units::{OXU_TO_ANG, OXU_TO_NM};
