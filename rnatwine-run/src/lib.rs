//! Headless RNAtwine pipeline: discover designs, load, solve, save, export.
//!
//! Shared by the GUI and CLI; must not depend on `eframe`, `wgpu`, `egui` or `rfd` (checked by
//! CI and `scripts/check-headless.sh`). Never show `kl_formed` alone (a twist-register test),
//! and the per-vertex split is truss strain only, not a partition of total energy.
//!
//! Long-form notes: docs/app.md

#![forbid(unsafe_code)]

pub mod adjust;
pub mod assembly_ui;
pub mod atomistic;
pub mod blocks;
pub mod blueprint;
pub mod breathe;
pub mod camera;
pub mod colour;
pub mod discover;
pub mod experiment;
pub mod history;
pub mod import;
pub mod kl_close;
pub mod klbreak;
pub mod knobs;
pub mod loader;
pub mod maprelax;
pub mod math;
pub mod open;
pub mod params;
pub mod pdb_source;
pub mod progress;
pub mod provenance;
pub mod ring_scan;
pub mod runfile;
pub mod scene;
pub mod session;
pub mod setups;
pub mod shown;
pub mod source_numbering;

pub use scene::{ColourMode, Scene};
