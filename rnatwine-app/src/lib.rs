//! Native desktop application for RNAtwine: load a design, solve, view in 3D, export PDB.
//!
//! egui for the shell, wgpu for the molecular viewer; the headless pipeline lives in
//! [`rnatwine_run`] and is re-exported below.
//!
//! Nothing here computes physics: every number comes from `rnatwine-core`, plus one
//! `energy_gradient_full` at the relaxed geometry for the per-vertex strain map, which
//! is truss strain only ([`scene::Scene::strain_caveat`] is the UI label).
//!
//! Long-form notes: docs/app.md

#![forbid(unsafe_code)]

/// Re-exported from `eframe` rather than depended on directly, so this crate can't
/// resolve a `wgpu` version distinct from the one `egui-wgpu` is compiled against.
pub use eframe::wgpu;

pub mod app;
pub mod atomistic;
pub mod build_draw;
pub mod drawstate;
pub mod offscreen;
pub mod prefs;
pub mod raster;
pub mod render;

// The headless pipeline, re-exported so `rnatwine_app::<module>` paths keep
// resolving. These are the SAME modules `rnatwine-cli` uses; there is one
// pipeline, not two.
pub use rnatwine_run::{
    camera, colour, discover, history, knobs, loader, math, params, pdb_source, provenance,
    runfile, scene, session,
};

pub use build_draw::ViewOptions;
pub use rnatwine_run::camera::Camera;
pub use rnatwine_run::scene::{ColourMode, Scene};
