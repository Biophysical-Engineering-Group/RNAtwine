//! Native desktop application for RNAtwine: load a design, solve, view in 3D, export PDB.
//!
//! egui for the shell, wgpu for the molecular viewer. The headless pipeline (discovery,
//! load/solve/save/export, run files, scene reduction) lives in [`rnatwine_run`] and is
//! re-exported below. This crate holds the renderer and shell: [`render`] (pipelines,
//! instance buffers, depth/pick targets), [`build_draw`] (scene -> GPU instances),
//! [`atomistic`] (`AtomicStructure` -> GPU instances), [`offscreen`] (headless PNG/pick
//! readback), [`raster`] (shared draw-to-target path), [`drawstate`] (egui-wgpu paint
//! callback resources), [`prefs`] (remembered folder), [`app`] (the egui shell).
//!
//! Nothing in this crate computes physics; all numbers come from `rnatwine-core`'s
//! `fold_plain` and `analysis::report::check`, plus one extra `energy_gradient_full`
//! at the relaxed geometry for the per-vertex strain map.
//!
//! Invariants the UI must respect:
//! 1. Never show `kl_formed` alone — it is a twist-register test, not a distance test;
//!    [`scene::KlUnit::describe`] always prints gap and twist error together.
//! 2. Never pool distinct KL failure populations — [`scene::Scene::kl_stats`] reports
//!    per [`scene::FailureMode`].
//! 3. The per-vertex split is truss strain only, not total strain (object terms
//!    contribute nothing); [`scene::Scene::strain_caveat`] is the UI label.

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
