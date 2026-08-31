//! Native desktop application for RNAtwine: **load a design, solve, view in 3D,
//! export PDB**.
//!
//! egui for the shell, wgpu for the molecular viewer. The viewer is all-new code
//! — there is no Rust equivalent of 3Dmol.js — so this crate carries the whole
//! rendering stack: instanced impostor pipelines, an arcball camera, a GPU pick
//! buffer, and a headless path that renders the same scene to a PNG.
//!
//! # Module map
//!
//! The **headless** pipeline — discovery, load/solve/save/export, run files,
//! the parameter knobs, the scene reduction and its geometry — lives in
//! [`rnatwine_run`] and is re-exported below, so `rnatwine_app::session`,
//! `rnatwine_app::scene` and friends keep resolving. Phase 10 moved it there so
//! `rnatwine-cli` could stop linking `eframe`/`wgpu`/`rfd`; see that crate's
//! docs for why.
//!
//! What remains here is the renderer and the shell — the parts that need a GPU
//! or a window:
//!
//! | module | responsibility |
//! |---|---|
//! | [`render`] | pipelines, instance buffers, depth and pick targets |
//! | [`build_draw`] | scene + view options -> GPU instances |
//! | [`atomistic`] | `AtomicStructure` -> GPU instances (`draw_atoms`) |
//! | [`offscreen`] | headless device, PNG output, pick readback |
//! | [`raster`] | the shared draw-to-a-target path |
//! | [`drawstate`] | the egui-wgpu paint callback resources |
//! | [`prefs`] | the folder the app reopens at, remembered across launches |
//! | [`app`] | the egui shell |
//!
//! # Physics boundary
//!
//! Nothing in this crate computes physics. Every number displayed comes from
//! `rnatwine-core`'s `fold_plain` and `analysis::report::check`, and the crate
//! adds exactly one extra evaluation — an `energy_gradient_full` at the relaxed
//! geometry — for the per-vertex strain map.
//!
//! # Three rules this crate is required to respect
//!
//! 1. **Never show `kl_formed` alone.** It is a 5-degree twist-register test,
//!    not a distance test: 5HTA reads 0/4 formed and 6HBC_prog 0/5 with *every*
//!    rung gap closed at 10.03 A. [`scene::KlUnit`] carries gap and twist error
//!    together and [`scene::KlUnit::describe`] always prints both.
//! 2. **Never pool distinct KL failure populations.** 6HBC_prog's clasp loop
//!    fails at 80.707 deg against its four body loops' 17.2-17.3 —
//!    [`scene::FailureMode`] keeps them apart and [`scene::Scene::kl_stats`]
//!    reports per mode.
//! 3. **The per-vertex split is not a partition of the energy.** Object terms
//!    contribute nothing to it, so it is truss strain, not total strain.
//!    [`scene::Scene::strain_caveat`] is the label the UI shows.

#![forbid(unsafe_code)]

/// wgpu, re-exported from `eframe` rather than depended on directly.
///
/// This is deliberate and load-bearing. `egui-wgpu` is compiled against one
/// specific `wgpu` version; if this crate also named `wgpu` in its own
/// `[dependencies]` and cargo resolved a different semver-incompatible version,
/// the two would be *distinct types with identical names*. The failure surfaces
/// as "expected `wgpu::RenderPass`, found `wgpu::RenderPass`" at the egui
/// integration boundary — not at link time, and not anywhere near the cause.
/// Taking the re-export makes that unrepresentable.
pub use eframe::wgpu;

pub mod app;
pub mod atomistic;
pub mod build_draw;
pub mod drawstate;
pub mod offscreen;
pub mod prefs;
pub mod raster;
pub mod render;

// The headless pipeline, re-exported so `rnatwine_app::<module>` paths and
// PORT_LOG's citations keep resolving after the Phase 10 crate split. These are
// the SAME modules `rnatwine-cli` uses; there is one pipeline, not two.
pub use rnatwine_run::{
    camera, colour, discover, history, knobs, loader, math, params, pdb_source, provenance,
    runfile, scene, session,
};

pub use build_draw::ViewOptions;
pub use rnatwine_run::camera::Camera;
pub use rnatwine_run::scene::{ColourMode, Scene};
