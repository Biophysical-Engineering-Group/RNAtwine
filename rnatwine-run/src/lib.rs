//! Headless RNAtwine pipeline: **discover designs, load, solve, save, export**.
//!
//! This crate is the single implementation of that path. Both front ends call
//! it — the GUI (`rnatwine-app`) and the CLI (`rnatwine-cli`) — so there is one
//! load/solve/save/export pipeline rather than two to keep in agreement, and a
//! parity number measured through either front end describes the same code.
//!
//! Nothing here depends on a GUI crate. That is the crate's defining
//! constraint, not an incidental property: `rnatwine-cli` builds on a bare
//! Linux runner with no GTK, no X11/Wayland and no Vulkan loader because this
//! crate names none of `eframe`, `wgpu`, `egui` or `rfd`. A CI job asserts it
//! (`cargo tree -p rnatwine-cli`), and `dev/check-headless.sh` is the local
//! form of the same check.
//!
//! # Module map
//!
//! | module | responsibility |
//! |---|---|
//! | [`math`] | the `f32` linear algebra, with the wgpu 0..1 depth convention |
//! | [`camera`] | arcball, framing, and the **reproducible axis-sign** fix |
//! | [`colour`] | ramps and palette, carried over from the HTML viewer's calibrations |
//! | [`scene`] | a solved case reduced to per-nucleotide scalars and classified bonds |
//! | [`discover`] | scanning a **folder** for designs, and whether each will build |
//! | [`loader`] | `build_case` -> `fold_plain` -> `check` -> [`scene::Scene`] |
//! | [`atomistic`] | atom data types and the `AtomSource` seam |
//! | [`pdb_source`] | the `impl AtomSource` that plugs `rnatwine-pdb` in |
//! | [`session`] | design discovery, the worker thread, load/save/export |
//! | [`runfile`] | a solved run on disk, so a picture costs no re-solve |
//! | [`knobs`] | the editable parameter set, its labels and its diffs |
//! | [`params`] | the parameter taxonomy the knobs are drawn from |
//! | [`provenance`] | the stamp written into exported `.dat` and `.pdb` |
//! | [`history`] | A/B comparison of two solved runs |
//!
//! `math`, `camera`, `colour` and `scene` live here rather than in the app
//! because [`session`] and [`loader`] need them and they compute geometry, not
//! pixels. The renderer's own modules — pipelines, instance buffers, the egui
//! shell, the headless wgpu device — stayed in `rnatwine-app`, as did
//! `atomistic::draw_atoms`, which emits GPU instance structs.
//!
//! # Physics boundary
//!
//! Nothing in this crate computes physics. Every number reported comes from
//! `rnatwine-core`'s `fold_plain` and `analysis::report::check`, plus exactly
//! one extra `energy_gradient_full` at the relaxed geometry for the per-vertex
//! strain map.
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

pub mod atomistic;
pub mod camera;
pub mod colour;
pub mod discover;
pub mod history;
pub mod knobs;
pub mod loader;
pub mod math;
pub mod params;
pub mod pdb_source;
pub mod provenance;
pub mod runfile;
pub mod scene;
pub mod session;

pub use scene::{ColourMode, Scene};
