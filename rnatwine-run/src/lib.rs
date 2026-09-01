//! Headless RNAtwine pipeline: discover designs, load, solve, save, export.
//!
//! Shared by the GUI (`rnatwine-app`) and the CLI (`rnatwine-cli`). This crate
//! must not name `eframe`, `wgpu`, `egui` or `rfd`: `rnatwine-cli` builds with no
//! GTK, X11/Wayland or Vulkan loader. Checked by `cargo tree -p rnatwine-cli` in
//! CI and by `scripts/check-headless.sh` locally.
//!
//! `math`, `camera`, `colour` and `scene` are here rather than in `rnatwine-app`
//! because they compute geometry rather than pixels, and [`session`] and
//! [`loader`] need them.
//!
//! Nothing in this crate computes physics: every number reported comes from
//! `rnatwine-core`, plus one `energy_gradient_full` at the relaxed geometry for
//! the per-vertex strain map.
//!
//! # Three rules this crate is required to respect
//!
//! 1. **Never show `kl_formed` alone.** It is a 5-degree twist-register test, not
//!    a distance test; [`scene::KlUnit::describe`] always prints gap and twist.
//! 2. **Never pool distinct KL failure populations** — [`scene::FailureMode`].
//! 3. **The per-vertex split is not a partition of the energy.** Object terms
//!    contribute nothing to it, so it is truss strain, not total strain; the UI
//!    label is [`scene::Scene::strain_caveat`].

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
