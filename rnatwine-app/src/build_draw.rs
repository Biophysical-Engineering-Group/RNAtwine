//! Turning a [`Scene`] into GPU instances: the representation layer.
//!
//! [`build`] is a pure function of `(scene, options)`. The built geometry is drawn
//! as a thin pale-gray backbone behind the relaxed structure in the same frame,
//! toggled by [`ViewOptions::show_built`].
//!
//! Long-form notes: docs/app.md

use crate::render::{CylinderInstance, DrawData, SphereInstance};
use rnatwine_run::colour::{self, palette, Rgb};
use rnatwine_run::math::{add, length, normalize_or, scale, sub, Vec3};
use rnatwine_run::scene::{BondKind, ColourMode, Scene};

/// Everything the user can toggle about the picture.
#[derive(Debug, Clone)]
pub struct ViewOptions {
    /// Which scalar drives the nucleotide color ramp.
    pub colour_mode: ColourMode,
    /// Draw base-pair rungs.
    pub show_rungs: bool,
    /// Draw KL bonds (thick, color-coded by outcome).
    pub show_kl: bool,
    /// Draw undeclared bKL bonds in their own color; distinguishes them from
    /// ordinary rungs, which they would otherwise be indistinguishable from.
    pub show_bkl: bool,
    /// Draw crossovers in their own color.
    pub show_crossovers: bool,
    /// Overlay the built geometry as a pale backbone.
    pub show_built: bool,
    /// Draw clash markers.
    pub show_clashes: bool,
    /// Draw the relaxed structure at all. Turning it off with `show_built` on
    /// gives the HTML viewer's "start" state.
    pub show_relaxed: bool,
    /// Nucleotide sphere radius, nm.
    pub sphere_radius: f32,
    /// Selected nucleotide, highlighted and enlarged.
    pub selected: Option<u32>,
    /// KL unit to highlight; all its members are enlarged.
    pub highlight_kl: Option<u32>,
    /// Cap for the strain ramp. `None` uses the scene's own p95.
    pub strain_cap: Option<f32>,
    /// Fade geometry that is not part of the active highlight. Applies only
    /// while a highlight is active (a selection or a KL unit); with nothing
    /// highlighted, nothing is dimmed.
    pub dim_unhighlighted: bool,
}

/// How far unhighlighted geometry is faded toward the background, 0..1.
///
/// Leaves the backbone legible as context rather than hiding it.
pub const DIM_FACTOR: f32 = 0.72;

impl Default for ViewOptions {
    fn default() -> Self {
        Self {
            // `Strain` (truss strain, stretch + bend) and this mode (|pos_relaxed - pos_built|
            // per nucleotide, percentile-ranked) are not interchangeable; see `Scene::displacement_caveat`.
            colour_mode: ColourMode::Displacement,
            show_rungs: true,
            show_kl: true,
            show_bkl: true,
            show_crossovers: true,
            // Off by default: the overlay draws the built geometry as a second
            // pale backbone, which duplicates what the displacement colour
            // already encodes.
            show_built: false,
            show_clashes: true,
            show_relaxed: true,
            sphere_radius: 0.13,
            selected: None,
            highlight_kl: None,
            strain_cap: None,
            dim_unhighlighted: true,
        }
    }
}

/// The two halves of a highlighted kissing loop: the 5' half, and the half it pairs with.
pub const HALF_A_HEX: u32 = 0x00FF_8C1A;
/// See [`HALF_A_HEX`].
pub const HALF_B_HEX: u32 = 0x0033_CCFF;

/// Radius multiplier applied to a selected or highlighted nucleotide.
pub const HIGHLIGHT_SCALE: f32 = 2.1;

/// Radius of a clash marker sphere, nm. Large enough to be unmistakable at the
/// zoom level where a whole design fits the viewport.
pub const CLASH_MARKER_NM: f32 = 0.30;

/// Build the instance buffers.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn build(scene: &Scene, opts: &ViewOptions) -> DrawData {
    let mut data = DrawData::default();
    let cap = opts.strain_cap.unwrap_or_else(|| scene.strain_cap());
    let cols = scene.colours(opts.colour_mode, cap);
    let select_col = colour::srgb_hex(palette::SELECT);
    let built_col = colour::srgb_hex(palette::BUILT);
    let clash_col = colour::srgb_hex(palette::RED);
    let soft_col = colour::srgb_hex(palette::AMBER);

    // Which nucleotides are emphasised. A KL highlight emphasises the whole
    // unit, because a KL is only meaningful as a pair of halves — showing one
    // half selected tells you nothing about whether it found its partner.
    let mut emphasised = vec![false; scene.n_nt];
    if let Some(k) = opts.highlight_kl {
        if let Some(u) = scene.kl_units.get(k as usize) {
            for &m in &u.members {
                if (m as usize) < scene.n_nt {
                    emphasised[m as usize] = true;
                }
            }
        }
    }
    if let Some(s) = opts.selected {
        if (s as usize) < scene.n_nt {
            emphasised[s as usize] = true;
        }
    }

    // Dimming applies only while something is highlighted and affects colour only;
    // geometry, radii and pick ids are unchanged.
    let dimming =
        opts.dim_unhighlighted && (opts.selected.is_some() || opts.highlight_kl.is_some());
    let bg = colour::srgb_hex(palette::BACKGROUND);
    let dim = |c: Rgb, keep: bool| -> Rgb {
        if !dimming || keep {
            return c;
        }
        [
            c[0] + (bg[0] - c[0]) * DIM_FACTOR,
            c[1] + (bg[1] - c[1]) * DIM_FACTOR,
            c[2] + (bg[2] - c[2]) * DIM_FACTOR,
        ]
    };

    // ── the built overlay, drawn first so it sits behind ─────────────────────
    if opts.show_built {
        for b in &scene.backbone_bonds {
            let (a, c) = (b.i as usize, b.j as usize);
            if a >= scene.pos_built.len() || c >= scene.pos_built.len() {
                continue;
            }
            data.cylinders.push(CylinderInstance {
                a: scene.pos_built[a],
                // Thinner than the relaxed backbone (0.042 vs 0.105) so the
                // overlay reads as a ghost, not a competing structure.
                radius: 0.042,
                b: scene.pos_built[c],
                _pad: 0.0,
                colour_a: built_col,
                // Not pickable: ids would collide with the relaxed structure's.
                // 0 reads back as "nothing" after the +1 offset.
                id_a: u32::MAX,
                colour_b: built_col,
                id_b: u32::MAX,
            });
        }
    }

    if !opts.show_relaxed {
        return data;
    }

    // ── bonds ────────────────────────────────────────────────────────────────
    for b in &scene.bonds {
        let show = match b.kind {
            BondKind::Backbone => true,
            BondKind::Crossover => opts.show_crossovers,
            BondKind::Rung => opts.show_rungs,
            BondKind::KlFormed | BondKind::KlUnformed => opts.show_kl,
            BondKind::Bkl => opts.show_bkl,
        };
        if !show {
            continue;
        }
        let (i, j) = (b.i as usize, b.j as usize);
        if i >= scene.n_nt || j >= scene.n_nt {
            continue;
        }
        let (ca, cb) = match b.kind.fixed_colour() {
            // Backbone inherits the endpoint colours, so the strain ramp runs
            // along the chain. The HTML viewer gets the same effect from 3Dmol's
            // two-half sticks.
            None => (cols[i], cols[j]),
            Some(c) => (c, c),
        };
        // A highlighted KL brightens its own bonds, so the unit reads as one
        // object rather than as a scatter of enlarged spheres.
        let (ca, cb) = if opts.highlight_kl.is_some() && b.kl == opts.highlight_kl {
            (select_col, select_col)
        } else {
            // A bond is kept bright when either endpoint is emphasised, so a
            // highlighted unit keeps the bonds that attach it to its context.
            let keep = emphasised[i] || emphasised[j];
            (dim(ca, keep), dim(cb, keep))
        };
        data.cylinders.push(CylinderInstance {
            a: scene.pos[i],
            radius: b.kind.radius_nm(),
            b: scene.pos[j],
            _pad: 0.0,
            colour_a: ca,
            id_a: b.i,
            colour_b: cb,
            id_b: b.j,
        });
    }

    // A highlighted KL colours its two halves apart, so which half pairs with which reads
    // at a glance even when they are drawn far apart.
    let mut half_of = vec![0u8; scene.n_nt];
    if let Some(u) = opts.highlight_kl.and_then(|k| scene.kl_units.get(k as usize)) {
        for &(a, b) in &u.pairs {
            if (a as usize) < scene.n_nt {
                half_of[a as usize] = 1;
            }
            if (b as usize) < scene.n_nt {
                half_of[b as usize] = 2;
            }
        }
    }
    let (half_a, half_b) = (colour::srgb_hex(HALF_A_HEX), colour::srgb_hex(HALF_B_HEX));

    // ── nucleotide spheres ───────────────────────────────────────────────────
    for i in 0..scene.n_nt {
        let em = emphasised[i];
        data.spheres.push(SphereInstance {
            centre: scene.pos[i],
            radius: if em { opts.sphere_radius * HIGHLIGHT_SCALE } else { opts.sphere_radius },
            colour: if Some(i as u32) == opts.selected {
                select_col
            } else {
                match half_of[i] {
                    1 => half_a,
                    2 => half_b,
                    _ => dim(cols[i], em),
                }
            },
            id: i as u32,
        });
    }

    // A clash is a pair: the marker draws two rings plus the connecting segment.
    if opts.show_clashes {
        for c in &scene.clashes {
            if c.i >= scene.n_nt || c.j >= scene.n_nt {
                continue;
            }
            // Hard clashes (< CLASH_HARD_NM) and close contacts (CLASH_HARD_NM-0.60 nm) are drawn differently.
            let hard = c.d_nm < rnatwine_core::analysis::report::CLASH_HARD_NM;
            let marker = if hard { clash_col } else { soft_col };
            let radius = if hard { CLASH_MARKER_NM } else { CLASH_MARKER_NM * 0.55 };
            let (pa, pb) = (scene.pos[c.i], scene.pos[c.j]);
            for p in [pa, pb] {
                data.spheres.push(SphereInstance {
                    centre: p,
                    radius,
                    colour: marker,
                    // Not pickable: it sits on top of the nucleotide it marks.
                    id: u32::MAX,
                });
            }
            let d = sub(pb, pa);
            if length(d) > 1e-6 {
                data.cylinders.push(CylinderInstance {
                    a: pa,
                    radius: if hard { 0.05 } else { 0.028 },
                    b: pb,
                    _pad: 0.0,
                    colour_a: marker,
                    id_a: u32::MAX,
                    colour_b: marker,
                    id_b: u32::MAX,
                });
            }
        }
    }

    data
}

/// Nearest nucleotide to a world-space ray, within `tolerance` nm. Returns
/// `(index, distance along ray)`.
///
/// CPU fallback for picking (used by headless tests): tests distance to the
/// sphere center, so it can select a nucleotide hidden behind a nearer one.
#[must_use]
pub fn pick_cpu(scene: &Scene, origin: Vec3, dir: Vec3, tolerance: f32) -> Option<(u32, f32)> {
    let dir = normalize_or(dir, [0.0, 0.0, -1.0]);
    let mut best: Option<(u32, f32)> = None;
    for (i, &p) in scene.pos.iter().enumerate() {
        let Some((perp, t)) = rnatwine_run::camera::ray_point_distance(origin, dir, p) else {
            continue;
        };
        if perp > tolerance {
            continue;
        }
        if best.is_none_or(|(_, bt)| t < bt) {
            best = Some((i as u32, t));
        }
    }
    best
}

/// Midpoint of a bond, for placing a label.
#[must_use]
pub fn bond_midpoint(scene: &Scene, i: u32, j: u32) -> Vec3 {
    let (a, b) = (scene.pos[i as usize], scene.pos[j as usize]);
    scale(add(a, b), 0.5)
}

#[cfg(test)]
#[path = "tests/build_draw.rs"]
mod tests;
