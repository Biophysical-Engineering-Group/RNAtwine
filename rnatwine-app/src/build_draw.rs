//! Turning a [`Scene`] into GPU instances: the representation layer.
//!
//! [`build`] is a pure function of `(scene, options)`. The built geometry is drawn
//! as a thin pale-gray backbone behind the relaxed structure in the same frame,
//! toggled by [`ViewOptions::show_built`].
//!
//! Long-form notes: docs/app.md

use crate::render::{CylinderInstance, DrawData, SphereInstance, TwineInstance};
use rnatwine_run::colour::{self, palette, Rgb};
use rnatwine_run::math::{add, cross, dot, length, normalize_or, scale, sub, Vec3};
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
    /// The model is drawn at this share of its linear brightness (the light theme's is
    /// below 1: [`crate::theme::Palette::model_gain`]).
    pub gain: f32,
    /// The ground the view is drawn on, linear RGB: what dimmed geometry fades toward.
    pub ground: Rgb,
    /// The twine style's strand colour when nothing is mapped onto it: one of
    /// `colour::TWINES`.
    pub twine: Rgb,
    /// In an assembly, each copy's first nucleotide and its twine, ascending, so joined
    /// copies can be told apart; empty for `twine` throughout.
    pub twine_by_copy: Vec<(usize, Rgb)>,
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
            gain: 1.0,
            ground: colour::srgb_hex(palette::BACKGROUND),
            twine: colour::srgb_hex(palette::TWINE),
            twine_by_copy: Vec::new(),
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
pub fn build(scene: &Scene, opts: &ViewOptions) -> DrawData {
    build_displaced(scene, opts, None)
}

/// [`build`] with the relaxed structure drawn `offsets` (nm, scene frame, one per nucleotide)
/// off its coordinates: the idle motion. The built overlay stays where it is, and offsets of
/// another count are ignored.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn build_displaced(scene: &Scene, opts: &ViewOptions, offsets: Option<&[Vec3]>) -> DrawData {
    let offsets = offsets.filter(|o| o.len() == scene.n_nt);
    let at = |i: usize| offsets.map_or(scene.pos[i], |o| add(scene.pos[i], o[i]));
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
    let bg = opts.ground;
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
            a: at(i),
            radius: b.kind.radius_nm(),
            b: at(j),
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
            centre: at(i),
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
            let (pa, pb) = (at(c.i), at(c.j));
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

    dimmed(data, opts.gain)
}

/// `data` at `gain` of its linear brightness.
fn dimmed(mut data: DrawData, gain: f32) -> DrawData {
    if gain != 1.0 {
        let g = |c: &mut Rgb| *c = scale(*c, gain);
        data.spheres.iter_mut().for_each(|s| g(&mut s.colour));
        data.cylinders.iter_mut().for_each(|c| {
            g(&mut c.colour_a);
            g(&mut c.colour_b);
        });
        data.twines.iter_mut().for_each(|r| {
            g(&mut r.colour_a);
            g(&mut r.colour_b);
        });
    }
    data
}

/// The twine style's tube radius, nm: about that of a strand's backbone in a duplex, so the
/// two twines of a helix lie against each other as the strands do.
pub const TWINE_RADIUS_NM: f32 = 0.366;
/// Tube segments per nucleotide step.
const TWINE_SEGMENTS: usize = 4;
/// Radius of a base pair drawn between two twines, nm.
const TWINE_RUNG_NM: f32 = 0.075;

/// Catmull-Rom through `p`, `k` points per span, ending on its last point.
pub(crate) fn smooth(p: &[Vec3], k: usize) -> Vec<Vec3> {
    let at = |i: isize| p[i.clamp(0, p.len() as isize - 1) as usize];
    let mut out = Vec::with_capacity((p.len() - 1) * k + 1);
    for i in 0..p.len() as isize - 1 {
        let (p0, p1, p2, p3) = (at(i - 1), at(i), at(i + 1), at(i + 2));
        for j in 0..k {
            let t = j as f32 / k as f32;
            let (t2, t3) = (t * t, t * t * t);
            out.push([0, 1, 2].map(|c| {
                0.5 * (2.0 * p1[c]
                    + (p2[c] - p0[c]) * t
                    + (2.0 * p0[c] - 5.0 * p1[c] + 4.0 * p2[c] - p3[c]) * t2
                    + (3.0 * p1[c] - p0[c] - 3.0 * p2[c] + p3[c]) * t3)
            }));
        }
    }
    out.push(p[p.len() - 1]);
    out
}

/// The strands of a scene: runs of two or more nucleotides joined by backbone or crossover
/// steps, as their nucleotide indices in order.
pub(crate) fn strands(scene: &Scene) -> Vec<Vec<usize>> {
    let mut joined = vec![false; scene.n_nt];
    for b in &scene.bonds {
        if matches!(b.kind, BondKind::Backbone | BondKind::Crossover) && b.j == b.i + 1 {
            joined[b.i as usize] = true;
        }
    }
    let (mut out, mut start) = (Vec::new(), 0);
    for i in 0..scene.n_nt {
        if !joined[i] {
            if i > start {
                out.push((start..=i).collect());
            }
            start = i + 1;
        }
    }
    out
}

/// Each nucleotide's colour in the twine style: the colour mode's, and with nothing mapped
/// onto the strand the colour of twine, by copy in an assembly.
pub(crate) fn twine_colours(scene: &Scene, opts: &ViewOptions) -> Vec<Rgb> {
    match opts.colour_mode {
        ColourMode::Uniform => (0..scene.n_nt)
            .map(|i| {
                let copy = opts.twine_by_copy.iter().rev().find(|(start, _)| *start <= i);
                copy.map_or(opts.twine, |c| c.1)
            })
            .collect(),
        mode => scene.colours(mode, opts.strain_cap.unwrap_or_else(|| scene.strain_cap())),
    }
}

/// `n`, which is across the unit vector `from`, turned by the least rotation that takes `from`
/// onto the unit vector `to`, and left exactly across `to`.
fn turned_with(n: Vec3, from: Vec3, to: Vec3) -> Vec3 {
    let (v, c) = (cross(from, to), dot(from, to));
    let turned = if c > -0.999 {
        let vn = cross(v, n);
        add(add(n, vn), scale(cross(v, vn), 1.0 / (1.0 + c)))
    } else {
        // Reversed: no least rotation exists; keep what of `n` is across `to`.
        n
    };
    normalize_or(sub(turned, scale(to, dot(turned, to))), n)
}

/// The scene in the twine style: each strand one smooth tube that the GPU shades as laid twine
/// (`twine_impostor.wgsl`), coloured along its length by the colour mode, with base pairs as
/// thin rods and the selected nucleotide marked. Crossovers are part of the strand, so the
/// twine runs through them. Positions take `offsets` as [`build_displaced`]'s do.
#[must_use]
pub fn build_twine(scene: &Scene, opts: &ViewOptions, offsets: Option<&[Vec3]>) -> DrawData {
    let offsets = offsets.filter(|o| o.len() == scene.n_nt);
    let at = |i: usize| offsets.map_or(scene.pos[i], |o| add(scene.pos[i], o[i]));
    let mut data = DrawData::default();
    if !opts.show_relaxed {
        return data;
    }
    let cols = twine_colours(scene, opts);
    let mix = |a: Rgb, b: Rgb, t: f32| add(scale(a, 1.0 - t), scale(b, t));

    for chain in strands(scene) {
        let rest: Vec<Vec3> = chain.iter().map(|&k| scene.pos[k]).collect();
        let path: Vec<Vec3> = chain.iter().map(|&k| at(k)).collect();
        // `q` is the strand at rest and `p` as drawn: the same samples of the same strand.
        let (q, p) = (smooth(&rest, TWINE_SEGMENTS), smooth(&path, TWINE_SEGMENTS));
        let colour_at = |k: usize| {
            let x = k as f32 / TWINE_SEGMENTS as f32;
            let lo = (x.floor() as usize).min(chain.len() - 2);
            mix(cols[chain[lo]], cols[chain[lo + 1]], x - lo as f32)
        };
        let tangent = |c: &[Vec3], k: usize| {
            normalize_or(sub(c[(k + 1).min(c.len() - 1)], c[k.saturating_sub(1)]), [0.0, 0.0, 1.0])
        };
        // The pattern belongs to the strand, not to where the strand is: its place along the
        // strand is arc length at rest, and its angle round the strand comes from a frame
        // carried along the rest path without twist. Each sample's frame is then turned, by
        // the least rotation, onto the tangent as drawn. A strand that moves therefore takes
        // its pattern with it, where arc length and a frame carried along the drawn path
        // would both drift with every change upstream.
        let t0 = tangent(&q, 0);
        let mut n: Vec3 =
            if dot(t0, [0.0, 0.0, 1.0]).abs() < 0.9 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] };
        let (mut s, mut prev) = (0.0, ([0.0; 3], 0.0));
        for k in 0..p.len() {
            let (tq, tp) = (tangent(&q, k), tangent(&p, k));
            n = normalize_or(sub(n, scale(tq, dot(n, tq))), cross(tq, [1.0, 0.0, 0.0]));
            let drawn = turned_with(n, tq, tp);
            if k > 0 {
                s += length(sub(q[k], q[k - 1]));
                data.twines.push(TwineInstance {
                    a: p[k - 1],
                    radius: TWINE_RADIUS_NM,
                    b: p[k],
                    s_a: prev.1,
                    colour_a: colour_at(k - 1),
                    s_b: s,
                    colour_b: colour_at(k),
                    _pad0: 0.0,
                    n_a: prev.0,
                    _pad1: 0.0,
                    n_b: drawn,
                    _pad2: 0.0,
                });
            }
            prev = (drawn, s);
        }
    }

    for b in &scene.bonds {
        let show = match b.kind {
            BondKind::Rung => opts.show_rungs,
            BondKind::KlFormed | BondKind::KlUnformed => opts.show_kl,
            BondKind::Bkl => opts.show_bkl,
            BondKind::Backbone | BondKind::Crossover => false,
        };
        let (i, j) = (b.i as usize, b.j as usize);
        if !show || i >= scene.n_nt || j >= scene.n_nt {
            continue;
        }
        let c = b.kind.fixed_colour().unwrap_or(cols[i]);
        data.cylinders.push(CylinderInstance {
            a: at(i),
            radius: TWINE_RUNG_NM,
            b: at(j),
            _pad: 0.0,
            colour_a: c,
            id_a: b.i,
            colour_b: c,
            id_b: b.j,
        });
    }
    if let Some(i) = opts.selected.filter(|&i| (i as usize) < scene.n_nt) {
        data.spheres.push(SphereInstance {
            centre: at(i as usize),
            radius: TWINE_RADIUS_NM * 1.35,
            colour: colour::srgb_hex(palette::SELECT),
            id: i,
        });
    }
    dimmed(data, opts.gain)
}

/// Nearest nucleotide to a world-space ray, within `tolerance` nm. Returns
/// `(index, distance along ray)`.
///
/// CPU fallback for picking (used by headless tests): tests distance to the
/// sphere center, so it can select a nucleotide hidden behind a nearer one.
#[must_use]
pub fn pick_cpu(scene: &Scene, origin: Vec3, dir: Vec3, tolerance: f32) -> Option<(u32, f32)> {
    pick_cpu_displaced(scene, None, origin, dir, tolerance)
}

/// [`pick_cpu`] against the structure as [`build_displaced`] draws it.
#[must_use]
pub fn pick_cpu_displaced(
    scene: &Scene,
    offsets: Option<&[Vec3]>,
    origin: Vec3,
    dir: Vec3,
    tolerance: f32,
) -> Option<(u32, f32)> {
    let offsets = offsets.filter(|o| o.len() == scene.n_nt);
    let dir = normalize_or(dir, [0.0, 0.0, -1.0]);
    let mut best: Option<(u32, f32)> = None;
    for (i, &p) in scene.pos.iter().enumerate() {
        let p = offsets.map_or(p, |o| add(p, o[i]));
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

#[cfg(test)]
#[path = "tests/build_draw.rs"]
mod tests;
