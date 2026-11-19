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
    /// Pale colors lose up to this share of their brightness ([`deepened`]): the light
    /// ground's [`crate::theme::Palette::model_deepen`]. 0 draws every color as it is.
    pub deepen: f32,
    /// The ground the view is drawn on, linear RGB: what dimmed geometry fades toward.
    pub ground: Rgb,
    /// The twine style's strand colour when nothing is mapped onto it: one of
    /// `colour::TWINES`.
    pub twine: Rgb,
    /// The coarse style's: one of `colour::PLAINS`.
    pub coarse: Rgb,
    /// Whether an assembly's copies take the plain colours in turn.
    pub alternate_copies: bool,
    /// Draw the twine view's strands as plain tubes: the same path, colors and collars, without
    /// the laid plies and fibres ([`crate::render::TwineInstance::capsule`]).
    pub plain_twine: bool,
    /// The twine's thickness, as a multiple of [`TWINE_RADIUS_NM`].
    pub twine_width: f32,
    /// In an assembly, each copy's first nucleotide and its plain colour in the style drawn,
    /// ascending, so joined copies can be told apart; empty for one colour throughout.
    pub plain_by_copy: Vec<(usize, Rgb)>,
}

/// The reference compared with, drawn over the model: a structure's rods, nm.
pub const REFERENCE_ROD_NM: f32 = 0.12;

/// A density map's surface dots, nm.
pub const REFERENCE_DOT_NM: f32 = 0.10;

/// The reference's color: a pale lilac no ramp uses.
pub const REFERENCE_HEX: u32 = 0xc4b2f2;

/// Draw the reference compared with over the model, through the scene's `frame`: a structure's
/// chains as thin rods through their C1' sites, a map's surface as small dots. Not pickable.
pub fn add_reference(
    data: &mut DrawData,
    o: &rnatwine_run::experiment::Overlay,
    frame: &rnatwine_run::camera::CanonicalFrame,
) {
    let colour = colour::srgb_hex(REFERENCE_HEX);
    let pts: Vec<Vec3> = o
        .points
        .iter()
        .map(|p| {
            let q = frame.apply([f64::from(p[0]), f64::from(p[1]), f64::from(p[2])]);
            [q[0] as f32, q[1] as f32, q[2] as f32]
        })
        .collect();
    if o.joined.is_empty() {
        data.spheres.extend(pts.iter().map(|&centre| SphereInstance {
            centre,
            radius: REFERENCE_DOT_NM,
            colour,
            id: u32::MAX,
        }));
        return;
    }
    for (k, &p) in pts.iter().enumerate() {
        data.spheres.push(SphereInstance {
            centre: p,
            radius: REFERENCE_ROD_NM,
            colour,
            id: u32::MAX,
        });
        if let (Some(true), Some(&q)) = (o.joined.get(k), pts.get(k + 1)) {
            data.cylinders.push(CylinderInstance {
                a: p,
                radius: REFERENCE_ROD_NM,
                b: q,
                _pad: 0.0,
                colour_a: colour,
                id_a: u32::MAX,
                colour_b: colour,
                id_b: u32::MAX,
            });
        }
    }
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
            deepen: 0.0,
            ground: colour::srgb_hex(palette::BACKGROUND),
            twine: colour::srgb_hex(palette::TWINE),
            coarse: colour::srgb_hex(palette::STRAND),
            alternate_copies: true,
            plain_twine: false,
            twine_width: 1.0,
            plain_by_copy: Vec::new(),
        }
    }
}

/// The two halves of a highlighted kissing loop: the 5' half, and the half it pairs with.
pub const HALF_A_HEX: u32 = 0x00FF_8C1A;
/// See [`HALF_A_HEX`].
pub const HALF_B_HEX: u32 = 0x0033_CCFF;

/// Radius multiplier applied to a selected or highlighted nucleotide.
pub const HIGHLIGHT_SCALE: f32 = 2.1;

/// Radius multiplier applied to the nucleotide a selected one pairs with.
pub const PARTNER_SCALE: f32 = 1.6;

/// The color of the nucleotide a selected one pairs with: the sky of a highlighted loop's
/// second half, so "the other side of the pair" is one color throughout.
pub const PARTNER_HEX: u32 = HALF_B_HEX;

/// How far the twine style fades the strands away from a selection, 0..1: less than
/// [`DIM_FACTOR`], since a faded twine is a wide pale band rather than a thin chain.
pub const TWINE_DIM_FACTOR: f32 = 0.6;

/// The twine is this much thicker along a selected nucleotide, and along its partner: a collar
/// that stands proud of the strand, so a band half hidden behind another strand still shows.
pub const TWINE_COLLAR: [f32; 2] = [1.2, 1.1];

/// Radius of the base pair of a selected nucleotide and its partner, nm, in both styles.
pub const FOCUS_RUNG_NM: f32 = 0.06;

/// What is drawn with a selected nucleotide: the nucleotide it pairs with (its base pair,
/// else its kissing-loop partner), and the nucleotides either side of both along their
/// strands, between which they stack. These stay at full color while the rest fades.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Focus {
    pub selected: u32,
    pub partner: Option<u32>,
    /// The backbone and crossover neighbors of the selected nucleotide and of its partner,
    /// ascending, neither of the two themselves.
    pub around: Vec<u32>,
}

impl Focus {
    /// Whether `i` is drawn at full color with this focus.
    #[must_use]
    pub fn keeps(&self, i: u32) -> bool {
        i == self.selected || Some(i) == self.partner || self.around.binary_search(&i).is_ok()
    }
}

/// The [`Focus`] of nucleotide `i` in `scene`.
#[must_use]
pub fn focus_of(scene: &Scene, i: u32) -> Focus {
    let partner = rnatwine_run::scene::pair_partner(&scene.bonds, i as usize)
        .and_then(|p| u32::try_from(p).ok());
    let mut around = Vec::new();
    for b in &scene.bonds {
        if !matches!(b.kind, BondKind::Backbone | BondKind::Crossover) {
            continue;
        }
        for c in std::iter::once(i).chain(partner) {
            if b.i == c {
                around.push(b.j);
            } else if b.j == c {
                around.push(b.i);
            }
        }
    }
    around.sort_unstable();
    around.dedup();
    around.retain(|&k| k != i && Some(k) != partner);
    Focus { selected: i, partner, around }
}

/// Luminance below which a color is left as it is by [`deepened`], linear.
const DEEPEN_FROM: f32 = 0.15;
/// Luminance from which a color is deepened by the whole share, linear.
const DEEPEN_TO: f32 = 0.85;

/// `c` for a light ground: it loses up to `deepen` of its brightness, in proportion to how
/// pale it is. Pale grays, straw and the selection's gold then hold against paper, while the
/// saturated colors at the ends of the ramps keep their strength (a flat gain would mute
/// them along with the grays).
#[must_use]
pub fn deepened(c: Rgb, deepen: f32) -> Rgb {
    if deepen <= 0.0 {
        return c;
    }
    let l = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
    let t = ((l - DEEPEN_FROM) / (DEEPEN_TO - DEEPEN_FROM)).clamp(0.0, 1.0);
    scale(c, 1.0 - deepen * t * t * (3.0 - 2.0 * t))
}

/// `c` faded `share` of the way toward `ground`.
fn faded(c: Rgb, ground: Rgb, share: f32) -> Rgb {
    [0, 1, 2].map(|k| c[k] + (ground[k] - c[k]) * share)
}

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
    let cols = coarse_colours(scene, opts, cap);
    let deep = |c: Rgb| deepened(c, opts.deepen);
    let select_col = deep(colour::srgb_hex(palette::SELECT));
    let partner_col = deep(colour::srgb_hex(PARTNER_HEX));
    let built_col = deep(colour::srgb_hex(palette::BUILT));
    let clash_col = deep(colour::srgb_hex(palette::RED));
    let soft_col = deep(colour::srgb_hex(palette::AMBER));
    let focus = opts.selected.filter(|&s| (s as usize) < scene.n_nt).map(|s| focus_of(scene, s));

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
    // The selection keeps its partner and the neighbors of both at full color; it and its
    // partner are enlarged.
    let mut kept = emphasised.clone();
    if let Some(f) = &focus {
        for k in std::iter::once(f.selected).chain(f.partner).chain(f.around.iter().copied()) {
            if (k as usize) < scene.n_nt {
                kept[k as usize] = true;
            }
        }
        emphasised[f.selected as usize] = true;
    }
    let partner = focus.as_ref().and_then(|f| f.partner).filter(|&p| (p as usize) < scene.n_nt);

    // Dimming applies only while something is highlighted and affects colour only;
    // geometry, radii and pick ids are unchanged.
    let dimming =
        opts.dim_unhighlighted && (opts.selected.is_some() || opts.highlight_kl.is_some());
    let bg = opts.ground;
    let dim = |c: Rgb, keep: bool| -> Rgb {
        let c = deep(c);
        if !dimming || keep {
            return c;
        }
        faded(c, bg, DIM_FACTOR)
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
        // The pair the selection makes with its partner is drawn as one object with it.
        let focus_pair = focus.as_ref().is_some_and(|f| {
            let s = f.selected;
            f.partner.is_some_and(|p| (b.i, b.j) == (s.min(p), s.max(p)))
        });
        // A highlighted KL brightens its own bonds, so the unit reads as one
        // object rather than as a scatter of enlarged spheres.
        let (ca, cb) = if (opts.highlight_kl.is_some() && b.kl == opts.highlight_kl) || focus_pair {
            (select_col, select_col)
        } else {
            // A bond is kept bright when either endpoint is kept, so a
            // highlighted unit keeps the bonds that attach it to its context.
            let keep = kept[i] || kept[j];
            (dim(ca, keep), dim(cb, keep))
        };
        let radius =
            if focus_pair { b.kind.radius_nm().max(FOCUS_RUNG_NM) } else { b.kind.radius_nm() };
        data.cylinders.push(CylinderInstance {
            a: at(i),
            radius,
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
    let (half_a, half_b) = (deep(colour::srgb_hex(HALF_A_HEX)), deep(colour::srgb_hex(HALF_B_HEX)));

    // ── nucleotide spheres ───────────────────────────────────────────────────
    for i in 0..scene.n_nt {
        let em = emphasised[i];
        let is_partner = partner == Some(i as u32);
        let radius = if em {
            opts.sphere_radius * HIGHLIGHT_SCALE
        } else if is_partner {
            opts.sphere_radius * PARTNER_SCALE
        } else {
            opts.sphere_radius
        };
        data.spheres.push(SphereInstance {
            centre: at(i),
            radius,
            colour: if Some(i as u32) == opts.selected {
                select_col
            } else {
                match half_of[i] {
                    1 => half_a,
                    2 => half_b,
                    _ if is_partner => partner_col,
                    _ => dim(cols[i], kept[i]),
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

    data
}

/// The twine style's tube radius, nm: about that of a strand's backbone in a duplex, so the
/// two twines of a helix lie against each other as the strands do.
pub const TWINE_RADIUS_NM: f32 = 0.366;
/// Tube segments per nucleotide step.
pub(crate) const TWINE_SEGMENTS: usize = 4;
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

/// Each nucleotide's plain colour: `plain`, or by copy in an assembly.
fn plain_colours(scene: &Scene, opts: &ViewOptions, plain: Rgb) -> Vec<Rgb> {
    (0..scene.n_nt)
        .map(|i| {
            let copy = opts.plain_by_copy.iter().rev().find(|(start, _)| *start <= i);
            copy.map_or(plain, |c| c.1)
        })
        .collect()
}

/// Each nucleotide's colour in the twine style: the colour mode's, and with nothing mapped
/// onto the strand the colour of twine, by copy in an assembly.
pub(crate) fn twine_colours(scene: &Scene, opts: &ViewOptions) -> Vec<Rgb> {
    match opts.colour_mode {
        ColourMode::Uniform => plain_colours(scene, opts, opts.twine),
        mode => scene.colours(mode, opts.strain_cap.unwrap_or_else(|| scene.strain_cap())),
    }
}

/// Each nucleotide's colour in the coarse style (and a full-atom view's residues): the colour
/// mode's under the strain cap `cap`, and with nothing mapped onto the strand the coarse
/// plain colour, by copy in an assembly.
pub(crate) fn coarse_colours(scene: &Scene, opts: &ViewOptions, cap: f32) -> Vec<Rgb> {
    match opts.colour_mode {
        ColourMode::Uniform => plain_colours(scene, opts, opts.coarse),
        mode => scene.colours(mode, cap),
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
/// thin rods. Crossovers are part of the strand, so the twine runs through them. Positions
/// take `offsets` as [`build_displaced`]'s do.
///
/// A selected nucleotide is a band of the selection's gold on the twine itself, one
/// nucleotide long, and its partner a band of [`PARTNER_HEX`] with the pair between them
/// drawn as a gold rod; the strands fade away from them ([`TWINE_DIM_FACTOR`]) except along the
/// neighbors of both ([`Focus`]).
#[must_use]
pub fn build_twine(scene: &Scene, opts: &ViewOptions, offsets: Option<&[Vec3]>) -> DrawData {
    let offsets = offsets.filter(|o| o.len() == scene.n_nt);
    let at = |i: usize| offsets.map_or(scene.pos[i], |o| add(scene.pos[i], o[i]));
    let mut data = DrawData::default();
    if !opts.show_relaxed {
        return data;
    }
    let focus = opts.selected.filter(|&s| (s as usize) < scene.n_nt).map(|s| focus_of(scene, s));
    let deep = |c: Rgb| deepened(c, opts.deepen);
    let select_col = deep(colour::srgb_hex(palette::SELECT));
    let partner_col = deep(colour::srgb_hex(PARTNER_HEX));
    // A highlighted loop's members stay at full color too.
    let kl_members: &[u32] = opts
        .highlight_kl
        .and_then(|k| scene.kl_units.get(k as usize))
        .map_or(&[], |u| u.members.as_slice());
    let dimming = opts.dim_unhighlighted && (focus.is_some() || !kl_members.is_empty());
    let keeps = |i: usize| {
        focus.as_ref().is_some_and(|f| f.keeps(i as u32)) || kl_members.contains(&(i as u32))
    };
    let tone = |c: Rgb, i: usize| {
        let c = deep(c);
        if dimming && !keeps(i) {
            faded(c, opts.ground, TWINE_DIM_FACTOR)
        } else {
            c
        }
    };
    let cols: Vec<Rgb> =
        twine_colours(scene, opts).into_iter().enumerate().map(|(i, c)| tone(c, i)).collect();
    // The band a segment belongs to, its color and its collar: the selection's or its
    // partner's, by the nucleotide nearest the segment's middle.
    let band = |chain: &[usize], k: usize| -> Option<(Rgb, f32)> {
        let f = focus.as_ref()?;
        let mid = (k as f32 - 0.5) / TWINE_SEGMENTS as f32;
        let nt = *chain.get(mid.round().max(0.0) as usize)? as u32;
        if nt == f.selected {
            Some((select_col, TWINE_COLLAR[0]))
        } else if Some(nt) == f.partner {
            Some((partner_col, TWINE_COLLAR[1]))
        } else {
            None
        }
    };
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
                let (colour_a, colour_b, collar) = band(&chain, k)
                    .map_or_else(|| (colour_at(k - 1), colour_at(k), 1.0), |(c, g)| (c, c, g));
                data.twines.push(TwineInstance {
                    a: p[k - 1],
                    radius: TWINE_RADIUS_NM * opts.twine_width * collar,
                    b: p[k],
                    s_a: prev.1,
                    colour_a,
                    s_b: s,
                    colour_b,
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
    if opts.plain_twine {
        // Plain tubes: each segment as its capsule, through the sphere and tube pipelines.
        for t in std::mem::take(&mut data.twines) {
            let (tube, ends) = t.capsule();
            data.cylinders.push(tube);
            data.spheres.extend(ends);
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
        let focus_pair = focus.as_ref().is_some_and(|f| {
            f.partner.is_some_and(|p| (b.i, b.j) == (f.selected.min(p), f.selected.max(p)))
        });
        let (c, radius) = if focus_pair {
            (select_col, FOCUS_RUNG_NM.max(TWINE_RUNG_NM * 1.5))
        } else {
            let c =
                b.kind.fixed_colour().map_or(cols[i], |c| tone(c, if keeps(j) { j } else { i }));
            (c, TWINE_RUNG_NM)
        };
        data.cylinders.push(CylinderInstance {
            a: at(i),
            radius,
            b: at(j),
            _pad: 0.0,
            colour_a: c,
            id_a: b.i,
            colour_b: c,
            id_b: b.j,
        });
    }
    // A selected nucleotide on no strand of two or more has no twine to band: it is marked as
    // a bead instead.
    if let Some(f) = &focus {
        let on_twine = strands(scene).iter().any(|c| c.contains(&(f.selected as usize)));
        if !on_twine {
            data.spheres.push(SphereInstance {
                centre: at(f.selected as usize),
                radius: TWINE_RADIUS_NM * opts.twine_width * TWINE_COLLAR[0],
                colour: select_col,
                id: f.selected,
            });
        }
    }
    data
}

/// What the full-atom view marks for `opts` ([`crate::atomistic::draw_atoms_focused`]): the
/// selection and its partner in the colors the coarse view gives them, the rest of its
/// [`Focus`] kept, everything else faded as the coarse view fades it. The atoms' own colors
/// are not deepened on the light ground: the element colors hold on paper as they are.
#[must_use]
pub fn atom_focus(scene: &Scene, opts: &ViewOptions) -> crate::atomistic::AtomFocus {
    let deep = |c: Rgb| deepened(c, opts.deepen);
    let focus = opts.selected.filter(|&s| (s as usize) < scene.n_nt).map(|s| focus_of(scene, s));
    let mut kept: Vec<u32> = focus.iter().flat_map(|f| f.around.iter().copied()).collect();
    if let Some(u) = opts.highlight_kl.and_then(|k| scene.kl_units.get(k as usize)) {
        kept.extend(&u.members);
    }
    kept.sort_unstable();
    kept.dedup();
    let dimming = opts.dim_unhighlighted && (focus.is_some() || opts.highlight_kl.is_some());
    crate::atomistic::AtomFocus {
        selected: focus.as_ref().map(|f| (f.selected, deep(colour::srgb_hex(palette::SELECT)))),
        partner: focus
            .as_ref()
            .and_then(|f| f.partner)
            .map(|p| (p, deep(colour::srgb_hex(PARTNER_HEX)))),
        kept,
        ground: opts.ground,
        fade: if dimming { DIM_FACTOR } else { 0.0 },
        // Element colors already hold on paper; only the marks above are deepened.
        deepen: 0.0,
    }
}

/// What a ray met first in a drawing: the nucleotide it belongs to, how far along the ray,
/// and the sphere it was (`None` for a rod).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DrawnHit {
    pub id: u32,
    pub t: f32,
    pub sphere: Option<usize>,
}

/// The first sphere or rod of `data` the ray from `origin` along `dir` enters, of those with a
/// pick id: what is in front at the pointer, as drawn. Spheres are taken at least `min_sphere`
/// and rods at least `min_rod` in radius (nm), so a thin stick or a small atom can be hit
/// without pixel aim. A rod is its nearer end's nucleotide.
#[must_use]
pub fn pick_drawn(
    data: &DrawData,
    origin: Vec3,
    dir: Vec3,
    min_sphere: f32,
    min_rod: f32,
) -> Option<DrawnHit> {
    let dir = normalize_or(dir, [0.0, 0.0, -1.0]);
    let mut best: Option<DrawnHit> = None;
    let mut offer = |h: DrawnHit| {
        if best.is_none_or(|b| h.t < b.t) {
            best = Some(h);
        }
    };
    for (k, s) in data.spheres.iter().enumerate() {
        if s.id == u32::MAX {
            continue;
        }
        if let Some(t) = ray_sphere(origin, dir, s.centre, s.radius.max(min_sphere)) {
            offer(DrawnHit { id: s.id, t, sphere: Some(k) });
        }
    }
    for c in &data.cylinders {
        if c.id_a == u32::MAX && c.id_b == u32::MAX {
            continue;
        }
        if let Some((t, along)) = ray_capsule(origin, dir, c.a, c.b, c.radius.max(min_rod)) {
            let id = if (along < 0.5 && c.id_a != u32::MAX) || c.id_b == u32::MAX {
                c.id_a
            } else {
                c.id_b
            };
            offer(DrawnHit { id, t, sphere: None });
        }
    }
    best
}

/// Where a ray (unit `dir`) enters a sphere; `None` on a miss or behind the origin.
fn ray_sphere(o: Vec3, dir: Vec3, c: Vec3, r: f32) -> Option<f32> {
    let oc = sub(o, c);
    let b = dot(oc, dir);
    let disc = b * b - (dot(oc, oc) - r * r);
    if disc < 0.0 {
        return None;
    }
    let sq = disc.sqrt();
    let t = if -b - sq > 0.0 { -b - sq } else { -b + sq };
    (t > 0.0).then_some(t)
}

/// Where a ray (unit `dir`) enters the capsule from `a` to `b` of radius `r`, and how far
/// along it from `a` (0..1) the entry lies; `None` on a miss.
fn ray_capsule(o: Vec3, dir: Vec3, a: Vec3, b: Vec3, r: f32) -> Option<(f32, f32)> {
    let ba = sub(b, a);
    let oa = sub(o, a);
    let baba = dot(ba, ba);
    if baba < 1e-12 {
        return ray_sphere(o, dir, a, r).map(|t| (t, 0.0));
    }
    let bard = dot(ba, dir);
    let baoa = dot(ba, oa);
    let rdoa = dot(dir, oa);
    let oaoa = dot(oa, oa);
    let qa = baba - bard * bard;
    let qb = baba * rdoa - baoa * bard;
    let qc = baba * oaoa - baoa * baoa - r * r * baba;
    if qa > 1e-12 {
        let h = qb * qb - qa * qc;
        if h >= 0.0 {
            let t = (-qb - h.sqrt()) / qa;
            let y = baoa + t * bard;
            if t > 0.0 && y > 0.0 && y < baba {
                return Some((t, y / baba));
            }
        }
    }
    // The round ends.
    let ends = [(a, 0.0), (b, 1.0)];
    ends.iter()
        .filter_map(|&(c, u)| ray_sphere(o, dir, c, r).map(|t| (t, u)))
        .min_by(|x, y| x.0.total_cmp(&y.0))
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
