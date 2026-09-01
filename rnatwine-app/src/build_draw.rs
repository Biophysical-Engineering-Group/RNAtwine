//! Turning a [`Scene`] into GPU instances: the representation layer.
//!
//! [`build`] is a pure function of `(scene, options)`. The built geometry is drawn
//! as a thin pale-grey backbone behind the relaxed structure in the same frame,
//! toggled by [`ViewOptions::show_built`].

use crate::render::{CylinderInstance, DrawData, SphereInstance};
use rnatwine_run::colour::{self, palette, Rgb};
use rnatwine_run::math::{add, length, normalize_or, scale, sub, Vec3};
use rnatwine_run::scene::{BondKind, ColourMode, Scene};

/// Everything the user can toggle about the picture.
#[derive(Debug, Clone)]
pub struct ViewOptions {
    /// Which scalar drives the nucleotide colour ramp.
    pub colour_mode: ColourMode,
    /// Draw base-pair rungs.
    pub show_rungs: bool,
    /// Draw KL bonds (thick, colour-coded by outcome).
    pub show_kl: bool,
    /// Draw undeclared bKL bonds in their own colour; distinguishes them from
    /// ordinary rungs, which they would otherwise be indistinguishable from.
    pub show_bkl: bool,
    /// Draw crossovers in their own colour.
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

    // ── nucleotide spheres ───────────────────────────────────────────────────
    for i in 0..scene.n_nt {
        let em = emphasised[i];
        data.spheres.push(SphereInstance {
            centre: scene.pos[i],
            radius: if em {
                opts.sphere_radius * HIGHLIGHT_SCALE
            } else {
                opts.sphere_radius
            },
            colour: if Some(i as u32) == opts.selected {
                select_col
            } else {
                dim(cols[i], em)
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
            // Hard clashes (< 0.45 nm) and close contacts (0.45-0.60 nm) are drawn differently.
            let hard = c.d_nm < rnatwine_core::analysis::report::CLASH_HARD_NM;
            let marker = if hard { clash_col } else { soft_col };
            let radius = if hard {
                CLASH_MARKER_NM
            } else {
                CLASH_MARKER_NM * 0.55
            };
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
/// sphere centre, so it can select a nucleotide hidden behind a nearer one.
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
mod tests {
    use super::*;
    use rnatwine_run::camera::Bounds;
    use rnatwine_run::scene::{Bond, FailureMode, KlUnit, ReportSummary};

    fn tiny_scene() -> Scene {
        // Two short helices joined by a crossover, with one KL and one clash.
        let n = 8;
        let pos: Vec<Vec3> = (0..n)
            .map(|i| {
                let i = i as f32;
                if i < 4.0 {
                    [i * 0.34, 0.0, 0.0]
                } else {
                    [(i - 4.0) * 0.34, 1.0, 0.0]
                }
            })
            .collect();
        let bonds = vec![
            Bond {
                i: 0,
                j: 1,
                kind: BondKind::Backbone,
                kl: None,
            },
            Bond {
                i: 1,
                j: 2,
                kind: BondKind::Backbone,
                kl: None,
            },
            Bond {
                i: 3,
                j: 4,
                kind: BondKind::Crossover,
                kl: None,
            },
            Bond {
                i: 0,
                j: 7,
                kind: BondKind::Rung,
                kl: None,
            },
            Bond {
                i: 2,
                j: 5,
                kind: BondKind::KlUnformed,
                kl: Some(0),
            },
        ];
        Scene {
            name: "tiny".into(),
            // Identity: the fixture's coordinates ARE scene coordinates, so a
            // transform here would move the very positions the assertions index.
            frame: rnatwine_run::camera::CanonicalFrame {
                pos: rnatwine_core::geom::Positions::from_rows(&[]),
                flips: [1.0; 3],
                reference_nt: [None; 3],
                centre: [0.0; 3],
                axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            },
            n_nt: n,
            pos: pos.clone(),
            pos_built: pos.clone(),
            backbone_bonds: vec![Bond {
                i: 0,
                j: 1,
                kind: BondKind::Backbone,
                kl: None,
            }],
            bonds,
            kl_units: vec![KlUnit {
                key: "0_1".into(),
                members: vec![2, 5],
                pairs: vec![(2, 5)],
                gap_ang: 10.031,
                twist_error_deg: 17.2,
                formed: false,
                was_closed: true,
                declared_open: false,
            }],
            bkl_units: vec![],
            kl_of: vec![None, None, Some(0), None, None, Some(0), None, None],
            stack_of: vec![0, 0, 0, 0, 1, 1, 1, 1],
            strain: vec![0.0, 1.0, 5.0, 2.0, 0.5, 3.0, 0.1, 0.2],
            strain_sum: 12.1,
            energy_total: 48.0,
            bend_change_deg: vec![0.0; n],
            bend_unmeasured: vec![false; n],
            displacement_nm: vec![0.1; n],
            displacement_rank: vec![0.5; n],
            displacement_spread: 0.0,
            clashes: vec![rnatwine_core::analysis::report::Clash {
                i: 1,
                j: 6,
                d_nm: 0.31,
            }],
            report_summary: ReportSummary {
                energy: 48.0,
                termination: "converged".into(),
                n_iter: 100,
                kl_formed: (0, 1),
                n_clashes: 1,
                n_contacts_soft: 0,
                rmsd_nm: 0.01,
                stacks: (0, 2),
                closest_nonbonded_nm: 0.31,
            },
            bounds: Bounds::of(&pos),
            frame_flips: [1.0, 1.0, 1.0],
            frame_reference_nt: [Some(0); 3],
        }
    }

    #[test]
    fn every_nucleotide_gets_exactly_one_sphere() {
        let s = tiny_scene();
        let d = build(
            &s,
            &ViewOptions {
                show_clashes: false,
                ..Default::default()
            },
        );
        assert_eq!(d.spheres.len(), s.n_nt);
        let mut ids: Vec<u32> = d.spheres.iter().map(|x| x.id).collect();
        ids.sort_unstable();
        assert_eq!(ids, (0..s.n_nt as u32).collect::<Vec<_>>());
    }

    #[test]
    fn bond_class_toggles_remove_exactly_their_own_class() {
        let s = tiny_scene();
        let base = ViewOptions {
            show_clashes: false,
            ..Default::default()
        };
        let all = build(&s, &base).cylinders.len();
        let no_rungs = build(
            &s,
            &ViewOptions {
                show_rungs: false,
                ..base.clone()
            },
        )
        .cylinders
        .len();
        let no_kl = build(
            &s,
            &ViewOptions {
                show_kl: false,
                ..base.clone()
            },
        )
        .cylinders
        .len();
        let no_cx = build(
            &s,
            &ViewOptions {
                show_crossovers: false,
                ..base.clone()
            },
        )
        .cylinders
        .len();
        assert_eq!(all - no_rungs, 1);
        assert_eq!(all - no_kl, 1);
        assert_eq!(all - no_cx, 1);
    }

    #[test]
    fn overlay_geometry_is_not_pickable() {
        // A ghost that picks would report the relaxed structure's strain for a
        // click on the built one.
        let s = tiny_scene();
        let d = build(
            &s,
            &ViewOptions {
                show_built: true,
                ..Default::default()
            },
        );
        let ghosts: Vec<_> = d
            .cylinders
            .iter()
            .filter(|c| c.colour_a == colour::srgb_hex(palette::BUILT))
            .collect();
        assert!(!ghosts.is_empty(), "overlay produced nothing");
        assert!(ghosts
            .iter()
            .all(|c| c.id_a == u32::MAX && c.id_b == u32::MAX));
    }

    #[test]
    fn clash_markers_name_both_nucleotides_of_the_pair() {
        // `report.clash_pairs` carries indices AND distances; a single midpoint
        // marker would throw away which two nucleotides are involved.
        let s = tiny_scene();
        let d = build(&s, &ViewOptions::default());
        let markers: Vec<_> = d
            .spheres
            .iter()
            .filter(|x| (x.radius - CLASH_MARKER_NM).abs() < 1e-6)
            .collect();
        assert_eq!(markers.len(), 2, "one marker per nucleotide of the pair");
        let at = |p: Vec3| markers.iter().any(|m| m.centre == p);
        assert!(at(s.pos[1]) && at(s.pos[6]));
        assert!(
            markers.iter().all(|m| m.id == u32::MAX),
            "markers must not steal the pick"
        );
    }

    #[test]
    fn an_undeclared_bkl_is_drawn_distinctly_from_an_ordinary_rung() {
        // Undeclared bKLs reach `case.pairs` as ordinary base pairs and are
        // restrained as such; they must be drawn distinctly from an ordinary
        // rung to remain identifiable.
        let mut s = tiny_scene();
        s.bonds.push(Bond {
            i: 1,
            j: 6,
            kind: BondKind::Bkl,
            kl: None,
        });
        s.bkl_units.push(rnatwine_run::scene::BklUnit {
            pairs: vec![(1, 6)],
            mean_pair_ang: Some(10.79),
            rise_asymmetry_ang: Some(0.51),
        });
        let d = build(
            &s,
            &ViewOptions {
                show_clashes: false,
                ..Default::default()
            },
        );
        let bkl = d
            .cylinders
            .iter()
            .find(|c| c.id_a == 1 && c.id_b == 6)
            .unwrap();
        let rung = d
            .cylinders
            .iter()
            .find(|c| c.id_a == 0 && c.id_b == 7)
            .unwrap();
        assert_ne!(bkl.colour_a, rung.colour_a, "bKL reads as an ordinary rung");
        assert!(
            bkl.radius > rung.radius * 2.0,
            "bKL is not thicker than a rung"
        );
        assert_eq!(bkl.colour_a, colour::srgb_hex(palette::BKL));

        // Must be independently toggleable without affecting the rungs.
        let off = build(
            &s,
            &ViewOptions {
                show_bkl: false,
                show_clashes: false,
                ..Default::default()
            },
        );
        assert!(off.cylinders.iter().all(|c| !(c.id_a == 1 && c.id_b == 6)));
        assert!(off.cylinders.iter().any(|c| c.id_a == 0 && c.id_b == 7));

        // check() never scores a bKL, so its description must not claim a formed/unformed result.
        let text = s.bkl_units[0].describe(0);
        assert!(
            text.contains("10.790 A") && text.contains("0.510 A"),
            "{text}"
        );
        assert!(text.contains("not scored by check()"), "{text}");
    }

    #[test]
    fn a_soft_contact_is_not_drawn_as_a_hard_clash() {
        // `clash_pairs` holds every contact within 0.60 nm; only those under 0.45 are hard clashes.
        // Hard and soft contacts must be drawn distinguishably.
        let mut s = tiny_scene();
        s.clashes = vec![
            rnatwine_core::analysis::report::Clash {
                i: 1,
                j: 6,
                d_nm: 0.31,
            },
            rnatwine_core::analysis::report::Clash {
                i: 0,
                j: 5,
                d_nm: 0.4594,
            },
        ];
        let d = build(&s, &ViewOptions::default());
        let hard = d
            .spheres
            .iter()
            .filter(|x| (x.radius - CLASH_MARKER_NM).abs() < 1e-6)
            .count();
        let soft = d
            .spheres
            .iter()
            .filter(|x| (x.radius - CLASH_MARKER_NM * 0.55).abs() < 1e-6)
            .count();
        assert_eq!((hard, soft), (2, 2), "hard and soft markers must differ");
        let red = colour::srgb_hex(palette::RED);
        let amber = colour::srgb_hex(palette::AMBER);
        assert!(d
            .spheres
            .iter()
            .any(|x| x.colour == red && x.id == u32::MAX));
        assert!(d
            .spheres
            .iter()
            .any(|x| x.colour == amber && x.id == u32::MAX));
    }

    #[test]
    fn highlighting_a_kl_emphasises_both_halves_not_one() {
        // A KL is only meaningful as a pair of halves — showing one half tells
        // the reader nothing about whether it found its partner.
        let s = tiny_scene();
        let d = build(
            &s,
            &ViewOptions {
                highlight_kl: Some(0),
                ..Default::default()
            },
        );
        let big: Vec<u32> = d
            .spheres
            .iter()
            .filter(|x| x.id != u32::MAX && x.radius > ViewOptions::default().sphere_radius * 1.5)
            .map(|x| x.id)
            .collect();
        assert_eq!(big, vec![2, 5], "both halves of the KL must be emphasised");
    }

    #[test]
    fn backbone_bonds_take_the_ramp_and_classed_bonds_do_not() {
        let s = tiny_scene();
        // `colour_mode` is stated explicitly because this test checks the per-nucleotide ramp
        // via `tiny_scene`'s `strain` array, which requires `Strain` mode regardless of default.
        let d = build(
            &s,
            &ViewOptions {
                colour_mode: ColourMode::Strain,
                show_clashes: false,
                ..Default::default()
            },
        );
        // The backbone bond 1-2 spans strain 1.0 to 5.0, so its endpoint colours must differ;
        // a KL bond is a single flat colour.
        let bb = d
            .cylinders
            .iter()
            .find(|c| c.id_a == 1 && c.id_b == 2)
            .unwrap();
        assert_ne!(bb.colour_a, bb.colour_b, "backbone lost its gradient");
        let kl = d
            .cylinders
            .iter()
            .find(|c| c.id_a == 2 && c.id_b == 5)
            .unwrap();
        assert_eq!(kl.colour_a, kl.colour_b);
        assert_eq!(
            kl.colour_a,
            colour::srgb_hex(palette::RED),
            "unformed KL must read red"
        );
    }

    #[test]
    fn cpu_picking_returns_the_nearest_nucleotide_along_the_ray() {
        let s = tiny_scene();
        // Fire straight down -Z at nucleotide 2, which sits at x = 0.68.
        let origin = [0.68, 0.0, 10.0];
        let (idx, t) = pick_cpu(&s, origin, [0.0, 0.0, -1.0], 0.2).expect("no hit");
        assert_eq!(idx, 2);
        assert!((t - 10.0).abs() < 1e-4);
    }

    #[test]
    fn cpu_picking_misses_cleanly_when_the_ray_passes_nothing() {
        let s = tiny_scene();
        assert!(pick_cpu(&s, [50.0, 50.0, 10.0], [0.0, 0.0, -1.0], 0.2).is_none());
    }

    #[test]
    fn hiding_the_relaxed_structure_still_draws_the_built_overlay() {
        // Built-only view: relaxed structure hidden.
        let s = tiny_scene();
        let d = build(
            &s,
            &ViewOptions {
                show_relaxed: false,
                show_built: true,
                ..Default::default()
            },
        );
        assert!(
            d.spheres.is_empty(),
            "relaxed spheres leaked into the built-only view"
        );
        assert!(!d.cylinders.is_empty());
    }

    #[test]
    fn the_strain_colouring_is_captioned_as_truss_strain_not_total() {
        // per_vertex splits only stretch, bend and the point contact term; it is NOT a partition
        // of the energy once object terms attach. The caption must say so.
        let s = tiny_scene();
        let caption = s.strain_caveat();
        assert!(caption.contains("truss strain"));
        assert!(caption.contains("NOT a partition"));
        assert!(
            s.strain_sum < s.energy_total,
            "fixture should exercise the gap"
        );
    }

    #[test]
    fn kl_statistics_never_pool_distinct_failure_modes() {
        let mut s = tiny_scene();
        s.kl_units.push(KlUnit {
            key: "clasp".into(),
            members: vec![0, 7],
            pairs: vec![(0, 7)],
            gap_ang: 9.780,
            twist_error_deg: 80.707,
            formed: false,
            was_closed: true,
            declared_open: false,
        });
        let stats = s.kl_stats();
        let modes: Vec<FailureMode> = stats.by_mode.iter().map(|x| x.0).collect();
        assert!(modes.contains(&FailureMode::MisRegistered));
        assert!(modes.contains(&FailureMode::Travelled));
        for (mode, n, _, tw) in stats.by_mode {
            assert_eq!(n, 1);
            match mode {
                FailureMode::MisRegistered => assert!((tw - 17.2).abs() < 1e-9),
                FailureMode::Travelled => assert!((tw - 80.707).abs() < 1e-9),
                _ => panic!("unexpected mode {mode:?}"),
            }
        }
    }

    #[test]
    fn nothing_is_dimmed_when_nothing_is_highlighted() {
        // Dimming must not fire when nothing is highlighted.
        let s = tiny_scene();
        let plain = build(
            &s,
            &ViewOptions {
                dim_unhighlighted: false,
                ..Default::default()
            },
        );
        let armed = build(
            &s,
            &ViewOptions {
                dim_unhighlighted: true,
                ..Default::default()
            },
        );
        let a: Vec<_> = plain.spheres.iter().map(|x| x.colour).collect();
        let b: Vec<_> = armed.spheres.iter().map(|x| x.colour).collect();
        assert_eq!(a, b, "dimming fired with no highlight active");
    }

    #[test]
    fn dimming_fades_context_and_leaves_the_highlight_alone() {
        let s = tiny_scene();
        let opts = ViewOptions {
            dim_unhighlighted: true,
            highlight_kl: Some(0),
            colour_mode: ColourMode::Strain,
            ..Default::default()
        };
        let off = ViewOptions {
            dim_unhighlighted: false,
            ..opts.clone()
        };
        let dimmed = build(&s, &opts);
        let bright = build(&s, &off);
        // The KL's members (2 and 5) keep their colour; a non-member moves.
        let members = [2usize, 5];
        let mut moved = 0;
        for i in 0..s.n_nt {
            let d = dimmed.spheres[i].colour;
            let b = bright.spheres[i].colour;
            if members.contains(&i) {
                assert_eq!(
                    d, b,
                    "nucleotide {i} is in the highlighted unit and was dimmed"
                );
            } else if d != b {
                moved += 1;
                // Dimming moves colour toward the background, never away from it.
                let bg = colour::srgb_hex(palette::BACKGROUND);
                for k in 0..3 {
                    assert!(
                        (d[k] - bg[k]).abs() <= (b[k] - bg[k]).abs() + 1e-6,
                        "nucleotide {i} channel {k} moved away from the background"
                    );
                }
            }
        }
        assert!(moved > 0, "dimming was requested and nothing changed");
    }

    #[test]
    fn a_dimmed_nucleotide_is_still_exactly_as_clickable() {
        // Dimming must change colour only, not ids or radii, or selectability would break.
        let s = tiny_scene();
        let opts = ViewOptions {
            dim_unhighlighted: true,
            highlight_kl: Some(0),
            ..Default::default()
        };
        let dimmed = build(&s, &opts);
        let bright = build(
            &s,
            &ViewOptions {
                dim_unhighlighted: false,
                ..opts.clone()
            },
        );
        assert_eq!(dimmed.spheres.len(), bright.spheres.len());
        for (a, b) in dimmed.spheres.iter().zip(bright.spheres.iter()) {
            assert_eq!(a.id, b.id, "a pick id changed");
            assert!((a.radius - b.radius).abs() < 1e-9, "a radius changed");
            assert_eq!(a.centre, b.centre, "a position changed");
        }
    }
}
