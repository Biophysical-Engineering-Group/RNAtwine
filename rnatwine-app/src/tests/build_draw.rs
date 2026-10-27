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
        Bond { i: 0, j: 1, kind: BondKind::Backbone, kl: None },
        Bond { i: 1, j: 2, kind: BondKind::Backbone, kl: None },
        Bond { i: 3, j: 4, kind: BondKind::Crossover, kl: None },
        Bond { i: 0, j: 7, kind: BondKind::Rung, kl: None },
        Bond { i: 2, j: 5, kind: BondKind::KlUnformed, kl: Some(0) },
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
        backbone_bonds: vec![Bond { i: 0, j: 1, kind: BondKind::Backbone, kl: None }],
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
        clashes: vec![rnatwine_core::analysis::report::Clash { i: 1, j: 6, d_nm: 0.21 }],
        report_summary: ReportSummary {
            energy: 48.0,
            termination: "converged".into(),
            termination_label: "converged".into(),
            stalled: false,
            n_iter: 100,
            kl_formed: (0, 1),
            kl_unpaired: 0,
            kl_unpaired_partner_in_structure: 0,
            n_clashes: 1,
            n_contacts_soft: 0,
            rmsd_nm: 0.01,
            stacks: (0, 2),
            winding_defects: 0,
            closest_nonbonded_nm: 0.21,
        },
        bounds: Bounds::of(&pos),
        frame_flips: [1.0, 1.0, 1.0],
        frame_reference_nt: [Some(0); 3],
    }
}

#[test]
fn every_nucleotide_gets_exactly_one_sphere() {
    let s = tiny_scene();
    let d = build(&s, &ViewOptions { show_clashes: false, ..Default::default() });
    assert_eq!(d.spheres.len(), s.n_nt);
    let mut ids: Vec<u32> = d.spheres.iter().map(|x| x.id).collect();
    ids.sort_unstable();
    assert_eq!(ids, (0..s.n_nt as u32).collect::<Vec<_>>());
}

#[test]
fn bond_class_toggles_remove_exactly_their_own_class() {
    let s = tiny_scene();
    let base = ViewOptions { show_clashes: false, ..Default::default() };
    let all = build(&s, &base).cylinders.len();
    let no_rungs = build(&s, &ViewOptions { show_rungs: false, ..base.clone() }).cylinders.len();
    let no_kl = build(&s, &ViewOptions { show_kl: false, ..base.clone() }).cylinders.len();
    let no_cx = build(&s, &ViewOptions { show_crossovers: false, ..base.clone() }).cylinders.len();
    assert_eq!(all - no_rungs, 1);
    assert_eq!(all - no_kl, 1);
    assert_eq!(all - no_cx, 1);
}

#[test]
fn overlay_geometry_is_not_pickable() {
    // A ghost that picks would report the relaxed structure's strain for a
    // click on the built one.
    let s = tiny_scene();
    let d = build(&s, &ViewOptions { show_built: true, ..Default::default() });
    let ghosts: Vec<_> =
        d.cylinders.iter().filter(|c| c.colour_a == colour::srgb_hex(palette::BUILT)).collect();
    assert!(!ghosts.is_empty(), "overlay produced nothing");
    assert!(ghosts.iter().all(|c| c.id_a == u32::MAX && c.id_b == u32::MAX));
}

#[test]
fn clash_markers_name_both_nucleotides_of_the_pair() {
    // `report.clash_pairs` carries indices AND distances; a single midpoint
    // marker would throw away which two nucleotides are involved.
    let s = tiny_scene();
    let d = build(&s, &ViewOptions::default());
    let markers: Vec<_> =
        d.spheres.iter().filter(|x| (x.radius - CLASH_MARKER_NM).abs() < 1e-6).collect();
    assert_eq!(markers.len(), 2, "one marker per nucleotide of the pair");
    let at = |p: Vec3| markers.iter().any(|m| m.centre == p);
    assert!(at(s.pos[1]) && at(s.pos[6]));
    assert!(markers.iter().all(|m| m.id == u32::MAX), "markers must not steal the pick");
}

#[test]
fn an_undeclared_bkl_is_drawn_distinctly_from_an_ordinary_rung() {
    // Undeclared bKLs reach `case.pairs` as ordinary base pairs and are
    // restrained as such; they must be drawn distinctly from an ordinary
    // rung to remain identifiable.
    let mut s = tiny_scene();
    s.bonds.push(Bond { i: 1, j: 6, kind: BondKind::Bkl, kl: None });
    s.bkl_units.push(rnatwine_run::scene::BklUnit {
        pairs: vec![(1, 6)],
        mean_pair_ang: Some(10.79),
        rise_asymmetry_ang: Some(0.51),
    });
    let d = build(&s, &ViewOptions { show_clashes: false, ..Default::default() });
    let bkl = d.cylinders.iter().find(|c| c.id_a == 1 && c.id_b == 6).unwrap();
    let rung = d.cylinders.iter().find(|c| c.id_a == 0 && c.id_b == 7).unwrap();
    assert_ne!(bkl.colour_a, rung.colour_a, "bKL reads as an ordinary rung");
    assert!(bkl.radius > rung.radius * 2.0, "bKL is not thicker than a rung");
    assert_eq!(bkl.colour_a, colour::srgb_hex(palette::BKL));

    // Must be independently toggleable without affecting the rungs.
    let off =
        build(&s, &ViewOptions { show_bkl: false, show_clashes: false, ..Default::default() });
    assert!(off.cylinders.iter().all(|c| !(c.id_a == 1 && c.id_b == 6)));
    assert!(off.cylinders.iter().any(|c| c.id_a == 0 && c.id_b == 7));

    // check() never scores a bKL, so its description must not claim a formed/unformed result.
    let text = s.bkl_units[0].describe(0);
    assert!(text.contains("10.790 A") && text.contains("0.510 A"), "{text}");
    assert!(text.contains("not scored by check()"), "{text}");
}

#[test]
fn a_soft_contact_is_not_drawn_as_a_hard_clash() {
    // `clash_pairs` holds every contact within 0.60 nm; only those under CLASH_HARD_NM are hard clashes.
    // Hard and soft contacts must be drawn distinguishably.
    let mut s = tiny_scene();
    s.clashes = vec![
        rnatwine_core::analysis::report::Clash { i: 1, j: 6, d_nm: 0.21 },
        rnatwine_core::analysis::report::Clash { i: 0, j: 5, d_nm: 0.4594 },
    ];
    let d = build(&s, &ViewOptions::default());
    let hard = d.spheres.iter().filter(|x| (x.radius - CLASH_MARKER_NM).abs() < 1e-6).count();
    let soft =
        d.spheres.iter().filter(|x| (x.radius - CLASH_MARKER_NM * 0.55).abs() < 1e-6).count();
    assert_eq!((hard, soft), (2, 2), "hard and soft markers must differ");
    let red = colour::srgb_hex(palette::RED);
    let amber = colour::srgb_hex(palette::AMBER);
    assert!(d.spheres.iter().any(|x| x.colour == red && x.id == u32::MAX));
    assert!(d.spheres.iter().any(|x| x.colour == amber && x.id == u32::MAX));
}

#[test]
fn highlighting_a_kl_emphasises_both_halves_not_one() {
    // A KL is only meaningful as a pair of halves — showing one half tells
    // the reader nothing about whether it found its partner.
    let s = tiny_scene();
    let d = build(&s, &ViewOptions { highlight_kl: Some(0), ..Default::default() });
    let big: Vec<u32> = d
        .spheres
        .iter()
        .filter(|x| x.id != u32::MAX && x.radius > ViewOptions::default().sphere_radius * 1.5)
        .map(|x| x.id)
        .collect();
    assert_eq!(big, vec![2, 5], "both halves of the KL must be emphasized");
}

#[test]
fn backbone_bonds_take_the_ramp_and_classed_bonds_do_not() {
    let s = tiny_scene();
    // `colour_mode` is stated explicitly because this test checks the per-nucleotide ramp
    // via `tiny_scene`'s `strain` array, which requires `Strain` mode regardless of default.
    let d = build(
        &s,
        &ViewOptions { colour_mode: ColourMode::Strain, show_clashes: false, ..Default::default() },
    );
    // The backbone bond 1-2 spans strain 1.0 to 5.0, so its endpoint colours must differ;
    // a KL bond is a single flat colour.
    let bb = d.cylinders.iter().find(|c| c.id_a == 1 && c.id_b == 2).unwrap();
    assert_ne!(bb.colour_a, bb.colour_b, "backbone lost its gradient");
    let kl = d.cylinders.iter().find(|c| c.id_a == 2 && c.id_b == 5).unwrap();
    assert_eq!(kl.colour_a, kl.colour_b);
    assert_eq!(kl.colour_a, colour::srgb_hex(palette::RED), "unformed KL must read red");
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
    let d = build(&s, &ViewOptions { show_relaxed: false, show_built: true, ..Default::default() });
    assert!(d.spheres.is_empty(), "relaxed spheres leaked into the built-only view");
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
    assert!(s.strain_sum < s.energy_total, "fixture should exercise the gap");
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
    let plain = build(&s, &ViewOptions { dim_unhighlighted: false, ..Default::default() });
    let armed = build(&s, &ViewOptions { dim_unhighlighted: true, ..Default::default() });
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
    let off = ViewOptions { dim_unhighlighted: false, ..opts.clone() };
    let dimmed = build(&s, &opts);
    let bright = build(&s, &off);
    // The KL's members (2 and 5) keep their colour; a non-member moves.
    let members = [2usize, 5];
    let mut moved = 0;
    for i in 0..s.n_nt {
        let d = dimmed.spheres[i].colour;
        let b = bright.spheres[i].colour;
        if members.contains(&i) {
            assert_eq!(d, b, "nucleotide {i} is in the highlighted unit and was dimmed");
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
    let opts = ViewOptions { dim_unhighlighted: true, highlight_kl: Some(0), ..Default::default() };
    let dimmed = build(&s, &opts);
    let bright = build(&s, &ViewOptions { dim_unhighlighted: false, ..opts.clone() });
    assert_eq!(dimmed.spheres.len(), bright.spheres.len());
    for (a, b) in dimmed.spheres.iter().zip(bright.spheres.iter()) {
        assert_eq!(a.id, b.id, "a pick id changed");
        assert!((a.radius - b.radius).abs() < 1e-9, "a radius changed");
        assert_eq!(a.centre, b.centre, "a position changed");
    }
}
