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
            left_open: false,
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
        strand_frac: (0..n).map(|i| i as f32 / (n - 1) as f32).collect(),
        rmsf_nm: Vec::new(),
        rmsf_undetermined: Vec::new(),
        rmsf_range: (0.0, 0.0),
        reference_ang: Vec::new(),
        reference_cap_ang: 1.0,
        copy_starts: Vec::new(),
        copy_joins: Vec::new(),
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
fn the_strain_caption_gives_the_share_of_the_energy_the_colours_carry() {
    // Only stretch and bend are assigned to single nucleotides, so the caption gives what
    // they sum to beside the total.
    let s = tiny_scene();
    let caption = s.strain_caveat();
    assert!(caption.starts_with("Stretch and bend energy of each nucleotide"));
    assert!(
        caption.contains(&format!("{:.4} of the {:.4} pN nm total", s.strain_sum, s.energy_total))
    );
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
        left_open: false,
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

#[test]
fn offsets_move_the_relaxed_structure_and_leave_the_built_overlay() {
    let s = tiny_scene();
    let opts = ViewOptions { show_built: true, show_clashes: false, ..Default::default() };
    let off: Vec<Vec3> = (0..s.n_nt).map(|i| [0.0, 0.0, 0.1 * (i as f32 + 1.0)]).collect();
    let (rest, moved) = (build(&s, &opts), build_displaced(&s, &opts, Some(&off)));
    assert_eq!(rest.spheres.len(), moved.spheres.len());
    for (a, b) in rest.spheres.iter().zip(&moved.spheres) {
        assert!((b.centre[2] - a.centre[2] - off[a.id as usize][2]).abs() < 1e-6);
    }
    for (a, b) in rest.cylinders.iter().zip(&moved.cylinders) {
        let want = if a.id_a == u32::MAX { 0.0 } else { off[a.id_a as usize][2] };
        assert!((b.a[2] - a.a[2] - want).abs() < 1e-6, "bond end of {}", a.id_a);
    }
    assert!(rest.cylinders.iter().any(|c| c.id_a == u32::MAX), "the overlay is drawn");
}

#[test]
fn offsets_for_another_structure_are_ignored() {
    let s = tiny_scene();
    let opts = ViewOptions::default();
    let moved = build_displaced(&s, &opts, Some(&[[1.0, 1.0, 1.0]]));
    let rest = build(&s, &opts);
    assert!(rest.spheres.iter().zip(&moved.spheres).all(|(a, b)| a.centre == b.centre));
}

#[test]
fn picking_follows_the_structure_as_it_is_drawn() {
    let s = tiny_scene();
    // Nucleotide 0 drawn 5 nm along x: a ray down onto its rest place finds nothing, and one
    // onto where it is drawn finds it.
    let mut off = vec![[0.0; 3]; s.n_nt];
    off[0] = [5.0, 0.0, 0.0];
    let down = [0.0, 0.0, -1.0];
    assert_eq!(pick_cpu(&s, [0.0, 0.0, 9.0], down, 0.05).map(|(i, _)| i), Some(0));
    assert_eq!(pick_cpu_displaced(&s, Some(&off), [0.0, 0.0, 9.0], down, 0.05), None);
    let drawn = pick_cpu_displaced(&s, Some(&off), [5.0, 0.0, 9.0], down, 0.05);
    assert_eq!(drawn.map(|(i, _)| i), Some(0));
}

#[test]
fn flexibility_colours_are_neutral_until_computed_and_span_the_structure_s_own_range() {
    use rnatwine_core::solve::modes::Spread;
    let mut s = tiny_scene();
    let neutral = colour::srgb_hex(palette::NEUTRAL);
    assert!(s.colours(ColourMode::Flexibility, 1.0).iter().all(|c| *c == neutral));
    let mut undetermined = vec![false; s.n_nt];
    undetermined[3] = true;
    let rmsf_nm: Vec<f64> = (0..s.n_nt).map(|i| 0.3 + 0.1 * i as f64).collect();
    s.set_flexibility(Some(&Spread { rmsf_nm, modes: vec![], undetermined }));
    let cols = s.colours(ColourMode::Flexibility, 1.0);
    // The ramp spans the determined nucleotides' own range, here 0.3 to 1.0 nm.
    let (lo, hi) = s.rmsf_range;
    assert!((lo - 0.3).abs() < 1e-6 && (hi - 1.0).abs() < 1e-6, "{lo} {hi}");
    assert_eq!(cols[2], colour::flexibility(0.5, lo, hi));
    assert!(cols[1] != cols[7]);
    // Too loose to measure: the loosest, at the top of the ramp.
    assert_eq!(cols[3], colour::flexibility(hi, lo, hi));
    assert!(cols.iter().all(|c| *c != neutral));
    // A spread of another structure is dropped, not drawn.
    s.set_flexibility(Some(&Spread {
        rmsf_nm: vec![0.5],
        modes: vec![],
        undetermined: vec![false],
    }));
    assert!(s.colours(ColourMode::Flexibility, 1.0).iter().all(|c| *c == neutral));
}

#[test]
fn the_five_to_three_colouring_tells_the_two_ends_of_a_strand_apart() {
    let s = tiny_scene();
    let cols = s.colours(ColourMode::FiveToThree, 1.0);
    assert_eq!(cols[0], colour::strand_ramp(0.0));
    assert_eq!(cols[s.n_nt - 1], colour::strand_ramp(1.0));
    assert!(cols[0] != cols[s.n_nt - 1]);
}

#[test]
fn a_twine_is_one_unbroken_tube_per_strand_through_its_crossovers() {
    let mut s = tiny_scene();
    // One strand of five (two backbone steps, a crossover, one more) and a loose end.
    s.bonds.push(Bond { i: 2, j: 3, kind: BondKind::Backbone, kl: None });
    let data = build_twine(&s, &ViewOptions::default(), None);
    assert_eq!(data.twines.len(), 4 * 4, "four steps, four segments a step");
    assert!(data.spheres.is_empty(), "no nucleotide spheres, and nothing selected");
    let mut along = 0.0;
    for (k, r) in data.twines.iter().enumerate() {
        assert_eq!(r.radius, TWINE_RADIUS_NM);
        if k > 0 {
            let before = &data.twines[k - 1];
            assert_eq!((r.a, r.s_a, r.n_a), (before.b, before.s_b, before.n_b), "segment {k}");
        }
        let len = length(sub(r.b, r.a));
        assert!((r.s_b - r.s_a - len).abs() < 1e-5, "arc length runs with the tube");
        assert!(r.s_a >= along);
        along = r.s_b;
        let t = normalize_or(sub(r.b, r.a), [1.0, 0.0, 0.0]);
        for n in [r.n_a, r.n_b] {
            assert!((length(n) - 1.0).abs() < 1e-4);
            assert!(dot(n, t).abs() < 0.35, "the carried normal stays across the tube: {n:?}");
        }
    }
    // It passes through the nucleotides themselves, the crossover's included.
    for (k, nt) in [(0, 0), (4, 1), (8, 2), (12, 3)] {
        assert_eq!(data.twines[k].a, s.pos[nt]);
    }
    assert_eq!(data.twines[15].b, s.pos[4]);
}

#[test]
fn a_twine_keeps_the_base_pairs_and_bands_the_selection() {
    let s = tiny_scene();
    let gold = colour::srgb_hex(palette::SELECT);
    // nt 1 is in the middle of the strand 0-1-2: four segments (one nucleotide) of gold collar.
    let opts = ViewOptions { selected: Some(1), dim_unhighlighted: false, ..Default::default() };
    let data = build_twine(&s, &opts, None);
    // The rung and the KL bond are rods between the twines; backbone and crossover are twine.
    assert_eq!(data.cylinders.len(), 2);
    assert!(data.cylinders.iter().all(|c| c.radius < 0.25 * TWINE_RADIUS_NM));
    assert!(data.spheres.is_empty(), "the band is on the twine, not a bead beside it");
    let band: Vec<_> = data.twines.iter().filter(|t| t.colour_a == gold).collect();
    assert_eq!(band.len(), TWINE_SEGMENTS, "one nucleotide's worth of segments");
    assert!(band.iter().all(|t| t.colour_b == gold && t.radius > TWINE_RADIUS_NM));
    let plain = build_twine(&s, &ViewOptions { selected: None, ..opts.clone() }, None);
    assert_eq!(plain.twines.len(), data.twines.len(), "the band adds no segments");
    // nt 0 pairs with 7 by its rung: the pair is a gold rod, thicker than a rung.
    let paired = build_twine(&s, &ViewOptions { selected: Some(0), ..opts.clone() }, None);
    let rung = paired.cylinders.iter().find(|c| (c.id_a, c.id_b) == (0, 7)).expect("rung");
    assert_eq!(rung.colour_a, gold);
    assert!(rung.radius >= FOCUS_RUNG_NM);
    // nt 5 is on no strand of two: it is marked as a bead.
    let lone = build_twine(&s, &ViewOptions { selected: Some(5), ..opts.clone() }, None);
    assert_eq!(lone.spheres.len(), 1);
    assert_eq!((lone.spheres[0].id, lone.spheres[0].centre), (5, s.pos[5]));
    let none = build_twine(&s, &ViewOptions { show_rungs: false, show_kl: false, ..opts }, None);
    assert!(none.cylinders.is_empty());
}

#[test]
fn a_twine_fades_away_from_the_selection_but_not_along_its_neighbours() {
    let s = tiny_scene();
    let opts = ViewOptions { selected: Some(1), dim_unhighlighted: true, ..Default::default() };
    let faded = build_twine(&s, &opts, None);
    let bright = build_twine(&s, &ViewOptions { dim_unhighlighted: false, ..opts.clone() }, None);
    // Strand 0-1-2 is eight segments, then strand 3-4, which holds nothing of the selection's
    // focus: every segment of it fades.
    let chain_b = |d: &DrawData| d.twines.iter().skip(8).map(|t| t.colour_a).collect::<Vec<_>>();
    assert!(!chain_b(&faded).is_empty());
    assert!(chain_b(&faded).iter().zip(chain_b(&bright)).all(|(a, b)| a != &b));
    // The first strand's ends (nt 0 and 2) are the selection's neighbors and keep color.
    assert_eq!(faded.twines[0].colour_a, bright.twines[0].colour_a);
    assert_eq!(faded.twines[7].colour_b, bright.twines[7].colour_b);
}

#[test]
fn the_focus_is_the_partner_and_the_neighbours_of_both() {
    let s = tiny_scene();
    // 0 pairs with 7 (rung); 0's neighbor is 1, and 7 has none.
    assert_eq!(focus_of(&s, 0), Focus { selected: 0, partner: Some(7), around: vec![1] });
    // 2 pairs with 5 across the loop; 2's neighbor is 1.
    assert_eq!(focus_of(&s, 2), Focus { selected: 2, partner: Some(5), around: vec![1] });
    // 3 has a crossover to 4 and no partner.
    let f = focus_of(&s, 3);
    assert_eq!((f.partner, f.around.as_slice()), (None, &[4u32][..]));
    assert!(f.keeps(3) && f.keeps(4) && !f.keeps(0));
}

#[test]
fn a_selection_marks_its_partner_and_keeps_its_neighbours() {
    let s = tiny_scene();
    let opts = ViewOptions {
        selected: Some(0),
        dim_unhighlighted: true,
        colour_mode: ColourMode::Strain,
        ..Default::default()
    };
    let lit = build(&s, &opts);
    let flat = build(&s, &ViewOptions { dim_unhighlighted: false, selected: None, ..opts.clone() });
    assert_eq!(lit.spheres[0].colour, colour::srgb_hex(palette::SELECT));
    assert_eq!(lit.spheres[7].colour, colour::srgb_hex(PARTNER_HEX));
    assert!((lit.spheres[7].radius - opts.sphere_radius * PARTNER_SCALE).abs() < 1e-6);
    assert_eq!(lit.spheres[1].colour, flat.spheres[1].colour, "a neighbor keeps its color");
    assert_ne!(lit.spheres[4].colour, flat.spheres[4].colour, "the rest fades");
    let pair = lit.cylinders.iter().find(|c| (c.id_a, c.id_b) == (0, 7)).expect("rung");
    assert_eq!(pair.colour_a, colour::srgb_hex(palette::SELECT));
    assert!(pair.radius >= FOCUS_RUNG_NM);
}

#[test]
fn deepening_darkens_pale_colours_more_than_saturated_ones_and_moves_nothing() {
    let pale = colour::srgb_hex(palette::NEUTRAL);
    let deep_blue = colour::srgb_hex(palette::BLUE);
    assert_eq!(deepened(pale, 0.0), pale, "the dark ground deepens nothing");
    let k = |c: Rgb| deepened(c, 0.32)[1] / c[1];
    assert!(k(pale) < 0.8, "pale gray deepened by {}", 1.0 - k(pale));
    assert!(k(deep_blue) > 0.999, "a saturated ramp end is left alone");
    let s = tiny_scene();
    for twine in [false, true] {
        let draw = |deepen: f32| {
            let o = ViewOptions { deepen, colour_mode: ColourMode::Strain, ..Default::default() };
            if twine {
                build_twine(&s, &o, None)
            } else {
                build(&s, &o)
            }
        };
        let (dark, light) = (draw(0.0), draw(0.32));
        assert_eq!(dark.spheres.len(), light.spheres.len());
        for (a, b) in dark.spheres.iter().zip(&light.spheres) {
            assert_eq!((a.centre, a.radius, a.id), (b.centre, b.radius, b.id));
            assert_eq!(b.colour, deepened(a.colour, 0.32));
        }
        for (a, b) in dark.twines.iter().zip(&light.twines) {
            assert_eq!((a.a, a.b, a.s_b), (b.a, b.b, b.s_b));
            assert!(b.colour_b.iter().zip(a.colour_b).all(|(x, y)| *x <= y + 1e-7));
        }
    }
}

#[test]
fn picking_what_is_drawn_takes_the_front_sphere_and_a_rod_by_its_nearer_end() {
    let sphere = |c: [f32; 3], r: f32, id: u32| SphereInstance {
        centre: c,
        radius: r,
        colour: [0.5; 3],
        id,
    };
    let mut d = DrawData::default();
    d.spheres.push(sphere([0.0, 0.0, 0.0], 0.1, 3));
    d.spheres.push(sphere([0.0, 0.0, 1.0], 0.1, 9));
    d.spheres.push(sphere([0.0, 0.0, 2.0], 0.3, u32::MAX));
    let down = [0.0, 0.0, -1.0];
    // The marker at z = 2 is in front but has no pick id: the front nucleotide is 9.
    let h = pick_drawn(&d, [0.0, 0.0, 5.0], down, 0.0, 0.0).expect("hit");
    assert_eq!((h.id, h.sphere), (9, Some(1)));
    assert!((h.t - 3.9).abs() < 1e-5);
    // Off to the side by 0.15 the drawn sphere misses; a pick radius of 0.2 takes it.
    assert!(pick_drawn(&d, [0.15, 0.0, 5.0], down, 0.0, 0.0).is_none());
    assert_eq!(pick_drawn(&d, [0.15, 0.0, 5.0], down, 0.2, 0.0).map(|h| h.id), Some(9));
    // A rod from nt 1 at x = 0 to nt 2 at x = 1, met at x = 0.8: nt 2.
    let mut r = DrawData::default();
    r.cylinders.push(CylinderInstance {
        a: [0.0, 5.0, 0.0],
        radius: 0.02,
        b: [1.0, 5.0, 0.0],
        _pad: 0.0,
        colour_a: [0.5; 3],
        id_a: 1,
        colour_b: [0.5; 3],
        id_b: 2,
    });
    let h = pick_drawn(&r, [0.8, 5.0, 5.0], down, 0.0, 0.05).expect("rod");
    assert_eq!((h.id, h.sphere), (2, None));
    assert_eq!(pick_drawn(&r, [0.2, 5.0, 5.0], down, 0.0, 0.05).map(|h| h.id), Some(1));
    assert!(pick_drawn(&r, [0.5, 5.2, 5.0], down, 0.0, 0.05).is_none());
}

#[test]
fn uniform_twine_is_the_colour_of_twine_and_a_mapped_colour_stays_mapped() {
    let s = tiny_scene();
    let jute = colour::srgb_hex(palette::TWINE);
    let plain = ViewOptions { colour_mode: ColourMode::Uniform, ..Default::default() };
    let twine = build_twine(&s, &plain, None);
    assert!(twine.twines.iter().all(|r| r.colour_a == jute && r.colour_b == jute));
    // The coarse view's uniform colour is its own, and a ramp is the same in both styles.
    assert!(build(&s, &plain).spheres.iter().all(|x| x.colour != jute));
    let strain = ViewOptions { colour_mode: ColourMode::Strain, ..Default::default() };
    let cols = s.colours(ColourMode::Strain, s.strain_cap());
    assert_eq!(build_twine(&s, &strain, None).twines[0].colour_a, cols[0]); // Another twine is another colour, and each on offer is its own.
    let sisal = colour::srgb_hex(colour::TWINES[1].1);
    let other = build_twine(&s, &ViewOptions { twine: sisal, ..plain.clone() }, None);
    assert!(other.twines.iter().all(|r| r.colour_a == sisal));
    // In an assembly each copy has its own: here nucleotides 0-3 and 4-7.
    let by_copy = vec![(0, jute), (4, sisal)];
    let two =
        build_twine(&s, &ViewOptions { plain_by_copy: by_copy.clone(), ..plain.clone() }, None);
    assert_eq!(two.twines.first().map(|r| r.colour_a), Some(jute));
    assert_eq!(two.twines.last().map(|r| r.colour_b), Some(sisal));
    let all: std::collections::HashSet<u32> = colour::TWINES.iter().map(|t| t.1).collect();
    assert_eq!(all.len(), colour::TWINES.len());
    assert_eq!(colour::TWINES[0].1, palette::TWINE);
    // The coarse style takes its own plain colour, by copy as well.
    let sapphire = colour::srgb_hex(palette::STRAND);
    let gold = colour::srgb_hex(colour::PLAINS[1].1);
    let one = build(&s, &plain);
    assert!(one.spheres.iter().any(|x| x.colour == sapphire));
    assert!(!one.spheres.iter().any(|x| x.colour == gold));
    let by_copy = vec![(0, sapphire), (4, gold)];
    let coarse = build(&s, &ViewOptions { plain_by_copy: by_copy, ..plain });
    assert!(coarse.spheres.iter().any(|x| x.colour == gold));
}

#[test]
fn the_twine_pattern_stays_with_the_strand_when_the_strand_moves() {
    let mut s = tiny_scene();
    s.bonds.push(Bond { i: 2, j: 3, kind: BondKind::Backbone, kl: None });
    let rest = build_twine(&s, &ViewOptions::default(), None);
    // The strand's first nucleotide swings out; its last step is too far along to move.
    let mut offsets = vec![[0.0; 3]; s.n_nt];
    offsets[0] = [-0.1, 0.25, 0.2];
    let moved = build_twine(&s, &ViewOptions::default(), Some(&offsets));
    assert_ne!(moved.twines[0].a, rest.twines[0].a);
    assert!(moved.twines[1].n_a != rest.twines[1].n_a, "the frame turns with the strand");
    for (k, (m, r)) in moved.twines.iter().zip(&rest.twines).enumerate() {
        // Where along the strand each sample is does not change: the pattern cannot slide.
        assert_eq!((m.s_a, m.s_b), (r.s_a, r.s_b), "segment {k}");
        let t = normalize_or(sub(m.b, m.a), [1.0, 0.0, 0.0]);
        for n in [m.n_a, m.n_b] {
            assert!((length(n) - 1.0).abs() < 1e-4);
            assert!(dot(n, t).abs() < 0.35, "segment {k}: {n:?} is not across the tube");
        }
    }
    // Past the reach of the moved nucleotide nothing changes at all: a frame carried along
    // the drawn path, or arc length measured along it, would have changed here too.
    for k in 12..16 {
        let (m, r) = (&moved.twines[k], &rest.twines[k]);
        assert_eq!((m.a, m.b, m.n_a, m.n_b), (r.a, r.b, r.n_a, r.n_b), "segment {k}");
    }
    // Moving the whole strand moves no pattern.
    let shift = vec![[0.3, -0.2, 0.1]; s.n_nt];
    let carried = build_twine(&s, &ViewOptions::default(), Some(&shift));
    for (m, r) in carried.twines.iter().zip(&rest.twines) {
        assert_eq!((m.s_a, m.s_b), (r.s_a, r.s_b));
        assert!(length(sub(m.n_a, r.n_a)) < 1e-5 && length(sub(m.n_b, r.n_b)) < 1e-5);
    }
}

#[test]
fn the_twine_model_is_in_angstrom_in_the_frame_the_design_was_read_in() {
    use crate::twine_mesh;
    let mut s = tiny_scene();
    s.bonds.push(Bond { i: 2, j: 3, kind: BondKind::Backbone, kl: None });
    // The viewing frame here: the design's own, moved 3 nm along x and turned a quarter turn
    // about z, so `y = axes * (x - centre)`.
    s.frame.centre = [3.0, 0.0, 0.0];
    s.frame.axes = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let home = |p: Vec3| [(3.0 - p[1]) * 10.0, p[0] * 10.0, p[2] * 10.0];
    let path = std::env::temp_dir().join(format!("rnatwine_twine_{}.glb", std::process::id()));
    let opts = ViewOptions::default();
    let (vertices, triangles) = twine_mesh::export(&path, &s, &opts, true).expect("written");
    let size = std::fs::metadata(&path).expect("the file").len();
    let _ = std::fs::remove_file(&path);
    let (twine, pairs) = twine_mesh::build(&s, &opts, true);
    assert_eq!(vertices, twine.vertices() + pairs.vertices());
    assert_eq!(triangles, twine.triangles() + pairs.triangles());
    // Three arrays of three floats a vertex and three indices a triangle, and the text.
    assert!(size as usize > vertices * 36 + triangles * 12);
    // The base pair is a rod; the kissing loop that has not formed is not drawn as one.
    assert_eq!(pairs.vertices(), 2 * 8 + 2);
    let (light, _) = twine_mesh::build(&s, &opts, false);
    assert!(light.triangles() * 3 < twine.triangles(), "smooth plies are the lighter file");
    // Every nucleotide of the strand lies inside the twine, where the design has it.
    let bounds = |m: &twine_mesh::Mesh| m.bounds();
    let (lo, hi) = bounds(&twine);
    for nt in 0..5 {
        let p = home(s.pos[nt]);
        for k in 0..3 {
            assert!(p[k] > lo[k] - 0.1 && p[k] < hi[k] + 0.1, "nt {nt} axis {k}: {p:?}");
        }
    }
    // And the twine reaches no farther than its own thickness past the strand's ends.
    let reach = 10.0 * (TWINE_RADIUS_NM + 0.05);
    let ends: Vec<Vec3> = (0..5).map(|nt| home(s.pos[nt])).collect();
    for k in 0..3 {
        let (a, b) = ends.iter().fold((f32::MAX, f32::MIN), |(a, b), p| (a.min(p[k]), b.max(p[k])));
        assert!(lo[k] > a - reach - 6.0 && hi[k] < b + reach + 6.0, "axis {k}: {lo:?} {hi:?}");
    }
}

#[test]
fn plain_tubes_draw_each_twine_segment_as_its_capsule() {
    let mut s = tiny_scene();
    s.bonds.push(Bond { i: 2, j: 3, kind: BondKind::Backbone, kl: None });
    let twine = build_twine(&s, &ViewOptions::default(), None);
    let opts = ViewOptions { plain_twine: true, ..Default::default() };
    let tubes = build_twine(&s, &opts, None);
    assert!(tubes.twines.is_empty(), "no laid twine is left");
    assert_eq!(tubes.cylinders.len(), twine.cylinders.len() + twine.twines.len());
    assert_eq!(tubes.spheres.len(), twine.spheres.len() + 2 * twine.twines.len());
    // The same path, radius and colors: the first tube (the rods come after) is the first segment.
    let first = &tubes.cylinders[0];
    let seg = &twine.twines[0];
    assert_eq!((first.a, first.b, first.radius), (seg.a, seg.b, seg.radius));
    assert_eq!((first.colour_a, first.colour_b), (seg.colour_a, seg.colour_b));
}
