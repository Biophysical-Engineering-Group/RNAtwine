use super::*;
use rnatwine_run::colour;

/// A frame that translates and swaps two axes — enough to catch "the transform
/// was ignored" and "only the translation was applied".
fn twisting_frame() -> rnatwine_run::camera::CanonicalFrame {
    rnatwine_run::camera::CanonicalFrame {
        pos: rnatwine_core::geom::Positions::from_rows(&[]),
        flips: [1.0, 1.0, 1.0],
        reference_nt: [None; 3],
        centre: [10.0, -4.0, 2.0],
        // Rows: y0 = z-ish, y1 = x-ish, y2 = -y-ish. Right-handed.
        axes: [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]],
    }
}

#[test]
fn atoms_are_drawn_in_the_scene_frame_not_the_designs_own_coordinates() {
    // `Scene::pos` is principal-axis projected and recentred; atoms arrive in the
    // design's own coordinates. `draw_atoms` must apply `frame` or the atomistic
    // view will draw a correct-looking molecule in the wrong place.
    let s = synthetic();
    let f = twisting_frame();
    let framed = draw_atoms(&s, AtomColouring::Element, &[], 1.0, 0.02, Some(&f));
    let raw = draw_atoms(&s, AtomColouring::Element, &[], 1.0, 0.02, None);
    assert_eq!(framed.spheres.len(), raw.spheres.len());

    // Every sphere moved to exactly where the frame says it should be.
    for (i, (a, b)) in framed.spheres.iter().zip(raw.spheres.iter()).enumerate() {
        let want =
            f.apply([f64::from(b.centre[0]), f64::from(b.centre[1]), f64::from(b.centre[2])]);
        for k in 0..3 {
            assert!(
                (f64::from(a.centre[k]) - want[k]).abs() < 1e-6,
                "sphere {i} axis {k}: got {} want {}",
                a.centre[k],
                want[k]
            );
        }
        // Radius and identity are geometry-independent and must not move.
        assert_eq!(a.radius, b.radius);
        assert_eq!(a.id, b.id);
    }
    // And it actually did something — a test whose frame was a no-op would pass
    // against the bug.
    assert_ne!(
        framed.spheres[0].centre, raw.spheres[0].centre,
        "the fixture frame must be non-trivial or this test cannot fail"
    );
}

#[test]
fn bond_endpoints_take_the_same_transform_as_the_atoms_they_join() {
    // A stick drawn between an untransformed and a transformed endpoint is the
    // failure mode that looks like a molecule exploding into the distance.
    let s = synthetic();
    let f = twisting_frame();
    let d = draw_atoms(&s, AtomColouring::Element, &[], 1.0, 0.02, Some(&f));
    for c in &d.cylinders {
        let a = d
            .spheres
            .iter()
            .find(|x| x.id == c.id_a && (x.centre[0] - c.a[0]).abs() < 1e-6)
            .is_some();
        let b = d
            .spheres
            .iter()
            .find(|x| x.id == c.id_b && (x.centre[0] - c.b[0]).abs() < 1e-6)
            .is_some();
        assert!(a && b, "both endpoints must coincide with transformed atoms");
    }
}

fn synthetic() -> AtomicStructure {
    // Two residues, four atoms each, chained — enough to exercise every
    // branch of `draw_atoms` without a source file.
    let mut atoms = Vec::new();
    for r in 0..2u32 {
        for (k, e) in [Element::P, Element::O, Element::C, Element::N].iter().enumerate() {
            atoms.push(Atom {
                pos: [r as f32 * 0.34 + k as f32 * 0.05, 0.0, 0.0],
                element: *e,
                residue: r,
            });
        }
    }
    let bonds = (0..atoms.len() as u32 - 1).map(|i| (i, i + 1)).collect();
    AtomicStructure { atoms, bonds }
}

#[test]
fn atoms_pick_as_their_residue_so_selection_agrees_with_the_coarse_view() {
    let s = synthetic();
    let d = draw_atoms(&s, AtomColouring::Element, &[], 1.0, 0.02, None);
    assert_eq!(d.spheres.len(), 8);
    let ids: Vec<u32> = d.spheres.iter().map(|x| x.id).collect();
    assert_eq!(ids, vec![0, 0, 0, 0, 1, 1, 1, 1]);
}

#[test]
fn residue_colouring_carries_the_coarse_map_and_falls_back_cleanly() {
    let s = synthetic();
    let red = colour::srgb_hex(0xff_00_00);
    // Only residue 0 has a colour; residue 1 must fall back to CPK rather
    // than panic or read out of bounds.
    let d = draw_atoms(&s, AtomColouring::Residue, &[red], 1.0, 0.02, None);
    assert_eq!(d.spheres[0].colour, red);
    assert_eq!(d.spheres[4].colour, Element::P.colour());
}

#[test]
fn element_colours_follow_the_cpk_convention() {
    // Deviating from CPK makes a structure unreadable to anyone who has seen
    // one before. Oxygen red, nitrogen blue, phosphorus orange.
    assert!(Element::O.colour()[0] > Element::O.colour()[2]);
    assert!(Element::N.colour()[2] > Element::N.colour()[0]);
    assert!(Element::P.colour()[0] > Element::P.colour()[2]);
    assert_eq!(Element::parse(" p "), Element::P);
    assert_eq!(Element::parse("SE"), Element::Other);
}

#[test]
fn a_residue_index_past_the_coarse_model_is_detectable_before_drawing() {
    let mut s = synthetic();
    assert!(s.residues_within(2));
    s.atoms[0].residue = 99;
    assert!(!s.residues_within(2), "out-of-range residue went undetected");
}

#[test]
fn a_bond_naming_a_missing_atom_is_skipped_rather_than_panicking() {
    let mut s = synthetic();
    s.bonds.push((0, 999));
    let d = draw_atoms(&s, AtomColouring::Element, &[], 1.0, 0.02, None);
    assert_eq!(d.cylinders.len(), s.bonds.len() - 1);
}

#[test]
fn the_seam_is_implementable_without_touching_this_crate() {
    // The point of the trait: a downstream crate supplies atoms and the
    // renderer needs no change. If this compiles, the seam holds.
    struct Fake;
    impl AtomSource for Fake {
        fn atoms(&self) -> anyhow::Result<AtomicStructure> {
            Ok(synthetic())
        }
    }
    let s = Fake.atoms().unwrap();
    assert_eq!(s.n_residues(), 2);
    assert!(!draw_atoms(&s, AtomColouring::Element, &[], 1.0, 0.02, None).is_empty());
}
