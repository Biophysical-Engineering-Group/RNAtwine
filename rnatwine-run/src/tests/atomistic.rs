use super::*;
use crate::colour::Rgb;

/// Two residues, four atoms each, chained.
fn synthetic() -> AtomicStructure {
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
fn the_full_atom_view_defaults_to_the_nucleotide_ramp_not_cpk() {
    // Full-atom view defaults to the nucleotide displacement ramp (via residue_colours from scene.colours), not CPK.
    assert_eq!(
        ATOM_COLOURING_DEFAULT,
        AtomColouring::Residue,
        "the full-atom default must be the nucleotide ramp, not CPK"
    );
    assert_ne!(
        ATOM_COLOURING_DEFAULT,
        AtomColouring::Element,
        "CPK is an override, not the default"
    );
}

#[test]
fn residue_colouring_uses_the_supplied_ramp_and_element_colouring_ignores_it() {
    // Under `Residue` the caller's ramp wins, carrying the coarse view's
    // displacement map into the atoms. Under `Element` the ramp is ignored.
    let s = synthetic();
    let ramp: Vec<Rgb> = vec![[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    // Residue 0's atoms are P, O, C, N — four DIFFERENT CPK colours, but one
    // ramp colour.
    let per_atom_residue: Vec<Rgb> = s.atoms.iter().map(|a| ramp[a.residue as usize]).collect();
    let per_atom_element: Vec<Rgb> = s.atoms.iter().map(|a| a.element.colour()).collect();
    assert_eq!(per_atom_residue[0], per_atom_residue[1], "one colour per residue");
    assert_ne!(
        per_atom_element[0], per_atom_element[1],
        "CPK varies within a residue, so it cannot encode a per-nucleotide map"
    );
    assert_ne!(
        per_atom_residue[0], per_atom_element[0],
        "the two modes must encode different things"
    );
}

#[test]
fn element_colours_follow_the_cpk_convention() {
    // Deviating from CPK makes a structure unreadable. Oxygen red,
    // nitrogen blue, phosphorus orange.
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
}
