//! Verifies that `AtomSource` output from `rnatwine-run::pdb_source` can be turned into GPU instances via `draw_atoms` in this crate.
//!
//! No GPU is needed: `draw_atoms` builds instance structs on the CPU.

use std::collections::BTreeMap;

use rnatwine_pdb::export::SequenceSource;
use rnatwine_pdb::residues::Residue;
use rnatwine_run::atomistic::AtomSource;
use rnatwine_run::pdb_source::{assemble, PdbAtomSource};

/// Five named atoms at a known offset.
fn synthetic_residue(x: f64) -> Residue {
    vec![
        ("P".into(), [x, 0.0, 0.0]),
        ("O1P".into(), [x, 1.5, 0.0]),
        ("O5'".into(), [x + 1.6, 0.0, 0.0]),
        ("C5'".into(), [x + 3.0, 0.0, 0.0]),
        ("O3'".into(), [x + 4.0, 0.0, 0.0]),
    ]
}

#[test]
fn the_seam_the_renderer_declared_is_now_implemented() {
    let mut placed = BTreeMap::new();
    placed.insert(0usize, synthetic_residue(0.0));
    let src = PdbAtomSource::new(assemble(&placed, &['G'], 1, SequenceSource::AllG).structure);
    let s = src.atoms().expect("atoms");
    assert_eq!(s.n_residues(), 1);
    let d = rnatwine_app::atomistic::draw_atoms(
        &s,
        rnatwine_app::atomistic::AtomColouring::Element,
        &[],
        1.0,
        0.02,
        None,
    );
    assert!(
        !d.is_empty(),
        "the wired source must produce drawable geometry"
    );
}
