//! The drawable half of the `AtomSource` seam check.
//!
//! `rnatwine-run`'s `pdb_source` tests assert that the wired source produces
//! ATOMS. Turning those atoms into GPU instances is `draw_atoms`, which lives in
//! this crate — Phase 10 moved the headless pipeline into `rnatwine-run` and
//! left the instance building behind — so the "...and they are drawable"
//! assertion lives here, under the same test function name PORT_LOG cites.
//!
//! No GPU is needed: `draw_atoms` builds instance structs on the CPU. This test
//! runs on a headless machine (and in CI) exactly as it does on a workstation.

use std::collections::BTreeMap;

use rnatwine_pdb::export::SequenceSource;
use rnatwine_pdb::residues::Residue;
use rnatwine_run::atomistic::AtomSource;
use rnatwine_run::pdb_source::{assemble, PdbAtomSource};

/// Five named atoms at a known offset — the same synthetic residue
/// `rnatwine-run`'s own `pdb_source` tests use.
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
