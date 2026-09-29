use super::*;

use crate::residues::{monomer_primed, rnalib};

/// `n` copies of the library's G monomer stepped along x by `step` A, one strand.
fn row(n: usize, step: f64) -> Vec<Residue> {
    let lib = rnalib().expect("the monomer library");
    let m = monomer_primed(&lib, 'G').expect("G");
    (0..n)
        .map(|k| {
            m.iter().map(|(nm, v)| (nm.clone(), [v[0] + step * k as f64, v[1], v[2]])).collect()
        })
        .collect()
}

#[test]
fn the_library_sugar_is_north_and_its_phase_is_c3_endo() {
    let lib = rnalib().expect("the monomer library");
    for b in ['A', 'C', 'G', 'U'] {
        let p = pucker_phase_deg(&monomer_primed(&lib, b).expect("monomer")).expect("a whole ring");
        assert!(p >= NORTH_FROM_DEG || p <= NORTH_TO_DEG, "{b}: phase {p}");
    }
    assert!(pucker_phase_deg(&Vec::new()).is_none());
}

#[test]
fn residues_far_apart_have_no_links_or_clashes_and_overlapping_ones_clash() {
    let far = row(3, 30.0);
    let q = measure(&far, &['G'; 3], &[], &[]);
    assert_eq!((q.n_links, q.n_breaks, q.n_severe), (0, 2, 0));
    assert!(q.clashes_per_1000 == 0.0 && (q.c3endo_pct - 100.0).abs() < 1e-9);
    // A strand break is not a break in the backbone: no link is looked for into it.
    assert_eq!(measure(&far, &['G'; 3], &[1, 2], &[]).n_breaks, 0);
    let on_top = row(2, 0.5);
    let q = measure(&on_top, &['G'; 2], &[1], &[]);
    assert!(q.n_severe > 0 && q.clashes_per_1000 > 0.0, "{q:?}");
}

#[test]
fn rms_after_superposition_ignores_a_rigid_motion() {
    let a = row(4, 6.0);
    let b: Vec<Residue> = a
        .iter()
        .map(|r| {
            r.iter().map(|(n, v)| (n.clone(), [-v[1] + 3.0, v[0] - 1.0, v[2] + 7.0])).collect()
        })
        .collect();
    assert!(c1_rms(&a, &b).expect("four C1'") < 1e-9);
    assert!(c1_rms(&a[..2], &b[..2]).is_none());
}
