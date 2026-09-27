use std::collections::HashSet;

use super::*;
use crate::linalg::{mat_vec, rigid_align};
use crate::model::helixfit::{duplex_rests, ideal_duplex, HelixParams};
use crate::model::kissing_loop::template_span;

/// Agreement floor, nm. The baked coordinates are written to 1e-5 nm, so a quantity the
/// construction makes exact can only be read back to about that.
const EPS_NM: f64 = 5e-5;

/// The four-site near strand of the canonical ideal duplex, nm - what each half is a
/// rigid copy of.
fn ideal_half() -> Vec<[f64; 3]> {
    ideal_duplex(N_BP, HelixParams::default()).expect("4 bp is in range").0
}

fn half(k: usize) -> Vec<[f64; 3]> {
    AKL_MOTIF_COM_SITES_NM[k * N_BP..(k + 1) * N_BP].to_vec()
}

fn rmsd(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    let (r, t) = rigid_align(a, b);
    let s: f64 = a
        .iter()
        .zip(b)
        .map(|(&p, &q)| {
            let m = crate::linalg::add(mat_vec(&r, p), t);
            (0..3).map(|d| (m[d] - q[d]).powi(2)).sum::<f64>()
        })
        .sum();
    (s / a.len() as f64).sqrt()
}

#[test]
fn each_half_is_an_ideal_a_form_strand_and_neither_is_the_authors_coordinates() {
    let ideal = ideal_half();
    // Both halves superpose on the ideal strand to numerical zero: the entry asserts
    // nothing about the author's internal core geometry, whose widths are compressed.
    assert!(rmsd(&half(0), &ideal) < EPS_NM, "half I: {}", rmsd(&half(0), &ideal));
    let mut rev = half(1);
    rev.reverse();
    assert!(rmsd(&rev, &ideal) < EPS_NM, "half J: {}", rmsd(&rev, &ideal));
    // The covalent step inside a half is the ideal duplex's own.
    let step = crate::geom::norm(crate::geom::sub(ideal[1], ideal[0]));
    for k in 0..N_BP - 1 {
        assert!((site_dist(k, k + 1) - step).abs() < EPS_NM);
        assert!((site_dist(N_BP + k, N_BP + k + 1) - step).abs() < EPS_NM);
    }
}

#[test]
fn the_two_halves_are_related_by_an_exact_two_fold() {
    let mut rev = half(1);
    rev.reverse();
    let (r, _) = rigid_align(&half(0), &rev);
    let trace = r[0][0] + r[1][1] + r[2][2];
    // A 180-degree rotation has trace -1 exactly. Imposed, not fitted: the author's own
    // dimer turns 179.17 degrees and a per-copy residual accumulates around a ring.
    assert!((trace + 1.0).abs() < 1e-9, "trace {trace}");
    assert!(rmsd(&half(0), &rev) < EPS_NM);
}

#[test]
fn the_mean_rung_is_the_ideal_a_form_rung_and_the_spread_is_the_dyads_print() {
    let want = duplex_rests(HelixParams::default()).rung_nm;
    assert!((rung_nm() - want).abs() < EPS_NM, "{} vs {want}", rung_nm());
    // The four rungs are NOT all equal: a dyad tilted off the helix axis cannot hold an
    // ideal width at every pair, and the offset is chosen to set the mean, not each one.
    let r: Vec<f64> = (0..N_BP).map(|k| site_dist(k, N_BP + k)).collect();
    let (lo, hi) =
        (r.iter().copied().fold(f64::MAX, f64::min), r.iter().copied().fold(0.0, f64::max));
    assert!(hi - lo > 0.01 && hi - lo < 0.05, "spread {}", hi - lo);
}

#[test]
fn the_register_is_not_the_plain_duplex_register() {
    // The whole content of the entry: the partner lands somewhere a straight duplex does
    // not put it. Measured as the turn between the two registers' second halves after
    // their first halves are superposed.
    let (ia, ib) = ideal_duplex(N_BP, HelixParams::default()).expect("4 bp");
    let (r, t) = rigid_align(&ia, &half(0));
    let placed: Vec<[f64; 3]> = ib.iter().map(|&p| crate::linalg::add(mat_vec(&r, p), t)).collect();
    let (rr, _) = rigid_align(&placed, &half(1));
    let turn = ((rr[0][0] + rr[1][1] + rr[2][2] - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees();
    assert!(turn > 15.0, "the aKL register differs from the duplex register by only {turn} deg");
}

#[test]
fn the_templates_have_the_shape_the_library_contract_expects() {
    assert_eq!(loop_template().len(), N_LOOP_EDGES);
    assert_eq!(template_span(&loop_template()), N_BP);
    assert_eq!(register_template().len(), N_LOOP);
    assert_eq!(rung_angle_profile().len(), N_BP);
    assert_eq!(loop_site(Strand::I, 2), 2);
    assert_eq!(loop_site(Strand::J, 2), N_BP + 2);
    // Centred: the register term reads relative positions, so the rows must sum to zero.
    let c = register_template();
    for d in 0..3 {
        assert!(c.iter().map(|r| r[d]).sum::<f64>().abs() < 1e-12);
    }
}

#[test]
fn the_orphan_helix_welds_nothing_and_says_so() {
    let kl: Vec<(usize, usize)> = (0..N_BP).map(|k| (40 + k, 140 - k)).collect();
    let (e, rep) = weld_edges("j", &kl, &[], &HashSet::new(), 1.0, 4);
    assert!(e.is_empty());
    assert_eq!(rep.motif, "aKL");
    assert!(rep.skipped.expect("a reason").contains("orphan helix"));
    let (f, frep) = flank_edges("j", &kl, &[], &HashSet::new(), &HashSet::new(), 1.0, 4);
    assert_eq!(frep.n_flank_sites, 0);
    assert!(frep.skipped.as_deref().expect("a reason").contains("no unpaired flank"));
    // The covalent steps between motif sites are still collected, so the caller can rest
    // them on the motif's distances rather than on the built ones.
    assert_eq!(frep.sites.len(), N_SITES);
    assert!(f.is_empty(), "no cage edge, only the rests the report carries");
}
