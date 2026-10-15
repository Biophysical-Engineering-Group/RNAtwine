//! A four-base-pair orphan-helix kissing motif on the center-of-mass footing: 8 coarse
//! sites and the scoring references a loop of this length carries, selected by
//! [`crate::model::kl_library`] on loop length. The four pairs belong to NEITHER partner's
//! stack, so the motif abuts no stem and bakes no closing pair.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::HashSet;

use crate::model::build::{Strand, TemplateEntry};
use crate::model::kissing_loop::KlEdge;
use crate::model::kl_motif::{
    centred, ext_cage_edges, loop_template_from, FlankCageReport, WeldCageReport,
};

/// Base pairs in the motif loop.
pub const N_BP: usize = 4;
/// Loop sites: both halves of the four pairs.
pub const N_LOOP: usize = 2 * N_BP;
/// Sites the entry bakes. The orphan helix abuts no stem, so there is no closing pair to
/// carry and this is the loop alone.
pub const N_SITES: usize = N_LOOP;

/// Cage edges among the loop sites (all pairs of 8).
pub const N_LOOP_EDGES: usize = N_LOOP * (N_LOOP - 1) / 2;

/// Centre-of-mass coordinates of the motif, nm, in its canonical frame.
///
/// Site order `I1..I4` then `J1..J4`, centroid at the origin. Built, not transcribed: each
/// half is the four-site near strand of [`crate::model::helixfit::ideal_duplex`], the
/// second the first turned through an EXACT 180 degree dyad whose direction (10.31 degrees
/// off the ideal duplex's own) is the one quantity measured on a full-atom dimer model of
/// the motif; its offset makes the mean rung the A-form rung. The turn is exactly 180
/// degrees because a join between copies of one tile is a 2-fold by symmetry.
pub const AKL_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES] = [
    [0.74039, -0.54005, -0.22702],
    [0.62047, -0.13167, 0.05298],
    [0.29879, 0.14702, 0.33298],
    [-0.12251, 0.20755, 0.61298],
    [0.19795, 0.27308, -0.56575],
    [-0.22999, 0.29124, -0.28991],
    [-0.62929, 0.07547, -0.05850],
    [-0.87581, -0.32263, 0.14224],
];

/// Cumulative twist profile under the formed test's observable, degrees: flatter than
/// A-form because the dyad is tilted off the helix axis.
pub const AKL_MOTIF_TWIST_DEG: [f64; N_BP] = [0.00, 28.12, 56.42, 82.65];

/// Unpaired nucleotides of the loop-out BEFORE the four-nucleotide core, on the loop strand.
pub const LOOP_OUT_LEAD: usize = 1;
/// Unpaired nucleotides of the loop-out AFTER the core. The loop-out is one arc of
/// `LOOP_OUT_LEAD + N_BP + LOOP_OUT_TRAIL` nucleotides between two consecutive pairs of the
/// parent helix, which runs straight through it.
pub const LOOP_OUT_TRAIL: usize = 4;

/// Direction of the 2-fold relating two joined units, in the parent-helix anchor frame
/// ([`crate::model::helixfit::ideal_duplex`] fitted over the parent helix with the loop
/// strand as strand `a`; `+z` along it 5'->3'). Measured on the dimer model; the turn is
/// imposed at exactly 180 degrees.
pub const PARENT_TWOFOLD_AXIS: [f64; 3] = [0.85631, 0.51646, -0.00132];

/// The 2-fold's closest approach to the parent axis, nm, in the same frame: 1.3077 nm off
/// the axis at azimuth -58.9 degrees and 0.750 nm along it. The two parent axes are then
/// antiparallel about 2.62 nm apart.
pub const PARENT_TWOFOLD_POINT_NM: [f64; 3] = [0.67537, -1.11980, 0.75009];

/// Centre-of-mass position of motif site `a`, nm - what the bend retarget reads. The
/// motif bakes no site beyond the loop, so this is defined over `0..N_SITES`.
#[must_use]
pub fn ext_site(a: usize) -> [f64; 3] {
    AKL_MOTIF_COM_SITES_NM[a]
}

/// Distance between two motif sites on the center-of-mass footing, nm (plain arithmetic).
#[must_use]
pub fn site_dist(a: usize, b: usize) -> f64 {
    let (p, q) = (AKL_MOTIF_COM_SITES_NM[a], AKL_MOTIF_COM_SITES_NM[b]);
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Motif site index of loop site `(strand, k)`.
#[inline]
#[must_use]
pub fn loop_site(strand: Strand, k: usize) -> usize {
    match strand {
        Strand::I => k,
        Strand::J => N_BP + k,
    }
}

/// The 28-entry all-pairs cage over the 8 loop sites, in [`loop_template_from`]'s shared
/// entry order. Every edge keeps the default stiffness scale: the geometry is constructed,
/// so there is no measured spread to soften by.
#[must_use]
pub fn loop_template() -> Vec<TemplateEntry> {
    loop_template_from(N_BP, site_dist)
}

/// The 8 loop sites, centered, in the register term's row order (half I then half J).
#[must_use]
pub fn register_template() -> Vec<[f64; 3]> {
    centred(&AKL_MOTIF_COM_SITES_NM)
}

/// [`AKL_MOTIF_TWIST_DEG`] as the formed test consumes it.
#[must_use]
pub fn rung_angle_profile() -> Vec<f64> {
    AKL_MOTIF_TWIST_DEG.to_vec()
}

/// Mean rung of the motif, nm, the formed-gap target on this path: the ideal A-form rung
/// by construction.
#[must_use]
pub fn rung_nm() -> f64 {
    (0..N_BP).map(|k| site_dist(k, N_BP + k)).sum::<f64>() / N_BP as f64
}

/// The weld cage for a loop on this motif: none, since the motif abuts no stem and has no
/// closing geometry to carry.
#[must_use]
pub fn weld_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    _pairs: &[(usize, usize)],
    _have: &HashSet<(usize, usize)>,
    _k: f64,
    _max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    let rep = WeldCageReport {
        key: key.to_string(),
        motif: "aKL",
        n_stem_pairs_i: 0,
        n_stem_pairs_j: 0,
        n_branch_pairs: 0,
        n_edges: 0,
        skipped: Some(format!(
            "this motif is an orphan helix: its {} pairs abut no stem, so there is no \
             closing pair to weld",
            kl_pairs.len()
        )),
    };
    (Vec::new(), rep)
}

/// The flank cage for a loop on this motif: no cage edge, only the covalent steps between
/// motif sites, which the caller rests on the motif's distances.
#[must_use]
pub fn flank_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    _pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    k: f64,
    _max_gap: usize,
) -> (Vec<KlEdge>, FlankCageReport) {
    let mut rep = FlankCageReport {
        key: key.to_string(),
        motif: "aKL",
        n_flank_sites: 0,
        n_edges: 0,
        covalent_rested: Vec::new(),
        bends_rested: Vec::new(),
        sites: Vec::new(),
        skipped: Some("this motif is an orphan helix: it has no unpaired flank".into()),
    };
    if kl_pairs.len() != N_BP {
        return (Vec::new(), rep);
    }
    let nt: Vec<Option<usize>> = kl_pairs
        .iter()
        .map(|&(a, _)| Some(a))
        .chain(kl_pairs.iter().map(|&(_, b)| Some(b)))
        .collect();
    // `n_baked = N_SITES` leaves every pair of baked sites to the loop cage and collects
    // only the covalent steps between them.
    let new = ext_cage_edges(&nt, N_SITES, have, covalent, |a, b| (site_dist(a, b), k), &mut rep);
    rep.sites = nt;
    (new, rep)
}

#[cfg(test)]
#[path = "../tests/model_akl_motif.rs"]
mod tests;
