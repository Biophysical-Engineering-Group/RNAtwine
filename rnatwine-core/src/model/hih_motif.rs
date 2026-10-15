//! The pRNA hand-in-hand kissing motif (`hih`, PDB 7JQQ) on the center-of-mass footing: 16
//! coarse sites, their cages and the scoring references of a four-pair loop between a bulge
//! strand and a hairpin loop. Template half I is the bulge strand, whose four kissing
//! nucleotides end the bulge; half J is the hairpin loop. A loop whose hairpin is its 5' half is
//! read from the other end ([`oriented`]). The bulge's other unpaired nucleotides are not caged,
//! so the kink of its parent helix comes from the elastics and the assembly.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, HashSet};

use crate::geom::Positions;
use crate::model::build::{Strand, TemplateEntry};
use crate::model::kissing_loop::{kl_geometry, KlEdge};
use crate::model::kl_motif::{
    centred, ext_cage_edges, loop_template_from, FlankCageReport, MotifRefs, WeldCageReport,
};

/// Base pairs in the motif loop.
pub const N_BP: usize = 4;
/// Loop sites: both halves of the four pairs.
pub const N_LOOP: usize = 2 * N_BP;
/// Loop sites plus the two flank pairs of the bulge and the two stem pairs of the hairpin.
pub const N_SITES: usize = 16;
/// Cage edges among the loop sites (all pairs of 8).
pub const N_LOOP_EDGES: usize = N_LOOP * (N_LOOP - 1) / 2;
/// Cage edges among all 16 sites.
pub const N_SITE_EDGES: usize = N_SITES * (N_SITES - 1) / 2;

/// The bulge's 5' flank pair `(bulge strand, opposite strand)`: G39 and C64.
pub const B5: (usize, usize) = (8, 9);
/// The bulge's 3' flank pair `(bulge strand, opposite strand)`: C49 and G62.
pub const B3: (usize, usize) = (10, 11);
/// The hairpin's closing pair `(5' strand, 3' strand)`: A79 and U87.
pub const L1: (usize, usize) = (12, 13);
/// The hairpin stem's second pair, one outward: G78 and C88.
pub const L2: (usize, usize) = (14, 15);

/// Site labels, in site order.
pub const LABELS: [&str; N_SITES] = [
    "I1", "I2", "I3", "I4", "J1", "J2", "J3", "J4", "B5", "B5p", "B3", "B3p", "L1_5", "L1_3",
    "L2_5", "L2_3",
];

/// Native pRNA residue of each site (7JQQ chain K for the bulge side, chain L for the hairpin).
pub const RESIDUES: [usize; N_SITES] =
    [45, 46, 47, 48, 85, 84, 83, 82, 39, 64, 49, 62, 79, 87, 78, 88];

/// Unpaired bulge nucleotides between the 5' flank pair and the kissing nucleotides (G40-A44).
/// [`B5`] is welded only where a design's bulge has this many, as the template's does.
pub const BULGE_LEAD: usize = 5;
/// Hairpin-loop nucleotides between the closing pair and the kissing nucleotides, 5' (U80,
/// U81) and 3' (G86). [`L1`] and [`L2`] are welded only at these offsets.
pub const LOOP_LEAD: usize = 2;
/// See [`LOOP_LEAD`].
pub const LOOP_TRAIL: usize = 1;

/// Center-of-mass coordinates of the motif, nm, in its canonical frame.
///
/// The consensus of the five 7JQQ interfaces (cryo-EM, EMD-22441; about 4.4 A overall and about
/// 6 A on the pRNA), each read on RNAtwine's import sites and superposed by iterative Kabsch on
/// the 17 interface sites (the 16 here and C63, the alternative register's partner of G39, which
/// is not baked). Site order as [`LABELS`]; residues [`RESIDUES`]. Each interface lies 0.57-0.87 A
/// from the consensus. The X-ray tetramer 3R4F (3.5 A, a 6-nt bulge) matches the kissing core
/// (0.99 A at the 8 kissing sites) and not the flanks (3.03 A over 17 sites).
pub const HIH_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES] = [
    [0.7773, -0.1359, 0.4073],
    [0.5330, -0.3100, 0.0047],
    [0.2563, -0.1615, -0.3484],
    [-0.0919, 0.0535, -0.5953],
    [-0.1679, -0.4954, 0.3321],
    [-0.4423, -0.1135, 0.1773],
    [-0.4955, 0.3458, 0.0590],
    [-0.3689, 0.8169, -0.0366],
    [0.6003, 2.0165, 1.1015],
    [-0.2715, 1.9708, 0.7683],
    [-0.3852, 0.4517, -0.7199],
    [-0.0818, 1.2533, -0.2067],
    [-0.2777, 0.2901, 1.4661],
    [0.3172, -0.4038, 1.1562],
    [-0.6948, 0.0313, 1.6698],
    [0.2082, -0.3628, 1.6704],
];

/// Spread of each site among the five 7JQQ interfaces about the consensus, A (provenance).
pub const HIH_MOTIF_SITE_SPREAD_ANG: [f64; N_SITES] = [
    1.04, 0.73, 0.47, 0.52, 0.52, 0.70, 0.74, 0.63, 0.61, 0.45, 0.45, 0.60, 1.11, 0.84, 0.44, 1.10,
];

/// The formed test's twist tolerance for this motif, degrees. The five deposited interfaces lie
/// 1.8-7.1 degrees from the consensus profile, so the 5-degree default would fail two of them.
pub const HIH_TWIST_TOL_DEG: f64 = 7.5;

/// Distance between two motif sites on the center-of-mass footing, nm (plain arithmetic).
#[must_use]
pub fn site_dist(a: usize, b: usize) -> f64 {
    let (p, q) = (HIH_MOTIF_COM_SITES_NM[a], HIH_MOTIF_COM_SITES_NM[b]);
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Center-of-mass position of motif site `a`, nm - what the bend retarget reads.
#[must_use]
pub fn ext_site(a: usize) -> [f64; 3] {
    HIH_MOTIF_COM_SITES_NM[a]
}

/// Motif site index of loop site `(strand, k)` in the template's own order.
#[inline]
#[must_use]
pub fn loop_site(strand: Strand, k: usize) -> usize {
    match strand {
        Strand::I => k,
        Strand::J => N_BP + k,
    }
}

/// The design loop site `(strand, k)` a template loop site maps to when the design's hairpin
/// half is `hairpin`. The template's hairpin is half J, so `Strand::J` is the identity; for
/// `Strand::I` the loop is read from the other end, `Ik` -> `(J, N_BP - 1 - k)` and `Jk` ->
/// `(I, N_BP - 1 - k)`. The map is its own inverse.
#[inline]
#[must_use]
pub fn oriented(site: usize, hairpin: Strand) -> (Strand, usize) {
    let (strand, k) = if site < N_BP { (Strand::I, site) } else { (Strand::J, site - N_BP) };
    match hairpin {
        Strand::J => (strand, k),
        Strand::I => {
            let flipped = if strand == Strand::I { Strand::J } else { Strand::I };
            (flipped, N_BP - 1 - k)
        }
    }
}

/// Template site of design loop site `(strand, k)` for a loop whose hairpin half is `hairpin`.
#[inline]
#[must_use]
pub fn motif_site(strand: Strand, k: usize, hairpin: Strand) -> usize {
    let (s, j) = oriented(loop_site(strand, k), hairpin);
    loop_site(s, j)
}

/// The 28-entry all-pairs cage over the 8 loop sites, in the KL motif's entry order, for a loop
/// whose hairpin half is `hairpin`.
#[must_use]
pub fn loop_template(hairpin: Strand) -> Vec<TemplateEntry> {
    let t = loop_template_from(N_BP, site_dist);
    match hairpin {
        Strand::J => t,
        Strand::I => t
            .into_iter()
            .map(|e| TemplateEntry {
                a: oriented(loop_site(e.a.0, e.a.1), Strand::I),
                b: oriented(loop_site(e.b.0, e.b.1), Strand::I),
                ..e
            })
            .collect(),
    }
}

/// Per design pair `k`, `(template site of its I nucleotide, template site of its J one)`.
fn oriented_pairs(hairpin: Strand) -> Vec<(usize, usize)> {
    (0..N_BP)
        .map(|k| (motif_site(Strand::I, k, hairpin), motif_site(Strand::J, k, hairpin)))
        .collect()
}

/// Cumulative twist profile under the formed test's observable ([`kl_geometry`]'s unsigned
/// rung angle from the design's first pair), degrees, for a loop whose hairpin half is
/// `hairpin`: 0 / 35.05 / 60.43 / 93.13 read from the bulge's 5' end.
#[must_use]
pub fn rung_angle_profile(hairpin: Strand) -> Vec<f64> {
    let pos = Positions::from_rows(&HIH_MOTIF_COM_SITES_NM[..N_LOOP]);
    kl_geometry(&pos, &oriented_pairs(hairpin)).twist_deg
}

/// Mean rung of the motif, nm (1.0009), the formed-gap target.
#[must_use]
pub fn rung_nm() -> f64 {
    (0..N_BP).map(|k| site_dist(k, N_BP + k)).sum::<f64>() / N_BP as f64
}

/// The 8 loop sites, centered, in the register term's row order (the design's forward half
/// then its reverse half), for a loop whose hairpin half is `hairpin`.
#[must_use]
pub fn register_template(hairpin: Strand) -> Vec<[f64; 3]> {
    let op = oriented_pairs(hairpin);
    let rows: Vec<[f64; 3]> = op
        .iter()
        .map(|p| HIH_MOTIF_COM_SITES_NM[p.0])
        .chain(op.iter().map(|p| HIH_MOTIF_COM_SITES_NM[p.1]))
        .collect();
    centred(&rows)
}

/// The scoring references of a loop whose hairpin half is `hairpin`.
#[must_use]
pub fn refs(hairpin: Strand) -> MotifRefs {
    MotifRefs {
        source: SOURCE,
        twist_profile_deg: rung_angle_profile(hairpin),
        rung_nm: rung_nm(),
        register_template: register_template(hairpin),
        hairpin: Some(hairpin),
        twist_tol_deg: Some(HIH_TWIST_TOL_DEG),
    }
}

/// The scoring source label the report prints.
pub const SOURCE: &str = "hih motif";

/// The 8 loop nucleotides in template site order (`I1..I4`, `J1..J4`) for a loop whose
/// hairpin half is `hairpin`.
#[must_use]
pub fn loop_nucleotides(kl_pairs: &[(usize, usize)], hairpin: Strand) -> Vec<usize> {
    (0..N_LOOP)
        .map(|s| {
            let (strand, k) = oriented(s, hairpin);
            match strand {
                Strand::I => kl_pairs[k].0,
                Strand::J => kl_pairs[k].1,
            }
        })
        .collect()
}

/// The nucleotides of the 8 flank and stem sites (template order 8..16), `None` where the
/// design lacks the template's topology there. Found by sequence offsets from the kissing
/// nucleotides, never by distance: the bulge's 3' flank pair directly 3' of `I4`; its 5' pair
/// [`BULGE_LEAD`] + 1 nucleotides 5' of `I1` with the run between unpaired; the hairpin's
/// closing pair [`LOOP_LEAD`] + 1 nucleotides 5' of `J4` and [`LOOP_TRAIL`] + 1 3' of `J1`, paired
/// to each other, and the pair outside it.
///
/// # Errors
/// A `String` when the loop is not four pairs or a half's kissing nucleotides are not
/// consecutive.
pub fn terminal_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    hairpin: Strand,
) -> std::result::Result<[Option<usize>; N_SITES - N_LOOP], String> {
    if kl_pairs.len() != N_BP {
        return Err(format!("loop has {} pairs, not {N_BP}", kl_pairs.len()));
    }
    let nt = loop_nucleotides(kl_pairs, hairpin);
    let (i1, i4, j1, j4) = (nt[0], nt[N_BP - 1], nt[N_BP], nt[N_LOOP - 1]);
    if i4 != i1 + N_BP - 1 || j1 != j4 + N_BP - 1 {
        return Err("a half's kissing nucleotides are not consecutive".into());
    }
    let kl_nt: HashSet<usize> = kl_pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        if !kl_nt.contains(&a) && !kl_nt.contains(&b) {
            partner.insert(a, b);
            partner.insert(b, a);
        }
    }
    let pair_of = |x: usize| partner.get(&x).copied();
    let mut out = [None; N_SITES - N_LOOP];
    let b3 = i4 + 1;
    if let Some(p) = pair_of(b3) {
        out[2] = Some(b3);
        out[3] = Some(p);
    }
    if let Some(b5) = i1.checked_sub(BULGE_LEAD + 1) {
        let lead_free = (b5 + 1..i1).all(|x| pair_of(x).is_none());
        if let (true, Some(p)) = (lead_free, pair_of(b5)) {
            out[0] = Some(b5);
            out[1] = Some(p);
        }
    }
    if let Some(l5) = j4.checked_sub(LOOP_LEAD + 1) {
        let l3 = j1 + LOOP_TRAIL + 1;
        if pair_of(l5) == Some(l3) {
            out[4] = Some(l5);
            out[5] = Some(l3);
            if let Some(m5) = l5.checked_sub(1) {
                if pair_of(m5) == Some(l3 + 1) {
                    out[6] = Some(m5);
                    out[7] = Some(l3 + 1);
                }
            }
        }
    }
    Ok(out)
}

/// The 16 sites as design nucleotides, loop then [`terminal_sites`].
fn all_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    hairpin: Strand,
) -> std::result::Result<Vec<Option<usize>>, String> {
    let t = terminal_sites(pairs, kl_pairs, hairpin)?;
    let mut nt: Vec<Option<usize>> =
        loop_nucleotides(kl_pairs, hairpin).into_iter().map(Some).collect();
    nt.extend(t);
    Ok(nt)
}

/// Every edge of the 16-site cage that involves a flank or stem site, for one loop:
/// loop-to-loop edges are the loop template's, edges already on the model (`have`, normalized)
/// are skipped, rest lengths are motif distances, every edge at `k`.
#[must_use]
pub fn weld_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    hairpin: Strand,
    k: f64,
) -> (Vec<KlEdge>, WeldCageReport) {
    let mut rep = WeldCageReport {
        key: key.to_string(),
        motif: "hih",
        n_stem_pairs_i: 0,
        n_stem_pairs_j: 0,
        n_branch_pairs: 0,
        n_edges: 0,
        skipped: None,
    };
    let nt = match all_sites(pairs, kl_pairs, hairpin) {
        Ok(nt) => nt,
        Err(why) => {
            rep.skipped = Some(why);
            return (Vec::new(), rep);
        }
    };
    rep.n_stem_pairs_i = nt[N_LOOP..N_LOOP + 4].iter().filter(|s| s.is_some()).count() / 2;
    rep.n_stem_pairs_j = nt[N_LOOP + 4..].iter().filter(|s| s.is_some()).count() / 2;
    let mut new: Vec<KlEdge> = Vec::new();
    let mut seen = have.clone();
    let mut push = |a: usize, b: usize, new: &mut Vec<KlEdge>| {
        let (Some(u), Some(v)) = (nt[a], nt[b]) else { return };
        let key = (u.min(v), u.max(v));
        if u == v || !seen.insert(key) {
            return;
        }
        new.push(KlEdge { u, v, rest_nm: site_dist(a, b), k });
    };
    for s in N_LOOP..N_SITES {
        for l in 0..N_LOOP {
            push(l, s, &mut new);
        }
    }
    for s in N_LOOP..N_SITES {
        for t in s + 1..N_SITES {
            push(s, t, &mut new);
        }
    }
    rep.n_edges = new.len();
    if rep.n_edges == 0 {
        rep.skipped = Some("no flank or stem pair at the template's offsets".into());
    }
    (new, rep)
}

/// The flank cage for a loop on this motif: no cage edge, since the bulge's unpaired
/// nucleotides are left free, only the covalent steps between motif sites, which the caller
/// rests on the motif's distances.
#[must_use]
pub fn flank_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    hairpin: Strand,
    k: f64,
) -> (Vec<KlEdge>, FlankCageReport) {
    let mut rep = FlankCageReport {
        key: key.to_string(),
        motif: "hih",
        n_flank_sites: 0,
        n_edges: 0,
        covalent_rested: Vec::new(),
        bends_rested: Vec::new(),
        sites: Vec::new(),
        skipped: Some(
            "the bulge's unpaired nucleotides are left free: its parent helix's kink comes \
             from the elastics and the assembly"
                .into(),
        ),
    };
    let Ok(nt) = all_sites(pairs, kl_pairs, hairpin) else {
        return (Vec::new(), rep);
    };
    // `n_baked = N_SITES` leaves every pair of baked sites to the loop and weld cages and
    // collects only the covalent steps between them.
    let new = ext_cage_edges(&nt, N_SITES, have, covalent, |a, b| (site_dist(a, b), k), &mut rep);
    rep.sites = nt;
    (new, rep)
}

/// [`loop_template`] for a loop whose hairpin is its 3' half: a library entry's builder.
#[must_use]
pub fn loop_template_hairpin_j() -> Vec<TemplateEntry> {
    loop_template(Strand::J)
}

/// [`loop_template`] for a loop whose hairpin is its 5' half.
#[must_use]
pub fn loop_template_hairpin_i() -> Vec<TemplateEntry> {
    loop_template(Strand::I)
}

/// [`register_template`], hairpin 3'.
#[must_use]
pub fn register_template_hairpin_j() -> Vec<[f64; 3]> {
    register_template(Strand::J)
}

/// [`register_template`], hairpin 5'.
#[must_use]
pub fn register_template_hairpin_i() -> Vec<[f64; 3]> {
    register_template(Strand::I)
}

/// [`rung_angle_profile`], hairpin 3'.
#[must_use]
pub fn rung_angle_profile_hairpin_j() -> Vec<f64> {
    rung_angle_profile(Strand::J)
}

/// [`rung_angle_profile`], hairpin 5'.
#[must_use]
pub fn rung_angle_profile_hairpin_i() -> Vec<f64> {
    rung_angle_profile(Strand::I)
}

/// [`weld_edges`], hairpin 3', in the library's builder signature.
#[must_use]
pub fn weld_edges_hairpin_j(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    k: f64,
    _max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    weld_edges(key, kl_pairs, pairs, have, Strand::J, k)
}

/// [`weld_edges`], hairpin 5'.
#[must_use]
pub fn weld_edges_hairpin_i(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    k: f64,
    _max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    weld_edges(key, kl_pairs, pairs, have, Strand::I, k)
}

/// [`flank_edges`], hairpin 3', in the library's builder signature.
#[must_use]
pub fn flank_edges_hairpin_j(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    k: f64,
    _max_gap: usize,
) -> (Vec<KlEdge>, FlankCageReport) {
    flank_edges(key, kl_pairs, pairs, have, covalent, Strand::J, k)
}

/// [`flank_edges`], hairpin 5'.
#[must_use]
pub fn flank_edges_hairpin_i(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    k: f64,
    _max_gap: usize,
) -> (Vec<KlEdge>, FlankCageReport) {
    flank_edges(key, kl_pairs, pairs, have, covalent, Strand::I, k)
}

#[cfg(test)]
#[path = "../tests/model_hih_motif.rs"]
mod tests;
