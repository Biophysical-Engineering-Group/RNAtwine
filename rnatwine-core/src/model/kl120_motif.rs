//! A seven-base-pair kissing-loop motif (PDB 1BJ2) on the centre-of-mass footing: 18
//! coarse sites, the all-pairs cage over them, and the scoring references a loop of this
//! length carries. Selected by [`crate::model::kl_library`] on loop length, beside the
//! six-base-pair motif of [`crate::model::kl_motif`].
//!
//! The closing base pairs abut the loop directly here, so the motif has no unpaired
//! flank and [`flank_edges`] appends no cage edge. Every rest length is a distance
//! between oxDNA centre-of-mass sites, which is what the physics consumes.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::HashSet;

use crate::model::build::{Strand, TemplateEntry};
use crate::model::kissing_loop::KlEdge;
use crate::model::kl_motif::{
    centred, ext_cage_edges, loop_template_from, stem_closing_sites, FlankCageReport,
    WeldCageReport,
};

/// Base pairs in the motif loop.
pub const N_BP: usize = 7;
/// Loop sites: both halves of the seven pairs.
pub const N_LOOP: usize = 2 * N_BP;
/// Loop sites plus the one closing base pair each abutting stem contributes.
pub const N_SITES: usize = N_LOOP + 4;

/// Cage edges among the loop sites (all pairs of 14).
pub const N_LOOP_EDGES: usize = N_LOOP * (N_LOOP - 1) / 2;
/// Cage edges among all 18 sites.
pub const N_SITE_EDGES: usize = N_SITES * (N_SITES - 1) / 2;

/// Stem I closing pair, `(5' site, 3' site)`; stem I is the hairpin stem of strand I and
/// abuts rung 7.
pub const STEM_I_CLOSING: (usize, usize) = (14, 15);
/// Stem J closing pair, `(5' site, 3' site)`; stem J abuts rung 1.
pub const STEM_J_CLOSING: (usize, usize) = (16, 17);

/// Centre-of-mass coordinates of the motif, nm, in its canonical frame.
///
/// Mean over the 8 conformers of PDB 1BJ2 (solution NMR, ColE1 inverted-loop kissing
/// complex), iteratively superposed on the 14 loop sites, origin at the loop centroid.
/// Site order: `I1..I7` (chain A residues 8-14, 5' to 3'), `J1..J7` (`Jk` pairs `Ik`;
/// chain B residues 13 down to 7), then stem I's closing pair (A7, A15) and stem J's
/// closing pair (B6, B14).
///
/// Footing: each residue's mass-weighted heavy-atom centre carried onto the project's
/// oxDNA centre-of-mass convention by a radial map. The deposit's own ordinary stems fit
/// the ideal-duplex form at r = 8.3964 A against
/// [`crate::model::helixfit::AFORM_R_BB_NM`] = 0.7553 nm, a radial scale of 0.899550;
/// the map is applied in the local frame of a three-pair window centred on each pair, so
/// it follows the bend rather than one axis. Window fit residual 0.65 A mean, 1.18 A
/// worst; the map moves each site 0.84-0.90 A. It reproduces the deposit's two
/// independently measured footing quantities: stem rung 11.54 A against 11.487 +- 0.457,
/// backbone step 5.12 A against 5.134 +- 0.233.
pub const KL120_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES] = [
    [0.35053, 0.72867, -0.36492],
    [0.20740, 0.32242, -0.48831],
    [0.07946, -0.14366, -0.62544],
    [-0.17156, -0.46926, -0.44428],
    [-0.46375, -0.51165, -0.08683],
    [-0.79183, -0.31868, 0.11549],
    [-1.00961, 0.11095, 0.23129],
    [0.99069, -0.06012, -0.30973],
    [0.77631, -0.37897, 0.00378],
    [0.44821, -0.47163, 0.29054],
    [0.12834, -0.31781, 0.54374],
    [-0.06721, 0.11814, 0.59692],
    [-0.22329, 0.50587, 0.42715],
    [-0.25370, 0.88573, 0.11061],
    [-0.47007, 1.07571, -0.35857],
    [-1.12816, 0.57901, 0.25969],
    [0.59134, 1.08455, 0.04907],
    [1.12753, 0.37944, -0.51414],
];

/// Per-site positional spread across the 8 conformers after the loop superposition, A.
///
/// Loop sites 0.34-0.64; the four closing-pair sites 0.63-1.17 are the loosest, the
/// A-side 5' closing site the loosest of all. Provenance for the cage tolerances below,
/// which are what the physics reads.
pub const KL120_MOTIF_SITE_SPREAD_ANG: [f64; N_SITES] = [
    0.480, 0.473, 0.549, 0.505, 0.446, 0.547, 0.637, 0.491, 0.342, 0.345, 0.577, 0.507, 0.560,
    0.479, 1.168, 1.046, 0.758, 0.627,
];

/// Ensemble spread of each of the 153 site-pair distances, nm - the cage tolerance.
///
/// Condensed upper triangle in `(a, b)` lexicographic order, `a < b`; [`site_tol`]
/// indexes it. Measured, not chosen: median 0.43 A, 90th percentile 0.69 A, ceiling 1.11 A.
/// The loosest distances are the ones touching the A-side closing site.
pub const KL120_MOTIF_TOL_NM: [f64; N_SITE_EDGES] = [
    0.02095, 0.02099, 0.04675, 0.05094, 0.04690, 0.03816, 0.01892, 0.02350, 0.04943, 0.05018,
    0.05454, 0.06764, 0.05153, 0.02865, 0.04698, 0.03085, 0.03481, 0.01395, 0.05828, 0.04805,
    0.04472, 0.05748, 0.02957, 0.01981, 0.03229, 0.04228, 0.04558, 0.06832, 0.06062, 0.07571,
    0.06157, 0.02344, 0.03532, 0.03476, 0.01713, 0.04178, 0.07788, 0.05515, 0.05636, 0.01147,
    0.02523, 0.05121, 0.06442, 0.06533, 0.11080, 0.10518, 0.02663, 0.03132, 0.02688, 0.03337,
    0.05652, 0.03623, 0.04811, 0.01812, 0.01419, 0.03015, 0.05506, 0.04615, 0.07766, 0.07467,
    0.02484, 0.02431, 0.02542, 0.03536, 0.01388, 0.02892, 0.05079, 0.07769, 0.03547, 0.03679,
    0.03803, 0.09457, 0.05822, 0.04577, 0.02355, 0.01847, 0.02170, 0.02955, 0.05548, 0.08772,
    0.05897, 0.02542, 0.03315, 0.10815, 0.04896, 0.06672, 0.03755, 0.03975, 0.03176, 0.04059,
    0.06340, 0.05524, 0.04278, 0.02767, 0.07854, 0.02592, 0.06990, 0.05198, 0.01309, 0.01640,
    0.02769, 0.06128, 0.05437, 0.03925, 0.04562, 0.05120, 0.03858, 0.02119, 0.00690, 0.02526,
    0.06168, 0.05502, 0.05082, 0.05968, 0.04629, 0.03484, 0.03682, 0.01901, 0.03841, 0.03144,
    0.04592, 0.08544, 0.03890, 0.05190, 0.04256, 0.01874, 0.03269, 0.04501, 0.09183, 0.04087,
    0.06502, 0.04899, 0.01803, 0.03744, 0.07600, 0.03610, 0.05111, 0.06503, 0.03586, 0.05585,
    0.03782, 0.06608, 0.05405, 0.03898, 0.03642, 0.04814, 0.02369, 0.02884, 0.06034, 0.05253,
    0.06914, 0.05923, 0.02777,
];

/// Median cage tolerance, nm - the spread [`k_scale`] treats as fully determined.
pub const KL120_MOTIF_TOL_MEDIAN_NM: f64 = 0.04256;

/// Cumulative twist profile under the formed test's own observable (the unsigned angle
/// of each rung to rung 1), degrees. It turns back after rung 6 because the kissing
/// helix bends through its middle steps; this is the profile a loop caged here reaches.
pub const KL120_MOTIF_TWIST_DEG: [f64; N_BP] = [0.00, 25.48, 58.99, 83.13, 101.51, 104.61, 96.94];

/// Centre-of-mass position of motif site `a`, nm. The motif has no flank sites, so this
/// is defined over `0..N_SITES` and is the `ext_site` the bend retarget reads.
#[must_use]
pub fn ext_site(a: usize) -> [f64; 3] {
    KL120_MOTIF_COM_SITES_NM[a]
}

/// Condensed index of the site pair `(a, b)` into [`KL120_MOTIF_TOL_NM`].
#[inline]
#[must_use]
pub fn tol_index(a: usize, b: usize) -> usize {
    let (lo, hi) = (a.min(b), a.max(b));
    lo * (2 * N_SITES - lo - 1) / 2 + hi - lo - 1
}

/// Ensemble tolerance of the distance between two motif sites, nm.
#[must_use]
pub fn site_tol(a: usize, b: usize) -> f64 {
    KL120_MOTIF_TOL_NM[tol_index(a, b)]
}

/// Stiffness scale of a cage edge, from its measured tolerance.
///
/// `min(1, (median / tol)^2)`: a distance the ensemble determines to the median spread
/// or better is caged at the full closing stiffness, and one it determines less well is
/// softened in proportion to its variance. Nothing is stiffened above the closing
/// stiffness every other template uses, so the ceiling is the existing behaviour and the
/// only measured effect is where the ensemble is loose - down to 0.148 at the 1.11 A ceiling.
#[must_use]
pub fn k_scale(a: usize, b: usize) -> f64 {
    let r = KL120_MOTIF_TOL_MEDIAN_NM / site_tol(a, b);
    (r * r).min(1.0)
}

/// Distance between two motif sites on the centre-of-mass footing, nm.
///
/// Plain arithmetic (no fused multiply-add), so the value is the same wherever it is
/// computed.
#[must_use]
pub fn site_dist(a: usize, b: usize) -> f64 {
    let (p, q) = (KL120_MOTIF_COM_SITES_NM[a], KL120_MOTIF_COM_SITES_NM[b]);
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

/// The 91-entry all-pairs cage over the 14 loop sites, each edge scaled by its tolerance.
///
/// Entry order is [`loop_template_from`]'s, shared with the other motifs, so
/// [`crate::model::kissing_loop::split_template`] still finds exactly seven rungs and the
/// phase gate and truncation carry each entry's scale with it.
#[must_use]
pub fn loop_template() -> Vec<TemplateEntry> {
    let mut t = loop_template_from(N_BP, site_dist);
    for e in &mut t {
        e.k_scale = k_scale(loop_site(e.a.0, e.a.1), loop_site(e.b.0, e.b.1));
    }
    t
}

/// The 14 loop sites, centred, in the register term's row order (half I then half J).
///
/// The pose reference is these positions and nothing else: the deposit's two arm axis
/// directions scatter 30-37 degrees across the conformers while the closing-pair sites
/// are determined to about 1 A, so a direction-keyed pose would assert what the ensemble
/// does not contain.
#[must_use]
pub fn register_template() -> Vec<[f64; 3]> {
    centred(&KL120_MOTIF_COM_SITES_NM[..N_LOOP])
}

/// [`KL120_MOTIF_TWIST_DEG`] as the formed test consumes it.
#[must_use]
pub fn rung_angle_profile() -> Vec<f64> {
    KL120_MOTIF_TWIST_DEG.to_vec()
}

/// Mean rung of the motif, nm - the formed-gap target on this path.
#[must_use]
pub fn rung_nm() -> f64 {
    (0..N_BP).map(|k| site_dist(k, N_BP + k)).sum::<f64>() / N_BP as f64
}

/// Every edge of the 18-site cage that involves a closing-pair site, for one loop.
///
/// Loop-to-loop edges are the loop template's and are not repeated. Edges already on the
/// model (`have`, normalised `(min, max)`) are skipped, so a stem's own base pair and
/// stack edges keep their built rests. Rest lengths are motif distances, each edge
/// softened by [`k_scale`]; `k` is the closing-restraint stiffness.
#[must_use]
pub fn weld_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    let mut rep = WeldCageReport {
        key: key.to_string(),
        motif: "KL120",
        n_stem_pairs_i: 0,
        n_stem_pairs_j: 0,
        n_branch_pairs: 0,
        n_edges: 0,
        skipped: None,
    };
    if kl_pairs.len() != N_BP {
        rep.skipped = Some(format!(
            "loop has {} pairs, not {N_BP}; this motif's welds assume a full loop",
            kl_pairs.len()
        ));
        return (Vec::new(), rep);
    }
    let stems = stem_closing_sites(pairs, kl_pairs, max_gap, N_BP);
    rep.n_stem_pairs_i = usize::from(stems[0].is_some());
    rep.n_stem_pairs_j = usize::from(stems[2].is_some());
    // Motif site -> nucleotide, for the 14 loop sites and whichever closing sites exist.
    let mut nt: Vec<Option<usize>> = Vec::with_capacity(N_SITES);
    nt.extend(kl_pairs.iter().map(|&(a, _)| Some(a)));
    nt.extend(kl_pairs.iter().map(|&(_, b)| Some(b)));
    nt.extend(stems.iter().copied());
    if nt[N_LOOP..].iter().all(Option::is_none) {
        rep.skipped = Some("no stem closing pair found on either side".to_string());
        return (Vec::new(), rep);
    }
    let mut new: Vec<KlEdge> = Vec::new();
    let mut seen = have.clone();
    let mut push = |a: usize, b: usize, new: &mut Vec<KlEdge>| {
        let (Some(u), Some(v)) = (nt[a], nt[b]) else { return };
        let key = (u.min(v), u.max(v));
        if u == v || !seen.insert(key) {
            return;
        }
        new.push(KlEdge { u, v, rest_nm: site_dist(a, b), k: k * k_scale(a, b) });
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
    (new, rep)
}

/// The flank cage for a loop on this motif: no cage edge, and the covalent steps.
///
/// The deposit's closing base pairs abut the loop directly - context `((((.......))))`,
/// no unpaired nucleotide between stem and loop - so there is no flank geometry to carry.
/// The covalent steps between two motif sites are still collected, so the caller rests
/// them on the motif distance exactly as it does for the six-base-pair motif.
#[must_use]
pub fn flank_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, FlankCageReport) {
    let mut rep = FlankCageReport {
        key: key.to_string(),
        motif: "KL120",
        n_flank_sites: 0,
        n_edges: 0,
        covalent_rested: Vec::new(),
        bends_rested: Vec::new(),
        sites: Vec::new(),
        skipped: Some("this motif has no unpaired flank: its closing pairs abut the loop".into()),
    };
    if kl_pairs.len() != N_BP {
        return (Vec::new(), rep);
    }
    let stems = stem_closing_sites(pairs, kl_pairs, max_gap, N_BP);
    let mut nt: Vec<Option<usize>> = Vec::with_capacity(N_SITES);
    nt.extend(kl_pairs.iter().map(|&(a, _)| Some(a)));
    nt.extend(kl_pairs.iter().map(|&(_, b)| Some(b)));
    nt.extend(stems.iter().copied());
    // `n_baked = N_SITES` leaves every pair of baked sites to the loop and weld cages and
    // collects only the covalent steps between them.
    let new = ext_cage_edges(&nt, N_SITES, have, covalent, |a, b| (site_dist(a, b), k), &mut rep);
    rep.sites = nt;
    (new, rep)
}

#[cfg(test)]
#[path = "../tests/model_kl120_motif.rs"]
mod tests;
