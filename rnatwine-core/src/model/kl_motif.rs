//! A six-base-pair kissing-loop motif (PDB 7PTQ) on the centre-of-mass footing: 20
//! coarse sites, the all-pairs cage templates built from them, and the scoring
//! references a motif-templated case carries. It is the default entry of
//! [`crate::model::kl_library`], which selects by loop length; a loop classified as a
//! bKL is scored by [`crate::model::bkl_motif`] instead, under `kl_bkl_motif`.
//!
//! Every rest length here is a distance between oxDNA centre-of-mass sites, which is
//! what the physics consumes; the C1' coordinates are kept only as provenance.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, HashSet};

use crate::geom::Positions;
use crate::model::build::{Strand, TemplateEntry};
use crate::model::kissing_loop::{kl_geometry, KlEdge};

/// Base pairs in the motif loop.
pub const N_BP: usize = 6;
/// Loop sites: both halves of the six pairs.
pub const N_LOOP: usize = 12;
/// Loop sites plus the two terminal base pairs of each abutting stem.
pub const N_SITES: usize = 20;

/// Cage edges among the loop sites (all pairs of 12).
pub const N_LOOP_EDGES: usize = N_LOOP * (N_LOOP - 1) / 2;
/// Cage edges among all 20 sites.
pub const N_SITE_EDGES: usize = N_SITES * (N_SITES - 1) / 2;

/// Site order: `I1..I6` (strand I, 5'->3', pair index ascending), `J1..J6` (`Jk` pairs
/// `Ik`), then stem I closing pair (5'-strand site, 3'-strand site), stem I second pair,
/// stem J closing pair, stem J second pair. Stem I is the hairpin stem of strand I and
/// abuts rung 6; stem J abuts rung 1.
pub const STEM_I_CLOSING: (usize, usize) = (12, 13);
/// Stem I, one pair inward from the closing pair.
pub const STEM_I_SECOND: (usize, usize) = (14, 15);
/// Stem J closing pair, `(5' site, 3' site)`.
pub const STEM_J_CLOSING: (usize, usize) = (16, 17);
/// Stem J, one pair inward.
pub const STEM_J_SECOND: (usize, usize) = (18, 19);

/// C1' coordinates of the motif, nm, in its canonical frame.
///
/// Mean of the four 6-bp KLs of PDB 7PTQ chain C (4.08 A cryo-EM), Kabsch-superposed on
/// their 12 loop C1' (pairwise loop RMSD 0.28-0.46 A). Residues (PDB numbering, loop I /
/// loop J / stem I pairs / stem J pairs): 302-307 / 236-241 / (299,309),(298,310) /
/// (233,243),(232,244); 329-334 / 197-202 / (326,336),(325,337) / (194,204),(193,205);
/// 369-374 / 171-176 / (366,376),(365,377) / (168,178),(167,179); 402-407 / 138-143 /
/// (399,409),(398,410) / (135,145),(134,146). Frame: z = least-squares cylinder axis of
/// the 12 loop sites (radius 0.9048 nm), rung 1 -> rung 6; origin on the axis at the loop
/// centroid's height; x = rung 1 projected perpendicular to z.
pub const KL_MOTIF_C1_SITES_NM: [[f64; 3]; N_SITES] = [
    [-0.49236, -0.74589, -0.43745],
    [-0.04380, -0.90774, -0.18389],
    [0.44093, -0.80058, 0.03512],
    [0.78933, -0.44308, 0.26102],
    [0.90753, 0.04162, 0.49932],
    [0.75431, 0.49718, 0.73244],
    [0.51017, -0.74589, -0.74997],
    [0.82068, -0.39125, -0.51063],
    [0.88554, 0.10338, -0.27225],
    [0.70626, 0.56211, -0.03434],
    [0.30086, 0.85313, 0.20445],
    [-0.17936, 0.89470, 0.45618],
    [-0.82211, 0.14692, 1.07119],
    [-0.11230, 0.92823, 1.17264],
    [-0.68446, -0.27541, 1.39803],
    [-0.54540, 0.77011, 1.45219],
    [-0.82136, 0.14985, -1.08053],
    [-0.46452, -0.86031, -1.14788],
    [-0.53041, 0.45993, -1.43911],
    [-0.81913, -0.55630, -1.41938],
];

/// Radial scale of the C1' -> centre-of-mass footing map, about the helix axis.
///
/// Measured on 14 stems of >= 7 bp shared by 7PTQ and the same design's oxDNA export:
/// each export stem Kabsch-superposed on the deposited stem, per-site cylindrical offsets
/// averaged (both strand senses agree to 0.01). The mapped stems reproduce the export's
/// rung, both diagonals and the d = 1..5 intra distances to <= 0.017 nm.
pub const KL_MOTIF_COM_RADIAL_SCALE: f64 = 0.929_227;
/// Azimuthal offset of the footing map, radians, applied with the site's strand sense.
pub const KL_MOTIF_COM_AZIMUTH_RAD: f64 = -0.016_995;
/// Axial offset of the footing map along the site's own 5'->3' direction, nm.
pub const KL_MOTIF_COM_AXIAL_NM: f64 = 0.032_385;

/// Strand sense per site: +1 when the site's strand runs 5'->3' along +z.
pub const KL_MOTIF_SENSE: [f64; N_SITES] = [
    1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, 1.0, -1.0, 1.0, 1.0,
    -1.0, 1.0, -1.0,
];

/// Centre-of-mass coordinates of the motif, nm: [`KL_MOTIF_C1_SITES_NM`] through
/// [`com_from_c1`] in the motif frame. The working constant; all rest lengths come from here.
pub const KL_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES] = [
    [-0.46923, -0.68523, -0.40507],
    [-0.05503, -0.84268, -0.15151],
    [0.39702, -0.75078, 0.06750],
    [0.72636, -0.42413, 0.29340],
    [0.84384, 0.02434, 0.53170],
    [0.70868, 0.45001, 0.76482],
    [0.48577, -0.68494, -0.78235],
    [0.76867, -0.35055, -0.54301],
    [0.82112, 0.11003, -0.30463],
    [0.64730, 0.53341, -0.06672],
    [0.26605, 0.79739, 0.17207],
    [-0.18077, 0.82843, 0.42380],
    [-0.76614, 0.12352, 1.03881],
    [-0.08968, 0.86419, 1.20502],
    [-0.63158, -0.26669, 1.36565],
    [-0.49457, 0.72412, 1.48457],
    [-0.76075, 0.15220, -1.04815],
    [-0.41800, -0.80664, -1.18026],
    [-0.48554, 0.43569, -1.40673],
    [-0.75226, -0.52979, -1.45176],
];

/// The footing map: a C1' site in a helix frame (z axis through the origin) to the
/// centre-of-mass site of the same nucleotide.
///
/// `(r, phi, h) -> (scale * r, phi + sense * dphi, h + sense * dh)`; `sense` is +1 when
/// the site's strand runs 5'->3' along +z.
#[must_use]
pub fn com_from_c1(site: [f64; 3], sense: f64) -> [f64; 3] {
    let r = (site[0] * site[0] + site[1] * site[1]).sqrt();
    let phi = site[1].atan2(site[0]) + sense * KL_MOTIF_COM_AZIMUTH_RAD;
    let rn = KL_MOTIF_COM_RADIAL_SCALE * r;
    [rn * phi.cos(), rn * phi.sin(), site[2] + sense * KL_MOTIF_COM_AXIAL_NM]
}

// ─── the flank extension: six unpaired nucleotides between loop and stems ──────────
//
// Extracted from the same four 7PTQ chain C loops as the 20 baked sites, in the same
// frame (12-loop-site Kabsch mean, cylinder frame), by the same C1' -> centre-of-mass
// footing map; the flanks ride along on the loop superposition and are not fitted.

/// Unpaired flank nucleotides of the motif: 6 further sites, indices `20..26`.
pub const N_FLANK: usize = 6;
/// Loop, stem-terminal and flank sites together.
pub const N_SITES_EXT: usize = N_SITES + N_FLANK;

/// Strand I 5' flank sites, `(5' site, 3' site)`: the two unpaired nucleotides between
/// stem I's 5'-strand closing site and `I1`, in 5'->3' order.
pub const FLANK_I_5: (usize, usize) = (20, 21);
/// Strand I 3' flank site: the unpaired nucleotide between `I6` and stem I's 3'-strand
/// closing site.
pub const FLANK_I_3: usize = 22;
/// Strand J 5' flank sites, `(5' site, 3' site)`: between stem J's 5'-strand closing site
/// and `J6`, in 5'->3' order.
pub const FLANK_J_5: (usize, usize) = (23, 24);
/// Strand J 3' flank site: between `J1` and stem J's 3'-strand closing site.
pub const FLANK_J_3: usize = 25;

/// C1' coordinates of the six flank nucleotides, nm, in the frame of
/// [`KL_MOTIF_C1_SITES_NM`]. Residues (PDB 7PTQ chain C; I 5' flank / I 3' flank / J 5'
/// flank / J 3' flank per loop): 300,301 / 308 / 234,235 / 242; 327,328 / 335 / 195,196 /
/// 203; 367,368 / 375 / 169,170 / 177; 400,401 / 408 / 136,137 / 144.
pub const KL_MOTIF_FLANK_C1_SITES_NM: [[f64; 3]; N_FLANK] = [
    [-0.58936, -0.05252, 0.56235],
    [-0.63959, -0.20217, 0.04533],
    [0.37742, 0.81301, 0.94572],
    [-0.54391, 0.24018, -0.54102],
    [-0.53218, 0.43620, -0.01316],
    [0.03759, -0.92104, -0.94416],
];

/// Strand sense of the flank sites for the footing map: that of the loop strand each
/// belongs to (+1 for strand I, -1 for strand J), as [`KL_MOTIF_SENSE`] assigns the loop
/// and stem sites. Mapping each flank in its own stem's cylinder frame instead moves the
/// sites by 0.003-0.019 nm; the local-step sense moves the four 5' flanks by
/// `2 * KL_MOTIF_COM_AXIAL_NM` = 0.065 nm along z, inside the deposit's per-site error.
pub const KL_MOTIF_FLANK_SENSE: [f64; N_FLANK] = [1.0, 1.0, 1.0, -1.0, -1.0, -1.0];

/// Centre-of-mass coordinates of the flank sites, nm: [`KL_MOTIF_FLANK_C1_SITES_NM`]
/// through [`com_from_c1`] with [`KL_MOTIF_FLANK_SENSE`], rounded as the baked sites are
/// (the test `the_flank_sites_are_the_footing_map_of_their_c1_sites` holds the
/// difference under 1e-5 nm).
pub const KL_MOTIF_FLANK_COM_SITES_NM: [[f64; 3]; N_FLANK] = [
    [-0.54840, -0.03949, 0.59473],
    [-0.59743, -0.17773, 0.07771],
    [0.36349, 0.74941, 0.97810],
    [-0.50914, 0.21456, -0.57341],
    [-0.50134, 0.39687, -0.04554],
    [0.04946, -0.85514, -0.97655],
];

/// RMS displacement of each flank site across the four deposited loops after the loop
/// superposition, A (C1' footing). For scale: loop sites 0.13-0.29, stem-terminal sites
/// 0.48-1.52. The six-site flank block's pairwise RMSD between loops is 0.65-0.94 A
/// (loop block 0.28-0.46, stem-terminal block 1.17-2.07): not loop-tight, but tighter
/// than the stem sites already caged at `K_KL_PHYSICAL`, so the flanks are caged at the
/// same stiffness.
pub const KL_MOTIF_FLANK_SPREAD_ANG: [f64; N_FLANK] = [0.36, 0.62, 0.46, 0.42, 0.63, 0.35];

/// The covalent step from the second 5' flank nucleotide into the first loop nucleotide
/// on the centre-of-mass footing, nm: mean over the four loops of both halves (I:
/// 0.714, range 0.701-0.732; J: 0.716, range 0.683-0.754). Every other step through the
/// flanks is helical (0.507-0.562 nm; the same footing reads 0.516 for a loop step and
/// 0.523 for a stem step). It is why a motif-caged covalent step is rested on the motif
/// distance and why the covalent wall's upper limit sits above 0.72 nm.
pub const KL_MOTIF_FLANK_STEP_INTO_LOOP_NM: f64 = 0.715;

/// Centre-of-mass position of extended site `a` (`0..N_SITES` baked, `N_SITES..N_SITES_EXT`
/// flanks), nm.
#[must_use]
pub fn ext_site(a: usize) -> [f64; 3] {
    if a < N_SITES {
        KL_MOTIF_COM_SITES_NM[a]
    } else {
        KL_MOTIF_FLANK_COM_SITES_NM[a - N_SITES]
    }
}

/// Distance between two extended motif sites on the centre-of-mass footing, nm; equal to
/// [`site_dist`] for two baked sites. Plain arithmetic, as `site_dist`.
#[must_use]
pub fn site_dist_ext(a: usize, b: usize) -> f64 {
    let (p, q) = (ext_site(a), ext_site(b));
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Distance between two motif sites on the centre-of-mass footing, nm.
///
/// Plain arithmetic (no fused multiply-add), so the value is the same wherever it is computed.
#[must_use]
pub fn site_dist(a: usize, b: usize) -> f64 {
    let (p, q) = (KL_MOTIF_COM_SITES_NM[a], KL_MOTIF_COM_SITES_NM[b]);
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

/// The 66-entry all-pairs cage over the 12 loop sites.
///
/// Order fixes float summation: rungs, then per step the A and B diagonals (as the
/// other builders), then the remaining cross-half pairs by `(k, l)`, then intra-half
/// pairs by `(strand, d, k)` (as [`crate::model::kissing_loop::kl_template_intra`]).
/// [`crate::model::kissing_loop::split_template`] still finds exactly six rungs.
#[must_use]
pub fn loop_template() -> Vec<TemplateEntry> {
    loop_template_from(N_BP, site_dist)
}

/// [`loop_template`]'s entry order over any `n_bp`-pair loop whose distances `dist`
/// gives (motif site indices `0..2 * n_bp`); the other motifs share it.
///
/// `dist` is indexed as this module's [`loop_site`] numbers the sites, which is why the
/// site index is computed here with `n_bp` rather than taken from [`loop_site`].
#[must_use]
pub fn loop_template_from(n_bp: usize, dist: impl Fn(usize, usize) -> f64) -> Vec<TemplateEntry> {
    let site = |(tag, k): (Strand, usize)| match tag {
        Strand::I => k,
        Strand::J => n_bp + k,
    };
    let entry =
        |a: (Strand, usize), b: (Strand, usize)| TemplateEntry::new(a, b, dist(site(a), site(b)));
    let mut t = Vec::with_capacity(n_bp * (2 * n_bp - 1));
    for k in 0..n_bp {
        t.push(entry((Strand::I, k), (Strand::J, k)));
    }
    for k in 0..n_bp - 1 {
        t.push(entry((Strand::I, k), (Strand::J, k + 1)));
        t.push(entry((Strand::I, k + 1), (Strand::J, k)));
    }
    for k in 0..n_bp {
        for l in 0..n_bp {
            if k.abs_diff(l) >= 2 {
                t.push(entry((Strand::I, k), (Strand::J, l)));
            }
        }
    }
    for tag in [Strand::I, Strand::J] {
        for d in 1..n_bp {
            for k in 0..n_bp - d {
                t.push(entry((tag, k), (tag, k + d)));
            }
        }
    }
    debug_assert_eq!(t.len(), n_bp * (2 * n_bp - 1));
    t
}

/// The 12 loop sites as a coordinate set, in pair order `(Ik, Jk)`.
fn loop_positions() -> (Positions, Vec<(usize, usize)>) {
    let rows: Vec<[f64; 3]> = KL_MOTIF_COM_SITES_NM[..N_LOOP].to_vec();
    (Positions::from_rows(&rows), (0..N_BP).map(|k| (k, N_BP + k)).collect())
}

/// Cumulative twist profile of the motif under the formed test's own observable
/// ([`kl_geometry`]'s unsigned rung angle), degrees.
///
/// This is the reference a loop caged to the motif can actually reach; the profile
/// differs from the C1' one because the footing map tilts every rung by the same axial
/// offset, while the twist about the axis is unchanged.
#[must_use]
pub fn rung_angle_profile() -> [f64; N_BP] {
    let (pos, pairs) = loop_positions();
    let tw = kl_geometry(&pos, &pairs).twist_deg;
    let mut out = [0.0; N_BP];
    out.copy_from_slice(&tw);
    out
}

/// [`rung_angle_profile`] as the library's entry and the formed test consume it.
#[must_use]
pub fn twist_profile_deg() -> Vec<f64> {
    rung_angle_profile().to_vec()
}

/// Mean rung of the motif, nm - the formed-gap target on the motif path.
#[must_use]
pub fn rung_nm() -> f64 {
    (0..N_BP).map(|k| site_dist(k, N_BP + k)).sum::<f64>() / N_BP as f64
}

/// The 12 loop sites, centred, in the register term's row order (half I then half J).
#[must_use]
pub fn register_template() -> Vec<[f64; 3]> {
    centred(&KL_MOTIF_COM_SITES_NM[..N_LOOP])
}

/// `rows` with their centroid subtracted; the register and pose terms' template form.
#[must_use]
pub fn centred(rows: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let n = rows.len() as f64;
    let mut m = [0.0; 3];
    for r in rows {
        for d in 0..3 {
            m[d] += r[d] / n;
        }
    }
    rows.iter().map(|r| [r[0] - m[0], r[1] - m[1], r[2] - m[2]]).collect()
}

/// The closing base pair of each of the two stems an `n_bp` loop is welded to, as
/// nucleotide indices `(stem I 5', stem I 3', stem J 5', stem J 3')`; `None` where the
/// design has no such pair.
///
/// Found by sequence, never by distance: the 3' neighbour run of the loop's last I
/// nucleotide reaches stem I's 3'-strand site, whose partner must lie 5' of the loop;
/// likewise from the first J nucleotide for stem J. Any unpaired flank between loop and
/// stem is skipped, not caged. Shared by every motif of the library, which is why the
/// loop length is a parameter.
#[must_use]
pub fn stem_closing_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    max_gap: usize,
    n_bp: usize,
) -> [Option<usize>; 4] {
    let mut out = [None; 4];
    if kl_pairs.len() != n_bp || n_bp == 0 {
        return out;
    }
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }
    let kl_nt: HashSet<usize> = kl_pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    // Walk 3' from `from` to the first paired nucleotide outside the loop; its partner
    // must sit 5' of `before`, within the same gap, to be this loop's own stem.
    let closing = |from: usize, before: usize| -> Option<(usize, usize)> {
        for step in 1..=max_gap {
            let s3 = from + step;
            if kl_nt.contains(&s3) {
                return None;
            }
            if let Some(&s5) = partner.get(&s3) {
                let ok = !kl_nt.contains(&s5) && s5 < before && before - s5 <= max_gap;
                return ok.then_some((s5, s3));
            }
        }
        None
    };
    let i_last = kl_pairs[n_bp - 1].0;
    let i_first = kl_pairs[0].0;
    let j_first = kl_pairs[0].1;
    let j_last = kl_pairs[n_bp - 1].1;
    if let Some(c) = closing(i_last, i_first) {
        out[0] = Some(c.0);
        out[1] = Some(c.1);
    }
    if let Some(c) = closing(j_first, j_last) {
        out[2] = Some(c.0);
        out[3] = Some(c.1);
    }
    out
}

/// The two terminal base pairs of each stem a 6-bp loop is welded to, as nucleotide
/// indices in this motif's site order 12..20.
///
/// [`stem_closing_sites`] finds the closing pairs; the second pair is the one base-pair
/// step further out, taken only when the design actually pairs it.
#[must_use]
pub fn stem_terminal_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    max_gap: usize,
) -> [Option<usize>; N_SITES - N_LOOP] {
    let mut out = [None; N_SITES - N_LOOP];
    let closing = stem_closing_sites(pairs, kl_pairs, max_gap, N_BP);
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }
    let second = |(s5, s3): (usize, usize)| -> Option<(usize, usize)> {
        let p5 = s5.checked_sub(1)?;
        (partner.get(&(s3 + 1)) == Some(&p5)).then_some((p5, s3 + 1))
    };
    for (half, base) in [(0usize, 0usize), (2, 4)] {
        let (Some(s5), Some(s3)) = (closing[half], closing[half + 1]) else { continue };
        out[base] = Some(s5);
        out[base + 1] = Some(s3);
        if let Some(sc) = second((s5, s3)) {
            out[base + 2] = Some(sc.0);
            out[base + 3] = Some(sc.1);
        }
    }
    out
}

/// The flank nucleotides of a 6-bp loop, as nucleotide indices in motif site order
/// `20..26`; `None` where the design does not have the motif's flank on that side.
///
/// By sequence, never by distance, and only in the motif's own context: a 5' flank pair
/// is taken when the stem's 5'-strand closing site (`stems`, from
/// [`stem_terminal_sites`]) sits exactly three nucleotides 5' of the loop's first
/// nucleotide with both nucleotides between unpaired; a 3' flank when the 3'-strand
/// closing site sits exactly two nucleotides 3' of the loop's last with the one between
/// unpaired. A loop with no stem found on a side, or with another number of unpaired
/// nucleotides there, gets no flank sites on that side: the motif geometry describes
/// the deposited `((..[[[[[[.))` context and nothing else.
#[must_use]
pub fn flank_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    stems: &[Option<usize>; N_SITES - N_LOOP],
) -> [Option<usize>; N_FLANK] {
    let mut out = [None; N_FLANK];
    if kl_pairs.len() != N_BP {
        return out;
    }
    let paired: HashSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let free = |n: usize| !paired.contains(&n);
    // (stem 5'-strand closing site, loop 5' end) -> the two flank nucleotides.
    let five = |s5: Option<usize>, first: usize| -> Option<(usize, usize)> {
        let s5 = s5?;
        (s5 + 3 == first && free(s5 + 1) && free(s5 + 2)).then_some((s5 + 1, s5 + 2))
    };
    // (stem 3'-strand closing site, loop 3' end) -> the flank nucleotide.
    let three = |s3: Option<usize>, last: usize| -> Option<usize> {
        let s3 = s3?;
        (last + 2 == s3 && free(last + 1)).then_some(last + 1)
    };
    let (i_first, i_last) = (kl_pairs[0].0, kl_pairs[N_BP - 1].0);
    let (j_first, j_last) = (kl_pairs[0].1, kl_pairs[N_BP - 1].1);
    if let Some((a, b)) = five(stems[0], i_first) {
        out[FLANK_I_5.0 - N_SITES] = Some(a);
        out[FLANK_I_5.1 - N_SITES] = Some(b);
    }
    out[FLANK_I_3 - N_SITES] = three(stems[1], i_last);
    if let Some((a, b)) = five(stems[4], j_last) {
        out[FLANK_J_5.0 - N_SITES] = Some(a);
        out[FLANK_J_5.1 - N_SITES] = Some(b);
    }
    out[FLANK_J_3 - N_SITES] = three(stems[5], j_first);
    out
}

/// What the flank cage did for one loop.
#[derive(Debug, Clone, PartialEq)]
pub struct FlankCageReport {
    /// The loop's assignment key.
    pub key: String,
    /// Which motif supplied the rests: `"KL"` or `"bKL"`.
    pub motif: &'static str,
    /// Flank sites found and caged (0..=6 for a KL, 0..=3 for a bKL).
    pub n_flank_sites: usize,
    /// Cage edges appended for this loop (every pair touching a flank site).
    pub n_edges: usize,
    /// Covalent steps between two motif sites whose backbone edge was rested on the motif
    /// distance, `(u, v, rest_nm)`; they carry no second edge.
    pub covalent_rested: Vec<(usize, usize, f64)>,
    /// Bending triples whose three nucleotides are all motif sites and whose rest angle
    /// was set to the motif's, `(a, b, c)`.
    pub bends_rested: Vec<(usize, usize, usize)>,
    /// Extended site -> nucleotide, as the cage saw it (`None` for a site the design lacks).
    pub sites: Vec<Option<usize>>,
    /// Why nothing was caged, when nothing was.
    pub skipped: Option<String>,
}

/// Rest angle of the bending triple over extended motif sites `(a, b, c)`, radians, from
/// the motif's centre-of-mass geometry `site(k)`, in the bend term's convention: the
/// turning angle between the legs `b - a` and `c - b` (zero for a straight chain), as
/// `ElasticModel::new` measures it on `pos0`.
#[must_use]
pub fn motif_angle(site: impl Fn(usize) -> [f64; 3], a: usize, b: usize, c: usize) -> f64 {
    let (p, q, r) = (site(a), site(b), site(c));
    let u = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    let v = [r[0] - q[0], r[1] - q[1], r[2] - q[2]];
    let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    ((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (nu * nv)).clamp(-1.0, 1.0).acos()
}

/// Every cage edge over the extended sites that the loop and weld cages did not
/// append, for one loop: all pairs that touch a flank site; and the covalent steps
/// between two motif sites, which those cages skipped, returned in `covalent_rested`.
///
/// `have` is the model's normalised edge set; `covalent` its backbone-class edges. A
/// pair in `covalent` gets no cage edge; the caller rests its backbone edge on the motif
/// distance instead: one edge per pair, one rest per member, the deposit's. Any other
/// pair already in `have` is skipped. `k` is the closing-restraint stiffness.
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
        motif: "KL",
        n_flank_sites: 0,
        n_edges: 0,
        covalent_rested: Vec::new(),
        bends_rested: Vec::new(),
        sites: Vec::new(),
        skipped: None,
    };
    if kl_pairs.len() != N_BP {
        rep.skipped = Some(format!(
            "loop has {} pairs, not {N_BP}; the motif's flanks assume a full loop",
            kl_pairs.len()
        ));
        return (Vec::new(), rep);
    }
    let stems = stem_terminal_sites(pairs, kl_pairs, max_gap);
    let flanks = flank_sites(pairs, kl_pairs, &stems);
    rep.n_flank_sites = flanks.iter().filter(|f| f.is_some()).count();
    let mut nt: Vec<Option<usize>> = Vec::with_capacity(N_SITES_EXT);
    nt.extend(kl_pairs.iter().map(|&(a, _)| Some(a)));
    nt.extend(kl_pairs.iter().map(|&(_, b)| Some(b)));
    nt.extend(stems.iter().copied());
    nt.extend(flanks.iter().copied());
    let new =
        ext_cage_edges(&nt, N_SITES, have, covalent, |a, b| (site_dist_ext(a, b), k), &mut rep);
    rep.sites = nt;
    if new.is_empty() && rep.n_flank_sites == 0 {
        rep.skipped = Some("no flank nucleotide in the motif's context on either side".into());
    }
    (new, rep)
}

/// The all-pairs walk shared by the KL and bKL flank cages: over the extended site ->
/// nucleotide map `nt` (sites `n_baked..` are flanks), every pair touching a flank site
/// that is not yet on the model becomes a cage edge, and every covalent pair (a backbone
/// step between two motif sites) is recorded in `rep.covalent_rested` with the motif
/// distance for the caller to rest the backbone edge on — no cage edge is laid over it, so
/// every pair keeps exactly one edge. A pair of two baked sites that is neither is the loop
/// or weld cage's business — present, or withheld by the phase gate — and is left alone.
/// `rest_k` gives each site pair's rest and stiffness.
pub(crate) fn ext_cage_edges(
    nt: &[Option<usize>],
    n_baked: usize,
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    rest_k: impl Fn(usize, usize) -> (f64, f64),
    rep: &mut FlankCageReport,
) -> Vec<KlEdge> {
    let mut new: Vec<KlEdge> = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for a in 0..nt.len() {
        for b in a + 1..nt.len() {
            let (Some(u), Some(v)) = (nt[a], nt[b]) else { continue };
            if u == v {
                continue;
            }
            let key = (u.min(v), u.max(v));
            let is_covalent = covalent.contains(&key);
            if b < n_baked && !is_covalent {
                continue;
            }
            if !seen.insert(key) {
                continue;
            }
            let (rest_nm, k) = rest_k(a, b);
            if is_covalent {
                // One edge per pair: the backbone edge is rested on the motif distance
                // by the caller, and no cage edge is laid over it.
                rep.covalent_rested.push((u, v, rest_nm));
                continue;
            }
            if have.contains(&key) {
                continue;
            }
            new.push(KlEdge { u, v, rest_nm, k });
        }
    }
    rep.n_edges = new.len();
    new
}

/// What the weld cage did for one loop.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WeldCageReport {
    /// The loop's assignment key.
    pub key: String,
    /// Which motif supplied the rests: `"KL"` or `"bKL"`.
    pub motif: &'static str,
    /// Stem I terminal pairs caged (0, 1 or 2); the hairpin stem B for a bKL.
    pub n_stem_pairs_i: usize,
    /// Stem J terminal pairs caged (0, 1 or 2); the coaxial helix C3 for a bKL.
    pub n_stem_pairs_j: usize,
    /// Branch helix (C5) terminal pairs caged at `K_BKL_BRANCH`; always 0 for a KL.
    pub n_branch_pairs: usize,
    /// Edges appended for this loop.
    pub n_edges: usize,
    /// Why nothing was caged, when nothing was.
    pub skipped: Option<String>,
}

/// Every edge of the 20-site cage that involves a stem site, for one loop.
///
/// Loop-to-loop edges are the loop template's and are not repeated. Edges already on
/// the model (`have`, normalised `(min, max)`) are skipped, so a stem's own base pair
/// and stack edges keep their built rests. Rest lengths are motif distances; `k` is the
/// closing-restraint stiffness.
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
        motif: "KL",
        n_stem_pairs_i: 0,
        n_stem_pairs_j: 0,
        n_branch_pairs: 0,
        n_edges: 0,
        skipped: None,
    };
    if kl_pairs.len() != N_BP {
        rep.skipped = Some(format!(
            "loop has {} pairs, not {N_BP}; the motif's welds assume a full loop",
            kl_pairs.len()
        ));
        return (Vec::new(), rep);
    }
    let stems = stem_terminal_sites(pairs, kl_pairs, max_gap);
    rep.n_stem_pairs_i = stems[..4].iter().filter(|s| s.is_some()).count() / 2;
    rep.n_stem_pairs_j = stems[4..].iter().filter(|s| s.is_some()).count() / 2;
    // Motif site -> nucleotide, for the 12 loop sites and whichever stem sites exist.
    let mut nt: Vec<Option<usize>> = Vec::with_capacity(N_SITES);
    nt.extend(kl_pairs.iter().map(|&(a, _)| Some(a)));
    nt.extend(kl_pairs.iter().map(|&(_, b)| Some(b)));
    nt.extend(stems.iter().copied());
    if nt[N_LOOP..].iter().all(Option::is_none) {
        rep.skipped = Some("no stem terminal pair found on either side".to_string());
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
    (new, rep)
}

/// Scoring references a motif-templated case carries; `None` on every other path.
///
/// The top-level fields are the default entry's and score every loop not in `loops`; a
/// loop the library gives another entry, or one classified as a bKL under
/// `kl_bkl_motif`, carries its own set there.
#[derive(Debug, Clone, PartialEq)]
pub struct KlMotifRefs {
    /// [`rung_angle_profile`] - the formed test's twist reference.
    pub twist_profile_deg: Vec<f64>,
    /// [`rung_nm`] - the formed-gap target.
    pub rung_nm: f64,
    /// [`register_template`] - the register and pose terms' Kabsch template.
    pub register_template: Vec<[f64; 3]>,
    /// Per loop key, the references of whichever motif scores that loop, for every loop
    /// the default entry does not: a branched loop, or one whose length selects another
    /// entry of [`crate::model::kl_library`].
    pub loops: BTreeMap<String, MotifRefs>,
    /// Per restrained loop, what the weld cage did; empty unless `kl_weld_motif`.
    pub welds: Vec<WeldCageReport>,
    /// Per restrained loop, what the flank cage did; empty unless `kl_flank_motif` (and
    /// `kl_weld_motif`, which it extends).
    pub flanks: Vec<FlankCageReport>,
}

/// One motif's scoring references for one loop.
#[derive(Debug, Clone, PartialEq)]
pub struct MotifRefs {
    /// `"KL motif"` or `"bKL motif"`.
    pub source: &'static str,
    /// Formed-test twist reference, degrees, from the loop's first pair.
    pub twist_profile_deg: Vec<f64>,
    /// Formed-gap target, nm.
    pub rung_nm: f64,
    /// The register and pose terms' Kabsch template, in the loop's row order.
    pub register_template: Vec<[f64; 3]>,
    /// Which of the loop's halves is the hairpin (bKL only; `None` for the KL motif).
    pub hairpin: Option<Strand>,
}

/// Borrowed view of the references that score one loop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LoopRefs<'a> {
    /// `"KL motif"` or `"bKL motif"`.
    pub source: &'static str,
    /// Formed-test twist reference, degrees.
    pub twist_profile_deg: &'a [f64],
    /// Formed-gap target, nm.
    pub rung_nm: f64,
    /// Kabsch template rows.
    pub register_template: &'a [[f64; 3]],
}

impl KlMotifRefs {
    /// The default entry's references, with no per-loop sets and no weld reports yet.
    #[must_use]
    pub fn new() -> Self {
        Self {
            twist_profile_deg: rung_angle_profile().to_vec(),
            rung_nm: rung_nm(),
            register_template: register_template(),
            loops: BTreeMap::new(),
            welds: Vec::new(),
            flanks: Vec::new(),
        }
    }

    /// The references that score loop `key`: its own set when it has one, else the
    /// default entry's.
    #[must_use]
    pub fn for_loop(&self, key: &str) -> LoopRefs<'_> {
        match self.loops.get(key) {
            Some(b) => LoopRefs {
                source: b.source,
                twist_profile_deg: &b.twist_profile_deg,
                rung_nm: b.rung_nm,
                register_template: &b.register_template,
            },
            None => LoopRefs {
                source: "KL motif",
                twist_profile_deg: &self.twist_profile_deg,
                rung_nm: self.rung_nm,
                register_template: &self.register_template,
            },
        }
    }
}

impl Default for KlMotifRefs {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
#[path = "../tests/model_kl_motif.rs"]
mod tests;
