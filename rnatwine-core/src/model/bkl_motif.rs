//! The deposited branched kissing-loop motif (PDB 8TVZ) on the centre-of-mass footing:
//! 24 coarse sites, the all-pairs cages built from them, and the scoring references a
//! loop classified as a bKL carries under `kl_bkl_motif`. A bKL's J half is a bulge in a
//! helix that is kinked at the bulge: the helix 3' of it (C3) is coaxial with the loop, the
//! helix 5' of it (C5) leaves at 118 degrees and is caged at [`K_BKL_BRANCH`], not `k_kl`.
//!
//! Every rest length is a distance between oxDNA centre-of-mass sites; C1' is provenance.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, HashSet};

use crate::error::{Error, Result};
use crate::geom::Positions;
use crate::io::pyfurnace_pk::{self as pk, HalfContext, KissingLoop};
use crate::model::build::{Strand, TemplateEntry};
use crate::model::kissing_loop::{kl_geometry, KlEdge};
use crate::model::kl_motif::{self, MotifRefs, WeldCageReport, N_BP, N_LOOP};

/// Loop sites plus the two terminal base pairs of each of the three abutting helices.
pub const N_SITES: usize = 24;
/// Cage edges among the loop sites (all pairs of 12).
pub const N_LOOP_EDGES: usize = N_LOOP * (N_LOOP - 1) / 2;
/// Cage edges among all 24 sites.
pub const N_SITE_EDGES: usize = N_SITES * (N_SITES - 1) / 2;

/// Site order: `I1..I6` (hairpin-loop strand, 5'->3', rung 1 -> rung 6), `J1..J6` (bulge
/// strand, `Jk` pairs `Ik`), then the hairpin stem B closing pair `(5' site, 3' site)`,
/// B second pair, C5 closing pair `(bulge-strand site, opposite-strand site)`, C5 second
/// pair, C3 closing pair `(bulge-strand site, opposite-strand site)`, C3 second pair.
/// B abuts rung 6 through I6 and one unpaired nucleotide; C5's closing pair abuts J6
/// directly; C3's abuts J1 through one unpaired nucleotide.
pub const B_CLOSING: (usize, usize) = (12, 13);
/// Hairpin stem B, one pair inward from the closing pair.
pub const B_SECOND: (usize, usize) = (14, 15);
/// C5 (the helix 5' of the bulge; the branch) closing pair, `(bulge strand, opposite strand)`.
pub const C5_CLOSING: (usize, usize) = (16, 17);
/// C5, one pair inward.
pub const C5_SECOND: (usize, usize) = (18, 19);
/// C3 (the helix 3' of the bulge; coaxial with the loop) closing pair.
pub const C3_CLOSING: (usize, usize) = (20, 21);
/// C3, one pair inward.
pub const C3_SECOND: (usize, usize) = (22, 23);
/// The four C5 sites: every cage edge touching one is a branch edge at [`K_BKL_BRANCH`].
pub const C5_SITES: std::ops::Range<usize> = 16..20;

/// Site labels, in site order.
pub const LABELS: [&str; N_SITES] = [
    "I1", "I2", "I3", "I4", "I5", "I6", "J1", "J2", "J3", "J4", "J5", "J6", "B1_5", "B1_3", "B2_5",
    "B2_3", "C5_1_b", "C5_1_o", "C5_2_b", "C5_2_o", "C3_1_b", "C3_1_o", "C3_2_b", "C3_2_o",
];

/// C1' coordinates of the motif, nm, in its canonical frame.
///
/// Mean of the two bKLs of PDB 8TVZ chain C (5.94 A cryo-EM), Kabsch-superposed on their
/// 12 loop C1' (loop RMSD between instances 0.44 A; B block 0.55 A, C3 block 1.66 A, C5
/// block 2.44 A). Residues (PDB numbering; loop I / loop J / B pairs / C5 pairs / C3 pairs):
/// 131-136 / 60-55 / (128,138),(127,139) / (54,39),(53,40) / (62,38),(63,37);
/// 315-320 / 239-234 / (312,322),(311,323) / (233,218),(232,219) / (241,217),(242,216).
/// The opposite strand is continuous across the bulge (38->39, 217->218). Frame: z =
/// least-squares cylinder axis of the 12 loop sites (radius 0.820 nm), rung 1 -> rung 6;
/// origin on the axis at the loop centroid's height; x = rung 1 projected perpendicular
/// to z.
pub const BKL_MOTIF_C1_SITES_NM: [[f64; 3]; N_SITES] = [
    [-0.52439, -0.62539, -0.67661],
    [-0.08687, -0.82642, -0.37160],
    [0.36688, -0.73968, -0.07806],
    [0.67523, -0.42006, 0.22298],
    [0.83073, 0.03525, 0.54636],
    [0.69637, 0.42854, 0.85570],
    [0.52357, -0.62539, -0.77392],
    [0.77762, -0.25862, -0.49643],
    [0.80676, 0.18463, -0.21502],
    [0.56347, 0.59797, 0.05292],
    [0.14866, 0.80393, 0.32219],
    [-0.25940, 0.77453, 0.61150],
    [-0.73858, 0.00924, 0.96139],
    [-0.14700, 0.77441, 1.28681],
    [-0.70981, -0.41853, 1.28002],
    [-0.62118, 0.58178, 1.50153],
    [-0.96621, 0.63119, 0.11022],
    [-0.74604, -0.02948, -0.67095],
    [-1.14723, 1.13507, -0.07110],
    [-1.19370, 0.15165, -0.40550],
    [-0.30444, -0.84315, -1.35278],
    [-0.60269, 0.13810, -1.34680],
    [-0.57126, -0.58668, -1.71303],
    [-0.36275, 0.42776, -1.68335],
];

/// Strand sense per site: +1 when the site's strand runs 5'->3' along +z of the helix
/// frame the footing map was applied in (the loop's for loop sites, each abutting helix's
/// own for its terminal sites).
pub const BKL_MOTIF_SENSE: [f64; N_SITES] = [
    1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, 1.0, -1.0, 1.0, -1.0,
    1.0, -1.0, 1.0, 1.0, -1.0, 1.0, -1.0,
];

/// Centre-of-mass coordinates of the motif, nm. The working constant; all rest lengths
/// come from here.
///
/// [`BKL_MOTIF_C1_SITES_NM`] through the KL motif's footing map
/// ([`kl_motif::com_from_c1`], measured on 7PTQ stems), applied per instance before
/// averaging: loop sites in the loop's cylinder frame, each helix's terminal sites in that
/// helix's own cylinder frame (6-pair fit for B and C3, 5-pair fit for C5). The map is not
/// reproducible from the frame constants here, so the mapped sites are baked rather than derived.
pub const BKL_MOTIF_COM_SITES_NM: [[f64; 3]; N_SITES] = [
    [-0.49700, -0.57280, -0.64431],
    [-0.09368, -0.76644, -0.33932],
    [0.32926, -0.69297, -0.04577],
    [0.62079, -0.40084, 0.25531],
    [0.77245, 0.01978, 0.57877],
    [0.65382, 0.38736, 0.88817],
    [0.49635, -0.57301, -0.80640],
    [0.72660, -0.22820, -0.52885],
    [0.74670, 0.18412, -0.24739],
    [0.51413, 0.56437, 0.02065],
    [0.12549, 0.74921, 0.28997],
    [-0.25317, 0.71553, 0.57926],
    [-0.67417, -0.01479, 0.94451],
    [-0.12697, 0.72476, 1.33109],
    [-0.64360, -0.40842, 1.25870],
    [-0.57478, 0.55499, 1.54790],
    [-0.91703, 0.62331, 0.08962],
    [-0.75730, 0.02730, -0.67308],
    [-1.10657, 1.10246, -0.09813],
    [-1.19314, 0.19745, -0.43705],
    [-0.25998, -0.80867, -1.39009],
    [-0.54609, 0.13612, -1.31200],
    [-0.51212, -0.57789, -1.74474],
    [-0.31718, 0.39887, -1.64362],
];

/// Unpaired flank nucleotides of the branched motif: 4, indices `24..28` in the extended
/// site numbering (`fI_5a`, `fI_5b`, `fI_3`, `fJ_3`). The bulge half has no 5' flank: the
/// C5 closing pair abuts `J6` directly.
pub const N_FLANK: usize = 4;
/// Baked sites and flank sites together.
pub const N_SITES_EXT: usize = N_SITES + N_FLANK;
/// The first 5' flank of the hairpin half (two nucleotides 5' of `I1`). NOT caged: the two
/// deposited instances place it 4.6 A apart after the loop superposition (the C5 block,
/// the loosest part already caged, differs by 2.4 A), with a `fI_5a -> fI_5b` step of
/// 0.37 nm in one instance and 0.69 nm in the other, so one of the two models is wrong
/// there. `kl_release_flank` keeps governing it.
pub const FLANK_I_5A: usize = 24;
/// The second 5' flank of the hairpin half (the nucleotide 5' of `I1`); caged at `k_kl`
/// (instances 1.26 A apart, inside the C3 block's 1.66 A).
pub const FLANK_I_5B: usize = 25;
/// The 3' flank of the hairpin half (between `I6` and stem B's 3'-strand closing site);
/// caged at `k_kl` (0.79 A, comparable to the B block's 0.55 A).
pub const FLANK_I_3: usize = 26;
/// The 3' flank of the bulge half (between `J1` and C3's bulge-strand closing site);
/// caged at [`K_BKL_FLANK_J3`] (2.02 A, between the C3 and C5 blocks).
pub const FLANK_J_3: usize = 27;

/// Displacement of `fJ_3` between the two deposited instances, A; see [`K_BKL_FLANK_J3`].
pub const BKL_MOTIF_FJ3_SPREAD_ANG: f64 = 2.02;

/// Stiffness of every cage edge that touches `fJ_3`, pN/nm:
/// `K_KL_PHYSICAL * (loop spread / fJ_3 spread)^2 = 3.0e4 * (0.44 / 2.02)^2 = 1423.4`,
/// by the same inverse-variance rule as [`K_BKL_BRANCH`]; an edge touching both `fJ_3`
/// and a C5 site takes the softer [`K_BKL_BRANCH`]. Off-round on purpose, as that one.
pub const K_BKL_FLANK_J3: f64 = 1423.4;

/// Centre-of-mass coordinates of the four unpaired flank nucleotides, nm, in the motif
/// frame: two 5' of I1, one 3' of I6, one 3' of J1 (8TVZ 129, 130, 137, 61 / 313, 314,
/// 321, 240), footed with the loop-strand sense like the 24 baked sites. Extended sites
/// [`FLANK_I_5A`]..[`FLANK_J_3`]; [`FLANK_I_5A`] is not a cage site.
pub const BKL_MOTIF_FLANK_COM_NM: [[f64; 3]; N_FLANK] = [
    [-0.62338, 0.00738, 0.35572],
    [-0.67612, -0.06053, -0.11708],
    [0.33889, 0.65607, 1.12941],
    [0.09358, -0.69544, -1.06201],
];

/// Signed twist about the loop axis, degrees, identical on both footings; the rung-angle
/// profile the formed test uses is [`rung_angle_profile`], read off the COM sites.
pub const BKL_MOTIF_TWIST_AXIS_DEG: [f64; N_BP] = [0.00, 33.28, 64.56, 96.32, 131.58, 160.12];

/// Angle of the C5 axis to the loop axis, degrees (instances 117.7 and 117.9). What the
/// C5 cage edges lock, through distances.
pub const BKL_MOTIF_ANGLE_C5_VS_LOOP_DEG: f64 = 117.79;
/// Angle of the C5 axis to the C3 axis, degrees (180 would be a continuous helix).
pub const BKL_MOTIF_ANGLE_C5_VS_C3_DEG: f64 = 69.05;

/// RMS displacement between the two 8TVZ instances after the loop superposition, A: the
/// 12 loop sites, and the four C5 sites.
pub const BKL_MOTIF_LOOP_SPREAD_ANG: f64 = 0.44;
/// C5 block spread, A; see [`BKL_MOTIF_LOOP_SPREAD_ANG`].
pub const BKL_MOTIF_C5_SPREAD_ANG: f64 = 2.44;

/// Stiffness of every cage edge that touches a C5 site, pN/nm.
///
/// `K_KL_PHYSICAL * (loop spread / C5 spread)^2 = 3.0e4 * (0.44 / 2.44)^2 = 975.5`: a
/// harmonic restraint's stiffness scales as the inverse variance of what it restrains,
/// and the C5 block is the one part of the motif the two deposited instances disagree
/// on (2.4 A between them, against 0.44 A on the loop). The 78 branch edges act together,
/// so the branch angle is held, but a C5 helix that the rest of the design pulls elsewhere
/// moves at a cost 30 times smaller than a loop site's. Off-round on purpose: no stiffness
/// selector's match window (`K_STACK`, `K_DIAGONAL_BEND`, `K_KL_PHYSICAL`) reaches it.
pub const K_BKL_BRANCH: f64 = 975.5;

/// Distance between two motif sites on the centre-of-mass footing, nm.
///
/// Plain arithmetic (no fused multiply-add), so the value is the same wherever it is computed.
#[must_use]
pub fn site_dist(a: usize, b: usize) -> f64 {
    let (p, q) = (BKL_MOTIF_COM_SITES_NM[a], BKL_MOTIF_COM_SITES_NM[b]);
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Centre-of-mass position of extended site `a`, nm.
#[must_use]
pub fn ext_site(a: usize) -> [f64; 3] {
    if a < N_SITES {
        BKL_MOTIF_COM_SITES_NM[a]
    } else {
        BKL_MOTIF_FLANK_COM_NM[a - N_SITES]
    }
}

/// Distance between two extended motif sites on the centre-of-mass footing, nm; equal to
/// [`site_dist`] for two baked sites.
#[must_use]
pub fn site_dist_ext(a: usize, b: usize) -> f64 {
    let (p, q) = (ext_site(a), ext_site(b));
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Whether a cage edge between two motif sites is a branch edge (touches C5).
#[inline]
#[must_use]
pub fn is_branch_edge(a: usize, b: usize) -> bool {
    C5_SITES.contains(&a) || C5_SITES.contains(&b)
}

/// The template site a motif loop site maps to when the hairpin half is `hairpin`.
///
/// The motif's I strand is the hairpin strand. When the design's forward half is the
/// hairpin (`Strand::I`), motif `Ik` is template `(I, k)`; when the reverse half is
/// (`Strand::J`), the loop is read from the other end: motif `Ik` is template
/// `(J, N_BP - 1 - k)` and `Jk` is `(I, N_BP - 1 - k)`.
#[inline]
#[must_use]
pub fn oriented(site: usize, hairpin: Strand) -> (Strand, usize) {
    let (strand, k) = if site < N_BP { (Strand::I, site) } else { (Strand::J, site - N_BP) };
    match hairpin {
        Strand::I => (strand, k),
        Strand::J => {
            let flipped = if strand == Strand::I { Strand::J } else { Strand::I };
            (flipped, N_BP - 1 - k)
        }
    }
}

/// The 66-entry all-pairs cage over the 12 loop sites, in the KL motif's entry order,
/// for a loop whose hairpin half is `hairpin`.
#[must_use]
pub fn loop_template(hairpin: Strand) -> Vec<TemplateEntry> {
    let t = kl_motif::loop_template_from(N_BP, site_dist);
    match hairpin {
        Strand::I => t,
        Strand::J => t
            .into_iter()
            .map(|e| TemplateEntry {
                a: oriented(kl_motif::loop_site(e.a.0, e.a.1), Strand::J),
                b: oriented(kl_motif::loop_site(e.b.0, e.b.1), Strand::J),
                ..e
            })
            .collect(),
    }
}

/// Motif loop site of template site `(strand, k)` for a loop whose hairpin half is `hairpin`.
#[inline]
#[must_use]
pub fn motif_site(strand: Strand, k: usize, hairpin: Strand) -> usize {
    match hairpin {
        Strand::I => kl_motif::loop_site(strand, k),
        Strand::J => {
            let flipped = if strand == Strand::I { Strand::J } else { Strand::I };
            kl_motif::loop_site(flipped, N_BP - 1 - k)
        }
    }
}

/// The loop's pair list in motif site indices, in the design's pair order, for a loop
/// whose hairpin half is `hairpin`: `(I-side site, J-side site)` per design pair `k`.
fn oriented_pairs(hairpin: Strand) -> Vec<(usize, usize)> {
    (0..N_BP)
        .map(|k| (motif_site(Strand::I, k, hairpin), motif_site(Strand::J, k, hairpin)))
        .collect()
}

/// Cumulative twist profile of the motif under the formed test's own observable
/// ([`kl_geometry`]'s unsigned rung angle from the design's first pair), degrees, for a
/// loop whose hairpin half is `hairpin`.
#[must_use]
pub fn rung_angle_profile(hairpin: Strand) -> [f64; N_BP] {
    let pos = Positions::from_rows(&BKL_MOTIF_COM_SITES_NM[..N_LOOP]);
    let tw = kl_geometry(&pos, &oriented_pairs(hairpin)).twist_deg;
    let mut out = [0.0; N_BP];
    out.copy_from_slice(&tw);
    out
}

/// Mean rung of the motif, nm - the formed-gap target for a bKL.
#[must_use]
pub fn rung_nm() -> f64 {
    (0..N_BP).map(|k| site_dist(k, N_BP + k)).sum::<f64>() / N_BP as f64
}

/// The 12 loop sites, centred, in the register term's row order (the design's forward
/// half then its reverse half), for a loop whose hairpin half is `hairpin`.
#[must_use]
pub fn register_template(hairpin: Strand) -> Vec<[f64; 3]> {
    let op = oriented_pairs(hairpin);
    let rows: Vec<[f64; 3]> = op
        .iter()
        .map(|p| BKL_MOTIF_COM_SITES_NM[p.0])
        .chain(op.iter().map(|p| BKL_MOTIF_COM_SITES_NM[p.1]))
        .collect();
    kl_motif::centred(&rows)
}

/// The nucleotides of a bKL's 12 non-loop motif sites, in motif site order 12..24, or why
/// the roles cannot be assigned.
///
/// Found by sequence, never by distance. The hairpin stem B is the KL motif's stem I
/// rule: walk 3' from I6 to the first paired nucleotide, whose partner must lie 5' of I1
/// within the same gap. C5 is the first paired nucleotide 5' of J6, C3 the first paired
/// nucleotide 3' of J1, each within `max_gap` unpaired; their partners must be consecutive
/// on the opposite strand (C3's partner + 1 == C5's partner), which is what makes the J
/// half a bulge in one helix rather than a loop between two. Second pairs are taken when
/// present and left `None` when the helix is one pair long.
///
/// # Errors
/// A `String` naming the missing or inconsistent piece; the caller records it and falls
/// back to the KL motif.
pub fn terminal_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    hairpin: Strand,
    max_gap: usize,
) -> std::result::Result<[Option<usize>; N_SITES - N_LOOP], String> {
    if kl_pairs.len() != N_BP {
        return Err(format!("loop has {} pairs, not {N_BP}", kl_pairs.len()));
    }
    let nt = loop_nucleotides(kl_pairs, hairpin);
    let (i1, i6, j1, j6) = (nt[0], nt[N_BP - 1], nt[N_BP], nt[N_LOOP - 1]);
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }
    let kl_nt: HashSet<usize> = kl_pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    // First paired nucleotide outside the loop, walking `dir` from `from` past at most
    // `max_gap` unpaired ones, with its partner.
    let reach = |from: usize, dir: isize| -> Option<(usize, usize)> {
        let mut k = from;
        for _ in 0..max_gap.max(1) {
            k = k.checked_add_signed(dir)?;
            if kl_nt.contains(&k) {
                return None;
            }
            if let Some(&p) = partner.get(&k) {
                return (!kl_nt.contains(&p)).then_some((k, p));
            }
        }
        None
    };
    let paired = |a: usize, b: usize| partner.get(&a) == Some(&b);
    let mut out = [None; N_SITES - N_LOOP];

    // B: the hairpin's closing pair, 3' of I6 and 5' of I1.
    let (b3, b5) = reach(i6, 1).ok_or_else(|| {
        format!("no paired nucleotide within {max_gap} nt 3' of the hairpin half (I6 = {i6})")
    })?;
    if b5 >= i1 || i1 - b5 > max_gap {
        return Err(format!(
            "the pair 3' of the hairpin half ({b3},{b5}) does not close a hairpin around it \
             (partner {b5} is not just 5' of I1 = {i1})"
        ));
    }
    out[0] = Some(b5);
    out[1] = Some(b3);
    if let Some(p5) = b5.checked_sub(1) {
        if paired(p5, b3 + 1) {
            out[2] = Some(p5);
            out[3] = Some(b3 + 1);
        }
    }

    // C5: directly 5' of J6 on the bulge strand; C3: 3' of J1.
    let (c5b, c5o) = reach(j6, -1).ok_or_else(|| {
        format!("no paired nucleotide within {max_gap} nt 5' of the bulge half (J6 = {j6})")
    })?;
    let (c3b, c3o) = reach(j1, 1).ok_or_else(|| {
        format!("no paired nucleotide within {max_gap} nt 3' of the bulge half (J1 = {j1})")
    })?;
    if c5o != c3o + 1 {
        return Err(format!(
            "the bulge's closing pairs ({c5b},{c5o}) and ({c3b},{c3o}) are not consecutive on \
             the opposite strand: the J half is not a bulge in one continuous helix"
        ));
    }
    out[4] = Some(c5b);
    out[5] = Some(c5o);
    if let Some(p) = c5b.checked_sub(1) {
        if paired(p, c5o + 1) {
            out[6] = Some(p);
            out[7] = Some(c5o + 1);
        }
    }
    out[8] = Some(c3b);
    out[9] = Some(c3o);
    if let Some(q) = c3o.checked_sub(1) {
        if paired(c3b + 1, q) {
            out[10] = Some(c3b + 1);
            out[11] = Some(q);
        }
    }
    Ok(out)
}

/// The 12 loop nucleotides in motif site order (`I1..I6`, `J1..J6`) for a loop whose
/// hairpin half is `hairpin`.
#[must_use]
pub fn loop_nucleotides(kl_pairs: &[(usize, usize)], hairpin: Strand) -> Vec<usize> {
    let pick = |s: usize| {
        let (strand, k) = oriented(s, hairpin);
        match strand {
            Strand::I => kl_pairs[k].0,
            Strand::J => kl_pairs[k].1,
        }
    };
    (0..N_LOOP).map(pick).collect()
}

/// Every edge of the 24-site cage that involves a non-loop site, for one bKL.
///
/// Loop-to-loop edges are the loop template's and are not repeated. Edges already on
/// the model (`have`, normalised `(min, max)`) are skipped, so a helix's own base pair,
/// stack and backbone edges keep their built rests. Rest lengths are motif distances;
/// edges touching a C5 site take [`K_BKL_BRANCH`], every other edge `k`.
#[must_use]
pub fn weld_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    hairpin: Strand,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    let mut rep = WeldCageReport {
        key: key.to_string(),
        motif: "bKL",
        n_stem_pairs_i: 0,
        n_stem_pairs_j: 0,
        n_branch_pairs: 0,
        n_edges: 0,
        skipped: None,
    };
    let sites = match terminal_sites(pairs, kl_pairs, hairpin, max_gap) {
        Ok(s) => s,
        Err(why) => {
            rep.skipped = Some(why);
            return (Vec::new(), rep);
        }
    };
    rep.n_stem_pairs_i = sites[..4].iter().filter(|s| s.is_some()).count() / 2;
    rep.n_branch_pairs = sites[4..8].iter().filter(|s| s.is_some()).count() / 2;
    rep.n_stem_pairs_j = sites[8..].iter().filter(|s| s.is_some()).count() / 2;
    let mut nt: Vec<Option<usize>> =
        loop_nucleotides(kl_pairs, hairpin).into_iter().map(Some).collect();
    nt.extend(sites.iter().copied());
    let mut new: Vec<KlEdge> = Vec::new();
    let mut seen = have.clone();
    let mut push = |a: usize, b: usize, new: &mut Vec<KlEdge>| {
        let (Some(u), Some(v)) = (nt[a], nt[b]) else { return };
        let key = (u.min(v), u.max(v));
        if u == v || !seen.insert(key) {
            return;
        }
        let k_edge = if is_branch_edge(a, b) { K_BKL_BRANCH } else { k };
        new.push(KlEdge { u, v, rest_nm: site_dist(a, b), k: k_edge });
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

/// The three cageable flank nucleotides of a bKL, as nucleotide indices in extended site
/// order `[fI_5b, fI_3, fJ_3]`; `None` where the design lacks the motif's context.
///
/// By sequence: `fI_5b` when stem B's 5'-strand closing site sits exactly three
/// nucleotides 5' of `I1` with both between unpaired (the hairpin context `((..[[[[[[.))`),
/// `fI_3` when B's 3'-strand closing site sits two 3' of `I6` with the one between
/// unpaired, `fJ_3` when C3's bulge-strand closing site sits two 3' of `J1` likewise.
/// `fI_5a` is never returned: see [`FLANK_I_5A`].
#[must_use]
pub fn flank_sites(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    hairpin: Strand,
    sites: &[Option<usize>; N_SITES - N_LOOP],
) -> [Option<usize>; 3] {
    let paired: HashSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let free = |n: usize| !paired.contains(&n);
    let nt = loop_nucleotides(kl_pairs, hairpin);
    let (i1, i6, j1) = (nt[0], nt[N_BP - 1], nt[N_BP]);
    let mut out = [None; 3];
    if let Some(b5) = sites[0] {
        if b5 + 3 == i1 && free(b5 + 1) && free(b5 + 2) {
            out[0] = Some(b5 + 2);
        }
    }
    if let Some(b3) = sites[1] {
        if i6 + 2 == b3 && free(i6 + 1) {
            out[1] = Some(i6 + 1);
        }
    }
    if let Some(c3b) = sites[8] {
        if j1 + 2 == c3b && free(j1 + 1) {
            out[2] = Some(j1 + 1);
        }
    }
    out
}

/// Every cage edge over the extended sites that the loop and weld cages did not append,
/// for one bKL: all pairs that touch `fI_5b`, `fI_3` or `fJ_3`; and the covalent steps
/// between two motif sites, which those cages skipped and whose backbone edges the
/// caller rests on the motif distance (`covalent_rested`, no second edge). Edges touching a C5 site take
/// [`K_BKL_BRANCH`], edges touching `fJ_3` take [`K_BKL_FLANK_J3`] (the softer of the two
/// when both), every other edge `k`.
#[must_use]
#[allow(clippy::too_many_arguments)] // mirrors `weld_edges` plus the covalent set
pub fn flank_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    hairpin: Strand,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, crate::model::kl_motif::FlankCageReport) {
    let mut rep = crate::model::kl_motif::FlankCageReport {
        key: key.to_string(),
        motif: "bKL",
        n_flank_sites: 0,
        n_edges: 0,
        covalent_rested: Vec::new(),
        bends_rested: Vec::new(),
        sites: Vec::new(),
        skipped: None,
    };
    let sites = match terminal_sites(pairs, kl_pairs, hairpin, max_gap) {
        Ok(s) => s,
        Err(why) => {
            rep.skipped = Some(why);
            return (Vec::new(), rep);
        }
    };
    let flanks = flank_sites(pairs, kl_pairs, hairpin, &sites);
    rep.n_flank_sites = flanks.iter().filter(|f| f.is_some()).count();
    let mut nt: Vec<Option<usize>> =
        loop_nucleotides(kl_pairs, hairpin).into_iter().map(Some).collect();
    nt.extend(sites.iter().copied());
    nt.push(None); // fI_5a: not a cage site
    nt.extend(flanks.iter().copied());
    let rest_k = |a: usize, b: usize| {
        let touches_j3 = a == FLANK_J_3 || b == FLANK_J_3;
        let k_edge = match (is_branch_edge(a, b), touches_j3) {
            (true, _) => K_BKL_BRANCH,
            (false, true) => K_BKL_FLANK_J3,
            (false, false) => k,
        };
        (site_dist_ext(a, b), k_edge)
    };
    let new =
        crate::model::kl_motif::ext_cage_edges(&nt, N_SITES, have, covalent, rest_k, &mut rep);
    rep.sites = nt;
    if new.is_empty() && rep.n_flank_sites == 0 {
        rep.skipped = Some("no flank nucleotide in the motif's context on either side".into());
    }
    (new, rep)
}

/// Which caged loops are branched kissing loops, decided from the dot-bracket and the
/// pair list together.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BklClassification {
    /// Key -> which of the loop's declared halves is the hairpin, for every loop whose
    /// contexts read hairpin/bulge and whose helix roles all resolve.
    pub hairpin_of: BTreeMap<String, Strand>,
    /// Key -> why a loop the dot-bracket flagged as asymmetric stays on the KL motif.
    pub fallback: BTreeMap<String, String>,
    /// Why no classification ran, when it did not (no structure line).
    pub note: Option<String>,
}

impl BklClassification {
    /// The oriented scoring references of loop `key`, when it is a bKL.
    #[must_use]
    pub fn refs(&self, key: &str) -> Option<MotifRefs> {
        self.hairpin_of.get(key).map(|&h| MotifRefs {
            source: "bKL motif",
            twist_profile_deg: rung_angle_profile(h).to_vec(),
            rung_nm: rung_nm(),
            register_template: register_template(h),
            hairpin: Some(h),
        })
    }
}

/// Shortest pseudoknot helix the dot-bracket scan offers as evidence, bp.
///
/// Below the [`N_BP`] the motif needs: a shorter helix is still evidence, and refused by
/// [`check_loop_size`] rather than passed over in silence.
pub const MIN_EVIDENCE_BP: usize = 4;

/// Classify `loops` against the dot-bracket `structure` and the design's `pairs`.
///
/// Each loop's declared halves are read in place with [`pk::half_context`]: a loop is a
/// bKL when one half is a [`HalfContext::Hairpin`] and the other a [`HalfContext::Bulge`]
/// and [`terminal_sites`] finds every helix role. Reading the declared ranges, rather
/// than only the helices [`pk::detect_bkls`] recovers from bracket layers, also reaches a
/// declared loop the export draws as dots; where the bracket evidence does exist it must
/// agree, or the loop is a fallback. Any other asymmetric pair of contexts, or a role
/// that does not resolve, lands in `fallback` with the reason. Loops whose halves share
/// a context (standard KLs) appear in neither map.
///
/// # Errors
/// A loop whose contexts read as a bKL but whose pair count is not [`N_BP`]
/// ([`check_loop_size`]).
pub fn classify_loops(
    structure: Option<&str>,
    all_loops: &[KissingLoop],
    loops: &[&KissingLoop],
    pairs: &[(usize, usize)],
    max_gap: usize,
) -> Result<BklClassification> {
    let mut out = BklClassification::default();
    let Some(structure) = structure else {
        out.note = Some(
            "no dot-bracket structure line in the export, so no loop could be classified \
             as a bKL; every loop is on the KL motif"
                .into(),
        );
        return Ok(out);
    };
    let chars: Vec<char> = structure.chars().collect();
    let evidence = pk::detect_bkls(structure, all_loops, MIN_EVIDENCE_BP, None);
    for loop_ in loops {
        let (f0, f1) = loop_.fwd_range;
        let (r0, r1) = loop_.rev_range;
        if f1 >= chars.len() || r1 >= chars.len() {
            out.fallback.insert(
                loop_.key.clone(),
                format!("declared ranges reach past the {}-nt structure line", chars.len()),
            );
            continue;
        }
        let fc = pk::half_context(&chars, f0, f1, pk::BKL_FLANK_GAP);
        let rc = pk::half_context(&chars, r0, r1, pk::BKL_FLANK_GAP);
        if fc == rc {
            continue; // symmetric contexts: a standard KL
        }
        if let Some(ev) = evidence.iter().find(|e| e.covers(loop_)) {
            let from_brackets = ev.contexts_for(loop_);
            if from_brackets != Some((fc, rc)) {
                out.fallback.insert(
                    loop_.key.clone(),
                    format!(
                        "the declared halves read {}/{} but the bracket helix reads {:?}",
                        fc.as_str(),
                        rc.as_str(),
                        from_brackets.map(|(a, b)| (a.as_str(), b.as_str()))
                    ),
                );
                continue;
            }
        }
        let hairpin = match (fc, rc) {
            (HalfContext::Hairpin, HalfContext::Bulge) => Strand::I,
            (HalfContext::Bulge, HalfContext::Hairpin) => Strand::J,
            (f, r) => {
                out.fallback.insert(
                    loop_.key.clone(),
                    format!("halves are {}/{}, not hairpin/bulge", f.as_str(), r.as_str()),
                );
                continue;
            }
        };
        // A branched loop of the wrong size is refused, not approximated.
        check_loop_size(&loop_.key, loop_.pairs.len())?;
        match terminal_sites(pairs, &loop_.pairs, hairpin, max_gap) {
            Ok(_) => {
                out.hairpin_of.insert(loop_.key.clone(), hairpin);
            }
            Err(why) => {
                out.fallback.insert(loop_.key.clone(), why);
            }
        }
    }
    Ok(out)
}

/// Refuse a loop no entry of the branched library describes; it has one, of [`N_BP`] pairs.
///
/// # Errors
/// [`Error::Inconsistent`] for any other pair count, naming the length that is missing.
/// Unlike the loop library, a shorter loop is not truncated: the C5/C3 roles are read
/// off J1 and J6, and a partial loop has no J6.
pub fn check_loop_size(key: &str, n_pairs: usize) -> Result<()> {
    if n_pairs != N_BP {
        return Err(Error::Inconsistent(format!(
            "bKL {key:?} has {n_pairs} pairs; the branched motif library has no template for \
             a {n_pairs}-bp loop (it describes {N_BP} bp) and its helix roles are read off the \
             loop's ends, so it refuses any other size rather than guess them"
        )));
    }
    Ok(())
}

#[cfg(test)]
#[path = "../tests/model_bkl_motif.rs"]
mod tests;
