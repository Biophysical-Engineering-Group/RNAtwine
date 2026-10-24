//! A six-base-pair kissing-loop motif (PDB 7PTQ) on the center-of-mass footing: 20 coarse
//! sites, the all-pairs cage templates built from them, and the scoring references a
//! motif-templated case carries; the default entry of [`crate::model::kl_library`] (a bKL is
//! scored by [`crate::model::bkl_motif`] under `kl_bkl_motif`).
//!
//! Two geometries of the same four loops ([`Geometry`], chosen by `kl_template`): the tilted
//! template ([`TILTED`], the default), the loop and flanks on the bead footing `rnatwine
//! import` gives the deposit and each stem's two welded pairs the model's own A-form unit at
//! 7PTQ's mean tilt, the whole symmetric under the loop's pseudo two-fold (one tilt for both
//! stems); and the deposited template ([`DEPOSIT`], the legacy value), every site through the
//! C1' -> COM footing map.
//!
//! Every rest length is a distance between center-of-mass sites; C1' is provenance.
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

/// Radial scale of the C1' -> center-of-mass footing map, about the helix axis: measured on
/// 14 stems of >= 7 bp shared by 7PTQ and the same design's oxDNA export, which the mapped
/// stems reproduce to <= 0.017 nm.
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

/// The footing map from a C1' site in a helix frame (z through the origin) to the
/// centre-of-mass site: `(r, phi, h) -> (scale * r, phi + sense * dphi, h + sense * dh)`,
/// `sense` +1 when the site's strand runs 5'->3' along +z.
#[must_use]
pub fn com_from_c1(site: [f64; 3], sense: f64) -> [f64; 3] {
    let r = (site[0] * site[0] + site[1] * site[1]).sqrt();
    let phi = site[1].atan2(site[0]) + sense * KL_MOTIF_COM_AZIMUTH_RAD;
    let rn = KL_MOTIF_COM_RADIAL_SCALE * r;
    [rn * phi.cos(), rn * phi.sin(), site[2] + sense * KL_MOTIF_COM_AXIAL_NM]
}

// The flank extension: six unpaired nucleotides between loop and stems, from the same four
// 7PTQ chain C loops and frame by the same footing map; not fitted.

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
/// belongs to (+1 for strand I, -1 for strand J).
pub const KL_MOTIF_FLANK_SENSE: [f64; N_FLANK] = [1.0, 1.0, 1.0, -1.0, -1.0, -1.0];

/// Centre-of-mass coordinates of the flank sites, nm: [`KL_MOTIF_FLANK_C1_SITES_NM`]
/// through [`com_from_c1`] with [`KL_MOTIF_FLANK_SENSE`], rounded as the baked sites are.
pub const KL_MOTIF_FLANK_COM_SITES_NM: [[f64; 3]; N_FLANK] = [
    [-0.54840, -0.03949, 0.59473],
    [-0.59743, -0.17773, 0.07771],
    [0.36349, 0.74941, 0.97810],
    [-0.50914, 0.21456, -0.57341],
    [-0.50134, 0.39687, -0.04554],
    [0.04946, -0.85514, -0.97655],
];

/// RMS displacement of each flank site across the four deposited loops after the loop
/// superposition, A (C1' footing): tighter than the stem-terminal sites already caged at
/// `K_KL_PHYSICAL`, so the flanks are caged at the same stiffness.
pub const KL_MOTIF_FLANK_SPREAD_ANG: [f64; N_FLANK] = [0.36, 0.62, 0.46, 0.42, 0.63, 0.35];

/// The covalent step from the second 5' flank nucleotide into the first loop nucleotide on
/// the center-of-mass footing, nm (mean of both halves of four loops). Every other flank
/// step is helical; this is why the covalent wall's upper limit sits above 0.72 nm.
pub const KL_MOTIF_FLANK_STEP_INTO_LOOP_NM: f64 = 0.715;

// The tilted template (`kl_template = "tilted"`, the default), symmetric under the loop's pseudo
// two-fold. Built from the four 7PTQ chain C loops on the bead footing `rnatwine import` gives them
// (no C1' -> COM map; loop-superposed, the 26 x 26 site distances averaged and embedded by
// classical MDS with stress refinement), each stem's two welded pairs the model's own ideal A-form
// unit (32.73 deg and 0.280 nm per step, radius 0.7553 nm, strand phase 81.39 deg, stagger -0.2732
// nm). The two-fold is the 180-degree rotation about a line perpendicular to the kiss axis that
// best maps each site onto its partner (rms 0.061 nm over the 26 sites): `Ik` <-> `J(7-k)` (pair k
// onto pair 7-k, halves exchanged, as a loop declared the other way round reads), stem I <-> stem J
// pair by pair and strand by strand, flank I 5' <-> flank J 5', flank I 3' <-> flank J 3'. Each
// loop and flank site is the mean of itself and the two-fold image of its partner. Stem I sits at
// the mean of 7PTQ's two stem tilts (11.94 and 18.91 -> 15.425 deg against the 12-site kiss axis,
// read on the 3-pair stem axis, x the abutting kiss rung), its azimuth and roll the circular mean
// of 7PTQ's stem I and the two-fold image of its stem J (-76.01 and -109.66 deg), its closing
// pair's midpoint the mean of 7PTQ's two closing pairs' (the second carried by the two-fold); stem
// J is the two-fold image of stem I. Frame: x along the two-fold, z the kiss axis (the
// least-squares cylinder axis of the 12 loop sites before the averaging, rung 1 -> rung 6), origin
// on the two-fold. The two-fold is then (x, y, z) -> (x, -y, -z) exactly: half J is that image of
// half I, so every rest, angle and template a loop reads is the same whichever half a design
// declares first.

/// The 20 baked sites of the tilted template, nm, in the motif site order.
pub const KL_MOTIF_TILTED_COM_SITES_NM: [[f64; 3]; N_SITES] = [
    [-0.74215, -0.70052, -0.42422],
    [-0.28690, -0.78740, -0.20134],
    [0.11080, -0.63557, 0.04322],
    [0.33294, -0.29539, 0.28177],
    [0.39796, 0.13436, 0.53884],
    [0.18734, 0.54413, 0.74768],
    [0.18734, -0.54413, -0.74768],
    [0.39796, -0.13436, -0.53884],
    [0.33294, 0.29539, -0.28177],
    [0.11080, 0.63557, -0.04322],
    [-0.28690, 0.78740, 0.20134],
    [-0.74215, 0.70052, 0.42422],
    [-1.09719, -0.07414, 1.08520],
    [-0.62613, 0.83064, 1.15051],
    [-0.90629, -0.36764, 1.45530],
    [-0.97632, 0.65192, 1.47452],
    [-1.09719, 0.07414, -1.08520],
    [-0.62613, -0.83064, -1.15051],
    [-0.90629, 0.36764, -1.45530],
    [-0.97632, -0.65192, -1.47452],
];

/// The six flank sites of the tilted template, nm (the import footing's, as its loop sites).
pub const KL_MOTIF_TILTED_FLANK_COM_SITES_NM: [[f64; 3]; N_FLANK] = [
    [-0.94918, -0.02785, 0.56301],
    [-0.90900, -0.25895, 0.09444],
    [-0.18448, 0.76586, 0.91434],
    [-0.94918, 0.02785, -0.56301],
    [-0.90900, 0.25895, -0.09444],
    [-0.18448, -0.76586, -0.91434],
];

/// One geometry of the six-pair motif: its 20 baked sites and six flank sites, nm. Every rest,
/// template and scoring reference of the motif is read from one geometry, never a mix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geometry {
    /// The 20 baked sites, in the motif site order.
    pub sites: &'static [[f64; 3]; N_SITES],
    /// The six flank sites, indices `N_SITES..N_SITES_EXT`.
    pub flank: &'static [[f64; 3]; N_FLANK],
}

/// The deposited template: [`KL_MOTIF_COM_SITES_NM`] and [`KL_MOTIF_FLANK_COM_SITES_NM`]
/// (`kl_template = "deposit"`, the legacy value).
pub const DEPOSIT: Geometry =
    Geometry { sites: &KL_MOTIF_COM_SITES_NM, flank: &KL_MOTIF_FLANK_COM_SITES_NM };

/// The tilted template: [`KL_MOTIF_TILTED_COM_SITES_NM`] and
/// [`KL_MOTIF_TILTED_FLANK_COM_SITES_NM`] (`kl_template = "tilted"`, the default).
pub const TILTED: Geometry =
    Geometry { sites: &KL_MOTIF_TILTED_COM_SITES_NM, flank: &KL_MOTIF_TILTED_FLANK_COM_SITES_NM };

impl Geometry {
    /// Position of extended site `a` (`0..N_SITES` baked, `N_SITES..N_SITES_EXT` flanks), nm.
    #[must_use]
    pub fn ext_site(&self, a: usize) -> [f64; 3] {
        if a < N_SITES {
            self.sites[a]
        } else {
            self.flank[a - N_SITES]
        }
    }

    /// Distance between two extended sites, nm; equal to [`Geometry::site_dist`] for two baked
    /// sites. Plain arithmetic, as `site_dist`.
    #[must_use]
    pub fn site_dist_ext(&self, a: usize, b: usize) -> f64 {
        let (p, q) = (self.ext_site(a), self.ext_site(b));
        let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    }

    /// Distance between two baked sites, nm (plain arithmetic, no FMA).
    #[must_use]
    pub fn site_dist(&self, a: usize, b: usize) -> f64 {
        let (p, q) = (self.sites[a], self.sites[b]);
        let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    }

    /// The 66-entry all-pairs cage over the 12 loop sites ([`loop_template`]'s order).
    #[must_use]
    pub fn loop_template(&self) -> Vec<TemplateEntry> {
        loop_template_from(N_BP, |a, b| self.site_dist(a, b))
    }

    /// The 12 loop sites as a coordinate set, in pair order `(Ik, Jk)`.
    fn loop_positions(&self) -> (Positions, Vec<(usize, usize)>) {
        let rows: Vec<[f64; 3]> = self.sites[..N_LOOP].to_vec();
        (Positions::from_rows(&rows), (0..N_BP).map(|k| (k, N_BP + k)).collect())
    }

    /// Cumulative twist profile under the formed test's own observable, degrees
    /// ([`rung_angle_profile`]).
    #[must_use]
    pub fn rung_angle_profile(&self) -> [f64; N_BP] {
        let (pos, pairs) = self.loop_positions();
        let tw = kl_geometry(&pos, &pairs).twist_deg;
        let mut out = [0.0; N_BP];
        out.copy_from_slice(&tw);
        out
    }

    /// Mean rung, nm - the formed-gap target on the motif path.
    #[must_use]
    pub fn rung_nm(&self) -> f64 {
        (0..N_BP).map(|k| self.site_dist(k, N_BP + k)).sum::<f64>() / N_BP as f64
    }

    /// The 12 loop sites, centered, in the register term's row order (half I then half J).
    #[must_use]
    pub fn register_template(&self) -> Vec<[f64; 3]> {
        centred(&self.sites[..N_LOOP])
    }
}

/// Centre-of-mass position of extended site `a` (`0..N_SITES` baked, `N_SITES..N_SITES_EXT`
/// flanks) of the deposited template, nm.
#[must_use]
pub fn ext_site(a: usize) -> [f64; 3] {
    DEPOSIT.ext_site(a)
}

/// [`ext_site`] of the tilted template.
#[must_use]
pub fn ext_site_tilted(a: usize) -> [f64; 3] {
    TILTED.ext_site(a)
}

/// Distance between two extended motif sites of the deposited template, nm; equal to
/// [`site_dist`] for two baked sites. Plain arithmetic, as `site_dist`.
#[must_use]
pub fn site_dist_ext(a: usize, b: usize) -> f64 {
    DEPOSIT.site_dist_ext(a, b)
}

/// Distance between two motif sites of the deposited template, nm (plain arithmetic, no FMA).
#[must_use]
pub fn site_dist(a: usize, b: usize) -> f64 {
    DEPOSIT.site_dist(a, b)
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

/// The 66-entry all-pairs cage over the 12 loop sites. Order fixes float summation: rungs,
/// then per step the A and B diagonals, then the remaining cross-half pairs by `(k, l)`, then
/// intra-half pairs by `(strand, d, k)`; [`crate::model::kissing_loop::split_template`] still
/// finds exactly six rungs.
#[must_use]
pub fn loop_template() -> Vec<TemplateEntry> {
    loop_template_from(N_BP, site_dist)
}

/// [`loop_template`]'s entry order over any `n_bp`-pair loop whose distances `dist` gives;
/// the other motifs share it. `dist` follows [`loop_site`]'s numbering, computed here with
/// `n_bp`.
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

/// [`loop_template`] of the tilted template.
#[must_use]
pub fn loop_template_tilted() -> Vec<TemplateEntry> {
    TILTED.loop_template()
}

/// Cumulative twist profile of the deposited template under the formed test's own observable
/// ([`kl_geometry`]'s unsigned rung angle), degrees: the reference a caged loop can
/// actually reach.
#[must_use]
pub fn rung_angle_profile() -> [f64; N_BP] {
    DEPOSIT.rung_angle_profile()
}

/// [`rung_angle_profile`] as the library's entry and the formed test consume it.
#[must_use]
pub fn twist_profile_deg() -> Vec<f64> {
    rung_angle_profile().to_vec()
}

/// [`twist_profile_deg`] of the tilted template.
#[must_use]
pub fn twist_profile_deg_tilted() -> Vec<f64> {
    TILTED.rung_angle_profile().to_vec()
}

/// Mean rung of the deposited template, nm - the formed-gap target on the motif path.
#[must_use]
pub fn rung_nm() -> f64 {
    DEPOSIT.rung_nm()
}

/// [`rung_nm`] of the tilted template.
#[must_use]
pub fn rung_nm_tilted() -> f64 {
    TILTED.rung_nm()
}

/// The deposited template's 12 loop sites, centered, in the register term's row order (half I
/// then half J).
#[must_use]
pub fn register_template() -> Vec<[f64; 3]> {
    DEPOSIT.register_template()
}

/// [`register_template`] of the tilted template.
#[must_use]
pub fn register_template_tilted() -> Vec<[f64; 3]> {
    TILTED.register_template()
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

/// The closing base pair of each of the two stems an `n_bp` loop is welded to, `(stem I 5',
/// stem I 3', stem J 5', stem J 3')`, `None` where absent; found by sequence, never by
/// distance, skipping any unpaired flank, and shared by every motif of the library.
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

/// The two terminal base pairs of each stem a 6-bp loop is welded to, in this motif's site
/// order 12..20; the second pair only when the design pairs it.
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

/// The flank nucleotides of a 6-bp loop, motif sites `20..26`, `None` where absent: found by
/// sequence, only in the deposited `((..[[[[[[.))` context (two unpaired 5' of the loop, one
/// 3').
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

/// Rest angle of the bending triple over extended motif sites `(a, b, c)`, radians, from the
/// motif's center-of-mass geometry: the turning angle between legs `b - a` and `c - b` (zero
/// when straight), as `ElasticModel::new` measures it.
#[must_use]
pub fn motif_angle(site: impl Fn(usize) -> [f64; 3], a: usize, b: usize, c: usize) -> f64 {
    let (p, q, r) = (site(a), site(b), site(c));
    let u = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    let v = [r[0] - q[0], r[1] - q[1], r[2] - q[2]];
    let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    ((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (nu * nv)).clamp(-1.0, 1.0).acos()
}

/// Every cage edge over the extended sites the loop and weld cages did not append, for one
/// loop: all pairs touching a flank site, plus the covalent steps between two motif sites
/// (returned in `covalent_rested`; the caller rests their backbone edge on the motif
/// distance). `k` is the closing-restraint stiffness. Rests from the deposited template.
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
    flank_edges_on(&DEPOSIT, key, kl_pairs, pairs, have, covalent, k, max_gap)
}

/// [`flank_edges`] with rests from the tilted template.
#[must_use]
pub fn flank_edges_tilted(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    covalent: &HashSet<(usize, usize)>,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, FlankCageReport) {
    flank_edges_on(&TILTED, key, kl_pairs, pairs, have, covalent, k, max_gap)
}

/// [`flank_edges`] on geometry `g`.
#[allow(clippy::too_many_arguments)]
fn flank_edges_on(
    g: &Geometry,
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
        ext_cage_edges(&nt, N_SITES, have, covalent, |a, b| (g.site_dist_ext(a, b), k), &mut rep);
    rep.sites = nt;
    if new.is_empty() && rep.n_flank_sites == 0 {
        rep.skipped = Some("no flank nucleotide in the motif's context on either side".into());
    }
    (new, rep)
}

/// The all-pairs walk shared by the KL and bKL flank cages: every pair touching a flank
/// site (`n_baked..`) that is not yet on the model becomes a cage edge, and every covalent
/// pair is recorded in `rep.covalent_rested` instead, so each pair keeps one edge. Baked
/// site pairs are left to the loop and weld cages.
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

/// Every edge of the 20-site cage that involves a stem site, for one loop: loop-to-loop edges
/// are the loop template's, and edges already on the model (`have`, normalized) are skipped
/// so a stem's own edges keep their built rests. Rest lengths are motif distances; `k` is the
/// closing-restraint stiffness. Rests from the deposited template.
#[must_use]
pub fn weld_edges(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    weld_edges_on(&DEPOSIT, key, kl_pairs, pairs, have, k, max_gap)
}

/// [`weld_edges`] with rests from the tilted template.
#[must_use]
pub fn weld_edges_tilted(
    key: &str,
    kl_pairs: &[(usize, usize)],
    pairs: &[(usize, usize)],
    have: &HashSet<(usize, usize)>,
    k: f64,
    max_gap: usize,
) -> (Vec<KlEdge>, WeldCageReport) {
    weld_edges_on(&TILTED, key, kl_pairs, pairs, have, k, max_gap)
}

/// [`weld_edges`] on geometry `g`.
fn weld_edges_on(
    g: &Geometry,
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
        new.push(KlEdge { u, v, rest_nm: g.site_dist(a, b), k });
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

/// Scoring references a motif-templated case carries (`None` on every other path). The
/// top-level fields are the default entry's; a loop the library gives another entry, or a
/// bKL under `kl_bkl_motif`, carries its own set in `loops`.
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
    /// Which of the loop's halves is the hairpin (bKL and hih; `None` for the KL motif).
    pub hairpin: Option<Strand>,
    /// The formed test's twist tolerance for this motif, degrees; `None` takes the report's
    /// own (`analysis::report::TWIST_TOL_DEG`).
    pub twist_tol_deg: Option<f64>,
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
    /// The formed test's twist tolerance, degrees, when the motif sets its own.
    pub twist_tol_deg: Option<f64>,
}

impl KlMotifRefs {
    /// The deposited template's references, with no per-loop sets and no weld reports yet.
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

    /// The references of a build's default entry (`refs`, its [`MotifRefs`]: the six-pair
    /// entry of the template in force), with no per-loop sets and no weld reports yet.
    #[must_use]
    pub fn with_default(refs: MotifRefs) -> Self {
        Self {
            twist_profile_deg: refs.twist_profile_deg,
            rung_nm: refs.rung_nm,
            register_template: refs.register_template,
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
                twist_tol_deg: b.twist_tol_deg,
            },
            None => LoopRefs {
                source: "KL motif",
                twist_profile_deg: &self.twist_profile_deg,
                rung_nm: self.rung_nm,
                register_template: &self.register_template,
                twist_tol_deg: None,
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
