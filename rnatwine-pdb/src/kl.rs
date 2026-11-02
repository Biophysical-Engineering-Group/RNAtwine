//! Kissing-loop and bulge placement, and the whole-body rigid refit.
//!
//! A kissing loop is placed as one rigid unit from the library, never per half or as a
//! generated duplex, so the library's two-fold interface geometry is kept exactly. Any
//! discrepancy from the coarse trace appears only at the outer ends, where the KL meets
//! its parent helix through a nicked junction.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::geom::{dist, Positions, Vec3};
use rnatwine_core::linalg::{rigid_align, rigid_fit};
use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::kissing_loop as klm;
use rnatwine_core::model::kl_motif as klmotif;

use crate::error::Result;
use crate::kl120_unit::KlUnitKind;
use crate::la::{rotvec_to_matrix, xform};
use crate::place::Placed;
use crate::powell::minimize_powell;
use crate::residues::{atom, atom_either, prime, Residue};

/// Kissing-loop motifs: `(library chain, first residue index, residue count)`.
///
/// The stack fit must not build these as ideal duplex stacks - the KL loop geometry differs.
pub const KL_MOTIFS: [(&str, char, usize, usize); 10] = [
    ("180KL", 'K', 2, 11),
    ("120KL", 'L', 2, 7),
    ("bKL_a", 'V', 1, 11),
    ("bKL_b", 'W', 1, 4),
    ("alphaKL_a", 'I', 1, 17),
    ("alphaKL_b", 'J', 1, 8),
    ("90KL_a", 'G', 1, 9),
    ("90KL_b", 'Z', 1, 4),
    ("tetraloop", 'T', 1, 5),
    ("tetraloop_uucg", 'U', 1, 5),
];

/// Look a motif up by name.
#[must_use]
pub fn kl_motif(name: &str) -> Option<(char, usize, usize)> {
    KL_MOTIFS.iter().find(|(n, _, _, _)| *n == name).map(|&(_, c, i, k)| (c, i, k))
}

/// Chain K is the sequence-threaded KL unit.
///
/// Must be placed as one continuous unit (residues 2..12) - never assembled from separate pieces.
pub const KL_UNIT_CHAIN: char = 'K';

/// Chain K residue number of the first nucleotide of a design KL half.
///
/// Must not be recalibrated without also checking `kl_unit_runs` boundaries.
pub const KL_UNIT_FIRST_RES: i32 = 3;

/// Chain K residue number of the first LOOP nucleotide of a design KL half.
///
/// The unit spans nine library residues, `KL_UNIT_FIRST_RES ..= KL_UNIT_FIRST_RES + 8`:
/// two unpaired 5' flank nucleotides, six loop nucleotides, one unpaired 3' flank - the
/// deposited `((..[[[[[[.))` context (see `rnatwine_core::model::kl_motif`).
pub const KL_UNIT_LOOP_FIRST_RES: i32 = KL_UNIT_FIRST_RES + 2;

/// Library residues between the first loop nucleotide and the 3' flank.
pub const KL_UNIT_LOOP_NT: i32 = 6;

/// A KL counts as FORMED when its worst pair gap is at or below this.
///
/// Compare `model::kissing_loop::KL_FORMED_MAX_NM` (same threshold, in nm).
pub const KL_FORMED_GAP_MAX_ANG: f64 = 15.0;

/// Distance of an outer KL nucleotide from its coarse site above which
/// `kl_relax_ends` would translate it onto that site.
pub const KL_END_RELAX_MIN_ANG: f64 = 2.0;

/// Weight on coarse-site fidelity relative to flanking-bond closure:
/// `cost = sum(bond error^2) + w * sum(site error^2)`. Must be 1.0 - other
/// values increase clashes or over-freeze bodies.
pub const KL_REFIT_SITE_WEIGHT: f64 = 1.0;

/// A:A pair separation from the library motif, Angstrom.
///
/// Must use library values, not `build_duplex`'s Watson-Crick geometry.
pub const AA_LIB_SEP_ANG: f64 = 13.11;

/// A:A glycosidic angle from the library motif, degrees.
pub const AA_LIB_GLYC_DEG: f64 = 19.2;

/// Ideal O3'-P bond the refit drives flanking bonds toward.
pub const BOND_TARGET_ANG: f64 = 1.60;

/// The reference unit: per `(half, library residue)`, per base variant, the atoms.
///
/// Keyed by library residue, not the reference loop's own nucleotides, so a residue missing
/// from the reference's context is still available to a target half.
pub type RefUnit = BTreeMap<(usize, i32), BTreeMap<String, Residue>>;

/// Per-KL diagnostics from [`place_kl_rigid`] and [`crate::kl120_unit::place_kl120_units`].
#[derive(Debug, Clone, PartialEq)]
pub struct KlPlacement {
    /// The loop's assignment key.
    pub key: String,
    /// The unit it was placed as ([`crate::kl120_unit::KlUnitKind::as_str`]): `6-bp`, `KL120`,
    /// or `fallback` (the library unit laid onto the loop's runs in order).
    pub unit: &'static str,
    /// Why the unit placed nothing, when that was not an open loop.
    pub note: Option<String>,
    /// `Some(gap)` when the loop was SKIPPED as open, with its worst rung gap.
    pub skipped_gap_ang: Option<f64>,
    /// Interface fit RMSD, Angstrom.
    pub iface_rmsd: Option<f64>,
    /// Mean deviation of the non-interface (outer) nucleotides.
    pub outer_dev_mean: Option<f64>,
    /// Worst deviation over the whole unit.
    pub worst_dev: Option<f64>,
    /// Nucleotides placed.
    pub n_nt: usize,
}

/// Per-body diagnostics from [`refit_kl_bodies`].
#[derive(Debug, Clone, PartialEq)]
pub struct KlRefit {
    /// The loop's assignment key.
    pub key: String,
    /// Nucleotides in the body.
    pub n_nt: usize,
    /// Rotation applied, degrees.
    pub rot_deg: f64,
    /// Translation applied, Angstrom.
    pub shift_ang: f64,
    /// C1' RMSD against the coarse sites after the refit.
    pub site_rmsd: f64,
}

/// The contiguous nucleotide runs making up each kissing-loop half.
///
/// Unit conversion: core works in nm, this module in Angstrom.
#[must_use]
pub fn kl_unit_runs(case: &RelaxationCase, pos_ang: &[Vec3]) -> Vec<Vec<usize>> {
    // Uses `pos_built`, not `pos_ang` (index-range clamp only), so detected bulge claims match the built structure.
    let _ = pos_ang;
    klm::kl_unit_runs(&case.pos_built, &case.pairs, &case.kissing_loops)
}

/// `kl_key -> [half_run, ...]`.
#[must_use]
pub fn kl_halves(case: &RelaxationCase, pos_ang: &[Vec3]) -> BTreeMap<String, Vec<Vec<usize>>> {
    let mut kl_of: BTreeMap<usize, String> = BTreeMap::new();
    for kl in &case.kissing_loops {
        for &(a, b) in &kl.pairs {
            kl_of.insert(a, kl.key.clone());
            kl_of.insert(b, kl.key.clone());
        }
    }
    let mut groups: BTreeMap<String, Vec<Vec<usize>>> = BTreeMap::new();
    for r in kl_unit_runs(case, pos_ang) {
        if let Some(key) = r.iter().find_map(|x| kl_of.get(x)) {
            groups.entry(key.clone()).or_default().push(r);
        }
    }
    groups
}

/// `kl_key -> [half_run, ...]`, grouped into WHOLE kissing loops.
///
/// Unlike [`kl_halves`], a run touching more than one KL key is dropped here.
#[must_use]
pub fn kl_bodies(case: &RelaxationCase, pos_ang: &[Vec3]) -> BTreeMap<String, Vec<Vec<usize>>> {
    let mut kl_of: BTreeMap<usize, String> = BTreeMap::new();
    for kl in &case.kissing_loops {
        for &(a, b) in &kl.pairs {
            kl_of.insert(a, kl.key.clone());
            kl_of.insert(b, kl.key.clone());
        }
    }
    let mut bodies: BTreeMap<String, Vec<Vec<usize>>> = BTreeMap::new();
    for r in kl_unit_runs(case, pos_ang) {
        let keys: BTreeSet<&String> = r.iter().filter_map(|nt| kl_of.get(nt)).collect();
        if keys.len() == 1 {
            let k = (*keys.iter().next().expect("one key")).clone();
            bodies.entry(k).or_default().push(r);
        }
    }
    bodies
}

/// One kissing-loop half as `(library residue, design nucleotide)`, 5'->3'.
pub type HalfSites = Vec<(i32, usize)>;

/// The two halves of every loop the deposited motif's context describes, registered
/// against the library unit by the motif's own site order.
///
/// Half I (the `(a, _)` side of `KissingLoop::pairs`) first, then half J, each 5'->3' and
/// ordered by nucleotide index. Loop nucleotides take [`KL_UNIT_LOOP_FIRST_RES`] onward. A
/// flank nucleotide is included only where [`klmotif::flank_sites`] cages it - outside that
/// cage the library unit has no geometry to offer.
///
/// Absent from the map when the loop is not a full six-pair loop or its loop nucleotides
/// are not consecutive on both strands - the motif's site order assumes both. The unit is
/// chosen by pair count ([`KlUnitKind::of`]): a seven-pair loop takes the KL120 unit
/// ([`crate::kl120_unit`]) and is never registered here.
#[must_use]
pub fn kl_motif_register(case: &RelaxationCase) -> BTreeMap<String, [HalfSites; 2]> {
    let mut out: BTreeMap<String, [HalfSites; 2]> = BTreeMap::new();
    for kl in &case.kissing_loops {
        if KlUnitKind::of(kl.pairs.len()) != KlUnitKind::Six {
            continue;
        }
        let li: Vec<usize> = kl.pairs.iter().map(|&(a, _)| a).collect();
        // Half J runs 5'->3' against the pair order: `Jk` pairs `Ik`, and `J6` is 5'-most.
        let lj: Vec<usize> = kl.pairs.iter().rev().map(|&(_, b)| b).collect();
        if !consecutive(&li) || !consecutive(&lj) {
            continue;
        }
        let stems = klmotif::stem_terminal_sites(&case.pairs, &kl.pairs, klm::KL_STEM_MAX_GAP);
        let f = klmotif::flank_sites(&case.pairs, &kl.pairs, &stems);
        let i_half = half_sites(&li, (f[0], f[1]), f[2]);
        let j_half = half_sites(&lj, (f[3], f[4]), f[5]);
        out.insert(kl.key.clone(), [i_half, j_half]);
    }
    out
}

fn consecutive(v: &[usize]) -> bool {
    v.windows(2).all(|w| w[1] == w[0] + 1)
}

/// One half's `(library residue, nucleotide)` list from its loop run and caged flanks.
fn half_sites(lp: &[usize], f5: (Option<usize>, Option<usize>), f3: Option<usize>) -> HalfSites {
    let mut v: HalfSites = Vec::with_capacity(lp.len() + 3);
    // Both 5' flanks or neither: `flank_sites` only ever reports the pair together.
    if let (Some(a), Some(b)) = f5 {
        v.push((KL_UNIT_FIRST_RES, a));
        v.push((KL_UNIT_FIRST_RES + 1, b));
    }
    for (k, &nt) in lp.iter().enumerate() {
        v.push((KL_UNIT_LOOP_FIRST_RES + i32::try_from(k).expect("six loop sites"), nt));
    }
    if let Some(c) = f3 {
        v.push((KL_UNIT_LOOP_FIRST_RES + KL_UNIT_LOOP_NT, c));
    }
    v
}

/// Every loop's two halves as `(library residue, nucleotide)`, motif-registered where
/// the context allows and laid onto the detected unit run in order where it does not.
///
/// The run order is the fallback register: library residues from [`KL_UNIT_FIRST_RES`]
/// against `kl_unit_runs`, which lands on the motif's order only when the run happens to
/// carry both 5' flank nucleotides. Halves are ordered by first nucleotide in both
/// registers, so a reference half and a target half always pair like with like.
#[must_use]
pub fn kl_unit_register(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
    motif: bool,
) -> BTreeMap<String, [HalfSites; 2]> {
    let mut out: BTreeMap<String, [HalfSites; 2]> = BTreeMap::new();
    let Some(k) = variants.get(&KL_UNIT_CHAIN) else {
        return out;
    };
    let rns: Vec<i32> = k.keys().copied().collect();
    let Some(k0) = rns.iter().position(|&r| r == KL_UNIT_FIRST_RES) else {
        return out;
    };
    let mot = if motif { kl_motif_register(case) } else { BTreeMap::new() };
    let kl120 = kl120_keys(case);
    let aform = crate::aform_unit::aform_keys(case);
    for (key, hs) in kl_halves(case, pos_ang) {
        if hs.len() != 2 || kl120.contains(&key) || aform.contains(&key) {
            continue;
        }
        let mut halves = match mot.get(&key) {
            Some(h) => h.clone(),
            None => {
                let lay = |run: &Vec<usize>| -> HalfSites {
                    rns.iter().skip(k0).copied().zip(run.iter().copied()).collect()
                };
                [lay(&hs[0]), lay(&hs[1])]
            }
        };
        if halves[0].first().map(|&(_, nt)| nt) > halves[1].first().map(|&(_, nt)| nt) {
            halves.swap(0, 1);
        }
        out.insert(key, halves);
    }
    out
}

/// Keys of the loops the KL120 unit places ([`crate::kl120_unit::kl120_register`]): left out of
/// the library unit's register, so no pass threads the six-pair unit onto them.
#[must_use]
pub fn kl120_keys(case: &RelaxationCase) -> BTreeSet<String> {
    case.kissing_loops
        .iter()
        .filter(|kl| !crate::aform_unit::is_aform(case, &kl.key))
        .filter(|kl| crate::kl120_unit::kl120_register(&case.pairs, kl).is_some())
        .map(|kl| kl.key.clone())
        .collect()
}

/// Worst rung gap of one KL, Angstrom, on the structure BEING EXPORTED.
///
/// Must use `pos_ang`, not built geometry - the formed/open gate judges the
/// structure being exported, not built geometry.
#[must_use]
pub fn kl_worst_gap(case: &RelaxationCase, key: &str, pos_ang: &[Vec3]) -> f64 {
    let mut worst = f64::NEG_INFINITY;
    let mut any = false;
    for kl in &case.kissing_loops {
        if kl.key != key {
            continue;
        }
        for &(a, b) in &kl.pairs {
            any = true;
            worst = worst.max(dist(pos_ang[a], pos_ang[b]));
        }
    }
    if any {
        worst
    } else {
        1e9
    }
}

/// C1' of a per-position variant dict.
///
/// Backbone is variant-independent, so any variant works; sorted order makes it deterministic.
fn ref_c1(by_base: &BTreeMap<String, Residue>) -> Option<Vec3> {
    by_base.values().find_map(|r| atom(r, "C1'").copied())
}

/// One rigid whole-KL reference object, in library geometry.
///
/// `register` says which library residue each half's nucleotides carry; a loop it does not
/// name cannot be the reference. `whole_unit` realises every library residue of the unit
/// span, not only those the reference's own context mapped, so a target half is never
/// truncated; every base variant is kept so no loop gets another's bases stamped on.
#[must_use]
pub fn kl_reference_unit(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
    register: &BTreeMap<String, [HalfSites; 2]>,
    whole_unit: bool,
) -> Option<(RefUnit, [HalfSites; 2])> {
    let k = variants.get(&KL_UNIT_CHAIN)?;
    if k.is_empty() {
        return None;
    }

    // Prefer a CLOSED loop as the reference: its halves sit at the library
    // interface.
    let mut best: Option<(f64, &[HalfSites; 2])> = None;
    for (key, hs) in register {
        let gap = kl_worst_gap(case, key, pos_ang);
        if best.as_ref().is_none_or(|b| gap < b.0) {
            best = Some((gap, hs));
        }
    }
    let (_, hs) = best?;

    let mut refu: RefUnit = BTreeMap::new();
    for (hi, half) in hs.iter().enumerate() {
        // Select the variant by the DESIGN's base at this nucleotide; the
        // backbone is variant-independent so the superposition is unaffected.
        let pick = |rn: i32, nt: usize| -> Option<&Residue> {
            let by_b = k.get(&rn)?;
            let want = seq.get(nt).map_or('G', |c| c.to_ascii_uppercase()).to_string();
            let want = if want == "T" { "U".to_string() } else { want };
            Some(by_b.get(&want).unwrap_or_else(|| by_b.values().next().expect("a variant exists")))
        };

        let mut src: Vec<Vec3> = Vec::new();
        let mut dst: Vec<Vec3> = Vec::new();
        let mut used: Vec<i32> = Vec::new();
        for &(rn, nt) in half {
            let Some(v) = pick(rn, nt) else { continue };
            if let Some(c) = atom(v, "C1'") {
                src.push(*c);
                dst.push(pos_ang[nt]);
                used.push(rn);
            }
        }
        if src.len() < 3 {
            return None;
        }
        let (r, t) = rigid_align(&src, &dst);
        if whole_unit {
            used = (KL_UNIT_FIRST_RES..=KL_UNIT_LOOP_FIRST_RES + KL_UNIT_LOOP_NT)
                .filter(|rn| k.contains_key(rn))
                .collect();
        }
        for rn in used {
            let by_b: BTreeMap<String, Residue> = k[&rn]
                .iter()
                .map(|(b, atoms)| {
                    (b.clone(), atoms.iter().map(|(a, v)| (prime(a), xform(&r, t, *v))).collect())
                })
                .collect();
            refu.insert((hi, rn), by_b);
        }
    }
    Some((refu, [hs[0].clone(), hs[1].clone()]))
}

/// Place each formed KL as ONE rigid library unit, aligned on its interface.
///
/// Skips loops that are not formed. `flank_motif` registers each half against the deposited
/// motif's site order; without it, residues are laid onto the detected unit run in order.
/// `kl_relax_ends` is retracted and must never default on - it breaks flanking bonds instead
/// of fixing overlaps.
#[must_use]
pub fn place_kl_rigid(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
    kl_relax_ends: bool,
    flank_motif: bool,
) -> (Placed, Vec<KlPlacement>) {
    let register = kl_unit_register(case, pos_ang, variants, flank_motif);
    let registered = if flank_motif { kl_motif_register(case) } else { BTreeMap::new() };
    let unit_of = |key: &str| {
        if registered.contains_key(key) {
            KlUnitKind::Six.as_str()
        } else {
            KlUnitKind::Fallback.as_str()
        }
    };
    // Choose the reference source: the exported coordinates when they contain a
    // formed loop, else the built ones.
    let built_ang: Vec<Vec3> =
        case.pos_built.rows().map(|v| [v[0] * 10.0, v[1] * 10.0, v[2] * 10.0]).collect();
    let mut ref_src: &[Vec3] = pos_ang;
    for cand in [pos_ang, &built_ang[..]] {
        let Some((_r, h)) = kl_reference_unit(case, cand, seq, variants, &register, flank_motif)
        else {
            continue;
        };
        let _ = h;
        let g = case
            .kissing_loops
            .iter()
            .map(|kl| kl_worst_gap(case, &kl.key, cand))
            .fold(f64::INFINITY, f64::min);
        if g <= KL_FORMED_GAP_MAX_ANG {
            ref_src = cand;
            break;
        }
    }
    let Some((refu, _)) = kl_reference_unit(case, ref_src, seq, variants, &register, flank_motif)
    else {
        return (Placed::new(), Vec::new());
    };

    let kl_pairs: BTreeMap<String, Vec<(usize, usize)>> =
        case.kissing_loops.iter().map(|kl| (kl.key.clone(), kl.pairs.clone())).collect();

    let mut out = Placed::new();
    let mut rep: Vec<KlPlacement> = Vec::new();

    for (key, halves) in &register {
        // Judged on `pos_ang`, the structure being exported. See kl_worst_gap.
        let gap = kl_worst_gap(case, key, pos_ang);
        if gap > KL_FORMED_GAP_MAX_ANG {
            rep.push(KlPlacement {
                key: key.clone(),
                unit: unit_of(key),
                note: None,
                skipped_gap_ang: Some(gap),
                iface_rmsd: None,
                outer_dev_mean: None,
                worst_dev: None,
                n_nt: 0,
            });
            continue;
        }
        let core: BTreeSet<usize> = kl_pairs
            .get(key)
            .map(|v| v.iter().flat_map(|&(a, b)| [a, b]).collect())
            .unwrap_or_default();
        // The unit residues this loop can realise, half by half.
        let have = |hi: usize, th: &HalfSites| -> Vec<(i32, usize)> {
            th.iter().copied().filter(|&(rn, _)| refu.contains_key(&(hi, rn))).collect()
        };

        // Fits each half independently on solved coordinates: a whole-unit fit would overwrite the half-to-half interface with library geometry.
        let mut fits: Vec<(rnatwine_core::linalg::Mat3, Vec3, f64)> = Vec::new();
        for (hi, th) in halves.iter().enumerate() {
            let sel: Vec<(i32, usize)> =
                have(hi, th).into_iter().filter(|&(_, nt)| core.contains(&nt)).collect();
            if sel.len() < 3 {
                fits.clear();
                break;
            }
            let src: Vec<Vec3> =
                sel.iter().filter_map(|&(rn, _)| ref_c1(&refu[&(hi, rn)])).collect();
            let dst: Vec<Vec3> = sel.iter().map(|&(_, nt)| pos_ang[nt]).collect();
            if src.len() != dst.len() {
                fits.clear();
                break;
            }
            fits.push(rigid_fit(&src, &dst));
        }

        let (r0, t0, rms) = if fits.is_empty() {
            // A half had fewer than 3 interface pairs to fit alone: keep the old
            // whole-unit fit.
            let sel: Vec<(usize, i32, usize)> = halves
                .iter()
                .enumerate()
                .flat_map(|(hi, th)| have(hi, th).into_iter().map(move |(rn, nt)| (hi, rn, nt)))
                .filter(|&(_, _, nt)| core.contains(&nt))
                .collect();
            let src: Vec<Vec3> =
                sel.iter().filter_map(|&(hi, rn, _)| ref_c1(&refu[&(hi, rn)])).collect();
            let dst: Vec<Vec3> = sel.iter().map(|&(_, _, nt)| pos_ang[nt]).collect();
            if src.len() < 3 || src.len() != dst.len() {
                continue;
            }
            rigid_fit(&src, &dst)
        } else {
            let mean = fits.iter().map(|f| f.2).sum::<f64>() / fits.len() as f64;
            (fits[0].0, fits[0].1, mean)
        };

        let mut devs: Vec<(f64, bool)> = Vec::new();
        for (hi, th) in halves.iter().enumerate() {
            for (rn, nt) in have(hi, th) {
                let byb = &refu[&(hi, rn)];
                // BASE PER TARGET, not per reference — see kl_reference_unit.
                let want = seq.get(nt).map_or('G', |c| c.to_ascii_uppercase()).to_string();
                let want = if want == "T" { "U".to_string() } else { want };
                let src_atoms = byb
                    .get(&want)
                    .unwrap_or_else(|| byb.values().next().expect("a variant exists"));
                // Each half gets ITS OWN transform when a per-half fit succeeded, so
                // the solved half-to-half pose survives into the PDB.
                let (rr, tt) = if fits.is_empty() { (r0, t0) } else { (fits[hi].0, fits[hi].1) };
                let res: Residue =
                    src_atoms.iter().map(|(a, v)| (a.clone(), xform(&rr, tt, *v))).collect();
                if let Some(c) = atom(&res, "C1'") {
                    devs.push((dist(*c, pos_ang[nt]), core.contains(&nt)));
                }
                out.insert(nt, res);
            }
        }

        if kl_relax_ends {
            // RETRACTED — see the doc comment. Reachable only when a caller
            // explicitly opts in.
            let placed_nt: Vec<usize> = halves
                .iter()
                .enumerate()
                .flat_map(|(hi, th)| have(hi, th).into_iter().map(|(_, nt)| nt))
                .collect();
            for &nt in &placed_nt {
                if core.contains(&nt) || !out.contains_key(&nt) {
                    continue;
                }
                let Some(c) = atom(&out[&nt], "C1'").copied() else {
                    continue;
                };
                let shift = rnatwine_core::geom::sub(pos_ang[nt], c);
                if rnatwine_core::geom::norm(shift) <= KL_END_RELAX_MIN_ANG {
                    continue;
                }
                for (_, v) in out.get_mut(&nt).expect("present") {
                    *v = [v[0] + shift[0], v[1] + shift[1], v[2] + shift[2]];
                }
            }
            devs = placed_nt
                .iter()
                .filter(|nt| out.contains_key(nt))
                .filter_map(|&nt| {
                    atom(&out[&nt], "C1'").map(|c| (dist(*c, pos_ang[nt]), core.contains(&nt)))
                })
                .collect();
        }

        let outer: Vec<f64> = devs.iter().filter(|(_, inc)| !inc).map(|(d, _)| *d).collect();
        rep.push(KlPlacement {
            key: key.clone(),
            unit: unit_of(key),
            note: None,
            skipped_gap_ang: None,
            iface_rmsd: Some(rms),
            outer_dev_mean: if outer.is_empty() {
                None
            } else {
                Some(outer.iter().sum::<f64>() / outer.len() as f64)
            },
            worst_dev: devs
                .iter()
                .map(|(d, _)| *d)
                .fold(None, |m: Option<f64>, d| Some(m.map_or(d, |x| x.max(d)))),
            n_nt: devs.len(),
        });
    }
    (out, rep)
}

/// The A:A pair as the library builds it: two residues centered on their midpoint.
///
/// `None` when the design has no in-run A:A; which endpoint pairs depends on
/// strand direction from the design's own bulge detection.
#[must_use]
pub fn aa_pair_template(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
    flank_motif: bool,
) -> Option<(Residue, Residue)> {
    let p_nm = Positions::from_rows(
        &pos_ang.iter().map(|v| [v[0] / 10.0, v[1] / 10.0, v[2] / 10.0]).collect::<Vec<_>>(),
    );
    let register = kl_unit_register(case, pos_ang, variants, flank_motif);
    let (refu, halves) = kl_reference_unit(case, pos_ang, seq, variants, &register, flank_motif)?;
    if refu.is_empty() {
        return None;
    }
    // The reference unit is keyed by library residue; the bulge search works in
    // nucleotides, so keep the reference loop's own map from one to the other.
    let at: BTreeMap<usize, (usize, i32)> = halves
        .iter()
        .enumerate()
        .flat_map(|(hi, h)| h.iter().map(move |&(rn, nt)| (nt, (hi, rn))))
        .collect();
    let bp: BTreeSet<(usize, usize)> =
        klm::bulge_pairs(&p_nm, &case.pairs, klm::NONCANONICAL_PAIR_TOL_NM)
            .into_iter()
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect();
    let mut ends: BTreeSet<usize> = BTreeSet::new();
    for h in &halves {
        if let Some(&(_, f)) = h.first() {
            ends.insert(f);
        }
        if let Some(&(_, l)) = h.last() {
            ends.insert(l);
        }
    }
    let (ia, ib) = bp.iter().find(|(a, b)| ends.contains(a) && ends.contains(b)).copied()?;

    // `refu[i]` is keyed by base variant, not by atom name. An A:A bulge wants
    // the "A" variant.
    let variant = |i: usize| -> Option<&Residue> {
        let e = refu.get(at.get(&i)?)?;
        e.get("A").or_else(|| e.values().next())
    };
    let ra = variant(ia)?;
    let rb = variant(ib)?;
    let ca = *atom_either(ra, "C1'")?;
    let cb = *atom_either(rb, "C1'")?;
    let mid = [0.5 * (ca[0] + cb[0]), 0.5 * (ca[1] + cb[1]), 0.5 * (ca[2] + cb[2])];
    let centre = |r: &Residue| -> Residue {
        r.iter().map(|(a, v)| (a.clone(), [v[0] - mid[0], v[1] - mid[1], v[2] - mid[2]])).collect()
    };
    Some((centre(ra), centre(rb)))
}

/// Place A:A symmetric bulges as one more A-form base pair.
///
/// Generated as a 3-bp duplex superposed on flanking pairs; the pair's internal
/// geometry is then replaced by the library template using residue A only.
pub fn place_aa_bulges(
    case: &RelaxationCase,
    placed: &Placed,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
    flank_motif: bool,
) -> Result<Placed> {
    let aa_tmpl = aa_pair_template(case, pos_ang, seq, variants, flank_motif);

    // `bulge_pairs` never reads a `segments` parameter, so none is passed.
    let bp = klm::bulge_pairs(&case.pos_built, &case.pairs, klm::NONCANONICAL_PAIR_TOL_NM);
    if bp.is_empty() {
        return Ok(Placed::new());
    }
    let mut paired: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in &case.pairs {
        paired.insert(a, b);
        paired.insert(b, a);
    }

    let mut out = Placed::new();
    for (a, b) in bp {
        if placed.contains_key(&a) && placed.contains_key(&b) {
            continue;
        }
        // Neighbours along each strand that are placed and paired to each other.
        let mut anchors: Vec<(usize, usize)> = Vec::new();
        for (da, db) in [(-1i64, 1i64), (1, -1)] {
            let (Ok(ia), Ok(ib)) = (usize::try_from(a as i64 + da), usize::try_from(b as i64 + db))
            else {
                continue;
            };
            if placed.contains_key(&ia) && placed.contains_key(&ib) && paired.get(&ia) == Some(&ib)
            {
                anchors.push((ia, ib));
            }
        }
        if anchors.is_empty() {
            continue;
        }
        let mut rows: Vec<(usize, usize)> = vec![anchors[0], (a, b)];
        if anchors.len() > 1 {
            rows.push(anchors[1]);
        }
        rows.sort_by_key(|p| p.0);

        let sa: String = rows
            .iter()
            .map(|&(i, _)| match seq.get(i) {
                Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
                _ => 'A',
            })
            .collect();
        let (ra, rb) = crate::duplex::build_duplex(lib, &sa)?;
        let rb: Vec<Residue> = rb.into_iter().rev().collect();

        // Superposes on every atom shared with what's already placed; typically only one anchor row (two C1' points) is available, fixing axis but not rotation.
        let mut src: Vec<Vec3> = Vec::new();
        let mut dst: Vec<Vec3> = Vec::new();
        for (k, &(i, j)) in rows.iter().enumerate() {
            if !placed.contains_key(&i) || !placed.contains_key(&j) {
                continue;
            }
            for (res, nt) in [(&ra[k], i), (&rb[k], j)] {
                for (at, v) in res {
                    if let Some(w) = atom(&placed[&nt], &prime(at)) {
                        src.push(*v);
                        dst.push(*w);
                    }
                }
            }
        }
        if src.len() < 3 {
            continue;
        }
        let (r, t) = rigid_align(&src, &dst);
        let k_aa = rows
            .iter()
            .position(|&p| p == (a, b))
            .expect("the A:A row is in `rows` by construction");

        let mut pair_res = (ra[k_aa].clone(), rb[k_aa].clone());
        let mut from_template = false;
        // Template applies only where both designed bases are adenine - `bulge_pairs` also matches A:U/A:C geometrically.
        let wa = seq.get(a).copied();
        let wb = seq.get(b).copied();
        if let (Some((ta, tb)), Some('A'), Some('A')) = (&aa_tmpl, wa, wb) {
            let mut gsrc: Vec<Vec3> = Vec::new();
            let mut gdst: Vec<Vec3> = Vec::new();
            for (at, v) in ta {
                if let Some(gv) = atom(&ra[k_aa], &prime(at)).or_else(|| atom(&ra[k_aa], at)) {
                    gsrc.push(*v);
                    gdst.push(*gv);
                }
            }
            if gsrc.len() >= 3 {
                let (rt, tt) = rigid_align(&gsrc, &gdst);
                pair_res = (
                    ta.iter().map(|(at, v)| (at.clone(), xform(&rt, tt, *v))).collect(),
                    tb.iter().map(|(at, v)| (at.clone(), xform(&rt, tt, *v))).collect(),
                );
                from_template = true;
            }
        }

        for (res, nt) in [(&pair_res.0, a), (&pair_res.1, b)] {
            let mut atoms: Residue =
                res.iter().map(|(x, v)| (prime(x), xform(&r, t, *v))).collect();
            // Skip swap for library-template residues; the swap only repairs `build_duplex`'s generated complement.
            if let Some(&want) = seq.get(nt) {
                if matches!(want, 'A' | 'C' | 'G' | 'U') && !from_template {
                    if let Some(fixed) = crate::place::swap_base_ring(&atoms, want, lib) {
                        atoms = fixed;
                    }
                }
            }
            out.insert(nt, atoms);
        }
    }
    Ok(out)
}

/// Rigidly refit each whole-KL body, then relax its six DOF.
///
/// Only nucleotides inside a body move; the interface cannot distort by
/// construction. Uses [`crate::powell::minimize_powell`], a Powell's-method minimizer.
#[must_use]
pub fn refit_kl_bodies(
    placed: &Placed,
    pos_ang: &[Vec3],
    bodies: &BTreeMap<String, Vec<Vec<usize>>>,
) -> (Placed, Vec<KlRefit>) {
    let mut out = Placed::new();
    let mut rep: Vec<KlRefit> = Vec::new();

    for (key, rs) in bodies {
        let nts: Vec<usize> = rs
            .iter()
            .flatten()
            .copied()
            .filter(|nt| placed.get(nt).is_some_and(|r| atom(r, "C1'").is_some()))
            .collect();
        if nts.len() < 3 {
            continue;
        }
        let p0: Vec<Vec3> =
            nts.iter().map(|nt| *atom(&placed[nt], "C1'").expect("filtered above")).collect();
        let t0v: Vec<Vec3> = nts.iter().map(|&nt| pos_ang[nt]).collect();
        let (r0, t0) = rigid_align(&p0, &t0v);
        let pmean = rnatwine_core::linalg::mean(&p0);
        let anchor = xform(&r0, t0, pmean);

        // Flanking bonds: the step entering and leaving each half.
        let mut fl: Vec<(usize, usize)> = Vec::new();
        for r in rs {
            let (first, last) = (r[0], r[r.len() - 1]);
            if let Some(i) = first.checked_sub(1) {
                fl.push((i, first));
            }
            if last + 1 < pos_ang.len() {
                fl.push((last, last + 1));
            }
        }
        let inbody: BTreeSet<usize> = rs.iter().flatten().copied().collect();

        let place_pt = |v: Vec3, dr: &rnatwine_core::linalg::Mat3, dt: Vec3| -> Vec3 {
            let a = xform(&r0, t0, v);
            let b = rnatwine_core::geom::sub(a, anchor);
            let c = rnatwine_core::linalg::mat_vec(dr, b);
            [c[0] + anchor[0] + dt[0], c[1] + anchor[1] + dt[1], c[2] + anchor[2] + dt[2]]
        };

        let mut cost = |p: &[f64]| -> f64 {
            let dr = rotvec_to_matrix([p[0], p[1], p[2]]);
            let dt = [p[3], p[4], p[5]];
            let mut c = 0.0;
            for &(i, j) in &fl {
                let (Some(a), Some(b)) = (placed.get(&i), placed.get(&j)) else {
                    continue;
                };
                let (Some(o3), Some(pp)) = (atom(a, "O3'"), atom(b, "P")) else {
                    continue;
                };
                let pa = if inbody.contains(&i) { place_pt(*o3, &dr, dt) } else { *o3 };
                let pb = if inbody.contains(&j) { place_pt(*pp, &dr, dt) } else { *pp };
                c += (dist(pb, pa) - BOND_TARGET_ANG).powi(2);
            }
            for k in 0..nts.len() {
                let q = place_pt(p0[k], &dr, dt);
                let d = rnatwine_core::geom::sub(q, t0v[k]);
                c += KL_REFIT_SITE_WEIGHT * rnatwine_core::geom::dot(d, d);
            }
            c
        };

        let res = minimize_powell(&mut cost, &[0.0; 6], 1e-3, 1e-4, Some(4000), None);
        let dr = rotvec_to_matrix([res.x[0], res.x[1], res.x[2]]);
        let dt = [res.x[3], res.x[4], res.x[5]];
        for &nt in &inbody {
            if let Some(r) = placed.get(&nt) {
                out.insert(nt, r.iter().map(|(a, v)| (a.clone(), place_pt(*v, &dr, dt))).collect());
            }
        }
        let sq: Vec<f64> = nts
            .iter()
            .filter_map(|nt| {
                out.get(nt).and_then(|r| atom(r, "C1'")).map(|c| {
                    let d = rnatwine_core::geom::sub(*c, pos_ang[*nt]);
                    rnatwine_core::geom::dot(d, d)
                })
            })
            .collect();
        rep.push(KlRefit {
            key: key.clone(),
            n_nt: inbody.len(),
            rot_deg: rnatwine_core::geom::norm([res.x[0], res.x[1], res.x[2]]).to_degrees(),
            shift_ang: rnatwine_core::geom::norm(dt),
            site_rmsd: if sq.is_empty() {
                f64::NAN
            } else {
                (sq.iter().sum::<f64>() / sq.len() as f64).sqrt()
            },
        });
    }
    (out, rep)
}

#[cfg(test)]
#[path = "tests/kl.rs"]
mod tests;
