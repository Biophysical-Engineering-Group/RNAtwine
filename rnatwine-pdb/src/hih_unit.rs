//! The hand-in-hand export unit: 16 residues of PDB 7JQQ (interface K>L, the medoid of the
//! five), each half's kissing nucleotides and flank or stem pairs, placed half by half.
//!
//! Sites follow the coarse motif (`rnatwine_core::model::hih_motif`): `I1..I4`, `J1..J4`, the
//! bulge's two flank pairs, the hairpin's two stem pairs. Each half is fitted on the oxRNA sites
//! of its own residues, so the solved half-to-half pose is the one written.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::geom::{dist, Vec3};
use rnatwine_core::io::pyfurnace_pk::KissingLoop;
use rnatwine_core::linalg::{rigid_align, rigid_fit};
use rnatwine_core::model::build::{RelaxationCase, Strand};
use rnatwine_core::model::hih_motif::{self, HIH_MOTIF_COM_SITES_NM, N_BP, N_LOOP, N_SITES};

use crate::error::{Error, Result};
use crate::kl::{kl_worst_gap, KlPlacement, KL_FORMED_GAP_MAX_ANG};
use crate::la::xform;
use crate::place::{fit_residual, retype_in_frame, Placed, SOURCE_FIT_TOL_ANG};
use crate::residues::{prime, read_pdb_residues, Residue};

/// The unit's residues, heavy atoms in residue-library names and order, as deposited.
pub const HIH_UNIT_PDB: &str = include_str!("../assets/hih_unit.pdb");

/// Residues in the asset: chain A G39, A45-C49, G62, C64, then chain B G78, A79, G82-U85, U87,
/// C88, each chain 5'->3'.
pub const HIH_UNIT_NT: usize = N_SITES;

/// Motif site -> asset residue: `I1..I4` = A45..A48, `J1..J4` = B85 down to B82, then (A39,
/// A64), (A49, A62), (B79, B87), (B78, B88).
pub const SITE_TO_ASSET: [usize; N_SITES] = [1, 2, 3, 4, 13, 12, 11, 10, 0, 7, 5, 6, 9, 14, 8, 15];

/// The motif sites of each half, fitted together: the bulge side's four kissing sites and two
/// flank pairs, then the hairpin side's four and its two stem pairs.
pub const HALF_SITES: [[usize; 8]; 2] = [[0, 1, 2, 3, 8, 9, 10, 11], [4, 5, 6, 7, 12, 13, 14, 15]];

/// Fewest sites a half is fitted on.
pub const MIN_FIT_SITES: usize = 3;

/// The loaded unit, in motif-site order.
#[derive(Debug, Clone)]
pub struct HihUnit {
    /// Each site's residue, primed atom names, deposited coordinates.
    pub residues: Vec<Residue>,
    /// Each site's deposited base.
    pub bases: Vec<char>,
    /// Each site's model site, Angstrom: the motif's rest superposed on the residues' oxRNA
    /// sites (`crate::oxframe::fit`).
    pub sites: Vec<Vec3>,
}

/// The unit from [`HIH_UNIT_PDB`].
///
/// # Errors
/// [`Error::Template`] when the asset does not hold 16 residues whose oxRNA frames fit.
pub fn hih_unit() -> Result<HihUnit> {
    let (res, types) = read_pdb_residues(HIH_UNIT_PDB, "")?;
    if res.len() != HIH_UNIT_NT {
        return Err(Error::Template(format!(
            "the hih unit asset holds {} residues, not {HIH_UNIT_NT}",
            res.len()
        )));
    }
    let primed: Vec<Residue> =
        res.iter().map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect()).collect();
    let mut out = HihUnit { residues: Vec::new(), bases: Vec::new(), sites: Vec::new() };
    for &k in &SITE_TO_ASSET {
        let base = types[k].trim().chars().last().unwrap_or('N');
        let f = crate::oxframe::fit(base, &primed[k]).ok_or_else(|| {
            Error::Template(format!("hih unit residue {k} ({base}) has no oxRNA frame"))
        })?;
        out.residues.push(primed[k].clone());
        out.bases.push(base);
        out.sites.push(f.site);
    }
    // The halves are fitted on the model's sites, so the unit carries the motif's rest
    // superposed on its own oxRNA sites: a loop solved at rest is written as the deposit.
    let rest: Vec<Vec3> =
        HIH_MOTIF_COM_SITES_NM.iter().map(|p| [10.0 * p[0], 10.0 * p[1], 10.0 * p[2]]).collect();
    let (r, t) = rigid_align(&rest, &out.sites);
    out.sites = rest.iter().map(|&p| xform(&r, t, p)).collect();
    Ok(out)
}

/// A hand-in-hand loop's 16 motif sites as design nucleotides, flank and stem sites `None`
/// where the design lacks the template's topology. `None` when `case` does not put loop `kl`
/// on the hih motif, or its halves are not runs of four.
#[must_use]
pub fn hih_register(case: &RelaxationCase, kl: &KissingLoop) -> Option<[Option<usize>; N_SITES]> {
    let refs = case.kl_motif.as_ref()?.loops.get(&kl.key)?;
    if refs.source != hih_motif::SOURCE {
        return None;
    }
    register_with(&case.pairs, kl, refs.hairpin.unwrap_or(Strand::J))
}

/// [`hih_register`] for a loop whose hairpin half is `hairpin`, on the stem pairs `pairs`.
#[must_use]
pub fn register_with(
    pairs: &[(usize, usize)],
    kl: &KissingLoop,
    hairpin: Strand,
) -> Option<[Option<usize>; N_SITES]> {
    if kl.pairs.len() != N_BP {
        return None;
    }
    let ends = hih_motif::terminal_sites(pairs, &kl.pairs, hairpin).ok()?;
    let mut out = [None; N_SITES];
    for (s, nt) in hih_motif::loop_nucleotides(&kl.pairs, hairpin).into_iter().enumerate() {
        out[s] = Some(nt);
    }
    out[N_LOOP..].copy_from_slice(&ends);
    Some(out)
}

/// A loop placed by [`place_halves`]: residues by nucleotide, each half's fit rms (A), and each
/// placed site's distance from its model site (nucleotide, A).
pub type HalvesPlaced = (Placed, [f64; 2], Vec<(usize, f64)>);

/// One loop's residues: each half fitted on its sites (`at`, Angstrom, by design nucleotide)
/// and its residues carried, their bases retyped to `seq`.
///
/// # Errors
/// [`Error::Template`] when a half has fewer than [`MIN_FIT_SITES`] sites.
pub fn place_halves(
    unit: &HihUnit,
    register: &[Option<usize>; N_SITES],
    at: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<HalvesPlaced> {
    let mut out = Placed::new();
    let mut rms = [0.0; 2];
    let mut devs = Vec::new();
    for (h, sites) in HALF_SITES.iter().enumerate() {
        let sel: Vec<(usize, usize)> = sites
            .iter()
            .filter_map(|&s| register[s].filter(|&nt| nt < at.len()).map(|nt| (s, nt)))
            .collect();
        if sel.len() < MIN_FIT_SITES {
            return Err(Error::Template(format!(
                "hih half {h}: {} sites to fit, need {MIN_FIT_SITES}",
                sel.len()
            )));
        }
        let src: Vec<Vec3> = sel.iter().map(|&(s, _)| unit.sites[s]).collect();
        let dst: Vec<Vec3> = sel.iter().map(|&(_, nt)| at[nt]).collect();
        let (r, t, e) = rigid_fit(&src, &dst);
        rms[h] = e;
        for &(s, nt) in &sel {
            let placed: Residue =
                unit.residues[s].iter().map(|(a, v)| (a.clone(), xform(&r, t, *v))).collect();
            let want = seq.get(nt).map_or(unit.bases[s], |c| c.to_ascii_uppercase());
            let want = if want == 'T' { 'U' } else { want };
            let res = if matches!(want, 'A' | 'C' | 'G' | 'U') {
                retype_in_frame(&placed, want, lib)
            } else {
                placed
            };
            devs.push((nt, dist(xform(&r, t, unit.sites[s]), at[nt])));
            out.insert(nt, res);
        }
    }
    Ok((out, rms, devs))
}

/// Place every formed hand-in-hand loop of `case` as the unit; a loop open on the structure
/// being exported is reported and left to the later passes, like the other loop units.
///
/// # Errors
/// When the asset does not load.
pub fn place_hih_units(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<(Placed, Vec<KlPlacement>)> {
    let mut out = Placed::new();
    let mut rep = Vec::new();
    let regs: Vec<(&KissingLoop, [Option<usize>; N_SITES])> = case
        .kissing_loops
        .iter()
        .filter_map(|kl| hih_register(case, kl).map(|r| (kl, r)))
        .collect();
    if regs.is_empty() {
        return Ok((out, rep));
    }
    let unit = hih_unit()?;
    for (kl, reg) in regs {
        let gap = kl_worst_gap(case, &kl.key, pos_ang);
        let mut p = KlPlacement {
            key: kl.key.clone(),
            unit: "hih",
            note: None,
            skipped_gap_ang: None,
            iface_rmsd: None,
            outer_dev_mean: None,
            worst_dev: None,
            n_nt: 0,
        };
        if gap > KL_FORMED_GAP_MAX_ANG {
            p.skipped_gap_ang = Some(gap);
            rep.push(p);
            continue;
        }
        match place_halves(&unit, &reg, pos_ang, seq, lib) {
            Ok((got, rms, devs)) => {
                let outer: Vec<f64> = devs
                    .iter()
                    .filter(|(nt, _)| reg[N_LOOP..].contains(&Some(*nt)))
                    .map(|&(_, d)| d)
                    .collect();
                p.iface_rmsd = Some(0.5 * (rms[0] + rms[1]));
                p.outer_dev_mean =
                    (!outer.is_empty()).then(|| outer.iter().sum::<f64>() / outer.len() as f64);
                p.worst_dev = devs.iter().map(|&(_, d)| d).reduce(f64::max);
                p.n_nt = got.len();
                out.extend(got);
            }
            Err(e) => p.note = Some(format!("{e}; left to the later passes")),
        }
        rep.push(p);
    }
    Ok((out, rep))
}

/// The placed units (`placed`, design nucleotides) whose sites no longer sit where an imported
/// design read them, each unit one rigid body over its placed sites, as
/// [`crate::kl120_unit::cores_off_source`] does for the seven-pair core. The input's own atoms
/// do not replace these residues, so a unit is never written half from the input.
#[must_use]
pub fn cores_off_source(
    case: &RelaxationCase,
    placed: &BTreeSet<usize>,
    built_ang: &[Vec3],
    pos_ang: &[Vec3],
) -> BTreeSet<usize> {
    let mut out = BTreeSet::new();
    for kl in &case.kissing_loops {
        let Some(reg) = hih_register(case, kl) else { continue };
        let nts: Vec<usize> =
            reg.iter().flatten().copied().filter(|nt| placed.contains(nt)).collect();
        if nts.is_empty() {
            continue;
        }
        let then: Option<Vec<Vec3>> = nts.iter().map(|&i| built_ang.get(i).copied()).collect();
        let now: Option<Vec<Vec3>> = nts.iter().map(|&i| pos_ang.get(i).copied()).collect();
        let as_read = match (then, now) {
            (Some(a), Some(b)) => fit_residual(&a, &b) <= SOURCE_FIT_TOL_ANG,
            _ => false,
        };
        if !as_read {
            out.extend(nts);
        }
    }
    out
}

#[cfg(test)]
#[path = "tests/hih_unit.rs"]
mod tests;
