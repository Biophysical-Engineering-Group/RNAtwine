//! The seven-base-pair kissing-loop export unit: the 18-nucleotide core of PDB 2BJ2 (the
//! minimized average of the 1BJ2 ensemble), each half's seven loop nucleotides and its
//! closing pair, placed half by half from the deposit's atoms.
//!
//! Sites follow the coarse motif (`rnatwine_core::model::kl120_motif`): `I1..I7`, `J1..J7`,
//! then stem I's and stem J's closing pairs. Each half is fitted on the oxRNA sites of its own
//! nine residues, the model's footing, so the solved half-to-half pose is the one written.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::geom::{dist, Vec3};
use rnatwine_core::io::pyfurnace_pk::KissingLoop;
use rnatwine_core::linalg::{rigid_align, rigid_fit};
use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::kissing_loop::KL_STEM_MAX_GAP;
use rnatwine_core::model::kl120_motif::{KL120_MOTIF_COM_SITES_NM, N_BP, N_SITES};
use rnatwine_core::model::kl_motif::stem_closing_sites;

use crate::error::{Error, Result};
use crate::kl::{kl_worst_gap, KlPlacement, KL_FORMED_GAP_MAX_ANG};
use crate::la::xform;
use crate::place::{fit_residual, retype_in_frame, Placed, SOURCE_FIT_TOL_ANG};
use crate::residues::{atom, prime, read_pdb_residues, Residue};

/// The unit's residues, heavy atoms in residue-library names and order, as deposited.
pub const KL120_UNIT_PDB: &str = include_str!("../assets/kl120_unit.pdb");

/// Residues in the asset: chain A 7-15, then chain B 6-14.
pub const KL120_UNIT_NT: usize = N_SITES;

/// Motif site -> asset residue. The asset runs 5'->3' per chain (A7..A15, B6..B14); the
/// motif reads `I1..I7` = A8..A14, `J1..J7` = B13 down to B7, then (A7, A15) and (B6, B14).
pub const SITE_TO_ASSET: [usize; N_SITES] =
    [1, 2, 3, 4, 5, 6, 7, 16, 15, 14, 13, 12, 11, 10, 0, 8, 9, 17];

/// The motif sites of each half, fitted together: its seven loop sites and its closing pair.
pub const HALF_SITES: [[usize; N_BP + 2]; 2] =
    [[0, 1, 2, 3, 4, 5, 6, 14, 15], [7, 8, 9, 10, 11, 12, 13, 16, 17]];

/// Fewest sites a half is fitted on.
pub const MIN_FIT_SITES: usize = 3;

/// The loaded unit, in motif-site order.
#[derive(Debug, Clone)]
pub struct Kl120Unit {
    /// Each site's residue, primed atom names, deposited coordinates.
    pub residues: Vec<Residue>,
    /// Each site's deposited base.
    pub bases: Vec<char>,
    /// Each site's model site, Angstrom: the motif's rest (`kl120_motif`) superposed on the
    /// residues' oxRNA sites (`crate::oxframe::fit`), which it matches to 0.92 A rms.
    pub sites: Vec<Vec3>,
}

/// The unit from [`KL120_UNIT_PDB`].
///
/// # Errors
/// [`Error::Template`] when the asset does not hold 18 residues whose oxRNA frames fit.
pub fn kl120_unit() -> Result<Kl120Unit> {
    let (res, types) = read_pdb_residues(KL120_UNIT_PDB, "")?;
    if res.len() != KL120_UNIT_NT {
        return Err(Error::Template(format!(
            "the KL120 unit asset holds {} residues, not {KL120_UNIT_NT}",
            res.len()
        )));
    }
    let primed: Vec<Residue> =
        res.iter().map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect()).collect();
    let mut out = Kl120Unit { residues: Vec::new(), bases: Vec::new(), sites: Vec::new() };
    for &k in &SITE_TO_ASSET {
        let base = types[k].trim().chars().last().unwrap_or('N');
        let f = crate::oxframe::fit(base, &primed[k]).ok_or_else(|| {
            Error::Template(format!("KL120 unit residue {k} ({base}) has no oxRNA frame"))
        })?;
        out.residues.push(primed[k].clone());
        out.bases.push(base);
        out.sites.push(f.site);
    }
    // The halves are fitted on the model's sites, so the unit carries the model's: the motif's
    // rest superposed on the asset's oxRNA sites. The motif sits on the heavy-atom footing
    // (`kl120_motif`), 0.2-0.6 A wider across each loop pair than oxRNA's centres of mass of
    // the same deposit; fitted on its own oxRNA sites, each half would land that much further
    // from the other and the written loop would open by it. On these, a loop solved at rest is
    // written as the deposit's core.
    let rest: Vec<Vec3> =
        KL120_MOTIF_COM_SITES_NM.iter().map(|p| [10.0 * p[0], 10.0 * p[1], 10.0 * p[2]]).collect();
    let (r, t) = rigid_align(&rest, &out.sites);
    out.sites = rest.iter().map(|&p| xform(&r, t, p)).collect();
    Ok(out)
}

/// Which export unit a loop takes, by its pair count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KlUnitKind {
    /// Six pairs: the library's threaded unit (`crate::kl`), registered on the 6-bp motif.
    Six,
    /// Seven pairs: this module's unit.
    Kl120,
    /// Any other count: the library unit laid onto the loop's runs in order.
    Fallback,
}

impl KlUnitKind {
    /// The dispatch.
    #[must_use]
    pub fn of(n_pairs: usize) -> Self {
        match n_pairs {
            rnatwine_core::model::kl_motif::N_BP => Self::Six,
            N_BP => Self::Kl120,
            _ => Self::Fallback,
        }
    }

    /// A short word for a report.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Six => "6-bp",
            Self::Kl120 => "KL120",
            Self::Fallback => "fallback",
        }
    }
}

/// A seven-pair loop's 18 motif sites as design nucleotides, closing sites `None` where no
/// closing pair is found. `None` when the loop is not seven pairs or its loop nucleotides are
/// not consecutive on both strands, which the site order assumes.
#[must_use]
pub fn kl120_register(
    pairs: &[(usize, usize)],
    kl: &KissingLoop,
) -> Option<[Option<usize>; N_SITES]> {
    if KlUnitKind::of(kl.pairs.len()) != KlUnitKind::Kl120 {
        return None;
    }
    let li: Vec<usize> = kl.pairs.iter().map(|&(a, _)| a).collect();
    let lj: Vec<usize> = kl.pairs.iter().rev().map(|&(_, b)| b).collect();
    let run = |v: &[usize]| v.windows(2).all(|w| w[1] == w[0] + 1);
    if !run(&li) || !run(&lj) {
        return None;
    }
    let stems = stem_closing_sites(pairs, &kl.pairs, KL_STEM_MAX_GAP, N_BP);
    let mut out = [None; N_SITES];
    for (k, &(a, b)) in kl.pairs.iter().enumerate() {
        out[k] = Some(a);
        out[N_BP + k] = Some(b);
    }
    out[2 * N_BP..].copy_from_slice(&stems);
    Some(out)
}

/// A loop placed by [`place_halves`]: residues by nucleotide, each half's fit rms (A), and each
/// placed site's distance from its model site (nucleotide, A).
pub type HalvesPlaced = (Placed, [f64; 2], Vec<(usize, f64)>);

/// One loop's residues: each half fitted on its sites (`at`, Angstrom, by design nucleotide)
/// and its residues carried, their bases retyped to `seq`. Returns the residues by nucleotide,
/// each half's fit rms, and each placed site's distance from its model site.
///
/// # Errors
/// [`Error::Template`] when a half has fewer than [`MIN_FIT_SITES`] sites.
pub fn place_halves(
    unit: &Kl120Unit,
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
                "KL120 half {h}: {} sites to fit, need {MIN_FIT_SITES}",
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

/// Place every formed seven-pair loop of `case` as the KL120 unit; a loop open on the
/// structure being exported is reported and left to the later passes, like the six-pair unit.
///
/// # Errors
/// When the asset does not load.
pub fn place_kl120_units(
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
        .filter(|kl| !crate::aform_unit::is_aform(case, &kl.key))
        .filter_map(|kl| kl120_register(&case.pairs, kl).map(|r| (kl, r)))
        .collect();
    if regs.is_empty() {
        return Ok((out, rep));
    }
    let unit = kl120_unit()?;
    for (kl, reg) in regs {
        let gap = kl_worst_gap(case, &kl.key, pos_ang);
        let mut p = KlPlacement {
            key: kl.key.clone(),
            unit: KlUnitKind::Kl120.as_str(),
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
                let closing: Vec<f64> = devs
                    .iter()
                    .filter(|(nt, _)| reg[2 * N_BP..].contains(&Some(*nt)))
                    .map(|&(_, d)| d)
                    .collect();
                p.iface_rmsd = Some(0.5 * (rms[0] + rms[1]));
                p.outer_dev_mean = (!closing.is_empty())
                    .then(|| closing.iter().sum::<f64>() / closing.len() as f64);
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

/// The placed cores (`placed`, design nucleotides) whose sites no longer sit where an imported
/// design read them, as one rigid body over all of the core's placed sites: a join between
/// copies, whose halves were read apart, or a loop the relax reshaped. The input's own atoms
/// do not replace these residues; a core whose every site still sits as read (residual at most
/// [`SOURCE_FIT_TOL_ANG`]) is left to them, so an unrelaxed import writes its own atoms.
#[must_use]
pub fn cores_off_source(
    case: &RelaxationCase,
    placed: &BTreeSet<usize>,
    built_ang: &[Vec3],
    pos_ang: &[Vec3],
) -> BTreeSet<usize> {
    let mut out = BTreeSet::new();
    for kl in &case.kissing_loops {
        let Some(reg) = kl120_register(&case.pairs, kl) else { continue };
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

/// Backbone atoms the core comparisons read: sugar-phosphate heavy atoms, base-independent.
pub const CORE_BACKBONE: [&str; 12] =
    ["P", "O1P", "O2P", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"];

/// Backbone rms of 18 residues, in motif-site order, against the unit after superposition,
/// Angstrom; `None` when an atom is missing.
#[must_use]
pub fn core_rms(unit: &Kl120Unit, residues: &[Residue]) -> Option<f64> {
    if residues.len() != N_SITES {
        return None;
    }
    let (mut p, mut q) = (Vec::new(), Vec::new());
    for (s, r) in residues.iter().enumerate() {
        for name in CORE_BACKBONE {
            p.push(*atom(r, name)?);
            q.push(*atom(&unit.residues[s], name)?);
        }
    }
    Some(rigid_fit(&p, &q).2)
}

#[cfg(test)]
#[path = "tests/kl120_unit.rs"]
mod tests;
