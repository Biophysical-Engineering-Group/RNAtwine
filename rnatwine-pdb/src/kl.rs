//! Kissing-loop and bulge placement, and the whole-body rigid refit.
//!
//! Python: the middle third of `io/pdb.py`.
//!
//! # A kissing loop is placed as ONE rigid unit, from the library
//!
//! Not per half, and not as a generated duplex. The 6-bp interface pairs drive
//! the superposition, so the loop keeps the library's own two-fold interface
//! geometry exactly and the accumulated difference from the coarse trace appears
//! at the OUTER ends, where the KL meets its parent helix through a nicked
//! junction. That is a deliberate trade: the interface is the geometry cryo-EM
//! constrains, the nick is where a 1-4 A discrepancy does least harm, and a
//! whole-body rigid transform cannot distort the interface at all — by
//! construction, which is what makes [`refit_kl_bodies`] safe to run afterwards.

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::analysis::helixfit::kabsch;
use rnatwine_core::geom::{dist, Positions, Vec3};
use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::kissing_loop as klm;

use crate::error::Result;
use crate::la::{rotvec_to_matrix, xform};
use crate::place::Placed;
use crate::powell::minimize_powell;
use crate::residues::{atom, atom_either, prime, Residue};

/// Kissing-loop motifs: `(library chain, first residue index, residue count)`.
///
/// Python: `io/pdb.py::KL_MOTIFS`, per RNAbuild.pl's builder loops. Internal
/// backbone bonds are O3'-P 1.58-1.62 A; the first bond in some entries is an
/// anchor superposition rather than a chain bond.
///
/// `stack_atoms` must **not** build these as ideal duplex stacks; the KL loop
/// geometry is a different object.
pub const KL_MOTIFS: [(&str, char, usize, usize); 10] = [
    ("180KL", 'K', 2, 11),     // add_KL,        13-residue chain
    ("120KL", 'L', 2, 7),      // add_KLbend,     9 residues
    ("bKL_a", 'V', 1, 11),     // add_bkla,      11 residues
    ("bKL_b", 'W', 1, 4),      // add_bklb,       4 residues
    ("alphaKL_a", 'I', 1, 17), // add_APKa,      17 residues
    ("alphaKL_b", 'J', 1, 8),  // add_APKb,       8 residues
    ("90KL_a", 'G', 1, 9),     // add_ninetya,    9 residues
    ("90KL_b", 'Z', 1, 4),     // add_ninetyb,    4 residues
    ("tetraloop", 'T', 1, 5),  // add_tetraloop, GNRA
    ("tetraloop_uucg", 'U', 1, 5),
];

/// Look a motif up by name. Python: `KL_MOTIFS.get(name)`.
#[must_use]
pub fn kl_motif(name: &str) -> Option<(char, usize, usize)> {
    KL_MOTIFS
        .iter()
        .find(|(n, _, _, _)| *n == name)
        .map(|&(_, c, i, k)| (c, i, k))
}

/// Chain K is the sequence-threaded KL unit. Python: `KL_UNIT_CHAIN`.
///
/// All four bases at residues 2-12 with bit-identical backbone; residues 1 and
/// 13 are single-type anchors. It must be placed as a whole continuous unit
/// (O3'-P 1.60 A, residues 2..12), never assembled from separate pieces.
pub const KL_UNIT_CHAIN: char = 'K';

/// Chain K residue number of the first nucleotide of a design KL half — the
/// outer A:A bulge member. Python: `KL_UNIT_FIRST_RES`.
///
/// Determined empirically upstream: RMSD 1.74 A, forward direction, margin
/// factor 1.8 over the next candidate. **Must not be recalibrated** without also
/// checking `kl_unit_runs`' boundaries, which depend on it.
pub const KL_UNIT_FIRST_RES: i32 = 3;

/// A KL counts as FORMED when its worst pair gap is at or below this.
///
/// Python: `KL_FORMED_GAP_MAX_ANG`. Compare `model/kissing_loop.KL_FORMED_MAX_NM`.
pub const KL_FORMED_GAP_MAX_ANG: f64 = 15.0;

/// Distance of an outer KL nucleotide from its coarse site above which
/// `kl_relax_ends` would translate it onto that site. Python:
/// `KL_END_RELAX_MIN_ANG`.
///
/// Threshold from the measured split: run centres sit 0.39-0.89 A from coarse
/// sites, drifting ends 2.5-11.75 A.
pub const KL_END_RELAX_MIN_ANG: f64 = 2.0;

/// Weight on coarse-site fidelity relative to flanking-bond closure in the
/// refit cost. Python: `KL_REFIT_SITE_WEIGHT`.
///
/// `cost = sum(bond error^2) + w * sum(site error^2)`. Must be 1.0 — not 0.05,
/// not 4.0. Calibrated upstream for stiffened junctions; other values increase
/// clashes or over-freeze bodies.
pub const KL_REFIT_SITE_WEIGHT: f64 = 1.0;

/// A:A pair separation from the library motif, Angstrom. Python: `AA_LIB_SEP_ANG`.
///
/// The A:A pair must use the library values, **not** `build_duplex`'s
/// Watson-Crick geometry: the generator gives this pair C1'-C1' 10.86 A at a
/// 76.0 deg glycosidic angle, where the 180KL motif places it at 13.11 A and
/// 19.2 deg. The coarse model's own 10.22 A convention is intentional and
/// separate from both.
pub const AA_LIB_SEP_ANG: f64 = 13.11;

/// A:A glycosidic angle from the library motif, degrees. Python: `AA_LIB_GLYC_DEG`.
pub const AA_LIB_GLYC_DEG: f64 = 19.2;

/// Ideal O3'-P bond the refit drives flanking bonds toward. Python: `BOND_TARGET_ANG`.
pub const BOND_TARGET_ANG: f64 = 1.60;

/// The reference unit: per design-index, per base variant, the atoms.
pub type RefUnit = BTreeMap<usize, BTreeMap<String, Residue>>;

/// Per-KL diagnostics from [`place_kl_rigid`].
#[derive(Debug, Clone, PartialEq)]
pub struct KlPlacement {
    /// The loop's assignment key.
    pub key: String,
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
/// Python: `io/pdb.py::kl_unit_runs`. Delegated to
/// [`rnatwine_core::model::kissing_loop::kl_unit_runs`], which Phase 1 ported
/// and holds under fixture parity — the two Python functions are the same code,
/// and duplicating it here would be a second copy that can drift.
///
/// Note the unit conversion: core works in nm and `io/pdb.py` in Angstrom.
#[must_use]
pub fn kl_unit_runs(case: &RelaxationCase, pos_ang: &[Vec3]) -> Vec<Vec<usize>> {
    // Python reads `case.pos_built` here — NOT `pos_ang`. The `pos_ang`
    // parameter is used only to clamp the index range. Reproduced: passing the
    // export coordinates would change which bulge pairs are detected and so
    // which nucleotides each half claims.
    let _ = pos_ang;
    klm::kl_unit_runs(&case.pos_built, &case.pairs, &case.kissing_loops)
}

/// `kl_key -> [half_run, ...]`. Python: `io/pdb.py::_kl_halves`.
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
/// Python: `io/pdb.py::kl_bodies`. A body is both halves of one KL.
/// Transforming a body rigidly cannot change its two-fold interface, which is
/// why [`refit_kl_bodies`] is safe: the geometry cryo-EM says is invariant is
/// invariant under the operation by construction.
///
/// Differs from [`kl_halves`] in one way that matters: a run touching more than
/// one KL key is DROPPED here (`if len(keys) == 1`), where `kl_halves` takes the
/// first key found.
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

/// Worst rung gap of one KL, Angstrom, measured on the structure BEING EXPORTED.
///
/// Python: `io/pdb.py::_kl_worst_gap`.
///
/// # The bug the `pos_ang` parameter fixes
///
/// This read `case.pos_built` unconditionally, so the formed/open gate in
/// [`place_kl_rigid`] judged a loop by the BUILT geometry rather than the
/// relaxed structure it was handed. Python records, on 6HBC_revised: loop 1 has a built
/// gap of 24.0 A and a relaxed gap of 10.8 A. Against a 15.0 A threshold that is
/// a loop the SOLVER CLOSED which the exporter called open — so it was skipped
/// by the rigid library placement and built as a generated A-form duplex
/// instead. Its two halves measured 4.68 and 4.50 A rigid-body residual against
/// the library unit, against 0.21 A for halves placed properly.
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

/// C1' of a per-position variant dict. Python: `io/pdb.py::_ref_c1`.
///
/// Backbone is variant-independent, so any variant works; the sorted order makes
/// the choice deterministic.
fn ref_c1(by_base: &BTreeMap<String, Residue>) -> Option<Vec3> {
    by_base.values().find_map(|r| atom(r, "C1'").copied())
}

/// One rigid whole-KL reference object, in library geometry.
///
/// Python: `io/pdb.py::kl_reference_unit`. Built by placing chain K on both
/// halves of a reference KL, taken from whichever coordinates the caller passes.
/// Returns `(atoms_by_reference_index, (half_a, half_b))`.
///
/// Every base variant is kept, transformed into the reference frame: they share
/// backbone and sugar coordinates, so this costs 4 x 9 residues of storage and
/// lets the placer honour each target loop's own sequence. Without that,
/// building one reference from one loop's sequence and reusing it stamped that
/// loop's bases onto all 21 KLs of the nanopore, producing 59 residues with a
/// pyrimidine ring labelled A or G — a purine with no N9, which is what a viewer
/// shows as a missing glycosidic bond.
#[must_use]
pub fn kl_reference_unit(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
) -> Option<(RefUnit, [Vec<usize>; 2])> {
    let k = variants.get(&KL_UNIT_CHAIN)?;
    if k.is_empty() {
        return None;
    }
    let rns: Vec<i32> = k.keys().copied().collect();
    let k0 = rns.iter().position(|&r| r == KL_UNIT_FIRST_RES)?;

    let groups = kl_halves(case, pos_ang);
    // Prefer a CLOSED loop as the reference: its halves sit at the library
    // interface.
    let mut best: Option<(f64, Vec<Vec<usize>>)> = None;
    for (key, hs) in &groups {
        if hs.len() != 2 {
            continue;
        }
        let gap = kl_worst_gap(case, key, pos_ang);
        if best.as_ref().is_none_or(|b| gap < b.0) {
            best = Some((gap, hs.clone()));
        }
    }
    let (_, hs) = best?;

    let mut refu: RefUnit = BTreeMap::new();
    for run in &hs {
        let use_rns: Vec<i32> = rns.iter().skip(k0).take(run.len()).copied().collect();
        // Select the variant by the DESIGN's base at this nucleotide; the
        // backbone is variant-independent so the superposition is unaffected.
        let pick = |rn: i32, nt: usize| -> &Residue {
            let by_b = &k[&rn];
            let want = seq
                .get(nt)
                .map_or('G', |c| c.to_ascii_uppercase())
                .to_string();
            let want = if want == "T" { "U".to_string() } else { want };
            by_b.get(&want)
                .unwrap_or_else(|| by_b.values().next().expect("a variant exists"))
        };

        let mut src: Vec<Vec3> = Vec::new();
        let mut dst: Vec<Vec3> = Vec::new();
        for (i, &rn) in use_rns.iter().enumerate() {
            if i >= run.len() {
                continue;
            }
            let v = pick(rn, run[i]);
            if let Some(c) = atom(v, "C1'") {
                src.push(*c);
                dst.push(pos_ang[run[i]]);
            }
        }
        if src.len() < 3 {
            return None;
        }
        let (r, t, _) = kabsch(&src, &dst);
        for (i, &rn) in use_rns.iter().take(src.len()).enumerate() {
            let by_b: BTreeMap<String, Residue> = k[&rn]
                .iter()
                .map(|(b, atoms)| {
                    (
                        b.clone(),
                        atoms
                            .iter()
                            .map(|(a, v)| (prime(a), xform(&r, t, *v)))
                            .collect(),
                    )
                })
                .collect();
            refu.insert(run[i], by_b);
        }
    }
    Some((refu, [hs[0].clone(), hs[1].clone()]))
}

/// Place each formed KL as ONE rigid library unit, aligned on its interface.
///
/// Python: `io/pdb.py::place_kl_rigid`. Returns `(atoms, per_kl_report)`.
///
/// Skips loops that are not formed: a formed-KL template does not apply to a
/// loop the design leaves open, and forcing it there would invent an interface
/// that is not there.
///
/// # The reference must come from geometry where the motif is actually FORMED
///
/// Python's earlier version passed `case.pos_built` always. `kl_reference_unit`
/// then picks the tightest loop it can find — but on a design whose loops are
/// ALL OPEN at built the tightest is still splayed, so the "library reference"
/// was an unformed pair. On Origami_base_plus11 (single KL, 35.0 A at built,
/// closing to 10.3 A on relaxation) the placer superposed that splayed reference
/// onto the closed loop, reported its own failure (iface_rmsd 14.97 A, worst_dev
/// 21.35 A) and then placed the unit anyway, 15.2 A from where the coarse
/// structure puts it, as a coherent whole-unit translation. The viewer looked
/// right because the coarse structure was right; only the PDB was wrong.
///
/// So `pos_ang` is tried first and built geometry is the fallback, with the
/// candidate accepted only if some loop in it is actually formed.
///
/// # `kl_relax_ends` is RETRACTED and defaults off
///
/// It fixes overlaps by breaking flanking-nucleotide-to-rung bonds instead:
/// backbone in-tolerance drops from 97.1% to 94.7% on 6HBC. Overlaps are a cost
/// of the junction correction, not a bug to relax away. The parameter exists
/// only because it cannot be removed without changing the signature; it must
/// never default on.
#[must_use]
pub fn place_kl_rigid(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
    kl_relax_ends: bool,
) -> (Placed, Vec<KlPlacement>) {
    // Choose the reference source: the exported coordinates when they contain a
    // formed loop, else the built ones.
    let built_ang: Vec<Vec3> = case
        .pos_built
        .rows()
        .map(|v| [v[0] * 10.0, v[1] * 10.0, v[2] * 10.0])
        .collect();
    let mut ref_src: &[Vec3] = pos_ang;
    for cand in [pos_ang, &built_ang[..]] {
        let Some((_r, h)) = kl_reference_unit(case, cand, seq, variants) else {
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
    let Some((refu, [h0, h1])) = kl_reference_unit(case, ref_src, seq, variants) else {
        return (Placed::new(), Vec::new());
    };

    let groups = kl_halves(case, pos_ang);
    let kl_pairs: BTreeMap<String, Vec<(usize, usize)>> = case
        .kissing_loops
        .iter()
        .map(|kl| (kl.key.clone(), kl.pairs.clone()))
        .collect();

    let mut out = Placed::new();
    let mut rep: Vec<KlPlacement> = Vec::new();

    for (key, hs) in &groups {
        if hs.len() != 2 {
            continue;
        }
        // Judged on `pos_ang`, the structure being exported. See kl_worst_gap.
        let gap = kl_worst_gap(case, key, pos_ang);
        if gap > KL_FORMED_GAP_MAX_ANG {
            rep.push(KlPlacement {
                key: key.clone(),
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

        // Reference index -> target index, half by half.
        let mut m: BTreeMap<usize, usize> = BTreeMap::new();
        for (rh, th) in [(&h0, &hs[0]), (&h1, &hs[1])] {
            for k in 0..rh.len().min(th.len()) {
                m.insert(rh[k], th[k]);
            }
        }

        // Fit each half INDEPENDENTLY on the solved coordinates. A KL must keep
        // exact library geometry per half (it is a rigid motif) while the
        // half-to-half interface the solver produced is preserved — a single
        // whole-unit fit would overwrite that with the library's own.
        let mut fits: Vec<(rnatwine_core::linalg::Mat3, Vec3, f64)> = Vec::new();
        for th in [&hs[0], &hs[1]] {
            let tset: BTreeSet<usize> = th.iter().copied().collect();
            let sel: Vec<(usize, usize)> = refu
                .keys()
                .filter_map(|&r| {
                    m.get(&r)
                        .filter(|nt| core.contains(nt) && tset.contains(nt))
                        .map(|&nt| (r, nt))
                })
                .collect();
            if sel.len() < 3 {
                fits.clear();
                break;
            }
            let src: Vec<Vec3> = sel.iter().filter_map(|&(r, _)| ref_c1(&refu[&r])).collect();
            let dst: Vec<Vec3> = sel.iter().map(|&(_, nt)| pos_ang[nt]).collect();
            if src.len() != dst.len() {
                fits.clear();
                break;
            }
            fits.push(kabsch(&src, &dst));
        }

        let mut half_of: BTreeMap<usize, usize> = BTreeMap::new();
        let (r0, t0, rms) = if fits.is_empty() {
            // A half had fewer than 3 interface pairs to fit alone: keep the old
            // whole-unit fit.
            let src: Vec<Vec3> = refu
                .keys()
                .filter(|&&r| m.get(&r).is_some_and(|nt| core.contains(nt)))
                .filter_map(|&r| ref_c1(&refu[&r]))
                .collect();
            let dst: Vec<Vec3> = refu
                .keys()
                .filter(|&&r| m.get(&r).is_some_and(|nt| core.contains(nt)))
                .map(|r| pos_ang[m[r]])
                .collect();
            if src.len() < 3 || src.len() != dst.len() {
                continue;
            }
            kabsch(&src, &dst)
        } else {
            for (hi, th) in [&h0, &h1].into_iter().enumerate() {
                for &r in th {
                    half_of.insert(r, hi);
                }
            }
            let mean = fits.iter().map(|f| f.2).sum::<f64>() / fits.len() as f64;
            (fits[0].0, fits[0].1, mean)
        };

        let mut devs: Vec<(f64, bool)> = Vec::new();
        for (&r, byb) in &refu {
            let Some(&nt) = m.get(&r) else { continue };
            // BASE PER TARGET, not per reference — see kl_reference_unit.
            let want = seq
                .get(nt)
                .map_or('G', |c| c.to_ascii_uppercase())
                .to_string();
            let want = if want == "T" { "U".to_string() } else { want };
            let src_atoms = byb
                .get(&want)
                .unwrap_or_else(|| byb.values().next().expect("a variant exists"));
            // Each half gets ITS OWN transform when a per-half fit succeeded, so
            // the solved half-to-half pose survives into the PDB.
            let (rr, tt) = if fits.is_empty() {
                (r0, t0)
            } else if let Some(&hi) = half_of.get(&r) {
                (fits[hi].0, fits[hi].1)
            } else {
                (r0, t0)
            };
            let res: Residue = src_atoms
                .iter()
                .map(|(a, v)| (a.clone(), xform(&rr, tt, *v)))
                .collect();
            if let Some(c) = atom(&res, "C1'") {
                devs.push((dist(*c, pos_ang[nt]), core.contains(&nt)));
            }
            out.insert(nt, res);
        }

        if kl_relax_ends {
            // RETRACTED — see the doc comment. Reachable only when a caller
            // explicitly opts in.
            let iface: BTreeSet<usize> = refu
                .keys()
                .filter_map(|r| m.get(r).copied())
                .filter(|nt| core.contains(nt))
                .collect();
            for &r in refu.keys() {
                let Some(&nt) = m.get(&r) else { continue };
                if iface.contains(&nt) || !out.contains_key(&nt) {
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
            devs = refu
                .keys()
                .filter_map(|r| m.get(r))
                .filter(|nt| out.contains_key(nt))
                .filter_map(|&nt| {
                    atom(&out[&nt], "C1'").map(|c| (dist(*c, pos_ang[nt]), core.contains(&nt)))
                })
                .collect();
        }

        let outer: Vec<f64> = devs
            .iter()
            .filter(|(_, inc)| !inc)
            .map(|(d, _)| *d)
            .collect();
        rep.push(KlPlacement {
            key: key.clone(),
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

/// The A:A pair as the library builds it: two residues centred on their midpoint.
///
/// Python: `io/pdb.py::aa_pair_template`. Lifted from a KL unit run in THIS
/// design — the same source [`place_kl_rigid`] uses — so the geometry is the
/// design's own library motif rather than an invented ideal. `None` when the
/// design has no in-run A:A.
///
/// The A:A is a run ENDPOINT pair, but WHICH endpoints must come from the
/// design's own bulge detection rather than a guess: each half's endpoints are
/// shared with the other half's, and which end pairs with which depends on
/// strand direction. Python's first version took `halves[0][0]` with
/// `halves[1][-1]` and got a non-pair.
#[must_use]
pub fn aa_pair_template(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    seq: &[char],
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
) -> Option<(Residue, Residue)> {
    let p_nm = Positions::from_rows(
        &pos_ang
            .iter()
            .map(|v| [v[0] / 10.0, v[1] / 10.0, v[2] / 10.0])
            .collect::<Vec<_>>(),
    );
    let (refu, halves) = kl_reference_unit(case, pos_ang, seq, variants)?;
    if refu.is_empty() {
        return None;
    }
    let bp: BTreeSet<(usize, usize)> =
        klm::bulge_pairs(&p_nm, &case.pairs, klm::NONCANONICAL_PAIR_TOL_NM)
            .into_iter()
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect();
    let mut ends: BTreeSet<usize> = BTreeSet::new();
    for h in &halves {
        if let Some(&f) = h.first() {
            ends.insert(f);
        }
        if let Some(&l) = h.last() {
            ends.insert(l);
        }
    }
    let (ia, ib) = bp
        .iter()
        .find(|(a, b)| ends.contains(a) && ends.contains(b))
        .copied()?;

    // `refu[i]` is keyed by BASE VARIANT, each holding that residue's atoms —
    // not by atom name. Python's first version read one level too shallow and
    // silently found nothing. An A:A bulge wants the "A" variant.
    let variant = |i: usize| -> Option<&Residue> {
        let e = refu.get(&i)?;
        e.get("A").or_else(|| e.values().next())
    };
    let ra = variant(ia)?;
    let rb = variant(ib)?;
    let ca = *atom_either(ra, "C1'")?;
    let cb = *atom_either(rb, "C1'")?;
    let mid = [
        0.5 * (ca[0] + cb[0]),
        0.5 * (ca[1] + cb[1]),
        0.5 * (ca[2] + cb[2]),
    ];
    let centre = |r: &Residue| -> Residue {
        r.iter()
            .map(|(a, v)| (a.clone(), [v[0] - mid[0], v[1] - mid[1], v[2] - mid[2]]))
            .collect()
    };
    Some((centre(ra), centre(rb)))
}

/// Place A:A symmetric bulges as one more A-form base pair.
///
/// Python: `io/pdb.py::place_aa_bulges`.
///
/// The A:A bulge is coaxially stacked and its measured geometry says so: partner
/// separation 10.2 A, flanking C1' at 9.9-10.1 A — a base-pair step. So it is
/// generated as a 3-bp duplex (last stack pair, A:A, next stack pair) and
/// superposed on the flanking pairs that are ALREADY placed, which forces the
/// A:A into the helix's own register rather than guessing an orientation.
///
/// The pair's *internal* geometry is then replaced by the library template where
/// both designed bases are adenine: the anchors still set the frame, so the
/// bulge keeps the helix's register while carrying the motif's pair shape. The
/// template fit uses residue A **only** — superposing both template residues
/// onto both generated ones is self-defeating, since a least-squares fit over
/// the whole pair reproduces the generated separation and angle exactly
/// (measured: unchanged at 10.86 / 76.0).
///
/// # Errors
///
/// Propagates the duplex builder.
pub fn place_aa_bulges(
    case: &RelaxationCase,
    placed: &Placed,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    variants: &BTreeMap<char, BTreeMap<i32, BTreeMap<String, Residue>>>,
) -> Result<Placed> {
    let aa_tmpl = aa_pair_template(case, pos_ang, seq, variants);

    // Python passes `segments=case.segments` here, but `bulge_pairs` never reads
    // that parameter — verified against the source: `segments` appears in the
    // signature and nowhere in the body. So this is the plain call.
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
        // Neighbours along each strand that ARE placed and paired to each other.
        let mut anchors: Vec<(usize, usize)> = Vec::new();
        for (da, db) in [(-1i64, 1i64), (1, -1)] {
            let (Ok(ia), Ok(ib)) = (
                usize::try_from(a as i64 + da),
                usize::try_from(b as i64 + db),
            ) else {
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

        // Superpose on EVERY atom the anchor pair shares with what is placed.
        // An A:A bulge sits at a helix END, so typically only ONE anchor row is
        // available — two C1' points, which fixes an axis but not a rotation
        // about it. A full anchor residue contributes ~20 atoms.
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
        let (r, t, _) = kabsch(&src, &dst);
        let k_aa = rows
            .iter()
            .position(|&p| p == (a, b))
            .expect("the A:A row is in `rows` by construction");

        let mut pair_res = (ra[k_aa].clone(), rb[k_aa].clone());
        let mut from_template = false;
        // The template is an A:A pair, so it may only be used where BOTH designed
        // bases are adenine. `bulge_pairs` is geometric and also matches A:U /
        // A:C steps in these designs; applying the A:A template there hands a
        // pyrimidine an adenine ring — caught upstream as "pyrimidine carrying
        // N9" with C1'-N1 = 5.06 A.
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
                let (rt, tt, _) = kabsch(&gsrc, &gdst);
                pair_res = (
                    ta.iter()
                        .map(|(at, v)| (at.clone(), xform(&rt, tt, *v)))
                        .collect(),
                    tb.iter()
                        .map(|(at, v)| (at.clone(), xform(&rt, tt, *v)))
                        .collect(),
                );
                from_template = true;
            }
        }

        for (res, nt) in [(&pair_res.0, a), (&pair_res.1, b)] {
            let mut atoms: Residue = res
                .iter()
                .map(|(x, v)| (prime(x), xform(&r, t, *v)))
                .collect();
            // SKIP the swap when the pair came from the LIBRARY template: that
            // residue already carries a correct adenine (C1'-N9 1.47-1.48 A) and
            // re-fitting a monomer ring onto it degrades the bond to 1.70 A. The
            // swap exists to repair `build_duplex`'s complement, so it is needed
            // only on the generated path.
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
/// Python: `io/pdb.py::refit_kl_bodies`. Returns `(atoms, report)`. Only
/// nucleotides inside a body move; everything else is left exactly as placed.
///
/// The measurement behind it, as Python records it: worst flanking bond
/// 12.41 -> 8.08 A and bad bonds 31 -> 24, at the cost of the bond median rising
/// 1.60 -> 1.80 A. UPSTREAM figures, not re-derived here. A whole-body
/// rigid transform cannot distort the KL two-fold interface at all, by
/// construction, which is what makes the trade acceptable.
///
/// The optimiser is [`crate::powell::minimize_powell`], a port of the SciPy
/// Powell this line calls; see that module for why it is ported rather than
/// substituted.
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
        let p0: Vec<Vec3> = nts
            .iter()
            .map(|nt| *atom(&placed[nt], "C1'").expect("filtered above"))
            .collect();
        let t0v: Vec<Vec3> = nts.iter().map(|&nt| pos_ang[nt]).collect();
        let (r0, t0, _rms) = kabsch(&p0, &t0v);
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
            [
                c[0] + anchor[0] + dt[0],
                c[1] + anchor[1] + dt[1],
                c[2] + anchor[2] + dt[2],
            ]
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
                let pa = if inbody.contains(&i) {
                    place_pt(*o3, &dr, dt)
                } else {
                    *o3
                };
                let pb = if inbody.contains(&j) {
                    place_pt(*pp, &dr, dt)
                } else {
                    *pp
                };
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
                out.insert(
                    nt,
                    r.iter()
                        .map(|(a, v)| (a.clone(), place_pt(*v, &dr, dt)))
                        .collect(),
                );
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
mod tests {
    use super::*;

    #[test]
    fn the_motif_table_names_the_chains_the_library_actually_has() {
        let var = crate::residues::library_variants(crate::residues::RNA_LIB_FULL_PDB)
            .expect("library parses");
        for (name, ch, first, n) in KL_MOTIFS {
            let c = var
                .get(&ch)
                .unwrap_or_else(|| panic!("{name}: chain {ch} is not in the library"));
            let last = first + n - 1;
            for rn in first..=last {
                assert!(
                    c.contains_key(&i32::try_from(rn).expect("small")),
                    "{name}: chain {ch} has no residue {rn}"
                );
            }
        }
    }

    #[test]
    fn the_kl_unit_first_residue_is_inside_chain_k() {
        let var = crate::residues::library_variants(crate::residues::RNA_LIB_FULL_PDB)
            .expect("library parses");
        let k = &var[&KL_UNIT_CHAIN];
        assert!(k.contains_key(&KL_UNIT_FIRST_RES));
        // 9-nt halves start at residue 3 and must not run off the end of the
        // 13-residue chain: `kl_unit_runs` boundaries depend on this.
        let rns: Vec<i32> = k.keys().copied().collect();
        let k0 = rns
            .iter()
            .position(|&r| r == KL_UNIT_FIRST_RES)
            .expect("found");
        assert!(
            rns.len() - k0 >= 9,
            "chain K must hold a 9-nt half from residue {KL_UNIT_FIRST_RES}"
        );
    }
}
