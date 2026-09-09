//! Crossover-linkage closure with the deposit backbone prior.
//!
//! For each crossover step `i -> i+1` (the case's `crossov`-class covalent edges), the
//! sugar-phosphate atoms of the two flanking nucleotides are refitted with the bases,
//! glycosidic bonds and C1' atoms held immovable. The fit minimises, over the Cartesian
//! coordinates of the mobile atoms, a restrained objective: every covalent bond and
//! bond angle the mobile atoms take part in (targets measured on the residue library's
//! own A-form monomer, plus the three inter-residue linkage angles), the four sugar
//! stereocentres (signed volumes, so the pucker can change but the sugar cannot
//! invert), a soft repulsion from every already placed atom, and a soft prior toward
//! the deposit torsion library — nucleotide `i` in its C2'-endo family, nucleotide
//! `i+1` in whichever of the two alpha/gamma families fits better. The minimiser is
//! the crate's own Powell ([`crate::powell`]); no new dependency.
//!
//! A solution is accepted only when the O3'-P bond lands inside the closure tolerance
//! and no moved atom sits within [`UNIT_CLASH_ANG`] of a placed atom it is not bonded
//! to; otherwise the two nucleotides are left untouched and the existing phosphate
//! rotation ([`crate::repair::close_backbone`], [`crate::repair::repair_crossover_linkage`])
//! handles the step.
//!
//! The two crossovers of one junction interdigitate, so an unfitted neighbour's own
//! mobile atoms — still in their open A-form pose — are not obstacles: they are left out
//! of the repulsion and the clash check until that step has itself been fitted, and the
//! steps rejected on the first sweep are retried once every neighbour is final.
//!
//! Provenance of the prior: 88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL, 7PTK; the
//! deposit torsion library (circular mean / sd) is embedded in [`FAMILIES`].
//! Long-form notes: docs/pdb_export.md, "Crossover linkage from the deposit prior".

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use rnatwine_core::geom::{dist, dot, norm, sub, Vec3};
use rnatwine_core::io::elastic_build::EdgeClass;
use rnatwine_core::model::build::RelaxationCase;

use crate::place::Placed;
use crate::powell::minimize_powell;
use crate::repair::{BOND_TARGET_ANG, BOND_TOL_ANG, LINK_O3_P_ANG, LINK_O5_C5_ANG, LINK_P_O5_ANG};
use crate::residues::{atom, set_atom, Residue};

/// Bond-length restraint width, Angstrom: a 1-sigma deviation costs 1.
pub const UNIT_BOND_SD_ANG: f64 = 0.02;
/// Bond-angle restraint width, degrees.
pub const UNIT_ANGLE_SD_DEG: f64 = 3.0;
/// Stereocentre signed-volume restraint width, cubic Angstrom (the sugar volumes are
/// 2.5-2.8 A^3; a mirror image is 5 A^3 away, i.e. 17 sigma).
pub const UNIT_CHIRAL_SD_ANG3: f64 = 0.3;
/// Below this separation a non-bonded pair (graph distance >= 4, or another residue)
/// is penalised, Angstrom.
pub const UNIT_REPULSE_ANG: f64 = 2.8;
/// Below this separation a 1-4 pair (three bonds apart) is penalised, Angstrom: gauche
/// 1-4 pairs sit at 2.8-3.0 A in the A-form monomer, so this only stops a collapse.
pub const UNIT_REPULSE_14_ANG: f64 = 2.6;
/// Repulsion width, Angstrom.
pub const UNIT_REPULSE_SD_ANG: f64 = 0.05;
/// A moved atom this close to a placed atom it is not bonded to (graph distance >= 3)
/// is a clash: the step's solution is rejected and the phosphate rotation runs instead.
pub const UNIT_CLASH_ANG: f64 = 2.2;
/// Placed atoms within this radius of the step's C1' midpoint enter the repulsion.
pub const UNIT_NEIGHBOUR_ANG: f64 = 9.0;
/// Weight of the torsion prior: each torsion's deviation is measured in units of its
/// library circular sd, and the squared deviation is multiplied by this. At 1.0 a
/// 1-sigma torsion costs what a 1-sigma bond or angle costs — the prior is soft.
pub const UNIT_TORSION_WEIGHT: f64 = 1.0;
/// A fit whose worst restrained bond angle is off by more than this, degrees, is
/// rejected as grossly distorted and the step falls back to the phosphate rotation.
pub const UNIT_ANGLE_MAX_DEG: f64 = 30.0;
/// Powell `xtol`, Angstrom.
pub const UNIT_XTOL: f64 = 1e-3;
/// Powell `ftol` (relative).
pub const UNIT_FTOL: f64 = 1e-4;
/// Powell evaluation cap per family.
pub const UNIT_MAXFEV: usize = 200_000;

/// C3'-O3'-P angle target, degrees. The four inter-residue linkage angles are the means
/// over the 543 bonded backbone steps of PDB 7PTQ chain C (O3'-P within 1.60 +/- 0.15 A;
/// sd 0.4-0.7 deg), the same deposit the torsion library draws on.
pub const LINK_C3_O3_P_DEG: f64 = 120.5;
/// O3'-P-O5' angle target, degrees (7PTQ chain C mean).
pub const LINK_O3_P_O5_DEG: f64 = 103.8;
/// P-O5'-C5' angle target, degrees (7PTQ chain C mean).
pub const LINK_P_O5_C5_DEG: f64 = 120.7;
/// O3'-P-OP1 / O3'-P-OP2 angle target, degrees (7PTQ chain C mean over both oxygens).
pub const LINK_O3_P_OP_DEG: f64 = 108.1;

/// Mobile atoms of nucleotide `i` (the 3' side of the first helix). `OP1`/`OP2` also
/// match the `O1P`/`O2P` notation.
pub const MOBILE_I: [&str; 10] =
    ["C4'", "C3'", "O3'", "C2'", "O2'", "C5'", "O5'", "P", "OP1", "OP2"];
/// Mobile atoms of nucleotide `i+1`.
pub const MOBILE_J: [&str; 6] = ["P", "OP1", "OP2", "O5'", "C5'", "C4'"];

/// Circular mean and sd of one torsion, degrees.
pub type TorsionStat = (f64, f64);

/// One alpha/gamma family of the deposit torsion library.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorsionFamily {
    /// Family name.
    pub name: &'static str,
    /// Crossovers in the family.
    pub n: usize,
    /// delta(i) = C5'-C4'-C3'-O3'.
    pub delta_i: TorsionStat,
    /// epsilon(i) = C4'-C3'-O3'-P(i+1).
    pub eps_i: TorsionStat,
    /// zeta(i) = C3'-O3'-P(i+1)-O5'(i+1).
    pub zeta_i: TorsionStat,
    /// alpha(i+1) = O3'(i)-P-O5'-C5'.
    pub alpha_j: TorsionStat,
    /// beta(i+1) = P-O5'-C5'-C4'.
    pub beta_j: TorsionStat,
    /// gamma(i+1) = O5'-C5'-C4'-C3'.
    pub gamma_j: TorsionStat,
    /// delta(i+1) = C5'-C4'-C3'-O3'.
    pub delta_j: TorsionStat,
}

impl TorsionFamily {
    /// The seven stats in [`TORSION_NAMES`] order.
    #[must_use]
    pub fn stats(&self) -> [TorsionStat; 7] {
        [
            self.delta_i,
            self.eps_i,
            self.zeta_i,
            self.alpha_j,
            self.beta_j,
            self.gamma_j,
            self.delta_j,
        ]
    }
}

/// Torsion names, in the order [`TorsionFamily::stats`] and [`step_torsions`] use.
pub const TORSION_NAMES: [&str; 7] =
    ["delta_i", "eps_i", "zeta_i", "alpha_j", "beta_j", "gamma_j", "delta_j"];

/// The deposit torsion library: 88 crossovers in five deposited RNA-origami structures
/// (PDB 7PTQ, 7QDU, 7PTS, 7PTL, 7PTK), split on alpha(i+1). Nucleotide `i` is
/// C2'-endo in both families (delta 129-140 deg); nucleotide `i+1` stays C3'-endo.
pub const FAMILIES: [TorsionFamily; 2] = [
    TorsionFamily {
        name: "F1_alpha_g+",
        n: 34,
        delta_i: (140.0, 17.9),
        eps_i: (-104.5, 33.8),
        zeta_i: (-123.6, 34.8),
        alpha_j: (79.3, 27.6),
        beta_j: (164.6, 35.0),
        gamma_j: (-3.6, 52.9),
        delta_j: (86.8, 9.4),
    },
    TorsionFamily {
        name: "F2_alpha_g-",
        n: 54,
        delta_i: (128.7, 24.0),
        eps_i: (-73.2, 69.9),
        zeta_i: (-133.8, 80.1),
        alpha_j: (-58.8, 68.8),
        beta_j: (-168.7, 44.3),
        gamma_j: (75.7, 90.0),
        delta_j: (85.2, 7.3),
    },
];

/// Intra-residue bonds of the sugar-phosphate (library names; `OP1`/`OP2` resolve to
/// `O1P`/`O2P` when the residue uses that notation).
const INTRA_BONDS: [(&str, &str); 12] = [
    ("C1'", "C2'"),
    ("C2'", "C3'"),
    ("C3'", "C4'"),
    ("C4'", "O4'"),
    ("O4'", "C1'"),
    ("C4'", "C5'"),
    ("C5'", "O5'"),
    ("O5'", "P"),
    ("P", "OP1"),
    ("P", "OP2"),
    ("C2'", "O2'"),
    ("C3'", "O3'"),
];

/// Intra-residue angles restrained (plus N-C1'-C2', whose N is the glycosidic atom).
const INTRA_ANGLES: [(&str, &str, &str); 17] = [
    ("C1'", "C2'", "C3'"),
    ("C2'", "C3'", "C4'"),
    ("C3'", "C4'", "O4'"),
    ("C4'", "O4'", "C1'"),
    ("O4'", "C1'", "C2'"),
    ("C3'", "C4'", "C5'"),
    ("O4'", "C4'", "C5'"),
    ("C4'", "C5'", "O5'"),
    ("C5'", "O5'", "P"),
    ("O5'", "P", "OP1"),
    ("O5'", "P", "OP2"),
    ("OP1", "P", "OP2"),
    ("C1'", "C2'", "O2'"),
    ("C3'", "C2'", "O2'"),
    ("C2'", "C3'", "O3'"),
    ("C4'", "C3'", "O3'"),
    ("O2'", "C2'", "C3'"),
];

/// Sugar stereocentres as (centre, a, b, c); the signed volume `(a-c0).((b-c0)x(c-c0))`
/// is restrained to the library monomer's. `N` is the glycosidic nitrogen.
const CHIRAL_CENTRES: [(&str, &str, &str, &str); 4] = [
    ("C1'", "O4'", "C2'", "N"),
    ("C2'", "C1'", "C3'", "O2'"),
    ("C3'", "C2'", "C4'", "O3'"),
    ("C4'", "C3'", "O4'", "C5'"),
];

/// Sugar-phosphate atom names (either phosphate notation); everything else is base.
const SUGAR_PHOSPHATE: [&str; 14] = [
    "C1'", "C2'", "C3'", "C4'", "O4'", "O2'", "O3'", "C5'", "O5'", "P", "OP1", "OP2", "O1P", "O2P",
];

/// Ideal internal geometry, measured once on a residue-library monomer.
#[derive(Debug, Clone, PartialEq)]
pub struct InternalTargets {
    /// Bond lengths by library pair, Angstrom.
    pub bonds: BTreeMap<(&'static str, &'static str), f64>,
    /// Angles by library triple, degrees.
    pub angles: BTreeMap<(&'static str, &'static str, &'static str), f64>,
    /// N-C1'-C2' angle, degrees.
    pub n_c1_c2_deg: f64,
    /// Stereocentre signed volumes, cubic Angstrom: C1', C2', C3', C4' (the `CHIRAL_CENTRES` order).
    pub chiral: [f64; 4],
}

impl InternalTargets {
    /// Measure every target on `monomer` (a residue-library entry with `'` names).
    ///
    /// `None` when the monomer lacks an atom a target needs.
    #[must_use]
    pub fn from_monomer(monomer: &Residue) -> Option<Self> {
        let get = |n: &str| resolve(monomer, n).and_then(|nn| atom(monomer, &nn).copied());
        let mut bonds = BTreeMap::new();
        for (a, b) in INTRA_BONDS {
            bonds.insert((a, b), dist(get(a)?, get(b)?));
        }
        let mut angles = BTreeMap::new();
        for (a, b, c) in INTRA_ANGLES {
            angles.insert((a, b, c), angle_deg(get(a)?, get(b)?, get(c)?));
        }
        let n = glycosidic_n(monomer)?;
        let nv = *atom(monomer, n)?;
        let n_c1_c2_deg = angle_deg(nv, get("C1'")?, get("C2'")?);
        let mut chiral = [0.0; 4];
        for (k, (c, a, b, d)) in CHIRAL_CENTRES.iter().enumerate() {
            let dv = if *d == "N" { nv } else { get(d)? };
            chiral[k] = signed_volume(get(c)?, get(a)?, get(b)?, dv);
        }
        Some(Self { bonds, angles, n_c1_c2_deg, chiral })
    }
}

/// [`InternalTargets`] measured on the monomer library's G, which is what
/// [`close_crossovers`] restrains a fit to and therefore what a diagnostic must score
/// against for the two numbers to be comparable.
///
/// # Errors: propagates the residue library; [`crate::Error::Library`] when the monomer
/// lacks an atom a target needs.
pub fn library_targets() -> crate::Result<InternalTargets> {
    let lib = crate::residues::rnalib()?;
    let monomer = crate::residues::monomer_primed(&lib, 'G')?;
    InternalTargets::from_monomer(&monomer).ok_or_else(|| {
        crate::Error::Library(
            "the monomer library lacks an atom the crossover fit restrains".into(),
        )
    })
}

/// How a crossover step was closed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepMethod {
    /// The deposit-prior fit was accepted.
    Prior,
    /// The fit was skipped or rejected and the phosphate rotation closed the step.
    Rotation,
    /// Still outside tolerance after every pass.
    Unreachable,
}

/// One crossover step's record.
#[derive(Debug, Clone, PartialEq)]
pub struct CrossoverStepRecord {
    /// The 5' nucleotide of the step.
    pub nt: usize,
    /// O3'-P before any repair, Angstrom.
    pub before: f64,
    /// O3'-P after the prior fit (equal to `before` when the fit was not accepted).
    pub after_prior: f64,
    /// O3'-P at the end of the export, Angstrom; filled in by the export driver.
    pub after: f64,
    /// The family the accepted (or best rejected) fit used.
    pub family: Option<&'static str>,
    /// Final objective of that fit.
    pub objective: f64,
    /// Powell evaluations spent (both families).
    pub nfev: usize,
    /// Closest approach of a moved atom to a non-bonded placed atom, Angstrom.
    pub min_contact: f64,
    /// The pair behind `min_contact`: `"<moved atom> - <partner>"`.
    pub contact_pair: String,
    /// RMS deviation of the restrained bond angles after the fit, degrees.
    pub angle_rms_deg: f64,
    /// Largest bond-angle deviation after the fit, degrees.
    pub angle_max_deg: f64,
    /// The seven step torsions after the fit, degrees, in [`TORSION_NAMES`] order.
    pub torsions: [f64; 7],
    /// How the step ended up closed; `Prior` is set here, the rest by the driver.
    pub method: StepMethod,
    /// Why the fit was not accepted, when it was not.
    pub note: String,
}

/// The pass's report.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CrossoverUnitReport {
    /// Crossover steps in the case.
    pub n_steps: usize,
    /// Steps the prior fit closed.
    pub n_prior: usize,
    /// Steps the phosphate rotation closed (filled in by the driver).
    pub n_rotation: usize,
    /// Steps still open at the end (filled in by the driver).
    pub n_unreachable: usize,
    /// Per-step records, in nucleotide order.
    pub records: Vec<CrossoverStepRecord>,
}

impl CrossoverUnitReport {
    /// `prior a / rotation b / unreachable c` over `n` steps.
    #[must_use]
    pub fn counts_line(&self) -> String {
        format!(
            "crossover steps {}: closed-by-prior {} / closed-by-rotation {} / unreachable {}",
            self.n_steps, self.n_prior, self.n_rotation, self.n_unreachable
        )
    }
}

/// Crossover steps of the case: the `crossov`-class covalent edges, as 5' indices.
#[must_use]
pub fn crossover_steps(case: &RelaxationCase) -> Vec<usize> {
    case.edges
        .iter()
        .zip(case.edge_class.iter())
        .filter(|(&(a, b), &c)| c == EdgeClass::Crossov && b == a + 1)
        .map(|(&(a, _), _)| a)
        .collect()
}

/// Run the deposit-prior closure on every crossover step whose two nucleotides are
/// placed. Residues the fit is accepted for are rewritten in `placed`.
#[must_use]
pub fn close_crossovers(
    placed: &mut Placed,
    case: &RelaxationCase,
    targets: &InternalTargets,
) -> CrossoverUnitReport {
    let steps = crossover_steps(case);
    let mut rep = CrossoverUnitReport { n_steps: steps.len(), ..Default::default() };
    // Mobile atoms of every step not yet fitted: invisible to the other steps' fits.
    let mut pending: BTreeSet<(usize, String)> = BTreeSet::new();
    for &i in &steps {
        for n in MOBILE_I {
            if let Some(nn) = placed.get(&i).and_then(|r| resolve(r, n)) {
                pending.insert((i, nn));
            }
        }
        for n in MOBILE_J {
            if let Some(nn) = placed.get(&(i + 1)).and_then(|r| resolve(r, n)) {
                pending.insert((i + 1, nn));
            }
        }
    }
    let mut records: BTreeMap<usize, CrossoverStepRecord> = BTreeMap::new();
    // Sweep 1 fits every step; sweep 2 retries the rejected ones with every neighbour final.
    for sweep in 0..2 {
        for &i in &steps {
            if sweep == 1 && records.get(&i).is_some_and(|r| r.method == StepMethod::Prior) {
                continue;
            }
            let StepOutcome::Fitted(rec) = close_one(placed, i, &pending, targets) else {
                continue;
            };
            if rec.method == StepMethod::Prior || sweep == 1 {
                pending.retain(|(k, _)| *k != i && *k != i + 1);
            }
            records.insert(i, rec);
        }
    }
    rep.n_prior = records.values().filter(|r| r.method == StepMethod::Prior).count();
    rep.records = records.into_values().collect();
    rep
}

/// Fit one step and, when the fit is accepted, write the two residues back.
fn close_one(
    placed: &mut Placed,
    i: usize,
    pending: &BTreeSet<(usize, String)>,
    targets: &InternalTargets,
) -> StepOutcome {
    let j = i + 1;
    let (Some(ri), Some(rj)) = (placed.get(&i).cloned(), placed.get(&j).cloned()) else {
        return StepOutcome::Skipped;
    };
    let (Some(o3), Some(p)) = (atom(&ri, "O3'").copied(), atom(&rj, "P").copied()) else {
        return StepOutcome::Skipped;
    };
    {
        let before = dist(o3, p);
        let prev = i.checked_sub(1).and_then(|k| placed.get(&k).cloned());
        let next = placed.get(&(j + 1)).cloned();
        let others = neighbours(placed, &ri, &rj, i, j, pending);
        let outcome = fit_step(&ri, &rj, prev.as_ref(), next.as_ref(), &others, targets);
        let mut rec = CrossoverStepRecord {
            nt: i,
            before,
            after_prior: before,
            after: before,
            family: None,
            objective: f64::NAN,
            nfev: 0,
            min_contact: f64::NAN,
            contact_pair: String::new(),
            angle_rms_deg: f64::NAN,
            angle_max_deg: f64::NAN,
            torsions: [f64::NAN; 7],
            method: StepMethod::Unreachable,
            note: String::new(),
        };
        match outcome {
            None => rec.note = "an atom the fit needs is missing".into(),
            Some(fit) => {
                rec.family = Some(fit.family);
                rec.objective = fit.objective;
                rec.nfev = fit.nfev;
                rec.min_contact = fit.min_contact;
                rec.contact_pair.clone_from(&fit.contact_pair);
                rec.angle_rms_deg = fit.angle_rms_deg;
                rec.angle_max_deg = fit.angle_max_deg;
                rec.torsions = fit.torsions;
                let closed = (fit.o3p - BOND_TARGET_ANG).abs() <= BOND_TOL_ANG;
                if !closed {
                    rec.note = format!("fit left O3'-P at {:.2} A", fit.o3p);
                } else if fit.angle_max_deg > UNIT_ANGLE_MAX_DEG {
                    rec.note = format!(
                        "distorted: worst bond angle {:.1} deg off (> {UNIT_ANGLE_MAX_DEG} deg)",
                        fit.angle_max_deg
                    );
                } else if fit.min_contact < UNIT_CLASH_ANG {
                    rec.note = format!(
                        "clash: {} at {:.2} A (< {UNIT_CLASH_ANG} A)",
                        fit.contact_pair, fit.min_contact
                    );
                } else {
                    let (mut a, mut b) = (ri.clone(), rj.clone());
                    for (side, name, v) in &fit.moved {
                        set_atom(if *side == Side::I { &mut a } else { &mut b }, name, *v);
                    }
                    placed.insert(i, a);
                    placed.insert(j, b);
                    rec.after_prior = fit.o3p;
                    rec.after = fit.o3p;
                    rec.method = StepMethod::Prior;
                }
            }
        }
        StepOutcome::Fitted(rec)
    }
}

/// What [`close_one`] produced.
enum StepOutcome {
    /// A residue of the step is not placed: nothing to record.
    Skipped,
    /// The fit ran; the record says whether it was accepted.
    Fitted(CrossoverStepRecord),
}

/// Re-measure every recorded step at the end of the export and settle the method
/// counts: a step the prior did not close is `Rotation` when the later passes brought
/// it into tolerance, `Unreachable` otherwise.
pub fn settle(rep: &mut CrossoverUnitReport, placed: &Placed) {
    rep.n_rotation = 0;
    rep.n_unreachable = 0;
    for r in &mut rep.records {
        if let (Some(a), Some(b)) = (placed.get(&r.nt), placed.get(&(r.nt + 1))) {
            if let (Some(o3), Some(p)) = (atom(a, "O3'"), atom(b, "P")) {
                r.after = dist(*o3, *p);
            }
        }
        if r.method == StepMethod::Prior {
            continue;
        }
        r.method = if (r.after - BOND_TARGET_ANG).abs() <= BOND_TOL_ANG {
            rep.n_rotation += 1;
            StepMethod::Rotation
        } else {
            rep.n_unreachable += 1;
            StepMethod::Unreachable
        };
    }
}

/// Which residue an atom belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Side {
    Prev,
    I,
    J,
    Next,
}

type Key = (Side, String);

/// Where [`fit_step`]'s objective reads one atom from: a row of the mobile vector it
/// varies, or a row of the fixed table.
///
/// The restraint lists are built on [`Key`] and resolved to slots once, before the
/// minimisation. The objective is evaluated thousands of times per family and reads
/// two to four atoms per restraint, so a `BTreeMap<(Side, String), _>` lookup per read
/// — a string comparison per tree level — costs an order of magnitude more than the
/// arithmetic it feeds. Resolving to a slot changes only where a coordinate is fetched
/// from, never which coordinate or in what order, so the objective is unchanged to the
/// bit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Slot {
    /// Index into the mobile-atom vector the minimiser varies.
    Mobile(usize),
    /// Row of the fixed coordinate table.
    Fixed(usize),
}

/// What one accepted or rejected fit produced.
#[derive(Debug, Clone)]
pub struct StepFit {
    /// Family name.
    pub family: &'static str,
    /// Final objective.
    pub objective: f64,
    /// Evaluations over both families.
    pub nfev: usize,
    /// O3'(i)-P(i+1) after the fit, Angstrom.
    pub o3p: f64,
    /// Closest non-bonded approach of a moved atom, Angstrom.
    pub min_contact: f64,
    /// The pair behind `min_contact`.
    pub contact_pair: String,
    /// RMS and largest restrained bond-angle deviation, degrees.
    pub angle_rms_deg: f64,
    /// Largest restrained bond-angle deviation, degrees.
    pub angle_max_deg: f64,
    /// Step torsions after the fit, degrees.
    pub torsions: [f64; 7],
    /// The moved atoms: (`Side::I` or `Side::J`, name, position).
    moved: Vec<(Side, String, Vec3)>,
}

/// Fit the two nucleotides. `prev`/`next` supply the flanking residues' atoms (the
/// 5'-phosphate of `i` hangs from `prev`'s O3'); `others` are placed atoms of other
/// residues near the step, as `(label, position)`. `None` when a needed atom is missing.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn fit_step(
    ri: &Residue,
    rj: &Residue,
    prev: Option<&Residue>,
    next: Option<&Residue>,
    others: &[(String, Vec3)],
    targets: &InternalTargets,
) -> Option<StepFit> {
    // ── the atom table ────────────────────────────────────────────────────────
    let mut coords: BTreeMap<Key, Vec3> = BTreeMap::new();
    let mut load = |side: Side, r: &Residue| {
        for (n, v) in r {
            coords.insert((side, n.clone()), *v);
        }
    };
    load(Side::I, ri);
    load(Side::J, rj);
    if let Some(p) = prev {
        load(Side::Prev, p);
    }
    if let Some(n) = next {
        load(Side::Next, n);
    }
    let key =
        |side: Side, r: &Residue, n: &str| -> Option<Key> { resolve(r, n).map(|nn| (side, nn)) };

    let mut mobile: Vec<Key> = Vec::new();
    for n in MOBILE_I {
        if let Some(k) = key(Side::I, ri, n) {
            mobile.push(k);
        }
    }
    for n in MOBILE_J {
        if let Some(k) = key(Side::J, rj, n) {
            mobile.push(k);
        }
    }
    let index: BTreeMap<Key, usize> =
        mobile.iter().cloned().enumerate().map(|(k, v)| (v, k)).collect();
    let is_mobile = |k: &Key| index.contains_key(k);

    // ── bond graph over the four residues ────────────────────────────────────
    let mut adj: BTreeMap<Key, BTreeSet<Key>> = BTreeMap::new();
    let mut link = |a: Key, b: Key| {
        adj.entry(a.clone()).or_default().insert(b.clone());
        adj.entry(b).or_default().insert(a);
    };
    for (side, r) in
        [(Side::Prev, prev), (Side::I, Some(ri)), (Side::J, Some(rj)), (Side::Next, next)]
    {
        let Some(r) = r else { continue };
        for (a, b) in INTRA_BONDS {
            if let (Some(ka), Some(kb)) = (key(side, r, a), key(side, r, b)) {
                link(ka, kb);
            }
        }
        if let Some(n) = glycosidic_n(r) {
            if let Some(kc) = key(side, r, "C1'") {
                link(kc, (side, n.to_string()));
            }
            // The base is a star on its glycosidic nitrogen: good enough for the
            // 1-2 / 1-3 exclusions, which only concern the sugar side.
            for (name, _) in r {
                if !SUGAR_PHOSPHATE.contains(&name.as_str()) && name != n {
                    link((side, n.to_string()), (side, name.clone()));
                }
            }
        }
    }
    for (a, b) in [(Side::Prev, Side::I), (Side::I, Side::J), (Side::J, Side::Next)] {
        if coords.contains_key(&(a, "O3'".into())) && coords.contains_key(&(b, "P".into())) {
            link((a, "O3'".into()), (b, "P".into()));
        }
    }

    // ── restraint lists ───────────────────────────────────────────────────────
    let mut bond_keys: Vec<(Key, Key, f64)> = Vec::new();
    for (side, r) in [(Side::I, ri), (Side::J, rj)] {
        for ((a, b), l) in &targets.bonds {
            if let (Some(ka), Some(kb)) = (key(side, r, a), key(side, r, b)) {
                if is_mobile(&ka) || is_mobile(&kb) {
                    bond_keys.push((ka, kb, *l));
                }
            }
        }
    }
    // The same list the deposit measurement reads, so the acceptance limit and
    // the fit are judged on one set of angles.
    let angle_keys = angle_list(ri, rj, prev, targets, &index)?;
    let o3_i = key(Side::I, ri, "O3'")?;
    let c3_i = key(Side::I, ri, "C3'")?;
    let p_j = key(Side::J, rj, "P")?;
    let o5_j = key(Side::J, rj, "O5'")?;
    let c5_j = key(Side::J, rj, "C5'")?;
    let c4_j = key(Side::J, rj, "C4'")?;
    let c3_j = key(Side::J, rj, "C3'")?;
    let o3_j = key(Side::J, rj, "O3'")?;
    let c5_i = key(Side::I, ri, "C5'")?;
    let c4_i = key(Side::I, ri, "C4'")?;
    bond_keys.push((o3_i.clone(), p_j.clone(), LINK_O3_P_ANG));
    bond_keys.push((p_j.clone(), o5_j.clone(), LINK_P_O5_ANG));
    bond_keys.push((o5_j.clone(), c5_j.clone(), LINK_O5_C5_ANG));
    if let (Some(pr), Some(p_i)) = (prev, key(Side::I, ri, "P")) {
        if let Some(po3) = key(Side::Prev, pr, "O3'") {
            bond_keys.push((po3, p_i, LINK_O3_P_ANG));
        }
    }
    let mut chiral_keys: Vec<([Key; 4], f64)> = Vec::new();
    for (side, r) in [(Side::I, ri), (Side::J, rj)] {
        let n = glycosidic_n(r);
        for (k, (c, a, b, d)) in CHIRAL_CENTRES.iter().enumerate() {
            let kd = if *d == "N" { n.map(|n| (side, n.to_string())) } else { key(side, r, d) };
            if let (Some(kc), Some(ka), Some(kb), Some(kd)) =
                (key(side, r, c), key(side, r, a), key(side, r, b), kd)
            {
                if [&kc, &ka, &kb, &kd].iter().any(|k| is_mobile(k)) {
                    chiral_keys.push(([kc, ka, kb, kd], targets.chiral[k]));
                }
            }
        }
    }
    let torsion_keys: [[Key; 4]; 7] = [
        [c5_i.clone(), c4_i.clone(), c3_i.clone(), o3_i.clone()],
        [c4_i.clone(), c3_i.clone(), o3_i.clone(), p_j.clone()],
        [c3_i.clone(), o3_i.clone(), p_j.clone(), o5_j.clone()],
        [o3_i.clone(), p_j.clone(), o5_j.clone(), c5_j.clone()],
        [p_j.clone(), o5_j.clone(), c5_j.clone(), c4_j.clone()],
        [o5_j.clone(), c5_j.clone(), c4_j.clone(), c3_j.clone()],
        [c5_j, c4_j, c3_j, o3_j],
    ];
    for keys in &torsion_keys {
        for k in keys {
            coords.get(k)?;
        }
    }

    // Repulsion partners: fixed atoms of the four residues at graph distance >= 4,
    // other residues' atoms, and mobile-mobile pairs at graph distance >= 4. The
    // clash check reuses the same lists with the >= 3 fixed set.
    let mut rep_fixed: Vec<(usize, Vec3, f64)> = Vec::new();
    let mut clash_fixed: Vec<(usize, Vec3, String)> = Vec::new();
    let mut rep_pairs: Vec<(usize, usize, f64)> = Vec::new();
    for (m, km) in mobile.iter().enumerate() {
        let near = graph_within(&adj, km, 3);
        for (k, v) in &coords {
            if is_mobile(k) {
                continue;
            }
            match near.get(k) {
                Some(&d) if d <= 2 => {}
                Some(_) => {
                    rep_fixed.push((m, *v, UNIT_REPULSE_14_ANG));
                    clash_fixed.push((m, *v, format!("{:?} {} (1-4)", k.0, k.1)));
                }
                None => {
                    rep_fixed.push((m, *v, UNIT_REPULSE_ANG));
                    clash_fixed.push((m, *v, format!("{:?} {}", k.0, k.1)));
                }
            }
        }
        for (label, v) in others {
            rep_fixed.push((m, *v, UNIT_REPULSE_ANG));
            clash_fixed.push((m, *v, label.clone()));
        }
        for (m2, k2) in mobile.iter().enumerate().skip(m + 1) {
            match near.get(k2) {
                Some(&d) if d <= 2 => {}
                Some(_) => rep_pairs.push((m, m2, UNIT_REPULSE_14_ANG)),
                None => rep_pairs.push((m, m2, UNIT_REPULSE_ANG)),
            }
        }
    }

    // ── the objective ─────────────────────────────────────────────────────────
    let x0: Vec<f64> = mobile.iter().flat_map(|k| coords[k]).collect();
    // One pass over `coords` resolves every atom the restraints name to a [`Slot`];
    // from here the objective indexes arrays instead of searching a tree.
    let mut fixed_v: Vec<Vec3> = Vec::new();
    let mut slot_of: BTreeMap<Key, Slot> = BTreeMap::new();
    for (k, v) in &coords {
        let s = match index.get(k) {
            Some(&m) => Slot::Mobile(m),
            None => {
                fixed_v.push(*v);
                Slot::Fixed(fixed_v.len() - 1)
            }
        };
        slot_of.insert(k.clone(), s);
    }
    // Every key here was built from an atom of one of the four residues, and those are
    // exactly what `coords` holds; an absent one is a construction bug, not input.
    let sl = |k: &Key| *slot_of.get(k).expect("a restraint names an atom outside `coords`");
    let bonds: Vec<(Slot, Slot, f64)> =
        bond_keys.iter().map(|(a, b, l)| (sl(a), sl(b), *l)).collect();
    let angles: Vec<(Slot, Slot, Slot, f64)> =
        angle_keys.iter().map(|(a, b, c, v)| (sl(a), sl(b), sl(c), *v)).collect();
    let chirals: Vec<([Slot; 4], f64)> = chiral_keys
        .iter()
        .map(|(k, v)| ([sl(&k[0]), sl(&k[1]), sl(&k[2]), sl(&k[3])], *v))
        .collect();
    let torsion_slots: [[Slot; 4]; 7] =
        std::array::from_fn(|t| std::array::from_fn(|k| sl(&torsion_keys[t][k])));
    let (s_o3_i, s_p_j) = (sl(&o3_i), sl(&p_j));
    let pos = |x: &[f64], s: Slot| -> Vec3 {
        match s {
            Slot::Mobile(m) => [x[3 * m], x[3 * m + 1], x[3 * m + 2]],
            Slot::Fixed(k) => fixed_v[k],
        }
    };
    let torsions_of = |x: &[f64]| -> [f64; 7] {
        let mut t = [0.0; 7];
        for (k, keys) in torsion_slots.iter().enumerate() {
            t[k] = dihedral_deg(pos(x, keys[0]), pos(x, keys[1]), pos(x, keys[2]), pos(x, keys[3]));
        }
        t
    };
    // The families are independent fits from the same start, scored against each other
    // only after both have run, so they go out concurrently and are folded back in
    // family order. The pick below is a strict-improvement test, so the fold order
    // decides ties exactly as the sequential loop did.
    let fits = crate::par::map_indexed(FAMILIES.len(), |k| {
        let stats = FAMILIES[k].stats();
        let mut f = |x: &[f64]| -> f64 {
            let mut e = 0.0;
            for &(a, b, l) in &bonds {
                let d = (dist(pos(x, a), pos(x, b)) - l) / UNIT_BOND_SD_ANG;
                e += d * d;
            }
            for &(a, b, c, v) in &angles {
                let d = (angle_deg(pos(x, a), pos(x, b), pos(x, c)) - v) / UNIT_ANGLE_SD_DEG;
                e += d * d;
            }
            for (keys, v0) in &chirals {
                let v = signed_volume(
                    pos(x, keys[0]),
                    pos(x, keys[1]),
                    pos(x, keys[2]),
                    pos(x, keys[3]),
                );
                let d = (v - v0) / UNIT_CHIRAL_SD_ANG3;
                e += d * d;
            }
            for (t, (mean, sd)) in torsions_of(x).iter().zip(stats.iter()) {
                let d = wrap_deg(t - mean) / sd;
                e += UNIT_TORSION_WEIGHT * d * d;
            }
            for (m, v, cut) in &rep_fixed {
                let d = dist([x[3 * m], x[3 * m + 1], x[3 * m + 2]], *v);
                if d < *cut {
                    let s = (cut - d) / UNIT_REPULSE_SD_ANG;
                    e += s * s;
                }
            }
            for (m, m2, cut) in &rep_pairs {
                let d = dist(
                    [x[3 * m], x[3 * m + 1], x[3 * m + 2]],
                    [x[3 * m2], x[3 * m2 + 1], x[3 * m2 + 2]],
                );
                if d < *cut {
                    let s = (cut - d) / UNIT_REPULSE_SD_ANG;
                    e += s * s;
                }
            }
            e
        };
        minimize_powell(&mut f, &x0, UNIT_XTOL, UNIT_FTOL, None, Some(UNIT_MAXFEV))
    });
    let mut best: Option<StepFit> = None;
    let mut nfev_total = 0usize;
    for (fam, r) in FAMILIES.iter().zip(fits) {
        nfev_total += r.nfev;
        if best.as_ref().is_some_and(|b| b.objective <= r.fun) {
            continue;
        }
        let x = r.x;
        let o3p = dist(pos(&x, s_o3_i), pos(&x, s_p_j));
        let mut min_contact = f64::INFINITY;
        let mut contact_pair = String::new();
        for (m, v, label) in &clash_fixed {
            let d = dist([x[3 * m], x[3 * m + 1], x[3 * m + 2]], *v);
            if d < min_contact {
                min_contact = d;
                contact_pair = format!("{:?} {} - {label}", mobile[*m].0, mobile[*m].1);
            }
        }
        let mut sq = 0.0;
        let mut angle_max_deg = 0.0_f64;
        for &(a, b, c, v) in &angles {
            let d = (angle_deg(pos(&x, a), pos(&x, b), pos(&x, c)) - v).abs();
            sq += d * d;
            angle_max_deg = angle_max_deg.max(d);
        }
        let angle_rms_deg = if angles.is_empty() { 0.0 } else { (sq / angles.len() as f64).sqrt() };
        let moved = mobile
            .iter()
            .enumerate()
            .map(|(m, (side, name))| (*side, name.clone(), [x[3 * m], x[3 * m + 1], x[3 * m + 2]]))
            .collect();
        best = Some(StepFit {
            family: fam.name,
            objective: r.fun,
            nfev: 0,
            o3p,
            min_contact,
            contact_pair,
            angle_rms_deg,
            angle_max_deg,
            torsions: torsions_of(&x),
            moved,
        });
    }
    let mut best = best?;
    best.nfev = nfev_total;
    Some(best)
}

/// Every bond angle the crossover fit restrains, in the order it builds them.
///
/// The rule is: each [`InternalTargets`] triple on nucleotide `i` or `i + 1` that
/// involves at least one mobile atom, the glycosidic N-C1'-C2' angle where C2' is
/// mobile, then the four inter-residue linkage angles at the step and the two on
/// the `i - 1` side. `index` is the mobile-atom map; pass every atom of
/// [`MOBILE_I`] and [`MOBILE_J`] to get the list as the fit sees it.
///
/// `None` when an atom the linkage angles need is absent.
fn angle_list(
    ri: &Residue,
    rj: &Residue,
    prev: Option<&Residue>,
    targets: &InternalTargets,
    index: &BTreeMap<Key, usize>,
) -> Option<Vec<(Key, Key, Key, f64)>> {
    let key =
        |side: Side, r: &Residue, n: &str| -> Option<Key> { resolve(r, n).map(|nn| (side, nn)) };
    let is_mobile = |k: &Key| index.contains_key(k);
    let mut angles: Vec<(Key, Key, Key, f64)> = Vec::new();
    for (side, r) in [(Side::I, ri), (Side::J, rj)] {
        for ((a, b, c), v) in &targets.angles {
            if let (Some(ka), Some(kb), Some(kc)) =
                (key(side, r, a), key(side, r, b), key(side, r, c))
            {
                if is_mobile(&ka) || is_mobile(&kb) || is_mobile(&kc) {
                    angles.push((ka, kb, kc, *v));
                }
            }
        }
        if let (Some(n), Some(kc1), Some(kc2)) =
            (glycosidic_n(r), key(side, r, "C1'"), key(side, r, "C2'"))
        {
            if is_mobile(&kc2) {
                angles.push(((side, n.to_string()), kc1, kc2, targets.n_c1_c2_deg));
            }
        }
    }
    let o3_i = key(Side::I, ri, "O3'")?;
    let c3_i = key(Side::I, ri, "C3'")?;
    let p_j = key(Side::J, rj, "P")?;
    let o5_j = key(Side::J, rj, "O5'")?;
    let c5_j = key(Side::J, rj, "C5'")?;
    angles.push((c3_i, o3_i.clone(), p_j.clone(), LINK_C3_O3_P_DEG));
    angles.push((o3_i.clone(), p_j.clone(), o5_j.clone(), LINK_O3_P_O5_DEG));
    angles.push((p_j.clone(), o5_j, c5_j, LINK_P_O5_C5_DEG));
    for op in ["OP1", "OP2"] {
        if let Some(k) = key(Side::J, rj, op) {
            angles.push((o3_i.clone(), p_j.clone(), k, LINK_O3_P_OP_DEG));
        }
    }
    if let (Some(pr), Some(p_i)) = (prev, key(Side::I, ri, "P")) {
        if let (Some(po3), Some(pc3)) = (key(Side::Prev, pr, "O3'"), key(Side::Prev, pr, "C3'")) {
            angles.push((pc3, po3.clone(), p_i.clone(), LINK_C3_O3_P_DEG));
            if let Some(o5_i) = key(Side::I, ri, "O5'") {
                angles.push((po3, p_i, o5_i, LINK_O3_P_O5_DEG));
            }
        }
    }
    Some(angles)
}

/// The restrained bond angles of a backbone step, measured on the coordinates AS
/// GIVEN — no fitting.
///
/// Returns `(rms, max, count)` in degrees over the same list
/// [`UNIT_ANGLE_MAX_DEG`] judges a fit by, so a deposited crossover and a fitted
/// one are scored identically. `None` when an atom the list needs is absent.
#[must_use]
pub fn angle_deviation_as_given(
    ri: &Residue,
    rj: &Residue,
    prev: Option<&Residue>,
    targets: &InternalTargets,
) -> Option<(f64, f64, usize)> {
    let mut index: BTreeMap<Key, usize> = BTreeMap::new();
    for (side, r, names) in [(Side::I, ri, &MOBILE_I[..]), (Side::J, rj, &MOBILE_J[..])] {
        for n in names {
            if let Some(nn) = resolve(r, n) {
                let k = index.len();
                index.insert((side, nn), k);
            }
        }
    }
    let angles = angle_list(ri, rj, prev, targets, &index)?;
    let at = |k: &Key| -> Option<Vec3> {
        let r = match k.0 {
            Side::I => ri,
            Side::J => rj,
            Side::Prev => prev?,
            Side::Next => return None,
        };
        atom(r, &k.1).copied()
    };
    let mut sq = 0.0f64;
    let mut worst = 0.0f64;
    let mut n = 0usize;
    for (a, b, c, v) in &angles {
        let (Some(pa), Some(pb), Some(pc)) = (at(a), at(b), at(c)) else { continue };
        let d = (angle_deg(pa, pb, pc) - v).abs();
        sq += d * d;
        worst = worst.max(d);
        n += 1;
    }
    if n == 0 {
        return None;
    }
    Some(((sq / n as f64).sqrt(), worst, n))
}

/// Atoms of residues other than `i`, `j` within [`UNIT_NEIGHBOUR_ANG`] of the step's
/// C1' midpoint, less the `pending` mobile atoms of steps not yet fitted. The flanking
/// residues `i-1` and `j+1` are handled through the bond graph and are excluded here.
fn neighbours(
    placed: &Placed,
    ri: &Residue,
    rj: &Residue,
    i: usize,
    j: usize,
    pending: &BTreeSet<(usize, String)>,
) -> Vec<(String, Vec3)> {
    let mut out = Vec::new();
    let (Some(a), Some(b)) = (atom(ri, "C1'"), atom(rj, "C1'")) else {
        return out;
    };
    let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
    for (&k, r) in placed {
        if k == i || k == j || (i > 0 && k == i - 1) || k == j + 1 {
            continue;
        }
        for (name, v) in r {
            if dist(*v, mid) < UNIT_NEIGHBOUR_ANG && !pending.contains(&(k, name.clone())) {
                out.push((format!("nt {k} {name}"), *v));
            }
        }
    }
    out
}

/// Graph distances from `src` up to `maxd`.
fn graph_within(
    adj: &BTreeMap<Key, BTreeSet<Key>>,
    src: &Key,
    maxd: usize,
) -> BTreeMap<Key, usize> {
    let mut dist: BTreeMap<Key, usize> = BTreeMap::new();
    dist.insert(src.clone(), 0);
    let mut q = VecDeque::from([src.clone()]);
    while let Some(u) = q.pop_front() {
        let du = dist[&u];
        if du >= maxd {
            continue;
        }
        if let Some(ns) = adj.get(&u) {
            for v in ns {
                if !dist.contains_key(v) {
                    dist.insert(v.clone(), du + 1);
                    q.push_back(v.clone());
                }
            }
        }
    }
    dist
}

/// The residue's own spelling of a library name (`OP1` may be `O1P`); `None` if absent.
fn resolve(r: &Residue, name: &str) -> Option<String> {
    if atom(r, name).is_some() {
        return Some(name.to_string());
    }
    let alt = match name {
        "OP1" => "O1P",
        "OP2" => "O2P",
        "O1P" => "OP1",
        "O2P" => "OP2",
        _ => return None,
    };
    atom(r, alt).is_some().then(|| alt.to_string())
}

/// The glycosidic nitrogen: N9 (purine) or N1 (pyrimidine).
fn glycosidic_n(r: &Residue) -> Option<&'static str> {
    if atom(r, "N9").is_some() {
        Some("N9")
    } else if atom(r, "N1").is_some() {
        Some("N1")
    } else {
        None
    }
}

/// Angle a-b-c, degrees.
#[must_use]
pub fn angle_deg(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let (u, v) = (sub(a, b), sub(c, b));
    let d = norm(u) * norm(v);
    if d < 1e-12 {
        return 0.0;
    }
    (dot(u, v) / d).clamp(-1.0, 1.0).acos().to_degrees()
}

/// Dihedral p0-p1-p2-p3, degrees in (-180, 180].
#[must_use]
pub fn dihedral_deg(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3) -> f64 {
    let b0 = sub(p0, p1);
    let b1 = sub(p2, p1);
    let b2 = sub(p3, p2);
    let n1 = norm(b1);
    if n1 < 1e-12 {
        return 0.0;
    }
    let b1n = [b1[0] / n1, b1[1] / n1, b1[2] / n1];
    let proj = |w: Vec3| {
        let s = dot(w, b1n);
        [w[0] - s * b1n[0], w[1] - s * b1n[1], w[2] - s * b1n[2]]
    };
    let (v, w) = (proj(b0), proj(b2));
    let x = dot(v, w);
    let y = dot(cross(b1n, v), w);
    y.atan2(x).to_degrees()
}

/// Signed volume at `c`: `(a-c) . ((b-c) x (d-c))`.
#[must_use]
pub fn signed_volume(c: Vec3, a: Vec3, b: Vec3, d: Vec3) -> f64 {
    dot(sub(a, c), cross(sub(b, c), sub(d, c)))
}

/// Wrap a degree difference into (-180, 180].
#[must_use]
pub fn wrap_deg(d: f64) -> f64 {
    let mut d = d % 360.0;
    if d > 180.0 {
        d -= 360.0;
    } else if d <= -180.0 {
        d += 360.0;
    }
    d
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The seven step torsions of two placed residues, degrees, in [`TORSION_NAMES`] order.
/// `None` when an atom is missing.
#[must_use]
pub fn step_torsions(ri: &Residue, rj: &Residue) -> Option<[f64; 7]> {
    let g = |r: &Residue, n: &str| atom(r, n).copied();
    let (c5i, c4i, c3i, o3i) = (g(ri, "C5'")?, g(ri, "C4'")?, g(ri, "C3'")?, g(ri, "O3'")?);
    let (pj, o5j, c5j, c4j, c3j, o3j) =
        (g(rj, "P")?, g(rj, "O5'")?, g(rj, "C5'")?, g(rj, "C4'")?, g(rj, "C3'")?, g(rj, "O3'")?);
    Some([
        dihedral_deg(c5i, c4i, c3i, o3i),
        dihedral_deg(c4i, c3i, o3i, pj),
        dihedral_deg(c3i, o3i, pj, o5j),
        dihedral_deg(o3i, pj, o5j, c5j),
        dihedral_deg(pj, o5j, c5j, c4j),
        dihedral_deg(o5j, c5j, c4j, c3j),
        dihedral_deg(c5j, c4j, c3j, o3j),
    ])
}

#[cfg(test)]
#[path = "tests/crossover_unit.rs"]
mod tests;
