//! Steric acceptance criteria on the coordinates an export delivers: heavy-atom
//! contacts, and the restrained bond angles of the crossover steps.
//!
//! A contact pair excludes hydrogens, the same residue and sequence-adjacent
//! residues, so a covalent step can never read as a clash. Counts come with a
//! per-1000-residue density, which is the only form in which designs of different
//! size compare. The neighbour search is a uniform-cell grid, not a double loop.
//!
//! Judge an export by these numbers as well as the O3'-P tolerance: a backbone step
//! can sit at 1.60 A and still drive two residues through each other.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeMap;

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::Strands;
use rnatwine_core::units::{COAXIAL_STEP_MID_NM, COAXIAL_STEP_RUNG_DEG};

use crate::crossover_unit::{self, InternalTargets};
use crate::residues::Residue;

/// A heavy-atom pair closer than this, Angstrom, is a contact.
///
/// Not a van der Waals radius: the closest non-bonded heavy-atom approach anywhere in
/// PDB 7PTQ is 2.42 A and in 7PTL 2.56 A (this module's own measure, hydrogens absent
/// from both deposits), so 2.6 A is the separation two deposited nucleotides essentially
/// never cross. Six pairs in 7PTQ and one in 7PTL fall under it.
pub const CONTACT_NEAR_ANG: f64 = 2.6;

/// A heavy-atom pair closer than this, Angstrom, is a SEVERE contact: closer than any
/// non-bonded pair of either deposit (7PTQ 2.42 A, 7PTL 2.56 A), so no deposited RNA
/// geometry explains one.
pub const CONTACT_SEVERE_ANG: f64 = 2.2;

/// Search radius of the neighbour grid, Angstrom.
///
/// Above [`CONTACT_NEAR_ANG`] so `closest_ang` is a real number on a clean structure
/// rather than "nothing under the threshold"; the grid cell is this wide.
pub const CONTACT_SEARCH_ANG: f64 = 4.0;

/// Residues this far apart in sequence or less are exempt: `|i - j| <= 1`.
///
/// The covalent step between consecutive residues puts O3' and P 1.6 A apart by
/// construction, and the sugar atoms either side of it closer than 2.6 A.
pub const CONTACT_SKIP_SEQ: usize = 1;

/// What a nucleotide does in the fold. The contact breakdown is by the pair of roles,
/// so a junction problem can be told from a duplex-packing problem.
///
/// Assigned by [`residue_roles`] with the precedence this declaration order gives:
/// a nucleotide bounding a crossover step is `Crossover` whatever else it is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Role {
    /// Bounds a helix-jumping backbone step.
    Crossover,
    /// Bounds a step between two helices sharing one axis.
    CoaxialSeam,
    /// Paired, and next in sequence to a kissing-loop run: the stem-to-loop weld.
    Weld,
    /// Kissing-loop paired.
    Kl,
    /// Unpaired inside a kissing-loop run: the loop flank.
    Flank,
    /// Paired, inside one helix.
    Helix,
    /// Everything else: a hairpin loop with no kissing loop, a linker, a strand end.
    LoopLinker,
}

impl Role {
    /// String label, for reports and CSV.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Crossover => "crossover",
            Self::CoaxialSeam => "coaxial_seam",
            Self::Weld => "weld",
            Self::Kl => "kl",
            Self::Flank => "flank",
            Self::Helix => "helix",
            Self::LoopLinker => "loop_linker",
        }
    }

    /// Every role, in precedence order.
    #[must_use]
    pub fn all() -> [Self; 7] {
        [
            Self::Crossover,
            Self::CoaxialSeam,
            Self::Weld,
            Self::Kl,
            Self::Flank,
            Self::Helix,
            Self::LoopLinker,
        ]
    }
}

/// One contact pair.
#[derive(Debug, Clone, PartialEq)]
pub struct Contact {
    /// Lower 0-based nucleotide index.
    pub i: usize,
    /// Upper 0-based nucleotide index.
    pub j: usize,
    /// Atom name on `i`.
    pub name_i: String,
    /// Atom name on `j`.
    pub name_j: String,
    /// Separation, Angstrom.
    pub d_ang: f64,
    /// Roles of `i` and `j`, in [`Role`] precedence order.
    pub roles: (Role, Role),
}

/// Every steric number of one structure.
#[derive(Debug, Clone, PartialEq)]
pub struct StericReport {
    /// Heavy atoms measured (hydrogens excluded).
    pub n_atoms: usize,
    /// Residues carrying at least one heavy atom.
    pub n_residues: usize,
    /// Pairs closer than [`CONTACT_NEAR_ANG`].
    pub n_near: usize,
    /// Pairs closer than [`CONTACT_SEVERE_ANG`].
    pub n_severe: usize,
    /// Closest eligible approach, Angstrom. Infinite when nothing is inside
    /// [`CONTACT_SEARCH_ANG`], which no real structure manages.
    pub closest_ang: f64,
    /// `(near, severe)` per role pair, the pair ordered by [`Role`] precedence.
    pub by_role: BTreeMap<(Role, Role), (usize, usize)>,
    /// Every contact under [`CONTACT_NEAR_ANG`], closest first.
    pub pairs: Vec<Contact>,
}

impl StericReport {
    /// [`Self::n_near`] per 1000 residues — the density the deposits are compared on
    /// (7PTQ 11.0, 7PTL 1.4).
    #[must_use]
    pub fn near_per_1000(&self) -> f64 {
        self.per_1000(self.n_near)
    }

    /// [`Self::n_severe`] per 1000 residues (both deposits: 0).
    #[must_use]
    pub fn severe_per_1000(&self) -> f64 {
        self.per_1000(self.n_severe)
    }

    fn per_1000(&self, n: usize) -> f64 {
        if self.n_residues == 0 {
            return 0.0;
        }
        1000.0 * n as f64 / self.n_residues as f64
    }

    /// One line carrying every number, so a count cannot be reported without its
    /// density or its closest approach.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "steric: {} heavy atoms, {} residues | < {CONTACT_NEAR_ANG} A {} ({:.1}/1000 res) | \
             < {CONTACT_SEVERE_ANG} A {} ({:.1}/1000 res) | closest {}",
            self.n_atoms,
            self.n_residues,
            self.n_near,
            self.near_per_1000(),
            self.n_severe,
            self.severe_per_1000(),
            if self.closest_ang.is_finite() {
                format!("{:.2} A", self.closest_ang)
            } else {
                format!("> {CONTACT_SEARCH_ANG} A")
            }
        )
    }

    /// The role-pair breakdown, worst class first. Empty when there is no contact.
    #[must_use]
    pub fn role_lines(&self) -> Vec<String> {
        let mut v: Vec<RolePair<'_>> = self.by_role.iter().filter(|(_, c)| c.0 > 0).collect();
        v.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
        v.iter()
            .map(|((a, b), (near, severe))| {
                format!(
                    "{:<14}|{:<14} < {CONTACT_NEAR_ANG} A {near:<5} < {CONTACT_SEVERE_ANG} A {severe}",
                    a.as_str(),
                    b.as_str()
                )
            })
            .collect()
    }

    /// `role_i,role_j,n_near,n_severe` rows, for a diagnostic dump.
    #[must_use]
    pub fn role_csv(&self) -> String {
        let mut s = String::from("role_i,role_j,n_near,n_severe\n");
        for ((a, b), (near, severe)) in &self.by_role {
            s.push_str(&format!("{},{},{near},{severe}\n", a.as_str(), b.as_str()));
        }
        s
    }
}

/// One entry of [`StericReport::by_role`]: the role pair and its `(near, severe)` counts.
type RolePair<'a> = (&'a (Role, Role), &'a (usize, usize));

/// The restrained bond angles of the crossover steps, on the delivered coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct AngleStats {
    /// Crossover steps scored — both nucleotides placed and carrying the atoms the
    /// angle list needs.
    pub n_steps: usize,
    /// Crossover steps in the design.
    pub n_declared: usize,
    /// Median over steps of the step's WORST restrained bond-angle deviation, degrees.
    pub median_deg: f64,
    /// The 90th percentile of the same, degrees.
    pub p90_deg: f64,
    /// The largest, degrees.
    pub max_deg: f64,
    /// Median over steps of the step's RMS deviation, degrees.
    pub median_rms_deg: f64,
    /// Per step: `(5' nucleotide, worst deviation, rms deviation)`, worst first.
    pub per_step: Vec<(usize, f64, f64)>,
}

impl AngleStats {
    /// One line with all three order statistics beside the deposits' own range.
    ///
    /// The deposited crossovers span 3.40-6.48 degrees of worst deviation by this same
    /// measure, so a median far above that is distortion the exporter introduced.
    #[must_use]
    pub fn line(&self) -> String {
        if self.n_steps == 0 {
            return format!("crossover bond angles: no step scored ({} declared)", self.n_declared);
        }
        format!(
            "crossover bond angles ({} of {} steps): worst-angle deviation median {:.1} deg, \
             p90 {:.1}, max {:.1}; rms median {:.1} (deposits 3.40-6.48 deg worst)",
            self.n_steps,
            self.n_declared,
            self.median_deg,
            self.p90_deg,
            self.max_deg,
            self.median_rms_deg
        )
    }
}

/// Which nucleotides play which role, from the case's own pairing and the coordinates
/// being exported.
///
/// The classification is the acceptance diagnostic's, read on this structure: a
/// helix-jumping step is one whose two nucleotides pair into non-adjacent partners and
/// whose two pair midpoints fail the coaxial test at
/// [`COAXIAL_STEP_MID_NM`] / [`COAXIAL_STEP_RUNG_DEG`] — the same two limits the coarse
/// model uses, on the coordinates being delivered rather than the built ones, since a
/// seam the relax opened is not a seam here either. A nucleotide bounding a step of two
/// classes takes the higher-precedence one; see [`Role`].
///
/// Kissing-loop pairs come from `case.kissing_loops` and are removed from the nested
/// set, so a forces file that lists them alongside the stem pairs classifies the same
/// as one that does not.
#[must_use]
pub fn residue_roles(case: &RelaxationCase, pos_ang: &[Vec3]) -> Vec<Role> {
    let n = case.n_nt();
    let mut kl_partner: Vec<Option<usize>> = vec![None; n];
    for kl in &case.kissing_loops {
        for &(a, b) in &kl.pairs {
            if a < n && b < n {
                kl_partner[a] = Some(b);
                kl_partner[b] = Some(a);
            }
        }
    }
    let mut partner: Vec<Option<usize>> = vec![None; n];
    for &(a, b) in &case.pairs {
        if a >= n || b >= n || kl_partner[a] == Some(b) {
            continue;
        }
        partner[a] = Some(b);
        partner[b] = Some(a);
    }
    // A kissing-loop run: a maximal run of nested-unpaired nucleotides holding a KL
    // pair. Its unpaired members are the loop and its flanks.
    let mut in_kl_run = vec![false; n];
    let mut i = 0usize;
    while i < n {
        if partner[i].is_some() {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < n && partner[j].is_none() {
            j += 1;
        }
        if (i..j).any(|k| kl_partner[k].is_some()) {
            in_kl_run[i..j].fill(true);
        }
        i = j;
    }
    let mut role: Vec<Role> = (0..n)
        .map(|k| {
            if in_kl_run[k] {
                if kl_partner[k].is_some() {
                    Role::Kl
                } else {
                    Role::Flank
                }
            } else if partner[k].is_some() {
                Role::Helix
            } else {
                Role::LoopLinker
            }
        })
        .collect();
    // The weld: a paired nucleotide next in sequence to a kissing-loop run.
    for k in 0..n {
        if partner[k].is_some() && ((k > 0 && in_kl_run[k - 1]) || (k + 1 < n && in_kl_run[k + 1]))
        {
            role[k] = Role::Weld;
        }
    }
    // Helix-jumping and coaxial-seam steps, which outrank everything above.
    for k in 0..n.saturating_sub(1) {
        let (Some(pi), Some(pj)) = (partner[k], partner[k + 1]) else { continue };
        if pi == pj + 1 {
            continue;
        }
        let cls = if is_coaxial(pos_ang, (k, pi), (k + 1, pj)) {
            Role::CoaxialSeam
        } else {
            Role::Crossover
        };
        for t in [k, k + 1] {
            role[t] = role[t].min(cls);
        }
    }
    role
}

/// Do two base pairs share one helical axis? The coaxial step test, in Angstrom.
fn is_coaxial(pos_ang: &[Vec3], a: (usize, usize), b: (usize, usize)) -> bool {
    let mid = |(i, j): (usize, usize)| {
        let (p, q) = (pos_ang[i], pos_ang[j]);
        [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])]
    };
    let rung = |(i, j): (usize, usize)| {
        let (p, q) = (pos_ang[i], pos_ang[j]);
        [q[0] - p[0], q[1] - p[1], q[2] - p[2]]
    };
    let (ma, mb) = (mid(a), mid(b));
    let d = norm([mb[0] - ma[0], mb[1] - ma[1], mb[2] - ma[2]]);
    let (ra, rb) = (rung(a), rung(b));
    let na = norm(ra) * norm(rb);
    if na < 1e-12 {
        return false;
    }
    let deg = (dot(ra, rb) / na).clamp(-1.0, 1.0).acos().to_degrees();
    d < 10.0 * COAXIAL_STEP_MID_NM && deg < COAXIAL_STEP_RUNG_DEG
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

/// True for a hydrogen or deuterium atom name, in either PDB spelling
/// (`H2'`, `1H5'`). No heavy atom of a nucleotide starts with either letter.
#[must_use]
pub fn is_hydrogen(name: &str) -> bool {
    name.trim()
        .chars()
        .find(|c| c.is_ascii_alphabetic())
        .is_some_and(|c| c.eq_ignore_ascii_case(&'H') || c.eq_ignore_ascii_case(&'D'))
}

/// Every heavy-atom contact of one structure, on a uniform-cell grid.
///
/// `atoms[i]` is nucleotide `i`, `None` when unplaced. `roles` must be parallel to it;
/// pass [`residue_roles`]'s output. Pairs inside one residue and within
/// [`CONTACT_SKIP_SEQ`] in sequence are exempt — but only within one molecule: two
/// strands numbered consecutively are sequence-near and covalently unrelated, and
/// exempting their contact would hide a real overlap.
///
/// Cost is linear in atoms: [`CONTACT_SEARCH_ANG`]-wide cells, 27 cells scanned per
/// atom, no all-pairs loop anywhere.
#[must_use]
pub fn contacts(atoms: &[Option<Residue>], roles: &[Role], strands: &Strands) -> StericReport {
    // The flat heavy-atom list; `owner` is the nucleotide, parallel to `pt`.
    let mut pt: Vec<Vec3> = Vec::new();
    let mut owner: Vec<usize> = Vec::new();
    let mut name: Vec<&str> = Vec::new();
    let mut n_residues = 0usize;
    for (i, r) in atoms.iter().enumerate() {
        let Some(r) = r else { continue };
        let mut any = false;
        for (nm, v) in r {
            if is_hydrogen(nm) {
                continue;
            }
            pt.push(*v);
            owner.push(i);
            name.push(nm);
            any = true;
        }
        if any {
            n_residues += 1;
        }
    }
    let cell = CONTACT_SEARCH_ANG;
    let key = |p: Vec3| {
        [(p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64, (p[2] / cell).floor() as i64]
    };
    let mut grid: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    for (k, p) in pt.iter().enumerate() {
        grid.entry(key(*p)).or_default().push(k);
    }
    let role_of = |i: usize| roles.get(i).copied().unwrap_or(Role::LoopLinker);
    let mut rep = StericReport {
        n_atoms: pt.len(),
        n_residues,
        n_near: 0,
        n_severe: 0,
        closest_ang: f64::INFINITY,
        by_role: BTreeMap::new(),
        pairs: Vec::new(),
    };
    let mut found: Vec<Contact> = Vec::new();
    for (a, &pa) in pt.iter().enumerate() {
        let c = key(pa);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(bucket) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &b in bucket {
                        // Each unordered pair once, and never inside or across a
                        // covalent step.
                        if b <= a
                            || (owner[b].abs_diff(owner[a]) <= CONTACT_SKIP_SEQ
                                && strands.same_strand(owner[a], owner[b]))
                        {
                            continue;
                        }
                        let d = norm([pt[b][0] - pa[0], pt[b][1] - pa[1], pt[b][2] - pa[2]]);
                        if d >= CONTACT_SEARCH_ANG {
                            continue;
                        }
                        rep.closest_ang = rep.closest_ang.min(d);
                        if d >= CONTACT_NEAR_ANG {
                            continue;
                        }
                        let (i, j) = (owner[a], owner[b]);
                        let (ri, rj) = (role_of(i), role_of(j));
                        let pair = (ri.min(rj), ri.max(rj));
                        let slot = rep.by_role.entry(pair).or_insert((0, 0));
                        slot.0 += 1;
                        rep.n_near += 1;
                        if d < CONTACT_SEVERE_ANG {
                            slot.1 += 1;
                            rep.n_severe += 1;
                        }
                        found.push(Contact {
                            i,
                            j,
                            name_i: name[a].to_string(),
                            name_j: name[b].to_string(),
                            d_ang: d,
                            roles: pair,
                        });
                    }
                }
            }
        }
    }
    found.sort_by(|x, y| x.d_ang.total_cmp(&y.d_ang));
    rep.pairs = found;
    rep
}

/// Every contact of one structure as CSV, for a per-pair diff against a deposit.
#[must_use]
pub fn contact_csv(rep: &StericReport) -> String {
    let mut s = String::from("res_i,res_j,atom_i,atom_j,d_ang,role_i,role_j\n");
    for c in &rep.pairs {
        s.push_str(&format!(
            "{},{},{},{},{:.4},{},{}\n",
            c.i + 1,
            c.j + 1,
            c.name_i,
            c.name_j,
            c.d_ang,
            c.roles.0.as_str(),
            c.roles.1.as_str()
        ));
    }
    s
}

/// Score every crossover step's restrained bond angles on the delivered coordinates.
///
/// Reuses [`crossover_unit::angle_deviation_as_given`], the same angle list
/// [`crossover_unit::UNIT_ANGLE_MAX_DEG`] rejects a fit by, so a deposited crossover and
/// an exported one are scored identically.
#[must_use]
pub fn crossover_angle_stats(
    atoms: &[Option<Residue>],
    case: &RelaxationCase,
    targets: &InternalTargets,
) -> AngleStats {
    let steps = crossover_unit::crossover_steps(case);
    let mut per: Vec<(usize, f64, f64)> = Vec::new();
    for &i in &steps {
        let (Some(Some(ri)), Some(Some(rj))) = (atoms.get(i), atoms.get(i + 1)) else { continue };
        let prev = i.checked_sub(1).and_then(|k| atoms.get(k)).and_then(Option::as_ref);
        let Some((rms, worst, _)) = crossover_unit::angle_deviation_as_given(ri, rj, prev, targets)
        else {
            continue;
        };
        per.push((i, worst, rms));
    }
    let mut worst: Vec<f64> = per.iter().map(|p| p.1).collect();
    let mut rms: Vec<f64> = per.iter().map(|p| p.2).collect();
    worst.sort_by(f64::total_cmp);
    rms.sort_by(f64::total_cmp);
    per.sort_by(|a, b| b.1.total_cmp(&a.1));
    AngleStats {
        n_steps: per.len(),
        n_declared: steps.len(),
        median_deg: quantile(&worst, 0.5),
        p90_deg: quantile(&worst, 0.9),
        max_deg: worst.last().copied().unwrap_or(f64::NAN),
        median_rms_deg: quantile(&rms, 0.5),
        per_step: per,
    }
}

/// Linear-interpolated quantile of a SORTED slice — NumPy's default method, so a
/// mirrored Python diagnostic reports the same number.
#[must_use]
pub fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let h = (sorted.len() - 1) as f64 * q;
    let lo = h.floor() as usize;
    let hi = (lo + 1).min(sorted.len() - 1);
    sorted[lo] + (h - lo as f64) * (sorted[hi] - sorted[lo])
}

#[cfg(test)]
#[path = "tests/steric.rs"]
mod tests;
