//! All-atom steric relief: after placement and closure, open heavy-atom overlaps by
//! minimising a restrained atomistic objective over every placed atom.
//!
//! Four groups, all in units of their own restraint width so the objective is
//! dimensionless: a repulsive-only soft core on non-bonded heavy-atom pairs, harmonic
//! bond lengths and bond angles at the residue library's ideal geometry, and harmonic
//! positional restraints to the placed coordinates. The repulsion is quadratic in the
//! overlap, not `1/r^12`: an atom pair 0.27 A apart has to be able to escape, and an
//! inverse power gives it an unusable gradient.
//!
//! The minimiser is the core crate's L-BFGS-B ([`rnatwine_core::solve::lbfgs`]);
//! [`crate::powell`] is a direction-set method and cannot carry 10^5 variables.
//!
//! Long-form notes: docs/pdb_export.md, "All-atom steric relief"

use std::collections::{BTreeMap, VecDeque};

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::Strands;
use rnatwine_core::solve::lbfgs;

use crate::crossover_unit::{
    angle_deg, LINK_C3_O3_P_DEG, LINK_O3_P_O5_DEG, LINK_O3_P_OP_DEG, LINK_P_O5_C5_DEG,
};
use crate::place::Placed;
use crate::repair::BOND_TARGET_ANG;
use crate::residues::{monomer_primed, Residue};
use crate::steric::is_hydrogen;

/// Target separation of a non-bonded heavy-atom pair, Angstrom.
///
/// Measured on the deposits, not taken from a van der Waals table. Over the 18 367
/// non-bonded heavy-atom pairs of PDB 7PTQ and 7PTL inside 4 A (hydrogens absent from
/// both, same and adjacent residues excluded, the acceptance measure's own exemptions),
/// the distribution's lower edge is: 7 pairs below 2.6 A, 36 below 2.7, 212 below 2.8,
/// closest 2.42 A. Its pooled 0.1th percentile is 2.666 A, which is this constant.
///
/// Two properties make it the right target rather than
/// [`crate::steric::CONTACT_NEAR_ANG`] itself.
/// It clears the criterion by 0.07 A, and the repulsion is soft — at equilibrium
/// against the positional group a relieved pair sits `displacement / 100` inside the
/// target (see [`RELIEF_POS_SD_ANG`]), so a target AT the criterion would leave a tail
/// of pairs a hundredth of an Angstrom under it. And it stays below the hydrogen-bond
/// shell, which the same distribution puts at 2.7-2.9 A: a target at the 1st percentile
/// (2.79 A) would push on 212 real deposited contacts.
pub const RELIEF_TARGET_ANG: f64 = 2.666;

/// Restraint width of the repulsion, Angstrom: [`crate::crossover_unit::UNIT_REPULSE_SD_ANG`]'s
/// value, so a residual overlap costs here what it costs in the crossover fit.
pub const RELIEF_REPULSE_SD_ANG: f64 = 0.05;

/// Restraint width of a bond length, Angstrom:
/// [`crate::crossover_unit::UNIT_BOND_SD_ANG`]'s value.
pub const RELIEF_BOND_SD_ANG: f64 = 0.02;

/// Restraint width of a bond angle, degrees:
/// [`crate::crossover_unit::UNIT_ANGLE_SD_DEG`]'s value.
pub const RELIEF_ANGLE_SD_DEG: f64 = 3.0;

/// Restraint width of a sugar stereocentre's signed volume, cubic Angstrom:
/// [`crate::crossover_unit::UNIT_CHIRAL_SD_ANG3`]'s value. The four sugar volumes are
/// 2.5-2.8 A^3 and a mirror image is 5 A^3 away, so an inversion is 17 sigma.
///
/// Part of the bonded group, not a fourth: bonds and angles alone leave a centre free
/// to invert through a planar arrangement, and a measured run without this term
/// inverted eight to nine centres per design.
pub const RELIEF_CHIRAL_SD_ANG3: f64 = 0.3;

/// Restraint width of an atom's position, Angstrom.
///
/// Chosen so the positional group is never what decides whether an overlap opens:
/// against the repulsion's `1 / 0.05^2` it is `1 / 0.5^2`, a stiffness ratio of 100 to
/// 1, so 0.3 A of residual overlap outweighs 0.3 A of displacement by two orders of
/// magnitude — while against the bond group's `1 / 0.02^2` it is 625 to 1 the other
/// way, so covalent geometry is never traded for space. Measured at 0.25, 0.5 and
/// 1.0 A: see the note in `docs/pdb_export.md`.
pub const RELIEF_POS_SD_ANG: f64 = 0.5;

/// Two atoms of one residue closer than this in the ideal monomer are bonded,
/// Angstrom. The longest bond in the library is P-O5' at 1.60 A and the shortest
/// non-bonded (1-3) pair is 2.29 A, so the two populations do not touch.
pub const RELIEF_BOND_MAX_ANG: f64 = 1.9;

/// Non-bonded pairs are listed out to [`RELIEF_TARGET_ANG`] plus this, Angstrom, and
/// the list is rebuilt every round. A pair starting beyond the list cutoff cannot
/// reach the target inside one round, and the report's contact counts are measured
/// from scratch afterwards rather than read off the list.
pub const RELIEF_LIST_BUFFER_ANG: f64 = 0.9;

/// Pairs separated by three bonds or fewer are exempt from the repulsion: their
/// separation is set by the bond and angle restraints, and a 1-4 pair in the A-form
/// monomer sits at 2.8-3.0 A, inside the target.
pub const RELIEF_EXCLUDE_DEPTH: usize = 3;

/// Minimisation rounds, each on a freshly built non-bonded list.
pub const RELIEF_ROUNDS: usize = 3;

/// L-BFGS-B iteration cap per round.
pub const RELIEF_MAXITER: usize = 2000;

/// L-BFGS-B projected-gradient tolerance. Loose against the solver's own default
/// (`1e-10`): the objective carries 10^5 variables and its gradient never reaches
/// that, so the default would spend the iteration cap on a converged structure.
pub const RELIEF_GTOL: f64 = 1.0e-4;

/// L-BFGS-B relative-objective tolerance.
pub const RELIEF_FTOL: f64 = 1.0e-12;

/// L-BFGS-B correction-pair memory. Ten pairs on 10^5 variables is 26 MB; the
/// solver's default of 30 buys nothing on an objective this well conditioned.
pub const RELIEF_MAXCOR: usize = 10;

/// What one round did.
#[derive(Debug, Clone, PartialEq)]
pub struct ReliefRound {
    /// Non-bonded pairs in this round's list.
    pub n_pairs: usize,
    /// Objective at the round's start.
    pub e_start: f64,
    /// Objective at its end.
    pub e_end: f64,
    /// The repulsion group alone, start and end.
    pub repulsion: (f64, f64),
    /// The positional group alone at the end.
    pub positional: f64,
    /// Iterations and objective evaluations.
    pub n_iter: usize,
    /// Objective evaluations.
    pub n_fev: usize,
    /// The solver's own exit label.
    pub exit: String,
    /// Rebuilding this round's non-bonded pair list, milliseconds.
    pub pairs_ms: f64,
    /// Time inside the objective over the round, milliseconds. `minimize_ms` minus this is
    /// the solver's own vector work, which is what bounds the win from making the
    /// objective faster.
    pub energy_ms: f64,
    /// The minimisation itself, milliseconds. Divided by `n_fev` this is the cost of
    /// one objective-and-gradient evaluation plus its share of the solver's own
    /// vector work.
    pub minimize_ms: f64,
}

/// What [`relieve`] did, and what it cost.
#[derive(Debug, Clone, PartialEq)]
pub struct ReliefReport {
    /// Whether the pass ran at all.
    pub ran: bool,
    /// Atoms moved (every placed heavy atom).
    pub n_atoms: usize,
    /// Bond restraints.
    pub n_bonds: usize,
    /// Bond-angle restraints.
    pub n_angles: usize,
    /// Sugar stereocentre restraints.
    pub n_chiral: usize,
    /// Pairs exempt from the repulsion because they are three bonds apart or fewer.
    pub n_excluded: usize,
    /// Per round, in order.
    pub rounds: Vec<ReliefRound>,
    /// Heavy-atom rmsd from the placed coordinates, Angstrom — the fold-moved test.
    pub rmsd_ang: f64,
    /// The largest single-atom displacement, Angstrom.
    pub max_move_ang: f64,
    /// Worst restrained bond deviation before and after, Angstrom.
    pub bond_worst: (f64, f64),
    /// Worst restrained bond-angle deviation before and after, degrees.
    pub angle_worst: (f64, f64),
    /// Where those four numbers sit: `(bond before, angle before, bond after, angle
    /// after)`. A wildly deviating restraint is a target on the wrong atoms far more
    /// often than a broken structure, and this is how the two are told apart.
    pub worst_at: (String, String, String, String),
    /// Sugar stereocentres whose signed volume disagrees in sign with the ideal
    /// monomer's, before and after. The AFTER number must not exceed the before one;
    /// it is the pass's chirality guard.
    pub inverted: (usize, usize),
    /// Flattening, the restraint lists and the exemption search, milliseconds. Paid
    /// once, before the first round.
    pub setup_ms: f64,
    /// [`relieve`] end to end, milliseconds.
    pub total_ms: f64,
}

impl ReliefReport {
    /// One line with the cost and the guard numbers, so a clash count cannot be
    /// reported without what was paid for it.
    #[must_use]
    pub fn line(&self) -> String {
        if !self.ran {
            return "steric relief: off".to_string();
        }
        let (it, fev): (usize, usize) =
            self.rounds.iter().fold((0, 0), |(a, b), r| (a + r.n_iter, b + r.n_fev));
        format!(
            "steric relief: {} atoms, {} bond / {} angle / \
             {} chiral | {} pairs exempt | {} round(s), {it} iteration(s), {fev} \
             evaluation(s) | rmsd from placed {:.3} A (largest move {:.3}) | worst bond \
             {:.4} -> {:.4} A, worst angle {:.1} -> {:.1} deg | {} inverted stereocentre(s) left",
            self.n_atoms,
            self.n_bonds,
            self.n_angles,
            self.n_chiral,
            self.n_excluded,
            self.rounds.len(),
            self.rmsd_ang,
            self.max_move_ang,
            self.bond_worst.0,
            self.bond_worst.1,
            self.angle_worst.0,
            self.angle_worst.1,
            self.inverted.1
        ) + &format!(
            "\n  worst before: bond {} at {}, angle {} at {} | worst after: bond at {}, angle at {}",
            self.bond_worst.0, self.worst_at.0, self.angle_worst.0, self.worst_at.1,
            self.worst_at.2, self.worst_at.3
        ) + &format!(" | inverted stereocentres {} -> {}", self.inverted.0, self.inverted.1)
            + &format!(" | {:.0} ms total, setup {:.0} ms", self.total_ms, self.setup_ms)
    }

    /// Per-round lines: the repulsion group is the one to watch, since it is the
    /// overlap the pass exists to remove.
    #[must_use]
    pub fn round_lines(&self) -> Vec<String> {
        self.rounds
            .iter()
            .enumerate()
            .map(|(k, r)| {
                format!(
                    "round {k}: {} pair(s) | E {:.1} -> {:.1} | repulsion {:.1} -> {:.1} | \
                     positional {:.1} | {} iteration(s), {} evaluation(s), {} | pair list \
                     {:.0} ms, minimise {:.0} ms ({:.2} ms/evaluation, {:.0} evaluation/s), \
                     objective {:.0} ms ({:.0}% of minimise, {:.3} ms/evaluation)",
                    r.n_pairs,
                    r.e_start,
                    r.e_end,
                    r.repulsion.0,
                    r.repulsion.1,
                    r.positional,
                    r.n_iter,
                    r.n_fev,
                    r.exit,
                    r.pairs_ms,
                    r.minimize_ms,
                    if r.n_fev == 0 { 0.0 } else { r.minimize_ms / r.n_fev as f64 },
                    if r.minimize_ms <= 0.0 { 0.0 } else { 1.0e3 * r.n_fev as f64 / r.minimize_ms },
                    r.energy_ms,
                    if r.minimize_ms <= 0.0 { 0.0 } else { 100.0 * r.energy_ms / r.minimize_ms },
                    if r.n_fev == 0 { 0.0 } else { r.energy_ms / r.n_fev as f64 },
                )
            })
            .collect()
    }
}

/// The flat atom table the objective is written over.
struct Atoms {
    /// `(residue, atom slot within the residue)` per flat atom index.
    at: Vec<(usize, usize)>,
    /// Current coordinates, `3 * n` long.
    x: Vec<f64>,
    /// The placed coordinates, the positional restraint's target.
    x0: Vec<f64>,
    /// `residue -> atom name -> flat index`.
    index: BTreeMap<usize, BTreeMap<String, usize>>,
}

/// Flatten every placed heavy atom, keeping the residue and slot each came from so the
/// result can be written back in place.
fn flatten(placed: &Placed) -> Atoms {
    let mut a = Atoms { at: Vec::new(), x: Vec::new(), x0: Vec::new(), index: BTreeMap::new() };
    for (&i, r) in placed {
        for (slot, (name, v)) in r.iter().enumerate() {
            if is_hydrogen(name) {
                continue;
            }
            a.index.entry(i).or_default().insert(name.clone(), a.at.len());
            a.at.push((i, slot));
            a.x.extend_from_slice(v);
            a.x0.extend_from_slice(v);
        }
    }
    a
}

/// The ideal residue geometry as restraint lists, derived from the monomer library.
///
/// A bond is any monomer atom pair inside [`RELIEF_BOND_MAX_ANG`]; an angle is any two
/// bonds sharing a central atom. That covers the base ring and its substituents as well
/// as the sugar-phosphate, so relief cannot open space by flattening a base — and it is
/// read off the library rather than hand-listed, so a library change cannot leave a
/// stale table behind. `targets`' own tables are the same values by construction and are
/// used for the atoms the monomer's own naming does not reach.
struct Ideal {
    /// `(name_a, name_b, target)`, Angstrom.
    bonds: Vec<(String, String, f64)>,
    /// `(name_a, name_b, name_c, target)`, degrees, `b` central.
    angles: Vec<(String, String, String, f64)>,
    /// `(centre, a, b, d, signed volume)` per sugar stereocentre, cubic Angstrom.
    chiral: Vec<(String, String, String, String, f64)>,
}

fn ideal_for(monomer: &Residue) -> Ideal {
    let heavy: Vec<(&String, &Vec3)> =
        monomer.iter().filter(|(n, _)| !is_hydrogen(n)).map(|(n, v)| (n, v)).collect();
    let d = |a: &Vec3, b: &Vec3| {
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    };
    let mut bonds = Vec::new();
    let mut adj: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for a in 0..heavy.len() {
        for b in (a + 1)..heavy.len() {
            let len = d(heavy[a].1, heavy[b].1);
            if len >= RELIEF_BOND_MAX_ANG {
                continue;
            }
            bonds.push((heavy[a].0.clone(), heavy[b].0.clone(), len));
            adj.entry(heavy[a].0).or_default().push(heavy[b].0);
            adj.entry(heavy[b].0).or_default().push(heavy[a].0);
        }
    }
    let pos = |n: &str| heavy.iter().find(|(m, _)| m.as_str() == n).map(|(_, v)| *v);
    let mut angles = Vec::new();
    for (&centre, ns) in &adj {
        for p in 0..ns.len() {
            for q in (p + 1)..ns.len() {
                let (Some(a), Some(b), Some(c)) = (pos(ns[p]), pos(centre), pos(ns[q])) else {
                    continue;
                };
                angles.push((
                    ns[p].to_string(),
                    centre.to_string(),
                    ns[q].to_string(),
                    angle_deg(*a, *b, *c),
                ));
            }
        }
    }
    let glyco = if pos("N9").is_some() { "N9" } else { "N1" };
    let mut chiral = Vec::new();
    for (c, x, y, z) in CHIRAL_CENTRES {
        let z = if z == "N" { glyco } else { z };
        let (Some(pc), Some(pa), Some(pb), Some(pd)) = (pos(c), pos(x), pos(y), pos(z)) else {
            continue;
        };
        chiral.push((
            c.to_string(),
            x.to_string(),
            y.to_string(),
            z.to_string(),
            signed_volume(*pc, *pa, *pb, *pd),
        ));
    }
    Ideal { bonds, angles, chiral }
}

/// Sugar stereocentres as `(centre, a, b, c)`; `N` is the glycosidic nitrogen. The
/// same four [`crate::crossover_unit`] restrains, so the two objectives cannot disagree
/// about which centres matter.
const CHIRAL_CENTRES: [(&str, &str, &str, &str); 4] = [
    ("C1'", "O4'", "C2'", "N"),
    ("C2'", "C1'", "C3'", "O2'"),
    ("C3'", "C2'", "C4'", "O3'"),
    ("C4'", "C3'", "O4'", "C5'"),
];

/// Signed volume at `c`: `(a-c) . ((b-c) x (d-c))`.
fn signed_volume(c: Vec3, a: Vec3, b: Vec3, d: Vec3) -> f64 {
    dot(sub(a, c), cross(sub(b, c), sub(d, c)))
}

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The restraint lists, in flat atom indices.
struct Restraints {
    bond: Vec<(usize, usize, f64)>,
    angle: Vec<(usize, usize, usize, f64)>,
    /// The bond graph, for the 1-2/1-3/1-4 exemption.
    adj: Vec<Vec<usize>>,
    /// `(centre, a, b, d, target volume)` in flat indices.
    chiral: Vec<(usize, usize, usize, usize, f64)>,
    /// `(residue, atom names)` per bond and per angle, so the worst deviation can be
    /// named. A target on the wrong atoms is otherwise invisible.
    bond_at: Vec<String>,
    angle_at: Vec<String>,
}

/// Build every bonded restraint: each residue's ideal internal geometry, plus the
/// inter-residue phosphodiester bond and the four linkage angles measured on 7PTQ.
fn restraints(
    a: &Atoms,
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    strands: &Strands,
) -> Restraints {
    let mut bond = Vec::new();
    let mut angle = Vec::new();
    let mut chiral: Vec<(usize, usize, usize, usize, f64)> = Vec::new();
    let mut bond_at: Vec<String> = Vec::new();
    let mut angle_at: Vec<String> = Vec::new();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); a.at.len()];
    let mut cache: BTreeMap<char, Ideal> = BTreeMap::new();
    for (&i, names) in &a.index {
        let base = seq.get(i).copied().unwrap_or('A');
        let key = crate::residues::lib_base(base);
        if let std::collections::btree_map::Entry::Vacant(e) = cache.entry(key) {
            let Ok(m) = monomer_primed(lib, base) else { continue };
            e.insert(ideal_for(&m));
        }
        let id = &cache[&key];
        // The residue's own spelling of a library name: `OP1` may be written `O1P`.
        let slot = |n: &str| {
            names.get(n).copied().or_else(|| {
                let alt = match n {
                    "OP1" => "O1P",
                    "OP2" => "O2P",
                    "O1P" => "OP1",
                    "O2P" => "OP2",
                    _ => return None,
                };
                names.get(alt).copied()
            })
        };
        for (x, y, t) in &id.bonds {
            if let (Some(p), Some(q)) = (slot(x), slot(y)) {
                bond.push((p, q, *t));
                bond_at.push(format!("res {} {base} {x}-{y}", i + 1));
                adj[p].push(q);
                adj[q].push(p);
            }
        }
        for (x, y, z, t) in &id.angles {
            if let (Some(p), Some(q), Some(r)) = (slot(x), slot(y), slot(z)) {
                angle.push((p, q, r, *t));
                angle_at.push(format!("res {} {base} {x}-{y}-{z}", i + 1));
            }
        }
        for (c, x, y, z, t) in &id.chiral {
            if let (Some(ic), Some(ia), Some(ib), Some(idd)) = (slot(c), slot(x), slot(y), slot(z))
            {
                chiral.push((ic, ia, ib, idd, *t));
            }
        }
    }
    // The covalent link, and the angles either side of it.
    for (&i, names) in &a.index {
        // No covalent link across a molecule boundary: restraining one would pull two
        // separate molecules together at every minimiser step.
        let Some(j) = strands.next(i) else { continue };
        let Some(next) = a.index.get(&j) else { continue };
        let g = |m: &BTreeMap<String, usize>, n: &str| {
            m.get(n).copied().or_else(|| m.get(&crate::residues::unprime(n)).copied())
        };
        let (Some(o3), Some(p)) = (g(names, "O3'"), g(next, "P")) else { continue };
        bond.push((o3, p, BOND_TARGET_ANG));
        bond_at.push(format!("link {}-{} O3'-P", i + 1, i + 2));
        adj[o3].push(p);
        adj[p].push(o3);
        if let Some(c3) = g(names, "C3'") {
            angle.push((c3, o3, p, LINK_C3_O3_P_DEG));
            angle_at.push(format!("link {}-{} C3'-O3'-P", i + 1, i + 2));
        }
        if let Some(o5) = g(next, "O5'") {
            angle.push((o3, p, o5, LINK_O3_P_O5_DEG));
            angle_at.push(format!("link {}-{} O3'-P-O5'", i + 1, i + 2));
            if let Some(c5) = g(next, "C5'") {
                angle.push((p, o5, c5, LINK_P_O5_C5_DEG));
                angle_at.push(format!("link {}-{} P-O5'-C5'", i + 1, i + 2));
            }
        }
        for op in ["OP1", "OP2", "O1P", "O2P"] {
            if let Some(k) = next.get(op).copied() {
                angle.push((o3, p, k, LINK_O3_P_OP_DEG));
                angle_at.push(format!("link {}-{} O3'-P-{op}", i + 1, i + 2));
            }
        }
    }
    Restraints { bond, angle, chiral, adj, bond_at, angle_at }
}

/// Pairs three bonds apart or fewer, by breadth-first search on the bond graph.
///
/// Returned sorted, for `binary_search`: a set of this size (about five per atom) costs
/// several times the coordinates in a `BTreeSet` and is only ever queried.
fn excluded(adj: &[Vec<usize>]) -> Vec<(u32, u32)> {
    let mut out: Vec<(u32, u32)> = Vec::new();
    for src in 0..adj.len() {
        let mut seen: BTreeMap<usize, usize> = BTreeMap::from([(src, 0)]);
        let mut q = VecDeque::from([src]);
        while let Some(u) = q.pop_front() {
            let du = seen[&u];
            if du >= RELIEF_EXCLUDE_DEPTH {
                continue;
            }
            for &v in &adj[u] {
                if let std::collections::btree_map::Entry::Vacant(e) = seen.entry(v) {
                    e.insert(du + 1);
                    q.push_back(v);
                }
            }
        }
        for (&v, _) in seen.iter().filter(|(&v, _)| v > src) {
            out.push((src as u32, v as u32));
        }
    }
    out.sort_unstable();
    out
}

/// The non-bonded pair list: heavy-atom pairs inside the list cutoff that are not
/// exempt, on a uniform-cell grid.
fn pair_list(a: &Atoms, exempt: &[(u32, u32)]) -> Vec<(usize, usize)> {
    let cut = RELIEF_TARGET_ANG + RELIEF_LIST_BUFFER_ANG;
    let n = a.at.len();
    let mut grid: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    let key = |k: usize| {
        [
            (a.x[3 * k] / cut).floor() as i64,
            (a.x[3 * k + 1] / cut).floor() as i64,
            (a.x[3 * k + 2] / cut).floor() as i64,
        ]
    };
    for k in 0..n {
        grid.entry(key(k)).or_default().push(k);
    }
    let mut out = Vec::new();
    for p in 0..n {
        let c = key(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(b) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else { continue };
                    for &q in b {
                        if q <= p || exempt.binary_search(&(p as u32, q as u32)).is_ok() {
                            continue;
                        }
                        let d = [
                            a.x[3 * q] - a.x[3 * p],
                            a.x[3 * q + 1] - a.x[3 * p + 1],
                            a.x[3 * q + 2] - a.x[3 * p + 2],
                        ];
                        if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < cut * cut {
                            out.push((p, q));
                        }
                    }
                }
            }
        }
    }
    out
}

/// The objective and its gradient. Returns `(total, repulsion, positional)`; `g` is
/// overwritten.
fn energy(
    x: &[f64],
    g: &mut [f64],
    r: &Restraints,
    pairs: &[(usize, usize)],
    x0: &[f64],
) -> (f64, f64, f64) {
    g.fill(0.0);
    let get = |k: usize| [x[3 * k], x[3 * k + 1], x[3 * k + 2]];
    let w_bond = 1.0 / (RELIEF_BOND_SD_ANG * RELIEF_BOND_SD_ANG);
    let w_ang = 1.0 / (RELIEF_ANGLE_SD_DEG * RELIEF_ANGLE_SD_DEG);
    let w_pos = 1.0 / (RELIEF_POS_SD_ANG * RELIEF_POS_SD_ANG);
    let w_rep = 1.0 / (RELIEF_REPULSE_SD_ANG * RELIEF_REPULSE_SD_ANG);

    let mut e_bonded = 0.0;
    for &(p, q, t) in &r.bond {
        let (a, b) = (get(p), get(q));
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if len < 1e-9 {
            continue;
        }
        let dev = len - t;
        e_bonded += w_bond * dev * dev;
        let s = 2.0 * w_bond * dev / len;
        for k in 0..3 {
            g[3 * p + k] -= s * d[k];
            g[3 * q + k] += s * d[k];
        }
    }
    for &(p, q, s, t) in &r.angle {
        let (a, b, c) = (get(p), get(q), get(s));
        let u = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let v = [c[0] - b[0], c[1] - b[1], c[2] - b[2]];
        let (cu, cv) = (norm(u), norm(v));
        if cu < 1e-9 || cv < 1e-9 {
            continue;
        }
        let cos = (dot(u, v) / (cu * cv)).clamp(-1.0, 1.0);
        let sin = (1.0 - cos * cos).sqrt();
        let dev = cos.acos().to_degrees() - t;
        e_bonded += w_ang * dev * dev;
        if sin < 1e-8 {
            continue;
        }
        // dE/dcos = dE/dtheta_deg * dtheta_deg/dcos, and dtheta/dcos = -1/sin.
        let dedc = 2.0 * w_ang * dev * (-std::f64::consts::PI.recip() * 180.0) / sin;
        let mut ga = [0.0; 3];
        let mut gc = [0.0; 3];
        for k in 0..3 {
            ga[k] = dedc * (v[k] / cv - cos * u[k] / cu) / cu;
            gc[k] = dedc * (u[k] / cu - cos * v[k] / cv) / cv;
            g[3 * p + k] += ga[k];
            g[3 * s + k] += gc[k];
            g[3 * q + k] -= ga[k] + gc[k];
        }
    }
    let w_chi = 1.0 / (RELIEF_CHIRAL_SD_ANG3 * RELIEF_CHIRAL_SD_ANG3);
    for &(ic, ia, ib, idd, t) in &r.chiral {
        let (c, a, b, d) = (get(ic), get(ia), get(ib), get(idd));
        let (u, v, w) = (sub(a, c), sub(b, c), sub(d, c));
        let vol = dot(u, cross(v, w));
        let dev = vol - t;
        e_bonded += w_chi * dev * dev;
        let f = 2.0 * w_chi * dev;
        let (ga, gb, gd) = (cross(v, w), cross(w, u), cross(u, v));
        for k in 0..3 {
            g[3 * ia + k] += f * ga[k];
            g[3 * ib + k] += f * gb[k];
            g[3 * idd + k] += f * gd[k];
            g[3 * ic + k] -= f * (ga[k] + gb[k] + gd[k]);
        }
    }
    let mut e_pos = 0.0;
    for k in 0..x.len() {
        let d = x[k] - x0[k];
        e_pos += w_pos * d * d;
        g[k] += 2.0 * w_pos * d;
    }
    // Repulsive only: a pair at or beyond the target contributes nothing, so the term
    // cannot pull two residues together or bias the fold.
    let mut e_rep = 0.0;
    for &(p, q) in pairs {
        let (a, b) = (get(p), get(q));
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if len >= RELIEF_TARGET_ANG || len < 1e-9 {
            continue;
        }
        let over = RELIEF_TARGET_ANG - len;
        e_rep += w_rep * over * over;
        let s = -2.0 * w_rep * over / len;
        for k in 0..3 {
            g[3 * p + k] -= s * d[k];
            g[3 * q + k] += s * d[k];
        }
    }
    (e_bonded + e_pos + e_rep, e_rep, e_pos)
}

/// Atoms one worker must be given before another is used.
const RELIEF_PAR_MIN_ATOMS: usize = 4000;

/// Workers below which the objective runs serially, whatever the machine offers.
///
/// The parallel form evaluates each term once per atom it touches — about 2.8 times the
/// serial term count — and pays one scoped-thread fan-out per evaluation, so it needs
/// enough workers to earn the redundancy back. Measured against the serial objective
/// across the design panel: below this the parallel form is 3-13% SLOWER end to end,
/// at and above it 11% faster on the relief pass. Raising it costs nothing but speed
/// on large structures; the worker count never changes the result.
const RELIEF_PAR_MIN_WORKERS: usize = 8;

/// Term indices grouped by the atom they touch.
///
/// `item[off[a]..off[a + 1]]` is `(term index, the atom's role in that term)`, ordered
/// by term index and, within a term, by role. Roles are positions in the term tuple, so
/// a walk can apply the right sign without looking the atom up again.
struct Csr {
    off: Vec<u32>,
    item: Vec<(u32, u8)>,
}

impl Csr {
    /// One atom's `(term, role)` run.
    fn of(&self, a: usize) -> &[(u32, u8)] {
        &self.item[self.off[a] as usize..self.off[a + 1] as usize]
    }
}

/// Group `(atom, term, role)` triples by atom, keeping term order inside each atom.
///
/// A counting sort: the input is generated in term order and, within a term, in the
/// order [`energy`] applies that term's gradient contributions, and appending to each
/// atom's run preserves both — which is what makes the parallel walk reproduce the
/// serial accumulation sequence.
fn csr_from(n_atom: usize, triples: &[(u32, u32, u8)]) -> Csr {
    let mut off = vec![0u32; n_atom + 1];
    for &(a, _, _) in triples {
        off[a as usize + 1] += 1;
    }
    for a in 0..n_atom {
        off[a + 1] += off[a];
    }
    let mut cur = off.clone();
    let mut item = vec![(0u32, 0u8); triples.len()];
    for &(a, t, role) in triples {
        let p = &mut cur[a as usize];
        item[*p as usize] = (t, role);
        *p += 1;
    }
    Csr { off, item }
}

/// Which restraints and pairs touch each atom, in the order [`energy`] visits them.
///
/// The gradient is a scatter-add, so a parallel evaluation must not split the term
/// lists and fold partial gradient buffers: a slot's sum would be re-associated and its
/// last bits would move with the chunk count, which moves the minimiser's path and so
/// the exported coordinates. Instead each atom is owned by exactly one worker, which
/// walks that atom's incident terms in the global order — bonds, angles, chiral,
/// positional, pairs — so every gradient slot accumulates in exactly the sequence the
/// serial objective used. The price is that a term is evaluated once per atom it
/// touches, which is why the parallel form only pays off above
/// [`RELIEF_PAR_MIN_ATOMS`] atoms per worker.
struct Incidence {
    bond: Csr,
    angle: Csr,
    chiral: Csr,
    pair: Csr,
    /// Start of each scalar group in the per-term energy scratch:
    /// `(angles, chiral, pairs, end)`. Bonds start at zero.
    off: (usize, usize, usize, usize),
    /// Workers the objective fans out to, or 1 to run it serially. Decided here, once
    /// per round: reading the environment and the core count is far too expensive to
    /// repeat on every one of the round's thousands of evaluations.
    workers: usize,
}

impl Incidence {
    /// Build for one round's pair list. Roles are the positions in the term tuple, in
    /// the order [`energy`] applies them.
    fn build(n_atom: usize, r: &Restraints, pairs: &[(usize, usize)]) -> Self {
        let mut t: Vec<(u32, u32, u8)> = Vec::with_capacity(2 * r.bond.len());
        for (i, &(p, q, _)) in r.bond.iter().enumerate() {
            t.push((p as u32, i as u32, 0));
            t.push((q as u32, i as u32, 1));
        }
        let bond = csr_from(n_atom, &t);
        t.clear();
        t.reserve(3 * r.angle.len());
        for (i, &(p, q, s, _)) in r.angle.iter().enumerate() {
            t.push((p as u32, i as u32, 0));
            t.push((s as u32, i as u32, 1));
            t.push((q as u32, i as u32, 2));
        }
        let angle = csr_from(n_atom, &t);
        t.clear();
        t.reserve(4 * r.chiral.len());
        for (i, &(ic, ia, ib, idd, _)) in r.chiral.iter().enumerate() {
            t.push((ia as u32, i as u32, 0));
            t.push((ib as u32, i as u32, 1));
            t.push((idd as u32, i as u32, 2));
            t.push((ic as u32, i as u32, 3));
        }
        let chiral = csr_from(n_atom, &t);
        t.clear();
        t.reserve(2 * pairs.len());
        for (i, &(p, q)) in pairs.iter().enumerate() {
            t.push((p as u32, i as u32, 0));
            t.push((q as u32, i as u32, 1));
        }
        let pair = csr_from(n_atom, &t);
        let (a, c) = (r.bond.len(), r.bond.len() + r.angle.len());
        let p = c + r.chiral.len();
        let want = n_atom / RELIEF_PAR_MIN_ATOMS;
        let workers = if want < RELIEF_PAR_MIN_WORKERS || n_atom == 0 {
            1
        } else {
            crate::par::threads(want)
        };
        Incidence { bond, angle, chiral, pair, off: (a, c, p, p + pairs.len()), workers }
    }
}

/// One atom's three gradient components, accumulated in [`energy`]'s order.
fn grad_atom(
    a: usize,
    x: &[f64],
    r: &Restraints,
    pairs: &[(usize, usize)],
    x0: &[f64],
    inc: &Incidence,
) -> [f64; 3] {
    let get = |k: usize| [x[3 * k], x[3 * k + 1], x[3 * k + 2]];
    let w_bond = 1.0 / (RELIEF_BOND_SD_ANG * RELIEF_BOND_SD_ANG);
    let w_ang = 1.0 / (RELIEF_ANGLE_SD_DEG * RELIEF_ANGLE_SD_DEG);
    let w_pos = 1.0 / (RELIEF_POS_SD_ANG * RELIEF_POS_SD_ANG);
    let w_rep = 1.0 / (RELIEF_REPULSE_SD_ANG * RELIEF_REPULSE_SD_ANG);
    let w_chi = 1.0 / (RELIEF_CHIRAL_SD_ANG3 * RELIEF_CHIRAL_SD_ANG3);
    let mut out = [0.0f64; 3];
    for &(t, role) in inc.bond.of(a) {
        let (p, q, tgt) = r.bond[t as usize];
        let (pa, pb) = (get(p), get(q));
        let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if len < 1e-9 {
            continue;
        }
        let s = 2.0 * w_bond * (len - tgt) / len;
        for k in 0..3 {
            if role == 0 {
                out[k] -= s * d[k];
            } else {
                out[k] += s * d[k];
            }
        }
    }
    for &(t, role) in inc.angle.of(a) {
        let (p, q, s_, tgt) = r.angle[t as usize];
        let (pa, pb, pc) = (get(p), get(q), get(s_));
        let u = [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]];
        let v = [pc[0] - pb[0], pc[1] - pb[1], pc[2] - pb[2]];
        let (cu, cv) = (norm(u), norm(v));
        if cu < 1e-9 || cv < 1e-9 {
            continue;
        }
        let cos = (dot(u, v) / (cu * cv)).clamp(-1.0, 1.0);
        let sin = (1.0 - cos * cos).sqrt();
        let dev = cos.acos().to_degrees() - tgt;
        // The serial objective adds this term's energy before this test and its
        // gradient after it, so a near-degenerate angle is priced but not moved.
        if sin < 1e-8 {
            continue;
        }
        let dedc = 2.0 * w_ang * dev * (-std::f64::consts::PI.recip() * 180.0) / sin;
        for k in 0..3 {
            let ga = dedc * (v[k] / cv - cos * u[k] / cu) / cu;
            let gc = dedc * (u[k] / cu - cos * v[k] / cv) / cv;
            match role {
                0 => out[k] += ga,
                1 => out[k] += gc,
                _ => out[k] -= ga + gc,
            }
        }
    }
    for &(t, role) in inc.chiral.of(a) {
        let (ic, ia, ib, idd, tgt) = r.chiral[t as usize];
        let (c, pa, pb, pd) = (get(ic), get(ia), get(ib), get(idd));
        let (u, v, w) = (sub(pa, c), sub(pb, c), sub(pd, c));
        let f = 2.0 * w_chi * (dot(u, cross(v, w)) - tgt);
        let (ga, gb, gd) = (cross(v, w), cross(w, u), cross(u, v));
        for k in 0..3 {
            match role {
                0 => out[k] += f * ga[k],
                1 => out[k] += f * gb[k],
                2 => out[k] += f * gd[k],
                _ => out[k] -= f * (ga[k] + gb[k] + gd[k]),
            }
        }
    }
    for k in 0..3 {
        out[k] += 2.0 * w_pos * (x[3 * a + k] - x0[3 * a + k]);
    }
    for &(t, role) in inc.pair.of(a) {
        let (p, q) = pairs[t as usize];
        let (pa, pb) = (get(p), get(q));
        let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if len >= RELIEF_TARGET_ANG || len < 1e-9 {
            continue;
        }
        let s = -2.0 * w_rep * (RELIEF_TARGET_ANG - len) / len;
        for k in 0..3 {
            if role == 0 {
                out[k] -= s * d[k];
            } else {
                out[k] += s * d[k];
            }
        }
    }
    out
}

/// One term's energy contribution, by its index in the concatenated scalar scratch.
///
/// A term the objective skips contributes `0.0`. Adding it back is a bitwise no-op: the
/// accumulators start at `+0.0` and every contribution is non-negative, so the running
/// sum is never `-0.0`, the one value `+ 0.0` would change.
///
/// Each expression is written exactly as [`energy`] writes it, weight first and
/// left-associated. `w * dev * dev` and `dev * dev / sd.powi(2)` are the same algebra
/// and different arithmetic — they disagree in the last bit for most deviations, which
/// is enough to move the minimiser onto a different path.
fn term_energy(
    i: usize,
    x: &[f64],
    r: &Restraints,
    pairs: &[(usize, usize)],
    off: (usize, usize, usize, usize),
) -> f64 {
    let get = |k: usize| [x[3 * k], x[3 * k + 1], x[3 * k + 2]];
    if i < off.0 {
        let w_bond = 1.0 / (RELIEF_BOND_SD_ANG * RELIEF_BOND_SD_ANG);
        let (p, q, tgt) = r.bond[i];
        let (pa, pb) = (get(p), get(q));
        let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if len < 1e-9 {
            return 0.0;
        }
        let dev = len - tgt;
        return w_bond * dev * dev;
    }
    if i < off.1 {
        let w_ang = 1.0 / (RELIEF_ANGLE_SD_DEG * RELIEF_ANGLE_SD_DEG);
        let (p, q, s_, tgt) = r.angle[i - off.0];
        let (pa, pb, pc) = (get(p), get(q), get(s_));
        let u = [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]];
        let v = [pc[0] - pb[0], pc[1] - pb[1], pc[2] - pb[2]];
        let (cu, cv) = (norm(u), norm(v));
        if cu < 1e-9 || cv < 1e-9 {
            return 0.0;
        }
        let cos = (dot(u, v) / (cu * cv)).clamp(-1.0, 1.0);
        let dev = cos.acos().to_degrees() - tgt;
        return w_ang * dev * dev;
    }
    if i < off.2 {
        let w_chi = 1.0 / (RELIEF_CHIRAL_SD_ANG3 * RELIEF_CHIRAL_SD_ANG3);
        let (ic, ia, ib, idd, tgt) = r.chiral[i - off.1];
        let (c, pa, pb, pd) = (get(ic), get(ia), get(ib), get(idd));
        let (u, v, w) = (sub(pa, c), sub(pb, c), sub(pd, c));
        let dev = dot(u, cross(v, w)) - tgt;
        return w_chi * dev * dev;
    }
    let w_rep = 1.0 / (RELIEF_REPULSE_SD_ANG * RELIEF_REPULSE_SD_ANG);
    let (p, q) = pairs[i - off.2];
    let (pa, pb) = (get(p), get(q));
    let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    if len >= RELIEF_TARGET_ANG || len < 1e-9 {
        return 0.0;
    }
    let over = RELIEF_TARGET_ANG - len;
    w_rep * over * over
}

/// [`energy`] evaluated across workers, bit-identical to it for any worker count.
///
/// Each worker owns a block of atoms (whose gradient slots it alone writes, walking
/// each atom's terms in the serial order) and a block of the per-term energy scratch.
/// The three energy groups are then folded from that scratch in term-index order, so
/// the sums are re-associated nowhere. `es` is caller-owned so the allocation is paid
/// once per round rather than once per evaluation.
fn energy_par(
    x: &[f64],
    g: &mut [f64],
    r: &Restraints,
    pairs: &[(usize, usize)],
    x0: &[f64],
    inc: &Incidence,
    es: &mut [f64],
) -> (f64, f64, f64) {
    let n_at = x.len() / 3;
    let nt = inc.workers;
    if nt <= 1 {
        // The serial objective is the reference this function reproduces; below the
        // worker floor it is also the faster of the two.
        return energy(x, g, r, pairs, x0);
    }
    let (per_at, per_es) = (n_at.div_ceil(nt), es.len().div_ceil(nt));
    let n_es = es.len();
    let mut grest: &mut [f64] = g;
    let mut erest: &mut [f64] = es;
    std::thread::scope(|s| {
        for b in 0..nt {
            let a0 = (b * per_at).min(n_at);
            let gn = 3 * (((b + 1) * per_at).min(n_at) - a0);
            let (gb, gt) = std::mem::take(&mut grest).split_at_mut(gn);
            grest = gt;
            let e0 = (b * per_es).min(n_es);
            let en = ((b + 1) * per_es).min(n_es) - e0;
            let (eb, et) = std::mem::take(&mut erest).split_at_mut(en);
            erest = et;
            s.spawn(move || {
                for (li, out) in gb.chunks_exact_mut(3).enumerate() {
                    out.copy_from_slice(&grad_atom(a0 + li, x, r, pairs, x0, inc));
                }
                for (li, out) in eb.iter_mut().enumerate() {
                    *out = term_energy(e0 + li, x, r, pairs, inc.off);
                }
            });
        }
    });
    let mut e_bonded = 0.0;
    for &v in &es[..inc.off.2] {
        e_bonded += v;
    }
    let mut e_rep = 0.0;
    for &v in &es[inc.off.2..] {
        e_rep += v;
    }
    let w_pos = 1.0 / (RELIEF_POS_SD_ANG * RELIEF_POS_SD_ANG);
    let mut e_pos = 0.0;
    for k in 0..x.len() {
        let d = x[k] - x0[k];
        e_pos += w_pos * d * d;
    }
    (e_bonded + e_pos + e_rep, e_rep, e_pos)
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

/// Worst restrained bond and bond-angle deviation on one coordinate vector.
fn worst_bonded(x: &[f64], r: &Restraints) -> (f64, f64, String, String) {
    let get = |k: usize| [x[3 * k], x[3 * k + 1], x[3 * k + 2]];
    let (mut wb, mut kb) = (0.0f64, 0usize);
    for (k, &(p, q, t)) in r.bond.iter().enumerate() {
        let (a, b) = (get(p), get(q));
        let d = (norm([b[0] - a[0], b[1] - a[1], b[2] - a[2]]) - t).abs();
        if d > wb {
            (wb, kb) = (d, k);
        }
    }
    let (mut wa, mut ka) = (0.0f64, 0usize);
    for (k, &(p, q, s, t)) in r.angle.iter().enumerate() {
        let d = (angle_deg(get(p), get(q), get(s)) - t).abs();
        if d > wa {
            (wa, ka) = (d, k);
        }
    }
    let name = |v: &[String], k: usize| v.get(k).cloned().unwrap_or_default();
    (wb, wa, name(&r.bond_at, kb), name(&r.angle_at, ka))
}

/// Sugar stereocentres whose signed volume disagrees in SIGN with the ideal
/// monomer's, on one coordinate vector: an inverted centre.
///
/// Measured against the ideal, not against the placed coordinates: a placed centre can
/// already be inverted (a rotation fit is free to produce one), and a before/after sign
/// change would then count correcting it as an inversion. Reported both before and
/// after so the pass is judged on what it left, not on what it moved.
fn inverted(r: &Restraints, x: &[f64]) -> usize {
    let get = |k: usize| [x[3 * k], x[3 * k + 1], x[3 * k + 2]];
    r.chiral
        .iter()
        .filter(|&&(ic, ia, ib, idd, t)| {
            signed_volume(get(ic), get(ia), get(ib), get(idd)) * t <= 0.0
        })
        .count()
}

/// Open every heavy-atom overlap the restraints allow, writing the result back into
/// `placed`.
///
/// `seq` supplies each nucleotide's base, so the ideal geometry is that base's monomer —
/// the same library the crossover closure's own targets are measured on.
///
/// The fold is held by the positional group: relief moves atoms, never bodies. A
/// non-zero `n_inverted` in the report means the objective was not sufficient and the
/// result must not be shipped.
#[must_use]
pub fn relieve(
    placed: &mut Placed,
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    strands: &Strands,
) -> ReliefReport {
    // `NoObserver` never stops, so the `None` arm is unreachable here.
    relieve_observed(placed, seq, lib, strands, &mut crate::progress::NoObserver)
        .unwrap_or_else(off)
}

/// [`relieve`] with a [`crate::progress::Observer`] watching its rounds.
///
/// `None` when the observer asked to stop: `placed` is then left exactly as it came in,
/// since the coordinates are only written back once every round has run.
///
/// Bit-identical to [`relieve`] for an observer that always continues — the observer
/// reads the iterate and never writes it, and `lbfgs::minimize` is itself
/// `minimize_observed` under a no-op observer.
#[must_use]
pub fn relieve_observed(
    placed: &mut Placed,
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    strands: &Strands,
    obs: &mut dyn crate::progress::Observer,
) -> Option<ReliefReport> {
    let t_start = std::time::Instant::now();
    let mut a = flatten(placed);
    let r = restraints(&a, seq, lib, strands);
    let exempt = excluded(&r.adj);
    let setup_ms = t_start.elapsed().as_secs_f64() * 1.0e3;
    let placed_x = a.x0.clone();
    let before = worst_bonded(&a.x, &r);
    let mut rounds = Vec::new();
    let opt = lbfgs::Options {
        gtol: RELIEF_GTOL,
        ftol: RELIEF_FTOL,
        maxcor: RELIEF_MAXCOR,
        maxiter: RELIEF_MAXITER,
        maxfun: 4 * RELIEF_MAXITER,
        ..lbfgs::Options::default()
    };
    for round in 0..RELIEF_ROUNDS {
        let t_pairs = std::time::Instant::now();
        let pairs = pair_list(&a, &exempt);
        // Both are shaped by this round's pair list, so they are built here and reused
        // by every evaluation in the round.
        let inc = Incidence::build(a.at.len(), &r, &pairs);
        let mut es = vec![0.0; inc.off.3];
        let pairs_ms = t_pairs.elapsed().as_secs_f64() * 1.0e3;
        let mut g = vec![0.0; a.x.len()];
        let (e0, rep0, _) = energy_par(&a.x, &mut g, &r, &pairs, &a.x0, &inc, &mut es);
        let in_energy = std::cell::Cell::new(0.0f64);
        let t_min = std::time::Instant::now();
        let mut watch = RoundWatch { obs, round, n_pairs: pairs.len() };
        let out = lbfgs::minimize_observed(
            |x: &[f64], gr: &mut [f64]| {
                let t = std::time::Instant::now();
                let e = energy_par(x, gr, &r, &pairs, &a.x0, &inc, &mut es).0;
                in_energy.set(in_energy.get() + t.elapsed().as_secs_f64() * 1.0e3);
                e
            },
            &a.x,
            &opt,
            &mut watch,
        );
        let minimize_ms = t_min.elapsed().as_secs_f64() * 1.0e3;
        let energy_ms = in_energy.get();
        // A stopped round has no result to keep: its iterate is not a minimum, and
        // `placed` has not been written to yet, so the caller still holds the placed
        // coordinates intact.
        let lbfgs::Outcome::Completed(out) = out else { return None };
        a.x.clone_from(&out.x);
        let (e1, rep1, pos1) = energy_par(&a.x, &mut g, &r, &pairs, &a.x0, &inc, &mut es);
        rounds.push(ReliefRound {
            n_pairs: pairs.len(),
            e_start: e0,
            e_end: e1,
            repulsion: (rep0, rep1),
            positional: pos1,
            n_iter: out.n_iter,
            n_fev: out.n_fev,
            exit: out.exit.message().to_string(),
            pairs_ms,
            energy_ms,
            minimize_ms,
        });
        let end = crate::progress::ReliefProgress {
            round,
            n_rounds: RELIEF_ROUNDS,
            n_pairs: pairs.len(),
            n_iter: out.n_iter,
            energy: e1,
            grad_inf: out.jac.iter().fold(0.0f64, |m, v| m.max(v.abs())),
            round_end: true,
        };
        if obs.on_relief(&end) == crate::progress::Control::Stop {
            return None;
        }
    }
    let after = worst_bonded(&a.x, &r);
    let inv = (inverted(&r, &placed_x), inverted(&r, &a.x));
    let (mut sq, mut worst) = (0.0f64, 0.0f64);
    for k in 0..a.at.len() {
        let d = [
            a.x[3 * k] - placed_x[3 * k],
            a.x[3 * k + 1] - placed_x[3 * k + 1],
            a.x[3 * k + 2] - placed_x[3 * k + 2],
        ];
        let m = norm(d);
        sq += m * m;
        worst = worst.max(m);
    }
    let n = a.at.len();
    // Written back only now, so a caller that inspects the report first still holds the
    // placed coordinates.
    for (k, &(i, slot)) in a.at.iter().enumerate() {
        if let Some(res) = placed.get_mut(&i) {
            res[slot].1 = [a.x[3 * k], a.x[3 * k + 1], a.x[3 * k + 2]];
        }
    }
    Some(ReliefReport {
        ran: true,
        n_atoms: n,
        n_bonds: r.bond.len(),
        n_angles: r.angle.len(),
        n_chiral: r.chiral.len(),
        n_excluded: exempt.len(),
        rounds,
        rmsd_ang: if n == 0 { 0.0 } else { (sq / n as f64).sqrt() },
        max_move_ang: worst,
        bond_worst: (before.0, after.0),
        angle_worst: (before.1, after.1),
        worst_at: (before.2, before.3, after.2, after.3),
        inverted: inv,
        setup_ms,
        total_ms: t_start.elapsed().as_secs_f64() * 1.0e3,
    })
}

/// Turns the minimiser's per-iterate callback into a relief progress report.
///
/// Reports every [`crate::progress::RELIEF_REPORT_EVERY`] iterations rather than every
/// one: a round runs thousands, and the channel behind the observer costs more than the
/// iterate does.
struct RoundWatch<'a> {
    obs: &'a mut dyn crate::progress::Observer,
    round: usize,
    n_pairs: usize,
}

impl lbfgs::Observer for RoundWatch<'_> {
    fn on_iterate(&mut self, p: &lbfgs::Progress<'_>) -> lbfgs::Control {
        if !p.n_iter.is_multiple_of(crate::progress::RELIEF_REPORT_EVERY) {
            return lbfgs::Control::Continue;
        }
        self.obs.on_relief(&crate::progress::ReliefProgress {
            round: self.round,
            n_rounds: RELIEF_ROUNDS,
            n_pairs: self.n_pairs,
            n_iter: p.n_iter,
            energy: p.energy,
            grad_inf: p.grad_inf,
            round_end: false,
        })
    }
}

/// A report for the pass not having run.
#[must_use]
pub fn off() -> ReliefReport {
    ReliefReport {
        ran: false,
        n_atoms: 0,
        n_bonds: 0,
        n_angles: 0,
        n_chiral: 0,
        n_excluded: 0,
        rounds: Vec::new(),
        rmsd_ang: 0.0,
        max_move_ang: 0.0,
        bond_worst: (0.0, 0.0),
        angle_worst: (0.0, 0.0),
        worst_at: (String::new(), String::new(), String::new(), String::new()),
        inverted: (0, 0),
        setup_ms: 0.0,
        total_ms: 0.0,
    }
}

#[cfg(test)]
#[path = "tests/relief.rs"]
mod tests;
