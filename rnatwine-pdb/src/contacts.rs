//! Non-covalent contacts between the nucleotides of an atomistic structure: N/O hydrogen
//! bonds, classed by the groups they join (base, 2'-OH, O4', phosphate), and base stacks.
//!
//! Heavy atoms only, A, with deposited atom names (`O2'`, `OP1`). Every residue pair is
//! reported, neighbours included; callers decide which contacts count.
//!
//! Long-form notes: docs/pdb_import.md

use std::collections::HashMap;

use crate::residues::Residue;
use rnatwine_core::geom::Vec3;

/// Donor-acceptor heavy-atom distance at most this, A.
pub const HBOND_MAX_A: f64 = 3.5;
/// Both antecedent angles (antecedent-donor-acceptor, antecedent-acceptor-donor) at least
/// this, degrees. An atom whose antecedents are missing is not tested.
pub const HBOND_MIN_ANTE_DEG: f64 = 90.0;
/// A base atom's donor-acceptor direction within this of its base plane, degrees: rejects the
/// face-to-face ring N/O of stacked bases, 3.3-3.5 A apart (133-215 per deposit measured).
pub const HBOND_MAX_ELEV_DEG: f64 = 45.0;
/// Ring centroids of a stack at most this far apart, A.
pub const STACK_MAX_A: f64 = 5.0;
/// Base normals of a stack within this, degrees.
pub const STACK_MAX_ANGLE_DEG: f64 = 30.0;
/// Lateral offset of a stack's centroids in the mean base plane at most this, A. The 2.0 A
/// of the literature passes 26-32% of A-form strand steps, at 2.5 A resolution as at 4-6.
pub const STACK_MAX_OFFSET_A: f64 = 3.0;

/// The chemical group an H-bonding atom belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Group {
    Base,
    /// The 2'-OH.
    O2p,
    /// The ring oxygen O4'.
    O4p,
    /// Phosphate oxygens and the O3'/O5' esters.
    Phosphate,
}

/// What joins two nucleotides.
#[derive(Debug, Clone, PartialEq)]
pub enum ContactKind {
    /// Donor atom of `i`, acceptor atom of `j`, and their groups.
    HBond { donor: String, acceptor: String, donor_group: Group, acceptor_group: Group },
    /// Base stack: lateral offset, A, and angle between the base normals, degrees.
    Stack { offset_a: f64, angle_deg: f64 },
}

/// One contact. For an H-bond `i` is the donor's nucleotide; for a stack `i < j`.
#[derive(Debug, Clone, PartialEq)]
pub struct Contact {
    pub i: usize,
    pub j: usize,
    /// Donor-acceptor or centroid distance, A.
    pub dist_a: f64,
    pub kind: ContactKind,
}

impl Contact {
    /// The H-bond's class (`base-base`, `base-2'OH`, ...), or `stack`.
    #[must_use]
    pub fn class(&self) -> &'static str {
        match &self.kind {
            ContactKind::Stack { .. } => "stack",
            ContactKind::HBond { donor_group: d, acceptor_group: a, .. } => {
                let (x, y) = if d <= a { (*d, *a) } else { (*a, *d) };
                match (x, y) {
                    (Group::Base, Group::Base) => "base-base",
                    (Group::Base, Group::O2p) => "base-2'OH",
                    (Group::Base, Group::O4p) => "base-O4'",
                    (Group::Base, Group::Phosphate) => "base-phosphate",
                    (Group::O2p, Group::O2p) => "2'OH-2'OH",
                    (Group::O2p, Group::O4p) => "2'OH-O4'",
                    (Group::O2p, Group::Phosphate) => "2'OH-phosphate",
                    _ => "other",
                }
            }
        }
    }

    /// Whether the contact involves a phosphate or ester oxygen, whose position 4-6 A density
    /// does not set: far 2'OH H-bonds read 6-9 per 100 nt in the cryo-EM deposits against 34 at
    /// 2.5 A, base-phosphate 0-1 against 7.
    #[must_use]
    pub fn touches_phosphate(&self) -> bool {
        matches!(
            self.kind,
            ContactKind::HBond { donor_group: Group::Phosphate, .. }
                | ContactKind::HBond { acceptor_group: Group::Phosphate, .. }
        )
    }
}

const PURINE_RING: [&str; 9] = ["N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9"];
const SIX_RING: [&str; 6] = ["N1", "C2", "N3", "C4", "C5", "C6"];

/// Base donors and their antecedents.
fn base_donors(base: char) -> &'static [(&'static str, &'static [&'static str])] {
    match base {
        'A' => &[("N6", &["C6"])],
        'G' => &[("N1", &["C2", "C6"]), ("N2", &["C2"])],
        'C' => &[("N4", &["C4"])],
        'U' => &[("N3", &["C2", "C4"])],
        _ => &[],
    }
}

/// Base acceptors and their antecedents.
fn base_acceptors(base: char) -> &'static [(&'static str, &'static [&'static str])] {
    match base {
        'A' => &[("N1", &["C2", "C6"]), ("N3", &["C2", "C4"]), ("N7", &["C5", "C8"])],
        'G' => &[("O6", &["C6"]), ("N3", &["C2", "C4"]), ("N7", &["C5", "C8"])],
        'C' => &[("O2", &["C2"]), ("N3", &["C2", "C4"])],
        'U' => &[("O2", &["C2"]), ("O4", &["C4"])],
        _ => &[],
    }
}

/// Backbone acceptors, their antecedents and groups; O2' also donates. The phosphate
/// oxygens and esters only accept, so two backbone atoms bond only through an O2'.
const BACKBONE: [(&str, &[&str], Group); 7] = [
    ("O2'", &["C2'"], Group::O2p),
    ("O4'", &["C1'", "C4'"], Group::O4p),
    ("O3'", &["C3'"], Group::Phosphate),
    ("O5'", &["C5'"], Group::Phosphate),
    ("OP1", &["P"], Group::Phosphate),
    ("OP2", &["P"], Group::Phosphate),
    ("OP3", &["P"], Group::Phosphate),
];

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: Vec3) -> Vec3 {
    let n = norm(a);
    if n > 0.0 {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        a
    }
}

fn atom(r: &Residue, name: &str) -> Option<Vec3> {
    r.iter().find(|(n, _)| n == name).map(|(_, x)| *x)
}

/// Angle at `b`, degrees.
fn angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let (u, v) = (sub(a, b), sub(c, b));
    (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos().to_degrees()
}

/// A base's ring centroid and unit normal (Newell's method over the six-ring in ring order);
/// `None` with fewer than three ring atoms.
#[must_use]
pub fn base_plane(r: &Residue, base: char) -> Option<(Vec3, Vec3)> {
    let ring: &[&str] = if matches!(base, 'A' | 'G') { &PURINE_RING } else { &SIX_RING };
    let pts: Vec<Vec3> = ring.iter().filter_map(|n| atom(r, n)).collect();
    let six: Vec<Vec3> = SIX_RING.iter().filter_map(|n| atom(r, n)).collect();
    if pts.len() < 3 || six.len() < 3 {
        return None;
    }
    let k = pts.len() as f64;
    let c = pts.iter().fold([0.0; 3], |s, p| [s[0] + p[0] / k, s[1] + p[1] / k, s[2] + p[2] / k]);
    // Newell's normal: the summed cross products around the ring, robust to a ring atom
    // slightly out of plane where a three-atom normal would tilt with it.
    let mut nrm = [0.0; 3];
    for (m, p) in six.iter().enumerate() {
        let q = six[(m + 1) % six.len()];
        let x = cross(sub(*p, c), sub(q, c));
        nrm = [nrm[0] + x[0], nrm[1] + x[1], nrm[2] + x[2]];
    }
    (norm(nrm) > 0.0).then(|| (c, unit(nrm)))
}

/// A polar atom: nucleotide, name, position, donor/acceptor roles, antecedent point, group.
struct Polar {
    res: usize,
    name: String,
    x: Vec3,
    donor: bool,
    acceptor: bool,
    ante: Option<Vec3>,
    group: Group,
}

/// The mean of the named atoms, `None` unless all are present: a partial antecedent would
/// bias the angle test toward whichever atom remains.
fn mean_of(r: &Residue, names: &[&str]) -> Option<Vec3> {
    let pts: Vec<Vec3> = names.iter().filter_map(|n| atom(r, n)).collect();
    if pts.len() != names.len() || pts.is_empty() {
        return None;
    }
    let k = pts.len() as f64;
    Some(pts.iter().fold([0.0; 3], |s, p| [s[0] + p[0] / k, s[1] + p[1] / k, s[2] + p[2] / k]))
}

fn cell(x: Vec3, h: f64) -> [i64; 3] {
    std::array::from_fn(|k| (x[k] / h).floor() as i64)
}

/// Pairs of items closer than `h`, by a grid of cell `h`; `(a, b)` with `a < b`.
fn near_pairs(pts: &[Vec3], h: f64) -> Vec<(usize, usize)> {
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (k, p) in pts.iter().enumerate() {
        grid.entry(cell(*p, h)).or_default().push(k);
    }
    let mut out = Vec::new();
    for (k, p) in pts.iter().enumerate() {
        let c = cell(*p, h);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(list) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &m in list {
                        if m > k && norm(sub(pts[m], *p)) <= h {
                            out.push((k, m));
                        }
                    }
                }
            }
        }
    }
    out.sort_unstable();
    out
}

/// Every H-bond and stack between distinct nucleotides of `atoms` (heavy atoms per
/// nucleotide), `bases` giving each one's parent base. Sorted by `(i, j)` then class.
#[must_use]
pub fn contacts(atoms: &[Residue], bases: &[char]) -> Vec<Contact> {
    let planes: Vec<Option<(Vec3, Vec3)>> =
        atoms.iter().zip(bases).map(|(r, &b)| base_plane(r, b)).collect();
    let mut polar: Vec<Polar> = Vec::new();
    for (i, (r, &b)) in atoms.iter().zip(bases).enumerate() {
        let (don, acc) = (base_donors(b), base_acceptors(b));
        let mut names: Vec<&str> = don.iter().chain(acc).map(|(n, _)| *n).collect();
        names.sort_unstable();
        names.dedup();
        for n in names {
            let Some(x) = atom(r, n) else { continue };
            let ante_names =
                don.iter().chain(acc).find(|(m, _)| *m == n).map_or(&[][..], |(_, a)| *a);
            polar.push(Polar {
                res: i,
                name: n.to_string(),
                x,
                donor: don.iter().any(|(m, _)| *m == n),
                acceptor: acc.iter().any(|(m, _)| *m == n),
                ante: mean_of(r, ante_names),
                group: Group::Base,
            });
        }
        for (n, ante, g) in BACKBONE {
            let Some(x) = atom(r, n) else { continue };
            polar.push(Polar {
                res: i,
                name: n.to_string(),
                x,
                donor: n == "O2'",
                acceptor: true,
                ante: mean_of(r, ante),
                group: g,
            });
        }
    }
    let mut out = Vec::new();
    // Each close pair of polar atoms is tried in both directions (an O2' or a base N-H can
    // donate either way); the direction with the straighter antecedent angles is kept, so a
    // pair of atoms yields at most one H-bond.
    let xs: Vec<Vec3> = polar.iter().map(|p| p.x).collect();
    for (a, b) in near_pairs(&xs, HBOND_MAX_A) {
        let (pa, pb) = (&polar[a], &polar[b]);
        if pa.res == pb.res {
            continue;
        }
        let mut best: Option<(f64, &Polar, &Polar)> = None;
        for (d, ac) in [(pa, pb), (pb, pa)] {
            if !(d.donor && ac.acceptor) {
                continue;
            }
            let ang_d = d.ante.map(|t| angle(t, d.x, ac.x));
            let ang_a = ac.ante.map(|t| angle(t, ac.x, d.x));
            if ang_d.is_some_and(|v| v < HBOND_MIN_ANTE_DEG)
                || ang_a.is_some_and(|v| v < HBOND_MIN_ANTE_DEG)
            {
                continue;
            }
            // The plane test applies to base atoms only; a base with no fitted plane passes.
            let in_plane = [(d, ac), (ac, d)].iter().all(|(s, o)| {
                if s.group != Group::Base {
                    return true;
                }
                let Some((_, nrm)) = planes[s.res] else { return true };
                let v = unit(sub(o.x, s.x));
                dot(v, nrm).abs().min(1.0).asin().to_degrees() <= HBOND_MAX_ELEV_DEG
            });
            if !in_plane {
                continue;
            }
            let score = ang_d.unwrap_or(180.0) + ang_a.unwrap_or(180.0);
            if best.is_none_or(|(s, _, _)| score > s) {
                best = Some((score, d, ac));
            }
        }
        if let Some((_, d, ac)) = best {
            out.push(Contact {
                i: d.res,
                j: ac.res,
                dist_a: norm(sub(d.x, ac.x)),
                kind: ContactKind::HBond {
                    donor: d.name.clone(),
                    acceptor: ac.name.clone(),
                    donor_group: d.group,
                    acceptor_group: ac.group,
                },
            });
        }
    }
    // Stacks: the offset is measured in the mean plane of the two bases, the second normal
    // flipped to the first's side, so a stack reads the same from either base.
    let with_plane: Vec<usize> = (0..atoms.len()).filter(|&i| planes[i].is_some()).collect();
    let cens: Vec<Vec3> = with_plane.iter().map(|&i| planes[i].map_or([0.0; 3], |p| p.0)).collect();
    for (a, b) in near_pairs(&cens, STACK_MAX_A) {
        let (i, j) = (with_plane[a].min(with_plane[b]), with_plane[a].max(with_plane[b]));
        let (Some((ci, ni)), Some((cj, nj))) = (planes[i], planes[j]) else { continue };
        let dn = dot(ni, nj);
        let ang = dn.abs().min(1.0).acos().to_degrees();
        if ang > STACK_MAX_ANGLE_DEG {
            continue;
        }
        let nm = unit(if dn >= 0.0 {
            [ni[0] + nj[0], ni[1] + nj[1], ni[2] + nj[2]]
        } else {
            [ni[0] - nj[0], ni[1] - nj[1], ni[2] - nj[2]]
        });
        let d = sub(cj, ci);
        let along = dot(d, nm);
        let off = norm([d[0] - along * nm[0], d[1] - along * nm[1], d[2] - along * nm[2]]);
        if off <= STACK_MAX_OFFSET_A {
            out.push(Contact {
                i,
                j,
                dist_a: norm(d),
                kind: ContactKind::Stack { offset_a: off, angle_deg: ang },
            });
        }
    }
    // Pair order, then class: the order rigidity and the manifest read them in.
    out.sort_by(|x, y| {
        (x.i.min(x.j), x.i.max(x.j), x.class()).cmp(&(y.i.min(y.j), y.i.max(y.j), y.class()))
    });
    out
}

#[cfg(test)]
#[path = "tests/contacts.rs"]
mod tests;
