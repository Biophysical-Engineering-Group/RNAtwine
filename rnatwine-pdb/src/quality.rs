//! Atomistic quality of an RNA structure, as `rnatwine import` reports it for the input and
//! its rebuild: backbone links, sugar pucker, heavy-atom clashes, and the geometry of the
//! design's base pairs.
//!
//! - **Links.** O3'(i)-P(i+1) within a strand. Over [`LINK_BREAK_ANG`] is a break; the rest
//!   are off when more than [`LINK_OFF_ANG`] from [`crate::place::O3P_IDEAL_ANG`].
//! - **Pucker.** The pseudorotation phase from the five ring torsions (Altona and Sundaralingam);
//!   north (C3'-endo family) is a phase from [`NORTH_FROM_DEG`] round to [`NORTH_TO_DEG`].
//! - **Clashes.** Heavy atoms of different residues closer than [`CLASH_ANG`], [`SEVERE_ANG`]
//!   for severe, not counting the atoms either side of a phosphodiester link.
//! - **Pairs.** C1'-C1' and, for a purine-pyrimidine pair, N1-N3.
//!
//! The thresholds are the ones the import validation used, so the numbers compare with it.
//!
//! Long-form notes: docs/pdb_import.md

use std::collections::HashMap;

use rnatwine_core::geom::Vec3;

use crate::place::O3P_IDEAL_ANG;
use crate::residues::Residue;

/// A link longer than this is a break, A.
pub const LINK_BREAK_ANG: f64 = 2.5;
/// A link more than this from ideal is off, A.
pub const LINK_OFF_ANG: f64 = 0.1;
/// A heavy-atom pair closer than this is a clash, A.
pub const CLASH_ANG: f64 = 2.5;
/// A clash closer than this is severe, A.
pub const SEVERE_ANG: f64 = 2.0;
/// North puckers run from this phase, degrees (C2'-exo)...
pub const NORTH_FROM_DEG: f64 = 342.0;
/// ...through C3'-endo (18) to this one.
pub const NORTH_TO_DEG: f64 = 36.0;

/// What [`measure`] found.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Quality {
    pub n_residues: usize,
    pub n_atoms: usize,
    pub n_links: usize,
    pub link_median_ang: f64,
    /// Percent of the links under [`LINK_BREAK_ANG`] that are off.
    pub link_off_pct: f64,
    pub n_breaks: usize,
    pub c3endo_pct: f64,
    pub clashes_per_1000: f64,
    pub n_severe: usize,
    pub c1c1_median_ang: f64,
    pub n1n3_median_ang: f64,
    pub n_pairs_measured: usize,
}

fn d(a: Vec3, b: Vec3) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    let m = v.len() / 2;
    if v.len().is_multiple_of(2) {
        0.5 * (v[m - 1] + v[m])
    } else {
        v[m]
    }
}

fn atom(r: &Residue, name: &str) -> Option<Vec3> {
    r.iter().find(|(n, _)| n == name).map(|(_, x)| *x)
}

fn dihedral(p: [Vec3; 4]) -> f64 {
    let sub = |a: Vec3, b: Vec3| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross = |a: Vec3, b: Vec3| {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    };
    let dot = |a: Vec3, b: Vec3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (b0, b1, b2) = (sub(p[0], p[1]), sub(p[2], p[1]), sub(p[3], p[2]));
    let n = dot(b1, b1).sqrt();
    let b1u = [b1[0] / n, b1[1] / n, b1[2] / n];
    let v = sub(b0, [b1u[0] * dot(b0, b1u), b1u[1] * dot(b0, b1u), b1u[2] * dot(b0, b1u)]);
    let w = sub(b2, [b1u[0] * dot(b2, b1u), b1u[1] * dot(b2, b1u), b1u[2] * dot(b2, b1u)]);
    dot(cross(b1u, v), w).atan2(dot(v, w))
}

/// The sugar's pseudorotation phase, degrees in 0..360; `None` with a ring atom missing.
#[must_use]
pub fn pucker_phase_deg(r: &Residue) -> Option<f64> {
    let names = ["C4'", "O4'", "C1'", "C2'", "C3'"];
    let ring: Vec<Vec3> = names.iter().map(|n| atom(r, n)).collect::<Option<_>>()?;
    let tor =
        |a: usize, b: usize, c: usize, e: usize| dihedral([ring[a], ring[b], ring[c], ring[e]]);
    // nu0 = C4'-O4'-C1'-C2', nu1 = O4'-C1'-C2'-C3', nu2 = C1'-C2'-C3'-C4', nu3 = C2'-C3'-C4'-O4',
    // nu4 = C3'-C4'-O4'-C1'.
    let (v0, v1, v2, v3, v4) =
        (tor(0, 1, 2, 3), tor(1, 2, 3, 4), tor(2, 3, 4, 0), tor(3, 4, 0, 1), tor(4, 0, 1, 2));
    let s = 36f64.to_radians().sin() + 72f64.to_radians().sin();
    Some(((v4 + v1) - (v3 + v0)).atan2(2.0 * v2 * s).to_degrees().rem_euclid(360.0))
}

/// Measure `residues` (file order, bases `seq`), with `chain_breaks` the indices that start a
/// new strand (no link into them) and `pairs` the design's base pairs as index pairs.
#[must_use]
pub fn measure(
    residues: &[Residue],
    seq: &[char],
    chain_breaks: &[usize],
    pairs: &[(usize, usize)],
) -> Quality {
    let n = residues.len();
    let mut q = Quality { n_residues: n, ..Quality::default() };
    // Links.
    let mut links = Vec::new();
    for i in 0..n.saturating_sub(1) {
        if chain_breaks.contains(&(i + 1)) {
            continue;
        }
        if let (Some(o3), Some(p)) = (atom(&residues[i], "O3'"), atom(&residues[i + 1], "P")) {
            let l = d(o3, p);
            if l > LINK_BREAK_ANG {
                q.n_breaks += 1;
            } else {
                links.push(l);
            }
        }
    }
    q.n_links = links.len();
    if !links.is_empty() {
        q.link_off_pct = 100.0
            * links.iter().filter(|&&l| (l - O3P_IDEAL_ANG).abs() > LINK_OFF_ANG).count() as f64
            / links.len() as f64;
    }
    q.link_median_ang = median(&mut links);
    // Pucker.
    let ph: Vec<f64> = residues.iter().filter_map(pucker_phase_deg).collect();
    if !ph.is_empty() {
        let c3 = ph.iter().filter(|&&p| p >= NORTH_FROM_DEG || p <= NORTH_TO_DEG).count();
        q.c3endo_pct = 100.0 * c3 as f64 / ph.len() as f64;
    }
    // Clashes, on a cell grid.
    let atoms: Vec<(usize, &str, Vec3)> = residues
        .iter()
        .enumerate()
        .flat_map(|(i, r)| r.iter().map(move |(nm, x)| (i, nm.as_str(), *x)))
        .collect();
    q.n_atoms = atoms.len();
    let cell = |x: Vec3| {
        [
            (x[0] / CLASH_ANG).floor() as i64,
            (x[1] / CLASH_ANG).floor() as i64,
            (x[2] / CLASH_ANG).floor() as i64,
        ]
    };
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (k, a) in atoms.iter().enumerate() {
        grid.entry(cell(a.2)).or_default().push(k);
    }
    let up = |nm: &str| matches!(nm, "O3'" | "C3'");
    let down = |nm: &str| matches!(nm, "P" | "OP1" | "OP2" | "O5'");
    let linked = |i: usize, j: usize| j == i + 1 && !chain_breaks.contains(&j);
    let (mut n_clash, mut n_severe) = (0usize, 0usize);
    for (k, a) in atoms.iter().enumerate() {
        let c = cell(a.2);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(v) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else { continue };
                    for &m in v {
                        if m <= k {
                            continue;
                        }
                        let b = &atoms[m];
                        if a.0 == b.0 {
                            continue;
                        }
                        let (lo, hi) = if a.0 < b.0 { (a, b) } else { (b, a) };
                        if linked(lo.0, hi.0) && up(lo.1) && down(hi.1) {
                            continue;
                        }
                        let dd = d(a.2, b.2);
                        if dd < CLASH_ANG {
                            n_clash += 1;
                            if dd < SEVERE_ANG {
                                n_severe += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    if q.n_atoms > 0 {
        q.clashes_per_1000 = 1000.0 * n_clash as f64 / q.n_atoms as f64;
    }
    q.n_severe = n_severe;
    // Pairs.
    let (mut cc, mut hb) = (Vec::new(), Vec::new());
    for &(i, j) in pairs {
        if i >= n || j >= n {
            continue;
        }
        if let (Some(a), Some(b)) = (atom(&residues[i], "C1'"), atom(&residues[j], "C1'")) {
            cc.push(d(a, b));
        }
        let pur = |c: char| matches!(c, 'A' | 'G');
        let (p, y) = if pur(seq.get(i).copied().unwrap_or('N')) { (i, j) } else { (j, i) };
        if pur(seq.get(p).copied().unwrap_or('N'))
            && matches!(seq.get(y).copied().unwrap_or('N'), 'C' | 'U')
        {
            if let (Some(a), Some(b)) = (atom(&residues[p], "N1"), atom(&residues[y], "N3")) {
                hb.push(d(a, b));
            }
        }
    }
    q.n_pairs_measured = cc.len();
    q.c1c1_median_ang = median(&mut cc);
    q.n1n3_median_ang = median(&mut hb);
    q
}

/// C1' rms between two structures of the same residues after superposition, A; `None` when
/// fewer than three residues have a C1' in both.
#[must_use]
pub fn c1_rms(a: &[Residue], b: &[Residue]) -> Option<f64> {
    let (p, q): (Vec<Vec3>, Vec<Vec3>) =
        a.iter().zip(b).filter_map(|(x, y)| Some((atom(x, "C1'")?, atom(y, "C1'")?))).unzip();
    if p.len() < 3 {
        return None;
    }
    let (r, c) = rnatwine_core::solve::klregister::kabsch(&p, &q);
    let s: f64 = p
        .iter()
        .zip(&q)
        .map(|(x, y)| {
            let z: Vec3 =
                std::array::from_fn(|k| r[k][0] * x[0] + r[k][1] * x[1] + r[k][2] * x[2] + c[k]);
            d(z, *y).powi(2)
        })
        .sum();
    Some((s / p.len() as f64).sqrt())
}

impl Quality {
    /// One table row: links off, breaks, C3'-endo, clashes, severe, C1'-C1', N1-N3.
    #[must_use]
    pub fn row(&self, label: &str) -> String {
        format!(
            "{label:<22} {:>6.1}% {:>6} {:>7.1}% {:>9.1} {:>7} {:>8.2} {:>7.2}",
            self.link_off_pct,
            self.n_breaks,
            self.c3endo_pct,
            self.clashes_per_1000,
            self.n_severe,
            self.c1c1_median_ang,
            self.n1n3_median_ang
        )
    }

    /// The header [`Self::row`] lines up under.
    #[must_use]
    pub fn header() -> String {
        format!(
            "{:<22} {:>7} {:>6} {:>8} {:>9} {:>7} {:>8} {:>7}",
            "", "links off", "breaks", "C3'-endo", "clash/1k", "severe", "C1'-C1'", "N1-N3"
        )
    }
}

#[cfg(test)]
#[path = "tests/quality.rs"]
mod tests;
