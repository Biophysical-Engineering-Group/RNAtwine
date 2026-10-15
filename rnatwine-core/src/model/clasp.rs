//! Clasps: the kissing loops that close a structure, the stems they pull on, and their isomers.
//!
//! A clasp is a loop the relax has to pull shut (drawn open beyond [`KL_WAS_CLOSED_MAX_NM`]) or,
//! under `clasp_joins` (off by default), one joined to another copy; a loop left open by its role
//! is neither. The caller passes the joined keys only under that flag. The junction restraints
//! on its stems are scaled by `clasp_scale`, so its hinge is weak. A clasp closes in one of two
//! isomers, and `clasp_isomer_other` selects the second ([`other_isomer_start`], [`half_turn`]).
//! Only loop geometry, roles and joins are read, never where the strand starts.
//!
//! Long-form notes: docs/physics.md

use std::collections::HashSet;

use crate::analysis::report::KL_WAS_CLOSED_MAX_NM;
use crate::geom::Positions;
use crate::io::pyfurnace_pk::KissingLoop;

/// How far outside each loop half a clasp's stem is looked for, in nucleotides: the stack
/// holding the first paired nucleotide within this many steps on either side.
pub const CLASP_STEM_REACH: usize = 3;

/// A loop's worst drawn rung: the longest distance between the two nucleotides of any of its
/// pairs at `pos`, nm. Negative infinity for a loop with no pairs.
#[must_use]
pub fn worst_rung_nm(k: &KissingLoop, pos: &Positions) -> f64 {
    k.pairs.iter().map(|&(i, j)| pos.dist(i, j)).fold(f64::NEG_INFINITY, f64::max)
}

/// The clasps among `loops`, as drawn at `pos`, none left open on purpose (`left_open`): a loop
/// joined to another copy (`joined` holds their keys) when `clasp_joins` is set, and never
/// otherwise however it is drawn; any other loop when it is drawn open.
#[must_use]
pub fn clasps<'a>(
    loops: &'a [KissingLoop],
    pos: &Positions,
    joined: &HashSet<&str>,
    clasp_joins: bool,
    left_open: impl Fn(&str) -> bool,
) -> Vec<&'a KissingLoop> {
    loops
        .iter()
        .filter(|k| !left_open(&k.key))
        .filter(|k| {
            if joined.contains(k.key.as_str()) {
                clasp_joins
            } else {
                worst_rung_nm(k, pos) > KL_WAS_CLOSED_MAX_NM
            }
        })
        .collect()
}

/// Per stack of `segments`, whether it is a stem of one of `clasps`: it holds the first paired
/// nucleotide within [`CLASP_STEM_REACH`] steps outside a loop half, on either side.
#[must_use]
pub fn stems(n_nt: usize, segments: &[Vec<(usize, usize)>], clasps: &[&KissingLoop]) -> Vec<bool> {
    let mut seg_of = vec![usize::MAX; n_nt];
    for (k, sg) in segments.iter().enumerate() {
        for &(i, j) in sg {
            if i < n_nt {
                seg_of[i] = k;
            }
            if j < n_nt {
                seg_of[j] = k;
            }
        }
    }
    let mut hit = vec![false; segments.len()];
    for k in clasps {
        for (lo, hi) in [k.fwd_range, k.rev_range] {
            for d in 1..=CLASP_STEM_REACH {
                for x in [lo.checked_sub(d), hi.checked_add(d)].into_iter().flatten() {
                    if let Some(&s) = seg_of.get(x) {
                        if s != usize::MAX {
                            hit[s] = true;
                        }
                    }
                }
            }
        }
    }
    hit
}

/// Per-record stiffness factors for records joining the stacks `bodies`: `scale` for a record
/// with either stack a clasp stem, 1 otherwise. Empty when no record is at a stem or `scale`
/// is 1, so the term keeps its unweighted arithmetic bit for bit.
#[must_use]
pub fn weights(bodies: &[Option<(usize, usize)>], stems: &[bool], scale: f64) -> Vec<f64> {
    if scale == 1.0 || !stems.iter().any(|&s| s) {
        return Vec::new();
    }
    let at = |b: usize| stems.get(b).copied().unwrap_or(false);
    let w: Vec<f64> = bodies
        .iter()
        .map(|b| match b {
            Some((x, y)) if at(*x) || at(*y) => scale,
            _ => 1.0,
        })
        .collect();
    if w.iter().all(|&x| x == 1.0) {
        Vec::new()
    } else {
        w
    }
}

/// Per seam, whether it sits at a clasp stem's crossover: one of its four nucleotides is on a
/// stem stack, or is covalently `bonded` to a stem nucleotide (`bonded` holds `(lo, hi)`
/// backbone and crossover steps). The seam's stacking struts and bend triples there take
/// `clasp_scale`, as the crossover, propeller and curl records at that crossover do.
#[must_use]
pub fn seams_at_stems(
    seams: &[(usize, usize, usize, usize)],
    segments: &[Vec<(usize, usize)>],
    stems: &[bool],
    bonded: &HashSet<(usize, usize)>,
    n_nt: usize,
) -> Vec<bool> {
    let mut on_stem = vec![false; n_nt];
    for (k, sg) in segments.iter().enumerate() {
        if stems.get(k).copied().unwrap_or(false) {
            for &(i, j) in sg {
                for x in [i, j] {
                    if x < n_nt {
                        on_stem[x] = true;
                    }
                }
            }
        }
    }
    let near = |x: usize| {
        on_stem.get(x).copied().unwrap_or(false)
            || (x > 0 && on_stem[x - 1] && bonded.contains(&(x - 1, x)))
            || (x + 1 < n_nt && on_stem[x + 1] && bonded.contains(&(x, x + 1)))
    };
    seams.iter().map(|&(a, b, c, d)| [a, b, c, d].iter().any(|&x| near(x))).collect()
}

/// The loop keys named in a `clasp_isomer_other` list: comma-separated, trimmed, blanks dropped.
#[must_use]
pub fn isomer_keys(list: &str) -> Vec<&str> {
    list.split(',').map(str::trim).filter(|k| !k.is_empty()).collect()
}

/// `list` (a `clasp_isomer_other` value) with `key` named (`other`) or not: order kept, every
/// key once, joined with ", ". The loop table's isomer toggle edits the flag through this.
#[must_use]
pub fn with_isomer(list: &str, key: &str, other: bool) -> String {
    let mut keys: Vec<&str> = Vec::new();
    for k in isomer_keys(list) {
        if k != key && !keys.contains(&k) {
            keys.push(k);
        }
    }
    if other {
        keys.push(key);
    }
    keys.join(", ")
}

/// One clasp hairpin turned for the other isomer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HairpinTurn {
    /// The loop whose half the hairpin carries.
    pub key: String,
    /// The hairpin's stack, an index into the case's segments.
    pub stack: usize,
    /// First and last nucleotide turned: the stack's outermost pair and everything between.
    pub first: usize,
    pub last: usize,
}

/// `pos` with the hairpin carrying each half of each of `loops` turned `deg` about its own stem
/// axis, through the stem's center: the start of a clasp's other isomer. The hairpin is the
/// stack holding the first paired nucleotide within [`CLASP_STEM_REACH`] steps outside the half
/// that also encloses it, with every nucleotide between its outermost pair; its axis runs from
/// its first pair's midpoint to its last's. A hairpin shared by two halves turns once.
#[must_use]
pub fn other_isomer_start(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    loops: &[&KissingLoop],
    deg: f64,
) -> (Positions, Vec<HairpinTurn>) {
    let n = pos.len();
    let mut seg_of = vec![usize::MAX; n];
    for (k, sg) in segments.iter().enumerate() {
        for &(i, j) in sg {
            if i < n {
                seg_of[i] = k;
            }
            if j < n {
                seg_of[j] = k;
            }
        }
    }
    let mut rows: Vec<[f64; 3]> = pos.rows().collect();
    let mut turns: Vec<HairpinTurn> = Vec::new();
    let (sn, cs) = deg.to_radians().sin_cos();
    for kl in loops {
        for (lo, hi) in [kl.fwd_range, kl.rev_range] {
            let found = (1..=CLASP_STEM_REACH)
                .flat_map(|d| [lo.checked_sub(d), hi.checked_add(d)])
                .flatten()
                .filter_map(|x| seg_of.get(x).copied())
                .find(|&k| {
                    k != usize::MAX
                        && segments[k].iter().any(|&(i, j)| i.min(j) < lo && i.max(j) > hi)
                });
            let Some(k) = found else { continue };
            if turns.iter().any(|t| t.stack == k) {
                continue;
            }
            let sg = &segments[k];
            let a = sg.iter().map(|&(i, j)| i.min(j)).min().unwrap_or(0);
            let b = sg.iter().map(|&(i, j)| i.max(j)).max().unwrap_or(0);
            let mids: Vec<[f64; 3]> = sg
                .iter()
                .map(|&(i, j)| {
                    let (p, q) = (pos.row(i), pos.row(j));
                    [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, (p[2] + q[2]) / 2.0]
                })
                .collect();
            let m = mids.len() as f64;
            let mut c = [0.0; 3];
            for x in &mids {
                for t in 0..3 {
                    c[t] += x[t] / m;
                }
            }
            let (f, l) = (mids[0], mids[mids.len() - 1]);
            let mut u = [l[0] - f[0], l[1] - f[1], l[2] - f[2]];
            let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
            if nu.is_nan() || nu <= 0.0 {
                continue;
            }
            for t in &mut u {
                *t /= nu;
            }
            // Rodrigues: v cos + (u x v) sin + u (u.v)(1 - cos), about the axis through c.
            for row in rows.iter_mut().take(b + 1).skip(a) {
                let v = [row[0] - c[0], row[1] - c[1], row[2] - c[2]];
                let d = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                let x = [
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                ];
                for t in 0..3 {
                    row[t] = c[t] + v[t] * cs + x[t] * sn + u[t] * d * (1.0 - cs);
                }
            }
            turns.push(HairpinTurn { key: kl.key.clone(), stack: k, first: a, last: b });
        }
    }
    (Positions::from_rows(&rows), turns)
}

/// `rev` turned 180 degrees about the helix axis of the duplex it forms with `fwd` (both in
/// pair order, `fwd[k]` pairing `rev[k]`): the other isomer's loop interface. The axis is the
/// screw axis carrying each pair to the next, from a Kabsch fit of both strands. Fewer than 3
/// pairs define no axis, and `rev` is returned as it is.
#[must_use]
pub fn half_turn(fwd: &[[f64; 3]], rev: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let n = fwd.len().min(rev.len());
    if n < 3 {
        return rev.to_vec();
    }
    let p: Vec<[f64; 3]> = fwd[..n - 1].iter().chain(rev[..n - 1].iter()).copied().collect();
    let q: Vec<[f64; 3]> = fwd[1..n].iter().chain(rev[1..n].iter()).copied().collect();
    let (r, c) = crate::solve::klregister::kabsch(&p, &q);
    // The rotation axis from the antisymmetric part (row-major r, x' = r x + c).
    let mut u = [r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1]];
    let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    for t in &mut u {
        *t /= nu;
    }
    // A point on the axis: (I - R + u u^T) o = c - (c.u) u.
    let cu = c[0] * u[0] + c[1] * u[1] + c[2] * u[2];
    let b = [c[0] - cu * u[0], c[1] - cu * u[1], c[2] - cu * u[2]];
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = f64::from(u8::from(i == j)) - r[i][j] + u[i] * u[j];
        }
    }
    let det = |a: &[[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let d = det(&m);
    let mut o = [0.0; 3];
    for k in 0..3 {
        let mut mk = m;
        for (row, bi) in mk.iter_mut().zip(b) {
            row[k] = bi;
        }
        o[k] = det(&mk) / d;
    }
    rev.iter()
        .take(n)
        .map(|x| {
            let v = [x[0] - o[0], x[1] - o[1], x[2] - o[2]];
            let a = v[0] * u[0] + v[1] * u[1] + v[2] * u[2];
            [
                o[0] + 2.0 * a * u[0] - v[0],
                o[1] + 2.0 * a * u[1] - v[1],
                o[2] + 2.0 * a * u[2] - v[2],
            ]
        })
        .collect()
}

#[cfg(test)]
#[path = "../tests/model_clasp.rs"]
mod tests;
