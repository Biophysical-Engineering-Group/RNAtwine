//! The bent-copy start of an assembly whose copies repeat one join pattern.
//!
//! A long chain of copies placed from the drawn tile's join fit starts as a nearly straight
//! rod, and most of its relax is the slow coiling of that rod into the helix the copies make
//! once relaxed. A short chain of the same pattern relaxes in seconds to the same local
//! arrangement: its middle copies are bent as the long chain's interior copies are, and the
//! step from one middle unit to the next is the long chain's screw. The start places copies
//! of that bent middle unit along that screw (an open chain), or on the existing flat belt
//! about the screw's axis, turned so `N` units close (a ring, [`crate::model::assembly::belt_poses`]).
//! The model, its rests and every term stay the drawn design's: only the start changes.
//!
//! Which assemblies take it is decided by the join topology alone ([`repeat_pattern`]): a
//! single list of joins that repeats with a period of `p` copies, as an open chain or a ring.
//! A lattice, copies cut from several designs, junction pivots, or a join list with no such
//! period start as before, with a notice.

use crate::geom::{Positions, Vec3};
use crate::linalg::{add, mat_vec, Mat3};
use crate::model::assembly::{AssemblySpec, BeltRadius, Join};

/// Units on each side of the middle unit in the short chain: its length is `3 p + 1` copies,
/// so the middle unit (copies `p .. 2 p`) has a full unit before it and after it, and every
/// join type occurs in an interior position.
pub const SHORT_CHAIN_UNITS: usize = 3;

/// The open chain's turn scan, degrees per unit added to the short chain's own turn, in search
/// order: the short chain's turn first, then outwards. Each start keeps the rise and the axis;
/// each is relaxed and the lowest final energy kept. The short chain's ends pull its turn a
/// little off the long chain's: on LZB13 its 36.67 degrees against 35.49 for the long chain
/// relaxed from the drawing.
pub const TURN_SCAN_DEG: [f64; 7] = [0.0, -0.5, 0.5, -1.0, 1.0, -1.5, 1.5];

/// Seeds of the short chain, degrees per unit added to the turn of the short chain relaxed from
/// the drawing: the chain is placed from that relax's bent middle unit turned by each, and
/// relaxed again. A short chain can settle in more than one arrangement (LCS16: 147 degrees a
/// copy from the drawing, 55 degrees and 1,551 pN·nm lower from another start), and the long
/// chain follows the one it is started from; every distinct minimum the seeds reach gives the
/// long chain its own starts. Fixed offsets, so every run reproduces. Nested: a run takes the
/// first [`SHORT_CHAIN_SEEDS_DEFAULT`] (or as many as it is asked for), so each larger set holds
/// each smaller: 4 (+-60, +-120), 10 (and +-10, +-20, +-30), 20 (and +-5, +-15, +-25, +-40, +-50).
pub const SHORT_CHAIN_SEED_TURNS_DEG: [f64; 20] = [
    -120.0, -60.0, 60.0, 120.0, -30.0, -20.0, -10.0, 10.0, 20.0, 30.0, -50.0, -40.0, -25.0, -15.0,
    -5.0, 5.0, 15.0, 25.0, 40.0, 50.0,
];

/// The seed sets a run may take: the first 4, 10 or 20 of [`SHORT_CHAIN_SEED_TURNS_DEG`].
pub const SHORT_CHAIN_SEED_LEVELS: [usize; 3] = [4, 10, 20];

/// Seeds a run takes unless asked for another level ([`SHORT_CHAIN_SEED_LEVELS`]). Four take
/// the large gains (seed study: LCS16_chain24 from 14,064 to 6,160 pN·nm, RZB13-24_chain12 from
/// 2,800 to 2,686); 10 and 20 lowered some long chains by up to 11 kT more, about as much as
/// the solver's own settings move the best start found.
pub const SHORT_CHAIN_SEEDS_DEFAULT: usize = 4;

/// Short-chain minima more than this many kT above the lowest start no long chain: on the
/// ladders the seeds reach minima hundreds to thousands of pN·nm up (strained arrangements whose
/// long chains relax for hours to far higher energies), while the minima that led to lower long
/// chains were within 3 pN·nm of, or below, the drawing's.
pub const SHORT_CHAIN_WINDOW_KT: f64 = 10.0;

/// Short-chain minima whose whole turn scan a long chain relaxes. With more minima than this,
/// each minimum's first start (no extra turn) is relaxed first, and only the minima whose first
/// start ends lowest have the rest of their scan relaxed: a minimum's first start ranks it as
/// its best start does (R8 seed study), at a fraction of the starts.
pub const SHORT_CHAIN_KEEP_MINIMA: usize = 3;

/// Two relaxed short chains are one minimum when their middle units' screws turn within this
/// many degrees of each other (and their energies are tied).
pub const SHORT_CHAIN_SAME_TURN_DEG: f64 = 1.0;

/// The repeat an assembly's joins make, as [`repeat_pattern`] reads it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Pattern {
    /// An open chain whose joins repeat every `period` copies.
    Chain { period: usize },
    /// A ring whose joins repeat every `period` copies, wrapping from the last unit to the first.
    Ring { period: usize },
    /// Neither; the reason, for the notice.
    Other(String),
}

fn key(j: &Join) -> (usize, String, usize, String) {
    (j.a.copy, j.a.site.clone(), j.b.copy, j.b.site.clone())
}

/// The join pattern of `spec`: the smallest period `p` for which every join, shifted by `p`
/// copies (modulo the copies for a ring), is again a join wherever both shifted ends exist,
/// every join spans at most `p` copies, and consecutive units are joined. A chain needs more
/// copies than its short chain (`3 p + 1`), a ring at least three units.
#[must_use]
pub fn repeat_pattern(spec: &AssemblySpec) -> Pattern {
    let n = spec.copies;
    if spec.lattice.is_some() {
        return Pattern::Other("a lattice".into());
    }
    if spec.has_copy_designs() {
        return Pattern::Other("copies cut from more than one design".into());
    }
    if !spec.pivots.is_empty() {
        return Pattern::Other("junction pivots".into());
    }
    if n < 4 || spec.joins.is_empty() {
        return Pattern::Other("too few copies or no joins".into());
    }
    let set: std::collections::BTreeSet<_> = spec.joins.iter().map(key).collect();
    let span = |a: usize, b: usize| a.max(b) - a.min(b);
    for p in 1..=n / 3 {
        // Ring: every join shifted by p modulo n is a join, and the shortest way round each
        // join spans at most p copies.
        if n.is_multiple_of(p) && n / p >= 3 {
            let ring = spec.joins.iter().all(|j| {
                let s = span(j.a.copy, j.b.copy);
                s.min(n - s) <= p
                    && set.contains(&(
                        (j.a.copy + p) % n,
                        j.a.site.clone(),
                        (j.b.copy + p) % n,
                        j.b.site.clone(),
                    ))
            }) && spec.joins.iter().any(|j| span(j.a.copy, j.b.copy) > p);
            if ring && units_joined(spec, p) {
                return Pattern::Ring { period: p };
            }
        }
        // Chain: no join wraps, and shifts by +-p stay inside the join list wherever both ends exist.
        let chain = spec.joins.iter().all(|j| {
            let (lo, hi) = (j.a.copy.min(j.b.copy), j.a.copy.max(j.b.copy));
            let up = hi + p >= n
                || set.contains(&(j.a.copy + p, j.a.site.clone(), j.b.copy + p, j.b.site.clone()));
            let down = lo < p
                || set.contains(&(j.a.copy - p, j.a.site.clone(), j.b.copy - p, j.b.site.clone()));
            hi - lo <= p && up && down
        });
        if chain && units_joined(spec, p) {
            return if n > SHORT_CHAIN_UNITS * p + 1 {
                Pattern::Chain { period: p }
            } else {
                Pattern::Other(format!("an open chain no longer than its short chain ({n} copies)"))
            };
        }
    }
    Pattern::Other("no repeated join pattern".into())
}

/// Whether some join links unit 0 (copies `0 .. p`) to unit 1 (copies `p .. 2 p`).
fn units_joined(spec: &AssemblySpec, p: usize) -> bool {
    spec.joins.iter().any(|j| {
        let (ua, ub) = (j.a.copy / p, j.b.copy / p);
        (ua == 0 && ub == 1) || (ua == 1 && ub == 0)
    })
}

/// The short open chain of `3 p + 1` copies with the same join pattern: each join of `spec`,
/// unwrapped round a ring and moved by whole units so its lower end lies in unit 0, repeated
/// unit after unit wherever both its ends lie in the short chain. A ring shorter than the
/// short chain gives it all the same.
#[must_use]
pub fn short_chain_spec(spec: &AssemblySpec, period: usize) -> AssemblySpec {
    let len = SHORT_CHAIN_UNITS * period + 1;
    let n = spec.copies;
    let mut templates: Vec<Join> = Vec::new();
    for j in &spec.joins {
        let (mut a, mut b) = (j.a.copy, j.b.copy);
        if a.max(b) - a.min(b) > period {
            // A ring's wrap join: its lower end is the high copy, joined to the next unit round.
            if a > b {
                b += n;
            } else {
                a += n;
            }
        }
        let shift = (a.min(b) / period) * period;
        let mut t = j.clone();
        t.a.copy = a - shift;
        t.b.copy = b - shift;
        if !templates.contains(&t) {
            templates.push(t);
        }
    }
    let mut joins = Vec::new();
    for u in 0..len.div_ceil(period) {
        for t in &templates {
            let (a, b) = (t.a.copy + u * period, t.b.copy + u * period);
            if a < len && b < len {
                let mut j = t.clone();
                j.a.copy = a;
                j.b.copy = b;
                joins.push(j);
            }
        }
    }
    AssemblySpec {
        copies: len,
        joins,
        lattice: None,
        pivots: Vec::new(),
        per_copy: spec.per_copy.iter().filter(|e| e.copy < len).cloned().collect(),
    }
}

/// The start a relaxed short chain gives: its middle unit (copies `p .. 2 p`) as relaxed, and
/// the screw from that unit to the next one.
#[derive(Debug, Clone)]
pub struct BentUnit {
    /// The middle unit's nucleotides, copy after copy, nm.
    pub unit: Vec<Vec3>,
    /// Nucleotides per copy.
    pub copy_nt: usize,
    /// Copies per unit.
    pub period: usize,
    /// The screw from the middle unit to the next: `next = rot * unit + tra`.
    pub rot: Mat3,
    pub tra: Vec3,
    /// That screw's turn, degrees, and rise along its axis, nm.
    pub turn_deg: f64,
    pub rise_nm: f64,
}

/// The bent middle unit and its screw from a relaxed short chain of `3 period + 1` copies of
/// `copy_nt` nucleotides each.
#[must_use]
pub fn bent_unit(relaxed: &Positions, copy_nt: usize, period: usize) -> BentUnit {
    let rows: Vec<Vec3> = relaxed.rows().collect();
    let unit_nt = copy_nt * period;
    let unit: Vec<Vec3> = rows[unit_nt..2 * unit_nt].to_vec();
    let next: Vec<Vec3> = rows[2 * unit_nt..3 * unit_nt].to_vec();
    let (rot, tra) = crate::linalg::rigid_align(&unit, &next);
    let (turn_deg, rise_nm) = screw_of(&rot, tra);
    BentUnit { unit, copy_nt, period, rot, tra, turn_deg, rise_nm }
}

/// The same screw carrying the drawn copy instead of the relaxed one: `drawn` (one copy's
/// sites, nm) superposed onto each copy of `b`'s middle unit. The short chain's seeds turn its
/// relaxed middle unit, whose copies keep the conformation of the minimum the short chain fell
/// into; seeds that carry the drawn copy can leave that minimum. `None` when `drawn` is not one
/// copy.
#[must_use]
pub fn with_drawn_copies(b: &BentUnit, drawn: &Positions) -> Option<BentUnit> {
    if drawn.len() != b.copy_nt || b.unit.len() != b.copy_nt * b.period {
        return None;
    }
    let d: Vec<Vec3> = drawn.rows().collect();
    let mut unit = Vec::with_capacity(b.unit.len());
    for j in 0..b.period {
        let target = &b.unit[j * b.copy_nt..(j + 1) * b.copy_nt];
        let (rot, tra) = crate::linalg::rigid_align(&d, target);
        unit.extend(d.iter().map(|&p| add(mat_vec(&rot, p), tra)));
    }
    Some(BentUnit { unit, ..b.clone() })
}

/// Step of an open chain start's pitch clearance, nm a unit ([`clear_pitch`]).
pub const PITCH_CLEAR_STEP_NM: f64 = 0.25;

/// Largest change of rise an open chain start's pitch clearance tries, nm a unit.
pub const PITCH_CLEAR_MAX_NM: f64 = 3.0;

impl BentUnit {
    /// The same unit, its screw's rise along the same axis changed by `d_nm`, with the same
    /// turn. `None` for a screw with no turn.
    #[must_use]
    pub fn lifted(&self, d_nm: f64) -> Option<Self> {
        let (phi, u, rise, c) = crate::solve::symmetry::screw_of(&self.rot, self.tra)?;
        let rise = rise + d_nm;
        let tra = add(crate::geom::sub(c, mat_vec(&self.rot, c)), crate::linalg::scale(u, rise));
        Some(Self { tra, turn_deg: phi.to_degrees(), rise_nm: rise, ..self.clone() })
    }

    /// The same unit, its screw turned `delta_deg` more about the same axis through the same
    /// point, with the same rise. `None` for a screw with no turn.
    #[must_use]
    pub fn turned(&self, delta_deg: f64) -> Option<Self> {
        let (phi, u, rise, c) = crate::solve::symmetry::screw_of(&self.rot, self.tra)?;
        let phi = phi + delta_deg.to_radians();
        let rot = crate::solve::symmetry::rodrigues(u, phi);
        // x -> R (x - c) + c + rise u.
        let tra = add(crate::geom::sub(c, mat_vec(&rot, c)), crate::linalg::scale(u, rise));
        Some(Self { rot, tra, turn_deg: phi.to_degrees(), rise_nm: rise, ..self.clone() })
    }
}

/// The interior turn of a placed or relaxed chain of `copies` copies of `copy_nt` sites, `period`
/// copies a unit: the mean and spread, degrees, of the screw from each unit to the next over
/// the units at least two from either end (all of them for a chain of six or fewer steps).
#[must_use]
pub fn interior_turn(pos: &Positions, copy_nt: usize, period: usize) -> Option<(f64, f64)> {
    let rows: Vec<Vec3> = pos.rows().collect();
    let unit_nt = copy_nt * period;
    let units = rows.len() / unit_nt;
    if units < 2 {
        return None;
    }
    let turns: Vec<f64> = (0..units - 1)
        .map(|k| {
            let a = &rows[k * unit_nt..(k + 1) * unit_nt];
            let b = &rows[(k + 1) * unit_nt..(k + 2) * unit_nt];
            let (r, t) = crate::linalg::rigid_align(a, b);
            screw_of(&r, t).0
        })
        .collect();
    let inner = if turns.len() > 6 { &turns[2..turns.len() - 2] } else { &turns[..] };
    let m = inner.iter().sum::<f64>() / inner.len() as f64;
    let sd = (inner.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / inner.len() as f64).sqrt();
    Some((m, sd))
}

fn screw_of(rot: &Mat3, tra: Vec3) -> (f64, f64) {
    match crate::solve::symmetry::screw_of(rot, tra) {
        Some((phi, _u, rise, _c)) => (phi.to_degrees(), rise),
        None => (0.0, crate::geom::norm(tra)),
    }
}

/// `copies` copies placed from `b`: an open chain along its screw, unit `u` the middle unit
/// moved by the screw `u - 1` times (`u = 0` by its inverse); a ring on the flat belt about
/// the screw's axis at `radius`, `copies / period` units turned to close
/// ([`crate::model::assembly::belt_poses`]).
/// `None` when the belt cannot be built (no turn, or the unit centred on the axis).
#[must_use]
pub fn place(b: &BentUnit, copies: usize, ring: bool, radius: BeltRadius) -> Option<Positions> {
    let units = copies.div_ceil(b.period);
    let poses: Vec<(Mat3, Vec3)> = if ring {
        let unit = Positions::from_rows(&b.unit);
        let id: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        crate::model::assembly::belt_poses(&unit, &[(id, [0.0; 3]), (b.rot, b.tra)], units, radius)?
            .0
    } else {
        // T^(u - 1): start from T^-1 = (R^T, -R^T t) and compose one screw per unit.
        let rt = crate::linalg::transpose(&b.rot);
        let mut pose = (rt, crate::linalg::scale(mat_vec(&rt, b.tra), -1.0));
        let mut out = Vec::with_capacity(units);
        for _ in 0..units {
            out.push(pose);
            pose = (crate::linalg::matmul(&b.rot, &pose.0), add(mat_vec(&b.rot, pose.1), b.tra));
        }
        out
    };
    let mut rows = Vec::with_capacity(copies * b.copy_nt);
    for k in 0..copies {
        let (u, j) = (k / b.period, k % b.period);
        let (r, t) = poses[u];
        rows.extend(
            b.unit[j * b.copy_nt..(j + 1) * b.copy_nt].iter().map(|&p| add(mat_vec(&r, p), t)),
        );
    }
    debug_assert_eq!(rows.len(), copies * b.copy_nt);
    Some(Positions::from_rows(&rows))
}

#[cfg(test)]
#[path = "../tests/model_bent_start.rs"]
mod tests;

/// Pairs of sites of different copies (`copy_nt` sites each) closer than `cut` nm, skipping
/// the copy pairs `joined` accepts. A cell grid, so the count stays linear in the sites.
#[must_use]
pub fn unjoined_contacts(
    pos: &Positions,
    copy_nt: usize,
    cut: f64,
    joined: impl Fn(usize, usize) -> bool,
) -> usize {
    use std::collections::HashMap;
    let cell = |p: Vec3| {
        ((p[0] / cut).floor() as i64, (p[1] / cut).floor() as i64, (p[2] / cut).floor() as i64)
    };
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    for i in 0..pos.len() {
        grid.entry(cell(pos.row(i))).or_default().push(i);
    }
    let mut n = 0usize;
    for i in 0..pos.len() {
        let (x, y, z) = cell(pos.row(i));
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(v) = grid.get(&(x + dx, y + dy, z + dz)) else { continue };
                    for &j in v {
                        let (a, b) = (i / copy_nt, j / copy_nt);
                        if j <= i || a == b || joined(a.min(b), a.max(b)) {
                            continue;
                        }
                        if crate::geom::norm(crate::geom::sub(pos.row(i), pos.row(j))) < cut {
                            n += 1;
                        }
                    }
                }
            }
        }
    }
    n
}

/// An open chain start of `copies` copies placed along `b`'s screw, cleared of copies that pass
/// through copies they are not joined to: the screw's rise is changed by the least multiple of
/// [`PITCH_CLEAR_STEP_NM`] a unit, up to [`PITCH_CLEAR_MAX_NM`], that leaves no such pair
/// closer than [`crate::analysis::report::CLASH_CUTOFF_NM`] (or the fewest), away from zero
/// rise first. A screw of nearly zero pitch and about `360/k` degrees a unit stacks copy `i + k`
/// on copy `i`; the short chain that gives the screw is too short to see it. Returns the
/// cleared unit, its start, and the pairs before and after; `None` when nothing overlaps or no
/// change of rise helps.
#[must_use]
pub fn clear_pitch(
    b: &BentUnit,
    copies: usize,
    radius: BeltRadius,
    joined: impl Fn(usize, usize) -> bool,
) -> Option<(BentUnit, Positions, usize, usize)> {
    let cut = crate::analysis::report::CLASH_CUTOFF_NM;
    let count = |p: &Positions| unjoined_contacts(p, b.copy_nt, cut, &joined);
    let before = count(&place(b, copies, false, radius)?);
    if before == 0 {
        return None;
    }
    let sign = if b.rise_nm < 0.0 { -1.0 } else { 1.0 };
    let mut best: Option<(BentUnit, Positions, usize)> = None;
    let steps = (PITCH_CLEAR_MAX_NM / PITCH_CLEAR_STEP_NM).round() as usize;
    for k in 1..=steps {
        for s in [sign, -sign] {
            let Some(t) = b.lifted(s * k as f64 * PITCH_CLEAR_STEP_NM) else { continue };
            let Some(p) = place(&t, copies, false, radius) else { continue };
            let c = count(&p);
            if best.as_ref().is_none_or(|x| c < x.2) {
                best = Some((t, p, c));
            }
            if c == 0 {
                let (t, p, c) = best.expect("just set");
                return Some((t, p, before, c));
            }
        }
    }
    best.filter(|x| x.2 < before).map(|(t, p, c)| (t, p, before, c))
}
