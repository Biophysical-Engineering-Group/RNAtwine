//! The two stacking states of a four-way junction, and the pivot between them.
//!
//! Four helix ends meet at a four-way junction, joined around it by four strand steps. Two
//! of the steps are stacked (the helices continue coaxially across a nick) and two cross
//! over; the drawing fixes which. The junction can also stack the other way: each helix
//! hands its stack to the neighbour across a crossover, the stacked steps become crossovers
//! and the crossovers become stacks. Every helix end stays stacked; the junction pivots.
//!
//! [`pivot`] builds that other state from the drawn junction's own geometry. Going around
//! the junction in strand order, each helix end takes the pose its predecessor (`turn = 1`)
//! or successor (`turn = -1`) had in the drawing, and one rigid motion puts the anchored
//! helix back where it was. Every stack and every crossover of the pivoted junction then has
//! exactly the drawn stack and crossover geometry; nothing is fitted or measured. The
//! pivoted drawing is the rest geometry the whole model is built on, as the drawn one is.
//!
//! Only a TERMINAL junction pivots: three unbranched stem-loops on one anchored helix, so the
//! three pieces that move carry no other junction and drag no sub-assembly with them.
//!
//! Long-form notes: docs/assembly.md

use crate::analysis::helixfit::kabsch;
use crate::geom::{Positions, Vec3};
use crate::linalg::{add, mat_vec, Mat3};
use crate::{Error, Result};

/// A junction put in its other stacking state: the 0-based index of the 5' nucleotide of
/// each of its four strand steps, ascending, and which neighbour's pose each helix takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JunctionPivot {
    /// The four strand steps `s -> s + 1`, by `s`, ascending.
    pub steps: [usize; 4],
    /// `1`: each helix takes its strand predecessor's pose; `-1`: its successor's.
    pub turn: i8,
}

/// A four-way junction in the secondary structure.
#[derive(Debug, Clone, PartialEq)]
pub struct FourWayJunction {
    /// The four strand steps, by 5' nucleotide, ascending.
    pub steps: [usize; 4],
    /// The helix ends in strand order around the junction, each `[in, out, in + 1, out - 1]`:
    /// the strand enters the end at `in`, leaves it at `out` (its partner), and the next pair
    /// into the helix is `(in + 1, out - 1)`.
    pub ends: [[usize; 4]; 4],
    /// The end whose piece stays put: the largest once the four steps are cut.
    pub anchor: usize,
    /// The nucleotides of each end's piece; empty for the anchor.
    pub bodies: [Vec<usize>; 4],
    /// No moving piece contains another four-way junction.
    pub terminal: bool,
}

impl FourWayJunction {
    /// Whether any moving piece contains nucleotide `i`.
    #[must_use]
    pub fn moves(&self, i: usize) -> bool {
        self.bodies.iter().any(|b| b.binary_search(&i).is_ok())
    }

    /// The moving piece holding nucleotide `i` (its end's index), or `None` for one that stays
    /// put with the anchor.
    #[must_use]
    pub fn piece_of(&self, i: usize) -> Option<usize> {
        self.bodies.iter().position(|b| b.binary_search(&i).is_ok())
    }

    /// Whether the pivot moves the nucleotides of `group` by different rigid motions (some in
    /// different pieces, or some moved and some not), so pairing among them is pulled apart.
    #[must_use]
    pub fn splits(&self, group: impl IntoIterator<Item = usize>) -> bool {
        let mut pieces = group.into_iter().map(|i| self.piece_of(i));
        pieces.next().is_some_and(|first| pieces.any(|p| p != first))
    }
}

/// Keys of the loops among `loops` formed at `pos_nm` (widest kissing pair within
/// [`crate::solve::coaxstack::UNFORMED_CLASP_NM`]) whose two halves the pivot of `j` would
/// pull apart: pivoting would open a loop the drawing closes.
#[must_use]
pub fn closed_loops_split<'a>(
    j: &FourWayJunction,
    loops: impl IntoIterator<Item = &'a crate::io::pyfurnace_pk::KissingLoop>,
    pos_nm: &Positions,
) -> Vec<&'a str> {
    use crate::solve::coaxstack::{clasp_gap_nm, UNFORMED_CLASP_NM};
    loops
        .into_iter()
        .filter(|k| clasp_gap_nm(pos_nm, k).is_some_and(|g| g <= UNFORMED_CLASP_NM))
        .filter(|k| j.splits((k.fwd_range.0..=k.fwd_range.1).chain(k.rev_range.0..=k.rev_range.1)))
        .map(|k| k.key.as_str())
        .collect()
}

fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// Every four-way junction of an `n`-nucleotide design whose four pieces separate once its
/// strand steps are cut. `stems` are the stem base pairs only (no kissing-loop pairs, which
/// would glue the pieces together); `covalent(i)` says whether `i -> i + 1` is a bond.
#[must_use]
pub fn four_way_junctions(
    n: usize,
    stems: &[(usize, usize)],
    covalent: impl Fn(usize) -> bool,
) -> Vec<FourWayJunction> {
    let mut partner = vec![usize::MAX; n];
    for &(i, j) in stems {
        if i < n && j < n {
            partner[i] = j;
            partner[j] = i;
        }
    }
    let paired = |i: usize| i < n && partner[i] != usize::MAX;
    // A junction step: a bond between two paired nucleotides in different helices.
    let is_step = |s: usize| {
        s + 1 < n && covalent(s) && paired(s) && paired(s + 1) && partner[s + 1] + 1 != partner[s]
    };
    let mut found: Vec<FourWayJunction> = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for s0 in 0..n.saturating_sub(1) {
        if !is_step(s0) {
            continue;
        }
        // Walk the junction: from step s -> s + 1 into the end (s + 1, partner), out at partner.
        let mut steps = [s0; 4];
        let mut ok = true;
        for k in 1..4 {
            let next = partner[steps[k - 1] + 1];
            if !is_step(next) {
                ok = false;
                break;
            }
            steps[k] = next;
        }
        if !ok || partner[steps[3] + 1] != s0 {
            continue;
        }
        let mut key = steps;
        key.sort_unstable();
        if key.windows(2).any(|w| w[0] == w[1]) || !seen.insert(key) {
            continue;
        }
        // End k is entered by step k-1 and left by step k: [in, out, in + 1, out - 1].
        let ends: [[usize; 4]; 4] = std::array::from_fn(|k| {
            let inn = steps[(k + 3) % 4] + 1;
            let out = steps[k];
            [inn, out, inn + 1, out.wrapping_sub(1)]
        });
        if ends.iter().any(|e| e[2] >= n || e[3] >= n || partner[e[2]] != e[3]) {
            continue; // a one-pair end has no second pair to fix its pose
        }
        // The pieces once the four steps are cut.
        let mut parent: Vec<usize> = (0..n).collect();
        for i in 0..n - 1 {
            if covalent(i) && !key.contains(&i) {
                let (a, b) = (find(&mut parent, i), find(&mut parent, i + 1));
                parent[a] = b;
            }
        }
        for &(i, j) in stems {
            if i < n && j < n {
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                parent[a] = b;
            }
        }
        let root: Vec<usize> = ends.iter().map(|e| find(&mut parent, e[0])).collect();
        if (0..4).any(|a| (a + 1..4).any(|b| root[a] == root[b])) {
            continue; // two ends in one piece: the junction cannot pivot on its own
        }
        let mut members: [Vec<usize>; 4] = Default::default();
        for i in 0..n {
            let r = find(&mut parent, i);
            if let Some(k) = root.iter().position(|&x| x == r) {
                members[k].push(i);
            }
        }
        let anchor = (0..4).max_by_key(|&k| members[k].len()).unwrap_or(0);
        members[anchor].clear();
        found.push(FourWayJunction { steps: key, ends, anchor, bodies: members, terminal: true });
    }
    // Terminal: no moving piece holds both nucleotides of another junction's step.
    let all_steps: Vec<[usize; 4]> = found.iter().map(|j| j.steps).collect();
    for j in &mut found {
        j.terminal = !all_steps.iter().filter(|s| **s != j.steps).any(|other| {
            other.iter().any(|&s| {
                j.bodies
                    .iter()
                    .any(|b| b.binary_search(&s).is_ok() && b.binary_search(&(s + 1)).is_ok())
            })
        });
    }
    found
}

/// The rigid motion `x -> R x + t` putting the pose `from` onto the pose `to`.
fn fit(from: &[Vec3], to: &[Vec3]) -> (Mat3, Vec3) {
    let (r, t, _) = kabsch(from, to);
    (r, t)
}

/// Put junction `j` of the configuration `com` (and its orientation vectors `a1`, `a3`, when
/// given) in its other stacking state, in place. Each moving piece is moved rigidly; the
/// anchor does not move. Returns the fit residual of the end poses, which is zero for a
/// drawing whose four helix ends are congruent.
///
/// # Errors
/// `turn` other than `1` or `-1`.
pub fn pivot(
    com: &mut Positions,
    mut orient: Option<(&mut Positions, &mut Positions)>,
    j: &FourWayJunction,
    turn: i8,
) -> Result<f64> {
    if turn != 1 && turn != -1 {
        return Err(Error::Inconsistent(format!("junction pivot turn {turn}: expected 1 or -1")));
    }
    let pose = |k: usize| -> Vec<Vec3> { j.ends[k].iter().map(|&i| com.row(i)).collect() };
    let src = |k: usize| (k as i64 - i64::from(turn)).rem_euclid(4) as usize;
    let (rt, tt) = fit(&pose(src(j.anchor)), &pose(j.anchor));
    let place =
        |p: Vec<Vec3>| -> Vec<Vec3> { p.into_iter().map(|x| add(mat_vec(&rt, x), tt)).collect() };
    let mut moves: Vec<(usize, Mat3, Vec3)> = Vec::new();
    let mut worst = 0.0_f64;
    for k in (0..4).filter(|&k| k != j.anchor) {
        let target = place(pose(src(k)));
        let (r, t, rms) = kabsch(&pose(k), &target);
        worst = worst.max(rms);
        moves.push((k, r, t));
    }
    for (k, r, t) in moves {
        for &i in &j.bodies[k] {
            com.set_row(i, add(mat_vec(&r, com.row(i)), t));
            if let Some((a1, a3)) = orient.as_mut() {
                a1.set_row(i, mat_vec(&r, a1.row(i)));
                a3.set_row(i, mat_vec(&r, a3.row(i)));
            }
        }
    }
    Ok(worst)
}

/// Apply every pivot in `pivots` to the configuration, in order, finding each junction in
/// `junctions` by its steps.
///
/// # Errors
/// A pivot naming steps that are not a terminal four-way junction of the design.
pub fn apply(
    com: &mut Positions,
    a1: &mut Positions,
    a3: &mut Positions,
    junctions: &[FourWayJunction],
    pivots: &[JunctionPivot],
) -> Result<Vec<String>> {
    let mut notes = Vec::new();
    for p in pivots {
        let j = junctions.iter().find(|j| j.steps == p.steps).ok_or_else(|| {
            Error::Inconsistent(format!(
                "junction pivot {:?}: not a four-way junction of this design (steps are the 0-based \
                 5' nucleotide of each strand step)",
                p.steps
            ))
        })?;
        if !j.terminal {
            return Err(Error::Inconsistent(format!(
                "junction pivot {:?}: a moving piece carries another junction, so it would drag a \
                 sub-assembly; only terminal junctions pivot",
                p.steps
            )));
        }
        let rms = pivot(com, Some((a1, a3)), j, p.turn)?;
        notes.push(format!(
            "junction {:?} pivoted (turn {:+}): {} nt moved in 3 pieces, end-pose fit {:.3} (oxDNA units)",
            p.steps,
            p.turn,
            j.bodies.iter().map(Vec::len).sum::<usize>(),
            rms
        ));
    }
    Ok(notes)
}

#[cfg(test)]
#[path = "../tests/model_junction_state.rs"]
mod tests;
