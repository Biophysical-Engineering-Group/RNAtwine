//! Natural junctions: multi-way junctions of a design's stems that are not RNA-origami
//! crossovers, and so take no crossover-family record.
//!
//! A junction is **natural** by topology alone: it belongs to a multi-way
//! loop of the design's stems (kissing-loop pairs and pairs between strands left out) that
//! closes three or more stems and has at least one unpaired nucleotide. RNA-origami crossovers
//! are *perfect* junctions - four (or six) stems meeting with no unpaired nucleotide (every ROAD
//! tile, PX motif and pyFuRNAce bundle in the set) - and stay origami crossovers; a tRNA's, a
//! pRNA's or a ribozyme core's junction has unpaired nucleotides. A natural junction with none
//! (a perfect four-way junction in a ribozyme) is read as a crossover: the rule cannot tell them
//! apart. How the design was input (drawn or read from a structure) does not enter.
//!
//! A crossover junction (two stacks joined by a strand step, `solve::junction`) is natural when
//! the base pairs that end its two stacks there both close the same natural loop. It takes no
//! crossover angle, propeller, curl or crossover-bend record: the junction is held only by the
//! terms every nucleotide has (backbone, stacking, bending, twist, exclusion).
//!
//! A crossover junction an import's lock holds is out of the crossover family too, whatever its
//! loop: the two stacks are joined by a strand step with a lock nucleotide (or a nucleotide of
//! a run the import annotator added). The lock cages it at the geometry the structure gave it,
//! and a bulge that kinks a helix there is no origami crossover.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, BTreeSet};

use crate::geom::{dist, Positions};
use crate::solve::junction::{stack_end_points, Junction, JunctionKind};

/// One natural loop: a multi-way loop of three or more stems with unpaired nucleotides.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct NaturalLoop {
    /// The base pairs that close it: the outer stem's pair first, then each inner stem's.
    pub closing: Vec<(usize, usize)>,
    /// Its unpaired nucleotides.
    pub unpaired: Vec<usize>,
}

/// The natural loops of a design and what they take out of the crossover family.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct NaturalJunctions {
    /// The crossover junctions at natural loops, as `(body_a, body_b)`.
    pub crossovers: BTreeSet<(usize, usize)>,
    /// Each closing-pair nucleotide of a natural loop, and the loop's index in `loops`.
    pub nts: BTreeMap<usize, usize>,
    /// The natural loops.
    pub loops: Vec<NaturalLoop>,
    /// The crossover junctions an import's lock holds, as `(body_a, body_b)`; all of them are
    /// in `crossovers`.
    pub held: BTreeSet<(usize, usize)>,
    /// The nucleotides that hold a junction (`natural_junctions`' `kept`).
    pub kept: BTreeSet<usize>,
}

impl NaturalJunctions {
    /// Whether nothing is natural.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.crossovers.is_empty()
    }

    /// `js` without the natural crossover junctions.
    #[must_use]
    pub fn keep(&self, js: &[Junction]) -> Vec<Junction> {
        js.iter()
            .filter(|j| {
                !(j.kind == JunctionKind::Crossover
                    && self.crossovers.contains(&(j.body_a, j.body_b)))
            })
            .cloned()
            .collect()
    }

    /// Only the natural crossover junctions of `js`.
    #[must_use]
    pub fn only(&self, js: &[Junction]) -> Vec<Junction> {
        js.iter()
            .filter(|j| {
                j.kind == JunctionKind::Crossover && self.crossovers.contains(&(j.body_a, j.body_b))
            })
            .cloned()
            .collect()
    }

    /// Whether base pairs `p` and `q` both close one natural loop.
    #[must_use]
    pub fn same_loop(&self, p: (usize, usize), q: (usize, usize)) -> bool {
        let of = |x: (usize, usize)| self.nts.get(&x.0).or_else(|| self.nts.get(&x.1)).copied();
        matches!((of(p), of(q)), (Some(a), Some(b)) if a == b)
    }

    /// Whether base pair `p` or `q` has a nucleotide that holds its junction.
    #[must_use]
    pub fn at_kept(&self, p: (usize, usize), q: (usize, usize)) -> bool {
        [p.0, p.1, q.0, q.1].iter().any(|x| self.kept.contains(x))
    }
}

/// Whether stacks `a` and `b` are joined by a strand step (`linked(lo, hi)`) with a nucleotide
/// of `kept`.
fn joined_at_kept(
    a: &[(usize, usize)],
    b: &[(usize, usize)],
    kept: &BTreeSet<usize>,
    linked: &dyn Fn(usize, usize) -> bool,
) -> bool {
    let of_b: BTreeSet<usize> = b.iter().flat_map(|&(i, j)| [i, j]).collect();
    a.iter().flat_map(|&(i, j)| [i, j]).any(|x| {
        let step = |y: usize| of_b.contains(&y) && linked(x.min(y), x.max(y));
        (kept.contains(&x) && (step(x + 1) || (x > 0 && step(x - 1))))
            || (kept.contains(&(x + 1)) && step(x + 1))
            || (x > 0 && kept.contains(&(x - 1)) && step(x - 1))
    })
}

/// The multi-way loops of the stems `pairs` (each `(i, j)` within one strand, nested) that close
/// three or more stems and hold at least one unpaired nucleotide. `n` is the nucleotide count.
#[must_use]
pub fn unpaired_multiloops(n: usize, pairs: &[(usize, usize)]) -> Vec<NaturalLoop> {
    let mut partner: Vec<Option<usize>> = vec![None; n];
    for &(a, b) in pairs {
        if a < n && b < n && a != b {
            partner[a] = Some(b);
            partner[b] = Some(a);
        }
    }
    let mut out = Vec::new();
    for i in 0..n {
        let Some(j) = partner[i] else { continue };
        if j <= i + 1 || partner[i + 1] == Some(j - 1) {
            continue; // not a loop's closing pair: the stem continues inward
        }
        let (mut closing, mut unpaired) = (vec![(i, j)], Vec::new());
        let mut k = i + 1;
        let mut nested = true;
        while k < j {
            match partner[k] {
                Some(m) if m > k && m < j => {
                    closing.push((k, m));
                    k = m + 1;
                }
                Some(_) => {
                    nested = false; // a pair leaving the loop: not a nested loop
                    break;
                }
                None => {
                    unpaired.push(k);
                    k += 1;
                }
            }
        }
        if nested && closing.len() >= 3 && !unpaired.is_empty() {
            out.push(NaturalLoop { closing, unpaired });
        }
    }
    out
}

/// The base pair of `seg` at the end nearer `other`'s nearer end.
fn end_toward(pos: &Positions, seg: &[(usize, usize)], other: &[(usize, usize)]) -> (usize, usize) {
    let (s0, s1) = stack_end_points(pos, seg);
    let (o0, o1) = stack_end_points(pos, other);
    let d0 = dist(s0, o0).min(dist(s0, o1));
    let d1 = dist(s1, o0).min(dist(s1, o1));
    if d0 <= d1 {
        seg[0]
    } else {
        seg[seg.len() - 1]
    }
}

/// Classify the crossover junctions of `js` (found on `segments` at `pos`, the built geometry).
/// `stems` are the design's stem pairs within one strand (kissing-loop pairs and pairs between
/// strands left out). `kept` are the nucleotides that hold a junction at the geometry an
/// import gave it; `linked(lo, hi)` is whether `lo -> hi` is a covalent step.
#[must_use]
pub fn natural_junctions(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    js: &[Junction],
    stems: &[(usize, usize)],
    kept: &[usize],
    linked: &dyn Fn(usize, usize) -> bool,
) -> NaturalJunctions {
    let mut out = NaturalJunctions::default();
    if segments.is_empty() {
        return out;
    }
    for l in unpaired_multiloops(pos.len(), stems) {
        let k = out.loops.len();
        for &(a, b) in &l.closing {
            out.nts.insert(a, k);
            out.nts.insert(b, k);
        }
        out.loops.push(l);
    }
    for j in js.iter().filter(|j| j.kind == JunctionKind::Crossover) {
        let pa = end_toward(pos, &segments[j.body_a], &segments[j.body_b]);
        let pb = end_toward(pos, &segments[j.body_b], &segments[j.body_a]);
        if out.same_loop(pa, pb) {
            out.crossovers.insert((j.body_a, j.body_b));
        }
    }
    out.kept = kept.iter().copied().collect();
    if !out.kept.is_empty() {
        for j in js.iter().filter(|j| j.kind == JunctionKind::Crossover) {
            if joined_at_kept(&segments[j.body_a], &segments[j.body_b], &out.kept, linked) {
                out.crossovers.insert((j.body_a, j.body_b));
                out.held.insert((j.body_a, j.body_b));
            }
        }
    }
    if out.crossovers.is_empty() {
        out.loops.clear();
        out.nts.clear();
    }
    out
}

#[cfg(test)]
#[path = "../tests/solve_natural.rs"]
mod tests;
