//! Base pairs and kissing loops inferred from nucleotide frames and sequence, for inputs that
//! come without a structure annotation (an atomistic PDB, a bare oxRNA configuration).
//!
//! Three steps, each reading only geometry, sequence and strand connectivity:
//! 1. **Pairs from frames.** Two nucleotides pair when the points [`PAIR_BASE_OFFSET_NM`] out
//!    along each one's `a1` meet within [`PAIR_TOL_NM`], their `a1` vectors are antiparallel,
//!    and their bases can pair (Watson-Crick or G-U, or either undetermined).
//! 2. **Stems and crossings.** Consecutive pairs form helices; helices are kept as stems largest
//!    first unless they cross a stem already kept. What crosses is released: a kissing loop
//!    drawn closed, or one drawn in the wrong register.
//! 3. **Kissing loops.** The drawing says which two halves meet, the sequence sets the register.
//!    Each released helix (longest first) is a loop; when a Watson-Crick run of a library loop
//!    length pairs the same two regions (each half within [`REGISTER_REACH`] of the helix's),
//!    the run is taken instead, so a loop drawn one register off comes out in its designed
//!    register. Runs no drawn helix accounts for are then loops drawn open, but only where the
//!    complement is unique: a half that pairs equally with two free partners (a stamped loop
//!    sequence repeated across a tile) is listed as ambiguous, for the user to assign. Loops
//!    carry no wobbles. A chance complement can therefore never take a half the drawing pairs elsewhere
//!    (oxRNA writes random bases at undetermined positions). A loop drawn open with an
//!    undetermined sequence cannot be found, and is left to the user to name.
//!
//! Long-form notes: docs/pdb_import.md

use std::collections::HashMap;

use crate::geom::Vec3;

/// How far out along `a1` each nucleotide's pairing point sits, nm. oxRNA places a paired
/// partner's site 1.02 nm away along `a1`, so the two points coincide at half that.
pub const PAIR_BASE_OFFSET_NM: f64 = 0.51;
/// Largest distance between the two pairing points of a pair, nm. The smallest that recovers
/// every stem pair a template-fitted cryo-EM deposit (7PTL, 7PTQ, 7PTS) supports. In a
/// pyFuRNAce configuration the annotated pairs measure 0.002 nm median, 0.43 nm widest.
pub const PAIR_TOL_NM: f64 = 0.325;
/// Largest cosine between the two `a1` vectors of a pair (they point at each other).
pub const PAIR_MAX_COS: f64 = -0.6;
/// Fewest unpaired nucleotides a hairpin closes over.
pub const MIN_HAIRPIN_LOOP: usize = 3;
/// Fewest pairs a released helix needs to be taken as a loop drawn closed.
pub const LOOP_FROM_FRAMES_MIN_BP: usize = 4;
/// How far, in nucleotides, a sequence run's half may sit from a drawn helix's half and still
/// be the same loop in another register.
pub const REGISTER_REACH: usize = 3;
/// Fewest pairs a loop found by sequence alone needs: the tile-internal loops (6 and 7 bp).
/// A 4-nt complement occurs by chance; on a three-corner tile the 4-nt connector halves meant
/// for other copies paired with each other, one out of register, so a 4-bp site comes from
/// the drawing or is named, never from sequence.
pub const SEQUENCE_LOOP_MIN_BP: usize = 6;

/// Whether bases `x` and `y` can pair: Watson-Crick, G-U, or either undetermined.
#[must_use]
pub fn can_pair(x: char, y: char) -> bool {
    let (x, y) = (x.to_ascii_uppercase(), y.to_ascii_uppercase());
    if !matches!(x, 'A' | 'C' | 'G' | 'U') || !matches!(y, 'A' | 'C' | 'G' | 'U') {
        return true;
    }
    matches!((x, y), ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G') | ('G', 'U') | ('U', 'G'))
}

/// Whether `x` and `y` form a Watson-Crick pair (both determined).
#[must_use]
pub fn watson_crick(x: char, y: char) -> bool {
    matches!(
        (x.to_ascii_uppercase(), y.to_ascii_uppercase()),
        ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G')
    )
}

/// `linked[i]`: a covalent step joins nucleotide `i` to `i + 1`. Length `n - 1`.
fn joined(linked: &[bool], i: usize) -> bool {
    linked.get(i).copied().unwrap_or(false)
}

/// Whether `i` and `j` (`i < j`) lie on one strand with nothing but covalent steps between.
fn same_strand(linked: &[bool], i: usize, j: usize) -> bool {
    (i..j).all(|k| joined(linked, k))
}

/// Base pairs from frames: `site_nm` and unit `a1` per nucleotide, `seq` its bases, `linked`
/// its covalent steps. Each nucleotide pairs at most once, best candidates first. Sorted.
#[must_use]
pub fn frame_pairs(
    site_nm: &[Vec3],
    a1: &[Vec3],
    seq: &[char],
    linked: &[bool],
) -> Vec<(usize, usize)> {
    let n = site_nm.len().min(a1.len()).min(seq.len());
    let unit = |v: Vec3| {
        let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if m > 0.0 {
            [v[0] / m, v[1] / m, v[2] / m]
        } else {
            [0.0; 3]
        }
    };
    let u: Vec<Vec3> = (0..n).map(|i| unit(a1[i])).collect();
    let pt: Vec<Vec3> = (0..n)
        .map(|i| std::array::from_fn(|k| site_nm[i][k] + PAIR_BASE_OFFSET_NM * u[i][k]))
        .collect();
    let cell =
        |p: Vec3| -> [i64; 3] { std::array::from_fn(|k| (p[k] / PAIR_TOL_NM).floor() as i64) };
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, p) in pt.iter().enumerate() {
        grid.entry(cell(*p)).or_default().push(i);
    }
    // Same-strand partners need a hairpin loop between them; the strand walk is bounded by
    // the loop length, so this stays linear.
    let too_close = |i: usize, j: usize| j - i <= MIN_HAIRPIN_LOOP && same_strand(linked, i, j);
    let mut cand: Vec<(f64, usize, usize)> = Vec::new();
    for i in 0..n {
        let c = cell(pt[i]);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(js) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else { continue };
                    for &j in js {
                        if j <= i || too_close(i, j) || !can_pair(seq[i], seq[j]) {
                            continue;
                        }
                        let d = crate::geom::dist(pt[i], pt[j]);
                        let cs = crate::geom::dot(u[i], u[j]);
                        if d <= PAIR_TOL_NM && cs <= PAIR_MAX_COS {
                            // Distance first; a less antiparallel pair ranks as if farther.
                            cand.push((d + (1.0 + cs) * 0.2, i, j));
                        }
                    }
                }
            }
        }
    }
    cand.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut partner = vec![usize::MAX; n];
    for (_, i, j) in cand {
        if partner[i] == usize::MAX && partner[j] == usize::MAX {
            partner[i] = j;
            partner[j] = i;
        }
    }
    (0..n)
        .filter(|&i| partner[i] != usize::MAX && partner[i] > i)
        .map(|i| (i, partner[i]))
        .collect()
}

/// Pairs `(i, j)`, `i < j`, grouped into helices: `(i, j)` continues into `(i + 1, j - 1)`
/// across two covalent steps. Each helix outermost pair first; helices in order of that pair.
#[must_use]
pub fn helices(pairs: &[(usize, usize)], linked: &[bool]) -> Vec<Vec<(usize, usize)>> {
    let set: std::collections::HashSet<(usize, usize)> =
        pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))).collect();
    let next = |(i, j): (usize, usize)| {
        (j >= 2 && joined(linked, i) && joined(linked, j - 1) && set.contains(&(i + 1, j - 1)))
            .then_some((i + 1, j - 1))
    };
    let mut starts: Vec<(usize, usize)> = set
        .iter()
        .copied()
        .filter(|&(i, j)| {
            !(i >= 1 && joined(linked, i - 1) && joined(linked, j) && set.contains(&(i - 1, j + 1)))
        })
        .collect();
    starts.sort_unstable();
    starts
        .into_iter()
        .map(|s| {
            let mut h = vec![s];
            while let Some(p) = next(*h.last().expect("non-empty")) {
                h.push(p);
            }
            h
        })
        .collect()
}

/// Whether two helices cross (a pseudoknot between them), judged on their outermost pairs.
#[must_use]
pub fn cross(a: &[(usize, usize)], b: &[(usize, usize)]) -> bool {
    let ((p, q), (r, s)) = (a[0], b[0]);
    (p < r && r < q && q < s) || (r < p && p < s && s < q)
}

/// The stems and the crossings of a set of pairs.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Split {
    /// Pairs of the helices kept, nested. Sorted.
    pub stems: Vec<(usize, usize)>,
    /// Helices released because they cross a kept one, outermost pair first.
    pub crossing: Vec<Vec<(usize, usize)>>,
    /// Released helices where the choice could have gone the other way, listed for review
    /// (the released helix's outermost pair): within one pair of the largest kept helix they
    /// cross, or a hairpin whose loop holds nothing but one half of a kept helix of a loop's
    /// length (a branched loop: its hairpin stem and its loop read the same from pairing alone).
    pub ambiguous: Vec<(usize, usize)>,
}

/// Keep helices as stems largest first unless they cross one already kept. `loop_bp`: the
/// lengths a loop can have, for [`Split::ambiguous`].
#[must_use]
pub fn split(
    pairs: &[(usize, usize)],
    linked: &[bool],
    loop_bp: std::ops::RangeInclusive<usize>,
) -> Split {
    let mut hs = helices(pairs, linked);
    hs.sort_by(|a, b| b.len().cmp(&a.len()).then(a[0].cmp(&b[0])));
    let mut kept: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut out = Split::default();
    for h in hs {
        let blockers: Vec<usize> = kept.iter().filter(|k| cross(k, &h)).map(Vec::len).collect();
        if blockers.is_empty() {
            kept.push(h);
        } else {
            if blockers.iter().max().is_some_and(|&m| h.len() + 1 >= m) {
                out.ambiguous.push(h[0]);
            }
            out.crossing.push(h);
        }
    }
    // Branched loops: a released hairpin whose loop's only paired nucleotides are one half of
    // a kept helix of a loop's length, which crosses it.
    let owner: std::collections::HashMap<usize, usize> = kept
        .iter()
        .enumerate()
        .flat_map(|(k, h)| h.iter().flat_map(move |&(i, j)| [(i, k), (j, k)]))
        .collect();
    for h in &out.crossing {
        let (p, q) = *h.last().expect("non-empty");
        let inner: std::collections::HashSet<usize> =
            (p + 1..q).filter_map(|x| owner.get(&x).copied()).collect();
        let branched = h.len() >= LOOP_FROM_FRAMES_MIN_BP
            && inner.len() == 1
            && inner.iter().all(|&k| loop_bp.contains(&kept[k].len()) && cross(&kept[k], h));
        if branched && !out.ambiguous.contains(&h[0]) {
            out.ambiguous.push(h[0]);
        }
    }
    out.stems = kept.into_iter().flatten().collect();
    out.stems.sort_unstable();
    out.crossing.sort();
    out.ambiguous.sort_unstable();
    out
}

/// Where an inferred loop came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoopSource {
    /// A Watson-Crick run between nucleotides no stem holds.
    Sequence,
    /// A helix drawn closed that crosses the stems.
    Frames,
    /// Two halves neither drawn paired nor found by sequence, read from where they sit and
    /// that they are drawn together ([`crate::io::kl_context::context_loops`]).
    Context,
    /// A Watson-Crick run with more than one free partner, taken because it is the only one
    /// of them drawn closed ([`settle_by_drawing`]).
    Drawn,
}

impl LoopSource {
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Sequence => "sequence",
            Self::Frames => "frames",
            Self::Context => "context",
            Self::Drawn => "sequence, the one partner drawn closed",
        }
    }
}

/// A kissing loop found without an annotation: `fwd` pairs antiparallel with `rev`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InferredLoop {
    /// First and last nucleotide of the 5' half, inclusive.
    pub fwd: (usize, usize),
    /// First and last nucleotide of the 3' half, inclusive.
    pub rev: (usize, usize),
    pub source: LoopSource,
}

impl InferredLoop {
    /// The loop's pairs, `(fwd first, rev last)` inward.
    #[must_use]
    pub fn pairs(&self) -> Vec<(usize, usize)> {
        (0..=self.fwd.1 - self.fwd.0).map(|k| (self.fwd.0 + k, self.rev.1 - k)).collect()
    }
}

/// A loop's two halves, `(fwd, rev)`, inclusive.
pub type Halves = ((usize, usize), (usize, usize));

/// [`loops`], and the sequence runs left out because a half had more than one free partner.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LoopSearch {
    pub loops: Vec<InferredLoop>,
    /// Runs no drawn helix accounts for whose halves pair equally elsewhere, longest first.
    pub ambiguous: Vec<Halves>,
}

/// Kissing loops among the nucleotides `stems` and `reserved` leave free: Watson-Crick runs of
/// `min_bp` to `max_bp` pairs first (longest first, a longer run cut at `max_bp`), then every
/// `crossing` helix of at least [`LOOP_FROM_FRAMES_MIN_BP`] pairs whose nucleotides are still
/// free. `reserved` (empty for none) holds nucleotides named as connector sites. Sorted by the
/// 5' half.
#[must_use]
pub fn loops(
    seq: &[char],
    stems: &[(usize, usize)],
    crossing: &[Vec<(usize, usize)>],
    linked: &[bool],
    reserved: &[usize],
    min_bp: usize,
    max_bp: usize,
) -> Vec<InferredLoop> {
    loop_search(seq, stems, crossing, linked, reserved, min_bp, max_bp).loops
}

/// Halves whose centroids are drawn closer than this are drawn as a closed loop, nm. A closed
/// loop's halves sit about 0.5-0.7 nm apart; the other partners of a stamped sequence, 10 nm
/// and more.
pub const DRAWN_CLOSED_NM: f64 = 1.0;

/// Settle [`LoopSearch::ambiguous`] runs by the drawing: a run whose halves are drawn closed
/// (`drawn_nm` under [`DRAWN_CLOSED_NM`]) is taken when no run it shares a nucleotide with is
/// also drawn closed. Returns the loops taken, sorted by the 5' half, and the runs geometry
/// does not decide, in their input order: a taken run's rivals are dropped, and the rest
/// stay ambiguous.
#[must_use]
pub fn settle_by_drawing(
    ambiguous: &[Halves],
    drawn_nm: impl Fn(Halves) -> f64,
) -> (Vec<InferredLoop>, Vec<Halves>) {
    let overlap = |a: (usize, usize), b: (usize, usize)| a.0 <= b.1 && b.0 <= a.1;
    let rivals = |x: Halves, y: Halves| {
        x != y && (overlap(x.0, y.0) || overlap(x.0, y.1) || overlap(x.1, y.0) || overlap(x.1, y.1))
    };
    let closed: Vec<bool> = ambiguous.iter().map(|&h| drawn_nm(h) < DRAWN_CLOSED_NM).collect();
    let taken: Vec<Halves> = ambiguous
        .iter()
        .enumerate()
        .filter(|&(k, &h)| {
            closed[k] && !ambiguous.iter().zip(&closed).any(|(&g, &c)| c && rivals(h, g))
        })
        .map(|(_, &h)| h)
        .collect();
    let left = ambiguous
        .iter()
        .copied()
        .filter(|&h| !taken.contains(&h) && !taken.iter().any(|&t| rivals(h, t)))
        .collect();
    let mut loops: Vec<InferredLoop> = taken
        .iter()
        .map(|&(fwd, rev)| InferredLoop { fwd, rev, source: LoopSource::Drawn })
        .collect();
    loops.sort_by_key(|l| l.fwd);
    (loops, left)
}

/// [`loops`] with the ambiguous runs it left out.
#[must_use]
pub fn loop_search(
    seq: &[char],
    stems: &[(usize, usize)],
    crossing: &[Vec<(usize, usize)>],
    linked: &[bool],
    reserved: &[usize],
    min_bp: usize,
    max_bp: usize,
) -> LoopSearch {
    let n = seq.len();
    let mut used = vec![false; n];
    for &k in reserved {
        if k < n {
            used[k] = true;
        }
    }
    for &(i, j) in stems {
        used[i] = true;
        used[j] = true;
    }
    let free = |used: &[bool], k: usize| {
        k < n && !used[k] && matches!(seq[k].to_ascii_uppercase(), 'A' | 'C' | 'G' | 'U')
    };
    let mut runs: Vec<(usize, usize, usize)> = Vec::new();
    for i in 0..n {
        if !free(&used, i) {
            continue;
        }
        for j in (i + 1)..n {
            if !free(&used, j) || !watson_crick(seq[i], seq[j]) {
                continue;
            }
            // Only maximal runs: the pair outside (i - 1, j + 1) does not continue this one.
            let outer = i >= 1
                && j + 1 < n
                && joined(linked, i - 1)
                && joined(linked, j)
                && free(&used, i - 1)
                && free(&used, j + 1)
                && watson_crick(seq[i - 1], seq[j + 1]);
            if outer {
                continue;
            }
            let mut len = 0;
            while i + len < j - len
                && free(&used, i + len)
                && free(&used, j - len)
                && watson_crick(seq[i + len], seq[j - len])
                && (len == 0 || (joined(linked, i + len - 1) && joined(linked, j - len)))
            {
                len += 1;
            }
            // The two halves must be apart: a hairpin between them, or separate strands.
            let gap_ok = j - len + 1 > i + len + MIN_HAIRPIN_LOOP || !same_strand(linked, i, j);
            if len >= min_bp && gap_ok {
                runs.push((len, i, j));
            }
        }
    }
    runs.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    let all: Vec<Halves> = runs
        .iter()
        .map(|&(len, i, j)| {
            let len = len.min(max_bp);
            ((i, i + len - 1), (j + 1 - len, j))
        })
        .collect();
    // Candidate runs, non-overlapping, longest first: `(fwd, rev)` halves, inclusive.
    let mut taken = used.clone();
    let mut cand: Vec<Halves> = Vec::new();
    for (len, i, j) in runs {
        let len = len.min(max_bp);
        let span: Vec<usize> = (i..i + len).chain(j + 1 - len..=j).collect();
        if span.iter().any(|&k| taken[k]) {
            continue;
        }
        for &k in &span {
            taken[k] = true;
        }
        cand.push(((i, i + len - 1), (j + 1 - len, j)));
    }
    let near = |a: (usize, usize), b: (usize, usize)| {
        a.0 <= b.1 + REGISTER_REACH && b.0 <= a.1 + REGISTER_REACH
    };
    let span_of =
        |f: (usize, usize), r: (usize, usize)| (f.0..=f.1).chain(r.0..=r.1).collect::<Vec<usize>>();
    let mut out = Vec::new();
    let mut drawn: Vec<&Vec<(usize, usize)>> =
        crossing.iter().filter(|h| h.len() >= LOOP_FROM_FRAMES_MIN_BP).collect();
    drawn.sort_by(|a, b| b.len().cmp(&a.len()).then(a[0].cmp(&b[0])));
    for h in drawn {
        let (first, last) = (h[0], *h.last().expect("non-empty"));
        let (hf, hr) = ((first.0, last.0), (last.1, first.1));
        let reg = cand
            .iter()
            .position(|&(f, r)| (near(f, hf) && near(r, hr)) || (near(f, hr) && near(r, hf)));
        let (f, r, source) = match reg {
            Some(k) => (cand[k].0, cand[k].1, LoopSource::Sequence),
            None => (hf, hr, LoopSource::Frames),
        };
        let span = span_of(f, r);
        if span.iter().any(|&k| used[k]) {
            continue;
        }
        for &k in &span {
            used[k] = true;
        }
        out.push(InferredLoop { fwd: f, rev: r, source });
    }
    // Loops drawn open: a run whose halves have no other free partner among the runs left.
    let overlap = |a: (usize, usize), b: (usize, usize)| a.0 <= b.1 && b.0 <= a.1;
    let free_run = |used: &[bool], (f, r): Halves| span_of(f, r).iter().all(|&x| !used[x]);
    let live: Vec<Halves> = all.iter().copied().filter(|&h| free_run(&used, h)).collect();
    let mut ambiguous = Vec::new();
    for &(f, r) in &live {
        if !free_run(&used, (f, r)) {
            continue;
        }
        let rival = live.iter().any(|&(g, q)| {
            let same = overlap(f, g) && overlap(r, q);
            !same && (overlap(f, g) || overlap(f, q) || overlap(r, g) || overlap(r, q))
        });
        if rival {
            ambiguous.push((f, r));
            continue;
        }
        for x in span_of(f, r) {
            used[x] = true;
        }
        out.push(InferredLoop { fwd: f, rev: r, source: LoopSource::Sequence });
    }
    out.sort_by_key(|l| l.fwd);
    LoopSearch { loops: out, ambiguous }
}

/// A dot-bracket string: stems as `()`, loops on `[]`, `{}`, `<>` (a loop goes on the first
/// level where it crosses no loop already placed), `&` after the last nucleotide of each
/// strand but the last.
#[must_use]
pub fn dot_bracket(
    n: usize,
    stems: &[(usize, usize)],
    loops: &[InferredLoop],
    linked: &[bool],
) -> String {
    let mut db = vec!['.'; n];
    for &(i, j) in stems {
        db[i] = '(';
        db[j] = ')';
    }
    const LEVELS: [(char, char); 4] = [('[', ']'), ('{', '}'), ('<', '>'), ('A', 'a')];
    let mut placed: Vec<Vec<Vec<(usize, usize)>>> = vec![Vec::new(); LEVELS.len()];
    for l in loops {
        let p = l.pairs();
        let lv = (0..LEVELS.len())
            .find(|&v| !placed[v].iter().any(|q| cross(q, &p)))
            .unwrap_or(LEVELS.len() - 1);
        for &(i, j) in &p {
            db[i] = LEVELS[lv].0;
            db[j] = LEVELS[lv].1;
        }
        placed[lv].push(p);
    }
    let mut s = String::with_capacity(n + 8);
    for (i, c) in db.into_iter().enumerate() {
        s.push(c);
        if i + 1 < n && !joined(linked, i) {
            s.push('&');
        }
    }
    s
}

#[cfg(test)]
#[path = "../tests/io_infer.rs"]
mod tests;
