//! Synthetic design files for tests: a complete `.dat`/`.txt`/`_forces.txt` triple
//! written into a scratch directory, with no dependence on a design registry.
//!
//! Geometry comes from [`rnatwine_core::model::helixfit::ideal_duplex`] under
//! [`HelixParams::default`] (oxDNA units); designs are single-molecule, so kissing-loop
//! indices address the dot-bracket directly.
//!
//! Long-form notes: docs/fixture.md
use std::path::{Path, PathBuf};

use rnatwine_core::geom::sub;
use rnatwine_core::linalg::{add, cross};
use rnatwine_core::model::helixfit::{ideal_duplex, strand_step_nm, HelixParams};
use rnatwine_core::units::{CROSSOVER_REST_NM, OXU_TO_NM};

/// Base pairs in each stem flanking a loop block.
pub const STEM_BP: usize = 8;
/// Base pairs in a loop block.
pub const LOOP_BP: usize = 6;

/// What the `Pseudoknots info` dict says about the first kissing loop. The dropped variants
/// are the same design with the entry gone rather than half stated: the model a
/// half-declaration must not differ from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Declare {
    /// Both halves of both entries: an ordinary design.
    Both,
    /// The first entry's `ind_rev` blanked, its dot-bracket left intact, so the range
    /// keeps the partner the structure gives it.
    HalfFirst,
    /// As [`Self::HalfFirst`], and the brackets over the declared range removed, so the
    /// range has no partner anywhere: the loop points out of the design.
    HalfFirstExternal,
    /// The first entry absent from the dict, dot-bracket intact.
    DropFirst,
    /// The first entry absent from the dict, and its range unbracketed.
    DropFirstExternal,
}

impl Declare {
    /// Whether the brackets over the first entry's range are removed.
    #[must_use]
    pub fn is_external(self) -> bool {
        matches!(self, Self::HalfFirstExternal | Self::DropFirstExternal)
    }

    /// The same declaration with the first entry dropped rather than half stated.
    #[must_use]
    pub fn dropped(self) -> Self {
        if self.is_external() {
            Self::DropFirstExternal
        } else {
            Self::DropFirst
        }
    }
}

/// A written design and the indices a caller needs to assert against it.
#[derive(Debug, Clone)]
pub struct Fixture {
    /// The scratch directory holding the three files.
    pub dir: PathBuf,
    /// The oxDNA configuration.
    pub dat: PathBuf,
    /// The mutual-trap pair list.
    pub forces: PathBuf,
    /// The `Sequence`/`Structure`/`Pseudoknots info` export.
    pub txt: PathBuf,
    pub n_nt: usize,
    /// Every declared pair, ascending.
    pub pairs: Vec<(usize, usize)>,
    /// The dot-bracket as written.
    pub structure: String,
    /// The sequence as written.
    pub sequence: String,
    /// Loop keys in dict order.
    pub keys: Vec<String>,
    /// Per key, the `(ind_fwd, ind_rev)` ranges the dict declares, inclusive.
    pub ranges: Vec<((usize, usize), (usize, usize))>,
}

impl Fixture {
    /// The forward range of the entry the [`Declare`] variants blank.
    #[must_use]
    pub fn first_range(&self) -> (usize, usize) {
        self.ranges[0].0
    }

    /// The key of the entry the [`Declare`] variants blank.
    #[must_use]
    pub fn first_key(&self) -> &str {
        &self.keys[0]
    }
}

/// A scratch directory the caller owns, cleared on the way in so a stale fixture cannot
/// look like a result. Named for the calling thread as well (the test, under the test
/// harness), so two tests that build the same fixture in parallel never share a folder.
#[must_use]
pub fn scratch(tag: &str) -> PathBuf {
    let who = std::thread::current().name().map(|n| n.replace("::", "-")).unwrap_or_default();
    let d = std::env::temp_dir().join(format!("rnatwine-fixture-{tag}-{who}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

/// Unpaired nucleotides closing each hairpin turn. With none, the turn would be a step one
/// rung long, the crossover classifier's own threshold, leaving the fixture's edge classes
/// resting on round-off.
pub const TURN_NT: usize = 2;

/// One helix: a duplex of `n_bp` ideal base pairs under a rigid placement. `flip` turns it
/// end for end and `azimuth` rotates it about its axis, so two pieces can sit antiparallel
/// with the two sites the chain joins facing each other.
struct Piece {
    n_bp: usize,
    flip: bool,
    azimuth: f64,
    offset: [f64; 3],
}

impl Piece {
    /// The two strands' site coordinates, nm, in ascending base-pair order.
    fn coords(&self) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let (a, b) = ideal_duplex(self.n_bp, HelixParams::default()).expect("n_bp >= 1");
        (a.iter().map(|v| self.place(v)).collect(), b.iter().map(|v| self.place(v)).collect())
    }

    /// Place one canonical coordinate: azimuth about the helix axis, then the end-for-end
    /// turn, then the offset.
    fn place(&self, v: &[f64; 3]) -> [f64; 3] {
        let (c, s) = (self.azimuth.cos(), self.azimuth.sin());
        let (x, y) = (v[0] * c - v[1] * s, v[0] * s + v[1] * c);
        let (y, z) = if self.flip { (-y, -v[2]) } else { (y, v[2]) };
        [x + self.offset[0], y + self.offset[1], z + self.offset[2]]
    }

    /// The axis direction, which the chain climbs on strand A.
    fn axis(&self) -> [f64; 3] {
        [0.0, 0.0, if self.flip { -1.0 } else { 1.0 }]
    }
}

/// The unpaired turn closing a hairpin: `n` sites on a circular arc from `a` to `b` bulging
/// along `out`, every step exactly one ideal strand step (the half-angle is solved for the
/// model's own step length). A chord too long for `n` steps leaves the sites on the
/// straight chord.
fn turn_sites(a: [f64; 3], b: [f64; 3], out: [f64; 3], n: usize) -> Vec<[f64; 3]> {
    let want = strand_step_nm(HelixParams::default());
    let chord = norm(sub(b, a));
    let u = unit(sub(b, a));
    // The bulge direction, perpendicular to the chord.
    let w = unit(sub(out, scale(u, dot(out, u))));
    let straight =
        || (1..=n).map(|k| add(a, scale(sub(b, a), k as f64 / (n + 1) as f64))).collect();
    let ratio = chord / want;
    if ratio.is_nan() || ratio >= (n + 1) as f64 {
        return straight();
    }
    // `sin(theta) / sin(theta / (n+1))` falls from `n+1` at zero to zero at pi, so bisect.
    let f = |t: f64| t.sin() / (t / (n + 1) as f64).sin();
    let (mut lo, mut hi) = (1e-9, std::f64::consts::PI);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > ratio {
            lo = mid
        } else {
            hi = mid
        }
    }
    let theta = 0.5 * (lo + hi);
    let r = chord / (2.0 * theta.sin());
    let centre = sub(add(a, scale(sub(b, a), 0.5)), scale(w, r * theta.cos()));
    (1..=n)
        .map(|k| {
            let phi = -theta + 2.0 * theta * k as f64 / (n + 1) as f64;
            add(centre, add(scale(w, r * phi.cos()), scale(u, r * phi.sin())))
        })
        .collect()
}

/// Where each design's kissing loops sit and how their pairs are annotated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Loops {
    /// One loop per helix, closed at the built geometry. `traps` says whether the loop's own
    /// pairs appear in the forces file.
    Closed {
        /// Whether the loop pairs carry mutual traps.
        traps: bool,
    },
    /// One loop declared between the two helices, so its halves are built a helix
    /// separation apart: open at build, and far from wherever its cage is laid.
    OpenAcrossHelices,
    /// Two loops declared between the two helices, each pairing a block of one helix with a
    /// block of the other, side by side: two clasps sealing one seam, as a triangle's corner
    /// loops do.
    TwoOpenAcrossHelices,
}

/// What to write.
#[derive(Debug, Clone, Copy)]
pub struct Plan {
    /// Base pairs in each stem flanking a loop block.
    pub stem_bp: usize,
    /// Base pairs in a loop block.
    pub loop_bp: usize,
    /// What the dict says about the first entry.
    pub declare: Declare,
    /// Where the loops sit.
    pub loops: Loops,
}

impl Default for Plan {
    fn default() -> Self {
        Self {
            stem_bp: STEM_BP,
            loop_bp: LOOP_BP,
            declare: Declare::Both,
            loops: Loops::Closed { traps: true },
        }
    }
}

/// Two helices side by side, each carrying one loop block between two stems. The pieces are
/// antiparallel with their open ends adjacent, so the step joining them is one crossover rest
/// length.
#[must_use]
pub fn two_loops(tag: &str, d: Declare) -> Fixture {
    write(tag, &Plan { declare: d, ..Plan::default() })
}

/// [`two_loops`] with the loop pairs left out of the forces file, so the loop's rungs
/// were never stack edges and the cage has nothing of its own to replace.
#[must_use]
pub fn two_loops_without_loop_traps(tag: &str) -> Fixture {
    write(tag, &Plan { loops: Loops::Closed { traps: false }, ..Plan::default() })
}

/// One loop declared across the two helices, open at the built geometry.
#[must_use]
pub fn one_open_loop(tag: &str) -> Fixture {
    write(tag, &Plan { loops: Loops::OpenAcrossHelices, ..Plan::default() })
}

/// Two loops declared across the two helices, both open at the built geometry.
#[must_use]
pub fn two_open_loops(tag: &str) -> Fixture {
    write(tag, &Plan { loops: Loops::TwoOpenAcrossHelices, ..Plan::default() })
}

/// Base pairs in each duplex of [`double_nick`].
pub const NICKED_DUPLEX_BP: usize = 4;

/// Axis-to-axis distance of [`double_nick`]'s two duplexes, nm: side by side, well clear of
/// stacking.
pub const DOUBLE_NICK_SEP_NM: f64 = 3.0;

/// Two duplexes side by side on parallel axes, four strands, numbered so the base pairs run on
/// from one duplex into the other: strand 1 climbs duplex X, strand 2 climbs duplex Y, strand 3
/// comes back down Y and strand 4 down X. The dot-bracket reads `((((&((((&))))&))))`, so a
/// segmenter grouping pairs by number alone sees one stack in which both strands end at one
/// step. Strand boundaries come from the dot-bracket's separators; there is no topology file.
#[must_use]
pub fn double_nick(tag: &str) -> Fixture {
    let dir = scratch(tag);
    let name = "fixture";
    let n = NICKED_DUPLEX_BP;
    let x = Piece { n_bp: n, flip: false, azimuth: 0.0, offset: [0.0; 3] };
    let y = Piece { n_bp: n, flip: false, azimuth: 0.0, offset: [DOUBLE_NICK_SEP_NM, 0.0, 0.0] };
    let (xa, xb) = x.coords();
    let (ya, yb) = y.coords();
    let up = x.axis();
    let down = scale(up, -1.0);
    // Strand B of each duplex runs 5'->3' in descending base-pair order.
    let runs: [(Vec<[f64; 3]>, [f64; 3]); 4] = [
        (xa, up),
        (ya, up),
        (yb.into_iter().rev().collect(), down),
        (xb.into_iter().rev().collect(), down),
    ];
    let mut pos_nm: Vec<[f64; 3]> = Vec::with_capacity(4 * n);
    let mut axis: Vec<[f64; 3]> = Vec::with_capacity(4 * n);
    for (sites, dir_axis) in runs {
        axis.extend(std::iter::repeat_n(dir_axis, sites.len()));
        pos_nm.extend(sites);
    }
    // X pairs strand 1 with strand 4, Y strand 2 with strand 3.
    let mut pairs: Vec<(usize, usize)> =
        (0..n).map(|k| (k, 4 * n - 1 - k)).chain((0..n).map(|k| (n + k, 3 * n - 1 - k))).collect();
    pairs.sort_unstable();

    let mut seq = vec!['A'; 4 * n];
    for (m, &(i, j)) in pairs.iter().enumerate() {
        let (a, b) = if m % 2 == 0 { ('G', 'C') } else { ('A', 'U') };
        seq[i] = a;
        seq[j] = b;
    }
    let strand = |k: usize| -> String { seq[k * n..(k + 1) * n].iter().collect() };
    let sequence = (0..4).map(strand).collect::<Vec<_>>().join("&");
    let (open, close) = ("(".repeat(n), ")".repeat(n));
    let structure = [open.clone(), open, close.clone(), close].join("&");

    let dat = dir.join(format!("{name}.dat"));
    std::fs::write(&dat, dat_text(&pos_nm, &axis, &pairs)).expect("fixture dat");
    let forces = dir.join(format!("{name}_forces.txt"));
    std::fs::write(&forces, forces_text(&pairs)).expect("fixture forces");
    let txt = dir.join(format!("{name}.txt"));
    std::fs::write(
        &txt,
        format!(
            ">{name}\nSequence:\n{sequence}\nStructure:\n{structure}\nPseudoknots info:\n{{}}\n"
        ),
    )
    .expect("fixture txt");

    Fixture {
        dir,
        dat,
        forces,
        txt,
        n_nt: 4 * n,
        pairs,
        structure,
        sequence,
        keys: Vec::new(),
        ranges: Vec::new(),
    }
}

/// The design shapes a solve test picks from, by label: `"open"` for a loop built far from
/// its cage, `"bare"` for a closed loop whose pairs were never annotated, anything else for a
/// closed, fully annotated design. One naming scheme, so two tests never share scratch files.
#[must_use]
pub fn labelled(tag: &str, label: &str) -> Fixture {
    let tag = format!("{tag}-{label}");
    match label {
        "open" => one_open_loop(&tag),
        "two_open" => two_open_loops(&tag),
        "bare" => two_loops_without_loop_traps(&tag),
        _ => two_loops(&tag, Declare::Both),
    }
}

/// Write a design to a scratch directory of its own.
#[must_use]
pub fn write(tag: &str, plan: &Plan) -> Fixture {
    assert!(plan.stem_bp > 0 && plan.loop_bp > 0, "a stem and a loop are both at least one pair");
    write_design(&scratch(tag), "fixture", plan)
}

/// Write the three files into `dir` and return what a caller asserts against.
fn write_design(dir: &Path, name: &str, plan: &Plan) -> Fixture {
    let Plan { stem_bp, loop_bp, declare: d, loops } = *plan;
    std::fs::create_dir_all(dir).expect("fixture dir");
    let l_bp = 2 * stem_bp + loop_bp;
    let per_piece = 2 * l_bp + TURN_NT;

    // Piece 1 at the origin, turned so the site the chain leaves faces +x; piece 2 end for end
    // and a half turn round, so the step between them is a crossover's length.
    let hp = HelixParams::default();
    let sep = 2.0 * hp.r_bb + CROSSOVER_REST_NM;
    let pieces = [
        Piece { n_bp: l_bp, flip: false, azimuth: -hp.delta, offset: [0.0; 3] },
        Piece { n_bp: l_bp, flip: true, azimuth: std::f64::consts::PI, offset: [sep, 0.0, 0.0] },
    ];

    // Chain order per piece: strand A 5'->3' up the helix, the unpaired turn at the far
    // end, then strand B back down. Strand B is antiparallel, so its 5'->3' run is
    // descending base-pair order.
    let mut pos_nm: Vec<[f64; 3]> = Vec::with_capacity(2 * per_piece);
    let mut axis: Vec<[f64; 3]> = Vec::with_capacity(2 * per_piece);
    for p in &pieces {
        let (a, b) = p.coords();
        let up = p.axis();
        let down = scale(up, -1.0);
        pos_nm.extend(a.iter().copied());
        axis.extend(std::iter::repeat_n(up, l_bp));
        let turn = turn_sites(a[l_bp - 1], b[l_bp - 1], up, TURN_NT);
        axis.extend(std::iter::repeat_n(up, turn.len()));
        pos_nm.extend(turn);
        pos_nm.extend(b.iter().rev().copied());
        axis.extend(std::iter::repeat_n(down, l_bp));
    }

    // Declared pairs: site `k` of strand A pairs site `k` of strand B, at `per_piece - 1 - k`.
    // A loop block's own pairs are annotated only when the loops are closed and the export wrote
    // traps for them; an open loop's halves pair each other.
    let loop_traps = matches!(loops, Loops::Closed { traps: true });
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for pi in 0..pieces.len() {
        let off = pi * per_piece;
        for k in 0..l_bp {
            let in_loop = (stem_bp..stem_bp + loop_bp).contains(&k);
            if in_loop && !loop_traps {
                continue;
            }
            pairs.push((off + k, off + per_piece - 1 - k));
        }
    }
    pairs.sort_unstable();

    // The dot-bracket. Stems take the primary layer; each loop block takes a pseudoknot layer of
    // its own. A closed loop's halves pair inside one helix; the open loop's halves are the same
    // pair spanning both, which puts them a helix separation apart.
    let open = matches!(loops, Loops::OpenAcrossHelices);
    let two_open = matches!(loops, Loops::TwoOpenAcrossHelices);
    let pk = [('[', ']'), ('{', '}')];
    let mut structure = String::new();
    for pi in 0..pieces.len() {
        let (fwd_ch, rev_ch) = if two_open {
            // Two layers across both pieces: the first piece opens both, the second closes.
            if pi == 0 {
                ('[', '{')
            } else {
                ('}', ']')
            }
        } else if open {
            // One layer across both pieces: the first piece opens it, the second closes.
            if pi == 0 {
                ('[', '.')
            } else {
                ('.', ']')
            }
        } else {
            pk[pi]
        };
        structure.push_str(&"(".repeat(stem_bp));
        structure.push_str(&String::from(fwd_ch).repeat(loop_bp));
        structure.push_str(&"(".repeat(stem_bp));
        structure.push_str(&".".repeat(TURN_NT));
        structure.push_str(&")".repeat(stem_bp));
        structure.push_str(&String::from(rev_ch).repeat(loop_bp));
        structure.push_str(&")".repeat(stem_bp));
    }

    // Loop ranges, in chain indices.
    let mut keys: Vec<String> = Vec::new();
    let mut ranges: Vec<((usize, usize), (usize, usize))> = Vec::new();
    let (f0, f1) = (stem_bp, stem_bp + loop_bp - 1);
    // The partners of a forward range descend: a range runs from the partner of the last
    // forward site to the partner of the first.
    let rev_of = |off: usize| (off + per_piece - 1 - f1, off + per_piece - 1 - f0);
    if two_open {
        keys.push("loop1".to_string());
        ranges.push(((f0, f1), rev_of(per_piece)));
        keys.push("loop2".to_string());
        ranges.push(((per_piece + f0, per_piece + f1), rev_of(0)));
    } else if open {
        keys.push("loop1".to_string());
        ranges.push(((f0, f1), rev_of(per_piece)));
    } else {
        for pi in 0..pieces.len() {
            let off = pi * per_piece;
            keys.push(format!("loop{}", pi + 1));
            ranges.push(((off + f0, off + f1), rev_of(off)));
        }
    }

    // A pair-consistent sequence, so an export that reads it emits Watson-Crick pairs.
    let mut seq = vec!['A'; 2 * per_piece];
    for (n, &(i, j)) in pairs.iter().enumerate() {
        let (x, y) = if n % 2 == 0 { ('G', 'C') } else { ('A', 'U') };
        seq[i] = x;
        seq[j] = y;
    }
    let sequence: String = seq.into_iter().collect();

    let structure = if d.is_external() { unbracket(&structure, ranges[0].0) } else { structure };
    let dict = pk_dict(&keys, &ranges, d);

    let dat = dir.join(format!("{name}.dat"));
    std::fs::write(&dat, dat_text(&pos_nm, &axis, &pairs)).expect("fixture dat");
    let forces = dir.join(format!("{name}_forces.txt"));
    std::fs::write(&forces, forces_text(&pairs)).expect("fixture forces");
    let txt = dir.join(format!("{name}.txt"));
    std::fs::write(
        &txt,
        format!(
            ">{name}\nSequence:\n{sequence}\nStructure:\n{structure}\nPseudoknots info:\n{dict}\n"
        ),
    )
    .expect("fixture txt");

    Fixture {
        dir: dir.to_path_buf(),
        dat,
        forces,
        txt,
        n_nt: 2 * per_piece,
        pairs,
        structure,
        sequence,
        keys,
        ranges,
    }
}

/// A loop's two halves, `(fwd, rev)`, as inclusive index ranges.
type LoopHalves = ((usize, usize), (usize, usize));

/// The `Pseudoknots info` literal, in the export's own Python dict syntax.
fn pk_dict(keys: &[String], ranges: &[LoopHalves], d: Declare) -> String {
    let entries: Vec<String> = keys
        .iter()
        .zip(ranges)
        .enumerate()
        .filter(|&(n, _)| !(n == 0 && matches!(d, Declare::DropFirst | Declare::DropFirstExternal)))
        .map(|(n, (key, &(fwd, rev)))| {
            let half = n == 0 && matches!(d, Declare::HalfFirst | Declare::HalfFirstExternal);
            let rev = if half { String::new() } else { format!("({}, {})", rev.0, rev.1) };
            format!(
                "'{key}': {{'ind_fwd': [({}, {})], 'ind_rev': [{rev}], 'E': -20.0, 'dE': 1.0}}",
                fwd.0, fwd.1
            )
        })
        .collect();
    format!("{{{}}}", entries.join(", "))
}

/// Replace every bracket over `[lo, hi]` with `.`, so no layer pairs that range.
fn unbracket(structure: &str, (lo, hi): (usize, usize)) -> String {
    structure.chars().enumerate().map(|(i, c)| if i >= lo && i <= hi { '.' } else { c }).collect()
}

/// The configuration file: three-line header, then one row per nucleotide. `a1` points to
/// the partner and `a3` along the axis, orthogonal, so a writer has nothing to repair.
fn dat_text(pos_nm: &[[f64; 3]], axis: &[[f64; 3]], pairs: &[(usize, usize)]) -> String {
    let mut partner: Vec<Option<usize>> = vec![None; pos_nm.len()];
    for &(i, j) in pairs {
        partner[i] = Some(j);
        partner[j] = Some(i);
    }
    // A box comfortably larger than the design, so no wrap applies.
    let extent = pos_nm.iter().flat_map(|p| p.iter().map(|x| x.abs())).fold(0.0f64, f64::max);
    let box_oxu = (extent / OXU_TO_NM) * 4.0 + 20.0;
    let mut s = format!("t = 0\nb = {box_oxu} {box_oxu} {box_oxu}\nE = 0 0 0\n");
    for (i, p) in pos_nm.iter().enumerate() {
        let a3 = axis[i];
        let a1 = match partner[i] {
            Some(j) => unit(sub(pos_nm[j], *p)),
            // An unpaired site still needs a frame: point it away from the axis.
            None => unit(cross(a3, [0.0, 0.0, 1.0])),
        };
        // Orthogonalise against the axis, so `a1 . a3` is zero to round-off.
        let a1 = unit(sub(a1, scale(a3, dot(a1, a3))));
        let c = [p[0] / OXU_TO_NM, p[1] / OXU_TO_NM, p[2] / OXU_TO_NM];
        s.push_str(&format!(
            "{} {} {} {} {} {} {} {} {} 0 0 0 0 0 0\n",
            c[0], c[1], c[2], a1[0], a1[1], a1[2], a3[0], a3[1], a3[2]
        ));
    }
    s
}

/// The external-forces file: one mutual trap per particle of each declared pair.
fn forces_text(pairs: &[(usize, usize)]) -> String {
    let mut s = String::new();
    for &(i, j) in pairs {
        for (a, b) in [(i, j), (j, i)] {
            s.push_str(&format!(
                "{{\ntype = mutual_trap\nparticle = {a}\nref_particle = {b}\nstiff = 1.0\nr0 = 1.2\nPBC = 1\n}}\n"
            ));
        }
    }
    s
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = dot(a, a).sqrt();
    if n > 0.0 {
        scale(a, 1.0 / n)
    } else {
        [1.0, 0.0, 0.0]
    }
}

#[cfg(test)]
#[path = "tests/fixture.rs"]
mod tests;
