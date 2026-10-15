//! Which kissing-loop architecture a crossing helix is, read from where its two halves sit
//! among the stems: ROAD's motif table, the context each architecture is designed in.
//!
//! A half is described by the unpaired run that holds it, bounded by the nearest stem-paired
//! nucleotide on each side: whether those two pair each other (a hairpin loop), the run's
//! length, the half's offset from its 5' end and the unpaired tail after it, and how many
//! pairs run on outward from each boundary in the same direction. The architectures:
//!
//! | class | half | ROAD |
//! |---|---|---|
//! | 180KL | 9-nt hairpin loop, closing stem of 2 or more, kissing at loop positions 3-8 | `((..[[[[[[.))` |
//! | 120KL | 7-nt hairpin loop, closing stem of 1 or more, all seven kissing | `([[[[[[[)` |
//! | bKL | a 180KL half with a 7-nt strand between same-direction runs of 2 or more, 6 kissing then 1 | `))[[[[[[.))` |
//! | aKL | 9-nt strand between same-direction runs of 4 or more, 1 unpaired, 4 kissing, 4 unpaired | `((((.[[[[....((((` |
//! | hih | a 6-9 nt bulge strand ending in its 4 kissing nucleotides, with a 5-7 nt hairpin loop (stem of 2 or more) whose 4 kissing nucleotides have at most one unpaired after them | `((.....[[[[((` / `((..]]]].))` |
//!
//! Six crossing base pairs are not enough to say which: an H-type pseudoknot pairs a hairpin's
//! loop with a downstream strand and reads the same. A crossing helix fits a class, or it is
//! not a kissing loop and is released (an imported structure then locks it at its geometry,
//! [`crate::io::locks`]). Two repairs keep the rule from losing loops the input under-reads:
//! a hairpin loop exactly `2k` too long whose `k` outer nucleotides on each side can pair
//! gets those closing pairs back (a deposit's closing pair outside the pair tolerance), and two
//! halves whose runs both have a class's shape take that class's register (a loop drawn one
//! register off with undetermined bases), refused if a pair of determined bases is not
//! Watson-Crick.
//!
//! A bKL the sequence cannot find and the drawing does not pair (an input whose loop letters
//! were stamped from a motif template, not designed) is still read from its context: a 180KL
//! hairpin half and a bKL strand left over, drawn within [`CONTEXT_LOOP_DRAWN_NM`] at the bKL's
//! register, each the other's nearest, are a bKL ([`context_loops`]); the letters are not asked
//! to pair. Only the bKL: its strand, seven nucleotides between two same-direction helices,
//! occurs in no other architecture, whereas two 9-nt hairpins drawn this close are as often
//! two open 180KL halves side by side (two layers of an assembly) as a loop.
//!
//! Long-form notes: docs/pdb_import.md

use crate::io::infer::{InferredLoop, LoopSource};

/// The kissing-loop architectures ROAD designs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum KlClass {
    /// Two 9-nt hairpin loops kissing coaxially.
    Kl180,
    /// Two 7-nt hairpin loops kissing at about 120 degrees.
    Kl120,
    /// A 180KL hairpin half kissing a 7-nt strand in a kinked helix: the branched loop.
    Bkl,
    /// Two 9-nt strands kissing four pairs edge to edge.
    Akl,
    /// A bulge strand kissing a hairpin loop four pairs, the pRNA hand-in-hand motif
    /// (`kl_hih_motif`).
    Hih,
}

impl KlClass {
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Kl180 => "180KL",
            Self::Kl120 => "120KL",
            Self::Bkl => "bKL",
            Self::Akl => "aKL",
            Self::Hih => "hih",
        }
    }
}

/// The unpaired run holding one half of a crossing helix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HalfSite {
    /// Last stem-paired nucleotide before the run and first after it.
    pub bounds: (usize, usize),
    /// The two bounds pair each other.
    pub hairpin: bool,
    /// Unpaired nucleotides in the run, the half's included.
    pub len: usize,
    /// Run nucleotides before the half, and after it.
    pub off: usize,
    pub tail: usize,
    /// For a hairpin, its closing stem's pairs; otherwise the shorter of the two runs of
    /// same-direction pairs outward from the bounds, 0 when their directions differ.
    pub run: usize,
}

/// `(len, off, tail, min run)` of each class's half: hairpin halves, then strand halves.
const KL180_HALF: (usize, usize, usize, usize) = (9, 2, 1, 2);
const KL120_HALF: (usize, usize, usize, usize) = (7, 0, 0, 1);
const BKL_STRAND: (usize, usize, usize, usize) = (7, 0, 1, 2);
const AKL_STRAND: (usize, usize, usize, usize) = (9, 1, 4, 4);

/// A bKL's two halves drawn at most this far apart (centroids, nm) are drawn together. Over the
/// imports so far (965 loops found by sequence or drawn pairs, repeat imports of a design
/// included), 954 sit 0.59-1.37 nm apart; the other 11 are drawn open, one loop at 4.15 nm (two
/// imports) and three near 150 nm (three imports).
pub const CONTEXT_LOOP_DRAWN_NM: f64 = 1.5;

/// Closing pairs a hairpin may get back, at most.
pub const MAX_CLOSING_ADDED: usize = 2;

/// The run holding `half` (inclusive) under `partner` (`usize::MAX` for unpaired), walking
/// only along covalent steps (`linked[i]`: `i` joins `i + 1`); `None` when it reaches a strand
/// end first.
#[must_use]
pub fn half_site(half: (usize, usize), partner: &[usize], linked: &[bool]) -> Option<HalfSite> {
    let n = partner.len();
    let joined = |i: usize| linked.get(i).copied().unwrap_or(false);
    let paired = |i: usize| partner.get(i).is_some_and(|&p| p != usize::MAX);
    let mut p = half.0.checked_sub(1)?;
    loop {
        if !joined(p) {
            return None;
        }
        if paired(p) {
            break;
        }
        p = p.checked_sub(1)?;
    }
    let mut q = half.1 + 1;
    loop {
        if q >= n || !joined(q - 1) {
            return None;
        }
        if paired(q) {
            break;
        }
        q += 1;
    }
    let hairpin = partner[p] == q;
    let run = if hairpin {
        (1..).take_while(|&k| p >= k && partner.get(q + k) == Some(&(p - k))).count() + 1
    } else {
        let opens = |x: usize| partner[x] > x;
        if opens(p) == opens(q) {
            let out5 = (1..)
                .take_while(|&k| {
                    p >= k && paired(p - k) && joined(p - k) && opens(p - k) == opens(p)
                })
                .count();
            let out3 = (1..)
                .take_while(|&k| paired(q + k) && joined(q + k - 1) && opens(q + k) == opens(q))
                .count();
            1 + out5.min(out3)
        } else {
            0
        }
    };
    Some(HalfSite {
        bounds: (p, q),
        hairpin,
        len: q - p - 1,
        off: half.0 - p - 1,
        tail: q - half.1 - 1,
        run,
    })
}

fn fits(s: &HalfSite, hairpin: bool, shape: (usize, usize, usize, usize)) -> bool {
    s.hairpin == hairpin
        && (s.len, s.off, s.tail) == (shape.0, shape.1, shape.2)
        && s.run >= shape.3
}

/// Whether `s` is an aKL half: a 9-nt strand between same-direction runs of 4 or more pairs,
/// holding one unpaired nucleotide, the four kissing nucleotides and the 4-nt tail where the
/// A-minor run sits.
#[must_use]
pub fn is_akl_half(s: &HalfSite) -> bool {
    fits(s, false, AKL_STRAND)
}

/// Kissing nucleotides of a hand-in-hand half.
pub const HIH_KISSING: usize = 4;
/// Bulge-strand lengths of a hand-in-hand half, nt: the deposits' 6 to 9.
pub const HIH_STRAND_LEN: std::ops::RangeInclusive<usize> = 6..=9;
/// Hairpin-loop lengths of a hand-in-hand half, nt: the deposits' 5 to 7.
pub const HIH_HAIRPIN_LEN: std::ops::RangeInclusive<usize> = 5..=7;

/// Whether `s` is the strand half of a hand-in-hand loop: a bulge strand of 6-9 nt between
/// same-direction pairs whose last four nucleotides are the kissing ones.
#[must_use]
pub fn is_hih_strand_half(s: &HalfSite) -> bool {
    !s.hairpin
        && HIH_STRAND_LEN.contains(&s.len)
        && s.tail == 0
        && s.len == s.off + HIH_KISSING
        && s.run >= 1
}

/// Whether `s` is the hairpin half of a hand-in-hand loop: a hairpin loop of 5-7 nt on a
/// closing stem of 2 or more pairs, its four kissing nucleotides followed by at most one
/// unpaired nucleotide.
#[must_use]
pub fn is_hih_hairpin_half(s: &HalfSite) -> bool {
    s.hairpin
        && HIH_HAIRPIN_LEN.contains(&s.len)
        && s.tail <= 1
        && s.len == s.off + HIH_KISSING + s.tail
        && s.run >= 2
}

/// Whether two halves make a hand-in-hand loop, either way round.
#[must_use]
pub fn is_hih(f: &HalfSite, r: &HalfSite) -> bool {
    (is_hih_strand_half(f) && is_hih_hairpin_half(r))
        || (is_hih_hairpin_half(f) && is_hih_strand_half(r))
}

/// `s` in words, for a refusal: kind, length, offset, tail and run.
#[must_use]
pub fn describe(s: &HalfSite) -> String {
    format!(
        "{} of {} nt at offset {}, tail {}, run {}",
        if s.hairpin { "hairpin loop" } else { "strand" },
        s.len,
        s.off,
        s.tail,
        s.run
    )
}

/// The sites of a loop's two halves, `fwd` and `rev` (inclusive), on the stems `partner` and
/// the covalent steps `linked`; `None` for a half that runs to a strand end.
#[must_use]
pub fn loop_halves(
    fwd: (usize, usize),
    rev: (usize, usize),
    partner: &[usize],
    linked: &[bool],
) -> (Option<HalfSite>, Option<HalfSite>) {
    (half_site(fwd, partner, linked), half_site(rev, partner, linked))
}

/// The class two halves' sites make, if any, with the hand-in-hand class when `hih`
/// (`kl_hih_motif`).
#[must_use]
pub fn class_of_with(f: &HalfSite, r: &HalfSite, hih: bool) -> Option<KlClass> {
    class_of(f, r).or_else(|| (hih && is_hih(f, r)).then_some(KlClass::Hih))
}

/// The class two halves' sites make, if any.
#[must_use]
pub fn class_of(f: &HalfSite, r: &HalfSite) -> Option<KlClass> {
    let kl180 = |s: &HalfSite| fits(s, true, KL180_HALF);
    if kl180(f) && kl180(r) {
        return Some(KlClass::Kl180);
    }
    if fits(f, true, KL120_HALF) && fits(r, true, KL120_HALF) {
        return Some(KlClass::Kl120);
    }
    let bulge = |s: &HalfSite| fits(s, false, BKL_STRAND);
    if (kl180(f) && bulge(r)) || (bulge(f) && kl180(r)) {
        return Some(KlClass::Bkl);
    }
    if fits(f, false, AKL_STRAND) && fits(r, false, AKL_STRAND) {
        return Some(KlClass::Akl);
    }
    None
}

/// How a loop's class was reached.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Resolution {
    /// The halves sit in the class's context as found.
    AsFound,
    /// These closing pairs (stem pairs) complete the context.
    ClosingAdded(Vec<(usize, usize)>),
    /// The halves were moved to the class's register; the loop's pairs changed.
    Register,
}

/// A crossing helix's verdict.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    Loop {
        class: KlClass,
        loop_: InferredLoop,
        how: Resolution,
    },
    /// Not a kissing loop: why.
    Released(String),
}

fn stem_pair(x: char, y: char) -> bool {
    matches!((x, y), ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G') | ('G', 'U') | ('U', 'G'))
}

fn determined(c: char) -> bool {
    matches!(c, 'A' | 'C' | 'G' | 'U')
}

/// Judge `l` against the stems in `partner` (`usize::MAX` for unpaired; the loop's own
/// nucleotides unpaired), on `seq` and `linked`.
#[must_use]
pub fn resolve(l: &InferredLoop, partner: &[usize], seq: &[char], linked: &[bool]) -> Verdict {
    resolve_with(l, partner, seq, linked, false)
}

/// [`resolve`], with the hand-in-hand class when `hih` (`kl_hih_motif`). A hand-in-hand
/// loop is taken as found; the repairs below are the other classes'.
#[must_use]
pub fn resolve_with(
    l: &InferredLoop,
    partner: &[usize],
    seq: &[char],
    linked: &[bool],
    hih: bool,
) -> Verdict {
    let (Some(sf), Some(sr)) =
        (half_site(l.fwd, partner, linked), half_site(l.rev, partner, linked))
    else {
        return Verdict::Released("a half runs to a strand end".into());
    };
    if let Some(class) = class_of_with(&sf, &sr, hih) {
        return Verdict::Loop { class, loop_: *l, how: Resolution::AsFound };
    }
    // A hairpin loop 2k too long whose k outer nucleotides each side can pair.
    for k in 1..=MAX_CLOSING_ADDED {
        let mut p2 = partner.to_vec();
        let mut added = Vec::new();
        let mut ok = true;
        for s in [&sf, &sr] {
            let grown = [(9 + 2 * k, 2 + k, 1 + k), (7 + 2 * k, k, k)];
            if s.hairpin && grown.contains(&(s.len, s.off, s.tail)) {
                for m in 1..=k {
                    let (x, y) = (s.bounds.0 + m, s.bounds.1 - m);
                    ok &= stem_pair(
                        seq.get(x).copied().unwrap_or('N'),
                        seq.get(y).copied().unwrap_or('N'),
                    );
                    p2[x] = y;
                    p2[y] = x;
                    added.push((x, y));
                }
            }
        }
        if ok && !added.is_empty() {
            if let (Some(f2), Some(r2)) =
                (half_site(l.fwd, &p2, linked), half_site(l.rev, &p2, linked))
            {
                if let Some(class) = class_of(&f2, &r2) {
                    added.sort_unstable();
                    return Verdict::Loop {
                        class,
                        loop_: *l,
                        how: Resolution::ClosingAdded(added),
                    };
                }
            }
        }
    }
    // Both runs have a class's shape: that class sets the register.
    let shapes = [
        (KlClass::Kl180, (true, KL180_HALF), (true, KL180_HALF)),
        (KlClass::Kl120, (true, KL120_HALF), (true, KL120_HALF)),
        (KlClass::Bkl, (true, KL180_HALF), (false, BKL_STRAND)),
        (KlClass::Bkl, (false, BKL_STRAND), (true, KL180_HALF)),
        (KlClass::Akl, (false, AKL_STRAND), (false, AKL_STRAND)),
    ];
    for (class, (hf, a), (hr, b)) in shapes {
        let run_ok = |s: &HalfSite, h: bool, sh: (usize, usize, usize, usize)| {
            s.hairpin == h && s.len == sh.0 && s.run >= sh.3
        };
        if !(run_ok(&sf, hf, a) && run_ok(&sr, hr, b)) {
            continue;
        }
        let nb = a.0 - a.1 - a.2;
        if nb != b.0 - b.1 - b.2 {
            continue;
        }
        let f0 = sf.bounds.0 + 1 + a.1;
        let r0 = sr.bounds.0 + 1 + b.1;
        let moved =
            InferredLoop { fwd: (f0, f0 + nb - 1), rev: (r0, r0 + nb - 1), source: l.source };
        let wc = moved.pairs().iter().all(|&(i, j)| {
            let (x, y) = (seq.get(i).copied().unwrap_or('N'), seq.get(j).copied().unwrap_or('N'));
            !(determined(x) && determined(y))
                || matches!((x, y), ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G'))
        });
        if wc && moved != *l {
            return Verdict::Loop { class, loop_: moved, how: Resolution::Register };
        }
    }
    let desc = |s: &HalfSite| {
        format!(
            "{} of {} nt at offset {}, run {}",
            if s.hairpin { "hairpin loop" } else { "strand" },
            s.len,
            s.off,
            s.run
        )
    };
    Verdict::Released(format!(
        "no kissing-loop context: 5' half in a {}, 3' half in a {}",
        desc(&sf),
        desc(&sr)
    ))
}

/// The two halves of a bKL a whole unpaired run can hold, by its shape, with the half's offset
/// and length in the run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BklHalf {
    Hairpin,
    Strand,
}

impl BklHalf {
    fn of(s: &HalfSite) -> Option<(Self, usize, usize)> {
        let at = |sh: (usize, usize, usize, usize)| (sh.1, sh.0 - sh.1 - sh.2);
        if s.hairpin && s.len == KL180_HALF.0 && s.run >= KL180_HALF.3 {
            let (o, k) = at(KL180_HALF);
            return Some((Self::Hairpin, o, k));
        }
        if !s.hairpin && s.len == BKL_STRAND.0 && s.run >= BKL_STRAND.3 {
            let (o, k) = at(BKL_STRAND);
            return Some((Self::Strand, o, k));
        }
        None
    }
}

/// bKLs read from their context and the drawing alone, among the unpaired runs `free` leaves
/// whole (`free[i]`: `i` is in no stem, loop or reserved site): a 180KL hairpin half and a bKL
/// strand whose halves have centroids (`site`, nm) within [`CONTEXT_LOOP_DRAWN_NM`], each the
/// other's nearest. The sequence is not read.
#[must_use]
pub fn context_loops(
    partner: &[usize],
    linked: &[bool],
    free: &[bool],
    site: &[[f64; 3]],
) -> Vec<(InferredLoop, KlClass)> {
    let n = partner.len();
    let unpaired = |i: usize| partner[i] == usize::MAX;
    // Whole unpaired runs, each once, and the half its shape holds.
    let mut halves: Vec<((usize, usize), BklHalf)> = Vec::new();
    let mut i = 0;
    while i < n {
        if !unpaired(i) {
            i += 1;
            continue;
        }
        let mut j = i;
        while j + 1 < n && unpaired(j + 1) && linked.get(j).copied().unwrap_or(false) {
            j += 1;
        }
        if let Some(s) = half_site((i, j), partner, linked) {
            if s.bounds == (i - 1, j + 1) {
                if let Some((kind, off, len)) = BklHalf::of(&s) {
                    let h = (i + off, i + off + len - 1);
                    if (h.0..=h.1).all(|k| free.get(k).copied().unwrap_or(false)) {
                        halves.push((h, kind));
                    }
                }
            }
        }
        i = j + 1;
    }
    let centroid = |h: (usize, usize)| {
        let k = (h.1 - h.0 + 1) as f64;
        std::array::from_fn::<f64, 3, _>(|c| (h.0..=h.1).map(|x| site[x][c]).sum::<f64>() / k)
    };
    let d = |a: (usize, usize), b: (usize, usize)| {
        let (x, y) = (centroid(a), centroid(b));
        ((x[0] - y[0]).powi(2) + (x[1] - y[1]).powi(2) + (x[2] - y[2]).powi(2)).sqrt()
    };
    // Each half's nearest half of the other kind, drawn together.
    let nearest = |a: usize| -> Option<usize> {
        (0..halves.len())
            .filter(|&b| b != a)
            .filter(|&b| {
                let (ha, ka) = halves[a];
                let (hb, kb) = halves[b];
                ka != kb && ha.1 - ha.0 == hb.1 - hb.0
            })
            .map(|b| (d(halves[a].0, halves[b].0), b))
            .filter(|&(x, _)| x <= CONTEXT_LOOP_DRAWN_NM)
            .min_by(|x, y| x.0.total_cmp(&y.0))
            .map(|(_, b)| b)
    };
    let mut out = Vec::new();
    for a in 0..halves.len() {
        let Some(b) = nearest(a) else { continue };
        if a < b && nearest(b) == Some(a) {
            let (f, r) = if halves[a].0 .0 < halves[b].0 .0 { (a, b) } else { (b, a) };
            {
                let class = KlClass::Bkl;
                let l = InferredLoop {
                    fwd: halves[f].0,
                    rev: halves[r].0,
                    source: LoopSource::Context,
                };
                out.push((l, class));
            }
        }
    }
    out
}

/// `partner` for `n` nucleotides from `stems` (`usize::MAX` for unpaired).
#[must_use]
pub fn partner_of(n: usize, stems: &[(usize, usize)]) -> Vec<usize> {
    let mut p = vec![usize::MAX; n];
    for &(i, j) in stems {
        if i < n && j < n {
            p[i] = j;
            p[j] = i;
        }
    }
    p
}

#[cfg(test)]
#[path = "../tests/io_kl_context.rs"]
mod tests;
