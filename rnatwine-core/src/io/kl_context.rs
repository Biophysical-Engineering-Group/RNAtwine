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
//! Long-form notes: docs/pdb_import.md

use crate::io::infer::InferredLoop;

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
}

impl KlClass {
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Kl180 => "180KL",
            Self::Kl120 => "120KL",
            Self::Bkl => "bKL",
            Self::Akl => "aKL",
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
    let (Some(sf), Some(sr)) =
        (half_site(l.fwd, partner, linked), half_site(l.rev, partner, linked))
    else {
        return Verdict::Released("a half runs to a strand end".into());
    };
    if let Some(class) = class_of(&sf, &sr) {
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
