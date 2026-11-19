//! Kissing-loop connectivity from a PyfuRNAce `.txt` export, plus the
//! dot-bracket structure line and pseudoknot helices read from it.
//!
//! KL connectivity comes from the `.txt`, never geometry (a nearest-neighbor search can pick
//! the wrong register). Halves pair ANTIPARALLEL; `dE` is 1.0 closed, 0.5 open; `E` kcal/mol.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use crate::error::{Error, Result};
use crate::geom::Positions;
use crate::units::{KCAL_PER_MOL_TO_PN_NM, KL_TARGET_NM};

/// One kissing loop with an explicit base-pair list.
#[derive(Debug, Clone, PartialEq)]
pub struct KissingLoop {
    /// The assignment key from the pseudoknot dict, e.g. `"1"` or `"0_3"`.
    pub key: String,
    /// Explicit `(i, j)` base pairs, ordered 5'->3' on the forward side.
    pub pairs: Vec<(usize, usize)>,
    /// Free energy, kcal/mol (`E` in the export). NaN when absent.
    pub energy_kcal: f64,
    /// `dE`: 1.0 closed, 0.5 open, and 0.0 in at least one export — see
    /// [`Self::is_open`]. NaN when absent.
    pub d_e: f64,
    /// `ind_fwd[0]` as `(first, last)`, inclusive.
    pub fwd_range: (usize, usize),
    /// `ind_rev[0]` as `(first, last)`, inclusive.
    pub rev_range: (usize, usize),
}

impl KissingLoop {
    /// Build a KL from its two declared index ranges, pairing them **antiparallel**
    /// (`fwd[0]` with `rev[last]`); unequal-length ranges are truncated to the shorter one.
    #[must_use]
    pub fn from_ranges(
        key: impl Into<String>,
        fwd_range: (usize, usize),
        rev_range: (usize, usize),
        energy_kcal: f64,
        d_e: f64,
    ) -> Self {
        let fwd: Vec<usize> = (fwd_range.0..=fwd_range.1).collect();
        let rev: Vec<usize> = (rev_range.0..=rev_range.1).rev().collect();
        let pairs: Vec<(usize, usize)> = fwd.into_iter().zip(rev).collect();
        Self { key: key.into(), pairs, energy_kcal, d_e, fwd_range, rev_range }
    }

    #[must_use]
    pub fn n_bp(&self) -> usize {
        self.pairs.len()
    }

    /// True for the `dE == 0.5` entries, KLs left unclosed. **WARNING**: `dE == 0.0` can also
    /// mean already closed; use [`Self::open_by_geometry`].
    #[must_use]
    pub fn is_open(&self) -> bool {
        self.d_e == 0.5
    }

    /// True when this KL's base pairs are NOT at the formed distance: `pos_nm` is `(N, 3)` in
    /// nm, and the loop is closed only if EVERY pair is within `tol_nm`.
    #[must_use]
    pub fn open_by_geometry(&self, pos_nm: &Positions, target_nm: f64, tol_nm: f64) -> bool {
        self.pairs
            .iter()
            .map(|&(i, j)| (pos_nm.dist(i, j) - target_nm).abs())
            .fold(0.0f64, f64::max)
            > tol_nm
    }

    /// [`Self::open_by_geometry`] with `target_nm = 1.0222`, `tol_nm = 0.15`.
    #[must_use]
    pub fn open_by_geometry_default(&self, pos_nm: &Positions) -> bool {
        self.open_by_geometry(pos_nm, KL_TARGET_NM, 0.15)
    }

    /// Per-KL spring constant from the annotated free energy, `k = 2|E| / d^2` — an upper bound
    /// only; the model uses the geometric restraint [`crate::units::K_KL_PHYSICAL`]
    /// (3.0e4 pN/nm) instead.
    #[must_use]
    pub fn stiffness_pn_per_nm(&self, bond_range_nm: f64) -> f64 {
        let e = self.energy_kcal.abs() * KCAL_PER_MOL_TO_PN_NM;
        2.0 * e / (bond_range_nm * bond_range_nm)
    }
}

/// Everything read out of one `.txt` export.
#[derive(Debug, Clone, Default)]
pub struct PseudoknotFile {
    /// Entries that declare both halves, in file (dict insertion) order.
    pub kissing_loops: Vec<KissingLoop>,
    /// Half-declarations (an empty `ind_fwd` or `ind_rev`), key -> the raw entry's fields.
    /// [`classify_unpaired`] tells whether the partner is external or in the structure.
    pub incomplete: Vec<(String, RawPkEntry)>,
    /// The dot-bracket line, when the file carries one. A multi-strand design writes a `&`
    /// between strands, which is not a nucleotide: index it by nucleotide.
    pub structure: Option<String>,
    /// The `Sequence:` line, when the file carries one. Read over the full IUPAC alphabet,
    /// so an unassigned sequence keeps its placeholder symbols rather than being coerced.
    /// It may carry `&` between strands too; [`nucleotides`] gives the letters by index.
    pub sequence: Option<String>,
}

/// A raw pseudoknot dict entry, before the antiparallel pairing is applied.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RawPkEntry {
    /// `ind_fwd`, a list of `(first, last)` inclusive ranges.
    pub ind_fwd: Vec<(usize, usize)>,
    pub ind_rev: Vec<(usize, usize)>,
    /// `E`, kcal/mol.
    pub e: Option<f64>,
    pub d_e: Option<f64>,
}

/// What a half-declared pseudoknot entry is, judged against the export's own dot-bracket;
/// an unpaired KL is unrestrained either way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnpairedKlClass {
    /// The declared range is not bracket-paired to another region: it points out of the design.
    External,
    /// The declared range IS bracket-paired: leaving it unrestrained drops a real interaction.
    PartnerInStructure,
    /// Neither test applies: no dot-bracket line, or no range declared on either side.
    Unclassified,
}

impl UnpairedKlClass {
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::External => "external",
            Self::PartnerInStructure => "partner in the structure",
            Self::Unclassified => "unclassified",
        }
    }
}

/// One half-declared pseudoknot entry: a kissing loop with no partner declared.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnpairedKl {
    pub key: String,
    /// The declared side's `[0]` range, inclusive; `None` when neither side is declared.
    pub range: Option<(usize, usize)>,
    pub class: UnpairedKlClass,
    /// What the SEQUENCE says about where a partner could be, independent of `class`: `class`
    /// asks whether the range is paired in this copy, `seq_match` asks who it could pair with
    /// at all. `None` means no `Sequence:` line — never read as "no complement".
    pub seq_match: Option<UnpairedKlMatch>,
}

/// Shortest complementary run reported as a candidate partner for a half-declared loop: a
/// CHOICE, since three complementary bases occur by chance too often to be evidence.
pub const UNPAIRED_SEQ_MATCH_MIN_BP: usize = 4;

/// Whether two bases form a Watson-Crick pair. WATSON-CRICK ONLY: wobbles rarely form in
/// kissing loops, and admitting them creates a tie-break against a unique WC partner.
#[must_use]
pub fn is_watson_crick(a: char, b: char) -> bool {
    let up = |c: char| c.to_ascii_uppercase();
    matches!(
        (up(a), up(b)),
        ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G') | ('A', 'T') | ('T', 'A')
    )
}

/// The longest antiparallel Watson-Crick run between `s` and `t`, as `(len, i, j)` where
/// `s[i..i+len]` pairs `t[j-len+1..=j]` read downward. `(0, 0, 0)` when there is none.
#[must_use]
pub fn longest_wc_run(s: &str, t: &str) -> (usize, usize, usize) {
    let (sv, tv): (Vec<char>, Vec<char>) = (s.chars().collect(), t.chars().collect());
    let mut best = (0usize, 0usize, 0usize);
    for i in 0..sv.len() {
        for j in 0..tv.len() {
            let mut k = 0usize;
            while i + k < sv.len() && j >= k && is_watson_crick(sv[i + k], tv[j - k]) {
                k += 1;
            }
            if k > best.0 {
                best = (k, i, j);
            }
        }
    }
    best
}

/// What a half-declared loop's own sequence says about where its partner could be. Reported,
/// and read by an assembly join on the site to choose the paired core
/// ([`crate::model::assembly::replicate`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UnpairedKlMatch {
    /// The sequence over the declared range carries IUPAC placeholders, so complementarity is
    /// not decidable — treating `N` as matching anything would invent partners across regions.
    Undetermined {
        /// How many placeholder symbols the range carries.
        placeholders: usize,
    },
    /// The loop is its own complement over `bp` bases. A palindrome cannot tell you WHICH
    /// copy its partner is on — identical palindromic loops are ambiguous by construction.
    /// Reported unless a [`Self::Unique`] partner pairs more than `bp` bases.
    SelfComplementary {
        /// Length of the palindromic run.
        bp: usize,
        /// Bases 5' and 3' of that run, which are linkers rather than duplex.
        flanks: (usize, usize),
    },
    /// Exactly one other half-declared loop is complementary at or above
    /// [`UNPAIRED_SEQ_MATCH_MIN_BP`], and over more bases than the loop's own palindromic run.
    Unique {
        partner: String,
        bp: usize,
        /// Bases 5' and 3' of that run WITHIN THIS loop's own range, which are linkers
        /// rather than duplex — without them a caller knows a duplex exists but not where.
        flanks: (usize, usize),
    },
    /// Several candidates tie, so no assignment is made.
    Ambiguous {
        /// How many loops matched at the best length.
        candidates: usize,
        bp: usize,
    },
    /// Nothing reached the floor.
    NoMatch,
}

impl UnpairedKlMatch {
    #[must_use]
    pub fn describe(&self) -> String {
        match self {
            Self::Undetermined { placeholders } => {
                format!("sequence undetermined ({placeholders} placeholder(s))")
            }
            Self::SelfComplementary { bp, flanks } => {
                format!("self-complementary {bp} bp (linkers {}/{})", flanks.0, flanks.1)
            }
            Self::Unique { partner, bp, flanks } => {
                format!("unique partner {partner} at {bp} bp (linkers {}/{})", flanks.0, flanks.1)
            }
            Self::Ambiguous { candidates, bp } => {
                format!("AMBIGUOUS: {candidates} candidates at {bp} bp")
            }
            Self::NoMatch => "no complement among the half-declared loops".to_string(),
        }
    }
}

/// Shortest bracket run counted as a partner when classifying a half-declaration. One pair
/// is enough — the question is whether the range is paired at all, not how long the loop is.
pub const UNPAIRED_PARTNER_MIN_BP: usize = 1;

/// The letters of a `Sequence:` or `Structure:` line by nucleotide index: the `&` strand
/// separators dropped.
#[must_use]
pub fn nucleotides(line: &str) -> Vec<char> {
    line.chars().filter(|&c| c != '&').collect()
}

/// Classify [`PseudoknotFile::incomplete`] against the file's dot-bracket, in file order; an
/// external loop yields no helix over its range and reads [`UnpairedKlClass::External`].
/// Ranges are nucleotide indices into both lines, whatever `&` separators they carry.
#[must_use]
pub fn classify_unpaired(pkf: &PseudoknotFile) -> Vec<UnpairedKl> {
    let helices =
        pkf.structure.as_deref().map(|s| pk_helices_from_structure(s, UNPAIRED_PARTNER_MIN_BP));
    let mut out = pkf
        .incomplete
        .iter()
        .map(|(key, v)| {
            // Whichever side the entry does declare; `read_pseudoknots` reads `[0]` only.
            let range = v.ind_fwd.first().or_else(|| v.ind_rev.first()).copied();
            let class = match (&helices, range) {
                (Some(hs), Some(r)) if hs.iter().any(|h| half_meets(h, r)) => {
                    UnpairedKlClass::PartnerInStructure
                }
                (Some(_), Some(_)) => UnpairedKlClass::External,
                _ => UnpairedKlClass::Unclassified,
            };
            UnpairedKl { key: key.clone(), range, class, seq_match: None }
        })
        .collect::<Vec<_>>();
    let seq: Option<Vec<char>> = pkf.sequence.as_deref().map(nucleotides);
    let loops: Vec<Option<String>> = out
        .iter()
        .map(|u| match (&seq, u.range) {
            (Some(s), Some((a, b))) if a <= b && b < s.len() => Some(s[a..=b].iter().collect()),
            _ => None,
        })
        .collect();
    let keys: Vec<String> = out.iter().map(|u| u.key.clone()).collect();
    for i in 0..out.len() {
        out[i].seq_match = verdict(&loops, &keys, i);
    }
    out
}

/// The sequence verdict for loop `i` against every other half-declared loop.
fn verdict(loops: &[Option<String>], keys: &[String], i: usize) -> Option<UnpairedKlMatch> {
    let s = loops[i].as_deref()?;
    let placeholders = s.chars().filter(|&c| crate::io::top::is_placeholder(c)).count();
    if placeholders > 0 {
        return Some(UnpairedKlMatch::Undetermined { placeholders });
    }
    // The loop's own palindromic run. A palindrome also "matches" every identical loop, so it
    // is reported on its own unless exactly one other loop pairs more bases than it does: a
    // sticky end whose letters contain a short palindrome (UGCA) is that couple's duplex.
    let (bp_self, a_self, _) = longest_wc_run(s, s);
    let mut best = 0usize;
    // Where the winning run starts in THIS loop's range — the length alone does not
    // locate the duplex, so a caller needs the offset to use it as a join site.
    let mut best_off = 0usize;
    let mut hits: Vec<usize> = Vec::new();
    for (j, t) in loops.iter().enumerate() {
        if j == i {
            continue;
        }
        let Some(t) = t.as_deref() else { continue };
        if t.chars().any(crate::io::top::is_placeholder) {
            continue;
        }
        let (k, off, _) = longest_wc_run(s, t);
        if k < UNPAIRED_SEQ_MATCH_MIN_BP {
            continue;
        }
        if k > best {
            best = k;
            best_off = off;
            hits.clear();
            hits.push(j);
        } else if k == best {
            hits.push(j);
        }
    }
    if bp_self >= UNPAIRED_SEQ_MATCH_MIN_BP && !(hits.len() == 1 && best > bp_self) {
        let n = s.chars().count();
        return Some(UnpairedKlMatch::SelfComplementary {
            bp: bp_self,
            flanks: (a_self, n - a_self - bp_self),
        });
    }
    Some(match hits.len() {
        0 => UnpairedKlMatch::NoMatch,
        1 => {
            let n = s.chars().count();
            UnpairedKlMatch::Unique {
                partner: keys[hits[0]].clone(),
                bp: best,
                flanks: (best_off, n - best_off - best),
            }
        }
        n => UnpairedKlMatch::Ambiguous { candidates: n, bp: best },
    })
}

/// Whether `r` meets either half of `h`. Both halves are contiguous index runs, so
/// overlapping a half's span is the same as sharing a position with it.
fn half_meets(h: &PkHelix, r: (usize, usize)) -> bool {
    [h.fwd_range(), h.rev_range()].iter().any(|&(a, b)| r.0 <= b && a <= r.1)
}

/// Parse a PyfuRNAce `.txt` export: kissing-loop connectivity plus the dot-bracket line.
/// Only `ind_fwd[0]` and `ind_rev[0]` are used; extra ranges per side are dropped.
pub fn read_pseudoknots(txt_path: impl AsRef<Path>) -> Result<PseudoknotFile> {
    let path = txt_path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    let raw = parse_pk_dict(path, &text)?;

    let mut out = PseudoknotFile {
        structure: structure_from_text(&text),
        sequence: sequence_from_text(&text),
        ..Default::default()
    };
    for (key, v) in raw {
        if v.ind_fwd.is_empty() || v.ind_rev.is_empty() {
            out.incomplete.push((key, v));
            continue;
        }
        let (f0, f1) = v.ind_fwd[0];
        let (r0, r1) = v.ind_rev[0];
        let kl = KissingLoop::from_ranges(
            key,
            (f0, f1),
            (r0, r1),
            v.e.unwrap_or(f64::NAN),
            v.d_e.unwrap_or(f64::NAN),
        );
        check_antiparallel(&kl)?;
        out.kissing_loops.push(kl);
    }
    Ok(out)
}

/// The `Pseudoknots info:` dict literal alone (the line after that header), in file order,
/// every range of each side kept.
///
/// # Errors
/// No dict literal, unbalanced braces, or a malformed entry.
pub fn parse_pk_line(line: &str) -> Result<Vec<(String, RawPkEntry)>> {
    let path = Path::new("Pseudoknots info");
    let open = line.find('{').ok_or_else(|| Error::pk(path, "the line is not a dict literal"))?;
    let body = balanced_braces(&line[open..])
        .ok_or_else(|| Error::pk(path, "unbalanced braces in the pseudoknot dict"))?;
    parse_outer_dict(path, body)
}

/// Assert the KL's pairs run antiparallel (forward increasing, reverse decreasing). A
/// parallel pairing must be rejected here, or it silently surfaces as a scrambled twist.
pub fn check_antiparallel(kl: &KissingLoop) -> Result<()> {
    if kl.pairs.is_empty() {
        return Ok(());
    }
    if kl.pairs[0].1 != kl.rev_range.1 {
        return Err(Error::ParallelPairing {
            key: kl.key.clone(),
            detail: format!(
                "fwd[0]={} is paired with {} but must pair with rev[-1]={}",
                kl.pairs[0].0, kl.pairs[0].1, kl.rev_range.1
            ),
        });
    }
    for w in kl.pairs.windows(2) {
        if w[1].0 <= w[0].0 || w[1].1 >= w[0].1 {
            return Err(Error::ParallelPairing {
                key: kl.key.clone(),
                detail: format!(
                    "consecutive pairs {:?} -> {:?} do not run antiparallel",
                    w[0], w[1]
                ),
            });
        }
    }
    Ok(())
}

/// Flatten to a single `(i, j)` list for use as relaxation targets.
#[must_use]
pub fn kl_pair_list(kls: &[KissingLoop], only_open: bool) -> Vec<(usize, usize)> {
    kls.iter().filter(|k| k.is_open() || !only_open).flat_map(|k| k.pairs.iter().copied()).collect()
}

/// One row of [`verify_against_geometry`].
#[derive(Debug, Clone)]
pub struct KlGeometryRow {
    pub key: String,
    pub n_bp: usize,
    pub d_e: f64,
    /// Mean pair distance, nm.
    pub mean_nm: f64,
    /// Population standard deviation of the pair distances, nm (ddof 0).
    pub sd_nm: f64,
    /// Whether the mean sits within `closed_tol_nm` of `target_nm`.
    pub closed: bool,
    /// What `dE` claimed: [`KissingLoop::is_open`].
    pub expected_open: bool,
}

/// Cross-check the annotation against coordinates: disagreement is a `dE == 1.0` entry
/// reading far from `target_nm`, or a `dE == 0.5` entry reading closed.
#[must_use]
pub fn verify_against_geometry(
    kls: &[KissingLoop],
    pos_nm: &Positions,
    closed_tol_nm: f64,
    target_nm: f64,
) -> Vec<KlGeometryRow> {
    kls.iter()
        .map(|k| {
            let d: Vec<f64> = k.pairs.iter().map(|&(i, j)| pos_nm.dist(i, j)).collect();
            let n = d.len() as f64;
            let mean = if d.is_empty() { f64::NAN } else { d.iter().sum::<f64>() / n };
            let var = if d.is_empty() {
                f64::NAN
            } else {
                d.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n
            };
            KlGeometryRow {
                key: k.key.clone(),
                n_bp: k.n_bp(),
                d_e: k.d_e,
                mean_nm: mean,
                sd_nm: var.sqrt(),
                closed: (mean - target_nm).abs() < closed_tol_nm,
                expected_open: k.is_open(),
            }
        })
        .collect()
}

/// Bracket layers used for pseudoknots in the dot-bracket string, in the order they're
/// assigned. Round brackets are nested secondary structure and are deliberately excluded.
pub const PK_BRACKETS: [(char, char); 9] = [
    ('[', ']'),
    ('{', '}'),
    ('<', '>'),
    ('A', 'a'),
    ('B', 'b'),
    ('C', 'c'),
    ('D', 'd'),
    ('E', 'e'),
    ('F', 'f'),
];

/// The dot-bracket line from a PyfuRNAce export, or `None`: the next non-blank line's first
/// whitespace-free run after `Structure:`.
pub fn read_structure(txt_path: impl AsRef<Path>) -> Result<Option<String>> {
    let path = txt_path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    Ok(structure_from_text(&text))
}

/// `read_structure` on text already in hand.
#[must_use]
pub fn structure_from_text(text: &str) -> Option<String> {
    let mut lines = text.lines();
    while let Some(l) = lines.next() {
        if l.trim() == "Structure:" {
            // Skip blank lines, then take the first whitespace-free run of the next non-empty line.
            for nxt in lines.by_ref() {
                if nxt.trim().is_empty() {
                    continue;
                }
                return nxt.split_whitespace().next().map(str::to_string);
            }
            return None;
        }
    }
    None
}

/// The `Sequence:` line of a PyfuRNAce `.txt` export, or `None`, found the way
/// [`structure_from_text`] finds its line.
#[must_use]
pub fn sequence_from_text(text: &str) -> Option<String> {
    let mut lines = text.lines();
    while let Some(l) = lines.next() {
        if l.trim() == "Sequence:" {
            for nxt in lines.by_ref() {
                if nxt.trim().is_empty() {
                    continue;
                }
                return nxt.split_whitespace().next().map(str::to_string);
            }
            return None;
        }
    }
    None
}

/// One pseudoknot helix read from a bracket layer: consecutive `(i+1, j-1)`
/// steps, ordered 5'->3' on the opening side.
#[derive(Debug, Clone, PartialEq)]
pub struct PkHelix {
    /// The `(i, j)` pairs, in opening-side order.
    pub pairs: Vec<(usize, usize)>,
    /// Which [`PK_BRACKETS`] layer it came from.
    pub layer: usize,
}

impl PkHelix {
    #[must_use]
    pub fn n_bp(&self) -> usize {
        self.pairs.len()
    }
    /// Inclusive index span on the opening (forward) side.
    #[must_use]
    pub fn fwd_range(&self) -> (usize, usize) {
        (self.pairs[0].0, self.pairs[self.pairs.len() - 1].0)
    }
    /// Inclusive index span on the closing (reverse) side, ascending.
    #[must_use]
    pub fn rev_range(&self) -> (usize, usize) {
        (self.pairs[self.pairs.len() - 1].1, self.pairs[0].1)
    }
}

/// Kissing-loop helices read from the dot-bracket pseudoknot layers — recovers loops the
/// `Pseudoknots info` annotation can miss. Pairs are nucleotide indices: a `&` strand
/// separator is not a nucleotide.
#[must_use]
pub fn pk_helices_from_structure(structure: &str, min_bp: usize) -> Vec<PkHelix> {
    let chars: Vec<char> = structure.chars().filter(|&c| c != '&').collect();
    let mut out: Vec<PkHelix> = Vec::new();
    for (layer, &(open_ch, close_ch)) in PK_BRACKETS.iter().enumerate() {
        let mut stack: Vec<usize> = Vec::new();
        let mut prs: Vec<(usize, usize)> = Vec::new();
        for (i, &ch) in chars.iter().enumerate() {
            if ch == open_ch {
                stack.push(i);
            } else if ch == close_ch {
                if let Some(o) = stack.pop() {
                    prs.push((o, i));
                }
            }
        }
        if prs.is_empty() {
            continue;
        }
        prs.sort_unstable();
        let mut run = vec![prs[0]];
        for &(a, b) in &prs[1..] {
            let last = *run.last().unwrap();
            if a == last.0 + 1 && b + 1 == last.1 {
                run.push((a, b));
            } else {
                out.push(PkHelix { pairs: std::mem::replace(&mut run, vec![(a, b)]), layer });
            }
        }
        out.push(PkHelix { pairs: run, layer });
    }
    out.retain(|h| h.n_bp() >= min_bp);
    out
}

/// What flanks one half of a pseudoknot helix in the dot-bracket, read outward from
/// both ends past at most [`BKL_FLANK_GAP`] unpaired positions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HalfContext {
    /// The nearest paired positions on both sides pair each other, closing the hairpin stem.
    Hairpin,
    /// The nearest paired positions on both sides pair with consecutive nucleotides of the
    /// opposite strand: a bulge in an otherwise continuous helix on either side of it.
    Bulge,
    /// Paired positions within the gap on both sides, but neither of the above.
    Flanked,
    /// At least one side runs into more than the gap of unpaired positions, a bracket of
    /// another pseudoknot layer, or the end of the string.
    Open,
}

impl HalfContext {
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Hairpin => "hairpin",
            Self::Bulge => "bulge",
            Self::Flanked => "flanked",
            Self::Open => "open",
        }
    }
}

/// A **bKL**: a kissing loop whose two halves sit in different contexts — one a hairpin
/// loop, the other a bulge in a continuous helix (see [`crate::model::bkl_motif`]) or an
/// unpaired run; undeclared in the `Pseudoknots info` dict, found via the dot-bracket.
#[derive(Debug, Clone)]
pub struct BklEvidence {
    pub helix: PkHelix,
    /// Inclusive forward-side span.
    pub fwd_range: (usize, usize),
    /// Inclusive reverse-side span, ascending.
    pub rev_range: (usize, usize),
    /// `true` when the forward half is not [`HalfContext::Open`].
    pub fwd_stem_flanked: bool,
    /// Likewise for the reverse side.
    pub rev_stem_flanked: bool,
    pub fwd_context: HalfContext,
    pub rev_context: HalfContext,
    /// Whether the pairs of this helix appear in the `Pseudoknots info` dict.
    pub declared: bool,
    /// Mean pair distance in Angstrom, when coordinates were supplied.
    pub mean_pair_ang: Option<f64>,
    /// `|mean forward-strand rise - mean reverse-strand rise|`, Angstrom, when
    /// coordinates were supplied. Non-zero for a bKL; ~0 for a standard KL.
    pub rise_asymmetry_ang: Option<f64>,
}

impl BklEvidence {
    /// The contexts of `kl`'s declared forward and reverse halves, in that order. The
    /// evidence's sides follow bracket order (`fwd` is the opening side), which need not
    /// match the dict's `ind_fwd`; `None` when the ranges match neither way.
    #[must_use]
    pub fn contexts_for(&self, kl: &KissingLoop) -> Option<(HalfContext, HalfContext)> {
        if self.fwd_range == kl.fwd_range && self.rev_range == kl.rev_range {
            Some((self.fwd_context, self.rev_context))
        } else if self.fwd_range == kl.rev_range && self.rev_range == kl.fwd_range {
            Some((self.rev_context, self.fwd_context))
        } else {
            None
        }
    }

    /// Whether this evidence describes `kl`: the same pair set, ends either way round.
    #[must_use]
    pub fn covers(&self, kl: &KissingLoop) -> bool {
        if self.helix.pairs.len() != kl.pairs.len() {
            return false;
        }
        let norm = |&(a, b): &(usize, usize)| (a.min(b), a.max(b));
        let mut mine: Vec<(usize, usize)> = self.helix.pairs.iter().map(norm).collect();
        let mut theirs: Vec<(usize, usize)> = kl.pairs.iter().map(norm).collect();
        mine.sort_unstable();
        theirs.sort_unstable();
        mine == theirs
    }
}

/// Largest run of unpaired positions still counted as "stem-flanked" when
/// looking outward from a pseudoknot helix.
pub const BKL_FLANK_GAP: usize = 2;

/// Partner of every nesting-bracket position (`(`/`)`), `None` elsewhere.
fn nested_partners(chars: &[char]) -> Vec<Option<usize>> {
    let mut out = vec![None; chars.len()];
    let mut stack: Vec<usize> = Vec::new();
    for (i, &c) in chars.iter().enumerate() {
        match c {
            '(' => stack.push(i),
            ')' => {
                if let Some(o) = stack.pop() {
                    out[o] = Some(i);
                    out[i] = Some(o);
                }
            }
            _ => {}
        }
    }
    out
}

/// The nearest nesting-bracket position outward from `from` in direction `dir`, past at
/// most `gap` unpaired positions; `None` past the gap, at another layer's bracket, or at
/// the string's end.
fn nearest_nested(chars: &[char], from: usize, dir: isize, gap: usize) -> Option<usize> {
    let mut k = from;
    let mut g = 0usize;
    loop {
        let next = k.checked_add_signed(dir)?;
        if next >= chars.len() {
            return None;
        }
        k = next;
        match chars[k] {
            '.' => {
                g += 1;
                if g > gap {
                    return None;
                }
            }
            '(' | ')' => return Some(k),
            _ => return None,
        }
    }
}

/// Classify the context of one pseudoknot half `[lo, hi]`, nucleotide indices into the
/// dot-bracket `chars`. A `&` strand separator is not a nucleotide and ends the walk
/// outward, so a half at a strand end reads [`HalfContext::Open`]; so does a half past the
/// last nucleotide.
#[must_use]
pub fn half_context(chars: &[char], lo: usize, hi: usize, gap: usize) -> HalfContext {
    // Character position of each nucleotide; the walk below runs on characters.
    let at: Vec<usize> =
        chars.iter().enumerate().filter(|&(_, &c)| c != '&').map(|(i, _)| i).collect();
    let (Some(&lo), Some(&hi)) = (at.get(lo), at.get(hi)) else {
        return HalfContext::Open;
    };
    let partner = nested_partners(chars);
    let (Some(p5), Some(p3)) =
        (nearest_nested(chars, lo, -1, gap), nearest_nested(chars, hi, 1, gap))
    else {
        return HalfContext::Open;
    };
    match (partner[p5], partner[p3]) {
        (Some(q5), _) if q5 == p3 => HalfContext::Hairpin,
        // The opposite strand runs 5'->3' from the 3' neighbour's partner to the 5'
        // neighbour's: consecutive means the helix is continuous across the bulge.
        (Some(q5), Some(q3)) if q5 == q3 + 1 => HalfContext::Bulge,
        _ => HalfContext::Flanked,
    }
}

/// Detect bKLs from the dot-bracket structure, corroborated by coordinates (mean pair
/// distance, strand-rise asymmetry) when `pos_nm` is supplied. A helix whose halves differ in
/// context is evidence; two hairpins (the standard KL) are not. Ranges are nucleotide
/// indices, whatever `&` separators the structure carries.
#[must_use]
pub fn detect_bkls(
    structure: &str,
    kls: &[KissingLoop],
    min_bp: usize,
    pos_nm: Option<&Positions>,
) -> Vec<BklEvidence> {
    let chars: Vec<char> = structure.chars().collect();
    let mut declared: HashMap<(usize, usize), ()> = HashMap::new();
    for k in kls {
        for &(i, j) in &k.pairs {
            declared.insert((i.min(j), i.max(j)), ());
        }
    }

    let mut out = Vec::new();
    for h in pk_helices_from_structure(structure, min_bp) {
        let (f0, f1) = h.fwd_range();
        let (r0, r1) = h.rev_range();
        let fc = half_context(&chars, f0, f1, BKL_FLANK_GAP);
        let rc = half_context(&chars, r0, r1, BKL_FLANK_GAP);
        if fc == rc {
            continue; // symmetric contexts -> standard KL
        }
        let is_declared =
            h.pairs.iter().any(|&(i, j)| declared.contains_key(&(i.min(j), i.max(j))));
        let (mean_ang, asym) = match pos_nm {
            None => (None, None),
            Some(p) => {
                let d: Vec<f64> = h.pairs.iter().map(|&(i, j)| p.dist(i, j) * 10.0).collect();
                let mean = d.iter().sum::<f64>() / d.len() as f64;
                let fwd: Vec<usize> = h.pairs.iter().map(|x| x.0).collect();
                let rev: Vec<usize> = h.pairs.iter().map(|x| x.1).collect();
                (Some(mean), Some((mean_rise(p, &fwd) - mean_rise(p, &rev)).abs() * 10.0))
            }
        };
        out.push(BklEvidence {
            fwd_range: (f0, f1),
            rev_range: (r0, r1),
            fwd_stem_flanked: fc != HalfContext::Open,
            rev_stem_flanked: rc != HalfContext::Open,
            fwd_context: fc,
            rev_context: rc,
            declared: is_declared,
            mean_pair_ang: mean_ang,
            rise_asymmetry_ang: asym,
            helix: h,
        });
    }
    out
}

/// Mean consecutive-nucleotide distance along one strand of a helix, nm.
fn mean_rise(pos_nm: &Positions, idx: &[usize]) -> f64 {
    if idx.len() < 2 {
        return 0.0;
    }
    let s: f64 = idx.windows(2).map(|w| pos_nm.dist(w[0], w[1])).sum();
    s / (idx.len() - 1) as f64
}

/// Locate and parse the `Pseudoknots info:` dict, preserving insertion (file) order.
fn parse_pk_dict(path: &Path, text: &str) -> Result<Vec<(String, RawPkEntry)>> {
    let head = "Pseudoknots info:";
    let at =
        text.find(head).ok_or_else(|| Error::pk(path, "no 'Pseudoknots info:' section found"))?;
    let rest = &text[at + head.len()..];
    let open = rest
        .find('{')
        .ok_or_else(|| Error::pk(path, "'Pseudoknots info:' is not followed by a dict literal"))?;
    let body = balanced_braces(&rest[open..])
        .ok_or_else(|| Error::pk(path, "unbalanced braces in the pseudoknot dict"))?;
    parse_outer_dict(path, body)
}

/// Return the `{...}` slice with balanced braces, including the outer pair.
fn balanced_braces(s: &str) -> Option<&str> {
    let b = s.as_bytes();
    if b.first() != Some(&b'{') {
        return None;
    }
    let mut depth = 0i32;
    let mut in_str: Option<u8> = None;
    for (i, &c) in b.iter().enumerate() {
        match in_str {
            Some(q) => {
                if c == q {
                    in_str = None;
                }
            }
            None => match c {
                b'\'' | b'"' => in_str = Some(c),
                b'{' => depth += 1,
                b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        return Some(&s[..=i]);
                    }
                }
                _ => {}
            },
        }
    }
    None
}

/// Split the outer dict into `key -> inner-literal` slices, then parse each.
fn parse_outer_dict(path: &Path, body: &str) -> Result<Vec<(String, RawPkEntry)>> {
    let inner = body
        .strip_prefix('{')
        .and_then(|s| s.strip_suffix('}'))
        .ok_or_else(|| Error::pk(path, "pseudoknot dict is not brace-delimited"))?;
    let mut out = Vec::new();
    let bytes = inner.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        while i < bytes.len() && (bytes[i].is_ascii_whitespace() || bytes[i] == b',') {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let q = bytes[i];
        if q != b'\'' && q != b'"' {
            return Err(Error::pk(
                path,
                format!(
                    "expected a quoted key at offset {i}, found {:?}",
                    inner[i..].chars().next()
                ),
            ));
        }
        let close = inner[i + 1..]
            .find(q as char)
            .ok_or_else(|| Error::pk(path, "unterminated key string"))?;
        let key = inner[i + 1..i + 1 + close].to_string();
        i = i + 1 + close + 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b':' {
            return Err(Error::pk(path, format!("expected ':' after key {key:?}")));
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let val = balanced_braces(&inner[i..])
            .ok_or_else(|| Error::pk(path, format!("entry {key:?} is not a dict literal")))?;
        out.push((key, parse_inner_entry(path, val)?));
        i += val.len();
    }
    Ok(out)
}

/// Parse `{'ind_fwd': [(a, b)], 'ind_rev': [], 'E': -8.5, 'dE': 0.5}`.
fn parse_inner_entry(path: &Path, s: &str) -> Result<RawPkEntry> {
    let inner = s
        .strip_prefix('{')
        .and_then(|t| t.strip_suffix('}'))
        .ok_or_else(|| Error::pk(path, "inner entry is not brace-delimited"))?;
    let mut e = RawPkEntry::default();
    for field in split_top_level(inner, ',') {
        let field = field.trim();
        if field.is_empty() {
            continue;
        }
        let Some(colon) = field.find(':') else {
            continue;
        };
        let k = field[..colon].trim().trim_matches(|c| c == '\'' || c == '"').to_string();
        let v = field[colon + 1..].trim();
        match k.as_str() {
            "ind_fwd" => e.ind_fwd = parse_range_list(path, v)?,
            "ind_rev" => e.ind_rev = parse_range_list(path, v)?,
            "E" => e.e = parse_float(v),
            "dE" => e.d_e = parse_float(v),
            _ => {}
        }
    }
    Ok(e)
}

/// `None` for Python's `None`/`nan`, else the parsed float.
fn parse_float(v: &str) -> Option<f64> {
    let v = v.trim();
    if v == "None" {
        return None;
    }
    v.parse::<f64>().ok()
}

/// Parse `[(a, b), (c, d)]` or `[]`.
fn parse_range_list(path: &Path, v: &str) -> Result<Vec<(usize, usize)>> {
    let v = v.trim();
    let inner = v
        .strip_prefix('[')
        .and_then(|t| t.strip_suffix(']'))
        .ok_or_else(|| Error::pk(path, format!("expected a list, found {v:?}")))?;
    let mut out = Vec::new();
    for tup in split_top_level(inner, ',') {
        let t = tup.trim();
        if t.is_empty() {
            continue;
        }
        let t = t.trim_start_matches('(').trim_end_matches(')');
        let nums: Vec<&str> = t.split(',').map(str::trim).filter(|x| !x.is_empty()).collect();
        if nums.len() != 2 {
            return Err(Error::pk(path, format!("expected a 2-tuple, found {tup:?}")));
        }
        let a = nums[0]
            .parse::<usize>()
            .map_err(|_| Error::pk(path, format!("bad index {:?}", nums[0])))?;
        let b = nums[1]
            .parse::<usize>()
            .map_err(|_| Error::pk(path, format!("bad index {:?}", nums[1])))?;
        out.push((a, b));
    }
    Ok(out)
}

/// Split on `sep` at bracket depth zero, ignoring separators inside `()`, `[]`,
/// `{}` and quotes.
fn split_top_level(s: &str, sep: char) -> Vec<&str> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut in_str: Option<char> = None;
    let mut start = 0usize;
    for (i, c) in s.char_indices() {
        match in_str {
            Some(q) => {
                if c == q {
                    in_str = None;
                }
            }
            None => match c {
                '\'' | '"' => in_str = Some(c),
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                _ if c == sep && depth == 0 => {
                    out.push(&s[start..i]);
                    start = i + c.len_utf8();
                }
                _ => {}
            },
        }
    }
    out.push(&s[start..]);
    out
}

#[cfg(test)]
#[path = "../tests/io_pyfurnace_pk.rs"]
mod tests;
