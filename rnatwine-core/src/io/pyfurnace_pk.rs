//! Kissing-loop (pseudoknot) connectivity from a PyfuRNAce `.txt` export, plus
//! the dot-bracket structure line and the pseudoknot helices read from it.
//!
//! KL connectivity comes from the `.txt`, never from geometry: nearest-neighbour
//! search on coordinates can pick the wrong base-pair register. The two halves
//! pair ANTIPARALLEL (`ind_fwd[0]` with `ind_rev[-1]`); [`KissingLoop::from_ranges`]
//! is the only constructor, so this cannot be bypassed.
//!
//! `dE` marks role: 1.0 for closed KLs, 0.5 for open ones; `E` is free energy in
//! kcal/mol. See [`KissingLoop::is_open`] for why `dE` alone is only a hint.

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
    /// Free energy, kcal/mol (`E` in the export). NaN when absent, as Python's
    /// `float(v.get("E", np.nan))` gives.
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
    /// Build a KL from its two declared index ranges, pairing them
    /// **antiparallel** — `fwd[0]` with `rev[last]`.
    ///
    /// Unequal-length ranges are truncated to the shorter one, dropping the 3'
    /// tail of the forward side and the 5' tail of the reverse side.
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
        Self {
            key: key.into(),
            pairs,
            energy_kcal,
            d_e,
            fwd_range,
            rev_range,
        }
    }

    /// Number of base pairs.
    #[must_use]
    pub fn n_bp(&self) -> usize {
        self.pairs.len()
    }

    /// True for the `dE == 0.5` entries — KLs left unclosed.
    ///
    /// **WARNING**: some exports use `dE == 0.0` for KLs that may already be
    /// closed; use [`Self::open_by_geometry`] when coordinates are available.
    #[must_use]
    pub fn is_open(&self) -> bool {
        self.d_e == 0.5
    }

    /// True when this KL's base pairs are NOT at the formed distance.
    ///
    /// `pos_nm` is the `(N, 3)` nucleotide array in nm. Closed only if EVERY
    /// pair is within `tol_nm` of `target_nm`; a partially zipped KL is open.
    #[must_use]
    pub fn open_by_geometry(&self, pos_nm: &Positions, target_nm: f64, tol_nm: f64) -> bool {
        self.pairs
            .iter()
            .map(|&(i, j)| (pos_nm.dist(i, j) - target_nm).abs())
            .fold(0.0f64, f64::max)
            > tol_nm
    }

    /// [`Self::open_by_geometry`] with the Python defaults
    /// (`target_nm = 1.0222`, `tol_nm = 0.15`).
    #[must_use]
    pub fn open_by_geometry_default(&self, pos_nm: &Positions) -> bool {
        self.open_by_geometry(pos_nm, KL_TARGET_NM, 0.15)
    }

    /// Per-KL spring constant from the annotated free energy, `k = 2|E| / d^2`.
    ///
    /// This scale pulls hard enough that no bonded network resists it and the
    /// nearest short stem telescopes instead of the arms bending; treat as an
    /// upper bound. [`crate::units::K_KL_PHYSICAL`] (60 pN/nm) is used instead.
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
    /// Half-declarations (empty `ind_rev`), key -> the raw entry's fields. These
    /// appear when a KL's partner is programmed by a separate PK assignment.
    pub incomplete: Vec<(String, RawPkEntry)>,
    /// The dot-bracket line, when the file carries one.
    pub structure: Option<String>,
}

/// A raw pseudoknot dict entry, before the antiparallel pairing is applied.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RawPkEntry {
    /// `ind_fwd`, a list of `(first, last)` inclusive ranges.
    pub ind_fwd: Vec<(usize, usize)>,
    /// `ind_rev`, likewise.
    pub ind_rev: Vec<(usize, usize)>,
    /// `E`, kcal/mol.
    pub e: Option<f64>,
    /// `dE`.
    pub d_e: Option<f64>,
}

/// Parse a PyfuRNAce `.txt` export: kissing-loop connectivity plus the
/// dot-bracket structure line.
///
/// Only `ind_fwd[0]` and `ind_rev[0]` are used; extra ranges per side are dropped.
pub fn read_pseudoknots(txt_path: impl AsRef<Path>) -> Result<PseudoknotFile> {
    let path = txt_path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    let raw = parse_pk_dict(path, &text)?;

    let mut out = PseudoknotFile {
        structure: structure_from_text(&text),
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

/// Assert that a KL's pair list runs antiparallel.
///
/// Antiparallel pairing has a strictly increasing forward column and strictly
/// decreasing reverse column, with `pairs[0].1 == rev_range.1`; a parallel
/// pairing must be rejected here, since on an open loop it still yields a
/// plausible mean pair distance and would surface only as a scrambled twist.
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
    kls.iter()
        .filter(|k| k.is_open() || !only_open)
        .flat_map(|k| k.pairs.iter().copied())
        .collect()
}

/// One row of [`verify_against_geometry`].
#[derive(Debug, Clone)]
pub struct KlGeometryRow {
    /// The KL's key.
    pub key: String,
    /// Base-pair count.
    pub n_bp: usize,
    /// `dE` as annotated.
    pub d_e: f64,
    /// Mean pair distance, nm.
    pub mean_nm: f64,
    /// Population standard deviation of the pair distances, nm (`np.std`, ddof 0).
    pub sd_nm: f64,
    /// Whether the mean sits within `closed_tol_nm` of `target_nm`.
    pub closed: bool,
    /// What `dE` claimed: [`KissingLoop::is_open`].
    pub expected_open: bool,
}

/// Cross-check the annotation against coordinates.
///
/// A `dE == 1.0` entry that reads far from `target_nm`, or a `dE == 0.5` entry
/// that reads closed, means the annotation and the coordinates disagree.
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
            let mean = if d.is_empty() {
                f64::NAN
            } else {
                d.iter().sum::<f64>() / n
            };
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

/// [`verify_against_geometry`] with the Python defaults
/// (`closed_tol_nm = 0.15`, `target_nm = 1.0222`).
#[must_use]
pub fn verify_against_geometry_default(
    kls: &[KissingLoop],
    pos_nm: &Positions,
) -> Vec<KlGeometryRow> {
    verify_against_geometry(kls, pos_nm, 0.15, KL_TARGET_NM)
}

/// Bracket layers PyfuRNAce uses for pseudoknots in the dot-bracket string, in
/// the order it assigns them. Round brackets are the nested secondary structure
/// and are deliberately excluded.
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

/// The dot-bracket line from a PyfuRNAce export, or `None`.
///
/// Python: `read_structure`, which matches `r"Structure:\s*\n(\S+)"`.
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
            // `\s*\n(\S+)` skips blank lines then takes the first
            // whitespace-free run of the next non-empty line.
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
    /// Base-pair count.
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

/// Kissing-loop helices read from the dot-bracket pseudoknot layers.
///
/// The `Pseudoknots info` block does not necessarily list every kissing loop;
/// reading the brackets recovers loops the annotation alone would miss.
///
/// Each bracket layer is paired independently as a stack, then consecutive
/// `(i+1, j-1)` steps are grouped into helices.
#[must_use]
pub fn pk_helices_from_structure(structure: &str, min_bp: usize) -> Vec<PkHelix> {
    let chars: Vec<char> = structure.chars().collect();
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
                out.push(PkHelix {
                    pairs: std::mem::replace(&mut run, vec![(a, b)]),
                    layer,
                });
            }
        }
        out.push(PkHelix { pairs: run, layer });
    }
    out.retain(|h| h.n_bp() >= min_bp);
    out
}

// ── bKL detection ────────────────────────────────────────────────────────────

/// A **bKL**: a kissing loop whose two halves are structurally asymmetric — one
/// half is flanked by a stem, the other sits inside an unpaired loop/bulge.
/// Frequently undeclared in the `Pseudoknots info` dict; recovered from the
/// dot-bracket string instead.
#[derive(Debug, Clone)]
pub struct BklEvidence {
    /// The helix in question.
    pub helix: PkHelix,
    /// Inclusive forward-side span.
    pub fwd_range: (usize, usize),
    /// Inclusive reverse-side span, ascending.
    pub rev_range: (usize, usize),
    /// `true` when the forward side has a nesting bracket within
    /// [`BKL_FLANK_GAP`] unpaired positions.
    pub fwd_stem_flanked: bool,
    /// Likewise for the reverse side.
    pub rev_stem_flanked: bool,
    /// Whether the pairs of this helix appear in the `Pseudoknots info` dict.
    pub declared: bool,
    /// Mean pair distance in Angstrom, when coordinates were supplied.
    pub mean_pair_ang: Option<f64>,
    /// `|mean forward-strand rise - mean reverse-strand rise|`, Angstrom, when
    /// coordinates were supplied. Non-zero for a bKL; ~0 for a standard KL.
    pub rise_asymmetry_ang: Option<f64>,
}

/// Largest run of unpaired positions still counted as "stem-flanked" when
/// looking outward from a pseudoknot helix.
pub const BKL_FLANK_GAP: usize = 2;

/// True when a nesting bracket `(`/`)` lies within `gap` unpaired positions of
/// either end of `[lo, hi]`.
fn stem_flanked(chars: &[char], lo: usize, hi: usize, gap: usize) -> bool {
    // 5' side
    let mut g = 0usize;
    let mut k = lo;
    while k > 0 {
        k -= 1;
        match chars[k] {
            '.' => {
                g += 1;
                if g > gap {
                    break;
                }
            }
            '(' | ')' => return true,
            _ => break,
        }
    }
    // 3' side
    let mut g = 0usize;
    let mut k = hi + 1;
    while k < chars.len() {
        match chars[k] {
            '.' => {
                g += 1;
                if g > gap {
                    return false;
                }
            }
            '(' | ')' => return true,
            _ => return false,
        }
        k += 1;
    }
    false
}

/// Detect bKLs from the dot-bracket structure, optionally corroborated by
/// coordinates.
///
/// Discriminator is structural: for each pseudoknot helix, whether each half is
/// stem-flanked (a nesting bracket within [`BKL_FLANK_GAP`] dots). A standard KL
/// has both halves flanked; a bKL binds a bulge, so exactly one half is.
///
/// When `pos_nm` is supplied, each candidate also carries mean pair distance and
/// strand-rise asymmetry. Pair-distance windows are not a reliable test across
/// designs; rise asymmetry is (~0 A for a standard KL, nonzero for a bKL).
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
        let ff = stem_flanked(&chars, f0, f1, BKL_FLANK_GAP);
        let rf = stem_flanked(&chars, r0, r1, BKL_FLANK_GAP);
        if ff == rf {
            continue; // symmetric flanking -> standard KL
        }
        let is_declared = h
            .pairs
            .iter()
            .any(|&(i, j)| declared.contains_key(&(i.min(j), i.max(j))));
        let (mean_ang, asym) = match pos_nm {
            None => (None, None),
            Some(p) => {
                let d: Vec<f64> = h.pairs.iter().map(|&(i, j)| p.dist(i, j) * 10.0).collect();
                let mean = d.iter().sum::<f64>() / d.len() as f64;
                let fwd: Vec<usize> = h.pairs.iter().map(|x| x.0).collect();
                let rev: Vec<usize> = h.pairs.iter().map(|x| x.1).collect();
                (
                    Some(mean),
                    Some((mean_rise(p, &fwd) - mean_rise(p, &rev)).abs() * 10.0),
                )
            }
        };
        out.push(BklEvidence {
            fwd_range: (f0, f1),
            rev_range: (r0, r1),
            fwd_stem_flanked: ff,
            rev_stem_flanked: rf,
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

/// Locate and parse the `Pseudoknots info:` dict.
///
/// Parses the shape `{'key': {'ind_fwd': [(a, b)], 'ind_rev': [(c, d)], 'E':
/// -8.5, 'dE': 0.5}, ...}`. Insertion order is preserved: KL list order is file order.
fn parse_pk_dict(path: &Path, text: &str) -> Result<Vec<(String, RawPkEntry)>> {
    let head = "Pseudoknots info:";
    let at = text
        .find(head)
        .ok_or_else(|| Error::pk(path, "no 'Pseudoknots info:' section found"))?;
    let rest = &text[at + head.len()..];
    let open = rest.find('{').ok_or_else(|| {
        Error::pk(
            path,
            "'Pseudoknots info:' is not followed by a dict literal",
        )
    })?;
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
        // skip separators
        while i < bytes.len() && (bytes[i].is_ascii_whitespace() || bytes[i] == b',') {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        // key: a quoted string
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
        // ':'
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
        // value: an inner dict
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
        let k = field[..colon]
            .trim()
            .trim_matches(|c| c == '\'' || c == '"')
            .to_string();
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
        let nums: Vec<&str> = t
            .split(',')
            .map(str::trim)
            .filter(|x| !x.is_empty())
            .collect();
        if nums.len() != 2 {
            return Err(Error::pk(
                path,
                format!("expected a 2-tuple, found {tup:?}"),
            ));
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
mod tests {
    use super::*;

    const ORIGAMI_BASE_PK: &str = "Structure:\n((((..[[[[[[..))))\nPseudoknots info:\n\
         {'1': {'ind_fwd': [(72, 77)], 'ind_rev': [(117, 122)], 'E': -8.5, 'dE': 0.5}}\n\n\
         Blueprint:\n";

    fn write(name: &str, body: &str) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("rnatwine_pk_{name}"));
        std::fs::write(&p, body).unwrap();
        p
    }

    #[test]
    fn parses_the_origami_base_entry() {
        let p = write("base.txt", ORIGAMI_BASE_PK);
        let f = read_pseudoknots(&p).unwrap();
        assert_eq!(f.kissing_loops.len(), 1);
        assert!(f.incomplete.is_empty());
        let k = &f.kissing_loops[0];
        assert_eq!(k.key, "1");
        assert_eq!(k.n_bp(), 6);
        assert_eq!(k.energy_kcal, -8.5);
        assert_eq!(k.d_e, 0.5);
        assert!(k.is_open());
        assert_eq!(f.structure.as_deref(), Some("((((..[[[[[[..))))"));
    }

    #[test]
    fn pairs_antiparallel_fwd0_with_revlast() {
        let k = KissingLoop::from_ranges("1", (72, 77), (117, 122), -8.5, 0.5);
        // Shared rule 2: fwd[0] pairs with rev[-1].
        assert_eq!(k.pairs[0], (72, 122));
        assert_eq!(k.pairs[5], (77, 117));
        check_antiparallel(&k).unwrap();
    }

    #[test]
    fn a_parallel_pairing_is_rejected() {
        // Hand-build the WRONG pairing the Python code would produce if the
        // `[::-1]` were dropped: fwd[0] with rev[0].
        let bad = KissingLoop {
            key: "1".into(),
            pairs: (72..=77).zip(117..=122).collect(),
            energy_kcal: -8.5,
            d_e: 0.5,
            fwd_range: (72, 77),
            rev_range: (117, 122),
        };
        let err = check_antiparallel(&bad).unwrap_err();
        assert!(matches!(err, Error::ParallelPairing { .. }), "got {err:?}");
        // The constructor cannot produce this pairing.
        let good = KissingLoop::from_ranges("1", (72, 77), (117, 122), -8.5, 0.5);
        assert_ne!(good.pairs, bad.pairs);
    }

    #[test]
    fn half_declared_entries_land_in_incomplete() {
        let p = write(
            "half.txt",
            "Pseudoknots info:\n{'1': {'ind_fwd': [(1, 6)], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}}\n",
        );
        let f = read_pseudoknots(&p).unwrap();
        assert!(f.kissing_loops.is_empty());
        assert_eq!(f.incomplete.len(), 1);
        assert_eq!(f.incomplete[0].0, "1");
    }

    #[test]
    fn missing_section_is_an_error() {
        let p = write("none.txt", "Structure:\n(((...)))\n");
        assert!(matches!(
            read_pseudoknots(&p),
            Err(Error::Pseudoknots { .. })
        ));
    }

    #[test]
    fn dict_order_is_file_order() {
        let p = write(
            "order.txt",
            "Pseudoknots info:\n{'0_2': {'ind_fwd': [(1, 6)], 'ind_rev': [(20, 25)], 'E': -7.0, 'dE': 1.0}, \
             '0_1': {'ind_fwd': [(30, 35)], 'ind_rev': [(50, 55)], 'E': -7.0, 'dE': 1.0}}\n",
        );
        let f = read_pseudoknots(&p).unwrap();
        let keys: Vec<&str> = f.kissing_loops.iter().map(|k| k.key.as_str()).collect();
        assert_eq!(
            keys,
            vec!["0_2", "0_1"],
            "must not sort — Python iterates insertion order"
        );
    }

    #[test]
    fn helices_group_consecutive_steps_per_layer() {
        // Two independent 6-bp pseudoknot helices in the same `[]` layer.
        let s = "[[[[[[......]]]]]][[[[[[......]]]]]]";
        let h = pk_helices_from_structure(s, 4);
        assert_eq!(h.len(), 2);
        assert_eq!(h[0].n_bp(), 6);
        assert_eq!(h[0].fwd_range(), (0, 5));
        assert_eq!(h[0].rev_range(), (12, 17));
        // min_bp filters short ones out.
        assert!(pk_helices_from_structure("[[..]]", 4).is_empty());
    }

    #[test]
    fn structure_line_is_read_after_the_header() {
        let s = structure_from_text("Sequence:\nAAA\nStructure:\n(((...)))\nPseudoknots info:\n{}");
        assert_eq!(s.as_deref(), Some("(((...)))"));
    }

    #[test]
    fn detects_a_bkl_by_flanking_asymmetry() {
        // Forward half sits against a stem, reverse half sits inside a loop — the
        // bKL signature.
        let s = "(((((..[[[[[[)))))......]]]]]].....";
        let b = detect_bkls(s, &[], 4, None);
        assert_eq!(b.len(), 1);
        assert!(b[0].fwd_stem_flanked && !b[0].rev_stem_flanked);
        assert!(!b[0].declared);
    }

    #[test]
    fn a_symmetric_kl_is_not_a_bkl() {
        // Both halves flanked by stems — the standard 180-degree KL motif.
        let s = "((((((((((..[[[[[[.)))))))))) ((((((((((..]]]]]].))))))))))".replace(' ', "");
        assert!(detect_bkls(&s, &[], 4, None).is_empty());
    }

    #[test]
    fn stiffness_matches_the_documented_worked_example() {
        let k = KissingLoop::from_ranges("1", (0, 5), (10, 15), -8.5, 0.5);
        let got = k.stiffness_pn_per_nm(0.3);
        // 2 * 8.5 * 6.9477 / 0.09 ~ 1312 pN/nm.
        assert!((got - 1312.343_333_333_333_5).abs() < 1e-9, "got {got}");
    }

    #[test]
    fn kl_pair_list_filters_by_openness() {
        let open = KissingLoop::from_ranges("a", (0, 2), (10, 12), -8.5, 0.5);
        let closed = KissingLoop::from_ranges("b", (20, 22), (30, 32), -7.0, 1.0);
        let all = vec![open, closed];
        assert_eq!(kl_pair_list(&all, false).len(), 6);
        assert_eq!(kl_pair_list(&all, true).len(), 3);
    }
}
