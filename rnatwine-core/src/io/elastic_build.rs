//! oxDNA configuration reader, mutual-trap (base pair) reader, and edge classifier.
//!
//! Crossover rest lengths must **not** use the intra-helical bond length; they
//! come from an unstrained reference design or [`infer_crossover_rest`].

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::geom::{Positions, Vec3};
use crate::model::strands::Strands;
use crate::units::{CROSSOVER_THRESHOLD_OXU, DEGENERATE_STEP_NM, OXU_TO_NM};

/// An oxDNA `.dat`/`.conf` configuration.
///
/// Includes the box line in addition to `(com, a1, a3)`.
#[derive(Debug, Clone)]
pub struct Configuration {
    /// Centre-of-mass positions, **oxDNA units** (as Python returns them).
    pub com: Positions,
    /// `a1` orientation vectors (base-pairing direction).
    pub a1: Positions,
    /// `a3` orientation vectors (stacking / helix direction).
    pub a3: Positions,
    /// Box side lengths from the `b = ...` header line, oxDNA units.
    pub box_size: Vec3,
    /// Time from the `t = ...` header line.
    pub time: f64,
}

impl Configuration {
    /// `N`, the nucleotide count.
    #[must_use]
    pub fn n(&self) -> usize {
        self.com.len()
    }

    /// Positions in nanometres — `com * OXU_TO_NM`, which is what every physics
    /// term consumes.
    #[must_use]
    pub fn pos_nm(&self) -> Positions {
        self.com.scaled(OXU_TO_NM)
    }
}

/// Read an oxDNA `.dat`/`.conf`.
///
/// Skips the 3-line header and any blank body line. Errors on a row with fewer than nine columns.
pub fn read_configuration(path: impl AsRef<Path>) -> Result<Configuration> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    let lines: Vec<&str> = text.lines().collect();
    if lines.len() < 3 {
        return Err(Error::format(
            path,
            format!("only {} lines; need at least the 3-line header", lines.len()),
        ));
    }

    let time = parse_header_scalars(lines[0], 't').first().copied().unwrap_or(0.0);
    let bs = parse_header_scalars(lines[1], 'b');
    let box_size: Vec3 = if bs.len() >= 3 { [bs[0], bs[1], bs[2]] } else { [0.0, 0.0, 0.0] };

    let mut com = Vec::new();
    let mut a1 = Vec::new();
    let mut a3 = Vec::new();
    for (ln, line) in lines.iter().enumerate().skip(3) {
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() < 9 {
            return Err(Error::format(
                path,
                format!("line {}: {} columns, need >= 9 (com x3, a1 x3, a3 x3)", ln + 1, f.len()),
            ));
        }
        let mut v = [0.0f64; 9];
        for (k, tok) in f[..9].iter().enumerate() {
            v[k] = tok.parse::<f64>().map_err(|_| {
                Error::format(path, format!("line {}: column {k} is not a float: {tok:?}", ln + 1))
            })?;
        }
        com.push([v[0], v[1], v[2]]);
        a1.push([v[3], v[4], v[5]]);
        a3.push([v[6], v[7], v[8]]);
    }

    Ok(Configuration {
        com: Positions::from_rows(&com),
        a1: Positions::from_rows(&a1),
        a3: Positions::from_rows(&a3),
        box_size,
        time,
    })
}

/// Pull the numbers off a `key = v1 v2 v3` header line, or an empty vec if the
/// key does not match.
fn parse_header_scalars(line: &str, key: char) -> Vec<f64> {
    let mut it = line.splitn(2, '=');
    let lhs = it.next().unwrap_or("").trim();
    if lhs.len() != 1 || !lhs.starts_with(key) {
        return Vec::new();
    }
    it.next().unwrap_or("").split_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect()
}

/// Read base pairs from an oxDNA external-forces file, as sorted `(i, j)` with
/// `i < j` and duplicates removed (each mutual trap is declared twice, once per direction).
/// A block is used only when it carries both `particle` and `ref_particle`.
pub fn read_mutual_traps(path: impl AsRef<Path>) -> Result<Vec<(usize, usize)>> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    let mut pairs: Vec<(usize, usize)> = Vec::new();

    for block in brace_blocks(&text) {
        let mut particle: Option<i64> = None;
        let mut ref_particle: Option<i64> = None;
        for line in block.lines() {
            let mut kv = line.splitn(2, '=');
            let k = kv.next().unwrap_or("").trim();
            let Some(v) = kv.next() else { continue };
            // Take the leading numeric run and ignore anything after it.
            let num: String = v
                .trim()
                .chars()
                .take_while(|c| c.is_ascii_digit() || matches!(c, '-' | '.' | 'e' | 'E'))
                .collect();
            match k {
                "particle" => particle = num.parse::<f64>().ok().map(|x| x as i64),
                "ref_particle" => ref_particle = num.parse::<f64>().ok().map(|x| x as i64),
                _ => {}
            }
        }
        if let (Some(i), Some(j)) = (particle, ref_particle) {
            if i < 0 || j < 0 {
                return Err(Error::format(
                    path,
                    format!("negative particle index in mutual trap: {i}, {j}"),
                ));
            }
            pairs.push((i.min(j) as usize, i.max(j) as usize));
        }
    }
    pairs.sort_unstable();
    pairs.dedup();
    Ok(pairs)
}

/// The same pair set, derived from the `.txt` dot-bracket instead of a forces file.
///
/// A PyfuRNAce `_forces.txt` holds one `mutual_trap` per base pair — every pair,
/// not just the pseudoknots — at a single `stiff` and `r0` for the whole file, and
/// only the two particle indices are read from it. The dot-bracket in the `.txt`
/// carries exactly that pairing: round brackets for the nested secondary structure
/// plus the [`PK_BRACKETS`] layers for everything non-nested. Measured over the
/// registry designs that ship both, the two agree pair for pair, so the forces
/// file is redundant with the `.txt` and need not exist.
///
/// [`PK_BRACKETS`]: crate::io::pyfurnace_pk::PK_BRACKETS
pub fn mutual_traps_from_structure(txt_path: impl AsRef<Path>) -> Result<Vec<(usize, usize)>> {
    let path = txt_path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    let Some(db) = crate::io::pyfurnace_pk::structure_from_text(&text) else {
        return Err(Error::format(
            path,
            "no dot-bracket found: a `Structure:` line is needed to derive the base \
             pairs when no _forces.txt is present"
                .to_string(),
        ));
    };

    // `&` separates strands in the dot-bracket but is NOT a particle: oxDNA numbers
    // particles continuously across strands, so indexing the raw string shifts every
    // position after a separator. Measured on a three-strand design, keeping them
    // gives the right pair COUNT with the wrong pairs — the quiet kind of wrong.
    let db: String = db.chars().filter(|&c| c != '&').collect();

    // Round brackets are the nested structure; PK_BRACKETS is deliberately without
    // them, so both are walked. Each layer is independent, so one stack each.
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let layers =
        std::iter::once(('(', ')')).chain(crate::io::pyfurnace_pk::PK_BRACKETS.iter().copied());
    for (open_ch, close_ch) in layers {
        let mut stack: Vec<usize> = Vec::new();
        for (i, c) in db.chars().enumerate() {
            if c == open_ch {
                stack.push(i);
            } else if c == close_ch {
                let Some(j) = stack.pop() else {
                    return Err(Error::format(
                        path,
                        format!("unbalanced `{close_ch}` at position {i} in the dot-bracket"),
                    ));
                };
                pairs.push((j.min(i), j.max(i)));
            }
        }
        if let Some(j) = stack.pop() {
            return Err(Error::format(
                path,
                format!("unbalanced `{open_ch}` at position {j} in the dot-bracket"),
            ));
        }
    }

    // Same normalisation as `read_mutual_traps`, so a derived set and a read one
    // are interchangeable in the model that consumes them.
    pairs.sort_unstable();
    pairs.dedup();
    Ok(pairs)
}

/// `read_mutual_traps` when the forces file exists, [`mutual_traps_from_structure`]
/// when it does not.
///
/// The `.txt` is found by the export's own naming convention, the one
/// `DesignFiles::discover` applies: `<stem>_forces.txt` alongside `<stem>.txt`.
/// A present forces file is still read verbatim, so nothing about an existing
/// design's result moves.
pub fn mutual_traps(forces_path: impl AsRef<Path>) -> Result<Vec<(usize, usize)>> {
    let forces_path = forces_path.as_ref();
    if forces_path.exists() {
        return read_mutual_traps(forces_path);
    }
    let dir = forces_path.parent().unwrap_or_else(|| Path::new("."));
    let file =
        forces_path.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
    let stem = file.rsplit_once('.').map_or(file.as_str(), |(s, _)| s);
    let stem = stem.strip_suffix("_forces").unwrap_or(stem);
    let txt = dir.join(format!("{stem}.txt"));
    if !txt.exists() {
        return Err(Error::format(
            forces_path,
            format!("no forces file and no {} to derive the base pairs from", txt.display()),
        ));
    }
    mutual_traps_from_structure(&txt)
}

/// Yield the text inside each `{ ... }` block, non-greedy.
fn brace_blocks(text: &str) -> Vec<&str> {
    let bytes = text.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'{' {
            let Some(rel) = text[i + 1..].find('}') else {
                break;
            };
            out.push(&text[i + 1..i + 1 + rel]);
            i = i + 1 + rel + 1;
            continue;
        }
        i += 1;
    }
    out
}

/// Per-edge class label.
///
/// Enum, not a `String`, so `"diagonalT"`/`"diagonalB"` cannot be truncated to a shared prefix.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EdgeClass {
    /// Intra-helical covalent step.
    Backbone,
    /// Covalent step that jumps between helices. Label `"crossov"`.
    Crossov,
    /// A base pair. Label `"rung"`.
    Rung,
    /// Twist-dominant cross-diagonal `i -> j-1` of a base-pair step.
    DiagonalT,
    /// Bend-sensitive cross-diagonal `i+1 -> j` of a base-pair step.
    DiagonalB,
}

impl EdgeClass {
    /// String label, for reports and dumps.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Backbone => "backbone",
            Self::Crossov => "crossov",
            Self::Rung => "rung",
            Self::DiagonalT => "diagonalT",
            Self::DiagonalB => "diagonalB",
        }
    }
}

/// The edge list plus its per-edge class labels.
#[derive(Debug, Clone, Default)]
pub struct EdgeSet {
    /// `(M, 2)` vertex index pairs.
    pub edges: Vec<(usize, usize)>,
    /// `(M,)` class labels, parallel to `edges`.
    pub class: Vec<EdgeClass>,
}

impl EdgeSet {
    /// Number of edges.
    #[must_use]
    pub fn len(&self) -> usize {
        self.edges.len()
    }
    /// True when empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }
    /// Indices of edges of a given class.
    #[must_use]
    pub fn of_class(&self, c: EdgeClass) -> Vec<usize> {
        (0..self.class.len()).filter(|&k| self.class[k] == c).collect()
    }
    /// Count of edges of a given class.
    #[must_use]
    pub fn count(&self, c: EdgeClass) -> usize {
        self.class.iter().filter(|&&x| x == c).count()
    }
}

/// Build the edge list and its per-edge class labels.
///
/// `com_oxu` must be in oxDNA units; `skip_pairs` excludes an open KL's pairs, whose as-built distance would hold the loop open against its own spring.
/// `strands` cuts the covalent run: a step across a molecule boundary gets no edge at
/// all, because index adjacency there is numbering, not a bond.
#[must_use]
pub fn classify_edges(
    com_oxu: &Positions,
    pairs: &[(usize, usize)],
    with_diagonals: bool,
    crossover_threshold: f64,
    skip_pairs: Option<&[(usize, usize)]>,
    strands: &Strands,
) -> EdgeSet {
    let n = com_oxu.len();
    let mut out = EdgeSet::default();

    for i in 0..n.saturating_sub(1) {
        if !strands.is_covalent_step(i) {
            continue;
        }
        let step = com_oxu.dist(i, i + 1);
        out.edges.push((i, i + 1));
        out.class.push(if step > crossover_threshold {
            EdgeClass::Crossov
        } else {
            EdgeClass::Backbone
        });
    }

    let mut skip: HashSet<(usize, usize)> = HashSet::new();
    if let Some(sp) = skip_pairs {
        for &(a, b) in sp {
            skip.insert((a.min(b), a.max(b)));
        }
    }
    // Maps each paired index to its partner.
    let mut partner: HashMap<usize, usize> = HashMap::new();
    for &(i, j) in pairs {
        partner.insert(i, j);
        partner.insert(j, i);
    }

    for &(i, j) in pairs {
        if skip.contains(&(i.min(j), i.max(j))) {
            continue;
        }
        out.edges.push((i, j));
        out.class.push(EdgeClass::Rung);
    }

    if with_diagonals {
        for &(i, j) in pairs {
            // With j == 0, j - 1 must not match any partner index, so the step
            // is skipped; `checked_sub` avoids wrapping to usize::MAX here.
            let Some(jm1) = j.checked_sub(1) else {
                continue;
            };
            if partner.get(&(i + 1)) != Some(&jm1) {
                continue;
            }
            if skip.contains(&(i.min(j), i.max(j)))
                || skip.contains(&((i + 1).min(jm1), (i + 1).max(jm1)))
            {
                continue;
            }
            out.edges.push((i, jm1));
            out.class.push(EdgeClass::DiagonalT); // twist-dominant (i -> j-1)
            out.edges.push((i + 1, j));
            out.class.push(EdgeClass::DiagonalB); // bend-sensitive (i+1 -> j)
        }
    }
    out
}

/// [`classify_edges`] with `with_diagonals=true`,
/// `crossover_threshold=CROSSOVER_THRESHOLD_OXU`, `skip_pairs=None`.
///
/// `strands` stays explicit: a default of "one molecule" here would put the phantom
/// covalent bonds back for any caller that forgot it.
#[must_use]
pub fn classify_edges_default(
    com_oxu: &Positions,
    pairs: &[(usize, usize)],
    strands: &Strands,
) -> EdgeSet {
    classify_edges(com_oxu, pairs, true, CROSSOVER_THRESHOLD_OXU, None, strands)
}

/// Where a crossover edge's rest length comes from, and with it how the edge is found.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CrossoverRestSource {
    /// Every crossover rests on [`crate::units::CROSSOVER_REST_NM`]; crossovers are found
    /// by topology ([`classify_edges_topological`]), whatever their built span.
    #[default]
    Deposit,
    /// The legacy path: crossovers are the steps longer than
    /// [`CROSSOVER_THRESHOLD_OXU`] and rest on [`infer_crossover_rest`].
    Inferred,
}

impl CrossoverRestSource {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["deposit", "inferred"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Deposit => Self::NAMES[0],
            Self::Inferred => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "deposit" => Ok(Self::Deposit),
            "inferred" => Ok(Self::Inferred),
            other => Err(Error::Inconsistent(format!(
                "crossover_rest_source = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// Where the three duplex edge classes ([`EdgeClass::Rung`], [`EdgeClass::DiagonalT`],
/// [`EdgeClass::DiagonalB`]) take their rest lengths from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DuplexRestSource {
    /// Each edge rests at its own built length, so a declared pair drawn 5 nm apart is
    /// rested 5 nm apart and relaxation preserves the error exactly.
    #[default]
    Built,
    /// Every declared pair rests on the ideal A-form duplex
    /// ([`crate::model::helixfit::duplex_rests`]), whatever the build drew — the rests
    /// become a property of A-form RNA rather than of the input coordinates.
    Aform,
}

impl DuplexRestSource {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["built", "aform"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Built => Self::NAMES[0],
            Self::Aform => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "built" => Ok(Self::Built),
            "aform" => Ok(Self::Aform),
            other => Err(Error::Inconsistent(format!(
                "duplex_rest_source = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// [`classify_edges`] with the covalent steps re-labelled by topology instead of span.
///
/// A step `i -> i+1` is a crossover when both nucleotides are paired, their partners
/// are not consecutive (`partner(i+1) != partner(i) - 1`), the helix does not simply
/// continue past an opposite-strand bulge (every nucleotide between the two partners
/// unpaired), and the two base pairs fail the coaxial test
/// ([`crate::units::COAXIAL_STEP_MID_NM`], [`crate::units::COAXIAL_STEP_RUNG_DEG`]).
/// Nucleotides in `kl_pairs` never bound a crossover: a stem-to-loop weld is not one.
/// `skip_pairs` acts on the stack edges exactly as in [`classify_edges`]; the covalent
/// test reads every pair, skipped or not.
#[must_use]
pub fn classify_edges_topological(
    com_oxu: &Positions,
    pairs: &[(usize, usize)],
    with_diagonals: bool,
    skip_pairs: Option<&[(usize, usize)]>,
    kl_pairs: &[(usize, usize)],
    strands: &Strands,
) -> EdgeSet {
    let mut out = classify_edges(
        com_oxu,
        pairs,
        with_diagonals,
        CROSSOVER_THRESHOLD_OXU,
        skip_pairs,
        strands,
    );
    let mut partner: HashMap<usize, usize> = HashMap::new();
    for &(i, j) in pairs {
        partner.insert(i, j);
        partner.insert(j, i);
    }
    let kl: HashSet<usize> = kl_pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    // The covalent steps lead the edge list in index order, but a boundary removes one,
    // so the block length is counted the same way `classify_edges` built it and the step
    // index is read off the edge rather than assumed equal to its position.
    let n_cov =
        (0..com_oxu.len().saturating_sub(1)).filter(|&i| strands.is_covalent_step(i)).count();
    for k in 0..n_cov.min(out.len()) {
        let (i, _) = out.edges[k];
        out.class[k] = if is_topological_crossover(com_oxu, &partner, &kl, i) {
            EdgeClass::Crossov
        } else {
            EdgeClass::Backbone
        };
    }
    out
}

/// The per-step test behind [`classify_edges_topological`].
fn is_topological_crossover(
    com_oxu: &Positions,
    partner: &HashMap<usize, usize>,
    kl: &HashSet<usize>,
    i: usize,
) -> bool {
    let j = i + 1;
    if kl.contains(&i) || kl.contains(&j) {
        return false;
    }
    let (Some(&pi), Some(&pj)) = (partner.get(&i), partner.get(&j)) else {
        return false;
    };
    if pi == pj + 1 {
        return false;
    }
    // The helix continues over an opposite-strand bulge (a KL loop counts as unpaired).
    if pi > pj + 1 && ((pj + 1)..pi).all(|k| !partner.contains_key(&k) || kl.contains(&k)) {
        return false;
    }
    let (ci, cj, cpi, cpj) = (com_oxu.row(i), com_oxu.row(j), com_oxu.row(pi), com_oxu.row(pj));
    let mid = |a: Vec3, b: Vec3| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
    let mid_sep_nm = crate::geom::dist(mid(ci, cpi), mid(cj, cpj)) * OXU_TO_NM;
    let (ri, rj) = (crate::geom::sub(cpi, ci), crate::geom::sub(cpj, cj));
    let cosang = crate::geom::dot(ri, rj) / (crate::geom::norm(ri) * crate::geom::norm(rj));
    let rung_deg = cosang.clamp(-1.0, 1.0).acos().to_degrees();
    let coaxial = mid_sep_nm < crate::units::COAXIAL_STEP_MID_NM
        && rung_deg < crate::units::COAXIAL_STEP_RUNG_DEG;
    !coaxial
}

/// Edge lengths in nm, given positions already in nm.
#[must_use]
pub fn edge_lengths(pos_nm: &Positions, edges: &[(usize, usize)]) -> Vec<f64> {
    edges.iter().map(|&(a, b)| pos_nm.dist(a, b)).collect()
}

/// Median crossover length (nm) in a design taken to be unstrained.
///
/// Use the good member of a design pair as the reference for the strained one.
pub fn crossover_rest_from(
    dat_path: impl AsRef<Path>,
    forces_path: impl AsRef<Path>,
    strands: &Strands,
) -> Result<f64> {
    let cfg = read_configuration(dat_path)?;
    let pairs = mutual_traps(forces_path)?;
    let es = classify_edges(&cfg.com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None, strands);
    let pos = cfg.pos_nm();
    let mut cx: Vec<f64> = es
        .of_class(EdgeClass::Crossov)
        .into_iter()
        .map(|k| pos.dist(es.edges[k].0, es.edges[k].1))
        .collect();
    Ok(median(&mut cx))
}

/// Median: mean of the two central values for an even-length sample; NaN when empty.
pub(crate) fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// Infer the unstrained crossover length from a design, excluding over-stretched ones.
///
/// Not a plain median — averages only crossovers near the shortest one, since a naive median mixes good and defective crossovers.
#[must_use]
pub fn infer_crossover_rest(cx_lengths: &[f64], tol_nm: f64) -> f64 {
    if cx_lengths.is_empty() {
        return 0.0;
    }
    let refv = cx_lengths.iter().copied().fold(f64::INFINITY, f64::min);
    let sel: Vec<f64> = cx_lengths.iter().copied().filter(|&x| x <= refv + tol_nm).collect();
    sel.iter().sum::<f64>() / sel.len() as f64
}

/// `tol_nm` default of [`infer_crossover_rest`].
pub const INFER_CROSSOVER_TOL_NM: f64 = 0.05;

/// A degenerate backbone step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DegenerateStep {
    /// First vertex.
    pub i: usize,
    /// Second vertex.
    pub j: usize,
    /// Measured length, nm.
    pub length_nm: f64,
}

/// Backbone steps in the input too short to define a direction.
///
/// Empty means clean; see [`crate::units::DEGENERATE_STEP_NM`] for why these must not be used as rest lengths.
#[must_use]
pub fn degenerate_backbone(pos_nm: &Positions, es: &EdgeSet, tol_nm: f64) -> Vec<DegenerateStep> {
    let n = es.edges.len().min(es.class.len());
    (0..n)
        .filter(|&k| es.class[k] == EdgeClass::Backbone)
        .filter_map(|k| {
            let (a, b) = es.edges[k];
            let d = pos_nm.dist(a, b);
            (d < tol_nm).then_some(DegenerateStep { i: a, j: b, length_nm: d })
        })
        .collect()
}

/// [`degenerate_backbone`] with the default tolerance.
#[must_use]
pub fn degenerate_backbone_default(pos_nm: &Positions, es: &EdgeSet) -> Vec<DegenerateStep> {
    degenerate_backbone(pos_nm, es, DEGENERATE_STEP_NM)
}

/// Per-crossover strain, for spotting designs PyfuRNAce could not close.
#[derive(Debug, Clone, Copy)]
pub struct CrossoverRow {
    /// First vertex.
    pub i: usize,
    /// Second vertex.
    pub j: usize,
    /// Length, nm.
    pub length_nm: f64,
    /// Length, Angstrom.
    pub length_ang: f64,
    /// `length_nm - crossover_rest_nm`.
    pub strain_nm: f64,
}

/// When `crossover_rest_nm` is `None`, the plain **median** is used here, not
/// `infer_crossover_rest`; this asymmetry with `build_elastic` is deliberate.
pub fn crossover_report(
    dat_path: impl AsRef<Path>,
    forces_path: impl AsRef<Path>,
    crossover_rest_nm: Option<f64>,
    strands: &Strands,
) -> Result<Vec<CrossoverRow>> {
    let cfg = read_configuration(dat_path)?;
    let pairs = mutual_traps(forces_path)?;
    let pos = cfg.pos_nm();
    let es = classify_edges(&cfg.com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None, strands);
    let cx = es.of_class(EdgeClass::Crossov);
    let rest = match crossover_rest_nm {
        Some(v) => v,
        None => {
            let mut l: Vec<f64> =
                cx.iter().map(|&k| pos.dist(es.edges[k].0, es.edges[k].1)).collect();
            median(&mut l)
        }
    };
    Ok(cx
        .iter()
        .map(|&k| {
            let (i, j) = es.edges[k];
            let l = pos.dist(i, j);
            CrossoverRow { i, j, length_nm: l, length_ang: l * 10.0, strain_nm: l - rest }
        })
        .collect())
}

/// The three (four with `.top`) sibling files of a design, resolved from a stem.
#[derive(Debug, Clone)]
pub struct DesignPaths {
    /// `<stem>.dat`
    pub dat: PathBuf,
    /// `<stem>_forces.txt`
    pub forces: PathBuf,
    /// `<stem>.txt`
    pub txt: PathBuf,
    /// `<stem>.top`
    pub top: PathBuf,
}

impl DesignPaths {
    /// Build from a path stem (no extension).
    #[must_use]
    pub fn from_stem(stem: impl AsRef<Path>) -> Self {
        let s = stem.as_ref();
        let file = s.file_name().map_or_else(String::new, |f| f.to_string_lossy().into_owned());
        let dir = s.parent().map_or_else(PathBuf::new, Path::to_path_buf);
        Self {
            dat: dir.join(format!("{file}.dat")),
            forces: dir.join(format!("{file}_forces.txt")),
            txt: dir.join(format!("{file}.txt")),
            top: dir.join(format!("{file}.top")),
        }
    }
}

#[cfg(test)]
#[path = "../tests/io_elastic_build.rs"]
mod tests;
