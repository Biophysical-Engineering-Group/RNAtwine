//! Port of `rnatwine/io/elastic_build.py`: the oxDNA configuration reader, the
//! mutual-trap (base pair) reader, and the edge classifier.
//!
//! Crossover rest lengths must **not** use the intra-helical bond length; they
//! come from an unstrained reference design or from [`infer_crossover_rest`].

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::geom::{Positions, Vec3};
use crate::units::{CROSSOVER_THRESHOLD_OXU, DEGENERATE_STEP_NM, OXU_TO_NM};

/// An oxDNA `.dat`/`.conf` configuration.
///
/// Python `read_configuration` returns only `(com, a1, a3)`; the box line is
/// parsed here as well because the app needs it for the viewport and throwing it
/// away would mean re-reading the file.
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
/// Python: `read_configuration`, which does
/// `rows = [l.split() for l in lines[3:] if l.strip()]` then takes columns 0..9.
/// The three skipped lines are `t = ...`, `b = ...`, `E = ...`. Blank lines
/// anywhere in the body are dropped, matching the `if l.strip()` filter — an
/// export with a trailing newline must not yield a phantom nucleotide.
///
/// Unlike Python this errors on a row with fewer than nine columns rather than
/// raising an opaque `IndexError` from inside a list comprehension.
pub fn read_configuration(path: impl AsRef<Path>) -> Result<Configuration> {
    let path = path.as_ref();
    let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    // Python splits on "\n" (not `splitlines`), so a lone "\r" would stay inside
    // the token; `str::lines` additionally strips a trailing "\r", which is
    // strictly more forgiving and cannot change the parse of a clean export.
    let lines: Vec<&str> = text.lines().collect();
    if lines.len() < 3 {
        return Err(Error::format(
            path,
            format!(
                "only {} lines; need at least the 3-line header",
                lines.len()
            ),
        ));
    }

    let time = parse_header_scalars(lines[0], 't')
        .first()
        .copied()
        .unwrap_or(0.0);
    let bs = parse_header_scalars(lines[1], 'b');
    let box_size: Vec3 = if bs.len() >= 3 {
        [bs[0], bs[1], bs[2]]
    } else {
        [0.0, 0.0, 0.0]
    };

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
                format!(
                    "line {}: {} columns, need >= 9 (com x3, a1 x3, a3 x3)",
                    ln + 1,
                    f.len()
                ),
            ));
        }
        let mut v = [0.0f64; 9];
        for (k, tok) in f[..9].iter().enumerate() {
            v[k] = tok.parse::<f64>().map_err(|_| {
                Error::format(
                    path,
                    format!("line {}: column {k} is not a float: {tok:?}", ln + 1),
                )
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
    it.next()
        .unwrap_or("")
        .split_whitespace()
        .filter_map(|t| t.parse::<f64>().ok())
        .collect()
}

/// Read base pairs from an oxDNA external-forces file, as sorted `(i, j)` with
/// `i < j` and duplicates removed.
///
/// Python: `read_mutual_traps`. Each mutual trap is declared twice (once per
/// direction), so the set-then-sort is what collapses `(i,j)` and `(j,i)`.
///
/// The Python regexes are `\{(.*?)\}` for the blocks and
/// `(\w+)\s*=\s*([\-\d\.eE]+)` for the key/values; a block is used only when it
/// carries both `particle` and `ref_particle`. This port keeps that contract but
/// scans linearly instead of running a regex engine, and skips any block missing
/// either key exactly as the Python `if` does.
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
            // Python's value pattern is [\-\d\.eE]+, so it matches the leading
            // numeric run and ignores anything after it.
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

/// Yield the text inside each `{ ... }` block, non-greedy, as Python's
/// `re.findall(r"\{(.*?)\}", txt, re.S)` does.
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
/// Python stores these as a numpy `<U9` string array. The comment in the Python
/// source is emphatic that a `<U8` dtype **silently** truncates both
/// `"diagonalT"` and `"diagonalB"` to `"diagonal"`, collapsing the two edge sets
/// into one and making any per-diagonal stiffness a no-op. An enum removes that
/// failure mode by construction, which is the main reason this is not a `String`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EdgeClass {
    /// Intra-helical covalent step.
    Backbone,
    /// Covalent step that jumps between helices. Python label `"crossov"`.
    Crossov,
    /// A base pair. Python label `"rung"`.
    Rung,
    /// Twist-dominant cross-diagonal `i -> j-1` of a base-pair step.
    DiagonalT,
    /// Bend-sensitive cross-diagonal `i+1 -> j` of a base-pair step.
    DiagonalB,
}

impl EdgeClass {
    /// The exact Python string label, for reports and parity dumps.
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

/// The edge list plus its per-edge class labels — Python's `(edges, cls)` tuple.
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
        (0..self.class.len())
            .filter(|&k| self.class[k] == c)
            .collect()
    }
    /// Count of edges of a given class.
    #[must_use]
    pub fn count(&self, c: EdgeClass) -> usize {
        self.class.iter().filter(|&&x| x == c).count()
    }
}

/// Build the edge list and its per-edge class labels.
///
/// Python: `classify_edges`. `com_oxu` must be in **oxDNA units**, because
/// `crossover_threshold` is.
///
/// `skip_pairs` — annotated base pairs that must **not** become `rung`/`diagonal`
/// stack edges. Pass the pairs of every OPEN kissing loop: their as-built
/// distance is the splayed one, and a stack edge resting there at `K_STACK`
/// (3e5 pN/nm) holds the loop open against its own KL spring at 60 pN/nm, so the
/// loop can never close. This one fix took a nanopore case from best energy
/// 645.63 to 0.0136.
///
/// A diagonal spans the *step* between pair `(i, j)` and pair `(i+1, j-1)`, so it
/// is skipped when **either** of those pairs is excluded — otherwise its rest
/// length cements the excluded pair's geometry anyway.
#[must_use]
pub fn classify_edges(
    com_oxu: &Positions,
    pairs: &[(usize, usize)],
    with_diagonals: bool,
    crossover_threshold: f64,
    skip_pairs: Option<&[(usize, usize)]>,
) -> EdgeSet {
    let n = com_oxu.len();
    let mut out = EdgeSet::default();

    for i in 0..n.saturating_sub(1) {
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
    // `partner` maps each paired index to its partner, as Python's dict does.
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
            // Python: `if partner.get(i + 1) != j - 1: continue`. With j == 0 the
            // Python expression `j - 1` is -1, which no partner index can equal,
            // so the step is skipped; `checked_sub` reproduces that instead of
            // wrapping to usize::MAX.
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

/// [`classify_edges`] with the Python defaults (`with_diagonals=True`,
/// `crossover_threshold=CROSSOVER_THRESHOLD_OXU`, `skip_pairs=None`).
#[must_use]
pub fn classify_edges_default(com_oxu: &Positions, pairs: &[(usize, usize)]) -> EdgeSet {
    classify_edges(com_oxu, pairs, true, CROSSOVER_THRESHOLD_OXU, None)
}

/// Edge lengths in nm, given positions already in nm.
#[must_use]
pub fn edge_lengths(pos_nm: &Positions, edges: &[(usize, usize)]) -> Vec<f64> {
    edges.iter().map(|&(a, b)| pos_nm.dist(a, b)).collect()
}

/// Median crossover length (nm) in a design taken to be unstrained.
///
/// Python: `crossover_rest_from`. Use the good member of a design pair as the
/// reference for the strained one. Note this is the plain median — the
/// single-design fallback is [`infer_crossover_rest`], which is deliberately not
/// a median, for the reason documented there.
pub fn crossover_rest_from(
    dat_path: impl AsRef<Path>,
    forces_path: impl AsRef<Path>,
) -> Result<f64> {
    let cfg = read_configuration(dat_path)?;
    let pairs = read_mutual_traps(forces_path)?;
    let es = classify_edges(&cfg.com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None);
    let pos = cfg.pos_nm();
    let mut cx: Vec<f64> = es
        .of_class(EdgeClass::Crossov)
        .into_iter()
        .map(|k| pos.dist(es.edges[k].0, es.edges[k].1))
        .collect();
    Ok(median(&mut cx))
}

/// `np.median`: mean of the two central values for an even-length sample.
fn median(v: &mut [f64]) -> f64 {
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

/// Infer the unstrained crossover length from a single design, excluding the
/// over-stretched ones.
///
/// Python: `infer_crossover_rest`. A plain median fails here: with the four
/// crossovers of `Origami_2` (1.147, 1.147, 1.402, 1.731 nm) it returns
/// ~1.27 nm, which is **not the length of any actual bond** — it splits the
/// difference between the good crossovers and the defective ones, so relaxation
/// would then shorten the good ones and under-correct the bad ones.
///
/// Instead: take the shortest crossover as the reference (a designed crossover
/// can be stretched by an unsatisfiable KL but not compressed below its natural
/// length) and average over all crossovers within `tol_nm` of it. For
/// `Origami_2` this returns 1.1469 nm — the value the unstrained `Origami` gives.
#[must_use]
pub fn infer_crossover_rest(cx_lengths: &[f64], tol_nm: f64) -> f64 {
    if cx_lengths.is_empty() {
        return 0.0;
    }
    let refv = cx_lengths.iter().copied().fold(f64::INFINITY, f64::min);
    let sel: Vec<f64> = cx_lengths
        .iter()
        .copied()
        .filter(|&x| x <= refv + tol_nm)
        .collect();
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
/// Python: `degenerate_backbone`. An empty list means the configuration is
/// clean; see [`crate::units::DEGENERATE_STEP_NM`] for why these must not be
/// used as rest lengths.
#[must_use]
pub fn degenerate_backbone(pos_nm: &Positions, es: &EdgeSet, tol_nm: f64) -> Vec<DegenerateStep> {
    let n = es.edges.len().min(es.class.len());
    (0..n)
        .filter(|&k| es.class[k] == EdgeClass::Backbone)
        .filter_map(|k| {
            let (a, b) = es.edges[k];
            let d = pos_nm.dist(a, b);
            (d < tol_nm).then_some(DegenerateStep {
                i: a,
                j: b,
                length_nm: d,
            })
        })
        .collect()
}

/// [`degenerate_backbone`] with the Python default tolerance.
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

/// Python: `crossover_report`. When `crossover_rest_nm` is `None` the Python code
/// uses the plain **median** here, not `infer_crossover_rest`; that asymmetry
/// with `build_elastic` is preserved deliberately — see `PORT_LOG.md`.
pub fn crossover_report(
    dat_path: impl AsRef<Path>,
    forces_path: impl AsRef<Path>,
    crossover_rest_nm: Option<f64>,
) -> Result<Vec<CrossoverRow>> {
    let cfg = read_configuration(dat_path)?;
    let pairs = read_mutual_traps(forces_path)?;
    let pos = cfg.pos_nm();
    let es = classify_edges(&cfg.com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None);
    let cx = es.of_class(EdgeClass::Crossov);
    let rest = match crossover_rest_nm {
        Some(v) => v,
        None => {
            let mut l: Vec<f64> = cx
                .iter()
                .map(|&k| pos.dist(es.edges[k].0, es.edges[k].1))
                .collect();
            median(&mut l)
        }
    };
    Ok(cx
        .iter()
        .map(|&k| {
            let (i, j) = es.edges[k];
            let l = pos.dist(i, j);
            CrossoverRow {
                i,
                j,
                length_nm: l,
                length_ang: l * 10.0,
                strain_nm: l - rest,
            }
        })
        .collect())
}

/// The three (four with `.top`) sibling files of a design, resolved from a stem.
///
/// Not in the Python source — there the caller passes each path. Added because
/// every Rust entry point wants the same paths and the `_forces.txt` suffix is
/// easy to get wrong.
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
        let file = s
            .file_name()
            .map_or_else(String::new, |f| f.to_string_lossy().into_owned());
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
mod tests {
    use super::*;
    use std::io::Write;

    fn tmp(name: &str, body: &str) -> PathBuf {
        let p = std::env::temp_dir().join(format!("rnatwine_test_{name}"));
        let mut f = fs::File::create(&p).unwrap();
        f.write_all(body.as_bytes()).unwrap();
        p
    }

    #[test]
    fn reads_a_minimal_configuration() {
        let p = tmp(
            "cfg.dat",
            "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n\
             0 0 0 1 0 0 0 0 1\n1 0 0 1 0 0 0 0 1\n\n",
        );
        let c = read_configuration(&p).unwrap();
        assert_eq!(
            c.n(),
            2,
            "a trailing blank line must not become a nucleotide"
        );
        assert_eq!(c.box_size, [1000.0, 1000.0, 1000.0]);
        assert_eq!(c.a3.row(0), [0.0, 0.0, 1.0]);
        assert!((c.pos_nm().row(1)[0] - OXU_TO_NM).abs() < 1e-15);
    }

    #[test]
    fn rejects_a_short_row() {
        let p = tmp("short.dat", "t = 0\nb = 1 1 1\nE = 0 0 0\n0 0 0 1 0 0\n");
        assert!(matches!(read_configuration(&p), Err(Error::Format { .. })));
    }

    #[test]
    fn mutual_traps_dedupe_both_directions() {
        let p = tmp(
            "f.txt",
            "{\ntype = mutual_trap\nparticle = 26\nref_particle = 21\nstiff = 0.09\n}\n\n\
             {\ntype = mutual_trap\nparticle = 21\nref_particle = 26\nstiff = 0.09\n}\n\
             {\ntype = repulsion_plane\nstiff = 1\n}\n",
        );
        assert_eq!(read_mutual_traps(&p).unwrap(), vec![(21, 26)]);
    }

    #[test]
    fn classify_splits_backbone_from_crossover() {
        // Step 0->1 is 1.0 oU (backbone), 1->2 is 1.5 oU (crossover).
        let com = Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0], [2.5, 0.0, 0.0]]);
        let es = classify_edges_default(&com, &[]);
        assert_eq!(es.class, vec![EdgeClass::Backbone, EdgeClass::Crossov]);
    }

    #[test]
    fn diagonals_come_in_distinct_t_and_b_sets() {
        // Two stacked pairs: (0,3) and (1,2). Vertex-adjacent pairs like these
        // exist only in a synthetic case (see the self-edge test below), so this
        // exercises the intended path on a longer stack: pairs (0,5) / (1,4),
        // where (1,4) has no stacked successor.
        let com = Positions::from_rows(&[
            [0.0; 3],
            [0.4, 0.0, 0.0],
            [0.8, 0.0, 0.0],
            [0.8, 1.0, 0.0],
            [0.4, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ]);
        let es = classify_edges_default(&com, &[(0, 5), (1, 4)]);
        assert_eq!(es.count(EdgeClass::Rung), 2);
        // The two diagonal sets must stay separate — a `<U8` numpy dtype
        // silently merged them on the Python side.
        assert_eq!(es.count(EdgeClass::DiagonalT), 1);
        assert_eq!(es.count(EdgeClass::DiagonalB), 1);
        assert!(es.edges.contains(&(0, 4)) && es.edges.contains(&(1, 5)));
    }

    #[test]
    fn vertex_adjacent_pairs_produce_python_s_zero_length_self_diagonals() {
        // FAITHFUL PORT OF A PYTHON BUG. With pairs (0,3) and (1,2), the step
        // rooted at (1,2) satisfies `partner[2] == 1`, so Python emits the
        // diagonals (1, 2-1) = (1,1) and (1+1, 2) = (2,2) — two ZERO-LENGTH
        // edges at k_diagonal, whose rest length is 0 and whose direction is
        // undefined. Verified against the Python function directly.
        //
        // It cannot fire on a real export: it needs two base pairs on
        // consecutive indices, and every hairpin in the design registry has an
        // unpaired loop between the strands. Measured over all six parity
        // fixtures: 0 self-edges, minimum edge length 0.42 nm. Reproduced here
        // rather than silently fixed, so a divergence would be a deliberate
        // decision and not an accident. See PORT_LOG.md.
        let com =
            Positions::from_rows(&[[0.0; 3], [0.4, 0.0, 0.0], [0.4, 1.0, 0.0], [0.0, 1.0, 0.0]]);
        let es = classify_edges_default(&com, &[(0, 3), (1, 2)]);
        assert_eq!(es.count(EdgeClass::DiagonalT), 2);
        assert_eq!(es.count(EdgeClass::DiagonalB), 2);
        assert!(
            es.edges.contains(&(1, 1)),
            "Python emits this degenerate self-edge"
        );
        assert!(es.edges.contains(&(2, 2)));
    }

    #[test]
    fn skip_pairs_drops_rungs_and_the_touching_diagonals() {
        let com =
            Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
        let es = classify_edges(
            &com,
            &[(0, 3), (1, 2)],
            true,
            CROSSOVER_THRESHOLD_OXU,
            Some(&[(1, 2)]),
        );
        assert_eq!(es.count(EdgeClass::Rung), 1);
        assert_eq!(
            es.count(EdgeClass::DiagonalT) + es.count(EdgeClass::DiagonalB),
            0
        );
    }

    #[test]
    fn infer_crossover_rest_beats_the_median_on_origami_2() {
        // The exact sample from the Python docstring.
        let cx = [1.147, 1.147, 1.402, 1.731];
        let inferred = infer_crossover_rest(&cx, INFER_CROSSOVER_TOL_NM);
        assert!((inferred - 1.147).abs() < 1e-12, "got {inferred}");
        let mut m = cx.to_vec();
        let med = median(&mut m);
        assert!(
            (med - 1.2745).abs() < 1e-12,
            "median is the wrong answer: {med}"
        );
    }

    #[test]
    fn degenerate_steps_are_flagged() {
        let pos = Positions::from_rows(&[[0.0; 3], [2e-6, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let es = EdgeSet {
            edges: vec![(0, 1), (1, 2)],
            class: vec![EdgeClass::Backbone, EdgeClass::Backbone],
        };
        let d = degenerate_backbone_default(&pos, &es);
        assert_eq!(d.len(), 1);
        assert_eq!((d[0].i, d[0].j), (0, 1));
    }

    #[test]
    fn design_paths_get_the_forces_suffix_right() {
        let p = DesignPaths::from_stem("/x/y/origami_base");
        assert!(p.forces.ends_with("origami_base_forces.txt"));
        assert!(p.txt.ends_with("origami_base.txt"));
    }
}
