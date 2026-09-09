//! Build-time validation of the as-built coordinates against ABSOLUTE covalent limits:
//! every covalent step outside the deposited step envelope and every base pair whose rung
//! departs from the A-form target.
//!
//! Judged against the constants below, never against an edge's own `rest_len`: a step the
//! design tool drew long carries a long rest, so a rest-relative test reports it as
//! satisfied. Nucleotide indices are 0-based here and printed 1-based by the CLI, which is
//! the deposit residue numbering.
//!
//! Long-form notes: docs/physics.md

use std::collections::BTreeMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::geom::Positions;
use crate::io::elastic_build::EdgeClass;
use crate::model::RelaxationCase;
use crate::units::{
    COVALENT_STEP_LOWER_NM, COVALENT_STEP_UPPER_NM, CROSSOVER_REST_NM, CROSSOVER_REST_SD_NM,
    KL_TARGET_NM,
};

/// Absolute upper reach of a covalent step inside one helix, a loop or a linker, nm.
///
/// [`COVALENT_STEP_UPPER_NM`], the deposit envelope's upper limit: pooled 99th percentile
/// 0.699 nm and 99.5th 0.742 nm over the 1226 deposited covalent steps that are not
/// helix-jumping. It sits above the stretched flank-into-loop step of a deposited kissing
/// loop (0.715 nm mean, 0.683-0.754 nm over eight loop halves), which is the longest
/// non-jumping step a real structure is known to make.
pub const REACH_INTRA_NM: f64 = COVALENT_STEP_UPPER_NM;

/// Absolute upper reach of a covalent step that jumps between helices, nm.
///
/// A helix-jumping step is a second population and needs its own limit, or every
/// crossover reads as unreachable: `CROSSOVER_REST_NM + 3 * CROSSOVER_REST_SD_NM`, the
/// three-sigma envelope of the deposited crossover step (0.920 +- 0.066 nm).
pub const REACH_CROSSOVER_NM: f64 = CROSSOVER_REST_NM + 3.0 * CROSSOVER_REST_SD_NM;

/// Absolute lower limit of any covalent step, nm: [`COVALENT_STEP_LOWER_NM`], the pooled
/// 1st percentile of the same deposit envelope (12 of 1226 steps below it, minimum
/// 0.346 nm). Applied to every class, since nothing about a crossover raises its floor.
pub const STEP_FLOOR_NM: f64 = COVALENT_STEP_LOWER_NM;

/// Rung length of an A-form base pair on the centre-of-mass footing, nm: [`KL_TARGET_NM`].
pub const RUNG_TARGET_NM: f64 = KL_TARGET_NM;

/// Tolerance on [`RUNG_TARGET_NM`], nm.
///
/// Largest departure a deposited base pair shows on this footing: 0.0141 nm over the six
/// loop rungs of the deposited kissing-loop motif and 0.0195 nm over its four
/// stem-terminal pairs, rounded up. A design that draws every rung at the target is
/// therefore clean by construction, and the tolerance still admits a real pair.
pub const RUNG_TOL_NM: f64 = 0.02;

/// What kind of covalent step this is, from the built pairing alone.
///
/// Reported beside every step defect because the two reach limits are chosen by
/// [`EdgeClass`], which under the adopted build also applies a coaxial test: a step whose
/// partners are not adjacent but whose two base pairs share one axis is a coaxial seam and
/// stays intra-helical. This field is the pairing without that test, so the two columns
/// together say which population a step belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepTopology {
    /// Both nucleotides paired, partners adjacent: a step along one helix.
    Helix,
    /// Both nucleotides paired, partners not adjacent: the strand changes helix.
    Interhelix,
    /// At most one nucleotide paired: a loop, a linker or a strand end.
    Linker,
}

impl StepTopology {
    /// String label, for reports and CSV.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Helix => "helix",
            Self::Interhelix => "interhelix",
            Self::Linker => "linker",
        }
    }
}

/// Which absolute limit the built geometry broke.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum BuiltDefectClass {
    /// A covalent step longer than one nucleotide step can span.
    UnreachableLinker,
    /// A covalent step shorter than the covalent floor.
    CompressedStep,
    /// A base pair whose rung departs from the A-form target.
    MalformedRung,
}

impl BuiltDefectClass {
    /// String label, for reports and CSV.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::UnreachableLinker => "unreachable_linker",
            Self::CompressedStep => "compressed_step",
            Self::MalformedRung => "malformed_rung",
        }
    }

    /// Every class, in report order.
    #[must_use]
    pub fn all() -> [Self; 3] {
        [Self::UnreachableLinker, Self::CompressedStep, Self::MalformedRung]
    }
}

/// One built-geometry defect, keyed by the nucleotide pair it sits on.
#[derive(Debug, Clone)]
pub struct BuiltDefect {
    /// Which limit was broken.
    pub class: BuiltDefectClass,
    /// Lower 0-based nucleotide index.
    pub i: usize,
    /// Upper 0-based nucleotide index. `i + 1` for a step, the partner for a rung.
    pub j: usize,
    /// Built length of the edge, nm.
    pub length_nm: f64,
    /// The limit it broke, nm. The target itself for a rung.
    pub limit_nm: f64,
    /// Signed excess over the limit, nm. Negative for a compressed step.
    pub excess_nm: f64,
    /// The edge's model class.
    pub edge_class: EdgeClass,
    /// Built pairing topology; `None` for a rung defect, which has one by construction.
    pub topology: Option<StepTopology>,
    /// Index into [`RelaxationCase::segments`] of the helix segment the defect falls in,
    /// or `None` when neither nucleotide is in a segment.
    pub stack: Option<usize>,
    /// Number of base pairs in that segment.
    pub stack_bp: usize,
}

impl BuiltDefect {
    /// `"i-j"` on the 1-based numbering the deposits and the exporter use.
    #[must_use]
    pub fn key(&self) -> String {
        format!("{}-{}", self.i + 1, self.j + 1)
    }
}

/// Every built-geometry defect of one design, with the population each limit was applied to.
#[derive(Debug, Clone, Default)]
pub struct BuiltValidation {
    /// Defects, worst-first within each class.
    pub defects: Vec<BuiltDefect>,
    /// Covalent steps judged: every `(i, i+1)` edge of class [`EdgeClass::Backbone`] or
    /// [`EdgeClass::Crossov`].
    pub steps_judged: usize,
    /// Of those, the ones the model classes as helix-jumping, so the ones that got
    /// [`REACH_CROSSOVER_NM`].
    pub steps_crossover_class: usize,
    /// Of those, the ones whose two nucleotides pair into non-adjacent partners. Exceeds
    /// `steps_crossover_class` by the coaxial seams, which share one helical axis.
    pub steps_interhelix_topology: usize,
    /// Rungs judged: every [`EdgeClass::Rung`] edge. Base pairs of a loop judged open at
    /// build carry no rung edge and are not judged, since their built gap is the openness.
    pub rungs_judged: usize,
}

impl BuiltValidation {
    /// Count of defects in one class.
    #[must_use]
    pub fn count(&self, c: BuiltDefectClass) -> usize {
        self.defects.iter().filter(|d| d.class == c).count()
    }

    /// Per-class counts, in report order.
    #[must_use]
    pub fn counts(&self) -> BTreeMap<&'static str, usize> {
        BuiltDefectClass::all().iter().map(|&c| (c.as_str(), self.count(c))).collect()
    }

    /// Defects of one class, worst-first.
    #[must_use]
    pub fn of_class(&self, c: BuiltDefectClass) -> Vec<&BuiltDefect> {
        self.defects.iter().filter(|d| d.class == c).collect()
    }

    /// The 0-based nucleotide pairs carrying a step defect, for the export join.
    #[must_use]
    pub fn step_keys(&self) -> Vec<(usize, usize)> {
        self.defects
            .iter()
            .filter(|d| d.class != BuiltDefectClass::MalformedRung)
            .map(|d| (d.i, d.j))
            .collect()
    }

    /// One CSV row per defect, header first.
    #[must_use]
    pub fn csv(&self, design: &str) -> String {
        let mut s = String::from(
            "design,class,res_i,res_j,length_nm,limit_nm,excess_nm,edge_class,topology,stack,stack_bp\n",
        );
        for d in &self.defects {
            s.push_str(&format!(
                "{design},{},{},{},{:.4},{:.4},{:.4},{},{},{},{}\n",
                d.class.as_str(),
                d.i + 1,
                d.j + 1,
                d.length_nm,
                d.limit_nm,
                d.excess_nm,
                d.edge_class.as_str(),
                d.topology.map_or("", StepTopology::as_str),
                d.stack.map_or(String::from(""), |k| k.to_string()),
                d.stack_bp,
            ));
        }
        s
    }
}

/// Partner index per nucleotide from the annotated pairs, `usize::MAX` when unpaired.
fn partner_map(n: usize, pairs: &[(usize, usize)]) -> Vec<usize> {
    let mut p = vec![usize::MAX; n];
    for &(a, b) in pairs {
        if a < n && b < n {
            p[a] = b;
            p[b] = a;
        }
    }
    p
}

/// Segment index per nucleotide, `None` when the nucleotide is in no helix segment,
/// paired with the base-pair count of each segment.
fn segment_map(n: usize, segments: &[Vec<(usize, usize)>]) -> (Vec<Option<usize>>, Vec<usize>) {
    let mut seg = vec![None; n];
    let sizes: Vec<usize> = segments.iter().map(Vec::len).collect();
    for (k, s) in segments.iter().enumerate() {
        for &(a, b) in s {
            if a < n {
                seg[a] = Some(k);
            }
            if b < n {
                seg[b] = Some(k);
            }
        }
    }
    (seg, sizes)
}

/// Built pairing topology of the covalent step `(i, j)`.
fn topology_of(p: &[usize], i: usize, j: usize) -> StepTopology {
    let (pi, pj) = (p[i], p[j]);
    if pi == usize::MAX || pj == usize::MAX {
        return StepTopology::Linker;
    }
    // Partners adjacent in either direction: the pair step of one helix.
    if pi.abs_diff(pj) == 1 {
        StepTopology::Helix
    } else {
        StepTopology::Interhelix
    }
}

/// Classify every built-geometry defect of `case` at its as-built coordinates.
///
/// Covalent steps are the `(i, i+1)` edges; each is judged against [`REACH_INTRA_NM`] or
/// [`REACH_CROSSOVER_NM`] by its [`EdgeClass`], and against [`STEP_FLOOR_NM`] regardless.
/// Rungs are judged against [`RUNG_TARGET_NM`] +- [`RUNG_TOL_NM`].
#[must_use]
pub fn validate_built(case: &RelaxationCase) -> BuiltValidation {
    validate_positions(case, &case.pos_built)
}

/// [`validate_built`] against arbitrary coordinates, so a relaxed geometry can be put
/// through the same limits.
#[must_use]
pub fn validate_positions(case: &RelaxationCase, pos: &Positions) -> BuiltValidation {
    validate_edges(pos, &case.edges, &case.edge_class, &case.pairs, &case.segments)
}

/// [`validate_built`] on loose parts, for a caller holding an edge list without a case.
///
/// `edge_class` shorter than `edges` leaves the trailing edges unjudged.
#[must_use]
pub fn validate_edges(
    pos: &Positions,
    edges: &[(usize, usize)],
    edge_class: &[EdgeClass],
    pairs: &[(usize, usize)],
    segments: &[Vec<(usize, usize)>],
) -> BuiltValidation {
    let n = pos.len();
    let p = partner_map(n, pairs);
    let (seg, sizes) = segment_map(n, segments);
    let mut out = BuiltValidation::default();

    for (k, &(a, b)) in edges.iter().enumerate() {
        let Some(&class) = edge_class.get(k) else { break };
        let (i, j) = (a.min(b), a.max(b));
        let len = pos.dist(i, j);
        match class {
            EdgeClass::Backbone | EdgeClass::Crossov => {
                // Only the chain steps; a crossover edge is one by construction.
                if j != i + 1 {
                    continue;
                }
                out.steps_judged += 1;
                let topo = topology_of(&p, i, j);
                if class == EdgeClass::Crossov {
                    out.steps_crossover_class += 1;
                }
                if topo == StepTopology::Interhelix {
                    out.steps_interhelix_topology += 1;
                }
                let reach =
                    if class == EdgeClass::Crossov { REACH_CROSSOVER_NM } else { REACH_INTRA_NM };
                let stack = seg[i].or(seg[j]);
                if len > reach {
                    out.defects.push(BuiltDefect {
                        class: BuiltDefectClass::UnreachableLinker,
                        i,
                        j,
                        length_nm: len,
                        limit_nm: reach,
                        excess_nm: len - reach,
                        edge_class: class,
                        topology: Some(topo),
                        stack,
                        stack_bp: stack.map_or(0, |s| sizes[s]),
                    });
                } else if len < STEP_FLOOR_NM {
                    out.defects.push(BuiltDefect {
                        class: BuiltDefectClass::CompressedStep,
                        i,
                        j,
                        length_nm: len,
                        limit_nm: STEP_FLOOR_NM,
                        excess_nm: len - STEP_FLOOR_NM,
                        edge_class: class,
                        topology: Some(topo),
                        stack,
                        stack_bp: stack.map_or(0, |s| sizes[s]),
                    });
                }
            }
            EdgeClass::Rung => {
                out.rungs_judged += 1;
                let dev = len - RUNG_TARGET_NM;
                if dev.abs() > RUNG_TOL_NM {
                    let stack = seg[i].or(seg[j]);
                    out.defects.push(BuiltDefect {
                        class: BuiltDefectClass::MalformedRung,
                        i,
                        j,
                        length_nm: len,
                        limit_nm: RUNG_TARGET_NM,
                        excess_nm: dev,
                        edge_class: class,
                        topology: None,
                        stack,
                        stack_bp: stack.map_or(0, |s| sizes[s]),
                    });
                }
            }
            EdgeClass::DiagonalT | EdgeClass::DiagonalB => {}
        }
    }

    out.defects.sort_by(|x, y| {
        x.class
            .cmp(&y.class)
            .then(y.excess_nm.abs().total_cmp(&x.excess_nm.abs()))
            .then(x.i.cmp(&y.i))
    });
    out
}

/// One row of an external per-step export diagnostic: a covalent step, the class the
/// diagnostic gave it, and whether it read as a defect there.
#[derive(Debug, Clone)]
pub struct ExportedStep {
    /// Lower 0-based nucleotide index.
    pub i: usize,
    /// Upper 0-based nucleotide index.
    pub j: usize,
    /// The diagnostic's own class label, carried through verbatim.
    pub class: String,
    /// Whether the diagnostic flagged this step.
    pub defect: bool,
}

/// Parse a per-step export diagnostic table: comma-separated, one header line, columns
/// found by name (`res_i`, `res_j`, `cls`, and a `*_defect` column).
///
/// Residue numbers are 1-based in the file and 0-based in the returned rows. Rows whose
/// defect cell is empty (the residue was absent from the export) are dropped, not
/// counted as clean. No quoted-field handling: the tables this reads have none.
///
/// `path` is carried for the error message only; the caller does the reading.
///
/// # Errors
///
/// When the table is empty or lacks one of the four columns.
pub fn parse_export_steps(path: &Path, text: &str) -> Result<Vec<ExportedStep>> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| Error::format(path, "export step table is empty"))?
        .split(',')
        .map(str::trim)
        .collect();
    let col = |name: &str| header.iter().position(|h| *h == name);
    let (ci, cj, cc) = match (col("res_i"), col("res_j"), col("cls")) {
        (Some(a), Some(b), Some(c)) => (a, b, c),
        _ => {
            return Err(Error::format(path, "export step table needs res_i, res_j and cls columns"))
        }
    };
    let cd = header
        .iter()
        .position(|h| h.ends_with("_defect"))
        .ok_or_else(|| Error::format(path, "export step table needs a *_defect column"))?;

    let mut out = Vec::new();
    for line in lines {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() <= cd.max(ci).max(cj).max(cc) {
            continue;
        }
        let flag = f[cd].trim();
        if flag.is_empty() {
            continue;
        }
        let (Ok(ri), Ok(rj)) = (f[ci].trim().parse::<usize>(), f[cj].trim().parse::<usize>())
        else {
            continue;
        };
        if ri == 0 || rj == 0 {
            continue;
        }
        out.push(ExportedStep {
            i: ri.min(rj) - 1,
            j: ri.max(rj) - 1,
            class: f[cc].trim().to_string(),
            defect: matches!(flag, "True" | "true" | "TRUE" | "1"),
        });
    }
    Ok(out)
}

/// The acceptance test: every exported backbone defect must sit on a built defect.
#[derive(Debug, Clone, Default)]
pub struct Scoreboard {
    /// Export steps read from the diagnostic.
    pub steps_read: usize,
    /// Of those, the ones flagged as defects.
    pub exported_defects: usize,
    /// Exported defects sitting on a built step defect at the same nucleotide pair.
    pub explained_by_built: usize,
    /// Exported defects not on a built step defect, but with a nucleotide in a malformed
    /// rung. Counted apart so the strict number is never inflated by it.
    pub explained_by_rung: usize,
    /// Exported defects with no built defect at all. The gap the programme closes.
    pub unexplained: usize,
    /// `unexplained` split by the diagnostic's own class.
    pub unexplained_by_class: BTreeMap<String, usize>,
    /// `explained_by_built` split the same way.
    pub explained_by_class: BTreeMap<String, usize>,
}

/// Join an export diagnostic against a built validation, keyed by nucleotide pair.
#[must_use]
pub fn scoreboard(v: &BuiltValidation, exported: &[ExportedStep]) -> Scoreboard {
    let steps: std::collections::HashSet<(usize, usize)> = v.step_keys().into_iter().collect();
    let mut rung_nt = std::collections::HashSet::new();
    for d in v.of_class(BuiltDefectClass::MalformedRung) {
        rung_nt.insert(d.i);
        rung_nt.insert(d.j);
    }
    let mut s = Scoreboard { steps_read: exported.len(), ..Scoreboard::default() };
    for e in exported.iter().filter(|e| e.defect) {
        s.exported_defects += 1;
        if steps.contains(&(e.i, e.j)) {
            s.explained_by_built += 1;
            *s.explained_by_class.entry(e.class.clone()).or_default() += 1;
        } else if rung_nt.contains(&e.i) || rung_nt.contains(&e.j) {
            s.explained_by_rung += 1;
        } else {
            s.unexplained += 1;
            *s.unexplained_by_class.entry(e.class.clone()).or_default() += 1;
        }
    }
    s
}

#[cfg(test)]
#[path = "../tests/analysis_validate.rs"]
mod tests;
