//! Scans a folder for designs so the app can be pointed at a directory instead of one file of a triple.
//!
//! A design is loadable only if it will actually build: `build_case` needs a formed KL, a closed pseudoknot helix, or a reference design to supply a template.
//! Reference need is decided by reproducing steps 2 and 4 of `build_case`'s template chain, using the same closed-KL and dot-bracket-helix predicates.
//! A scan reads only each design's `.dat` and `.txt`; it never calls `build_case` or builds a model.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rnatwine_core::geom::Positions;
use rnatwine_core::io::elastic_build as eb;
use rnatwine_core::io::pyfurnace_pk as pk;
use rnatwine_core::units::{KL_TARGET_NM, OXU_TO_NM};

use crate::session::DesignFiles;

/// Tolerance on a formed kissing-loop pair distance, nm.
/// Matches the `build_case` default so this module and the builder cannot drift apart.
pub const KL_TOL_NM: f64 = 0.15;

/// Minimum base pairs for a dot-bracket helix to be a template candidate.
/// Must match the value `build_case` passes to `pk_helices_from_structure`.
pub const TEMPLATE_MIN_BP: usize = 6;

/// Where a design's KL template will come from when it is built.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TemplateSource {
    /// A closed kissing loop declared by this design. `build_case` step 2.
    ClosedKl {
        /// The pseudoknot dict key.
        key: String,
    },
    /// A closed pseudoknot helix read off the dot-bracket string, when the
    /// declared loops are all open. `build_case` step 4.
    DotBracket {
        /// Candidate helices that measure closed.
        n_closed: usize,
        /// Pseudoknot helices found in the structure string at all.
        n_total: usize,
    },
    /// Neither self-sourcing branch yields a template, so the design falls back to
    /// the baked 3HT motif, `build_case`'s terminal step.
    Baked3ht,
}

impl TemplateSource {
    /// Whether the design will fall back to the baked default rather than a motif
    /// measured from geometry.
    #[must_use]
    pub fn is_baked_default(&self) -> bool {
        matches!(self, Self::Baked3ht)
    }

    /// A short phrase for a table cell.
    #[must_use]
    pub fn label(&self) -> String {
        match self {
            Self::ClosedKl { key } => format!("closed KL {key}"),
            Self::DotBracket { n_closed, n_total } => {
                format!("dot-bracket ({n_closed}/{n_total} helices closed)")
            }
            // Must not print "needs a reference" here — it does not; see the
            // variant docs.
            Self::Baked3ht => "baked 3HT motif (built-in default)".into(),
        }
    }
}

/// Whether this design can be handed to `build_case` as-is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Loadability {
    /// It will build with no reference. Carries the template branch that will
    /// supply the geometry.
    Ready(TemplateSource),
    /// It will not build regardless of a reference, and this is why.
    /// Always reported: an unreadable `.dat` or an out-of-range pseudoknot pair must
    /// surface to the user. A half-declared entry is not one of these — it builds.
    Blocked {
        /// What went wrong, in the words the builder or the parser used.
        reason: String,
    },
}

impl Loadability {
    /// Whether a click will produce a structure rather than an error.
    /// Only [`Self::Blocked`] is not loadable; a design with no closed loop still builds via the baked motif.
    #[must_use]
    pub fn is_loadable(&self) -> bool {
        match self {
            Self::Ready(_) => true,
            Self::Blocked { .. } => false,
        }
    }
}

/// A sibling design that could supply a coarse KL template.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReferenceCandidate {
    /// The sibling's name.
    pub name: String,
    /// Its `.dat`.
    pub dat: PathBuf,
    /// Its `.txt`.
    pub txt: PathBuf,
    /// What this candidate IS — nucleotide count and which template branch would
    /// supply the geometry. Descriptive, with no claim that it is the right pick.
    pub what: String,
}

impl ReferenceCandidate {
    /// The pair `CaseOptions::with_reference` and `SolveHandle::spawn` take.
    #[must_use]
    pub fn pair(&self) -> (PathBuf, PathBuf) {
        (self.dat.clone(), self.txt.clone())
    }
}

/// One complete design found by a scan.
#[derive(Debug, Clone)]
pub struct Design {
    /// The stem, which is the design's name.
    pub name: String,
    /// The triple plus optional `.top`.
    pub files: DesignFiles,
    /// Directory the triple lives in — the registry's own subdirectory, or the
    /// scanned root for a flat layout.
    pub dir: PathBuf,
    /// Nucleotides, from the parsed `.dat`.
    pub n_nt: usize,
    /// Whether a `.top` is present. Absent is normal: `origami_plus2` ships
    /// without one.
    pub has_top: bool,
    /// Whether the recovered sequence carries `N`/`K` placeholders.
    /// If so, export draws a random pair-consistent sequence rather than the designed one.
    pub has_placeholders: bool,
    /// Kissing loops declared in the `Pseudoknots info:` block.
    pub n_declared_kl: usize,
    /// Declared loops whose pairs all measure closed in the built coordinates.
    pub n_closed_kl: usize,
    /// Half-declared entries: kissing loops with no partner. They build unrestrained, so
    /// this is reporting, not gating — and they are not in `n_declared_kl`.
    pub n_unpaired_kl: usize,
    /// Of those, the ones whose range the dot-bracket pairs to another region, meaning a
    /// build leaves out an interaction the design declares.
    pub n_unpaired_partner_in_structure: usize,
    /// Whether it will build, and which motif it resolved to.
    pub loadability: Loadability,
    /// Siblings in this scan that could donate a coarse template, for a design
    /// that would otherwise fall back to the baked 3HT motif.
    ///
    /// Ordered deterministically; the first entry carries no endorsement.
    pub references: Vec<ReferenceCandidate>,
}

impl Design {
    /// Whether this design can supply a KL template to another.
    /// Requires a declared kissing loop and a template of its own (not the baked default).
    #[must_use]
    fn can_be_a_reference(&self) -> bool {
        self.n_declared_kl > 0
            && matches!(&self.loadability, Loadability::Ready(t) if !t.is_baked_default())
    }

    /// One line for a terminal listing.
    #[must_use]
    pub fn line(&self) -> String {
        let top = if self.has_top { "top" } else { "NO top" };
        let ph = if self.has_placeholders { ", N/K placeholders" } else { "" };
        let state = match &self.loadability {
            // Names the resolved motif; see `Loadability::is_loadable`.
            Loadability::Ready(t) => format!("ready — template from {}", t.label()),
            Loadability::Blocked { reason } => format!("WILL NOT BUILD — {reason}"),
        };
        // Two counts, never folded into the KL total: an unpaired loop has no partner to
        // close against, so it is neither closed nor open.
        let unpaired = match (self.n_unpaired_kl, self.n_unpaired_partner_in_structure) {
            (0, _) => String::new(),
            (n, 0) => format!("  {n} unpaired KL, unrestrained"),
            (n, m) => format!("  {n} unpaired KL, unrestrained ({m} WITH A DOT-BRACKET PARTNER)"),
        };
        format!(
            "{:<38} {:>5} nt  {:>2} KL ({} closed)  {top}{ph}{unpaired}  {state}",
            self.name, self.n_nt, self.n_declared_kl, self.n_closed_kl
        )
    }
}

/// A `<stem>.*` group that is missing at least one member of the triple.
/// Always reported, never silently dropped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Incomplete {
    /// The stem the fragments share.
    pub name: String,
    /// Where they are.
    pub dir: PathBuf,
    /// Members of the triple that are present.
    pub present: Vec<String>,
    /// Members that are absent, named individually.
    pub missing: Vec<String>,
}

impl Incomplete {
    /// One line for a terminal listing.
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "{:<38} INCOMPLETE — has {}; missing {}",
            self.name,
            self.present.join(", "),
            self.missing.join(", ")
        )
    }
}

/// What a folder contains.
#[derive(Debug, Clone, Default)]
pub struct Scan {
    /// The folder that was scanned.
    pub root: PathBuf,
    /// Complete designs, sorted by name.
    pub designs: Vec<Design>,
    /// Partial `<stem>` groups, sorted by name.
    pub incomplete: Vec<Incomplete>,
    /// Subdirectories that were looked into. Reported so a user pointing at the
    /// wrong level can see the scanner did descend.
    pub dirs_scanned: usize,
    /// Wall time, seconds.
    pub elapsed_s: f64,
}

impl Scan {
    /// Designs with no closed loop of their own, which resolve to the baked 3HT motif.
    /// Reporting, not gating: nothing here stops a design folding.
    #[must_use]
    pub fn on_baked_default(&self) -> Vec<&Design> {
        self.designs
            .iter()
            .filter(|d| matches!(&d.loadability, Loadability::Ready(t) if t.is_baked_default()))
            .collect()
    }

    /// Designs carrying at least one unpaired kissing loop, in scan order.
    /// Reporting, not gating: an unpaired loop stops nothing from building.
    #[must_use]
    pub fn with_unpaired_kl(&self) -> Vec<&Design> {
        self.designs.iter().filter(|d| d.n_unpaired_kl > 0).collect()
    }

    /// Look a design up by name.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Design> {
        self.designs.iter().find(|d| d.name == name)
    }
}

/// The files a design cannot load without, as suffix patterns.
///
/// `_forces.txt` is NOT among them: it lists one mutual trap per base pair and the
/// `.txt` dot-bracket carries the same pairing, so it is derived when absent. It is
/// still recognised while grouping files by stem, where `_forces.txt` must be tested
/// before `.txt` or every forces file gets misnamed.
const REQUIRED: [(&str, &str); 2] = [(".dat", "<stem>.dat"), (".txt", "<stem>.txt")];

/// Group one directory's files by design stem.
///
/// Returns `stem -> (has_dat, has_forces, has_txt, has_top)`.
fn group_by_stem(dir: &Path) -> BTreeMap<String, [bool; 4]> {
    let mut out: BTreeMap<String, [bool; 4]> = BTreeMap::new();
    let Ok(rd) = std::fs::read_dir(dir) else {
        return out;
    };
    for entry in rd.flatten() {
        if !entry.file_type().is_ok_and(|t| t.is_file()) {
            continue;
        }
        let name = entry.file_name().to_string_lossy().into_owned();
        // Order matters: `_forces.txt` before `.txt`.
        if let Some(stem) = name.strip_suffix("_forces.txt") {
            out.entry(stem.to_string()).or_default()[1] = true;
        } else if let Some(stem) = name.strip_suffix(".dat") {
            out.entry(stem.to_string()).or_default()[0] = true;
        } else if let Some(stem) = name.strip_suffix(".txt") {
            out.entry(stem.to_string()).or_default()[2] = true;
        } else if let Some(stem) = name.strip_suffix(".top") {
            // A `.top` alone never creates a design: it is optional, and a stray
            // one would otherwise appear as an incomplete triple.
            if let Some(e) = out.get_mut(stem) {
                e[3] = true;
            } else {
                out.insert(stem.to_string(), [false, false, false, true]);
            }
        }
    }
    out
}

/// Scan a folder for designs: this directory, plus one level of subdirectories.
/// One level only, so a scan of the workspace root does not recurse into `target/`.
/// Never fails: an unreadable design becomes a [`Loadability::Blocked`] row.
#[must_use]
pub fn scan(root: impl AsRef<Path>) -> Scan {
    let t0 = std::time::Instant::now();
    let root = root.as_ref();
    let root = root.canonicalize().unwrap_or_else(|_| root.to_path_buf());

    let mut dirs = vec![root.clone()];
    if let Ok(rd) = std::fs::read_dir(&root) {
        let mut subs: Vec<PathBuf> = rd
            .flatten()
            .filter(|e| e.file_type().is_ok_and(|t| t.is_dir()))
            .map(|e| e.path())
            .filter(|p| {
                // Cheap name tests for directories a scan has no business entering.
                let n = p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                !n.starts_with('.') && n != "__pycache__" && n != "target" && n != "node_modules"
            })
            .collect();
        subs.sort();
        dirs.extend(subs);
    }
    let dirs_scanned = dirs.len();

    let mut designs = Vec::new();
    let mut incomplete = Vec::new();
    for dir in &dirs {
        for (stem, flags) in group_by_stem(dir) {
            let [dat, forces, txt, top] = flags;
            // `_forces.txt` is not required to load: it holds one mutual trap per base
            // pair, and `io::elastic_build::mutual_traps` derives that same set from the
            // `.txt` dot-bracket when the file is absent. So a `.dat` plus a `.txt` is a
            // complete design, and an export without the forces file is not incomplete.
            if dat && txt {
                designs.push(inspect(dir, &stem, top));
            } else if dat || forces || txt {
                let mut present = Vec::new();
                let mut missing = Vec::new();
                for (i, (_, label)) in REQUIRED.iter().enumerate() {
                    let have = if i == 0 { dat } else { txt };
                    if have {
                        present.push((*label).to_string());
                    } else {
                        missing.push((*label).to_string());
                    }
                }
                incomplete.push(Incomplete { name: stem, dir: dir.clone(), present, missing });
            }
        }
    }

    designs.sort_by(|a, b| a.name.cmp(&b.name));
    incomplete.sort_by(|a, b| a.name.cmp(&b.name));
    attach_offers(&mut designs);

    Scan { root, designs, incomplete, dirs_scanned, elapsed_s: t0.elapsed().as_secs_f64() }
}

/// Read one design far enough to answer the reference question.
fn inspect(dir: &Path, stem: &str, has_top: bool) -> Design {
    let files = DesignFiles {
        name: stem.to_string(),
        dat: dir.join(format!("{stem}.dat")),
        forces: dir.join(format!("{stem}_forces.txt")),
        txt: dir.join(format!("{stem}.txt")),
        top: has_top.then(|| dir.join(format!("{stem}.top"))),
    };

    let blocked = |files: DesignFiles, reason: String| Design {
        name: stem.to_string(),
        dir: dir.to_path_buf(),
        n_nt: 0,
        has_top,
        has_placeholders: false,
        n_declared_kl: 0,
        n_closed_kl: 0,
        n_unpaired_kl: 0,
        n_unpaired_partner_in_structure: 0,
        loadability: Loadability::Blocked { reason },
        // No override list for a design that will not build at all.
        references: Vec::new(),
        files,
    };

    // `build_case` reads coordinates through the same function, so a `.dat`
    // this rejects is one the builder would reject too.
    let conf = match eb::read_configuration(&files.dat) {
        Ok(c) => c,
        Err(e) => return blocked(files, format!("{e}")),
    };
    let n_nt = conf.n();
    // nm, matching `build_elastic`'s `conf.pos_nm()`, the units every KL-distance
    // predicate below is calibrated in.
    let pos: Positions = conf.com.scaled(OXU_TO_NM);

    let pkf = match pk::read_pseudoknots(&files.txt) {
        Ok(p) => p,
        Err(e) => return blocked(files, format!("{e}")),
    };

    // A half-declared entry is a kissing loop with no partner: `build_case` builds it
    // unrestrained, so the row counts it rather than blocking the design.
    let unpaired = pk::classify_unpaired(&pkf);
    let n_unpaired_partner_in_structure =
        unpaired.iter().filter(|u| u.class == pk::UnpairedKlClass::PartnerInStructure).count();

    // A pair index past the end of the configuration would panic inside
    // `Positions::row`; caught here and reported instead.
    let out_of_range =
        pkf.kissing_loops.iter().flat_map(|k| k.pairs.iter()).any(|&(i, j)| i >= n_nt || j >= n_nt);
    if out_of_range {
        return blocked(
            files,
            format!("a pseudoknot pair indexes past the {n_nt}-nucleotide configuration"),
        );
    }

    let n_declared_kl = pkf.kissing_loops.len();
    let closed: Vec<&pk::KissingLoop> =
        pkf.kissing_loops.iter().filter(|k| !k.open_by_geometry_default(&pos)).collect();
    let n_closed_kl = closed.len();

    // Template chain steps 2 and 4. Step 1 is never set by the browser and step 3
    // is the outcome being tested for.
    let template = if let Some(c) = closed.first() {
        TemplateSource::ClosedKl { key: c.key.clone() }
    } else {
        dot_bracket_template(&pkf, &pos, n_nt)
    };

    let has_placeholders = files.has_placeholders();

    Design {
        name: stem.to_string(),
        dir: dir.to_path_buf(),
        n_nt,
        has_top,
        has_placeholders,
        n_declared_kl,
        n_closed_kl,
        n_unpaired_kl: unpaired.len(),
        n_unpaired_partner_in_structure,
        // Readable triple => Ready; `Blocked` is the only non-loadable state.
        loadability: Loadability::Ready(template),
        // Filled in by `attach_offers` once every sibling in the scan is known,
        // only for designs that resolve to the baked default.
        references: Vec::new(),
        files,
    }
}

/// `build_case`'s last-resort branch: a closed 6-bp pseudoknot helix off the
/// dot-bracket string.
fn dot_bracket_template(pkf: &pk::PseudoknotFile, pos: &Positions, n_nt: usize) -> TemplateSource {
    let helices: Vec<pk::PkHelix> = pkf
        .structure
        .as_deref()
        .map(|s| pk::pk_helices_from_structure(s, TEMPLATE_MIN_BP))
        .unwrap_or_default();
    let n_total = helices.len();
    let mut n_closed = 0;
    for h in &helices {
        // A structure string longer than the configuration would index out of
        // range; skip rather than panic, exactly as the range guard above does.
        if h.pairs.iter().any(|&(a, b)| a >= n_nt || b >= n_nt) {
            continue;
        }
        let d: Vec<f64> = h.pairs.iter().map(|&(a, b)| pos.dist(a, b)).collect();
        if d.is_empty() {
            continue;
        }
        let mean = d.iter().sum::<f64>() / d.len() as f64;
        if (mean - KL_TARGET_NM).abs() <= KL_TOL_NM {
            n_closed += 1;
        }
    }
    if n_closed > 0 {
        TemplateSource::DotBracket { n_closed, n_total }
    } else {
        TemplateSource::Baked3ht
    }
}

/// Offer each design that needs a reference a sibling from the same scan to
/// borrow a template from.
/// A default the user can override: the browser shows the chosen sibling and stays visible.
fn attach_offers(designs: &mut [Design]) {
    let mut cands: Vec<(usize, String, usize, bool)> = designs
        .iter()
        .enumerate()
        .filter(|(_, d)| d.can_be_a_reference())
        .map(|(i, d)| {
            let from_closed_kl =
                matches!(d.loadability, Loadability::Ready(TemplateSource::ClosedKl { .. }));
            (i, d.name.clone(), d.n_nt, from_closed_kl)
        })
        .collect();
    // Order only: closed declared KL before bracket-inferred, then smaller, then name; no endorsement implied.
    cands.sort_by(|a, b| b.3.cmp(&a.3).then(a.2.cmp(&b.2)).then(a.1.cmp(&b.1)));

    let references: Vec<ReferenceCandidate> = cands
        .iter()
        .map(|&(i, _, n_nt, _)| ReferenceCandidate {
            name: designs[i].name.clone(),
            dat: designs[i].files.dat.clone(),
            txt: designs[i].files.txt.clone(),
            what: format!(
                "{n_nt} nt, template from {}",
                match &designs[i].loadability {
                    Loadability::Ready(t) => t.label(),
                    _ => "?".into(),
                }
            ),
        })
        .collect();

    // Attached only to designs resolving to the baked default: a design with
    // its own closed loop already has the better source.
    for d in designs.iter_mut() {
        if matches!(&d.loadability, Loadability::Ready(t) if t.is_baked_default()) {
            d.references = references.clone();
        }
    }
}

#[cfg(test)]
#[path = "tests/discover.rs"]
mod tests;
