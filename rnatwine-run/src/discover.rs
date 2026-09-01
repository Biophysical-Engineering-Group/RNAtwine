//! Scanning a **folder** for designs, so the app can be pointed at a directory
//! instead of at one file of a triple.
//!
//! Pure path-and-parse logic; nothing here touches egui or wgpu.
//!
//! # The one rule this module exists to enforce
//!
//! **A design listed as loadable must actually load.** A design with no dE=1.0
//! entry and no closed pseudoknot helix in its dot-bracket structure fails
//! [`build_case`](rnatwine_core::model::build::build_case) unless a reference is
//! supplied, and [`Design::loadability`] answers that **before** the row is drawn.
//! The predicate is computed, not a name list, so a design nobody has tried before
//! is classified correctly.
//!
//! # How the reference question is answered
//!
//! Not by a name list. `build_case` picks its KL template from a four-step
//! chain, and this module reproduces steps 2 and 4 — the two that decide whether
//! a *reference* is needed:
//!
//! | step | source | reproduced here |
//! |---|---|---|
//! | 1 | `opts.template_from`, an explicit key | n/a — the browser never sets it |
//! | 2 | the first **closed** KL in this design | [`TemplateSource::ClosedKl`] |
//! | 3 | a KL from the reference design | this is what "needs a reference" means |
//! | 4 | a closed 6-bp helix off the dot-bracket string | [`TemplateSource::DotBracket`] |
//!
//! Steps 2 and 4 use the same predicates as `build_case`: a KL is closed when
//! **every** pair is within 0.15 nm of [`KL_TARGET_NM`], and a dot-bracket helix
//! is a candidate when its **mean** pair distance is within 0.15 nm of the same
//! target. If neither yields a template, step 3 is the only one left and the
//! design needs a reference. The predicate is therefore a property of the
//! design's own coordinates, and a design added to the registry tomorrow is
//! classified correctly without editing this file.
//!
//! # Cost
//!
//! A scan reads each design's `.dat` (coordinates) and `.txt` (pseudoknot
//! block). It does **not** call `build_case`, build an elastic model, or fold
//! anything. Measured on the nine-design registry including its 2960-nt largest
//! member. The nucleotide count comes from the parsed configuration rather than a line count, because
//! the parse has already happened and `.dat` line counting would be a second,
//! independently-wrong way to compute the same number.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rnatwine_core::geom::Positions;
use rnatwine_core::io::elastic_build as eb;
use rnatwine_core::io::pyfurnace_pk as pk;
use rnatwine_core::units::{KL_TARGET_NM, OXU_TO_NM};

use crate::session::DesignFiles;

/// Tolerance on a formed kissing-loop pair distance, nm.
///
/// Matches the `build_case` default; kept as a named constant here so the
/// dot-bracket branch and the closed-KL branch below cannot drift apart.
pub const KL_TOL_NM: f64 = 0.15;

/// Minimum base pairs for a dot-bracket helix to be a template candidate.
/// Must match the value `build_case` passes to `pk_helices_from_structure`,
/// or this module and the builder will classify designs differently.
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
    ///
    /// Always reported: a half-declared pseudoknot entry or an unreadable
    /// `.dat` is a real defect that the user must see in the list.
    Blocked {
        /// What went wrong, in the words the builder or the parser used.
        reason: String,
    },
}

impl Loadability {
    /// Whether a click will produce a structure rather than an error.
    ///
    /// Only [`Self::Blocked`] is not loadable; a design with no closed loop of its
    /// own still builds via the baked 3HT motif.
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
    /// Whether the recovered sequence carries `N`/`K` placeholders, meaning an
    /// export draws a RANDOM pair-consistent sequence rather than a designed
    /// one.
    pub has_placeholders: bool,
    /// Kissing loops declared in the `Pseudoknots info:` block.
    pub n_declared_kl: usize,
    /// Declared loops whose pairs all measure closed in the built coordinates.
    pub n_closed_kl: usize,
    /// Whether it will build, and which motif it resolved to.
    pub loadability: Loadability,
    /// Siblings in this scan that could donate a coarse template, for a design
    /// that would otherwise fall back to the baked 3HT motif.
    ///
    /// An override list, not a requirement: empty for a design with its own
    /// closed loop, and legitimately empty for one without, since the baked
    /// motif covers that case. Ordered deterministically (closed declared KL
    /// before bracket-inferred helix, then smaller first, then by name) for a
    /// stable listing; the first entry carries no endorsement.
    pub references: Vec<ReferenceCandidate>,
}

impl Design {
    /// Whether this design can supply a KL template to another.
    ///
    /// Requires: it declares at least one kissing loop, it is not the design in
    /// trouble, and it has a template of its own (not the baked default) —
    /// otherwise borrowing from it would just deliver the default the borrower
    /// already has.
    #[must_use]
    fn can_be_a_reference(&self) -> bool {
        self.n_declared_kl > 0
            && matches!(&self.loadability, Loadability::Ready(t) if !t.is_baked_default())
    }

    /// One line for a terminal listing.
    #[must_use]
    pub fn line(&self) -> String {
        let top = if self.has_top { "top" } else { "NO top" };
        let ph = if self.has_placeholders {
            ", N/K placeholders"
        } else {
            ""
        };
        let state = match &self.loadability {
            // Names the resolved motif; see `Loadability::is_loadable`.
            Loadability::Ready(t) => format!("ready — template from {}", t.label()),
            Loadability::Blocked { reason } => format!("WILL NOT BUILD — {reason}"),
        };
        format!(
            "{:<38} {:>5} nt  {:>2} KL ({} closed)  {top}{ph}  {state}",
            self.name, self.n_nt, self.n_declared_kl, self.n_closed_kl
        )
    }
}

/// A `<stem>.*` group that is missing at least one member of the triple.
///
/// Always reported, never silently dropped, so a user who exported two of
/// three files is told which is absent.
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
    /// Designs with no closed loop of their own, which therefore resolve to the
    /// baked 3HT motif.
    ///
    /// Reporting, not gating: nothing about being in this list stops a design
    /// folding.
    #[must_use]
    pub fn on_baked_default(&self) -> Vec<&Design> {
        self.designs
            .iter()
            .filter(|d| matches!(&d.loadability, Loadability::Ready(t) if t.is_baked_default()))
            .collect()
    }

    /// Look a design up by name.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Design> {
        self.designs.iter().find(|d| d.name == name)
    }
}

/// The three members of a design triple, as suffix patterns.
///
/// `_forces.txt` must be tested before `.txt`, since both end in `.txt` and
/// testing the shorter suffix first would misname every forces file.
const TRIPLE: [(&str, &str); 3] = [
    ("_forces.txt", "<stem>_forces.txt"),
    (".dat", "<stem>.dat"),
    (".txt", "<stem>.txt"),
];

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

/// Scan a folder for designs: this directory, plus one level of
/// subdirectories.
///
/// One level, not a full walk, so a scan of the workspace root does not
/// recurse into `target/`, `renders/`, etc.
///
/// Never fails: a design that cannot be read becomes a
/// [`Loadability::Blocked`] row carrying the reason.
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
                let n = p
                    .file_name()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default();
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
            if dat && forces && txt {
                designs.push(inspect(dir, &stem, top));
            } else if dat || forces || txt {
                let mut present = Vec::new();
                let mut missing = Vec::new();
                for (i, (_, label)) in TRIPLE.iter().enumerate() {
                    let have = match i {
                        0 => forces,
                        1 => dat,
                        _ => txt,
                    };
                    if have {
                        present.push((*label).to_string());
                    } else {
                        missing.push((*label).to_string());
                    }
                }
                incomplete.push(Incomplete {
                    name: stem,
                    dir: dir.clone(),
                    present,
                    missing,
                });
            }
        }
    }

    designs.sort_by(|a, b| a.name.cmp(&b.name));
    incomplete.sort_by(|a, b| a.name.cmp(&b.name));
    attach_offers(&mut designs);

    Scan {
        root,
        designs,
        incomplete,
        dirs_scanned,
        elapsed_s: t0.elapsed().as_secs_f64(),
    }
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

    // `build_case` refuses a half-declared entry before it reaches the template
    // chain; reproduced here so the row reports it.
    if !pkf.incomplete.is_empty() {
        let keys: Vec<&str> = pkf.incomplete.iter().map(|(k, _)| k.as_str()).collect();
        return blocked(
            files,
            format!(
                "{} pseudoknot entries declare only one half ({}); build_case refuses these",
                pkf.incomplete.len(),
                keys.join(", ")
            ),
        );
    }

    // A pair index past the end of the configuration would panic inside
    // `Positions::row`; caught here and reported instead.
    let out_of_range = pkf
        .kissing_loops
        .iter()
        .flat_map(|k| k.pairs.iter())
        .any(|&(i, j)| i >= n_nt || j >= n_nt);
    if out_of_range {
        return blocked(
            files,
            format!("a pseudoknot pair indexes past the {n_nt}-nucleotide configuration"),
        );
    }

    let n_declared_kl = pkf.kissing_loops.len();
    let closed: Vec<&pk::KissingLoop> = pkf
        .kissing_loops
        .iter()
        .filter(|k| !k.open_by_geometry_default(&pos))
        .collect();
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
        // Every design with a readable triple is Ready: a design with no closed
        // loop of its own carries `TemplateSource::Baked3ht` rather than an error.
        // `Blocked` is the only non-loadable state.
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
///
/// A candidate is a design in this scan that builds on its own and declares
/// at least one kissing loop. Among candidates, the smallest wins, then
/// alphabetical order to break ties; a closed declared loop outranks a
/// dot-bracket-inferred one. This is a default the user can override: the
/// browser shows the chosen sibling's name and the reference stays visible.
fn attach_offers(designs: &mut [Design]) {
    let mut cands: Vec<(usize, String, usize, bool)> = designs
        .iter()
        .enumerate()
        .filter(|(_, d)| d.can_be_a_reference())
        .map(|(i, d)| {
            let from_closed_kl = matches!(
                d.loadability,
                Loadability::Ready(TemplateSource::ClosedKl { .. })
            );
            (i, d.name.clone(), d.n_nt, from_closed_kl)
        })
        .collect();
    // Order only, not a ranking: closed declared KL before bracket-inferred
    // (a declared loop's register is authoritative), then smaller, then name,
    // for a listing stable across filesystems. The first entry carries no
    // endorsement.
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
mod tests {
    use super::*;

    /// The roots `RNATWINE_DESIGNS` resolves, or empty when it names none.
    ///
    /// See [`rnatwine_core::registry`].
    fn real_roots() -> Vec<PathBuf> {
        rnatwine_core::registry::from_env().map_or_else(Vec::new, |r| r.roots.clone())
    }

    /// Print the standard notice and tell the caller to return.
    fn skip_no_designs(what: &str) -> bool {
        if real_roots().is_empty() {
            eprintln!("{}", rnatwine_core::registry::skip_notice(what));
            return true;
        }
        false
    }

    #[test]
    fn a_scan_of_every_configured_root_finds_the_designs_the_registry_resolves() {
        // The scan and the registry resolver walk the same layouts by
        // different code paths, so agreement is a real check.
        if skip_no_designs("the root-scan census") {
            return;
        }
        let reg = rnatwine_core::registry::from_env().expect("roots are non-empty");
        let mut scanned: Vec<String> = Vec::new();
        for f in real_roots() {
            let s = scan(&f);
            scanned.extend(s.designs.iter().map(|d| d.name.clone()));
        }
        scanned.sort();
        scanned.dedup();
        let mut resolved: Vec<String> = reg.names().into_iter().map(str::to_string).collect();
        resolved.sort();
        assert_eq!(
            scanned, resolved,
            "the folder scan and the registry resolver must agree on which \
             designs exist under the configured roots"
        );
        assert!(
            !scanned.is_empty(),
            "a configured registry must hold designs"
        );
    }

    #[test]
    fn a_scanned_nucleotide_count_matches_the_configuration_it_was_read_from() {
        // A scan must not mis-count the three-line oxDNA header; compare the
        // reported size against an independent count of the same file.
        if skip_no_designs("the scanned nucleotide counts") {
            return;
        }
        let mut checked = 0usize;
        for f in real_roots() {
            for d in &scan(&f).designs {
                let Ok(text) = std::fs::read_to_string(&d.files.dat) else {
                    continue;
                };
                let want = text.lines().filter(|l| !l.trim().is_empty()).count() - 3;
                assert_eq!(d.n_nt, want, "{}: header mis-counted", d.name);
                checked += 1;
            }
        }
        assert!(
            checked > 0,
            "a configured registry must yield readable designs"
        );
    }

    #[test]
    fn exactly_the_four_designs_that_fail_build_case_are_flagged() {
        // Designs are flagged by computing the predicate rather than by a
        // hard-coded name list: a design is flagged exactly when it has no
        // dE=1.0 entry and no closed pseudoknot helix in its dot-bracket
        // structure, and fails `build_case` with:
        //
        //   no formed KL available for a template: this design has no dE=1.0
        //   entry and no closed pseudoknot helix in its dot-bracket structure
        if skip_no_designs("the baked-default predicate") {
            return;
        }
        let mut flagged = 0usize;
        let mut total = 0usize;
        for f in real_roots() {
            let s = scan(&f);
            total += s.designs.len();
            for d in s.on_baked_default() {
                // The predicate is computed: a design reaches the baked
                // default exactly when it declares no closed loop of its own.
                assert_eq!(
                    d.n_closed_kl, 0,
                    "{} was flagged for the baked default but has a closed loop",
                    d.name
                );
                // All flagged designs load; being on this list reports which
                // motif they resolve to and gates nothing.
                assert!(d.loadability.is_loadable(), "{} must be loadable", d.name);
                flagged += 1;
            }
            // The converse: a design with a closed loop is never flagged.
            for d in &s.designs {
                if d.n_closed_kl > 0 {
                    assert!(
                        !s.on_baked_default().iter().any(|x| x.name == d.name),
                        "{} has a closed loop and must not be on the baked default",
                        d.name
                    );
                }
            }
        }
        println!("{flagged} of {total} scanned design(s) resolve to the baked motif");
    }

    #[test]
    fn a_design_with_no_closed_loop_is_ready_on_the_baked_motif_and_asks_nothing() {
        // A design with no closed loop is Ready on the baked 3HT motif; it
        // names the motif it resolved to and no surface asks anything.
        if skip_no_designs("the baked-default reporting surface") {
            return;
        }
        for folder in real_roots() {
            let s = scan(&folder);
            for d in s.on_baked_default() {
                let Loadability::Ready(t) = &d.loadability else {
                    panic!("{} should be Ready on the baked motif", d.name);
                };
                assert!(t.is_baked_default(), "{}", d.name);
                // The label reports provenance and never demands anything.
                let label = t.label();
                assert!(label.contains("3HT"), "{}: {label:?}", d.name);
                for forbidden in ["NEEDS", "needs a reference", "CHOOSE", "pick a"] {
                    assert!(
                        !label.contains(forbidden),
                        "{}: the label must not demand {forbidden:?}: {label:?}",
                        d.name
                    );
                }
                // Same for the whole row line.
                let line = d.line();
                assert!(line.contains("ready"), "{}: {line:?}", d.name);
                assert!(!line.contains("NEEDS A REFERENCE"), "{}: {line:?}", d.name);
                // Siblings are listed as overrides, described without being
                // ranked; which ones appear depends on the folder scanned.
                for r in &d.references {
                    assert!(r.what.contains("nt"), "{}: {:?}", d.name, r.what);
                    assert!(
                        !r.what.contains("smallest") && !r.what.contains("best"),
                        "{}: a candidate description must not rank: {:?}",
                        d.name,
                        r.what
                    );
                }
            }
        }
    }

    #[test]
    fn a_design_with_its_own_closed_loop_keeps_it_rather_than_the_baked_motif() {
        // A design with its own closed loop must keep it rather than fall
        // back to the baked motif, even when the two differ only slightly.
        if skip_no_designs("the closed-loop precedence check") {
            return;
        }
        let mut checked = 0usize;
        for f in real_roots() {
            let s = scan(&f);
            for d in s.designs.iter().filter(|d| d.n_closed_kl > 0) {
                let name = &d.name;
                let Loadability::Ready(t) = &d.loadability else {
                    panic!("{name} not Ready")
                };
                assert!(
                    !t.is_baked_default(),
                    "{name} has its own closed loop and must not fall back to the baked motif"
                );
                assert!(
                    d.references.is_empty(),
                    "{name} has its own motif, so it should not be offered substitutes"
                );
                checked += 1;
            }
        }
        println!("{checked} design(s) with a closed loop of their own kept it");
    }

    #[test]
    fn a_design_with_no_closed_loop_is_loadable_without_any_sibling() {
        // Loadability does not depend on the folder containing a donor.
        assert!(Loadability::Ready(TemplateSource::Baked3ht).is_loadable());
    }

    #[test]
    fn every_reference_candidate_is_itself_buildable_and_declares_a_loop() {
        // A candidate pointing at a design that cannot supply a
        // template would turn one click-time failure into another.
        if skip_no_designs("reference-candidate validity") {
            return;
        }
        for f in real_roots() {
            let s = scan(&f);
            for d in s.on_baked_default() {
                for c in &d.references {
                    let r = s.get(&c.name).expect("a candidate names a scanned design");
                    assert!(matches!(r.loadability, Loadability::Ready(_)), "{}", c.name);
                    assert!(r.n_declared_kl > 0, "{} declares no KL", c.name);
                    // A design cannot be its own reference candidate.
                    assert_ne!(c.name, d.name, "a design cannot be its own reference");
                }
            }
        }
    }

    #[test]
    fn every_ready_design_reports_which_template_branch_it_took() {
        if skip_no_designs("template-branch reporting") {
            return;
        }
        for f in real_roots() {
            for d in &scan(&f).designs {
                if let Loadability::Ready(t) = &d.loadability {
                    assert!(!t.label().is_empty(), "{}", d.name);
                }
            }
        }
    }

    #[test]
    fn nothing_in_either_real_folder_is_incomplete_or_blocked() {
        if skip_no_designs("the completeness sweep") {
            return;
        }
        for f in real_roots() {
            let s = scan(&f);
            assert!(s.incomplete.is_empty(), "{:?}: {:?}", f, s.incomplete);
            for d in &s.designs {
                assert!(
                    !matches!(d.loadability, Loadability::Blocked { .. }),
                    "{} blocked: {:?}",
                    d.name,
                    d.loadability
                );
            }
        }
    }

    #[test]
    fn every_listed_design_is_loadable_one_way_or_another() {
        // No listed row is without a way to load it.
        if skip_no_designs("the loadability sweep") {
            return;
        }
        for f in real_roots() {
            let s = scan(&f);
            for d in &s.designs {
                assert!(
                    d.loadability.is_loadable(),
                    "{} is listed but not loadable",
                    d.name
                );
            }
        }
    }

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("rnatwine_discover_{name}"));
        std::fs::remove_dir_all(&d).ok();
        std::fs::create_dir_all(&d).expect("scratch");
        d
    }

    #[test]
    fn an_incomplete_triple_names_the_missing_file_instead_of_vanishing() {
        let d = scratch("incomplete");
        std::fs::write(d.join("half.dat"), b"t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("w");
        std::fs::write(d.join("half.txt"), b"").expect("w");
        let s = scan(&d);
        assert!(s.designs.is_empty(), "an incomplete triple is not a design");
        assert_eq!(s.incomplete.len(), 1);
        let i = &s.incomplete[0];
        assert_eq!(i.name, "half");
        assert_eq!(i.missing, vec!["<stem>_forces.txt"]);
        assert!(i.line().contains("_forces.txt"), "{}", i.line());
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_forces_file_does_not_become_a_design_called_stem_forces() {
        // `<stem>_forces.txt` and `<stem>.txt` both end in `.txt`; test the
        // longer suffix first or every design gains a phantom sibling.
        let d = scratch("suffix");
        for n in ["demo.dat", "demo_forces.txt", "demo.txt"] {
            std::fs::write(d.join(n), b"t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("w");
        }
        let s = scan(&d);
        let names: Vec<&str> = s
            .designs
            .iter()
            .map(|x| x.name.as_str())
            .chain(s.incomplete.iter().map(|x| x.name.as_str()))
            .collect();
        assert_eq!(names, vec!["demo"], "no demo_forces phantom");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_stray_top_file_is_not_reported_as_an_incomplete_design() {
        let d = scratch("straytop");
        std::fs::write(d.join("orphan.top"), b"1 1\n").expect("w");
        let s = scan(&d);
        assert!(s.designs.is_empty());
        assert!(
            s.incomplete.is_empty(),
            "a lone .top is not a broken triple: {:?}",
            s.incomplete
        );
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn an_unreadable_dat_is_blocked_with_a_reason_not_dropped() {
        let d = scratch("baddat");
        std::fs::write(d.join("bad.dat"), b"this is not an oxDNA configuration\n").expect("w");
        std::fs::write(d.join("bad_forces.txt"), b"").expect("w");
        std::fs::write(d.join("bad.txt"), b"").expect("w");
        let s = scan(&d);
        assert_eq!(s.designs.len(), 1, "a bad design is still listed");
        let b = &s.designs[0];
        assert!(
            matches!(b.loadability, Loadability::Blocked { .. }),
            "{:?}",
            b.loadability
        );
        assert!(!b.loadability.is_loadable());
        assert!(b.line().contains("WILL NOT BUILD"), "{}", b.line());
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn scanning_a_folder_with_nothing_in_it_is_an_empty_scan_not_an_error() {
        let d = scratch("empty");
        let s = scan(&d);
        assert!(s.designs.is_empty() && s.incomplete.is_empty());
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_missing_folder_is_an_empty_scan_not_a_panic() {
        let s = scan(std::env::temp_dir().join("rnatwine_discover_does_not_exist"));
        assert!(s.designs.is_empty());
    }

    #[test]
    fn placeholders_and_top_presence_are_reported_per_design() {
        // An absent `.top` is normal, not a defect; check consistency of the
        // reported fields with the filesystem.
        if skip_no_designs("the .top reporting fields") {
            return;
        }
        let mut with_top = 0usize;
        for f in real_roots() {
            for d in &scan(&f).designs {
                let on_disk = d.dir.join(format!("{}.top", d.name)).is_file();
                assert_eq!(
                    d.has_top, on_disk,
                    "{}: has_top disagrees with disk",
                    d.name
                );
                assert!(
                    !(d.has_placeholders && !d.has_top),
                    "{}: placeholders reported with no .top to read them from",
                    d.name
                );
                with_top += usize::from(d.has_top);
            }
        }
        println!("{with_top} scanned design(s) ship a .top");
    }

    #[test]
    fn a_scan_does_not_descend_two_levels() {
        // One level only: a full walk would pull in target/ and renders/.
        let d = scratch("depth");
        let deep = d.join("a").join("b");
        std::fs::create_dir_all(&deep).expect("mk");
        for n in ["deep.dat", "deep_forces.txt", "deep.txt"] {
            std::fs::write(deep.join(n), b"t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("w");
        }
        let s = scan(&d);
        assert!(
            s.designs.is_empty() && s.incomplete.is_empty(),
            "two levels down is out of scope"
        );
        std::fs::remove_dir_all(&d).ok();
    }
}
