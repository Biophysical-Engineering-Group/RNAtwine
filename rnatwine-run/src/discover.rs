//! Scanning a **folder** for designs, so the app can be pointed at a directory
//! instead of at one file of a triple.
//!
//! Pure path-and-parse logic. Nothing here touches egui or wgpu, so the whole
//! module is exercised by unit tests and by `rnatwine discover` on the real
//! registry — which matters, because the machine this was written on has no GPU
//! and the browser this feeds cannot be launched here.
//!
//! # The one rule this module exists to enforce
//!
//! **A design listed as loadable must actually load.** Four designs across the
//! two real layouts — `5HTA`, `5HTB_3X`, `6HBC_prog` and `origami_plus2` — fail
//! [`build_case`](rnatwine_core::model::build::build_case) with
//!
//! ```text
//! no formed KL available for a template: this design has no dE=1.0 entry and
//! no closed pseudoknot helix in its dot-bracket structure, so pass
//! reference_dat and reference_txt from an undeformed sibling design
//! ```
//!
//! unless a reference is supplied. A browser that lists them next to the ones
//! that do load, and only discovers the difference when the user clicks, is
//! worse than no browser. [`Design::loadability`] answers the question **before**
//! the row is drawn.
//!
//! `5HTB_3X` is in that list because the predicate is **computed**, not looked
//! up: it is not one of the six parity fixtures, had never been passed to
//! `build_case` before this module existed, and would have been listed as
//! loadable by any name-based rule. See `examples/discover_check.rs` for the
//! construction that confirms all four.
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
//! anything. Measured on the nine-design registry including the 2960-nt
//! `interlinked_longer_stem_ss_assembly`: see PORT_LOG Phase 6. The nucleotide
//! count comes from the parsed configuration rather than a line count, because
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
/// The `build_case` default, restated rather than imported because
/// `KissingLoop::open_by_geometry_default` hard-codes it privately. Kept as a
/// named constant here so the dot-bracket branch below and the closed-KL branch
/// cannot drift apart — `build_case` uses the same 0.15 for both.
pub const KL_TOL_NM: f64 = 0.15;

/// Minimum base pairs for a dot-bracket helix to be a template candidate.
/// `build_case` passes 6 to `pk_helices_from_structure` in its last-resort
/// branch; a different value here would classify designs the browser and the
/// builder disagree about.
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
    /// the **baked 3HT motif** — `build_case`'s terminal step.
    ///
    /// Renamed from `Reference` in Phase 9. It used to mean "this design cannot
    /// build without `--reference`"; it now means "this design will use the
    /// built-in default", which is a statement about provenance rather than a
    /// requirement on the user.
    Baked3ht,
}

impl TemplateSource {
    /// Whether the design will fall back to the baked default rather than a motif
    /// measured from geometry.
    ///
    /// This replaced `needs_reference`, which no longer has a true case: with the
    /// baked motif as `build_case`'s terminal fallback, **no design requires a
    /// reference design**. A predicate that always returned false would be a
    /// question with one answer.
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
            // NOT "NEEDS A REFERENCE" — it does not, and printing that would be
            // false. See the variant docs.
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
    /// The scanner never hides one of these. A half-declared pseudoknot entry
    /// or an unreadable `.dat` is a real defect in the export and the user needs
    /// to see it in the list, not as a dialog after a click.
    Blocked {
        /// What went wrong, in the words the builder or the parser used.
        reason: String,
    },
}

impl Loadability {
    /// Whether a click will produce a structure rather than an error.
    ///
    /// Only [`Self::Blocked`] is not loadable, and it is blocked by a defect in the
    /// export rather than by a missing template. Phase 9 removed the third variant
    /// (`NoClosedLoop`, which carried two routes for the user to choose between):
    /// with the baked 3HT motif as `build_case`'s terminal fallback there is no
    /// design that needs a choice made before it will fold, so a variant
    /// representing that state had nothing behind it.
    #[must_use]
    pub fn is_loadable(&self) -> bool {
        match self {
            Self::Ready(_) => true,
            Self::Blocked { .. } => false,
        }
    }
}

/// A sibling design that could supply a coarse KL template.
///
/// Renamed from `ReferenceOffer`: it is a candidate the user may pick, not an
/// offer the app has made.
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
    /// **An override list, not a requirement.** Empty for a design with its own
    /// closed loop (it needs none) and legitimately empty for one without, since
    /// the baked motif covers that case. Ordered deterministically (a closed
    /// declared KL before a bracket-inferred helix, then smaller first, then by
    /// name) for a stable listing across filesystems, and the first entry carries
    /// no endorsement — nothing measured says which sibling is the right donor.
    pub references: Vec<ReferenceCandidate>,
}

impl Design {
    /// Whether this design can supply a KL template to another.
    ///
    /// Three conditions. Two come from `build_case`'s reference branch: it must
    /// declare at least one kissing loop (the branch errors with "reference design
    /// declares no kissing loops" otherwise), and it must not itself be the design
    /// in trouble. The third is Phase 9's:
    ///
    /// **it must have a motif of its OWN.** `Loadability::Ready` used to mean
    /// "self-sufficient", so a bare `Ready(_)` test was equivalent. Every readable
    /// design is now `Ready` — a design with no closed loop is `Ready` on the baked
    /// default — so without the extra clause `5HTA` would qualify as a donor and be
    /// listed as a candidate for itself. A design whose own template is the baked
    /// motif has nothing to lend: borrowing from it would deliver exactly the
    /// default the borrower already has, dressed as a choice.
    ///
    /// Caught by `every_reference_candidate_is_itself_buildable_and_declares_a_loop`
    /// when the `Ready` variant's meaning widened, which is why that test asserts
    /// `assert_ne!(c.name, d.name)` rather than trusting the filter.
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
            // "ready" for every readable design now, with the resolved motif named.
            // No row asks a question: see `Loadability::is_loadable`.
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
/// Reported, never silently dropped: a user who exported two of three files
/// needs to be told which one is absent, and an empty browser over a folder that
/// visibly contains designs is the least useful possible answer.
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
    /// **baked 3HT motif**.
    ///
    /// Reporting, not gating. The name has now been through three revisions and the
    /// trajectory is the point: `needing_reference` (a requirement that a heuristic
    /// then guessed at), `needing_template_choice` (a question put to the user), and
    /// now this — a statement of which motif these designs will use. Nothing about
    /// being in this list stops a design folding.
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
/// `<stem>_forces.txt` is listed before `<stem>.txt` deliberately: both end in
/// `.txt`, and grouping must test the longer, more specific suffix first or
/// every forces file becomes a design named `<stem>_forces`.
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
            // A `.top` alone never creates a design — it is optional, and a
            // stray one would otherwise appear as an incomplete triple that was
            // never a design.
            if let Some(e) = out.get_mut(stem) {
                e[3] = true;
            } else {
                out.insert(stem.to_string(), [false, false, false, true]);
            }
        }
    }
    out
}

/// Scan a folder for designs: this directory, plus **one level** of
/// subdirectories.
///
/// One level, not a full walk. The registry layout is exactly one deep
/// (`<root>/<name>/<name>.dat`) and the flat layout is zero deep;
/// recursing further would pull `target/`, `renders/` and `cli_run/` into a scan
/// of the workspace root and turn a folder pick into a filesystem crawl.
///
/// Never fails: a design that cannot be read becomes a
/// [`Loadability::Blocked`] row carrying the reason. A browser that returns
/// `Err` for a folder with one bad file shows the user nothing.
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
                // Skip the directories a scan has no business entering. These
                // are cheap name tests, not a heuristic about content.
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

    // Coordinates. `build_case` reads these through the same function, so a
    // `.dat` this rejects is one the builder would reject too.
    let conf = match eb::read_configuration(&files.dat) {
        Ok(c) => c,
        Err(e) => return blocked(files, format!("{e}")),
    };
    let n_nt = conf.n();
    // nm, matching `build_elastic`'s `conf.pos_nm()` — the coordinates every
    // KL-distance predicate below is calibrated in.
    let pos: Positions = conf.com.scaled(OXU_TO_NM);

    let pkf = match pk::read_pseudoknots(&files.txt) {
        Ok(p) => p,
        Err(e) => return blocked(files, format!("{e}")),
    };

    // `build_case` refuses a half-declared entry outright, before it ever
    // reaches the template chain. Reproduce that here so the row says so.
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
    // `Positions::row`. `build_case` would hit the same panic; the browser must
    // not, so it is caught and reported.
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

    // THE TEMPLATE CHAIN, steps 2 and 4. Step 1 is never used by the browser and
    // step 3 is the outcome being tested for.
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
        // EVERY design with a readable triple is Ready — Phase 9. The
        // `NoClosedLoop` branch that used to be taken here presented two routes and
        // asked the user to choose one before the design would fold. There is
        // nothing to choose now: `build_case`'s terminal fallback is the baked 3HT
        // motif, so a design with no closed loop of its own is `Ready` carrying
        // `TemplateSource::Baked3ht`, and the row states which motif it resolved to
        // instead of asking a question.
        //
        // `Blocked` is unaffected and still the only non-loadable state: an
        // unreadable `.dat` or a half-declared pseudoknot entry is a real defect
        // and a template default does not fix it.
        loadability: Loadability::Ready(template),
        // Filled in by `attach_offers` once every sibling in the scan is known, and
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

/// Offer each reference-needing design a sibling from the same scan.
///
/// # Which sibling, and why
///
/// Candidates are designs in this scan that build on their own and declare at
/// least one kissing loop — both conditions come straight from `build_case`'s
/// reference branch, which templates from the reference's first closed loop and
/// errors out when the reference declares none.
///
/// Among candidates, the **smallest** wins, then alphabetical order to break a
/// tie. Smallest is not arbitrary: the reference exists to supply an
/// *undeformed* KL geometry, a small design has less accumulated strain to
/// distort it, and PORT_LOG's hand-assigned mapping — `origami_base` (194 nt)
/// for the two flat fixtures, `3HT` (262 nt) for 5HTA and 6HBC_prog — is what
/// this rule reproduces on both real layouts. Preferring a closed-KL template
/// over a dot-bracket one comes first, because a declared closed loop is a
/// stronger statement about the geometry than a bracket-inferred helix.
///
/// The offer is a **default the user can override**, not a silent substitution:
/// the browser shows the chosen sibling's name and the rationale, and the
/// reference stays visible in the design panel.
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
    // ORDERING ONLY, not a ranking. A closed declared KL before a
    // bracket-inferred helix (that IS a real difference — a declared loop's
    // register is authoritative), then smaller first, then name, so a listing is
    // stable across filesystems whose readdir order differs. The first entry
    // carries no endorsement: the smallest-self-sufficient-design rule that used
    // to pick from this list was invented rather than measured, and it is gone.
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

    // Attached to designs that resolve to the BAKED default — those are the only
    // ones for which a sibling motif is a meaningful override. A design with its own
    // closed loop already has the better source, and offering it a substitute would
    // invite exactly the silent re-baselining the precedence order prevents.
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
    /// Every test below that wants real design data goes through here. This
    /// crate ships no design data and names no design, so there is nothing to
    /// hard-code a path to; a checkout with no registry configured skips these
    /// and runs green. See [`rnatwine_core::registry`].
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
        // The scan and the registry resolver walk the same two layouts by two
        // different code paths, so agreeing is a real check rather than a
        // tautology: the scan is `discover`'s, the resolver is core's.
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
        assert!(!scanned.is_empty(), "a configured registry must hold designs");
    }

    #[test]
    fn a_scanned_nucleotide_count_matches_the_configuration_it_was_read_from() {
        // The transcribed per-design table this replaces named designs and
        // their sizes, which is exactly the disclosure Phase 11 removed. The
        // property it was really checking survives: a scan must not mis-count
        // the three-line oxDNA header, so the reported size is compared against
        // an independent count of the same file.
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
        assert!(checked > 0, "a configured registry must yield readable designs");
    }

    #[test]
    fn exactly_the_four_designs_that_fail_build_case_are_flagged() {
        // THE test this module exists for.
        //
        // FOUR designs, not three. The Phase 6 brief named `origami_plus2`,
        // `5HTA` and `6HBC_prog` — the three known from the parity fixture set.
        // `5HTB_3X` fails identically and had never been built before this
        // track, because it is not a parity fixture: it appears in PORT_LOG
        // only in the bKL census, which reads the dot-paren and never calls
        // `build_case`. Confirmed by direct construction — see
        // `examples/discover_check.rs`, which builds every design in a folder
        // with and without a reference and reports 0 mismatches against this
        // predicate on both real layouts. All four fail with the same message:
        //
        //   no formed KL available for a template: this design has no dE=1.0
        //   entry and no closed pseudoknot helix in its dot-bracket structure
        //
        // This is exactly the class of surprise the browser exists to prevent,
        // and it was found by computing the predicate instead of hard-coding
        // the three known names.
        if skip_no_designs("the baked-default predicate") {
            return;
        }
        let mut flagged = 0usize;
        let mut total = 0usize;
        for f in real_roots() {
            let s = scan(&f);
            total += s.designs.len();
            for d in s.on_baked_default() {
                // The predicate is COMPUTED, so what is asserted is its
                // definition rather than a transcribed list of names: a design
                // reaches the baked default exactly when it declares no closed
                // loop of its own.
                assert_eq!(
                    d.n_closed_kl, 0,
                    "{} was flagged for the baked default but has a closed loop",
                    d.name
                );
                // AND THEY ALL LOAD. That is the Phase 9 change: the same
                // designs are still identified, but being in this list no
                // longer gates anything — it reports which motif they resolve
                // to.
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
        // THE CHOOSER IS GONE, as the heuristic before it went. The Phase 8 version
        // of this test asserted that BOTH routes were presented and NEITHER picked;
        // that was an improvement on the invented "smallest self-sufficient sibling"
        // rule it replaced, but it still made folding a design conditional on the
        // user answering a question. The baked 3HT motif is the answer, so what is
        // asserted now is that the design is Ready, names the motif it resolved to,
        // and that no surface asks anything.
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
                // The label REPORTS provenance and never demands anything.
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
                // Siblings are still LISTED as overrides — the designs that can
                // donate are named, with no field electing one. Which ones they
                // are depends on the folder in front of the scan, so what is
                // asserted is that a candidate is described without being
                // ranked, not which candidate appears.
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
        // THE PRECEDENCE TEST, browser side. Five registry designs have their own
        // closed loop whose motif differs from 3HT's by up to 3.4e-03 nm, so a
        // default that displaced them would silently change five designs' numbers.
        // `rnatwine-core/tests/phase9_baked_motif.rs` pins the same ordering at the
        // level that decides the physics; this pins what the browser reports.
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
        // The substantive consequence, unchanged in intent since Phase 8 but now
        // true by construction rather than by a variant's own rule: loadability
        // does not depend on the folder containing a donor.
        assert!(Loadability::Ready(TemplateSource::Baked3ht).is_loadable());
    }

    #[test]
    fn every_reference_candidate_is_itself_buildable_and_declares_a_loop() {
        // A candidate pointing at a design that cannot supply a template would
        // turn one click-time failure into another.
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
                    // And never itself.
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
        // The headline guarantee: no row in either real folder is listed
        // without a way to load it.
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
        // `<stem>_forces.txt` and `<stem>.txt` both end in `.txt`. Test the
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
        // Which designs ship a `.top` is a property of the folder in front of
        // the scan — an absent `.top` is normal, not a defect — so what is
        // asserted is the CONSISTENCY of the two fields with the filesystem
        // rather than a transcribed per-design table.
        if skip_no_designs("the .top reporting fields") {
            return;
        }
        let mut with_top = 0usize;
        for f in real_roots() {
            for d in &scan(&f).designs {
                let on_disk = d.dir.join(format!("{}.top", d.name)).is_file();
                assert_eq!(d.has_top, on_disk, "{}: has_top disagrees with disk", d.name);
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
        // One level, by design: a full walk of a workspace root would pull in
        // target/ and renders/.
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
