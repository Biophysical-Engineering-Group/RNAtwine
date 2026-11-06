//! A pyFuRNAce blueprint (`.json`) for a design RNAtwine imported, with its kissing loops as
//! pyFuRNAce kissing-loop cells, which pyFuRNAce's own reading of a structure does not give.
//!
//! The design's sequence and structure (`<name>.txt`) and its loops with their classes (the
//! import manifest, `<name>.import.toml`) go to `python/pyfurnace_blueprint.py`, run with the
//! user's pyFuRNAce ([`crate::adjust::find_pyfurnace`]). That draws the design (below), writes
//! each loop into it as a kissing-loop cell, and gives every cell its nucleotides'
//! coordinates from the design's `.dat`, joined where the design joins them, so pyFuRNAce's
//! 3D is the design's whatever the drawing. It reads the file back and writes it only if it
//! carries the same strands, stems and loops and its 3D export is the design's ([`Report`]).
//!
//! The drawing is one row per coaxial stack when it can be ([`Stacks`]): RNAtwine finds the
//! stacks from the imported design (its helix segments, the segments stacked end to end, and
//! the kissing loops formed in the input), and the builder draws each stack as a row, with
//! the strands between rows routed between them. Where that drawing cannot be made, or its
//! file fails the checks, the builder falls back to pyFuRNAce's own drawing of the structure
//! and says why ([`Report::layout`]).
//!
//! The file is written apart from the design's own `<name>.json`, which RNAtwine reads as a
//! pyFuRNAce drawing of the design ([`default_path`]).
//!
//! Another configuration of the design, a relax's say, can be carried instead of its own
//! ([`write_with_coords`]): an import is drawn as above, and a pyFuRNAce design keeps its own
//! drawing, its own `.json` read and every cell given the new coordinates.
//!
//! Long-form notes: docs/pdb_import.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};
use serde::{Deserialize, Serialize};

/// The builder, run with the user's Python.
pub const BLUEPRINT_SCRIPT: &str = include_str!("../python/pyfurnace_blueprint.py");

/// The rows drawing, beside the builder.
pub const ROWS_SCRIPT: &str = include_str!("../python/pyfurnace_rows.py");

/// One loop as the builder takes it: its class and its halves' ranges (indices into the
/// sequence without `&`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LoopSpec {
    pub class: String,
    pub fwd: [usize; 2],
    pub rev: [usize; 2],
}

/// What the builder is asked to write.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Request {
    /// With `&` between strands.
    pub sequence: String,
    /// Dot-bracket, `&` as in the sequence.
    pub structure: String,
    pub loops: Vec<LoopSpec>,
    /// The design's oxDNA configuration, whose coordinates every cell carries.
    pub dat: PathBuf,
    /// The design's coaxial stacks, for the rows drawing; None when they could not be found.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stacks: Option<Stacks>,
    /// Why there are no stacks.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stacks_note: Option<String>,
    /// A pyFuRNAce design's own `.json`, drawn as it is with the coordinates of `dat`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub own_json: Option<PathBuf>,
    /// An import's own configuration, whatever `dat` carries: every cell is tagged with its
    /// nucleotides' design indices, and a locked nucleotide with its lock and its position
    /// here, so the locks travel with the cells through pyFuRNAce edits. None for a
    /// pyFuRNAce design, whose own `.json` keeps whatever tags it has.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lock_dat: Option<PathBuf>,
    /// The import's locks (`<name>.locks.toml`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub locks: Vec<LockSpec>,
    /// Draw every row of the rows drawing at kissing-loop height (one line above and below
    /// its cells), as a row holding a `KissingDimer` is drawn. A row drawn at three lines
    /// breaks in pyFuRNAce when a taller cell (a `KissingLoop120` or `KissingLoop180` half,
    /// four lines) is put in it: pyFuRNAce carries a corner on to the taller row's edge but
    /// not a strand crossing it there, so a loop swapped for a kissing loop there cuts the
    /// strand (7EZ0: each such swap cut it in two). False draws rows at three lines where
    /// they can be.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub tall_rows: bool,
}

/// One import lock, design indices.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct LockSpec {
    pub sites: Vec<usize>,
    /// The base contacts the dot-bracket cannot express, which the lock holds as pairs.
    pub contacts: Vec<(usize, usize)>,
}

/// What the rows drawing needs from RNAtwine, indices into the sequence without `&`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Stacks {
    /// Helix segments, each its pairs `(i, j)` in order along the helix
    /// ([`rnatwine_core::model::build`]'s `segments`, less the runs an import's idealization
    /// adds: [`declared_segments`]).
    pub segments: Vec<Vec<(usize, usize)>>,
    /// Segments stacked end to end, a bKL's projecting helix set apart
    /// ([`rnatwine_core::solve::coaxstack::coax_links`]).
    pub links: Vec<(usize, usize)>,
    /// Segments joined through a kissing loop ([`rnatwine_core::solve::coaxstack::kl_bridges`]).
    pub bridges: Vec<Bridge>,
    pub kissing_loops: Vec<StackLoop>,
}

/// Two segments joined through the kissing loop `key`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Bridge {
    pub a: usize,
    pub b: usize,
    pub key: String,
}

/// A kissing loop as the rows drawing sees it: formed in the input when its widest kissing
/// pair is within [`rnatwine_core::solve::coaxstack::UNFORMED_CLASP_NM`]. Only a formed loop
/// joins two stacks into one row, whatever its role.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct StackLoop {
    pub key: String,
    pub fwd: [usize; 2],
    pub rev: [usize; 2],
    pub formed: bool,
}

/// The stacks of the design at `dat`, from RNAtwine's build of it at the imported geometry,
/// over the pairs its structure declares ([`declared_segments`]).
///
/// # Errors
/// The design does not build.
pub fn stacks(dat: &Path) -> Result<Stacks> {
    use rnatwine_core::solve::coaxstack::{
        clasp_gap_nm, coax_links, kl_bridges, UNFORMED_CLASP_NM,
    };
    let files = crate::session::DesignFiles::discover(dat)?;
    let flags = rnatwine_core::config::Flags::adopted();
    let opts = crate::session::build_options(&files, &flags, None, None)?;
    let case =
        rnatwine_core::model::build::build_case(&files.dat, &files.forces, &files.txt, &opts)?;
    // The drawing carries the design's stems: the runs an import's idealization adds
    // (`model::idealize`) are helices of the model, not pairs of the design's structure.
    let segs = match read_txt(dat) {
        Ok((_, structure, _)) => declared_segments(&case.segments, &declared_pairs(&structure)),
        Err(_) => case.segments.clone(),
    };
    let (pos, segs, kls) = (&case.pos_built, &segs, &case.kissing_loops);
    let links = coax_links(pos, segs, kls, true);
    let bridges = kl_bridges(pos, segs, kls, &links)
        .into_iter()
        .map(|b| Bridge { a: b.seg_a, b: b.seg_b, key: b.key })
        .collect();
    let kissing_loops = kls
        .iter()
        .map(|k| StackLoop {
            key: k.key.clone(),
            fwd: [k.fwd_range.0, k.fwd_range.1],
            rev: [k.rev_range.0, k.rev_range.1],
            formed: clasp_gap_nm(pos, k).is_some_and(|g| g <= UNFORMED_CLASP_NM),
        })
        .collect();
    Ok(Stacks { segments: segs.clone(), links, bridges, kissing_loops })
}

/// Every pair a dot-bracket declares, `(i, j)` with `i < j` by nucleotide (`&` skipped): its
/// `()` stems and its other brackets (`[]`, `{}`, `<>`, `Aa` ...).
#[must_use]
pub fn declared_pairs(structure: &str) -> std::collections::BTreeSet<(usize, usize)> {
    let mut open: BTreeMap<char, Vec<usize>> = BTreeMap::new();
    let mut out = std::collections::BTreeSet::new();
    for (i, c) in structure.chars().filter(|&c| c != '&').enumerate() {
        let closes = match c {
            ')' => Some('('),
            ']' => Some('['),
            '}' => Some('{'),
            '>' => Some('<'),
            c if c.is_ascii_lowercase() => Some(c.to_ascii_uppercase()),
            _ => None,
        };
        if let Some(o) = closes {
            if let Some(j) = open.get_mut(&o).and_then(Vec::pop) {
                out.insert((j, i));
            }
        } else if matches!(c, '(' | '[' | '{' | '<') || c.is_ascii_uppercase() {
            open.entry(c).or_default().push(i);
        }
    }
    out
}

/// `segments` less every pair `declared` does not hold, and less the segments that leaves
/// empty: the design's own segments, without the runs an import's idealization adds.
#[must_use]
pub fn declared_segments(
    segments: &[Vec<(usize, usize)>],
    declared: &std::collections::BTreeSet<(usize, usize)>,
) -> Vec<Vec<(usize, usize)>> {
    segments
        .iter()
        .map(|s| {
            s.iter().copied().filter(|&(i, j)| declared.contains(&(i.min(j), i.max(j)))).collect()
        })
        .filter(|s: &Vec<(usize, usize)>| !s.is_empty())
        .collect()
}

/// pyFuRNAce's own 3D export of the blueprint against the design.
#[derive(Debug, Clone, Copy, Deserialize)]
pub struct Coordinates {
    /// After superposition, nm.
    pub rmsd_nm: f64,
    /// The least cosine between a nucleotide's `a1` in the export and in the design.
    pub a1_min: f64,
}

/// A loop left out of the blueprint, and why.
#[derive(Debug, Clone, Deserialize)]
pub struct LeftLoop {
    pub class: String,
    pub fwd: [usize; 2],
    pub rev: [usize; 2],
    pub why: String,
}

/// The builder's report.
#[derive(Debug, Clone, Deserialize)]
pub struct Report {
    /// The file read back carries the design; only then is it written.
    pub ok: bool,
    /// What differed when it did not.
    pub problems: Vec<String>,
    #[serde(default)]
    pub pyfurnace: String,
    #[serde(default)]
    pub n_nt: usize,
    #[serde(default)]
    pub rows: usize,
    /// Cells by pyFuRNAce motif type.
    #[serde(default)]
    pub cells: BTreeMap<String, usize>,
    #[serde(default)]
    pub loops_written: Vec<LoopSpec>,
    #[serde(default)]
    pub loops_left: Vec<LeftLoop>,
    /// The 3D check, when the coordinates were carried and the rest held.
    #[serde(default)]
    pub coordinates: Option<Coordinates>,
    /// `"rows"` (one row per coaxial stack), `"tree"` (pyFuRNAce's own drawing of the
    /// structure) or `"own"` (a pyFuRNAce design's own drawing).
    #[serde(default)]
    pub layout: String,
    /// Why the rows drawing was not used, when it was not.
    #[serde(default)]
    pub layout_note: Option<String>,
    /// Rows the rows drawing added to route strands between stacks.
    #[serde(default)]
    pub routing_rows: usize,
    /// Every row drawn at kissing-loop height ([`Request::tall_rows`]).
    #[serde(default)]
    pub tall_rows: bool,
    #[serde(default)]
    pub seconds: f64,
}

impl Report {
    /// One line: the loops written by class, the layout's size, the time.
    #[must_use]
    pub fn line(&self) -> String {
        let mut by: BTreeMap<&str, usize> = BTreeMap::new();
        for l in &self.loops_written {
            *by.entry(l.class.as_str()).or_default() += 1;
        }
        let classes: Vec<String> = by.iter().map(|(c, n)| format!("{n} {c}")).collect();
        let three_d = self.coordinates.map_or_else(String::new, |c| {
            format!(
                "; 3D carried, pyFuRNAce's export {:.4} nm RMSD to the coordinates carried",
                c.rmsd_nm
            )
        });
        let drawing = if self.layout == "own" {
            format!("the design's own pyFuRNAce drawing, {} rows", self.rows)
        } else if self.layout == "rows" {
            let tall = if self.tall_rows { ", every row at kissing-loop height" } else { "" };
            format!(
                "one row per coaxial stack, {} rows ({} routing){tall}",
                self.rows, self.routing_rows
            )
        } else {
            let why = self.layout_note.as_deref().map_or_else(String::new, |n| format!(": {n}"));
            format!("pyFuRNAce's own drawing, {} rows{why}", self.rows)
        };
        format!(
            "{} loop(s) as kissing-loop cells ({}), {} left out; {} cells, {drawing}{three_d}; {:.1} s",
            self.loops_written.len(),
            if classes.is_empty() { "none".into() } else { classes.join(", ") },
            self.loops_left.len(),
            self.cells.values().sum::<usize>(),
            self.seconds
        )
    }
}

/// Where a blueprint goes by default: `<name>_pyfurnace.json` beside the design.
#[must_use]
pub fn default_path(dat: &Path) -> PathBuf {
    let stem = dat.file_stem().map_or_else(String::new, |s| s.to_string_lossy().into_owned());
    dat.with_file_name(format!("{stem}_pyfurnace.json"))
}

/// The import manifest beside `dat`, when the design was imported.
#[must_use]
pub fn manifest_path(dat: &Path) -> Option<PathBuf> {
    let stem = dat.file_stem()?.to_string_lossy().into_owned();
    Some(dat.with_file_name(format!("{stem}.import.toml"))).filter(|p| p.is_file())
}

/// The request for the design at `dat`: `<name>.txt` and the manifest's loops.
///
/// # Errors
/// No manifest (not an import), an unreadable or inconsistent `.txt`, or a loop outside the
/// sequence.
pub fn request(dat: &Path) -> Result<Request> {
    let manifest = manifest_path(dat).ok_or_else(|| {
        anyhow!(
            "{} has no import manifest: a pyFuRNAce .json is written for designs RNAtwine \
             imported (a pyFuRNAce design has its own)",
            dat.display()
        )
    })?;
    let (sequence, structure, n) = read_txt(dat)?;
    let m: toml::Table = toml::from_str(&std::fs::read_to_string(&manifest)?)
        .with_context(|| format!("reading {}", manifest.display()))?;
    let range = |v: Option<&toml::Value>| -> Option<[usize; 2]> {
        let a = v?.as_array()?;
        let get = |k: usize| a.get(k)?.as_integer().and_then(|x| usize::try_from(x).ok());
        Some([get(0)?, get(1)?])
    };
    let mut loops = Vec::new();
    for (k, l) in m.get("loop").and_then(toml::Value::as_array).into_iter().flatten().enumerate() {
        let (Some(fwd), Some(rev)) = (range(l.get("fwd")), range(l.get("rev"))) else {
            bail!("{}: loop {} has no fwd/rev range", manifest.display(), k + 1);
        };
        if fwd[0] > fwd[1] || rev[0] > rev[1] || fwd[1].max(rev[1]) >= n {
            bail!("{}: loop {} lies outside the {n} nt", manifest.display(), k + 1);
        }
        let class = l.get("class").and_then(toml::Value::as_str).unwrap_or("unclassified");
        loops.push(LoopSpec { class: class.to_string(), fwd, rev });
    }
    let (stacks, stacks_note) = match stacks(dat) {
        Ok(s) => (Some(s), None),
        Err(e) => (None, Some(format!("RNAtwine could not find the stacks: {e:#}"))),
    };
    Ok(Request {
        sequence,
        structure,
        loops,
        dat: dat.to_path_buf(),
        stacks,
        stacks_note,
        own_json: None,
        lock_dat: Some(dat.to_path_buf()),
        locks: lock_sites(dat, n)?,
        tall_rows: false,
    })
}

/// Each lock's sites and contacts from the import's `<name>.locks.toml`; none without the file.
fn lock_sites(dat: &Path, n: usize) -> Result<Vec<LockSpec>> {
    let path = rnatwine_core::io::locks::path_beside(dat);
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let t: toml::Table = toml::from_str(&std::fs::read_to_string(&path)?)
        .with_context(|| format!("reading {}", path.display()))?;
    let mut out = Vec::new();
    for (k, l) in t.get("lock").and_then(toml::Value::as_array).into_iter().flatten().enumerate() {
        let idx = |v: &toml::Value| v.as_integer().and_then(|x| usize::try_from(x).ok());
        let sites: Option<Vec<usize>> = l
            .get("sites")
            .and_then(toml::Value::as_array)
            .and_then(|a| a.iter().map(idx).collect());
        let contacts: Option<Vec<(usize, usize)>> =
            l.get("contacts").and_then(toml::Value::as_array).map_or(Some(Vec::new()), |a| {
                a.iter()
                    .map(|c| match c.as_array().map(Vec::as_slice) {
                        Some([u, v]) => Some((idx(u)?, idx(v)?)),
                        _ => None,
                    })
                    .collect()
            });
        match (sites, contacts) {
            (Some(s), Some(c)) if s.iter().all(|&g| g < n) => {
                out.push(LockSpec { sites: s, contacts: c });
            }
            _ => bail!("{}: lock {} has no sites within the {n} nt", path.display(), k + 1),
        }
    }
    Ok(out)
}

/// The design's sequence and structure from `<name>.txt`, and its length without `&`.
fn read_txt(dat: &Path) -> Result<(String, String, usize)> {
    let txt = dat.with_extension("txt");
    let text =
        std::fs::read_to_string(&txt).with_context(|| format!("reading {}", txt.display()))?;
    let after = |key: &str| {
        let mut it = text.lines();
        it.by_ref().find(|l| l.trim() == key)?;
        it.next().map(|l| l.trim().to_string())
    };
    let (Some(sequence), Some(structure)) = (after("Sequence:"), after("Structure:")) else {
        bail!("{} has no Sequence: and Structure: lines", txt.display());
    };
    let n = sequence.chars().filter(|&c| c != '&').count();
    if structure.chars().filter(|&c| c != '&').count() != n {
        bail!("{}: sequence and structure differ in length", txt.display());
    }
    Ok((sequence, structure, n))
}

/// Where a blueprint carrying another configuration goes by default:
/// `<name>_relaxed_pyfurnace.json` beside the design.
#[must_use]
pub fn relaxed_default_path(dat: &Path) -> PathBuf {
    let stem = dat.file_stem().map_or_else(String::new, |s| s.to_string_lossy().into_owned());
    dat.with_file_name(format!("{stem}_relaxed_pyfurnace.json"))
}

/// The request for the design at `dat` carrying the configuration `coords` (a relax's, in the
/// design's nucleotide order): an import as [`request`] makes it, its stacks from the design;
/// a pyFuRNAce design with its own `<name>.json`, drawn as that file draws it.
///
/// # Errors
/// Neither an import nor a pyFuRNAce design, `coords` not the design's length (an assembly's
/// relax holds several copies), or as [`request`].
pub fn request_with_coords(dat: &Path, coords: &Path) -> Result<Request> {
    let (_, _, n) = read_txt(dat)?;
    let text =
        std::fs::read_to_string(coords).with_context(|| format!("reading {}", coords.display()))?;
    let m = text.lines().skip(3).filter(|l| !l.trim().is_empty()).count();
    if m != n {
        bail!(
            "{} has {m} nucleotides, the design {n}: a blueprint is of one design, and an \
             assembly's relax holds several copies",
            coords.display()
        );
    }
    if manifest_path(dat).is_some() {
        let mut r = request(dat)?;
        r.dat = coords.to_path_buf();
        return Ok(r);
    }
    let own = dat.with_extension("json");
    if !own.is_file() {
        bail!("{} is neither an import nor a pyFuRNAce design with its own .json", dat.display());
    }
    let (sequence, structure, _) = read_txt(dat)?;
    Ok(Request {
        sequence,
        structure,
        loops: Vec::new(),
        dat: coords.to_path_buf(),
        stacks: None,
        stacks_note: None,
        own_json: Some(own),
        lock_dat: None,
        locks: Vec::new(),
        tall_rows: false,
    })
}

/// [`write()`] carrying the configuration `coords` ([`request_with_coords`]).
///
/// # Errors
/// As [`request_with_coords`] and [`write()`].
pub fn write_with_coords(python: &Path, dat: &Path, coords: &Path, out: &Path) -> Result<Report> {
    write_opts(python, dat, Some(coords), out, false)
}

/// Write the blueprint for the design at `dat` to `out`, with pyFuRNAce under `python`. The
/// file is written only when the report is `ok`.
///
/// # Errors
/// As [`request`]; `out` is the design's own `.json`; the builder did not run or reported
/// nothing.
pub fn write(python: &Path, dat: &Path, out: &Path) -> Result<Report> {
    write_opts(python, dat, None, out, false)
}

/// [`write()`], or [`write_with_coords`] when `coords` is given, with every row drawn at
/// kissing-loop height when `tall_rows` ([`Request::tall_rows`]).
///
/// # Errors
/// As [`write()`] and [`write_with_coords`].
pub fn write_opts(
    python: &Path,
    dat: &Path,
    coords: Option<&Path>,
    out: &Path,
    tall_rows: bool,
) -> Result<Report> {
    let mut req = match coords {
        Some(c) => {
            if out == dat.with_extension("json") || out == c {
                bail!(
                    "{} is the design's own .json or the configuration carried; write the \
                     blueprint under another name",
                    out.display()
                );
            }
            request_with_coords(dat, c)?
        }
        None => {
            if out == dat.with_extension("json") {
                bail!(
                    "{} is the design's own .json, which RNAtwine reads as a pyFuRNAce drawing \
                     of this design; write the blueprint under another name",
                    out.display()
                );
            }
            request(dat)?
        }
    };
    req.tall_rows = tall_rows;
    write_request(python, &req, out)
}

/// [`write()`] for a request already made (a test may leave its stacks out, to draw it
/// pyFuRNAce's way).
///
/// # Errors
/// As [`write()`].
pub fn write_request(python: &Path, req: &Request, out: &Path) -> Result<Report> {
    let dat = &req.dat;
    // One folder per call: two builds of designs with the same stem in one process (the app's
    // import and build, or parallel tests) must not share the request and result files.
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let tmp = std::env::temp_dir().join(format!(
        "rnatwine-blueprint-{}-{}-{}",
        std::process::id(),
        CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
        dat.file_stem().map_or_else(String::new, |s| s.to_string_lossy().into_owned())
    ));
    std::fs::create_dir_all(&tmp)?;
    let run = || -> Result<Report> {
        let script = tmp.join("pyfurnace_blueprint.py");
        std::fs::write(&script, BLUEPRINT_SCRIPT)?;
        std::fs::write(tmp.join("pyfurnace_rows.py"), ROWS_SCRIPT)?;
        let req_path = tmp.join("request.json");
        std::fs::write(&req_path, serde_json::to_string(req)?)?;
        let made = tmp.join("blueprint.json");
        let r = std::process::Command::new(python)
            .arg(&script)
            .arg(&req_path)
            .arg(&made)
            .output()
            .with_context(|| format!("running {}", python.display()))?;
        let stdout = String::from_utf8_lossy(&r.stdout);
        let Some(last) = stdout.lines().rev().find(|l| l.trim_start().starts_with('{')) else {
            let err = String::from_utf8_lossy(&r.stderr);
            bail!("the blueprint builder failed: {}", err.lines().last().unwrap_or("no output"));
        };
        let report: Report =
            serde_json::from_str(last).context("reading the blueprint builder's report")?;
        if report.ok {
            if let Some(d) = out.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(d)?;
            }
            std::fs::copy(&made, out).with_context(|| format!("writing {}", out.display()))?;
        }
        Ok(report)
    };
    let done = run();
    let _ = std::fs::remove_dir_all(&tmp);
    done
}

/// What a [`Job`] ends with: the pyFuRNAce used and the report, or why it could not run.
pub type JobResult = std::result::Result<(crate::adjust::Found, Report), String>;

/// [`write()`] on a worker thread, pyFuRNAce found first ([`crate::adjust::find_pyfurnace`]).
pub struct Job {
    rx: std::sync::mpsc::Receiver<JobResult>,
}

impl Job {
    /// Find pyFuRNAce (`configured` first) and write the blueprint for `dat` to `out`,
    /// carrying the configuration `coords` when given ([`write_with_coords`]).
    #[must_use]
    pub fn spawn(
        configured: Option<PathBuf>,
        dat: PathBuf,
        coords: Option<PathBuf>,
        out: PathBuf,
    ) -> Self {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let r = (|| -> JobResult {
                match &coords {
                    Some(c) => request_with_coords(&dat, c).map(|_| ()),
                    None => request(&dat).map(|_| ()),
                }
                .map_err(|e| format!("{e:#}"))?;
                let (found, tried) = crate::adjust::find_pyfurnace(configured.as_deref());
                let Some(f) = found else {
                    let t: Vec<String> =
                        tried.iter().map(|(p, why)| format!("{}: {why}", p.display())).collect();
                    return Err(format!(
                        "no Python with pyFuRNAce found (set one in the Adjust tab, or {}); tried {}",
                        crate::adjust::PYTHON_ENV,
                        t.join("; ")
                    ));
                };
                let rep = match &coords {
                    Some(c) => write_with_coords(&f.python, &dat, c, &out),
                    None => write(&f.python, &dat, &out),
                }
                .map_err(|e| format!("{e:#}"))?;
                Ok((f, rep))
            })();
            let _ = tx.send(r);
        });
        Self { rx }
    }

    /// The result once there is one.
    #[must_use]
    pub fn poll(&self) -> Option<JobResult> {
        match self.rx.try_recv() {
            Ok(r) => Some(r),
            Err(std::sync::mpsc::TryRecvError::Empty) => None,
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                Some(Err("the blueprint worker stopped without a result".into()))
            }
        }
    }
}

#[cfg(test)]
#[path = "tests/blueprint.rs"]
mod tests;
