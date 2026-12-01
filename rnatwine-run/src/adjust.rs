//! Adjust: change a design's stem, dovetail and linker lengths one step at a time through the
//! user's own pyFuRNAce, and carry the relaxed shape across each change, so the relax that
//! follows starts from what is on screen.
//!
//! RNAtwine does not depend on pyFuRNAce. The edit runs in a Python that can import it, found
//! at run time ([`find_pyfurnace`]), as one long-lived worker process ([`Worker`]) that holds
//! the design in memory and rewrites its files after each change. Without one, nothing here
//! runs and the rest of RNAtwine is unaffected. Every change is made by pyFuRNAce's own
//! calls; the script is [`EDIT_SCRIPT`].
//!
//! Long-form notes: docs/app.md

use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

use anyhow::{anyhow, bail, Context, Result};
use rnatwine_core::geom::{Positions, Vec3};
use rnatwine_core::io::design_edit::{EditableDesign, Motif, MotifKind, SiteKind};
use rnatwine_core::linalg::add;
use rnatwine_core::model::junction_state::JunctionPivot;
use serde::Deserialize;

use crate::session::DesignFiles;

/// The edit worker the found Python runs (`serve`), or replays an edits file with (`apply`).
pub const EDIT_SCRIPT: &str = include_str!("../python/pyfurnace_edit.py");

/// Environment variable naming the Python to use, ahead of the ones searched for.
pub const PYTHON_ENV: &str = "RNATWINE_PYFURNACE_PYTHON";

/// The folder, inside the cache folder the caller gives [`work_dir`], that holds the working
/// copies of designs being adjusted.
pub const WORK_DIR: &str = "adjust";

/// Nearest kept neighbors a new nucleotide is placed by ([`carry_positions`]).
pub const CARRY_NEIGHBOURS: usize = 8;

/// Whether the worker's edits are tested against pyFuRNAce `version`: the versions whose
/// `.json` RNAtwine reads.
#[must_use]
pub fn version_supported(version: &str) -> bool {
    rnatwine_core::io::pyfurnace_json::SUPPORTED_VERSIONS.contains(&version)
}

/// Python interpreters to try, in order, without duplicates: `configured`, [`PYTHON_ENV`], an
/// active conda environment's, `python3` and `python` on `PATH`, then the usual conda and
/// Homebrew locations and their environments (an app started from the Finder has almost no
/// `PATH`).
#[must_use]
pub fn python_candidates(configured: Option<&Path>) -> Vec<PathBuf> {
    let mut out: Vec<PathBuf> = Vec::new();
    let mut push = |p: PathBuf| {
        if !out.contains(&p) {
            out.push(p);
        }
    };
    if let Some(p) = configured {
        push(p.to_path_buf());
    }
    if let Some(p) = std::env::var_os(PYTHON_ENV).filter(|v| !v.is_empty()) {
        push(PathBuf::from(p));
    }
    if let Some(prefix) = std::env::var_os("CONDA_PREFIX") {
        push(Path::new(&prefix).join("bin").join("python"));
    }
    if let Some(path) = std::env::var_os("PATH") {
        for exe in ["python3", "python"] {
            for dir in std::env::split_paths(&path) {
                let p = dir.join(exe);
                if p.is_file() {
                    push(p);
                    break;
                }
            }
        }
    }
    let home = std::env::var_os("HOME").map(PathBuf::from);
    let mut roots: Vec<PathBuf> = Vec::new();
    if let Some(h) = &home {
        for d in [
            "miniforge3",
            "miniconda3",
            "mambaforge",
            "anaconda3",
            "opt/anaconda3",
            "opt/miniconda3",
        ] {
            roots.push(h.join(d));
        }
    }
    for d in [
        "/opt/anaconda3",
        "/opt/miniconda3",
        "/opt/homebrew/Caskroom/miniforge/base",
        "/opt/homebrew/Caskroom/miniconda/base",
    ] {
        roots.push(PathBuf::from(d));
    }
    for root in &roots {
        push(root.join("bin").join("python"));
    }
    if let Some(h) = &home {
        push(h.join(".pyenv").join("shims").join("python3"));
    }
    for exe in ["/opt/homebrew/bin/python3", "/usr/local/bin/python3"] {
        push(PathBuf::from(exe));
    }
    for root in &roots {
        if let Ok(rd) = std::fs::read_dir(root.join("envs")) {
            let mut envs: Vec<PathBuf> =
                rd.flatten().map(|e| e.path().join("bin").join("python")).collect();
            envs.sort();
            for p in envs {
                push(p);
            }
        }
    }
    out.retain(|p| p.is_file());
    out
}

/// A Python that has pyFuRNAce installed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Found {
    /// The interpreter.
    pub python: PathBuf,
    /// Its pyFuRNAce version.
    pub version: String,
}

impl Found {
    /// One line for the status: which pyFuRNAce, where, and whether its edits are tested.
    #[must_use]
    pub fn line(&self) -> String {
        let tested = if version_supported(&self.version) {
            String::new()
        } else {
            format!(
                " (untested: edits are tested with {})",
                rnatwine_core::io::pyfurnace_json::SUPPORTED_VERSIONS.join(", ")
            )
        };
        format!("pyFuRNAce {} at {}{tested}", self.version, self.python.display())
    }
}

/// The pyFuRNAce version installed for `python`, without importing it. `Err` says why not.
///
/// # Errors
/// When the interpreter cannot be run or has no pyFuRNAce.
pub fn pyfurnace_version(python: &Path) -> Result<String> {
    let out = Command::new(python)
        .args(["-c", "import importlib.metadata as m; print(m.version('pyfurnace'))"])
        .stdin(Stdio::null())
        .output()
        .with_context(|| format!("running {}", python.display()))?;
    if !out.status.success() {
        bail!("no pyFuRNAce installed for it");
    }
    let v = String::from_utf8_lossy(&out.stdout).trim().to_string();
    if v.is_empty() {
        bail!("no pyFuRNAce version reported");
    }
    Ok(v)
}

/// The first of [`python_candidates`] with pyFuRNAce installed, and each candidate tried with
/// what was found, for the message when none has it.
#[must_use]
pub fn find_pyfurnace(configured: Option<&Path>) -> (Option<Found>, Vec<(PathBuf, String)>) {
    let mut tried = Vec::new();
    for python in python_candidates(configured) {
        match pyfurnace_version(&python) {
            Ok(version) => return (Some(Found { python, version }), tried),
            Err(e) => tried.push((python, format!("{e:#}"))),
        }
    }
    (None, tried)
}

/// Where along its row's helix an edited cell sits: the cells between the nearest crossovers
/// (dovetails) either side, and the base pairs between them.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct Helix {
    /// The dovetail before the cell, `[row, col]`, if any.
    pub from: Option<[usize; 2]>,
    /// The dovetail after the cell, if any.
    pub to: Option<[usize; 2]>,
    /// Base pairs between the two.
    pub pairs: usize,
    /// Whether `from` and `to` are known: the native engine counts the helix's pairs without
    /// knowing pyFuRNAce's cells, and leaves both `None`.
    #[serde(default = "yes")]
    pub ends_known: bool,
}

fn yes() -> bool {
    true
}

impl Helix {
    /// `; helix 30 bp between crossovers (3,2) and (3,6)`, or `; helix 30 bp`.
    fn describe(&self) -> String {
        if !self.ends_known {
            return format!("; helix {} bp", self.pairs);
        }
        let end = |e: &Option<[usize; 2]>| {
            e.map_or_else(|| "the row's end".to_string(), |[r, c]| format!("({r},{c})"))
        };
        format!("; helix {} bp between {} and {}", self.pairs, end(&self.from), end(&self.to))
    }
}

/// `Stem (3,3)`, or `helix` for a place with no pyFuRNAce cell.
fn place(motif: &str, row: Option<usize>, col: Option<usize>) -> String {
    match (row, col) {
        (Some(r), Some(c)) => format!("{motif} ({r},{c})"),
        _ => motif.to_string(),
    }
}

/// What a nucleotide is and what can change there.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Cell {
    /// The nucleotide, in exported order.
    pub nt: usize,
    /// Its pyFuRNAce cell; `None` for a design with no `.json` (an import).
    pub row: Option<usize>,
    pub col: Option<usize>,
    /// The cell's motif class (`Stem`, `Dovetail`, `Motif`, `KissingLoop180`...), or for a
    /// design with no cells what RNAtwine sees there (`helix`, `linker`).
    pub motif: String,
    /// The cell strand holding it, and its offset along that strand's sequence.
    pub strand: usize,
    pub offset: usize,
    /// Its base.
    pub base: String,
    /// `"pair"` (a stem or dovetail: a base pair is added or removed), `"nt"` (an unpaired
    /// linker: one nucleotide), or `None`: not editable, for the reason in `why`.
    pub kind: Option<String>,
    pub why: String,
    /// Pairs in the stem, or nucleotides on the linker strand.
    pub length: Option<usize>,
    /// A dovetail's signed length (its sign is its crossover direction).
    pub signed_length: Option<i64>,
    /// For a stem or dovetail, the helix between the crossovers either side.
    pub helix: Option<Helix>,
    /// In a loop or motif that slides along its helix: the two helices flanking it
    /// ([`Editor::slide`]).
    #[serde(default)]
    pub slide: Option<Slide>,
    /// Why nothing slides here, for a nucleotide that is not a helix pair.
    #[serde(default)]
    pub no_slide: Option<String>,
}

/// A slide offered at a nucleotide ([`Editor::slide`]).
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct Slide {
    /// A kissing loop between its own stem and its partner's, else a motif between an outer
    /// helix and an inner one.
    pub kissing: bool,
    /// The two helices, the one `grow_first` grows first: name and pairs.
    pub flanks: [(String, usize); 2],
    /// Why the slide growing the first helix, or the second, cannot be made.
    pub blocked: [Option<String>; 2],
}

impl Slide {
    #[must_use]
    pub fn of(m: &Motif) -> Self {
        Self {
            kissing: m.kind == MotifKind::KissingLoop,
            flanks: [0, 1].map(|k| (m.flank_name(k).to_string(), m.flanks[k].pairs)),
            blocked: [m.blocked(true), m.blocked(false)],
        }
    }
}

impl Cell {
    /// Whether a length change can be made here.
    #[must_use]
    pub fn editable(&self) -> bool {
        self.kind.is_some()
    }

    /// `"bp"` for a stem or dovetail, `"nt"` for a linker.
    #[must_use]
    pub fn unit(&self) -> &'static str {
        if self.kind.as_deref() == Some("pair") {
            "bp"
        } else {
            "nt"
        }
    }

    /// E.g. `Stem (3,3), 11 bp`, or `KissingDimer (3,4)` when not editable.
    #[must_use]
    pub fn label(&self) -> String {
        let at = place(&self.motif, self.row, self.col);
        match self.length {
            Some(n) if self.editable() => format!("{at}, {n} {}", self.unit()),
            _ => at,
        }
    }
}

/// What an edit did.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Edited {
    /// The edited cell (`None` without a `.json`).
    pub row: Option<usize>,
    pub col: Option<usize>,
    pub motif: String,
    /// `"pair"` or `"nt"`.
    pub kind: String,
    /// Steps made; fewer than asked when a later one was refused, for the reason in `stopped`.
    pub applied: usize,
    pub stopped: Option<String>,
    /// Each nucleotide's index in the edited design, by its index before the edit (-1: removed).
    pub map: Vec<i64>,
    /// Where the clicked nucleotide is now; its nearest survivor on its strand if it went.
    pub nt_after: Option<usize>,
    /// The cell's length (pairs, or linker nucleotides) before and after.
    pub length_before: usize,
    pub length_after: Option<usize>,
    /// The helix between the crossovers either side, after the edit.
    pub helix: Option<Helix>,
    /// Nucleotides in the edited design.
    pub n_nt: usize,
    /// Edits that can be undone.
    pub undo_depth: usize,
    /// What else the edit changed, e.g. a locked stem cell released (native edits only).
    #[serde(default)]
    pub note: Option<String>,
}

impl Edited {
    /// E.g. `Stem (3,3) 11 -> 14 bp; helix 30 bp between crossovers (3,2) and (3,6)`.
    #[must_use]
    pub fn line(&self) -> String {
        let unit = if self.kind == "pair" { "bp" } else { "nt" };
        let after = self.length_after.map_or_else(|| "?".into(), |n| n.to_string());
        let mut s = format!(
            "{} {} -> {after} {unit}",
            place(&self.motif, self.row, self.col),
            self.length_before
        );
        if let Some(h) = &self.helix {
            s.push_str(&h.describe());
        }
        if let Some(why) = &self.stopped {
            s.push_str(&format!("; stopped after {} step(s): {why}", self.applied));
        }
        if let Some(note) = &self.note {
            s.push_str(&format!("; {note}"));
        }
        s
    }
}

/// The pyFuRNAce worker: one Python process holding one design, answering one request at a
/// time. Dropping it ends the process.
pub struct Worker {
    child: Child,
    stdin: ChildStdin,
    stdout: BufReader<ChildStdout>,
    dir: PathBuf,
    /// The pyFuRNAce version the worker imported.
    pub pyfurnace: String,
}

impl Worker {
    /// Start the worker under `python` (about a second: the import of pyFuRNAce). Its own
    /// output goes to a log beside the script, in a folder of the system's temporary one.
    ///
    /// # Errors
    /// When the script cannot be written, the process cannot start, or it does not answer.
    pub fn start(python: &Path) -> Result<Self> {
        static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let k = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("rnatwine-adjust-{}-{k}", std::process::id()));
        std::fs::create_dir_all(&dir).with_context(|| format!("creating {}", dir.display()))?;
        let script = dir.join("pyfurnace_edit.py");
        std::fs::write(&script, EDIT_SCRIPT)
            .with_context(|| format!("writing {}", script.display()))?;
        let log = std::fs::File::create(dir.join("worker.log"))?;
        let mut child = Command::new(python)
            .arg("-u")
            .arg(&script)
            .arg("serve")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::from(log))
            .spawn()
            .with_context(|| format!("starting {}", python.display()))?;
        let stdin = child.stdin.take().ok_or_else(|| anyhow!("no stdin for the worker"))?;
        let stdout =
            BufReader::new(child.stdout.take().ok_or_else(|| anyhow!("no stdout for the worker"))?);
        let mut w = Self { child, stdin, stdout, dir, pyfurnace: String::new() };
        let hello = w.call(&serde_json::json!({ "op": "hello" }))?;
        w.pyfurnace = hello["pyfurnace"].as_str().unwrap_or("?").to_string();
        Ok(w)
    }

    /// The worker's log (pyFuRNAce's own messages and any traceback).
    #[must_use]
    pub fn log_path(&self) -> PathBuf {
        self.dir.join("worker.log")
    }

    fn call(&mut self, req: &serde_json::Value) -> Result<serde_json::Value> {
        writeln!(self.stdin, "{req}").context("the pyFuRNAce worker is not running")?;
        self.stdin.flush()?;
        let mut line = String::new();
        if self.stdout.read_line(&mut line)? == 0 {
            bail!("the pyFuRNAce worker exited; its log is {}", self.log_path().display());
        }
        let v: serde_json::Value =
            serde_json::from_str(&line).context("reading the worker's reply")?;
        if v["ok"] != serde_json::Value::Bool(true) {
            bail!("{}", v["error"].as_str().unwrap_or("the worker refused the request"));
        }
        Ok(v)
    }

    /// Load the design `json` and write its working copy into `out` as `name`; returns its
    /// nucleotide count.
    ///
    /// # Errors
    /// When pyFuRNAce cannot load or export it.
    pub fn open(&mut self, json: &Path, out: &Path, name: &str) -> Result<usize> {
        let r = self
            .call(&serde_json::json!({ "op": "open", "json": json, "out": out, "name": name }))?;
        count(&r)
    }

    /// What nucleotide `nt` is, and what can change there.
    ///
    /// # Errors
    /// When no design is open or `nt` is outside it.
    pub fn describe(&mut self, nt: usize) -> Result<Cell> {
        let r = self.call(&serde_json::json!({ "op": "describe", "nt": nt }))?;
        serde_json::from_value(r).context("reading the cell description")
    }

    /// Add (`delta > 0`) or remove base pairs or nucleotides at `nt`, `delta.abs()` steps, and
    /// rewrite the working copy. `bases`: the new pair (clicked strand's base first, e.g.
    /// `"GC"`) or linker base; `None` copies the clicked one.
    ///
    /// # Errors
    /// When the first step is refused (a fixed motif, a stem's last pair) or pyFuRNAce fails.
    pub fn edit(&mut self, nt: usize, delta: i64, bases: Option<&str>) -> Result<Edited> {
        let r = self
            .call(&serde_json::json!({ "op": "edit", "nt": nt, "delta": delta, "bases": bases }))?;
        serde_json::from_value(r).context("reading the edit's reply")
    }

    /// Undo the last edit request; returns `(nucleotides, edits left to undo)`.
    ///
    /// # Errors
    /// When there is nothing to undo.
    pub fn undo(&mut self) -> Result<(usize, usize)> {
        let r = self.call(&serde_json::json!({ "op": "undo" }))?;
        Ok((count(&r)?, r["undo_depth"].as_u64().unwrap_or(0) as usize))
    }

    /// Write the design as it now is into `out` as `name`, with `<name>.edits.json`, the edits
    /// that made it (replayable with the script's `apply`).
    ///
    /// # Errors
    /// When the files cannot be written.
    pub fn save(&mut self, out: &Path, name: &str) -> Result<usize> {
        let r = self.call(&serde_json::json!({ "op": "save", "out": out, "name": name }))?;
        count(&r)
    }
}

fn count(r: &serde_json::Value) -> Result<usize> {
    r["n_nt"]
        .as_u64()
        .map(|n| n as usize)
        .ok_or_else(|| anyhow!("the worker's reply has no nucleotide count"))
}

impl Drop for Worker {
    fn drop(&mut self) {
        let _ = writeln!(self.stdin, "{}", serde_json::json!({ "op": "quit" }));
        let _ = self.stdin.flush();
        let t0 = std::time::Instant::now();
        while t0.elapsed() < std::time::Duration::from_millis(500) {
            if matches!(self.child.try_wait(), Ok(Some(_))) {
                let _ = std::fs::remove_dir_all(&self.dir);
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        let _ = self.child.kill();
        let _ = self.child.wait();
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// Which engine makes Adjust's edits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Engine {
    /// RNAtwine's own ([`rnatwine_core::io::design_edit`]): every design, imports included, no
    /// Python. On a pyFuRNAce design it gives pyFuRNAce's index map, sequence and structure,
    /// and its drawing wherever pyFuRNAce's own can be stated without its grid.
    #[default]
    Native,
    /// The user's pyFuRNAce, on a design with its `.json`.
    Pyfurnace,
}

impl Engine {
    /// The names `--engine` takes.
    pub const NAMES: [&'static str; 2] = ["native", "pyfurnace"];

    /// # Errors
    /// A name not in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "native" => Ok(Self::Native),
            "pyfurnace" => Ok(Self::Pyfurnace),
            _ => bail!("engine {s:?}: one of {:?}", Self::NAMES),
        }
    }
}

/// RNAtwine's own edits of one design's working copy, with undo and an edits log.
pub struct NativeEditor {
    design: EditableDesign,
    source: PathBuf,
    out: PathBuf,
    name: String,
    /// The design and the log before each request that changed it.
    undo: Vec<(EditableDesign, Vec<serde_json::Value>)>,
    log: Vec<serde_json::Value>,
}

/// An open working copy under Adjust, edited by either engine. Both answer with the same
/// [`Cell`] and [`Edited`], and give the same index map for the same edit.
pub enum Editor {
    Native(Box<NativeEditor>),
    Pyfurnace(Worker),
}

impl Editor {
    /// Open `files` for native edits: its working copy is written to `out` as `name`.
    ///
    /// # Errors
    /// When the design does not read ([`EditableDesign::open`]) or `out` cannot be written.
    pub fn open_native(files: &DesignFiles, out: &Path, name: &str) -> Result<(Self, usize)> {
        let design = EditableDesign::open(&files.dat)
            .with_context(|| format!("reading {} for editing", files.dat.display()))?;
        // An earlier pyFuRNAce session's export would win over this copy's own files.
        let stale = out.join(format!("{name}.json"));
        if stale.exists() {
            std::fs::remove_file(&stale)
                .with_context(|| format!("removing {}", stale.display()))?;
        }
        design.write(out, name)?;
        let n = design.n_nt();
        let e = NativeEditor {
            design,
            source: files.dat.clone(),
            out: out.to_path_buf(),
            name: name.to_string(),
            undo: Vec::new(),
            log: Vec::new(),
        };
        Ok((Self::Native(Box::new(e)), n))
    }

    /// Open `files` in pyFuRNAce, run by `python`: its `.json` is loaded and the working copy
    /// written to `out` as `name`.
    ///
    /// # Errors
    /// No `.json` beside the design, or pyFuRNAce failing to start or load it.
    pub fn open_pyfurnace(
        python: &Path,
        files: &DesignFiles,
        out: &Path,
        name: &str,
    ) -> Result<(Self, usize)> {
        let json = design_json(files)?;
        let mut w = Worker::start(python)?;
        let n = w.open(&json, out, name)?;
        Ok((Self::Pyfurnace(w), n))
    }

    #[must_use]
    pub fn engine(&self) -> Engine {
        match self {
            Self::Native(_) => Engine::Native,
            Self::Pyfurnace(_) => Engine::Pyfurnace,
        }
    }

    /// Who makes the edits, for the panel and the report.
    #[must_use]
    pub fn line(&self) -> String {
        match self {
            Self::Native(_) => "edits by RNAtwine".into(),
            Self::Pyfurnace(w) => format!("edits by pyFuRNAce {}", w.pyfurnace),
        }
    }

    /// What nucleotide `nt` is, and what can change there.
    ///
    /// # Errors
    /// `nt` outside the design, or the pyFuRNAce worker failing.
    pub fn describe(&mut self, nt: usize) -> Result<Cell> {
        match self {
            Self::Pyfurnace(w) => w.describe(nt),
            Self::Native(e) => e.describe(nt),
        }
    }

    /// Add (`delta > 0`) or remove `delta.abs()` base pairs or linker nucleotides at `nt`,
    /// and rewrite the working copy. `bases` as for [`Worker::edit`].
    ///
    /// # Errors
    /// The first step refused, or the working copy not written.
    pub fn edit(&mut self, nt: usize, delta: i64, bases: Option<&str>) -> Result<Edited> {
        self.edit_as(nt, delta, bases, false)
    }

    /// [`Self::edit`], or with `unpaired` on a paired nucleotide, `delta` unpaired nucleotides
    /// inserted after it along its strand: a bulge in its helix
    /// ([`EditableDesign::edit_as`]). Only the native engine makes bulges.
    ///
    /// # Errors
    /// As [`Self::edit`]; a bulge asked of the pyFuRNAce engine.
    pub fn edit_as(
        &mut self,
        nt: usize,
        delta: i64,
        bases: Option<&str>,
        unpaired: bool,
    ) -> Result<Edited> {
        match self {
            Self::Pyfurnace(w) => {
                if unpaired && w.describe(nt)?.kind.as_deref() == Some("pair") {
                    bail!(
                        "the pyFuRNAce engine adds unpaired nucleotides only in linkers; \
                         switch Edits by to RNAtwine to put a bulge in a stem"
                    );
                }
                w.edit(nt, delta, bases)
            }
            Self::Native(e) => e.edit(nt, delta, bases, unpaired),
        }
    }

    /// Slide the loop or motif holding `nt` one pair along its helix, as one edit to undo
    /// ([`rnatwine_core::io::design_edit::EditableDesign::slide_loop`]): with `grow_first` the
    /// first flanking helix grows and the second shrinks (a kissing loop's own stem and its
    /// partner's; an internal motif's outer helix and inner one), else the other way.
    ///
    /// # Errors
    /// Not a loop or motif that slides, the bound reached, or the pyFuRNAce engine.
    pub fn slide(&mut self, nt: usize, grow_first: bool) -> Result<Edited> {
        match self {
            Self::Pyfurnace(_) => {
                bail!("the pyFuRNAce engine does not slide loops; switch Edits by to RNAtwine")
            }
            Self::Native(e) => e.slide(nt, grow_first),
        }
    }

    /// Undo the last edit request; `(nucleotides, edits left to undo)`.
    ///
    /// # Errors
    /// Nothing to undo.
    pub fn undo(&mut self) -> Result<(usize, usize)> {
        match self {
            Self::Pyfurnace(w) => w.undo(),
            Self::Native(e) => e.undo(),
        }
    }

    /// Write the design as it now is into `out` as `name`, with `<name>.edits.json`. A native
    /// save of a pyFuRNAce design also writes its `.json` when `pyfurnace` names a Python with
    /// pyFuRNAce: the edits log replayed through it (the numbering is the same), so the saved
    /// design opens in pyFuRNAce. Returns the nucleotide count and, for a native save, a note
    /// on the `.json`.
    ///
    /// # Errors
    /// When the files cannot be written.
    pub fn save(
        &mut self,
        out: &Path,
        name: &str,
        pyfurnace: Option<&Path>,
    ) -> Result<(usize, Option<String>)> {
        match self {
            Self::Pyfurnace(w) => Ok((w.save(out, name)?, None)),
            Self::Native(e) => e.save(out, name, pyfurnace),
        }
    }
}

impl NativeEditor {
    fn describe(&self, nt: usize) -> Result<Cell> {
        let site = self.design.describe(nt).map_err(|e| anyhow!("{e}"))?;
        let cell = self.design.cell(nt);
        let (row, col) = (cell.map(|c| c.0), cell.map(|c| c.1));
        let (kind, why, length, helix, what) = match &site.kind {
            SiteKind::Pair { helix_pairs, .. } => (
                Some("pair".to_string()),
                String::new(),
                Some(*helix_pairs),
                Some(Helix { from: None, to: None, pairs: *helix_pairs, ends_known: false }),
                "helix",
            ),
            SiteKind::Unpaired { run } => {
                (Some("nt".into()), String::new(), Some(*run), None, "linker")
            }
            SiteKind::Fixed(why) => (None, why.clone(), None, None, "fixed"),
        };
        let motif = self.design.motif(nt);
        Ok(Cell {
            nt,
            row,
            col,
            motif: cell.map_or(what, |c| c.2).to_string(),
            strand: site.strand,
            offset: 0,
            base: site.base.to_string(),
            kind,
            why,
            length,
            signed_length: None,
            helix,
            slide: motif.as_ref().ok().map(Slide::of),
            no_slide: motif.err().filter(|_| what != "helix").map(|e| e.0),
        })
    }

    fn slide(&mut self, nt: usize, grow_first: bool) -> Result<Edited> {
        let snapshot = (self.design.clone(), self.log.clone());
        let s = self.design.slide_loop(nt, grow_first).map_err(|e| anyhow!("{e}"))?;
        self.design.write(&self.out, &self.name)?;
        self.undo.push(snapshot);
        // Two ordinary edits, so a save replays them through pyFuRNAce.
        self.log.push(serde_json::json!({ "nt": s.added_at, "delta": 1, "bases": s.bases }));
        self.log.push(serde_json::json!({ "nt": s.removed_at, "delta": -1, "bases": null }));
        let (first, second) = (s.motif.flanks[0].pairs, s.motif.flanks[1].pairs);
        let (first_after, second_after) =
            if grow_first { (first + 1, second - 1) } else { (first - 1, second + 1) };
        let what = if s.motif.kind == MotifKind::KissingLoop { "loop" } else { "motif" };
        Ok(Edited {
            row: None,
            col: None,
            motif: s.motif.flank_name(0).into(),
            kind: "pair".into(),
            applied: 1,
            stopped: None,
            nt_after: s.map.get(nt).and_then(|&m| usize::try_from(m).ok()),
            map: s.map,
            length_before: first,
            length_after: Some(first_after),
            helix: None,
            n_nt: self.design.n_nt(),
            undo_depth: self.undo.len(),
            note: Some(format!(
                "{} {second} -> {second_after} bp: the {what} slid 1 bp",
                s.motif.flank_name(1)
            )),
        })
    }

    fn edit(
        &mut self,
        nt: usize,
        delta: i64,
        bases: Option<&str>,
        unpaired: bool,
    ) -> Result<Edited> {
        let before = self.describe(nt)?;
        let bulge = unpaired && before.kind.as_deref() == Some("pair");
        let snapshot = (self.design.clone(), self.log.clone());
        let o = self.design.edit_as(nt, delta, bases, unpaired).map_err(|e| anyhow!("{e}"))?;
        self.design.write(&self.out, &self.name)?;
        self.undo.push(snapshot);
        let step = if delta > 0 { 1 } else { -1 };
        let mut entry = serde_json::json!({
            "nt": nt,
            "delta": step * i64::try_from(o.applied).unwrap_or(i64::MAX),
            "bases": bases,
        });
        if bulge {
            // Replayed through pyFuRNAce as a one-nucleotide cell splitting the stem.
            entry["unit"] = serde_json::json!("nt");
        }
        self.log.push(entry);
        let helix = o.nt_after.and_then(|a| self.describe(a).ok()).and_then(|c| c.helix);
        Ok(Edited {
            row: before.row,
            col: before.col,
            motif: before.motif,
            kind: o.kind.to_string(),
            applied: o.applied,
            stopped: o.stopped,
            map: o.map,
            nt_after: o.nt_after,
            length_before: o.length_before,
            length_after: o.length_after,
            helix,
            n_nt: self.design.n_nt(),
            undo_depth: self.undo.len(),
            note: o.released.map(|l| {
                format!("{l} released: editing it turns its pairing on, so it is no longer caged")
            }),
        })
    }

    fn undo(&mut self) -> Result<(usize, usize)> {
        let (d, log) = self.undo.pop().context("nothing to undo")?;
        self.design = d;
        self.log = log;
        self.design.write(&self.out, &self.name)?;
        Ok((self.design.n_nt(), self.undo.len()))
    }

    fn save(
        &mut self,
        out: &Path,
        name: &str,
        pyfurnace: Option<&Path>,
    ) -> Result<(usize, Option<String>)> {
        self.design.write(out, name)?;
        let log = serde_json::json!({
            "source": self.source,
            "engine": "rnatwine",
            "rnatwine": env!("CARGO_PKG_VERSION"),
            "edits": self.log,
        });
        let log_path = out.join(format!("{name}.edits.json"));
        std::fs::write(&log_path, format!("{}\n", serde_json::to_string_pretty(&log)?))
            .with_context(|| format!("writing {}", log_path.display()))?;
        let json = self.source.with_extension("json");
        let note = if !self.design.has_cells() || !json.exists() {
            None
        } else if let Some(py) = pyfurnace {
            Some(match replay_json(py, &json, &log_path, out, name) {
                Ok(()) => format!("{name}.json written by pyFuRNAce from the edits log"),
                Err(e) => format!("no {name}.json: pyFuRNAce could not replay the edits ({e:#})"),
            })
        } else {
            Some(format!("no {name}.json: pyFuRNAce was not found to write one"))
        };
        Ok((self.design.n_nt(), note))
    }
}

/// One folder per replay, as [`crate::blueprint::write_request`] keeps one per build: two
/// replays of designs with the same name in one process (parallel tests, two app sessions)
/// must not share the script and result files, nor remove each other's folder on the way out.
/// Until 2026-10-17 the folder was named by process and design only, and the dev tests'
/// 6HBC_prog adjust tests, run in parallel, failed at random when one removed it under another.
fn replay_dir(name: &str) -> std::path::PathBuf {
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    std::env::temp_dir().join(format!(
        "rnatwine-replay-{}-{}-{name}",
        std::process::id(),
        CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    ))
}

/// The edits log `edits` replayed through pyFuRNAce on `json`, and only the `.json` of the
/// result kept, as `out/<name>.json`: the drawing stays RNAtwine's.
fn replay_json(python: &Path, json: &Path, edits: &Path, out: &Path, name: &str) -> Result<()> {
    let tmp = replay_dir(name);
    std::fs::create_dir_all(&tmp)?;
    let script = tmp.join("pyfurnace_edit.py");
    std::fs::write(&script, EDIT_SCRIPT)?;
    let r = std::process::Command::new(python)
        .arg(&script)
        .arg("apply")
        .arg(json)
        .arg(edits)
        .arg(&tmp)
        .arg("--name")
        .arg(name)
        .arg("--expect")
        .arg(out.join(format!("{name}.txt")))
        .output()
        .with_context(|| format!("running {}", python.display()))?;
    let done = if r.status.success() {
        std::fs::copy(tmp.join(format!("{name}.json")), out.join(format!("{name}.json")))
            .map(|_| ())
            .context("copying the replayed .json")
    } else {
        let err = String::from_utf8_lossy(&r.stderr);
        Err(anyhow!("{}", err.lines().last().unwrap_or("failed")))
    };
    let _ = std::fs::remove_dir_all(&tmp);
    done
}

/// The geometry an edited design's relax starts from, in the frame of `current`.
///
/// `current` is the design before the edit where it is now (relaxed, or mid-relax), `map`
/// takes its indices to the edited design's (-1: removed), and `drawn` is the edited design
/// as drawn. A nucleotide the edit keeps starts where it is; a new one is placed from
/// `drawn` by the rigid fit that takes its [`CARRY_NEIGHBOURS`] nearest kept neighbors in
/// `drawn` onto where they are now (by their mean shift when fewer than three are kept).
///
/// # Errors
/// When `map` does not describe `current`, sends two nucleotides to one index or past
/// `drawn`, or keeps none.
pub fn carry_positions(current: &Positions, map: &[i64], drawn: &Positions) -> Result<Positions> {
    if map.len() != current.len() {
        bail!(
            "the edit's index map covers {} nucleotides and the design has {}",
            map.len(),
            current.len()
        );
    }
    let n = drawn.len();
    let mut at: Vec<Option<Vec3>> = vec![None; n];
    for (i, &j) in map.iter().enumerate() {
        if j < 0 {
            continue;
        }
        let j = usize::try_from(j).map_err(|_| anyhow!("bad index {j}"))?;
        if j >= n {
            bail!("the edit's index map sends nucleotide {i} to {j}, past the edited design's {n}");
        }
        if at[j].replace(current.row(i)).is_some() {
            bail!("the edit's index map sends two nucleotides to {j}");
        }
    }
    let kept: Vec<usize> = (0..n).filter(|&j| at[j].is_some()).collect();
    if kept.is_empty() {
        bail!("the edit keeps no nucleotide to carry the shape by");
    }
    let mut out = Vec::with_capacity(n);
    for j in 0..n {
        if let Some(p) = at[j] {
            out.push(p);
            continue;
        }
        let d = drawn.row(j);
        let mut near: Vec<(f64, usize)> =
            kept.iter().map(|&k| (dist2(drawn.row(k), d), k)).collect();
        let m = CARRY_NEIGHBOURS.min(near.len());
        near.select_nth_unstable_by(m - 1, |a, b| a.0.total_cmp(&b.0));
        near.truncate(m);
        let src: Vec<Vec3> = near.iter().map(|&(_, k)| drawn.row(k)).collect();
        let dst: Vec<Vec3> = near.iter().map(|&(_, k)| at[k].unwrap_or(drawn.row(k))).collect();
        out.push(if m >= 3 {
            let (r, t) = rnatwine_core::linalg::rigid_align(&src, &dst);
            add(rnatwine_core::linalg::mat_vec(&r, d), t)
        } else {
            let mut s = [0.0; 3];
            for (a, b) in src.iter().zip(&dst) {
                for c in 0..3 {
                    s[c] += (b[c] - a[c]) / m as f64;
                }
            }
            add(d, s)
        });
    }
    Ok(Positions::from_rows(&out))
}

fn dist2(a: Vec3, b: Vec3) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

/// The rigid motion `x -> r x + t` taking `from[i]` onto `to[j]` over `pairs` `(i, j)`: what
/// a view must follow ([`crate::camera::Camera::follow`]) to stay still when the drawn scene is
/// rebuilt in another frame. `None` with fewer than three pairs.
#[must_use]
pub fn scene_motion(
    from: &[[f32; 3]],
    to: &[[f32; 3]],
    pairs: impl IntoIterator<Item = (usize, usize)>,
) -> Option<([[f32; 3]; 3], [f32; 3])> {
    let wide = |p: [f32; 3]| [f64::from(p[0]), f64::from(p[1]), f64::from(p[2])];
    let (src, dst): (Vec<Vec3>, Vec<Vec3>) = pairs
        .into_iter()
        .filter(|&(i, j)| i < from.len() && j < to.len())
        .map(|(i, j)| (wide(from[i]), wide(to[j])))
        .unzip();
    if src.len() < 3 {
        return None;
    }
    let (r, t) = rnatwine_core::linalg::rigid_align(&src, &dst);
    let narrow = |v: Vec3| [v[0] as f32, v[1] as f32, v[2] as f32];
    Some(([narrow(r[0]), narrow(r[1]), narrow(r[2])], narrow(t)))
}

/// [`carry_positions`] for an assembly: `copies` copies of one design laid out copy after
/// copy. `current` holds every copy at the old length; `map` and `drawn` are one copy's. Each
/// copy is carried on its own, so a new nucleotide follows its neighbors in its own copy.
///
/// # Errors
/// When `current` is not `copies` copies of `map`'s length, or a copy cannot be carried.
pub fn carry_copies(
    current: &Positions,
    map: &[i64],
    drawn: &Positions,
    copies: usize,
) -> Result<Positions> {
    let n_old = map.len();
    if copies == 0 || current.len() != copies * n_old {
        bail!(
            "{} positions are not {copies} copies of the {n_old} nucleotides the edit maps",
            current.len()
        );
    }
    if copies == 1 {
        return carry_positions(current, map, drawn);
    }
    let mut rows: Vec<Vec3> = Vec::with_capacity(copies * drawn.len());
    for k in 0..copies {
        let part: Vec<Vec3> = (0..n_old).map(|i| current.row(k * n_old + i)).collect();
        rows.extend(carry_positions(&Positions::from_rows(&part), map, drawn)?.rows());
    }
    Ok(Positions::from_rows(&rows))
}

/// One copy's `map` (old index to new, -1 removed) for `copies` copies laid out copy after
/// copy, the edited copy being `n_new` long.
#[must_use]
pub fn lift_map(map: &[i64], n_new: usize, copies: usize) -> Vec<i64> {
    let n_old = map.len();
    (0..copies * n_old)
        .map(|g| {
            let (k, i) = (g / n_old.max(1), g % n_old.max(1));
            if map[i] < 0 {
                -1
            } else {
                (k * n_new) as i64 + map[i]
            }
        })
        .collect()
}

/// A junction state (`pivots`, each naming four strand steps of one copy) renumbered across
/// an edit's `map` (old index to new, -1 removed). `None` when a step does not survive as a
/// step: a nucleotide of it removed, or the edit put one between them.
#[must_use]
pub fn renumber_pivots(pivots: &[JunctionPivot], map: &[i64]) -> Option<Vec<JunctionPivot>> {
    pivots
        .iter()
        .map(|p| {
            let mut steps = [0usize; 4];
            for (k, &s) in p.steps.iter().enumerate() {
                let (a, b) = (*map.get(s)?, *map.get(s + 1)?);
                if a < 0 || b != a + 1 {
                    return None;
                }
                steps[k] = usize::try_from(a).ok()?;
            }
            steps.sort_unstable();
            Some(JunctionPivot { steps, turn: p.turn })
        })
        .collect()
}

/// An edit waiting for the one with the worker: nucleotide, steps (+/-), bases, and whether
/// it adds unpaired nucleotides after a paired one (a bulge, [`Editor::edit_as`]).
pub type Queued = (usize, i64, Option<String>, bool);

/// Add a click to the edits waiting: one that repeats the last waiting change (same
/// nucleotide, bases and unit) adds to its steps, and a change that sums to zero goes.
pub fn queue_click(
    queue: &mut Vec<Queued>,
    nt: usize,
    delta: i64,
    bases: Option<String>,
    unpaired: bool,
) {
    match queue.last_mut() {
        Some(q) if q.0 == nt && q.2 == bases && q.3 == unpaired => q.1 += delta,
        _ => queue.push((nt, delta, bases, unpaired)),
    }
    queue.retain(|q| q.1 != 0);
}

/// The edits waiting, renumbered by an edit's `map` (old index -> new, -1 removed), and the
/// nucleotides of those whose nucleotide the edit removed.
#[must_use]
pub fn renumber_queue(queue: Vec<Queued>, map: &[i64]) -> (Vec<Queued>, Vec<usize>) {
    let (mut kept, mut dropped) = (Vec::new(), Vec::new());
    for (nt, delta, bases, unpaired) in queue {
        match map.get(nt).and_then(|&j| usize::try_from(j).ok()) {
            Some(j) => kept.push((j, delta, bases, unpaired)),
            None => dropped.push(nt),
        }
    }
    (kept, dropped)
}

/// The folder holding `files`' working copy: `<cache>/adjust/<key>/<name>/`, `cache` the
/// app's cache folder and `key` a 64-bit FNV-1a hash of the design's folder, so two designs
/// of one name in different folders never share a working copy. The working copy is scratch:
/// it is kept out of the design's folder, which then holds only what the user saved.
#[must_use]
pub fn work_dir(cache: &Path, files: &DesignFiles) -> PathBuf {
    let folder = files.dat.parent().unwrap_or_else(|| Path::new("."));
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in folder.to_string_lossy().bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    cache.join(WORK_DIR).join(format!("{h:016x}")).join(&files.name)
}

/// The design's pyFuRNAce `.json`, which Adjust edits.
///
/// # Errors
/// When the design has none (an imported structure, say).
pub fn design_json(files: &DesignFiles) -> Result<PathBuf> {
    let j = files.dat.with_extension("json");
    if !j.is_file() {
        bail!(
            "{} has no pyFuRNAce .json beside it ({}): only a pyFuRNAce design can be adjusted",
            files.name,
            j.display()
        );
    }
    Ok(j)
}

/// The working copy in `dir` as a design, with `origin`'s given roles and every loop's role in
/// force on `origin` written beside it ([`pin_roles`]). A length edit can move a loop's halves
/// apart in the drawing (the misfit goes into the loops), which under the default rule would
/// turn a loop drawn closed into one with no role; pinned, it keeps the role it had.
///
/// `origin`'s roles are pinned only when they read; a design whose roles do not read gets
/// its copied roles file, and the solve says what is wrong with it.
///
/// # Errors
/// When the working copy's files are missing, or the pinned roles cannot be written.
pub fn working_files(origin: &DesignFiles, dir: &Path) -> Result<DesignFiles> {
    copy_roles(origin, dir, &origin.name)?;
    let mut f = DesignFiles::discover(&dir.join(format!("{}.dat", origin.name)))?;
    f.roles.clone_from(&origin.roles);
    if let Ok(loops) = crate::session::loop_roles(origin) {
        pin_roles(&f, &loops, None)?;
    }
    Ok(f)
}

/// Write `files`' roles file with every loop of `loops` that has a role (not one an assembly
/// joins by default), and `set` on top when given: the roles the Edit step keeps through its
/// edits. Nothing is written when no loop has a role and none is set.
///
/// # Errors
/// When the file cannot be written.
pub fn pin_roles(
    files: &DesignFiles,
    loops: &[rnatwine_core::model::loop_roles::LoopInfo],
    set: Option<(&str, rnatwine_core::model::loop_roles::Role)>,
) -> Result<()> {
    use rnatwine_core::model::loop_roles::Source;
    let mut rows: Vec<(String, &'static str, f64)> = Vec::new();
    for l in loops {
        let role = match set {
            Some((k, r)) if k == l.key => r,
            _ if matches!(l.source, Source::Undecided | Source::Joined) => continue,
            _ => l.role,
        };
        rows.push((l.key.clone(), role.as_str(), l.drawn_nm));
    }
    if rows.is_empty() {
        return Ok(());
    }
    let mut s = format!(
        "# Kissing-loop roles for {}, written by RNAtwine's Edit step: every loop's role in\n\
         # force when editing began (and any given since), kept through length edits.\n\
         # close: the halves pair with each other on the tile. open: left free.\n\
         # join: a connector to another copy (free on a lone tile).\n[loops]\n",
        files.name
    );
    for (key, role, nm) in rows {
        s.push_str(&format!("{key:?} = \"{role}\"   # halves drawn {nm:.1} nm apart\n"));
    }
    let p = crate::session::roles_path(files);
    std::fs::write(&p, s).with_context(|| format!("writing {}", p.display()))?;
    Ok(())
}

/// Copy `origin`'s saved loop roles (`<name>.loops.toml`) into `dir` as `name`'s, if it has
/// any. Loop keys are the pseudoknot ids, which a length edit does not change.
///
/// # Errors
/// When the copy fails.
pub fn copy_roles(origin: &DesignFiles, dir: &Path, name: &str) -> Result<()> {
    let from = crate::session::roles_path(origin);
    if from.is_file() {
        std::fs::create_dir_all(dir)?;
        let to = dir.join(format!("{name}.loops.toml"));
        std::fs::copy(&from, &to).with_context(|| format!("copying {}", from.display()))?;
    }
    Ok(())
}

/// A name for the next save of `origin`: `<name>_adj1`, `_adj2`... the first whose folder
/// beside the design's folder does not exist.
#[must_use]
pub fn next_save_name(origin: &DesignFiles) -> String {
    (1..)
        .map(|k| format!("{}_adj{k}", origin.name))
        .find(|n| !save_dir(origin, n).exists())
        .unwrap_or_else(|| format!("{}_adj", origin.name))
}

/// Where a save named `name` goes: a folder of that name beside the design's folder.
#[must_use]
pub fn save_dir(origin: &DesignFiles, name: &str) -> PathBuf {
    let folder = origin.dat.parent().unwrap_or_else(|| Path::new("."));
    folder.parent().unwrap_or(folder).join(name)
}

/// Where a pyFuRNAce `.json` opened on its own is written as a design: a folder named after it
/// beside it, as an imported structure's is, so the `.json` picked is never rewritten.
#[must_use]
pub fn json_design_dir(json: &Path) -> PathBuf {
    let stem = json.file_stem().map_or_else(|| "design".into(), |s| s.to_string_lossy());
    json.parent().unwrap_or_else(|| Path::new(".")).join(stem.as_ref())
}

/// The design a pyFuRNAce `.json` opens as without converting it: its own export beside it
/// (`<stem>.dat` and `<stem>.txt`), else an earlier conversion in [`json_design_dir`], each
/// only when no older than the `.json`. `None`: it is to be converted ([`convert_json`]).
#[must_use]
pub fn json_export(json: &Path) -> Option<PathBuf> {
    let stem = json.file_stem()?.to_string_lossy().into_owned();
    let made = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    let written = made(json);
    [json.parent().unwrap_or_else(|| Path::new(".")).to_path_buf(), json_design_dir(json)]
        .into_iter()
        .map(|dir| (dir.join(format!("{stem}.dat")), dir.join(format!("{stem}.txt"))))
        .find(|(dat, txt)| {
            dat.is_file()
                && txt.is_file()
                && match (made(dat), written) {
                    (Some(d), Some(j)) => d >= j,
                    _ => true,
                }
        })
        .map(|(dat, _)| dat)
}

/// Write the pyFuRNAce design `json` as a design in [`json_design_dir`] (`.dat`, `.top`,
/// `.txt`, its `.json`, and `_forces.txt` where pyFuRNAce can), through pyFuRNAce under
/// `python`; returns the `.dat` written. A few seconds, most of it pyFuRNAce's import.
///
/// # Errors
/// When the worker cannot start, or pyFuRNAce cannot load or export the design.
pub fn convert_json(python: &Path, json: &Path) -> Result<PathBuf> {
    let dir = json_design_dir(json);
    let name = json
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .ok_or_else(|| anyhow!("{} has no name to give the design", json.display()))?;
    let mut w = Worker::start(python)?;
    w.open(json, &dir, &name)
        .with_context(|| format!("pyFuRNAce could not open {}", json.display()))?;
    let dat = dir.join(format!("{name}.dat"));
    if !dat.is_file() {
        bail!("pyFuRNAce wrote no {}", dat.display());
    }
    Ok(dat)
}

#[cfg(test)]
#[path = "tests/adjust.rs"]
mod tests;
