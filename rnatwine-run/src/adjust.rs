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
use rnatwine_core::model::junction_state::JunctionPivot;
use serde::Deserialize;

use crate::session::DesignFiles;

/// The edit worker the found Python runs (`serve`), or replays an edits file with (`apply`).
pub const EDIT_SCRIPT: &str = include_str!("../python/pyfurnace_edit.py");

/// Environment variable naming the Python to use, ahead of the ones searched for.
pub const PYTHON_ENV: &str = "RNATWINE_PYFURNACE_PYTHON";

/// The hidden folder, beside a design, that holds its working copy while it is adjusted. The
/// design browser does not scan hidden folders.
pub const WORK_DIR: &str = ".rnatwine-adjust";

/// Nearest kept neighbours a new nucleotide is placed by ([`carry_positions`]).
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
}

/// What a nucleotide is and what can change there.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Cell {
    /// The nucleotide, in exported order.
    pub nt: usize,
    /// Its pyFuRNAce cell.
    pub row: usize,
    pub col: usize,
    /// The cell's motif class (`Stem`, `Dovetail`, `Motif`, `KissingLoop180`...).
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
        match self.length {
            Some(n) if self.editable() => {
                format!("{} ({},{}), {n} {}", self.motif, self.row, self.col, self.unit())
            }
            _ => format!("{} ({},{})", self.motif, self.row, self.col),
        }
    }
}

/// What an edit did.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Edited {
    /// The edited cell.
    pub row: usize,
    pub col: usize,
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
}

impl Edited {
    /// E.g. `Stem (3,3) 11 -> 14 bp; helix 30 bp between crossovers (3,2) and (3,6)`.
    #[must_use]
    pub fn line(&self) -> String {
        let unit = if self.kind == "pair" { "bp" } else { "nt" };
        let after = self.length_after.map_or_else(|| "?".into(), |n| n.to_string());
        let mut s = format!(
            "{} ({},{}) {} -> {after} {unit}",
            self.motif, self.row, self.col, self.length_before
        );
        if let Some(h) = &self.helix {
            let end = |e: &Option<[usize; 2]>| {
                e.map_or_else(|| "the row's end".to_string(), |[r, c]| format!("({r},{c})"))
            };
            s.push_str(&format!(
                "; helix {} bp between {} and {}",
                h.pairs,
                end(&h.from),
                end(&h.to)
            ));
        }
        if let Some(why) = &self.stopped {
            s.push_str(&format!("; stopped after {} step(s): {why}", self.applied));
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

/// The geometry an edited design's relax starts from, in the frame of `current`.
///
/// `current` is the design before the edit where it is now (relaxed, or mid-relax), `map`
/// takes its indices to the edited design's (-1: removed), and `drawn` is the edited design
/// as drawn. A nucleotide the edit keeps starts where it is; a new one is placed from
/// `drawn` by the rigid fit that takes its [`CARRY_NEIGHBOURS`] nearest kept neighbours in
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

fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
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
/// copy is carried on its own, so a new nucleotide follows its neighbours in its own copy.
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

/// An edit waiting for the one with the worker: nucleotide, steps (+/-), bases.
pub type Queued = (usize, i64, Option<String>);

/// Add a click to the edits waiting: one that repeats the last waiting change (same
/// nucleotide and bases) adds to its steps, and a change that sums to zero goes.
pub fn queue_click(queue: &mut Vec<Queued>, nt: usize, delta: i64, bases: Option<String>) {
    match queue.last_mut() {
        Some(q) if q.0 == nt && q.2 == bases => q.1 += delta,
        _ => queue.push((nt, delta, bases)),
    }
    queue.retain(|q| q.1 != 0);
}

/// The edits waiting, renumbered by an edit's `map` (old index -> new, -1 removed), and the
/// nucleotides of those whose nucleotide the edit removed.
#[must_use]
pub fn renumber_queue(queue: Vec<Queued>, map: &[i64]) -> (Vec<Queued>, Vec<usize>) {
    let (mut kept, mut dropped) = (Vec::new(), Vec::new());
    for (nt, delta, bases) in queue {
        match map.get(nt).and_then(|&j| usize::try_from(j).ok()) {
            Some(j) => kept.push((j, delta, bases)),
            None => dropped.push(nt),
        }
    }
    (kept, dropped)
}

/// The folder holding `files`' working copy: `<design folder>/.rnatwine-adjust/<name>/`.
#[must_use]
pub fn work_dir(files: &DesignFiles) -> PathBuf {
    files.dat.parent().unwrap_or_else(|| Path::new(".")).join(WORK_DIR).join(&files.name)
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

/// The working copy in `dir` as a design, with `origin`'s loop roles, its saved roles file
/// copied beside it so the drawing's loop choices carry over.
///
/// # Errors
/// When the working copy's files are missing.
pub fn working_files(origin: &DesignFiles, dir: &Path) -> Result<DesignFiles> {
    copy_roles(origin, dir, &origin.name)?;
    let mut f = DesignFiles::discover(&dir.join(format!("{}.dat", origin.name)))?;
    f.roles.clone_from(&origin.roles);
    Ok(f)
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

#[cfg(test)]
#[path = "tests/adjust.rs"]
mod tests;
