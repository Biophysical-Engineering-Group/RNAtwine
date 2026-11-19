//! The Build step's From runs card: relaxed runs as blocks of one larger assembly, the joins
//! between the blocks, each block placed by the join fit, and the relax from that start.
//!
//! The blocks expand into one flat assembly built from the drawings, relaxed with the
//! junction-state search off (`rnatwine_run::blocks`); the runs give only the start. Placing
//! builds the case and runs on a worker. A block join's `a` end gives the forward half of its
//! loop and `b` the reverse half; a both-ways row is two joins.
//!
//! Long-form notes: docs/app.md, docs/assembly.md

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Component, Path, PathBuf};
use std::sync::mpsc::{Receiver, TryRecvError};

use egui::RichText;
use rnatwine_core::config::{Config, Flags};
use rnatwine_core::model::assembly::AssemblySpec;
use rnatwine_core::model::blocks::{BlockConfig, BlockEntry, BlockJoin, BlockSite};
use rnatwine_core::model::build::CaseInputs;
use rnatwine_core::model::loop_roles::Roles;
use rnatwine_run::blocks::{BlockRun, BlockStart};
use rnatwine_run::camera::Camera;
use rnatwine_run::knobs;
use rnatwine_run::loader::Loaded;
use rnatwine_run::runfile::RunFile;
use rnatwine_run::scene::Scene;
use rnatwine_run::session::SolveHandle;
use rnatwine_run::shown::Shown;

use super::{Representation, RnatwineApp, Step};
use crate::theme;

/// One run used as blocks: the run, how many blocks it stands for, and where it came from.
#[derive(Debug, Clone)]
pub(crate) struct Entry {
    /// `run #3` for a run of this session, else the file's name.
    pub(crate) label: String,
    /// The run's file; `None` for a run of this session not yet written.
    pub(crate) path: Option<PathBuf>,
    /// The history id of a run of this session; dropped with the session's runs.
    pub(crate) run_id: Option<usize>,
    pub(crate) run: RunFile,
    /// The pseudoknot keys of the run's design, or why they could not be read.
    pub(crate) keys: Result<Vec<String>, String>,
    /// Blocks this run stands for, numbered one after another; at least 1.
    pub(crate) count: usize,
}

impl Entry {
    fn new(label: String, path: Option<PathBuf>, run_id: Option<usize>, run: RunFile) -> Self {
        let keys = design_keys(&run);
        Self { label, path, run_id, run, keys, count: 1 }
    }

    /// Copies in the run's assembly.
    pub(crate) fn copies(&self) -> usize {
        self.run.assembly.as_ref().map_or(1, |a| a.copies.max(1))
    }
}

/// One row of the joins: `a`'s forward half pairs `b`'s reverse half; `both` adds the mirror
/// join, `b`'s forward half to `a`'s reverse half.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct JoinRow {
    pub(crate) a: BlockSite,
    pub(crate) b: BlockSite,
    pub(crate) both: bool,
}

/// A site of one copy of a block's run that a block join can take, and its free halves.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct OpenSite {
    pub(crate) copy: usize,
    pub(crate) site: String,
    /// No join inside the run takes the forward half (an `a` end).
    pub(crate) fwd: bool,
    /// No join inside the run takes the reverse half (a `b` end).
    pub(crate) rev: bool,
}

/// A finished placement: the start, the scene drawn at it, and what it was placed from.
pub(crate) struct Placed {
    pub(crate) start: BlockStart,
    /// Taken when the view shows it.
    scene: Option<Scene>,
    /// What it was placed from ([`RnatwineApp::blocks_sig`]); another setup's is stale.
    sig: String,
    seconds: f64,
}

/// What the placement worker returns.
type PlaceResult = Result<Placed, String>;

/// The card's state: the blocks, the joins, and the placement.
#[derive(Default)]
pub(crate) struct BlocksCard {
    pub(crate) entries: Vec<Entry>,
    pub(crate) rows: Vec<JoinRow>,
    /// The placement under way, and whether a relax follows it.
    placing: Option<(Receiver<PlaceResult>, bool)>,
    pub(crate) placed: Option<Placed>,
    /// Why the last placement or relax was refused, verbatim.
    pub(crate) error: Option<String>,
    /// What the running relax relaxes, for the status line; `None` for any other relax.
    pub(crate) relaxing: Option<String>,
}

impl BlocksCard {
    /// Whether a placement is being made.
    pub(crate) fn busy(&self) -> bool {
        self.placing.is_some()
    }

    /// Blocks in all.
    pub(crate) fn n_blocks(&self) -> usize {
        self.entries.iter().map(|e| e.count).sum()
    }

    /// Copies in all, every block's run's.
    pub(crate) fn n_copies(&self) -> usize {
        self.entries.iter().map(|e| e.count * e.copies()).sum()
    }

    /// The entry block `b` belongs to.
    fn entry_of(&self, b: usize) -> Option<&Entry> {
        let mut first = 0;
        self.entries.iter().find(|e| {
            first += e.count;
            b < first
        })
    }

    /// Every block's run, in block order. A run file named by several blocks is one entry with
    /// a count, so its coordinates are read once and cloned per block: the engine places each
    /// block from its own copy.
    pub(crate) fn block_runs(&self) -> Vec<BlockRun> {
        self.entries
            .iter()
            .flat_map(|e| {
                std::iter::repeat_n(
                    BlockRun { label: e.label.clone(), run: e.run.clone() },
                    e.count,
                )
            })
            .collect()
    }

    /// The blocks and joins as one comparable string. A run is named by its label, file and
    /// session id, not its coordinates: an entry's run never changes once added.
    pub(crate) fn setup_sig(&self) -> String {
        let e: Vec<_> =
            self.entries.iter().map(|e| (&e.label, &e.path, e.run_id, e.count)).collect();
        format!("{e:?}|{:?}", self.rows)
    }

    /// Set entry `k`'s count, dropping the rows that name a block it no longer has and moving
    /// the later blocks' numbers.
    pub(crate) fn set_count(&mut self, k: usize, count: usize) {
        let first: usize = self.entries[..k].iter().map(|e| e.count).sum();
        let old = self.entries[k].count;
        self.rows = renumber(&self.rows, first, old, count);
        self.entries[k].count = count;
    }

    /// Remove entry `k` with its blocks and the rows that name them.
    pub(crate) fn remove(&mut self, k: usize) {
        self.set_count(k, 0);
        self.entries.remove(k);
    }

    /// A placement belongs to the open design: dropped with it, as are the session's run ids.
    /// The entries stay (each holds its run), since blocks may be of another design; the
    /// history restarts its ids, so an id kept would name another run.
    pub(crate) fn forget_design(&mut self) {
        (self.placing, self.placed, self.error) = (None, None, None);
        for e in &mut self.entries {
            e.run_id = None;
        }
    }

    /// A new row from block 0 to block 1: both ways through one site when one is free at both
    /// ends, else one way through the first sites offered.
    pub(crate) fn new_row(&self) -> Option<JoinRow> {
        let other = usize::from(self.n_blocks() > 1);
        let blank = |block| BlockSite { block, copy: 0, site: String::new() };
        for both in [true, false] {
            let mut row = JoinRow { a: blank(0), b: blank(other), both };
            for (c, s) in self.offered(&self.rows, usize::MAX, &row, End::A) {
                row.a = BlockSite { block: 0, copy: c, site: s };
                let mut bs = self.offered(&self.rows, usize::MAX, &row, End::B).into_iter();
                let pick = if both { bs.find(|o| o.1 == row.a.site) } else { bs.next() };
                if let Some((c, s)) = pick {
                    row.b = BlockSite { block: other, copy: c, site: s };
                    return Some(row);
                }
            }
        }
        None
    }

    /// The `(copy, site)` choices for one end of row `k` (`usize::MAX`: a row not yet added):
    /// the end's block's open sites with the halves the row needs free, less the halves the
    /// other rows take.
    pub(crate) fn offered(
        &self,
        rows: &[JoinRow],
        k: usize,
        row: &JoinRow,
        end: End,
    ) -> Vec<(usize, String)> {
        let site = match end {
            End::A => &row.a,
            End::B => &row.b,
        };
        let Some(e) = self.entry_of(site.block) else { return Vec::new() };
        // A design that does not read offers nothing; the entry says why, and Place gives the
        // engine's refusal.
        let keys = e.keys.as_deref().unwrap_or_default();
        let spec = e.run.assembly.clone().unwrap_or_default();
        // The row's own halves are not taken from itself, so its current site stays on offer.
        let taken = taken_by_rows(rows, Some(k));
        // An `a` end gives its forward half, a `b` end its reverse half; both ways, both.
        let (own, mirror) = match end {
            End::A => (true, false),
            End::B => (false, true),
        };
        open_sites(&spec, keys)
            .into_iter()
            .filter(|s| {
                let free = |fwd: bool| {
                    (if fwd { s.fwd } else { s.rev })
                        && !taken.contains(&(site.block, s.copy, s.site.clone(), fwd))
                };
                free(own) && (!row.both || free(mirror))
            })
            .map(|s| (s.copy, s.site))
            .collect()
    }
}

/// One end of a join row.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum End {
    A,
    B,
}

/// One end of `r`.
fn end_mut(r: &mut JoinRow, end: End) -> &mut BlockSite {
    match end {
        End::A => &mut r.a,
        End::B => &mut r.b,
    }
}

/// The sites of `spec`'s copies a block join can take: each copy's every key in `keys`, with
/// the halves no join of `spec` takes; a site whose two halves are both taken is left out.
pub(crate) fn open_sites(spec: &AssemblySpec, keys: &[String]) -> Vec<OpenSite> {
    let mut out = Vec::new();
    for copy in 0..spec.copies.max(1) {
        for k in keys {
            let fwd = !spec.joins.iter().any(|j| j.a.copy == copy && &j.a.site == k);
            let rev = !spec.joins.iter().any(|j| j.b.copy == copy && &j.b.site == k);
            if fwd || rev {
                out.push(OpenSite { copy, site: k.clone(), fwd, rev });
            }
        }
    }
    out
}

/// The loop halves the rows take, row `except` aside: `(block, copy, site, forward)`.
pub(crate) fn taken_by_rows(
    rows: &[JoinRow],
    except: Option<usize>,
) -> BTreeSet<(usize, usize, String, bool)> {
    let mut out = BTreeSet::new();
    for (k, r) in rows.iter().enumerate() {
        if Some(k) == except {
            continue;
        }
        out.insert((r.a.block, r.a.copy, r.a.site.clone(), true));
        out.insert((r.b.block, r.b.copy, r.b.site.clone(), false));
        if r.both {
            out.insert((r.b.block, r.b.copy, r.b.site.clone(), true));
            out.insert((r.a.block, r.a.copy, r.a.site.clone(), false));
        }
    }
    out
}

/// The block joins the rows stand for, in row order; a both-ways row gives its join and then
/// the mirror. The order is the one a saved config lists; the engine sorts the joins, so it
/// changes nothing in the assembly built.
pub(crate) fn rows_to_joins(rows: &[JoinRow]) -> Vec<BlockJoin> {
    let mut out = Vec::new();
    for r in rows {
        out.push(BlockJoin { a: r.a.clone(), b: r.b.clone() });
        if r.both {
            out.push(BlockJoin { a: r.b.clone(), b: r.a.clone() });
        }
    }
    out
}

/// Rows for a join list: a join whose mirror (`a` and `b` swapped) comes later in the list
/// becomes one both-ways row; any other join is a one-way row.
pub(crate) fn joins_to_rows(joins: &[BlockJoin]) -> Vec<JoinRow> {
    let mut used = vec![false; joins.len()];
    let mut out = Vec::new();
    for (i, j) in joins.iter().enumerate() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mirror =
            (i + 1..joins.len()).find(|&m| !used[m] && joins[m].a == j.b && joins[m].b == j.a);
        if let Some(m) = mirror {
            used[m] = true;
        }
        out.push(JoinRow { a: j.a.clone(), b: j.b.clone(), both: mirror.is_some() });
    }
    out
}

/// `rows` once the blocks `first .. first + old` become `first .. first + new`: a row naming a
/// block beyond the new count is dropped, and blocks after the entry move by `new - old`.
pub(crate) fn renumber(rows: &[JoinRow], first: usize, old: usize, new: usize) -> Vec<JoinRow> {
    let gone = |b: usize| b >= first + new && b < first + old;
    // `b + new` first: `new - old` is negative when blocks are removed, and these are unsigned.
    let moved = |b: usize| if b >= first + old { b + new - old } else { b };
    rows.iter()
        .filter(|r| !gone(r.a.block) && !gone(r.b.block))
        .map(|r| {
            let mut r = r.clone();
            (r.a.block, r.b.block) = (moved(r.a.block), moved(r.b.block));
            r
        })
        .collect()
}

/// `path` written from the folder `dir`, through `..` where needed; `path` itself when the
/// two share no root. Both are taken as given: canonicalize first for paths on disk.
pub(crate) fn relative_to(path: &Path, dir: &Path) -> PathBuf {
    let p: Vec<Component> = path.components().collect();
    let d: Vec<Component> = dir.components().collect();
    let common = p.iter().zip(&d).take_while(|(x, y)| x == y).count();
    if common == 0 || !path.is_absolute() || !dir.is_absolute() {
        return path.to_path_buf();
    }
    let mut out = PathBuf::new();
    for _ in common..d.len() {
        out.push("..");
    }
    for c in &p[common..] {
        out.push(c.as_os_str());
    }
    out
}

/// The block config the card stands for, each run named from `dir` (the config's folder).
///
/// # Errors
/// An entry with no file: a run of this session not yet written.
pub(crate) fn to_config(
    entries: &[Entry],
    rows: &[JoinRow],
    dir: &Path,
) -> Result<BlockConfig, String> {
    let canon = |p: &Path| p.canonicalize().unwrap_or_else(|_| p.to_path_buf());
    let blocks = entries
        .iter()
        .map(|e| {
            let p = e.path.as_ref().ok_or_else(|| format!("{} has no run file", e.label))?;
            Ok(BlockEntry { run: relative_to(&canon(p), &canon(dir)), count: e.count })
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(BlockConfig { blocks, joins: rows_to_joins(rows) })
}

/// A TOML string, quoted and escaped.
fn quoted(s: &str) -> String {
    toml::Value::String(s.to_string()).to_string()
}

/// A block config as a run config's text: the flags that differ from the adopted set, the
/// blocks and block joins, and the loop roles.
pub(crate) fn config_toml(cfg: &BlockConfig, flags: &Flags, roles: Option<&Roles>) -> String {
    let base = Flags::adopted().to_toml_table();
    let changed: toml::Table =
        flags.to_toml_table().into_iter().filter(|(k, v)| base.get(k) != Some(v)).collect();
    let mut out = String::from(
        "# Saved runs as blocks of one assembly, written by RNAtwine (Build > From runs). Run\n\
         # paths are relative to this file. Flags not listed are the adopted set.\n\
         #   rnatwine relax <design> --config <this file>\n\n",
    );
    if !changed.is_empty() {
        let mut t = toml::Table::new();
        t.insert("flags".into(), toml::Value::Table(changed));
        out.push_str(&toml::to_string_pretty(&t).unwrap_or_default());
        out.push('\n');
    }
    // Written by hand rather than through `toml`, which renders each end as a sub-table: the
    // inline `{ block, copy, site }` form is the one docs/assembly.md shows and a reader edits.
    for b in &cfg.blocks {
        out.push_str(&format!("[[assembly.block]]\nrun = {}\n", quoted(&b.run.to_string_lossy())));
        if b.count != 1 {
            out.push_str(&format!("count = {}\n", b.count));
        }
        out.push('\n');
    }
    let end = |s: &BlockSite| {
        format!("{{ block = {}, copy = {}, site = {} }}", s.block, s.copy, quoted(&s.site))
    };
    for j in &cfg.joins {
        out.push_str(&format!("[[assembly.block_join]]\na = {}\nb = {}\n\n", end(&j.a), end(&j.b)));
    }
    if let Some(r) = roles.filter(|r| !r.is_empty()) {
        let mut t = toml::Table::new();
        t.insert(
            "loops".into(),
            toml::Value::Table(rnatwine_core::model::loop_roles::roles_to_toml(r)),
        );
        out.push_str(&toml::to_string_pretty(&t).unwrap_or_default());
    }
    out
}

/// The pseudoknot keys a block join can name on `run`'s design. Read on the UI thread when a
/// run is added: the design's three text files, not a build.
fn design_keys(run: &RunFile) -> Result<Vec<String>, String> {
    CaseInputs::read(&run.dat, &run.forces, &run.txt)
        .map(|i| rnatwine_core::model::blocks::site_keys(&i))
        .map_err(|e| format!("its design {} does not read: {e}", run.dat.display()))
}

/// The entries a block config names, each run file read once.
///
/// # Errors
/// A run file that does not read.
pub(crate) fn load_entries(cfg: &BlockConfig) -> Result<Vec<Entry>, String> {
    let mut read: BTreeMap<PathBuf, RunFile> = BTreeMap::new();
    let mut out = Vec::new();
    for b in &cfg.blocks {
        if !read.contains_key(&b.run) {
            let r = RunFile::load(&b.run)
                .map_err(|e| format!("block run {}: {e:#}", b.run.display()))?;
            read.insert(b.run.clone(), r);
        }
        let mut e =
            Entry::new(super::file_label(&b.run), Some(b.run.clone()), None, read[&b.run].clone());
        e.count = b.count;
        out.push(e);
    }
    Ok(out)
}

/// Whether two paths name one file: compared canonical where both resolve.
fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(x), Ok(y)) => x == y,
        _ => a == b,
    }
}

/// A run's four numbers in one line: energy, termination, hard clashes, and the loops formed
/// with the worst gap and twist error.
fn run_line(r: &RunFile) -> String {
    let s = &r.summary;
    let worst = |f: fn(&rnatwine_run::runfile::KlRow) -> f64| {
        s.kl_detail.iter().map(f).fold(0.0_f64, f64::max)
    };
    let kl = if s.kl_detail.is_empty() {
        format!("KL {}/{}", s.kl_formed.0, s.kl_formed.1)
    } else {
        format!(
            "KL {}/{} (worst gap {:.2} \u{c5}, twist {:.2}\u{b0})",
            s.kl_formed.0,
            s.kl_formed.1,
            worst(|k| k.gap_ang),
            worst(|k| k.twist_error_deg)
        )
    };
    format!(
        "{} \u{b7} E {:.3} \u{b7} {} \u{b7} {} hard clash(es) \u{b7} {kl}",
        r.design,
        s.energy,
        s.termination_label(),
        s.n_clashes_045
    )
}

impl RnatwineApp {
    /// What a placement depends on: the design, the flags, the loop roles, the reference, the
    /// blocks and the joins.
    pub(super) fn blocks_sig(&self) -> String {
        format!(
            "{:?}|{}|{:?}|{:?}|{}",
            self.files.as_ref().map(|f| &f.dat),
            knobs::to_config_toml(&self.flags),
            self.files.as_ref().map(|f| &f.roles),
            self.reference,
            self.blocks.setup_sig()
        )
    }

    /// The placement on hand, when it was placed from the setup as it stands.
    fn placed_now(&self) -> Option<&Placed> {
        self.blocks.placed.as_ref().filter(|p| p.sig == self.blocks_sig())
    }

    /// The Relax button's words for the blocks.
    pub(super) fn blocks_relax_label(&self) -> String {
        format!("Relax {} blocks, {} copies", self.blocks.n_blocks(), self.blocks.n_copies())
    }

    /// The assembly a relax of the blocks would build, once placed.
    pub(super) fn blocks_spec(&self) -> Option<AssemblySpec> {
        self.placed_now().map(|p| p.start.spec.clone())
    }

    /// Add a run of this session as one block.
    pub(crate) fn add_session_run(&mut self, id: usize) {
        let Some(run) = self.runs.records.get(id).cloned() else { return };
        let e = Entry::new(format!("run #{id}"), None, Some(id), run);
        self.blocks.entries.push(e);
    }

    /// Add a saved run as one block.
    pub(crate) fn add_run_file(&mut self, p: &Path) {
        match RunFile::load(p) {
            Ok(run) => {
                let e = Entry::new(super::file_label(p), Some(p.to_path_buf()), None, run);
                self.blocks.entries.push(e);
                self.blocks.error = None;
            }
            Err(e) => self.blocks.error = Some(format!("{}: {e:#}", p.display())),
        }
    }

    /// Adopt a config given as blocks: its runs read, its flags and loop roles taken, and the
    /// design of block 0 opened when no block is of the open design.
    pub(super) fn load_block_config(&mut self, c: Config, b: BlockConfig, p: &Path) {
        let entries = match load_entries(&b) {
            Ok(e) => e,
            Err(e) => {
                self.load_error = Some(e);
                return;
            }
        };
        let ours = |f: &rnatwine_run::session::DesignFiles| {
            entries.iter().any(|e| same_file(&e.run.dat, &f.dat))
        };
        let mut note = String::new();
        // Opened before the card is filled: opening a design resets the Build step's mode and
        // drops the card's placement, so the order matters.
        if !self.files.as_ref().is_some_and(ours) {
            let dat = entries[0].run.dat.clone();
            self.adopt(&dat);
            if !self.files.as_ref().is_some_and(|f| same_file(&f.dat, &dat)) {
                return;
            }
            note = format!("; opened {}, the design of block 0", entries[0].run.design);
        }
        // The config's flags and roles, whole, as the command line would relax it: a config
        // with no [loops] leaves the roles to the blocks' runs (`assemble_blocks`).
        self.flags = c.flags;
        self.flag_error = knobs::validate(&self.flags).err();
        if let Some(f) = self.files.as_mut() {
            f.roles = c.loops.filter(|r| !r.is_empty());
        }
        self.blocks.entries = entries;
        self.blocks.rows = joins_to_rows(&b.joins);
        (self.blocks.placed, self.blocks.placing, self.blocks.error) = (None, None, None);
        self.assemble_mode = crate::assemble::AssembleMode::Blocks;
        self.assemble_started = true;
        self.step = Step::Build;
        self.load_error = None;
        self.status = format!(
            "block config loaded from {}: {} block(s), {} block join(s){note}",
            p.display(),
            self.blocks.n_blocks(),
            b.joins.len()
        );
    }

    /// Write the card as a block config at `p`; a run of this session with no file is written
    /// beside it first. The runs written.
    ///
    /// # Errors
    /// When a file cannot be written.
    pub(crate) fn save_block_config_to(&mut self, p: &Path) -> Result<Vec<PathBuf>, String> {
        let dir = p.parent().unwrap_or_else(|| Path::new(".")).to_path_buf();
        let mut written = Vec::new();
        // The runs first, so the config never names a file that is not there; an existing file
        // is never replaced (`open::unused_path`).
        for k in 0..self.blocks.entries.len() {
            if self.blocks.entries[k].path.is_some() {
                continue;
            }
            let e = &self.blocks.entries[k];
            let name = rnatwine_run::open::run_file_name(&e.run.design, e.run_id.unwrap_or(k));
            let at = rnatwine_run::open::unused_path(&dir, &name, Path::exists);
            e.run.save(&at).map_err(|err| format!("{} not written: {err:#}", e.label))?;
            if let Some(id) = e.run_id {
                self.saved_runs.insert(id);
            }
            self.blocks.entries[k].path = Some(at.clone());
            written.push(at);
        }
        let cfg = to_config(&self.blocks.entries, &self.blocks.rows, &dir)?;
        let roles = self.files.as_ref().and_then(|f| f.roles.as_ref());
        std::fs::write(p, config_toml(&cfg, &self.flags, roles))
            .map_err(|e| format!("{} not written: {e}", p.display()))?;
        Ok(written)
    }

    /// Save the card as a setup of the open design: `<design>.setups/<name>.toml`.
    pub(super) fn save_blocks_setup(&mut self, name: &str) {
        let Some(f) = self.files.clone() else { return };
        let Some(stem) = rnatwine_run::setups::file_stem(name) else {
            self.load_error = Some(format!("setup name {name:?} has no letters or digits"));
            return;
        };
        let dir = rnatwine_run::setups::setups_dir(&f);
        if let Err(e) = std::fs::create_dir_all(&dir) {
            self.load_error = Some(format!("not saved: {}: {e}", dir.display()));
            return;
        }
        let p = dir.join(format!("{stem}.toml"));
        self.save_block_config_reporting(&p);
    }

    fn save_block_config_reporting(&mut self, p: &Path) {
        match self.save_block_config_to(p) {
            Ok(w) => {
                self.status = format!("block config saved: {}", p.display());
                if !w.is_empty() {
                    let names: Vec<String> = w.iter().map(|x| super::file_label(x)).collect();
                    self.status
                        .push_str(&format!("; run(s) written beside it: {}", names.join(", ")));
                }
                self.load_error = None;
            }
            Err(e) => self.load_error = Some(format!("not saved: {e}")),
        }
    }

    /// Place the blocks on a worker; `relax` starts the relax once they are placed.
    pub(crate) fn place_blocks(&mut self, relax: bool) {
        let Some(files) = self.files.clone() else { return };
        if self.blocks.placing.is_some() || self.job.is_some() {
            return;
        }
        if self.blocks.entries.is_empty() {
            self.blocks.error = Some("Add a run as a block first.".into());
            return;
        }
        if let Err(e) = knobs::validate(&self.flags) {
            self.blocks.error = Some(format!("the loaded settings are not valid ({e})"));
            return;
        }
        let runs = self.blocks.block_runs();
        let joins = rows_to_joins(&self.blocks.rows);
        // The signature is taken now, not when the result lands: a result placed from settings
        // that have since moved is refused in `poll_blocks`.
        let (flags, reference, sig) =
            (self.flags.clone(), self.reference.clone(), self.blocks_sig());
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let t0 = std::time::Instant::now();
            let r = (|| -> anyhow::Result<Placed> {
                let bs = rnatwine_run::blocks::assemble_blocks(
                    &files,
                    &flags,
                    reference.as_ref(),
                    &runs,
                    &joins,
                )?;
                // The scene is a second build of the case, under the flags and roles the relax
                // will use, so the view shows the model the relax starts on.
                let mut f = files.clone();
                f.roles.clone_from(&bs.roles);
                let (l, _) = rnatwine_run::loader::assembled_scene_at(
                    &f,
                    &bs.flags,
                    reference.as_ref(),
                    &bs.spec,
                    Some(&bs.start),
                )?;
                Ok(Placed {
                    start: bs,
                    scene: Some(l.scene),
                    sig,
                    seconds: t0.elapsed().as_secs_f64(),
                })
            })();
            // A closed channel: the design was closed meanwhile.
            let _ = tx.send(r.map_err(|e| format!("{e:#}")));
        });
        self.blocks.placing = Some((rx, relax));
        self.blocks.error = None;
        self.status = format!("placing {} blocks from runs...", self.blocks.n_blocks());
    }

    /// Relax the placed blocks; placed first when the placement is missing or stale.
    pub(super) fn start_blocks_relax(&mut self) {
        let Some(files) = self.files.clone() else { return };
        if self.job.is_some() {
            return;
        }
        // Relax pressed while placing: the relax follows the placement.
        if let Some((_, then)) = self.blocks.placing.as_mut() {
            *then = true;
            return;
        }
        let Some(p) = self.placed_now() else {
            self.place_blocks(true);
            return;
        };
        // The placement's flags (search off) and roles, not the live ones: the start was placed
        // on that model, and the signature check above holds the live ones equal to them.
        let bs = &p.start;
        let mut f = files;
        f.roles.clone_from(&bs.roles);
        let what =
            format!("relaxing {} blocks, {} copies from runs", bs.first_copy.len(), bs.spec.copies);
        let note = super::arm_note(&bs.flags);
        let job = SolveHandle::spawn_assembled_from(
            f,
            bs.flags.clone(),
            self.reference.clone(),
            Some(bs.spec.clone()),
            bs.start.clone(),
        );
        self.status = format!("{what}{note}...");
        self.blocks.relaxing = Some(what);
        self.load_error = None;
        self.job = Some(job);
    }

    /// Take a finished placement: shown in the view, and relaxed when that was asked. Waits
    /// for the drawing of a design just opened, so the drawing does not cover it.
    pub(super) fn poll_blocks(&mut self) {
        if self.job.is_none() {
            self.blocks.relaxing = None;
        }
        let Some((rx, _)) = &self.blocks.placing else { return };
        if self.drawing.is_some() {
            return;
        }
        let got = match rx.try_recv() {
            Ok(r) => r,
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => Err("the placement stopped".to_string()),
        };
        let relax = self.blocks.placing.take().is_some_and(|(_, r)| r);
        match got {
            Ok(mut p) if p.sig == self.blocks_sig() => {
                let (blocks, copies) = (p.start.first_copy.len(), p.start.spec.copies);
                if let Some(scene) = p.scene.take() {
                    self.show_placed(scene, blocks, copies);
                }
                self.status = format!(
                    "{blocks} blocks, {copies} copies placed from runs in {:.1} s",
                    p.seconds
                );
                self.blocks.placed = Some(p);
                // Through `start_relax`, so the wait is estimated and timed as any relax's.
                if relax {
                    self.start_relax();
                }
            }
            Ok(_) => {
                self.blocks.error = Some(
                    "The blocks, joins or settings changed while placing: Place again.".into(),
                );
            }
            Err(e) => {
                self.blocks.placed = None;
                self.blocks.error = Some(e);
                self.status = "the blocks were not placed".into();
            }
        }
    }

    /// Draw the placed blocks as the view's model.
    fn show_placed(&mut self, scene: Scene, blocks: usize, copies: usize) {
        self.camera = Camera::framing(&scene.bounds, 42_f32.to_radians());
        self.selection = None;
        self.loaded = Some(Loaded { scene, build_s: 0.0, solve_s: 0.0 });
        self.atoms.clear();
        self.highlight_kl = None;
        self.showing_start = false;
        if self.representation == Representation::Atomistic {
            self.representation = Representation::Coarse;
        }
        self.shown = Some(Shown::Placed { blocks, copies });
        self.draw_state.mark_dirty();
    }

    /// The From runs panel: the blocks, the joins between them, the config files, and the
    /// placement.
    pub(super) fn blocks_panel(&mut self, ui: &mut egui::Ui) {
        let Some(files) = self.files.clone() else {
            ui.label("No design loaded.");
            return;
        };
        let pal = theme::of(ui);
        // Closed while a relax or a placement runs, either of which belongs to the setup as it
        // was when it started.
        let busy = self.job.is_some() || self.blocks.busy();
        theme::section(ui, "Blocks");
        let mut drop = None;
        let mut count = None;
        let mut first = 0;
        for (k, e) in self.blocks.entries.iter().enumerate() {
            let last = first + e.count - 1;
            let blocks = if e.count == 1 {
                format!("block {first}")
            } else {
                format!("blocks {first}-{last}")
            };
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new(blocks).monospace().strong());
                let hover = e.path.as_ref().map_or_else(
                    || "A run of this session, not yet written to a file.".to_string(),
                    |p| p.display().to_string(),
                );
                ui.label(RichText::new(&e.label).strong()).on_hover_text(hover);
                ui.label(RichText::new(format!("{} copies", e.copies())).color(pal.text_dim));
                let mut n = e.count;
                if ui
                    .add_enabled(!busy, egui::DragValue::new(&mut n).range(1..=64).prefix("x "))
                    .on_hover_text("How many blocks this run stands for, numbered in order.")
                    .changed()
                {
                    count = Some((k, n));
                }
                if ui.add_enabled(!busy, egui::Button::new("\u{d7}").small()).clicked() {
                    drop = Some(k);
                }
            });
            ui.label(RichText::new(run_line(&e.run)).small().color(pal.text_dim));
            if let Err(why) = &e.keys {
                ui.colored_label(theme::alert(ui), RichText::new(why).small());
            }
            first = last + 1;
        }
        if let Some((k, n)) = count {
            self.blocks.set_count(k, n);
        }
        if let Some(k) = drop {
            self.blocks.remove(k);
        }
        ui.horizontal_wrapped(|ui| {
            let ids: Vec<(usize, String)> = self
                .history
                .entries()
                .iter()
                .filter_map(|h| {
                    let r = self.runs.records.get(h.id)?;
                    let copies = r.assembly.as_ref().map_or(1, |a| a.copies);
                    Some((
                        h.id,
                        format!(
                            "run #{} \u{b7} {} \u{b7} {copies} copies \u{b7} E {:.3}",
                            h.id, h.design, h.energy
                        ),
                    ))
                })
                .collect();
            let mut add = None;
            ui.add_enabled_ui(!busy && !ids.is_empty(), |ui| {
                egui::ComboBox::from_id_salt("block_session_run")
                    .selected_text(if ids.is_empty() {
                        "no runs this session"
                    } else {
                        "add a run of this session..."
                    })
                    .show_ui(ui, |ui| {
                        for (id, line) in &ids {
                            if ui.selectable_label(false, line).clicked() {
                                add = Some(*id);
                            }
                        }
                    });
            });
            if let Some(id) = add {
                self.add_session_run(id);
            }
            if ui
                .add_enabled(!busy, egui::Button::new("Add run file..."))
                .on_hover_text("A saved run (.rtrun) as a block.")
                .clicked()
            {
                if let Some(ps) =
                    rfd::FileDialog::new().add_filter("RNAtwine run", &["rtrun"]).pick_files()
                {
                    for p in ps {
                        self.add_run_file(&p);
                    }
                }
            }
        });
        // The engine relaxes the assembly as the open design and needs one block of it.
        let ours = self.blocks.entries.iter().any(|e| same_file(&e.run.dat, &files.dat));
        if !self.blocks.entries.is_empty() && !ours {
            let other = self.blocks.entries[0].run.clone();
            ui.colored_label(
                theme::warn(ui),
                format!(
                    "No block is of the open design ({}); the assembly is relaxed as one of its \
                     blocks' designs.",
                    files.name
                ),
            );
            // Opening a design resets the Build step to its start screen: come back to this card.
            if ui
                .add_enabled(!busy, egui::Button::new(format!("Open {}", other.design)))
                .on_hover_text(other.dat.display().to_string())
                .clicked()
            {
                self.adopt(&other.dat);
                self.assemble_mode = crate::assemble::AssembleMode::Blocks;
                self.assemble_started = true;
            }
        }

        theme::section(ui, "Joins between blocks");
        ui.label(
            RichText::new(
                "a gives the forward half of its loop, b the reverse half. Both ways adds b to a: \
                 two joins per interface.",
            )
            .small()
            .color(pal.text_dim),
        );
        self.join_rows(ui, busy);
        ui.horizontal_wrapped(|ui| {
            let next = self.blocks.new_row();
            if ui
                .add_enabled(!busy && next.is_some(), egui::Button::new("+ Join"))
                .on_disabled_hover_text("Add blocks with open sites first.")
                .clicked()
            {
                if let Some(r) = next {
                    self.blocks.rows.push(r);
                }
            }
            if ui
                .add_enabled(!busy, egui::Button::new("Load block config..."))
                .on_hover_text("A run config of blocks (.toml); its flags and loop roles too.")
                .clicked()
            {
                if let Some(p) = rfd::FileDialog::new().add_filter("TOML", &["toml"]).pick_file() {
                    self.load_config_from(&p);
                }
            }
            if ui
                .add_enabled(
                    !busy && !self.blocks.entries.is_empty(),
                    egui::Button::new("Save block config..."),
                )
                .on_hover_text(
                    "Write the blocks, joins, flags and loop roles as a config the command line \
                     relaxes. A run of this session is written beside it.",
                )
                .clicked()
            {
                let mut dlg = rfd::FileDialog::new()
                    .add_filter("TOML", &["toml"])
                    .set_file_name(format!("{}_blocks.toml", files.name));
                if let Some(d) = files.dat.parent().filter(|d| d.is_dir()) {
                    dlg = dlg.set_directory(d);
                }
                if let Some(p) = dlg.save_file() {
                    self.save_block_config_reporting(&p);
                }
            }
        });

        theme::section(ui, "Placement");
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(!busy && !self.blocks.entries.is_empty(), egui::Button::new("Place"))
                .on_hover_text(
                    "Fit each block rigidly at its joins and show where the relax would start.",
                )
                .clicked()
            {
                self.place_blocks(false);
            }
            if self.blocks.busy() {
                ui.spinner();
                ui.label("placing: building the assembly...");
            }
        });
        if let Some(e) = &self.blocks.error {
            ui.add(egui::Label::new(RichText::new(e).color(theme::alert(ui))).wrap());
        }
        let stale = self.blocks.placed.is_some() && self.placed_now().is_none();
        if let Some(p) = &self.blocks.placed {
            if stale {
                ui.colored_label(
                    theme::warn(ui),
                    "The blocks, joins or settings changed since this placement; Relax places \
                     them again.",
                );
            }
            ui.label(RichText::new(placement_summary(&p.start)).strong());
            egui::ScrollArea::vertical().id_salt("block_lines").max_height(240.0).show(ui, |ui| {
                for line in p.start.lines() {
                    ui.add(egui::Label::new(RichText::new(line).small()).wrap());
                }
            });
        }
    }

    /// The join rows, two lines each: the `a` end and both ways, then the `b` end; each end a
    /// block and one of its open sites.
    fn join_rows(&mut self, ui: &mut egui::Ui, busy: bool) {
        let n = self.blocks.n_blocks();
        // The rows are borrowed while drawn: an edit or a removal is applied after the loop,
        // at most one per frame.
        let mut edit: Option<(usize, JoinRow)> = None;
        let mut drop = None;
        for (k, row) in self.blocks.rows.iter().enumerate() {
            ui.add_enabled_ui(!busy, |ui| {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("a").monospace().strong());
                    if let Some(r) = self.end_picker(ui, k, row, End::A, n) {
                        edit = Some((k, r));
                    }
                    if row.a.site == row.b.site || row.both {
                        let mut both = row.both;
                        if ui
                            .checkbox(&mut both, "both ways")
                            .on_hover_text(
                                "Also join b's forward half to a's reverse half: a site that \
                                 pairs with itself joins both ways, two joins per interface.",
                            )
                            .changed()
                        {
                            edit = Some((k, JoinRow { both, ..row.clone() }));
                        }
                    }
                });
                ui.horizontal(|ui| {
                    ui.label(RichText::new("b").monospace().strong());
                    if let Some(r) = self.end_picker(ui, k, row, End::B, n) {
                        edit = Some((k, r));
                    }
                    if ui.small_button("\u{d7}").on_hover_text("Remove this join.").clicked() {
                        drop = Some(k);
                    }
                });
            });
            ui.add_space(4.0);
        }
        if let Some((k, r)) = edit {
            self.blocks.rows[k] = r;
        }
        if let Some(k) = drop {
            self.blocks.rows.remove(k);
        }
        if self.blocks.rows.is_empty() && n > 1 {
            ui.label(RichText::new("No joins yet: every block must be joined in.").small());
        }
    }

    /// One end of row `k`: its block, then one of that block's offered sites. The row as
    /// edited, when either moved; a new block takes the same site when it offers it.
    fn end_picker(
        &self,
        ui: &mut egui::Ui,
        k: usize,
        row: &JoinRow,
        end: End,
        n: usize,
    ) -> Option<JoinRow> {
        let mut out = None;
        let site = match end {
            End::A => &row.a,
            End::B => &row.b,
        };
        // A new block keeps the site when it offers it, else takes its first open one.
        let mut block = site.block;
        egui::ComboBox::from_id_salt(("block_row", k, end))
            .width(48.0)
            .selected_text(format!("block {block}"))
            .show_ui(ui, |ui| {
                for b in 0..n {
                    ui.selectable_value(&mut block, b, format!("block {b}"));
                }
            });
        if block != site.block {
            let mut r = row.clone();
            end_mut(&mut r, end).block = block;
            let offer = self.blocks.offered(&self.blocks.rows, k, &r, end);
            let pick = offer
                .iter()
                .find(|o| o.1 == site.site)
                .or(offer.first())
                .cloned()
                .unwrap_or((0, site.site.clone()));
            let e = end_mut(&mut r, end);
            (e.copy, e.site) = pick;
            out = Some(r);
        }
        let offer = self.blocks.offered(&self.blocks.rows, k, row, end);
        egui::ComboBox::from_id_salt(("site_row", k, end))
            .width(118.0)
            .selected_text(format!("copy {} \u{b7} site {}", site.copy, site.site))
            .show_ui(ui, |ui| {
                for (c, s) in &offer {
                    let on = *c == site.copy && *s == site.site;
                    if ui.selectable_label(on, format!("copy {c} \u{b7} site {s}")).clicked() && !on
                    {
                        let mut r = row.clone();
                        let e = end_mut(&mut r, end);
                        (e.copy, e.site) = (*c, s.clone());
                        // Both ways pairs one site with itself; two sites stay one way.
                        r.both &= r.a.site == r.b.site;
                        out = Some(r);
                    }
                }
            });
        out
    }
}

/// One line over the placement report: the worst block fit, the worst join, the overlap.
pub(crate) fn placement_summary(bs: &BlockStart) -> String {
    let fit = bs
        .placement
        .fits
        .iter()
        .filter(|f| f.from.is_some())
        .max_by(|a, b| a.fit_nm.total_cmp(&b.fit_nm));
    let join = bs.placement.joins.iter().max_by(|a, b| a.rmsd_nm.total_cmp(&b.rmsd_nm));
    let overlap: usize = bs.overlap.iter().map(|(_, n)| n).sum();
    let mut out = format!("{} blocks, {} copies placed", bs.first_copy.len(), bs.spec.copies);
    if let Some(f) = fit {
        out.push_str(&format!("; worst block fit {:.2} nm RMS (block {})", f.fit_nm, f.block));
    }
    if let Some(j) = join {
        out.push_str(&format!("; worst join {:.2} nm from its slot ({})", j.rmsd_nm, j.key));
    }
    out.push_str(&format!("; {overlap} start-overlap pair(s)"));
    out
}

#[cfg(test)]
#[path = "../tests/app_blocks_card.rs"]
mod tests;
