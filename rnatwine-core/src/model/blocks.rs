//! Assemblies made of relaxed assemblies: blocks expanded into one join list, and each block
//! placed rigidly where the join fit seats it against the blocks placed before it.
//!
//! A block is a relaxed run, read by the caller: its `[assembly]` (copies, joins, kept junction
//! state, per-copy tables) and its relaxed coordinates, nm. The expanded assembly is built from
//! the drawings as any assembly is; the blocks supply only where its solve starts. Nothing here
//! reads a file.
//!
//! Long-form notes: docs/assembly.md

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use crate::error::{Error, Result};
use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::Mat3;
use crate::model::assembly::{
    apply, place_copies, slot, AssemblySpec, CopyEntry, CopyLayout, Join, JoinGeom, JoinSite,
};

/// One `[[assembly.block]]` table: a saved run, used `count` times in a row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlockEntry {
    /// The run file; relative to the config's folder when read from a file.
    pub run: PathBuf,
    /// How many blocks this entry stands for, numbered one after another; at least 1.
    pub count: usize,
}

/// One end of a join between blocks.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlockSite {
    /// Block index, counting every `count` (`0 .. blocks`).
    pub block: usize,
    /// Copy index within that block's run.
    pub copy: usize,
    /// The copy's design's pseudoknot key.
    pub site: String,
}

/// One `[[assembly.block_join]]`: `a` supplies the forward half, `b` the reverse half, as for
/// `[[assembly.join]]`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlockJoin {
    pub a: BlockSite,
    pub b: BlockSite,
}

/// An `[assembly]` block given as blocks: the runs and the joins between them.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct BlockConfig {
    /// The `[[assembly.block]]` entries, in order.
    pub blocks: Vec<BlockEntry>,
    /// The `[[assembly.block_join]]` entries, as declared.
    pub joins: Vec<BlockJoin>,
}

/// Whether an `[assembly]` table is given as blocks.
#[must_use]
pub fn is_block_table(t: &toml::Table) -> bool {
    t.contains_key("block") || t.contains_key("block_join")
}

impl BlockConfig {
    /// Parse an `[assembly]` table given as blocks.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for a key of the flat assembly beside the blocks, an unknown
    /// key, no block, a `count` below 1, or a join that is not two `{ block, copy, site }` ends.
    pub fn from_toml(t: &toml::Table) -> Result<Self> {
        for k in t.keys() {
            if k != "block" && k != "block_join" {
                return Err(Error::Inconsistent(format!(
                    "[assembly] builds its copies from blocks ([[assembly.block]]), so it takes \
                     no {k:?}: the assembly is the blocks' own copies and joins plus the block \
                     joins; give either blocks or a flat [assembly], not both"
                )));
            }
        }
        let list = |key: &str| -> Result<Vec<&toml::Table>> {
            let Some(v) = t.get(key) else { return Ok(Vec::new()) };
            let arr = v.as_array().ok_or_else(|| {
                Error::Inconsistent(format!("assembly.{key} must be a list of [[assembly.{key}]]"))
            })?;
            arr.iter()
                .enumerate()
                .map(|(n, v)| {
                    v.as_table().ok_or_else(|| {
                        Error::Inconsistent(format!("assembly.{key}[{n}] is not a table"))
                    })
                })
                .collect()
        };
        let mut blocks = Vec::new();
        for (n, bt) in list("block")?.into_iter().enumerate() {
            for k in bt.keys() {
                if k != "run" && k != "count" {
                    return Err(Error::Inconsistent(format!(
                        "unknown key {k:?} in assembly.block[{n}]; expected run and count"
                    )));
                }
            }
            let run = bt.get("run").and_then(toml::Value::as_str).ok_or_else(|| {
                Error::Inconsistent(format!(
                    "assembly.block[{n}].run must be the path of a saved run (.rtrun)"
                ))
            })?;
            let count = match bt.get("count") {
                None => 1,
                Some(c) => c
                    .as_integer()
                    .and_then(|c| usize::try_from(c).ok())
                    .filter(|&c| c >= 1)
                    .ok_or_else(|| {
                        Error::Inconsistent(format!(
                            "assembly.block[{n}].count must be a whole number of at least 1"
                        ))
                    })?,
            };
            blocks.push(BlockEntry { run: PathBuf::from(run), count });
        }
        if blocks.is_empty() {
            return Err(Error::Inconsistent(
                "[[assembly.block_join]] with no [[assembly.block]]: name the runs the blocks \
                 are"
                .into(),
            ));
        }
        let mut joins = Vec::new();
        for (n, jt) in list("block_join")?.into_iter().enumerate() {
            for k in jt.keys() {
                if k != "a" && k != "b" {
                    return Err(Error::Inconsistent(format!(
                        "unknown key {k:?} in assembly.block_join[{n}]; expected a and b"
                    )));
                }
            }
            joins.push(BlockJoin { a: block_end(jt, "a", n)?, b: block_end(jt, "b", n)? });
        }
        Ok(Self { blocks, joins })
    }

    /// Render back as an `[assembly]` table.
    #[must_use]
    pub fn to_toml_table(&self) -> toml::Table {
        let mut t = toml::Table::new();
        let blocks = self
            .blocks
            .iter()
            .map(|b| {
                let mut bt = toml::Table::new();
                bt.insert("run".into(), toml::Value::String(b.run.display().to_string()));
                if b.count != 1 {
                    bt.insert("count".into(), toml::Value::Integer(b.count as i64));
                }
                toml::Value::Table(bt)
            })
            .collect();
        t.insert("block".into(), toml::Value::Array(blocks));
        let site = |s: &BlockSite| {
            let mut st = toml::Table::new();
            st.insert("block".into(), toml::Value::Integer(s.block as i64));
            st.insert("copy".into(), toml::Value::Integer(s.copy as i64));
            st.insert("site".into(), toml::Value::String(s.site.clone()));
            toml::Value::Table(st)
        };
        if !self.joins.is_empty() {
            let joins = self
                .joins
                .iter()
                .map(|j| {
                    let mut jt = toml::Table::new();
                    jt.insert("a".into(), site(&j.a));
                    jt.insert("b".into(), site(&j.b));
                    toml::Value::Table(jt)
                })
                .collect();
            t.insert("block_join".into(), toml::Value::Array(joins));
        }
        t
    }

    /// Each relative `run` path joined onto `dir` (a config file's folder).
    pub fn resolve_runs(&mut self, dir: &Path) {
        for b in &mut self.blocks {
            if b.run.is_relative() {
                b.run = dir.join(&b.run);
            }
        }
    }

    /// The run of every block, by block index: each entry repeated `count` times.
    #[must_use]
    pub fn runs(&self) -> Vec<&Path> {
        self.blocks.iter().flat_map(|b| std::iter::repeat_n(b.run.as_path(), b.count)).collect()
    }
}

fn block_end(jt: &toml::Table, which: &str, n: usize) -> Result<BlockSite> {
    let v = jt.get(which).and_then(toml::Value::as_table).ok_or_else(|| {
        Error::Inconsistent(format!("assembly.block_join[{n}].{which} is missing"))
    })?;
    for k in v.keys() {
        if k != "block" && k != "copy" && k != "site" {
            return Err(Error::Inconsistent(format!(
                "unknown key {k:?} in assembly.block_join[{n}].{which}; expected block, copy \
                 and site"
            )));
        }
    }
    let whole = |key: &str| {
        v.get(key)
            .and_then(toml::Value::as_integer)
            .and_then(|x| usize::try_from(x).ok())
            .ok_or_else(|| {
                Error::Inconsistent(format!(
                    "assembly.block_join[{n}].{which}.{key} must be a whole number"
                ))
            })
    };
    let site = v.get("site").and_then(toml::Value::as_str).ok_or_else(|| {
        Error::Inconsistent(format!(
            "assembly.block_join[{n}].{which}.site must be a pseudoknot key, as a string"
        ))
    })?;
    Ok(BlockSite { block: whole("block")?, copy: whole("copy")?, site: site.to_string() })
}

// ─── expansion ──────────────────────────────────────────────────────────────

/// What the expansion reads of one block's run.
#[derive(Debug, Clone, PartialEq)]
pub struct Block {
    /// How a message names the block (its run file, or the app's name for the run).
    pub label: String,
    /// The run's `[assembly]`, its pivots the junction state it kept; one copy and no joins
    /// for a run of a lone tile.
    pub assembly: AssemblySpec,
    /// The run's design when it is not the expanded run's own (any of its files); `None` when
    /// it is.
    pub design: Option<PathBuf>,
    /// The pseudoknot keys the block's design declares, half-declared sites included; empty
    /// leaves a block join's site to the build's check.
    pub sites: Vec<String>,
}

/// One assembly expanded from blocks.
#[derive(Debug, Clone, PartialEq)]
pub struct Expanded {
    /// The flat assembly: every block's copies one block after another, every block's own
    /// joins and the block joins, the blocks' junction state, and the copies' designs.
    pub spec: AssemblySpec,
    /// Each block's first copy in `spec`.
    pub first_copy: Vec<usize>,
}

/// Expand blocks and the joins between them into one assembly.
///
/// Block `b`'s copy `k` becomes copy `first_copy[b] + k`. A block of another design than the
/// run's gives each of its copies an `[[assembly.copy]] design`. Junction pivots name the
/// nucleotides of one tile and every copy of a design is built in one state, so the blocks of
/// the run's design must have kept the same pivots, which the assembly takes unchanged.
///
/// # Errors
/// [`Error::Inconsistent`] for no block; a block join naming a block, copy or site the block
/// does not have, joining a block to itself, or taking a loop half a join already takes (inside
/// the block or another block join); blocks not all joined into one assembly; blocks of the
/// run's design in different junction states, or a block of another design in a pivoted one;
/// no block of the run's design; or what [`AssemblySpec::check`] refuses.
pub fn expand(blocks: &[Block], joins: &[BlockJoin]) -> Result<Expanded> {
    if blocks.is_empty() {
        return Err(Error::Inconsistent("an assembly of blocks needs at least one block".into()));
    }
    let mut first_copy = Vec::with_capacity(blocks.len());
    let mut copies = 0usize;
    for b in blocks {
        first_copy.push(copies);
        copies += b.assembly.copies;
    }
    let name = |b: usize| format!("block {b} ({})", blocks[b].label);
    // Every loop half a join takes, and what takes it: a block's own joins first.
    let mut taken: BTreeMap<(usize, usize, &str, bool), String> = BTreeMap::new();
    for (b, bl) in blocks.iter().enumerate() {
        for j in &bl.assembly.joins {
            let own = format!("a join inside {} (its run's)", name(b));
            taken.insert((b, j.a.copy, j.a.site.as_str(), true), own.clone());
            taken.insert((b, j.b.copy, j.b.site.as_str(), false), own);
        }
    }
    for (n, j) in joins.iter().enumerate() {
        for (e, end) in [(&j.a, "a"), (&j.b, "b")] {
            if e.block >= blocks.len() {
                return Err(Error::Inconsistent(format!(
                    "assembly.block_join[{n}].{end} names block {} but the config gives {} \
                     block(s) (0 .. {})",
                    e.block,
                    blocks.len(),
                    blocks.len() - 1
                )));
            }
            let bl = &blocks[e.block];
            if e.copy >= bl.assembly.copies {
                return Err(Error::Inconsistent(format!(
                    "assembly.block_join[{n}].{end} names copy {} of {}, which has {} copy/copies \
                     (0 .. {})",
                    e.copy,
                    name(e.block),
                    bl.assembly.copies,
                    bl.assembly.copies - 1
                )));
            }
            if !bl.sites.is_empty() && !bl.sites.contains(&e.site) {
                return Err(Error::Inconsistent(format!(
                    "assembly.block_join[{n}].{end} names site {:?}, which the design of {} does \
                     not declare; it declares {:?}",
                    e.site,
                    name(e.block),
                    bl.sites
                )));
            }
        }
        if j.a.block == j.b.block {
            return Err(Error::Inconsistent(format!(
                "assembly.block_join[{n}] joins {} to itself; a block's own joins are its run's, \
                 and a block join places one block against another",
                name(j.a.block)
            )));
        }
        for (e, fwd) in [(&j.a, true), (&j.b, false)] {
            let what = format!("assembly.block_join[{n}]");
            if let Some(by) = taken.insert((e.block, e.copy, e.site.as_str(), fwd), what) {
                return Err(Error::Inconsistent(format!(
                    "assembly.block_join[{n}] takes the {} half of copy {} site {:?} of {}, \
                     which {by} already takes; a loop half has one partner",
                    if fwd { "forward" } else { "reverse" },
                    e.copy,
                    e.site,
                    name(e.block)
                )));
            }
        }
    }
    // One assembly: every block reached from block 0 through the block joins.
    let mut reached = vec![false; blocks.len()];
    reached[0] = true;
    let mut grew = true;
    while grew {
        grew = false;
        for j in joins {
            if reached[j.a.block] != reached[j.b.block] {
                reached[j.a.block] = true;
                reached[j.b.block] = true;
                grew = true;
            }
        }
    }
    let apart: Vec<usize> = (0..blocks.len()).filter(|&b| !reached[b]).collect();
    if !apart.is_empty() {
        return Err(Error::Inconsistent(format!(
            "block(s) {apart:?} are joined to nothing that reaches block 0; every block must be \
             joined into the one assembly ([[assembly.block_join]])"
        )));
    }
    // The junction state: one per design, carried by the run's design's blocks.
    let own: Vec<usize> = (0..blocks.len()).filter(|&b| blocks[b].design.is_none()).collect();
    let Some(&b0) = own.first() else {
        return Err(Error::Inconsistent(
            "no block is of the run's design; give the run the design of one of the blocks".into(),
        ));
    };
    let state = |b: usize| {
        let mut p = blocks[b].assembly.pivots.clone();
        p.sort_by_key(|x| (x.steps, x.turn));
        p
    };
    for &b in &own[1..] {
        if state(b) != state(b0) {
            return Err(Error::Inconsistent(format!(
                "{} and {} kept different junction states of the run's design ({} and {} \
                 pivot(s)); every copy of one design is built in one state, so relax the blocks \
                 in the same state",
                name(b0),
                name(b),
                blocks[b0].assembly.pivots.len(),
                blocks[b].assembly.pivots.len()
            )));
        }
    }
    if let Some(b) = (0..blocks.len())
        .find(|&b| blocks[b].design.is_some() && !blocks[b].assembly.pivots.is_empty())
    {
        return Err(Error::Inconsistent(format!(
            "{} kept a pivoted junction state of its own design, and a copy cut from a design \
             other than the run's is built as drawn; relax it in the drawn state, or give the \
             run its design",
            name(b)
        )));
    }
    let mut flat_joins = Vec::new();
    let mut per_copy = Vec::new();
    for (b, bl) in blocks.iter().enumerate() {
        let f = first_copy[b];
        let at = |s: &JoinSite| JoinSite { copy: s.copy + f, site: s.site.clone() };
        flat_joins.extend(bl.assembly.joins.iter().map(|j| Join { a: at(&j.a), b: at(&j.b) }));
        for k in 0..bl.assembly.copies {
            let own_entry = bl.assembly.per_copy.iter().find(|e| e.copy == k);
            let design = own_entry.and_then(|e| e.design.clone()).or_else(|| bl.design.clone());
            let sequence = own_entry.and_then(|e| e.sequence.clone());
            if design.is_some() || sequence.is_some() {
                per_copy.push(CopyEntry { copy: f + k, sequence, design });
            }
        }
    }
    let at = |s: &BlockSite| JoinSite { copy: first_copy[s.block] + s.copy, site: s.site.clone() };
    flat_joins.extend(joins.iter().map(|j| Join { a: at(&j.a), b: at(&j.b) }));
    let mut spec = AssemblySpec {
        copies,
        joins: flat_joins,
        lattice: None,
        pivots: blocks[b0].assembly.pivots.clone(),
        per_copy,
    };
    spec.check().map_err(|e| Error::Inconsistent(format!("the assembly the blocks make: {e}")))?;
    spec.sort_joins();
    Ok(Expanded { spec, first_copy })
}

// ─── placement ──────────────────────────────────────────────────────────────

/// How one block was placed.
#[derive(Debug, Clone, PartialEq)]
pub struct BlockFit {
    pub block: usize,
    /// The placed block the walk reached it from; `None` for block 0, kept where it lies.
    pub from: Option<usize>,
    /// The block joins its fit used: every one to a block placed before it.
    pub joins: Vec<String>,
    /// RMS of its receiving halves from the motif's slots after the fit, nm.
    pub fit_nm: f64,
    /// Turn of its pose relative to `from`'s, degrees.
    pub turn_deg: f64,
    /// Rise of that motion along its own axis, nm.
    pub rise_nm: f64,
}

/// One block join at the placed start.
#[derive(Debug, Clone, PartialEq)]
pub struct JoinResidual {
    /// The join's key in the assembly (`site#copy->site#copy`).
    pub key: String,
    /// The blocks holding the forward and the reverse half.
    pub blocks: (usize, usize),
    /// RMS of the reverse half from where the motif seats it on the forward half, nm.
    pub rmsd_nm: f64,
    /// Mean and worst separation of the join's pairs, nm.
    pub mean_rung_nm: f64,
    pub worst_rung_nm: f64,
    /// What the motif rests a pair at, nm.
    pub target_rung_nm: f64,
}

/// Where the blocks start.
#[derive(Debug, Clone, PartialEq)]
pub struct BlockPlacement {
    /// Each block's rigid motion from its run's frame, nm.
    pub poses: Vec<(Mat3, Vec3)>,
    /// Each block's fit, in placement order.
    pub fits: Vec<BlockFit>,
    /// Every block join, in the joins' canonical order.
    pub joins: Vec<JoinResidual>,
    /// Every copy at its placed block's coordinates, nm, in the assembly's copy order.
    pub start_nm: Positions,
}

impl BlockPlacement {
    /// The report's lines: each block's fit, then each block join's residual.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut out = Vec::new();
        for f in &self.fits {
            match f.from {
                None => out.push(format!("block {} kept where its run left it", f.block)),
                Some(from) => out.push(format!(
                    "block {} fitted rigidly to {} join(s) with blocks placed before it ({}): \
                     {:.3} nm RMS from the motif's slots; {:.1} deg turn, {:+.2} nm rise from \
                     block {from}",
                    f.block,
                    f.joins.len(),
                    f.joins.join(", "),
                    f.fit_nm,
                    f.turn_deg,
                    f.rise_nm
                )),
            }
        }
        for j in &self.joins {
            out.push(format!(
                "join {} (block {} -> block {}): {:.3} nm RMS from its slot, pairs {:.3} nm mean \
                 and {:.3} nm worst against the motif's {:.3} nm",
                j.key,
                j.blocks.0,
                j.blocks.1,
                j.rmsd_nm,
                j.mean_rung_nm,
                j.worst_rung_nm,
                j.target_rung_nm
            ));
        }
        out
    }
}

/// Place each block rigidly from the join fit.
///
/// `geoms` are the expanded assembly's join fits ([`crate::model::AssemblyPlan::join_geoms`]),
/// `layout` its copies, `first_copy` each block's first copy, and `pos` each block's relaxed
/// coordinates, nm, its copies in order. Block 0 stays where its run left it. The placement
/// walk then places one block at a time, as it places copies: the lowest-numbered block joined
/// to those placed, every one of its joins to them in one least-squares fit of its halves onto
/// the slots the motif gives against their partners. A block closing a cycle is fitted to all
/// of its joins at once, and its fit residual measures how far the cycle fails to close.
///
/// # Errors
/// [`Error::Inconsistent`] for a block whose coordinates are not as many as its copies'
/// nucleotides, or blocks no join connects.
pub fn place_blocks(
    first_copy: &[usize],
    layout: &CopyLayout,
    pos: &[&Positions],
    geoms: &[JoinGeom],
) -> Result<BlockPlacement> {
    let n = pos.len();
    if first_copy.len() != n || n == 0 {
        return Err(Error::Inconsistent(format!(
            "{} block(s) of coordinates for {} block(s)",
            n,
            first_copy.len()
        )));
    }
    let end = |b: usize| if b + 1 < n { first_copy[b + 1] } else { layout.copies() };
    let mut block_of = vec![0usize; layout.copies()];
    for b in 0..n {
        let (lo, hi) = (first_copy[b], end(b));
        let want = if hi > lo { layout.start(hi) - layout.start(lo) } else { 0 };
        if hi <= lo || pos[b].len() != want {
            return Err(Error::Inconsistent(format!(
                "block {b} holds {} nucleotides and its copies {lo}..{hi} build {want}; the \
                 design changed since its run was saved, or the run is not the block named",
                pos[b].len()
            )));
        }
        block_of[lo..hi].fill(b);
    }
    // Each join between two blocks, its halves numbered within their blocks.
    let local = |c: usize, i: usize| layout.start(c) - layout.start(first_copy[block_of[c]]) + i;
    let units: Vec<JoinGeom> = geoms
        .iter()
        .filter(|g| block_of[g.donor] != block_of[g.receiver])
        .map(|g| JoinGeom {
            key: g.key.clone(),
            donor: block_of[g.donor],
            receiver: block_of[g.receiver],
            fwd: g.fwd.iter().map(|&i| local(g.donor, i)).collect(),
            rev: g.rev.iter().map(|&i| local(g.receiver, i)).collect(),
            tpl_fwd: g.tpl_fwd.clone(),
            tpl_rev: g.tpl_rev.clone(),
            rung_nm: g.rung_nm,
            source: g.source,
        })
        .collect();
    // The walk keeps its first unit's own frame; block 0 is posed in its run's.
    let place = place_copies(pos, &units)?;
    if place.placement.iter().filter(|p| p.from.is_none()).count() > 1 {
        return Err(Error::Inconsistent(
            "the block joins do not join every block into one assembly".into(),
        ));
    }
    let poses = place.poses;
    let joins = units
        .iter()
        .map(|g| {
            let (src, dst) = slot(pos, g, g.donor, poses[g.donor]);
            let here: Vec<Vec3> = src.iter().map(|&p| apply(poses[g.receiver], p)).collect();
            let ms = here.iter().zip(&dst).map(|(&p, &q)| norm(sub(p, q)).powi(2)).sum::<f64>()
                / here.len().max(1) as f64;
            let rungs: Vec<f64> = g
                .fwd
                .iter()
                .zip(&g.rev)
                .map(|(&i, &j)| {
                    norm(sub(
                        apply(poses[g.donor], pos[g.donor].row(i)),
                        apply(poses[g.receiver], pos[g.receiver].row(j)),
                    ))
                })
                .collect();
            JoinResidual {
                key: g.key.clone(),
                blocks: (g.donor, g.receiver),
                rmsd_nm: ms.sqrt(),
                mean_rung_nm: rungs.iter().sum::<f64>() / rungs.len().max(1) as f64,
                worst_rung_nm: rungs.iter().copied().fold(0.0, f64::max),
                target_rung_nm: g.rung_nm,
            }
        })
        .collect();
    let fits = place
        .placement
        .iter()
        .map(|p| BlockFit {
            block: p.copy,
            from: p.from,
            joins: p.joins.clone(),
            fit_nm: p.fit_nm,
            turn_deg: p.turn_deg,
            rise_nm: p.rise_nm,
        })
        .collect();
    // Block 0 is the walk's root, its pose the identity: its rows are kept to the bit.
    let rows: Vec<Vec3> = pos[0]
        .rows()
        .chain((1..n).flat_map(|b| {
            let pose = poses[b];
            pos[b].rows().map(move |p| apply(pose, p))
        }))
        .collect();
    Ok(BlockPlacement { poses, fits, joins, start_nm: Positions::from_rows(&rows) })
}

/// The design's pseudoknot keys a join can name: its declared loops and its half-declared
/// sites, sorted.
#[must_use]
pub fn site_keys(inputs: &crate::model::build::CaseInputs) -> Vec<String> {
    let keys: BTreeSet<String> = inputs
        .pkf
        .kissing_loops
        .iter()
        .map(|k| k.key.clone())
        .chain(inputs.pkf.incomplete.iter().map(|(k, _)| k.clone()))
        .collect();
    keys.into_iter().collect()
}

#[cfg(test)]
#[path = "../tests/model_blocks.rs"]
mod tests;
