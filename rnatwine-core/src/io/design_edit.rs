//! Length edits made by RNAtwine itself on a design folder: a base pair added to or removed
//! from a helix (a stem or a dovetail), or an unpaired nucleotide added to or removed from a
//! linker, with every file of the folder re-indexed. No motif grid is needed, so imported
//! designs edit the same way as pyFuRNAce designs.
//!
//! The drawing follows pyFuRNAce's own rules wherever they can be stated without its grid:
//!
//! - **Helix.** An added pair takes the frames of the pair whose place it takes, and every
//!   nucleotide that pair encloses moves inward by pyFuRNAce's local helix step ([`step`]).
//!   A removal moves what the removed pair enclosed outward by one step. No covalent step and
//!   no stem pair changes length; the misfit goes into the pairs and nicks that cross from
//!   inside to outside (kissing loops above all), as in pyFuRNAce's own redraw. A helix of
//!   one pair between two others (a dovetail) may go to none.
//! - **Linker.** The new nucleotide is one single-strand step from its neighbor. Where the
//!   loop it sits in has an open step (a nick, a strand end, or a step drawn longer than
//!   [`OPEN_STEP_OXU`]), the chain between the edit and the nearest open step moves one step,
//!   as pyFuRNAce redraws such a loop. Otherwise only the linker's run between its two flanking
//!   nucleotides is redrawn, every step ideal.
//! - **Unpaired nucleotide after a paired one** (a bulge, or a spacer before what follows).
//!   It sits flipped out of the helix, one ideal step from each neighbor (`arc_run`) when
//!   they are close enough, else on the line between them; after a strand's 3' end, one
//!   helical step on. Nothing else moves, and removing it again restores the design exactly.
//!
//! Which nucleotide an edit adds, and where, follows pyFuRNAce's edit convention (the index
//! map is the same): a pair is added after the clicked pair along the clicked strand, 5' to 3',
//! with its partner before the clicked partner; a linker or bulge nucleotide after the
//! clicked one.
//! Sites that are not a length (kissing-loop halves, alpha kissing-loop bulges, hairpin
//! loops, locked motifs, and every fixed motif a pyFuRNAce `.json` declares) are refused.
//! A loop or motif between two helices slides along them instead, one pair moving across it
//! ([`EditableDesign::slide_loop`]).
//!
//! Long-form notes: docs/app.md

use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use crate::geom::sub;
use crate::geom::Vec3;
use crate::linalg::{cross, scale};
use crate::linalg::{mat_vec, matmul, transpose, Mat3};
use crate::{Error, Result};

/// pyFuRNAce's twist per step, degrees (`Coords.rot_angle` in its 3D builder).
pub const STEP_ROTATION_DEG: f64 = 32.73;
/// pyFuRNAce's helix inclination, degrees: the helix axis is the nucleotide's `a3` tilted
/// by this much about its `a3 x a1` (`Coords.inclination`, -15.5 degrees).
pub const STEP_INCLINATION_DEG: f64 = 15.5;
/// pyFuRNAce's rise per step along the helix axis, oxDNA units (`Coords.base_base_distance`).
pub const STEP_RISE_OXU: f64 = 0.3287;
/// The helix axis's point nearest a nucleotide, in the nucleotide's frame `(a1, a3 x a1,
/// a3)`, oxDNA units: where pyFuRNAce's generator puts the axis, measured from its ideal
/// helix (0.887 units from the site).
pub const STEP_AXIS_POINT_OXU: Vec3 =
    [0.557_150_190_210_633_6, -0.672_340_203_802_318_3, -0.154_511_422_473_016_33];
/// A drawn step at least this long is open: the chain may move across it (oxDNA units;
/// [`crate::model::build::CROSSOVER_REST_MAX_NM`], above which the model re-rests a step
/// anyway).
pub const OPEN_STEP_OXU: f64 = crate::model::build::CROSSOVER_REST_MAX_NM / crate::units::OXU_TO_NM;

/// A rigid motion `x -> r x + t`, oxDNA units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion {
    pub r: Mat3,
    pub t: Vec3,
}

impl Motion {
    #[must_use]
    pub fn point(&self, x: Vec3) -> Vec3 {
        let v = mat_vec(&self.r, x);
        [v[0] + self.t[0], v[1] + self.t[1], v[2] + self.t[2]]
    }

    #[must_use]
    pub fn vector(&self, v: Vec3) -> Vec3 {
        mat_vec(&self.r, v)
    }

    #[must_use]
    pub fn inverse(&self) -> Self {
        let rt = transpose(&self.r);
        let v = mat_vec(&rt, self.t);
        Self { r: rt, t: [-v[0], -v[1], -v[2]] }
    }

    #[must_use]
    pub fn frame(&self, f: &Frame) -> Frame {
        Frame { x: self.point(f.x), a1: self.vector(f.a1), a3: self.vector(f.a3) }
    }
}

/// A nucleotide's site and orientation, as a `.dat` row holds them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame {
    pub x: Vec3,
    pub a1: Vec3,
    pub a3: Vec3,
}

impl Frame {
    /// The rotation whose columns are `a1`, `a3 x a1` and `a3` (orthonormalised, `a3` kept).
    #[must_use]
    pub fn basis(&self) -> Mat3 {
        let a3 = unit(self.a3);
        let d = dot(self.a1, a3);
        let a1 = unit([self.a1[0] - d * a3[0], self.a1[1] - d * a3[1], self.a1[2] - d * a3[2]]);
        let b = cross(a3, a1);
        [[a1[0], b[0], a3[0]], [a1[1], b[1], a3[1]], [a1[2], b[2], a3[2]]]
    }
}

/// pyFuRNAce's local helix step: the rotation and translation taking a nucleotide's frame to
/// its 3' neighbor's in an ideal helix, both in the nucleotide's own frame. The same on
/// either strand and for single strands.
#[must_use]
pub fn local_step() -> (Mat3, Vec3) {
    let (th, inc) = (STEP_ROTATION_DEG.to_radians(), STEP_INCLINATION_DEG.to_radians());
    let u = [-inc.sin(), 0.0, -inc.cos()];
    let k: Mat3 = [[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]];
    let kk = matmul(&k, &k);
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] =
                f64::from(u8::from(i == j)) + th.sin() * k[i][j] + (1.0 - th.cos()) * kk[i][j];
        }
    }
    let c = STEP_AXIS_POINT_OXU;
    let rc = mat_vec(&r, c);
    let t = [0, 1, 2].map(|i| c[i] - rc[i] + STEP_RISE_OXU * u[i]);
    (r, t)
}

/// The ideal backbone step, oxDNA units: the length of [`local_step`]'s translation.
#[must_use]
pub fn ideal_step_oxu() -> f64 {
    norm(local_step().1)
}

/// The world motion that is [`local_step`] at `f`: it takes `f` to where its 3' neighbor sits
/// in an ideal helix through it (backward, to its 5' neighbor's place, when `inverse`).
#[must_use]
pub fn step(f: &Frame, inverse: bool) -> Motion {
    let (lr, lt) = local_step();
    let b = f.basis();
    let bt = transpose(&b);
    // Forward: y = B lr B^T (x - o) + o + B lt.
    let r = matmul(&matmul(&b, &lr), &bt);
    let o = f.x;
    let ro = mat_vec(&r, o);
    let blt = mat_vec(&b, lt);
    let fwd = Motion { r, t: [0, 1, 2].map(|i| o[i] + blt[i] - ro[i]) };
    if inverse {
        fwd.inverse()
    } else {
        fwd
    }
}

/// The fewest pairs a helix flanking a sliding loop or motif keeps
/// ([`EditableDesign::slide_loop`]): the motif slides no closer to that helix's far end (a
/// crossover, a branch or a strand end) than this, and never across it.
pub const SLIDE_MIN_STEM_PAIRS: usize = 2;

/// One hairpin stem of a kissing loop: the 5' nucleotide of the pair a slide moves (the pair
/// next to the loop's closing pair, so the loop keeps its closing pair), and the pairs in the
/// stem, out to the crossover or the end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LoopStem {
    pub at: usize,
    pub pairs: usize,
}

/// The two hairpin stems of a kissing loop: the one closing the loop clicked, and the one
/// closing the loop it kisses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LoopStems {
    pub here: LoopStem,
    pub there: LoopStem,
}

/// What slides along its helix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MotifKind {
    /// A hairpin loop and the hairpin loop the pseudoknot table pairs it with, between the
    /// two hairpins' stems.
    KissingLoop,
    /// A loop or motif inside a helix (an internal loop, a bulge, a locked or fixed motif),
    /// between the helix outside it and the helix inside it.
    Internal,
}

/// One helix flanking a motif.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Flank {
    /// Its pair abutting the motif, `(5', 3')` by index. It travels with the motif.
    pub closing: (usize, usize),
    /// Its stacked pairs, the closing pair included.
    pub pairs: usize,
    /// Whether the closing pair encloses the motif (a hairpin stem, an outer helix) rather
    /// than the motif enclosing it (an inner helix).
    pub outside: bool,
    /// The 5' nucleotide of the pair a slide takes from this helix: the first past the closing
    /// pair that can change length; `None` when none can.
    pub next: Option<usize>,
    /// The nucleotide whose pair edit (by the edit convention) puts a new pair between the
    /// closing pair and `next`, or outside a closing pair that is the whole helix; `None` when
    /// no pair there can change length.
    pub grow_at: Option<usize>,
}

/// A loop or motif that slides along its helix, and the two helices flanking it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Motif {
    pub kind: MotifKind,
    /// Its nucleotides, ascending; for a kissing loop, the hairpin loop selected.
    pub nts: Vec<usize>,
    /// A kissing loop's own stem and its partner's; an internal motif's outer helix and inner.
    pub flanks: [Flank; 2],
    /// Whether one flank's 5' strand continues on the other's 3' strand. Across a kissing loop
    /// it does: the two hairpins face each other, so a strand running toward the loop on one
    /// stem runs away from it on the other. Across a nested motif the two 5' strands are one.
    pub crossed: bool,
}

impl Motif {
    /// Flank `k`'s name.
    #[must_use]
    pub fn flank_name(&self, k: usize) -> &'static str {
        match (self.kind, k) {
            (MotifKind::KissingLoop, 0) => "this loop's stem",
            (MotifKind::KissingLoop, _) => "the partner loop's stem",
            (MotifKind::Internal, 0) => "the outer helix",
            (MotifKind::Internal, _) => "the inner helix",
        }
    }

    /// Why the slide that grows the first flank (`grow_first`), or the second, cannot be made.
    #[must_use]
    pub fn blocked(&self, grow_first: bool) -> Option<String> {
        let (g, s) = if grow_first { (0, 1) } else { (1, 0) };
        let shrink = &self.flanks[s];
        if shrink.pairs <= SLIDE_MIN_STEM_PAIRS {
            return Some(match self.kind {
                MotifKind::KissingLoop => format!(
                    "the stem on that side has {} pair(s): the loop stays at least \
                     {SLIDE_MIN_STEM_PAIRS} pairs from the crossover",
                    shrink.pairs
                ),
                MotifKind::Internal => format!(
                    "{} has {} pair(s): the motif stays at least {SLIDE_MIN_STEM_PAIRS} pairs \
                     from its end",
                    self.flank_name(s),
                    shrink.pairs
                ),
            });
        }
        if shrink.next.is_none() {
            return Some(format!("no pair of {} can change length", self.flank_name(s)));
        }
        if self.flanks[g].grow_at.is_none() {
            return Some(format!("no pair of {} can change length", self.flank_name(g)));
        }
        None
    }
}

/// What a slide did: a pair added to one flanking helix, then one taken from the other, each
/// an ordinary length edit at the nucleotide given (the second in the numbering after the
/// first), so the two replay through pyFuRNAce as they were made.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Slid {
    /// The motif before the slide.
    pub motif: Motif,
    /// Whether the first flank grew.
    pub grew_first: bool,
    /// The pair added: at this nucleotide, these bases (the clicked strand's first; the pair
    /// taken from the other helix, each base on its strand line).
    pub added_at: usize,
    pub bases: String,
    pub added: Outcome,
    /// The pair removed, at this nucleotide.
    pub removed_at: usize,
    pub removed: Outcome,
    /// Each nucleotide's index after the slide, by its index before (-1: removed).
    pub map: Vec<i64>,
}

/// A refused edit, with its reason.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refused(pub String);

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Refused {}

/// What an edit at a nucleotide would change.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SiteKind {
    /// A pair of a helix: its partner, and the pairs in its helix (stacked, between crossovers
    /// or ends).
    Pair { partner: usize, helix_pairs: usize },
    /// An unpaired nucleotide of a linker, and the linker's length.
    Unpaired { run: usize },
    /// Not a length, and why.
    Fixed(String),
}

/// A nucleotide as the edit engine sees it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub nt: usize,
    pub base: char,
    pub strand: usize,
    pub kind: SiteKind,
}

/// What an edit did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Outcome {
    /// `"pair"` or `"nt"`.
    pub kind: &'static str,
    /// Steps made; fewer than asked when a later one was refused, for the reason in `stopped`.
    pub applied: usize,
    pub stopped: Option<String>,
    /// Each nucleotide's index after the edit, by its index before (-1: removed).
    pub map: Vec<i64>,
    /// Where the clicked nucleotide is now; its nearest survivor on its strand if it went.
    pub nt_after: Option<usize>,
    /// The helix's pairs or the linker's nucleotides, before and after.
    pub length_before: usize,
    pub length_after: Option<usize>,
    /// How each step was drawn, for the report (`"helix"`, `"chain"`, `"run"`).
    pub drawn: Vec<&'static str>,
    /// The lock the edit released, when the edited helix was a pyFuRNAce stem or dovetail
    /// cell carried as locked because its pairing was off: editing it turns its pairing on,
    /// as pyFuRNAce's own edit does, so it is no longer caged.
    pub released: Option<String>,
}

/// One `.dat` row: its frame, and the columns after `a3` verbatim.
#[derive(Debug, Clone)]
struct Row {
    f: Frame,
    tail: String,
}

/// A row drawn this close to where a row was read (every component of the frame, oxDNA
/// units), with that row's tail, is written as the line read there: an untouched row, one
/// moved and moved back, or a pair taken away and put back is written byte for byte.
const SAME_FRAME_OXU: f64 = 1e-9;

/// One segment of a `_forces.txt`: text kept verbatim, or a trap between two nucleotides.
#[derive(Debug, Clone)]
enum ForceSeg {
    Text(String),
    /// `after`: the blank lines that followed it, which go with it.
    Trap {
        lines: Vec<String>,
        particle: usize,
        reference: usize,
        after: String,
    },
}

/// A PDB side file of an import, by design index.
#[derive(Debug, Clone)]
struct AtomFile {
    path_ext: &'static str,
    /// Non-atom lines first, then atom lines with their design index.
    remarks: Vec<String>,
    atoms: Vec<(usize, String)>,
}

/// A design folder held for editing.
#[derive(Debug, Clone)]
pub struct EditableDesign {
    pub name: String,
    bases: Vec<char>,
    strand_of: Vec<usize>,
    /// Each strand's `.top` line after its sequence (`type=RNA circular=false`).
    strand_attrs: Vec<String>,
    /// The `.top` header after its two counts (`5->3`); `None` when the design had no `.top`.
    top_suffix: Option<String>,
    dat_head: Vec<String>,
    rows: Vec<Row>,
    /// Every row as read: its frame, tail and line, by the frame's `x` ([`SAME_FRAME_OXU`]).
    read_lines: Vec<(Frame, String, String)>,
    txt_title: String,
    structure: Vec<char>,
    pk_line: Option<String>,
    forces: Option<Vec<ForceSeg>>,
    /// `.locks.toml`: its header comment and table.
    locks: Option<(String, toml::Table)>,
    manifest: Option<toml::Table>,
    atom_files: Vec<AtomFile>,
    /// An import's ligands file, line by line.
    ligands: Option<Vec<String>>,
    /// Why a nucleotide is not a length, if it is not.
    fixed: Vec<Option<String>>,
    /// The pyFuRNAce cell each nucleotide belongs to, when the design has a `.json`: an edit
    /// repeated at a clicked place stays in its cell, as pyFuRNAce's does.
    cell_of: Vec<Option<usize>>,
    /// Those cells: row, column and motif class.
    cells: Vec<(usize, usize, String)>,
}

impl EditableDesign {
    /// Read the design whose `.dat` is `dat`, with everything beside it that names nucleotides.
    ///
    /// # Errors
    /// A missing or malformed `.dat` or `.txt`, a legacy-format or circular `.top`, or files
    /// that disagree on the number of nucleotides.
    pub fn open(dat: &Path) -> Result<Self> {
        let stem = dat.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        let beside = |suffix: &str| dat.with_file_name(format!("{stem}{suffix}"));
        let read = |p: &Path| std::fs::read_to_string(p).map_err(|e| Error::io(p, e));
        let bad = |p: &Path, msg: String| Error::Format { path: p.to_path_buf(), msg };

        // .dat
        let dat_text = read(dat)?;
        let mut lines = dat_text.lines();
        let dat_head: Vec<String> = lines.by_ref().take(3).map(str::to_string).collect();
        if dat_head.len() < 3 {
            return Err(bad(dat, "fewer than three header lines".into()));
        }
        let (mut rows, mut read_lines) = (Vec::new(), Vec::new());
        for l in lines.filter(|l| !l.trim().is_empty()) {
            let tok: Vec<&str> = l.split_whitespace().collect();
            if tok.len() < 9 {
                return Err(bad(dat, format!("a row with {} columns", tok.len())));
            }
            let v: Vec<f64> = tok[..9]
                .iter()
                .map(|t| t.parse::<f64>())
                .collect::<std::result::Result<_, _>>()
                .map_err(|e| bad(dat, format!("a malformed number ({e})")))?;
            let f = Frame { x: [v[0], v[1], v[2]], a1: [v[3], v[4], v[5]], a3: [v[6], v[7], v[8]] };
            rows.push(Row { f, tail: tok[9..].join(" ") });
            read_lines.push((f, tok[9..].join(" "), l.to_string()));
        }
        let n = rows.len();
        read_lines.sort_by(|a: &(Frame, String, String), b| a.0.x[0].total_cmp(&b.0.x[0]));

        // .txt
        let txt = dat.with_extension("txt");
        let txt_text = read(&txt)?;
        let tl: Vec<&str> = txt_text.lines().collect();
        let after = |key: &str| tl.iter().position(|l| l.trim() == key).and_then(|k| tl.get(k + 1));
        let txt_title = tl.first().map_or_else(|| format!(">{stem}"), |l| (*l).to_string());
        let seq_txt = after("Sequence:").map(|s| s.trim().to_string());
        let structure_line = after("Structure:")
            .map(|s| s.trim().to_string())
            .ok_or_else(|| bad(&txt, "no Structure: line".into()))?;
        let pk_line = after("Pseudoknots info:").map(|s| s.trim().to_string());
        let structure: Vec<char> = structure_line.chars().filter(|&c| c != '&').collect();
        if structure.len() != n {
            return Err(bad(
                &txt,
                format!("the structure has {} nucleotides and the .dat {n}", structure.len()),
            ));
        }

        // .top, or the .txt's strands without one
        let top = dat.with_extension("top");
        let (bases, lengths, strand_attrs, top_suffix) = if top.exists() {
            let t = read(&top)?;
            let mut tl = t.lines().filter(|l| !l.trim().is_empty());
            let head: Vec<&str> = tl.next().unwrap_or("").split_whitespace().collect();
            if head.get(2) != Some(&"5->3") {
                return Err(bad(
                    &top,
                    "a legacy-format topology: native edits read the 5->3 format only".into(),
                ));
            }
            let (mut bases, mut lengths, mut attrs) = (Vec::new(), Vec::new(), Vec::new());
            for l in tl {
                // What follows the sequence is kept as written (pyFuRNAce ends it with a space).
                let l = l.trim_start();
                let (s, rest) = l.split_once(char::is_whitespace).unwrap_or((l, ""));
                if rest.contains("circular=true") {
                    return Err(bad(&top, "a circular strand cannot be edited here".into()));
                }
                bases.extend(s.chars());
                lengths.push(s.chars().count());
                attrs.push(rest.to_string());
            }
            (bases, lengths, attrs, Some(head[2..].join(" ")))
        } else {
            let s =
                seq_txt.clone().ok_or_else(|| bad(&txt, "no Sequence: line and no .top".into()))?;
            let parts: Vec<&str> = s.split('&').collect();
            let bases: Vec<char> = parts.iter().flat_map(|p| p.chars()).collect();
            let lengths = parts.iter().map(|p| p.chars().count()).collect();
            let attrs = vec![String::new(); parts.len()];
            (bases, lengths, attrs, None)
        };
        if bases.len() != n {
            return Err(bad(dat, format!("{n} rows for {} nucleotides", bases.len())));
        }
        let strand_of: Vec<usize> =
            lengths.iter().enumerate().flat_map(|(k, &l)| std::iter::repeat_n(k, l)).collect();

        // _forces.txt
        let fpath = beside("_forces.txt");
        let forces =
            if fpath.exists() { Some(parse_forces(&read(&fpath)?, n, &fpath)?) } else { None };

        // pyFuRNAce's export, else the import's locks
        let (export, _) = crate::io::pyfurnace_json::read(dat);
        let lpath = crate::io::locks::path_beside(dat);
        let locks = if let Some(e) = &export {
            drawn_locks(e)
        } else if lpath.exists() {
            let t = read(&lpath)?;
            let head: String =
                t.lines().take_while(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
            let table: toml::Table = t.parse().map_err(|e| bad(&lpath, format!("{e}")))?;
            Some((head, table))
        } else {
            None
        };

        // An import's manifest and atom files
        let mpath = beside(".import.toml");
        let manifest = if mpath.exists() {
            Some(read(&mpath)?.parse::<toml::Table>().map_err(|e| bad(&mpath, format!("{e}")))?)
        } else {
            None
        };
        let mut atom_files = Vec::new();
        for ext in [".loop_atoms.pdb", ".locked_atoms.pdb"] {
            let p = beside(ext);
            if p.exists() {
                atom_files.push(parse_atom_file(&read(&p)?, ext));
            }
        }
        let gpath = beside(".ligands.pdb");
        let ligands = if gpath.exists() {
            Some(read(&gpath)?.lines().map(str::to_string).collect())
        } else {
            None
        };

        let mut d = Self {
            name: stem,
            bases,
            strand_of,
            strand_attrs,
            top_suffix,
            dat_head,
            rows,
            read_lines,
            txt_title,
            structure,
            pk_line,
            forces,
            locks,
            manifest,
            atom_files,
            ligands,
            fixed: vec![None; n],
            cell_of: vec![None; n],
            cells: Vec::new(),
        };
        d.fixed = d.fixed_sites(&txt, export.as_ref());
        if let Some(e) = &export {
            d.cells = e.cells.iter().map(|c| (c.row, c.col, c.motif_type.clone())).collect();
            for (k, c) in e.cells.iter().enumerate() {
                for &i in c.sites.iter().filter(|&&i| i < n) {
                    d.cell_of[i] = Some(k);
                }
            }
        }
        Ok(d)
    }

    /// The pyFuRNAce cell `nt` is in (row, column, motif class), when the design has a `.json`.
    #[must_use]
    pub fn cell(&self, nt: usize) -> Option<(usize, usize, &str)> {
        let (r, c, m) = self.cells.get((*self.cell_of.get(nt)?)?)?;
        Some((*r, *c, m.as_str()))
    }

    /// Whether the design was read with a pyFuRNAce `.json`.
    #[must_use]
    pub fn has_cells(&self) -> bool {
        !self.cells.is_empty()
    }

    #[must_use]
    pub fn n_nt(&self) -> usize {
        self.rows.len()
    }

    #[must_use]
    pub fn sequence(&self) -> String {
        self.bases.iter().collect()
    }

    /// Every nucleotide's frame, in order.
    #[must_use]
    pub fn frames(&self) -> Vec<Frame> {
        self.rows.iter().map(|r| r.f).collect()
    }

    /// Stem pairs `(i, j)`, `i < j`, as the structure's round brackets give them.
    #[must_use]
    pub fn stem_pairs(&self) -> Vec<(usize, usize)> {
        let p = partners(&self.structure);
        (0..p.len()).filter_map(|i| p[i].filter(|&j| j > i).map(|j| (i, j))).collect()
    }

    fn strand_lengths(&self) -> Vec<usize> {
        let mut l = vec![0; self.strand_attrs.len()];
        for &s in &self.strand_of {
            l[s] += 1;
        }
        l
    }

    /// Whether `a` and `b` are in one pyFuRNAce cell (always, for a design with no `.json`).
    fn same_cell(&self, a: usize, b: usize) -> bool {
        self.cell_of[a] == self.cell_of[b]
    }

    /// Whether `i` and `i + 1` are on one strand (a covalent step).
    fn linked(&self, i: usize) -> bool {
        i + 1 < self.rows.len() && self.strand_of[i] == self.strand_of[i + 1]
    }

    /// What an edit at `nt` would change.
    ///
    /// # Errors
    /// `nt` past the design's last nucleotide.
    pub fn describe(&self, nt: usize) -> std::result::Result<Site, Refused> {
        if nt >= self.rows.len() {
            return Err(Refused(format!(
                "nucleotide {nt} is past the design's {}",
                self.rows.len()
            )));
        }
        let p = partners(&self.structure);
        let kind = if let Some(why) = &self.fixed[nt] {
            SiteKind::Fixed(why.clone())
        } else if let Some(q) = p[nt] {
            SiteKind::Pair { partner: q, helix_pairs: self.helix_run(&p, nt).len() }
        } else if self.structure[nt] != '.' {
            SiteKind::Fixed("a pseudoknot pair: only stem pairs change length here".into())
        } else {
            SiteKind::Unpaired { run: self.unpaired_run(&p, nt).len() }
        };
        Ok(Site { nt, base: self.bases[nt], strand: self.strand_of[nt], kind })
    }

    /// The stacked pairs of `nt`'s helix, by their lower index: `(i, j)` continues to
    /// `(i + 1, j - 1)` when those pair and neither step is a nick.
    fn helix_run(&self, p: &[Option<usize>], nt: usize) -> Vec<usize> {
        let Some(q) = p[nt] else { return Vec::new() };
        let lo = nt.min(q);
        let stacked = |i: usize| -> bool {
            // (i, p[i]) and (i + 1, p[i] - 1) stack.
            p[i].is_some_and(|j| {
                j > i + 1 && p[i + 1] == Some(j - 1) && self.linked(i) && self.linked(j - 1)
            })
        };
        let mut a = lo;
        while a > 0 && stacked(a - 1) {
            a -= 1;
        }
        let mut out = vec![a];
        let mut i = a;
        while stacked(i) {
            i += 1;
            out.push(i);
        }
        out
    }

    /// The loop or motif holding `nt` that slides along its helix, and the two helices
    /// flanking it. The motif is `nt`'s loop (every unpaired nucleotide of it), or its fixed
    /// group for a fixed pair, closed over every fixed group (a locked motif; nucleotides joined
    /// by steps and pairs that share a fixed reason), pair and loop it touches. A motif with
    /// one helix outside it and one inside is internal;
    /// a hairpin loop slides when the pseudoknot table pairs it with another hairpin loop (a
    /// kissing loop), whether or not the structure line brackets the pairs.
    ///
    /// # Errors
    /// `nt` a helix pair; the exterior loop; a strand end inside the motif; a cap (a hairpin
    /// loop that kisses no other); a junction of three or more helices; a kissing partner
    /// that is not a hairpin loop.
    pub fn motif(&self, nt: usize) -> std::result::Result<Motif, Refused> {
        let n = self.rows.len();
        if nt >= n {
            return Err(Refused(format!("nucleotide {nt} is past the design's {n}")));
        }
        let p = partners(&self.structure);
        if p[nt].is_some() && self.fixed[nt].is_none() {
            return Err(Refused(
                "a helix pair: a slide moves a loop or motif along its helix".into(),
            ));
        }
        let m = self.motif_closure(&p, vec![nt])?;
        let borders = self.motif_borders(&p, &m)?;
        match borders[..] {
            [closing] => self.kissing_loop(&p, m, closing),
            [a, b] => {
                let (o, q) = if a.0 < b.0 { (a, b) } else { (b, a) };
                let between = |x: usize| (o.0 < x && x < q.0) || (q.1 < x && x < o.1);
                let nested = o.0 < q.0 && q.1 < o.1;
                if !nested || !m.iter().all(|&x| between(x)) {
                    return Err(Refused("not between two stacked helices".into()));
                }
                let flanks = [self.flank(&p, o, true), self.flank(&p, q, false)];
                Ok(Motif { kind: MotifKind::Internal, nts: m, flanks, crossed: false })
            }
            _ => Err(Refused(format!(
                "a junction of {} helices: a slide needs a motif between two",
                borders.len()
            ))),
        }
    }

    /// `seed` closed over its fixed groups (a locked motif's sites; the nucleotides joined to
    /// a fixed one by steps and pairs that share its reason), its pairs, and every unpaired
    /// nucleotide of each loop that holds or borders one of its nucleotides; ascending.
    fn motif_closure(
        &self,
        p: &[Option<usize>],
        seed: Vec<usize>,
    ) -> std::result::Result<Vec<usize>, Refused> {
        let n = p.len();
        // Each unpaired nucleotide's loop: the 5' nucleotide of the innermost pair enclosing
        // it, `None` for the exterior loop.
        let mut loop_of: Vec<Option<usize>> = vec![None; n];
        let mut members: HashMap<Option<usize>, Vec<usize>> = HashMap::new();
        let mut stack = Vec::new();
        for i in 0..n {
            match p[i] {
                Some(j) if j > i => stack.push(i),
                Some(_) => {
                    stack.pop();
                }
                None => {
                    loop_of[i] = stack.last().copied();
                    members.entry(loop_of[i]).or_default().push(i);
                }
            }
        }
        let locks: Vec<Vec<usize>> = self
            .rigid_groups()
            .into_iter()
            .enumerate()
            .filter(|(k, (label, _))| label.starts_with("lock") && !self.is_length_lock(*k))
            .map(|(_, (_, g))| g)
            .collect();
        let mut inside = vec![false; n];
        let mut done = BTreeSet::new();
        let mut todo = seed;
        while let Some(x) = todo.pop() {
            if x >= n || std::mem::replace(&mut inside[x], true) {
                continue;
            }
            let prev = x.checked_sub(1).filter(|&k| self.linked(k));
            let next = self.linked(x).then_some(x + 1);
            for g in locks.iter().filter(|g| g.contains(&x)) {
                todo.extend(g.iter().copied());
            }
            if let Some(why) = &self.fixed[x] {
                let same = |k: &usize| self.fixed[*k].as_ref() == Some(why);
                todo.extend([prev, next, p[x]].into_iter().flatten().filter(same));
            }
            let Some(q) = p[x] else {
                if loop_of[x].is_none() {
                    return Err(Refused("the exterior loop, which holds the strand ends".into()));
                }
                if done.insert(loop_of[x]) {
                    todo.extend(members[&loop_of[x]].iter().copied());
                }
                continue;
            };
            // A pair of the motif: its partner, and the loops on either side of it.
            todo.push(q);
            todo.extend([prev, next].into_iter().flatten().filter(|&k| p[k].is_none()));
        }
        Ok((0..n).filter(|&i| inside[i]).collect())
    }

    /// The pairs abutting motif `m` (ascending), one per helix that meets it.
    fn motif_borders(
        &self,
        p: &[Option<usize>],
        m: &[usize],
    ) -> std::result::Result<Vec<(usize, usize)>, Refused> {
        let end = || Refused("a strand end inside the motif".into());
        let mut out = BTreeSet::new();
        let mut k = 0;
        while k < m.len() {
            let (a, mut b) = (m[k], m[k]);
            while k + 1 < m.len() && m[k + 1] == b + 1 {
                k += 1;
                b += 1;
            }
            k += 1;
            if a == 0 || !self.linked(a - 1) || (a..=b).any(|i| !self.linked(i)) {
                return Err(end());
            }
            for x in [a - 1, b + 1] {
                let q = p[x].ok_or_else(end)?;
                out.insert((x.min(q), x.max(q)));
            }
        }
        Ok(out.into_iter().collect())
    }

    /// The hairpin loop `m` closed by `closing` as a kissing loop: the partner from the
    /// pseudoknot table, which lists every loop however the structure line writes it.
    fn kissing_loop(
        &self,
        p: &[Option<usize>],
        m: Vec<usize>,
        closing: (usize, usize),
    ) -> std::result::Result<Motif, Refused> {
        let cap = || Refused("a cap (a hairpin loop that kisses no other): one helix only".into());
        let not_hairpin = || Refused("its kissing partner is not in a hairpin loop".into());
        let y = self.kissing_partner(&m)?.ok_or_else(cap)?;
        if p.get(y).is_none_or(Option::is_some) {
            return Err(not_hairpin());
        }
        let pm = self.motif_closure(p, vec![y]).map_err(|_| not_hairpin())?;
        let [there] = self.motif_borders(p, &pm).map_err(|_| not_hairpin())?[..] else {
            return Err(not_hairpin());
        };
        let flanks = [self.flank(p, closing, true), self.flank(p, there, true)];
        Ok(Motif { kind: MotifKind::KissingLoop, nts: m, flanks, crossed: true })
    }

    /// A nucleotide of the half that the pseudoknot table pairs with a half in `m` (from the
    /// structure line's brackets when the design has no table); `None`: no half is in `m`.
    fn kissing_partner(&self, m: &[usize]) -> std::result::Result<Option<usize>, Refused> {
        let held = |r: &(usize, usize)| m.iter().any(|&x| r.0 <= x && x <= r.1);
        let Some(Ok(entries)) = self.pk_line.as_deref().map(crate::io::pyfurnace_pk::parse_pk_line)
        else {
            let pk = pseudoknot_partners(&self.structure);
            return Ok(m.iter().find_map(|&x| pk[x]).filter(|y| !m.contains(y)));
        };
        let mut found = Vec::new();
        for (_, e) in entries.iter().filter(|(_, e)| !e.ind_fwd.is_empty() && !e.ind_rev.is_empty())
        {
            match (e.ind_fwd.iter().any(held), e.ind_rev.iter().any(held)) {
                (true, true) => return Err(Refused("the loop pairs with itself".into())),
                (true, false) => found.push(e.ind_rev[0].0),
                (false, true) => found.push(e.ind_fwd[0].0),
                (false, false) => {}
            }
        }
        match found[..] {
            [] => Ok(None),
            [y] => Ok(Some(y)),
            _ => Err(Refused(format!("the loop holds halves of {} kissing loops", found.len()))),
        }
    }

    /// The helix whose pair abutting a motif is `closing`, read away from the motif: outward
    /// when the pair encloses it (`outside`), else inward.
    fn flank(&self, p: &[Option<usize>], closing: (usize, usize), outside: bool) -> Flank {
        let n = p.len();
        let mut run = vec![closing];
        loop {
            let (a, b) = run[run.len() - 1];
            let next = if outside {
                (a > 0
                    && b + 1 < n
                    && p[a - 1] == Some(b + 1)
                    && self.linked(a - 1)
                    && self.linked(b))
                .then(|| (a - 1, b + 1))
            } else {
                (a + 2 < b && p[a + 1] == Some(b - 1) && self.linked(a) && self.linked(b - 1))
                    .then(|| (a + 1, b - 1))
            };
            match next {
                Some(x) => run.push(x),
                None => break,
            }
        }
        let free = |&(a, b): &(usize, usize)| self.fixed[a].is_none() && self.fixed[b].is_none();
        let moved = run.iter().skip(1).find(|x| free(x)).copied();
        // A pair edit adds after the clicked nucleotide on its strand and before its partner:
        // clicking the moved pair's strand nearer the motif puts the new pair on its motif side.
        let grow_at = match moved {
            Some((a, b)) => Some(if outside { a } else { b }),
            None if run.len() == 1 && free(&closing) => {
                Some(if outside { closing.1 } else { closing.0 })
            }
            None => None,
        };
        Flank { closing, pairs: run.len(), outside, next: moved.map(|x| x.0), grow_at }
    }

    /// The two hairpin stems of the kissing loop holding `nt` (any nucleotide of its loop).
    ///
    /// # Errors
    /// As [`Self::motif`]; a motif that is not a kissing loop; a stem with no pair that can
    /// change.
    pub fn loop_stems(&self, nt: usize) -> std::result::Result<LoopStems, Refused> {
        let m = self.motif(nt)?;
        if m.kind != MotifKind::KissingLoop {
            return Err(Refused(format!("nucleotide {nt} is not in a kissing loop")));
        }
        let stem = |f: &Flank| {
            f.next
                .map(|at| LoopStem { at, pairs: f.pairs })
                .ok_or_else(|| Refused("no pair of the loop's stem can change length".into()))
        };
        Ok(LoopStems { here: stem(&m.flanks[0])?, there: stem(&m.flanks[1])? })
    }

    /// Slide the loop or motif holding `nt` ([`Self::motif`]) one pair along its helix: a
    /// pair added to one flanking helix next to its closing pair, and the pair next to the
    /// other's closing pair taken away, its bases moved with it, so the helix keeps its length
    /// and the motif keeps its closing pairs. Each base stays on its strand line of the
    /// continuous helix ([`Motif::crossed`]), so the sequence read along either line keeps its
    /// order, and the pair keeps its own traps. With `grow_first` the first flank grows (a kissing loop's own stem; an internal
    /// motif's outer helix). The helix that shrinks keeps at least [`SLIDE_MIN_STEM_PAIRS`].
    /// Either both edits stand or neither.
    ///
    /// # Errors
    /// No motif that slides ([`Self::motif`]), the bound reached ([`Motif::blocked`]), or an
    /// edit refused.
    pub fn slide_loop(
        &mut self,
        nt: usize,
        grow_first: bool,
    ) -> std::result::Result<Slid, Refused> {
        let motif = self.motif(nt)?;
        if let Some(why) = motif.blocked(grow_first) {
            return Err(Refused(why));
        }
        let (grow, shrink) = if grow_first {
            (motif.flanks[0], motif.flanks[1])
        } else {
            (motif.flanks[1], motif.flanks[0])
        };
        let (Some(at), Some(x)) = (grow.grow_at, shrink.next) else {
            return Err(Refused("no pair to move".into()));
        };
        let p = partners(&self.structure);
        let (Some(y), Some(q)) = (p[x], p[at]) else {
            return Err(Refused("the pair to move is not a pair".into()));
        };
        // The new pair's 5'-strand base and 3'-strand base.
        let (lo, hi) = if motif.crossed {
            (self.bases[y], self.bases[x])
        } else {
            (self.bases[x], self.bases[y])
        };
        let bases = if at < q { format!("{lo}{hi}") } else { format!("{hi}{lo}") };
        let before = self.clone();
        let added = self.edit(at, 1, Some(&bases))?;
        // The moved pair keeps its own traps: they follow its bases to the new pair.
        let mut made = vec![true; self.n_nt()];
        for &m in &added.map {
            if let Ok(m) = usize::try_from(m) {
                made[m] = false;
            }
        }
        let new: Vec<usize> = (0..made.len()).filter(|&k| made[k]).collect();
        if let (&[lo_new, hi_new], Ok(mx), Ok(my)) =
            (&new[..], usize::try_from(added.map[x]), usize::try_from(added.map[y]))
        {
            let to = if motif.crossed { [hi_new, lo_new] } else { [lo_new, hi_new] };
            self.move_traps([mx, my], to);
        }
        let removed_at = added.map.get(x).and_then(|&m| usize::try_from(m).ok());
        let removed = match removed_at.map(|r| self.edit(r, -1, None)) {
            Some(Ok(o)) => o,
            Some(Err(e)) => {
                *self = before;
                return Err(e);
            }
            None => {
                *self = before;
                return Err(Refused("the pair to move was lost in the first edit".into()));
            }
        };
        let map = added
            .map
            .iter()
            .map(|&m| {
                usize::try_from(m).ok().and_then(|m| removed.map.get(m).copied()).unwrap_or(-1)
            })
            .collect();
        Ok(Slid {
            motif,
            grew_first: grow_first,
            added_at: at,
            bases,
            added,
            removed_at: removed_at.unwrap_or_default(),
            removed,
            map,
        })
    }

    /// The traps between the pair `from` re-pointed to `to`, nucleotide by nucleotide, in
    /// place in the file, and any already between `to`'s two nucleotides dropped.
    fn move_traps(&mut self, from: [usize; 2], to: [usize; 2]) {
        let Some(segs) = &mut self.forces else { return };
        let on =
            |a: usize, b: usize, q: [usize; 2]| (a, b) == (q[0], q[1]) || (a, b) == (q[1], q[0]);
        segs.retain(|g| {
            !matches!(g, ForceSeg::Trap { particle, reference, .. } if on(*particle, *reference, to))
        });
        let re = |k: usize| if k == from[0] { to[0] } else { to[1] };
        for g in segs.iter_mut() {
            if let ForceSeg::Trap { particle, reference, .. } = g {
                if on(*particle, *reference, from) {
                    (*particle, *reference) = (re(*particle), re(*reference));
                }
            }
        }
    }

    /// The unpaired nucleotides on `nt`'s strand next to it, `nt` included.
    fn unpaired_run(&self, p: &[Option<usize>], nt: usize) -> Vec<usize> {
        let free = |i: usize| p[i].is_none() && self.structure[i] == '.';
        let mut a = nt;
        while a > 0 && self.linked(a - 1) && free(a - 1) {
            a -= 1;
        }
        let mut b = nt;
        while self.linked(b) && free(b + 1) {
            b += 1;
        }
        (a..=b).collect()
    }

    /// Add (`delta > 0`) or remove `|delta|` pairs or linker nucleotides at `nt`, each step
    /// checked. `bases`: for a pair, the clicked strand's base then its partner's (one letter:
    /// its complement); for a linker, the base; `None` copies the clicked ones. A step that is
    /// refused is undone; the steps before it stand and `stopped` says why.
    ///
    /// # Errors
    /// The first step refused.
    pub fn edit(
        &mut self,
        nt: usize,
        delta: i64,
        bases: Option<&str>,
    ) -> std::result::Result<Outcome, Refused> {
        self.edit_as(nt, delta, bases, false)
    }

    /// [`Self::edit`], or with `unpaired` on a paired nucleotide, `delta` unpaired nucleotides
    /// inserted after it along its strand (`bulge_step`, then the linker rule for the
    /// rest): a bulge in its helix. `unpaired` on an unpaired nucleotide is the plain edit.
    ///
    /// # Errors
    /// The first step refused; a removal asked for as `unpaired` on a paired nucleotide.
    pub fn edit_as(
        &mut self,
        nt: usize,
        delta: i64,
        bases: Option<&str>,
        unpaired: bool,
    ) -> std::result::Result<Outcome, Refused> {
        if delta == 0 {
            return Err(Refused("nothing to do: delta is 0".into()));
        }
        let site = self.describe(nt)?;
        let (kind, length_before) = match &site.kind {
            SiteKind::Fixed(why) => return Err(Refused(why.clone())),
            SiteKind::Pair { .. } if unpaired && delta < 0 => {
                return Err(Refused(
                    "a paired nucleotide: -1 nt removes an unpaired one, -1 bp this pair".into(),
                ))
            }
            SiteKind::Pair { .. } if unpaired => ("bulge", 0),
            SiteKind::Pair { helix_pairs, .. } => ("pair", *helix_pairs),
            SiteKind::Unpaired { run } => ("nt", *run),
        };
        let n0 = self.rows.len();
        let start = self.clone();
        let released = if kind == "nt" { None } else { self.release_length_lock(nt) };
        let mut total: Vec<i64> = (0..n0 as i64).collect();
        let (mut applied, mut stopped, mut drawn) = (0usize, None, Vec::new());
        let mut clicked = nt;
        // Whether the clicked place has no nucleotide left.
        let mut gone = false;
        for _ in 0..delta.unsigned_abs() {
            let before = self.clone();
            let r = match kind {
                "pair" => self.pair_step(clicked, delta > 0, bases),
                // The first nucleotide of a bulge; the rest lengthen it as a linker.
                "bulge" if applied == 0 => self.bulge_step(clicked, bases),
                _ => self.nt_step(clicked, delta > 0, bases),
            };
            match r {
                Ok((m, how, next)) => {
                    total = total.iter().map(|&j| if j < 0 { -1 } else { m[j as usize] }).collect();
                    drawn.push(how);
                    applied += 1;
                    match next {
                        Some(c) => clicked = c,
                        None => {
                            gone = true;
                            if applied < delta.unsigned_abs() as usize {
                                stopped = Some("nothing left here to remove".into());
                            }
                            break;
                        }
                    }
                }
                Err(e) => {
                    *self = before;
                    if applied == 0 {
                        *self = start;
                        return Err(e);
                    }
                    stopped = Some(e.0);
                    break;
                }
            }
        }
        // A bulge's clicked nucleotide is its paired neighbour; the result is the bulge.
        let own = if kind == "bulge" { None } else { usize::try_from(total[nt]).ok() };
        let nt_after = own.or((!gone).then_some(clicked)).or_else(|| {
            // The clicked one went: its nearest survivor on its strand.
            let near = |k: usize| {
                usize::try_from(total[k]).ok().filter(|&j| self.strand_of[j] == site.strand)
            };
            (1..n0).find_map(|d| {
                nt.checked_add(d)
                    .filter(|&k| k < n0)
                    .and_then(near)
                    .or_else(|| nt.checked_sub(d).and_then(near))
            })
        });
        let length_after = nt_after.and_then(|a| match self.describe(a).ok()?.kind {
            SiteKind::Pair { helix_pairs, .. } => Some(helix_pairs),
            SiteKind::Unpaired { run } => Some(run),
            SiteKind::Fixed(_) => None,
        });
        Ok(Outcome {
            kind: if kind == "bulge" { "nt" } else { kind },
            applied,
            stopped,
            map: total,
            nt_after,
            length_before,
            length_after,
            drawn,
            released,
        })
    }

    /// One pair added after `c`'s pair along `c`'s strand, or `c`'s pair removed. Returns the
    /// step's map, how it was drawn, and the nucleotide the next step acts on.
    fn pair_step(
        &mut self,
        c: usize,
        add: bool,
        bases: Option<&str>,
    ) -> std::result::Result<(Vec<i64>, &'static str, Option<usize>), Refused> {
        let p = partners(&self.structure);
        let q = p[c].ok_or_else(|| Refused(format!("nucleotide {c} is not in a stem pair")))?;
        if self.fixed[c].is_some() || self.fixed[q].is_some() {
            return Err(Refused(
                self.fixed[c].clone().or_else(|| self.fixed[q].clone()).unwrap_or_default(),
            ));
        }
        let (lo, hi) = (c.min(q), c.max(q));
        let f = |i: usize| self.rows[i].f;
        if add {
            let (bc, bq) = pair_bases(bases, self.bases[c], self.bases[q]);
            // The new pair: one nucleotide after c, one before q.
            let (new_c_slot, new_q_slot) = (c + 1, q);
            // The place it takes: the pair inside it.
            let (s5, s3, motion, fc, fq) = if c < q {
                // Enclosed by (c, q). Its place is (c + 1, q - 1) if that is a pair of the
                // helix; otherwise (the innermost pair) one step inward of (c, q).
                if p[c + 1] == Some(q - 1) && c + 1 < q - 1 {
                    let m = step(&f(c + 1), false);
                    (c + 1, q - 1, m, f(c + 1), f(q - 1))
                } else {
                    let m = step(&f(c), false);
                    (c + 1, q - 1, m, m.frame(&f(c)), m.frame(&f(q)))
                }
            } else {
                // Enclosing (q, c): it takes (q, c)'s place and (q, c) moves inward.
                let m = step(&f(q), false);
                (q, c, m, f(c), f(q))
            };
            let moved: Vec<usize> = (s5..=s3).collect();
            self.check_groups(&moved, &[])?;
            let (strand_c, strand_q) = (self.strand_of[c], self.strand_of[q]);
            let (char_c, char_q) = if c < q { ('(', ')') } else { (')', '(') };
            let tail_c = self.rows[c].tail.clone();
            let tail_q = self.rows[q].tail.clone();
            let ins = vec![
                Insert {
                    slot: new_c_slot,
                    cell: self.cell_of[c],
                    strand: strand_c,
                    base: bc,
                    db: char_c,
                    f: fc,
                    tail: tail_c,
                },
                Insert {
                    slot: new_q_slot,
                    cell: self.cell_of[q],
                    strand: strand_q,
                    base: bq,
                    db: char_q,
                    f: fq,
                    tail: tail_q,
                },
            ];
            let m = self.apply(&[], &ins, Some((motion, &moved)), &[], Some((c, q)))?;
            // The clicked nucleotide in the new numbering: a partner before it moved it up one.
            let next = usize::try_from(m[c]).ok();
            Ok((m, "helix", next))
        } else {
            let run = self.helix_run(&p, c);
            if run.len() == 1 {
                let sandwiched = lo > 0
                    && hi + 1 < p.len()
                    && [lo - 1, lo + 1, hi - 1, hi + 1].iter().all(|&k| p[k].is_some());
                if !sandwiched {
                    return Err(Refused("a helix's last pair cannot be removed".into()));
                }
            }
            if self.strand_lengths()[self.strand_of[c]] <= 1
                || self.strand_lengths()[self.strand_of[q]] <= 1
            {
                return Err(Refused("the edit would leave a strand empty".into()));
            }
            let inside_paired = hi > lo + 2 && p[lo + 1] == Some(hi - 1);
            let motion = if inside_paired { step(&f(lo + 1), true) } else { step(&f(lo), true) };
            let moved: Vec<usize> = (lo + 1..hi).collect();
            self.check_groups(&moved, &[lo, hi])?;
            // The next step removes the pair now in this one's place along c's strand: c + 1's
            // if it is of this helix, else c - 1's (as pyFuRNAce keeps the clicked offset).
            let in_run = |k: usize| p[k].is_some_and(|j| run.contains(&k.min(j)));
            let next_old = [c + 1, c.wrapping_sub(1)]
                .into_iter()
                .find(|&k| k < p.len() && k != lo && k != hi && in_run(k) && self.same_cell(c, k));
            let m = self.apply(&[lo, hi], &[], Some((motion, &moved)), &[], None)?;
            let next = next_old.and_then(|k| usize::try_from(m[k]).ok());
            Ok((m, "helix", next))
        }
    }

    /// One linker nucleotide added after `c`, or `c` removed.
    /// One unpaired nucleotide inserted after the paired `c` along its strand: a bulge in its
    /// helix, or a spacer before whatever follows `c`. It sits flipped out of the helix, away
    /// from the axis, one ideal step from `c` and from `c + 1` when they are close enough for
    /// that ([`arc_run`]), else on the line between them; after a strand's 3' end, one helical
    /// step on. Nothing else moves. Returns the step's map, how it was drawn, and the new
    /// nucleotide.
    fn bulge_step(
        &mut self,
        c: usize,
        bases: Option<&str>,
    ) -> std::result::Result<(Vec<i64>, &'static str, Option<usize>), Refused> {
        if let Some(why) = &self.fixed[c] {
            return Err(Refused(why.clone()));
        }
        let next = self.linked(c).then_some(c + 1);
        if let Some(why) = next.and_then(|d| self.fixed[d].clone()) {
            return Err(Refused(format!("the nucleotide after it is in a fixed motif: {why}")));
        }
        for (label, g) in self.rigid_groups() {
            if g.contains(&c) && next.is_some_and(|d| g.contains(&d)) {
                return Err(Refused(format!("the edit would change {label}")));
            }
        }
        let fc = self.rows[c].f;
        let f_new = match next {
            Some(d) => {
                let fd = self.rows[d].f;
                let axis = |fr: &Frame| {
                    let a = mat_vec(&fr.basis(), STEP_AXIS_POINT_OXU);
                    [0, 1, 2].map(|i| fr.x[i] + a[i])
                };
                let (ac, ad) = (axis(&fc), axis(&fd));
                let mid = [0, 1, 2].map(|i| 0.5 * (fc.x[i] + fd.x[i]));
                let out = sub(mid, [0, 1, 2].map(|i| 0.5 * (ac[i] + ad[i])));
                let toward = [0, 1, 2].map(|i| mid[i] + out[i]);
                flipped_out(arc_run(&fc, &fd, 1, &[toward])[0], sub(fd.x, fc.x), out)
            }
            None => step(&fc, false).frame(&fc),
        };
        let base = bases.and_then(|b| b.chars().next()).unwrap_or(self.bases[c]);
        let ins = Insert {
            slot: c + 1,
            cell: self.cell_of[c],
            strand: self.strand_of[c],
            base,
            db: '.',
            f: f_new,
            tail: self.rows[c].tail.clone(),
        };
        let m = self.apply(&[], &[ins], None, &[], None)?;
        let new = usize::try_from(m[c]).ok().map(|k| k + 1);
        Ok((m, "bulge", new))
    }

    /// Whether the unpaired `c` is a one-nucleotide bulge: its two neighbors on its strand
    /// pair with consecutive nucleotides of one strand, so without it the two pairs stack.
    fn is_bulge(&self, p: &[Option<usize>], c: usize) -> bool {
        c >= 1
            && self.linked(c - 1)
            && self.linked(c)
            && match (p[c - 1], p[c + 1]) {
                (Some(a), Some(b)) => a == b + 1 && self.linked(b),
                _ => false,
            }
    }

    fn nt_step(
        &mut self,
        c: usize,
        add: bool,
        bases: Option<&str>,
    ) -> std::result::Result<(Vec<i64>, &'static str, Option<usize>), Refused> {
        let p = partners(&self.structure);
        if let Some(why) = &self.fixed[c] {
            return Err(Refused(why.clone()));
        }
        let run = self.unpaired_run(&p, c);
        if !add && run.len() <= 1 && self.is_bulge(&p, c) {
            // A one-nucleotide bulge goes and its flanking pairs stack again; nothing moves.
            self.check_groups(&[], &[c])?;
            let m = self.apply(&[c], &[], None, &[], None)?;
            return Ok((m, "bulge", None));
        }
        if !add && run.len() <= 1 {
            return Err(Refused("a linker's last nucleotide cannot be removed".into()));
        }
        if !add && self.strand_lengths()[self.strand_of[c]] <= 1 {
            return Err(Refused("the edit would leave a strand empty".into()));
        }
        let n = self.rows.len();
        let f = |i: usize| self.rows[i].f;
        // The loop's open steps, `a` meaning the step from a to a + 1 (a = -1: before the start).
        let open = self.open_steps(&p, c);
        // (cost, forward?, a)
        let best = open
            .iter()
            .map(|&a| {
                let ci = c as i64;
                if add {
                    if a >= ci {
                        (a - ci, true, a)
                    } else {
                        (ci - a, false, a)
                    }
                } else if a >= ci {
                    (a - ci, true, a)
                } else {
                    (ci - 1 - a, false, a)
                }
            })
            .min_by_key(|&(cost, fwd, _)| (cost, !fwd));
        let base = bases.and_then(|b| b.chars().next()).unwrap_or(self.bases[c]);
        let tail = self.rows[c].tail.clone();
        let strand = self.strand_of[c];
        if let Some((_, fwd, a)) = best {
            let (motion, moved, new_f): (Motion, Vec<usize>, Option<Frame>) = if add {
                if fwd {
                    let m = step(&f(c), false);
                    let moved = ((c + 1)..=(a as usize)).filter(|&k| k < n).collect();
                    (m, moved, Some(m.frame(&f(c))))
                } else {
                    let m = step(&f(c + 1), true);
                    ((m), ((a + 1) as usize..=c).collect(), Some(m.frame(&f(c + 1))))
                }
            } else if fwd {
                // c goes; c + 1 .. a close up by one step backward.
                if a as usize > c {
                    (step(&f(c + 1), true), ((c + 1)..=(a as usize)).collect(), None)
                } else {
                    (identity(), Vec::new(), None)
                }
            } else if c >= 1 && ((a + 1) as usize) < c {
                (step(&f(c - 1), false), ((a + 1) as usize..c).collect(), None)
            } else {
                (identity(), Vec::new(), None)
            };
            let removed: Vec<usize> = if add { Vec::new() } else { vec![c] };
            self.check_groups(&moved, &removed)?;
            let ins: Vec<Insert> = new_f
                .map(|nf| Insert {
                    slot: c + 1,
                    cell: self.cell_of[c],
                    strand,
                    base,
                    db: '.',
                    f: nf,
                    tail: tail.clone(),
                })
                .into_iter()
                .collect();
            let m = self.apply(&removed, &ins, Some((motion, &moved)), &[], None)?;
            let next = if add { usize::try_from(m[c]).ok() } else { self.next_in_run(&run, c, &m) };
            return Ok((m, "chain", next));
        }
        // No open step: redraw the run between its two flanking nucleotides.
        let (first, last) = (run[0], run[run.len() - 1]);
        let (l, r) = (first - 1, last + 1);
        let k_new = run.len() + usize::from(add) - usize::from(!add);
        let frames = arc_run(&f(l), &f(r), k_new, &run.iter().map(|&k| f(k).x).collect::<Vec<_>>());
        // The run's nucleotides after the edit, in order, by their old index (None: the new one).
        let mut members: Vec<Option<usize>> = Vec::new();
        for &k in &run {
            if !add && k == c {
                continue;
            }
            members.push(Some(k));
            if add && k == c {
                members.push(None);
            }
        }
        let mut redraw = Vec::new();
        let mut new_f = None;
        for (m, fr) in members.iter().zip(&frames) {
            match m {
                Some(k) => redraw.push((*k, *fr)),
                None => new_f = Some(*fr),
            }
        }
        let removed: Vec<usize> = if add { Vec::new() } else { vec![c] };
        let touched: Vec<usize> = run.clone();
        self.check_groups(&[], &touched)?;
        let ins: Vec<Insert> = new_f
            .map(|nf| Insert {
                slot: c + 1,
                cell: self.cell_of[c],
                strand,
                base,
                db: '.',
                f: nf,
                tail,
            })
            .into_iter()
            .collect();
        let m = self.apply(&removed, &ins, None, &redraw, None)?;
        let next = if add { usize::try_from(m[c]).ok() } else { self.next_in_run(&run, c, &m) };
        Ok((m, "run", next))
    }

    /// After removing linker nucleotide `c` of `run`: where the clicked place is now (the one
    /// after it in its run and cell, else the one before), in the new numbering `m`.
    fn next_in_run(&self, run: &[usize], c: usize, m: &[i64]) -> Option<usize> {
        [c + 1, c.wrapping_sub(1)]
            .into_iter()
            .find(|&k| run.contains(&k) && k != c && self.cell_of.get(k) == self.cell_of.get(c))
            .and_then(|k| usize::try_from(m[k]).ok())
    }

    /// The open steps of the loop `c` sits in: nicks, strand ends, and steps drawn at least
    /// [`OPEN_STEP_OXU`] long. `a` stands for the step from `a` to `a + 1`; -1 and `n - 1` are
    /// the design's two ends, open in the exterior loop.
    fn open_steps(&self, p: &[Option<usize>], c: usize) -> Vec<i64> {
        let n = self.rows.len();
        // The innermost pair enclosing c.
        let mut stack: Vec<usize> = Vec::new();
        let mut closer = None;
        for i in 0..=c {
            match p[i] {
                Some(j) if j > i => stack.push(i),
                Some(_) => {
                    stack.pop();
                }
                None => {}
            }
            if i == c {
                closer = stack.last().copied();
            }
        }
        let (start, end): (i64, i64) = match closer {
            Some(i) => (i as i64, p[i].map_or(n as i64, |j| j as i64)),
            None => (-1, n as i64),
        };
        let mut out = Vec::new();
        let mut cur = start;
        loop {
            let nxt = cur + 1;
            let open = cur < 0
                || nxt >= n as i64
                || !self.linked(cur as usize)
                || dist(self.rows[cur as usize].f.x, self.rows[nxt as usize].f.x) >= OPEN_STEP_OXU;
            if open {
                out.push(cur);
            }
            if nxt >= end {
                break;
            }
            let k = nxt as usize;
            cur = match p[k] {
                Some(j) if j > k => j as i64,
                _ => nxt,
            };
        }
        out
    }

    /// Refuse an edit that would move part of a locked motif or of a ligand's pocket
    /// (`moved`), or change any of it (`touched`).
    fn check_groups(&self, moved: &[usize], touched: &[usize]) -> std::result::Result<(), Refused> {
        let mv: BTreeSet<usize> = moved.iter().copied().collect();
        let tc: BTreeSet<usize> = touched.iter().copied().collect();
        for (k, (label, g)) in self.rigid_groups().into_iter().enumerate() {
            if g.iter().any(|x| tc.contains(x)) {
                return Err(Refused(format!("the edit would change {label}")));
            }
            // A lock carrying its own shape is caged to it, so moving part of its drawing only
            // gives the relax a start to close from, as pyFuRNAce's own redraw does.
            let inside = g.iter().filter(|x| mv.contains(x)).count();
            if inside > 0 && inside < g.len() && !self.lock_has_shape(k) {
                return Err(Refused(format!("the edit would move part of {label}")));
            }
        }
        Ok(())
    }

    /// Whether lock `k` carries its own shape (`coords_nm`), as a pyFuRNAce cell carried by a
    /// native edit does; an import's lock is its structure as read, and has none.
    fn lock_has_shape(&self, k: usize) -> bool {
        self.locks.as_ref().is_some_and(|(_, t)| {
            array_of(t, "lock").get(k).is_some_and(|e| {
                let (s, c) = (
                    ints(e.get("sites")).len(),
                    e.get("coords_nm").and_then(toml::Value::as_array),
                );
                c.is_some_and(|c| c.len() == s && s > 0)
            })
        })
    }

    /// Whether lock `k` (0-based, as in the locks file) is a pyFuRNAce `Stem` or `Dovetail` cell.
    fn is_length_lock(&self, k: usize) -> bool {
        self.locks.as_ref().is_some_and(|(_, t)| {
            array_of(t, "lock").get(k).is_some_and(|e| {
                matches!(e.get("motif").and_then(toml::Value::as_str), Some("Stem" | "Dovetail"))
            })
        })
    }

    /// Take out the stem or dovetail lock holding `nt`, if any, and say which it was.
    fn release_length_lock(&mut self, nt: usize) -> Option<String> {
        let k = (0..self.rigid_groups().len())
            .find(|&k| self.is_length_lock(k) && self.rigid_groups()[k].1.contains(&nt))?;
        let label = self.rigid_groups()[k].0.clone();
        let (_, t) = self.locks.as_mut()?;
        t.get_mut("lock").and_then(toml::Value::as_array_mut)?.remove(k);
        Some(label)
    }

    /// Locked motifs and ligand pockets: sets that move together or not at all.
    fn rigid_groups(&self) -> Vec<(String, Vec<usize>)> {
        let mut out = Vec::new();
        if let Some((_, t)) = &self.locks {
            for (k, e) in array_of(t, "lock").iter().enumerate() {
                let sites = ints(e.get("sites"));
                let what =
                    e.get("reason").and_then(toml::Value::as_str).unwrap_or("a locked motif");
                out.push((format!("lock {} ({what})", k + 1), sites));
            }
        }
        if let Some(m) = &self.manifest {
            for e in array_of(m, "ligand") {
                let name = e.get("name").and_then(toml::Value::as_str).unwrap_or("?");
                out.push((format!("ligand {name}'s pocket"), ints(e.get("carry_by"))));
            }
        }
        out
    }

    /// Apply one step: `removed` go, `ins` are inserted before the old nucleotide at their
    /// slot, `moved` take `motion`, `redraw` take new frames, and a new pair copies the traps of
    /// the pair `copy_traps_of`. Returns the old-to-new map.
    fn apply(
        &mut self,
        removed: &[usize],
        ins: &[Insert],
        motion: Option<(Motion, &[usize])>,
        redraw: &[(usize, Frame)],
        copy_traps_of: Option<(usize, usize)>,
    ) -> std::result::Result<Vec<i64>, Refused> {
        let n = self.rows.len();
        let gone: BTreeSet<usize> = removed.iter().copied().collect();
        let mv: BTreeSet<usize> =
            motion.map(|(_, m)| m.iter().copied().collect()).unwrap_or_default();
        let redraw: HashMap<usize, Frame> = redraw.iter().copied().collect();
        let mut by_slot: HashMap<usize, Vec<&Insert>> = HashMap::new();
        for x in ins {
            by_slot.entry(x.slot).or_default().push(x);
        }
        let mut map = vec![-1i64; n];
        let (mut bases, mut strand_of, mut rows, mut structure, mut fixed) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut cell_of = Vec::new();
        // (slot, new index) of each inserted nucleotide.
        let mut new_index: Vec<(usize, usize)> = Vec::new();
        let push_new = |x: &Insert,
                        bases: &mut Vec<char>,
                        strand_of: &mut Vec<usize>,
                        rows: &mut Vec<Row>,
                        structure: &mut Vec<char>,
                        fixed: &mut Vec<Option<String>>| {
            bases.push(x.base);
            strand_of.push(x.strand);
            rows.push(Row { f: x.f, tail: x.tail.clone() });
            structure.push(x.db);
            fixed.push(None);
        };
        for k in 0..=n {
            if let Some(xs) = by_slot.get(&k) {
                for x in xs {
                    new_index.push((x.slot, rows.len()));
                    cell_of.push(x.cell);
                    push_new(x, &mut bases, &mut strand_of, &mut rows, &mut structure, &mut fixed);
                }
            }
            if k == n {
                break;
            }
            if gone.contains(&k) {
                continue;
            }
            map[k] = rows.len() as i64;
            let mut row = self.rows[k].clone();
            if let Some((m, _)) = motion.filter(|_| mv.contains(&k)) {
                row.f = m.frame(&row.f);
            }
            if let Some(fr) = redraw.get(&k) {
                row.f = *fr;
            }
            bases.push(self.bases[k]);
            strand_of.push(self.strand_of[k]);
            rows.push(row);
            structure.push(self.structure[k]);
            fixed.push(self.fixed[k].clone());
            cell_of.push(self.cell_of[k]);
        }
        // Side files first, while the old state is at hand.
        let motion_mv = motion.map(|(m, _)| m);
        if let Some(segs) = &mut self.forces {
            let mut out = Vec::new();
            for s in segs.drain(..) {
                match s {
                    ForceSeg::Trap { lines, particle, reference, after } => {
                        let (a, b) = (map[particle], map[reference]);
                        if a < 0 || b < 0 {
                            continue;
                        }
                        let copy = copy_traps_of.filter(|&(c, q)| {
                            (particle, reference) == (c, q) || (particle, reference) == (q, c)
                        });
                        out.push(ForceSeg::Trap {
                            lines: lines.clone(),
                            particle: a as usize,
                            reference: b as usize,
                            after: after.clone(),
                        });
                        if let Some((c, q)) = copy {
                            // The new pair's own trap, same parameters, this direction: its
                            // nucleotide on c's strand came in after c, its partner before q.
                            let at =
                                |slot: usize| new_index.iter().find(|x| x.0 == slot).map(|x| x.1);
                            if let (Some(nc), Some(nq)) = (at(c + 1), at(q)) {
                                let (pa, pb) = if particle == c { (nc, nq) } else { (nq, nc) };
                                out.push(ForceSeg::Trap {
                                    lines,
                                    particle: pa,
                                    reference: pb,
                                    after,
                                });
                            }
                        }
                    }
                    t @ ForceSeg::Text(_) => out.push(t),
                }
            }
            *segs = out;
        }
        // A ligand moves with its pocket (read before the manifest is renumbered).
        if let (Some(lig), Some(m), Some(mo)) = (&mut self.ligands, &self.manifest, motion_mv) {
            for e in array_of(m, "ligand") {
                let carry = ints(e.get("carry_by"));
                if carry.is_empty() || !carry.iter().all(|x| mv.contains(x)) {
                    continue;
                }
                let chain = e.get("chain").and_then(toml::Value::as_str).unwrap_or("");
                let number = e.get("number").and_then(toml::Value::as_integer).unwrap_or(i64::MIN);
                for l in lig.iter_mut().filter(|l| l.starts_with("HETATM") || l.starts_with("ATOM"))
                {
                    let here = l.get(21..22).map(str::trim) == Some(chain)
                        && l.get(22..26).and_then(|x| x.trim().parse::<i64>().ok()) == Some(number);
                    if here {
                        *l = move_pdb_atom(l, &mo);
                    }
                }
            }
        }
        if let Some(pk) = &mut self.pk_line {
            *pk = remap_tuples(pk, &map);
        }
        if let Some((_, t)) = &mut self.locks {
            remap_locks(t, &map);
        }
        if let Some(m) = &mut self.manifest {
            let fresh: Vec<usize> = new_index.iter().map(|x| x.1).collect();
            remap_manifest(m, &map, &fresh, &bases, &strand_of);
        }
        for af in &mut self.atom_files {
            let mut atoms = Vec::new();
            for (i, line) in af.atoms.drain(..) {
                let j = map[i];
                if j < 0 {
                    continue;
                }
                let moved = mv.contains(&i).then_some(motion_mv).flatten();
                atoms.push((j as usize, pdb_line(&line, j as usize, moved)));
            }
            af.atoms = atoms;
        }
        self.bases = bases;
        self.strand_of = strand_of;
        self.rows = rows;
        self.structure = structure;
        self.fixed = fixed;
        self.cell_of = cell_of;
        Ok(map)
    }

    /// Write the design into `dir` as `name`: `.dat`, `.txt`, and every other file it was read
    /// with (`.top`, `_forces.txt`, the locks, an import's manifest and atom files). No `.json`:
    /// pyFuRNAce's own export cannot be edited here, and its caged cells go to the locks file.
    ///
    /// # Errors
    /// A failed write.
    pub fn write(&self, dir: &Path, name: &str) -> Result<Vec<PathBuf>> {
        std::fs::create_dir_all(dir).map_err(|e| Error::io(dir, e))?;
        let p = |suffix: &str| dir.join(format!("{name}{suffix}"));
        let mut written = Vec::new();
        let mut put = |path: PathBuf, text: String| -> Result<()> {
            std::fs::write(&path, text).map_err(|e| Error::io(&path, e))?;
            written.push(path);
            Ok(())
        };
        // .dat
        let mut s = String::new();
        for h in &self.dat_head {
            let _ = writeln!(s, "{h}");
        }
        for r in &self.rows {
            if let Some(l) = self.line_as_read(r) {
                let _ = writeln!(s, "{l}");
            } else {
                let v = [r.f.x, r.f.a1, r.f.a3].concat();
                let body: Vec<String> = v.iter().map(|x| format!("{x}")).collect();
                if r.tail.is_empty() {
                    let _ = writeln!(s, "{}", body.join(" "));
                } else {
                    let _ = writeln!(s, "{} {}", body.join(" "), r.tail);
                }
            }
        }
        put(p(".dat"), s)?;
        let lengths = self.strand_lengths();
        let with_breaks = |chars: &[char]| {
            let mut out = String::new();
            let mut at = 0;
            for (k, &l) in lengths.iter().enumerate() {
                if k > 0 {
                    out.push('&');
                }
                out.extend(&chars[at..at + l]);
                at += l;
            }
            out
        };
        // .top
        if let Some(suffix) = &self.top_suffix {
            let mut t = format!("{} {} {suffix}\n", self.bases.len(), lengths.len());
            let mut at = 0;
            for (k, &l) in lengths.iter().enumerate() {
                let seq: String = self.bases[at..at + l].iter().collect();
                at += l;
                if self.strand_attrs[k].is_empty() {
                    let _ = writeln!(t, "{seq}");
                } else {
                    let _ = writeln!(t, "{seq} {}", self.strand_attrs[k]);
                }
            }
            put(p(".top"), t)?;
        }
        // .txt
        let title = if self.txt_title.starts_with('>') {
            format!(">{name}")
        } else {
            self.txt_title.clone()
        };
        let mut t = format!(
            "{title}\nSequence:\n{}\nStructure:\n{}\n",
            with_breaks(&self.bases),
            with_breaks(&self.structure)
        );
        if let Some(pk) = &self.pk_line {
            let _ = writeln!(t, "Pseudoknots info:\n{pk}");
        }
        put(p(".txt"), t)?;
        // _forces.txt
        if let Some(segs) = &self.forces {
            let mut f = String::new();
            for sgm in segs {
                match sgm {
                    ForceSeg::Text(x) => f.push_str(x),
                    ForceSeg::Trap { lines, particle, reference, after } => {
                        f.push_str("{\n");
                        for l in lines {
                            let k = l.trim_start();
                            if k.starts_with("ref_particle") {
                                let _ = writeln!(f, "ref_particle = {reference}");
                            } else if k.starts_with("particle") {
                                let _ = writeln!(f, "particle = {particle}");
                            } else {
                                let _ = writeln!(f, "{l}");
                            }
                        }
                        f.push_str("}\n");
                        f.push_str(after);
                    }
                }
            }
            put(p("_forces.txt"), f)?;
        }
        if let Some((head, table)) = &self.locks {
            let body =
                toml::to_string(table).map_err(|e| Error::Inconsistent(format!("locks: {e}")))?;
            put(p(".locks.toml"), format!("{head}{body}"))?;
        }
        if let Some(m) = &self.manifest {
            let body =
                toml::to_string(m).map_err(|e| Error::Inconsistent(format!("manifest: {e}")))?;
            put(p(".import.toml"), body)?;
        }
        for af in &self.atom_files {
            let mut a = String::new();
            for r in &af.remarks {
                let _ = writeln!(a, "{r}");
            }
            let mut atoms = af.atoms.clone();
            atoms.sort_by_key(|(i, _)| *i);
            for (_, l) in atoms {
                let _ = writeln!(a, "{l}");
            }
            put(p(af.path_ext), a)?;
        }
        if let Some(lines) = &self.ligands {
            let mut a = String::new();
            for l in lines {
                let _ = writeln!(a, "{l}");
            }
            put(p(".ligands.pdb"), a)?;
        }
        Ok(written)
    }

    /// The line read where `r` is drawn, with its tail, if one was.
    fn line_as_read(&self, r: &Row) -> Option<&str> {
        let same = |a: &Frame| {
            [(a.x, r.f.x), (a.a1, r.f.a1), (a.a3, r.f.a3)]
                .iter()
                .all(|(u, v)| (0..3).all(|i| (u[i] - v[i]).abs() <= SAME_FRAME_OXU))
        };
        let from = self.read_lines.partition_point(|x| x.0.x[0] < r.f.x[0] - SAME_FRAME_OXU);
        self.read_lines[from..]
            .iter()
            .take_while(|x| x.0.x[0] <= r.f.x[0] + SAME_FRAME_OXU)
            .find(|x| x.1 == r.tail && same(&x.0))
            .map(|x| x.2.as_str())
    }

    /// The nucleotides no edit may change, and why.
    fn fixed_sites(
        &self,
        txt: &Path,
        export: Option<&crate::io::DesignExport>,
    ) -> Vec<Option<String>> {
        let n = self.rows.len();
        let mut fixed: Vec<Option<String>> = vec![None; n];
        let mut set = |i: usize, why: &str| {
            if i < n && fixed[i].is_none() {
                fixed[i] = Some(why.to_string());
            }
        };
        // Kissing-loop halves: every range in the pseudoknot table.
        if let Some(pk) = &self.pk_line {
            for (a, b) in tuples(pk) {
                for i in a..=b.min(n.saturating_sub(1)) {
                    set(i, "a kissing-loop half is a fixed motif");
                }
            }
        }
        // Alpha kissing-loop bulges.
        if let Ok(pkf) = crate::io::read_pseudoknots(txt) {
            let stems = self.stem_pairs();
            for unit in crate::model::kissing_loop::akl_units(n, &stems, &pkf.kissing_loops) {
                for i in unit {
                    set(i, "an alpha kissing loop's bulge is a fixed motif");
                }
            }
        }
        // Locked motifs. A pyFuRNAce stem or dovetail cell locked only because its pairing is off
        // is still a length: editing it releases the lock ([`Self::release_length_lock`]).
        for (k, (label, g)) in self.rigid_groups().into_iter().enumerate() {
            if label.starts_with("lock") && !self.is_length_lock(k) {
                for i in g {
                    set(i, &format!("{label} is locked"));
                }
            }
        }
        // Hairpin loops: a loop closed by a pair with no branch inside is its cap.
        let p = partners(&self.structure);
        for (i, j) in self.stem_pairs() {
            let inner = i + 1..j;
            if inner.clone().all(|k| p[k].is_none()) {
                for k in inner {
                    set(k, "a hairpin loop is its helix's cap, a fixed motif");
                }
            }
        }
        // What pyFuRNAce declares: only stems, dovetails and plain motifs' unpaired strands
        // have a length.
        if let Some(e) = export {
            for cell in &e.cells {
                match cell.motif_type.as_str() {
                    "Stem" | "Dovetail" => {}
                    "Motif" if cell.lock_coords => {
                        for &i in &cell.sites {
                            set(i, "this motif's geometry is locked");
                        }
                    }
                    "Motif" => {
                        for &(a, b) in &cell.pairs {
                            for k in [a, b] {
                                if let Some(&i) = cell.sites.get(k) {
                                    set(i, "this strand is paired inside its motif");
                                }
                            }
                        }
                    }
                    t => {
                        for &i in &cell.sites {
                            set(i, &format!("a {t} is a fixed motif"));
                        }
                    }
                }
            }
        }
        fixed
    }
}

/// A nucleotide an edit adds, before the old nucleotide at `slot`.
#[derive(Debug, Clone)]
struct Insert {
    slot: usize,
    /// The pyFuRNAce cell it joins: its neighbor's.
    cell: Option<usize>,
    strand: usize,
    base: char,
    db: char,
    f: Frame,
    tail: String,
}

fn identity() -> Motion {
    Motion { r: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [0.0; 3] }
}

/// The partner of each nucleotide in the structure's round brackets.
#[must_use]
pub fn partners(structure: &[char]) -> Vec<Option<usize>> {
    let mut p = vec![None; structure.len()];
    let mut stack = Vec::new();
    for (i, &c) in structure.iter().enumerate() {
        match c {
            '(' => stack.push(i),
            ')' => {
                if let Some(j) = stack.pop() {
                    p[i] = Some(j);
                    p[j] = Some(i);
                }
            }
            _ => {}
        }
    }
    p
}

/// Each nucleotide's pseudoknot partner (`[]`, `{}`, `<>`): a kissing loop's pairs.
#[must_use]
pub fn pseudoknot_partners(structure: &[char]) -> Vec<Option<usize>> {
    let mut p = vec![None; structure.len()];
    for (open, close) in [('[', ']'), ('{', '}'), ('<', '>')] {
        let mut stack = Vec::new();
        for (i, &c) in structure.iter().enumerate() {
            if c == open {
                stack.push(i);
            } else if c == close {
                if let Some(j) = stack.pop() {
                    p[i] = Some(j);
                    p[j] = Some(i);
                }
            }
        }
    }
    p
}

/// The bases of a new pair: the clicked strand's then its partner's.
fn pair_bases(bases: Option<&str>, here: char, there: char) -> (char, char) {
    let comp = |b: char| match b.to_ascii_uppercase() {
        'A' => 'U',
        'U' | 'T' => 'A',
        'G' => 'C',
        'C' => 'G',
        _ => 'N',
    };
    match bases.map(|b| b.chars().collect::<Vec<_>>()) {
        Some(v) if v.len() >= 2 => (v[0], v[1]),
        Some(v) if v.len() == 1 => (v[0], comp(v[0])),
        _ => (here, there),
    }
}

/// `f` with its base turned out of the helix: `a1` along `out` (made perpendicular to the
/// strand's `chord`), `a3` along the chord. `f` unchanged when `out` has no such part.
fn flipped_out(f: Frame, chord: Vec3, out: Vec3) -> Frame {
    let e = unit(chord);
    let a1 = sub(out, scale(e, dot(out, e)));
    if norm(a1) < 1e-9 || norm(chord) < 1e-9 {
        return f;
    }
    let a1 = unit(a1);
    let a3 = unit(sub(chord, scale(a1, dot(chord, a1))));
    Frame { x: f.x, a1, a3 }
}

/// `k` frames spaced along an arc from `l` to `r` (not including them), each step the ideal
/// backbone step when the anchors are close enough for that, else evenly on the straight line.
/// The arc bulges toward where the run was drawn (`old`); orientations interpolate.
fn arc_run(l: &Frame, r: &Frame, k: usize, old: &[Vec3]) -> Vec<Frame> {
    let s = ideal_step_oxu();
    let chord = sub(r.x, l.x);
    let d = norm(chord);
    let steps = (k + 1) as f64;
    let e1 = if d > 1e-12 { scale(chord, 1.0 / d) } else { [1.0, 0.0, 0.0] };
    let mid = [0, 1, 2].map(|i| 0.5 * (l.x[i] + r.x[i]));
    let bulge = {
        let g = if old.is_empty() {
            mid
        } else {
            [0, 1, 2].map(|i| old.iter().map(|p| p[i]).sum::<f64>() / old.len() as f64)
        };
        let v = sub(g, mid);
        let v = sub(v, scale(e1, dot(v, e1)));
        if norm(v) > 1e-6 {
            unit(v)
        } else {
            let a = sub(l.a1, scale(e1, dot(l.a1, e1)));
            if norm(a) > 1e-6 {
                unit(a)
            } else {
                unit(perpendicular(e1))
            }
        }
    };
    let (ql, qr) = (quat_of(&l.basis()), quat_of(&r.basis()));
    let frame_at = |m: usize, x: Vec3| {
        let b = mat_of(slerp(ql, qr, m as f64 / steps));
        Frame { x, a1: [b[0][0], b[1][0], b[2][0]], a3: [b[0][2], b[1][2], b[2][2]] }
    };
    if d >= steps * s * (1.0 - 1e-12) || k == 0 {
        return (1..=k)
            .map(|m| frame_at(m, [0, 1, 2].map(|i| l.x[i] + chord[i] * m as f64 / steps)))
            .collect();
    }
    // Equal chords s: sin(steps phi / 2) / sin(phi / 2) = d / s, phi in (0, 2 pi / steps).
    let target = d / s;
    let g = |phi: f64| (steps * phi / 2.0).sin() / (phi / 2.0).sin() - target;
    let (mut lo, mut hi) = (1e-9, 2.0 * std::f64::consts::PI / steps - 1e-12);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if g(m) > 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    let phi = 0.5 * (lo + hi);
    let rad = s / (2.0 * (phi / 2.0).sin());
    let big = steps * phi;
    let centre = [0, 1, 2].map(|i| mid[i] - bulge[i] * rad * (big / 2.0).cos());
    let th0 = std::f64::consts::FRAC_PI_2 + big / 2.0;
    (1..=k)
        .map(|m| {
            let th = th0 - m as f64 * phi;
            let x = [0, 1, 2].map(|i| centre[i] + rad * (th.cos() * e1[i] + th.sin() * bulge[i]));
            frame_at(m, x)
        })
        .collect()
}

fn parse_forces(text: &str, n: usize, path: &Path) -> Result<Vec<ForceSeg>> {
    let mut segs = Vec::new();
    let mut rest = text;
    while let Some(a) = rest.find('{') {
        if a > 0 {
            segs.push(ForceSeg::Text(rest[..a].to_string()));
        }
        let Some(b) = rest[a..].find('}') else {
            return Err(Error::Format {
                path: path.to_path_buf(),
                msg: "an unclosed block".into(),
            });
        };
        let body = &rest[a + 1..a + b];
        let lines: Vec<String> =
            body.lines().filter(|l| !l.trim().is_empty()).map(str::to_string).collect();
        let val = |key: &str| {
            lines.iter().find_map(|l| {
                let (k, v) = l.split_once('=')?;
                (k.trim() == key).then(|| v.trim().parse::<usize>().ok()).flatten()
            })
        };
        let raw = rest[a..=a + b].to_string();
        rest = &rest[a + b + 1..];
        // The newline closing the block, and the blank lines after it, belong to it.
        rest = rest.strip_prefix('\n').unwrap_or(rest);
        let blank = rest.len() - rest.trim_start_matches(['\n', ' ', '\t', '\r']).len();
        let after = rest[..blank].to_string();
        rest = &rest[blank..];
        match (val("particle"), val("ref_particle")) {
            (Some(pa), Some(rf)) if pa < n && rf < n => {
                segs.push(ForceSeg::Trap { lines, particle: pa, reference: rf, after });
            }
            _ => segs.push(ForceSeg::Text(format!("{raw}\n{after}"))),
        }
    }
    if !rest.is_empty() {
        segs.push(ForceSeg::Text(rest.to_string()));
    }
    Ok(segs)
}

/// The integer pairs `(a, b)` of a pseudoknot table.
fn tuples(s: &str) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'(' {
            if let Some(end) = s[i..].find(')') {
                let inner = &s[i + 1..i + end];
                if let Some((x, y)) = inner.split_once(',') {
                    if let (Ok(x), Ok(y)) = (x.trim().parse(), y.trim().parse()) {
                        out.push((x, y));
                    }
                }
                i += end;
            }
        }
        i += 1;
    }
    out
}

/// The pseudoknot table with every range `(a, b)` renumbered by `map`.
fn remap_tuples(s: &str, map: &[i64]) -> String {
    let mut out = String::new();
    let mut i = 0;
    let b = s.as_bytes();
    while i < b.len() {
        if b[i] == b'(' {
            if let Some(end) = s[i..].find(')') {
                let inner = &s[i + 1..i + end];
                if let Some((x, y)) = inner.split_once(',') {
                    if let (Ok(x), Ok(y)) = (x.trim().parse::<usize>(), y.trim().parse::<usize>()) {
                        let (nx, ny) =
                            (map.get(x).copied().unwrap_or(-1), map.get(y).copied().unwrap_or(-1));
                        if nx >= 0 && ny >= 0 {
                            let _ = write!(out, "({nx}, {ny})");
                            i += end + 1;
                            continue;
                        }
                    }
                }
            }
        }
        out.push(b[i] as char);
        i += 1;
    }
    out
}

fn array_of<'t>(t: &'t toml::Table, key: &str) -> Vec<&'t toml::Table> {
    t.get(key)
        .and_then(toml::Value::as_array)
        .map(|a| a.iter().filter_map(toml::Value::as_table).collect())
        .unwrap_or_default()
}

fn ints(v: Option<&toml::Value>) -> Vec<usize> {
    v.and_then(toml::Value::as_array)
        .map(|a| {
            a.iter().filter_map(|x| x.as_integer().and_then(|i| usize::try_from(i).ok())).collect()
        })
        .unwrap_or_default()
}

fn int_value(i: usize) -> toml::Value {
    toml::Value::Integer(i64::try_from(i).unwrap_or(i64::MAX))
}

/// A list of indices renumbered; removed ones dropped.
fn remap_list(v: &mut toml::Value, map: &[i64]) {
    if let Some(a) = v.as_array_mut() {
        let kept: Vec<toml::Value> = a
            .iter()
            .filter_map(|x| x.as_integer().and_then(|i| usize::try_from(i).ok()))
            .filter_map(|i| usize::try_from(*map.get(i)?).ok())
            .map(int_value)
            .collect();
        *a = kept;
    }
}

/// An inclusive range renumbered to its surviving ends; `false` when none of it survives.
fn remap_range(v: &mut toml::Value, map: &[i64]) -> bool {
    let Some(a) = v.as_array_mut() else { return true };
    let e: Vec<usize> =
        a.iter().filter_map(|x| x.as_integer().and_then(|i| usize::try_from(i).ok())).collect();
    if e.len() != 2 {
        return true;
    }
    let surv: Vec<usize> = (e[0].min(e[1])..=e[0].max(e[1]))
        .filter_map(|i| usize::try_from(*map.get(i)?).ok())
        .collect();
    match (surv.first(), surv.last()) {
        (Some(&x), Some(&y)) => {
            *a = vec![int_value(x), int_value(y)];
            true
        }
        _ => false,
    }
}

fn remap_locks(t: &mut toml::Table, map: &[i64]) {
    if let Some(a) = t.get_mut("lock").and_then(toml::Value::as_array_mut) {
        for e in a.iter_mut().filter_map(toml::Value::as_table_mut) {
            if let Some(s) = e.get_mut("sites") {
                let before = s.as_array().map_or(0, Vec::len);
                remap_list(s, map);
                if s.as_array().map_or(0, Vec::len) != before {
                    e.remove("coords_nm");
                }
            }
            if let Some(c) = e.get_mut("contacts").and_then(toml::Value::as_array_mut) {
                for pair in c.iter_mut() {
                    remap_list(pair, map);
                }
                c.retain(|p| p.as_array().is_some_and(|x| x.len() == 2));
            }
        }
    }
}

/// An import's manifest renumbered: its per-nucleotide origin (a new nucleotide takes its 5'
/// neighbour's residue with the next free insertion code), and every index it records.
fn remap_manifest(
    m: &mut toml::Table,
    map: &[i64],
    new_index: &[usize],
    bases: &[char],
    strand_of: &[usize],
) {
    if let Some(origin) = m.get("origin").and_then(toml::Value::as_array).cloned() {
        let n_new = bases.len();
        let mut out: Vec<Option<String>> = vec![None; n_new];
        for (i, v) in origin.iter().enumerate() {
            if let (Some(&j), Some(s)) = (map.get(i), v.as_str()) {
                if j >= 0 {
                    out[j as usize] = Some(s.to_string());
                }
            }
        }
        let used: BTreeSet<String> = out
            .iter()
            .flatten()
            .filter_map(|s| s.split_whitespace().next().map(str::to_string))
            .collect();
        let mut used = used;
        for &j in new_index {
            // The nearest residue 5' of it on its strand, else 3'.
            let from = (0..j)
                .rev()
                .take_while(|&k| strand_of[k] == strand_of[j])
                .find_map(|k| out[k].clone())
                .or_else(|| {
                    (j + 1..n_new)
                        .take_while(|&k| strand_of[k] == strand_of[j])
                        .find_map(|k| out[k].clone())
                });
            let id = from.as_deref().and_then(|s| s.split_whitespace().next()).unwrap_or("A:0");
            let (chain, rest) = id.rsplit_once(':').unwrap_or(("A", "0"));
            let digits: String =
                rest.chars().take_while(|c| c.is_ascii_digit() || *c == '-').collect();
            let label = ('A'..='Z')
                .map(|ic| format!("{chain}:{digits}{ic}"))
                .find(|l| !used.contains(l))
                .unwrap_or_else(|| format!("{chain}:{digits}"));
            used.insert(label.clone());
            out[j] = Some(format!("{label} {}", bases[j]));
        }
        m.insert(
            "origin".into(),
            toml::Value::Array(
                out.into_iter().map(|s| toml::Value::String(s.unwrap_or_default())).collect(),
            ),
        );
    }
    for (key, fields) in
        [("loop", &["fwd", "rev"][..]), ("site", &["range"][..]), ("candidate", &["range"][..])]
    {
        if let Some(a) = m.get_mut(key).and_then(toml::Value::as_array_mut) {
            a.retain_mut(|e| {
                let Some(t) = e.as_table_mut() else { return true };
                fields.iter().all(|f| t.get_mut(*f).is_none_or(|v| remap_range(v, map)))
            });
        }
    }
    if let Some(a) = m.get_mut("crossing").and_then(toml::Value::as_array_mut) {
        for t in a.iter_mut().filter_map(toml::Value::as_table_mut) {
            if let Some(v) = t.get_mut("outer_pair") {
                remap_list(v, map);
            }
        }
    }
    for (key, fields) in [("ligand", &["contacts", "carry_by"][..]), ("lock", &["sites"][..])] {
        if let Some(a) = m.get_mut(key).and_then(toml::Value::as_array_mut) {
            for t in a.iter_mut().filter_map(toml::Value::as_table_mut) {
                for f in fields {
                    if let Some(v) = t.get_mut(*f) {
                        remap_list(v, map);
                    }
                }
            }
        }
    }
    if let Some(a) = m.get_mut("break").and_then(toml::Value::as_array_mut) {
        a.retain_mut(|e| {
            let Some(t) = e.as_table_mut() else { return true };
            let Some(after) = t
                .get("after")
                .and_then(toml::Value::as_integer)
                .and_then(|i| usize::try_from(i).ok())
            else {
                return true;
            };
            match map.get(after).copied() {
                Some(j) if j >= 0 => {
                    // After the last surviving nucleotide of its strand run.
                    let mut k = j as usize;
                    while k + 1 < strand_of.len() && strand_of[k + 1] == strand_of[k] {
                        k += 1;
                    }
                    t.insert("after".into(), int_value(k));
                    true
                }
                _ => false,
            }
        });
    }
    if let Some(s) = m.get_mut("summary").and_then(toml::Value::as_table_mut) {
        s.insert("nucleotides".into(), int_value(bases.len()));
        let mut lengths = vec![0usize; strand_of.iter().max().map_or(0, |&x| x + 1)];
        for &k in strand_of {
            lengths[k] += 1;
        }
        s.insert(
            "strands".into(),
            toml::Value::Array(lengths.into_iter().map(int_value).collect()),
        );
    }
}

/// A side file read under the block its remark names; written back numbered as
/// [`crate::io::side_atoms`] says now, its mapping remark rewritten to match.
fn parse_atom_file(text: &str, ext: &'static str) -> AtomFile {
    use crate::io::side_atoms;
    let block = side_atoms::block_of(text.lines());
    let mut remarks = Vec::new();
    let mut atoms = Vec::new();
    for l in text.lines() {
        if (l.starts_with("ATOM") || l.starts_with("HETATM")) && l.len() >= 54 {
            if let Some(i) = side_atoms::index_of(l, block) {
                atoms.push((i, pdb_line(l, i, None)));
            }
            // An atom line whose residue overran its field is dropped with its moved columns.
            continue;
        }
        if l.starts_with("REMARK   1 imported atoms of the ") && block != side_atoms::BLOCK {
            let what =
                l["REMARK   1 imported atoms of the ".len()..].split(',').next().unwrap_or("");
            remarks.push(side_atoms::remark(what));
            continue;
        }
        remarks.push(l.to_string());
    }
    AtomFile { path_ext: ext, remarks, atoms }
}

/// A side-file atom line at design index `i` ([`crate::io::side_atoms`]), carried by `motion`
/// (oxDNA units) if given.
fn pdb_line(l: &str, i: usize, motion: Option<Motion>) -> String {
    let (chain, res) = crate::io::side_atoms::chain_residue(i);
    let mut s = format!("{}{chain}{res:>4}{}", &l[..21], &l[26..]);
    if let Some(m) = motion {
        s = move_pdb_atom(&s, &m);
    }
    s
}

/// A PDB atom moved by `m` (oxDNA units; the file is in Angstrom).
fn move_pdb_atom(l: &str, m: &Motion) -> String {
    let parse = |a: usize, b: usize| l.get(a..b).and_then(|x| x.trim().parse::<f64>().ok());
    let (Some(x), Some(y), Some(z)) = (parse(30, 38), parse(38, 46), parse(46, 54)) else {
        return l.to_string();
    };
    let a = crate::units::OXU_TO_ANG;
    let v = mat_vec(&m.r, [x, y, z]);
    let p = [v[0] + m.t[0] * a, v[1] + m.t[1] * a, v[2] + m.t[2] * a];
    format!("{}{:8.3}{:8.3}{:8.3}{}", &l[..30], p[0], p[1], p[2], &l[54..])
}

/// A pyFuRNAce export's cells with their pairing off, as the locks a native edit carries:
/// the build cages them the same way from the design's own geometry (`pyfurnace_version` marks
/// the geometry as drawn, so the build still checks it). A cell with a site the export left
/// without coordinates is never caged, and is not carried.
fn drawn_locks(e: &crate::io::DesignExport) -> Option<(String, toml::Table)> {
    let rows: Vec<toml::Value> = e
        .autopairing_off()
        .filter(|c| c.n_missing_coords == 0 && !c.sites.is_empty())
        .map(|c| {
            let mut t = toml::Table::new();
            t.insert(
                "sites".into(),
                toml::Value::Array(c.sites.iter().map(|&i| int_value(i)).collect()),
            );
            let contacts: Vec<toml::Value> = c
                .pairs
                .iter()
                .filter_map(|&(a, b)| {
                    Some(toml::Value::Array(vec![
                        int_value(*c.sites.get(a)?),
                        int_value(*c.sites.get(b)?),
                    ]))
                })
                .collect();
            t.insert("contacts".into(), toml::Value::Array(contacts));
            // The cell's own shape (nm, in `sites` order): its cage holds it whatever an edit
            // does to the drawing, as the export's own cell geometry does.
            let shape: Vec<toml::Value> = c
                .coords_nm
                .iter()
                .map(|p| toml::Value::Array(p.iter().map(|&x| toml::Value::Float(x)).collect()))
                .collect();
            t.insert("coords_nm".into(), toml::Value::Array(shape));
            t.insert(
                "reason".into(),
                toml::Value::String(format!(
                    "pyFuRNAce {} cell ({}, {})",
                    c.motif_type, c.row, c.col
                )),
            );
            t.insert("motif".into(), toml::Value::String(c.motif_type.clone()));
            t.insert("cell".into(), toml::Value::Array(vec![int_value(c.row), int_value(c.col)]));
            // An import's lock the cells' tags carried stays measured through the edit.
            if c.measured {
                t.insert("measured".into(), toml::Value::Boolean(true));
            }
            toml::Value::Table(t)
        })
        .collect();
    if rows.is_empty() {
        return None;
    }
    let mut t = toml::Table::new();
    t.insert("pyfurnace_version".into(), toml::Value::String(e.version.clone()));
    t.insert("lock".into(), toml::Value::Array(rows));
    Some((
        "# RNAtwine: the pyFuRNAce design's cells with their pairing off, carried through native edits.\n".into(),
        t,
    ))
}

// ── small vector and rotation helpers ──

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: Vec3, b: Vec3) -> f64 {
    norm(sub(a, b))
}

fn unit(a: Vec3) -> Vec3 {
    let m = norm(a);
    if m > 0.0 {
        scale(a, 1.0 / m)
    } else {
        a
    }
}

fn perpendicular(a: Vec3) -> Vec3 {
    let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    cross(a, t)
}

/// Unit quaternion `(w, x, y, z)` of a rotation matrix.
fn quat_of(m: &Mat3) -> [f64; 4] {
    let tr = m[0][0] + m[1][1] + m[2][2];
    let q = if tr > 0.0 {
        let s = (tr + 1.0).sqrt() * 2.0;
        [0.25 * s, (m[2][1] - m[1][2]) / s, (m[0][2] - m[2][0]) / s, (m[1][0] - m[0][1]) / s]
    } else if m[0][0] > m[1][1] && m[0][0] > m[2][2] {
        let s = (1.0 + m[0][0] - m[1][1] - m[2][2]).sqrt() * 2.0;
        [(m[2][1] - m[1][2]) / s, 0.25 * s, (m[0][1] + m[1][0]) / s, (m[0][2] + m[2][0]) / s]
    } else if m[1][1] > m[2][2] {
        let s = (1.0 + m[1][1] - m[0][0] - m[2][2]).sqrt() * 2.0;
        [(m[0][2] - m[2][0]) / s, (m[0][1] + m[1][0]) / s, 0.25 * s, (m[1][2] + m[2][1]) / s]
    } else {
        let s = (1.0 + m[2][2] - m[0][0] - m[1][1]).sqrt() * 2.0;
        [(m[1][0] - m[0][1]) / s, (m[0][2] + m[2][0]) / s, (m[1][2] + m[2][1]) / s, 0.25 * s]
    };
    let n = (q.iter().map(|x| x * x).sum::<f64>()).sqrt();
    q.map(|x| x / n)
}

fn mat_of(q: [f64; 4]) -> Mat3 {
    let [w, x, y, z] = q;
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

fn slerp(a: [f64; 4], b: [f64; 4], t: f64) -> [f64; 4] {
    let mut d: f64 = a.iter().zip(&b).map(|(x, y)| x * y).sum();
    let b = if d < 0.0 {
        d = -d;
        b.map(|x| -x)
    } else {
        b
    };
    if d > 0.9995 {
        let q: Vec<f64> = a.iter().zip(&b).map(|(x, y)| x + t * (y - x)).collect();
        let n = q.iter().map(|x| x * x).sum::<f64>().sqrt();
        return [q[0] / n, q[1] / n, q[2] / n, q[3] / n];
    }
    let th = d.acos();
    let (sa, sb) = (((1.0 - t) * th).sin() / th.sin(), (t * th).sin() / th.sin());
    [0, 1, 2, 3].map(|i| sa * a[i] + sb * b[i])
}

#[cfg(test)]
#[path = "../tests/io_design_edit.rs"]
mod tests;
