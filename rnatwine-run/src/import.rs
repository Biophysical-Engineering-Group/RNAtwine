//! Importing a structure that comes without pyFuRNAce's annotation: an atomistic PDB or mmCIF,
//! or a bare oxRNA configuration (`.top` + `.dat`). The result is a design folder like any
//! pyFuRNAce design, plus a manifest saying where every part of it came from.
//!
//! - **Frames.** A PDB's nucleotides are fitted to oxRNA's base templates
//!   ([`rnatwine_pdb::oxframe`]); a configuration carries its frames.
//! - **Strands.** A configuration's topology gives them (legacy files reordered 5' to 3'). In
//!   a PDB a strand ends at a chain change or a residue with no frame, and, between residues
//!   not numbered in sequence (`in_sequence`), at a site step over [`BREAK_SITE_STEP_NM`] or
//!   an O3'-P link over [`BREAK_LINK_A`]. Residues numbered in sequence within a chain are one
//!   strand however far apart: the numbering is the input's statement of its chains, and the
//!   rebuild closes the link. Chains are never joined. oxRNA's own PDBs are
//!   recognized (every residue wholly on its template) and written one chain per strand, so
//!   there only chains end strands: their links are not kept bonded and a drawn-open linker
//!   can step several nm. oxRNA also writes random bases at undetermined positions, which is
//!   why a sequence run never overrides the drawing's choice of partner.
//! - **Pairs and loops.** A dot-bracket given wins; else a `_forces.txt` beside the
//!   configuration; else [`rnatwine_core::io::infer`].
//! - **Locks.** A region no stem, loop or known motif explains is locked at its geometry
//!   ([`rnatwine_core::io::locks`]). Under [`CageScheme::Cores`], the default, every unpaired
//!   nucleotide that H-bonds or stacks hold in place is locked with what holds it: each rigid
//!   cluster of the interaction network (`interaction_locks`) and every small-molecule
//!   ligand's pocket; library loops and connector sites take no part, and a base contact
//!   that is neither an H-bond nor a stack locks nothing. A contact lock takes every unpaired
//!   run it touches, whole, and the paired nucleotides flanking them, so it meets the model
//!   only at its stems and keeps its orientation to them. Their input atoms are kept beside
//!   the design for the atomistic export. [`CageScheme::Contacts`] and
//!   [`CageScheme::Interactions`] lock only the larger clusters, by contacts or by
//!   interactions alone ([`LOCK_MIN_UNPAIRED`], [`LOCK_MIN_MODULE_ANCHORED`]).
//!
//! Long-form notes: docs/pdb_import.md

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rnatwine_core::geom::Vec3;
use rnatwine_core::io::infer::{self, InferredLoop, LoopSource};
use rnatwine_core::io::kl_context;
use rnatwine_core::io::write_design::{self, DesignOut, DesignPaths, HalfLoop};
use rnatwine_pdb::{contacts, oxframe, pdbread};

/// A PDB whose every residue sits wholly on its oxRNA template within this, A (backbone
/// included, [`oxframe::placement_rms`]), is oxRNA's own export.
pub const OXRNA_EXPORT_FIT_RMS_A: f64 = 0.05;
/// Consecutive fitted sites farther apart than this, nm, are on different strands: the
/// longest step within a strand in the deposits and oxRNA exports measured is 1.20 nm.
pub const BREAK_SITE_STEP_NM: f64 = 1.5;
/// An O3'-P link longer than this, A, is a strand break (outside oxRNA's own exports).
pub const BREAK_LINK_A: f64 = 4.0;
/// An O3'-P link longer than this but not a break is reported as stretched, A.
pub const STRETCHED_LINK_A: f64 = 1.8;
/// Two bases are in contact when heavy atoms of each come this close, A.
pub const LOCK_CONTACT_A: f64 = 3.6;
/// A contact cluster is an unknown motif at this many unpaired nucleotides: one more than the
/// largest cluster in the four cryo-EM deposits whose motifs the model describes (8, 7PTK).
pub const LOCK_MIN_UNPAIRED: usize = 9;
/// Nucleotides with a heavy atom this close to a ligand's form its pocket, A.
pub const LOCK_LIGAND_A: f64 = 4.5;
/// A crossing helix no loop takes is locked at this many consecutive Watson-Crick pairs: a
/// short pairing between two loops (Tetrahymena P14, two pairs between L2 and L5c) whose
/// contact cluster holds fewer unpaired nucleotides than [`LOCK_MIN_UNPAIRED`].
pub const LOCK_CROSSING_MIN_WC: usize = 2;
/// An interaction module is locked at this many anchored nucleotides: one more than the
/// largest module of the cryo-EM origami deposits (5, 7PTK), below the tetraloop-receptor
/// dock of P4-P6 (7, PDB 1GID).
pub const LOCK_MIN_MODULE_ANCHORED: usize = 6;
/// A module's piece within one rigid cluster is locked at this many anchored nucleotides.
pub const LOCK_MIN_PIECE_ANCHORED: usize = 3;
/// Bars per contact in the rigidity count: an H-bond is a hinge about the donor-acceptor
/// axis (5); a stack, and each strand of a stem's pair step, a weld (6); a seam stack (two
/// stem nucleotides that are not a pair step: across a bulge or junction) a planar contact
/// (3); a covalent link the one constraint a five-torsion chain transmits (1).
pub const HBOND_BARS: usize = 5;
/// See [`HBOND_BARS`].
pub const STACK_BARS: usize = 6;
/// See [`HBOND_BARS`].
pub const SEAM_STACK_BARS: usize = 3;
/// See [`HBOND_BARS`].
pub const LINK_BARS: usize = 1;

/// A region locked at its imported geometry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Lock {
    /// Design indices, ascending.
    pub sites: Vec<usize>,
    /// Base contacts the pairs do not account for, design index pairs.
    pub contacts: Vec<(usize, usize)>,
    pub reason: String,
}

/// How regions no stem, loop or library motif explains are held.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum CageScheme {
    /// Every core that H-bonds or stacks hold together, whatever its size: the rigid clusters
    /// of the interaction network, outside library loops and connector sites. A junction
    /// with neither between its helices is left free.
    #[default]
    Cores,
    /// Clusters of unexplained base contacts with at least [`LOCK_MIN_UNPAIRED`] unpaired
    /// nucleotides, each locked whole.
    Contacts,
    /// Interaction modules split by rigidity (`interaction_locks`; docs/pdb_import.md).
    Interactions,
}

impl CageScheme {
    /// `cores`, `contacts` or `interactions`.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Cores => "cores",
            Self::Contacts => "contacts",
            Self::Interactions => "interactions",
        }
    }

    /// Reads [`Self::name`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "cores" => Ok(Self::Cores),
            "contacts" => Ok(Self::Contacts),
            "interactions" => Ok(Self::Interactions),
            _ => bail!("cage scheme {s:?}: expected cores, contacts or interactions"),
        }
    }
}

/// What is being imported.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Input {
    /// An atomistic structure, PDB or mmCIF.
    Structure(PathBuf),
    /// An oxRNA configuration and its topology.
    Oxrna { top: PathBuf, dat: PathBuf },
}

impl Input {
    /// From command-line paths: one `.pdb`/`.cif`, or a `.top` and a `.dat` in either order,
    /// or a lone `.dat` with a `.top` of the same stem beside it.
    ///
    /// # Errors
    /// When the paths name no importable input.
    pub fn from_paths(paths: &[PathBuf]) -> Result<Self> {
        let ext = |p: &Path| {
            p.extension().map(|e| e.to_string_lossy().to_ascii_lowercase()).unwrap_or_default()
        };
        match paths {
            [p] if matches!(ext(p).as_str(), "pdb" | "cif" | "mmcif" | "ent") => {
                Ok(Self::Structure(p.clone()))
            }
            [p] if ext(p) == "dat" || ext(p) == "oxdna" => {
                let top = p.with_extension("top");
                if !top.exists() {
                    bail!(
                        "{} has no {} beside it; name the topology too",
                        p.display(),
                        top.display()
                    );
                }
                Ok(Self::Oxrna { top, dat: p.clone() })
            }
            [a, b] => {
                let (top, dat) = if ext(a) == "top" {
                    (a, b)
                } else if ext(b) == "top" {
                    (b, a)
                } else {
                    bail!("two inputs must be a .top and its configuration");
                };
                Ok(Self::Oxrna { top: top.clone(), dat: dat.clone() })
            }
            _ => bail!("import takes a .pdb / .cif, or a .top and a .dat"),
        }
    }

    fn path(&self) -> &Path {
        match self {
            Self::Structure(p) => p,
            Self::Oxrna { dat, .. } => dat,
        }
    }
}

/// The design's name: `opts.name`, else the input's file stem.
#[must_use]
pub fn design_name(input: &Input, opts: &ImportOptions) -> String {
    opts.name.clone().unwrap_or_else(|| {
        input
            .path()
            .file_stem()
            .map_or_else(|| "imported".into(), |s| s.to_string_lossy().into_owned())
    })
}

/// The folder the design is written to: `opts.out_dir`, else a folder named after the design
/// beside the input ([`design_name`]).
#[must_use]
pub fn out_dir(input: &Input, opts: &ImportOptions) -> PathBuf {
    opts.out_dir.clone().unwrap_or_else(|| {
        input.path().parent().unwrap_or_else(|| Path::new(".")).join(design_name(input, opts))
    })
}

/// How to import.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ImportOptions {
    /// Design name; defaults to the input's file stem.
    pub name: Option<String>,
    /// Where the design folder goes; defaults to `<input dir>/<name>`.
    pub out_dir: Option<PathBuf>,
    /// Which configuration of a trajectory, from 0.
    pub frame: usize,
    /// A dot-bracket to use instead of inferring pairs (`&` optional; must match the strands).
    pub dot_bracket: Option<String>,
    /// A sequence to use instead of the input's, same length (`&` and whitespace ignored).
    pub sequence: Option<String>,
    /// Connector sites to declare: key and a range, `first-last` by design index or
    /// `chain:first-last` by the PDB's own numbering.
    pub sites: Vec<(String, String)>,
    /// Design indices never locked: a lock holding any of them is declined, not laid, and the
    /// region gets the model's own restraints ([`parse_unlock`] reads `first-last`).
    pub unlock: Vec<usize>,
    /// How unexplained regions are locked.
    pub cage: CageScheme,
}

/// A strand break and why.
#[derive(Debug, Clone, PartialEq)]
pub struct Break {
    /// The break is after this design index.
    pub after: usize,
    pub reason: String,
}

/// What an import found and wrote.
#[derive(Debug, Clone)]
pub struct ImportReport {
    pub name: String,
    pub paths: DesignPaths,
    pub manifest: PathBuf,
    /// The ligand side file, when the input had ligands.
    pub ligands: Option<PathBuf>,
    pub n_nt: usize,
    pub strand_lengths: Vec<usize>,
    /// `dot-bracket`, `forces` or `inferred`.
    pub pair_source: &'static str,
    pub stems: Vec<(usize, usize)>,
    pub loops: Vec<InferredLoop>,
    /// Per loop, how far apart its two halves are drawn (centroids), nm.
    pub loop_drawn_nm: Vec<f64>,
    pub halves: Vec<HalfLoop>,
    /// Released helices not taken as loops, outermost pair and length.
    pub crossing_left: Vec<((usize, usize), usize)>,
    /// Close calls between a stem and a crossing helix, the released helix's outer pair.
    pub ambiguous: Vec<(usize, usize)>,
    /// Loop sequences whose halves pair equally with more than one free partner (a stamped
    /// sequence repeated on the tile): not made into loops, listed for the user to assign.
    pub seq_ambiguous: Vec<infer::Halves>,
    /// Per loop, its architecture ([`kl_context`]); `None` only for a dot-bracket's loop that
    /// fits none.
    pub loop_class: Vec<Option<kl_context::KlClass>>,
    /// Per loop, how the class was reached: as found, closing pairs added, register set.
    pub loop_context: Vec<String>,
    /// Crossing helices and sequence runs that fit no kissing-loop class, with the reason.
    pub context_released: Vec<(infer::Halves, String)>,
    /// Regions locked at their imported geometry.
    pub locks: Vec<Lock>,
    /// Hairpin loops of a loop-library length that pair with nothing: connector candidates.
    pub candidates: Vec<(usize, usize)>,
    pub breaks: Vec<Break>,
    /// Template fit over the PDB's residues, median and largest rms, A.
    pub fit_rms: Option<(f64, f64)>,
    /// The PDB is oxRNA's own export.
    pub oxrna_export: bool,
    /// O3'-P links outside oxRNA exports: median, stretched count, A.
    pub links: Option<(f64, usize)>,
    pub notes: Vec<String>,
    /// Changes made to the input so that it would read as a design: what, and where. Empty
    /// when it was taken as written.
    pub patches: Vec<String>,
    /// The dot-bracket written to the `.txt`, `&` between strands: what an edit starts from.
    pub dot_bracket: String,
    /// Locks found but declined by [`ImportOptions::unlock`].
    pub locks_declined: Vec<Lock>,
    /// The scheme the locks were found by.
    pub cage: CageScheme,
}

/// The design before it is written: 5'-to-3' strands, consecutive.
struct Staged {
    seq: Vec<char>,
    site_nm: Vec<Vec3>,
    a1: Vec<Vec3>,
    a3: Vec<Vec3>,
    strand_lengths: Vec<usize>,
    /// Per design index, where it came from (`chain:number[icode] name`, or `config index`).
    origin: Vec<String>,
    /// Per design index, the PDB chain and number, for `chain:first-last` sites.
    pdb_id: Vec<Option<(String, i64)>>,
    breaks: Vec<Break>,
    fit_rms: Option<(f64, f64)>,
    oxrna_export: bool,
    links: Option<(f64, usize)>,
    ligands: Vec<pdbread::Ligand>,
    /// Heavy atoms per design index, as read (empty for a configuration).
    atoms: Vec<rnatwine_pdb::residues::Residue>,
    /// Pairs from a `_forces.txt` beside a configuration.
    forces_pairs: Option<Vec<(usize, usize)>>,
    notes: Vec<String>,
    patches: Vec<String>,
}

impl Staged {
    fn linked(&self) -> Vec<bool> {
        let n = self.seq.len();
        let mut l = vec![true; n.saturating_sub(1)];
        let mut end = 0;
        for &len in &self.strand_lengths {
            end += len;
            if end < n {
                l[end - 1] = false;
            }
        }
        l
    }
}

fn dist(a: Vec3, b: Vec3) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn median(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

/// `b` follows `a` in its chain's numbering: the next number, or the same number with a later
/// insertion code.
fn in_sequence(a: &pdbread::ReadResidue, b: &pdbread::ReadResidue) -> bool {
    a.id.chain == b.id.chain
        && (b.id.number == a.id.number + 1
            || (b.id.number == a.id.number && b.id.icode > a.id.icode))
}

/// Stage a PDB or mmCIF.
fn stage_structure(path: &Path) -> Result<Staged> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let s =
        pdbread::read_structure(&text).with_context(|| format!("reading {}", path.display()))?;
    let mut notes = s.notes.clone();
    let mut kept: Vec<(&pdbread::ReadResidue, oxframe::Frame)> = Vec::new();
    let mut dropped_before = vec![false; s.residues.len() + 1];
    let mut n_dropped = 0;
    for r in &s.residues {
        match oxframe::fit_read(r) {
            Some(f) => kept.push((r, f)),
            None => {
                n_dropped += 1;
                dropped_before[kept.len()] = true;
                notes.push(format!(
                    "{}:{}{} {} dropped: fewer than {} base-ring atoms to fit",
                    r.id.chain,
                    r.id.number,
                    r.id.icode.to_string().trim(),
                    r.id.name,
                    oxframe::MIN_FIT_ATOMS
                ));
            }
        }
    }
    if kept.is_empty() {
        bail!("{}: no nucleotide with enough base atoms to import", path.display());
    }
    let rms: Vec<f64> = kept.iter().map(|(_, f)| f.fit_rms).collect();
    let oxrna_export = kept.iter().all(|(r, f)| {
        oxframe::placement_rms(r.base, f, &r.atoms).is_some_and(|x| x < OXRNA_EXPORT_FIT_RMS_A)
    });
    let fit_rms = Some((median(rms.clone()), rms.iter().copied().fold(0.0, f64::max)));
    if oxrna_export {
        notes.push(
            "every residue sits on its oxRNA template: read as oxRNA's own export, links not used"
                .into(),
        );
    }
    let mut breaks = Vec::new();
    let mut patches: Vec<String> = Vec::new();
    let mut numbered_joins: Vec<String> = Vec::new();
    let mut link_len = Vec::new();
    let mut n_stretched = 0;
    let atom = |r: &pdbread::ReadResidue, name: &str| {
        r.atoms.iter().find(|(n, _)| n == name).map(|(_, x)| *x)
    };
    for k in 0..kept.len().saturating_sub(1) {
        let ((ra, fa), (rb, fb)) = (&kept[k], &kept[k + 1]);
        let step_nm = dist(fa.site, fb.site) / 10.0;
        let link = match (atom(ra, "O3'"), atom(rb, "P")) {
            (Some(o), Some(p)) => Some(dist(o, p)),
            _ => None,
        };
        let numbered = !oxrna_export && in_sequence(ra, rb);
        if numbered
            && !dropped_before[k + 1]
            && (step_nm > BREAK_SITE_STEP_NM || link.is_none_or(|l| l > BREAK_LINK_A))
        {
            let what = link
                .map_or_else(|| "no O3'-P link atoms".to_string(), |l| format!("O3'-P {l:.1} A"));
            numbered_joins.push(format!(
                "{}{}{}-{}{}{} {what}",
                ra.id.chain,
                ra.id.number,
                ra.id.icode.to_string().trim(),
                rb.id.chain,
                rb.id.number,
                rb.id.icode.to_string().trim()
            ));
        }
        let reason = if ra.id.chain != rb.id.chain {
            Some(format!("chain {} ends", ra.id.chain))
        } else if dropped_before[k + 1] {
            Some("a residue between was dropped".into())
        } else if numbered {
            None
        } else if !oxrna_export && step_nm > BREAK_SITE_STEP_NM {
            Some(format!("sites {step_nm:.2} nm apart"))
        } else if !oxrna_export {
            match link {
                Some(l) if l > BREAK_LINK_A => Some(format!("O3'-P {l:.1} A")),
                None => Some("no O3'-P link atoms".into()),
                _ => None,
            }
        } else {
            None
        };
        match reason {
            Some(reason) => breaks.push(Break { after: k, reason }),
            None if !oxrna_export => {
                if let Some(l) = link {
                    link_len.push(l);
                    if l > STRETCHED_LINK_A {
                        n_stretched += 1;
                    }
                }
            }
            None => {}
        }
    }
    let links = (!oxrna_export).then(|| (median(link_len), n_stretched));
    if !numbered_joins.is_empty() {
        let shown = numbered_joins.iter().take(12).cloned().collect::<Vec<_>>().join(", ");
        let more = numbered_joins.len().saturating_sub(12);
        patches.push(format!(
            "joined {} unbonded step(s) into their strands because the residues are numbered in sequence (the rebuild closes them): {shown}{}",
            numbered_joins.len(),
            if more > 0 { format!(", and {more} more") } else { String::new() }
        ));
    }
    if n_dropped > 0 {
        patches.push(format!(
            "dropped {n_dropped} residue(s) with too few base atoms to fit (listed in the notes)"
        ));
    }
    if !s.modified.is_empty() {
        let list: Vec<String> =
            s.modified.iter().map(|(name, (base, n))| format!("{n} {name} as {base}")).collect();
        patches.push(format!(
            "modified nucleotides modelled as unmodified RNA: {}; the modification is not \
             modelled (its extra atoms are not exported)",
            list.join(", ")
        ));
    }
    let mut strand_lengths = Vec::new();
    let mut start = 0;
    for b in &breaks {
        strand_lengths.push(b.after + 1 - start);
        start = b.after + 1;
    }
    strand_lengths.push(kept.len() - start);
    Ok(Staged {
        seq: kept.iter().map(|(r, _)| r.base).collect(),
        site_nm: kept.iter().map(|(_, f)| f.site.map(|x| x / 10.0)).collect(),
        a1: kept.iter().map(|(_, f)| f.a1).collect(),
        a3: kept.iter().map(|(_, f)| f.a3).collect(),
        strand_lengths,
        origin: kept
            .iter()
            .map(|(r, _)| {
                format!(
                    "{}:{}{} {}",
                    r.id.chain,
                    r.id.number,
                    r.id.icode.to_string().trim(),
                    r.id.name
                )
            })
            .collect(),
        pdb_id: kept.iter().map(|(r, _)| Some((r.id.chain.clone(), r.id.number))).collect(),
        breaks,
        fit_rms,
        oxrna_export,
        links,
        ligands: s.ligands,
        atoms: kept.iter().map(|(r, _)| r.atoms.clone()).collect(),
        forces_pairs: None,
        notes,
        patches,
    })
}

/// One configuration of a (possibly multi-frame) `.dat`: sites in oxDNA units, `a1`, `a3`.
fn read_frame(path: &Path, n: usize, frame: usize) -> Result<(Vec<Vec3>, Vec<Vec3>, Vec<Vec3>)> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let lines: Vec<&str> = text.lines().collect();
    let starts: Vec<usize> = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| l.trim_start().starts_with("t ="))
        .map(|(k, _)| k)
        .collect();
    let Some(&s0) = starts.get(frame) else {
        bail!(
            "{} holds {} configuration(s); frame {frame} asked for",
            path.display(),
            starts.len()
        );
    };
    let body: Vec<&str> =
        lines[s0 + 3..].iter().copied().filter(|l| !l.trim().is_empty()).take(n).collect();
    if body.len() < n {
        bail!(
            "{}: configuration {frame} has {} nucleotides, the topology {n}",
            path.display(),
            body.len()
        );
    }
    let (mut com, mut a1, mut a3) =
        (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
    for (k, l) in body.iter().enumerate() {
        let v: Vec<f64> = l
            .split_whitespace()
            .take(9)
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()
            .with_context(|| {
                format!("{}: nucleotide {k} of configuration {frame}", path.display())
            })?;
        if v.len() < 9 {
            bail!("{}: nucleotide {k} has {} columns, 9 needed", path.display(), v.len());
        }
        com.push([v[0], v[1], v[2]]);
        a1.push([v[3], v[4], v[5]]);
        a3.push([v[6], v[7], v[8]]);
    }
    Ok((com, a1, a3))
}

/// Stage an oxRNA configuration.
fn stage_oxrna(top: &Path, dat: &Path, frame: usize) -> Result<Staged> {
    let t = rnatwine_core::io::top::read_topology_order(top)
        .with_context(|| format!("reading {}", top.display()))?;
    let n = t.bases.len();
    let (com, a1, a3) = read_frame(dat, n, frame)?;
    let order = t.order();
    let mut notes = Vec::new();
    if t.legacy {
        notes.push("legacy topology: strands reordered 5' to 3'".into());
    }
    for &c in &t.circular {
        notes.push(format!("strand {c} is circular in the topology; opened at its lowest index"));
    }
    let nt = t.bases.iter().filter(|&&b| b == 'T').count();
    if nt > 0 {
        notes.push(format!("{nt} T read as U"));
    }
    let ox = rnatwine_core::units::OXU_TO_NM;
    let mut forces_pairs = None;
    let forces = dat.with_file_name(format!(
        "{}_forces.txt",
        dat.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default()
    ));
    if forces.exists() {
        let raw = rnatwine_core::io::elastic_build::read_mutual_traps(&forces)
            .with_context(|| format!("reading {}", forces.display()))?;
        let mut inv = vec![usize::MAX; n];
        for (k, &i) in order.iter().enumerate() {
            inv[i] = k;
        }
        let mut p: Vec<(usize, usize)> = raw
            .into_iter()
            .filter(|&(i, j)| i < n && j < n)
            .map(|(i, j)| (inv[i].min(inv[j]), inv[i].max(inv[j])))
            .collect();
        p.sort_unstable();
        p.dedup();
        notes.push(format!("pairs read from {}", forces.display()));
        forces_pairs = Some(p);
    }
    let txt = dat.with_extension("txt");
    if txt.exists() {
        notes.push(format!(
            "{} sits beside this configuration: a pyFuRNAce design opens directly",
            txt.display()
        ));
    }
    Ok(Staged {
        seq: order.iter().map(|&i| if t.bases[i] == 'T' { 'U' } else { t.bases[i] }).collect(),
        site_nm: order.iter().map(|&i| com[i].map(|x| x * ox)).collect(),
        a1: order.iter().map(|&i| a1[i]).collect(),
        a3: order.iter().map(|&i| a3[i]).collect(),
        strand_lengths: t.strands.iter().map(Vec::len).collect(),
        origin: order.iter().map(|&i| format!("config {i}")).collect(),
        pdb_id: vec![None; n],
        breaks: Vec::new(),
        fit_rms: None,
        oxrna_export: false,
        links: None,
        ligands: Vec::new(),
        atoms: Vec::new(),
        forces_pairs,
        notes,
        patches: Vec::new(),
    })
}

/// Stem pairs and loops, as a dot-bracket gives them.
type StemsAndLoops = (Vec<(usize, usize)>, Vec<InferredLoop>);

/// Pairs and loops from a dot-bracket: `()` stems, every other bracket kind loops.
fn parse_dot_bracket(db: &str, st: &Staged) -> Result<StemsAndLoops> {
    let n = st.seq.len();
    let mut chars = Vec::new();
    let mut given_breaks = Vec::new();
    for c in db.chars().filter(|c| !c.is_whitespace()) {
        if c == '&' {
            given_breaks.push(chars.len());
        } else {
            chars.push(c);
        }
    }
    if chars.len() != n {
        bail!("the dot-bracket has {} positions, the structure {n} nucleotides", chars.len());
    }
    let linked = st.linked();
    let ends: Vec<usize> =
        (0..n.saturating_sub(1)).filter(|&i| !linked[i]).map(|i| i + 1).collect();
    if !given_breaks.is_empty() && given_breaks != ends {
        bail!(
            "the dot-bracket's strand breaks ({given_breaks:?}) are not the structure's ({ends:?})"
        );
    }
    let opener = |c: char| match c {
        '(' => Some(')'),
        '[' => Some(']'),
        '{' => Some('}'),
        '<' => Some('>'),
        c if c.is_ascii_uppercase() => Some(c.to_ascii_lowercase()),
        _ => None,
    };
    let mut stacks: std::collections::HashMap<char, Vec<usize>> = Default::default();
    let (mut stems, mut other) = (Vec::new(), Vec::new());
    for (i, &c) in chars.iter().enumerate() {
        if let Some(close) = opener(c) {
            stacks.entry(close).or_default().push(i);
        } else if c != '.' {
            let j = stacks
                .get_mut(&c)
                .and_then(Vec::pop)
                .with_context(|| format!("unmatched {c:?} at {i}"))?;
            if c == ')' {
                stems.push((j, i))
            } else {
                other.push((j, i))
            }
        }
    }
    if let Some((c, v)) = stacks.iter().find(|(_, v)| !v.is_empty()) {
        bail!("{} unclosed bracket(s) closing with {c:?}", v.len());
    }
    stems.sort_unstable();
    let loops = infer::helices(&other, &linked)
        .into_iter()
        .map(|h| {
            let (a, b) = (h[0], *h.last().expect("non-empty"));
            InferredLoop { fwd: (a.0, b.0), rev: (b.1, a.1), source: LoopSource::Frames }
        })
        .collect();
    Ok((stems, loops))
}

/// A `--site` key as written to the design: digits alone take an `x` prefix.
fn site_key(key: &str) -> String {
    if !key.is_empty() && key.chars().all(|c| c.is_ascii_digit()) {
        format!("x{key}")
    } else {
        key.to_string()
    }
}

fn parse_site(key: &str, spec: &str, st: &Staged) -> Result<HalfLoop> {
    let range = |s: &str| -> Result<(i64, i64)> {
        let (a, b) =
            s.split_once('-').with_context(|| format!("site {key}: {s:?} is not first-last"))?;
        Ok((a.trim().parse()?, b.trim().parse()?))
    };
    let (first, last) = if let Some((chain, r)) = spec.split_once(':') {
        let (a, b) = range(r)?;
        let find = |num: i64| {
            st.pdb_id
                .iter()
                .position(|p| p.as_ref().is_some_and(|(c, n)| c == chain && *n == num))
                .with_context(|| format!("site {key}: no residue {chain}:{num}"))
        };
        (find(a)?, find(b)?)
    } else {
        let (a, b) = range(spec)?;
        (usize::try_from(a)?, usize::try_from(b)?)
    };
    if first > last || last >= st.seq.len() {
        bail!("site {key}: {first}-{last} is not within 0-{}", st.seq.len() - 1);
    }
    Ok(HalfLoop { key: key.to_string(), range: (first, last) })
}

/// Hairpin loops no pair touches, of a length a library loop half could sit in.
fn connector_candidates(
    st: &Staged,
    stems: &[(usize, usize)],
    loops: &[InferredLoop],
    lo: usize,
    hi: usize,
) -> Vec<(usize, usize)> {
    let n = st.seq.len();
    let mut used = vec![false; n];
    for &(i, j) in stems {
        used[i] = true;
        used[j] = true;
    }
    for l in loops {
        for (i, j) in l.pairs() {
            used[i] = true;
            used[j] = true;
        }
    }
    let linked = st.linked();
    stems
        .iter()
        .filter(|&&(i, j)| j > i + 1 && (i + 1..j).all(|k| !used[k]) && (i..j).all(|k| linked[k]))
        .map(|&(i, j)| (i + 1, j - 1))
        .filter(|&(a, b)| (lo..=hi).contains(&(b + 1 - a)))
        .collect()
}

fn is_base_atom(name: &str) -> bool {
    matches!(
        name,
        "N1" | "C2"
            | "N3"
            | "C4"
            | "C5"
            | "C6"
            | "N6"
            | "N7"
            | "C8"
            | "N9"
            | "O6"
            | "N2"
            | "O2"
            | "N4"
            | "O4"
    )
}

/// The locks of a structure read from atoms, given all its pairs (stems and loops): the
/// contact clusters with at least `min_unpaired` unpaired nucleotides, and the ligand
/// pockets. Without `contact_clusters`, only the pockets.
fn find_locks(
    st: &Staged,
    pairs: &[(usize, usize)],
    contact_clusters: bool,
    min_unpaired: usize,
) -> Vec<Lock> {
    let n = st.atoms.len();
    if n == 0 {
        return Vec::new();
    }
    let mut paired = vec![false; n];
    let pairset: std::collections::HashSet<(usize, usize)> = pairs
        .iter()
        .map(|&(i, j)| {
            paired[i] = true;
            paired[j] = true;
            (i.min(j), i.max(j))
        })
        .collect();
    let cell = |x: Vec3, h: f64| -> [i64; 3] { std::array::from_fn(|k| (x[k] / h).floor() as i64) };
    let mut grid: std::collections::HashMap<[i64; 3], Vec<(usize, Vec3)>> = Default::default();
    for (i, r) in st.atoms.iter().enumerate() {
        for (name, x) in r {
            if is_base_atom(name) {
                grid.entry(cell(*x, LOCK_CONTACT_A)).or_default().push((i, *x));
            }
        }
    }
    let mut edges: std::collections::BTreeSet<(usize, usize)> = Default::default();
    for (c, list) in &grid {
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(other) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &(i, x) in list {
                        for &(j, y) in other {
                            if j <= i + 1 || dist(x, y) >= LOCK_CONTACT_A {
                                continue;
                            }
                            if (paired[i] && paired[j]) || pairset.contains(&(i, j)) {
                                continue;
                            }
                            edges.insert((i, j));
                        }
                    }
                }
            }
        }
    }
    // Clusters of the contact graph.
    let mut root: Vec<usize> = (0..n).collect();
    fn find(root: &mut [usize], mut x: usize) -> usize {
        while root[x] != x {
            root[x] = root[root[x]];
            x = root[x];
        }
        x
    }
    for &(i, j) in &edges {
        let (a, b) = (find(&mut root, i), find(&mut root, j));
        root[a] = b;
    }
    let mut members: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for &(i, j) in &edges {
        for x in [i, j] {
            let r = find(&mut root, x);
            members.entry(r).or_default().push(x);
        }
    }
    let mut cells: Vec<(std::collections::BTreeSet<usize>, String)> = Vec::new();
    let clusters: Vec<std::collections::BTreeSet<usize>> = if contact_clusters {
        members.into_values().map(|v| v.into_iter().collect()).collect()
    } else {
        Vec::new()
    };
    for c in &clusters {
        let un = c.iter().filter(|&&x| !paired[x]).count();
        if un >= min_unpaired {
            cells.push((
                c.clone(),
                format!("{un} unpaired nucleotides in unexplained base contacts"),
            ));
        }
    }
    for lg in &st.ligands {
        let heavy: Vec<Vec3> = lg
            .atoms
            .iter()
            .filter(|(_, e, _)| !e.eq_ignore_ascii_case("H"))
            .map(|(_, _, x)| *x)
            .collect();
        if heavy.len() < 2 {
            continue; // an ion, not a pocket
        }
        let pocket: std::collections::BTreeSet<usize> = st
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, r)| {
                r.iter().any(|(_, x)| heavy.iter().any(|y| dist(*x, *y) < LOCK_LIGAND_A))
            })
            .map(|(i, _)| i)
            .collect();
        if pocket.is_empty() {
            continue;
        }
        let mut c = pocket.clone();
        // The pocket's pairs are part of it: their partners come too, so both halves of each
        // pair keep their measured atoms.
        for &(i, j) in pairs {
            if pocket.contains(&i) || pocket.contains(&j) {
                c.insert(i);
                c.insert(j);
            }
        }
        for cl in &clusters {
            if !cl.is_disjoint(&pocket) {
                c.extend(cl.iter().copied());
            }
        }
        cells
            .push((c, format!("pocket of ligand {} {}:{}", lg.id.name, lg.id.chain, lg.id.number)));
    }
    // Merge overlapping cells.
    let mut merged: Vec<(std::collections::BTreeSet<usize>, String)> = Vec::new();
    for (c, why) in cells {
        match merged.iter().position(|(m, _)| !m.is_disjoint(&c)) {
            Some(k) => {
                merged[k].0.extend(c);
                merged[k].1 = format!("{}; {why}", merged[k].1);
            }
            None => merged.push((c, why)),
        }
    }
    let linked = st.linked();
    merged
        .into_iter()
        .map(|(mut c, reason)| {
            hold_whole_runs(&mut c, &paired, &linked);
            let contacts =
                edges.iter().copied().filter(|(i, j)| c.contains(i) && c.contains(j)).collect();
            Lock { sites: c.into_iter().collect(), contacts, reason }
        })
        .collect()
}

/// The unpaired runs of the library loops' halves and of the connector `sites`, each whole:
/// grown over linked unpaired nucleotides to the stem on either side.
fn loop_runs(
    st: &Staged,
    stems: &[(usize, usize)],
    loops: &[InferredLoop],
    sites: &[HalfLoop],
) -> std::collections::BTreeSet<usize> {
    let n = st.atoms.len();
    if n == 0 {
        // A configuration carries no atoms and takes no lock.
        return std::collections::BTreeSet::new();
    }
    let linked = st.linked();
    let mut stem = vec![false; n];
    for &(i, j) in stems {
        stem[i] = true;
        stem[j] = true;
    }
    let mut runs = std::collections::BTreeSet::new();
    for (a, b) in loops.iter().flat_map(|l| [l.fwd, l.rev]).chain(sites.iter().map(|h| h.range)) {
        let (mut lo, mut hi) = (a, b);
        while lo > 0 && linked[lo - 1] && !stem[lo - 1] {
            lo -= 1;
        }
        while hi + 1 < n && linked[hi] && !stem[hi + 1] {
            hi += 1;
        }
        runs.extend(lo..=hi);
    }
    runs
}

/// The locks of a structure read from atoms by its interaction network. Library loops and the
/// connector `sites` given (each half's unpaired run, flanks included) are their templates'
/// and the joins', and take no part. Every other
/// unpaired nucleotide that is anchored (an H-bond to a non-neighbor, phosphate oxygens
/// aside, or a stack on one) or stacked joins a module with those it contacts or is linked
/// to, through the stem pairs it touches. A module with `min_module` anchored nucleotides
/// is split by rigid component ([`rigid_components`], bars as [`HBOND_BARS`] says); a piece
/// with `min_piece` is locked with the stem
/// nucleotides of its component that it touches, their partners, and any unpaired
/// nucleotide between two of its sites. A piece's free neighbors and other pieces stay to
/// the model.
///
/// [`rigid_components`]: rnatwine_core::analysis::rigidity::rigid_components
fn interaction_locks(
    st: &Staged,
    stems: &[(usize, usize)],
    loops: &[InferredLoop],
    sites: &[HalfLoop],
    min_module: usize,
    min_piece: usize,
) -> Vec<Lock> {
    use rnatwine_core::analysis::rigidity;
    use std::collections::{BTreeMap, BTreeSet};
    let n = st.atoms.len();
    if n == 0 {
        return Vec::new();
    }
    let linked = st.linked();
    let link =
        |a: usize, b: usize| a.abs_diff(b) == 1 && linked.get(a.min(b)).copied().unwrap_or(false);
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(i, j) in stems {
        partner.insert(i, j);
        partner.insert(j, i);
    }
    let stem = |x: usize| partner.contains_key(&x);
    let library = loop_runs(st, stems, loops, sites);
    let free: BTreeSet<usize> = (0..n).filter(|&x| !stem(x) && !library.contains(&x)).collect();
    let found = contacts::contacts(&st.atoms, &st.seq);
    let used: Vec<&contacts::Contact> =
        found.iter().filter(|c| !c.touches_phosphate() && !link(c.i, c.j)).collect();
    let stacks: Vec<&contacts::Contact> =
        found.iter().filter(|c| matches!(c.kind, contacts::ContactKind::Stack { .. })).collect();
    // Rigidity: contacts, stem pair steps and covalent links as bars.
    let pair_set: BTreeSet<(usize, usize)> =
        stems.iter().map(|&(i, j)| (i.min(j), i.max(j))).collect();
    let mut steps: BTreeSet<(usize, usize)> = BTreeSet::new();
    for &(i, j) in &pair_set {
        if j >= 2 && pair_set.contains(&(i + 1, j - 1)) && linked[i] && linked[j - 1] {
            steps.insert((i, i + 1));
            steps.insert((j - 1, j));
        }
    }
    let mut bars: Vec<(usize, usize, usize)> = Vec::new();
    for c in &used {
        if matches!(c.kind, contacts::ContactKind::HBond { .. }) {
            bars.push((c.i, c.j, HBOND_BARS));
        }
    }
    for c in &stacks {
        let seam = stem(c.i) && stem(c.j) && !steps.contains(&(c.i.min(c.j), c.i.max(c.j)));
        bars.push((c.i, c.j, if seam { SEAM_STACK_BARS } else { STACK_BARS }));
    }
    bars.extend(steps.iter().map(|&(a, b)| (a, b, STACK_BARS)));
    bars.extend((0..n.saturating_sub(1)).filter(|&k| linked[k]).map(|k| (k, k + 1, LINK_BARS)));
    let comp = rigidity::rigid_components(n, &bars);
    // Modules over anchored and stacked unpaired nucleotides, joined through stem pairs.
    let mut touch: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for c in used.iter().chain(&stacks) {
        touch.entry(c.i).or_default().insert(c.j);
        touch.entry(c.j).or_default().insert(c.i);
    }
    let anchored: BTreeSet<usize> = free
        .iter()
        .copied()
        .filter(|&x| touch.get(&x).is_some_and(|t| t.iter().any(|&y| !link(x, y))))
        .collect();
    let stacked: BTreeSet<usize> =
        stacks.iter().flat_map(|c| [c.i, c.j]).filter(|x| free.contains(x)).collect();
    let members: BTreeSet<usize> = anchored.union(&stacked).copied().collect();
    let mut root: Vec<usize> = (0..2 * n).collect();
    fn find(root: &mut [usize], mut x: usize) -> usize {
        while root[x] != x {
            root[x] = root[root[x]];
            x = root[x];
        }
        x
    }
    // Node of a stem nucleotide: its pair, as n + the pair's 5' index.
    let node = |y: usize| if stem(y) { n + y.min(partner[&y]) } else { y };
    for &x in &members {
        let near = touch.get(&x).into_iter().flatten().copied();
        let along = [x.wrapping_sub(1), x + 1].into_iter().filter(|&y| y < n && link(x, y));
        for y in near.chain(along) {
            if members.contains(&y) || stem(y) {
                let (a, b) = (find(&mut root, x), find(&mut root, node(y)));
                root[a] = b;
            }
        }
    }
    let mut modules: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &x in &members {
        modules.entry(find(&mut root, x)).or_default().push(x);
    }
    let mut locks = Vec::new();
    for module in modules.values() {
        let n_anchored = module.iter().filter(|x| anchored.contains(x)).count();
        if n_anchored < min_module {
            continue;
        }
        let mut by_comp: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for &x in module {
            by_comp.entry(comp[x]).or_default().insert(x);
        }
        for (c, mem) in by_comp {
            let k = mem.iter().filter(|x| anchored.contains(x)).count();
            if k < min_piece {
                continue;
            }
            let mut sites = mem.clone();
            for &x in &mem {
                let near = touch.get(&x).into_iter().flatten().copied();
                let along = [x.wrapping_sub(1), x + 1].into_iter().filter(|&y| y < n && link(x, y));
                for y in near.chain(along) {
                    if stem(y) && comp[y] == c {
                        sites.insert(y);
                        sites.insert(partner[&y]);
                    }
                }
            }
            loop {
                let fill: Vec<usize> = free
                    .iter()
                    .copied()
                    .filter(|&x| {
                        !sites.contains(&x)
                            && x > 0
                            && link(x - 1, x)
                            && link(x, x + 1)
                            && sites.contains(&(x - 1))
                            && sites.contains(&(x + 1))
                    })
                    .collect();
                if fill.is_empty() {
                    break;
                }
                sites.extend(fill);
            }
            let inside: Vec<(usize, usize)> = used
                .iter()
                .chain(&stacks)
                .filter(|c| sites.contains(&c.i) && sites.contains(&c.j))
                .map(|c| (c.i.min(c.j), c.i.max(c.j)))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let n_hb = used
                .iter()
                .filter(|c| {
                    matches!(c.kind, contacts::ContactKind::HBond { .. })
                        && sites.contains(&c.i)
                        && sites.contains(&c.j)
                })
                .count();
            let n_st =
                stacks.iter().filter(|c| sites.contains(&c.i) && sites.contains(&c.j)).count();
            locks.push(Lock {
                reason: format!(
                    "rigid interaction cluster: {k} anchored of {} unpaired nucleotides, \
                     {n_hb} H-bonds, {n_st} stacks",
                    mem.len()
                ),
                sites: sites.into_iter().collect(),
                contacts: inside,
            });
        }
    }
    merge_locks(locks, Vec::new())
}

/// `a` and `b` as one list, overlapping locks merged (sites and contacts united, reasons
/// joined).
fn merge_locks(a: Vec<Lock>, b: Vec<Lock>) -> Vec<Lock> {
    let mut out: Vec<Lock> = Vec::new();
    for l in a.into_iter().chain(b) {
        let mut cur = l;
        while let Some(k) =
            out.iter().position(|m| m.sites.iter().any(|s| cur.sites.binary_search(s).is_ok()))
        {
            let m = out.remove(k);
            let mut sites: Vec<usize> = m.sites.into_iter().chain(cur.sites).collect();
            sites.sort_unstable();
            sites.dedup();
            let mut contacts: Vec<(usize, usize)> =
                m.contacts.into_iter().chain(cur.contacts).collect();
            contacts.sort_unstable();
            contacts.dedup();
            cur = Lock { sites, contacts, reason: format!("{}; {}", m.reason, cur.reason) };
        }
        out.push(cur);
    }
    out.sort_by_key(|l| l.sites.first().copied().unwrap_or(0));
    out
}

/// `found` with each of `new` laid over it: a new lock joins every lock it shares a
/// nucleotide with (in the place of the first), or comes after them all. The locks of `found`
/// are otherwise left as they are, in their order.
fn add_locks(found: Vec<Lock>, new: Vec<Lock>) -> Vec<Lock> {
    let mut out = found;
    for l in new {
        let hit: Vec<usize> = (0..out.len())
            .filter(|&k| out[k].sites.iter().any(|s| l.sites.binary_search(s).is_ok()))
            .collect();
        let Some(&first) = hit.first() else {
            out.push(l);
            continue;
        };
        let mut sites = l.sites;
        let mut contacts = l.contacts;
        let mut reasons = Vec::new();
        for &k in &hit {
            sites.extend(out[k].sites.iter().copied());
            contacts.extend(out[k].contacts.iter().copied());
            reasons.push(out[k].reason.clone());
        }
        reasons.push(l.reason);
        sites.sort_unstable();
        sites.dedup();
        contacts.sort_unstable();
        contacts.dedup();
        out[first] = Lock { sites, contacts, reason: reasons.join("; ") };
        for &k in hit.iter().skip(1).rev() {
            out.remove(k);
        }
    }
    out
}

/// Grows a lock to every unpaired run it touches, whole, and the paired nucleotides flanking
/// them: a nucleotide of a run the contacts missed (flipped out, say) is still held, so the
/// graft meets the model only at the stems.
fn hold_whole_runs(c: &mut std::collections::BTreeSet<usize>, paired: &[bool], linked: &[bool]) {
    let n = paired.len();
    let step = |i: usize| linked.get(i).copied().unwrap_or(false);
    let seeds: Vec<usize> = c.iter().copied().filter(|&x| !paired[x]).collect();
    for u in seeds {
        let mut a = u;
        while a >= 1 && step(a - 1) && !paired[a - 1] {
            a -= 1;
        }
        let mut b = u;
        while b + 1 < n && step(b) && !paired[b + 1] {
            b += 1;
        }
        c.extend(a..=b);
    }
    let unpaired: Vec<usize> = c.iter().copied().filter(|&x| !paired[x]).collect();
    for u in unpaired {
        if u >= 1 && step(u - 1) && paired[u - 1] {
            c.insert(u - 1);
        }
        if u + 1 < n && step(u) && paired[u + 1] {
            c.insert(u + 1);
        }
    }
}

/// Locks for crossing pairings no stem, loop or lock holds: each helix (pairs, outermost
/// first) with at least [`LOCK_CROSSING_MIN_WC`] consecutive Watson-Crick pairs, every
/// nucleotide with atoms (`has_atoms`) and not all of them in `locked` already, is held with
/// the unpaired runs it lies in, whole, and their flanking stem nucleotides ([`hold_whole_runs`];
/// `pairs`: the stems and loops). Its own pairs are the lock's contacts.
fn crossing_locks(
    seq: &[char],
    linked: &[bool],
    has_atoms: impl Fn(usize) -> bool,
    helices: &[Vec<(usize, usize)>],
    pairs: &[(usize, usize)],
    locked: &std::collections::BTreeSet<usize>,
) -> Vec<Lock> {
    let n = seq.len();
    let mut paired = vec![false; n];
    for &(i, j) in pairs {
        for x in [i, j] {
            if let Some(p) = paired.get_mut(x) {
                *p = true;
            }
        }
    }
    let mut out = Vec::new();
    for h in helices {
        let (mut run, mut best) = (0usize, 0usize);
        for &(i, j) in h {
            let wc = i < n && j < n && infer::watson_crick(seq[i], seq[j]);
            run = if wc { run + 1 } else { 0 };
            best = best.max(run);
        }
        let nts: Vec<usize> = h.iter().flat_map(|&(i, j)| [i, j]).collect();
        if best < LOCK_CROSSING_MIN_WC
            || nts.iter().any(|&x| x >= n || paired[x] || !has_atoms(x))
            || nts.iter().all(|x| locked.contains(x))
        {
            continue;
        }
        let mut c: std::collections::BTreeSet<usize> = nts.iter().copied().collect();
        hold_whole_runs(&mut c, &paired, linked);
        let ((a, b), k) = (h[0], h.len());
        let mut contacts: Vec<(usize, usize)> =
            h.iter().map(|&(i, j)| (i.min(j), i.max(j))).collect();
        contacts.sort_unstable();
        out.push(Lock {
            sites: c.into_iter().collect(),
            contacts,
            reason: format!(
                "{k} crossing pair(s) {a}-{} / {}-{b} between unpaired runs, which no stem or loop holds",
                a + k - 1,
                b + 1 - k
            ),
        });
    }
    out
}

/// Nucleotides a ligand is carried by at export: those with a heavy atom within
/// [`LOCK_LIGAND_A`] of it; for a ligand with fewer than three such (an ion at a surface), the
/// three nearest.
fn ligand_pocket(st: &Staged, lg: &pdbread::Ligand) -> Vec<usize> {
    let heavy: Vec<Vec3> = lg
        .atoms
        .iter()
        .filter(|(_, e, _)| !e.eq_ignore_ascii_case("H"))
        .map(|(_, _, x)| *x)
        .collect();
    let mut near: Vec<(f64, usize)> = st
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            r.iter()
                .flat_map(|(_, x)| heavy.iter().map(move |y| dist(*x, *y)))
                .min_by(f64::total_cmp)
                .map(|d| (d, i))
        })
        .collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    let within = near.iter().filter(|(d, _)| *d < LOCK_LIGAND_A).count();
    let mut out: Vec<usize> = near.iter().take(within.max(3)).map(|&(_, i)| i).collect();
    out.sort_unstable();
    out
}

fn render_locks(locks: &[Lock]) -> String {
    use toml::Value as V;
    let int = |x: usize| V::Integer(i64::try_from(x).unwrap_or(i64::MAX));
    let rows: Vec<V> = locks
        .iter()
        .map(|l| {
            let mut e = toml::Table::new();
            e.insert("reason".into(), V::String(l.reason.clone()));
            e.insert("sites".into(), V::Array(l.sites.iter().map(|&x| int(x)).collect()));
            e.insert(
                "contacts".into(),
                V::Array(l.contacts.iter().map(|&(i, j)| V::Array(vec![int(i), int(j)])).collect()),
            );
            V::Table(e)
        })
        .collect();
    let mut t = toml::Table::new();
    t.insert("lock".into(), V::Array(rows));
    format!(
        "# RNAtwine import locks: regions held at their imported geometry. Delete a [[lock]] to free it.\n{}",
        toml::to_string(&t).unwrap_or_default()
    )
}

/// The locked residues' atoms as read, residue number = design index + 1, chain A.
/// The imported atoms of residues `idx` in the input frame, numbered as
/// [`rnatwine_core::io::side_atoms`] says.
fn atoms_pdb(st: &Staged, idx: &std::collections::BTreeSet<usize>, what: &str) -> String {
    use rnatwine_core::io::side_atoms;
    let mut s = format!("{}\n", side_atoms::remark(what));
    let mut serial = 0;
    for &i in idx {
        let res = match st.seq[i] {
            b @ ('A' | 'C' | 'G' | 'U') => b.to_string(),
            _ => "N".into(),
        };
        let (chain, num) = side_atoms::chain_residue(i);
        for (name, x) in &st.atoms[i] {
            serial += 1;
            let nm = if name.len() < 4 { format!(" {name:<3}") } else { name.clone() };
            let el = name.chars().find(|c| c.is_ascii_alphabetic()).unwrap_or('X');
            let _ = writeln!(
                s,
                "ATOM  {:>5} {nm:<4} {res:>3} {chain}{num:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00           {el}",
                serial % 100_000, x[0], x[1], x[2]
            );
        }
    }
    s.push_str("END\n");
    s
}

/// Import `input` and write the design folder and manifest.
///
/// # Errors
/// Unreadable or inconsistent input, a dot-bracket or sequence that does not fit it, or a
/// failed write.
pub fn import(input: &Input, opts: &ImportOptions) -> Result<ImportReport> {
    let mut st = match input {
        Input::Structure(p) => stage_structure(p)?,
        Input::Oxrna { top, dat } => stage_oxrna(top, dat, opts.frame)?,
    };
    let n = st.seq.len();
    // The design folder keeps atoms as read in PDB-format side files, whose coordinate columns
    // hold -999.999 to 9999.999 A: an mmCIF input beyond them is refused before anything is
    // written.
    let (min, max) = rnatwine_pdb::write::PDB_COORD_RANGE;
    let fits = |v: f64| (min..=max).contains(&((v * 1000.0).round() / 1000.0));
    if let Some(v) = st.atoms.iter().flatten().flat_map(|(_, x)| *x).find(|&v| !fits(v)) {
        bail!(
            "the input's coordinates reach {v:.0} A, past what the design folder's atom files hold \
             ({min} to {max} A); translate the structure toward the origin and import it again"
        );
    }
    if let Some(s) = &opts.sequence {
        let text = if Path::new(s).is_file() { std::fs::read_to_string(s)? } else { s.clone() };
        let seq: Vec<char> = text
            .lines()
            .filter(|l| !l.starts_with('>'))
            .flat_map(str::chars)
            .filter(|c| !c.is_whitespace() && *c != '&')
            .map(|c| if c.eq_ignore_ascii_case(&'T') { 'U' } else { c.to_ascii_uppercase() })
            .collect();
        if seq.len() != n {
            bail!("the sequence given has {} bases, the structure {n} nucleotides", seq.len());
        }
        let changed = seq.iter().zip(&st.seq).filter(|(a, b)| a != b).count();
        st.notes.push(format!("sequence replaced as given ({changed} bases changed)"));
        st.seq = seq;
    }
    let linked = st.linked();
    let lib = rnatwine_core::model::kl_library::lengths();
    let (lo, hi) = (lib.iter().copied().min().unwrap_or(4), lib.iter().copied().max().unwrap_or(7));
    // Loops are keyed 1, 2, ...: a site keyed by digits alone is namespaced `x<digits>`, as
    // ROAD's `X` connectors, so a bare connector symbol never collides with a loop key.
    let halves = opts
        .sites
        .iter()
        .map(|(k, v)| {
            let key = site_key(k);
            if key != *k {
                st.notes.push(format!("site {k} keyed {key}: loop keys are digits"));
            }
            parse_site(&key, v, &st)
        })
        .collect::<Result<Vec<_>>>()?;
    let reserved: Vec<usize> = halves.iter().flat_map(|h| h.range.0..=h.range.1).collect();
    let mut seq_ambiguous: Vec<infer::Halves> = Vec::new();
    let (pair_source, stems, loops, crossing_left, ambiguous, drawn_pairs) =
        if let Some(db) = &opts.dot_bracket {
            let (stems, loops) = parse_dot_bracket(db, &st)?;
            ("dot-bracket", stems, loops, Vec::new(), Vec::new(), Vec::new())
        } else {
            let (pairs, source) = match st.forces_pairs.take() {
                Some(p) => (p, "forces"),
                None => (infer::frame_pairs(&st.site_nm, &st.a1, &st.seq, &linked), "inferred"),
            };
            let sp = infer::split(&pairs, &linked, lo..=hi);
            // Given pairs are the loops as declared; only inferred pairs are searched by sequence.
            let (min_seq, max_seq) = if source == "forces" {
                (usize::MAX, usize::MAX)
            } else {
                (infer::SEQUENCE_LOOP_MIN_BP.max(lo), hi)
            };
            let search = infer::loop_search(
                &st.seq,
                &sp.stems,
                &sp.crossing,
                &linked,
                &reserved,
                min_seq,
                max_seq,
            );
            // A stamped sequence pairs with several partners; the drawing decides when exactly one
            // of a run's rivals is drawn closed.
            let centre = |a: usize, b: usize| -> Vec3 {
                let k = (b + 1 - a) as f64;
                std::array::from_fn(|c| (a..=b).map(|i| st.site_nm[i][c]).sum::<f64>() / k)
            };
            let (settled, left) = infer::settle_by_drawing(&search.ambiguous, |(f, r)| {
                dist(centre(f.0, f.1), centre(r.0, r.1))
            });
            let mut loops = search.loops;
            loops.extend(settled);
            loops.sort_by_key(|l| l.fwd);
            seq_ambiguous = left;
            let in_loop = |p: (usize, usize)| loops.iter().any(|l| l.pairs().contains(&p));
            let left = sp
                .crossing
                .iter()
                .filter(|h| !h.iter().any(|&p| in_loop(p)))
                .map(|h| (h[0], h.len()))
                .collect();
            (source, sp.stems, loops, left, sp.ambiguous, pairs)
        };
    // Each loop's architecture from where its halves sit ([`kl_context`]). An inferred or
    // declared loop that fits no class is not a kissing loop: it is released, and a structure
    // with atoms then locks it. A dot-bracket's loops are kept as given, classified or not.
    let (mut stems, loops) = (stems, loops);
    let partner = kl_context::partner_of(n, &stems);
    let judge = pair_source != "dot-bracket";
    let (mut kept, mut loop_class, mut loop_context, mut context_released) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for l in loops {
        match kl_context::resolve_with(&l, &partner, &st.seq, &linked, true) {
            kl_context::Verdict::Loop { class, loop_, how }
                if judge || how == kl_context::Resolution::AsFound =>
            {
                let word = match &how {
                    kl_context::Resolution::AsFound => "as found".to_string(),
                    kl_context::Resolution::ClosingAdded(a) => {
                        stems.extend(a.iter().copied());
                        format!("{} closing pair(s) added", a.len())
                    }
                    kl_context::Resolution::Register => format!(
                        "register set by context (drawn {}-{} / {}-{})",
                        l.fwd.0, l.fwd.1, l.rev.0, l.rev.1
                    ),
                };
                kept.push(loop_);
                loop_class.push(Some(class));
                loop_context.push(word);
            }
            kl_context::Verdict::Released(why) if judge => {
                context_released.push(((l.fwd, l.rev), why))
            }
            _ => {
                kept.push(l);
                loop_class.push(None);
                loop_context.push("as given, no kissing-loop context".to_string());
            }
        }
    }
    stems.sort_unstable();
    stems.dedup();
    // Loops whose letters do not pair (stamped rather than designed) and whose halves are not
    // drawn paired, read from their context and the drawing: halves of a class's shape drawn
    // together, each the other's nearest ([`kl_context::context_loops`]).
    let mut crossing_left = crossing_left;
    if judge {
        let partner = kl_context::partner_of(n, &stems);
        let mut free: Vec<bool> = partner.iter().map(|&p| p == usize::MAX).collect();
        let taken = kept.iter().flat_map(InferredLoop::pairs).flat_map(|(a, b)| [a, b]);
        for i in taken.chain(reserved.iter().copied()) {
            if let Some(f) = free.get_mut(i) {
                *f = false;
            }
        }
        for (l, class) in kl_context::context_loops(&partner, &linked, &free, &st.site_nm) {
            let inside =
                |i: usize| (l.fwd.0..=l.fwd.1).contains(&i) || (l.rev.0..=l.rev.1).contains(&i);
            // A crossing contact between the two halves is this loop drawn off register.
            crossing_left.retain(|((a, b), _)| !(inside(*a) && inside(*b)));
            kept.push(l);
            loop_class.push(Some(class));
            loop_context
                .push("read from its context and the drawing; the letters do not pair".into());
        }
    }
    let loops = kept;
    for h in &halves {
        if h.key.parse::<usize>().is_ok_and(|k| (1..=loops.len()).contains(&k))
            || halves.iter().filter(|g| g.key == h.key).count() > 1
        {
            bail!(
                "site key {:?} is taken: loops are keyed 1-{}, and site keys must differ",
                h.key,
                loops.len()
            );
        }
    }
    let candidates = connector_candidates(&st, &stems, &loops, lo, hi + 3);
    let all_pairs: Vec<(usize, usize)> =
        stems.iter().copied().chain(loops.iter().flat_map(InferredLoop::pairs)).collect();
    let found = match opts.cage {
        CageScheme::Cores => merge_locks(
            interaction_locks(&st, &stems, &loops, &halves, 1, 1),
            find_locks(&st, &all_pairs, false, LOCK_MIN_UNPAIRED),
        ),
        CageScheme::Contacts => find_locks(&st, &all_pairs, true, LOCK_MIN_UNPAIRED),
        CageScheme::Interactions => merge_locks(
            interaction_locks(
                &st,
                &stems,
                &loops,
                &[],
                LOCK_MIN_MODULE_ANCHORED,
                LOCK_MIN_PIECE_ANCHORED,
            ),
            find_locks(&st, &all_pairs, false, LOCK_MIN_UNPAIRED),
        ),
    };
    // Crossing pairings no loop takes (too short for one, or released as fitting no class):
    // held at their imported geometry where the structure has atoms, as a released loop is.
    // Only pairs the structure draws: a released sequence run may sit apart.
    let drawn: std::collections::HashSet<(usize, usize)> = drawn_pairs.iter().copied().collect();
    let crossing_helices: Vec<Vec<(usize, usize)>> =
        crossing_left
            .iter()
            .map(|&((i, j), k)| (0..k).map(|d| (i + d, j - d)).collect::<Vec<_>>())
            .chain(context_released.iter().map(|&((f, r), _)| {
                (0..=f.1 - f.0).map(|d| (f.0 + d, r.1 - d)).collect::<Vec<_>>()
            }))
            .filter(|h| h.iter().all(|p| drawn.contains(p)))
            .collect();
    let locked: std::collections::BTreeSet<usize> =
        found.iter().flat_map(|l| l.sites.iter().copied()).collect();
    let found = add_locks(
        found,
        crossing_locks(
            &st.seq,
            &linked,
            |i| st.atoms.get(i).is_some_and(|a| !a.is_empty()),
            &crossing_helices,
            &all_pairs,
            &locked,
        ),
    );
    let (locks, locks_declined): (Vec<Lock>, Vec<Lock>) =
        found.into_iter().partition(|l| !l.sites.iter().any(|s| opts.unlock.contains(s)));
    let name = design_name(input, opts);
    let out_dir = out_dir(input, opts);
    let design = DesignOut {
        name: &name,
        seq: &st.seq,
        strand_lengths: &st.strand_lengths,
        site_nm: &st.site_nm,
        a1: &st.a1,
        a3: &st.a3,
        stems: &stems,
        loops: &loops,
        halves: &halves,
    };
    let paths = write_design::write_design(&out_dir, &design)?;
    // Exactly the `.txt`'s structure line, `&` between strands.
    let dot_bracket = infer::dot_bracket(n, &stems, &loops, &design.linked());
    let locks_path = rnatwine_core::io::locks::path_beside(&paths.dat);
    let _ = std::fs::remove_file(&locks_path);
    if !locks.is_empty() {
        std::fs::write(&locks_path, render_locks(&locks))
            .with_context(|| format!("writing {}", locks_path.display()))?;
        let p = out_dir.join(format!("{name}.locked_atoms.pdb"));
        let sites = locks.iter().flat_map(|l| l.sites.iter().copied()).collect();
        std::fs::write(&p, atoms_pdb(&st, &sites, "locked residues"))
            .with_context(|| format!("writing {}", p.display()))?;
    }
    // Every residue outside the stems as read (loops, kissing-loop halves, single strands):
    // the export places a run from these wherever its sites still fit the input.
    let _ = std::fs::remove_file(out_dir.join(format!("{name}.unpaired_atoms.pdb")));
    let loop_path = out_dir.join(format!("{name}.loop_atoms.pdb"));
    let _ = std::fs::remove_file(&loop_path);
    let in_stem: std::collections::BTreeSet<usize> =
        stems.iter().flat_map(|&(i, j)| [i, j]).collect();
    let outside: std::collections::BTreeSet<usize> = (0..n)
        .filter(|i| !in_stem.contains(i) && st.atoms.get(*i).is_some_and(|a| !a.is_empty()))
        .collect();
    if !outside.is_empty() {
        std::fs::write(&loop_path, atoms_pdb(&st, &outside, "residues outside the stems"))
            .with_context(|| format!("writing {}", loop_path.display()))?;
    }
    let ligands = if st.ligands.is_empty() {
        None
    } else {
        let p = out_dir.join(format!("{name}.ligands.pdb"));
        std::fs::write(&p, ligand_pdb(&st.ligands))
            .with_context(|| format!("writing {}", p.display()))?;
        Some(p)
    };
    let centroid = |a: usize, b: usize| {
        let k = (b + 1 - a) as f64;
        std::array::from_fn::<f64, 3, _>(|c| (a..=b).map(|i| st.site_nm[i][c]).sum::<f64>() / k)
    };
    let loop_drawn_nm = loops
        .iter()
        .map(|l| dist(centroid(l.fwd.0, l.fwd.1), centroid(l.rev.0, l.rev.1)))
        .collect();
    let report = ImportReport {
        name: name.clone(),
        paths,
        manifest: out_dir.join(format!("{name}.import.toml")),
        ligands,
        n_nt: n,
        strand_lengths: st.strand_lengths.clone(),
        pair_source,
        stems,
        loops,
        loop_drawn_nm,
        halves,
        crossing_left,
        ambiguous,
        seq_ambiguous,
        loop_class,
        loop_context,
        context_released,
        locks,
        candidates,
        breaks: st.breaks.clone(),
        fit_rms: st.fit_rms,
        oxrna_export: st.oxrna_export,
        links: st.links,
        notes: st
            .notes
            .iter()
            .cloned()
            .chain(locks_declined.iter().map(|l| {
                format!("lock over {} declined as asked ({})", site_ranges(&l.sites), l.reason)
            }))
            .collect(),
        patches: st.patches.clone(),
        dot_bracket,
        locks_declined,
        cage: opts.cage,
    };
    let manifest = render_manifest(input, &report, &st);
    std::fs::write(&report.manifest, manifest)
        .with_context(|| format!("writing {}", report.manifest.display()))?;
    Ok(report)
}

fn ligand_pdb(ligands: &[pdbread::Ligand]) -> String {
    let mut s =
        String::from("REMARK   1 ligands carried from the imported structure, in its frame\n");
    let mut serial = 0;
    for l in ligands {
        for (name, el, x) in &l.atoms {
            serial += 1;
            let nm = if name.len() < 4 { format!(" {name:<3}") } else { name.clone() };
            let chain = l.id.chain.chars().next().unwrap_or('Z');
            let _ = writeln!(
                s,
                "HETATM{:>5} {nm:<4} {:>3} {chain}{:>4}{}   {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {el:>2}",
                serial % 100_000, l.id.name, l.id.number.rem_euclid(10_000), l.id.icode, x[0], x[1], x[2]
            );
        }
    }
    s.push_str("END\n");
    s
}

fn render_manifest(input: &Input, r: &ImportReport, st: &Staged) -> String {
    use toml::Value as V;
    let mut t = toml::Table::new();
    let mut src = toml::Table::new();
    match input {
        Input::Structure(p) => {
            src.insert("kind".into(), V::String("structure".into()));
            src.insert("path".into(), V::String(p.display().to_string()));
        }
        Input::Oxrna { top, dat } => {
            src.insert("kind".into(), V::String("oxrna".into()));
            src.insert("top".into(), V::String(top.display().to_string()));
            src.insert("dat".into(), V::String(dat.display().to_string()));
        }
    }
    src.insert("rnatwine".into(), V::String(env!("CARGO_PKG_VERSION").into()));
    t.insert("source".into(), V::Table(src));
    let mut sm = toml::Table::new();
    let int = |x: usize| V::Integer(i64::try_from(x).unwrap_or(i64::MAX));
    sm.insert("nucleotides".into(), int(r.n_nt));
    sm.insert("strands".into(), V::Array(r.strand_lengths.iter().map(|&x| int(x)).collect()));
    sm.insert("pair_source".into(), V::String(r.pair_source.into()));
    sm.insert("stem_pairs".into(), int(r.stems.len()));
    sm.insert("loops".into(), int(r.loops.len()));
    sm.insert("connector_sites".into(), int(r.halves.len()));
    if r.cage != CageScheme::Contacts {
        sm.insert("cage".into(), V::String(r.cage.name().into()));
    }
    if let Some((m, x)) = r.fit_rms {
        sm.insert("template_fit_rms_median_A".into(), V::Float((m * 1e4).round() / 1e4));
        sm.insert("template_fit_rms_max_A".into(), V::Float((x * 1e4).round() / 1e4));
        sm.insert("oxrna_export".into(), V::Boolean(r.oxrna_export));
        sm.insert("patched".into(), V::Boolean(!r.patches.is_empty()));
    }
    if let Some((m, k)) = r.links {
        sm.insert("link_median_A".into(), V::Float((m * 1e3).round() / 1e3));
        sm.insert("links_stretched".into(), int(k));
    }
    t.insert("summary".into(), V::Table(sm));
    t.insert("notes".into(), V::Array(r.notes.iter().cloned().map(V::String).collect()));
    t.insert("patches".into(), V::Array(r.patches.iter().cloned().map(V::String).collect()));
    let seg = |a: usize, b: usize| st.seq[a..=b].iter().collect::<String>();
    let rows = |v: Vec<toml::Table>| V::Array(v.into_iter().map(V::Table).collect());
    t.insert(
        "loop".into(),
        rows(
            r.loops
                .iter()
                .enumerate()
                .map(|(k, l)| {
                    let mut e = toml::Table::new();
                    e.insert("key".into(), V::String((k + 1).to_string()));
                    e.insert("fwd".into(), V::Array(vec![int(l.fwd.0), int(l.fwd.1)]));
                    e.insert("rev".into(), V::Array(vec![int(l.rev.0), int(l.rev.1)]));
                    e.insert(
                        "source".into(),
                        V::String(
                            if r.pair_source == "inferred" {
                                l.source.word()
                            } else {
                                r.pair_source
                            }
                            .into(),
                        ),
                    );
                    e.insert(
                        "sequence".into(),
                        V::String(format!("{}/{}", seg(l.fwd.0, l.fwd.1), seg(l.rev.0, l.rev.1))),
                    );
                    e.insert(
                        "drawn_nm".into(),
                        V::Float((r.loop_drawn_nm[k] * 100.0).round() / 100.0),
                    );
                    e.insert(
                        "class".into(),
                        V::String(r.loop_class[k].map_or("none", kl_context::KlClass::word).into()),
                    );
                    e.insert("context".into(), V::String(r.loop_context[k].clone()));
                    e.insert(
                        "from".into(),
                        V::String(format!("{} .. {}", st.origin[l.fwd.0], st.origin[l.rev.1])),
                    );
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "site".into(),
        rows(
            r.halves
                .iter()
                .map(|h| {
                    let mut e = toml::Table::new();
                    e.insert("key".into(), V::String(h.key.clone()));
                    e.insert("range".into(), V::Array(vec![int(h.range.0), int(h.range.1)]));
                    e.insert("sequence".into(), V::String(seg(h.range.0, h.range.1)));
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "candidate".into(),
        rows(
            r.candidates
                .iter()
                .map(|&(a, b)| {
                    let mut e = toml::Table::new();
                    e.insert("range".into(), V::Array(vec![int(a), int(b)]));
                    e.insert("sequence".into(), V::String(seg(a, b)));
                    e.insert(
                        "from".into(),
                        V::String(format!("{} .. {}", st.origin[a], st.origin[b])),
                    );
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "crossing".into(),
        rows(
            r.crossing_left
                .iter()
                .map(|&((i, j), len)| {
                    let mut e = toml::Table::new();
                    e.insert("outer_pair".into(), V::Array(vec![int(i), int(j)]));
                    e.insert("pairs".into(), int(len));
                    e.insert("ambiguous".into(), V::Boolean(r.ambiguous.contains(&(i, j))));
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "ligand".into(),
        rows(
            st.ligands
                .iter()
                .map(|lg| {
                    let mut e = toml::Table::new();
                    e.insert("name".into(), V::String(lg.id.name.clone()));
                    e.insert("chain".into(), V::String(lg.id.chain.clone()));
                    e.insert("number".into(), V::Integer(lg.id.number));
                    e.insert("icode".into(), V::String(lg.id.icode.to_string().trim().to_string()));
                    e.insert("atoms".into(), int(lg.atoms.len()));
                    let contacts = ligand_pocket(st, lg);
                    // Carried with its lock when it has one, so it keeps its place among the
                    // grafted atoms.
                    let carry_by = r
                        .locks
                        .iter()
                        .find(|l| contacts.iter().all(|c| l.sites.contains(c)))
                        .map_or_else(|| contacts.clone(), |l| l.sites.clone());
                    e.insert("contacts".into(), V::Array(contacts.into_iter().map(int).collect()));
                    e.insert("carry_by".into(), V::Array(carry_by.into_iter().map(int).collect()));
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "lock".into(),
        rows(
            r.locks
                .iter()
                .map(|l| {
                    let mut e = toml::Table::new();
                    e.insert("reason".into(), V::String(l.reason.clone()));
                    e.insert("sites".into(), V::Array(l.sites.iter().map(|&x| int(x)).collect()));
                    e.insert(
                        "sequence".into(),
                        V::String(l.sites.iter().map(|&x| st.seq[x]).collect()),
                    );
                    e.insert(
                        "from".into(),
                        V::String(format!(
                            "{} .. {}",
                            st.origin[l.sites[0]],
                            st.origin[*l.sites.last().expect("non-empty")]
                        )),
                    );
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "not_a_loop".into(),
        rows(
            r.context_released
                .iter()
                .map(|((f, q), why)| {
                    let mut e = toml::Table::new();
                    e.insert("fwd".into(), V::Array(vec![int(f.0), int(f.1)]));
                    e.insert("rev".into(), V::Array(vec![int(q.0), int(q.1)]));
                    e.insert(
                        "sequence".into(),
                        V::String(format!("{}/{}", seg(f.0, f.1), seg(q.0, q.1))),
                    );
                    e.insert("reason".into(), V::String(why.clone()));
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "ambiguous_sequence".into(),
        rows(
            r.seq_ambiguous
                .iter()
                .map(|&(f, q)| {
                    let mut e = toml::Table::new();
                    e.insert("fwd".into(), V::Array(vec![int(f.0), int(f.1)]));
                    e.insert("rev".into(), V::Array(vec![int(q.0), int(q.1)]));
                    e.insert(
                        "sequence".into(),
                        V::String(format!("{}/{}", seg(f.0, f.1), seg(q.0, q.1))),
                    );
                    e
                })
                .collect(),
        ),
    );
    t.insert(
        "break".into(),
        rows(
            r.breaks
                .iter()
                .map(|b| {
                    let mut e = toml::Table::new();
                    e.insert("after".into(), int(b.after));
                    e.insert("reason".into(), V::String(b.reason.clone()));
                    e
                })
                .collect(),
        ),
    );
    t.insert("origin".into(), V::Array(st.origin.iter().cloned().map(V::String).collect()));
    format!(
        "# RNAtwine import manifest: where each part of the design folder beside it came from.\n{}",
        toml::to_string(&t).unwrap_or_default()
    )
}

/// Ascending design indices as ranges, `31-36, 40, 1637-1642`.
#[must_use]
pub fn site_ranges(sites: &[usize]) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut k = 0;
    while k < sites.len() {
        let mut e = k;
        while e + 1 < sites.len() && sites[e + 1] == sites[e] + 1 {
            e += 1;
        }
        out.push(if e == k { sites[k].to_string() } else { format!("{}-{}", sites[k], sites[e]) });
        k = e + 1;
    }
    out.join(", ")
}

/// `first-last` or a single index, as design indices for [`ImportOptions::unlock`].
///
/// # Errors
/// Not a number, or `last` before `first`.
pub fn parse_unlock(spec: &str) -> Result<Vec<usize>> {
    let num = |s: &str| {
        s.trim()
            .parse::<usize>()
            .with_context(|| format!("{spec:?}: expected FIRST-LAST or an index"))
    };
    let (a, b) = match spec.split_once('-') {
        Some((a, b)) => (num(a)?, num(b)?),
        None => (num(spec)?, num(spec)?),
    };
    if b < a {
        bail!("{spec:?}: the range runs backwards");
    }
    Ok((a..=b).collect())
}

/// `db` with every one of `pairs` (design indices, `&` separators skipped) made unpaired:
/// how a loop is declined before a re-import. Indices past the end are ignored.
#[must_use]
pub fn clear_pairs(db: &str, pairs: &[(usize, usize)]) -> String {
    let clear: std::collections::HashSet<usize> = pairs.iter().flat_map(|&(i, j)| [i, j]).collect();
    let mut k = 0;
    db.chars()
        .map(|c| {
            if c == '&' {
                return c;
            }
            let out = if clear.contains(&k) { '.' } else { c };
            k += 1;
            out
        })
        .collect()
}

/// What to decline on a re-import of `r`: loops by index into `r.loops`, locks by index into
/// `r.locks` and into `r.locks_declined` (`false` there keeps one declined).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Choices {
    /// The dot-bracket as edited; empty for the one `r` wrote.
    pub dot_bracket: String,
    pub keep_loop: Vec<bool>,
    pub keep_lock: Vec<bool>,
    pub restore_declined: Vec<bool>,
}

/// The options that re-import `r` with `c` applied, from the `base` it was imported with:
/// declined loops cleared from the dot-bracket ([`clear_pairs`]), given only when it differs
/// from the one written, so an untouched import keeps inferring; and every lock not kept, or
/// still declined, in `unlock`. A missing entry in `c` keeps.
#[must_use]
pub fn options_with(base: &ImportOptions, r: &ImportReport, c: &Choices) -> ImportOptions {
    let keeps = |v: &[bool], k: usize| v.get(k).copied().unwrap_or(true);
    let cleared: Vec<(usize, usize)> = r
        .loops
        .iter()
        .enumerate()
        .filter(|(k, _)| !keeps(&c.keep_loop, *k))
        .flat_map(|(_, l)| l.pairs())
        .collect();
    let edited = if c.dot_bracket.is_empty() { &r.dot_bracket } else { &c.dot_bracket };
    let db = clear_pairs(edited, &cleared);
    let mut unlock: Vec<usize> = r
        .locks
        .iter()
        .enumerate()
        .filter(|(k, _)| !keeps(&c.keep_lock, *k))
        .chain(
            r.locks_declined
                .iter()
                .enumerate()
                .filter(|(k, _)| !c.restore_declined.get(*k).copied().unwrap_or(false)),
        )
        .flat_map(|(_, l)| l.sites.iter().copied())
        .collect();
    unlock.sort_unstable();
    unlock.dedup();
    ImportOptions {
        dot_bracket: if db == r.dot_bracket { base.dot_bracket.clone() } else { Some(db) },
        unlock,
        ..base.clone()
    }
}

/// An import finished on a worker thread: its report, and the rebuild comparison when that
/// ran (`Err` with why when it did not; the import itself stands).
#[derive(Debug)]
pub struct Imported {
    pub report: ImportReport,
    pub comparison: std::result::Result<Comparison, String>,
}

/// An import and its rebuild comparison running on a worker thread; poll once per frame.
pub struct ImportHandle {
    result: std::sync::mpsc::Receiver<std::result::Result<Imported, String>>,
}

impl ImportHandle {
    /// Start `import`, then [`rebuild_and_compare`] under `flags`, on a worker thread.
    #[must_use]
    pub fn spawn(input: Input, opts: ImportOptions, flags: rnatwine_core::config::Flags) -> Self {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let out = import(&input, &opts).map_err(|e| format!("{e:#}")).map(|report| {
                let comparison =
                    rebuild_and_compare(&input, &report, &flags).map_err(|e| format!("{e:#}"));
                Imported { report, comparison }
            });
            let _ = tx.send(out);
        });
        Self { result: rx }
    }

    /// The outcome once it is ready, exactly once; `None` while running. A worker that died
    /// without answering reads as an error.
    pub fn poll(&mut self) -> Option<std::result::Result<Imported, String>> {
        match self.result.try_recv() {
            Ok(x) => Some(x),
            Err(std::sync::mpsc::TryRecvError::Empty) => None,
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                Some(Err("the import worker stopped without a result".into()))
            }
        }
    }
}

/// The input and its clean rebuild, measured alike ([`rnatwine_pdb::quality`]).
#[derive(Debug, Clone)]
pub struct Comparison {
    /// The input's quality, over the residues the design kept, in design order; `None` for an
    /// oxRNA configuration, which has no atoms.
    pub input: Option<rnatwine_pdb::quality::Quality>,
    pub rebuild: rnatwine_pdb::quality::Quality,
    /// C1' rms between input and rebuild after superposition, A.
    pub c1_rms: Option<f64>,
    /// The rebuild written in the input's numbering: `<name>_rebuild.cif` for an mmCIF input
    /// or a model larger than a PDB holds, `<name>_rebuild.pdb` otherwise.
    pub rebuild_path: PathBuf,
    /// Hard contacts of the coarse model at the imported positions, by the stems (or unpaired
    /// runs) they join ([`rnatwine_core::analysis::report::hard_contacts_within`]): helices
    /// drawn through each other, named.
    pub coarse_contacts: (usize, Vec<rnatwine_core::analysis::report::ContactGroup>),
}

/// Severe atom clashes per 1000 nucleotides in the clean rebuild above which an input is
/// reported as untrustworthy: its helices are drawn through each other, which the relax
/// cannot undo. Clean rebuilds of designs and deposits read 0-13.
pub const REBUILD_SEVERE_PER_1000_MAX: f64 = 50.0;

impl Comparison {
    /// Severe atom clashes in the rebuild per 1000 nucleotides.
    #[must_use]
    pub fn severe_per_1000(&self) -> f64 {
        1000.0 * self.rebuild.n_severe as f64 / self.rebuild.n_residues.max(1) as f64
    }

    /// The warning when the rebuild keeps more severe clashes than
    /// [`REBUILD_SEVERE_PER_1000_MAX`]; `None` otherwise.
    #[must_use]
    pub fn untrustworthy_line(&self) -> Option<String> {
        (self.severe_per_1000() > REBUILD_SEVERE_PER_1000_MAX)
            .then(|| untrustworthy_text(self.rebuild.n_severe, self.severe_per_1000()))
    }
}

fn untrustworthy_text(n_severe: usize, per_1000: f64) -> String {
    format!(
        "UNTRUSTWORTHY INPUT: the rebuild keeps {n_severe} severe atom clashes ({per_1000:.1} per \
         1000 nt, above {REBUILD_SEVERE_PER_1000_MAX:.0}); helices drawn through each other are \
         not pulled apart by the relax, so read every result of this design with that"
    )
}

/// Record the rebuild's severe clash count in the manifest's `[rebuild]` table, so a later
/// relax can repeat the warning.
fn record_rebuild(manifest: &Path, c: &Comparison) -> Result<()> {
    let text = std::fs::read_to_string(manifest)
        .with_context(|| format!("reading {}", manifest.display()))?;
    let mut t: toml::Table =
        toml::from_str(&text).with_context(|| format!("parsing {}", manifest.display()))?;
    let mut e = toml::Table::new();
    let n = i64::try_from(c.rebuild.n_severe).unwrap_or(i64::MAX);
    let nt = i64::try_from(c.rebuild.n_residues).unwrap_or(i64::MAX);
    e.insert("severe_clashes".into(), toml::Value::Integer(n));
    e.insert("residues".into(), toml::Value::Integer(nt));
    e.insert("severe_per_1000".into(), toml::Value::Float(c.severe_per_1000()));
    e.insert("untrustworthy".into(), toml::Value::Boolean(c.untrustworthy_line().is_some()));
    t.insert("rebuild".into(), toml::Value::Table(e));
    let head: String =
        text.lines().take_while(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
    std::fs::write(manifest, format!("{head}{}", toml::to_string(&t).unwrap_or_default()))
        .with_context(|| format!("writing {}", manifest.display()))
}

/// The untrustworthy-input warning recorded beside `dat` (`<stem>.import.toml`, `[rebuild]`),
/// or `None`: not an import, imported before the record existed, or a clean rebuild.
#[must_use]
pub fn untrustworthy_input(dat: &Path) -> Option<String> {
    let m = dat.with_extension("import.toml");
    let t: toml::Table = toml::from_str(&std::fs::read_to_string(m).ok()?).ok()?;
    let r = t.get("rebuild")?.as_table()?;
    if !r.get("untrustworthy")?.as_bool()? {
        return None;
    }
    let n = usize::try_from(r.get("severe_clashes")?.as_integer()?).ok()?;
    Some(untrustworthy_text(n, r.get("severe_per_1000")?.as_float()?))
}

/// The largest extent of `pos` (nm) along x, y or z, in A.
fn largest_span_a(pos: &rnatwine_core::geom::Positions) -> f64 {
    (0..3)
        .map(|k| {
            let v = (0..pos.len()).map(|i| pos.row(i)[k]);
            let (lo, hi) =
                v.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
            (hi - lo) * 10.0
        })
        .fold(0.0f64, f64::max)
}

/// The format a rebuild is written in: mmCIF for an mmCIF input, or for a model whose atoms
/// would not fit a PDB's coordinate columns (atoms sit within a few A of their nucleotide's
/// centre; 50 A covers them), PDB otherwise.
fn rebuild_extension(cif_in: bool, span_a: f64) -> &'static str {
    let (min, max) = rnatwine_pdb::write::PDB_COORD_RANGE;
    if cif_in || span_a + 50.0 > max - min {
        "cif"
    } else {
        "pdb"
    }
}

/// Rebuild the imported design at its imported positions (the pre-relax export, source
/// numbered) and measure it against the input. The rebuild's severe clash count is recorded in
/// the manifest ([`untrustworthy_input`]).
///
/// # Errors
/// The design does not build or export, or a structure does not read back.
pub fn rebuild_and_compare(
    src: &Input,
    r: &ImportReport,
    flags: &rnatwine_core::config::Flags,
) -> Result<Comparison> {
    use rnatwine_pdb::quality;
    let files = crate::session::DesignFiles::discover(&r.paths.dat)?;
    let opts = crate::session::build_options(&files, flags, None, None)?;
    let case =
        rnatwine_core::model::build::build_case(&files.dat, &files.forces, &files.txt, &opts)?;
    // An mmCIF input's numbering (chain IDs, residue numbers) may not fit a PDB's columns, and
    // a model past the coordinate columns does not either: those are written as mmCIF.
    let cif_in = matches!(src, Input::Structure(p) if p.extension().is_some_and(|e| {
        e.eq_ignore_ascii_case("cif") || e.eq_ignore_ascii_case("mmcif")
    }));
    let ext = rebuild_extension(cif_in, largest_span_a(&case.pos_built));
    let out = r.paths.dat.with_file_name(format!("{}_rebuild.{ext}", r.name));
    crate::session::export_pdb(&files, &case, &case.pos_built, flags, &out)?;
    crate::source_numbering::apply(
        &out,
        std::slice::from_ref(&files.dat),
        &case.pos_built,
        &case.pos_built,
    )?;
    let rebuilt = pdbread::read_structure(&std::fs::read_to_string(&out)?)?;
    let breaks: Vec<usize> = case.strands.starts().to_vec();
    let seq: Vec<char> = rebuilt.residues.iter().map(|x| x.base).collect();
    let rb: Vec<rnatwine_pdb::residues::Residue> =
        rebuilt.residues.into_iter().map(|x| x.atoms).collect();
    let rebuild = quality::measure(&rb, &seq, &breaks, &case.pairs);
    let (input, c1_rms) = match src {
        Input::Oxrna { .. } => (None, None),
        Input::Structure(path) => {
            let read = pdbread::read_structure(&std::fs::read_to_string(path)?)?;
            let sn = crate::source_numbering::read(&files.dat)?;
            let mut by_id = std::collections::HashMap::new();
            for x in read.residues {
                by_id.insert((x.id.chain.clone(), x.id.number, x.id.icode), x);
            }
            let kept: Vec<pdbread::ReadResidue> = sn
                .residues
                .iter()
                .map(|id| {
                    by_id.remove(&(id.chain.clone(), id.number, id.icode)).with_context(|| {
                        format!("input residue {}:{}{} not found", id.chain, id.number, id.icode)
                    })
                })
                .collect::<Result<_>>()?;
            let seq_in: Vec<char> = kept.iter().map(|x| x.base).collect();
            let ib: Vec<rnatwine_pdb::residues::Residue> =
                kept.into_iter().map(|x| x.atoms).collect();
            let q = quality::measure(&ib, &seq_in, &breaks, &case.pairs);
            (Some(q), quality::c1_rms(&rb, &ib))
        }
    };
    let coarse_contacts = rnatwine_core::analysis::report::hard_contacts_within(
        &case.pos_built,
        &case.pairs,
        &case.segments,
        None,
    );
    let c = Comparison { input, rebuild, c1_rms, rebuild_path: out, coarse_contacts };
    record_rebuild(&r.manifest, &c)?;
    Ok(c)
}

#[cfg(test)]
#[path = "tests/import.rs"]
mod tests;
