//! The kissing-loop motif library: which motif describes a loop, and the refusal when none
//! does.
//!
//! A loop takes the entry for its pair count, or the shortest longer entry truncated; a loop
//! longer than every entry is refused by name. A loop the four-pair entry covers is chosen by
//! where its halves sit (`kl_context_select`) or by declaration (`kl_family`), and refused
//! when no family fits. A loop declared on the A-form family takes neither rule.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::{BTreeMap, HashSet};

use crate::error::{Error, Result};
use crate::io::kl_context::{describe, is_akl_half, is_hih, HalfSite};
use crate::model::build::{Strand, TemplateEntry};
use crate::model::kissing_loop::KlEdge;
use crate::model::kl_motif::{FlankCageReport, MotifRefs, WeldCageReport};
use crate::model::{akl_motif, duplex_join, hih_motif, kl120_motif, kl_motif};

/// A weld cage builder: `(key, kl_pairs, pairs, have, k, max_gap)`.
type WeldFn = fn(
    &str,
    &[(usize, usize)],
    &[(usize, usize)],
    &HashSet<(usize, usize)>,
    f64,
    usize,
) -> (Vec<KlEdge>, WeldCageReport);

/// A flank cage builder; as [`WeldFn`] plus the model's backbone-class edge set.
type FlankFn = fn(
    &str,
    &[(usize, usize)],
    &[(usize, usize)],
    &HashSet<(usize, usize)>,
    &HashSet<(usize, usize)>,
    f64,
    usize,
) -> (Vec<KlEdge>, FlankCageReport);

/// One motif of the library: the loop length it describes and everything a caged loop of
/// that length needs.
pub struct MotifEntry {
    /// Loop length the entry describes, base pairs.
    pub n_bp: usize,
    /// Scoring source label, as [`MotifRefs::source`] carries it.
    pub source: &'static str,
    /// Deposit the geometry comes from.
    pub deposit: &'static str,
    /// Coarse sites the entry bakes, loop and stem together.
    pub n_sites: usize,
    /// Sites of [`MotifEntry::n_sites`] that belong to an abutting stem rather than to
    /// the loop. Zero for an orphan-helix motif, which abuts no stem; the rest is
    /// `2 * n_bp`, so the two numbers account for every baked site.
    pub n_stem_sites: usize,
    /// Unpaired flank sites the entry bakes.
    pub n_flank: usize,
    /// All-pairs cage over the loop sites.
    pub loop_template: fn() -> Vec<TemplateEntry>,
    /// Kabsch template for the register and pose terms, in loop row order.
    pub register_template: fn() -> Vec<[f64; 3]>,
    /// Formed-test twist reference, degrees.
    pub twist_profile_deg: fn() -> Vec<f64>,
    /// Formed-gap target, nm.
    pub rung_nm: fn() -> f64,
    /// Extended-site position, nm - what the bend retarget reads.
    pub ext_site: fn(usize) -> [f64; 3],
    /// Cage extension to the stem terminal pairs.
    pub weld_edges: WeldFn,
    /// Cage extension to the unpaired flank, and the covalent steps between motif sites.
    pub flank_edges: FlankFn,
    /// Which half of the loops it describes is the hairpin, for a motif that tells its halves
    /// apart (`hih`); `None` for a motif read alike from either end.
    pub hairpin: Option<Strand>,
    /// The formed test's twist tolerance, degrees, when the motif sets its own.
    pub twist_tol_deg: Option<f64>,
}

impl MotifEntry {
    /// The scoring references this entry gives a loop it describes.
    #[must_use]
    pub fn refs(&self) -> MotifRefs {
        MotifRefs {
            source: self.source,
            twist_profile_deg: (self.twist_profile_deg)(),
            rung_nm: (self.rung_nm)(),
            register_template: (self.register_template)(),
            hairpin: self.hairpin,
            twist_tol_deg: self.twist_tol_deg,
        }
    }
}

/// The library, shortest loop first. Hand-written: a motif is added by writing an entry,
/// not by a macro over the modules.
pub static KL_MOTIFS: [MotifEntry; 3] = [
    MotifEntry {
        n_bp: akl_motif::N_BP,
        source: "aKL motif",
        deposit: "author model",
        n_sites: akl_motif::N_SITES,
        n_stem_sites: 0,
        n_flank: 0,
        loop_template: akl_motif::loop_template,
        register_template: akl_motif::register_template,
        twist_profile_deg: akl_motif::rung_angle_profile,
        rung_nm: akl_motif::rung_nm,
        ext_site: akl_motif::ext_site,
        weld_edges: akl_motif::weld_edges,
        flank_edges: akl_motif::flank_edges,
        hairpin: None,
        twist_tol_deg: None,
    },
    MotifEntry {
        n_bp: kl_motif::N_BP,
        source: "KL motif",
        deposit: "7PTQ",
        n_sites: kl_motif::N_SITES,
        n_stem_sites: 8,
        n_flank: kl_motif::N_FLANK,
        loop_template: kl_motif::loop_template,
        register_template: kl_motif::register_template,
        twist_profile_deg: kl_motif::twist_profile_deg,
        rung_nm: kl_motif::rung_nm,
        ext_site: kl_motif::ext_site,
        weld_edges: kl_motif::weld_edges,
        flank_edges: kl_motif::flank_edges,
        hairpin: None,
        twist_tol_deg: None,
    },
    MotifEntry {
        n_bp: kl120_motif::N_BP,
        source: "KL120 motif",
        deposit: "1BJ2",
        n_sites: kl120_motif::N_SITES,
        n_stem_sites: 4,
        n_flank: 0,
        loop_template: kl120_motif::loop_template,
        register_template: kl120_motif::register_template,
        twist_profile_deg: kl120_motif::rung_angle_profile,
        rung_nm: kl120_motif::rung_nm,
        ext_site: kl120_motif::ext_site,
        weld_edges: kl120_motif::weld_edges,
        flank_edges: kl120_motif::flank_edges,
        hairpin: None,
        twist_tol_deg: None,
    },
];

/// Which geometry the six-pair KL entry reads (`kl_template`): the same four 7PTQ loops either
/// way ([`kl_motif::Geometry`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum KlTemplate {
    /// The loop and flanks on the import's bead footing, each stem's two welded pairs the
    /// model's A-form unit at 7PTQ's mean stem tilt, the whole symmetric under the loop's
    /// two-fold ([`kl_motif::TILTED`]); a six-pair loop is read from its lower-numbered half.
    /// The default and the adopted setting.
    #[default]
    Tilted,
    /// Every site through the C1' -> COM footing map ([`kl_motif::DEPOSIT`]). The legacy value.
    Deposit,
}

impl KlTemplate {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["tilted", "deposit"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Tilted => Self::NAMES[0],
            Self::Deposit => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for a name that is neither.
    pub fn parse(s: &str) -> Result<Self> {
        match s.trim() {
            "tilted" => Ok(Self::Tilted),
            "deposit" => Ok(Self::Deposit),
            other => Err(Error::Inconsistent(format!(
                "unknown kl_template {other:?}; expected tilted or deposit"
            ))),
        }
    }
}

/// The six-pair KL entry on the tilted template: [`KL_MOTIFS`]'s six-pair entry with every site
/// read from [`kl_motif::TILTED`]. Not in the length list: [`in_force`] puts a loop on it.
pub static KL_TILTED_ENTRY: MotifEntry = MotifEntry {
    n_bp: kl_motif::N_BP,
    source: "KL motif",
    deposit: "7PTQ",
    n_sites: kl_motif::N_SITES,
    n_stem_sites: 8,
    n_flank: kl_motif::N_FLANK,
    loop_template: kl_motif::loop_template_tilted,
    register_template: kl_motif::register_template_tilted,
    twist_profile_deg: kl_motif::twist_profile_deg_tilted,
    rung_nm: kl_motif::rung_nm_tilted,
    ext_site: kl_motif::ext_site_tilted,
    weld_edges: kl_motif::weld_edges_tilted,
    flank_edges: kl_motif::flank_edges_tilted,
    hairpin: None,
    twist_tol_deg: None,
};

/// The six-pair KL entry of template `t`: [`default_entry`] on the deposited template,
/// [`KL_TILTED_ENTRY`] on the tilted one.
#[must_use]
pub fn kl_entry(t: KlTemplate) -> &'static MotifEntry {
    match t {
        KlTemplate::Tilted => &KL_TILTED_ENTRY,
        KlTemplate::Deposit => default_entry(),
    }
}

/// The entry a loop is caged on under template `t`: `e` itself, except the six-pair KL entry
/// ([`default_entry`]), which is [`kl_entry`]`(t)`. Every other entry has one geometry.
#[must_use]
pub fn in_force(e: &'static MotifEntry, t: KlTemplate) -> &'static MotifEntry {
    if std::ptr::eq(e, default_entry()) {
        kl_entry(t)
    } else {
        e
    }
}

/// The hand-in-hand motif (`hih`): a four-pair loop between a bulge strand and a hairpin loop,
/// chosen by context or declaration ([`select`]), never by length. One entry per orientation,
/// indexed by [`hih_entry`]: the hairpin as the loop's 3' half, then as its 5' half.
pub static HIH_ENTRIES: [MotifEntry; 2] = [
    MotifEntry {
        n_bp: hih_motif::N_BP,
        source: hih_motif::SOURCE,
        deposit: "7JQQ",
        n_sites: hih_motif::N_SITES,
        n_stem_sites: hih_motif::N_SITES - hih_motif::N_LOOP,
        n_flank: 0,
        loop_template: hih_motif::loop_template_hairpin_j,
        register_template: hih_motif::register_template_hairpin_j,
        twist_profile_deg: hih_motif::rung_angle_profile_hairpin_j,
        rung_nm: hih_motif::rung_nm,
        ext_site: hih_motif::ext_site,
        weld_edges: hih_motif::weld_edges_hairpin_j,
        flank_edges: hih_motif::flank_edges_hairpin_j,
        hairpin: Some(Strand::J),
        twist_tol_deg: Some(hih_motif::HIH_TWIST_TOL_DEG),
    },
    MotifEntry {
        n_bp: hih_motif::N_BP,
        source: hih_motif::SOURCE,
        deposit: "7JQQ",
        n_sites: hih_motif::N_SITES,
        n_stem_sites: hih_motif::N_SITES - hih_motif::N_LOOP,
        n_flank: 0,
        loop_template: hih_motif::loop_template_hairpin_i,
        register_template: hih_motif::register_template_hairpin_i,
        twist_profile_deg: hih_motif::rung_angle_profile_hairpin_i,
        rung_nm: hih_motif::rung_nm,
        ext_site: hih_motif::ext_site,
        weld_edges: hih_motif::weld_edges_hairpin_i,
        flank_edges: hih_motif::flank_edges_hairpin_i,
        hairpin: Some(Strand::I),
        twist_tol_deg: Some(hih_motif::HIH_TWIST_TOL_DEG),
    },
];

/// The `hih` entry for a loop whose hairpin half is `hairpin`.
#[must_use]
pub fn hih_entry(hairpin: Strand) -> &'static MotifEntry {
    match hairpin {
        Strand::J => &HIH_ENTRIES[0],
        Strand::I => &HIH_ENTRIES[1],
    }
}

/// The default entry - the one a loop the library does not describe by length is reported
/// against, and the one whose references a case carries before any loop is assigned.
///
/// Named by length, not by position: the array is ordered shortest first, so a shorter
/// entry added at the front must not silently become every unassigned loop's reference.
#[must_use]
pub fn default_entry() -> &'static MotifEntry {
    exact(kl_motif::N_BP).expect("the library always carries the six-base-pair entry")
}

/// Loop lengths the library describes, ascending.
#[must_use]
pub fn lengths() -> Vec<usize> {
    KL_MOTIFS.iter().map(|m| m.n_bp).collect()
}

/// The entry describing exactly `n_bp` pairs, if the library has one.
#[must_use]
pub fn exact(n_bp: usize) -> Option<&'static MotifEntry> {
    KL_MOTIFS.iter().find(|m| m.n_bp == n_bp)
}

/// The entry that covers a loop of `n_bp` pairs: the exact one, else the shortest longer
/// one, whose template the caller truncates.
#[must_use]
pub fn covering(n_bp: usize) -> Option<&'static MotifEntry> {
    KL_MOTIFS.iter().filter(|m| m.n_bp >= n_bp).min_by_key(|m| m.n_bp)
}

/// Refuse a loop no entry of the library describes.
///
/// # Errors
/// [`Error::Inconsistent`] when every entry is shorter than the loop: caging the first
/// `n` pairs and leaving the rest free would silently change the loop's meaning. The
/// message names the length that is missing, not the length that is present.
pub fn check_loop_size(key: &str, n_pairs: usize) -> Result<()> {
    if covering(n_pairs).is_some() {
        return Ok(());
    }
    let have: Vec<String> = lengths().iter().map(ToString::to_string).collect();
    Err(Error::Inconsistent(format!(
        "KL {key:?} has {n_pairs} pairs; the motif library has no template for a {n_pairs}-bp \
         loop (it describes {} bp) and refuses a longer one rather than cage part of it",
        have.join(", ")
    )))
}

/// A family a loop can be declared on (`kl_family`): the four-pair motifs, which the context
/// also chooses for a loop of four pairs or fewer (`kl_context_select`), and the A-form family,
/// which only a declaration chooses.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Family {
    /// The alpha kissing loop: both halves in 9-nt bulges with the A-minor tail.
    Akl,
    /// The pRNA hand-in-hand loop: a bulge strand kissing a hairpin loop (`kl_hih_motif`).
    Hih,
    /// An ideal A-form kissing helix of the loop's own length, any length and any context, with
    /// no stem welded ([`duplex_join::aform_refs`]).
    Aform,
}

impl Family {
    /// Every family, in declaration order.
    pub const ALL: [Family; 3] = [Family::Akl, Family::Hih, Family::Aform];

    /// The family's name, as `kl_family` writes it.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Akl => "aKL",
            Self::Hih => "hih",
            Self::Aform => "aform",
        }
    }

    /// The family a name gives, case-insensitively.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|f| f.word().eq_ignore_ascii_case(s.trim()))
    }
}

/// Family declarations (`kl_family`): loop or site key to family.
pub type Declarations = BTreeMap<String, Family>;

/// `kl_family`'s text as declarations: `KEY:FAMILY`, comma-separated; empty for none.
///
/// # Errors
/// [`Error::Inconsistent`] for an entry without a colon, an empty key, a family the library
/// has no member of, or a key declared twice.
pub fn parse_declarations(text: &str) -> Result<Declarations> {
    let mut out = Declarations::new();
    for part in text.split(',').map(str::trim).filter(|p| !p.is_empty()) {
        let (k, f) = part
            .split_once(':')
            .ok_or_else(|| Error::Inconsistent(format!("kl_family {part:?} is not KEY:FAMILY")))?;
        let k = k.trim();
        if k.is_empty() {
            return Err(Error::Inconsistent(format!("kl_family {part:?} names no key")));
        }
        let fam = Family::parse(f).ok_or_else(|| {
            let names: Vec<&str> = Family::ALL.iter().map(|f| f.word()).collect();
            Error::Inconsistent(format!(
                "kl_family {part:?}: {:?} is not a kissing-loop family; the library has {names:?}",
                f.trim()
            ))
        })?;
        if out.insert(k.to_string(), fam).is_some() {
            return Err(Error::Inconsistent(format!("kl_family declares {k:?} twice")));
        }
    }
    Ok(out)
}

/// The names a loop key answers to: the key itself, and each side's site without its copy
/// suffix (`"a#0->b#1"` gives `a` and `b`; a copy's own loop `"3#1"` gives `3`).
#[must_use]
pub fn key_names(key: &str) -> Vec<&str> {
    let mut out = vec![key];
    for side in key.split("->") {
        let site = side.split('#').next().unwrap_or(side);
        if !out.contains(&site) {
            out.push(site);
        }
    }
    out
}

/// The family declared for loop `key`: the key's own declaration, else a site's
/// ([`key_names`]). Two sites declaring different families give none, which [`select`]
/// reports.
#[must_use]
pub fn declared_family(decl: &Declarations, key: &str) -> Option<Family> {
    if let Some(&f) = decl.get(key) {
        return Some(f);
    }
    let mut found = key_names(key).into_iter().skip(1).filter_map(|k| decl.get(k).copied());
    let first = found.next()?;
    found.all(|f| f == first).then_some(first)
}

/// Refuse a declaration naming no loop or site of the design.
///
/// # Errors
/// [`Error::Inconsistent`] naming the key and the keys the design has.
pub fn check_declared_keys<'a>(
    decl: &Declarations,
    keys: impl IntoIterator<Item = &'a str>,
) -> Result<()> {
    let mut known: std::collections::BTreeSet<&str> = std::collections::BTreeSet::new();
    for k in keys {
        known.extend(key_names(k));
    }
    for k in decl.keys() {
        if !known.contains(k.as_str()) {
            return Err(Error::Inconsistent(format!(
                "kl_family names {k:?}, which is no loop or site of this design (it has {:?})",
                known.iter().collect::<Vec<_>>()
            )));
        }
    }
    Ok(())
}

/// How a loop's entry was chosen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Chosen {
    /// By pair count alone.
    Length,
    /// By where the loop's halves sit.
    Context,
    /// By a `kl_family` declaration.
    Declared,
}

impl Chosen {
    /// A word for a report.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Length => "by length",
            Self::Context => "by context",
            Self::Declared => "declared",
        }
    }
}

/// What the library cages a loop on, and how that was chosen.
#[derive(Clone, Copy)]
pub struct Pick {
    /// The entry; `None` for the A-form family, whose geometry is the loop's own length
    /// ([`duplex_join`]).
    pub entry: Option<&'static MotifEntry>,
    /// The declared family, or the four-pair family for a loop the four-pair entry covers.
    pub family: Option<Family>,
    /// How.
    pub chosen: Chosen,
}

impl Pick {
    /// The scoring source the loop is scored on: the entry's, or [`duplex_join::AFORM_SOURCE`].
    #[must_use]
    pub fn source(&self) -> &'static str {
        self.entry.map_or(duplex_join::AFORM_SOURCE, |e| e.source)
    }
}

impl std::fmt::Debug for Pick {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Pick")
            .field("entry", &self.source())
            .field("family", &self.family)
            .field("chosen", &self.chosen)
            .finish()
    }
}

/// What a selection reads beyond the loop: whether the context decides, and the declarations.
#[derive(Debug, Clone, Copy)]
pub struct Selection<'a> {
    /// `kl_context_select`.
    pub context: bool,
    /// `kl_family`, parsed.
    pub declared: &'a Declarations,
    /// `kl_hih_motif`: the hand-in-hand family is in the library.
    pub hih: bool,
}

/// The stems and covalent steps a loop's context is read on.
#[derive(Debug, Clone)]
pub struct ContextGrid {
    partner: Vec<usize>,
    linked: Vec<bool>,
}

impl ContextGrid {
    /// The grid of `n` nucleotides: `pairs` without any of `loop_pairs` (the stems), and the
    /// covalent steps of `strands`.
    #[must_use]
    pub fn new(
        n: usize,
        pairs: &[(usize, usize)],
        loop_pairs: impl IntoIterator<Item = (usize, usize)>,
        strands: &crate::model::Strands,
    ) -> Self {
        let lp: HashSet<(usize, usize)> =
            loop_pairs.into_iter().map(|(a, b)| (a.min(b), a.max(b))).collect();
        let stems: Vec<(usize, usize)> =
            pairs.iter().copied().filter(|&(a, b)| !lp.contains(&(a.min(b), a.max(b)))).collect();
        let partner = crate::io::kl_context::partner_of(n, &stems);
        let linked = (0..n).map(|i| strands.is_covalent_step(i)).collect();
        Self { partner, linked }
    }

    /// The sites of a loop's two halves.
    #[must_use]
    pub fn halves(&self, fwd: (usize, usize), rev: (usize, usize)) -> LoopContext {
        let (f, r) = crate::io::kl_context::loop_halves(fwd, rev, &self.partner, &self.linked);
        LoopContext { fwd: f, rev: r }
    }
}

/// Where a loop's halves sit: each half's site, `None` at a strand end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LoopContext {
    pub fwd: Option<HalfSite>,
    pub rev: Option<HalfSite>,
}

impl LoopContext {
    /// Both halves in words.
    #[must_use]
    pub fn describe(&self) -> String {
        let d = |s: &Option<HalfSite>| {
            s.as_ref().map_or_else(|| "a run to a strand end".to_string(), describe)
        };
        format!("5' half in a {}; 3' half in a {}", d(&self.fwd), d(&self.rev))
    }

    /// Whether both halves have the aKL shape.
    #[must_use]
    pub fn is_akl(&self) -> bool {
        matches!((&self.fwd, &self.rev), (Some(f), Some(r)) if is_akl_half(f) && is_akl_half(r))
    }

    /// The hairpin half, when the halves have the hand-in-hand shapes.
    #[must_use]
    pub fn hih_hairpin(&self) -> Option<Strand> {
        match (&self.fwd, &self.rev) {
            (Some(f), Some(r)) if is_hih(f, r) => {
                Some(if f.hairpin { Strand::I } else { Strand::J })
            }
            _ => None,
        }
    }

    /// The hairpin half, when one half is a hairpin loop and the other a strand.
    #[must_use]
    pub fn hairpin_half(&self) -> Option<Strand> {
        match (&self.fwd, &self.rev) {
            (Some(f), Some(r)) if f.hairpin && !r.hairpin => Some(Strand::I),
            (Some(f), Some(r)) if !f.hairpin && r.hairpin => Some(Strand::J),
            _ => None,
        }
    }
}

/// A loop declared on the A-form family: `Some(Ok)` where its own key or every site that
/// declares a family declares `aform`, `Some(Err)` where its sites disagree and one of them
/// declares it, `None` where nothing declares it.
fn aform_declared(key: &str, declared: &Declarations) -> Option<std::result::Result<(), String>> {
    if let Some(&f) = declared.get(key) {
        return (f == Family::Aform).then_some(Ok(()));
    }
    let names: Vec<&str> = key_names(key).into_iter().skip(1).collect();
    let fams: Vec<Family> = names.iter().filter_map(|k| declared.get(*k).copied()).collect();
    if !fams.contains(&Family::Aform) {
        return None;
    }
    Some(if fams.iter().all(|&f| f == Family::Aform) {
        Ok(())
    } else {
        Err(sites_disagree(&names, key))
    })
}

fn sites_disagree(names: &[&str], key: &str) -> String {
    format!(
        "its sites {names:?} declare different families in kl_family; declare the loop {key:?} \
         itself"
    )
}

/// The entry loop `key` of `n_pairs` pairs is caged on: by length, except that a loop the
/// four-pair entry covers is chosen by its context under `sel.context`, or by a declaration,
/// and a loop of any length declared on the A-form family takes it. A declaration is applied
/// wherever its family fits and refused with the reason where it does not, never dropped: the
/// aKL and the hih describe four pairs, so either declared on a longer loop is refused.
///
/// The outer `Result` is a loop the library cannot describe at all ([`check_loop_size`]); the
/// inner `Err` is a refusal by context, with its reason, which the caller collects so one
/// error names every refused loop ([`refusal`]).
///
/// # Errors
/// As [`check_loop_size`].
pub fn select(
    key: &str,
    n_pairs: usize,
    ctx: &LoopContext,
    sel: Selection<'_>,
) -> Result<std::result::Result<Pick, String>> {
    // The A-form family describes every length, so its declaration is read before the length
    // rule; a loop it does not name takes the rules below unchanged.
    let aform = Pick { entry: None, family: Some(Family::Aform), chosen: Chosen::Declared };
    match aform_declared(key, sel.declared) {
        Some(Ok(())) => return Ok(Ok(aform)),
        Some(Err(why)) => return Ok(Err(why)),
        None => {}
    }
    check_loop_size(key, n_pairs)?;
    let base = covering(n_pairs).expect("checked above");
    let declared = match sel.declared.get(key) {
        Some(&f) => Some(f),
        None => {
            let names: Vec<&str> = key_names(key).into_iter().skip(1).collect();
            let fams: Vec<Family> =
                names.iter().filter_map(|k| sel.declared.get(*k).copied()).collect();
            if fams.windows(2).any(|w| w[0] != w[1]) {
                return Ok(Err(sites_disagree(&names, key)));
            }
            fams.first().copied()
        }
    };
    if base.n_bp != akl_motif::N_BP {
        return Ok(match declared {
            Some(f @ (Family::Akl | Family::Hih)) => Err(format!(
                "declared {} in kl_family, which describes loops of {} pairs or fewer, not \
                 {n_pairs}; declare \"KEY:aform\" for an A-form helix of the loop's own length",
                f.word(),
                akl_motif::N_BP
            )),
            _ => Ok(Pick { entry: Some(base), family: None, chosen: Chosen::Length }),
        });
    }
    let akl = Pick { entry: Some(base), family: Some(Family::Akl), chosen: Chosen::Length };
    // Without `kl_hih_motif` the library has no hand-in-hand family to read the context for.
    let hih_ctx = if sel.hih && n_pairs == hih_motif::N_BP { ctx.hih_hairpin() } else { None };
    let hih =
        |h: Strand, chosen| Pick { entry: Some(hih_entry(h)), family: Some(Family::Hih), chosen };
    let shapes = || format!("{n_pairs} pairs; {}", ctx.describe());
    match declared {
        Some(Family::Akl) if hih_ctx.is_some() => Ok(Err(format!(
            "declared aKL in kl_family, but its halves are a hand-in-hand loop's ({})",
            shapes()
        ))),
        Some(Family::Akl) => Ok(Ok(Pick { chosen: Chosen::Declared, ..akl })),
        Some(Family::Hih) if !sel.hih => {
            Ok(Err("declared hih in kl_family, but kl_hih_motif is off".to_string()))
        }
        Some(Family::Hih) if n_pairs != hih_motif::N_BP => Ok(Err(format!(
            "declared hih in kl_family, which describes {} pairs, not {n_pairs}",
            hih_motif::N_BP
        ))),
        Some(Family::Hih) if ctx.is_akl() => Ok(Err(format!(
            "declared hih in kl_family, but both halves lie in aKL bulges ({})",
            shapes()
        ))),
        Some(Family::Hih) => match ctx.hairpin_half() {
            Some(h) => Ok(Ok(hih(h, Chosen::Declared))),
            None => Ok(Err(format!(
                "declared hih in kl_family, which needs one hairpin-loop half and one strand \
                 half ({})",
                shapes()
            ))),
        },
        // Taken before the length rule; the arm keeps the match whole.
        Some(Family::Aform) => Ok(Ok(aform)),
        None if !sel.context => Ok(Ok(akl)),
        None if ctx.is_akl() => Ok(Ok(Pick { chosen: Chosen::Context, ..akl })),
        None => match hih_ctx {
            Some(h) => Ok(Ok(hih(h, Chosen::Context))),
            None => Ok(Err(shapes())),
        },
    }
}

/// The error for loops [`select`] refused, `(key, reason)`, naming each and the fixes; `hih`
/// (`kl_hih_motif`) adds the hand-in-hand family's shapes.
#[must_use]
pub fn refusal(refused: &[(String, String)], hih: bool) -> Error {
    let lines: Vec<String> = refused.iter().map(|(k, why)| format!("  KL {k:?}: {why}")).collect();
    let (hih_shape, hih_key) = if hih {
        (
            " The hih needs one half in a 6-9 nt bulge strand that ends in its four kissing \
             nucleotides, and the other in a 5-7 nt hairpin loop on a stem of 2 or more pairs, \
             with at most one nucleotide after its four.",
            " or \"KEY:hih\"",
        )
    } else {
        ("", "")
    };
    Error::Inconsistent(format!(
        "no kissing-loop family fits the context or the declaration of {} loop(s), and the \
         library cages no loop on a template that does not fit it (kl_context_select, \
         kl_family):\n{}\nThe \
         aKL needs both halves in a 9-nt strand between same-direction runs of 4 or more pairs, \
         at offset 1 with a 4-nt tail (the A-minor run).{hih_shape} Declare a loop's family \
         with kl_family = \"KEY:aKL\"{hih_key}, or \"KEY:aform\" for an A-form helix of the \
         loop's own length with no stem welded, or set kl_context_select = false to choose by \
         loop length",
        refused.len(),
        lines.join("\n")
    ))
}

#[cfg(test)]
#[path = "../tests/model_kl_library.rs"]
mod tests;
