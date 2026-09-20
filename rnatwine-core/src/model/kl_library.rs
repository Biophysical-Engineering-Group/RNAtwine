//! The kissing-loop motif library: which deposited motif describes a loop of a given
//! length, and the refusal when none does.
//!
//! Selection is by motif family and loop length, never by length alone assumed. Each
//! entry declares the loop length it describes; a loop shorter than an entry is caged on
//! the shortest entry that covers it, truncated as every template is, and a loop longer
//! than every entry is refused by name rather than part-caged.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::HashSet;

use crate::error::{Error, Result};
use crate::model::build::TemplateEntry;
use crate::model::kissing_loop::KlEdge;
use crate::model::kl_motif::{FlankCageReport, MotifRefs, WeldCageReport};
use crate::model::{kl120_motif, kl_motif};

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
            hairpin: None,
        }
    }
}

/// The library, shortest loop first. Hand-written: a motif is added by writing an entry,
/// not by a macro over the modules.
pub static KL_MOTIFS: [MotifEntry; 2] = [
    MotifEntry {
        n_bp: kl_motif::N_BP,
        source: "KL motif",
        deposit: "7PTQ",
        n_sites: kl_motif::N_SITES,
        n_flank: kl_motif::N_FLANK,
        loop_template: kl_motif::loop_template,
        register_template: kl_motif::register_template,
        twist_profile_deg: kl_motif::twist_profile_deg,
        rung_nm: kl_motif::rung_nm,
        ext_site: kl_motif::ext_site,
        weld_edges: kl_motif::weld_edges,
        flank_edges: kl_motif::flank_edges,
    },
    MotifEntry {
        n_bp: kl120_motif::N_BP,
        source: "KL120 motif",
        deposit: "1BJ2",
        n_sites: kl120_motif::N_SITES,
        n_flank: 0,
        loop_template: kl120_motif::loop_template,
        register_template: kl120_motif::register_template,
        twist_profile_deg: kl120_motif::rung_angle_profile,
        rung_nm: kl120_motif::rung_nm,
        ext_site: kl120_motif::ext_site,
        weld_edges: kl120_motif::weld_edges,
        flank_edges: kl120_motif::flank_edges,
    },
];

/// The default entry - the one a loop the library does not describe by length is reported
/// against, and the one whose references a case carries before any loop is assigned.
#[must_use]
pub fn default_entry() -> &'static MotifEntry {
    &KL_MOTIFS[0]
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

#[cfg(test)]
#[path = "../tests/model_kl_library.rs"]
mod tests;
