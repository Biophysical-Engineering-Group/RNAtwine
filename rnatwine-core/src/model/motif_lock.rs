//! Hold a declared motif at its own geometry, for motifs this port has no template for.
//!
//! A cell is selected on two facts together: the design exporter marked it
//! `autopairing = false`, so its shape is not deducible from the dot-bracket, AND it
//! declares a non-empty pairing of its own. The second is what gives the cage standing.
//! A cell that declares pairs is asserting a pairing the dot-bracket cannot express, and
//! those pairs are not reachable from the A-form ideals: an aptamer's declared pairs
//! measured in its own coordinates sit between 1.06 and 2.32 nm, with none inside the
//! A-form rung's 1.0222 +- 0.020 nm band. A cell that declares NO pairing has no
//! non-canonical geometry to preserve, so the export's drawing of it is not a better
//! authority than the model's own ideals — see [`plan`]'s `include_unpaired`.
//!
//! So each selected cell gets an internal all-pairs cage at ITS OWN rest lengths, and any
//! edge the model already carries between two of its sites is re-rested on the motif
//! distance — the same one-authority-per-member rule the kissing-loop cages follow. No
//! pose is applied: an internal distance cage is invariant under rigid motion, so a Kabsch
//! fit would change nothing. The fit is still measured and reported, because its residual
//! says how far the export drew the motif from its own declared geometry.
//!
//! WHAT IS DELIBERATELY NOT CAGED. Stems, dovetails and utility cells: the A-form ideals
//! are a better authority than a 2D drawing there, and caging them would defeat the rest
//! retarget. The kissing-loop family: the adopted template is derived from a cryo-EM
//! deposit (PDB 7PTQ for the plain loops, 8TVZ for the branched ones), which outranks a
//! layout export, so a cell overlapping the kissing-loop cage is skipped on the geometry
//! rather than on its type name — the exporter's `Motif` type is a catch-all that spans
//! both non-canonical geometry and cells the deposit templates already govern.
//!
//! Long-form notes: docs/physics.md

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::io::pyfurnace_json::{Export, MotifCell};
use crate::model::kissing_loop::KlEdge;

/// Largest fraction of a design's nucleotides one cage may cover.
///
/// A design imported from coordinates rather than built in the exporter can declare a
/// matrix with the modularity collapsed — one large catch-all cell over most of the
/// design. Caging that would pin the whole structure to the input drawing, which is the
/// opposite of the intent, so an oversized cell is skipped with a notice instead.
///
/// Derived from the census over the twelve panel designs rather than chosen: the largest
/// legitimate caged span there is an aptamer at 41 of 197 nucleotides, 0.2081 of its
/// design (the largest by count is 77 of 2573, only 0.0299), and a collapsed matrix puts
/// at least half the design in one cell by the meaning of "most of it". The bound is the
/// geometric midpoint of those two, 0.3226 — a factor 1.55 above the largest legitimate
/// span and the same factor below the degenerate floor.
pub const MOTIF_LOCK_MAX_SPAN_FRACTION: f64 = 0.3226;

/// What the lock did for one motif.
#[derive(Debug, Clone, PartialEq)]
pub struct LockedMotif {
    /// `type:row,col` — the cell's own label, carrying no design name.
    pub label: String,
    /// Nucleotides the cage governs.
    pub n_sites: usize,
    /// Pairs the cell declares.
    pub n_pairs: usize,
    /// New cage edges appended at the cage stiffness.
    pub n_cage_edges: usize,
    /// New cage edges carrying the base-pair stiffness because the cell declares the pair
    /// and the design's own pair list does not.
    pub n_pair_edges: usize,
    /// Edges the model already carried between two sites, re-rested on the motif distance.
    pub n_rested: usize,
    /// Smallest and largest cage rest, nm.
    pub rest_span_nm: (f64, f64),
    /// Residual of a reflection-free Kabsch fit of the declared geometry onto the built
    /// coordinates, nm. Diagnostic only — no pose is applied.
    pub kabsch_rmsd_nm: f64,
    /// The cage's nucleotides, in the order [`Self::declared_nm`] uses.
    pub sites: Vec<usize>,
    /// The geometry the export declares for those nucleotides, nm.
    pub declared_nm: Vec<[f64; 3]>,
    /// The cell's own declared pairs as indices into [`Self::sites`], with the width the
    /// export declares for each, nm.
    pub declared_pairs: Vec<(usize, usize, f64)>,
}

/// How closely a relaxed structure reproduces a caged motif's declared geometry.
///
/// The acceptance question the cage exists to answer, asked of the RESULT rather than of
/// the build: a cage that is laid and then overruled by the rest of the model reports the
/// same build-time numbers as one that holds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MotifReproduction {
    /// Largest `|relaxed width - declared width|` over the cell's declared pairs, nm.
    pub max_pair_err_nm: f64,
    /// Residual of a reflection-free Kabsch fit of the declared geometry onto the relaxed
    /// coordinates, nm.
    pub kabsch_rmsd_nm: f64,
}

impl LockedMotif {
    /// Measure [`MotifReproduction`] against a set of coordinates.
    ///
    /// `NaN` for either figure when the cell has nothing of that kind to measure — no
    /// declared pair, or coordinates that do not cover its sites.
    #[must_use]
    pub fn reproduction(&self, pos: &crate::geom::Positions) -> MotifReproduction {
        let mut max_err = f64::NAN;
        for &(i, j, want) in &self.declared_pairs {
            let (Some(&a), Some(&b)) = (self.sites.get(i), self.sites.get(j)) else { continue };
            if a >= pos.len() || b >= pos.len() {
                continue;
            }
            let d = crate::geom::norm(crate::geom::sub(pos.row(a), pos.row(b)));
            let e = (d - want).abs();
            max_err = if max_err.is_nan() { e } else { max_err.max(e) };
        }
        let got: Vec<[f64; 3]> =
            self.sites.iter().filter(|&&g| g < pos.len()).map(|&g| pos.row(g)).collect();
        let kabsch = if got.len() == self.declared_nm.len() && !got.is_empty() {
            kabsch_rmsd(&self.declared_nm, &got)
        } else {
            f64::NAN
        };
        MotifReproduction { max_pair_err_nm: max_err, kabsch_rmsd_nm: kabsch }
    }
}

/// What the lock did for a design.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MotifLockReport {
    /// The exporter version the export declares; empty when there was no export.
    pub version: String,
    /// Cells the export declares that carry at least one nucleotide.
    pub n_declared: usize,
    /// Of those, the cells the exporter marked `autopairing = false`.
    pub n_candidates: usize,
    /// Motifs caged.
    pub locked: Vec<LockedMotif>,
    /// Candidates skipped for covering too much of the design: label, sites, fraction.
    pub skipped_span: Vec<(String, usize, f64)>,
    /// Candidates skipped for overlapping a deposit-derived cage: label, sites shared.
    pub skipped_overlap: Vec<(String, usize)>,
    /// Candidates skipped because the export declared no usable coordinates for them.
    pub skipped_no_coords: Vec<(String, usize)>,
    /// Candidates refused because their declared geometry is not physical. Caging one
    /// would hold a defect faithfully and report a small RMSD for doing it, so the cage
    /// is refused and the design relaxes without it. Empty under `validate = false`.
    pub refused_unphysical: Vec<crate::model::motif_check::MotifVerdict>,
    /// Every candidate the validator measured, refused or not, so a design can be read
    /// off one table. Empty under `validate = false`.
    pub verdicts: Vec<crate::model::motif_check::MotifVerdict>,
    /// Candidates skipped for declaring no pairing of their own: label, sites. Empty when
    /// [`plan`] was called with `include_unpaired`.
    pub skipped_no_pairs: Vec<(String, usize)>,
    /// Widths of every declared pair of every caged motif in the export's own geometry,
    /// nm. The measurement the flag rests on: none of them is an A-form rung.
    pub pair_widths_nm: Vec<f64>,
    /// Why nothing happened, when nothing did. Never an error.
    pub notices: Vec<String>,
}

impl MotifLockReport {
    /// Whether any motif was caged.
    #[must_use]
    pub fn ran(&self) -> bool {
        !self.locked.is_empty()
    }

    /// Nucleotides caged, summed over motifs.
    #[must_use]
    pub fn n_sites(&self) -> usize {
        self.locked.iter().map(|m| m.n_sites).sum()
    }

    /// Cage edges appended, summed over motifs.
    #[must_use]
    pub fn n_edges(&self) -> usize {
        self.locked.iter().map(|m| m.n_cage_edges + m.n_pair_edges).sum()
    }

    /// Declared pair widths as `(n, median, min, max, n_inside_aform_band)`; `None` when
    /// no caged motif declares a pair.
    #[must_use]
    pub fn pair_width_summary(&self) -> Option<(usize, f64, f64, f64, usize)> {
        if self.pair_widths_nm.is_empty() {
            return None;
        }
        let mut w = self.pair_widths_nm.clone();
        w.sort_by(f64::total_cmp);
        let med = if w.len() % 2 == 1 {
            w[w.len() / 2]
        } else {
            0.5 * (w[w.len() / 2 - 1] + w[w.len() / 2])
        };
        let lo = crate::units::KL_TARGET_NM - AFORM_RUNG_BAND_NM;
        let hi = crate::units::KL_TARGET_NM + AFORM_RUNG_BAND_NM;
        let inside = w.iter().filter(|&&x| x > lo && x < hi).count();
        Some((w.len(), med, w[0], w[w.len() - 1], inside))
    }
}

/// Half-width of the band a rung has to fall in to read as A-form, nm.
///
/// The spread of the deposit rungs the ideal was fitted to, not a tolerance anything is
/// tested against: it exists so the report can say whether a declared pair is a duplex
/// rung at all.
pub const AFORM_RUNG_BAND_NM: f64 = 0.020;

/// A cage to lay on the model: new edges, plus rests to overwrite in place.
#[derive(Debug, Clone, Default)]
pub struct MotifLockPlan {
    /// Edges to append.
    pub edges: Vec<KlEdge>,
    /// `(u, v) -> rest nm` for edges the model already carries between two motif sites.
    pub rested: BTreeMap<(usize, usize), f64>,
    /// Nucleotides the cages govern.
    pub governed: BTreeSet<usize>,
    /// The report.
    pub report: MotifLockReport,
}

/// Plan the cages for a design.
///
/// `have` is the model's existing edge set, normalised; `pairs` the design's own pair
/// list; `governed` the nucleotides a deposit-derived cage already holds; `pos` the built
/// coordinates; `k_cage` and `k_pair` the cage and base-pair stiffnesses.
///
/// Selection, in order: the exporter marked the cell `autopairing = false`; the cell
/// declares a pairing of its own, unless `include_unpaired` widens the rule to cells that
/// declare none; the export declares coordinates for every one of its sites; its span is
/// within [`MOTIF_LOCK_MAX_SPAN_FRACTION`] of the design; and it shares no nucleotide with
/// `governed`. Every rejection is reported, never fatal.
///
/// The declared-pairing test comes FIRST of the cell's own properties because it is the
/// one that decides whether the export outranks the model: a cell declaring pairs asserts
/// a pairing the dot-bracket cannot express, and a cell declaring none asserts nothing the
/// A-form ideals do not already cover.
#[must_use]
pub fn plan(
    export: &Export,
    have: &HashSet<(usize, usize)>,
    pairs: &[(usize, usize)],
    governed: &BTreeSet<usize>,
    pos: &crate::geom::Positions,
    k_cage: f64,
    k_pair: f64,
    include_unpaired: bool,
    validate: bool,
) -> MotifLockPlan {
    let mut out = MotifLockPlan::default();
    out.report.version = export.version.clone();
    out.report.n_declared = export.cells.len();
    let declared_pairs: HashSet<(usize, usize)> =
        pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();

    for cell in export.autopairing_off() {
        out.report.n_candidates += 1;
        let label = cell.label();
        if cell.pairs.is_empty() && !include_unpaired {
            out.report.skipped_no_pairs.push((label, cell.sites.len()));
            continue;
        }
        if cell.n_missing_coords > 0 || cell.coords_nm.len() != cell.sites.len() {
            out.report.skipped_no_coords.push((label, cell.n_missing_coords));
            continue;
        }
        let frac = cell.sites.len() as f64 / export.n_nt.max(1) as f64;
        if frac > MOTIF_LOCK_MAX_SPAN_FRACTION {
            out.report.skipped_span.push((label, cell.sites.len(), frac));
            continue;
        }
        let shared = cell.sites.iter().filter(|g| governed.contains(g)).count();
        if shared > 0 {
            out.report.skipped_overlap.push((label, shared));
            continue;
        }
        // Last of the skips, so a verdict is only recorded for a cell that would
        // otherwise have been caged: a cell already skipped for its span or for
        // overlapping a deposit cage is not the validator's to have an opinion about, and
        // reporting one would misattribute the refusal.
        if validate {
            let v = crate::model::motif_check::check(
                cell,
                crate::model::helixfit::HelixParams::default(),
            );
            let ok = v.passes();
            out.report.verdicts.push(v.clone());
            if !ok {
                out.report.refused_unphysical.push(v);
                continue;
            }
        }
        let locked = cage_one(cell, have, &declared_pairs, pos, k_cage, k_pair, &mut out);
        out.report.locked.push(locked);
    }
    out
}

/// Lay one cell's cage into the plan and report it.
fn cage_one(
    cell: &MotifCell,
    have: &HashSet<(usize, usize)>,
    declared_pairs: &HashSet<(usize, usize)>,
    pos: &crate::geom::Positions,
    k_cage: f64,
    k_pair: f64,
    out: &mut MotifLockPlan,
) -> LockedMotif {
    let own_pairs: HashSet<(usize, usize)> = cell.pairs.iter().copied().collect();
    let mut n_cage = 0;
    let mut n_pair = 0;
    let mut n_rested = 0;
    let mut span = (f64::INFINITY, 0.0f64);
    for i in 0..cell.sites.len() {
        for j in i + 1..cell.sites.len() {
            let (u, v) = (cell.sites[i], cell.sites[j]);
            if u == v {
                continue;
            }
            let key = (u.min(v), u.max(v));
            let rest = cell.site_dist_nm(i, j);
            if !rest.is_finite() {
                continue;
            }
            span = (span.0.min(rest), span.1.max(rest));
            if have.contains(&key) {
                // One edge per pair: the model's own edge is re-rested on the motif
                // distance rather than having a second, disagreeing edge laid over it.
                out.rested.insert(key, rest);
                n_rested += 1;
                continue;
            }
            // A pair the cell declares and the design's pair list does not is a real base
            // pair the dot-bracket could not express, so it carries the pair stiffness.
            let declared_here = own_pairs.contains(&(i, j)) && !declared_pairs.contains(&key);
            let k = if declared_here { k_pair } else { k_cage };
            if declared_here {
                n_pair += 1;
            } else {
                n_cage += 1;
            }
            out.edges.push(KlEdge { u, v, rest_nm: rest, k });
        }
    }
    for &g in &cell.sites {
        out.governed.insert(g);
    }
    let mut declared_pairs = Vec::with_capacity(cell.pairs.len());
    for &(i, j) in &cell.pairs {
        let d = cell.site_dist_nm(i, j);
        if d.is_finite() {
            out.report.pair_widths_nm.push(d);
            declared_pairs.push((i, j, d));
        }
    }
    let built: Vec<[f64; 3]> =
        cell.sites.iter().filter(|&&g| g < pos.len()).map(|&g| pos.row(g)).collect();
    let rmsd = if built.len() == cell.coords_nm.len() {
        kabsch_rmsd(&cell.coords_nm, &built)
    } else {
        f64::NAN
    };
    LockedMotif {
        label: cell.label(),
        n_sites: cell.sites.len(),
        n_pairs: cell.pairs.len(),
        n_cage_edges: n_cage,
        n_pair_edges: n_pair,
        n_rested,
        rest_span_nm: if span.0.is_finite() { span } else { (0.0, 0.0) },
        kabsch_rmsd_nm: rmsd,
        sites: cell.sites.clone(),
        declared_nm: cell.coords_nm.clone(),
        declared_pairs,
    }
}

/// Residual of a reflection-free Kabsch superposition of `a` onto `b`, nm.
///
/// Diagnostic only: it reports how far the export drew a motif from its own declared
/// geometry, and no pose is applied — an internal distance cage is invariant under rigid
/// motion. Delegates to the shared superposition so there is one Kabsch in the crate.
#[must_use]
pub fn kabsch_rmsd(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    if a.len() != b.len() || a.is_empty() {
        return f64::NAN;
    }
    crate::analysis::helixfit::kabsch(a, b).2
}

#[cfg(test)]
#[path = "../tests/model_motif_lock.rs"]
mod tests;
