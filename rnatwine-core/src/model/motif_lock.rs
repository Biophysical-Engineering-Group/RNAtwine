//! Hold a declared motif at its own geometry, for motifs no deposit template covers.
//!
//! A cell is caged when the exporter marked it `autopairing = false` AND it declares a
//! pairing the dot-bracket cannot express; the cage is all-pairs at its own rest lengths and
//! re-rests existing edges rather than doubling them. Stems, dovetails, utility cells and
//! anything a deposit-derived cage governs are never caged.
//!
//! Long-form notes: docs/physics.md

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::io::pyfurnace_json::{Export, MotifCell};
use crate::model::kissing_loop::KlEdge;

/// Largest fraction of a design's nucleotides one DRAWN cell may cage: a pyFuRNAce drawing
/// of a design imported from coordinates can declare one collapsed catch-all cell, and caging
/// it would pin the whole structure to the drawing. Set at the geometric midpoint of the
/// largest legitimate caged span on the test panel (0.2081) and the one-half of a collapsed
/// matrix. A measured lock (an import's lock file) is exempt: a compact natural RNA's rigid
/// core covers 37-40% of the molecule (Tetrahymena intron 7EZ0, 144 of 387 nt).
pub const MOTIF_LOCK_MAX_SPAN_FRACTION: f64 = 0.3226;

/// What the lock did for one motif.
#[derive(Debug, Clone, PartialEq)]
pub struct LockedMotif {
    /// `type:row,col`, the cell's own label.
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

/// How closely a relaxed structure reproduces a caged motif's declared geometry: the
/// acceptance question asked of the RESULT, not the build.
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
    pub locked: Vec<LockedMotif>,
    /// Candidates skipped for covering too much of the design: label, sites, fraction.
    pub skipped_span: Vec<(String, usize, f64)>,
    /// Candidates skipped for overlapping a deposit-derived cage: label, sites shared.
    pub skipped_overlap: Vec<(String, usize)>,
    /// Candidates skipped because the export declared no usable coordinates for them.
    pub skipped_no_coords: Vec<(String, usize)>,
    /// Candidates refused because their declared geometry is not physical (a cage would hold
    /// the defect faithfully); empty under `validate = false`.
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
    /// Cells from an import's lock file: measured geometry, caged without the drawn-motif check.
    pub n_measured: usize,
    /// Of [`Self::locked`], the library aptamers (`aptamer_motif`), first in the list. Held
    /// at their reference deposit's geometry, so the capsule, the boundary brace and the
    /// atomistic export treat them as every caged motif.
    pub n_aptamer: usize,
    /// Aptamer instances skipped for sharing nucleotides with a kissing-loop cage: label,
    /// nucleotides shared.
    pub aptamer_skipped: Vec<(String, usize)>,
    /// Why no aptamer was searched for, when none was.
    pub aptamer_notices: Vec<String>,
}

impl MotifLockReport {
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

/// Half-width of the band a rung has to fall in to read as A-form, nm: the spread of the
/// deposit rungs the ideal was fitted to, used only for reporting.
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
    pub report: MotifLockReport,
}

/// Plan the cages for a design.
///
/// `have` is the model's normalized edge set, `pairs` the design's pair list, `governed` the
/// nucleotides a deposit-derived cage holds. Measured cells ([`MotifCell::measured`]: an
/// import's locks) are planned first, so a drawn cell over the same nucleotides is the one
/// skipped. Selection, in order: `autopairing = false`; a declared pairing (unless
/// `include_unpaired`); coordinates for every site; span within
/// [`MOTIF_LOCK_MAX_SPAN_FRACTION`] unless the cell is measured; no overlap with `governed`
/// or with a cell already caged. Every rejection is reported, never fatal.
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
    out.report.n_declared = export.cells.len() - export.n_carried;
    let declared_pairs: HashSet<(usize, usize)> =
        pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let is_measured =
        |c: &MotifCell| c.measured || export.version == crate::io::locks::LOCKS_VERSION;
    let ordered = export
        .autopairing_off()
        .filter(|c| is_measured(c))
        .chain(export.autopairing_off().filter(|c| !is_measured(c)));

    for cell in ordered {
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
        let measured = is_measured(cell);
        let frac = cell.sites.len() as f64 / export.n_nt.max(1) as f64;
        if frac > MOTIF_LOCK_MAX_SPAN_FRACTION && !measured {
            out.report.skipped_span.push((label, cell.sites.len(), frac));
            continue;
        }
        let shared =
            cell.sites.iter().filter(|g| governed.contains(g) || out.governed.contains(g)).count();
        if shared > 0 {
            out.report.skipped_overlap.push((label, shared));
            continue;
        }
        // Last of the skips, so a verdict is recorded only for a cell that would otherwise have
        // been caged. The check catches an unphysical DRAWN motif; an imported lock's geometry is
        // the structure as measured, whose non-helical steps and stacks lie outside the ideal
        // duplex's bands (the deposits' within-strand steps reach 1.20 nm), so it is not checked.
        if measured {
            out.report.n_measured += 1;
        }
        if validate && !measured {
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

/// Lay one cell's cage into the plan and report it. Also used by
/// [`crate::model::aptamer_motif`], whose rests are a deposit's rather than an export's.
#[must_use]
pub fn cage_one(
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

/// Residual of a reflection-free Kabsch superposition of `a` onto `b`, nm; diagnostic only,
/// since an internal distance cage is invariant under rigid motion.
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
