//! Whether a declared motif's own geometry is physical enough to cage.
//!
//! Caging a cell asserts that the export's coordinates for it are the shape the design
//! means. That assertion is only as good as the coordinates, and an export can ship a
//! cell with sites it never placed, backbone steps no bond can span, or "pairs" further
//! apart than two nucleotides of one ladder rung. Holding such a cell reproduces the
//! defect faithfully and reports a small RMSD while doing it.
//!
//! Every bound here is derived from the model's own ideal A-form duplex or from a
//! constant already measured off deposits; none is chosen for a design. None of the
//! checks needs a reference structure or any knowledge of the intended fold — they ask
//! only whether the declared geometry could be a nucleic acid at all.
//!
//! On failure the caller REFUSES the cage and says which check failed with its numbers.
//! Nothing here repairs coordinates: a refusal is the right outcome for an unphysical
//! input, and a partial cage is not.
//!
//! Long-form notes: docs/physics.md

use crate::io::pyfurnace_json::MotifCell;
use crate::model::helixfit::{duplex_rests, strand_step_nm, HelixParams};

/// Closest two sites of an ideal A-form duplex come without being covalent neighbours.
///
/// The bend-sensitive cross-diagonal: shorter than the rung, and shorter than the
/// two-step distance along either strand. It is the floor a declared pair has to clear,
/// because two sites called a pair cannot sit closer than two unbonded sites of a plain
/// duplex do.
#[must_use]
pub fn ideal_closest_non_neighbour_nm(p: HelixParams) -> f64 {
    duplex_rests(p).diagonal_b_nm
}

/// Widest two sites can be and still be called a base pair, nm.
///
/// The ideal rung plus one ideal strand step: a "pair" wider than a rung by more than a
/// whole nucleotide's own step along the ladder is not a pair, it is two sites a rung
/// apart in different steps. Deliberately generous — the cells this runs on are the ones
/// whose pairing is NOT A-form, so the band has to admit sheared, Hoogsteen and wobble
/// geometry and reject only what no pair can be.
#[must_use]
pub fn widest_pair_nm(p: HelixParams) -> f64 {
    duplex_rests(p).rung_nm + strand_step_nm(p)
}

/// One way a declared motif geometry can be unphysical.
#[derive(Debug, Clone, PartialEq)]
pub enum MotifDefect {
    /// The export placed fewer sites than the cell covers, so the cage would be laid over
    /// coordinates that do not exist.
    MissingCoords {
        /// Sites with no declared coordinate.
        n_missing: usize,
        /// Sites the cell covers.
        n_sites: usize,
    },
    /// A declared coordinate is not a finite number.
    NonFiniteCoord {
        /// How many.
        n: usize,
    },
    /// A covalent step of the declared geometry is outside the deposit envelope.
    BackboneStep {
        /// Steps outside it.
        n_outside: usize,
        /// Steps measured.
        n_steps: usize,
        /// Shortest, nm.
        min_nm: f64,
        /// Longest, nm.
        max_nm: f64,
    },
    /// A declared pair is not a width any base pair has.
    PairWidth {
        /// Pairs outside the band.
        n_outside: usize,
        /// Pairs declared.
        n_pairs: usize,
        /// Narrowest, nm.
        min_nm: f64,
        /// Widest, nm.
        max_nm: f64,
    },
    /// Two sites that are neither covalent neighbours nor a declared pair are closer than
    /// the model's own hard-clash cutoff: the declared geometry contains a clash.
    SelfClash {
        /// Pairs of sites under the cutoff.
        n: usize,
        /// Closest approach, nm.
        closest_nm: f64,
    },
}

impl MotifDefect {
    /// One line, with the numbers that failed.
    #[must_use]
    pub fn line(&self) -> String {
        match *self {
            Self::MissingCoords { n_missing, n_sites } => {
                format!("{n_missing} of {n_sites} site(s) carry no declared coordinate")
            }
            Self::NonFiniteCoord { n } => format!("{n} declared coordinate(s) are not finite"),
            Self::BackboneStep { n_outside, n_steps, min_nm, max_nm } => format!(
                "{n_outside} of {n_steps} covalent step(s) outside [{:.2}, {:.2}] nm \
                 (declared {min_nm:.4} - {max_nm:.4})",
                crate::units::COVALENT_STEP_LOWER_NM,
                crate::units::COVALENT_STEP_UPPER_NM
            ),
            Self::PairWidth { n_outside, n_pairs, min_nm, max_nm } => format!(
                "{n_outside} of {n_pairs} declared pair(s) outside [{:.4}, {:.4}] nm \
                 (declared {min_nm:.4} - {max_nm:.4})",
                ideal_closest_non_neighbour_nm(HelixParams::default()),
                widest_pair_nm(HelixParams::default())
            ),
            Self::SelfClash { n, closest_nm } => format!(
                "{n} non-neighbour site pair(s) closer than the {:.2} nm hard-clash cutoff \
                 (closest {closest_nm:.4} nm)",
                crate::analysis::report::CLASH_HARD_NM
            ),
        }
    }
}

/// What the checks measured on one declared cell, whether or not it passed.
#[derive(Debug, Clone, PartialEq)]
pub struct MotifVerdict {
    /// The cell's report label. Carries no design name.
    pub label: String,
    /// Sites the cell covers.
    pub n_sites: usize,
    /// Declared pairs.
    pub n_pairs: usize,
    /// Every check that failed, in check order. Empty is a pass.
    pub defects: Vec<MotifDefect>,
    /// Covalent steps of the declared geometry: count, median, min, max, nm.
    pub steps: Option<(usize, f64, f64, f64)>,
    /// Declared pair widths: min, max, nm.
    pub pairs_nm: Option<(f64, f64)>,
    /// Closest approach between two sites that are neither covalent neighbours nor a
    /// declared pair, nm.
    pub closest_non_neighbour_nm: f64,
}

impl MotifVerdict {
    /// Whether the cell's declared geometry may be caged.
    #[must_use]
    pub fn passes(&self) -> bool {
        self.defects.is_empty()
    }

    /// `PASS`, or `FAIL: ...` with every failing check and its numbers.
    #[must_use]
    pub fn line(&self) -> String {
        if self.passes() {
            return "PASS".into();
        }
        let d: Vec<String> = self.defects.iter().map(MotifDefect::line).collect();
        format!("FAIL: {}", d.join("; "))
    }
}

/// Measure one declared cell against the physical bounds.
///
/// `sites` are global nucleotide indices, so two sites are covalent neighbours exactly
/// when their indices differ by one; a cell's two strands are not adjacent in that
/// numbering, which is what keeps a strand break out of the backbone-step measurement.
#[must_use]
pub fn check(cell: &MotifCell, p: HelixParams) -> MotifVerdict {
    let mut v = MotifVerdict {
        label: cell.label(),
        n_sites: cell.sites.len(),
        n_pairs: cell.pairs.len(),
        defects: Vec::new(),
        steps: None,
        pairs_nm: None,
        closest_non_neighbour_nm: f64::NAN,
    };
    // (a) completeness, before anything reads a coordinate.
    if cell.n_missing_coords > 0 || cell.coords_nm.len() != cell.sites.len() {
        let n_missing = cell
            .n_missing_coords
            .max(cell.sites.len() - cell.coords_nm.len().min(cell.sites.len()));
        v.defects.push(MotifDefect::MissingCoords { n_missing, n_sites: cell.sites.len() });
        return v;
    }
    let n_bad = cell.coords_nm.iter().filter(|c| !c.iter().all(|x| x.is_finite())).count();
    if n_bad > 0 {
        v.defects.push(MotifDefect::NonFiniteCoord { n: n_bad });
        return v;
    }

    // (b) covalent steps, against the envelope the covalent wall is already built on.
    let mut steps: Vec<f64> = Vec::new();
    for i in 0..cell.sites.len() {
        for j in i + 1..cell.sites.len() {
            if cell.sites[i].abs_diff(cell.sites[j]) == 1 {
                steps.push(cell.site_dist_nm(i, j));
            }
        }
    }
    if !steps.is_empty() {
        let mut sorted = steps.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
        let med = sorted[sorted.len() / 2];
        let (lo, hi) = (crate::units::COVALENT_STEP_LOWER_NM, crate::units::COVALENT_STEP_UPPER_NM);
        let n_outside = steps.iter().filter(|&&d| d < lo || d > hi).count();
        v.steps = Some((steps.len(), med, sorted[0], sorted[sorted.len() - 1]));
        if n_outside > 0 {
            v.defects.push(MotifDefect::BackboneStep {
                n_outside,
                n_steps: steps.len(),
                min_nm: sorted[0],
                max_nm: sorted[sorted.len() - 1],
            });
        }
    }

    // (c) declared pair widths, and the closest approach between two sites the cell says
    // are neither bonded nor paired.
    if !cell.pairs.is_empty() {
        let w: Vec<f64> = cell.pairs.iter().map(|&(a, b)| cell.site_dist_nm(a, b)).collect();
        let (lo, hi) = (ideal_closest_non_neighbour_nm(p), widest_pair_nm(p));
        let n_outside = w.iter().filter(|&&d| d < lo || d > hi).count();
        let min = w.iter().copied().fold(f64::INFINITY, f64::min);
        let max = w.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        v.pairs_nm = Some((min, max));
        if n_outside > 0 {
            v.defects.push(MotifDefect::PairWidth {
                n_outside,
                n_pairs: w.len(),
                min_nm: min,
                max_nm: max,
            });
        }
    }
    let paired: std::collections::HashSet<(usize, usize)> =
        cell.pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let mut closest = f64::INFINITY;
    let mut n_clash = 0;
    for i in 0..cell.sites.len() {
        for j in i + 1..cell.sites.len() {
            if cell.sites[i].abs_diff(cell.sites[j]) == 1 || paired.contains(&(i, j)) {
                continue;
            }
            let d = cell.site_dist_nm(i, j);
            closest = closest.min(d);
            if d < crate::analysis::report::CLASH_HARD_NM {
                n_clash += 1;
            }
        }
    }
    v.closest_non_neighbour_nm = closest;
    if n_clash > 0 {
        v.defects.push(MotifDefect::SelfClash { n: n_clash, closest_nm: closest });
    }
    v
}

#[cfg(test)]
#[path = "../tests/model_motif_check.rs"]
mod tests;
