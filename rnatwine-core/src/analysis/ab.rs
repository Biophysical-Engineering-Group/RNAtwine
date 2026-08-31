//! A/B comparison across designs and parameter arms.
//!
//! Ported from Python `analysis/ab.py`.
//!
//! # What is ported, and what is deliberately not
//!
//! `ab.py` is two things stacked: one **measurement** ([`out_of_plane`]) and one
//! **batch driver** (`ab_run`) that folds every design under every arm across a
//! multiprocessing pool, writes `.dat`/`.npy`/HTML per arm, and appends to
//! `summary.json` after each row.
//!
//! The measurement is ported. The driver is **not**, and the reason is not
//! effort:
//!
//! * Its whole job is orchestration — process pool, directory layout, an optional
//!   `make_viewer_data` import that is `None` when absent. A native app schedules
//!   its own work and writes through the GUI's file dialogs; a transliterated
//!   `os.makedirs` triple would be dead code.
//! * Its one documented hazard does not survive the port. Python's `setup`
//!   callback sets module globals that "do NOT reach worker processes in a
//!   multiprocessing pool" — a trap that "silently produced three identical rows
//!   in a radius sweep that was supposed to vary the radius". Rust has no
//!   module-global rebinding of that kind and no fork-based pool; the equivalent
//!   is passing the arm's flags by value, which is what [`AbRow`] records.
//! * Zero fixtures exercise it; it is off the adopted path entirely.
//!
//! What IS kept is the row shape, as [`AbRow`], because it fixes what a
//! comparison must report — and it reports the four metrics plus the clash counts
//! and the KL gaps, never energy alone.

use crate::analysis::report::RelaxationReport;
use crate::geom::{sub, Positions};
use crate::model::Termination;

/// Out-of-plane extent: the third singular value of the centred coordinates,
/// divided by `sqrt(N)`.
///
/// Python: `ab.py::_oop`.
///
/// # Read this as fidelity, never as realism
///
/// The Python source is explicit: `oop_nm` minus `oop_built_nm` is a **fidelity**
/// measure, not a realism measure. Built structures are idealised — crossovers
/// forced parallel, no strain — so this must not be used to rank physical
/// plausibility, only to detect runaway deformation. For validated scoring use
/// the gap and the twist register ([`crate::analysis::report::KlDetail`]).
///
/// Returns 0.0 for an empty input, where numpy's SVD would raise.
#[must_use]
pub fn out_of_plane(pos: &Positions) -> f64 {
    let rows: Vec<crate::geom::Vec3> = pos.rows().collect();
    if rows.is_empty() {
        return 0.0;
    }
    let c = crate::linalg::mean(&rows);
    let centred: Vec<crate::geom::Vec3> = rows.iter().map(|&r| sub(r, c)).collect();
    let (_vt, sig) = crate::linalg::svd_right(&centred);
    // `sig` is descending, so `sig[2]` is numpy's `s[2]`.
    sig[2] / (rows.len() as f64).sqrt()
}

/// One row of an A/B comparison: a design under an arm.
///
/// Python: the `dict` appended to `rows` in `ab_run`. **All four report metrics
/// are present**, and the per-KL gaps alongside them — a formed/total boolean
/// without its gaps is unreadable on `5HTA` and `6HBC_prog`, which close every
/// gap to 10.03 A and still read 0 formed.
#[derive(Debug, Clone, PartialEq)]
pub struct AbRow {
    /// Design label.
    pub design: String,
    /// Arm label.
    pub arm: String,
    /// Wall time, seconds.
    pub wall_s: f64,
    /// Non-bonded contacts under 0.45 nm — interpenetration.
    pub clash45: usize,
    /// Non-bonded contacts under 0.60 nm — the wider reporting window.
    pub clash60: usize,
    /// Out-of-plane extent of the relaxed structure, nm.
    pub oop_nm: f64,
    /// Out-of-plane extent of the built structure, nm. The DIFFERENCE is the
    /// fidelity measure; see [`out_of_plane`].
    pub oop_built_nm: f64,
    /// Per-KL mean rung gaps, Angstrom, in loop order.
    pub kl_gaps_ang: Vec<f64>,
    /// Loops whose twist register passed, of the total.
    pub kl_formed: (usize, usize),
    /// RMS displacement from the built structure, nm.
    pub rmsd_nm: f64,
    /// Segments whose rise per base pair moved beyond tolerance, of the total.
    pub stacks_disturbed: (usize, usize),
    /// How the solve ended. A capped run is **not** converged.
    pub termination: Termination,
    /// Final energy, pN*nm — last in the struct, because it is last in the
    /// reading order: a low energy with 60 clashes is not a good structure.
    pub energy: f64,
}

impl AbRow {
    /// Build a row from a scored report.
    ///
    /// The clash counts, KL gaps, RMSD, stack counts and termination all come off
    /// the one [`RelaxationReport`], so a row cannot report a metric from one
    /// geometry beside a metric from another.
    #[must_use]
    pub fn from_report(
        design: impl Into<String>,
        arm: impl Into<String>,
        wall_s: f64,
        rep: &RelaxationReport,
        pos_built: &Positions,
        pos_relaxed: &Positions,
    ) -> Self {
        Self {
            design: design.into(),
            arm: arm.into(),
            wall_s,
            clash45: rep.n_clashes_045,
            clash60: rep.clash_pairs.len(),
            oop_nm: out_of_plane(pos_relaxed),
            oop_built_nm: out_of_plane(pos_built),
            kl_gaps_ang: rep.kl.iter().map(|k| k.gap_ang).collect(),
            kl_formed: (rep.kl_formed_n(), rep.kl_total()),
            rmsd_nm: rep.rmsd_nm,
            stacks_disturbed: (rep.stacks_disturbed, rep.stacks_total),
            termination: rep.termination,
            energy: rep.energy_final,
        }
    }

    /// A one-line summary, in the same reading order as
    /// [`RelaxationReport::summary`].
    #[must_use]
    pub fn summary(&self) -> String {
        format!(
            "{} / {} | E {:.4} ({}) | KLs {}/{} | clashes {} (<0.45) {} (<0.60) | \
             RMSD {:.3} nm | stacks {}/{} | oop {:.3} vs built {:.3} nm | {:.0}s",
            self.design,
            self.arm,
            self.energy,
            self.termination.as_str(),
            self.kl_formed.0,
            self.kl_formed.1,
            self.clash45,
            self.clash60,
            self.rmsd_nm,
            self.stacks_disturbed.0,
            self.stacks_disturbed.1,
            self.oop_nm,
            self.oop_built_nm,
            self.wall_s
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn out_of_plane_is_zero_for_a_planar_cloud() {
        // Points in the xy plane have no third principal extent.
        let rows: Vec<[f64; 3]> = (0..20)
            .map(|k| {
                let t = k as f64 * 0.31;
                [t.cos() * 3.0, t.sin() * 2.0, 0.0]
            })
            .collect();
        let v = out_of_plane(&Positions::from_rows(&rows));
        assert!(v < 1e-14, "planar cloud read {v}");
    }

    #[test]
    fn out_of_plane_scales_with_the_thickness_and_not_with_the_count() {
        // Two slabs of the same thickness but different point counts must read the
        // same, which is what dividing by sqrt(N) is for.
        let slab = |n: usize, half: f64| -> Positions {
            let rows: Vec<[f64; 3]> = (0..n)
                .map(|k| {
                    let t = k as f64 * 0.37;
                    [
                        t.cos() * 5.0,
                        t.sin() * 5.0,
                        if k % 2 == 0 { half } else { -half },
                    ]
                })
                .collect();
            Positions::from_rows(&rows)
        };
        let a = out_of_plane(&slab(40, 0.5));
        let b = out_of_plane(&slab(400, 0.5));
        assert!((a - b).abs() / a < 0.05, "{a} vs {b}");
        // Doubling the thickness doubles the reading.
        let c = out_of_plane(&slab(400, 1.0));
        assert!((c / b - 2.0).abs() < 0.05, "{c} vs {b}");
    }

    #[test]
    fn out_of_plane_is_invariant_under_a_rigid_motion() {
        let rows: Vec<[f64; 3]> = (0..30)
            .map(|k| {
                let t = k as f64 * 0.21;
                [t.cos() * 4.0, t.sin() * 3.0, 0.2 * (k % 3) as f64]
            })
            .collect();
        let p = Positions::from_rows(&rows);
        let moved: Vec<[f64; 3]> = rows
            .iter()
            .map(|r| [-r[1] + 10.0, r[2] - 4.0, r[0] + 1.0])
            .collect();
        let a = out_of_plane(&p);
        let b = out_of_plane(&Positions::from_rows(&moved));
        assert!((a - b).abs() < 1e-12, "{a} vs {b}");
    }

    #[test]
    fn an_empty_cloud_returns_zero_rather_than_panicking() {
        assert_eq!(out_of_plane(&Positions::from_rows(&[])), 0.0);
    }
}
