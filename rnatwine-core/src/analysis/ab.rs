//! A/B comparison of a design across parameter arms.

use crate::analysis::report::RelaxationReport;
use crate::geom::{sub, Positions};
use crate::model::Termination;

/// Out-of-plane extent: third singular value of centered coordinates, divided by `sqrt(N)`.
///
/// Fidelity measure only; not for ranking physical plausibility. Returns 0.0 for empty input.
#[must_use]
pub fn out_of_plane(pos: &Positions) -> f64 {
    let rows: Vec<crate::geom::Vec3> = pos.rows().collect();
    if rows.is_empty() {
        return 0.0;
    }
    let c = crate::linalg::mean(&rows);
    let centred: Vec<crate::geom::Vec3> = rows.iter().map(|&r| sub(r, c)).collect();
    let (_vt, sig) = crate::linalg::svd_right(&centred);
    // `sig` is descending, so `sig[2]` is the smallest singular value.
    sig[2] / (rows.len() as f64).sqrt()
}

/// One row of an A/B comparison: a design under an arm.
///
/// Carries per-KL gaps too, since formed/total alone can't distinguish a closed
/// loop from one that fails the twist check.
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
    /// Stacked base-pair steps whose handedness changed from the build, of the total.
    pub flipped_steps: (usize, usize),
    /// Duplex rests moved off their built length, and the largest move in nm. `(0, 0.0)`
    /// under `duplex_rest_source = "built"`, so an A/B pair over that flag reads the
    /// retarget the arm applied rather than only its consequences.
    pub duplex_rest_retargeted: (usize, f64),
    /// How the solve ended. A capped run is **not** converged.
    pub termination: Termination,
    /// Final energy, pN*nm — last in the struct, because it is last in the
    /// reading order: a low energy with 60 clashes is not a good structure.
    pub energy: f64,
}

impl AbRow {
    /// Build a row from a scored report.
    ///
    /// All fields come from one `RelaxationReport`, so a row can't mix metrics from different geometries.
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
            flipped_steps: (rep.steps.flipped.len(), rep.steps.n_steps),
            duplex_rest_retargeted: (rep.duplex_rest_retargeted, rep.duplex_rest_max_move_nm),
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
             RMSD {:.3} nm | stacks {}/{} | flipped steps {}/{} | duplex rests {} (max {:.3} nm) | oop {:.3} vs \
             built {:.3} nm | {:.0}s",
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
            self.flipped_steps.0,
            self.flipped_steps.1,
            self.duplex_rest_retargeted.0,
            self.duplex_rest_retargeted.1,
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
        // Two slabs of the same thickness but different point counts must read
        // the same, which is what dividing by sqrt(N) is for.
        let slab = |n: usize, half: f64| -> Positions {
            let rows: Vec<[f64; 3]> = (0..n)
                .map(|k| {
                    let t = k as f64 * 0.37;
                    [t.cos() * 5.0, t.sin() * 5.0, if k % 2 == 0 { half } else { -half }]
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
        let moved: Vec<[f64; 3]> =
            rows.iter().map(|r| [-r[1] + 10.0, r[2] - 4.0, r[0] + 1.0]).collect();
        let a = out_of_plane(&p);
        let b = out_of_plane(&Positions::from_rows(&moved));
        assert!((a - b).abs() < 1e-12, "{a} vs {b}");
    }

    #[test]
    fn an_empty_cloud_returns_zero_rather_than_panicking() {
        assert_eq!(out_of_plane(&Positions::from_rows(&[])), 0.0);
    }
}
