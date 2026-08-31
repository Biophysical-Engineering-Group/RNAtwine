//! Ported from Python `model/helixfit.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! Fitting a helical stack to an **ideal A-form duplex**: the shape parameters, the
//! canonical duplex they generate, and the rigid alignment that maps one onto a
//! design's coordinates.
//!
//! # Scope — NOT on the adopted path
//!
//! `pipeline.fold(route="plain")` never calls this module: measured 0 calls, and
//! `ADOPTED_TERMS.md` records the same for `least_squares` at `helixfit.py` line
//! 170, which is `calibrate`'s optimiser. It is reached only through the
//! bendable/staged routes and the viewer.
//!
//! It is ported anyway because the **PDB exporter** (`rnatwine-pdb`, a stated
//! deliverable) needs `ideal_duplex` and `HelixFit` to place full-atom residues, and
//! because the ideal-duplex parameters here are the reference geometry the rest of
//! this track's tests are built on.
//!
//! What is **deliberately not ported**: [`calibrate`]'s least-squares refinement of
//! the five shape parameters. It needs a nonlinear optimiser, has zero calls on the
//! adopted path, and fitting shape parameters per design is a research operation
//! rather than part of the solve. The fixed-parameter [`fit_segment`] is what the
//! exporter and the viewer actually use.
//!
//! # These constants differ from the ones elsewhere in the crate
//!
//! `AFORM_RISE_NM` here is **0.2800**, while `model::stacking::AFORM_RISE_NM` and
//! `solve::twist::RISE_NM` are **0.281**. Both values are in the live Python source,
//! in modules that do not talk to each other. The 0.2800 is the ideal-duplex
//! generator's rise (what `ideal_duplex` and therefore the PDB placement use); the
//! 0.281 is the A-form step the energy terms are calibrated against. Reconciling
//! them would change either the exporter's geometry or the solved energy, so both
//! are carried with their own names and this note.

use crate::error::{Error, Result};
use crate::geom::{norm, sub, Positions, Vec3};
use crate::linalg::{mat_vec, rigid_align, Mat3};

/// Ideal-duplex backbone radius, nm.
pub const AFORM_R_BB_NM: f64 = 0.7553;

/// Ideal-duplex strand phase offset, radians (81.39 deg).
pub const AFORM_DELTA_DEG: f64 = 81.39;

/// Ideal-duplex rise per base pair, nm.
///
/// **0.2800, not the 0.281 the energy terms use** — see the module docs.
pub const AFORM_RISE_NM: f64 = 0.2800;

/// Ideal-duplex twist per base pair, degrees.
pub const AFORM_TWIST_DEG: f64 = 32.730;

/// Ideal-duplex strand stagger along the axis, nm.
pub const AFORM_STAGGER_NM: f64 = -0.2732;

/// Ideal-duplex shape parameters, in nm and degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixParams {
    /// Backbone radius, nm.
    pub r_bb: f64,
    /// Strand phase offset, radians.
    pub delta: f64,
    /// Rise per base pair, nm.
    pub rise: f64,
    /// Twist per base pair, degrees.
    pub twist_deg: f64,
    /// Strand stagger, nm.
    pub stagger: f64,
}

impl Default for HelixParams {
    fn default() -> Self {
        Self {
            r_bb: AFORM_R_BB_NM,
            delta: AFORM_DELTA_DEG.to_radians(),
            rise: AFORM_RISE_NM,
            twist_deg: AFORM_TWIST_DEG,
            stagger: AFORM_STAGGER_NM,
        }
    }
}

impl HelixParams {
    /// The five parameters as a vector, in Python's order. Python: `as_vector`.
    #[must_use]
    pub fn as_vector(&self) -> [f64; 5] {
        [
            self.r_bb,
            self.delta,
            self.rise,
            self.twist_deg,
            self.stagger,
        ]
    }

    /// Rebuild from that vector. Python: `from_vector`.
    #[must_use]
    pub fn from_vector(v: [f64; 5]) -> Self {
        Self {
            r_bb: v[0],
            delta: v[1],
            rise: v[2],
            twist_deg: v[3],
            stagger: v[4],
        }
    }
}

/// One segment fitted to an ideal duplex.
#[derive(Debug, Clone, PartialEq)]
pub struct HelixFit {
    /// Which stack this is, or `None` for an unlabelled fit (Python uses -1).
    pub stack: Option<usize>,
    /// Base pairs fitted.
    pub n_bp: usize,
    /// Maps canonical -> design frame.
    pub rotation: Mat3,
    /// Design-frame origin of the canonical first base pair.
    pub translation: Vec3,
    /// Fit residual, nm.
    pub rmsd_nm: f64,
}

impl HelixFit {
    /// Unit helix axis in the design frame — the canonical axis is `+z`, so this is
    /// the rotation's third **column**. Python: the `axis` property.
    #[must_use]
    pub fn axis(&self) -> Vec3 {
        let c = [
            self.rotation[0][2],
            self.rotation[1][2],
            self.rotation[2][2],
        ];
        let n = norm(c);
        crate::linalg::scale(c, 1.0 / n)
    }

    /// Axis point at the first base pair. Python: `start`.
    #[must_use]
    pub fn start(&self) -> Vec3 {
        self.translation
    }

    /// Axis point at the last base pair. Python: `end`.
    ///
    /// Uses the module constant [`AFORM_RISE_NM`], **not** the fit's own `rise` —
    /// Python does the same (`self.translation + self.axis * (self.n_bp - 1) *
    /// AFORM_RISE_NM`), so a fit made with non-default parameters reports an `end`
    /// inconsistent with its own geometry. Reproduced rather than corrected: a caller
    /// comparing `end` against Python's would otherwise diverge.
    #[must_use]
    pub fn end(&self) -> Vec3 {
        crate::linalg::add(
            self.translation,
            crate::linalg::scale(self.axis(), (self.n_bp - 1) as f64 * AFORM_RISE_NM),
        )
    }
}

/// Canonical ideal A-form duplex, axis along `+z`, first base pair at the origin.
///
/// Python: `ideal_duplex`. Returns `(strand_a, strand_b)` in base-pair order, so
/// `a[k]` pairs with `b[k]`. Coordinates are **oxDNA backbone sites**, which is what
/// a `.dat` file stores — not phosphate or C1' positions.
///
/// # Errors
///
/// `n_bp < 1`.
pub fn ideal_duplex(n_bp: usize, p: HelixParams) -> Result<(Vec<Vec3>, Vec<Vec3>)> {
    if n_bp < 1 {
        return Err(Error::Inconsistent(format!(
            "n_bp must be >= 1, got {n_bp}"
        )));
    }
    let tw = p.twist_deg.to_radians();
    let mut a = Vec::with_capacity(n_bp);
    let mut b = Vec::with_capacity(n_bp);
    for k in 0..n_bp {
        let om = tw * k as f64;
        a.push([p.r_bb * om.cos(), p.r_bb * om.sin(), p.rise * k as f64]);
        b.push([
            p.r_bb * (om + p.delta).cos(),
            p.r_bb * (om + p.delta).sin(),
            p.rise * k as f64 + p.stagger,
        ]);
    }
    Ok((a, b))
}

/// Split a segment's base-pair list into the two strands' coordinates.
/// Python: `segment_coords`.
#[must_use]
pub fn segment_coords(pos: &Positions, seg: &[(usize, usize)]) -> (Vec<Vec3>, Vec<Vec3>) {
    (
        seg.iter().map(|&(i, _)| pos.row(i)).collect(),
        seg.iter().map(|&(_, j)| pos.row(j)).collect(),
    )
}

/// Fit one segment to an ideal duplex of the same base-pair count.
///
/// Python: `fit_segment`. The alignment is [`crate::linalg::rigid_align`], a
/// **reflection-free** Kabsch fit — a mirrored fit would report a small RMSD on a
/// duplex of the wrong handedness, which is the failure `solve::chirality` exists to
/// price.
///
/// The two strands are stacked (`[a; b]`) before alignment, so the fit uses both
/// backbones rather than the midpoints, and the strand phase `delta` is part of what
/// is being matched.
///
/// # Errors
///
/// Empty segment (via [`ideal_duplex`]).
pub fn fit_segment(
    pos: &Positions,
    seg: &[(usize, usize)],
    stack: Option<usize>,
    p: HelixParams,
) -> Result<HelixFit> {
    let (a, b) = segment_coords(pos, seg);
    let (ia, ib) = ideal_duplex(seg.len(), p)?;
    let mut src = ia;
    src.extend(ib);
    let mut dst = a;
    dst.extend(b);
    let (r, t) = rigid_align(&src, &dst);
    let sq: f64 = src
        .iter()
        .zip(dst.iter())
        .map(|(&s, &d)| {
            let resid = sub(crate::linalg::add(mat_vec(&r, s), t), d);
            crate::geom::dot(resid, resid)
        })
        .sum();
    Ok(HelixFit {
        stack,
        n_bp: seg.len(),
        rotation: r,
        translation: t,
        rmsd_nm: (sq / src.len() as f64).sqrt(),
    })
}

/// Fit every segment of at least `min_bp` base pairs. Python: `fit_all`.
///
/// Segments below the floor are **skipped**, so the returned fits carry their own
/// stack index rather than being positionally aligned with `segments`.
pub fn fit_all(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    min_bp: usize,
    p: HelixParams,
) -> Result<Vec<HelixFit>> {
    segments
        .iter()
        .enumerate()
        .filter(|(_, s)| s.len() >= min_bp)
        .map(|(si, s)| fit_segment(pos, s, Some(si), p))
        .collect()
}

/// Helix axis direction from base-pair midpoints, from index `a` to index `b`.
///
/// Python: `axis_direction`, which defaults to `a = 0, b = 11` — **one full helical
/// turn**, and that is the point: base-pair midpoints spiral about the axis, so a
/// chord over less than a turn measures the spiral rather than the axis. The Python
/// source records four separate false measurements produced by unsmoothed fits.
///
/// Returns `None` when the midpoints are too few or the chord degenerate.
#[must_use]
pub fn axis_direction(midpoints: &[Vec3], a: usize, b: usize) -> Option<Vec3> {
    let hi = b.min(midpoints.len().saturating_sub(1));
    if a >= midpoints.len() || hi <= a {
        return None;
    }
    crate::linalg::normalized(sub(midpoints[hi], midpoints[a]), 1e-9)
}

/// Map canonical coordinates into the design frame. Python: `place`.
#[must_use]
pub fn place(fit: &HelixFit, coords: &[Vec3]) -> Vec<Vec3> {
    coords
        .iter()
        .map(|&c| crate::linalg::add(mat_vec(&fit.rotation, c), fit.translation))
        .collect()
}

/// Map design-frame coordinates back to canonical. Python: `unplace`.
///
/// The inverse of [`place`]: since the rotation is proper orthogonal, the inverse is
/// the transpose, so this needs no matrix inversion.
#[must_use]
pub fn unplace(fit: &HelixFit, coords: &[Vec3]) -> Vec<Vec3> {
    let rt = crate::linalg::transpose(&fit.rotation);
    coords
        .iter()
        .map(|&c| mat_vec(&rt, sub(c, fit.translation)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::det;

    #[test]
    fn the_ideal_duplex_has_the_declared_radius_rise_twist_and_stagger() {
        let p = HelixParams::default();
        let (a, b) = ideal_duplex(11, p).expect("11 bp");
        assert_eq!(a.len(), 11);
        // Radius: both strands orbit at r_bb.
        for (x, y) in a.iter().zip(b.iter()) {
            assert!((x[0].hypot(x[1]) - p.r_bb).abs() < 1e-12);
            assert!((y[0].hypot(y[1]) - p.r_bb).abs() < 1e-12);
        }
        // Rise and stagger.
        for k in 0..11 {
            assert!((a[k][2] - p.rise * k as f64).abs() < 1e-12);
            assert!((b[k][2] - (p.rise * k as f64 + p.stagger)).abs() < 1e-12);
        }
        // Twist between consecutive base pairs on one strand. `atan2` returns
        // (-pi, pi], so consecutive differences must be WRAPPED: at 32.73 deg/bp the
        // 6th step crosses +180 and reads -327.27 unwrapped, which is the same angle.
        let ang = |v: Vec3| v[1].atan2(v[0]);
        let wrap = crate::solve::curl::wrap180;
        for k in 0..10 {
            let d = wrap((ang(a[k + 1]) - ang(a[k])).to_degrees());
            assert!((d - p.twist_deg).abs() < 1e-9, "step {k}: {d}");
        }
        // Strand phase offset.
        let d = wrap((ang(b[0]) - ang(a[0])).to_degrees());
        assert!((d - AFORM_DELTA_DEG).abs() < 1e-9, "{d}");
        assert!(ideal_duplex(0, p).is_err());
    }

    #[test]
    fn this_modules_rise_differs_from_the_energy_terms_rise() {
        // Both are live in the Python source, in modules that do not talk to each
        // other. Pinned so a later "cleanup" cannot silently unify them: one would
        // change the exporter's geometry, the other the solved energy.
        assert_eq!(AFORM_RISE_NM, 0.2800);
        assert_eq!(crate::model::stacking::AFORM_RISE_NM, 0.281);
        assert_eq!(crate::solve::twist::RISE_NM, 0.281);
        assert_ne!(AFORM_RISE_NM, crate::solve::twist::RISE_NM);
    }

    #[test]
    fn fitting_a_transformed_ideal_duplex_recovers_the_transform_exactly() {
        let p = HelixParams::default();
        let (ia, ib) = ideal_duplex(11, p).expect("11 bp");
        // A known rotation and translation.
        let axis = crate::linalg::normalized([0.3, -0.7, 0.6], 0.0).unwrap();
        let r = crate::linalg::rot_a_to_b([0.0, 0.0, 1.0], axis);
        let t = [1.5, -2.0, 0.25];
        let mut rows: Vec<Vec3> = Vec::new();
        for &c in ia.iter().chain(ib.iter()) {
            rows.push(crate::linalg::add(mat_vec(&r, c), t));
        }
        let pos = Positions::from_rows(&rows);
        let seg: Vec<(usize, usize)> = (0..11).map(|k| (k, 11 + k)).collect();
        let fit = fit_segment(&pos, &seg, Some(0), p).expect("fit");
        assert!(
            fit.rmsd_nm < 1e-12,
            "exact duplex should fit exactly: {}",
            fit.rmsd_nm
        );
        assert_eq!(fit.n_bp, 11);
        assert_eq!(fit.stack, Some(0));
        // The recovered axis is the applied one.
        let got = fit.axis();
        for k in 0..3 {
            assert!((got[k] - axis[k]).abs() < 1e-10, "{got:?} vs {axis:?}");
        }
        // Proper rotation, no reflection — which is what keeps a mirrored duplex
        // from fitting well.
        assert!((det(&fit.rotation) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_mirrored_duplex_does_not_fit_because_the_alignment_refuses_reflections() {
        let p = HelixParams::default();
        let (ia, ib) = ideal_duplex(11, p).expect("11 bp");
        // Mirror through the xy plane: same bond lengths, opposite handedness.
        let rows: Vec<Vec3> = ia
            .iter()
            .chain(ib.iter())
            .map(|&c| [c[0], c[1], -c[2]])
            .collect();
        let pos = Positions::from_rows(&rows);
        let seg: Vec<(usize, usize)> = (0..11).map(|k| (k, 11 + k)).collect();
        let fit = fit_segment(&pos, &seg, None, p).expect("fit");
        assert!(
            fit.rmsd_nm > 0.3,
            "a mirrored duplex must NOT fit an ideal one, got rmsd {}",
            fit.rmsd_nm
        );
        assert!((det(&fit.rotation) - 1.0).abs() < 1e-12, "still proper");
    }

    #[test]
    fn place_and_unplace_round_trip() {
        let p = HelixParams::default();
        let (ia, ib) = ideal_duplex(8, p).expect("8 bp");
        let axis = crate::linalg::normalized([0.1, 0.2, 0.97], 0.0).unwrap();
        let r = crate::linalg::rot_a_to_b([0.0, 0.0, 1.0], axis);
        let rows: Vec<Vec3> = ia
            .iter()
            .chain(ib.iter())
            .map(|&c| crate::linalg::add(mat_vec(&r, c), [0.4, 0.5, 0.6]))
            .collect();
        let pos = Positions::from_rows(&rows);
        let seg: Vec<(usize, usize)> = (0..8).map(|k| (k, 8 + k)).collect();
        let fit = fit_segment(&pos, &seg, None, p).expect("fit");
        let back = unplace(&fit, &place(&fit, &ia));
        for (a, b) in ia.iter().zip(back.iter()) {
            for k in 0..3 {
                assert!((a[k] - b[k]).abs() < 1e-10, "{a:?} vs {b:?}");
            }
        }
    }

    #[test]
    fn fit_all_skips_short_segments_and_labels_each_fit_with_its_own_stack() {
        let p = HelixParams::default();
        let (ia, ib) = ideal_duplex(11, p).expect("11 bp");
        let rows: Vec<Vec3> = ia.iter().chain(ib.iter()).copied().collect();
        let pos = Positions::from_rows(&rows);
        let full: Vec<(usize, usize)> = (0..11).map(|k| (k, 11 + k)).collect();
        let segs = vec![full.clone(), full[..3].to_vec(), full.clone()];
        let fits = fit_all(&pos, &segs, 4, p).expect("fits");
        assert_eq!(fits.len(), 2, "the 3-bp segment is skipped");
        assert_eq!(fits[0].stack, Some(0));
        assert_eq!(
            fits[1].stack,
            Some(2),
            "stack index, not position in the result"
        );
    }

    #[test]
    fn axis_direction_spans_a_full_turn_by_default() {
        let p = HelixParams::default();
        let (ia, ib) = ideal_duplex(12, p).expect("12 bp");
        let mids: Vec<Vec3> = ia
            .iter()
            .zip(ib.iter())
            .map(|(&a, &b)| crate::linalg::scale(crate::linalg::add(a, b), 0.5))
            .collect();
        // Over 11 steps — one helical turn — the chord recovers +z closely, because
        // the spiral closes.
        let over_turn = axis_direction(&mids, 0, 11).expect("12 midpoints");
        let turn_tilt = over_turn[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        // Over 3 steps it measures the spiral instead, and is visibly worse.
        let short = axis_direction(&mids, 0, 3).expect("chord");
        let short_tilt = short[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
        assert!(
            short_tilt > 2.0 * turn_tilt,
            "a sub-turn chord ({short_tilt:.2} deg) must be worse than a full turn \
             ({turn_tilt:.2} deg) — this is why the default span is 11"
        );
        assert!(axis_direction(&mids, 0, 0).is_none());
        assert!(axis_direction(&[], 0, 11).is_none());
    }
}
