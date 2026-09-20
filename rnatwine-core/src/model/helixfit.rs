//! Fitting a helical stack to an ideal A-form duplex and rigidly aligning it to a design's coordinates.
//!
//! `calibrate`'s least-squares refinement of the five shape parameters is not
//! ported; [`fit_segment`] uses fixed parameters instead.
//!
//! `AFORM_RISE_NM` here (0.2800) differs from `solve::twist::RISE_NM` (0.281) and
//! must not be unified — doing so changes exporter geometry or solved energy.
//!
//! Long-form notes: docs/physics.md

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
    /// The five parameters as a vector, in a fixed order.
    #[must_use]
    pub fn as_vector(&self) -> [f64; 5] {
        [self.r_bb, self.delta, self.rise, self.twist_deg, self.stagger]
    }

    /// Rebuild from that vector.
    #[must_use]
    pub fn from_vector(v: [f64; 5]) -> Self {
        Self { r_bb: v[0], delta: v[1], rise: v[2], twist_deg: v[3], stagger: v[4] }
    }
}

/// One segment fitted to an ideal duplex.
#[derive(Debug, Clone, PartialEq)]
pub struct HelixFit {
    /// Which stack this is, or `None` for an unlabelled fit.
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
    /// the rotation's third column.
    #[must_use]
    pub fn axis(&self) -> Vec3 {
        let c = [self.rotation[0][2], self.rotation[1][2], self.rotation[2][2]];
        let n = norm(c);
        crate::linalg::scale(c, 1.0 / n)
    }

    /// Axis point at the first base pair.
    #[must_use]
    pub fn start(&self) -> Vec3 {
        self.translation
    }

    /// Axis point at the last base pair.
    ///
    /// Uses [`AFORM_RISE_NM`], not the fit's own `rise` — inconsistent for non-default params.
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
/// Returns `(strand_a, strand_b)` with `a[k]` paired to `b[k]`; errors if `n_bp < 1`.
pub fn ideal_duplex(n_bp: usize, p: HelixParams) -> Result<(Vec<Vec3>, Vec<Vec3>)> {
    if n_bp < 1 {
        return Err(Error::Inconsistent(format!("n_bp must be >= 1, got {n_bp}")));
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

/// The three duplex rest lengths of an ideal A-form base-pair step, nm.
///
/// Distances between coarse sites, the footing [`crate::io::elastic_build::Configuration::pos_nm`]
/// yields, so they are rest lengths the stretch term can consume unconverted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DuplexRests {
    /// Base pair `i -> j`, nm.
    pub rung_nm: f64,
    /// Twist-dominant cross-diagonal `i -> j-1`, nm.
    pub diagonal_t_nm: f64,
    /// Bend-sensitive cross-diagonal `i+1 -> j`, nm.
    pub diagonal_b_nm: f64,
}

/// The three duplex rest lengths measured on [`ideal_duplex`] at `p`.
///
/// Derived, not tabulated: change a shape parameter and these follow. Under
/// [`HelixParams::default`] the rung agrees with [`crate::units::KL_TARGET_NM`], which is
/// reached independently as the formed kissing-loop separation; the test
/// `the_derived_rung_agrees_with_the_kissing_loop_target` holds that agreement within
/// 1e-3 nm and prints the measured difference.
///
/// Two base pairs are enough: no duplex rest spans more than one base-pair step.
#[must_use]
pub fn duplex_rests(p: HelixParams) -> DuplexRests {
    let (a, b) = ideal_duplex(2, p).expect("2 bp is in range");
    let d = |u: Vec3, v: Vec3| norm(sub(u, v));
    DuplexRests {
        rung_nm: d(a[0], b[0]),
        // `ideal_duplex` returns partner-aligned strands, so `b[k]` pairs `a[k]`: the
        // partner of `i+1` is `b[1]` and the partner of `i` is `b[0]`.
        diagonal_t_nm: d(a[0], b[1]),
        diagonal_b_nm: d(a[1], b[0]),
    }
}

/// Covalent step along one strand of an ideal A-form duplex, nm.
///
/// Derived from [`ideal_duplex`] like [`duplex_rests`], so a change to the five shape
/// parameters follows through. Under [`HelixParams::default`] it is the length a design
/// tool's own straight duplex draws, which is why a step that departs from it is a
/// statement about the drawing rather than about A-form.
#[must_use]
pub fn strand_step_nm(p: HelixParams) -> f64 {
    let (a, _) = ideal_duplex(2, p).expect("2 bp is in range");
    norm(sub(a[1], a[0]))
}

/// Turning angle at the middle site of three consecutive sites on one strand of an
/// ideal A-form duplex, radians.
///
/// The rest angle a bending triple inside a duplex run takes. Measured on the ideal
/// duplex rather than tabulated: the bend term's angle convention is the turn between
/// successive step vectors, so it is read the same way here.
#[must_use]
pub fn strand_turn_rad(p: HelixParams) -> f64 {
    let (a, _) = ideal_duplex(3, p).expect("3 bp is in range");
    let (u, v) = (sub(a[1], a[0]), sub(a[2], a[1]));
    (crate::geom::dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos()
}

/// Split a segment's base-pair list into the two strands' coordinates.
#[must_use]
pub fn segment_coords(pos: &Positions, seg: &[(usize, usize)]) -> (Vec<Vec3>, Vec<Vec3>) {
    (seg.iter().map(|&(i, _)| pos.row(i)).collect(), seg.iter().map(|&(_, j)| pos.row(j)).collect())
}

/// Fit one segment to an ideal duplex of the same base-pair count.
///
/// Uses a reflection-free Kabsch fit, so a duplex of the wrong handedness reports a small RMSD rather than erroring.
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

/// Fit every segment of at least `min_bp` base pairs.
///
/// Skipped segments mean fits carry their own stack index, not positional alignment with `segments`.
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
/// Defaults to a full helical turn span, since a shorter chord measures the spiral, not the axis; returns `None` if degenerate.
#[must_use]
pub fn axis_direction(midpoints: &[Vec3], a: usize, b: usize) -> Option<Vec3> {
    let hi = b.min(midpoints.len().saturating_sub(1));
    if a >= midpoints.len() || hi <= a {
        return None;
    }
    crate::linalg::normalized(sub(midpoints[hi], midpoints[a]), 1e-9)
}

/// Map canonical coordinates into the design frame.
#[must_use]
pub fn place(fit: &HelixFit, coords: &[Vec3]) -> Vec<Vec3> {
    coords.iter().map(|&c| crate::linalg::add(mat_vec(&fit.rotation, c), fit.translation)).collect()
}

/// Map design-frame coordinates back to canonical.
///
/// Inverse of [`place`]; rotation is proper orthogonal, so inverse is just the transpose.
#[must_use]
pub fn unplace(fit: &HelixFit, coords: &[Vec3]) -> Vec<Vec3> {
    let rt = crate::linalg::transpose(&fit.rotation);
    coords.iter().map(|&c| mat_vec(&rt, sub(c, fit.translation))).collect()
}

#[cfg(test)]
#[path = "../tests/model_helixfit.rs"]
mod tests;
