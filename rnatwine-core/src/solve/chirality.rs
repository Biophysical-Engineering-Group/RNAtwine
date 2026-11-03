//! Kissing-loop handedness, as a harmonic restraint on the signed tetrahedron
//! volume of each base-pair step.
//!
//! Attached only to the solve-time `BendableModel`; never summed into the
//! solved energy. Closed/open is decided by geometry, not an annotation, and
//! a majority sign mismatch against the reference fails construction.
//!
//! Long-form notes: docs/term_reference.md

use crate::error::{Error, Result};
use crate::geom::{dot, sub, Positions, Vec3};
use crate::linalg::cross;

/// Stiffness on the signed step volume, pN/nm^5. Cost scales as `V^2`, so
/// re-check [`ChiralityTerm::flip_energy`] before reusing on a different KL.
pub const K_CHIRALITY: f64 = 550.0;

/// The 4-point index groups, one per base-pair step of a KL.
///
/// `kl` must be the antiparallel pair list (`fwd[0]` with `rev[-1]`); a parallel
/// pairing flips every step's sign silently.
#[must_use]
pub fn step_quads(kl: &[(usize, usize)]) -> Vec<[usize; 4]> {
    if kl.len() < 2 {
        return Vec::new();
    }
    (0..kl.len() - 1).map(|k| [kl[k].0, kl[k].1, kl[k + 1].0, kl[k + 1].1]).collect()
}

/// Signed tetrahedron volume (nm^3, times 6) for each quad.
///
/// The factor of 6 (from `u . (v x w)`) is baked into `K_CHIRALITY`'s calibration; do not "correct" it away.
#[must_use]
pub fn signed_volumes(pos: &Positions, quads: &[[usize; 4]]) -> Vec<f64> {
    quads
        .iter()
        .map(|q| {
            let a = pos.row(q[0]);
            let u = sub(pos.row(q[1]), a);
            let v = sub(pos.row(q[2]), a);
            let w = sub(pos.row(q[3]), a);
            dot(u, cross(v, w))
        })
        .collect()
}

/// Harmonic restraint on the signed volume of each KL base-pair step.
#[derive(Debug, Clone, PartialEq)]
pub struct ChiralityTerm {
    /// The 4-point groups.
    pub quads: Vec<[usize; 4]>,
    /// Reference signed volume per step, from a **formed** loop.
    pub v_ref: Vec<f64>,
    /// Stiffness, pN/nm^5.
    pub k_chi: f64,
    /// Nucleotide count.
    pub n_nt: usize,
}

impl ChiralityTerm {
    /// Build from explicit quads and references.
    pub fn new(quads: Vec<[usize; 4]>, v_ref: Vec<f64>, k_chi: f64, n_nt: usize) -> Result<Self> {
        if quads.len() != v_ref.len() {
            return Err(Error::Inconsistent(format!(
                "quads and v_ref disagree: {} vs {}",
                quads.len(),
                v_ref.len()
            )));
        }
        Ok(Self { quads, v_ref, k_chi, n_nt })
    }

    /// Number of restrained steps.
    #[must_use]
    pub fn n_step(&self) -> usize {
        self.quads.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.quads.is_empty()
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// Gradient is analytic: `dV/db = v x w`, `dV/dc = w x u`, `dV/dd = u x v`, `dV/da = -(sum)`.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.quads.is_empty() {
            return 0.0;
        }
        let mut e = 0.0;
        for (n, q) in self.quads.iter().enumerate() {
            let a = pos.row(q[0]);
            let u = sub(pos.row(q[1]), a);
            let v = sub(pos.row(q[2]), a);
            let w = sub(pos.row(q[3]), a);
            let (vw, wu, uv) = (cross(v, w), cross(w, u), cross(u, v));
            let vol = dot(u, vw);
            let dv = vol - self.v_ref[n];
            e += 0.5 * self.k_chi * dv * dv;
            let f = self.k_chi * dv;
            let add = |g: &mut [f64], i: usize, vec: Vec3, s: f64| {
                g[i * 3] += s * vec[0];
                g[i * 3 + 1] += s * vec[1];
                g[i * 3 + 2] += s * vec[2];
            };
            add(g, q[1], vw, f);
            add(g, q[2], wu, f);
            add(g, q[3], uv, f);
            let sum = [vw[0] + wu[0] + uv[0], vw[1] + wu[1] + uv[1], vw[2] + wu[2] + uv[2]];
            add(g, q[0], sum, -f);
        }
        e
    }

    /// Energy and gradient, allocating the gradient.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// Energy each step would cost if its handedness were reversed.
    ///
    /// Used to calibrate `k_chi` against a thermal-inaccessibility target.
    #[must_use]
    pub fn flip_energy(&self, pos: &Positions) -> Vec<f64> {
        signed_volumes(pos, &self.quads)
            .into_iter()
            .zip(self.v_ref.iter())
            .map(|(v, &r)| {
                let d = -v - r;
                0.5 * self.k_chi * d * d
            })
            .collect()
    }

    /// Build a term covering every KL, open and closed alike, with `v_ref`
    /// taken from a formed loop; `is_open` must be geometry-based (max rung
    /// gap, not mean), never an annotation lookup.
    pub fn for_loops(
        pos: &Positions,
        loops: &[Vec<(usize, usize)>],
        is_open: &[bool],
        reference: Option<(&Positions, &[(usize, usize)])>,
        k_chi: f64,
    ) -> Result<Self> {
        assert_eq!(loops.len(), is_open.len(), "one openness flag per loop");
        let (ref_pos, ref_pairs) = match reference {
            Some((p, k)) => (p, k.to_vec()),
            None => {
                let Some(idx) = (0..loops.len()).find(|&i| !is_open[i]) else {
                    return Err(Error::Inconsistent(
                        "no formed KL to take a chirality reference from; pass \
                         reference_kl and reference_pos from a sibling design"
                            .into(),
                    ));
                };
                (pos, loops[idx].clone())
            }
        };
        let v_src = signed_volumes(ref_pos, &step_quads(&ref_pairs));

        let mut quads = Vec::new();
        let mut vrefs = Vec::new();
        for loop_pairs in loops {
            let q = step_quads(loop_pairs);
            // Truncated to the shorter length; a longer KL is only partly restrained.
            let n = q.len().min(v_src.len());
            if n == 0 {
                continue;
            }
            quads.extend_from_slice(&q[..n]);
            vrefs.extend_from_slice(&v_src[..n]);
        }
        if quads.is_empty() {
            return Self::new(Vec::new(), Vec::new(), k_chi, pos.len());
        }
        let term = Self::new(quads, vrefs, k_chi, pos.len())?;

        // The reference must have the same handedness as what it will restrain.
        let v = signed_volumes(pos, &term.quads);
        let wrong =
            v.iter().zip(term.v_ref.iter()).filter(|(a, b)| a.signum() != b.signum()).count();
        if wrong * 2 > v.len() {
            let mut sorted = v.clone();
            sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            // Diagnostic only, but must stay correct to name the right loop.
            let n = sorted.len();
            let median =
                if n % 2 == 1 { sorted[n / 2] } else { 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]) };
            return Err(Error::Inconsistent(format!(
                "chirality reference has the opposite handedness to {wrong} of {} \
                 steps in the built structure (V_ref={:+.4}, median V={median:+.4}): \
                 the reference KL is not a formed one. Pass reference_kl/reference_pos \
                 from a design whose KL is closed.",
                v.len(),
                term.v_ref[0]
            )));
        }
        Ok(term)
    }
}

impl crate::solve::Term for ChiralityTerm {
    /// Labelled `_bendable_only`, so a term wrongly added to the solved energy
    /// shows up in a per-term breakdown.
    fn name(&self) -> &'static str {
        "chirality_bendable_only"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        out.extend(self.quads.iter().map(|q| q.to_vec()));
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_chirality.rs"]
mod tests;
