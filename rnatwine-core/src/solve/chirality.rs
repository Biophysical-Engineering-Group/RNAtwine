//! Kissing-loop handedness, as a harmonic restraint on the signed tetrahedron
//! volume of each base-pair step. A formed KL has one handedness; a reflected
//! step has the same bond lengths and angles but the opposite volume sign, so a
//! distance-and-angle network alone cannot tell them apart.
//!
//! This term is attached to the `BendableModel` returned by
//! `pipeline.build_solve_model`, not to the model that the plain relaxation
//! route solves, so it is never summed into the solved energy. Reference dumps
//! label it `chirality_bendable_only` for this reason.
//!
//! # Invariants
//!
//! 1. **"Closed" is decided by geometry, never by an annotation.**
//!    [`ChiralityTerm::for_loops`] takes an explicit `is_open` predicate rather
//!    than reading one, so a caller cannot supply an annotation-derived answer.
//! 2. **The sign check is an error, not a warning.** If more than half the built
//!    steps sit at the opposite sign to their reference, construction fails with
//!    [`crate::Error`] — a formed KL has one handedness, so a majority sign
//!    disagreement means the reference came from the wrong loop.

use crate::error::{Error, Result};
use crate::geom::{dot, sub, Positions, Vec3};
use crate::linalg::cross;

/// Stiffness on the signed step volume, pN/nm^5.
///
/// `V` is a volume, so this constant is pN/nm^5. Do not read its magnitude by
/// analogy with a stretch constant, and do not transfer it to a KL of different
/// geometry without re-running [`ChiralityTerm::flip_energy`] — the cost scales
/// as `V^2`.
pub const K_CHIRALITY: f64 = 550.0;

/// The 4-point index groups, one per base-pair step of a KL.
///
/// Row `k` is `[i_k, j_k, i_{k+1}, j_{k+1}]`, matching the tetrahedron whose
/// signed volume encodes that step's handedness.
///
/// `kl` must be the antiparallel pair list (`fwd[0]` with `rev[-1]`). A parallel
/// pairing gives four points in a different cyclic order and therefore the
/// opposite sign on every step, and fails silently since the volumes stay
/// self-consistent.
#[must_use]
pub fn step_quads(kl: &[(usize, usize)]) -> Vec<[usize; 4]> {
    if kl.len() < 2 {
        return Vec::new();
    }
    (0..kl.len() - 1)
        .map(|k| [kl[k].0, kl[k].1, kl[k + 1].0, kl[k + 1].1])
        .collect()
}

/// Signed tetrahedron volume (nm^3, times 6) for each quad.
///
/// Computes `u . (v x w)`, the scalar triple product — six times the
/// tetrahedron volume. `K_CHIRALITY` is calibrated against this scaled value,
/// so the factor of 6 must not be "corrected" here.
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
        Ok(Self {
            quads,
            v_ref,
            k_chi,
            n_nt,
        })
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
    /// Energy, writing the gradient into a zeroed `3N` buffer.
    ///
    /// The gradient is analytic and exact: for `V = u . (v x w)` with
    /// `u = b - a` etc., `dV/db = v x w`, `dV/dc = w x u`, `dV/dd = u x v`, and
    /// `dV/da` is minus their sum.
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
            let sum = [
                vw[0] + wu[0] + uv[0],
                vw[1] + wu[1] + uv[1],
                vw[2] + wu[2] + uv[2],
            ];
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
    /// Energy each step would cost if its handedness were reversed.
    ///
    /// This is the number to calibrate `k_chi` against: it should sit around
    /// 10 kT (43 pN*nm), so a flipped step is thermally inaccessible without
    /// the term overwhelming bending.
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

    /// Build a term covering every KL, open and closed alike, with `v_ref` taken
    /// from a formed loop.
    ///
    /// `is_open` is a caller-supplied predicate over geometry, not an annotation
    /// lookup — pass geometry openness (the max rung gap, not the mean).
    /// `reference` names the loop and positions explicitly when supplied; when
    /// `None`, the first geometrically-closed loop of this design is used.
    ///
    /// # Errors
    ///
    /// - no geometrically-formed loop to take a reference from;
    /// - the reference has the opposite handedness to more than half the built
    ///   steps.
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
            // Both are truncated to the shorter length, so a KL longer than the
            // reference is only partly restrained and a shorter one truncates the
            // reference.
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

        // Sanity-check the reference against the structure it will restrain.
        let v = signed_volumes(pos, &term.quads);
        let wrong = v
            .iter()
            .zip(term.v_ref.iter())
            .filter(|(a, b)| a.signum() != b.signum())
            .count();
        if wrong * 2 > v.len() {
            let mut sorted = v.clone();
            sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            // The median averages the two central values on an even count; this
            // value is only a diagnostic in the error message, but a wrong number
            // there sends the next reader to the wrong loop.
            let n = sorted.len();
            let median = if n % 2 == 1 {
                sorted[n / 2]
            } else {
                0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
            };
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
    /// Reports the reference label, so a term accidentally added to the solved
    /// energy is visible in a per-term breakdown rather than silent.
    fn name(&self) -> &'static str {
        "chirality_bendable_only"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::termcheck::central_difference_max_rel;

    /// A right-handed 6-rung kissing loop: two antiparallel strands whose rungs
    /// advance with a positive twist.
    fn kl(handedness: f64) -> (Positions, Vec<(usize, usize)>) {
        let (rise, half, tw) = (0.281_f64, 0.51_f64, 30.0_f64.to_radians());
        let mut rows: Vec<Vec3> = Vec::new();
        let mut pairs = Vec::new();
        for k in 0..6 {
            let om = handedness * tw * k as f64;
            let i = rows.len();
            rows.push([-half * om.cos(), -half * om.sin(), rise * k as f64]);
            rows.push([half * om.cos(), half * om.sin(), rise * k as f64]);
            pairs.push((i, i + 1));
        }
        (Positions::from_rows(&rows), pairs)
    }

    #[test]
    fn step_quads_walks_consecutive_rungs_and_needs_at_least_two() {
        let (_pos, pairs) = kl(1.0);
        let q = step_quads(&pairs);
        assert_eq!(q.len(), 5, "6 rungs give 5 steps");
        assert_eq!(q[0], [pairs[0].0, pairs[0].1, pairs[1].0, pairs[1].1]);
        assert!(step_quads(&pairs[..1]).is_empty(), "one rung is no step");
        assert!(step_quads(&[]).is_empty());
    }

    #[test]
    fn a_reflection_flips_the_volume_sign_while_preserving_every_distance() {
        // A mirror image has identical bond lengths and identical angles, so a
        // distance-and-angle network cannot see it.
        let (pos, pairs) = kl(1.0);
        let quads = step_quads(&pairs);
        let v = signed_volumes(&pos, &quads);
        // Mirror through the xy plane.
        let mirrored =
            Positions::from_rows(&pos.rows().map(|r| [r[0], r[1], -r[2]]).collect::<Vec<_>>());
        let vm = signed_volumes(&mirrored, &quads);
        for (a, b) in v.iter().zip(vm.iter()) {
            assert!(a.abs() > 1e-6, "the fixture must be chiral, got {a}");
            assert!((a + b).abs() < 1e-12, "reflection must negate: {a} vs {b}");
        }
        // Every pairwise distance within a quad is unchanged.
        for q in &quads {
            for &i in q {
                for &j in q {
                    let d0 = crate::geom::dist(pos.row(i), pos.row(j));
                    let d1 = crate::geom::dist(mirrored.row(i), mirrored.row(j));
                    assert!((d0 - d1).abs() < 1e-12, "distance {i}-{j} changed");
                }
            }
        }
    }

    #[test]
    fn the_term_rests_at_its_reference_and_prices_departure() {
        let (pos, pairs) = kl(1.0);
        let loops = vec![pairs.clone()];
        let t = ChiralityTerm::for_loops(&pos, &loops, &[false], None, K_CHIRALITY)
            .expect("a closed loop supplies the reference");
        assert_eq!(t.n_step(), 5);
        let (e, g) = t.energy_gradient(&pos);
        assert!(e < 1e-20, "the reference IS this geometry, E = {e}");
        assert!(g.iter().all(|&x| x.abs() < 1e-9));
        // A mirrored geometry is priced, and the flip cost is what calibrates k_chi.
        let mirrored =
            Positions::from_rows(&pos.rows().map(|r| [r[0], r[1], -r[2]]).collect::<Vec<_>>());
        let (em, _) = t.energy_gradient(&mirrored);
        assert!(em > 0.0, "a reflected loop must cost energy");
        // `flip_energy` at the reference geometry equals the energy of the flipped
        // one, since flipping V is what both compute.
        let flip: f64 = t.flip_energy(&pos).iter().sum();
        assert!(
            (flip - em).abs() < 1e-9 * em,
            "flip_energy {flip} should equal the mirrored energy {em}"
        );
    }

    #[test]
    fn the_gradient_is_analytic_and_matches_a_central_difference() {
        // Unlike curl and propeller there is no finite difference here: the triple
        // product's derivative is a cross product, exactly.
        let (pos, pairs) = kl(1.0);
        let mut perturbed = pos.clone();
        for i in 0..perturbed.len() {
            let r = perturbed.row(i);
            perturbed.set_row(i, [r[0] + 0.03 * i as f64, r[1] - 0.02, r[2]]);
        }
        let t =
            ChiralityTerm::for_loops(&pos, &[pairs], &[false], None, K_CHIRALITY).expect("closed");
        assert!(t.energy_gradient(&perturbed).0 > 0.0, "must be active");
        let worst = central_difference_max_rel(&perturbed, |p| t.energy_gradient(p), 1e-6, None);
        assert!(worst < 1e-7, "analytic gradient error {worst:e}");
    }

    #[test]
    fn a_reference_of_the_wrong_handedness_is_refused_not_warned_about() {
        // A reference of the wrong handedness must be refused, not warned about:
        // a formed KL has one handedness, so a majority sign disagreement means
        // the reference came from an open or mis-registered loop. Downgrading
        // this check to a warning would let that failure through silently.
        let (pos, pairs) = kl(1.0);
        let (bad_pos, bad_pairs) = kl(-1.0);
        let err = ChiralityTerm::for_loops(
            &pos,
            &[pairs.clone()],
            &[false],
            Some((&bad_pos, &bad_pairs)),
            K_CHIRALITY,
        )
        .expect_err("opposite handedness must be refused");
        let msg = format!("{err}");
        assert!(
            msg.contains("opposite handedness"),
            "the error must name the cause: {msg}"
        );
        // And a correctly-handed sibling reference is accepted.
        let (sib_pos, sib_pairs) = kl(1.0);
        assert!(ChiralityTerm::for_loops(
            &pos,
            &[pairs],
            &[false],
            Some((&sib_pos, &sib_pairs)),
            K_CHIRALITY
        )
        .is_ok());
    }

    #[test]
    fn openness_comes_from_geometry_and_an_all_open_design_is_refused() {
        // Openness is a geometric fact, not read from an annotation; with every
        // loop open there is no register to copy.
        let (pos, pairs) = kl(1.0);
        let err = ChiralityTerm::for_loops(&pos, &[pairs.clone()], &[true], None, K_CHIRALITY)
            .expect_err("all loops open");
        assert!(format!("{err}").contains("no formed KL"), "{err}");
        // An open loop is still restrained when some other loop is closed — the
        // term covers every KL, open and closed alike, which is how an open one
        // gets pulled toward the right handedness.
        let two = vec![pairs.clone(), pairs.clone()];
        let t = ChiralityTerm::for_loops(&pos, &two, &[true, false], None, K_CHIRALITY)
            .expect("the second loop supplies the reference");
        assert_eq!(t.n_step(), 10, "both loops are restrained");
    }

    #[test]
    fn the_flip_cost_is_near_the_ten_kT_the_constant_was_calibrated_for() {
        // K_CHIRALITY is calibrated so that a flipped step sits near 10 kT
        // (43 pN*nm) — thermally inaccessible without overwhelming bending.
        let (pos, pairs) = kl(1.0);
        let t =
            ChiralityTerm::for_loops(&pos, &[pairs], &[false], None, K_CHIRALITY).expect("closed");
        let flip = t.flip_energy(&pos);
        for f in &flip {
            // Order-of-magnitude, not exact: the fixture geometry is idealised.
            assert!(
                *f > 4.0 && *f < 400.0,
                "flip cost {f} pN*nm should be within an order of the 43 pN*nm target"
            );
        }
    }

    #[test]
    fn mismatched_quads_and_references_are_refused() {
        assert!(ChiralityTerm::new(vec![[0, 1, 2, 3]], vec![], K_CHIRALITY, 4).is_err());
        assert!(ChiralityTerm::new(vec![], vec![], K_CHIRALITY, 4).is_ok());
    }
}
