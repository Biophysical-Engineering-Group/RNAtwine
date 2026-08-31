//! Ported from Python `solve/chirality.py`.
//!
//! Owned by the **Structural terms** track.
//!
//! Kissing-loop **handedness**, as a harmonic restraint on the signed tetrahedron
//! volume of each base-pair step. A formed KL has one handedness; a reflected step
//! has the same bond lengths and angles but the opposite volume sign, so a
//! distance-and-angle network alone cannot tell them apart.
//!
//! # NOT IN THE SOLVED ENERGY
//!
//! `pipeline.build_solve_model` attaches this term to the **`BendableModel` it
//! returns**, not to the `case.model` that `pipeline.fold(route="plain")` relaxes.
//! The adopted path therefore never evaluates it. It is ported for completeness and
//! because the KL track's construction machinery needs its geometry, but a port
//! that summed it into the solved energy would diverge from every reference number.
//!
//! The reference dumps label it `chirality_bendable_only` for exactly this reason.
//!
//! # The sign-disagreement note, and how this port handles it
//!
//! The Python source carries a warning that a bad reference silently poisons the
//! term, with a measured case: on the nanopore export the `dE` annotation marks the
//! open, partially-zipped loop `0_1` as though it were closed, and taking the
//! reference from its splayed step gave `V_ref = +0.2106` while all 95 base-pair
//! steps of that design's 19 genuinely formed KLs read `V = -0.197`. The term then
//! fought every correct KL in the structure: 2626 of 2630 pN*nm of chirality energy
//! sat in the **closed** loops, the solve converged after barely moving (RMSD 0.003
//! nm), and no repulsion setting mattered because this term dominated everything.
//!
//! Two consequences are reproduced here, and they are the substance of the
//! "chirality sign decision" this track was asked to record:
//!
//! 1. **"Closed" is decided by GEOMETRY, never by `dE`** — the same domain rule
//!    that governs `RelaxationCase::open_loops`. [`ChiralityTerm::for_loops`] takes
//!    an explicit `is_open` predicate rather than reading any annotation, so the
//!    caller cannot accidentally supply the `dE`-derived answer.
//! 2. **The sign check is an ERROR, not a warning.** If more than half the built
//!    steps sit at the opposite sign to their reference, construction fails with
//!    [`crate::Error`]. A sign disagreement of that kind is the signature of a bad
//!    reference — a formed KL has one handedness, so if most steps read `-V_ref`,
//!    the reference came from the wrong loop. Downgrading it to a warning would
//!    reintroduce the failure the note describes.

use crate::error::{Error, Result};
use crate::geom::{dot, sub, Positions, Vec3};
use crate::linalg::cross;

/// Stiffness on the signed step volume, pN/nm^5.
///
/// **Calibrated, not chosen**: a formed 6-bp KL has `|V| = 0.196 nm^3` per step, so
/// a reflected step is displaced by `2|V| = 0.392 nm^3` and costs `0.5 k (2V)^2`.
/// Setting that to 10 kT (43 pN*nm) — the same thermal-inaccessibility argument used
/// for steric overlap — gives `k = 557`; 550 is the rounded value in use, putting a
/// flip at 9.9 kT against 0.6 kT for bending a stack 1 deg/bp.
///
/// `V` is a **volume**, so this constant is pN/nm^5. Do NOT read its magnitude by
/// analogy with a stretch constant, and do not transfer it to a KL of different
/// geometry without re-running [`ChiralityTerm::flip_energy`] — the cost scales as
/// `V^2`. Python: `K_CHIRALITY`.
pub const K_CHIRALITY: f64 = 550.0;

/// The 4-point index groups, one per base-pair step of a KL.
///
/// Row `k` is `[i_k, j_k, i_{k+1}, j_{k+1}]`, matching the tetrahedron whose signed
/// volume encodes that step's handedness.
///
/// `kl` must be the **antiparallel** pair list (`fwd[0]` with `rev[-1]`), which is
/// what `io::pyfurnace_pk::KissingLoop::pairs` holds. A parallel pairing gives
/// four points in a different cyclic order and therefore the opposite sign on every
/// step — and it fails silently, since the volumes are still self-consistent.
/// Python: `step_quads`.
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
/// Python: `signed_volumes`, which computes `u . (v x w)` — the scalar triple
/// product, i.e. **six times** the tetrahedron volume. The docstring says "volume";
/// the arithmetic says triple product. `K_CHIRALITY` was calibrated against
/// whatever this function returns, so the factor of 6 is absorbed into the constant
/// and must not be "corrected" here.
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
    ///
    /// Python: `ChiralityTerm.__init__`, whose only validation is the length match.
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
    ///
    /// Python: `ChiralityTerm.energy_gradient`. The gradient is analytic and exact:
    /// for `V = u . (v x w)` with `u = b - a` etc., `dV/db = v x w`, `dV/dc = w x u`,
    /// `dV/dd = u x v`, and `dV/da` is minus their sum. No finite difference.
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
            // Python: `np.add.at(g, ia, -f * (vw + wu + uv))`.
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
    ///
    /// Python: `flip_energy`. **This is the number to calibrate `k_chi` against**:
    /// it should sit around 10 kT (43 pN*nm), so a flipped step is thermally
    /// inaccessible without the term overwhelming bending.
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
    /// Python: `ChiralityTerm.for_case`. Differences, both deliberate:
    ///
    /// - `is_open` is a **caller-supplied predicate over geometry**, not an
    ///   annotation lookup. Python calls `loop.open_by_geometry(P)`; this port takes
    ///   the answer as an argument so the type system cannot be handed a `dE`-derived
    ///   openness by mistake. Pass `RelaxationCase::open_loops`-style geometry
    ///   openness — the **max** rung gap, not the mean.
    /// - `reference` names the loop and positions explicitly when a sibling design
    ///   supplies them, mirroring the `reference_kl` / `reference_pos` path that
    ///   `pipeline` uses. When `None`, the first geometrically-closed loop of this
    ///   design is used, measured on `pos`.
    ///
    /// # Errors
    ///
    /// - no geometrically-formed loop to take a reference from (an open KL has no
    ///   defined register to copy, the same reason `kl_template` refuses);
    /// - the reference has the **opposite handedness** to more than half the built
    ///   steps — see the module docs for the measured failure this prevents.
    ///
    /// Both surface as [`Error::Inconsistent`]. Python raises a bare `ValueError`
    /// for each; `error.rs` belongs to the Elastic core track, so rather than add a
    /// variant to another track's file this reuses the closest existing one. If that
    /// track later adds a general `Invalid`, these two should move to it — the
    /// distinction matters, because a wrong-handedness reference is a *caller* error
    /// (wrong sibling design) rather than an internal inconsistency.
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
            // Python truncates BOTH to the shorter length, so a KL longer than the
            // reference is only partly restrained and a shorter one truncates the
            // reference. Reproduced.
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
            // numpy's `np.median` AVERAGES the two central values on an even
            // count; the upper-middle element would diverge there. Only a diagnostic
            // in the error message, but a wrong number in a failure report is what
            // sends the next reader to the wrong loop.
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
    /// Reports the reference dumps' own label, so a term accidentally added to the
    /// solved energy is visible in a per-term breakdown rather than silent.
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
        // The reason this term exists: a mirror image has identical bond lengths
        // and identical angles, so a distance-and-angle network cannot see it.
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
        // Unlike curl and propeller there is NO finite difference here: the triple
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
        // THE measured failure the Python note records: on the nanopore, `dE` marked
        // an open partially-zipped loop as closed, its splayed step gave
        // V_ref = +0.2106 while 95 steps of 19 formed loops read V = -0.197, and the
        // term then fought every correct KL — 2626 of 2630 pN*nm of chirality energy
        // sat in the CLOSED loops.
        //
        // Reproduced here by handing a LEFT-handed reference to a right-handed
        // design. The check must ERROR: downgrading it to a warning is what let the
        // original failure through.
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
        // Domain rule 1: `dE` misreports openness (dE == 0.0 occurs in the wild on 7
        // of the nanopore's 21 loops). This signature takes openness as a geometric
        // fact, and with every loop open there is no register to copy — the same
        // reason `kl_template` refuses.
        let (pos, pairs) = kl(1.0);
        let err = ChiralityTerm::for_loops(&pos, &[pairs.clone()], &[true], None, K_CHIRALITY)
            .expect_err("all loops open");
        assert!(format!("{err}").contains("no formed KL"), "{err}");
        // An OPEN loop is still restrained when some other loop is closed — the term
        // covers every KL, open and closed alike, which is how an open one gets
        // pulled toward the right handedness.
        let two = vec![pairs.clone(), pairs.clone()];
        let t = ChiralityTerm::for_loops(&pos, &two, &[true, false], None, K_CHIRALITY)
            .expect("the second loop supplies the reference");
        assert_eq!(t.n_step(), 10, "both loops are restrained");
    }

    #[test]
    fn the_flip_cost_is_near_the_ten_kT_the_constant_was_calibrated_for() {
        // K_CHIRALITY is calibrated, so the calibration is the test: a flipped step
        // should sit near 10 kT (43 pN*nm) — thermally inaccessible without
        // overwhelming bending.
        let (pos, pairs) = kl(1.0);
        let t =
            ChiralityTerm::for_loops(&pos, &[pairs], &[false], None, K_CHIRALITY).expect("closed");
        let flip = t.flip_energy(&pos);
        for f in &flip {
            // Order-of-magnitude, not exact: the constant was calibrated on a real
            // 6-bp KL geometry (|V| = 0.196), and this fixture is idealised.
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
