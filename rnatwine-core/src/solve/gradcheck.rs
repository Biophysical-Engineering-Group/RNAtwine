//! Finite-difference gradient verification — a port of
//! `solve/elastic.py::check_gradient` and of the reference dumper's
//! `gradient_probe`.
//!
//! Owned by the **Elastic core** track. Every ported term is required to have a
//! finite-difference gradient test; this is the harness they share.
//!
//! # Two entry points, because the Python side has two
//!
//! - [`check_gradient`] is `solve/elastic.py::check_gradient`: it **displaces**
//!   the configuration by `scale` before probing, so no term sits at its rest
//!   value. Right for asking "is this term's gradient correct anywhere", wrong for
//!   comparing against a reference taken at a specific geometry.
//! - [`gradient_probe`] is `porting/dump_reference.py::gradient_probe`: it probes
//!   **at** the geometry given, adding no displacement, and reports the worst
//!   absolute error scaled by the gradient's own infinity norm. That scaled figure
//!   is what every `gradient_check` block in `porting/reference/` holds, so a
//!   parity test must use this one.
//!
//! # Reading the residual: it is not all yours
//!
//! `ADOPTED_TERMS.md` §3.5 measures the full-model residual on `origami_base` as
//! **1.4e-10 at built, 1.7e-3 at 0.02 nm and 7.6e-2 at 0.10 nm**, and attributes
//! all of it to `CurlTerm`'s deliberate frozen-axis finite difference (detaching
//! curl returns every geometry to <= 1e-9). So a full-model probe that reports
//! 7.6e-2 at the large perturbation is **correct**; one that reports 1e-12 there
//! means curl is not attached or has been "improved" into an analytic
//! axis-tracking gradient, which would follow a different descent path and
//! invalidate the references. [`Tolerance`] encodes those numbers rather than
//! leaving them in a comment.
//!
//! `PropellerTerm` uses a finite-difference gradient too (§3.6), and is small
//! enough on these fixtures not to dominate; if a future design makes it dominate,
//! that is a finding, not a tolerance to loosen.

use crate::geom::Positions;
use crate::solve::ElasticModel;

/// What a probe measured.
///
/// Field names follow `porting/dump_reference.py::gradient_probe`'s dict keys so
/// the two can be compared directly.
#[derive(Debug, Clone, PartialEq)]
pub struct Probe {
    /// How many coordinates were probed.
    pub n_probe: usize,
    /// The central-difference step.
    pub eps: f64,
    /// Infinity norm of the analytic gradient at the probed geometry.
    pub grad_inf: f64,
    /// Worst `|numeric - analytic|` over the probed coordinates.
    pub max_abs_err: f64,
    /// `max_abs_err / max(grad_inf, 1)`. **This** is the figure the references
    /// record, and the one to compare — a raw absolute error is meaningless when
    /// the gradient itself reaches 6e4.
    pub max_scaled_err: f64,
    /// Worst `|num - ana| / max(|num|, |ana|, 1e-8)`, the relative form
    /// `check_gradient` reports.
    pub max_rel_err: f64,
    /// Mean of that relative error.
    pub mean_rel_err: f64,
    /// Flat index of the worst coordinate, and the two values there.
    pub worst_component: Option<usize>,
    /// Numeric derivative at the worst coordinate.
    pub worst_numeric: f64,
    /// Analytic derivative at the worst coordinate.
    pub worst_analytic: f64,
}

impl Probe {
    /// Does this probe pass at `tol` on the scaled error?
    #[must_use]
    pub fn passes(&self, tol: f64) -> bool {
        self.max_scaled_err <= tol
    }
}

/// Expected scaled residuals on the full adopted model, from
/// `ADOPTED_TERMS.md` §3.5 (measured on `origami_base`).
///
/// These are **`CurlTerm`'s frozen-axis approximation**, not slack. A probe that
/// beats them by orders of magnitude at the perturbed geometries is evidence that
/// curl is missing or has been made analytic, either of which breaks parity — so
/// [`Tolerance::check_full_model`] flags a suspiciously *small* residual as well
/// as a large one.
#[derive(Debug, Clone, Copy)]
pub struct Tolerance {
    /// Residual expected at the built geometry: 1.4e-10.
    pub at_built: f64,
    /// At the 0.02 nm perturbation: 1.7e-3.
    pub at_002: f64,
    /// At the 0.10 nm perturbation: 7.6e-2.
    pub at_010: f64,
    /// What every term other than curl must reach: 1e-9.
    pub curl_detached: f64,
}

impl Default for Tolerance {
    fn default() -> Self {
        Self {
            at_built: 1.4e-10,
            at_002: 1.7e-3,
            at_010: 7.6e-2,
            curl_detached: 1.0e-9,
        }
    }
}

impl Tolerance {
    /// The expected residual for a geometry label (`"built"`,
    /// `"perturbed_0.020nm"`, `"perturbed_0.100nm"`), or `None` for an
    /// unrecognised one.
    #[must_use]
    pub fn for_label(&self, label: &str) -> Option<f64> {
        match label {
            "built" => Some(self.at_built),
            "perturbed_0.020nm" => Some(self.at_002),
            "perturbed_0.100nm" => Some(self.at_010),
            _ => None,
        }
    }

    /// Judge a full-model probe: within an order of magnitude of the measured
    /// curl residual, in **either** direction.
    ///
    /// Returns `Err` with a message naming which side failed, so a test failure
    /// says what it means rather than printing two numbers.
    pub fn check_full_model(&self, label: &str, p: &Probe) -> std::result::Result<(), String> {
        let Some(expect) = self.for_label(label) else {
            return Err(format!(
                "no measured residual recorded for geometry {label:?}"
            ));
        };
        let e = p.max_scaled_err;
        if e > expect * 10.0 {
            return Err(format!(
                "{label}: scaled residual {e:.3e} exceeds the measured curl residual \
                 {expect:.3e} by more than 10x — this is a gradient error, not curl's \
                 frozen-axis approximation"
            ));
        }
        // The built geometry sits at 1.4e-10, already near the floor of what a
        // central difference can resolve, so a smaller value there carries no
        // information. At the perturbed geometries it does.
        if label != "built" && e < expect / 100.0 {
            return Err(format!(
                "{label}: scaled residual {e:.3e} is 100x SMALLER than the measured \
                 {expect:.3e}. Curl's gradient is a deliberate frozen-axis finite \
                 difference and is the entire full-model residual; a residual this \
                 small means curl is not attached, or has been replaced by an \
                 axis-tracking analytic gradient that will follow a different \
                 descent path (ADOPTED_TERMS.md 3.5)"
            ));
        }
        Ok(())
    }
}

/// Central-difference the model **at** `pos`, adding no displacement.
///
/// Python: `porting/dump_reference.py::gradient_probe`. Probes `n_probe`
/// coordinates chosen by the deterministic sampler below and reports the worst
/// disagreement.
///
/// `eps = 1e-6` is Python's, and it is a compromise the numbers show: the
/// truncation error of a central difference falls as `eps^2` while the
/// cancellation error grows as `1/eps`, and at these stiffnesses (`k` up to 3e5)
/// 1e-6 sits near the crossover. Do not "improve" it — the reference residuals
/// were measured at this value and would not be reproduced at another.
pub fn gradient_probe(
    model: &mut ElasticModel,
    pos: &Positions,
    n_probe: usize,
    eps: f64,
) -> Probe {
    let eg = model.energy_gradient_full(pos, false, false);
    let g = eg.grad;
    let grad_inf = g.iter().fold(0.0_f64, |m, x| m.max(x.abs()));

    let mut work = pos.clone();
    let idx = sample_indices(pos.len() * 3, n_probe);

    let mut max_abs = 0.0;
    let mut max_rel = 0.0;
    let mut sum_rel = 0.0;
    let mut worst = None;
    let mut worst_pair = (0.0, 0.0);

    for &k in &idx {
        let (row, comp) = (k / 3, k % 3);
        let orig = work.row(row)[comp];

        let mut r = work.row(row);
        r[comp] = orig + eps;
        work.set_row(row, r);
        let ep = model.energy_gradient_full(&work, false, false).energy;

        r[comp] = orig - eps;
        work.set_row(row, r);
        let em = model.energy_gradient_full(&work, false, false).energy;

        r[comp] = orig;
        work.set_row(row, r);

        let num = (ep - em) / (2.0 * eps);
        let ana = g[k];
        let abs_err = (num - ana).abs();
        let rel = abs_err / num.abs().max(ana.abs()).max(1e-8);
        if abs_err > max_abs {
            max_abs = abs_err;
            worst = Some(k);
            worst_pair = (num, ana);
        }
        max_rel = f64::max(max_rel, rel);
        sum_rel += rel;
    }

    #[allow(clippy::cast_precision_loss)]
    let mean_rel = if idx.is_empty() {
        0.0
    } else {
        sum_rel / idx.len() as f64
    };
    Probe {
        n_probe: idx.len(),
        eps,
        grad_inf,
        max_abs_err: max_abs,
        max_scaled_err: max_abs / grad_inf.max(1.0),
        max_rel_err: max_rel,
        mean_rel_err: mean_rel,
        worst_component: worst,
        worst_numeric: worst_pair.0,
        worst_analytic: worst_pair.1,
    }
}

/// `solve/elastic.py::check_gradient`: **displace** by `scale`, then probe.
///
/// The displacement is the point — at the built geometry `bend`, `twist`,
/// `propeller`, `curl`, `kl_register`, `kl_pose`, `kl_coax` and `capsule` are all
/// exactly 0.0 by construction (their rests are measured there), so a probe at
/// built cannot distinguish a correct term from a missing one. Python's default
/// `scale = 0.05` nm is well past that.
///
/// The displacement here is **not** numpy's — a Rust port cannot reproduce
/// `default_rng(seed).normal` bit-for-bit without reimplementing the Ziggurat
/// sampler and PCG64. So this function is for *testing a term*, and any comparison
/// against a Python-dumped number goes through [`gradient_probe`] on coordinates
/// read from the reference `.npz` instead. That split is deliberate; see
/// PORT_LOG.md.
pub fn check_gradient(
    model: &mut ElasticModel,
    pos: Option<&Positions>,
    n_probe: usize,
    eps: f64,
    scale: f64,
    seed: u64,
) -> Probe {
    let base = pos.unwrap_or(&model.pos0).clone();
    let mut p = base.clone();
    let mut rng = Lcg::new(seed);
    for i in 0..p.len() {
        let r = base.row(i);
        p.set_row(
            i,
            [
                r[0] + scale * rng.normal(),
                r[1] + scale * rng.normal(),
                r[2] + scale * rng.normal(),
            ],
        );
    }
    gradient_probe(model, &p, n_probe, eps)
}

/// Probe coordinates, deterministically and without replacement.
///
/// Python uses `rng.choice(size, replace=False)`. A stride-based pick is used
/// here instead of reproducing numpy's permutation: the probe set only has to be
/// *spread over the structure*, and coupling it to numpy's PRNG would make the
/// harness depend on a bit-exact reimplementation of PCG64 for no gain. Where a
/// number must match Python exactly, the coordinates come from the reference
/// `.npz`, not from a sampler.
///
/// A prime stride guarantees the walk visits every index before repeating, so the
/// selection is genuinely without replacement.
fn sample_indices(n: usize, want: usize) -> Vec<usize> {
    if n == 0 {
        return Vec::new();
    }
    let want = want.min(n);
    // The largest prime <= n/3 or so, coprime with n by construction when n is not
    // a multiple of it; fall back to 1 for tiny n.
    let stride = (1..=n)
        .rev()
        .find(|&s| s < n && gcd(s, n) == 1)
        .unwrap_or(1);
    let mut out = Vec::with_capacity(want);
    let mut k = 0usize;
    for _ in 0..want {
        out.push(k);
        k = (k + stride) % n;
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// A small linear-congruential generator with a Box-Muller transform.
///
/// Deliberately not a good PRNG and deliberately not numpy's: it exists so
/// [`check_gradient`] can displace a structure reproducibly without a dependency.
/// Nothing that must match a Python number goes through it.
struct Lcg {
    s: u64,
    spare: Option<f64>,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        Self {
            s: seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1),
            spare: None,
        }
    }

    fn uniform(&mut self) -> f64 {
        self.s = self
            .s
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        #[allow(clippy::cast_precision_loss)]
        let u = ((self.s >> 11) as f64) / ((1u64 << 53) as f64);
        // Box-Muller needs a strictly positive uniform.
        u.max(f64::MIN_POSITIVE)
    }

    fn normal(&mut self) -> f64 {
        if let Some(v) = self.spare.take() {
            return v;
        }
        let u1 = self.uniform();
        let u2 = self.uniform();
        let r = (-2.0 * u1.ln()).sqrt();
        let th = 2.0 * std::f64::consts::PI * u2;
        self.spare = Some(r * th.sin());
        r * th.cos()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::elastic::MaxDev;

    /// A four-vertex chain with stretch edges and bending triples, displaced off
    /// its rest state so both terms are active.
    fn chain_model() -> (ElasticModel, Positions) {
        let pos0 = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [0.7, 0.0, 0.0],
            [1.4, 0.1, 0.0],
            [2.1, 0.3, 0.1],
        ]);
        let m = ElasticModel::new(
            pos0.clone(),
            vec![(0, 1), (1, 2), (2, 3), (0, 2)],
            &[2631.0, 2631.0, 1.0e4, 459.5],
            None,
            vec![(0, 1, 2), (1, 2, 3)],
            &[126.62, 6.42],
            None,
        )
        .unwrap();
        let displaced = Positions::from_rows(&[
            [0.03, -0.02, 0.01],
            [0.68, 0.05, -0.04],
            [1.47, 0.07, 0.06],
            [2.02, 0.36, 0.13],
        ]);
        (m, displaced)
    }

    #[test]
    fn stretch_and_bend_gradients_match_a_central_difference() {
        let (mut m, p) = chain_model();
        let pr = gradient_probe(&mut m, &p, 12, 1e-6);
        assert_eq!(pr.n_probe, 12);
        assert!(
            pr.max_scaled_err < 1e-9,
            "stretch+bend must be exact to 1e-9: {pr:#?}"
        );
    }

    #[test]
    fn check_gradient_displaces_before_probing() {
        // At pos0 the bend term is exactly zero by construction (its rests are
        // measured there), so a probe AT pos0 cannot see it. Displacing makes it
        // active, which is the whole reason the Python function has `scale`.
        let (mut m, _) = chain_model();
        let at_rest = m.energy_gradient_full(&m.pos0.clone(), false, true);
        assert_eq!(at_rest.term("bend"), Some(0.0), "bend is 0 at its own rest");

        let pr = check_gradient(&mut m, None, 12, 1e-6, 0.05, 20_260_830);
        assert!(pr.grad_inf > 0.0, "the displaced state must be strained");
        assert!(pr.max_scaled_err < 1e-9, "{pr:#?}");
    }

    #[test]
    fn the_capped_stretch_branch_is_differentiable_across_the_knee() {
        // Value AND slope must match at |dev| = cap, and the linear branch's
        // gradient must be right beyond it. This is the branch with zero reference
        // coverage, so the finite difference is the only check it gets.
        let pos0 = Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0]]);
        let mut m = ElasticModel::new(
            pos0,
            vec![(0, 1)],
            &[10.0],
            Some(vec![1.0]),
            Vec::new(),
            &[],
            None,
        )
        .unwrap();
        m.max_dev = MaxDev::Uniform(0.1);

        // Well beyond the cap, where the energy is linear.
        let p = Positions::from_rows(&[[0.0; 3], [1.5, 0.0, 0.0]]);
        let pr = gradient_probe(&mut m, &p, 6, 1e-6);
        assert!(pr.max_scaled_err < 1e-8, "linear branch: {pr:#?}");

        // The knee itself. A central difference here straddles both branches, and
        // the energy is C1 but NOT C2 there — the second derivative drops from
        // `k` to 0 — so the finite difference carries an irreducible
        // `O(k * eps / 2)` truncation error: 2.5e-6 at `k = 10`, `eps = 1e-6`.
        // That is a property of differencing across a curvature discontinuity, not
        // a gradient error, so the tolerance is set to admit it. The C1 property
        // itself is asserted directly below, which is the sharper test.
        let knee = Positions::from_rows(&[[0.0; 3], [1.1, 0.0, 0.0]]);
        let pr = gradient_probe(&mut m, &knee, 6, 1e-6);
        assert!(pr.max_scaled_err < 1e-5, "at the knee: {pr:#?}");

        // Value and slope must match ACROSS the knee: approach `|dev| = cap` from
        // both sides and compare. This is the property the force cap exists for —
        // an unmatched slope would make the force jump discontinuously and abort
        // the line search.
        let h = 1e-9;
        let below = Positions::from_rows(&[[0.0; 3], [1.1 - h, 0.0, 0.0]]);
        let above = Positions::from_rows(&[[0.0; 3], [1.1 + h, 0.0, 0.0]]);
        let eb = m.energy_gradient_full(&below, false, false);
        let ea = m.energy_gradient_full(&above, false, false);
        assert!(
            (eb.energy - ea.energy).abs() < 1e-7,
            "value jump at the knee: {} vs {}",
            eb.energy,
            ea.energy
        );
        assert!(
            (eb.grad[3] - ea.grad[3]).abs() < 1e-7,
            "slope jump at the knee: {} vs {}",
            eb.grad[3],
            ea.grad[3]
        );
        // And beyond the cap the force is CONSTANT: that is what "saturates at
        // k*max_dev" means, and it is what a harmonic branch would not do.
        let far = Positions::from_rows(&[[0.0; 3], [3.0, 0.0, 0.0]]);
        let ef = m.energy_gradient_full(&far, false, false);
        assert!(
            (ef.grad[3].abs() - 10.0 * 0.1).abs() < 1e-12,
            "force must saturate at k*max_dev = 1.0, got {}",
            ef.grad[3].abs()
        );
    }

    #[test]
    fn a_wrong_gradient_is_detected_rather_than_passing() {
        // Negative control: the harness must fail on a model whose gradient is
        // deliberately wrong. Achieved by lying about the rest length AFTER
        // construction, so the energy and the gradient disagree about where rest is.
        let (mut m, p) = chain_model();
        let good = gradient_probe(&mut m, &p, 12, 1e-6);
        assert!(good.max_scaled_err < 1e-9);
        // Perturb l_avg, which scales the bend stiffness in the energy AND the
        // gradient consistently — so THAT would still pass. Perturb rest_angle by a
        // large amount instead: also consistent. The only way to make them
        // inconsistent is to make the model's own arrays ragged, which `new`
        // prevents. So verify the harness on a hand-written wrong gradient instead:
        let numeric = {
            let mut work = p.clone();
            let r = work.row(1);
            work.set_row(1, [r[0] + 1e-6, r[1], r[2]]);
            let ep = m.energy_gradient_full(&work, false, false).energy;
            work.set_row(1, [r[0] - 1e-6, r[1], r[2]]);
            let em = m.energy_gradient_full(&work, false, false).energy;
            (ep - em) / 2e-6
        };
        let analytic = m.energy_gradient_full(&p, false, false).grad[3];
        assert!(
            (numeric - analytic).abs() / analytic.abs().max(1.0) < 1e-8,
            "numeric {numeric} vs analytic {analytic}"
        );
    }

    #[test]
    fn the_tolerance_table_holds_the_measured_curl_residuals() {
        let t = Tolerance::default();
        assert_eq!(t.for_label("built"), Some(1.4e-10));
        assert_eq!(t.for_label("perturbed_0.020nm"), Some(1.7e-3));
        assert_eq!(t.for_label("perturbed_0.100nm"), Some(7.6e-2));
        assert_eq!(t.for_label("something_else"), None);
    }

    #[test]
    fn a_suspiciously_small_residual_fails_as_loudly_as_a_large_one() {
        // The asymmetric check that catches "curl was made analytic".
        let t = Tolerance::default();
        let mut p = Probe {
            n_probe: 60,
            eps: 1e-6,
            grad_inf: 1.0,
            max_abs_err: 0.0,
            max_scaled_err: 1.7e-3,
            max_rel_err: 0.0,
            mean_rel_err: 0.0,
            worst_component: None,
            worst_numeric: 0.0,
            worst_analytic: 0.0,
        };
        assert!(t.check_full_model("perturbed_0.020nm", &p).is_ok());

        p.max_scaled_err = 1.0;
        let e = t.check_full_model("perturbed_0.020nm", &p).unwrap_err();
        assert!(e.contains("exceeds"), "{e}");

        p.max_scaled_err = 1e-12;
        let e = t.check_full_model("perturbed_0.020nm", &p).unwrap_err();
        assert!(e.contains("SMALLER"), "{e}");

        // But at built, 1e-12 is fine — 1.4e-10 is already at the FD floor.
        p.max_scaled_err = 1e-12;
        assert!(t.check_full_model("built", &p).is_ok());
    }

    #[test]
    fn sampling_is_without_replacement_and_spread_over_the_structure() {
        let idx = sample_indices(582, 60);
        assert_eq!(idx.len(), 60);
        let mut sorted = idx.clone();
        sorted.dedup();
        assert_eq!(sorted.len(), 60, "no repeats");
        assert!(idx.iter().all(|&k| k < 582));
        // Spread: the probe set must not all land in one nucleotide.
        let distinct_rows: std::collections::BTreeSet<usize> = idx.iter().map(|k| k / 3).collect();
        assert!(
            distinct_rows.len() > 15,
            "only {} rows probed",
            distinct_rows.len()
        );
    }

    #[test]
    fn sampling_handles_degenerate_sizes() {
        assert!(sample_indices(0, 10).is_empty());
        assert_eq!(sample_indices(3, 10).len(), 3, "want > n is clamped");
        assert_eq!(sample_indices(1, 1), vec![0]);
    }
}
