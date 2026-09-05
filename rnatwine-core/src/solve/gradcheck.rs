//! Finite-difference gradient verification for elastic model terms.
//!
//! `check_gradient` displaces by `scale` before probing so no term sits at
//! rest; `gradient_probe` probes the given geometry with no displacement.
//! `CurlTerm`'s frozen-axis gradient makes a too-SMALL full-model residual a
//! failure as well as a too-large one.
//!
//! Long-form notes: docs/numerics.md

use crate::geom::Positions;
use crate::solve::ElasticModel;

/// What a probe measured.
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
    /// `max_abs_err / max(grad_inf, 1)`. Compare probes on this, not on the raw
    /// absolute error: the gradient itself reaches 6e4.
    pub max_scaled_err: f64,
    /// Worst `|num - ana| / max(|num|, |ana|, 1e-8)`.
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

/// Expected scaled residuals on the full adopted model, set by `CurlTerm`'s
/// frozen-axis approximation. A too-small residual fails like a too-large one.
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
        Self { at_built: 1.4e-10, at_002: 1.7e-3, at_010: 7.6e-2, curl_detached: 1.0e-9 }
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

    /// Judge a full-model probe: within an order of magnitude of the expected
    /// curl residual in either direction; `Err` names which side failed.
    pub fn check_full_model(&self, label: &str, p: &Probe) -> std::result::Result<(), String> {
        let Some(expect) = self.for_label(label) else {
            return Err(format!("no measured residual recorded for geometry {label:?}"));
        };
        let e = p.max_scaled_err;
        if e > expect * 10.0 {
            return Err(format!(
                "{label}: scaled residual {e:.3e} exceeds the measured curl residual \
                 {expect:.3e} by more than 10x — this is a gradient error, not curl's \
                 frozen-axis approximation"
            ));
        }
        // "built" is excluded: its residual sits at the FD noise floor, where a
        // smaller value is uninformative.
        if label != "built" && e < expect / 100.0 {
            return Err(format!(
                "{label}: scaled residual {e:.3e} is 100x SMALLER than the measured \
                 {expect:.3e}. Curl's frozen-axis difference IS the full-model residual, \
                 so a residual this small means curl is detached or has an axis-tracking \
                 gradient, which descends a different path (docs/numerics.md)"
            ));
        }
        Ok(())
    }
}

/// Central-difference the model at `pos` over `n_probe` sampled coordinates.
///
/// `eps = 1e-6` balances truncation (`eps^2`) against cancellation (`1/eps`);
/// changing it changes the reported residuals.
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
    let mean_rel = if idx.is_empty() { 0.0 } else { sum_rel / idx.len() as f64 };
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

/// Displace the configuration by `scale`, then probe: most terms are exactly
/// 0.0 at the built geometry, so an undisplaced probe would miss them. Uses a
/// local RNG, not bit-comparable to numpy — use [`gradient_probe`] for that.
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
            [r[0] + scale * rng.normal(), r[1] + scale * rng.normal(), r[2] + scale * rng.normal()],
        );
    }
    gradient_probe(model, &p, n_probe, eps)
}

/// Probe coordinates, deterministically and without replacement.
///
/// Strides the index space by a value coprime with `n` rather than permuting it,
/// so the walk visits every index once before repeating.
fn sample_indices(n: usize, want: usize) -> Vec<usize> {
    if n == 0 {
        return Vec::new();
    }
    let want = want.min(n);
    // Largest stride below `n` that is coprime with it, so the walk has period `n`.
    let stride = (1..=n).rev().find(|&s| s < n && gcd(s, n) == 1).unwrap_or(1);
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
/// Not a high-quality PRNG; used only to displace coordinates reproducibly.
struct Lcg {
    s: u64,
    spare: Option<f64>,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        Self { s: seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1), spare: None }
    }

    fn uniform(&mut self) -> f64 {
        self.s =
            self.s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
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
#[path = "../tests/solve_gradcheck.rs"]
mod tests;
