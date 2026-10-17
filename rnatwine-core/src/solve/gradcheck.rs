//! Finite-difference gradient verification for elastic model terms.
//!
//! `check_gradient` displaces by `scale` before probing so no term sits at
//! rest; `gradient_probe` probes the given geometry with no displacement.
//! Under `curl_frozen_axis` (opt-in), `CurlTerm`'s frozen-axis gradient makes a
//! too-SMALL full-model residual a failure as well as a too-large one ([`Tolerance`]).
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

/// Expected scaled residuals on the full model under `curl_frozen_axis` (opt-in), set by
/// `CurlTerm`'s frozen-axis approximation, as measured on the Python. A too-small residual fails
/// like a too-large one. Otherwise curl's gradient is its energy's own and every term reaches
/// `curl_detached`.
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
/// local RNG; use [`gradient_probe`] for a reproducible probe.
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

/// Relative disagreement above which a per-term probe reports a coordinate
/// ([`term_gradient_probe`]).
pub const TERM_REL_TOL: f64 = 1e-6;

/// Central-difference steps of the sweep at a term's worst coordinate, nm.
pub const TERM_SWEEP_H: [f64; 4] = [1e-4, 1e-5, 1e-6, 1e-7];

/// What the step sweep at a term's worst coordinate says the disagreement is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Disagreement {
    /// The differences agree with each other over the sweep and not with the analytic
    /// gradient: the gradient is not the derivative of the energy.
    GradientMismatch,
    /// The difference grows as `1/h` over the sweep: the energy jumps.
    EnergyJump,
    /// The difference closes on the analytic value as `h` shrinks (truncation error, or a C1
    /// boundary such as a contact's onset): the gradient is the energy's derivative.
    Converges,
    /// None of these: a kink (a C0 branch boundary) or round-off.
    KinkOrNoise,
}

impl Disagreement {
    /// The report's word for it.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::GradientMismatch => "gradient mismatch",
            Self::EnergyJump => "energy jump",
            Self::Converges => "converges",
            Self::KinkOrNoise => "kink or noise",
        }
    }
}

/// One term's central-difference check over a set of coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct TermProbe {
    /// The term, as [`ElasticModel::energy_gradient_full`] itemises it.
    pub term: &'static str,
    /// Its energy at the probed geometry.
    pub energy: f64,
    /// Infinity norm of its analytic gradient there.
    pub grad_inf: f64,
    /// Coordinates probed.
    pub n_probe: usize,
    /// Probed coordinates where the term's analytic gradient or difference is nonzero.
    pub n_touched: usize,
    /// Probed coordinates over the tolerance: `|fd - analytic|` above `rel_tol` times
    /// `max(|fd|, |analytic|)` and above the round-off floor [`TermProbe::noise`].
    pub n_over: usize,
    /// Worst `|fd - analytic| / max(|fd|, |analytic|)` over the coordinates over the
    /// tolerance (0 when none is).
    pub worst_rel: f64,
    /// Flat index of the over-tolerance coordinate with the largest absolute disagreement.
    pub worst: Option<usize>,
    /// The analytic derivative there.
    pub worst_analytic: f64,
    /// The central difference there, at the probe's step.
    pub worst_numeric: f64,
    /// Round-off floor of a central difference of this term at the probe's step:
    /// `16 eps max(|E|, 1) / h`.
    pub noise: f64,
    /// The sweep at the worst coordinate: `(h, difference)` over [`TERM_SWEEP_H`].
    pub sweep: Vec<(f64, f64)>,
    /// What the sweep says; `None` with nothing over the tolerance.
    pub class: Option<Disagreement>,
}

impl TermProbe {
    /// Whether the sweep says the term's gradient is not its energy's derivative or its
    /// energy jumps ([`Disagreement::GradientMismatch`], [`Disagreement::EnergyJump`]).
    #[must_use]
    pub fn inconsistent(&self) -> bool {
        matches!(self.class, Some(Disagreement::GradientMismatch | Disagreement::EnergyJump))
    }
}

/// Classify a disagreement from a step sweep `(h, difference)`, largest step first, each
/// step a decade below the last.
#[must_use]
pub fn classify_sweep(sweep: &[(f64, f64)], analytic: f64) -> Disagreement {
    let fd: Vec<f64> = sweep.iter().map(|&(_, d)| d).collect();
    let off: Vec<f64> = fd.iter().map(|d| (d - analytic).abs()).collect();
    let scale = fd.iter().fold(analytic.abs(), |m, d| m.max(d.abs())).max(f64::MIN_POSITIVE);
    let off_max = off.iter().fold(0.0_f64, |m, &o| m.max(o));
    let spread = fd.iter().fold(f64::NEG_INFINITY, |m, &d| m.max(d))
        - fd.iter().fold(f64::INFINITY, |m, &d| m.min(d));
    // The differences agree with each other far better than with the analytic value.
    if off_max > 1e-6 * scale && spread <= 0.1 * off.iter().fold(f64::INFINITY, |m, &o| m.min(o)) {
        return Disagreement::GradientMismatch;
    }
    // Each decade's disagreement over the one before.
    let ratios: Vec<f64> = off.windows(2).map(|w| w[1] / w[0].max(f64::MIN_POSITIVE)).collect();
    // A jump of size J reads J / (2h): each decade of h multiplies the difference by ten.
    if !ratios.is_empty() && ratios.iter().all(|&r| (5.0..=20.0).contains(&r)) {
        return Disagreement::EnergyJump;
    }
    // Truncation falls as h^2 (or h at a C1 boundary): at least the first two decades shrink.
    if ratios.len() >= 2 && ratios[..2].iter().all(|&r| r <= 0.5) {
        return Disagreement::Converges;
    }
    Disagreement::KinkOrNoise
}

/// Central-difference every term of `model` at `pos` over `coords` (flat indices; every
/// coordinate when empty), each term against its own analytic gradient
/// ([`ElasticModel::itemised_gradients`]); one itemised evaluation per displaced geometry
/// serves every term ([`probe_terms`]).
pub fn term_gradient_probe(
    model: &mut ElasticModel,
    pos: &Positions,
    coords: &[usize],
    eps: f64,
    rel_tol: f64,
) -> Vec<TermProbe> {
    let analytic = model.itemised_gradients(pos);
    let n_terms = analytic.len();
    probe_terms(
        &analytic,
        |p| {
            let e = itemised_energies(model, p);
            debug_assert_eq!(e.len(), n_terms, "the itemisation and the per-term gradients differ");
            e
        },
        pos,
        coords,
        eps,
        rel_tol,
    )
}

/// The per-term probe on any evaluator: `analytic` is each term's `(name, energy, gradient)`
/// at `pos`, and `energies` every term's energy at a geometry, in the same order. A coordinate
/// is reported when its disagreement is above `rel_tol` of the larger value and above the
/// round-off floor; each term's worst one is swept over [`TERM_SWEEP_H`] and classified
/// ([`classify_sweep`]).
pub fn probe_terms(
    analytic: &[(&'static str, f64, Vec<f64>)],
    mut energies: impl FnMut(&Positions) -> Vec<f64>,
    pos: &Positions,
    coords: &[usize],
    eps: f64,
    rel_tol: f64,
) -> Vec<TermProbe> {
    let all: Vec<usize>;
    let coords = if coords.is_empty() {
        all = (0..pos.len() * 3).collect();
        &all
    } else {
        coords
    };
    let mut work = pos.clone();
    let mut differences = |work: &mut Positions, k: usize, h: f64| -> Vec<f64> {
        let orig = work.as_slice()[k];
        work.as_mut_slice()[k] = orig + h;
        let ep = energies(work);
        work.as_mut_slice()[k] = orig - h;
        let em = energies(work);
        work.as_mut_slice()[k] = orig;
        ep.iter().zip(&em).map(|(a, b)| (a - b) / (2.0 * h)).collect()
    };
    let mut out: Vec<TermProbe> = analytic
        .iter()
        .map(|(name, e, g)| TermProbe {
            term: name,
            energy: *e,
            grad_inf: g.iter().fold(0.0_f64, |m, x| m.max(x.abs())),
            n_probe: coords.len(),
            n_touched: 0,
            n_over: 0,
            worst_rel: 0.0,
            worst: None,
            worst_analytic: 0.0,
            worst_numeric: 0.0,
            noise: 16.0 * f64::EPSILON * e.abs().max(1.0) / eps,
            sweep: Vec::new(),
            class: None,
        })
        .collect();
    let mut worst_abs = vec![0.0_f64; out.len()];
    for &k in coords {
        let fd = differences(&mut work, k, eps);
        for (t, p) in out.iter_mut().enumerate() {
            let (num, ana) = (fd[t], analytic[t].2[k]);
            if num == 0.0 && ana == 0.0 {
                continue;
            }
            p.n_touched += 1;
            let err = (num - ana).abs();
            let rel = err / num.abs().max(ana.abs());
            if rel > rel_tol && err > p.noise {
                p.n_over += 1;
                p.worst_rel = p.worst_rel.max(rel);
                if err > worst_abs[t] {
                    worst_abs[t] = err;
                    p.worst = Some(k);
                    p.worst_analytic = ana;
                    p.worst_numeric = num;
                }
            }
        }
    }
    for (t, p) in out.iter_mut().enumerate() {
        let Some(k) = p.worst else { continue };
        p.sweep = TERM_SWEEP_H.iter().map(|&h| (h, differences(&mut work, k, h)[t])).collect();
        p.class = Some(classify_sweep(&p.sweep, p.worst_analytic));
    }
    out
}

/// Every term's energy at `pos`, in [`ElasticModel::itemised_gradients`]' order.
fn itemised_energies(model: &mut ElasticModel, pos: &Positions) -> Vec<f64> {
    model
        .energy_gradient_full(pos, false, true)
        .terms
        .unwrap_or_default()
        .iter()
        .map(|t| t.1)
        .collect()
}

/// `pos` with every coordinate displaced by a Gaussian of standard deviation `scale`, from a
/// seeded generator: the same seed gives the same geometry.
#[must_use]
pub fn perturbed(pos: &Positions, scale: f64, seed: u64) -> Positions {
    let mut p = pos.clone();
    let mut rng = Lcg::new(seed);
    for v in p.as_mut_slice() {
        *v += scale * rng.normal();
    }
    p
}

/// Probe coordinates, deterministically and without replacement.
///
/// Strides the index space by a value coprime with `n` rather than permuting it,
/// so the walk visits every index once before repeating.
#[must_use]
pub fn sample_indices(n: usize, want: usize) -> Vec<usize> {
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
