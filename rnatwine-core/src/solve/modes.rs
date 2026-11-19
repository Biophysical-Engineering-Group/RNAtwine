//! The **lowest normal modes** of a relaxed structure, its negative-curvature check and its
//! per-nucleotide **thermal spread**.
//!
//! - [`lowest_modes`]: the lowest eigenpairs of the Hessian by shift-invert Lanczos with full
//!   reorthogonalisation. The shift `sigma` is placed below the lowest eigenvalue by the
//!   inertia of `H - sigma I` ([`Ldlt::exact`] counts its negative pivots), so every mode
//!   found is one of the lowest and none is skipped.
//! - [`negative_modes`]: those below [`NEGATIVE_CURVATURE_PN_NM`], the directions a stationary
//!   point can still descend along (a saddle, typically a floppy loop).
//! - [`thermal_spread`]: the harmonic RMSF of each site at 310 K from the positive spectrum,
//!   the six rigid motions and any negative mode removed:
//!   `RMSF_i^2 = kT sum_k |u_k,i|^2 / lambda_k`, the sum over the found modes exactly and over
//!   the rest through `diag((H + rI)^-1)` less the found modes' share. The harmonic estimate
//!   of what a molecular-dynamics run would show about this minimum; along the softest modes of
//!   a long chain it is large, and there the harmonic picture is only a guide. A site carrying
//!   a share of a mode the Hessian does not determine is flagged ([`Spread::undetermined`]).

use crate::geom::Positions;
use crate::solve::hessian::SymCsc;
use crate::solve::sparse_ldlt::{Ldlt, LdltFailure};

/// A mode below this curvature, pN/nm, is a direction of descent ([`negative_modes`]). On LZB13
/// the rigid motions read from -4e-5 to +2e-5 (the coloured Hessian's noise and the terms' few
/// fixed axes) and the loose end nucleotides down to -1.7e-4 at a true minimum; a curvature
/// twenty times the noise is not either.
pub const NEGATIVE_CURVATURE_PN_NM: f64 = -1e-3;

/// A found mode below this curvature that is neither rigid nor negative is left out of the
/// thermal spread, pN/nm: the Hessian does not determine it (a loose nucleotide with no
/// restoring force, at the noise of the rigid motions), and `kT / lambda` would be the noise's.
pub const SPREAD_FLOOR_PN_NM: f64 = 1e-4;

/// A site carrying at least this share of a mode left out of the thermal spread as negative
/// or undetermined is itself undetermined ([`Spread::undetermined`]): its RMSF misses that mode,
/// which on a loose loop is most of its motion.
pub const UNDETERMINED_SHARE: f64 = 0.01;

/// Modes the negative-curvature check finds at each stationary point.
pub const CHECK_MODES: usize = 12;

/// Escapes the negative-curvature check tries at most, one per round.
pub const MAX_ESCAPES: usize = 3;

/// The step of an escape, nm: the largest site displacement along the mode, each sign. Small:
/// the mode is a loose loop's, and on LZB13 a 0.3 nm step raised the energy by 70 pN·nm through
/// its bonded neighbours before the relax brought it back; the relax from a small step follows
/// the negative curvature down on its own.
pub const ESCAPE_STEP_NM: f64 = 0.05;

/// One escape along a negative mode: its curvature, the energy before, the energies relaxed
/// from either sign, and the sign kept (`None`: neither was lower).
#[derive(Debug, Clone, PartialEq)]
pub struct Escape {
    pub lambda: f64,
    pub energy_before: f64,
    pub energy_plus: f64,
    pub energy_minus: f64,
    pub kept: Option<i8>,
}

/// What the negative-curvature check found and did.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CurvatureCheck {
    /// The lowest curvatures at the end, pN/nm, ascending.
    pub lowest: Vec<f64>,
    /// Modes below [`NEGATIVE_CURVATURE_PN_NM`] at the end.
    pub n_negative: usize,
    /// Each escape tried.
    pub escapes: Vec<Escape>,
    /// Gradient evaluations its Hessians spent, and its wall time, s.
    pub n_fev: usize,
    pub wall_s: f64,
    /// Why it did not run, when it did not.
    pub skipped: Option<String>,
}

impl CurvatureCheck {
    /// One line for the log.
    #[must_use]
    pub fn line(&self) -> String {
        if let Some(why) = &self.skipped {
            return format!("negative-curvature check not run: {why}");
        }
        let low: Vec<String> = self.lowest.iter().take(4).map(|l| format!("{l:+.1e}")).collect();
        let esc: Vec<String> = self
            .escapes
            .iter()
            .map(|e| {
                format!(
                    "lambda {:+.2e}: E {:.6} -> {:.6} (+) / {:.6} (-), {}",
                    e.lambda,
                    e.energy_before,
                    e.energy_plus,
                    e.energy_minus,
                    match e.kept {
                        Some(1) => "kept +",
                        Some(_) => "kept -",
                        None => "neither 0.1 kT lower",
                    }
                )
            })
            .collect();
        format!(
            "{} mode(s) below {NEGATIVE_CURVATURE_PN_NM:.0e} pN/nm at the end (lowest {} pN/nm); {}; {} gradient evaluations, {:.1} s",
            self.n_negative,
            low.join(", "),
            if esc.is_empty() { "no escape needed".to_string() } else { format!("escapes: {}", esc.join("; ")) },
            self.n_fev,
            self.wall_s
        )
    }
}

/// Modes the thermal spread finds explicitly ([`thermal_spread`]): the rigid motions, any
/// negative mode and the softest positive ones, where `1 / lambda` and `1 / (lambda + r)` differ.
pub const SPREAD_MODES: usize = 40;

/// The ridge of the thermal spread's factorisation, pN/nm: modes stiffer than the found ones
/// take `1 / (lambda + r)` for `1 / lambda`, within `r / lambda`.
pub const SPREAD_RIDGE: f64 = 1e-4;

/// A found mode is a rigid motion when more than half of it lies in the rigid basis and its
/// curvature is below this, pN/nm: a soft bending mode of a long chain can resemble a rotation
/// of its halves, but it has a curvature of its own.
pub const RIGID_LAMBDA_PN_NM: f64 = 1e-4;

/// kT at 310 K, pN·nm.
pub const KT_PN_NM: f64 = crate::solve::curvature::KT_PN_NM;

/// One eigenpair, the vector of unit length over all coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct Mode {
    pub lambda: f64,
    pub vector: Vec<f64>,
    /// `|H v - lambda v|`.
    pub residual: f64,
}

/// The `k` lowest eigenpairs of `h` (fewer when it is smaller), ascending, by shift-invert
/// Lanczos. Returns them with the shift used.
pub fn lowest_modes(h: &SymCsc, k: usize) -> Result<(Vec<Mode>, f64), LdltFailure> {
    let n = h.dim;
    let k = k.min(n);
    // A shift below every eigenvalue: no negative pivot in H - sigma I.
    let scale = h.diagonal().iter().fold(0.0_f64, |m, d| m.max(d.abs())).max(1.0);
    let mut sigma = -1e-6;
    let factor = loop {
        let mut a = h.clone();
        a.shift_diagonal(-sigma);
        match Ldlt::exact(&a, faer::Par::Seq) {
            Ok(f) if f.n_negative() == 0 => break f,
            _ if -sigma > 10.0 * scale => return Err(LdltFailure::ZeroPivot),
            _ => sigma *= 4.0,
        }
    };
    let m = (3 * k + 30).min(n);
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(m);
    let (mut alpha, mut beta) = (Vec::with_capacity(m), Vec::with_capacity(m));
    let mut v: Vec<f64> =
        (0..n).map(|i| 1.0 + 0.5 * ((i as f64) * 0.618_033_988_7).sin()).collect();
    normalize(&mut v);
    for j in 0..m {
        let mut w = factor.solve(&v);
        let a = dot(&w, &v);
        // Full reorthogonalisation, twice.
        basis.push(v.clone());
        for _ in 0..2 {
            for q in &basis {
                let c = dot(&w, q);
                axpy(&mut w, -c, q);
            }
        }
        alpha.push(a);
        let b = norm(&w);
        if j + 1 == m || b < 1e-14 * a.abs().max(1.0) {
            break;
        }
        beta.push(b);
        w.iter_mut().for_each(|x| *x /= b);
        v = w;
    }
    let t = basis.len();
    let mut tri = vec![vec![0.0; t]; t];
    for i in 0..t {
        tri[i][i] = alpha[i];
        if i + 1 < t {
            tri[i][i + 1] = beta[i];
            tri[i + 1][i] = beta[i];
        }
    }
    let (theta, s) = jacobi_eigen(tri);
    // theta = 1 / (lambda - sigma): the largest are the lowest modes.
    let mut order: Vec<usize> = (0..t).collect();
    order.sort_by(|&a, &b| theta[b].total_cmp(&theta[a]));
    let mut out = Vec::with_capacity(k);
    for &c in order.iter().take(k) {
        let mut y = vec![0.0; n];
        for (i, q) in basis.iter().enumerate() {
            axpy(&mut y, s[i][c], q);
        }
        normalize(&mut y);
        let hy = h.mul(&y);
        let lambda = dot(&y, &hy);
        let mut r = hy;
        axpy(&mut r, -lambda, &y);
        out.push(Mode { lambda, vector: y, residual: norm(&r) });
    }
    out.sort_by(|a, b| a.lambda.total_cmp(&b.lambda));
    Ok((out, sigma))
}

/// The modes of `modes` below [`NEGATIVE_CURVATURE_PN_NM`].
#[must_use]
pub fn negative_modes(modes: &[Mode]) -> Vec<&Mode> {
    modes.iter().filter(|m| m.lambda < NEGATIVE_CURVATURE_PN_NM).collect()
}

/// The six rigid motions of `pos` (three translations, three rotations about the centroid),
/// orthonormal over all coordinates.
#[must_use]
pub fn rigid_basis(pos: &Positions) -> Vec<Vec<f64>> {
    let n = pos.len();
    let c = {
        let mut c = [0.0; 3];
        for p in pos.rows() {
            for k in 0..3 {
                c[k] += p[k] / n as f64;
            }
        }
        c
    };
    let mut out: Vec<Vec<f64>> = Vec::with_capacity(6);
    for k in 0..3 {
        let mut v = vec![0.0; 3 * n];
        for i in 0..n {
            v[3 * i + k] = 1.0;
        }
        out.push(v);
    }
    for k in 0..3 {
        let mut v = vec![0.0; 3 * n];
        for (i, p) in pos.rows().enumerate() {
            let r = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            // e_k x r
            let e = [
                f64::from(u8::from(k == 0)),
                f64::from(u8::from(k == 1)),
                f64::from(u8::from(k == 2)),
            ];
            let x =
                [e[1] * r[2] - e[2] * r[1], e[2] * r[0] - e[0] * r[2], e[0] * r[1] - e[1] * r[0]];
            v[3 * i..3 * i + 3].copy_from_slice(&x);
        }
        out.push(v);
    }
    for i in 0..out.len() {
        for j in 0..i {
            let c = dot(&out[i], &out[j]);
            let q = out[j].clone();
            axpy(&mut out[i], -c, &q);
        }
        normalize(&mut out[i]);
    }
    out
}

/// The share of `v` (unit length) in the span of the orthonormal `basis`.
#[must_use]
pub fn share_in(v: &[f64], basis: &[Vec<f64>]) -> f64 {
    basis.iter().map(|b| dot(v, b).powi(2)).sum()
}

/// The thermal spread of one structure.
#[derive(Debug, Clone, PartialEq)]
pub struct Spread {
    /// Per site, nm.
    pub rmsf_nm: Vec<f64>,
    /// The found modes' curvatures, pN/nm, ascending, and how each was taken: `'r'` rigid
    /// (removed), `'-'` negative (removed), `'0'` undetermined, below [`SPREAD_FLOOR_PN_NM`]
    /// (removed), `'+'` positive (kept).
    pub modes: Vec<(f64, char)>,
    /// Per site: it carries at least [`UNDETERMINED_SHARE`] of a negative or undetermined mode.
    pub undetermined: Vec<bool>,
}

/// The harmonic RMSF of each site of `pos` under the Hessian `h` (all sites free) at 310 K
/// ([`KT_PN_NM`]): [`SPREAD_MODES`] lowest modes found, the rigid ones (share in the rigid
/// basis above one half with curvature below [`RIGID_LAMBDA_PN_NM`], or above 0.9 with
/// curvature below ten times that), the negative ones and
/// the undetermined ones (below [`SPREAD_FLOOR_PN_NM`]) removed.
/// How [`thermal_spread`] takes a mode found at a structure whose [`rigid_basis`] is `rigid`:
/// `'r'` rigid (share in the rigid basis above one half with curvature below
/// [`RIGID_LAMBDA_PN_NM`], or above 0.9 with curvature below ten times that), `'-'` negative,
/// `'0'` undetermined (below [`SPREAD_FLOOR_PN_NM`]), `'+'` positive.
#[must_use]
pub fn mode_kind(m: &Mode, rigid: &[Vec<f64>]) -> char {
    let share = share_in(&m.vector, rigid);
    if (share > 0.5 && m.lambda.abs() < RIGID_LAMBDA_PN_NM)
        || (share > 0.9 && m.lambda.abs() < 10.0 * RIGID_LAMBDA_PN_NM)
    {
        'r'
    } else if m.lambda < NEGATIVE_CURVATURE_PN_NM {
        '-'
    } else if m.lambda < SPREAD_FLOOR_PN_NM {
        '0'
    } else {
        '+'
    }
}

pub fn thermal_spread(h: &SymCsc, pos: &Positions) -> Result<Spread, LdltFailure> {
    let n3 = h.dim;
    let (modes, _) = lowest_modes(h, SPREAD_MODES)?;
    let rigid = rigid_basis(pos);
    // The ridge keeps H + rI positive definite: above twice the deepest negative curvature.
    let ridge = SPREAD_RIDGE + modes.first().map_or(0.0, |m| (-2.0 * m.lambda).max(0.0));
    let mut a = h.clone();
    a.shift_diagonal(ridge);
    let f = Ldlt::exact(&a, faer::Par::Seq)?;
    // diag((H + rI)^-1), a block of unit vectors at a time.
    let mut diag = vec![0.0; n3];
    const BLOCK: usize = 64;
    let mut rhs = vec![0.0; n3 * BLOCK];
    for start in (0..n3).step_by(BLOCK) {
        let cols = BLOCK.min(n3 - start);
        rhs[..n3 * cols].iter_mut().for_each(|x| *x = 0.0);
        for c in 0..cols {
            rhs[c * n3 + start + c] = 1.0;
        }
        f.solve_many_in_place(&mut rhs[..n3 * cols], cols);
        for c in 0..cols {
            diag[start + c] = rhs[c * n3 + start + c];
        }
    }
    let mut kinds = Vec::with_capacity(modes.len());
    let mut undetermined = vec![false; n3 / 3];
    for m in &modes {
        let kind = mode_kind(m, &rigid);
        let lam_r = m.lambda + ridge;
        for j in 0..n3 {
            let u2 = m.vector[j] * m.vector[j];
            diag[j] -= u2 / lam_r;
            if kind == '+' && m.lambda > 0.0 {
                diag[j] += u2 / m.lambda;
            }
        }
        if kind == '-' || kind == '0' {
            for (i, u) in undetermined.iter_mut().enumerate() {
                let w = m.vector[3 * i].powi(2)
                    + m.vector[3 * i + 1].powi(2)
                    + m.vector[3 * i + 2].powi(2);
                *u |= w >= UNDETERMINED_SHARE;
            }
        }
        kinds.push((m.lambda, kind));
    }
    let rmsf_nm = (0..n3 / 3)
        .map(|i| (KT_PN_NM * (diag[3 * i] + diag[3 * i + 1] + diag[3 * i + 2])).max(0.0).sqrt())
        .collect();
    Ok(Spread { rmsf_nm, modes: kinds, undetermined })
}

/// Eigenvalues and eigenvectors (columns of the second) of a small symmetric matrix, cyclic
/// Jacobi.
#[must_use]
pub fn jacobi_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v: Vec<Vec<f64>> =
        (0..n).map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect()).collect();
    for _sweep in 0..100 {
        let off: f64 = (0..n)
            .flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j)))
            .map(|(i, j)| a[i][j] * a[i][j])
            .sum();
        let total: f64 = (0..n).map(|i| a[i][i] * a[i][i]).sum::<f64>() + off;
        if off <= 1e-30 * total.max(1e-300) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for row in v.iter_mut() {
                    let (vkp, vkq) = (row[p], row[q]);
                    row[p] = c * vkp - s * vkq;
                    row[q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i][i]).collect(), v)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn normalize(a: &mut [f64]) {
    let n = norm(a);
    if n > 0.0 {
        a.iter_mut().for_each(|x| *x /= n);
    }
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi += a * xi;
    }
}

#[cfg(test)]
#[path = "../tests/solve_modes.rs"]
mod tests;
