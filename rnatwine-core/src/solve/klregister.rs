//! Kissing-loop pose restraints: whole-unit register and half-to-half pose.
//!
//! Ported from Python `solve/klregister.py`. Owned by the **KL terms** track.
//!
//! # Why there are two terms and not one
//!
//! Six rungs are six independent two-point springs. They constrain *distances* and
//! say nothing about the two halves' relative **orientation**, so a hinged loop can
//! sit closed at one end and 2.4 nm open at the other with nothing objecting.
//! Worse, measured on the nanopore clasp, twisting one half 40 deg out of register
//! **lowers** the rung energy by 7.7 kT — the rung restraint pays for
//! mis-registration.
//!
//! [`KLRegisterTerm`] fixes that at the level of the whole 12-nucleotide unit, with
//! one optimal Kabsch fit against a formed loop's pose. But that single fit is free
//! to absorb a wrong half-to-half pose into its own rigid-body degrees of freedom,
//! so it **under-reports exactly the defect it exists to fix**. Measured on
//! `multilayer_interlinked`, against the true pose error (half A superposed on a
//! formed loop's half A, then half B's deviation):
//!
//! | KL | true pose error | `KLRegisterTerm` reports |
//! |---|---|---|
//! | 0_1 | 0.000 A | 0.003 A |
//! | 21 | 2.667 | **1.225** |
//! | 22 | 2.671 | **1.275** |
//! | 23 | 5.053 | **1.403** |
//!
//! So [`KLPoseTerm`] exists to see the half-to-half error directly. Both are on the
//! adopted path, at `kl_register_scale = 8.0` and `kl_pose_scale = 2.0`.
//!
//! # Rung gap cannot detect either term's failure mode
//!
//! Measured against a closed reference on Origami_base_plus2/plus11, whose single
//! loops start 26.5 and 35.0 A open:
//!
//! | quantity | closed ref | plus2 folded | plus11 folded |
//! |---|---|---|---|
//! | max rung gap | 10.2 A | 10.9 | 11.3 |
//! | rung twist | 125.1 deg | **86.1** | **97.6** |
//! | half-half rotation | 81.4 deg | **55.6** | **59.0** |
//!
//! Every one of those reads "closed" on gap while the bases point away from each
//! other rather than pairing. **Judge these terms on twist and half-half rotation,
//! never on gap.**
//!
//! # Two cheaper fixes that were measured and rejected
//!
//! Both are recorded so they are not retried — see [`KLRegisterTerm::targets`].
//! Averaging two half-anchored Kabsch fits breaks the envelope theorem (analytic
//! gradients came out 31-64% wrong at every loaded nucleotide); weighting the
//! interface nucleotides recovers almost none of the hidden error (1.223 -> 1.554 A
//! of a 2.667 A true error at 10x weight).

use crate::geom::Positions;
use crate::io::pyfurnace_pk::KissingLoop;

/// Base stiffness of the whole-unit register restraint, pN/nm per nucleotide.
///
/// Python: `K_REGISTER`. Sized against the KL attraction it supplements: at 30
/// pN/nm over 12 nucleotides the term carries a comparable total while acting on
/// the *pose* rather than on distances, so it steers without overwhelming the
/// elastic network.
///
/// The adopted `kl_register_scale` is **8.0**, giving `k = 240.0`. That default was
/// raised from 2.0 against a closed-loop reference and is the knee of a monotone,
/// saturating fit.
pub const K_REGISTER: f64 = 30.0;

/// Base stiffness of the half-to-half pose restraint, pN/nm.
///
/// Python: `K_POSE`, defined as `= K_REGISTER`. Must stay the same scale as
/// [`K_REGISTER`] so neither restraint dominates the other. The adopted
/// `kl_pose_scale` is **2.0**, giving `k = 60.0` — the shipped value is 2.0, *not*
/// 8.0.
pub const K_POSE: f64 = K_REGISTER;

/// A loop counts as CLOSED, and is a credible template source, when its worst rung
/// is within this multiple of the target width. Python: `CLOSED_FACTOR`.
///
/// **Judged on the worst rung, not the first** — that is what distinguishes a hinge
/// from a formed loop.
///
/// Derived, no longer independent: this was 1.6 hard-coded here while `io/pdb.py`
/// carried its own 15.0 A — two numbers for one physical question, 1.4 A apart, and
/// loops landing in the gap were skipped by BOTH. It is now that single constant
/// expressed as a factor so the two tests cannot drift again.
pub const CLOSED_FACTOR: f64 = 1.6;

/// Rotation `R` and translation `c` placing template `p` onto target `q`.
///
/// Python: `_kabsch`. The `sign(det)` reflection fix is what makes this a proper
/// rotation: without it the SVD can return an improper orthogonal matrix and the
/// "fit" would mirror the template.
///
/// Returns `(R, c)` with `R` row-major `3x3`, such that a template row `p` maps to
/// `p @ R.T + c`.
#[must_use]
pub fn kabsch(p: &[[f64; 3]], q: &[[f64; 3]]) -> ([[f64; 3]; 3], [f64; 3]) {
    let n = p.len() as f64;
    let mut pc = [0.0; 3];
    let mut qc = [0.0; 3];
    for (a, b) in p.iter().zip(q) {
        for d in 0..3 {
            pc[d] += a[d];
            qc[d] += b[d];
        }
    }
    for d in 0..3 {
        pc[d] /= n;
        qc[d] /= n;
    }

    // H = (P - pc)^T (Q - qc)
    let mut h = [[0.0; 3]; 3];
    for (a, b) in p.iter().zip(q) {
        for i in 0..3 {
            for j in 0..3 {
                h[i][j] += (a[i] - pc[i]) * (b[j] - qc[j]);
            }
        }
    }

    let (u, _s, vt) = svd3(h);
    // Python: d = sign(det(Vt.T @ U.T)); R = Vt.T @ diag(1,1,d) @ U.T
    let vtt = transpose3(vt);
    let ut = transpose3(u);
    let d = det3(matmul3(vtt, ut)).signum();
    let dmat = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, d]];
    let r = matmul3(matmul3(vtt, dmat), ut);

    // c = qc - R @ pc
    let mut c = [0.0; 3];
    for i in 0..3 {
        c[i] = qc[i] - (r[i][0] * pc[0] + r[i][1] * pc[1] + r[i][2] * pc[2]);
    }
    (r, c)
}

/// Apply a Kabsch `(R, c)` to one row: `p @ R.T + c`.
#[inline]
#[must_use]
fn apply_rc(r: &[[f64; 3]; 3], c: &[f64; 3], p: [f64; 3]) -> [f64; 3] {
    [
        r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2] + c[0],
        r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2] + c[1],
        r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2] + c[2],
    ]
}

fn transpose3(m: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = m[j][i];
        }
    }
    o
}

fn matmul3(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    o
}

fn det3(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// A 3x3 SVD `A = U S V^T`, returning `(U, S, V^T)`.
///
/// Replaces `numpy.linalg.svd` for the only shape this port needs. Implemented as
/// a one-sided Jacobi sweep: orthogonalise the columns of `A` by Givens rotations
/// accumulated into `V`, after which the column norms are the singular values and
/// the normalised columns are `U`. Chosen over an eigendecomposition of `A^T A`
/// because squaring halves the working precision on the small singular values,
/// which is exactly where a near-degenerate KL template lives.
///
/// Singular values come back sorted descending with `U`/`V` columns permuted to
/// match, as numpy guarantees. A zero singular value leaves an arbitrary but
/// orthonormal `U` column, filled by completing the basis — a Kabsch fit on
/// coplanar points hits this, and leaving the column as zeros would make `det(U)`
/// zero and the reflection fix meaningless.
#[must_use]
pub fn svd3(a: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [f64; 3], [[f64; 3]; 3]) {
    // Work on columns of `w` (= A V), accumulating V.
    let mut w = a;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    let col = |m: &[[f64; 3]; 3], j: usize| [m[0][j], m[1][j], m[2][j]];
    let dotc = |m: &[[f64; 3]; 3], i: usize, j: usize| {
        m[0][i] * m[0][j] + m[1][i] * m[1][j] + m[2][i] * m[2][j]
    };

    // 30 sweeps is far past convergence for 3x3 (Jacobi is quadratically
    // convergent; 8-10 suffices in practice) and keeps the cost trivially bounded.
    for _ in 0..30 {
        let mut off = 0.0_f64;
        for (i, j) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let alpha = dotc(&w, i, i);
            let beta = dotc(&w, j, j);
            let gamma = dotc(&w, i, j);
            off = off.max(gamma.abs());
            if gamma.abs() < 1e-300 {
                continue;
            }
            // Rotate columns i, j to annihilate gamma.
            let zeta = (beta - alpha) / (2.0 * gamma);
            let t = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = c * t;
            for row in 0..3 {
                let (wi, wj) = (w[row][i], w[row][j]);
                w[row][i] = c * wi - s * wj;
                w[row][j] = s * wi + c * wj;
                let (vi, vj) = (v[row][i], v[row][j]);
                v[row][i] = c * vi - s * vj;
                v[row][j] = s * vi + c * vj;
            }
        }
        if off < 1e-18 {
            break;
        }
    }

    // Column norms are the singular values; sort descending.
    let mut order = [0usize, 1, 2];
    let norms = [
        col(&w, 0).iter().map(|x| x * x).sum::<f64>().sqrt(),
        col(&w, 1).iter().map(|x| x * x).sum::<f64>().sqrt(),
        col(&w, 2).iter().map(|x| x * x).sum::<f64>().sqrt(),
    ];
    order.sort_by(|&i, &j| {
        norms[j]
            .partial_cmp(&norms[i])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut s = [0.0; 3];
    let mut u = [[0.0; 3]; 3];
    let mut vv = [[0.0; 3]; 3];
    for (k, &j) in order.iter().enumerate() {
        s[k] = norms[j];
        for row in 0..3 {
            vv[row][k] = v[row][j];
            u[row][k] = if norms[j] > 1e-150 {
                w[row][j] / norms[j]
            } else {
                0.0
            };
        }
    }
    // Complete any zero U column by Gram-Schmidt against the columns already
    // fixed, so U stays orthonormal and `det(U)` is meaningful.
    //
    // A cross product of the other two columns is NOT enough: a rank-1 input (a
    // Kabsch fit on collinear points) leaves TWO zero columns, and crossing two
    // zero vectors gives zero. Gram-Schmidt against a trial basis handles rank 3,
    // 2, 1 and 0 uniformly. Rank 1 is reachable in practice — three nucleotides on
    // a line — and leaving `det(U) = 0` there would silently disable the
    // reflection fix that stops [`kabsch`] mirroring a template.
    for k in 0..3 {
        if s[k] > 1e-150 {
            continue;
        }
        let fixed: Vec<[f64; 3]> = (0..3)
            .filter(|&j| j != k && s[j] > 1e-150)
            .map(|j| [u[0][j], u[1][j], u[2][j]])
            .chain(
                // columns already completed in an earlier iteration of this loop
                (0..k)
                    .filter(|&j| s[j] <= 1e-150)
                    .map(|j| [u[0][j], u[1][j], u[2][j]]),
            )
            .collect();
        let mut filled = false;
        for trial in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            let mut v = trial;
            for f in &fixed {
                let d = v[0] * f[0] + v[1] * f[1] + v[2] * f[2];
                for i in 0..3 {
                    v[i] -= d * f[i];
                }
            }
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if n > 1e-8 {
                for i in 0..3 {
                    u[i][k] = v[i] / n;
                }
                filled = true;
                break;
            }
        }
        debug_assert!(filled, "three trial axes cannot all lie in a 2-plane");
    }
    (u, s, transpose3(vv))
}

/// Template geometry from a CLOSED loop, plus the loops needing it.
///
/// Python: `register_templates`'s dict. The template is the 12-nucleotide
/// arrangement of a formed loop in this same design, so the pose imposed is the
/// design's own, never an invented ideal.
#[derive(Debug, Clone, PartialEq)]
pub struct RegisterTemplates {
    /// The template, centred (mean subtracted), as `2 * n_bp` rows: half A's
    /// nucleotides then half B's. `None` when no source was available.
    pub template: Option<Vec<[f64; 3]>>,
    /// Index of the source KL in the design, or `-1` for a sibling reference.
    pub source_kl: i64,
    /// Base pairs in the template.
    pub n_bp: usize,
    /// A label when the source was a sibling design. Python: `info["source"]`.
    pub source: Option<String>,
    /// Indices of loops credible as template sources (worst rung within the gate).
    pub closed: Vec<usize>,
    /// Indices of loops that get restrained — **every** loop with >= 4 pairs.
    pub open: Vec<usize>,
}

/// Build the register template and the restrained-loop list.
///
/// Python: `register_templates`.
///
/// **`closed_factor` selects which loops are credible template SOURCES; it must
/// not exclude any loop from restraint.** Every loop with at least 4 pairs is
/// restrained regardless of separation — the pose claim holds at any range, and
/// loops that start far apart are exactly the ones these terms reach.
///
/// `reference_kl` / `reference_pos` supply the source loop from a SIBLING design
/// when this one has no formed loop of its own. Without them a design whose only
/// loop is open got `template = None` and therefore **no pose restraint at all** —
/// precisely the case that needs it most. Since the template is only ever used as
/// a rigid body, coordinates from another design are as valid as coordinates from
/// this one.
#[must_use]
pub fn register_templates(
    pos_built: &Positions,
    kissing_loops: &[KissingLoop],
    target_nm: f64,
    closed_factor: f64,
    reference_kl: Option<&KissingLoop>,
    reference_pos: Option<&Positions>,
) -> RegisterTemplates {
    let mut closed: Vec<(usize, &Vec<(usize, usize)>)> = Vec::new();
    let mut openers: Vec<(usize, &Vec<(usize, usize)>)> = Vec::new();
    for (idx, kl) in kissing_loops.iter().enumerate() {
        if kl.pairs.len() < 4 {
            continue;
        }
        let worst = kl
            .pairs
            .iter()
            .map(|&(a, b)| pos_built.dist(a, b))
            .fold(0.0_f64, f64::max);
        if worst <= closed_factor * target_nm {
            closed.push((idx, &kl.pairs)); // credible template source
        }
        openers.push((idx, &kl.pairs)); // ...and restrained regardless
    }

    let gather = |p: &Positions, kp: &[(usize, usize)]| -> Vec<[f64; 3]> {
        kp.iter()
            .map(|&(a, _)| p.row(a))
            .chain(kp.iter().map(|&(_, b)| p.row(b)))
            .collect()
    };
    let centre = |mut rows: Vec<[f64; 3]>| -> Vec<[f64; 3]> {
        let n = rows.len() as f64;
        let mut m = [0.0; 3];
        for r in &rows {
            for d in 0..3 {
                m[d] += r[d];
            }
        }
        for d in 0..3 {
            m[d] /= n;
        }
        for r in &mut rows {
            for d in 0..3 {
                r[d] -= m[d];
            }
        }
        rows
    };

    if !openers.is_empty() && closed.is_empty() {
        if let (Some(rk), Some(rp)) = (reference_kl, reference_pos) {
            if rk.pairs.len() >= 4 {
                return RegisterTemplates {
                    template: Some(centre(gather(rp, &rk.pairs))),
                    source_kl: -1,
                    n_bp: rk.pairs.len(),
                    source: Some("reference design".to_string()),
                    closed: Vec::new(),
                    open: openers.iter().map(|&(i, _)| i).collect(),
                };
            }
        }
    }
    if closed.is_empty() || openers.is_empty() {
        return RegisterTemplates {
            template: None,
            source_kl: 0,
            n_bp: 0,
            source: None,
            closed: closed.iter().map(|&(i, _)| i).collect(),
            open: openers.iter().map(|&(i, _)| i).collect(),
        };
    }

    // Prefer a closed loop with the same number of rungs as the loops needing
    // help. Python: `max({lengths}, key=count)` over a SET, so on a tie CPython's
    // small-int set iteration order decides — ascending for non-negative ints, so
    // the SMALLEST length wins. Reproduced explicitly.
    let mut counts: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for (_, kp) in &openers {
        *counts.entry(kp.len()).or_insert(0) += 1;
    }
    let mut want = 0usize;
    let mut want_n = 0usize;
    for (&len, &n) in &counts {
        if n > want_n {
            want_n = n;
            want = len;
        }
    }
    let (src_i, src) = closed
        .iter()
        .find(|(_, kp)| kp.len() == want)
        .copied()
        .unwrap_or(closed[0]);

    RegisterTemplates {
        template: Some(centre(gather(pos_built, src))),
        source_kl: src_i as i64,
        n_bp: src.len(),
        source: None,
        closed: closed.iter().map(|&(i, _)| i).collect(),
        open: openers.iter().map(|&(i, _)| i).collect(),
    }
}

/// Pull each loop pair toward the pose of a formed loop, as one rigid unit.
///
/// Python: `KLRegisterTerm`. Adopted `k = K_REGISTER * kl_register_scale`
/// `= 30.0 * 8.0 = 240.0`.
#[derive(Debug, Clone, PartialEq)]
pub struct KLRegisterTerm {
    /// Stiffness after the scale is folded in, pN/nm.
    pub k: f64,
    /// Per site, the 12 nucleotide indices: half A then half B.
    pub groups: Vec<Vec<usize>>,
    /// Per site, the centred template (a copy each, as Python does).
    pub templates: Vec<Vec<[f64; 3]>>,
    /// Per site, which KL of the design it is.
    pub kl_index: Vec<usize>,
    /// The template selection record.
    pub info: RegisterTemplates,
}

impl KLRegisterTerm {
    /// Build the term. Returns a term with zero sites when no template exists —
    /// Python does the same, and `len(term) == 0` is how the pipeline decides not
    /// to attach it.
    #[must_use]
    pub fn new(
        pos_built: &Positions,
        kissing_loops: &[KissingLoop],
        target_nm: f64,
        k: f64,
        scale: f64,
        closed_factor: f64,
        reference_kl: Option<&KissingLoop>,
        reference_pos: Option<&Positions>,
    ) -> Self {
        let info = register_templates(
            pos_built,
            kissing_loops,
            target_nm,
            closed_factor,
            reference_kl,
            reference_pos,
        );
        let mut t = Self {
            k: k * scale,
            groups: Vec::new(),
            templates: Vec::new(),
            kl_index: Vec::new(),
            info,
        };
        let Some(tmpl) = t.info.template.clone() else {
            return t;
        };
        for &idx in &t.info.open {
            let kp = &kissing_loops[idx].pairs;
            if kp.len() != t.info.n_bp {
                continue; // template is not the right size for this loop
            }
            t.groups.push(
                kp.iter()
                    .map(|&(a, _)| a)
                    .chain(kp.iter().map(|&(_, b)| b))
                    .collect(),
            );
            t.templates.push(tmpl.clone());
            t.kl_index.push(idx);
        }
        t
    }

    /// Number of restrained sites. Python: `__len__`.
    #[must_use]
    pub fn len(&self) -> usize {
        self.groups.len()
    }

    /// True when no site is restrained.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    /// Template placed on the current loop by a **single optimal** Kabsch fit.
    ///
    /// Python: `targets`.
    ///
    /// # Do not make this an average of two fits, or anything else non-optimal
    ///
    /// [`Self::energy_gradient`] omits `dtarget/dpos` on **envelope-theorem**
    /// grounds: the fit is optimal, so the derivative through `R` and `c`
    /// vanishes. An average of two half-anchored fits is not an optimum and that
    /// argument fails — checked against finite differences at the eight
    /// largest-gradient restrained nucleotides, an averaged target gave analytic
    /// gradients wrong by 31-64% at every one (24.43 vs 18.05, -33.17 vs -20.21,
    /// 16.26 vs 27.84, ...). REJECTED for that reason.
    ///
    /// Weighting the interface nucleotides keeps the fit optimal and was measured
    /// too: it recovers little of the hidden error (loop 21 residual 1.223 ->
    /// 1.554 A at 10x weight against a true half-to-half error of 2.667 A), so it
    /// is not the lever either. [`KLPoseTerm`] is.
    #[must_use]
    pub fn targets(&self, pos: &Positions, n: usize) -> Vec<[f64; 3]> {
        let x: Vec<[f64; 3]> = self.groups[n].iter().map(|&i| pos.row(i)).collect();
        let (r, c) = kabsch(&self.templates[n], &x);
        self.templates[n]
            .iter()
            .map(|&p| apply_rc(&r, &c, p))
            .collect()
    }

    /// Per-loop pose deviation from the template, **Angstrom**.
    ///
    /// Python: `rmsd_ang`. Note this is the quantity that under-reports a
    /// half-to-half error by more than half; see the module docs.
    #[must_use]
    pub fn rmsd_ang(&self, pos: &Positions) -> Vec<f64> {
        (0..self.len())
            .map(|n| {
                let tgt = self.targets(pos, n);
                let ss: f64 = self.groups[n]
                    .iter()
                    .zip(&tgt)
                    .map(|(&i, t)| {
                        let p = pos.row(i);
                        (0..3).map(|d| (p[d] - t[d]).powi(2)).sum::<f64>()
                    })
                    .sum();
                (ss / self.groups[n].len() as f64).sqrt() * 10.0
            })
            .collect()
    }

    /// Energy and gradient. Python: `energy_gradient`.
    ///
    /// The gradient is the plain harmonic `k * (x - target)`; the derivative
    /// through the optimal `R` and `c` vanishes by the envelope theorem. That is
    /// exact only because the fit is optimal — see [`Self::targets`].
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        let mut e = 0.0;
        for n in 0..self.len() {
            let tgt = self.targets(pos, n);
            for (&i, t) in self.groups[n].iter().zip(&tgt) {
                let p = pos.row(i);
                for d in 0..3 {
                    let dv = p[d] - t[d];
                    e += 0.5 * self.k * dv * dv;
                    // Python uses `np.add.at`, which ACCUMULATES on repeated
                    // indices. A group with a duplicated index would therefore get
                    // its contribution twice; preserved by using `+=`.
                    g[i * 3 + d] += self.k * dv;
                }
            }
        }
        (e, g)
    }
}

/// Restrain the pose BETWEEN a kissing loop's two halves toward the ideal spacing.
///
/// Python: `KLPoseTerm`. Adopted `k = K_POSE * kl_pose_scale = 30.0 * 2.0 = 60.0`,
/// `symmetric = true`.
///
/// # What it restrains
///
/// Each half is a rigid motif already — intra-half distortion is 0.124 A max
/// across all 33 loops on `multilayer_interlinked`, so the halves are locked. What
/// is *not* locked is their relative placement. The ideal relative pose comes from
/// the template (a FORMED loop, so the spacing is the design's own measured ideal,
/// never invented). Loops that start far apart are exactly the ones this reaches;
/// they are excluded from nothing, since the pose claim holds at any separation.
///
/// # Why the symmetric form, and why it restrains DISTANCES
///
/// The original one-sided form restrained half B toward `target_b` and treated half
/// A as a fixed anchor. Measured on Nanopore_bKL_2_2's two open clasps:
///
/// | loop | \|g\| on A | \|g\| on B | A-B separation | target |
/// |---|---|---|---|---|
/// | 0_1 | **0.00** | 302.07 | 3.50 A | 6.43 A |
/// | 0_4 | **0.00** | 370.95 | 4.54 A | 6.43 A |
///
/// Zero force on A means the term cannot pull the two halves TOGETHER — it can only
/// drag B toward wherever the network left A, so B overshoots past the correct
/// separation and the loop settles there. Confirmed a genuine minimum, not an early
/// stop: restarting with `maxiter` 200000 and `gtol` 1e-12 halted at the same 806
/// iterations and the same 3.63 A. The same zero-force-on-A signature appears on
/// Rect_plus11 and multilayer_interlinked, so it is every loop in every design.
///
/// The symmetric form therefore restrains **pairwise cross-half distances** against
/// the template's own closed-loop geometry, not a sum of two Kabsch-anchored fits:
/// the Python source records that summing two anchored fits "leaks between halves
/// and gives wrong gradients". Every entry then has an elementary exact gradient
/// with no Kabsch fit in it at all.
///
/// Target *separation* is the trustworthy channel here and twist is not: closed-loop
/// twist is 117 +- 25 deg, too wide a spread to restrain anything to.
#[derive(Debug, Clone, PartialEq)]
pub struct KLPoseTerm {
    /// Stiffness after the scale is folded in, pN/nm.
    pub k: f64,
    /// Symmetric (both halves feel the restraint) — `true` on the adopted path.
    pub symmetric: bool,
    /// Per site, half A's nucleotide indices.
    pub half_a: Vec<Vec<usize>>,
    /// Per site, half B's.
    pub half_b: Vec<Vec<usize>>,
    /// Per site, the template's half A rows.
    pub t_a: Vec<Vec<[f64; 3]>>,
    /// Per site, the template's half B rows.
    pub t_b: Vec<Vec<[f64; 3]>>,
    /// Per site, the template's cross-half distances, `(n_a, n_b)` row-major.
    ///
    /// These are the rest lengths the symmetric form restrains.
    pub cross_rest: Vec<Vec<f64>>,
    /// Per site, which KL of the design it is.
    pub kl_index: Vec<usize>,
    /// The template selection record.
    pub info: RegisterTemplates,
}

impl KLPoseTerm {
    /// Build the term.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        pos_built: &Positions,
        kissing_loops: &[KissingLoop],
        target_nm: f64,
        k: f64,
        scale: f64,
        closed_factor: f64,
        reference_kl: Option<&KissingLoop>,
        reference_pos: Option<&Positions>,
        symmetric: bool,
    ) -> Self {
        let info = register_templates(
            pos_built,
            kissing_loops,
            target_nm,
            closed_factor,
            reference_kl,
            reference_pos,
        );
        let mut t = Self {
            k: k * scale,
            symmetric,
            half_a: Vec::new(),
            half_b: Vec::new(),
            t_a: Vec::new(),
            t_b: Vec::new(),
            cross_rest: Vec::new(),
            kl_index: Vec::new(),
            info,
        };
        let Some(tmpl) = t.info.template.clone() else {
            return t;
        };
        let h = tmpl.len() / 2;
        if h < 3 {
            return t;
        }
        for &idx in &t.info.open {
            let kp = &kissing_loops[idx].pairs;
            if kp.len() != t.info.n_bp {
                continue;
            }
            t.half_a.push(kp.iter().map(|&(a, _)| a).collect());
            t.half_b.push(kp.iter().map(|&(_, b)| b).collect());
            let ta: Vec<[f64; 3]> = tmpl[..h].to_vec();
            let tb: Vec<[f64; 3]> = tmpl[h..].to_vec();
            let mut cross = Vec::with_capacity(ta.len() * tb.len());
            for a in &ta {
                for b in &tb {
                    cross.push((0..3).map(|d| (b[d] - a[d]).powi(2)).sum::<f64>().sqrt());
                }
            }
            t.t_a.push(ta);
            t.t_b.push(tb);
            t.cross_rest.push(cross);
            t.kl_index.push(idx);
        }
        t
    }

    /// Number of restrained sites.
    #[must_use]
    pub fn len(&self) -> usize {
        self.half_a.len()
    }

    /// True when no site is restrained.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.half_a.is_empty()
    }

    /// Where half B should sit, given where half A currently is.
    ///
    /// Python: `target_b`. Used by [`Self::dev_ang`] and by the one-sided form;
    /// the symmetric energy does not need it.
    #[must_use]
    pub fn target_b(&self, pos: &Positions, n: usize) -> Vec<[f64; 3]> {
        let x: Vec<[f64; 3]> = self.half_a[n].iter().map(|&i| pos.row(i)).collect();
        let (r, c) = kabsch(&self.t_a[n], &x);
        self.t_b[n].iter().map(|&p| apply_rc(&r, &c, p)).collect()
    }

    /// Where half A should sit, given where half B currently is.
    ///
    /// Python: `target_a`. The mirror of [`Self::target_b`] — anchoring on B is
    /// just as optimal a fit, so the envelope theorem applies to it too.
    #[must_use]
    pub fn target_a(&self, pos: &Positions, n: usize) -> Vec<[f64; 3]> {
        let x: Vec<[f64; 3]> = self.half_b[n].iter().map(|&i| pos.row(i)).collect();
        let (r, c) = kabsch(&self.t_b[n], &x);
        self.t_a[n].iter().map(|&p| apply_rc(&r, &c, p)).collect()
    }

    /// Per-loop half-to-half pose deviation, **Angstrom**. Python: `dev_ang`.
    ///
    /// This is the channel that sees the error the whole-unit fit hides: 2.673 /
    /// 2.678 / 5.061 A against the true 2.667 / 2.671 / 5.053.
    #[must_use]
    pub fn dev_ang(&self, pos: &Positions) -> Vec<f64> {
        (0..self.len())
            .map(|n| {
                let tgt = self.target_b(pos, n);
                let ss: f64 = self.half_b[n]
                    .iter()
                    .zip(&tgt)
                    .map(|(&i, t)| {
                        let p = pos.row(i);
                        (0..3).map(|d| (p[d] - t[d]).powi(2)).sum::<f64>()
                    })
                    .sum();
                (ss / self.half_b[n].len() as f64).sqrt() * 10.0
            })
            .collect()
    }

    /// Energy and gradient. Python: `energy_gradient`.
    ///
    /// In the symmetric (adopted) form this is a pairwise cross-half distance
    /// restraint with an elementary exact gradient — no Kabsch fit is involved, so
    /// there is no envelope-theorem argument to get wrong. The `1e-12` added to
    /// each length is Python's guard against a zero-length pair; preserved because
    /// it perturbs the result at the same magnitude Python's does.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        let mut e = 0.0;
        for n in 0..self.len() {
            let (ia, ib) = (&self.half_a[n], &self.half_b[n]);
            if !self.symmetric {
                // One-sided: half A is a fixed anchor. Kept for comparison runs
                // only — see the type docs for why it is not the adopted form.
                let tgt = self.target_b(pos, n);
                for (&i, t) in ib.iter().zip(&tgt) {
                    let p = pos.row(i);
                    for d in 0..3 {
                        let dv = p[d] - t[d];
                        e += 0.5 * self.k * dv * dv;
                        g[i * 3 + d] += self.k * dv;
                    }
                }
                continue;
            }
            let rest = &self.cross_rest[n];
            let nb = ib.len();
            for (p, &i) in ia.iter().enumerate() {
                let a = pos.row(i);
                for (q, &j) in ib.iter().enumerate() {
                    let b = pos.row(j);
                    let dv = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                    let l = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt() + 1e-12;
                    let dev = l - rest[p * nb + q];
                    e += 0.5 * self.k * dev * dev;
                    let w = self.k * dev / l;
                    for d in 0..3 {
                        // dE/dL * dL/dx, summed over the partner index on each side
                        g[j * 3 + d] += w * dv[d];
                        g[i * 3 + d] -= w * dv[d];
                    }
                }
            }
        }
        (e, g)
    }
}

impl crate::solve::Term for KLRegisterTerm {
    fn name(&self) -> &'static str {
        "kl_register"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let (e, g) = KLRegisterTerm::energy_gradient(self, pos);
        grad.copy_from_slice(&g);
        e
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

impl crate::solve::Term for KLPoseTerm {
    fn name(&self) -> &'static str {
        "kl_pose"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let (e, g) = KLPoseTerm::energy_gradient(self, pos);
        grad.copy_from_slice(&g);
        e
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::kissing_loop::max_rel_fd_error;
    use crate::units::KL_TARGET_NM;

    /// Two loops in one synthetic design: loop 0 closed at target, loop 1 open.
    pub(super) fn two_loop_design() -> (Positions, Vec<KissingLoop>) {
        let mut rows: Vec<[f64; 3]> = Vec::new();
        // loop 0 (indices 0..12): closed, staggered so it has real register
        for k in 0..6 {
            let th = 0.35 * k as f64;
            rows.push([
                -0.5 * KL_TARGET_NM * th.cos(),
                -0.5 * KL_TARGET_NM * th.sin(),
                0.51 * k as f64,
            ]);
        }
        for k in 0..6 {
            let th = 0.35 * k as f64;
            rows.push([
                0.5 * KL_TARGET_NM * th.cos(),
                0.5 * KL_TARGET_NM * th.sin(),
                0.51 * k as f64 + 0.30,
            ]);
        }
        // loop 1 (indices 12..24): open, halves 2.5 nm apart
        for k in 0..6 {
            rows.push([10.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([12.5, 0.4, 0.51 * k as f64 + 0.1]);
        }
        let pos = Positions::from_rows(&rows);
        let mut a = KissingLoop::from_ranges("closed", (0, 5), (6, 11), f64::NAN, 1.0);
        a.pairs = (0..6).map(|k| (k, 6 + k)).collect();
        let mut b = KissingLoop::from_ranges("open", (12, 17), (18, 23), f64::NAN, 0.5);
        b.pairs = (0..6).map(|k| (12 + k, 18 + k)).collect();
        (pos, vec![a, b])
    }

    #[test]
    fn svd3_reconstructs_and_is_orthonormal() {
        let a = [[3.0, 1.0, -2.0], [0.5, 2.0, 4.0], [-1.0, 0.25, 1.5]];
        let (u, s, vt) = svd3(a);
        assert!(s[0] >= s[1] && s[1] >= s[2], "descending: {s:?}");
        // U S V^T == A
        let smat = [[s[0], 0.0, 0.0], [0.0, s[1], 0.0], [0.0, 0.0, s[2]]];
        let rec = matmul3(matmul3(u, smat), vt);
        for i in 0..3 {
            for j in 0..3 {
                assert!((rec[i][j] - a[i][j]).abs() < 1e-12, "{i},{j}");
            }
        }
        // orthonormality
        let uu = matmul3(transpose3(u), u);
        let vv = matmul3(vt, transpose3(vt));
        for i in 0..3 {
            for j in 0..3 {
                let want = f64::from(i == j);
                assert!((uu[i][j] - want).abs() < 1e-12);
                assert!((vv[i][j] - want).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn svd3_handles_a_rank_deficient_matrix() {
        // Coplanar points give a rank-2 H, which a Kabsch fit on a flat loop hits.
        // The zero U column must still be completed or det(U) is 0 and the
        // reflection fix is meaningless.
        let a = [[1.0, 2.0, 0.0], [2.0, 4.0, 0.0], [0.5, 1.0, 0.0]];
        let (u, s, _vt) = svd3(a);
        assert!(s[1] < 1e-12 && s[2] < 1e-12, "rank 1: {s:?}");
        assert!((det3(u).abs() - 1.0).abs() < 1e-10, "U stays orthonormal");
    }

    #[test]
    fn kabsch_recovers_a_known_rigid_motion_and_never_reflects() {
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        // 40 deg about z, then a translation
        let (c40, s40) = (40.0_f64.to_radians().cos(), 40.0_f64.to_radians().sin());
        let rot = [[c40, -s40, 0.0], [s40, c40, 0.0], [0.0, 0.0, 1.0]];
        let t = [0.3, -1.2, 4.0];
        let q: Vec<[f64; 3]> = p.iter().map(|&x| apply_rc(&rot, &t, x)).collect();
        let (r, c) = kabsch(&p, &q);
        for (a, b) in p.iter().zip(&q) {
            let got = apply_rc(&r, &c, *a);
            for d in 0..3 {
                assert!((got[d] - b[d]).abs() < 1e-10);
            }
        }
        assert!(
            (det3(r) - 1.0).abs() < 1e-10,
            "proper rotation, not a reflection"
        );

        // A mirrored target must NOT be fitted by a reflection: the sign(det) fix
        // is what forbids it, and dropping it would let the term "satisfy" a
        // mirror-image loop at zero energy.
        let qm: Vec<[f64; 3]> = q.iter().map(|&x| [x[0], x[1], -x[2]]).collect();
        let (rm, _cm) = kabsch(&p, &qm);
        assert!((det3(rm) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn every_loop_is_restrained_but_only_closed_ones_may_be_the_source() {
        let (pos, kls) = two_loop_design();
        let info = register_templates(&pos, &kls, KL_TARGET_NM, CLOSED_FACTOR, None, None);
        assert_eq!(info.closed, vec![0], "only loop 0 is within the gate");
        assert_eq!(info.open, vec![0, 1], "BOTH loops are restrained");
        assert_eq!(info.source_kl, 0);
        assert_eq!(info.n_bp, 6);
        let t = info.template.unwrap();
        assert_eq!(t.len(), 12);
        // centred
        let mut m = [0.0; 3];
        for r in &t {
            for d in 0..3 {
                m[d] += r[d] / 12.0;
            }
        }
        for d in 0..3 {
            assert!(m[d].abs() < 1e-12);
        }
    }

    #[test]
    fn a_sibling_reference_supplies_the_template_when_no_loop_is_closed() {
        // The plus2 / 5HTA / 6HBC_prog case: no formed loop of its own. Without a
        // reference the term is EMPTY, which is the failure this branch exists to
        // prevent — those designs then folded to the right rung DISTANCE and the
        // wrong orientation.
        let (pos, kls) = two_loop_design();
        let open_only = vec![kls[1].clone()];
        let bare = register_templates(&pos, &open_only, KL_TARGET_NM, CLOSED_FACTOR, None, None);
        assert!(bare.template.is_none(), "no source, no restraint");

        let withref = register_templates(
            &pos,
            &open_only,
            KL_TARGET_NM,
            CLOSED_FACTOR,
            Some(&kls[0]),
            Some(&pos),
        );
        assert!(withref.template.is_some());
        assert_eq!(withref.source_kl, -1);
        assert_eq!(withref.source.as_deref(), Some("reference design"));
        assert_eq!(withref.open, vec![0]);
        assert!(withref.closed.is_empty());
    }

    #[test]
    fn register_is_zero_at_the_geometry_its_template_came_from() {
        let (pos, kls) = two_loop_design();
        let t = KLRegisterTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_REGISTER,
            8.0,
            CLOSED_FACTOR,
            None,
            None,
        );
        assert_eq!(t.len(), 2);
        assert!((t.k - 240.0).abs() < 1e-12, "30.0 * 8.0");
        // Site 0 IS the template source, so it sits exactly on its own target.
        let r = t.rmsd_ang(&pos);
        assert!(r[0] < 1e-9, "source loop reads zero: {}", r[0]);
        assert!(r[1] > 1.0, "the open loop does not: {}", r[1]);
    }

    #[test]
    fn register_gradient_matches_finite_differences() {
        let (pos, kls) = two_loop_design();
        let t = KLRegisterTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_REGISTER,
            8.0,
            CLOSED_FACTOR,
            None,
            None,
        );
        let touched: Vec<usize> = t.groups.iter().flatten().copied().collect();
        let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| t.energy_gradient(p));
        assert!(
            worst < 1e-6,
            "envelope-theorem gradient must be exact: {worst:e}"
        );
    }

    #[test]
    fn pose_sees_a_half_to_half_error_the_whole_unit_fit_hides() {
        // The measurement the two terms exist to separate. Build a loop whose two
        // halves are individually rigid and correctly shaped but wrongly PLACED
        // relative to each other, then compare what each term reports.
        let (pos, kls) = two_loop_design();
        let reg = KLRegisterTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_REGISTER,
            8.0,
            CLOSED_FACTOR,
            None,
            None,
        );
        let pose = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            true,
        );
        assert_eq!(pose.len(), 2);
        assert!((pose.k - 60.0).abs() < 1e-12, "30.0 * 2.0");

        // Displace half B of loop 1 rigidly: intra-half geometry untouched, only
        // the half-to-half pose is wrong.
        let mut rows: Vec<[f64; 3]> = pos.rows().collect();
        for i in 18..24 {
            rows[i][1] += 0.25;
        }
        let moved = Positions::from_rows(&rows);
        let d_reg = reg.rmsd_ang(&moved)[1];
        let d_pose = pose.dev_ang(&moved)[1];
        assert!(
            d_pose > d_reg,
            "the whole-unit fit absorbs the pose error into its own rigid-body \
             freedom and under-reports it: register {d_reg:.3} A vs pose {d_pose:.3} A"
        );
    }

    #[test]
    fn the_adopted_symmetric_pose_gradient_matches_finite_differences() {
        let (pos, kls) = two_loop_design();
        let t = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            true,
        );
        let touched: Vec<usize> = t
            .half_a
            .iter()
            .chain(&t.half_b)
            .flatten()
            .copied()
            .collect();
        let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| t.energy_gradient(p));
        assert!(
            worst < 1e-8,
            "pairwise-distance gradient is exact: {worst:e}"
        );
    }

    #[test]
    fn the_one_sided_pose_gradient_is_wrong_on_half_a_not_merely_zero() {
        // A FINDING, reproduced deliberately — see PORT_LOG.md. The Python
        // docstring records that the one-sided form puts ZERO force on half A and
        // reads that as "it cannot pull the halves together". The stronger fact is
        // that the analytic gradient there is not just zero but *wrong*: half A's
        // coordinates enter the energy through the Kabsch fit that produces
        // `target_b`, and that fit is the argmin of the half-A residual, NOT of
        // this term's energy — so the envelope theorem does not apply and
        // `dtarget_b/d(half A)` cannot be dropped.
        //
        // Verified against Python on this exact geometry: analytic 0 against a
        // finite difference of -7.77e8 on the first half-A coordinate, i.e. a
        // minimiser using the one-sided form descends a different function than the
        // one it reports. The symmetric form has no Kabsch fit in its energy at all
        // and is exact to 9.6e-10.
        let (pos, kls) = two_loop_design();
        let one = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            false,
        );
        let touched: Vec<usize> = one.half_a.iter().flatten().copied().collect();
        let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| one.energy_gradient(p));
        assert!(
            worst > 0.5,
            "the one-sided form's half-A gradient must be reproduced as WRONG, \
             not silently corrected: relative FD error {worst:e}"
        );

        // ...and the symmetric form, on the same nucleotides, is exact.
        let sym = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            true,
        );
        let ok = max_rel_fd_error(&pos, &touched, 1e-6, |p| sym.energy_gradient(p));
        assert!(ok < 1e-8, "symmetric form on the same coordinates: {ok:e}");
    }

    #[test]
    fn the_symmetric_pose_energy_matches_python_on_a_synthetic_loop() {
        // Cross-checked against Python on this exact geometry:
        //   rnatwine.solve.klregister.KLPoseTerm(P, kls, KL_TARGET_NM, scale=2.0,
        //       symmetric=True).energy_gradient(P) -> E = 1883.8811668613475
        // Pinned here because it is an independent check on `cross_rest` ordering:
        // a transposed (n_b, n_a) layout gives a different total on an asymmetric
        // loop, and no shape assertion would catch it.
        let (pos, kls) = two_loop_design();
        let t = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            true,
        );
        let (e, _g) = t.energy_gradient(&pos);
        assert!(
            (e - 1883.881_166_861_347_5).abs() < 1e-9,
            "expected Python's 1883.8811668613475, got {e:.13}"
        );
    }

    #[test]
    fn the_one_sided_pose_form_puts_zero_force_on_half_a() {
        // The defect that made the symmetric form the default. Reproduced as a
        // test so a later "simplification" back to the one-sided form is caught:
        // with zero force on A the term cannot pull the halves TOGETHER.
        let (pos, kls) = two_loop_design();
        let one = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            false,
        );
        let (_e, g) = one.energy_gradient(&pos);
        let inf_on = |g: &[f64], idx: &[usize]| -> f64 {
            idx.iter()
                .flat_map(|&i| (0..3).map(move |d| (i, d)))
                .map(|(i, d)| g[i * 3 + d].abs())
                .fold(0.0_f64, f64::max)
        };
        let ga = inf_on(&g, &one.half_a[1]);
        let gb = inf_on(&g, &one.half_b[1]);
        assert!(ga < 1e-14, "one-sided: A is a fixed anchor, |g| = {ga:e}");
        assert!(gb > 1e-3, "...while B carries everything: {gb:e}");

        let sym = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            true,
        );
        let (_e2, g2) = sym.energy_gradient(&pos);
        let ga2 = inf_on(&g2, &sym.half_a[1]);
        assert!(
            ga2 > 1e-3,
            "symmetric: both halves feel it, |g| on A = {ga2:e}"
        );
    }

    #[test]
    fn cross_rest_is_the_templates_own_geometry() {
        let (pos, kls) = two_loop_design();
        let t = KLPoseTerm::new(
            &pos,
            &kls,
            KL_TARGET_NM,
            K_POSE,
            2.0,
            CLOSED_FACTOR,
            None,
            None,
            true,
        );
        assert_eq!(t.cross_rest[0].len(), 36, "6x6 cross-half distances");
        // rest[k][k] is the template's own rung length
        for k in 0..6 {
            let want = pos.dist(kls[0].pairs[k].0, kls[0].pairs[k].1);
            assert!((t.cross_rest[0][k * 6 + k] - want).abs() < 1e-12);
        }
    }
}
