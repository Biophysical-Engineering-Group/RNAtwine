//! Helical stacks as rigid bodies: six degrees of freedom each, with compliance
//! concentrated in junctions, crossovers and unpaired loops.
//!
//! [`helix_segments`] is used by the model builder and by seam segmentation.
//! [`RigidModel`], [`build_rigid`] and [`relax_rigid`] are not on the default path.
//!
//! Rigid moves rotate whole stacks: the reduced parameter vector is six numbers
//! per stack plus three per free nucleotide. Pre-aligning per nucleotide instead
//! tears backbones.

use crate::geom::{norm, Positions, Vec3};
use crate::linalg::Mat3;
use crate::solve::elastic::{ElasticModel, RelaxResult};
use crate::solve::lbfgs::{self, Options};
use std::collections::HashMap;

// ─── SO(3) helpers ──────────────────────────────────────────────────────────

/// Skew-symmetric matrix of a 3-vector.
#[must_use]
pub fn skew(v: Vec3) -> Mat3 {
    [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
}

/// The 3x3 identity.
const I3: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

fn mat_add3(a: &Mat3, b: &Mat3, c: &Mat3) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for r in 0..3 {
        for s in 0..3 {
            out[r][s] = a[r][s] + b[r][s] + c[r][s];
        }
    }
    out
}

fn mat_scale(a: &Mat3, s: f64) -> Mat3 {
    let mut out = [[0.0; 3]; 3];
    for r in 0..3 {
        for c in 0..3 {
            out[r][c] = a[r][c] * s;
        }
    }
    out
}

/// Rotation matrix from a rotation vector (Rodrigues).
///
/// Below `|w| = 1e-9` uses the second-order truncation `I + K + K²/2` instead of
/// a normalised quaternion; callers must not swap in the quaternion form.
#[must_use]
pub fn so3_exp(w: Vec3) -> Mat3 {
    let th = norm(w);
    let k = skew(w);
    let kk = crate::linalg::matmul(&k, &k);
    if th < 1e-9 {
        return mat_add3(&I3, &k, &mat_scale(&kk, 0.5));
    }
    mat_add3(
        &I3,
        &mat_scale(&k, th.sin() / th),
        &mat_scale(&kk, (1.0 - th.cos()) / (th * th)),
    )
}

/// Right Jacobian of SO(3) at rotation vector `w`.
#[must_use]
pub fn so3_right_jacobian(w: Vec3) -> Mat3 {
    let th = norm(w);
    let k = skew(w);
    let kk = crate::linalg::matmul(&k, &k);
    if th < 1e-9 {
        return mat_add3(&I3, &mat_scale(&k, -0.5), &mat_scale(&kk, 1.0 / 6.0));
    }
    let th2 = th * th;
    mat_add3(
        &I3,
        &mat_scale(&k, -(1.0 - th.cos()) / th2),
        &mat_scale(&kk, (th - th.sin()) / (th2 * th)),
    )
}

// ─── helix segmentation ─────────────────────────────────────────────────────

/// Group base pairs into stacked helical runs `(i, j), (i+1, j-1), ...`.
///
/// A run of `min_bp` or more consecutive pairs is one rigid stack; shorter runs
/// are dropped.
///
/// The `partner` map is one-directional (`i -> j` only, not symmetric): the
/// run-start test `partner.get(i - 1) == j + 1` asks whether `(i-1, j+1)` is a
/// pair in the list, not whether those two nucleotides are paired. A symmetric
/// map would additionally match pairs recorded in the other orientation and
/// merge runs that must stay separate. Duplicate keys: the last entry wins.
#[must_use]
pub fn helix_segments(pairs: &[(usize, usize)], min_bp: usize) -> Vec<Vec<(usize, usize)>> {
    let mut partner: HashMap<usize, usize> = HashMap::with_capacity(pairs.len());
    for &(i, j) in pairs {
        partner.insert(i, j);
    }
    let mut segs: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut used: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    for &(i, j) in pairs {
        if used.contains(&(i, j)) {
            continue;
        }
        // At i == 0 the key is -1, which no index equals, so the pair is a run
        // start; `checked_sub` must not be replaced by wrapping to usize::MAX.
        if let Some(im1) = i.checked_sub(1) {
            if partner.get(&im1) == Some(&(j + 1)) {
                continue;
            }
        }
        let mut run = vec![(i, j)];
        let (mut a, mut b) = (i, j);
        while let Some(bm1) = b.checked_sub(1) {
            if partner.get(&(a + 1)) != Some(&bm1) {
                break;
            }
            a += 1;
            b = bm1;
            run.push((a, b));
        }
        for &e in &run {
            used.insert(e);
        }
        if run.len() >= min_bp {
            segs.push(run);
        }
    }
    segs
}

// ─── the rigid model ────────────────────────────────────────────────────────

/// An [`ElasticModel`] re-expressed with helical stacks as rigid bodies. Not on the default path.
#[derive(Debug, Clone)]
pub struct RigidModel {
    /// The underlying network.
    pub elastic: ElasticModel,
    /// Nucleotide indices per rigid stack.
    pub bodies: Vec<Vec<usize>>,
    /// Nucleotides that keep three independent coordinates.
    pub free: Vec<usize>,
    /// Reference coordinates the bodies are defined against.
    pub pos0: Positions,
    centroids: Vec<Vec3>,
    local: Vec<Vec<Vec3>>,
}

impl RigidModel {
    /// Build from an elastic model and an explicit body list.
    #[must_use]
    pub fn new(
        elastic: ElasticModel,
        bodies: Vec<Vec<usize>>,
        free: Vec<usize>,
        pos0: Positions,
    ) -> Self {
        let centroids: Vec<Vec3> = bodies
            .iter()
            .map(|b| {
                let rows: Vec<Vec3> = b.iter().map(|&i| pos0.row(i)).collect();
                crate::linalg::mean(&rows)
            })
            .collect();
        let local: Vec<Vec<Vec3>> = bodies
            .iter()
            .enumerate()
            .map(|(k, b)| {
                b.iter()
                    .map(|&i| crate::geom::sub(pos0.row(i), centroids[k]))
                    .collect()
            })
            .collect();
        Self {
            elastic,
            bodies,
            free,
            pos0,
            centroids,
            local,
        }
    }

    /// Number of rigid bodies.
    #[must_use]
    pub fn n_body(&self) -> usize {
        self.bodies.len()
    }

    /// Length of the reduced parameter vector: `6 * n_body + 3 * n_free`.
    #[must_use]
    pub fn n_param(&self) -> usize {
        6 * self.n_body() + 3 * self.free.len()
    }

    /// The zero parameter vector — the built pose.
    #[must_use]
    pub fn zero_params(&self) -> Vec<f64> {
        vec![0.0; self.n_param()]
    }

    /// Assemble full nucleotide coordinates from body and free parameters.
    #[must_use]
    pub fn positions(&self, q: &[f64]) -> Positions {
        let mut pos = self.pos0.clone();
        let nb = self.n_body();
        for (i, b) in self.bodies.iter().enumerate() {
            let w = [q[6 * i], q[6 * i + 1], q[6 * i + 2]];
            let t = [q[6 * i + 3], q[6 * i + 4], q[6 * i + 5]];
            let r = so3_exp(w);
            for (m, &nt) in b.iter().enumerate() {
                // R applied to the row: local @ R.T + centroid + t.
                let u = self.local[i][m];
                let ru = crate::linalg::mat_vec(&r, u);
                pos.set_row(
                    nt,
                    [
                        ru[0] + self.centroids[i][0] + t[0],
                        ru[1] + self.centroids[i][1] + t[1],
                        ru[2] + self.centroids[i][2] + t[2],
                    ],
                );
            }
        }
        for (m, &nt) in self.free.iter().enumerate() {
            let base = 6 * nb + 3 * m;
            let p = self.pos0.row(nt);
            pos.set_row(nt, [p[0] + q[base], p[1] + q[base + 1], p[2] + q[base + 2]]);
        }
        pos
    }

    /// Energy and its gradient with respect to the reduced parameters.
    pub fn energy_gradient(&mut self, q: &[f64]) -> (f64, Vec<f64>) {
        let pos = self.positions(q);
        let (e, f) = self.elastic.energy_gradient(&pos);
        let mut g = vec![0.0; self.n_param()];
        let nb = self.n_body();
        for (i, b) in self.bodies.iter().enumerate() {
            let w = [q[6 * i], q[6 * i + 1], q[6 * i + 2]];
            let r = so3_exp(w);
            let jr = so3_right_jacobian(w);
            let mut fsum = [0.0f64; 3];
            let mut tau = [0.0f64; 3];
            for (m, &nt) in b.iter().enumerate() {
                let fk = [f[3 * nt], f[3 * nt + 1], f[3 * nt + 2]];
                for c in 0..3 {
                    fsum[c] += fk[c];
                }
                // rtf = R^T f_k.
                let rtf = crate::linalg::vec_mat(fk, &r);
                let cr = crate::linalg::cross(self.local[i][m], rtf);
                for c in 0..3 {
                    tau[c] += cr[c];
                }
            }
            g[6 * i + 3..6 * i + 6].copy_from_slice(&fsum);
            // Jr^T tau
            let jrt = crate::linalg::transpose(&jr);
            let rot = crate::linalg::mat_vec(&jrt, tau);
            g[6 * i..6 * i + 3].copy_from_slice(&rot);
        }
        for (m, &nt) in self.free.iter().enumerate() {
            let base = 6 * nb + 3 * m;
            g[base] = f[3 * nt];
            g[base + 1] = f[3 * nt + 1];
            g[base + 2] = f[3 * nt + 2];
        }
        (e, g)
    }
}

/// Wrap an [`ElasticModel`] so every helical stack becomes a rigid body.
///
/// `merge_stacked` fuses helices joined by a coaxial stack (no unpaired
/// nucleotide between them); `groups` merges stacks into domains, with stacks
/// absent from `groups` left as their own body.
#[must_use]
pub fn build_rigid(
    elastic: ElasticModel,
    pairs: &[(usize, usize)],
    pos0: Option<&Positions>,
    min_bp: usize,
    merge_stacked: bool,
    groups: Option<&[Vec<usize>]>,
) -> RigidModel {
    let p0 = pos0.cloned().unwrap_or_else(|| elastic.pos0.clone());
    let segs = helix_segments(pairs, min_bp);
    let mut bodies: Vec<Vec<usize>> = segs
        .iter()
        .map(|s| {
            let set: std::collections::BTreeSet<usize> =
                s.iter().flat_map(|&(a, b)| [a, b]).collect();
            set.into_iter().collect()
        })
        .collect();

    if merge_stacked {
        let mut merged: Vec<Vec<usize>> = Vec::new();
        let mut claimed: std::collections::HashSet<usize> = std::collections::HashSet::new();
        for k in 0..bodies.len() {
            if claimed.contains(&k) {
                continue;
            }
            let mut group: std::collections::BTreeSet<usize> = bodies[k].iter().copied().collect();
            for m in (k + 1)..bodies.len() {
                if claimed.contains(&m) {
                    continue;
                }
                // Coaxial if any two ends are sequence-adjacent.
                let adjacent = group
                    .iter()
                    .flat_map(|&x| bodies[m].iter().map(move |&y| x.abs_diff(y)))
                    .min()
                    == Some(1);
                if adjacent {
                    group.extend(bodies[m].iter().copied());
                    claimed.insert(m);
                }
            }
            merged.push(group.into_iter().collect());
        }
        bodies = merged;
    }

    if let Some(gs) = groups {
        let mut used: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut out: Vec<Vec<usize>> = Vec::new();
        for g in gs {
            let g: Vec<usize> = g.iter().copied().filter(|&k| k < bodies.len()).collect();
            if g.is_empty() {
                continue;
            }
            let idx: std::collections::BTreeSet<usize> =
                g.iter().flat_map(|&k| bodies[k].iter().copied()).collect();
            out.push(idx.into_iter().collect());
            used.extend(g);
        }
        for (k, b) in bodies.iter().enumerate() {
            if !used.contains(&k) {
                out.push(b.clone());
            }
        }
        bodies = out;
    }

    let mut in_body = vec![false; p0.len()];
    for b in &bodies {
        for &i in b {
            in_body[i] = true;
        }
    }
    let free: Vec<usize> = (0..p0.len()).filter(|&i| !in_body[i]).collect();
    RigidModel::new(elastic, bodies, free, p0)
}

/// Minimise the elastic energy over rigid-body and free-nucleotide DOF. Not on
/// the default path.
pub fn relax_rigid(
    model: &mut RigidModel,
    q_init: Option<&[f64]>,
    gtol: f64,
    maxiter: usize,
) -> RelaxResult {
    let q0 = q_init.map_or_else(|| model.zero_params(), <[f64]>::to_vec);
    let e0 = model.energy_gradient(&q0).0;
    let opt = Options {
        gtol,
        ftol: 1.0e-16,
        maxcor: 30,
        maxiter,
        maxfun: maxiter * 2,
        ..Options::default()
    };
    let res = lbfgs::minimize(
        |q: &[f64], g: &mut [f64]| {
            let (e, gg) = model.energy_gradient(q);
            g.copy_from_slice(&gg);
            e
        },
        &q0,
        &opt,
    );
    let (e, g) = model.energy_gradient(&res.x);
    let pos = model.positions(&res.x);
    let grad_inf = g.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let msg = res.exit.message();
    let up = msg.to_uppercase();
    let hit_cap = up.contains("ITERATION") && up.contains("LIMIT");
    // Success is `res.success` here, not `isfinite(E)` as used by
    // `solve.elastic.relax`; the two entry points use different success criteria.
    let ok = res.exit.success();
    RelaxResult {
        ok,
        pos,
        energy: e,
        energy0: e0,
        grad_norm: grad_inf,
        grad_norm0: f64::NAN,
        n_iter: res.n_iter,
        n_fev: res.n_fev,
        message: msg,
        termination: crate::model::Termination::classify(hit_cap, msg, ok, Some(grad_inf)),
        per_vertex_energy: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn helix_segments_groups_a_ladder_and_drops_short_runs() {
        // One 5-bp run and one 2-bp run.
        let pairs: Vec<(usize, usize)> = vec![
            (0, 19),
            (1, 18),
            (2, 17),
            (3, 16),
            (4, 15),
            (30, 41),
            (31, 40),
        ];
        let s3 = helix_segments(&pairs, 3);
        assert_eq!(s3.len(), 1, "the 2-bp run is below the floor");
        assert_eq!(s3[0].len(), 5);
        let s1 = helix_segments(&pairs, 1);
        assert_eq!(s1.len(), 2);
        assert_eq!(s1[1], vec![(30, 41), (31, 40)]);
    }

    #[test]
    fn a_run_start_is_decided_by_the_one_directional_partner_map() {
        // (5, 10) is a run start because (4, 11) is not a key of the pair list,
        // even though nucleotide 4 is paired (recorded as (11, 4), reversed).
        let pairs = vec![(11, 4), (5, 10), (6, 9)];
        let segs = helix_segments(&pairs, 1);
        // (11, 4) starts its own run; (5, 10) starts another and absorbs (6, 9).
        assert_eq!(segs.len(), 2);
        assert_eq!(segs[1], vec![(5, 10), (6, 9)]);
    }

    #[test]
    fn so3_exp_is_a_rotation_and_matches_the_small_angle_truncation() {
        let w = [0.3, -0.2, 0.7];
        let r = so3_exp(w);
        let rt = crate::linalg::transpose(&r);
        let p = crate::linalg::matmul(&r, &rt);
        for i in 0..3 {
            for j in 0..3 {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((p[i][j] - want).abs() < 1e-14, "R R^T not identity");
            }
        }
        assert!((crate::linalg::det(&r) - 1.0).abs() < 1e-14);
        // Below 1e-9, `I + K + KK/2` is not orthogonal to machine precision;
        // this truncation must not be replaced with an orthogonalizing fix.
        let tiny = [1e-12, 0.0, 0.0];
        let rs = so3_exp(tiny);
        assert!((rs[2][1] - 1e-12).abs() < 1e-24);
    }

    #[test]
    fn the_right_jacobian_is_the_identity_at_zero() {
        let j = so3_right_jacobian([0.0, 0.0, 0.0]);
        for i in 0..3 {
            for k in 0..3 {
                let want = if i == k { 1.0 } else { 0.0 };
                assert!((j[i][k] - want).abs() < 1e-15);
            }
        }
    }

    /// A rigid translation must leave the analytic reduced gradient matching a
    /// central finite difference.
    #[test]
    fn the_reduced_gradient_matches_a_finite_difference() {
        let pos = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.6, 0.1, 0.0],
        ]);
        let edges = vec![(0, 1), (1, 2), (2, 3)];
        let m = ElasticModel::new(
            pos.clone(),
            edges,
            &[100.0],
            Some(vec![0.5, 0.5, 0.5]),
            vec![],
            &[0.0],
            None,
        )
        .unwrap();
        // Bodies given directly: nucleotides 0-2 rigid, 3 free.
        let mut rm = RigidModel::new(m, vec![vec![0, 1, 2]], vec![3], pos);
        let q: Vec<f64> = vec![0.02, -0.01, 0.03, 0.01, 0.02, -0.02, 0.01, -0.01, 0.02];
        let (_e, g) = rm.energy_gradient(&q);
        let h = 1e-7;
        for k in 0..rm.n_param() {
            let mut qp = q.clone();
            let mut qm = q.clone();
            qp[k] += h;
            qm[k] -= h;
            let num = (rm.energy_gradient(&qp).0 - rm.energy_gradient(&qm).0) / (2.0 * h);
            let den = num.abs().max(g[k].abs()).max(1e-8);
            assert!(
                (num - g[k]).abs() / den < 1e-5,
                "param {k}: analytic {} vs numeric {num}",
                g[k]
            );
        }
    }
}
