//! Helical stacks as rigid bodies: six degrees of freedom each, with compliance
//! concentrated in junctions, crossovers and unpaired loops.
//!
//! The reduced parameter vector is six numbers per stack plus three per free
//! nucleotide; the solve minimises the SAME [`ElasticModel`] energy on the design's own
//! rests, so it is a restriction of the full problem, not a second physics.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{norm, Positions, Vec3};
use crate::linalg::Mat3;
use crate::solve::elastic::{ElasticModel, RelaxResult};
use crate::solve::lbfgs::{self, Options};
use std::collections::HashMap;

#[must_use]
pub fn skew(v: Vec3) -> Mat3 {
    [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]]
}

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
/// Below `|w| = 1e-9`, uses `I + K + K²/2` truncation, not quaternion normalization; do not swap in the quaternion form.
#[must_use]
pub fn so3_exp(w: Vec3) -> Mat3 {
    let th = norm(w);
    let k = skew(w);
    let kk = crate::linalg::matmul(&k, &k);
    if th < 1e-9 {
        return mat_add3(&I3, &k, &mat_scale(&kk, 0.5));
    }
    mat_add3(&I3, &mat_scale(&k, th.sin() / th), &mat_scale(&kk, (1.0 - th.cos()) / (th * th)))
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

/// Group base pairs into stacked helical runs `(i, j), (i+1, j-1), ...`.
///
/// A run of `min_bp` or more consecutive pairs is one rigid stack; `partner` must map `i -> j` one-directionally, not symmetrically, or runs merge incorrectly.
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

/// An [`ElasticModel`] re-expressed with helical stacks as rigid bodies.
///
/// Holds its own copy of the network, so the fold's model is never relaxed in reduced
/// coordinates and no rest is recomputed from a reduced iterate.
#[derive(Debug, Clone)]
pub struct RigidModel {
    pub elastic: ElasticModel,
    pub bodies: Vec<Vec<usize>>,
    /// Nucleotides that keep three independent coordinates.
    pub free: Vec<usize>,
    /// Reference coordinates the bodies are defined against.
    pub pos0: Positions,
    centroids: Vec<Vec3>,
    local: Vec<Vec<Vec3>>,
}

impl RigidModel {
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
            .map(|(k, b)| b.iter().map(|&i| crate::geom::sub(pos0.row(i), centroids[k])).collect())
            .collect();
        Self { elastic, bodies, free, pos0, centroids, local }
    }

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
/// `merge_stacked` fuses coaxially stacked helices; `groups` merges stacks into domains, others stay as their own body.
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
                let adjacent =
                    group.iter().flat_map(|&x| bodies[m].iter().map(move |&y| x.abs_diff(y))).min()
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

/// Minimise the elastic energy over rigid-body and free-nucleotide DOF, returning the
/// result and the reduced iterate it stopped at.
///
/// `maxiter` is the whole budget; a spent budget is reported as `iteration_cap`, since
/// the reduced solve is a starting point, never a result. A staged solve warm-starts the
/// next stage from the returned iterate, not just the positions, or the pose is lost.
pub fn relax_rigid_q(
    model: &mut RigidModel,
    q_init: Option<&[f64]>,
    gtol: f64,
    maxiter: usize,
) -> (RelaxResult, Vec<f64>) {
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
    (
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
            // No starting norm is recorded here, so the ratio reads 0 and no stall can be
            // read off it.
            stalled: false,
            per_vertex_energy: None,
        },
        res.x,
    )
}

/// Backbone steps walked out of an unpaired nucleotide when looking for a body.
///
/// A hairpin-loop nucleotide has only unpaired immediate neighbours, so a one-hop test
/// finds no body and leaves it with three coordinates of its own. Twelve hops reaches
/// the stem the loop hangs from.
pub const ATTACH_MAX_HOPS: usize = 12;

/// What [`attach_free_to_bodies`] did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AttachReport {
    pub n_free_before: usize,
    /// Of those, how many now move with a body.
    pub n_attached: usize,
    /// How many were attached only after the tiebreak - one reaches a different body in
    /// each backbone direction, so it bridges two of them.
    pub n_tiebreak: usize,
    /// How many still keep three coordinates: a genuine hinge between two bodies, or out
    /// of reach of any.
    pub n_loose: usize,
    /// Of the nucleotides belonging to a loop that still has to travel, how many are
    /// attached. This is the number the stage depends on: an unattached one absorbs the
    /// cage pull on its own backbone tether instead of turning it into a body torque.
    pub n_travelling_loop_attached: usize,
    pub n_travelling_loop: usize,
}

impl AttachReport {
    #[must_use]
    pub fn line(&self) -> String {
        format!(
            "{} of {} unpaired nt attached to a body ({} by backbone tiebreak), {} left loose; \
             travelling-loop nt attached {}/{}",
            self.n_attached,
            self.n_free_before,
            self.n_tiebreak,
            self.n_loose,
            self.n_travelling_loop_attached,
            self.n_travelling_loop
        )
    }
}

/// Bind unpaired nucleotides to the body their backbone reaches, and return the new
/// body and free lists.
///
/// An attached nucleotide keeps no parameters of its own: it joins its body's index list,
/// so the body's degrees of freedom carry it, turning a pull on a loop into a torque on
/// the stem it hangs from rather than a displacement along the loop's own tether.
///
/// A nucleotide whose two backbone directions reach DIFFERENT bodies is a genuine hinge
/// and stays free, unless it belongs to a loop in `travelling_nt` that must close: then it
/// is assigned to the body fewest backbone steps away, ties breaking to the lowest index.
#[must_use]
pub fn attach_free_to_bodies(
    bodies: &[Vec<usize>],
    free: &[usize],
    edges: &[(usize, usize)],
    edge_class: &[crate::io::elastic_build::EdgeClass],
    travelling_nt: &std::collections::BTreeSet<usize>,
) -> (Vec<Vec<usize>>, Vec<usize>, AttachReport) {
    use crate::io::elastic_build::EdgeClass;
    let mut body_of: HashMap<usize, usize> = HashMap::new();
    for (k, b) in bodies.iter().enumerate() {
        for &i in b {
            body_of.insert(i, k);
        }
    }
    // Backbone adjacency only. A crossover or a rung is not a walk along the chain, and
    // following one would attach a loop to the helix across the junction.
    let mut nbr: HashMap<usize, Vec<usize>> = HashMap::new();
    let n_cls = edges.len().min(edge_class.len());
    for k in 0..n_cls {
        if edge_class[k] != EdgeClass::Backbone {
            continue;
        }
        let (a, b) = edges[k];
        nbr.entry(a).or_default().push(b);
        nbr.entry(b).or_default().push(a);
    }
    // Bodies reachable by walking out of `nt` in each backbone direction, keeping the
    // SHORTEST walk to each.
    let reach = |nt: usize| -> std::collections::BTreeMap<usize, usize> {
        let mut found: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
        for &first in nbr.get(&nt).map(Vec::as_slice).unwrap_or(&[]) {
            let (mut prev, mut cur) = (nt, first);
            for h in 1..=ATTACH_MAX_HOPS {
                if let Some(&d) = body_of.get(&cur) {
                    let e = found.entry(d).or_insert(h);
                    *e = (*e).min(h);
                    break;
                }
                let next: Vec<usize> = nbr
                    .get(&cur)
                    .map(Vec::as_slice)
                    .unwrap_or(&[])
                    .iter()
                    .copied()
                    .filter(|&x| x != prev)
                    .collect();
                if next.len() != 1 {
                    break;
                }
                prev = cur;
                cur = next[0];
            }
        }
        found
    };

    let mut add: Vec<Vec<usize>> = vec![Vec::new(); bodies.len()];
    let mut loose: Vec<usize> = Vec::new();
    let mut rep = AttachReport {
        n_free_before: free.len(),
        n_attached: 0,
        n_tiebreak: 0,
        n_loose: 0,
        n_travelling_loop_attached: 0,
        n_travelling_loop: 0,
    };
    for &nt in free {
        let travelling = travelling_nt.contains(&nt);
        rep.n_travelling_loop += usize::from(travelling);
        let doms = reach(nt);
        let pick = if doms.len() == 1 {
            doms.keys().next().copied()
        } else if doms.len() > 1 && travelling {
            rep.n_tiebreak += 1;
            // Fewest hops wins; the lowest body index breaks a tie, so the assignment
            // does not depend on map iteration order.
            doms.iter().min_by_key(|&(d, h)| (*h, *d)).map(|(d, _)| *d)
        } else {
            None
        };
        match pick {
            Some(d) => {
                add[d].push(nt);
                rep.n_attached += 1;
                rep.n_travelling_loop_attached += usize::from(travelling);
            }
            None => loose.push(nt),
        }
    }
    rep.n_loose = loose.len();
    let out: Vec<Vec<usize>> = bodies
        .iter()
        .zip(add)
        .map(|(b, extra)| {
            let mut v: Vec<usize> = b.iter().copied().chain(extra).collect();
            v.sort_unstable();
            v
        })
        .collect();
    (out, loose, rep)
}

/// [`build_rigid`] with the unpaired nucleotides bound to their bodies.
///
/// The body decomposition is unchanged; only which nucleotides ride on it differs. Pass
/// the same `groups` used to derive the domains.
pub fn build_rigid_attached(
    elastic: ElasticModel,
    pairs: &[(usize, usize)],
    pos0: Option<&Positions>,
    min_bp: usize,
    merge_stacked: bool,
    groups: Option<&[Vec<usize>]>,
    edges: &[(usize, usize)],
    edge_class: &[crate::io::elastic_build::EdgeClass],
    travelling_nt: &std::collections::BTreeSet<usize>,
) -> (RigidModel, AttachReport) {
    let rm = build_rigid(elastic, pairs, pos0, min_bp, merge_stacked, groups);
    let (bodies, free, rep) =
        attach_free_to_bodies(&rm.bodies, &rm.free, edges, edge_class, travelling_nt);
    let RigidModel { elastic, pos0, .. } = rm;
    (RigidModel::new(elastic, bodies, free, pos0), rep)
}

/// Cage stiffness of each stage, as a multiple of the assembled stiffness.
///
/// The upstream schedule is 60, 300, 1000, 3000 pN/nm on the kissing-loop springs;
/// divided by [`crate::units::K_KL_PHYSICAL`] those are the four values here. Every one is
/// BELOW the assembled stiffness: the schedule is a conditioning device, not an elevation.
/// Solving straight at the top of it makes L-BFGS-B report abnormal rather than converge.
pub const STAGE_CAGE_SCALES: [f64; 4] = [
    60.0 / crate::units::K_KL_PHYSICAL,
    300.0 / crate::units::K_KL_PHYSICAL,
    1000.0 / crate::units::K_KL_PHYSICAL,
    3000.0 / crate::units::K_KL_PHYSICAL,
];

/// The single-stage alternative: the cage at its assembled stiffness throughout.
///
/// This beats the ramp once stacks are grouped into domains: the large force imbalance is
/// what locates the closed state, and weakening it lets the solve settle in a minimum the
/// flexible schedule cannot leave. Selected by `rigid_stage_schedule = "full"`.
pub const STAGE_CAGE_FULL: [f64; 1] = [1.0];

/// Which cage schedule the staged drive walks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StageSchedule {
    /// [`STAGE_CAGE_SCALES`] then the assembled stiffness: the upstream kissing-loop
    /// schedule, five stages.
    #[default]
    Ramp,
    /// [`STAGE_CAGE_FULL`] only: one stage at the assembled stiffness.
    Full,
}

impl StageSchedule {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["ramp", "full"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ramp => Self::NAMES[0],
            Self::Full => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`crate::Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> crate::Result<Self> {
        match s {
            "ramp" => Ok(Self::Ramp),
            "full" => Ok(Self::Full),
            other => Err(crate::Error::Inconsistent(format!(
                "rigid_stage_schedule = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }

    /// The cage scales this schedule walks, in order. The assembled stiffness is the
    /// last stage of both, so the handoff is never taken from a scaled cage.
    #[must_use]
    pub fn scales(self) -> Vec<f64> {
        match self {
            Self::Ramp => STAGE_CAGE_SCALES.iter().copied().chain([1.0]).collect(),
            Self::Full => STAGE_CAGE_FULL.to_vec(),
        }
    }
}

/// Iteration cap of one stage when a config does not set one.
///
/// A cap, not a target, and the same value as [`crate::config::Flags::plain_maxiter`]'s
/// default for that reason: upstream runs each stage to its own solver termination.
pub const RIGID_STAGE_MAXITER: usize = 400_000;

/// One stage of the drive as it ran.
#[derive(Debug, Clone, PartialEq)]
pub struct StageRow {
    pub scale: f64,
    pub n_iter: usize,
    pub maxiter: usize,
    /// Energy at the stage's end, under the SCALED cage - not comparable with the final
    /// energy, nor with another stage's.
    pub energy: f64,
    pub grad_inf: f64,
    /// How the stage's relax ended. A spent budget reads `iteration_cap`, the expected
    /// outcome for a warm start.
    pub termination: crate::model::Termination,
    /// Domain pose at the stage's end. The stage is judged on this, not on its energy.
    pub pose: crate::analysis::report::DomainPose,
}

/// What the staged rigid-body drive did.
#[derive(Debug, Clone, PartialEq)]
pub struct StageReport {
    pub n_body: usize,
    /// Helical stacks those bodies were built from.
    pub n_stack: usize,
    /// Nucleotides that kept three independent coordinates.
    pub n_free: usize,
    pub attach: AttachReport,
    /// Cage edges the schedule scaled.
    pub n_cage_edges: usize,
    /// Reduced gradient split at the BUILT pose, `(bodies, free nucleotides)`: the infinity
    /// norm over each block.
    pub grad_split_built: (f64, f64),
    /// The same split with the attachment pass disabled, for the same model and pose.
    /// Reported because the difference between the two IS the mechanism.
    pub grad_split_unattached: (f64, f64),
    /// Energy at the built geometry on the caller's own model, pN*nm.
    pub energy_built: f64,
    pub pose_built: crate::analysis::report::DomainPose,
    pub stages: Vec<StageRow>,
    /// Energy of the handed-off pose on the caller's own model, at its assembled
    /// stiffness - the same function as `energy_built`, so the pair is comparable.
    pub energy_handoff: f64,
    /// Whether that pose was handed on. `false` means the built geometry was.
    pub accepted: bool,
    /// Largest absolute difference between the caller's cage stiffnesses before the
    /// drive and after it. Must be 0: the schedule runs on a COPY of the model, so no
    /// scaled stiffness can reach the relax that follows.
    pub cage_k_drift: f64,
}

impl StageReport {
    /// The header lines: bodies, attachment, the reduced gradient split, the handoff.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut out = vec![
            format!(
                "{} body/ies from {} stack(s), {} free nt; {}",
                self.n_body,
                self.n_stack,
                self.n_free,
                self.attach.line()
            ),
            format!(
                "reduced |g|_inf at built  bodies {:.3e} vs free nt {:.3e}   (unattached: \
                 {:.3e} vs {:.3e})",
                self.grad_split_built.0,
                self.grad_split_built.1,
                self.grad_split_unattached.0,
                self.grad_split_unattached.1
            ),
            format!(
                "E {:.3} -> {:.3} on the assembled model{}; cage stiffness drift {:.3e}",
                self.energy_built,
                self.energy_handoff,
                if self.accepted { "" } else { "  REJECTED: built geometry handed on instead" },
                self.cage_k_drift
            ),
        ];
        out.push(format!("pose at built    {}", self.pose_built.line()));
        for s in &self.stages {
            out.push(format!(
                "cage x{:<8.4} {:>7} / {} iteration(s) [{}]  E {:>16.3}  |g| {:.3e}",
                s.scale,
                s.n_iter,
                s.maxiter,
                s.termination.as_str(),
                s.energy,
                s.grad_inf
            ));
            out.push(format!("  pose           {}", s.pose.line()));
        }
        out
    }
}

/// Reduced gradient infinity norm over the body block and over the free block.
fn grad_split(model: &mut RigidModel, q: &[f64]) -> (f64, f64) {
    let g = model.energy_gradient(q).1;
    let nb = 6 * model.n_body();
    let inf = |s: &[f64]| s.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    (inf(&g[..nb.min(g.len())]), inf(&g[nb.min(g.len())..]))
}

/// Run the staged rigid-body drive and return the geometry to hand the fold.
///
/// `groups` merges stacks into domains; `travelling_nt` names the nucleotides of every
/// loop that still has to close, which is what the tiebreak in
/// [`attach_free_to_bodies`] applies to. `cage_edges` indexes `model.stretch.k_edge`.
///
/// The schedule runs on a CLONE of `model`; [`StageReport::cage_k_drift`] asserts none of
/// its scaled stiffness reaches the relax that follows.
///
/// A pose whose energy is not finite, or is above the built energy on the caller's own
/// model, is refused and `pos_built` returned instead - the reduced problem cannot
/// legitimately end above where it started.
pub fn stage_positions(
    model: &mut ElasticModel,
    pairs: &[(usize, usize)],
    pos_built: &Positions,
    min_bp: usize,
    merge_stacked: bool,
    groups: Option<&[Vec<usize>]>,
    edges: &[(usize, usize)],
    edge_class: &[crate::io::elastic_build::EdgeClass],
    travelling_nt: &std::collections::BTreeSet<usize>,
    cage_edges: &[usize],
    schedule: &[f64],
    maxiter: usize,
    pose_domains: &[Vec<usize>],
    pose_source: crate::analysis::report::PoseDomainSource,
) -> (Positions, StageReport) {
    use crate::analysis::report::domain_pose;
    let energy_built = model.energy_gradient_full(pos_built, false, false).energy;
    let k_before: Vec<f64> = cage_edges.iter().map(|&i| model.stretch.k_edge[i]).collect();

    let (mut rm, attach) = build_rigid_attached(
        model.clone(),
        pairs,
        Some(pos_built),
        min_bp,
        merge_stacked,
        groups,
        edges,
        edge_class,
        travelling_nt,
    );
    let n_stack = helix_segments(pairs, min_bp).len();
    let q0 = rm.zero_params();
    let grad_split_built = grad_split(&mut rm, &q0);
    let grad_split_unattached = {
        let mut plain =
            build_rigid(model.clone(), pairs, Some(pos_built), min_bp, merge_stacked, groups);
        let qz = plain.zero_params();
        grad_split(&mut plain, &qz)
    };

    let mut stages: Vec<StageRow> = Vec::new();
    let mut q = rm.zero_params();
    let mut pos = pos_built.clone();
    for &scale in schedule {
        for (j, &i) in cage_edges.iter().enumerate() {
            rm.elastic.stretch.k_edge[i] = k_before[j] * scale;
        }
        let (res, q_next) = relax_rigid_q(&mut rm, Some(&q), Options::default().gtol, maxiter);
        q = q_next;
        pos = res.pos.clone();
        stages.push(StageRow {
            scale,
            n_iter: res.n_iter,
            maxiter,
            energy: res.energy,
            grad_inf: res.grad_norm,
            termination: res.termination,
            pose: domain_pose(&pos, pose_domains, pose_source),
        });
    }

    let energy_handoff = model.energy_gradient_full(&pos, false, false).energy;
    let accepted = energy_handoff.is_finite() && energy_handoff <= energy_built;
    let cage_k_drift = cage_edges
        .iter()
        .zip(&k_before)
        .map(|(&i, &k)| (model.stretch.k_edge[i] - k).abs())
        .fold(0.0_f64, f64::max);
    let report = StageReport {
        n_body: rm.n_body(),
        n_stack,
        n_free: rm.free.len(),
        attach,
        n_cage_edges: cage_edges.len(),
        grad_split_built,
        grad_split_unattached,
        energy_built,
        pose_built: domain_pose(pos_built, pose_domains, pose_source),
        stages,
        energy_handoff,
        accepted,
        cage_k_drift,
    };
    (if accepted { pos } else { pos_built.clone() }, report)
}

#[cfg(test)]
#[path = "../tests/solve_rigid.rs"]
mod tests;
