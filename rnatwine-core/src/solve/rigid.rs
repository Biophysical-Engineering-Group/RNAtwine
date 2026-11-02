//! Rigid-body helpers the domain-bend drive ([`crate::solve::dombend`]) is built on: SO(3)
//! exponential and right Jacobian, the helix segmentation every rigid partition starts from,
//! the attachment of free nucleotides to their nearest body, and the drive's cage schedule.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{norm, Vec3};
use crate::linalg::Mat3;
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

/// Backbone steps walked out of an unpaired nucleotide when looking for a body.
///
/// A hairpin-loop nucleotide has only unpaired immediate neighbors, so a one-hop test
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
             traveling-loop nt attached {}/{}",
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

/// The cage scales the domain-bend drive walks, in order: [`STAGE_CAGE_SCALES`] then the
/// assembled stiffness, so the handoff is never taken from a scaled cage.
#[must_use]
pub fn stage_scales() -> Vec<f64> {
    STAGE_CAGE_SCALES.iter().copied().chain([1.0]).collect()
}

#[cfg(test)]
#[path = "../tests/solve_rigid.rs"]
mod tests;
