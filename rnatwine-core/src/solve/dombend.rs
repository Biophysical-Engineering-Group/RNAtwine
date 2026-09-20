//! Domains as rigid bodies with a per-stack bend on top: six parameters per domain, two
//! per helical stack, three per unpaired nucleotide left loose. Ungrouping the domains
//! gives the same model eight parameters per stack, which is the bending polish.
//!
//! The two bend parameters are a Cartesian vector in degrees of TOTAL stack bend, not
//! degrees per base pair, and the map they drive is isometric only up to
//! [`crate::model::bending::MAX_DEG_PER_BP`] - which this solver reports and does not
//! enforce, since the port's L-BFGS takes no bounds. The model holds its own copy of the
//! network, so no rest is recomputed from a reduced iterate.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{sub, Positions, Vec3};
use crate::linalg::{add, cross, mat_vec, transpose, Mat3};
use crate::model::bending::{self, BendPre, MAX_DEG_PER_BP, MIN_FRAC_FIXED};
use crate::model::helixfit;
use crate::solve::elastic::{ElasticModel, RelaxResult};
use crate::solve::lbfgs::{self, Options};
use crate::solve::rigid::{so3_exp, so3_right_jacobian, AttachReport};

/// Nucleotide-to-Angstrom factor of the canonical bend frame.
///
/// The bend model is written in Angstrom to match `model::aform`; everything else here
/// is nm, so the canonical geometry is scaled on the way in and the result on the way
/// out. Both directions use this one constant.
const ANG_PER_NM: f64 = 10.0;

/// Floor on a domain's lever arm, nm, so a degenerate domain cannot divide by zero.
///
/// Upstream's own value. A domain that reaches it has its rotations scaled by `1e3` rather
/// than damped, so the floor biting is a defect to find, not a safeguard that worked -
/// [`DomainBendModel::domain_scales`] records how one measurement was voided that way.
const DOMAIN_LEVER_FLOOR_NM: f64 = 1.0e-3;

/// One helical stack as the reduced model sees it.
#[derive(Debug, Clone)]
struct Stack {
    /// Nucleotide indices, the `i` strand then the `j` strand - the order the bend map's
    /// rows are in, so a row index is a position in this list.
    idx: Vec<usize>,
    /// Base pairs in the stack.
    n_bp: usize,
    /// The stack's own helix fit, mapping canonical coordinates into the design frame.
    rot: Mat3,
    /// Translation of that fit, nm.
    tra: Vec3,
    /// Bend setup on the canonical geometry, Angstrom.
    pre: BendPre,
    /// Centroid of the stack's built coordinates, nm.
    cen: Vec3,
}

/// Domains rigid, stacks bendable, loose nucleotides free.
///
/// Parameter layout, in this order: `6 * n_dom` (three rotation in radians, three
/// translation in nm), `2 * n_stack` (a bend vector in degrees), `3 * n_loose` (nm), and
/// `6 * n_copy` when the model carries an assembled copy partition.
///
/// A copy block is a rigid motion of a whole copy applied ON TOP of everything its
/// domains did — the domain counts scale with the copy count, so a whole-copy motion is
/// otherwise reachable only as a coordinated motion of every one of that copy's domains.
/// With no partition there is no block and the layout is the one that preceded it.
#[derive(Debug, Clone)]
pub struct DomainBendModel {
    /// The underlying network.
    pub elastic: ElasticModel,
    /// Reference coordinates the reduced parameters are defined against.
    pub pos0: Positions,
    /// Stack indices per domain.
    pub groups: Vec<Vec<usize>>,
    /// Unpaired nucleotides keeping three coordinates of their own.
    pub loose: Vec<usize>,
    stacks: Vec<Stack>,
    /// Domain centroid: the mean of its member stacks' centroids, so the rotation is
    /// about the domain rather than about one of its stacks.
    dcen: Vec<Vec3>,
    /// Unpaired nucleotides bound to a domain, as `(nucleotide, domain)`.
    bound: Vec<(usize, usize)>,
    /// Which copy each nucleotide belongs to, or `usize::MAX` for none. Empty when the
    /// model carries no copy partition.
    copy_of: Vec<usize>,
    /// Centroid of each copy's built coordinates, nm — what its rotation turns about.
    ccen: Vec<Vec3>,
}

impl DomainBendModel {
    /// Domains, and the `6` parameters each carries.
    #[must_use]
    pub fn n_dom(&self) -> usize {
        self.groups.len()
    }

    /// Helical stacks, and the `2` bend parameters each carries.
    #[must_use]
    pub fn n_stack(&self) -> usize {
        self.stacks.len()
    }

    /// Unpaired nucleotides that kept three coordinates.
    #[must_use]
    pub fn n_loose(&self) -> usize {
        self.loose.len()
    }

    /// Unpaired nucleotides riding on a domain's six degrees of freedom.
    #[must_use]
    pub fn n_bound(&self) -> usize {
        self.bound.len()
    }

    /// Copies carrying six rigid parameters of their own. `0` without a partition.
    #[must_use]
    pub fn n_copy(&self) -> usize {
        self.ccen.len()
    }

    /// Length of the reduced parameter vector.
    #[must_use]
    pub fn n_param(&self) -> usize {
        6 * self.n_dom() + 2 * self.n_stack() + 3 * self.n_loose() + 6 * self.n_copy()
    }

    /// Offset of the bend block in the parameter vector.
    #[must_use]
    pub fn bend_offset(&self) -> usize {
        6 * self.n_dom()
    }

    /// Offset of the loose-nucleotide block.
    #[must_use]
    pub fn loose_offset(&self) -> usize {
        6 * self.n_dom() + 2 * self.n_stack()
    }

    /// Offset of the copy block. Equal to [`Self::n_param`] when there is none.
    #[must_use]
    pub fn copy_offset(&self) -> usize {
        self.loose_offset() + 3 * self.n_loose()
    }

    /// The copy transform `c` carries at `q`, as a rotation about the copy's centroid and
    /// a translation. The identity for a model with no copy block.
    fn copy_pose(&self, c: usize, q: &[f64]) -> (Mat3, Vec3) {
        let o = self.copy_offset() + 6 * c;
        (so3_exp([q[o], q[o + 1], q[o + 2]]), [q[o + 3], q[o + 4], q[o + 5]])
    }

    /// Where copy `c`'s transform sends a point its domains put at `p`.
    fn copy_map(&self, c: usize, r: &Mat3, t: Vec3, p: Vec3) -> Vec3 {
        add(add(mat_vec(r, sub(p, self.ccen[c])), self.ccen[c]), t)
    }

    /// The zero parameter vector - the built pose, exactly.
    #[must_use]
    pub fn zero_params(&self) -> Vec<f64> {
        vec![0.0; self.n_param()]
    }

    /// Nucleotides of one domain, sorted and without repeats.
    fn domain_nt(&self, d: usize) -> Vec<usize> {
        let mut ids: Vec<usize> =
            self.groups[d].iter().flat_map(|&k| self.stacks[k].idx.iter().copied()).collect();
        ids.sort_unstable();
        ids.dedup();
        ids
    }

    /// Per-parameter length scales for preconditioning, used as `q = z * scales`.
    ///
    /// A rotation parameter is in radians and moves a nucleotide by (lever arm) nm per
    /// radian; a translation parameter is already in nm. Unscaled, the two differ by the
    /// domain's radius and domains differ from each other by their size, so no single
    /// line-search step length suits both. Dividing each rotation by its lever arm puts
    /// every parameter on a common nm footing. Bend degrees and loose nm are left at `1`.
    ///
    /// The lever arm is measured over the domain's NUCLEOTIDES. Per-stack centroid offsets
    /// are identically zero for a single-stack domain, which sends those rotations to
    /// `DOMAIN_LEVER_FLOOR_NM` and scales them by `1e3` - the opposite of the intent, and
    /// the defect that voided an earlier upstream measurement.
    #[must_use]
    pub fn domain_scales(&self) -> Vec<f64> {
        let mut s = vec![1.0; self.n_param()];
        for d in 0..self.n_dom() {
            let ids = self.domain_nt(d);
            let mut lever = 0.0_f64;
            if !ids.is_empty() {
                let mut c = [0.0_f64; 3];
                for &nt in &ids {
                    let p = self.pos0.row(nt);
                    for (a, ca) in c.iter_mut().enumerate() {
                        *ca += p[a];
                    }
                }
                for ca in &mut c {
                    *ca /= ids.len() as f64;
                }
                lever = ids
                    .iter()
                    .fold(0.0_f64, |m, &nt| m.max(crate::geom::norm(sub(self.pos0.row(nt), c))));
            }
            let inv = 1.0 / lever.max(DOMAIN_LEVER_FLOOR_NM);
            for v in &mut s[6 * d..6 * d + 3] {
                *v = inv;
            }
        }
        // A copy's rotation takes the same lever-arm rule, measured over the copy's own
        // nucleotides. Both of its blocks are then divided by the number of domains the
        // copy carries, which is the redundancy the block is built on: a rigid motion of
        // a copy is the motion its domains would make together, so one copy parameter
        // stands for that many domain parameters and its gradient is their sum. Left
        // undivided the copy block enters the line search an order of magnitude above
        // every other block, and the step length that suits it suits nothing else.
        let co = self.copy_offset();
        let per_copy = self.domains_per_copy();
        for c in 0..self.n_copy() {
            let lever = self.copy_nt(c).iter().fold(0.0_f64, |m, &nt| {
                m.max(crate::geom::norm(sub(self.pos0.row(nt), self.ccen[c])))
            });
            let share = 1.0 / per_copy[c].max(1) as f64;
            let inv = share / lever.max(DOMAIN_LEVER_FLOOR_NM);
            for v in &mut s[co + 6 * c..co + 6 * c + 3] {
                *v = inv;
            }
            for v in &mut s[co + 6 * c + 3..co + 6 * c + 6] {
                *v = share;
            }
        }
        s
    }

    /// How many domains each copy carries. A domain is counted for the copy its first
    /// nucleotide belongs to; the partition is contiguous, so no domain spans two copies.
    fn domains_per_copy(&self) -> Vec<usize> {
        let mut n = vec![0usize; self.n_copy()];
        for g in &self.groups {
            let Some(&nt) = g.first().and_then(|&k| self.stacks[k].idx.first()) else { continue };
            if let Some(&c) = self.copy_of.get(nt) {
                if c < n.len() {
                    n[c] += 1;
                }
            }
        }
        n
    }

    /// Nucleotides of one copy.
    fn copy_nt(&self, c: usize) -> Vec<usize> {
        self.copy_of.iter().enumerate().filter(|(_, &k)| k == c).map(|(i, _)| i).collect()
    }

    /// Largest lever arm of one domain, nm - the radius its rotations are scaled by.
    #[must_use]
    pub fn domain_lever(&self, d: usize) -> f64 {
        1.0 / self.domain_scales()[6 * d]
    }

    /// The bend map's rows for one stack, in nm, and the domain transform that carries it.
    fn stack_local(&self, k: usize, q: &[f64]) -> Vec<Vec3> {
        let s = &self.stacks[k];
        let off = self.bend_offset() + 2 * k;
        let bent = bending::bend_core(q[off], q[off + 1], &s.pre);
        // Canonical -> design frame, then centred on the stack's own built centroid: the
        // domain transform below rotates about the DOMAIN, so the stack's placement has
        // to be expressed as an offset from where it was built.
        bent.iter()
            .map(|&c| {
                // Back to nm BEFORE the fit is applied: the fit's translation is in nm, so
                // placing an Angstrom vector with it mixes the two units.
                let nm = [c[0] / ANG_PER_NM, c[1] / ANG_PER_NM, c[2] / ANG_PER_NM];
                sub(add(mat_vec(&s.rot, nm), s.tra), s.cen)
            })
            .collect()
    }

    /// Where a domain's transform sends a point that was built at `p`.
    fn dom_map(&self, d: usize, r: &Mat3, t: Vec3, p: Vec3) -> Vec3 {
        add(add(mat_vec(r, sub(p, self.dcen[d])), self.dcen[d]), t)
    }

    /// Assemble full nucleotide coordinates from the reduced parameters.
    #[must_use]
    pub fn positions(&self, q: &[f64]) -> Positions {
        let mut pos = self.layout(q);
        // Last, and on top of everything the domains, bends and loose nucleotides did:
        // the copy block moves a whole copy of an assembly as one body.
        for c in 0..self.n_copy() {
            let (r, t) = self.copy_pose(c, q);
            for (nt, &k) in self.copy_of.iter().enumerate() {
                if k == c {
                    pos.set_row(nt, self.copy_map(c, &r, t, pos.row(nt)));
                }
            }
        }
        pos
    }

    /// Nucleotide coordinates before any copy block moves them.
    ///
    /// The copy transform is rigid, so this is also the geometry the copy gradient's
    /// lever arms are measured from.
    fn layout(&self, q: &[f64]) -> Positions {
        let mut pos = self.pos0.clone();
        for d in 0..self.n_dom() {
            let w = [q[6 * d], q[6 * d + 1], q[6 * d + 2]];
            let t = [q[6 * d + 3], q[6 * d + 4], q[6 * d + 5]];
            let r = so3_exp(w);
            for &k in &self.groups[d] {
                let local = self.stack_local(k, q);
                let base = self.dom_map(d, &r, t, self.stacks[k].cen);
                for (m, &nt) in self.stacks[k].idx.iter().enumerate() {
                    pos.set_row(nt, add(mat_vec(&r, local[m]), base));
                }
            }
        }
        // A bound nucleotide keeps no parameters: its place is whatever its domain's
        // transform implies for the point it was built at.
        for &(nt, d) in &self.bound {
            let w = [q[6 * d], q[6 * d + 1], q[6 * d + 2]];
            let t = [q[6 * d + 3], q[6 * d + 4], q[6 * d + 5]];
            let r = so3_exp(w);
            pos.set_row(nt, self.dom_map(d, &r, t, self.pos0.row(nt)));
        }
        let lo = self.loose_offset();
        for (m, &nt) in self.loose.iter().enumerate() {
            let p = self.pos0.row(nt);
            pos.set_row(
                nt,
                [p[0] + q[lo + 3 * m], p[1] + q[lo + 3 * m + 1], p[2] + q[lo + 3 * m + 2]],
            );
        }
        pos
    }

    /// Energy and its gradient with respect to the reduced parameters.
    ///
    /// Analytic throughout except the bend map's own Jacobian, which is central
    /// differences over [`bending::bend_core`] with the `(bx, by)`-independent setup
    /// hoisted out.
    pub fn energy_gradient(&mut self, q: &[f64]) -> (f64, Vec<f64>) {
        let pre = self.layout(q);
        let pos = if self.n_copy() == 0 {
            pre.clone()
        } else {
            let mut p = pre.clone();
            for c in 0..self.n_copy() {
                let (r, t) = self.copy_pose(c, q);
                for (nt, &k) in self.copy_of.iter().enumerate() {
                    if k == c {
                        p.set_row(nt, self.copy_map(c, &r, t, pre.row(nt)));
                    }
                }
            }
            p
        };
        let (e, gc) = self.elastic.energy_gradient(&pos);
        let mut g = vec![0.0; self.n_param()];
        // The copy block first, from the Cartesian gradient at the final coordinates and
        // the lever arms of the geometry it moved; then the same gradient pulled back
        // through each copy's rotation, which is what every block below differentiates
        // against. Both are identities when there is no copy block.
        let co = self.copy_offset();
        let gc = if self.n_copy() == 0 {
            gc
        } else {
            let mut pulled = gc.clone();
            for c in 0..self.n_copy() {
                let (r, _) = self.copy_pose(c, q);
                let w = [q[co + 6 * c], q[co + 6 * c + 1], q[co + 6 * c + 2]];
                let jr = so3_right_jacobian(w);
                let (mut acc_rot, mut acc_tra) = ([0.0_f64; 3], [0.0_f64; 3]);
                for (nt, &k) in self.copy_of.iter().enumerate() {
                    if k != c {
                        continue;
                    }
                    let fk = [gc[3 * nt], gc[3 * nt + 1], gc[3 * nt + 2]];
                    // R^T applied to the Cartesian gradient: the quantity the copy
                    // rotation contracts against, and the gradient with respect to the
                    // pre-copy coordinates every other block is written in.
                    let rtf = crate::linalg::vec_mat(fk, &r);
                    let lev = cross(sub(pre.row(nt), self.ccen[c]), rtf);
                    for a in 0..3 {
                        acc_rot[a] += lev[a];
                        acc_tra[a] += fk[a];
                        pulled[3 * nt + a] = rtf[a];
                    }
                }
                let rot = mat_vec(&transpose(&jr), acc_rot);
                g[co + 6 * c..co + 6 * c + 3].copy_from_slice(&rot);
                g[co + 6 * c + 3..co + 6 * c + 6].copy_from_slice(&acc_tra);
            }
            pulled
        };
        let bo = self.bend_offset();
        for d in 0..self.n_dom() {
            let w = [q[6 * d], q[6 * d + 1], q[6 * d + 2]];
            let r = so3_exp(w);
            let jr = so3_right_jacobian(w);
            let (mut acc_rot, mut acc_tra) = ([0.0_f64; 3], [0.0_f64; 3]);
            for &k in &self.groups[d] {
                let s = &self.stacks[k];
                let local = self.stack_local(k, q);
                let (_, dbx, dby) =
                    bending::bend_vector_jac(q[bo + 2 * k], q[bo + 2 * k + 1], &s.pre);
                let (mut fsum, mut tau) = ([0.0_f64; 3], [0.0_f64; 3]);
                let (mut gbx, mut gby) = (0.0_f64, 0.0_f64);
                for (m, &nt) in s.idx.iter().enumerate() {
                    let fk = [gc[3 * nt], gc[3 * nt + 1], gc[3 * nt + 2]];
                    // `rtf` is R^T applied to the Cartesian gradient: the same quantity
                    // both the domain rotation and the bend chain rule contract against.
                    let rtf = crate::linalg::vec_mat(fk, &r);
                    let cr = cross(local[m], rtf);
                    for c in 0..3 {
                        fsum[c] += fk[c];
                        tau[c] += cr[c];
                    }
                    // The bend Jacobian is in Angstrom per degree in the canonical frame,
                    // so it is rotated by the stack's fit and scaled to nm before it meets
                    // the gradient - the fit's translation cancels in a difference.
                    let rx = mat_vec(&s.rot, dbx[m]);
                    let ry = mat_vec(&s.rot, dby[m]);
                    for c in 0..3 {
                        gbx += rx[c] * rtf[c] / ANG_PER_NM;
                        gby += ry[c] * rtf[c] / ANG_PER_NM;
                    }
                }
                g[bo + 2 * k] = gbx;
                g[bo + 2 * k + 1] = gby;
                // The stack's own rotation is the domain's, so its torque adds directly;
                // its translation depends on the domain rotation through the lever arm
                // from the domain centroid, which is the cross-product term.
                let lev = cross(sub(s.cen, self.dcen[d]), crate::linalg::vec_mat(fsum, &r));
                for c in 0..3 {
                    acc_rot[c] += tau[c] + lev[c];
                    acc_tra[c] += fsum[c];
                }
            }
            for &(nt, dd) in &self.bound {
                if dd != d {
                    continue;
                }
                let gk = [gc[3 * nt], gc[3 * nt + 1], gc[3 * nt + 2]];
                let lev =
                    cross(sub(self.pos0.row(nt), self.dcen[d]), crate::linalg::vec_mat(gk, &r));
                for c in 0..3 {
                    acc_rot[c] += lev[c];
                    acc_tra[c] += gk[c];
                }
            }
            let rot = mat_vec(&transpose(&jr), acc_rot);
            g[6 * d..6 * d + 3].copy_from_slice(&rot);
            g[6 * d + 3..6 * d + 6].copy_from_slice(&acc_tra);
        }
        let lo = self.loose_offset();
        for (m, &nt) in self.loose.iter().enumerate() {
            g[lo + 3 * m] = gc[3 * nt];
            g[lo + 3 * m + 1] = gc[3 * nt + 1];
            g[lo + 3 * m + 2] = gc[3 * nt + 2];
        }
        (e, g)
    }

    /// Per-stack bend magnitude and curvature at one iterate.
    ///
    /// `at_limit` counts stacks past [`MAX_DEG_PER_BP`], where the bend map stops being
    /// isometric. Upstream keeps them inside it with a box bound; this solver has none,
    /// so the count is the measurement that says whether the missing bound bit.
    #[must_use]
    pub fn shape(&self, q: &[f64]) -> BendShape {
        let bo = self.bend_offset();
        let mut worst = 0.0_f64;
        let mut n_at_limit = 0;
        for (k, s) in self.stacks.iter().enumerate() {
            let mag = q[bo + 2 * k].hypot(q[bo + 2 * k + 1]);
            let per_bp = mag / (s.n_bp.max(2) - 1) as f64;
            worst = worst.max(per_bp);
            if per_bp > MAX_DEG_PER_BP {
                n_at_limit += 1;
            }
        }
        BendShape { max_deg_per_bp: worst, n_at_limit }
    }
}

/// What the bend block came to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BendShape {
    /// Largest per-base-pair bend over the stacks, degrees.
    pub max_deg_per_bp: f64,
    /// Stacks past [`MAX_DEG_PER_BP`], where the map is no longer isometric.
    pub n_at_limit: usize,
}

/// One [`Stack`] per segment: its helix fit, its canonical bend setup and its centroid.
///
/// Shared by both constructors, so the two differ only in how stacks are grouped and what
/// happens to the unpaired nucleotides - never in the bend map itself.
fn build_stacks(segments: &[Vec<(usize, usize)>], pos0: &Positions) -> crate::Result<Vec<Stack>> {
    let p = helixfit::HelixParams::default();
    let mut stacks: Vec<Stack> = Vec::with_capacity(segments.len());
    for seg in segments {
        let fit = helixfit::fit_segment(pos0, seg, None, p)?;
        let (a, b) = helixfit::segment_coords(pos0, seg);
        let mut xyz = a;
        xyz.extend(b);
        let cen = crate::linalg::mean(&xyz);
        let canon = helixfit::unplace(&fit, &xyz);
        // The bend map is written in Angstrom; the canonical frame from `unplace` is in
        // nm, and its axis is +z by construction, so no axis is estimated.
        let ang: Vec<Vec3> = canon
            .iter()
            .map(|&c| [c[0] * ANG_PER_NM, c[1] * ANG_PER_NM, c[2] * ANG_PER_NM])
            .collect();
        let pre = bending::bend_prepare(&ang, MIN_FRAC_FIXED, bending::RISE_ANG)?;
        let idx: Vec<usize> =
            seg.iter().map(|&(i, _)| i).chain(seg.iter().map(|&(_, j)| j)).collect();
        stacks.push(Stack {
            idx,
            n_bp: seg.len(),
            rot: fit.rotation,
            tra: fit.translation,
            pre,
            cen,
        });
    }
    Ok(stacks)
}

/// Build the reduced model with each stack its own body and every unpaired nucleotide
/// keeping three coordinates.
///
/// The per-stack limit of [`build_domain_bend`]: eight parameters per stack (six rigid,
/// two bend) and three per unpaired nucleotide, with no domain grouping and no attachment
/// pass. Every configuration the domain-grouped model can reach, this one can reach too -
/// a domain's stacks simply take the same six rigid parameters - so an energy it returns
/// is never above the domain-grouped model's at the same coordinates.
///
/// The bend is anchored on the stack's own built centroid rather than on its first helical
/// turn. Per stack that differs from upstream by a rigid motion for each bend value, and
/// here each stack carries its own six rigid parameters, so the two conventions reach the
/// same set of coordinates and differ only in the iterate path.
///
/// # Errors
/// Propagates the helix fit and bend setup, which fail on a degenerate stack.
pub fn build_bendable(
    elastic: ElasticModel,
    segments: &[Vec<(usize, usize)>],
    pos0: &Positions,
) -> crate::Result<DomainBendModel> {
    let stacks = build_stacks(segments, pos0)?;
    let groups: Vec<Vec<usize>> = (0..stacks.len()).map(|k| vec![k]).collect();
    let dcen: Vec<Vec3> = stacks.iter().map(|s| s.cen).collect();
    let mut held = vec![false; pos0.len()];
    for s in &stacks {
        for &i in &s.idx {
            held[i] = true;
        }
    }
    let loose: Vec<usize> = (0..pos0.len()).filter(|&i| !held[i]).collect();
    Ok(DomainBendModel {
        elastic,
        pos0: pos0.clone(),
        groups,
        loose,
        stacks,
        dcen,
        bound: Vec::new(),
        // The polish is per stack and carries no copy block: a whole-copy motion is
        // already reachable there, since every stack of a copy has its own six parameters.
        copy_of: Vec::new(),
        ccen: Vec::new(),
    })
}

/// Build the reduced model: stacks from `segments`, domains from `groups`.
///
/// `groups` must index `segments` - the SAME list the stacks are taken from. Upstream
/// derives its groups from one stack list and applies them to another, and the indices
/// then name different helices; see `docs/term_reference.md`.
///
/// Unpaired nucleotides are bound to the domain their backbone reaches, by the same pass
/// the per-stack drive uses, so a cage pull becomes a torque on a domain rather than
/// travel along a loop's own tether.
///
/// `copies` is the assembly's nucleotide partition, one entry per copy. Each entry gains
/// six rigid parameters of its own, applied on top of whatever that copy's domains did;
/// an empty list adds no block and leaves the model the one that preceded it.
///
/// # Errors
/// Propagates the helix fit and bend setup, which fail on a degenerate stack.
#[allow(clippy::too_many_arguments)]
pub fn build_domain_bend(
    elastic: ElasticModel,
    segments: &[Vec<(usize, usize)>],
    groups: &[Vec<usize>],
    pos0: &Positions,
    edges: &[(usize, usize)],
    edge_class: &[crate::io::elastic_build::EdgeClass],
    travelling_nt: &std::collections::BTreeSet<usize>,
    copies: &[Vec<usize>],
) -> crate::Result<(DomainBendModel, AttachReport)> {
    let stacks = build_stacks(segments, pos0)?;
    // Every stack belongs to exactly one domain; one not named by `groups` becomes a
    // domain of its own, so the partition covers the stack list whatever was passed.
    let ns = stacks.len();
    let mut seen = vec![false; ns];
    let mut gs: Vec<Vec<usize>> = Vec::new();
    for g in groups {
        let mut keep: Vec<usize> = Vec::new();
        for &k in g {
            if k < ns && !seen[k] {
                seen[k] = true;
                keep.push(k);
            }
        }
        if !keep.is_empty() {
            keep.sort_unstable();
            gs.push(keep);
        }
    }
    for (k, &was) in seen.iter().enumerate() {
        if !was {
            gs.push(vec![k]);
        }
    }
    let dcen: Vec<Vec3> = gs
        .iter()
        .map(|g| crate::linalg::mean(&g.iter().map(|&k| stacks[k].cen).collect::<Vec<_>>()))
        .collect();

    // Attachment runs on the DOMAINS' nucleotide lists, so a loop reaching any stack of
    // a domain binds to the whole domain.
    let bodies: Vec<Vec<usize>> = gs
        .iter()
        .map(|g| {
            let set: std::collections::BTreeSet<usize> =
                g.iter().flat_map(|&k| stacks[k].idx.iter().copied()).collect();
            set.into_iter().collect()
        })
        .collect();
    let mut held = vec![false; pos0.len()];
    for b in &bodies {
        for &i in b {
            held[i] = true;
        }
    }
    let free: Vec<usize> = (0..pos0.len()).filter(|&i| !held[i]).collect();
    let (grown, loose, rep) = crate::solve::rigid::attach_free_to_bodies(
        &bodies,
        &free,
        edges,
        edge_class,
        travelling_nt,
    );
    let mut bound: Vec<(usize, usize)> = Vec::new();
    for (d, (before, after)) in bodies.iter().zip(grown.iter()).enumerate() {
        let was: std::collections::BTreeSet<usize> = before.iter().copied().collect();
        for &nt in after {
            if !was.contains(&nt) {
                bound.push((nt, d));
            }
        }
    }
    // A copy names its own nucleotides, so the partition is read straight off the list; a
    // nucleotide no entry names keeps `usize::MAX` and no copy moves it.
    let mut copy_of = vec![usize::MAX; pos0.len()];
    let mut ccen: Vec<Vec3> = Vec::with_capacity(copies.len());
    for (c, ids) in copies.iter().enumerate() {
        for &nt in ids {
            copy_of[nt] = c;
        }
        ccen.push(crate::linalg::mean(&ids.iter().map(|&nt| pos0.row(nt)).collect::<Vec<_>>()));
    }
    if copies.is_empty() {
        copy_of.clear();
    }
    Ok((
        DomainBendModel {
            elastic,
            pos0: pos0.clone(),
            groups: gs,
            loose,
            stacks,
            dcen,
            bound,
            copy_of,
            ccen,
        },
        rep,
    ))
}

/// Minimise over the reduced parameters, returning the iterate as well.
///
/// The bend block carries no box bound: the port's L-BFGS takes none, and
/// [`DomainBendModel::shape`] reports whether any stack left the isometric regime.
///
/// With `precondition` the solve runs in `z = q / scales`
/// ([`DomainBendModel::domain_scales`]), so a unit step in any coordinate displaces matter
/// by a comparable distance. The iterate returned is always in `q`, and the reported
/// gradient norm is always the UNSCALED one, so the two arms stay comparable.
pub fn relax_dombend_q(
    model: &mut DomainBendModel,
    q_init: Option<&[f64]>,
    gtol: f64,
    maxiter: usize,
    precondition: bool,
) -> (RelaxResult, Vec<f64>) {
    let q0 = q_init.map_or_else(|| model.zero_params(), <[f64]>::to_vec);
    let e0 = model.energy_gradient(&q0).0;
    let s = if precondition { model.domain_scales() } else { vec![1.0; model.n_param()] };
    let z0: Vec<f64> = q0.iter().zip(&s).map(|(q, s)| q / s).collect();
    let opt = Options {
        gtol,
        ftol: 1.0e-16,
        maxcor: 30,
        maxiter,
        maxfun: maxiter * 2,
        ..Options::default()
    };
    let mut work = q0.clone();
    let res = lbfgs::minimize(
        |z: &[f64], g: &mut [f64]| {
            for ((w, zi), si) in work.iter_mut().zip(z).zip(&s) {
                *w = zi * si;
            }
            let (e, gg) = model.energy_gradient(&work);
            for ((gi, ggi), si) in g.iter_mut().zip(&gg).zip(&s) {
                *gi = ggi * si;
            }
            e
        },
        &z0,
        &opt,
    );
    let x: Vec<f64> = res.x.iter().zip(&s).map(|(z, s)| z * s).collect();
    let (e, g) = model.energy_gradient(&x);
    let pos = model.positions(&x);
    let grad_inf = g.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let msg = res.exit.message();
    let up = msg.to_uppercase();
    let hit_cap = up.contains("ITERATION") && up.contains("LIMIT");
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
            stalled: false,
            per_vertex_energy: None,
        },
        x,
    )
}

/// Iteration cap of one stage of the domain-bend drive when a config does not set one.
///
/// A cap, not a target, and the same value as [`crate::solve::rigid::RIGID_STAGE_MAXITER`]
/// for the same reason: upstream runs each stage to its own solver termination.
pub const DOM_BEND_MAXITER: usize = 400_000;

/// Iterations between two progress tests inside a stage.
///
/// The test runs on an [`crate::solve::lbfgs::Observer`] rather than by restarting the
/// minimiser every block, which is how upstream blocks its own ramp: a restart discards
/// the correction-pair memory, and measured on the panel that costs 3-4x the whole solve
/// at this block size. Watching in flight costs one extra `positions` call per block,
/// which is under 1% at 200.
pub const DOM_BEND_STAGE_BLOCK: usize = 200;

/// Fraction of a stage's opening energy-drop rate below which the stage is stopped.
///
/// Measured, not chosen. Over every stage of every design in the panel - 2422 blocks -
/// the worst fraction of a stage's OWN energy drop that this test forgoes is flat in the
/// threshold from 0.14% at 1e-4 to 4.35% at 3.146e-3, and jumps to 18.9% at the next
/// block above it. The value is the end of that plateau, rounded down to two figures. The
/// energy drop is the ground truth here because it is the only per-stage quantity with a
/// denominator that is not noise: on ten of the twelve designs the drive's stages have no
/// pose excursion at all, so a pose-relative criterion divides by its own rounding.
///
/// Two alternatives were measured on the same blocks, at the threshold where each forgoes
/// the same ~3%: the reduced `|g|_inf` ratio cuts 60.2% of the drive's iterations and the
/// per-block RMSD - upstream's own `stall_nm` - cuts 42.0%, against this test's 65.5%
/// there and 75.3% at the plateau's end. The rate is also the least noisy of the three:
/// 30.4% of its block-to-block steps rise, against 45.8% and 43.7%.
pub const DOM_BEND_STAGE_STALL: f64 = 3.1e-3;

/// One progress block inside a stage.
///
/// `rmsd_nm` and the energy drop are over THIS block; `n_iter` is cumulative within the
/// stage. `rg_nm` is the whole structure's radius of gyration, the cheap witness of
/// whether the stage is still folding.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BendBlockRow {
    /// Iterations used in the stage by the end of this block.
    pub n_iter: usize,
    /// Energy at the block's end, under the stage's own scaled cage.
    pub energy: f64,
    /// Reduced gradient infinity norm at the block's end, unscaled.
    pub grad_inf: f64,
    /// RMSD between the block's start and end geometry, nm.
    pub rmsd_nm: f64,
    /// Radius of gyration at the block's end, nm.
    pub rg_nm: f64,
    /// `|S g_q|_2 / |g_cart|_2` at the block's end - the same quantity the report gives
    /// at the built geometry, followed along the trajectory.
    pub descent_fraction: f64,
}

/// Why a stage stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StageExit {
    /// The solver reached one of its own termination conditions.
    Solver,
    /// The progress test fired: the stage was still descending, but too slowly to pay for.
    Stalled,
    /// The stage spent its iteration cap.
    Cap,
}

impl StageExit {
    /// The word used in reports and CSV columns.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Solver => "solver",
            Self::Stalled => "stalled",
            Self::Cap => "cap",
        }
    }
}

/// One stage of the drive as it ran.
#[derive(Debug, Clone, PartialEq)]
pub struct BendStageRow {
    /// Cage stiffness as a multiple of the assembled value.
    pub scale: f64,
    /// Cage stiffness the stage ran at, pN/nm - the median over the scaled edges.
    pub k_cage: f64,
    /// Iterations the stage used.
    pub n_iter: usize,
    /// Iterations it was allowed.
    pub maxiter: usize,
    /// Energy at the stage's end, under the SCALED cage - not comparable with the final
    /// energy, nor with another stage's.
    pub energy: f64,
    /// Reduced gradient infinity norm at the stage's end.
    pub grad_inf: f64,
    /// How the stage's relax ended.
    pub termination: crate::model::Termination,
    /// Domain pose at the stage's end. The stage is judged on this, not on its energy.
    pub pose: crate::analysis::report::DomainPose,
    /// What the bend block came to.
    pub shape: BendShape,
    /// Why the stage stopped.
    pub exit: StageExit,
    /// Wall seconds spent in this stage's solve, excluding the pose measurement after it.
    pub wall_s: f64,
    /// Energy drop per iteration over the stage's FIRST block, and over its LAST - the
    /// two numbers the progress test compares.
    pub rate_first: f64,
    /// Energy drop per iteration over the last block run.
    pub rate_last: f64,
    /// Every progress block, in order. Empty when blocking is off.
    pub trace: Vec<BendBlockRow>,
}

/// What the domain-bend drive did.
#[derive(Debug, Clone, PartialEq)]
pub struct BendStageReport {
    /// Domains the reduced solve moved as rigid bodies.
    pub n_dom: usize,
    /// Helical stacks those domains were built from, each carrying two bend parameters.
    pub n_stack: usize,
    /// Unpaired nucleotides bound to a domain.
    pub n_bound: usize,
    /// Unpaired nucleotides that kept three coordinates.
    pub n_loose: usize,
    /// Length of the reduced parameter vector.
    pub n_param: usize,
    /// What the attachment pass did.
    pub attach: AttachReport,
    /// Cage edges the schedule scaled.
    pub n_cage_edges: usize,
    /// Reduced gradient infinity norm at the BUILT pose, per block:
    /// `(domain, stack bend, loose nucleotide)`. A drive that cannot rotate anything
    /// shows here as a domain block orders of magnitude under the others.
    pub grad_split_built: (f64, f64, f64),
    /// Reduced gradient infinity norm at the BUILT pose over FOUR blocks - domain
    /// rotation, domain translation, stack bend, loose nucleotide - before and after
    /// [`DomainBendModel::domain_scales`]. The rotation block is separated from the
    /// translation block here because the preconditioner scales only the rotations, and a
    /// domain entry attained by a translation hides the whole effect. Recorded whether or
    /// not the preconditioner is on, so both arms carry the same measurement.
    pub grad_blocks_built: [f64; 4],
    /// The same four norms after the scales are applied.
    pub grad_blocks_scaled: [f64; 4],
    /// Copies carrying six rigid parameters of their own. `0` without a copy partition,
    /// which is every single-copy design.
    pub n_copy: usize,
    /// Copy-block reduced gradient infinity norm at the BUILT pose, as
    /// `[rot, tra, rot_scaled, tra_scaled]`. Held apart from the four blocks above so a
    /// design with no copy block reads unchanged.
    pub grad_copy_built: [f64; 4],
    /// `|S g_q|_2 / |g_cart|_2` at the built geometry: how much of the Cartesian descent
    /// available there lies along the collective coordinates, on a common nm footing.
    /// A trajectory quantity, not a design label - see `docs/term_reference.md`.
    pub descent_fraction_built: f64,
    /// Energy at the built geometry on the caller's own model, pN*nm.
    pub energy_built: f64,
    /// Domain pose at the built geometry.
    pub pose_built: crate::analysis::report::DomainPose,
    /// Stages taken, in order.
    pub stages: Vec<BendStageRow>,
    /// Energy of the handed-off pose on the caller's own model at its assembled
    /// stiffness - the same function as `energy_built`, so the pair is comparable.
    pub energy_handoff: f64,
    /// Whether that pose was handed on. `false` means the built geometry was.
    pub accepted: bool,
    /// Largest absolute difference between the caller's cage stiffnesses before the drive
    /// and after it. Must be 0: the schedule runs on a COPY, so no scaled stiffness can
    /// reach the relax that follows.
    pub cage_k_drift: f64,
}

impl BendStageReport {
    /// The report lines: blocks, attachment, the gradient split, each stage, the handoff.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let mut out = vec![
            format!(
                "{} domain(s) from {} stack(s); {} bound + {} loose unpaired nt; {} parameters \
                 (6/domain + 2/stack + 3/loose)",
                self.n_dom, self.n_stack, self.n_bound, self.n_loose, self.n_param
            ),
            format!("attach            {}", self.attach.line()),
            format!(
                "reduced |g|_inf at built  domain {:.3e} | stack bend {:.3e} | loose nt {:.3e}",
                self.grad_split_built.0, self.grad_split_built.1, self.grad_split_built.2
            ),
            format!(
                "scaled |g|_inf at built   dom rot {:.3e} -> {:.3e} | dom tra {:.3e} | \
                 stack bend {:.3e} | loose nt {:.3e}  (block spread {:.2e} -> {:.2e})",
                self.grad_blocks_built[0],
                self.grad_blocks_scaled[0],
                self.grad_blocks_built[1],
                self.grad_blocks_built[2],
                self.grad_blocks_built[3],
                spread(&self.grad_blocks_built),
                spread(&self.grad_blocks_scaled)
            ),
            format!(
                "descent fraction  {:.4} of the Cartesian gradient lies in the reduced \
                 subspace at built",
                self.descent_fraction_built
            ),
        ];
        if self.n_copy > 0 {
            // The spread is recomputed with the copy block in it: a block the
            // preconditioner leaves decades from the others is the conditioning the
            // drive then spends its line searches on.
            let with =
                |b: [f64; 4], rot: f64, tra: f64| spread(&[b[0], b[1], b[2], b[3], rot, tra]);
            out.push(format!(
                "copy block        {} copy/copies, 6 parameters each; |g|_inf at built  rot \
                 {:.3e} -> {:.3e} | tra {:.3e} -> {:.3e}  (block spread including it {:.2e} \
                 -> {:.2e})",
                self.n_copy,
                self.grad_copy_built[0],
                self.grad_copy_built[2],
                self.grad_copy_built[1],
                self.grad_copy_built[3],
                with(self.grad_blocks_built, self.grad_copy_built[0], self.grad_copy_built[1]),
                with(self.grad_blocks_scaled, self.grad_copy_built[2], self.grad_copy_built[3])
            ));
        }
        out.push(format!("pose at built     {}", self.pose_built.compact()));
        for s in &self.stages {
            out.push(format!(
                "cage x{:<8.4} ({:>9.1} pN/nm) {:>7} / {} iteration(s) [{}]  E {:>16.3}  \
                 |g| {:.3e}  bend max {:.3} deg/bp, {} past the isometric limit",
                s.scale,
                s.k_cage,
                s.n_iter,
                s.maxiter,
                s.termination.as_str(),
                s.energy,
                s.grad_inf,
                s.shape.max_deg_per_bp,
                s.shape.n_at_limit
            ));
            out.push(format!(
                "    exit          {} at {} iteration(s) in {} block(s) over {:.2} s; \
                 energy drop per \
                 iteration {:.3e} -> {:.3e} ({:.4} of the opening rate); descent fraction \
                 {:.4} -> {:.4}",
                s.exit.as_str(),
                s.n_iter,
                s.trace.len(),
                s.wall_s,
                s.rate_first,
                s.rate_last,
                s.rate_last / s.rate_first,
                s.trace.first().map_or(f64::NAN, |b| b.descent_fraction),
                s.trace.last().map_or(f64::NAN, |b| b.descent_fraction)
            ));
            out.push(format!("  pose            {}", s.pose.compact()));
        }
        out.push(format!(
            "E {:.3} -> {:.3} on the assembled model{}; cage stiffness drift {:.3e}",
            self.energy_built,
            self.energy_handoff,
            if self.accepted { "" } else { "  REJECTED: built geometry handed on instead" },
            self.cage_k_drift
        ));
        out
    }
}

/// One stage of the drive, as `run_stage` ran it.
struct StageRun {
    res: RelaxResult,
    q: Vec<f64>,
    exit: StageExit,
    rate_first: f64,
    rate_last: f64,
    trace: Vec<BendBlockRow>,
}

/// Radius of gyration of every nucleotide, nm.
fn radius_of_gyration(pos: &Positions) -> f64 {
    let n = pos.len();
    if n == 0 {
        return f64::NAN;
    }
    let mut c = [0.0_f64; 3];
    for i in 0..n {
        let p = pos.row(i);
        for (a, ca) in c.iter_mut().enumerate() {
            *ca += p[a];
        }
    }
    for ca in &mut c {
        *ca /= n as f64;
    }
    let acc: f64 = (0..n)
        .map(|i| {
            let d = sub(pos.row(i), c);
            d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
        })
        .sum();
    (acc / n as f64).sqrt()
}

/// RMSD between two geometries of the same nucleotide set, nm. No superposition: both
/// come from the same reduced iterate, so a rigid-body fit would remove exactly the
/// motion the progress test is asking about.
fn rmsd_nm(a: &Positions, b: &Positions) -> f64 {
    let n = a.len().min(b.len());
    if n == 0 {
        return f64::NAN;
    }
    let acc: f64 = (0..n)
        .map(|i| {
            let d = sub(a.row(i), b.row(i));
            d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
        })
        .sum();
    (acc / n as f64).sqrt()
}

/// Watches a stage in flight and stops it once it stops paying for itself.
///
/// Every [`DOM_BEND_STAGE_BLOCK`] iterations it marks the energy, the gradient and the
/// geometry, and compares the block's energy drop per iteration against the rate the
/// stage opened at. `Control::Stop` ends the solve with no result, which is the
/// documented way to take a partial geometry: the iterate is not a minimum, and the
/// observer's own copy of it is what the stage hands on, labelled `stalled`.
struct StallWatch<'a> {
    model: &'a std::cell::RefCell<&'a mut DomainBendModel>,
    scales: &'a [f64],
    block: usize,
    frac: f64,
    e_mark: f64,
    n_mark: usize,
    pos_mark: Positions,
    z_mark: Vec<f64>,
    rate_first: f64,
    rate_last: f64,
    trace: Vec<BendBlockRow>,
}

impl lbfgs::Observer for StallWatch<'_> {
    fn on_iterate(&mut self, p: &lbfgs::Progress<'_>) -> lbfgs::Control {
        if p.n_iter < self.n_mark + self.block {
            return lbfgs::Control::Continue;
        }
        let span = p.n_iter - self.n_mark;
        let rate = (self.e_mark - p.energy) / span as f64;
        let q: Vec<f64> = p.x.iter().zip(self.scales).map(|(z, s)| z * s).collect();
        let pos = self.model.borrow().positions(&q);
        let frac = descent_fraction(&mut self.model.borrow_mut(), &q);
        self.trace.push(BendBlockRow {
            n_iter: p.n_iter,
            energy: p.energy,
            grad_inf: p.grad_inf,
            rmsd_nm: rmsd_nm(&pos, &self.pos_mark),
            rg_nm: radius_of_gyration(&pos),
            descent_fraction: frac,
        });
        if self.trace.len() == 1 {
            self.rate_first = rate;
        }
        self.rate_last = rate;
        self.e_mark = p.energy;
        self.n_mark = p.n_iter;
        self.pos_mark = pos;
        self.z_mark.copy_from_slice(p.x);
        // A non-positive opening rate leaves nothing to compare against, so the stage
        // runs on: one that opens flat may still be the one that turns the structure.
        if self.rate_first > 0.0 && rate < self.frac * self.rate_first {
            lbfgs::Control::Stop
        } else {
            lbfgs::Control::Continue
        }
    }
}

/// Run one stage, stopping early when its energy drop per iteration falls below
/// `stall_frac` of the rate the stage opened at.
///
/// Relative to the stage's own opening rate rather than absolute, because the stages
/// differ by four decades in energy and the designs by two in size, so no absolute rate
/// means the same thing on two of them. `stall_frac <= 0` runs the stage to its solver
/// termination or its cap, which is the unwatched behaviour.
fn run_stage(
    dm: &mut DomainBendModel,
    q_in: &[f64],
    maxiter: usize,
    block: usize,
    stall_frac: f64,
    precondition: bool,
) -> StageRun {
    let gtol = Options::default().gtol;
    if !(block > 0 && stall_frac > 0.0 && block < maxiter) {
        let (res, q) = relax_dombend_q(dm, Some(q_in), gtol, maxiter, precondition);
        let exit = if res.n_iter >= maxiter { StageExit::Cap } else { StageExit::Solver };
        return StageRun { res, q, exit, rate_first: f64::NAN, rate_last: f64::NAN, trace: vec![] };
    }
    let q0 = q_in.to_vec();
    let s = if precondition { dm.domain_scales() } else { vec![1.0; dm.n_param()] };
    let z0: Vec<f64> = q0.iter().zip(&s).map(|(q, s)| q / s).collect();
    let opt = Options {
        gtol,
        ftol: 1.0e-16,
        maxcor: 30,
        maxiter,
        maxfun: maxiter * 2,
        ..Options::default()
    };
    let e0 = dm.energy_gradient(&q0).0;
    let pos0 = dm.positions(&q0);
    // The reborrow lives only as long as this block, so `dm` is usable again after it.
    let cell = std::cell::RefCell::new(&mut *dm);
    let (z, n_iter, n_fev, exit, msg, ok, rate_first, rate_last, trace) = {
        let mut watch = StallWatch {
            model: &cell,
            scales: &s,
            block,
            frac: stall_frac,
            e_mark: e0,
            n_mark: 0,
            pos_mark: pos0,
            z_mark: z0.clone(),
            rate_first: f64::NAN,
            rate_last: f64::NAN,
            trace: Vec::new(),
        };
        let mut work = q0.clone();
        let out = lbfgs::minimize_observed(
            |z: &[f64], g: &mut [f64]| {
                for ((w, zi), si) in work.iter_mut().zip(z).zip(&s) {
                    *w = zi * si;
                }
                let (e, gg) = cell.borrow_mut().energy_gradient(&work);
                for ((gi, ggi), si) in g.iter_mut().zip(&gg).zip(&s) {
                    *gi = ggi * si;
                }
                e
            },
            &z0,
            &opt,
            &mut watch,
        );
        let (z, n_iter, n_fev, exit, msg, ok) = match out {
            lbfgs::Outcome::Completed(r) => {
                let hit = r.n_iter >= maxiter;
                let e = if hit { StageExit::Cap } else { StageExit::Solver };
                (r.x, r.n_iter, r.n_fev, e, r.exit.message(), r.exit.success())
            }
            lbfgs::Outcome::Cancelled { n_iter, n_fev } => (
                watch.z_mark.clone(),
                n_iter,
                n_fev,
                StageExit::Stalled,
                "STOP: STAGE PROGRESS BELOW THE DRIVE'S OWN RATE TEST",
                false,
            ),
        };
        let StallWatch { rate_first, rate_last, trace, .. } = watch;
        (z, n_iter, n_fev, exit, msg, ok, rate_first, rate_last, trace)
    };
    let q: Vec<f64> = z.iter().zip(&s).map(|(z, s)| z * s).collect();
    let (e, g) = cell.borrow_mut().energy_gradient(&q);
    let pos = cell.borrow().positions(&q);
    let grad_inf = g.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    // A stalled stage is a bounded stop short of a minimum, which is what iteration_cap
    // already means; `exit` says which bound it was.
    let termination = if exit == StageExit::Stalled {
        crate::model::Termination::IterationCap
    } else {
        crate::model::Termination::classify(exit == StageExit::Cap, msg, ok, Some(grad_inf))
    };
    let res = RelaxResult {
        ok,
        pos,
        energy: e,
        energy0: e0,
        grad_norm: grad_inf,
        grad_norm0: f64::NAN,
        n_iter,
        n_fev,
        message: msg,
        termination,
        stalled: exit == StageExit::Stalled,
        per_vertex_energy: None,
    };
    StageRun { res, q, exit, rate_first, rate_last, trace }
}

/// Ratio of the largest to the smallest block norm - the conditioning the
/// preconditioner exists to remove. Zero blocks are skipped, so an empty block does not
/// report an infinite spread.
fn spread(v: &[f64]) -> f64 {
    let lo = v.iter().filter(|x| **x > 0.0).fold(f64::INFINITY, |m, x| m.min(*x));
    let hi = v.iter().fold(0.0_f64, |m, x| m.max(*x));
    if lo.is_finite() && lo > 0.0 {
        hi / lo
    } else {
        f64::NAN
    }
}

/// Fraction of the Cartesian descent at one configuration that lies in the reduced
/// subspace, `|S g_q|_2 / |g_cart|_2`.
///
/// The reduced problem minimises the SAME energy over a subspace of the Cartesian one, so
/// its gradient is the Cartesian gradient contracted with the subspace's own directions.
/// Scaling by [`DomainBendModel::domain_scales`] puts those directions on a common nm
/// footing, which is what makes the ratio a number rather than a mixture of units. The
/// scale columns are not orthonormalised, so this is a scale-consistent measure of the
/// collective descent available and not exactly the cosine of a subspace angle.
fn descent_fraction(model: &mut DomainBendModel, q: &[f64]) -> f64 {
    let pos = model.positions(q);
    let cart = model.elastic.energy_gradient(&pos).1;
    let g = model.energy_gradient(q).1;
    let s = model.domain_scales();
    let red: f64 = g.iter().zip(&s).map(|(g, s)| (g * s) * (g * s)).sum::<f64>().sqrt();
    let full: f64 = cart.iter().map(|v| v * v).sum::<f64>().sqrt();
    if full > 0.0 {
        red / full
    } else {
        f64::NAN
    }
}

/// Reduced gradient infinity norm over four blocks: domain rotation, domain translation,
/// stack bend, loose nucleotide. `scales` is applied componentwise first, so passing all
/// ones gives the unscaled reading.
fn grad_blocks(model: &mut DomainBendModel, q: &[f64], scales: &[f64]) -> [f64; 4] {
    let (nd, bo, lo, co) =
        (model.n_dom(), model.bend_offset(), model.loose_offset(), model.copy_offset());
    let g: Vec<f64> = model.energy_gradient(q).1.iter().zip(scales).map(|(g, s)| g * s).collect();
    let inf = |s: &[f64]| s.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut out = [0.0_f64; 4];
    for d in 0..nd {
        out[0] = out[0].max(inf(&g[6 * d..6 * d + 3]));
        out[1] = out[1].max(inf(&g[6 * d + 3..6 * d + 6]));
    }
    out[2] = inf(&g[bo..lo]);
    out[3] = inf(&g[lo..co]);
    out
}

/// Reduced gradient infinity norm over the copy block: `(rotation, translation)`.
///
/// Reported apart from the four above so that a single-copy design, which has no copy
/// block, reads exactly as it did before the block existed.
fn grad_copy(model: &mut DomainBendModel, q: &[f64], scales: &[f64]) -> (f64, f64) {
    let (co, nc) = (model.copy_offset(), model.n_copy());
    let g: Vec<f64> = model.energy_gradient(q).1.iter().zip(scales).map(|(g, s)| g * s).collect();
    let inf = |s: &[f64]| s.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let (mut rot, mut tra) = (0.0_f64, 0.0_f64);
    for c in 0..nc {
        rot = rot.max(inf(&g[co + 6 * c..co + 6 * c + 3]));
        tra = tra.max(inf(&g[co + 6 * c + 3..co + 6 * c + 6]));
    }
    (rot, tra)
}

/// Reduced gradient infinity norm over each of the three blocks.
fn grad_split(model: &mut DomainBendModel, q: &[f64]) -> (f64, f64, f64) {
    let (bo, lo, co) = (model.bend_offset(), model.loose_offset(), model.copy_offset());
    let g = model.energy_gradient(q).1;
    let inf = |s: &[f64]| s.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    (inf(&g[..bo]), inf(&g[bo..lo]), inf(&g[lo..co]))
}

/// Run the domain-bend drive over a cage schedule and return the geometry to hand the
/// fold.
///
/// The schedule runs on a CLONE of `model`, so no scaled stiffness can survive into the
/// relax that follows; [`BendStageReport::cage_k_drift`] is the assertion of that and is
/// measured on the caller's model either side of the call. `schedule`'s last entry is the
/// assembled stiffness, so the handoff is never taken from a scaled cage.
///
/// A pose whose energy is not finite, or is above the built energy on the caller's own
/// model, is refused and `pos_built` returned - the reduced problem is a restriction of
/// the full one, so it cannot legitimately end above where it started.
///
/// # Errors
/// Propagates [`build_domain_bend`].
#[allow(clippy::too_many_arguments)]
pub fn dombend_positions(
    model: &mut ElasticModel,
    segments: &[Vec<(usize, usize)>],
    groups: &[Vec<usize>],
    pos_built: &Positions,
    edges: &[(usize, usize)],
    edge_class: &[crate::io::elastic_build::EdgeClass],
    travelling_nt: &std::collections::BTreeSet<usize>,
    copies: &[Vec<usize>],
    cage_edges: &[usize],
    schedule: &[f64],
    maxiter: usize,
    block: usize,
    stall_frac: f64,
    precondition: bool,
    pose_domains: &[Vec<usize>],
    pose_source: crate::analysis::report::PoseDomainSource,
) -> crate::Result<(Positions, BendStageReport)> {
    use crate::analysis::report::domain_pose;
    let energy_built = model.energy_gradient_full(pos_built, false, false).energy;
    let k_before: Vec<f64> = cage_edges.iter().map(|&i| model.stretch.k_edge[i]).collect();

    let (mut dm, attach) = build_domain_bend(
        model.clone(),
        segments,
        groups,
        pos_built,
        edges,
        edge_class,
        travelling_nt,
        copies,
    )?;
    let q0 = dm.zero_params();
    let grad_split_built = grad_split(&mut dm, &q0);
    let sc = dm.domain_scales();
    let ones = vec![1.0; dm.n_param()];
    let grad_blocks_built = grad_blocks(&mut dm, &q0, &ones);
    let grad_blocks_scaled = grad_blocks(&mut dm, &q0, &sc);
    let (copy_rot, copy_tra) = grad_copy(&mut dm, &q0, &ones);
    let (copy_rot_s, copy_tra_s) = grad_copy(&mut dm, &q0, &sc);
    let grad_copy_built = [copy_rot, copy_tra, copy_rot_s, copy_tra_s];
    let descent_fraction_built = descent_fraction(&mut dm, &q0);

    let mut stages: Vec<BendStageRow> = Vec::new();
    let mut q = dm.zero_params();
    let mut pos = pos_built.clone();
    for &scale in schedule {
        for (j, &i) in cage_edges.iter().enumerate() {
            dm.elastic.stretch.k_edge[i] = k_before[j] * scale;
        }
        // Warm start in the SAME reduced coordinates: the ITERATE is carried over, not
        // just the coordinates, since restarting from zero would discard the pose.
        let t_stage = std::time::Instant::now();
        let run = run_stage(&mut dm, &q, maxiter, block, stall_frac, precondition);
        let wall_s = t_stage.elapsed().as_secs_f64();
        q = run.q;
        pos = run.res.pos.clone();
        let mut ks: Vec<f64> = cage_edges.iter().map(|&i| dm.elastic.stretch.k_edge[i]).collect();
        ks.sort_by(f64::total_cmp);
        stages.push(BendStageRow {
            scale,
            k_cage: ks.get(ks.len() / 2).copied().unwrap_or(f64::NAN),
            n_iter: run.res.n_iter,
            maxiter,
            energy: run.res.energy,
            grad_inf: run.res.grad_norm,
            termination: run.res.termination,
            pose: domain_pose(&pos, pose_domains, pose_source),
            shape: dm.shape(&q),
            exit: run.exit,
            wall_s,
            rate_first: run.rate_first,
            rate_last: run.rate_last,
            trace: run.trace,
        });
    }

    let energy_handoff = model.energy_gradient_full(&pos, false, false).energy;
    let accepted = energy_handoff.is_finite() && energy_handoff <= energy_built;
    let cage_k_drift = cage_edges
        .iter()
        .zip(&k_before)
        .map(|(&i, &k)| (model.stretch.k_edge[i] - k).abs())
        .fold(0.0_f64, f64::max);
    let report = BendStageReport {
        n_dom: dm.n_dom(),
        n_stack: dm.n_stack(),
        n_bound: dm.n_bound(),
        n_loose: dm.n_loose(),
        n_param: dm.n_param(),
        attach,
        n_cage_edges: cage_edges.len(),
        grad_split_built,
        grad_blocks_built,
        grad_blocks_scaled,
        n_copy: dm.n_copy(),
        grad_copy_built,
        descent_fraction_built,
        energy_built,
        pose_built: domain_pose(pos_built, pose_domains, pose_source),
        stages,
        energy_handoff,
        accepted,
        cage_k_drift,
    };
    Ok((if accepted { pos } else { pos_built.clone() }, report))
}

/// Iteration budget of the bending polish when a config does not set one.
///
/// Upstream's own `bend_after` default. Unlike the drive's per-stage cap this one is a
/// budget rather than a formality: the stage carries `8` parameters per stack against the
/// drive's `6` per domain, so it has more directions to search. A stage that spends it is
/// labelled `iteration_cap` and reported as such.
pub const BEND_POLISH_MAXITER: usize = 60_000;

/// What the bending polish did.
#[derive(Debug, Clone, PartialEq)]
pub struct PolishReport {
    /// Helical stacks, each carrying six rigid parameters and two of bend.
    pub n_stack: usize,
    /// Unpaired nucleotides keeping three coordinates - here, all of them.
    pub n_loose: usize,
    /// Length of the reduced parameter vector.
    pub n_param: usize,
    /// Reduced gradient infinity norm at the INCOMING geometry, per block:
    /// `(stack rigid, stack bend, loose nucleotide)`. The block that dominates is the one
    /// the stage has room to move.
    pub grad_split_in: (f64, f64, f64),
    /// Energy of the incoming geometry on the caller's own model, pN*nm.
    pub energy_in: f64,
    /// Energy of the polished geometry on that same model, so the pair is comparable.
    pub energy_out: f64,
    /// Iterations the stage used.
    pub n_iter: usize,
    /// Iterations it was allowed.
    pub maxiter: usize,
    /// Reduced gradient infinity norm at the stage's end.
    pub grad_inf: f64,
    /// How the stage's relax ended.
    pub termination: crate::model::Termination,
    /// What the bend block came to.
    pub shape: BendShape,
    /// RMS displacement from the incoming geometry, without superposition, nm.
    pub rmsd_nm: f64,
    /// Whether the polished geometry was handed on. `false` means the incoming one was.
    pub accepted: bool,
}

impl PolishReport {
    /// The report lines: blocks, the gradient split, the relax, the handoff.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        vec![
            format!(
                "{} stack(s), {} loose unpaired nt; {} parameters (6+2/stack + 3/loose)",
                self.n_stack, self.n_loose, self.n_param
            ),
            format!(
                "reduced |g|_inf in   rigid {:.3e} | stack bend {:.3e} | loose nt {:.3e}",
                self.grad_split_in.0, self.grad_split_in.1, self.grad_split_in.2
            ),
            format!(
                "{:>7} / {} iteration(s) [{}]  |g| {:.3e}  bend max {:.3} deg/bp, {} past the \
                 isometric limit; moved {:.4} nm RMS",
                self.n_iter,
                self.maxiter,
                self.termination.as_str(),
                self.grad_inf,
                self.shape.max_deg_per_bp,
                self.shape.n_at_limit,
                self.rmsd_nm
            ),
            format!(
                "E {:.3} -> {:.3} on the assembled model{}",
                self.energy_in,
                self.energy_out,
                if self.accepted { "" } else { "  REJECTED: incoming geometry handed on instead" }
            ),
        ]
    }
}

/// Relax the incoming geometry over per-stack rigid-plus-bend coordinates.
///
/// Upstream's `bend_after` hand-off. The reduced coordinates are a restriction of the full
/// Cartesian problem, so this cannot reach a configuration a Cartesian relax could not -
/// what it changes is the conditioning: one bend parameter moves a whole helix coherently,
/// where the Cartesian problem has to assemble the same motion out of thousands of site
/// displacements and stalls before it does.
///
/// Runs on a CLONE of `model`, so the relax that follows sees exactly the stiffnesses the
/// assembly wrote. A polished geometry whose energy is not finite, or is above the
/// incoming one on the caller's own model, is refused and `pos_in` returned.
///
/// # Errors
/// Propagates [`build_bendable`].
pub fn polish_positions(
    model: &mut ElasticModel,
    segments: &[Vec<(usize, usize)>],
    pos_in: &Positions,
    maxiter: usize,
    precondition: bool,
) -> crate::Result<(Positions, PolishReport)> {
    let energy_in = model.energy_gradient_full(pos_in, false, false).energy;
    let mut bm = build_bendable(model.clone(), segments, pos_in)?;
    let q0 = bm.zero_params();
    let grad_split_in = grad_split(&mut bm, &q0);
    let (res, q) =
        relax_dombend_q(&mut bm, Some(&q0), Options::default().gtol, maxiter, precondition);
    let energy_out = model.energy_gradient_full(&res.pos, false, false).energy;
    let accepted = energy_out.is_finite() && energy_out <= energy_in;
    let mut acc = 0.0;
    for i in 0..pos_in.len() {
        let d = sub(res.pos.row(i), pos_in.row(i));
        acc += d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    }
    let rmsd_nm = (acc / pos_in.len() as f64).sqrt();
    let report = PolishReport {
        n_stack: bm.n_stack(),
        n_loose: bm.n_loose(),
        n_param: bm.n_param(),
        grad_split_in,
        energy_in,
        energy_out,
        n_iter: res.n_iter,
        maxiter,
        grad_inf: res.grad_norm,
        termination: res.termination,
        shape: bm.shape(&q),
        rmsd_nm,
        accepted,
    };
    Ok((if accepted { res.pos } else { pos_in.clone() }, report))
}

#[cfg(test)]
#[path = "../tests/solve_dombend.rs"]
mod tests;
