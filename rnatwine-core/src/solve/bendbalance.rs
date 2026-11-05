//! Restrains the bend imbalance between a kissing loop's two flanking stems.
//!
//! Only the DIFFERENCE between the stems' angles to the through-motif chord is
//! restrained, so a design whose overall layout curves is not fought.
//!
//! Signal: s = u1·c + u2·c, zero for a symmetric bend.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{dot, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;

/// Base-pair steps inward from a stem's terminal pair, used to define that
/// stem's seam direction.
///
/// A stem shorter than this is skipped rather than measured.
pub const NSTEP: usize = 4;

/// Target signed imbalance.
pub const BEND_TARGET: f64 = 0.0;

/// Stiffness, pN·nm per unit of `s`.
///
/// Calibrated by sweep, not derived — too low stretches bonds at the KL-stem
/// interface, too high over-deforms the backbone.
pub const K_BEND_BALANCE: f64 = 8.0e4;

/// Two nucleotides whose midpoint defines one end of a stem direction.
pub type AnchorPair = (usize, usize);

/// One stem's `(terminal pair, inward pair)` anchors at a seam.
pub type StemAnchor = (AnchorPair, AnchorPair);

/// One KL's bend-balance site.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BendSite {
    /// The KL's assignment key.
    pub key: String,
    /// First flanking stem's anchors.
    pub a1: StemAnchor,
    /// Second flanking stem's anchors.
    pub a2: StemAnchor,
}

/// Per KL, the two `(terminal pair, inward pair)` anchor pairs flanking the motif.
///
/// A KL whose flanking stem is shorter than `nstep` is omitted rather than guessed.
#[must_use]
pub fn bend_sites(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
    nstep: usize,
) -> Vec<BendSite> {
    let _ = pos; // The site search is purely topological.
    let mut own: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for (si, sg) in segments.iter().enumerate() {
        for &(a, b) in sg {
            own.insert(a, si);
            own.insert(b, si);
        }
    }
    let mut prs: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for &(a, b) in pairs {
        prs.insert(a, b);
        prs.insert(b, a);
    }

    let mut out = Vec::new();
    for kl in kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let mut anc: Vec<StemAnchor> = Vec::new();
        let mut ok = true;
        // The two runs are the two strands of the loop; only the minimum index of
        // each run is used.
        for run in [kl.pairs.iter().map(|&(a, _)| a).min(), kl.pairs.iter().map(|&(_, b)| b).min()]
        {
            let Some(start) = run else {
                ok = false;
                break;
            };
            // Walks outward (decreasing index) for a paired nucleotide inside a segment; index 0 terminates the walk but is still tested.
            let mut i = start as i64 - 1;
            while i > 0 && (!prs.contains_key(&(i as usize)) || !own.contains_key(&(i as usize))) {
                i -= 1;
            }
            if i < 0 {
                ok = false;
                break;
            }
            let iu = i as usize;
            let (Some(&si), Some(&pi)) = (own.get(&iu), prs.get(&iu)) else {
                ok = false;
                break;
            };
            // Orders pairs by closeness to the seam (closer member of each pair), takes the nstep-th as the inward anchor.
            let mut seg = segments[si].clone();
            seg.sort_by_key(|&(a, b)| a.abs_diff(iu).min(b.abs_diff(iu)));
            if seg.len() <= nstep {
                ok = false;
                break;
            }
            anc.push(((iu, pi), seg[nstep]));
        }
        if ok && anc.len() == 2 {
            out.push(BendSite { key: kl.key.clone(), a1: anc[0], a2: anc[1] });
        }
    }
    out
}

/// Length, nm, at and below which a bend-balance site's signal is not determined: either stem
/// direction (between its two anchor midpoints) or the chord between the stems. Twist's
/// threshold ([`crate::solve::twist::TWIST_COND_LO_NM`]), read through its taper.
pub const BEND_BALANCE_COND_LO_NM: f64 = crate::solve::twist::TWIST_COND_LO_NM;

/// Length, nm, at and above which the site is fully determined
/// ([`crate::solve::twist::TWIST_COND_HI_NM`]).
pub const BEND_BALANCE_COND_HI_NM: f64 = crate::solve::twist::TWIST_COND_HI_NM;

/// Harmonic restraint on the signed bend imbalance across each KL; a site whose vectors have
/// collapsed fades toward its worst case ([`BendBalanceTerm::e_max`]).
///
/// The gradient is analytic and finite-difference exact.
#[derive(Debug, Clone, PartialEq)]
pub struct BendBalanceTerm {
    /// The sites, in order.
    pub sites: Vec<BendSite>,
    /// Stiffness, pN·nm per unit of `s`.
    pub k: f64,
    /// Target imbalance.
    pub target: f64,
}

/// The intermediate quantities [`BendBalanceTerm::signal`] computes.
#[derive(Debug, Clone, Copy)]
struct Signal {
    s: f64,
    u1: Vec3,
    u2: Vec3,
    ch: Vec3,
    n1: f64,
    n2: f64,
    nc: f64,
}

impl BendBalanceTerm {
    /// Build the term.
    #[must_use]
    pub fn new(sites: Vec<BendSite>, k: f64, target: f64) -> Self {
        Self { sites, k, target }
    }

    /// Number of sites.
    #[must_use]
    pub fn len(&self) -> usize {
        self.sites.len()
    }

    /// True when no site is restrained.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    /// `unit(v)` and `|v|`, zero for vectors shorter than 1e-12.
    fn unit(v: Vec3) -> (Vec3, f64) {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n < 1e-12 {
            return ([0.0, 0.0, 0.0], 0.0);
        }
        ([v[0] / n, v[1] / n, v[2] / n], n)
    }

    /// The signed imbalance `s = u1·c + u2·c` and its intermediates.
    ///
    /// Returns `None` when any vector is shorter than 1e-9 (degenerate geometry).
    fn signal(&self, pos: &Positions, site: &BendSite) -> Option<Signal> {
        let mid = |a: usize, b: usize| -> Vec3 {
            let (x, y) = (pos.row(a), pos.row(b));
            [0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1]), 0.5 * (x[2] + y[2])]
        };
        let p1 = mid(site.a1.0 .0, site.a1.0 .1);
        let q1 = mid(site.a1.1 .0, site.a1.1 .1);
        let p2 = mid(site.a2.0 .0, site.a2.0 .1);
        let q2 = mid(site.a2.1 .0, site.a2.1 .1);
        let (u1, n1) = Self::unit([p1[0] - q1[0], p1[1] - q1[1], p1[2] - q1[2]]);
        let (u2, n2) = Self::unit([p2[0] - q2[0], p2[1] - q2[1], p2[2] - q2[2]]);
        let (ch, nc) = Self::unit([p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]]);
        if n1.min(n2).min(nc) < 1e-9 {
            return None;
        }
        Some(Signal { s: dot(u1, ch) + dot(u2, ch), u1, u2, ch, n1, n2, nc })
    }

    /// A site's worst-case energy: the signal `u1 . c + u2 . c` spans `[-2, 2]`, so at most
    /// `2 + |target|` from its target. A site whose stem directions or chord are shorter than
    /// [`BEND_BALANCE_COND_LO_NM`] is priced here: a degenerate reading is a barrier, never an
    /// escape.
    #[must_use]
    pub fn e_max(&self) -> f64 {
        let r = 2.0 + self.target.abs();
        0.5 * self.k * r * r
    }

    /// Per-KL signed imbalance, for reporting.
    ///
    /// A degenerate site reports `NaN`, not zero (zero would read as balanced).
    #[must_use]
    pub fn imbalances(&self, pos: &Positions) -> Vec<(String, f64)> {
        self.sites
            .iter()
            .map(|st| (st.key.clone(), self.signal(pos, st).map_or(f64::NAN, |g| g.s)))
            .collect()
    }

    /// Energy and gradient.
    ///
    /// Each midpoint gets half the vector derivative (d(midpoint)/d(member) = 1/2).
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// [`Self::energy_gradient`], writing the gradient into a zeroed `3N` buffer `g` (the
    /// [`crate::solve::Term`] contract) instead of allocating one.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let mut e = 0.0;
        let e_max = self.e_max();
        for st in &self.sites {
            let Some(sig) = self.signal(pos, st) else {
                // A vector collapsed: the worst case, no force.
                e += e_max;
                continue;
            };
            // Each vector's length conditions the signal: a site whose stem direction or chord
            // has collapsed fades toward its worst case, `W E + (1 - W) e_max`.
            let (t1, dt1) = crate::solve::twist::cond_taper(sig.n1);
            let (t2, dt2) = crate::solve::twist::cond_taper(sig.n2);
            let (tc, dtc) = crate::solve::twist::cond_taper(sig.nc);
            let wc = t1 * t2 * tc;
            if wc == 0.0 {
                e += e_max;
                continue;
            }
            let r = sig.s - self.target;
            let e0 = 0.5 * self.k * r * r;
            let w = if wc == 1.0 {
                e += e0;
                self.k * r
            } else {
                e += wc * e0 + (1.0 - wc) * e_max;
                let de_dw = e0 - e_max;
                // d|P - Q| = u . d(P - Q); each midpoint takes half on each of its two members.
                let ((p1a, p1b), (q1a, q1b)) = st.a1;
                let ((p2a, p2b), (q2a, q2b)) = st.a2;
                let terms = [
                    (de_dw * dt1 * t2 * tc, sig.u1, [p1a, p1b], [q1a, q1b]),
                    (de_dw * t1 * dt2 * tc, sig.u2, [p2a, p2b], [q2a, q2b]),
                    (de_dw * t1 * t2 * dtc, sig.ch, [p2a, p2b], [p1a, p1b]),
                ];
                for (c, u, plus, minus) in terms {
                    if c == 0.0 {
                        continue;
                    }
                    for i in plus {
                        for d in 0..3 {
                            g[i * 3 + d] += 0.5 * c * u[d];
                        }
                    }
                    for i in minus {
                        for d in 0..3 {
                            g[i * 3 + d] -= 0.5 * c * u[d];
                        }
                    }
                }
                wc * self.k * r
            };

            // d(u·c)/du projected off u (the unit-vector derivative), and the
            // matching term for the chord.
            let proj = |v: Vec3, along: Vec3, n: f64| -> Vec3 {
                let d = dot(along, v);
                [(along[0] - d * v[0]) / n, (along[1] - d * v[1]) / n, (along[2] - d * v[2]) / n]
            };
            let du1 = proj(sig.u1, sig.ch, sig.n1);
            let du2 = proj(sig.u2, sig.ch, sig.n2);
            // dch = ((u1 - (u1·c) c) + (u2 - (u2·c) c)) / nc
            let d1 = dot(sig.u1, sig.ch);
            let d2 = dot(sig.u2, sig.ch);
            let dch = [
                ((sig.u1[0] - d1 * sig.ch[0]) + (sig.u2[0] - d2 * sig.ch[0])) / sig.nc,
                ((sig.u1[1] - d1 * sig.ch[1]) + (sig.u2[1] - d2 * sig.ch[1])) / sig.nc,
                ((sig.u1[2] - d1 * sig.ch[2]) + (sig.u2[2] - d2 * sig.ch[2])) / sig.nc,
            ];

            let ((p1a, p1b), (q1a, q1b)) = st.a1;
            let ((p2a, p2b), (q2a, q2b)) = st.a2;
            // u1 = unit(P1 - Q1): P1's members get +du1/2 each, Q1's get -du1/2
            for i in [p1a, p1b] {
                for d in 0..3 {
                    g[i * 3 + d] += 0.5 * w * du1[d];
                }
            }
            for i in [q1a, q1b] {
                for d in 0..3 {
                    g[i * 3 + d] -= 0.5 * w * du1[d];
                }
            }
            for i in [p2a, p2b] {
                for d in 0..3 {
                    g[i * 3 + d] += 0.5 * w * du2[d];
                }
            }
            for i in [q2a, q2b] {
                for d in 0..3 {
                    g[i * 3 + d] -= 0.5 * w * du2[d];
                }
            }
            // ch = unit(P2 - P1)
            for i in [p2a, p2b] {
                for d in 0..3 {
                    g[i * 3 + d] += 0.5 * w * dch[d];
                }
            }
            for i in [p1a, p1b] {
                for d in 0..3 {
                    g[i * 3 + d] -= 0.5 * w * dch[d];
                }
            }
        }
        e
    }
}

impl BendBalanceTerm {
    /// Sites at a conditioning barrier ([`crate::solve::barrier`]): a stem direction or the
    /// chord under [`BEND_BALANCE_COND_HI_NM`].
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new("bend_balance");
        let hi = BEND_BALANCE_COND_HI_NM;
        let mid = |a: usize, b: usize| -> Vec3 {
            let (x, y) = (pos.row(a), pos.row(b));
            [0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1]), 0.5 * (x[2] + y[2])]
        };
        let d = |a: Vec3, b: Vec3| Self::unit([a[0] - b[0], a[1] - b[1], a[2] - b[2]]).1;
        for st in &self.sites {
            let p1 = mid(st.a1.0 .0, st.a1.0 .1);
            let q1 = mid(st.a1.1 .0, st.a1.1 .1);
            let p2 = mid(st.a2.0 .0, st.a2.0 .1);
            let q2 = mid(st.a2.1 .0, st.a2.1 .1);
            t.record(&[
                ("stem_dir_nm", d(p1, q1), hi),
                ("stem_dir_nm", d(p2, q2), hi),
                ("chord_nm", d(p2, p1), hi),
            ]);
        }
        t.finish()
    }
}

impl crate::solve::Term for BendBalanceTerm {
    fn name(&self) -> &'static str {
        "bend_balance"
    }

    fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        BendBalanceTerm::barrier(self, pos)
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
        for st in &self.sites {
            let ((p1a, p1b), (q1a, q1b)) = st.a1;
            let ((p2a, p2b), (q2a, q2b)) = st.a2;
            out.push(vec![p1a, p1b, q1a, q1b, p2a, p2b, q2a, q2b]);
        }
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

// The long bond at the KL-stem seam comes from the flank release plus linker rest length, not this term - do not "fix" it here; see solve::kllinker.

#[cfg(test)]
#[path = "../tests/solve_bendbalance.rs"]
mod tests;
