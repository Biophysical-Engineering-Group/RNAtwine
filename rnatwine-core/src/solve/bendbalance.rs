//! Bend-imbalance restraint across a rigid kissing loop.
//!
//! Ported from Python `solve/bendbalance.py`. Owned by the **KL terms** track.
//!
//! # What it restrains, and what it deliberately leaves free
//!
//! Only the **DIFFERENCE** between the two flanking stems' angles to the
//! through-motif chord. The total bend of the helix stays free, so a design whose
//! layout genuinely curves is not fought — the term says "if this helix bends,
//! bend it symmetrically about the loop", not "keep this helix straight".
//!
//! The signal is `s = u1·c + u2·c`, where `u1` and `u2` are the two stems'
//! directions at the seam and `c` is the chord between the two terminal pairs.
//! `u2` points outward the other way, so a symmetric bend gives `s = 0` and the
//! two terms cancel; an asymmetric one does not.
//!
//! # Target zero is measured, not assumed
//!
//! [`BEND_TARGET`] is **0.0**, measured over 14 KL sites in deposits 7ptl / 7ptk /
//! 7ptq: per-structure means +0.014, +0.014, -0.050 with sd 0.064-0.081. So the
//! deposits do hold this symmetric, and the residual spread is what sets how hard
//! it is worth restraining — see [`K_BEND_BALANCE`].
//!
//! # It is a large energy contributor, by design
//!
//! At the adopted stiffness this term carries **18600 of origami_plus2's** built
//! energy and **22522 of the nanopore's**. That is not a misconfiguration: both
//! designs arrive from the exporter with markedly asymmetric seams, and pricing
//! that is the term's whole purpose. A port that reads a small number here has
//! built the wrong sites.

use crate::geom::{dot, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;

/// Base-pair steps inward from a stem's terminal pair used to define that stem's
/// direction at the seam. Python: `NSTEP`.
///
/// 4 keeps the direction local to the junction while averaging out one step's
/// noise. A stem shorter than this is **skipped rather than measured badly** — a
/// direction from a 3-bp stem is noise, and omitting is honest where guessing is
/// not.
pub const NSTEP: usize = 4;

/// Target signed imbalance. Python: `BEND_TARGET`.
///
/// **ZERO**, measured over 14 KL sites in 7ptl/7ptk/7ptq — see the module docs for
/// the per-structure means and spread.
pub const BEND_TARGET: f64 = 0.0;

/// Stiffness, pN·nm per unit of `s`. Python: `K_BEND_BALANCE`.
///
/// `s` is dimensionless and O(0.1) across the observed range, so this is calibrated
/// by sweep rather than derived. **Adopted value 8.0e4**, on the designer's
/// assessment across a 16x ladder:
///
/// | k | assessment |
/// |---|---|
/// | 2.0e4 | "stretched bonds at KL-stem interface" (same defect as term-off) |
/// | **8.0e4** | "first smooth backbones" — adopted |
/// | 3.2e5 | "also smooth, looks overly deformed though" |
///
/// The measured imbalance supports the same choice for an independent reason: mean
/// `|s|` on 6HBC falls 0.0938 (off) -> 0.0018 (2e4) -> 0.0004 (8e4) -> 0.0000
/// (3.2e5). So 8e4 already reaches the deposits' own spread (sd 0.064-0.081), and
/// 3.2e5 buys a tighter zero at the cost of visible over-deformation. **Above 8e4
/// the term is doing more than the data supports.**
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
/// Python: `bend_sites`.
///
/// **A KL whose flanking stem is shorter than `nstep` is OMITTED.** Python's
/// comment is the rationale and the port keeps it verbatim in spirit: a direction
/// from a 3-bp stem is noise, and omitting is honest where guessing is not. So a
/// fixture with fewer sites than KLs is not a porting bug — check the omissions
/// against the reference before assuming otherwise.
#[must_use]
pub fn bend_sites(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
    nstep: usize,
) -> Vec<BendSite> {
    let _ = pos; // Python takes `pos` but the site search is purely topological.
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
        // The two runs are the two strands of the loop. Python iterates
        // `[a for a, b in pl]` then `[b for a, b in pl]`, and only uses `min(run)`.
        for run in [
            kl.pairs.iter().map(|&(a, _)| a).min(),
            kl.pairs.iter().map(|&(_, b)| b).min(),
        ] {
            let Some(start) = run else {
                ok = false;
                break;
            };
            // Walk outward (decreasing index) for the first nucleotide that is
            // both paired AND inside a segment. Python's loop condition is
            // `while i > 0 and ...`, so index 0 terminates the walk but is then
            // still TESTED — reproduced exactly, including that asymmetry.
            let mut i = start as i64 - 1;
            while i > 0 && (prs.get(&(i as usize)).is_none() || own.get(&(i as usize)).is_none()) {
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
            // Order the segment's pairs by closeness to the seam, then take the
            // `nstep`-th as the inward anchor. Python's key is
            // `min(|bp[0] - i|, |bp[1] - i|)` — BOTH members, unlike
            // `kl_fixture_sites`, which uses `bp[0]` alone. The asymmetry between
            // those two functions is in the Python source; do not "tidy" it.
            let mut seg = segments[si].clone();
            seg.sort_by_key(|&(a, b)| a.abs_diff(iu).min(b.abs_diff(iu)));
            if seg.len() <= nstep {
                ok = false;
                break;
            }
            anc.push(((iu, pi), seg[nstep]));
        }
        if ok && anc.len() == 2 {
            out.push(BendSite {
                key: kl.key.clone(),
                a1: anc[0],
                a2: anc[1],
            });
        }
    }
    out
}

/// Harmonic restraint on the signed bend imbalance across each KL.
///
/// Python: `BendBalanceTerm`. The gradient is analytic and finite-difference exact
/// — unlike `CurlTerm` and `PropellerTerm`, which are deliberate finite differences.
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

    /// Number of sites. Python: `__len__`.
    #[must_use]
    pub fn len(&self) -> usize {
        self.sites.len()
    }

    /// True when no site is restrained.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    /// `unit(v)` and `|v|`, with Python's `< 1e-12` zero guard.
    fn unit(v: Vec3) -> (Vec3, f64) {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n < 1e-12 {
            return ([0.0, 0.0, 0.0], 0.0);
        }
        ([v[0] / n, v[1] / n, v[2] / n], n)
    }

    /// The signed imbalance `s = u1·c + u2·c` and its intermediates.
    ///
    /// Python: `signal`. Returns `None` when any of the three vectors is shorter
    /// than 1e-9, which is Python's degenerate-geometry skip.
    fn signal(&self, pos: &Positions, site: &BendSite) -> Option<Signal> {
        let mid = |a: usize, b: usize| -> Vec3 {
            let (x, y) = (pos.row(a), pos.row(b));
            [
                0.5 * (x[0] + y[0]),
                0.5 * (x[1] + y[1]),
                0.5 * (x[2] + y[2]),
            ]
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
        Some(Signal {
            s: dot(u1, ch) + dot(u2, ch),
            u1,
            u2,
            ch,
            n1,
            n2,
            nc,
        })
    }

    /// Per-KL signed imbalance, for reporting. Python: `imbalances`.
    ///
    /// A degenerate site reports `NaN`, as Python does — not zero, which would read
    /// as "perfectly balanced".
    #[must_use]
    pub fn imbalances(&self, pos: &Positions) -> Vec<(String, f64)> {
        self.sites
            .iter()
            .map(|st| {
                (
                    st.key.clone(),
                    self.signal(pos, st).map_or(f64::NAN, |g| g.s),
                )
            })
            .collect()
    }

    /// Energy and gradient.
    ///
    /// Python: `energy_gradient`. Each midpoint receives **half** the vector
    /// derivative, since a midpoint is the average of two nucleotides and
    /// `d(midpoint)/d(member) = 1/2`.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        let mut e = 0.0;
        for st in &self.sites {
            let Some(sig) = self.signal(pos, st) else {
                continue;
            };
            let r = sig.s - self.target;
            e += 0.5 * self.k * r * r;
            let w = self.k * r;

            // d(u·c)/du projected off u (the unit-vector derivative), and the
            // matching term for the chord.
            let proj = |v: Vec3, along: Vec3, n: f64| -> Vec3 {
                let d = dot(along, v);
                [
                    (along[0] - d * v[0]) / n,
                    (along[1] - d * v[1]) / n,
                    (along[2] - d * v[2]) / n,
                ]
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
        (e, g)
    }
}

impl crate::solve::Term for BendBalanceTerm {
    fn name(&self) -> &'static str {
        "bend_balance"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let (e, g) = BendBalanceTerm::energy_gradient(self, pos);
        grad.copy_from_slice(&g);
        e
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

// The long bond at the KL-stem seam is caused by `kl_release_flank` plus the
// linker rest length (backbone spring k = 2631, rest 8.30 A against a normal
// 5.09 A step), NOT by this bend term. It must not be "fixed" here — it is a
// separate defect, deliberately left alone. See `solve::kllinker`.

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::kissing_loop::max_rel_fd_error;

    /// A KL flanked by two stems, each long enough to give a direction, with a
    /// controllable bend angle on each side.
    ///
    /// Layout along z: stem 1 (indices 0..12 as 6 pairs), the KL, stem 2
    /// (indices 12..24). Each stem's pairs are laid out along its own direction so
    /// the two seam directions can be tilted independently.
    fn bent_site(tilt1_deg: f64, tilt2_deg: f64) -> (Positions, Vec<BendSite>) {
        let mut rows: Vec<Vec3> = Vec::new();
        let dir = |deg: f64| -> Vec3 {
            let t = deg.to_radians();
            [t.sin(), 0.0, t.cos()]
        };
        let d1 = dir(tilt1_deg);
        let d2 = dir(tilt2_deg);
        // stem 1: 6 pairs marching in -d1 away from the seam at the origin
        for k in 0..6 {
            let s = 0.34 * k as f64;
            rows.push([-s * d1[0] - 0.5, -1.0, -s * d1[2]]);
            rows.push([-s * d1[0] + 0.5, -1.0, -s * d1[2]]);
        }
        // stem 2: 6 pairs marching in +d2 away from a seam 4 nm along z
        for k in 0..6 {
            let s = 0.34 * k as f64;
            rows.push([s * d2[0] - 0.5, 1.0, 4.0 + s * d2[2]]);
            rows.push([s * d2[0] + 0.5, 1.0, 4.0 + s * d2[2]]);
        }
        let pos = Positions::from_rows(&rows);
        let site = BendSite {
            key: "t".to_string(),
            a1: ((0, 1), (2 * NSTEP, 2 * NSTEP + 1)),
            a2: ((12, 13), (12 + 2 * NSTEP, 13 + 2 * NSTEP)),
        };
        (pos, vec![site])
    }

    #[test]
    fn a_symmetric_bend_reads_zero_and_an_asymmetric_one_does_not() {
        let t = BendBalanceTerm::new(Vec::new(), K_BEND_BALANCE, BEND_TARGET);
        // Equal and opposite tilts: the two stems bend symmetrically about the KL,
        // so `u1·c` and `u2·c` cancel. That is the whole claim of the term.
        let (pos, sites) = bent_site(20.0, -20.0);
        let t_sym = BendBalanceTerm::new(sites, t.k, t.target);
        let s_sym = t_sym.imbalances(&pos)[0].1;
        assert!(
            s_sym.abs() < 1e-12,
            "symmetric bend must read 0, got {s_sym:e}"
        );

        // Same TOTAL bend, distributed asymmetrically: must read nonzero.
        let (pos2, sites2) = bent_site(40.0, 0.0);
        let t_asym = BendBalanceTerm::new(sites2, t.k, t.target);
        let s_asym = t_asym.imbalances(&pos2)[0].1;
        assert!(
            s_asym.abs() > 1e-3,
            "asymmetric bend must be priced, got {s_asym:e}"
        );
    }

    #[test]
    fn total_bend_is_left_free() {
        // The distinguishing property: bend BOTH stems the same way by the same
        // amount — a large total bend, perfectly balanced — and the term must not
        // object. A term that restrained total bend would fight designed curvature.
        let t0 = BendBalanceTerm::new(Vec::new(), K_BEND_BALANCE, BEND_TARGET);
        for tilt in [5.0, 15.0, 30.0] {
            let (pos, sites) = bent_site(tilt, -tilt);
            let t = BendBalanceTerm::new(sites, t0.k, t0.target);
            let (e, _g) = t.energy_gradient(&pos);
            assert!(e < 1e-18, "balanced bend of {tilt} deg costs {e:e}");
        }
    }

    #[test]
    fn gradient_matches_finite_differences() {
        let (pos, sites) = bent_site(35.0, -8.0);
        let t = BendBalanceTerm::new(sites, K_BEND_BALANCE, BEND_TARGET);
        let touched: Vec<usize> = t
            .sites
            .iter()
            .flat_map(|s| {
                [
                    s.a1.0 .0, s.a1.0 .1, s.a1.1 .0, s.a1.1 .1, s.a2.0 .0, s.a2.0 .1, s.a2.1 .0,
                    s.a2.1 .1,
                ]
            })
            .collect();
        let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| t.energy_gradient(p));
        assert!(
            worst < 1e-6,
            "analytic gradient must be FD-exact: {worst:e}"
        );
    }

    #[test]
    fn a_degenerate_site_reports_nan_not_zero() {
        // Collapsed anchors make `u1` undefined. Reporting 0.0 there would read as
        // "perfectly balanced" and hide the defect; Python reports NaN.
        let (pos, mut sites) = bent_site(10.0, -10.0);
        sites[0].a1 = ((0, 1), (0, 1)); // P1 == Q1
        let t = BendBalanceTerm::new(sites, K_BEND_BALANCE, BEND_TARGET);
        assert!(t.imbalances(&pos)[0].1.is_nan());
        // ...and it contributes no energy rather than a NaN total.
        let (e, g) = t.energy_gradient(&pos);
        assert_eq!(e, 0.0);
        assert!(g.iter().all(|x| x.is_finite()));
    }

    #[test]
    fn a_stem_shorter_than_nstep_is_omitted_rather_than_measured_badly() {
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..3 {
            rows.push([-0.5, 0.0, -0.34 * k as f64]);
            rows.push([0.5, 0.0, -0.34 * k as f64]);
        }
        for k in 0..6 {
            rows.push([-0.5, 0.0, 2.0 + 0.34 * k as f64]);
            rows.push([0.5, 0.0, 2.0 + 0.34 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let short: Vec<(usize, usize)> = (0..3).map(|k| (2 * k, 2 * k + 1)).collect();
        let long: Vec<(usize, usize)> = (0..6).map(|k| (6 + 2 * k, 7 + 2 * k)).collect();
        let pairs: Vec<(usize, usize)> = short.iter().chain(&long).copied().collect();
        let mut kl = KissingLoop::from_ranges("k", (0, 2), (6, 8), f64::NAN, 0.5);
        kl.pairs = vec![(1, 7), (3, 9), (5, 11)];
        let sites = bend_sites(&pos, &pairs, &[kl], &[short, long], NSTEP);
        assert!(
            sites.is_empty(),
            "a 3-bp stem gives a noisy direction; omission is the honest answer"
        );
    }
}
