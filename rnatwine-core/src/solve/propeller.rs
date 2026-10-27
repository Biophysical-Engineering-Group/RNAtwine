//! Prices signed relative propeller rotation between two helical stacks at a
//! crossover, restrained harmonically about the built angle.
//!
//! Pivot and separation are untouched; this term prices one rotational mode.
//! Scaled softer than curl (`propeller_scale = 0.25` vs 0.5) so curl dominates
//! without silencing it.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{cross, scale, svd_right_centred};

/// Propeller stiffness, pN*nm/rad^2.
///
/// Fitted to a GC/GC stack `dG = 3.4 kcal/mol` costed at the 25 deg natural
/// interhelical bend angle.
pub const K_PROPELLER: f64 = 2.0 * 3.4 * 6.9477
    / (std::f64::consts::PI * 25.0 / 180.0)
    / (std::f64::consts::PI * 25.0 / 180.0);

/// Adopted `propeller_scale`, paired with curl at 0.5.
pub const PROPELLER_SCALE_WITH_CURL: f64 = 0.25;

/// Minimum stack length, bp, to restrain: below about one helical turn the midpoint spiral
/// dominates the axis. Distinct from [`crate::solve::curl::MIN_AXIS_BP`] and
/// [`crate::solve::crossover::MIN_STACK_BP`] (both 8); do not unify.
pub const MIN_STACK_BP: usize = 6;

/// Finite-difference step, nm.
pub const PROPELLER_FD_H: f64 = 1e-5;

/// Length, nm, at and below which a propeller record's angle is not determined: either pair
/// vector perpendicular to the shaft, or (live shaft) the step between the two pairs' midpoints
/// the shaft is read from. Twist's threshold ([`crate::solve::twist::TWIST_COND_LO_NM`]).
pub const PROPELLER_COND_LO_NM: f64 = crate::solve::twist::TWIST_COND_LO_NM;

/// Length, nm, at and above which the record is fully determined
/// ([`crate::solve::twist::TWIST_COND_HI_NM`]).
pub const PROPELLER_COND_HI_NM: f64 = crate::solve::twist::TWIST_COND_HI_NM;

/// Smoothing window for the stack-axis fit, bp — one helical turn.
pub const STACK_AXIS_WINDOW_BP: usize = 11;

/// How many closest base-pair candidates to consider when picking the shaft (a cap).
pub const SHAFT_CANDIDATES: usize = 64;

/// Minimum angle, degrees, between a base-pair vector and the shaft for the pair to
/// count as transverse.
pub const TRANSVERSE_MIN_DEG: f64 = 45.0;

/// Stack axis by a line fit to one-turn-smoothed (11 bp) base-pair midpoints; raw midpoints
/// spiral. Distinct from [`crate::solve::junction::stack_axis`] (screw fit) and
/// [`crate::solve::curl::exact_axis`] (second-difference); do not unify.
#[must_use]
pub fn stack_axis(pos: &Positions, seg: &[(usize, usize)]) -> Option<Vec3> {
    let m = crate::solve::junction::bp_midpoints(pos, seg);
    if m.len() < 4 {
        return None;
    }
    let w = STACK_AXIS_WINDOW_BP.min(m.len());
    let n_out = m.len() - w + 1;
    if n_out < 2 {
        return None;
    }
    let smoothed: Vec<Vec3> = (0..n_out)
        .map(|i| {
            let mut s = [0.0; 3];
            for j in 0..w {
                let p = m[i + j];
                s[0] += p[0];
                s[1] += p[1];
                s[2] += p[2];
            }
            scale(s, 1.0 / w as f64)
        })
        .collect();
    // Leading right singular vector of the centred smoothed midpoints; put at
    // row 0 by `svd_right_centred`.
    let (vt, _) = svd_right_centred(&smoothed);
    crate::linalg::normalized(vt[0], 1e-9)
}

/// One propeller record: the two stacks, their base pairs, the shaft and the rest
/// angle.
#[derive(Debug, Clone, PartialEq)]
pub struct PropellerRecord {
    pub body_a: usize,
    pub body_b: usize,
    /// Base pair on stack A defining its reference vector.
    pub pair_a: (usize, usize),
    /// Base pair on stack B.
    pub pair_b: (usize, usize),
    /// The crossover shaft, unit length — **fixed at construction**.
    pub axis: Vec3,
    /// Built propeller angle, radians, polarity-canonicalised.
    pub rest: f64,
}

/// One record per crossover: the two stacks, their reference vectors and rest angle. A
/// crossover with no pair transverse to the shaft ([`TRANSVERSE_MIN_DEG`]) is left
/// unrestrained rather than restrained on an ill-conditioned angle.
#[must_use]
pub fn propeller_pairs(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    junctions: &[crate::solve::junction::Junction],
    min_bp: usize,
) -> Vec<PropellerRecord> {
    let mut out = Vec::new();
    for j in junctions {
        if j.kind != crate::solve::junction::JunctionKind::Crossover {
            continue;
        }
        let (ia, ib) = (j.body_a, j.body_b);
        if ia >= segments.len() || ib >= segments.len() {
            continue;
        }
        let (sa, sb) = (&segments[ia], &segments[ib]);
        if sa.len() < min_bp || sb.len() < min_bp {
            continue;
        }
        let ma = crate::solve::junction::bp_midpoints(pos, sa);
        let mb = crate::solve::junction::bp_midpoints(pos, sb);

        // All (a, b) midpoint distances, sorted ascending, ties broken by
        // (row, col) index order.
        let mut cand: Vec<(f64, usize, usize)> = Vec::with_capacity(ma.len() * mb.len());
        for (ka, &pa) in ma.iter().enumerate() {
            for (kb, &pb) in mb.iter().enumerate() {
                cand.push((norm(sub(pa, pb)), ka, kb));
            }
        }
        cand.sort_by(|x, y| {
            x.0.partial_cmp(&y.0)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then((x.1 * mb.len() + x.2).cmp(&(y.1 * mb.len() + y.2)))
        });

        let mut pick: Option<(usize, usize, Vec3)> = None;
        for &(_, ka, kb) in cand.iter().take(SHAFT_CANDIDATES) {
            let ax = sub(mb[kb], ma[ka]);
            let n = norm(ax);
            if n < 1e-9 {
                continue;
            }
            let ax = scale(ax, 1.0 / n);
            let mut ok = true;
            for q in [sa[ka], sb[kb]] {
                let v = sub(pos.row(q.1), pos.row(q.0));
                let v = scale(v, 1.0 / norm(v));
                if dot(ax, v).abs().clamp(0.0, 1.0).acos().to_degrees() < TRANSVERSE_MIN_DEG {
                    ok = false;
                    break;
                }
            }
            if ok {
                pick = Some((ka, kb, ax));
                break;
            }
        }
        let Some((ka, kb, axis)) = pick else { continue };
        let (pa, pb) = (sa[ka], sb[kb]);
        let Some(rest) = phi(pos, pa, pb, axis) else {
            continue;
        };
        out.push(PropellerRecord { body_a: ia, body_b: ib, pair_a: pa, pair_b: pb, axis, rest });
    }
    out
}

/// The shaft through the two records' base-pair midpoints at `pos`, unit; `None` when they
/// coincide.
#[must_use]
pub fn live_axis(pos: &Positions, pair_a: (usize, usize), pair_b: (usize, usize)) -> Option<Vec3> {
    let mid = |p: (usize, usize)| scale(crate::linalg::add(pos.row(p.0), pos.row(p.1)), 0.5);
    crate::linalg::normalized(sub(mid(pair_b), mid(pair_a)), 1e-9)
}

/// Signed relative propeller angle for one record, radians, folded onto `(-90, 90]` to remove
/// the strand-order ambiguity (`phi` vs `phi +/- 180`).
#[must_use]
pub fn phi(
    pos: &Positions,
    pair_a: (usize, usize),
    pair_b: (usize, usize),
    ax: Vec3,
) -> Option<f64> {
    let va = sub(pos.row(pair_a.1), pos.row(pair_a.0));
    let vb = sub(pos.row(pair_b.1), pos.row(pair_b.0));
    let pa = sub(va, scale(ax, dot(va, ax)));
    let pb = sub(vb, scale(ax, dot(vb, ax)));
    let (na, nb) = (norm(pa), norm(pb));
    if na < 1e-9 || nb < 1e-9 {
        return None;
    }
    let pa = scale(pa, 1.0 / na);
    let pb = scale(pb, 1.0 / nb);
    let mut p = dot(ax, cross(pa, pb)).atan2(dot(pa, pb));
    let half = std::f64::consts::FRAC_PI_2;
    if p > half {
        p -= std::f64::consts::PI;
    } else if p <= -half {
        p += std::f64::consts::PI;
    }
    Some(p)
}

/// A departure between two [`phi`] values, wrapped onto `(-90, 90]` degrees: [`phi`] is
/// folded onto a HALF turn, and a full-turn wrap makes a pair crossing the fold jump by 180
/// deg, a step a relax started there cannot leave. A departure already inside is returned
/// unchanged, bit for bit.
#[must_use]
pub fn wrap_half_turn(d: f64) -> f64 {
    let d = d.sin().atan2(d.cos());
    let half = std::f64::consts::FRAC_PI_2;
    if d > half {
        d - std::f64::consts::PI
    } else if d <= -half {
        d + std::f64::consts::PI
    } else {
        d
    }
}

/// Harmonic restraint on relative propeller twist, resting at the built geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct PropellerTerm {
    pub recs: Vec<PropellerRecord>,
    /// Stiffness times scale.
    pub k: f64,
    /// Read the shaft from the current coordinates (the two pairs' midpoints) instead of
    /// the construction-time vector, so a rigid motion changes nothing.
    pub live_shaft: bool,
    /// Finite-difference step, nm.
    pub h: f64,
    pub n_nt: usize,
    /// Per-record stiffness factors, empty for all 1: set by
    /// [`crate::model::clasp::weights`] on a clasp's stems.
    pub weights: Vec<f64>,
}

impl PropellerTerm {
    /// Build from a built geometry and its junctions.
    #[must_use]
    pub fn new(
        pos_built: &Positions,
        segments: &[Vec<(usize, usize)>],
        junctions: &[crate::solve::junction::Junction],
        k: f64,
        min_bp: usize,
        scale_factor: f64,
        h: f64,
    ) -> Self {
        Self {
            recs: propeller_pairs(pos_built, segments, junctions, min_bp),
            k: k * scale_factor,
            live_shaft: false,
            h,
            n_nt: pos_built.len(),
            weights: Vec::new(),
        }
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    /// The shaft a record is read about: the construction-time vector, or the live one.
    #[must_use]
    pub fn shaft(&self, pos: &Positions, r: &PropellerRecord) -> Option<Vec3> {
        if self.live_shaft {
            live_axis(pos, r.pair_a, r.pair_b)
        } else {
            Some(r.axis)
        }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// Current propeller angle per record, degrees; 0 where undefined.
    #[must_use]
    pub fn angles_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .map(|r| {
                self.shaft(pos, r)
                    .and_then(|ax| phi(pos, r.pair_a, r.pair_b, ax))
                    .unwrap_or(0.0)
                    .to_degrees()
            })
            .collect()
    }

    /// Signed departure from the built angle, degrees, wrapped by `atan2(sin d, cos d)`.
    #[must_use]
    pub fn deviation_deg(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .map(|r| match self.shaft(pos, r).and_then(|ax| phi(pos, r.pair_a, r.pair_b, ax)) {
                None => 0.0,
                Some(p) => {
                    let d = p - r.rest;
                    wrap_half_turn(d).to_degrees()
                }
            })
            .collect()
    }

    /// Record `r`'s conditioning about shaft `ax`: the product of C1 tapers on the lengths
    /// of its two pair vectors perpendicular to the shaft and, under the live shaft, on the
    /// step between the two pairs' midpoints the shaft is read from
    /// ([`PROPELLER_COND_LO_NM`], [`PROPELLER_COND_HI_NM`]). Where any vanishes the angle takes
    /// every value within a vanishing displacement.
    #[must_use]
    pub fn cond_weight(&self, pos: &Positions, r: &PropellerRecord, ax: Vec3) -> f64 {
        let taper = |x: f64| crate::solve::twist::cond_taper(x).0;
        let mut w = 1.0;
        if self.live_shaft {
            let mid =
                |p: (usize, usize)| scale(crate::linalg::add(pos.row(p.0), pos.row(p.1)), 0.5);
            w *= taper(norm(sub(mid(r.pair_b), mid(r.pair_a))));
        }
        for q in [r.pair_a, r.pair_b] {
            let v = sub(pos.row(q.1), pos.row(q.0));
            w *= taper(norm(sub(v, scale(ax, dot(v, ax)))));
        }
        w
    }

    /// Record `ri`'s worst-case energy: a quarter-turn from its rest, the farthest the folded
    /// angle reaches.
    #[must_use]
    pub fn e_max(&self, ri: usize) -> f64 {
        let q = std::f64::consts::FRAC_PI_2;
        0.5 * self.k * q * q * self.weights.get(ri).copied().unwrap_or(1.0)
    }

    /// Per-record energy for every record: `W e + (1 - W) e_max`, a record whose angle is not
    /// determined ([`Self::cond_weight`]) faded toward its worst case ([`Self::e_max`]), so a
    /// degenerate reading is a barrier, never an escape. At `W = 1` the record is untapered bit
    /// for bit. The gradient differences this, so it carries the weight's own derivative.
    #[must_use]
    pub fn e_batch(&self, pos: &Positions) -> Vec<f64> {
        self.recs
            .iter()
            .enumerate()
            .map(|(ri, r)| {
                let Some(ax) = self.shaft(pos, r) else { return self.e_max(ri) };
                let w = self.cond_weight(pos, r, ax);
                if w == 0.0 {
                    return self.e_max(ri);
                }
                match phi(pos, r.pair_a, r.pair_b, ax) {
                    None => self.e_max(ri),
                    Some(p) => {
                        let d = p - r.rest;
                        let d = wrap_half_turn(d);
                        let e = 0.5 * self.k * d * d * self.weights.get(ri).copied().unwrap_or(1.0);
                        if w == 1.0 {
                            e
                        } else {
                            w * e + (1.0 - w) * self.e_max(ri)
                        }
                    }
                }
            })
            .collect()
    }

    /// One record's energy, as [`Self::e_batch`] computes it for that record.
    #[must_use]
    pub fn e_rec(&self, ri: usize, pos: &Positions) -> f64 {
        let r = &self.recs[ri];
        let Some(ax) = self.shaft(pos, r) else { return self.e_max(ri) };
        let w = self.cond_weight(pos, r, ax);
        if w == 0.0 {
            return self.e_max(ri);
        }
        match phi(pos, r.pair_a, r.pair_b, ax) {
            None => self.e_max(ri),
            Some(p) => {
                let d = wrap_half_turn(p - r.rest);
                let e = 0.5 * self.k * d * d * self.weights.get(ri).copied().unwrap_or(1.0);
                if w == 1.0 {
                    e
                } else {
                    w * e + (1.0 - w) * self.e_max(ri)
                }
            }
        }
    }

    /// PROBE: per-record central differences, each record differenced in its own four
    /// nucleotides alone (no cross-talk between records sharing a nucleotide in different slots).
    pub fn accumulate_per_record(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        let e: f64 = self.e_batch(pos).iter().sum();
        let h = self.h;
        let mut pw = pos.clone();
        for (ri, r) in self.recs.iter().enumerate() {
            for i in [r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1] {
                for a in 0..3 {
                    let k = i * 3 + a;
                    let x = pw.as_slice()[k];
                    pw.as_mut_slice()[k] = x + h;
                    let ep = self.e_rec(ri, &pw);
                    pw.as_mut_slice()[k] = x - h;
                    let em = self.e_rec(ri, &pw);
                    pw.as_mut_slice()[k] = x;
                    g[k] += (ep - em) / (2.0 * h);
                }
            }
        }
        e
    }

    /// Energy, adding the gradient into `g`: [`Self::accumulate_fd`], the batched central
    /// differences of [`Self::e_batch`] (bit for bit those of the previous release wherever no
    /// record's stencil straddles a conditioning-taper corner) with a second-order one-sided
    /// stencil for a record whose stencil would straddle one. PROBE: `PROBE_PROP_GRAD` =
    /// `analytic` ([`Self::accumulate_analytic`], off by default), `central` (the previous
    /// release's plain central differences, [`Self::accumulate_fd_central`]) or `record`.
    pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        match std::env::var("PROBE_PROP_GRAD").as_deref() {
            Ok("analytic") => self.accumulate_analytic(pos, g),
            Ok("central") => self.accumulate_fd_central(pos, g),
            Ok("record") => self.accumulate_per_record(pos, g),
            _ => self.accumulate_fd(pos, g),
        }
    }

    /// PROBE (off by default): energy and the analytic gradient, `W k w_r d dphi + (e - e_max) dW`
    /// per record ([`Self::record_gradient`]); the energy is [`Self::e_batch`]'s, bit for bit.
    pub fn accumulate_analytic(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        let e: f64 = self.e_batch(pos).iter().sum();
        for ri in 0..self.recs.len() {
            self.record_gradient(ri, pos, g);
        }
        e
    }

    /// Record `r`'s conditioning lengths, nm: the live shaft's midpoint step (infinite under the
    /// construction-time shaft, which no stencil moves) and its two pair vectors' parts
    /// perpendicular to the shaft (0 where the shaft is undefined).
    #[must_use]
    pub fn cond_lengths(&self, pos: &Positions, r: &PropellerRecord) -> [f64; 3] {
        let chord = if self.live_shaft {
            let mid =
                |p: (usize, usize)| scale(crate::linalg::add(pos.row(p.0), pos.row(p.1)), 0.5);
            norm(sub(mid(r.pair_b), mid(r.pair_a)))
        } else {
            f64::INFINITY
        };
        match self.shaft(pos, r) {
            None => [chord, 0.0, 0.0],
            Some(ax) => {
                let perp = |q: (usize, usize)| {
                    let v = sub(pos.row(q.1), pos.row(q.0));
                    norm(sub(v, scale(ax, dot(v, ax))))
                };
                [chord, perp(r.pair_a), perp(r.pair_b)]
            }
        }
    }

    /// Record `ri`'s analytic gradient, added into `g`: `W k w_r d dphi + (e - e_max) dW`, with
    /// `phi` and `W` read as [`crate::solve::twist::rotation_about`] reads a step (the same angle
    /// and the same three tapers), about the live shaft or the record's construction-time axis.
    pub fn record_gradient(&self, ri: usize, pos: &Positions, g: &mut [f64]) {
        let r = &self.recs[ri];
        let Some(ax) = self.shaft(pos, r) else { return };
        let w = self.cond_weight(pos, r, ax);
        if w == 0.0 {
            return;
        }
        let Some(p) = phi(pos, r.pair_a, r.pair_b, ax) else { return };
        let d = wrap_half_turn(p - r.rest);
        let kw = self.k * self.weights.get(ri).copied().unwrap_or(1.0);
        let e = 0.5 * kw * d * d;
        let va = sub(pos.row(r.pair_a.1), pos.row(r.pair_a.0));
        let vb = sub(pos.row(r.pair_b.1), pos.row(r.pair_b.0));
        let mid = |q: (usize, usize)| scale(crate::linalg::add(pos.row(q.0), pos.row(q.1)), 0.5);
        let u = if self.live_shaft { sub(mid(r.pair_b), mid(r.pair_a)) } else { r.axis };
        let (_, _, dphi, dw) = crate::solve::twist::rotation_about(va, vb, u);
        let (cphi, cw) = (w * kw * d, if w == 1.0 { 0.0 } else { e - self.e_max(ri) });
        // Frozen shaft: the chord term and its taper do not depend on the sites.
        let (du_phi, du_w) = if self.live_shaft { (dphi[2], dw[2]) } else { ([0.0; 3], [0.0; 3]) };
        let gv = |k: usize| -> Vec3 {
            [
                cphi * dphi[k][0] + cw * dw[k][0],
                cphi * dphi[k][1] + cw * dw[k][1],
                cphi * dphi[k][2] + cw * dw[k][2],
            ]
        };
        let (ga, gb) = (gv(0), gv(1));
        let gu = [
            cphi * du_phi[0] + cw * du_w[0],
            cphi * du_phi[1] + cw * du_w[1],
            cphi * du_phi[2] + cw * du_w[2],
        ];
        // va = a1 - a0, vb = b1 - b0, u = (b0 + b1)/2 - (a0 + a1)/2.
        let sites = [
            (r.pair_a.0, -1.0, -0.5),
            (r.pair_a.1, 1.0, -0.5),
            (r.pair_b.0, -1.0, 0.5),
            (r.pair_b.1, 1.0, 0.5),
        ];
        for (n, (i, sv, su)) in sites.into_iter().enumerate() {
            let gvec = if n < 2 { ga } else { gb };
            for c in 0..3 {
                g[i * 3 + c] += sv * gvec[c] + su * gu[c];
            }
        }
    }

    /// The batched central-difference gradient of the previous release, unchanged: the oracle
    /// [`Self::accumulate_fd`] equals bit for bit away from the taper corners.
    pub fn accumulate_fd_central(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        if std::env::var("PROBE_PROP_REC").is_ok() {
            for (ri, r) in self.recs.iter().enumerate() {
                let ax = self.shaft(pos, r);
                let (w, perp, d) = match ax {
                    Some(ax) => {
                        let pl: Vec<f64> = [r.pair_a, r.pair_b]
                            .iter()
                            .map(|q| {
                                let v = sub(pos.row(q.1), pos.row(q.0));
                                norm(sub(v, scale(ax, dot(v, ax))))
                            })
                            .collect();
                        (
                            self.cond_weight(pos, r, ax),
                            pl,
                            phi(pos, r.pair_a, r.pair_b, ax)
                                .map(|p| wrap_half_turn(p - r.rest).to_degrees()),
                        )
                    }
                    None => (f64::NAN, vec![], None),
                };
                eprintln!("PROBE prop rec {ri} a {:?} b {:?} rest {:.3} deg d {:?} deg w {w} perp {:?} e {:.6}", r.pair_a, r.pair_b, r.rest.to_degrees(), d, perp, self.e_rec(ri, pos));
            }
        }
        if std::env::var("PROBE_DEBUG").is_ok() {
            let mut slot_of: std::collections::HashMap<usize, std::collections::BTreeSet<usize>> =
                std::collections::HashMap::new();
            for r in &self.recs {
                for (s, i) in
                    [r.pair_a.0, r.pair_a.1, r.pair_b.0, r.pair_b.1].into_iter().enumerate()
                {
                    slot_of.entry(i).or_default().insert(s);
                }
            }
            let cross = slot_of.values().filter(|s| s.len() > 1).count();
            static ONCE: std::sync::Once = std::sync::Once::new();
            ONCE.call_once(|| {
                eprintln!(
                    "PROBE propeller {} record(s), {} nucleotide(s) in two or more different slots",
                    self.recs.len(),
                    cross
                )
            });
        }
        let e: f64 = self.e_batch(pos).iter().sum();
        let h = std::env::var("PROBE_PROP_H")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .unwrap_or(self.h);
        let mut pw = pos.clone();
        for slot in 0..4 {
            let idx: Vec<usize> = self
                .recs
                .iter()
                .map(|r| match slot {
                    0 => r.pair_a.0,
                    1 => r.pair_a.1,
                    2 => r.pair_b.0,
                    _ => r.pair_b.1,
                })
                .collect();
            for a in 0..3 {
                let sav: Vec<f64> = idx.iter().map(|&i| pw.as_mut_slice()[i * 3 + a]).collect();
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] + h;
                }
                let ep = self.e_batch(&pw);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n] - h;
                }
                let em = self.e_batch(&pw);
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n];
                }
                for (n, &i) in idx.iter().enumerate() {
                    g[i * 3 + a] += (ep[n] - em[n]) / (2.0 * h);
                }
            }
        }
        e
    }

    /// The batched central differences of [`Self::e_batch`] (every record's slot-`s` site moved by
    /// `+-h` at once, each record's difference credited to its own site), except where a record's
    /// stencil straddles a corner of the conditioning taper ([`PROPELLER_COND_LO_NM`],
    /// [`PROPELLER_COND_HI_NM`]: the energy is C1 there and its second derivative jumps, so a
    /// central difference across it is biased). Such a record takes the second-order one-sided
    /// difference on the side its current lengths lie on, `(-3 e0 + 4 e(s) - e(2s)) / 2s` with
    /// `s = h / 10`, or its mirror, so no stencil crosses a corner. Every other record's difference is the central one
    /// of [`Self::accumulate_fd_central`], bit for bit. The energy is [`Self::e_batch`]'s.
    pub fn accumulate_fd(&self, pos: &Positions, g: &mut [f64]) -> f64 {
        if self.recs.is_empty() {
            return 0.0;
        }
        let e0 = self.e_batch(pos);
        let e: f64 = e0.iter().sum();
        let h = self.h;
        let corners = [PROPELLER_COND_LO_NM, PROPELLER_COND_HI_NM];
        let lens = |p: &Positions| -> Vec<[f64; 3]> {
            self.recs.iter().map(|r| self.cond_lengths(p, r)).collect()
        };
        let q0 = lens(pos);
        let mut pw = pos.clone();
        for slot in 0..4 {
            let idx: Vec<usize> = self
                .recs
                .iter()
                .map(|r| match slot {
                    0 => r.pair_a.0,
                    1 => r.pair_a.1,
                    2 => r.pair_b.0,
                    _ => r.pair_b.1,
                })
                .collect();
            for a in 0..3 {
                let sav: Vec<f64> = idx.iter().map(|&i| pw.as_mut_slice()[i * 3 + a]).collect();
                let at = |pw: &mut Positions, step: f64| {
                    for (n, &i) in idx.iter().enumerate() {
                        pw.as_mut_slice()[i * 3 + a] = sav[n] + step;
                    }
                };
                at(&mut pw, h);
                let (ep, qp) = (self.e_batch(&pw), lens(&pw));
                at(&mut pw, -h);
                let (em, qm) = (self.e_batch(&pw), lens(&pw));
                // Side per record: 0 central, +1 forward, -1 backward. A stencil straddles a
                // corner where its two ends lie on different sides of it; it then keeps the side
                // the record's current length is on (central where two corners disagree).
                let side: Vec<i8> = (0..idx.len())
                    .map(|n| {
                        let mut s = 0i8;
                        for k in 0..3 {
                            for &c in &corners {
                                if (qp[n][k] < c) != (qm[n][k] < c) {
                                    let want =
                                        if (qp[n][k] < c) == (q0[n][k] < c) { 1 } else { -1 };
                                    if s != 0 && s != want {
                                        return 0;
                                    }
                                    s = want;
                                }
                            }
                        }
                        s
                    })
                    .collect();
                // One-sided stencils step by `h / 10`: their truncation is `s^2 / 3` times the third
                // derivative, which is largest right at a taper corner.
                let hs = 0.1 * h;
                let (mut ep1, mut ep2, mut em1, mut em2) =
                    (Vec::new(), Vec::new(), Vec::new(), Vec::new());
                if side.contains(&1) {
                    at(&mut pw, hs);
                    ep1 = self.e_batch(&pw);
                    at(&mut pw, 2.0 * hs);
                    ep2 = self.e_batch(&pw);
                }
                if side.contains(&-1) {
                    at(&mut pw, -hs);
                    em1 = self.e_batch(&pw);
                    at(&mut pw, -2.0 * hs);
                    em2 = self.e_batch(&pw);
                }
                for (n, &i) in idx.iter().enumerate() {
                    pw.as_mut_slice()[i * 3 + a] = sav[n];
                }
                for (n, &i) in idx.iter().enumerate() {
                    g[i * 3 + a] += match side[n] {
                        1 => (-3.0 * e0[n] + 4.0 * ep1[n] - ep2[n]) / (2.0 * hs),
                        -1 => (3.0 * e0[n] - 4.0 * em1[n] + em2[n]) / (2.0 * hs),
                        _ => (ep[n] - em[n]) / (2.0 * h),
                    };
                }
            }
        }
        e
    }

    /// Energy and gradient, allocating the gradient.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }
}

impl PropellerTerm {
    /// Records at a conditioning barrier ([`crate::solve::barrier`]): a pair vector, or the
    /// live shaft's midpoint step, under [`PROPELLER_COND_HI_NM`].
    #[must_use]
    pub fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        let mut t = crate::solve::barrier::BarrierTally::new("propeller");
        let hi = PROPELLER_COND_HI_NM;
        let mid = |p: (usize, usize)| scale(crate::linalg::add(pos.row(p.0), pos.row(p.1)), 0.5);
        for r in &self.recs {
            let mut v = Vec::with_capacity(3);
            if self.live_shaft {
                v.push(("shaft_nm", norm(sub(mid(r.pair_b), mid(r.pair_a))), hi));
            }
            match self.shaft(pos, r) {
                Some(ax) => {
                    for q in [r.pair_a, r.pair_b] {
                        let w = sub(pos.row(q.1), pos.row(q.0));
                        v.push(("pair_perp_nm", norm(sub(w, scale(ax, dot(w, ax)))), hi));
                    }
                }
                None => v.push(("shaft_nm", 0.0, hi)),
            }
            t.record(&v);
        }
        t.finish()
    }
}

impl crate::solve::Term for PropellerTerm {
    fn barrier(&self, pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        PropellerTerm::barrier(self, pos)
    }

    fn name(&self) -> &'static str {
        "propeller"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }

    fn clear_weights(&mut self) -> usize {
        let n = self.weights.iter().filter(|&&w| w != 1.0).count();
        self.weights.clear();
        n
    }
}

#[cfg(test)]
#[path = "../tests/solve_propeller.rs"]
mod tests;
