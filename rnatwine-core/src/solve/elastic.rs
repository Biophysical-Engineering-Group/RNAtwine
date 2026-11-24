//! Elastic network model: vertices, stretch edges, bending triples, and the
//! optional physics terms, combined via [`ElasticModel::energy_gradient`].
//!
//! `pos0` is whatever unit the caller built the model in; `io::elastic_build`
//! builds in nm, matching the tuned stiffnesses in [`crate::units`].
//!
//! Long-form notes: docs/term_reference.md

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions};
use crate::solve::term::Term;

/// Stretch edges with per-edge stiffness and rest length.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StretchEdges {
    /// `(M, 2)` vertex index pairs.
    pub edges: Vec<(usize, usize)>,
    /// `(M,)` stretch stiffness, broadcast from a scalar if needed.
    pub k_edge: Vec<f64>,
    /// `(M,)` rest lengths. Defaults to the `pos0` distances.
    pub rest_len: Vec<f64>,
}

impl StretchEdges {
    #[must_use]
    pub fn len(&self) -> usize {
        self.edges.len()
    }
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }
}

/// Bending triples `(i, j, k)` with the bend measured at `j`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BendTriples {
    /// `(T, 3)` triples, bend measured at the middle index.
    pub triples: Vec<(usize, usize, usize)>,
    /// `(T,)` bending stiffness (energy * length).
    pub k_bend: Vec<f64>,
    /// `(T,)` rest turning angles, radians. Defaults to the `pos0` angles.
    pub rest_angle: Vec<f64>,
    /// Voronoi length per triple, from the **rest** configuration, not the
    /// current one — keeps the analytic bending gradient exact.
    /// Zero-length triples are clamped to 1.0.
    pub l_avg: Vec<f64>,
}

impl BendTriples {
    #[must_use]
    pub fn len(&self) -> usize {
        self.triples.len()
    }
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.triples.is_empty()
    }
}

/// Optional per-edge deviation cap, in the same unit as `rest_len`.
/// Beyond `|L - rest| > max_dev` the stretch energy becomes linear, so the
/// force saturates at `k_edge * max_dev` instead of growing unbounded.
#[derive(Debug, Clone, Default, PartialEq)]
pub enum MaxDev {
    /// No edge is capped.
    #[default]
    None,
    /// Every edge shares one cap.
    Uniform(f64),
    /// Per-edge caps; `None` entries are uncapped.
    PerEdge(Vec<Option<f64>>),
}

impl MaxDev {
    /// The cap on edge `k`, or `None` when that edge is uncapped.
    #[must_use]
    pub fn get(&self, k: usize) -> Option<f64> {
        match self {
            Self::None => None,
            Self::Uniform(v) => Some(*v),
            // A non-finite stored cap is treated as uncapped.
            Self::PerEdge(v) => v.get(k).copied().flatten().filter(|x| x.is_finite()),
        }
    }

    /// True when no edge is capped, so the caller can take the plain harmonic path.
    #[must_use]
    pub fn is_inactive(&self) -> bool {
        match self {
            Self::None => true,
            Self::Uniform(v) => !v.is_finite(),
            Self::PerEdge(v) => v.iter().all(|x| x.is_none_or(|y| !y.is_finite())),
        }
    }

    /// Build from an array where `inf` means uncapped.
    #[must_use]
    pub fn from_maybe_infinite(caps: &[f64]) -> Self {
        Self::PerEdge(caps.iter().map(|&c| c.is_finite().then_some(c)).collect())
    }
}

/// A covalent wall on one stretch edge, in the unit of `rest_len`: harmonic while
/// `lo <= L - rest <= hi` (`lo` negative), and beyond either limit a quadratic of stiffness
/// `k` in the overshoot is ADDED, C1 at the limit, the opposite of the saturating [`MaxDev`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallBand {
    /// Lower limit of the harmonic band, as a deviation from rest (negative).
    pub lo: f64,
    /// Upper limit of the harmonic band, as a deviation from rest (positive).
    pub hi: f64,
    /// Wall stiffness beyond either limit.
    pub k: f64,
}

impl WallBand {
    /// Overshoot past the band: positive above `hi`, negative below `lo`, zero inside.
    #[must_use]
    pub fn overshoot(&self, dev: f64) -> f64 {
        if dev > self.hi {
            dev - self.hi
        } else if dev < self.lo {
            dev - self.lo
        } else {
            0.0
        }
    }
}

/// The adopted path's optional physics terms, in named slots, and the map term of a relax into
/// a map.
/// Point steric repulsion is intentionally absent — `ContactTerm` does not
/// implement [`Term`], so it cannot be attached here.
#[derive(Debug, Clone, Default)]
pub struct OptionalTerms {
    /// Inline soft self-repulsion onset distance; `None` disables repulsion.
    pub contact_gap: Option<f64>,

    /// Volumetric exclusion between helices as capsule chains: the only steric term in the
    /// solved energy.
    pub capsule: Option<Box<dyn Term>>,

    /// Saturating three-point crossover angle restraint toward
    /// [`crate::units::NATURAL_CROSSOVER_ANGLE_DEG`].
    /// Not zero at the built geometry: crossovers are forced parallel by construction.
    pub crossover: Option<Box<dyn Term>>,

    /// KL coaxial-alignment restraint: holds `stemA | KL | stemB` collinear.
    pub kl_coax: Option<Box<dyn Term>>,

    /// Per-step twist restraint; without it the stack truss re-winds at ~0 kT. Concrete, as
    /// `axis_bend` is.
    pub twist: Option<crate::solve::twist::TwistTerm>,

    /// Crossover propeller restraint: prices relative rotation at a crossover's ball-joint
    /// edge; finite-difference gradient, like `curl`.
    pub propeller: Option<Box<dyn Term>>,

    /// KL pose registration: restrains a loop pair's full relative pose
    /// against a formed loop, at any range.
    pub kl_register: Option<Box<dyn Term>>,

    /// Half-to-half KL pose restraint: anchors one half and restrains the other to the
    /// template's ideal spacing.
    pub kl_pose: Option<Box<dyn Term>>,

    /// Bend balance across a rigid KL: restrains only the difference between the flanking
    /// stems' angles; not zero at built geometry if asymmetric.
    pub bend_balance: Option<Box<dyn Term>>,

    /// Helix roll about a neighbor at a crossover, the mode that rolls a
    /// sheet or kinks a loop out of plane.
    /// Gradient is the energy's own, the axis differentiated through its fit.
    pub curl: Option<Box<dyn Term>>,

    /// Per-step axis curvature as a two-sided harmonic about the BUILT curvature, calibrated
    /// to dsRNA's persistence length; after `capsule` in [`TERM_ORDER`], so attaching it leaves
    /// the other terms' accumulation order unchanged.
    pub axis_bend: Option<crate::solve::axisbend::AxisBendTerm>,

    /// Directional helix bend at crossovers, in the final crossover stage only; after
    /// `axis_bend` in [`TERM_ORDER`], so attaching it leaves the other terms' order unchanged.
    pub xo_bend: Option<crate::solve::xobend::XoBendTerm>,

    /// The one steric rule over every pair the report's clash finder counts
    /// ([`crate::solve::steric`]); zero at and beyond its onset.
    pub contact: Option<Box<dyn Term>>,

    /// A cryo-EM map as a potential on the sites ([`crate::solve::density`]): attached only by
    /// a relax into a map (`rnatwine relax --map`), never by the model's own build; last in
    /// [`TERM_ORDER`], so attaching it leaves the other terms' order unchanged.
    pub density: Option<Box<dyn Term>>,
}

/// Order [`ElasticModel::energy_gradient`] accumulates the optional terms in.
/// Load-bearing, not cosmetic: a different order won't reproduce a given
/// total bit-for-bit. `stretch`/`bend` precede this list; `contact_gap` is last.
pub const TERM_ORDER: [&str; 13] = [
    "propeller",
    "curl",
    "kl_register",
    "kl_pose",
    "twist",
    "bend_balance",
    "kl_coax",
    "crossover",
    "capsule",
    "axis_bend",
    "xo_bend",
    "contact",
    "density",
];

impl OptionalTerms {
    /// Every attached term, in [`TERM_ORDER`].
    pub(crate) fn attached_mut(&mut self) -> Vec<&mut dyn Term> {
        // Explicit list (not a loop) so the borrow checker sees disjoint field borrows; order must match TERM_ORDER.
        let mut out: Vec<&mut dyn Term> = Vec::with_capacity(TERM_ORDER.len());
        if let Some(t) = self.propeller.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.curl.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.kl_register.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.kl_pose.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.twist.as_mut() {
            out.push(t as &mut dyn Term);
        }
        if let Some(t) = self.bend_balance.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.kl_coax.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.crossover.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.capsule.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.axis_bend.as_mut() {
            out.push(t as &mut dyn Term);
        }
        if let Some(t) = self.xo_bend.as_mut() {
            out.push(t as &mut dyn Term);
        }
        if let Some(t) = self.contact.as_mut() {
            out.push(&mut **t);
        }
        if let Some(t) = self.density.as_mut() {
            out.push(&mut **t);
        }
        out
    }
}

/// An elastic network: vertices, stretch edges, bending triples, repulsion.
#[derive(Debug, Clone)]
pub struct ElasticModel {
    /// `(N, 3)` reference configuration. Rest lengths and rest angles are taken
    /// from this unless overridden.
    pub pos0: Positions,
    pub stretch: StretchEdges,
    pub bend: BendTriples,
    /// Repulsion stiffness.
    pub k_rep: f64,
    /// Optional deviation cap. See [`MaxDev`].
    pub max_dev: MaxDev,
    /// Per-edge covalent walls ([`WallBand`]), parallel to `stretch.edges`. Shorter than
    /// the edge list is allowed: an edge past the end has no wall, so edges appended after
    /// the walls were set are unwalled. Empty means no edge is walled.
    pub wall: Vec<Option<WallBand>>,
    /// The optional physics terms.
    pub terms: OptionalTerms,
    /// When set, [`relax_observed`] solves over copy 0's coordinates alone, every other copy
    /// its image ([`crate::solve::symmetry`]); the energy is still the whole assembly's.
    pub symmetry: Option<crate::solve::symmetry::CyclicSymmetry>,
    /// One gradient buffer per attached term, kept between evaluations so a large
    /// assembly does not allocate and page in fresh buffers on every one.
    scratch: Vec<Vec<f64>>,
}

thread_local! {
    /// Gradient buffers handed back by a minimization's evaluation ([`recycle_grad`]), for the
    /// next pooled evaluation on this thread ([`take_grad`]): a buffer zeroed in place instead of
    /// a fresh allocation of `3N` zeros every evaluation. The values are the same either way.
    static GRAD_SPARE: std::cell::RefCell<Option<Vec<f64>>> = const { std::cell::RefCell::new(None) };
}

/// A zeroed buffer of `len`: this thread's spare one when it has that length, else a new one.
fn take_grad(len: usize) -> Vec<f64> {
    match GRAD_SPARE.with(|c| c.borrow_mut().take()) {
        Some(mut v) if v.len() == len => {
            v.fill(0.0);
            v
        }
        _ => vec![0.0; len],
    }
}

/// Hand an evaluation's gradient back for the next pooled evaluation on this thread, which
/// zeroes it in place instead of allocating a new one.
pub fn recycle_grad(v: Vec<f64>) {
    GRAD_SPARE.with(|c| *c.borrow_mut() = Some(v));
}

/// What [`ElasticModel::energy_gradient_full`] returns.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyGradient {
    pub energy: f64,
    /// Flat `3N` gradient, row-major.
    pub grad: Vec<f64>,
    /// Per-vertex energy share, for strain-density coloring in the GUI;
    /// `None` unless asked for. Not a partition of the total: only stretch,
    /// bending and point contact are split, so `per_vertex.sum() < energy` when an object term is attached.
    pub per_vertex: Option<Vec<f64>>,
    /// Per-term energy in accumulation order, keyed by slot name. `None`
    /// unless asked for.
    pub terms: Option<Vec<(&'static str, f64)>>,
}

impl EnergyGradient {
    /// The L-infinity gradient norm, `max |g_i|` — the largest single-
    /// coordinate force. Not comparable to an L2 norm over all parameters;
    /// the two diverge as problem size grows.
    #[must_use]
    pub fn grad_inf(&self) -> f64 {
        self.grad.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    }

    /// One term's energy, by slot name. `None` if not itemised or absent.
    #[must_use]
    pub fn term(&self, name: &str) -> Option<f64> {
        self.terms.as_ref()?.iter().find(|(n, _)| *n == name).map(|(_, e)| *e)
    }
}

impl ElasticModel {
    /// Build a model, defaulting rest lengths/angles from `pos0`; `k_edge`/`k_bend`
    /// accept one value (broadcast) or one per edge/triple.
    /// Errors with [`Error::Inconsistent`] on a length/index mismatch with `pos0`.
    pub fn new(
        pos0: Positions,
        edges: Vec<(usize, usize)>,
        k_edge: &[f64],
        rest_len: Option<Vec<f64>>,
        triples: Vec<(usize, usize, usize)>,
        k_bend: &[f64],
        rest_angle: Option<Vec<f64>>,
    ) -> Result<Self> {
        let n = pos0.len();
        let m = edges.len();
        let t = triples.len();

        for &(a, b) in &edges {
            if a >= n || b >= n {
                return Err(Error::Inconsistent(format!(
                    "edge ({a}, {b}) is out of range for {n} vertices"
                )));
            }
        }
        for &(a, b, c) in &triples {
            if a >= n || b >= n || c >= n {
                return Err(Error::Inconsistent(format!(
                    "triple ({a}, {b}, {c}) is out of range for {n} vertices"
                )));
            }
        }

        let k_edge = broadcast(k_edge, m, "k_edge")?;
        let k_bend = broadcast(k_bend, t, "k_bend")?;

        let rest_len = match rest_len {
            Some(v) if v.len() == m => v,
            Some(v) => {
                return Err(Error::Inconsistent(format!(
                    "rest_len has {} entries for {m} edges",
                    v.len()
                )))
            }
            None => edges.iter().map(|&(a, b)| pos0.dist(a, b)).collect(),
        };

        let rest_angle = match rest_angle {
            Some(v) if v.len() == t => v,
            Some(v) => {
                return Err(Error::Inconsistent(format!(
                    "rest_angle has {} entries for {t} triples",
                    v.len()
                )))
            }
            None => angles(&pos0, &triples),
        };

        let l_avg = voronoi_lengths(&pos0, &triples);

        Ok(Self {
            pos0,
            stretch: StretchEdges { edges, k_edge, rest_len },
            bend: BendTriples { triples, k_bend, rest_angle, l_avg },
            k_rep: 0.0,
            max_dev: MaxDev::None,
            wall: Vec::new(),
            terms: OptionalTerms::default(),
            symmetry: None,
            scratch: Vec::new(),
        })
    }

    /// Wall every edge whose `covalent` entry is true with `band`; the others get none.
    /// Replaces any earlier wall list. Errors when `covalent` is longer than the edge list.
    pub fn set_covalent_wall(&mut self, covalent: &[bool], band: WallBand) -> Result<usize> {
        if covalent.len() > self.stretch.len() {
            return Err(Error::Inconsistent(format!(
                "covalent mask has {} entries for {} edges",
                covalent.len(),
                self.stretch.len()
            )));
        }
        self.wall = covalent.iter().map(|&c| c.then_some(band)).collect();
        Ok(covalent.iter().filter(|&&c| c).count())
    }

    /// Append bending triples resting at their `pos0` angles, with `pos0` Voronoi lengths,
    /// one stiffness per triple. Errors on an index out of range or a length mismatch.
    pub fn append_bend_triples(
        &mut self,
        triples: &[(usize, usize, usize)],
        k_bend: &[f64],
    ) -> Result<()> {
        if k_bend.len() != triples.len() {
            return Err(Error::Inconsistent(format!(
                "k_bend has {} entries for {} triples",
                k_bend.len(),
                triples.len()
            )));
        }
        let n = self.pos0.len();
        for &(a, b, c) in triples {
            if a >= n || b >= n || c >= n {
                return Err(Error::Inconsistent(format!(
                    "triple ({a}, {b}, {c}) is out of range for {n} vertices"
                )));
            }
        }
        self.bend.rest_angle.extend(angles(&self.pos0, triples));
        self.bend.l_avg.extend(voronoi_lengths(&self.pos0, triples));
        self.bend.triples.extend_from_slice(triples);
        self.bend.k_bend.extend_from_slice(k_bend);
        Ok(())
    }

    /// [`Self::append_bend_triples`] with the rest angles and Voronoi lengths read on `rest`
    /// rather than the model's own built geometry: a triple across a joint between copies rests
    /// where the joint is seated ([`crate::model::stacking::seated_frame`]).
    ///
    /// # Errors
    /// As [`Self::append_bend_triples`], and when `rest` does not hold one row per vertex.
    pub fn append_bend_triples_rested(
        &mut self,
        triples: &[(usize, usize, usize)],
        k_bend: &[f64],
        rest: &Positions,
    ) -> Result<()> {
        if rest.len() != self.pos0.len() {
            return Err(Error::Inconsistent(format!(
                "rest geometry has {} rows for {} vertices",
                rest.len(),
                self.pos0.len()
            )));
        }
        let n = self.bend.triples.len();
        self.append_bend_triples(triples, k_bend)?;
        let (ra, rl) = (angles(rest, triples), voronoi_lengths(rest, triples));
        self.bend.rest_angle[n..].copy_from_slice(&ra);
        self.bend.l_avg[n..].copy_from_slice(&rl);
        Ok(())
    }

    /// Stretch edges whose current length lies outside their wall band, and the number
    /// of walled edges. `(outside, walled)`.
    #[must_use]
    pub fn wall_violations(&self, pos: &Positions) -> (usize, usize) {
        let mut outside = 0;
        let mut walled = 0;
        for (k, w) in self.wall.iter().enumerate() {
            let Some(w) = w else { continue };
            walled += 1;
            let (i, j) = self.stretch.edges[k];
            if w.overshoot(pos.dist(i, j) - self.stretch.rest_len[k]) != 0.0 {
                outside += 1;
            }
        }
        (outside, walled)
    }

    /// `N`, the vertex count.
    #[must_use]
    pub fn n(&self) -> usize {
        self.pos0.len()
    }

    /// The bonded truss alone: every stretch edge and bending triple, at the stiffness each has,
    /// rested on `rest` (lengths, angles and Voronoi lengths read there), with no optional term,
    /// repulsion, deviation cap, wall or symmetry. Stress-free at `rest`, so its Hessian there is
    /// the material part `J' K J`, positive semidefinite (refactor step R14).
    #[must_use]
    pub fn truss_at(&self, rest: &Positions) -> Self {
        let mut stretch = self.stretch.clone();
        for (e, &(i, j)) in stretch.edges.iter().enumerate() {
            stretch.rest_len[e] = rest.dist(i, j);
        }
        let mut bend = self.bend.clone();
        bend.rest_angle = angles(rest, &bend.triples);
        bend.l_avg = voronoi_lengths(rest, &bend.triples);
        Self {
            pos0: rest.clone(),
            stretch,
            bend,
            k_rep: 0.0,
            max_dev: MaxDev::None,
            wall: Vec::new(),
            terms: OptionalTerms::default(),
            symmetry: None,
            scratch: Vec::new(),
        }
    }

    /// Turning angles at each triple's middle vertex, radians.
    /// Denominator is guarded against zero; the `arccos` argument is
    /// clipped to `[-1, 1]` to avoid a rounding excursion returning NaN.
    #[must_use]
    pub fn angles(&self, pos: &Positions) -> Vec<f64> {
        angles(pos, &self.bend.triples)
    }

    /// Bending triples for each chain of vertex indices.
    #[must_use]
    pub fn chain_triples(chains: &[Vec<usize>]) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        for ch in chains {
            for t in 0..ch.len().saturating_sub(2) {
                out.push((ch[t], ch[t + 1], ch[t + 2]));
            }
        }
        out
    }

    /// Total energy and its analytic gradient at `pos`.
    /// Gradient is flat `3N`, row-major, matching [`Positions::as_slice`],
    /// ready for the minimizer; see [`Self::energy_gradient_full`] for the itemised split.
    pub fn energy_gradient(&mut self, pos: &Positions) -> (f64, Vec<f64>) {
        let out = self.energy_gradient_full(pos, false, false);
        (out.energy, out.grad)
    }

    /// Energy, gradient, and optionally the per-vertex split and per-term
    /// itemisation; the itemisation must reproduce the total exactly.
    /// Accumulation order is stretch, bend, [`TERM_ORDER`], then `contact_gap` — not negotiable, float addition isn't associative.
    #[allow(clippy::too_many_lines)]
    pub fn energy_gradient_full(
        &mut self,
        pos: &Positions,
        per_vertex: bool,
        itemise: bool,
    ) -> EnergyGradient {
        let n = pos.len();
        let mut grad = take_grad(n * 3);
        let mut ev = if per_vertex { vec![0.0; n] } else { Vec::new() };
        let mut terms: Vec<(&'static str, f64)> = Vec::new();
        let mut e_total = 0.0;

        // ── stretch ──────────────────────────────────────────────────────────
        let e_stretch = self.stretch_energy_gradient(pos, &mut grad, per_vertex.then_some(&mut ev));
        e_total += e_stretch;
        if itemise {
            terms.push(("stretch", e_stretch));
        }

        // ── bending ──────────────────────────────────────────────────────────
        let e_bend = self.bend_energy_gradient(pos, &mut grad, per_vertex.then_some(&mut ev));
        e_total += e_bend;
        if itemise {
            terms.push(("bend", e_bend));
        }

        // Each term gets a zeroed scratch buffer added in whole, to keep summation order fixed.
        let attached = self.terms.attached_mut();
        let cap = crate::solve::pool::thread_cap();
        // Not on a thread marked serial: a search running several solves at once has given
        // each its own thread, and terms fanned out under each would multiply the threads.
        let parallel = !per_vertex
            && !crate::solve::pool::serial_on_this_thread()
            && n >= PARALLEL_TERMS_MIN_NT
            && attached.len() > 1
            && cap.is_none_or(|c| c > 1)
            && std::thread::available_parallelism().map_or(1, std::num::NonZero::get) > 1;
        if parallel {
            // The same per-term buffers, filled concurrently, then added in the serial order:
            // every term on its own thread, or under a thread cap that many at a time.
            let mut bufs = std::mem::take(&mut self.scratch);
            bufs.resize_with(attached.len(), Vec::new);
            let per = cap.unwrap_or(attached.len());
            let mut jobs: Vec<(&mut dyn Term, &mut Vec<f64>)> =
                attached.into_iter().zip(bufs.iter_mut()).collect();
            let mut filled: Vec<(&'static str, f64)> = Vec::with_capacity(jobs.len());
            for group in jobs.chunks_mut(per) {
                filled.extend(std::thread::scope(|sc| {
                    let handles: Vec<_> = group
                        .iter_mut()
                        .map(|(t, buf)| {
                            sc.spawn(move || {
                                buf.clear();
                                buf.resize(n * 3, 0.0);
                                let e = t.energy_gradient(pos, buf);
                                (t.name(), e)
                            })
                        })
                        .collect();
                    handles
                        .into_iter()
                        .map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
                        .collect::<Vec<_>>()
                }));
            }
            drop(jobs);
            for ((name, e), buf) in filled.into_iter().zip(bufs.iter()) {
                e_total += e;
                for (g, s) in grad.iter_mut().zip(buf.iter()) {
                    *g += *s;
                }
                if itemise {
                    terms.push((name, e));
                }
            }
            self.scratch = bufs;
        } else {
            // The first per-term buffer, kept on the model between evaluations.
            let mut bufs = std::mem::take(&mut self.scratch);
            if bufs.is_empty() {
                bufs.push(Vec::new());
            }
            let scratch = &mut bufs[0];
            scratch.clear();
            scratch.resize(n * 3, 0.0);
            for t in attached {
                scratch.iter_mut().for_each(|x| *x = 0.0);
                let e = t.energy_gradient(pos, scratch);
                e_total += e;
                for (g, s) in grad.iter_mut().zip(scratch.iter()) {
                    *g += *s;
                }
                if itemise {
                    terms.push((t.name(), e));
                }
                if per_vertex {
                    t.per_vertex_energy(pos, &mut ev);
                }
            }
            self.scratch = bufs;
        }

        // Soft repulsion between non-excluded pairs closer than `contact_gap`, active
        // only when `k_rep > 0`.
        if let Some(gap) = self.terms.contact_gap.filter(|g| *g != 0.0) {
            if self.k_rep > 0.0 {
                let e = self.inline_repulsion(pos, gap, &mut grad, per_vertex.then_some(&mut ev));
                e_total += e;
                if itemise {
                    terms.push(("contact_gap", e));
                }
            }
        }

        EnergyGradient {
            energy: e_total,
            grad,
            per_vertex: if per_vertex { Some(ev) } else { None },
            terms: if itemise { Some(terms) } else { None },
        }
    }

    /// Every term's energy and its own gradient at `pos`, each in a buffer of its own, in the
    /// order and under the names [`Self::energy_gradient_full`] itemises them; serial. For a
    /// per-term gradient check ([`crate::solve::gradcheck::term_gradient_probe`]): the sum of
    /// the energies is the model's energy, and of the gradients its gradient up to the order
    /// of summation.
    pub fn itemised_gradients(&mut self, pos: &Positions) -> Vec<(&'static str, f64, Vec<f64>)> {
        let n = pos.len();
        let mut out = Vec::new();
        let mut g = vec![0.0; n * 3];
        let e = self.stretch_energy_gradient(pos, &mut g, None);
        out.push(("stretch", e, g));
        let mut g = vec![0.0; n * 3];
        let e = self.bend_energy_gradient(pos, &mut g, None);
        out.push(("bend", e, g));
        for t in self.terms.attached_mut() {
            let mut g = vec![0.0; n * 3];
            let e = t.energy_gradient(pos, &mut g);
            out.push((t.name(), e, g));
        }
        if let Some(gap) = self.terms.contact_gap.filter(|g| *g != 0.0) {
            if self.k_rep > 0.0 {
                let mut g = vec![0.0; n * 3];
                let e = self.inline_repulsion(pos, gap, &mut g, None);
                out.push(("contact_gap", e, g));
            }
        }
        out
    }

    /// Run `f` with an evaluation of this model's energy and gradient at a position set:
    /// [`Self::energy_gradient_full`] without the per-vertex split or the itemisation. From
    /// [`crate::solve::pool::POOL_MIN_NT`] nucleotides the attached terms run on threads that
    /// stand for the call ([`crate::solve::pool`]), bit-identical to the serial evaluation.
    /// The terms are with those threads while `f` runs, so `f` reaches the model only
    /// through the evaluation it is handed.
    pub fn with_evaluator<R>(
        &mut self,
        f: impl FnOnce(&mut dyn FnMut(&Positions) -> EnergyGradient) -> R,
    ) -> R {
        let n = self.n();
        let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
        let workers = crate::solve::pool::workers_for(
            n,
            self.terms.attached_mut().len(),
            cores,
            crate::solve::pool::thread_cap(),
        );
        if workers == 0 {
            return f(&mut |p: &Positions| self.energy_gradient_full(p, false, false));
        }
        let mut terms = std::mem::take(&mut self.terms);
        let gap = terms.contact_gap;
        let out = {
            let model: &Self = self;
            crate::solve::pool::run(workers, terms.attached_mut(), n, |tp| {
                f(&mut |p: &Positions| model.pooled_energy(p, gap, tp))
            })
        };
        self.terms = terms;
        out
    }

    /// A model with no vertices, edges or terms: what
    /// [`crate::solve::dombend::DomainBendModel::with_evaluator`] leaves in place of the model
    /// it lends to an evaluation, until the call ends.
    pub(crate) fn detached() -> Self {
        Self {
            pos0: Positions::from_rows(&[]),
            stretch: StretchEdges::default(),
            bend: BendTriples::default(),
            k_rep: 0.0,
            max_dev: MaxDev::None,
            wall: Vec::new(),
            terms: OptionalTerms::default(),
            symmetry: None,
            scratch: Vec::new(),
        }
    }

    /// [`Self::energy_gradient_full`]'s sums, with the attached terms on `tp`: stretch and
    /// bending here while the threads take the terms, then the terms' buffers added in
    /// attachment order, then contact. The model's own `terms` are empty meanwhile, so the
    /// contact onset `gap` is passed in.
    fn pooled_energy(
        &self,
        pos: &Positions,
        gap: Option<f64>,
        tp: &crate::solve::pool::TermPool<'_, '_>,
    ) -> EnergyGradient {
        tp.start(pos);
        let n = pos.len();
        let mut grad = take_grad(n * 3);
        let mut e_total = 0.0;
        e_total += self.stretch_energy_gradient(pos, &mut grad, None);
        e_total += self.bend_energy_gradient(pos, &mut grad, None);
        tp.finish_into(&mut e_total, &mut grad);
        if let Some(gap) = gap.filter(|g| *g != 0.0) {
            if self.k_rep > 0.0 {
                e_total += self.inline_repulsion(pos, gap, &mut grad, None);
            }
        }
        EnergyGradient { energy: e_total, grad, per_vertex: None, terms: None }
    }

    /// Stretch energy, gradient and per-vertex split.
    ///
    /// Harmonic in the deviation from rest, **or** force-capped where [`MaxDev`] says so:
    ///
    /// ```text
    /// |dev| <= cap:   E = 1/2 k dev^2                  dE/dL = k dev
    /// |dev| >  cap:   E = 1/2 k cap^2 + k cap (|dev| - cap)
    ///                                                  dE/dL = k cap sign(dev)
    /// ```
    ///
    /// Value and slope agree at `|dev| = cap` (tested by [`crate::solve::gradcheck`] at the
    /// knee). A walled edge ([`WallBand`]) adds `1/2 k_wall over^2` for the overshoot past its
    /// band.
    fn stretch_energy_gradient(
        &self,
        pos: &Positions,
        grad: &mut [f64],
        mut ev: Option<&mut Vec<f64>>,
    ) -> f64 {
        let mut e_total = 0.0;
        for (k, &(i, j)) in self.stretch.edges.iter().enumerate() {
            let d = sub(pos.row(j), pos.row(i));
            let l = norm(d);
            // A coincident pair (`l <= 1e-12`) gets a unit divisor rather than
            // dividing by zero; the energy still uses the true `l`.
            let ls = if l > 1e-12 { l } else { 1.0 };
            let dev = l - self.stretch.rest_len[k];
            let ke = self.stretch.k_edge[k];

            let (e_edge, coef) = match self.max_dev.get(k) {
                None => (0.5 * ke * dev * dev, ke * dev),
                Some(cap) if dev.abs() > cap => {
                    let a = dev.abs();
                    (0.5 * ke * cap * cap + ke * cap * (a - cap), ke * cap * dev.signum())
                }
                Some(_) => (0.5 * ke * dev * dev, ke * dev),
            };
            let (e_edge, coef) = match self.wall.get(k).copied().flatten() {
                Some(w) => {
                    let over = w.overshoot(dev);
                    if over == 0.0 {
                        (e_edge, coef)
                    } else {
                        (e_edge + 0.5 * w.k * over * over, coef + w.k * over)
                    }
                }
                None => (e_edge, coef),
            };
            e_total += e_edge;

            let f = coef / ls;
            for c in 0..3 {
                grad[j * 3 + c] += f * d[c];
                grad[i * 3 + c] -= f * d[c];
            }
            if let Some(v) = ev.as_deref_mut() {
                v[i] += 0.5 * e_edge;
                v[j] += 0.5 * e_edge;
            }
        }
        e_total
    }

    /// Bending energy, gradient and per-vertex split:
    /// `E = 1/2 (k_bend / l_avg) (theta - rest_angle)^2` per triple.
    /// `sin(theta)` is floored via `sqrt(max(1 - cos^2, 1e-12))` to bound the force at a singular (straight/folded) triple.
    fn bend_energy_gradient(
        &self,
        pos: &Positions,
        grad: &mut [f64],
        mut ev: Option<&mut Vec<f64>>,
    ) -> f64 {
        // Skip entirely when all triples have zero stiffness, to avoid a NaN from the singular 1/sin factor.
        if self.bend.triples.is_empty() || self.bend.k_bend.iter().all(|&k| k == 0.0) {
            return 0.0;
        }
        let mut e_total = 0.0;
        for (t, &(a, b, c)) in self.bend.triples.iter().enumerate() {
            let e1 = sub(pos.row(b), pos.row(a));
            let e2 = sub(pos.row(c), pos.row(b));
            let n1 = norm(e1);
            let n2 = norm(e2);
            let n1s = if n1 > 1e-12 { n1 } else { 1.0 };
            let n2s = if n2 > 1e-12 { n2 } else { 1.0 };
            let u1 = [e1[0] / n1s, e1[1] / n1s, e1[2] / n1s];
            let u2 = [e2[0] / n2s, e2[1] / n2s, e2[2] / n2s];
            let cos = dot(u1, u2).clamp(-1.0, 1.0);
            let th = cos.acos();
            let dth = th - self.bend.rest_angle[t];
            let kb = self.bend.k_bend[t] / self.bend.l_avg[t];
            let e_tri = 0.5 * kb * dth * dth;
            e_total += e_tri;

            let sin = (1.0 - cos * cos).max(1e-12).sqrt();
            let de_dcos = -(kb * dth) / sin;
            // dcos/de1 = (u2 - cos u1) / |e1|;  dcos/de2 = (u1 - cos u2) / |e2|
            let mut ga = [0.0; 3];
            let mut gc = [0.0; 3];
            for k in 0..3 {
                let dc_de1 = (u2[k] - cos * u1[k]) / n1s;
                let dc_de2 = (u1[k] - cos * u2[k]) / n2s;
                ga[k] = -de_dcos * dc_de1;
                gc[k] = de_dcos * dc_de2;
            }
            for k in 0..3 {
                grad[a * 3 + k] += ga[k];
                grad[b * 3 + k] -= ga[k] + gc[k];
                grad[c * 3 + k] += gc[k];
            }
            if let Some(v) = ev.as_deref_mut() {
                // Shares energy equally across the triple's three vertices; accumulates even if indices coincide.
                v[a] += e_tri / 3.0;
                v[b] += e_tri / 3.0;
                v[c] += e_tri / 3.0;
            }
        }
        e_total
    }

    /// Inline soft repulsion over all non-excluded pairs closer than `gap`.
    fn inline_repulsion(
        &self,
        pos: &Positions,
        gap: f64,
        grad: &mut [f64],
        mut ev: Option<&mut Vec<f64>>,
    ) -> f64 {
        let ex = self.exclusions();
        let mut e_total = 0.0;
        for (p, q) in crate::solve::neighbor::pairs_within(pos, gap) {
            if ex.contains(&(p.min(q), p.max(q))) {
                continue;
            }
            let dv = sub(pos.row(q), pos.row(p));
            let dd = norm(dv);
            // A coincident pair (`dd <= 1e-12`) is dropped under this quadratic
            // form, which is safe because the energy stays bounded.
            if !(dd > 1e-12 && dd < gap) {
                continue;
            }
            let pen = gap - dd;
            let e_rep = 0.5 * self.k_rep * pen * pen;
            e_total += e_rep;
            let f = -self.k_rep * pen / dd;
            for c in 0..3 {
                grad[q * 3 + c] += f * dv[c];
                grad[p * 3 + c] -= f * dv[c];
            }
            if let Some(v) = ev.as_deref_mut() {
                v[p] += 0.5 * e_rep;
                v[q] += 0.5 * e_rep;
            }
        }
        e_total
    }

    /// Bonded and shared-triple pairs, excluded from repulsion. Excludes the
    /// `(a, c)` pair of every triple, not just the two bonded legs.
    #[must_use]
    pub fn exclusions(&self) -> std::collections::HashSet<(usize, usize)> {
        let mut ex = std::collections::HashSet::new();
        for &(a, b) in &self.stretch.edges {
            ex.insert((a.min(b), a.max(b)));
        }
        for &(a, b, c) in &self.bend.triples {
            for (p, q) in [(a, b), (b, c), (a, c)] {
                ex.insert((p.min(q), p.max(q)));
            }
        }
        ex
    }
}

/// Gradient ratio above which the stall remedies (the curl polish, the stall kicks) treat a final
/// relax as unfinished. Set in the gap between clean exits (up to 4.09e-5) and stalled ones (from
/// 9.22e-5) on the reference set. Not a label: `converged` is the gradient stop alone
/// ([`crate::solve::lbfgs::GRAD_STOP_PN`]).
pub const STALL_GRAD_RATIO: f64 = 6.0e-5;

/// Reference gradient (`|g|_inf`, pN) at or below which a build is already a minimum and the
/// gradient ratio measures nothing against it: a millionth of the thermal force scale (kT/nm,
/// 4.1 pN at 298 K). A build whose every rest is drawn from itself sits at zero energy with a
/// gradient of rounding (1.0e-9 pN on a 123-nt monomer), and any end over that reads a ratio of
/// hundreds; the fold then measures against its start's gradient instead
/// (`pipeline::fold_plain_observed`).
pub const STALL_REF_FLOOR: f64 = 1.0e-6;

/// A single evaluation ([`ElasticModel::energy_gradient_full`]) of a model at least this many
/// nucleotides evaluates its attached terms on threads started for it (bit-identical: fixed
/// buffer order); below it the thread start costs more. A minimization instead keeps threads
/// standing for its whole run ([`ElasticModel::with_evaluator`], from
/// [`crate::solve::pool::POOL_MIN_NT`]).
pub const PARALLEL_TERMS_MIN_NT: usize = 4000;

/// The outcome of a relaxation.
#[derive(Debug, Clone)]
pub struct RelaxResult {
    /// Whether the final energy is finite. This is **not** the minimizer's
    /// `success` flag.
    pub ok: bool,
    pub pos: Positions,
    /// Final energy.
    pub energy: f64,
    /// Energy at the starting configuration.
    pub energy0: f64,
    /// L-infinity gradient norm over the FREE vertices — largest single-
    /// coordinate force. Not comparable to an L2 norm reported elsewhere;
    /// normalise by the starting norm and compare via [`Self::grad_ratio`].
    pub grad_norm: f64,
    /// The same norm at the starting structure, so the ratio is available
    /// without a second evaluation.
    pub grad_norm0: f64,
    pub n_iter: usize,
    pub n_fev: usize,
    /// The minimizer's message. Its **text** is load-bearing: `termination`
    /// classifies by matching against it.
    pub message: &'static str,
    /// The three-outcome classification, carried here so a caller cannot read
    /// the energy without the label being at hand.
    pub termination: crate::model::Termination,
    /// The `stalled` label ([`crate::model::Termination::Stalled`]): the energy stopped falling
    /// above the gradient stop once every fresh start was spent. Never true for any other label.
    pub stalled: bool,
    /// Per-vertex energy at the final structure, when asked for.
    pub per_vertex_energy: Option<Vec<f64>>,
    /// The exact-Hessian preconditioner's record ([`crate::solve::precond`]); `None` when the
    /// solve had none.
    pub precond: Option<crate::solve::lbfgs::PrecondStats>,
}

impl RelaxResult {
    /// Whether this record is a stall: its label is `stalled`. A property of the exit and the
    /// final gradient, so it does not change with `grad_norm0`.
    #[must_use]
    pub fn is_stall(&self) -> bool {
        self.termination == crate::model::Termination::Stalled
    }

    /// Whether [`Self::grad_ratio`] measures anything: the gradient it is measured against is
    /// above [`STALL_REF_FLOOR`]. Not when the start is already a minimum.
    #[must_use]
    pub fn ratio_measures(&self) -> bool {
        self.grad_norm0 > STALL_REF_FLOOR
    }

    /// [`Self::grad_ratio`] above [`STALL_GRAD_RATIO`], where the ratio measures anything
    /// ([`Self::ratio_measures`]): the stall remedies' trigger.
    #[must_use]
    pub fn above_stall_ratio(&self) -> bool {
        self.ratio_measures() && self.grad_ratio() > STALL_GRAD_RATIO
    }

    /// The termination label ([`crate::model::Termination::label_with_stall`]).
    #[must_use]
    pub fn termination_label(&self) -> String {
        crate::model::Termination::label_with_stall(
            self.termination,
            self.stalled,
            self.grad_ratio(),
        )
    }

    /// `grad_norm / grad_norm0`: dimensionless progress, comparable across
    /// designs and routes. Do not call a capped run converged or
    /// unconverged without quoting this ratio.
    #[must_use]
    pub fn grad_ratio(&self) -> f64 {
        if self.grad_norm0 > 0.0 {
            self.grad_norm / self.grad_norm0
        } else {
            0.0
        }
    }

    /// A one-line report including the termination label and gradient ratio.
    #[must_use]
    pub fn report(&self) -> String {
        format!(
            "elastic relax [{}]  E {:.6} -> {:.6}  |g|_inf {:.3e} (ratio {:.2e})  \
             {} iter / {} f-evals\n  {}",
            self.termination_label(),
            self.energy0,
            self.energy,
            self.grad_norm,
            self.grad_ratio(),
            self.n_iter,
            self.n_fev,
            self.message
        )
    }
}

/// Minimise the elastic energy under Dirichlet boundary conditions.
/// `fixed` names vertices held at `fixed_targets`; they are REMOVED from
/// the free variables entirely, not bounded, for better conditioning.
pub fn relax(
    model: &mut ElasticModel,
    pos_init: Option<&Positions>,
    fixed: &[usize],
    fixed_targets: Option<&[[f64; 3]]>,
    opt: &crate::solve::lbfgs::Options,
    per_vertex: bool,
) -> Result<RelaxResult> {
    match relax_observed(
        model,
        pos_init,
        fixed,
        fixed_targets,
        opt,
        per_vertex,
        &mut crate::solve::lbfgs::NoObserver,
    )? {
        RelaxOutcome::Completed(r) => Ok(*r),
        RelaxOutcome::Cancelled { .. } => {
            unreachable!("NoObserver cannot cancel; see lbfgs::Outcome")
        }
    }
}

/// What [`relax_observed`] returns.
/// A cancelled solve carries no coordinates: the reached iterate isn't a
/// minimum. Get partial geometry via the observer, which sees every iterate.
#[derive(Debug, Clone)]
pub enum RelaxOutcome {
    /// The solve finished.
    Completed(Box<RelaxResult>),
    /// The observer stopped it. No result.
    Cancelled {
        /// Iterations completed.
        n_iter: usize,
        /// Objective evaluations.
        n_fev: usize,
    },
}

/// [`relax`] with an observer, for progress reporting and cancellation.
/// The observer sees the free-variable vector only; fixed rows aren't in it.
/// Under [`ElasticModel::symmetry`] the variables are copy 0's coordinates and the result is
/// exactly symmetric; the observer sees every copy, and `fixed` must be empty.
/// Errors: as [`relax`].
pub fn relax_observed<O>(
    model: &mut ElasticModel,
    pos_init: Option<&Positions>,
    fixed: &[usize],
    fixed_targets: Option<&[[f64; 3]]>,
    opt: &crate::solve::lbfgs::Options,
    per_vertex: bool,
    obs: &mut O,
) -> Result<RelaxOutcome>
where
    O: crate::solve::lbfgs::Observer + ?Sized,
{
    let n = model.n();
    let mut pos = pos_init.unwrap_or(&model.pos0).clone();
    if pos.len() != n {
        return Err(Error::Inconsistent(format!(
            "pos_init has {} vertices, the model has {n}",
            pos.len()
        )));
    }
    for &i in fixed {
        if i >= n {
            return Err(Error::Inconsistent(format!(
                "fixed index {i} is out of range for {n} vertices"
            )));
        }
    }
    if let Some(sym) = model.symmetry.clone() {
        if !fixed.is_empty() || sym.copies * sym.copy_nt != n {
            return Err(Error::Inconsistent(format!(
                "a symmetric solve holds no vertex fixed and covers every site: {} fixed, {} \
                 copies of {} for {n} sites",
                fixed.len(),
                sym.copies,
                sym.copy_nt
            )));
        }
        return relax_symmetric(model, &pos, &sym, opt, per_vertex, obs);
    }
    if let Some(t) = fixed_targets {
        if t.len() != fixed.len() {
            return Err(Error::Inconsistent(format!(
                "fixed_targets has {} rows for {} fixed vertices",
                t.len(),
                fixed.len()
            )));
        }
        for (k, &i) in fixed.iter().enumerate() {
            pos.set_row(i, t[k]);
        }
    }

    // Free set is sorted and deduplicated; a different order gives the minimiser a permuted problem.
    let fixed_set: std::collections::BTreeSet<usize> = fixed.iter().copied().collect();
    let free: Vec<usize> = (0..n).filter(|i| !fixed_set.contains(i)).collect();

    let mut x0 = Vec::with_capacity(free.len() * 3);
    for &i in &free {
        x0.extend_from_slice(&pos.row(i));
    }

    let eg0 = model.energy_gradient_full(&pos, false, false);
    let energy0 = eg0.energy;
    let grad_norm0 = free
        .iter()
        .flat_map(|&i| (0..3).map(move |c| i * 3 + c))
        .fold(0.0_f64, |m, k| m.max(eg0.grad[k].abs()));

    // The exact-Hessian preconditioner on the free sites (`solve::precond`), on the schedule
    // of `opt.precondition`.
    let mut map = vec![None; n];
    for (k, &i) in free.iter().enumerate() {
        map[i] = Some(k);
    }
    let base = pos.clone();
    let free_pc = free.clone();
    let mut pc = crate::solve::precond::ModelPrecond::new(
        crate::solve::hessian::PatternSource::of(model),
        crate::solve::precond::SiteMap::Free(map),
        free.len(),
        Box::new(move |x: &[f64]| {
            let mut p = base.clone();
            for (k, &i) in free_pc.iter().enumerate() {
                p.set_row(i, [x[k * 3], x[k * 3 + 1], x[k * 3 + 2]]);
            }
            p
        }),
    );

    // Scatter the free coordinates into a full position array, leaving the fixed
    // rows at their held values.
    let mut work = pos.clone();
    let mut seen = pos.clone();
    let res = {
        let free_ref = &free;
        let work_ref = &mut work;
        // The positions the shape stop superposes: every site, the fixed ones where they are held.
        let mut shape = |x: &[f64]| -> Vec<crate::geom::Vec3> {
            for (k, &i) in free_ref.iter().enumerate() {
                seen.set_row(i, [x[k * 3], x[k * 3 + 1], x[k * 3 + 2]]);
            }
            seen.rows().collect()
        };
        let pc_ref: &mut dyn crate::solve::lbfgs::Preconditioner = &mut pc;
        model.with_evaluator(|eval| {
            crate::solve::lbfgs::minimize_preconditioned(
                |x: &[f64], g: &mut [f64]| {
                    for (k, &i) in free_ref.iter().enumerate() {
                        work_ref.set_row(i, [x[k * 3], x[k * 3 + 1], x[k * 3 + 2]]);
                    }
                    let out = eval(work_ref);
                    for (k, &i) in free_ref.iter().enumerate() {
                        g[k * 3] = out.grad[i * 3];
                        g[k * 3 + 1] = out.grad[i * 3 + 1];
                        g[k * 3 + 2] = out.grad[i * 3 + 2];
                    }
                    let e = out.energy;
                    recycle_grad(out.grad);
                    e
                },
                &x0,
                opt,
                obs,
                Some(&mut shape),
                Some(pc_ref),
            )
        })
    };
    let res = match res {
        crate::solve::lbfgs::Outcome::Completed(r) => *r,
        crate::solve::lbfgs::Outcome::Cancelled { n_iter, n_fev } => {
            return Ok(RelaxOutcome::Cancelled { n_iter, n_fev })
        }
    };

    let mut final_pos = pos.clone();
    for (k, &i) in free.iter().enumerate() {
        final_pos.set_row(i, [res.x[k * 3], res.x[k * 3 + 1], res.x[k * 3 + 2]]);
    }
    let eg = model.energy_gradient_full(&final_pos, per_vertex, false);
    let grad_norm = free
        .iter()
        .flat_map(|&i| (0..3).map(move |c| i * 3 + c))
        .fold(0.0_f64, |m, k| m.max(eg.grad[k].abs()));
    Ok(RelaxOutcome::Completed(Box::new(relax_result(
        &res, final_pos, eg, grad_norm, energy0, grad_norm0,
    ))))
}

/// [`relax_observed`] under `sym`: L-BFGS over copy 0's coordinates, each evaluation the whole
/// assembly's energy at the expansion and its gradient folded back onto copy 0. The start is
/// copy 0's rows of `pos`, expanded; the gradient norms reported are the whole assembly's.
fn relax_symmetric<O>(
    model: &mut ElasticModel,
    pos: &Positions,
    sym: &crate::solve::symmetry::CyclicSymmetry,
    opt: &crate::solve::lbfgs::Options,
    per_vertex: bool,
    obs: &mut O,
) -> Result<RelaxOutcome>
where
    O: crate::solve::lbfgs::Observer + ?Sized,
{
    let x0 = sym.copy0(pos);
    let mut work = pos.clone();
    sym.expand(&x0, &mut work);
    // The preconditioner over copy 0's sites: every model site is its copy-0 image's.
    let mut full_pc = pos.clone();
    let mut pc = crate::solve::precond::ModelPrecond::new(
        crate::solve::hessian::PatternSource::of(model),
        crate::solve::precond::SiteMap::Copy0 { copy_nt: sym.copy_nt },
        sym.copy_nt,
        Box::new(move |x: &[f64]| {
            sym.expand(x, &mut full_pc);
            full_pc.clone()
        }),
    );
    let eg0 = model.energy_gradient_full(&work, false, false);
    let (energy0, grad_norm0) = (eg0.energy, eg0.grad_inf());
    let res = {
        let work_ref = &mut work;
        let mut seen = Expanded { sym, outer: obs, full: pos.clone() };
        // The shape stop superposes the whole assembly, so a copy turning about an axis other
        // than the symmetry's still reads as a change of shape.
        let mut full = pos.clone();
        let mut shape = |x: &[f64]| -> Vec<crate::geom::Vec3> {
            sym.expand(x, &mut full);
            full.rows().collect()
        };
        let pc_ref: &mut dyn crate::solve::lbfgs::Preconditioner = &mut pc;
        model.with_evaluator(|eval| {
            crate::solve::lbfgs::minimize_preconditioned(
                |x: &[f64], g: &mut [f64]| {
                    sym.expand(x, work_ref);
                    let out = eval(work_ref);
                    sym.fold(&out.grad, g);
                    let e = out.energy;
                    recycle_grad(out.grad);
                    e
                },
                &x0,
                opt,
                &mut seen,
                Some(&mut shape),
                Some(pc_ref),
            )
        })
    };
    let res = match res {
        crate::solve::lbfgs::Outcome::Completed(r) => *r,
        crate::solve::lbfgs::Outcome::Cancelled { n_iter, n_fev } => {
            return Ok(RelaxOutcome::Cancelled { n_iter, n_fev })
        }
    };
    let mut final_pos = pos.clone();
    sym.expand(&res.x, &mut final_pos);
    let eg = model.energy_gradient_full(&final_pos, per_vertex, false);
    let grad_norm = eg.grad_inf();
    Ok(RelaxOutcome::Completed(Box::new(relax_result(
        &res, final_pos, eg, grad_norm, energy0, grad_norm0,
    ))))
}

/// The observer of a symmetric solve, handed every copy rather than copy 0's variables.
struct Expanded<'a, O: ?Sized> {
    sym: &'a crate::solve::symmetry::CyclicSymmetry,
    outer: &'a mut O,
    full: Positions,
}

impl<O: crate::solve::lbfgs::Observer + ?Sized> crate::solve::lbfgs::Observer for Expanded<'_, O> {
    fn on_iterate(
        &mut self,
        p: &crate::solve::lbfgs::Progress<'_>,
    ) -> crate::solve::lbfgs::Control {
        let want = self.outer.wants_x(p.n_iter);
        if want {
            self.sym.expand(p.x, &mut self.full);
        }
        let x: &[f64] = if want { self.full.as_slice() } else { &[] };
        self.outer.on_iterate(&crate::solve::lbfgs::Progress { x, ..*p })
    }

    fn wants_x(&self, n_iter: usize) -> bool {
        self.outer.wants_x(n_iter)
    }

    fn on_phase(&mut self, phase: &str) {
        self.outer.on_phase(phase);
    }

    fn on_checkpoint(&mut self, name: &str) -> crate::solve::lbfgs::Control {
        self.outer.on_checkpoint(name)
    }
}

/// A finished solve's record from the minimizer's result and the final evaluation.
fn relax_result(
    res: &crate::solve::lbfgs::Result_,
    pos: Positions,
    eg: EnergyGradient,
    grad_norm: f64,
    energy0: f64,
    grad_norm0: f64,
) -> RelaxResult {
    // `ok` is finiteness of the energy, NOT the minimiser's success flag;
    // `termination`'s stationary-point reclassification needs both.
    let ok = eg.energy.is_finite();
    let msg = res.exit.message();
    let hit_cap = crate::analysis::report::hit_iteration_cap(msg);
    let mut termination = crate::model::Termination::classify(hit_cap, msg, ok, Some(grad_norm));
    // The convergence rule: a solve whose line search failed with the preconditioner in use is
    // converged when the Newton decrement at its result is at most the Newton stop (0.1 kT).
    // A label only: the result is the same either way.
    if termination == crate::model::Termination::Abnormal
        && ok
        && matches!(res.exit, crate::solve::lbfgs::Exit::AbnormalLineSearch)
        && res.precond.as_ref().is_some_and(|p| {
            p.decrement_at_end
                && p.newton_decrement.is_some_and(|d| d <= crate::solve::lbfgs::NEWTON_STOP_PN_NM)
        })
    {
        termination = crate::model::Termination::NewtonConverged;
    }
    let mut out = RelaxResult {
        ok,
        pos,
        energy: eg.energy,
        energy0,
        grad_norm,
        grad_norm0,
        n_iter: res.n_iter,
        n_fev: res.n_fev,
        message: msg,
        termination,
        stalled: false,
        per_vertex_energy: eg.per_vertex,
        precond: res.precond.clone(),
    };
    out.stalled = out.is_stall();
    out
}

/// Scalar-or-array broadcast for `k_edge` / `k_bend`.
fn broadcast(v: &[f64], n: usize, what: &str) -> Result<Vec<f64>> {
    match v.len() {
        1 => Ok(vec![v[0]; n]),
        l if l == n => Ok(v.to_vec()),
        l => Err(Error::Inconsistent(format!("{what} has {l} entries; expected 1 or {n}"))),
    }
}

/// Turning angles at each triple's middle vertex, radians.
fn angles(pos: &Positions, triples: &[(usize, usize, usize)]) -> Vec<f64> {
    triples
        .iter()
        .map(|&(i, j, k)| {
            let e1 = sub(pos.row(j), pos.row(i));
            let e2 = sub(pos.row(k), pos.row(j));
            // 1e-300 guard avoids divide-by-zero on a zero-length leg; clamp avoids NaN from arccos.
            let c = (dot(e1, e2) / (norm(e1) * norm(e2) + 1e-300)).clamp(-1.0, 1.0);
            c.acos()
        })
        .collect()
}

/// Voronoi integration length per triple, from the rest configuration.
fn voronoi_lengths(pos0: &Positions, triples: &[(usize, usize, usize)]) -> Vec<f64> {
    triples
        .iter()
        .map(|&(a, b, c)| {
            let l = 0.5 * (pos0.dist(b, a) + pos0.dist(c, b));
            // A degenerate triple (l <= 1e-12) gets weight 1.0 rather than
            // dividing by zero downstream.
            if l > 1e-12 {
                l
            } else {
                1.0
            }
        })
        .collect()
}

#[cfg(test)]
#[path = "../tests/solve_elastic.rs"]
mod tests;
