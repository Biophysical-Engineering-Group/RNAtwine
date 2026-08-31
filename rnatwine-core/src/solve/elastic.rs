//! Port of the `ElasticModel` dataclass from `rnatwine/solve/elastic.py`.
//!
//! An elastic network: vertices, stretch edges, bending triples, and the
//! optional physics terms, with [`ElasticModel::energy_gradient`] over them.
//!
//! Phase 0 landed the data and its defaulting rules; Phase 1 adds the energy,
//! the analytic gradient, the `per_vertex` split and the itemisation the golden
//! references are keyed by. The optional terms arrive through
//! [`crate::solve::term::Term`] — read that module's docs before implementing
//! one, since the accumulation order and the zeroed-scratch convention are what
//! keep the Rust total comparable with Python's.
//!
//! # Units
//!
//! `pos0` is whatever unit the caller built the model in. `io::elastic_build`
//! builds in **nm** (it multiplies the `.dat` by `OXU_TO_NM` first), which is
//! what all the tuned stiffnesses in [`crate::units`] are calibrated against;
//! the Python module docstring's claim that positions are in oxDNA units
//! describes an earlier revision. See `PORT_LOG.md`.

use crate::error::{Error, Result};
use crate::geom::{dot, norm, sub, Positions};
use crate::solve::term::Term;

/// Stretch edges with per-edge stiffness and rest length.
///
/// Python: the `edges` / `k_edge` / `rest_len` fields, three parallel arrays.
/// Grouping them makes the length invariant checkable in one place; Python
/// re-derives it in `__post_init__` on every construction.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StretchEdges {
    /// `(M, 2)` vertex index pairs.
    pub edges: Vec<(usize, usize)>,
    /// `(M,)` stretch stiffness. Python accepts a scalar and broadcasts; here
    /// the constructor broadcasts so downstream code always sees per-edge values.
    pub k_edge: Vec<f64>,
    /// `(M,)` rest lengths. Defaults to the `pos0` distances.
    pub rest_len: Vec<f64>,
}

impl StretchEdges {
    /// Edge count.
    #[must_use]
    pub fn len(&self) -> usize {
        self.edges.len()
    }
    /// True when there are no edges.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }
}

/// Bending triples `(i, j, k)` with the bend measured at `j`.
///
/// Python: the `triples` / `k_bend` / `rest_angle` fields plus the private
/// `_l_avg`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BendTriples {
    /// `(T, 3)` triples, bend measured at the middle index.
    pub triples: Vec<(usize, usize, usize)>,
    /// `(T,)` bending stiffness (energy * length).
    pub k_bend: Vec<f64>,
    /// `(T,)` rest turning angles, radians. Defaults to the `pos0` angles.
    pub rest_angle: Vec<f64>,
    /// Voronoi length per triple, taken from the **rest** configuration.
    ///
    /// This length is the integration weight that turns a per-triple angle
    /// penalty into a discretised line integral of curvature, so it belongs to
    /// the undeformed reference rod, not to the current configuration. Two
    /// consequences, both verifiable rather than conventional:
    ///
    /// - the analytic gradient is then **exact** — a configuration-dependent
    ///   `l_avg` would add a `dk/dx` term. `check_gradient` reports max relative
    ///   error 6e-9 with this choice and 3e-1 without it;
    /// - a uniformly stretched rod keeps its bending rigidity, instead of having
    ///   it change as a side effect of the stretch.
    ///
    /// Python: `ElasticModel._l_avg`, with zero-length triples clamped to 1.0.
    pub l_avg: Vec<f64>,
}

impl BendTriples {
    /// Triple count.
    #[must_use]
    pub fn len(&self) -> usize {
        self.triples.len()
    }
    /// True when there are no triples.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.triples.is_empty()
    }
}

/// Optional per-edge deviation cap, in the same length unit as `rest_len`.
///
/// Beyond `|L - rest| > max_dev` the stretch energy becomes **linear**, so the
/// force saturates at `k_edge * max_dev` instead of growing without bound. Set
/// this when a restraint must span a distance far larger than the bonds that
/// transmit it — cap the kissing-loop restraints while leaving covalent bonds
/// harmonic.
///
/// # Why this is an enum and not `Vec<f64>` with infinities
///
/// Python encodes "uncapped" as `np.inf` and the gradient code carries an
/// explicit warning about it: `np.where` **evaluates both branches**, so
/// `inf` arithmetic on uncapped edges produces `NaN` even where the mask says the
/// branch is unused. The Python fix is to index with the boolean mask
/// (`e_edge[over] = ...`) rather than select over it.
///
/// Modelling the cap as `Option<f64>` per edge removes the failure mode at the
/// type level: there is no infinity to arithmetic on, and the branch is a
/// `match`, not a vectorised select. [`Self::get`] returns `None` for uncapped.
#[derive(Debug, Clone, Default, PartialEq)]
pub enum MaxDev {
    /// No edge is capped — Python's `max_dev = None`.
    #[default]
    None,
    /// Every edge shares one cap — Python's scalar `max_dev`.
    Uniform(f64),
    /// Per-edge caps; `None` entries are uncapped (Python's `np.inf`).
    PerEdge(Vec<Option<f64>>),
}

impl MaxDev {
    /// The cap on edge `k`, or `None` when that edge is uncapped.
    #[must_use]
    pub fn get(&self, k: usize) -> Option<f64> {
        match self {
            Self::None => None,
            Self::Uniform(v) => Some(*v),
            // A non-finite stored cap is treated as uncapped, so a `MaxDev`
            // round-tripped from a Python `np.inf` array behaves correctly.
            Self::PerEdge(v) => v.get(k).copied().flatten().filter(|x| x.is_finite()),
        }
    }

    /// True when no edge is capped, so the caller can take the plain harmonic
    /// path — Python's `if cap is None` fast branch.
    #[must_use]
    pub fn is_inactive(&self) -> bool {
        match self {
            Self::None => true,
            Self::Uniform(v) => !v.is_finite(),
            Self::PerEdge(v) => v.iter().all(|x| x.is_none_or(|y| !y.is_finite())),
        }
    }

    /// Build from a Python-style array where `inf` means uncapped.
    #[must_use]
    pub fn from_maybe_infinite(caps: &[f64]) -> Self {
        Self::PerEdge(caps.iter().map(|&c| c.is_finite().then_some(c)).collect())
    }
}

/// The adopted path's nine optional physics terms, in nine named slots.
///
/// Python declares each of these as an `Optional[object]` field on the
/// `ElasticModel` dataclass with a long comment explaining why it exists. An
/// explicit struct of named `Option` fields mirrors that one-to-one and keeps
/// the term set readable, which a `Vec<Box<dyn Term>>` would not: with an
/// anonymous vector the question "is the twist term on?" becomes a search, and
/// the term set stops being greppable against the Python field list.
///
/// The payloads are [`Box<dyn Term>`]; see [`crate::solve::term`] for what a term
/// must provide and, more importantly, for the accumulation contract that keeps
/// the total bit-comparable with Python's. Terms the Python repo documents as
/// default-OFF or as rejected experiments (`smoothbend`, `junctwist`,
/// `dxbalance`, `chain`, `stackjoin`, `cxlinker`, `coaxchain`, `kl_seam`, ...) are
/// **absent by decision**, not by oversight.
///
/// # No `contact` slot, deliberately
///
/// Python has a tenth slot, `contact` (`solve.contact.ContactTerm`, point steric
/// repulsion). `ADOPTED_TERMS.md` §1.2 measures that it is attached to the
/// `BendableModel` that `build_solve_model` **returns** and *not* to `case.model`,
/// which is the object the plain route actually relaxes — so it contributes
/// nothing to any reference number. The slot is therefore removed rather than
/// left present-but-empty, and [`crate::solve::contact::ContactTerm`] does not
/// implement [`Term`], so it cannot be attached here by accident. That makes the
/// exclusion a compile error instead of a comment someone has to notice.
///
/// The inline `contact_gap` / `k_rep` repulsion path below is a different
/// mechanism and **is** ported: it lives inside `energy_gradient` in Python, and
/// `case.model` carries `contact_gap = None`, `k_rep = 0.0` on every fixture, so
/// it is reachable-but-dormant rather than absent.
#[derive(Debug, Clone, Default)]
pub struct OptionalTerms {
    /// Inline soft self-repulsion onset distance; `None` disables repulsion.
    ///
    /// Python: `contact_gap`. Dormant on the adopted path (`None` on all six
    /// fixtures), but part of `energy_gradient` and so ported. Superseded in
    /// Python by the `contact` object, which is out of the solved energy — see the
    /// struct docs.
    pub contact_gap: Option<f64>,

    /// Volumetric exclusion between helices as capsule chains
    /// (`solve.capsule.CapsuleContact`).
    ///
    /// **The only steric term in the adopted solved energy.** Needed because the
    /// point term is *non-monotone*: two parallel duplexes cost 78.8 kT at 1.8 nm
    /// separation but 0.0 kT at 1.2 nm, where the backbone spirals interdigitate
    /// and the cylinders overlap without any two points being close.
    pub capsule: Option<Box<dyn Term>>,

    /// Saturating three-point crossover angle restraint
    /// (`solve.crossover.CrossoverAngle`), pulling every crossover toward its
    /// natural out-of-plane angle
    /// ([`crate::units::NATURAL_CROSSOVER_ANGLE_DEG`], measured from a full-atom
    /// hairpin-ribozyme junction).
    ///
    /// Unlike every other term here this one is **not zero at the built
    /// geometry**: an RNA origami forces its crossovers parallel, so the folded
    /// state is strained, and representing that tension is the whole point.
    pub crossover: Option<Box<dyn Term>>,

    /// KL coaxial-alignment restraint (`solve.crossover.kl_coaxial_term`).
    ///
    /// Holds `stemA | KL | stemB` collinear so a formed loop and its flanking
    /// helices behave as one unit. Rest angle is measured from the design's own
    /// formed loops, so it adds ~0 energy at the built geometry.
    pub kl_coax: Option<Box<dyn Term>>,

    /// Per-step twist restraint (`solve.twist.TwistTerm`).
    ///
    /// **Required** for the model to have any torsional stiffness at all. The
    /// stack truss is a mechanism, not a rigid body: an isolated n-bp stack has
    /// n-2 internal zero-energy modes (Maxwell count) and over/under-twist is one
    /// of them, so it re-winds at ~0 kT without this term. Rescaling
    /// `k_diagonal` **cannot** fix that — fixing it requires an explicit per-step
    /// penalty on base-pair azimuth, not more or stiffer stretch edges and not
    /// added diagonals. Rest angles come from the built geometry, so it adds 0
    /// energy on the input.
    pub twist: Option<Box<dyn Term>>,

    /// Crossover propeller restraint (`solve.propeller.PropellerTerm`).
    ///
    /// Every crossover in every design measured is joined by exactly **one**
    /// inter-stack edge — a ball joint — so relative rotation of the two stacks
    /// costs ~0 kT in both propeller and pivot. This prices the propeller mode
    /// only. Finite-difference gradient, like `curl`.
    pub propeller: Option<Box<dyn Term>>,

    /// KL pose registration (`solve.klregister.KLRegisterTerm`): restrains a loop
    /// pair's full relative pose against a formed loop, at any range.
    pub kl_register: Option<Box<dyn Term>>,

    /// Half-to-half KL pose (`solve.klregister.KLPoseTerm`).
    ///
    /// `kl_register` fits the whole 12-nt unit with one Kabsch fit, which absorbs
    /// a wrong relative pose between the two halves into its own rigid-body
    /// freedom and under-reports it by more than half (measured: 1.225 A reported
    /// against a 2.667 A true error). This term anchors on one half and restrains
    /// the other to the formed-loop template's ideal spacing.
    pub kl_pose: Option<Box<dyn Term>>,

    /// Bend balance across a rigid KL (`solve.bendbalance.BendBalanceTerm`).
    ///
    /// Restrains only the **difference** between the two flanking stems' angles
    /// to the through-motif chord, leaving the total bend free. Without it, four
    /// geometrically equivalent body KLs of `6HBC` split their bend 58/58/27/21
    /// percent. **Not zero at the built geometry** — 0.0136 on `origami_base`,
    /// 22521.6 on the nanopore — because the built layout is already asymmetric.
    pub bend_balance: Option<Box<dyn Term>>,

    /// Helix roll about a neighbour at a crossover (`solve.curl.CurlTerm`) — the
    /// mode that rolls a sheet or kinks a loop out of plane.
    ///
    /// Deliberately stiffer than the propeller term, which prices the crossing
    /// angle a flat design already holds far from its free value. Its gradient is
    /// a **deliberate frozen-axis finite difference** and must stay one: it is the
    /// entire full-model gradient residual, and an analytic axis-tracking version
    /// would follow a different descent path. Known failure recorded in the Python
    /// source: `curl_term = true` stalls on box-type designs.
    pub curl: Option<Box<dyn Term>>,
}

/// The order [`ElasticModel::energy_gradient`] accumulates the optional terms in.
///
/// **Load-bearing, not cosmetic.** `porting/dump_reference.py` records why in its
/// own `TERM_SLOTS` comment: floating-point addition is not associative, so a
/// different accumulation order does not reproduce the reference total
/// bit-for-bit. This is the adopted-path subset of Python's slot order in
/// `solve/elastic.py::energy_gradient`, with the out-of-scope slots
/// (`smoothbend`, `junctwist`, `dxbalance`, `chain`, `kl_seam`) removed — they are
/// `None` on this path, so dropping them changes no addition that happens.
///
/// `stretch` and `bend` come first and are not in this list; the inline
/// `contact_gap` repulsion comes last, after `capsule`.
pub const TERM_ORDER: [&str; 9] = [
    "propeller",
    "curl",
    "kl_register",
    "kl_pose",
    "twist",
    "bend_balance",
    "kl_coax",
    "crossover",
    "capsule",
];

impl OptionalTerms {
    /// Every attached term, in [`TERM_ORDER`].
    ///
    /// `&mut` because [`Term::energy_gradient`] takes `&mut self` — stateful terms
    /// (Verlet lists, cached eligibility groups) mutate as they evaluate.
    fn attached_mut(&mut self) -> Vec<&mut Box<dyn Term>> {
        // Written as an explicit list rather than a loop over names so the borrow
        // checker can see the nine disjoint field borrows. The order must match
        // TERM_ORDER; `slot_names` below is the test that it does.
        let mut out: Vec<&mut Box<dyn Term>> = Vec::with_capacity(TERM_ORDER.len());
        if let Some(t) = self.propeller.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.curl.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.kl_register.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.kl_pose.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.twist.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.bend_balance.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.kl_coax.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.crossover.as_mut() {
            out.push(t);
        }
        if let Some(t) = self.capsule.as_mut() {
            out.push(t);
        }
        out
    }

    /// The slot names of the attached terms, in [`TERM_ORDER`]. Compare against a
    /// reference's `terms_present` to catch a term the port forgot to attach.
    #[must_use]
    pub fn attached_names(&self) -> Vec<&'static str> {
        let present = [
            ("propeller", self.propeller.is_some()),
            ("curl", self.curl.is_some()),
            ("kl_register", self.kl_register.is_some()),
            ("kl_pose", self.kl_pose.is_some()),
            ("twist", self.twist.is_some()),
            ("bend_balance", self.bend_balance.is_some()),
            ("kl_coax", self.kl_coax.is_some()),
            ("crossover", self.crossover.is_some()),
            ("capsule", self.capsule.is_some()),
        ];
        present
            .iter()
            .filter(|(_, on)| *on)
            .map(|(n, _)| *n)
            .collect()
    }
}

/// An elastic network: vertices, stretch edges, bending triples, repulsion.
///
/// Python: `solve/elastic.py::ElasticModel`.
#[derive(Debug, Clone)]
pub struct ElasticModel {
    /// `(N, 3)` reference configuration. Rest lengths and rest angles are taken
    /// from this unless overridden.
    pub pos0: Positions,
    /// Stretch edges.
    pub stretch: StretchEdges,
    /// Bending triples.
    pub bend: BendTriples,
    /// Repulsion stiffness. Python: `k_rep`.
    pub k_rep: f64,
    /// Optional deviation cap. See [`MaxDev`].
    pub max_dev: MaxDev,
    /// The optional physics terms.
    pub terms: OptionalTerms,
}

/// What [`ElasticModel::energy_gradient_full`] returns.
///
/// Python returns a bare tuple — `(E, g)` or `(E, g, e_vertex)` — and has no
/// itemisation inside the method at all (the reference dumper reimplements the
/// stretch and bend branches to get one). A named struct keeps the three optional
/// pieces from being positional, and makes `per_vertex: None` distinguishable
/// from "an all-zero split".
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyGradient {
    /// Total energy.
    pub energy: f64,
    /// Flat `3N` gradient, row-major.
    pub grad: Vec<f64>,
    /// Per-vertex energy, each term's energy shared over its participating
    /// vertices. Used for strain-density colouring in the GUI. `None` unless
    /// asked for.
    ///
    /// **Not a partition of the total.** Python splits only stretch, bending and
    /// the point contact term per vertex; every other term contributes nothing
    /// here, so `per_vertex.sum() < energy` whenever an object term is attached.
    /// That is faithful, not a bug — but it means the colouring shows *truss*
    /// strain, not total strain.
    pub per_vertex: Option<Vec<f64>>,
    /// Per-term energy in accumulation order, keyed by the Python slot name so it
    /// can be compared directly against a reference's `per_term`. `None` unless
    /// asked for.
    pub terms: Option<Vec<(&'static str, f64)>>,
}

impl EnergyGradient {
    /// The L-infinity gradient norm, `max |g_i|`.
    ///
    /// This is the norm `solve/elastic.py::RelaxResult.grad_norm` reports — the
    /// largest single-coordinate force. `solve/domain_bendable.py` reports the
    /// **L2** norm over all parameters instead, and the Python source is emphatic
    /// that the two are **not comparable** and that the difference grows with
    /// problem size. Every reference `grad_inf` in `porting/reference/` is this
    /// one.
    #[must_use]
    pub fn grad_inf(&self) -> f64 {
        self.grad.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    }

    /// The L2 gradient norm. Present because the references dump it
    /// (`grad_l2`), not because the solver uses it.
    #[must_use]
    pub fn grad_l2(&self) -> f64 {
        self.grad.iter().map(|x| x * x).sum::<f64>().sqrt()
    }

    /// One term's energy, by Python slot name. `None` if not itemised or absent.
    #[must_use]
    pub fn term(&self, name: &str) -> Option<f64> {
        self.terms
            .as_ref()?
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, e)| *e)
    }
}

impl ElasticModel {
    /// Build a model, defaulting rest lengths and rest angles from `pos0` exactly
    /// as Python's `__post_init__` does.
    ///
    /// `k_edge` / `k_bend` accept either one value (broadcast, Python's scalar
    /// case) or one per edge/triple. `rest_len` / `rest_angle` of `None` are
    /// measured from `pos0`.
    ///
    /// # Errors
    ///
    /// [`Error::Inconsistent`] when an array length does not match the edge or
    /// triple count, or when an index is out of range for `pos0`. Python does not
    /// check this and fails later inside numpy with a shape error, or silently
    /// broadcasts.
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
            // Python: `np.linalg.norm(pos0[edges[:,1]] - pos0[edges[:,0]])`.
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
            stretch: StretchEdges {
                edges,
                k_edge,
                rest_len,
            },
            bend: BendTriples {
                triples,
                k_bend,
                rest_angle,
                l_avg,
            },
            k_rep: 0.0,
            max_dev: MaxDev::None,
            terms: OptionalTerms::default(),
        })
    }

    /// `N`, the vertex count. Python: the `n` property.
    #[must_use]
    pub fn n(&self) -> usize {
        self.pos0.len()
    }

    /// Turning angles at each triple's middle vertex, radians.
    ///
    /// Python: `ElasticModel._angles`. The `1e-300` guard on the denominator and
    /// the clip to `[-1, 1]` are both preserved: without the clip a rounding
    /// excursion past 1.0 makes `arccos` return `NaN`.
    #[must_use]
    pub fn angles(&self, pos: &Positions) -> Vec<f64> {
        angles(pos, &self.bend.triples)
    }

    /// Bending triples for each chain of vertex indices.
    ///
    /// Python: `ElasticModel.chain_triples`.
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
    ///
    /// Python: `solve/elastic.py::ElasticModel.energy_gradient`, the `per_vertex
    /// = False` return. See [`Self::energy_gradient_full`] for the split and the
    /// itemisation.
    ///
    /// The gradient is flat `3N`, row-major, matching [`Positions::as_slice`] so
    /// it can be handed straight to the minimiser.
    pub fn energy_gradient(&mut self, pos: &Positions) -> (f64, Vec<f64>) {
        let out = self.energy_gradient_full(pos, false, false);
        (out.energy, out.grad)
    }

    /// Energy, gradient, and optionally the per-vertex split and the per-term
    /// itemisation.
    ///
    /// Python: `energy_gradient(pos, per_vertex=True)` returns `(E, g, e_vertex)`.
    /// The itemisation has no Python counterpart *inside* the method — the
    /// reference dumper reimplements the stretch and bend branches in
    /// `porting/dump_reference.py::itemise` to get it, and asserts that the
    /// itemisation reproduces the total exactly. Computing it here instead means
    /// there is only one implementation of the physics to keep in step, and the
    /// same assertion (`itemisation_residual == 0`) is available as a test.
    ///
    /// # Accumulation order
    ///
    /// stretch, bend, then [`TERM_ORDER`], then the inline `contact_gap`
    /// repulsion — Python's order. Not negotiable: floating-point addition is not
    /// associative, so a different order does not reproduce the reference totals
    /// bit-for-bit.
    #[allow(clippy::too_many_lines)]
    pub fn energy_gradient_full(
        &mut self,
        pos: &Positions,
        per_vertex: bool,
        itemise: bool,
    ) -> EnergyGradient {
        let n = pos.len();
        let mut grad = vec![0.0; n * 3];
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

        // ── the optional terms, in TERM_ORDER ────────────────────────────────
        //
        // Each term gets a ZEROED scratch buffer and its result is added in
        // whole, reproducing Python's `g += g_t`. Accumulating directly into
        // `grad` would fold each term's internal contributions into the running
        // total one at a time and differ in the last bits. See `solve::term`.
        let mut scratch = vec![0.0; n * 3];
        for t in self.terms.attached_mut() {
            scratch.iter_mut().for_each(|x| *x = 0.0);
            let e = t.energy_gradient(pos, &mut scratch);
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

        // ── inline soft repulsion ────────────────────────────────────────────
        //
        // Python's `elif self.contact_gap and self.k_rep > 0.0` branch. The
        // `contact` object takes precedence there; here it cannot be attached at
        // all (see `OptionalTerms`), so this is the only repulsion path and there
        // is no precedence to encode.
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

    /// Stretch energy, gradient and per-vertex split.
    ///
    /// Harmonic in the deviation from rest, **or** force-capped where
    /// [`MaxDev`] says so: harmonic within `±max_dev`, then LINEAR in the
    /// deviation beyond, matched in value **and** slope, so the force saturates at
    /// `k_edge * max_dev` instead of growing without bound.
    ///
    /// ```text
    /// |dev| <= cap:   E = 1/2 k dev^2                  dE/dL = k dev
    /// |dev| >  cap:   E = 1/2 k cap^2 + k cap (|dev| - cap)
    ///                                                  dE/dL = k cap sign(dev)
    /// ```
    ///
    /// At `|dev| = cap` the two agree in value (`1/2 k cap^2`) and in slope
    /// (`k cap`), which is the property [`crate::solve::gradcheck`] tests at the
    /// knee — the easy one to get wrong.
    ///
    /// # The `np.where` hazard, and why it cannot arise here
    ///
    /// Python encodes "uncapped" as `np.inf` and its own comment warns that
    /// `np.where` **evaluates both branches**, so `inf` arithmetic on an uncapped
    /// edge yields `NaN` even where the mask says the branch is unused; the fix
    /// there is boolean-mask *indexing*. [`MaxDev::get`] returns `Option<f64>` per
    /// edge and this loop is a `match`, so there is no infinity to arithmetic on
    /// and the failure mode is unreachable rather than avoided.
    ///
    /// **The adopted path produces no `max_dev` array on any of the six
    /// fixtures**, so this branch has zero reference coverage and is tested
    /// synthetically instead (`porting/dump_elastic_core.py`, `capped` cases).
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
            // Python: `Ls = np.where(L > 1e-12, L, 1.0)` — a coincident pair gets
            // a unit divisor rather than dividing by zero. The energy still uses
            // the true `L`, so a coincident pair at nonzero rest is still charged.
            let ls = if l > 1e-12 { l } else { 1.0 };
            let dev = l - self.stretch.rest_len[k];
            let ke = self.stretch.k_edge[k];

            let (e_edge, coef) = match self.max_dev.get(k) {
                None => (0.5 * ke * dev * dev, ke * dev),
                Some(cap) if dev.abs() > cap => {
                    let a = dev.abs();
                    (
                        0.5 * ke * cap * cap + ke * cap * (a - cap),
                        ke * cap * dev.signum(),
                    )
                }
                Some(_) => (0.5 * ke * dev * dev, ke * dev),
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

    /// Bending energy, gradient and per-vertex split.
    ///
    /// `E = 1/2 (k_bend / l_avg) (theta - rest_angle)^2` per triple, `theta` the
    /// turning angle at the middle vertex.
    ///
    /// `l_avg` is the Voronoi integration length taken from the **rest**
    /// configuration, not the current one — see [`BendTriples::l_avg`]. Two
    /// consequences the Python source verifies rather than asserts: the analytic
    /// gradient is then exact (a configuration-dependent `l_avg` would add a
    /// `dk/dx` term, and `check_gradient` reports 6e-9 with this choice against
    /// 3e-1 without it), and a uniformly stretched rod keeps its bending rigidity
    /// instead of having it change as a side effect of the stretch.
    ///
    /// Python guards `sin` with `sqrt(max(1 - cos^2, 1e-12))` rather than
    /// `sin(theta)`: at a straight or fully folded triple the derivative of
    /// `arccos` is singular, and the floor bounds the resulting force instead of
    /// returning `inf`. Kept exactly, floor value included.
    fn bend_energy_gradient(
        &self,
        pos: &Positions,
        grad: &mut [f64],
        mut ev: Option<&mut Vec<f64>>,
    ) -> f64 {
        // Python: `if len(self.triples) and np.any(self.k_bend != 0.0)`. The
        // all-zero-stiffness skip is not just an optimisation — it is observable,
        // because a zero-stiffness triple still contributes a (zero) gradient that
        // the singular `1/sin` factor could turn into NaN at a degenerate angle.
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
                // Python shares each triple's energy equally over its three
                // vertices, adding the SAME third to each — including when two
                // indices coincide, which `np.add.at` accumulates rather than
                // overwrites.
                v[a] += e_tri / 3.0;
                v[b] += e_tri / 3.0;
                v[c] += e_tri / 3.0;
            }
        }
        e_total
    }

    /// Inline soft repulsion over all non-excluded pairs closer than `gap`.
    ///
    /// Python: the `elif self.contact_gap and self.k_rep > 0.0` branch, which
    /// rebuilds a `cKDTree` on every evaluation. Here the pair search goes through
    /// [`crate::solve::neighbor::pairs_within`]; the exclusion set and the
    /// `1e-12` degenerate-pair guard are Python's.
    ///
    /// Dormant on the adopted path (`contact_gap = None` on all six fixtures).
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
            // Python: `m = (dd > 1e-12) & (dd < gap)`. A coincident pair is
            // DROPPED under the quadratic form, which is safe here because the
            // energy is bounded — unlike the softcore form in `solve/contact.py`,
            // whose own comment explains why dropping it there would score
            // perfect superposition as free.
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

    /// Bonded and shared-triple pairs, excluded from repulsion.
    ///
    /// Python: `ElasticModel._exclusions`, which also excludes the `(a, c)` pair
    /// of every triple, not just the two bonded legs.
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

/// The outcome of a relaxation. Python: `solve/elastic.py::RelaxResult`.
#[derive(Debug, Clone)]
pub struct RelaxResult {
    /// Whether the final energy is finite. Python: `ok = bool(np.isfinite(E))` —
    /// note this is **not** the minimiser's `success`, and Python's
    /// `report.termination` reads both.
    pub ok: bool,
    /// The relaxed coordinates.
    pub pos: Positions,
    /// Final energy.
    pub energy: f64,
    /// Energy at the starting configuration.
    pub energy0: f64,
    /// **L-infinity** gradient norm over the FREE vertices at the returned
    /// structure — `np.abs(g[free]).max()`, the largest single-coordinate force.
    ///
    /// Python's own comment on this field is emphatic and worth repeating:
    /// `elastic.py` reports the L-inf norm while `solve/domain_bendable.py`
    /// reports the **L2** norm over all parameters, they are **not comparable**,
    /// and the difference grows with problem size. To compare across routes or
    /// designs, normalise by the norm at the STARTING structure (same norm, same
    /// model) and quote the ratio — [`Self::grad_ratio`].
    pub grad_norm: f64,
    /// The same norm at the starting structure, so the ratio is available without
    /// a second evaluation. Not in Python's struct; the reporting discipline the
    /// Python docs demand needs it, and recomputing it invites using a different
    /// norm by accident.
    pub grad_norm0: f64,
    /// Iterations. Python: `res.nit`.
    pub n_iter: usize,
    /// Objective evaluations. Python: `res.nfev`.
    pub n_fev: usize,
    /// The minimiser's message. Python: `str(res.message)` — and its **text** is
    /// load-bearing, since `report.termination` classifies by grepping it.
    pub message: &'static str,
    /// The three-outcome classification. Python computes this separately via
    /// `analysis/report.py::termination`; carrying it here means a caller cannot
    /// read the energy without the label being at hand.
    pub termination: crate::model::Termination,
    /// Per-vertex energy at the final structure, when asked for.
    pub per_vertex_energy: Option<Vec<f64>>,
}

impl RelaxResult {
    /// `grad_norm / grad_norm0` — how far the solve drove the force down, as a
    /// dimensionless number comparable across designs and routes.
    ///
    /// The Python docs require this to be quoted alongside a termination label:
    /// *"Do not describe a capped run as unconverged without quoting the ratio —
    /// and do not describe it as converged either, which is why the three-way
    /// label exists."* Measured spread on a 19-design batch: 2.7 to 5.6 orders of
    /// magnitude among runs that all hit the same iteration cap.
    #[must_use]
    pub fn grad_ratio(&self) -> f64 {
        if self.grad_norm0 > 0.0 {
            self.grad_norm / self.grad_norm0
        } else {
            0.0
        }
    }

    /// A one-line report. Python: `RelaxResult.report`, with the termination label
    /// and the gradient ratio added — the Python string quotes neither, and the
    /// repo's own reading discipline asks for both.
    #[must_use]
    pub fn report(&self) -> String {
        format!(
            "elastic relax [{}]  E {:.6} -> {:.6}  |g|_inf {:.3e} (ratio {:.2e})  \
             {} iter / {} f-evals\n  {}",
            self.termination.as_str(),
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
///
/// Python: `solve/elastic.py::relax`. `pos_init` defaults to `model.pos0`;
/// `fixed` names vertices held out of the free variables, and `fixed_targets`
/// (parallel to `fixed`) the positions to hold them at — which is how a
/// clamp-and-drive test applies a twist or a bend.
///
/// # Fixed vertices are REMOVED, not bounded
///
/// Python builds `free = setdiff1d(arange(n), fixed)` and minimises over
/// `pos[free].ravel()` only, writing the fixed rows back in `unpack`. It does
/// **not** pass bounds to L-BFGS-B. That is why [`crate::solve::lbfgs`] needs no
/// bound handling to reproduce this path — and it is a better conditioned problem
/// than bounding would give, since a bounded variable at its bound still occupies
/// a row of the limited-memory matrix.
///
/// # Errors
///
/// [`Error::Inconsistent`] when a fixed index is out of range, or when
/// `fixed_targets` is present and its length does not match `fixed`. Python
/// raises from inside numpy, or silently broadcasts a wrong-length target array.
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
///
/// See [`crate::solve::lbfgs::Outcome`] for why a cancelled solve carries **no
/// coordinates**: the iterate reached is not a minimum, `check` would score it
/// as though it were, and `Termination` has no value that means "the user
/// stopped it". A caller that wants to show the partial geometry must ask for it
/// deliberately through the observer, which sees every iterate.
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
///
/// The observer sees the **free-variable vector**, not the full position array:
/// the fixed rows are not in it. [`crate::solve::lbfgs::Progress::grad_inf`] is
/// the same infinity norm [`RelaxResult::grad_norm`] reports.
///
/// # Errors
///
/// As [`relax`].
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

    // Python: `free = np.setdiff1d(arange(n), fixed)` — SORTED and DEDUPLICATED.
    // The order matters: it fixes the layout of the parameter vector, and a
    // different order gives the minimiser a permuted problem and a different
    // iterate sequence.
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

    // Python's `unpack(x)`: scatter the free coordinates into a full position
    // array, leaving the fixed rows at their held values.
    let mut work = pos.clone();
    let res = {
        let free_ref = &free;
        let model_ref = &mut *model;
        let work_ref = &mut work;
        crate::solve::lbfgs::minimize_observed(
            |x: &[f64], g: &mut [f64]| {
                for (k, &i) in free_ref.iter().enumerate() {
                    work_ref.set_row(i, [x[k * 3], x[k * 3 + 1], x[k * 3 + 2]]);
                }
                let out = model_ref.energy_gradient_full(work_ref, false, false);
                for (k, &i) in free_ref.iter().enumerate() {
                    g[k * 3] = out.grad[i * 3];
                    g[k * 3 + 1] = out.grad[i * 3 + 1];
                    g[k * 3 + 2] = out.grad[i * 3 + 2];
                }
                out.energy
            },
            &x0,
            opt,
            obs,
        )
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

    // Python: `ok = bool(np.isfinite(E))`, which is NOT the minimiser's success
    // flag. `report.termination` then reads the message and `ok` together, and its
    // stationary-point reclassification needs both.
    let ok = eg.energy.is_finite();
    let msg = res.exit.message();
    let hit_cap = {
        let up = msg.to_uppercase();
        up.contains("ITERATION") && up.contains("LIMIT")
    };
    let termination = crate::model::Termination::classify(hit_cap, msg, ok, Some(grad_norm));

    Ok(RelaxOutcome::Completed(Box::new(RelaxResult {
        ok,
        pos: final_pos,
        energy: eg.energy,
        energy0,
        grad_norm,
        grad_norm0,
        n_iter: res.n_iter,
        n_fev: res.n_fev,
        message: msg,
        termination,
        per_vertex_energy: eg.per_vertex,
    })))
}

/// Python's scalar-or-array broadcast for `k_edge` / `k_bend`.
fn broadcast(v: &[f64], n: usize, what: &str) -> Result<Vec<f64>> {
    match v.len() {
        1 => Ok(vec![v[0]; n]),
        l if l == n => Ok(v.to_vec()),
        l => Err(Error::Inconsistent(format!(
            "{what} has {l} entries; expected 1 or {n}"
        ))),
    }
}

/// Turning angles at each triple's middle vertex, radians.
fn angles(pos: &Positions, triples: &[(usize, usize, usize)]) -> Vec<f64> {
    triples
        .iter()
        .map(|&(i, j, k)| {
            let e1 = sub(pos.row(j), pos.row(i));
            let e2 = sub(pos.row(k), pos.row(j));
            // Python: `cos = clip(dot / (n1*n2 + 1e-300), -1, 1)`. The additive
            // guard keeps a zero-length leg from dividing by zero; the clip keeps
            // a rounding excursion past 1.0 from making arccos NaN.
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
            // Python: `np.where(l > 1e-12, l, 1.0)` — a degenerate triple gets
            // weight 1.0 rather than dividing by zero downstream.
            if l > 1e-12 {
                l
            } else {
                1.0
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn line3() -> Positions {
        Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]])
    }

    #[test]
    fn rest_lengths_default_to_pos0_distances() {
        let m = ElasticModel::new(
            line3(),
            vec![(0, 1), (1, 2)],
            &[1.0],
            None,
            vec![],
            &[],
            None,
        )
        .unwrap();
        assert_eq!(m.stretch.rest_len, vec![1.0, 1.0]);
        assert_eq!(
            m.stretch.k_edge,
            vec![1.0, 1.0],
            "a scalar stiffness broadcasts"
        );
    }

    #[test]
    fn rest_angles_default_to_pos0_angles() {
        let m =
            ElasticModel::new(line3(), vec![], &[], None, vec![(0, 1, 2)], &[2.0], None).unwrap();
        // The chain turns through 90 degrees at vertex 1.
        assert!((m.bend.rest_angle[0] - PI / 2.0).abs() < 1e-15);
        assert_eq!(m.bend.l_avg, vec![1.0]);
    }

    #[test]
    fn explicit_rest_state_overrides_the_measured_one() {
        let m = ElasticModel::new(
            line3(),
            vec![(0, 1)],
            &[1.0],
            Some(vec![0.5]),
            vec![(0, 1, 2)],
            &[1.0],
            Some(vec![0.0]),
        )
        .unwrap();
        assert_eq!(m.stretch.rest_len, vec![0.5]);
        assert_eq!(m.bend.rest_angle, vec![0.0]);
    }

    #[test]
    fn degenerate_triple_gets_unit_voronoi_weight() {
        // Two coincident vertices give l_avg = 0, which must be clamped to 1.0
        // rather than dividing by zero in the bending term.
        let p = Positions::from_rows(&[[0.0; 3], [0.0; 3], [0.0; 3]]);
        let m = ElasticModel::new(p, vec![], &[], None, vec![(0, 1, 2)], &[1.0], None).unwrap();
        assert_eq!(m.bend.l_avg, vec![1.0]);
        // And the angle is defined (0), not NaN, thanks to the 1e-300 guard.
        assert!(m.bend.rest_angle[0].is_finite());
    }

    #[test]
    fn out_of_range_indices_are_rejected() {
        assert!(matches!(
            ElasticModel::new(line3(), vec![(0, 7)], &[1.0], None, vec![], &[], None),
            Err(Error::Inconsistent(_))
        ));
        assert!(matches!(
            ElasticModel::new(line3(), vec![], &[], None, vec![(0, 1, 9)], &[1.0], None),
            Err(Error::Inconsistent(_))
        ));
    }

    #[test]
    fn wrong_length_stiffness_is_rejected_not_broadcast() {
        assert!(matches!(
            ElasticModel::new(
                line3(),
                vec![(0, 1), (1, 2)],
                &[1.0, 2.0, 3.0],
                None,
                vec![],
                &[],
                None
            ),
            Err(Error::Inconsistent(_))
        ));
    }

    #[test]
    fn chain_triples_walks_each_chain() {
        let t = ElasticModel::chain_triples(&[vec![0, 1, 2, 3], vec![7, 8]]);
        assert_eq!(
            t,
            vec![(0, 1, 2), (1, 2, 3)],
            "a 2-vertex chain yields no triple"
        );
    }

    #[test]
    fn exclusions_include_the_triple_end_pair() {
        let m = ElasticModel::new(
            line3(),
            vec![(0, 1)],
            &[1.0],
            None,
            vec![(0, 1, 2)],
            &[1.0],
            None,
        )
        .unwrap();
        let ex = m.exclusions();
        assert!(ex.contains(&(0, 1)) && ex.contains(&(1, 2)));
        assert!(
            ex.contains(&(0, 2)),
            "the (a, c) pair of a triple is excluded too"
        );
    }

    #[test]
    fn max_dev_treats_infinity_as_uncapped_without_nan() {
        // The Python failure mode: `np.inf` in the cap array, then `np.where`
        // evaluating both branches and producing NaN. Here `get` returns None.
        let md = MaxDev::from_maybe_infinite(&[0.15, f64::INFINITY]);
        assert_eq!(md.get(0), Some(0.15));
        assert_eq!(md.get(1), None);
        assert!(!md.is_inactive());
        assert!(MaxDev::from_maybe_infinite(&[f64::INFINITY; 3]).is_inactive());
        assert!(MaxDev::None.is_inactive());
        assert_eq!(
            MaxDev::Uniform(0.2).get(99),
            Some(0.2),
            "uniform applies to every edge"
        );
    }

    #[test]
    fn optional_terms_default_to_all_off() {
        let t = OptionalTerms::default();
        assert!(t.twist.is_none() && t.curl.is_none() && t.capsule.is_none());
        assert!(t.contact_gap.is_none());
    }
}
