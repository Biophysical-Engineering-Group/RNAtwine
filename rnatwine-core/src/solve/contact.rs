//! Point steric repulsion over a maintained Verlet list — a port of
//! `solve/contact.py`.
//!
//! Owned by the **Elastic core** track.
//!
//! # NOT IN THE ADOPTED SOLVED ENERGY, and structurally so
//!
//! `ADOPTED_TERMS.md` §1.2 measures this precisely: `build_solve_model`
//! **returns** a `BendableModel` with a `ContactTerm` attached, and **mutates**
//! `case.model` — the `ElasticModel` the plain route actually relaxes — without
//! one. The reference dump records it under `bendable_only_terms` for exactly this
//! reason. Porting it as an attachable term would add a term the reference solve
//! never evaluates, and every energy in `porting/reference/` would be wrong by
//! whatever it contributes.
//!
//! So the exclusion is made **structural rather than documentary**:
//! [`ContactTerm`] does **not** implement [`crate::solve::term::Term`], and
//! [`crate::solve::elastic::OptionalTerms`] has no `contact` slot. There is no
//! `model.terms.contact = Some(...)` to write by mistake; attaching it is a
//! compile error, not a code-review catch. The type is public and fully
//! functional — a future bendable-route port, a diagnostic, or a clash-analysis
//! tool can use it via [`ContactTerm::energy_gradient`] directly — it simply
//! cannot enter the solved energy.
//!
//! The `ElasticModel` inline `contact_gap` / `k_rep` path is a **different**
//! mechanism, lives inside `energy_gradient` in Python, and IS ported (dormant:
//! `contact_gap = None` on all six fixtures).
//!
//! # Two functional forms, and why the second exists
//!
//! `mode="quadratic"` is the original and is what `for_model` defaults to. The
//! Python source's own critique of it is worth preserving, since it explains the
//! second form rather than merely offering it: the quadratic is **bounded**, so
//! its worst case — total overlap — costs `0.5*k*gap^2` = 4.41 pN·nm = 1.03 kT at
//! the default `k_rep`, while bending a stack 5 deg/bp costs 4.4 kT. *A clash is
//! therefore cheaper than a bend, and the solver rationally interpenetrates.* That
//! is a wrong functional form, not a wrong constant: no finite `k` makes overlap
//! infeasible, it only makes it expensive.
//!
//! `mode="softcore"` is `eps*((sigma/d)^n - 1)`, which diverges as `d -> 0` so
//! overlap becomes unreachable rather than merely costly. `n = 2` rather than a
//! Lennard-Jones-like 6, and the source records the comparison: at **equal contact
//! energy** (both tuned to `E(0.30 nm) = 5 kT`, needing `eps = 3.277` at n=6
//! against `eps = 22.3` at n=2) the capped force at `d_floor = 0.20 nm` is 8433 pN
//! at n=6 against 983 pN at n=2, and a 6th-power wall aborts the L-BFGS-B line
//! search.

use crate::geom::{norm, sub, Positions};
use crate::solve::neighbor::{pairs_within, VerletList};
use crate::solve::ElasticModel;
use std::collections::{BTreeMap, HashSet};

/// Repulsion onset, nm. Python: `CONTACT_GAP_NM`.
///
/// Sits below the 0.426 nm designed-contact distance so correct geometry is never
/// pushed apart; only closer approaches are penalised. Raise it only together with
/// [`designed_contacts`].
pub const CONTACT_GAP_NM: f64 = 0.42;

/// Repulsion stiffness, pN/nm. Python: `K_REPULSION`.
///
/// Deliberately soft — comparable to the kissing loop (30) rather than to a base
/// pair (3e5) — so sterics bias the search between near-degenerate minima without
/// overwhelming the structural terms.
pub const K_REPULSION: f64 = 50.0;

/// Verlet skin, nm. Python: `VERLET_SKIN_NM`. Pairs are listed out to
/// `gap + skin` and the list is reused until something moves more than `skin/2`.
pub const VERLET_SKIN_NM: f64 = 0.30;

/// Nucleotides closer than this in the built geometry are treated as designed
/// contacts. Python: `DESIGNED_TOL_NM`.
pub const DESIGNED_TOL_NM: f64 = 0.62;

/// Lower edge of the designed-contact band, nm. Python: `DESIGNED_FLOOR_NM`.
///
/// **Load-bearing, not a formality.** A tol-only rule excludes everything closer
/// than `tol_nm` in the input, which silently exempts genuine interpenetration the
/// input already contains: on the 2573-nt nanopore bundle all 22 sub-0.45 nm pairs
/// — down to 0.238 nm — fell inside the old exclusion set, so the steric term had
/// exactly zero energy and zero gradient at every `k_rep` from 50 to 10000. A
/// designed helix-packing contact sits near 0.43-0.51 nm; a pair at 0.24 nm is a
/// defect to be pushed apart, not a feature to preserve.
pub const DESIGNED_FLOOR_NM: f64 = 0.40;

/// Softcore exponent. Python: `SOFTCORE_N`. See the module docs for why 2 and not
/// 6.
pub const SOFTCORE_N: i32 = 2;

/// Softcore well depth, pN·nm. Python: `SOFTCORE_EPS`.
///
/// Solved rather than guessed: relieving a clash by bending must *pay*. A 5 deg/bp
/// bend of an 11-bp stack costs 4.4 kT, so a contact at 0.30 nm must cost more.
/// Solving `eps*((sigma/0.30)^n - 1) = 5 kT` at `n = 2`, `sigma = 0.42` gives 22.3,
/// which leaves the designed-packing shell nearly free (0.53 kT at 0.40 nm) while
/// making a 0.30 nm approach 5.0 kT and a 0.21 nm approach 15.6 kT.
pub const SOFTCORE_EPS: f64 = 22.3;

/// Distance below which the softcore is linearly extrapolated inward, nm.
/// Python: `ContactTerm.d_floor`.
///
/// 0.20, not 0.05: with the shipped `n=2`/`eps=22.3` potential the capped force
/// scales as `1/d_floor^3`, giving 62940 pN at 0.05 and 7867 pN at 0.10 against
/// 983 pN at 0.20 — the last being the same order as the backbone spring
/// (2631 pN/nm). A gradient step that lands on top of another nucleotide must give
/// a large *finite* force, not an `inf` that aborts the line search.
pub const D_FLOOR_NM: f64 = 0.20;

/// Which functional form the repulsion takes. Python: `ContactTerm.mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Mode {
    /// `0.5 k (gap - d)^2`. Bounded, the original, and `for_model`'s default.
    #[default]
    Quadratic,
    /// `eps ((gap/d)^n - 1)`, linearised below [`D_FLOOR_NM`]. Divergent, so
    /// overlap is unreachable rather than merely expensive.
    Softcore,
}

/// Close pairs present in the as-built structure, as an exclusion set.
///
/// Python: `solve/contact.py::designed_contacts`. These are the contacts the
/// designer put there. Measured on five PyfuRNAce designs, the built geometry
/// always contains a group at 0.426 nm and a shell at 0.509 nm; excluding the band
/// `[floor_nm, tol_nm]` captures both. Pairs **below** `floor_nm` are never
/// excluded — see [`DESIGNED_FLOOR_NM`].
///
/// Returns `(i, j)` with `i < j`.
#[must_use]
pub fn designed_contacts(
    pos_built: &Positions,
    tol_nm: f64,
    floor_nm: f64,
) -> HashSet<(usize, usize)> {
    pairs_within(pos_built, tol_nm)
        .into_iter()
        .filter(|&(a, b)| pos_built.dist(a, b) >= floor_nm)
        .collect()
}

/// Designed close pairs with each one's **own** built separation as its onset.
///
/// Python: `solve/contact.py::designed_onsets`. [`designed_contacts`] returns the
/// same pairs as a permanent exemption, which is too generous: a pair excluded at
/// 0.42 nm may then be driven to 0.05 nm over the course of a relaxation and never
/// pay anything. Measured on the triangle, all 24 sub-0.45 nm contacts in the built
/// structure were on the exclusion list and the steric energy at the built geometry
/// was exactly 0.0, so every one of them was free to collapse.
///
/// Returning `(pair, onset)` instead lets the term treat a designed contact as a
/// **floor** rather than a hole: zero energy at the separation the designer chose,
/// rising only if the pair is squeezed tighter than that.
#[must_use]
pub fn designed_onsets(
    pos_built: &Positions,
    tol_nm: f64,
    floor_nm: f64,
) -> Vec<((usize, usize), f64)> {
    pairs_within(pos_built, tol_nm)
        .into_iter()
        .filter_map(|(a, b)| {
            let d = pos_built.dist(a, b);
            (d >= floor_nm).then_some(((a, b), d))
        })
        .collect()
}

/// How designed contacts are handled. Python: `for_model(designed_mode=...)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DesignedMode {
    /// Add them to the exclusion set — the historical behaviour and Python's
    /// default. Nothing in the set is ever repelled.
    #[default]
    Exclude,
    /// Keep them repellable but give each its own onset, so a designed 0.42 nm
    /// packing contact is free at 0.42 nm and pays if squeezed tighter.
    Floor,
}

/// Soft steric repulsion over a maintained neighbour list.
///
/// Python: `solve/contact.py::ContactTerm`.
///
/// **Deliberately does not implement [`crate::solve::term::Term`]** — see the
/// module docs. It cannot be attached to an [`ElasticModel`], which is the point.
///
/// The term is stateful: it caches a neighbour list and the positions it was built
/// at. That state is a **pure optimisation** — [`Self::energy_gradient`] returns
/// the same value whatever the cache contains, which [`Self::verify_cache`]
/// checks.
#[derive(Debug, Clone)]
pub struct ContactTerm {
    /// Repulsion onset, nm.
    pub gap: f64,
    /// Repulsion stiffness, pN/nm.
    pub k_rep: f64,
    /// Verlet skin, nm.
    pub skin: f64,
    /// Pairs never repelled: the model's bonded/triple pairs and, in
    /// [`DesignedMode::Exclude`], its designed contacts.
    pub exclude: HashSet<(usize, usize)>,
    /// Which functional form.
    pub mode: Mode,
    /// Softcore exponent.
    pub n_soft: i32,
    /// Softcore well depth.
    pub eps_soft: f64,
    /// Softcore inward linearisation distance.
    pub d_floor: f64,
    /// Designed pairs with their own onsets, in [`DesignedMode::Floor`].
    ///
    /// A `BTreeMap` rather than a hash map because Python materialises this as
    /// `sorted(self.floors.items())` before summing, and the sum order affects the
    /// last bits of the total.
    pub floors: BTreeMap<(usize, usize), f64>,
    verlet: VerletList,
}

impl ContactTerm {
    /// A term with the library constants and an explicit exclusion set.
    #[must_use]
    pub fn new(gap: f64, k_rep: f64, skin: f64, exclude: HashSet<(usize, usize)>) -> Self {
        Self {
            gap,
            k_rep,
            skin,
            exclude,
            mode: Mode::Quadratic,
            n_soft: SOFTCORE_N,
            eps_soft: SOFTCORE_EPS,
            d_floor: D_FLOOR_NM,
            floors: BTreeMap::new(),
            verlet: VerletList::new(gap, skin),
        }
    }

    /// Assemble the exclusion set from a model and its built geometry.
    ///
    /// Python: `ContactTerm.for_model`. In [`DesignedMode::Floor`] only pairs that
    /// are **not already** structurally excluded get a floor: `model.exclusions()`
    /// holds bonded neighbours, base-paired partners and the duplex neighbourhood,
    /// which are close by construction rather than by design, and a floor on them
    /// would fight the bonded terms. Measured on the triangle: 4170 designed pairs,
    /// 4009 already structurally excluded, leaving 161 genuine non-bonded contacts.
    #[must_use]
    pub fn for_model(
        model: &ElasticModel,
        pos_built: &Positions,
        mode: Mode,
        designed_mode: DesignedMode,
    ) -> Self {
        let mut ex = model.exclusions();
        let mut floors = BTreeMap::new();
        match designed_mode {
            DesignedMode::Floor => {
                for (pair, onset) in designed_onsets(pos_built, DESIGNED_TOL_NM, DESIGNED_FLOOR_NM)
                {
                    if !ex.contains(&pair) {
                        floors.insert(pair, onset);
                    }
                }
            }
            DesignedMode::Exclude => {
                ex.extend(designed_contacts(
                    pos_built,
                    DESIGNED_TOL_NM,
                    DESIGNED_FLOOR_NM,
                ));
            }
        }
        let mut t = Self::new(CONTACT_GAP_NM, K_REPULSION, VERLET_SKIN_NM, ex);
        t.mode = mode;
        t.floors = floors;
        t
    }

    /// The current candidate pair list, rebuilt if the skin was breached.
    /// Python: `ContactTerm.pairs`.
    pub fn pairs(&mut self, pos: &Positions) -> &[(usize, usize)] {
        self.verlet.pairs(pos, &self.exclude)
    }

    /// Rebuild count. Python: `n_rebuild`.
    #[must_use]
    pub fn n_rebuild(&self) -> usize {
        self.verlet.n_rebuild
    }

    /// Evaluation count. Python: `n_eval`.
    #[must_use]
    pub fn n_eval(&self) -> usize {
        self.verlet.n_eval
    }

    /// Drop the cache. Python: `ContactTerm.reset` — call after moving atoms by
    /// something other than an optimiser step.
    pub fn reset(&mut self) {
        self.verlet.reset();
    }

    /// Repulsion energy and its analytic gradient.
    ///
    /// Python: `ContactTerm.energy_gradient`. Flat `3N` gradient, zeroed here
    /// rather than by a caller since this is not a [`crate::solve::term::Term`] and
    /// has no accumulation contract to honour.
    ///
    /// Every return path goes through the designed-contact floor, and that is the
    /// whole point: the floor governs pairs sitting **between** `gap` and their own
    /// larger built separation, so in the regime it exists for the main term
    /// contributes nothing and returns early. Adding the floor only at the final
    /// return left it unreachable — a designed pair at 0.459 nm with a 0.5095 nm
    /// onset scored exactly 0.00 instead of 2.92 pN·nm, and only began to register
    /// once it had fallen below the 0.42 nm global gap, which is precisely the
    /// collapse the floor is meant to prevent.
    pub fn energy_gradient(&mut self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        if self.k_rep <= 0.0 && self.mode == Mode::Quadratic {
            // Python returns early on `k_rep <= 0` before the floor, so a
            // zero-stiffness term contributes nothing at all — including no floor.
            return (0.0, g);
        }
        let mut e = 0.0;
        let (gap, mode, n_soft, eps_soft, d_floor) = (
            self.gap,
            self.mode,
            self.n_soft,
            self.eps_soft,
            self.d_floor,
        );
        let k_rep = self.k_rep;

        // Collect first: `pairs` borrows self mutably through the Verlet list.
        let prs: Vec<(usize, usize)> = self.pairs(pos).to_vec();
        for (p, q) in prs {
            let dv = sub(pos.row(q), pos.row(p));
            let mut dd = norm(dv);
            let mut dvv = dv;
            match mode {
                Mode::Softcore => {
                    // Exactly coincident nucleotides must NOT be dropped. Under a
                    // divergent potential that would score the single worst
                    // configuration — perfect superposition — as free, inverting
                    // the term's purpose. Nudge them onto an arbitrary but definite
                    // axis so they carry the floor penalty and a force that pushes
                    // them apart.
                    if dd <= 1e-12 {
                        dvv = [1e-13, 0.0, 0.0];
                        dd = 1e-13;
                    }
                    if dd >= gap {
                        continue;
                    }
                }
                Mode::Quadratic => {
                    if !(dd > 1e-12 && dd < gap) {
                        continue;
                    }
                }
            }
            let (e_pair, de_dd) = match mode {
                Mode::Quadratic => {
                    let pen = gap - dd;
                    (0.5 * k_rep * pen * pen, -k_rep * pen)
                }
                Mode::Softcore => {
                    // E = eps*((sigma/d)^n - 1), dE/dd = -n*eps*sigma^n / d^(n+1).
                    // Below d_floor the form is linearised in d, C1 at the floor.
                    let de = dd.max(d_floor);
                    let sn = gap.powi(n_soft);
                    let de_dd = -f64::from(n_soft) * eps_soft * sn / de.powi(n_soft + 1);
                    let e_at = eps_soft * ((gap / de).powi(n_soft) - 1.0);
                    if dd < d_floor {
                        (e_at + de_dd * (dd - d_floor), de_dd)
                    } else {
                        (e_at, de_dd)
                    }
                }
            };
            e += e_pair;
            let f = de_dd / dd;
            for c in 0..3 {
                g[q * 3 + c] += f * dvv[c];
                g[p * 3 + c] -= f * dvv[c];
            }
        }
        let (ef, gf) = self.floor_energy(pos);
        for (a, b) in g.iter_mut().zip(gf.iter()) {
            *a += *b;
        }
        (e + ef, g)
    }

    /// Quadratic penalty for a **designed** pair squeezed below its built
    /// separation. Python: `ContactTerm._floor_energy`.
    ///
    /// Always quadratic, even when the main term is softcore: these pairs start
    /// exactly at their onset, where a divergent form would be poorly scaled.
    fn floor_energy(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; pos.len() * 3];
        if self.floors.is_empty() {
            return (0.0, g);
        }
        let mut e = 0.0;
        // BTreeMap iteration is sorted, matching Python's `sorted(items)`.
        for (&(p, q), &onset) in &self.floors {
            let dv = sub(pos.row(q), pos.row(p));
            let dd = norm(dv);
            if !(dd > 1e-12 && dd < onset) {
                continue;
            }
            let pen = onset - dd;
            e += 0.5 * self.k_rep * pen * pen;
            let f = (-self.k_rep * pen) / dd;
            for c in 0..3 {
                g[q * 3 + c] += f * dv[c];
                g[p * 3 + c] -= f * dv[c];
            }
        }
        (e, g)
    }

    /// Non-excluded pairs closer than `cutoff` (default the repulsion onset).
    /// Python: `ContactTerm.count`.
    #[must_use]
    pub fn count(&self, pos: &Positions, cutoff: Option<f64>) -> usize {
        let cut = cutoff.unwrap_or(self.gap);
        pairs_within(pos, cut)
            .into_iter()
            .filter(|pair| !self.exclude.contains(pair))
            .count()
    }

    /// Does the cached list give the same answer as a fresh one?
    ///
    /// Python: `ContactTerm.verify_cache`. The Verlet guarantee is only as good as
    /// the skin logic; this is the test that the optimisation is not silently
    /// dropping contacts.
    #[must_use]
    pub fn verify_cache(&mut self, pos: &Positions, tol: f64) -> bool {
        let (e_cached, g_cached) = self.energy_gradient(pos);
        let mut fresh = Self::new(self.gap, self.k_rep, self.skin, self.exclude.clone());
        fresh.mode = self.mode;
        fresh.n_soft = self.n_soft;
        fresh.eps_soft = self.eps_soft;
        fresh.d_floor = self.d_floor;
        fresh.floors = self.floors.clone();
        let (e_fresh, g_fresh) = fresh.energy_gradient(pos);
        (e_cached - e_fresh).abs() <= tol * e_fresh.abs().max(1.0)
            && g_cached
                .iter()
                .zip(g_fresh.iter())
                .all(|(a, b)| (a - b).abs() <= 1e-10)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_at(d: f64) -> Positions {
        Positions::from_rows(&[[0.0; 3], [d, 0.0, 0.0]])
    }

    fn bare(gap: f64) -> ContactTerm {
        ContactTerm::new(gap, K_REPULSION, VERLET_SKIN_NM, HashSet::new())
    }

    #[test]
    fn the_quadratic_form_matches_the_closed_form() {
        let mut t = bare(CONTACT_GAP_NM);
        let p = two_at(0.30);
        let (e, g) = t.energy_gradient(&p);
        let pen = CONTACT_GAP_NM - 0.30;
        assert!((e - 0.5 * K_REPULSION * pen * pen).abs() < 1e-12, "E = {e}");
        // Repulsive, and note the SIGN CONVENTION: this is dE/dx, not the force.
        // Vertex 1 sits at +x and must be pushed further +x, so its gradient is
        // NEGATIVE (descent moves against the gradient). Python:
        // `fv = (dEdd/dd)*dv` with `dEdd = -k_rep*pen < 0`, added at q and negated
        // at p. Getting this backwards inverts the term into an attraction, so the
        // test asserts the convention rather than "it is repulsive".
        assert!(
            g[3] < 0.0,
            "dE/dx at the outer vertex must be negative: {g:?}"
        );
        assert!(g[0] > 0.0, "and positive at the inner one: {g:?}");
        assert!((g[0] + g[3]).abs() < 1e-12, "equal and opposite");
    }

    #[test]
    fn nothing_beyond_the_gap_is_charged() {
        let mut t = bare(CONTACT_GAP_NM);
        let (e, g) = t.energy_gradient(&two_at(0.50));
        assert_eq!(e, 0.0);
        assert!(g.iter().all(|&v| v == 0.0));
    }

    #[test]
    fn the_quadratic_gradient_matches_a_central_difference() {
        let mut t = bare(CONTACT_GAP_NM);
        let p = two_at(0.31);
        let (_, g) = t.energy_gradient(&p);
        let h = 1e-7;
        let mut up = p.clone();
        up.set_row(1, [0.31 + h, 0.0, 0.0]);
        let mut dn = p.clone();
        dn.set_row(1, [0.31 - h, 0.0, 0.0]);
        t.reset();
        let ep = t.energy_gradient(&up).0;
        t.reset();
        let em = t.energy_gradient(&dn).0;
        let num = (ep - em) / (2.0 * h);
        assert!(
            (num - g[3]).abs() / num.abs().max(1.0) < 1e-6,
            "num {num} ana {}",
            g[3]
        );
    }

    #[test]
    fn the_quadratic_form_is_bounded_which_is_the_documented_defect() {
        // Total overlap costs 0.5*k*gap^2 = 4.41 pN.nm = 1.03 kT at k = 50, while a
        // 5 deg/bp bend of an 11-bp stack costs 4.4 kT. So a clash is CHEAPER than
        // a bend and the solver rationally interpenetrates. Asserted rather than
        // commented, because it is the measured reason the softcore form exists.
        let mut t = bare(CONTACT_GAP_NM);
        let worst = t.energy_gradient(&two_at(1e-9)).0;
        let bound = 0.5 * K_REPULSION * CONTACT_GAP_NM * CONTACT_GAP_NM;
        assert!(worst <= bound + 1e-9, "{worst} exceeds the bound {bound}");
        assert!(bound < 4.42, "bound is {bound} pN.nm");
    }

    #[test]
    fn the_softcore_form_diverges_where_the_quadratic_saturates() {
        let mut soft = bare(CONTACT_GAP_NM);
        soft.mode = Mode::Softcore;
        let near = soft.energy_gradient(&two_at(0.30)).0;
        soft.reset();
        let closer = soft.energy_gradient(&two_at(0.22)).0;
        assert!(closer > near, "{closer} must exceed {near}");
        // The calibration target: E(0.30 nm) = 5 kT = 5 * 4.28 pN.nm = 21.4.
        assert!(
            (near - 21.4).abs() < 1.0,
            "E(0.30) = {near}, target ~21.4 pN.nm"
        );
    }

    #[test]
    fn coincident_nucleotides_are_charged_under_the_softcore_not_dropped() {
        // The inversion the Python comment warns about: dropping d == 0 would score
        // perfect superposition as FREE under a divergent potential.
        let mut soft = bare(CONTACT_GAP_NM);
        soft.mode = Mode::Softcore;
        let (e, g) = soft.energy_gradient(&Positions::from_rows(&[[0.0; 3], [0.0; 3]]));
        assert!(e > 0.0, "coincident pair must cost something, got {e}");
        assert!(g.iter().all(|v| v.is_finite()), "and a finite force: {g:?}");
        assert!(g[3].abs() > 0.0, "with a definite direction");
    }

    #[test]
    fn the_softcore_force_is_capped_at_the_floor_rather_than_infinite() {
        // 983 pN at d_floor = 0.20 with the shipped n=2/eps=22.3, per the docs.
        let mut soft = bare(CONTACT_GAP_NM);
        soft.mode = Mode::Softcore;
        let (_, g) = soft.energy_gradient(&two_at(0.02));
        let f = g[3].abs();
        assert!(f.is_finite() && f < 2000.0, "capped force {f} pN");
        // And the cap is the value AT the floor, so pushing closer does not raise it.
        soft.reset();
        let (_, g2) = soft.energy_gradient(&two_at(0.15));
        assert!((g2[3].abs() - f).abs() < 1e-6, "the force must saturate");
    }

    #[test]
    fn the_softcore_is_c1_at_the_floor() {
        let mut soft = bare(CONTACT_GAP_NM);
        soft.mode = Mode::Softcore;
        let h = 1e-9;
        soft.reset();
        let below = soft.energy_gradient(&two_at(D_FLOOR_NM - h)).0;
        soft.reset();
        let above = soft.energy_gradient(&two_at(D_FLOOR_NM + h)).0;
        assert!(
            (below - above).abs() < 1e-4,
            "value jump {}",
            (below - above).abs()
        );
    }

    #[test]
    fn exclusions_suppress_a_pair_entirely() {
        let mut ex = HashSet::new();
        ex.insert((0, 1));
        let mut t = ContactTerm::new(CONTACT_GAP_NM, K_REPULSION, VERLET_SKIN_NM, ex);
        assert_eq!(t.energy_gradient(&two_at(0.10)).0, 0.0);
        assert_eq!(t.count(&two_at(0.10), None), 0);
    }

    #[test]
    fn designed_contacts_exclude_the_band_but_not_below_the_floor() {
        // Three pairs at 0.24 (defect), 0.45 (designed), 0.70 (far). The 0.24 pair
        // must NOT be excluded — that is the nanopore failure the floor fixes.
        let p = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [0.24, 0.0, 0.0],
            [0.0, 5.0, 0.0],
            [0.45, 5.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.70, 10.0, 0.0],
        ]);
        let dc = designed_contacts(&p, DESIGNED_TOL_NM, DESIGNED_FLOOR_NM);
        assert!(
            !dc.contains(&(0, 1)),
            "a 0.24 nm pair is a defect, not a design"
        );
        assert!(dc.contains(&(2, 3)), "a 0.45 nm pair is designed packing");
        assert!(!dc.contains(&(4, 5)), "0.70 nm is beyond the tolerance");
    }

    #[test]
    fn a_floor_charges_a_designed_pair_squeezed_below_its_own_onset() {
        // The case the floor exists for, and the one an exclusion misses: a pair
        // between `gap` and its built separation. At 0.459 nm with a 0.5095 nm
        // onset the main term contributes nothing (0.459 > gap = 0.42), so only the
        // floor can charge it.
        let mut t = bare(CONTACT_GAP_NM);
        t.floors.insert((0, 1), 0.5095);
        let (e, g) = t.energy_gradient(&two_at(0.459));
        let pen = 0.5095 - 0.459;
        assert!((e - 0.5 * K_REPULSION * pen * pen).abs() < 1e-12, "E = {e}");
        // The Python docstring quotes 2.92 pN.nm for this pair, but at whatever
        // `k_rep` that measurement used — at the library `K_REPULSION = 50` the
        // same geometry gives 0.0638. Recorded rather than asserted: importing the
        // 2.92 here would be testing a different configuration's constant.
        assert!(e > 0.0, "the floor must charge it at all: {e}");
        assert!(g[3] < 0.0, "and push it apart, not merely score it: {g:?}");
    }

    #[test]
    fn a_pair_at_its_onset_is_free() {
        let mut t = bare(CONTACT_GAP_NM);
        t.floors.insert((0, 1), 0.5095);
        assert_eq!(t.energy_gradient(&two_at(0.5095)).0, 0.0);
    }

    #[test]
    fn the_verlet_cache_does_not_change_the_answer() {
        // Python's `verify_cache`, on a cloud dense enough to have real pairs.
        let pts: Vec<[f64; 3]> = (0..120)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let f = i as f64;
                [0.35 * (f % 10.0), 0.35 * ((f / 10.0).floor()), 0.0]
            })
            .collect();
        let p = Positions::from_rows(&pts);
        let mut t = bare(CONTACT_GAP_NM);
        assert!(
            t.energy_gradient(&p).0 > 0.0,
            "the fixture must have contacts"
        );
        // Move less than skin/2 so the list is reused, then check the answer holds.
        let mut moved = p.clone();
        for i in 0..moved.len() {
            let r = moved.row(i);
            moved.set_row(i, [r[0] + 0.03, r[1] - 0.02, r[2] + 0.01]);
        }
        let before = t.n_rebuild();
        assert!(t.verify_cache(&moved, 1e-10));
        assert_eq!(
            t.n_rebuild(),
            before,
            "the point is that it did NOT rebuild"
        );
    }

    #[test]
    fn for_model_excludes_bonded_pairs_and_designed_contacts() {
        let p = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [0.35, 0.0, 0.0],
            [0.0, 5.0, 0.0],
            [0.45, 5.0, 0.0],
        ]);
        let m = ElasticModel::new(p.clone(), vec![(0, 1)], &[1.0], None, Vec::new(), &[], None)
            .unwrap();
        let t = ContactTerm::for_model(&m, &p, Mode::Quadratic, DesignedMode::Exclude);
        assert!(t.exclude.contains(&(0, 1)), "bonded");
        assert!(t.exclude.contains(&(2, 3)), "designed contact at 0.45 nm");
        assert!(t.floors.is_empty(), "Exclude mode assigns no floors");
    }

    #[test]
    fn floor_mode_skips_pairs_that_are_already_structurally_excluded() {
        // A floor on a bonded pair would fight the bonded term. Python filters
        // those out; measured on the triangle, 4009 of 4170 designed pairs were
        // already excluded.
        let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [0.45, 0.0, 0.0]]);
        let m = ElasticModel::new(p.clone(), vec![(0, 1)], &[1.0], None, Vec::new(), &[], None)
            .unwrap();
        let t = ContactTerm::for_model(&m, &p, Mode::Quadratic, DesignedMode::Floor);
        assert!(
            t.floors.is_empty(),
            "the only designed pair is bonded, so no floor"
        );
    }

    #[test]
    fn zero_stiffness_contributes_nothing_including_no_floor() {
        // Python returns before `_with_floor` when `k_rep <= 0`.
        let mut t = ContactTerm::new(CONTACT_GAP_NM, 0.0, VERLET_SKIN_NM, HashSet::new());
        t.floors.insert((0, 1), 0.60);
        let (e, g) = t.energy_gradient(&two_at(0.10));
        assert_eq!(e, 0.0);
        assert!(g.iter().all(|&v| v == 0.0));
    }
}
