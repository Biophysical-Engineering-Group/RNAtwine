//! The **term interface**: what an optional physics term on
//! [`crate::solve::ElasticModel`] must provide.
//!
//! Owned by the **Elastic core** track. The KL and Structural tracks implement
//! this trait; they do not change it. If a term cannot be expressed through this
//! interface, say so in `PORT_LOG.md` rather than widening the trait silently —
//! the accumulation contract below is what keeps the Rust total bit-comparable
//! with Python's.
//!
//! # Python origin
//!
//! `solve/elastic.py::ElasticModel.energy_gradient` consults each optional slot
//! as
//!
//! ```python
//! if self.twist is not None:
//!     E_t, g_t = self.twist.energy_gradient(pos)
//!     E += E_t
//!     g += g_t
//! ```
//!
//! so a term is anything with `energy_gradient(pos) -> (E, grad)`. Two properties
//! of that Python line are load-bearing and are what this trait's contract
//! encodes:
//!
//! 1. **Each term builds its own gradient array and it is added whole.** The
//!    total is `g[k] = (((0 + stretch[k]) + bend[k]) + propeller[k]) + ...`, one
//!    addition per term per component. A term that accumulated directly into the
//!    shared buffer would instead fold its *internal* contributions into that
//!    running total one at a time, and floating-point addition is not
//!    associative, so the two differ in the last bits. Hence
//!    [`Term::energy_gradient`] receives a **zeroed scratch buffer**, writes its
//!    own gradient into it, and the caller adds it in.
//! 2. **Term order is fixed.** `ElasticModel::energy_gradient` accumulates in the
//!    order the Python source consults the slots, which
//!    `porting/dump_reference.py::TERM_SLOTS` records for exactly this reason:
//!    *"the order is load-bearing for the itemised decomposition: floating-point
//!    summation is not associative, so an itemisation that sums in a different
//!    order does not reproduce the total bit-for-bit."* The adopted-path subset of
//!    that order lives in [`crate::solve::elastic::TERM_ORDER`].
//!
//! # Why `&mut self`
//!
//! Some terms are genuinely stateful: `solve/contact.py` maintains a Verlet list
//! across calls and counts evaluations, and `solve/capsule.py` caches its
//! eligibility groups. Python mutates `self` inside `energy_gradient` and calls
//! that state "a pure optimisation" — [`Term::energy_gradient`] therefore takes
//! `&mut self` so the mutation is visible in the signature rather than hidden
//! behind interior mutability. The consequence for the minimiser is that the
//! objective closure is `FnMut`, which [`crate::solve::lbfgs`] accepts.
//!
//! # What a term must NOT do
//!
//! Change its answer as a function of its own cache. Python's
//! `ContactTerm.verify_cache` is the test for this and the port keeps it: a
//! cached neighbour list is an optimisation, not a different physics.

use crate::geom::Positions;

/// One optional physics term of the adopted set.
///
/// See the module docs for the accumulation contract. Implementors live in the
/// KL and Structural tracks' modules; this trait is the only thing they share
/// with the solver.
pub trait Term: std::fmt::Debug + Send {
    /// The Python attribute name of this term's slot on `ElasticModel`
    /// (`"twist"`, `"curl"`, `"kl_register"`, ...).
    ///
    /// Used by [`crate::solve::ElasticModel::energy_terms`] to label the itemised
    /// energy, which is what the golden references are keyed by
    /// (`geometries[i].per_term`). Return the Python name, not a Rust one.
    fn name(&self) -> &'static str;

    /// This term's energy at `pos`, writing its gradient into `grad`.
    ///
    /// `grad` is a flat `3N` buffer, **zeroed on entry**. Write into it; do not
    /// read it, and do not assume anything about what the other terms have
    /// contributed — the caller adds your buffer into the total afterwards, which
    /// is what reproduces Python's `g += g_t`.
    ///
    /// Python: `energy_gradient(pos) -> (E, grad)`.
    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64;

    /// Optional per-vertex energy split, for strain-density colouring.
    ///
    /// Accumulate into `ev` (length `N`, **not** zeroed — it is the shared
    /// accumulator, matching Python's `ev[a_] += e_`). Default: contribute
    /// nothing.
    ///
    /// Faithful to Python, which splits **only** stretch, bending and the point
    /// contact term per vertex; every other term is absent from `e_vertex`. A
    /// term that adds a split Python does not have would make the colouring
    /// disagree with the reference, so leave this alone unless the Python term
    /// has a `per_vertex` branch.
    fn per_vertex_energy(&mut self, pos: &Positions, ev: &mut [f64]) {
        let _ = (pos, ev);
    }

    /// Clone into a fresh box, so [`Box<dyn Term>`] can be `Clone` and therefore
    /// `ElasticModel` can be too. Implement as `Box::new(self.clone())`.
    fn box_clone(&self) -> Box<dyn Term>;
}

impl Clone for Box<dyn Term> {
    fn clone(&self) -> Self {
        self.box_clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A one-vertex spring, only to prove the trait is object-safe, clonable and
    /// usable through a `Box<dyn Term>`.
    #[derive(Debug, Clone)]
    struct Pull {
        k: f64,
    }

    impl Term for Pull {
        fn name(&self) -> &'static str {
            "pull"
        }
        fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
            let x = pos.row(0)[0];
            grad[0] = self.k * x;
            0.5 * self.k * x * x
        }
        fn box_clone(&self) -> Box<dyn Term> {
            Box::new(self.clone())
        }
    }

    #[test]
    fn a_boxed_term_is_clonable_and_callable() {
        let mut t: Box<dyn Term> = Box::new(Pull { k: 2.0 });
        let mut cloned = t.clone();
        let p = Positions::from_rows(&[[3.0, 0.0, 0.0]]);
        let mut g = vec![0.0; 3];
        let e = t.energy_gradient(&p, &mut g);
        assert!((e - 9.0).abs() < 1e-15);
        assert!((g[0] - 6.0).abs() < 1e-15);
        let mut g2 = vec![0.0; 3];
        assert!((cloned.energy_gradient(&p, &mut g2) - e).abs() < 1e-15);
        assert_eq!(t.name(), "pull");
    }

    #[test]
    fn per_vertex_defaults_to_contributing_nothing() {
        let mut t = Pull { k: 1.0 };
        let p = Positions::from_rows(&[[1.0, 0.0, 0.0]]);
        let mut ev = vec![7.0];
        t.per_vertex_energy(&p, &mut ev);
        assert_eq!(ev, vec![7.0], "the default must not touch the accumulator");
    }
}
