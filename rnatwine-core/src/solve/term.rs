//! The **term interface**: what an optional physics term on
//! [`crate::solve::ElasticModel`] must provide.
//!
//! Two properties of the accumulation are load-bearing, because floating-point
//! addition is not associative:
//!
//! 1. **Each term builds its own gradient and it is added whole.**
//!    [`Term::energy_gradient`] receives a **zeroed scratch buffer**, writes its
//!    own gradient into it, and the caller adds it in. A term accumulating
//!    directly into the shared buffer would fold its internal contributions into
//!    the running total one at a time, changing the last bits of the result.
//! 2. **Term order is fixed** — [`crate::solve::elastic::TERM_ORDER`]. An
//!    itemisation summed in a different order does not reproduce the total
//!    bit-for-bit.
//!
//! `energy_gradient` takes `&mut self` because some terms are stateful (a Verlet
//! list, cached eligibility groups), which makes the objective closure `FnMut`.
//! Such a cache is an optimisation, not different physics: a term must never
//! change its answer as a function of its own cache.

use crate::geom::Positions;

/// One optional physics term of the adopted set.
///
/// See the module docs for the accumulation contract.
pub trait Term: std::fmt::Debug + Send {
    /// This term's slot name on `ElasticModel` (`"twist"`, `"curl"`,
    /// `"kl_register"`, ...), used to label itemised energy output.
    fn name(&self) -> &'static str;

    /// This term's energy at `pos`, writing its gradient into `grad`.
    ///
    /// `grad` is a flat `3N` buffer, **zeroed on entry**. Write into it; do not
    /// read it or assume anything about other terms' contributions.
    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64;

    /// Optional per-vertex energy split, for strain-density colouring.
    ///
    /// Accumulate into `ev` (length `N`, **not** zeroed — it is a shared
    /// accumulator). Default: contribute nothing.
    ///
    /// Only stretch, bending and the point contact term split per vertex;
    /// every other term must leave `ev` untouched.
    fn per_vertex_energy(&mut self, pos: &Positions, ev: &mut [f64]) {
        let _ = (pos, ev);
    }

    /// Clone into a fresh box, so [`Box<dyn Term>`] can be `Clone`. Implement
    /// as `Box::new(self.clone())`.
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
