//! The **term interface**: what an optional physics term on [`crate::solve::ElasticModel`] must provide.
//!
//! Each term writes its gradient into a zeroed scratch buffer that the caller adds in, rather than accumulating into a shared buffer directly, since floating-point addition is not associative.
//!
//! Term order is fixed by [`crate::solve::elastic::TERM_ORDER`]; summing in a different order does not reproduce the same bit-for-bit total.
//!
//! Long-form notes: docs/term_reference.md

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
    /// `grad` is a flat `3N` buffer, zeroed on entry — write into it, never read it.
    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64;

    /// Optional per-vertex energy split, for strain-density coloring.
    ///
    /// Accumulate into `ev` (length `N`, **not** zeroed); only stretch, bending, and the point-contact term should write to it.
    fn per_vertex_energy(&mut self, pos: &Positions, ev: &mut [f64]) {
        let _ = (pos, ev);
    }

    /// Clone into a fresh box, so [`Box<dyn Term>`] can be `Clone`. Implement
    /// as `Box::new(self.clone())`.
    fn box_clone(&self) -> Box<dyn Term>;

    /// The groups of sites this term's energy reads together at `pos`, for the Hessian's
    /// sparsity pattern ([`crate::solve::hessian`]): every two sites of a group may be coupled,
    /// and no two sites outside a common group are. A contact term gives the pairs within its
    /// cutoff and its list's skin. A superset is safe; a missing pair makes the coloured
    /// Hessian wrong in that entry.
    fn couplings(&mut self, pos: &Positions, out: &mut Vec<Vec<usize>>);

    /// Switch a term whose descent gradient approximates its energy's to the exact one, or
    /// back: the curl polish ([`crate::pipeline`]). Returns whether that changed anything, false
    /// for a term without such a mode.
    fn set_consistent_gradient(&mut self, _on: bool) -> bool {
        false
    }
    /// The term's records at a conditioning barrier at `pos` (a weight below 1,
    /// [`crate::solve::barrier`]); `None` for a term without conditioned readings or with none
    /// at a barrier.
    fn barrier(&self, _pos: &Positions) -> Option<crate::solve::barrier::BarrierCount> {
        None
    }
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
        fn couplings(&mut self, _pos: &Positions, out: &mut Vec<Vec<usize>>) {
            out.push(vec![0]);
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
