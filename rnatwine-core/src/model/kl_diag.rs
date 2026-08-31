//! The KL-diagonal stiffness boost, as a settable and recordable parameter.
//!
//! Ported from Python `model/kl_diag.py`. Owned by the **KL terms** track.
//!
//! # OUT OF SCOPE on the adopted path — and the port must prove it
//!
//! `kl_diag_scale` is **unset** on the adopted path, so [`boost_kl_diagonals`] is
//! never called and every KL diagonal keeps `K_KL_PHYSICAL`. ADOPTED_TERMS.md
//! sec 4.4 shows the boost *improves* 6HBC_prog's twist, and it must still not be
//! enabled — the reference numbers were generated without it.
//!
//! [`kl_diagonal_edges`] is ported anyway because it is the only way to *check*
//! that: it identifies exactly the edge population the boost would touch, so a
//! parity test can assert that population's stiffness is unchanged. An empty
//! result is meaningful too — see [`kl_diagonal_edges`] on the match-by-value
//! selection.

use crate::io::pyfurnace_pk::KissingLoop;
use crate::solve::elastic::ElasticModel;
use crate::units::K_KL_PHYSICAL;

/// Multiplier on the KL diagonal edges. Python: `KL_DIAG_SCALE`.
///
/// 4.0 is the value the approved structures were folded with (`DIAG = 4.0` in
/// `scripts/series_revised.py`). **Not independently re-derived** — the Python
/// module exists to make that number reachable and recordable, not to re-tune it.
pub const KL_DIAG_SCALE: f64 = 4.0;

/// Indices of the KL DIAGONAL edges: both ends inside a KL unit, but not a rung.
///
/// Python: `kl_diagonal_edges`.
///
/// # Selection is by VALUE against `K_KL_PHYSICAL`, deliberately
///
/// That is how the approved script did it and is what keeps this identical to the
/// approved fold. A diagonal is an edge whose two ends are both KL nucleotides,
/// which is NOT one of the declared rung pairs, and whose stiffness is the KL
/// term's own — that last test is what excludes the cage and backbone edges
/// spanning the same nucleotides.
///
/// The consequence, which is why this function must run **after** the model is
/// fully built: matching on a stiffness value collides with any other population
/// sharing it. `KL_HALF_K` and `KL_FIXTURE_K` are both ~5e4 while `K_KL_PHYSICAL`
/// is 3.0e4, so they do not collide today — but that is a property of the current
/// constants, not a guarantee, and it is the same class of trap that bit the
/// Python repo twice.
#[must_use]
pub fn kl_diagonal_edges(
    model: &ElasticModel,
    kissing_loops: &[KissingLoop],
    tol: f64,
) -> Vec<usize> {
    let rungs: std::collections::BTreeSet<(usize, usize)> = kissing_loops
        .iter()
        .flat_map(|kl| kl.pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))))
        .collect();
    let nts: std::collections::BTreeSet<usize> = kissing_loops
        .iter()
        .flat_map(|kl| kl.pairs.iter().flat_map(|&(a, b)| [a, b]))
        .collect();

    (0..model.stretch.edges.len())
        .filter(|&i| {
            let (a, b) = model.stretch.edges[i];
            if rungs.contains(&(a.min(b), a.max(b))) {
                return false;
            }
            nts.contains(&a)
                && nts.contains(&b)
                && (model.stretch.k_edge[i] - K_KL_PHYSICAL).abs() < tol
        })
        .collect()
}

/// What [`boost_kl_diagonals`] delivered.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiagReport {
    /// Edges boosted.
    pub n_edges: usize,
    /// The scale requested.
    pub scale: f64,
    /// Stiffness of the first boosted edge before, or `None` when none matched.
    pub k_before: Option<f64>,
    /// ...and after.
    pub k_after: Option<f64>,
}

/// Multiply the KL diagonal stiffnesses by `scale`.
///
/// Python: `boost_kl_diagonals`. **Not called on the adopted path.**
///
/// MUST be called AFTER the model is fully built — see [`kl_diagonal_edges`] on the
/// match-by-value collision.
///
/// The report carries the **delivered** stiffness, because the standing rule on the
/// Python project is that a stiffness arm reads back what arrived rather than
/// trusting the constant it asked for.
pub fn boost_kl_diagonals(
    model: &mut ElasticModel,
    kissing_loops: &[KissingLoop],
    scale: f64,
) -> DiagReport {
    let idx = kl_diagonal_edges(model, kissing_loops, 1e-6);
    let k_before = idx.first().map(|&i| model.stretch.k_edge[i]);
    for &i in &idx {
        model.stretch.k_edge[i] *= scale;
    }
    let k_after = idx.first().map(|&i| model.stretch.k_edge[i]);
    DiagReport {
        n_edges: idx.len(),
        scale,
        k_before,
        k_after,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Positions;
    use crate::model::kissing_loop::KL_STEM_K;

    /// A model spanning one 2-bp KL with a rung, a diagonal at `K_KL_PHYSICAL`,
    /// and a cage edge over the same nucleotides at a different stiffness.
    fn diag_model() -> (ElasticModel, Vec<KissingLoop>) {
        let pos = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.51],
            [1.02, 0.0, 0.0],
            [1.02, 0.0, 0.51],
            [5.0, 0.0, 0.0],
        ]);
        // 0-2 and 1-3 are rungs; 0-3 is a diagonal; 1-2 is a cage edge at 5e4;
        // 0-4 leaves the unit entirely.
        let edges = vec![(0, 2), (1, 3), (0, 3), (1, 2), (0, 4)];
        let k = vec![
            K_KL_PHYSICAL,
            K_KL_PHYSICAL,
            K_KL_PHYSICAL,
            KL_STEM_K,
            K_KL_PHYSICAL,
        ];
        let m = ElasticModel::new(pos, edges, &k, None, Vec::new(), &[0.0], None).unwrap();
        let mut kl = KissingLoop::from_ranges("k", (0, 1), (2, 3), f64::NAN, 1.0);
        kl.pairs = vec![(0, 2), (1, 3)];
        (m, vec![kl])
    }

    #[test]
    fn selects_diagonals_and_excludes_rungs_cage_edges_and_outsiders() {
        let (m, kls) = diag_model();
        assert_eq!(
            kl_diagonal_edges(&m, &kls, 1e-6),
            vec![2],
            "only edge 2 is intra-unit, non-rung, and at the KL stiffness"
        );
    }

    #[test]
    fn the_stiffness_test_is_what_excludes_a_cage_edge_over_the_same_pair() {
        // Edge 3 (1-2) spans two KL nucleotides and is not a rung, so WITHOUT the
        // stiffness test it would be boosted as a diagonal. This is the collision
        // the match-by-value selection depends on avoiding.
        let (mut m, kls) = diag_model();
        m.stretch.k_edge[3] = K_KL_PHYSICAL;
        assert_eq!(
            kl_diagonal_edges(&m, &kls, 1e-6),
            vec![2, 3],
            "a cage edge sharing the KL stiffness IS picked up — the selection \
             cannot distinguish them, which is why it must run after the build"
        );
    }

    #[test]
    fn the_boost_reports_the_delivered_stiffness() {
        let (mut m, kls) = diag_model();
        let r = boost_kl_diagonals(&mut m, &kls, KL_DIAG_SCALE);
        assert_eq!(r.n_edges, 1);
        assert!((r.k_before.unwrap() - K_KL_PHYSICAL).abs() < 1e-9);
        assert!((r.k_after.unwrap() - 4.0 * K_KL_PHYSICAL).abs() < 1e-9);
        // ...and it is idempotent only in the sense that a second call compounds,
        // which is why the pipeline guards it rather than the function.
        let r2 = boost_kl_diagonals(&mut m, &kls, KL_DIAG_SCALE);
        assert_eq!(r2.n_edges, 0, "boosted edges no longer match K_KL_PHYSICAL");
    }
}
