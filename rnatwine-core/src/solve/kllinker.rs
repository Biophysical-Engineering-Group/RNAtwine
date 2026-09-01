//! The outer KL-to-stem linker step: rest-length and stiffness retargeting.
//!
//! `apply_linker` is disabled by default and is not part of the adopted
//! pipeline configuration.
//!
//! A backbone spring at k = 2631 pN/nm resting at 8.30 A against a normal
//! 5.09 A step produces a long bond at the KL-stem seam; the step before it
//! is also stretched relative to an ordinary backbone step.

use crate::io::pyfurnace_pk::KissingLoop;
use crate::solve::elastic::ElasticModel;

/// Deposited rest for the long linker step (the one adjacent to rung 1), nm.
///
/// Measured, not fitted.
pub const DEPOSITED_LONG_NM: f64 = 0.763;

/// Deposited rest for the step before the long linker step, nm.
pub const DEPOSITED_SHORT_NM: f64 = 0.540;

/// Stiffness multiplier on the linker steps.
///
/// Takes k from 2631 to ~5.3e4 pN/nm, into the same decade as the cage terms
/// it resists rather than a decade below them.
pub const LINKER_K_SCALE: f64 = 20.0;

/// Rest length above which a backbone step at a KL junction counts as a linker, nm.
///
/// Keyed on the rest length rather than index position, because linker length
/// varies by design, and on a threshold rather than equality, because a rest
/// may already have been retargeted by another term.
pub const LINKER_REST_MIN_NM: f64 = 0.60;

/// How far from a loop nucleotide a stretched step still counts as its linker.
///
/// Must be 0: only the step that touches a loop nucleotide is retargeted.
/// Widening this also retargets unrelated stretched steps and must not be done.
pub const LINKER_MAX_INDEX_GAP: usize = 0;

/// Edge indices of the KL-to-stem linker steps.
///
/// Returns an empty list rather than guessing when the model exposes no rest
/// lengths, so a caller can tell "applied nothing" from a fabricated result.
#[must_use]
pub fn linker_steps(model: &ElasticModel, kissing_loops: &[KissingLoop]) -> Vec<usize> {
    if model.stretch.rest_len.len() != model.stretch.edges.len() {
        return Vec::new();
    }
    let kl_nt: std::collections::BTreeSet<usize> = kissing_loops
        .iter()
        .flat_map(|kl| kl.pairs.iter().flat_map(|&(a, b)| [a, b]))
        .collect();
    if kl_nt.is_empty() {
        return Vec::new();
    }
    (0..model.stretch.edges.len())
        .filter(|&i| {
            let (a, b) = model.stretch.edges[i];
            if a.abs_diff(b) != 1 {
                return false;
            }
            if model.stretch.rest_len[i] <= LINKER_REST_MIN_NM {
                return false;
            }
            let gap = [a, b]
                .iter()
                .flat_map(|&x| kl_nt.iter().map(move |&y| x.abs_diff(y)))
                .min()
                .unwrap_or(usize::MAX);
            // `<=` against a `usize` constant that is 0 is the same test as `==`,
            // and clippy's `absurd_extreme_comparisons` is a deny-by-default
            // correctness lint, so leaving it fails `cargo clippy` outright.
            //
            // Written as `<=` with the threshold named because the constant is a
            // maximum: the predicate is "within LINKER_MAX_INDEX_GAP of a loop
            // nucleotide". Rewriting as `gap == 0` would state the current value
            // instead of the rule and would silently become wrong if the
            // constant were ever widened, which its docs forbid.
            #[allow(clippy::absurd_extreme_comparisons)]
            {
                gap <= LINKER_MAX_INDEX_GAP
            }
        })
        .collect()
}

/// What [`apply_linker`] did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LinkerReport {
    /// Edges identified as linker steps.
    pub n_steps: usize,
    /// Edges whose rest length was retargeted.
    pub retargeted: usize,
    /// Edges whose stiffness was scaled.
    pub stiffened: usize,
    /// Distinct rest lengths before, in Angstrom rounded to 2 dp, sorted.
    pub rest_before_ang: Vec<f64>,
    /// Distinct rest lengths after.
    pub rest_after_ang: Vec<f64>,
}

/// Retarget and stiffen the linker steps in place.
///
/// Not enabled on the adopted path; see the module docs.
///
/// Must run after model construction: edges are selected by matching on
/// stiffness value, so setting a module constant to a value another
/// population already uses would silently rescale that population too.
///
/// # Classification is by position, not by rest length
///
/// Which of the two stretched steps is which is decided by index position.
/// Classifying on rest length is not idempotent: after one pass the long
/// step's rest is below the threshold that identified it, so a second pass
/// would reclassify it as the short step and collapse its length. Position
/// does not drift this way: the step adjacent to a loop nucleotide is always
/// the long one, by the same geometry that made it long.
pub fn apply_linker(
    model: &mut ElasticModel,
    kissing_loops: &[KissingLoop],
    deposited_rest: bool,
    k_scale: f64,
    long_nm: f64,
    short_nm: f64,
) -> LinkerReport {
    let idx = linker_steps(model, kissing_loops);
    let kl_nt: std::collections::BTreeSet<usize> = kissing_loops
        .iter()
        .flat_map(|kl| kl.pairs.iter().flat_map(|&(a, b)| [a, b]))
        .collect();

    let round2 = |x: f64| (x * 10.0 * 100.0).round() / 100.0;
    let distinct = |v: Vec<f64>| -> Vec<f64> {
        let mut s: Vec<f64> = v;
        s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        s.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        s
    };

    let mut rep = LinkerReport {
        n_steps: idx.len(),
        rest_before_ang: distinct(
            idx.iter()
                .map(|&i| round2(model.stretch.rest_len[i]))
                .collect(),
        ),
        ..Default::default()
    };

    for &i in &idx {
        if deposited_rest {
            let (a, b) = model.stretch.edges[i];
            let touches_loop = kl_nt.contains(&a) || kl_nt.contains(&b);
            model.stretch.rest_len[i] = if touches_loop { long_nm } else { short_nm };
            rep.retargeted += 1;
        }
        if k_scale != 0.0 && (k_scale - 1.0).abs() > f64::EPSILON {
            model.stretch.k_edge[i] *= k_scale;
            rep.stiffened += 1;
        }
    }
    rep.rest_after_ang = distinct(
        idx.iter()
            .map(|&i| round2(model.stretch.rest_len[i]))
            .collect(),
    );
    rep
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Positions;

    /// A model with one loop nucleotide pair, a stretched step touching it, a
    /// stretched step one away, and an ordinary step.
    fn linker_model() -> (ElasticModel, Vec<KissingLoop>) {
        let pos = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [1.3, 0.0, 0.0],
            [2.1, 0.0, 0.0],
            [2.6, 0.0, 0.0],
            [3.1, 0.0, 0.0],
        ]);
        // edges: 0-1 ordinary, 1-2 stretched (touches nothing), 2-3 stretched
        // (touches loop nt 3), 4-5 ordinary
        let edges = vec![(0, 1), (1, 2), (2, 3), (4, 5)];
        let rest = vec![0.509, 0.700, 0.830, 0.509];
        let m =
            ElasticModel::new(pos, edges, &[2631.0], Some(rest), Vec::new(), &[0.0], None).unwrap();
        let mut kl = KissingLoop::from_ranges("k", (3, 3), (5, 5), f64::NAN, 0.5);
        kl.pairs = vec![(3, 5)];
        (m, vec![kl])
    }

    #[test]
    fn only_the_step_touching_a_loop_nucleotide_is_a_linker() {
        let (m, kls) = linker_model();
        let idx = linker_steps(&m, &kls);
        assert_eq!(
            idx,
            vec![2],
            "gap must be 0: edge 1 is stretched but touches no loop nucleotide"
        );
        assert_eq!(LINKER_MAX_INDEX_GAP, 0, "widening this destroys the fix");
    }

    #[test]
    fn a_step_at_ordinary_length_is_not_a_linker_however_close() {
        let (mut m, kls) = linker_model();
        m.stretch.rest_len[2] = 0.509;
        assert!(linker_steps(&m, &kls).is_empty());
    }

    #[test]
    fn applying_the_linker_twice_is_idempotent() {
        // The regression that cost a set of arms. Classifying on rest length made
        // the second pass collapse the long step to the short target; classifying
        // on position cannot.
        let (mut m, kls) = linker_model();
        let r1 = apply_linker(
            &mut m,
            &kls,
            true,
            LINKER_K_SCALE,
            DEPOSITED_LONG_NM,
            DEPOSITED_SHORT_NM,
        );
        assert_eq!(r1.retargeted, 1);
        let after_one = m.stretch.rest_len[2];
        assert!((after_one - DEPOSITED_LONG_NM).abs() < 1e-15);

        let _r2 = apply_linker(
            &mut m,
            &kls,
            true,
            1.0,
            DEPOSITED_LONG_NM,
            DEPOSITED_SHORT_NM,
        );
        assert!(
            (m.stretch.rest_len[2] - DEPOSITED_LONG_NM).abs() < 1e-15,
            "a second pass must not reclassify the long step as the short one: {}",
            m.stretch.rest_len[2]
        );
    }

    #[test]
    fn a_k_scale_of_one_stiffens_nothing() {
        let (mut m, kls) = linker_model();
        let k0 = m.stretch.k_edge[2];
        let r = apply_linker(
            &mut m,
            &kls,
            false,
            1.0,
            DEPOSITED_LONG_NM,
            DEPOSITED_SHORT_NM,
        );
        assert_eq!(r.stiffened, 0);
        assert_eq!(r.retargeted, 0, "deposited_rest=false retargets nothing");
        assert!((m.stretch.k_edge[2] - k0).abs() < 1e-15);
    }
}
