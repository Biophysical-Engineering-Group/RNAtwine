//! The export of a kissing loop declared on the A-form family (`kl_family = "KEY:aform"`): no
//! deposit unit describes it, so its `2n` nucleotides are laid as one A-form stack fitted to
//! their relaxed sites, as a stem is.
//!
//! The library KL unit, the KL120 unit and the hih unit leave such a loop out ([`aform_keys`]),
//! so no deposit's atoms are written for it. An open loop is left to the later passes.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::BTreeSet;

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::duplex_join::AFORM_SOURCE;

use crate::error::Result;
use crate::kl::{kl_worst_gap, KlPlacement, KL_FORMED_GAP_MAX_ANG};
use crate::place::Placed;

/// The unit word a placement reports.
pub const UNIT: &str = "aform";

/// Whether loop `key` is scored on the A-form family.
#[must_use]
pub fn is_aform(case: &RelaxationCase, key: &str) -> bool {
    case.kl_motif.as_ref().and_then(|m| m.loops.get(key)).is_some_and(|r| r.source == AFORM_SOURCE)
}

/// Keys of the loops on the A-form family, which no deposit unit claims.
#[must_use]
pub fn aform_keys(case: &RelaxationCase) -> BTreeSet<String> {
    case.kissing_loops
        .iter()
        .filter(|kl| is_aform(case, &kl.key))
        .map(|kl| kl.key.clone())
        .collect()
}

/// Each formed A-form loop's residues, laid by `fit` (the stem fit) on the loop's pairs, and one
/// report per loop. A loop whose worst rung is wider than [`KL_FORMED_GAP_MAX_ANG`] places nothing.
///
/// # Errors
/// As `fit`.
pub fn place_aform_units(
    case: &RelaxationCase,
    pos_ang: &[Vec3],
    fit: impl Fn(&[(usize, usize)]) -> Result<Placed>,
) -> Result<(Placed, Vec<KlPlacement>)> {
    let mut out = Placed::new();
    let mut rep = Vec::new();
    for kl in case.kissing_loops.iter().filter(|kl| is_aform(case, &kl.key)) {
        let mut p = KlPlacement {
            key: kl.key.clone(),
            unit: UNIT,
            note: None,
            skipped_gap_ang: None,
            iface_rmsd: None,
            outer_dev_mean: None,
            worst_dev: None,
            n_nt: 0,
        };
        let gap = kl_worst_gap(case, &kl.key, pos_ang);
        if gap > KL_FORMED_GAP_MAX_ANG {
            p.skipped_gap_ang = Some(gap);
            rep.push(p);
            continue;
        }
        let got = fit(&kl.pairs)?;
        p.n_nt = got.len();
        out.extend(got);
        rep.push(p);
    }
    Ok((out, rep))
}

#[cfg(test)]
#[path = "tests/aform_unit.rs"]
mod tests;
