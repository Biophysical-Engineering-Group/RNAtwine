//! The cage, register and formed-test references of an ideal A-form duplex of a loop's own
//! length: a join on the plain duplex register (a sticky end under `assembly_join_duplex`, an
//! inverted cap) or a kissing loop declared on the A-form family (`kl_family = "KEY:aform"`).
//!
//! Any length is described, so nothing is refused for length, and no stem is welded. Sites are on
//! the center-of-mass footing, from the generator the stems' A-form rests come from.
//!
//! Long-form notes: docs/assembly.md

use crate::error::Result;
use crate::geom::{norm, sub, Positions, Vec3};
use crate::model::build::TemplateEntry;
use crate::model::helixfit::{ideal_duplex, HelixParams};
use crate::model::kl_motif::{centred, loop_template_from, MotifRefs};

/// The scoring source a duplex join carries, as [`MotifRefs::source`] reports it.
pub const SOURCE: &str = "A-form duplex";
/// The scoring source of a kissing loop on the A-form family.
pub const AFORM_SOURCE: &str = "A-form motif";

/// The join's `2 * n_bp` sites, half I (the forward half, 5' to 3') then half J (`J[k]` pairs
/// `I[k]`), nm: [`ideal_duplex`] at the default helix parameters.
///
/// # Errors
/// As [`ideal_duplex`], for `n_bp = 0`.
pub fn sites(n_bp: usize) -> Result<Vec<Vec3>> {
    let (a, b) = ideal_duplex(n_bp, HelixParams::default())?;
    Ok(a.into_iter().chain(b).collect())
}

/// The all-pairs cage over the join's sites, in the library's shared entry order
/// ([`loop_template_from`]), every edge at the default stiffness scale.
///
/// # Errors
/// As [`sites`].
pub fn loop_template(n_bp: usize) -> Result<Vec<TemplateEntry>> {
    let s = sites(n_bp)?;
    Ok(loop_template_from(n_bp, |a, b| norm(sub(s[a], s[b]))))
}

/// The register template, formed-test twist profile and gap target of an `n_bp` duplex join.
///
/// # Errors
/// As [`sites`].
pub fn refs(n_bp: usize) -> Result<MotifRefs> {
    refs_as(n_bp, SOURCE)
}

/// [`refs`] for an `n_bp` kissing loop on the A-form family: the same geometry, scored under
/// [`AFORM_SOURCE`] at the report's default tolerance.
///
/// # Errors
/// As [`sites`].
pub fn aform_refs(n_bp: usize) -> Result<MotifRefs> {
    refs_as(n_bp, AFORM_SOURCE)
}

fn refs_as(n_bp: usize, source: &'static str) -> Result<MotifRefs> {
    let s = sites(n_bp)?;
    let pairs: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
    let twist =
        crate::model::kissing_loop::kl_geometry(&Positions::from_rows(&s), &pairs).twist_deg;
    let rung = (0..n_bp).map(|k| norm(sub(s[k], s[n_bp + k]))).sum::<f64>() / n_bp as f64;
    Ok(MotifRefs {
        source,
        twist_profile_deg: twist,
        rung_nm: rung,
        register_template: centred(&s),
        hairpin: None,
        twist_tol_deg: None,
    })
}

#[cfg(test)]
#[path = "../tests/model_duplex_join.rs"]
mod tests;
