//! Writing a relaxed structure back to an oxDNA `.dat`.
//!
//! Header, box line, and trailing columns are carried through unmodified.
//!
//! `a1`/`a3` are not derivable from backbone positions alone: supply `pos_built` to refit them via a per-nucleotide rotation, otherwise they are copied unchanged.
//!
//! Long-form notes: docs/term_reference.md

use std::fmt::Write as _;
use std::path::Path;

use crate::analysis::report::local_rotations;
use crate::error::{Error, Result};
use crate::geom::{dot, Positions, Vec3};
use crate::linalg::mat_vec;
use crate::units::OXU_TO_NM;

/// Neighbourhood half-width the orientation rotations are fitted over.
pub const ROTATION_WINDOW: usize = 2;

/// Write relaxed coordinates to an oxDNA `.dat`, reusing a template's header.
///
/// `pos_nm` is divided by [`OXU_TO_NM`] on output; errors if `pos_nm`'s particle count doesn't match the template, or the template has fewer than three header lines.
pub fn write_configuration(
    path: impl AsRef<Path>,
    pos_nm: &Positions,
    template_dat: impl AsRef<Path>,
    pos_built: Option<&Positions>,
    pairs: &[(usize, usize)],
) -> Result<()> {
    let out = render_configuration(pos_nm, template_dat.as_ref(), pos_built, pairs)?;
    let path = path.as_ref();
    std::fs::write(path, out).map_err(|e| Error::io(path, e))
}

/// [`write_configuration`]'s output as a `String`, without touching disk.
///
/// Errors as [`write_configuration`].
pub fn render_configuration(
    pos_nm: &Positions,
    template_dat: &Path,
    pos_built: Option<&Positions>,
    pairs: &[(usize, usize)],
) -> Result<String> {
    let text = std::fs::read_to_string(template_dat).map_err(|e| Error::io(template_dat, e))?;
    render_configuration_from_str(pos_nm, &text, pos_built, pairs)
        .map_err(|msg| Error::format(template_dat, msg))
}

/// [`render_configuration`] on template text already in memory.
///
/// Errors describe the mismatch; path-taking wrappers attach the template path.
pub fn render_configuration_from_str(
    pos_nm: &Positions,
    template: &str,
    pos_built: Option<&Positions>,
    pairs: &[(usize, usize)],
) -> std::result::Result<String, String> {
    // `str::lines` additionally strips a trailing `\r`, tolerating CRLF input.
    let lines: Vec<&str> = template.lines().collect();
    if lines.len() < 3 {
        return Err(format!(
            "only {} lines; need at least the 3-line header (t, b, E)",
            lines.len()
        ));
    }
    let header = &lines[..3];
    let body: Vec<&str> = lines[3..].iter().copied().filter(|l| !l.trim().is_empty()).collect();
    if body.len() != pos_nm.len() {
        return Err(format!(
            "template has {} particles, positions have {}",
            body.len(),
            pos_nm.len()
        ));
    }

    let rot = pos_built.map(|pb| local_rotations(pb, pos_nm, pairs, ROTATION_WINDOW));

    let mut out = String::with_capacity(template.len() + 64);
    for line in header {
        out.push_str(line);
        out.push('\n');
    }
    for (i, row) in body.iter().enumerate() {
        let f: Vec<&str> = row.split_whitespace().collect();
        let p = pos_nm.row(i);
        let _ =
            write!(out, "{:.6} {:.6} {:.6}", p[0] / OXU_TO_NM, p[1] / OXU_TO_NM, p[2] / OXU_TO_NM);
        let rest = f.get(3..).unwrap_or(&[]);
        match (&rot, rest.len() >= 6) {
            (Some(r), true) => {
                let parse = |k: usize| -> f64 { rest[k].parse::<f64>().unwrap_or(0.0) };
                let a1 = mat_vec(&r[i], [parse(0), parse(1), parse(2)]);
                let a3 = mat_vec(&r[i], [parse(3), parse(4), parse(5)]);
                let a1 = unit(a1);
                // Re-orthogonalise a3 against a1 since rounding can leave the template's vectors off-perpendicular.
                let d = dot(a3, a1);
                let a3 = unit([a3[0] - d * a1[0], a3[1] - d * a1[1], a3[2] - d * a1[2]]);
                for v in [a1[0], a1[1], a1[2], a3[0], a3[1], a3[2]] {
                    let _ = write!(out, " {v:.12}");
                }
                // Everything past a3 is copied as TEXT so it round-trips exactly.
                for tok in &rest[6..] {
                    out.push(' ');
                    out.push_str(tok);
                }
            }
            _ => {
                for tok in rest {
                    out.push(' ');
                    out.push_str(tok);
                }
            }
        }
        out.push('\n');
    }
    Ok(out)
}

/// Normalise as `v / max(norm(v), 1e-12)`.
fn unit(v: Vec3) -> Vec3 {
    let n = crate::geom::norm(v).max(1e-12);
    [v[0] / n, v[1] / n, v[2] / n]
}

#[cfg(test)]
#[path = "../tests/io_write_config.rs"]
mod tests;
