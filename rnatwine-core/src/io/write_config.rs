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
    let (header, body) = split_template(template)?;
    if body.len() != pos_nm.len() {
        return Err(format!(
            "template has {} particles, positions have {}",
            body.len(),
            pos_nm.len()
        ));
    }

    let rot = pos_built.map(|pb| local_rotations(pb, pos_nm, pairs, ROTATION_WINDOW));

    let mut out = String::with_capacity(template.len() + 64);
    push_header(&mut out, &header);
    for (i, row) in body.iter().enumerate() {
        let f: Vec<&str> = row.split_whitespace().collect();
        let rest = f.get(3..).unwrap_or(&[]);
        match (&rot, rest.len() >= 6) {
            (Some(r), true) => {
                let parse = |k: usize| -> f64 { rest[k].parse::<f64>().unwrap_or(0.0) };
                let a1 = mat_vec(&r[i], [parse(0), parse(1), parse(2)]);
                let a3 = mat_vec(&r[i], [parse(3), parse(4), parse(5)]);
                push_row(&mut out, pos_nm.row(i), Some((a1, a3)), &rest[6..]);
            }
            _ => push_row(&mut out, pos_nm.row(i), None, rest),
        }
    }
    Ok(out)
}

/// A relaxed `.dat` of `pos_nm` holding one or more copies of a design laid out copy after
/// copy (a design relaxed alone is one copy). `frame` is one copy as built
/// ([`crate::model::build::RelaxationCase::copy_frame`]); each nucleotide's `a1`/`a3` is its
/// `frame` vector turned by the rotation that best carries its neighbourhood in `frame`
/// onto the same neighbourhood in its own copy, so a copy's placement never enters. `pairs`
/// are over every copy; only those within a copy are read, as neighbours. The header, and
/// each row's columns past `a3`, are the template's, rows repeated for every copy.
///
/// For one copy whose `frame` is the template's own rows, the output is
/// [`render_configuration_from_str`]'s with `pos_built` the frame's positions.
///
/// # Errors
/// When the template's rows are not `frame`'s nucleotides, or `pos_nm` is not a whole
/// number of copies of them.
pub fn render_copies_from_str(
    pos_nm: &Positions,
    template: &str,
    frame: &crate::io::elastic_build::Configuration,
    pairs: &[(usize, usize)],
) -> std::result::Result<String, String> {
    let (header, body) = split_template(template)?;
    let n = frame.com.len();
    if body.len() != n || frame.a1.len() != n || frame.a3.len() != n {
        return Err(format!("template has {} particles, the design as built has {n}", body.len()));
    }
    if n == 0 || !pos_nm.len().is_multiple_of(n) {
        return Err(format!(
            "{} positions are not a whole number of copies of the design's {n} particles",
            pos_nm.len()
        ));
    }
    let copies = pos_nm.len() / n;
    let built = frame.com.scaled(OXU_TO_NM);
    let mut out = String::with_capacity(copies * (template.len() + 64));
    push_header(&mut out, &header);
    for k in 0..copies {
        let lo = k * n;
        let rows: Vec<Vec3> = (lo..lo + n).map(|i| pos_nm.row(i)).collect();
        let relaxed = Positions::from_rows(&rows);
        let own: Vec<(usize, usize)> = pairs
            .iter()
            .filter(|&&(a, b)| (lo..lo + n).contains(&a) && (lo..lo + n).contains(&b))
            .map(|&(a, b)| (a - lo, b - lo))
            .collect();
        let rot = local_rotations(&built, &relaxed, &own, ROTATION_WINDOW);
        for (i, row) in body.iter().enumerate() {
            let f: Vec<&str> = row.split_whitespace().collect();
            let a1 = mat_vec(&rot[i], frame.a1.row(i));
            let a3 = mat_vec(&rot[i], frame.a3.row(i));
            push_row(&mut out, relaxed.row(i), Some((a1, a3)), f.get(9..).unwrap_or(&[]));
        }
    }
    Ok(out)
}

/// A template's three header lines (t, b, E) and its non-blank particle rows.
fn split_template(template: &str) -> std::result::Result<(Vec<&str>, Vec<&str>), String> {
    // `str::lines` additionally strips a trailing `\r`, tolerating CRLF input.
    let lines: Vec<&str> = template.lines().collect();
    if lines.len() < 3 {
        return Err(format!(
            "only {} lines; need at least the 3-line header (t, b, E)",
            lines.len()
        ));
    }
    let body = lines[3..].iter().copied().filter(|l| !l.trim().is_empty()).collect();
    Ok((lines[..3].to_vec(), body))
}

fn push_header(out: &mut String, header: &[&str]) {
    for line in header {
        out.push_str(line);
        out.push('\n');
    }
}

/// One particle row: `p` (nm) in oxDNA units, then `a1`/`a3` when given (made unit and
/// orthogonal), then `tail` as TEXT so the template's later columns round-trip exactly.
fn push_row(out: &mut String, p: Vec3, orient: Option<(Vec3, Vec3)>, tail: &[&str]) {
    let _ = write!(out, "{:.6} {:.6} {:.6}", p[0] / OXU_TO_NM, p[1] / OXU_TO_NM, p[2] / OXU_TO_NM);
    if let Some((a1, a3)) = orient {
        let a1 = unit(a1);
        // Re-orthogonalise a3 against a1 since rounding can leave the template's vectors off-perpendicular.
        let d = dot(a3, a1);
        let a3 = unit([a3[0] - d * a1[0], a3[1] - d * a1[1], a3[2] - d * a1[2]]);
        for v in [a1[0], a1[1], a1[2], a3[0], a3[1], a3[2]] {
            let _ = write!(out, " {v:.12}");
        }
    }
    for tok in tail {
        out.push(' ');
        out.push_str(tok);
    }
    out.push('\n');
}

/// Normalise as `v / max(norm(v), 1e-12)`.
fn unit(v: Vec3) -> Vec3 {
    let n = crate::geom::norm(v).max(1e-12);
    [v[0] / n, v[1] / n, v[2] / n]
}

#[cfg(test)]
#[path = "../tests/io_write_config.rs"]
mod tests;
