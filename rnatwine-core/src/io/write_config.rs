//! Writing a relaxed structure back to an oxDNA `.dat`.
//!
//! The header, box line, and trailing columns are carried through unmodified.
//!
//! `a1`/`a3` are not derivable from backbone positions alone; if `pos_built` is
//! supplied, [`crate::analysis::report::local_rotations`] fits a per-nucleotide
//! rotation and rotates both vectors, otherwise they are copied unchanged.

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
/// `pos_nm` is in nm and divided by [`OXU_TO_NM`] on output. Supply `pos_built`
/// unless the motion was a pure translation; `pairs` gives each nucleotide's
/// base-pair partner for the rotation fit and is ignored when `pos_built` is
/// `None`. Untouched columns are copied verbatim as text, not reparsed.
///
/// # Errors
///
/// [`Error::Format`] when the template has a different particle count from
/// `pos_nm`, or fewer than three header lines; [`Error::Io`] on a read or
/// write failure.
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

/// [`write_configuration`]'s output as a `String`, without touching the disk.
///
/// # Errors
///
/// As [`write_configuration`].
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
/// # Errors
///
/// A message describing the mismatch, which the path-taking wrappers attach to
/// the template path.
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
    let body: Vec<&str> = lines[3..]
        .iter()
        .copied()
        .filter(|l| !l.trim().is_empty())
        .collect();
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
        let _ = write!(
            out,
            "{:.6} {:.6} {:.6}",
            p[0] / OXU_TO_NM,
            p[1] / OXU_TO_NM,
            p[2] / OXU_TO_NM
        );
        let rest = f.get(3..).unwrap_or(&[]);
        match (&rot, rest.len() >= 6) {
            (Some(r), true) => {
                let parse = |k: usize| -> f64 { rest[k].parse::<f64>().unwrap_or(0.0) };
                let a1 = mat_vec(&r[i], [parse(0), parse(1), parse(2)]);
                let a3 = mat_vec(&r[i], [parse(3), parse(4), parse(5)]);
                let a1 = unit(a1);
                // Re-orthogonalise a3 against a1: rounding in the template's own
                // vectors can leave them off perpendicular, and oxView expects a
                // right-handed frame.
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

/// Normalise with Python's `v / max(norm(v), 1e-12)` floor.
fn unit(v: Vec3) -> Vec3 {
    let n = crate::geom::norm(v).max(1e-12);
    [v[0] / n, v[1] / n, v[2] / n]
}

#[cfg(test)]
mod tests {
    use super::*;

    const TEMPLATE: &str = "t = 0\n\
        b = 1000.0 1000.0 1000.0\n\
        E = 0 0 0\n\
        1.0 2.0 3.0 1.0 0.0 0.0 0.0 0.0 1.0\n\
        1.5 2.0 3.0 1.0 0.0 0.0 0.0 0.0 1.0\n\
        2.0 2.0 3.0 1.0 0.0 0.0 0.0 0.0 1.0\n";

    fn nm(rows: &[[f64; 3]]) -> Positions {
        Positions::from_rows(
            &rows
                .iter()
                .map(|r| [r[0] * OXU_TO_NM, r[1] * OXU_TO_NM, r[2] * OXU_TO_NM])
                .collect::<Vec<_>>(),
        )
    }

    #[test]
    fn the_header_survives_verbatim() {
        let p = nm(&[[1.0, 2.0, 3.0], [1.5, 2.0, 3.0], [2.0, 2.0, 3.0]]);
        let s = render_configuration_from_str(&p, TEMPLATE, None, &[]).unwrap();
        let out: Vec<&str> = s.lines().collect();
        assert_eq!(
            &out[..3],
            &["t = 0", "b = 1000.0 1000.0 1000.0", "E = 0 0 0"]
        );
        assert!(s.ends_with('\n') && !s.ends_with("\n\n"));
    }

    #[test]
    fn without_pos_built_the_orientation_columns_are_copied_unchanged() {
        let p = nm(&[[9.0, 8.0, 7.0], [1.5, 2.0, 3.0], [2.0, 2.0, 3.0]]);
        let s = render_configuration_from_str(&p, TEMPLATE, None, &[]).unwrap();
        let row: Vec<&str> = s.lines().nth(3).unwrap().split_whitespace().collect();
        assert_eq!(&row[..3], &["9.000000", "8.000000", "7.000000"]);
        // Copied as the template's own text, not reformatted through a float.
        assert_eq!(&row[3..], &["1.0", "0.0", "0.0", "0.0", "0.0", "1.0"]);
    }

    #[test]
    fn a_particle_count_mismatch_is_an_error_naming_both_numbers() {
        let p = nm(&[[1.0, 2.0, 3.0]]);
        let e = render_configuration_from_str(&p, TEMPLATE, None, &[]).unwrap_err();
        assert!(e.contains('3') && e.contains('1'), "{e}");
    }

    #[test]
    fn a_rotated_body_gets_rotated_orientation_vectors() {
        // Rotate a straight run of nucleotides 90 deg about z; every a1 must become +y.
        let n = 9;
        let built: Vec<Vec3> = (0..n).map(|k| [k as f64 * 0.5, 0.0, 0.0]).collect();
        let mut tmpl = String::from("t = 0\nb = 100.0 100.0 100.0\nE = 0 0 0\n");
        for b in &built {
            let _ = write!(
                tmpl,
                "{} {} {} 1.0 0.0 0.0 0.0 0.0 1.0\n",
                b[0] / OXU_TO_NM,
                b[1] / OXU_TO_NM,
                b[2] / OXU_TO_NM
            );
        }
        let pb = Positions::from_rows(&built);
        // The fit is underdetermined about the collinear line, but the image of
        // a1 = +x under the rotation is determined.
        let moved: Vec<Vec3> = built.iter().map(|p| [-p[1], p[0], p[2]]).collect();
        let pn = Positions::from_rows(&moved);
        let s = render_configuration_from_str(&pn, &tmpl, Some(&pb), &[]).unwrap();
        for (k, line) in s.lines().skip(3).enumerate() {
            let f: Vec<f64> = line
                .split_whitespace()
                .map(|t| t.parse::<f64>().unwrap())
                .collect();
            let a1 = [f[3], f[4], f[5]];
            assert!(
                (a1[0]).abs() < 1e-9 && (a1[1] - 1.0).abs() < 1e-9,
                "nucleotide {k}: a1 = {a1:?}, expected +y"
            );
            // a1 and a3 must stay unit and orthogonal whatever the fit did.
            let a3 = [f[6], f[7], f[8]];
            assert!((crate::geom::norm(a1) - 1.0).abs() < 1e-12);
            assert!((crate::geom::norm(a3) - 1.0).abs() < 1e-12);
            assert!(dot(a1, a3).abs() < 1e-12, "frame not orthogonal at {k}");
        }
    }

    #[test]
    fn a_non_orthogonal_template_frame_is_re_orthogonalised() {
        // a3 deliberately 10 deg off perpendicular to a1; must be re-projected.
        let t = "t = 0\nb = 1.0 1.0 1.0\nE = 0 0 0\n\
                 0.0 0.0 0.0 1.0 0.0 0.0 0.17364817766693 0.0 0.98480775301221\n\
                 1.0 0.0 0.0 1.0 0.0 0.0 0.17364817766693 0.0 0.98480775301221\n\
                 2.0 0.0 0.0 1.0 0.0 0.0 0.17364817766693 0.0 0.98480775301221\n";
        let built = Positions::from_rows(&[
            [0.0, 0.0, 0.0],
            [OXU_TO_NM, 0.0, 0.0],
            [2.0 * OXU_TO_NM, 0.0, 0.0],
        ]);
        let s = render_configuration_from_str(&built, t, Some(&built), &[]).unwrap();
        for line in s.lines().skip(3) {
            let f: Vec<f64> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let (a1, a3) = ([f[3], f[4], f[5]], [f[6], f[7], f[8]]);
            assert!(
                dot(a1, a3).abs() < 1e-12,
                "a3 still off perpendicular: {}",
                dot(a1, a3)
            );
            assert!((crate::geom::norm(a3) - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn trailing_velocity_columns_round_trip_as_text() {
        // Optional v/L columns must round-trip byte for byte, not through a float.
        let t = "t = 0\nb = 1.0 1.0 1.0\nE = 0 0 0\n\
                 0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0 1.0 0.123456789012345 -0.5 0.0 1e-7 2e-7 3e-7\n";
        let p = Positions::from_rows(&[[0.0, 0.0, 0.0]]);
        let s = render_configuration_from_str(&p, t, Some(&p), &[]).unwrap();
        let toks: Vec<&str> = s.lines().nth(3).unwrap().split_whitespace().collect();
        assert_eq!(
            &toks[9..],
            &["0.123456789012345", "-0.5", "0.0", "1e-7", "2e-7", "3e-7"]
        );
    }

    #[test]
    fn blank_body_lines_are_skipped_as_python_skips_them() {
        let t = "t = 0\nb = 1.0 1.0 1.0\nE = 0 0 0\n\
                 0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0 1.0\n\n   \n\
                 1.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0 1.0\n";
        let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [OXU_TO_NM, 0.0, 0.0]]);
        let s = render_configuration_from_str(&p, t, None, &[]).unwrap();
        assert_eq!(s.lines().count(), 5, "{s}");
    }

    #[test]
    fn positions_are_written_in_oxdna_units() {
        // 0.8518 nm is exactly 1 oU; the file must read 1.000000.
        let p = Positions::from_rows(&[[OXU_TO_NM, 2.0 * OXU_TO_NM, 0.0]]);
        let t = "t = 0\nb = 1.0 1.0 1.0\nE = 0 0 0\n0 0 0 1 0 0 0 0 1\n";
        let s = render_configuration_from_str(&p, t, None, &[]).unwrap();
        let toks: Vec<&str> = s.lines().nth(3).unwrap().split_whitespace().collect();
        assert_eq!(&toks[..3], &["1.000000", "2.000000", "0.000000"]);
    }
}
