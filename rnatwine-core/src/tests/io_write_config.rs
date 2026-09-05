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
    assert_eq!(&out[..3], &["t = 0", "b = 1000.0 1000.0 1000.0", "E = 0 0 0"]);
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
        let f: Vec<f64> = line.split_whitespace().map(|t| t.parse::<f64>().unwrap()).collect();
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
        let f: Vec<f64> = line.split_whitespace().map(|v| v.parse().unwrap()).collect();
        let (a1, a3) = ([f[3], f[4], f[5]], [f[6], f[7], f[8]]);
        assert!(dot(a1, a3).abs() < 1e-12, "a3 still off perpendicular: {}", dot(a1, a3));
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
    assert_eq!(&toks[9..], &["0.123456789012345", "-0.5", "0.0", "1e-7", "2e-7", "3e-7"]);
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
