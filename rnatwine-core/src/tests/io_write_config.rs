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
        let _ = writeln!(
            tmpl,
            "{} {} {} 1.0 0.0 0.0 0.0 0.0 1.0",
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

/// Eight nucleotides on a twisted ladder, rows with non-trivial `a1`/`a3` and six trailing
/// columns, and the configuration read from them.
fn ladder() -> (String, crate::io::elastic_build::Configuration, Vec<(usize, usize)>) {
    let mut t = String::from("t = 5\nb = 90.0 90.0 90.0\nE = 1 2 3\n");
    let (mut com, mut a1, mut a3) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..8usize {
        let (side, k) = (if i < 4 { 1.0 } else { -1.0 }, (if i < 4 { i } else { 7 - i }) as f64);
        let th = 0.6 * k;
        let c = [side * 0.8 * th.cos(), side * 0.8 * th.sin(), 0.4 * k];
        let u = [-side * th.cos(), -side * th.sin(), 0.05];
        let n = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let u = [u[0] / n, u[1] / n, u[2] / n];
        let w = [0.0, 0.0, side];
        t.push_str(&format!(
            "{} {} {} {} {} {} {} {} {} 0.1 -0.2 0.3 0 0 0\n",
            c[0], c[1], c[2], u[0], u[1], u[2], w[0], w[1], w[2]
        ));
        com.push(c);
        a1.push(u);
        a3.push(w);
    }
    let frame = crate::io::elastic_build::Configuration {
        com: Positions::from_rows(&com),
        a1: Positions::from_rows(&a1),
        a3: Positions::from_rows(&a3),
        box_size: [90.0; 3],
        time: 5.0,
    };
    (t, frame, vec![(0, 7), (1, 6), (2, 5), (3, 4)])
}

/// The ladder's built positions, nm, each moved a little (a relaxed copy).
fn relaxed_copy(frame: &crate::io::elastic_build::Configuration) -> Vec<[f64; 3]> {
    (0..frame.com.len())
        .map(|i| {
            let p = frame.com.row(i);
            let d = 0.02 * (i as f64 * 1.7).sin();
            [(p[0] + d) * OXU_TO_NM, (p[1] - 0.5 * d) * OXU_TO_NM, (p[2] + 0.3 * d) * OXU_TO_NM]
        })
        .collect()
}

#[test]
fn one_copy_writes_what_the_tile_writer_writes() {
    let (t, frame, pairs) = ladder();
    let p = Positions::from_rows(&relaxed_copy(&frame));
    let built = frame.com.scaled(OXU_TO_NM);
    let tile = render_configuration_from_str(&p, &t, Some(&built), &pairs).unwrap();
    assert_eq!(render_copies_from_str(&p, &t, &frame, &pairs).unwrap(), tile);
}

#[test]
fn every_copy_turns_its_orientations_with_its_own_placement() {
    let (t, frame, pairs) = ladder();
    let one = relaxed_copy(&frame);
    // Copy 1 is copy 0 turned 90 degrees about z and moved: its vectors turn the same way.
    let turn = |v: [f64; 3]| [-v[1], v[0], v[2]];
    let mut rows = one.clone();
    rows.extend(one.iter().map(|&r| {
        let q = turn(r);
        [q[0] + 12.0, q[1] - 3.0, q[2] + 7.0]
    }));
    let mut both = pairs.clone();
    both.extend(pairs.iter().map(|&(a, b)| (a + 8, b + 8)));
    // A pair joining the copies is not read as a neighbour.
    both.push((3, 12));
    let s = render_copies_from_str(&Positions::from_rows(&rows), &t, &frame, &both).unwrap();
    let lines: Vec<&str> = s.lines().collect();
    assert_eq!(lines.len(), 3 + 16);
    assert_eq!(&lines[..3], &["t = 5", "b = 90.0 90.0 90.0", "E = 1 2 3"]);
    let col = |l: &str| -> Vec<f64> { l.split_whitespace().map(|x| x.parse().unwrap()).collect() };
    for i in 0..8 {
        let (a, b) = (col(lines[3 + i]), col(lines[3 + 8 + i]));
        for (v0, v1) in
            [([a[3], a[4], a[5]], [b[3], b[4], b[5]]), ([a[6], a[7], a[8]], [b[6], b[7], b[8]])]
        {
            let w = turn(v0);
            let err = (0..3).map(|c| (w[c] - v1[c]).abs()).fold(0.0, f64::max);
            assert!(err < 1e-9, "nucleotide {i} of copy 1 is off by {err}");
        }
        assert_eq!(
            &lines[3 + 8 + i].split_whitespace().skip(9).collect::<Vec<_>>(),
            &["0.1", "-0.2", "0.3", "0", "0", "0"]
        );
    }
}

#[test]
fn positions_that_are_not_whole_copies_are_refused() {
    let (t, frame, pairs) = ladder();
    let mut rows = relaxed_copy(&frame);
    rows.extend(relaxed_copy(&frame).into_iter().take(5));
    let e = render_copies_from_str(&Positions::from_rows(&rows), &t, &frame, &pairs).unwrap_err();
    assert!(e.contains("whole number of copies"), "{e}");
}
