use super::*;

fn tube(rows: usize, length: usize, seam: i64) -> Lattice {
    Lattice {
        rows,
        length,
        closed: true,
        seam,
        up_site: "2".into(),
        down_site: "1".into(),
        face: Face::Back,
        inflate: DEFAULT_INFLATE,
        template: Template::Staged,
    }
}

fn flat(joins: &[LatticeJoin]) -> Vec<(usize, String, usize, bool)> {
    joins.iter().map(|j| (j.join.a.copy, j.join.a.site.clone(), j.join.b.copy, j.seam)).collect()
}

fn expect(v: &[(usize, &str, usize, bool)]) -> Vec<(usize, String, usize, bool)> {
    v.iter().map(|&(a, s, b, seam)| (a, s.to_string(), b, seam)).collect()
}

#[test]
fn a_spiral_tube_generates_the_join_list_the_validated_runs_used() {
    // The reference generator the validated tube runs were written with, 4 rows x 3, seam +1.
    let want = expect(&[
        (0, "2", 3, false),
        (1, "2", 4, false),
        (1, "1", 9, true),
        (2, "2", 5, false),
        (2, "1", 10, true),
        (3, "2", 7, false),
        (3, "1", 1, false),
        (4, "2", 8, false),
        (4, "1", 2, false),
        (6, "2", 9, false),
        (6, "1", 3, false),
        (7, "2", 10, false),
        (7, "1", 4, false),
        (8, "2", 11, false),
        (8, "1", 5, false),
        (9, "2", 2, true),
        (9, "1", 7, false),
        (10, "1", 8, false),
    ]);
    assert_eq!(flat(&tube(4, 3, 1).joins()), want);
}

#[test]
fn a_straight_tube_and_a_negative_seam_match_the_reference_generator() {
    let straight = expect(&[
        (0, "2", 3, false),
        (0, "1", 9, true),
        (1, "2", 4, false),
        (1, "1", 10, true),
        (2, "2", 5, false),
        (2, "1", 11, true),
        (3, "2", 7, false),
        (3, "1", 1, false),
        (4, "2", 8, false),
        (4, "1", 2, false),
        (6, "2", 9, false),
        (6, "1", 3, false),
        (7, "2", 10, false),
        (7, "1", 4, false),
        (8, "2", 11, false),
        (8, "1", 5, false),
        (9, "2", 1, true),
        (9, "1", 7, false),
        (10, "2", 2, true),
        (10, "1", 8, false),
    ]);
    assert_eq!(flat(&tube(4, 3, 0).joins()), straight);
    let neg = tube(6, 2, -2).joins();
    assert_eq!(neg.len(), 16);
    assert_eq!(neg.iter().filter(|j| j.seam).count(), 1);
    assert_eq!(flat(&neg).last().cloned(), Some((11, "2".to_string(), 0, true)));
}

#[test]
fn the_validated_tubes_have_the_join_counts_they_ran_with() {
    for (rows, length, seam, joins, seams) in
        [(12, 6, 0, 132, 11), (12, 6, 1, 130, 9), (12, 25, 0, 588, 49)]
    {
        let j = tube(rows, length, seam).joins();
        assert_eq!(
            (j.len(), j.iter().filter(|x| x.seam).count()),
            (joins, seams),
            "{rows}x{length} seam {seam}"
        );
    }
}

#[test]
fn an_open_sheet_is_the_tube_without_its_seam() {
    let t = tube(12, 6, 0);
    let s = Lattice { closed: false, ..t.clone() };
    let interior: Vec<_> = t.joins().into_iter().filter(|j| !j.seam).collect();
    assert_eq!(s.joins(), interior);
    // and the seam offset does not change the interior
    let spiral: Vec<_> = tube(12, 6, 1).joins().into_iter().filter(|j| !j.seam).collect();
    assert_eq!(spiral, interior);
}

#[test]
fn every_site_half_is_used_at_most_once() {
    let spec = crate::model::assembly::AssemblySpec::from_lattice(tube(8, 5, -1)).expect("a tube");
    spec.check().expect("the generated join list passes the assembly checks");
}

#[test]
fn odd_closed_rows_are_refused_with_the_reason() {
    let e = tube(7, 4, 0).check().expect_err("odd rows cannot close");
    assert!(e.to_string().contains("EVEN"), "{e}");
    let sheet = Lattice { closed: false, ..tube(7, 4, 0) };
    sheet.check().expect("an odd-row SHEET is fine");
    let seamed_sheet = Lattice { closed: false, ..tube(6, 4, 1) };
    assert!(seamed_sheet.check().is_err(), "a sheet has no seam");
}

#[test]
fn a_lattice_table_round_trips_and_defaults_face_and_inflation() {
    let t: toml::Table =
        "rows = 12\nlength = 6\nup_site = \"2\"\ndown_site = \"1\"\n".parse().unwrap();
    let l = Lattice::from_toml(&t).expect("minimal table");
    assert_eq!(l, tube(12, 6, 0));
    let back = Lattice::from_toml(&l.to_toml_table()).expect("round trip");
    assert_eq!(back, l);
    let bad: toml::Table =
        "rows = 12\nlength = 6\nup_site = \"2\"\ndown_site = \"1\"\nfase = \"back\"\n"
            .parse()
            .unwrap();
    assert!(Lattice::from_toml(&bad).is_err(), "a misspelled key is refused");
}

#[test]
fn an_assembly_block_may_declare_a_lattice_instead_of_joins() {
    let t: toml::Table =
        "[lattice]\nrows = 4\nlength = 3\nseam = 1\nup_site = \"2\"\ndown_site = \"1\"\n"
            .parse()
            .unwrap();
    let spec = crate::model::assembly::AssemblySpec::from_toml(&t).expect("a lattice block");
    assert_eq!(spec.copies, 12);
    assert_eq!(spec.joins.len(), 18);
    let back =
        crate::model::assembly::AssemblySpec::from_toml(&spec.to_toml_table()).expect("reload");
    assert_eq!(back, spec, "the written block is the lattice, and it reloads to the same joins");
    let both: toml::Table = "copies = 12\n[lattice]\nrows = 4\nlength = 3\nup_site = \"2\"\ndown_site = \"1\"\n\
                             [[join]]\na = { copy = 0, site = \"2\" }\nb = { copy = 3, site = \"2\" }\n"
        .parse()
        .unwrap();
    assert!(
        crate::model::assembly::AssemblySpec::from_toml(&both).is_err(),
        "joins AND a lattice is ambiguous"
    );
    let wrong: toml::Table =
        "copies = 10\n[lattice]\nrows = 4\nlength = 3\nup_site = \"2\"\ndown_site = \"1\"\n"
            .parse()
            .unwrap();
    assert!(crate::model::assembly::AssemblySpec::from_toml(&wrong).is_err(), "copies must agree");
}

/// A toy tile: 6 sites in a flat L-shape, 3 nm across.
fn toy_tile() -> Vec<Vec3> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 2.0, 0.2],
    ]
}

/// Copies seated on an exact lattice (tile step 10 nm along x, row step 4 nm along y), each
/// ALSO rotated a little, as the placement walk leaves them.
fn seated(lat: &Lattice) -> Positions {
    let tile = toy_tile();
    let mut rows = Vec::new();
    for k in 0..lat.copies() {
        let (r, t) = lat.row_col(k);
        let x = 10.0 * (t as f64 + 0.5 * (r % 2) as f64);
        let y = 4.0 * r as f64;
        let a = 0.02 * k as f64;
        let (c, s) = (a.cos(), a.sin());
        for p in &tile {
            rows.push([c * p[0] - s * p[1] + x, s * p[0] + c * p[1] + y, p[2]]);
        }
    }
    Positions::from_rows(&rows)
}

#[test]
fn a_sheet_start_is_pure_translates_of_copy_zero() {
    let lat = Lattice { closed: false, ..tube(4, 3, 0) };
    let st = lattice_start(&lat, &seated(&lat), &lat.joins()).expect("a start");
    let l = toy_tile().len();
    for k in 0..lat.copies() {
        let off = crate::geom::sub(st.pos_nm.row(k * l), st.pos_nm.row(0));
        for i in 1..l {
            let d =
                crate::geom::sub(crate::geom::sub(st.pos_nm.row(k * l + i), st.pos_nm.row(i)), off);
            assert!(crate::geom::norm(d) < 1e-9, "copy {k} is not a translate of copy 0");
        }
    }
}

#[test]
fn a_tube_start_puts_every_tile_on_the_inflated_cylinder_and_keeps_its_shape() {
    for face in [Face::Front, Face::Back] {
        let lat = Lattice { face, ..tube(4, 3, 1) };
        let st = lattice_start(&lat, &seated(&lat), &lat.joins()).expect("a start");
        assert!(
            (st.radius_nm - 1.2 * st.circumference_nm / (2.0 * std::f64::consts::PI)).abs() < 1e-12
        );
        let l = toy_tile().len();
        let tile = toy_tile();
        for k in 0..lat.copies() {
            // the tile centroid sits on the cylinder (axis z through the origin)
            let mut c = [0.0; 3];
            for i in 0..l {
                c = crate::linalg::add(c, st.pos_nm.row(k * l + i));
            }
            let r = (c[0] * c[0] + c[1] * c[1]).sqrt() / l as f64;
            assert!(
                (r - st.radius_nm).abs() < 1e-9,
                "copy {k} centroid at {r} not {}",
                st.radius_nm
            );
            // rigid: every pairwise distance in the tile is kept
            for i in 0..l {
                for j in 0..l {
                    let d0 = crate::geom::norm(crate::geom::sub(tile[i], tile[j]));
                    let d1 = crate::geom::norm(crate::geom::sub(
                        st.pos_nm.row(k * l + i),
                        st.pos_nm.row(k * l + j),
                    ));
                    assert!((d0 - d1).abs() < 1e-9, "copy {k} deformed");
                }
            }
        }
    }
}

#[test]
fn the_lattice_steps_are_read_in_copy_zeros_frame() {
    // The seated copies carry small rotations; read in copy 0's frame the joined-pair steps
    // still come out as the lattice they were seated on, to first order in the rotation.
    let lat = Lattice { closed: false, ..tube(4, 3, 0) };
    let st = lattice_start(&lat, &seated(&lat), &lat.joins()).expect("a start");
    let n = |v: Vec3| crate::geom::norm(v);
    assert!((n(st.a_t) - 10.0).abs() < 0.5, "tile step {}", n(st.a_t));
    assert!((n(st.a_r) - 4.0).abs() < 0.5, "row step {}", n(st.a_r));
}

/// Mean distance of the tile centroids from the start cylinder's axis (z through the origin).
fn centroid_radius(st: &LatticeStart, copies: usize) -> f64 {
    let l = toy_tile().len();
    let mut r = 0.0;
    for k in 0..copies {
        let mut c = [0.0; 3];
        for i in 0..l {
            c = crate::linalg::add(c, st.pos_nm.row(k * l + i));
        }
        r += (c[0] * c[0] + c[1] * c[1]).sqrt() / l as f64;
    }
    r / copies as f64
}

#[test]
fn a_tube_start_clear_as_configured_is_the_configured_start_to_the_bit() {
    let lat = tube(4, 3, 1);
    let want = lattice_start(&lat, &seated(&lat), &lat.joins()).expect("a start");
    let (st, clr) = clear_start(&lat, &seated(&lat), &lat.joins(), |_| 0).expect("a start");
    assert_eq!(st, want);
    assert_eq!(
        (clr.from, clr.kept, clr.tried, clr.overlap_from),
        (DEFAULT_INFLATE, DEFAULT_INFLATE, 1, 0)
    );
    assert!(clr.line(true).is_none(), "nothing to report");
}

#[test]
fn the_start_radius_is_raised_in_steps_until_nothing_overlaps() {
    let lat = tube(4, 3, 1);
    let own = lattice_start(&lat, &seated(&lat), &lat.joins()).expect("a start");
    let own_r = own.circumference_nm / (2.0 * std::f64::consts::PI);
    // a stand-in for the overlap count: copies collide below 1.5 x the lattice's own radius
    let overlap = |p: &Positions| -> usize {
        let st = LatticeStart { pos_nm: p.clone(), ..own.clone() };
        usize::from(centroid_radius(&st, lat.copies()) < 1.5 * own_r - 1e-9)
    };
    let (st, clr) = clear_start(&lat, &seated(&lat), &lat.joins(), overlap).expect("a start");
    assert_eq!((clr.kept, clr.tried, clr.overlap_from, clr.overlap_kept), (1.5, 7, 1, 0));
    let at = lattice_start(&Lattice { inflate: 1.5, ..lat.clone() }, &seated(&lat), &lat.joins());
    assert_eq!(st, at.expect("a start"), "the start at the value kept, built as configured there");
    let line = clr.line(true).expect("reported");
    assert!(line.contains("raised from x1.20") && line.contains("none at x1.50"), "{line}");
    // never clear: the first value with the fewest pairs is kept, up to the ceiling
    let (_, stuck) = clear_start(&lat, &seated(&lat), &lat.joins(), |_| 3).expect("a start");
    assert_eq!((stuck.kept, stuck.overlap_kept), (DEFAULT_INFLATE, 3));
    assert_eq!(stuck.tried, 37, "1.20 to 3.00 in steps of 0.05");
}

#[test]
fn a_sheet_start_is_spread_in_plane_until_nothing_overlaps() {
    let lat = Lattice { closed: false, ..tube(4, 3, 0) };
    let own = lattice_start(&lat, &seated(&lat), &lat.joins()).expect("a start");
    let l = toy_tile().len();
    let gap = |p: &Positions| crate::geom::norm(crate::geom::sub(p.row(l), p.row(0)));
    let g0 = gap(&own.pos_nm);
    let (st, clr) =
        clear_start(&lat, &seated(&lat), &lat.joins(), |p| usize::from(gap(p) < 1.25 * g0 - 1e-9))
            .expect("a start");
    assert_eq!((clr.from, clr.kept), (1.0, 1.25));
    assert!((gap(&st.pos_nm) - 1.25 * g0).abs() < 1e-9);
    assert_eq!(st.spread, 1.25);
    assert!(st.line(&lat).contains("copies spread x1.25"));
    // the tile itself is untouched: copy 0 keeps its coordinates
    for i in 0..l {
        assert_eq!(st.pos_nm.row(i), own.pos_nm.row(i));
    }
}
