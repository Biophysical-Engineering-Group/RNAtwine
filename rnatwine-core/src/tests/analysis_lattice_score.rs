use super::*;
use crate::model::lattice::{Face, Template, DEFAULT_INFLATE};

fn lat(rows: usize, length: usize, closed: bool) -> Lattice {
    Lattice {
        rows,
        length,
        closed,
        seam: 0,
        up_site: "2".into(),
        down_site: "1".into(),
        face: Face::Back,
        inflate: DEFAULT_INFLATE,
        template: Template::Staged,
    }
}

#[test]
fn the_interior_drops_the_row_ends_and_a_sheets_edge_rows() {
    let t = interior(&lat(4, 6, true));
    assert_eq!(t.len(), 4 * 4, "one tile off each end of a 6-long row");
    assert!(t.iter().all(|&k| (1..=4).contains(&(k % 6))));
    assert_eq!(interior(&lat(4, 10, true)).len(), 4 * 6, "two off each end from eight long");
    let s = interior(&lat(6, 6, false));
    assert_eq!(s.len(), 4 * 4, "a sheet also loses its two edge rows");
    assert_eq!(interior(&lat(2, 2, true)).len(), 4, "too small to have an interior: all of it");
}

#[test]
fn a_cylinder_is_recovered_from_points_on_a_tilted_one() {
    let (r, axis) = (9.3, crate::linalg::normalized([0.3, -0.2, 1.0], 1e-12).unwrap());
    let b1 = crate::linalg::normalized(crate::linalg::cross(axis, [1.0, 0.0, 0.0]), 1e-12).unwrap();
    let b2 = crate::linalg::cross(axis, b1);
    let c = [4.0, -2.0, 7.0];
    let mut pts = Vec::new();
    for i in 0..60 {
        let th = i as f64 * 0.37;
        let z = (i % 12) as f64 * 5.0 - 30.0;
        let wob = 0.05 * ((i * 7) % 5) as f64 - 0.1;
        let p = crate::linalg::add(
            c,
            crate::linalg::add(
                crate::linalg::scale(axis, z),
                crate::linalg::add(
                    crate::linalg::scale(b1, (r + wob) * th.cos()),
                    crate::linalg::scale(b2, (r + wob) * th.sin()),
                ),
            ),
        );
        pts.push(p);
    }
    let f = fit_cylinder(&pts).expect("a fit");
    assert!((f.radius_nm - r).abs() < 0.05, "radius {}", f.radius_nm);
    assert!(crate::geom::dot(f.axis, axis).abs() > 0.999, "axis {:?}", f.axis);
    assert!((f.circumference_nm - 2.0 * std::f64::consts::PI * f.radius_nm).abs() < 1e-12);
}

const TILE_SITES: usize = 10;

/// Copies of a 10-site tile (3 nm long, with real width and depth) on a flat lattice, 10 nm
/// apart along rows and 5 nm across.
fn flat_copies(l: &Lattice, jiggle: impl Fn(usize) -> Vec3) -> Positions {
    let tile: Vec<Vec3> = (0..TILE_SITES)
        .map(|i| {
            let x = i as f64 * 0.33;
            [x, 0.4 * (i as f64 * 1.3).sin(), 0.3 * (i as f64 * 0.7).cos()]
        })
        .collect();
    let mut rows = Vec::new();
    for k in 0..l.copies() {
        let (r, t) = l.row_col(k);
        let o = [10.0 * (t as f64 + 0.5 * (r % 2) as f64), 5.0 * r as f64, 0.0];
        let j = jiggle(k);
        for p in &tile {
            rows.push([p[0] + o[0] + j[0], p[1] + o[1] + j[1], p[2] + o[2] + j[2]]);
        }
    }
    Positions::from_rows(&rows)
}

fn kl_rows(l: &Lattice, formed: impl Fn(usize) -> bool) -> Vec<KlDetail> {
    l.joins()
        .iter()
        .enumerate()
        .map(|(i, j)| KlDetail {
            key: format!(
                "{}#{}->{}#{}",
                j.join.a.site, j.join.a.copy, j.join.b.site, j.join.b.copy
            ),
            gap_ang: 3.0,
            twist_error_deg: i as f64,
            formed: formed(i),
            was_closed: false,
            reference: "test",
            gap_target_ang: 0.0,
        })
        .collect()
}

#[test]
fn a_rigid_undistorted_sheet_scores_no_deformation_and_no_contacts() {
    let l = lat(6, 6, false);
    let pos = flat_copies(&l, |_| [0.0; 3]);
    let free = Positions::from_rows(&(0..TILE_SITES).map(|i| pos.row(i)).collect::<Vec<_>>());
    let s = score_lattice(&l, &pos, Some(&free), &kl_rows(&l, |_| true)).expect("a score");
    assert_eq!(s.interior_joins, s.interior_formed);
    assert!(s.interior_joins > 0);
    assert!(s.tile_dev_median_a.unwrap() < 1e-6);
    assert!(s.tile_bend_median_deg.unwrap() < 1e-4);
    assert_eq!((s.unjoined_contacts, s.unjoined_tile_pairs), (0, 0));
    assert!(s.cylinder.is_none(), "a sheet has no cylinder");
}

#[test]
fn two_unjoined_tiles_pushed_together_are_counted_and_joined_ones_are_not() {
    let l = lat(4, 4, false);
    // copy 0 and copy 2 are in the same row, two tiles apart: never joined. Move 2 onto 0.
    let pos = flat_copies(&l, |k| if k == 2 { [-20.0, 0.05, 0.0] } else { [0.0; 3] });
    let s = score_lattice(&l, &pos, None, &kl_rows(&l, |i| i % 2 == 0)).expect("a score");
    assert!(s.unjoined_contacts >= 4, "{}", s.unjoined_contacts);
    assert_eq!(s.unjoined_tile_pairs, 1);
    assert!(s.tile_dev_median_a.is_none());
    // a joined pair brought into contact is not counted
    let j = l.joins()[0].join.clone();
    let (a, b) = (j.a.copy, j.b.copy);
    let pos2 = flat_copies(&l, |k| {
        if k == b {
            let (ra, ta) = l.row_col(a);
            let (rb, tb) = l.row_col(b);
            [
                10.0 * ((ta as f64 + 0.5 * (ra % 2) as f64) - (tb as f64 + 0.5 * (rb % 2) as f64)),
                5.0 * (ra as f64 - rb as f64) + 0.05,
                0.0,
            ]
        } else {
            [0.0; 3]
        }
    });
    let s2 = score_lattice(&l, &pos2, None, &[]).expect("a score");
    assert_eq!(s2.unjoined_tile_pairs, 0, "joined tiles touching is expected");
}
