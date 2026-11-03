use super::*;
use crate::model::assembly::JoinSite;
use crate::solve::symmetry::rodrigues;

fn join(a: usize, sa: &str, b: usize, sb: &str) -> Join {
    Join { a: JoinSite { copy: a, site: sa.into() }, b: JoinSite { copy: b, site: sb.into() } }
}

/// LZB13's pattern: copy k's loop 1 to copy k+1's, and copy k+1's loop 2 back to copy k's.
fn chain(n: usize, ring: bool) -> AssemblySpec {
    let mut joins = Vec::new();
    let last = if ring { n } else { n - 1 };
    for k in 0..last {
        joins.push(join(k, "1", (k + 1) % n, "1"));
        joins.push(join((k + 1) % n, "2", k, "2"));
    }
    AssemblySpec { copies: n, joins, ..AssemblySpec::default() }
}

#[test]
fn the_join_topology_decides_the_pattern() {
    assert_eq!(repeat_pattern(&chain(23, false)), Pattern::Chain { period: 1 });
    assert_eq!(repeat_pattern(&chain(12, true)), Pattern::Ring { period: 1 });
    assert!(
        matches!(repeat_pattern(&chain(4, false)), Pattern::Other(_)),
        "no longer than its short chain"
    );
    // Alternating join types: a period of two copies.
    let mut joins = Vec::new();
    for k in 0..9 {
        joins.push(if k % 2 == 0 { join(k, "1", k + 1, "1") } else { join(k, "2", k + 1, "2") });
    }
    let alt = AssemblySpec { copies: 10, joins, ..AssemblySpec::default() };
    assert_eq!(repeat_pattern(&alt), Pattern::Chain { period: 2 });
    // A branch: copy 0 joined to copies 1, 2 and 3.
    let star = AssemblySpec {
        copies: 5,
        joins: vec![
            join(0, "1", 1, "1"),
            join(0, "2", 2, "1"),
            join(0, "3", 3, "1"),
            join(3, "2", 4, "1"),
        ],
        ..AssemblySpec::default()
    };
    assert!(matches!(repeat_pattern(&star), Pattern::Other(_)));
}

#[test]
fn the_short_chain_keeps_the_pattern_without_the_wrap() {
    let s = short_chain_spec(&chain(23, false), 1);
    assert_eq!(s.copies, 4);
    assert_eq!(s.joins.len(), 6);
    let r = short_chain_spec(&chain(12, true), 1);
    assert_eq!(r.copies, 4);
    assert_eq!(r.joins.len(), 6, "the ring's wrap join is dropped");
    assert!(r.joins.iter().all(|j| j.a.copy < 4 && j.b.copy < 4));
    // A ring of three is shorter than its short chain, which still has every join.
    let t = short_chain_spec(&chain(3, true), 1);
    assert_eq!((t.copies, t.joins.len()), (4, 6));
    let mut want: Vec<_> = chain(4, false).joins.iter().map(key).collect();
    let mut got: Vec<_> = t.joins.iter().map(key).collect();
    want.sort();
    got.sort();
    assert_eq!(got, want);
}

/// A unit of 5 irregular points and a screw: 36 degrees about a tilted axis, 6 nm along it.
fn screw_case() -> (Vec<Vec3>, Mat3, Vec3) {
    let unit =
        vec![[0.0, 0.0, 0.0], [1.0, 0.3, 0.0], [0.2, 1.1, 0.4], [0.5, 0.2, 0.9], [1.3, 1.0, 0.6]];
    let u = crate::linalg::normalized([0.1, 0.2, 1.0], 1e-12).unwrap();
    let rot = rodrigues(u, 36f64.to_radians());
    let tra = add(crate::linalg::scale(u, 6.0), [3.0, -1.0, 0.0]);
    (unit, rot, tra)
}

fn apply_n(rot: &Mat3, tra: Vec3, p: Vec3, times: usize) -> Vec3 {
    (0..times).fold(p, |q, _| add(mat_vec(rot, q), tra))
}

#[test]
fn a_chain_is_placed_along_the_short_chains_screw() {
    let (unit, rot, tra) = screw_case();
    // A "relaxed" short chain of 4 copies: copy k is the unit moved k times.
    let rows: Vec<Vec3> = (0..4)
        .flat_map(|k| unit.iter().map(move |&p| (k, p)))
        .map(|(k, p)| apply_n(&rot, tra, p, k))
        .collect();
    let b = bent_unit(&Positions::from_rows(&rows), unit.len(), 1);
    assert!((b.turn_deg - 36.0).abs() < 1e-9, "{}", b.turn_deg);
    assert!(
        (b.rise_nm.abs()
            - (6.0
                + crate::geom::dot(
                    [3.0, -1.0, 0.0],
                    crate::linalg::normalized([0.1, 0.2, 1.0], 1e-12).unwrap()
                )))
        .abs()
            < 1e-9,
        "{}",
        b.rise_nm
    );
    let placed = place(&b, 23, false, BeltRadius::Fit).unwrap();
    assert_eq!(placed.len(), 23 * unit.len());
    for k in 0..23 {
        for (m, &p) in unit.iter().enumerate() {
            let want = apply_n(&rot, tra, p, k);
            let got = placed.row(k * unit.len() + m);
            assert!(crate::geom::norm(crate::geom::sub(got, want)) < 1e-9, "copy {k} point {m}");
        }
    }
}

#[test]
fn a_turned_unit_keeps_its_axis_and_rise_and_turns_by_the_offset() {
    let (unit, rot, tra) = screw_case();
    let rows: Vec<Vec3> = (0..4)
        .flat_map(|k| unit.iter().map(move |&p| (k, p)))
        .map(|(k, p)| apply_n(&rot, tra, p, k))
        .collect();
    let b = bent_unit(&Positions::from_rows(&rows), unit.len(), 1);
    let same = b.turned(0.0).unwrap();
    for i in 0..3 {
        assert!((same.tra[i] - b.tra[i]).abs() < 1e-9);
        for j in 0..3 {
            assert!((same.rot[i][j] - b.rot[i][j]).abs() < 1e-12);
        }
    }
    let t = b.turned(-1.5).unwrap();
    assert!((t.turn_deg - 34.5).abs() < 1e-9, "{}", t.turn_deg);
    assert!((t.rise_nm - b.rise_nm).abs() < 1e-9);
    let (_, u0, _, c0) = crate::solve::symmetry::screw_of(&b.rot, b.tra).unwrap();
    let (_, u1, _, c1) = crate::solve::symmetry::screw_of(&t.rot, t.tra).unwrap();
    assert!(crate::geom::norm(crate::geom::sub(u0, u1)) < 1e-9);
    assert!(crate::geom::norm(crate::geom::sub(c0, c1)) < 1e-9);
    // A chain placed from it reads that turn back.
    let placed = place(&t, 12, false, BeltRadius::Fit).unwrap();
    let (m, sd) = interior_turn(&placed, unit.len(), 1).unwrap();
    assert!((m - 34.5).abs() < 1e-6 && sd < 1e-6, "{m} {sd}");
}

#[test]
fn a_ring_closes_on_the_belt_about_the_screw_axis() {
    let (unit, rot, tra) = screw_case();
    let rows: Vec<Vec3> = (0..4)
        .flat_map(|k| unit.iter().map(move |&p| (k, p)))
        .map(|(k, p)| apply_n(&rot, tra, p, k))
        .collect();
    let b = bent_unit(&Positions::from_rows(&rows), unit.len(), 1);
    let placed = place(&b, 8, true, BeltRadius::Fit).unwrap();
    // Every copy is the first one turned k * 45 degrees about one axis, no rise: consecutive
    // copies are one fixed rigid motion apart, and eight of them come back to the start.
    let copy = |k: usize| -> Vec<Vec3> {
        (0..unit.len()).map(|m| placed.row(k * unit.len() + m)).collect()
    };
    let (r1, t1) = crate::linalg::rigid_align(&copy(0), &copy(1));
    assert!((screw_of(&r1, t1).0 - 45.0).abs() < 1e-6, "{:?}", screw_of(&r1, t1));
    assert!(screw_of(&r1, t1).1.abs() < 1e-6, "no rise on a belt");
    for k in 0..8 {
        let next: Vec<Vec3> = copy(k).iter().map(|&p| add(mat_vec(&r1, p), t1)).collect();
        for (a, b) in next.iter().zip(copy((k + 1) % 8)) {
            assert!(crate::geom::norm(crate::geom::sub(*a, b)) < 1e-6, "copy {k}");
        }
    }
}
