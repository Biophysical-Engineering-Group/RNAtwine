use super::*;

fn view() -> Rect {
    Rect::from_min_size(Pos2::ZERO, Vec2::new(400.0, 300.0))
}

/// A slab of structure across the middle of the view, between x = 100 and 300.
fn slab() -> Vec<Pos2> {
    let mut pts = Vec::new();
    for x in (100..=300).step_by(4) {
        for y in (130..=170).step_by(4) {
            pts.push(Pos2::new(x as f32, y as f32));
        }
    }
    pts
}

#[test]
fn the_grid_is_full_within_the_margin_of_a_nucleotide_and_empty_beyond_it() {
    let occ = Occupancy::new(view(), &[Pos2::new(200.0, 150.0)], 9.0);
    assert!(occ.at(Pos2::new(200.0, 150.0)));
    assert!(occ.at(Pos2::new(205.0, 150.0)));
    assert!(!occ.at(Pos2::new(215.0, 150.0)));
    assert!(!occ.at(Pos2::new(-5.0, 150.0)), "outside the view there is no structure");
}

#[test]
fn a_clear_line_is_kept_straight() {
    let occ = Occupancy::new(view(), &slab(), 9.0);
    let (a, b) = (Pos2::new(50.0, 40.0), Pos2::new(350.0, 40.0));
    let (curve, c) = route(a, b, &occ, view());
    assert_eq!(c, 0.0);
    assert!(curve.iter().all(|p| (p.y - 40.0).abs() < 1e-3), "a clear line needs no arc");
}

#[test]
fn a_line_through_the_structure_is_bent_round_it_and_still_joins_the_two_dots() {
    let occ = Occupancy::new(view(), &slab(), 9.0);
    let (a, b) = (Pos2::new(80.0, 150.0), Pos2::new(320.0, 150.0));
    assert!(crossed(&bridge(a, b, 0.0, 1.0), &occ) > 0.5, "the straight line crosses the slab");
    let (curve, c) = route(a, b, &occ, view());
    assert_eq!(c, 0.0, "the slab can be passed above or below");
    assert!(curve[0].distance(a) < 1e-3 && curve[curve.len() - 1].distance(b) < 1e-3);
    assert!(curve.iter().all(|p| view().contains(*p)));
}

#[test]
fn where_no_clear_way_exists_the_arc_that_crosses_least_is_taken() {
    // Structure over the whole view: every way crosses, and the result says how much.
    let mut pts = Vec::new();
    for x in (0..=400).step_by(4) {
        for y in (0..=300).step_by(4) {
            pts.push(Pos2::new(x as f32, y as f32));
        }
    }
    let occ = Occupancy::new(view(), &pts, 9.0);
    let (_, c) = route(Pos2::new(80.0, 150.0), Pos2::new(320.0, 150.0), &occ, view());
    assert!(c > 0.99, "{c}");
}

#[test]
fn a_bubble_is_put_off_the_structure_and_inside_the_view() {
    let occ = Occupancy::new(view(), &slab(), 9.0);
    // A loop half on the slab's top edge: the bubble goes above it, not onto the slab.
    let centre = place(Pos2::new(200.0, 128.0), Vec2::new(80.0, 28.0), &occ, &[], &[], view());
    assert!(centre.y < 128.0, "{centre:?}");
    // In a corner, only the places inside the view are taken.
    let corner = place(Pos2::new(8.0, 8.0), Vec2::new(80.0, 28.0), &occ, &[], &[], view());
    assert!(view().contains_rect(Rect::from_center_size(corner, Vec2::new(80.0, 28.0))));
}

#[test]
fn the_pointer_is_on_the_nearest_handle_within_reach_and_on_none_beyond() {
    let spots = vec![
        ("1".to_string(), Pos2::new(100.0, 100.0)),
        ("2".to_string(), Pos2::new(116.0, 100.0)),
    ];
    assert_eq!(under(&spots, Pos2::new(103.0, 100.0)), Some(0));
    assert_eq!(under(&spots, Pos2::new(112.0, 100.0)), Some(1));
    assert_eq!(under(&spots, Pos2::new(100.0, 100.0 + HIT + 0.5)), None);
    assert_eq!(under(&[], Pos2::new(100.0, 100.0)), None);
}

#[test]
fn where_two_handles_overlap_the_pointer_is_on_the_front_one() {
    // Listed nearest the viewer first: the first covers the second's left edge.
    let spots = vec![
        ("front".to_string(), Pos2::new(100.0, 100.0)),
        ("back".to_string(), Pos2::new(108.0, 100.0)),
    ];
    // Covered by both circles, nearer the back one's centre: the front one is seen there.
    assert_eq!(under(&spots, Pos2::new(105.0, 100.0)), Some(0));
    // On the part of the back one that shows.
    assert_eq!(under(&spots, Pos2::new(114.0, 100.0)), Some(1));
    let swapped: Vec<_> = spots.iter().rev().cloned().collect();
    assert_eq!(under(&swapped, Pos2::new(105.0, 100.0)), Some(0));
    assert_eq!(swapped[0].0, "back");
}

#[test]
fn a_handle_is_crowded_by_another_loops_handle_and_not_by_its_own_other_half() {
    let at = |x: f32| Pos2::new(x, 100.0);
    let spots = vec![
        ("1".to_string(), at(100.0)),
        ("1".to_string(), at(100.0 + CROWD - 1.0)),
        ("2".to_string(), at(300.0)),
        ("3".to_string(), at(300.0 + CROWD - 1.0)),
        ("4".to_string(), at(300.0 + 2.0 * CROWD + 5.0)),
    ];
    assert!(!crowded(&spots, 0) && !crowded(&spots, 1), "the two halves of one loop");
    assert!(crowded(&spots, 2) && crowded(&spots, 3), "two loops closer than a handle is wide");
    assert!(!crowded(&spots, 4));
}

#[test]
fn few_loops_are_all_marked_and_many_only_where_there_is_a_reason() {
    let plain = Need::default();
    let join = Need { joins: true, ..plain };
    // A tile of twelve: every loop, whatever its role.
    let mut tile = vec![plain; 11];
    tile.push(join);
    assert!(marked(&tile).iter().all(|m| *m));
    assert!(marked(&[plain; MANY]).iter().all(|m| *m), "up to the limit, all");
    assert!(marked(&[]).is_empty());

    // An origami of hundreds: the loops with a reason, and no others.
    let mut big = vec![plain; 277];
    big[3] = Need { undecided: true, ..plain };
    big[40] = join;
    big[100] = Need { edited: true, ..plain };
    big[200] = Need { unformed: true, ..plain };
    big[276] = Need { pinned: true, ..plain };
    let m = marked(&big);
    let on: Vec<usize> = (0..big.len()).filter(|&k| m[k]).collect();
    assert_eq!(on, [3, 40, 100, 200, 276]);
    // One over the limit is already many.
    assert!(marked(&[plain; MANY + 1]).iter().all(|m| !*m));
}
