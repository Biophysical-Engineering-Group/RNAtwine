use super::*;
use crate::geom::Positions;
use crate::linalg::matmul;

/// A rigid move, applied as `r @ x + t`.
type Move = (Mat3, Vec3);

fn rot(axis: Vec3, deg: f64) -> Mat3 {
    let n = crate::linalg::normalized(axis, 1e-12).expect("axis");
    let (s, c) = deg.to_radians().sin_cos();
    let k = [[0.0, -n[2], n[1]], [n[2], 0.0, -n[0]], [-n[1], n[0], 0.0]];
    let kk = matmul(&k, &k);
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = f64::from(u8::from(i == j)) + s * k[i][j] + (1.0 - c) * kk[i][j];
        }
    }
    r
}

fn apply(m: &Move, f: &Frame) -> Frame {
    [add(mat_vec(&m.0, f[0]), m.1), mat_vec(&m.0, f[1]), mat_vec(&m.0, f[2])]
}

/// A 9-nt hairpin end: nucleotide 0 and 8 carried, 1-7 a drawn loop. The loop's declared
/// frames sit on a helical arc, the dummies one step beyond either end; `seated` places the
/// carried nucleotides where the dummies say, `drawn` places the loop.
fn hairpin(seated: &Move, drawn: &Move) -> (Configuration, Vec<Frame>, [Frame; 2]) {
    let frame = |k: f64| -> Frame {
        let a = 0.6 * k;
        let p = [1.2 * a.cos(), 1.2 * a.sin(), 0.35 * k];
        let a1 = [-a.cos(), -a.sin(), 0.0];
        let a3 = [0.15 * a.sin(), -0.15 * a.cos(), 1.0];
        [p, a1, a3]
    };
    let local: Vec<Frame> = (1..=7).map(|k| frame(f64::from(k))).collect();
    let dummies = [frame(0.0), frame(8.0)];
    let mut rows: Vec<Frame> = Vec::new();
    rows.push(apply(seated, &dummies[0]));
    rows.extend(local.iter().map(|f| apply(drawn, f)));
    rows.push(apply(seated, &dummies[1]));
    let pick = |k: usize| Positions::from_rows(&rows.iter().map(|f| f[k]).collect::<Vec<_>>());
    let conf =
        Configuration { com: pick(0), a1: pick(1), a3: pick(2), box_size: [100.0; 3], time: 0.0 };
    (conf, local, dummies)
}

fn seat(local: &[Frame], dummies: &[Frame; 2], sites: std::ops::Range<usize>) -> CellSeat {
    let sites: Vec<usize> = sites.collect();
    let frames = sites.iter().map(|&g| local[g - 1]).collect();
    let mut anchors = Vec::new();
    if sites[0] == 1 {
        anchors.push((0, dummies[0]));
    }
    if *sites.last().expect("sites") == 7 {
        anchors.push((8, dummies[1]));
    }
    CellSeat { label: "KissingLoop120:0,0".into(), sites, frames, anchors }
}

fn identity() -> Move {
    ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3])
}

#[test]
fn a_loop_drawn_off_its_carried_stem_is_moved_onto_it_and_keeps_its_shape() {
    // The carried stem sits where the loop's dummies say after one move; the loop was drawn
    // after another, so its 3' end misses. The seat must recover the first move exactly.
    let seated = (rot([0.3, 1.0, 0.2], 40.0), [2.0, -1.0, 0.5]);
    let drawn = (rot([1.0, 0.0, 0.4], -95.0), [0.4, 0.3, -0.2]);
    let (mut conf, local, dummies) = hairpin(&seated, &drawn);
    let notes =
        seat_drawn_cells(&mut conf, &Strands::single(9), &[seat(&local, &dummies, 1..8)], 0.8518);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].contains("Moved rigidly onto them"), "{}", notes[0]);
    for (k, f) in local.iter().enumerate() {
        let want = apply(&seated, f);
        assert!(dist(conf.com.row(k + 1), want[0]) < 1e-9, "site {}", k + 1);
        assert!(dist(conf.a3.row(k + 1), want[2]) < 1e-9);
    }
}

#[test]
fn a_seated_loop_is_left_alone_and_unreported() {
    let m = (rot([0.0, 1.0, 1.0], 25.0), [1.0, 1.0, 1.0]);
    let (mut conf, local, dummies) = hairpin(&m, &m);
    let before = conf.com.clone();
    let notes =
        seat_drawn_cells(&mut conf, &Strands::single(9), &[seat(&local, &dummies, 1..8)], 0.8518);
    assert!(notes.is_empty(), "{notes:?}");
    assert_eq!(conf.com, before);
}

#[test]
fn one_carried_end_does_not_fix_a_pose_so_the_loop_stays_as_drawn() {
    // Turned about an axis away from the kept end's dummy, so that end misses.
    let (mut conf, local, dummies) = hairpin(&identity(), &(rot([0.0, 1.0, 0.0], 60.0), [0.0; 3]));
    let before = conf.com.clone();
    let mut s = seat(&local, &dummies, 1..8);
    s.anchors.truncate(1);
    let notes = seat_drawn_cells(&mut conf, &Strands::single(9), &[s], 0.8518);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].contains("joins only one"), "{}", notes[0]);
    assert_eq!(conf.com, before);
}

#[test]
fn a_cell_not_drawn_as_one_piece_is_refused() {
    let (mut conf, local, dummies) = hairpin(&identity(), &(rot([1.0, 0.0, 0.0], 60.0), [0.0; 3]));
    let p = conf.com.row(4);
    conf.com.set_row(4, add(p, [0.3, 0.0, 0.0]));
    let before = conf.com.clone();
    let notes =
        seat_drawn_cells(&mut conf, &Strands::single(9), &[seat(&local, &dummies, 1..8)], 0.8518);
    assert!(notes.len() == 1 && notes[0].contains("not its declared ones"), "{notes:?}");
    assert_eq!(conf.com, before);
}

#[test]
fn two_drawn_cells_bonded_to_each_other_move_as_one() {
    // A loop drawn as two cells: each joins one carried end, so neither alone fixes a pose,
    // but together they do, and they move by one move.
    let seated = (rot([0.0, 0.0, 1.0], 70.0), [0.5, 0.0, 0.0]);
    let drawn = (rot([0.2, 1.0, 0.0], 50.0), [0.0, 0.6, 0.0]);
    let (mut conf, local, dummies) = hairpin(&seated, &drawn);
    let cells = [seat(&local, &dummies, 1..4), seat(&local, &dummies, 4..8)];
    let notes = seat_drawn_cells(&mut conf, &Strands::single(9), &cells, 0.8518);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].contains(" + "), "one group, both cells named: {}", notes[0]);
    for (k, f) in local.iter().enumerate() {
        assert!(dist(conf.com.row(k + 1), apply(&seated, f)[0]) < 1e-9, "site {}", k + 1);
    }
}
