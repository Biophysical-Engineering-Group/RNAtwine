use super::*;
use crate::geom::{dist, Positions};

/// A 70-nt strand: a 12-pair anchor helix (0-11 with 69-58) and three 3-pair hairpins on it,
/// 12-23, 24-39 and 40-57, meeting at one four-way junction with steps 11, 23, 39 and 57.
fn stems() -> Vec<(usize, usize)> {
    let mut s: Vec<(usize, usize)> = (0..12).map(|k| (k, 69 - k)).collect();
    for (a, b) in [(12, 23), (24, 39), (40, 57)] {
        s.extend((0..3).map(|k| (a + k, b - k)));
    }
    s
}

/// Deterministic pseudo-random numbers in [-1, 1).
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 =
            self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
    }
    fn rotation(&mut self) -> Mat3 {
        // A proper rotation from a random unit quaternion.
        let (mut w, mut x, mut y, mut z) = (self.next(), self.next(), self.next(), self.next());
        let n = (w * w + x * x + y * y + z * z).sqrt();
        (w, x, y, z) = (w / n, x / n, y / n, z / n);
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
            [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
            [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
        ]
    }
}

/// Sites where every helix end is the same four-point pose under its own rigid motion, as
/// in an ideally drawn junction, and the rest of each piece is rigidly attached noise.
fn congruent_sites(j: &FourWayJunction) -> Positions {
    let mut rng = Lcg(7);
    let template: [Vec3; 4] =
        [[0.0, 0.0, 0.0], [1.8, 0.1, 0.0], [0.2, 0.3, 0.28], [1.6, -0.2, 0.3]];
    let mut rows = vec![[0.0; 3]; 70];
    for (k, end) in j.ends.iter().enumerate() {
        let r = rng.rotation();
        let t = [4.0 * rng.next(), 4.0 * rng.next(), 4.0 * rng.next()];
        let piece: Vec<usize> = if k == j.anchor {
            (0..70).filter(|i| !j.moves(*i)).collect()
        } else {
            j.bodies[k].clone()
        };
        for &i in &piece {
            let local = match end.iter().position(|&e| e == i) {
                Some(p) => template[p],
                None => [3.0 * rng.next(), 3.0 * rng.next(), 3.0 + 3.0 * rng.next()],
            };
            rows[i] = add(mat_vec(&r, local), t);
        }
    }
    Positions::from_rows(&rows)
}

fn step_lengths(p: &Positions, j: &FourWayJunction) -> [f64; 4] {
    std::array::from_fn(|k| dist(p.row(j.steps_in_order()[k]), p.row(j.steps_in_order()[k] + 1)))
}

impl FourWayJunction {
    /// The steps in strand order around the junction: step k leaves end k.
    fn steps_in_order(&self) -> [usize; 4] {
        std::array::from_fn(|k| self.ends[k][1])
    }
}

#[test]
fn the_finder_returns_the_one_terminal_junction_with_its_pieces() {
    let js = four_way_junctions(70, &stems(), |_| true);
    assert_eq!(js.len(), 1, "{js:?}");
    let j = &js[0];
    assert_eq!(j.steps, [11, 23, 39, 57]);
    assert!(j.terminal);
    assert_eq!(j.ends[j.anchor], [58, 11, 59, 10], "the 24-nt anchor piece is the largest");
    let sizes: Vec<usize> = j.bodies.iter().map(Vec::len).collect();
    let mut moving: Vec<usize> = sizes.into_iter().filter(|&s| s > 0).collect();
    moving.sort_unstable();
    assert_eq!(moving, vec![12, 16, 18]);
    assert!(j.moves(30) && !j.moves(5) && !j.moves(65));
}

#[test]
fn a_strand_break_inside_a_piece_is_respected_and_a_kissing_pair_is_not_a_stem() {
    // A break at 30|31 splits hairpin B's loop but its stem still holds the piece together.
    let js = four_way_junctions(70, &stems(), |i| i != 30);
    assert_eq!(js.len(), 1);
    // A pair between two loops merges two pieces: no pivotable junction is left.
    let mut s = stems();
    s.push((18, 47));
    assert!(four_way_junctions(70, &s, |_| true).is_empty());
}

#[test]
fn a_pivot_rotates_the_junction_step_lengths_one_place_and_moves_pieces_rigidly() {
    let j = four_way_junctions(70, &stems(), |_| true).remove(0);
    for turn in [1i8, -1] {
        let p0 = congruent_sites(&j);
        let mut p = p0.clone();
        let rms = pivot(&mut p, None, &j, turn).expect("pivot");
        assert!(rms < 1e-9, "congruent ends fit exactly: {rms}");
        let (before, after) = (step_lengths(&p0, &j), step_lengths(&p, &j));
        for k in 0..4 {
            let from = (k as i64 - i64::from(turn)).rem_euclid(4) as usize;
            assert!(
                (after[k] - before[from]).abs() < 1e-9,
                "turn {turn}: step {k} {after:?} vs {before:?}"
            );
        }
        for i in (0..70).filter(|&i| !j.moves(i)) {
            assert!(dist(p.row(i), p0.row(i)) < 1e-12, "the anchor does not move");
        }
        for b in j.bodies.iter().filter(|b| !b.is_empty()) {
            for &x in b {
                for &y in b {
                    assert!((p.dist(x, y) - p0.dist(x, y)).abs() < 1e-9, "rigid within a piece");
                }
            }
        }
    }
}

#[test]
fn orientation_vectors_turn_with_their_piece_and_a_bad_turn_is_refused() {
    let j = four_way_junctions(70, &stems(), |_| true).remove(0);
    let mut p = congruent_sites(&j);
    let mut a1 = Positions::from_rows(&vec![[1.0, 0.0, 0.0]; 70]);
    let mut a3 = Positions::from_rows(&vec![[0.0, 0.0, 1.0]; 70]);
    pivot(&mut p, Some((&mut a1, &mut a3)), &j, 1).expect("pivot");
    let b = j.bodies.iter().find(|b| !b.is_empty()).expect("a moving piece");
    let (u, v) = (a1.row(b[0]), a3.row(b[0]));
    assert!((crate::geom::norm(u) - 1.0).abs() < 1e-12 && crate::geom::dot(u, v).abs() < 1e-12);
    assert!(dist(a1.row(0), [1.0, 0.0, 0.0]) < 1e-12, "anchor vectors unchanged");
    assert!(pivot(&mut p, None, &j, 2).is_err());
}

#[test]
fn apply_refuses_steps_that_are_not_a_junction() {
    let js = four_way_junctions(70, &stems(), |_| true);
    let mut p = congruent_sites(&js[0]);
    let (mut a1, mut a3) = (p.clone(), p.clone());
    let bad = JunctionPivot { steps: [1, 2, 3, 4], turn: 1 };
    let e = apply(&mut p, &mut a1, &mut a3, &js, &[bad]).expect_err("not a junction").to_string();
    assert!(e.contains("not a four-way junction"), "{e}");
    let good = JunctionPivot { steps: [11, 23, 39, 57], turn: 1 };
    let notes = apply(&mut p, &mut a1, &mut a3, &js, &[good]).expect("applies");
    assert_eq!(notes.len(), 1);
}

fn kl(key: &str, fwd: (usize, usize), rev: (usize, usize)) -> crate::io::pyfurnace_pk::KissingLoop {
    let n = fwd.1 - fwd.0 + 1;
    crate::io::pyfurnace_pk::KissingLoop {
        key: key.into(),
        pairs: (0..n).map(|k| (fwd.0 + k, rev.1 - k)).collect(),
        energy_kcal: f64::NAN,
        d_e: 1.0,
        fwd_range: fwd,
        rev_range: rev,
    }
}

#[test]
fn a_group_is_split_when_its_nucleotides_move_by_different_motions() {
    let j = four_way_junctions(70, &stems(), |_| true).remove(0);
    // hairpin loops: A 15-20, B 27-36, C 43-54; the anchor holds 0-11 and 58-69
    let (a, b) = (j.piece_of(17), j.piece_of(30));
    assert!(a.is_some() && b.is_some() && a != b && j.piece_of(5).is_none());
    assert!(!j.splits(15..=20), "within one piece");
    assert!(!j.splits([2, 3, 64]), "all with the anchor");
    assert!(j.splits([17, 30]), "two pieces");
    assert!(j.splits([17, 64]), "a piece and the anchor");
    assert!(!j.splits(std::iter::empty()));
}

#[test]
fn only_a_closed_loop_whose_halves_the_pivot_separates_is_reported() {
    let j = four_way_junctions(70, &stems(), |_| true).remove(0);
    // every site at one point: every loop is formed
    let near = Positions::from_rows(&[[0.0; 3]; 70]);
    let across = kl("across", (17, 18), (29, 30)); // hairpin A to hairpin B: split
    let inside = kl("inside", (27, 28), (33, 34)); // within hairpin B: kept
    let anchor = kl("anchor", (2, 3), (8, 9)); // within the anchor: kept
    assert_eq!(closed_loops_split(&j, [&across, &inside, &anchor], &near), vec!["across"]);
    // the same loop open in the drawing (widest pair 5 nm) is not one the pivot opens
    let mut far = near.clone();
    for i in 29..=30 {
        far.set_row(i, [0.0, 5.0, 0.0]);
    }
    assert!(closed_loops_split(&j, [&across], &far).is_empty());
}
