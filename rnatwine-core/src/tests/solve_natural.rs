use super::*;

/// Base pairs of a dot-bracket string (one strand, `(`/`)` only).
fn db_pairs(db: &str) -> Vec<(usize, usize)> {
    let mut stack = Vec::new();
    let mut out = Vec::new();
    for (i, c) in db.chars().enumerate() {
        match c {
            '(' => stack.push(i),
            ')' => out.push((stack.pop().expect("balanced"), i)),
            _ => {}
        }
    }
    out.sort_unstable();
    out
}

#[test]
fn a_three_way_loop_with_an_unpaired_nucleotide_is_natural_topology() {
    let db = "((.((...)).((...)).))";
    let loops = unpaired_multiloops(db.len(), &db_pairs(db));
    assert_eq!(loops.len(), 1, "{loops:?}");
    assert_eq!(loops[0].closing, vec![(1, 19), (3, 9), (11, 17)]);
    assert_eq!(loops[0].unpaired, vec![2, 10, 18]);
}

#[test]
fn a_perfect_junction_an_internal_loop_and_a_crossing_pair_are_not() {
    // Four stems meeting with no unpaired nucleotide: the RNA-origami crossover.
    let perfect = "((((...))((...))((...))))";
    assert!(unpaired_multiloops(perfect.len(), &db_pairs(perfect)).is_empty());
    // Two stems: an internal loop, not a junction.
    let internal = "((..((...))..))";
    assert!(unpaired_multiloops(internal.len(), &db_pairs(internal)).is_empty());
    // Three stems with unpaired nucleotides, but a pair leaves the loop (a kissing-loop-like
    // crossing pair): not a nested loop.
    let mut pairs = db_pairs("(.((...)).((...)).)");
    let n = 26;
    pairs.push((17, 24));
    assert!(unpaired_multiloops(n, &pairs).is_empty(), "{:?}", unpaired_multiloops(n, &pairs));
}

/// Positions, stacks (segments), base pairs and nucleotide count of a test layout.
type Layout = (Positions, Vec<Vec<(usize, usize)>>, Vec<(usize, usize)>, usize);

/// A three-way junction laid out flat: stem `s` runs out from the origin along `dirs[s]`, its
/// pair nearest the junction first; the unpaired nucleotides sit at the origin.
fn three_way() -> Layout {
    let db = "((((.((((....)))).((((....)))).))))";
    let pairs = db_pairs(db);
    let stems: [Vec<(usize, usize)>; 3] = [
        vec![(3, 31), (2, 32), (1, 33), (0, 34)],
        vec![(5, 16), (6, 15), (7, 14), (8, 13)],
        vec![(18, 29), (19, 28), (20, 27), (21, 26)],
    ];
    let dirs = [[0.0, -1.0, 0.0], [0.87, 0.5, 0.0], [-0.87, 0.5, 0.0]];
    let mut rows = vec![[0.0, 0.0, 0.1]; db.len()];
    for (s, stem) in stems.iter().enumerate() {
        let d = dirs[s];
        let perp = [-d[1], d[0], 0.0];
        for (k, &(i, j)) in stem.iter().enumerate() {
            let r = 1.0 + 0.3 * k as f64;
            let c = [d[0] * r, d[1] * r, 0.03 * k as f64];
            rows[i] = [c[0] + 0.5 * perp[0], c[1] + 0.5 * perp[1], c[2]];
            rows[j] = [c[0] - 0.5 * perp[0], c[1] - 0.5 * perp[1], c[2]];
        }
    }
    // Hairpin loops: anywhere off the junction.
    for i in [9, 10, 11, 12, 22, 23, 24, 25] {
        rows[i] = [3.0 + i as f64, 3.0, 0.0];
    }
    (Positions::from_rows(&rows), stems.to_vec(), pairs, db.len())
}

fn junction(a: usize, b: usize, kind: JunctionKind) -> Junction {
    Junction {
        body_a: a,
        body_b: b,
        kind,
        axis_a: [0.0, 0.0, 1.0],
        axis_b: [0.0, 0.0, 1.0],
        rest_angle: 1.0,
        k_theta: 0.0,
        n_linker: 0,
        built_angle: 1.0,
        seq_gap: 1,
        end_sep_nm: 1.0,
    }
}

#[test]
fn crossovers_at_an_unpaired_three_way_loop_are_natural_and_only_those() {
    let (pos, segs, stems, _) = three_way();
    let js = vec![
        junction(0, 1, JunctionKind::Crossover),
        junction(1, 2, JunctionKind::Crossover),
        junction(0, 2, JunctionKind::Coaxial),
    ];
    let nat = natural_junctions(&pos, &segs, &js, &stems, &[], &|_, _| true);
    assert_eq!(nat.loops.len(), 1);
    assert_eq!(nat.crossovers.iter().copied().collect::<Vec<_>>(), vec![(0, 1), (1, 2)]);
    assert_eq!(nat.only(&js).len(), 2);
    let kept = nat.keep(&js);
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].kind, JunctionKind::Coaxial);
    assert!(nat.same_loop((3, 31), (18, 29)));
    assert!(!nat.same_loop((3, 31), (0, 34)), "a stem's distal pair does not close the loop");
}

#[test]
fn without_a_natural_loop_every_crossover_stays_in_the_family() {
    let (pos, segs, stems, _) = three_way();
    let js = vec![junction(0, 1, JunctionKind::Crossover), junction(1, 2, JunctionKind::Crossover)];
    // The two hairpin stems alone: no multi-way loop.
    let two: Vec<(usize, usize)> = stems.iter().copied().filter(|&(i, _)| i >= 5).collect();
    let nat = natural_junctions(&pos, &segs, &js, &two, &[], &|_, _| true);
    assert!(nat.is_empty());
    assert!(nat.loops.is_empty());
    assert_eq!(nat.keep(&js), js);
    assert!(nat.only(&js).is_empty());
}

#[test]
fn a_perfect_three_way_loop_is_not_natural_topology() {
    // Three stems whose closing pairs abut: no unpaired nucleotide.
    let db = "((((....))((....))))";
    assert!(unpaired_multiloops(db.len(), &db_pairs(db)).is_empty());
}

#[test]
fn a_crossover_joined_at_a_kept_nucleotide_is_held_out_of_the_family() {
    // Two stacks of one hairpin with a bulge on the far strand: 2 -> 3 is the step that joins
    // them, read as a crossover where the bulge kinks the helix.
    let segs = vec![vec![(0, 20), (1, 19), (2, 18)], vec![(3, 14), (4, 13), (5, 12)]];
    let pos = Positions::from_rows(&[[0.0; 3]; 21]);
    let stems: Vec<(usize, usize)> = segs.iter().flatten().copied().collect();
    let js = vec![junction(0, 1, JunctionKind::Crossover)];
    let linked = |lo: usize, hi: usize| hi == lo + 1;
    // A bulge is no multi-way loop: with nothing kept the junction stays in the family.
    assert!(natural_junctions(&pos, &segs, &js, &stems, &[], &linked).is_empty());
    // A kept nucleotide at either end of the joining step holds it.
    for k in [2, 3] {
        let nat = natural_junctions(&pos, &segs, &js, &stems, &[k], &linked);
        assert_eq!(nat.held.iter().copied().collect::<Vec<_>>(), vec![(0, 1)], "kept {k}");
        assert_eq!(nat.crossovers, nat.held);
        assert!(nat.loops.is_empty());
        assert!(nat.keep(&js).is_empty());
        assert!(nat.at_kept((2, 18), (3, 14)));
        assert!(!nat.at_kept((0, 20), (5, 12)));
    }
    // Kept nucleotides elsewhere in the stacks, or a step that is not covalent: not held.
    assert!(natural_junctions(&pos, &segs, &js, &stems, &[0, 12, 18], &linked).is_empty());
    assert!(natural_junctions(&pos, &segs, &js, &stems, &[2], &|_, _| false).is_empty());
}
