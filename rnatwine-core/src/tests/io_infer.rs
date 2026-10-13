use super::*;

/// Frames for `n` nucleotides where each of `pairs` is drawn paired (sites 1.02 nm apart
/// along antiparallel `a1`, each pair 5 nm from the next) and everything else sits alone.
fn frames(n: usize, pairs: &[(usize, usize)]) -> (Vec<Vec3>, Vec<Vec3>) {
    let mut site = vec![[0.0; 3]; n];
    let mut a1 = vec![[0.0, 0.0, 1.0]; n];
    for (i, s) in site.iter_mut().enumerate() {
        *s = [5.0 * i as f64, 40.0, 0.0];
    }
    for (k, &(i, j)) in pairs.iter().enumerate() {
        site[i] = [5.0 * k as f64, 0.0, 0.0];
        site[j] = [5.0 * k as f64, 1.02, 0.0];
        a1[i] = [0.0, 1.0, 0.0];
        a1[j] = [0.0, -1.0, 0.0];
    }
    (site, a1)
}

fn one_strand(n: usize) -> Vec<bool> {
    vec![true; n - 1]
}

#[test]
fn frames_pair_complementary_bases_and_refuse_a_mismatch_unless_a_base_is_undetermined() {
    let seq: Vec<char> = "GGGAAAACCCA".chars().collect();
    let (site, a1) = frames(11, &[(0, 9), (1, 8), (2, 7), (3, 10)]);
    let got = frame_pairs(&site, &a1, &seq, &one_strand(11));
    assert_eq!(got, [(0, 9), (1, 8), (2, 7)], "A-A drawn paired is not a pair");
    let mut seq_n = seq.clone();
    seq_n[3] = 'N';
    assert!(
        frame_pairs(&site, &a1, &seq_n, &one_strand(11)).contains(&(3, 10)),
        "an N pairs on geometry alone"
    );
}

#[test]
fn a_hairpin_needs_a_loop_but_two_strands_need_none() {
    let seq: Vec<char> = "GAAC".chars().collect();
    let (site, a1) = frames(4, &[(0, 3)]);
    assert!(
        frame_pairs(&site, &a1, &seq, &one_strand(4)).is_empty(),
        "two nucleotides cannot close a hairpin"
    );
    assert_eq!(
        frame_pairs(&site, &a1, &seq, &[true, false, true]),
        [(0, 3)],
        "across a strand break it pairs"
    );
}

#[test]
fn helices_do_not_run_across_a_strand_break() {
    let pairs = [(0, 11), (1, 10), (2, 9), (3, 8)];
    assert_eq!(helices(&pairs, &one_strand(12)).len(), 1);
    let mut linked = one_strand(12);
    linked[1] = false; // break between 1 and 2
    let hs = helices(&pairs, &linked);
    assert_eq!(hs.iter().map(Vec::len).collect::<Vec<_>>(), [2, 2]);
}

#[test]
fn a_crossing_helix_is_released_and_a_close_call_is_listed() {
    // Stem 0-4 / 15-19 (5 bp) and hairpin 6-8 / 12-14 (3 bp) nest; 9-10 / 22-23 crosses both.
    let mut pairs: Vec<(usize, usize)> = (0..5).map(|k| (k, 19 - k)).collect();
    pairs.extend((0..3).map(|k| (6 + k, 14 - k)));
    pairs.extend([(9, 23), (10, 22)]);
    let s = split(&pairs, &one_strand(24), 6..=7);
    assert_eq!(s.stems.len(), 8);
    assert_eq!(s.crossing, vec![vec![(9, 23), (10, 22)]]);
    assert!(s.ambiguous.is_empty(), "2 bp against 5 bp is not close");
    // Crossing a 3-bp stem with a 3-bp helix: either could be the stem.
    let tie: Vec<(usize, usize)> =
        (0..3).map(|k| (k, 10 - k)).chain((0..3).map(|k| (5 + k, 15 - k))).collect();
    let t = split(&tie, &one_strand(16), 6..=7);
    assert_eq!((t.stems.len(), t.crossing.len(), t.ambiguous.len()), (3, 1, 1));
}

#[test]
fn a_loop_is_found_by_sequence_in_the_right_register() {
    // Two hairpins whose loops carry GAGGUA and UACCUC; the stems are GC-rich and paired.
    let seq: Vec<char> = "GCGCAGAGGUAAGCGCGGCGAUACCUCACGCC".chars().collect();
    let n = seq.len();
    let stems: Vec<(usize, usize)> =
        (0..4).map(|k| (k, 15 - k)).chain((0..4).map(|k| (16 + k, 31 - k))).collect();
    let got = loops(&seq, &stems, &[], &one_strand(n), &[], 6, 7);
    assert_eq!(got.len(), 1);
    assert_eq!((got[0].fwd, got[0].rev, got[0].source), ((5, 10), (21, 26), LoopSource::Sequence));
    // A drawn helix in the wrong register does not override the sequence.
    let wrong = vec![(6..10).map(|k| (k, 30 - k)).collect::<Vec<_>>()];
    assert_eq!(loops(&seq, &stems, &wrong, &one_strand(n), &[], 6, 7), got);
}

#[test]
fn a_loop_with_undetermined_bases_comes_from_its_drawn_helix() {
    let seq: Vec<char> = "NNNNNNNNNNNNNNNNNNNN".chars().collect();
    let drawn = vec![(0..5).map(|k| (2 + k, 17 - k)).collect::<Vec<_>>()];
    let got = loops(&seq, &[], &drawn, &one_strand(20), &[], 6, 7);
    assert_eq!((got[0].fwd, got[0].rev, got[0].source), ((2, 6), (13, 17), LoopSource::Frames));
    let short = vec![(0..3).map(|k| (2 + k, 17 - k)).collect::<Vec<_>>()];
    assert!(
        loops(&seq, &[], &short, &one_strand(20), &[], 6, 7).is_empty(),
        "three drawn pairs are not a loop"
    );
}

#[test]
fn the_dot_bracket_levels_crossing_loops_and_marks_strand_breaks() {
    let stems = [(0, 9)];
    let l1 = InferredLoop { fwd: (1, 2), rev: (5, 6), source: LoopSource::Sequence };
    let l2 = InferredLoop { fwd: (3, 4), rev: (7, 8), source: LoopSource::Sequence };
    let mut linked = one_strand(12);
    linked[9] = false;
    assert_eq!(dot_bracket(12, &stems, &[l1, l2], &linked), "([[{{]]}})&..");
}

#[test]
fn reserved_sites_are_never_paired() {
    let seq: Vec<char> = "GCGCAGAGGUAAGCGCGGCGAUACCUCACGCC".chars().collect();
    let stems: Vec<(usize, usize)> =
        (0..4).map(|k| (k, 15 - k)).chain((0..4).map(|k| (16 + k, 31 - k))).collect();
    let site: Vec<usize> = (21..=26).collect();
    assert!(
        loops(&seq, &stems, &[], &one_strand(32), &site, 6, 7).is_empty(),
        "a named site pairs with nothing on the tile"
    );
}

#[test]
fn a_hairpin_stem_crossing_a_kept_helix_of_loop_length_is_listed() {
    // A 5-bp hairpin (0-4 / 13-17) whose loop carries one half of a 7-bp helix (7-13 / 20-26):
    // the 7-bp helix is kept, the hairpin released, and the choice listed.
    let mut pairs: Vec<(usize, usize)> = (0..5).map(|k| (k, 17 - k)).collect();
    pairs.extend((0..7).map(|k| (6 + k, 26 - k)));
    let s = split(&pairs, &one_strand(27), 6..=7);
    assert_eq!(s.crossing, vec![(0..5).map(|k| (k, 17 - k)).collect::<Vec<_>>()]);
    assert_eq!(s.ambiguous, [(0, 17)]);
    // Not a hairpin: a second stem inside the released helix, so the kept one is just a stem.
    pairs.extend((0..3).map(|k| (27 + k, 40 - k)));
    let mut far: Vec<(usize, usize)> = (0..5).map(|k| (k, 60 - k)).collect();
    far.extend((0..7).map(|k| (30 + k, 70 - k)));
    far.extend((0..4).map(|k| (10 + k, 25 - k)));
    let t = split(&far, &one_strand(71), 6..=7);
    assert_eq!(t.crossing.len(), 1);
    assert!(t.ambiguous.is_empty(), "{:?}", t.ambiguous);
}

#[test]
fn a_chance_complement_never_takes_a_half_the_drawing_pairs_elsewhere() {
    // Halves 10-15 and 40-45 are drawn paired (bases unknown to the drawing: N). A chance
    // Watson-Crick run pairs 10-15 with 60-65 instead; the drawing wins, and 60-65 stays free.
    let mut seq = vec!['N'; 70];
    for (k, c) in "GAGGUA".chars().enumerate() {
        seq[10 + k] = c;
    }
    for (k, c) in "UACCUC".chars().enumerate() {
        seq[60 + k] = c;
    }
    let drawn = vec![(0..6).map(|k| (10 + k, 45 - k)).collect::<Vec<_>>()];
    let got = loops(&seq, &[], &drawn, &one_strand(70), &[], 6, 7);
    assert_eq!(got.len(), 1);
    assert_eq!((got[0].fwd, got[0].rev, got[0].source), ((10, 15), (40, 45), LoopSource::Frames));
}

#[test]
fn a_stamped_loop_sequence_names_no_partner() {
    // Two hairpin loops carry GAUGGUU and two carry AACCAUC, none drawn paired: each half
    // could take either copy, so no loop is made and the four runs are listed as ambiguous.
    let mut seq = vec!['N'; 80];
    for at in [5, 45] {
        for (k, c) in "GAUGGUU".chars().enumerate() {
            seq[at + k] = c;
        }
    }
    for at in [25, 65] {
        for (k, c) in "AACCAUC".chars().enumerate() {
            seq[at + k] = c;
        }
    }
    let s = loop_search(&seq, &[], &[], &one_strand(80), &[], 6, 7);
    assert!(s.loops.is_empty(), "{:?}", s.loops);
    assert_eq!(s.ambiguous.len(), 4);
    // One copy each: the complement is unique, and the loop is made.
    let mut one = seq.clone();
    one[45..52].fill('N');
    one[65..72].fill('N');
    let t = loop_search(&one, &[], &[], &one_strand(80), &[], 6, 7);
    assert_eq!((t.loops.len(), t.ambiguous.len()), (1, 0));
}

#[test]
fn settle_by_drawing_takes_the_one_rival_drawn_closed_and_drops_the_rest() {
    // One 5' half pairs by sequence with two 3' halves (a stamped loop); a third run shares
    // nucleotides with the far partner. Two runs are drawn closed and do not touch each other.
    let far = ((260, 265), (371, 376));
    let near = ((260, 265), (504, 509));
    let other = ((372, 377), (416, 421));
    let drawn = |h: Halves| if h == far { 18.0 } else { 0.6 };
    let (loops, left) = settle_by_drawing(&[far, near, other], drawn);
    let got: Vec<Halves> = loops.iter().map(|l| (l.fwd, l.rev)).collect();
    assert_eq!(got, vec![near, other]);
    assert!(loops.iter().all(|l| l.source == LoopSource::Drawn));
    assert!(left.is_empty(), "the far partner is dropped with its rivals taken: {left:?}");
}

#[test]
fn settle_by_drawing_refuses_when_geometry_does_not_decide() {
    let a = ((10, 15), (40, 45));
    let b = ((10, 15), (70, 75));
    // Both drawn closed: neither is taken.
    let (loops, left) = settle_by_drawing(&[a, b], |_| 0.6);
    assert!(loops.is_empty());
    assert_eq!(left, vec![a, b]);
    // Neither drawn closed: likewise.
    let (loops, left) = settle_by_drawing(&[a, b], |_| 12.0);
    assert!(loops.is_empty());
    assert_eq!(left, vec![a, b]);
}
