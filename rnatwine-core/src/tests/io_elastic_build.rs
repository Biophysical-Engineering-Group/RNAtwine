use super::*;
use std::io::Write;

/// One molecule of the given coordinates — every fixture here is a single strand, and
/// the boundary machinery is inert for one.
fn single(com: &Positions) -> Strands {
    Strands::single(com.len())
}

fn tmp(name: &str, body: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!("rnatwine_test_{name}"));
    let mut f = fs::File::create(&p).unwrap();
    f.write_all(body.as_bytes()).unwrap();
    p
}

/// A `_forces.txt` body holding one `mutual_trap` per given pair, as PyfuRNAce writes
/// it: a single stiffness and `r0` for the whole file, both directions per pair.
fn forces_body(pairs: &[(usize, usize)]) -> String {
    let mut s = String::new();
    for &(i, j) in pairs {
        for (a, b) in [(i, j), (j, i)] {
            s.push_str(&format!(
                "{{\ntype = mutual_trap\nparticle = {a}\nref_particle = {b}\n\
                 stiff = 0.09\nstiff_rate = 0\nr0 = 1.2\nrate = 0\nPBC = 1\n}}\n\n"
            ));
        }
    }
    s
}

#[test]
fn the_dot_bracket_derives_the_same_pairs_a_forces_file_lists() {
    // Round brackets are the nested structure and PK_BRACKETS is deliberately
    // without them, so a design using both must come out whole. Layers here:
    // round, square, and the `A`/`a` letter layer.
    let db = "((..[[..AA..))..]]..aa";
    let expect = vec![(0, 13), (1, 12), (4, 17), (5, 16), (8, 21), (9, 20)];

    let dir = std::env::temp_dir().join("rnatwine_test_derive_pairs");
    fs::create_dir_all(&dir).unwrap();
    let txt = dir.join("d.txt");
    fs::write(&txt, format!("> d\nSequence:\nNNNN\nStructure:\n{db}\n")).unwrap();
    let derived = mutual_traps_from_structure(&txt).unwrap();
    assert_eq!(derived, expect, "derived pairs");

    // And the file the derivation replaces must read back as exactly that set.
    let forces = dir.join("d_forces.txt");
    fs::write(&forces, forces_body(&expect)).unwrap();
    assert_eq!(
        read_mutual_traps(&forces).unwrap(),
        derived,
        "a forces file for these pairs and the dot-bracket must agree"
    );
}

#[test]
fn strand_separators_are_not_particles() {
    // oxDNA numbers particles continuously across strands, so `&` must not consume an
    // index. Keeping it gives the right pair COUNT with every pair after the separator
    // shifted, which is why this is asserted on the pairs and not on their number.
    let dir = std::env::temp_dir().join("rnatwine_test_strand_sep");
    fs::create_dir_all(&dir).unwrap();
    let txt = dir.join("m.txt");
    fs::write(&txt, "> m\nStructure:\n((..&..))\n").unwrap();
    let derived = mutual_traps_from_structure(&txt).unwrap();
    assert_eq!(
        derived,
        vec![(0, 7), (1, 6)],
        "with the separator counted these would read (0, 8) and (1, 7)"
    );
}

#[test]
fn mutual_traps_reads_the_file_when_present_and_derives_when_absent() {
    let dir = std::env::temp_dir().join("rnatwine_test_traps_fallback");
    fs::create_dir_all(&dir).unwrap();
    let db = "(((...)))";
    let pairs = vec![(0, 8), (1, 7), (2, 6)];
    let txt = dir.join("e.txt");
    fs::write(&txt, format!("> e\nStructure:\n{db}\n")).unwrap();
    let forces = dir.join("e_forces.txt");
    let _ = fs::remove_file(&forces);

    // Absent: derived from the sibling `.txt` by the export's naming convention.
    assert_eq!(mutual_traps(&forces).unwrap(), pairs, "derived when absent");

    // Present: read verbatim, so an existing design's result cannot move. The file
    // here deliberately lists the pairs in the OPPOSITE order to prove the reader's
    // own sort is what makes the two interchangeable.
    let mut reversed = pairs.clone();
    reversed.reverse();
    fs::write(&forces, forces_body(&reversed)).unwrap();
    assert_eq!(mutual_traps(&forces).unwrap(), pairs, "read when present");

    // Neither: a named error rather than a silent empty model.
    fs::remove_file(&forces).unwrap();
    fs::remove_file(&txt).unwrap();
    let e = mutual_traps(&forces).unwrap_err().to_string();
    assert!(e.contains("no forces file"), "error should name the cause: {e}");
}

#[test]
fn a_structure_line_is_required_to_derive_pairs() {
    let dir = std::env::temp_dir().join("rnatwine_test_no_structure");
    fs::create_dir_all(&dir).unwrap();
    let txt = dir.join("f.txt");
    fs::write(&txt, "> f\nSequence:\nNNNN\n").unwrap();
    let e = mutual_traps_from_structure(&txt).unwrap_err().to_string();
    assert!(e.contains("no dot-bracket"), "error should name the cause: {e}");
}

#[test]
fn reads_a_minimal_configuration() {
    let p = tmp(
        "cfg.dat",
        "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n\
             0 0 0 1 0 0 0 0 1\n1 0 0 1 0 0 0 0 1\n\n",
    );
    let c = read_configuration(&p).unwrap();
    assert_eq!(c.n(), 2, "a trailing blank line must not become a nucleotide");
    assert_eq!(c.box_size, [1000.0, 1000.0, 1000.0]);
    assert_eq!(c.a3.row(0), [0.0, 0.0, 1.0]);
    assert!((c.pos_nm().row(1)[0] - OXU_TO_NM).abs() < 1e-15);
}

#[test]
fn rejects_a_short_row() {
    let p = tmp("short.dat", "t = 0\nb = 1 1 1\nE = 0 0 0\n0 0 0 1 0 0\n");
    assert!(matches!(read_configuration(&p), Err(Error::Format { .. })));
}

#[test]
fn mutual_traps_dedupe_both_directions() {
    let p = tmp(
        "f.txt",
        "{\ntype = mutual_trap\nparticle = 26\nref_particle = 21\nstiff = 0.09\n}\n\n\
             {\ntype = mutual_trap\nparticle = 21\nref_particle = 26\nstiff = 0.09\n}\n\
             {\ntype = repulsion_plane\nstiff = 1\n}\n",
    );
    assert_eq!(read_mutual_traps(&p).unwrap(), vec![(21, 26)]);
}

#[test]
fn classify_splits_backbone_from_crossover() {
    // Step 0->1 is 1.0 oU (backbone), 1->2 is 1.5 oU (crossover).
    let com = Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0], [2.5, 0.0, 0.0]]);
    let es = classify_edges_default(&com, &[], &single(&com));
    assert_eq!(es.class, vec![EdgeClass::Backbone, EdgeClass::Crossov]);
}

#[test]
fn diagonals_come_in_distinct_t_and_b_sets() {
    // Two stacked pairs: (0,3) and (1,2), exercised via a longer stack:
    // pairs (0,5) / (1,4), where (1,4) has no stacked successor.
    let com = Positions::from_rows(&[
        [0.0; 3],
        [0.4, 0.0, 0.0],
        [0.8, 0.0, 0.0],
        [0.8, 1.0, 0.0],
        [0.4, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]);
    let es = classify_edges_default(&com, &[(0, 5), (1, 4)], &single(&com));
    assert_eq!(es.count(EdgeClass::Rung), 2);
    // The two diagonal sets must stay separate.
    assert_eq!(es.count(EdgeClass::DiagonalT), 1);
    assert_eq!(es.count(EdgeClass::DiagonalB), 1);
    assert!(es.edges.contains(&(0, 4)) && es.edges.contains(&(1, 5)));
}

#[test]
fn vertex_adjacent_pairs_produce_python_s_zero_length_self_diagonals() {
    // Reproduced defect: adjacent pairs emit zero-length diagonals; not fixable without consecutive-index base pairs, so left as-is.
    let com = Positions::from_rows(&[[0.0; 3], [0.4, 0.0, 0.0], [0.4, 1.0, 0.0], [0.0, 1.0, 0.0]]);
    let es = classify_edges_default(&com, &[(0, 3), (1, 2)], &single(&com));
    assert_eq!(es.count(EdgeClass::DiagonalT), 2);
    assert_eq!(es.count(EdgeClass::DiagonalB), 2);
    assert!(es.edges.contains(&(1, 1)), "Python emits this degenerate self-edge");
    assert!(es.edges.contains(&(2, 2)));
}

#[test]
fn skip_pairs_drops_rungs_and_the_touching_diagonals() {
    let com = Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
    let es = classify_edges(
        &com,
        &[(0, 3), (1, 2)],
        true,
        CROSSOVER_THRESHOLD_OXU,
        Some(&[(1, 2)]),
        &single(&com),
    );
    assert_eq!(es.count(EdgeClass::Rung), 1);
    assert_eq!(es.count(EdgeClass::DiagonalT) + es.count(EdgeClass::DiagonalB), 0);
}

#[test]
fn infer_crossover_rest_beats_the_median_on_origami_2() {
    let cx = [1.147, 1.147, 1.402, 1.731];
    let inferred = infer_crossover_rest(&cx, INFER_CROSSOVER_TOL_NM);
    assert!((inferred - 1.147).abs() < 1e-12, "got {inferred}");
    let mut m = cx.to_vec();
    let med = median(&mut m);
    assert!((med - 1.2745).abs() < 1e-12, "median is the wrong answer: {med}");
}

#[test]
fn degenerate_steps_are_flagged() {
    let pos = Positions::from_rows(&[[0.0; 3], [2e-6, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let es = EdgeSet {
        edges: vec![(0, 1), (1, 2)],
        class: vec![EdgeClass::Backbone, EdgeClass::Backbone],
    };
    let d = degenerate_backbone_default(&pos, &es);
    assert_eq!(d.len(), 1);
    assert_eq!((d[0].i, d[0].j), (0, 1));
}

#[test]
fn design_paths_get_the_forces_suffix_right() {
    let p = DesignPaths::from_stem("/x/y/origami_base");
    assert!(p.forces.ends_with("origami_base_forces.txt"));
    assert!(p.txt.ends_with("origami_base.txt"));
}

#[test]
fn the_deposit_crossover_rest_is_the_measured_value_with_its_spread() {
    // 88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL, 7PTK on the centre-of-mass
    // footing: pooled 0.920 nm, sd 0.066 nm, per-deposit means 0.881-0.964 nm.
    let rest = std::hint::black_box(crate::units::CROSSOVER_REST_NM);
    let sd = std::hint::black_box(crate::units::CROSSOVER_REST_SD_NM);
    assert!((rest - 0.920).abs() < 1e-12);
    assert!((sd - 0.066).abs() < 1e-12);
    // The per-deposit means bracket the constant, and the PyfuRNAce built span
    // (1.111 nm) lies well outside the spread: the rest is a departure by design.
    assert!((0.881..=0.964).contains(&rest));
    assert!((1.111 - rest) / sd > 2.5);
    // And it is a different number from the built-span retarget constant.
    assert!(rest < crate::model::build::CROSSOVER_REST_BUILT_NM);
    assert_eq!(CrossoverRestSource::default(), CrossoverRestSource::Deposit);
    for n in CrossoverRestSource::NAMES {
        assert_eq!(CrossoverRestSource::parse(n).unwrap().as_str(), n);
    }
    assert!(CrossoverRestSource::parse("span").is_err());
}

/// Three 4-bp helices in one strand, oxDNA units, axes along z. Helix A (nt 0-7) runs
/// up from z = 0; helix B (nt 8-15) continues straight down from one rise below A's
/// bottom pair, coaxially stacked on it with the strand staying on its own side; helix
/// C (nt 16-23) stands 1.1 oU beside B, so the connecting step 15 -> 16 is 1.1 oU long
/// — under the 1.2 oU span threshold — yet joins two helices whose pair midpoints sit
/// 1.1 oU (0.94 nm) apart. Two unpaired nucleotides follow.
fn three_helices() -> (Positions, Vec<(usize, usize)>) {
    let rise = 0.33 / 0.8518; // A-form rise, oU
    let mut rows: Vec<[f64; 3]> = Vec::new();
    let mut pairs = Vec::new();
    // `dir` is the strand's direction along z; `y_up` the up strand's side.
    let mut helix = |x0: f64, z0: f64, dir: f64, y_up: f64| {
        let base = rows.len();
        for k in 0..4 {
            rows.push([x0, y_up, z0 + dir * k as f64 * rise]);
        }
        for k in 0..4 {
            rows.push([x0, -y_up, z0 + dir * (3 - k) as f64 * rise]);
        }
        for k in 0..4 {
            pairs.push((base + k, base + 7 - k));
        }
    };
    helix(0.0, 0.0, 1.0, -0.5); // A: nt 0-7; nt 7 pairs with 0 at z = 0
    helix(0.0, -rise, -1.0, 0.5); // B: nt 8-15; nt 8 pairs with 15 at z = -rise
    helix(1.1, -rise, 1.0, -0.5); // C: nt 16-23; nt 16 at (1.1, -0.5, -rise)
    rows.push([1.1, 1.5, 0.0]); // nt 24: unpaired
    rows.push([1.1, 2.5, 0.0]); // nt 25: unpaired
    (Positions::from_rows(&rows), pairs)
}

#[test]
fn topology_finds_the_crossover_and_leaves_the_coaxial_seam_alone() {
    let (com, pairs) = three_helices();
    let es = classify_edges_topological(&com, &pairs, false, None, &[], &single(&com));
    // 7 -> 8: A's last pair to B's first. Partners 0 and 15 are not consecutive, but
    // the midpoints are one rise apart on one axis: a coaxial seam, backbone.
    assert_eq!(es.class[7], EdgeClass::Backbone, "coaxial seam is not a crossover");
    // 15 -> 16: B's last pair to C's first, midpoints 1.1 oU apart: the crossover.
    assert_eq!(es.class[15], EdgeClass::Crossov);
    // Intra-helix steps and the steps into the unpaired tail are backbone.
    for k in (0..7).chain(8..15).chain(16..25) {
        assert_eq!(es.class[k], EdgeClass::Backbone, "step {k}");
    }
    assert_eq!(es.count(EdgeClass::Crossov), 1);
    // The span classifier misses it: 1.1 oU is under CROSSOVER_THRESHOLD_OXU, so the
    // legacy path files this crossover under backbone and rests it at its built length.
    let span = classify_edges(&com, &pairs, false, CROSSOVER_THRESHOLD_OXU, None, &single(&com));
    assert_eq!(span.count(EdgeClass::Crossov), 0);
    // Everything but the covalent steps is identical between the two classifiers.
    assert_eq!(es.edges, span.edges);
    assert_eq!(es.class[25..], span.class[25..]);
}

#[test]
fn topology_never_bounds_a_crossover_with_a_kissing_loop_nucleotide() {
    let (com, pairs) = three_helices();
    // Declare helix C's pairs as a kissing loop: 15 -> 16 is then a stem-to-loop
    // weld, not a crossover, whatever the geometry says.
    let kl = [(16, 23), (17, 22), (18, 21), (19, 20)];
    let es = classify_edges_topological(&com, &pairs, false, None, &kl, &single(&com));
    assert_eq!(es.count(EdgeClass::Crossov), 0);
}

/// One helix whose down strand carries a 2-nt bulge (nt 9, 10), kinked at the bulge
/// so the two halves' base-pair midpoints sit 1.0 oU apart: the coaxial test fails
/// there and only the bulge rule keeps the up-strand step 2 -> 3 in the backbone class.
fn bulged_helix() -> (Positions, Vec<(usize, usize)>) {
    let rise = 0.33 / 0.8518;
    let mut rows: Vec<[f64; 3]> = Vec::new();
    // Up strand: nt 0-2 in the lower half, 3-5 in the upper half shifted by 1.0 oU in x.
    for k in 0..6 {
        let x = if k < 3 { 0.0 } else { 1.0 };
        rows.push([x, -0.5, k as f64 * rise]);
    }
    // Down strand: nt 6-8 pair with 5, 4, 3 (upper half); 9, 10 bulge; 11-13 pair with 2, 1, 0.
    for k in 0..3 {
        rows.push([1.0, 0.5, (5 - k) as f64 * rise]);
    }
    rows.push([0.6, 1.2, 2.6 * rise]);
    rows.push([0.4, 1.2, 2.4 * rise]);
    for k in 0..3 {
        rows.push([0.0, 0.5, (2 - k) as f64 * rise]);
    }
    // nt 14, 15: a far-away pair of nucleotides the bulge can kiss.
    rows.push([5.0, 5.0, 0.0]);
    rows.push([5.0, 5.0, rise]);
    let pairs = vec![(0, 13), (1, 12), (2, 11), (3, 8), (4, 7), (5, 6)];
    (Positions::from_rows(&rows), pairs)
}

#[test]
fn topology_reads_a_helix_continuing_over_an_opposite_strand_bulge_as_backbone() {
    let (com, pairs) = bulged_helix();
    let es = classify_edges_topological(&com, &pairs, false, None, &[], &single(&com));
    // 2 -> 3: partners 11 and 8, with 9 and 10 unpaired between them.
    assert_eq!(es.class[2], EdgeClass::Backbone, "opposite-strand bulge");
    assert_eq!(es.count(EdgeClass::Crossov), 0);
    // Pair the bulge nucleotides with the far-away pair and declare that a kissing
    // loop: the bulge rule still holds, because a KL loop counts as unpaired.
    let mut with_kl = pairs.clone();
    with_kl.extend([(9, 15), (10, 14)]);
    let es = classify_edges_topological(
        &com,
        &with_kl,
        false,
        None,
        &[(9, 15), (10, 14)],
        &single(&com),
    );
    assert_eq!(es.class[2], EdgeClass::Backbone, "KL loop on the opposite strand");
    assert_eq!(es.count(EdgeClass::Crossov), 0);
    // Without the KL declaration the same pairs make 9 and 10 paired nucleotides:
    // the bulge rule no longer applies, and the kinked geometry fails the coaxial
    // test, so the step reads as a crossover. This is the case `kl_pairs` exists for.
    let es = classify_edges_topological(&com, &with_kl, false, None, &[], &single(&com));
    assert_eq!(es.class[2], EdgeClass::Crossov);
}

#[test]
fn duplex_rest_source_names_round_trip_and_an_unknown_name_is_refused() {
    for n in DuplexRestSource::NAMES {
        assert_eq!(DuplexRestSource::parse(n).expect("a listed name").as_str(), n);
    }
    assert_eq!(DuplexRestSource::default(), DuplexRestSource::Built);
    // The name a reader might reach for by analogy with the crossover flag: refused, so
    // it cannot silently select the built path.
    let e = DuplexRestSource::parse("deposit").expect_err("not a duplex rest source");
    assert!(e.to_string().contains("duplex_rest_source"), "{e}");
}
