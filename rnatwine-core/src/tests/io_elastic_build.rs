use super::*;
use std::io::Write;

fn tmp(name: &str, body: &str) -> PathBuf {
    let p = std::env::temp_dir().join(format!("rnatwine_test_{name}"));
    let mut f = fs::File::create(&p).unwrap();
    f.write_all(body.as_bytes()).unwrap();
    p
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
    let es = classify_edges_default(&com, &[]);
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
    let es = classify_edges_default(&com, &[(0, 5), (1, 4)]);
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
    let es = classify_edges_default(&com, &[(0, 3), (1, 2)]);
    assert_eq!(es.count(EdgeClass::DiagonalT), 2);
    assert_eq!(es.count(EdgeClass::DiagonalB), 2);
    assert!(es.edges.contains(&(1, 1)), "Python emits this degenerate self-edge");
    assert!(es.edges.contains(&(2, 2)));
}

#[test]
fn skip_pairs_drops_rungs_and_the_touching_diagonals() {
    let com = Positions::from_rows(&[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
    let es =
        classify_edges(&com, &[(0, 3), (1, 2)], true, CROSSOVER_THRESHOLD_OXU, Some(&[(1, 2)]));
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
