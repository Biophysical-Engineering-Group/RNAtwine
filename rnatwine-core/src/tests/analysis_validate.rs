use super::*;

use crate::geom::Vec3;
use crate::model::kl_motif::{
    KL_MOTIF_COM_SITES_NM, STEM_I_CLOSING, STEM_I_SECOND, STEM_J_CLOSING, STEM_J_SECOND,
};
use crate::units::COVALENT_STEP_MEDIAN_NM;

/// A duplex fixture: positions, stem pairs, edge classes and edges.
type DuplexFixture = (Positions, Vec<(usize, usize)>, Vec<EdgeClass>, Vec<(usize, usize)>);

/// A straight duplex of `n_bp` pairs at exactly the A-form rung and the median covalent
/// step: strand I is `0..n_bp` along +z, strand J is `n_bp..2*n_bp` beside it, so pair `k`
/// is `(k, 2*n_bp - 1 - k)` and the two strands run antiparallel as a real design does.
///
/// The two strands are separate chains, so there is no step joining index `n_bp - 1` to
/// `n_bp`: a duplex is two strands, and a joining step would be a hairpin turn.
fn duplex(n_bp: usize) -> DuplexFixture {
    let rise = COVALENT_STEP_MEDIAN_NM;
    let mut rows = Vec::new();
    for k in 0..n_bp {
        rows.push([0.0, 0.0, k as f64 * rise]);
    }
    for k in (0..n_bp).rev() {
        rows.push([RUNG_TARGET_NM, 0.0, k as f64 * rise]);
    }
    let pos = Positions::from_rows(&rows);
    let pairs: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, 2 * n_bp - 1 - k)).collect();
    let mut edges = Vec::new();
    let mut class = Vec::new();
    for i in (0..2 * n_bp - 1).filter(|&i| i != n_bp - 1) {
        edges.push((i, i + 1));
        class.push(EdgeClass::Backbone);
    }
    for &(a, b) in &pairs {
        edges.push((a, b));
        class.push(EdgeClass::Rung);
    }
    (pos, edges, class, pairs)
}

fn segments_of(pairs: &[(usize, usize)]) -> Vec<Vec<(usize, usize)>> {
    vec![pairs.to_vec()]
}

#[test]
fn an_exact_a_form_duplex_reports_no_defect_at_all() {
    // The whole point of the rung tolerance: a design that draws every rung at the
    // target must score zero, or the class cannot separate design from exporter.
    let (pos, edges, class, pairs) = duplex(10);
    let v = validate_edges(&pos, &edges, &class, &pairs, &segments_of(&pairs));
    assert_eq!(v.rungs_judged, 10, "every pair should be judged");
    assert_eq!(v.steps_judged, 18, "every chain step of both strands should be judged");
    assert!(v.defects.is_empty(), "clean duplex reported {:?}", v.counts());
}

#[test]
fn a_rung_off_target_by_more_than_the_tolerance_is_a_malformed_rung() {
    let (pos, edges, class, pairs) = duplex(10);
    let mut rows: Vec<Vec3> = pos.rows().collect();
    // Push one strand-J site out along the rung by twice the tolerance.
    let (a, b) = pairs[4];
    rows[b][0] += 2.0 * RUNG_TOL_NM;
    let moved = Positions::from_rows(&rows);
    let v = validate_edges(&moved, &edges, &class, &pairs, &segments_of(&pairs));
    let bad = v.of_class(BuiltDefectClass::MalformedRung);
    assert_eq!(bad.len(), 1, "expected one malformed rung, got {:?}", v.counts());
    assert_eq!((bad[0].i, bad[0].j), (a.min(b), a.max(b)));
    assert!(
        (bad[0].length_nm - (RUNG_TARGET_NM + 2.0 * RUNG_TOL_NM)).abs() < 1e-12,
        "rung length {}",
        bad[0].length_nm
    );
    assert_eq!(bad[0].stack, Some(0), "the rung should be located in its segment");
    assert_eq!(bad[0].stack_bp, 10);
}

#[test]
fn a_rung_off_target_by_less_than_the_tolerance_is_clean() {
    let (pos, edges, class, pairs) = duplex(10);
    let mut rows: Vec<Vec3> = pos.rows().collect();
    let (_, b) = pairs[4];
    rows[b][0] += 0.5 * RUNG_TOL_NM;
    let moved = Positions::from_rows(&rows);
    let v = validate_edges(&moved, &edges, &class, &pairs, &segments_of(&pairs));
    assert_eq!(v.count(BuiltDefectClass::MalformedRung), 0, "{:?}", v.counts());
}

#[test]
fn a_step_below_the_floor_and_one_above_the_reach_land_in_their_own_classes() {
    let (pos, edges, class, pairs) = duplex(12);
    let mut rows: Vec<Vec3> = pos.rows().collect();
    // Step 2->3 compressed to half the floor; step 7->8 stretched past the intra reach.
    rows[3] = [rows[2][0], rows[2][1], rows[2][2] + 0.5 * STEP_FLOOR_NM];
    rows[8] = [rows[7][0], rows[7][1], rows[7][2] + 2.0 * REACH_INTRA_NM];
    let moved = Positions::from_rows(&rows);
    let v = validate_edges(&moved, &edges, &class, &pairs, &segments_of(&pairs));
    let comp = v.of_class(BuiltDefectClass::CompressedStep);
    let long = v.of_class(BuiltDefectClass::UnreachableLinker);
    // Moving one site shifts both of its steps, so assert on the seeded step only.
    assert!(
        comp.iter().any(|d| (d.i, d.j) == (2, 3)),
        "compressed step 2-3 missing from {:?}",
        comp.iter().map(|d| d.key()).collect::<Vec<_>>()
    );
    assert!(
        long.iter().any(|d| (d.i, d.j) == (7, 8)),
        "over-reach step 7-8 missing from {:?}",
        long.iter().map(|d| d.key()).collect::<Vec<_>>()
    );
    let c = v.defects.iter().find(|d| (d.i, d.j) == (2, 3)).unwrap();
    assert_eq!(c.class, BuiltDefectClass::CompressedStep);
    assert!(c.excess_nm < 0.0, "a compressed step's excess is negative, got {}", c.excess_nm);
    assert_eq!(c.limit_nm, STEP_FLOOR_NM);
    let l = v.defects.iter().find(|d| (d.i, d.j) == (7, 8)).unwrap();
    assert_eq!(l.class, BuiltDefectClass::UnreachableLinker);
    assert_eq!(l.limit_nm, REACH_INTRA_NM);
}

#[test]
fn a_crossover_class_step_is_judged_against_the_crossover_reach_not_the_intra_one() {
    // A step drawn between the intra reach and the crossover reach is a defect as
    // backbone and clean as a crossover: the two limits are two populations, and this is
    // the whole difference between them.
    let mid = 0.5 * (REACH_INTRA_NM + REACH_CROSSOVER_NM);
    let pos = Positions::from_rows(&[[0.0, 0.0, 0.0], [0.0, 0.0, mid]]);
    let edges = [(0usize, 1usize)];
    for (class, expect) in [(EdgeClass::Backbone, 1usize), (EdgeClass::Crossov, 0usize)] {
        let v = validate_edges(&pos, &edges, &[class], &[], &[]);
        assert_eq!(
            v.count(BuiltDefectClass::UnreachableLinker),
            expect,
            "{} step of {mid:.4} nm",
            class.as_str()
        );
        assert_eq!(v.steps_judged, 1);
    }
}

#[test]
fn step_topology_reads_off_the_pairing_not_the_length() {
    // Two 2-bp helices, `(0,5),(1,4)` and `(2,7),(3,6)`, plus one unpaired site: the strand
    // runs 0,1 then jumps helix at step 1-2, and step 3-8 leaves the pairing altogether.
    let rows: Vec<Vec3> = (0..9).map(|k| [0.0, 0.0, k as f64 * COVALENT_STEP_MEDIAN_NM]).collect();
    let pos = Positions::from_rows(&rows);
    let pairs = [(0usize, 5usize), (1, 4), (2, 7), (3, 6)];
    let edges: Vec<(usize, usize)> = (0..8).map(|i| (i, i + 1)).collect();
    let class = vec![EdgeClass::Backbone; edges.len()];
    let segs = vec![vec![pairs[0], pairs[1]], vec![pairs[2], pairs[3]]];
    let v = validate_edges(&pos, &edges, &class, &pairs, &segs);
    assert_eq!(v.steps_judged, 8);
    // Steps 1-2 (partners 4, 7), 3-4 (6, 1) and 5-6 (0, 3) change helix; 0-1, 2-3, 4-5 and
    // 6-7 have adjacent partners; 7-8 touches the unpaired site, so it is a linker step.
    assert_eq!(v.steps_interhelix_topology, 3, "three steps change helix");
    assert_eq!(v.steps_crossover_class, 0, "no step here is long enough to class as crossover");
    // Every step is at the median length, so the topology census stands on its own.
    assert!(v.defects.is_empty(), "{:?}", v.counts());
}

#[test]
fn the_derived_limits_match_their_documented_formulae() {
    // These are the numbers docs/physics.md quotes; a change to the units constants must
    // move the documented value with it, not silently drift.
    assert_eq!(REACH_INTRA_NM, crate::units::COVALENT_STEP_UPPER_NM);
    assert_eq!(REACH_INTRA_NM, 0.75);
    assert_eq!(STEP_FLOOR_NM, crate::units::COVALENT_STEP_LOWER_NM);
    assert_eq!(STEP_FLOOR_NM, 0.40);
    assert_eq!(RUNG_TARGET_NM, crate::units::KL_TARGET_NM);
    let want = crate::units::CROSSOVER_REST_NM + 3.0 * crate::units::CROSSOVER_REST_SD_NM;
    assert_eq!(REACH_CROSSOVER_NM, want);
    assert!(
        (REACH_CROSSOVER_NM - 1.118).abs() < 5e-4,
        "crossover reach {REACH_CROSSOVER_NM} should be 1.118 nm"
    );
    // The reach limit must admit the stretched flank-into-loop step of a deposited loop,
    // or every motif-caged loop reads as design-placed.
    const {
        assert!(
            REACH_INTRA_NM > crate::model::kl_motif::KL_MOTIF_FLANK_STEP_INTO_LOOP_NM,
            "intra reach must sit above the deposited flank step"
        )
    };
}

#[test]
fn every_deposited_motif_base_pair_is_inside_the_rung_tolerance() {
    // The tolerance is derived from these pairs, so this is the derivation as a test: a
    // real deposited pair on this footing must not read as malformed.
    let mut worst = 0.0f64;
    let loop_pairs: Vec<(usize, usize)> =
        (0..crate::model::kl_motif::N_BP).map(|k| (k, k + crate::model::kl_motif::N_BP)).collect();
    let stems = [STEM_I_CLOSING, STEM_I_SECOND, STEM_J_CLOSING, STEM_J_SECOND];
    for &(a, b) in loop_pairs.iter().chain(stems.iter()) {
        let d = crate::geom::dist(KL_MOTIF_COM_SITES_NM[a], KL_MOTIF_COM_SITES_NM[b]);
        worst = worst.max((d - RUNG_TARGET_NM).abs());
    }
    assert!(
        worst <= RUNG_TOL_NM,
        "deposited pair departs by {worst:.4} nm, tolerance {RUNG_TOL_NM}"
    );
    assert!(
        worst > 0.5 * RUNG_TOL_NM,
        "tolerance {RUNG_TOL_NM} is far looser than the {worst:.4} nm it was fitted to"
    );
}

#[test]
fn the_export_step_table_parses_by_column_name_and_drops_absent_rows() {
    let text = "\
step,res_i,res_j,cls,note,exp_present,exp_O3P,exp_defect
0,1,2,helix,,True,1.60,False
1,2,3,crossover,opp_bulge1,True,1.90,True
2,3,4,kl_flank,,False,,
3,4,5,loop_or_linker,,True,1.61,true
";
    let rows = parse_export_steps(Path::new("t.csv"), text).unwrap();
    assert_eq!(rows.len(), 3, "the absent row must be dropped, not read as clean");
    assert_eq!((rows[0].i, rows[0].j), (0, 1));
    assert!(!rows[0].defect);
    assert_eq!(rows[1].class, "crossover");
    assert!(rows[1].defect);
    assert!(rows[2].defect, "lower-case true must count");
    assert!(parse_export_steps(Path::new("t.csv"), "a,b,c\n1,2,3\n").is_err());
    assert!(parse_export_steps(Path::new("t.csv"), "").is_err());
}

#[test]
fn the_scoreboard_splits_explained_from_unexplained_by_nucleotide_pair() {
    let (pos, edges, class, pairs) = duplex(12);
    let mut rows: Vec<Vec3> = pos.rows().collect();
    rows[8] = [rows[7][0], rows[7][1], rows[7][2] + 2.0 * REACH_INTRA_NM];
    let (a, b) = pairs[2];
    rows[b][0] += 2.0 * RUNG_TOL_NM;
    let v =
        validate_edges(&Positions::from_rows(&rows), &edges, &class, &pairs, &segments_of(&pairs));
    let exported = vec![
        // On the seeded over-reach step: explained strictly.
        ExportedStep { i: 7, j: 8, class: "loop_or_linker".into(), defect: true },
        // Touches a malformed rung's nucleotide but no built step defect. Stretching the
        // step at index 8 also pulls that site off its own rung, so two rungs are malformed.
        ExportedStep { i: a, j: a + 1, class: "helix".into(), defect: true },
        // Neither a built step defect nor a malformed rung: this is the gap.
        ExportedStep { i: 17, j: 18, class: "crossover".into(), defect: true },
        ExportedStep { i: 0, j: 1, class: "helix".into(), defect: false },
    ];
    let s = scoreboard(&v, &exported);
    assert_eq!(s.steps_read, 4);
    assert_eq!(s.exported_defects, 3);
    assert_eq!(s.explained_by_built, 1);
    assert_eq!(s.explained_by_rung, 1);
    assert_eq!(s.unexplained, 1);
    assert_eq!(s.unexplained_by_class.get("crossover"), Some(&1));
    assert_eq!(
        s.explained_by_built + s.explained_by_rung + s.unexplained,
        s.exported_defects,
        "the three buckets must partition the exported defects"
    );
}
