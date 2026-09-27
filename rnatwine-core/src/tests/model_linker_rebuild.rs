use super::*;
use crate::geom::Positions;
use crate::units::OXU_TO_NM;

/// A 4-nt linker 3-6 between stems whose last nucleotide sits ON the next paired one.
fn degenerate() -> (Configuration, Vec<(usize, usize)>) {
    let s = 0.509 / OXU_TO_NM;
    let mut rows: Vec<Vec3> = (0..10).map(|k| [k as f64 * s, 0.0, 0.0]).collect();
    for k in 7..10 {
        rows[k] = [(k - 1) as f64 * s, 0.0, 0.0];
    }
    let com = Positions::from_rows(&rows);
    let conf = Configuration {
        com: com.clone(),
        a1: com.clone(),
        a3: com,
        box_size: [100.0; 3],
        time: 0.0,
    };
    (conf, vec![(0, 9), (1, 8), (2, 7)])
}

#[test]
fn a_degenerate_step_is_respaced_along_the_drawn_path() {
    let (mut conf, pairs) = degenerate();
    let before = conf.com.clone();
    assert!(conf.com.dist(6, 7) < 1e-12, "fixture draws a zero step");
    let notes = respace_degenerate_runs(&mut conf, &pairs, &Strands::single(10), OXU_TO_NM);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].starts_with("respaced 3-6"), "{notes:?}");
    for k in [0, 1, 2, 7, 8, 9] {
        assert_eq!(conf.com.row(k), before.row(k), "paired {k} moved");
    }
    let want = 4.0 * 0.509 / 5.0;
    for k in 2..7 {
        let d = conf.com.dist(k, k + 1) * OXU_TO_NM;
        assert!((d - want).abs() < 1e-9, "step {k}: {d} vs {want}");
    }
    let again = conf.com.clone();
    let notes2 = respace_degenerate_runs(&mut conf, &pairs, &Strands::single(10), OXU_TO_NM);
    assert!(notes2.is_empty(), "idempotent: {notes2:?}");
    assert_eq!(conf.com.as_slice(), again.as_slice());
}
