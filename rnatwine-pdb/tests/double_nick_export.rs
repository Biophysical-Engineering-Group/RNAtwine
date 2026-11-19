//! An exporter stack must not span two duplexes whose base pairs merely run on in number.
//! Both strands end at one step, the duplexes sit side by side, and a single helix fitted
//! across them is bent to reach both and misses every site.
//!
//! Steric relief is pinned off so the stack fit's own placement is what is measured.

use rnatwine_core::geom::Vec3;
use rnatwine_core::model::build::{build_case, CaseOptions};
use rnatwine_pdb::export::{self, ExportOptions};

#[test]
fn two_side_by_side_duplexes_numbered_on_are_fitted_as_two_stacks() {
    let f = rnatwine_fixture::double_nick("pdb-double-nick");
    let case = build_case(&f.dat, &f.forces, &f.txt, &CaseOptions::new()).expect("build_case");
    let n = rnatwine_fixture::NICKED_DUPLEX_BP;
    // The premise: the coarse segmenter, grouping pairs by number, joins the two duplexes.
    assert_eq!(case.segments.len(), 1, "segments {:?}", case.segments);
    assert_eq!(case.segments[0].len(), 2 * n);
    assert_eq!(case.strands.len(), 4, "four strands from the dot-bracket");

    let pos: Vec<Vec3> =
        case.pos_built.rows().map(|r| [r[0] * 10.0, r[1] * 10.0, r[2] * 10.0]).collect();
    let txt = std::fs::read_to_string(&f.txt).ok();
    let (seq, _) = export::resolve_sequence(&case, None, txt.as_deref(), pos.len(), Some(0))
        .expect("sequence");
    let opts = ExportOptions { steric_relief: false, ..Default::default() };
    let (placed, rep) = rnatwine_pdb::export(&case, &pos, &seq, &opts).expect("export");

    assert_eq!(rep.stack_cuts, vec![((n - 1, 3 * n), (n, 3 * n - 1))]);
    assert_eq!(rep.stack_runs, vec![(n, 1), (n, 1)], "one stack per duplex");
    // Each duplex is ideal A-form at its sites, so each fit lands on them, straight fit
    // included (a four-pair piece's bend angle is too weakly determined to test itself).
    // Fitted as one stack the two read 12.9 A rms, bent 62 deg, worst site 23.5 A off.
    assert_eq!(rep.stack_fit.len(), 2);
    for (k, s) in rep.stack_fit.iter().enumerate() {
        assert!(s.rms_straight < 1.0, "stack {k}: straight C1' rms {:.2} A", s.rms_straight);
        assert!(s.rms_bent < 1.0, "stack {k}: C1' rms {:.2} A", s.rms_bent);
    }
    for (k, c) in rep.stack_chain.iter().enumerate() {
        assert!(c.rms_c1 < 1.0, "stack {k}: chained C1' rms {:.2} A", c.rms_c1);
        assert!(c.max_dev_ang < 1.5, "stack {k}: worst site {:.2} A off", c.max_dev_ang);
    }
    assert!(export::unplaced(&placed, pos.len()).is_empty(), "every nucleotide placed");
}
