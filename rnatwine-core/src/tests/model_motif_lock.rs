use super::*;

use crate::io::pyfurnace_json::{Export, MotifCell};

/// A cell of `n` sites laid on a straight line `step` nm apart, globally indexed from
/// `first`. Straight so every internal distance is known in closed form.
fn line_cell(first: usize, n: usize, step: f64, autopairing: bool) -> MotifCell {
    MotifCell {
        row: 0,
        col: 0,
        motif_type: "Motif".into(),
        autopairing,
        sites: (first..first + n).collect(),
        sequence: "A".repeat(n),
        coords_nm: (0..n).map(|i| [i as f64 * step, 0.0, 0.0]).collect(),
        pairs: Vec::new(),
        n_missing_coords: 0,
        lock_coords: false,
        measured: false,
    }
}

fn export_of(cells: Vec<MotifCell>, n_nt: usize) -> Export {
    Export {
        version: "test".into(),
        cells,
        n_carried: 0,
        n_nt,
        n_sequence_verified: 0,
        n_sequence_failed: 0,
        seats: Vec::new(),
    }
}

fn positions(n: usize) -> crate::geom::Positions {
    crate::geom::Positions::from_rows(
        &(0..n).map(|i| [i as f64 * 0.5, 0.0, 0.0]).collect::<Vec<_>>(),
    )
}

#[test]
fn only_a_cell_the_exporter_could_not_infer_a_pairing_for_is_a_candidate() {
    // The census over the panel designs says this one condition already separates the
    // families: no stem, dovetail, utility or kissing-loop-family cell has autopairing
    // off, so no second test on the type name is needed — and the type name would be a
    // poor test anyway, `Motif` being a catch-all. What a candidate must ALSO declare to
    // be caged is a pairing of its own; that gate has its own tests below.
    let e = export_of(vec![line_cell(0, 4, 0.6, true), line_cell(10, 4, 0.6, false)], 100);
    let p =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 1.0, 2.0, true, false);
    assert_eq!(p.report.n_declared, 2);
    assert_eq!(p.report.n_candidates, 1, "autopairing = true is not a candidate");
    assert_eq!(p.report.locked.len(), 1);
    assert_eq!(p.report.locked[0].n_sites, 4);
    assert_eq!(p.governed, (10..14).collect::<BTreeSet<_>>());
}

#[test]
fn the_cage_is_all_pairs_at_the_motifs_own_distances() {
    // n sites give n(n-1)/2 pairs, and on a straight line each rest is a multiple of the
    // step — so the rest span pins the distances rather than just their count.
    let e = export_of(vec![line_cell(0, 5, 0.6, false)], 100);
    let p =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, false);
    let m = &p.report.locked[0];
    assert_eq!(m.n_cage_edges, 10, "5 sites, all pairs");
    assert_eq!(m.n_rested, 0, "the model carried no edge between two sites");
    assert!((m.rest_span_nm.0 - 0.6).abs() < 1e-12, "{:?}", m.rest_span_nm);
    assert!((m.rest_span_nm.1 - 2.4).abs() < 1e-12, "{:?}", m.rest_span_nm);
    assert!(p.edges.iter().all(|x| (x.k - 7.0).abs() < 1e-12), "cage stiffness");
    assert!(p.rested.is_empty());
}

#[test]
fn an_edge_the_model_already_carries_is_re_rested_rather_than_doubled() {
    // One authority per member: a second edge over the same pair would let the built rest
    // and the motif rest pull against each other with nothing to say which wins.
    let e = export_of(vec![line_cell(0, 4, 0.6, false)], 100);
    let have: HashSet<(usize, usize)> = [(0, 1), (1, 2), (2, 3)].into_iter().collect();
    let p = plan(&e, &have, &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, false);
    let m = &p.report.locked[0];
    assert_eq!(m.n_rested, 3, "the three backbone steps");
    assert_eq!(m.n_cage_edges, 3, "6 pairs less the 3 already present");
    assert!(p.edges.iter().all(|x| !have.contains(&(x.u.min(x.v), x.u.max(x.v)))));
    for &(u, v) in &have {
        assert!((p.rested[&(u, v)] - 0.6).abs() < 1e-12, "rested on the motif distance");
    }
}

#[test]
fn a_pair_the_cell_declares_and_the_design_does_not_carries_the_pair_stiffness() {
    // The declared map is the only record of a pair the dot-bracket cannot express, so
    // such a pair is a base pair energetically and not just another cage distance. A pair
    // the design's own list already has is left to the model's rung.
    let mut cell = line_cell(0, 4, 0.6, false);
    cell.pairs = vec![(0, 2), (1, 3)];
    let e = export_of(vec![cell], 100);
    let p = plan(
        &e,
        &HashSet::new(),
        &[(0, 2)],
        &BTreeSet::new(),
        &positions(100),
        7.0,
        9.0,
        true,
        false,
    );
    let m = &p.report.locked[0];
    assert_eq!(m.n_pairs, 2);
    assert_eq!(m.n_pair_edges, 1, "only the pair the design's list lacks");
    assert_eq!(m.n_cage_edges, 5, "6 pairs less the one pair edge");
    let pe: Vec<_> = p.edges.iter().filter(|x| (x.k - 9.0).abs() < 1e-12).collect();
    assert_eq!(pe.len(), 1);
    assert_eq!((pe[0].u, pe[0].v), (1, 3));
    assert_eq!(p.report.pair_widths_nm.len(), 2, "both declared widths are reported");
}

#[test]
fn a_cell_covering_too_much_of_the_design_is_skipped_with_its_span() {
    // A design imported from coordinates can declare one collapsed catch-all cell; caging
    // it would pin the whole structure to the drawing, which is the opposite of the intent.
    let e_big = export_of(vec![line_cell(0, 40, 0.6, false)], 100);
    const { assert!(0.4 > MOTIF_LOCK_MAX_SPAN_FRACTION, "the fixture must exceed the bound") };
    let p = plan(
        &e_big,
        &HashSet::new(),
        &[],
        &BTreeSet::new(),
        &positions(100),
        7.0,
        9.0,
        true,
        false,
    );
    assert!(p.report.locked.is_empty(), "over the bound");
    assert_eq!(p.report.skipped_span.len(), 1);
    assert_eq!(p.report.skipped_span[0].1, 40);
    assert!((p.report.skipped_span[0].2 - 0.4).abs() < 1e-12);
    // The same cell in a design three times the size is within the bound and is caged.
    let small = export_of(vec![line_cell(0, 40, 0.6, false)], 300);
    let p = plan(
        &small,
        &HashSet::new(),
        &[],
        &BTreeSet::new(),
        &positions(300),
        7.0,
        9.0,
        true,
        false,
    );
    assert_eq!(p.report.locked.len(), 1);
    assert!(p.report.skipped_span.is_empty());
}

#[test]
fn a_measured_lock_is_caged_whatever_its_span() {
    // An import's lock file is the structure as measured; a ribozyme's rigid core covers
    // 37-40% of it. The same 40% cell drawn is skipped (above); measured, it is caged.
    let mut e = export_of(vec![line_cell(0, 40, 0.6, false)], 100);
    e.version = crate::io::locks::LOCKS_VERSION.into();
    let p =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, false);
    assert_eq!(p.report.locked.len(), 1);
    assert!(p.report.skipped_span.is_empty());
}

#[test]
fn the_span_bound_sits_between_the_largest_legitimate_span_and_a_collapsed_matrix() {
    // Derived from the census, not chosen: the largest legitimate caged span over the
    // panel designs is 41 of 197 nucleotides, and a collapsed matrix puts at least half
    // the design in one cell.
    let largest_legitimate = 41.0 / 197.0;
    assert!(MOTIF_LOCK_MAX_SPAN_FRACTION > largest_legitimate);
    const { assert!(MOTIF_LOCK_MAX_SPAN_FRACTION < 0.5) };
    let mid = (largest_legitimate * 0.5).sqrt();
    assert!(
        (MOTIF_LOCK_MAX_SPAN_FRACTION - mid).abs() < 5e-4,
        "the bound is the geometric midpoint of the two: {mid}"
    );
}

#[test]
fn a_cell_overlapping_a_deposit_derived_cage_is_skipped_on_the_nucleotides() {
    // The kissing-loop templates come from cryo-EM deposits, which outrank a layout
    // export. Detected on the governed nucleotides rather than the exporter's type name,
    // because the branched loops that carry a deposit template are typed `Motif` — the
    // same catch-all as the non-canonical cells that do want caging.
    let e = export_of(vec![line_cell(0, 4, 0.6, false)], 100);
    let governed: BTreeSet<usize> = [2].into_iter().collect();
    let p = plan(&e, &HashSet::new(), &[], &governed, &positions(100), 7.0, 9.0, true, false);
    assert!(p.report.locked.is_empty());
    assert_eq!(p.report.skipped_overlap, vec![("Motif:0,0".to_string(), 1)]);
    assert!(p.edges.is_empty(), "an overlapping cell contributes no edge at all");
}

#[test]
fn a_cell_with_no_usable_coordinates_is_skipped_rather_than_caged_on_guesses() {
    let mut cell = line_cell(0, 4, 0.6, false);
    cell.n_missing_coords = 2;
    let e = export_of(vec![cell], 100);
    let p =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, false);
    assert!(p.report.locked.is_empty());
    assert_eq!(p.report.skipped_no_coords, vec![("Motif:0,0".to_string(), 2)]);
}

#[test]
fn the_pair_width_summary_reports_whether_a_declared_pair_is_an_a_form_rung_at_all() {
    // The flag's justification is a measurement, so the report carries it: a pair outside
    // the rung band cannot be held by an A-form ideal whatever else is true of it.
    let mut rep = MotifLockReport::default();
    assert!(rep.pair_width_summary().is_none(), "no pairs, no claim");
    rep.pair_widths_nm = vec![1.063, 1.118, 2.322, crate::units::KL_TARGET_NM];
    let (n, med, lo, hi, inside) = rep.pair_width_summary().expect("a summary");
    assert_eq!(n, 4);
    assert!((med - 0.5 * (1.063 + 1.118)).abs() < 1e-12, "{med}");
    assert!((lo - 1.022_2).abs() < 1e-3 && (hi - 2.322).abs() < 1e-12);
    assert_eq!(inside, 1, "only the one placed on the ideal itself");
}

#[test]
fn the_kabsch_residual_is_a_diagnostic_and_no_pose_is_applied() {
    // An internal all-pairs distance cage is invariant under rigid motion, so the fit
    // would change nothing; it is measured because its residual says how far the drawing
    // sits from the motif it claims to draw.
    let a = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let shifted = [[5.0, 5.0, 5.0], [6.0, 5.0, 5.0], [5.0, 6.0, 5.0]];
    assert!(kabsch_rmsd(&a, &shifted) < 1e-9, "a rigid move is no residual");
    let stretched = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    assert!(kabsch_rmsd(&a, &stretched) > 0.1, "a changed shape is");
    assert!(kabsch_rmsd(&a, &a[..2]).is_nan(), "mismatched lengths make no claim");
}

#[test]
fn a_cell_declaring_no_pairing_is_not_caged_under_the_default_rule() {
    // A cell that declares no pairing asserts no non-canonical geometry, so the export's
    // drawing of it is not a better authority than the model's own ideals. It is reported
    // rather than dropped: the population is real, and what to do with it is open.
    let e = export_of(vec![line_cell(0, 4, 0.6, false)], 100);
    let p =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, false, false);
    assert_eq!(p.report.n_candidates, 1, "still a candidate: autopairing is off");
    assert!(p.report.locked.is_empty());
    assert_eq!(p.report.skipped_no_pairs, vec![("Motif:0,0".to_string(), 4)]);
    assert!(p.edges.is_empty() && p.rested.is_empty() && p.governed.is_empty());
}

#[test]
fn the_declared_pairing_gate_is_what_separates_the_two_populations() {
    // Both cells have autopairing off; only the one declaring a pairing is caged, and
    // widening the rule caches both. The two arms differ in nothing else.
    let mut declaring = line_cell(10, 4, 0.6, false);
    declaring.pairs = vec![(0, 3)];
    let e = export_of(vec![line_cell(0, 4, 0.6, false), declaring], 100);
    let narrow =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, false, false);
    assert_eq!(narrow.report.n_candidates, 2);
    assert_eq!(narrow.report.locked.len(), 1);
    assert_eq!(narrow.report.locked[0].n_pairs, 1);
    assert_eq!(narrow.governed, (10..14).collect::<BTreeSet<_>>());
    let wide =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, false);
    assert_eq!(wide.report.locked.len(), 2);
    assert!(wide.report.skipped_no_pairs.is_empty(), "nothing is skipped for want of a pairing");
    assert_eq!(wide.governed.len(), 8);
}

#[test]
fn the_reproduction_measures_the_result_not_the_build() {
    // Held exactly: coordinates that ARE the declared geometry report zero on both
    // figures, and the build-time residual against a different drawing is untouched by
    // it — the two answer different questions.
    let mut cell = line_cell(0, 4, 0.6, false);
    cell.pairs = vec![(0, 3)];
    let e = export_of(vec![cell], 100);
    let p =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, false, false);
    let m = &p.report.locked[0];
    let held = crate::geom::Positions::from_rows(
        &(0..100).map(|i| [(i.min(3) as f64) * 0.6, 0.0, 0.0]).collect::<Vec<_>>(),
    );
    let r = m.reproduction(&held);
    assert!(r.max_pair_err_nm < 1e-12, "{r:?}");
    assert!(r.kabsch_rmsd_nm < 1e-9, "{r:?}");
    assert!(m.kabsch_rmsd_nm > 0.1, "the build-time residual is against the drawing: {m:?}");
    // Stretched off the declared widths: the pair error is the excess, and it is reported
    // rather than absorbed.
    let pulled = crate::geom::Positions::from_rows(
        &(0..100).map(|i| [(i.min(3) as f64) * 0.9, 0.0, 0.0]).collect::<Vec<_>>(),
    );
    let r2 = m.reproduction(&pulled);
    assert!((r2.max_pair_err_nm - 0.9).abs() < 1e-9, "3 steps of 0.3 nm excess: {r2:?}");
    assert!(r2.kabsch_rmsd_nm > 0.1);
}

#[test]
fn an_unphysical_declared_geometry_is_refused_rather_than_caged() {
    // A cell whose sites are 0.6 nm apart in a line, declaring its two covalent
    // neighbours a pair: 0.6 nm is a physical backbone step and not a width any base
    // pair has. With the validator off it is caged; with it on the cage is refused and
    // the reason is recorded with its numbers.
    let mut cell = line_cell(0, 4, 0.6, false);
    cell.pairs = vec![(0, 1)];
    let e = export_of(vec![cell], 100);
    let caged =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, false);
    assert_eq!(caged.report.locked.len(), 1);
    assert!(caged.report.verdicts.is_empty(), "nothing is measured with the flag off");

    let refused =
        plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, true);
    assert!(refused.report.locked.is_empty(), "the cage is refused, not downgraded");
    assert!(refused.governed.is_empty(), "and nothing is governed");
    assert_eq!(refused.report.verdicts.len(), 1);
    assert_eq!(refused.report.refused_unphysical.len(), 1);
    let v = &refused.report.refused_unphysical[0];
    assert!(!v.passes());
    assert!(v.line().contains("declared pair(s) outside"), "{}", v.line());
}

#[test]
fn a_measured_cell_is_planned_first_and_a_drawn_cell_over_it_is_skipped() {
    // An edited blueprint carries its import's locks as measured cells after the drawn ones;
    // the measurement is the better authority, so it is caged and the drawing skipped.
    let drawn = line_cell(0, 4, 0.6, false);
    let mut lock = line_cell(2, 4, 0.6, false);
    lock.measured = true;
    let mut e = export_of(vec![drawn, lock], 100);
    e.n_carried = 1;
    let p = plan(&e, &HashSet::new(), &[], &BTreeSet::new(), &positions(100), 7.0, 9.0, true, true);
    assert_eq!(p.report.locked.len(), 1);
    assert_eq!(p.report.locked[0].sites, vec![2, 3, 4, 5]);
    assert_eq!(p.report.n_measured, 1);
    assert_eq!(p.report.skipped_overlap.len(), 1, "the drawn cell shares 2 and 3");
    assert_eq!(p.report.n_declared, 1, "a carried lock is not a declared cell");
    assert!(p.report.verdicts.is_empty(), "the measured cell is not validated");
}
