use super::*;
use crate::residues::rnalib;

#[test]
fn a_base_ring_swap_keeps_the_sugar_and_lands_the_glycosidic_bond() {
    let lib = rnalib().expect("library");
    // Take a G monomer in prime notation and ask for a U.
    let g: Residue = lib[&'G'].iter().map(|(a, v)| (prime(a), *v)).collect();
    let u = swap_base_ring(&g, 'U', &lib).expect("swap");
    // Sugar untouched, bit for bit.
    for (a, v) in g.iter().filter(|(a, _)| is_sugar(a)) {
        assert_eq!(atom(&u, a), Some(v), "{a} moved");
    }
    // A uracil has N1 and no N9, and C1'-N1 is a real glycosidic bond.
    assert!(atom(&u, "N9").is_none(), "a pyrimidine must not carry N9");
    let b = dist(*atom(&u, "C1'").expect("C1'"), *atom(&u, "N1").expect("N1"));
    assert!((b - 1.47).abs() < 0.05, "C1'-N1 glycosidic bond {b:.3} A, want ~1.47");
}

#[test]
fn the_swap_preserves_the_callers_asterisk_notation() {
    let lib = rnalib().expect("library");
    let g = lib[&'G'].clone(); // asterisk form
    let a = swap_base_ring(&g, 'A', &lib).expect("swap");
    assert!(
        uses_asterisk(&a),
        "stack_atoms indexes C1* downstream; returning prime names raises there"
    );
}

#[test]
fn the_hairpin_motifs_are_continuous_and_close_at_the_generators_separation() {
    // Asserts continuity and closure of the hairpin motifs on both chains.
    let ch = crate::residues::library_chains(crate::residues::RNA_LIB_FULL_PDB, None)
        .expect("library parses");
    for (c, hi) in [('T', 1.78), ('U', 1.88)] {
        let rows = &ch[&c];
        assert_eq!(rows.len(), 6, "chain {c}: a 4-nt loop plus its closing pair");
        let mut lo_b = f64::INFINITY;
        let mut hi_b: f64 = 0.0;
        for w in rows.windows(2) {
            let (Some(o3), Some(p)) = (atom(&w[0], "O3'"), atom(&w[1], "P")) else {
                panic!("chain {c}: the motif backbone must be continuous");
            };
            let d = dist(*o3, *p);
            lo_b = lo_b.min(d);
            hi_b = hi_b.max(d);
        }
        assert!(
            (lo_b - 1.60).abs() < 0.02 && (hi_b - hi).abs() < 0.02,
            "chain {c}: O3'-P {lo_b:.2}-{hi_b:.2} A"
        );
        let cp = dist(*atom(&rows[0], "C1'").expect("C1'"), *atom(&rows[5], "C1'").expect("C1'"));
        assert!(
            (cp - 10.84).abs() < 0.01,
            "chain {c}: closing pair C1'-C1' {cp:.2} A, generator gives 10.856"
        );
    }
}

#[test]
fn contiguous_runs_splits_on_a_gap() {
    assert_eq!(contiguous_runs(&[3, 4, 5, 9, 10, 40]), vec![vec![3, 4, 5], vec![9, 10], vec![40]]);
    assert!(contiguous_runs(&[]).is_empty());
}

#[test]
fn the_oriented_axis_sign_follows_the_strand_not_the_svd() {
    let lib = rnalib().expect("library");
    let (a, b) = build_duplex(&lib, "GCGCAUGCAUG").expect("duplex");
    let cloud: Vec<Vec3> =
        a.iter().chain(b.iter().rev()).flat_map(|r| r.iter().map(|(_, v)| *v)).collect();
    let ax = oriented_axis(&cloud, &a).expect("axis");
    let along = sub(*atom(&a[a.len() - 1], "C1*").unwrap(), *atom(&a[0], "C1*").unwrap());
    assert!(
        dot(ax, along) > 0.0,
        "the axis must point 5'->3' along strand A, whatever the SVD returns"
    );
    assert!((norm(ax) - 1.0).abs() < 1e-12);
}

// ── chained stack fit ───────────────────────────────────────────────────────

/// An ideal duplex of `n` pairs as a flat atom cloud plus its strand-A residues.
fn ideal_cloud(n: usize) -> (Vec<Vec3>, Vec<Residue>, Vec<Residue>) {
    let lib = rnalib().expect("library");
    let (a, b) = crate::duplex::build_duplex(&lib, &"G".repeat(n)).expect("duplex");
    let b: Vec<Residue> = b.into_iter().rev().collect();
    let cloud: Vec<Vec3> =
        a.iter().chain(b.iter()).flat_map(|r| r.iter().map(|(_, v)| *v)).collect();
    (cloud, a, b)
}

/// Coarse sites for a synthetic stack: the C1' atoms of an ideal duplex bent by
/// `bend_deg`.
///
/// Targeting C1' rather than the coarse centre of mass makes the fit exact when
/// it succeeds, so a residual is the algorithm's and not the 0.9 A footing
/// offset production carries.
fn arc_sites(
    n: usize,
    bend_deg: f64,
    phase_deg: f64,
) -> (Vec<(usize, usize)>, Vec<Vec3>, Vec<char>) {
    let lib = rnalib().expect("library");
    let (cloud, a, _b) = ideal_cloud(n);
    let axis = oriented_axis(&cloud, &a);
    let pos = rnatwine_core::geom::Positions::from_rows(&cloud);
    let bent = if bend_deg == 0.0 {
        pos
    } else {
        rnatwine_core::model::bending::apply_bend(
            &pos,
            bend_deg,
            BEND_MIN_FRAC,
            phase_deg,
            0.0,
            axis,
            rnatwine_core::model::bending::RISE_ANG,
        )
        .expect("bend")
    };
    // Row order is strand A pair 0 upward then strand B pair 0 upward.
    let (aa, bb) = crate::duplex::build_duplex(&lib, &"G".repeat(n)).expect("duplex");
    let bb: Vec<Residue> = bb.into_iter().rev().collect();
    let mut row = 0usize;
    let mut c1_a = vec![[0.0f64; 3]; n];
    let mut c1_b = vec![[0.0f64; 3]; n];
    for (k, r) in aa.iter().enumerate() {
        for (name, _) in r {
            if name == "C1*" {
                c1_a[k] = bent.row(row);
            }
            row += 1;
        }
    }
    for (k, r) in bb.iter().enumerate() {
        for (name, _) in r {
            if name == "C1*" {
                c1_b[k] = bent.row(row);
            }
            row += 1;
        }
    }
    // Strand A occupies 0..n, strand B 2n-1 down to n, as a real stack does.
    let seg: Vec<(usize, usize)> = (0..n).map(|k| (k, 2 * n - 1 - k)).collect();
    let mut sites = vec![[0.0f64; 3]; 2 * n];
    for k in 0..n {
        sites[seg[k].0] = c1_a[k];
        sites[seg[k].1] = c1_b[k];
    }
    // G paired with its own complement, so `piece_cloud` keeps the base rings
    // this reference duplex was built with; a non-canonical pair would have it
    // swap a ring, move the cloud's centroid and tilt the bend axis.
    let seq: Vec<char> = (0..2 * n).map(|i| if i < n { 'G' } else { 'C' }).collect();
    (seg, sites, seq)
}

#[test]
fn a_strongly_curved_stack_comes_out_continuous() {
    let lib = rnalib().expect("library");
    // 35 bp on an arc, targeting the C1' of a duplex the bender itself curved,
    // so the trace is one a chain CAN cover and any residual is the piecewise
    // approximation's. Its one-turn-averaged turning reads 89 deg, the same
    // measure that reads 152 deg on the most curved stack in the reference set.
    let (seg, sites, seq) = arc_sites(35, 150.0, 30.0);
    let (placed, _fits, chain, joins) =
        stack_chain(&seg, &sites, &seq, &lib, false).expect("chain");
    let c = chain.expect("a 35 bp stack has a chain fit");
    assert!(c.n_pieces > 1, "35 bp must split, got {} piece(s)", c.n_pieces);
    assert!(c.turn_deg > 60.0, "the synthetic arc must read as curved, got {:.1}", c.turn_deg);

    // The claim: a join the chain kept is continuous, whatever the curvature.
    let a_nts: Vec<usize> = seg.iter().map(|&(i, _)| i).collect();
    let mut b_nts: Vec<usize> = seg.iter().map(|&(_, j)| j).collect();
    b_nts.reverse();
    // Both strands run 5'->3' toward the higher index here: strand A is
    // 0..n and strand B is n..2n with `seg[q].1 + 1 == seg[q - 1].1`, so the
    // step out of a join's 5' nucleotide is always to `nt5 + 1`.
    let step_at = |nt5: usize| -> Option<f64> {
        let (x, y) = (placed.get(&nt5)?, placed.get(&(nt5 + 1))?);
        Some(dist(*atom(x, "O3'")?, *atom(y, "P")?))
    };
    let mut worst_kept = 0.0f64;
    for j in &joins {
        if j.broke {
            continue;
        }
        let d = step_at(j.nt5).expect("a join step is placed");
        worst_kept = worst_kept.max((d - O3P_IDEAL_ANG).abs());
    }
    assert!(
        joins.iter().filter(|j| !j.broke).count() >= 2,
        "the test is vacuous if every join broke"
    );
    // Pre-repair, a kept join is already within a bend's own deformation of
    // ideal: 1.0 A against the 18.9 A the legacy split leaves on this design's
    // real counterpart. The post-repair assertion below is the tight one.
    assert!(worst_kept < 1.0, "a kept join is {worst_kept:.3} A off ideal O3'-P");

    // And no in-stack step anywhere on either strand, join or not, unless the
    // chain broke there — after `repair::close_backbone`, which is what the
    // export runs and what absorbs the deformation a bent piece leaves inside
    // itself. Each strand is repaired on its own, since consecutive indices are
    // only bonded within a strand.
    let broke: std::collections::BTreeSet<usize> =
        joins.iter().filter(|j| j.broke).map(|j| j.nt5).collect();
    for (name, nts) in [("A", &a_nts), ("B", &b_nts)] {
        let chain_res: Vec<Option<Residue>> =
            nts.iter().map(|nt| placed.get(nt).cloned()).collect();
        let (fixed, _rep) = crate::repair::close_backbone(chain_res, &[]);
        for (k, w) in nts.windows(2).enumerate() {
            if broke.contains(&w[0]) {
                continue;
            }
            let (Some(x), Some(y)) = (&fixed[k], &fixed[k + 1]) else { continue };
            let (Some(o3), Some(pp)) = (atom(x, "O3'"), atom(y, "P")) else { continue };
            let off = (dist(*o3, *pp) - O3P_IDEAL_ANG).abs();
            assert!(
                off < crate::repair::BOND_TOL_ANG,
                "strand {name} nt {}: O3'-P {off:.3} A off ideal after repair",
                w[0]
            );
        }
    }

    // Drift at the far end: the C1'-to-site residual at the stack's terminal
    // base pair. 4.0 A is the documented bound — the reference designs stay
    // under 3.4 A, against a ~0.9 A floor from the C1'-vs-centre-of-mass
    // footing offset, and against the 33 A one unbroken chain leaves on a
    // coarse trace it cannot cover.
    assert!(
        c.drift_last_ang < 4.0 && c.drift_first_ang < 4.0,
        "end drift {:.2}/{:.2} A",
        c.drift_first_ang,
        c.drift_last_ang
    );
    let mut legacy = Placed::new();
    let n = seg.len();
    let npc = n.div_ceil(STACK_ARC_MAX_BP);
    let size = n.div_ceil(npc);
    let mut worst_legacy = 0.0f64;
    let mut cuts: Vec<usize> = Vec::new();
    for s in (0..n).step_by(size) {
        let e = (s + size).min(n);
        if e - s < 4 {
            continue;
        }
        let (at, _) = stack_atoms(&seg[s..e], &sites, &seq, &lib, false).expect("legacy");
        legacy.extend(at);
        if s > 0 {
            cuts.push(s);
        }
    }
    for &q in &cuts {
        for nt5 in [seg[q - 1].0, seg[q].1] {
            let (Some(x), Some(y)) = (legacy.get(&nt5), legacy.get(&(nt5 + 1))) else { continue };
            let (Some(o3), Some(pp)) = (atom(x, "O3'"), atom(y, "P")) else { continue };
            worst_legacy = worst_legacy.max((dist(*o3, *pp) - O3P_IDEAL_ANG).abs());
        }
    }
    assert!(
        worst_legacy > 0.15,
        "the legacy split must tear this stack for the comparison to mean anything, \
         got {worst_legacy:.3} A"
    );
}

#[test]
fn a_piece_far_past_the_grid_ceiling_is_fitted() {
    let lib = rnalib().expect("library");
    // 11 bp is STACK_PIECE_MAX_BP, so this stack is ONE piece and the fit has
    // nowhere to hide a bend it cannot represent. A 90 deg demand sits just
    // above what BEND_TUBE_MARGIN permits an 11-bp piece (86.3 deg), so the
    // recoverable target is the bound; see the report for that deviation.
    let want = 90.0;
    let (seg, sites, seq) = arc_sites(11, want, 0.0);
    let (_placed, fits, chain, joins) =
        stack_chain(&seg, &sites, &seq, &lib, false).expect("chain");
    let c = chain.expect("chain fit");
    assert_eq!(c.n_pieces, 1, "11 bp is one piece");
    assert!(joins.is_empty(), "one piece has no join");
    let (cloud, a, _b) = ideal_cloud(11);
    let bound = bend_bound_deg(11, radial_extent(&cloud, oriented_axis(&cloud, &a)));
    let got = fits[0].bend_deg.abs();
    assert!(
        bound > 80.0,
        "the bound must clear the 45 deg grid ceiling by a wide margin, got {bound:.1}"
    );
    assert!(
        (got - bound).abs() < 0.5,
        "recovered bend {got:.2} deg against the {bound:.2} deg the bound allows"
    );
    // Geometry, not just the parameter: within a sixth of an Angstrom.
    assert!(c.rms_c1 < 0.15, "C1' rms {:.3} A", c.rms_c1);
    assert!(c.max_dev_ang < 0.30, "worst C1' deviation {:.3} A", c.max_dev_ang);

    // The grid path cannot get there: its ceiling is 45 deg.
    let (grid, gf) = stack_atoms(&seg, &sites, &seq, &lib, false).expect("legacy");
    let g = gf.expect("legacy fit");
    assert!(
        g.bend_deg <= BEND_GRID[BEND_GRID.len() - 1],
        "the grid path is capped by construction"
    );
    assert!(
        (g.bend_deg - 45.0).abs() < 1e-9,
        "the grid path should sit on its ceiling, got {:.1} deg",
        g.bend_deg
    );
    assert!(
        g.rms_bent > 10.0 * c.rms_c1,
        "the grid path should be an order of magnitude worse here: {:.3} A against {:.3} A",
        g.rms_bent,
        c.rms_c1
    );
    assert_eq!(grid.len(), 22, "both paths place the same nucleotides");
}

#[test]
fn the_bend_bound_is_below_the_fold() {
    // `apply_bend` is planar and isometric, so it fails by folding the helix
    // through itself, not by collapsing the rise. The bound must sit below the
    // fold for every piece length, and it must admit well past the 45 deg grid
    // ceiling for the longer ones.
    for n in [STACK_PIECE_MIN_BP, 6, 8, 11] {
        let (cloud, a, _b) = ideal_cloud(n);
        let axis = oriented_axis(&cloud, &a);
        let bound = bend_bound_deg(n, radial_extent(&cloud, axis));
        let pos = rnatwine_core::geom::Positions::from_rows(&cloud);
        // Non-neighbouring pairs must stay apart: 3.0 A is below any real
        // contact and well above the 1.6 A bonded distance.
        let sound = |deg: f64| -> bool {
            [0.0f64, 90.0, 180.0, 270.0].iter().all(|&ph| {
                let Ok(m) = rnatwine_core::model::bending::apply_bend(
                    &pos,
                    deg,
                    BEND_MIN_FRAC,
                    ph,
                    0.0,
                    axis,
                    rnatwine_core::model::bending::RISE_ANG,
                ) else {
                    return false;
                };
                let rows: Vec<Vec3> = (0..m.len()).map(|i| m.row(i)).collect();
                let per: Vec<usize> = a.iter().map(|r| r.len()).collect();
                let mut start = vec![0usize];
                for l in &per {
                    let s = start[start.len() - 1] + l;
                    start.push(s);
                }
                (0..n).all(|p| {
                    (p + 3..n).all(|q| {
                        rows[start[p]..start[p + 1]].iter().all(|x| {
                            rows[start[q]..start[q + 1]].iter().all(|y| dist(*x, *y) > 3.0)
                        })
                    })
                })
            })
        };
        assert!(sound(bound), "n={n}: the bound {bound:.1} deg already folds");
        // The bound must leave room for the turning one piece is allowed to
        // carry; the split rule is what keeps a piece inside it.
        assert!(
            bound > STACK_PIECE_TURN_BUDGET_DEG,
            "n={n}: bound {bound:.1} deg is below the {:.1} deg turning budget",
            STACK_PIECE_TURN_BUDGET_DEG
        );
        // And for a full-length piece it must clear the legacy 45 deg ceiling,
        // which is the point of making the bend continuous.
        if n == STACK_PIECE_MAX_BP {
            assert!(
                bound > BEND_GRID[BEND_GRID.len() - 1],
                "n={n}: bound {bound:.1} deg does not clear the legacy 45 deg ceiling"
            );
        }
    }
}

#[test]
fn the_chained_fit_is_deterministic() {
    let lib = rnalib().expect("library");
    let (seg, sites, seq) = arc_sites(35, 120.0, 200.0);
    let one = stack_chain(&seg, &sites, &seq, &lib, false).expect("chain");
    let two = stack_chain(&seg, &sites, &seq, &lib, false).expect("chain");
    assert_eq!(one.0, two.0, "two fits of the same stack must place the same atoms");
    assert_eq!(one.2, two.2, "and report the same fit");
    assert_eq!(one.3, two.3, "and the same joins");
}

#[test]
fn the_legacy_path_is_pinned_to_the_grid_fit() {
    use rnatwine_core::config::StackFitMode;
    assert_eq!(
        crate::ExportOptions::legacy_python().stack_fit,
        StackFitMode::Grid,
        "the Python-parity export must not move to the chained fit"
    );
    assert_eq!(
        rnatwine_core::config::Flags::legacy_python().stack_fit,
        StackFitMode::Grid,
        "and neither must the parity flag set"
    );
    assert_eq!(crate::ExportOptions::default().stack_fit, StackFitMode::Chained);
    assert_eq!(rnatwine_core::config::Flags::adopted().stack_fit, StackFitMode::Chained);
}

#[test]
fn a_straight_stack_is_placed_as_the_grid_path_places_it() {
    let lib = rnalib().expect("library");
    let n = 22usize;
    let (seg, sites, seq) = arc_sites(n, 0.0, 0.0);
    let (chained, _f, c, joins) = stack_chain(&seg, &sites, &seq, &lib, false).expect("chain");
    assert_eq!(c.expect("fit").n_bodies, 1);
    assert!(joins.iter().all(|j| !j.broke));
    // The legacy split of a 22 bp stack: two equal pieces, each fitted alone.
    let mut grid = Placed::new();
    for (s, e) in [(0usize, 11usize), (11, 22)] {
        let (at, _) = stack_atoms(&seg[s..e], &sites, &seq, &lib, false).expect("legacy");
        grid.extend(at);
    }
    let mut worst = 0.0f64;
    for (nt, r) in &grid {
        let other = chained.get(nt).expect("the same nucleotides");
        for (name, v) in r {
            let w = atom(other, name).expect("the same atoms");
            worst = worst.max(dist(*v, *w));
        }
    }
    // A straight stack has nothing for either path to bend, so they agree to
    // within the joint fit's own convergence: 0.25 A is a quarter of the 0.9 A
    // footing offset production carries and a fortieth of a base-pair rise.
    assert!(worst < 0.25, "straight-stack placements differ by {worst:.3} A");
}

#[test]
fn the_screw_rise_reads_a_form_on_an_ideal_duplex_and_is_local() {
    // Coarse sites taken from an ideal duplex's own C1' atoms: the local screw
    // rise must read A-form at every step.
    let (seg, sites, _seq) = arc_sites(22, 0.0, 0.0);
    let (med, p90, max, excess) = screw_rise_stats(&seg, &sites);
    // The sites are C1' rather than base-pair centres, so the screw rise they
    // give is A-form to within the footing offset's own effect on the fit.
    for (name, v) in [("median", med), ("p90", p90), ("max", max)] {
        assert!(
            (v - bnd::RISE_ANG).abs() < 0.10,
            "{name} screw rise {v:.3} A is not A-form ({:.2})",
            bnd::RISE_ANG
        );
    }
    assert!(excess.abs() < 22.0 * 0.10, "arc excess {excess:.3} A on an ideal duplex");

    // Locality: displacing ONE pair must not move the rise reported at steps
    // three or more pairs away. A windowed estimator would smear it across the
    // whole window, which is why that estimator was removed.
    let base = screw_steps(&seg, &sites);
    let mut moved = sites.clone();
    for nt in [seg[11].0, seg[11].1] {
        moved[nt] = [moved[nt][0], moved[nt][1], moved[nt][2] + 1.5];
    }
    let after = screw_steps(&seg, &moved);
    for k in 0..base.len() {
        // Step k spans pairs k..k+2, so it sees pair 11 only for k in 9..=11.
        if (9..=11).contains(&k) {
            continue;
        }
        assert!(
            (base[k].0 - after[k].0).abs() < 1e-9,
            "step {k} changed by {:.6} A after a displacement 3+ pairs away",
            (base[k].0 - after[k].0).abs()
        );
    }
}

#[test]
fn a_graft_places_its_free_residues_and_replaces_only_those_it_names() {
    // Three sites moved rigidly by a translation: the graft's atoms follow. Residue 1 was
    // placed earlier: kept unless named in `replace`.
    let at = |x: f64| vec![("P".to_string(), [x, 0.0, 0.0]), ("C1'".to_string(), [x, 1.0, 0.0])];
    let frame: Vec<Vec3> = vec![[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [0.0, 5.0, 0.0]];
    let now: Vec<Vec3> = frame.iter().map(|v| [v[0] + 10.0, v[1], v[2]]).collect();
    let mut g = Graft {
        frame_sites: vec![0, 1, 2],
        frame_at_ang: frame,
        residues: vec![(0, at(0.0)), (1, at(5.0)), (2, at(0.5))],
        replace: Vec::new(),
    };
    let mut placed = Placed::new();
    placed.insert(1, at(99.0));
    let got = place_graft(&g, &placed, &now);
    assert_eq!(got.keys().copied().collect::<Vec<_>>(), [0, 2]);
    assert!((got[&0][0].1[0] - 10.0).abs() < 1e-9 && (got[&2][1].1[1] - 1.0).abs() < 1e-9);
    g.replace = vec![1];
    let got = place_graft(&g, &placed, &now);
    assert_eq!(got.keys().copied().collect::<Vec<_>>(), [0, 1, 2]);
    assert!((got[&1][0].1[0] - 15.0).abs() < 1e-9);
}

#[test]
fn a_base_is_read_from_its_atoms_and_retyped_on_its_own_glycosidic_frame() {
    let lib = crate::residues::rnalib().expect("library");
    for b in ['A', 'C', 'G', 'U'] {
        assert_eq!(base_of(&crate::residues::monomer_primed(&lib, b).expect("monomer")), Some(b));
    }
    // A G turned by 90 degrees about its C1'-N9 bond, then retyped to U: the sugar and backbone
    // are untouched and the new ring lies on the old ring's plane and side.
    let g = crate::residues::monomer_primed(&lib, 'G').expect("G");
    let at = |r: &Residue, n: &str| r.iter().find(|(a, _)| a == n).map(|(_, v)| *v).expect(n);
    let u = retype_in_frame(&g, 'U', &lib);
    assert_eq!(base_of(&u), Some('U'));
    for n in ["P", "O5'", "C1'", "C2'", "O2'", "O3'"] {
        assert_eq!(at(&u, n), at(&g, n), "{n} moved");
    }
    let d = |x: Vec3, y: Vec3| {
        ((x[0] - y[0]).powi(2) + (x[1] - y[1]).powi(2) + (x[2] - y[2]).powi(2)).sqrt()
    };
    assert!(d(at(&u, "N1"), at(&g, "N9")) < 0.1, "glycosidic N on the old one");
    assert!(
        d(at(&u, "C2"), at(&g, "C4")) < 0.4 && d(at(&u, "C6"), at(&g, "C8")) < 0.4,
        "ring on the old ring's side"
    );
    assert_eq!(retype_in_frame(&g, 'G', &lib), g, "same base: unchanged");
    // The phosphate oxygens stay the residue's, in either spelling, and none is added.
    let names = |r: &Residue| r.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>();
    for n in ["O1P", "O2P"] {
        assert_eq!(at(&u, n), at(&g, n), "{n} moved");
    }
    assert!(!names(&u).iter().any(|n| n == "OP1" || n == "OP2"));
    let dep: Residue =
        g.iter().map(|(n, v)| (n.replace("O1P", "OP1").replace("O2P", "OP2"), *v)).collect();
    let u2 = retype_in_frame(&dep, 'U', &lib);
    assert_eq!(at(&u2, "OP1"), at(&g, "O1P"));
    assert!(!names(&u2).iter().any(|n| n == "O1P" || n == "O2P"), "{:?}", names(&u2));
    assert_eq!(names(&u2).len(), names(&u).len(), "one phosphate, one base");
}

#[test]
fn a_rigid_motion_leaves_no_fit_residual_and_a_reshaping_does() {
    let a: Vec<Vec3> = vec![[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [0.0, 4.0, 0.0], [1.0, 1.0, 3.0]];
    let b: Vec<Vec3> = a.iter().map(|v| [-v[1] + 2.0, v[0] - 7.0, v[2] + 1.0]).collect();
    assert!(fit_residual(&a, &b) < 1e-9);
    let mut c = b.clone();
    c[3][2] += 4.0;
    assert!(fit_residual(&a, &c) > SOURCE_FIT_TOL_ANG);
    assert!(fit_residual(&a[..2], &b[..2]).is_infinite());
}
