use super::*;

use rnatwine_core::model::build::{build_case, CaseOptions, RelaxationCase};
use rnatwine_core::model::kl_motif as km;
use rnatwine_core::registry;

#[test]
fn the_motif_table_names_the_chains_the_library_actually_has() {
    let var = crate::residues::library_variants(crate::residues::RNA_LIB_FULL_PDB)
        .expect("library parses");
    for (name, ch, first, n) in KL_MOTIFS {
        let c = var.get(&ch).unwrap_or_else(|| panic!("{name}: chain {ch} is not in the library"));
        let last = first + n - 1;
        for rn in first..=last {
            assert!(
                c.contains_key(&i32::try_from(rn).expect("small")),
                "{name}: chain {ch} has no residue {rn}"
            );
        }
    }
}

#[test]
fn the_kl_unit_first_residue_is_inside_chain_k() {
    let var = crate::residues::library_variants(crate::residues::RNA_LIB_FULL_PDB)
        .expect("library parses");
    let k = &var[&KL_UNIT_CHAIN];
    assert!(k.contains_key(&KL_UNIT_FIRST_RES));
    // 9-nt halves start at residue 3 and must not run off the end of the
    // chain: `kl_unit_runs` boundaries depend on this.
    let rns: Vec<i32> = k.keys().copied().collect();
    let k0 = rns.iter().position(|&r| r == KL_UNIT_FIRST_RES).expect("found");
    assert!(rns.len() - k0 >= 9, "chain K must hold a 9-nt half from residue {KL_UNIT_FIRST_RES}");
}

/// The nine C1' of the library unit, residue [`KL_UNIT_FIRST_RES`] onward.
fn unit_c1() -> Vec<Vec3> {
    let var = crate::residues::library_variants(crate::residues::RNA_LIB_FULL_PDB)
        .expect("library parses");
    let k = &var[&KL_UNIT_CHAIN];
    (KL_UNIT_FIRST_RES..=KL_UNIT_LOOP_FIRST_RES + KL_UNIT_LOOP_NT)
        .map(|rn| *atom(k[&rn].values().next().expect("a variant"), "C1'").expect("C1'"))
        .collect()
}

/// Kabsch RMSD of two equal-length C1' sets, Angstrom.
fn fit_rmsd(a: &[Vec3], b: &[Vec3]) -> f64 {
    let (r, t, rms) = kabsch(a, b);
    let _ = (r, t);
    rms
}

#[test]
fn the_library_unit_is_the_deposited_motifs_own_half_at_the_registered_offsets() {
    // The motif's strand I half, 5'->3': two 5' flanks, the six loop sites, the 3'
    // flank. C1' footing, nm -> Angstrom.
    let ang = |p: [f64; 3]| -> Vec3 { [p[0] * 10.0, p[1] * 10.0, p[2] * 10.0] };
    let mut half: Vec<Vec3> = Vec::with_capacity(9);
    half.push(ang(km::KL_MOTIF_FLANK_C1_SITES_NM[km::FLANK_I_5.0 - km::N_SITES]));
    half.push(ang(km::KL_MOTIF_FLANK_C1_SITES_NM[km::FLANK_I_5.1 - km::N_SITES]));
    for k in 0..km::N_BP {
        half.push(ang(km::KL_MOTIF_C1_SITES_NM[k]));
    }
    half.push(ang(km::KL_MOTIF_FLANK_C1_SITES_NM[km::FLANK_I_3 - km::N_SITES]));

    let unit = unit_c1();
    assert_eq!(unit.len(), half.len());
    let at_register = fit_rmsd(&unit, &half);
    // Sliding the six loop nucleotides onto the library's first six residues - what a
    // run that carries no 5' flank gets without the motif register - is the register
    // this test exists to exclude.
    let slid = fit_rmsd(&unit[..km::N_BP], &half[2..2 + km::N_BP]);
    assert!(at_register < 1.0, "unit vs deposited half {at_register:.2} A at the register");
    assert!(
        slid > 3.0 * at_register,
        "the two-residue slide must be clearly worse: {slid:.2} A against {at_register:.2} A"
    );
}

#[test]
fn the_export_default_places_flanks_from_the_motif_and_the_legacy_recipe_does_not() {
    assert!(crate::ExportOptions::default().kl_flank_motif);
    assert!(!crate::ExportOptions::legacy_python().kl_flank_motif);
}

/// Every registry design, built at the adopted case options.
fn cases() -> Vec<(String, RelaxationCase)> {
    let Some(r) = registry::from_env() else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for name in r.names() {
        let d = r.get(name).expect("named");
        let (dat, forces, txt) = d.triple();
        let mut opts = CaseOptions::default();
        if let Some((rd, rt)) = r.reference_for(name) {
            opts = opts.with_reference(rd, rt);
        }
        if let Ok(c) = build_case(&dat, &forces, &txt, &opts) {
            out.push((name.to_string(), c));
        }
    }
    out
}

/// Angstrom coordinates and an all-A sequence for a case: the backbone the register
/// tests read is variant-independent.
fn built(case: &RelaxationCase) -> (Vec<Vec3>, Vec<char>) {
    let p: Vec<Vec3> =
        case.pos_built.rows().map(|v| [v[0] * 10.0, v[1] * 10.0, v[2] * 10.0]).collect();
    let n = p.len();
    (p, vec!['A'; n])
}

#[test]
fn the_motif_register_is_one_contiguous_run_on_the_library_loop_residues() {
    let cs = cases();
    if cs.is_empty() {
        eprintln!("{}", registry::skip_notice("the motif register"));
        return;
    }
    for (name, case) in &cs {
        for (key, halves) in kl_motif_register(case) {
            for half in &halves {
                let loop_res: Vec<i32> = (0..km::N_BP)
                    .map(|k| KL_UNIT_LOOP_FIRST_RES + i32::try_from(k).expect("small"))
                    .collect();
                let got: Vec<i32> =
                    half.iter().map(|&(rn, _)| rn).filter(|rn| loop_res.contains(rn)).collect();
                assert_eq!(
                    got, loop_res,
                    "{name} {key}: the six loop sites must be residues {loop_res:?}"
                );
                for w in half.windows(2) {
                    assert_eq!(
                        w[1].0,
                        w[0].0 + 1,
                        "{name} {key}: library residues must be consecutive"
                    );
                    assert_eq!(
                        w[1].1,
                        w[0].1 + 1,
                        "{name} {key}: unit nucleotides must be consecutive"
                    );
                }
                for &(rn, _) in half {
                    assert!(
                        (KL_UNIT_FIRST_RES..=KL_UNIT_LOOP_FIRST_RES + KL_UNIT_LOOP_NT)
                            .contains(&rn),
                        "{name} {key}: residue {rn} is outside the unit span"
                    );
                }
            }
        }
    }
}

/// The library C1'-C1' step between two unit residues, Angstrom.
fn unit_step(unit: &[Vec3], a: i32, b: i32) -> f64 {
    dist(
        unit[usize::try_from(a - KL_UNIT_FIRST_RES).expect("in span")],
        unit[usize::try_from(b - KL_UNIT_FIRST_RES).expect("in span")],
    )
}

/// Every loop of a case with its motif register and its per-flag placement, skipping
/// loops the formed/open gate rejected on the coordinates used.
fn placements(
    case: &RelaxationCase,
    on: bool,
) -> (BTreeMap<String, [HalfSites; 2]>, Placed, Vec<Vec3>) {
    let variants = crate::residues::library_variants(crate::residues::RNA_LIB_FULL_PDB)
        .expect("library parses");
    let (pos, seq) = built(case);
    let (placed, rep) = place_kl_rigid(case, &pos, &seq, &variants, false, on);
    let open: BTreeSet<String> =
        rep.iter().filter(|r| r.skipped_gap_ang.is_some()).map(|r| r.key.clone()).collect();
    let mut reg = kl_motif_register(case);
    reg.retain(|k, _| !open.contains(k));
    (reg, placed, pos)
}

#[test]
fn a_motif_registered_flank_is_placed_from_the_library_unit_when_the_flag_is_on() {
    let cs = cases();
    if cs.is_empty() {
        eprintln!("{}", registry::skip_notice("motif-registered flank placement"));
        return;
    }
    let unit = unit_c1();
    let mut n_flanks = 0usize;
    for (name, case) in &cs {
        let (reg, placed, _) = placements(case, true);
        for (key, halves) in &reg {
            for half in halves {
                for w in half.windows(2) {
                    let (ra, na) = w[0];
                    let (rb, nb) = w[1];
                    // Provenance: the placed pair sits at the library's own step for the
                    // residues the motif register gave them, which a monomer dropped on
                    // the coarse site by the linker path cannot reproduce.
                    let want = unit_step(&unit, ra, rb);
                    let got = dist(
                        *atom(
                            placed.get(&na).unwrap_or_else(|| panic!("{name} {key}: nt {na}")),
                            "C1'",
                        )
                        .expect("C1'"),
                        *atom(
                            placed.get(&nb).unwrap_or_else(|| panic!("{name} {key}: nt {nb}")),
                            "C1'",
                        )
                        .expect("C1'"),
                    );
                    assert!(
                        (got - want).abs() < 1e-6,
                        "{name} {key}: nt {na}-{nb} C1'-C1' {got:.4} A, library {want:.4} A"
                    );
                }
                n_flanks += half.len() - km::N_BP;
            }
        }
    }
    assert!(n_flanks > 0, "no design in the registry carries a caged flank");
}

#[test]
fn the_legacy_register_slides_a_half_without_5_prime_flanks_along_the_unit() {
    let cs = cases();
    if cs.is_empty() {
        eprintln!("{}", registry::skip_notice("the legacy register"));
        return;
    }
    let unit = unit_c1();
    let mut n_checked = 0usize;
    for (name, case) in &cs {
        let (reg, placed, pos) = placements(case, false);
        for (key, halves) in &reg {
            // A half the motif register gave no 5' flank: its detected run is the six
            // loop nucleotides alone, so the run order puts the library's 5' flank
            // residues on loop nucleotides.
            for half in halves.iter().filter(|h| h[0].0 == KL_UNIT_LOOP_FIRST_RES) {
                let (_, na) = half[0];
                let (_, nb) = half[1];
                let Some((ra, rb)) = placed.get(&na).zip(placed.get(&nb)) else {
                    // The reference half was itself short, so these nucleotides were
                    // never in the unit and reached the PDB from the linker path.
                    continue;
                };
                let got = dist(*atom(ra, "C1'").expect("C1'"), *atom(rb, "C1'").expect("C1'"));
                let slid = unit_step(&unit, KL_UNIT_FIRST_RES, KL_UNIT_FIRST_RES + 1);
                let at_register =
                    unit_step(&unit, KL_UNIT_LOOP_FIRST_RES, KL_UNIT_LOOP_FIRST_RES + 1);
                assert!(
                    (got - slid).abs() < 1e-6,
                    "{name} {key}: legacy nt {na}-{nb} C1'-C1' {got:.4} A, run order {slid:.4} A"
                );
                assert!(
                    (slid - at_register).abs() > 0.1,
                    "the two registers must differ measurably at this step"
                );
                n_checked += 1;
            }
        }
        let _ = pos;
    }
    if n_checked == 0 {
        eprintln!("no design in the registry carries a half without 5' flanks");
    }
}

#[test]
fn a_flank_the_coarse_motif_did_not_cage_is_left_to_the_passes_after_the_unit() {
    let cs = cases();
    if cs.is_empty() {
        eprintln!("{}", registry::skip_notice("uncaged flank handling"));
        return;
    }
    let mut n_uncaged = 0usize;
    for (name, case) in &cs {
        let (reg, placed, pos) = placements(case, true);
        if reg.is_empty() {
            continue;
        }
        let caged: BTreeSet<usize> = reg.values().flatten().flatten().map(|&(_, nt)| nt).collect();
        let core: BTreeSet<usize> = case
            .kissing_loops
            .iter()
            .flat_map(|kl| kl.pairs.iter())
            .flat_map(|&(a, b)| [a, b])
            .collect();
        for run in kl_unit_runs(case, &pos) {
            for nt in run {
                if caged.contains(&nt) || core.contains(&nt) {
                    continue;
                }
                // Outside the deposited context the library unit has no geometry for
                // this nucleotide, so the unit must not claim it - deliberately, so the
                // hairpin motif pass and then the linker can.
                assert!(
                    !placed.contains_key(&nt),
                    "{name}: nt {nt} is an uncaged flank and must not come from the unit"
                );
                n_uncaged += 1;
            }
        }
    }
    if n_uncaged == 0 {
        eprintln!("no design in the registry carries an uncaged flank");
    }
}

#[test]
fn a_design_with_no_kissing_loops_exports_the_same_either_way() {
    let cs = cases();
    let Some((name, case)) = cs.first() else {
        eprintln!("{}", registry::skip_notice("the no-loop export"));
        return;
    };
    let mut bare = case.clone();
    bare.kissing_loops.clear();
    assert!(kl_motif_register(&bare).is_empty());
    let (pos, seq) = built(&bare);
    let on = crate::export::export(&bare, &pos, &seq, &crate::ExportOptions::default());
    let off = crate::export::export(
        &bare,
        &pos,
        &seq,
        &crate::ExportOptions { kl_flank_motif: false, ..crate::ExportOptions::default() },
    );
    let (on, mut off) = (on.expect("export"), off.expect("export"));
    assert_eq!(on.0, off.0, "{name} without loops: the flag must not move an atom");
    // The report carries the stage wall clock, which is not part of what the flag
    // decides and never repeats between two runs; everything else must match.
    let mut on = on;
    on.1.timings = crate::export::ExportTimings::default();
    off.1.timings = crate::export::ExportTimings::default();
    on.1.relief.setup_ms = 0.0;
    off.1.relief.setup_ms = 0.0;
    on.1.relief.total_ms = 0.0;
    off.1.relief.total_ms = 0.0;
    for r in on.1.relief.rounds.iter_mut().chain(off.1.relief.rounds.iter_mut()) {
        (r.pairs_ms, r.energy_ms, r.minimize_ms) = (0.0, 0.0, 0.0);
    }
    assert_eq!(on.1, off.1, "{name} without loops: the flag must not move the report");
}
