use super::*;
use rnatwine_core::analysis::helixfit::kabsch;

use crate::residues::{monomer_primed, rnalib};

// ── the deposit fixture: one crossover cut from PDB 7PTQ chain C ──────────────
// Residue 319 (G) is nucleotide `i`, the 3' side of the first helix (C2'-endo,
// alpha(i+1) g-, the F2 family); residue 320 (C) is `i+1`. Residue 318 supplies the
// C3'/O3' that residue 319's own 5'-phosphate hangs from. Heavy atoms only.

/// PDB 7PTQ chain C residue 318: the C3'/O3' the 5'-phosphate of residue 319 hangs from.
const FIXTURE_PREV: &[(&str, [f64; 3])] =
    &[("C3'", [162.407, 190.257, 174.058]), ("O3'", [161.720, 189.824, 175.215])];
/// PDB 7PTQ chain C residue 319 (G), heavy atoms.
const FIXTURE_I: &[(&str, [f64; 3])] = &[
    ("P", [162.510, 189.522, 176.576]),
    ("OP1", [161.491, 189.078, 177.556]),
    ("OP2", [163.391, 190.667, 176.910]),
    ("O5'", [163.410, 188.260, 176.223]),
    ("C5'", [162.862, 186.954, 176.297]),
    ("C4'", [163.891, 185.890, 176.025]),
    ("O4'", [164.749, 186.317, 174.934]),
    ("C3'", [164.821, 185.583, 177.190]),
    ("O3'", [165.191, 184.210, 177.150]),
    ("C2'", [166.037, 186.429, 176.866]),
    ("O2'", [167.232, 186.003, 177.484]),
    ("C1'", [166.092, 186.273, 175.358]),
    ("N9", [166.852, 187.312, 174.675]),
    ("C8", [166.511, 188.621, 174.498]),
    ("N7", [167.405, 189.299, 173.845]),
    ("C5", [168.388, 188.369, 173.587]),
    ("C6", [169.602, 188.532, 172.911]),
    ("O6", [170.047, 189.559, 172.400]),
    ("N1", [170.314, 187.351, 172.860]),
    ("C2", [169.899, 186.171, 173.397]),
    ("N2", [170.739, 185.153, 173.232]),
    ("N3", [168.763, 185.993, 174.035]),
    ("C4", [168.067, 187.137, 174.085]),
];
/// PDB 7PTQ chain C residue 320 (C), heavy atoms.
const FIXTURE_J: &[(&str, [f64; 3])] = &[
    ("P", [164.259, 183.108, 177.837]),
    ("OP1", [164.434, 181.813, 177.141]),
    ("OP2", [162.918, 183.718, 177.980]),
    ("O5'", [164.900, 182.924, 179.275]),
    ("C5'", [166.301, 182.781, 179.429]),
    ("C4'", [166.632, 181.839, 180.554]),
    ("O4'", [165.888, 182.212, 181.740]),
    ("C3'", [166.267, 180.391, 180.313]),
    ("O3'", [167.279, 179.727, 179.580]),
    ("C2'", [166.079, 179.848, 181.722]),
    ("O2'", [167.328, 179.506, 182.301]),
    ("C1'", [165.520, 181.065, 182.462]),
    ("N1", [164.050, 181.063, 182.607]),
    ("C2", [163.413, 179.989, 183.200]),
    ("O2", [164.099, 179.033, 183.563]),
    ("N3", [162.075, 180.000, 183.341]),
    ("C4", [161.383, 181.052, 182.932]),
    ("N4", [160.065, 181.036, 183.091]),
    ("C5", [162.008, 182.173, 182.345]),
    ("C6", [163.331, 182.139, 182.210]),
];

fn residue(rows: &[(&str, [f64; 3])]) -> Residue {
    rows.iter().map(|(n, v)| ((*n).to_string(), *v)).collect()
}

fn base_atoms(r: &Residue) -> Vec<(String, Vec3)> {
    r.iter().filter(|(n, _)| !SUGAR_PHOSPHATE.contains(&n.as_str())).cloned().collect()
}

/// The exporter's starting pose: the library A-form monomer superposed on the
/// residue's base atoms, so the base, glycosidic bond and C1' are the deposit's and
/// the sugar-phosphate is the ideal A-form one (an open linkage).
fn aform_on_base(dep: &Residue, base: char) -> Residue {
    let lib = rnalib().expect("library");
    let mono = monomer_primed(&lib, base).expect("monomer");
    let names: Vec<String> = base_atoms(dep)
        .into_iter()
        .map(|(n, _)| n)
        .filter(|n| atom(&mono, n).is_some())
        .chain(std::iter::once("C1'".to_string()))
        .collect();
    assert!(names.len() >= 6, "base atoms in common: {names:?}");
    let p: Vec<Vec3> = names.iter().map(|n| *atom(&mono, n).unwrap()).collect();
    let q: Vec<Vec3> = names.iter().map(|n| *atom(dep, n).unwrap()).collect();
    let (r, t, rms) = kabsch(&p, &q);
    assert!(rms < 0.35, "base superposition rms {rms:.3} A");
    let mv = |v: Vec3| -> Vec3 {
        [
            r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2] + t[0],
            r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2] + t[1],
            r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2] + t[2],
        ]
    };
    let mut out: Residue = Vec::new();
    for (n, v) in dep {
        if SUGAR_PHOSPHATE.contains(&n.as_str()) && n != "C1'" {
            // Sugar-phosphate from the monomer; the deposit's OP1/OP2 names are kept.
            let lib_name = match n.as_str() {
                "OP1" => "O1P",
                "OP2" => "O2P",
                other => other,
            };
            let src =
                atom(&mono, lib_name).or_else(|| atom(&mono, n)).unwrap_or_else(|| panic!("{n}"));
            out.push((n.clone(), mv(*src)));
        } else {
            out.push((n.clone(), *v));
        }
    }
    out
}

fn targets() -> InternalTargets {
    let lib = rnalib().expect("library");
    InternalTargets::from_monomer(&monomer_primed(&lib, 'G').expect("G")).expect("targets")
}

#[test]
fn the_internal_targets_come_from_the_monomer_with_the_sugar_handedness() {
    let t = targets();
    assert_eq!(t.bonds.len(), INTRA_BONDS.len());
    assert_eq!(t.angles.len(), INTRA_ANGLES.len());
    // The A-form monomer's bonds are chemically sane and its four sugar
    // stereocentres carry the signs of a D-ribose.
    for ((a, b), l) in &t.bonds {
        assert!((1.35..1.65).contains(l), "{a}-{b} = {l}");
    }
    assert!(
        t.chiral[0] > 0.0 && t.chiral[1] < 0.0 && t.chiral[2] < 0.0 && t.chiral[3] > 0.0,
        "{:?}",
        t.chiral
    );
    assert!((t.n_c1_c2_deg - 113.7).abs() < 1.0, "{}", t.n_c1_c2_deg);
}

#[test]
fn the_fixture_is_a_closed_deposit_crossover_in_the_f2_family() {
    let (ri, rj) = (residue(FIXTURE_I), residue(FIXTURE_J));
    let prev = residue(FIXTURE_PREV);
    assert!((dist(*atom(&ri, "O3'").unwrap(), *atom(&rj, "P").unwrap()) - 1.60).abs() < 0.05);
    assert!((dist(*atom(&prev, "O3'").unwrap(), *atom(&ri, "P").unwrap()) - 1.60).abs() < 0.05);
    let c1 = dist(*atom(&ri, "C1'").unwrap(), *atom(&rj, "C1'").unwrap());
    assert!((c1 - 8.83).abs() < 0.05, "C1'-C1' {c1}");
    let t = step_torsions(&ri, &rj).unwrap();
    // delta(i) is C2'-endo and alpha(i+1) is g-: the F2 family, within 1 sd on both.
    assert!((t[0] - 148.0).abs() < 1.0, "delta_i {}", t[0]);
    assert!((t[3] + 46.1).abs() < 1.0, "alpha_j {}", t[3]);
    let f2 = &FAMILIES[1];
    assert!(wrap_deg(t[0] - f2.delta_i.0).abs() < f2.delta_i.1);
    assert!(wrap_deg(t[3] - f2.alpha_j.0).abs() < f2.alpha_j.1);
}

#[test]
fn the_deposit_crossover_is_closed_from_an_a_form_start_into_its_family() {
    let (dep_i, dep_j) = (residue(FIXTURE_I), residue(FIXTURE_J));
    let prev = residue(FIXTURE_PREV);
    let (ri, rj) = (aform_on_base(&dep_i, 'G'), aform_on_base(&dep_j, 'C'));
    // The start carries the deposit's bases to the atom and A-form sugars: delta(i)
    // is C3'-endo, 60 deg and three family sd from the deposit's C2'-endo value. (On
    // this deposit's base placement the A-form sugars already bring O3'-P close; the
    // exporter's coarse geometry does not, which is what the export tests measure.)
    let start = step_torsions(&ri, &rj).unwrap();
    assert!(start[0] < 100.0, "A-form start delta_i {:.0}", start[0]);
    let open = dist(*atom(&ri, "O3'").unwrap(), *atom(&rj, "P").unwrap());
    for (n, v) in base_atoms(&dep_i) {
        assert_eq!(*atom(&ri, &n).unwrap(), v);
    }

    let fit = fit_step(&ri, &rj, Some(&prev), None, &[], &targets()).expect("fit runs");
    assert!((fit.o3p - BOND_TARGET_ANG).abs() <= BOND_TOL_ANG, "O3'-P after fit {:.3} A", fit.o3p);
    assert!(fit.angle_max_deg <= UNIT_ANGLE_MAX_DEG, "worst angle {:.1} deg", fit.angle_max_deg);
    assert!(
        fit.min_contact >= UNIT_CLASH_ANG,
        "contact {:.2} A: {}",
        fit.min_contact,
        fit.contact_pair
    );

    // Every one of the seven torsions lands inside the chosen family (2.5 circular sd).
    let fam = FAMILIES.iter().find(|f| f.name == fit.family).expect("a library family");
    for ((name, t), (mean, sd)) in
        TORSION_NAMES.iter().zip(fit.torsions.iter()).zip(fam.stats().iter())
    {
        let z = wrap_deg(t - mean).abs() / sd;
        assert!(z <= 2.5, "{name} = {t:.0} deg is {z:.1} sd from the {} mean {mean:.0}", fam.name);
    }
    // The prior is soft (UNIT_TORSION_WEIGHT = 1): on a start that already nearly
    // closes it does not by itself drive the pucker to C2'-endo — delta(i) is reported
    // rather than asserted. On the exporter's open coarse geometry, where the closure
    // demands it, most crossovers do go C2'-endo (docs/pdb_export.md).

    // How far the rebuilt sugar-phosphate sits from the deposit's own atoms: the fit
    // is a restrained closure, not a copy, so this is reported and bounded loosely.
    let mut ss = 0.0;
    let mut n = 0;
    for (side, name, v) in &fit.moved {
        let dep = if *side == Side::I { &dep_i } else { &dep_j };
        if let Some(d) = atom(dep, name) {
            let dd = dist(*v, *d);
            ss += dd * dd;
            n += 1;
        }
    }
    let rmsd = (ss / f64::from(n)).sqrt();
    println!("fixture: start O3'-P {open:.2} A, delta_i {:.0} -> {:.0} deg; family {}, O3'-P {:.3} A, moved-atom rmsd vs deposit {rmsd:.2} A, angle rms {:.1} deg, {} evaluations", start[0], fit.torsions[0], fit.family, fit.o3p, fit.angle_rms_deg, fit.nfev);
    assert!(rmsd < 2.0, "moved atoms {rmsd:.2} A from the deposit backbone");
}

#[test]
fn the_fit_is_deterministic() {
    let (ri, rj) =
        (aform_on_base(&residue(FIXTURE_I), 'G'), aform_on_base(&residue(FIXTURE_J), 'C'));
    let prev = residue(FIXTURE_PREV);
    let t = targets();
    let a = fit_step(&ri, &rj, Some(&prev), None, &[], &t).unwrap();
    let b = fit_step(&ri, &rj, Some(&prev), None, &[], &t).unwrap();
    assert_eq!(a.moved, b.moved, "two runs must be bit-identical");
    assert_eq!(a.objective.to_bits(), b.objective.to_bits());
}

#[test]
fn a_placed_atom_where_the_phosphate_must_go_is_a_clash_the_driver_rejects() {
    let (dep_i, dep_j) = (residue(FIXTURE_I), residue(FIXTURE_J));
    let (ri, rj) = (aform_on_base(&dep_i, 'G'), aform_on_base(&dep_j, 'C'));
    let prev = residue(FIXTURE_PREV);
    let t = targets();
    // Occupy the space the fit wants: plant foreign atoms at every position the
    // unobstructed fit moves an atom to. The obstructed fit must then either clash
    // or fail to close — the condition under which the driver leaves the step to the
    // phosphate rotation.
    let free = fit_step(&ri, &rj, Some(&prev), None, &[], &t).expect("fit runs");
    let planted: Vec<(String, Vec3)> =
        free.moved.iter().map(|(_, n, v)| (format!("nt 999 {n}"), *v)).collect();
    let fit = fit_step(&ri, &rj, Some(&prev), None, &planted, &t).expect("fit runs");
    let accepted = (fit.o3p - BOND_TARGET_ANG).abs() <= BOND_TOL_ANG
        && fit.angle_max_deg <= UNIT_ANGLE_MAX_DEG
        && fit.min_contact >= UNIT_CLASH_ANG;
    assert!(
        !accepted,
        "an occupied pocket must defeat the fit: O3'-P {:.2}, contact {:.2} ({})",
        fit.o3p, fit.min_contact, fit.contact_pair
    );
    let _ = &dep_j;
}

#[test]
fn settle_sorts_unclosed_steps_into_rotation_or_unreachable() {
    let (ri, rj) = (residue(FIXTURE_I), residue(FIXTURE_J));
    let mut placed: Placed = Placed::new();
    placed.insert(10, ri.clone());
    placed.insert(11, rj.clone()); // closed pair: O3'-P 1.60
    let mut open_j = rj;
    set_atom(&mut open_j, "P", [0.0, 0.0, 0.0]);
    placed.insert(20, ri);
    placed.insert(21, open_j); // open pair
    let blank = |nt: usize, method: StepMethod| CrossoverStepRecord {
        nt,
        before: 7.0,
        after_prior: 7.0,
        after: 7.0,
        family: None,
        objective: f64::NAN,
        nfev: 0,
        min_contact: f64::NAN,
        contact_pair: String::new(),
        angle_rms_deg: f64::NAN,
        angle_max_deg: f64::NAN,
        torsions: [f64::NAN; 7],
        method,
        note: String::new(),
    };
    let mut rep = CrossoverUnitReport {
        n_steps: 3,
        n_prior: 1,
        n_rotation: 0,
        n_unreachable: 0,
        records: vec![
            blank(10, StepMethod::Unreachable),
            blank(20, StepMethod::Unreachable),
            blank(30, StepMethod::Prior),
        ],
    };
    settle(&mut rep, &placed);
    assert_eq!(rep.records[0].method, StepMethod::Rotation, "closed by a later pass");
    assert!((rep.records[0].after - 1.60).abs() < 0.05);
    assert_eq!(rep.records[1].method, StepMethod::Unreachable);
    assert_eq!(rep.records[2].method, StepMethod::Prior, "a prior closure is never relabelled");
    assert_eq!((rep.n_prior, rep.n_rotation, rep.n_unreachable), (1, 1, 1));
    assert!(rep.counts_line().contains("closed-by-prior 1 / closed-by-rotation 1 / unreachable 1"));
}

#[test]
fn dihedrals_and_wrapping_behave() {
    let p0 = [1.0, 0.0, 0.0];
    let p1 = [0.0, 0.0, 0.0];
    let p2 = [0.0, 0.0, 1.0];
    assert!((dihedral_deg(p0, p1, p2, [0.0, 1.0, 1.0]).abs() - 90.0).abs() < 1e-9);
    assert!((dihedral_deg(p0, p1, p2, [-1.0, 0.0, 1.0]).abs() - 180.0).abs() < 1e-9);
    assert!((dihedral_deg(p0, p1, p2, [1.0, 0.0, 1.0])).abs() < 1e-9);
    assert!((wrap_deg(350.0) + 10.0).abs() < 1e-12);
    assert!((wrap_deg(-190.0) - 170.0).abs() < 1e-12);
    assert!((wrap_deg(180.0) - 180.0).abs() < 1e-12);
    assert!(
        (signed_volume([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]) - 1.0).abs()
            < 1e-12
    );
}
