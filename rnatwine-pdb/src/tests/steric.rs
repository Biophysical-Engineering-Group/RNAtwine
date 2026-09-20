use super::*;
use rnatwine_core::model::StrandSource;

/// A residue holding one atom per name at the given points.
fn res(atoms: &[(&str, [f64; 3])]) -> Residue {
    atoms.iter().map(|(n, v)| ((*n).to_string(), *v)).collect()
}

/// `n` residues, each one C1' atom, spaced `step` Angstrom along x.
fn chain(n: usize, step: f64) -> Vec<Option<Residue>> {
    (0..n).map(|k| Some(res(&[("C1'", [step * k as f64, 0.0, 0.0])]))).collect()
}

/// Every eligible pair by brute force: the definition the grid has to reproduce.
fn brute(atoms: &[Option<Residue>]) -> (usize, usize, f64) {
    let mut flat: Vec<(usize, Vec3)> = Vec::new();
    for (i, r) in atoms.iter().enumerate() {
        for (n, v) in r.iter().flat_map(|r| r.iter()) {
            if !is_hydrogen(n) {
                flat.push((i, *v));
            }
        }
    }
    let (mut near, mut severe, mut closest) = (0usize, 0usize, f64::INFINITY);
    for a in 0..flat.len() {
        for b in (a + 1)..flat.len() {
            if flat[a].0.abs_diff(flat[b].0) <= CONTACT_SKIP_SEQ {
                continue;
            }
            let (p, q) = (flat[a].1, flat[b].1);
            let d = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
            if d < CONTACT_SEARCH_ANG {
                closest = closest.min(d);
            }
            if d < CONTACT_NEAR_ANG {
                near += 1;
                if d < CONTACT_SEVERE_ANG {
                    severe += 1;
                }
            }
        }
    }
    (near, severe, closest)
}

#[test]
fn a_pair_lands_in_the_band_its_separation_puts_it_in() {
    // Residues 0 and 2, so the sequence exemption does not apply.
    for (sep, near, severe) in [(2.5_f64, 1, 0), (2.1, 1, 1), (2.7, 0, 0)] {
        let atoms = vec![
            Some(res(&[("C1'", [0.0, 0.0, 0.0])])),
            None,
            Some(res(&[("C1'", [sep, 0.0, 0.0])])),
        ];
        let roles = vec![Role::Helix; 3];
        let r = contacts(&atoms, &roles, &Strands::single(atoms.len()));
        assert_eq!((r.n_near, r.n_severe), (near, severe), "separation {sep}");
        assert!((r.closest_ang - sep).abs() < 1e-9, "closest {} at {sep}", r.closest_ang);
    }
}

#[test]
fn the_same_residue_and_its_neighbour_are_exempt_but_the_next_one_is_not() {
    // Three residues 1.6 A apart: 0-1 and 1-2 are exempt steps, 0-2 is 3.2 A and clean.
    let atoms = chain(3, 1.6);
    let roles = vec![Role::Helix; 3];
    assert_eq!(contacts(&atoms, &roles, &Strands::single(atoms.len())).n_near, 0);
    // Two atoms inside ONE residue, 0.5 A apart, are also exempt.
    let one = vec![Some(res(&[("C1'", [0.0, 0.0, 0.0]), ("C2'", [0.5, 0.0, 0.0])]))];
    assert_eq!(contacts(&one, &[Role::Helix], &Strands::single(one.len())).n_near, 0);
    // Residues 0 and 2 at 2.0 A do count.
    let atoms = chain(3, 1.0);
    assert_eq!(contacts(&atoms, &roles, &Strands::single(atoms.len())).n_near, 1);
}

#[test]
fn the_sequence_exemption_stops_at_a_molecule_boundary() {
    // Two residues 1.6 A apart. Numbered consecutively they are an exempt covalent
    // step; put in different molecules they are two bodies overlapping.
    let atoms = chain(2, 1.6);
    let roles = vec![Role::Helix; 2];
    assert_eq!(contacts(&atoms, &roles, &Strands::single(2)).n_near, 0);
    let split = Strands::from_lengths(&[1, 1], StrandSource::Topology).expect("two molecules");
    assert_eq!(contacts(&atoms, &roles, &split).n_near, 1);
}

#[test]
fn hydrogens_are_excluded_under_either_pdb_spelling() {
    let atoms = vec![
        Some(res(&[("H2'", [0.0, 0.0, 0.0]), ("1H5'", [0.1, 0.0, 0.0])])),
        None,
        Some(res(&[("HO2'", [0.2, 0.0, 0.0]), ("C1'", [0.3, 0.0, 0.0])])),
    ];
    let r = contacts(&atoms, &[Role::Helix; 3], &Strands::single(atoms.len()));
    assert_eq!((r.n_atoms, r.n_near), (1, 0), "only the C1' should be measured");
    assert!(is_hydrogen("D2'"), "deuterium counts as hydrogen");
    assert!(!is_hydrogen("O3'") && !is_hydrogen("P"), "heavy atoms must not be excluded");
}

#[test]
fn the_grid_reproduces_the_brute_force_pair_set() {
    // A deterministic pseudo-random cloud dense enough to put many pairs in range and
    // to straddle cell boundaries; the grid is only an optimisation and must agree.
    let mut x = 12_345u64;
    let mut rnd = || {
        x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        ((x >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let atoms: Vec<Option<Residue>> = (0..400)
        .map(|_| {
            let p = [30.0 * rnd(), 30.0 * rnd(), 30.0 * rnd()];
            Some(res(&[
                ("C1'", p),
                ("O2'", [p[0] + 1.4, p[1], p[2]]),
                ("H2'", [p[0], p[1] + 1.0, p[2]]),
            ]))
        })
        .collect();
    let roles = vec![Role::Helix; atoms.len()];
    let r = contacts(&atoms, &roles, &Strands::single(atoms.len()));
    let (near, severe, closest) = brute(&atoms);
    assert_eq!((r.n_near, r.n_severe), (near, severe), "grid vs brute force");
    assert!((r.closest_ang - closest).abs() < 1e-12, "{} vs {closest}", r.closest_ang);
    assert!(near > 50, "the fixture must actually put pairs in range: {near}");
    // The per-pair list is the counts' provenance, and is sorted closest first.
    assert_eq!(r.pairs.len(), r.n_near);
    assert!(r.pairs.windows(2).all(|w| w[0].d_ang <= w[1].d_ang));
    assert_eq!(r.by_role.values().map(|c| c.0).sum::<usize>(), r.n_near);
}

#[test]
fn the_density_is_per_1000_residues() {
    let atoms =
        vec![Some(res(&[("C1'", [0.0, 0.0, 0.0])])), None, Some(res(&[("C1'", [2.0, 0.0, 0.0])]))];
    let r = contacts(&atoms, &[Role::Helix; 3], &Strands::single(atoms.len()));
    assert_eq!(r.n_residues, 2, "an unplaced nucleotide is not a residue");
    assert!((r.near_per_1000() - 500.0).abs() < 1e-9);
    assert!((r.severe_per_1000() - 500.0).abs() < 1e-9);
}

#[test]
fn the_quantile_is_the_linear_convention() {
    // NumPy's default: q = 0.9 on [0, 1, 2, 3] is 2.7, not 3 and not 2.
    let v = [0.0, 1.0, 2.0, 3.0];
    assert!((quantile(&v, 0.9) - 2.7).abs() < 1e-12);
    assert!((quantile(&v, 0.5) - 1.5).abs() < 1e-12);
    assert!((quantile(&v[..1], 0.9) - 0.0).abs() < 1e-12);
    assert!(quantile(&[], 0.5).is_nan());
}

#[test]
fn role_precedence_puts_a_crossover_nucleotide_ahead_of_a_helix_one() {
    // Declaration order is precedence order, and `min` is what `residue_roles` applies.
    let r = Role::all();
    assert_eq!(r[0], Role::Crossover);
    assert_eq!(*r.last().unwrap(), Role::LoopLinker);
    assert_eq!(Role::Helix.min(Role::Crossover), Role::Crossover);
    assert_eq!(Role::Kl.min(Role::Weld), Role::Weld);
    assert!(r.windows(2).all(|w| w[0] < w[1]), "Ord must follow the declaration order");
}
