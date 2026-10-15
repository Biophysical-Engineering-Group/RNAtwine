use super::*;

use crate::residues::rnalib;

/// The G monomer at residue 0 and a copy of it displaced along x, at residue `at`.
fn two(at: usize, shift: f64) -> (Placed, Vec<char>, BTreeMap<char, Residue>) {
    let lib = rnalib().expect("the monomer library");
    let m = monomer_primed(&lib, 'G').expect("G");
    let mut placed = Placed::new();
    placed.insert(0, m.clone());
    placed.insert(
        at,
        m.iter().map(|(n, v)| (n.clone(), [v[0] + shift, v[1], v[2]])).collect::<Residue>(),
    );
    (placed, vec!['G'; at + 1], lib)
}

/// Closest heavy-atom approach between the two residues of a `two` fixture, Angstrom.
fn closest(placed: &Placed, at: usize) -> f64 {
    let (a, b) = (&placed[&0], &placed[&at]);
    let mut m = f64::INFINITY;
    for (_, p) in a {
        for (_, q) in b {
            m = m.min(
                ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt(),
            );
        }
    }
    m
}

/// The displacement that puts the two residues' closest approach nearest to `want`,
/// searched on a fixed grid so the fixture is reproducible rather than hand-tuned.
fn shift_for(at: usize, want: f64) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for k in 20..200 {
        let s = 0.1 * f64::from(k);
        let d = (closest(&two(at, s).0, at) - want).abs();
        if d < best.0 {
            best = (d, s);
        }
    }
    best.1
}

/// A line of `n` G monomers 6 A apart along x: enough atoms to put the parallel
/// objective over [`RELIEF_PAR_MIN_ATOMS`] for several workers, close enough together
/// to leave a non-empty pair list.
fn line(n: usize) -> (Placed, Vec<char>, BTreeMap<char, Residue>) {
    let lib = rnalib().expect("the monomer library");
    let m = monomer_primed(&lib, 'G').expect("G");
    let mut placed = Placed::new();
    for i in 0..n {
        let s = 6.0 * i as f64;
        placed.insert(i, m.iter().map(|(k, v)| (k.clone(), [v[0] + s, v[1], v[2]])).collect());
    }
    (placed, vec!['G'; n], lib)
}

/// The property the byte-identical export rests on: the parallel objective returns the
/// serial objective's energy and gradient to the bit, for every worker count.
///
/// Bit equality, not a tolerance: the minimizer's path is chaotic in the last bits, so
/// a gradient that agrees to 1e-15 still moves the exported coordinates.
#[test]
fn the_parallel_objective_is_bit_identical_to_the_serial_one() {
    let _g = crate::par::tests_env_guard();
    // Displaced off the placed coordinates so the positional group is active too.
    let (placed, seq, lib) = line(3200);
    let a = flatten(&placed);
    let r = restraints(&a, &seq, &lib, &Strands::single(a.index.len()));
    let exempt = excluded(&r.adj);
    let pairs = pair_list(&a, &exempt);
    let inc = Incidence::build(a.at.len(), &r, &pairs);
    assert!(
        a.at.len() >= 18 * RELIEF_PAR_MIN_ATOMS,
        "{} atoms is too few to reach 18 workers",
        a.at.len()
    );
    assert!(!pairs.is_empty() && !r.bond.is_empty() && !r.angle.is_empty() && !r.chiral.is_empty());
    // Every coordinate displaced by its own amount. A fixture with few distinct
    // deviations is worthless here: two expressions for the same algebra agree on most
    // individual values and only diverge over a spread of them, so a repetitive
    // fixture passes while the real designs do not.
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let x: Vec<f64> =
        a.x.iter()
            .map(|v| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                v + 0.4 * ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5)
            })
            .collect();

    let mut gs = vec![0.0; x.len()];
    let want = energy(&x, &mut gs, &r, &pairs, &a.x0);
    let mut es = vec![0.0; inc.off.3];
    for nt in ["1", "2", "4", "18"] {
        std::env::set_var(crate::par::THREADS_ENV, nt);
        let mut gp = vec![0.0; x.len()];
        let got = energy_par(&x, &mut gp, &r, &pairs, &a.x0, &inc, &mut es);
        for (label, w, g) in
            [("total", want.0, got.0), ("repulsion", want.1, got.1), ("positional", want.2, got.2)]
        {
            assert_eq!(w.to_bits(), g.to_bits(), "{nt} worker(s) moved the {label}: {w} vs {g}");
        }
        let bad = gs.iter().zip(&gp).position(|(w, g)| w.to_bits() != g.to_bits());
        assert!(
            bad.is_none(),
            "{nt} worker(s) moved gradient slot {:?}: {:?} vs {:?}",
            bad,
            bad.map(|k| gs[k]),
            bad.map(|k| gp[k])
        );
    }
    std::env::remove_var(crate::par::THREADS_ENV);
}

#[test]
fn the_gradient_matches_central_differences() {
    // Every group must be active at the test point: the two residues overlap, so the
    // repulsion is on, and the second is displaced, so the link bond is stretched.
    let (placed, seq, lib) = two(1, 3.0);
    let a = flatten(&placed);
    let r = restraints(&a, &seq, &lib, &Strands::single(a.index.len()));
    let exempt = excluded(&r.adj);
    let pairs = pair_list(&a, &exempt);
    assert!(!pairs.is_empty(), "the fixture must put pairs inside the list cutoff");
    assert!(!r.bond.is_empty() && !r.angle.is_empty());

    let mut g = vec![0.0; a.x.len()];
    let (e, rep, pos) = energy(&a.x, &mut g, &r, &pairs, &a.x0);
    assert!(e.is_finite() && rep > 0.0, "E {e} repulsion {rep}");
    assert!(pos.abs() < 1e-12, "at the placed coordinates the positional group is zero: {pos}");

    let h = 1e-6;
    let mut scratch = vec![0.0; a.x.len()];
    let mut checked = 0usize;
    // Every 37th coordinate: a stride that visits all three axes and both residues.
    for k in (0..a.x.len()).step_by(7) {
        let mut x = a.x.clone();
        x[k] += h;
        let up = energy(&x, &mut scratch, &r, &pairs, &a.x0).0;
        x[k] -= 2.0 * h;
        let dn = energy(&x, &mut scratch, &r, &pairs, &a.x0).0;
        let fd = (up - dn) / (2.0 * h);
        let scale = g[k].abs().max(fd.abs()).max(1.0);
        assert!(
            (g[k] - fd).abs() / scale < 1e-5,
            "coordinate {k}: analytic {} vs central difference {fd}",
            g[k]
        );
        checked += 1;
    }
    assert!(checked > 15, "only {checked} coordinates checked");
}

#[test]
fn the_ideal_geometry_comes_off_the_library_and_reaches_the_base() {
    let lib = rnalib().expect("the monomer library");
    let m = monomer_primed(&lib, 'G').expect("G");
    let id = ideal_for(&m);
    // Every bond target is a real bond length and every angle a real angle.
    assert!(id.bonds.iter().all(|(_, _, t)| *t > 1.2 && *t < RELIEF_BOND_MAX_ANG));
    assert!(id.angles.iter().all(|(_, _, _, t)| *t > 80.0 && *t < 145.0));
    // The base ring is covered, or relief could open space by flattening a base.
    let has = |a: &str, b: &str| {
        id.bonds.iter().any(|(x, y, _)| (x == a && y == b) || (x == b && y == a))
    };
    assert!(has("N9", "C8") && has("C4", "C5") && has("N1", "C2"), "the purine ring is restrained");
    assert!(has("C1'", "N9"), "the glycosidic bond is restrained");
    assert!(has("O5'", "P") && has("C3'", "O3'"), "the sugar-phosphate is restrained");
    assert!(
        id.angles.iter().any(|(a, b, c, _)| b == "C1'" && [a.as_str(), c.as_str()].contains(&"N9")),
        "the glycosidic angle is restrained"
    );
}

#[test]
fn the_exemption_reaches_three_bonds_and_stops() {
    let (placed, seq, lib) = two(1, 3.0);
    let a = flatten(&placed);
    let r = restraints(&a, &seq, &lib, &Strands::single(a.index.len()));
    let ex = excluded(&r.adj);
    assert!(ex.windows(2).all(|w| w[0] < w[1]), "the exemption list must be sorted");
    let idx = |i: usize, n: &str| a.index[&i][n];
    let pair = |p: usize, q: usize| (p.min(q) as u32, p.max(q) as u32);
    // 1-2, 1-3 and 1-4 across the covalent link are exempt; 1-5 is not.
    for (x, y) in [(("O3'", 0), ("P", 1)), (("C3'", 0), ("P", 1)), (("C2'", 0), ("P", 1))] {
        let (p, q) = (idx(x.1, x.0), idx(y.1, y.0));
        assert!(ex.binary_search(&pair(p, q)).is_ok(), "{}-{} should be exempt", x.0, y.0);
    }
    let (p, q) = (idx(0, "C1'"), idx(1, "P"));
    assert!(ex.binary_search(&pair(p, q)).is_err(), "C1'(i)-P(i+1) is five bonds apart");
}

#[test]
fn relief_opens_a_severe_contact_without_moving_the_fold_or_breaking_geometry() {
    // Residues 0 and 2, so the pair is not sequence-exempt and the contact measure
    // itself scores it; displaced to put the closest approach at 2.0 A, inside the
    // severe band.
    let at = 2usize;
    let s = shift_for(at, 2.0);
    let (mut placed, seq, lib) = two(at, s);
    let d0 = closest(&placed, at);
    assert!((d0 - 2.0).abs() < 0.15, "the fixture's closest approach is {d0} A");
    let roles = vec![crate::steric::Role::Helix; at + 1];
    let snap = |p: &Placed| (0..=at).map(|i| p.get(&i).cloned()).collect::<Vec<_>>();
    let s1 = Strands::single(placed.len());
    let before = crate::steric::contacts(&snap(&placed), &roles, &s1);
    assert!(before.n_severe > 0, "{}", before.line());

    let rep = relieve(&mut placed, &seq, &lib, &s1);
    let after = crate::steric::contacts(&snap(&placed), &roles, &s1);
    assert!(rep.ran && rep.inverted.1 <= rep.inverted.0, "{}", rep.line());
    assert_eq!(after.n_severe, 0, "severe contacts left: {}", after.line());
    assert_eq!(after.n_near, 0, "contacts left: {}", after.line());
    assert!(rep.bond_worst.1 < 0.05, "worst bond deviation after: {} A", rep.bond_worst.1);
    assert!(rep.angle_worst.1 < 15.0, "worst angle deviation after: {} deg", rep.angle_worst.1);
    assert!(rep.rmsd_ang < 0.35, "the fold moved: rmsd {} A", rep.rmsd_ang);
}

#[test]
fn relief_leaves_a_clean_structure_alone() {
    // One residue on its own has no non-bonded pair to push, so the only thing the
    // objective can do is pull its covalent geometry to the library's — which it
    // already is. Nothing may move.
    let lib = rnalib().expect("the monomer library");
    let mut placed = Placed::new();
    placed.insert(0, monomer_primed(&lib, 'A').expect("A"));
    let s1 = Strands::single(placed.len());
    let rep = relieve(&mut placed, &['A'], &lib, &s1);
    assert!(rep.rmsd_ang < 1e-3, "a clean residue moved by {} A", rep.rmsd_ang);
    assert!(rep.max_move_ang < 1e-2, "largest move {} A", rep.max_move_ang);
}

#[test]
fn the_stiffness_ratio_is_the_one_the_module_documents() {
    // The three groups' stiffnesses as 1/sd^2, and the ratios the doc comment claims.
    let k = |sd: f64| 1.0 / (sd * sd);
    let (bond, ang, pos, rep) = (
        k(RELIEF_BOND_SD_ANG),
        k(RELIEF_ANGLE_SD_DEG),
        k(RELIEF_POS_SD_ANG),
        k(RELIEF_REPULSE_SD_ANG),
    );
    assert!((bond / pos - 625.0).abs() < 1e-9, "bond : positional must be 625 : 1");
    assert!((rep / pos - 100.0).abs() < 1e-9, "repulsion : positional must be 100 : 1");
    assert!(bond > rep, "covalent geometry must outrank the repulsion");
    assert!(ang > 0.0);
    // The target clears the criterion, so the soft equilibrium cannot park a pair a
    // hundredth of an Angstrom under it, and stays below the deposits' H-bond shell,
    // which the deposit distribution puts at 2.7-2.9 A.
    let (target, criterion) = (RELIEF_TARGET_ANG, crate::steric::CONTACT_NEAR_ANG);
    assert!(target > criterion, "{target} must clear the criterion {criterion}");
    assert!(target < 2.7, "{target} must stay below the H-bond shell");
}

// ── the observed path ───────────────────────────────────────────────────────

/// Counts what it is told, and can stop at a given round.
struct Watch {
    rounds: Vec<usize>,
    iterates: usize,
    stop_after: Option<usize>,
}

impl crate::progress::Observer for Watch {
    fn on_relief(&mut self, p: &crate::progress::ReliefProgress) -> crate::progress::Control {
        if p.round_end {
            self.rounds.push(p.round);
            if self.stop_after == Some(p.round) {
                return crate::progress::Control::Stop;
            }
        } else {
            self.iterates += 1;
        }
        crate::progress::Control::Continue
    }
}

#[test]
fn watching_the_rounds_does_not_move_a_single_atom() {
    // The whole basis for putting progress on this path: the observer reads the
    // iterate and never writes it, so the relieved coordinates must be bit-identical.
    let (mut a, seq, lib) = two(1, 2.0);
    let mut b = a.clone();
    let strands = Strands::single(seq.len());
    let plain = relieve(&mut a, &seq, &lib, &strands);
    let mut w = Watch { rounds: Vec::new(), iterates: 0, stop_after: None };
    let watched = relieve_observed(&mut b, &seq, &lib, &strands, &mut w).expect("not canceled");
    assert_eq!(a, b, "the observed path moved an atom the plain path did not");
    assert_eq!(plain.rmsd_ang.to_bits(), watched.rmsd_ang.to_bits());
    assert_eq!(plain.rounds.len(), watched.rounds.len());
    for (p, q) in plain.rounds.iter().zip(&watched.rounds) {
        assert_eq!(p.e_end.to_bits(), q.e_end.to_bits(), "a round ended at a different energy");
        assert_eq!(p.n_iter, q.n_iter);
    }
    assert_eq!(w.rounds, (0..RELIEF_ROUNDS).collect::<Vec<_>>(), "one report per round");
}

#[test]
fn a_stop_returns_nothing_and_leaves_the_placed_coordinates_untouched() {
    // A half-relieved structure is not a structure: there must be no partial result,
    // and the caller must still hold exactly what it passed in.
    let (mut a, seq, lib) = two(1, 2.0);
    let before = a.clone();
    let strands = Strands::single(seq.len());
    let mut w = Watch { rounds: Vec::new(), iterates: 0, stop_after: Some(0) };
    assert!(relieve_observed(&mut a, &seq, &lib, &strands, &mut w).is_none());
    assert_eq!(a, before, "a canceled relief wrote coordinates back anyway");
    assert_eq!(w.rounds, vec![0], "it stopped at the round it was asked to");
}

#[test]
fn a_held_residue_stays_put_and_the_other_opens_the_contact_alone() {
    // The severe-contact fixture with residue 0 held: it must not move at all, and the
    // contact still opens, by residue 2 moving further.
    let at = 2usize;
    let (mut free, seq, lib) = two(at, shift_for(at, 2.0));
    let mut held = free.clone();
    let s1 = Strands::single(seq.len());
    let _ = relieve(&mut free, &seq, &lib, &s1);
    let hold: BTreeSet<usize> = [0].into_iter().collect();
    let before = held[&0].clone();
    let rep = relieve_holding(&mut held, &seq, &lib, &s1, &hold, &mut crate::progress::NoObserver)
        .expect("not canceled");
    assert_eq!(held[&0], before, "a held residue moved");
    assert!(rep.ran && closest(&held, at) > 2.4, "the contact is still {} A", closest(&held, at));
    // And with nothing held, the holding path is the plain one, bit for bit.
    let (mut a, _, _) = two(at, shift_for(at, 2.0));
    let _ = relieve_holding(
        &mut a,
        &seq,
        &lib,
        &s1,
        &BTreeSet::new(),
        &mut crate::progress::NoObserver,
    );
    assert_eq!(a, free);
}
