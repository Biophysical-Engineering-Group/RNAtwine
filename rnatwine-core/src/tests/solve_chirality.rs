use super::*;
use crate::solve::termcheck::central_difference_max_rel;

/// A right-handed 6-rung kissing loop: two antiparallel strands whose rungs
/// advance with a positive twist.
fn kl(handedness: f64) -> (Positions, Vec<(usize, usize)>) {
    let (rise, half, tw) = (0.281_f64, 0.51_f64, 30.0_f64.to_radians());
    let mut rows: Vec<Vec3> = Vec::new();
    let mut pairs = Vec::new();
    for k in 0..6 {
        let om = handedness * tw * k as f64;
        let i = rows.len();
        rows.push([-half * om.cos(), -half * om.sin(), rise * k as f64]);
        rows.push([half * om.cos(), half * om.sin(), rise * k as f64]);
        pairs.push((i, i + 1));
    }
    (Positions::from_rows(&rows), pairs)
}

#[test]
fn step_quads_walks_consecutive_rungs_and_needs_at_least_two() {
    let (_pos, pairs) = kl(1.0);
    let q = step_quads(&pairs);
    assert_eq!(q.len(), 5, "6 rungs give 5 steps");
    assert_eq!(q[0], [pairs[0].0, pairs[0].1, pairs[1].0, pairs[1].1]);
    assert!(step_quads(&pairs[..1]).is_empty(), "one rung is no step");
    assert!(step_quads(&[]).is_empty());
}

#[test]
fn a_reflection_flips_the_volume_sign_while_preserving_every_distance() {
    // A mirror image has identical bond lengths and identical angles, so a
    // distance-and-angle network cannot see it.
    let (pos, pairs) = kl(1.0);
    let quads = step_quads(&pairs);
    let v = signed_volumes(&pos, &quads);
    // Mirror through the xy plane.
    let mirrored =
        Positions::from_rows(&pos.rows().map(|r| [r[0], r[1], -r[2]]).collect::<Vec<_>>());
    let vm = signed_volumes(&mirrored, &quads);
    for (a, b) in v.iter().zip(vm.iter()) {
        assert!(a.abs() > 1e-6, "the fixture must be chiral, got {a}");
        assert!((a + b).abs() < 1e-12, "reflection must negate: {a} vs {b}");
    }
    // Every pairwise distance within a quad is unchanged.
    for q in &quads {
        for &i in q {
            for &j in q {
                let d0 = crate::geom::dist(pos.row(i), pos.row(j));
                let d1 = crate::geom::dist(mirrored.row(i), mirrored.row(j));
                assert!((d0 - d1).abs() < 1e-12, "distance {i}-{j} changed");
            }
        }
    }
}

#[test]
fn the_term_rests_at_its_reference_and_prices_departure() {
    let (pos, pairs) = kl(1.0);
    let loops = vec![pairs.clone()];
    let t = ChiralityTerm::for_loops(&pos, &loops, &[false], None, K_CHIRALITY)
        .expect("a closed loop supplies the reference");
    assert_eq!(t.n_step(), 5);
    let (e, g) = t.energy_gradient(&pos);
    assert!(e < 1e-20, "the reference IS this geometry, E = {e}");
    assert!(g.iter().all(|&x| x.abs() < 1e-9));
    // A mirrored geometry is priced, and the flip cost is what calibrates k_chi.
    let mirrored =
        Positions::from_rows(&pos.rows().map(|r| [r[0], r[1], -r[2]]).collect::<Vec<_>>());
    let (em, _) = t.energy_gradient(&mirrored);
    assert!(em > 0.0, "a reflected loop must cost energy");
    // `flip_energy` at the reference geometry equals the energy of the flipped
    // one, since flipping V is what both compute.
    let flip: f64 = t.flip_energy(&pos).iter().sum();
    assert!(
        (flip - em).abs() < 1e-9 * em,
        "flip_energy {flip} should equal the mirrored energy {em}"
    );
}

#[test]
fn the_gradient_is_analytic_and_matches_a_central_difference() {
    // Unlike curl and propeller there is no finite difference here: the triple
    // product's derivative is a cross product, exactly.
    let (pos, pairs) = kl(1.0);
    let mut perturbed = pos.clone();
    for i in 0..perturbed.len() {
        let r = perturbed.row(i);
        perturbed.set_row(i, [r[0] + 0.03 * i as f64, r[1] - 0.02, r[2]]);
    }
    let t = ChiralityTerm::for_loops(&pos, &[pairs], &[false], None, K_CHIRALITY).expect("closed");
    assert!(t.energy_gradient(&perturbed).0 > 0.0, "must be active");
    let worst = central_difference_max_rel(&perturbed, |p| t.energy_gradient(p), 1e-6, None);
    assert!(worst < 1e-7, "analytic gradient error {worst:e}");
}

#[test]
fn a_reference_of_the_wrong_handedness_is_refused_not_warned_about() {
    // Wrong-handedness reference must be refused, not warned about, or the failure passes through silently.
    let (pos, pairs) = kl(1.0);
    let (bad_pos, bad_pairs) = kl(-1.0);
    let err = ChiralityTerm::for_loops(
        &pos,
        std::slice::from_ref(&pairs),
        &[false],
        Some((&bad_pos, &bad_pairs)),
        K_CHIRALITY,
    )
    .expect_err("opposite handedness must be refused");
    let msg = format!("{err}");
    assert!(msg.contains("opposite handedness"), "the error must name the cause: {msg}");
    // And a correctly-handed sibling reference is accepted.
    let (sib_pos, sib_pairs) = kl(1.0);
    assert!(ChiralityTerm::for_loops(
        &pos,
        &[pairs],
        &[false],
        Some((&sib_pos, &sib_pairs)),
        K_CHIRALITY
    )
    .is_ok());
}

#[test]
fn openness_comes_from_geometry_and_an_all_open_design_is_refused() {
    // Openness is a geometric fact, not read from an annotation; with every
    // loop open there is no register to copy.
    let (pos, pairs) = kl(1.0);
    let err =
        ChiralityTerm::for_loops(&pos, std::slice::from_ref(&pairs), &[true], None, K_CHIRALITY)
            .expect_err("all loops open");
    assert!(format!("{err}").contains("no formed KL"), "{err}");
    // Open loops are still restrained via the closed-loop reference, pulling them toward correct handedness.
    let two = vec![pairs.clone(), pairs.clone()];
    let t = ChiralityTerm::for_loops(&pos, &two, &[true, false], None, K_CHIRALITY)
        .expect("the second loop supplies the reference");
    assert_eq!(t.n_step(), 10, "both loops are restrained");
}

#[test]
fn the_flip_cost_is_near_the_ten_kt_the_constant_was_calibrated_for() {
    // K_CHIRALITY is calibrated so that a flipped step sits near 10 kT
    // (43 pN*nm) — thermally inaccessible without overwhelming bending.
    let (pos, pairs) = kl(1.0);
    let t = ChiralityTerm::for_loops(&pos, &[pairs], &[false], None, K_CHIRALITY).expect("closed");
    let flip = t.flip_energy(&pos);
    for f in &flip {
        // Order-of-magnitude, not exact: the fixture geometry is idealised.
        assert!(
            *f > 4.0 && *f < 400.0,
            "flip cost {f} pN*nm should be within an order of the 43 pN*nm target"
        );
    }
}

#[test]
fn mismatched_quads_and_references_are_refused() {
    assert!(ChiralityTerm::new(vec![[0, 1, 2, 3]], vec![], K_CHIRALITY, 4).is_err());
    assert!(ChiralityTerm::new(vec![], vec![], K_CHIRALITY, 4).is_ok());
}
