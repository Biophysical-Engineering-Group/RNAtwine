use super::*;
use crate::linalg::cross;
use crate::solve::elastic::{relax, ElasticModel};
use crate::solve::lbfgs::Options;

/// Copy 0: a small bent chain, off any axis.
fn copy0() -> Vec<Vec3> {
    vec![[2.0, 0.1, 0.3], [2.6, 0.5, 0.1], [3.1, 0.2, -0.4], [3.4, -0.4, -0.2], [3.0, -0.9, 0.3]]
}

fn unit(v: Vec3) -> Vec3 {
    normalized(v, 0.0).unwrap()
}

const AXIS: Vec3 = [0.3, -0.5, 0.81];
const ORIGIN: Vec3 = [0.7, -1.2, 2.0];

/// Copy `k` is copy 0 turned `k * sectors * 360 / copies` degrees about `AXIS` through `ORIGIN`.
fn ring(copies: usize, sectors: usize) -> Positions {
    let u = unit(AXIS);
    let mut rows = Vec::new();
    for k in 0..copies {
        let r = rodrigues(u, std::f64::consts::TAU * (k * sectors) as f64 / copies as f64);
        for p in copy0() {
            rows.push(add(mat_vec(&r, sub(p, ORIGIN)), ORIGIN));
        }
    }
    Positions::from_rows(&rows)
}

/// Deterministic values in [-1, 1).
fn noise(n: usize, seed: u64) -> Vec<f64> {
    let mut s = seed;
    (0..n)
        .map(|_| {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            ((s >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
        })
        .collect()
}

fn perturbed(p: &Positions, amp: f64, seed: u64) -> Positions {
    let e = noise(p.len() * 3, seed);
    Positions::from_flat(p.as_slice().iter().zip(&e).map(|(x, d)| x + amp * d).collect()).unwrap()
}

fn max_diff(a: &Positions, b: &Positions) -> f64 {
    a.as_slice().iter().zip(b.as_slice()).fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()))
}

#[test]
fn a_fitted_ring_recovers_the_turn_and_axis_it_was_built_with() {
    let u = unit(AXIS);
    for (copies, sectors) in [(2, 1), (3, 1), (4, 1), (5, 2), (6, 1)] {
        let p = ring(copies, sectors);
        let s = CyclicSymmetry::fit(&p, copies, 5).unwrap();
        assert_eq!(s.sectors, sectors, "C{copies}");
        let along = dot(s.axis, u);
        // A half turn is the same turn about either sense of its axis.
        let along = if copies == 2 { along.abs() } else { along };
        assert!(along > 1.0 - 1e-12, "C{copies}: axis {:?}", s.axis);
        assert!(norm(cross(sub(s.origin, ORIGIN), u)) < 1e-9, "C{copies}: origin off the axis");
        assert!(s.rms_offset(&p) < 1e-12);
        assert!(max_diff(&s.symmetrize(&p), &p) < 1e-12);
    }
}

#[test]
fn the_nearest_exact_ring_is_reached_in_one_step_and_then_kept() {
    let noisy = perturbed(&ring(3, 1), 0.05, 7);
    let s = CyclicSymmetry::fit(&noisy, 3, 5).unwrap();
    assert!(s.rms_offset(&noisy) > 0.01, "the perturbation must leave the ring");
    let exact = s.symmetrize(&noisy);
    assert!(s.rms_offset(&exact) < 1e-12);
    let again = CyclicSymmetry::fit(&exact, 3, 5).unwrap();
    assert!(max_diff(&again.symmetrize(&exact), &exact) < 1e-12);
}

#[test]
fn the_fold_is_the_transpose_of_the_expansion() {
    let p = ring(4, 1);
    let s = CyclicSymmetry::fit(&p, 4, 5).unwrap();
    let x = s.copy0(&p);
    let dx = noise(x.len(), 3);
    let v = noise(p.len() * 3, 5);
    let (mut e0, mut e1) = (p.clone(), p.clone());
    s.expand(&x, &mut e0);
    s.expand(&x.iter().zip(&dx).map(|(a, b)| a + b).collect::<Vec<_>>(), &mut e1);
    // The expansion is affine, so its change along dx pairs with v exactly as dx with fold(v).
    let lhs: f64 =
        e1.as_slice().iter().zip(e0.as_slice()).zip(&v).map(|((a, b), w)| (a - b) * w).sum();
    let mut g = vec![0.0; x.len()];
    s.fold(&v, &mut g);
    let rhs: f64 = dx.iter().zip(&g).map(|(a, b)| a * b).sum();
    assert!((lhs - rhs).abs() < 1e-12, "{lhs} vs {rhs}");
}

/// Three copies of the chain, each joined to the next by two springs whose rests disagree with
/// the chain's own, so the ring is strained at its minimum.
fn strained_ring_model() -> ElasticModel {
    let p = ring(3, 1);
    let mut edges = Vec::new();
    let mut rest = Vec::new();
    let mut triples = Vec::new();
    for k in 0..3 {
        let o = k * 5;
        for i in 0..4 {
            edges.push((o + i, o + i + 1));
            rest.push(p.dist(o + i, o + i + 1));
        }
        for i in 0..3 {
            triples.push((o + i, o + i + 1, o + i + 2));
        }
        let n = ((k + 1) % 3) * 5;
        edges.push((o + 4, n));
        rest.push(1.5 * p.dist(o + 4, n));
        edges.push((o + 3, n + 1));
        rest.push(0.5 * p.dist(o + 3, n + 1));
    }
    ElasticModel::new(p, edges, &[10.0], Some(rest), triples, &[2.0], None).unwrap()
}

#[test]
fn a_symmetric_relax_ends_exactly_symmetric_at_the_unconstrained_minimum() {
    let start = perturbed(&ring(3, 1), 0.05, 11);
    let sym = CyclicSymmetry::fit(&start, 3, 5).unwrap();
    // The toy's own precision, below the gradient stop: exactness is what is tested.
    let opt = Options { grad_stop: 0.0, ..Options::default() };

    let mut free = strained_ring_model();
    let r_free = relax(&mut free, Some(&sym.symmetrize(&start)), &[], None, &opt, false).unwrap();
    assert!(r_free.energy > 1e-3, "the toy ring must be strained, E {}", r_free.energy);

    let mut m = strained_ring_model();
    m.symmetry = Some(sym.clone());
    let r = relax(&mut m, Some(&start), &[], None, &opt, false).unwrap();
    assert!(sym.rms_offset(&r.pos) < 1e-12, "the result must be exactly symmetric");
    assert!((r.energy - r_free.energy).abs() < 1e-9, "{} vs {}", r.energy, r_free.energy);
    // Every copy modelled alike: the constrained minimum is stationary for the whole ring.
    assert!(r.grad_norm < 1e-6, "whole-ring gradient {}", r.grad_norm);
    let eg = m.energy_gradient_full(&r.pos, false, false);
    assert!(sym.gradient_asymmetry(&eg.grad) < 1e-6);
}

#[test]
fn a_symmetric_relax_holds_no_vertex_fixed() {
    let mut m = strained_ring_model();
    m.symmetry = Some(CyclicSymmetry::fit(&ring(3, 1), 3, 5).unwrap());
    let p = ring(3, 1);
    assert!(matches!(
        relax(&mut m, Some(&p), &[0], Some(&[p.row(0)]), &Options::default(), false),
        Err(Error::Inconsistent(_))
    ));
}

#[test]
fn copies_that_coincide_or_miscount_have_no_ring() {
    let p = ring(3, 1);
    let same = Positions::from_rows(&[copy0(), copy0(), copy0()].concat());
    assert!(matches!(CyclicSymmetry::fit(&same, 3, 5), Err(Error::Inconsistent(_))));
    assert!(matches!(CyclicSymmetry::fit(&p, 2, 5), Err(Error::Inconsistent(_))));
    assert!(matches!(CyclicSymmetry::fit(&p, 1, 15), Err(Error::Inconsistent(_))));
}

#[test]
fn the_nearest_ring_keeps_each_copys_shape_when_the_copies_form_a_helix() {
    // Copies related by a 100-degree screw with a 1.5 nm rise: far from any ring.
    let u = unit(AXIS);
    let mut rows = Vec::new();
    for k in 0..3 {
        let r = rodrigues(u, 100.0_f64.to_radians() * k as f64);
        for p in copy0() {
            rows.push(add(add(mat_vec(&r, sub(p, ORIGIN)), ORIGIN), scale(u, 1.5 * k as f64)));
        }
    }
    let p = Positions::from_rows(&rows);
    let s = CyclicSymmetry::fit(&p, 3, 5).unwrap();
    let q = s.symmetrize(&p);
    for k in 0..3 {
        for i in 0..5 {
            for j in 0..5 {
                assert!(
                    (q.dist(k * 5 + i, k * 5 + j) - p.dist(i, j)).abs() < 1e-9,
                    "copy {k} kept"
                );
            }
        }
    }
    assert!(s.rms_offset(&q) < 1e-12, "and the result is an exact ring");
}

#[test]
fn the_approach_moves_copy_0_rigidly_onto_a_ring_it_was_moved_off() {
    let start = ring(3, 1);
    let sym = CyclicSymmetry::fit(&start, 3, 5).unwrap();
    // The target: copy 0 turned 0.6 rad about an oblique axis through its centroid and moved,
    // the other copies following by the ring's turn.
    let rows: Vec<Vec3> = (0..5).map(|i| start.row(i)).collect();
    let c = mean(&rows);
    let r = rodrigues(unit([0.2, 0.9, -0.4]), 0.6);
    let mut x = Vec::new();
    for p in &rows {
        x.extend_from_slice(&add(add(mat_vec(&r, sub(*p, c)), c), [0.8, -1.1, 0.4]));
    }
    let mut target = start.clone();
    sym.expand(&x, &mut target);
    let t = target.as_slice().to_vec();
    let (end, rep) = sym.approach(
        &start,
        |p| {
            let s = p.as_slice();
            let e = s.iter().zip(&t).map(|(a, b)| (a - b).powi(2)).sum();
            (e, s.iter().zip(&t).map(|(a, b)| 2.0 * (a - b)).collect())
        },
        // The toy's own precision, below the gradient stop.
        &Options { grad_stop: 0.0, ..Options::default() },
        true,
    );
    assert!(max_diff(&end, &target) < 1e-6, "missed by {}", max_diff(&end, &target));
    assert!((rep.turned_deg - 0.6_f64.to_degrees()).abs() < 1e-4, "turned {}", rep.turned_deg);
    assert!(rep.energy_after < 1e-10 && rep.energy_before > 1.0);
}

#[test]
fn an_approach_without_turning_keeps_copy_0s_orientation() {
    let start = ring(3, 1);
    let sym = CyclicSymmetry::fit(&start, 3, 5).unwrap();
    let mut x = sym.copy0(&start);
    for i in 0..5 {
        for (d, m) in [0.8, -1.1, 0.4].iter().enumerate() {
            x[i * 3 + d] += m;
        }
    }
    let mut target = start.clone();
    sym.expand(&x, &mut target);
    let t = target.as_slice().to_vec();
    let (end, rep) = sym.approach(
        &start,
        |p| {
            let s = p.as_slice();
            let e = s.iter().zip(&t).map(|(a, b)| (a - b).powi(2)).sum();
            (e, s.iter().zip(&t).map(|(a, b)| 2.0 * (a - b)).collect())
        },
        &Options::default(),
        false,
    );
    assert!(max_diff(&end, &target) < 1e-6, "missed by {}", max_diff(&end, &target));
    assert!(rep.turned_deg.abs() < 1e-9);
}
