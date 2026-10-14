use super::*;
use crate::io::elastic_build::EdgeClass;
use crate::model::helixfit::{ideal_duplex, HelixParams};

/// Positions, the two stacks' pair lists, the backbone edge list and its classes.
type Fixture = (Positions, Vec<Vec<(usize, usize)>>, Vec<(usize, usize)>, Vec<EdgeClass>);

/// Base pairs per stack in the fixture. Above the six the fold's `min_bp` asks for, and
/// long enough that the bend map's grid spans more than one interval.
const FIX_BP: usize = 8;

/// Two ideal A-form duplexes, the second rotated and displaced, with two unpaired
/// nucleotides in the chain BETWEEN them.
///
/// Built from `ideal_duplex` so each stack's helix fit is exact and `unplace` returns the
/// canonical geometry the bend map expects; a hand-drawn ladder would put fit residual
/// into every bend derivative and hide a sign error. The unpaired pair sits between the
/// stacks so it is a hinge when the stacks are separate domains (loose) and interior when
/// they are one (bound) - both attachment outcomes from one geometry.
fn fixture() -> Fixture {
    let p = HelixParams::default();
    let (a, b) = ideal_duplex(FIX_BP, p).unwrap();
    let n = FIX_BP;
    let gap = 2 * n; // first index past the first stack
    let base2 = gap + 2; // first index of the second stack
    let mut rows: Vec<Vec3> = vec![[0.0; 3]; base2 + 2 * n];
    // Strand a ascending, strand b descending, so `helix_segments` reads one run of
    // `(base, base + 2n - 1), (base + 1, base + 2n - 2), ...` per stack.
    let place = |rows: &mut Vec<Vec3>, base: usize, r: &Mat3, t: Vec3| {
        for k in 0..n {
            rows[base + k] = add(mat_vec(r, a[k]), t);
            rows[base + 2 * n - 1 - k] = add(mat_vec(r, b[k]), t);
        }
    };
    place(&mut rows, 0, &so3_exp([0.0, 0.0, 0.0]), [0.0, 0.0, 0.0]);
    place(&mut rows, base2, &so3_exp([0.4, -0.3, 0.9]), [2.0, 0.5, -0.7]);
    rows[gap] = [0.9, 0.4, -0.2];
    rows[gap + 1] = [1.4, 0.5, -0.4];
    let pos = Positions::from_rows(&rows);
    let segs: Vec<Vec<(usize, usize)>> = vec![
        (0..n).map(|k| (k, 2 * n - 1 - k)).collect(),
        (0..n).map(|k| (base2 + k, base2 + 2 * n - 1 - k)).collect(),
    ];
    let edges: Vec<(usize, usize)> = (0..(pos.len() - 1)).map(|i| (i, i + 1)).collect();
    let cls = vec![EdgeClass::Backbone; edges.len()];
    (pos, segs, edges, cls)
}

fn fixture_model(pos: &Positions, edges: &[(usize, usize)]) -> ElasticModel {
    // Rests 20% under the built lengths, so every edge pulls and the built geometry is a
    // minimum of nothing.
    let rests: Vec<f64> =
        edges.iter().map(|&(i, j)| 0.8 * crate::geom::norm(sub(pos.row(j), pos.row(i)))).collect();
    ElasticModel::new(pos.clone(), edges.to_vec(), &[120.0], Some(rests), vec![], &[0.0], None)
        .unwrap()
}

fn fixture_dombend(groups: &[Vec<usize>]) -> DomainBendModel {
    let (pos, segs, edges, cls) = fixture();
    let m = fixture_model(&pos, &edges);
    let travelling = std::collections::BTreeSet::new();
    build_domain_bend(m, &segs, groups, &pos, &edges, &cls, &travelling, &[]).unwrap().0
}

#[test]
fn the_zero_iterate_reproduces_the_built_geometry_exactly() {
    let dm = fixture_dombend(&[vec![0, 1]]);
    let pos = dm.positions(&dm.zero_params());
    let mut worst = 0.0_f64;
    for i in 0..pos.len() {
        worst = worst.max(crate::geom::norm(sub(pos.row(i), dm.pos0.row(i))));
    }
    // The bend map is the identity at zero bend and the helix fit is exact on an ideal
    // duplex, so this is a round-trip through `unplace`/`place` and nothing else.
    assert!(worst < 1e-12, "zero parameters moved a nucleotide by {worst:e} nm");
}

#[test]
fn the_parameter_layout_is_six_per_domain_two_per_stack_three_per_loose() {
    let one = fixture_dombend(&[vec![0, 1]]);
    assert_eq!(one.n_dom(), 1);
    assert_eq!(one.n_stack(), 2);
    assert_eq!(one.bend_offset(), 6);
    assert_eq!(one.loose_offset(), 10);
    assert_eq!(one.n_param(), 6 + 4 + 3 * one.n_loose());
    // A stack no group names becomes a domain of its own, so the partition always covers
    // the stack list.
    let split = fixture_dombend(&[vec![0]]);
    assert_eq!(split.n_dom(), 2);
    assert_eq!(split.bend_offset(), 12);
}

#[test]
fn the_unpaired_nucleotides_bind_to_the_domain_their_backbone_reaches() {
    let dm = fixture_dombend(&[vec![0, 1]]);
    // Both sit between the stacks along backbone edges only, and both stacks are in the
    // single domain, so neither is a hinge between two domains.
    assert_eq!(dm.n_bound(), 2, "expected both unpaired nucleotides bound");
    assert_eq!(dm.n_loose(), 0);
    for &(_, d) in &dm.bound {
        assert_eq!(d, 0);
    }
}

/// Central difference of the energy in one parameter, at step `h`.
fn fd(dm: &mut DomainBendModel, q: &[f64], i: usize, h: f64) -> f64 {
    let mut qp = q.to_vec();
    let mut qm = q.to_vec();
    qp[i] += h;
    qm[i] -= h;
    (dm.energy_gradient(&qp).0 - dm.energy_gradient(&qm).0) / (2.0 * h)
}

/// Analytic-versus-finite-difference over one block, as `(max absolute error, max
/// relative error over the components whose gradient exceeds `floor`)`.
fn block_err(dm: &mut DomainBendModel, q: &[f64], lo: usize, hi: usize, h: f64) -> (f64, f64) {
    let g = dm.energy_gradient(q).1;
    let (mut abs, mut rel) = (0.0_f64, 0.0_f64);
    for (i, &ana) in g.iter().enumerate().take(hi).skip(lo) {
        let num = fd(dm, q, i, h);
        let e = (num - ana).abs();
        abs = abs.max(e);
        // Relative error is read only where the gradient is large enough to have one: a
        // component legitimately near zero puts a tiny number in the denominator and the
        // ratio then tracks the gradient's magnitude, not the error.
        if num.abs() > 1e-2 {
            rel = rel.max(e / num.abs());
        }
    }
    (abs, rel)
}

/// An iterate away from the origin, scaled per block the way a trial start is: rotations
/// in radians, translations and offsets in nm, bends in degrees of total stack bend.
fn probe(dm: &DomainBendModel) -> Vec<f64> {
    let mut q = dm.zero_params();
    for d in 0..dm.n_dom() {
        let t = d as f64;
        q[6 * d] = 0.06 + 0.01 * t;
        q[6 * d + 1] = -0.04;
        q[6 * d + 2] = 0.05 - 0.02 * t;
        q[6 * d + 3] = 0.03;
        q[6 * d + 4] = -0.02 + 0.01 * t;
        q[6 * d + 5] = 0.04;
    }
    let bo = dm.bend_offset();
    for k in 0..dm.n_stack() {
        q[bo + 2 * k] = 0.9 - 0.3 * k as f64;
        q[bo + 2 * k + 1] = -0.6 + 0.2 * k as f64;
    }
    let lo = dm.loose_offset();
    for m in 0..(dm.n_loose() * 3) {
        q[lo + m] = 0.015 * (1.0 - 2.0 * (m % 2) as f64);
    }
    q
}

#[test]
fn the_domain_rotation_block_matches_finite_differences() {
    let mut dm = fixture_dombend(&[vec![0, 1]]);
    let q = probe(&dm);
    // One domain of two stacks, so the lever arm from the domain centroid to each stack's
    // own centroid is non-zero and the cross-product term is exercised.
    let (abs, rel) = block_err(&mut dm, &q, 0, 3, 1e-6);
    assert!(rel < 1e-5, "domain rotation: max rel err {rel:e} (abs {abs:e})");
}

#[test]
fn the_domain_translation_block_matches_finite_differences() {
    let mut dm = fixture_dombend(&[vec![0, 1]]);
    let q = probe(&dm);
    let (abs, rel) = block_err(&mut dm, &q, 3, 6, 1e-6);
    assert!(rel < 1e-5, "domain translation: max rel err {rel:e} (abs {abs:e})");
}

#[test]
fn the_stack_bend_block_matches_finite_differences() {
    let mut dm = fixture_dombend(&[vec![0, 1]]);
    let q = probe(&dm);
    let bo = dm.bend_offset();
    // Differenced at 1e-3 degrees, not smaller: the bend map's own Jacobian is central
    // differences at 1e-4, so a finer probe of the assembled energy reads that step's
    // round-off rather than the derivative.
    let hi = bo + 2 * dm.n_stack();
    let (abs, rel) = block_err(&mut dm, &q, bo, hi, 1e-3);
    assert!(rel < 1e-4, "stack bend: max rel err {rel:e} (abs {abs:e})");
}

#[test]
fn the_loose_nucleotide_block_matches_finite_differences() {
    // Two separate domains, so each unpaired nucleotide is a hinge between them and is
    // left loose - which is what puts parameters in the third block at all.
    let mut dm = fixture_dombend(&[vec![0], vec![1]]);
    let q = probe(&dm);
    let lo = dm.loose_offset();
    assert!(dm.n_loose() > 0, "fixture produced no loose nucleotide to test");
    let hi = dm.n_param();
    let (abs, rel) = block_err(&mut dm, &q, lo, hi, 1e-6);
    assert!(rel < 1e-5, "loose nucleotide: max rel err {rel:e} (abs {abs:e})");
}

/// The fixture's two stacks as two copies: each takes the nucleotides of one stack, and
/// the two unpaired ones between them go with the first.
fn fixture_copies() -> Vec<Vec<usize>> {
    let half = 2 * FIX_BP + 2;
    let total = 2 * (2 * FIX_BP) + 2;
    vec![(0..half).collect(), (half..total).collect()]
}

fn fixture_dombend_copies(groups: &[Vec<usize>]) -> DomainBendModel {
    let (pos, segs, edges, cls) = fixture();
    let m = fixture_model(&pos, &edges);
    let travelling = std::collections::BTreeSet::new();
    build_domain_bend(m, &segs, groups, &pos, &edges, &cls, &travelling, &fixture_copies())
        .unwrap()
        .0
}

/// [`probe`] with the copy block moved too, so the two levels are exercised together
/// rather than one on top of an identity.
fn probe_copies(dm: &DomainBendModel) -> Vec<f64> {
    let mut q = probe(dm);
    let co = dm.copy_offset();
    for c in 0..dm.n_copy() {
        let t = c as f64;
        q[co + 6 * c] = -0.05 + 0.03 * t;
        q[co + 6 * c + 1] = 0.07;
        q[co + 6 * c + 2] = 0.02 - 0.04 * t;
        q[co + 6 * c + 3] = -0.03;
        q[co + 6 * c + 4] = 0.05 - 0.02 * t;
        q[co + 6 * c + 5] = 0.01;
    }
    q
}

#[test]
fn a_copy_partition_adds_six_parameters_per_copy_and_nothing_else() {
    let plain = fixture_dombend(&[vec![0], vec![1]]);
    let with = fixture_dombend_copies(&[vec![0], vec![1]]);
    assert_eq!(with.n_copy(), 2);
    assert_eq!(with.n_dom(), plain.n_dom());
    assert_eq!(with.n_stack(), plain.n_stack());
    assert_eq!(with.n_loose(), plain.n_loose());
    assert_eq!(with.copy_offset(), plain.n_param());
    assert_eq!(with.n_param(), plain.n_param() + 12);
}

#[test]
fn no_copy_partition_leaves_the_model_bit_for_bit_as_it_was() {
    // The addition has to be inert for every design that assembles nothing, so the
    // gradient is compared component by component and not to a tolerance.
    let (pos, segs, edges, cls) = fixture();
    let travelling = std::collections::BTreeSet::new();
    let groups = [vec![0], vec![1]];
    let mut a = fixture_dombend(&groups);
    let mut b = build_domain_bend(
        fixture_model(&pos, &edges),
        &segs,
        &groups,
        &pos,
        &edges,
        &cls,
        &travelling,
        &[],
    )
    .unwrap()
    .0;
    assert_eq!(b.n_copy(), 0);
    assert_eq!(b.copy_offset(), b.n_param());
    let q = probe(&a);
    let (ea, ga) = a.energy_gradient(&q);
    let (eb, gb) = b.energy_gradient(&q);
    assert_eq!(ea.to_bits(), eb.to_bits(), "energy moved without a copy partition");
    assert_eq!(ga, gb, "gradient moved without a copy partition");
    assert_eq!(a.domain_scales(), b.domain_scales());
}

#[test]
fn the_copy_rotation_block_matches_finite_differences() {
    let mut dm = fixture_dombend_copies(&[vec![0], vec![1]]);
    let q = probe_copies(&dm);
    let co = dm.copy_offset();
    let mut worst = 0.0_f64;
    for c in 0..dm.n_copy() {
        let (abs, rel) = block_err(&mut dm, &q, co + 6 * c, co + 6 * c + 3, 1e-6);
        assert!(rel < 1e-5, "copy {c} rotation: max rel err {rel:e} (abs {abs:e})");
        worst = worst.max(rel);
    }
    assert!(worst > 0.0, "no copy rotation component was large enough to read");
}

#[test]
fn the_copy_translation_block_matches_finite_differences() {
    let mut dm = fixture_dombend_copies(&[vec![0], vec![1]]);
    let q = probe_copies(&dm);
    let co = dm.copy_offset();
    for c in 0..dm.n_copy() {
        let (abs, rel) = block_err(&mut dm, &q, co + 6 * c + 3, co + 6 * c + 6, 1e-6);
        assert!(rel < 1e-5, "copy {c} translation: max rel err {rel:e} (abs {abs:e})");
    }
}

#[test]
fn a_copy_parameter_moves_that_copy_alone_and_rigidly() {
    let dm = fixture_dombend_copies(&[vec![0], vec![1]]);
    let q0 = dm.zero_params();
    let mut q = q0.clone();
    let co = dm.copy_offset();
    q[co] = 0.2;
    q[co + 4] = 0.35;
    let (a, b) = (dm.positions(&q0), dm.positions(&q));
    let copies = fixture_copies();
    for &nt in &copies[1] {
        let d = crate::geom::norm(sub(b.row(nt), a.row(nt)));
        assert!(d < 1e-12, "copy 1 moved by {d:e} nm when copy 0's block was turned");
    }
    // Rigid: every pairwise distance inside the moved copy is preserved.
    let (mut moved, mut worst) = (0.0_f64, 0.0_f64);
    for w in copies[0].windows(2) {
        let (i, j) = (w[0], w[1]);
        let before = crate::geom::norm(sub(a.row(j), a.row(i)));
        let after = crate::geom::norm(sub(b.row(j), b.row(i)));
        worst = worst.max((after - before).abs());
        moved = moved.max(crate::geom::norm(sub(b.row(i), a.row(i))));
    }
    assert!(worst < 1e-12, "the copy transform changed an internal distance by {worst:e} nm");
    assert!(moved > 0.1, "the copy did not move: worst displacement {moved:e} nm");
}

#[test]
fn a_copy_rotation_is_scaled_by_its_own_lever_arm() {
    let dm = fixture_dombend_copies(&[vec![0], vec![1]]);
    let s = dm.domain_scales();
    let co = dm.copy_offset();
    for (c, ids) in fixture_copies().iter().enumerate() {
        let cen = crate::linalg::mean(&ids.iter().map(|&i| dm.pos0.row(i)).collect::<Vec<_>>());
        let lever =
            ids.iter().fold(0.0_f64, |m, &i| m.max(crate::geom::norm(sub(dm.pos0.row(i), cen))));
        assert!((s[co + 6 * c] - 1.0 / lever).abs() < 1e-12, "copy {c} rotation scale");
        // A translation is already in nm and is left at one, as a domain's is.
        assert!((s[co + 6 * c + 3] - 1.0).abs() < 1e-12, "copy {c} translation scale");
    }
}

#[test]
fn no_parameter_bends_a_stack_past_the_isometric_limit() {
    let dm = fixture_dombend(&[vec![0, 1]]);
    let bo = dm.bend_offset();
    let limit = bend_limit_deg(FIX_BP);
    // From 2x the limit on the knee's curve is past NEAR_LIMIT_FRACTION.
    for mult in [2.0, 10.0, 1.0e3, 1.0e8] {
        let mut q = dm.zero_params();
        // Far past the limit on the first stack only, in both components.
        q[bo] = 0.6 * limit * mult;
        q[bo + 1] = -0.8 * limit * mult;
        let sh = dm.shape(&q);
        // At most the limit: far out the saturation rounds to exactly it.
        assert!(
            sh.max_deg_per_bp <= DRIVE_BEND_LIMIT_DEG_PER_BP,
            "x{mult}: {} deg/bp",
            sh.max_deg_per_bp
        );
        assert!(sh.max_param_over_limit > 1.0, "x{mult}: the parameter itself is past the limit");
        assert_eq!(sh.n_near_limit, 1, "x{mult}: the one stack held near the limit");
        // And the geometry it hands on is the map's at that bounded bend, finite.
        let pos = dm.positions(&q);
        assert!(pos.rows().all(|r| r.iter().all(|v| v.is_finite())));
    }
    // A bend well inside the limit is counted as neither.
    let mut q = dm.zero_params();
    q[bo] = 0.3 * limit;
    assert_eq!(dm.shape(&q).n_near_limit, 0);
}

#[test]
fn the_bound_is_exact_below_the_knee_and_saturates_smoothly_above_it() {
    let limit = 105.0;
    let knee = DRIVE_BEND_KNEE * limit;
    // At and below the knee the bend is the parameter, bit for bit, with the identity Jacobian.
    for &p in &[[0.0, 0.0], [0.3, -0.2], [30.0, 40.0], [knee, 0.0]] {
        assert_eq!(bounded_bend(p, limit), (p, [[1.0, 0.0], [0.0, 1.0]]), "{p:?}");
    }
    for &p in &[[60.0, 45.0], [-90.0, 20.0], [400.0, -900.0], [1.0e9, 3.0]] {
        let ([bx, by], _) = bounded_bend(p, limit);
        let (r, m) = (p[0].hypot(p[1]), bx.hypot(by));
        assert!(m > knee && m <= limit && m <= r, "{p:?}: |applied| {m} for |p| {r}");
        // Same direction.
        assert!((bx * p[1] - by * p[0]).abs() < 1e-9 * r * r, "{p:?} turned");
        assert!(bx * p[0] + by * p[1] > 0.0);
    }
    // Just past the knee the curve meets the identity to second order: y - y^3/2.
    let e = 1e-3 * limit;
    let ([bx, _], _) = bounded_bend([knee + e, 0.0], limit);
    assert!((bx - (knee + e)).abs() < 1e-6, "{} vs {}", bx, knee + e);
    // Far past the limit the radial slope still pulls back: (1 + y^2)^(-3/2).
    let w = limit - knee;
    let (_, jac) = bounded_bend([knee + 10.0 * w, 0.0], limit);
    assert!((jac[0][0] - 101.0_f64.powf(-1.5)).abs() < 1e-12, "{}", jac[0][0]);
}

#[test]
fn the_bound_s_jacobian_matches_finite_differences() {
    let limit = 35.0;
    let h = 1e-6;
    for &p in &[[1e-9, 2e-9], [0.3, -0.2], [12.0, 5.0], [-30.0, 20.0], [80.0, -60.0], [400.0, 10.0]]
    {
        let (_, jac) = bounded_bend(p, limit);
        for c in 0..2 {
            let (mut hi, mut lo) = (p, p);
            hi[c] += h;
            lo[c] -= h;
            let (bh, _) = bounded_bend(hi, limit);
            let (bl, _) = bounded_bend(lo, limit);
            for row in 0..2 {
                let num = (bh[row] - bl[row]) / (2.0 * h);
                assert!(
                    (num - jac[row][c]).abs() < 1e-7,
                    "{p:?} d{row}/d{c}: {num} vs {}",
                    jac[row][c]
                );
            }
        }
    }
}

#[test]
fn the_stack_bend_block_matches_finite_differences_past_the_limit() {
    // Where the bound bites, its Jacobian is far from the identity and the chain rule through
    // it is what the gradient rests on.
    let mut dm = fixture_dombend(&[vec![0, 1]]);
    let mut q = probe(&dm);
    let bo = dm.bend_offset();
    let limit = bend_limit_deg(FIX_BP);
    q[bo] = 1.4 * limit;
    q[bo + 1] = -0.9 * limit;
    q[bo + 2] = 0.7 * limit;
    let hi = bo + 2 * dm.n_stack();
    let (abs, rel) = block_err(&mut dm, &q, bo, hi, 1e-3);
    assert!(rel < 1e-4, "stack bend past the limit: max rel err {rel:e} (abs {abs:e})");
}

#[test]
fn the_reduced_solve_descends_and_its_bend_block_moves() {
    let mut dm = fixture_dombend(&[vec![0, 1]]);
    let e0 = dm.energy_gradient(&dm.zero_params().clone()).0;
    let (res, q) = relax_dombend_q(&mut dm, None, 1e-10, 4000, true);
    assert!(res.energy < e0, "energy {} did not fall from {e0}", res.energy);
    let bo = dm.bend_offset();
    let moved = (bo..bo + 2 * dm.n_stack()).fold(0.0_f64, |m, i| m.max(q[i].abs()));
    // A bend block that never leaves zero would mean the chain rule delivers no descent
    // direction into it, which is the failure this parameterisation exists to avoid.
    assert!(moved > 1e-6, "the bend block stayed at zero ({moved:e} deg)");
}

#[test]
fn a_single_stack_domain_takes_its_lever_arm_from_its_nucleotides() {
    // One domain per stack, so neither has a second stack to offset from: per-stack
    // centroid offsets would be identically zero here and send both to the floor.
    let dm = fixture_dombend(&[vec![0], vec![1]]);
    assert_eq!(dm.n_dom(), 2);
    for d in 0..dm.n_dom() {
        let lever = dm.domain_lever(d);
        assert!(
            lever > 100.0 * DOMAIN_LEVER_FLOOR_NM,
            "domain {d} lever {lever:e} nm is at the floor, so its rotations are scaled \
             by 1/floor rather than by a radius"
        );
        // The lever arm is the largest distance from the domain's own nucleotide centroid,
        // so it must match that measurement and not some other radius.
        let ids = dm.domain_nt(d);
        let mut c = [0.0_f64; 3];
        for &nt in &ids {
            let p = dm.pos0.row(nt);
            for (a, ca) in c.iter_mut().enumerate() {
                *ca += p[a];
            }
        }
        for ca in &mut c {
            *ca /= ids.len() as f64;
        }
        let want =
            ids.iter().fold(0.0_f64, |m, &nt| m.max(crate::geom::norm(sub(dm.pos0.row(nt), c))));
        assert!((lever - want).abs() < 1e-12, "lever {lever} against {want}");
        assert!(want > 1.0, "the fixture stack should be more than a nanometer long");
    }
}

#[test]
fn preconditioning_compresses_the_block_spread_and_leaves_the_objective_alone() {
    let mut dm = fixture_dombend(&[vec![0], vec![1]]);
    let q0 = dm.zero_params();
    let s = dm.domain_scales();
    // Only the rotations are scaled; translation, bend and loose stay on their own units.
    for d in 0..dm.n_dom() {
        assert!(s[6 * d] < 1.0 && (s[6 * d] - s[6 * d + 2]).abs() < 1e-15);
        for i in 6 * d + 3..6 * d + 6 {
            assert!((s[i] - 1.0).abs() < 1e-15);
        }
    }
    for i in dm.bend_offset()..dm.n_param() {
        assert!((s[i] - 1.0).abs() < 1e-15);
    }
    // The mechanism, component by component: a rotation gradient is divided by exactly
    // its domain's lever arm and nothing else moves. Whether that COMPRESSES the block
    // spread depends on which block is largest, which is a property of the design and is
    // measured on the panel, not asserted on a two-stack fixture.
    let g = dm.energy_gradient(&q0).1;
    for d in 0..dm.n_dom() {
        let lev = dm.domain_lever(d);
        for i in 6 * d..6 * d + 3 {
            assert!((g[i] * s[i] - g[i] / lev).abs() <= 1e-12 * g[i].abs().max(1.0));
        }
    }
    // A change of variables is not a change of model: the same iterate has the same energy.
    let e_raw = dm.energy_gradient(&q0).0;
    let (res_p, _) = relax_dombend_q(&mut dm, None, 1e-10, 4000, true);
    let (res_u, _) = relax_dombend_q(&mut dm, None, 1e-10, 4000, false);
    assert!(res_p.energy < e_raw && res_u.energy < e_raw);
    assert!(
        (res_p.energy - res_u.energy).abs() < 0.05 * (e_raw - res_u.energy).abs(),
        "preconditioned {} against unscaled {} from {e_raw}",
        res_p.energy,
        res_u.energy
    );
}

/// The fixture with every backbone rest at a THIRD of its built length, so the solve has
/// a long tail rather than the ten iterations the 20% version needs. A progress test is
/// only meaningful on a stage that has progress left to abandon.
fn fixture_dombend_strained() -> DomainBendModel {
    let (pos, segs, edges, cls) = fixture();
    let rests: Vec<f64> =
        edges.iter().map(|&(i, j)| crate::geom::norm(sub(pos.row(j), pos.row(i))) / 3.0).collect();
    let m =
        ElasticModel::new(pos.clone(), edges.clone(), &[600.0], Some(rests), vec![], &[0.0], None)
            .unwrap();
    build_domain_bend(m, &segs, &[vec![0, 1]], &pos, &edges, &cls, &Default::default(), &[])
        .unwrap()
        .0
}

#[test]
fn a_stage_whose_progress_collapses_exits_before_its_cap() {
    let mut dm = fixture_dombend_strained();
    let q0 = dm.zero_params();
    // The same stage twice: once run to the solver's own termination, once with a
    // progress test that fires. Only the exit label and the iteration count may differ.
    let full =
        run_stage(&mut dm, &q0, 20_000, 0, 0.0, true, &mut lbfgs::NoObserver).expect("not stopped");
    // Two iterations to a block: this fixture reaches its own minimum inside one
    // 200-iteration block, so a production-sized block would leave nothing to test. The
    // block must also be SMALL against the stage, not merely smaller than it — the rate
    // test needs two samples to compare, and the stage's length is not a fixed number.
    // The same fixture runs 10 iterations compiled without optimisation and 12 with, so a
    // block of 5 gives one rate boundary in one profile and two in the other, and the
    // test passed in release and failed in debug on that alone. Two iterations give at
    // least four boundaries either way, which is a property of the policy rather than of
    // the arithmetic.
    let cut =
        run_stage(&mut dm, &q0, 20_000, 2, 0.5, true, &mut lbfgs::NoObserver).expect("not stopped");
    assert!(cut.trace.len() >= 2, "the rate test needs two blocks to compare: {:?}", cut.trace);
    assert_eq!(full.exit, StageExit::Solver);
    assert_eq!(cut.exit, StageExit::Stalled, "the progress test never fired");
    assert!(cut.res.n_iter < full.res.n_iter, "{} against {}", cut.res.n_iter, full.res.n_iter);
    assert!(!cut.trace.is_empty() && full.trace.is_empty());
    // The trace is cumulative in iterations and monotone in energy, since L-BFGS accepts
    // no uphill step.
    for w in cut.trace.windows(2) {
        assert!(w[1].n_iter > w[0].n_iter);
        assert!(w[1].energy <= w[0].energy + 1e-9);
    }
    assert!(cut.rate_last < 0.5 * cut.rate_first);
    // Stopping early costs energy but must not undo the stage: still below where it began.
    let e0 = dm.energy_gradient(&q0).0;
    assert!(cut.res.energy < e0 && cut.res.energy >= full.res.energy - 1e-9);
}

fn fixture_bendable() -> DomainBendModel {
    let (pos, segs, edges, _cls) = fixture();
    let m = fixture_model(&pos, &edges);
    build_bendable(m, &segs, &pos).unwrap()
}

#[test]
fn the_per_stack_model_gives_each_stack_its_own_six_and_frees_every_unpaired_nucleotide() {
    let bm = fixture_bendable();
    assert_eq!(bm.n_stack(), 2);
    // One domain per stack, so the rigid block is 6 per stack rather than 6 per domain.
    assert_eq!(bm.n_dom(), 2);
    assert_eq!(bm.bend_offset(), 12);
    // No attachment pass: the two unpaired nucleotides keep three coordinates each, where
    // the domain-grouped model binds them (see the attachment test above).
    assert_eq!(bm.n_bound(), 0);
    assert_eq!(bm.n_loose(), 2);
    assert_eq!(bm.n_param(), 12 + 4 + 6);
}

#[test]
fn the_per_stack_zero_iterate_reproduces_the_incoming_geometry_exactly() {
    let bm = fixture_bendable();
    let pos = bm.positions(&bm.zero_params());
    let mut worst = 0.0_f64;
    for i in 0..pos.len() {
        worst = worst.max(crate::geom::norm(sub(pos.row(i), bm.pos0.row(i))));
    }
    // The stage must be able to hand its input straight back, or a refused polish would
    // still have moved the structure.
    assert!(worst < 1e-12, "zero parameters moved a nucleotide by {worst:e} nm");
}

#[test]
fn the_per_stack_model_reaches_at_least_as_low_as_the_domain_grouped_one() {
    let (pos, segs, edges, cls) = fixture();
    let travelling = std::collections::BTreeSet::new();
    let mut dm = build_domain_bend(
        fixture_model(&pos, &edges),
        &segs,
        &[vec![0, 1]],
        &pos,
        &edges,
        &cls,
        &travelling,
        &[],
    )
    .unwrap()
    .0;
    let mut bm = build_bendable(fixture_model(&pos, &edges), &segs, &pos).unwrap();
    let (rd, _) = relax_dombend_q(&mut dm, None, 1e-10, 20_000, true);
    let (rb, _) = relax_dombend_q(&mut bm, None, 1e-10, 20_000, true);
    // Ungrouping is a strict widening of the parameterisation - the domain's pose is still
    // reachable, with both stacks taking the same six - so the wider model cannot end
    // above the narrower one. This is the property the accept/reject guard rests on.
    assert!(
        rb.energy <= rd.energy + 1e-9,
        "per-stack {} ended above domain-grouped {}",
        rb.energy,
        rd.energy
    );
}

#[test]
fn the_polish_stage_descends_and_reports_the_geometry_it_handed_on() {
    let (pos, segs, edges, _cls) = fixture();
    let mut m = fixture_model(&pos, &edges);
    let (out, rep) = polish_positions(&mut m, &segs, &pos, 20_000, true).unwrap();
    assert_eq!(rep.n_stack, 2);
    assert!(rep.energy_out <= rep.energy_in, "E {} rose from {}", rep.energy_out, rep.energy_in);
    assert!(rep.accepted, "a descending polish must be accepted");
    assert!(rep.rmsd_nm > 1e-6, "the stage returned its input unchanged");
    // The returned coordinates are the ones the report describes, not a re-derived set.
    let eg = m.energy_gradient_full(&out, false, false);
    assert!((eg.energy - rep.energy_out).abs() < 1e-9);
}

#[test]
fn a_zero_budget_polish_still_takes_one_line_search_and_is_labelled_capped() {
    let (pos, segs, edges, _cls) = fixture();
    let mut m = fixture_model(&pos, &edges);
    let (_out, rep) = polish_positions(&mut m, &segs, &pos, 0, true).unwrap();
    // The driver increments and then tests the cap (`lbfgs.rs`: `n_iter += 1` precedes
    // `n_iter >= opt.maxiter`), so a zero budget is NOT a no-op - it takes one full
    // iteration and stops. That is the whole reason the flag pair is refused at config
    // load rather than treated as flag-off: a run named bend_polish = true with a zero
    // budget would move the structure by a step no report describes as a stage.
    assert_eq!(rep.n_iter, 1, "a zero budget takes the driver's first iteration");
    assert_eq!(rep.termination, crate::model::Termination::IterationCap);
    assert!(rep.rmsd_nm > 0.0, "the line search moved nothing, so the refusal is unneeded");
}

#[test]
fn the_polish_leaves_the_callers_own_stiffnesses_untouched() {
    let (pos, segs, edges, _cls) = fixture();
    let mut m = fixture_model(&pos, &edges);
    let k_before = m.stretch.k_edge.clone();
    let rest_before = m.stretch.rest_len.clone();
    polish_positions(&mut m, &segs, &pos, 2_000, true).unwrap();
    // The stage runs on a clone. Asserted rather than trusted: a rest or a stiffness
    // surviving the handoff would make every metric after it describe a different model.
    assert_eq!(m.stretch.k_edge, k_before);
    assert_eq!(m.stretch.rest_len, rest_before);
}

/// A term that reads every coordinate, for the pooled drive's tests: two of them make a model
/// the standing threads take.
#[derive(Debug, Clone)]
struct Wobble(f64);

impl crate::solve::term::Term for Wobble {
    fn name(&self) -> &'static str {
        "wobble"
    }
    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let mut e = 0.0;
        for i in 0..pos.len() {
            let p = pos.row(i);
            let s = (self.0 * p[0]).sin() * (p[1] + 0.3 * p[2]);
            e += 1e-3 * s * s;
            grad[3 * i] += 2e-3 * s * self.0 * (self.0 * p[0]).cos() * (p[1] + 0.3 * p[2]);
            grad[3 * i + 1] += 2e-3 * s * (self.0 * p[0]).sin();
            grad[3 * i + 2] += 2e-3 * s * 0.3 * (self.0 * p[0]).sin();
        }
        e
    }
    fn box_clone(&self) -> Box<dyn crate::solve::term::Term> {
        Box::new(self.clone())
    }
}

/// The fixture's two stacks with a chain of loose nucleotides after them, long enough that
/// the drive's elastic model takes the standing threads, and two attached terms.
fn pool_sized_dombend() -> DomainBendModel {
    dombend_of(crate::solve::pool::POOL_MIN_NT + 23)
}

/// [`pool_sized_dombend`] at `n` nucleotides.
fn dombend_of(n: usize) -> DomainBendModel {
    let (pos, segs, mut edges, mut cls) = fixture();
    let n0 = pos.len();
    let mut rows: Vec<Vec3> = pos.rows().collect();
    for i in n0..n {
        let t = (i - n0) as f64 * 0.41;
        rows.push([6.0 + 0.9 * t.cos(), 0.9 * t.sin(), 0.06 * (i - n0) as f64]);
    }
    for i in n0 - 1..n - 1 {
        edges.push((i, i + 1));
        cls.push(cls[0]);
    }
    let pos = Positions::from_rows(&rows);
    let mut m = fixture_model(&pos, &edges);
    m.terms.capsule = Some(Box::new(Wobble(0.7)));
    m.terms.crossover = Some(Box::new(Wobble(1.9)));
    let travelling = std::collections::BTreeSet::new();
    build_domain_bend(m, &segs, &[vec![0], vec![1]], &pos, &edges, &cls, &travelling, &[])
        .unwrap()
        .0
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// `f(m)` on a thread whose minimisations are serial (as a conformer search's are).
fn on_a_serial_thread<M: Send, R: Send>(m: M, f: impl FnOnce(M) -> R + Send) -> R {
    std::thread::scope(|sc| {
        sc.spawn(move || {
            crate::solve::pool::set_serial_on_this_thread(true);
            f(m)
        })
        .join()
        .unwrap()
    })
}

#[test]
fn the_pooled_evaluation_gives_the_serial_bits_and_returns_the_model() {
    let mut dm = pool_sized_dombend();
    let q = probe(&dm);
    let (e, g) = dm.energy_gradient(&q);
    let n = dm.elastic.n();
    let (ep, gp) = dm.with_evaluator(|m, eval| m.energy_gradient_via(&q, eval));
    assert_eq!(e.to_bits(), ep.to_bits());
    assert_eq!(bits(&g), bits(&gp));
    // The elastic model is back, terms and all.
    assert_eq!((dm.elastic.n(), dm.elastic.terms.attached_mut().len()), (n, 2));
    assert_eq!(dm.energy_gradient(&q).0.to_bits(), e.to_bits());
}

#[test]
fn a_pooled_drive_stage_is_the_serial_one_bit_for_bit() {
    // Runs whose evaluations pool where the machine has four cores or more, against the same runs on
    // a thread the pool leaves serial: every iterate, so the result, must agree to the bit.
    let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    let dm = pool_sized_dombend();
    assert!(
        cores < 4 || crate::solve::pool::workers_for(dm.elastic.n(), 2, cores, None) > 0,
        "the fixture is below the pool's size, so this test would compare serial with serial"
    );
    let q0 = probe(&dm);
    let run_plain = |mut m: DomainBendModel| relax_dombend_q(&mut m, Some(&q0), 1e-10, 150, true);
    let run_watched = |mut m: DomainBendModel| {
        let r = run_stage(&mut m, &q0, 150, 20, 0.5, true, &mut lbfgs::NoObserver).unwrap();
        (
            r.res,
            r.q,
            r.exit,
            r.trace.len(),
            r.trace.iter().map(|t| t.descent_fraction.to_bits()).collect::<Vec<_>>(),
        )
    };
    let (pooled, serial) = (run_plain(dm.clone()), on_a_serial_thread(dm.clone(), run_plain));
    assert_eq!(bits(&pooled.1), bits(&serial.1), "the reduced iterate");
    assert_eq!(bits(pooled.0.pos.as_slice()), bits(serial.0.pos.as_slice()));
    assert_eq!(
        (pooled.0.energy.to_bits(), pooled.0.n_iter),
        (serial.0.energy.to_bits(), serial.0.n_iter)
    );
    let (wp, ws) = (run_watched(dm.clone()), on_a_serial_thread(dm.clone(), run_watched));
    assert_eq!(bits(&wp.1), bits(&ws.1), "the watched stage's iterate");
    assert_eq!(bits(wp.0.pos.as_slice()), bits(ws.0.pos.as_slice()));
    assert_eq!(
        (wp.0.energy.to_bits(), wp.0.n_iter, wp.2, wp.3),
        (ws.0.energy.to_bits(), ws.0.n_iter, ws.2, ws.3)
    );
    assert!(wp.3 > 0, "the stall watch read at least one block, so its evaluations were compared");
    assert_eq!(wp.4, ws.4, "the stall watch's descent fractions");
}

/// `f()` with the process-wide thread cap at `cap` (0: none), the cap restored after.
fn capped<R>(cap: usize, f: impl FnOnce() -> R) -> R {
    crate::solve::pool::set_thread_cap(cap);
    let out = f();
    crate::solve::pool::set_thread_cap(0);
    out
}

#[test]
fn a_capped_solve_is_the_uncapped_one_bit_for_bit() {
    let _g =
        crate::solve::pool::CAP_TEST_LOCK.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    // The drive stage under no cap (pooled where the machine allows), a cap of two (one worker)
    // and a cap of one (serial): every iterate, so the result, agrees to the bit.
    let mut dm = pool_sized_dombend();
    dm.elastic.terms.kl_coax = Some(Box::new(Wobble(1.3)));
    let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    let n = dm.elastic.n();
    assert!(
        cores < 6 || crate::solve::pool::workers_for(n, 3, cores, None) == 2,
        "uncapped, the fixture's three terms take two workers"
    );
    assert_eq!(crate::solve::pool::workers_for(n, 3, cores, Some(2)), usize::from(cores >= 4));
    let q0 = probe(&dm);
    let run = |cap: usize| {
        let mut m = dm.clone();
        let r = capped(cap, || relax_dombend_q(&mut m, Some(&q0), 1e-10, 150, true));
        (bits(&r.1), bits(r.0.pos.as_slice()), r.0.energy.to_bits(), r.0.n_iter)
    };
    let free = run(0);
    assert!(free.3 > 0, "the stage took no iteration, so nothing was compared");
    assert_eq!(run(2), free, "a cap of two threads");
    assert_eq!(run(1), free, "a cap of one thread");

    // A single evaluation of a model past the size that spreads its terms over threads of
    // their own, with three terms: uncapped every term on a thread, a cap of two in two
    // rounds, a cap of one serial.
    let mut big = dombend_of(crate::solve::elastic::PARALLEL_TERMS_MIN_NT + 23).elastic;
    big.terms.kl_coax = Some(Box::new(Wobble(1.3)));
    assert_eq!(big.terms.attached_mut().len(), 3);
    let p = big.pos0.clone();
    let mut eval = |cap: usize| {
        let eg = capped(cap, || big.energy_gradient_full(&p, false, true));
        (eg.energy.to_bits(), bits(&eg.grad))
    };
    let free = eval(0);
    assert_eq!(eval(2), free, "a cap of two threads");
    assert_eq!(eval(1), free, "a cap of one thread");
}
