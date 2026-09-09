use super::*;
use crate::duplex::build_duplex;
use crate::residues::{atom, rnalib};
use rnatwine_core::geom::dist;

/// An ideal duplex's C1' sites as a coarse stack: `(seg, pos, seq)`.
///
/// Pair `k` is `(k, 2n - 1 - k)` so the `.0` slot ascends and the `.1` slot
/// descends, which is the convention the exporter's segments carry.
fn ideal_stack(seq: &str) -> (Vec<(usize, usize)>, Vec<Vec3>, Vec<char>) {
    let lib = rnalib().expect("library");
    let (a, b) = build_duplex(&lib, seq).expect("duplex");
    let n = a.len();
    let mut pos = vec![[0.0f64; 3]; 2 * n];
    let mut chars: Vec<char> = vec!['G'; 2 * n];
    let sq: Vec<char> = seq.chars().collect();
    for k in 0..n {
        pos[k] = *atom(&a[k], "C1*").expect("C1*");
        // `build_duplex` emits strand B 5' to 3', so `b[n - 1 - k]` pairs with `a[k]`.
        pos[2 * n - 1 - k] = *atom(&b[n - 1 - k], "C1*").expect("C1*");
        chars[k] = sq[k];
        chars[2 * n - 1 - k] = crate::residues::rna_comp(sq[k]).unwrap_or('G');
    }
    ((0..n).map(|k| (k, 2 * n - 1 - k)).collect(), pos, chars)
}

#[test]
fn the_recovered_axis_is_exact_on_an_ideal_duplex() {
    let (seg, pos, _) = ideal_stack("GCGCAUGCAUGCGCAUGCAU");
    let steps = screw_axis_steps(&seg, &pos);
    assert_eq!(steps.len(), seg.len() - 2, "one screw per interior pair");
    // The A-form recursion is ONE screw in world coordinates, so every step must
    // report the same direction and the same rise; a spiralling midpoint tangent
    // would instead turn ~49 deg per step here.
    let u0 = steps[0].dir;
    for (q, s) in steps.iter().enumerate() {
        let ang = dot(u0, s.dir).clamp(-1.0, 1.0).acos().to_degrees();
        // Measured 1.5e-6 deg; the bound is loose against that. Whatever the
        // residual's origin in the generator, it is NOT a fitted axis wandering:
        // a midpoint tangent on this same input turns about 49 deg per step.
        assert!(ang < 1e-4, "step {q}: axis direction moved {ang:.2e} deg");
        assert!(
            (s.rise - bnd::RISE_ANG).abs() < 5e-3,
            "step {q}: screw rise {:.4} A, A-form is {:.2}",
            s.rise,
            bnd::RISE_ANG
        );
        assert!(
            (s.twist_deg - rnatwine_core::model::aform::TWIST_DEG).abs() < 0.05,
            "step {q}: twist {:.3} deg",
            s.twist_deg
        );
    }
    // The per-pair trace must be collinear and spaced at the rise.
    let trace = axis_trace(&seg, &pos).expect("a trace");
    for w in trace.windows(2) {
        let d = sub(w[1], w[0]);
        assert!((norm(d) - bnd::RISE_ANG).abs() < 5e-3, "axis spacing {:.4} A", norm(d));
        let ang = dot(normalized(d, 1e-12).expect("unit"), u0).clamp(-1.0, 1.0).acos().to_degrees();
        assert!(ang < 1e-3, "axis step off the screw axis by {ang:.2e} deg");
    }
    // A base pair is inclined to the axis, so its rung is NOT perpendicular:
    // the placement carries that inclination in the template, not in the frame.
    let rung = sub(pos[seg[0].1], pos[seg[0].0]);
    let inc =
        90.0 - dot(normalized(rung, 1e-12).expect("unit"), u0).clamp(-1.0, 1.0).acos().to_degrees();
    assert!(inc.abs() > 5.0, "an A-form rung reads {inc:.1} deg off perpendicular, not ~0");
}

#[test]
fn propagation_reproduces_the_ideal_duplex_it_is_given() {
    let lib = rnalib().expect("library");
    let seq = "GCGCAUGCAUGCGCAUGCAU";
    let (seg, pos, chars) = ideal_stack(seq);
    // Zero smoothing: the coarse sites ARE ideal, so the walk has nothing to fix
    // and must return the generator's own duplex.
    let (placed, fit) =
        stack_propagate(&seg, &pos, &chars, &lib, 0.0, Rise::Ideal).expect("propagate");
    let f = fit.expect("a fit");
    assert_eq!(f.n_bp, seg.len());
    println!("ideal-input C1' deviation: max {:.3e} A, median {:.3e} A", f.dev_max, f.dev_med);
    // Not zero: the generator's own duplex is a constant screw only to about
    // 2.4e-3 A over 20 pairs, which is what this bounds. The cause is in
    // `duplex`/`aform`, not here — rounding of the FORWARD step constants (9
    // significant figures) accounts for under 2e-6 A over the same run, so the
    // residual is the construction, and this test is not the place to chase it.
    assert!(f.dev_max < 5e-3, "C1' deviation from an ideal trace {:.2e} A", f.dev_max);
    // Every atom, not only the C1' the frame was built from.
    let (a, b) = build_duplex(&lib, seq).expect("duplex");
    let n = a.len();
    let mut worst = 0.0f64;
    for k in 0..n {
        for (r, nt) in [(&a[k], seg[k].0), (&b[n - 1 - k], seg[k].1)] {
            let got = placed.get(&nt).expect("a placed residue");
            for (name, v) in r {
                let w = atom(got, &prime(name)).expect("the same atom");
                worst = worst.max(dist(*v, *w));
            }
        }
    }
    println!("ideal-input worst atom displacement: {worst:.3e} A");
    assert!(worst < 1e-2, "worst atom displacement {worst:.2e} A on an ideal input");
    // The backbone is then the generator's, so O3'-P is the 1.595 A prediction.
    for k in 0..n - 1 {
        let o3 = atom(placed.get(&seg[k].0).expect("residue"), "O3'").expect("O3'");
        let p = atom(placed.get(&seg[k + 1].0).expect("residue"), "P").expect("P");
        let d = dist(*o3, *p);
        // Same 2.4e-3 A budget as the atom displacement above: the bond is a
        // prediction of the generator, reproduced here, not an input. Measured
        // worst departure 1.2e-3 A.
        assert!((d - 1.5947).abs() < 5e-3, "step {k}: O3'-P {d:.4} A");
    }
}

#[test]
fn smoothing_is_a_fixed_point_on_a_straight_axis() {
    let pts: Vec<Vec3> = (0..20).map(|k| [2.81 * f64::from(k), 1.0, -3.0]).collect();
    for lambda in [0.0, 1.0, 4.0, 1000.0] {
        let out = smooth_curve(&pts, lambda);
        let worst = pts.iter().zip(&out).map(|(a, b)| norm(sub(*a, *b))).fold(0.0, f64::max);
        assert!(worst < 1e-9, "lambda {lambda}: a straight axis moved {worst:.2e} A");
    }
}

#[test]
fn smoothing_shrinks_a_second_difference_it_is_given() {
    // One displaced node: the fit must pull it back toward its neighbours, and
    // further at a larger weight. This is the only thing the weight controls.
    let mut pts: Vec<Vec3> = (0..15).map(|k| [2.81 * f64::from(k), 0.0, 0.0]).collect();
    pts[7][1] = 1.0;
    let mut last = 1.0f64;
    for lambda in [1.0, 4.0, 16.0, 64.0] {
        let out = smooth_curve(&pts, lambda);
        let y = out[7][1];
        assert!(y < last, "lambda {lambda}: node offset {y:.4} did not shrink from {last:.4}");
        assert!(y > 0.0, "lambda {lambda}: the fit overshot to {y:.4}");
        last = y;
    }
}

#[test]
fn the_walk_keeps_the_a_form_rise_on_a_stretched_trace() {
    // A trace stretched 10 per cent along its axis: the walk is at the ideal
    // rise, so the mismatch appears as terminal drift, never as a stretched
    // backbone step. That trade is the reason the drift is reported.
    let lib = rnalib().expect("library");
    let seq = "GCGCAUGCAUGCGCAUGCAU";
    let (seg, pos, chars) = ideal_stack(seq);
    let steps = screw_axis_steps(&seg, &pos);
    let u = steps[0].dir;
    let stretched: Vec<Vec3> = pos
        .iter()
        .map(|p| {
            let a = dot(*p, u) * 0.10;
            [p[0] + a * u[0], p[1] + a * u[1], p[2] + a * u[2]]
        })
        .collect();
    let (placed, fit) =
        stack_propagate(&seg, &stretched, &chars, &lib, 0.0, Rise::Ideal).expect("propagate");
    let f = fit.expect("a fit");
    assert!(f.rise_med > 3.0, "the stretched trace should ask for {:.3} A per bp", f.rise_med);
    assert!(
        f.drift_last_ang > 1.0 && f.drift_first_ang > 1.0,
        "drift {:.2}/{:.2} A: an unrepresentable arc length must show at the ends",
        f.drift_first_ang,
        f.drift_last_ang
    );
    for k in 0..seg.len() - 1 {
        let o3 = atom(placed.get(&seg[k].0).expect("residue"), "O3'").expect("O3'");
        let p = atom(placed.get(&seg[k + 1].0).expect("residue"), "P").expect("P");
        let d = dist(*o3, *p);
        assert!((d - 1.5947).abs() < 1e-2, "step {k}: O3'-P {d:.4} A on a stretched trace");
    }
}

#[test]
fn the_trace_walk_removes_the_drift_and_pays_in_backbone_step() {
    // Same stretched trace as the ideal-rise test. Placing each pair at its own
    // axial position leaves no drift, and the arc-length excess turns up in the
    // O3'-P step instead — which is the trade the two variants exist to compare.
    let lib = rnalib().expect("library");
    let seq = "GCGCAUGCAUGCGCAUGCAU";
    let (seg, pos, chars) = ideal_stack(seq);
    let u = screw_axis_steps(&seg, &pos)[0].dir;
    let stretched: Vec<Vec3> = pos
        .iter()
        .map(|p| {
            let a = dot(*p, u) * 0.10;
            [p[0] + a * u[0], p[1] + a * u[1], p[2] + a * u[2]]
        })
        .collect();
    let (placed, fit) =
        stack_propagate(&seg, &stretched, &chars, &lib, 0.0, Rise::Trace).expect("propagate");
    let f = fit.expect("a fit");
    assert!(
        f.drift_first_ang < 0.5 && f.drift_last_ang < 0.5,
        "trace drift {:.3}/{:.3} A should be near zero",
        f.drift_first_ang,
        f.drift_last_ang
    );
    let mut worst = 0.0f64;
    for k in 0..seg.len() - 1 {
        let o3 = atom(placed.get(&seg[k].0).expect("residue"), "O3'").expect("O3'");
        let p = atom(placed.get(&seg[k + 1].0).expect("residue"), "P").expect("P");
        worst = worst.max((dist(*o3, *p) - 1.5947).abs());
    }
    assert!(worst > 0.05, "the stretched trace must strain the step; worst {worst:.3} A");
}
