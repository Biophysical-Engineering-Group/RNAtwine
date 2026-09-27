use super::*;

/// An ideal A-form-like duplex in oxDNA backbone-site coordinates: the pair
/// midpoints orbit the axis. `axis` is +z, first pair at the origin.
fn duplex(
    n_bp: usize,
    twist_deg: f64,
    rise: f64,
    r_bb: f64,
    delta_deg: f64,
) -> (Positions, Vec<(usize, usize)>) {
    let mut rows = Vec::new();
    let d = delta_deg.to_radians();
    for k in 0..n_bp {
        let om = twist_deg.to_radians() * k as f64;
        rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
    }
    for k in 0..n_bp {
        let om = twist_deg.to_radians() * k as f64 + d;
        rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
    }
    let pairs: Vec<(usize, usize)> = (0..n_bp).map(|k| (k, n_bp + k)).collect();
    (Positions::from_rows(&rows), pairs)
}

/// `stack_axis` on the [`duplex`] fixture, computed by the Python
/// `solve.junction.stack_axis` this function ports, at `n_bp = 11` and
/// `n_bp = 7`.
///
/// These are **parity values, not ideal values**: the fixture's true axis is
/// exactly `+z`, and Python's screw fit lands 4.47 deg off it at 11 bp and
/// 7.59 deg off at 7 bp. That gap is the documented `stack_axis` bias — the
/// reason domain rule 7 forbids reading junction angles from a single design —
/// and reproducing it is the requirement. A Rust implementation that returned
/// `+z` would be *more accurate* and would still be a port failure, because
/// every rest angle downstream is set from this function's output.
///
/// # Provenance — read this before editing these numbers
///
/// Extracted with `repr(float(v))` and cross-checked against `float.hex(v)`,
/// which round-trip every bit of an `f64`. **Do not copy them from a printed
/// numpy array**: numpy's default repr shows 8 significant digits, and a
/// constant transcribed from one diverges from the true value at the 8th digit
/// — enough to fail the 1e-15 assertion below while looking correct on
/// inspection. That mistake was made and caught here; the tolerance is what
/// caught it, which is the argument for keeping it tight.
///
/// Regenerate with:
///
/// ```text
/// cd RNAtwine && PYTHONPATH=src python -c "
/// import numpy as np; from rnatwine.solve import junction as JN
/// # ... build the duplex fixture, then:
/// print([repr(float(v)) for v in JN.stack_axis(P, pairs)])"
/// ```
const PY_STACK_AXIS_11: [f64; 3] =
    [0.011_333_599_754_349_085, 0.077_030_055_058_721_7, 0.996_964_352_489_224_4];
const PY_STACK_AXIS_7: [f64; 3] =
    [0.086_193_069_851_564_62, -0.100_173_318_441_033_39, 0.991_229_570_272_232_5];

#[test]
fn stack_axis_reproduces_pythons_screw_fit_including_its_bias() {
    for (n, want) in [(11usize, PY_STACK_AXIS_11), (7, PY_STACK_AXIS_7)] {
        let (pos, pairs) = duplex(n, 32.73, 0.281, 0.7553, 81.39);
        let ax = stack_axis(&pos, &pairs);
        for k in 0..3 {
            // 1e-15 tolerance: looser would hide a genuine method divergence from numpy.
            assert!(
                (ax[k] - want[k]).abs() < 1e-15,
                "n={n} component {k}: got {ax:?}, Python {want:?}"
            );
        }
        // It points along the stack's own progression, as the sign fix-up
        // guarantees.
        assert!(ax[2] > 0.0, "n={n}: {ax:?}");
    }
}

#[test]
fn stack_axis_beats_a_midpoint_line_fit_on_the_same_duplex() {
    // SVD-of-midpoints reads the spiral as a bent rod; screw fit is far closer.
    let (pos, pairs) = duplex(7, 32.73, 0.281, 0.7553, 81.39);
    let mids = bp_midpoints(&pos, &pairs);
    let (vt, _) = crate::linalg::svd_right_centred(&mids);
    let line_tilt = vt[0][2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    let screw_tilt = stack_axis(&pos, &pairs)[2].abs().clamp(-1.0, 1.0).acos().to_degrees();
    assert!(
        screw_tilt < 8.0 && line_tilt > 4.0 * screw_tilt,
        "screw {screw_tilt:.2} deg should beat the line fit {line_tilt:.2} deg by 4x"
    );
}

#[test]
fn a_two_pair_stack_falls_back_to_the_end_to_end_direction() {
    let (pos, pairs) = duplex(2, 32.73, 0.281, 0.7553, 81.39);
    let ax = stack_axis(&pos, &pairs);
    let mids = bp_midpoints(&pos, &pairs);
    let want = normalized(sub(mids[1], mids[0]), 0.0).unwrap();
    for k in 0..3 {
        assert!((ax[k] - want[k]).abs() < 1e-12);
    }
}

/// One 12-bp duplex read as two 6-bp stacks: the same helix, continuous in
/// phase, with a nick - what a coaxial junction actually is.
fn split_duplex(n_bp: usize) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (pos, pairs) = duplex(2 * n_bp, 32.73, 0.281, 0.7553, 81.39);
    let segs = vec![pairs[..n_bp].to_vec(), pairs[n_bp..].to_vec()];
    (pos, segs)
}

#[test]
fn two_collinear_touching_stacks_classify_as_coaxial() {
    let (pos, segs) = split_duplex(6);
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    assert_eq!(js.len(), 1, "one junction between two stacks");
    assert_eq!(js[0].kind, JunctionKind::Coaxial, "{:?}", js[0]);
    assert_eq!(js[0].n_linker, 0, "sequence-adjacent, no linker");
    assert!(
        js[0].end_sep_nm < COAXIAL_END_SEP_NM,
        "end separation {} nm must be under the {} nm cut",
        js[0].end_sep_nm,
        COAXIAL_END_SEP_NM
    );
    // Ideal rest, since no reference was supplied. The axes are parallel so
    // the built angle is near 0.
    assert!(js[0].rest_angle.abs() < 1e-12, "rest {}", js[0].rest_angle);
    assert_eq!(js[0].k_theta, COAXIAL_K_THETA);
}

#[test]
fn a_reference_angle_overrides_the_ideal_coaxial_rest() {
    let (pos, segs) = split_duplex(6);
    let mut refs = BTreeMap::new();
    refs.insert((0usize, 1usize), 0.123_f64);
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, Some(&refs), None);
    assert_eq!(js[0].kind, JunctionKind::Coaxial);
    assert!((js[0].rest_angle - 0.123).abs() < 1e-15);
    // `junction_reference` round-trips: measuring a design and feeding the
    // result back leaves every junction at zero deviation by construction.
    let measured = junction_reference(&pos, &segs, COAXIAL_K_THETA);
    let js2 = find_junctions(&pos, &segs, COAXIAL_K_THETA, Some(&measured), None);
    for r in junction_report(&js2) {
        assert!(r.deviation_deg < 1e-9, "{r:?}");
    }
}

#[test]
fn a_sideways_displaced_stack_classifies_as_crossover_not_coaxial() {
    // Second half displaced by one helix diameter: end separation rejects `coaxial`.
    let (pos, segs) = split_duplex(6);
    let n1 = segs[0].len();
    let moved: Vec<Vec3> = pos
        .rows()
        .enumerate()
        .map(|(i, r)| {
            let in_b = segs[1].iter().any(|&(a, b)| a == i || b == i);
            if in_b {
                [r[0] + 2.3, r[1], r[2]]
            } else {
                r
            }
        })
        .collect();
    let pos = Positions::from_rows(&moved);
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    assert_eq!(js.len(), 1);
    assert_eq!(js[0].kind, JunctionKind::Crossover, "{:?}", js[0]);
    assert!(js[0].end_sep_nm > COAXIAL_END_SEP_NM);
    // Crossover rest is the built angle when no reference is given: there is
    // no ideal to fall back on.
    assert!((js[0].rest_angle - js[0].built_angle).abs() < 1e-15);
    assert_eq!(n1, 6);
}

#[test]
fn an_unpaired_gap_classifies_as_a_linker_with_length_scaled_stiffness() {
    // Linker uses two separately-numbered duplexes, not gaps in `split_duplex`.
    let (a, apairs) = duplex(6, 32.73, 0.281, 0.7553, 81.39); // nts 0..11
    let mut rows: Vec<Vec3> = a.rows().collect();
    rows.push([0.0, 0.0, 2.0]); // 12: unpaired
    rows.push([0.0, 0.0, 2.3]); // 13: unpaired
    let base = rows.len(); // 14
                           // Second duplex, collinear and further along +z, so only the gap decides.
    for r in a.rows() {
        rows.push([r[0], r[1], r[2] + 2.6]);
    }
    let pos = Positions::from_rows(&rows);
    let segs = vec![apairs.clone(), apairs.iter().map(|&(i, j)| (base + i, base + j)).collect()];
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    assert_eq!(js.len(), 1, "{js:?}");
    assert_eq!(js[0].kind, JunctionKind::Linker, "{:?}", js[0]);
    assert_eq!(js[0].seq_gap, 3, "nt 11 to nt 14");
    assert_eq!(js[0].n_linker, 2);
    assert!((js[0].k_theta - LINKER_K_THETA_1NT / 2.0).abs() < 1e-12);
    // Linker rest is the built angle, like a crossover: an unpaired hinge has
    // no ideal angle either.
    assert!((js[0].rest_angle - js[0].built_angle).abs() < 1e-15);
}

#[test]
fn coaxial_stack_edges_restrain_the_closest_nucleotide_pair() {
    let (pos, segs) = split_duplex(6);
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    let (e, r, k) = coaxial_stack_edges(&pos, &segs, None, COAXIAL_K_SEP, &js).unwrap();
    assert_eq!(e.len(), 1, "one coaxial junction, one edge");
    assert_eq!(k, vec![COAXIAL_K_SEP]);
    // The rest length is read off the built geometry and must equal the true
    // minimum over the end-nucleotide combinations.
    let mut want = f64::INFINITY;
    for &u in &[segs[0][0].0, segs[0][0].1, segs[0][5].0, segs[0][5].1] {
        for &v in &[segs[1][0].0, segs[1][0].1, segs[1][5].0, segs[1][5].1] {
            want = want.min(dist(pos.row(u), pos.row(v)));
        }
    }
    assert!((r[0] - want).abs() < 1e-15, "rest {} vs min {}", r[0], want);
    // It is a backbone-site separation, not the base-pair midpoint constant.
    assert!(
        (r[0] - COAXIAL_MIDPOINT_SEP_NM).abs() > 0.02,
        "rest {} should differ from the midpoint separation {}",
        r[0],
        COAXIAL_MIDPOINT_SEP_NM
    );
}

#[test]
fn coaxial_stack_edges_refuse_the_midpoint_separation_as_a_rest_length() {
    let (pos, pairs) = duplex(6, 32.73, 0.281, 0.7553, 81.39);
    let segs = vec![pairs];
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    let e = coaxial_stack_edges(&pos, &segs, Some(COAXIAL_MIDPOINT_SEP_NM), COAXIAL_K_SEP, &js);
    assert!(e.is_err(), "the documented pre-strain trap must be rejected");
    // A different explicit rest length is fine.
    assert!(coaxial_stack_edges(&pos, &segs, Some(0.509), COAXIAL_K_SEP, &js).is_ok());
}

#[test]
fn linker_stiffness_falls_off_with_length_and_zero_means_coaxial() {
    assert_eq!(linker_stiffness(0), COAXIAL_K_THETA);
    assert_eq!(linker_stiffness(1), LINKER_K_THETA_1NT);
    assert!((linker_stiffness(4) - 10.0).abs() < 1e-12);
}

#[test]
fn min_abs_difference_matches_the_quadratic_form() {
    let xs = [3usize, 9, 40];
    let ys = [12usize, 41, 100];
    let mut want = usize::MAX;
    for &x in &xs {
        for &y in &ys {
            want = want.min(x.abs_diff(y));
        }
    }
    assert_eq!(min_abs_difference(&xs, &ys), want);
    assert_eq!(min_abs_difference(&[5], &[5]), 0);
}

/// Two 6-bp stacks 10 nm apart, numbered one after the other: nucleotides 0..12 and 12..24.
fn two_distant_stacks() -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (a, pa) = duplex(6, 32.73, 0.281, 0.7553, 81.39);
    let mut rows: Vec<Vec3> = a.rows().collect();
    rows.extend(a.rows().map(|r| [r[0] + 10.0, r[1], r[2]]));
    let pb: Vec<(usize, usize)> = pa.iter().map(|&(i, j)| (i + 12, j + 12)).collect();
    (Positions::from_rows(&rows), vec![pa, pb])
}

#[test]
fn stacks_numbered_next_to_each_other_across_a_strand_break_are_not_joined() {
    use crate::model::strands::{StrandSource, Strands};
    let (pos, segs) = two_distant_stacks();
    // One strand: a crossover between them (sequence gap 1, far apart, so not coaxial).
    let one = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, Some(&Strands::single(24)));
    assert_eq!(one.len(), 1);
    assert_eq!(one[0].kind, JunctionKind::Crossover);
    assert_eq!(one, find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None), "None is one strand");
    // A strand break between nucleotides 11 and 12, as between two assembly copies: nothing.
    let two = Strands::from_starts(&[0, 12], 24, StrandSource::Topology).expect("two strands");
    assert!(find_junctions(&pos, &segs, COAXIAL_K_THETA, None, Some(&two)).is_empty());
}

#[test]
fn a_coaxial_stack_across_a_nick_is_kept() {
    use crate::model::strands::{StrandSource, Strands};
    let (pos, segs) = split_duplex(6);
    // Strand A runs 0..12, strand B 12..24; break it at the nick between the two stacks.
    let nicked =
        Strands::from_starts(&[0, 6, 12, 18], 24, StrandSource::Topology).expect("strands");
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, Some(&nicked));
    assert_eq!(js.len(), 1);
    assert_eq!(js[0].kind, JunctionKind::Coaxial, "{:?}", js[0]);
}
