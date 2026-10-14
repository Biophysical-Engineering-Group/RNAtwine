use super::*;
use crate::solve::junction::{find_junctions, COAXIAL_K_THETA};
use crate::solve::termcheck::central_difference_max_rel;

/// The instance's saturation cap in pN*nm. Every instance built here is capped; an
/// uncapped one has no cap to read and the test that wants one says so.
fn cap_of(t: &CrossoverAngle) -> f64 {
    t.cap.expect("this instance was built with a cap")
}

/// Two side-by-side stacks joined at one end - the geometry of a real
/// lattice crossover; `bend_deg` sets the angle between the two arms.
pub(super) fn crossover_pair(
    n_bp: usize,
    bend_deg: f64,
    sep: f64,
) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let rise = 0.281_f64;
    let th = bend_deg.to_radians();
    let mut rows: Vec<Vec3> = vec![[0.0; 3]; 4 * n_bp];
    let mut segs: Vec<Vec<(usize, usize)>> = Vec::new();
    // Arm directions: A straight down -z, B up +z rotated by `bend_deg` in x-z,
    // so the angle between (A - J) and (B - J) is 180 - bend_deg.
    let dirs = [[0.0, 0.0, -1.0], [th.sin(), 0.0, th.cos()]];
    let origins = [[0.0, 0.0, 0.0], [sep, 0.0, 0.0]];
    for arm in 0..2 {
        let (d, o) = (dirs[arm], origins[arm]);
        // Rung offset perpendicular to the arm and to x-z, so each pair has
        // width and `stack_axis` has a frame to work with.
        let perp = [0.0, 1.0, 0.0];
        let mut seg = Vec::with_capacity(n_bp);
        for k in 0..n_bp {
            // Interleave: proximal pairs of the two stacks get adjacent indices.
            let i = 2 * (arm + 2 * k);
            let t = rise * k as f64;
            rows[i] = [
                o[0] + d[0] * t - 0.51 * perp[0],
                o[1] + d[1] * t - 0.51 * perp[1],
                o[2] + d[2] * t - 0.51 * perp[2],
            ];
            rows[i + 1] = [
                o[0] + d[0] * t + 0.51 * perp[0],
                o[1] + d[1] * t + 0.51 * perp[1],
                o[2] + d[2] * t + 0.51 * perp[2],
            ];
            seg.push((i, i + 1));
        }
        segs.push(seg);
    }
    (Positions::from_rows(&rows), segs)
}

fn term_for(
    pos: &Positions,
    segs: &[Vec<(usize, usize)>],
    band: Option<(f64, f64)>,
) -> CrossoverAngle {
    let js = find_junctions(pos, segs, COAXIAL_K_THETA, None, None);
    CrossoverAngle::new(
        pos,
        segs,
        crate::units::NATURAL_CROSSOVER_ANGLE_DEG,
        band,
        CROSSOVER_K_BAND,
        Some(CROSSOVER_CAP_KCAL),
        N_REF_BP,
        MIN_STACK_BP,
        &js,
        MAX_BUILT_BEND_DEG,
        1.0,
    )
}

#[test]
fn the_rest_angle_is_the_supplement_of_the_rest_bend() {
    let (pos, segs) = crossover_pair(11, 0.0, 2.3);
    let t = term_for(&pos, &segs, None);
    // 24.1 deg of bend means a 155.9 deg three-point angle.
    assert!(
        (t.rest.to_degrees() - (180.0 - 24.1)).abs() < 1e-12,
        "rest {} deg",
        t.rest.to_degrees()
    );
}

/// The measured three-point angle of the fixture, degrees.
///
/// NOT `180 - bend_deg`: centroid arms start from a point offset toward stack B, not stack A's axis.
fn built_angle(t: &CrossoverAngle) -> f64 {
    assert_eq!(t.len(), 1, "fixture should yield exactly one record");
    t.recs[0].built_angle_deg
}

#[test]
fn a_forced_parallel_crossover_is_strained_at_the_built_geometry() {
    // Unlike other angle terms, this one is nonzero at the input: an origami
    // holds its crossovers near collinear while a free one prefers to bend.
    let (pos, segs) = crossover_pair(11, 0.0, 2.3);
    let t = term_for(&pos, &segs, None);
    assert!(
        (built_angle(&t) - 180.0).abs() < 1e-9,
        "the fixture at bend=0 is exactly collinear, got {}",
        built_angle(&t)
    );
    let (e, g) = t.energy_gradient(&pos);
    assert!(e > 0.0, "a forced-parallel crossover must cost energy, got {e}");
    assert!(g.iter().any(|&x| x.abs() > 1e-9), "and must exert a restoring force");

    // A crossover at its rest angle costs nothing; rest is set to the fixture's own measured angle.
    let at_rest = CrossoverAngle::from_records(
        t.recs.clone(),
        Vec::new(),
        180.0 - built_angle(&t),
        None,
        CROSSOVER_K_BAND,
        Some(CROSSOVER_CAP_KCAL),
        1.0,
        pos.len(),
        "crossover",
    );
    let (e_rest, _) = at_rest.energy_gradient(&pos);
    // NOT zero: clamp+cancellation give exactly 1.2349718267623545e-9 here - do not "fix" to 0.
    const PY_COLLINEAR_AT_REST: f64 = 1.234_971_826_762_354_5e-9;
    assert!(
        (e_rest - PY_COLLINEAR_AT_REST).abs() < 1e-25,
        "collinear-at-rest residual {e_rest:e} vs Python's {PY_COLLINEAR_AT_REST:e}"
    );
}

#[test]
fn the_energy_saturates_at_the_cap_instead_of_growing_quadratically() {
    // A plain harmonic would invent unbounded strain; the exponential form
    // cannot exceed `cap`, and its gradient goes to zero as it saturates.
    let (pos, segs) = crossover_pair(11, 0.0, 2.3);
    let t = term_for(&pos, &segs, None);
    let (e, _) = t.energy_gradient(&pos);
    assert!(e < cap_of(&t), "energy {e} must stay under the cap {}", cap_of(&t));
    // Check the shape at both ends: near rest and near saturation.
    let ang = built_angle(&t);
    for (delta_deg, tol) in [(0.5_f64, 0.02), (2.0, 0.05)] {
        let small = CrossoverAngle::from_records(
            t.recs.clone(),
            Vec::new(),
            180.0 - (ang - delta_deg),
            None,
            CROSSOVER_K_BAND,
            Some(CROSSOVER_CAP_KCAL),
            1.0,
            pos.len(),
            "crossover",
        );
        let (e_small, _) = small.energy_gradient(&pos);
        let d = delta_deg.to_radians();
        let harmonic = 0.5 * CROSSOVER_K_BAND * d * d;
        assert!(
            (e_small - harmonic).abs() < tol * harmonic,
            "at {delta_deg} deg from rest: {e_small} should be harmonic {harmonic}"
        );
    }
    // Far from rest: saturated, so the energy approaches the cap and the
    // force dies away, leaving a far-outside crossover to feel almost nothing.
    let far = CrossoverAngle::from_records(
        t.recs.clone(),
        Vec::new(),
        180.0 - 60.0,
        None,
        CROSSOVER_K_BAND,
        Some(CROSSOVER_CAP_KCAL),
        1.0,
        pos.len(),
        "crossover",
    );
    let (e_far, g_far) = far.energy_gradient(&pos);
    assert!(
        e_far > 0.999 * cap_of(&far),
        "energy {e_far} should be saturated at the cap {}",
        cap_of(&far)
    );
    let ginf_far = g_far.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
    let ginf_near = t.energy_gradient(&pos).1.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
    assert!(
        ginf_far < 0.01 * ginf_near,
        "a saturated crossover exerts almost no force: {ginf_far:e} vs {ginf_near:e}"
    );
}

#[test]
fn the_band_is_free_inside_and_penalised_outside() {
    let band = Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG));
    // The band is on BEND (180 - angle). The fixture's bend is not the knob
    // `bend_deg` (see `built_angle`), so classify by the measured bend.
    let mut saw_inside = false;
    let mut saw_outside = false;
    for knob in [0.0_f64, 10.0, 20.0, 30.0, 40.0, 50.0] {
        let (pos, segs) = crossover_pair(11, knob, 2.3);
        let t = term_for(&pos, &segs, band);
        let bend = 180.0 - built_angle(&t);
        let (e, g) = t.energy_gradient(&pos);
        if (NATURAL_BEND_LO_DEG..=NATURAL_BEND_HI_DEG).contains(&bend) {
            saw_inside = true;
            // Inside the band: exactly zero energy and exactly zero gradient.
            assert_eq!(e, 0.0, "bend {bend} is inside the band");
            assert!(g.iter().all(|&x| x == 0.0), "and exerts no force");
        } else {
            saw_outside = true;
            assert!(e > 0.0, "bend {bend} is outside the band, E = {e}");
            // The penalty is measured to the nearest edge, not to a single
            // rest angle.
            let edge =
                if bend < NATURAL_BEND_LO_DEG { NATURAL_BEND_LO_DEG } else { NATURAL_BEND_HI_DEG };
            let d = (bend - edge).to_radians();
            let harmonic = 0.5 * CROSSOVER_K_BAND * d * d;
            // Saturating, so at or below the harmonic and never above it.
            assert!(
                e <= harmonic * 1.000_001,
                "bend {bend}: {e} must not exceed the harmonic {harmonic}"
            );
        }
    }
    assert!(saw_inside && saw_outside, "the sweep must cover both regimes");
}

#[test]
fn arms_pointing_the_same_way_are_rejected_not_restrained() {
    // Large built bend beyond MAX_BUILT_BEND_DEG means the arms point the same way, not a bending crossover.
    let (pos, segs) = crossover_pair(11, 140.0, 2.3);
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    let (accepted, rejected) =
        find_crossover_angles(&pos, &segs, N_REF_BP, MIN_STACK_BP, &js, MAX_BUILT_BEND_DEG);
    assert!(accepted.is_empty(), "a 90 deg bend must not be restrained");
    assert_eq!(rejected.len(), 1);
    assert!(rejected[0].reason.starts_with("arms not antiparallel"), "{}", rejected[0].reason);
    assert!(
        180.0 - rejected[0].built_angle_deg > MAX_BUILT_BEND_DEG,
        "bend {} should exceed {MAX_BUILT_BEND_DEG}",
        180.0 - rejected[0].built_angle_deg
    );
    // Just inside the threshold is still accepted: the cut is a real
    // boundary, not a blanket rejection of bent crossovers.
    let (pos_ok, segs_ok) = crossover_pair(11, 100.0, 2.3);
    let t_ok = term_for(&pos_ok, &segs_ok, None);
    assert_eq!(t_ok.len(), 1, "a 64 deg bend is generous but genuine");
    assert!(t_ok.rejected.is_empty());
}

#[test]
fn a_stack_shorter_than_min_bp_yields_no_record() {
    // The junction still exists — it is the angle that is unreliable below
    // 8 bp, so the triple is skipped without being recorded as rejected.
    let (pos, segs) = crossover_pair(7, 0.0, 2.3);
    let js = find_junctions(&pos, &segs, COAXIAL_K_THETA, None, None);
    assert_eq!(js.len(), 1, "the junction is found");
    let t = term_for(&pos, &segs, None);
    assert_eq!(t.len(), 0, "no reliable direction from a 7-bp stack");
    assert!(t.rejected.is_empty(), "skipped, not rejected");
    assert_eq!(t.energy_gradient(&pos).0, 0.0);
}

#[test]
fn the_gradient_matches_a_central_difference_in_both_forms() {
    // Off-collinear fixture: exact collinearity is a cusp (infinite slope) that breaks central-difference checks.
    for band in [None, Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG))] {
        let (pos, segs) = crossover_pair(11, 10.0, 2.3);
        let t = term_for(&pos, &segs, band);
        assert!(t.energy_gradient(&pos).0 > 0.0, "must be active to test");
        let touched: Vec<usize> = t
            .recs
            .iter()
            .flat_map(|r| r.far_a.iter().chain(r.mid.iter()).chain(r.far_b.iter()).copied())
            .collect();
        let worst =
            central_difference_max_rel(&pos, |p| t.energy_gradient(p), 1e-6, Some(&touched));
        assert!(worst < 1e-7, "band={band:?}: max relative error {worst:e}");
    }
}

#[test]
fn the_cosine_clamp_keeps_the_gradient_finite_on_a_collinear_triple() {
    // At exactly collinear the 1/sin factor is singular. The cosine is
    // clamped to 1 - 1e-12 rather than 1, which keeps this finite.
    let (pos, segs) = crossover_pair(11, 0.0, 2.3);
    let t = term_for(&pos, &segs, None);
    assert!((built_angle(&t) - 180.0).abs() < 1e-9);
    let (e, g) = t.energy_gradient(&pos);
    assert!(e.is_finite() && e > 0.0, "E = {e}");
    assert!(g.iter().all(|x| x.is_finite()), "a collinear triple must not produce a NaN gradient");
}

#[test]
fn the_kl_coaxial_rest_is_the_median_of_the_formed_loops_and_absent_without_one() {
    // A straight stem-KL-stem chain along +z: 6 bp of stem either side of a
    // 6-rung KL, with an A-A bulge pair at each stem/KL boundary.
    let rise = 0.281_f64;
    let mut rows: Vec<Vec3> = Vec::new();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut kl_pairs: Vec<(usize, usize)> = Vec::new();
    let mut bulges: Vec<(usize, usize)> = Vec::new();
    for k in 0..18 {
        let z = rise * k as f64;
        let a = rows.len();
        rows.push([-0.51, 0.0, z]);
        rows.push([0.51, 0.0, z]);
        match k {
            6 | 13 => bulges.push((a, a + 1)),
            7..=12 => {
                kl_pairs.push((a, a + 1));
                pairs.push((a, a + 1));
            }
            _ => pairs.push((a, a + 1)),
        }
    }
    let pos = Positions::from_rows(&rows);
    let kl = KlSpec { pairs: kl_pairs.clone() };
    let (t, info) = kl_coaxial_term(
        &pos,
        &pairs,
        std::slice::from_ref(&kl),
        &bulges,
        &crate::model::Strands::single(pos.len()),
        KL_COAX_K,
        Some(KL_COAX_CAP_KCAL),
        6.0,
        6,
        1.02,
    );
    assert_eq!(info.n_recs, 1, "{info:?}");
    assert_eq!(info.n_formed, 1, "the rung gap is at target, so formed");
    let t = t.expect("a formed loop supplies the rest angle");
    // The rest is the measured median, not a nominal 180 — the round trip
    // through `180 - rest_deg` and back must be exact.
    assert!(
        (t.rest.to_degrees() - info.rest_deg.unwrap()).abs() < 1e-12,
        "rest {} vs measured {:?}",
        t.rest.to_degrees(),
        info.rest_deg
    );
    // At the calibration design the term adds no meaningful energy — only
    // the cosine-clamp floor, since this fixture is exactly collinear.
    let (e_cal, _) = t.energy_gradient(&pos);
    assert!(e_cal < 1e-8, "the calibrated design should sit at the clamp floor, got {e_cal:e}");
    // No band on this instance: it is a single-angle restraint.
    assert!(t.band.is_none());
    assert_eq!(t.slot_name(), "kl_coax");

    // No formed loop: skip. Widen the rung gap past the tolerance.
    let mut open = pos.clone();
    for &(_, b) in &kl_pairs {
        let r = open.row(b);
        open.set_row(b, [r[0] + 2.0, r[1], r[2]]);
    }
    let (t2, info2) = kl_coaxial_term(
        &open,
        &pairs,
        std::slice::from_ref(&kl),
        &bulges,
        &crate::model::Strands::single(open.len()),
        KL_COAX_K,
        Some(KL_COAX_CAP_KCAL),
        6.0,
        6,
        1.02,
    );
    assert!(info2.rest_deg.is_none(), "no formed loop to calibrate on");
    assert!(t2.is_none(), "the term must be SKIPPED, not guessed at 180");
}

#[test]
fn median_matches_numpy_on_even_and_odd_counts() {
    assert_eq!(median(&[3.0, 1.0, 2.0]), Some(2.0));
    assert_eq!(median(&[4.0, 1.0, 3.0, 2.0]), Some(2.5));
    assert_eq!(median(&[]), None);
}

#[test]
fn an_uncapped_instance_keeps_pulling_where_a_capped_one_has_saturated() {
    // 74 deg of bend is just inside MAX_BUILT_BEND_DEG and far past saturation: the
    // capped exponential is down by ~1e-6 there, which is the regime at issue.
    let (pos, segments) = crossover_pair(12, 74.0, 2.0);
    let js = find_junctions(&pos, &segments, COAXIAL_K_THETA, None, None);
    let build = |cap: Option<f64>| {
        CrossoverAngle::new(
            &pos,
            &segments,
            crate::units::NATURAL_CROSSOVER_ANGLE_DEG,
            Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG)),
            CROSSOVER_K_BAND,
            cap,
            N_REF_BP,
            MIN_STACK_BP,
            &js,
            MAX_BUILT_BEND_DEG,
            1.0,
        )
    };
    let capped = build(Some(CROSSOVER_CAP_KCAL));
    let free = build(None);
    assert_eq!(capped.len(), free.len(), "the same triples are restrained either way");
    let (e_cap, g_cap) = capped.energy_gradient(&pos);
    let (e_un, g_un) = free.energy_gradient(&pos);
    let inf = |g: &[f64]| g.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    println!(
        "capped E {e_cap:.4} |g|inf {:.4e}; uncapped E {e_un:.4} |g|inf {:.4e}",
        inf(&g_cap),
        inf(&g_un)
    );
    // This triple is well past saturation, so the capped force has all but vanished
    // while the quadratic's grows with the deviation.
    assert!(e_un > e_cap, "the quadratic must cost more than its own softening");
    assert!(inf(&g_un) > 10.0 * inf(&g_cap), "and must still exert a restoring torque");
}

#[test]
fn inside_the_band_uncapped_is_still_free() {
    // The flag changes what happens OUTSIDE the flat-bottom band and nothing else.
    let rec = AngleRecord {
        far_a: vec![0],
        mid: vec![1],
        far_b: vec![2],
        built_angle_deg: 180.0 - 0.5 * (NATURAL_BEND_LO_DEG + NATURAL_BEND_HI_DEG),
        bodies: Some((0, 1)),
        kl: None,
    };
    let mid_bend = 0.5 * (NATURAL_BEND_LO_DEG + NATURAL_BEND_HI_DEG);
    let t = (180.0 - mid_bend).to_radians();
    let pos = Positions::from_rows(&[[t.cos(), t.sin(), 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    for cap in [Some(CROSSOVER_CAP_KCAL), None] {
        let term = CrossoverAngle::from_records(
            vec![rec.clone()],
            Vec::new(),
            crate::units::NATURAL_CROSSOVER_ANGLE_DEG,
            Some((NATURAL_BEND_LO_DEG, NATURAL_BEND_HI_DEG)),
            CROSSOVER_K_BAND,
            cap,
            1.0,
            3,
            "crossover",
        );
        let (e, g) = term.energy_gradient(&pos);
        assert_eq!(e, 0.0, "inside the band the term is free, cap = {cap:?}");
        assert!(g.iter().all(|&x| x == 0.0));
    }
}

/// Two right-handed hairpin stems of `m` pairs whose axes, each pointing away from the
/// loop at the origin, meet at `180 - bend_deg`. Numbered as real hairpins: side A's pair
/// `k` (0 = closing the loop) is `(m - 1 - k, m + k)`, side B's the same offset by `2m`.
fn two_stems(m: usize, bend_deg: f64) -> (Positions, Vec<(usize, usize)>, AngleRecord) {
    let (rise, twist, rad) = (0.28, 32.7_f64.to_radians(), 0.9);
    let half = bend_deg.to_radians() / 2.0;
    let mut rows: Vec<Vec3> = vec![[0.0; 3]; 4 * m];
    let mut pairs = Vec::new();
    for (side, sgn) in [(0usize, 1.0_f64), (1, -1.0)] {
        let ax = [sgn * half.cos(), half.sin(), 0.0];
        let e1 = [0.0, 0.0, 1.0];
        let e2 = crate::linalg::cross(ax, e1);
        for k in 0..m {
            let c0 = scale(ax, 1.0 + rise * k as f64);
            let ph = twist * k as f64;
            let at = |p: f64| {
                crate::linalg::add(
                    c0,
                    crate::linalg::add(scale(e1, rad * p.cos()), scale(e2, rad * p.sin())),
                )
            };
            let (i, j) = (side * 2 * m + m - 1 - k, side * 2 * m + m + k);
            rows[i] = at(ph);
            rows[j] = at(ph + 2.6);
            pairs.push((i, j));
        }
    }
    let rec = AngleRecord {
        far_a: (0..2 * m).collect(),
        mid: vec![m - 1, m, 3 * m - 1, 3 * m],
        far_b: (2 * m..4 * m).collect(),
        built_angle_deg: 0.0,
        bodies: None,
        kl: None,
    };
    (Positions::from_rows(&rows), pairs, rec)
}

#[test]
fn stem_axes_of_coaxial_stems_read_straight_and_a_bend_reads_as_its_angle() {
    for (bend, want) in [(0.0, 180.0), (20.0, 160.0)] {
        let (pos, pairs, rec) = two_stems(6, bend);
        let t = KlAxisTerm::from_records(
            &pos,
            &pairs,
            std::slice::from_ref(&rec),
            6,
            KL_COAX_K,
            None,
            1.0,
        );
        assert_eq!(t.len(), 1);
        let a = t.angles_deg(&pos)[0];
        assert!((a - want).abs() < 1e-6, "bend {bend}: stems read {a}, want {want}");
    }
}

#[test]
fn a_loop_whose_hairpins_are_apart_at_build_is_oriented_as_a_formed_one() {
    // An assembly's joining loop starts with its two hairpins in different copies, apart. Here
    // stem B is turned 90 degrees about z and set 10 nm off, so the loop's midpoint lies
    // beyond stem A's far end; the record must still read the formed loop as straight.
    let (formed, pairs, rec) = two_stems(6, 0.0);
    let m = 6;
    let rows: Vec<Vec3> = (0..4 * m)
        .map(|i| {
            let r = formed.row(i);
            if i < 2 * m {
                r
            } else {
                [-r[1] + 10.0, r[0] + 1.0, r[2]]
            }
        })
        .collect();
    let apart = Positions::from_rows(&rows);
    let at = |built: &Positions| {
        KlAxisTerm::from_records(built, &pairs, std::slice::from_ref(&rec), 6, KL_COAX_K, None, 1.0)
            .angles_deg(&formed)[0]
    };
    let (a_formed, a_apart) = (at(&formed), at(&apart));
    assert!((a_formed - 180.0).abs() < 1e-6, "formed at build: {a_formed}");
    assert!((a_apart - 180.0).abs() < 1e-6, "apart at build: {a_apart}, want 180");
}

#[test]
fn the_axis_term_gradient_matches_central_differences() {
    let (pos, pairs, rec) = two_stems(6, 27.0);
    for cap in [None, Some(KL_COAX_CAP_KCAL)] {
        let t = KlAxisTerm::from_records(
            &pos,
            &pairs,
            std::slice::from_ref(&rec),
            6,
            KL_COAX_K,
            cap,
            6.0,
        );
        let eg = |p: &Positions| {
            let mut tt = t.clone();
            let mut g = vec![0.0; 3 * p.len()];
            let e = crate::solve::Term::energy_gradient(&mut tt, p, &mut g);
            (e, g)
        };
        let ginf = eg(&pos).1.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        assert!(ginf > 1.0, "cap {cap:?}: the fixture exerts no force ({ginf:e})");
        let (worst, rel) =
            crate::solve::termcheck::central_difference_max_abs(&pos, eg, 1e-6, None);
        assert!(
            rel < 1e-6,
            "cap {cap:?}: worst gradient error {worst:e}, {rel:e} of |g|inf {ginf:e}"
        );
    }
}

#[test]
fn a_stem_is_walked_only_through_stacked_pairs_and_stops_at_its_end_or_reach() {
    use std::collections::HashMap;
    // closing pair (10, 20), stacked to (8, 22); (7, 23) missing (a bulge), (6, 24) beyond it
    let pm: HashMap<usize, usize> =
        [(10, 20), (9, 21), (8, 22), (6, 24)].iter().flat_map(|&(a, b)| [(a, b), (b, a)]).collect();
    assert_eq!(stacked_stem(&pm, (10, 20), 8), vec![(10, 20), (9, 21), (8, 22)]);
    assert_eq!(stacked_stem(&pm, (10, 20), 2), vec![(10, 20), (9, 21)]);
    // a 1 bp stem is just its closing pair
    let pm1: HashMap<usize, usize> = [(5, 9), (9, 5)].into_iter().collect();
    assert_eq!(stacked_stem(&pm1, (5, 9), 8), vec![(5, 9)]);
}

#[test]
fn a_loop_on_a_stem_under_three_stacked_pairs_is_skipped_and_counted() {
    let (pos, mut pairs, rec) = two_stems(6, 10.0);
    // break side A after its second pair: drop pair k = 2, (6 - 1 - 2, 6 + 2) = (3, 8)
    pairs.retain(|&p| p != (3, 8));
    let t =
        KlAxisTerm::from_records(&pos, &pairs, std::slice::from_ref(&rec), 6, KL_COAX_K, None, 1.0);
    assert_eq!((t.len(), t.n_short), (0, 1));
    // a reach longer than the stems is harmless: the walk stops at the 6th pair
    let (pos, pairs, rec) = two_stems(6, 10.0);
    let t = KlAxisTerm::from_records(
        &pos,
        &pairs,
        std::slice::from_ref(&rec),
        10,
        KL_COAX_K,
        None,
        1.0,
    );
    assert_eq!((t.len(), t.n_short), (1, 0));
    assert_eq!(t.recs[0].a.len(), 6);
}

#[test]
fn a_kl_coaxial_record_anchors_on_its_own_hairpins_not_a_nearer_bulge_elsewhere() {
    // The straight stem-KL-stem chain, plus a decoy hairpin elsewhere in the chain whose bulge
    // sits nearer the loop's first nucleotide than the loop's own bulge. An assembly packs
    // copies close enough for this; the record must still restrain the loop's own stems.
    let rise = 0.281_f64;
    let mut rows: Vec<Vec3> = Vec::new();
    let (mut pairs, mut kl_pairs, mut bulges) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..18 {
        let z = rise * k as f64;
        let a = rows.len();
        rows.push([-0.51, 0.0, z]);
        rows.push([0.51, 0.0, z]);
        match k {
            6 | 13 => bulges.push((a, a + 1)),
            7..=12 => {
                kl_pairs.push((a, a + 1));
                pairs.push((a, a + 1));
            }
            _ => pairs.push((a, a + 1)),
        }
    }
    let n_real = rows.len();
    let z_loop = rise * 7.0;
    for k in 0..6 {
        let a = rows.len();
        rows.push([-2.0 - 0.3 * k as f64, 0.6, z_loop]);
        rows.push([-2.0 - 0.3 * k as f64, 1.6, z_loop]);
        pairs.push((a, a + 1));
    }
    let decoy = rows.len();
    rows.push([-0.51, 0.15, z_loop]); // 0.15 nm from the loop's first nucleotide; its own bulge is 0.28
    rows.push([-0.51, 1.2, z_loop]);
    bulges.push((decoy, decoy + 1));
    let pos = Positions::from_rows(&rows);
    let kl = KlSpec { pairs: kl_pairs };
    let strands = crate::model::Strands::single(pos.len());
    let (recs, info) = kl_coaxial_records(
        &pos,
        &pairs,
        std::slice::from_ref(&kl),
        &bulges,
        &strands,
        6,
        1.02,
        0.5,
    );
    assert_eq!(info.n_recs, 1, "{info:?}");
    let r = &recs[0];
    assert!(
        r.far_a.iter().chain(&r.far_b).all(|&i| i < n_real),
        "a stem from the decoy hairpin was restrained: far_a {:?}, far_b {:?}",
        r.far_a,
        r.far_b
    );
}

#[test]
fn a_loop_half_is_anchored_just_inside_its_hairpins_closing_pair() {
    // pairs 0-20 ... 3-17 enclose the half 8..=13; the closing pair is 3-17, so the anchor is 4
    let mut pm = std::collections::HashMap::new();
    for k in 0..4 {
        pm.insert(k, 20 - k);
        pm.insert(20 - k, k);
    }
    assert_eq!(super::closing_flank(&pm, 8, 13), Some(4));
    // a half that starts right after its closing pair has no flank to anchor on
    assert_eq!(super::closing_flank(&pm, 4, 13), None);
    // a half no pair encloses
    assert_eq!(super::closing_flank(&pm, 22, 25), None);
}

#[test]
fn the_kl_coaxial_term_skips_alpha_loops_and_duplex_joins_only() {
    let duplex = vec!["R5#0->L5#1".to_string()];
    assert!(kl_coax_restrains(6, "1", &duplex), "a 180KL");
    assert!(kl_coax_restrains(7, "2", &duplex), "a 120KL");
    assert!(kl_coax_restrains(6, "R5#1->L5#2", &duplex), "a join on its library motif");
    assert!(!kl_coax_restrains(crate::model::akl_motif::N_BP, "3", &[]), "an alpha kissing loop");
    assert!(!kl_coax_restrains(6, "R5#0->L5#1", &duplex), "a join on the duplex register");
}

#[test]
fn a_kl_coaxial_stem_walk_stops_at_a_strand_end() {
    // The straight stem-KL-stem chain with a strand boundary between nucleotides 11 and 12:
    // the loop's first anchor is 12, the first nucleotide of the second strand, so walking
    // down from it reaches the other strand's stem by index.
    let rise = 0.281_f64;
    let mut rows: Vec<Vec3> = Vec::new();
    let (mut pairs, mut kl_pairs, mut bulges) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..18 {
        let z = rise * k as f64;
        let a = rows.len();
        rows.push([-0.51, 0.0, z]);
        rows.push([0.51, 0.0, z]);
        match k {
            6 | 13 => bulges.push((a, a + 1)),
            7..=12 => {
                kl_pairs.push((a, a + 1));
                pairs.push((a, a + 1));
            }
            _ => pairs.push((a, a + 1)),
        }
    }
    let pos = Positions::from_rows(&rows);
    let kl = KlSpec { pairs: kl_pairs };
    let records = |strands: &crate::model::Strands| {
        kl_coaxial_records(&pos, &pairs, std::slice::from_ref(&kl), &bulges, strands, 6, 1.02, 0.5)
            .0
    };
    let one = records(&crate::model::Strands::single(pos.len()));
    assert!(one[0].far_a.iter().any(|&i| i < 12), "one strand: the walk runs down to 6-11");
    let two = crate::model::Strands::from_starts(
        &[0, 12],
        pos.len(),
        crate::model::StrandSource::Topology,
    )
    .expect("two strands");
    let r = records(&two);
    assert_eq!(r.len(), 1);
    assert!(
        r[0].far_a.iter().chain(&r[0].far_b).all(|&i| i >= 12),
        "a stem walked across the strand end: far_a {:?}, far_b {:?}",
        r[0].far_a,
        r[0].far_b
    );
}
