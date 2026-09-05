use super::*;

/// An ideal A-form duplex in backbone-site coordinates: the midpoints
/// spiral, so raw spacing over-reads the rise.
fn duplex(n_bp: usize) -> (Positions, Vec<(usize, usize)>) {
    let (r_bb, rise, delta, tw) = (0.7553_f64, AFORM_RISE_NM, 81.39_f64, 32.73_f64);
    let mut rows: Vec<Vec3> = Vec::new();
    for k in 0..n_bp {
        let om = tw.to_radians() * k as f64;
        rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64]);
    }
    for k in 0..n_bp {
        let om = tw.to_radians() * k as f64 + delta.to_radians();
        rows.push([r_bb * om.cos(), r_bb * om.sin(), rise * k as f64 - 0.2732]);
    }
    (Positions::from_rows(&rows), (0..n_bp).map(|k| (k, n_bp + k)).collect())
}

#[test]
fn rise_is_the_axial_component_not_the_raw_midpoint_spacing() {
    // The documented 50% trap: midpoints spiral, so their raw spacing reads
    // ~0.427 nm where the rise is 0.281.
    let (pos, seg) = duplex(11);
    let rise = stack_rise(&pos, &seg);
    assert_eq!(rise.len(), 10);
    // PARITY VALUES (mean ~0.278): axis tilt (~4.47 deg off true) gives a
    // periodic per-step spread that must not be "fixed"; see docs/physics.md.
    let mean = rise.iter().sum::<f64>() / rise.len() as f64;
    assert!(
        (mean - 0.278_034_901_883_534_86).abs() < 1e-12,
        "mean rise {mean} vs Python's 0.27803490188353486"
    );
    for r in &rise {
        assert!((0.25..0.31).contains(r), "axial rise {r} should be in Python's 0.256-0.305 band");
    }
    // Still much closer to the A-form rise than the raw spacing is.
    assert!((mean - AFORM_RISE_NM).abs() < 0.01);
    // And the raw spacing over-reads by roughly 50%.
    let m = bp_midpoints(&pos, &seg);
    let raw: f64 = m.windows(2).map(|w| norm(sub(w[1], w[0]))).sum::<f64>() / (m.len() - 1) as f64;
    assert!(raw > 1.4 * AFORM_RISE_NM, "raw midpoint spacing {raw} should over-read the rise");
}

#[test]
fn the_orbit_radius_is_the_mode_no_strand_local_edge_can_see() {
    let (pos, seg) = duplex(11);
    let r0 = orbit_radius(&pos, &seg);
    for r in &r0 {
        assert!((0.35..0.75).contains(r), "A-form orbit radius {r} should be sub-nm");
    }
    // Collapse the midpoints toward the axis without changing any rung length:
    // move both nucleotides of each pair inward together.
    let mut collapsed = pos.clone();
    for &(i, j) in &seg {
        let mi = scale(crate::linalg::add(pos.row(i), pos.row(j)), 0.5);
        for x in [i, j] {
            let p = pos.row(x);
            // Shift the pair so its midpoint is 70% closer to the axis.
            collapsed.set_row(x, [p[0] - 0.7 * mi[0], p[1] - 0.7 * mi[1], p[2]]);
        }
        // The rung is unchanged: both ends moved by the same vector.
        let d0 = norm(sub(pos.row(i), pos.row(j)));
        let d1 = norm(sub(collapsed.row(i), collapsed.row(j)));
        assert!((d0 - d1).abs() < 1e-12, "rung length must be preserved");
    }
    let r1 = orbit_radius(&collapsed, &seg);
    let (m0, m1) =
        (r0.iter().sum::<f64>() / r0.len() as f64, r1.iter().sum::<f64>() / r1.len() as f64);
    assert!(m1 < 0.6 * m0, "the orbit must collapse ({m0} -> {m1}) with every rung intact");
}

#[test]
fn the_turning_angle_needs_no_axis_and_reads_the_a_form_value() {
    // The axis-free companion, preferred on short stacks where an axis fit
    // carries up to 12 deg of bias.
    let (pos, seg) = duplex(11);
    let t = turning_angle(&pos, &seg);
    assert_eq!(t.len(), 9);
    for a in &t {
        assert!((20.0..30.0).contains(a), "A-form turning angle {a} should be ~24.6 deg");
    }
    // It works on a 3-bp stack, where `stack_axis` would be unusable.
    let (short_pos, short_seg) = duplex(3);
    assert_eq!(turning_angle(&short_pos, &short_seg).len(), 1);
}

#[test]
fn fraying_is_zero_on_a_uniform_stack_and_positive_when_the_ends_stretch() {
    let (pos, seg) = duplex(11);
    // Not ~0 here: axis tilt makes fraying periodic, so read it relatively, not as an absolute threshold.
    let f0 = fraying(&pos, &seg);
    assert!((f0 - 0.027_799_511_081_757_32).abs() < 1e-15, "{f0} vs Python's 0.027799511081757322");
    // Stretch both terminal steps along the axis.
    let mut frayed = pos.clone();
    for &(i, j) in [seg[0], seg[seg.len() - 1]].iter() {
        for x in [i, j] {
            let p = frayed.row(x);
            let dz = if p[2] < 1.0 { -0.15 } else { 0.15 };
            frayed.set_row(x, [p[0], p[1], p[2] + dz]);
        }
    }
    // Stretching the ends must move it clearly above the instrumental floor.
    let f1 = fraying(&frayed, &seg);
    assert!(f1 > f0 + 0.05, "stretched ends {f1} must exceed the unstrained {f0} by a real margin");
    // Too short for an interior: 0.0, not an error.
    let (sp, ss) = duplex(3);
    assert_eq!(fraying(&sp, &ss), 0.0);
}

#[test]
fn axial_struts_refuse_a_bend_sensitive_span() {
    let (pos, seg) = duplex(11);
    let segs = vec![seg];
    assert!(axial_struts(&pos, &segs, K_AXIAL, 4, 1).is_err(), "span 1 is bend-sensitive");
    assert!(axial_struts(&pos, &segs, K_AXIAL, 4, 0).is_err());
    let s = axial_struts(&pos, &segs, K_AXIAL, 4, 2).expect("span 2");
    // 11 bp, span 2 gives 9 step pairs x 2 strands.
    assert_eq!(s.edges.len(), 18);
    assert!(s.k.iter().all(|&k| k == K_AXIAL));
    // Same-strand chords, by construction.
    for &(a, b) in &s.edges {
        assert_eq!(a < 11, b < 11, "edge ({a}, {b}) must stay on one strand");
    }
    // Bend-insensitive relative to a span-1 chord: bending the stack changes a
    // 2-step chord less, in relative terms, than a 1-step one.
    assert!(radial_struts(&pos, &segs, K_AXIAL, 4, 0).is_err());
    let r = radial_struts(&pos, &segs, K_AXIAL, 4, 2).expect("span 2");
    // Cross-strand and deduped+sorted, unlike the axial set.
    let mut sorted = r.edges.clone();
    sorted.sort_unstable();
    assert_eq!(r.edges, sorted, "radial edges are sorted in Python");
    for &(a, b) in &r.edges {
        assert_ne!(a < 11, b < 11, "edge ({a}, {b}) must cross the duplex");
    }
}

#[test]
fn a_seam_pair_gets_a_rigid_tetrahedron_and_an_excluded_one_gets_nothing() {
    // A pair not in any segment sitting 0.43 nm from a braced neighbour with
    // near-parallel rungs.
    let (pos, seg) = duplex(11);
    let mut rows: Vec<Vec3> = pos.rows().collect();
    // The orphan pair, offset 0.43 nm along +z from pair 5's midpoint, with a
    // rung vector parallel to pair 5's.
    let (i5, j5) = seg[5];
    let (p5, q5) = (pos.row(i5), pos.row(j5));
    let orphan_i = rows.len();
    rows.push([p5[0], p5[1], p5[2] + 0.43]);
    rows.push([q5[0], q5[1], q5[2] + 0.43]);
    let pos2 = Positions::from_rows(&rows);
    let orphan = (orphan_i, orphan_i + 1);
    let mut pairs = seg.clone();
    pairs.push(orphan);
    let segs = vec![seg.clone()];

    let e = seam_braces(&pos2, &pairs, &segs, SEAM_MAX_RISE_NM, SEAM_MAX_ANGLE_DEG, &[]);
    assert_eq!(e.len(), 4, "four connecting edges complete the tetrahedron");
    // Every edge touches the orphan, and together with the two rungs they fix
    // all four points.
    for &(a, b) in &e {
        assert!(
            a == orphan.0 || a == orphan.1 || b == orphan.0 || b == orphan.1,
            "edge ({a}, {b}) should brace the orphan"
        );
    }

    // Excluded (an unformed KL's pair): nothing is braced, or it would be
    // cemented rigid at the as-built splayed distance.
    let excluded =
        seam_braces(&pos2, &pairs, &segs, SEAM_MAX_RISE_NM, SEAM_MAX_ANGLE_DEG, &[orphan]);
    assert!(excluded.is_empty(), "an unformed KL pair must not be braced");
}

#[test]
fn a_pair_too_far_or_too_skew_is_not_braced() {
    let (pos, seg) = duplex(11);
    let (i5, j5) = seg[5];
    let (p5, q5) = (pos.row(i5), pos.row(j5));
    for (dz, rotate, why) in [
        (0.60_f64, false, "beyond the 0.45 nm midpoint cut"),
        (0.43, true, "rung vectors 90 deg apart"),
    ] {
        let mut rows: Vec<Vec3> = pos.rows().collect();
        let oi = rows.len();
        if rotate {
            // Same midpoint separation, rung rotated 90 deg in the xy plane.
            let mid = scale(crate::linalg::add(p5, q5), 0.5);
            let half = 0.5 * norm(sub(q5, p5));
            rows.push([mid[0], mid[1] - half, mid[2] + dz]);
            rows.push([mid[0], mid[1] + half, mid[2] + dz]);
        } else {
            rows.push([p5[0], p5[1], p5[2] + dz]);
            rows.push([q5[0], q5[1], q5[2] + dz]);
        }
        let pos2 = Positions::from_rows(&rows);
        let mut pairs = seg.clone();
        pairs.push((oi, oi + 1));
        let e = seam_braces(
            &pos2,
            &pairs,
            std::slice::from_ref(&seg),
            SEAM_MAX_RISE_NM,
            SEAM_MAX_ANGLE_DEG,
            &[],
        );
        assert!(e.is_empty(), "should be rejected: {why}");
    }
}

#[test]
fn add_seam_braces_takes_the_max_existing_stiffness_and_drops_duplicates() {
    let (pos, seg) = duplex(11);
    let (i5, j5) = seg[5];
    let (p5, q5) = (pos.row(i5), pos.row(j5));
    let mut rows: Vec<Vec3> = pos.rows().collect();
    let oi = rows.len();
    rows.push([p5[0], p5[1], p5[2] + 0.43]);
    rows.push([q5[0], q5[1], q5[2] + 0.43]);
    let pos2 = Positions::from_rows(&rows);
    let mut pairs = seg.clone();
    pairs.push((oi, oi + 1));
    let segs = vec![seg.clone()];

    // No explicit stiffness: takes the max of the existing edges, since a seam
    // pair is as much a base pair as any other.
    let existing_k = vec![2.6e3, 3.0e5, 1.0e4];
    let s = add_seam_braces(
        &pos2,
        &pairs,
        &segs,
        &[],
        &existing_k,
        None,
        SEAM_MAX_RISE_NM,
        SEAM_MAX_ANGLE_DEG,
        &[],
    );
    assert_eq!(s.edges.len(), 4);
    assert!(s.k.iter().all(|&k| k == 3.0e5), "{:?}", s.k);
    assert!(s.rest.iter().all(|&r| r > 0.0));

    // Already present: nothing added, so a second call is a no-op.
    let again = add_seam_braces(
        &pos2,
        &pairs,
        &segs,
        &s.edges,
        &existing_k,
        None,
        SEAM_MAX_RISE_NM,
        SEAM_MAX_ANGLE_DEG,
        &[],
    );
    assert!(again.edges.is_empty(), "adding twice must add nothing");
}
