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

// ─── design-coaxial seams ───────────────────────────────────────────────────

/// An ideal 22-bp A-form duplex whose complementary strand is split into two strands
/// at pair 11, so the segmenter sees two 11-bp segments stacked end to end. Strand A
/// is nucleotides 0..22; the first half's partners are 33 - k (33 down to 23), the
/// second half's 60 - k (49 down to 39). Nucleotides 22 and 34..38 are unused padding.
/// Returns `(positions, pairs, segments)`.
type Duplex = (Positions, Vec<(usize, usize)>, Vec<Vec<(usize, usize)>>);

fn split_duplex() -> Duplex {
    let (r_bb, rise, delta, tw) = (0.7553_f64, AFORM_RISE_NM, 81.39_f64, 32.73_f64);
    let n = 22;
    let mut rows = vec![[0.0; 3]; 50];
    let mut pairs = Vec::new();
    for k in 0..n {
        let om = tw.to_radians() * k as f64;
        rows[k] = [r_bb * om.cos(), r_bb * om.sin(), rise * k as f64];
        let b = if k < 11 { 33 - k } else { 60 - k };
        let omb = om + delta.to_radians();
        rows[b] = [r_bb * omb.cos(), r_bb * omb.sin(), rise * k as f64 - 0.2732];
        pairs.push((k, b));
    }
    let pos = Positions::from_rows(&rows);
    let segs = crate::solve::rigid::helix_segments(&pairs, 1);
    (pos, pairs, segs)
}

#[test]
fn a_split_ideal_duplex_is_one_coaxial_seam() {
    let (pos, _pairs, segs) = split_duplex();
    assert_eq!(segs.len(), 2, "{segs:?}");
    let seams = coaxial_seams(
        &pos,
        &segs,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    );
    assert_eq!(seams.len(), 1, "{seams:?}");
    let s = seams[0];
    assert_eq!((s.lo, s.hi), (0, 1));
    assert_eq!(s.p1, (10, 23));
    assert_eq!(s.p2, (11, 49));
    assert!(s.continuous_0 && !s.lo_rev && !s.hi_rev && !s.hi_swapped, "{s:?}");
    // One A-form step: midpoints 0.28 nm apart along the axis, rungs one helical twist
    // apart (the rungs are tilted off the axis, so the 3-D angle under-reads 32.73 a little).
    assert!((s.rung_deg - 32.73).abs() < 2.0, "{}", s.rung_deg);
    assert!(s.mid_nm < 0.45, "{}", s.mid_nm);

    // The seam step gets exactly what the one-segment build gives an interior step:
    // (i, j-1) and (i+1, j) at built rests, and the two strand-B bending triples.
    let have = std::collections::HashSet::new();
    let (st, dropped) = seam_stack_struts(&pos, &seams, 1.0, 2.0, &have);
    assert_eq!(dropped, 0);
    assert_eq!(st.edges, vec![(10, 49), (11, 23)]);
    assert_eq!(st.k, vec![1.0, 2.0]);
    for (e, r) in st.edges.iter().zip(&st.rest) {
        assert!((r - pos.dist(e.0, e.1)).abs() < 1e-15);
    }
    // The interior step (9, 24) -> (10, 23) has diagonals (9, 23) and (10, 24); the
    // seam's mirror them one step on.
    let interior = pos.dist(9, 23);
    assert!((st.rest[0] - interior).abs() < 1e-9, "{} vs {interior}", st.rest[0]);
    assert_eq!(seam_bend_triples(&seams, &segs), vec![(24, 23, 49), (23, 49, 48)]);

    // The roles follow the continuous strand, not the order the seam's pairs are listed in:
    // the same seam listed from its other end keeps each diagonal's stiffness.
    let mut back = seams[0];
    std::mem::swap(&mut back.p1, &mut back.p2);
    back.p1 = (back.p1.1, back.p1.0);
    back.p2 = (back.p2.1, back.p2.0);
    let (bt, _) = seam_stack_struts(&pos, &[back], 1.0, 2.0, &std::collections::HashSet::new());
    let k_of = |st: &crate::model::stacking::Struts, e: (usize, usize)| {
        st.edges.iter().position(|&x| x == e || x == (e.1, e.0)).map(|i| st.k[i])
    };
    assert_eq!(k_of(&bt, (10, 49)), Some(1.0), "{bt:?}");
    assert_eq!(k_of(&bt, (11, 23)), Some(2.0), "{bt:?}");

    // A diagonal already present is not doubled.
    let have: std::collections::HashSet<(usize, usize)> = [(10, 49)].into_iter().collect();
    let (st, dropped) = seam_stack_struts(&pos, &seams, 1.0, 2.0, &have);
    assert_eq!((st.edges.len(), dropped), (1, 1));

    // The twist term sees one 22-pair run, in strand-A order.
    let merged = merge_seam_segments(&segs, &seams);
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].len(), 22);
    assert_eq!(merged[0][10], (10, 23));
    assert_eq!(merged[0][11], (11, 49));
    let one = crate::solve::twist::twist_steps(&merged, &[], 3);
    let two = crate::solve::twist::twist_steps(&segs, &[], 3);
    assert_eq!(one.len(), two.len() + 1, "the seam step joins the restrained set");
    assert!(one.contains(&(10, 23, 11, 49)));
}

#[test]
fn a_seam_on_the_other_strand_is_walked_reversed_and_swapped() {
    // The same duplex with the pair tuples of the second segment stored partner-first,
    // and the covalent step continuing on what that segment stores as slot 0.
    let (pos, pairs, _) = split_duplex();
    // Strand A stays 0..22; re-store the second half's pairs as (b, a). helix_segments
    // walks (i, j) -> (i + 1, j - 1), so the second half now runs b = 39..49 upward with
    // a = 21..11 downward: segment order is reversed relative to the axis.
    let stored: Vec<(usize, usize)> =
        pairs.iter().map(|&(a, b)| if a >= 11 { (b, a) } else { (a, b) }).collect();
    let segs = crate::solve::rigid::helix_segments(&stored, 1);
    assert_eq!(segs.len(), 2, "{segs:?}");
    let seams = coaxial_seams(
        &pos,
        &segs,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    );
    assert_eq!(seams.len(), 1, "{seams:?}");
    let s = seams[0];
    // Oriented pairs are identical to the plain case, whichever way they were stored.
    assert_eq!(s.p1, (10, 23));
    assert_eq!(s.p2, (11, 49));
    assert!(s.continuous_0, "{s:?}");
    assert!(s.hi_swapped, "{s:?}");
    assert!(s.hi_rev, "the second segment is stored away from the seam: {s:?}");
    let have = std::collections::HashSet::new();
    let (st, _) = seam_stack_struts(&pos, &seams, 1.0, 2.0, &have);
    assert_eq!(st.edges, vec![(10, 49), (11, 23)]);
    assert_eq!(seam_bend_triples(&seams, &segs), vec![(24, 23, 49), (23, 49, 48)]);
    let merged = merge_seam_segments(&segs, &seams);
    assert_eq!(merged.len(), 1);
    assert_eq!(merged[0].len(), 22);
    // Rung sense is consistent through the merged run: slot 0 is strand A throughout.
    assert!(merged[0].iter().all(|&(a, _)| a < 22), "{:?}", merged[0]);
    assert_eq!(merged[0][11], (11, 49));
    assert_eq!(merged[0][21], (21, 39));
}

#[test]
fn a_hinge_at_the_seam_costs_nothing_before_and_something_after() {
    use crate::solve::ElasticModel;
    let (pos, pairs, segs) = split_duplex();
    // Stretch-only model of the split duplex: strand chain, rungs, within-segment
    // diagonals. No edge crosses the seam except the strand-A step (10, 11).
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for k in 0..21 {
        edges.push((k, k + 1));
    }
    edges.extend(pairs.iter().copied());
    for seg in &segs {
        for w in seg.windows(2) {
            let ((i, j), (i1, j1)) = (w[0], w[1]);
            edges.push((i, j1));
            edges.push((i1, j));
        }
    }
    let n_e = edges.len();
    let mut before =
        ElasticModel::new(pos.clone(), edges, &vec![100.0; n_e], None, vec![], &[], None).unwrap();
    // Hinge: rotate every nucleotide of the second segment rigidly by 15 degrees about
    // an axis through nucleotide 11 perpendicular to the helix, so the strand-A step
    // (10, 11) keeps its length and every second-segment edge keeps its rest.
    let piv = pos.row(11);
    let th = 15.0_f64.to_radians();
    let mut rows: Vec<Vec3> = (0..pos.len()).map(|i| pos.row(i)).collect();
    for &(a, b) in &segs[1] {
        for i in [a, b] {
            let d = sub(rows[i], piv);
            // rotate about the x axis
            rows[i] = [
                piv[0] + d[0],
                piv[1] + d[1] * th.cos() - d[2] * th.sin(),
                piv[2] + d[1] * th.sin() + d[2] * th.cos(),
            ];
        }
    }
    let hinged = Positions::from_rows(&rows);
    let (e_before, _) = before.energy_gradient(&hinged);
    assert!(e_before.abs() < 1e-12, "a stretch-only split duplex hinges for free: {e_before}");

    let seams = coaxial_seams(
        &pos,
        &segs,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    );
    let (st, _) = seam_stack_struts(&pos, &seams, 100.0, 100.0, &std::collections::HashSet::new());
    let mut after = before.clone();
    after.stretch.edges.extend(st.edges.iter().copied());
    after.stretch.rest_len.extend(st.rest.iter().copied());
    after.stretch.k_edge.extend(st.k.iter().copied());
    let triples = seam_bend_triples(&seams, &segs);
    after.append_bend_triples(&triples, &[50.0, 50.0]).unwrap();
    assert_eq!(after.bend.triples.len(), 2);
    assert_eq!(after.bend.rest_angle.len(), 2);
    assert_eq!(after.bend.l_avg.len(), 2);
    let (e_built, _) = after.energy_gradient(&pos);
    assert!(e_built.abs() < 1e-12, "rested at built: {e_built}");
    let (e_after, _) = after.energy_gradient(&hinged);
    assert!(e_after > 1.0, "the seam step resists the hinge: {e_after}");
    // The appended triples carry a correct gradient.
    let pr = crate::solve::gradcheck::gradient_probe(&mut after, &hinged, 12, 1e-6);
    assert!(pr.max_scaled_err < 1e-6, "{pr:#?}");
}

#[test]
fn a_one_pair_segment_between_two_stacks_carries_a_seam_on_each_side() {
    // Ideal 22-pair duplex; pair 10 is its own strand pair (10, 100), joined to the
    // first stack by strand A (9 -> 10) and to the second by strand B (99 -> 100), whose
    // strand A is the separate strand 111..122. The single pair is `hi` of both seams.
    let (r_bb, rise, delta, tw) = (0.7553_f64, AFORM_RISE_NM, 81.39_f64, 32.73_f64);
    let mut rows = vec![[0.0; 3]; 130];
    let mut pairs = Vec::new();
    for k in 0..22 {
        let om = tw.to_radians() * k as f64;
        let (a, b) = match k {
            0..=9 => (k, 33 - k),
            10 => (10, 100),
            _ => (100 + k, 110 - k),
        };
        rows[a] = [r_bb * om.cos(), r_bb * om.sin(), rise * k as f64];
        let omb = om + delta.to_radians();
        rows[b] = [r_bb * omb.cos(), r_bb * omb.sin(), rise * k as f64 - 0.2732];
        pairs.push((a, b));
    }
    let pos = Positions::from_rows(&rows);
    let segs = crate::solve::rigid::helix_segments(&pairs, 1);
    assert_eq!(segs.iter().map(Vec::len).collect::<Vec<_>>(), vec![10, 1, 11], "{segs:?}");
    let seams = coaxial_seams(
        &pos,
        &segs,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    );
    assert_eq!(seams.len(), 2, "{seams:?}");
    assert_eq!((seams[0].lo, seams[0].hi), (0, 1));
    assert_eq!((seams[1].lo, seams[1].hi), (2, 1));
    assert_eq!(seams[0].p2, (10, 100));
    assert_eq!(seams[1].p1, (111, 99), "{:?}", seams[1]);
    assert!(!seams[1].continuous_0, "the second seam continues on strand B");
    assert!(seams[1].lo_rev, "the second stack is entered at its stored head");
    assert_ne!(seams[0].hi_rev, seams[1].hi_rev, "the two seams take the pair's two ends");

    // One run of 22 pairs, in axis order, slot 0 on the same physical side throughout.
    let merged = merge_seam_segments(&segs, &seams);
    assert_eq!(merged.len(), 1, "{merged:?}");
    assert_eq!(merged[0].len(), 22);
    assert_eq!(merged[0][10], (10, 100));
    assert_eq!(merged[0][11], (111, 99));
    for (k, &(a, _)) in merged[0].iter().enumerate() {
        assert!((pos.row(a)[2] - rise * k as f64).abs() < 1e-12, "pair {k} slot 0 = {a}");
    }
    // Diagonals and triples on both seams; the one-pair segment offers no far neighbour.
    let (st, _) = seam_stack_struts(&pos, &seams, 1.0, 2.0, &std::collections::HashSet::new());
    assert_eq!(st.edges.len(), 4);
    let tr = seam_bend_triples(&seams, &segs);
    assert_eq!(tr.len(), 2, "{tr:?}");
    assert!(tr.contains(&(25, 24, 100)), "{tr:?}");
    assert!(tr.contains(&(112, 111, 10)), "strand A of the second stack into the pair: {tr:?}");
}

#[test]
fn a_seam_chain_whose_lowest_segment_is_interior_merges_whole() {
    // A 33-bp duplex nicked twice on strand B, so three 11-bp segments stack end to end, then
    // listed middle-first: the chain's lowest-indexed segment is interior, with a seam at each
    // end. Entering there and walking one way would cut the chain and leave one join outside it.
    let (r_bb, rise, delta, tw) = (0.7553_f64, AFORM_RISE_NM, 81.39_f64, 32.73_f64);
    let mut rows = vec![[0.0; 3]; 110];
    let mut pairs = Vec::new();
    for k in 0..33 {
        let om = tw.to_radians() * k as f64;
        rows[k] = [r_bb * om.cos(), r_bb * om.sin(), rise * k as f64];
        let b = [70, 100, 130][k / 11] - k;
        let omb = om + delta.to_radians();
        rows[b] = [r_bb * omb.cos(), r_bb * omb.sin(), rise * k as f64 - 0.2732];
        pairs.push((k, b));
    }
    let pos = Positions::from_rows(&rows);
    let mut segs = crate::solve::rigid::helix_segments(&pairs, 1);
    assert_eq!(segs.len(), 3, "{segs:?}");
    segs.swap(0, 1);
    let seams = coaxial_seams(
        &pos,
        &segs,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    );
    assert_eq!(seams.len(), 2, "{seams:?}");
    let merged = merge_seam_segments(&segs, &seams);
    assert_eq!(merged.len(), 1, "one run through both seams: {merged:?}");
    assert_eq!(merged[0].len(), 33);
    // Slot 0 is strand A along the whole run, in order.
    let a: Vec<usize> = merged[0].iter().map(|&(x, _)| x).collect();
    assert!(
        a.windows(2).all(|w| w[1] == w[0] + 1) || a.windows(2).all(|w| w[0] == w[1] + 1),
        "{a:?}"
    );
}

#[test]
fn a_seam_runs_forward_by_its_continuous_strand_or_across_a_loop_by_its_numbering() {
    use crate::model::stacking::seam_runs_forward;
    // A nick or junction: one strand steps straight across.
    assert!(seam_runs_forward((10, 50), (11, 23)));
    assert!(seam_runs_forward((10, 50), (30, 49)));
    assert!(!seam_runs_forward((11, 23), (10, 50)));
    assert!(!seam_runs_forward((30, 49), (10, 50)));
    // An interior loop (3 x 4 unpaired): neither strand steps straight across.
    assert!(seam_runs_forward((10, 50), (14, 45)));
    assert!(!seam_runs_forward((14, 45), (10, 50)));
}

#[test]
fn a_duplex_written_as_two_adjacent_joins_merges_into_the_joint_written_as_one() {
    // A 7-bp sticky end between copy A (nts 82-88) and copy B (its 112-118, offset 200), and the
    // same duplex written as a 4 + 3 split: R5a 82-85 with L5b, R5b 86-88 with L5a.
    let j = |key: &str, f: std::ops::RangeInclusive<usize>, r: std::ops::RangeInclusive<usize>| {
        DuplexJoint { key: key.into(), fwd: f.collect(), rev: r.rev().collect() }
    };
    let whole = j("R5", 82..=88, 312..=318);
    let (a, b) = (j("R5a", 82..=85, 315..=318), j("R5b", 86..=88, 312..=314));
    let other = j("R3", 105..=111, 335..=341);
    for order in
        [vec![a.clone(), b.clone(), other.clone()], vec![b.clone(), other.clone(), a.clone()]]
    {
        let m = merge_continuous_joints(order);
        assert_eq!(m.len(), 2);
        let merged = m.iter().find(|x| x.fwd[0] == 82).expect("the merged joint");
        assert_eq!((&merged.fwd, &merged.rev), (&whole.fwd, &whole.rev));
        assert_eq!(merged.key, "R5a+R5b");
        assert_eq!(merged.segment(), whole.segment());
        assert!(m.contains(&other));
    }
    // Joints that continue nothing are returned as they are, in their order.
    assert_eq!(merge_continuous_joints(vec![whole.clone(), other.clone()]), vec![whole, other]);
    // A half that does not stack onto the other (a gap of one pair) stays apart.
    let apart = j("x", 87..=89, 312..=314);
    assert_eq!(merge_continuous_joints(vec![a, apart]).len(), 2);
}

// ── P8c: seam braces read in placement-independent frames ──

/// A rigid motion: turn `deg` about z, then shift.
fn moved(p: Vec3, deg: f64, t: Vec3) -> Vec3 {
    let (c, s) = (deg.to_radians().cos(), deg.to_radians().sin());
    [c * p[0] - s * p[1] + t[0], s * p[0] + c * p[1] + t[1], p[2] + t[2]]
}

/// The motion undoing [`moved`], as a seat `(R, t)` with `x' = R x + t`.
fn seat_undoing(deg: f64, t: Vec3) -> (crate::linalg::Mat3, Vec3) {
    let (c, s) = ((-deg).to_radians().cos(), (-deg).to_radians().sin());
    let r = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let mt = [-t[0], -t[1], -t[2]];
    (r, crate::linalg::mat_vec(&r, mt))
}

/// pairs, the placed positions, per-frame positions, the frames, and each pair's frame holders.
type TwoCopyFrames =
    (Vec<(usize, usize)>, Positions, Vec<Positions>, Vec<SeamFrame>, Vec<Vec<(usize, FrameRank)>>);

/// Two copies of two nucleotides each: copy 0's pair (0, 1) and copy 1's (2, 3), which their
/// join seats stacked 0.44 nm above it with parallel rungs (inside the 0.45 nm rise). Copy 1 is
/// placed by `(deg, t)` away from its seat; the frames are built as the assembly glue builds
/// them, the join frame from the seat.
fn two_copy_frames(deg: f64, t: Vec3) -> TwoCopyFrames {
    let seated: Vec<Vec3> =
        vec![[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0], [-0.5, 0.05, 0.44], [0.5, 0.05, 0.44]];
    let rows: Vec<Vec3> =
        seated.iter().enumerate().map(|(i, &p)| if i < 2 { p } else { moved(p, deg, t) }).collect();
    let p0 = Positions::from_rows(&rows);
    let (r, s) = seat_undoing(deg, t);
    let mut jr = rows.clone();
    for x in 2..4 {
        jr[x] = crate::linalg::add(crate::linalg::mat_vec(&r, rows[x]), s);
    }
    let positions = vec![p0.clone(), Positions::from_rows(&jr)];
    let frames = vec![
        SeamFrame { pos: 0, members: vec![0], key: (0, String::new(), String::new()) },
        SeamFrame { pos: 0, members: vec![1], key: (0, String::new(), String::new()) },
        SeamFrame { pos: 1, members: vec![0, 1], key: (1, "1".into(), "1".into()) },
    ];
    let holders = vec![
        vec![(0, (0, String::new(), 0)), (2, (1, "1".into(), 0))],
        vec![(1, (0, String::new(), 0)), (2, (1, "1".into(), 1))],
    ];
    (vec![(0, 1), (2, 3)], p0, positions, frames, holders)
}

#[test]
fn an_inter_copy_brace_is_read_on_the_join_seat_whatever_the_placement() {
    // Seated (placement = seat) and placed 0.7 nm farther and turned 25 deg (a belt-like start):
    // the placed-geometry reading loses the near-threshold brace, the framed one keeps it, with
    // the same edges and the seat's rests.
    let pk = |_k: usize, m: usize| (1u8, m, m);
    let mut got = Vec::new();
    for (deg, t) in [(0.0, [0.0, 0.0, 0.0]), (25.0, [0.3, -0.2, 0.7])] {
        let (pairs, p0, positions, frames, holders) = two_copy_frames(deg, t);
        let placed = seam_braces(&p0, &pairs, &[], SEAM_MAX_RISE_NM, SEAM_MAX_ANGLE_DEG, &[]);
        assert_eq!(placed.is_empty(), deg != 0.0, "the placed reading depends on the placement");
        got.push(seam_braces_framed(
            &pairs,
            &positions,
            &frames,
            &holders,
            &pk,
            &[false, false],
            SEAM_MAX_RISE_NM,
            SEAM_MAX_ANGLE_DEG,
        ));
    }
    assert_eq!(got[0].len(), 4, "one quad: {:?}", got[0]);
    let edges = |v: &[((usize, usize), f64)]| v.iter().map(|x| x.0).collect::<Vec<_>>();
    assert_eq!(edges(&got[0]), edges(&got[1]));
    for (a, b) in got[0].iter().zip(&got[1]) {
        assert!((a.1 - b.1).abs() < 1e-12, "rest {} vs {}", a.1, b.1);
    }
}

#[test]
fn an_intra_copy_brace_survives_another_copys_pair_placed_nearer() {
    // Copy 0's pairs (0, 1) and (2, 3) stack 0.44 nm apart. Copy 1's pair (4, 5) is PLACED 0.2 nm
    // from the first, rung across it, and seated far away: on the placed geometry it is the
    // nearest pair and fails the angle, so the intra brace is lost (Trapazoid-120 rings 3/4); in
    // the copy's own frame and the join's seat it is not a candidate within reach.
    let c0: Vec<Vec3> =
        vec![[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0], [-0.5, 0.0, 0.44], [0.5, 0.0, 0.44]];
    let seated1: Vec<Vec3> = vec![[0.0, 3.0, 0.1], [0.0, 4.0, 0.1]];
    let placed1: Vec<Vec3> = vec![[0.0, -0.5, 0.2], [0.0, 0.5, 0.2]];
    let rows: Vec<Vec3> = c0.iter().chain(&placed1).copied().collect();
    let p0 = Positions::from_rows(&rows);
    let pairs = vec![(0, 1), (2, 3), (4, 5)];
    let placed = seam_braces(&p0, &pairs, &[], SEAM_MAX_RISE_NM, SEAM_MAX_ANGLE_DEG, &[]);
    assert!(!placed.contains(&(0, 2)), "the placed reading loses it: {placed:?}");
    let mut jr = rows.clone();
    jr[4] = seated1[0];
    jr[5] = seated1[1];
    let positions = vec![p0, Positions::from_rows(&jr)];
    let frames = vec![
        SeamFrame { pos: 0, members: vec![0, 1], key: (0, String::new(), String::new()) },
        SeamFrame { pos: 0, members: vec![2], key: (0, String::new(), String::new()) },
        SeamFrame { pos: 1, members: vec![0, 1, 2], key: (1, "1".into(), "1".into()) },
    ];
    let holders = vec![
        vec![(0, (0, String::new(), 0)), (2, (1, "1".into(), 0))],
        vec![(0, (0, String::new(), 0)), (2, (1, "1".into(), 0))],
        vec![(1, (0, String::new(), 0)), (2, (1, "1".into(), 1))],
    ];
    let pk = |k: usize, m: usize| (u8::from((k == 2) != (m == 2)), m, m);
    let got = seam_braces_framed(
        &pairs,
        &positions,
        &frames,
        &holders,
        &pk,
        &[false; 3],
        SEAM_MAX_RISE_NM,
        SEAM_MAX_ANGLE_DEG,
    );
    let e: Vec<(usize, usize)> = got.iter().map(|x| x.0).collect();
    assert_eq!(e, vec![(0, 2), (0, 3), (1, 2), (1, 3)], "{got:?}");
}

#[test]
fn an_exact_tie_goes_by_copy_relative_keys_not_by_list_order() {
    // The middle copy's pair (2, 3) has two partners at exactly the same rise, one in each
    // neighbour's join frame (C3-like): the copy-relative rank decides (its copy as the join's
    // `a` end first), and listing the frames or holders in another order changes nothing.
    let rows: Vec<Vec3> = vec![
        [-0.5, 0.0, -0.40],
        [0.5, 0.0, -0.40], // copy 0, below
        [-0.5, 0.0, 0.0],
        [0.5, 0.0, 0.0], // copy 1
        [-0.5, 0.0, 0.40],
        [0.5, 0.0, 0.40], // copy 2, above
    ];
    let p = Positions::from_rows(&rows);
    let pairs = vec![(0, 1), (2, 3), (4, 5)];
    let positions = vec![p.clone(), p.clone(), p];
    let mk = |order: [usize; 2]| {
        // frame 0: copy 1's own; join frames: (1 -> 2, site "1", copy 1 is a), (0 -> 1, site "1", copy 1 is b)
        let jf = [
            SeamFrame { pos: 1, members: vec![1, 2], key: (1, "1".into(), "1".into()) },
            SeamFrame { pos: 2, members: vec![0, 1], key: (1, "1".into(), "1".into()) },
        ];
        let mut frames =
            vec![SeamFrame { pos: 0, members: vec![1], key: (0, String::new(), String::new()) }];
        frames.push(jf[order[0]].clone());
        frames.push(jf[order[1]].clone());
        let at = |j: usize| 1 + order.iter().position(|&o| o == j).unwrap();
        let roles = [(at(0), (1, "1".to_string(), 0u8)), (at(1), (1, "1".to_string(), 1u8))];
        let mut h1 = vec![(0, (0, String::new(), 0))];
        if order[0] == 0 {
            h1.extend(roles.iter().cloned());
        } else {
            h1.extend(roles.iter().rev().cloned());
        }
        (frames, vec![Vec::new(), h1, Vec::new()])
    };
    let pk = |_k: usize, m: usize| (1u8, 0, m % 2);
    let skip = [true, false, true];
    let (f1, h1) = mk([0, 1]);
    let (f2, h2) = mk([1, 0]);
    let a = seam_braces_framed(
        &pairs,
        &positions,
        &f1,
        &h1,
        &pk,
        &skip,
        SEAM_MAX_RISE_NM,
        SEAM_MAX_ANGLE_DEG,
    );
    let b = seam_braces_framed(
        &pairs,
        &positions,
        &f2,
        &h2,
        &pk,
        &skip,
        SEAM_MAX_RISE_NM,
        SEAM_MAX_ANGLE_DEG,
    );
    assert_eq!(a, b);
    let e: Vec<(usize, usize)> = a.iter().map(|x| x.0).collect();
    assert_eq!(
        e,
        vec![(2, 4), (2, 5), (3, 4), (3, 5)],
        "copy 1 as the a end of its join to copy 2 wins: {a:?}"
    );
}

#[test]
fn a_seam_is_classed_by_what_the_strand_that_is_not_continuous_does_between_its_pairs() {
    use crate::model::strands::{StrandSource, Strands};
    let (pos, pairs, segs) = split_duplex();
    let seam = coaxial_seams(
        &pos,
        &segs,
        crate::units::COAXIAL_STEP_MID_NM,
        crate::units::COAXIAL_STEP_RUNG_DEG,
    )[0];
    let n = pos.len();
    let mut paired = vec![false; n];
    for &(i, j) in &pairs {
        paired[i] = true;
        paired[j] = true;
    }
    // As drawn the other strand leaves through paired nucleotides: a junction.
    let one = Strands::single(n);
    assert_eq!(seam_class(&seam, &one, &paired), SeamClass::Junction);
    // The other strand cut at the seam: a nick.
    let cut = Strands::from_lengths(&[24, n - 24], StrandSource::Single).expect("two strands");
    assert_eq!(seam_class(&seam, &cut, &paired), SeamClass::Junction);
    // The other strand running on through unpaired nucleotides: a bulge, by its length and
    // whichever of its two ends is listed first.
    let free = vec![false; n];
    for (far, want) in [
        (25, SeamClass::Bulge1),
        (26, SeamClass::BulgeLong),
        (24 + SEAM_BULGE_MAX_NT, SeamClass::BulgeLong),
        (25 + SEAM_BULGE_MAX_NT, SeamClass::Junction),
    ] {
        let a = CoaxialSeam { p1: (10, 23), p2: (11, far), ..seam };
        assert_eq!(seam_class(&a, &one, &free), want, "partner {far}");
        let b = CoaxialSeam { p1: (10, far), p2: (11, 23), ..seam };
        assert_eq!(seam_class(&b, &one, &free), want, "partner {far}, the other way");
    }
    // A paired nucleotide in the run is another helix, not a bulge.
    let mut hairpin = vec![false; n];
    hairpin[25] = true;
    let c = CoaxialSeam { p1: (10, 23), p2: (11, 27), ..seam };
    assert_eq!(seam_class(&c, &one, &hairpin), SeamClass::Junction);
}

#[test]
fn a_stack_of_two_helices_is_softer_in_twist_than_a_duplex_step_by_its_measured_spread() {
    let k = SeamClass::ALL.map(SeamClass::twist_stiffness);
    for (got, want) in k.iter().zip([199.1, 140.5, 65.0]) {
        assert!((got - want).abs() < 0.1, "{got} against {want} pN nm/rad^2");
    }
    assert!(k[0] > k[1] && k[1] > k[2], "the wider the spread, the softer");
    assert!(k[0] < 0.2 * 1145.0, "under a fifth of a duplex step's");
}
