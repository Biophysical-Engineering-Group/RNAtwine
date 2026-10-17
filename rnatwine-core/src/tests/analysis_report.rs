use super::*;

fn pos(rows: &[[f64; 3]]) -> Positions {
    Positions::from_rows(rows)
}

#[test]
fn kabsch_align_recovers_a_pure_rotation_exactly() {
    // A 90 deg rotation about z, applied to a non-symmetric point set.
    let target = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.3, 0.4, 1.7]]);
    let rot: Vec<Vec3> = target.rows().map(|p| [-p[1], p[0], p[2]]).collect();
    let mobile = Positions::from_rows(&rot);
    let back = kabsch_align(&mobile, &target);
    for i in 0..target.len() {
        let d = crate::geom::norm(sub(back.row(i), target.row(i)));
        assert!(d < 1e-14, "vertex {i} off by {d}");
    }
}

#[test]
fn kabsch_align_never_reflects() {
    // A mirrored copy cannot be superposed by a proper rotation, so the fit
    // must leave residual rather than silently flipping handedness.
    let target = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    let mir: Vec<Vec3> = target.rows().map(|p| [p[0], p[1], -p[2]]).collect();
    let back = kabsch_align(&Positions::from_rows(&mir), &target);
    let worst = (0..target.len())
        .map(|i| crate::geom::norm(sub(back.row(i), target.row(i))))
        .fold(0.0, f64::max);
    assert!(worst > 0.1, "a reflection was accepted as a rotation ({worst})");
}

#[test]
fn principal_frame_is_an_isometry_of_the_input() {
    // Axis signs are arbitrary; only pairwise distances and centering are asserted, not signs.
    let p = pos(&[[1.0, 0.0, 0.2], [2.0, 0.1, -0.3], [3.0, -0.2, 0.1], [4.0, 0.3, 0.0]]);
    let q = principal_frame(&p, None);
    for i in 0..p.len() {
        for j in 0..p.len() {
            let a = crate::geom::norm(sub(p.row(i), p.row(j)));
            let b = crate::geom::norm(sub(q.row(i), q.row(j)));
            assert!((a - b).abs() < 1e-12, "distance {i}-{j}: {a} vs {b}");
        }
    }
    let rows: Vec<Vec3> = q.rows().collect();
    let c = crate::linalg::mean(&rows);
    assert!(crate::geom::norm(c) < 1e-12);
    // The spread must be ordered: the long axis first.
    let var = |k: usize| rows.iter().map(|r| r[k] * r[k]).sum::<f64>();
    assert!(var(0) >= var(1) && var(1) >= var(2));
}

#[test]
fn clashes_excludes_chain_neighbours_pairs_and_their_neighbourhood() {
    // 0..3 sit on top of each other; 20 sits on 0. Chain separation excludes
    // the first group, the pair map excludes (0, 20).
    let mut rows = vec![[0.0f64, 0.0, 0.0]; 30];
    for (k, r) in rows.iter_mut().enumerate() {
        *r = [k as f64 * 5.0, 0.0, 0.0];
    }
    rows[1] = [0.1, 0.0, 0.0]; // within 12 of vertex 0 -> excluded
    rows[20] = [0.2, 0.0, 0.0]; // paired with 0 -> excluded
    rows[25] = [0.3, 0.0, 0.0]; // genuine clash with 0
    let p = Positions::from_rows(&rows);
    let cl = clashes(&p, &[(0, 20)]);
    let keys: Vec<(usize, usize)> = cl.iter().map(|c| (c.i, c.j)).collect();
    assert!(!keys.contains(&(0, 1)), "chain neighbor reported");
    assert!(!keys.contains(&(0, 20)), "base pair reported");
    assert!(keys.contains(&(0, 25)), "genuine clash missed: {keys:?}");
    // Sorted by distance, ascending.
    for w in cl.windows(2) {
        assert!(w[0].d_nm <= w[1].d_nm);
    }
}

#[test]
fn the_pair_neighbourhood_exclusion_reaches_one_step_either_side() {
    // Exclusion also reaches (i+1, j-1): those are legitimately close inside a duplex.
    let mut rows = vec![[0.0f64, 0.0, 0.0]; 30];
    for (k, r) in rows.iter_mut().enumerate() {
        *r = [k as f64 * 5.0, 0.0, 0.0];
    }
    rows[1] = [0.0, 0.0, 0.0];
    rows[19] = [0.2, 0.0, 0.0];
    let p = Positions::from_rows(&rows);
    let cl = clashes(&p, &[(0, 20)]);
    assert!(
        !cl.iter().any(|c| (c.i, c.j) == (1, 19)),
        "the diagonal neighbor of a base pair was reported as a clash"
    );
}

#[test]
fn a_negative_neighbour_key_does_not_panic() {
    // `i + d` with d = -1 at i = 0 must not panic; the arithmetic is done in isize.
    let p = pos(&[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]]);
    let _ = clashes(&p, &[(0, 1)]);
}

#[test]
fn stack_rise_change_is_zero_for_a_rigid_motion() {
    // A stack translated and rotated as a unit has not stretched.
    let seg: Vec<(usize, usize)> = (0..8).map(|k| (k, 8 + k)).collect();
    let mut rows = Vec::new();
    for k in 0..8 {
        rows.push([0.5, 0.0, 0.281 * k as f64]);
    }
    for k in 0..8 {
        rows.push([-0.5, 0.0, 0.281 * k as f64]);
    }
    let built = Positions::from_rows(&rows);
    // 90 deg about z, then translate.
    let moved: Vec<Vec3> = built.rows().map(|p| [-p[1] + 3.0, p[0] - 1.0, p[2] + 0.5]).collect();
    let r = stack_rise_change(&built, &Positions::from_rows(&moved), &[seg]);
    assert_eq!(r.len(), 1);
    assert!(r[0] < 1e-12, "rigid motion reported a rise change of {}", r[0]);
}

#[test]
fn a_short_segment_contributes_an_exact_zero_not_a_nan() {
    // A short segment contributes an exact 0.0, not a NaN, so
    // `stacks_disturbed` does not depend on NaN comparison semantics.
    let p = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let r = stack_rise_change(&p, &p, &[vec![(0, 1)]]);
    assert_eq!(r, vec![0.0]);
}

#[test]
fn hit_iteration_cap_needs_both_words() {
    assert!(hit_iteration_cap("STOP: TOTAL NO. of ITERATIONS REACHED LIMIT"));
    assert!(!hit_iteration_cap("ABNORMAL_TERMINATION_IN_LNSRCH"));
    // An abnormal exit after 0 iterations has no ITERATION LIMIT text, so a
    // cap-only test would call it converged.
    assert!(!hit_iteration_cap("ABNORMAL: "));
    assert!(!hit_iteration_cap("CONVERGENCE: REL_REDUCTION_OF_F"));
}

#[test]
fn termination_routes_through_the_four_outcome_contract() {
    assert_eq!(
        termination("STOP: TOTAL NO. of ITERATIONS REACHED LIMIT", true, None),
        Termination::IterationCap
    );
    assert_eq!(
        termination("ABNORMAL_TERMINATION_IN_LNSRCH", true, Some(1.0)),
        Termination::Abnormal
    );
    // abnormal + stationary gradient = converged.
    assert_eq!(termination("ABNORMAL: ", true, Some(2.2e-8)), Termination::Converged);
    assert_eq!(
        termination("CONVERGENCE: NORM_OF_PROJECTED_GRADIENT", true, Some(1.0e-4)),
        Termination::Converged
    );
    // Above the gradient stop a convergence message is a stall, not a minimum.
    assert_eq!(
        termination("CONVERGENCE: REL_REDUCTION_OF_F", true, Some(1.0)),
        Termination::Stalled
    );
}

#[test]
fn local_rotations_recovers_a_rigid_bodys_rotation_everywhere() {
    // A helical backbone, not straight: on a straight neighbourhood `A.T @ B` has rank 1, so rotation about the line is underdetermined.
    let n = 12;
    let rows: Vec<Vec3> = (0..n)
        .map(|k| {
            let t = k as f64 * 0.6;
            [t.cos(), t.sin(), 0.281 * k as f64]
        })
        .collect();
    let built = Positions::from_rows(&rows);
    // 30 deg about z.
    let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let moved: Vec<Vec3> =
        rows.iter().map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]).collect();
    let r = local_rotations(&built, &Positions::from_rows(&moved), &[], 2);
    let expect: Mat3 = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    for (k, m) in r.iter().enumerate() {
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (m[i][j] - expect[i][j]).abs() < 1e-13,
                    "vertex {k} entry ({i},{j}): {} vs {}",
                    m[i][j],
                    expect[i][j]
                );
            }
        }
    }
}

#[test]
fn a_rank_deficient_neighbourhood_still_returns_a_proper_rotation() {
    // Collinear points: `A.T @ B` is rank 1, rotation about the line is undetermined. Whatever is returned must still be a proper rotation, or write_configuration produces a left-handed frame.
    let n = 8;
    let rows: Vec<Vec3> = (0..n).map(|k| [k as f64 * 0.7, 0.0, 0.0]).collect();
    let built = Positions::from_rows(&rows);
    let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let moved: Vec<Vec3> =
        rows.iter().map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]).collect();
    for (k, m) in local_rotations(&built, &Positions::from_rows(&moved), &[], 2).iter().enumerate()
    {
        assert!((det(m) - 1.0).abs() < 1e-12, "vertex {k} determinant {}", det(m));
        let mtm = matmul(&transpose(m), m);
        for i in 0..3 {
            for j in 0..3 {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((mtm[i][j] - want).abs() < 1e-12, "vertex {k} not orthogonal");
            }
        }
        // And it must still carry the line onto its image, which IS determined.
        let v = mat_vec(m, [1.0, 0.0, 0.0]);
        assert!((v[0] - c).abs() < 1e-9 && (v[1] - s).abs() < 1e-9, "vertex {k}: {v:?}");
    }
}

#[test]
fn local_rotations_falls_back_to_the_identity_with_too_few_neighbours() {
    // Two vertices, window 2: the neighbourhood has 2 members, below the
    // 3-neighbour floor.
    let p = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let q = pos(&[[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
    let r = local_rotations(&p, &q, &[], 2);
    for m in &r {
        assert_eq!(*m, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    }
}

#[test]
fn kl_antiparallel_reads_minus_one_for_two_opposed_strands() {
    // Two straight strands running in opposite index directions, 1 nm apart.
    // The pair list runs (a ascending, b descending), as a real KL's does.
    let mut rows = Vec::new();
    for k in 0..6 {
        rows.push([k as f64 * 0.6, 0.0, 0.0]);
    }
    for k in 0..6 {
        rows.push([k as f64 * 0.6, 1.0, 0.0]);
    }
    let p = Positions::from_rows(&rows);
    let pairs: Vec<(usize, usize)> = (0..6).map(|k| (k, 11 - k)).collect();
    let v = kl_antiparallel(&p, &pairs);
    assert!((v - 1.0).abs() < 1e-9, "co-directional strands read {v}");

    // Now reverse the second strand's coordinates so its 5'->3' run opposes
    // the first: the metric must read -1.
    let mut rows2 = rows.clone();
    for k in 0..6 {
        rows2[6 + k] = [(5 - k) as f64 * 0.6, 1.0, 0.0];
    }
    let v2 = kl_antiparallel(&Positions::from_rows(&rows2), &pairs);
    assert!((v2 + 1.0).abs() < 1e-9, "opposed strands read {v2}");
}

#[test]
fn kl_antiparallel_orients_by_index_not_by_list_position() {
    // Orient both halves by nucleotide index, not list position, or every loop would read parallel.
    let mut rows = Vec::new();
    for k in 0..6 {
        rows.push([k as f64 * 0.6, 0.0, 0.0]);
    }
    for k in 0..6 {
        rows.push([(5 - k) as f64 * 0.6, 1.0, 0.0]);
    }
    let p = Positions::from_rows(&rows);
    let pairs: Vec<(usize, usize)> = (0..6).map(|k| (k, 11 - k)).collect();
    let mut rev = pairs.clone();
    rev.reverse();
    let a = kl_antiparallel(&p, &pairs);
    let b = kl_antiparallel(&p, &rev);
    assert!((a - b).abs() < 1e-12, "list order changed the answer: {a} vs {b}");
}

#[test]
fn domain_chirality_is_nan_below_four_domains() {
    let p = pos(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
    let d = domain_chirality(&p, &[vec![0], vec![1], vec![2]]);
    assert!(d.is_nan());
}

#[test]
fn domain_chirality_is_the_signed_tetrahedron_volume() {
    let p = pos(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]]);
    let d = domain_chirality(&p, &[vec![0], vec![1], vec![2], vec![3]]);
    assert!((d - 24.0).abs() < 1e-12, "{d}");
}

// ── net twist deviation and winding defects ────────────────────────────────

/// An ideal helix of `n_bp` pairs at `twist_deg` per step, radius 0.9 nm, rise 0.281 nm.
fn helix_stack(n_bp: usize, twist_deg: f64) -> (Positions, Vec<Vec<(usize, usize)>>) {
    let (r, rise, delta) = (0.9_f64, 0.281_f64, 150.0_f64.to_radians());
    let mut rows = Vec::new();
    for k in 0..n_bp {
        let om = twist_deg.to_radians() * k as f64;
        rows.push([r * om.cos(), r * om.sin(), rise * k as f64]);
    }
    for k in 0..n_bp {
        let om = twist_deg.to_radians() * k as f64 + delta;
        rows.push([r * om.cos(), r * om.sin(), rise * k as f64]);
    }
    (Positions::from_rows(&rows), vec![(0..n_bp).map(|k| (k, n_bp + k)).collect()])
}

#[test]
fn a_stem_unwound_by_a_full_turn_is_a_winding_defect_and_an_a_form_stem_is_not() {
    for n in [5usize, 8, 12] {
        let (built, segs) = helix_stack(n, 32.73);
        // Exactly -360 deg over the stack's n - 1 steps.
        let (unwound, _) = helix_stack(n, 32.73 - 360.0 / (n - 1) as f64);
        let net = stack_net_twist_deviation(&built, &unwound, &segs);
        assert_eq!(net.len(), 1);
        assert!(
            (net[0] + 360.0).abs() < 2.0,
            "{n} bp: net {:.2} deg for a -360 deg unwinding",
            net[0]
        );
        assert!(net[0].abs() > WINDING_DEFECT_DEG);
        // Built against itself, and against a rigid-body copy, reads no deviation.
        let same = stack_net_twist_deviation(&built, &built, &segs);
        assert_eq!(same, vec![0.0]);
        let mut moved = built.clone();
        for v in moved.as_mut_slice().iter_mut().step_by(3) {
            *v += 3.0;
        }
        let shifted = stack_net_twist_deviation(&built, &moved, &segs);
        assert!(shifted[0].abs() < 1e-9, "{n} bp: a translation reads {}", shifted[0]);
        // A stem relaxed to A-form from a slightly overwound build is not a defect.
        let (slightly, _) = helix_stack(n, 33.5);
        let small = stack_net_twist_deviation(&slightly, &built, &segs);
        assert!(small[0].abs() < 15.0 && small[0] < 0.0, "{n} bp: {}", small[0]);
        assert!(small[0].abs() <= WINDING_DEFECT_DEG);
    }
}

#[test]
fn the_defect_count_is_strict_at_half_a_turn_and_a_one_pair_stack_reads_zero() {
    let (built, mut segs) = helix_stack(7, 32.73);
    // -180 deg over 6 steps is not a defect; -200 deg is.
    let (half, _) = helix_stack(7, 32.73 - 180.0 / 6.0);
    let (more, _) = helix_stack(7, 32.73 - 200.0 / 6.0);
    let h = stack_net_twist_deviation(&built, &half, &segs)[0];
    let m = stack_net_twist_deviation(&built, &more, &segs)[0];
    assert!((h + 180.0).abs() < 2.0 && (m + 200.0).abs() < 2.0, "{h} {m}");
    assert_eq!([h, m].iter().filter(|d| d.abs() > WINDING_DEFECT_DEG).count(), 1);
    segs.push(vec![(0, 7)]);
    let net = stack_net_twist_deviation(&built, &more, &segs);
    assert_eq!(net[1], 0.0, "a one-pair stack has no step");
}

/// An ideal right-handed duplex of `n` pairs: strand 1 is `0..n`, strand 2 runs back from
/// `2n - 1`, pair `k` is `(k, 2n - 1 - k)`, offset by `origin`.
fn ideal_duplex(n: usize, radius: f64, origin: Vec3) -> (Vec<Vec3>, Vec<(usize, usize)>) {
    let (rise, twist, groove) = (0.281_f64, 32.7_f64.to_radians(), 150_f64.to_radians());
    let mut rows = vec![[0.0; 3]; 2 * n];
    for k in 0..n {
        let (a, z) = (k as f64 * twist, k as f64 * rise);
        rows[k] = [origin[0] + radius * a.cos(), origin[1] + radius * a.sin(), origin[2] + z];
        rows[2 * n - 1 - k] = [
            origin[0] + radius * (a + groove).cos(),
            origin[1] + radius * (a + groove).sin(),
            origin[2] + z,
        ];
    }
    (rows, (0..n).map(|k| (k, 2 * n - 1 - k)).collect())
}

/// Three separate duplexes of 10, 5 and 10 pairs, as one coordinate set and three segments.
fn three_duplexes() -> (Vec<Vec3>, Vec<Vec<(usize, usize)>>) {
    let mut rows = Vec::new();
    let mut segments = Vec::new();
    for (n, x) in [(10, 0.0), (5, 5.0), (10, 10.0)] {
        let (r, p) = ideal_duplex(n, 0.85, [x, 0.0, 0.0]);
        let off = rows.len();
        rows.extend(r);
        segments.push(p.iter().map(|&(i, j)| (i + off, j + off)).collect());
    }
    (rows, segments)
}

#[test]
fn an_ideal_duplex_is_right_handed_at_every_step() {
    for radius in [0.4, 0.85, 1.0] {
        let (rows, pairs) = ideal_duplex(20, radius, [0.0; 3]);
        let p = pos(&rows);
        let h = step_handedness(&p, &p, &[pairs]);
        assert_eq!((h.n_steps, h.left_built, h.flipped.len()), (19, 0, 0), "radius {radius}");
    }
}

#[test]
fn a_mirrored_five_pair_segment_reports_its_four_steps_and_nothing_else() {
    let (built, segments) = three_duplexes();
    // Mirror the middle duplex through the plane x = 5 (its own axis), in place.
    let mut mirrored = built.clone();
    for &(i, j) in &segments[1] {
        for v in [i, j] {
            mirrored[v][0] = 10.0 - mirrored[v][0];
        }
    }
    let h = step_handedness(&pos(&built), &pos(&mirrored), &segments);
    assert_eq!(h.n_steps, 9 + 4 + 9);
    assert_eq!((h.left_built, h.left_relaxed), (0, 4));
    assert_eq!(h.flipped.len(), 4);
    assert!(h.flipped.iter().all(|f| f.segment == 1));
    assert_eq!(h.by_segment(), vec![(1, segments[1][0], segments[1][3], 4)]);
}

#[test]
fn a_sixty_degree_kink_that_opens_one_side_of_a_step_flips_nothing() {
    // The upper ten pairs turn 60 deg about an axis normal to the helix, hinged at the
    // helix surface so the step opens on the far side, for every hinge direction.
    let n = 20;
    for radius in [0.5, 0.85] {
        let (rows, pairs) = ideal_duplex(n, radius, [0.0; 3]);
        let upper: Vec<usize> = (10..n).flat_map(|k| [k, 2 * n - 1 - k]).collect();
        for t in (0..360).step_by(15) {
            let t = f64::from(t).to_radians();
            let axis = [t.cos(), t.sin(), 0.0];
            // Hinge point on the helix surface, on the side the turn closes.
            let centre = [radius * t.sin(), -radius * t.cos(), 9.5 * 0.281];
            let r = crate::solve::symmetry::rodrigues(axis, 60_f64.to_radians());
            let mut kinked = rows.clone();
            for &v in &upper {
                let d = sub(rows[v], centre);
                kinked[v] = crate::linalg::add(mat_vec(&r, d), centre);
            }
            let h = step_handedness(&pos(&rows), &pos(&kinked), std::slice::from_ref(&pairs));
            assert!(h.flipped.is_empty(), "radius {radius}, hinge {:.0} deg", t.to_degrees());
        }
    }
}

#[test]
fn stacked_steps_reads_pairs_either_way_round_and_skips_a_bulge() {
    // Forward, reversed, flipped pairs; then a bulge (5:20 -> 7:19 is not a step).
    let segs = vec![vec![(0, 10), (1, 9), (2, 8)], vec![(18, 4), (19, 3)], vec![(5, 20), (7, 19)]];
    let steps = stacked_steps(&segs);
    assert_eq!(steps, vec![(0, (0, 10)), (0, (1, 9)), (1, (3, 19))]);
}

#[test]
fn only_steps_that_end_left_handed_where_the_build_is_right_handed_are_new_left_steps() {
    let (built, segments) = three_duplexes();
    let mut mirrored = built.clone();
    for &(i, j) in &segments[1] {
        for v in [i, j] {
            mirrored[v][0] = 10.0 - mirrored[v][0];
        }
    }
    // Mirrored after the build: four steps turn left-handed, named by their pairs.
    let h = step_handedness(&pos(&built), &pos(&mirrored), &segments);
    assert_eq!(h.new_left().len(), 4);
    assert!(h.flipped.iter().all(|f| f.to_left));
    let lines = h.new_left_lines("head".to_string());
    assert_eq!(
        lines,
        vec!["head".to_string(), "  segment 1     pairs 20:29 to 24:25, 4 step(s)".into()]
    );
    // The same four steps the other way round (left-handed in the build, right-handed after)
    // still flip, but none is a new left-handed step and the label is empty.
    let back = step_handedness(&pos(&mirrored), &pos(&built), &segments);
    assert_eq!((back.flipped.len(), back.new_left().len()), (4, 0));
    assert!(back.new_left_lines("head".to_string()).is_empty());
}

#[test]
fn two_helices_drawn_through_each_other_are_named_as_their_stems() {
    // Two 5-bp stems of 0.34 nm rise, strands 1.8 nm apart; the second (nt 20-24 / 25-29) is
    // drawn 0.1 nm off the first (nt 0-4 / 5-9), with ten unpaired nucleotides far away.
    let mut rows = vec![[0.0; 3]; 30];
    for k in 0..5 {
        let z = 0.34 * k as f64;
        rows[k] = [0.0, 0.0, z];
        rows[9 - k] = [1.8, 0.0, z];
        rows[20 + k] = [0.1, 0.0, z];
        rows[29 - k] = [1.9, 0.0, z];
    }
    for (k, r) in rows.iter_mut().enumerate().take(20).skip(10) {
        *r = [50.0 + k as f64, 0.0, 0.0];
    }
    let pos = Positions::from_rows(&rows);
    let pairs: Vec<(usize, usize)> =
        (0..5).map(|k| (k, 9 - k)).chain((0..5).map(|k| (20 + k, 29 - k))).collect();
    let segments = vec![
        (0..5).map(|k| (k, 9 - k)).collect::<Vec<_>>(),
        (0..5).map(|k| (20 + k, 29 - k)).collect(),
    ];
    let (n, groups) = hard_contacts_within(&pos, &pairs, &segments, None);
    assert!(n >= 10, "{n}");
    assert_eq!(groups.len(), 1, "{groups:?}");
    assert_eq!((groups[0].a.as_str(), groups[0].b.as_str()), ("stem 0-4/5-9", "stem 20-24/25-29"));
    assert!((groups[0].min_nm - 0.1).abs() < 1e-9);
    let line = hard_contacts_line("drawn tile", n, &groups);
    assert!(line.starts_with(&format!("drawn tile: {n} hard contact(s)")), "{line}");
    assert!(line.contains("stem 0-4/5-9 against stem 20-24/25-29"), "{line}");
    // Restricted to the first stem and the unpaired run, nothing touches.
    let (m, none) = hard_contacts_within(&pos, &pairs, &segments, Some(0..20));
    assert_eq!((m, none.len()), (0, 0));
    assert!(hard_contacts_line("drawn tile", 0, &[]).starts_with("drawn tile: no hard contact"));
}
