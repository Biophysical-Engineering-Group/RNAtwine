use super::*;

fn ring(n: usize, r: f64, z_wave: f64) -> Positions {
    // A closed ring with a slight out-of-plane wave: three distinct
    // principal extents, so only the signs are in question.
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 / n as f64 * std::f64::consts::TAU;
            [r * t.cos(), 0.6 * r * t.sin(), z_wave * (2.0 * t).sin()]
        })
        .collect();
    Positions::from_rows(&rows)
}

#[test]
fn the_canonical_frame_is_invariant_to_flipping_the_input_axes() {
    // Negate an input axis to simulate the SVD resolving sign the other way; canonical frame must match up to the deadband.
    let p = ring(64, 8.0, 1.5);
    let mirrored = Positions::from_rows(
        &(0..p.len())
            .map(|i| {
                let r = p.row(i);
                [-r[0], r[1], -r[2]]
            })
            .collect::<Vec<_>>(),
    );
    let a = canonical_frame(&p, None);
    let b = canonical_frame(&mirrored, None);
    // A rigid reflection of the input about two axes is a rotation, so the
    // canonical projections must agree coordinate for coordinate.
    for i in 0..p.len() {
        for k in 0..3 {
            let (x, y) = (a.pos.row(i)[k], b.pos.row(i)[k]);
            assert!((x - y).abs() < 1e-9, "nt {i} axis {k}: {x} vs {y}");
        }
    }
}

fn ring_sorted_by_an_odd_permutation(n: usize, r: f64, z_wave: f64) -> Positions {
    // The same ring with its two largest extents on y and x rather than x and y.
    // `svd_right` sorts its columns by descending singular value, so this cloud
    // needs a single column SWAP - an odd permutation, which leaves its basis
    // left-handed (`det(vt) = -1`) even though every Jacobi rotation that built
    // it was proper. `ring` sorts by the identity permutation, so on its own it
    // never exercised this path, which is how a mirrored render shipped.
    let rows: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = i as f64 / n as f64 * std::f64::consts::TAU;
            [0.6 * r * t.sin(), r * t.cos(), z_wave * (2.0 * t).sin()]
        })
        .collect();
    Positions::from_rows(&rows)
}

#[test]
fn the_canonical_frame_stays_right_handed() {
    // RNA handedness is physical, so a mirrored render is a wrong picture. Assert
    // on the DETERMINANT OF THE BASIS, not on the flip product: the flip product
    // was +1 on every design in the registry while four of them still rendered
    // mirrored, because `svd_right`'s sort contributed the other reflection.
    for wave in [0.0, 0.5, 1.5, 4.0] {
        for (fixture, f) in [
            ("ring", canonical_frame(&ring(48, 6.0, wave), None)),
            (
                "odd-permutation ring",
                canonical_frame(&ring_sorted_by_an_odd_permutation(48, 6.0, wave), None),
            ),
        ] {
            let d = rnatwine_core::linalg::det(&f.axes);
            assert!(
                d > 0.0,
                "{fixture}, wave {wave}: basis det {d} (flips {:?}, flip det {})",
                f.flips,
                frame_det(f.flips)
            );
            // `det > 0` on the rows IS the right-handedness statement for this
            // basis, so there is nothing further to assert here.
        }
    }
}

#[test]
fn the_sign_reference_skips_nucleotides_inside_the_deadband() {
    // Nucleotide 0 sits at the centroid (projects to zero), isolating sign as the only question that float noise could otherwise decide.
    let rows = vec![
        [0.0, 0.0, 0.0],
        [-6.0, -2.0, -1.3],
        [6.5, 2.2, 0.4],
        [-3.2, 2.5, 1.9],
        [3.0, -2.9, -1.4],
        [1.4, 0.6, 2.2],
        [-1.7, -0.4, -1.8],
    ];
    let p = Positions::from_rows(&rows);
    // The premise: nucleotide 0 really is inside the deadband on every axis.
    let raw = rnatwine_core::analysis::report::principal_frame(&p, None);
    for k in 0..3 {
        assert!(
            raw.row(0)[k].abs() <= SIGN_DEADBAND,
            "fixture is wrong: nt 0 projects to {} on axis {k}",
            raw.row(0)[k]
        );
    }

    let f = canonical_frame(&p, None);
    for k in 0..3 {
        assert_ne!(f.reference_nt[k], Some(0), "axis {k} picked a deadband nucleotide");
    }
    assert!(frame_det(f.flips) > 0.0);
}

#[test]
fn canonical_framing_is_bit_reproducible_across_repeated_calls() {
    let p = ring(100, 12.0, 2.0);
    let a = canonical_frame(&p, None);
    let b = canonical_frame(&p, None);
    assert_eq!(a.flips, b.flips);
    assert_eq!(a.pos.as_slice(), b.pos.as_slice());
}

#[test]
fn bounds_of_an_empty_cloud_are_finite() {
    let b = Bounds::of(&[]);
    assert!(b.radius().is_finite() && b.radius() > 0.0);
}

#[test]
fn the_default_camera_frames_the_whole_bounding_sphere() {
    let pts: Vec<Vec3> = (0..50)
        .map(|i| {
            let t = i as f32 * 0.3;
            [t.cos() * 9.0, t.sin() * 5.0, (t * 0.5).sin()]
        })
        .collect();
    let b = Bounds::of(&pts);
    let cam = Camera::framing(&b, 45_f32.to_radians());
    let vp = cam.view_projection(1.0, b.radius());
    for p in &pts {
        let c = vp.project_point(*p).expect("point behind eye");
        assert!(c[0].abs() <= 1.0 && c[1].abs() <= 1.0, "outside frustum: {c:?}");
        assert!((0.0..=1.0).contains(&c[2]), "outside depth range: {c:?}");
    }
}

#[test]
fn orbit_preserves_the_eye_to_target_distance() {
    let mut cam = Camera::framing(&Bounds::of(&[[-5.0; 3], [5.0; 3]]), 0.8);
    let d0 = cam.distance;
    for _ in 0..40 {
        cam.orbit(0.13, -0.07);
        assert!((length(sub(cam.eye(), cam.target)) - d0).abs() < 1e-3);
    }
    // And the quaternion must not drift off the unit sphere over a long
    // interaction — this is why `orbit` renormalises.
    let n: f32 = cam.rotation.iter().map(|x| x * x).sum();
    assert!((n - 1.0).abs() < 1e-5, "quaternion norm drifted to {n}");
}

#[test]
fn a_ray_through_the_viewport_centre_hits_the_target() {
    let cam = Camera::framing(&Bounds::of(&[[-3.0; 3], [3.0; 3]]), 0.9);
    let (o, d) = cam.ray(0.0, 0.0, 1.6);
    let hit = ray_point_distance(o, d, cam.target).expect("target behind camera");
    assert!(hit.0 < 1e-4, "center ray missed the target by {}", hit.0);
}

#[test]
fn zoom_is_multiplicative_and_reversible() {
    let mut cam = Camera::framing(&Bounds::of(&[[-1.0; 3], [1.0; 3]]), 0.9);
    let d0 = cam.distance;
    cam.zoom(120.0);
    cam.zoom(-120.0);
    assert!((cam.distance - d0).abs() / d0 < 1e-5);
}

#[test]
fn a_scroll_burst_moves_one_bounded_step_and_zoom_stays_near_the_framing() {
    let mut cam = Camera::framing(&Bounds::of(&[[-1.0; 3], [1.0; 3]]), 0.9);
    let d0 = cam.distance;
    cam.zoom(1e6);
    assert!((cam.distance - d0 / ZOOM_STEP_MAX).abs() / d0 < 1e-5, "one event, one step");
    for _ in 0..500 {
        cam.zoom(5000.0);
    }
    assert!((cam.distance - d0 * ZOOM_NEAR_FRACTION).abs() / d0 < 1e-5);
    for _ in 0..500 {
        cam.zoom_by(0.01);
    }
    assert!((cam.distance - d0 * ZOOM_FAR_MULTIPLE).abs() / d0 < 1e-4);
}

#[test]
fn a_non_finite_zoom_or_pinch_is_ignored_and_a_poisoned_camera_returns_to_its_framing() {
    let mut cam = Camera::framing(&Bounds::of(&[[-1.0; 3], [1.0; 3]]), 0.9);
    let d0 = cam.distance;
    for bad in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
        cam.zoom(bad);
        cam.zoom_by(bad);
    }
    cam.zoom_by(0.0);
    cam.zoom_by(-2.0);
    assert_eq!(cam.distance, d0);
    cam.orbit(f32::NAN, 0.0);
    assert!(cam.rotation.iter().all(|v| v.is_finite()));
    assert_eq!(cam.distance, d0);
    cam.pan(f32::INFINITY, 0.0);
    assert!(cam.target.iter().all(|v| v.is_finite()));
}

#[test]
fn a_pinch_zooms_in_the_same_sense_as_scrolling_up() {
    let mut a = Camera::framing(&Bounds::of(&[[-1.0; 3], [1.0; 3]]), 0.9);
    let mut b = a.clone();
    a.zoom(100.0);
    b.zoom_by((100.0 * ZOOM_PER_SCROLL_POINT).exp());
    assert!((a.distance - b.distance).abs() / a.distance < 1e-6);
    assert!(a.distance < Camera::framing(&Bounds::of(&[[-1.0; 3], [1.0; 3]]), 0.9).distance);
}

#[test]
fn a_point_behind_the_camera_is_not_pickable() {
    let cam = Camera::framing(&Bounds::of(&[[-2.0; 3], [2.0; 3]]), 0.9);
    let (o, d) = cam.ray(0.0, 0.0, 1.0);
    let behind = add(o, scale(d, -5.0));
    assert!(ray_point_distance(o, d, behind).is_none());
}

#[test]
fn looking_down_the_long_axis_actually_points_along_it() {
    // The preset is only useful if it does what its name says. The canonical
    // frame puts the long axis on X, so DownLong's forward must be +/-X.
    let mut cam = Camera::framing(&Bounds::of(&[[0.0; 3], [10.0, 1.0, 1.0]]), 0.9);
    cam.view_preset(ViewPreset::DownLong);
    let (_, _, fwd) = cam.basis();
    assert!(fwd[0].abs() > 0.999, "forward is {fwd:?}, not along X");

    cam.view_preset(ViewPreset::DownSecond);
    let (_, _, fwd) = cam.basis();
    assert!(fwd[1].abs() > 0.999, "forward is {fwd:?}, not along Y");

    cam.view_preset(ViewPreset::Canonical);
    let (_, _, fwd) = cam.basis();
    assert!(fwd[2].abs() > 0.999, "canonical must look down Z, got {fwd:?}");
}

#[test]
fn a_quarter_roll_keeps_the_view_direction_and_turns_the_up_vector() {
    let mut cam = Camera::framing(&Bounds::of(&[[0.0; 3], [10.0, 1.0, 1.0]]), 0.9);
    let (_, up0, fwd0) = cam.basis();
    cam.view_preset(ViewPreset::RollQuarter);
    let (_, up1, fwd1) = cam.basis();
    for k in 0..3 {
        assert!((fwd0[k] - fwd1[k]).abs() < 1e-5, "a roll changed the view direction");
    }
    let dot: f32 = (0..3).map(|k| up0[k] * up1[k]).sum();
    assert!(dot.abs() < 1e-5, "up did not turn a quarter: dot {dot}");
}

#[test]
fn a_preset_moves_the_camera_and_nothing_else() {
    let b = Bounds::of(&[[0.0; 3], [10.0, 1.0, 1.0]]);
    let mut cam = Camera::framing(&b, 0.9);
    let (t, d) = (cam.target, cam.distance);
    cam.view_preset(ViewPreset::DownLong);
    assert_eq!(cam.target, t, "a preset moved the target");
    assert!((cam.distance - d).abs() < 1e-9, "a preset changed the distance");
}

#[test]
fn the_reported_aspects_are_the_ones_each_preset_would_actually_show() {
    // Measured extents of an elongated design, canonical frame, built geometry.
    let b = Bounds::of(&[[0.0; 3], [39.4, 19.3, 17.2]]);
    let a: std::collections::HashMap<_, _> = framing_aspects(&b).into_iter().collect();
    // Canonical shows x against y.
    assert!((a[&ViewPreset::Canonical] - 39.4 / 19.3).abs() < 1e-4);
    // DownLong shows the cross-section, y against z — much rounder.
    assert!((a[&ViewPreset::DownLong] - 19.3 / 17.2).abs() < 1e-4);
    assert!(
        a[&ViewPreset::DownLong] < a[&ViewPreset::Canonical],
        "looking down the long axis must be the rounder view"
    );
    // DownSecond shows x against z.
    assert!((a[&ViewPreset::DownSecond] - 39.4 / 17.2).abs() < 1e-4);
}

#[test]
fn an_aspect_is_never_reported_below_one() {
    // The ratio is longer-over-shorter, so a tall-narrow design reports the
    // same number as the wide-flat one it is a rotation of.
    for b in [Bounds::of(&[[0.0; 3], [10.0, 2.0, 1.0]]), Bounds::of(&[[0.0; 3], [2.0, 10.0, 1.0]])]
    {
        for (p, r) in framing_aspects(&b) {
            assert!(r >= 1.0 - 1e-6, "{p:?} reported {r}");
        }
    }
}

#[test]
fn a_degenerate_extent_does_not_divide_by_zero() {
    // A single point, and a perfectly planar design.
    for b in [Bounds::of(&[[1.0; 3]]), Bounds::of(&[[0.0; 3], [10.0, 5.0, 0.0]])] {
        for (_, r) in framing_aspects(&b) {
            assert!(r.is_finite(), "aspect must stay finite, got {r}");
        }
    }
}

#[test]
fn follow_keeps_the_picture_when_the_scene_moves_rigidly() {
    let mut cam = Camera::framing(&Bounds::of(&[[-3.0, -1.0, 0.0], [4.0, 2.0, 1.0]]), 0.7);
    cam.orbit(0.13, -0.21);
    cam.pan(0.05, 0.02);
    let q = crate::math::quat_axis_angle([0.2, 0.9, -0.4], 1.1);
    let m4 = crate::math::Mat4::from_quat(q);
    let r = [
        [m4.at(0, 0), m4.at(0, 1), m4.at(0, 2)],
        [m4.at(1, 0), m4.at(1, 1), m4.at(1, 2)],
        [m4.at(2, 0), m4.at(2, 1), m4.at(2, 2)],
    ];
    let t = [1.5, -2.0, 0.7];
    let mv = |p: [f32; 3]| {
        [
            r[0][0] * p[0] + r[0][1] * p[1] + r[0][2] * p[2] + t[0],
            r[1][0] * p[0] + r[1][1] * p[1] + r[1][2] * p[2] + t[1],
            r[2][0] * p[0] + r[2][1] * p[1] + r[2][2] * p[2] + t[2],
        ]
    };
    let before = cam.view_projection(1.3, 5.0);
    let mut moved = cam.clone();
    moved.follow(r, t);
    let after = moved.view_projection(1.3, 5.0);
    for p in [[0.0, 0.0, 0.0], [2.0, -1.0, 0.5], [-3.0, 1.5, -0.2]] {
        let a = before.project_point(p).expect("in front of the camera");
        let b = after.project_point(mv(p)).expect("in front of the camera");
        for k in 0..3 {
            assert!((a[k] - b[k]).abs() < 1e-4, "{p:?}: {a:?} vs {b:?}");
        }
    }
}

#[test]
fn glide_closes_the_gap_smoothly_then_lands_and_keeps_the_orientation() {
    let mut cam = Camera::framing(&Bounds::of(&[[-3.0, -1.0, 0.0], [4.0, 2.0, 1.0]]), 0.7);
    cam.orbit(0.2, 0.1);
    let (rot, dist) = (cam.rotation, cam.distance);
    let to = [2.0, 1.0, -0.5];
    let gap0 = length(sub(to, cam.target));
    // One tau closes 1 - 1/e of the gap.
    assert!(cam.glide_to(to, GLIDE_TAU_S));
    let left = length(sub(to, cam.target)) / gap0;
    assert!((left - (-1.0f32).exp()).abs() < 1e-4, "{left}");
    // No time, no movement; then enough frames land it exactly.
    let before = cam.target;
    cam.glide_to(to, 0.0);
    assert_eq!(cam.target, before);
    let mut frames = 0;
    while cam.glide_to(to, 1.0 / 60.0) {
        frames += 1;
        assert!(frames < 200, "never landed");
    }
    assert_eq!(cam.target, to);
    assert_eq!((cam.rotation, cam.distance), (rot, dist));
}

#[test]
fn a_framing_fits_a_view_narrower_than_it_is_high_as_well() {
    let b = Bounds::of(&[[-8.0, -3.0, -1.0], [8.0, 3.0, 1.0]]);
    let cam = Camera::framing(&b, 42_f32.to_radians());
    let r = b.radius();
    // The left and right ends of the bounding sphere, for views of three shapes: each lands
    // inside the viewport, and by the same margin in the narrow views as the square one.
    let edge = |aspect: f32| {
        let q = cam.view_projection(aspect, r).project_point([r, 0.0, 0.0]).expect("in front");
        q[0].abs()
    };
    let square = edge(1.0);
    assert!(square < 0.85, "the sphere fits a square view with its margin: {square}");
    for aspect in [0.9_f32, 0.6, 0.4] {
        assert!((edge(aspect) - square).abs() < 1e-4, "aspect {aspect}: {}", edge(aspect));
    }
    // A wide view keeps the vertical field it always had.
    assert_eq!(cam.fov_for(2.5), cam.fov_y);
    assert!(edge(2.5) < square);
    // Picking agrees with the drawing: the ray through the right edge passes the point drawn there.
    let (o, d) = cam.ray(square, 0.0, 0.6);
    let (miss, _) = ray_point_distance(o, d, [r, 0.0, 0.0]).expect("ahead");
    assert!(miss < 1e-3 * r, "the ray misses the point drawn there by {miss}");
}

#[test]
fn a_pan_tracks_the_drag_and_cannot_carry_the_design_out_of_reach() {
    let b = Bounds::of(&[[-8.0, -3.0, -1.0], [8.0, 3.0, 1.0]]);
    let home = Camera::framing(&b, 42_f32.to_radians());
    // A drag of a tenth of the view's height moves the target a tenth of the height of the
    // world seen at it: the point under the pointer stays under it.
    let mut cam = home.clone();
    cam.pan(0.1, 0.0);
    let seen = 2.0 * cam.distance * (cam.fov_y * 0.5).tan();
    assert!((length(sub(cam.target, home.target)) - 0.1 * seen).abs() < 1e-4);
    let q = cam.view_projection(1.0, b.radius()).project_point(home.target).expect("in front");
    assert!(
        (q[0] - 0.2).abs() < 1e-4 && q[1].abs() < 1e-5,
        "a tenth of the height is 0.2 in NDC: {q:?}"
    );

    // A drag of hundreds of view heights (a delta given in points, say) stops at the reach,
    // and the way back is one drag, not a reset.
    for _ in 0..5 {
        cam.pan(400.0, -250.0);
    }
    let off = length(sub(cam.target, home.target));
    assert!((off - PAN_REACH * home.distance).abs() < 1e-3 * home.distance, "{off}");
    assert!(cam.target.iter().all(|v| v.is_finite()));
    assert_eq!((cam.distance, cam.rotation), (home.distance, home.rotation));
}

#[test]
fn a_point_nearer_the_eye_projects_to_a_smaller_depth_however_the_view_is_turned() {
    // What is drawn over the view (the loop handles) is ordered by this depth.
    let bounds = Bounds { min: [-10.0, -6.0, -3.0], max: [10.0, 6.0, 3.0] };
    let mut cam = Camera::framing(&bounds, 42_f32.to_radians());
    for turn in [(0.0, 0.0), (0.44, 0.06), (-0.3, 0.2), (0.9, -0.15)] {
        cam.orbit(turn.0, turn.1);
        let (_, _, forward) = cam.basis();
        let vp = cam.view_projection(1.5, bounds.radius());
        let along = |d: f32| [forward[0] * d, forward[1] * d, forward[2] * d];
        let near = vp.project_point(along(-4.0)).expect("in front of the eye");
        let far = vp.project_point(along(4.0)).expect("in front of the eye");
        assert!(near[2] < far[2], "turn {turn:?}: near {} far {}", near[2], far[2]);
        assert!((0.0..=1.0).contains(&near[2]) && (0.0..=1.0).contains(&far[2]));
    }
}
