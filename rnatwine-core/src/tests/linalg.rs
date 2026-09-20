use super::*;

#[test]
fn svd_recovers_a_known_principal_direction() {
    // Points strung along +x with small y, z scatter: the leading right
    // singular vector must be +/- x.
    let rows: Vec<Vec3> =
        (0..20).map(|k| [k as f64, 0.01 * (k % 3) as f64, -0.02 * (k % 5) as f64]).collect();
    let (vt, sig) = svd_right_centred(&rows);
    assert!(sig[0] > sig[1] && sig[1] >= sig[2]);
    assert!(vt[0][0].abs() > 0.999, "leading direction is x, got {:?}", vt[0]);
}

#[test]
fn svd_rights_descending_sort_can_return_a_left_handed_basis() {
    // A HAZARD PINNED, not a property to rely on. `svd_right` accumulates `V`
    // from Jacobi rotations, each of which is proper, so the unsorted basis has
    // `det = +1`. It then reorders the columns by descending singular value, and
    // when that reorder is an odd permutation the returned basis is a REFLECTION.
    //
    // Callers that build a display or measurement frame from all three rows must
    // therefore check the determinant themselves (see
    // `rnatwine_run::camera::canonical_frame`); callers that use a single row as
    // a direction are unaffected. An axis-aligned cloud with extents ordered
    // y > x > z needs exactly one swap:
    let rows: [Vec3; 6] = [
        [2.0, 0.0, 0.0],
        [-2.0, 0.0, 0.0],
        [0.0, 5.0, 0.0],
        [0.0, -5.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ];
    let (vt, sig) = svd_right(&rows);
    assert!(sig[0] > sig[1] && sig[1] > sig[2], "fixture needs three distinct extents: {sig:?}");
    assert!(
        det(&vt) < 0.0,
        "expected the odd sort permutation to leave a left-handed basis, got det {}",
        det(&vt)
    );
}

#[test]
fn svd_smallest_vector_is_the_null_direction_of_a_planar_set() {
    // Rows spanning only the x-y plane: the smallest singular vector is z.
    let rows: [Vec3; 4] = [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [3.0, -1.0, 0.0], [-2.0, 0.5, 0.0]];
    let (vt, sig) = svd_right(&rows);
    assert!(sig[2] < 1e-14, "planar set has a zero singular value, got {}", sig[2]);
    assert!(vt[2][2].abs() > 0.999, "null direction is z, got {:?}", vt[2]);
}

#[test]
fn svd_of_two_rows_gives_their_exact_cross_product_direction() {
    // Two second differences: the smallest right singular vector is the
    // unique null direction cross(e0, e1).
    let e: [Vec3; 2] = [[1.0, 2.0, 3.0], [-2.0, 0.5, 1.0]];
    let (vt, _) = svd_right(&e);
    let want = normalized(cross(e[0], e[1]), 0.0).unwrap();
    let got = vt[2];
    let al = if dot(got, want) < 0.0 { scale(got, -1.0) } else { got };
    for k in 0..3 {
        assert!((al[k] - want[k]).abs() < 1e-14, "{al:?} vs {want:?}");
    }
}

#[test]
fn rotation_axis_recovers_the_generator_of_a_z_rotation() {
    let t = 0.4_f64;
    let r: Mat3 = [[t.cos(), -t.sin(), 0.0], [t.sin(), t.cos(), 0.0], [0.0, 0.0, 1.0]];
    let ax = rotation_axis(&r).unwrap();
    assert!(ax[2].abs() > 0.999999, "axis is z, got {ax:?}");
}

#[test]
fn rotation_axis_handles_the_half_turn_where_the_skew_part_vanishes() {
    // A pi rotation about x: skew part is exactly zero, so the fallback runs.
    let r: Mat3 = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
    let ax = rotation_axis(&r).unwrap();
    assert!(ax[0].abs() > 0.999999, "axis is x, got {ax:?}");
    assert!(rotation_axis(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]).is_none());
}

#[test]
fn rigid_align_recovers_an_applied_rotation_and_translation() {
    let src: Vec<Vec3> = (0..12)
        .map(|k| {
            let a = 0.31 * k as f64;
            [a.cos(), a.sin(), 0.28 * k as f64]
        })
        .collect();
    let rr = rot_a_to_b([0.0, 0.0, 1.0], normalized([0.3, -0.7, 0.6], 0.0).unwrap());
    let tt = [1.5, -2.0, 0.25];
    // dst = src @ rr.T + tt
    let dst: Vec<Vec3> = src.iter().map(|s| add(mat_vec(&rr, *s), tt)).collect();
    let (r, t) = rigid_align(&src, &dst);
    assert!((det(&r) - 1.0).abs() < 1e-12, "proper rotation, det = {}", det(&r));
    for (s, d) in src.iter().zip(dst.iter()) {
        let got = add(mat_vec(&r, *s), t);
        for k in 0..3 {
            assert!((got[k] - d[k]).abs() < 1e-11, "{got:?} vs {d:?}");
        }
    }
}

#[test]
fn rigid_align_refuses_to_produce_a_reflection() {
    // A mirrored point set: the best proper rotation is not the mirror, and
    // the determinant must still be +1.
    let src: [Vec3; 4] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let dst: [Vec3; 4] = [[0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let (r, _) = rigid_align(&src, &dst);
    assert!(det(&r) > 0.0, "det = {}", det(&r));
}

#[test]
fn a_fit_from_three_point_pairs_still_returns_a_rotation() {
    // Three pairs make `H` rank two at best, which is where the fit used to hand back
    // a singular matrix and silently scale whatever it was applied to.
    let src = [[9.0, 1.0, 0.05], [8.0, 1.0, 0.0], [7.0, 1.0, 0.1]];
    let dst = [[0.3, -0.2, 0.1], [-0.1, 0.4, -0.3], [0.2, 0.1, 0.5]];
    let (r, t) = rigid_align(&src, &dst);
    assert!((det(&r) - 1.0).abs() < 1e-9, "not a proper rotation: det {}", det(&r));
    for i in 0..3 {
        for j in 0..3 {
            let g: f64 = (0..3).map(|k| r[k][i] * r[k][j]).sum();
            let want = if i == j { 1.0 } else { 0.0 };
            assert!((g - want).abs() < 1e-9, "R is not orthonormal at ({i},{j}): {g}");
        }
    }
    // A rotation preserves the source's own distances, which is the property the
    // placement relies on.
    let d_src = norm(crate::geom::sub(src[0], src[2]));
    let m = |p: Vec3| add(mat_vec(&r, p), t);
    let d_out = norm(crate::geom::sub(m(src[0]), m(src[2])));
    assert!((d_src - d_out).abs() < 1e-9, "the fit deformed its input: {d_src} -> {d_out}");
}
