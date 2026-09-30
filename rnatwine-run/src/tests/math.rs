use super::*;

fn close(a: f32, b: f32) -> bool {
    (a - b).abs() < 1e-5
}

#[test]
fn perspective_maps_near_to_zero_and_far_to_one() {
    // Clip depth is 0..1; a GL-style matrix mapping near to -1 would clip
    // away the near half of the scene.
    let p = Mat4::perspective(60_f32.to_radians(), 1.0, 0.1, 100.0);
    let at_near = p.project_point([0.0, 0.0, -0.1]).unwrap();
    let at_far = p.project_point([0.0, 0.0, -100.0]).unwrap();
    assert!(close(at_near[2], 0.0), "near -> {}", at_near[2]);
    assert!(close(at_far[2], 1.0), "far -> {}", at_far[2]);
}

#[test]
fn perspective_rejects_points_at_or_behind_the_eye() {
    let p = Mat4::perspective(60_f32.to_radians(), 1.0, 0.1, 100.0);
    assert!(p.project_point([0.0, 0.0, 0.0]).is_none());
    assert!(p.project_point([0.0, 0.0, 5.0]).is_none());
}

#[test]
fn look_at_puts_the_target_at_the_view_origin_axis() {
    let v = Mat4::look_at([0.0, 0.0, 10.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let o = v.project_point([0.0, 0.0, 0.0]).unwrap();
    assert!(close(o[0], 0.0) && close(o[1], 0.0));
    // Camera looks down -Z: a target 10 in front sits at view z = -10.
    assert!(close(o[2], -10.0), "z = {}", o[2]);
}

#[test]
fn look_at_survives_an_up_vector_parallel_to_the_view_direction() {
    // Must not return NaN when up is parallel to the view direction.
    let v = Mat4::look_at([0.0, 10.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for c in v.cols {
        for e in c {
            assert!(e.is_finite(), "NaN in view matrix: {v:?}");
        }
    }
}

#[test]
fn matrix_product_is_column_major_and_associates_with_point_transform() {
    let a = Mat4::perspective(50_f32.to_radians(), 1.7, 0.5, 50.0);
    let b = Mat4::look_at([3.0, 4.0, 5.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]);
    let p = [1.0, -2.0, 0.5];
    let via_product = a.mul(&b).project_point(p).unwrap();
    // (A*B)p must equal A(Bp); go through the un-divided homogeneous form.
    let mut bp = [0.0f32; 4];
    for (r, e) in bp.iter_mut().enumerate() {
        *e = b.at(r, 0) * p[0] + b.at(r, 1) * p[1] + b.at(r, 2) * p[2] + b.at(r, 3);
    }
    let mut abp = [0.0f32; 4];
    for (r, e) in abp.iter_mut().enumerate() {
        *e = (0..4).map(|k| a.at(r, k) * bp[k]).sum();
    }
    for i in 0..3 {
        assert!(close(via_product[i], abp[i] / abp[3]), "{via_product:?}");
    }
}

#[test]
fn quaternion_rotation_matches_the_axis_angle_it_came_from() {
    let q = quat_axis_angle([0.0, 0.0, 1.0], std::f32::consts::FRAC_PI_2);
    let m = Mat4::from_quat(q);
    let r = m.transform_dir([1.0, 0.0, 0.0]);
    assert!(close(r[0], 0.0) && close(r[1], 1.0) && close(r[2], 0.0), "{r:?}");
}

#[test]
fn composed_quaternions_compose_in_the_same_order_as_their_matrices() {
    let a = quat_axis_angle([0.0, 1.0, 0.0], 0.7);
    let b = quat_axis_angle([1.0, 0.0, 0.0], -0.4);
    let m = Mat4::from_quat(quat_normalize(quat_mul(a, b)));
    let mm = Mat4::from_quat(a).mul(&Mat4::from_quat(b));
    for c in 0..4 {
        for r in 0..4 {
            assert!(close(m.at(r, c), mm.at(r, c)), "({r},{c})");
        }
    }
}

#[test]
fn orthographic_also_maps_near_to_zero_and_far_to_one() {
    let p = Mat4::orthographic(5.0, 1.0, 1.0, 21.0);
    let n = p.project_point([0.0, 0.0, -1.0]).unwrap();
    let f = p.project_point([0.0, 0.0, -21.0]).unwrap();
    assert!(close(n[2], 0.0) && close(f[2], 1.0), "{n:?} {f:?}");
}

#[test]
fn quat_from_mat3_inverts_from_quat_in_every_branch() {
    // One rotation per branch of the conversion: small angle (trace > 0), and near-half turns
    // about each axis, where the trace is negative and the largest diagonal decides.
    let cases = [
        quat_axis_angle([0.3, -0.5, 0.8], 0.4),
        quat_axis_angle([1.0, 0.1, 0.05], 3.0),
        quat_axis_angle([0.1, 1.0, -0.05], 3.0),
        quat_axis_angle([0.05, -0.1, 1.0], 3.0),
    ];
    for q in cases {
        let m4 = Mat4::from_quat(q);
        let m = [
            [m4.at(0, 0), m4.at(0, 1), m4.at(0, 2)],
            [m4.at(1, 0), m4.at(1, 1), m4.at(1, 2)],
            [m4.at(2, 0), m4.at(2, 1), m4.at(2, 2)],
        ];
        let back = quat_from_mat3(m);
        // q and -q are the same rotation.
        let d = q.iter().zip(back).map(|(a, b)| (a - b).abs()).fold(0.0f32, f32::max);
        let e = q.iter().zip(back).map(|(a, b)| (a + b).abs()).fold(0.0f32, f32::max);
        assert!(d.min(e) < 1e-5, "{q:?} -> {back:?}");
    }
}
