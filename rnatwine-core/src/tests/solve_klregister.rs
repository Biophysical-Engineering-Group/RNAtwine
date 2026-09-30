use super::*;
use crate::model::kissing_loop::max_rel_fd_error;
use crate::units::KL_TARGET_NM;

/// Two loops in one synthetic design: loop 0 closed at target, loop 1 open.
pub(super) fn two_loop_design() -> (Positions, Vec<KissingLoop>) {
    let mut rows: Vec<[f64; 3]> = Vec::new();
    // loop 0 (indices 0..12): closed, staggered so it has real register
    for k in 0..6 {
        let th = 0.35 * k as f64;
        rows.push([
            -0.5 * KL_TARGET_NM * th.cos(),
            -0.5 * KL_TARGET_NM * th.sin(),
            0.51 * k as f64,
        ]);
    }
    for k in 0..6 {
        let th = 0.35 * k as f64;
        rows.push([
            0.5 * KL_TARGET_NM * th.cos(),
            0.5 * KL_TARGET_NM * th.sin(),
            0.51 * k as f64 + 0.30,
        ]);
    }
    // loop 1 (indices 12..24): open, halves 2.5 nm apart
    for k in 0..6 {
        rows.push([10.0, 0.0, 0.51 * k as f64]);
    }
    for k in 0..6 {
        rows.push([12.5, 0.4, 0.51 * k as f64 + 0.1]);
    }
    let pos = Positions::from_rows(&rows);
    let mut a = KissingLoop::from_ranges("closed", (0, 5), (6, 11), f64::NAN, 1.0);
    a.pairs = (0..6).map(|k| (k, 6 + k)).collect();
    let mut b = KissingLoop::from_ranges("open", (12, 17), (18, 23), f64::NAN, 0.5);
    b.pairs = (0..6).map(|k| (12 + k, 18 + k)).collect();
    (pos, vec![a, b])
}

#[test]
fn svd3_reconstructs_and_is_orthonormal() {
    let a = [[3.0, 1.0, -2.0], [0.5, 2.0, 4.0], [-1.0, 0.25, 1.5]];
    let (u, s, vt) = svd3(a);
    assert!(s[0] >= s[1] && s[1] >= s[2], "descending: {s:?}");
    // U S V^T == A
    let smat = [[s[0], 0.0, 0.0], [0.0, s[1], 0.0], [0.0, 0.0, s[2]]];
    let rec = matmul3(matmul3(u, smat), vt);
    for i in 0..3 {
        for j in 0..3 {
            assert!((rec[i][j] - a[i][j]).abs() < 1e-12, "{i},{j}");
        }
    }
    // orthonormality
    let uu = matmul3(transpose3(u), u);
    let vv = matmul3(vt, transpose3(vt));
    for i in 0..3 {
        for j in 0..3 {
            let want = f64::from(i == j);
            assert!((uu[i][j] - want).abs() < 1e-12);
            assert!((vv[i][j] - want).abs() < 1e-12);
        }
    }
}

#[test]
fn svd3_handles_a_rank_deficient_matrix() {
    // Coplanar points give rank-2 H; the zero U column must still be completed or det(U) = 0.
    let a = [[1.0, 2.0, 0.0], [2.0, 4.0, 0.0], [0.5, 1.0, 0.0]];
    let (u, s, _vt) = svd3(a);
    assert!(s[1] < 1e-12 && s[2] < 1e-12, "rank 1: {s:?}");
    assert!((det3(u).abs() - 1.0).abs() < 1e-10, "U stays orthonormal");
}

#[test]
fn kabsch_recovers_a_known_rigid_motion_and_never_reflects() {
    let p = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    // 40 deg about z, then a translation
    let (c40, s40) = (40.0_f64.to_radians().cos(), 40.0_f64.to_radians().sin());
    let rot = [[c40, -s40, 0.0], [s40, c40, 0.0], [0.0, 0.0, 1.0]];
    let t = [0.3, -1.2, 4.0];
    let q: Vec<[f64; 3]> = p.iter().map(|&x| apply_rc(&rot, &t, x)).collect();
    let (r, c) = kabsch(&p, &q);
    for (a, b) in p.iter().zip(&q) {
        let got = apply_rc(&r, &c, *a);
        for d in 0..3 {
            assert!((got[d] - b[d]).abs() < 1e-10);
        }
    }
    assert!((det3(r) - 1.0).abs() < 1e-10, "proper rotation, not a reflection");

    // Mirrored target must not be fit via reflection - sign(det) fix forbids it.
    let qm: Vec<[f64; 3]> = q.iter().map(|&x| [x[0], x[1], -x[2]]).collect();
    let (rm, _cm) = kabsch(&p, &qm);
    assert!((det3(rm) - 1.0).abs() < 1e-10);
}

#[test]
fn every_loop_is_restrained_but_only_closed_ones_may_be_the_source() {
    let (pos, kls) = two_loop_design();
    let info = register_templates(&pos, &kls, KL_TARGET_NM, CLOSED_FACTOR, None, None);
    assert_eq!(info.closed, vec![0], "only loop 0 is within the gate");
    assert_eq!(info.open, vec![0, 1], "BOTH loops are restrained");
    assert_eq!(info.source_kl, 0);
    assert_eq!(info.n_bp, 6);
    let t = info.template.unwrap();
    assert_eq!(t.len(), 12);
    // centred
    let mut m = [0.0; 3];
    for r in &t {
        for d in 0..3 {
            m[d] += r[d] / 12.0;
        }
    }
    for d in 0..3 {
        assert!(m[d].abs() < 1e-12);
    }
}

#[test]
fn a_sibling_reference_supplies_the_template_when_no_loop_is_closed() {
    // Without a reference the term is empty when no loop is closed; a sibling
    // reference design must supply the template in that case.
    let (pos, kls) = two_loop_design();
    let open_only = vec![kls[1].clone()];
    let bare = register_templates(&pos, &open_only, KL_TARGET_NM, CLOSED_FACTOR, None, None);
    assert!(bare.template.is_none(), "no source, no restraint");

    let withref = register_templates(
        &pos,
        &open_only,
        KL_TARGET_NM,
        CLOSED_FACTOR,
        Some(&kls[0]),
        Some(&pos),
    );
    assert!(withref.template.is_some());
    assert_eq!(withref.source_kl, -1);
    assert_eq!(withref.source.as_deref(), Some("reference design"));
    assert_eq!(withref.open, vec![0]);
    assert!(withref.closed.is_empty());
}

#[test]
fn register_is_zero_at_the_geometry_its_template_came_from() {
    let (pos, kls) = two_loop_design();
    let t =
        KLRegisterTerm::new(&pos, &kls, KL_TARGET_NM, K_REGISTER, 8.0, CLOSED_FACTOR, None, None);
    assert_eq!(t.len(), 2);
    assert!((t.k - 240.0).abs() < 1e-12, "30.0 * 8.0");
    // Site 0 is the template source, so it sits exactly on its own target.
    let r = t.rmsd_ang(&pos);
    assert!(r[0] < 1e-9, "source loop reads zero: {}", r[0]);
    assert!(r[1] > 1.0, "the open loop does not: {}", r[1]);
}

#[test]
fn register_gradient_matches_finite_differences() {
    let (pos, kls) = two_loop_design();
    let t =
        KLRegisterTerm::new(&pos, &kls, KL_TARGET_NM, K_REGISTER, 8.0, CLOSED_FACTOR, None, None);
    let touched: Vec<usize> = t.groups.iter().flatten().copied().collect();
    let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| t.energy_gradient(p));
    assert!(worst < 1e-6, "envelope-theorem gradient must be exact: {worst:e}");
}

#[test]
fn pose_sees_a_half_to_half_error_the_whole_unit_fit_hides() {
    // Build a loop whose two halves are individually rigid and correctly shaped
    // but wrongly placed relative to each other, then compare what each term reports.
    let (pos, kls) = two_loop_design();
    let reg =
        KLRegisterTerm::new(&pos, &kls, KL_TARGET_NM, K_REGISTER, 8.0, CLOSED_FACTOR, None, None);
    let pose =
        KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, true);
    assert_eq!(pose.len(), 2);
    assert!((pose.k - 60.0).abs() < 1e-12, "30.0 * 2.0");

    // Displace half B of loop 1 rigidly: intra-half geometry untouched, only
    // the half-to-half pose is wrong.
    let mut rows: Vec<[f64; 3]> = pos.rows().collect();
    for i in 18..24 {
        rows[i][1] += 0.25;
    }
    let moved = Positions::from_rows(&rows);
    let d_reg = reg.rmsd_ang(&moved)[1];
    let d_pose = pose.dev_ang(&moved)[1];
    assert!(
        d_pose > d_reg,
        "the whole-unit fit absorbs the pose error into its own rigid-body \
             freedom and under-reports it: register {d_reg:.3} A vs pose {d_pose:.3} A"
    );
}

#[test]
fn the_adopted_symmetric_pose_gradient_matches_finite_differences() {
    let (pos, kls) = two_loop_design();
    let t = KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, true);
    let touched: Vec<usize> = t.half_a.iter().chain(&t.half_b).flatten().copied().collect();
    let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| t.energy_gradient(p));
    assert!(worst < 1e-8, "pairwise-distance gradient is exact: {worst:e}");
}

#[test]
fn the_one_sided_pose_gradient_is_wrong_on_half_a_not_merely_zero() {
    // One-sided form's gradient on half A is wrong, not just zero: target_b's Kabsch fit isn't this term's argmin, so the envelope theorem doesn't apply.
    let (pos, kls) = two_loop_design();
    let one =
        KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, false);
    let touched: Vec<usize> = one.half_a.iter().flatten().copied().collect();
    let worst = max_rel_fd_error(&pos, &touched, 1e-6, |p| one.energy_gradient(p));
    assert!(
        worst > 0.5,
        "the one-sided form's half-A gradient must be reproduced as WRONG, \
             not silently corrected: relative FD error {worst:e}"
    );

    // The symmetric form, on the same nucleotides, is exact.
    let sym =
        KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, true);
    let ok = max_rel_fd_error(&pos, &touched, 1e-6, |p| sym.energy_gradient(p));
    assert!(ok < 1e-8, "symmetric form on the same coordinates: {ok:e}");
}

#[test]
fn the_symmetric_pose_energy_matches_python_on_a_synthetic_loop() {
    // Pinned energy value catches a transposed (n_b, n_a) `cross_rest` layout that no shape assertion would.
    let (pos, kls) = two_loop_design();
    let t = KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, true);
    let (e, _g) = t.energy_gradient(&pos);
    assert!(
        (e - 1_883.881_166_861_347_5).abs() < 1e-9,
        "expected Python's 1883.8811668613475, got {e:.13}"
    );
}

#[test]
fn the_one_sided_pose_form_puts_zero_force_on_half_a() {
    // Reproduced as a test so a later "simplification" back to the one-sided
    // form is caught: with zero force on A the term cannot pull the halves together.
    let (pos, kls) = two_loop_design();
    let one =
        KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, false);
    let (_e, g) = one.energy_gradient(&pos);
    let inf_on = |g: &[f64], idx: &[usize]| -> f64 {
        idx.iter()
            .flat_map(|&i| (0..3).map(move |d| (i, d)))
            .map(|(i, d)| g[i * 3 + d].abs())
            .fold(0.0_f64, f64::max)
    };
    let ga = inf_on(&g, &one.half_a[1]);
    let gb = inf_on(&g, &one.half_b[1]);
    assert!(ga < 1e-14, "one-sided: A is a fixed anchor, |g| = {ga:e}");
    assert!(gb > 1e-3, "...while B carries everything: {gb:e}");

    let sym =
        KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, true);
    let (_e2, g2) = sym.energy_gradient(&pos);
    let ga2 = inf_on(&g2, &sym.half_a[1]);
    assert!(ga2 > 1e-3, "symmetric: both halves feel it, |g| on A = {ga2:e}");
}

#[test]
fn cross_rest_is_the_templates_own_geometry() {
    let (pos, kls) = two_loop_design();
    let t = KLPoseTerm::new(&pos, &kls, KL_TARGET_NM, K_POSE, 2.0, CLOSED_FACTOR, None, None, true);
    assert_eq!(t.cross_rest[0].len(), 36, "6x6 cross-half distances");
    // rest[k][k] is the template's own rung length
    for k in 0..6 {
        let want = pos.dist(kls[0].pairs[k].0, kls[0].pairs[k].1);
        assert!((t.cross_rest[0][k * 6 + k] - want).abs() < 1e-12);
    }
}
