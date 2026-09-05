use super::*;

#[test]
fn calibrate_recovers_the_parameters_of_a_synthetic_ideal_design() {
    // Build three segments from known parameters, then ask calibrate to
    // recover them, testing the optimiser against ground truth.
    use crate::model::helixfit as mhf;
    let truth = mhf::HelixParams {
        r_bb: 0.76,
        delta: 1.43,
        rise: 0.2795,
        twist_deg: 32.9,
        stagger: -0.271,
    };
    let n_bp = 12;
    let mut rows: Vec<Vec3> = Vec::new();
    let mut segments: Vec<Vec<(usize, usize)>> = Vec::new();
    for s in 0..3 {
        let (a, b) = mhf::ideal_duplex(n_bp, truth).unwrap();
        let base = rows.len();
        // Place each segment somewhere different, so the rigid fit has work.
        let off = [s as f64 * 7.0, s as f64 * -3.0, s as f64 * 2.0];
        let th = s as f64 * 0.7;
        let (c, si) = (th.cos(), th.sin());
        let place = |p: Vec3| -> Vec3 {
            [c * p[0] - si * p[2] + off[0], p[1] + off[1], si * p[0] + c * p[2] + off[2]]
        };
        for v in &a {
            rows.push(place(*v));
        }
        for v in &b {
            rows.push(place(*v));
        }
        segments.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
    }
    let (p, rmsd) = calibrate(&Positions::from_rows(&rows), &segments, 11, 6).unwrap();
    assert!(rmsd < 1e-9, "rmsd {rmsd}");
    let (g, t) = (p.as_vector(), truth.as_vector());
    for k in 0..5 {
        assert!(
            (g[k] - t[k]).abs() <= 1e-6 * t[k].abs().max(1.0),
            "parameter {k}: {} vs {}",
            g[k],
            t[k]
        );
    }
}

#[test]
fn calibrate_errors_when_no_segment_reaches_the_floor() {
    let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let e = calibrate(&p, &[vec![(0, 1)]], 11, 6).unwrap_err();
    assert!(format!("{e}").contains("11"), "{e}");
}

#[test]
fn the_embedded_library_parses_and_carries_all_four_bases() {
    let lib = load_rnalib().expect("the embedded RNA_lib.pdb must parse");
    assert_eq!(lib.len(), 4);
    assert_eq!(lib[&'A'].len(), 22);
    assert_eq!(lib[&'C'].len(), 20);
    assert_eq!(lib[&'G'].len(), 23);
    assert_eq!(lib[&'U'].len(), 20);
    // Atom-name normalisation: no `*` survives, and C1' is present.
    for (b, atoms) in &lib {
        assert!(!atoms.iter().any(|a| a.name.contains('*')), "base {b}");
        assert!(atoms.iter().any(|a| a.name == "C1'"), "base {b} has no C1'");
    }
    assert_eq!(lib[&'A'][0].name, "P");
}

#[test]
fn build_duplex_reproduces_a_form_bond_lengths_and_c1_spacing() {
    // Checks predictions, not inputs: bond lengths and C1' spacing on a helix.
    let seq = "GCGCAUGCGC";
    let d = build_duplex(seq).unwrap();
    let get = |s: char, i: usize, a: &str| -> Vec3 {
        for k in 0..d.len() {
            if d.strand[k] == s && d.resnum[k] == i && d.names[k] == a {
                return d.xyz[k];
            }
        }
        panic!("no atom {s}:{i}:{a}");
    };
    let bl: Vec<f64> =
        (1..10).map(|i| crate::geom::norm(sub(get('A', i + 1, "P"), get('A', i, "O3'")))).collect();
    let mean = bl.iter().sum::<f64>() / bl.len() as f64;
    let sd = (bl.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / bl.len() as f64).sqrt();
    assert!((mean - 1.60).abs() < 0.02, "O3'-P bond {mean}");
    assert!(sd < 0.01, "O3'-P bond sd {sd}");
    let c: Vec<f64> = (1..=10)
        .map(|i| crate::geom::norm(sub(get('A', i, "C1'"), get('B', 11 - i, "C1'"))))
        .collect();
    let cm = c.iter().sum::<f64>() / c.len() as f64;
    let csd = (c.iter().map(|x| (x - cm).powi(2)).sum::<f64>() / c.len() as f64).sqrt();
    assert!((cm - 10.6).abs() < 0.4, "C1'-C1' {cm}");
    assert!(csd < 0.1, "C1'-C1' sd {csd}");
}

#[test]
fn the_screw_axis_recovers_a_form_twist_and_rise() {
    // Twist and rise are derived from the transforms, not assumed.
    let (ax, p0, twist, rise) = screw_axis();
    assert!((twist - 32.70119379122403).abs() < 1e-11, "twist {twist}");
    assert!((rise - 2.810458188530501).abs() < 1e-12, "rise {rise}");
    assert!((360.0 / twist - 11.0088).abs() < 1e-3, "{}", 360.0 / twist);
    assert!((crate::geom::norm(ax) - 1.0).abs() < 1e-14);
    // `AXIS_PT` is minimum-norm, hence orthogonal to the axis; a different convention moves `apply_twist`'s rotation centre.
    assert!(dot(p0, ax).abs() < 1e-12, "p0 . ax = {}", dot(p0, ax));
}

#[test]
fn zero_twist_is_the_identity() {
    let d = build_duplex("GCGC").unwrap();
    let y = apply_twist(&d.xyz, &d.strand, &d.resnum, 4, 0.0);
    assert_eq!(y, d.xyz);
}

#[test]
fn apply_twist_is_a_rigid_rotation_of_each_base_pair() {
    // Every atom of one base pair moves by the same rotation, so intra-pair
    // distances are preserved while inter-pair ones change.
    let seq = "GCGCAUGCGC";
    let d = build_duplex(seq).unwrap();
    let y = apply_twist(&d.xyz, &d.strand, &d.resnum, seq.len(), 2.0);
    let n = seq.len();
    let members = |i: usize| -> Vec<usize> {
        (0..d.len())
            .filter(|&k| {
                (d.strand[k] == 'A' && d.resnum[k] == i)
                    || (d.strand[k] == 'B' && d.resnum[k] + i == n + 1)
            })
            .collect()
    };
    let m = members(3);
    assert!(m.len() > 20, "base pair 3 has {} atoms", m.len());
    for a in 0..m.len().min(12) {
        for b in 0..m.len().min(12) {
            let d0 = crate::geom::norm(sub(d.xyz[m[a]], d.xyz[m[b]]));
            let d1 = crate::geom::norm(sub(y[m[a]], y[m[b]]));
            assert!((d0 - d1).abs() < 1e-10, "pair-internal distance changed");
        }
    }
    // The centre base pair is (n+1)/2 = 5.5, so pairs 1 and 10 move most and
    // in opposite senses.
    let moved: f64 =
        (0..d.len()).map(|k| crate::geom::norm(sub(y[k], d.xyz[k]))).fold(0.0, f64::max);
    assert!(moved > 0.1, "apply_twist moved nothing ({moved})");
}

#[test]
fn the_padding_is_four_gc_and_trimming_renumbers_strand_a() {
    assert_eq!(pad("AAAA"), "GCGCAAAA");
    assert_eq!(PAD_5P_NT, 4);
    let seq = "GCGCAUGCGC";
    let d = build_bent(seq, 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
    // Both strands run 1..=len(seq) after the trim.
    for k in 0..d.len() {
        assert!(
            (1..=seq.len()).contains(&d.resnum[k]),
            "residue {} out of range on strand {}",
            d.resnum[k],
            d.strand[k]
        );
    }
    let na = (1..=seq.len())
        .filter(|&i| (0..d.len()).any(|k| d.strand[k] == 'A' && d.resnum[k] == i))
        .count();
    assert_eq!(na, seq.len());
}

#[test]
fn a_zero_bend_build_bent_equals_the_trimmed_unbent_duplex() {
    // `apply_bend` returns the input unchanged at zero bend, so the only
    // difference from `build_duplex` on the padded sequence is the trim.
    let seq = "GCGCAUGCGC";
    let d = build_bent(seq, 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
    let full = build_duplex(&pad(seq)).unwrap();
    let mut j = 0;
    for i in 0..full.len() {
        let (s, r) = (full.strand[i], full.resnum[i]);
        let keep = (s == 'A' && r >= PAD_5P_NT + 1 && r <= PAD_5P_NT + seq.len())
            || (s == 'B' && r >= 1 && r <= seq.len());
        if !keep {
            continue;
        }
        assert_eq!(d.xyz[j], full.xyz[i], "atom {j}");
        j += 1;
    }
    assert_eq!(j, d.len());
}

#[test]
fn fit_ideal_is_exact_recovers_zero_bend_at_machine_precision() {
    // Detects an accidental transpose: bend should recover at machine precision.
    let r = fit_ideal_is_exact("GCGCAUGCGC").unwrap();
    assert!(r.rmsd < 1e-9, "rmsd {}", r.rmsd);
    assert!(r.params.bend_deg.abs() < 1e-9, "bend {}", r.params.bend_deg);
    assert!(r.n_atoms > 400, "n_atoms {}", r.n_atoms);
    assert!(
        (r.bp_per_turn - 360.0 / step_twist_deg()).abs() < 1e-12,
        "bp_per_turn {}",
        r.bp_per_turn
    );
}

#[test]
fn the_bend_axis_is_oriented_explicitly_because_the_bend_is_not_sign_symmetric() {
    // The SVD's sign is arbitrary but not a free convention: flipping the axis
    // changes the resulting structure. The axis follows strand A 5'->3'.
    let seq = "GCGCAUGCGC";
    let ps = pad(seq);
    let d = build_duplex(&ps).unwrap();
    let x = apply_twist(&d.xyz, &d.strand, &d.resnum, ps.chars().count(), 0.5);
    let ax = oriented_bend_axis(&x, &d.strand, &d.resnum).unwrap();

    // Aligned with strand A's 5'->3' run, by construction.
    let ca = |r: usize| -> Vec3 {
        let rows: Vec<Vec3> = (0..x.len())
            .filter(|&i| d.strand[i] == 'A' && d.resnum[i] == r)
            .map(|i| x[i])
            .collect();
        crate::linalg::mean(&rows)
    };
    let run = sub(ca(ps.chars().count()), ca(1));
    assert!(dot(ax, run) > 10.0, "axis not oriented along strand A: {}", dot(ax, run));

    let bend = |a: Option<Vec3>| -> Vec<Vec3> {
        crate::model::bending::apply_bend(
            &Positions::from_rows(&x),
            56.0,
            0.35,
            30.0,
            60.0,
            a,
            crate::model::bending::RISE_ANG,
        )
        .unwrap()
        .rows()
        .collect()
    };
    let plus = bend(Some(ax));
    let minus = bend(Some([-ax[0], -ax[1], -ax[2]]));
    let worst = plus
        .iter()
        .zip(minus.iter())
        .flat_map(|(a, b)| (0..3).map(move |k| (a[k] - b[k]).abs()))
        .fold(0.0, f64::max);
    assert!(
        (worst - 24.131_828_702_484_327).abs() < 1e-6,
        "the +/- axis gap is {worst} A, python measured 24.1318"
    );
}

#[test]
fn arange_matches_numpys_half_open_count() {
    assert_eq!(arange(0.0, 121.0, 5.0).len(), 25);
    assert_eq!(arange(0.0, 331.0, 30.0).len(), 12);
    assert_eq!(arange(0.20, 0.81, 0.10).len(), 7);
    assert_eq!(arange(0.0, 0.0, 1.0).len(), 0);
    let a = arange(0.20, 0.81, 0.10);
    assert!((a[0] - 0.20).abs() < 1e-15 && (a[6] - 0.80).abs() < 1e-12);
}

#[test]
fn the_fix_list_actually_holds_a_parameter() {
    // `fix` must actually hold the parameter constant during refine.
    let seq = "GCGCAUGCGC";
    let bent = build_bent(seq, 40.0, 0.35, 0.0, 0.0, 0.0).unwrap();
    let target = duplex_as_target(&bent);
    let base = FitOptions {
        bend_grid: vec![0.0],
        frac_grid: vec![0.35],
        phase_grid: vec![0.0],
        minor_grid: vec![0.0],
        twist_grid: vec![0.0],
        min_atoms: 20,
        refine: true,
        fix: Vec::new(),
    };
    let free = fit_fragment(&target, seq, None, &base).unwrap();
    let pinned =
        fit_fragment(&target, seq, None, &FitOptions { fix: vec![FitParam::Bend], ..base })
            .unwrap();
    assert!(free.params.bend_deg > 30.0, "the refine did not find the bend: {:?}", free.params);
    assert_eq!(pinned.params.bend_deg, 0.0, "`fix` did not hold bend");
    assert!(pinned.rmsd > free.rmsd, "a pinned fit cannot beat a free one");
}

#[test]
fn too_few_shared_atoms_is_an_error_not_a_silent_bad_fit() {
    let d = build_bent("GCGCAUGCGC", 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
    let mut target = duplex_as_target(&d);
    target.truncate(1); // ~22 atoms in one residue; ask for 500
    let e = fit_fragment(
        &target,
        "GCGCAUGCGC",
        None,
        &FitOptions { min_atoms: 500, ..FitOptions::default() },
    )
    .unwrap_err();
    assert!(format!("{e}").contains("500"), "{e}");
}

#[test]
fn an_unknown_base_is_an_error() {
    let e = build_duplex("GCGN").unwrap_err();
    assert!(format!("{e}").contains('N'), "{e}");
}
