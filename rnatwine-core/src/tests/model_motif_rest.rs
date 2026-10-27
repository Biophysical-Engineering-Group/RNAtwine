use super::*;

/// A drawn duplex of `n` pairs turning `tw_deg` per step (other parameters A-form): strand a is
/// 0..n, strand b is n..2n with pair k = (k, 2n - 1 - k). Synthetic.
fn drawn_duplex(n: usize, tw_deg: f64) -> (Vec<Vec3>, Vec<(usize, usize)>) {
    let p = crate::model::helixfit::HelixParams::default();
    let mut rows = vec![[0.0; 3]; 2 * n];
    for k in 0..n {
        let om = tw_deg.to_radians() * k as f64;
        let z = p.rise * k as f64;
        rows[k] = [p.r_bb * om.cos(), p.r_bb * om.sin(), z];
        rows[2 * n - 1 - k] =
            [p.r_bb * (om + p.delta).cos(), p.r_bb * (om + p.delta).sin(), z + p.stagger];
    }
    (rows, (0..n).map(|k| (k, 2 * n - 1 - k)).collect())
}

/// One footprint whose template sites are the drawn duplex's first `ns` pairs, and whose run
/// is the whole duplex.
fn plan_for(rows: &[Vec3], pairs: &[(usize, usize)], ns: usize) -> Plan {
    let n = pairs.len();
    let sites: Vec<(usize, [f64; 3])> =
        pairs[..ns].iter().flat_map(|&(a, b)| [(a, rows[a]), (b, rows[b])]).collect();
    let governed: BTreeSet<usize> = sites.iter().map(|s| s.0).collect();
    let fp = MotifFootprint { sites, n_loop: 0, helices: vec![(0..2 * n).collect()] };
    let fps: BTreeMap<String, MotifFootprint> = BTreeMap::from([("m".to_string(), fp)]);
    Plan::new(&fps, &governed, pairs)
}

fn run_reads(plan: &Plan, pairs: &[(usize, usize)]) -> Vec<f64> {
    pairs
        .windows(2)
        .map(|w| {
            let p = |x: usize| plan.pos(0, x).expect("laid or site");
            step_twist(p(w[0].0), p(w[0].1), p(w[1].0), p(w[1].1))
        })
        .collect()
}

#[test]
fn s3c_conserves_each_runs_drawn_total_twist_and_lays_the_interior_uniformly() {
    for (n, tw, ns) in [(12, 30.0, 2), (15, 35.5, 3), (9, 28.0, 2)] {
        let (rows, pairs) = drawn_duplex(n, tw);
        let drawn = Positions::from_rows(&rows);
        let d: f64 = pairs
            .windows(2)
            .map(|w| step_twist(rows[w[0].0], rows[w[0].1], rows[w[1].0], rows[w[1].1]))
            .sum();
        let a_form = run_reads(&plan_for(&rows, &pairs, ns), &pairs);
        let plan = plan_for(&rows, &pairs, ns).with_conserved_twist(&drawn);
        let s3c = run_reads(&plan, &pairs);
        let total: f64 = s3c.iter().sum();
        assert!(
            (total - d).abs() < 1e-9,
            "n {n} tw {tw}: total {} vs drawn {}",
            total.to_degrees(),
            d.to_degrees()
        );
        // The P6 rule (A-form interior) does not conserve it: the interiors read the A-form twist.
        assert!((a_form.iter().sum::<f64>() - d).abs() > 1e-3);
        // Held and seated steps (the first ns) keep their S3 geometry; the interior is uniform.
        for k in 0..ns {
            assert_eq!(s3c[k].to_bits(), a_form[k].to_bits(), "step {k} is held or seated");
        }
        let int = &s3c[ns..];
        let (mn, mx) = int.iter().fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        assert!(
            mx - mn < 1e-9,
            "interior steps uniform: {} .. {} deg",
            mn.to_degrees(),
            mx.to_degrees()
        );
        let (relaid, skipped, _) = plan.s3c_summary();
        assert_eq!((relaid, skipped), (1, 0));
    }
}

#[test]
fn without_s3c_the_plan_is_the_p6_rule_bit_for_bit() {
    let (rows, pairs) = drawn_duplex(12, 30.0);
    let a = plan_for(&rows, &pairs, 2);
    let b = plan_for(&rows, &pairs, 2);
    for (n, &(p, _)) in &a.geoms[0].laid {
        assert_eq!(p.map(f64::to_bits), b.geoms[0].laid[n].0.map(f64::to_bits));
    }
    // An A-form drawing needs no change: S3c reproduces the A-form interior.
    let (rows, pairs) = drawn_duplex(12, crate::model::helixfit::HelixParams::default().twist_deg);
    let s3c = plan_for(&rows, &pairs, 2).with_conserved_twist(&Positions::from_rows(&rows));
    let p6 = plan_for(&rows, &pairs, 2);
    for (n, &(p, _)) in &p6.geoms[0].laid {
        let q = s3c.geoms[0].laid[n].0;
        assert!((0..3).all(|c| (p[c] - q[c]).abs() < 1e-9), "nt {n}");
    }
}
