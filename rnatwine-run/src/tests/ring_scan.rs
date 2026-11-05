use super::*;
use rnatwine_core::model::assembly::{strip_joins, Join, JoinSite};

#[test]
fn sizes_read_as_ranges_lists_or_one() {
    assert_eq!(parse_sizes("3-8").unwrap(), vec![3, 4, 5, 6, 7, 8]);
    assert_eq!(parse_sizes("6, 3,5,5").unwrap(), vec![3, 5, 6]);
    assert_eq!(parse_sizes("4").unwrap(), vec![4]);
    assert!(parse_sizes("8-3").is_err());
    assert!(parse_sizes("1-4").is_err(), "a ring has two copies or more");
    assert!(parse_sizes("").is_err());
    assert!(parse_sizes("x").is_err());
}

/// A five-copy ring through sites "1" and "3", each copy joining the next.
fn ring5() -> AssemblySpec {
    let mut joins = Vec::new();
    for k in 0..5 {
        for s in ["1", "3"] {
            joins.push(Join {
                a: JoinSite { copy: k, site: s.into() },
                b: JoinSite { copy: (k + 1) % 5, site: s.into() },
            });
        }
    }
    AssemblySpec { copies: 5, joins, lattice: None, pivots: Vec::new(), per_copy: Vec::new() }
}

#[test]
fn a_ring_layout_is_rebuilt_as_a_ring_and_a_chain_of_any_size() {
    let (ring, chain) = ring_and_chain(&ring5(), 3).unwrap();
    assert_eq!((ring.copies, ring.joins.len()), (3, 6));
    assert_eq!((chain.copies, chain.joins.len()), (3, 4));
    assert!(ring.joins.iter().any(|j| j.a.copy == 2 && j.b.copy == 0), "the ring closes");
    assert!(!chain.joins.iter().any(|j| j.a.copy == 2 && j.b.copy == 0), "the chain does not");
    // from the chain itself, the same two
    let (r2, c2) = ring_and_chain(&chain, 3).unwrap();
    assert_eq!((r2, c2), (ring, chain));
}

#[test]
fn a_strip_has_no_ring_to_scan() {
    let s = ["1".to_string(), "8".to_string()];
    let strip = AssemblySpec {
        copies: 6,
        joins: strip_joins(6, &s, &Default::default()),
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let e = ring_and_chain(&strip, 4).unwrap_err().to_string();
    assert!(e.contains("ring or a chain"), "{e}");
}

#[test]
fn a_chain_whose_sites_join_in_opposite_directions_scans_at_any_size() {
    // An eight-copy chain through sites 1-3 (copy k to k + 1) and 6 (copy k + 1 to copy k), as a
    // ribbon whose site-6 forward half sits on the other edge is written.
    let mut joins = Vec::new();
    for k in 0..7 {
        for s in ["1", "2", "3"] {
            joins.push(Join {
                a: JoinSite { copy: k, site: s.into() },
                b: JoinSite { copy: k + 1, site: s.into() },
            });
        }
        joins.push(Join {
            a: JoinSite { copy: k + 1, site: "6".into() },
            b: JoinSite { copy: k, site: "6".into() },
        });
    }
    let chain8 =
        AssemblySpec { copies: 8, joins, lattice: None, pivots: Vec::new(), per_copy: Vec::new() };
    let (ring, chain) = ring_and_chain(&chain8, 12).expect("a chain layout");
    assert_eq!((ring.copies, ring.joins.len(), chain.joins.len()), (12, 48, 44));
    let six = |s: &AssemblySpec| -> Vec<(usize, usize)> {
        s.joins.iter().filter(|j| j.a.site == "6").map(|j| (j.a.copy, j.b.copy)).collect()
    };
    assert!(six(&chain).iter().all(|&(a, b)| a == b + 1), "site 6 runs k + 1 -> k");
    assert!(six(&ring).contains(&(0, 11)), "the ring closes site 6 from copy 0 to copy 11");
    assert!(ring.joins.iter().any(|j| j.a.site == "1" && (j.a.copy, j.b.copy) == (11, 0)));
    // The chain rebuilt at its own size is the file's.
    assert_eq!(ring_and_chain(&chain8, 8).unwrap().1, chain8);
}

#[test]
fn the_chain_fit_is_the_least_squares_line_and_needs_two_sizes() {
    let pts = [(3, 310.0), (4, 405.0), (5, 505.0), (6, 600.0)];
    let f = fit_chain(&pts).expect("four sizes");
    assert!((f.mu - 97.0).abs() < 1e-9 && (f.b - 18.5).abs() < 1e-9, "{f:?}");
    let resid: Vec<f64> = pts.iter().map(|&(n, e)| e - f.at(n)).collect();
    assert!((resid.iter().sum::<f64>()).abs() < 1e-9, "residuals sum to zero: {resid:?}");
    assert!((resid[0] - 0.5).abs() < 1e-9 && (resid[1] - (-1.5)).abs() < 1e-9);
    assert!(fit_chain(&pts[..1]).is_none());
    assert!(fit_chain(&[(4, 1.0), (4, 2.0)]).is_none(), "one size twice is no line");
}

/// A ring of `m` copies of a 6-site block, each copy the last turned 360/m degrees about z
/// around the origin, the block 5 nm out.
fn synthetic_ring(m: usize) -> Positions {
    let block: Vec<Vec3> =
        (0..6).map(|i| [5.0 + 0.3 * i as f64, 0.2 * (i % 2) as f64, 0.15 * i as f64]).collect();
    let rows: Vec<Vec3> = (0..m)
        .flat_map(|k| {
            let a = (k as f64 * 360.0 / m as f64).to_radians();
            block.iter().map(move |p| {
                [a.cos() * p[0] - a.sin() * p[1], a.sin() * p[0] + a.cos() * p[1], p[2]]
            })
        })
        .collect();
    Positions::from_rows(&rows)
}

#[test]
fn a_chain_is_taken_from_a_ring_from_any_copy_and_with_one_copy_walked_on() {
    let ring = synthetic_ring(5);
    // opened with copy 2 first: chain copy c is ring copy 2 + c, around
    let opened = chain_from_ring(&ring, 5, 6, 2, 5);
    for c in 0..5 {
        for i in 0..6 {
            assert_eq!(opened.row(c * 6 + i), ring.row(((2 + c) % 5) * 6 + i));
        }
    }
    // four copies cut from the ring of five
    assert_eq!(chain_from_ring(&ring, 5, 6, 4, 4).len(), 24);
    // one copy walked on the ring of four's chain lands on its copy 0, then clears along z
    let four = chain_from_ring(&synthetic_ring(4), 4, 6, 0, 4);
    let (seated, moved) = walk_one_more(&four, 6, |_| 0);
    assert_eq!((seated.len(), moved), (30, 0.0));
    for i in 0..6 {
        let (a, b) = (seated.row(24 + i), four.row(i));
        assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-9), "site {i}: {a:?} vs {b:?}");
    }
    let near = |p: &Positions| -> usize {
        (24..30)
            .flat_map(|i| (0..24).map(move |j| (i, j)))
            .filter(|&(i, j)| p.dist(i, j) < 1.0)
            .count()
    };
    let (cleared, d) = walk_one_more(&four, 6, near);
    assert_eq!(near(&cleared), 0);
    assert!(d > 0.0 && (d / WALK_CLEAR_STEP_NM - (d / WALK_CLEAR_STEP_NM).round()).abs() < 1e-9);
    let dz = cleared.row(24)[2] - four.row(0)[2];
    assert!((dz.abs() - d).abs() < 1e-9, "moved along the screw axis: dz {dz} vs {d}");
    for i in 0..24 {
        assert_eq!(cleared.row(i), four.row(i), "the earlier copies stay");
    }
}

#[test]
fn the_lowest_start_is_kept_and_the_spread_reads_highest_less_lowest() {
    let st = |from: &str, energy| ChainStart { from: from.into(), energy };
    let starts = vec![st("own", 12.0), st("ring", 9.5), st("ring+1", 9.5), st("ring-1", 14.0)];
    assert_eq!(lowest(&starts), 1, "the first of equals");
    let row = ScanRow {
        size: 4,
        ring_energy: 20.0,
        ring_termination: "converged".into(),
        ring_formed: (4, 4),
        ring_clashes: 0,
        ring_start: "flags",
        start_energies: [None; 4],
        radii_nm: None,
        chain_energy: 9.5,
        chain_termination: "converged".into(),
        chain_formed: (3, 3),
        chain_own_energy: 12.0,
        chain_from: "ring".into(),
        chain_starts: starts,
        closure_pn_nm: 10.5,
        chain_fit_pn_nm: Some(9.0),
        wall_s: 1.0,
    };
    assert!((row.chain_spread() - 4.5).abs() < 1e-12);
    assert_eq!(row.chain_fit_residual(), Some(0.5));
    assert_eq!(row.closure_fit_pn_nm(), Some(11.0));
    // The CSV keeps every column it had, in order, and adds the new ones after them.
    let old =
        "size,ring_energy_pn_nm,ring_termination,ring_kl_formed,ring_kl_total,ring_hard_clashes,\
               chain_energy_pn_nm,chain_from,chain_termination,chain_kl_formed,chain_kl_total,\
               chain_own_energy_pn_nm,closure_pn_nm,closure_per_copy_pn_nm,closure_kt,wall_s,\
               ring_start,ring_belt_fit_pn_nm,ring_belt_chord_pn_nm,ring_axis_pn_nm,\
               belt_fit_radius_nm,belt_chord_radius_nm,";
    let text = csv(std::slice::from_ref(&row));
    let mut lines = text.lines();
    let header = lines.next().expect("header");
    assert!(header.starts_with(old), "{header}");
    let line = lines.next().expect("row");
    let (h, v): (Vec<&str>, Vec<&str>) = (header.split(',').collect(), line.split(',').collect());
    assert_eq!(h.len(), v.len());
    let col = |name: &str| v[h.iter().position(|c| *c == name).expect(name)];
    assert_eq!((col("chain_from"), col("chain_starts")), ("ring", "4"));
    assert_eq!(
        col("chain_start_energies"),
        "own=12.000000;ring=9.500000;ring+1=9.500000;ring-1=14.000000"
    );
    assert_eq!(col("closure_fit_pn_nm"), "11.000000");
    assert_eq!(col("chain_fit_mu_pn_nm"), "", "one size fits no line");
}

#[test]
fn each_chain_is_relaxed_from_every_start_and_the_lowest_kept() {
    // The fixture's two copies joined through one loop both ways, scanned at two and three.
    let fx = rnatwine_fixture::labelled("ring-scan-starts", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let key = rnatwine_core::model::build::CaseInputs::read(&fx.dat, &fx.forces, &fx.txt)
        .expect("reads")
        .pkf
        .kissing_loops[0]
        .key
        .clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    // Short relaxes, one ring start and one stage: the test reads which starts ran and which
    // was kept, not how far each converged.
    let flags =
        Flags { plain_maxiter: 80, assembly_belt: false, xo_stage: false, ..Flags::adopted() };
    let rows = scan(&files, &flags, None, &spec, &[2, 3], |_| {}).expect("scans");
    let names = |r: &ScanRow| -> Vec<String> {
        r.chain_starts.iter().map(|c| c.from.split('@').next().unwrap_or("").to_string()).collect()
    };
    // the size of two also starts from the ring of three, the size of three from the dimer
    assert_eq!(names(&rows[0]).first().map(String::as_str), Some("own"));
    assert!(
        names(&rows[0]).iter().any(|n| n == "ring")
            && names(&rows[0]).iter().any(|n| n == "ring+1")
    );
    assert!(
        names(&rows[1]).iter().any(|n| n == "ring")
            && names(&rows[1]).iter().any(|n| n == "ring-1")
    );
    for r in &rows {
        let low = r.chain_starts.iter().map(|c| c.energy).fold(f64::INFINITY, f64::min);
        assert_eq!(r.chain_energy.to_bits(), low.to_bits(), "size {}", r.size);
        assert_eq!(r.chain_starts[0].energy.to_bits(), r.chain_own_energy.to_bits());
        assert!(r.chain_spread() >= 0.0);
        assert_eq!((r.closure_pn_nm).to_bits(), (r.ring_energy - r.chain_energy).to_bits());
        // two sizes: the line passes through both
        assert!(
            r.chain_fit_residual().expect("fitted").abs() < 1e-6,
            "{:?}",
            r.chain_fit_residual()
        );
        eprintln!(
            "ring-scan-starts {} {:?} spread {:.3}",
            r.size,
            r.chain_starts,
            r.chain_spread()
        );
    }
    assert_eq!(fit_table(&rows).len(), 2 + rows.len());
}

#[test]
fn a_closure_that_is_no_strain_is_flagged_and_tied_ring_starts_are_named() {
    let st = |from: &str, energy| ChainStart { from: from.into(), energy };
    let row = |closure: f64, starts: Vec<ChainStart>, energies: [Option<f64>; 4]| ScanRow {
        size: 5,
        ring_energy: 10.0 + closure,
        ring_termination: "converged".into(),
        ring_formed: (5, 5),
        ring_clashes: 0,
        ring_start: "belt-fit",
        start_energies: energies,
        radii_nm: None,
        chain_energy: 10.0,
        chain_termination: "converged".into(),
        chain_formed: (4, 4),
        chain_own_energy: starts[0].energy,
        chain_from: "own".into(),
        chain_starts: starts,
        closure_pn_nm: closure,
        chain_fit_pn_nm: None,
        wall_s: 1.0,
    };
    let distinct = [Some(20.0), Some(25.0), Some(30.0), None];
    // A sound closure: positive, the chain's starts within it, no tie.
    let ok = row(8.0, vec![st("own", 10.0), st("ring", 11.0)], distinct);
    assert!(ok.closure_flags().is_empty() && ok.ring_starts_tied().is_empty());
    assert!(warnings(std::slice::from_ref(&ok)).is_empty());
    // Negative, and the chain's starts spread more than the closure.
    let bad = row(-2.0, vec![st("own", 10.0), st("ring", 13.0)], distinct);
    assert_eq!(bad.closure_flags(), vec!["negative", "spread"]);
    let w = warnings(std::slice::from_ref(&bad));
    assert_eq!(w.len(), 2, "{w:?}");
    assert!(w[0].contains("is negative") && w[1].contains("spread 3.00"), "{w:?}");
    // Two starts within a tenth of kT of the lowest are one set; a third further off is not.
    let tie = crate::session::RING_START_TIE_PN_NM;
    let tied =
        row(8.0, vec![st("own", 10.0)], [Some(20.0), Some(20.0 + 0.5 * tie), Some(21.0), None]);
    assert_eq!(tied.ring_starts_tied(), vec!["belt-fit", "belt-chord"]);
    assert!(warnings(std::slice::from_ref(&tied))[0].contains("are tied"));
    let text = csv(&[bad, tied]);
    let mut lines = text.lines();
    let h: Vec<&str> = lines.next().expect("header").split(',').collect();
    let at = |name: &str| h.iter().position(|c| *c == name).expect(name);
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    assert_eq!(rows[0][at("closure_flags")], "negative;spread");
    assert_eq!(rows[1][at("ring_starts_tied")], "belt-fit;belt-chord");
}

#[test]
fn a_scan_in_two_phases_gives_the_scan_in_one() {
    // The same fixture and flags as `each_chain_is_relaxed_from_every_start_and_the_lowest_kept`:
    // the rings saved and read back as run files start the chains exactly as the rings in hand.
    let fx = rnatwine_fixture::labelled("ring-scan-starts", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let key = rnatwine_core::model::build::CaseInputs::read(&fx.dat, &fx.forces, &fx.txt)
        .expect("reads")
        .pkf
        .kissing_loops[0]
        .key
        .clone();
    let site = |copy| JoinSite { copy, site: key.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let flags =
        Flags { plain_maxiter: 80, assembly_belt: false, xo_stage: false, ..Flags::adopted() };
    let one = scan(&files, &flags, None, &spec, &[2, 3], |_| {}).expect("scans");
    let dir = std::env::temp_dir().join("rnatwine_ring_scan_two_phases");
    let rings =
        scan_rings(&files, &flags, None, &spec, &[2, 3], Some(&dir), |_| {}).expect("rings");
    assert!(ring_run_path(&dir, 2).exists() && ring_run_path(&dir, 3).exists());
    // each size alone, as the second phase's jobs run
    let mut chains = Vec::new();
    for n in [2, 3] {
        chains
            .extend(scan_chains(&files, &flags, None, &spec, &[n], &dir, |_| {}).expect("chains"));
    }
    for ((a, r), c) in one.iter().zip(&rings).zip(&chains) {
        assert_eq!(a.ring_energy.to_bits(), r.energy.to_bits(), "ring {}", a.size);
        assert_eq!(a.chain_energy.to_bits(), c.energy.to_bits(), "chain {}", a.size);
        assert_eq!(a.chain_from, c.from);
        assert_eq!(a.chain_starts, c.starts);
    }
    assert!(chains[0].starts.iter().any(|s| s.from.starts_with("ring+1")), "2 starts from 3");
    assert!(chains[1].starts.iter().any(|s| s.from.starts_with("ring-1")), "3 starts from 2");
    let missing = std::env::temp_dir().join("rnatwine_ring_scan_no_rings");
    assert!(scan_chains(&files, &flags, None, &spec, &[2], &missing, |_| {}).is_err());
}
