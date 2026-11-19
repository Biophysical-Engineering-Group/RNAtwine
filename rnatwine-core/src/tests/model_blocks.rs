use super::*;

use crate::model::junction_state::JunctionPivot;

fn site(copy: usize, site: &str) -> JoinSite {
    JoinSite { copy, site: site.into() }
}

fn bsite(block: usize, copy: usize, site: &str) -> BlockSite {
    BlockSite { block, copy, site: site.into() }
}

/// Both ways between two block copies through one site, as an interface of two loop halves.
fn both_ways(a: (usize, usize), b: (usize, usize), key: &str) -> Vec<BlockJoin> {
    vec![
        BlockJoin { a: bsite(a.0, a.1, key), b: bsite(b.0, b.1, key) },
        BlockJoin { a: bsite(b.0, b.1, key), b: bsite(a.0, a.1, key) },
    ]
}

/// A ring of `n` copies through site "r", copy k to copy k + 1.
fn ring(n: usize) -> AssemblySpec {
    AssemblySpec {
        copies: n,
        joins: (0..n).map(|k| Join { a: site(k, "r"), b: site((k + 1) % n, "r") }).collect(),
        ..AssemblySpec::default()
    }
}

fn block(label: &str, assembly: AssemblySpec) -> Block {
    Block {
        label: label.into(),
        assembly,
        design: None,
        sites: vec!["r".into(), "x".into(), "sc".into()],
    }
}

fn message(r: Result<Expanded>) -> String {
    r.expect_err("refused").to_string()
}

#[test]
fn a_block_table_parses_round_trips_and_numbers_its_repeats_one_after_another() {
    let text = r#"
        [assembly]
        [[assembly.block]]
        run = "ring4.rtrun"
        count = 3
        [[assembly.block]]
        run = "/abs/tile.rtrun"
        [[assembly.block_join]]
        a = { block = 0, copy = 1, site = "x" }
        b = { block = 3, copy = 0, site = "x" }
        [flags]
        assembly_strain_report = false
    "#;
    let c = crate::config::Config::from_toml(text).expect("parses");
    assert!(c.assembly.is_none(), "the flat assembly waits for the runs");
    assert!(!c.flags.assembly_strain_report, "flags beside blocks apply as for any config");
    let mut b = c.blocks.expect("blocks");
    assert_eq!(b.runs().len(), 4);
    assert_eq!(b.joins, vec![BlockJoin { a: bsite(0, 1, "x"), b: bsite(3, 0, "x") }]);
    let back = BlockConfig::from_toml(&b.to_toml_table()).expect("reparses");
    assert_eq!(back, b);
    b.resolve_runs(Path::new("/cfg/dir"));
    assert_eq!(b.runs()[0], Path::new("/cfg/dir/ring4.rtrun"));
    assert_eq!(b.runs()[3], Path::new("/abs/tile.rtrun"), "an absolute path is kept");
}

#[test]
fn a_block_table_with_flat_keys_or_bad_entries_is_refused_by_name() {
    let refuse = |assembly: &str| {
        crate::config::Config::from_toml(&format!("[assembly]\n{assembly}"))
            .expect_err("refused")
            .to_string()
    };
    let one = "[[assembly.block]]\nrun = \"a.rtrun\"\n";
    let e = refuse(&format!("copies = 2\n{one}"));
    assert!(e.contains("not both"), "{e}");
    let e = refuse(&format!("{one}[[assembly.join]]\na = {{ copy = 0, site = \"x\" }}\n"));
    assert!(e.contains("\"join\""), "{e}");
    let e = refuse("[[assembly.block]]\nrun = \"a.rtrun\"\ncount = 0\n");
    assert!(e.contains("count must be a whole number of at least 1"), "{e}");
    let e = refuse("[[assembly.block]]\ncount = 2\n");
    assert!(e.contains("run must be the path"), "{e}");
    let e = refuse("[[assembly.block_join]]\na = { block = 0, copy = 0, site = \"x\" }\n");
    assert!(e.contains("no [[assembly.block]]"), "{e}");
    let e = refuse(&format!("{one}[[assembly.block_join]]\na = {{ block = 0, copy = 0 }}\n"));
    assert!(e.contains("site must be a pseudoknot key"), "{e}");
    let e = refuse(&format!("{one}[[assembly.block]]\nrun = \"b\"\nrotate = 1\n"));
    assert!(e.contains("unknown key \"rotate\""), "{e}");
}

#[test]
fn blocks_expand_into_one_assembly_with_every_join_renumbered_block_by_block() {
    let mut dimer = AssemblySpec {
        copies: 2,
        joins: vec![
            Join { a: site(0, "r"), b: site(1, "r") },
            Join { a: site(1, "r"), b: site(0, "r") },
        ],
        ..AssemblySpec::default()
    };
    dimer.per_copy = vec![CopyEntry { copy: 1, sequence: Some("ACGU".into()), design: None }];
    let blocks =
        [block("ring", ring(3)), block("dimer", dimer), block("tile", AssemblySpec::default())];
    let mut joins = both_ways((0, 2), (1, 0), "x");
    joins.push(BlockJoin { a: bsite(1, 1, "x"), b: bsite(2, 0, "x") });
    let e = expand(&blocks, &joins).expect("expands");
    assert_eq!(e.first_copy, vec![0, 3, 5]);
    assert_eq!(e.spec.copies, 6);
    let has = |a: (usize, &str), b: (usize, &str)| {
        e.spec.joins.contains(&Join { a: site(a.0, a.1), b: site(b.0, b.1) })
    };
    // The ring's own joins, the dimer's moved three copies on, and the block joins.
    assert!(has((0, "r"), (1, "r")) && has((2, "r"), (0, "r")));
    assert!(has((3, "r"), (4, "r")) && has((4, "r"), (3, "r")));
    assert!(has((2, "x"), (3, "x")) && has((3, "x"), (2, "x")) && has((4, "x"), (5, "x")));
    assert_eq!(e.spec.joins.len(), 3 + 2 + 3);
    // Canonical order, as every spec that enters a build.
    let mut sorted = e.spec.clone();
    sorted.sort_joins();
    assert_eq!(sorted.joins, e.spec.joins);
    // A copy's own letters move with it.
    assert_eq!(
        e.spec.per_copy,
        vec![CopyEntry { copy: 4, sequence: Some("ACGU".into()), design: None }]
    );
}

#[test]
fn a_block_of_another_design_cuts_each_of_its_copies_from_that_design() {
    let other = Block { design: Some(PathBuf::from("/d/other.dat")), ..block("other", ring(3)) };
    let mut own_copy = ring(3);
    own_copy.per_copy =
        vec![CopyEntry { copy: 2, sequence: None, design: Some(PathBuf::from("/d/third.dat")) }];
    let blocks = [block("ring", own_copy), other];
    let e = expand(&blocks, &both_ways((0, 0), (1, 0), "x")).expect("expands");
    let designs: Vec<(usize, Option<&Path>)> =
        e.spec.per_copy.iter().map(|c| (c.copy, c.design.as_deref())).collect();
    assert_eq!(
        designs,
        vec![
            (2, Some(Path::new("/d/third.dat"))),
            (3, Some(Path::new("/d/other.dat"))),
            (4, Some(Path::new("/d/other.dat"))),
            (5, Some(Path::new("/d/other.dat"))),
        ]
    );
}

#[test]
fn the_blocks_junction_state_is_the_assemblys_and_must_be_one_state() {
    let p = |s: [usize; 4]| JunctionPivot { steps: s, turn: 1 };
    let pivoted = |steps| AssemblySpec { pivots: vec![p(steps)], ..ring(3) };
    let joins = both_ways((0, 0), (1, 0), "x");
    let same = [block("a", pivoted([1, 5, 9, 13])), block("b", pivoted([1, 5, 9, 13]))];
    let e = expand(&same, &joins).expect("one state");
    assert_eq!(e.spec.pivots, vec![p([1, 5, 9, 13])], "the tile's steps, unchanged");
    let differ = [block("a", pivoted([1, 5, 9, 13])), block("b", ring(3))];
    assert!(message(expand(&differ, &joins)).contains("different junction states"));
    let other = Block { design: Some("/o.dat".into()), ..block("b", pivoted([1, 5, 9, 13])) };
    let both = [block("a", ring(3)), other];
    assert!(message(expand(&both, &joins)).contains("built as drawn"));
    let none_own = [
        Block { design: Some("/o.dat".into()), ..block("a", ring(3)) },
        Block { design: Some("/o.dat".into()), ..block("b", ring(3)) },
    ];
    assert!(message(expand(&none_own, &joins)).contains("no block is of the run's design"));
}

#[test]
fn what_a_block_join_cannot_mean_is_refused_with_the_block_named() {
    let blocks = [block("ringA", ring(3)), block("ringB", ring(3))];
    let one = |a: BlockSite, b: BlockSite| vec![BlockJoin { a, b }];
    let e = message(expand(&blocks, &one(bsite(2, 0, "x"), bsite(1, 0, "x"))));
    assert!(e.contains("names block 2 but the config gives 2 block(s)"), "{e}");
    let e = message(expand(&blocks, &one(bsite(0, 3, "x"), bsite(1, 0, "x"))));
    assert!(e.contains("copy 3 of block 0 (ringA), which has 3 copy/copies"), "{e}");
    let e = message(expand(&blocks, &one(bsite(0, 0, "q"), bsite(1, 0, "x"))));
    assert!(e.contains("site \"q\"") && e.contains("does not declare"), "{e}");
    let e = message(expand(&blocks, &one(bsite(0, 0, "x"), bsite(0, 1, "x"))));
    assert!(e.contains("joins block 0 (ringA) to itself"), "{e}");
    // The ring takes both halves of site "r" on every copy.
    let e = message(expand(&blocks, &one(bsite(0, 1, "r"), bsite(1, 0, "x"))));
    assert!(e.contains("forward half of copy 1 site \"r\" of block 0 (ringA)"), "{e}");
    assert!(e.contains("a join inside block 0 (ringA) (its run's)"), "{e}");
    let e = message(expand(&blocks, &one(bsite(0, 1, "x"), bsite(1, 2, "r"))));
    assert!(e.contains("reverse half of copy 2 site \"r\" of block 1 (ringB)"), "{e}");
    let mut twice = both_ways((0, 0), (1, 0), "x");
    twice.push(BlockJoin { a: bsite(0, 0, "x"), b: bsite(1, 1, "x") });
    let e = message(expand(&blocks, &twice));
    assert!(e.contains("which assembly.block_join[0] already takes"), "{e}");
    let three = [block("a", ring(3)), block("b", ring(3)), block("c", ring(3))];
    let e = message(expand(&three, &both_ways((0, 0), (1, 0), "x")));
    assert!(e.contains("block(s) [2] are joined to nothing"), "{e}");
}

// ─── placement on a motif that is a pure translation ────────────────────────
//
// One copy is 12 points: site "x" has its forward half at rows 0-2 and its reverse half at
// rows 3-5, the forward half moved by `TX`; site "y" likewise at rows 6-8 and 9-11 by `TY`.
// The test motif puts a partner's half `DX` (`DY`) from the donating half, unturned, so a join
// through "x" carries its receiving copy by `DX - TX`. Copies so tile a lattice exactly, and a
// cycle of joins closes when its steps sum to zero.

const NT: usize = 12;
const TX: Vec3 = [1.0, 0.0, 0.0];
const TY: Vec3 = [0.0, 1.0, 0.0];
const DX: Vec3 = [5.0, 0.0, 0.0];
const DY: Vec3 = [0.0, 4.0, 0.0];

fn tile() -> Vec<Vec3> {
    let fx = [[0.0, 0.0, 0.0], [0.3, 0.5, 0.1], [0.1, 0.2, 0.7]];
    let fy = [[2.0, 1.0, 0.2], [2.4, 1.1, -0.3], [2.2, 1.6, 0.4]];
    let mut rows: Vec<Vec3> = fx.to_vec();
    rows.extend(fx.iter().map(|&p| add(p, TX)));
    rows.extend(fy);
    rows.extend(fy.iter().map(|&p| add(p, TY)));
    rows
}

fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn geom(key: &str, donor: usize, receiver: usize, y: bool, motif_step: Vec3) -> JoinGeom {
    let t = tile();
    let (f, r) = if y { (6..9, 9..12) } else { (0..3, 3..6) };
    let tpl_fwd: Vec<Vec3> = t[f.clone()].to_vec();
    JoinGeom {
        key: key.into(),
        donor,
        receiver,
        fwd: f.collect(),
        rev: r.collect(),
        tpl_rev: tpl_fwd.iter().map(|&p| add(p, motif_step)).collect(),
        tpl_fwd,
        rung_nm: 1.0,
        source: "test motif",
    }
}

/// A rigid motion that is neither small nor about an axis the tile favours.
fn pose(k: usize) -> (Mat3, Vec3) {
    let a = 0.7 + k as f64;
    let (c, s) = (a.cos(), a.sin());
    let rz: Mat3 = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let (c2, s2) = ((0.4 * a).cos(), (0.4 * a).sin());
    let rx: Mat3 = [[1.0, 0.0, 0.0], [0.0, c2, -s2], [0.0, s2, c2]];
    (crate::linalg::matmul(&rz, &rx), [3.0 * k as f64, -2.0, 1.5 * k as f64])
}

/// Block `b` of `copies` copies, copy `j` of it at `at[j]` in the arrangement, handed to the
/// placement in a frame of its own (`pose(b)`).
fn block_rows(b: usize, at: &[Vec3]) -> Positions {
    let t = tile();
    let rows: Vec<Vec3> = at
        .iter()
        .flat_map(|&o| t.iter().map(move |&p| add(p, o)).collect::<Vec<_>>())
        .map(|p| apply(pose(b), p))
        .collect();
    Positions::from_rows(&rows)
}

fn max_dev(a: &Positions, b: &Positions) -> f64 {
    a.rows().zip(b.rows()).map(|(p, q)| norm(sub(p, q))).fold(0.0, f64::max)
}

#[test]
fn two_blocks_joined_both_ways_consistently_are_placed_exactly_from_any_frame() {
    // Each block is two copies one "x" step apart. Block 1 sits one "x" step from block 0's
    // copy 1 through "x" one way, and reaches back through "y" the other way: the "y" step is
    // set to the negative of the "x" step, so the two joins agree.
    let ux = sub(DX, TX);
    let dy = add(TY, [-ux[0], -ux[1], -ux[2]]);
    let layout = CopyLayout::uniform(4, NT);
    let geoms = vec![
        geom("x#0->x#1", 0, 1, false, DX),
        geom("x#2->x#3", 2, 3, false, DX),
        geom("x#1->x#2", 1, 2, false, DX),
        geom("y#2->y#1", 2, 1, true, dy),
    ];
    let p0 = block_rows(0, &[[0.0; 3], ux]);
    let p1 = block_rows(1, &[[0.0; 3], ux]);
    let placed = place_blocks(&[0, 2], &layout, &[&p0, &p1], &geoms).expect("places");
    assert_eq!(placed.joins.len(), 2, "only the joins between blocks are fitted");
    let fit = &placed.fits[1];
    assert_eq!((fit.block, fit.from, fit.joins.len()), (1, Some(0), 2), "{fit:?}");
    assert!(fit.fit_nm < 1e-9, "consistent joins seat exactly: {}", fit.fit_nm);
    // Block 0 is where its run left it; block 1 where the arrangement puts it, in that frame.
    let truth = block_rows(0, &[[0.0; 3], ux, scale(ux, 2.0), scale(ux, 3.0)]);
    assert!(max_dev(&placed.start_nm, &truth) < 1e-9);
    // Each join's pairs lie one motif step apart, as the motif rests them.
    for j in &placed.joins {
        let step = if j.key.starts_with('x') { norm(DX) } else { norm(dy) };
        assert!(j.rmsd_nm < 1e-9 && (j.mean_rung_nm - step).abs() < 1e-9, "{j:?}");
    }
    // Joins that disagree are fitted by least squares, and the residual says so.
    let mut bent = geoms.clone();
    bent[3] = geom("y#2->y#1", 2, 1, true, add(dy, [0.0, 0.0, 0.6]));
    let placed = place_blocks(&[0, 2], &layout, &[&p0, &p1], &bent).expect("places");
    assert!(placed.fits[1].fit_nm > 0.05, "{}", placed.fits[1].fit_nm);
}

fn scale(v: Vec3, s: f64) -> Vec3 {
    [v[0] * s, v[1] * s, v[2] * s]
}

#[test]
fn a_block_closing_a_cycle_is_fitted_to_all_its_joins_and_a_square_closes_exactly() {
    // Four blocks of two copies on a square: A, B one "y" step on, C two "x" steps on, D both.
    // D is joined to B and to C, and is fitted to both at once.
    let (ux, uy) = (sub(DX, TX), sub(DY, TY));
    let layout = CopyLayout::uniform(8, NT);
    let mut geoms: Vec<JoinGeom> =
        (0..4).map(|b| geom(&format!("x#{}", 2 * b), 2 * b, 2 * b + 1, false, DX)).collect();
    geoms.push(geom("y A0->B0", 0, 2, true, DY));
    geoms.push(geom("x A1->C0", 1, 4, false, DX));
    geoms.push(geom("x B1->D0", 3, 6, false, DX));
    geoms.push(geom("y C0->D0", 4, 6, true, DY));
    let at = |o: Vec3| [o, add(o, ux)];
    let (a, b, c, d) = ([0.0; 3], uy, scale(ux, 2.0), add(uy, scale(ux, 2.0)));
    let pos = [
        block_rows(0, &at(a)),
        block_rows(1, &at(b)),
        block_rows(2, &at(c)),
        block_rows(3, &at(d)),
    ];
    let refs: Vec<&Positions> = pos.iter().collect();
    let placed = place_blocks(&[0, 2, 4, 6], &layout, &refs, &geoms).expect("places");
    let last = placed.fits.iter().find(|f| f.block == 3).expect("D is placed");
    assert_eq!(last.joins.len(), 2, "D is fitted to both of its joins: {last:?}");
    assert!(last.fit_nm < 1e-9, "a square of pure steps closes: {}", last.fit_nm);
    let truth: Vec<Vec3> = [a, b, c, d]
        .iter()
        .flat_map(|&o| block_rows(0, &at(o)).rows().collect::<Vec<_>>())
        .collect();
    assert!(max_dev(&placed.start_nm, &Positions::from_rows(&truth)) < 1e-9);
    assert!(placed.joins.iter().all(|j| j.rmsd_nm < 1e-9), "{:?}", placed.joins);
    // Every block moved rigidly: block D's rotation is block A's frame read from D's.
    let rel = crate::linalg::matmul(&pose(0).0, &crate::linalg::transpose(&pose(3).0));
    for (got, want) in placed.poses[3].0.iter().zip(&rel) {
        assert!(norm(sub(*got, *want)) < 1e-9, "{got:?} against {want:?}");
    }
    // A square whose steps do not sum to zero cannot close: the residual measures it.
    let mut open = geoms.clone();
    open[7] = geom("y C0->D0", 4, 6, true, add(DY, [0.0, 0.0, 1.0]));
    let placed = place_blocks(&[0, 2, 4, 6], &layout, &refs, &open).expect("places");
    let last = placed.fits.iter().find(|f| f.block == 3).expect("D is placed");
    assert!(last.fit_nm > 0.1, "{}", last.fit_nm);
}

#[test]
fn a_block_whose_coordinates_are_not_its_copies_is_refused() {
    let layout = CopyLayout::uniform(2, NT);
    let short = Positions::from_rows(&tile()[..NT - 1]);
    let p1 = block_rows(1, &[[0.0; 3]]);
    let e = place_blocks(&[0, 1], &layout, &[&short, &p1], &[geom("x", 0, 1, false, DX)])
        .expect_err("refused")
        .to_string();
    assert!(e.contains("block 0 holds 11 nucleotides and its copies 0..1 build 12"), "{e}");
}
