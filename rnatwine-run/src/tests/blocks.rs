use super::*;

use rnatwine_core::model::assembly::{Join, JoinSite};
use rnatwine_core::model::blocks::{BlockEntry, BlockSite};

/// A fixture dimer through its first loop both ways, relaxed briefly, saved as a run; the
/// design's files, the second loop's key, and the run file's path.
fn dimer_run(tag: &str) -> (DesignFiles, String, PathBuf, RunFile) {
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let inputs = CaseInputs::read(&fx.dat, &fx.forces, &fx.txt).expect("reads");
    let (k0, k1) =
        (inputs.pkf.kissing_loops[0].key.clone(), inputs.pkf.kissing_loops[1].key.clone());
    let site = |copy| JoinSite { copy, site: k0.clone() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        ..AssemblySpec::default()
    };
    let s = session::solve_blocking_assembled(&files, &quick(), None, Some(&spec), None, None)
        .expect("relaxes")
        .expect("not canceled");
    let run = s.to_runfile(None);
    let path = fx.dat.with_file_name("dimer.rtrun");
    run.save(&path).expect("saves");
    (files, k1, path, run)
}

/// Few iterations and no reference solves: the tests check the plumbing, not a minimum.
fn quick() -> Flags {
    let mut f = Flags::adopted();
    f.plain_maxiter = 60;
    f.assembly_strain_report = false;
    f
}

fn bsite(block: usize, copy: usize, site: &str) -> BlockSite {
    BlockSite { block, copy, site: site.to_string() }
}

/// Block 0's copy 0 and block 1's copy 1 through `key`, both ways.
fn interface(key: &str) -> Vec<BlockJoin> {
    vec![
        BlockJoin { a: bsite(0, 0, key), b: bsite(1, 1, key) },
        BlockJoin { a: bsite(1, 1, key), b: bsite(0, 0, key) },
    ]
}

#[test]
fn two_saved_dimers_relax_as_one_assembly_from_where_the_join_fit_places_them() {
    let (files, k1, path, run) = dimer_run("blocks-two-dimers");
    let cfg =
        BlockConfig { blocks: vec![BlockEntry { run: path, count: 2 }], joins: interface(&k1) };
    let bs = assemble_config(&files, &quick(), None, &cfg).expect("assembles");
    // Four copies: each dimer's joins, the second moved two copies on, and the interface.
    assert_eq!((bs.spec.copies, bs.spec.joins.len(), bs.first_copy.clone()), (4, 6, vec![0, 2]));
    let k0 = run.assembly.as_ref().expect("an assembly").joins[0].a.site.clone();
    for (a, b) in
        [((2, &k0), (3, &k0)), ((3, &k0), (2, &k0)), ((0, &k1), (3, &k1)), ((3, &k1), (0, &k1))]
    {
        let j = Join {
            a: JoinSite { copy: a.0, site: a.1.clone() },
            b: JoinSite { copy: b.0, site: b.1.clone() },
        };
        assert!(bs.spec.joins.contains(&j), "{j:?} in {:?}", bs.spec.joins);
    }
    assert_eq!(bs.flags.assembly_junction_states, JunctionStates::Off, "no search");
    // Block 0 lies where its run left it, bit for bit; block 1 is its run moved rigidly.
    let n = run.pos.len();
    assert_eq!(bs.start.len(), 2 * n);
    let bits = |p: &[f64]| p.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&bs.start.as_slice()[..3 * n]), bits(run.pos.as_slice()));
    let rows: Vec<_> = bs.start.rows().skip(n).collect();
    let own: Vec<_> = run.pos.rows().collect();
    let d = |p: [f64; 3], q: [f64; 3]| {
        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
    };
    for (i, j) in [(0, n - 1), (3, n / 2), (n / 3, 2 * n / 3)] {
        assert!((d(rows[i], rows[j]) - d(own[i], own[j])).abs() < 1e-9, "block 1 is rigid");
    }
    assert_eq!(bs.placement.joins.len(), 2);
    assert!(bs.lines().iter().any(|l| l.contains("block 1 fitted rigidly to 2 join(s)")));
    // The relax builds the drawn model and starts from the blocks; its schedule runs.
    let s = session::solve_blocking_assembled(
        &files,
        &bs.flags,
        None,
        Some(&bs.spec),
        Some(&bs.start),
        None,
    )
    .expect("relaxes")
    .expect("not canceled");
    assert!(s.start_at_minimum.is_none(), "a start of new joins is not at a minimum");
    assert_eq!(s.assembly.as_ref(), Some(&bs.spec));
    // Its run file records the flat assembly, and reopens and scores as any run does.
    let out = path_beside(&files, "blocks.rtrun");
    s.to_runfile(None).save(&out).expect("saves");
    let back = RunFile::load(&out).expect("loads");
    assert_eq!(back.assembly.as_ref(), Some(&bs.spec));
    assert_eq!(back.flags.assembly_junction_states, JunctionStates::Off);
    let mut f = files.clone();
    f.roles.clone_from(&back.roles);
    let scored =
        session::score(&f, &back.flags, None, back.assembly.as_ref(), &back.pos).expect("scores");
    let e = back.summary.energy;
    assert!(
        (scored.scored.energy - e).abs() <= 1e-9 * e.abs().max(1.0),
        "{} vs {e}",
        scored.scored.energy
    );
}

fn path_beside(files: &DesignFiles, name: &str) -> PathBuf {
    files.dat.with_file_name(name)
}

#[test]
fn a_block_relaxed_under_another_clasp_isomer_is_refused_and_other_flags_are_listed() {
    let (files, k1, path, run) = dimer_run("blocks-flags");
    let mut other = run.clone();
    other.flags.clasp_isomer_other = k1.clone();
    let blocks = [
        BlockRun { label: path.display().to_string(), run: run.clone() },
        BlockRun { label: "turned".into(), run: other },
    ];
    let e = assemble_blocks(&files, &quick(), None, &blocks, &interface(&k1))
        .expect_err("refused")
        .to_string();
    assert!(e.contains("block 1 (turned) was relaxed with clasp_isomer_other"), "{e}");
    let mut softer = run.clone();
    softer.flags.curl_scale *= 2.0;
    let blocks = [BlockRun { label: "a".into(), run }, BlockRun { label: "b".into(), run: softer }];
    let bs = assemble_blocks(&files, &quick(), None, &blocks, &interface(&k1)).expect("assembles");
    assert!(bs.notices.iter().any(|n| n.contains("curl_scale (block(s) [1])")), "{:?}", bs.notices);
}

#[test]
fn blocks_given_different_loop_roles_need_the_runs_own() {
    use rnatwine_core::model::loop_roles::Role;
    let (files, k1, _, run) = dimer_run("blocks-roles");
    let mut a = run.clone();
    a.roles = Some([(k1.clone(), Role::Join)].into_iter().collect());
    let mut b = run.clone();
    b.roles = Some([(k1.clone(), Role::Close)].into_iter().collect());
    let blocks = [BlockRun { label: "a".into(), run: a }, BlockRun { label: "b".into(), run: b }];
    let e = assemble_blocks(&files, &quick(), None, &blocks, &interface(&k1))
        .expect_err("refused")
        .to_string();
    assert!(e.contains("different loop roles"), "{e}");
    let mut own = files.clone();
    own.roles = Some([(k1.clone(), Role::Join)].into_iter().collect());
    let bs =
        assemble_blocks(&own, &quick(), None, &blocks, &interface(&k1)).expect("the run's own");
    assert_eq!(bs.roles, own.roles);
}

#[test]
fn a_block_of_another_design_is_cut_from_that_design() {
    let (files, k1, path, run) = dimer_run("blocks-two-designs");
    let longer = rnatwine_fixture::write(
        "blocks-two-designs-longer",
        &rnatwine_fixture::Plan { stem_bp: rnatwine_fixture::STEM_BP + 1, ..Default::default() },
    );
    let lf = DesignFiles::discover(&longer.dat).expect("discovers");
    let tile = session::solve_blocking(&lf, &quick(), None, None, None)
        .expect("relaxes")
        .expect("not canceled")
        .to_runfile(None);
    let blocks = [
        BlockRun { label: path.display().to_string(), run },
        BlockRun { label: "longer tile".into(), run: tile },
    ];
    let joins = vec![
        BlockJoin { a: bsite(0, 1, &k1), b: bsite(1, 0, &k1) },
        BlockJoin { a: bsite(1, 0, &k1), b: bsite(0, 1, &k1) },
    ];
    let bs = assemble_blocks(&files, &quick(), None, &blocks, &joins).expect("assembles");
    assert_eq!(bs.spec.copies, 3);
    let designs: Vec<(usize, Option<&Path>)> =
        bs.spec.per_copy.iter().map(|c| (c.copy, c.design.as_deref())).collect();
    assert_eq!(designs, vec![(2, Some(longer.dat.as_path()))]);
    assert_eq!(bs.start.len(), blocks[0].run.pos.len() + longer.n_nt);
}
