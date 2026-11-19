use super::*;
use std::time::{Duration, Instant};

use rnatwine_core::config::JunctionStates;
use rnatwine_core::geom::Positions;
use rnatwine_core::model::assembly::{Join, JoinSite};
use rnatwine_core::model::loop_roles::Role;
use rnatwine_run::runfile::Summary;
use rnatwine_run::session::{self, DesignFiles};

fn site(block: usize, copy: usize, s: &str) -> BlockSite {
    BlockSite { block, copy, site: s.to_string() }
}

/// `copies` copies of a tile joined through `key`, copy k's forward half to copy k + 1's
/// reverse half; `ring` closes the last onto the first.
fn spec(copies: usize, key: &str, ring: bool) -> AssemblySpec {
    let n = if ring { copies } else { copies - 1 };
    AssemblySpec {
        copies,
        joins: (0..n)
            .map(|k| Join {
                a: JoinSite { copy: k, site: key.into() },
                b: JoinSite { copy: (k + 1) % copies, site: key.into() },
            })
            .collect(),
        ..AssemblySpec::default()
    }
}

/// A run of `assembly` with no coordinates, its design's keys given: the card's bookkeeping.
fn entry(label: &str, assembly: AssemblySpec, keys: &[&str], count: usize) -> Entry {
    let run = RunFile {
        design: "tile".into(),
        dat: PathBuf::from("/d/tile.dat"),
        forces: PathBuf::from("/d/tile_forces.txt"),
        txt: PathBuf::from("/d/tile.txt"),
        reference: None,
        flags: Flags::adopted(),
        assembly: Some(assembly),
        roles: None,
        phase_held: None,
        start_at_minimum: None,
        pos: Positions::from_rows(&[]),
        pos_built: Positions::from_rows(&[]),
        summary: Summary {
            n_nt: 0,
            energy: 0.0,
            termination: "converged".into(),
            stalled: false,
            grad_ratio: f64::NAN,
            grad_inf_pn: f64::NAN,
            n_iter: 0,
            kl_formed: (0, 0),
            kl_detail: Vec::new(),
            n_clashes_045: 0,
            n_contacts_soft: 0,
            barriers: None,
            rmsd_nm: 0.0,
            stacks: (0, 0),
            winding_defects: None,
            solve_s: 0.0,
            ramp: Vec::new(),
        },
    };
    Entry {
        label: label.into(),
        path: None,
        run_id: None,
        run,
        keys: Ok(keys.iter().map(|k| (*k).to_string()).collect()),
        count,
    }
}

/// The 2x2 array's block joins as its config lists them: four interfaces through site "1",
/// each both ways.
fn array_joins() -> Vec<BlockJoin> {
    [((0, 0), (1, 0)), ((0, 1), (2, 0)), ((1, 3), (3, 0)), ((2, 1), (3, 3))]
        .into_iter()
        .flat_map(|((ba, ca), (bb, cb))| {
            [
                BlockJoin { a: site(ba, ca, "1"), b: site(bb, cb, "1") },
                BlockJoin { a: site(bb, cb, "1"), b: site(ba, ca, "1") },
            ]
        })
        .collect()
}

#[test]
fn open_sites_are_the_halves_no_join_inside_the_run_takes() {
    // A ring of three through "2": every copy's "2" gives both halves, so none is offered.
    let ring = open_sites(&spec(3, "2", true), &["1".into(), "2".into()]);
    assert_eq!(ring.len(), 3);
    assert!(ring.iter().all(|s| s.site == "1" && s.fwd && s.rev), "{ring:?}");
    // A chain of three: the first copy's reverse half and the last's forward half stay free.
    let chain = open_sites(&spec(3, "2", false), &["2".into()]);
    assert_eq!(
        chain,
        vec![
            OpenSite { copy: 0, site: "2".into(), fwd: false, rev: true },
            OpenSite { copy: 2, site: "2".into(), fwd: true, rev: false },
        ]
    );
    // A lone tile: every key, both halves.
    let one = open_sites(&AssemblySpec { copies: 1, ..AssemblySpec::default() }, &["1".into()]);
    assert_eq!(one, vec![OpenSite { copy: 0, site: "1".into(), fwd: true, rev: true }]);
}

#[test]
fn a_both_ways_row_is_two_joins_and_mirrored_joins_pair_back_into_rows() {
    let joins = array_joins();
    let rows = joins_to_rows(&joins);
    assert_eq!(rows.len(), 4);
    assert!(rows.iter().all(|r| r.both));
    assert_eq!(rows[2].a, site(1, 3, "1"));
    assert_eq!(rows[2].b, site(3, 0, "1"));
    assert_eq!(rows_to_joins(&rows), joins, "the config's own order comes back");
    // A join with no mirror stays one way; a mirror further down the list still pairs.
    let one = BlockJoin { a: site(0, 0, "1"), b: site(1, 0, "2") };
    let x = BlockJoin { a: site(0, 1, "3"), b: site(1, 1, "3") };
    let x_back = BlockJoin { a: x.b.clone(), b: x.a.clone() };
    let rows = joins_to_rows(&[x.clone(), one.clone(), x_back.clone()]);
    assert_eq!(rows.len(), 2);
    assert!(rows[0].both && !rows[1].both);
    assert_eq!(rows_to_joins(&rows), vec![x, x_back, one]);
}

#[test]
fn a_row_is_offered_only_the_halves_its_block_and_the_other_rows_leave_free() {
    let mut card = BlocksCard::default();
    card.entries.push(entry("ring", spec(4, "2", true), &["1", "2"], 2));
    let row = JoinRow { a: site(0, 0, "1"), b: site(1, 0, "1"), both: true };
    card.rows.push(row.clone());
    // A new row on block 0: the ring's own "2" never; copy 0's "1" is the first row's.
    let probe = JoinRow { a: site(0, 0, ""), b: site(1, 0, ""), both: false };
    let a = card.offered(&card.rows, usize::MAX, &probe, End::A);
    assert_eq!(a, (1..4).map(|c| (c, "1".to_string())).collect::<Vec<_>>());
    // The row itself still sees its own sites.
    assert!(card.offered(&card.rows, 0, &row, End::A).contains(&(0, "1".into())));
    // One way, the first row leaves block 0 copy 0's reverse half to a b end.
    card.rows[0].both = false;
    assert!(!card.offered(&card.rows, usize::MAX, &probe, End::A).contains(&(0, "1".into())));
    let b0 = JoinRow { a: site(1, 1, ""), b: site(0, 0, ""), both: false };
    assert!(card.offered(&card.rows, usize::MAX, &b0, End::B).contains(&(0, "1".into())));
    // Both ways, a site needs both halves free: block 0 copy 0's forward half is taken.
    let both = JoinRow { both: true, ..b0 };
    assert!(!card.offered(&card.rows, usize::MAX, &both, End::B).contains(&(0, "1".into())));
}

#[test]
fn a_new_row_joins_block_0_to_block_1_both_ways_through_one_free_site() {
    let mut card = BlocksCard::default();
    assert_eq!(card.new_row(), None, "no blocks, no row");
    card.entries.push(entry("ring", spec(4, "2", true), &["1", "2"], 2));
    let r = card.new_row().expect("a row");
    assert_eq!(r, JoinRow { a: site(0, 0, "1"), b: site(1, 0, "1"), both: true });
    card.rows.push(r);
    let r = card.new_row().expect("a second row");
    assert_eq!(r, JoinRow { a: site(0, 1, "1"), b: site(1, 1, "1"), both: true });
    // The halves a chain leaves are one of each kind: one way only.
    let mut chain = BlocksCard::default();
    chain.entries.push(entry("chain", spec(2, "2", false), &["2"], 2));
    let r = chain.new_row().expect("one way");
    assert_eq!(r, JoinRow { a: site(0, 1, "2"), b: site(1, 0, "2"), both: false });
}

#[test]
fn a_count_or_an_entry_removed_drops_its_rows_and_renumbers_the_blocks_after_it() {
    let mut card = BlocksCard::default();
    card.entries.push(entry("ring", spec(4, "2", true), &["1", "2"], 3));
    card.entries.push(entry("tile", AssemblySpec::default(), &["1"], 1));
    card.rows = vec![
        JoinRow { a: site(0, 0, "1"), b: site(1, 0, "1"), both: true },
        JoinRow { a: site(2, 0, "1"), b: site(3, 0, "1"), both: false },
        JoinRow { a: site(1, 1, "1"), b: site(3, 0, "1"), both: false },
    ];
    assert_eq!((card.n_blocks(), card.n_copies()), (4, 13));
    card.set_count(0, 2);
    assert_eq!(card.n_blocks(), 3);
    assert_eq!(card.rows.len(), 2, "the row of block 2 went with it");
    assert_eq!((card.rows[1].a.block, card.rows[1].b.block), (1, 2), "the tile is block 2 now");
    card.remove(0);
    assert!(card.rows.is_empty());
    assert_eq!(card.n_blocks(), 1);
}

#[test]
fn a_run_path_is_written_from_the_configs_folder() {
    let p = |s: &str| PathBuf::from(s);
    assert_eq!(
        relative_to(&p("/a/b/ring4/ring4.rtrun"), &p("/a/b/array")),
        p("../ring4/ring4.rtrun")
    );
    assert_eq!(relative_to(&p("/a/b/x.rtrun"), &p("/a/b")), p("x.rtrun"));
    assert_eq!(relative_to(&p("x.rtrun"), &p("/a")), p("x.rtrun"), "a relative path is kept");
}

#[test]
fn the_cards_config_text_reads_back_as_the_same_blocks_flags_and_roles() {
    let dir = std::env::temp_dir().join(format!("rnatwine_blocks_card_{}", std::process::id()));
    let (runs, cfgs) = (dir.join("ring4"), dir.join("array"));
    std::fs::create_dir_all(&runs).expect("scratch");
    std::fs::create_dir_all(&cfgs).expect("scratch");
    let mut e = entry("ring4.rtrun", spec(4, "2", true), &["1", "2"], 4);
    let run_path = runs.join("ring4.rtrun");
    e.run.save(&run_path).expect("saves");
    e.path = Some(run_path.clone());
    let rows = joins_to_rows(&array_joins());
    let cfg = to_config(&[e.clone()], &rows, &cfgs).expect("every entry has a file");
    assert_eq!(cfg.blocks[0].run, PathBuf::from("../ring4/ring4.rtrun"));
    let flags = Flags { axis_bend: !Flags::adopted().axis_bend, ..Flags::adopted() };
    let mut roles = Roles::new();
    roles.insert("1".into(), Role::Join);
    let p = cfgs.join("array2x2.toml");
    std::fs::write(&p, config_toml(&cfg, &flags, Some(&roles))).expect("writes");
    let c = Config::load(&p).expect("a config the command line reads");
    assert_eq!((c.flags, c.loops), (flags, Some(roles)));
    let back = c.blocks.expect("given as blocks");
    assert_eq!(back.joins, array_joins());
    let entries = load_entries(&back).expect("the run reads");
    assert_eq!(entries.len(), 1);
    assert_eq!(entries[0].count, 4);
    assert_eq!(
        entries[0].path.as_ref().map(|p| p.canonicalize().ok()),
        Some(run_path.canonicalize().ok())
    );
    assert_eq!(joins_to_rows(&back.joins), rows);
    // A run of this session has no file to name.
    let unsaved = Entry { path: None, ..e };
    assert!(to_config(&[unsaved], &rows, &cfgs).is_err());
}

// ── the card in the app, on the synthetic fixture ───────────────────────

/// Run the app's workers to the end, in a frame's order: the drawing, the relax, the placement.
fn drive(app: &mut RnatwineApp) {
    let t0 = Instant::now();
    loop {
        app.poll_drawing();
        app.poll_solve();
        app.poll_blocks();
        app.poll_runs();
        if app.job.is_none() && app.drawing.is_none() && !app.blocks.busy() && !app.runs.busy() {
            return;
        }
        assert!(t0.elapsed() < Duration::from_secs(900), "the workers did not end: {}", app.status);
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// Few iterations: the tests check the card's plumbing, not a minimum.
fn quick() -> Flags {
    Flags { plain_maxiter: 60, assembly_strain_report: false, ..Flags::adopted() }
}

#[test]
fn a_session_run_placed_twice_relaxes_as_an_ordinary_run_and_its_config_reopens_the_same() {
    let fx = rnatwine_fixture::labelled("app-blocks-card", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let inputs = CaseInputs::read(&fx.dat, &fx.forces, &fx.txt).expect("reads");
    let (k0, k1) =
        (inputs.pkf.kissing_loops[0].key.clone(), inputs.pkf.kissing_loops[1].key.clone());
    let mut app = RnatwineApp::blank();
    app.adopt(&fx.dat);
    drive(&mut app);
    app.flags = quick();
    // A dimer through its first loop both ways, adopted as this session's run #1.
    let dimer = AssemblySpec {
        copies: 2,
        joins: vec![
            Join {
                a: JoinSite { copy: 0, site: k0.clone() },
                b: JoinSite { copy: 1, site: k0.clone() },
            },
            Join {
                a: JoinSite { copy: 1, site: k0.clone() },
                b: JoinSite { copy: 0, site: k0.clone() },
            },
        ],
        ..AssemblySpec::default()
    };
    let s = session::solve_blocking_assembled(&files, &quick(), None, Some(&dimer), None, None)
        .expect("relaxes")
        .expect("not canceled");
    app.adopt_solved(Box::new(s));
    let id = app.history.latest().expect("run #1").id;

    // Two blocks of it, joined through the second loop both ways.
    app.assemble_mode = crate::assemble::AssembleMode::Blocks;
    app.add_session_run(id);
    app.blocks.set_count(0, 2);
    let offered = app.blocks.new_row().expect("the second loop is free");
    assert_eq!(
        (offered.a.site.as_str(), offered.b.site.as_str(), offered.both),
        (k1.as_str(), k1.as_str(), true)
    );
    app.blocks.rows = vec![JoinRow { a: site(0, 0, &k1), b: site(1, 1, &k1), both: true }];
    assert_eq!(app.relax_label(), "Relax 2 blocks, 4 copies");
    app.place_blocks(false);
    drive(&mut app);
    assert_eq!(app.blocks.error, None);
    let placed = app.blocks.placed.as_ref().expect("placed");
    assert_eq!((placed.start.spec.copies, placed.start.spec.joins.len()), (4, 6));
    assert_eq!(placed.start.flags.assembly_junction_states, JunctionStates::Off);
    assert!(placed.start.lines().iter().any(|l| l.contains("block 1 fitted rigidly to 2 join(s)")));
    assert!(
        placement_summary(&placed.start).starts_with("2 blocks, 4 copies placed; worst block fit")
    );
    assert_eq!(app.shown, Some(Shown::Placed { blocks: 2, copies: 4 }));
    assert_eq!(app.loaded.as_ref().map(|l| l.scene.n_nt), Some(4 * fx.n_nt));
    let (spec, start) = (placed.start.spec.clone(), placed.start.start.clone());

    // Relax starts from the placement; the result is an ordinary run.
    app.start_relax();
    assert!(app.job.is_some(), "not started: {:?} {:?}", app.load_error, app.blocks.error);
    assert_eq!(app.blocks.relaxing.as_deref(), Some("relaxing 2 blocks, 4 copies from runs"));
    drive(&mut app);
    assert_eq!(app.blocks.relaxing, None);
    let run = app.history.latest().expect("a run").id;
    assert_eq!(app.history.len(), 2);
    let rec = app.runs.records.get(run).expect("its run file");
    assert_eq!(rec.assembly.as_ref(), Some(&spec));
    assert_eq!(rec.flags.assembly_junction_states, JunctionStates::Off);
    assert!(matches!(app.shown, Some(Shown::Relaxed { copies: 4, .. })));

    // Saved as a block config: the session's run is written beside it and counts as saved.
    let p = fx.dir.join("cfg").join("dimers.toml");
    std::fs::create_dir_all(p.parent().expect("a folder")).expect("scratch");
    let written = app.save_block_config_to(&p).expect("saves");
    assert_eq!(written.len(), 1);
    assert!(app.saved_runs.contains(&id));
    // A new session opens it: the design, the flags, the blocks, the joins; and places the
    // same start, bit for bit.
    let mut fresh = RnatwineApp::blank();
    fresh.load_config_from(&p);
    assert_eq!(fresh.load_error, None);
    assert_eq!(fresh.files.as_ref().map(|f| f.name.clone()), Some(files.name.clone()));
    assert_eq!(fresh.assemble_mode, crate::assemble::AssembleMode::Blocks);
    assert_eq!(fresh.flags, quick());
    assert_eq!(fresh.blocks.n_blocks(), 2);
    assert_eq!(fresh.blocks.rows, app.blocks.rows);
    fresh.place_blocks(false);
    drive(&mut fresh);
    let again = fresh.blocks.placed.as_ref().expect("placed again");
    assert_eq!(again.start.spec, spec);
    let bits = |p: &Positions| p.as_slice().iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&again.start.start), bits(&start));
}

#[test]
fn a_refused_placement_is_shown_as_the_engine_words_it_and_nothing_is_relaxed() {
    let fx = rnatwine_fixture::labelled("app-blocks-refused", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("fixture discovers");
    let s = session::solve_blocking_assembled(&files, &quick(), None, None, None, None)
        .expect("relaxes")
        .expect("not canceled");
    let mut app = RnatwineApp::blank();
    app.adopt(&fx.dat);
    drive(&mut app);
    app.flags = quick();
    app.adopt_solved(Box::new(s));
    let id = app.history.latest().expect("run #1").id;
    app.assemble_mode = crate::assemble::AssembleMode::Blocks;
    app.add_session_run(id);
    app.blocks.set_count(0, 2);
    // Two blocks and no join between them.
    app.start_relax();
    drive(&mut app);
    let e = app.blocks.error.clone().expect("refused");
    assert!(e.contains("joined to nothing that reaches block 0"), "{e}");
    assert!(app.blocks.placed.is_none());
    assert_eq!(app.history.len(), 1, "nothing relaxed");
}
