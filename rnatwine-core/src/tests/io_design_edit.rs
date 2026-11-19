use super::*;

/// A scratch folder of its own for each test.
fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir()
        .join(format!("rnatwine_test_design_edit_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// pyFuRNAce's pair frame: the partner of `f`, 1.2 units along `a1`, `a1` and `a3` reversed.
fn partner(f: &Frame) -> Frame {
    Frame {
        x: [0, 1, 2].map(|i| f.x[i] + 1.2 * f.a1[i]),
        a1: f.a1.map(|v| -v),
        a3: f.a3.map(|v| -v),
    }
}

fn start() -> Frame {
    Frame { x: [0.0; 3], a1: [1.0, 0.0, 0.0], a3: [0.0, 1.0, 0.0] }
}

/// `n` nucleotides along the ideal helix from `f`, 5' to 3'.
fn helix_from(f: Frame, n: usize) -> Vec<Frame> {
    let mut out = vec![f];
    while out.len() < n {
        let last = *out.last().unwrap();
        out.push(step(&last, false).frame(&last));
    }
    out
}

/// A hairpin: `k` stem pairs around a loop of `l`, drawn as pyFuRNAce draws a stem (the loop
/// on an arc, whatever its shape; only the stem is measured).
fn hairpin(k: usize, l: usize) -> (Vec<Frame>, String) {
    let five = helix_from(start(), k);
    let three: Vec<Frame> = five.iter().rev().map(partner).collect();
    let lp = arc_run(&five[k - 1], &three[0], l, &[]);
    let frames = [five, lp, three].concat();
    let db = format!("{}{}{}", "(".repeat(k), ".".repeat(l), ")".repeat(k));
    (frames, db)
}

const TRAP: &str = "type = mutual_trap\nstiff = 0.09\nstiff_rate = 0\nr0 = 1.2\nrate = 0\nPBC = 1";

/// Write a design folder as pyFuRNAce writes one: `.dat` (nine columns), `.top`, `.txt` and
/// `_forces.txt` (a trap each way for every stem pair). `db` separates strands with `&`.
fn write_fixture(dir: &Path, name: &str, frames: &[Frame], db: &str, pk: &str) -> PathBuf {
    let n = frames.len();
    let strands: Vec<&str> = db.split('&').collect();
    let flat: Vec<char> = db.chars().filter(|&c| c != '&').collect();
    assert_eq!(flat.len(), n);
    let bases: Vec<char> = (0..n).map(|i| ['G', 'A', 'C', 'U'][i % 4]).collect();
    let mut dat = "t = 0\nb = 1000.0 1000.0 1000.0\nE = 0 0 0\n".to_string();
    for f in frames {
        let v = [f.x, f.a1, f.a3].concat();
        let _ = writeln!(dat, "{}", v.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join(" "));
    }
    let mut top = format!("{n} {} 5->3\n", strands.len());
    let mut seq_txt = String::new();
    let mut at = 0;
    for (k, s) in strands.iter().enumerate() {
        let seq: String = bases[at..at + s.len()].iter().collect();
        at += s.len();
        let _ = writeln!(top, "{seq} type=RNA circular=false");
        if k > 0 {
            seq_txt.push('&');
        }
        seq_txt.push_str(&seq);
    }
    let txt = format!(">{name}\nSequence:\n{seq_txt}\nStructure:\n{db}\nPseudoknots info:\n{pk}\n\nBlueprint:\n(drawing)\n");
    let p = partners(&flat);
    let mut forces = String::new();
    for i in 0..n {
        if let Some(j) = p[i] {
            let _ = write!(
                forces,
                "{{\ntype = mutual_trap\nparticle = {i}\nref_particle = {j}\n{}\n}}\n\n",
                &TRAP[19..]
            );
        }
    }
    let path = |ext: &str| dir.join(format!("{name}{ext}"));
    std::fs::write(path(".dat"), dat).unwrap();
    std::fs::write(path(".top"), top).unwrap();
    std::fs::write(path(".txt"), txt).unwrap();
    std::fs::write(path("_forces.txt"), forces).unwrap();
    path(".dat")
}

fn steps_of(d: &EditableDesign) -> Vec<f64> {
    let f = d.frames();
    (0..f.len() - 1).filter(|&i| d.linked(i)).map(|i| dist(f[i].x, f[i + 1].x)).collect()
}

fn rungs_of(d: &EditableDesign) -> Vec<f64> {
    let f = d.frames();
    d.stem_pairs().iter().map(|&(i, j)| dist(f[i].x, f[j].x)).collect()
}

fn read(dir: &Path, file: &str) -> String {
    std::fs::read_to_string(dir.join(file)).unwrap()
}

#[test]
fn the_local_step_is_pyfurnaces_own() {
    // Measured from pyFuRNAce 1.2.1's ideal helix: the frame of one nucleotide to the next.
    let (r, t) = local_step();
    let want_t = [0.350_919_077_054_936_97, 0.205_860_990_508_869_72, -0.438_424_338_791_187_03];
    let want_r0 = [0.852_566_728_568_308_4, 0.521_016_542_565_466_8, 0.040_886_864_779_044_32];
    for i in 0..3 {
        assert!((t[i] - want_t[i]).abs() < 1e-12, "{t:?}");
        assert!((r[0][i] - want_r0[i]).abs() < 1e-12, "{:?}", r[0]);
    }
    assert!((ideal_step_oxu() - 0.598_112_737_616_305_2).abs() < 1e-12);
    // A proper rotation of 32.73 degrees.
    let tr = r[0][0] + r[1][1] + r[2][2];
    assert!((((tr - 1.0) / 2.0).acos().to_degrees() - STEP_ROTATION_DEG).abs() < 1e-9);
    assert!((crate::linalg::det(&r) - 1.0).abs() < 1e-12);
    // A step and its inverse cancel.
    let f = Frame { x: [1.0, -2.0, 0.5], a1: [0.0, 0.0, 1.0], a3: [1.0, 0.0, 0.0] };
    let g = step(&step(&f, false).frame(&f), true).frame(&step(&f, false).frame(&f));
    assert!(dist(g.x, f.x) < 1e-12 && dist(g.a1, f.a1) < 1e-12 && dist(g.a3, f.a3) < 1e-12);
}

#[test]
fn a_pair_added_takes_its_place_and_the_inside_moves_one_step_in() {
    let dir = scratch("pair_add");
    let (frames, db) = hairpin(8, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let mut d = EditableDesign::open(&dat).unwrap();
    let (steps0, rungs0) = (steps_of(&d), rungs_of(&d));
    // Clicked on the 5' strand: the new pair comes in after it, inside it.
    let o = d.edit(3, 1, None).unwrap();
    assert_eq!(
        (o.kind, o.applied, o.nt_after, o.length_before, o.length_after),
        ("pair", 1, Some(3), 8, Some(9))
    );
    assert_eq!(d.n_nt(), frames.len() + 2);
    assert_eq!(d.stem_pairs().len(), 9);
    // Every survivor keeps its order, and the two new ones are after 3 and before 3's partner.
    let kept: Vec<i64> = o.map.clone();
    assert!(kept.windows(2).all(|w| w[1] > w[0]));
    let new: Vec<usize> = (0..d.n_nt()).filter(|j| !kept.contains(&(*j as i64))).collect();
    assert_eq!(new, vec![4, d.n_nt() - 1 - 4]);
    // It takes the frames of the pair it displaced; the new bases copy the clicked pair.
    let f = d.frames();
    assert!(dist(f[4].x, frames[4].x) < 1e-12 && dist(f[4].a1, frames[4].a1) < 1e-12);
    assert_eq!((d.bases[4], d.bases[new[1]]), (d.bases[3], d.bases[new[1] + 1]));
    // No covalent step and no rung changes length: all ideal before and after.
    let (s, r) = (steps_of(&d), rungs_of(&d));
    let ideal = ideal_step_oxu();
    {
        let (a, b) = (&steps0, &s);
        let stem_steps = |v: &[f64]| v.iter().filter(|x| (**x - ideal).abs() < 1e-9).count();
        assert_eq!(
            stem_steps(b),
            stem_steps(a) + 2,
            "every stem step still ideal, two more of them"
        );
    }
    assert!(r.iter().chain(&rungs0).all(|x| (x - 1.2).abs() < 1e-9), "{r:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_pair_clicked_on_its_three_prime_strand_is_added_around_it() {
    let dir = scratch("pair_add3");
    let (frames, db) = hairpin(6, 5);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let mut d = EditableDesign::open(&dat).unwrap();
    let n = frames.len();
    let c = n - 1 - 2; // pairs with 2
    let o = d.edit(c, 1, Some("A")).unwrap();
    // The new nucleotides: after c, and before its partner 2: the new pair encloses (2, c).
    assert_eq!(o.map[2], 3);
    assert_eq!(o.nt_after, Some(c + 1));
    let p = partners(&d.structure);
    assert_eq!(p[2], Some(c + 2), "the new pair (2, c + 2) encloses the clicked one (3, c + 1)");
    assert_eq!((d.bases[c + 2], d.bases[2]), ('A', 'U'), "clicked strand gets A, its partner U");
    // It takes the clicked pair's frames, and the clicked pair moves one step in.
    let f = d.frames();
    assert!(dist(f[2].x, frames[2].x) < 1e-12 && dist(f[c + 2].x, frames[c].x) < 1e-12);
    assert!(rungs_of(&d).iter().all(|x| (x - 1.2).abs() < 1e-9));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn add_then_remove_gives_the_design_back() {
    let dir = scratch("round_trip");
    let (frames, db) = hairpin(7, 4);
    let dat = write_fixture(
        &dir,
        "hp",
        &frames,
        &db,
        "{'1': {'ind_fwd': [(8, 9)], 'ind_rev': [], 'E': -9.0, 'dE': 0.0}}",
    );
    let original = EditableDesign::open(&dat).unwrap();
    // Written unchanged, the files are the design's own (the .txt without its drawing).
    let w0 = dir.join("w0");
    original.write(&w0, "hp").unwrap();
    for f in ["hp.dat", "hp.top", "hp_forces.txt"] {
        assert_eq!(read(&w0, f), read(&dir, f), "{f} rewritten unchanged");
    }
    for c in [2usize, frames.len() - 1 - 2] {
        let mut d = original.clone();
        let o = d.edit(c, 1, None).unwrap();
        let back = usize::try_from(o.map[c]).unwrap() + 1;
        // The added pair is after the clicked one on its strand; remove it.
        let o2 = d.edit(back, -1, None).unwrap();
        assert_eq!(o2.applied, 1);
        let w = dir.join(format!("w{c}"));
        d.write(&w, "hp").unwrap();
        for f in ["hp.top", "hp.txt", "hp_forces.txt"] {
            assert_eq!(read(&w, f), read(&w0, f), "{f} after +1 then -1 at {c}");
        }
        let (a, b) = (original.frames(), d.frames());
        let off = a
            .iter()
            .zip(&b)
            .map(|(x, y)| dist(x.x, y.x).max(dist(x.a1, y.a1)).max(dist(x.a3, y.a3)))
            .fold(0.0, f64::max);
        assert!(off < 1e-12, "frames back to within {off}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn ranges_traps_and_locks_follow_the_edit() {
    let dir = scratch("reindex");
    let (frames, db) = hairpin(8, 4);
    let dat = write_fixture(
        &dir,
        "hp",
        &frames,
        &db,
        "{'7': {'ind_fwd': [(8, 11)], 'ind_rev': [], 'E': -9.0, 'dE': 0.0}}",
    );
    std::fs::write(
        dir.join("hp.locks.toml"),
        "# header\n[[lock]]\nsites = [13, 14]\ncontacts = [[13, 14]]\nreason = \"a pocket\"\n",
    )
    .unwrap();
    let mut d = EditableDesign::open(&dat).unwrap();
    // The loop's nucleotides are its kissing-loop half: fixed.
    assert!(matches!(d.describe(9).unwrap().kind, SiteKind::Fixed(_)));
    assert!(d.edit(9, 1, None).is_err());
    assert!(matches!(d.describe(13).unwrap().kind, SiteKind::Fixed(_)), "a locked site");
    d.edit(1, 2, None).unwrap();
    let w = dir.join("w");
    d.write(&w, "hp").unwrap();
    let txt = read(&w, "hp.txt");
    assert!(txt.contains("'ind_fwd': [(10, 13)]"), "{txt}");
    assert!(txt.contains("'E': -9.0, 'dE': 0.0"), "the table's numbers kept as written");
    let locks = read(&w, "hp.locks.toml");
    assert!(
        locks.starts_with("# header\n")
            && locks.contains("sites = [15, 16]")
            && locks.contains("[[15, 16]]"),
        "{locks}"
    );
    // Two traps each way for each of the ten pairs, every one on a pair of the structure.
    let traps = crate::io::read_mutual_traps(w.join("hp_forces.txt")).unwrap();
    let p = partners(&d.structure);
    assert_eq!(traps.len(), 10, "one entry per pair");
    assert!(traps.iter().all(|&(i, j)| p[i] == Some(j)));
    assert_eq!(
        read(&w, "hp_forces.txt").matches("type = mutual_trap").count(),
        20,
        "a trap each way"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_helix_keeps_its_last_pair_unless_it_sits_between_two_helices() {
    let dir = scratch("last_pair");
    // ( ( (...) (...) ) (...) ): the pair (1, 12) is one pair between helices on all four
    // sides, as a dovetail of one pair between two crossovers.
    let db = "(((...)(...))(...))";
    let n = db.len();
    let frames: Vec<Frame> = helix_from(start(), n);
    let dat = write_fixture(&dir, "dv", &frames, db, "{}");
    let d = EditableDesign::open(&dat).unwrap();
    let p = partners(&d.structure);
    assert_eq!(p[1], Some(12));
    let mut e = d.clone();
    let o = e.edit(1, -1, None).unwrap();
    assert_eq!((o.applied, e.n_nt()), (1, n - 2));
    // A hairpin's one pair has a loop on one side: refused.
    let mut e = d.clone();
    let err = e.edit(2, -1, None).unwrap_err();
    assert!(err.0.contains("last pair"), "{err}");
    // A hairpin loop's own nucleotides are its cap.
    assert!(matches!(d.describe(4).unwrap().kind, SiteKind::Fixed(_)));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A closing stem around two hairpins with a linker of three between them: `((` `(((....)))`
/// `...` `(((....)))` `))`. Every step ideal except, when `open`, the step after the second
/// hairpin, drawn long.
fn junction(open: bool) -> (Vec<Frame>, String) {
    let db = "(((((....)))...(((....))).))";
    let mut frames = helix_from(start(), db.len());
    if open {
        // The step 24 -> 25 is drawn 2 units long: shift everything after it.
        let shift = [2.0, 0.5, 0.0];
        for f in frames.iter_mut().skip(25) {
            f.x = [0, 1, 2].map(|i| f.x[i] + shift[i]);
        }
    }
    (frames, db.into())
}

#[test]
fn a_linker_nucleotide_moves_the_chain_up_to_the_loops_open_step() {
    let dir = scratch("linker_open");
    let (frames, db) = junction(true);
    let dat = write_fixture(&dir, "j", &frames, &db, "{}");
    let d0 = EditableDesign::open(&dat).unwrap();
    assert!(matches!(d0.describe(12).unwrap().kind, SiteKind::Unpaired { run: 3 }));
    let mut d = d0.clone();
    let o = d.edit(12, 1, Some("C")).unwrap();
    assert_eq!(o.drawn, vec!["chain"]);
    let f = d.frames();
    // Before it: unmoved; the new nucleotide one ideal step after 12; 13..=24 one step on.
    for i in 0..=12 {
        assert!(dist(f[i].x, frames[i].x) < 1e-12);
    }
    assert!((dist(f[13].x, f[12].x) - ideal_step_oxu()).abs() < 1e-12);
    assert_eq!(d.bases[13], 'C');
    // Past the open step nothing moved; the open step itself took up the change.
    for i in 25..frames.len() {
        assert!(dist(f[i + 1].x, frames[i].x) < 1e-12, "{i}");
    }
    let changed: Vec<usize> = (0..frames.len() - 1)
        .filter(|&i| i != 12)
        .filter(|&i| {
            let (a, b) = (o.map[i] as usize, o.map[i + 1] as usize);
            (dist(f[a].x, f[b].x) - dist(frames[i].x, frames[i + 1].x)).abs() > 1e-9
        })
        .collect();
    assert_eq!(changed, vec![24], "only the open step changed length");
    // And removing it again closes the chain back up.
    let o2 = d.edit(13, -1, None).unwrap();
    assert_eq!(o2.applied, 1);
    let back = d.frames();
    assert!(back.iter().zip(&frames).all(|(a, b)| dist(a.x, b.x) < 1e-12));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_linker_in_a_loop_with_no_open_step_is_redrawn_between_its_ends() {
    let dir = scratch("linker_run");
    let (frames, db) = junction(false);
    let dat = write_fixture(&dir, "j", &frames, &db, "{}");
    let mut d = EditableDesign::open(&dat).unwrap();
    // The linker is 12..=14, between the hairpins' pairs (2, 11) and (15, 24).
    assert!(matches!(d.describe(11).unwrap().kind, SiteKind::Pair { .. }));
    let o = d.edit(12, 1, None).unwrap();
    assert_eq!(o.drawn, vec!["run"]);
    let f = d.frames();
    // Everything outside the run 12..=15 (new numbering) where it was.
    for i in (0..12).chain(16..f.len()) {
        let old = if i < 12 { i } else { i - 1 };
        assert!(dist(f[i].x, frames[old].x) < 1e-12, "{i}");
    }
    // The run's four nucleotides and five steps: all ideal (the ends are close enough).
    for i in 11..16 {
        assert!((dist(f[i].x, f[i + 1].x) - ideal_step_oxu()).abs() < 1e-9, "step {i}");
    }
    // A linker keeps its last nucleotide.
    let mut e = EditableDesign::open(&dat).unwrap();
    e.edit(12, -2, None).unwrap();
    let err = e.edit(12, -1, None).unwrap_err();
    assert!(err.0.contains("last nucleotide"), "{err}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_repeated_edit_counts_every_step_and_stops_where_refused() {
    let dir = scratch("repeat");
    let (frames, db) = hairpin(4, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let mut d = EditableDesign::open(&dat).unwrap();
    let o = d.edit(1, 3, None).unwrap();
    assert_eq!((o.applied, d.stem_pairs().len(), o.length_after), (3, 7, Some(7)));
    let o = d.edit(1, -10, None).unwrap();
    assert_eq!(o.applied, 6, "down to one pair");
    assert!(o.stopped.as_deref().is_some_and(|s| s.contains("last pair")), "{:?}", o.stopped);
    assert_eq!(d.stem_pairs().len(), 1);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn an_imports_manifest_numbers_a_new_nucleotide_with_an_insertion_code() {
    let dir = scratch("manifest");
    let (frames, db) = junction(false);
    let dat = write_fixture(&dir, "j", &frames, &db, "{}");
    let origin: Vec<String> = (0..frames.len()).map(|i| format!("\"A:{} G\"", 101 + i)).collect();
    std::fs::write(
        dir.join("j.import.toml"),
        format!("origin = [{}]\n\n[summary]\nnucleotides = {}\nstrands = [{}]\n\n[[candidate]]\nrange = [11, 13]\nsequence = \"GAC\"\n", origin.join(", "), frames.len(), frames.len()),
    )
    .unwrap();
    std::fs::write(
        dir.join("j.loop_atoms.pdb"),
        "REMARK   1 test\nATOM      1  P     G A  13      87.584 -84.593 -63.727  1.00  0.00           P\nATOM      2  P     G A  20       1.000   2.000   3.000  1.00  0.00           P\n",
    )
    .unwrap();
    let mut d = EditableDesign::open(&dat).unwrap();
    d.edit(12, 1, Some("U")).unwrap();
    let w = dir.join("w");
    d.write(&w, "j").unwrap();
    let m: toml::Table = read(&w, "j.import.toml").parse().unwrap();
    let o = m["origin"].as_array().unwrap();
    assert_eq!(
        (o[12].as_str(), o[13].as_str(), o[14].as_str()),
        (Some("A:113 G"), Some("A:113A U"), Some("A:114 G"))
    );
    assert_eq!(m["summary"]["nucleotides"].as_integer(), Some(frames.len() as i64 + 1));
    assert_eq!(
        m["candidate"][0]["range"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_integer().unwrap())
            .collect::<Vec<_>>(),
        vec![11, 14]
    );
    // Atoms follow their nucleotides: index 12 (residue 13) stays, 19 (residue 20) is now 20.
    let atoms = read(&w, "j.loop_atoms.pdb");
    assert!(
        atoms.starts_with("REMARK") && atoms.contains("G A  13") && atoms.contains("G A  21"),
        "{atoms}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_repeated_add_on_the_3_prime_strand_stays_at_the_clicked_pair() {
    // Clicked on the 3' strand of the stem, whose partner comes before it: each step's new
    // partner lands before the clicked nucleotide, which moves up one, and the next step must
    // follow it. Two steps at once equal two single steps.
    let dir = scratch("repeat_3prime");
    let (frames, db) = hairpin(6, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let clicked = 12; // pairs with 1
    let mut once = EditableDesign::open(&dat).unwrap();
    let a = once.edit(clicked, 2, None).unwrap();
    let mut twice = EditableDesign::open(&dat).unwrap();
    let b1 = twice.edit(clicked, 1, None).unwrap();
    assert_eq!(b1.nt_after, Some(clicked + 1));
    let b2 = twice.edit(b1.nt_after.unwrap(), 1, None).unwrap();
    let composed: Vec<i64> =
        b1.map.iter().map(|&j| if j < 0 { -1 } else { b2.map[j as usize] }).collect();
    assert_eq!(a.map, composed);
    assert_eq!(a.nt_after, b2.nt_after);
    assert_eq!(once.sequence(), twice.sequence());
    assert!(once.frames().iter().zip(&twice.frames()).all(|(x, y)| dist(x.x, y.x) < 1e-12));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A locks file over the hairpin `hairpin(6, 4)`: its stem as a pyFuRNAce Stem cell (locked
/// only because its pairing was off), and, when `plain`, as an import's lock with no motif.
fn stem_lock(dir: &Path, name: &str, plain: bool) {
    let sites: Vec<String> = (0..6).chain(10..16).map(|i| i.to_string()).collect();
    let tag = if plain { String::new() } else { "motif = \"Stem\"\ncell = [3, 5]\n".into() };
    std::fs::write(
        dir.join(format!("{name}.locks.toml")),
        format!(
            "pyfurnace_version = \"1.2.1\"\n\n[[lock]]\nsites = [{}]\ncontacts = []\nreason = \"pyFuRNAce Stem cell (3, 5)\"\n{tag}",
            sites.join(", ")
        ),
    )
    .unwrap();
}

#[test]
fn a_stem_cell_locked_by_its_pairing_is_edited_and_released() {
    let dir = scratch("stem_lock");
    let (frames, db) = hairpin(6, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    stem_lock(&dir, "hp", false);
    let mut d = EditableDesign::open(&dat).unwrap();
    assert!(matches!(d.describe(2).unwrap().kind, SiteKind::Pair { .. }));
    let o = d.edit(2, 1, None).unwrap();
    assert!(
        o.released.as_deref().is_some_and(|l| l.contains("Stem cell (3, 5)")),
        "{:?}",
        o.released
    );
    let w = dir.join("w");
    d.write(&w, "hp").unwrap();
    assert!(!read(&w, "hp.locks.toml").contains("Stem cell"), "the released lock is not written");
    // A refused first step keeps the lock: removing past the last pair of a one-pair stem.
    let (frames1, db1) = hairpin(1, 4);
    let dir1 = scratch("stem_lock_refused");
    let dat1 = write_fixture(&dir1, "hp", &frames1, &db1, "{}");
    std::fs::write(
        dir1.join("hp.locks.toml"),
        "pyfurnace_version = \"1.2.1\"\n\n[[lock]]\nsites = [0, 5]\ncontacts = []\nreason = \"pyFuRNAce Stem cell (0, 1)\"\nmotif = \"Stem\"\n",
    )
    .unwrap();
    let mut e = EditableDesign::open(&dat1).unwrap();
    assert!(e.edit(0, -1, None).is_err());
    let w1 = dir1.join("w");
    e.write(&w1, "hp").unwrap();
    assert!(read(&w1, "hp.locks.toml").contains("Stem cell (0, 1)"));
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&dir1);
}

#[test]
fn an_import_lock_over_a_stem_stays_locked() {
    let dir = scratch("import_lock");
    let (frames, db) = hairpin(6, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    stem_lock(&dir, "hp", true);
    let mut d = EditableDesign::open(&dat).unwrap();
    assert!(matches!(d.describe(2).unwrap().kind, SiteKind::Fixed(_)));
    assert!(d.edit(2, 1, None).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// A lock over one hairpin's loop and the other hairpin's loop of `junction(false)`, which an
/// edit of the first hairpin's stem moves in part; with `shape` it carries its own geometry.
fn split_lock(dir: &Path, frames: &[Frame], shape: bool) {
    let sites = [5usize, 6, 7, 8, 18, 19, 20, 21];
    let mut s = format!(
        "pyfurnace_version = \"1.2.1\"\n\n[[lock]]\nsites = [{}]\ncontacts = [[6, 19]]\nreason = \"pyFuRNAce KissingDimer cell (0, 4)\"\nmotif = \"KissingDimer\"\n",
        sites.map(|i| i.to_string()).join(", ")
    );
    if shape {
        let pts: Vec<String> = sites
            .iter()
            .map(|&i| {
                let x = frames[i].x.map(|v| v * crate::units::OXU_TO_NM);
                format!("[{}, {}, {}]", x[0], x[1], x[2])
            })
            .collect();
        s.push_str(&format!("coords_nm = [{}]\n", pts.join(", ")));
    }
    std::fs::write(dir.join("j.locks.toml"), s).unwrap();
}

#[test]
fn a_lock_with_its_own_shape_may_be_moved_in_part_and_keeps_that_shape() {
    let (frames, db) = junction(false);
    for shape in [false, true] {
        let dir = scratch(&format!("split_lock_{shape}"));
        let dat = write_fixture(&dir, "j", &frames, &db, "{}");
        split_lock(&dir, &frames, shape);
        let mut d = EditableDesign::open(&dat).unwrap();
        // A pair of the first hairpin's stem: its loop moves, the other hairpin's does not.
        let r = d.edit(3, 1, None);
        if !shape {
            assert!(r.unwrap_err().0.contains("move part of"));
            continue;
        }
        r.unwrap();
        let w = dir.join("w");
        d.write(&w, "j").unwrap();
        // The shape is written as it was, on the renumbered sites.
        let t: toml::Table = read(&w, "j.locks.toml").parse().unwrap();
        let e = &t["lock"][0];
        let sites: Vec<i64> =
            e["sites"].as_array().unwrap().iter().map(|v| v.as_integer().unwrap()).collect();
        assert_eq!(sites, vec![6, 7, 8, 9, 20, 21, 22, 23]);
        let p0 = e["coords_nm"][0].as_array().unwrap()[0].as_float().unwrap();
        assert_eq!(p0, frames[5].x[0] * crate::units::OXU_TO_NM);
        // And the cage reads it: the loop's drawing moved, its declared shape did not.
        let conf = crate::io::read_configuration(w.join("j.dat")).unwrap();
        let (e, _) = crate::io::locks::read_beside(&w.join("j.dat"), &conf, None).unwrap();
        let cell = &e.unwrap().cells[0];
        let drawn = conf.com.row(6).map(|x| x * crate::units::OXU_TO_NM);
        assert_eq!(cell.coords_nm[0], frames[5].x.map(|v| v * crate::units::OXU_TO_NM));
        assert!(dist(cell.coords_nm[0], drawn) > 0.1, "the drawing moved");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// The helix axis point nearest a nucleotide, as the bulge rule reads it.
fn axis_point(f: &Frame) -> Vec3 {
    let a = mat_vec(&f.basis(), STEP_AXIS_POINT_OXU);
    [0, 1, 2].map(|i| f.x[i] + a[i])
}

#[test]
fn an_unpaired_nucleotide_in_a_stem_is_a_flipped_out_bulge_that_removes_cleanly() {
    let dir = scratch("bulge");
    let (frames, db) = hairpin(7, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let original = EditableDesign::open(&dat).unwrap();
    let w0 = dir.join("w0");
    original.write(&w0, "hp").unwrap();
    let n = original.n_nt();
    let mut d = original.clone();
    let o = d.edit_as(2, 1, None, true).unwrap();
    assert_eq!((o.kind, o.applied, d.n_nt()), ("nt", 1, n + 1));
    assert_eq!(o.nt_after, Some(3), "the result is the new nucleotide");
    assert_eq!(o.length_after, Some(1));
    assert!(matches!(d.describe(3).unwrap().kind, SiteKind::Unpaired { run: 1 }));
    let want: String = db[..3].chars().chain(std::iter::once('.')).chain(db[3..].chars()).collect();
    assert_eq!(d.structure.iter().collect::<String>(), want);
    // Every other nucleotide stays where it was, so every pair keeps its rung.
    let (a, b) = (original.frames(), d.frames());
    for (k, &m) in o.map.iter().enumerate() {
        let m = usize::try_from(m).unwrap();
        assert!(dist(a[k].x, b[m].x) < 1e-12 && dist(a[k].a1, b[m].a1) < 1e-12, "nt {k} moved");
    }
    assert_eq!(rungs_of(&d), rungs_of(&original));
    // Both of its steps ideal, and it sits further from the axis than its neighbours.
    let s = ideal_step_oxu();
    for (u, v) in [(2, 3), (3, 4)] {
        assert!((dist(b[u].x, b[v].x) - s).abs() < 1e-9, "step {u}-{v} {}", dist(b[u].x, b[v].x));
    }
    let axis = [0, 1, 2].map(|i| 0.5 * (axis_point(&b[2])[i] + axis_point(&b[4])[i]));
    let r = |i: usize| dist(b[i].x, axis);
    assert!(
        r(3) > r(2) + 0.3 && r(3) > r(4) + 0.3,
        "out of the helix: {} vs {}, {}",
        r(3),
        r(2),
        r(4)
    );
    assert!(dot(b[3].a1, sub(b[3].x, axis)) > 0.0, "its base faces out");
    // Removed again, the files are the design's own, byte for byte.
    let o2 = d.edit(3, -1, None).unwrap();
    assert_eq!(o2.applied, 1);
    let w = dir.join("w1");
    d.write(&w, "hp").unwrap();
    for f in ["hp.dat", "hp.top", "hp.txt", "hp_forces.txt"] {
        assert_eq!(read(&w, f), read(&w0, f), "{f} after a bulge in and out");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_bulge_grows_as_a_linker_and_shrinks_back_to_the_stem() {
    let dir = scratch("bulge_grow");
    let (frames, db) = hairpin(7, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let original = EditableDesign::open(&dat).unwrap();
    let w0 = dir.join("w0");
    original.write(&w0, "hp").unwrap();
    let mut d = original.clone();
    // Clicked on the 3' strand: the bulge goes after the clicked one there.
    let c = frames.len() - 1 - 2;
    let o = d.edit_as(c, 3, None, true).unwrap();
    assert_eq!((o.applied, o.length_after), (3, Some(3)));
    assert_eq!(&d.structure[c + 1..c + 4], &['.', '.', '.']);
    let s = ideal_step_oxu();
    for st in steps_of(&d) {
        assert!(st > 0.5 * s && st < 1.05 * s, "a step of {st}");
    }
    let at = o.nt_after.unwrap();
    let o2 = d.edit(at, -3, None).unwrap();
    assert_eq!(o2.applied, 3, "the last one goes as a bulge");
    let w = dir.join("w1");
    d.write(&w, "hp").unwrap();
    for f in ["hp.dat", "hp.top", "hp.txt", "hp_forces.txt"] {
        assert_eq!(read(&w, f), read(&w0, f), "{f} after a 3-nt bulge in and out");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_bulge_is_refused_at_a_fixed_motif_and_a_three_prime_end_takes_a_helical_step() {
    let dir = scratch("bulge_refused");
    let (frames, db) = hairpin(6, 4);
    let dat = write_fixture(&dir, "hp", &frames, &db, "{}");
    let d = EditableDesign::open(&dat).unwrap();
    // The stem's last pair before the hairpin loop: inserting would change the loop.
    let err = d.clone().edit_as(5, 1, None, true).unwrap_err();
    assert!(err.0.contains("fixed motif"), "{err}");
    // In the loop itself: the loop's own refusal.
    assert!(d.clone().edit_as(7, 1, None, true).is_err());
    // A removal asked for as unpaired on a pair says which unit removes what.
    let err = d.clone().edit_as(2, -1, None, true).unwrap_err();
    assert!(err.0.contains("-1 bp"), "{err}");
    // A one-nucleotide linker that is not a bulge still keeps its last nucleotide.
    let mut e = d.clone();
    let err = e.edit(6, -1, None).unwrap_err();
    assert!(!err.0.is_empty());
    // After the strand's 3' end: one helical step on, nothing else moves.
    let n = d.n_nt();
    let mut e = d.clone();
    let o = e.edit_as(n - 1, 1, None, true).unwrap();
    assert_eq!((e.n_nt(), o.nt_after), (n + 1, Some(n)));
    let f = e.frames();
    assert!((dist(f[n - 1].x, f[n].x) - ideal_step_oxu()).abs() < 1e-9);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The library's 5HTA: four kissing loops, each between two hairpins of one row.
fn five_hta() -> EditableDesign {
    let dat = Path::new(env!("CARGO_MANIFEST_DIR")).join("../library/designs/5HTA/5HTA.dat");
    EditableDesign::open(&dat).unwrap()
}

#[test]
fn a_kissing_loop_slides_one_pair_along_its_helix_and_back() {
    let mut d = five_hta();
    let (seq, structure, n) = (d.sequence(), d.structure.clone(), d.n_nt());
    // Nucleotide 137 opens loop 0_4's 5' half; its partner half is at 401.
    let s = d.loop_stems(137).unwrap();
    assert_eq!(d.loop_stems(401).unwrap(), LoopStems { here: s.there, there: s.here });
    let slid = d.slide_loop(137, true).unwrap();
    assert_eq!(d.n_nt(), n, "a pair added and a pair taken");
    let at = usize::try_from(slid.map[137]).unwrap();
    let after = d.loop_stems(at).unwrap();
    assert_eq!((after.here.pairs, after.there.pairs), (s.here.pairs + 1, s.there.pairs - 1));
    // The pair moved, bases and all: the sequence's make-up is the same.
    let count = |q: &str, b: char| q.chars().filter(|&c| c == b).count();
    for b in ['A', 'C', 'G', 'U'] {
        assert_eq!(count(&d.sequence(), b), count(&seq, b));
    }
    // And back: the design as it was.
    d.slide_loop(at, false).unwrap();
    assert_eq!((d.sequence(), d.structure.clone()), (seq, structure));
}

#[test]
fn a_loop_slides_no_closer_than_its_bound_and_only_a_loop_slides() {
    let mut d = five_hta();
    let mut at = 137;
    let mut slides = 0;
    let why = loop {
        match d.slide_loop(at, true) {
            Ok(s) => {
                at = usize::try_from(s.map[at]).unwrap();
                slides += 1;
            }
            Err(e) => break e.0,
        }
        assert!(slides < 40, "the bound holds");
    };
    assert!(why.contains("pairs from the crossover"), "{why}");
    assert_eq!(d.loop_stems(at).unwrap().there.pairs, SLIDE_MIN_STEM_PAIRS);
    // A stem pair is not a loop.
    assert!(d.loop_stems(0).is_err());
}

/// Two hairpins on one strand whose loops kiss: `ka` and `kb` stem pairs, loops of 8 with a
/// 6-nt half each, the pseudoknot table pairing the halves and the structure line writing
/// them as dots. Returns the `.dat` and the two halves.
fn kissing_hairpins(dir: &Path, ka: usize, kb: usize) -> (PathBuf, (usize, usize), (usize, usize)) {
    let (a, da) = hairpin(ka, 8);
    let (b, db) = hairpin(kb, 8);
    let beside = |f: &Frame| Frame { x: [f.x[0] + 4.0, f.x[1], f.x[2]], ..*f };
    let frames: Vec<Frame> = a.iter().copied().chain(b.iter().map(beside)).collect();
    let (ha, off) = ((ka + 1, ka + 6), 2 * ka + 8);
    let hb = (off + kb + 1, off + kb + 6);
    let pk = format!(
        "{{'1': {{'ind_fwd': [({}, {})], 'ind_rev': [({}, {})], 'E': -8.0, 'dE': 1.0}}}}",
        ha.0, ha.1, hb.0, hb.1
    );
    (write_fixture(dir, "kl", &frames, &format!("{da}{db}"), &pk), ha, hb)
}

/// A helix with a motif inside: 7 outer pairs, `.(.` and `.).` around one pair of its own,
/// 6 inner pairs and a loop of 5, drawn as a 16-pair hairpin.
fn motif_in_helix() -> (Vec<Frame>, String) {
    let (frames, _) = hairpin(16, 5);
    (frames, "(((((((.(.((((((.....)))))).).)))))))".to_string())
}

/// The bases read 5' to 3' along the two strand lines of a motif's helix, its closing pairs
/// left out: each line runs toward the motif on one flank and away from it on the other.
fn lines(d: &EditableDesign, m: &Motif) -> [String; 2] {
    let b: Vec<char> = d.sequence().chars().collect();
    let pair = |f: &Flank, t: usize| {
        if f.outside {
            (f.closing.0 - t, f.closing.1 + t)
        } else {
            (f.closing.0 + t, f.closing.1 - t)
        }
    };
    let toward = |f: &Flank| -> String {
        (1..f.pairs)
            .rev()
            .map(|t| pair(f, t))
            .map(|(l, h)| b[if f.outside { l } else { h }])
            .collect()
    };
    let away = |f: &Flank| -> String {
        (1..f.pairs).map(|t| pair(f, t)).map(|(l, h)| b[if f.outside { h } else { l }]).collect()
    };
    let [f, g] = &m.flanks;
    [format!("{}{}", toward(f), away(g)), format!("{}{}", toward(g), away(f))]
}

#[test]
fn a_kissing_loop_is_found_from_the_pseudoknot_table_when_the_structure_line_has_dots() {
    let dir = scratch("kl_dots");
    let (dat, ha, hb) = kissing_hairpins(&dir, 6, 5);
    let d = EditableDesign::open(&dat).unwrap();
    assert!(pseudoknot_partners(&d.structure).iter().all(Option::is_none), "no brackets");
    // Any nucleotide of the loop, in the half or beside it.
    for nt in [ha.0 - 1, ha.0, ha.1 + 1] {
        let m = d.motif(nt).unwrap();
        assert_eq!((m.kind, m.crossed), (MotifKind::KissingLoop, true));
        assert_eq!(m.nts, (ha.0 - 1..=ha.1 + 1).collect::<Vec<_>>());
        assert_eq!((m.flanks[0].closing, m.flanks[0].pairs, m.flanks[1].pairs), ((5, 14), 6, 5));
    }
    let m = d.motif(hb.1).unwrap();
    assert_eq!((m.flanks[0].pairs, m.flanks[1].pairs), (5, 6), "seen from the partner");
    assert_eq!(d.loop_stems(hb.0).unwrap().there, d.loop_stems(ha.0).unwrap().here);
}

#[test]
fn a_kissing_loop_slide_keeps_each_base_on_its_strand_line_and_slides_back_to_the_same_files() {
    let dir = scratch("kl_slide");
    let (dat, ha, _) = kissing_hairpins(&dir, 6, 5);
    let original = EditableDesign::open(&dat).unwrap();
    let w0 = dir.join("w0");
    original.write(&w0, "kl").unwrap();
    let mut d = original.clone();
    let m0 = d.motif(ha.0).unwrap();
    let s = d.slide_loop(ha.0, true).unwrap();
    assert_eq!(d.n_nt(), original.n_nt(), "a pair added and a pair taken");
    let at = usize::try_from(s.map[ha.0]).unwrap();
    let m1 = d.motif(at).unwrap();
    assert_eq!((m1.flanks[0].pairs, m1.flanks[1].pairs), (7, 4));
    assert_eq!(lines(&d, &m1), lines(&original, &m0), "every base on its line, in order");
    // The pair next to the partner's closing pair now sits next to this loop's, crossed:
    // its 3'-strand base on this stem's 5' strand.
    let (x, y) = (
        m0.flanks[1].next.unwrap(),
        partners(&original.structure)[m0.flanks[1].next.unwrap()].unwrap(),
    );
    let new = m1.flanks[0].next.unwrap();
    let q = partners(&d.structure)[new].unwrap();
    let (ob, nb) = (original.bases.clone(), d.bases.clone());
    assert_eq!((nb[new], nb[q]), (ob[y], ob[x]));
    // And back: every file as the design wrote it.
    d.slide_loop(at, false).unwrap();
    let w = dir.join("w");
    d.write(&w, "kl").unwrap();
    for f in ["kl.dat", "kl.top", "kl.txt", "kl_forces.txt"] {
        assert_eq!(read(&w, f), read(&w0, f), "{f} after a slide and its reverse");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_locked_motif_inside_a_helix_slides_either_way_and_back_to_the_same_files() {
    let dir = scratch("motif_slide");
    let (frames, db) = motif_in_helix();
    let dat = write_fixture(&dir, "mh", &frames, &db, "{}");
    std::fs::write(
        dir.join("mh.locks.toml"),
        "# header\n[[lock]]\nsites = [7, 8, 9, 27, 28, 29]\nreason = \"a motif\"\n",
    )
    .unwrap();
    let original = EditableDesign::open(&dat).unwrap();
    // Any nucleotide of the lock, paired or not, is the one motif, with its pair inside.
    for nt in [7, 8, 28, 29] {
        let m = original.motif(nt).unwrap();
        assert_eq!((m.kind, m.crossed), (MotifKind::Internal, false));
        assert_eq!(m.nts, vec![7, 8, 9, 27, 28, 29]);
        let f = &m.flanks;
        assert_eq!((f[0].closing, f[0].pairs, f[1].closing, f[1].pairs), ((6, 30), 7, (10, 26), 6));
    }
    let w0 = dir.join("w0");
    original.write(&w0, "mh").unwrap();
    for grow_outer in [true, false] {
        let mut d = original.clone();
        let m0 = d.motif(8).unwrap();
        let s = d.slide_loop(8, grow_outer).unwrap();
        let at = usize::try_from(s.map[8]).unwrap();
        let m1 = d.motif(at).unwrap();
        let want = if grow_outer { (8, 5) } else { (6, 7) };
        assert_eq!((m1.flanks[0].pairs, m1.flanks[1].pairs), want);
        assert_eq!(m1.nts.len(), 6, "the lock moved whole");
        assert_eq!(lines(&d, &m1), lines(&original, &m0), "every base on its line, in order");
        d.slide_loop(at, !grow_outer).unwrap();
        let w = dir.join(format!("w_{grow_outer}"));
        d.write(&w, "mh").unwrap();
        for f in ["mh.dat", "mh.top", "mh.txt", "mh_forces.txt", "mh.locks.toml"] {
            assert_eq!(read(&w, f), read(&w0, f), "{f}: outer grown {grow_outer}, and back");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_slide_stops_at_its_bound_and_is_refused_at_a_cap_a_junction_a_pair_and_a_strand_end() {
    let dir = scratch("slide_refused");
    // The bound: the inner helix keeps SLIDE_MIN_STEM_PAIRS, and a refused slide changes nothing.
    let (frames, db) = motif_in_helix();
    let mut d = EditableDesign::open(&write_fixture(&dir, "mh", &frames, &db, "{}")).unwrap();
    let mut at = 9;
    let why = loop {
        match d.slide_loop(at, true) {
            Ok(s) => at = usize::try_from(s.map[at]).unwrap(),
            Err(e) => break e.0,
        }
    };
    assert!(why.contains("the inner helix has 2 pair(s)"), "{why}");
    assert_eq!(d.motif(at).unwrap().flanks[1].pairs, SLIDE_MIN_STEM_PAIRS);
    let kept = (d.sequence(), d.structure.clone(), d.frames());
    assert!(d.slide_loop(at, true).is_err());
    assert_eq!((d.sequence(), d.structure.clone(), d.frames()), kept);
    let refused = |db: &str, nt: usize| {
        let frames = helix_from(start(), db.chars().filter(|&c| c != '&').count());
        let e = EditableDesign::open(&write_fixture(&dir, "r", &frames, db, "{}")).unwrap();
        e.motif(nt).unwrap_err().0
    };
    assert!(refused("((((....))))", 5).starts_with("a cap"));
    assert!(refused("(((((....)))...(((....))).))", 13).starts_with("a junction of 3 helices"));
    assert!(refused("((((....))))", 1).starts_with("a helix pair"));
    assert!(refused("((((..&..((((....))))..))))", 5).starts_with("a strand end"));
    assert!(refused("((((....))))..", 12).starts_with("the exterior loop"));
    let _ = std::fs::remove_dir_all(&dir);
}
