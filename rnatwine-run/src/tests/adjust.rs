use super::*;

/// A drawn duplex-like trace: two antiparallel strands of `n` on a helix, 0.28 nm rise.
fn duplex(n: usize) -> Vec<Vec3> {
    let mut v = Vec::new();
    for s in 0..2 {
        for k in 0..n {
            let i = if s == 0 { k } else { n - 1 - k };
            let a = 0.575 * i as f64 + if s == 0 { 0.0 } else { 2.6 };
            v.push([0.9 * a.cos(), 0.9 * a.sin(), 0.28 * i as f64]);
        }
    }
    v
}

fn rot(t: f64) -> [[f64; 3]; 3] {
    let (s, c) = t.sin_cos();
    // About z, then a tilt about x, so the fit is not a planar one.
    let rz = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let (s2, c2) = (0.4f64).sin_cos();
    let rx = [[1.0, 0.0, 0.0], [0.0, c2, -s2], [0.0, s2, c2]];
    rnatwine_core::linalg::matmul(&rx, &rz)
}

fn moved(p: &[Vec3], r: &[[f64; 3]; 3], t: Vec3) -> Vec<Vec3> {
    p.iter().map(|&x| add(rnatwine_core::linalg::mat_vec(r, x), t)).collect()
}

#[test]
fn kept_nucleotides_stay_where_they_are_and_new_ones_follow_their_neighbours() {
    // The edited drawing has 24 nucleotides; the design before it had 22, missing new
    // indices 5 and 18. "Now" is the old design moved rigidly away from the drawing.
    let drawn = duplex(12);
    let (r, t) = (rot(0.7), [3.0, -1.0, 2.5]);
    let now_new = moved(&drawn, &r, t);
    let map: Vec<i64> = (0..24).filter(|&j| j != 5 && j != 18).map(|j| j as i64).collect();
    let current =
        Positions::from_rows(&map.iter().map(|&j| now_new[j as usize]).collect::<Vec<_>>());
    let out = carry_positions(&current, &map, &Positions::from_rows(&drawn)).unwrap();
    assert_eq!(out.len(), 24);
    for (i, &j) in map.iter().enumerate() {
        assert_eq!(out.row(j as usize), current.row(i), "kept nucleotide {i} moved");
    }
    // A rigid move of every kept neighbour places the new ones exactly.
    for j in [5, 18] {
        let d = dist2(out.row(j), now_new[j]).sqrt();
        assert!(d < 1e-9, "new nucleotide {j} is {d} nm from its place");
    }
}

#[test]
fn a_removal_keeps_every_survivor_in_place() {
    let drawn = duplex(10);
    let current = Positions::from_rows(&moved(&drawn, &rot(-0.3), [1.0, 1.0, 1.0]));
    // Nucleotides 4 and 15 (a pair) are removed; everything after them moves down.
    let mut map = Vec::new();
    let mut j = 0i64;
    for i in 0..20 {
        if i == 4 || i == 15 {
            map.push(-1);
        } else {
            map.push(j);
            j += 1;
        }
    }
    let smaller = Positions::from_rows(&(0..18).map(|k| drawn[k]).collect::<Vec<_>>());
    let out = carry_positions(&current, &map, &smaller).unwrap();
    assert_eq!(out.len(), 18);
    assert_eq!(out.row(4), current.row(5));
    assert_eq!(out.row(17), current.row(19));
}

#[test]
fn an_index_map_that_does_not_describe_the_design_is_refused() {
    let drawn = Positions::from_rows(&duplex(4));
    let cur = Positions::from_rows(&duplex(4));
    let short: Vec<i64> = (0..7).collect();
    assert!(carry_positions(&cur, &short, &drawn).unwrap_err().to_string().contains("covers 7"));
    let mut twice: Vec<i64> = (0..8).collect();
    twice[3] = 2;
    assert!(carry_positions(&cur, &twice, &drawn)
        .unwrap_err()
        .to_string()
        .contains("two nucleotides"));
    let mut past: Vec<i64> = (0..8).collect();
    past[7] = 8;
    assert!(carry_positions(&cur, &past, &drawn).unwrap_err().to_string().contains("past"));
    assert!(carry_positions(&cur, &[-1; 8], &drawn).unwrap_err().to_string().contains("keeps no"));
}

#[test]
fn scene_motion_recovers_a_rigid_move_and_needs_three_pairs() {
    let a: Vec<[f32; 3]> =
        duplex(6).iter().map(|p| [p[0] as f32, p[1] as f32, p[2] as f32]).collect();
    let r = rot(1.2);
    let b: Vec<[f32; 3]> = moved(&duplex(6), &r, [0.5, 2.0, -1.0])
        .iter()
        .map(|p| [p[0] as f32, p[1] as f32, p[2] as f32])
        .collect();
    let (rr, t) = scene_motion(&a, &b, (0..12).map(|i| (i, i))).unwrap();
    for i in 0..3 {
        for j in 0..3 {
            assert!((f64::from(rr[i][j]) - r[i][j]).abs() < 1e-4);
        }
    }
    assert!((t[1] - 2.0).abs() < 1e-3);
    assert!(scene_motion(&a, &b, [(0, 0), (1, 1)]).is_none());
    // Pairs out of range are skipped, not trusted.
    assert!(scene_motion(&a, &b, [(0, 0), (1, 1), (99, 2)]).is_none());
}

/// A reply as the worker writes it for a stem +1 (fields from a real 6HB-C edit).
const EDIT_REPLY: &str = r#"{"ok": true, "row": 3, "col": 3, "kind": "pair", "motif": "Stem",
  "applied": 3, "stopped": null, "map": [0, 1, 2, 5], "nt_after": 407, "length_before": 11,
  "length_after": 14, "helix": {"from": [3, 2], "to": [3, 6], "pairs": 30}, "n_nt": 726,
  "undo_depth": 1}"#;

#[test]
fn the_worker_s_replies_read_as_edits_and_cells() {
    let e: Edited = serde_json::from_str(EDIT_REPLY).unwrap();
    assert_eq!((e.applied, e.n_nt, e.map.len(), e.nt_after), (3, 726, 4, Some(407)));
    assert_eq!(e.line(), "Stem (3,3) 11 -> 14 bp; helix 30 bp between (3,2) and (3,6)");
    let stopped = Edited { stopped: Some("the Stem's last pair cannot be removed".into()), ..e };
    assert!(stopped
        .line()
        .ends_with("stopped after 3 step(s): the Stem's last pair cannot be removed"));
    let c: Cell = serde_json::from_str(
        r#"{"ok": true, "nt": 418, "row": 3, "col": 4, "motif": "KissingDimer", "strand": 0,
            "offset": 2, "base": "G", "kind": null, "why": "a KissingDimer is a fixed motif"}"#,
    )
    .unwrap();
    assert!(!c.editable());
    assert_eq!(c.label(), "KissingDimer (3,4)");
    let l: Cell = serde_json::from_str(
        r#"{"ok": true, "nt": 154, "row": 0, "col": 4, "motif": "Motif", "strand": 0,
            "offset": 0, "base": "U", "kind": "nt", "why": "", "length": 1}"#,
    )
    .unwrap();
    assert_eq!((l.label(), l.unit()), ("Motif (0,4), 1 nt".to_string(), "nt"));
}

#[test]
fn the_script_shipped_is_the_edit_worker() {
    for needle in ["def serve():", "def apply(", "def keys(origami):", "\"undo_depth\""] {
        assert!(EDIT_SCRIPT.contains(needle), "{needle}");
    }
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-adjust-test-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn design_in(dir: &Path, name: &str) -> DesignFiles {
    for ext in ["dat", "txt"] {
        std::fs::write(dir.join(format!("{name}.{ext}")), "").unwrap();
    }
    DesignFiles::discover(&dir.join(format!("{name}.dat"))).unwrap()
}

#[test]
fn working_copy_saves_and_json_live_where_the_docs_say() {
    let root = scratch("paths");
    let folder = root.join("tile");
    std::fs::create_dir_all(&folder).unwrap();
    let f = design_in(&folder, "tile");
    // The working copy is scratch in the cache folder, never beside the design, and a design
    // of the same name in another folder gets its own.
    let cache = root.join("cache");
    let w = work_dir(&cache, &f);
    assert!(w.starts_with(cache.join(WORK_DIR)) && w.ends_with("tile"), "{}", w.display());
    assert!(!w.starts_with(&folder), "{}", w.display());
    let other = root.join("elsewhere").join("tile");
    std::fs::create_dir_all(&other).unwrap();
    assert_ne!(work_dir(&cache, &design_in(&other, "tile")), w);
    assert_eq!(work_dir(&cache, &f), w, "the same design, the same working copy");
    assert!(design_json(&f).unwrap_err().to_string().contains("no pyFuRNAce .json"));
    std::fs::write(folder.join("tile.json"), "{}").unwrap();
    assert_eq!(design_json(&f).unwrap(), folder.join("tile.json"));
    assert_eq!(save_dir(&f, "tile_adj1"), root.join("tile_adj1"));
    assert_eq!(next_save_name(&f), "tile_adj1");
    std::fs::create_dir_all(root.join("tile_adj1")).unwrap();
    assert_eq!(next_save_name(&f), "tile_adj2");
    // The working copy carries the saved loop roles file.
    std::fs::write(crate::session::roles_path(&f), "[loops]\n").unwrap();
    // The worker writes the working copy there when a design opens.
    std::fs::create_dir_all(&w).unwrap();
    design_in(&w, "tile");
    let wf = working_files(&f, &w).unwrap();
    assert_eq!(wf.name, "tile");
    assert!(w.join("tile.loops.toml").is_file());
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn a_working_copy_keeps_every_loop_s_role_in_force_when_editing_began() {
    use rnatwine_core::model::loop_roles::{Role, Source};
    let fx = rnatwine_fixture::labelled("adjust-pin", "closed");
    let origin = DesignFiles::discover(&fx.dat).unwrap();
    let before = crate::session::loop_roles(&origin).unwrap();
    assert!(
        before.iter().all(|l| l.role == Role::Close && l.source == Source::Default),
        "{before:?}"
    );
    let d = scratch("pin");
    let _ = Editor::open_native(&origin, &d, "fixture").unwrap();
    let wf = working_files(&origin, &d).unwrap();
    // Saved beside the working copy, so a length edit that moves a loop's halves apart in the
    // drawing cannot turn the default rule's close into no role at all.
    let after = crate::session::loop_roles(&wf).unwrap();
    assert_eq!(after.len(), before.len());
    for l in &after {
        assert_eq!((l.role, l.source), (Role::Close, Source::Saved), "{l:?}");
    }
    // A role given in the tab goes on top of the pinned ones.
    let key = fx.first_key().to_string();
    pin_roles(&wf, &after, Some((key.as_str(), Role::Open))).unwrap();
    for l in crate::session::loop_roles(&wf).unwrap() {
        let want = if l.key == key { Role::Open } else { Role::Close };
        assert_eq!((l.role, l.source), (want, Source::Saved), "{l:?}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_python_without_pyfurnace_is_reported_not_trusted() {
    assert!(pyfurnace_version(Path::new("/nonexistent/python3")).is_err());
    // A configured path that does not exist is not a candidate at all.
    let c = python_candidates(Some(Path::new("/nonexistent/python3")));
    assert!(!c.iter().any(|p| p == Path::new("/nonexistent/python3")));
    let f = Found { python: "/x/python".into(), version: "0.1".into() };
    assert!(f.line().contains("untested"));
    assert!(!version_supported("0.1"));
}

/// A stand-in "python" answering the worker protocol: `hello`, `quit`, and a refusal for
/// anything else. It checks the process plumbing, not pyFuRNAce.
#[cfg(unix)]
#[test]
fn the_worker_protocol_starts_answers_refuses_and_stops() {
    use std::os::unix::fs::PermissionsExt;
    let d = scratch("proto");
    let fake = d.join("fake-python");
    std::fs::write(
        &fake,
        "#!/bin/sh\nwhile read l; do case \"$l\" in\n  *hello*) echo '{\"ok\": true, \"pyfurnace\": \"9.9\"}';;\n  *quit*) echo '{\"ok\": true}'; exit 0;;\n  *) echo '{\"ok\": false, \"error\": \"cell (3,4): a KissingDimer is a fixed motif\"}';;\nesac; done\n",
    )
    .unwrap();
    std::fs::set_permissions(&fake, std::fs::Permissions::from_mode(0o755)).unwrap();
    let mut w = Worker::start(&fake).unwrap();
    assert_eq!(w.pyfurnace, "9.9");
    let e = w.edit(418, 1, None).unwrap_err().to_string();
    assert!(e.contains("fixed motif"), "{e}");
    let dir = w.log_path().parent().unwrap().to_path_buf();
    assert!(dir.is_dir());
    drop(w);
    assert!(!dir.exists(), "the worker's folder outlived it");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn repeated_clicks_merge_and_opposite_ones_cancel() {
    let mut q = Vec::new();
    for _ in 0..3 {
        queue_click(&mut q, 407, 1, None, false);
    }
    assert_eq!(q, vec![(407, 3, None, false)]);
    // Other bases or another nucleotide are a new entry; the order is kept.
    queue_click(&mut q, 407, 1, Some("AU".into()), false);
    queue_click(&mut q, 12, -1, None, false);
    assert_eq!(q.len(), 3);
    // +1 then -1 on the last entry leaves nothing to do, and it goes.
    queue_click(&mut q, 12, 1, None, false);
    assert_eq!(q, vec![(407, 3, None, false), (407, 1, Some("AU".into()), false)]);
    // A bulge click on the same nucleotide is its own entry, and merges with the next one.
    queue_click(&mut q, 407, 1, Some("AU".into()), true);
    queue_click(&mut q, 407, 1, Some("AU".into()), true);
    assert_eq!(q.last(), Some(&(407, 2, Some("AU".into()), true)));
}

#[test]
fn waiting_edits_follow_the_edit_s_renumbering_or_are_dropped() {
    // The edit removed nucleotide 2 and inserted one before old 5.
    let map = vec![0, 1, -1, 2, 3, 5, 6];
    let (kept, dropped) = renumber_queue(
        vec![(1, 1, None, false), (2, -1, None, false), (6, 2, Some("G".into()), false)],
        &map,
    );
    assert_eq!(kept, vec![(1, 1, None, false), (6, 2, Some("G".into()), false)]);
    assert_eq!(dropped, vec![2]);
    // A nucleotide past the map is not trusted.
    assert_eq!(renumber_queue(vec![(9, 1, None, false)], &map).1, vec![9]);
}

#[test]
fn each_copy_of_an_assembly_is_carried_with_its_own_pose() {
    // Two copies of the 24-nt duplex, each moved rigidly its own way; the edit inserted new
    // indices 5 and 18 in each.
    let drawn = duplex(12);
    let map: Vec<i64> = (0..24).filter(|&j| j != 5 && j != 18).map(|j| j as i64).collect();
    let poses = [(rot(0.7), [3.0, -1.0, 2.5]), (rot(-1.9), [-20.0, 4.0, 0.5])];
    let mut rows = Vec::new();
    for (r, t) in &poses {
        let placed = moved(&drawn, r, *t);
        rows.extend(map.iter().map(|&j| placed[j as usize]));
    }
    let current = Positions::from_rows(&rows);
    let out = carry_copies(&current, &map, &Positions::from_rows(&drawn), 2).unwrap();
    assert_eq!(out.len(), 48);
    for (k, (r, t)) in poses.iter().enumerate() {
        let placed = moved(&drawn, r, *t);
        for j in [5, 18] {
            let d = dist2(out.row(24 * k + j), placed[j]).sqrt();
            assert!(d < 1e-9, "copy {k}: new nucleotide {j} is {d} nm from its place");
        }
    }
    // The wrong number of rows for the copies is refused, not guessed at.
    assert!(carry_copies(&current, &map, &Positions::from_rows(&drawn), 3).is_err());
}

#[test]
fn a_copy_s_index_map_lifts_to_every_copy() {
    // One copy of 4 lost its index 1 and gained one at the end (new length 4).
    let map = vec![0, -1, 1, 2];
    assert_eq!(lift_map(&map, 4, 1), map);
    assert_eq!(lift_map(&map, 4, 2), vec![0, -1, 1, 2, 4, -1, 5, 6]);
}

#[test]
fn a_junction_state_follows_an_edit_or_is_dropped_when_a_step_breaks() {
    use rnatwine_core::model::junction_state::JunctionPivot;
    let p = vec![JunctionPivot { steps: [2, 5, 9, 12], turn: -1 }];
    // One nucleotide inserted at new index 7 (old 7 onward move up one).
    let map: Vec<i64> = (0..16).map(|i| if i < 7 { i } else { i + 1 }).collect();
    assert_eq!(
        renumber_pivots(&p, &map),
        Some(vec![JunctionPivot { steps: [2, 5, 10, 13], turn: -1 }])
    );
    // An insert between the two nucleotides of a step breaks it.
    let split: Vec<i64> = (0..16).map(|i| if i < 6 { i } else { i + 1 }).collect();
    assert_eq!(renumber_pivots(&p, &split), None);
    // So does removing one of them.
    let mut gone: Vec<i64> = (0..16).collect();
    gone[12] = -1;
    assert_eq!(renumber_pivots(&p, &gone), None);
    // No pivots (the drawn state) stay none.
    assert_eq!(renumber_pivots(&[], &map), Some(Vec::new()));
}

#[test]
fn two_replays_of_one_design_in_one_process_never_share_a_folder() {
    // Parallel replays (tests on one design, two app sessions) each take their own folder, so
    // neither reads the other's result nor removes the folder under it.
    let dirs: Vec<std::path::PathBuf> = std::thread::scope(|s| {
        let h: Vec<_> = (0..8).map(|_| s.spawn(|| replay_dir("6HBC_prog"))).collect();
        h.into_iter().map(|t| t.join().expect("joins")).collect()
    });
    let distinct: std::collections::BTreeSet<_> = dirs.iter().collect();
    assert_eq!(distinct.len(), dirs.len(), "{dirs:?}");
    assert!(dirs.iter().all(|d| d.to_string_lossy().ends_with("-6HBC_prog")));
}

#[test]
fn a_json_opens_as_its_fresh_export_and_is_otherwise_converted_beside_it() {
    let d = scratch("json");
    let json = d.join("tri.json");
    std::fs::write(&json, "{}").unwrap();
    assert_eq!(json_design_dir(&json), d.join("tri"));
    // Nothing exported yet: it is to be converted.
    assert_eq!(json_export(&json), None);
    // An earlier conversion in its folder, written after it, opens as it is.
    let conv = json_design_dir(&json);
    std::fs::create_dir_all(&conv).unwrap();
    design_in(&conv, "tri");
    assert_eq!(json_export(&json), Some(conv.join("tri.dat")));
    // pyFuRNAce's own export beside it comes first; the .dat alone is not a design.
    std::fs::write(d.join("tri.dat"), "").unwrap();
    assert_eq!(json_export(&json), Some(conv.join("tri.dat")));
    design_in(&d, "tri");
    assert_eq!(json_export(&json), Some(d.join("tri.dat")));
    // Saved again in pyFuRNAce after both: neither export is the design any more.
    let later = std::time::SystemTime::now() + std::time::Duration::from_secs(5);
    std::fs::File::options().write(true).open(&json).unwrap().set_modified(later).unwrap();
    assert_eq!(json_export(&json), None);
    let _ = std::fs::remove_dir_all(&d);
}

/// The conversion through a real pyFuRNAce, when [`PYTHON_ENV`] names one: the library's
/// 5HTA `.json` written as a design of its 544 nucleotides.
#[test]
fn a_json_converts_through_pyfurnace_when_one_is_named() {
    let Some(python) = std::env::var_os(PYTHON_ENV).map(PathBuf::from) else {
        eprintln!("{PYTHON_ENV} not set: the conversion is not tried");
        return;
    };
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("../library/designs/5HTA/5HTA.json");
    let d = scratch("json-convert");
    let json = d.join("5HTA.json");
    std::fs::copy(&lib, &json).unwrap();
    let dat = convert_json(&python, &json).unwrap();
    assert_eq!(dat, d.join("5HTA").join("5HTA.dat"));
    let f = DesignFiles::discover(&dat).unwrap();
    assert_eq!(f.sequence().len(), 544);
    assert_eq!(json_export(&json), Some(dat));
    let _ = std::fs::remove_dir_all(&d);
}

/// A slid loop saved with a pyFuRNAce named in [`PYTHON_ENV`]: the edits log replays through
/// it, so the saved design has its `.json`, of the same sequence.
#[test]
fn a_slid_loop_saves_and_replays_through_pyfurnace_when_one_is_named() {
    let Some(python) = std::env::var_os(PYTHON_ENV).map(PathBuf::from) else {
        eprintln!("{PYTHON_ENV} not set: the replay is not tried");
        return;
    };
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("../library/designs/5HTA");
    let d = scratch("slide-replay");
    for f in std::fs::read_dir(&lib).unwrap().flatten().filter(|f| f.path().is_file()) {
        std::fs::copy(f.path(), d.join(f.file_name())).unwrap();
    }
    let files = DesignFiles::discover(&d.join("5HTA.dat")).unwrap();
    let work = d.join("work");
    std::fs::create_dir_all(&work).unwrap();
    let (mut e, _) = Editor::open_native(&files, &work, "5HTA").unwrap();
    assert_eq!(e.describe(137).unwrap().slide.map(|s| s.flanks[0].1 > 0), Some(true));
    let slid = e.slide(137, true).unwrap();
    assert!(slid.line().contains("slid 1 bp"), "{}", slid.line());
    let out = d.join("saved");
    let (n, note) = e.save(&out, "5HTA_slid", Some(&python)).unwrap();
    assert_eq!(n, 544);
    assert!(note.as_deref().is_some_and(|t| t.contains("written by pyFuRNAce")), "{note:?}");
    let saved = DesignFiles::discover(&out.join("5HTA_slid.dat")).unwrap();
    assert!(out.join("5HTA_slid.json").is_file());
    assert_eq!(saved.sequence().len(), 544);
    let _ = std::fs::remove_dir_all(&d);
}

/// A motif inside a helix is offered its slide with both helices named; the slide is one edit
/// to undo. A helix pair is offered none, and a cap says why it has none.
#[test]
fn a_motif_is_offered_its_slide_which_is_one_edit_to_undo() {
    let fx = rnatwine_fixture::labelled("adjust-slide", "closed");
    let d = scratch("slide");
    let (mut e, n) =
        Editor::open_native(&DesignFiles::discover(&fx.dat).unwrap(), &d, "fixture").unwrap();
    let (nt, turn) = (fx.first_range().0, fx.first_range().1 + 9);
    let s = e.describe(nt).unwrap().slide.expect("a slide");
    assert!(!s.kissing);
    let named = |k: &str, p: usize| (k.to_string(), p);
    assert_eq!(s.flanks, [named("the outer helix", 8), named("the inner helix", 8)]);
    assert_eq!(s.blocked, [None, None]);
    let pair = e.describe(0).unwrap();
    assert!(pair.slide.is_none() && pair.no_slide.is_none());
    let cap = e.describe(turn).unwrap();
    assert!(cap.no_slide.as_deref().is_some_and(|w| w.starts_with("a cap")), "{cap:?}");
    let ed = e.slide(nt, true).unwrap();
    assert_eq!(ed.n_nt, n);
    assert_eq!(
        ed.line(),
        "the outer helix 8 -> 9 bp; the inner helix 8 -> 7 bp: the motif slid 1 bp"
    );
    let after = e.describe(ed.nt_after.unwrap()).unwrap().slide.unwrap();
    assert_eq!((after.flanks[0].1, after.flanks[1].1), (9, 7));
    assert_eq!(e.undo().unwrap(), (n, 0));
    assert_eq!(e.describe(nt).unwrap().slide.unwrap().flanks[0].1, 8);
    let _ = std::fs::remove_dir_all(&d);
}
