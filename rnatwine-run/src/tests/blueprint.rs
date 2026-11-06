use super::*;

fn scratch(tag: &str) -> PathBuf {
    let d =
        std::env::temp_dir().join(format!("rnatwine-blueprint-test-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Two hairpins, 6-bp stems and 9-nt loops, with one 180KL between them.
const SEQ: &str = "GGAGAAUCGCAGCCGUUCUCCAAAACAGUCAAAGGCUGCAUGACUG";
const DB: &str = "((((((..[[[[[[.))))))....((((((..]]]]]].))))))";

fn design(dir: &Path, manifest: Option<&str>) -> PathBuf {
    let dat = dir.join("hp.dat");
    std::fs::write(&dat, "t = 0\n").unwrap();
    std::fs::write(
        dir.join("hp.txt"),
        format!(">hp\nSequence:\n{SEQ}\nStructure:\n{DB}\nPseudoknots info:\n{{}}\n"),
    )
    .unwrap();
    if let Some(m) = manifest {
        std::fs::write(dir.join("hp.import.toml"), m).unwrap();
    }
    dat
}

const MANIFEST: &str = "[[loop]]\nkey = \"1\"\nfwd = [8, 13]\nrev = [33, 38]\nclass = \"180KL\"\n";

#[test]
fn the_request_carries_the_sequence_structure_and_each_loop_with_its_class() {
    let dir = scratch("request");
    let dat = design(&dir, Some(MANIFEST));
    let r = request(&dat).unwrap();
    assert_eq!((r.sequence.as_str(), r.structure.as_str()), (SEQ, DB));
    assert_eq!(r.loops, vec![LoopSpec { class: "180KL".into(), fwd: [8, 13], rev: [33, 38] }]);
    assert_eq!(r.dat, dat);
    let v: serde_json::Value = serde_json::from_str(&serde_json::to_string(&r).unwrap()).unwrap();
    assert_eq!(v["loops"][0]["fwd"], serde_json::json!([8, 13]));
    assert_eq!(v["dat"], serde_json::json!(dat.to_string_lossy()));
    // this design's `.dat` holds no configuration, so there are no stacks, and the request
    // says why rather than failing: the builder draws it pyFuRNAce's way
    assert!(r.stacks.is_none() && v.get("stacks").is_none());
    assert!(
        r.stacks_note.as_deref().is_some_and(|n| n.contains("could not find the stacks")),
        "{:?}",
        r.stacks_note
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The fixture's loops as the manifest lists them, for [`request`].
fn manifest_for(fx: &rnatwine_fixture::Fixture) -> String {
    fx.ranges
        .iter()
        .map(|((a, b), (c, d))| {
            format!("[[loop]]\nfwd = [{a}, {b}]\nrev = [{c}, {d}]\nclass = \"180KL\"\n")
        })
        .collect()
}

#[test]
fn the_stacks_are_the_designs_segments_links_and_loops_formed_or_not() {
    for (label, formed) in [("closed", true), ("open", false)] {
        let fx = rnatwine_fixture::labelled(&format!("blueprint-stacks-{label}"), label);
        std::fs::write(fx.dat.with_extension("import.toml"), manifest_for(&fx)).unwrap();
        let st = stacks(&fx.dat).expect("stacks");
        let n = st.segments.len();
        assert!(n > 1, "{label}: segments {n}");
        assert!(st.segments.iter().flatten().all(|&(i, j)| i < fx.n_nt && j < fx.n_nt && i != j));
        assert!(st.links.iter().all(|&(a, b)| a < n && b < n && a != b), "{label}: {:?}", st.links);
        assert!(st.bridges.iter().all(|b| b.a < n && b.b < n));
        assert!(!st.kissing_loops.is_empty());
        assert!(
            st.kissing_loops.iter().all(|k| k.formed == formed),
            "{label}: every loop formed {formed} at the built geometry: {:?}",
            st.kissing_loops
        );
        let r = request(&fx.dat).expect("request");
        assert_eq!(r.stacks.as_ref(), Some(&st));
        assert!(r.stacks_note.is_none());
        let v: serde_json::Value = serde_json::to_value(&r).unwrap();
        assert_eq!(v["stacks"]["kissing_loops"][0]["formed"], serde_json::json!(formed));
        let _ = std::fs::remove_dir_all(&fx.dir);
    }
}

#[test]
fn a_design_that_was_not_imported_is_refused() {
    let dir = scratch("no_manifest");
    let dat = design(&dir, None);
    let e = request(&dat).unwrap_err().to_string();
    assert!(e.contains("no import manifest"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_loop_outside_the_sequence_is_refused() {
    let dir = scratch("outside");
    let dat = design(&dir, Some("[[loop]]\nfwd = [8, 13]\nrev = [60, 65]\nclass = \"180KL\"\n"));
    let e = request(&dat).unwrap_err().to_string();
    assert!(e.contains("outside"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_designs_own_json_is_never_overwritten() {
    let dir = scratch("own_json");
    let dat = design(&dir, Some(MANIFEST));
    let e = write(Path::new("python3"), &dat, &dat.with_extension("json")).unwrap_err().to_string();
    assert!(e.contains("design's own .json"), "{e}");
    assert!(!dat.with_extension("json").exists());
    assert_eq!(default_path(&dat), dir.join("hp_pyfurnace.json"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_report_reads_and_summarises_by_class() {
    let r: Report = serde_json::from_str(
        r#"{"ok": true, "problems": [], "pyfurnace": "1.2.1", "n_nt": 46, "rows": 3,
            "cells": {"Motif": 3, "Stem": 2, "KissingLoop180": 2},
            "loops_written": [{"class": "180KL", "fwd": [8, 13], "rev": [33, 38]}],
            "loops_left": [{"loop": 1, "class": "aKL", "fwd": [1, 4], "rev": [20, 23], "why": "rev: no cell"}],
            "coordinates": {"rmsd_nm": 1.2e-7, "a1_min": 1.0},
            "layout": "tree", "layout_note": "RNAtwine could not find the stacks: x",
            "seconds": 0.04}"#,
    )
    .unwrap();
    assert_eq!(
        r.line(),
        "1 loop(s) as kissing-loop cells (1 180KL), 1 left out; 7 cells, pyFuRNAce's own drawing, \
         3 rows: RNAtwine could not find the stacks: x; 3D carried, pyFuRNAce's export 0.0000 nm \
         RMSD to the coordinates carried; 0.0 s"
    );
    let rows: Report = serde_json::from_str(
        r#"{"ok": true, "problems": [], "rows": 9, "cells": {"Stem": 4},
            "loops_written": [{"class": "180KL", "fwd": [8, 13], "rev": [33, 38]}],
            "layout": "rows", "routing_rows": 2, "seconds": 0.1}"#,
    )
    .unwrap();
    assert_eq!(
        rows.line(),
        "1 loop(s) as kissing-loop cells (1 180KL), 0 left out; 4 cells, one row per coaxial \
         stack, 9 rows (2 routing); 0.1 s"
    );
    let bad: Report =
        serde_json::from_str(r#"{"ok": false, "problems": ["unbalanced ')' at 3"]}"#).unwrap();
    assert!(!bad.ok && bad.loops_written.is_empty() && bad.coordinates.is_none());
}

/// A configuration of `n` nucleotides (three header lines, then one line each).
fn config(path: &Path, n: usize) {
    let mut s = String::from("t = 0\nb = 100 100 100\nE = 0 0 0\n");
    for i in 0..n {
        s.push_str(&format!("{i} 0 0 1 0 0 0 0 1 0 0 0 0 0 0\n"));
    }
    std::fs::write(path, s).unwrap();
}

#[test]
fn another_configuration_is_carried_for_an_import_or_a_pyfurnace_design() {
    let n = SEQ.len();
    // an import: its own request, the coordinates swapped
    let dir = scratch("coords_import");
    let dat = design(&dir, Some(MANIFEST));
    let relaxed = dir.join("relaxed.dat");
    config(&relaxed, n);
    let r = request_with_coords(&dat, &relaxed).unwrap();
    assert_eq!((r.dat.as_path(), r.own_json.as_ref(), r.loops.len()), (relaxed.as_path(), None, 1));
    // a pyFuRNAce design: no manifest, its own .json drawn as it is
    let dir2 = scratch("coords_own");
    let dat2 = design(&dir2, None);
    std::fs::write(dat2.with_extension("json"), "{}").unwrap();
    let relaxed2 = dir2.join("relaxed.dat");
    config(&relaxed2, n);
    let r2 = request_with_coords(&dat2, &relaxed2).unwrap();
    assert_eq!(r2.own_json.as_deref(), Some(dat2.with_extension("json").as_path()));
    assert!(r2.loops.is_empty() && r2.stacks.is_none());
    let v: serde_json::Value = serde_json::to_value(&r2).unwrap();
    assert_eq!(v["own_json"], serde_json::json!(dat2.with_extension("json").to_string_lossy()));
    assert!(serde_json::to_value(&r).unwrap().get("own_json").is_none());
    assert_eq!(relaxed_default_path(&dat2), dir2.join("hp_relaxed_pyfurnace.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&dir2);
}

#[test]
fn a_configuration_of_another_length_or_a_design_of_neither_kind_is_refused() {
    let dir = scratch("coords_refused");
    let dat = design(&dir, None);
    let two = dir.join("two_copies.dat");
    config(&two, 2 * SEQ.len());
    std::fs::write(dat.with_extension("json"), "{}").unwrap();
    let e = request_with_coords(&dat, &two).unwrap_err().to_string();
    assert!(e.contains("several copies"), "{e}");
    let one = dir.join("one.dat");
    config(&one, SEQ.len());
    std::fs::remove_file(dat.with_extension("json")).unwrap();
    let e = request_with_coords(&dat, &one).unwrap_err().to_string();
    assert!(e.contains("neither an import nor a pyFuRNAce design"), "{e}");
    // never over the design's own .json, nor over the configuration carried
    for out in [dat.with_extension("json"), one.clone()] {
        let e = write_with_coords(Path::new("python3"), &dat, &one, &out).unwrap_err().to_string();
        assert!(e.contains("another name"), "{e}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_designs_own_drawing_reads_as_such() {
    let r: Report = serde_json::from_str(
        r#"{"ok": true, "problems": [], "rows": 7, "cells": {"Stem": 3},
            "loops_written": [{"class": "180KL", "fwd": [8, 13], "rev": [33, 38]}],
            "layout": "own", "seconds": 0.1}"#,
    )
    .unwrap();
    assert_eq!(
        r.line(),
        "1 loop(s) as kissing-loop cells (1 180KL), 0 left out; 3 cells, the design's own \
         pyFuRNAce drawing, 7 rows; 0.1 s"
    );
}

#[test]
fn every_bracket_of_a_structure_is_a_declared_pair_and_a_strand_break_is_no_nucleotide() {
    let d = declared_pairs("((..[[..))&..]]<.>Aa");
    let want: std::collections::BTreeSet<(usize, usize)> =
        [(0, 9), (1, 8), (4, 13), (5, 12), (14, 16), (17, 18)].into_iter().collect();
    assert_eq!(d, want);
    assert!(declared_pairs("....").is_empty());
}

#[test]
fn the_stacks_keep_the_designs_pairs_and_drop_a_run_the_import_idealization_added() {
    let declared: std::collections::BTreeSet<(usize, usize)> =
        [(0, 19), (1, 18), (2, 17), (30, 41), (31, 40)].into_iter().collect();
    // a declared segment, one an added run extends, and a run the annotator added alone
    let segs = vec![
        vec![(0, 19), (1, 18), (2, 17)],
        vec![(30, 41), (31, 40), (32, 39)],
        vec![(22, 27), (23, 26)],
    ];
    let kept = declared_segments(&segs, &declared);
    assert_eq!(kept, vec![vec![(0, 19), (1, 18), (2, 17)], vec![(30, 41), (31, 40)]]);
    // a pair written j < i is the same pair
    assert_eq!(declared_segments(&[vec![(19, 0)]], &declared), vec![vec![(19, 0)]]);
    // a drawn design's segments are all declared: unchanged
    assert_eq!(declared_segments(&segs[..1], &declared), segs[..1].to_vec());
}
