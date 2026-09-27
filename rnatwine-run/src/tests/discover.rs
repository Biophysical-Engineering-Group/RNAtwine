use super::*;

use rnatwine_fixture::Fixture;

/// A folder of synthetic designs in both layouts the scan accepts: `closed` (two loops
/// closed at build, with a `.top`) and `open` (one loop open at build) each in a
/// subdirectory of their own, and `bare` (two closed loops whose pairs carry no traps,
/// with a `.top` carrying a placeholder) flat in the root.
///
/// The open design is the one with no closed loop, so it resolves to the baked motif and
/// is offered the other two as references.
fn synthetic_root(tag: &str) -> PathBuf {
    let root = scratch(&format!("root_{tag}"));
    let place = |f: &Fixture, dir: &Path, stem: &str, top: Option<&str>| {
        std::fs::create_dir_all(dir).expect("design dir");
        for (from, suffix) in [(&f.dat, ".dat"), (&f.forces, "_forces.txt"), (&f.txt, ".txt")] {
            std::fs::copy(from, dir.join(format!("{stem}{suffix}"))).expect("copy");
        }
        if let Some(seq) = top {
            let text = format!("{} 1 5->3\n{seq} type=RNA circular=false\n", seq.len());
            std::fs::write(dir.join(format!("{stem}.top")), text).expect("top");
        }
    };
    let closed = rnatwine_fixture::labelled(&format!("discover-{tag}"), "closed");
    place(&closed, &root.join("closed"), "closed", Some(&closed.sequence));
    let open = rnatwine_fixture::labelled(&format!("discover-{tag}"), "open");
    place(&open, &root.join("open"), "open", None);
    let bare = rnatwine_fixture::labelled(&format!("discover-{tag}"), "bare");
    let placeholder = format!("N{}", &bare.sequence[1..]);
    place(&bare, &root, "bare", Some(&placeholder));
    root
}

/// The synthetic root, scanned.
fn scanned(tag: &str) -> (PathBuf, Scan) {
    let root = synthetic_root(tag);
    let s = scan(&root);
    (root, s)
}

#[test]
fn a_scan_finds_the_designs_the_registry_resolver_finds_in_the_same_folder() {
    // The scan and the registry resolver walk the same layouts by different code paths,
    // so agreement is a real check.
    let (root, s) = scanned("census");
    let reg = rnatwine_core::registry::Registry::resolve(root.to_str().expect("utf-8 path"))
        .expect("the resolver finds the designs");
    let scanned: Vec<&str> = s.designs.iter().map(|d| d.name.as_str()).collect();
    assert_eq!(scanned, vec!["bare", "closed", "open"], "both layouts are found");
    assert_eq!(reg.names(), scanned, "the resolver and the scan disagree");
    assert!(s.incomplete.is_empty(), "{:?}", s.incomplete);
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn a_scanned_nucleotide_count_matches_the_configuration_it_was_read_from() {
    // A scan must not mis-count the three-line oxDNA header; compare the reported size
    // against an independent count of the same file.
    let (root, s) = scanned("counts");
    assert_eq!(s.designs.len(), 3);
    for d in &s.designs {
        let text = std::fs::read_to_string(&d.files.dat).expect("readable");
        let want = text.lines().filter(|l| !l.trim().is_empty()).count() - 3;
        assert_eq!(d.n_nt, want, "{}: header mis-counted", d.name);
        assert!(d.n_nt > 0, "{}", d.name);
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn a_design_is_flagged_for_the_baked_motif_exactly_when_it_has_no_closed_loop() {
    // Flagged by predicate, not a name list: no closed declared loop and no closed
    // pseudoknot helix in the dot-bracket structure.
    let (root, s) = scanned("flagged");
    let flagged: Vec<&str> = s.on_baked_default().iter().map(|d| d.name.as_str()).collect();
    assert_eq!(flagged, vec!["open"]);
    for d in s.on_baked_default() {
        assert_eq!(d.n_closed_kl, 0, "{} flagged with a closed loop", d.name);
        // Being on this list reports which motif a design resolves to and gates nothing.
        assert!(d.loadability.is_loadable(), "{} must be loadable", d.name);
    }
    // The converse: a design with a closed loop is never flagged.
    for d in s.designs.iter().filter(|d| d.n_closed_kl > 0) {
        assert!(!flagged.contains(&d.name.as_str()), "{} has a closed loop", d.name);
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn a_design_with_no_closed_loop_is_ready_on_the_baked_motif_and_asks_nothing() {
    // It names the motif it resolved to and no surface asks anything.
    let (root, s) = scanned("baked");
    let flagged = s.on_baked_default();
    assert_eq!(flagged.len(), 1);
    for d in flagged {
        let Loadability::Ready(t) = &d.loadability else {
            panic!("{} should be Ready on the baked motif", d.name);
        };
        assert!(t.is_baked_default(), "{}", d.name);
        // The label reports provenance and never demands anything.
        let label = t.label();
        assert!(label.contains("baked"), "{}: {label:?}", d.name);
        for forbidden in ["NEEDS", "needs a reference", "CHOOSE", "pick a"] {
            assert!(!label.contains(forbidden), "{}: demands {forbidden:?}: {label:?}", d.name);
        }
        // Same for the whole row line.
        let line = d.line();
        assert!(line.contains("ready"), "{}: {line:?}", d.name);
        assert!(!line.contains("NEEDS A REFERENCE"), "{}: {line:?}", d.name);
        // Siblings are listed as overrides, described without being ranked.
        assert!(!d.references.is_empty(), "{}: the closed siblings are offered", d.name);
        for r in &d.references {
            assert!(r.what.contains("nt"), "{}: {:?}", d.name, r.what);
            assert!(
                !r.what.contains("smallest") && !r.what.contains("best"),
                "{}: a candidate description must not rank: {:?}",
                d.name,
                r.what
            );
        }
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn a_design_with_its_own_closed_loop_keeps_it_rather_than_the_baked_motif() {
    let (root, s) = scanned("own");
    let mut checked = 0usize;
    for d in s.designs.iter().filter(|d| d.n_closed_kl > 0) {
        let name = &d.name;
        let Loadability::Ready(t) = &d.loadability else { panic!("{name} not Ready") };
        assert!(!t.is_baked_default(), "{name} has its own closed loop and must keep it");
        assert!(d.references.is_empty(), "{name} has its own motif, so no substitutes");
        checked += 1;
    }
    assert_eq!(checked, 2, "closed and bare both carry closed loops");
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn a_design_with_no_closed_loop_is_loadable_without_any_sibling() {
    // Loadability does not depend on the folder containing a donor.
    assert!(Loadability::Ready(TemplateSource::Baked3ht).is_loadable());
}

#[test]
fn every_reference_candidate_is_itself_buildable_and_declares_a_loop() {
    // A candidate pointing at a design that cannot supply a template would turn one
    // click-time failure into another.
    let (root, s) = scanned("candidates");
    let mut checked = 0usize;
    for d in s.on_baked_default() {
        for c in &d.references {
            let r = s.get(&c.name).expect("a candidate names a scanned design");
            assert!(matches!(r.loadability, Loadability::Ready(_)), "{}", c.name);
            assert!(r.n_declared_kl > 0, "{} declares no KL", c.name);
            assert_ne!(c.name, d.name, "a design cannot be its own reference");
            checked += 1;
        }
    }
    assert_eq!(checked, 2, "the open design is offered both closed siblings");
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn every_ready_design_reports_which_template_branch_it_took() {
    let (root, s) = scanned("branch");
    for d in &s.designs {
        let Loadability::Ready(t) = &d.loadability else { panic!("{} not Ready", d.name) };
        assert!(!t.label().is_empty(), "{}", d.name);
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn nothing_in_a_folder_of_complete_designs_is_incomplete_or_blocked() {
    let (root, s) = scanned("complete");
    assert!(s.incomplete.is_empty(), "{:?}", s.incomplete);
    assert_eq!(s.designs.len(), 3);
    for d in &s.designs {
        assert!(
            !matches!(d.loadability, Loadability::Blocked { .. }),
            "{} blocked: {:?}",
            d.name,
            d.loadability
        );
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn every_listed_design_is_loadable_one_way_or_another() {
    // No listed row is without a way to load it.
    let (root, s) = scanned("loadable");
    assert_eq!(s.designs.len(), 3);
    for d in &s.designs {
        assert!(d.loadability.is_loadable(), "{} is listed but not loadable", d.name);
    }
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn placeholders_and_top_presence_are_reported_per_design() {
    // An absent `.top` is normal, not a defect; the reported fields must agree with the
    // filesystem, and a placeholder is read from the `.top`.
    let (root, s) = scanned("top");
    for d in &s.designs {
        let on_disk = d.dir.join(format!("{}.top", d.name)).is_file();
        assert_eq!(d.has_top, on_disk, "{}: has_top disagrees with disk", d.name);
        assert!(!(d.has_placeholders && !d.has_top), "{}: placeholders with no .top", d.name);
    }
    let get = |n: &str| s.get(n).expect("scanned");
    assert_eq!((get("closed").has_top, get("closed").has_placeholders), (true, false));
    assert_eq!((get("bare").has_top, get("bare").has_placeholders), (true, true));
    assert_eq!((get("open").has_top, get("open").has_placeholders), (false, false));
    std::fs::remove_dir_all(&root).ok();
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine_discover_{name}"));
    std::fs::remove_dir_all(&d).ok();
    std::fs::create_dir_all(&d).expect("scratch");
    d
}

#[test]
fn an_incomplete_design_names_the_missing_file_instead_of_vanishing() {
    // The `.txt` is the one that cannot be derived: it carries the pairing and the
    // pseudoknot block. A missing `_forces.txt` is NOT incomplete any more, which the
    // second half of this test pins.
    let d = scratch("incomplete");
    std::fs::write(d.join("half.dat"), b"t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("w");
    std::fs::write(d.join("half_forces.txt"), b"").expect("w");
    let s = scan(&d);
    assert!(s.designs.is_empty(), "a design without its .txt is not loadable");
    assert_eq!(s.incomplete.len(), 1);
    let i = &s.incomplete[0];
    assert_eq!(i.name, "half");
    assert_eq!(i.missing, vec!["<stem>.txt"]);
    assert!(i.line().contains(".txt"), "{}", i.line());

    // Now the other way round: a `.dat` plus a `.txt` and no forces file is complete.
    std::fs::remove_file(d.join("half_forces.txt")).expect("rm");
    std::fs::write(d.join("half.txt"), b"> half\nStructure:\n...\n").expect("w");
    let s = scan(&d);
    assert!(s.incomplete.is_empty(), "no forces file is not incomplete: {:?}", s.incomplete);
    assert_eq!(s.designs.len(), 1, "a .dat plus a .txt is a design");
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_forces_file_does_not_become_a_design_called_stem_forces() {
    // `<stem>_forces.txt` and `<stem>.txt` both end in `.txt`; test the
    // longer suffix first or every design gains a phantom sibling.
    let d = scratch("suffix");
    for n in ["demo.dat", "demo_forces.txt", "demo.txt"] {
        std::fs::write(d.join(n), b"t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("w");
    }
    let s = scan(&d);
    let names: Vec<&str> = s
        .designs
        .iter()
        .map(|x| x.name.as_str())
        .chain(s.incomplete.iter().map(|x| x.name.as_str()))
        .collect();
    assert_eq!(names, vec!["demo"], "no demo_forces phantom");
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_half_declared_pseudoknot_entry_is_counted_not_blocked() {
    // A KL pointing out of the design has no partner to declare, so the scan must offer
    // the design and say how many such loops it carries.
    let d = scratch("unpaired");
    let mut dat = String::from("t = 0\nb = 100 100 100\nE = 0 0 0\n");
    for _ in 0..30 {
        dat.push_str("0 0 0 1 0 0 0 0 1 0 0 0 0 0 0\n");
    }
    std::fs::write(d.join("demo.dat"), dat).expect("w");
    std::fs::write(d.join("demo_forces.txt"), b"").expect("w");
    std::fs::write(
        d.join("demo.txt"),
        b"Structure:\n.......[[[[[[.......\nPseudoknots info:\n\
          {'1': {'ind_fwd': [(1, 6)], 'ind_rev': [], 'E': -7.0, 'dE': 0.5}}\n",
    )
    .expect("w");
    let s = scan(&d);
    assert_eq!(s.designs.len(), 1);
    let g = &s.designs[0];
    assert!(g.loadability.is_loadable(), "{:?}", g.loadability);
    assert_eq!(g.n_declared_kl, 0, "a half-declaration is not a declared loop");
    assert_eq!(g.n_unpaired_kl, 1);
    assert_eq!(g.n_unpaired_partner_in_structure, 0, "the range carries no bracket partner");
    assert!(g.line().contains("1 unpaired KL, unrestrained"), "{}", g.line());
    assert_eq!(s.with_unpaired_kl().len(), 1);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_stray_top_file_is_not_reported_as_an_incomplete_design() {
    let d = scratch("straytop");
    std::fs::write(d.join("orphan.top"), b"1 1\n").expect("w");
    let s = scan(&d);
    assert!(s.designs.is_empty());
    assert!(s.incomplete.is_empty(), "a lone .top is not a broken triple: {:?}", s.incomplete);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn an_unreadable_dat_is_blocked_with_a_reason_not_dropped() {
    let d = scratch("baddat");
    std::fs::write(d.join("bad.dat"), b"this is not an oxDNA configuration\n").expect("w");
    std::fs::write(d.join("bad_forces.txt"), b"").expect("w");
    std::fs::write(d.join("bad.txt"), b"").expect("w");
    let s = scan(&d);
    assert_eq!(s.designs.len(), 1, "a bad design is still listed");
    let b = &s.designs[0];
    assert!(matches!(b.loadability, Loadability::Blocked { .. }), "{:?}", b.loadability);
    assert!(!b.loadability.is_loadable());
    assert!(b.line().contains("WILL NOT BUILD"), "{}", b.line());
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn scanning_a_folder_with_nothing_in_it_is_an_empty_scan_not_an_error() {
    let d = scratch("empty");
    let s = scan(&d);
    assert!(s.designs.is_empty() && s.incomplete.is_empty());
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_missing_folder_is_an_empty_scan_not_a_panic() {
    let s = scan(std::env::temp_dir().join("rnatwine_discover_does_not_exist"));
    assert!(s.designs.is_empty());
}

#[test]
fn a_scan_does_not_descend_two_levels() {
    // One level only: a full walk would pull in target/ and renders/.
    let d = scratch("depth");
    let deep = d.join("a").join("b");
    std::fs::create_dir_all(&deep).expect("mk");
    for n in ["deep.dat", "deep_forces.txt", "deep.txt"] {
        std::fs::write(deep.join(n), b"t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("w");
    }
    let s = scan(&d);
    assert!(s.designs.is_empty() && s.incomplete.is_empty(), "two levels down is out of scope");
    std::fs::remove_dir_all(&d).ok();
}
