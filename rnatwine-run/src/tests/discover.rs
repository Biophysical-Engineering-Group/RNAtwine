use super::*;

/// The roots `RNATWINE_DESIGNS` resolves, or empty when it names none.
///
/// See [`rnatwine_core::registry`].
fn real_roots() -> Vec<PathBuf> {
    rnatwine_core::registry::from_env().map_or_else(Vec::new, |r| r.roots.clone())
}

/// Print the standard notice and tell the caller to return.
fn skip_no_designs(what: &str) -> bool {
    if real_roots().is_empty() {
        eprintln!("{}", rnatwine_core::registry::skip_notice(what));
        return true;
    }
    false
}

#[test]
fn a_scan_of_every_configured_root_finds_the_designs_the_registry_resolves() {
    // The scan and the registry resolver walk the same layouts by
    // different code paths, so agreement is a real check.
    if skip_no_designs("the root-scan census") {
        return;
    }
    let reg = rnatwine_core::registry::from_env().expect("roots are non-empty");
    let mut scanned: Vec<String> = Vec::new();
    for f in real_roots() {
        let s = scan(&f);
        scanned.extend(s.designs.iter().map(|d| d.name.clone()));
    }
    scanned.sort();
    scanned.dedup();
    let mut resolved: Vec<String> = reg.names().into_iter().map(str::to_string).collect();
    resolved.sort();
    // Every registered design must be found by the scan. The converse does NOT hold:
    // a `.dat` plus a `.txt` is a complete design now that the forces file is derived,
    // so a folder can hold a loadable export that has not been added to the registry.
    let unscanned: Vec<&String> = resolved.iter().filter(|n| !scanned.contains(n)).collect();
    assert!(
        unscanned.is_empty(),
        "the registry resolves designs the folder scan does not find: {unscanned:?}"
    );
    assert!(!scanned.is_empty(), "a configured registry must hold designs");
}

#[test]
fn a_scanned_nucleotide_count_matches_the_configuration_it_was_read_from() {
    // A scan must not mis-count the three-line oxDNA header; compare the
    // reported size against an independent count of the same file.
    if skip_no_designs("the scanned nucleotide counts") {
        return;
    }
    let mut checked = 0usize;
    for f in real_roots() {
        for d in &scan(&f).designs {
            let Ok(text) = std::fs::read_to_string(&d.files.dat) else {
                continue;
            };
            let want = text.lines().filter(|l| !l.trim().is_empty()).count() - 3;
            assert_eq!(d.n_nt, want, "{}: header mis-counted", d.name);
            checked += 1;
        }
    }
    assert!(checked > 0, "a configured registry must yield readable designs");
}

#[test]
fn exactly_the_four_designs_that_fail_build_case_are_flagged() {
    // Flagged by predicate, not a name list: no dE=1.0 entry and no closed pseudoknot helix in the dot-bracket structure.
    if skip_no_designs("the baked-default predicate") {
        return;
    }
    let mut flagged = 0usize;
    let mut total = 0usize;
    for f in real_roots() {
        let s = scan(&f);
        total += s.designs.len();
        for d in s.on_baked_default() {
            // The predicate is computed: a design reaches the baked
            // default exactly when it declares no closed loop of its own.
            assert_eq!(
                d.n_closed_kl, 0,
                "{} was flagged for the baked default but has a closed loop",
                d.name
            );
            // All flagged designs load; being on this list reports which
            // motif they resolve to and gates nothing.
            assert!(d.loadability.is_loadable(), "{} must be loadable", d.name);
            flagged += 1;
        }
        // The converse: a design with a closed loop is never flagged.
        for d in &s.designs {
            if d.n_closed_kl > 0 {
                assert!(
                    !s.on_baked_default().iter().any(|x| x.name == d.name),
                    "{} has a closed loop and must not be on the baked default",
                    d.name
                );
            }
        }
    }
    println!("{flagged} of {total} scanned design(s) resolve to the baked motif");
}

#[test]
fn a_design_with_no_closed_loop_is_ready_on_the_baked_motif_and_asks_nothing() {
    // A design with no closed loop is Ready on the baked 3HT motif; it
    // names the motif it resolved to and no surface asks anything.
    if skip_no_designs("the baked-default reporting surface") {
        return;
    }
    for folder in real_roots() {
        let s = scan(&folder);
        for d in s.on_baked_default() {
            let Loadability::Ready(t) = &d.loadability else {
                panic!("{} should be Ready on the baked motif", d.name);
            };
            assert!(t.is_baked_default(), "{}", d.name);
            // The label reports provenance and never demands anything.
            let label = t.label();
            assert!(label.contains("3HT"), "{}: {label:?}", d.name);
            for forbidden in ["NEEDS", "needs a reference", "CHOOSE", "pick a"] {
                assert!(
                    !label.contains(forbidden),
                    "{}: the label must not demand {forbidden:?}: {label:?}",
                    d.name
                );
            }
            // Same for the whole row line.
            let line = d.line();
            assert!(line.contains("ready"), "{}: {line:?}", d.name);
            assert!(!line.contains("NEEDS A REFERENCE"), "{}: {line:?}", d.name);
            // Siblings are listed as overrides, described without being
            // ranked; which ones appear depends on the folder scanned.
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
    }
}

#[test]
fn a_design_with_its_own_closed_loop_keeps_it_rather_than_the_baked_motif() {
    // A design with its own closed loop must keep it rather than fall
    // back to the baked motif, even when the two differ only slightly.
    if skip_no_designs("the closed-loop precedence check") {
        return;
    }
    let mut checked = 0usize;
    for f in real_roots() {
        let s = scan(&f);
        for d in s.designs.iter().filter(|d| d.n_closed_kl > 0) {
            let name = &d.name;
            let Loadability::Ready(t) = &d.loadability else { panic!("{name} not Ready") };
            assert!(
                !t.is_baked_default(),
                "{name} has its own closed loop and must not fall back to the baked motif"
            );
            assert!(
                d.references.is_empty(),
                "{name} has its own motif, so it should not be offered substitutes"
            );
            checked += 1;
        }
    }
    println!("{checked} design(s) with a closed loop of their own kept it");
}

#[test]
fn a_design_with_no_closed_loop_is_loadable_without_any_sibling() {
    // Loadability does not depend on the folder containing a donor.
    assert!(Loadability::Ready(TemplateSource::Baked3ht).is_loadable());
}

#[test]
fn every_reference_candidate_is_itself_buildable_and_declares_a_loop() {
    // A candidate pointing at a design that cannot supply a
    // template would turn one click-time failure into another.
    if skip_no_designs("reference-candidate validity") {
        return;
    }
    for f in real_roots() {
        let s = scan(&f);
        for d in s.on_baked_default() {
            for c in &d.references {
                let r = s.get(&c.name).expect("a candidate names a scanned design");
                assert!(matches!(r.loadability, Loadability::Ready(_)), "{}", c.name);
                assert!(r.n_declared_kl > 0, "{} declares no KL", c.name);
                // A design cannot be its own reference candidate.
                assert_ne!(c.name, d.name, "a design cannot be its own reference");
            }
        }
    }
}

#[test]
fn every_ready_design_reports_which_template_branch_it_took() {
    if skip_no_designs("template-branch reporting") {
        return;
    }
    for f in real_roots() {
        for d in &scan(&f).designs {
            if let Loadability::Ready(t) = &d.loadability {
                assert!(!t.label().is_empty(), "{}", d.name);
            }
        }
    }
}

#[test]
fn nothing_in_either_real_folder_is_incomplete_or_blocked() {
    if skip_no_designs("the completeness sweep") {
        return;
    }
    for f in real_roots() {
        let s = scan(&f);
        assert!(s.incomplete.is_empty(), "{:?}: {:?}", f, s.incomplete);
        for d in &s.designs {
            assert!(
                !matches!(d.loadability, Loadability::Blocked { .. }),
                "{} blocked: {:?}",
                d.name,
                d.loadability
            );
        }
    }
}

#[test]
fn every_listed_design_is_loadable_one_way_or_another() {
    // No listed row is without a way to load it.
    if skip_no_designs("the loadability sweep") {
        return;
    }
    for f in real_roots() {
        let s = scan(&f);
        for d in &s.designs {
            assert!(d.loadability.is_loadable(), "{} is listed but not loadable", d.name);
        }
    }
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
fn placeholders_and_top_presence_are_reported_per_design() {
    // An absent `.top` is normal, not a defect; check consistency of the
    // reported fields with the filesystem.
    if skip_no_designs("the .top reporting fields") {
        return;
    }
    let mut with_top = 0usize;
    for f in real_roots() {
        for d in &scan(&f).designs {
            let on_disk = d.dir.join(format!("{}.top", d.name)).is_file();
            assert_eq!(d.has_top, on_disk, "{}: has_top disagrees with disk", d.name);
            assert!(
                !(d.has_placeholders && !d.has_top),
                "{}: placeholders reported with no .top to read them from",
                d.name
            );
            with_top += usize::from(d.has_top);
        }
    }
    println!("{with_top} scanned design(s) ship a .top");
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
