use super::*;

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine_prefs_{name}"));
    std::fs::remove_dir_all(&d).ok();
    std::fs::create_dir_all(&d).expect("scratch");
    d
}

#[test]
fn a_folder_written_is_a_folder_read_back() {
    let d = scratch("roundtrip");
    let p = d.join("prefs.json");
    let want = Prefs {
        last_folder: Some(PathBuf::from("/home/someone/rna/my_designs")),
        last_design: Some("my_design".into()),
        pyfurnace_python: Some(PathBuf::from("/opt/conda/envs/pyfurnace/bin/python")),
        cpu_cores: Some(12),
        plain_twine: true,
    };
    assert!(want.save_to(&p));
    assert_eq!(Prefs::load_from(&p), want);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn no_preferences_file_yields_the_defaults_rather_than_an_error() {
    let p = std::env::temp_dir().join("rnatwine_prefs_absent").join("prefs.json");
    assert_eq!(Prefs::load_from(&p), Prefs::default());
}

#[test]
fn a_corrupt_file_does_not_stop_the_app_launching() {
    // A corrupt preferences file must not prevent the app from launching.
    let d = scratch("corrupt");
    let p = d.join("prefs.json");
    for junk in ["", "{", "not json at all", "{\"last_folder\": ", "\0\0\0"] {
        std::fs::write(&p, junk).expect("w");
        let got = Prefs::load_from(&p);
        assert_eq!(got.last_folder, None, "junk {junk:?}");
    }
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn an_empty_field_reads_as_absent_not_as_an_empty_path() {
    // An empty string would become PathBuf::from(""), which resolves to the
    // current working directory rather than no folder.
    let d = scratch("emptyfield");
    let p = d.join("prefs.json");
    Prefs::default().save_to(&p);
    let got = Prefs::load_from(&p);
    assert_eq!(got.last_folder, None);
    assert_eq!(got.last_design, None);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_path_with_a_quote_or_backslash_survives_the_round_trip() {
    let d = scratch("escapes");
    let p = d.join("prefs.json");
    let want = Prefs {
        last_folder: Some(PathBuf::from(r#"/tmp/we"ird\path"#)),
        last_design: Some(r#"a"b"#.into()),
        pyfurnace_python: None,
        cpu_cores: None,
        plain_twine: false,
    };
    assert!(want.save_to(&p));
    assert_eq!(Prefs::load_from(&p), want);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn saving_into_an_unwritable_location_reports_false_and_does_not_panic() {
    // A save that cannot happen must return false rather than panicking.
    let d = scratch("unwritable");
    let blocker = d.join("i_am_a_file_not_a_directory");
    std::fs::write(&blocker, b"x").expect("write blocker");
    let p = blocker.join("prefs.json");
    assert!(
        !Prefs::default().save_to(&p),
        "save_to({}) should fail: its parent is a file",
        p.display()
    );
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn the_default_location_is_the_platform_s_own() {
    // macOS: Application Support, where a Mac app keeps its files; elsewhere the
    // configuration folder, as before.
    if let Some(p) = Prefs::path() {
        let want = if cfg!(target_os = "macos") {
            "Library/Application Support/RNAtwine/prefs.json"
        } else {
            "rnatwine/prefs.json"
        };
        assert!(p.ends_with(want), "{}", p.display());
    }
    let c = cache_dir();
    if cfg!(target_os = "macos") && std::env::var_os("HOME").is_some() {
        assert!(c.ends_with("Library/Caches/RNAtwine"), "{}", c.display());
    }
}

#[test]
fn preferences_move_from_the_old_folder_once_and_never_over_newer_ones() {
    let d = scratch("migrate");
    let (old, new) = (d.join("config/rnatwine"), d.join("support/RNAtwine"));
    std::fs::create_dir_all(&old).unwrap();
    let before = Prefs { last_design: Some("tile".into()), cpu_cores: Some(6), ..Prefs::default() };
    assert!(before.save_to(&old.join(PREFS_FILE)));
    std::fs::write(old.join(TIMINGS_FILE), "tile\trelax\t100\t2.5\n").unwrap();
    // The first run of the new build copies both files, and the old folder stays as it was.
    let copied = migrate_from(&old, &new);
    assert_eq!(copied, vec![new.join(PREFS_FILE), new.join(TIMINGS_FILE)]);
    assert_eq!(Prefs::load_from(&new.join(PREFS_FILE)), before);
    assert!(old.join(PREFS_FILE).is_file() && old.join(TIMINGS_FILE).is_file());
    // Once the new folder has preferences, the old ones are never read again.
    let after = Prefs { last_design: Some("ring".into()), ..Prefs::default() };
    assert!(after.save_to(&new.join(PREFS_FILE)));
    assert!(migrate_from(&old, &new).is_empty());
    assert_eq!(Prefs::load_from(&new.join(PREFS_FILE)), after);
    // Nothing to carry: nothing written.
    let empty = d.join("support2");
    assert!(migrate_from(&d.join("absent"), &empty).is_empty());
    assert!(!empty.exists());
    std::fs::remove_dir_all(&d).ok();
}

/// A bundle laid out as `scripts/bundle_macos.sh` lays it out, with `designs` in its library.
fn bundle_with(root: &Path, designs: &[&str]) -> PathBuf {
    let exe_dir = root.join("RNAtwine.app/Contents/MacOS");
    std::fs::create_dir_all(&exe_dir).unwrap();
    let lib = root.join("RNAtwine.app/Contents/Resources/library/designs");
    for name in designs {
        std::fs::create_dir_all(lib.join(name).join(format!("{name}.setups"))).unwrap();
        std::fs::write(lib.join(name).join(format!("{name}.dat")), format!("bundled {name}\n"))
            .unwrap();
        std::fs::write(lib.join(name).join(format!("{name}.setups/dimer.toml")), "copies = 2\n")
            .unwrap();
    }
    exe_dir.join("RNAtwine")
}

#[test]
fn a_checkout_uses_its_own_library_and_an_installed_app_its_copy() {
    let d = scratch("resolve");
    // A developer's checkout: the bundle in bin/ finds the repository's library above it,
    // and nothing is copied anywhere.
    let repo = d.join("repo");
    std::fs::create_dir_all(repo.join("library/designs/tile")).unwrap();
    std::fs::write(repo.join("library/figures.csv"), "case\n").unwrap();
    let exe = bundle_with(&repo.join("bin"), &["tile"]);
    let support = d.join("support");
    let got = resolve_library(Some(exe.as_path()), None, Some(support.as_path()), "0.3.0").unwrap();
    assert_eq!(got, Some(Library::Repository(repo.join("library/designs"))));
    assert!(!support.exists(), "a checkout writes nothing to the support folder");

    // The same bundle copied to /Applications: no repository above it, so the user's copy in
    // the support folder, filled from the bundle; the bundle itself is never written.
    let apps = d.join("Applications");
    let exe = bundle_with(&apps, &["tile", "ring"]);
    let bundled = apps.join("RNAtwine.app/Contents/Resources/library/designs");
    let got = resolve_library(
        Some(exe.as_path()),
        Some(repo.as_path()),
        Some(support.as_path()),
        "0.3.0",
    )
    .unwrap();
    let user = support.join("library/designs");
    match &got {
        Some(Library::Installed { path, seeded: Some(s) }) => {
            assert_eq!(path, &user);
            assert_eq!(s.copied, vec!["ring".to_string(), "tile".to_string()]);
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(got.as_ref().map(Library::path), Some(user.as_path()));
    assert!(user.join("tile/tile.setups/dimer.toml").is_file());
    let in_bundle = std::fs::read_dir(&bundled).unwrap().count();
    assert_eq!(in_bundle, 2, "the bundle holds what it was built with, nothing more");

    // Not in a bundle and not in a checkout: the working directory's repository, then the
    // user's copy.
    let loose = d.join("loose/rnatwine-app");
    let got = resolve_library(
        Some(loose.as_path()),
        Some(repo.as_path()),
        Some(support.as_path()),
        "0.3.0",
    )
    .unwrap();
    assert_eq!(got, Some(Library::Repository(repo.join("library/designs"))));
    let got =
        resolve_library(Some(loose.as_path()), None, Some(support.as_path()), "0.3.0").unwrap();
    assert_eq!(got, Some(Library::Installed { path: user.clone(), seeded: None }));
    assert_eq!(resolve_library(Some(loose.as_path()), None, None, "0.3.0").unwrap(), None);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_newer_bundle_tops_the_library_up_without_overwriting_the_user_s_designs() {
    let d = scratch("seed");
    let user = d.join("support/library/designs");
    let old = bundle_with(&d.join("v1"), &["tile", "ring"]);
    let old_lib = bundled_library(&old).unwrap();
    let first = seed_library(&old_lib, &user, "0.3.0").unwrap();
    assert_eq!((first.copied.len(), first.kept, first.unchanged), (2, 0, false));

    // The user edits one design and deletes another.
    std::fs::write(user.join("tile/tile.dat"), "edited by the user\n").unwrap();
    std::fs::remove_dir_all(user.join("ring")).unwrap();
    // The same bundle launched again: nothing is looked at, so the deleted design stays gone.
    let again = seed_library(&old_lib, &user, "0.3.0").unwrap();
    assert!(again.unchanged && again.copied.is_empty(), "{again:?}");
    assert!(!user.join("ring").exists());

    // A newer bundle with a new design: the missing ones are copied in, the user's edit kept.
    let new = bundle_with(&d.join("v2"), &["tile", "ring", "tube"]);
    std::fs::write(bundled_library(&new).unwrap().join("tile/tile.dat"), "newer\n").unwrap();
    let top = seed_library(&bundled_library(&new).unwrap(), &user, "0.4.0").unwrap();
    assert_eq!(top.copied, vec!["ring".to_string(), "tube".to_string()]);
    assert_eq!(top.kept, 1);
    assert_eq!(
        std::fs::read_to_string(user.join("tile/tile.dat")).unwrap(),
        "edited by the user\n"
    );
    assert!(user.join("tube/tube.setups/dimer.toml").is_file());
    // No half-copied folder is left behind.
    let partial = std::fs::read_dir(&user)
        .unwrap()
        .flatten()
        .any(|e| e.file_name().to_string_lossy().contains(".partial-"));
    assert!(!partial);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn a_file_from_before_the_python_field_still_reads() {
    let d = scratch("two_fields");
    let p = d.join("prefs.json");
    std::fs::write(&p, "{\n  \"last_folder\": \"/data\",\n  \"last_design\": \"tile\"\n}\n")
        .unwrap();
    let got = Prefs::load_from(&p);
    assert_eq!(got.last_design.as_deref(), Some("tile"));
    assert_eq!((got.pyfurnace_python, got.cpu_cores), (None, None));
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn the_library_is_found_above_a_bundle_and_only_beside_its_figure_list() {
    let root = std::env::temp_dir().join(format!("rnatwine_lib_{}", std::process::id()));
    let exe_dir = root.join("bin/RNAtwine.app/Contents/MacOS");
    std::fs::create_dir_all(&exe_dir).unwrap();
    std::fs::create_dir_all(root.join("library/designs")).unwrap();
    assert_eq!(library_above(&exe_dir), None, "no figures.csv: not the repository's library");
    std::fs::write(root.join("library/figures.csv"), "case\n").unwrap();
    assert_eq!(library_above(&exe_dir), Some(root.join("library/designs")));
    assert_eq!(library_above(&root), Some(root.join("library/designs")));
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn a_core_count_that_is_not_a_count_reads_as_the_default() {
    let d = scratch("cores");
    let p = d.join("prefs.json");
    for (text, want) in [("12", Some(12)), ("0", None), ("lots", None), ("", None)] {
        std::fs::write(&p, format!("{{\n  \"cpu_cores\": \"{text}\"\n}}\n")).unwrap();
        assert_eq!(Prefs::load_from(&p).cpu_cores, want, "{text:?}");
    }
    std::fs::remove_dir_all(&d).ok();
}
