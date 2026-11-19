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
fn the_default_location_is_under_a_config_directory() {
    if let Some(p) = Prefs::path() {
        assert!(p.ends_with("rnatwine/prefs.json"), "{}", p.display());
    }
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
