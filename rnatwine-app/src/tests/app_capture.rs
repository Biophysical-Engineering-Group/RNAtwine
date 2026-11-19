use super::*;

/// A script over the fixture design, written in its folder (the library), with a saved setup.
fn fixture_script(tag: &str, shots: &str) -> (PathBuf, PathBuf) {
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let setups = fx.dir.join("fixture.setups");
    std::fs::create_dir_all(&setups).unwrap();
    std::fs::write(setups.join("tile.toml"), "# the tile alone, adopted parameters\n").unwrap();
    let text = format!("library = \".\"\n[window]\nwidth = 960\nheight = 640\nppp = 1.0\n{shots}");
    let script = fx.dir.join("shots.toml");
    std::fs::write(&script, text).unwrap();
    (script, fx.dir.join("out"))
}

#[test]
fn a_script_is_driven_through_the_shell_and_each_state_is_reached() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "capture-states",
        r#"
[[shot]]
name = "open"
step = "open"

[[shot]]
name = "build"
design = "fixture"
step = "build"
page = "start"
themes = ["light", "dark"]

[[shot]]
name = "setup"
design = "fixture"
setup = "tile"
step = "build"
page = "setup"
theme = "light"

[[shot]]
name = "run"
section = "inspect"
caption = "The relaxed fixture."
design = "fixture"
relax = true
step = "inspect"
page = "run"
view = "twine"
colour = "flexibility"
select = 3
window = "view_options"
camera = { yaw = 30, pitch = -10, zoom = 1.5 }

[[shot]]
name = "export"
design = "fixture"
relax = true
step = "export"
thermal = true
window = "about"
"#,
    );
    let s = crate::app::shots::script(&script, &out, &[], true).unwrap();
    assert_eq!(s.shots, 6);
    assert!(s.failed.is_empty(), "{:#?}", s.failed);
    for name in ["open", "build-light", "build-dark", "setup", "run", "export"] {
        let p = out.join(format!("{name}.png"));
        let len = std::fs::metadata(&p).map(|m| m.len()).unwrap_or(0);
        assert!(len > 1000, "{}: {len} bytes", p.display());
    }
    let manifest = std::fs::read_to_string(out.join("manifest.json")).unwrap();
    let m: serde_json::Value = serde_json::from_str(&manifest).unwrap();
    let shots = m["shots"].as_array().unwrap();
    assert_eq!(shots.len(), 6);
    let run = &shots[4];
    assert_eq!((run["name"].as_str(), run["file"].as_str()), (Some("run"), Some("run.png")));
    assert_eq!(
        (run["section"].as_str(), run["design"].as_str()),
        (Some("inspect"), Some("fixture"))
    );
    assert_eq!(run["caption"].as_str(), Some("The relaxed fixture."));
    assert_eq!(run["pixels"], serde_json::json!([960, 640]));
    assert_eq!(run["ok"], serde_json::json!(true));
    assert_eq!(m["renderer"].as_str(), Some("cpu raster"));
    // The export shot names the same session as the run shot: it is kept, not relaxed again.
    let log = std::fs::read_to_string(out.join("capture.log")).unwrap();
    assert!(log.contains("run #1:") && !log.contains("run #2"), "{log}");
}

#[test]
fn a_state_not_reached_is_reported_and_the_script_goes_on() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "capture-problems",
        r#"
[[shot]]
name = "no-such-setup"
design = "fixture"
setup = "nope"
step = "build"

[[shot]]
name = "not-there"
design = "fixture"
step = "build"
select = 100000

[[shot]]
name = "fine"
design = "fixture"
step = "build"
page = "start"
"#,
    );
    let s = crate::app::shots::script(&script, &out, &[], false).unwrap();
    assert_eq!(s.shots, 3, "every shot is taken");
    let failed: Vec<&str> = s.failed.iter().map(|f| f.0.as_str()).collect();
    assert_eq!(failed, ["no-such-setup", "not-there"]);
    assert!(
        s.failed[0].1.iter().any(|p| p.contains("no setup 'nope' (it has: tile)")),
        "{:?}",
        s.failed
    );
    assert!(s.failed[1].1.iter().any(|p| p.contains("nothing selected")), "{:?}", s.failed);
    // Without pictures the manifest names no file.
    let m: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(m["shots"][2]["file"].as_str(), Some(""));
    assert_eq!(m["shots"][0]["ok"], serde_json::json!(false));
    assert!(!out.join("fine.png").exists());
}

#[test]
fn only_keeps_the_shots_named_and_both_themes_of_a_name() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "capture-only",
        r#"
[[shot]]
name = "a"
step = "open"
themes = ["light", "dark"]

[[shot]]
name = "b"
step = "open"
"#,
    );
    let s = crate::app::shots::script(&script, &out, &["a".into()], false).unwrap();
    assert_eq!(s.shots, 2);
    assert!(crate::app::shots::script(&script, &out, &["c".into()], false).is_err());
}

#[test]
fn the_command_line_names_a_script_and_a_folder() {
    let args = |a: &[&str]| a.iter().map(|s| (*s).to_string()).collect::<Vec<_>>();
    assert!(from_args(&args(&["RNAtwine"])).unwrap().is_none());
    let e = from_args(&args(&["RNAtwine", "--capture", "s.toml"])).unwrap_err();
    assert!(format!("{e:#}").contains("usage"), "{e:#}");
    let (script, _) = fixture_script("capture-args", "[[shot]]\nname = \"a\"\nstep = \"open\"\n");
    let s = script.to_string_lossy().into_owned();
    let (got, out) = from_args(&args(&["RNAtwine", "--capture", &s, "pictures"])).unwrap().unwrap();
    assert_eq!((got.shots.len(), out), (1, PathBuf::from("pictures")));
}

#[test]
fn json_strings_are_escaped() {
    assert_eq!(json("a \"b\" \\ c\nd\u{1}"), "\"a \\\"b\\\" \\\\ c\\nd\\u0001\"");
}

#[test]
fn the_dialog_overlay_scroll_and_blocks_keys_reach_their_states() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "capture-slots",
        r#"
[[shot]]
name = "quit"
design = "fixture"
relax = true
step = "export"
window = "quit"
drawn_model = true
scroll = 400

[[shot]]
name = "blocks"
design = "fixture"
relax = true
step = "build"
page = "blocks"
blocks = 2
"#,
    );
    let s = crate::app::shots::script(&script, &out, &[], false).unwrap();
    assert_eq!(s.shots, 2);
    assert!(s.failed.is_empty(), "{:#?}", s.failed);
}
