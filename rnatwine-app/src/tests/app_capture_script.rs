use super::*;

/// A script read as if it stood at `/scripts/s.toml`.
fn parse(text: &str) -> Result<Script> {
    Script::parse(text, Path::new("/scripts/s.toml"))
}

fn error(text: &str) -> String {
    format!("{:#}", parse(text).expect_err("the script should be refused"))
}

#[test]
fn a_shot_with_only_its_name_and_step_takes_the_defaults() {
    let s = parse("[[shot]]\nname = \"a\"\nstep = \"open\"\n").unwrap();
    assert_eq!(s.window, WindowSize::default());
    assert_eq!(s.library, None);
    let a = &s.shots[0];
    assert_eq!((a.name.as_str(), a.step, a.page), ("a", Step::Open, None));
    assert_eq!((a.theme, a.view, a.drawn, a.colour), (Theme::Dark, View::Coarse, false, None));
    assert_eq!((&a.design, &a.setup, &a.run, a.relax), (&None, &None, &None, false));
    assert_eq!((a.relax_capture_s, a.select, a.window, a.handle), (None, None, None, None));
    assert_eq!((a.edit, a.thermal, a.overlay, a.lamp), (false, false, None, None));
    assert_eq!(a.camera, CameraSpec::default());
    assert_eq!((a.wait_s, a.timeout_s), (0.0, 900.0));
    assert!(a.section.is_empty() && a.caption.is_empty());
}

#[test]
fn every_key_is_read_into_its_field() {
    let s = parse(
        r#"
        library = "lib"
        [window]
        width = 1600
        height = 1000
        ppp = 1.5
        [[shot]]
        name = "x"
        section = "inspect"
        caption = "A run."
        theme = "light"
        design = "tile_a"
        setup = "dimer"
        run = "runs/x.rtrun"
        relax = true
        relax_capture_s = 4
        step = "inspect"
        page = "compare"
        view = "tube"
        geometry = "drawn"
        colour = "reference"
        camera = { preset = "long", yaw = 30, pitch = -12.5, roll = 90, zoom = 1.4, pan = [200, -15.5] }
        lamp = { azimuth = 165, elevation = 25, ambient = 0.3, rim = 0.4, edge = 0.5 }
        select = 520
        window = "camera"
        reference = "ref.cif"
        overlay = false
        thermal = true
        handle = "pin"
        open = "a.pdb"
        wait_s = 1.5
        timeout_s = 60
        "#,
    )
    .unwrap();
    assert_eq!(s.window, WindowSize { width: 1600.0, height: 1000.0, ppp: 1.5 });
    assert_eq!(s.library, Some(PathBuf::from("/scripts/lib")));
    let x = &s.shots[0];
    assert_eq!(
        (x.section.as_str(), x.caption.as_str(), x.theme),
        ("inspect", "A run.", Theme::Light)
    );
    assert_eq!(x.design, Some(Design::Library("tile_a".into())));
    assert_eq!(x.setup.as_deref(), Some("dimer"));
    assert_eq!(x.run, Some(PathBuf::from("/scripts/runs/x.rtrun")));
    assert_eq!((x.relax, x.relax_capture_s), (true, Some(4.0)));
    assert_eq!((x.step, x.page), (Step::Inspect, Some(Page::Inspect(InspectPage::Experiment))));
    assert_eq!((x.view, x.drawn, x.colour), (View::Tube, true, Some(ColourMode::Reference)));
    let c = CameraSpec {
        preset: ViewPreset::DownLong,
        yaw: 30.0,
        pitch: -12.5,
        roll: 90.0,
        zoom: 1.4,
        pan: [200.0, -15.5],
    };
    assert_eq!(x.camera, c);
    let l = x.lamp.unwrap();
    assert_eq!((l.azimuth, l.elevation), (Some(165.0), Some(25.0)));
    assert_eq!((l.ambient, l.rim, l.edge), (Some(0.3), Some(0.4), Some(0.5)));
    assert_eq!((x.select, x.window), (Some(Select::Nt(520)), Some(Panel::Camera)));
    assert_eq!(
        (x.reference.clone(), x.overlay),
        (Some(PathBuf::from("/scripts/ref.cif")), Some(false))
    );
    assert_eq!(
        (x.thermal, x.handle, x.open.clone()),
        (true, Some(Handle::Pin), Some(PathBuf::from("/scripts/a.pdb")))
    );
    assert_eq!((x.wait_s, x.timeout_s), (1.5, 60.0));
}

#[test]
fn every_key_the_docs_list_is_one_the_reader_takes() {
    // The keys of SHOT_KEYS are the reader's: none is refused as unknown.
    for (k, _) in SHOT_KEYS {
        let e = parse(&format!("[[shot]]\nname = \"a\"\nstep = \"open\"\n{k} = 1\n"));
        if let Err(e) = e {
            assert!(!format!("{e:#}").contains("unknown key"), "{k}: {e:#}");
        }
    }
    let docs = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/app.md"))
        .expect("docs/app.md");
    for (k, _) in SHOT_KEYS {
        assert!(docs.contains(&format!("`{k}`")), "docs/app.md does not list the shot key {k}");
    }
}

#[test]
fn unknown_keys_are_refused_wherever_they_stand() {
    let shot = "[[shot]]\nname = \"a\"\nstep = \"open\"\n";
    for (text, word) in [
        (format!("colour = \"plain\"\n{shot}"), "unknown key 'colour' in the script"),
        (format!("[window]\nwidht = 1000\n{shot}"), "unknown key 'widht' in [window]"),
        (format!("{shot}colur = \"plain\"\n"), "unknown key 'colur' in the shot"),
        (format!("{shot}camera = {{ yawn = 3 }}\n"), "unknown key 'yawn' in camera"),
        (format!("{shot}lamp = {{ azimut = 3 }}\n"), "unknown key 'azimut' in lamp"),
    ] {
        let e = error(&text);
        assert!(e.contains(word), "{e}");
    }
    // The error names the shot and the keys there are.
    let e = error(&format!("{shot}colur = \"plain\"\n"));
    assert!(e.contains("shot 'a'") && e.contains("colour"), "{e}");
}

#[test]
fn values_of_the_wrong_kind_or_out_of_range_are_refused() {
    let shot = |extra: &str| format!("[[shot]]\nname = \"a\"\nstep = \"inspect\"\n{extra}\n");
    for (extra, word) in [
        ("view = \"ribbon\"", "expected one of coarse, twine, tube, atom"),
        ("page = \"start\"", "expected one of run, compare, runs"),
        ("colour = 3", "'colour' must be a string"),
        ("relax = \"yes\"", "'relax' must be true or false"),
        ("select = -1", "nucleotide index"),
        ("select = \"middle\"", "nucleotide index or \"front\""),
        ("camera = { zoom = 0 }", "zoom must be above 0"),
        ("camera = { pan = [200] }", "pan must be [right, down]"),
        ("camera = { pan = 200 }", "pan must be [right, down]"),
        ("camera = { pan = [200, \"up\"] }", "'pan' must be a number"),
        ("lamp = { rim = 1.5 }", "shares, 0 to 1"),
        ("wait_s = -2", "number of seconds"),
        ("relax_capture_s = 3", "needs relax = true"),
        ("edit = true", "edit step only"),
        ("theme = \"light\"\nthemes = [\"dark\"]", "not both"),
    ] {
        let e = error(&shot(extra));
        assert!(e.contains(word), "{extra}: {e}");
    }
    assert!(error("[[shot]]\nname = \"a\"\n").contains("needs a step"));
    assert!(error("[[shot]]\nstep = \"open\"\n").contains("needs a name"));
    assert!(error("[[shot]]\nname = \"a b\"\nstep = \"open\"\n").contains("it names a file"));
    assert!(error("[[shot]]\nname = \"a\"\nstep = \"edit\"\npage = \"run\"\n").contains("no pages"));
    assert!(error("[window]\nwidth = 500\n[[shot]]\nname = \"a\"\nstep = \"open\"\n")
        .contains("least window"));
    assert!(error("[window]\nppp = 9\n[[shot]]\nname = \"a\"\nstep = \"open\"\n")
        .contains("outside 0.5 to 4"));
    assert!(error("[window]\n").contains("no shots"));
}

#[test]
fn paths_are_relative_to_the_script_after_names_and_home_are_put_in() {
    let s = parse(
        r#"
        [paths]
        runs = "../runs"
        refs = "/data/refs"
        home = "~/pictures"
        [[shot]]
        name = "a"
        step = "inspect"
        run = "{runs}/r.rtrun"
        reference = "{refs}/x y.cif"
        open = "~/a.pdb"
        design = "{home}/d/d.dat"
        "#,
    )
    .unwrap();
    let home = PathBuf::from(std::env::var_os("HOME").expect("HOME"));
    let a = &s.shots[0];
    assert_eq!(a.run, Some(PathBuf::from("/scripts/../runs/r.rtrun")));
    assert_eq!(a.reference, Some(PathBuf::from("/data/refs/x y.cif")));
    assert_eq!(a.open, Some(home.join("a.pdb")));
    assert_eq!(a.design, Some(Design::Dat(home.join("pictures/d/d.dat"))));
    assert_eq!(a.design.as_ref().map(Design::name).as_deref(), Some("d"));
    // A name [paths] lacks is an error naming those it has.
    let e = error(
        "[paths]\nruns = \"r\"\n[[shot]]\nname = \"a\"\nstep = \"open\"\nrun = \"{run}/x\"\n",
    );
    assert!(e.contains("no path named 'run'") && e.contains("runs"), "{e}");
    // A path in [paths] cannot use another name.
    assert!(error("[paths]\na = \"x\"\nb = \"{a}/y\"\n[[shot]]\nname = \"a\"\nstep = \"open\"\n")
        .contains("cannot use another name"));
}

#[test]
fn themes_give_one_shot_each_and_names_stay_unique() {
    let s =
        parse("[[shot]]\nname = \"a\"\nstep = \"open\"\nthemes = [\"light\", \"dark\"]\n").unwrap();
    let names: Vec<(&str, Theme)> = s.shots.iter().map(|x| (x.name.as_str(), x.theme)).collect();
    assert_eq!(names, [("a-light", Theme::Light), ("a-dark", Theme::Dark)]);
    let twice = "[[shot]]\nname = \"a-light\"\nstep = \"open\"\n\
                 [[shot]]\nname = \"a\"\nstep = \"open\"\nthemes = [\"light\"]\n";
    assert!(error(twice).contains("two shots are named 'a-light'"));
}

#[test]
fn a_design_is_a_library_name_or_a_path() {
    let one = |d: &str| {
        let s = parse(&format!("[[shot]]\nname = \"a\"\nstep = \"build\"\ndesign = \"{d}\"\n"));
        s.unwrap().shots[0].design.clone().unwrap()
    };
    assert_eq!(one("tile_b"), Design::Library("tile_b".into()));
    assert_eq!(one("tile_b.dat"), Design::Dat(PathBuf::from("/scripts/tile_b.dat")));
    assert_eq!(one("x/tile_b"), Design::Dat(PathBuf::from("/scripts/x/tile_b")));
}

#[test]
fn the_scripts_shipped_with_the_app_are_valid() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("capture");
    let mut n = 0;
    for e in std::fs::read_dir(&dir).expect("rnatwine-app/capture") {
        let p = e.unwrap().path();
        if p.extension().is_some_and(|x| x == "toml") {
            let s = Script::load(&p).unwrap_or_else(|e| panic!("{}: {e:#}", p.display()));
            assert!(!s.shots.is_empty(), "{}", p.display());
            n += 1;
        }
    }
    assert!(n >= 2, "expected the SI and manual scripts in {}", dir.display());
}

#[test]
fn the_keys_for_dialogs_edits_and_runs_are_read_and_checked() {
    let s = parse(
        "[[shot]]\nname = \"a\"\nstep = \"edit\"\nedit = true\nselect = 7\napply = \"slide-\"\n\
         [[shot]]\nname = \"b\"\nstep = \"export\"\nwindow = \"quit\"\nscroll = 250\n\
         drawn_model = true\natoms = true\n\
         [[shot]]\nname = \"c\"\nstep = \"inspect\"\npage = \"runs\"\ncompare_runs = true\n\
         [[shot]]\nname = \"d\"\nstep = \"build\"\npage = \"blocks\"\nblocks = 3\npress_relax = true\n",
    )
    .unwrap();
    let [a, b, c, d] = &s.shots[..] else { panic!("four shots") };
    assert_eq!(a.apply, Some(Apply::Slide(false)));
    assert_eq!(
        (b.window, b.scroll, b.drawn_model, b.atoms),
        (Some(Panel::Quit), 250.0, true, true)
    );
    assert!(c.compare_runs && !d.compare_runs);
    assert_eq!((d.blocks, d.press_relax), (Some(3), true));
    let shot = |extra: &str| format!("[[shot]]\nname = \"a\"\nstep = \"edit\"\n{extra}\n");
    for (extra, word) in [
        ("edit = true\napply = \"+1bp\"", "'apply' needs edit and select"),
        ("select = 3\napply = \"+1bp\"", "'apply' needs edit and select"),
        ("edit = true\nselect = 3\napply = \"+2bp\"", "expected one of slide+, slide-"),
        ("blocks = 0", "count from 1 to 16"),
        ("scroll = -5", "points, 0 or more"),
        ("relax = true\npress_relax = true", "not both"),
    ] {
        let e = error(&shot(extra));
        assert!(e.contains(word), "{extra}: {e}");
    }
}
