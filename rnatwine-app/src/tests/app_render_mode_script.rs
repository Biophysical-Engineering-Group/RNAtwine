use super::*;
use rnatwine_run::camera::ViewPreset;

/// A script read as if it stood at `/scripts/s.toml`.
fn parse(text: &str) -> Result<Script> {
    Script::parse(text, Path::new("/scripts/s.toml"))
}

fn error(text: &str) -> String {
    format!("{:#}", parse(text).expect_err("the script should be refused"))
}

/// One image named `a` of the library design `d`, with `more` keys.
fn image(more: &str) -> String {
    format!("[[image]]\nname = \"a\"\ndesign = \"d\"\n{more}\n")
}

#[test]
fn an_image_with_only_its_name_and_a_design_takes_the_defaults() {
    let s = parse(&image("")).unwrap();
    assert_eq!(s.library, None);
    let a = &s.images[0];
    assert_eq!((a.name.as_str(), a.theme), ("a", Theme::Dark));
    assert_eq!(
        (&a.design, &a.setup, &a.run, a.relax),
        (&Some(Design::Library("d".into())), &None, &None, false)
    );
    assert_eq!((a.view, a.drawn, a.colour), (View::Coarse, false, None));
    assert_eq!((a.camera, a.fit, a.lamp), (CameraSpec::default(), Some(FIT_DEFAULT), None));
    // The loop handles off, the rest of View options as the app starts.
    let s = a.show;
    assert!(!s.loop_labels && !s.drawn_model);
    assert!(s.base_pairs && s.loop_bonds && s.bkl_bonds && s.crossovers && s.clashes && s.dim_rest);
    assert_eq!((a.background, a.size), (Background::Theme, Size::Pixels(1600, 1000)));
    assert_eq!((a.supersample, &a.reference, a.overlay, a.timeout_s), (2, &None, true, 900.0));
}

#[test]
fn every_key_is_read_into_its_field() {
    let s = parse(
        r##"
        library = "lib"
        [paths]
        runs = "/data/runs"
        [[image]]
        name = "x"
        theme = "light"
        design = "designs/tile.dat"
        setup = "dimer"
        run = "{runs}/x.rtrun"
        relax = true
        view = "twine"
        geometry = "drawn"
        colour = "flexibility"
        camera = { preset = "long", yaw = 30, pitch = -12.5, roll = 90, zoom = 1.4, pan = [20, -15.5], fit = 0.08 }
        lamp = { azimuth = 165, elevation = 25, ambient = 0.3, rim = 0.4, edge = 0.5 }
        show = { loop_labels = true, base_pairs = false, loop_bonds = false, bkl_bonds = false, crossovers = false, clashes = false, drawn_model = true, dim_rest = false }
        background = "#0a1B2c"
        size = [2400, 1200]
        supersample = 3
        reference = "maps/emd.map"
        overlay = false
        timeout_s = 60
        "##,
    )
    .unwrap();
    assert_eq!(s.library, Some(PathBuf::from("/scripts/lib")));
    let x = &s.images[0];
    assert_eq!((x.name.as_str(), x.theme), ("x", Theme::Light));
    assert_eq!(x.design, Some(Design::Dat(PathBuf::from("/scripts/designs/tile.dat"))));
    assert_eq!(x.setup.as_deref(), Some("dimer"));
    assert_eq!(x.run, Some(PathBuf::from("/data/runs/x.rtrun")));
    assert!(x.relax);
    assert_eq!((x.view, x.drawn, x.colour), (View::Twine, true, Some(ColourMode::Flexibility)));
    let c = CameraSpec {
        preset: ViewPreset::DownLong,
        yaw: 30.0,
        pitch: -12.5,
        roll: 90.0,
        zoom: 1.4,
        pan: [20.0, -15.5],
    };
    assert_eq!((x.camera, x.fit), (c, Some(0.08)));
    let l = x.lamp.unwrap();
    assert_eq!((l.azimuth, l.elevation), (Some(165.0), Some(25.0)));
    assert_eq!((l.ambient, l.rim, l.edge), (Some(0.3), Some(0.4), Some(0.5)));
    let show = Show {
        loop_labels: true,
        base_pairs: false,
        loop_bonds: false,
        bkl_bonds: false,
        crossovers: false,
        clashes: false,
        drawn_model: true,
        dim_rest: false,
    };
    assert_eq!(x.show, show);
    assert_eq!(x.background, Background::Colour([0x0a, 0x1b, 0x2c]));
    assert_eq!(x.background.word(), "#0a1b2c");
    assert_eq!((x.size, x.supersample), (Size::Pixels(2400, 1200), 3));
    assert_eq!(x.reference, Some(PathBuf::from("/scripts/maps/emd.map")));
    assert_eq!((x.overlay, x.timeout_s), (false, 60.0));
}

#[test]
fn every_key_the_docs_list_is_one_the_reader_takes() {
    for (k, _) in IMAGE_KEYS {
        if let Err(e) = parse(&format!("[[image]]\nname = \"a\"\nrun = \"r.rtrun\"\n{k} = 1\n")) {
            assert!(!format!("{e:#}").contains("unknown key"), "{k}: {e:#}");
        }
    }
    for k in SHOW_KEYS {
        parse(&image(&format!("show = {{ {k} = true }}"))).unwrap();
    }
    let docs = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/app.md"))
        .expect("docs/app.md");
    let render =
        docs.split("### Render mode").nth(1).expect("docs/app.md has a Render mode section");
    for k in IMAGE_KEYS.iter().map(|k| k.0).chain(SHOW_KEYS.iter().copied()).chain(["fit"]) {
        assert!(render.contains(&format!("`{k}`")), "the Render mode section does not list {k}");
    }
}

#[test]
fn unknown_keys_are_refused_wherever_they_stand() {
    assert!(error("shots = 1\n").contains("unknown key 'shots' in the script"));
    assert!(error(&image("step = \"inspect\"")).contains("unknown key 'step' in the image"));
    assert!(error(&image("camera = { tilt = 3 }")).contains("unknown key 'tilt' in camera"));
    assert!(error(&image("camera = { tilt = 3 }")).contains("fit"), "the known keys include fit");
    assert!(error(&image("lamp = { colour = 1 }")).contains("unknown key 'colour' in lamp"));
    assert!(error(&image("show = { handles = true }")).contains("unknown key 'handles' in show"));
    // The error names the image.
    assert!(error(&image("bogus = 1")).contains("image 'a'"));
}

#[test]
fn values_out_of_range_or_of_the_wrong_kind_are_refused() {
    for (more, says) in [
        ("size = [8, 100]", "'size' must be a whole number from 16 to 8192"),
        ("size = [100, 9000]", "from 16 to 8192"),
        ("size = 0", "from 16 to 8192"),
        ("size = [100]", "[width, height]"),
        ("size = \"big\"", "[width, height]"),
        ("supersample = 0", "'supersample' must be a whole number from 1 to 4"),
        ("supersample = 5", "from 1 to 4"),
        ("supersample = 1.5", "from 1 to 4"),
        ("camera = { fit = 0.5 }", "from 0 to 0.45"),
        ("camera = { fit = -0.1 }", "from 0 to 0.45"),
        ("camera = { fit = \"tight\" }", "camera fit must be"),
        ("camera = { zoom = 0 }", "zoom must be above 0"),
        ("camera = 3", "'camera' must be a table"),
        ("lamp = { ambient = 1.5 }", "shares, 0 to 1"),
        ("show = { loop_labels = 1 }", "'loop_labels' must be true or false"),
        ("show = 1", "'show' must be a table"),
        ("background = \"#12345\"", "expected transparent, theme or #rrggbb"),
        ("background = \"blue\"", "expected transparent, theme or #rrggbb"),
        ("view = \"wire\"", "expected one of coarse, twine, tube, atom"),
        ("geometry = \"start\"", "expected one of relaxed, drawn"),
        ("colour = \"rainbow\"", "expected one of plain"),
        ("timeout_s = -1", "'timeout_s' must be seconds"),
        ("overlay = \"yes\"", "'overlay' must be true or false"),
        ("theme = \"light\"\nthemes = [\"dark\"]", "give 'theme' or 'themes', not both"),
        ("themes = []", "'themes' is empty"),
        ("theme = \"grey\"", "expected one of light, dark"),
    ] {
        let e = error(&image(more));
        assert!(e.contains(says), "{more}: {e}");
    }
    assert!(error("[[image]]\nname = \"a\"\n").contains("needs a design or a run"));
    assert!(error("[[image]]\nname = \"a b\"\ndesign = \"d\"\n").contains("it names a file"));
    assert!(error("[[image]]\ndesign = \"d\"\n").contains("an image needs a name"));
    assert!(error("library = \"x\"\n").contains("no images"));
    let twice = format!("{}{}", image(""), image(""));
    assert!(error(&twice).contains("two images are named 'a'"));
}

#[test]
fn themes_make_one_image_each_named_for_its_theme() {
    let s = parse(&image("themes = [\"light\", \"dark\"]\nsize = 800")).unwrap();
    let names: Vec<(&str, Theme)> = s.images.iter().map(|i| (i.name.as_str(), i.theme)).collect();
    assert_eq!(names, [("a-light", Theme::Light), ("a-dark", Theme::Dark)]);
    assert!(s.images.iter().all(|i| i.size == Size::Width(800)));
    // A theme's image and another named as it would be are two of one name.
    let clash = format!(
        "{}[[image]]\nname = \"a-dark\"\nrun = \"r.rtrun\"\n",
        image("themes = [\"dark\"]")
    );
    assert!(error(&clash).contains("two images are named 'a-dark'"));
}

#[test]
fn fit_is_on_by_default_and_takes_true_false_or_a_margin() {
    let fit = |more: &str| parse(&image(more)).unwrap().images[0].fit;
    assert_eq!(fit(""), Some(FIT_DEFAULT));
    assert_eq!(fit("camera = { yaw = 10 }"), Some(FIT_DEFAULT));
    assert_eq!(fit("camera = { fit = true }"), Some(FIT_DEFAULT));
    assert_eq!(fit("camera = { fit = false }"), None);
    assert_eq!(fit("camera = { fit = 0 }"), Some(0.0));
    assert_eq!(fit("camera = { fit = 0.2 }"), Some(0.2));
}

#[test]
fn the_one_image_form_reads_its_flags_as_the_script_keys() {
    let args = |a: &[&str]| a.iter().map(|s| (*s).to_string()).collect::<Vec<_>>();
    let cwd = Path::new("/work");
    let (s, dir) = one(
        &args(&[
            "runs/x.rtrun",
            "out/pic.png",
            "--view",
            "twine",
            "--colour",
            "plain",
            "--theme",
            "light",
            "--size",
            "2400x1600",
            "--transparent",
            "--supersample",
            "3",
            "--camera",
            "preset=quarter,yaw=30,pitch=-20,pan=[10,0],fit=0.1",
            "--lamp",
            "azimuth=150",
            "--show",
            "loop_labels=true,drawn_model=true",
            "--reference",
            "~/maps/m.map",
            "--overlay",
            "false",
            "--timeout",
            "120",
            "--cpu",
        ]),
        cwd,
    )
    .unwrap();
    assert_eq!(dir, PathBuf::from("/work/out"));
    let x = &s.images[0];
    assert_eq!(x.name, "pic");
    assert_eq!((x.run.clone(), &x.design), (Some(PathBuf::from("/work/runs/x.rtrun")), &None));
    assert_eq!((x.view, x.colour, x.theme), (View::Twine, Some(ColourMode::Uniform), Theme::Light));
    assert_eq!(
        (x.size, x.background, x.supersample),
        (Size::Pixels(2400, 1600), Background::Transparent, 3)
    );
    assert_eq!(
        (x.camera.preset, x.camera.yaw, x.camera.pitch),
        (ViewPreset::RollQuarter, 30.0, -20.0)
    );
    assert_eq!((x.camera.pan, x.fit), ([10.0, 0.0], Some(0.1)));
    assert_eq!(x.lamp.unwrap().azimuth, Some(150.0));
    assert!(x.show.loop_labels && x.show.drawn_model && x.show.base_pairs);
    let home = std::env::var_os("HOME").map(PathBuf::from).unwrap();
    assert_eq!(x.reference, Some(home.join("maps/m.map")));
    assert_eq!((x.overlay, x.timeout_s), (false, 120.0));
    // A design by its file, or by its name in a library; a width alone.
    let (s, _) = one(&args(&["d/tile.dat", "/abs/t.png", "--size", "900"]), cwd).unwrap();
    assert_eq!(s.images[0].design, Some(Design::Dat(PathBuf::from("/work/d/tile.dat"))));
    assert_eq!(s.images[0].size, Size::Width(900));
    let (s, dir) =
        one(&args(&["tile", "t.png", "--library", "lib", "--relax", "--setup", "a b"]), cwd)
            .unwrap();
    assert_eq!((dir, s.library), (PathBuf::from("/work"), Some(PathBuf::from("/work/lib"))));
    let t = &s.images[0];
    assert_eq!(
        (&t.design, t.relax, t.setup.as_deref()),
        (&Some(Design::Library("tile".into())), true, Some("a b"))
    );
    // What the reader refuses, it refuses here too.
    let err = |a: &[&str]| format!("{:#}", one(&args(a), cwd).unwrap_err());
    assert!(err(&["t.dat"]).contains("usage"));
    assert!(err(&["t.dat", "t.jpg"]).contains("written as a .png"));
    assert!(err(&["t.dat", "t.png", "--wide"]).contains("unknown option --wide"));
    assert!(err(&["t.dat", "t.png", "--size"]).contains("--size needs a value"));
    assert!(err(&["t.dat", "t.png", "--size", "10x10"]).contains("from 16 to 8192"));
    assert!(err(&["t.dat", "t.png", "--camera", "tilt=3"]).contains("unknown key 'tilt'"));
    assert!(err(&["t.dat", "t.png", "--camera", "yaw"]).contains("is not k=v"));
}
