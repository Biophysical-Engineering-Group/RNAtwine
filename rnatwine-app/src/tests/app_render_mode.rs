use super::*;
use crate::app::capture::script::View;

/// A render script over the fixture design, written in its folder (the library).
fn fixture_script(tag: &str, images: &str) -> (PathBuf, PathBuf) {
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let script = fx.dir.join("render.toml");
    std::fs::write(&script, format!("library = \".\"\n{images}")).unwrap();
    (script, fx.dir.join("out"))
}

/// Render `script` into `out` on the CPU.
fn render(script: &Path, out: &Path) -> Summary {
    let script = Script::load(script).unwrap();
    let job = Job {
        script,
        out: out.to_path_buf(),
        only: Vec::new(),
        backend: Backend::Cpu,
        single: false,
    };
    run(job).unwrap()
}

/// A PNG's size and its RGBA8 rows.
fn read_png(p: &Path) -> (u32, u32, Vec<u8>) {
    let file = std::fs::File::open(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let mut r = png::Decoder::new(std::io::BufReader::new(file)).read_info().unwrap();
    let mut px = vec![0; r.output_buffer_size().unwrap()];
    let info = r.next_frame(&mut px).unwrap();
    assert_eq!(info.color_type, png::ColorType::Rgba, "{}", p.display());
    (info.width, info.height, px)
}

fn manifest(out: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(out.join("manifest.json")).unwrap()).unwrap()
}

#[test]
fn a_transparent_render_is_clear_off_the_model_opaque_on_it_and_framed_to_its_margin() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "render-clear",
        r#"
[[image]]
name = "clear"
design = "fixture"
view = "twine"
colour = "plain"
theme = "light"
background = "transparent"
size = [320, 200]
camera = { yaw = 20, pitch = -30, fit = 0.1 }
"#,
    );
    let s = render(&script, &out);
    assert_eq!(s.images, 1);
    assert!(s.failed.is_empty(), "{:#?}", s.failed);
    assert!(s.renderer.starts_with("cpu"), "{}", s.renderer);
    let (w, h, px) = read_png(&out.join("clear.png"));
    assert_eq!((w, h), (320, 200));
    let alpha = |x: u32, y: u32| px[((y * w + x) * 4 + 3) as usize];
    for (x, y) in [(0, 0), (w - 1, 0), (0, h - 1), (w - 1, h - 1)] {
        assert_eq!(alpha(x, y), 0, "corner ({x}, {y})");
    }
    let opaque =
        (0..h).flat_map(|y| (0..w).map(move |x| (x, y))).filter(|&(x, y)| alpha(x, y) == 255);
    assert!(opaque.count() > 2000, "too little of the model is opaque");
    // Framed: centred, and the side that binds is the margin, 10% of it, from the edge.
    let inked: Vec<(u32, u32)> = (0..h)
        .flat_map(|y| (0..w).map(move |x| (x, y)))
        .filter(|&(x, y)| alpha(x, y) > 0)
        .collect();
    let (x0, x1) =
        (inked.iter().map(|p| p.0).min().unwrap(), inked.iter().map(|p| p.0).max().unwrap());
    let (y0, y1) =
        (inked.iter().map(|p| p.1).min().unwrap(), inked.iter().map(|p| p.1).max().unwrap());
    let (left, right, top, bottom) = (x0, w - 1 - x1, y0, h - 1 - y1);
    assert!(
        left.abs_diff(right) <= 3 && top.abs_diff(bottom) <= 3,
        "{left} {right} {top} {bottom}"
    );
    let share = (left as f32 / w as f32).min(top as f32 / h as f32);
    assert!((0.085..=0.115).contains(&share), "margin {share}: {left} {right} {top} {bottom}");
    let m = manifest(&out);
    let im = &m["images"][0];
    assert_eq!(im["file"].as_str(), Some("clear.png"));
    assert_eq!(im["pixels"], serde_json::json!([320, 200]));
    assert_eq!(
        (im["renderer"].as_str(), im["background"].as_str()),
        (Some("cpu"), Some("transparent"))
    );
    assert_eq!((im["view"].as_str(), im["colour"].as_str()), (Some("twine"), Some("plain")));
    assert_eq!((im["theme"].as_str(), im["design"].as_str()), (Some("light"), Some("fixture")));
    assert_eq!(im["camera"]["fit"].as_f64().map(|f| (f * 100.0).round()), Some(10.0));
    assert_eq!((im["loop_handles"].as_u64(), im["ok"].as_bool()), (Some(0), Some(true)));
    assert!(m["renderer"].as_str().unwrap().starts_with("cpu"));
    assert!(out.join("render.log").is_file());
}

#[test]
fn a_render_is_deterministic_and_the_loop_handles_are_drawn_only_when_shown() {
    crate::prefs::freeze();
    let images = r#"
[[image]]
name = "plain"
design = "fixture"
background = "transparent"
size = [300, 200]

[[image]]
name = "again"
design = "fixture"
background = "transparent"
size = [300, 200]

[[image]]
name = "labels"
design = "fixture"
background = "transparent"
size = [300, 200]
show = { loop_labels = true }
"#;
    let (script, out) = fixture_script("render-twice", images);
    let first = render(&script, &out.join("1"));
    let second = render(&script, &out.join("2"));
    assert!(first.failed.is_empty() && second.failed.is_empty(), "{:#?}", first.failed);
    for name in ["plain", "again", "labels"] {
        let a = std::fs::read(out.join("1").join(format!("{name}.png"))).unwrap();
        let b = std::fs::read(out.join("2").join(format!("{name}.png"))).unwrap();
        assert!(a == b, "{name}.png differs between two renders");
    }
    let (_, _, plain) = read_png(&out.join("1/plain.png"));
    let (_, _, again) = read_png(&out.join("1/again.png"));
    let (_, _, labels) = read_png(&out.join("1/labels.png"));
    assert!(plain == again, "one state drawn twice differs");
    let m = manifest(&out.join("1"));
    let handles = |k: usize| m["images"][k]["loop_handles"].as_u64().unwrap();
    assert_eq!((handles(0), handles(1)), (0, 0), "no handle is drawn unless shown");
    assert!(handles(2) > 0, "the loop labels asked for drew no handle");
    let changed =
        plain.as_chunks::<4>().0.iter().zip(labels.as_chunks::<4>().0).filter(|(a, b)| a != b);
    assert!(changed.count() > 50, "the handles changed too few pixels");
}

#[test]
fn a_width_alone_takes_its_height_from_the_framed_model() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "render-width",
        r#"
[[image]]
name = "wide"
design = "fixture"
size = 400
supersample = 1
themes = ["light", "dark"]
"#,
    );
    let s = render(&script, &out);
    assert!(s.failed.is_empty(), "{:#?}", s.failed);
    let m = manifest(&out);
    for (k, name) in ["wide-light", "wide-dark"].into_iter().enumerate() {
        let (w, h, px) = read_png(&out.join(format!("{name}.png")));
        assert_eq!(w, 400);
        assert!((16..=1600).contains(&h), "{h}");
        assert_eq!(m["images"][k]["pixels"], serde_json::json!([w, h]));
        // On the theme's ground, opaque throughout.
        assert!(px.as_chunks::<4>().0.iter().all(|p| p[3] == 255));
    }
    let (_, _, light) = read_png(&out.join("wide-light.png"));
    let (_, _, dark) = read_png(&out.join("wide-dark.png"));
    assert!(light[..4] != dark[..4], "the two themes' grounds are the same");
}

#[test]
fn an_image_that_cannot_be_drawn_is_reported_and_the_rest_are_drawn() {
    crate::prefs::freeze();
    let (script, out) = fixture_script(
        "render-problems",
        r#"
[[image]]
name = "missing"
design = "no-such-design"
size = [64, 64]

[[image]]
name = "fine"
design = "fixture"
size = [64, 64]
"#,
    );
    let s = render(&script, &out);
    assert_eq!(s.images, 2);
    let failed: Vec<&str> = s.failed.iter().map(|f| f.0.as_str()).collect();
    assert_eq!(failed, ["missing"]);
    assert!(s.failed[0].1.iter().any(|p| p.contains("no design named")), "{:?}", s.failed);
    assert!(out.join("fine.png").is_file());
    let m = manifest(&out);
    assert_eq!(m["images"][0]["ok"], serde_json::json!(false));
    assert_eq!(m["images"][1]["ok"], serde_json::json!(true));
}

#[test]
fn the_command_line_asks_for_a_render() {
    let args = |a: &[&str]| a.iter().map(|s| (*s).to_string()).collect::<Vec<_>>();
    assert!(from_args(&args(&["RNAtwine"])).unwrap().is_none());
    assert!(from_args(&args(&["RNAtwine", "--capture", "s.toml", "out"])).unwrap().is_none());
    let e = from_args(&args(&["RNAtwine", "--render", "s.toml"])).unwrap_err();
    assert!(format!("{e:#}").contains("usage"), "{e:#}");
    let (script, _) =
        fixture_script("render-args", "[[image]]\nname = \"a\"\ndesign = \"fixture\"\n");
    let s = script.to_string_lossy().into_owned();
    let job = from_args(&args(&["RNAtwine", "--render", &s, "pics", "--only", "a,b", "--cpu"]))
        .unwrap()
        .unwrap();
    assert_eq!(
        (job.out, job.only, job.backend, job.single),
        (PathBuf::from("pics"), vec!["a".to_string(), "b".into()], Backend::Cpu, false)
    );
    assert_eq!(job.script.images.len(), 1);
    let e = from_args(&args(&["RNAtwine", "--render", &s, "pics", "--fast"])).unwrap_err();
    assert!(format!("{e:#}").contains("unknown option --fast"), "{e:#}");
    let job =
        from_args(&args(&["RNAtwine", "--render-one", "/d/t.dat", "/o/t.png", "--view", "tube"]))
            .unwrap()
            .unwrap();
    assert_eq!((job.out, job.backend, job.single), (PathBuf::from("/o"), Backend::Auto, true));
    assert_eq!(job.script.images[0].view, View::Tube);
    // `only` naming no image is an error, not an empty render.
    let mut job =
        from_args(&args(&["RNAtwine", "--render", &s, "pics", "--only", "z"])).unwrap().unwrap();
    job.out = std::env::temp_dir().join("rnatwine-render-args-out");
    assert!(format!("{:#}", run(job).unwrap_err()).contains("no image"));
}

#[test]
fn fitting_frames_the_points_to_the_margin_from_any_turn() {
    use rnatwine_run::camera::Bounds;
    // A long thin box of points, off centre, seen turned.
    let mut pts = Vec::new();
    for i in 0..=20 {
        for (y, z) in [(-1.0, -0.5), (1.0, 0.5), (1.0, -0.5), (-1.0, 0.5)] {
            pts.push(([3.0 + i as f32 * 0.5, y, z], 0.2));
        }
    }
    let b = Bounds::of(&pts.iter().map(|p| p.0).collect::<Vec<_>>());
    for (aspect, yaw, pitch) in [(1.6, 0.0, 0.0), (0.5, 0.2, -0.1), (1.0, 0.5, 0.3)] {
        let mut cam = Camera::framing(&b, 42_f32.to_radians());
        cam.orbit(yaw, pitch);
        fit(&mut cam, &pts, aspect, 0.1);
        let vp = cam.view_projection(aspect, b.radius());
        // Each point's sphere in normalized device coordinates, as the projection draws it.
        let mut e = [f32::MAX, f32::MIN, f32::MAX, f32::MIN];
        let (right, up, _) = cam.basis();
        for (p, r) in &pts {
            for (d, k) in [(right, 0), (up, 2)] {
                for s in [-1.0, 1.0] {
                    let q = vp.project_point(add(*p, scale(d, s * r))).unwrap();
                    let v = q[k / 2];
                    e[k] = e[k].min(v);
                    e[k + 1] = e[k + 1].max(v);
                }
            }
        }
        let (cx, cy) = (0.5 * (e[0] + e[1]), 0.5 * (e[2] + e[3]));
        let half = (0.5 * (e[1] - e[0])).max(0.5 * (e[3] - e[2]));
        assert!(cx.abs() < 0.01 && cy.abs() < 0.01, "aspect {aspect}: centre ({cx}, {cy})");
        assert!((half - 0.8).abs() < 0.01, "aspect {aspect}: half-span {half}, not 0.8");
    }
}

#[test]
fn a_relax_and_a_reopened_run_give_the_numbers_the_session_gives() {
    crate::prefs::freeze();
    let fx = rnatwine_fixture::labelled("render-session", "closed");
    // The relax the app's Relax starts (`SolveHandle::spawn_assembled`), here on this thread,
    // under the adopted flags; its run file is the one a Save writes.
    let files = rnatwine_run::session::DesignFiles::discover(&fx.dat).unwrap();
    let flags = rnatwine_core::config::Flags::adopted();
    let s = rnatwine_run::session::solve_blocking_assembled(&files, &flags, None, None, None, None)
        .unwrap()
        .expect("not cancelled");
    s.to_runfile(None).save(fx.dir.join("saved.rtrun")).unwrap();
    let script = fx.dir.join("render.toml");
    let images = r#"library = "."

[[image]]
name = "relaxed"
design = "fixture"
relax = true
size = [64, 64]

[[image]]
name = "opened"
run = "saved.rtrun"
size = [64, 64]
"#;
    std::fs::write(&script, images).unwrap();
    let out = fx.dir.join("out");
    let summary = render(&script, &out);
    assert!(summary.failed.is_empty(), "{:#?}", summary.failed);
    let m = manifest(&out);
    let r = &s.report;
    let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1.0);
    for (k, what) in [(0, "the relax"), (1, "the reopened run")] {
        let run = &m["images"][k]["run"];
        let e = run["energy"].as_f64().unwrap_or(f64::NAN);
        assert!(
            same(e, r.energy_final),
            "{what}: E {e} in the render, {} in the session",
            r.energy_final
        );
        assert_eq!(run["termination"].as_str(), Some(r.termination_label().as_str()), "{what}");
        assert_eq!(run["hard_clashes"].as_u64(), Some(r.n_clashes_045 as u64), "{what}");
        let kl = serde_json::json!([r.kl_formed_n(), r.kl_total()]);
        assert_eq!(run["kl_formed"], kl, "{what}");
    }
    let status = m["images"][1]["run"]["status"].as_str().unwrap_or_default();
    assert!(status.contains("as saved"), "the reopened run was scored again: {status}");
}
