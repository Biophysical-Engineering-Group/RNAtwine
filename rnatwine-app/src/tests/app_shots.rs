use super::*;
use egui::epaint::Vertex;

fn vertex(x: f32, y: f32, c: Color32) -> Vertex {
    Vertex { pos: egui::pos2(x, y), uv: egui::pos2(0.5, 0.5), color: c }
}

#[test]
fn two_triangles_sharing_an_edge_paint_each_pixel_once() {
    let white = Texture { size: [1, 1], px: vec![Color32::WHITE], repeat: false };
    let half = Color32::from_rgba_premultiplied(128, 128, 128, 128);
    let v = [(0.0, 0.0), (8.0, 0.0), (8.0, 8.0), (0.0, 8.0)].map(|(x, y)| vertex(x, y, half));
    let mut c = Canvas { w: 8, h: 8, rgb: vec![[0.0; 3]; 64] };
    c.triangle([&v[0], &v[1], &v[2]], &white, [0, 0, 8, 8], 1.0);
    c.triangle([&v[0], &v[2], &v[3]], &white, [0, 0, 8, 8], 1.0);
    // A pixel painted twice would be blended twice and come out brighter.
    for p in &c.rgb {
        assert!((p[0] - 128.0 / 255.0).abs() < 1e-5, "{p:?}");
    }
}

#[test]
fn a_triangle_stays_inside_its_clip() {
    let white = Texture { size: [1, 1], px: vec![Color32::WHITE], repeat: false };
    let v = [(0.0, 0.0), (8.0, 0.0), (0.0, 8.0)].map(|(x, y)| vertex(x, y, Color32::WHITE));
    let mut c = Canvas { w: 8, h: 8, rgb: vec![[0.0; 3]; 64] };
    c.triangle([&v[0], &v[1], &v[2]], &white, [2, 2, 4, 4], 1.0);
    for (i, p) in c.rgb.iter().enumerate() {
        let inside = (2..4).contains(&(i % 8)) && (2..4).contains(&(i / 8));
        assert_eq!(p[0] > 0.0, inside, "pixel {i}");
    }
}

#[test]
fn the_shell_with_nothing_open_draws_its_rail_in_both_themes() {
    let mut s = Shell::new([900.0, 600.0], 1.0);
    let mut mean = Vec::new();
    for theme in [ThemePreference::Dark, ThemePreference::Light] {
        s.ctx.set_theme(theme);
        let prims = s.settle();
        let img = s.paint(&prims);
        assert_eq!((img.width, img.height), (900, 600));
        let at = |x: usize, y: usize| {
            let k = (y * 900 + x) * 4;
            [img.rgba[k], img.rgba[k + 1], img.rgba[k + 2]]
        };
        // The rail's ground is dark in both modes and runs evenly from a lighter top to a
        // darker foot, the same across its width.
        let [top, foot] = crate::theme::rail_ground().0;
        let lum = |c: [u8; 3]| u32::from(c[0]) + u32::from(c[1]) + u32::from(c[2]);
        let of = |c: egui::Color32| lum([c.r(), c.g(), c.b()]);
        assert!(lum(at(1, 300)) < 220, "the rail is dark: {:?}", at(1, 300));
        assert!(lum(at(1, 1)).abs_diff(of(top)) <= 6, "the top: {:?}", at(1, 1));
        assert!(lum(at(1, 598)).abs_diff(of(foot)) <= 6, "the foot: {:?}", at(1, 598));
        assert!(lum(at(1, 1)) >= lum(at(1, 300)) && lum(at(1, 300)) >= lum(at(1, 598)));
        assert_eq!(at(1, 300), at(120, 300), "the same across the rail");
        let head: Vec<[u8; 3]> = (10..60).map(|y| at(62, y)).collect();
        assert!(head.iter().any(|p| *p != head[0]), "no logo at the head of the rail");
        mean.push(img.rgba.iter().map(|&b| f64::from(b)).sum::<f64>() / img.rgba.len() as f64);
    }
    assert!(mean[1] > mean[0] + 50.0, "light is not lighter than dark: {mean:?}");
}

#[test]
fn a_design_goes_through_the_steps_and_every_page_fits_the_smallest_window() {
    let fx = rnatwine_fixture::labelled("app-shell-pages", "closed");
    let mut s = Shell::new([900.0, 600.0], 1.0);
    s.settle();
    assert_eq!(s.app.step, Step::Open, "the app opens on Open");
    assert_eq!(s.app.design_line(), "no design open");

    // Opening a design leads to Build, with the drawing on screen.
    s.app.adopt(&fx.dat);
    s.settle();
    assert!(s.app.loaded.is_some(), "the fixture did not open: {}", s.app.status);
    assert_eq!(s.app.step, Step::Build);
    assert!(s.app.design_line().contains(&format!("{} nt", fx.n_nt)), "{}", s.app.design_line());

    // Each page, as it is laid out in a 900 x 600 window: none wider than the side panel.
    let mut wide = Vec::new();
    let mut look = |s: &mut Shell, page: &str| {
        s.settle();
        if s.app.side_overflow > 0.5 {
            wide.push(format!("{page}: {:.0} pt too wide", s.app.side_overflow));
        }
        // The rail's five steps end above the buttons at its foot.
        if s.app.rail_overlap > 0.5 {
            wide.push(format!("{page}: rail steps {:.0} pt under its foot", s.app.rail_overlap));
        }
    };
    s.app.step = Step::Open;
    look(&mut s, "Open");
    s.app.step = Step::Build;
    s.app.assemble_started = false;
    look(&mut s, "Build, what to build");
    s.app.assemble_started = true;
    for mode in [crate::assemble::AssembleMode::Copies, crate::assemble::AssembleMode::Lattice] {
        s.app.assemble_mode = mode;
        look(&mut s, &format!("Build, {mode:?}"));
    }
    s.app.assemble_mode = crate::assemble::AssembleMode::Copies;

    // A relax leads to Inspect, and its run counts as unsaved until it is written.
    assert_eq!(s.app.unsaved(), 0);
    s.app.start_relax();
    s.settle();
    assert!(s.app.solved.is_some(), "the fixture did not relax: {}", s.app.status);
    // The wait was kept for the next estimate, under what was relaxed, and the clock is off.
    let kept = &s.app.timings.records;
    assert_eq!(kept.len(), 1, "{kept:?}");
    assert_eq!((kept[0].what.as_str(), kept[0].nt), ("Relax tile", fx.n_nt));
    assert!(kept[0].seconds > 0.0 && s.app.relax_clock.is_none());
    let (_, again) = s.app.relax_expect().expect("a design is open");
    assert_eq!(again.same, 1, "the next relax of the same setup is expected to take as long");
    assert_eq!((s.app.step, s.app.inspect), (Step::Inspect, InspectPage::Results));
    assert_eq!(s.app.unsaved(), 1);
    for page in [InspectPage::Results, InspectPage::Runs, InspectPage::Experiment] {
        s.app.inspect = page;
        look(&mut s, &format!("Inspect, {page:?}"));
    }
    s.app.step = Step::Edit;
    look(&mut s, "Edit");
    s.app.step = Step::Export;
    (s.app.about, s.app.view_options) = (true, true);
    look(&mut s, "Export, with both windows open");
    assert!(wide.is_empty(), "{wide:#?}");

    s.app.saved_runs.extend(s.app.solved_run);
    assert_eq!(s.app.unsaved(), 0, "a run written to a run file is no longer unsaved");
}

#[test]
fn the_about_window_offers_no_parameter_for_editing() {
    // The About window describes the model; whatever is clicked in it, the parameters stay
    // the standard ones.
    let mut s = Shell::new([900.0, 600.0], 1.0);
    s.app.about = true;
    let before = s.app.flags.clone();
    s.frame();
    // A click down the window's lines: none of them is a control.
    for y in (150..520).step_by(16) {
        let at = egui::pos2(270.0, y as f32);
        s.events.push(egui::Event::PointerMoved(at));
        for pressed in [true, false] {
            s.events.push(egui::Event::PointerButton {
                pos: at,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::default(),
            });
            s.frame();
        }
    }
    assert_eq!(s.app.flags, before);
    assert!(rnatwine_run::knobs::is_adopted(&s.app.flags));
}

#[test]
fn a_two_finger_drag_carries_the_structure_with_the_pointer() {
    let fx = rnatwine_fixture::labelled("app-shell-pan", "closed");
    let mut s = Shell::new([900.0, 600.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    let rect = s.app.view_rect;
    assert!(rect.width() > 100.0 && rect.height() > 100.0, "the view was drawn: {rect:?}");
    // Where the middle of the design is drawn, in points.
    let centre = s.app.loaded.as_ref().expect("the design").scene.bounds.centre();
    let drawn = |s: &Shell| {
        let l = s.app.loaded.as_ref().expect("the design");
        let vp = s.app.camera.view_projection(rect.aspect_ratio(), l.scene.bounds.radius());
        let q = vp.project_point(centre).expect("in front of the camera");
        egui::pos2(
            rect.center().x + q[0] * rect.width() * 0.5,
            rect.center().y - q[1] * rect.height() * 0.5,
        )
    };
    let before = drawn(&s);
    // The secondary button down in the view (a two-finger click), then 60 points right and
    // 30 down in steps, then up.
    let at = rect.center();
    let button = |pos: egui::Pos2, pressed: bool| egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Secondary,
        pressed,
        modifiers: egui::Modifiers::default(),
    };
    s.events.extend([egui::Event::PointerMoved(at), button(at, true)]);
    s.frame();
    for k in 1..=6 {
        s.events.push(egui::Event::PointerMoved(at + egui::vec2(10.0, 5.0) * k as f32));
        s.frame();
    }
    let end = at + egui::vec2(60.0, 30.0);
    s.events.push(button(end, false));
    s.frame();
    let moved = drawn(&s) - before;
    // It follows the pointer: the same way, by the drag less the few points egui takes to
    // tell a drag from a click. Given the drag in points, the camera sent it hundreds of
    // view heights away.
    assert!(moved.x > 40.0 && moved.x <= 60.5, "moved {moved:?} for a drag of (60, 30)");
    assert!(moved.y > 20.0 && moved.y <= 30.5, "moved {moved:?} for a drag of (60, 30)");
    assert!(rect.contains(drawn(&s)), "the design is still in the view");
}
