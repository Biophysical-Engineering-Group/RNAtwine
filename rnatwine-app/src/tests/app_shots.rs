use super::*;
use crate::app::{AtomisticIntent, Representation};
use egui::epaint::Vertex;

fn vertex(x: f32, y: f32, c: Color32) -> Vertex {
    Vertex { pos: egui::pos2(x, y), uv: egui::pos2(0.5, 0.5), color: c }
}

#[test]
fn two_triangles_sharing_an_edge_paint_each_pixel_once() {
    let white = Texture { size: [1, 1], px: vec![Color32::WHITE], repeat: false };
    let half = Color32::from_rgba_premultiplied(128, 128, 128, 128);
    let v = [(0.0, 0.0), (8.0, 0.0), (8.0, 8.0), (0.0, 8.0)].map(|(x, y)| vertex(x, y, half));
    let mut c = Canvas::clear(8, 8);
    c.triangle([&v[0], &v[1], &v[2]], &white, [0, 0, 8, 8], 1.0);
    c.triangle([&v[0], &v[2], &v[3]], &white, [0, 0, 8, 8], 1.0);
    // A pixel painted twice would be blended twice and come out brighter, and more opaque.
    for p in &c.px {
        assert!((p[0] - 128.0 / 255.0).abs() < 1e-5, "{p:?}");
        assert!((p[3] - 128.0 / 255.0).abs() < 1e-5, "{p:?}");
    }
}

#[test]
fn a_triangle_stays_inside_its_clip() {
    let white = Texture { size: [1, 1], px: vec![Color32::WHITE], repeat: false };
    let v = [(0.0, 0.0), (8.0, 0.0), (0.0, 8.0)].map(|(x, y)| vertex(x, y, Color32::WHITE));
    let mut c = Canvas::clear(8, 8);
    c.triangle([&v[0], &v[1], &v[2]], &white, [2, 2, 4, 4], 1.0);
    for (i, p) in c.px.iter().enumerate() {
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
    for mode in [
        crate::assemble::AssembleMode::Copies,
        crate::assemble::AssembleMode::Lattice,
        crate::assemble::AssembleMode::Blocks,
    ] {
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

/// A click at `at`: the pointer moves there, then the primary button goes down and up.
fn click(s: &mut Shell, at: egui::Pos2) {
    s.events.push(egui::Event::PointerMoved(at));
    s.frame();
    for pressed in [true, false] {
        s.events.push(egui::Event::PointerButton {
            pos: at,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: egui::Modifiers::default(),
        });
        s.frame();
    }
    s.events.push(egui::Event::PointerGone);
    s.frame();
}

fn press(s: &mut Shell, key: egui::Key) {
    for pressed in [true, false] {
        s.events.push(egui::Event::Key {
            key,
            physical_key: None,
            pressed,
            repeat: false,
            modifiers: egui::Modifiers::default(),
        });
        s.frame();
    }
    s.frame();
}

#[test]
fn a_click_selects_the_nucleotide_drawn_there_in_the_coarse_and_the_twine_view() {
    let fx = rnatwine_fixture::labelled("app-shell-pick", "closed");
    let mut s = Shell::new([1100.0, 700.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    for rep in [Representation::Coarse, Representation::Twine] {
        s.app.representation = rep;
        s.app.select_nt(None, None);
        s.settle();
        let (nt, at) = super::front_paired(&s.app).expect("a paired nucleotide in front");
        // Before the click the pointer over it rings it.
        s.events.push(egui::Event::PointerMoved(at));
        s.frame();
        assert_eq!(s.app.hover, Some(nt), "{rep:?}: the pointer is over {nt}");
        click(&mut s, at);
        assert_eq!(s.app.selection, Some(nt), "{rep:?}");
        let r = s.app.nt_report.as_ref().expect("the card's report");
        assert_eq!(r.nt, nt);
        assert!(r.partner.is_some(), "a paired nucleotide's card names its partner");
        assert!(r.conformation.is_none(), "no atoms are built yet");
    }
    // A click on empty ground lets go, and the card with it.
    let corner = s.app.view_rect.left_bottom() + egui::vec2(6.0, -6.0);
    click(&mut s, corner);
    assert_eq!(s.app.selection, None);
    assert!(s.app.nt_report.is_none());
}

#[test]
fn the_arrows_walk_the_selection_along_its_strand_p_crosses_and_escape_lets_go() {
    let fx = rnatwine_fixture::labelled("app-shell-keys", "closed");
    let mut s = Shell::new([1100.0, 700.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    let (nt, _) = super::front_paired(&s.app).expect("a paired nucleotide in front");
    s.app.select_nt(Some(nt), None);
    s.frame();
    let r = s.app.nt_report.clone().expect("report");
    if let Some(next) = r.prime3 {
        press(&mut s, egui::Key::ArrowRight);
        assert_eq!(s.app.selection, Some(next.nt));
        press(&mut s, egui::Key::ArrowLeft);
        assert_eq!(s.app.selection, Some(nt), "left undoes right");
    }
    let partner = r.partner.expect("paired").nt;
    press(&mut s, egui::Key::P);
    assert_eq!(s.app.selection, Some(partner));
    press(&mut s, egui::Key::P);
    assert_eq!(s.app.selection, Some(nt), "the partner's partner is where it started");
    press(&mut s, egui::Key::Escape);
    assert_eq!(s.app.selection, None);
}

#[test]
fn a_click_in_the_full_atom_view_selects_the_residue_and_measures_its_conformation() {
    let fx = rnatwine_fixture::labelled("app-shell-atoms", "closed");
    let mut s = Shell::new([1100.0, 700.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    s.app.start_relax();
    s.settle();
    assert!(s.app.solved.is_some(), "the fixture did not relax: {}", s.app.status);
    s.app.representation = Representation::Atomistic;
    s.app.start_atomistic(AtomisticIntent::View);
    s.settle();
    assert!(s.app.atoms_on_screen(), "the atoms were not built: {}", s.app.status);
    let (nt, at) = super::front_paired(&s.app).expect("a paired residue in front");
    click(&mut s, at);
    assert_eq!(s.app.selection, Some(nt));
    let c = s.app.nt_report.as_ref().and_then(|r| r.conformation.clone()).expect("conformation");
    assert!(c.pucker_deg.is_some_and(|p| (0.0..360.0).contains(&p)), "{c:?}");
    assert!(c.chi_deg.is_some(), "{c:?}");
    assert!(
        c.c1c1_ang.is_some_and(|d| (6.0..14.0).contains(&d)),
        "a paired residue's C1'-C1': {c:?}"
    );
    // The click landed on an atom of the residue: it is named.
    assert!(c.clicked_atom.is_some(), "{c:?}");
    // The selected residue and its partner are drawn marked: their balls are larger than
    // those of the same atoms elsewhere (each residue's largest ball, its P or a ring atom).
    let partner = s.app.nt_report.as_ref().and_then(|r| r.partner).expect("paired").nt;
    let largest = |keep: &dyn Fn(u32) -> bool| {
        s.app.draw.spheres.iter().filter(|b| keep(b.id)).map(|b| b.radius).fold(0.0, f32::max)
    };
    let (sel, other) = (largest(&|id| id == nt), largest(&|id| id != nt && id != partner));
    assert!(
        sel > 0.0 && (sel / other - crate::atomistic::FOCUS_BALL_SCALE).abs() < 0.35,
        "{sel} vs {other}"
    );
}

#[test]
fn a_loop_drawn_open_takes_one_short_row_that_fits_the_smallest_window() {
    let fx = rnatwine_fixture::labelled("app-shell-open-loop", "open");
    let mut s = Shell::new([900.0, 600.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    assert!(s.app.loaded.is_some(), "the fixture did not open: {}", s.app.status);
    s.app.step = Step::Build;
    s.app.assemble_started = true;
    s.settle();
    let (top, _) = rnatwine_core::model::loop_roles::decision_order(&s.app.loops);
    let shown: Vec<_> = s.app.loops.iter().map(|l| (l.key.clone(), l.drawn_nm, l.role)).collect();
    assert!(!top.is_empty(), "a loop needs a decision: {shown:?}");
    assert!(s.app.side_overflow <= 0.5, "{:.0} pt too wide", s.app.side_overflow);
}

#[test]
fn the_toolbar_keeps_its_width_and_thermal_motion_and_the_drawn_switch_wait_for_a_relax() {
    use rnatwine_run::shown::Shown;
    let fx = rnatwine_fixture::labelled("app-shell-toolbar", "closed");
    let mut s = Shell::new([1100.0, 700.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    let why = s.app.breathe_blocked().unwrap_or_default();
    assert!(why.starts_with("Needs a relaxed structure"), "{why}");
    // Every color mode in both styles: neither group of the toolbar moves.
    let mut widths = Vec::new();
    for rep in [Representation::Coarse, Representation::Twine] {
        s.app.representation = rep;
        for m in crate::app::COLOUR_MENU {
            s.app.view.colour_mode = m;
            s.app.draw_state.mark_dirty();
            s.settle();
            widths.push(s.app.toolbar_w);
        }
    }
    let same = |a: [f32; 2], b: [f32; 2]| (a[0] - b[0]).abs() < 0.5 && (a[1] - b[1]).abs() < 0.5;
    assert!(widths.windows(2).all(|w| same(w[0], w[1])), "{widths:?}");
    // A relax adds nothing to the toolbar: the switch was there, grayed, all along.
    s.app.representation = Representation::Coarse;
    s.app.start_relax();
    s.settle();
    assert!(s.app.solved.is_some(), "the fixture did not relax: {}", s.app.status);
    s.settle();
    assert!(same(s.app.toolbar_w, widths[0]), "{:?} then {:?}", widths[0], s.app.toolbar_w);
    assert_eq!(s.app.breathe_blocked(), None);
    // Drawn shows the shape the relax started from and keeps the result; Relaxed returns.
    s.app.set_showing_start(true);
    assert!(matches!(s.app.shown, Some(Shown::RelaxStart { .. })) && s.app.solved.is_some());
    assert!(s.app.breathe_blocked().is_some(), "thermal motion moves the relaxed structure only");
    s.app.set_showing_start(false);
    assert!(matches!(s.app.shown, Some(Shown::Relaxed { .. })));
}

#[test]
fn the_drawing_follows_the_settings_it_is_built_under_once_they_stand() {
    let fx = rnatwine_fixture::labelled("app-shell-redraw", "closed");
    let mut s = Shell::new([900.0, 600.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    let first = s.app.drawn_under.clone();
    assert!(!first.is_empty() && first == s.app.drawing_sig());
    s.app.flags.kl_break_test = !s.app.flags.kl_break_test;
    s.settle();
    assert_eq!(s.app.drawn_under, first, "not rebuilt before the settings have stood");
    std::thread::sleep(crate::app::REDRAW_SETTLE + Duration::from_millis(100));
    s.settle();
    assert_eq!(s.app.drawn_under, s.app.drawing_sig(), "{}", s.app.status);
    assert!(s.app.load_error.is_none(), "{:?}", s.app.load_error);
    assert!(s.app.solved.is_none() && s.app.loaded.is_some());
}

#[test]
fn the_view_windows_open_one_at_a_time_over_the_view_clear_of_the_rail() {
    use crate::app::ViewWindow;
    let fx = rnatwine_fixture::labelled("app-shell-windows", "closed");
    let mut s = Shell::new([1100.0, 700.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    for (which, id) in [
        (ViewWindow::Options, crate::app::VIEW_OPTIONS_ID),
        (ViewWindow::Camera, crate::app::CAMERA_ID),
    ] {
        s.app.open_view_window(which);
        s.settle();
        assert_eq!(
            (s.app.view_options, s.app.camera_dialog),
            (which == ViewWindow::Options, which == ViewWindow::Camera),
            "one window at a time"
        );
        let view = s.app.view_rect;
        let r = s.ctx.memory(|m| m.area_rect(egui::Id::new(id))).expect(id);
        assert!(view.expand(0.5).contains_rect(r), "{id} {r:?} is not over the view {view:?}");
    }
    s.app.open_view_window(ViewWindow::Camera);
    assert!(!s.app.view_options && !s.app.camera_dialog, "a second click closes it");
}

/// A loop's handle: outside Edit a click pins the loop and a second lets it go, selecting
/// nothing; in Edit a click selects the first nucleotide of the half it marks, for its slide,
/// and keeps the loop pinned.
#[test]
fn a_handle_click_in_edit_selects_its_loop_half_and_elsewhere_pins_the_loop() {
    let fx = rnatwine_fixture::labelled("app-shell-handle", "closed");
    let mut s = Shell::new([1100.0, 700.0], 1.0);
    s.app.adopt(&fx.dat);
    s.settle();
    let spot =
        |s: &Shell| (s.app.handle_spots[0].0.clone(), s.app.handle_spots[0].1, s.app.handle_nts[0]);
    assert!(!s.app.handle_spots.is_empty(), "the fixture's loops have handles");
    let (key, at, nt) = spot(&s);
    click(&mut s, at);
    assert_eq!((s.app.loop_ui.focus.as_deref(), s.app.selection), (Some(key.as_str()), None));
    click(&mut s, at);
    assert_eq!(s.app.loop_ui.focus, None, "a second click lets it go");

    s.app.step = Step::Edit;
    s.settle();
    let (key, at, nt_edit) = spot(&s);
    assert_eq!(nt_edit, nt);
    let half = fx.ranges.iter().any(|&((a, b), (c, d))| {
        (a..=b).contains(&(nt as usize)) || (c..=d).contains(&(nt as usize))
    });
    assert!(half, "nt {nt} is in a declared half: {:?}", fx.ranges);
    for _ in 0..2 {
        click(&mut s, at);
        assert_eq!(
            (s.app.loop_ui.focus.as_deref(), s.app.selection),
            (Some(key.as_str()), Some(nt))
        );
    }
}
