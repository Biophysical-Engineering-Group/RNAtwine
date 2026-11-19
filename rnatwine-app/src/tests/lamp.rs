use super::*;

/// Degrees apart, round the circle.
fn apart(a: f32, b: f32) -> f32 {
    wrapped(a - b).abs()
}

#[test]
fn the_default_lamp_stands_where_the_default_light_meets_the_ball() {
    let d = ViewLight::default();
    let [x, y, _] = d.dir();
    let s = spot(d.azimuth_deg, d.elevation_deg);
    // Screen y is down, view y up: the light from the upper right puts the lamp there.
    assert!((s.x - x).abs() < 1e-6 && (s.y + y).abs() < 1e-6, "{s:?} vs {x} {y}");
    assert!(s.x > 0.0 && s.y < 0.0);
}

#[test]
fn every_light_reads_back_from_where_its_lamp_stands() {
    for a in (-35..=36).map(|k| 5.0 * k as f32) {
        for e in (0..18).map(|k| 5.0 * k as f32) {
            let (a2, e2) = aimed(spot(a, e), 0.0);
            assert!(apart(a2, a) < 1e-3, "azimuth {a} {e}: {a2}");
            // In f32 a length that should be 1 can read 0.99999994, which acos makes 0.02 deg.
            assert!((e2 - e).abs() < 0.05, "elevation {a} {e}: {e2}");
        }
    }
}

#[test]
fn the_middle_is_head_on_and_keeps_its_azimuth() {
    assert_eq!(aimed(Vec2::ZERO, 37.0), (37.0, 90.0));
    assert!(spot(123.0, 90.0).length() < 1e-6);
    // Moving the lamp to the middle and out again on another side turns it round.
    let (a, e) = moved(37.0, 90.0, Vec2::new(0.0, -0.5));
    assert!(apart(a, 90.0) < 1e-4, "up on screen lights from above: {a}");
    assert!((e - 60.0).abs() < 1e-3, "half way out is 60 degrees up: {e}");
}

#[test]
fn the_lamp_is_held_to_the_ball_and_the_elevation_to_its_range() {
    assert_eq!(aimed(Vec2::new(3.0, 0.0), 10.0), (0.0, 0.0));
    let (a, e) = aimed(Vec2::new(0.0, 2.0), 10.0);
    assert!(apart(a, -90.0) < 1e-4 && e == 0.0, "below the rim: {a} {e}");
    assert_eq!(spot(40.0, 120.0), spot(40.0, 90.0));
    assert_eq!(spot(40.0, -10.0), spot(40.0, 0.0));
    // Dragged far out, it stops on the rim in the direction of the drag.
    let (a, e) = moved(57.0, 49.0, Vec2::new(-10.0, 0.0));
    assert_eq!(e, 0.0);
    // From the upper right, ten radii to the left: about 3 degrees short of straight left.
    assert!(apart(a, 180.0) < 4.0, "{a}");
}

#[test]
fn a_drag_moves_the_lamp_with_the_pointer() {
    let d = ViewLight::default();
    let by = Vec2::new(0.1, 0.05);
    let (a, e) = moved(d.azimuth_deg, d.elevation_deg, by);
    let shift = spot(a, e) - spot(d.azimuth_deg, d.elevation_deg);
    assert!((shift - by).length() < 1e-5, "{shift:?}");
    // From the left rim, one radius to the right is the middle.
    let (a, e) = moved(180.0, 0.0, Vec2::new(1.0, 0.0));
    assert!((e - 90.0).abs() < 0.1, "{e}");
    assert!(apart(a, 180.0) < 1e-3 || e > 89.99, "{a}");
}

#[test]
fn the_wheel_up_turns_the_lamp_clockwise_and_round_past_the_back() {
    let quarter = Vec2::new(0.0, 0.25 * knob::SCROLL_FULL_PT);
    assert!(apart(scrolled(0.0, quarter), -90.0) < 1e-3, "clockwise on screen is down");
    assert!(apart(scrolled(0.0, -quarter), 90.0) < 1e-3);
    let a = scrolled(-170.0, Vec2::new(0.0, knob::SCROLL_FULL_PT / 18.0));
    assert!((a - 170.0).abs() < 1e-3, "wrapped into -180..180: {a}");
    for a in [-540.0, -181.0, 180.0, 359.0, 720.5] {
        let w = wrapped(a);
        assert!((-180.0..180.0).contains(&w) && apart(w, a) < 1e-3, "{a} -> {w}");
    }
}

#[test]
fn the_panel_fits_its_width_and_its_parts_do_not_overlap() {
    for width in [236.0, 272.0] {
        let rect = Rect::from_min_size(Pos2::new(10.0, 20.0), Vec2::new(width, PANEL_H));
        let at = Layout::new(rect);
        let parts = [at.dial, at.button, at.knobs[0], at.knobs[1], at.knobs[2]];
        for (i, p) in parts.iter().enumerate() {
            assert!(rect.contains_rect(*p), "part {i} {p:?} outside {rect:?}");
            for q in &parts[i + 1..] {
                assert!(!p.intersects(*q), "{p:?} overlaps {q:?}");
            }
        }
        // The names under the knobs and the button stay inside too.
        assert!(at.knobs[0].bottom() + NAME_H <= rect.bottom() + 1e-3);
        assert!(at.button.bottom() + NAME_H <= at.dial.bottom() + 1e-3);
    }
}

/// A context drawing the panel over a light, frame by frame, as a window would.
struct Bench {
    ctx: egui::Context,
    time: f64,
}

impl Bench {
    fn new(dark: bool) -> Self {
        let ctx = egui::Context::default();
        let theme = if dark { egui::ThemePreference::Dark } else { egui::ThemePreference::Light };
        ctx.set_theme(theme);
        crate::theme::install(&ctx);
        Self { ctx, time: 0.0 }
    }

    /// One frame with `events`: the panel's rect and whether it changed the light.
    fn frame(&mut self, light: &mut ViewLight, events: Vec<egui::Event>) -> (Rect, bool) {
        let raw = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(400.0, 400.0))),
            time: Some(self.time),
            events,
            ..Default::default()
        };
        self.time += 1.0 / 60.0;
        let mut out = (Rect::NOTHING, false);
        let _ = self.ctx.run_ui(raw, |ui| {
            let r = panel(ui, light, 236.0);
            out = (r.rect, r.changed());
        });
        out
    }

    /// Press and release the primary button at `at`, a frame each, after moving there.
    fn click(&mut self, light: &mut ViewLight, at: Pos2) -> bool {
        let mut changed = self.frame(light, vec![egui::Event::PointerMoved(at)]).1;
        for pressed in [true, false] {
            let e = egui::Event::PointerButton {
                pos: at,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::NONE,
            };
            changed |= self.frame(light, vec![e]).1;
        }
        changed
    }
}

/// A light off its defaults in every term, its values not round in `f32`.
fn odd() -> ViewLight {
    let mut l =
        ViewLight { azimuth_deg: 151.234_57, elevation_deg: 21.765_43, ..ViewLight::default() };
    l.dark.ambient = 0.123_457;
    l.light.edge = 0.876_543;
    l
}

#[test]
fn a_panel_with_no_input_leaves_the_light_alone() {
    let mut light = odd();
    let (rect, changed) = Bench::new(true).frame(&mut light, Vec::new());
    assert!(!changed);
    assert_eq!(light, odd());
    assert_eq!(rect.size(), Vec2::new(236.0, PANEL_H));
}

#[test]
fn the_push_button_restores_the_default_light() {
    let mut b = Bench::new(true);
    let mut light = odd();
    let (rect, _) = b.frame(&mut light, Vec::new());
    assert!(b.click(&mut light, Layout::new(rect).button.center()));
    assert_eq!(light, ViewLight::default());
}

#[test]
fn a_double_click_on_the_dial_restores_the_direction_only() {
    let mut b = Bench::new(true);
    let mut light = odd();
    let (rect, _) = b.frame(&mut light, Vec::new());
    let at = Layout::new(rect).dial.center();
    b.click(&mut light, at);
    b.click(&mut light, at);
    let d = ViewLight::default();
    assert_eq!((light.azimuth_deg, light.elevation_deg), (d.azimuth_deg, d.elevation_deg));
    assert_eq!((light.dark, light.light), (odd().dark, odd().light));
}

#[test]
fn the_arrow_keys_nudge_the_clicked_lamp_and_keep_the_focus() {
    let mut b = Bench::new(true);
    let mut light = ViewLight::default();
    let (rect, _) = b.frame(&mut light, Vec::new());
    b.click(&mut light, Layout::new(rect).dial.center());
    let start = spot(light.azimuth_deg, light.elevation_deg);
    let up = || egui::Event::Key {
        key: egui::Key::ArrowUp,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::NONE,
    };
    for _ in 0..2 {
        assert!(b.frame(&mut light, vec![up()]).1);
        b.frame(&mut light, Vec::new());
    }
    let shift = spot(light.azimuth_deg, light.elevation_deg) - start;
    assert!((shift - Vec2::new(0.0, -2.0 * knob::KEY_STEP)).length() < 1e-4, "{shift:?}");
}

#[test]
fn the_knobs_set_the_terms_of_the_ground_in_use_only() {
    for dark in [true, false] {
        let mut b = Bench::new(dark);
        let mut light = ViewLight::default();
        let (rect, _) = b.frame(&mut light, Vec::new());
        let fill = Layout::new(rect).knobs[0].center();
        let press = |pressed, pos| egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: egui::Modifiers::NONE,
        };
        b.frame(&mut light, vec![egui::Event::PointerMoved(fill)]);
        b.frame(&mut light, vec![press(true, fill)]);
        for k in 1..=6 {
            let to = fill - Vec2::new(0.0, 8.0 * k as f32);
            b.frame(&mut light, vec![egui::Event::PointerMoved(to)]);
        }
        b.frame(&mut light, vec![press(false, fill - Vec2::new(0.0, 48.0))]);
        let d = ViewLight::default();
        let (used, other, used_d, other_d) = if dark {
            (light.dark, light.light, d.dark, d.light)
        } else {
            (light.light, light.dark, d.light, d.dark)
        };
        assert!(used.ambient > used_d.ambient + 0.1, "dark {dark}: {used:?}");
        assert_eq!((used.rim, used.edge), (used_d.rim, used_d.edge));
        assert_eq!(other, other_d, "the other ground is left alone");
        assert_eq!((light.azimuth_deg, light.elevation_deg), (d.azimuth_deg, d.elevation_deg));
    }
}
