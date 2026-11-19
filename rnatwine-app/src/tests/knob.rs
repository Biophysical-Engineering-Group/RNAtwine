use super::*;

#[test]
fn the_sweep_runs_from_lower_left_through_up_to_lower_right() {
    assert!((angle(0.0) + HALF_SWEEP).abs() < 1e-6);
    assert!(angle(0.5).abs() < 1e-6, "half way points straight up");
    assert!((angle(1.0) - HALF_SWEEP).abs() < 1e-6);
    assert_eq!(angle(-1.0), angle(0.0), "held to the dial");
    assert_eq!(angle(2.0), angle(1.0));
    // Lower left and lower right, on screen (y down).
    let c = Pos2::ZERO;
    let (l, r) = (at(c, angle(0.0), 1.0), at(c, angle(1.0), 1.0));
    assert!(l.x < 0.0 && l.y > 0.0 && r.x > 0.0 && r.y > 0.0, "{l:?} {r:?}");
}

#[test]
fn dragging_up_or_right_turns_it_up_and_it_stops_at_the_ends() {
    let up = dragged(0.25, Vec2::new(0.0, -DRAG_FULL_PT / 4.0));
    assert!((up - 0.5).abs() < 1e-6);
    let right = dragged(0.25, Vec2::new(DRAG_FULL_PT / 4.0, 0.0));
    assert!((right - 0.5).abs() < 1e-6);
    assert_eq!(dragged(0.9, Vec2::new(0.0, -DRAG_FULL_PT)), 1.0);
    assert_eq!(dragged(0.1, Vec2::new(0.0, DRAG_FULL_PT)), 0.0);
    // The wheel up turns it up as well.
    assert!(scrolled(0.25, Vec2::new(0.0, 50.0)) > 0.25);
    assert_eq!(scrolled(0.0, Vec2::new(0.0, -50.0)), 0.0);
}

#[test]
fn a_knob_turned_only_by_input_leaves_its_value_alone() {
    // A frame with no input: the value is not rewritten, so it is not rounded to f32.
    let ctx = egui::Context::default();
    let mut v = 0.123_456_789_012_f64;
    let _ = ctx.run_ui(egui::RawInput::default(), |ui| {
        let r = ui.add(Knob::new(&mut v, 150.0, 0.25, "amount of motion"));
        assert!(!r.changed());
    });
    assert_eq!(v, 0.123_456_789_012_f64);
}
