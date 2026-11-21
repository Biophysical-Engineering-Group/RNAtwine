//! A rotary knob for one amount from 0 to 1: the thermal motion's in View options, and the
//! lighting's fill, rim and outline in Camera ([`crate::lamp`]). Drawn as the pointer knob of
//! 1950s laboratory equipment: a dark bakelite chicken head with a cream
//! inlay on a round base, over a wedge that widens along its 270 degree sweep. No numbers and
//! no ticks: it is a coarse control.
//!
//! Turned by dragging (up or to the right turns it up), by the scroll wheel over it, or by the
//! arrow keys once clicked; a double click sets it back to its default.
//!
//! Long-form notes: docs/app.md

use std::f32::consts::PI;

use egui::{Color32, Pos2, Rect, Response, Sense, Stroke, Ui, Vec2, Widget};

/// The sweep either side of straight up, radians: 0 points to the lower left, 1 to the lower
/// right, as on a module's dial.
pub const HALF_SWEEP: f32 = 0.75 * PI;

/// Points of drag that turn the knob from 0 to 1.
pub const DRAG_FULL_PT: f32 = 200.0;

/// Points of scroll that turn it from 0 to 1.
pub const SCROLL_FULL_PT: f32 = 500.0;

/// One press of an arrow key.
pub const KEY_STEP: f32 = 0.05;

/// The pointer's angle for amount `v`, radians clockwise from straight up.
#[must_use]
pub fn angle(v: f32) -> f32 {
    (2.0 * v.clamp(0.0, 1.0) - 1.0) * HALF_SWEEP
}

/// The amount after a drag of `delta` points: to the right and up turn it up.
#[must_use]
pub fn dragged(v: f32, delta: Vec2) -> f32 {
    (v + (delta.x - delta.y) / DRAG_FULL_PT).clamp(0.0, 1.0)
}

/// The amount after a scroll of `delta` points (egui's sign: up is positive y).
#[must_use]
pub fn scrolled(v: f32, delta: Vec2) -> f32 {
    (v + (delta.y + delta.x) / SCROLL_FULL_PT).clamp(0.0, 1.0)
}

/// A point `radius` from `centre` at `a` radians clockwise from straight up.
pub(crate) fn at(centre: Pos2, a: f32, radius: f32) -> Pos2 {
    centre + radius * Vec2::new(a.sin(), -a.cos())
}

/// Keep the arrow keys on the focused control `id` for the next frame: egui otherwise moves the
/// focus to a neighbor with them, so a knob in a row would turn and hand the focus on at once.
pub(crate) fn lock_arrows(ui: &Ui, id: egui::Id) {
    let keep =
        egui::EventFilter { horizontal_arrows: true, vertical_arrows: true, ..Default::default() };
    ui.memory_mut(|m| m.set_focus_lock_filter(id, keep));
}

/// The knob over `value`, `diameter` points across, set back to `default` by a double click.
pub struct Knob<'a> {
    value: &'a mut f64,
    diameter: f32,
    default: f64,
    label: &'static str,
}

impl<'a> Knob<'a> {
    /// A knob over `value` (kept within 0..=1), `diameter` points across. `label` names the
    /// amount for screen readers.
    pub fn new(value: &'a mut f64, diameter: f32, default: f64, label: &'static str) -> Self {
        Self { value, diameter, default, label }
    }
}

impl Widget for Knob<'_> {
    fn ui(self, ui: &mut Ui) -> Response {
        let (rect, mut response) =
            ui.allocate_exact_size(Vec2::splat(self.diameter), Sense::click_and_drag());
        let before = *self.value;
        let mut v = before.clamp(0.0, 1.0) as f32;
        // Whether an input turned it: only then is the value written back, so a value held
        // between steps is not rounded to `f32` by a frame that only looked at it.
        let mut turned = false;
        if response.dragged() && response.drag_delta() != Vec2::ZERO {
            v = dragged(v, response.drag_delta());
            turned = true;
        }
        if response.hovered() && ui.is_enabled() {
            let s = ui.input(|i| i.smooth_scroll_delta);
            if s != Vec2::ZERO {
                v = scrolled(v, s);
                turned = true;
                // Turning the knob does not scroll the panel under it too.
                ui.input_mut(|i| i.smooth_scroll_delta = Vec2::ZERO);
            }
        }
        if response.clicked() || response.drag_started() {
            response.request_focus();
        }
        if response.has_focus() {
            lock_arrows(ui, response.id);
            let (up, down) = ui.input(|i| {
                (
                    i.key_pressed(egui::Key::ArrowUp) || i.key_pressed(egui::Key::ArrowRight),
                    i.key_pressed(egui::Key::ArrowDown) || i.key_pressed(egui::Key::ArrowLeft),
                )
            });
            if up || down {
                v = (v + KEY_STEP * (f32::from(u8::from(up)) - f32::from(u8::from(down))))
                    .clamp(0.0, 1.0);
                turned = true;
            }
        }
        let mut now = f64::from(v);
        if response.double_clicked() {
            now = self.default;
            turned = true;
        }
        if turned && now != before {
            *self.value = now;
            response.mark_changed();
        }
        let shown = self.value.clamp(0.0, 1.0) as f32;
        if ui.is_rect_visible(rect) {
            paint(ui, rect, shown, &response);
        }
        let label = self.label;
        response.widget_info(|| egui::WidgetInfo::slider(ui.is_enabled(), f64::from(shown), label));
        let hand =
            if response.dragged() { egui::CursorIcon::Grabbing } else { egui::CursorIcon::Grab };
        response.on_hover_cursor(hand)
    }
}

/// The knob's materials, the same on either ground as a real knob's: dark brown bakelite lit
/// from the upper left, and the cream of its inlay.
pub(crate) const BAKELITE: Color32 = Color32::from_rgb(34, 26, 22);
pub(crate) const BAKELITE_LIT: Color32 = Color32::from_rgb(118, 98, 84);
pub(crate) const CREAM: Color32 = Color32::from_rgb(0xee, 0xe4, 0xc8);

/// The light's direction on screen (y down): from the upper left.
pub(crate) const LIGHT: Vec2 =
    Vec2::new(-std::f32::consts::FRAC_1_SQRT_2, -std::f32::consts::FRAC_1_SQRT_2);

pub(crate) fn mix(a: Color32, b: Color32, t: f32) -> Color32 {
    a.lerp_to_gamma(b, t.clamp(0.0, 1.0))
}

/// A filled outline (`rim`, in order) of `material` (shade, lit) shaded by its outward normal
/// against the light, its middle `mid`: a fan of triangles from `centre`, so the shading runs
/// smoothly round it.
pub(crate) fn molded(
    p: &egui::Painter,
    centre: Pos2,
    rim: &[(Pos2, Vec2)],
    mid: Color32,
    material: [Color32; 2],
    fade: impl Fn(Color32) -> Color32,
) {
    let mut m = egui::Mesh::default();
    m.colored_vertex(centre, fade(mid));
    for &(q, n) in rim {
        let lit = n.normalized().dot(LIGHT).max(0.0);
        m.colored_vertex(q, fade(mix(material[0], material[1], 0.15 + 0.7 * lit)));
    }
    let k = rim.len() as u32;
    for i in 0..k {
        m.add_triangle(0, 1 + i, 1 + (i + 1) % k);
    }
    p.add(egui::Shape::mesh(m));
}

/// The outline of a circle of `radius` about `c`, each point with its outward normal.
pub(crate) fn round(c: Pos2, radius: f32) -> Vec<(Pos2, Vec2)> {
    (0..96)
        .map(|k| {
            let t = 2.0 * PI * k as f32 / 96.0;
            let n = Vec2::new(t.sin(), -t.cos());
            (c + radius * n, n)
        })
        .collect()
}

/// The outline of a chicken-head pointer about `c`, pointing at `a` (clockwise from up): a round
/// back of radius `back` and a tip `reach` out, joined by their common tangents; each point with
/// its outward normal.
fn chicken_head(c: Pos2, a: f32, back: f32, reach: f32, tip: f32) -> Vec<(Pos2, Vec2)> {
    let d = Vec2::new(a.sin(), -a.cos());
    let q = Vec2::new(-d.y, d.x);
    let phi = ((back - tip) / reach).clamp(-1.0, 1.0).asin();
    let edge = 0.5 * PI - phi;
    let tip_c = c + reach * d;
    let dir = |t: f32| t.cos() * d + t.sin() * q;
    let mut out = Vec::new();
    // The tip's arc, from one tangent round the front to the other, then the back's.
    for k in 0..=12 {
        let t = -edge + 2.0 * edge * k as f32 / 12.0;
        out.push((tip_c + tip * dir(t), dir(t)));
    }
    for k in 1..48 {
        let t = edge + (2.0 * PI - 2.0 * edge) * k as f32 / 48.0;
        out.push((c + back * dir(t), dir(t)));
    }
    out
}

/// The dial and the knob for amount `v`: a wedge that widens from none to full, filled up to
/// the pointer, and a chicken-head knob with a cream inlay, on a round bakelite base.
fn paint(ui: &Ui, rect: Rect, v: f32, response: &Response) {
    let p = ui.painter();
    let pal = crate::theme::of(ui);
    let dark = ui.visuals().dark_mode;
    let fade = |c: Color32| if ui.is_enabled() { c } else { c.gamma_multiply(0.45) };
    let c = rect.center();
    let r = 0.5 * rect.width();
    let now = angle(v);

    // The wedge: no numbers, no ticks, only more toward the right. Its inner edge is a circle
    // and its width grows along the sweep; the part up to the pointer is filled.
    let inner = 0.80 * r;
    let strip = |upto: f32, ink: Color32| {
        let mut m = egui::Mesh::default();
        let steps = 72;
        for k in 0..=steps {
            let t = upto * k as f32 / steps as f32;
            let a = angle(t);
            let w = r * (0.015 + 0.13 * t);
            m.colored_vertex(at(c, a, inner), fade(ink));
            m.colored_vertex(at(c, a, inner + w), fade(ink));
            let n = m.vertices.len() as u32;
            if n >= 4 {
                m.add_triangle(n - 4, n - 3, n - 2);
                m.add_triangle(n - 3, n - 1, n - 2);
            }
        }
        egui::Shape::mesh(m)
    };
    p.add(strip(1.0, pal.line));
    if v > 0.0 {
        p.add(strip(v, pal.text_dim));
    }

    // The base: a round bakelite disc with its shadow.
    let base = 0.46 * r;
    let shadow = Color32::from_black_alpha(if dark { 140 } else { 60 });
    p.circle_filled(c + Vec2::new(0.03 * r, 0.07 * r), 1.02 * base, fade(shadow));
    let bakelite = [BAKELITE, BAKELITE_LIT];
    molded(p, c, &round(c, base), mix(BAKELITE, BAKELITE_LIT, 0.12), bakelite, fade);

    // The pointer: a chicken head over the base, its own shadow first.
    let head = chicken_head(c, now, 0.30 * r, 0.62 * r, 0.06 * r);
    let shade: Vec<Pos2> = head.iter().map(|(q, _)| *q + Vec2::new(0.02 * r, 0.05 * r)).collect();
    let mut sm = egui::Mesh::default();
    sm.colored_vertex(c + Vec2::new(0.02 * r, 0.05 * r), fade(Color32::from_black_alpha(90)));
    for q in &shade {
        sm.colored_vertex(*q, fade(Color32::from_black_alpha(90)));
    }
    let k = shade.len() as u32;
    for i in 0..k {
        sm.add_triangle(0, 1 + i, 1 + (i + 1) % k);
    }
    p.add(egui::Shape::mesh(sm));
    molded(p, c, &head, mix(BAKELITE, BAKELITE_LIT, 0.25), bakelite, fade);
    // A soft sheen on its upper side.
    p.circle_filled(c + 0.08 * r * LIGHT, 0.14 * r, fade(Color32::from_white_alpha(10)));
    // The inlay along the pointer.
    p.line_segment(
        [at(c, now, 0.12 * r), at(c, now, 0.58 * r)],
        Stroke::new((0.035 * r).max(2.0), fade(CREAM)),
    );
    if response.has_focus() || response.dragged() {
        p.circle_stroke(c, base + 0.05 * r, Stroke::new(1.5, pal.accent_fill));
    }
}

#[cfg(test)]
#[path = "tests/knob.rs"]
mod tests;
