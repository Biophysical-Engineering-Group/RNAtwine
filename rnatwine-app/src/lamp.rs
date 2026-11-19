//! The Camera window's lighting panel ([`ViewLight`]): a lamp dial for where the light comes
//! from, three small knobs ([`crate::knob`]) for the fill, rim and outline of the ground in use,
//! and a push-button back to the defaults, all in the knob's 1950s bakelite.
//!
//! The dial is an ivory ball lit as the model is (`raster::shade`). Its brass lamp stands where
//! the light's direction meets the ball: round the dial is the azimuth, and the lamp sits
//! cos(elevation) of the radius out, at the rim for a grazing light and in the middle head-on.
//!
//! Long-form notes: docs/app.md

use egui::{Align2, Color32, Pos2, Rect, Response, Sense, Stroke, TextStyle, Ui, Vec2, Widget};

use crate::knob::{self, Knob, BAKELITE, BAKELITE_LIT, CREAM};
use crate::theme::{self, ViewLight};

/// The lamp dial's diameter, a knob's and the push-button's, points.
pub const DIAL_PT: f32 = 136.0;
pub const KNOB_PT: f32 = 60.0;
pub const BUTTON_PT: f32 = 26.0;

/// The room under a knob or the push-button for its name, and between the dial and the knobs,
/// points.
const NAME_H: f32 = 18.0;
const ROW_GAP: f32 = 4.0;

/// The panel's height, points.
pub const PANEL_H: f32 = DIAL_PT + ROW_GAP + KNOB_PT + NAME_H;

/// The bezel's radius, the ball's in it and the lamp's, as shares of the dial's diameter.
const BEZEL: f32 = 0.48;
const BALL: f32 = 0.385;
const LAMP: f32 = 0.062;

/// The ball's ivory, in the shading's terms (its output is shown as it is), and the bulb's.
const IVORY: [f32; 3] = [0.90, 0.86, 0.76];
const BULB: Color32 = Color32::from_rgb(0xff, 0xf4, 0xd6);

/// Brass in shade and lit: the lamp's ring.
const BRASS: [Color32; 2] =
    [Color32::from_rgb(0x6a, 0x4e, 0x1c), Color32::from_rgb(0xec, 0xcc, 0x7a)];

/// Nearer the middle than this (radii of the ball), every azimuth is the same light.
const MIDDLE: f32 = 1e-4;

/// Where the lamp stands for a light from `azimuth_deg` round and `elevation_deg` up: where the
/// light's direction meets a unit ball seen face on, x to the right and y down.
#[must_use]
pub fn spot(azimuth_deg: f32, elevation_deg: f32) -> Vec2 {
    let (a, e) = (azimuth_deg.to_radians(), elevation_deg.clamp(0.0, 90.0).to_radians());
    e.cos() * Vec2::new(a.cos(), -a.sin())
}

/// The light whose lamp stands at `at` (radii of the ball, y down), held to the ball: azimuth
/// and elevation, degrees. In the middle the azimuth stays `azimuth_deg`.
#[must_use]
pub fn aimed(at: Vec2, azimuth_deg: f32) -> (f32, f32) {
    let r = at.length();
    let azimuth = if r > MIDDLE { (-at.y).atan2(at.x).to_degrees() } else { azimuth_deg };
    (azimuth, r.min(1.0).acos().to_degrees())
}

/// The light after its lamp is moved `by` radii of the ball on screen.
#[must_use]
pub fn moved(azimuth_deg: f32, elevation_deg: f32, by: Vec2) -> (f32, f32) {
    aimed(spot(azimuth_deg, elevation_deg) + by, azimuth_deg)
}

/// The azimuth after a scroll of `delta` points (egui's sign: up is positive y): the wheel up
/// turns the lamp clockwise, as it turns a knob up, once round in `knob::SCROLL_FULL_PT`.
#[must_use]
pub fn scrolled(azimuth_deg: f32, delta: Vec2) -> f32 {
    wrapped(azimuth_deg - 360.0 * (delta.y + delta.x) / knob::SCROLL_FULL_PT)
}

/// `deg` brought within -180..180.
fn wrapped(deg: f32) -> f32 {
    (deg + 180.0).rem_euclid(360.0) - 180.0
}

/// Where the panel's parts stand in its rect: the dial centred at the top with the push-button
/// in the room at its lower right, and the fill, rim and outline knobs in a row under it.
#[derive(Debug, Clone, Copy)]
pub struct Layout {
    pub dial: Rect,
    /// The push-button; its name stands under it, inside the dial's row.
    pub button: Rect,
    /// Fill, rim and outline, left to right, each name under its knob.
    pub knobs: [Rect; 3],
}

impl Layout {
    /// The parts of a panel over `rect`, [`PANEL_H`] high.
    #[must_use]
    pub fn new(rect: Rect) -> Self {
        let dial_c = Pos2::new(rect.center().x, rect.top() + 0.5 * DIAL_PT);
        let dial = Rect::from_center_size(dial_c, Vec2::splat(DIAL_PT));
        let button_c = Pos2::new(
            0.5 * (dial.right() + rect.right()),
            dial.bottom() - NAME_H - 0.5 * BUTTON_PT,
        );
        let button = Rect::from_center_size(button_c, Vec2::splat(BUTTON_PT));
        let y = dial.bottom() + ROW_GAP + 0.5 * KNOB_PT;
        let knobs = [1.0, 3.0, 5.0].map(|k: f32| {
            let c = Pos2::new(rect.left() + rect.width() * k / 6.0, y);
            Rect::from_center_size(c, Vec2::splat(KNOB_PT))
        });
        Self { dial, button, knobs }
    }
}

/// The lighting panel, `width` points wide and [`PANEL_H`] high: the direction is shared, the
/// knobs set the terms of the ground `ui` is drawn on. Marked changed when the light changed.
pub fn panel(ui: &mut Ui, light: &mut ViewLight, width: f32) -> Response {
    let before = *light;
    let dark = ui.visuals().dark_mode;
    let (rect, mut response) = ui.allocate_exact_size(Vec2::new(width, PANEL_H), Sense::hover());
    let at = Layout::new(rect);
    let names = TextStyle::Small.resolve(ui.style());
    let ink = theme::of(ui).text_dim;
    let ink = if ui.is_enabled() { ink } else { ink.gamma_multiply(0.45) };
    let name = |ui: &Ui, under: Rect, text: &str| {
        let foot = Pos2::new(under.center().x, under.bottom() + 1.0);
        ui.painter().text(foot, Align2::CENTER_TOP, text, names.clone(), ink);
    };

    // The tooltip shows the values this frame began with; the next frame shows a change.
    let (a, e) = (light.azimuth_deg, light.elevation_deg);
    let _ = ui
        .put(at.dial, Dial::new(light, DIAL_PT))
        .on_hover_text(format!("azimuth {a:.0}\u{b0}, elevation {e:.0}\u{b0}"));

    let ground = theme::for_dark(dark).model_light;
    let side = if dark { "dark" } else { "light" };
    let t = light.terms_mut(dark);
    let knobs: [(&mut f32, f32, &str, &'static str, &str); 3] = [
        (
            &mut t.ambient,
            ground.ambient,
            "fill",
            "shadow fill",
            "light reaching the side turned away",
        ),
        (&mut t.rim, ground.rim, "rim", "rim light", "light added at the outline"),
        (&mut t.edge, ground.edge, "outline", "outline darkening", "darkening of the outline"),
    ];
    for (place, (value, default, word, label, means)) in at.knobs.into_iter().zip(knobs) {
        // The knob turns an f64; the term is written back only when it was turned, so a
        // frame that only looked does not round it.
        let mut v = f64::from(*value);
        let r = ui.put(place, Knob::new(&mut v, KNOB_PT, f64::from(default), label));
        if r.changed() {
            *value = v as f32;
        }
        let _ = r.on_hover_text(format!("{word} {:.2} on the {side} ground: {means}", *value));
        name(ui, place, word);
    }

    let pressed = ui.put(at.button, PushButton { diameter: BUTTON_PT });
    if pressed.on_hover_text("Default lighting, both grounds").clicked() {
        *light = ViewLight::default();
    }
    name(ui, at.button, "reset");

    if *light != before {
        response.mark_changed();
    }
    response
}

/// The lamp dial over `light`'s direction, `diameter` points across. The lamp follows a drag,
/// the wheel turns it round, the arrow keys nudge it once clicked, and a double click sets the
/// direction back to the default.
pub struct Dial<'a> {
    light: &'a mut ViewLight,
    diameter: f32,
}

impl<'a> Dial<'a> {
    /// The dial over `light`'s direction, `diameter` points across.
    pub fn new(light: &'a mut ViewLight, diameter: f32) -> Self {
        Self { light, diameter }
    }
}

impl Widget for Dial<'_> {
    fn ui(self, ui: &mut Ui) -> Response {
        let (rect, mut response) =
            ui.allocate_exact_size(Vec2::splat(self.diameter), Sense::click_and_drag());
        let ball = BALL * rect.width();
        let before = (self.light.azimuth_deg, self.light.elevation_deg);
        let mut now = before;
        // Written back only when an input moved it, as the knob does.
        let mut turned = false;
        // A drag moves the lamp as far as the pointer moved, in radii of the ball, so a lamp
        // that was grabbed stays under the pointer until the rim holds it.
        if response.dragged() && response.drag_delta() != Vec2::ZERO {
            now = moved(now.0, now.1, response.drag_delta() / ball);
            turned = true;
        }
        if response.hovered() && ui.is_enabled() {
            let s = ui.input(|i| i.smooth_scroll_delta);
            if s != Vec2::ZERO {
                now.0 = scrolled(now.0, s);
                turned = true;
                // Turning the lamp does not scroll the window under it too.
                ui.input_mut(|i| i.smooth_scroll_delta = Vec2::ZERO);
            }
        }
        if response.clicked() || response.drag_started() {
            response.request_focus();
        }
        if response.has_focus() {
            // The arrows move the lamp on screen, as a drag does: up is up, not "more".
            knob::lock_arrows(ui, response.id);
            let by = ui.input(|i| {
                let k = |key| f32::from(u8::from(i.key_pressed(key)));
                Vec2::new(
                    k(egui::Key::ArrowRight) - k(egui::Key::ArrowLeft),
                    k(egui::Key::ArrowDown) - k(egui::Key::ArrowUp),
                )
            });
            if by != Vec2::ZERO {
                now = moved(now.0, now.1, knob::KEY_STEP * by);
                turned = true;
            }
        }
        if response.double_clicked() {
            let d = ViewLight::default();
            now = (d.azimuth_deg, d.elevation_deg);
            turned = true;
        }
        if turned && now != before {
            (self.light.azimuth_deg, self.light.elevation_deg) = now;
            response.mark_changed();
        }
        if ui.is_rect_visible(rect) {
            paint_dial(ui, rect, self.light, &response);
        }
        let enabled = ui.is_enabled();
        response.widget_info(|| {
            egui::WidgetInfo::labeled(egui::WidgetType::Other, enabled, "light direction")
        });
        let hand =
            if response.dragged() { egui::CursorIcon::Grabbing } else { egui::CursorIcon::Grab };
        response.on_hover_cursor(hand)
    }
}

/// A round bakelite push-button, `diameter` points across: it sinks while pressed.
struct PushButton {
    diameter: f32,
}

impl Widget for PushButton {
    fn ui(self, ui: &mut Ui) -> Response {
        let (rect, response) = ui.allocate_exact_size(Vec2::splat(self.diameter), Sense::click());
        if ui.is_rect_visible(rect) {
            paint_button(ui, rect, &response);
        }
        let enabled = ui.is_enabled();
        response.widget_info(|| {
            egui::WidgetInfo::labeled(egui::WidgetType::Button, enabled, "reset lighting")
        });
        response.on_hover_cursor(egui::CursorIcon::PointingHand)
    }
}

/// Dim a colour for a disabled control, as the knob does.
fn faded(ui: &Ui) -> impl Fn(Color32) -> Color32 + Copy {
    let on = ui.is_enabled();
    move |c: Color32| if on { c } else { c.gamma_multiply(0.45) }
}

/// The dial: a bakelite bezel with its shadow, the ball set into it and lit as the model is on
/// this ground, and the lamp on the ball.
fn paint_dial(ui: &Ui, rect: Rect, light: &ViewLight, response: &Response) {
    let p = ui.painter();
    let dark = ui.visuals().dark_mode;
    let fade = faded(ui);
    let c = rect.center();
    let (r, ball) = (BEZEL * rect.width(), BALL * rect.width());

    let shadow = Color32::from_black_alpha(if dark { 140 } else { 60 });
    p.circle_filled(c + Vec2::new(0.02 * r, 0.05 * r), r, fade(shadow));
    let bakelite = [BAKELITE, BAKELITE_LIT];
    knob::molded(p, c, &knob::round(c, r), knob::mix(BAKELITE, BAKELITE_LIT, 0.12), bakelite, fade);
    // The bezel's inner wall, lit on the far side from its outer edge, so the ball sits low.
    let wall = 0.07 * r;
    let mut m = egui::Mesh::default();
    for (q, n) in knob::round(c, ball) {
        let lit = (-n).dot(knob::LIGHT).max(0.0);
        let col = fade(knob::mix(BAKELITE, BAKELITE_LIT, 0.1 + 0.6 * lit));
        m.colored_vertex(q, col);
        m.colored_vertex(q + wall * n, col);
    }
    let k = m.vertices.len() as u32;
    for i in (0..k).step_by(2) {
        let (a, b, c2, d) = (i, i + 1, (i + 2) % k, (i + 3) % k);
        m.add_triangle(a, b, c2);
        m.add_triangle(b, d, c2);
    }
    p.add(egui::Shape::mesh(m));

    paint_ball(p, c, ball, light, dark, fade);
    // A dark lip where ball and bezel meet hides the mesh's stepped outline.
    p.circle_stroke(c, ball, Stroke::new(1.5, fade(Color32::from_black_alpha(150))));

    let lamp = c + ball * spot(light.azimuth_deg, light.elevation_deg);
    paint_lamp(p, lamp, LAMP * rect.width(), fade);

    if response.has_focus() || response.dragged() {
        p.circle_stroke(c, r + 2.5, Stroke::new(1.5, theme::of(ui).accent_fill));
    }
}

/// The ball of radius `radius` about `c`, lit as the view's shader lights the model on this
/// ground: a mesh of rings, closer together toward the outline where the rim and the outline's
/// darkening change fastest.
fn paint_ball(
    p: &egui::Painter,
    c: Pos2,
    radius: f32,
    light: &ViewLight,
    dark: bool,
    fade: impl Fn(Color32) -> Color32,
) {
    const RINGS: u32 = 22;
    // Odd, and no vertex in the middle: the middle then lies on no edge or corner that several
    // triangles share, where a rasteriser that rounds (the shell pictures') can drop a pixel.
    const SEGS: u32 = 73;
    let t = if dark { light.dark } else { light.light };
    let params = [t.ambient, t.rim, t.edge, 0.0];
    let l = light.dir();
    // A point `u` of the disc (y down) is the ball's normal (x, -y, z) in view space (y up, z
    // toward the viewer), seen along -z, as the shader sees a sphere face on.
    let lit = |u: Vec2| {
        let z = (1.0 - u.length_sq()).max(0.0).sqrt();
        let s = crate::raster::shade(IVORY, [u.x, -u.y, z], [0.0, 0.0, -1.0], l, params);
        let [r, g, b] = s.map(|v| (v.clamp(0.0, 1.0) * 255.0 + 0.5) as u8);
        fade(Color32::from_rgb(r, g, b))
    };
    let mut m = egui::Mesh::default();
    for i in 1..=RINGS {
        let rho = (0.5 * std::f32::consts::PI * i as f32 / RINGS as f32).sin();
        for j in 0..SEGS {
            let a = std::f32::consts::TAU * j as f32 / SEGS as f32;
            let u = rho * Vec2::new(a.cos(), a.sin());
            m.colored_vertex(c + radius * u, lit(u));
        }
    }
    // The first ring's polygon, fanned from its first corner, then a band between each two rings.
    for j in 1..SEGS - 1 {
        m.add_triangle(0, j, j + 1);
    }
    for i in 1..RINGS {
        let (inner, outer) = ((i - 1) * SEGS, i * SEGS);
        for j in 0..SEGS {
            let j1 = (j + 1) % SEGS;
            m.add_triangle(inner + j, inner + j1, outer + j);
            m.add_triangle(inner + j1, outer + j1, outer + j);
        }
    }
    p.add(egui::Shape::mesh(m));
}

/// The lamp at `at`, of radius `r`: a warm glow, its shadow, a brass ring and the bulb.
fn paint_lamp(p: &egui::Painter, at: Pos2, r: f32, fade: impl Fn(Color32) -> Color32) {
    // Three soft discs stand in for the glow's falloff.
    for (k, alpha) in [(2.4, 14), (1.9, 20), (1.5, 28)] {
        p.circle_filled(at, k * r, fade(Color32::from_rgba_unmultiplied(255, 226, 150, alpha)));
    }
    p.circle_filled(
        at + Vec2::new(0.15 * r, 0.35 * r),
        1.05 * r,
        fade(Color32::from_black_alpha(120)),
    );
    knob::molded(p, at, &knob::round(at, r), knob::mix(BRASS[0], BRASS[1], 0.45), BRASS, &fade);
    p.circle_stroke(at, r, Stroke::new(1.0, fade(Color32::from_black_alpha(170))));
    p.circle_filled(at, 0.55 * r, fade(BULB));
    p.circle_filled(at + 0.22 * r * knob::LIGHT, 0.18 * r, fade(Color32::WHITE));
}

/// The push-button: a bakelite cap in a collar with a cream ring inlaid, raised on its shadow,
/// or sunk and darker while pressed.
fn paint_button(ui: &Ui, rect: Rect, response: &Response) {
    let p = ui.painter();
    let dark = ui.visuals().dark_mode;
    let fade = faded(ui);
    let pressed = response.is_pointer_button_down_on();
    let rest = rect.center();
    let r = 0.5 * rect.width() - 1.0;
    let shadow = Color32::from_black_alpha(if dark { 140 } else { 60 });
    p.circle_filled(rest + Vec2::new(0.04 * r, 0.10 * r), r, fade(shadow));
    // The collar stays put; the cap in it moves down and loses its highlight when pressed.
    p.circle_filled(rest, r, fade(BAKELITE));
    let (c, cap) = if pressed { (rest + Vec2::new(0.0, 1.0), 0.80 * r) } else { (rest, 0.84 * r) };
    let lit = if pressed { knob::mix(BAKELITE, BAKELITE_LIT, 0.55) } else { BAKELITE_LIT };
    knob::molded(p, c, &knob::round(c, cap), knob::mix(BAKELITE, lit, 0.2), [BAKELITE, lit], fade);
    if response.hovered() && !pressed {
        p.circle_filled(c + 0.2 * r * knob::LIGHT, 0.4 * r, fade(Color32::from_white_alpha(14)));
    }
    p.circle_stroke(c, 0.42 * r, Stroke::new(1.5, fade(CREAM)));
    if response.has_focus() {
        p.circle_stroke(rest, r + 2.0, Stroke::new(1.5, theme::of(ui).accent_fill));
    }
}

#[cfg(test)]
#[path = "tests/lamp.rs"]
mod tests;
