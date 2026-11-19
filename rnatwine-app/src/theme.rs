//! The app's colours and widget style, in one place: a dark and a light palette (sapphire and
//! honey pine on slate, and on paper), installed into egui once at start. Text colours differ
//! from the fills of the same hue so that every text pair meets WCAG AA (4.5 to 1); the tests
//! hold that. Colours of the model itself are `rnatwine_run::colour`'s.
//!
//! Long-form notes: docs/app.md

use egui::{Color32, CornerRadius, FontId, Stroke, TextStyle};

/// One mode's colours.
#[derive(Debug)]
pub struct Palette {
    /// Behind the 3D view.
    pub window: Color32,
    /// Side and top panels.
    pub panel: Color32,
    /// Buttons, bubbles, popups.
    pub raised: Color32,
    pub line: Color32,
    pub text: Color32,
    /// Emphasised text: table headings, a pressed button's label.
    pub text_strong: Color32,
    pub text_dim: Color32,
    /// Sapphire as a fill, the text on it, and sapphire as text on the three grounds.
    pub accent_fill: Color32,
    pub on_accent: Color32,
    pub accent_text: Color32,
    /// Honey pine as a fill and the text on it: the step that is on, Save with runs unsaved,
    /// a loop that joins, the bullets of the headings.
    pub wood_fill: Color32,
    pub on_wood: Color32,
    /// Sand gold as text on the three grounds: the caution colour.
    pub gold_text: Color32,
    /// Alerts, in rust: as a fill (white text on it) and as text on the three grounds.
    pub alert_fill: Color32,
    pub alert_text: Color32,
    /// How the model is lit on this ground: on paper the side turned from the light is
    /// brighter and the outline is darkened rather than lit ([`crate::render::Lighting`]).
    pub model_light: crate::render::Lighting,
    /// How far the model's palest colors are deepened on this ground
    /// ([`crate::build_draw::deepened`]): they are chosen against the dark ground, and pale
    /// grays and straw would wash out on paper. Saturated colors are left alone.
    pub model_deepen: f32,
    /// The selection's ring over the view, and the partner's.
    pub select_ring: Color32,
    pub partner_ring: Color32,
}

const fn rgb(hex: u32) -> Color32 {
    Color32::from_rgb((hex >> 16) as u8, (hex >> 8) as u8, hex as u8)
}

pub const DARK: Palette = Palette {
    window: rgb(0x15_19_1e),
    panel: rgb(0x1b_20_27),
    raised: rgb(0x24_2b_34),
    line: rgb(0x36_40_4b),
    text: rgb(0xe7_e9_ec),
    text_strong: rgb(0xff_ff_ff),
    text_dim: rgb(0xa3_ad_b8),
    accent_fill: rgb(0x2a_6e_b1),
    on_accent: rgb(0xff_ff_ff),
    accent_text: rgb(0x75_b0_ea),
    wood_fill: rgb(0xd1_a8_6a),
    on_wood: rgb(0x23_1c_12),
    gold_text: rgb(0xe6_b6_42),
    alert_fill: rgb(0x9c_4a_2a),
    alert_text: rgb(0xe8_8a_66),
    model_light: crate::render::Lighting::DARK_GROUND,
    model_deepen: 0.0,
    select_ring: rgb(0xff_d0_2e),
    partner_ring: rgb(0x33_cc_ff),
};

pub const LIGHT: Palette = Palette {
    window: rgb(0xf4_f2_ee),
    panel: rgb(0xfa_f9_f6),
    raised: rgb(0xff_ff_ff),
    line: rgb(0xd8_d3_c8),
    text: rgb(0x1e_23_29),
    text_strong: rgb(0x00_00_00),
    text_dim: rgb(0x59_62_6d),
    accent_fill: rgb(0x02_60_b2),
    on_accent: rgb(0xff_ff_ff),
    accent_text: rgb(0x10_56_98),
    wood_fill: rgb(0xc9_9c_5c),
    on_wood: rgb(0x23_1c_12),
    gold_text: rgb(0x7e_5d_07),
    alert_fill: rgb(0x9c_4a_2a),
    alert_text: rgb(0x8c_3b_1e),
    model_light: crate::render::Lighting::LIGHT_GROUND,
    model_deepen: 0.32,
    select_ring: rgb(0xd9_8e_00),
    partner_ring: rgb(0x00_86_c8),
};

/// The palette of a mode.
#[must_use]
pub fn for_dark(dark: bool) -> &'static Palette {
    if dark {
        &DARK
    } else {
        &LIGHT
    }
}

/// The palette this `ui` is drawn in.
#[must_use]
pub fn of(ui: &egui::Ui) -> &'static Palette {
    for_dark(ui.visuals().dark_mode)
}

/// Text that says all is well: ready, formed, in tolerance.
#[must_use]
pub fn good(ui: &egui::Ui) -> Color32 {
    of(ui).accent_text
}

/// Text that asks for a look: a caveat, a setting off the adopted path.
#[must_use]
pub fn warn(ui: &egui::Ui) -> Color32 {
    of(ui).gold_text
}

/// Text that reports a failure.
#[must_use]
pub fn alert(ui: &egui::Ui) -> Color32 {
    of(ui).alert_text
}

fn style(s: &mut egui::Style, p: &Palette) {
    let v = &mut s.visuals;
    v.panel_fill = p.panel;
    v.window_fill = p.raised;
    v.window_stroke = Stroke::new(1.0, p.line);
    v.extreme_bg_color = p.window;
    v.faint_bg_color = p.raised;
    v.code_bg_color = p.raised;
    v.hyperlink_color = p.accent_text;
    v.warn_fg_color = p.gold_text;
    v.error_fg_color = p.alert_text;
    v.selection.bg_fill = p.accent_fill;
    v.selection.stroke = Stroke::new(1.0, p.on_accent);
    v.window_corner_radius = CornerRadius::same(12);
    v.menu_corner_radius = CornerRadius::same(10);
    v.slider_trailing_fill = true;
    let round = CornerRadius::same(RADIUS);
    let w = &mut v.widgets;
    w.noninteractive.bg_fill = p.panel;
    w.noninteractive.weak_bg_fill = p.panel;
    w.noninteractive.bg_stroke = Stroke::new(1.0, p.line);
    w.noninteractive.fg_stroke = Stroke::new(1.0, p.text);
    for (state, edge) in
        [(&mut w.inactive, p.line), (&mut w.hovered, p.accent_text), (&mut w.open, p.line)]
    {
        // Buttons take the weak fill; slider rails and checkbox wells take this one, which
        // has to show against a window (the raised colour).
        state.bg_fill = p.line;
        state.weak_bg_fill = p.raised;
        state.bg_stroke = Stroke::new(1.0, edge);
        state.fg_stroke = Stroke::new(1.0, p.text);
    }
    // egui takes its emphasised-text colour from the pressed state's text.
    w.active.bg_fill = p.raised;
    w.active.weak_bg_fill = p.raised;
    w.active.bg_stroke = Stroke::new(1.5, p.accent_text);
    w.active.fg_stroke = Stroke::new(1.5, p.text_strong);
    for state in
        [&mut w.noninteractive, &mut w.inactive, &mut w.hovered, &mut w.active, &mut w.open]
    {
        state.corner_radius = round;
    }
    // Sized to be read and hit without effort: body text at 16 points, controls 32 high.
    s.spacing.item_spacing = egui::vec2(8.0, 6.0);
    s.spacing.button_padding = egui::vec2(12.0, 6.0);
    s.spacing.interact_size = egui::vec2(48.0, CONTROL_H);
    s.spacing.icon_width = 20.0;
    s.spacing.icon_width_inner = 12.0;
    s.spacing.icon_spacing = 8.0;
    s.spacing.slider_width = 150.0;
    s.spacing.slider_rail_height = 6.0;
    s.spacing.combo_width = 120.0;
    s.spacing.indent = 20.0;
    s.spacing.window_margin = egui::Margin::same(14);
    s.spacing.menu_margin = egui::Margin::same(10);
    s.spacing.scroll.bar_width = 10.0;
    for (text, size) in [
        (TextStyle::Body, 16.0),
        (TextStyle::Button, 16.0),
        (TextStyle::Heading, 20.0),
        (TextStyle::Small, 13.0),
    ] {
        s.text_styles.insert(text, FontId::proportional(size));
    }
    s.text_styles.insert(TextStyle::Monospace, FontId::monospace(14.5));
}

/// The height of a control, points.
pub const CONTROL_H: f32 = 32.0;

/// The corner radius of a control, points: with controls [`CONTROL_H`] high, a pill.
pub const RADIUS: u8 = 16;

/// The rail's ground and the text on it: brushed graphite at its top and at its foot, in
/// both modes, and white.
#[must_use]
pub fn rail_ground() -> ([Color32; 2], Color32) {
    ([rgb(0x33_39_41), rgb(0x17_1a_1f)], rgb(0xff_ff_ff))
}

/// Paint the rail's ground over `rect`: one even run from its top to its foot, as brushed
/// metal lit from above, with a fine line down its right edge.
pub fn paint_rail(p: &egui::Painter, rect: egui::Rect, ground: [Color32; 2]) {
    let mut mesh = egui::Mesh::default();
    for (y, c) in [rect.top(), rect.bottom()].into_iter().zip(ground) {
        mesh.colored_vertex(egui::pos2(rect.left(), y), c);
        mesh.colored_vertex(egui::pos2(rect.right(), y), c);
    }
    mesh.indices.extend([0, 1, 2, 2, 1, 3]);
    p.add(egui::Shape::mesh(mesh));
    let edge = egui::Rect::from_min_max(egui::pos2(rect.right() - 1.0, rect.top()), rect.max);
    p.rect_filled(edge, 0.0, Color32::from_black_alpha(70));
}

/// One step of the rail: its number in a large disc and its name under it, in `ink` on the
/// rail's ground. The step that is `on` is a disc of honey pine.
pub fn step_tile(
    ui: &mut egui::Ui,
    n: usize,
    name: &str,
    on: bool,
    ink: Color32,
) -> egui::Response {
    let pal = of(ui);
    let enabled = ui.is_enabled();
    let ink = if enabled { ink } else { ink.gamma_multiply(0.45) };
    let (rect, resp) = ui.allocate_exact_size(egui::vec2(104.0, STEP_H), egui::Sense::click());
    let p = ui.painter();
    if resp.hovered() && enabled && !on {
        p.rect_filled(rect, 16.0, ink.gamma_multiply(0.12));
    }
    let centre = egui::pos2(rect.center().x, rect.top() + 24.0);
    let digits = FontId::proportional(20.0);
    if on {
        let (fill, on_fill) = (pal.wood_fill, pal.on_wood);
        p.circle_filled(centre, 22.0, fill);
        p.text(centre, egui::Align2::CENTER_CENTER, n, digits, on_fill);
    } else {
        p.circle_stroke(centre, 20.0, Stroke::new(2.0, ink));
        p.text(centre, egui::Align2::CENTER_CENTER, n, digits, ink);
    }
    let below = egui::pos2(rect.center().x, rect.bottom() - 11.0);
    p.text(below, egui::Align2::CENTER_CENTER, name, TextStyle::Body.resolve(ui.style()), ink);
    resp
}

/// The height of a step of the rail, points.
pub const STEP_H: f32 = 72.0;

/// A one-line text field of the height of the other controls, its text in the middle.
pub fn field(edit: egui::TextEdit<'_>) -> egui::TextEdit<'_> {
    edit.min_size(egui::vec2(0.0, CONTROL_H)).vertical_align(egui::Align::Center)
}

/// The size of a button at the foot of the rail, points: all are the same.
pub const RAIL_BUTTON: [f32; 2] = [104.0, CONTROL_H];

/// The room above a section's title, points.
pub const SECTION_GAP: f32 = 6.0;

/// The radius of a section's bullet, points.
pub const BULLET_R: f32 = 4.5;

/// A section's heading: a round bullet in the wood tone and the title.
pub fn section(ui: &mut egui::Ui, title: impl Into<String>) -> egui::Response {
    let pal = of(ui);
    let title: String = title.into();
    ui.add_space(SECTION_GAP);
    let row = ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 6.0;
        let (mark, _) = ui.allocate_exact_size(egui::vec2(12.0, 22.0), egui::Sense::hover());
        ui.painter().circle_filled(mark.center(), BULLET_R, pal.wood_fill);
        ui.label(egui::RichText::new(title).heading().strong().color(pal.text_strong))
    });
    row.inner
}

/// The widest a column of a table may be for the table to fit `avail` points, its columns
/// `gap` apart and each as wide as its widest cell (`widths`) up to the bound: narrower columns
/// keep their width and wider ones wrap at it. Infinite when the table fits as it is. For
/// `egui::Grid::max_col_width`, so a side-panel table wraps instead of scrolling sideways.
#[must_use]
pub fn column_bound(avail: f32, gap: f32, widths: &[f32]) -> f32 {
    let room = avail - gap * widths.len().saturating_sub(1) as f32;
    let mut w = widths.to_vec();
    w.sort_by(f32::total_cmp);
    // Columns below index k keep their width; the rest share what is left equally.
    let mut below = 0.0;
    for (k, x) in w.iter().enumerate() {
        let bound = (room - below) / (w.len() - k) as f32;
        if bound <= *x {
            return bound.max(0.0);
        }
        below += x;
    }
    f32::INFINITY
}

/// Choices of which one is on, side by side in one well.
pub fn segmented<R>(ui: &mut egui::Ui, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    let pal = of(ui);
    egui::Frame::NONE
        .fill(pal.window)
        .stroke(Stroke::new(1.0, pal.line))
        .corner_radius(RADIUS + 3)
        .inner_margin(egui::Margin::same(3))
        .show(ui, |ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            ui.spacing_mut().interact_size.y = CONTROL_H - 6.0;
            ui.spacing_mut().button_padding.y = 3.0;
            ui.horizontal(add).inner
        })
        .inner
}

/// `u` lit for the ground of `p`.
#[must_use]
pub fn lit(u: crate::render::Uniforms, p: &Palette) -> crate::render::Uniforms {
    u.lit(p.model_light)
}

/// The view's lighting as the Camera window sets it ([`crate::lamp`]): where the light comes
/// from, and each ground's shadow fill, rim and outline, starting from the grounds' own
/// ([`Palette::model_light`]). Held for the session only.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ViewLight {
    /// Round the view axis from the right, degrees: 90 lights from above.
    pub azimuth_deg: f32,
    /// Out of the picture plane toward the viewer, degrees: 90 lights head-on.
    pub elevation_deg: f32,
    pub dark: crate::render::Lighting,
    pub light: crate::render::Lighting,
}

impl Default for ViewLight {
    fn default() -> Self {
        let [x, y, z] = crate::render::LIGHT_DIR;
        let n = (x * x + y * y + z * z).sqrt();
        Self {
            azimuth_deg: y.atan2(x).to_degrees(),
            elevation_deg: (z / n).asin().to_degrees(),
            dark: DARK.model_light,
            light: LIGHT.model_light,
        }
    }
}

impl ViewLight {
    /// The view-space direction toward the light, unit length.
    #[must_use]
    pub fn dir(&self) -> [f32; 3] {
        let (a, e) = (self.azimuth_deg.to_radians(), self.elevation_deg.to_radians());
        [e.cos() * a.cos(), e.cos() * a.sin(), e.sin()]
    }

    /// The terms of the ground in use.
    pub fn terms_mut(&mut self, dark: bool) -> &mut crate::render::Lighting {
        if dark {
            &mut self.dark
        } else {
            &mut self.light
        }
    }

    /// `u` lit this way on the dark ground or the light one.
    #[must_use]
    pub fn apply(&self, u: crate::render::Uniforms, dark: bool) -> crate::render::Uniforms {
        let mut u = u.lit(if dark { self.dark } else { self.light });
        let d = self.dir();
        u.light_dir = [d[0], d[1], d[2], 0.0];
        u
    }
}

/// The model's colors for the ground of `p`: what `opts` draws on it. True when they changed.
pub fn model_on_ground(opts: &mut crate::build_draw::ViewOptions, p: &Palette) -> bool {
    let g = egui::Rgba::from(p.window).to_array();
    let ground = [g[0], g[1], g[2]];
    let changed = opts.deepen != p.model_deepen || opts.ground != ground;
    opts.deepen = p.model_deepen;
    opts.ground = ground;
    changed
}

/// Install both modes' styles. The light / dark switch then moves between them.
pub fn install(ctx: &egui::Context) {
    ctx.style_mut_of(egui::Theme::Dark, |s| style(s, &DARK));
    ctx.style_mut_of(egui::Theme::Light, |s| style(s, &LIGHT));
}

#[cfg(test)]
#[path = "tests/theme.rs"]
mod tests;
