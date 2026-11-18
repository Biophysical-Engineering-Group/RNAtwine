//! The twine elements of the interface: the logo, whose helix turns while anything is
//! computed, and the progress bar, a twine duplex that turns and grows. Both are pictures
//! of the model's own duplex in the twine style: the logo a ring of five turns, the bar one
//! turn that repeats. Turning a straight helix about its axis moves its picture along the
//! axis, so the bar is one picture that slides. The ring stays where it is while its two
//! strands roll about the duplex axis, under fixed light, so it is a set of frames over
//! one turn of the helix.
//!
//! Long-form notes: docs/app.md

use egui::{Color32, Pos2, Rect, Vec2};

const LOGO_PNG: &[u8] = include_bytes!("../assets/logo.png");
const TILE_PNG: &[u8] = include_bytes!("../assets/twine_tile.png");
/// The ring over one turn of its helix: [`RING_FRAMES`] square frames, [`RING_COLS`] to a
/// row, the first the logo.
const RING_PNG: &[u8] = include_bytes!("../assets/twine_ring.png");
pub const RING_FRAMES: usize = 24;
pub const RING_COLS: usize = 6;

const ICON_PNG: &[u8] = include_bytes!("../assets/app_icon.png");

/// The app's icon, for the window and, where the app is run outside a bundle, the dock.
#[must_use]
pub fn app_icon() -> egui::IconData {
    let img = decode(ICON_PNG);
    let rgba = img.pixels.iter().flat_map(|p| p.to_srgba_unmultiplied()).collect();
    egui::IconData { rgba, width: img.size[0] as u32, height: img.size[1] as u32 }
}

/// Seconds for one turn of the helix in the bar.
pub const TURN_S: f64 = 1.6;
/// Seconds for one turn of the helix in the ring.
pub const RING_TURN_S: f64 = 3.2;
/// The height of the bar's helix, points, and of the well it lies in.
pub const BAR_H: f32 = 36.0;
pub const WELL_H: f32 = BAR_H + 10.0;
/// The least of the bar that is drawn, points, so that a relax just begun shows its tip.
pub const BAR_STUB: f32 = 36.0;
/// The length over which the bar's tip fades out, points.
pub const BAR_FADE: f32 = 14.0;

/// The turn of the helix at `time` seconds, 0 to 1: one turn every [`TURN_S`].
#[must_use]
pub fn turn_at(time: f64) -> f32 {
    (time / TURN_S).rem_euclid(1.0) as f32
}

/// The turn the ring's helix is at, 0 to 1, `since` seconds after it began to turn, having
/// been let go `ended` seconds after it began (None while it is still wanted): it turns
/// from the logo and, once let go, on to the end of the turn it is in, so that it comes to
/// rest as the logo. None once at rest.
#[must_use]
pub fn ring_turn(since: f64, ended: Option<f64>) -> Option<f32> {
    let rest = ended.map(|e| (e / RING_TURN_S).ceil().max(1.0) * RING_TURN_S);
    if rest.is_some_and(|r| since >= r) {
        return None;
    }
    Some((since / RING_TURN_S).rem_euclid(1.0) as f32)
}

/// The frame of the ring at `turn` of its helix.
#[must_use]
pub fn ring_frame(turn: f32) -> usize {
    ((turn.rem_euclid(1.0) * RING_FRAMES as f32) as usize).min(RING_FRAMES - 1)
}

/// Where frame `k` lies in the picture of the frames, as texture coordinates.
#[must_use]
pub fn ring_uv(k: usize) -> Rect {
    let rows = RING_FRAMES.div_ceil(RING_COLS);
    let (w, h) = (1.0 / RING_COLS as f32, 1.0 / rows as f32);
    let (col, row) = ((k % RING_COLS) as f32, (k / RING_COLS) as f32);
    Rect::from_min_size(Pos2::new(col * w, row * h), Vec2::new(w, h))
}

/// How far a relax has come, 0 to 1: the fall of the gradient from `start` toward `stop`, in
/// decades. A gauge of convergence, and no estimate of the time left.
#[must_use]
pub fn gauge(start: f64, now: f64, stop: f64) -> f32 {
    if !(start > stop && now > 0.0 && stop > 0.0) {
        return 0.0;
    }
    ((start / now).ln() / (start / stop).ln()).clamp(0.0, 1.0) as f32
}

/// Where the bar's tip is, points from its left end, in a bar `width` points long at
/// `fraction`: never short of [`BAR_STUB`], never past the end.
#[must_use]
pub fn bar_tip(width: f32, fraction: f32) -> f32 {
    (fraction.clamp(0.0, 1.0) * width).max(BAR_STUB).min(width)
}

/// The picture's coordinate along the helix at `x` points left of the tip (negative), for a
/// helix of `pitch` points a turn at `turn` (0 to 1). The picture repeats every 1; as the
/// turn advances a point of the picture moves toward the tip.
#[must_use]
pub fn bar_u(x: f32, pitch: f32, turn: f32) -> f32 {
    x / pitch - turn
}

/// The pictures, as textures.
#[derive(Clone)]
pub struct Art {
    logo: egui::TextureHandle,
    ring: egui::TextureHandle,
    tile: egui::TextureHandle,
    /// The tile's width over its height.
    tile_aspect: f32,
}

fn decode(bytes: &[u8]) -> egui::ColorImage {
    let mut reader =
        png::Decoder::new(std::io::Cursor::new(bytes)).read_info().expect("a PNG built in");
    let mut px = vec![0; reader.output_buffer_size().expect("a PNG of a size that fits")];
    let info = reader.next_frame(&mut px).expect("a PNG built in");
    assert_eq!(info.color_type, png::ColorType::Rgba, "the pictures are RGBA");
    egui::ColorImage::from_rgba_unmultiplied([info.width as usize, info.height as usize], &px)
}

impl Art {
    /// Decode the pictures and hand them to `ctx`.
    #[must_use]
    pub fn load(ctx: &egui::Context) -> Self {
        let smooth = egui::TextureOptions::LINEAR;
        let repeat = egui::TextureOptions { wrap_mode: egui::TextureWrapMode::Repeat, ..smooth };
        let tile = decode(TILE_PNG);
        let tile_aspect = tile.size[0] as f32 / tile.size[1] as f32;
        Self {
            logo: ctx.load_texture("logo", decode(LOGO_PNG), smooth),
            ring: ctx.load_texture("twine_ring", decode(RING_PNG), smooth),
            tile: ctx.load_texture("twine_tile", tile, repeat),
            tile_aspect,
        }
    }

    /// The logo, `size` points square.
    pub fn logo(&self, ui: &mut egui::Ui, size: f32) -> egui::Response {
        self.ring(ui, size, false)
    }

    /// The ring, `size` points square: the logo at rest; while `busy` its helix turns, and
    /// then on to the end of the turn it is in ([`ring_turn`]).
    pub fn ring(&self, ui: &mut egui::Ui, size: f32, busy: bool) -> egui::Response {
        let (rect, resp) = ui.allocate_exact_size(Vec2::splat(size), egui::Sense::hover());
        let now = ui.input(|i| i.time);
        // When it began to turn and, once let go, when.
        let id = resp.id.with("turning");
        let mut state: Option<(f64, Option<f64>)> = ui.data(|d| d.get_temp(id)).flatten();
        state = match (state, busy) {
            (None, true) => Some((now, None)),
            (Some((began, _)), true) => Some((began, None)),
            (Some((began, None)), false) => Some((began, Some(now - began))),
            (other, false) => other,
        };
        let turn = state.and_then(|(began, ended)| ring_turn(now - began, ended));
        if turn.is_none() {
            state = None;
        }
        ui.data_mut(|d| d.insert_temp(id, state));
        let (texture, uv) = match turn {
            Some(t) => {
                // Drawn again when the next frame is due, not before.
                let frame_s = RING_TURN_S / RING_FRAMES as f64;
                ui.ctx().request_repaint_after(std::time::Duration::from_secs_f64(frame_s));
                (self.ring.id(), ring_uv(ring_frame(t)))
            }
            None => (self.logo.id(), Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0))),
        };
        let mut mesh = egui::Mesh::with_texture(texture);
        mesh.add_rect_with_uv(rect, uv, Color32::WHITE);
        ui.painter().add(egui::Shape::mesh(mesh));
        resp
    }

    /// The twine running down `rect`, as the thread between two steps of the rail: in color
    /// when `lit`, faint otherwise.
    pub fn thread_down(&self, p: &egui::Painter, rect: Rect, lit: bool) {
        let turns = rect.height() / (rect.width() * self.tile_aspect);
        let ink = if lit { Color32::WHITE } else { Color32::WHITE.gamma_multiply(0.28) };
        // The picture on its side: along the helix runs down the screen.
        let corners = [
            (rect.left_top(), Pos2::new(0.0, 1.0)),
            (rect.right_top(), Pos2::new(0.0, 0.0)),
            (rect.left_bottom(), Pos2::new(turns, 1.0)),
            (rect.right_bottom(), Pos2::new(turns, 0.0)),
        ];
        let mut mesh = egui::Mesh::with_texture(self.tile.id());
        for (pos, uv) in corners {
            mesh.vertices.push(egui::epaint::Vertex { pos, uv, color: ink });
        }
        mesh.indices.extend([0, 1, 2, 2, 1, 3]);
        p.add(egui::Shape::mesh(mesh));
    }

    /// The progress bar across the width there is: a well, and in it the twine duplex from
    /// the well's left end to its tip at `fraction`, turning.
    pub fn bar(&self, ui: &mut egui::Ui, fraction: f32) -> egui::Response {
        let pal = crate::theme::of(ui);
        let width = ui.available_width();
        let (rect, resp) = ui.allocate_exact_size(Vec2::new(width, WELL_H), egui::Sense::hover());
        let p = ui.painter();
        let round = rect.height() * 0.5;
        p.rect_filled(rect, round, pal.window);
        let edge = egui::Stroke::new(1.0, pal.line);
        p.rect_stroke(rect, round, edge, egui::epaint::StrokeKind::Inside);
        ui.ctx().request_repaint();
        let inner = rect.shrink2(Vec2::new(12.0, (WELL_H - BAR_H) * 0.5));
        let tip = bar_tip(inner.width(), fraction);
        let (pitch, turn) = (BAR_H * self.tile_aspect, turn_at(ui.input(|i| i.time)));
        // Three columns of corners: the left end, where the tip's fade begins, the tip.
        let xs = [0.0, (tip - BAR_FADE).max(0.0), tip];
        let inks = [Color32::WHITE, Color32::WHITE, Color32::TRANSPARENT];
        let mut mesh = egui::Mesh::with_texture(self.tile.id());
        for (x, ink) in xs.into_iter().zip(inks) {
            let u = bar_u(x - tip, pitch, turn);
            for (y, v) in [(inner.top(), 0.0), (inner.bottom(), 1.0)] {
                mesh.vertices.push(egui::epaint::Vertex {
                    pos: Pos2::new(inner.left() + x, y),
                    uv: Pos2::new(u, v),
                    color: ink,
                });
            }
        }
        for k in [0u32, 2] {
            mesh.indices.extend([k, k + 1, k + 2, k + 2, k + 1, k + 3]);
        }
        p.add(egui::Shape::mesh(mesh));
        resp
    }
}

#[cfg(test)]
#[path = "tests/twine_ui.rs"]
mod tests;
