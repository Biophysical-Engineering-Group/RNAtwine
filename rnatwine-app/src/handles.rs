//! Kissing-loop handles over the 3D view: a small numbered circle on each loop half, coloured
//! by the loop's role, and for the one loop under the pointer (or pinned) a bubble naming the
//! role and a dashed arc to its other half, routed round the structure where a clear way
//! exists. Screen geometry only, in points; nothing here reads the model.
//!
//! Long-form notes: docs/app.md

use egui::epaint::StrokeKind;
use egui::{Align2, Color32, CornerRadius, FontId, Painter, Pos2, Rect, Shape, Stroke, Vec2};
use rnatwine_core::model::loop_roles::{LoopInfo, Role};

use crate::theme::Palette;

/// A resting handle is this high, and at least this wide.
pub const SIZE: f32 = 20.0;
/// The pointer is on a handle within this distance of its centre: a 24-point target.
pub const HIT: f32 = 12.0;
/// A handle with another loop's handle nearer than this is drawn as a dot: the two would
/// overlap, and on a large design hundreds would hide the structure.
pub const CROWD: f32 = 30.0;
/// A loop whose halves are drawn closer than this gets one handle between them.
pub const MERGE: f32 = 24.0;
/// An arc keeps this far from every nucleotide, outside `ENDS` of its two dots.
pub const MARGIN: f32 = 9.0;
/// The part of an arc this near a dot is not tested: the dots sit on the structure.
const ENDS: f32 = 18.0;
/// A bubble's height.
const BUBBLE_H: f32 = 28.0;

/// What a loop's handle says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum State {
    /// The relax pulls the two halves together.
    Closes,
    /// Left as drawn, with no restraint.
    Open,
    /// Its halves belong to neighbouring copies of an assembly.
    Joins,
    /// No role yet: a relax does not start until it has one.
    Decide,
}

impl State {
    /// The state of a loop as the loop table has it.
    #[must_use]
    pub fn of(l: &LoopInfo) -> Self {
        match l.role {
            _ if l.undecided() => Self::Decide,
            Role::Close => Self::Closes,
            Role::Open => Self::Open,
            Role::Join => Self::Joins,
        }
    }

    /// The word in the bubble.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Closes => "closes",
            Self::Open => "open",
            Self::Joins => "joins",
            Self::Decide => "choose",
        }
    }
}

/// The handle under `pos`, of `spots` (loop key, centre) listed nearest the viewer first:
/// the front one of those whose circle covers `pos`, the one seen there; else the nearest
/// within [`HIT`].
#[must_use]
pub fn under(spots: &[(String, Pos2)], pos: Pos2) -> Option<usize> {
    let covering = (0..spots.len()).find(|&k| spots[k].1.distance(pos) <= SIZE * 0.5);
    covering.or_else(|| {
        (0..spots.len())
            .filter(|&k| spots[k].1.distance(pos) <= HIT)
            .min_by(|&a, &b| spots[a].1.distance(pos).total_cmp(&spots[b].1.distance(pos)))
    })
}

/// With more loops than this in view, only those with a [`Need`] are marked.
pub const MANY: usize = 40;

/// Why a loop is marked however many are in view.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Need {
    /// It has no role yet: a relax waits for one.
    pub undecided: bool,
    /// It joins this molecule to another copy.
    pub joins: bool,
    /// Its role was changed in this session.
    pub edited: bool,
    /// It was to close and the relax on screen left it unformed.
    pub unformed: bool,
    /// It is the pinned loop.
    pub pinned: bool,
}

impl Need {
    #[must_use]
    pub fn any(self) -> bool {
        self.undecided || self.joins || self.edited || self.unformed || self.pinned
    }
}

/// Which of the loops in view get a handle: every one while there are at most [`MANY`], and
/// past that only those with a [`Need`], so a large design shows the loops that ask for
/// attention and a small one, or a close view of a large one, shows them all.
#[must_use]
pub fn marked(needs: &[Need]) -> Vec<bool> {
    let all = needs.len() <= MANY;
    needs.iter().map(|n| all || n.any()).collect()
}

/// Whether the handle `k` of `spots` has another loop's handle within [`CROWD`] of it.
#[must_use]
pub fn crowded(spots: &[(String, Pos2)], k: usize) -> bool {
    let (key, at) = &spots[k];
    spots.iter().any(|(other, p)| p.distance(*at) < CROWD && other != key)
}

/// Where the structure is on screen: a grid over the view, a cell full when a nucleotide is
/// within `margin` of it.
pub struct Occupancy {
    rect: Rect,
    cell: f32,
    w: usize,
    h: usize,
    full: Vec<bool>,
}

impl Occupancy {
    /// The grid for a view `rect` showing nucleotides at `points`, in points. Cells are 4
    /// points wide: finer than a handle, coarser than a pixel.
    #[must_use]
    pub fn new(rect: Rect, points: &[Pos2], margin: f32) -> Self {
        let cell = 4.0;
        let (w, h) =
            ((rect.width() / cell).ceil() as usize + 1, (rect.height() / cell).ceil() as usize + 1);
        let mut full = vec![false; w * h];
        let reach = (margin / cell).ceil() as isize;
        for p in points {
            let (cx, cy) = (
                ((p.x - rect.min.x) / cell).floor() as isize,
                ((p.y - rect.min.y) / cell).floor() as isize,
            );
            for y in cy - reach..=cy + reach {
                for x in cx - reach..=cx + reach {
                    if x < 0 || y < 0 || x >= w as isize || y >= h as isize {
                        continue;
                    }
                    let centre =
                        rect.min + Vec2::new((x as f32 + 0.5) * cell, (y as f32 + 0.5) * cell);
                    if centre.distance(*p) <= margin {
                        full[y as usize * w + x as usize] = true;
                    }
                }
            }
        }
        Self { rect, cell, w, h, full }
    }

    /// Whether the structure is at `p`. Outside the view there is none.
    #[must_use]
    pub fn at(&self, p: Pos2) -> bool {
        if !self.rect.contains(p) {
            return false;
        }
        let (x, y) = (
            ((p.x - self.rect.min.x) / self.cell) as usize,
            ((p.y - self.rect.min.y) / self.cell) as usize,
        );
        x < self.w && y < self.h && self.full[y * self.w + x]
    }
}

/// A cubic arc from `a` to `b` bulging `height` to one side (`side` +1 or -1) of the chord.
#[must_use]
pub fn bridge(a: Pos2, b: Pos2, height: f32, side: f32) -> Vec<Pos2> {
    let d = b - a;
    let normal = Vec2::new(-d.y, d.x).normalized() * side * height;
    let (c1, c2) = (a + normal, b + normal);
    (0..=48)
        .map(|k| {
            let t = k as f32 / 48.0;
            let u = 1.0 - t;
            (a.to_vec2() * (u * u * u)
                + c1.to_vec2() * (3.0 * u * u * t)
                + c2.to_vec2() * (3.0 * u * t * t)
                + b.to_vec2() * (t * t * t))
                .to_pos2()
        })
        .collect()
}

/// The share of `curve` over the structure, counting only the part farther than `ENDS` from
/// both of its ends (the dots sit on the structure).
#[must_use]
pub fn crossed(curve: &[Pos2], occ: &Occupancy) -> f32 {
    let (Some(a), Some(b)) = (curve.first(), curve.last()) else { return 0.0 };
    let (mut n, mut hit) = (0, 0);
    for p in curve.iter().filter(|p| p.distance(*a) > ENDS && p.distance(*b) > ENDS) {
        n += 1;
        hit += usize::from(occ.at(*p));
    }
    if n == 0 {
        0.0
    } else {
        hit as f32 / n as f32
    }
}

/// The connector from `a` to `b`: the straight line when that is clear of the structure,
/// else the lowest arc on either side that is clear and stays in `view`, else the one that
/// crosses least. Returns it with the share of it that crosses.
#[must_use]
pub fn route(a: Pos2, b: Pos2, occ: &Occupancy, view: Rect) -> (Vec<Pos2>, f32) {
    let straight = bridge(a, b, 0.0, 1.0);
    let mut best = (crossed(&straight, occ), straight);
    if best.0 == 0.0 {
        return (best.1, 0.0);
    }
    // Arcs are tried lowest first, on both sides, up to nine-tenths of the chord's length.
    let inside = view.shrink(6.0);
    let top = (0.9 * a.distance(b)).max(60.0);
    let mut height = 10.0;
    while height < top {
        for side in [1.0, -1.0] {
            let curve = bridge(a, b, height, side);
            if curve.iter().all(|p| inside.contains(*p)) {
                let c = crossed(&curve, occ);
                if c == 0.0 {
                    return (curve, 0.0);
                }
                if c < best.0 {
                    best = (c, curve);
                }
            }
        }
        height += 6.0;
    }
    (best.1, best.0)
}

/// The centre for a bubble of `size` off `spot`: of the eight places round it, the one over the
/// least of the structure, the arc and the other handles.
#[must_use]
pub fn place(
    spot: Pos2,
    size: Vec2,
    occ: &Occupancy,
    arc: &[Pos2],
    others: &[Pos2],
    view: Rect,
) -> Pos2 {
    let dirs = [
        (0.0, -1.0),
        (0.0, 1.0),
        (-1.0, 0.0),
        (1.0, 0.0),
        (-0.7, -0.7),
        (0.7, -0.7),
        (-0.7, 0.7),
        (0.7, 0.7),
    ];
    let mut best = (f32::MAX, spot + Vec2::new(0.0, -20.0 - size.y / 2.0));
    for (k, (dx, dy)) in dirs.into_iter().enumerate() {
        let reach = 20.0 + f32::abs(dx) * size.x / 2.0 + f32::abs(dy) * size.y / 2.0;
        let r = Rect::from_center_size(spot + Vec2::new(dx, dy) * reach, size);
        if !view.shrink(4.0).contains_rect(r) {
            continue;
        }
        // Earlier places win a tie: above the dot first, the diagonals last.
        let mut cost = 0.01 * k as f32;
        let mut y = r.min.y;
        while y <= r.max.y {
            let mut x = r.min.x;
            while x <= r.max.x {
                cost += f32::from(u8::from(occ.at(Pos2::new(x, y))));
                x += 4.0;
            }
            y += 4.0;
        }
        let grown = r.expand(4.0);
        cost += 6.0 * arc.iter().filter(|p| grown.contains(**p)).count() as f32;
        cost += 40.0 * others.iter().filter(|p| r.expand(SIZE / 2.0).contains(**p)).count() as f32;
        if cost < best.0 {
            best = (cost, r.center());
        }
    }
    best.1
}

/// A handle's fill and the ink on it, by role.
fn fill_of(state: State, pal: &Palette) -> (Color32, Color32) {
    match state {
        State::Closes => (pal.accent_fill, pal.on_accent),
        State::Joins => (pal.wood_fill, pal.on_wood),
        State::Open | State::Decide => (pal.raised, pal.text),
    }
}

/// The outline of a pill, as a closed path.
fn pill_path(r: Rect) -> Vec<Pos2> {
    let rad = r.height() / 2.0;
    let (left, right) =
        (Pos2::new(r.min.x + rad, r.center().y), Pos2::new(r.max.x - rad, r.center().y));
    let arc = |c: Pos2, from: f32| {
        (0..=12).map(move |k| c + Vec2::angled(from + std::f32::consts::PI * k as f32 / 12.0) * rad)
    };
    let mut path: Vec<Pos2> = arc(right, -std::f32::consts::FRAC_PI_2)
        .chain(arc(left, std::f32::consts::FRAC_PI_2))
        .collect();
    path.push(path[0]);
    path
}

/// A resting handle at `at`: the loop's key on a disc (a pill for a long key) in its role's
/// colours. Filled sapphire closes, hollow is open, filled pine joins, dashed with a "?" has
/// no role yet. `ring`: it belongs to the loop that has the bubble.
pub fn resting(p: &Painter, at: Pos2, key: &str, state: State, pal: &Palette, ring: bool) {
    let (fill, ink) = fill_of(state, pal);
    let text = p.layout_no_wrap(key.to_string(), FontId::proportional(12.0), ink);
    let r = Rect::from_center_size(at, Vec2::new((text.size().x + 10.0).max(SIZE), SIZE));
    let round = CornerRadius::same((SIZE / 2.0) as u8);
    // A rim of the ground colour keeps the disc apart from the model behind it.
    p.rect_filled(r.expand(2.0), CornerRadius::same((SIZE / 2.0) as u8 + 2), pal.window);
    if ring {
        p.rect_stroke(
            r.expand(4.5),
            CornerRadius::same((SIZE / 2.0) as u8 + 4),
            Stroke::new(1.75, pal.text),
            StrokeKind::Middle,
        );
    }
    p.rect_filled(r, round, fill);
    match state {
        State::Open => {
            p.rect_stroke(r, round, Stroke::new(2.0, pal.accent_text), StrokeKind::Inside);
        }
        State::Decide => {
            p.extend(Shape::dashed_line(
                &pill_path(r.shrink(1.0)),
                Stroke::new(2.0, pal.gold_text),
                4.0,
                3.5,
            ));
            let badge = r.right_top() + Vec2::new(-1.0, 1.0);
            p.circle_filled(badge, 7.5, pal.window);
            p.circle_filled(badge, 6.0, pal.wood_fill);
            p.text(badge, Align2::CENTER_CENTER, "?", FontId::proportional(10.0), pal.on_wood);
        }
        State::Closes | State::Joins => {}
    }
    p.galley(at - text.size() / 2.0, text, ink);
}

/// A crowded handle at `at`: a dot in its role's colour, with no key. The pointer on it
/// brings up the loop's bubble as on any handle.
pub fn dot(p: &Painter, at: Pos2, state: State, pal: &Palette) {
    p.circle_filled(at, 5.0, pal.window);
    match state {
        State::Closes => {
            p.circle_filled(at, 3.5, pal.accent_fill);
        }
        State::Joins => {
            p.circle_filled(at, 3.5, pal.wood_fill);
        }
        State::Open | State::Decide => {
            p.circle_filled(at, 3.5, pal.raised);
            p.circle_stroke(at, 3.0, Stroke::new(1.5, pal.accent_text));
        }
    }
}

/// The size of the bubble for `key` in `state`.
#[must_use]
pub fn bubble_size(p: &Painter, key: &str, state: State) -> Vec2 {
    let key_w =
        p.layout_no_wrap(key.to_string(), FontId::proportional(14.0), Color32::WHITE).size().x;
    let word_w = p
        .layout_no_wrap(state.word().to_string(), FontId::proportional(13.0), Color32::WHITE)
        .size()
        .x;
    Vec2::new(24.0 + key_w + 7.0 + word_w + 12.0, BUBBLE_H)
}

/// The bubble centred at `centre` for the loop half at `spot`: a role mark, the key and the
/// role in words, on a leader to a dot on the loop itself.
pub fn bubble(p: &Painter, spot: Pos2, centre: Pos2, key: &str, state: State, pal: &Palette) {
    let r = Rect::from_center_size(centre, bubble_size(p, key, state));
    let round = CornerRadius::same((BUBBLE_H / 2.0) as u8);
    p.line_segment([spot, centre], Stroke::new(4.0, pal.window));
    p.line_segment([spot, centre], Stroke::new(1.25, pal.text));
    p.circle_filled(spot, 4.5, pal.window);
    p.circle_filled(spot, 3.5, pal.text);
    p.rect_filled(r.expand(2.0), CornerRadius::same((BUBBLE_H / 2.0) as u8 + 2), pal.window);
    p.rect_filled(r, round, pal.raised);
    p.rect_stroke(r, round, Stroke::new(2.0, pal.text), StrokeKind::Inside);
    let mark = Pos2::new(r.min.x + 13.0, centre.y);
    match state {
        State::Closes => {
            p.circle_filled(mark, 5.0, pal.accent_fill);
        }
        State::Open => {
            p.circle_stroke(mark, 4.5, Stroke::new(1.75, pal.accent_text));
        }
        State::Joins => {
            p.rect_filled(
                Rect::from_center_size(mark, Vec2::splat(10.0)),
                CornerRadius::same(2),
                pal.wood_fill,
            );
        }
        State::Decide => {
            let ring = Rect::from_center_size(mark, Vec2::splat(10.0));
            p.extend(Shape::dashed_line(
                &pill_path(ring),
                Stroke::new(1.75, pal.gold_text),
                3.0,
                2.5,
            ));
        }
    }
    let key_text = p.layout_no_wrap(key.to_string(), FontId::proportional(14.0), pal.text);
    let word_ink = if state == State::Decide { pal.gold_text } else { pal.text_dim };
    let word = p.layout_no_wrap(state.word().to_string(), FontId::proportional(13.0), word_ink);
    let x = r.min.x + 24.0;
    let after = x + key_text.size().x + 7.0;
    p.galley(Pos2::new(x, centre.y - key_text.size().y / 2.0), key_text, pal.text);
    p.galley(Pos2::new(after, centre.y - word.size().y / 2.0), word, word_ink);
}

/// The dashed connector along `curve`, on a halo of the ground colour so it reads over the model.
pub fn connector(p: &Painter, curve: &[Pos2], pal: &Palette) {
    p.extend(Shape::dashed_line(curve, Stroke::new(4.5, pal.window), 7.0, 5.0));
    p.extend(Shape::dashed_line(curve, Stroke::new(1.75, pal.text), 7.0, 5.0));
}

#[cfg(test)]
#[path = "tests/handles.rs"]
mod tests;
