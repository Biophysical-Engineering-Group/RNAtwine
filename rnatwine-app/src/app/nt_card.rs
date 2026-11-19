//! The nucleotide under the pointer and the one selected: picking in each style (the coarse
//! beads, the twine, the full-atom balls and sticks), the rings that mark them over the view
//! whatever lies in front, the card that describes the selected one ([`crate::inspect`]), and
//! the keys that walk the selection along its strand and across to its partner.
//!
//! Long-form notes: docs/app.md

use super::*;
use crate::inspect::{self, NtReport};

/// The smallest ball a click on the full-atom view takes, nm: an atom is found without
/// pixel aim.
const ATOM_PICK_NM: f32 = 0.09;
/// The same for a stick, nm.
const STICK_PICK_NM: f32 = 0.05;
/// The card's width, points.
pub(crate) const CARD_W: f32 = 340.0;
/// The size of the card's text, points: under the panels' body size, so the card stays short.
const CARD_TEXT: f32 = 14.0;
/// The width of the card's column of row names, points.
const KEY_W: f32 = 72.0;
/// An O3'-P step longer than this, A, is shown as a gap in the backbone.
const BACKBONE_GAP_ANG: f64 = 1.8;
/// A ring over the view is at least this and at most that in radius, points.
const RING_PX: [f32; 2] = [9.0, 44.0];

/// What the card asked for.
enum CardAction {
    Select(Option<u32>),
    Center,
    BuildAtoms,
}

/// The nucleotide's name on the card and its chip: base and index, or the index alone.
fn nt_name(base: Option<char>, nt: u32) -> String {
    match base {
        Some(b) => format!("{b}{nt}"),
        None => format!("nt {nt}"),
    }
}

/// An angle, whole degrees, with a true minus sign.
fn angle(v: f64) -> String {
    format!("{v:.0}°").replace('-', "\u{2212}")
}

/// The card's text.
fn txt(t: &str, c: egui::Color32) -> RichText {
    RichText::new(t).size(CARD_TEXT).color(c)
}

/// A line of the card's text that wraps to its width.
fn line(ui: &mut egui::Ui, t: &str, c: egui::Color32) {
    ui.add(egui::Label::new(txt(t, c)).wrap());
}

/// The card's fixed-width text.
fn mono(t: &str) -> RichText {
    RichText::new(t).monospace().size(12.5)
}

/// A line of the context ladder in the card's fixed-width text, `ink`, with its bracketed
/// nucleotide (`[A]`) in `mark`.
fn bracketed(t: &str, ink: egui::Color32, mark: egui::Color32) -> egui::text::LayoutJob {
    let font = egui::FontId::monospace(12.5);
    let fmt = |color| egui::TextFormat { font_id: font.clone(), color, ..Default::default() };
    let mut job = egui::text::LayoutJob::default();
    match (t.find('['), t.find(']')) {
        (Some(a), Some(b)) if b > a => {
            job.append(&t[..a], 0.0, fmt(ink));
            job.append(&t[a..=b], 0.0, fmt(mark));
            job.append(&t[b + 1..], 0.0, fmt(ink));
        }
        _ => job.append(t, 0.0, fmt(ink)),
    }
    job
}

/// A row of the card: its name in a narrow column of its own, and what `add` draws beside it.
fn keyed(ui: &mut egui::Ui, pal: &theme::Palette, key: &str, add: impl FnOnce(&mut egui::Ui)) {
    ui.horizontal_top(|ui| {
        ui.allocate_ui_with_layout(
            egui::vec2(KEY_W, 0.0),
            egui::Layout::top_down(egui::Align::Min),
            |ui| {
                ui.set_width(KEY_W);
                ui.label(RichText::new(key).size(13.0).color(pal.text_dim));
            },
        );
        ui.vertical(add);
    });
}

/// The card's head: the name (and the atom clicked), where it sits, and the steps.
fn card_head(
    ui: &mut egui::Ui,
    pal: &theme::Palette,
    r: &NtReport,
    action: &mut Option<CardAction>,
) {
    ui.horizontal(|ui| {
        let name = RichText::new(nt_name(r.base, r.nt)).size(20.0).strong();
        ui.label(name.color(pal.select_ring));
        if let Some(a) = r.conformation.as_ref().and_then(|c| c.clicked_atom.as_deref()) {
            ui.label(txt(&format!("atom {a}"), pal.text_dim));
        }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.small_button("×").on_hover_text("Deselect (Esc)").clicked() {
                *action = Some(CardAction::Select(None));
            }
        });
    });
    let mut place = Vec::new();
    match r.strand {
        // The strand, not a place along it: a place counted from 1 beside an index counted
        // from 0 reads as an off-by-one.
        Some(s) if s.strands > 1 => {
            place.push(format!("Strand {} of {} · {} nt", s.strand, s.strands, s.len));
        }
        Some(s) => place.push(format!("Single strand · {} nt", s.len)),
        None => {}
    }
    if let Some((k, n)) = r.copy {
        place.push(format!("copy {} of {n}", k + 1));
    }
    if !place.is_empty() {
        ui.label(RichText::new(place.join(" · ")).size(13.0).color(pal.text_dim));
    }
    ui.add_space(2.0);
    ui.horizontal(|ui| {
        ui.spacing_mut().button_padding = egui::vec2(9.0, 2.0);
        ui.spacing_mut().interact_size.y = 24.0;
        ui.spacing_mut().item_spacing.x = 4.0;
        let near = |s: Option<inspect::Step>| {
            s.map_or_else(String::new, |s| {
                format!("{}, {:.2} nm", nt_name(s.base, s.nt), s.dist_nm)
            })
        };
        let mut step = |ui: &mut egui::Ui, label: &str, to: Option<u32>, tip: String| {
            let b = egui::Button::new(txt(label, pal.text));
            if ui.add_enabled(to.is_some(), b).on_hover_text(tip).clicked() {
                *action = Some(CardAction::Select(to));
            }
        };
        step(ui, "‹ 5'", r.prime5.map(|s| s.nt), format!("5' neighbor {} (←)", near(r.prime5)));
        step(ui, "3' ›", r.prime3.map(|s| s.nt), format!("3' neighbor {} (→)", near(r.prime3)));
        step(ui, "Partner", r.partner.map(|p| p.nt), "Pairing partner (P)".into());
        if ui
            .add(egui::Button::new(txt("Center", pal.text)))
            .on_hover_text("Center the view here")
            .clicked()
        {
            *action = Some(CardAction::Center);
        }
    });
}

/// The card's rows about the pair, the neighbourhood and the elastic model.
fn card_rows(ui: &mut egui::Ui, pal: &theme::Palette, r: &NtReport) {
    keyed(ui, pal, "Pair", |ui| match r.partner {
        Some(p) => {
            let mut t = vec![nt_name(p.base, p.nt)];
            t.extend(p.class.map(str::to_string));
            if let Some(w) = p.kind.word() {
                t.push(r.kl.as_ref().map_or(w.to_string(), |k| format!("{w} {k}")));
            }
            line(ui, &t.join(" · "), pal.partner_ring);
        }
        None => line(ui, "Unpaired", pal.text),
    });
    keyed(ui, pal, "Context", |ui| {
        ui.spacing_mut().item_spacing.y = 0.0;
        // The bracketed pair in the rings' colors: the nucleotide in the selection's, its
        // partner in the partner's (dim when there is none).
        let ink = ui.visuals().text_color();
        ui.label(bracketed(&r.window.strand, ink, pal.select_ring));
        ui.label(mono(&r.window.marks).color(pal.text_dim));
        let partner = if r.partner.is_some() { pal.partner_ring } else { pal.text_dim };
        ui.label(bracketed(&r.window.partners, ink, partner));
    });
    keyed(ui, pal, "Model", |ui| {
        let m: Vec<String> = r.model.iter().map(|(k, v)| format!("{k} {v}")).collect();
        line(ui, &m.join(" · "), pal.text);
        for (o, d, hard) in r.contacts.iter().take(2) {
            let (t, c) = if *hard {
                (format!("Clash with nt {o} ({d:.2} nm)"), pal.alert_text)
            } else {
                (format!("Close to nt {o} ({d:.2} nm)"), pal.gold_text)
            };
            line(ui, &t, c);
        }
        if r.contacts.len() > 2 {
            line(ui, &format!("and {} more contacts", r.contacts.len() - 2), pal.text_dim);
        }
    });
}

/// The structure row on the full-atom model: sugar and base, the backbone torsions in one
/// small table (the A-form's on hover), the pair and the stacking, and a backbone gap.
fn card_structure(ui: &mut egui::Ui, pal: &theme::Palette, c: &inspect::Conformation) {
    let mut sugar = Vec::new();
    sugar.extend(c.pucker_deg.map(|p| inspect::pucker_name(p).to_string()));
    sugar.extend(c.chi_deg.map(|x| format!("{} (χ {})", inspect::chi_name(x), angle(x))));
    line(ui, &sugar.join(" · "), pal.text);
    const GREEK: [&str; 6] = ["α", "β", "γ", "δ", "ε", "ζ"];
    let cell = |v: Option<f64>| {
        v.map_or_else(
            || format!("{:>5}", "–"),
            |v| format!("{:>5}", angle(v).trim_end_matches('°')),
        )
    };
    let names: String = GREEK.iter().map(|g| format!("{g:>5}")).collect();
    let here: String = c.torsions.iter().map(|v| cell(*v)).collect();
    let a_form: Vec<String> =
        inspect::TORSIONS.iter().zip(GREEK).map(|(t, g)| format!("{g} {}", angle(t.1))).collect();
    ui.vertical(|ui| {
        ui.spacing_mut().item_spacing.y = 0.0;
        ui.label(mono(&names).color(pal.text_dim));
        ui.label(mono(&here));
    })
    .response
    .on_hover_text(format!("Backbone torsions, degrees. A-form: {}.", a_form.join(", ")));
    let ends = [("5'", c.stack5), ("3'", c.stack3)];
    let which = |stacked: bool| -> Vec<&str> {
        ends.iter()
            .filter(|(_, s)| s.is_some_and(|s| s.stacked() == stacked))
            .map(|(e, _)| *e)
            .collect()
    };
    let mut geo = Vec::new();
    geo.extend(c.c1c1_ang.map(|d| format!("C1'–C1' {d:.1} Å")));
    for (word, ends) in [("stacked", which(true)), ("unstacked", which(false))] {
        if !ends.is_empty() {
            geo.push(format!("{word} {}", ends.join(" and ")));
        }
    }
    if !geo.is_empty() {
        ui.add(egui::Label::new(txt(&geo.join(" · "), pal.text)).wrap()).on_hover_text(format!(
            "Stacked: base rings within {} Å, planes within {}°.",
            inspect::STACK_MAX_CENTROID_ANG,
            inspect::STACK_MAX_ANGLE_DEG
        ));
    }
    if let Some(d) = c.link3_ang.filter(|&d| d > BACKBONE_GAP_ANG) {
        line(ui, &format!("Backbone gap to 3' ({d:.1} Å)"), pal.alert_text);
    }
}

impl RnatwineApp {
    /// Whether the full-atom drawing is what is on screen.
    pub(crate) fn atoms_on_screen(&self) -> bool {
        self.representation == Representation::Atomistic
            && self.atoms.get(self.atoms_geometry()).is_some()
    }

    /// What is drawn at the point `pos` of the view `rect`: the nucleotide, and in the
    /// full-atom view where the atom hit is drawn (nm, the view's frame). The pick agrees with
    /// the picture: the front bead or rod in the coarse view, the twine's own thickness in the
    /// twine view, the front ball or stick in the full-atom view.
    pub(crate) fn pick_at(
        &self,
        pos: egui::Pos2,
        rect: egui::Rect,
    ) -> Option<(u32, Option<[f32; 3]>)> {
        let l = self.loaded.as_ref()?;
        let nx = (pos.x - rect.center().x) / (rect.width() * 0.5);
        let ny = -(pos.y - rect.center().y) / (rect.height() * 0.5);
        let (o, dir) = self.camera.ray(nx, ny, rect.aspect_ratio());
        let hit = match self.representation {
            Representation::Twine => {
                // The twine has no pick geometry of its own: the nucleotide whose stretch of
                // tube the ray passes through, within the tube's radius of its axis.
                let moved = self.breath_offsets.as_deref();
                let tol = build_draw::TWINE_RADIUS_NM * self.view.twine_width * 1.1;
                build_draw::pick_cpu_displaced(&l.scene, moved, o, dir, tol).map(|(i, _)| (i, None))
            }
            _ if self.atoms_on_screen() => {
                let h = build_draw::pick_drawn(&self.draw, o, dir, ATOM_PICK_NM, STICK_PICK_NM)?;
                let atom = h.sphere.and_then(|k| self.draw.spheres.get(k)).map(|s| s.centre);
                Some((h.id, atom))
            }
            _ => {
                // Beads are taken at 1.6 of their drawn radius, as before; bonds as drawn.
                let bead = self.view.sphere_radius * 1.6;
                build_draw::pick_drawn(&self.draw, o, dir, bead, 0.0).map(|h| (h.id, None))
            }
        };
        hit.filter(|(i, _)| (*i as usize) < l.scene.n_nt)
    }

    /// Select `sel`, or nothing, as a click on it does: its loop, if it is in one, is
    /// highlighted and found in the loop table, the view is redrawn and the card filled in.
    /// `atom` is where the atom clicked is drawn, in the full-atom view.
    pub(crate) fn select_nt(&mut self, sel: Option<u32>, atom: Option<[f32; 3]>) {
        let Some(l) = &self.loaded else { return };
        let sel = sel.filter(|&i| (i as usize) < l.scene.n_nt);
        self.selection = sel;
        self.picked_atom = atom.filter(|_| sel.is_some());
        // A nucleotide in a kissing loop finds the loop's row in the loop table.
        let unit = sel.and_then(|i| l.scene.kl_of.get(i as usize).copied().flatten());
        self.highlight_kl = unit;
        if let (Some(i), Some(u)) = (sel, unit.and_then(|u| l.scene.kl_units.get(u as usize))) {
            let base = u.key.split('#').next().unwrap_or(&u.key);
            if let Some(info) = self.loops.iter().find(|x| x.key == base) {
                let [(a0, a1), (b0, b1)] = info.halves;
                self.status = format!(
                    "nt {i}: kissing loop {base} ({}), halves nt {a0}-{a1} and {b0}-{b1}, drawn {:.1} nm apart",
                    if info.undecided() { "no role yet" } else { info.role.as_str() },
                    info.drawn_nm
                );
            }
        }
        if let Some(u) = unit.and_then(|u| l.scene.kl_units.get(u as usize)) {
            self.loop_ui.focus = Some(u.key.split('#').next().unwrap_or(&u.key).to_string());
            self.loop_ui.scroll_to_focus = true;
        }
        self.draw_state.mark_dirty();
    }

    /// The base of every nucleotide on screen where it is known: the full-atom build's
    /// sequence, else the design's, which each copy of an assembly cut from the run's own
    /// design takes. Empty when neither fits the nucleotides drawn.
    fn scene_sequence(&mut self) -> Vec<char> {
        let Some(n) = self.loaded.as_ref().map(|l| l.scene.n_nt) else { return Vec::new() };
        if let Some(v) = self.atoms.get(self.atoms_geometry()) {
            if v.build.seq.len() == n {
                return v.build.seq.clone();
            }
        }
        let Some(files) = &self.files else { return Vec::new() };
        // The `.top` is read once per design, not once per frame.
        if self.seq_cache.as_ref().map(|c| &c.0) != Some(&files.top) {
            self.seq_cache = Some((files.top.clone(), files.sequence()));
        }
        let tile = self.seq_cache.as_ref().map_or(&[][..], |c| c.1.as_slice());
        if tile.len() == n {
            return tile.to_vec();
        }
        let plan = self.solved.as_ref().and_then(|s| s.case.assembly.as_ref());
        match plan.filter(|p| p.layout.total() == n && !tile.is_empty()) {
            Some(p) => (0..n)
                .map(|i| {
                    let k = p.layout.copy_of(i);
                    let own = !p.copy_designs.contains_key(&k) && p.layout.len(k) == tile.len();
                    if own {
                        tile[i - p.layout.start(k)]
                    } else {
                        'N'
                    }
                })
                .collect(),
            None => Vec::new(),
        }
    }

    /// Where nucleotide `i` is drawn, nm: its bead (breathing included), or in the full-atom
    /// view the center of its atoms.
    pub(crate) fn drawn_at(&self, i: u32) -> Option<[f32; 3]> {
        let l = self.loaded.as_ref()?;
        if self.atoms_on_screen() {
            let (mut c, mut k) = ([0.0f32; 3], 0.0f32);
            for s in self.draw.spheres.iter().filter(|s| s.id == i) {
                c = [c[0] + s.centre[0], c[1] + s.centre[1], c[2] + s.centre[2]];
                k += 1.0;
            }
            if k > 0.0 {
                return Some([c[0] / k, c[1] / k, c[2] / k]);
            }
        }
        let p = *l.scene.pos.get(i as usize)?;
        let moved = self.breath_offsets.as_deref().filter(|o| o.len() == l.scene.n_nt);
        Some(moved.map_or(p, |o| {
            let d = o[i as usize];
            [p[0] + d[0], p[1] + d[1], p[2] + d[2]]
        }))
    }

    /// Recompute the card's report for the selection on screen. Called after every rebuild of
    /// the drawing, which a new selection, a new geometry or the idle motion each cause.
    pub(crate) fn refresh_nt_report(&mut self) {
        let Some(i) = self.selection else {
            self.nt_report = None;
            return;
        };
        let seq = self.scene_sequence();
        let Some(l) = &self.loaded else { return };
        let n = l.scene.n_nt;
        let pos: Vec<[f32; 3]> =
            (0..n as u32).map(|k| self.drawn_bead(k).unwrap_or(l.scene.pos[k as usize])).collect();
        let copy = self
            .solved
            .as_ref()
            .and_then(|s| s.case.assembly.as_ref())
            .filter(|p| p.copies > 1 && p.layout.total() == n)
            .map(|p| (p.layout.copy_of(i as usize), p.copies));
        let clicked = self.picked_atom.filter(|_| self.atoms_on_screen());
        let atoms = self.atoms.get(self.atoms_geometry()).map(|v| inspect::Atoms {
            placed: &v.placed.placed,
            frame: &l.scene.frame,
            clicked,
        });
        self.nt_report = inspect::report(&l.scene, &pos, i, &seq, copy, atoms.as_ref());
    }

    /// Where nucleotide `i`'s bead is drawn, breathing included.
    fn drawn_bead(&self, i: u32) -> Option<[f32; 3]> {
        let l = self.loaded.as_ref()?;
        let p = *l.scene.pos.get(i as usize)?;
        let moved = self.breath_offsets.as_deref().filter(|o| o.len() == l.scene.n_nt);
        Some(moved.map_or(p, |o| {
            let d = o[i as usize];
            [p[0] + d[0], p[1] + d[1], p[2] + d[2]]
        }))
    }

    /// Where a point lands in the view `rect`, points, and the radius in points of a ball of
    /// `r` nm about it there; `None` behind the eye or off the view.
    pub(crate) fn on_screen(
        &self,
        p: [f32; 3],
        r: f32,
        rect: egui::Rect,
    ) -> Option<(egui::Pos2, f32)> {
        let l = self.loaded.as_ref()?;
        let vp = self.camera.view_projection(rect.aspect_ratio(), l.scene.bounds.radius());
        let to = |p: [f32; 3]| -> Option<egui::Pos2> {
            let q = vp.project_point(p)?;
            (q[2].abs() <= 1.0).then(|| {
                egui::pos2(
                    rect.center().x + q[0] * rect.width() * 0.5,
                    rect.center().y - q[1] * rect.height() * 0.5,
                )
            })
        };
        let at = to(p)?;
        let (right, _, _) = self.camera.basis();
        let edge = to([p[0] + right[0] * r, p[1] + right[1] * r, p[2] + right[2] * r])?;
        rect.contains(at).then(|| (at, at.distance(edge).clamp(RING_PX[0], RING_PX[1])))
    }

    /// How far out from a nucleotide's center its ring is drawn, nm, in the style on screen.
    fn ring_nm(&self) -> f32 {
        match self.representation {
            Representation::Twine => build_draw::TWINE_RADIUS_NM * self.view.twine_width * 1.6,
            _ if self.atoms_on_screen() => 0.55,
            _ => self.view.sphere_radius * build_draw::HIGHLIGHT_SCALE * 1.35,
        }
    }

    /// The rings over the view: the nucleotide under the pointer, the selected one and its
    /// partner, each in a ring with a dark halo that reads on either ground and over whatever
    /// is drawn in front, and the selected one named in a chip beside it.
    pub(crate) fn paint_focus(&self, ui: &egui::Ui, rect: egui::Rect) {
        let pal = theme::of(ui);
        let painter = ui.painter_at(rect);
        let r_nm = self.ring_nm();
        let ring = |at: egui::Pos2, r: f32, colour: egui::Color32, width: f32| {
            painter.circle_stroke(
                at,
                r,
                egui::Stroke::new(width + 3.0, egui::Color32::from_black_alpha(120)),
            );
            painter.circle_stroke(at, r, egui::Stroke::new(width, colour));
        };
        let chip = |at: egui::Pos2, r: f32, text: String, strong: bool| {
            let colour = if strong { pal.text_strong } else { pal.text };
            let font = egui::FontId::proportional(if strong { 15.0 } else { 13.0 });
            let galley = painter.layout_no_wrap(text, font, colour);
            let corner = at + egui::vec2(r * 0.72 + 6.0, -r * 0.72 - 6.0 - galley.size().y);
            let bg = egui::Rect::from_min_size(
                corner - egui::vec2(6.0, 3.0),
                galley.size() + egui::vec2(12.0, 6.0),
            );
            painter.rect_filled(bg, 6.0, pal.raised.gamma_multiply(0.94));
            painter.rect_stroke(
                bg,
                6.0,
                egui::Stroke::new(1.0, pal.line),
                egui::StrokeKind::Inside,
            );
            painter.galley(corner, galley, colour);
        };
        let seq_base = |i: u32| -> Option<char> {
            let r = self.nt_report.as_ref()?;
            if r.nt == i {
                return r.base;
            }
            r.partner.filter(|p| p.nt == i).and_then(|p| p.base)
        };
        if let Some(h) = self.hover.filter(|&h| Some(h) != self.selection) {
            if let Some((at, r)) = self.drawn_at(h).and_then(|p| self.on_screen(p, r_nm, rect)) {
                ring(at, r, pal.text, 1.5);
                chip(at, r, nt_name(self.hover_base, h), false);
            }
        }
        // A selection let go of by a path that has not redrawn yet has no ring.
        let Some(rep) = self.nt_report.as_ref().filter(|r| Some(r.nt) == self.selection) else {
            return;
        };
        if let Some(p) = rep.partner {
            if let Some((at, r)) = self.drawn_at(p.nt).and_then(|x| self.on_screen(x, r_nm, rect)) {
                ring(at, r, pal.partner_ring, 2.0);
            }
        }
        if let Some((at, r)) = self.drawn_at(rep.nt).and_then(|x| self.on_screen(x, r_nm, rect)) {
            ring(at, r + 1.0, pal.select_ring, 2.5);
            chip(at, r, nt_name(seq_base(rep.nt), rep.nt), true);
        }
    }

    /// Follow the pointer over the view: the nucleotide under it, ringed, and a hand for a
    /// cursor while there is one. Not while a button is down (a drag turns the view).
    pub(crate) fn track_hover(
        &mut self,
        ui: &egui::Ui,
        response: &egui::Response,
        rect: egui::Rect,
    ) {
        let pos = response
            .hover_pos()
            .filter(|_| !ui.input(|i| i.pointer.any_down()))
            .filter(|p| handles::under(&self.handle_spots, *p).is_none());
        let hover = pos.and_then(|p| self.pick_at(p, rect)).map(|h| h.0);
        if hover != self.hover {
            self.hover = hover;
            // The chip names the base where the sequence is at hand.
            self.hover_base = hover.and_then(|h| self.seq_cache_base(h));
        }
        if self.hover.is_some() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        }
    }

    /// The base of nucleotide `i` from what is already read (the full-atom build's sequence or
    /// the design's), without reading anything.
    fn seq_cache_base(&self, i: u32) -> Option<char> {
        let n = self.loaded.as_ref()?.scene.n_nt;
        if let Some(v) = self.atoms.get(self.atoms_geometry()) {
            if v.build.seq.len() == n {
                return v.build.seq.get(i as usize).copied();
            }
        }
        let tile = &self.seq_cache.as_ref()?.1;
        if tile.len() == n {
            return tile.get(i as usize).copied();
        }
        let p = self.solved.as_ref()?.case.assembly.as_ref()?;
        let k = p.layout.copy_of(i as usize);
        (p.layout.total() == n && !p.copy_designs.contains_key(&k) && p.layout.len(k) == tile.len())
            .then(|| tile.get(i as usize - p.layout.start(k)).copied())
            .flatten()
    }

    /// The keys of a selection, while no text field or other control has the keyboard: the
    /// left and right arrows step to the 5' and 3' neighbor, P to the partner, Escape lets go.
    pub(crate) fn nt_keys(&mut self, ctx: &egui::Context) {
        if self.selection.is_none()
            || ctx.egui_wants_keyboard_input()
            || ctx.memory(|m| m.focused().is_some())
        {
            return;
        }
        let Some(r) = self.nt_report.as_ref().filter(|r| Some(r.nt) == self.selection) else {
            return;
        };
        let (esc, left, right, p) = ctx.input(|i| {
            (
                i.key_pressed(egui::Key::Escape),
                i.key_pressed(egui::Key::ArrowLeft),
                i.key_pressed(egui::Key::ArrowRight),
                i.key_pressed(egui::Key::P),
            )
        });
        let to = if esc {
            Some(None)
        } else if left {
            r.prime5.map(|s| Some(s.nt))
        } else if right {
            r.prime3.map(|s| Some(s.nt))
        } else if p {
            r.partner.map(|s| Some(s.nt))
        } else {
            None
        };
        if let Some(to) = to {
            self.select_nt(to, None);
        }
    }

    /// Glide the camera onto the point the card's Center asked for, a step a frame.
    pub(crate) fn glide(&mut self, ctx: &egui::Context) {
        let Some(to) = self.glide_to else { return };
        let dt = ctx.input(|i| i.stable_dt).min(0.1);
        if self.camera.glide_to(to, dt) {
            ctx.request_repaint();
        } else {
            self.glide_to = None;
        }
    }

    /// The card over the view's right side describing the selected nucleotide: what it is and
    /// where, what it pairs with, its neighbors on both strands, how the relax moved it, and,
    /// once full atoms are built, its sugar, glycosidic and backbone conformation and how it
    /// pairs and stacks. One line a measure.
    #[allow(clippy::too_many_lines)]
    pub(crate) fn nt_card(&mut self, ui: &egui::Ui, rect: egui::Rect) {
        let Some(r) = self.nt_report.clone().filter(|r| Some(r.nt) == self.selection) else {
            return;
        };
        let pal = theme::of(ui);
        let have_atoms = self.atoms.get(self.atoms_geometry()).is_some();
        let building = self.atomistic_job.is_some();
        let can_build = self.solved.is_some() && !building;
        // The structure row: the conformation once there are atoms, and in Inspect a way to them.
        let structure_row = r.conformation.is_some() || building || self.step == Step::Inspect;
        let mut action: Option<CardAction> = None;
        let max_h = (rect.height() - 24.0).max(160.0);
        let at = egui::pos2(rect.right() - CARD_W - 12.0, rect.top() + 12.0);
        egui::Area::new(egui::Id::new("nt_card")).order(egui::Order::Middle).fixed_pos(at).show(
            ui.ctx(),
            |ui| {
                // An area's content is held to the size it had last frame; this lets the card
                // grow to its content (and no taller than the view).
                ui.set_max_height(max_h);
                egui::Frame::NONE
                    .fill(pal.raised)
                    .stroke(egui::Stroke::new(1.0, pal.line))
                    .corner_radius(12)
                    .inner_margin(egui::Margin::symmetric(14, 10))
                    .shadow(egui::Shadow {
                        offset: [0, 4],
                        blur: 14,
                        spread: 0,
                        color: egui::Color32::from_black_alpha(60),
                    })
                    .show(ui, |ui| {
                        ui.set_width(CARD_W - 28.0);
                        ui.spacing_mut().item_spacing.y = 3.0;
                        card_head(ui, pal, &r, &mut action);
                        ui.add_space(4.0);
                        ui.separator();
                        egui::ScrollArea::vertical()
                            .max_height(max_h - 100.0)
                            .auto_shrink([false, true])
                            .show(ui, |ui| {
                                card_rows(ui, pal, &r);
                                if structure_row {
                                    keyed(ui, pal, "Structure", |ui| {
                                        if let Some(c) = &r.conformation {
                                            card_structure(ui, pal, c);
                                        } else if building {
                                            line(ui, "Building full atoms…", pal.text_dim);
                                        } else if have_atoms {
                                            line(ui, "Not in the full-atom model", pal.text_dim);
                                        } else {
                                            ui.horizontal(|ui| {
                                                ui.label(txt("Needs full atoms", pal.text_dim));
                                                let b = egui::Button::new(txt("Build", pal.text))
                                                    .small();
                                                if ui
                                                    .add_enabled(can_build, b)
                                                    .on_disabled_hover_text(
                                                        "Relax the design first",
                                                    )
                                                    .clicked()
                                                {
                                                    action = Some(CardAction::BuildAtoms);
                                                }
                                            });
                                        }
                                    });
                                }
                            });
                    });
            },
        );
        match action {
            Some(CardAction::Select(to)) => self.select_nt(to, None),
            Some(CardAction::Center) => self.glide_to = self.drawn_at(r.nt),
            Some(CardAction::BuildAtoms) => {
                self.representation = Representation::Atomistic;
                self.start_atomistic(AtomisticIntent::View);
            }
            None => {}
        }
    }
}
