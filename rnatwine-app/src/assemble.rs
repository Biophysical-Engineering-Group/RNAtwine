//! The Assemble tab's tube/sheet and dendrimer panels.
//!
//! Plain functions over their own UI state, so `app.rs` only dispatches to them and acts
//! on what they return.
//!
//! Long-form notes: docs/app.md
use std::path::PathBuf;

use egui::RichText;
use rnatwine_core::analysis::lattice_score::LatticeScore;
use rnatwine_core::model::lattice::{Face, Lattice, Template, DEFAULT_INFLATE};
use rnatwine_run::session::{self, GrowthParams};

/// Which of the Assemble tab's three setups is showing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AssembleMode {
    /// Copies joined by an explicit list: rings, chains, configs.
    #[default]
    Copies,
    /// A checkerboard tube or open sheet.
    Lattice,
    /// Dendrimer growth.
    Dendrimer,
    /// Relaxed runs as blocks of one assembly (`app/blocks_card.rs`).
    Blocks,
}

/// The tube/sheet setup.
#[derive(Debug, Clone)]
pub struct LatticeUi {
    /// Rows around the tube or across the sheet.
    pub rows: usize,
    /// Tiles along each row.
    pub length: usize,
    /// A closed tube (true) or an open sheet.
    pub closed: bool,
    /// Seam offset, tiles.
    pub seam: i64,
    /// Site to the row above.
    pub up_site: String,
    /// Site to the row below.
    pub down_site: String,
    /// Which side faces out.
    pub face: Face,
    /// Start inflation.
    pub inflate: f64,
    /// Start template.
    pub template: Template,
}

impl Default for LatticeUi {
    fn default() -> Self {
        Self {
            rows: 12,
            length: 6,
            closed: true,
            seam: 0,
            up_site: String::new(),
            down_site: String::new(),
            face: Face::Back,
            inflate: DEFAULT_INFLATE,
            template: Template::Staged,
        }
    }
}

impl LatticeUi {
    /// The panel's settings for `l`, so a saved or loaded lattice shows as it was set.
    #[must_use]
    pub fn from_lattice(l: &Lattice) -> Self {
        Self {
            rows: l.rows,
            length: l.length,
            closed: l.closed,
            seam: l.seam,
            up_site: l.up_site.clone(),
            down_site: l.down_site.clone(),
            face: l.face,
            inflate: l.inflate,
            template: l.template,
        }
    }

    /// The lattice these settings describe, or why not.
    ///
    /// # Errors
    /// Whatever [`Lattice::check`] refuses.
    pub fn to_lattice(&self) -> Result<Lattice, String> {
        let l = Lattice {
            rows: self.rows,
            length: self.length,
            closed: self.closed,
            seam: if self.closed { self.seam } else { 0 },
            up_site: self.up_site.clone(),
            down_site: self.down_site.clone(),
            face: self.face,
            inflate: self.inflate,
            template: self.template,
        };
        l.check().map_err(|e| e.to_string())?;
        Ok(l)
    }
}

/// What the tube/sheet panel asked for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LatticeAction {
    /// Nothing.
    None,
    /// Relax the lattice.
    Relax,
    /// Write the starting structure, unrelaxed.
    ExportStart,
}

/// `90 s`, `12 min`, `3.4 h`.
#[must_use]
pub fn fmt_duration(s: f64) -> String {
    if s < 90.0 {
        format!("{s:.0} s")
    } else if s < 5400.0 {
        format!("{:.0} min", s / 60.0)
    } else {
        format!("{:.1} h", s / 3600.0)
    }
}

/// The tube/sheet controls. `sites` are the design's connector keys; `copy_nt` its
/// nucleotides per tile; `busy` while a job runs.
pub fn lattice_controls(
    ui: &mut egui::Ui,
    st: &mut LatticeUi,
    sites: &[String],
    copy_nt: Option<usize>,
    busy: bool,
) -> LatticeAction {
    ui.label(
        RichText::new(
            "A checkerboard of copies of this tile: each tile joins the row above and the \
                 row below, half a tile along, through two of its connectors.",
        )
        .small()
        .italics(),
    );
    if sites.len() < 2 {
        ui.colored_label(
            crate::theme::warn(ui),
            "This design declares fewer than two connectors, so it cannot tile a lattice.",
        );
        return LatticeAction::None;
    }
    if !sites.contains(&st.up_site) {
        st.up_site = if sites.iter().any(|s| s == "2") { "2".into() } else { sites[1].clone() };
    }
    if !sites.contains(&st.down_site) || st.down_site == st.up_site {
        st.down_site = sites
            .iter()
            .find(|s| **s != st.up_site && *s == "1")
            .or_else(|| sites.iter().find(|s| **s != st.up_site))
            .cloned()
            .unwrap_or_default();
    }
    egui::Grid::new("lattice_grid").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
        ui.label("shape");
        ui.horizontal(|ui| {
            ui.radio_value(&mut st.closed, true, "tube");
            ui.radio_value(&mut st.closed, false, "open sheet");
        });
        ui.end_row();
        ui.label("site to the row above");
        egui::ComboBox::from_id_salt("up_site").selected_text(st.up_site.clone()).show_ui(ui, |ui| {
            for s in sites {
                ui.selectable_value(&mut st.up_site, s.clone(), s);
            }
        });
        ui.end_row();
        ui.label("site to the row below");
        egui::ComboBox::from_id_salt("down_site").selected_text(st.down_site.clone()).show_ui(ui, |ui| {
            for s in sites {
                ui.selectable_value(&mut st.down_site, s.clone(), s);
            }
        });
        ui.end_row();
        ui.label(if st.closed { "rows around" } else { "rows across" });
        let step = if st.closed { 2.0 } else { 1.0 };
        ui.add(egui::DragValue::new(&mut st.rows).range(2..=64).speed(0.2).suffix(" rows"))
            .on_hover_text("A closed tube needs an even number: an odd count cannot close the checkerboard.");
        if st.closed && st.rows % 2 == 1 {
            st.rows += 1;
        }
        let _ = step;
        ui.end_row();
        ui.label("tiles along each row");
        ui.add(egui::DragValue::new(&mut st.length).range(1..=200).speed(0.2));
        ui.end_row();
        if st.closed {
            ui.label("seam offset");
            ui.add(egui::DragValue::new(&mut st.seam).range(-6..=6).speed(0.1).suffix(" tiles"))
                .on_hover_text("0 is a straight tube; any other value closes it as a spiral.");
            ui.end_row();
            ui.label("face outward");
            ui.horizontal(|ui| {
                ui.radio_value(&mut st.face, Face::Back, "back").on_hover_text(
                    "The tile's back face points out of the tube.",
                );
                ui.radio_value(&mut st.face, Face::Front, "front");
            });
            ui.end_row();
            ui.label("start inflation");
            ui.add(egui::Slider::new(&mut st.inflate, 1.0..=2.0).fixed_decimals(2))
                .on_hover_text("The start cylinder's radius over the closed lattice's own, so tiles start clear of each other.");
            ui.end_row();
        }
        ui.label("start template");
        egui::ComboBox::from_id_salt("template").selected_text(st.template.as_str()).show_ui(ui, |ui| {
            ui.selectable_value(&mut st.template, Template::Staged, "staged")
                .on_hover_text("Start from one relaxed tile: the default for a lattice.");
            ui.selectable_value(&mut st.template, Template::Drawn, "drawn")
                .on_hover_text("Start from the tile as drawn, loops open. Large tubes relax poorly from \
                     it.");
        });
        ui.end_row();
    });
    let lat = st.to_lattice();
    match &lat {
        Ok(l) => {
            let joins = l.joins();
            let seams = joins.iter().filter(|j| j.seam).count();
            let nt = copy_nt.map_or(String::new(), |n| format!(", {} nt", n * l.copies()));
            ui.label(format!(
                "{} tiles, {} joins ({} across the seam){nt}",
                l.copies(),
                joins.len(),
                seams
            ));
        }
        Err(e) => {
            ui.colored_label(crate::theme::alert(ui), e);
        }
    }
    let ok = lat.is_ok() && !busy;
    let mut act = LatticeAction::None;
    ui.horizontal(|ui| {
        if ui.add_enabled(ok, egui::Button::new("Relax")).clicked() {
            act = LatticeAction::Relax;
        }
        if ui
            .add_enabled(ok, egui::Button::new("Export start structure..."))
            .on_hover_text("Write the starting structure (mmCIF) to look at before relaxing.")
            .clicked()
        {
            act = LatticeAction::ExportStart;
        }
    });
    act
}

/// The interior score of a relaxed lattice, for the Results tab.
pub fn score_view(ui: &mut egui::Ui, sc: &LatticeScore) {
    egui::Grid::new("lattice_score").striped(true).num_columns(2).show(ui, |ui| {
        ui.label("interior tiles");
        ui.label(sc.interior_tiles.to_string());
        ui.end_row();
        ui.label("interior joins formed");
        let all = sc.interior_formed == sc.interior_joins;
        ui.label(RichText::new(format!("{}/{}", sc.interior_formed, sc.interior_joins)).color(if all { crate::theme::of(ui).text_dim } else { crate::theme::warn(ui) }));
        ui.end_row();
        ui.label("median twist error");
        ui.label(format!("{:.2} deg", sc.interior_twist_median_deg));
        ui.end_row();
        if let (Some(m), Some(p)) = (sc.tile_dev_median_a, sc.tile_dev_p90_a) {
            ui.label("tile deformation vs free tile");
            ui.label(format!("{m:.1} A median, {p:.1} A p90"));
            ui.end_row();
        }
        if let Some(b) = sc.tile_bend_median_deg {
            ui.label("tile bend-twist");
            ui.label(format!("{b:.1} deg median"));
            ui.end_row();
        }
        ui.label("unjoined contacts");
        ui.label(
            RichText::new(format!("{} ({} tile pairs)", sc.unjoined_contacts, sc.unjoined_tile_pairs))
                .color(if sc.unjoined_contacts > 0 { crate::theme::warn(ui) } else { crate::theme::of(ui).text_dim }),
        )
        .on_hover_text("Sites of two tiles that share no join, closer than 0.6 nm: the lattice has folded through itself.");
        ui.end_row();
        if let Some(c) = &sc.cylinder {
            ui.label("circumference");
            ui.label(format!("{:.1} nm (radius {:.2} nm, scatter {:.2} nm)", c.circumference_nm, c.radius_nm, c.rms_nm));
            ui.end_row();
            ui.label("width if flattened");
            ui.label(format!("{:.1} nm", c.flattened_width_nm))
                .on_hover_text("Half the circumference: what an AFM image of a collapsed tube measures.");
            ui.end_row();
        }
    });
    ui.label(RichText::new("Measured on the interior tiles.").small().italics());
}

/// Dendrimer settings the growth parameters do not carry.
#[derive(Debug, Clone, Default)]
pub struct DendrimerUi {
    /// Grow until stopped (or the time limit).
    pub unbounded: bool,
    /// Hold a density target.
    pub use_density: bool,
    /// The target, mg/mL.
    pub mg_ml: f64,
    /// Write snapshots.
    pub snapshots: bool,
    /// Where.
    pub snapshot_dir: Option<PathBuf>,
    /// Every how many copies.
    pub snapshot_every: usize,
    /// Resume from a snapshot's join list and positions.
    pub resume: Option<(PathBuf, PathBuf)>,
    /// Copies in the resumed snapshot.
    pub resume_copies: usize,
}

/// The dendrimer controls. Returns true when Grow was clicked. `copy_nt` is the tile's
/// nucleotides, for the time estimate.
pub fn dendrimer_controls(
    ui: &mut egui::Ui,
    g: &mut GrowthParams,
    d: &mut DendrimerUi,
    copy_nt: Option<usize>,
    busy: bool,
) -> bool {
    ui.label(
        RichText::new(
            "Units are added and the structure relaxed between, each attaching to a free arm \
             whose best orientation is acceptable. Growth produces its own join list, adopted \
             here when the run finishes.",
        )
        .small()
        .italics(),
    );
    if d.mg_ml <= 0.0 {
        d.mg_ml = 30.0;
    }
    if d.snapshot_every == 0 {
        d.snapshot_every = 10;
    }
    egui::Grid::new("dendrimer_grid").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
        ui.label("stop at");
        ui.horizontal(|ui| {
            ui.checkbox(&mut d.unbounded, "no copy limit");
            if !d.unbounded {
                ui.add(egui::DragValue::new(&mut g.copies).range(2..=5000).speed(1.0).suffix(" copies"));
            }
        });
        ui.end_row();
        ui.label("time limit");
        let mut mins = g.seconds.map_or(0.0, |v| v / 60.0);
        if ui.add(egui::DragValue::new(&mut mins).range(0.0..=10080.0).speed(5.0).suffix(" min (0 = none)")).changed() {
            g.seconds = if mins <= 0.0 { None } else { Some(mins * 60.0) };
        }
        ui.end_row();
        ui.label("units per relax");
        ui.add(egui::DragValue::new(&mut g.chunk).range(1..=50).speed(0.1))
            .on_hover_text("1 relaxes after every unit. Larger chunks are several times faster; at 1 it reproduces unit-by-unit growth exactly.");
        ui.end_row();
        ui.label("density target");
        ui.horizontal(|ui| {
            ui.checkbox(&mut d.use_density, "");
            ui.add_enabled(d.use_density, egui::DragValue::new(&mut d.mg_ml).range(1.0..=500.0).speed(0.5).suffix(" mg/mL"));
        })
        .response
        .on_hover_text("Converted to an occupancy from the design's own sequence. Off: the plain compactness preference.");
        ui.end_row();
        ui.label("seed");
        ui.add(egui::DragValue::new(&mut g.seed).range(0..=9999));
        ui.end_row();
        ui.label("snapshots");
        ui.horizontal(|ui| {
            ui.checkbox(&mut d.snapshots, "every");
            ui.add_enabled(d.snapshots, egui::DragValue::new(&mut d.snapshot_every).range(1..=1000).suffix(" copies"));
            if ui.add_enabled(d.snapshots, egui::Button::new("folder...")).clicked() {
                if let Some(p) = rfd::FileDialog::new().pick_folder() {
                    d.snapshot_dir = Some(p);
                }
            }
        });
        ui.end_row();
        if d.snapshots {
            ui.label("");
            ui.label(RichText::new(d.snapshot_dir.as_ref().map_or("no folder chosen".to_string(), |p| p.display().to_string())).small());
            ui.end_row();
        }
        ui.label("resume from");
        ui.horizontal(|ui| {
            if ui.button("snapshot...").on_hover_text("Pick a snapshot's join list (.toml); its positions (.pos, else .cif) are found beside it.").clicked() {
                if let Some(jp) = rfd::FileDialog::new().add_filter("join list", &["toml"]).pick_file() {
                    let pos = jp.with_extension("pos");
                    let from = if pos.exists() { pos } else { jp.with_extension("cif") };
                    let copies = std::fs::read_to_string(&jp)
                        .ok()
                        .and_then(|t| t.parse::<toml::Table>().ok())
                        .and_then(|t| t.get("assembly").and_then(|a| a.get("copies")).and_then(toml::Value::as_integer))
                        .unwrap_or(0);
                    d.resume_copies = usize::try_from(copies).unwrap_or(0);
                    d.resume = Some((jp, from));
                }
            }
            if d.resume.is_some() && ui.button("clear").clicked() {
                d.resume = None;
                d.resume_copies = 0;
            }
        });
        ui.end_row();
        if let Some((jp, fp)) = &d.resume {
            ui.label("");
            ui.label(RichText::new(format!(
                "{} copies from {}; positions {} ({})",
                d.resume_copies,
                jp.file_name().map_or(String::new(), |f| f.to_string_lossy().into_owned()),
                fp.file_name().map_or(String::new(), |f| f.to_string_lossy().into_owned()),
                if fp.extension().is_some_and(|e| e == "pos") { "exact" } else { "approximate, from C1' sites" }
            ))
            .small());
            ui.end_row();
        }
    });
    egui::CollapsingHeader::new("placement details").default_open(false).show(ui, |ui| {
        ui.add(egui::Slider::new(&mut g.density_weight, 0.0..=1.0).text("density weight (1 most compact)"));
        ui.add(egui::Slider::new(&mut g.max_overlap, 0.0..=0.5).text("overlap tolerance, fraction of a unit"));
        ui.add(egui::Slider::new(&mut g.site_sample, 1..=48).text("sites scored per round"));
        ui.add(egui::Slider::new(&mut g.conformers, 1..=4).text("conformers"));
        if g.conformers > 1 {
            ui.colored_label(crate::theme::alert(ui), "Above 1 a new unit may arrive in a relaxed copy's body; measured on 6 copies it cost 88x the energy and collapsed the structure.");
        }
    });
    g.target_mg_ml = d.use_density.then_some(d.mg_ml);
    if d.use_density {
        g.target_occupancy = None;
    }
    g.snapshot =
        if d.snapshots { d.snapshot_dir.clone().map(|p| (p, d.snapshot_every)) } else { None };
    g.resume = d.resume.clone();
    let from = if d.resume.is_some() { d.resume_copies.max(1) } else { 1 };
    let target = if d.unbounded { 0 } else { g.copies };
    ui.separator();
    match copy_nt {
        Some(nt) => {
            let basis = "estimated from 825 growth steps of the density runs on this machine (8 at a time); \
                         one tile's timing can differ by ~30%";
            if target > from {
                let e = session::growth_time_estimate(nt, from, target, g.chunk);
                let capped = g.seconds.is_some_and(|s| s < e.seconds);
                ui.label(
                    RichText::new(format!(
                        "Estimated time: about {} ({} - {}) for {} copies, {} relaxation(s){}",
                        fmt_duration(e.seconds),
                        fmt_duration(e.low_s),
                        fmt_duration(e.high_s),
                        target,
                        e.relaxes,
                        if capped { " - the time limit will stop it first" } else { "" }
                    ))
                    .strong(),
                )
                .on_hover_text(basis);
            } else if let Some(s) = g.seconds {
                let n = session::growth_copies_within(nt, from, s, g.chunk);
                ui.label(
                    RichText::new(format!(
                        "In {} it should reach about {} copies",
                        fmt_duration(s),
                        n
                    ))
                    .strong(),
                )
                .on_hover_text(basis);
            } else {
                let (n1, n12) = (
                    session::growth_copies_within(nt, from, 3600.0, g.chunk),
                    session::growth_copies_within(nt, from, 43200.0, g.chunk),
                );
                ui.label(
                    RichText::new(format!(
                        "Runs until stopped: about {n1} copies after 1 h, {n12} after 12 h"
                    ))
                    .strong(),
                )
                .on_hover_text(basis);
            }
        }
        None => {
            ui.label("Load a design for a time estimate.");
        }
    }
    let blocked = d.snapshots && d.snapshot_dir.is_none();
    if blocked {
        ui.colored_label(
            crate::theme::warn(ui),
            "Choose a snapshot folder, or turn snapshots off.",
        );
    }
    g.copies = if d.unbounded { 0 } else { g.copies.max(2) };
    let clicked = ui.add_enabled(!busy && !blocked, egui::Button::new("Grow")).clicked();
    if !d.unbounded && g.copies == 0 {
        g.copies = 2;
    }
    clicked
}

// ── kissing-loop roles ──────────────────────────────────────────────────────

use rnatwine_core::model::loop_roles::{self as lr, LoopInfo, Role};

/// The loop table's own UI state.
#[derive(Debug, Clone, Default)]
pub struct LoopTableUi {
    /// Show only loops whose key contains this.
    pub filter: String,
    /// The drawn-closed remainder is expanded.
    pub show_rest: bool,
    /// The loop picked in the table or the view.
    pub focus: Option<String>,
    /// Scroll the focused row into view on the next frame (set when the pick came from
    /// the 3D view).
    pub scroll_to_focus: bool,
    /// Hide the loop keys drawn in the 3D view.
    pub hide_labels: bool,
}

/// What the loop table asks the app to do.
#[derive(Debug, Clone, PartialEq)]
pub enum LoopAction {
    /// Give these loops this role (edits the run's given roles).
    Set(Vec<String>, Role),
    /// Pick a loop: highlight it in the view.
    Focus(String),
    /// Turn the camera to the loop.
    Centre(String),
    /// Write the roles beside the design.
    Save,
    /// Drop this session's edits.
    Revert,
    /// Close this loop in its other isomer (`true`) or as drawn (`clasp_isomer_other`).
    Isomer(String, bool),
}

/// The height of a loop's row in the loop table: one line of controls.
const ROW_H: f32 = 28.0;

fn role_cell(ui: &mut egui::Ui, l: &LoopInfo, out: &mut Vec<LoopAction>) {
    for r in [Role::Close, Role::Open, Role::Join] {
        let hint = match r {
            Role::Close => "The two halves pair with each other on this tile: a closing restraint.",
            Role::Open => "Left free.",
            Role::Join => "A connector to another copy: free on a lone tile, joined between copies in an assembly.",
        };
        let chosen = l.role == r && !l.undecided();
        let label = RichText::new(r.as_str()).size(ROW_TEXT);
        if ui.selectable_label(chosen, label).on_hover_text(hint).clicked() {
            // Any touch of a row shows its loop in the view.
            out.push(LoopAction::Focus(l.key.clone()));
            if !chosen {
                out.push(LoopAction::Set(vec![l.key.clone()], r));
            }
        }
    }
}

const ISOMER_HINT: &str =
    "Close this loop in its other isomer, like hands clasped with the other thumb on top. On \
     the six-helix bundle the clasp in this isomer gives the young conformer (7PTK), and on \
     its dimer the arrangement of 9ZCC. Applies at the next relax.";

/// The text size inside the loop table's rows, points: under the body size, so a row is one
/// short line.
const ROW_TEXT: f32 = 14.0;

/// One loop on one line of a fixed height (the long list is drawn by rows): its key, its role,
/// its isomer, and how far apart its halves are drawn, with a dot when its role was edited.
/// The rest of what the row used to spell out (the length, where the halves lie, where the
/// role came from) is on the key's hover. A click on the key finds the loop in the view, and a
/// second click turns the view to it.
fn loop_row(
    ui: &mut egui::Ui,
    l: &LoopInfo,
    focused: bool,
    scroll: bool,
    other: bool,
    out: &mut Vec<LoopAction>,
) {
    let pal = crate::theme::of(ui);
    let warn = crate::theme::warn(ui);
    let small = |t: &str| RichText::new(t).size(ROW_TEXT);
    ui.allocate_ui(egui::vec2(ui.available_width(), ROW_H), |ui| {
        ui.set_min_height(ROW_H);
        ui.horizontal_centered(|ui| {
            ui.spacing_mut().item_spacing.x = 5.0;
            ui.spacing_mut().interact_size.y = ROW_H - 4.0;
            ui.spacing_mut().button_padding = egui::vec2(7.0, 1.0);
            let [(a0, a1), (b0, b1)] = l.halves;
            let source = if l.undecided() {
                "needs a role before the relax".to_string()
            } else {
                match l.source {
                    lr::Source::Given if l.changed() => "role edited this session".to_string(),
                    s => format!("role: {}", s.as_str()),
                }
            };
            let about = format!(
                "{} bp, nt {a0}–{a1} and {b0}–{b1}, drawn {:.1} nm apart; {source}.\n\
                 Click to find it in the view, again to center the view on it.",
                l.bp, l.drawn_nm
            );
            let name = small(&l.key).monospace().strong();
            let name = if l.undecided() { name.color(warn) } else { name };
            let key = ui
                .add_sized([46.0, ROW_H - 4.0], egui::Button::new(name).selected(focused))
                .on_hover_text(about);
            if key.clicked() {
                out.push(if focused {
                    LoopAction::Centre(l.key.clone())
                } else {
                    LoopAction::Focus(l.key.clone())
                });
            }
            if focused && scroll {
                key.scroll_to_me(Some(egui::Align::Center));
            }
            egui::Frame::NONE
                .fill(pal.window)
                .stroke(egui::Stroke::new(1.0, pal.line))
                .corner_radius(crate::theme::RADIUS)
                .inner_margin(egui::Margin::same(2))
                .show(ui, |ui| {
                    ui.spacing_mut().item_spacing.x = 1.0;
                    ui.horizontal(|ui| role_cell(ui, l, out));
                });
            let isomer = egui::Button::new(small("isomer")).selected(other);
            if ui.add(isomer).on_hover_text(ISOMER_HINT).clicked() {
                out.push(LoopAction::Focus(l.key.clone()));
                out.push(LoopAction::Isomer(l.key.clone(), !other));
            }
            // How far apart the halves are drawn, at the right, while there is room for it.
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let edited = !l.undecided() && matches!(l.source, lr::Source::Given) && l.changed();
                if edited {
                    let (dot, _) =
                        ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                    ui.painter().circle_filled(dot.center(), 3.5, pal.wood_fill);
                }
                if ui.available_width() >= 46.0 {
                    let c = if l.drawn_open() { warn } else { pal.text_dim };
                    ui.label(small(&format!("{:.0} nm", l.drawn_nm)).color(c))
                        .on_hover_text("How far apart the two halves are in the drawing.");
                }
            });
        });
    });
}

/// The loop table: loops needing a decision first, the drawn-closed rest collapsed.
///
/// Scales to hundreds of loops: the top group is only the loops drawn open or changed from
/// their default, and the rest is a virtualised list drawn only where it is visible.
pub fn loop_table(
    ui: &mut egui::Ui,
    t: &mut LoopTableUi,
    loops: &[LoopInfo],
    saved_file: Option<&std::path::Path>,
    edited: bool,
    isomer_other: &str,
) -> Vec<LoopAction> {
    let mut out = Vec::new();
    let others = rnatwine_core::model::clasp::isomer_keys(isomer_other);
    let other = |l: &LoopInfo| others.contains(&l.key.as_str());
    let n = |r: Role| loops.iter().filter(|l| !l.undecided() && l.role == r).count();
    let pending = loops.iter().filter(|l| l.undecided()).count();
    crate::theme::section(ui, "Kissing loops");
    ui.label(
        RichText::new(format!(
            "{} loops · {} close · {} open · {} join{}",
            loops.len(),
            n(Role::Close),
            n(Role::Open),
            n(Role::Join),
            if pending > 0 { format!(" · {pending} without a role") } else { String::new() }
        ))
        .small(),
    )
    .on_hover_text("Click a loop's key to find it in the view, and again to center on it.");
    if !others.is_empty() {
        ui.label(
            RichText::new(format!("Closed in the other isomer: {}", others.join(", ")))
                .small()
                .color(crate::theme::warn(ui)),
        )
        .on_hover_text(ISOMER_HINT);
    }
    ui.horizontal(|ui| {
        let mut show = !t.hide_labels;
        if ui
            .checkbox(&mut show, "keys in view")
            .on_hover_text("Draw each loop's key beside its halves in the 3D view.")
            .changed()
        {
            t.hide_labels = !show;
        }
        ui.separator();
        ui.label("find");
        ui.add(
            crate::theme::field(egui::TextEdit::singleline(&mut t.filter))
                .desired_width(90.0)
                .hint_text("loop key"),
        );
        if !t.filter.is_empty() && ui.button("x").clicked() {
            t.filter.clear();
        }
    });
    let focus = t.focus.clone();
    let scroll = std::mem::take(&mut t.scroll_to_focus);
    if !t.filter.is_empty() {
        let hits: Vec<&LoopInfo> =
            loops.iter().filter(|l| l.key.contains(t.filter.as_str())).collect();
        ui.label(RichText::new(format!("{} match(es)", hits.len())).small());
        egui::ScrollArea::vertical().id_salt("loops_found").max_height(260.0).show(ui, |ui| {
            for l in hits {
                loop_row(
                    ui,
                    l,
                    focus.as_deref() == Some(l.key.as_str()),
                    scroll,
                    other(l),
                    &mut out,
                );
            }
        });
    } else {
        let (top, rest) = lr::decision_order(loops);
        if top.is_empty() {
            ui.label(RichText::new("Every loop is closed in the drawing.").italics());
        } else {
            ui.label(
                RichText::new(format!("Needs a decision ({})", top.len())).size(ROW_TEXT).strong(),
            );
            if pending > 0 {
                ui.label(
                    RichText::new(format!("{pending} loop(s) need a role before the relax."))
                        .small()
                        .color(crate::theme::warn(ui)),
                );
            }
            egui::ScrollArea::vertical().id_salt("loops_top").max_height(260.0).show(ui, |ui| {
                for &i in &top {
                    let l = &loops[i];
                    loop_row(
                        ui,
                        l,
                        focus.as_deref() == Some(l.key.as_str()),
                        scroll,
                        other(l),
                        &mut out,
                    );
                }
            });
            if top.len() > 1 {
                ui.horizontal(|ui| {
                    ui.spacing_mut().interact_size.y = ROW_H - 4.0;
                    ui.spacing_mut().button_padding = egui::vec2(8.0, 1.0);
                    ui.label(
                        RichText::new("Set all")
                            .size(ROW_TEXT)
                            .color(crate::theme::of(ui).text_dim),
                    );
                    for r in [Role::Close, Role::Open, Role::Join] {
                        if ui.button(RichText::new(r.as_str()).size(ROW_TEXT)).clicked() {
                            out.push(LoopAction::Set(
                                top.iter().map(|&i| loops[i].key.clone()).collect(),
                                r,
                            ));
                        }
                    }
                });
            }
        }
        if !rest.is_empty() {
            let focus_in_rest =
                focus.as_ref().is_some_and(|f| rest.iter().any(|&i| &loops[i].key == f));
            if scroll && focus_in_rest {
                t.show_rest = true;
            }
            let max = rest.iter().map(|&i| loops[i].drawn_nm).fold(0.0_f64, f64::max);
            let head = egui::CollapsingHeader::new(format!(
                "{} more, closed in the drawing (within {max:.1} nm)",
                rest.len()
            ))
            .id_salt("loops_rest")
            .open(Some(t.show_rest))
            .show(ui, |ui| {
                let mut sa =
                    egui::ScrollArea::vertical().id_salt("loops_rest_list").max_height(240.0);
                if let (true, Some(f)) = (scroll, focus.as_ref()) {
                    if let Some(k) = rest.iter().position(|&i| &loops[i].key == f) {
                        let step = ROW_H + ui.spacing().item_spacing.y;
                        sa = sa.vertical_scroll_offset((k as f32 * step - 100.0).max(0.0));
                    }
                }
                sa.show_rows(ui, ROW_H, rest.len(), |ui, range| {
                    for &i in &rest[range] {
                        let l = &loops[i];
                        loop_row(
                            ui,
                            l,
                            focus.as_deref() == Some(l.key.as_str()),
                            false,
                            other(l),
                            &mut out,
                        );
                    }
                });
            });
            if head.header_response.clicked() {
                t.show_rest = !t.show_rest;
            }
        }
    }
    ui.horizontal(|ui| {
        let tip = match saved_file {
            Some(p) => format!("Overwrites {}", p.display()),
            None => "Save the roles beside the design (<name>.loops.toml); later runs use them."
                .to_string(),
        };
        if ui
            .add_enabled(
                edited || saved_file.is_none(),
                egui::Button::new("Save roles with design"),
            )
            .on_hover_text(tip)
            .clicked()
        {
            out.push(LoopAction::Save);
        }
        if ui
            .add_enabled(edited, egui::Button::new("Revert"))
            .on_hover_text("Drop this session's role edits.")
            .clicked()
        {
            out.push(LoopAction::Revert);
        }
        ui.label(
            RichText::new(match (saved_file.is_some(), edited) {
                (_, true) => "edited, not saved",
                (true, false) => "saved roles",
                (false, false) => "default roles",
            })
            .small()
            .italics(),
        );
    });
    out
}

/// Distance between two points, in their units.
#[must_use]
pub fn dist3(a: [f32; 3], b: [f32; 3]) -> f32 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// What the start screen or the saved-setups row asked for.
#[derive(Debug, Clone, PartialEq)]
pub enum StartChoice {
    /// Build this kind of thing; `true` for the tile alone.
    Mode(AssembleMode, bool),
    /// Load this saved setup.
    Load(PathBuf),
    /// Save the current setup under this name.
    Save(String),
}

/// A choice as a card the width of the panel: a title and one wrapped line under it, with a
/// badge to the right of the title when there is one. True when it was clicked.
pub fn card(ui: &mut egui::Ui, title: &str, line: &str, badge: Option<&str>) -> bool {
    let pal = crate::theme::of(ui);
    let frame = egui::Frame::NONE
        .fill(pal.raised)
        .stroke(egui::Stroke::new(1.0, pal.line))
        .corner_radius(8)
        .inner_margin(egui::Margin::symmetric(12, 8));
    let width = ui.available_width() - 26.0;
    let inner = frame.show(ui, |ui| {
        ui.set_width(width);
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(title).strong());
            if let Some(b) = badge {
                ui.label(RichText::new(b).small().color(pal.gold_text));
            }
        });
        if !line.is_empty() {
            ui.label(RichText::new(line).small().color(pal.text_dim));
        }
    });
    let resp =
        ui.interact(inner.response.rect, ui.id().with(("card", title)), egui::Sense::click());
    if resp.hovered() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        let edge = egui::Stroke::new(1.5, pal.accent_text);
        ui.painter().rect_stroke(resp.rect, 8, edge, egui::epaint::StrokeKind::Inside);
    }
    resp.clicked()
}

/// A thing to set up: its mode, whether it is the tile alone, its title and one line on it.
type Choice = (AssembleMode, bool, &'static str, &'static str);

/// The Build step's first page: this design's saved setups, then the kinds of thing to set
/// up from scratch. `saved` carries each setup's name, file, what it builds and how many of
/// its settings are not the adopted ones.
pub fn start_screen(
    ui: &mut egui::Ui,
    design: &str,
    saved: &[(String, PathBuf, String, usize)],
) -> Option<StartChoice> {
    let mut out = None;
    if !saved.is_empty() {
        crate::theme::section(ui, format!("Saved setups for {design}"));
        for (name, p, what, moved) in saved {
            let badge = (*moved > 0).then(|| format!("{moved} non-standard setting(s)"));
            if card(ui, name, what, badge.as_deref()) {
                out = Some(StartChoice::Load(p.clone()));
            }
        }
        ui.add_space(10.0);
    }
    crate::theme::section(ui, "Set one up");
    // One card for each kind of build, its description saying what is relaxed.
    let kinds: [Choice; 4] = [
        (
            AssembleMode::Copies,
            true,
            "The tile alone",
            "One copy of this design, relaxed on its own. Each kissing loop closes or stays \
             open as its role says.",
        ),
        (
            AssembleMode::Copies,
            false,
            "Dimer, ring or chain",
            "Two or more copies of this design, joined through the connector loops you pick: \
             a dimer, an open chain or a closed ring.",
        ),
        (
            AssembleMode::Lattice,
            false,
            "Tube or sheet",
            "A checkerboard lattice of this tile, joined through two connector sites: rolled \
             into a closed tube, or laid flat as an open sheet.",
        ),
        (
            AssembleMode::Blocks,
            false,
            "From runs",
            "Relaxed runs as blocks of one larger assembly, each placed by a rigid fit at its \
             joins. It relaxes on the drawing's rests; the runs give only the start.",
        ),
    ];
    for (mode, alone, title, blurb) in kinds {
        if card(ui, title, blurb, None) {
            out = Some(StartChoice::Mode(mode, alone));
        }
    }
    out
}

/// The saved-setups row above a setup panel: load one, or save the current setup by name.
pub fn setups_row(
    ui: &mut egui::Ui,
    saved: &[(String, PathBuf)],
    name: &mut String,
    can_save: Result<(), &str>,
) -> Option<StartChoice> {
    let mut out = None;
    ui.horizontal(|ui| {
        egui::ComboBox::from_id_salt("saved_setups")
            .selected_text(if saved.is_empty() {
                "no saved setups"
            } else {
                "load a saved setup..."
            })
            .show_ui(ui, |ui| {
                for (n, p) in saved {
                    if ui
                        .selectable_label(false, n)
                        .on_hover_text(p.display().to_string())
                        .clicked()
                    {
                        out = Some(StartChoice::Load(p.clone()));
                    }
                }
            });
        ui.add(
            crate::theme::field(egui::TextEdit::singleline(name))
                .hint_text("setup name")
                .desired_width(130.0),
        );
        let ok = can_save.is_ok() && !name.trim().is_empty();
        let tip = match can_save {
            Ok(()) => "Save this setup beside the design. The command line reads it too.",
            Err(why) => why,
        };
        if ui
            .add_enabled(ok, egui::Button::new("Save setup"))
            .on_hover_text(tip)
            .on_disabled_hover_text(tip)
            .clicked()
        {
            out = Some(StartChoice::Save(name.trim().to_string()));
        }
    });
    out
}
