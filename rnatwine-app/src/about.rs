//! What the About window says: what RNAtwine is, its model in brief, and who made it. The
//! wording follows the paper; the model's own distances are read from `rnatwine-core`, so
//! the figures shown are the ones in use.
//!
//! Long-form notes: docs/app.md

use egui::RichText;
use rnatwine_core::analysis::report::CLASH_HARD_NM;
use rnatwine_core::solve::capsule::HELIX_RADIUS_NM;
use rnatwine_core::solve::curvature::KT_PN_NM;
use rnatwine_core::solve::steric::CONTACT_D0_NM;
use rnatwine_core::units::CROSSOVER_REST_NM;

use crate::theme;

/// The paper's title, after the name.
pub const SUBTITLE: &str =
    "Predicting the conformers and complexes of RNA nanostructures from their design";

/// What RNAtwine is and does.
pub const WHAT: [&str; 2] = [
    "RNAtwine is a minimal elastic model of RNA with one site per nucleotide. Its helices are \
     calibrated to the measured mechanics of double-stranded RNA, and its crossovers and \
     kissing loops take the geometry of deposited structures.",
    "From a design, RNAtwine relaxes single structures and assemblies, builds the states the \
     design can adopt, ranks them by energy and writes each as an all-atom model.",
];

/// The model, in three paragraphs.
pub const MODEL: [&str; 3] = [
    "Each nucleotide is one site at its center of mass. Backbone steps join successive sites, \
     rungs join the two sites of each base pair and cross-diagonals join neighboring pairs, \
     so each duplex is a truss. A helix term restrains the rise and twist of every base-pair \
     step, and an axis-bend term sets how easily stacked helices bend.",
    "A relaxation closes the kissing loops onto templates taken from deposited loops of the \
     same type. As the loops close they pull on their helices, and the strain spreads \
     through the whole structure.",
    "Helices exclude volume as chains of capsules, and one steric rule keeps nucleotides \
     from overlapping. Every parameter is the same for every design.",
];

/// Who made it, where, and under what license.
pub const CREDITS: [&str; 4] = [
    "Cody Geary",
    "Center for Molecular Biology of Heidelberg University (ZMBH)",
    "Designs are drawn with pyFuRNAce (Monari et al., Nature Communications 16, 2025).",
    "MIT License. Copyright (c) 2026 Cody Geary.",
];

/// The model's figures, name and value: the mechanics of a relaxed duplex as calibrated,
/// then the rest geometry and the steric distances in use.
#[must_use]
pub fn figures() -> Vec<(&'static str, String)> {
    vec![
        ("bending persistence length", "59\u{2013}62 nm".to_string()),
        ("stretch modulus", "345\u{2013}369 pN".to_string()),
        ("twist persistence length", "100 nm".to_string()),
        ("twist\u{2013}stretch coupling", "10.6\u{2013}12.3".to_string()),
        ("crossover rest length", format!("{CROSSOVER_REST_NM:.3} nm")),
        ("helix capsule radius", format!("{HELIX_RADIUS_NM:.2} nm")),
        ("closest approach of two sites", format!("{CONTACT_D0_NM:.2} nm")),
        ("hard clash", format!("below {CLASH_HARD_NM:.2} nm")),
        ("180KL template", "7PTQ".to_string()),
        ("120KL template", "1BJ2".to_string()),
        ("branched KL template", "8TVZ".to_string()),
        ("kT at 310 K", format!("{KT_PN_NM:.2} pN nm")),
    ]
}

/// The width of the About text, points: two columns.
pub const WIDTH: f32 = 820.0;

/// The About text: the logo, the name and title, then what RNAtwine is and its model on the left,
/// the model's figures and the credits on the right.
pub fn show(ui: &mut egui::Ui, art: Option<&crate::twine_ui::Art>) {
    let pal = theme::of(ui);
    ui.horizontal(|ui| {
        if let Some(art) = art {
            art.logo(ui, 132.0);
        }
        ui.vertical(|ui| {
            ui.add_space(30.0);
            ui.horizontal(|ui| {
                ui.label(RichText::new("RNAtwine").size(36.0).strong().color(pal.text_strong));
                ui.label(RichText::new(env!("CARGO_PKG_VERSION")).color(pal.text_dim));
            });
            ui.label(RichText::new(SUBTITLE).italics());
        });
    });
    ui.add_space(4.0);
    ui.separator();
    ui.columns(2, |col| {
        let left = egui::Layout::top_down(egui::Align::LEFT);
        col[0].with_layout(left, |ui| {
            for t in WHAT {
                ui.label(t);
                ui.add_space(6.0);
            }
            ui.label(RichText::new("The model").strong().color(pal.text_strong));
            for t in MODEL {
                ui.label(t);
                ui.add_space(6.0);
            }
        });
        col[1].with_layout(left, |ui| {
            egui::Grid::new("about_figures")
                .striped(true)
                .num_columns(2)
                .spacing([14.0, 4.0])
                .show(ui, |ui| {
                    for (name, value) in figures() {
                        ui.label(RichText::new(name).color(pal.text_dim));
                        ui.label(value);
                        ui.end_row();
                    }
                });
            ui.add_space(8.0);
            ui.label(RichText::new("Credits").strong().color(pal.text_strong));
            for t in CREDITS {
                ui.label(t);
            }
        });
    });
}

#[cfg(test)]
#[path = "tests/about.rs"]
mod tests;
