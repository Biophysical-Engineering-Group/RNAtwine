//! What the viewport is drawing, stated in one line above it: the drawing, a relaxed result,
//! the geometry a result started from, or a relax in progress, and whether the settings have
//! changed since what is on screen was built.
//!
//! Long-form notes: docs/app.md

/// What the viewport is drawing.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Shown {
    /// The design as drawn, not relaxed; `settings` is what it was built under. `imported`:
    /// the design came from `rnatwine import`, so the drawing is the input's coordinates.
    Initial { settings: String, imported: bool },
    /// A finished relax: its run number and copies; `settings` is what it ran under, when
    /// known (a run redrawn from the runs list does not carry it). `quick`: a quick relax
    /// from a carried shape (`quick_start`), an approximate result.
    Relaxed { run: usize, copies: usize, settings: Option<String>, quick: bool },
    /// The geometry a finished relax started from, drawn in its place.
    RelaxStart { run: usize, copies: usize, settings: Option<String>, quick: bool },
    /// A relax in progress at `n_iter` of its stage `phase` (empty before the first is
    /// named); `drawn` is false when its iterate cannot be drawn on the model on screen.
    Live { n_iter: usize, drawn: bool, phase: String },
    /// A relax that ended without a result (`why`: canceled, failed), its last live iterate
    /// on screen.
    Stopped { n_iter: usize, why: String },
    /// An edited design (Adjust) at the shape carried across its last edit, not relaxed;
    /// `edits` made since the design was opened.
    Edited { edits: usize },
    /// An assembly of saved runs where its relax would start: each of `blocks` placed by the
    /// join fit, `copies` in all.
    Placed { blocks: usize, copies: usize },
}

/// `12345` as `12,345`.
fn grouped(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (k, c) in s.chars().enumerate() {
        if k > 0 && (s.len() - k).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

impl Shown {
    /// The line above the viewport. `current` is the settings now in force, in the form the
    /// variants carry.
    #[must_use]
    pub fn label(&self, current: &str) -> String {
        let changed = |s: Option<&str>| s.is_some_and(|s| s != current);
        let what = |c: usize, one: &str, many: &str| {
            if c > 1 {
                format!("{many} ({c} copies)")
            } else {
                one.to_string()
            }
        };
        let mut t = match self {
            Self::Initial { imported: false, .. } => "AS DRAWN".to_string(),
            Self::Initial { imported: true, .. } => "AS IMPORTED".to_string(),
            Self::Relaxed { run, copies, quick: false, .. } => {
                format!("{}, run #{run}", what(*copies, "RELAXED", "RELAXED ASSEMBLY"))
            }
            Self::Relaxed { run, copies, quick: true, .. } => {
                format!(
                    "{}, run #{run}",
                    what(*copies, "QUICK RELAX", "QUICK RELAX OF THE ASSEMBLY")
                )
            }
            Self::RelaxStart { run, copies, .. } => {
                format!("{}, run #{run}", what(*copies, "AS DRAWN", "ASSEMBLY AT ITS START"))
            }
            Self::Live { n_iter, drawn, phase } => {
                let stage = if phase.is_empty() { String::new() } else { format!(" ({phase})") };
                let shown = if *drawn { "" } else { ", not drawn: another model is on screen" };
                format!("RELAXING{stage}: iteration {}{shown}", grouped(*n_iter))
            }
            Self::Stopped { n_iter, why } => {
                format!("{} at iteration {}", why.to_uppercase(), grouped(*n_iter))
            }
            Self::Edited { edits } => {
                format!(
                    "EDITED ({edits} edit{}), not yet relaxed",
                    if *edits == 1 { "" } else { "s" }
                )
            }
            Self::Placed { blocks, copies } => {
                format!("BLOCKS PLACED ({blocks} blocks, {copies} copies), not yet relaxed")
            }
        };
        match self {
            Self::Initial { settings, .. } if changed(Some(settings)) => {
                t.push_str("  |  settings changed: Drawing redraws it");
            }
            Self::Relaxed { settings, .. } | Self::RelaxStart { settings, .. }
                if changed(settings.as_deref()) =>
            {
                t.push_str("  |  settings changed: relax to apply them");
            }
            _ => {}
        }
        t
    }

    /// Whether this is a relax in progress or one that stopped without a result: drawn in a
    /// warning color, since the geometry is not a minimum.
    #[must_use]
    pub fn provisional(&self) -> bool {
        matches!(self, Self::Live { .. } | Self::Stopped { .. } | Self::Edited { .. })
    }
}

#[cfg(test)]
#[path = "tests/shown.rs"]
mod tests;
