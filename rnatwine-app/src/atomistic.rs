//! Ball-and-stick instance building: [`AtomicStructure`] -> GPU instances.
//!
//! Re-exported here so `rnatwine_app::atomistic::{Atom, AtomicStructure, ...}`
//! keeps resolving for callers.
//!
//! Long-form notes: docs/app.md

pub use rnatwine_run::atomistic::{
    Atom, AtomColouring, AtomSource, AtomicStructure, Element, ATOM_COLOURING_DEFAULT,
    BALL_SCALE_DEFAULT, STICK_RADIUS_NM,
};

use crate::render::{CylinderInstance, DrawData, SphereInstance};
use rnatwine_run::colour::Rgb;

/// What the full-atom view marks and how it draws the rest: a selected residue and the one it
/// pairs with, the residues kept at full color around them, and the ground's tone.
/// [`AtomFocus::default`] marks nothing and draws every color as it is.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AtomFocus {
    /// The selected residue, its color, and its partner's.
    pub selected: Option<(u32, Rgb)>,
    pub partner: Option<(u32, Rgb)>,
    /// Residues kept at full color while something is selected, ascending; every other
    /// residue fades `fade` of the way toward `ground`. Empty with `fade` 0 fades nothing.
    pub kept: Vec<u32>,
    pub ground: Rgb,
    pub fade: f32,
    /// Pale colors deepened by this share ([`crate::build_draw::deepened`]).
    pub deepen: f32,
}

/// Balls of the selected residue and its partner are drawn this much larger.
pub const FOCUS_BALL_SCALE: f32 = 1.3;

/// Build ball-and-stick instances. `residue_colours` is indexed by residue for
/// [`AtomColouring::Residue`]; an out-of-range index falls back to the element color.
///
/// `frame` maps atoms from the source file's coordinates into the scene frame used
/// by `Scene::pos`. `None` leaves atoms in the raw input frame, which will not line
/// up with the coarse structure; only test fixtures already in scene space should pass it.
///
/// One sphere per atom, in the order of `s.atoms`, so sphere `k` of the result is atom `k`.
#[must_use]
pub fn draw_atoms(
    s: &AtomicStructure,
    mode: AtomColouring,
    residue_colours: &[Rgb],
    ball_scale: f32,
    stick_radius_nm: f32,
    frame: Option<&rnatwine_run::camera::CanonicalFrame>,
) -> DrawData {
    draw_atoms_focused(
        s,
        mode,
        residue_colours,
        ball_scale,
        stick_radius_nm,
        frame,
        &AtomFocus::default(),
    )
}

/// [`draw_atoms`] with `focus` marked. The selected residue and its partner keep their
/// element colors on every atom but carbon, whose color becomes theirs, so the residue
/// stands out and its O, N and P still read; colored by residue, every atom of theirs
/// takes it. Their balls are [`FOCUS_BALL_SCALE`] larger.
#[must_use]
pub fn draw_atoms_focused(
    s: &AtomicStructure,
    mode: AtomColouring,
    residue_colours: &[Rgb],
    ball_scale: f32,
    stick_radius_nm: f32,
    frame: Option<&rnatwine_run::camera::CanonicalFrame>,
    focus: &AtomFocus,
) -> DrawData {
    // Applied per atom rather than by pre-transforming the structure, so the cached
    // `AtomicStructure` stays in the design's coordinates and survives a re-solve
    // (which changes the frame) without being rebuilt from source.
    let place = |p: [f32; 3]| -> [f32; 3] {
        match frame {
            None => p,
            Some(f) => {
                let q = f.apply([f64::from(p[0]), f64::from(p[1]), f64::from(p[2])]);
                [q[0] as f32, q[1] as f32, q[2] as f32]
            }
        }
    };
    let marked = |a: &Atom| -> Option<Rgb> {
        [focus.selected, focus.partner]
            .into_iter()
            .flatten()
            .find(|m| m.0 == a.residue)
            .map(|m| m.1)
    };
    let colour_of = |a: &Atom| -> Rgb {
        let own = match mode {
            AtomColouring::Element => a.element.colour(),
            AtomColouring::Residue => residue_colours
                .get(a.residue as usize)
                .copied()
                .unwrap_or_else(|| a.element.colour()),
        };
        let c = match marked(a) {
            Some(m) if mode == AtomColouring::Residue || a.element == Element::C => m,
            _ => own,
        };
        let c = crate::build_draw::deepened(c, focus.deepen);
        let keep = marked(a).is_some() || focus.kept.binary_search(&a.residue).is_ok();
        if focus.fade > 0.0 && !keep {
            [0, 1, 2].map(|k| c[k] + (focus.ground[k] - c[k]) * focus.fade)
        } else {
            c
        }
    };

    let mut data = DrawData::default();
    for a in &s.atoms {
        let grow = if marked(a).is_some() { FOCUS_BALL_SCALE } else { 1.0 };
        data.spheres.push(SphereInstance {
            centre: place(a.pos),
            radius: a.element.ball_radius_nm() * ball_scale * grow,
            colour: colour_of(a),
            // Atoms pick as their residue, so a click in the atomistic view
            // selects the same thing a click in the coarse view does.
            id: a.residue,
        });
    }
    for &(i, j) in &s.bonds {
        let (Some(a), Some(b)) = (s.atoms.get(i as usize), s.atoms.get(j as usize)) else {
            continue;
        };
        data.cylinders.push(CylinderInstance {
            a: place(a.pos),
            radius: stick_radius_nm,
            b: place(b.pos),
            _pad: 0.0,
            colour_a: colour_of(a),
            id_a: a.residue,
            colour_b: colour_of(b),
            id_b: b.residue,
        });
    }
    data
}

#[cfg(test)]
#[path = "tests/atomistic.rs"]
mod tests;
