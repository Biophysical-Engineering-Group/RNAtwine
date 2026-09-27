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

/// Build ball-and-stick instances. `residue_colours` is indexed by residue for
/// [`AtomColouring::Residue`]; an out-of-range index falls back to the element colour.
///
/// `frame` maps atoms from the source file's coordinates into the scene frame used
/// by `Scene::pos`. `None` leaves atoms in the raw input frame, which will not line
/// up with the coarse structure; only test fixtures already in scene space should pass it.
#[must_use]
pub fn draw_atoms(
    s: &AtomicStructure,
    mode: AtomColouring,
    residue_colours: &[Rgb],
    ball_scale: f32,
    stick_radius_nm: f32,
    frame: Option<&rnatwine_run::camera::CanonicalFrame>,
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
    let colour_of = |a: &Atom| -> Rgb {
        match mode {
            AtomColouring::Element => a.element.colour(),
            AtomColouring::Residue => residue_colours
                .get(a.residue as usize)
                .copied()
                .unwrap_or_else(|| a.element.colour()),
        }
    };

    let mut data = DrawData::default();
    for a in &s.atoms {
        data.spheres.push(SphereInstance {
            centre: place(a.pos),
            radius: a.element.ball_radius_nm() * ball_scale,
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
