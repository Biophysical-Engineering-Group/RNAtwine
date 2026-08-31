//! How far off were the atoms BEFORE the frame fix? Measured, not asserted.
//!
//! The doc comments in `scene.rs` and `atomistic.rs` quote a figure for the
//! distance between the atom cloud's centroid and the coarse structure's when
//! `draw_atoms` emitted raw PDB coordinates against a principal-axis-projected
//! `Scene::pos`. This computes it, so the number in the source is traceable.

use rnatwine_app::atomistic::{draw_atoms, AtomColouring, BALL_SCALE_DEFAULT, STICK_RADIUS_NM};
use rnatwine_app::session::{self, DesignFiles};
use rnatwine_core::config::Flags;

fn centroid(pts: impl Iterator<Item = [f32; 3]>) -> [f64; 3] {
    let mut m = [0.0f64; 3];
    let mut n = 0usize;
    for p in pts {
        for k in 0..3 {
            m[k] += f64::from(p[k]);
        }
        n += 1;
    }
    m.map(|x| x / n as f64)
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn main() {
    let root = rnatwine_app::loader::repo_root();
    println!("{:<18} {:>12} {:>12} {:>12}", "design", "pre-fix nm", "post-fix nm", "max pre nm");
    for name in ["3HT", "6HBC_prog", "Nanopore_8H_bKL"] {
        let dat = root.join("Pyfurnace_revised").join(name).join(format!("{name}.dat"));
        let files = DesignFiles::discover(&dat).expect("triple");
        let solved = session::solve_blocking(&files, &Flags::adopted(), None, None)
            .expect("solve")
            .expect("no observer");
        let scene = rnatwine_app::scene::build_scene(
            &solved.files.name,
            &solved.case,
            &solved.pos,
            &solved.report,
            solved.energy,
            &solved.per_vertex,
            &[],
        );
        let b = session::atomistic_for(&solved.files, &solved.case, &solved.pos).expect("atoms");

        // What the coarse view draws.
        let coarse_c = centroid(scene.pos.iter().copied());
        // PRE-FIX: raw atom coordinates, no frame applied (`None`).
        let pre = draw_atoms(&b.structure, AtomColouring::Element, &[], BALL_SCALE_DEFAULT, STICK_RADIUS_NM, None);
        let pre_c = centroid(pre.spheres.iter().map(|s| s.centre));
        // POST-FIX: the scene's frame applied.
        let post = draw_atoms(
            &b.structure,
            AtomColouring::Element,
            &[],
            BALL_SCALE_DEFAULT,
            STICK_RADIUS_NM,
            Some(&scene.frame),
        );
        let post_c = centroid(post.spheres.iter().map(|s| s.centre));

        // And the worst single-atom displacement pre-fix, which is what a viewer
        // actually sees — a centroid can coincide while the cloud is rotated.
        let worst_pre = pre
            .spheres
            .iter()
            .zip(post.spheres.iter())
            .map(|(a, b)| {
                dist(
                    [f64::from(a.centre[0]), f64::from(a.centre[1]), f64::from(a.centre[2])],
                    [f64::from(b.centre[0]), f64::from(b.centre[1]), f64::from(b.centre[2])],
                )
            })
            .fold(0.0f64, f64::max);

        println!(
            "{name:<18} {:>12.3} {:>12.4} {:>12.3}",
            dist(pre_c, coarse_c),
            dist(post_c, coarse_c),
            worst_pre
        );
    }
}
