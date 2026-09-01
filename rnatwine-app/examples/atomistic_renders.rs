//! Phase 9 renders: coarse vs full-atom, and the new default colour mode.
//!
//! **This is the only way either of us can see whether full-atom actually draws.**
//! There is no GPU on this machine (`MTLCreateSystemDefaultDevice()` returns NULL),
//! so `offscreen::render_scene_to_png` — which needs a `Headless` device — cannot
//! run and the GUI cannot be launched or screenshotted. The CPU rasteriser in
//! `raster` takes the SAME `DrawData` and the SAME `Uniforms` struct the GPU path
//! is handed, so what it draws is what the GPU would draw from the same instances.
//!
//! Timings are printed for both the one-off atom build and the per-frame instance
//! build, because "switching representation must not re-solve" is a cost claim and
//! costs are measured, not asserted.

use std::path::PathBuf;
use std::time::Instant;

use rnatwine_app::atomistic::{
    draw_atoms, AtomColouring, AtomicStructure, BALL_SCALE_DEFAULT, STICK_RADIUS_NM,
};
use rnatwine_app::build_draw::{self, ViewOptions};
use rnatwine_app::camera::Camera;
use rnatwine_app::raster;
use rnatwine_app::render::Uniforms;
use rnatwine_app::scene::{ColourMode, Scene};
use rnatwine_app::session::{self, DesignFiles};
use rnatwine_core::config::Flags;

const W: u32 = 900;
const H: u32 = 700;

fn out_dir() -> PathBuf {
    let d = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("renders");
    std::fs::create_dir_all(&d).expect("renders dir");
    d
}

fn write(img: &raster::Image, path: &PathBuf) {
    rnatwine_app::offscreen::write_png(path, &img.rgba, img.width, img.height).expect("write png");
}

fn shot(scene: &Scene, data: &rnatwine_app::render::DrawData, name: &str) -> (f64, PathBuf) {
    let cam = Camera::framing(&scene.bounds, 42_f32.to_radians());
    let aspect = W as f32 / H as f32;
    let u = Uniforms::new(
        &cam.view(),
        &cam.projection(aspect, scene.bounds.radius()),
        W as f32,
        H as f32,
    );
    let bg = raster::background_srgb8();
    let img = raster::render(
        data,
        &u,
        W,
        H,
        [
            f32::from(bg[0]) / 255.0,
            f32::from(bg[1]) / 255.0,
            f32::from(bg[2]) / 255.0,
        ],
    );
    // Background sampled from a CORNER PIXEL, not from the palette constant. The
    // clear colour goes through the rasteriser's own transfer, so comparing against
    // the palette value counts every pixel as ink and reports 1.0000 for an empty
    // frame — a measure that cannot fail is not a measure.
    let corner = [img.rgba[0], img.rgba[1], img.rgba[2]];
    let ink = img.ink_fraction(corner, 8);
    let p = out_dir().join(format!("{name}.png"));
    write(&img, &p);
    (ink, p)
}

fn main() {
    // Whatever `RNATWINE_DESIGNS` resolves, smallest first so the cheap ones
    // land before the multi-thousand-nucleotide ones. This example used to name
    // three designs and their atom counts out of a vendored fixture tree; it
    // ships and names none now.
    let Some(reg) = rnatwine_core::registry::from_env() else {
        println!(
            "{}",
            rnatwine_core::registry::skip_notice("the atomistic render sweep")
        );
        return;
    };
    let mut designs: Vec<(String, PathBuf)> = reg
        .names()
        .into_iter()
        .filter_map(|n| Some((n.to_string(), reg.get(n)?.dat.clone())))
        .collect();
    designs.sort_by_key(|(_, p)| std::fs::metadata(p).map(|m| m.len()).unwrap_or(u64::MAX));

    println!(
        "{:<18} {:>7} {:>8} {:>10} {:>11} {:>11} {:>9} {:>9}",
        "design", "n_nt", "atoms", "atom build", "coarse draw", "atom draw", "ink crs", "ink atm"
    );

    for (name, dat) in designs {
        let files = DesignFiles::discover(&dat).expect("triple");
        // NO REFERENCE — Phase 9's point. Every design solves on defaults.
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

        // The NEW DEFAULT: shift-from-built. `ViewOptions::default()` now carries it,
        // so this render IS what a user sees on first solve.
        let opts = ViewOptions::default();
        assert_eq!(
            opts.colour_mode,
            ColourMode::Displacement,
            "the default must be the new one"
        );

        let t = Instant::now();
        let coarse = build_draw::build(&scene, &opts);
        let coarse_ms = t.elapsed().as_secs_f64() * 1e3;

        // Atoms, built ONCE — this is the cost the cache exists to pay only once.
        let t = Instant::now();
        let built = session::atomistic_for(&solved.files, &solved.case, &solved.pos)
            .expect("atomistic build");
        let atom_build_ms = t.elapsed().as_secs_f64() * 1e3;
        let s: AtomicStructure = built.structure;

        let cap = scene.strain_cap();
        let cols = scene.colours(opts.colour_mode, cap);
        let t = Instant::now();
        let atoms_draw = draw_atoms(
            &s,
            AtomColouring::Element,
            &cols,
            BALL_SCALE_DEFAULT,
            STICK_RADIUS_NM,
            Some(&scene.frame),
        );
        let atom_draw_ms = t.elapsed().as_secs_f64() * 1e3;

        let (ink_c, _) = shot(&scene, &coarse, &format!("phase9_{name}_coarse_shift"));
        let (ink_a, _) = shot(
            &scene,
            &atoms_draw,
            &format!("phase9_{name}_atomistic_element"),
        );

        // And the atomistic view carrying the coarse ramp, which is the setting that
        // makes a shift map survive the representation switch.
        let atoms_res = draw_atoms(
            &s,
            AtomColouring::Residue,
            &cols,
            BALL_SCALE_DEFAULT,
            STICK_RADIUS_NM,
            Some(&scene.frame),
        );
        let (_ink_r, _) = shot(
            &scene,
            &atoms_res,
            &format!("phase9_{name}_atomistic_shift"),
        );

        // The old default, for comparison in the report.
        let strain_opts = ViewOptions {
            colour_mode: ColourMode::Strain,
            ..ViewOptions::default()
        };
        let strain = build_draw::build(&scene, &strain_opts);
        let (_ink_s, _) = shot(&scene, &strain, &format!("phase9_{name}_coarse_strain"));

        println!(
            "{name:<18} {:>7} {:>8} {:>9.1}ms {:>10.2}ms {:>10.2}ms {:>9.4} {:>9.4}",
            scene.n_nt,
            s.atoms.len(),
            atom_build_ms,
            coarse_ms,
            atom_draw_ms,
            ink_c,
            ink_a
        );
        println!(
            "                   spheres coarse {} / atomistic {}, cylinders {} / {}, backbone gaps {}",
            coarse.spheres.len(),
            atoms_draw.spheres.len(),
            coarse.cylinders.len(),
            atoms_draw.cylinders.len(),
            built.n_backbone_gaps
        );
    }
    println!("\nwrote PNGs to {}", out_dir().display());
}
