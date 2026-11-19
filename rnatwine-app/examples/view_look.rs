//! Pictures of the 3D view through the real wgpu pipelines: coarse, twine and full atom, on
//! the dark and the light ground, with nothing selected and with one nucleotide selected.
//! Where `shell_shots` draws the view on the CPU, this one runs the shaders; on a machine with
//! no GPU adapter it falls back to the CPU rasteriser (`raster`), which mirrors their lighting
//! but draws the twine as a plain tube, and says so.
//!
//! view_look <design .dat> <out folder> [<nucleotide>]

use std::path::{Path, PathBuf};

use rnatwine_app::atomistic::{draw_atoms_focused, BALL_SCALE_DEFAULT, STICK_RADIUS_NM};
use rnatwine_app::build_draw::{self, ViewOptions};
use rnatwine_app::camera::Camera;
use rnatwine_app::offscreen::{write_png, Headless, OffscreenTarget};
use rnatwine_app::raster;
use rnatwine_app::render::{DrawData, Renderer, SphereMode, Uniforms, OFFSCREEN_FORMAT};
use rnatwine_app::scene::{BondKind, ColourMode};
use rnatwine_app::session::{self, DesignFiles};
use rnatwine_app::theme;
use rnatwine_core::config::Flags;

const W: u32 = 1100;
const H: u32 = 800;

/// The ground as the window shows it: offscreen targets, like the window, store what they
/// are given.
fn shown(c: egui::Color32) -> [f32; 3] {
    let r = c.to_normalized_gamma_f32();
    [r[0], r[1], r[2]]
}

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 3, "view_look <design .dat> <out folder> [<nucleotide>]");
    let out = PathBuf::from(&a[2]);
    std::fs::create_dir_all(&out)?;
    let files = DesignFiles::discover(Path::new(&a[1]))?;
    let solved = session::solve_blocking(&files, &Flags::adopted(), None, None, None)?
        .ok_or_else(|| anyhow::anyhow!("no solve"))?;
    let scene = rnatwine_app::scene::build_scene(
        &solved.files.name,
        &solved.case,
        &solved.pos,
        &solved.report,
        solved.energy,
        &solved.per_vertex,
        &[],
    );
    let built = session::atomistic_for(&solved.files, &solved.case, &solved.pos, &solved.flags)?;
    // The nucleotide to select: the one named, or the first that pairs.
    let sel: u32 = a.get(3).and_then(|s| s.parse().ok()).unwrap_or_else(|| {
        let rungs: Vec<u32> =
            scene.bonds.iter().filter(|b| b.kind == BondKind::Rung).map(|b| b.i).collect();
        rungs.get(rungs.len() / 3).copied().unwrap_or(0)
    });
    println!(
        "{}: {} nt, {} atoms, selecting nt {sel}",
        scene.name,
        scene.n_nt,
        built.structure.atoms.len()
    );

    let mut gpu = match Headless::new() {
        Ok(g) => {
            println!("adapter {} ({})", g.adapter_name, g.backend);
            let renderer = Renderer::new(&g.device, OFFSCREEN_FORMAT, SphereMode::Impostor);
            let target = OffscreenTarget::new(&g.device, W, H);
            Some((g, renderer, target))
        }
        Err(e) => {
            println!("no GPU ({e}): drawing on the CPU, the twine as a plain tube");
            None
        }
    };
    let cam = Camera::framing(&scene.bounds, 42_f32.to_radians());

    for (mode, pal) in [("dark", &theme::DARK), ("light", &theme::LIGHT)] {
        let ground = shown(pal.window);
        let mut uniforms = Uniforms::new(
            &cam.view(),
            &cam.projection(W as f32 / H as f32, scene.bounds.radius()),
            W as f32,
            H as f32,
        );
        uniforms = theme::lit(uniforms, pal);
        for selected in [None, Some(sel)] {
            let mut opts = ViewOptions {
                colour_mode: ColourMode::Displacement,
                selected,
                ..ViewOptions::default()
            };
            theme::model_on_ground(&mut opts, pal);
            let atoms = |opts: &ViewOptions| -> DrawData {
                let cols = scene.colours(opts.colour_mode, scene.strain_cap());
                draw_atoms_focused(
                    &built.structure,
                    rnatwine_app::atomistic::ATOM_COLOURING_DEFAULT,
                    &cols,
                    BALL_SCALE_DEFAULT,
                    STICK_RADIUS_NM,
                    Some(&scene.frame),
                    &build_draw::atom_focus(&scene, opts),
                )
            };
            let uniform = ViewOptions { colour_mode: ColourMode::Uniform, ..opts.clone() };
            let shots: [(&str, DrawData); 4] = [
                ("coarse", build_draw::build(&scene, &opts)),
                ("twine", build_draw::build_twine(&scene, &uniform, None)),
                ("twine_shift", build_draw::build_twine(&scene, &opts, None)),
                ("atom", atoms(&opts)),
            ];
            for (what, data) in shots {
                let clear = [f64::from(ground[0]), f64::from(ground[1]), f64::from(ground[2])];
                let rgba = match gpu.as_mut() {
                    Some((g, renderer, target)) => {
                        target.render(&g.device, &g.queue, renderer, &data, &uniforms, clear)?
                    }
                    None => raster::render(&data, &uniforms, W, H, ground).rgba,
                };
                let tag = if selected.is_some() { "sel" } else { "all" };
                let p = out.join(format!("{what}_{mode}_{tag}.png"));
                write_png(&p, &rgba, W, H)?;
            }
        }
    }
    println!("wrote {}", out.display());
    Ok(())
}
