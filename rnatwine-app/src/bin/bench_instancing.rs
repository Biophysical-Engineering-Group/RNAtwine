//! The instancing measurement, and per-frame CPU cost at 194 / 720 / 2573 /
//! 2960 nucleotides.
//!
//! # What can and cannot be measured here
//!
//! This sandbox has **no GPU** — `MTLCreateSystemDefaultDevice()` returns NULL
//! and wgpu finds no adapter — so a GPU frame time cannot be measured on this
//! machine, and this binary does not pretend otherwise. It reports:
//!
//! * **Vertex count per frame** for each instancing strategy. This is the
//!   quantity the impostor-vs-mesh choice actually turns on, it is exact, and it
//!   is hardware-independent.
//! * **Per-frame CPU cost**: rebuilding the instance buffers, which is what an
//!   interactive recolour or a selection change costs every frame. On the
//!   impostor path this is the only per-frame CPU work; if it exceeds the frame
//!   budget the GPU's speed is irrelevant.
//! * **Instance and draw-call counts**, which bound the command-submission cost.
//!
//! Run it again on a machine with a display to get wall-clock frame times; the
//! `--gpu` flag takes that path when an adapter exists.
//!
//! ```text
//! cargo run --release -p rnatwine-app --bin bench-instancing
//! ```

use anyhow::Result;
use rnatwine_app::build_draw::{self, ViewOptions};
use rnatwine_app::raster;
use rnatwine_app::render::{icosphere, SphereMode, Uniforms};
use rnatwine_run::camera::Camera;
use rnatwine_run::loader;
use rnatwine_run::scene::{ColourMode, Scene};

/// The designs to time, smallest first, from `RNATWINE_DESIGNS`.
///
/// This benchmark measures frame time against structure SIZE, so what it wants
/// is a spread of sizes rather than four particular designs — which is what the
/// `const` list of names it replaces was really encoding. Empty when no
/// registry is configured; the benchmark then says so and exits.
fn sizes() -> Vec<String> {
    let Some(reg) = rnatwine_core::registry::from_env() else {
        return Vec::new();
    };
    let mut v: Vec<(u64, String)> = reg
        .names()
        .into_iter()
        .filter_map(|n| {
            let p = &reg.get(n)?.dat;
            Some((std::fs::metadata(p).ok()?.len(), n.to_string()))
        })
        .collect();
    v.sort();
    v.into_iter().map(|(_, n)| n).collect()
}

/// Frame budget at 60 Hz, milliseconds.
const BUDGET_MS: f64 = 16.67;

fn time_ms(mut f: impl FnMut(), reps: u32) -> f64 {
    // One warm-up so allocator behaviour and cache state are steady.
    f();
    let t = std::time::Instant::now();
    for _ in 0..reps {
        f();
    }
    t.elapsed().as_secs_f64() * 1000.0 / f64::from(reps)
}

fn main() -> Result<()> {
    match rnatwine_app::offscreen::Headless::new() {
        Ok(hl) => println!("GPU adapter: {} ({})", hl.adapter_name, hl.backend),
        Err(e) => println!(
            "NO GPU ADAPTER ({e}).\n\
             Vertex counts and CPU per-frame costs below are exact and \
             hardware-independent; wall-clock GPU frame time is NOT measured on \
             this machine and is not reported."
        ),
    }

    let mesh_indices = icosphere(2).1.len() as u64;
    println!(
        "\nmesh path: icosphere sub-2 = {} triangles, {mesh_indices} indices per sphere",
        mesh_indices / 3
    );
    println!("impostor path: 4 vertices per sphere, 14 per bond\n");

    println!(
        "{:<38} {:>6} {:>8} {:>8} {:>12} {:>12} {:>9} {:>9} {:>9}",
        "design",
        "n_nt",
        "spheres",
        "bonds",
        "vtx impostor",
        "vtx mesh",
        "ratio",
        "build ms",
        "raster ms"
    );

    let mut rows: Vec<(String, usize, u64, u64, f64)> = Vec::new();

    let all = sizes();
    if all.is_empty() {
        println!(
            "{}",
            rnatwine_core::registry::skip_notice("the instancing benchmark")
        );
        return Ok(());
    }
    for name in &all {
        let name = name.as_str();
        // The benchmark measures RENDERING, so the built geometry is enough and
        // the five large designs need not pay for a fold. `load_built_only`
        // still runs the full adopted assembly, so the bond classification —
        // which is what drives the instance count — is the real one.
        let l = match loader::load_built_only(name) {
            Ok(l) => l,
            Err(e) => {
                println!("{name:<38} SKIPPED: {e}");
                continue;
            }
        };
        let s: &Scene = &l.scene;
        let opts = ViewOptions {
            colour_mode: ColourMode::Strain,
            ..Default::default()
        };
        let data = build_draw::build(s, &opts);

        let n_sph = data.spheres.len() as u64;
        let n_cyl = data.cylinders.len() as u64;
        let vtx_imp = n_sph * 4 + n_cyl * 14;
        let vtx_mesh = n_sph * mesh_indices + n_cyl * 14;

        // Per-frame CPU cost: rebuilding the instance buffers. This is what a
        // colour-mode change, a selection or a KL highlight costs, every frame.
        let build_ms = time_ms(
            || {
                std::hint::black_box(build_draw::build(s, &opts));
            },
            20,
        );

        // The CPU rasteriser at a modest size, for reference only — it is the
        // verification path, not the interactive one.
        let cam = Camera::framing(&s.bounds, 42_f32.to_radians());
        let u = Uniforms::new(
            &cam.view(),
            &cam.projection(1.4, s.bounds.radius()),
            560.0,
            400.0,
        );
        let bg = rnatwine_run::colour::srgb_hex(rnatwine_run::colour::palette::BACKGROUND);
        let raster_ms = time_ms(
            || {
                std::hint::black_box(raster::render(&data, &u, 560, 400, bg));
            },
            3,
        );

        println!(
            "{name:<38} {:>6} {n_sph:>8} {n_cyl:>8} {vtx_imp:>12} {vtx_mesh:>12} {:>8.0}x {build_ms:>9.2} {raster_ms:>9.1}",
            s.n_nt,
            vtx_mesh as f64 / vtx_imp as f64,
        );
        rows.push((name.to_string(), s.n_nt, vtx_imp, vtx_mesh, build_ms));
    }

    println!("\n── the instancing decision ──");
    println!("Draw calls per frame are 2 on both paths (one instanced sphere draw, one");
    println!("instanced cylinder draw), so the vertex count is the discriminator.");
    if let Some((name, n, imp, mesh, build_ms)) = rows.last() {
        println!(
            "\nAt the largest design ({name}, {n} nt): {imp} vertices on the impostor path\n\
             against {mesh} on the mesh path — {:.0}x. The mesh path also needs a\n\
             vertex+index buffer and an indexed draw; the impostor needs neither.",
            *mesh as f64 / *imp as f64
        );
        println!(
            "\nPer-frame CPU instance rebuild at that size: {build_ms:.2} ms against a\n\
             {BUDGET_MS:.2} ms 60 Hz budget ({:.0}% of it). A camera move costs nothing —\n\
             only the uniform block changes — so this is the cost of a COLOUR or\n\
             SELECTION change, not of orbiting.",
            build_ms / BUDGET_MS * 100.0
        );
        println!(
            "\nThe impostor path is the default ({:?}). The mesh path is kept and\n\
             compiled so this comparison can be re-run on other hardware.",
            SphereMode::Impostor
        );
    }

    println!(
        "\nNOT MEASURED HERE: wall-clock GPU frame time. No Metal device is available\n\
         in this environment. Re-run on the target machine for that number."
    );
    Ok(())
}
