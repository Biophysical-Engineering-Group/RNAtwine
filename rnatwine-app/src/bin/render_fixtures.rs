//! Headless renders of every fixture, plus the topology cross-check that makes
//! them evidence rather than decoration.
//!
//! For each design this renders four views — the default strain map, a KL-role
//! view, a built-vs-relaxed overlay and a clash view — and prints a line stating
//! what the *metrics* say should be visible, so a reader can check the picture
//! against the numbers rather than against an impression.
//!
//! ```text
//! cargo run --release -p rnatwine-app --bin render-fixtures
//! cargo run --release -p rnatwine-app --bin render-fixtures -- 3HT
//! ```

use std::path::PathBuf;

use anyhow::Result;
use rnatwine_app::build_draw::ViewOptions;
use rnatwine_app::offscreen::write_png;
use rnatwine_app::raster;
use rnatwine_app::render::Uniforms;
use rnatwine_run::camera::Camera;
use rnatwine_run::loader;
use rnatwine_run::scene::{BondKind, ColourMode, FailureMode, Scene};

const W: u32 = 1400;
const H: u32 = 1000;

/// Where the PNGs go: `renders/` at the repository root, which `.gitignore`
/// excludes — they are outputs, and they are pictures of somebody's designs.
/// `RNATWINE_RENDERS` overrides.
fn out_dir() -> PathBuf {
    let d = std::env::var_os("RNATWINE_RENDERS").map_or_else(
        || {
            PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("..")
                .join("renders")
        },
        PathBuf::from,
    );
    std::fs::create_dir_all(&d).ok();
    d
}

/// The topology statement for one design: what the metrics say must be visible.
fn topology_line(s: &Scene) -> String {
    let n_cx = s
        .bonds
        .iter()
        .filter(|b| b.kind == BondKind::Crossover)
        .count();
    let n_rung = s.bonds.iter().filter(|b| b.kind == BondKind::Rung).count();
    let n_kl_bonds = s
        .bonds
        .iter()
        .filter(|b| matches!(b.kind, BondKind::KlFormed | BondKind::KlUnformed))
        .count();
    let bkl = s.bkl_units.len();
    let open = s.kl_units.iter().filter(|u| u.declared_open).count();
    let r = &s.report_summary;

    let mut modes: Vec<String> = s
        .kl_stats()
        .by_mode
        .iter()
        .map(|(m, n, gap, tw)| format!("{n}x {} (gap {gap:.3} A, twist {tw:.3} deg)", m.label()))
        .collect();
    if modes.is_empty() {
        modes.push("no KLs".into());
    }

    format!(
        "{:<36} n={:<5} KL {}/{} drawn as {n_kl_bonds} KL bonds | crossovers {n_cx} | \
         rungs {n_rung} | undeclared bKLs {bkl} | geometrically open {open} | \
         clashes {} | stacks {}/{} | E {:.4} {} | {}",
        s.name,
        s.n_nt,
        r.kl_formed.0,
        r.kl_formed.1,
        r.n_clashes,
        r.stacks.0,
        r.stacks.1,
        r.energy,
        r.termination,
        modes.join(" + "),
    )
}

fn main() -> Result<()> {
    let only: Vec<String> = std::env::args().skip(1).collect();
    // GPU vs CPU. `offscreen::Headless` is the wgpu path and is what runs on a
    // machine with a display; this sandbox has no Metal device
    // (MTLCreateSystemDefaultDevice returns NULL), so the renders below go
    // through `raster`, which consumes the SAME DrawData and uses the same
    // analytic intersections as the impostor shaders. What is being verified
    // here is the scene — where KL halves, crossovers and open loops are — and
    // that lives in DrawData, identically on both paths.
    match rnatwine_app::offscreen::Headless::new() {
        Ok(hl) => println!("GPU adapter: {} ({})\n", hl.adapter_name, hl.backend),
        Err(e) => println!("no GPU adapter ({e}); rendering on the CPU rasteriser\n"),
    }

    let dir = out_dir();
    let mut lines = Vec::new();

    let names = loader::names();
    if names.is_empty() {
        println!(
            "{}",
            rnatwine_core::registry::skip_notice("rendering the fixture set")
        );
        return Ok(());
    }
    for name in &names {
        let name = name.as_str();
        if !only.is_empty() && !only.iter().any(|x| x == name) {
            continue;
        }
        let t0 = std::time::Instant::now();
        let l = loader::load_and_solve(name)?;
        let s = &l.scene;

        // One camera for all four views of a design, so the panels are directly
        // comparable — the same argument the HTML viewer makes for its synced
        // views. The canonical frame makes it reproducible across runs.
        let cam = Camera::framing(&s.bounds, 42_f32.to_radians());

        let views: [(&str, ViewOptions); 4] = [
            (
                "strain",
                ViewOptions {
                    colour_mode: ColourMode::Strain,
                    ..Default::default()
                },
            ),
            (
                "kl",
                ViewOptions {
                    colour_mode: ColourMode::KlRole,
                    show_rungs: false,
                    ..Default::default()
                },
            ),
            (
                "overlay",
                ViewOptions {
                    colour_mode: ColourMode::Displacement,
                    show_built: true,
                    show_rungs: false,
                    ..Default::default()
                },
            ),
            (
                "clash",
                ViewOptions {
                    colour_mode: ColourMode::BendChange,
                    show_rungs: false,
                    show_clashes: true,
                    ..Default::default()
                },
            ),
        ];

        let u = Uniforms::new(
            &cam.view(),
            &cam.projection(W as f32 / H as f32, s.bounds.radius()),
            W as f32,
            H as f32,
        );
        let bg = rnatwine_run::colour::srgb_hex(rnatwine_run::colour::palette::BACKGROUND);
        for (tag, opts) in &views {
            let data = rnatwine_app::build_draw::build(s, opts);
            let img = raster::render(&data, &u, W, H, bg);
            let path = dir.join(format!("{name}_{tag}.png"));
            write_png(&path, &img.rgba, W, H)?;
            if *tag == "strain" {
                println!(
                    "      {tag}: {} instances, ink {:.1}%",
                    data.len(),
                    img.ink_fraction(raster::background_srgb8(), 6) * 100.0
                );
            }
        }

        let line = topology_line(s);
        println!(
            "{line}   [build {:.2}s solve {:.2}s render {:.2}s]",
            l.build_s,
            l.solve_s,
            t0.elapsed().as_secs_f64() - l.build_s - l.solve_s
        );
        lines.push(line);

        // Per-loop detail. The brief is explicit that the boolean alone is not
        // reportable: 5HTA is 0/4 and 6HBC_prog 0/5 with every gap closed at
        // 10.03 A, and 6HBC_prog's clasp loop fails differently from its body
        // loops. Printing every loop's gap AND twist is what lets a reader see
        // that rather than take it on trust.
        for u in &s.kl_units {
            println!("      {}", u.describe());
        }
        for (i, b) in s.bkl_units.iter().enumerate() {
            println!("      {}", b.describe(i));
        }
        if !s.clashes.is_empty() {
            let worst = s
                .clashes
                .iter()
                .min_by(|a, b| a.d_nm.partial_cmp(&b.d_nm).unwrap())
                .unwrap();
            println!(
                "      clashes: {} pairs, closest {}-{} at {:.4} nm",
                s.clashes.len(),
                worst.i,
                worst.j,
                worst.d_nm
            );
        }
        // The axis-sign record. If a future run reports different flips for the
        // same design, the framing changed and the PNGs are not comparable.
        println!(
            "      frame flips {:?} fixed by nt {:?}",
            s.frame_flips, s.frame_reference_nt
        );
        println!();
    }

    println!("\n── topology summary ──");
    for l in &lines {
        println!("{l}");
    }
    println!("\nPNGs in {}", dir.display());
    Ok(())
}

/// Compile-time reminder that the classification the renders assert on is the
/// one the physics defines.
#[allow(dead_code)]
fn _modes() -> [FailureMode; 4] {
    [
        FailureMode::Formed,
        FailureMode::MisRegistered,
        FailureMode::Travelled,
        FailureMode::GapOpen,
    ]
}
