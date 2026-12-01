//! RNAtwine desktop app: load a design, solve it, view it in 3D, export PDB.
//!
//! `RNAtwine --capture <script.toml> <out dir>` runs a capture script instead
//! (`rnatwine_app::app::capture`); `--render` and `--render-one` draw the 3D view to PNGs
//! with no window (`rnatwine_app::app::render_mode`). `RNAtwine --paths` prints where the app
//! keeps its files and which design library it opens on, and exits.

use rnatwine_app::app::{capture, render_mode, RnatwineApp};

fn main() -> eframe::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    // Preferences an earlier build kept in ~/.config/rnatwine come along, once (macOS).
    for f in rnatwine_app::prefs::migrate() {
        eprintln!("RNAtwine: preferences carried over to {}", f.display());
    }
    if args.iter().any(|a| a == "--paths") {
        print_paths();
        return Ok(());
    }
    match render_mode::from_args(&args) {
        Ok(None) => {}
        Ok(Some(job)) => {
            // A render opens designs without making them the user's last.
            rnatwine_app::prefs::freeze();
            // 0 when every image was drawn as asked, 1 when one had a problem, 2 on an error.
            let code = match render_mode::run(job) {
                Ok(s) => {
                    eprintln!(
                        "RNAtwine: {} image(s) in {:.0} s on the {}, {} with problems",
                        s.images,
                        s.seconds,
                        s.renderer,
                        s.failed.len()
                    );
                    i32::from(!s.failed.is_empty())
                }
                Err(e) => {
                    eprintln!("RNAtwine: {e:#}");
                    2
                }
            };
            std::process::exit(code);
        }
        Err(e) => {
            eprintln!("RNAtwine: {e:#}");
            std::process::exit(2);
        }
    }
    let runner = match capture::from_args(&args) {
        Ok(None) => None,
        Ok(Some((script, out))) => {
            // A capture opens designs without making them the user's last.
            rnatwine_app::prefs::freeze();
            match capture::Runner::new(script, &out, true) {
                Ok(r) => Some(r),
                Err(e) => {
                    eprintln!("RNAtwine: {e:#}");
                    std::process::exit(2);
                }
            }
        }
        Err(e) => {
            eprintln!("RNAtwine: {e:#}");
            std::process::exit(2);
        }
    };
    let size = runner.as_ref().map_or([1500.0, 950.0], capture::Runner::window_points);
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size(size)
            .with_min_inner_size([900.0, 600.0])
            .with_resizable(runner.is_none())
            .with_icon(rnatwine_app::twine_ui::app_icon())
            .with_title("RNAtwine"),
        // The molecular view writes its own depth, so eframe must give the
        // surface a depth buffer to write into. Without this the impostors
        // composite by draw order and bonds punch through spheres.
        depth_buffer: 32,
        ..Default::default()
    };
    eframe::run_native(
        "RNAtwine",
        options,
        Box::new(|cc| {
            let app = RnatwineApp::new(cc);
            Ok(Box::new(match runner {
                Some(r) => app.with_capture(r),
                None => app,
            }))
        }),
    )
}

/// Where the app keeps its files and the library it opens on, one per line (`--paths`).
/// Resolving the library fills the user's copy from the bundle, as a launch does.
fn print_paths() {
    use rnatwine_app::prefs;
    let show = |p: Option<std::path::PathBuf>| {
        p.map_or_else(|| "(none)".to_string(), |p| p.display().to_string())
    };
    println!("library      {}", show(prefs::library()));
    println!("preferences  {}", show(prefs::Prefs::path()));
    println!("relax times  {}", show(rnatwine_app::estimate::Timings::path()));
    println!("caches       {}", prefs::cache_dir().display());
}
