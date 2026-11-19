//! RNAtwine desktop app: load a design, solve it, view it in 3D, export PDB.
//!
//! `RNAtwine --capture <script.toml> <out dir>` runs a capture script instead
//! (`rnatwine_app::app::capture`).

use rnatwine_app::app::{capture, RnatwineApp};

fn main() -> eframe::Result<()> {
    let args: Vec<String> = std::env::args().collect();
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
