//! RNAtwine desktop app: load a design, solve it, view it in 3D, export PDB.

use rnatwine_app::app::RnatwineApp;

fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1500.0, 950.0])
            .with_min_inner_size([900.0, 600.0])
            .with_icon(rnatwine_app::twine_ui::app_icon())
            .with_title("RNAtwine"),
        // The molecular view writes its own depth, so eframe must give the
        // surface a depth buffer to write into. Without this the impostors
        // composite by draw order and bonds punch through spheres.
        depth_buffer: 32,
        ..Default::default()
    };
    eframe::run_native("RNAtwine", options, Box::new(|cc| Ok(Box::new(RnatwineApp::new(cc)))))
}
