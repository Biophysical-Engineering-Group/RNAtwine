//! Pictures of the Open page and of Export with several runs, without a GPU.
//!
//! runs_shots <library folder> <design name> <out folder> [<width> <height> [<pixels per point>]]

use std::path::Path;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 4, "runs_shots <library folder> <design name> <out folder>");
    // The app saves the last folder and design as it opens them: keep that beside the
    // pictures, away from the user's own preferences file.
    std::env::set_var("XDG_CONFIG_HOME", &a[3]);
    let num = |i: usize, d: f32| a.get(i).and_then(|x| x.parse().ok()).unwrap_or(d);
    let size = [num(4, 1500.0), num(5, 950.0)];
    rnatwine_app::app::shots::runs(Path::new(&a[1]), &a[2], Path::new(&a[3]), size, num(6, 2.0))
}
