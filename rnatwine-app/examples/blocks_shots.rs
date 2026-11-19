//! Pictures of the Build step's From runs card with a block config loaded and placed, without
//! a GPU; with `--relax`, the blocks relaxed through the card and the run's numbers printed.
//!
//! blocks_shots <block config .toml> <out folder> [--relax] [<width> <height> [<pixels per point>]]

use std::path::Path;

fn main() -> anyhow::Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let relax = a.iter().any(|x| x == "--relax");
    a.retain(|x| x != "--relax");
    anyhow::ensure!(a.len() >= 3, "blocks_shots <block config .toml> <out folder> [--relax]");
    // The app saves the last folder and design as it opens them: keep that beside the
    // pictures, away from the user's own preferences file.
    std::env::set_var("XDG_CONFIG_HOME", &a[2]);
    let num = |i: usize, d: f32| a.get(i).and_then(|x| x.parse().ok()).unwrap_or(d);
    let size = [num(3, 1500.0), num(4, 1300.0)];
    rnatwine_app::app::shots::blocks(Path::new(&a[1]), Path::new(&a[2]), size, num(5, 2.0), relax)
}
