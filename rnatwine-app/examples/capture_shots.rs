//! A capture script's shots through the CPU harness: each state put on screen and checked as
//! the app's capture mode does it, and pictured by the raster (not the GPU), with the same
//! manifest and log. Exits 1 when any shot has a problem.
//!
//! capture_shots <script.toml> <out folder> [--only name,name...] [--no-pictures]

use std::path::Path;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(
        a.len() >= 3,
        "capture_shots <script.toml> <out folder> [--only name,name...] [--no-pictures]"
    );
    // The capture opens designs without making them the user's last.
    rnatwine_app::prefs::freeze();
    let mut only = Vec::new();
    let mut pictures = true;
    let mut k = 3;
    while k < a.len() {
        match a[k].as_str() {
            "--only" => {
                only.extend(a.get(k + 1).into_iter().flat_map(|s| s.split(',')).map(String::from));
                k += 1;
            }
            "--no-pictures" => pictures = false,
            x => anyhow::bail!("unknown argument {x}"),
        }
        k += 1;
    }
    let s = rnatwine_app::app::shots::script(Path::new(&a[1]), Path::new(&a[2]), &only, pictures)?;
    println!("{} shot(s) in {:.0} s; {} with problems", s.shots, s.seconds, s.failed.len());
    for (name, problems) in &s.failed {
        println!("  {name}: {}", problems.join("; "));
    }
    if !s.failed.is_empty() {
        std::process::exit(1);
    }
    Ok(())
}
