//! The progress bar's pictures: the twine duplex turning, `twine_art::BAR_FRAMES` frames over
//! one turn, each a strip as long as the widest bar, written one under another as one PNG,
//! the one `assets/twine_bar.png` is.
//!
//! bar_frames <out folder> [<samples per pixel side, default 3>]

use rnatwine_app::twine_art::{bar_frame, BAR_FRAMES, BAR_H_PX, BAR_W};

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() >= 2, "bar_frames <out folder> [<samples per pixel side>]");
    let out = std::path::Path::new(&a[1]);
    std::fs::create_dir_all(out)?;
    let ss: usize = a.get(2).map_or(Ok(3), |s| s.parse())?;
    let mut strip = Vec::with_capacity(4 * BAR_W * BAR_H_PX * BAR_FRAMES);
    for f in 0..BAR_FRAMES {
        let t0 = std::time::Instant::now();
        strip.extend(bar_frame(f, ss));
        println!("frame {f}: {:.1} s", t0.elapsed().as_secs_f64());
    }
    let p = out.join("twine_bar.png");
    rnatwine_app::offscreen::write_png(&p, &strip, BAR_W as u32, (BAR_H_PX * BAR_FRAMES) as u32)?;
    println!("wrote {}", p.display());
    Ok(())
}
