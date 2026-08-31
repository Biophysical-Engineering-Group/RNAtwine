//! Measures the canonical-frame aspect of every fixture and prints what
//! [`rnatwine_app::camera::framing_advice`] would say.
//!
//! Evidence for the framing affordance, measured on the real designs rather
//! than assumed from their descriptions. Run:
//! `cargo run --release -p rnatwine-app --example framing_probe`

use std::path::PathBuf;

use rnatwine_app::camera::{canonical_frame, framing_aspects, Bounds};
use rnatwine_app::session::DesignFiles;
use rnatwine_core::config::Flags;
use rnatwine_core::model::build::{build_case, CaseOptions};

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..");
    let small = root.join("RNAtwine").join("tests").join("data");
    let reg = root.join("Pyfurnace_revised");
    let base = small.join("origami_base.dat");
    let three = reg.join("3HT").join("3HT.dat");
    let set = [
        ("origami_base", small.join("origami_base.dat"), Some(base.clone())),
        ("origami_plus2", small.join("origami_plus2.dat"), Some(base)),
        ("3HT", three.clone(), None),
        ("5HTA", reg.join("5HTA").join("5HTA.dat"), Some(three.clone())),
        ("6HBC_prog", reg.join("6HBC_prog").join("6HBC_prog.dat"), Some(three)),
        (
            "Nanopore_8H_bKL",
            reg.join("Nanopore_8H_bKL").join("Nanopore_8H_bKL.dat"),
            None,
        ),
    ];

    println!(
        "{:<17} {:>8} {:>8} {:>8} {:>8} | {:>7} {:>7} {:>7} {:>8}  advice",
        "design", "bbox x", "bbox y", "bbox z", "aspect", "core x", "core y", "core z", "aspect"
    );
    for (name, dat, reference) in set {
        let f = DesignFiles::discover(&dat)?;
        let mut o = CaseOptions::new();
        if let Some(rp) = reference {
            let rf = DesignFiles::discover(&rp)?;
            o = o.with_reference(rf.dat, rf.txt);
        }
        o.min_kl_bp = Some(Flags::adopted().min_bp);
        let case = build_case(&f.dat, &f.forces, &f.txt, &o)?;

        // The canonical frame is what the viewer actually shows, so the aspect
        // must be measured there and not in the design's own coordinates.
        let cf = canonical_frame(&case.pos_built, None);
        #[allow(clippy::cast_possible_truncation)]
        let pts: Vec<[f32; 3]> = (0..cf.pos.len())
            .map(|i| {
                let p = cf.pos.row(i);
                [p[0] as f32, p[1] as f32, p[2] as f32]
            })
            .collect();
        let b = Bounds::of(&pts);
        let e = [b.max[0] - b.min[0], b.max[1] - b.min[1], b.max[2] - b.min[2]];
        let a = e[0] / e[1].max(1e-6);
        // The bounding box is the wrong statistic here and the nanopore is why:
        // two hairpins protrude perpendicular to the bundle, so min/max on y
        // reports 19.3 nm while the BODY of the structure — where 98% of the
        // nucleotides are — is a few nm thick. A percentile spread measures the
        // slab the eye actually sees.
        let core = core_extent(&pts);
        let a_core = core[0] / core[1].max(1e-6);
        let mut parts = Vec::new();
        for (p, r) in framing_aspects(&b) {
            parts.push(format!("{p:?} {r:.2}:1"));
        }
        let advice = parts.join("  ");
        println!(
            "{name:<17} {:>8.1} {:>8.1} {:>8.1} {a:>8.2} | {:>7.1} {:>7.1} {:>7.1} {a_core:>8.2}  {advice}",
            e[0], e[1], e[2], core[0], core[1], core[2]
        );
        if name == "Nanopore_8H_bKL" || name == "origami_plus2" {
            sweep(name, &pts);
        }
    }
    Ok(())
}

/// Per-axis 1st-to-99th percentile spread — the extent of the structure's body,
/// ignoring protruding hairpins.
fn core_extent(pts: &[[f32; 3]]) -> [f32; 3] {
    spread(pts, 0.01, 0.99)
}

fn spread(pts: &[[f32; 3]], lo: f64, hi: f64) -> [f32; 3] {
    let mut out = [0.0f32; 3];
    for (k, o) in out.iter_mut().enumerate() {
        let mut v: Vec<f32> = pts.iter().map(|p| p[k]).collect();
        v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let idx = |q: f64| -> usize { (((v.len() - 1) as f64) * q).round() as usize };
        *o = v[idx(hi)] - v[idx(lo)];
    }
    out
}

/// Sweep the trimming percentile, to see whether an extreme aspect is a real
/// property of the body or an artefact of one statistic.
fn sweep(name: &str, pts: &[[f32; 3]]) {
    println!("  {name}: aspect x/y by trim percentile");
    for (lo, hi) in [(0.0, 1.0), (0.01, 0.99), (0.05, 0.95), (0.10, 0.90), (0.25, 0.75)] {
        let s = spread(pts, lo, hi);
        println!(
            "    trim {:>4.0}-{:<4.0}%  x {:>6.1}  y {:>6.1}  z {:>6.1}   x/y {:>6.2}   x/z {:>6.2}",
            lo * 100.0,
            hi * 100.0,
            s[0],
            s[1],
            s[2],
            s[0] / s[1].max(1e-6),
            s[0] / s[2].max(1e-6)
        );
    }
}