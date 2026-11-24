use std::path::{Path, PathBuf};

use rnatwine_core::config::Flags;
use rnatwine_core::geom::Vec3;
use rnatwine_run::experiment::Hand;
use rnatwine_run::maprelax::{self, MapInput, MapOptions};
use rnatwine_run::session::{solve_blocking, DesignFiles};

/// A map of `sites` (nm) at `res_ang`: one Gaussian of the term's own width per site on a 0.2 nm
/// grid reaching 3 nm beyond them, with seeded white noise; as an MRC file at `path`.
fn write_map(path: &Path, sites: &[Vec3], res_ang: f64, seed: u64) {
    let (sigma_nt, _) = maprelax::nucleotide_extent().expect("the residue library reads");
    let sigma =
        (res_ang / 10.0 / (std::f64::consts::PI * std::f64::consts::SQRT_2)).hypot(sigma_nt);
    let step = 0.2;
    let lo = [0, 1, 2].map(|a| sites.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min) - 3.0);
    let hi = [0, 1, 2].map(|a| sites.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max) + 3.0);
    let n = [0, 1, 2].map(|a| ((hi[a] - lo[a]) / step).ceil() as usize + 1);
    let peak = 2.5 * (2.0 * std::f64::consts::PI * sigma * sigma).powf(-1.5);
    let mut state = seed;
    let mut uniform = || {
        state =
            state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    let mut data = Vec::with_capacity(n[0] * n[1] * n[2]);
    for z in 0..n[2] {
        for y in 0..n[1] {
            for x in 0..n[0] {
                let p = [lo[0] + x as f64 * step, lo[1] + y as f64 * step, lo[2] + z as f64 * step];
                let mut v = 0.0;
                for s in sites {
                    let r2: f64 = (0..3).map(|a| (p[a] - s[a]).powi(2)).sum();
                    if r2 < 36.0 * sigma * sigma {
                        v += peak * (-r2 / (2.0 * sigma * sigma)).exp();
                    }
                }
                let (u, w) = (uniform(), uniform());
                let gauss = (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * w).cos();
                data.push((v + 0.04 * gauss) as f32);
            }
        }
    }
    let mut h = vec![0u8; 1024];
    let word =
        |h: &mut Vec<u8>, k: usize, v: i32| h[4 * k..4 * k + 4].copy_from_slice(&v.to_le_bytes());
    let real =
        |h: &mut Vec<u8>, k: usize, v: f32| h[4 * k..4 * k + 4].copy_from_slice(&v.to_le_bytes());
    for a in 0..3 {
        word(&mut h, a, n[a] as i32);
        word(&mut h, 7 + a, n[a] as i32);
        real(&mut h, 10 + a, (10.0 * step * n[a] as f64) as f32);
        real(&mut h, 13 + a, 90.0);
        word(&mut h, 16 + a, a as i32 + 1);
        real(&mut h, 49 + a, (10.0 * lo[a]) as f32);
    }
    word(&mut h, 3, 2);
    h[208..212].copy_from_slice(b"MAP ");
    h[212..216].copy_from_slice(&[0x44, 0x44, 0, 0]);
    let mut bytes = h;
    for v in &data {
        bytes.extend_from_slice(&v.to_le_bytes());
    }
    std::fs::write(path, bytes).expect("writes the map");
}

/// The fixture's sites turned and moved, and mirrored when `mirror`.
fn moved(sites: &[Vec3], mirror: bool) -> Vec<Vec3> {
    let (s, c) = 35_f64.to_radians().sin_cos();
    sites
        .iter()
        .map(|p| {
            let q = [c * p[0] - s * p[2] + 2.0, p[1] - 1.0, s * p[0] + c * p[2] + 4.0];
            if mirror {
                [-q[0], q[1], q[2]]
            } else {
                q
            }
        })
        .collect()
}

/// The lines of a PDB that are not the map's resolution record.
fn records(path: &Path) -> (Vec<String>, Vec<String>) {
    let text = std::fs::read_to_string(path).expect("reads the PDB");
    let (mut atoms, mut remarks) = (Vec::new(), Vec::new());
    for l in text.lines() {
        if l.starts_with("ATOM") || l.starts_with("HETATM") {
            atoms.push(l.to_string());
        } else if l.starts_with("REMARK 250 MAP") {
            remarks.push(l.to_string());
        }
    }
    (atoms, remarks)
}

/// What `rnatwine relax --map` writes for the solve `solved` and the map at `map`: the fitted
/// `.dat` and PDB in `out`.
fn command_line(
    solved: &rnatwine_run::session::Solved,
    map: &Path,
    hand: Hand,
    out: &Path,
) -> (PathBuf, PathBuf) {
    std::fs::create_dir_all(out).expect("scratch");
    let input = MapInput::read(map, Some(8.0)).expect("reads the map");
    let opts = MapOptions { hand, ..MapOptions::default() };
    let ready = maprelax::ready(&input, &solved.pos, &opts).expect("ready");
    let mut obs = rnatwine_core::solve::lbfgs::NoObserver;
    let stage = maprelax::relax_into_map(solved.parts(), &ready.mm, &mut obs).expect("relaxes");
    let done = maprelax::finish(&input, &ready, stage, None, &solved.pos, &opts).expect("finishes");
    let (dat, pdb) = (out.join("fitted.dat"), out.join("fitted.pdb"));
    maprelax::write_fitted(
        rnatwine_run::session::RunParts { report: &done.stage.report, ..solved.parts() },
        &done.stage.pos,
        input.map(),
        &done.record,
        Some(&dat),
        Some(&pdb),
    )
    .expect("writes");
    (dat, pdb)
}

#[test]
fn compare_relax_into_map_and_export_write_what_the_command_line_writes_in_either_hand() {
    crate::prefs::freeze();
    let fx = rnatwine_fixture::labelled("gui-maprelax", "closed");
    let files = DesignFiles::discover(&fx.dat).expect("the fixture discovers");
    let solved = solve_blocking(&files, &Flags::adopted(), None, None, None)
        .expect("relaxes")
        .expect("not cancelled");
    let sites: Vec<Vec3> = solved.pos.rows().collect();
    write_map(&fx.dir.join("as_read.mrc"), &moved(&sites, false), 8.0, 3);
    write_map(&fx.dir.join("mirror.mrc"), &moved(&sites, true), 8.0, 5);
    let script = fx.dir.join("shots.toml");
    std::fs::write(
        &script,
        r#"library = "."
[window]
width = 960
height = 640
ppp = 1.0

[[shot]]
name = "as-read"
design = "fixture"
relax = true
reference = "as_read.mrc"
map_relax = { resolution = 8.0 }
map_export = "gui_as_read"
step = "inspect"
page = "compare"
colour = "reference"

[[shot]]
name = "mirror"
design = "fixture"
relax = true
reference = "mirror.mrc"
map_relax = { resolution = 8.0, hand = "mirror" }
map_export = "gui_mirror"
step = "export"
"#,
    )
    .expect("writes the script");
    let out = fx.dir.join("out");
    let s = crate::app::shots::script(&script, &out, &[], true).expect("the script runs");
    assert_eq!(s.shots, 2);
    assert!(s.failed.is_empty(), "{:#?}", s.failed);
    for (map, hand, gui) in
        [("as_read.mrc", Hand::Auto, "gui_as_read"), ("mirror.mrc", Hand::Mirror, "gui_mirror")]
    {
        let (dat, pdb) =
            command_line(&solved, &fx.dir.join(map), hand, &fx.dir.join(format!("cli_{gui}")));
        let written = |ext: &str| {
            let names = std::fs::read_dir(fx.dir.join(gui)).expect("the app's folder");
            let mut found: Vec<PathBuf> = names
                .flatten()
                .map(|e| e.path())
                .filter(|p| p.to_string_lossy().ends_with(&format!(".fitted.{ext}")))
                .collect();
            assert_eq!(found.len(), 1, "{found:?}");
            found.pop().expect("one")
        };
        let (gdat, gpdb) = (written("dat"), written("pdb"));
        assert_eq!(
            std::fs::read(&gdat).expect("the app wrote the .dat"),
            std::fs::read(&dat).expect("the command line wrote the .dat"),
            "{map}: the fitted .dat differs"
        );
        let (ga, gr) = records(&gpdb);
        let (ca, cr) = records(&pdb);
        assert!(!ga.is_empty() && ga == ca, "{map}: the fitted PDB's atoms differ");
        // The records are the command line's, but for where the resolution came from.
        let differ: Vec<(&String, &String)> = gr.iter().zip(&cr).filter(|(a, b)| a != b).collect();
        assert_eq!(gr.len(), cr.len());
        assert_eq!(differ.len(), 1, "{differ:#?}");
        assert!(differ[0].0.contains("from the value entered in Compare"), "{differ:?}");
        assert!(differ[0].1.contains("from --map-resolution"), "{differ:?}");
        if hand == Hand::Mirror {
            assert!(gr.iter().any(|l| l.contains("volume flip #1 axis x")), "{gr:#?}");
        } else {
            assert!(gr.iter().any(|l| l.contains("MAP FRAME: the map's as read")), "{gr:#?}");
        }
    }
    let log = std::fs::read_to_string(out.join("capture.log")).expect("the log");
    // The run on screen is measured where the relax placed it, in the hand it took.
    assert!(log.contains("the map's mirror image fits clearly better"), "{log}");
    assert!(log.contains("volume flip #1 axis x"), "{log}");
    assert!(out.join("as-read.png").is_file() && out.join("mirror.png").is_file());
}
