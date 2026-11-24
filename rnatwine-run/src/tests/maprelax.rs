use super::*;
use crate::session::{solve_blocking, DesignFiles};
use rnatwine_core::config::Flags;

/// A seeded normal deviate (SplitMix64 and Box-Muller), so the maps are reproducible.
struct Normal(u64);

impl Normal {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    fn next(&mut self) -> f64 {
        let (u, v) = (self.uniform().max(1e-300), self.uniform());
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }
}

/// A map of `sites` (nm) at resolution `res_ang`: each site a Gaussian of the term's own
/// `sigma` and integral `scale`, on a 0.2 nm grid reaching 3 nm beyond them, with white noise of
/// `noise` added to every voxel.
fn simulated(sites: &[Vec3], res_ang: f64, scale: f64, noise: f64, seed: u64) -> MapInput {
    let (sigma_nt, _) = nucleotide_extent().expect("the residue library reads");
    let d = res_ang / 10.0;
    let sigma = (d / (std::f64::consts::PI * std::f64::consts::SQRT_2)).hypot(sigma_nt);
    let step = 0.2;
    let lo = [0, 1, 2].map(|a| sites.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min) - 3.0);
    let hi = [0, 1, 2].map(|a| sites.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max) + 3.0);
    let n = [0, 1, 2].map(|a| ((hi[a] - lo[a]) / step).ceil() as usize + 1);
    let peak = scale * (2.0 * std::f64::consts::PI * sigma * sigma).powf(-1.5);
    let mut data = vec![0.0f32; n[0] * n[1] * n[2]];
    let mut rng = Normal(seed);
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
                data[x + n[0] * (y + n[1] * z)] = (v + noise * rng.next()) as f32;
            }
        }
    }
    let (s, ss) =
        data.iter().fold((0.0, 0.0), |(s, ss), &v| (s + f64::from(v), ss + f64::from(v).powi(2)));
    let count = data.len() as f64;
    let map = DensityMap {
        n,
        axes: [0, 1, 2],
        step_ang: [10.0 * step; 3],
        origin_ang: lo.map(|v| 10.0 * v),
        data,
        mean: s / count,
        sd: (ss / count - (s / count).powi(2)).sqrt(),
    };
    MapInput {
        path: PathBuf::from("simulated.mrc"),
        reference: Reference::Map(map),
        resolution_ang: res_ang,
        resolution_from: "the test".to_string(),
    }
}

/// `p` bent about its middle: each site turned about an axis across the structure's long axis,
/// by an angle growing along it to `deg` at either end.
fn bent(p: &Positions, deg: f64) -> Positions {
    let rows: Vec<Vec3> = p.rows().collect();
    let c = rnatwine_core::linalg::mean(&rows);
    // The long axis and one across it, from the principal axes.
    let centred: Vec<Vec3> = rows.iter().map(|&x| rnatwine_core::geom::sub(x, c)).collect();
    let (v, _) = rnatwine_core::linalg::svd_right_tall(&centred);
    let (u, w) = (v[0], v[2]);
    let reach = centred.iter().map(|x| rnatwine_core::geom::dot(*x, u).abs()).fold(0.0, f64::max);
    let out: Vec<Vec3> = centred
        .iter()
        .map(|&x| {
            let t = rnatwine_core::geom::dot(x, u);
            let th = deg.to_radians() * t / reach;
            // Rodrigues about `w` through the centre.
            let (s, co) = th.sin_cos();
            let k = w;
            let kx = rnatwine_core::linalg::cross(k, x);
            let kd = rnatwine_core::geom::dot(k, x);
            [0, 1, 2].map(|a| c[a] + x[a] * co + kx[a] * s + k[a] * kd * (1.0 - co))
        })
        .collect();
    Positions::from_rows(&out)
}

fn rmsd(a: &Positions, b: &Positions) -> f64 {
    let a: Vec<Vec3> = a.rows().collect();
    let b: Vec<Vec3> = b.rows().collect();
    rnatwine_core::linalg::rigid_fit(&a, &b).2
}

fn relaxed(tag: &str) -> crate::session::Solved {
    let fx = rnatwine_fixture::labelled(tag, "closed");
    let files = DesignFiles::discover(&fx.dat).expect("the fixture discovers");
    solve_blocking(&files, &Flags::adopted(), None, None, None)
        .expect("the fixture relaxes")
        .expect("not cancelled")
}

#[test]
fn a_map_simulated_from_a_relaxed_model_pulls_the_relax_toward_its_source() {
    let solved = relaxed("maprelax-synthetic");
    // The source: the relaxed model bent 15 degrees at either end, simulated at 8 A with noise
    // at a tenth of a site's peak.
    let source = bent(&solved.pos, 15.0);
    let sites: Vec<Vec3> = source.rows().collect();
    let input = simulated(
        &sites,
        8.0,
        1.0,
        0.1 * (2.0 * std::f64::consts::PI * 0.27_f64.powi(2)).powf(-1.5),
        7,
    );
    let before = rmsd(&solved.pos, &source);
    assert!(before > 0.15, "the bend moves the model: {before} nm");
    // The map lies in the model's own frame, so the model is placed where it is. The two-helix
    // fixture is nearly symmetric, and the fit by shape turns it end for end: 0.105 nm from the
    // density by shape, 7.2 nm rms from the source nucleotide for nucleotide, with the true
    // registration the runner-up at 0.163 nm. The fit is `experiment`'s, tested there; the run
    // report gives its runner-up beside it.
    let model: Vec<Vec3> = solved.pos.rows().collect();
    let fitted =
        crate::experiment::place_in_map(input.map(), &model, crate::experiment::ENCLOSE_DEFAULT)
            .expect("places");
    assert!(fitted.runner_up_nm.is_finite() && fitted.runner_up_nm >= fitted.mean_nm);
    let here = MapPlacement {
        a: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        b: [0.0; 3],
        mirrored: false,
        ..fitted
    };
    let mm = prepare_placed(&input, &solved.pos, here.clone(), 1.0).expect("prepares");
    let mut obs = rnatwine_core::solve::lbfgs::NoObserver;
    let stage = relax_into_map(solved.parts(), &mm, &mut obs).expect("relaxes into the map");
    let after = rmsd(&stage.pos, &source);
    assert!(after < 0.5 * before, "toward the source: {before:.3} -> {after:.3} nm");
    assert!(
        stage.report.termination.as_str().starts_with("converged"),
        "{:?}",
        stage.report.termination
    );
    assert_eq!(stage.report.n_clashes_045, 0);
    assert!(stage.map_after < 0.0 && stage.elastic_after > stage.elastic_before);
    let (fit0, fit1) = (mm.correlation(&solved.pos), mm.correlation(&stage.pos));
    assert!(fit1 > fit0, "the correlation rises: {fit0:.3} -> {fit1:.3}");
    // A tenth of the weight moves it less, ten times more.
    let weak = prepare_placed(&input, &solved.pos, here, 0.1).expect("prepares");
    let weak =
        rmsd(&relax_into_map(solved.parts(), &weak, &mut obs).expect("relaxes").pos, &source);
    assert!(weak > after && weak < before, "0.1x: {weak:.3} nm, 1x {after:.3}, start {before:.3}");
}

#[test]
fn the_weight_s_ingredients_are_measured_back_from_a_map_made_with_them() {
    let solved = relaxed("maprelax-measured");
    let sites: Vec<Vec3> = solved.pos.rows().collect();
    let (scale, noise) = (2.5, 0.04);
    let input = simulated(&sites, 8.0, scale, noise, 11);
    // In the known placement (the map is in the model's frame; the fit by shape can turn this
    // near-symmetric fixture end for end, see below).
    let fitted =
        crate::experiment::place_in_map(input.map(), &sites, crate::experiment::ENCLOSE_DEFAULT)
            .expect("places");
    let here = MapPlacement {
        a: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        b: [0.0; 3],
        mirrored: false,
        ..fitted
    };
    let mm = prepare_placed(&input, &solved.pos, here.clone(), 1.0).expect("prepares");
    let st = &mm.stats;
    assert!((st.noise / noise - 1.0).abs() < 0.05, "noise {} against {noise}", st.noise);
    assert!(st.background.abs() < 0.1 * noise, "background {}", st.background);
    assert!((st.scale / scale - 1.0).abs() < 0.1, "scale {} against {scale}", st.scale);
    // w = kT s / (sigma_n^2 d^3), and the overlap at w s times the pair Gaussian's peak.
    let w = crate::ring_scan::KT_PN_NM * st.scale / (st.noise.powi(2) * 0.8_f64.powi(3));
    assert!((st.weight_derived / w - 1.0).abs() < 1e-12);
    let peak = (4.0 * std::f64::consts::PI * st.sigma_nm.powi(2)).powf(-1.5);
    assert!((mm.term.kappa() / (w * st.scale * peak) - 1.0).abs() < 1e-12);
    // The model is the map's own source: what it leaves within its reach is the noise.
    assert!((st.residual / noise - 1.0).abs() < 0.1, "residual {} against {noise}", st.residual);
    let r =
        prepare_placed_with(&input, &solved.pos, here, 1.0, NoiseFrom::Residual).expect("prepares");
    let ratio = r.stats.weight_derived / st.weight_derived;
    assert!((ratio - (st.noise / st.residual).powi(2)).abs() < 1e-9 * ratio, "{ratio}");
    assert_eq!(r.stats.noise_from, NoiseFrom::Residual);
    assert!(NoiseFrom::parse("halfmaps").is_err());
    // The term reads 0 at its start.
    let mut t = mm.term.clone();
    let mut g = vec![0.0; 3 * solved.pos.len()];
    assert!(rnatwine_core::solve::Term::energy_gradient(&mut t, &solved.pos, &mut g).abs() < 1e-6);
}

#[test]
fn a_resolution_is_read_from_the_emdb_header_beside_the_map() {
    let d = std::env::temp_dir().join("rnatwine-maprelax-header");
    std::fs::create_dir_all(&d).expect("scratch");
    std::fs::write(
        d.join("emd-1234.xml"),
        "<x><resolution_method>FSC</resolution_method>\n<resolution units=\"A\" res_type=\"BY AUTHOR\">6.5</resolution></x>",
    )
    .expect("writes");
    assert_eq!(emdb_resolution(&d.join("emd_1234.map")), Some((6.5, "emd-1234.xml".to_string())));
    assert_eq!(emdb_resolution(&d.join("emd_99.map")), None);
    assert_eq!(emdb_resolution(&d.join("model.mrc")), None);
    let mut b = vec![b' '; 1024];
    b[220..224].copy_from_slice(&1i32.to_le_bytes());
    b[224..250].copy_from_slice(b"refined, resolution 4.25 A");
    assert_eq!(label_resolution(&b), Some((4.25, "header label 1".to_string())));
}

#[test]
fn a_hand_set_places_the_model_in_that_hand_and_reports_the_other() {
    use crate::experiment::{place_in_map_hand, Hand, ENCLOSE_DEFAULT};
    let solved = relaxed("maprelax-hand");
    let sites: Vec<Vec3> = solved.pos.rows().collect();
    let input = simulated(&sites, 8.0, 2.5, 0.04, 5);
    let det = |a: &rnatwine_core::linalg::Mat3| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let place = |h| place_in_map_hand(input.map(), &sites, ENCLOSE_DEFAULT, h).expect("places");
    let (auto, read, mirror) = (place(Hand::Auto), place(Hand::AsRead), place(Hand::Mirror));
    assert!(!read.mirrored && det(&read.a) > 0.0);
    assert!(mirror.mirrored && det(&mirror.a) < 0.0);
    // The map is the model's own: as read fits better, and each reports the other's fit.
    assert!(read.mean_nm < mirror.mean_nm, "{} against {}", read.mean_nm, mirror.mean_nm);
    assert!((read.other_hand_nm - mirror.mean_nm).abs() < 1e-12);
    assert!(mirror.other_hand_nm.is_finite());
    // `auto` keeps the hand as read here, by the same fit.
    assert!(!auto.mirrored);
    assert_eq!((auto.a, auto.b), (read.a, read.b));
    assert_eq!(Hand::parse("as-read").expect("parses"), Hand::AsRead);
    assert!(Hand::parse("left").is_err());
}

fn det(a: &rnatwine_core::linalg::Mat3) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// `m` reversed along x with its origin and step kept: what ChimeraX's `volume flip #1 axis x`
/// makes of it.
fn flipped_x(m: &DensityMap) -> DensityMap {
    assert_eq!(m.axes, [0, 1, 2]);
    let [nx, ny, nz] = m.n;
    let mut data = vec![0.0f32; m.data.len()];
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                data[x + nx * (y + ny * z)] = m.data[(nx - 1 - x) + nx * (y + ny * z)];
            }
        }
    }
    DensityMap { data, ..m.clone() }
}

/// The fixture's relaxed sites turned and moved, and mirrored too when `mirror`: a map of them
/// is one the model fits as read, or only as its mirror image.
fn moved(sites: &[Vec3], mirror: bool) -> Vec<Vec3> {
    let (s, c) = 40_f64.to_radians().sin_cos();
    sites
        .iter()
        .map(|p| {
            let q = [c * p[0] - s * p[1] + 3.0, s * p[0] + c * p[1] - 2.0, p[2] + 5.0];
            if mirror {
                [-q[0], q[1], q[2]]
            } else {
                q
            }
        })
        .collect()
}

#[test]
fn the_map_frame_writes_the_structure_in_the_map_in_either_hand_and_keeps_it_right_handed() {
    use crate::experiment::{distances_at, Hand, ENCLOSE_DEFAULT};
    let solved = relaxed("maprelax-frame");
    let sites: Vec<Vec3> = solved.pos.rows().collect();
    for (mirror, hand) in [(false, Hand::AsRead), (true, Hand::Mirror)] {
        let input = simulated(&moved(&sites, mirror), 8.0, 2.5, 0.04, 3);
        let mm = prepare_with(&input, &solved.pos, ENCLOSE_DEFAULT, 1.0, NoiseFrom::Residual, hand)
            .expect("prepares");
        let pl = &mm.placement;
        assert_eq!(pl.mirrored, mirror);
        let frame = WriteFrame::new(pl, input.map(), MapFrame::Map);
        // Written by a proper motion, so the structure keeps its hand in either frame.
        assert!((det(&frame.a) - 1.0).abs() < 1e-9, "det {}", det(&frame.a));
        let written = frame.apply(&solved.pos);
        let m = input.map();
        if mirror {
            // The mirror image's frame: the map's grid middle along x, as ChimeraX flips it.
            let xc = (m.origin_ang[0] + (m.n[0] - 1) as f64 * m.step_ang[0] / 2.0) / 10.0;
            assert_eq!(frame.mirror_x_nm, Some(xc));
            assert!(frame.describe().contains("volume flip #1 axis x"), "{}", frame.describe());
        } else {
            assert_eq!(frame.mirror_x_nm, None);
        }
        // Taken back into the map as read, each written site is where the placement puts it.
        for (x, w) in sites.iter().zip(written.rows()) {
            let placed = rnatwine_core::linalg::mat_vec(&pl.a, *x);
            let back = frame.to_map(w);
            for k in 0..3 {
                assert!((back[k] - placed[k] - pl.b[k]).abs() < 1e-9);
            }
        }
        // In the map the frame is (the mirror image ChimeraX makes, for the mirror), the
        // written sites lie as far from the contour as the placement's fit says.
        let there = if mirror { flipped_x(m) } else { m.clone() };
        let pts: Vec<Vec3> = written.rows().collect();
        let (mean, _) = distances_at(&there, pl.level, &pts).expect("measures");
        assert!((mean - pl.mean_nm).abs() < 1e-9, "{mean} against {}", pl.mean_nm);
        // The other hand's mirror image does not hold them.
        let other = if mirror { m.clone() } else { flipped_x(m) };
        let (wrong, _) = distances_at(&other, pl.level, &pts).expect("measures");
        assert!(wrong > 3.0 * mean, "{wrong} nm in the other hand, {mean} in this one");
        // The model's frame writes the model as it is.
        let own = WriteFrame::new(pl, m, MapFrame::Model);
        assert_eq!(own.apply(&solved.pos).as_slice(), solved.pos.as_slice());
        let x = sites[0];
        let p = own.to_map(x);
        let q = rnatwine_core::linalg::mat_vec(&pl.a, x);
        assert!((0..3).all(|k| (p[k] - q[k] - pl.b[k]).abs() < 1e-12));
    }
    assert_eq!(MapFrame::parse("model").expect("parses"), MapFrame::Model);
    assert!(MapFrame::parse("chimerax").is_err());
}

#[test]
fn the_fitted_pdb_and_dat_record_the_map_hand_frame_weight_contour_and_fit() {
    use crate::experiment::{distances_at, Hand, Structure};
    let solved = relaxed("maprelax-records");
    let sites: Vec<Vec3> = solved.pos.rows().collect();
    let mut input = simulated(&moved(&sites, true), 8.0, 2.5, 0.04, 9);
    let dir = solved.files.dat.parent().expect("the fixture's folder").join("map-out");
    std::fs::create_dir_all(&dir).expect("scratch");
    input.path = dir.join("simulated.mrc");
    let opts = MapOptions { hand: Hand::Mirror, ..MapOptions::default() };
    let ready = ready(&input, &solved.pos, &opts).expect("ready");
    assert_eq!(ready.lines.len(), 7);
    assert!(ready.lines[1].contains("the map's mirror image, as --map-hand sets"));
    let mut obs = rnatwine_core::solve::lbfgs::NoObserver;
    let stage = relax_into_map(solved.parts(), &ready.mm, &mut obs).expect("relaxes");
    let done = finish(&input, &ready, stage, None, &solved.pos, &opts).expect("finishes");
    assert!(done.lines.iter().any(|l| l.starts_with("  map fit ")));
    let (dat, pdb) = (dir.join("fitted.dat"), dir.join("fitted.pdb"));
    let w = write_fitted(
        solved.parts(),
        &done.stage.pos,
        input.map(),
        &done.record,
        Some(&dat),
        Some(&pdb),
    )
    .expect("writes");
    let text = std::fs::read_to_string(&pdb).expect("reads");
    let remarks: Vec<&str> = text.lines().filter(|l| l.starts_with("REMARK 250 MAP")).collect();
    for key in [
        "MAP RELAX: RNAtwine",
        "MAP FILE: ",
        "MAP RESOLUTION: 8.00 A, from the test",
        "MAP HAND: the map's mirror image (set",
        "MAP FOLDER:",
        "MAP FRAME: the map's mirror image: the map reversed along x",
        "MAP FRAME: ChimeraX makes it with: volume flip #1 axis x",
        "MAP WEIGHT: ",
        "MAP CONTOUR: ",
        "MAP FIT: ",
        "MAP ENERGY: elastic",
    ] {
        assert!(remarks.iter().any(|l| l.contains(key)), "no {key:?} in {remarks:#?}");
    }
    assert!(text.contains(env!("CARGO_PKG_VERSION")));
    assert!(text.contains("volume flip #1 axis x"));
    assert!(text.lines().all(|l| l.len() <= 80), "a record over 80 columns");
    // The contour as recorded reads back to the one measured at.
    let level: f32 = remarks
        .iter()
        .find_map(|l| l.split("MAP CONTOUR: ").nth(1))
        .and_then(|t| t.split_whitespace().next())
        .and_then(|t| t.parse().ok())
        .expect("a contour");
    assert_eq!(level, done.record.level as f32);
    // The PDB's C1' atoms, measured on the map's mirror image as ChimeraX makes it, are as far
    // from the contour as the record says.
    let st = Structure::read(&pdb).expect("reads back");
    let c1: Vec<Vec3> = st.chains.iter().flat_map(|c| c.c1.iter().copied()).collect();
    assert_eq!(c1.len(), solved.pos.len());
    let (d, inside) =
        distances_at(&flipped_x(input.map()), done.record.level, &c1).expect("measures");
    let (rd, rin) = w.c1.expect("measured");
    assert!((10.0 * d - rd).abs() < 1e-9 && (inside - rin).abs() < 1e-12, "{d} {rd}");
    assert!(rd < 2.0 * done.record.written_sites.0 + 1.5, "C1' {rd} A, sites {:?}", done.record);
    // The sidecar beside the .dat carries the same record.
    let side =
        std::fs::read_to_string(crate::provenance::dat_provenance_path(&dat)).expect("reads");
    assert!(side.contains("# MAP FRAME: the map's mirror image"), "{side}");
    // The model's frame writes the same structure, unplaced.
    let rec = MapRecord {
        frame: WriteFrame::new(&ready.mm.placement, input.map(), MapFrame::Model),
        ..done.record.clone()
    };
    let own = dir.join("fitted_model_frame.pdb");
    write_fitted(solved.parts(), &done.stage.pos, input.map(), &rec, None, Some(&own))
        .expect("writes");
    let st0 = Structure::read(&own).expect("reads back");
    let fr = &done.record.frame;
    let worst = st0
        .chains
        .iter()
        .flat_map(|c| c.c1.iter())
        .zip(&c1)
        .map(|(x, y)| {
            let p = fr.apply_one(*x);
            (0..3).map(|k| (p[k] - y[k]).abs()).fold(0.0, f64::max)
        })
        .fold(0.0, f64::max);
    assert!(worst < 2e-4, "the two frames' C1' atoms differ by {worst} nm beyond the motion");
}
