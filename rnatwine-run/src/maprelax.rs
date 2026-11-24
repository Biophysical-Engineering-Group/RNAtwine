//! Relaxing a model into a cryo-EM map (`rnatwine relax --map`): the map read, the model placed
//! in it by the fit `compare` makes ([`experiment::place_in_map`], its mirror choice
//! included), the map turned into the density term ([`rnatwine_core::solve::density`]) with a
//! weight measured on the map, and the run's final model relaxed again from its result with the
//! term attached.
//!
//! The weight is a Gaussian likelihood's, in kT like the rest of the energy (docs/physics.md,
//! "Relaxing into a map"): with the map `y` read as `c + s * rho + noise`, `rho` the model's
//! density (one Gaussian of `sigma` per nucleotide), the noise Gaussian of standard deviation
//! `sigma_n` and `V / d^3` independent measurements in a volume `V` at resolution `d`, minus
//! the log-likelihood is, up to terms independent of the sites and the model's self-overlap,
//! `-(s / (sigma_n^2 d^3)) sum_i y~(x_i)` with `y~ = (y - c)` blurred by that Gaussian. `c` and
//! `sigma_n` are the median and the scaled median absolute deviation of the solvent (every
//! voxel beyond the model's reach, the zeros of a masked map left out); `s` is the least-squares
//! scale of the model's density against the map at the placed start; `sigma^2` is the
//! resolution's Gaussian (`d / (pi sqrt 2)`) plus one nucleotide's own spread (the residue
//! library's, mass-weighted). Nothing in it is set by hand; `--map-weight-scale` multiplies
//! it, only to show how a result depends on it.
//!
//! The structure fitted is written in the map's frame: the placement applied, so it opens on
//! the map. A map whose hand is the mirror of the model's holds no right-handed model as read,
//! so then the frame is its mirror image's, the one ChimeraX's `volume flip #1 axis x` makes
//! ([`WriteFrame`]). The files say which, with the map, its resolution, the hand, the weight,
//! the contour and the fit, in their records ([`MapRecord`]).
//!
//! Long-form notes: docs/physics.md, docs/term_reference.md, docs/app.md (CLI and app)

use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};
use rnatwine_core::analysis::report::{check, CheckOptions, RelaxationReport};
use rnatwine_core::geom::{Positions, Vec3};
use rnatwine_core::linalg::{mat_vec, Mat3};
use rnatwine_core::solve::density::{
    gaussian_blur, overlap_sum, DensityTerm, SplineGrid, KERNEL_SIGMAS,
};

use crate::experiment::{self, DensityMap, MapPlacement, Reference, ENCLOSE_DEFAULT};
use crate::session::{ExportSummary, RunParts};

/// The crop of the map the term keeps reaches this far beyond the model's reach on every side,
/// nm: numerical support, not a model value. A site that leaves it feels no map; the report
/// counts sites near its edge ([`MapStage::near_edge`]), which should be none.
pub const CROP_MARGIN_NM: f64 = 2.0;

/// The fewest solvent voxels the noise is read from: the scaled MAD is then good to about a
/// tenth (relative standard error about `1.17 / sqrt(n)`).
pub const MIN_SOLVENT_VOXELS: usize = 100;

/// The relax into a map's schedule: the adopted one ([`Precondition::ADOPTED`]), its first
/// build due as soon as the gradient passes the gate, with no iteration count before it
/// ([`relax_into_map`]).
///
/// [`Precondition::ADOPTED`]: rnatwine_core::solve::lbfgs::Precondition::ADOPTED
pub const MAP_PRECONDITION: rnatwine_core::solve::lbfgs::Precondition =
    rnatwine_core::solve::lbfgs::Precondition {
        from_iter: 0,
        ..rnatwine_core::solve::lbfgs::Precondition::ADOPTED
    };

/// `1 / Phi^-1(3/4)`: the median absolute deviation of a Gaussian times this is its standard
/// deviation.
const MAD_TO_SD: f64 = 1.482_602_218_505_602;

/// Standard atomic weights, g/mol, of the heavy atoms of a nucleotide.
fn atomic_mass(name: &str) -> Option<f64> {
    match name.chars().next()? {
        'C' => Some(12.011),
        'N' => Some(14.007),
        'O' => Some(15.999),
        'P' => Some(30.974),
        _ => None,
    }
}

/// One nucleotide's mass about its centre, from the residue library (A, C, G, U monomers,
/// heavy atoms, mass-weighted): the spread along one axis (rms over the four), and the
/// farthest atom from the centre, nm.
///
/// # Errors
/// When the library does not read.
pub fn nucleotide_extent() -> Result<(f64, f64)> {
    let lib = rnatwine_pdb::residues::rnalib().map_err(|e| anyhow::anyhow!("{e}"))?;
    let (mut var, mut far, mut k) = (0.0, 0.0_f64, 0usize);
    for b in ['A', 'C', 'G', 'U'] {
        let res = lib.get(&b).with_context(|| format!("base {b} is not in the residue library"))?;
        let atoms: Vec<(f64, Vec3)> =
            res.iter().filter_map(|(n, p)| atomic_mass(n).map(|m| (m, *p))).collect();
        let m: f64 = atoms.iter().map(|a| a.0).sum();
        let c = [0, 1, 2].map(|a| atoms.iter().map(|(w, p)| w * p[a]).sum::<f64>() / m);
        let r2 = |p: &Vec3| (0..3).map(|a| (p[a] - c[a]).powi(2)).sum::<f64>();
        var += atoms.iter().map(|(w, p)| w * r2(p)).sum::<f64>() / m / 3.0;
        far = far.max(atoms.iter().map(|(_, p)| r2(p).sqrt()).fold(0.0, f64::max));
        k += 1;
    }
    // The library is in Angstrom.
    Ok(((var / k as f64).sqrt() / 10.0, far / 10.0))
}

/// Which noise the weight is read from ([`prepare_with`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NoiseFrom {
    /// The solvent's: every voxel beyond the model's reach. The likelihood's noise without the
    /// model's error; on the 4.9, 6.5 and 12 A maps of the validation a weight read from it
    /// pulled helix steps left-handed.
    Solvent,
    /// What the placed model leaves of the map within its reach at the start: noise and model
    /// error together (the default, `relax --map`'s).
    #[default]
    Residual,
}

impl NoiseFrom {
    /// `solvent` or `residual`.
    ///
    /// # Errors
    /// Any other word.
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "solvent" => Ok(Self::Solvent),
            "residual" => Ok(Self::Residual),
            _ => bail!("--map-noise takes solvent or residual, not {s:?}"),
        }
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Solvent => "solvent",
            Self::Residual => "residual",
        }
    }
}

/// A map to relax into, and its resolution.
pub struct MapInput {
    pub path: PathBuf,
    /// The map, as `compare` reads it.
    pub reference: Reference,
    /// The resolution the map is blurred to and its measurements counted at, A.
    pub resolution_ang: f64,
    /// Where the resolution came from.
    pub resolution_from: String,
}

impl MapInput {
    /// Read a map. The resolution is `resolution_ang` when given, else the EMDB header beside
    /// the map (`emd-N.xml`, `emd-N-v30.xml`), else a header label that states it.
    ///
    /// # Errors
    /// When the map does not read or no resolution is found.
    pub fn read(path: &Path, resolution_ang: Option<f64>) -> Result<Self> {
        let bytes = std::fs::read(path).with_context(|| format!("reading {}", path.display()))?;
        let map = DensityMap::parse(&bytes)
            .with_context(|| format!("reading {} as a density map", path.display()))?;
        let (resolution_ang, resolution_from) = match resolution_ang {
            Some(r) => (r, "--map-resolution".to_string()),
            None => match found_resolution(path, &bytes) {
                Some(found) => found,
                None => bail!(
                    "{}: no resolution found (no EMDB header emd-N.xml beside it, no header label \
                     stating one): give --map-resolution",
                    path.display()
                ),
            },
        };
        ensure!(
            resolution_ang.is_finite() && resolution_ang > 0.0,
            "a map resolution of {resolution_ang} A"
        );
        Ok(Self {
            path: path.to_path_buf(),
            reference: Reference::Map(map),
            resolution_ang,
            resolution_from,
        })
    }

    /// The map.
    #[must_use]
    pub fn map(&self) -> &DensityMap {
        match &self.reference {
            Reference::Map(m) => m,
            _ => unreachable!("a MapInput holds a map"),
        }
    }
}

/// The resolution the map states without being told: the EMDB header beside it, else a header
/// label ([`emdb_resolution`], [`label_resolution`]); `bytes` are the map's, or its first 1024.
#[must_use]
pub fn found_resolution(map: &Path, bytes: &[u8]) -> Option<(f64, String)> {
    emdb_resolution(map).or_else(|| label_resolution(bytes))
}

/// [`found_resolution`] of the map at `path`, reading only its header.
#[must_use]
pub fn resolution_of(path: &Path) -> Option<(f64, String)> {
    use std::io::Read;
    let mut head = vec![0u8; 1024];
    let read = std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut head)).is_ok();
    found_resolution(path, if read { &head } else { &[] })
}

/// The resolution an EMDB header beside the map states, A: `<resolution ...>4.9</resolution>`
/// in `emd-N.xml` or `emd-N-v30.xml`, N read from the map's name (`emd_N.map`).
#[must_use]
pub fn emdb_resolution(map: &Path) -> Option<(f64, String)> {
    let stem = map.file_name()?.to_string_lossy().to_ascii_lowercase();
    let at = stem.find("emd")? + 3;
    let digits: String = stem[at..]
        .trim_start_matches(['_', '-'])
        .chars()
        .take_while(char::is_ascii_digit)
        .collect();
    if digits.is_empty() {
        return None;
    }
    let dir = map.parent().unwrap_or(Path::new("."));
    for name in
        [format!("emd-{digits}.xml"), format!("emd-{digits}-v30.xml"), format!("emd_{digits}.xml")]
    {
        let p = dir.join(&name);
        let Ok(text) = std::fs::read_to_string(&p) else { continue };
        let mut rest = text.as_str();
        while let Some(i) = rest.find("<resolution") {
            rest = &rest[i + "<resolution".len()..];
            // `<resolution>` or `<resolution units=...>`, not `<resolution_method>`.
            if !(rest.starts_with('>') || rest.starts_with(' ')) {
                continue;
            }
            let Some(open) = rest.find('>') else { break };
            let Some(close) = rest.find("</resolution>") else { break };
            if let Ok(v) = rest[open + 1..close].trim().parse::<f64>() {
                return Some((v, name));
            }
        }
    }
    None
}

/// The resolution a header label states (`... resolution 4.9 ...`), A.
#[must_use]
pub fn label_resolution(bytes: &[u8]) -> Option<(f64, String)> {
    if bytes.len() < 1024 {
        return None;
    }
    let nlabl = i32::from_le_bytes(bytes[220..224].try_into().ok()?).clamp(0, 10) as usize;
    for k in 0..nlabl {
        let label =
            String::from_utf8_lossy(&bytes[224 + 80 * k..304 + 80 * k]).to_ascii_lowercase();
        let Some(i) = label.find("resolution") else { continue };
        let tail = &label[i + "resolution".len()..];
        let start = tail.find(|c: char| c.is_ascii_digit())?;
        let num: String =
            tail[start..].chars().take_while(|c| c.is_ascii_digit() || *c == '.').collect();
        if let Ok(v) = num.parse::<f64>() {
            return Some((v, format!("header label {}", k + 1)));
        }
    }
    None
}

/// The map's grid in x, y, z order, nm.
#[derive(Debug, Clone, Copy)]
struct Grid {
    n: [usize; 3],
    origin: Vec3,
    step: Vec3,
}

impl Grid {
    fn of(m: &DensityMap) -> Self {
        let mut n = [0; 3];
        for k in 0..3 {
            n[m.axes[k]] = m.n[k];
        }
        Self { n, origin: m.origin_ang.map(|v| v / 10.0), step: m.step_ang.map(|v| v / 10.0) }
    }

    /// The map value at grid point `(x, y, z)`.
    fn value(m: &DensityMap, i: [usize; 3]) -> f32 {
        let f = [i[m.axes[0]], i[m.axes[1]], i[m.axes[2]]];
        m.data[f[0] + m.n[0] * (f[1] + m.n[1] * f[2])]
    }

    /// Grid points within `r` of `p` (nm), each with its squared distance.
    fn near(&self, p: Vec3, r: f64, mut f: impl FnMut([usize; 3], f64)) {
        let lo = [0, 1, 2]
            .map(|a| ((p[a] - r - self.origin[a]) / self.step[a]).ceil().max(0.0) as usize);
        let hi = [0, 1, 2].map(|a| {
            let h = ((p[a] + r - self.origin[a]) / self.step[a]).floor();
            if h < 0.0 {
                None
            } else {
                Some((h as usize).min(self.n[a] - 1))
            }
        });
        let (Some(hx), Some(hy), Some(hz)) = (hi[0], hi[1], hi[2]) else { return };
        for z in lo[2]..=hz {
            let dz = self.origin[2] + z as f64 * self.step[2] - p[2];
            for y in lo[1]..=hy {
                let dy = self.origin[1] + y as f64 * self.step[1] - p[1];
                for x in lo[0]..=hx {
                    let dx = self.origin[0] + x as f64 * self.step[0] - p[0];
                    let d2 = dx * dx + dy * dy + dz * dz;
                    if d2 <= r * r {
                        f([x, y, z], d2);
                    }
                }
            }
        }
    }
}

/// What the weight was derived from, and the term's scale.
#[derive(Debug, Clone)]
pub struct MapStats {
    pub resolution_nm: f64,
    /// The resolution's Gaussian, `d / (pi sqrt 2)`, nm.
    pub sigma_res_nm: f64,
    /// One nucleotide's spread along an axis, nm ([`nucleotide_extent`]).
    pub sigma_nt_nm: f64,
    /// The blur: one nucleotide's density at the map's resolution, nm.
    pub sigma_nm: f64,
    /// The model's reach: the farthest atom of a nucleotide from its centre plus the
    /// resolution, nm. Voxels beyond it from every site are solvent.
    pub reach_nm: f64,
    /// The solvent's median (the background `c`) and noise (scaled MAD), map units.
    pub background: f64,
    pub noise: f64,
    pub n_solvent: usize,
    /// Voxels left out as a mask's exact zeros.
    pub n_masked: usize,
    /// One nucleotide's density in the map, map units nm^3 (least squares at the start).
    pub scale: f64,
    /// The derived weight, pN nm per map unit, before `weight_scale`.
    pub weight_derived: f64,
    pub weight_scale: f64,
    /// Mean of `w y~` over the sites at the start, kT: how deep a site sits in the map term.
    pub depth_kt: f64,
    /// Median over the sites at the start of the term's curvature (mean of the Hessian's
    /// diagonal), pN/nm.
    pub curvature_pn_nm: f64,
    /// The crop's grid points.
    pub crop_n: [usize; 3],
    /// What the model leaves of the map at the start: the standard deviation of
    /// `y - c - s rho` over the voxels within the model's reach (a mask's zeros left out), map
    /// units, and how many voxels. Noise and model error together; the weight read from it
    /// (`--map-noise residual`) is `(noise / residual)^2` times the solvent's.
    pub residual: f64,
    pub n_region: usize,
    /// Which of the two the weight was read from.
    pub noise_from: NoiseFrom,
}

/// A map made ready for a model: the term and what it was built from.
pub struct MapModel {
    pub term: DensityTerm,
    pub placement: MapPlacement,
    pub stats: MapStats,
    /// The hand `compare`'s numbers ([`MapModel::fit`]) fit the map in: the hand set, or
    /// `Auto` (each fit chooses, as `compare` does).
    pub hand: experiment::Hand,
    /// The crop of the raw map (x fastest), for the correlation.
    crop: Grid,
    crop_raw: Vec<f32>,
}

/// kT, pN nm: the energy unit the weight is stated in ([`crate::ring_scan::KT_PN_NM`]).
const KT: f64 = crate::ring_scan::KT_PN_NM;

/// Make `input` ready for a model at `pos` (nm): place it, measure the solvent, blur, crop and
/// interpolate, and derive the weight from the solvent's noise ([`NoiseFrom::Solvent`];
/// `relax --map` reads the residual's by default, through [`prepare_with`]); `weight_scale`
/// multiplies the weight.
///
/// # Errors
/// When the map holds nothing above the contour, too little solvent, or no density at the
/// model's sites.
#[allow(clippy::too_many_lines)]
pub fn prepare(
    input: &MapInput,
    pos: &Positions,
    enclose: f64,
    weight_scale: f64,
) -> Result<MapModel> {
    prepare_with(input, pos, enclose, weight_scale, NoiseFrom::Solvent, experiment::Hand::Auto)
}

/// [`prepare`] with the weight's noise read from `noise` and the model placed in the map's
/// hand `hand` ([`experiment::place_in_map_hand`]).
///
/// # Errors
/// As [`prepare`].
pub fn prepare_with(
    input: &MapInput,
    pos: &Positions,
    enclose: f64,
    weight_scale: f64,
    noise: NoiseFrom,
    hand: experiment::Hand,
) -> Result<MapModel> {
    let sites: Vec<Vec3> = pos.rows().collect();
    let placement = experiment::place_in_map_hand(input.map(), &sites, enclose, hand)?;
    let mut mm = prepare_placed_with(input, pos, placement, weight_scale, noise)?;
    mm.hand = hand;
    Ok(mm)
}

/// [`prepare`] in a placement given: a second map in the first's frame (the other half map)
/// read where the first placed the model.
///
/// # Errors
/// As [`prepare`].
#[allow(clippy::too_many_lines)]
pub fn prepare_placed(
    input: &MapInput,
    pos: &Positions,
    placement: MapPlacement,
    weight_scale: f64,
) -> Result<MapModel> {
    prepare_placed_with(input, pos, placement, weight_scale, NoiseFrom::Solvent)
}

/// [`prepare_placed`] with the weight's noise read from `noise_from`.
///
/// # Errors
/// As [`prepare`].
#[allow(clippy::too_many_lines)]
pub fn prepare_placed_with(
    input: &MapInput,
    pos: &Positions,
    placement: MapPlacement,
    weight_scale: f64,
    noise_from: NoiseFrom,
) -> Result<MapModel> {
    ensure!(weight_scale.is_finite() && weight_scale > 0.0, "a map weight scale of {weight_scale}");
    let m = input.map();
    let sites: Vec<Vec3> = pos.rows().collect();
    let at = |x: Vec3| {
        let v = rnatwine_core::linalg::mat_vec(&placement.a, x);
        [v[0] + placement.b[0], v[1] + placement.b[1], v[2] + placement.b[2]]
    };
    let placed: Vec<Vec3> = sites.iter().map(|&x| at(x)).collect();
    let grid = Grid::of(m);

    let d = input.resolution_ang / 10.0;
    let (sigma_nt, far) = nucleotide_extent()?;
    let sigma_res = d / (std::f64::consts::PI * std::f64::consts::SQRT_2);
    let sigma = sigma_res.hypot(sigma_nt);
    let reach = far + d;

    // ── solvent: every voxel beyond the reach of every site, a mask's zeros left out ──
    let total = m.data.len();
    let mut near = vec![false; total];
    for &p in &placed {
        grid.near(p, reach, |i, _| {
            let f = [i[m.axes[0]], i[m.axes[1]], i[m.axes[2]]];
            near[f[0] + m.n[0] * (f[1] + m.n[1] * f[2])] = true;
        });
    }
    let mut solvent: Vec<f64> = Vec::new();
    let mut n_masked = 0;
    for (k, &v) in m.data.iter().enumerate() {
        if near[k] {
            continue;
        }
        if v == 0.0 {
            n_masked += 1;
        } else {
            solvent.push(f64::from(v));
        }
    }
    drop(near);
    ensure!(
        solvent.len() >= MIN_SOLVENT_VOXELS,
        "{} voxel(s) of solvent beyond {:.2} nm of the model, too few to read the map's noise \
         from (at least {MIN_SOLVENT_VOXELS})",
        solvent.len(),
        reach
    );
    let n_solvent = solvent.len();
    let median = |v: &mut Vec<f64>| -> f64 {
        let k = v.len() / 2;
        *v.select_nth_unstable_by(k, f64::total_cmp).1
    };
    let background = median(&mut solvent);
    for v in &mut solvent {
        *v = (*v - background).abs();
    }
    let noise = MAD_TO_SD * median(&mut solvent);
    drop(solvent);
    ensure!(
        noise > 0.0,
        "the map's solvent is flat (no noise beyond {reach:.2} nm of the model): a map whose \
         solvent was flattened carries no noise to weigh it by"
    );

    // ── the crop, blurred and interpolated ──
    let margin = CROP_MARGIN_NM + reach;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in &placed {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let index = |a: usize, x: f64| (x - grid.origin[a]) / grid.step[a];
    let clamp = |a: usize, x: f64| x.max(0.0).min((grid.n[a] - 1) as f64) as usize;
    let c_lo = [0, 1, 2].map(|a| clamp(a, index(a, lo[a] - margin).floor()));
    let c_hi = [0, 1, 2].map(|a| clamp(a, index(a, hi[a] + margin).ceil()));
    let crop_n = [0, 1, 2].map(|a| c_hi[a] - c_lo[a] + 1);
    ensure!(crop_n.iter().all(|&k| k >= 2), "the model lies off the map's grid");
    // The blur reads a kernel's half-width beyond the crop; beyond the grid, the solvent level.
    let half = [0, 1, 2].map(|a| (KERNEL_SIGMAS * sigma / grid.step[a]).ceil() as usize);
    let e_lo = [0, 1, 2].map(|a| c_lo[a] as isize - half[a] as isize);
    let e_n = [0, 1, 2].map(|a| crop_n[a] + 2 * half[a]);
    let mut ext = vec![0.0; e_n[0] * e_n[1] * e_n[2]];
    let mut crop_raw = vec![0.0f32; crop_n[0] * crop_n[1] * crop_n[2]];
    for z in 0..e_n[2] {
        for y in 0..e_n[1] {
            for x in 0..e_n[0] {
                let g = [e_lo[0] + x as isize, e_lo[1] + y as isize, e_lo[2] + z as isize];
                if (0..3).any(|a| g[a] < 0 || g[a] >= grid.n[a] as isize) {
                    continue;
                }
                let i = [g[0] as usize, g[1] as usize, g[2] as usize];
                let v = Grid::value(m, i);
                // A mask's zeros are no measurement: the solvent level.
                ext[x + e_n[0] * (y + e_n[1] * z)] =
                    if v == 0.0 { 0.0 } else { f64::from(v) - background };
                let c = [0, 1, 2].map(|a| i[a] as isize - c_lo[a] as isize);
                if (0..3).all(|a| c[a] >= 0 && (c[a] as usize) < crop_n[a]) {
                    crop_raw
                        [c[0] as usize + crop_n[0] * (c[1] as usize + crop_n[1] * c[2] as usize)] =
                        v;
                }
            }
        }
    }
    gaussian_blur(&mut ext, e_n, grid.step, sigma);
    let mut blurred = vec![0.0; crop_raw.len()];
    for z in 0..crop_n[2] {
        for y in 0..crop_n[1] {
            for x in 0..crop_n[0] {
                blurred[x + crop_n[0] * (y + crop_n[1] * z)] =
                    ext[(x + half[0]) + e_n[0] * ((y + half[1]) + e_n[1] * (z + half[2]))];
            }
        }
    }
    drop(ext);
    let c_origin = [0, 1, 2].map(|a| grid.origin[a] + c_lo[a] as f64 * grid.step[a]);
    let spline = SplineGrid::interpolating(&blurred, crop_n, c_origin, grid.step);
    drop(blurred);

    // ── the scale: least squares of the model's density against the map at the start ──
    // `s = sum_i y~(x_i) / sum_ij G2(r_ij)`, `G2` the overlap of two sites' Gaussians,
    // normalised: `(4 pi sigma^2)^-3/2 exp(-r^2 / (4 sigma^2))`.
    let at_sites: Vec<f64> = placed.iter().map(|&p| spline.eval(p).0).collect();
    let sum_y: f64 = at_sites.iter().sum();
    let g2_peak = (4.0 * std::f64::consts::PI * sigma * sigma).powf(-1.5);
    let overlap = g2_peak * overlap_sum(pos, sigma);
    let scale = sum_y / overlap;
    ensure!(
        scale > 0.0,
        "the model's sites read no density above the map's solvent level as placed: is it the \
         map of this structure?"
    );
    let crop = Grid { n: crop_n, origin: c_origin, step: grid.step };
    let (residual, n_region) = residual(&crop, &crop_raw, &placed, sigma, reach, background, scale);
    let used = match noise_from {
        NoiseFrom::Solvent => noise,
        NoiseFrom::Residual => residual,
    };
    ensure!(used > 0.0, "no {} noise to weigh the map by", noise_from.as_str());
    let weight_derived = KT * scale / (used * used * d.powi(3));
    let weight = weight_derived * weight_scale;
    let depth_kt = weight * sum_y / placed.len() as f64 / KT;
    let mut curv: Vec<f64> = placed
        .iter()
        .map(|&p| {
            let h = 1e-4;
            (0..3)
                .map(|a| {
                    let (mut pp, mut pm) = (p, p);
                    pp[a] += h;
                    pm[a] -= h;
                    -(spline.eval(pp).1[a] - spline.eval(pm).1[a]) / (2.0 * h)
                })
                .sum::<f64>()
                / 3.0
                * weight
        })
        .collect();
    let k = curv.len() / 2;
    let curvature_pn_nm = *curv.select_nth_unstable_by(k, f64::total_cmp).1;
    // The likelihood's two parts at one scale: `-w sum_i y~` and `w s sum_{i<j} G2`.
    let kappa = weight * scale * g2_peak;
    let term = DensityTerm::new(spline, placement.a, placement.b, weight, sigma, kappa, pos);
    Ok(MapModel {
        term,
        placement,
        hand: experiment::Hand::Auto,
        stats: MapStats {
            resolution_nm: d,
            sigma_res_nm: sigma_res,
            sigma_nt_nm: sigma_nt,
            sigma_nm: sigma,
            reach_nm: reach,
            background,
            noise,
            n_solvent,
            n_masked,
            scale,
            weight_derived,
            weight_scale,
            depth_kt,
            curvature_pn_nm,
            crop_n,
            residual,
            n_region,
            noise_from,
        },
        crop,
        crop_raw,
    })
}

/// The standard deviation of `y - c - s rho` over the voxels of `crop` within `reach` of a
/// site, `rho` the model's density (a normalised Gaussian of `sigma` per site at `placed`), a
/// mask's zeros left out; and how many voxels.
fn residual(
    crop: &Grid,
    raw: &[f32],
    placed: &[Vec3],
    sigma: f64,
    reach: f64,
    background: f64,
    scale: f64,
) -> (f64, usize) {
    let mut rho = vec![0.0f64; raw.len()];
    let mut inside = vec![false; raw.len()];
    let two_s2 = 2.0 * sigma * sigma;
    let peak = scale * (std::f64::consts::PI * two_s2).powf(-1.5);
    for &p in placed {
        crop.near(p, reach, |i, d2| {
            let k = i[0] + crop.n[0] * (i[1] + crop.n[1] * i[2]);
            rho[k] += peak * (-d2 / two_s2).exp();
            inside[k] = true;
        });
    }
    let (mut ss, mut n) = (0.0, 0usize);
    for k in 0..raw.len() {
        if inside[k] && raw[k] != 0.0 {
            ss += (f64::from(raw[k]) - background - rho[k]).powi(2);
            n += 1;
        }
    }
    ((ss / n.max(1) as f64).sqrt(), n)
}

/// The model against the map at one geometry.
#[derive(Debug, Clone)]
pub struct MapFit {
    /// `compare`'s numbers: mean distance of a site from the contoured density (A), the share
    /// of sites inside the contour, the share of the density within 1 nm of the model, and
    /// whether the mirror image was fitted.
    pub mean_ang: f64,
    pub inside: f64,
    pub covered: f64,
    pub mirrored: bool,
    /// Correlation of the map with the model's density (a Gaussian of [`MapStats::sigma_nm`]
    /// per site) over the voxels within the model's reach, in the term's placement.
    pub correlation: f64,
}

impl MapModel {
    /// The correlation of the map with the model's density at `pos`, over the voxels within the
    /// model's reach ([`MapFit::correlation`]).
    #[must_use]
    pub fn correlation(&self, pos: &Positions) -> f64 {
        let g = &self.crop;
        let mut rho = vec![0.0f64; self.crop_raw.len()];
        let mut inside = vec![false; self.crop_raw.len()];
        let two_s2 = 2.0 * self.stats.sigma_nm.powi(2);
        for x in pos.rows() {
            let p = self.term.in_map(x);
            g.near(p, self.stats.reach_nm, |i, d2| {
                let k = i[0] + g.n[0] * (i[1] + g.n[1] * i[2]);
                rho[k] += (-d2 / two_s2).exp();
                inside[k] = true;
            });
        }
        let (mut n, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for k in 0..rho.len() {
            if !inside[k] {
                continue;
            }
            let (a, b) = (f64::from(self.crop_raw[k]), rho[k]);
            n += 1.0;
            sx += a;
            sy += b;
            sxx += a * a;
            syy += b * b;
            sxy += a * b;
        }
        let cov = sxy - sx * sy / n;
        let va = sxx - sx * sx / n;
        let vb = syy - sy * sy / n;
        cov / (va * vb).sqrt()
    }

    /// The model at `pos` against the map: `compare`'s fit and the correlation.
    ///
    /// # Errors
    /// As [`experiment::compare`].
    pub fn fit(&self, input: &MapInput, pos: &Positions, enclose: f64) -> Result<MapFit> {
        let seq = vec!['N'; pos.len()];
        let strands = vec![(0..pos.len()).collect::<Vec<_>>()];
        let model = experiment::Model { pos, seq: &seq, strands: &strands };
        let c = experiment::compare_hand(&input.reference, &model, enclose, self.hand)?;
        Ok(MapFit {
            mean_ang: c.mean_ang,
            inside: c.inside.unwrap_or(f64::NAN),
            covered: c.covered,
            mirrored: c.mirrored,
            correlation: self.correlation(pos),
        })
    }
}

/// A relax into a map: the final model of a run with the density term attached, relaxed from
/// the run's result.
pub struct MapStage {
    /// The relaxed positions, nm, in the model's frame (the map's placement is
    /// [`MapModel::placement`]).
    pub pos: Positions,
    /// The run's own energy (the model without the map) at its result and here, pN nm.
    pub elastic_before: f64,
    pub elastic_after: f64,
    /// The map term here, pN nm: its change since the run's result, where it reads 0; and
    /// that change split into the map part and the self-overlap part.
    pub map_after: f64,
    pub map_parts: (f64, f64),
    /// The relax's report: termination, clashes, loops formed. Its energy includes the map
    /// term.
    pub report: RelaxationReport,
    pub solve_s: f64,
    /// RMSD of the relaxed sites from the run's result after superposition, nm.
    pub shape_rmsd_nm: f64,
    /// Sites within two grid steps of the crop's edge, or past it, at the end.
    pub near_edge: usize,
}

/// Prints a progress line every `every_s` seconds on stderr.
pub struct EveryProgress {
    every_s: f64,
    t0: std::time::Instant,
    last: f64,
}

impl EveryProgress {
    #[must_use]
    pub fn new(every_s: f64) -> Self {
        Self { every_s, t0: std::time::Instant::now(), last: 0.0 }
    }
}

impl rnatwine_core::solve::lbfgs::Observer for EveryProgress {
    fn on_iterate(
        &mut self,
        p: &rnatwine_core::solve::lbfgs::Progress<'_>,
    ) -> rnatwine_core::solve::lbfgs::Control {
        let t = self.t0.elapsed().as_secs_f64();
        if t - self.last >= self.every_s {
            self.last = t;
            eprintln!(
                "map progress      {:>7.0} s   iteration {:>7}   energy {:>16.6}   |g| {:.2e}",
                t, p.n_iter, p.energy, p.grad_inf
            );
        }
        rnatwine_core::solve::lbfgs::Control::Continue
    }

    fn wants_x(&self, _n_iter: usize) -> bool {
        false
    }
}

/// Relax `run`'s final model with `mm`'s term attached, from `run`'s result, under the run's
/// final relax (its iteration cap and the preconditioned schedule). A ring solved symmetric is
/// relaxed whole: a map need not share the ring's symmetry. `run` is a finished solve's parts
/// ([`crate::session::Solved::parts`]) or an earlier run's on its restored case.
///
/// # Errors
/// When the relax fails or is stopped.
pub fn relax_into_map(
    run: RunParts<'_>,
    mm: &MapModel,
    obs: &mut dyn rnatwine_core::solve::lbfgs::Observer,
) -> Result<MapStage> {
    let mut model = run.case.model.clone();
    model.symmetry = None;
    model.terms.density = Some(Box::new(mm.term.clone()));
    // The adopted schedule, but the exact-Hessian preconditioner is built as soon as the
    // gradient is at or below its gate rather than from iteration 20,000: the map term moves the
    // energy by millions of pN nm, which leaves plain L-BFGS too few significant digits to reach
    // the gradient stop (line searches fail at |g| 0.1-0.5 pN), so only the Newton stop can end
    // the solve converged.
    let opt = rnatwine_core::solve::lbfgs::Options {
        maxiter: run.flags.plain_maxiter,
        maxfun: run.flags.plain_maxiter * 2,
        precondition: Some(MAP_PRECONDITION),
        ..rnatwine_core::solve::lbfgs::Options::default()
    };
    let t0 = std::time::Instant::now();
    let r = match rnatwine_core::solve::elastic::relax_observed(
        &mut model,
        Some(run.pos),
        &[],
        None,
        &opt,
        false,
        obs,
    )? {
        rnatwine_core::solve::elastic::RelaxOutcome::Completed(r) => *r,
        rnatwine_core::solve::elastic::RelaxOutcome::Cancelled { .. } => {
            bail!("the relax into the map was stopped")
        }
    };
    let solve_s = t0.elapsed().as_secs_f64();
    let mut density = model.terms.density.take().expect("attached above");
    let mut g = vec![0.0; 3 * r.pos.len()];
    let map_after = density.energy_gradient(&r.pos, &mut g);
    let map_parts = mm.term.clone().parts(&r.pos);
    let elastic_after = model.energy_gradient_full(&r.pos, false, false).energy;
    let elastic_before = model.energy_gradient_full(run.pos, false, false).energy;
    let report = check(run.case, &r, None, CheckOptions::default());
    let a: Vec<Vec3> = r.pos.rows().collect();
    let b: Vec<Vec3> = run.pos.rows().collect();
    let shape_rmsd_nm = rnatwine_core::linalg::rigid_fit(&a, &b).2;
    let near_edge = mm.term.near_edge(&r.pos);
    Ok(MapStage {
        pos: r.pos,
        elastic_before,
        elastic_after,
        map_after,
        map_parts,
        report,
        solve_s,
        shape_rmsd_nm,
        near_edge,
    })
}

/// The program that wrote a file: `RNAtwine <version>`, and the commit when the build was told
/// it (`RNATWINE_COMMIT` set at build time).
#[must_use]
pub fn program_line() -> String {
    match option_env!("RNATWINE_COMMIT").filter(|c| !c.is_empty()) {
        Some(c) => format!("RNAtwine {} (commit {c})", env!("CARGO_PKG_VERSION")),
        None => format!("RNAtwine {}", env!("CARGO_PKG_VERSION")),
    }
}

/// Which frame the structure fitted is written in (`--map-frame`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MapFrame {
    /// The map's: the placement applied, so the structure opens on the map (the default).
    #[default]
    Map,
    /// The model's own, the frame of the run's other outputs.
    Model,
}

impl MapFrame {
    /// `map` or `model`.
    ///
    /// # Errors
    /// Any other word.
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "map" => Ok(Self::Map),
            "model" => Ok(Self::Model),
            _ => bail!("--map-frame takes map or model, not {s:?}"),
        }
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Map => "map",
            Self::Model => "model",
        }
    }
}

/// The plane `x = this` (nm) a map is mirrored about by reversing its data planes along x with
/// its origin and step kept, as ChimeraX's `volume flip #1 axis x` does: the middle of its grid
/// along x.
#[must_use]
pub fn flip_plane_x_nm(m: &DensityMap) -> f64 {
    let k = m.axes.iter().position(|&a| a == 0).expect("a permutation");
    (m.origin_ang[0] + (m.n[k] - 1) as f64 * m.step_ang[0] / 2.0) / 10.0
}

/// The rigid motion the structure fitted is written under, and the frame it is.
#[derive(Debug, Clone, PartialEq)]
pub struct WriteFrame {
    pub frame: MapFrame,
    /// A model site `x` is written at `a x + b`, nm: a proper rotation always, so the
    /// structure written keeps its hand.
    pub a: Mat3,
    pub b: Vec3,
    /// The frame is the map's mirror image, reversed along x about the plane `x = this`, nm
    /// ([`flip_plane_x_nm`]).
    pub mirror_x_nm: Option<f64>,
    /// The placement: a model site `x` lies at `place.0 x + place.1` in the map as read.
    pub place: (Mat3, Vec3),
}

impl WriteFrame {
    /// The frame `frame` for a model placed in `m` by `placement`. In the map's frame a mirrored
    /// placement (an improper `a`) is written in the mirror image's: `F(a x + b)`, `F` the
    /// reflection about [`flip_plane_x_nm`], which is proper.
    #[must_use]
    pub fn new(placement: &MapPlacement, m: &DensityMap, frame: MapFrame) -> Self {
        let place = (placement.a, placement.b);
        let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        match (frame, placement.mirrored) {
            (MapFrame::Model, _) => {
                Self { frame, a: identity, b: [0.0; 3], mirror_x_nm: None, place }
            }
            (MapFrame::Map, false) => {
                Self { frame, a: placement.a, b: placement.b, mirror_x_nm: None, place }
            }
            (MapFrame::Map, true) => {
                let xc = flip_plane_x_nm(m);
                let (a, b) = (placement.a, placement.b);
                Self {
                    frame,
                    a: [[-a[0][0], -a[0][1], -a[0][2]], a[1], a[2]],
                    b: [2.0 * xc - b[0], b[1], b[2]],
                    mirror_x_nm: Some(xc),
                    place,
                }
            }
        }
    }

    /// A model site, written.
    #[must_use]
    pub fn apply_one(&self, x: Vec3) -> Vec3 {
        let v = mat_vec(&self.a, x);
        [v[0] + self.b[0], v[1] + self.b[1], v[2] + self.b[2]]
    }

    /// `pos`, written.
    #[must_use]
    pub fn apply(&self, pos: &Positions) -> Positions {
        if self.frame == MapFrame::Model {
            return pos.clone();
        }
        let rows: Vec<Vec3> = pos.rows().map(|x| self.apply_one(x)).collect();
        Positions::from_rows(&rows)
    }

    /// A point written, in the map as read (nm): mirrored back from the mirror image's frame,
    /// placed from the model's.
    #[must_use]
    pub fn to_map(&self, p: Vec3) -> Vec3 {
        match (self.frame, self.mirror_x_nm) {
            (MapFrame::Model, _) => {
                let v = mat_vec(&self.place.0, p);
                [v[0] + self.place.1[0], v[1] + self.place.1[1], v[2] + self.place.1[2]]
            }
            (MapFrame::Map, Some(xc)) => [2.0 * xc - p[0], p[1], p[2]],
            (MapFrame::Map, None) => p,
        }
    }

    /// The frame as `MAP FRAME` record lines, each short enough for one PDB record.
    #[must_use]
    pub fn record_lines(&self) -> Vec<String> {
        let f = |t: &str| format!("MAP FRAME: {t}");
        match (self.frame, self.mirror_x_nm) {
            (MapFrame::Map, None) => {
                vec![f("the map's as read; the structure lies in its density")]
            }
            (MapFrame::Map, Some(xc)) => vec![
                f("the map's mirror image: the map reversed along x about the"),
                f(&format!("plane x = {:.3} A, the middle of its grid along x, as", 10.0 * xc)),
                f("ChimeraX makes it with: volume flip #1 axis x"),
                f("(a right-handed model cannot lie in the map as read)"),
            ],
            (MapFrame::Model, _) => {
                let (a, b) = self.place;
                let row = |r: [f64; 3]| r.map(|v| format!("{v:.6}")).join(" ");
                vec![
                    f("the model's own, not placed; in the map as read a site x"),
                    f("lies at A x + b, A by rows and b in A:"),
                    f(&format!("A {} | {} |", row(a[0]), row(a[1]))),
                    f(&format!(
                        "  {} b {}",
                        row(a[2]),
                        b.map(|v| format!("{:.3}", 10.0 * v)).join(" ")
                    )),
                ]
            }
        }
    }

    /// The frame in words, one sentence or two.
    #[must_use]
    pub fn describe(&self) -> String {
        match (self.frame, self.mirror_x_nm) {
            (MapFrame::Map, None) => {
                "the map's as read: the placement applied, so the structure lies in its density"
                    .to_string()
            }
            (MapFrame::Map, Some(xc)) => format!(
                "the map's mirror image's: the map reversed along x about the plane x = {:.3} A, \
                 the middle of its grid along x (ChimeraX: volume flip #1 axis x). A right-handed \
                 model cannot lie in the map as read",
                10.0 * xc
            ),
            (MapFrame::Model, _) => {
                let (a, b) = self.place;
                format!(
                    "the model's own, not placed; a site x lies in the map as read at A x + b, A \
                     rows [{}], [{}], [{}], b [{}] A",
                    a[0].map(|v| format!("{v:.6}")).join(", "),
                    a[1].map(|v| format!("{v:.6}")).join(", "),
                    a[2].map(|v| format!("{v:.6}")).join(", "),
                    b.map(|v| format!("{:.3}", 10.0 * v)).join(", ")
                )
            }
        }
    }
}

/// What a relax into a map is asked to do, beyond the map.
#[derive(Debug, Clone, PartialEq)]
pub struct MapOptions {
    pub weight_scale: f64,
    pub noise: NoiseFrom,
    pub hand: experiment::Hand,
    pub frame: MapFrame,
    /// What set the hand, for the report: `--map-hand` on the command line.
    pub hand_set_by: String,
}

impl Default for MapOptions {
    fn default() -> Self {
        Self {
            weight_scale: 1.0,
            noise: NoiseFrom::Residual,
            hand: experiment::Hand::Auto,
            frame: MapFrame::Map,
            hand_set_by: "--map-hand".to_string(),
        }
    }
}

/// A map made ready for a run: the term, the run's fit to the map at its result, and the
/// report's lines saying how it was made ready.
pub struct Ready {
    pub mm: MapModel,
    pub before: MapFit,
    pub prep_s: f64,
    pub lines: Vec<String>,
}

/// Make `input` ready for a run whose result is `pos` (nm): the map placed, measured and turned
/// into the term ([`prepare_with`]), and the run's fit to it measured. The lines are the
/// report's `relax into map` block up to the relax.
///
/// # Errors
/// As [`prepare`] and [`MapModel::fit`].
pub fn ready(input: &MapInput, pos: &Positions, opts: &MapOptions) -> Result<Ready> {
    let t0 = std::time::Instant::now();
    let mm = prepare_with(input, pos, ENCLOSE_DEFAULT, opts.weight_scale, opts.noise, opts.hand)?;
    let prep_s = t0.elapsed().as_secs_f64();
    let lines = ready_lines(input, &mm, prep_s, opts);
    let before = mm.fit(input, pos, ENCLOSE_DEFAULT)?;
    Ok(Ready { mm, before, prep_s, lines })
}

fn ready_lines(input: &MapInput, mm: &MapModel, prep_s: f64, opts: &MapOptions) -> Vec<String> {
    use experiment::Hand;
    let (st, pl) = (&mm.stats, &mm.placement);
    let hand = match (opts.hand, pl.mirrored) {
        (Hand::Auto, true) => "the map's mirror image, which fits clearly better".to_string(),
        (Hand::Auto, false) => "as read".to_string(),
        (_, true) => format!("the map's mirror image, as {} sets", opts.hand_set_by),
        (_, false) => format!("as read, as {} sets", opts.hand_set_by),
    };
    vec![
        format!(
            "relax into map    {} (resolution {:.2} A, from {})",
            input.path.display(),
            input.resolution_ang,
            input.resolution_from
        ),
        format!(
            "  placement       the fit `compare` makes: {:.2} A mean site distance from the \
             contour {} ({hand}); the best fit in another orientation {:.2} A, of the other hand \
             {:.2} A; prepared in {prep_s:.1} s",
            10.0 * pl.mean_nm,
            experiment::sig(pl.level),
            10.0 * pl.runner_up_nm,
            10.0 * pl.other_hand_nm
        ),
        format!(
            "  noise           solvent median {:.4e}, sd {:.4e} (scaled MAD of {} voxels beyond \
             {:.2} nm of every site; {} zero voxels of a mask left out)",
            st.background, st.noise, st.n_solvent, st.reach_nm, st.n_masked
        ),
        format!(
            "  blur            sigma {:.3} nm: resolution {:.3} nm (d / (pi sqrt 2)) with one \
             nucleotide's spread {:.3} nm",
            st.sigma_nm, st.sigma_res_nm, st.sigma_nt_nm
        ),
        format!(
            "  weight          kT s / (sd^2 d^3) = {:.4e} pN nm per map unit (sd the {}'s, s \
             {:.4e} map units nm^3 a nucleotide, least squares at the start) x {} = {:.4e}",
            st.weight_derived,
            st.noise_from.as_str(),
            st.scale,
            st.weight_scale,
            mm.term.weight()
        ),
        format!(
            "  scale           at the start a site sits {:.1} kT deep in the map term, curvature \
             {:.1} pN/nm (median); crop {} x {} x {} points",
            st.depth_kt, st.curvature_pn_nm, st.crop_n[0], st.crop_n[1], st.crop_n[2]
        ),
        format!(
            "  residual        the model leaves sd {:.4e} of the map within its reach at the start \
             ({} voxels: noise and model error); a weight read from it is {:.3e} of the solvent's",
            st.residual,
            st.n_region,
            (st.noise / st.residual).powi(2)
        ),
    ]
}

/// A relax into a map finished: the stage, the fit after, the half map's fits, the report's
/// lines from the energy on, the frame the structure is written in and what its files record.
pub struct Done {
    pub stage: MapStage,
    pub after: MapFit,
    pub lines: Vec<String>,
    pub frame: WriteFrame,
    pub record: MapRecord,
}

/// The final gradient beside a termination that is not `converged`, as the run's report gives it.
fn grad_stop(t: &str, grad_inf_pn: f64) -> String {
    if t == "converged" || !grad_inf_pn.is_finite() {
        String::new()
    } else {
        format!(
            " at |g|inf {grad_inf_pn:.2e} pN (stop {:.0e})",
            rnatwine_core::solve::lbfgs::GRAD_STOP_PN
        )
    }
}

/// Measure `stage` against the map, and against `check` (a second map in the first's frame,
/// never read by the relax) when given, from the run's result `pos`; the report's lines from the
/// energy on, and the frame and record of the structure fitted.
///
/// # Errors
/// As [`MapModel::fit`] and [`prepare_placed`].
pub fn finish(
    input: &MapInput,
    ready: &Ready,
    stage: MapStage,
    check: Option<&MapInput>,
    pos: &Positions,
    opts: &MapOptions,
) -> Result<Done> {
    let mm = &ready.mm;
    let before = &ready.before;
    let after = mm.fit(input, &stage.pos, ENCLOSE_DEFAULT)?;
    let r = &stage.report;
    let mut lines = vec![
        format!(
            "  energy          elastic {:.6} -> {:.6} pN nm ({:+.2} kT); map term {:.6} pN nm \
             ({:+.2} kT, 0 at the run's result: map part {:+.2} kT, self-overlap {:+.2} kT); \
             total {:.6}",
            stage.elastic_before,
            stage.elastic_after,
            (stage.elastic_after - stage.elastic_before) / KT,
            stage.map_after,
            stage.map_after / KT,
            stage.map_parts.0 / KT,
            stage.map_parts.1 / KT,
            stage.elastic_after + stage.map_after
        ),
        format!(
            "  termination     {}{}{}",
            r.termination_label(),
            r.decrement_fragment(),
            grad_stop(r.termination.as_str(), r.grad_inf_pn)
        ),
        format!("  iterations      {} in {:.2} s", r.n_iter, stage.solve_s),
    ];
    if let Some(s) = &r.solver {
        lines.push(format!("  solver          {s}"));
    }
    lines.push(format!(
        "  hard clashes    {} (< {:.2} nm)",
        r.n_clashes_045,
        rnatwine_core::analysis::report::CLASH_HARD_NM
    ));
    lines.push(format!("  KL formed       {}/{}", r.kl_formed_n(), r.kl_total()));
    lines.push(format!(
        "  handedness      {} of {} stacked step(s) left-handed where the build is right-handed",
        r.steps.new_left().len(),
        r.steps.n_steps
    ));
    lines.push(format!(
        "  map fit         mean site distance from the density {:.2} -> {:.2} A; inside the \
         contour {:.0}% -> {:.0}%; density within 1 nm of the model {:.0}% -> {:.0}%; \
         correlation {:.4} -> {:.4}",
        before.mean_ang,
        after.mean_ang,
        100.0 * before.inside,
        100.0 * after.inside,
        100.0 * before.covered,
        100.0 * after.covered,
        before.correlation,
        after.correlation
    ));
    lines.push(format!(
        "  shape           {:.4} nm RMSD from the run's result after superposition; {} site(s) \
         near the crop's edge",
        stage.shape_rmsd_nm, stage.near_edge
    ));
    if let Some(c) = check {
        let mut cm = prepare_placed(c, pos, mm.placement.clone(), 1.0)?;
        // The other half map in the first's hand when one is set.
        cm.hand = mm.hand;
        let (b, a) = (cm.fit(c, pos, ENCLOSE_DEFAULT)?, cm.fit(c, &stage.pos, ENCLOSE_DEFAULT)?);
        lines.push(format!(
            "  check map       {} (never read by the relax): mean site distance {:.2} -> {:.2} A; \
             inside {:.0}% -> {:.0}%; correlation {:.4} -> {:.4} (in the first map's placement)",
            c.path.display(),
            b.mean_ang,
            a.mean_ang,
            100.0 * b.inside,
            100.0 * a.inside,
            b.correlation,
            a.correlation
        ));
    }
    let frame = WriteFrame::new(&mm.placement, input.map(), opts.frame);
    let written = frame.apply(&stage.pos);
    let in_map: Vec<Vec3> = written.rows().map(|p| frame.to_map(p)).collect();
    let (sites_nm, sites_inside) =
        experiment::distances_at(input.map(), mm.placement.level, &in_map)?;
    let pl = &mm.placement;
    let record = MapRecord {
        program: program_line(),
        map: input.path.clone(),
        resolution_ang: input.resolution_ang,
        resolution_from: input.resolution_from.clone(),
        hand: opts.hand,
        mirrored: pl.mirrored,
        placed_ang: 10.0 * pl.mean_nm,
        other_hand_ang: 10.0 * pl.other_hand_nm,
        frame: frame.clone(),
        weight: mm.term.weight(),
        weight_derived: mm.stats.weight_derived,
        weight_scale: mm.stats.weight_scale,
        noise_from: mm.stats.noise_from,
        level: pl.level,
        enclose: ENCLOSE_DEFAULT,
        fit_ang: (before.mean_ang, after.mean_ang),
        written_sites: (10.0 * sites_nm, sites_inside),
        elastic: (stage.elastic_before, stage.elastic_after),
    };
    Ok(Done { stage, after, lines, frame, record })
}

/// What the files of a structure fitted record of its relax into the map: the PDB's
/// `REMARK 250` records and the `.dat`'s provenance sidecar ([`MapRecord::lines`]).
#[derive(Debug, Clone, PartialEq)]
pub struct MapRecord {
    /// [`program_line`].
    pub program: String,
    pub map: PathBuf,
    pub resolution_ang: f64,
    pub resolution_from: String,
    /// The hand asked for, and whether the map's mirror image was fitted.
    pub hand: experiment::Hand,
    pub mirrored: bool,
    /// The placement's mean site distance from the contour, and the other hand's, A.
    pub placed_ang: f64,
    pub other_hand_ang: f64,
    pub frame: WriteFrame,
    /// The weight used, pN nm per map unit; the derived one, its scale and its noise.
    pub weight: f64,
    pub weight_derived: f64,
    pub weight_scale: f64,
    pub noise_from: NoiseFrom,
    /// The contour, map units, and the multiple of the model's molecular volume it encloses.
    pub level: f64,
    pub enclose: f64,
    /// `compare`'s mean site distance from the contour before and after, A.
    pub fit_ang: (f64, f64),
    /// The structure written, measured where it is written (mirrored back for the mirror
    /// image's frame): mean site distance from the contour, A, and the share inside it.
    pub written_sites: (f64, f64),
    /// The run's own energy at its result and at the structure fitted, pN nm.
    pub elastic: (f64, f64),
}

impl MapRecord {
    /// The record as lines, each starting `MAP`; `c1` adds the C1' atoms of a PDB written, as
    /// measured in the map: their mean distance from the contour (A) and share inside it.
    #[must_use]
    pub fn lines(&self, c1: Option<(f64, f64)>) -> Vec<String> {
        use experiment::Hand;
        let hand = match (self.hand, self.mirrored) {
            (Hand::Auto, true) => format!(
                "the map's mirror image (auto: it fits clearly better, {:.2} A against {:.2} A as \
                 read)",
                self.placed_ang, self.other_hand_ang
            ),
            (Hand::Auto, false) => format!(
                "as read (auto: {:.2} A against {:.2} A for the mirror image)",
                self.placed_ang, self.other_hand_ang
            ),
            (_, true) => format!("the map's mirror image (set; {:.2} A)", self.placed_ang),
            (_, false) => format!("as read (set; {:.2} A)", self.placed_ang),
        };
        let mut fit = format!(
            "MAP FIT: mean site distance from the contour {:.2} -> {:.2} A (compare's fit); as \
             written {:.2} A, {:.0}% inside",
            self.fit_ang.0,
            self.fit_ang.1,
            self.written_sites.0,
            100.0 * self.written_sites.1
        );
        if let Some((d, inside)) = c1 {
            fit.push_str(&format!("; C1' atoms {d:.2} A, {:.0}% inside", 100.0 * inside));
        }
        let name = self
            .map
            .file_name()
            .map_or_else(|| self.map.display().to_string(), |n| n.to_string_lossy().into_owned());
        let mut out = vec![
            format!("MAP RELAX: {}, relax into a cryo-EM map", self.program),
            format!("MAP FILE: {name}"),
        ];
        if let Some(dir) = self.map.parent().filter(|d| !d.as_os_str().is_empty()) {
            out.push(format!("MAP FOLDER: {}", dir.display()));
        }
        out.push(format!(
            "MAP RESOLUTION: {:.2} A, from {}",
            self.resolution_ang, self.resolution_from
        ));
        out.push(format!("MAP HAND: {hand}"));
        out.extend(self.frame.record_lines());
        out.extend([
            format!(
                "MAP WEIGHT: {:.4e} pN nm per map unit ({:.4e} derived from the {} noise, x {})",
                self.weight,
                self.weight_derived,
                self.noise_from.as_str(),
                self.weight_scale
            ),
            format!(
                "MAP CONTOUR: {} (encloses {} x the model's molecular volume)",
                self.level as f32, self.enclose
            ),
            fit,
            format!(
                "MAP ENERGY: elastic {:.6} -> {:.6} pN nm ({:+.2} kT)",
                self.elastic.0,
                self.elastic.1,
                (self.elastic.1 - self.elastic.0) / KT
            ),
        ]);
        out
    }
}

/// What [`write_fitted`] wrote: the report's lines, and the PDB's numbers when one was written.
pub struct Written {
    pub lines: Vec<String>,
    pub pdb: Option<ExportSummary>,
    /// The PDB's C1' atoms in the map: mean distance from the contour, A, and the share inside.
    pub c1: Option<(f64, f64)>,
}

/// Write the structure fitted, `pos` (nm, the model's frame) of `run`'s design, in `record`'s
/// frame: as an oxDNA `.dat` (its `.top` beside, the record added to its provenance sidecar)
/// and as an atomistic PDB or mmCIF stamped with the record. `map` is the map relaxed into, in
/// which the PDB's C1' atoms are measured.
///
/// # Errors
/// When a file cannot be written or read back.
pub fn write_fitted(
    run: RunParts<'_>,
    pos: &Positions,
    map: &DensityMap,
    record: &MapRecord,
    dat: Option<&Path>,
    pdb: Option<&Path>,
) -> Result<Written> {
    let frame = &record.frame;
    let written = frame.apply(pos);
    let mut lines = vec![format!("  frame           {}", frame.describe())];
    if let Some(p) = dat {
        let top = crate::session::write_relaxed_dat_of(RunParts { pos: &written, ..run }, p)?;
        crate::provenance::append_dat_lines(p, &record.lines(None))
            .with_context(|| format!("adding the map's record to {}", p.display()))?;
        lines.push(format!("  fitted .dat     {}", p.display()));
        if let Some(t) = top {
            lines.push(format!("  its topology    {}", t.display()));
        }
    }
    let (mut summary, mut c1) = (None, None);
    if let Some(p) = pdb {
        // The model's frame's structure moved, atom for atom
        // ([`crate::session::export_pdb_moved`]).
        let e = match frame.frame {
            MapFrame::Model => crate::session::export_pdb(run.files, run.case, pos, run.flags, p)?,
            MapFrame::Map => crate::session::export_pdb_moved(
                run.files,
                run.case,
                pos,
                run.flags,
                (frame.a, frame.b),
                p,
            )?,
        };
        // The C1' atoms as written, any translation to fit the PDB's columns taken back.
        let text =
            std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
        let shift = rnatwine_pdb::write::read_shift(&text).unwrap_or([0.0; 3]);
        let st = experiment::Structure::read(p)?;
        let at: Vec<Vec3> = st
            .chains
            .iter()
            .flat_map(|c| c.c1.iter())
            .map(|q| frame.to_map([0, 1, 2].map(|k| q[k] - shift[k] / 10.0)))
            .collect();
        let (d, inside) = experiment::distances_at(map, record.level, &at)?;
        c1 = Some((10.0 * d, inside));
        crate::provenance::stamp_pdb_file_with(
            p,
            &crate::provenance::remark_records(&record.lines(c1)),
        )
        .with_context(|| format!("adding the map's records to {}", p.display()))?;
        lines.push(format!("  fitted PDB      {}", p.display()));
        lines.push(format!("    {}", e.line()));
        lines.push(format!(
            "    in the map: C1' atoms {:.2} A mean distance from the contour {}, {:.0}% inside; \
             the sites {:.2} A, {:.0}%",
            10.0 * d,
            experiment::sig(record.level),
            100.0 * inside,
            record.written_sites.0,
            100.0 * record.written_sites.1
        ));
        if shift != [0.0; 3] {
            lines.push(format!(
                "    translated by {:.3} {:.3} {:.3} A to fit the PDB's columns, so not in the \
                 map's frame: write .cif",
                shift[0], shift[1], shift[2]
            ));
        }
        summary = Some(e);
    }
    Ok(Written { lines, pdb: summary, c1 })
}

#[cfg(test)]
#[path = "tests/maprelax.rs"]
mod tests;
