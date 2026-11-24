//! The relaxed model against experiment: a structure (PDB or mmCIF, deposited or modelled) or a
//! cryo-EM density map (MRC / CCP4).
//!
//! A structure whose chains match the design's strands by sequence is compared nucleotide for
//! nucleotide: the matched C1' sites superposed (Kabsch), the RMSD and each nucleotide's
//! deviation. One that does not match (another variant of the design, say) is compared by
//! shape, as a map is: the model's C1' sites fitted rigidly into the reference's points by ICP
//! from four principal-axis starts (the manuscript's `mkpublished.icp`), and each site's
//! distance to the nearest reference point. A map's points are its voxels above a contour, in
//! its largest connected piece; the contour encloses [`ENCLOSE_DEFAULT`] times the model's
//! molecular volume ([`NT_VOLUME_NM3`] a nucleotide) unless asked otherwise, about the
//! manuscript's mean + 8 sd on EMD-13592. A map's hand is a convention of its reconstruction
//! (EMD-13592's is the mirror of the RNA's), so a shape fit is tried on the mirror image too,
//! and the mirror kept, and said, when it fits clearly better.
//!
//! Another run (a run file, or a run held in memory) is compared by its nucleotide sites: a
//! run of the same design, as many nucleotides with the same sequence, nucleotide for
//! nucleotide, its identical copies under each labelling tried (two runs can number one
//! structure's copies differently) and the lowest RMSD kept and said; a run of another design
//! as a structure is, its strands taken as chains.
//!
//! The model stays where it is: the reference is moved onto it, so the overlay is drawn in the
//! model's frame.
//!
//! Long-form notes: docs/app.md

use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use rnatwine_core::geom::{dist, sub, Positions, Vec3};
use rnatwine_core::linalg::{
    add, mat_vec, matmul, mean, rigid_align, svd_right_tall, transpose, Mat3,
};

/// Volume of one nucleotide, nm^3: 330 g/mol at RNA's partial specific volume, 0.55 cm^3/g.
pub const NT_VOLUME_NM3: f64 = 0.30;

/// The default contour encloses this many times the model's molecular volume: on EMD-13592 the
/// manuscript's mean + 8 sd encloses 2.2 times.
pub const ENCLOSE_DEFAULT: f64 = 2.0;

/// The least share of a chain's aligned nucleotides that must be identical for it to be taken
/// as a strand: a true match is near-identical, while a gapped alignment of a different sequence
/// can reach well over half.
pub const MIN_IDENTITY: f64 = 0.8;

/// And the least share of the shorter of strand and chain those identical nucleotides cover.
pub const MIN_COVER: f64 = 0.25;

/// The largest alignment matrix, cells: two 10,000-nt chains.
pub const ALIGN_MAX_CELLS: usize = 100_000_000;

/// The most reference points a shape fit uses (a map's are thinned evenly to it).
pub const CLOUD_MAX: usize = 300_000;

/// The most points the overlay draws.
pub const OVERLAY_MAX: usize = 40_000;

/// ICP iterations from each start.
pub const ICP_ITERS: usize = 60;

/// A reference point within this of a model site counts as covered by the model, nm.
pub const COVER_NM: f64 = 1.0;

/// The mirror image is kept when its mean distance is below this share of the original's.
pub const MIRROR_MARGIN: f64 = 0.9;

/// Up to this many identical copies, a run of the same design is matched under every labelling
/// of its copies; above, under the cyclic shifts and their reverses.
pub const RELABEL_ALL: usize = 4;

/// A labelling must beat the one before it by this to be kept, A: the identity wins a tie.
const RELABEL_TIE_ANG: f64 = 1e-6;

/// Consecutive C1' sites of a chain closer than this are drawn joined, nm.
const JOIN_NM: f64 = 0.9;

/// One chain of a structure: its nucleotides that have a C1' atom, in file order.
#[derive(Debug, Clone)]
pub struct Chain {
    pub id: String,
    pub bases: Vec<char>,
    /// C1' sites, nm.
    pub c1: Vec<Vec3>,
}

/// A structure, as its nucleotides' C1' sites, chain by chain.
#[derive(Debug, Clone)]
pub struct Structure {
    pub chains: Vec<Chain>,
}

impl Structure {
    /// Read a PDB or mmCIF file.
    ///
    /// # Errors
    /// When the file does not read or holds no nucleotide with a C1' atom.
    pub fn read(path: &Path) -> Result<Self> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let st = rnatwine_pdb::pdbread::read_structure(&text)
            .with_context(|| format!("reading {}", path.display()))?;
        let mut chains: Vec<Chain> = Vec::new();
        for r in &st.residues {
            let Some(c1) = r.atoms.iter().find(|(n, _)| n == "C1'").map(|(_, p)| *p) else {
                continue;
            };
            let p = [c1[0] / 10.0, c1[1] / 10.0, c1[2] / 10.0];
            match chains.last_mut() {
                Some(c) if c.id == r.id.chain => {
                    c.bases.push(r.base);
                    c.c1.push(p);
                }
                _ => {
                    chains.push(Chain { id: r.id.chain.clone(), bases: vec![r.base], c1: vec![p] })
                }
            }
        }
        ensure!(!chains.is_empty(), "{}: no nucleotide with a C1' atom", path.display());
        Ok(Self { chains })
    }

    /// Nucleotides read.
    #[must_use]
    pub fn n_nt(&self) -> usize {
        self.chains.iter().map(|c| c.c1.len()).sum()
    }
}

/// A density map, as read: values on a grid and where each grid point lies.
#[derive(Debug, Clone)]
pub struct DensityMap {
    /// Points along the file's columns, rows and sections.
    pub n: [usize; 3],
    /// The axis (0 x, 1 y, 2 z) each of columns, rows and sections runs along.
    pub axes: [usize; 3],
    /// Grid spacing along x, y and z, A.
    pub step_ang: [f64; 3],
    /// Where index 0 lies along x, y and z, A.
    pub origin_ang: [f64; 3],
    /// Values, columns fastest.
    pub data: Vec<f32>,
    pub mean: f64,
    pub sd: f64,
}

/// A half-precision float's value (MRC mode 12).
fn f16_to_f32(h: u16) -> f32 {
    let sign = if h & 0x8000 != 0 { -1.0 } else { 1.0 };
    let e = i32::from((h >> 10) & 0x1f);
    let f = f32::from(h & 0x3ff);
    match e {
        0 => sign * f * 2f32.powi(-24),
        31 if f == 0.0 => sign * f32::INFINITY,
        31 => f32::NAN,
        _ => sign * (1.0 + f / 1024.0) * 2f32.powi(e - 15),
    }
}

impl DensityMap {
    /// Read an MRC / CCP4 map (modes 0, 1, 2, 6 and 12, little-endian).
    ///
    /// # Errors
    /// When the file does not read or is not a map this reads.
    pub fn read(path: &Path) -> Result<Self> {
        let bytes = std::fs::read(path).with_context(|| format!("reading {}", path.display()))?;
        Self::parse(&bytes).with_context(|| format!("reading {} as a density map", path.display()))
    }

    /// Parse a map's bytes.
    ///
    /// # Errors
    /// When the header is not one this reads, or the data is short.
    pub fn parse(bytes: &[u8]) -> Result<Self> {
        ensure!(bytes.len() >= 1024, "shorter than an MRC header");
        let word = |k: usize| i32::from_le_bytes(bytes[4 * k..4 * k + 4].try_into().expect("4"));
        let float = |k: usize| f32::from_le_bytes(bytes[4 * k..4 * k + 4].try_into().expect("4"));
        // The machine stamp: 0x44 0x41 / 0x44 0x44 little-endian, 0x11 0x11 big-endian.
        ensure!(bytes[212] != 0x11, "a big-endian map, which this does not read");
        let n_i = [word(0), word(1), word(2)];
        ensure!(n_i.iter().all(|&v| v > 0), "grid size {n_i:?}");
        let n = n_i.map(|v| v as usize);
        let mode = word(3);
        let start = [word(4), word(5), word(6)];
        let m = [word(7), word(8), word(9)];
        let cell = [float(10), float(11), float(12)];
        let map_axes = [word(16), word(17), word(18)];
        let axes = if map_axes == [0, 0, 0] {
            [0, 1, 2]
        } else {
            ensure!(
                {
                    let mut s = map_axes;
                    s.sort_unstable();
                    s == [1, 2, 3]
                },
                "axis order {map_axes:?}"
            );
            map_axes.map(|a| (a - 1) as usize)
        };
        let nsymbt = usize::try_from(word(23)).unwrap_or(0);
        let mut step_ang = [1.0; 3];
        for a in 0..3 {
            // Sampling `m` is along x, y and z; a zero falls back to the axis's own count.
            let k = axes.iter().position(|&x| x == a).expect("a permutation");
            let ma = if m[a] > 0 { m[a] as f64 } else { n[k] as f64 };
            step_ang[a] = if cell[a] > 0.0 { f64::from(cell[a]) / ma } else { 1.0 };
        }
        let origin = [float(49), float(50), float(51)];
        let mut origin_ang = [0.0; 3];
        for (k, &a) in axes.iter().enumerate() {
            // As ChimeraX reads it: the header's origin when set, else the start index.
            origin_ang[a] = if origin.iter().any(|&o| o != 0.0) {
                f64::from(origin[a])
            } else {
                f64::from(start[k]) * step_ang[a]
            };
        }
        let count = n[0] * n[1] * n[2];
        let size = match mode {
            0 => 1,
            1 | 6 | 12 => 2,
            2 => 4,
            _ => bail!("data mode {mode}, which this does not read (0, 1, 2, 6 or 12)"),
        };
        let at = 1024 + nsymbt;
        ensure!(bytes.len() >= at + count * size, "data shorter than its {count} values");
        let raw = &bytes[at..at + count * size];
        let data: Vec<f32> = match mode {
            0 => raw.iter().map(|&b| f32::from(b as i8)).collect(),
            1 => raw.as_chunks::<2>().0.iter().map(|c| f32::from(i16::from_le_bytes(*c))).collect(),
            6 => raw.as_chunks::<2>().0.iter().map(|c| f32::from(u16::from_le_bytes(*c))).collect(),
            12 => {
                raw.as_chunks::<2>().0.iter().map(|c| f16_to_f32(u16::from_le_bytes(*c))).collect()
            }
            _ => raw.as_chunks::<4>().0.iter().map(|c| f32::from_le_bytes(*c)).collect(),
        };
        let (s, ss) = data.iter().fold((0.0_f64, 0.0_f64), |(s, ss), &v| {
            let v = f64::from(v);
            (s + v, ss + v * v)
        });
        let mean = s / count as f64;
        let sd = (ss / count as f64 - mean * mean).max(0.0).sqrt();
        Ok(Self { n, axes, step_ang, origin_ang, data, mean, sd })
    }

    /// Grid point `(c, r, s)`'s position, nm.
    #[must_use]
    pub fn position_nm(&self, i: [usize; 3]) -> Vec3 {
        let mut p = [0.0; 3];
        for k in 0..3 {
            let a = self.axes[k];
            p[a] = (self.origin_ang[a] + i[k] as f64 * self.step_ang[a]) / 10.0;
        }
        p
    }

    /// The value at `p` (nm), interpolated between grid points; `None` off the grid.
    #[must_use]
    pub fn value_at_nm(&self, p: Vec3) -> Option<f64> {
        let mut f = [0.0; 3];
        for k in 0..3 {
            let a = self.axes[k];
            f[k] = (10.0 * p[a] - self.origin_ang[a]) / self.step_ang[a];
            if !(0.0..=(self.n[k] - 1) as f64).contains(&f[k]) {
                return None;
            }
        }
        let i0 = f.map(|x| x.floor() as usize);
        let mut v = 0.0;
        for corner in 0..8 {
            let mut w = 1.0;
            let mut idx = [0usize; 3];
            for k in 0..3 {
                let hi = (corner >> k) & 1 == 1;
                let t = f[k] - i0[k] as f64;
                idx[k] = (i0[k] + usize::from(hi)).min(self.n[k] - 1);
                w *= if hi { t } else { 1.0 - t };
            }
            v += w * f64::from(self.data[self.index(idx)]);
        }
        Some(v)
    }

    fn index(&self, i: [usize; 3]) -> usize {
        i[0] + self.n[0] * (i[1] + self.n[1] * i[2])
    }

    /// Volume of one grid cell, nm^3.
    #[must_use]
    pub fn voxel_nm3(&self) -> f64 {
        self.step_ang.iter().product::<f64>() / 1000.0
    }

    /// The contour level whose voxels above it enclose `nm3` (from an even sample of the
    /// values; the map's largest value when `nm3` is below one voxel).
    #[must_use]
    pub fn level_enclosing(&self, nm3: f64) -> f64 {
        let stride = (self.data.len() / 4_000_000).max(1);
        let mut sample: Vec<f32> = self.data.iter().step_by(stride).copied().collect();
        sample.sort_unstable_by(|a, b| b.total_cmp(a));
        let voxels = nm3 / self.voxel_nm3();
        let k = ((voxels / stride as f64) as usize).min(sample.len() - 1);
        f64::from(sample[k])
    }

    /// The voxels above `level` in the largest 6-connected piece: all of them, and those on its
    /// surface (a neighbour at or below the level, or the grid's edge), by grid index.
    #[must_use]
    pub fn largest_piece(&self, level: f64) -> (Vec<usize>, Vec<usize>) {
        let total = self.data.len();
        let above = |i: usize| f64::from(self.data[i]) > level;
        let mut seen = vec![false; total];
        let mut best: Vec<usize> = Vec::new();
        let mut queue: Vec<usize> = Vec::new();
        let [nx, ny, nz] = self.n;
        for s in 0..total {
            if seen[s] || !above(s) {
                continue;
            }
            seen[s] = true;
            queue.clear();
            queue.push(s);
            let mut head = 0;
            while head < queue.len() {
                let i = queue[head];
                head += 1;
                let (x, y, z) = (i % nx, (i / nx) % ny, i / (nx * ny));
                let mut visit = |j: usize| {
                    if !seen[j] && above(j) {
                        seen[j] = true;
                        queue.push(j);
                    }
                };
                if x > 0 {
                    visit(i - 1);
                }
                if x + 1 < nx {
                    visit(i + 1);
                }
                if y > 0 {
                    visit(i - nx);
                }
                if y + 1 < ny {
                    visit(i + nx);
                }
                if z > 0 {
                    visit(i - nx * ny);
                }
                if z + 1 < nz {
                    visit(i + nx * ny);
                }
            }
            if queue.len() > best.len() {
                best = std::mem::take(&mut queue);
            }
        }
        let surface = best
            .iter()
            .copied()
            .filter(|&i| {
                let (x, y, z) = (i % nx, (i / nx) % ny, i / (nx * ny));
                x == 0
                    || y == 0
                    || z == 0
                    || x + 1 == nx
                    || y + 1 == ny
                    || z + 1 == nz
                    || [i - 1, i + 1, i - nx, i + nx, i - nx * ny, i + nx * ny]
                        .iter()
                        .any(|&j| !above(j))
            })
            .collect();
        (best, surface)
    }

    /// Grid index `i`'s position, nm.
    #[must_use]
    pub fn position_of(&self, i: usize) -> Vec3 {
        let [nx, ny, _] = self.n;
        self.position_nm([i % nx, (i / nx) % ny, i / (nx * ny)])
    }
}

/// `v` to three significant figures.
#[must_use]
pub fn sig(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let d = (2 - v.abs().log10().floor() as i32).max(0) as usize;
    format!("{v:.d$}")
}

/// A run as a reference: its nucleotide sites, sequence and strands.
#[derive(Debug, Clone)]
pub struct Run {
    /// What the comparison calls it: `run #2`, or the run file's name.
    pub label: String,
    /// The design it is a run of, as named.
    pub design: String,
    /// Nucleotide sites, nm.
    pub pos: Positions,
    /// `N` where not known.
    pub seq: Vec<char>,
    /// Each strand's nucleotides, 5' to 3'.
    pub strands: Vec<Vec<usize>>,
    /// Copies of one tile it holds, one after another; 1 for a single tile.
    pub copies: usize,
    /// The sequence and strands are the open design's, taken by its name: the run's own design
    /// files were not found ([`Reference::for_design`]).
    pub assumed: bool,
}

impl Run {
    /// Read a run file (`.rtrun`): its relaxed sites, and the sequence and strands of the design
    /// files it names, else of files of the same names beside it; `N` and one strand when
    /// neither is found.
    ///
    /// # Errors
    /// When the run file does not read.
    pub fn read(path: &Path) -> Result<Self> {
        let rf = crate::runfile::RunFile::load(path)?;
        let n = rf.pos.len();
        let beside = path.parent().zip(rf.dat.file_name()).map(|(d, f)| d.join(f));
        let files = crate::session::DesignFiles::discover(&rf.dat)
            .ok()
            .or_else(|| beside.and_then(|p| crate::session::DesignFiles::discover(&p).ok()));
        let (seq, strands, copies) = match &files {
            Some(f) => (design_sequence(f, n), design_strands(f, n), design_copies(f, n)),
            None => (vec!['N'; n], vec![(0..n).collect()], 1),
        };
        let label = path
            .file_name()
            .map_or_else(|| path.display().to_string(), |f| f.to_string_lossy().into_owned());
        Ok(Self { label, design: rf.design, pos: rf.pos, seq, strands, copies, assumed: false })
    }

    /// Its strands as a structure's chains, named by strand number from 1.
    fn as_structure(&self) -> Structure {
        let n = self.pos.len();
        let chains = self
            .strands
            .iter()
            .enumerate()
            .map(|(k, st)| {
                let st: Vec<usize> = st.iter().copied().filter(|&i| i < n).collect();
                Chain {
                    id: (k + 1).to_string(),
                    bases: st.iter().map(|&i| self.seq.get(i).copied().unwrap_or('N')).collect(),
                    c1: st.iter().map(|&i| self.pos.row(i)).collect(),
                }
            })
            .filter(|c| !c.c1.is_empty())
            .collect();
        Structure { chains }
    }

    /// Whether it is a run of the model's design as it stands: as many nucleotides, each the
    /// same base.
    fn same_design(&self, model: &Model) -> bool {
        let base = |s: &[char], i: usize| s.get(i).copied().unwrap_or('N');
        self.pos.len() == model.pos.len()
            && (0..self.pos.len()).all(|i| same(base(&self.seq, i), base(model.seq, i)))
    }
}

/// What a comparison is against.
#[derive(Debug, Clone)]
pub enum Reference {
    Structure(Structure),
    Map(DensityMap),
    Run(Run),
}

impl Reference {
    /// Read a reference: `.rtrun` as a run, `.mrc`, `.map`, `.ccp4` or `.mrcs` as a density
    /// map, anything else as a PDB or mmCIF structure.
    ///
    /// # Errors
    /// When the file does not read.
    pub fn read(path: &Path) -> Result<Self> {
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
        match ext.as_str() {
            "rtrun" => Ok(Self::Run(Run::read(path)?)),
            "mrc" | "map" | "ccp4" | "mrcs" => Ok(Self::Map(DensityMap::read(path)?)),
            _ => Ok(Self::Structure(Structure::read(path)?)),
        }
    }

    /// A run read without a sequence (its design files not found) takes the sequence and
    /// strands of `files`, the open design, when it names that design and holds whole copies
    /// of it. Anything else is returned as it is.
    #[must_use]
    pub fn for_design(self, files: &crate::session::DesignFiles) -> Self {
        match self {
            Self::Run(mut r) if r.seq.iter().all(|&c| wildcard(c)) && r.design == files.name => {
                let n = r.pos.len();
                let tile = tile_sequence(files).len();
                if tile > 0 && n.is_multiple_of(tile) {
                    r.seq = design_sequence(files, n);
                    r.strands = design_strands(files, n);
                    r.copies = n / tile;
                    r.assumed = true;
                }
                Self::Run(r)
            }
            other => other,
        }
    }

    /// What was read, in a line.
    #[must_use]
    pub fn describe(&self) -> String {
        match self {
            Self::Structure(s) => {
                let ids: Vec<&str> = s.chains.iter().map(|c| c.id.as_str()).collect();
                format!(
                    "structure, {} nucleotides in {} chain(s) ({})",
                    s.n_nt(),
                    s.chains.len(),
                    ids.join(", ")
                )
            }
            Self::Map(m) => format!(
                "density map, {} x {} x {} at {:.2} A, mean {}, sd {}",
                m.n[0],
                m.n[1],
                m.n[2],
                m.step_ang[0],
                sig(m.mean),
                sig(m.sd)
            ),
            Self::Run(r) => {
                let unknown = if r.assumed {
                    "; its design files not found, the open design's sequence taken by name"
                } else if r.seq.iter().all(|&c| wildcard(c)) {
                    ", sequence not found"
                } else {
                    ""
                };
                format!(
                    "run of {}, {} nucleotides in {} strand(s){unknown}",
                    r.design,
                    r.pos.len(),
                    r.strands.len()
                )
            }
        }
    }
}

/// How a comparison was made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum How {
    /// A run of the same design: nucleotide i to nucleotide i, within copies matched by
    /// [`Relabel`].
    ByIndex,
    /// Nucleotide for nucleotide, matched by sequence.
    ByResidue,
    /// A structure that does not match by sequence, by shape.
    ByShape,
    /// Into a density map, by shape.
    Map,
}

/// A design strand taken as a reference chain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChainMatch {
    /// The strand, by index in [`Model::strands`].
    pub strand: usize,
    pub strand_len: usize,
    pub chain: String,
    /// Nucleotides aligned, and of them identical.
    pub aligned: usize,
    pub identical: usize,
}

/// How the identical copies of a run of the same design were matched: two runs can hold one
/// structure with its copies numbered differently, so every labelling tried is superposed and
/// the lowest RMSD kept.
#[derive(Debug, Clone, PartialEq)]
pub struct Relabel {
    /// The run's copy each model copy is matched to, from 0.
    pub to: Vec<usize>,
    /// Labellings tried, the copies as numbered among them.
    pub tried: usize,
    /// The RMSD with the copies as numbered, A.
    pub as_numbered_ang: f64,
}

impl Relabel {
    /// Whether the copies are matched as numbered.
    #[must_use]
    pub fn is_identity(&self) -> bool {
        self.to.iter().enumerate().all(|(a, &b)| a == b)
    }
}

/// The labellings of `copies` copies a run of the same design is matched under, the identity
/// first: every permutation up to [`RELABEL_ALL`] copies, else the cyclic shifts and their
/// reverses. Only copies of identical sequence (`base`, by nucleotide) are exchanged.
fn labellings(copies: usize, n: usize, base: impl Fn(usize) -> char) -> Vec<Vec<usize>> {
    // Not whole copies: the run as one block.
    if copies <= 1 || !n.is_multiple_of(copies) {
        return vec![vec![0]];
    }
    let size = n / copies;
    let mut all = if copies <= RELABEL_ALL {
        let mut p = permutations(copies);
        p.sort();
        p
    } else {
        let shifts = (0..copies).map(|s| (0..copies).map(|a| (a + s) % copies).collect());
        let reverses =
            (0..copies).map(|s| (0..copies).map(|a| (s + copies - a) % copies).collect());
        shifts.chain(reverses).collect()
    };
    all.retain(|to: &Vec<usize>| {
        (0..copies).all(|a| (0..size).all(|j| same(base(a * size + j), base(to[a] * size + j))))
    });
    all
}

/// Every ordering of `0..k`.
fn permutations(k: usize) -> Vec<Vec<usize>> {
    if k == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for p in permutations(k - 1) {
        for at in 0..k {
            let mut q = p.clone();
            q.insert(at, k - 1);
            out.push(q);
        }
    }
    out
}

/// The model compared: its positions, sequence and strands.
pub struct Model<'a> {
    /// nm.
    pub pos: &'a Positions,
    pub seq: &'a [char],
    /// Each strand's nucleotides, 5' to 3'.
    pub strands: &'a [Vec<usize>],
}

/// The reference in the model's frame, for drawing over it.
#[derive(Debug, Clone, Default)]
pub struct Overlay {
    /// nm.
    pub points: Vec<[f32; 3]>,
    /// Point `k` is joined to point `k + 1` (a chain's trace); empty for a cloud of points.
    pub joined: Vec<bool>,
}

/// The model against a reference.
#[derive(Debug, Clone)]
pub struct Comparison {
    pub how: How,
    pub n_model: usize,
    /// Model nucleotides compared: matched to themselves (a run of the same design) or by
    /// sequence, or every site fitted by shape.
    pub matched: usize,
    /// Reference nucleotides or points.
    pub n_reference: usize,
    /// The reference is a run: its sites are the model's nucleotide sites, not C1' atoms.
    pub of_run: bool,
    /// RMSD of the compared sites after superposition, A (nucleotide for nucleotide only).
    pub rmsd_ang: Option<f64>,
    /// Mean distance of a compared site from its reference counterpart (by residue) or from
    /// the nearest reference point (by shape), A.
    pub mean_ang: f64,
    /// Share of the model's sites inside the map's contour.
    pub inside: Option<f64>,
    /// Share of the reference matched (by residue) or within [`COVER_NM`] of a model site.
    pub covered: f64,
    /// Each model nucleotide's distance, A; NaN where not compared.
    pub per_nt_ang: Vec<f32>,
    /// The mirror image of the reference fitted, as it fitted clearly better.
    pub mirrored: bool,
    /// A run of the same design in identical copies: the labelling of the copies matched.
    pub relabel: Option<Relabel>,
    pub chains: Vec<ChainMatch>,
    /// The best identity of any strand and chain, identical over aligned (structures).
    pub best_identity: Option<f64>,
    /// The contour, and it in sd above the map's mean (maps).
    pub level: Option<(f64, f64)>,
    pub overlay: Overlay,
}

/// The design's sequence for `n` nucleotides: the `.top`'s, else the `.txt`'s, repeated over
/// an assembly's copies; `N` where there is none.
#[must_use]
pub fn design_sequence(files: &crate::session::DesignFiles, n: usize) -> Vec<char> {
    let tile = tile_sequence(files);
    if tile.is_empty() {
        return vec!['N'; n];
    }
    tile.iter().copied().cycle().take(n).collect()
}

/// Copies of the design's tile in `n` nucleotides: `n` over the tile's length when that divides
/// it, else 1.
#[must_use]
pub fn design_copies(files: &crate::session::DesignFiles, n: usize) -> usize {
    let tile = tile_sequence(files).len();
    if tile > 0 && n.is_multiple_of(tile) {
        n / tile
    } else {
        1
    }
}

/// One copy's sequence: the `.top`'s, else the `.txt`'s; empty where there is none.
fn tile_sequence(files: &crate::session::DesignFiles) -> Vec<char> {
    let tile = files.sequence();
    if !tile.is_empty() {
        return tile;
    }
    std::fs::read_to_string(&files.txt)
        .ok()
        .and_then(|t| rnatwine_core::io::pyfurnace_pk::sequence_from_text(&t))
        .map(|s| s.chars().collect())
        .unwrap_or_default()
}

/// The design's strands over `n` nucleotides: the `.top`'s strand lengths, repeated over an
/// assembly's copies; one strand when there is no `.top` or `n` is not whole copies.
#[must_use]
pub fn design_strands(files: &crate::session::DesignFiles, n: usize) -> Vec<Vec<usize>> {
    let lengths: Vec<usize> = files
        .top
        .as_ref()
        .map(|t| {
            rnatwine_core::io::top::read_strand_sequences_iupac(t).iter().map(String::len).collect()
        })
        .unwrap_or_default();
    let mut tile = Vec::new();
    let mut at = 0;
    for l in lengths {
        tile.push((at..at + l).collect::<Vec<usize>>());
        at += l;
    }
    copies_of(&tile, n)
}

/// A tile's strands over `n` nucleotides of whole copies of it.
#[must_use]
pub fn copies_of(tile: &[Vec<usize>], n: usize) -> Vec<Vec<usize>> {
    let size: usize = tile.iter().map(Vec::len).sum();
    if size == 0 || !n.is_multiple_of(size) {
        return vec![(0..n).collect()];
    }
    (0..n / size)
        .flat_map(|c| tile.iter().map(move |s| s.iter().map(|&i| i + c * size).collect()))
        .collect()
}

fn same(a: char, b: char) -> bool {
    let n = |c: char| match c.to_ascii_uppercase() {
        'T' => 'U',
        c => c,
    };
    n(a) == n(b)
}

fn wildcard(c: char) -> bool {
    !matches!(c.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'U' | 'T')
}

/// Semi-global alignment of `a` against `b` (gaps at either end free): the aligned pairs, in
/// order, and how many are identical.
///
/// # Errors
/// When the matrix would exceed [`ALIGN_MAX_CELLS`].
pub fn align(a: &[char], b: &[char]) -> Result<(Vec<(usize, usize)>, usize)> {
    const MATCH: i32 = 2;
    const WILD: i32 = 1;
    const MISMATCH: i32 = -1;
    const GAP: i32 = -2;
    let (n, m) = (a.len(), b.len());
    ensure!(
        (n + 1) * (m + 1) <= ALIGN_MAX_CELLS,
        "{n} against {m} nucleotides is too long to align"
    );
    let w = m + 1;
    let mut tb = vec![0u8; (n + 1) * w];
    let mut prev = vec![0i32; w];
    let mut cur = vec![0i32; w];
    let mut last_col = vec![0i32; n + 1];
    for i in 1..=n {
        cur[0] = 0;
        for j in 1..=m {
            let s = if same(a[i - 1], b[j - 1]) {
                MATCH
            } else if wildcard(a[i - 1]) || wildcard(b[j - 1]) {
                WILD
            } else {
                MISMATCH
            };
            let (d, u, l) = (prev[j - 1] + s, prev[j] + GAP, cur[j - 1] + GAP);
            let (v, t) = if d >= u && d >= l {
                (d, 0)
            } else if u >= l {
                (u, 1)
            } else {
                (l, 2)
            };
            cur[j] = v;
            tb[i * w + j] = t;
        }
        last_col[i] = cur[m];
        std::mem::swap(&mut prev, &mut cur);
    }
    // `prev` is the last row. The best end: anywhere on the last row or column.
    let (mut i, mut j) = (n, m);
    let mut best = i32::MIN;
    for (jj, &v) in prev.iter().enumerate() {
        if v > best {
            (best, i, j) = (v, n, jj);
        }
    }
    for (ii, &v) in last_col.iter().enumerate() {
        if v > best {
            (best, i, j) = (v, ii, m);
        }
    }
    let mut pairs = Vec::new();
    while i > 0 && j > 0 {
        match tb[i * w + j] {
            0 => {
                pairs.push((i - 1, j - 1));
                i -= 1;
                j -= 1;
            }
            1 => i -= 1,
            _ => j -= 1,
        }
    }
    pairs.reverse();
    let identical = pairs.iter().filter(|&&(x, y)| same(a[x], b[y])).count();
    Ok((pairs, identical))
}

/// Model nucleotides and the reference sites they match, by sequence: each strand against each
/// chain, taken best first where at least [`MIN_IDENTITY`] of the aligned nucleotides not yet
/// taken are identical and they cover at least [`MIN_COVER`] of the shorter of the two. Also
/// the best identity of any pair (identical over aligned).
///
/// # Errors
/// When an alignment is too large.
#[allow(clippy::type_complexity)]
pub fn correspond(
    model: &Model,
    s: &Structure,
) -> Result<(Vec<usize>, Vec<Vec3>, Vec<ChainMatch>, f64)> {
    let mut cand = Vec::new();
    for (k, st) in model.strands.iter().enumerate() {
        let a: Vec<char> = st.iter().map(|&i| model.seq.get(i).copied().unwrap_or('N')).collect();
        for (c, ch) in s.chains.iter().enumerate() {
            let (pairs, identical) = align(&a, &ch.bases)?;
            cand.push((identical, k, c, pairs));
        }
    }
    cand.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
    let best_identity =
        cand.iter().map(|c| c.0 as f64 / c.3.len().max(1) as f64).fold(0.0, f64::max);
    let mut strand_used = vec![false; model.strands.len()];
    let mut taken: Vec<Vec<bool>> = s.chains.iter().map(|c| vec![false; c.c1.len()]).collect();
    let (mut idx, mut pts, mut chains) = (Vec::new(), Vec::new(), Vec::new());
    for (_, k, c, pairs) in cand {
        if strand_used[k] {
            continue;
        }
        let st = &model.strands[k];
        let ch = &s.chains[c];
        let free: Vec<(usize, usize)> = pairs.into_iter().filter(|&(_, j)| !taken[c][j]).collect();
        let identical = free
            .iter()
            .filter(|&&(i, j)| same(model.seq.get(st[i]).copied().unwrap_or('N'), ch.bases[j]))
            .count();
        let shorter = st.len().min(ch.c1.len()) as f64;
        if (identical as f64) < MIN_IDENTITY * free.len() as f64
            || (identical as f64) < MIN_COVER * shorter
        {
            continue;
        }
        strand_used[k] = true;
        for &(i, j) in &free {
            taken[c][j] = true;
            idx.push(st[i]);
            pts.push(ch.c1[j]);
        }
        chains.push(ChainMatch {
            strand: k,
            strand_len: st.len(),
            chain: ch.id.clone(),
            aligned: free.len(),
            identical,
        });
    }
    chains.sort_by_key(|m| m.strand);
    Ok((idx, pts, chains, best_identity))
}

/// A k-d tree over points, for nearest-neighbour queries.
struct Kd {
    pts: Vec<Vec3>,
    axis: Vec<u8>,
}

impl Kd {
    fn new(mut pts: Vec<Vec3>) -> Self {
        let mut axis = vec![0u8; pts.len()];
        Self::build(&mut pts, &mut axis);
        Self { pts, axis }
    }

    fn build(pts: &mut [Vec3], axis: &mut [u8]) {
        let n = pts.len();
        if n <= 1 {
            return;
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in pts.iter() {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let a = (0..3).max_by(|&x, &y| (hi[x] - lo[x]).total_cmp(&(hi[y] - lo[y]))).unwrap_or(0);
        let mid = n / 2;
        pts.select_nth_unstable_by(mid, |x, y| x[a].total_cmp(&y[a]));
        axis[mid] = a as u8;
        let (l, r) = pts.split_at_mut(mid);
        let (al, ar) = axis.split_at_mut(mid);
        Self::build(l, al);
        Self::build(&mut r[1..], &mut ar[1..]);
    }

    /// The nearest point to `q` and its squared distance.
    fn nearest(&self, q: Vec3) -> (Vec3, f64) {
        let mut best = ([0.0; 3], f64::INFINITY);
        self.search(0, self.pts.len(), q, &mut best);
        best
    }

    fn search(&self, lo: usize, hi: usize, q: Vec3, best: &mut (Vec3, f64)) {
        if lo >= hi {
            return;
        }
        let mid = lo + (hi - lo) / 2;
        let p = self.pts[mid];
        let d = sub(q, p);
        let d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        if d2 < best.1 {
            *best = (p, d2);
        }
        if hi - lo == 1 {
            return;
        }
        let a = self.axis[mid] as usize;
        let diff = q[a] - p[a];
        let (first, second) =
            if diff < 0.0 { ((lo, mid), (mid + 1, hi)) } else { ((mid + 1, hi), (lo, mid)) };
        self.search(first.0, first.1, q, best);
        if diff * diff < best.1 {
            self.search(second.0, second.1, q, best);
        }
    }
}

/// Principal axes of `pts` about `c`, as the rows of a proper rotation.
fn axes_of(pts: &[Vec3], c: Vec3) -> Mat3 {
    let centred: Vec<Vec3> = pts.iter().map(|&p| sub(p, c)).collect();
    let (mut v, _) = svd_right_tall(&centred);
    if rnatwine_core::linalg::det(&v) < 0.0 {
        v[2] = [-v[2][0], -v[2][1], -v[2][2]];
    }
    v
}

/// Rigid fit of `sites` into the points of `kd` (centroid `cc`, axes `uc`): the rotation and
/// translation taking a site `x` to `r x + t`, and the mean site-to-point distance, nm. The best
/// of the four starts that lay the sites' principal axes along the points'; and the mean distance
/// of the best fit the other starts ended in another orientation (a different registration).
fn icp_starts(sites: &[Vec3], kd: &Kd, cc: Vec3, uc: &Mat3) -> (Mat3, Vec3, f64, f64) {
    let cx = mean(sites);
    let ux = axes_of(sites, cx);
    let mut best: Option<(Mat3, Vec3, f64)> = None;
    let mut all = Vec::with_capacity(4);
    for f in [[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]] {
        let fd = [[f[0], 0.0, 0.0], [0.0, f[1], 0.0], [0.0, 0.0, f[2]]];
        let mut r = matmul(&transpose(uc), &matmul(&fd, &ux));
        let mut t = sub(cc, mat_vec(&r, cx));
        let mut last = f64::INFINITY;
        for _ in 0..ICP_ITERS {
            let near: Vec<(Vec3, f64)> =
                sites.iter().map(|&x| kd.nearest(add(mat_vec(&r, x), t))).collect();
            let now = near.iter().map(|n| n.1.sqrt()).sum::<f64>() / sites.len() as f64;
            let targets: Vec<Vec3> = near.iter().map(|n| n.0).collect();
            (r, t) = rigid_align(sites, &targets);
            if (last - now).abs() < 1e-7 {
                break;
            }
            last = now;
        }
        let d = sites.iter().map(|&x| kd.nearest(add(mat_vec(&r, x), t)).1.sqrt()).sum::<f64>()
            / sites.len() as f64;
        all.push((r, d));
        if best.as_ref().is_none_or(|b| d < b.2) {
            best = Some((r, t, d));
        }
    }
    let (r, t, d) = best.expect("four starts");
    // The runner-up: the best fit of a start that ended in another orientation (more than a
    // tenth of a radian from the best's), so one fit reached twice is not counted.
    let turned = |q: &Mat3| {
        let tr: f64 = (0..3).map(|i| (0..3).map(|k| r[i][k] * q[i][k]).sum::<f64>()).sum();
        ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos() > 0.1
    };
    let runner_up =
        all.iter().filter(|(q, _)| turned(q)).map(|(_, d)| *d).fold(f64::INFINITY, f64::min);
    (r, t, d, runner_up)
}

/// `pts` thinned evenly to at most `max`.
fn thinned(pts: &[Vec3], max: usize) -> Vec<Vec3> {
    let stride = pts.len().div_ceil(max.max(1)).max(1);
    pts.iter().step_by(stride).copied().collect()
}

fn mirror_x(pts: &[Vec3], cx: f64) -> Vec<Vec3> {
    pts.iter().map(|p| [2.0 * cx - p[0], p[1], p[2]]).collect()
}

/// The result of a shape fit: the sites fitted, the reference's points (as fitted, mirrored
/// or not) and the transform.
struct Shape {
    r: Mat3,
    t: Vec3,
    mirrored: bool,
    cx: f64,
    per_nt_nm: Vec<f64>,
    covered: f64,
    /// Mean distance of the best fit in another orientation, of the hand kept, and of the best
    /// fit of the other hand (infinite when it was not tried), nm.
    runner_up_nm: f64,
    other_hand_nm: f64,
}

/// Which hand of a reference a shape fit takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Hand {
    /// The mirror image when it fits clearly better ([`MIRROR_MARGIN`]), else as read.
    #[default]
    Auto,
    /// As read.
    AsRead,
    /// The mirror image.
    Mirror,
}

impl Hand {
    /// `auto`, `as-read` or `mirror`.
    ///
    /// # Errors
    /// Any other word.
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "auto" => Ok(Self::Auto),
            "as-read" => Ok(Self::AsRead),
            "mirror" => Ok(Self::Mirror),
            _ => bail!("a hand is auto, as-read or mirror, not {s:?}"),
        }
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::AsRead => "as-read",
            Self::Mirror => "mirror",
        }
    }
}

/// Fit `sites` into `cloud` by shape, the mirror image too when `try_mirror`.
fn fit_shape(sites: &[Vec3], cloud: &[Vec3], try_mirror: bool) -> Shape {
    fit_shape_hand(sites, cloud, if try_mirror { Hand::Auto } else { Hand::AsRead })
}

/// Fit `sites` into `cloud` by shape in the hand `hand` takes.
fn fit_shape_hand(sites: &[Vec3], cloud: &[Vec3], hand: Hand) -> Shape {
    let cloud = thinned(cloud, CLOUD_MAX);
    let cc = mean(&cloud);
    let one = |pts: Vec<Vec3>| {
        let c = mean(&pts);
        let u = axes_of(&pts, c);
        let kd = Kd::new(pts);
        let (r, t, d, up) = icp_starts(sites, &kd, c, &u);
        (kd, r, t, d, up)
    };
    let (kd, r, t, d, up) = one(cloud.clone());
    let (kd, r, t, mirrored, runner_up_nm, other_hand_nm) = match hand {
        Hand::Auto => {
            let (kdm, rm, tm, dm, upm) = one(mirror_x(&cloud, cc[0]));
            if dm < MIRROR_MARGIN * d {
                (kdm, rm, tm, true, upm, d)
            } else {
                (kd, r, t, false, up, dm)
            }
        }
        Hand::AsRead => (kd, r, t, false, up, f64::INFINITY),
        Hand::Mirror => {
            let (kdm, rm, tm, _, upm) = one(mirror_x(&cloud, cc[0]));
            (kdm, rm, tm, true, upm, d)
        }
    };
    let fitted: Vec<Vec3> = sites.iter().map(|&x| add(mat_vec(&r, x), t)).collect();
    let per_nt_nm: Vec<f64> = fitted.iter().map(|&p| kd.nearest(p).1.sqrt()).collect();
    let model_kd = Kd::new(fitted);
    let covered = kd.pts.iter().filter(|&&p| model_kd.nearest(p).1 <= COVER_NM * COVER_NM).count()
        as f64
        / kd.pts.len().max(1) as f64;
    Shape { r, t, mirrored, cx: cc[0], per_nt_nm, covered, runner_up_nm, other_hand_nm }
}

impl Shape {
    /// A reference point, as read, in the model's frame.
    fn to_model(&self, p: Vec3) -> Vec3 {
        let p = if self.mirrored { [2.0 * self.cx - p[0], p[1], p[2]] } else { p };
        mat_vec(&transpose(&self.r), sub(p, self.t))
    }

    /// A model site in the reference's frame, as read.
    fn to_reference(&self, x: Vec3) -> Vec3 {
        let p = add(mat_vec(&self.r, x), self.t);
        if self.mirrored {
            [2.0 * self.cx - p[0], p[1], p[2]]
        } else {
            p
        }
    }
}

fn f32s(p: Vec3) -> [f32; 3] {
    [p[0] as f32, p[1] as f32, p[2] as f32]
}

/// A structure's trace in the model's frame: every site moved by `place`, joined along each
/// chain where consecutive sites are closer than `join_nm`.
fn trace(s: &Structure, join_nm: f64, place: impl Fn(Vec3) -> Vec3) -> Overlay {
    let mut o = Overlay::default();
    for ch in &s.chains {
        for (k, &p) in ch.c1.iter().enumerate() {
            o.points.push(f32s(place(p)));
            o.joined.push(ch.c1.get(k + 1).is_some_and(|&q| dist(p, q) < join_nm));
        }
    }
    o
}

/// A superposition: the transform taking a reference site onto the model, each model
/// nucleotide's deviation (A, NaN where not compared), the RMSD and the mean deviation, A.
struct Fit {
    r: Mat3,
    t: Vec3,
    per: Vec<f32>,
    rmsd: f64,
    mean: f64,
}

/// Reference sites `pts` superposed on the model's nucleotides `idx`, one for one.
fn superpose(sites: &[Vec3], idx: &[usize], pts: &[Vec3]) -> Fit {
    let model_pts: Vec<Vec3> = idx.iter().map(|&i| sites[i]).collect();
    let (r, t) = rigid_align(pts, &model_pts);
    let mut per = vec![f32::NAN; sites.len()];
    let (mut ss, mut sum) = (0.0, 0.0);
    for (k, &i) in idx.iter().enumerate() {
        let d = 10.0 * dist(add(mat_vec(&r, pts[k]), t), sites[i]);
        per[i] = d as f32;
        ss += d * d;
        sum += d;
    }
    let m = idx.len() as f64;
    Fit { r, t, per, rmsd: (ss / m).sqrt(), mean: sum / m }
}

/// The model against a structure's chains, or a run's strands taken as chains (`of_run`):
/// matched by sequence and superposed, else fitted by shape.
fn against_chains(
    s: &Structure,
    model: &Model,
    sites: &[Vec3],
    of_run: bool,
) -> Result<Comparison> {
    let n = sites.len();
    // A run's strands are covalent chains: consecutive sites are always joined.
    let join = if of_run { f64::INFINITY } else { JOIN_NM };
    let (idx, pts, chains, best_identity) = correspond(model, s)?;
    if idx.len() >= 4 {
        let Fit { r, t, per, rmsd, mean: mean_ang } = superpose(sites, &idx, &pts);
        return Ok(Comparison {
            how: How::ByResidue,
            n_model: n,
            matched: idx.len(),
            n_reference: s.n_nt(),
            of_run,
            rmsd_ang: Some(rmsd),
            mean_ang,
            inside: None,
            covered: idx.len() as f64 / s.n_nt().max(1) as f64,
            per_nt_ang: per,
            mirrored: false,
            relabel: None,
            chains,
            best_identity: Some(best_identity),
            level: None,
            overlay: trace(s, join, |p| add(mat_vec(&r, p), t)),
        });
    }
    // No chain matches by sequence: by shape, without the mirror (a model's hand is the RNA's).
    let cloud: Vec<Vec3> = s.chains.iter().flat_map(|c| c.c1.iter().copied()).collect();
    ensure!(cloud.len() >= 4, "the reference has {} sites", cloud.len());
    let fit = fit_shape(sites, &cloud, false);
    let per: Vec<f32> = fit.per_nt_nm.iter().map(|d| (10.0 * d) as f32).collect();
    Ok(Comparison {
        how: How::ByShape,
        n_model: n,
        matched: n,
        n_reference: cloud.len(),
        of_run,
        rmsd_ang: None,
        mean_ang: 10.0 * fit.per_nt_nm.iter().sum::<f64>() / n as f64,
        inside: None,
        covered: fit.covered,
        per_nt_ang: per,
        mirrored: false,
        relabel: None,
        chains: Vec::new(),
        best_identity: Some(best_identity),
        level: None,
        overlay: trace(s, join, |p| fit.to_model(p)),
    })
}

/// Compare `model` with `reference`; a map's contour encloses `enclose` times the model's
/// molecular volume.
///
/// # Errors
/// When an alignment is too large, or a map holds nothing above its contour.
pub fn compare(reference: &Reference, model: &Model, enclose: f64) -> Result<Comparison> {
    compare_hand(reference, model, enclose, Hand::Auto)
}

/// [`compare`] with a map fitted in the hand `hand` takes (a structure's or run's comparison
/// does not read it).
///
/// # Errors
/// As [`compare`].
pub fn compare_hand(
    reference: &Reference,
    model: &Model,
    enclose: f64,
    hand: Hand,
) -> Result<Comparison> {
    let n = model.pos.len();
    ensure!(n >= 4, "the model has {n} nucleotides");
    let sites: Vec<Vec3> = model.pos.rows().collect();
    match reference {
        Reference::Structure(s) => against_chains(s, model, &sites, false),
        Reference::Run(run) => {
            let s = run.as_structure();
            ensure!(s.n_nt() >= 4, "the run has {} nucleotides", s.n_nt());
            if !run.same_design(model) {
                return against_chains(&s, model, &sites, true);
            }
            let idx: Vec<usize> = (0..n).collect();
            let all: Vec<Vec3> = run.pos.rows().collect();
            let base = |i: usize| model.seq.get(i).copied().unwrap_or('N');
            let tries = labellings(run.copies, n, base);
            let size = n / tries[0].len();
            let mut best: Option<(usize, Fit)> = None;
            let mut as_numbered = f64::NAN;
            for (k, to) in tries.iter().enumerate() {
                // Model nucleotide j of copy a meets nucleotide j of the run's copy `to[a]`.
                let pts: Vec<Vec3> = (0..n).map(|i| all[to[i / size] * size + i % size]).collect();
                let fit = superpose(&sites, &idx, &pts);
                if k == 0 {
                    as_numbered = fit.rmsd;
                }
                if best.as_ref().is_none_or(|b| fit.rmsd < b.1.rmsd - RELABEL_TIE_ANG) {
                    best = Some((k, fit));
                }
            }
            let (k, Fit { r, t, per, rmsd, mean: mean_ang }) =
                best.expect("the identity is always tried");
            let relabel = (tries.len() > 1).then(|| Relabel {
                to: tries[k].clone(),
                tried: tries.len(),
                as_numbered_ang: as_numbered,
            });
            Ok(Comparison {
                how: How::ByIndex,
                n_model: n,
                matched: n,
                n_reference: n,
                of_run: true,
                rmsd_ang: Some(rmsd),
                mean_ang,
                inside: None,
                covered: 1.0,
                per_nt_ang: per,
                mirrored: false,
                relabel,
                chains: Vec::new(),
                best_identity: Some(1.0),
                level: None,
                overlay: trace(&s, f64::INFINITY, |p| add(mat_vec(&r, p), t)),
            })
        }
        Reference::Map(m) => Ok(map_comparison(m, &sites, fit_map_hand(m, &sites, enclose, hand)?)),
    }
}

/// A map's comparison from its fit: each site's distance from the piece fitted into, the share
/// inside the contour, and the piece's surface in the model's frame.
fn map_comparison(m: &DensityMap, sites: &[Vec3], f: MapFit) -> Comparison {
    let MapFit { level, piece, surface, fit } = f;
    let n = sites.len();
    let inside = sites
        .iter()
        .filter(|&&x| m.value_at_nm(fit.to_reference(x)).is_some_and(|v| v > level))
        .count() as f64
        / n as f64;
    let overlay = Overlay {
        points: thinned_idx(&surface, OVERLAY_MAX)
            .map(|i| f32s(fit.to_model(m.position_of(i))))
            .collect(),
        joined: Vec::new(),
    };
    let per: Vec<f32> = fit.per_nt_nm.iter().map(|d| (10.0 * d) as f32).collect();
    Comparison {
        how: How::Map,
        n_model: n,
        matched: n,
        n_reference: piece.len(),
        of_run: false,
        rmsd_ang: None,
        mean_ang: 10.0 * fit.per_nt_nm.iter().sum::<f64>() / n as f64,
        inside: Some(inside),
        covered: fit.covered,
        per_nt_ang: per,
        mirrored: fit.mirrored,
        relabel: None,
        chains: Vec::new(),
        best_identity: None,
        level: Some((level, (level - m.mean) / m.sd.max(f64::MIN_POSITIVE))),
        overlay,
    }
}

/// [`compare`] of `model` with the map `m` in a placement given rather than fitted: the
/// placement a relax into the map kept, so the model is measured where the relax put it. The
/// contour encloses `enclose` times the model's molecular volume, as [`compare`]'s does.
///
/// # Errors
/// When the model has fewer than four nucleotides or the map holds nothing above the contour.
pub fn compare_placed(
    m: &DensityMap,
    model: &Model,
    enclose: f64,
    placement: &MapPlacement,
) -> Result<Comparison> {
    let n = model.pos.len();
    ensure!(n >= 4, "the model has {n} nucleotides");
    let sites: Vec<Vec3> = model.pos.rows().collect();
    let level = m.level_enclosing(enclose * NT_VOLUME_NM3 * n as f64);
    let (piece, surface) = m.largest_piece(level);
    ensure!(piece.len() >= 4, "nothing above the contour {}", sig(level));
    let cloud: Vec<Vec3> = thinned_idx(&piece, CLOUD_MAX).map(|i| m.position_of(i)).collect();
    let fit = shape_at(&sites, &cloud, placement);
    Ok(map_comparison(m, &sites, MapFit { level, piece, surface, fit }))
}

/// The shape fit [`place_in_map_hand`] would have made to give `placement`: a mirrored
/// placement `a x + b` is the mirror about `x = 0` of the proper `r x + t`.
fn shape_at(sites: &[Vec3], cloud: &[Vec3], placement: &MapPlacement) -> Shape {
    let (a, b) = (placement.a, placement.b);
    let (r, t, pts) = if placement.mirrored {
        ([[-a[0][0], -a[0][1], -a[0][2]], a[1], a[2]], [-b[0], b[1], b[2]], mirror_x(cloud, 0.0))
    } else {
        (a, b, cloud.to_vec())
    };
    let kd = Kd::new(pts);
    let fitted: Vec<Vec3> = sites.iter().map(|&x| add(mat_vec(&r, x), t)).collect();
    let per_nt_nm: Vec<f64> = fitted.iter().map(|&p| kd.nearest(p).1.sqrt()).collect();
    let model_kd = Kd::new(fitted);
    let covered = kd.pts.iter().filter(|&&p| model_kd.nearest(p).1 <= COVER_NM * COVER_NM).count()
        as f64
        / kd.pts.len().max(1) as f64;
    Shape {
        r,
        t,
        mirrored: placement.mirrored,
        cx: 0.0,
        per_nt_nm,
        covered,
        runner_up_nm: f64::NAN,
        other_hand_nm: f64::NAN,
    }
}

/// Points already in the map's frame (nm) against the map at contour `level`, measured as
/// [`compare`] measures a fit: the mean distance from the nearest voxel of the largest
/// 6-connected piece above the contour (its voxels thinned evenly to [`CLOUD_MAX`]), nm, and the
/// share of the points where the map, interpolated, is above the contour.
///
/// # Errors
/// When there are no points or the map holds nothing above the contour.
pub fn distances_at(m: &DensityMap, level: f64, pts: &[Vec3]) -> Result<(f64, f64)> {
    ensure!(!pts.is_empty(), "no points to measure");
    let (piece, _) = m.largest_piece(level);
    ensure!(piece.len() >= 4, "nothing above the contour {}", sig(level));
    let kd = Kd::new(thinned_idx(&piece, CLOUD_MAX).map(|i| m.position_of(i)).collect());
    let mean = pts.iter().map(|&p| kd.nearest(p).1.sqrt()).sum::<f64>() / pts.len() as f64;
    let inside = pts.iter().filter(|&&p| m.value_at_nm(p).is_some_and(|v| v > level)).count()
        as f64
        / pts.len() as f64;
    Ok((mean, inside))
}

/// A shape fit into a map: the contour, its largest piece and that piece's surface (grid
/// indices), and the fit.
struct MapFit {
    level: f64,
    piece: Vec<usize>,
    surface: Vec<usize>,
    fit: Shape,
}

/// `sites` fitted rigidly into `m`'s largest piece above the contour that encloses `enclose`
/// times their molecular volume, in the hand `hand` takes (`Auto`: the map's mirror image tried
/// too, kept when clearly better): the fit [`compare`] makes.
fn fit_map_hand(m: &DensityMap, sites: &[Vec3], enclose: f64, hand: Hand) -> Result<MapFit> {
    let level = m.level_enclosing(enclose * NT_VOLUME_NM3 * sites.len() as f64);
    let (piece, surface) = m.largest_piece(level);
    ensure!(piece.len() >= 4, "nothing above the contour {}", sig(level));
    let cloud: Vec<Vec3> = thinned_idx(&piece, CLOUD_MAX).map(|i| m.position_of(i)).collect();
    let fit = fit_shape_hand(sites, &cloud, hand);
    Ok(MapFit { level, piece, surface, fit })
}

/// A model's rigid placement in a map, as [`compare`] fits it.
#[derive(Debug, Clone, PartialEq)]
pub struct MapPlacement {
    /// A model site `x` lies at `a x + b` in the map, nm: a proper rotation, or an improper
    /// one when the map's mirror image fitted (`mirrored`).
    pub a: Mat3,
    pub b: Vec3,
    /// The map's hand is the mirror of the model's ([`MIRROR_MARGIN`]).
    pub mirrored: bool,
    /// The contour fitted into, map units.
    pub level: f64,
    /// Mean distance of a site from the nearest voxel of the piece fitted into, nm.
    pub mean_nm: f64,
    /// The same for the best fit in another orientation (of the four principal-axis starts),
    /// and for the other hand's best fit, nm: near `mean_nm`, the placement is ambiguous (a
    /// near-symmetric model), and a fit of the wrong registration pulls nucleotides into
    /// density that is not theirs.
    pub runner_up_nm: f64,
    pub other_hand_nm: f64,
}

/// Place `sites` (nm) in `m` by the fit [`compare`] makes: ICP into the largest piece above the
/// contour enclosing `enclose` times their molecular volume, from four principal-axis starts,
/// the mirror image kept when it fits clearly better.
///
/// # Errors
/// When the map holds nothing above the contour.
pub fn place_in_map(m: &DensityMap, sites: &[Vec3], enclose: f64) -> Result<MapPlacement> {
    place_in_map_hand(m, sites, enclose, Hand::Auto)
}

/// [`place_in_map`] in the hand `hand` takes: a map's hand is the map's, so models compared
/// in one map are placed in one hand (the hand its deposited model sits in, say), not each in
/// the hand it happens to fit better.
///
/// # Errors
/// As [`place_in_map`].
pub fn place_in_map_hand(
    m: &DensityMap,
    sites: &[Vec3],
    enclose: f64,
    hand: Hand,
) -> Result<MapPlacement> {
    ensure!(sites.len() >= 4, "the model has {} nucleotides", sites.len());
    let MapFit { level, fit, .. } = fit_map_hand(m, sites, enclose, hand)?;
    // `Shape::to_reference`: the mirror of `r x + t` about `x = cx`, or `r x + t`.
    let (a, b) = if fit.mirrored {
        let r = fit.r;
        (
            [[-r[0][0], -r[0][1], -r[0][2]], r[1], r[2]],
            [2.0 * fit.cx - fit.t[0], fit.t[1], fit.t[2]],
        )
    } else {
        (fit.r, fit.t)
    };
    let mean_nm = fit.per_nt_nm.iter().sum::<f64>() / sites.len() as f64;
    // An as-read fit does not try the mirror image; its distance is still worth reporting.
    let other_hand_nm = if hand == Hand::AsRead {
        let other = fit_map_hand(m, sites, enclose, Hand::Mirror)?.fit;
        other.per_nt_nm.iter().sum::<f64>() / sites.len() as f64
    } else {
        fit.other_hand_nm
    };
    Ok(MapPlacement {
        a,
        b,
        mirrored: fit.mirrored,
        level,
        mean_nm,
        runner_up_nm: fit.runner_up_nm,
        other_hand_nm,
    })
}

/// Indices `idx` thinned evenly to at most `max`.
fn thinned_idx(idx: &[usize], max: usize) -> impl Iterator<Item = usize> + '_ {
    let stride = idx.len().div_ceil(max.max(1)).max(1);
    idx.iter().step_by(stride).copied()
}

impl Comparison {
    /// The comparison in a few lines, for the panel's copy and the command line.
    #[must_use]
    pub fn lines(&self) -> Vec<String> {
        let pct = |x: f64| format!("{:.0}%", 100.0 * x);
        let mut out = Vec::new();
        // A run's sites are the model's own nucleotide sites; a structure's are its C1' atoms.
        let (rmsd, chain, theirs) = if self.of_run {
            ("RMSD", "the run's strand", "the run's")
        } else {
            ("C1' RMSD", "chain", "the reference's")
        };
        match self.how {
            How::ByIndex => {
                out.push(format!(
                    "RMSD {:.2} A over all {} nucleotide sites, the same design nucleotide for \
                     nucleotide (mean deviation {:.2} A)",
                    self.rmsd_ang.unwrap_or(f64::NAN),
                    self.matched,
                    self.mean_ang
                ));
                let worst = self.per_nt_ang.iter().copied().filter(|d| d.is_finite());
                out.push(format!("largest deviation {:.2} A", worst.fold(0.0, f32::max)));
                // Copies numbered from 1, as the app numbers them.
                match &self.relabel {
                    Some(c) if c.is_identity() => out.push(format!(
                        "copies matched as numbered, the best of {} labellings",
                        c.tried
                    )),
                    Some(c) => {
                        let pairs: Vec<String> =
                            c.to.iter()
                                .enumerate()
                                .map(|(a, b)| format!("{}->{}", a + 1, b + 1))
                                .collect();
                        out.push(format!(
                            "copies matched {} (model -> run), the best of {} labellings; as \
                             numbered RMSD {:.2} A",
                            pairs.join(", "),
                            c.tried,
                            c.as_numbered_ang
                        ));
                    }
                    None => {}
                }
            }
            How::ByResidue => {
                let sites = if self.of_run { "nucleotide sites" } else { "nucleotides" };
                out.push(format!(
                    "{rmsd} {:.2} A over {} of the model's {} {sites} (mean deviation {:.2} A)",
                    self.rmsd_ang.unwrap_or(f64::NAN),
                    self.matched,
                    self.n_model,
                    self.mean_ang
                ));
                for c in &self.chains {
                    out.push(format!(
                        "strand {} ({} nt) as {chain} {}: {} aligned, {} identical",
                        c.strand + 1,
                        c.strand_len,
                        c.chain,
                        c.aligned,
                        c.identical
                    ));
                }
                out.push(format!(
                    "{} of {theirs} {} nucleotides matched",
                    pct(self.covered),
                    self.n_reference
                ));
            }
            How::ByShape => {
                let (what, site, near) = if self.of_run {
                    ("no strand of the run", "nucleotide site", "the nearest site of the run")
                } else {
                    ("no chain", "C1'", "the nearest reference C1'")
                };
                out.push(format!(
                    "{what} matches the design's sequence (best {} identical over its alignment): \
                     fitted by shape",
                    pct(self.best_identity.unwrap_or(0.0))
                ));
                out.push(format!(
                    "mean distance of a model {site} from {near} {:.2} A",
                    self.mean_ang
                ));
                out.push(format!(
                    "{} of {theirs} {} nucleotides lie within {:.0} A of the model",
                    pct(self.covered),
                    self.n_reference,
                    10.0 * COVER_NM
                ));
            }
            How::Map => {
                if let Some((level, k)) = self.level {
                    out.push(format!("contour {} (mean + {k:.1} sd)", sig(level)));
                }
                out.push(format!(
                    "mean distance of a model C1' from the density {:.2} A; {} of them inside the contour",
                    self.mean_ang,
                    pct(self.inside.unwrap_or(0.0))
                ));
                out.push(format!(
                    "{} of the density lies within {:.0} A of the model",
                    pct(self.covered),
                    10.0 * COVER_NM
                ));
                if self.mirrored {
                    out.push(
                        "the map's mirror image fits clearly better and is the one fitted"
                            .to_string(),
                    );
                }
            }
        }
        out
    }

    /// The farthest distance the colours resolve: the 95th percentile of those compared, at
    /// least 1 A.
    #[must_use]
    pub fn colour_cap_ang(&self) -> f32 {
        let mut d: Vec<f32> = self.per_nt_ang.iter().copied().filter(|x| x.is_finite()).collect();
        if d.is_empty() {
            return 1.0;
        }
        d.sort_by(f32::total_cmp);
        d[((d.len() - 1) as f32 * 0.95).round() as usize].max(1.0)
    }
}

#[cfg(test)]
#[path = "tests/experiment.rs"]
mod tests;
