//! Builds an all-atom A-form duplex from the RNAbuild residue library and fits its bend,
//! twist and groove phase against a target PDB fragment.
//!
//! Distinct from [`crate::model::helixfit`], which fits a coarse-grained duplex.
//!
//! [`RNA_LIB_PDB`] is embedded once here; other code should re-export [`load_rnalib`] rather
//! than embedding a second copy.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::geom::{dot, sub, Positions, Vec3};
use crate::linalg::{mat_vec, transpose, Mat3};

/// The RNAbuild residue library, embedded at compile time.
pub const RNA_LIB_PDB: &str = include_str!("../../assets/RNA_lib.pdb");

/// 5' padding length, trimmed away after bending so the arc-end taper isn't kept.
///
/// Must change together with [`PAD_5P_SEQ`], or fitted parameters silently change.
pub const PAD_5P_NT: usize = 4;

/// The padding sequence. See [`PAD_5P_NT`].
pub const PAD_5P_SEQ: &str = "GCGC";

/// One A-form base-pair step's translation.
///
/// Applied as translate, then Rz, Ry, Rz in ROW-VECTOR order; reordering breaks bond lengths.
pub const NT_STEP: Vec3 = [-5.0503, -0.6335, 2.2714];

/// The Euler triple of one A-form base-pair step. See [`NT_STEP`].
pub const NT_ANGLES: Vec3 = [-1.0515, 0.4692, 1.3795];

/// The translation that turns the stack over to start the complementary strand.
pub const FLIP_STEP: Vec3 = [-2.2260, -2.0800, 10.4200];

/// The Euler triple of the strand flip. See [`FLIP_STEP`].
pub const FLIP_ANGLES: Vec3 = [2.0051, 2.9528, 1.1652];

/// Per-bp bend range for natural RNA helices, degrees.
///
/// A reference scale, not a target: engineered origami can exceed it, so don't use as a hard bound.
pub const BEND_OBSERVED_DEG_PER_BP: (f64, f64) = (1.50, 7.87);

/// The 10th and 90th percentiles of [`BEND_OBSERVED_DEG_PER_BP`]'s sample.
pub const BEND_OBSERVED_P10_P90: (f64, f64) = (1.64, 6.66);

/// Observed twist range as a delta from the ideal step twist, degrees per bp.
///
/// Twist and bend aren't interchangeable: a bend-only fit absorbs twist as a growing residual.
pub const TWIST_OBSERVED_DPB: (f64, f64) = (-1.85, 1.70);

/// The 10th and 90th percentiles of [`TWIST_OBSERVED_DPB`]'s sample.
pub const TWIST_OBSERVED_P10_P90: (f64, f64) = (-1.42, 1.38);

/// Observed helical repeat range, base pairs per turn. Median 10.83.
pub const BP_PER_TURN_OBSERVED: (f64, f64) = (10.46, 11.67);

/// Watson-Crick complement, RNA. `T` maps to `A`, as Python's table does.
#[must_use]
pub fn rna_comp(base: char) -> Option<char> {
    match base {
        'A' => Some('U'),
        'U' | 'T' => Some('A'),
        'G' => Some('C'),
        'C' => Some('G'),
        _ => None,
    }
}

/// One library atom: its PDB name and its coordinates in Angstrom.
#[derive(Debug, Clone, PartialEq)]
pub struct LibAtom {
    /// Atom name, with any `*` normalised to `'`.
    pub name: String,
    /// Coordinates, Angstrom.
    pub xyz: Vec3,
}

/// Residue templates keyed by base letter.
///
/// Atom lists keep file order: [`build_duplex`] matches by name, so reordering changes output rows.
pub type RnaLib = BTreeMap<char, Vec<LibAtom>>;

/// Parse the embedded residue library.
///
/// Normalises every atom name (e.g. `C1*` -> `C1'`); returns [`Error::Format`] on a malformed record.
pub fn parse_rnalib(text: &str) -> Result<RnaLib> {
    let mut lib: RnaLib = BTreeMap::new();
    for (ln, line) in text.lines().enumerate() {
        if !(line.starts_with("ATOM") || line.starts_with("HETATM")) {
            continue;
        }
        let b: Vec<char> = line.chars().collect();
        if b.len() < 54 {
            return Err(Error::format(
                "RNA_lib.pdb",
                format!("line {}: {} columns, need >= 54 for x/y/z", ln + 1, b.len()),
            ));
        }
        let slice = |a: usize, z: usize| -> String { b[a..z].iter().collect() };
        let name = slice(12, 16).trim().replace('*', "'");
        let base = slice(17, 20).trim().to_string();
        let mut xyz = [0.0f64; 3];
        for (k, (a, z)) in [(30, 38), (38, 46), (46, 54)].into_iter().enumerate() {
            xyz[k] = slice(a, z).trim().parse::<f64>().map_err(|_| {
                Error::format(
                    "RNA_lib.pdb",
                    format!("line {}: coordinate {k} is not a float: {:?}", ln + 1, slice(a, z)),
                )
            })?;
        }
        // Keys on the raw residue-name field; the shipped library uses single
        // letters.
        let key = base.chars().next().ok_or_else(|| {
            Error::format("RNA_lib.pdb", format!("line {}: empty residue name", ln + 1))
        })?;
        lib.entry(key).or_default().push(LibAtom { name, xyz });
    }
    Ok(lib)
}

/// The embedded library, parsed. Hoist out of hot loops; [`fit_fragment`] does.
///
/// Propagates [`parse_rnalib`]; cannot fail for the shipped asset (asserted by a test).
pub fn load_rnalib() -> Result<RnaLib> {
    parse_rnalib(RNA_LIB_PDB)
}

// ROW-VECTOR convention: rotations apply as `p @ M`, not `M @ p`; treating them as column-vector rotations breaks backbone bond lengths.

fn rz(p: Vec3, t: f64) -> Vec3 {
    let (c, s) = (t.cos(), t.sin());
    [p[0] * c + p[1] * s, -p[0] * s + p[1] * c, p[2]]
}

fn ry(p: Vec3, t: f64) -> Vec3 {
    let (c, s) = (t.cos(), t.sin());
    [p[0] * c - p[2] * s, p[1], p[0] * s + p[2] * c]
}

/// One screw: translate by `step`, then Rz, Ry, Rz by `ang`. Row-vector order.
fn screw(p: Vec3, step: Vec3, ang: Vec3) -> Vec3 {
    let q = [p[0] + step[0], p[1] + step[1], p[2] + step[2]];
    rz(ry(rz(q, ang[0]), ang[1]), ang[2])
}

/// An all-atom duplex: coordinates plus the per-atom labels that index them.
#[derive(Debug, Clone, PartialEq)]
pub struct Duplex {
    /// Atom coordinates, Angstrom.
    pub xyz: Vec<Vec3>,
    /// Atom names, parallel to `xyz`.
    pub names: Vec<String>,
    /// `'A'` or `'B'`, parallel to `xyz`.
    pub strand: Vec<char>,
    /// Residue number, **1-based within its own strand**, parallel to `xyz`.
    pub resnum: Vec<usize>,
}

impl Duplex {
    /// Atom count.
    #[must_use]
    pub fn len(&self) -> usize {
        self.xyz.len()
    }

    /// True when there are no atoms.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.xyz.is_empty()
    }
}

/// Ideal A-form duplex for `seq`, via the exact Perl RNAbuild procedure.
///
/// O3'-P bonds must read 1.60 A and cross-strand C1'-C1' 10.6 A; a transposed rotation gives 2.37 A / 10-26 A.
pub fn build_duplex(seq: &str) -> Result<Duplex> {
    let lib = load_rnalib()?;
    build_duplex_with(seq, &lib)
}

/// [`build_duplex`] against a caller-held library, so a loop parses it once.
///
/// Errors as in [`build_duplex`].
pub fn build_duplex_with(seq: &str, lib: &RnaLib) -> Result<Duplex> {
    let chars: Vec<char> = seq.chars().collect();
    let mut d =
        Duplex { xyz: Vec::new(), names: Vec::new(), strand: Vec::new(), resnum: Vec::new() };
    for (i, &nt) in chars.iter().enumerate() {
        let res = lib.get(&nt).ok_or_else(|| {
            Error::Inconsistent(format!("base {nt:?} is not in the residue library"))
        })?;
        for a in res {
            d.xyz.push(a.xyz);
            d.names.push(a.name.clone());
            d.strand.push('A');
            d.resnum.push(i + 1);
        }
        if i + 1 < chars.len() {
            for p in &mut d.xyz {
                *p = screw(*p, NT_STEP, NT_ANGLES);
            }
        }
    }
    for p in &mut d.xyz {
        *p = screw(*p, FLIP_STEP, FLIP_ANGLES);
    }
    for i in 0..chars.len() {
        let src = chars[chars.len() - i - 1];
        let b = rna_comp(src).ok_or_else(|| {
            Error::Inconsistent(format!("base {src:?} has no Watson-Crick complement"))
        })?;
        let res = lib.get(&b).ok_or_else(|| {
            Error::Inconsistent(format!("complement {b:?} is not in the residue library"))
        })?;
        for a in res {
            d.xyz.push(a.xyz);
            d.names.push(a.name.clone());
            d.strand.push('B');
            d.resnum.push(i + 1);
        }
        // Screws after every residue, including the last; the final screw only rigidly repositions the duplex.
        for p in &mut d.xyz {
            *p = screw(*p, NT_STEP, NT_ANGLES);
        }
    }
    Ok(d)
}

/// Superpose `p` onto `q`. Returns `(R, t, rmsd)` with `q ~ p @ R.T + t`.
///
/// Duplicates [`crate::analysis::report::kabsch_align`], which returns moved coordinates instead.
#[must_use]
pub fn kabsch(p: &[Vec3], q: &[Vec3]) -> (Mat3, Vec3, f64) {
    let pc = crate::linalg::mean(p);
    let qc = crate::linalg::mean(q);
    let pcen: Vec<Vec3> = p.iter().map(|&v| sub(v, pc)).collect();
    let qcen: Vec<Vec3> = q.iter().map(|&v| sub(v, qc)).collect();
    let r = crate::analysis::report::kabsch_rotation_pub(&pcen, &qcen);
    let t = sub(qc, mat_vec(&r, pc));
    let mut ss = 0.0;
    for (a, b) in p.iter().zip(q.iter()) {
        let m = mat_vec(&r, *a);
        let d = [m[0] + t[0] - b[0], m[1] + t[1] - b[1], m[2] + t[2] - b[2]];
        ss += dot(d, d);
    }
    (r, t, (ss / p.len() as f64).sqrt())
}

/// The exact screw axis of the builder's one base-pair step (32.7012 deg, 2.8105 A, 11.0088 bp/turn).
///
/// Twisting about this axis, not an SVD-fitted one, avoids introducing a spurious bend.
#[must_use]
pub fn screw_axis() -> (Vec3, Vec3, f64, f64) {
    // M, the row-vector rotation: row k is the image of basis vector k.
    let m: Mat3 = [
        rz(ry(rz([1.0, 0.0, 0.0], NT_ANGLES[0]), NT_ANGLES[1]), NT_ANGLES[2]),
        rz(ry(rz([0.0, 1.0, 0.0], NT_ANGLES[0]), NT_ANGLES[1]), NT_ANGLES[2]),
        rz(ry(rz([0.0, 0.0, 1.0], NT_ANGLES[0]), NT_ANGLES[1]), NT_ANGLES[2]),
    ];
    let t = rz(ry(rz(NT_STEP, NT_ANGLES[0]), NT_ANGLES[1]), NT_ANGLES[2]);

    // Rotation axis of M. The sign is arbitrary from an eigensolver; fix it so
    // the rise is POSITIVE.
    let mut ax = crate::linalg::rotation_axis(&m).unwrap_or([0.0, 0.0, 1.0]);
    if dot(t, ax) < 0.0 {
        ax = [-ax[0], -ax[1], -ax[2]];
    }
    let rise = dot(t, ax);

    // Minimum-norm solve: `A` is rank 2 with null space `ax`; solve in the plane orthogonal to `ax`.
    let a: Mat3 = transpose(&[
        [m[0][0] - 1.0, m[0][1], m[0][2]],
        [m[1][0], m[1][1] - 1.0, m[1][2]],
        [m[2][0], m[2][1], m[2][2] - 1.0],
    ]);
    let b = [rise * ax[0] - t[0], rise * ax[1] - t[1], rise * ax[2] - t[2]];
    let p0 = min_norm_solve(&a, b, ax);

    let tr = m[0][0] + m[1][1] + m[2][2];
    let ang = ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees();
    (ax, p0, ang, rise.abs())
}

/// Solve `A p = b` for the component of `p` orthogonal to the null direction `n`.
///
/// `A` is rank 2 with null space `span(n)`; solved in n's orthogonal complement (a well-conditioned 2x2).
fn min_norm_solve(a: &Mat3, b: Vec3, n: Vec3) -> Vec3 {
    let seed = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let e1 = crate::linalg::normalized(
        {
            let d = dot(seed, n);
            [seed[0] - d * n[0], seed[1] - d * n[1], seed[2] - d * n[2]]
        },
        1e-12,
    )
    .unwrap_or([1.0, 0.0, 0.0]);
    let e2 =
        crate::linalg::normalized(crate::linalg::cross(n, e1), 1e-12).unwrap_or([0.0, 1.0, 0.0]);
    let ae1 = mat_vec(a, e1);
    let ae2 = mat_vec(a, e2);
    // Normal equations on the 2x2: [ae1 ae2]^T [ae1 ae2] x = [ae1 ae2]^T b. The
    // restricted map is an isomorphism, so this is exact rather than a fit.
    let (g11, g12, g22) = (dot(ae1, ae1), dot(ae1, ae2), dot(ae2, ae2));
    let (r1, r2) = (dot(ae1, b), dot(ae2, b));
    let d = g11 * g22 - g12 * g12;
    if d.abs() < 1e-300 {
        return [0.0; 3];
    }
    let x1 = (r1 * g22 - r2 * g12) / d;
    let x2 = (g11 * r2 - g12 * r1) / d;
    [x1 * e1[0] + x2 * e2[0], x1 * e1[1] + x2 * e2[1], x1 * e1[2] + x2 * e2[2]]
}

/// Twist of the builder's step, degrees, computed from the transforms.
/// 32.7012 deg, i.e. 11.0088 bp/turn.
#[must_use]
pub fn step_twist_deg() -> f64 {
    screw_axis().2
}

/// Rise of the builder's step, Angstrom, computed from the transforms. 2.8105 A.
#[must_use]
pub fn step_rise_ang() -> f64 {
    screw_axis().3
}

/// Over- or under-twist a built duplex by `delta_deg_per_bp`, holding the centre fixed.
///
/// Strand A residue `i` pairs with strand B residue `n_bp + 1 - i`; both are rotated together.
#[must_use]
pub fn apply_twist(
    xyz: &[Vec3],
    strand: &[char],
    resnum: &[usize],
    n_bp: usize,
    delta_deg_per_bp: f64,
) -> Vec<Vec3> {
    if delta_deg_per_bp == 0.0 {
        return xyz.to_vec();
    }
    let (ax, ax_pt, _, _) = screw_axis();
    let mut y = xyz.to_vec();
    for i in 1..=n_bp {
        let th = (delta_deg_per_bp * (i as f64 - (n_bp as f64 + 1.0) / 2.0)).to_radians();
        // Rodrigues: R = I + sin(th) K + (1 - cos(th)) K^2.
        let (s, c) = (th.sin(), 1.0 - th.cos());
        let k: Mat3 = [[0.0, -ax[2], ax[1]], [ax[2], 0.0, -ax[0]], [-ax[1], ax[0], 0.0]];
        let kk = crate::linalg::matmul(&k, &k);
        let mut r: Mat3 = [[0.0; 3]; 3];
        for a in 0..3 {
            for b in 0..3 {
                r[a][b] = f64::from(u8::from(a == b)) + s * k[a][b] + c * kk[a][b];
            }
        }
        for j in 0..xyz.len() {
            let sel = (strand[j] == 'A' && resnum[j] == i)
                || (strand[j] == 'B' && resnum[j] + i == n_bp + 1);
            if !sel {
                continue;
            }
            // Rotate the offset from the axis point: `R @ v`.
            let v = sub(xyz[j], ax_pt);
            let w = mat_vec(&r, v);
            y[j] = [w[0] + ax_pt[0], w[1] + ax_pt[1], w[2] + ax_pt[2]];
        }
    }
    y
}

/// The duplex's principal axis, oriented along strand A's 5'->3' direction.
///
/// SVD gives an axis with implementation-dependent sign; this fixes it so bend results are reproducible.
#[must_use]
pub fn oriented_bend_axis(xyz: &[Vec3], strand: &[char], resnum: &[usize]) -> Option<Vec3> {
    let c = crate::linalg::mean(xyz);
    let centred: Vec<Vec3> = xyz.iter().map(|&v| sub(v, c)).collect();
    let (vt, _) = crate::linalg::svd_right_centred(&centred);
    let ax = crate::linalg::normalized(vt[0], 1e-12)?;
    // Centroid of strand A's first residue, and of its last.
    let (lo, hi) = (0..xyz.len())
        .filter(|&i| strand[i] == 'A')
        .fold((usize::MAX, 0usize), |(lo, hi), i| (lo.min(resnum[i]), hi.max(resnum[i])));
    if lo == usize::MAX || hi <= lo {
        return None;
    }
    let centroid = |r: usize| -> Option<Vec3> {
        let rows: Vec<Vec3> = (0..xyz.len())
            .filter(|&i| strand[i] == 'A' && resnum[i] == r)
            .map(|i| xyz[i])
            .collect();
        (!rows.is_empty()).then(|| crate::linalg::mean(&rows))
    };
    let run = sub(centroid(hi)?, centroid(lo)?);
    Some(if dot(ax, run) < 0.0 { [-ax[0], -ax[1], -ax[2]] } else { ax })
}

/// The padded sequence [`build_bent`] builds before trimming.
///
/// `PAD_5P_SEQ[:PAD_5P_NT]` right-padded with `G` to [`PAD_5P_NT`], then the sequence.
#[must_use]
pub fn pad(seq: &str) -> String {
    let mut p: String = PAD_5P_SEQ.chars().take(PAD_5P_NT).collect();
    while p.chars().count() < PAD_5P_NT {
        p.push('G');
    }
    p + seq
}

/// Duplex for `seq`, bent, with 5' padding built then trimmed; bend total is scaled by
/// padded/original length so the kept region receives the intended bend.
///
/// Strand A is renumbered to start at 1; strand B keeps `1..=len(seq)`.
pub fn build_bent(
    seq: &str,
    bend_deg: f64,
    min_frac: f64,
    phase0_deg: f64,
    minor_phase_deg: f64,
    twist_dpb: f64,
) -> Result<Duplex> {
    let lib = load_rnalib()?;
    build_bent_with(seq, bend_deg, min_frac, phase0_deg, minor_phase_deg, twist_dpb, &lib)
}

/// [`build_bent`] against a caller-held library.
///
/// Errors as in [`build_bent`].
pub fn build_bent_with(
    seq: &str,
    bend_deg: f64,
    min_frac: f64,
    phase0_deg: f64,
    minor_phase_deg: f64,
    twist_dpb: f64,
    lib: &RnaLib,
) -> Result<Duplex> {
    let ps = pad(seq);
    let n_pad = ps.chars().count();
    let n_seq = seq.chars().count();
    let d = build_duplex_with(&ps, lib)?;
    let mut xyz = d.xyz.clone();
    if twist_dpb != 0.0 {
        xyz = apply_twist(&xyz, &d.strand, &d.resnum, n_pad, twist_dpb);
    }
    let scale = n_pad as f64 / n_seq as f64;
    if bend_deg != 0.0 {
        let p = Positions::from_rows(&xyz);
        // The axis is oriented explicitly, not left to the SVD's arbitrary sign;
        // see `oriented_bend_axis`.
        let ax = oriented_bend_axis(&xyz, &d.strand, &d.resnum);
        let bent = crate::model::bending::apply_bend(
            &p,
            bend_deg * scale,
            min_frac,
            phase0_deg,
            minor_phase_deg,
            ax,
            crate::model::bending::RISE_ANG,
        )?;
        xyz = bent.rows().collect();
    }
    // Keep the middle of A and the first `len(seq)` of B, then renumber A to 1..N.
    let mut out =
        Duplex { xyz: Vec::new(), names: Vec::new(), strand: Vec::new(), resnum: Vec::new() };
    for i in 0..d.len() {
        let (s, r) = (d.strand[i], d.resnum[i]);
        let keep = (s == 'A' && r >= PAD_5P_NT + 1 && r <= PAD_5P_NT + n_seq)
            || (s == 'B' && r >= 1 && r <= n_seq);
        if !keep {
            continue;
        }
        out.xyz.push(xyz[i]);
        out.names.push(d.names[i].clone());
        out.strand.push(s);
        out.resnum.push(if s == 'A' { r - PAD_5P_NT } else { r });
    }
    Ok(out)
}

/// The five shape parameters [`fit_fragment`] searches over.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitParams {
    /// Total bend across the fragment, degrees.
    pub bend_deg: f64,
    /// Bend-compliance anisotropy: 1 is isotropic, smaller concentrates the bend
    /// on one helical face.
    pub min_frac: f64,
    /// Which face bends, degrees about the axis.
    pub phase0_deg: f64,
    /// Minor-groove phase of the compliance weighting, degrees.
    pub minor_phase_deg: f64,
    /// Twist delta from A-form, degrees per base pair.
    pub twist_dpb: f64,
}

/// A parameter of [`FitParams`], for [`FitOptions::fix`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FitParam {
    /// `bend_deg` — Python index 0.
    Bend,
    /// `min_frac` — Python index 1.
    MinFrac,
    /// `phase0_deg` — Python index 2.
    Phase0,
    /// `minor_phase_deg` — Python index 3.
    MinorPhase,
    /// `twist_dpb` — Python index 4.
    Twist,
}

/// The coarse grid and the refine settings.
#[derive(Debug, Clone, PartialEq)]
pub struct FitOptions {
    /// Bend values, degrees.
    pub bend_grid: Vec<f64>,
    /// `min_frac` values.
    pub frac_grid: Vec<f64>,
    /// `phase0` values, degrees.
    pub phase_grid: Vec<f64>,
    /// `minor_phase` values, degrees.
    pub minor_grid: Vec<f64>,
    /// Twist values, deg/bp.
    pub twist_grid: Vec<f64>,
    /// Minimum shared atoms for a fit to be attempted.
    pub min_atoms: usize,
    /// Run the coordinate-descent refine after the grid.
    pub refine: bool,
    /// Parameters held at their grid value.
    ///
    /// Without this the refine walks every parameter; pinning a grid value alone does not fix it.
    pub fix: Vec<FitParam>,
}

impl Default for FitOptions {
    fn default() -> Self {
        Self {
            bend_grid: arange(0.0, 121.0, 5.0),
            frac_grid: arange(0.20, 0.81, 0.10),
            phase_grid: arange(0.0, 331.0, 30.0),
            minor_grid: arange(0.0, 331.0, 30.0),
            twist_grid: vec![0.0],
            min_atoms: 20,
            refine: true,
            fix: Vec::new(),
        }
    }
}

/// `numpy.arange(start, stop, step)` — half-open, floating-point count.
#[must_use]
pub fn arange(start: f64, stop: f64, step: f64) -> Vec<f64> {
    if step == 0.0 {
        return Vec::new();
    }
    let n = ((stop - start) / step).ceil().max(0.0) as usize;
    (0..n).map(|k| start + k as f64 * step).collect()
}

/// The result of a [`fit_fragment`] call.
#[derive(Debug, Clone, PartialEq)]
pub struct FitResult {
    /// Best-fit parameters.
    pub params: FitParams,
    /// Pooled RMSD over the matched atoms, Angstrom.
    pub rmsd: f64,
    /// How many atoms were matched by `strand:resnum:name`.
    pub n_atoms: usize,
    /// `360 / (STEP_TWIST_DEG + twist_dpb)`.
    pub bp_per_turn: f64,
    /// The fitted duplex, in the builder's own frame (the rigid superposition
    /// onto the target is *not* applied — Python returns `xyz` the same way).
    pub duplex: Duplex,
}

/// Coarse grid then coordinate-descent refine.
///
/// `target` maps `(chain, resnum) -> {atom_name: xyz}`; `strand_map` renames target keys onto the built duplex's `('A'|'B', 1..N)`.
pub fn fit_fragment(
    target: &[((char, usize), Vec<(String, Vec3)>)],
    seq: &str,
    strand_map: Option<&dyn Fn(char, usize) -> (char, usize)>,
    opts: &FitOptions,
) -> Result<FitResult> {
    let lib = load_rnalib()?;
    // Target atoms, keyed as the built duplex keys them.
    let mut tkeys: Vec<String> = Vec::new();
    let mut tq: Vec<Vec3> = Vec::new();
    for ((ch, r), atoms) in target {
        let (s, i) = strand_map.map_or((*ch, *r), |f| f(*ch, *r));
        for (an, v) in atoms {
            tkeys.push(format!("{s}:{i}:{}", an.replace('*', "'")));
            tq.push(*v);
        }
    }

    let ps = pad(seq);
    let n_pad = ps.chars().count();
    let n_seq = seq.chars().count();
    let d0 = build_duplex_with(&ps, &lib)?;
    let scale = n_pad as f64 / n_seq as f64;

    // The kept region, and the key -> global-index map over it.
    let mut kept_idx: Vec<usize> = Vec::new();
    let mut km: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for i in 0..d0.len() {
        let (s, r) = (d0.strand[i], d0.resnum[i]);
        let keep = (s == 'A' && r >= PAD_5P_NT + 1 && r <= PAD_5P_NT + n_seq)
            || (s == 'B' && r >= 1 && r <= n_seq);
        if !keep {
            continue;
        }
        let rk = if s == 'A' { r - PAD_5P_NT } else { r };
        km.insert(format!("{s}:{rk}:{}", d0.names[i]), i);
        kept_idx.push(i);
    }
    // The composition of the kept-slice map and `kept_idx` is the global index,
    // which is what is stored directly here.
    let pairs: Vec<(usize, usize)> =
        tkeys.iter().enumerate().filter_map(|(j, k)| km.get(k).map(|&a| (a, j))).collect();
    if pairs.len() < opts.min_atoms {
        return Err(Error::Inconsistent(format!(
            "fewer than {} shared atoms ({} matched)",
            opts.min_atoms,
            pairs.len()
        )));
    }
    let pi: Vec<usize> = pairs.iter().map(|&(a, _)| a).collect();
    let q: Vec<Vec3> = pairs.iter().map(|&(_, b)| tq[b]).collect();

    let score = |p: FitParams| -> Result<(f64, Vec<Vec3>)> {
        let mut x = if p.twist_dpb != 0.0 {
            apply_twist(&d0.xyz, &d0.strand, &d0.resnum, n_pad, p.twist_dpb)
        } else {
            d0.xyz.clone()
        };
        if p.bend_deg != 0.0 {
            let ax = oriented_bend_axis(&x, &d0.strand, &d0.resnum);
            let bent = crate::model::bending::apply_bend(
                &Positions::from_rows(&x),
                p.bend_deg * scale,
                p.min_frac,
                p.phase0_deg,
                p.minor_phase_deg,
                ax,
                crate::model::bending::RISE_ANG,
            )?;
            x = bent.rows().collect();
        }
        let src: Vec<Vec3> = pi.iter().map(|&i| x[i]).collect();
        let (_r, _t, rmsd) = kabsch(&src, &q);
        Ok((rmsd, x))
    };

    let mut best: Option<(f64, FitParams, Vec<Vec3>)> = None;
    for &b in &opts.bend_grid {
        for &f in &opts.frac_grid {
            for &ph in &opts.phase_grid {
                for &mi in &opts.minor_grid {
                    for &tw in &opts.twist_grid {
                        let p = FitParams {
                            bend_deg: b,
                            min_frac: f,
                            phase0_deg: ph,
                            minor_phase_deg: mi,
                            twist_dpb: tw,
                        };
                        let (r, x) = score(p)?;
                        if best.as_ref().is_none_or(|(br, _, _)| r < *br) {
                            best = Some((r, p, x));
                        }
                    }
                }
            }
        }
    }
    let (mut brmsd, mut bp, mut bx) = best.ok_or_else(|| {
        Error::Inconsistent("the parameter grid is empty; nothing was evaluated".into())
    })?;

    if opts.refine {
        let mut p = bp;
        for &(db, df, dp, dm, dt) in &[
            (1.0, 0.02, 8.0, 8.0, 0.25),
            (0.5, 0.01, 4.0, 4.0, 0.10),
            (0.2, 0.005, 2.0, 2.0, 0.05),
        ] {
            let mut improved = true;
            let mut guard = 0;
            while improved && guard < 40 {
                improved = false;
                guard += 1;
                for &(k, d) in &[
                    (FitParam::Bend, db),
                    (FitParam::Bend, -db),
                    (FitParam::MinFrac, df),
                    (FitParam::MinFrac, -df),
                    (FitParam::Phase0, dp),
                    (FitParam::Phase0, -dp),
                    (FitParam::MinorPhase, dm),
                    (FitParam::MinorPhase, -dm),
                    (FitParam::Twist, dt),
                    (FitParam::Twist, -dt),
                ] {
                    if opts.fix.contains(&k) {
                        continue;
                    }
                    let mut cand = p;
                    match k {
                        FitParam::Bend => cand.bend_deg += d,
                        FitParam::MinFrac => cand.min_frac += d,
                        FitParam::Phase0 => cand.phase0_deg += d,
                        FitParam::MinorPhase => cand.minor_phase_deg += d,
                        FitParam::Twist => cand.twist_dpb += d,
                    }
                    if k == FitParam::MinFrac && !(0.05..=0.95).contains(&cand.min_frac) {
                        continue;
                    }
                    let (r, x) = score(cand)?;
                    // A strict improvement margin, so the walk cannot cycle on noise.
                    if r < brmsd - 1e-9 {
                        brmsd = r;
                        bp = cand;
                        bx = x;
                        p = cand;
                        improved = true;
                    }
                }
            }
        }
    }

    // The full padded duplex is returned (all atoms, with strand A renumbered),
    // not the kept slice.
    let mut resnum = d0.resnum.clone();
    for i in 0..d0.len() {
        if d0.strand[i] == 'A' {
            resnum[i] = d0.resnum[i].saturating_sub(PAD_5P_NT);
        }
    }
    Ok(FitResult {
        params: bp,
        rmsd: brmsd,
        n_atoms: pi.len(),
        bp_per_turn: 360.0 / (step_twist_deg() + bp.twist_dpb),
        duplex: Duplex { xyz: bx, names: d0.names.clone(), strand: d0.strand.clone(), resnum },
    })
}

/// Self-check: an UNBENT duplex must fit itself at RMSD ~0 with bend ~0.
///
/// Run after any change to the transforms, padding, or bend call - a transposed rotation still looks plausible and only this catches it.
pub fn fit_ideal_is_exact(seq: &str) -> Result<FitResult> {
    let d = build_bent(seq, 0.0, 0.5, 0.0, 0.0, 0.0)?;
    let target = duplex_as_target(&d);
    fit_fragment(
        &target,
        seq,
        None,
        &FitOptions {
            bend_grid: vec![0.0, 5.0],
            frac_grid: vec![0.5],
            phase_grid: vec![0.0],
            minor_grid: vec![0.0],
            twist_grid: vec![0.0],
            min_atoms: 20,
            refine: false,
            fix: Vec::new(),
        },
    )
}

/// Reshape a [`Duplex`] into the `(strand, resnum) -> [(atom, xyz)]` form
/// [`fit_fragment`] takes. Preserves insertion order.
#[must_use]
pub fn duplex_as_target(d: &Duplex) -> Vec<((char, usize), Vec<(String, Vec3)>)> {
    let mut out: Vec<((char, usize), Vec<(String, Vec3)>)> = Vec::new();
    for i in 0..d.len() {
        let key = (d.strand[i], d.resnum[i]);
        match out.iter_mut().find(|(k, _)| *k == key) {
            Some((_, v)) => v.push((d.names[i].clone(), d.xyz[i])),
            None => out.push((key, vec![(d.names[i].clone(), d.xyz[i])])),
        }
    }
    out
}

/// Fits all five shape parameters jointly across the `n_use` longest-eligible stacks, each with
/// its own rigid placement solved in closed form.
///
/// RMSD much above ~1e-3 nm means the input is strained or the segments are mis-identified.
pub fn calibrate(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    min_bp: usize,
    n_use: usize,
) -> Result<(crate::model::helixfit::HelixParams, f64)> {
    use crate::model::helixfit as mhf;

    let use_: Vec<&Vec<(usize, usize)>> =
        segments.iter().filter(|s| s.len() >= min_bp).take(n_use).collect();
    if use_.is_empty() {
        return Err(Error::Inconsistent(format!("no segments with at least {min_bp} bp")));
    }
    // Per-segment target coordinates, hoisted: they do not depend on the
    // parameters and the residual is evaluated many times.
    let dst: Vec<Vec<Vec3>> = use_
        .iter()
        .map(|s| {
            let (a, b) = mhf::segment_coords(pos, s);
            let mut v = a;
            v.extend(b);
            v
        })
        .collect();

    let resid = |v: &[f64; 5]| -> Result<Vec<f64>> {
        let pp = mhf::HelixParams::from_vector(*v);
        let mut out = Vec::new();
        for (k, s) in use_.iter().enumerate() {
            let (ia, ib) = mhf::ideal_duplex(s.len(), pp)?;
            let mut src = ia;
            src.extend(ib);
            let (r, t) = crate::linalg::rigid_align(&src, &dst[k]);
            for (a, b) in src.iter().zip(dst[k].iter()) {
                let m = mat_vec(&r, *a);
                // The three components enter the residual separately, so the
                // flattening order affects a finite-difference Jacobian's rounding.
                out.push(m[0] + t[0] - b[0]);
                out.push(m[1] + t[1] - b[1]);
                out.push(m[2] + t[2] - b[2]);
            }
        }
        Ok(out)
    };

    let x0 = mhf::HelixParams::default().as_vector();
    let sol =
        crate::analysis::lm::least_squares(resid, x0, crate::analysis::lm::LmOptions::default())?;
    Ok((mhf::HelixParams::from_vector(sol.x), sol.rms()))
}

/// [`calibrate`] at default settings, `min_bp = 11, n_use = 6`.
///
/// Errors as in [`calibrate`].
pub fn calibrate_default(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
) -> Result<(crate::model::helixfit::HelixParams, f64)> {
    calibrate(pos, segments, 11, 6)
}

#[cfg(test)]
#[path = "../tests/analysis_helixfit.rs"]
mod tests;
