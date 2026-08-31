//! Build a bent A-form duplex atom by atom, and fit one to a target fragment.
//!
//! Ported from Python `analysis/helixfit.py`.
//!
//! # This is NOT [`crate::model::helixfit`]
//!
//! The Python package has two modules called `helixfit` and they do different
//! jobs. `model/helixfit.py` (the Structural track's port) fits an idealised
//! **coarse-grained** duplex — two backbone-site strands — to a `RelaxationCase`
//! segment, and supplies the `AFORM_*` shape constants. This one builds an
//! **all-atom** duplex from the RNAbuild residue library and fits its bend, twist
//! and groove phase against a target PDB fragment. Both keep their original
//! names, as the brief requires.
//!
//! # The residue library is EMBEDDED, deliberately
//!
//! Python reads `data/RNA_lib.pdb` from the installed package at first use, and
//! the project's `pyproject.toml` carries a comment recording what that cost: a
//! missing `package-data` entry made the wheel install and import cleanly and
//! then raise `FileNotFoundError` on the first `build_duplex()` call — a failure
//! invisible from a source checkout and visible only from an installed wheel.
//! [`RNA_LIB_PDB`] is `include_str!`'d, so the Rust binary cannot reproduce that
//! failure mode: the asset is in the executable or the build fails.
//!
//! **The asset lives at `rnatwine-core/assets/RNA_lib.pdb` and is embedded ONCE,
//! here.** The Phase-3 PDB-exporter track needs the same residue geometry (plus
//! the larger `RNA_lib_full.pdb`); it should re-export [`load_rnalib`] rather than
//! embedding a second copy, so the two cannot drift.

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::geom::{dot, sub, Positions, Vec3};
use crate::linalg::{mat_vec, transpose, Mat3};

/// The RNAbuild residue library, embedded at compile time. See the module docs.
///
/// Python: `analysis/helixfit.py::_lib_path()` -> `rnatwine/data/RNA_lib.pdb`.
pub const RNA_LIB_PDB: &str = include_str!("../../assets/RNA_lib.pdb");

/// 5' padding length, then trimmed away.
///
/// Load-bearing, from the viewer: the bend is applied to the PADDED duplex and
/// the padding discarded, so the region that survives has the intended total bend
/// without the arc-end taper. Changing this without [`PAD_5P_SEQ`] silently
/// changes the fitted parameters.
pub const PAD_5P_NT: usize = 4;

/// The padding sequence. See [`PAD_5P_NT`].
pub const PAD_5P_SEQ: &str = "GCGC";

/// One A-form base-pair step: the translation of the exact Perl RNAbuild screw.
///
/// Applied as translate, then Rz, Ry, Rz in **ROW-VECTOR** order. Do not reorder:
/// this project already had a bug where re-applying a recovered Euler triple in
/// the wrong order gave a 1.60 A O3'-P bond as 3.74 A.
pub const NT_STEP: Vec3 = [-5.0503, -0.6335, 2.2714];

/// The Euler triple of one A-form base-pair step. See [`NT_STEP`].
pub const NT_ANGLES: Vec3 = [-1.0515, 0.4692, 1.3795];

/// The translation that turns the stack over to start the complementary strand.
pub const FLIP_STEP: Vec3 = [-2.2260, -2.0800, 10.4200];

/// The Euler triple of the strand flip. See [`FLIP_STEP`].
pub const FLIP_ANGLES: Vec3 = [2.0051, 2.9528, 1.1652];

/// Per-bp bend range from 14 natural 23S ribosomal Watson-Crick helices, degrees.
///
/// A reference SCALE for relaxed RNA, not a target: engineered origami can
/// legitimately exceed it, so it must **not** be used as a hard bound on a solver
/// degree of freedom.
pub const BEND_OBSERVED_DEG_PER_BP: (f64, f64) = (1.50, 7.87);

/// The 10th and 90th percentiles of [`BEND_OBSERVED_DEG_PER_BP`]'s sample.
pub const BEND_OBSERVED_P10_P90: (f64, f64) = (1.64, 6.66);

/// Observed twist range as a delta from [`STEP_TWIST_DEG`], degrees per bp.
///
/// Median +0.53. Twist is identifiable (recovered to 0.05 deg/bp) and is real
/// signal, not fit slack. Bend and twist are **not** interchangeable: a bend-only
/// fit absorbs apparent bend from real twist with a growing residual, while a
/// twist-only fit absorbs no bend.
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
/// Python: `load_rnalib`, returning `Dict[str, List[Tuple[str, ndarray]]]`. A
/// `BTreeMap` here, since only keyed lookup is used and the four keys are
/// single letters — but the per-base atom LISTS keep file order, which is
/// load-bearing: [`build_duplex`] emits atoms in that order and the fit matches
/// them by name, so a reordered list changes the output row order.
pub type RnaLib = BTreeMap<char, Vec<LibAtom>>;

/// Parse the embedded residue library.
///
/// Python: `load_rnalib`. `C1'` is written `C1*` in some PDB dialects, so **every**
/// atom name is normalised rather than one being special-cased — an exact-match
/// filter over un-normalised names silently returns nothing.
///
/// # Errors
///
/// [`Error::Format`] when an `ATOM`/`HETATM` record is too short for the
/// fixed-column coordinate fields or a coordinate does not parse. Python uses
/// `errors="ignore"` on the open and would raise `ValueError` from `float()`.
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
                    format!(
                        "line {}: coordinate {k} is not a float: {:?}",
                        ln + 1,
                        slice(a, z)
                    ),
                )
            })?;
        }
        // Python keys on the raw residue-name field, whatever it is; the shipped
        // library uses single letters.
        let key = base.chars().next().ok_or_else(|| {
            Error::format(
                "RNA_lib.pdb",
                format!("line {}: empty residue name", ln + 1),
            )
        })?;
        lib.entry(key).or_default().push(LibAtom { name, xyz });
    }
    Ok(lib)
}

/// The embedded library, parsed.
///
/// Python memoises this in `_LIB_CACHE`; here the parse is ~90 lines of text and
/// is cheap enough to redo, so there is no global mutable state to reason about.
/// Callers in a hot loop should hoist it — [`fit_fragment`] does.
///
/// # Errors
///
/// Propagates [`parse_rnalib`]. Cannot fail for the shipped asset, which is
/// asserted by a test.
pub fn load_rnalib() -> Result<RnaLib> {
    parse_rnalib(RNA_LIB_PDB)
}

// ── the row-vector screw transforms ─────────────────────────────────────────
//
// ROW-VECTOR convention, from the viewer's `transform`: the 16-element matrix is
// read column-major (m16[1] contributes to the Y output), so the map's own
// rotation helper computes `p @ M`, not `M @ p`. Implementing these as
// column-vector rotations transposes both and the duplex comes out with 2.37 A
// backbone bonds and C1'-C1' running 10-26 A instead of a constant 10.4 —
// measured, while porting the Python. Same class of error as the A-form frame bug
// this project fixed by carrying frames as `F <- F.S` row-vector.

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

/// Ideal A-form duplex for `seq`, by the exact Perl RNAbuild procedure.
///
/// Python: `build_duplex`. Strand A is laid down 5'->3' with one [`NT_STEP`] screw
/// applied to **everything built so far** after each residue; the stack is then
/// turned over by [`FLIP_STEP`] and strand B is laid down the same way from the
/// complement of `seq` reversed.
///
/// The two quantities to check on a port are *predictions*, not inputs: the
/// O3'-P backbone bond (1.60 A, sd < 0.01) and the cross-strand C1'-C1' distance
/// (10.6 A, sd < 0.1). A transposed rotation still yields a helix-shaped object
/// and reads 2.37 A / 10-26 A on those two.
///
/// # Errors
///
/// [`Error::Inconsistent`] on a base absent from the library or with no
/// Watson-Crick complement.
pub fn build_duplex(seq: &str) -> Result<Duplex> {
    let lib = load_rnalib()?;
    build_duplex_with(seq, &lib)
}

/// [`build_duplex`] against a caller-held library, so a loop parses once.
///
/// # Errors
///
/// As [`build_duplex`].
pub fn build_duplex_with(seq: &str, lib: &RnaLib) -> Result<Duplex> {
    let chars: Vec<char> = seq.chars().collect();
    let mut d = Duplex {
        xyz: Vec::new(),
        names: Vec::new(),
        strand: Vec::new(),
        resnum: Vec::new(),
    };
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
        // Note: unlike the strand-A loop this screws after EVERY residue,
        // including the last. Reproduced as-is — the final screw moves the whole
        // duplex rigidly and so changes no internal geometry, but it does change
        // the absolute coordinates the reference dump records.
        for p in &mut d.xyz {
            *p = screw(*p, NT_STEP, NT_ANGLES);
        }
    }
    Ok(d)
}

/// Superpose `p` onto `q`. Returns `(R, t, rmsd)` with `q ~ p @ R.T + t`.
///
/// Python: `analysis/helixfit.py::kabsch` — a third Kabsch in the package, and it
/// returns the TRANSFORM plus the RMSD where
/// [`crate::analysis::report::kabsch_align`] returns moved coordinates. Same
/// algorithm; kept separate because the callers want different things and the
/// RMSD here is the fit's objective.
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

/// The exact screw axis of the builder's one base-pair step.
///
/// Python: `_screw_axis`, returning `(axis, point_on_axis, twist_deg, rise_ang)`.
/// Computed from the transforms themselves rather than assumed, and it recovers
/// A-form: 32.7012 deg, 2.8105 A, 11.0088 bp/turn. Needed to impose over- or
/// under-twist about the SAME axis the builder advances along — twisting about an
/// SVD-fitted axis instead introduces a spurious bend.
///
/// # Two numerical choices, and why
///
/// * **The axis is the null direction of `M - I`, not an eigenvector call.**
///   Python takes `eig(M.T)`'s eigenvector nearest eigenvalue 1; for a rotation
///   that is the rotation axis, which
///   [`crate::linalg::rotation_axis`] reads off the skew part directly.
/// * **`AXIS_PT` is the MINIMUM-NORM least-squares solution.** `(M - I).T` is
///   rank 2 (verified: singular values 0.563, 0.563, 8.8e-17), so the system is
///   underdetermined along the axis and `numpy.linalg.lstsq` returns the
///   pseudoinverse solution — measured `p0 . axis = 4.2e-15`, i.e. exactly the
///   component-free one. Solving with any other convention gives a different
///   point on the same line and moves [`apply_twist`]'s rotation centre.
#[must_use]
pub fn screw_axis() -> (Vec3, Vec3, f64, f64) {
    // M, the row-vector rotation: row k is the image of basis vector k.
    let m: Mat3 = [
        rz(
            ry(rz([1.0, 0.0, 0.0], NT_ANGLES[0]), NT_ANGLES[1]),
            NT_ANGLES[2],
        ),
        rz(
            ry(rz([0.0, 1.0, 0.0], NT_ANGLES[0]), NT_ANGLES[1]),
            NT_ANGLES[2],
        ),
        rz(
            ry(rz([0.0, 0.0, 1.0], NT_ANGLES[0]), NT_ANGLES[1]),
            NT_ANGLES[2],
        ),
    ];
    let t = rz(ry(rz(NT_STEP, NT_ANGLES[0]), NT_ANGLES[1]), NT_ANGLES[2]);

    // Rotation axis of M (`eig(M.T)`'s unit eigenvector in Python). The sign is
    // arbitrary from an eigensolver; fix it so the rise is POSITIVE, which is the
    // sign numpy happens to return here and the one `rise` is reported at.
    let mut ax = crate::linalg::rotation_axis(&m).unwrap_or([0.0, 0.0, 1.0]);
    if dot(t, ax) < 0.0 {
        ax = [-ax[0], -ax[1], -ax[2]];
    }
    let rise = dot(t, ax);

    // Minimum-norm solution of `A p = rise*ax - t` with `A = (M - I).T`. A is
    // rank 2 with null space spanned by `ax`, so the answer is the unique
    // solution orthogonal to `ax`: solve in the plane, which is well conditioned.
    let a: Mat3 = transpose(&[
        [m[0][0] - 1.0, m[0][1], m[0][2]],
        [m[1][0], m[1][1] - 1.0, m[1][2]],
        [m[2][0], m[2][1], m[2][2] - 1.0],
    ]);
    let b = [
        rise * ax[0] - t[0],
        rise * ax[1] - t[1],
        rise * ax[2] - t[2],
    ];
    let p0 = min_norm_solve(&a, b, ax);

    let tr = m[0][0] + m[1][1] + m[2][2];
    let ang = ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees();
    (ax, p0, ang, rise.abs())
}

/// Solve `A p = b` for the component of `p` orthogonal to the null direction `n`.
///
/// `A` is rank 2 with null space `span(n)`. Build an orthonormal basis `(e1, e2)`
/// of `n`'s complement, restrict `A` to it — a well-conditioned 2x2 — and solve
/// there. This is what `numpy.linalg.lstsq` returns for a rank-deficient system,
/// and it is what [`screw_axis`] needs.
fn min_norm_solve(a: &Mat3, b: Vec3, n: Vec3) -> Vec3 {
    let seed = if n[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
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
    [
        x1 * e1[0] + x2 * e2[0],
        x1 * e1[1] + x2 * e2[1],
        x1 * e1[2] + x2 * e2[2],
    ]
}

/// Twist of the builder's step, degrees. Python: `STEP_TWIST_DEG` — measured from
/// the transforms, not assumed. 32.7012 deg, i.e. 11.0088 bp/turn.
#[must_use]
pub fn step_twist_deg() -> f64 {
    screw_axis().2
}

/// Rise of the builder's step, Angstrom. Python: `STEP_RISE_ANG`. 2.8105 A.
#[must_use]
pub fn step_rise_ang() -> f64 {
    screw_axis().3
}

/// Over- or under-twist a built duplex by `delta_deg_per_bp`.
///
/// Python: `apply_twist`. Base pair `i` is rotated about the helix axis by
/// `(i - (N+1)/2) * delta`, so the duplex winds or unwinds about its own axis with
/// the centre held. This is what changing bp/turn MEANS:
/// `bp_per_turn = 360 / (STEP_TWIST_DEG + delta)`.
///
/// Strand A residue `i` pairs with strand B residue `n_bp + 1 - i`; both are
/// rotated together, so a base pair stays a base pair.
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
        let k: Mat3 = [
            [0.0, -ax[2], ax[1]],
            [ax[2], 0.0, -ax[0]],
            [-ax[1], ax[0], 0.0],
        ];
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
            // Python: `AXIS_PT + (X[m] - AXIS_PT) @ R.T`, i.e. `R @ v` on the
            // offset from the axis point.
            let v = sub(xyz[j], ax_pt);
            let w = mat_vec(&r, v);
            y[j] = [w[0] + ax_pt[0], w[1] + ax_pt[1], w[2] + ax_pt[2]];
        }
    }
    y
}

/// The duplex's principal axis, oriented along strand A's 5'->3' direction.
///
/// # Why this exists: `apply_bend`'s output depends on the axis SIGN
///
/// [`crate::model::bending::apply_bend`] with `axis = None` estimates the axis as
/// the leading right singular vector of the centred cloud. That vector's sign is
/// arbitrary — LAPACK and this port's Jacobi SVD resolve it independently — and
/// **the bend is not symmetric under flipping it**: measured in Python,
/// `apply_bend(X, 56, 0.35, phase0=30, minor=60)` called with `+axis` and with
/// `-axis` differ by **24.13 A** on the padded 10-mer used by the reference dump.
/// The sign selects which end of the duplex the centreline integrates from and
/// which face `phase0_deg` picks out, so it is not a convention — it changes the
/// structure.
///
/// Python gets away with `axis = None` because it always receives numpy's choice.
/// Measured across 9 sequences x 4 twists (36 cases), numpy's leading singular
/// vector is **always aligned with strand A's 5'->3' direction**, with a margin of
/// 17.5 to 64.8 A — nowhere near a sign flip. So orienting explicitly by that rule
/// reproduces every measured Python result AND makes the answer independent of
/// which SVD implementation is underneath, which the bare call is not.
///
/// Returns `None` when strand A has fewer than two residues or the cloud has no
/// principal axis.
#[must_use]
pub fn oriented_bend_axis(xyz: &[Vec3], strand: &[char], resnum: &[usize]) -> Option<Vec3> {
    let c = crate::linalg::mean(xyz);
    let centred: Vec<Vec3> = xyz.iter().map(|&v| sub(v, c)).collect();
    let (vt, _) = crate::linalg::svd_right_centred(&centred);
    let ax = crate::linalg::normalized(vt[0], 1e-12)?;
    // Centroid of strand A's first residue, and of its last.
    let (lo, hi) = (0..xyz.len())
        .filter(|&i| strand[i] == 'A')
        .fold((usize::MAX, 0usize), |(lo, hi), i| {
            (lo.min(resnum[i]), hi.max(resnum[i]))
        });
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
    Some(if dot(ax, run) < 0.0 {
        [-ax[0], -ax[1], -ax[2]]
    } else {
        ax
    })
}

/// The padded sequence [`build_bent`] builds before trimming.
///
/// Python: `_pad` — `PAD_5P_SEQ[:PAD_5P_NT]` right-padded with `G` to
/// [`PAD_5P_NT`], then the sequence.
#[must_use]
pub fn pad(seq: &str) -> String {
    let mut p: String = PAD_5P_SEQ.chars().take(PAD_5P_NT).collect();
    while p.chars().count() < PAD_5P_NT {
        p.push('G');
    }
    p + seq
}

/// Duplex for `seq`, bent, with the 5' padding built and then trimmed.
///
/// Python: `build_bent`. The bend total is scaled by padded/original length so the
/// surviving region receives the intended bend — the viewer's `buildBentTrimmed`
/// behaviour. Bending goes through [`crate::model::bending::apply_bend`], the
/// Structural track's verified port of `bendPDBAtoms_phaseWeighted`, rather than a
/// second copy of that code.
///
/// Strand A is renumbered so the kept region starts at 1; strand B keeps
/// `1..=len(seq)`.
///
/// # Errors
///
/// Propagates [`build_duplex`] and [`crate::model::bending::apply_bend`].
pub fn build_bent(
    seq: &str,
    bend_deg: f64,
    min_frac: f64,
    phase0_deg: f64,
    minor_phase_deg: f64,
    twist_dpb: f64,
) -> Result<Duplex> {
    let lib = load_rnalib()?;
    build_bent_with(
        seq,
        bend_deg,
        min_frac,
        phase0_deg,
        minor_phase_deg,
        twist_dpb,
        &lib,
    )
}

/// [`build_bent`] against a caller-held library.
///
/// # Errors
///
/// As [`build_bent`].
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
        // The axis is oriented EXPLICITLY, not left to the SVD's arbitrary sign —
        // see `oriented_bend_axis`; the two signs differ by 24 A on this input.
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
    let mut out = Duplex {
        xyz: Vec::new(),
        names: Vec::new(),
        strand: Vec::new(),
        resnum: Vec::new(),
    };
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
///
/// Python carries them as an untyped 5-list indexed `0=bend 1=min_frac 2=phase0
/// 3=minor_phase 4=twist`, and its `fix` argument holds one at its grid value by
/// integer index. A struct here, with [`FitParam`] naming the same five.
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

/// The coarse grid and the refine settings. Python passes these as keywords.
#[derive(Debug, Clone, PartialEq)]
pub struct FitOptions {
    /// Bend values, degrees. Python default `arange(0, 121, 5.0)`.
    pub bend_grid: Vec<f64>,
    /// `min_frac` values. Python default `arange(0.20, 0.81, 0.10)`.
    pub frac_grid: Vec<f64>,
    /// `phase0` values, degrees. Python default `arange(0, 331, 30.0)`.
    pub phase_grid: Vec<f64>,
    /// `minor_phase` values, degrees. Python default `arange(0, 331, 30.0)`.
    pub minor_grid: Vec<f64>,
    /// Twist values, deg/bp. Python default `(0.0,)`.
    pub twist_grid: Vec<f64>,
    /// Minimum shared atoms for a fit to be attempted. Python default 20.
    pub min_atoms: usize,
    /// Run the coordinate-descent refine after the grid. Python default `True`.
    pub refine: bool,
    /// Parameters held at their grid value.
    ///
    /// **Without this the refine walks every parameter, so pinning a grid to one
    /// value does NOT fix it**: a bend-40 target fitted with `bend_grid = (0,)`
    /// came back at bend 40.00 and RMSD 0.0000, which silently invalidates any
    /// test of one mode against another.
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

/// Coarse grid then coordinate-descent refine, as the viewer does.
///
/// Python: `fit_fragment`. `target` maps `(chain, resnum) -> {atom_name: xyz}`;
/// `strand_map` renames target keys onto the built duplex's `('A'|'B', 1..N)`.
///
/// # The unbent duplex is built ONCE
///
/// It depends only on the sequence. Rebuilding it inside the loop cost 2.2 ms of
/// the 3.2 ms per evaluation in Python — 81 s per helix against 26 s — and
/// returned identical coordinates every time.
///
/// # Errors
///
/// [`Error::Inconsistent`] when fewer than `min_atoms` atoms are shared between
/// the target and the built duplex (Python returns `{ok: False, reason: ...}`; an
/// error is the same information in a form a caller cannot ignore), or from
/// [`build_duplex`].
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
    // Python builds `_km` over the KEPT slice then indexes back through
    // `_kept_idx`; the composition is the global index, which is what is stored
    // directly here.
    let pairs: Vec<(usize, usize)> = tkeys
        .iter()
        .enumerate()
        .filter_map(|(j, k)| km.get(k).map(|&a| (a, j)))
        .collect();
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
                    // Python: `s["rmsd"] < best["rmsd"] - 1e-9` — a strict
                    // improvement margin, so the walk cannot cycle on noise.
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

    // Python returns the FULL padded duplex (`xyz`, `names`, `strand`, `resnum`
    // with A renumbered), not the kept slice — `_rnk` is the renumbered array
    // over every atom.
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
        duplex: Duplex {
            xyz: bx,
            names: d0.names.clone(),
            strand: d0.strand.clone(),
            resnum,
        },
    })
}

/// Self-check: an UNBENT duplex must fit itself at RMSD ~0 with bend ~0.
///
/// Python: `fit_ideal_is_exact`. Run this after any change to the transforms, the
/// padding or the bend call. **A port that silently transposes a rotation still
/// produces a plausible-looking helix; this catches it.** Python measures 5.6e-15.
///
/// # Errors
///
/// Propagates [`fit_fragment`] and [`build_bent`].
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
/// [`fit_fragment`] takes. Python builds this inline with `setdefault`.
///
/// Insertion order is preserved for both levels, so the atom order the library
/// defines survives into the fit.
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

// ── `model/helixfit.py::calibrate`, the repo's only least_squares call ──────
//
// It lives HERE rather than in `crate::model::helixfit` because that module is
// the Structural track's and it deliberately left `calibrate` unported (its
// module docs say so: "the least-squares refinement of the AFORM_* constants" is
// named as not-ported). The five parameters and `ideal_duplex` are theirs and are
// used unchanged; only the optimiser wrapper is new, and it belongs with the
// track that owns the Levenberg-Marquardt.

/// Recover ideal-duplex parameters from an UNSTRAINED design.
///
/// Python: `model/helixfit.py::calibrate`, at its signature defaults
/// `min_bp = 11, n_use = 6`.
///
/// Fits all five shape parameters jointly across the `n_use` longest-eligible
/// stacks, each with its own rigid placement solved in closed form. Returns the
/// parameters and the pooled RMSD; on a PyfuRNAce export that RMSD should come out
/// at ~1e-7 nm. Above ~1e-3 nm means the input is strained or the segments are
/// mis-identified — note that `fit_all` with the rounded module constants
/// legitimately reports ~1e-4 nm on a perfectly ideal design, so 1e-4 is not
/// itself a warning sign.
///
/// The `AFORM_*` constants came from running this on `Test_baseline_plus22.dat`;
/// run it again if a different exporter is suspected of different geometry.
///
/// # Errors
///
/// [`Error::Inconsistent`] when no segment reaches `min_bp`; propagates
/// [`crate::model::helixfit::ideal_duplex`] and [`crate::analysis::lm::least_squares`].
pub fn calibrate(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
    min_bp: usize,
    n_use: usize,
) -> Result<(crate::model::helixfit::HelixParams, f64)> {
    use crate::model::helixfit as mhf;

    let use_: Vec<&Vec<(usize, usize)>> = segments
        .iter()
        .filter(|s| s.len() >= min_bp)
        .take(n_use)
        .collect();
    if use_.is_empty() {
        return Err(Error::Inconsistent(format!(
            "no segments with at least {min_bp} bp"
        )));
    }
    // Per-segment target coordinates, hoisted: they do not depend on the
    // parameters and the residual is evaluated ~6 * (5 + 1) times.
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
                // Python: `(src @ R.T + t - dst).ravel()` — the three components
                // enter the residual separately, so the flattening order is part
                // of the problem definition (it is not, for a sum of squares, but
                // it is for a finite-difference Jacobian's rounding).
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

/// [`calibrate`] at Python's signature defaults, `min_bp = 11, n_use = 6`.
///
/// # Errors
///
/// As [`calibrate`].
pub fn calibrate_default(
    pos: &Positions,
    segments: &[Vec<(usize, usize)>],
) -> Result<(crate::model::helixfit::HelixParams, f64)> {
    calibrate(pos, segments, 11, 6)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calibrate_recovers_the_parameters_of_a_synthetic_ideal_design() {
        // Build three segments FROM known parameters, then ask calibrate to
        // recover them. This tests the optimiser against ground truth, where the
        // fixture test (`analysis_parity.rs`) tests it against SciPy.
        use crate::model::helixfit as mhf;
        let truth = mhf::HelixParams {
            r_bb: 0.76,
            delta: 1.43,
            rise: 0.2795,
            twist_deg: 32.9,
            stagger: -0.271,
        };
        let n_bp = 12;
        let mut rows: Vec<Vec3> = Vec::new();
        let mut segments: Vec<Vec<(usize, usize)>> = Vec::new();
        for s in 0..3 {
            let (a, b) = mhf::ideal_duplex(n_bp, truth).unwrap();
            let base = rows.len();
            // Place each segment somewhere different, so the rigid fit has work.
            let off = [s as f64 * 7.0, s as f64 * -3.0, s as f64 * 2.0];
            let th = s as f64 * 0.7;
            let (c, si) = (th.cos(), th.sin());
            let place = |p: Vec3| -> Vec3 {
                [
                    c * p[0] - si * p[2] + off[0],
                    p[1] + off[1],
                    si * p[0] + c * p[2] + off[2],
                ]
            };
            for v in &a {
                rows.push(place(*v));
            }
            for v in &b {
                rows.push(place(*v));
            }
            segments.push((0..n_bp).map(|k| (base + k, base + n_bp + k)).collect());
        }
        let (p, rmsd) = calibrate(&Positions::from_rows(&rows), &segments, 11, 6).unwrap();
        assert!(rmsd < 1e-9, "rmsd {rmsd}");
        let (g, t) = (p.as_vector(), truth.as_vector());
        for k in 0..5 {
            assert!(
                (g[k] - t[k]).abs() <= 1e-6 * t[k].abs().max(1.0),
                "parameter {k}: {} vs {}",
                g[k],
                t[k]
            );
        }
    }

    #[test]
    fn calibrate_errors_when_no_segment_reaches_the_floor() {
        let p = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let e = calibrate(&p, &[vec![(0, 1)]], 11, 6).unwrap_err();
        assert!(format!("{e}").contains("11"), "{e}");
    }

    #[test]
    fn the_embedded_library_parses_and_carries_all_four_bases() {
        let lib = load_rnalib().expect("the embedded RNA_lib.pdb must parse");
        // Measured against Python's `load_rnalib()` on the same file.
        assert_eq!(lib.len(), 4);
        assert_eq!(lib[&'A'].len(), 22);
        assert_eq!(lib[&'C'].len(), 20);
        assert_eq!(lib[&'G'].len(), 23);
        assert_eq!(lib[&'U'].len(), 20);
        // Atom-name normalisation: no `*` survives, and C1' is present.
        for (b, atoms) in &lib {
            assert!(!atoms.iter().any(|a| a.name.contains('*')), "base {b}");
            assert!(atoms.iter().any(|a| a.name == "C1'"), "base {b} has no C1'");
        }
        assert_eq!(lib[&'A'][0].name, "P");
    }

    #[test]
    fn build_duplex_reproduces_a_form_bond_lengths_and_c1_spacing() {
        // The two PREDICTIONS, not inputs. A transposed rotation still yields a
        // helix-shaped object and reads 2.37 A / 10-26 A on these.
        let seq = "GCGCAUGCGC";
        let d = build_duplex(seq).unwrap();
        let get = |s: char, i: usize, a: &str| -> Vec3 {
            for k in 0..d.len() {
                if d.strand[k] == s && d.resnum[k] == i && d.names[k] == a {
                    return d.xyz[k];
                }
            }
            panic!("no atom {s}:{i}:{a}");
        };
        let bl: Vec<f64> = (1..10)
            .map(|i| crate::geom::norm(sub(get('A', i + 1, "P"), get('A', i, "O3'"))))
            .collect();
        let mean = bl.iter().sum::<f64>() / bl.len() as f64;
        let sd = (bl.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / bl.len() as f64).sqrt();
        assert!((mean - 1.60).abs() < 0.02, "O3'-P bond {mean}");
        assert!(sd < 0.01, "O3'-P bond sd {sd}");
        let c: Vec<f64> = (1..=10)
            .map(|i| crate::geom::norm(sub(get('A', i, "C1'"), get('B', 11 - i, "C1'"))))
            .collect();
        let cm = c.iter().sum::<f64>() / c.len() as f64;
        let csd = (c.iter().map(|x| (x - cm).powi(2)).sum::<f64>() / c.len() as f64).sqrt();
        assert!((cm - 10.6).abs() < 0.4, "C1'-C1' {cm}");
        assert!(csd < 0.1, "C1'-C1' sd {csd}");
    }

    #[test]
    fn the_screw_axis_recovers_a_form_twist_and_rise() {
        // Python: 32.7012 deg, 2.8105 A, 11.0088 bp/turn — computed from the
        // transforms, not assumed, so these are a check on the transforms.
        let (ax, p0, twist, rise) = screw_axis();
        assert!((twist - 32.70119379122403).abs() < 1e-11, "twist {twist}");
        assert!((rise - 2.810458188530501).abs() < 1e-12, "rise {rise}");
        assert!((360.0 / twist - 11.0088).abs() < 1e-3, "{}", 360.0 / twist);
        assert!((crate::geom::norm(ax) - 1.0).abs() < 1e-14);
        // `AXIS_PT` is the minimum-norm solution, so it is orthogonal to the axis
        // (Python measures 4.2e-15). A different convention picks another point
        // on the same line and moves `apply_twist`'s rotation centre.
        assert!(dot(p0, ax).abs() < 1e-12, "p0 . ax = {}", dot(p0, ax));
    }

    #[test]
    fn zero_twist_is_the_identity() {
        let d = build_duplex("GCGC").unwrap();
        let y = apply_twist(&d.xyz, &d.strand, &d.resnum, 4, 0.0);
        assert_eq!(y, d.xyz);
    }

    #[test]
    fn apply_twist_is_a_rigid_rotation_of_each_base_pair() {
        // Every atom of one base pair moves by the same rotation, so intra-pair
        // distances are preserved while inter-pair ones change.
        let seq = "GCGCAUGCGC";
        let d = build_duplex(seq).unwrap();
        let y = apply_twist(&d.xyz, &d.strand, &d.resnum, seq.len(), 2.0);
        let n = seq.len();
        let members = |i: usize| -> Vec<usize> {
            (0..d.len())
                .filter(|&k| {
                    (d.strand[k] == 'A' && d.resnum[k] == i)
                        || (d.strand[k] == 'B' && d.resnum[k] + i == n + 1)
                })
                .collect()
        };
        let m = members(3);
        assert!(m.len() > 20, "base pair 3 has {} atoms", m.len());
        for a in 0..m.len().min(12) {
            for b in 0..m.len().min(12) {
                let d0 = crate::geom::norm(sub(d.xyz[m[a]], d.xyz[m[b]]));
                let d1 = crate::geom::norm(sub(y[m[a]], y[m[b]]));
                assert!((d0 - d1).abs() < 1e-10, "pair-internal distance changed");
            }
        }
        // The centre base pair is (n+1)/2 = 5.5, so pairs 1 and 10 move most and
        // in opposite senses. Confirm SOMETHING moved.
        let moved: f64 = (0..d.len())
            .map(|k| crate::geom::norm(sub(y[k], d.xyz[k])))
            .fold(0.0, f64::max);
        assert!(moved > 0.1, "apply_twist moved nothing ({moved})");
    }

    #[test]
    fn the_padding_is_four_gc_and_trimming_renumbers_strand_a() {
        assert_eq!(pad("AAAA"), "GCGCAAAA");
        assert_eq!(PAD_5P_NT, 4);
        let seq = "GCGCAUGCGC";
        let d = build_bent(seq, 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
        // Both strands run 1..=len(seq) after the trim.
        for k in 0..d.len() {
            assert!(
                (1..=seq.len()).contains(&d.resnum[k]),
                "residue {} out of range on strand {}",
                d.resnum[k],
                d.strand[k]
            );
        }
        let na = (1..=seq.len())
            .filter(|&i| (0..d.len()).any(|k| d.strand[k] == 'A' && d.resnum[k] == i))
            .count();
        assert_eq!(na, seq.len());
    }

    #[test]
    fn a_zero_bend_build_bent_equals_the_trimmed_unbent_duplex() {
        // `apply_bend` returns the input unchanged at zero bend, so the only
        // difference from `build_duplex` on the padded sequence is the trim.
        let seq = "GCGCAUGCGC";
        let d = build_bent(seq, 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
        let full = build_duplex(&pad(seq)).unwrap();
        let mut j = 0;
        for i in 0..full.len() {
            let (s, r) = (full.strand[i], full.resnum[i]);
            let keep = (s == 'A' && r >= PAD_5P_NT + 1 && r <= PAD_5P_NT + seq.len())
                || (s == 'B' && r >= 1 && r <= seq.len());
            if !keep {
                continue;
            }
            assert_eq!(d.xyz[j], full.xyz[i], "atom {j}");
            j += 1;
        }
        assert_eq!(j, d.len());
    }

    #[test]
    fn fit_ideal_is_exact_recovers_zero_bend_at_machine_precision() {
        // The port's version of Python's own transpose detector. Python measures
        // rmsd 5.6e-15 and bend exactly 0.0.
        let r = fit_ideal_is_exact("GCGCAUGCGC").unwrap();
        assert!(r.rmsd < 1e-9, "rmsd {}", r.rmsd);
        assert!(r.params.bend_deg.abs() < 1e-9, "bend {}", r.params.bend_deg);
        assert!(r.n_atoms > 400, "n_atoms {}", r.n_atoms);
        assert!(
            (r.bp_per_turn - 360.0 / step_twist_deg()).abs() < 1e-12,
            "bp_per_turn {}",
            r.bp_per_turn
        );
    }

    #[test]
    fn the_bend_axis_is_oriented_explicitly_because_the_bend_is_not_sign_symmetric() {
        // Measured in Python: the same `apply_bend` call with `+axis` and `-axis`
        // differs by 24.13 A on this input, so the SVD's arbitrary sign is not a
        // convention — it changes the structure. This pins both halves: that the
        // axis follows strand A 5'->3', and that flipping it really does matter.
        let seq = "GCGCAUGCGC";
        let ps = pad(seq);
        let d = build_duplex(&ps).unwrap();
        let x = apply_twist(&d.xyz, &d.strand, &d.resnum, ps.chars().count(), 0.5);
        let ax = oriented_bend_axis(&x, &d.strand, &d.resnum).unwrap();

        // Aligned with strand A's 5'->3' run, by construction and by a wide margin
        // (17.5-64.8 A across the 36 cases measured against numpy).
        let ca = |r: usize| -> Vec3 {
            let rows: Vec<Vec3> = (0..x.len())
                .filter(|&i| d.strand[i] == 'A' && d.resnum[i] == r)
                .map(|i| x[i])
                .collect();
            crate::linalg::mean(&rows)
        };
        let run = sub(ca(ps.chars().count()), ca(1));
        assert!(
            dot(ax, run) > 10.0,
            "axis not oriented along strand A: {}",
            dot(ax, run)
        );

        let bend = |a: Option<Vec3>| -> Vec<Vec3> {
            crate::model::bending::apply_bend(
                &Positions::from_rows(&x),
                56.0,
                0.35,
                30.0,
                60.0,
                a,
                crate::model::bending::RISE_ANG,
            )
            .unwrap()
            .rows()
            .collect()
        };
        let plus = bend(Some(ax));
        let minus = bend(Some([-ax[0], -ax[1], -ax[2]]));
        let worst = plus
            .iter()
            .zip(minus.iter())
            .flat_map(|(a, b)| (0..3).map(move |k| (a[k] - b[k]).abs()))
            .fold(0.0, f64::max);
        assert!(
            (worst - 24.131_828_702_484_327).abs() < 1e-6,
            "the +/- axis gap is {worst} A, python measured 24.1318"
        );
    }

    #[test]
    fn arange_matches_numpys_half_open_count() {
        assert_eq!(arange(0.0, 121.0, 5.0).len(), 25);
        assert_eq!(arange(0.0, 331.0, 30.0).len(), 12);
        assert_eq!(arange(0.20, 0.81, 0.10).len(), 7);
        assert_eq!(arange(0.0, 0.0, 1.0).len(), 0);
        let a = arange(0.20, 0.81, 0.10);
        assert!((a[0] - 0.20).abs() < 1e-15 && (a[6] - 0.80).abs() < 1e-12);
    }

    #[test]
    fn the_fix_list_actually_holds_a_parameter() {
        // The measured Python defect this argument exists for: WITHOUT `fix`, a
        // bend-40 target fitted with `bend_grid = (0,)` came back at bend 40.00
        // and RMSD 0.0000, because the refine walked bend anyway.
        let seq = "GCGCAUGCGC";
        let bent = build_bent(seq, 40.0, 0.35, 0.0, 0.0, 0.0).unwrap();
        let target = duplex_as_target(&bent);
        let base = FitOptions {
            bend_grid: vec![0.0],
            frac_grid: vec![0.35],
            phase_grid: vec![0.0],
            minor_grid: vec![0.0],
            twist_grid: vec![0.0],
            min_atoms: 20,
            refine: true,
            fix: Vec::new(),
        };
        let free = fit_fragment(&target, seq, None, &base).unwrap();
        let pinned = fit_fragment(
            &target,
            seq,
            None,
            &FitOptions {
                fix: vec![FitParam::Bend],
                ..base
            },
        )
        .unwrap();
        assert!(
            free.params.bend_deg > 30.0,
            "the refine did not find the bend: {:?}",
            free.params
        );
        assert_eq!(pinned.params.bend_deg, 0.0, "`fix` did not hold bend");
        assert!(
            pinned.rmsd > free.rmsd,
            "a pinned fit cannot beat a free one"
        );
    }

    #[test]
    fn too_few_shared_atoms_is_an_error_not_a_silent_bad_fit() {
        let d = build_bent("GCGCAUGCGC", 0.0, 0.5, 0.0, 0.0, 0.0).unwrap();
        let mut target = duplex_as_target(&d);
        target.truncate(1); // ~22 atoms in one residue; ask for 500
        let e = fit_fragment(
            &target,
            "GCGCAUGCGC",
            None,
            &FitOptions {
                min_atoms: 500,
                ..FitOptions::default()
            },
        )
        .unwrap_err();
        assert!(format!("{e}").contains("500"), "{e}");
    }

    #[test]
    fn an_unknown_base_is_an_error() {
        let e = build_duplex("GCGN").unwrap_err();
        assert!(format!("{e}").contains('N'), "{e}");
    }
}
