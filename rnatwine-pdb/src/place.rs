//! Residue placement: helical stacks, hairpins, linkers, short paired runs.
//!
//! Python: the first third of `io/pdb.py`. These passes run in a fixed order
//! inside [`crate::export::export`] and each is allowed to claim only
//! nucleotides no earlier pass took — the ordering is the algorithm, not a
//! convenience.

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::analysis::helixfit::kabsch;
use rnatwine_core::geom::Positions;
use rnatwine_core::geom::{dist, dot, norm, sub, Vec3};
use rnatwine_core::linalg::{cross, mat_vec, normalized, Mat3};
use rnatwine_core::model::bending as bnd;
use rnatwine_core::model::build::RelaxationCase;

use crate::duplex::build_duplex;
use crate::error::Result;
use crate::la::xform;
use crate::residues::{
    atom, is_sugar, lib_base, monomer_primed, prime, set_atom, unprime, uses_asterisk, Residue,
};

/// Placed atoms, nucleotide index -> residue.
pub type Placed = BTreeMap<usize, Residue>;

/// Ideal O3'(i)-P(i+1) bond, Angstrom. Python: `O3P_IDEAL_ANG`.
///
/// The acceptance test for any exported chain.
pub const O3P_IDEAL_ANG: f64 = 1.60;

/// Longest stack, in base pairs, that [`crate::export::export`] fits as ONE bent
/// arc. Python: `STACK_ARC_MAX_BP`.
///
/// Above this the stack is cut into `ceil(len / 11)` pieces. 11 bp is one
/// helical turn, the minimum for a bend direction to be defined; a single
/// circular arc cannot follow a helix that curves substantially and the grid
/// search fails **silently**, which is why the cut exists rather than a warning.
pub const STACK_ARC_MAX_BP: usize = 11;

/// A hairpin motif whose placed C1' sites land further than this from the
/// relaxed coordinates is rejected. Python: `HAIRPIN_MAX_SITE_DEV_ANG`.
///
/// 8.0 A, set to catch wrong-side-of-closing-pair placements ONLY. Good
/// hairpins can sit 5-6 A from their coarse sites and must not be rejected —
/// lowering this to "tighten" the export throws away correct motifs.
pub const HAIRPIN_MAX_SITE_DEV_ANG: f64 = 8.0;

/// How far, in nucleotide index, to look for a donor stack when orienting a
/// short paired run. Python: `SHORT_RUN_DONOR_WINDOW`.
pub const SHORT_RUN_DONOR_WINDOW: usize = 4;

/// Hairpin-loop motif chain, by loop length. Python: `LOOP_MOTIF_CHAIN`.
///
/// Chain T is `AGAAAU` (a GNRA tetraloop) and chain U is `AUUCGU` (UUCG); each
/// is the loop PLUS its closing base pair, so superposing the closing pair onto
/// a stack's terminal pair places the whole loop.
///
/// MEASURED HERE on the vendored library (both chains, 6 residues each):
/// continuous backbone, O3'-P 1.60-1.78 A on chain T and 1.61-1.88 A on chain U,
/// closing pair C1'-C1' 10.84 A on both — against the generator's 10.856, so the
/// superposition is consistent rather than strained. Asserted in this module's
/// tests.
#[must_use]
pub fn loop_motif_chain(n: usize) -> Option<char> {
    match n {
        4 => Some('T'),
        _ => None,
    }
}

/// The bend magnitudes [`stack_atoms`] grid-searches. Python's `bend_grid`.
pub const BEND_GRID: [f64; 6] = [0.0, 5.0, 10.0, 20.0, 30.0, 45.0];

/// The bend phases. Python's `phase_grid`.
pub const PHASE_GRID: [f64; 8] = [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0];

/// `min_frac` handed to `apply_bend`. Python's `stack_atoms` default.
pub const BEND_MIN_FRAC: f64 = 0.5;

/// What [`stack_atoms`] measured while fitting one helical piece.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StackFit {
    /// Base pairs in the piece.
    pub n_bp: usize,
    /// C1' RMSD of the STRAIGHT duplex against the relaxed sites.
    pub rms_straight: f64,
    /// C1' RMSD after the best bend.
    pub rms_bent: f64,
    /// Chosen total bend, degrees.
    pub bend_deg: f64,
    /// Chosen bend phase, degrees.
    pub phase_deg: f64,
}

/// Replace a residue's base ring with `want`'s, keeping its sugar exactly.
///
/// Python: `io/pdb.py::_swap_base_ring`. Returns `None` if the swap cannot be
/// done, so the caller keeps what it had rather than emitting something broken.
///
/// # Why the glycosidic frame and not the whole sugar
///
/// The monomer library is C1'-centred and every base is built on the same
/// glycosidic frame, so superposing the library monomer's sugar onto this
/// residue's and taking its base ring gives the right base in the right
/// orientation. The fit uses C1' plus its ring neighbours only, which keeps the
/// swap insensitive to pucker differences between the library monomer and a
/// motif residue.
///
/// # The notation trap, reproduced
///
/// Names are normalised to `'` before matching. Python records that matching raw
/// names left only P/O1P/O2P in common — a three-point fit on the phosphate
/// alone, which set the base ring 6-7 A from its own C1'. And the caller's
/// notation is restored on the way out, because `stack_atoms` still works in the
/// generator's `*` form and indexes `r["C1*"]` downstream.
#[must_use]
pub fn swap_base_ring(
    residue: &[(String, Vec3)],
    want: char,
    lib: &BTreeMap<char, Residue>,
) -> Option<Residue> {
    let libres = lib.get(&want)?;
    let libp: Vec<(String, Vec3)> = libres.iter().map(|(a, v)| (prime(a), *v)).collect();
    let resp: Vec<(String, Vec3)> = residue.iter().map(|(a, v)| (prime(a), *v)).collect();

    let frame: Vec<&str> = ["C1'", "O4'", "C2'", "C3'", "C4'"]
        .into_iter()
        .filter(|a| atom(&libp, a).is_some() && atom(&resp, a).is_some())
        .collect();
    if frame.len() < 3 {
        return None;
    }
    let src: Vec<Vec3> = frame.iter().map(|a| *atom(&libp, a).unwrap()).collect();
    let dst: Vec<Vec3> = frame.iter().map(|a| *atom(&resp, a).unwrap()).collect();
    let (r, t, _rms) = kabsch(&src, &dst);

    // Python: `out = {a: v for a, v in resp.items() if a in SUGAR_ATOMS}` then
    // the library's non-sugar atoms appended. Dict insertion order, so the
    // sugar keeps the RESIDUE's order and the ring follows in LIBRARY order.
    let mut out: Residue = resp
        .iter()
        .filter(|(a, _)| is_sugar(a))
        .map(|(a, v)| (a.clone(), *v))
        .collect();
    for (a, v) in &libp {
        if !is_sugar(a) {
            out.push((a.clone(), xform(&r, t, *v)));
        }
    }
    if uses_asterisk(residue) {
        out = out.into_iter().map(|(a, v)| (unprime(&a), v)).collect();
    }
    Some(out)
}

/// Full-atom coordinates for one helical stack, bent onto its relaxed trace.
///
/// Python: `io/pdb.py::stack_atoms`. Generates an ideal duplex of the right
/// length, bends it with the same `model/bending.py` machinery the elastic model
/// uses, and superposes on C1'. Bend magnitude and phase come from a grid
/// search against the relaxed C1' positions — a coarse grid suffices because a
/// STRAIGHT duplex already fits at ~1.1 A and bending only has to close the
/// residual.
///
/// # The bend axis, and the upstream sign defect
///
/// `apply_bend(cloud, deg, min_frac, phase0_deg=ph)` is called with `axis=None`
/// in Python, so the axis is `numpy.linalg.svd(Y)[2][0]` — whose **sign is
/// arbitrary**. PORT_LOG records the measurement: 24.13 A of output difference
/// between `+ax` and `-ax` on a padded 10-mer, because the sign selects which
/// end the centreline integrates from. Python survives only because it always
/// gets numpy's choice.
///
/// This port cannot get numpy's choice — the Phase 2 track established that
/// `principal_frame`'s signs cannot be matched — so the sign is **fixed by a
/// deterministic rule instead of inherited**: the axis is oriented so that it
/// points from the piece's first base pair toward its last, which is a property
/// of the data rather than of an SVD implementation. Where numpy happens to
/// agree the coordinates match to round-off; where it does not, the two exports
/// differ by a bend applied from the other end, and the parity dump records
/// numpy's axis per piece so the disagreement is attributable rather than
/// mysterious. See PORT_LOG.md, Phase 3.
///
/// Returns `(atoms_by_index, fit)` with atoms under `'` prime names.
///
/// # Errors
///
/// Propagates the duplex builder and `apply_bend`.
pub fn stack_atoms(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    axis_flip: bool,
) -> Result<(Placed, Option<StackFit>)> {
    let n = seg.len();
    if n < 2 {
        // Python returns ({}, nan, nan, 0.0, 0.0): one base pair defines no rise
        // or twist. `place_short_paired_runs` exists to catch these.
        return Ok((Placed::new(), None));
    }

    // Sequence for strand a; anything not ACGU becomes G, as Python does.
    let sa: String = seg
        .iter()
        .map(|&(i, _)| match seq.get(i) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'G',
        })
        .collect();
    let (residues_a, residues_b) = build_duplex(lib, &sa)?;
    let mut resb: Vec<Residue> = residues_b.into_iter().rev().collect(); // index k == pair k

    // Substitute the designed base on strand b wherever it is not a's complement.
    //
    // `build_duplex` generates B as the Watson-Crick complement of A, which is
    // wrong for 120 of one design's 1105 stack pairs: an origami stack contains
    // non-canonical pairs (the A:A bulges among them) where the partner's
    // designed base is not the complement. Taking B wholesale gave those an
    // adenine carrying a uracil ring — a purine with no N9, which reads in a
    // viewer as a missing glycosidic bond.
    let sa_chars: Vec<char> = sa.chars().collect();
    for (k, &(_ia, ib)) in seg.iter().enumerate() {
        let Some(&want) = seq.get(ib) else { continue };
        if !matches!(want, 'A' | 'C' | 'G' | 'U') {
            continue;
        }
        if crate::residues::rna_comp(sa_chars[k]) == Some(want) {
            continue; // the generator already has the right base
        }
        if let Some(fixed) = swap_base_ring(&resb[k], want, lib) {
            resb[k] = fixed;
        }
    }

    // Flatten every atom of both strands into ONE cloud, so bending moves atoms
    // and their C1' consistently.
    let mut cloud: Vec<Vec3> = Vec::new();
    let mut owner: Vec<(bool, usize, String)> = Vec::new(); // (is_a, pair index, atom)
    for (idx, r) in residues_a.iter().enumerate() {
        for (a, v) in r {
            cloud.push(*v);
            owner.push((true, idx, a.clone()));
        }
    }
    for (idx, r) in resb.iter().enumerate() {
        for (a, v) in r {
            cloud.push(*v);
            owner.push((false, idx, a.clone()));
        }
    }
    let c1_rows: Vec<usize> = owner
        .iter()
        .enumerate()
        .filter(|(_, (_, _, k))| k == "C1*")
        .map(|(i, _)| i)
        .collect();
    let tgt: Vec<Vec3> = c1_rows
        .iter()
        .map(|&i| {
            let (is_a, idx, _) = &owner[i];
            let nt = if *is_a { seg[*idx].0 } else { seg[*idx].1 };
            pos_ang[nt]
        })
        .collect();

    // The deterministic bend axis. See the doc comment: the SVD sign is not
    // reproducible, so it is chosen from the data.
    //
    // `axis_flip` inverts it. That exists ONLY so the parity test can ATTRIBUTE
    // Rust/Python coordinate deviations to this mechanism, by exporting each
    // fixture under both signs and checking that every atom matches Python under
    // one of them — see `tests/export_parity.rs`. It is not a modelling option
    // and no production path sets it.
    let mut axis = oriented_axis(&cloud, &residues_a);
    if axis_flip {
        axis = axis.map(|a| [-a[0], -a[1], -a[2]]);
    }

    let cloud_pos = Positions::from_rows(&cloud);
    let mut best: Option<(f64, f64, f64, Positions, Mat3, Vec3)> = None;
    for &deg in &BEND_GRID {
        let phases: &[f64] = if deg == 0.0 { &[0.0] } else { &PHASE_GRID };
        for &ph in phases {
            let moved = if deg == 0.0 {
                cloud_pos.clone()
            } else {
                bnd::apply_bend(&cloud_pos, deg, BEND_MIN_FRAC, ph, 0.0, axis, bnd::RISE_ANG)?
            };
            let mv: Vec<Vec3> = c1_rows.iter().map(|&i| moved.row(i)).collect();
            let (r, t, rms) = kabsch(&mv, &tgt);
            if best.as_ref().is_none_or(|b| rms < b.0) {
                best = Some((rms, deg, ph, moved, r, t));
            }
        }
    }
    let (rms_bent, deg, ph, moved, r, t) = best.expect("the grid always has the zero-bend entry");
    let cl: Vec<Vec3> = c1_rows.iter().map(|&i| cloud[i]).collect();
    let (_, _, rms_straight) = kabsch(&cl, &tgt);

    let mut out = Placed::new();
    for (row, (is_a, idx, k)) in owner.iter().enumerate() {
        let nt = if *is_a { seg[*idx].0 } else { seg[*idx].1 };
        let w = xform(&r, t, moved.row(row));
        set_atom(out.entry(nt).or_default(), &prime(k), w);
    }
    Ok((
        out,
        Some(StackFit {
            n_bp: n,
            rms_straight,
            rms_bent,
            bend_deg: deg,
            phase_deg: ph,
        }),
    ))
}

/// The bend axis for a stack's atom cloud, with a **reproducible sign**.
///
/// The magnitude is the leading principal direction, exactly as numpy's
/// `svd(Y)[2][0]` gives it; only the sign is decided here, by requiring the axis
/// to point from the first strand-A residue's C1' toward the last. See
/// [`stack_atoms`]'s doc comment for why the SVD's own sign cannot be used.
fn oriented_axis(cloud: &[Vec3], residues_a: &[Residue]) -> Option<Vec3> {
    let (vt, _) = rnatwine_core::linalg::svd_right_centred(cloud);
    let ax = normalized(vt[0], 1e-12)?;
    let (Some(first), Some(last)) = (
        atom(&residues_a[0], "C1*"),
        atom(&residues_a[residues_a.len() - 1], "C1*"),
    ) else {
        return Some(ax);
    };
    let along = sub(*last, *first);
    if dot(ax, along) < 0.0 {
        Some([-ax[0], -ax[1], -ax[2]])
    } else {
        Some(ax)
    }
}

/// Place a hairpin loop by superposing a library motif on the closing pair.
///
/// Python: `io/pdb.py::place_hairpin`. `loop_idx` are the unpaired nucleotides;
/// `close` is the `(i, j)` pair that closes them, which must already be placed.
/// Returns an empty map when no motif of that length exists, the closing pair is
/// absent, or the sanity gate below rejects the placement.
///
/// # Every shared atom, not two C1'
///
/// Two C1' points fix only an axis. Superposing on every atom the motif's
/// closing pair shares with the placed pair (typically 20+) makes the fit well
/// conditioned and tightens the stem->loop bond: Python records, on Origami_6HB, a
/// 2-point-plus-3 fit gave a stem->loop O3'-P of 1.83 A, all shared atoms gets
/// closer to the 1.60 target.
///
/// # The sanity gate
///
/// (The Nanopore_bKL_2_2 counts below are upstream's, not this port's.)
///
/// The fit uses only the closing pair, so nothing stops a motif landing on the
/// wrong SIDE of it — the loop is then internally perfect and in the wrong
/// place, and no backbone rotation can close its bonds afterwards. Python records, on
/// Nanopore_bKL_2_2 before the gate: 112 nucleotides in 35 runs sat more than
/// 4 A from their own relaxed C1' site, up to 11.7 A, producing O3'-P steps of
/// 13 A. If the motif contradicts the relaxed positions, decline and let the
/// caller fall back to per-nucleotide placement.
#[must_use]
pub fn place_hairpin(
    loop_idx: &[usize],
    close: (usize, usize),
    placed: &Placed,
    chains: &BTreeMap<char, Vec<Residue>>,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Placed {
    let n = loop_idx.len();
    let Some(ch) = loop_motif_chain(n) else {
        return Placed::new();
    };
    let (i, j) = close;
    let (Some(pi), Some(pj)) = (placed.get(&i), placed.get(&j)) else {
        return Placed::new();
    };
    if atom(pi, "C1'").is_none() || atom(pj, "C1'").is_none() {
        return Placed::new();
    }
    let Some(mot) = chains.get(&ch) else {
        return Placed::new();
    };
    if mot.len() != n + 2 {
        return Placed::new();
    }

    // Motif residue 0 and -1 are the closing pair; 1..n are the loop.
    let mut src: Vec<Vec3> = Vec::new();
    let mut dst: Vec<Vec3> = Vec::new();
    for (m_res, p) in [(&mot[0], pi), (&mot[mot.len() - 1], pj)] {
        for (at, v) in m_res {
            if let Some(w) = atom(p, at) {
                src.push(*v);
                dst.push(*w);
            }
        }
    }
    if src.len() < 3 {
        return Placed::new();
    }
    let (r, t, _) = kabsch(&src, &dst);

    let mut out = Placed::new();
    for (k, &nt) in loop_idx.iter().enumerate() {
        let mut atoms: Residue = mot[k + 1]
            .iter()
            .map(|(a, v)| (a.clone(), xform(&r, t, *v)))
            .collect();
        // The motif carries ITS OWN sequence (chain T is a GNRA), which need not
        // match the design's loop. Keep the borrowed backbone and substitute the
        // designed base ring: without this, 45 residues per structure came out
        // with a purine ring where the design calls for a pyrimidine — no N1, so
        // no C1'-N1 glycosidic bond in a viewer.
        if let Some(&want) = seq.get(nt) {
            let want = want.to_ascii_uppercase();
            if matches!(want, 'A' | 'C' | 'G' | 'U') {
                if let Some(fixed) = swap_base_ring(&atoms, want, lib) {
                    atoms = fixed;
                }
            }
        }
        out.insert(nt, atoms);
    }

    // The sanity gate; see the doc comment.
    let dev = loop_idx
        .iter()
        .filter_map(|nt| atom(&out[nt], "C1'").map(|c| dist(*c, pos_ang[*nt])))
        .fold(f64::NEG_INFINITY, f64::max);
    if dev.is_finite() && dev > HAIRPIN_MAX_SITE_DEV_ANG {
        return Placed::new();
    }
    out
}

/// Place unpaired nucleotides between two placed neighbours.
///
/// Python: `io/pdb.py::place_linker`. A short inter-stack linker has no library
/// motif and no partner, so there is no duplex to generate. What IS known is the
/// relaxed C1' position for each — the elastic model placed those and they carry
/// the fold's own geometry. So a single monomer is superposed per nucleotide:
/// C1' onto its relaxed site, oriented so O3' points at the next residue's P and
/// P back at the previous residue's O3'.
///
/// This is deliberately **not** a torsion-closing backbone builder. The bond it
/// leaves is reported by [`crate::repair::backbone_defects`], and that residual
/// is what decides whether more is needed.
///
/// # Errors
///
/// Propagates the monomer lookup.
pub fn place_linker(
    idx: &[usize],
    prev_nt: Option<usize>,
    next_nt: Option<usize>,
    pos_ang: &[Vec3],
    seq: &[char],
    placed: &Placed,
    lib: &BTreeMap<char, Residue>,
) -> Result<Placed> {
    let mut out = Placed::new();
    for &nt in idx {
        let base = lib_base(match seq.get(nt) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'A',
        });
        let mono = monomer_primed(lib, base)?;
        let aft = next_nt
            .and_then(|k| placed.get(&k))
            .and_then(|r| atom(r, "P"));
        let bef = prev_nt
            .and_then(|k| placed.get(&k))
            .and_then(|r| atom(r, "O3'"));
        let tgt = pos_ang[nt];

        // Local frame: x toward the downstream neighbour, z from the upstream one.
        let x0 = match (aft, bef) {
            (Some(a), _) => sub(*a, tgt),
            (None, Some(b)) => sub(tgt, *b),
            (None, None) => [1.0, 0.0, 0.0],
        };
        let x = normalized(x0, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let refv = bef.map_or([0.0, 0.0, 1.0], |b| sub(tgt, *b));
        let zr = {
            let d = dot(refv, x);
            [refv[0] - x[0] * d, refv[1] - x[1] * d, refv[2] - x[2] * d]
        };
        let z = normalized(zr, 1e-9).unwrap_or_else(|| cross(x, [0.0, 0.0, 1.0]));
        // Python: `F = np.stack([x, cross(z, x), z])`, i.e. rows.
        let f: Mat3 = [x, cross(z, x), z];

        // The monomer's own O3' direction from C1', to align with x.
        let c1 = *atom(&mono, "C1'").expect("monomer has C1'");
        let o3 = sub(*atom(&mono, "O3'").expect("monomer has O3'"), c1);
        let mx = normalized(o3, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let p = sub(*atom(&mono, "P").expect("monomer has P"), c1);
        let mzr = {
            let d = dot(p, mx);
            [p[0] - mx[0] * d, p[1] - mx[1] * d, p[2] - mx[2] * d]
        };
        let mz = normalized(mzr, 1e-9).unwrap_or_else(|| cross(mx, [0.0, 0.0, 1.0]));
        let fm: Mat3 = [mx, cross(mz, mx), mz];
        // Python: `R = F.T @ Fm`.
        let r = rnatwine_core::linalg::matmul(&rnatwine_core::linalg::transpose(&f), &fm);

        let res: Residue = mono
            .iter()
            .map(|(a, v)| {
                let d = mat_vec(&r, sub(*v, c1));
                (a.clone(), [d[0] + tgt[0], d[1] + tgt[1], d[2] + tgt[2]])
            })
            .collect();
        out.insert(nt, res);
    }
    Ok(out)
}

/// Place 1-2 bp paired runs by INHERITING the base frame of the helix they abut.
///
/// Python: `io/pdb.py::place_short_paired_runs`. Returns `(placed, n_runs)`.
///
/// # The defect this fixes
///
/// `stack_atoms` bails at `n < 2`, so a 1-bp run's nucleotides arrive here
/// unplaced and would otherwise fall through to the linker path, which has no
/// helical frame: the sugar lands roughly right and the base points anywhere. On
/// Rect_norm that is 78 paired nucleotides in 37 short runs, of which 36.9% sit
/// more than 45 deg off their nearest in-stack neighbour's base plane and 35.2%
/// more than 70 deg.
///
/// The per-design counts quoted below are UPSTREAM findings from `io/pdb.py`.
///
/// # Why inherit rather than generate
///
/// A 1-bp run has no axis — no second pair to define rise or twist — so it
/// cannot be its own duplex. But a lone base pair in an origami is not
/// free-floating; it stacks on one of the two helices it sits between. So the
/// frame comes from the nearest already-placed pair and the run is built as a
/// continuation: generate a 2-bp duplex, superpose pair 0 on the donor, carry
/// pair 1 across.
///
/// # The donor must be chosen by DISTANCE, not by index
///
/// These lone pairs sit next to a crossover, so one index-neighbour is ~11.5 A
/// away (across the crossover, a different helix) and the other ~5.1 A (the
/// helix this pair continues). Choosing by index alone picked the far one and
/// the rebuilt nucleotide landed 9.05 A from the coarse trace, which the trace
/// guard then rejected — 68 of 70 runs. The 8.0 A cut separates an ordinary
/// backbone step (5.1-6.0) from a crossover (11.0-11.5) cleanly.
///
/// # Errors
///
/// Propagates the duplex builder.
pub fn place_short_paired_runs(
    case: &RelaxationCase,
    placed: &Placed,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<(Placed, usize)> {
    let mut pairs: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in &case.pairs {
        pairs.insert(a, b);
        pairs.insert(b, a);
    }
    let in_stack: BTreeSet<usize> = placed.keys().copied().collect();
    let todo: Vec<usize> = pairs
        .keys()
        .copied()
        .filter(|i| !in_stack.contains(i) && !in_stack.contains(&pairs[i]))
        .collect();

    // Runs of consecutive indices whose partners also step down by one — i.e. a
    // contiguous paired run, not merely contiguous indices.
    let mut runs: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    for &i in &todo {
        let cont = cur.last().is_some_and(|&p| {
            i == p + 1 && pairs.get(&i).copied() == pairs.get(&p).and_then(|v| v.checked_sub(1))
        });
        if cont {
            cur.push(i);
        } else {
            if !cur.is_empty() {
                runs.push(std::mem::take(&mut cur));
            }
            cur = vec![i];
        }
    }
    if !cur.is_empty() {
        runs.push(cur);
    }

    let mut out = Placed::new();
    let mut n_done = 0usize;
    for run in &runs {
        if run.len() > 2 {
            continue; // a real stack; not this function's job
        }
        let mut donor: Option<usize> = None;
        let mut best_d = 1e9f64;
        for d in 1..=SHORT_RUN_DONOR_WINDOW {
            for j in [run[0].checked_sub(d), Some(run[run.len() - 1] + d)]
                .into_iter()
                .flatten()
            {
                if !placed.contains_key(&j) {
                    continue;
                }
                let Some(&pj) = pairs.get(&j) else { continue };
                if !placed.contains_key(&pj) || j >= pos_ang.len() {
                    continue;
                }
                let near = if j.abs_diff(run[0]) <= j.abs_diff(run[run.len() - 1]) {
                    run[0]
                } else {
                    run[run.len() - 1]
                };
                let sep = dist(pos_ang[j], pos_ang[near]);
                if sep < best_d {
                    best_d = sep;
                    donor = Some(j);
                }
            }
        }
        let (Some(donor), true) = (donor, best_d <= 8.0) else {
            continue;
        };
        let dj = pairs[&donor];
        let (ra, rb) = (&placed[&donor], &placed[&dj]);
        if atom(ra, "C1'").is_none() || atom(rb, "C1'").is_none() {
            continue;
        }

        // A 2-bp ideal duplex: pair 0 goes on the donor, pair 1 becomes the run.
        let sa: String = [donor, run[0]]
            .iter()
            .map(|&i| match seq.get(i) {
                Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
                _ => 'G',
            })
            .collect();
        let (da, db) = build_duplex(lib, &sa)?;
        if da.len() < 2 || db.len() < 2 {
            continue;
        }
        // Python: `ta = [residue_atoms(x) for x in da]` — prime-normalised, and
        // NOT reversed, so `tb[0]` is the 5'-most residue of strand b, which
        // partners the LAST residue of a. Reproduced exactly, including that
        // asymmetry, since the superposition below indexes both at 0.
        let ta: Vec<Residue> = da
            .iter()
            .map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect())
            .collect();
        let tb: Vec<Residue> = db
            .iter()
            .map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect())
            .collect();

        // Superpose template pair 0 (both strands) onto the donor pair. Python
        // iterates SUGAR_ATOMS, so the atom ORDER is the constant's order, not
        // the residue's — and it builds src and dst with two separate
        // comprehensions whose filters differ (`a in ta[0]` vs
        // `a in ta[0] and a in ra`), then bails if the lengths disagree.
        let mut src: Vec<Vec3> = Vec::new();
        let mut dst: Vec<Vec3> = Vec::new();
        for a in crate::residues::SUGAR_ATOMS {
            if let Some(v) = atom(&ta[0], a) {
                src.push(*v);
            }
        }
        for a in crate::residues::SUGAR_ATOMS {
            if let Some(v) = atom(&tb[0], a) {
                src.push(*v);
            }
        }
        for a in crate::residues::SUGAR_ATOMS {
            if atom(&ta[0], a).is_some() {
                if let Some(v) = atom(ra, a) {
                    dst.push(*v);
                }
            }
        }
        for a in crate::residues::SUGAR_ATOMS {
            if atom(&tb[0], a).is_some() {
                if let Some(v) = atom(rb, a) {
                    dst.push(*v);
                }
            }
        }
        if src.len() != dst.len() || src.len() < 3 {
            continue;
        }
        // Python inlines a Kabsch here rather than calling `kabsch`, and applies
        // it as `R @ (v - sc) + dc` — a CENTROID form, not `R @ v + t`. Same map,
        // written the same way so the arithmetic matches.
        let sc = rnatwine_core::linalg::mean(&src);
        let dc = rnatwine_core::linalg::mean(&dst);
        let scen: Vec<Vec3> = src.iter().map(|&v| sub(v, sc)).collect();
        let dcen: Vec<Vec3> = dst.iter().map(|&v| sub(v, dc)).collect();
        let (r, _t, _rms) = kabsch(&scen, &dcen);
        let xf = |atoms: &Residue| -> Residue {
            atoms
                .iter()
                .map(|(k, v)| {
                    let d = mat_vec(&r, sub(*v, sc));
                    (k.clone(), [d[0] + dc[0], d[1] + dc[1], d[2] + dc[2]])
                })
                .collect()
        };

        let cand = [(run[0], xf(&ta[1])), (pairs[&run[0]], xf(&tb[1]))];
        let mut wrote = false;
        for (nt, atoms) in cand {
            if placed.contains_key(&nt) || out.contains_key(&nt) {
                continue;
            }
            if let Some(c) = atom(&atoms, "C1'") {
                if nt < pos_ang.len() && dist(*c, pos_ang[nt]) > 6.0 {
                    continue;
                }
            }
            out.insert(nt, atoms);
            wrote = true;
        }
        if wrote {
            n_done += 1;
        }
    }
    Ok((out, n_done))
}

/// Place single-A loop-outs that cross the major groove.
///
/// Python: `io/pdb.py::place_loop_outs`. These have no partner and a 17.2 A
/// flanking C1' separation. That stretch is taken from the design's own relaxed
/// geometry rather than the library: the only stretched A in the library is
/// chain N residue 12 at 15.1 A, an aptamer residue 2.1 A short of what these
/// sites need. So the nucleotide goes at its RELAXED C1' with its base oriented
/// to bridge its two anchors — the 6-bp stack on one side and the A:A pair on
/// the other. Consecutive loop-outs end up mutually aligned as a consequence,
/// because they derive orientation from the same anchor pair.
///
/// # Errors
///
/// Propagates the monomer lookup.
pub fn place_loop_outs(
    placed: &Placed,
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<Placed> {
    let n = pos_ang.len();
    let mut out = Placed::new();
    for nt in 0..n {
        if placed.contains_key(&nt) {
            continue;
        }
        let (Some(i), j) = (nt.checked_sub(1), nt + 1) else {
            continue;
        };
        if j >= n {
            continue;
        }
        let (Some(pi), Some(pj)) = (placed.get(&i), placed.get(&j)) else {
            continue;
        };
        let (Some(a0), Some(a1)) = (atom(pi, "C1'"), atom(pj, "C1'")) else {
            continue;
        };
        let base = lib_base(match seq.get(nt) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'A',
        });
        let mono = monomer_primed(lib, base)?;

        // Bridge frame: x along anchor-to-anchor, z away from their midpoint
        // toward this nucleotide's own relaxed site, so the base leans out of
        // the groove the way the fold puts it.
        let xv = sub(*a1, *a0);
        let Some(x) = normalized(xv, 1e-9) else {
            continue;
        };
        let mid = [
            0.5 * (a0[0] + a1[0]),
            0.5 * (a0[1] + a1[1]),
            0.5 * (a0[2] + a1[2]),
        ];
        let rad = sub(pos_ang[nt], mid);
        let zr = {
            let d = dot(rad, x);
            [rad[0] - x[0] * d, rad[1] - x[1] * d, rad[2] - x[2] * d]
        };
        let z = normalized(zr, 1e-9).unwrap_or_else(|| cross(x, [0.0, 0.0, 1.0]));
        let f: Mat3 = [x, cross(z, x), z];

        // Monomer frame: x along its own O3'->P span (note the sign: Python
        // writes `mono["O3'"] - mono["P"]` here, the opposite of `place_linker`'s
        // `O3' - C1'`), z from C1' toward the base.
        let o3 = sub(
            *atom(&mono, "O3'").expect("monomer has O3'"),
            *atom(&mono, "P").expect("monomer has P"),
        );
        let mx = normalized(o3, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let gl = if base == 'A' || base == 'G' {
            "N9"
        } else {
            "N1"
        };
        let c1 = *atom(&mono, "C1'").expect("monomer has C1'");
        let bz = sub(*atom(&mono, gl).expect("monomer has its glycosidic N"), c1);
        let mzr = {
            let d = dot(bz, mx);
            [bz[0] - mx[0] * d, bz[1] - mx[1] * d, bz[2] - mx[2] * d]
        };
        let mz = normalized(mzr, 1e-9).unwrap_or_else(|| cross(mx, [0.0, 0.0, 1.0]));
        let fm: Mat3 = [mx, cross(mz, mx), mz];
        let rm = rnatwine_core::linalg::matmul(&rnatwine_core::linalg::transpose(&f), &fm);

        let t = pos_ang[nt];
        out.insert(
            nt,
            mono.iter()
                .map(|(a, v)| {
                    let d = mat_vec(&rm, sub(*v, c1));
                    (a.clone(), [d[0] + t[0], d[1] + t[1], d[2] + t[2]])
                })
                .collect(),
        );
    }
    Ok(out)
}

/// Contiguous runs of the indices in `free`, which must be sorted.
///
/// Python builds this inline three times in `export`; factored out so the three
/// cannot drift.
#[must_use]
pub fn contiguous_runs(free: &[usize]) -> Vec<Vec<usize>> {
    let mut runs: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    for &x in free {
        if cur.last().is_some_and(|&p| x == p + 1) {
            cur.push(x);
        } else {
            if !cur.is_empty() {
                runs.push(std::mem::take(&mut cur));
            }
            cur = vec![x];
        }
    }
    if !cur.is_empty() {
        runs.push(cur);
    }
    runs
}

/// Norm helper used by the placement passes' guards.
#[must_use]
pub fn dev(a: Vec3, b: Vec3) -> f64 {
    norm(sub(a, b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::residues::rnalib;

    #[test]
    fn a_base_ring_swap_keeps_the_sugar_and_lands_the_glycosidic_bond() {
        let lib = rnalib().expect("library");
        // Take a G monomer in prime notation and ask for a U.
        let g: Residue = lib[&'G'].iter().map(|(a, v)| (prime(a), *v)).collect();
        let u = swap_base_ring(&g, 'U', &lib).expect("swap");
        // Sugar untouched, bit for bit.
        for (a, v) in g.iter().filter(|(a, _)| is_sugar(a)) {
            assert_eq!(atom(&u, a), Some(v), "{a} moved");
        }
        // A uracil has N1 and no N9, and C1'-N1 is a real glycosidic bond.
        assert!(atom(&u, "N9").is_none(), "a pyrimidine must not carry N9");
        let b = dist(*atom(&u, "C1'").expect("C1'"), *atom(&u, "N1").expect("N1"));
        assert!(
            (b - 1.47).abs() < 0.05,
            "C1'-N1 glycosidic bond {b:.3} A, want ~1.47"
        );
    }

    #[test]
    fn the_swap_preserves_the_callers_asterisk_notation() {
        let lib = rnalib().expect("library");
        let g = lib[&'G'].clone(); // asterisk form
        let a = swap_base_ring(&g, 'A', &lib).expect("swap");
        assert!(
            uses_asterisk(&a),
            "stack_atoms indexes C1* downstream; returning prime names raises there"
        );
    }

    #[test]
    fn the_hairpin_motifs_are_continuous_and_close_at_the_generators_separation() {
        // The claim in `loop_motif_chain`'s doc comment, asserted rather than
        // stated. Measured against the vendored library on both chains.
        let ch = crate::residues::library_chains(crate::residues::RNA_LIB_FULL_PDB, None)
            .expect("library parses");
        for (c, hi) in [('T', 1.78), ('U', 1.88)] {
            let rows = &ch[&c];
            assert_eq!(
                rows.len(),
                6,
                "chain {c}: a 4-nt loop plus its closing pair"
            );
            let mut lo_b = f64::INFINITY;
            let mut hi_b: f64 = 0.0;
            for w in rows.windows(2) {
                let (Some(o3), Some(p)) = (atom(&w[0], "O3'"), atom(&w[1], "P")) else {
                    panic!("chain {c}: the motif backbone must be continuous");
                };
                let d = dist(*o3, *p);
                lo_b = lo_b.min(d);
                hi_b = hi_b.max(d);
            }
            assert!(
                (lo_b - 1.60).abs() < 0.02 && (hi_b - hi).abs() < 0.02,
                "chain {c}: O3'-P {lo_b:.2}-{hi_b:.2} A"
            );
            let cp = dist(
                *atom(&rows[0], "C1'").expect("C1'"),
                *atom(&rows[5], "C1'").expect("C1'"),
            );
            assert!(
                (cp - 10.84).abs() < 0.01,
                "chain {c}: closing pair C1'-C1' {cp:.2} A, generator gives 10.856"
            );
        }
    }

    #[test]
    fn contiguous_runs_splits_on_a_gap() {
        assert_eq!(
            contiguous_runs(&[3, 4, 5, 9, 10, 40]),
            vec![vec![3, 4, 5], vec![9, 10], vec![40]]
        );
        assert!(contiguous_runs(&[]).is_empty());
    }

    #[test]
    fn the_oriented_axis_sign_follows_the_strand_not_the_svd() {
        let lib = rnalib().expect("library");
        let (a, b) = build_duplex(&lib, "GCGCAUGCAUG").expect("duplex");
        let cloud: Vec<Vec3> = a
            .iter()
            .chain(b.iter().rev())
            .flat_map(|r| r.iter().map(|(_, v)| *v))
            .collect();
        let ax = oriented_axis(&cloud, &a).expect("axis");
        let along = sub(
            *atom(&a[a.len() - 1], "C1*").unwrap(),
            *atom(&a[0], "C1*").unwrap(),
        );
        assert!(
            dot(ax, along) > 0.0,
            "the axis must point 5'->3' along strand A, whatever the SVD returns"
        );
        assert!((norm(ax) - 1.0).abs() < 1e-12);
    }
}
