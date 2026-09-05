//! Residue placement: helical stacks, hairpins, linkers, short paired runs.
//!
//! These passes run in a fixed order inside [`crate::export::export`] and each
//! is allowed to claim only nucleotides no earlier pass took.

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

/// Ideal O3'(i)-P(i+1) bond, Angstrom.
///
/// The acceptance test for any exported chain.
pub const O3P_IDEAL_ANG: f64 = 1.60;

/// Longest stack, in base pairs, that [`crate::export::export`] fits as ONE bent arc.
///
/// Above this it's cut into `ceil(len / 11)` pieces; a single arc can't follow a bend past that, and the grid search fails **silently** otherwise.
pub const STACK_ARC_MAX_BP: usize = 11;

/// A hairpin motif whose placed C1' sites land further than this from the relaxed coordinates is rejected.
///
/// 8.0 Å catches wrong-side-of-closing-pair placements only; good hairpins can sit 5-6 Å away, so don't lower this to "tighten" the export.
pub const HAIRPIN_MAX_SITE_DEV_ANG: f64 = 8.0;

/// How far, in nucleotide index, to look for a donor stack when orienting a
/// short paired run.
pub const SHORT_RUN_DONOR_WINDOW: usize = 4;

/// Hairpin-loop motif chain, by loop length.
///
/// Chain T is `AGAAAU` (GNRA tetraloop), chain U is `AUUCGU` (UUCG); each includes its closing base pair.
#[must_use]
pub fn loop_motif_chain(n: usize) -> Option<char> {
    match n {
        4 => Some('T'),
        _ => None,
    }
}

/// The bend magnitudes [`stack_atoms`] grid-searches.
pub const BEND_GRID: [f64; 6] = [0.0, 5.0, 10.0, 20.0, 30.0, 45.0];

/// The bend phases.
pub const PHASE_GRID: [f64; 8] = [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0];

/// `min_frac` handed to `apply_bend`.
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
/// Returns `None` if the swap cannot be done, so the caller keeps what it had.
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

    // The sugar keeps the RESIDUE's atom order and the ring follows in LIBRARY
    // order.
    let mut out: Residue =
        resp.iter().filter(|(a, _)| is_sugar(a)).map(|(a, v)| (a.clone(), *v)).collect();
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
/// Bend axis sign follows `oriented_axis`; propagates the duplex builder and `apply_bend` errors.
pub fn stack_atoms(
    seg: &[(usize, usize)],
    pos_ang: &[Vec3],
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
    axis_flip: bool,
) -> Result<(Placed, Option<StackFit>)> {
    let n = seg.len();
    if n < 2 {
        // One base pair defines no rise or twist. `place_short_paired_runs`
        // exists to catch these.
        return Ok((Placed::new(), None));
    }

    // Sequence for strand a; anything not ACGU becomes G.
    let sa: String = seg
        .iter()
        .map(|&(i, _)| match seq.get(i) {
            Some(&c) if matches!(c, 'A' | 'C' | 'G' | 'U') => c,
            _ => 'G',
        })
        .collect();
    let (residues_a, residues_b) = build_duplex(lib, &sa)?;
    let mut resb: Vec<Residue> = residues_b.into_iter().rev().collect(); // index k == pair k

    // Substitute b's designed base where it isn't a's WC complement (non-canonical pairs).
    let sa_chars: Vec<char> = sa.chars().collect();
    for (k, &(_ia, ib)) in seg.iter().enumerate() {
        let Some(&want) = seq.get(ib) else { continue };
        if !matches!(want, 'A' | 'C' | 'G' | 'U') {
            continue;
        }
        if crate::residues::rna_comp(sa_chars[k]) == Some(want) {
            continue;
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
    let c1_rows: Vec<usize> =
        owner.iter().enumerate().filter(|(_, (_, _, k))| k == "C1*").map(|(i, _)| i).collect();
    let tgt: Vec<Vec3> = c1_rows
        .iter()
        .map(|&i| {
            let (is_a, idx, _) = &owner[i];
            let nt = if *is_a { seg[*idx].0 } else { seg[*idx].1 };
            pos_ang[nt]
        })
        .collect();

    // Deterministic bend axis (see `stack_atoms`); `axis_flip` inverts it for parity tests only, never in production.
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
    Ok((out, Some(StackFit { n_bp: n, rms_straight, rms_bent, bend_deg: deg, phase_deg: ph })))
}

/// The bend axis for a stack's atom cloud, with a **reproducible sign**.
///
/// Magnitude is the leading SVD direction; sign is fixed by pointing from the first strand-A C1' toward the last (the SVD's own sign is arbitrary).
fn oriented_axis(cloud: &[Vec3], residues_a: &[Residue]) -> Option<Vec3> {
    let (vt, _) = rnatwine_core::linalg::svd_right_centred(cloud);
    let ax = normalized(vt[0], 1e-12)?;
    let (Some(first), Some(last)) =
        (atom(&residues_a[0], "C1*"), atom(&residues_a[residues_a.len() - 1], "C1*"))
    else {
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
/// Returns an empty map when no motif exists for the loop length, the closing pair is absent, or a sanity gate rejects a motif on the wrong side.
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
        let mut atoms: Residue =
            mot[k + 1].iter().map(|(a, v)| (a.clone(), xform(&r, t, *v))).collect();
        // Motif carries its own sequence; keep its backbone but substitute the designed base ring.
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
/// Superposes one monomer per nucleotide on its relaxed C1' site, oriented toward the neighbours' P/O3'; not a torsion-closing builder (see [`crate::repair::backbone_defects`]).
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
        let aft = next_nt.and_then(|k| placed.get(&k)).and_then(|r| atom(r, "P"));
        let bef = prev_nt.and_then(|k| placed.get(&k)).and_then(|r| atom(r, "O3'"));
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
        // Rows: x, cross(z, x), z.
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
        // R maps the monomer frame onto the target frame.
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

/// Place 1-2 bp paired runs by inheriting the base frame of the helix they abut.
///
/// A lone pair has no axis of its own, so the donor pair is chosen by distance (8.0 Å cutoff) from already-placed pairs, not by index, since the index-nearest pair can be across a crossover.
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
            for j in [run[0].checked_sub(d), Some(run[run.len() - 1] + d)].into_iter().flatten() {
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
        // `tb[0]` is the 5'-most residue of strand b, which partners the LAST
        // residue of a. Not reversed; the superposition below indexes both at 0.
        let ta: Vec<Residue> =
            da.iter().map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect()).collect();
        let tb: Vec<Residue> =
            db.iter().map(|r| r.iter().map(|(a, v)| (prime(a), *v)).collect()).collect();

        // Superpose template pair 0 onto the donor pair; atoms missing in either are dropped, not zeroed.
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
        // Applied in CENTROID form (`R @ (v - sc) + dc`), not `R @ v + t`.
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
/// Each has no partner; it's placed at its relaxed C1' site, oriented to bridge its flanking stack and A:A pair anchors (17.2 Å apart).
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

        // Bridge frame: x along anchor-to-anchor, z toward this nucleotide's relaxed site (leans out of the groove).
        let xv = sub(*a1, *a0);
        let Some(x) = normalized(xv, 1e-9) else {
            continue;
        };
        let mid = [0.5 * (a0[0] + a1[0]), 0.5 * (a0[1] + a1[1]), 0.5 * (a0[2] + a1[2])];
        let rad = sub(pos_ang[nt], mid);
        let zr = {
            let d = dot(rad, x);
            [rad[0] - x[0] * d, rad[1] - x[1] * d, rad[2] - x[2] * d]
        };
        let z = normalized(zr, 1e-9).unwrap_or_else(|| cross(x, [0.0, 0.0, 1.0]));
        let f: Mat3 = [x, cross(z, x), z];

        // Monomer frame: x along its own O3'->P span (sign is opposite of
        // `place_linker`'s O3' - C1'), z from C1' toward the base.
        let o3 = sub(
            *atom(&mono, "O3'").expect("monomer has O3'"),
            *atom(&mono, "P").expect("monomer has P"),
        );
        let mx = normalized(o3, 1e-9).unwrap_or([1.0, 0.0, 0.0]);
        let gl = if base == 'A' || base == 'G' { "N9" } else { "N1" };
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
#[path = "tests/place.rs"]
mod tests;
