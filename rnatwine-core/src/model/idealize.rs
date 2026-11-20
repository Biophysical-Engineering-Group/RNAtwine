//! Imported paired regions as ideal A-form helices, applied once when a design is read
//! ([`crate::model::build::CaseInputs::read`]).
//!
//! An imported design carries its source structure's coordinates: a deposit's, or a builder's.
//! Their base-level scatter (rung length sd about 0.05 nm, twist sd about 1.3 deg per step)
//! reads to the axis-bend comb as 5-9 deg/step of curvature, so the axis-bend term drops
//! nearly every window of an imported stem and the stem runs on the truss alone (persistence
//! length about 23 nm against the drawn duplex's 55-56 nm). Here every paired region of the
//! imported coordinates is made a helix and placed on the ideal duplex the drawn designs use
//! ([`crate::model::helixfit::ideal_duplex`]):
//!
//! 1. **Runs.** A cWW run is two or more consecutive stacked canonical pairs `(i, j)`,
//!    `(i + 1, j - 1)` (A-U, G-C, G-U), joined by covalent steps on both strands. The runs are
//!    those of the design's own pairs and those of the pairs the import annotator
//!    ([`crate::io::infer::frame_pairs`], the rule `rnatwine import` reads pairs by) finds on the
//!    imported coordinates and the design does not declare: pseudoknots, and kissing-loop
//!    helices no library template covers. A nucleotide of a declared kissing loop takes part in
//!    no run, so a library loop keeps its own cage and template.
//! 2. **Ownership.** Added runs join the design's pairs, so the build gives them a stem's
//!    terms (rungs, stack, twist, axis bend where the run is long enough for a window). A motif
//!    lock keeps every nucleotide: the ones that lie in a run are caged where the idealization
//!    places them ([`place_lock_sites`]), so the lock still braces the helix ends against the
//!    nucleotides they contact. Every other lock nucleotide keeps its coordinates.
//! 3. **Idealization.** A run whose sites do not already fit the ideal duplex within
//!    [`DRAWN_FIT_RMS_NM`] is placed on it: a run of at most [`WINDOW_BP`] pairs (one helical
//!    turn) as one rigid ideal duplex; a longer run through every [`WINDOW_BP`]-pair window, each
//!    pair's frame the weighted mean of the frames its windows give it (rotations averaged as
//!    quaternions, triangular weights peaking at the window centre). Base-level scatter goes; a
//!    bend at the scale of a turn and above stays, spread over about a turn. Each pair is placed
//!    whole from its frame, its orientations (`a1`, `a3`) set as pyFuRNAce draws them.
//! 4. **Tails.** A connector site that is a single-stranded tail, running from the end of a
//!    run straight out to its strand's end, is placed on the ideal continuation of that run
//!    ([`place_tail`]): a duplex join pairs it into a helix stacked on the run, and a tail
//!    left where the structure had it sits off the idealized run's axis and bends the join.
//!
//! Only nucleotides with imported coordinates are read: every nucleotide of a design with an
//! import manifest (`<stem>.import.toml`), and the nucleotides of a pyFuRNAce blueprint's
//! cells that carry an import's tag. A run with none of them is left alone, so a design drawn
//! in pyFuRNAce is unchanged by construction.
//!
//! Long-form notes: docs/pdb_import.md ("Imported helices").

use std::collections::{BTreeSet, HashSet};

use crate::geom::{dot, norm, sub, Vec3};
use crate::io::elastic_build::Configuration;
use crate::io::pyfurnace_json::Export;
use crate::linalg::{add, mat_vec, matmul, rigid_fit, scale, Mat3};
use crate::model::helixfit::{ideal_duplex, HelixParams};
use crate::units::OXU_TO_NM;

/// A run whose sites fit the ideal duplex within this, nm, is already ideal and is kept as
/// drawn. pyFuRNAce draws stems to about 1e-4 nm of it; imported stems sit 0.03-0.2 nm off.
pub const DRAWN_FIT_RMS_NM: f64 = 0.005;

/// Window of the piecewise fit, base pairs: one helical turn at 32.73 deg/bp. A run this long
/// or shorter is one rigid duplex; a longer one keeps its bends at the scale of a turn.
pub const WINDOW_BP: usize = 11;

/// Shortest run that is a helix, base pairs.
pub const MIN_RUN_BP: usize = 2;

/// End pairs of a run that a tail's continuation is fitted on (fewer on a shorter run).
pub const TAIL_FIT_BP: usize = 3;

/// A run the annotator found on the imported coordinates that the design does not declare.
#[derive(Debug, Clone, PartialEq)]
pub struct AddedRun {
    /// Its pairs, outermost first.
    pub pairs: Vec<(usize, usize)>,
    /// It crosses one of the design's pairs (a pseudoknot) rather than nesting with them.
    pub crossing: bool,
}

/// What [`apply`] did to one design.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct IdealizeReport {
    /// Nucleotides with imported coordinates.
    pub imported_nt: usize,
    /// cWW runs with at least one imported nucleotide: the design's and the added ones.
    pub runs: usize,
    /// Of [`Self::runs`], the ones placed on the ideal duplex.
    pub runs_idealized: usize,
    /// Of [`Self::runs`], the ones already within [`DRAWN_FIT_RMS_NM`], kept as read.
    pub runs_kept: usize,
    /// Nucleotides the idealization moved.
    pub nt_moved: usize,
    /// Their rms displacement, nm.
    pub moved_rms_nm: f64,
    /// Their largest displacement, nm.
    pub moved_max_nm: f64,
    /// Largest whole-run ideal-fit residual over the idealized runs, nm.
    pub worst_fit_rms_nm: f64,
    /// Runs the annotator added.
    pub added: Vec<AddedRun>,
    /// Motif-lock nucleotides that lie in a run, ascending: kept in their lock, caged at their
    /// idealized positions.
    pub lock_on_helix: Vec<usize>,
    /// Connector sites placed on the ideal continuation of the run they leave, `(first, last)`,
    /// and the largest displacement of their nucleotides, nm.
    pub tails: Vec<(usize, usize)>,
    pub tail_moved_max_nm: f64,
    /// Imported lock nucleotides, nucleotides of added runs and the nucleotides of imported
    /// natural junctions, ascending: a junction at one keeps the geometry the import gave it
    /// ([`crate::model::build::CaseInputs::junction_kept`]).
    pub junction_kept: Vec<usize>,
}

impl IdealizeReport {
    /// One line for the run report, or `None` when there is nothing imported.
    #[must_use]
    pub fn line(&self) -> Option<String> {
        if self.imported_nt == 0 {
            return None;
        }
        let pk = self.added.iter().filter(|a| a.crossing).count();
        let added: Vec<String> = self
            .added
            .iter()
            .map(|a| {
                let (f, r) = (a.pairs[0], a.pairs[a.pairs.len() - 1]);
                format!("{}-{}/{}-{}", f.0, r.0, r.1, f.1)
            })
            .collect();
        Some(format!(
            "imported helices: {} cWW run(s) on {} imported nt; {} added by the annotator ({} crossing{}); \
             {} idealized ({} nt moved, rms {:.3} nm, max {:.3} nm; worst run fit {:.3} nm), {} within {} nm kept; \
             {} motif-lock nt caged at their idealized positions{}",
            self.runs,
            self.imported_nt,
            self.added.len(),
            pk,
            if added.is_empty() { String::new() } else { format!(": {}", added.join(", ")) },
            self.runs_idealized,
            self.nt_moved,
            self.moved_rms_nm,
            self.moved_max_nm,
            self.worst_fit_rms_nm,
            self.runs_kept,
            DRAWN_FIT_RMS_NM,
            self.lock_on_helix.len(),
            if self.tails.is_empty() {
                String::new()
            } else {
                let sites: Vec<String> =
                    self.tails.iter().map(|&(a, b)| format!("{a}-{b}")).collect();
                format!(
                    "; {} single-stranded connector tail(s) placed on their helix's ideal \
                     continuation ({}; moved up to {:.3} nm)",
                    self.tails.len(),
                    sites.join(", "),
                    self.tail_moved_max_nm
                )
            },
        ))
    }
}

/// A-U, G-C or G-U, either order, case-insensitive.
#[must_use]
pub fn canonical(a: char, b: char) -> bool {
    matches!(
        (a.to_ascii_uppercase(), b.to_ascii_uppercase()),
        ('A', 'U') | ('U', 'A') | ('G', 'C') | ('C', 'G') | ('G', 'U') | ('U', 'G')
    )
}

/// The cWW runs of `pairs`: canonical pairs grouped into helices across covalent steps
/// ([`crate::io::infer::helices`]), each at least `min_bp` long, outermost pair first.
/// `linked[i]`: a covalent step joins `i` to `i + 1`.
#[must_use]
pub fn cww_runs(
    pairs: &[(usize, usize)],
    seq: &[char],
    linked: &[bool],
    min_bp: usize,
) -> Vec<Vec<(usize, usize)>> {
    let canon: Vec<(usize, usize)> = pairs
        .iter()
        .map(|&(i, j)| (i.min(j), i.max(j)))
        .filter(|&(i, j)| j < seq.len() && canonical(seq[i], seq[j]))
        .collect();
    crate::io::infer::helices(&canon, linked).into_iter().filter(|h| h.len() >= min_bp).collect()
}

/// The pairs the import annotator reads off `conf`, kept where both nucleotides are imported.
#[must_use]
pub fn annotate(
    conf: &Configuration,
    seq: &[char],
    linked: &[bool],
    imported: &[bool],
) -> Vec<(usize, usize)> {
    let site: Vec<Vec3> = conf.pos_nm().rows().collect();
    let a1: Vec<Vec3> = conf.a1.rows().collect();
    crate::io::infer::frame_pairs(&site, &a1, seq, linked)
        .into_iter()
        .filter(|&(i, j)| imported.get(i) == Some(&true) && imported.get(j) == Some(&true))
        .collect()
}

/// Annotated runs the design lacks: every pair's two nucleotides unpaired in the design and
/// outside `excluded` (declared kissing-loop halves); at least [`MIN_RUN_BP`] long.
#[must_use]
pub fn added_runs(
    design_pairs: &[(usize, usize)],
    annotated: &[(usize, usize)],
    excluded: &HashSet<usize>,
    seq: &[char],
    linked: &[bool],
) -> Vec<AddedRun> {
    let paired: HashSet<usize> = design_pairs.iter().flat_map(|&(i, j)| [i, j]).collect();
    let free: Vec<(usize, usize)> = annotated
        .iter()
        .copied()
        .filter(|&(i, j)| ![i, j].iter().any(|x| paired.contains(x) || excluded.contains(x)))
        .collect();
    cww_runs(&free, seq, linked, MIN_RUN_BP)
        .into_iter()
        .map(|run| {
            let crossing = run.iter().any(|&(i, j)| {
                design_pairs.iter().any(|&(a, b)| {
                    let (k, l) = (a.min(b), a.max(b));
                    (i < k && k < j && j < l) || (k < i && i < l && l < j)
                })
            });
            AddedRun { pairs: run, crossing }
        })
        .collect()
}

fn rotz(t: f64) -> Mat3 {
    let (s, c) = t.sin_cos();
    [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]
}

/// Unit quaternion `(w, x, y, z)` of a proper rotation.
fn quat(r: &Mat3) -> [f64; 4] {
    let t = r[0][0] + r[1][1] + r[2][2];
    if t > 0.0 {
        let s = 2.0 * (t + 1.0).sqrt();
        return [
            0.25 * s,
            (r[2][1] - r[1][2]) / s,
            (r[0][2] - r[2][0]) / s,
            (r[1][0] - r[0][1]) / s,
        ];
    }
    let i = if r[0][0] >= r[1][1] && r[0][0] >= r[2][2] {
        0
    } else if r[1][1] >= r[2][2] {
        1
    } else {
        2
    };
    match i {
        0 => {
            let s = 2.0 * (1.0 + r[0][0] - r[1][1] - r[2][2]).sqrt();
            [(r[2][1] - r[1][2]) / s, 0.25 * s, (r[0][1] + r[1][0]) / s, (r[0][2] + r[2][0]) / s]
        }
        1 => {
            let s = 2.0 * (1.0 + r[1][1] - r[0][0] - r[2][2]).sqrt();
            [(r[0][2] - r[2][0]) / s, (r[0][1] + r[1][0]) / s, 0.25 * s, (r[1][2] + r[2][1]) / s]
        }
        _ => {
            let s = 2.0 * (1.0 + r[2][2] - r[0][0] - r[1][1]).sqrt();
            [(r[1][0] - r[0][1]) / s, (r[0][2] + r[2][0]) / s, (r[1][2] + r[2][1]) / s, 0.25 * s]
        }
    }
}

/// Rotation of a quaternion, normalised first.
fn rot_of(q: [f64; 4]) -> Mat3 {
    let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
    let [w, x, y, z] = q.map(|v| v / n);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
        [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
        [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// Rigid fit of the ideal duplex onto one run's sites (nm): `(rotation, translation, rms)`.
/// `swap`: the run's forward strand sits on the ideal duplex's second strand.
fn fit_run(
    pos: &[Vec3],
    run: &[(usize, usize)],
    p: HelixParams,
    swap: bool,
) -> Option<(Mat3, Vec3, f64)> {
    let (a, b) = ideal_duplex(run.len(), p).ok()?;
    let src: Vec<Vec3> = if swap {
        b.iter().chain(a.iter()).copied().collect()
    } else {
        a.iter().chain(b.iter()).copied().collect()
    };
    let dst: Vec<Vec3> =
        run.iter().map(|&(i, _)| pos[i]).chain(run.iter().map(|&(_, j)| pos[j])).collect();
    Some(rigid_fit(&src, &dst))
}

/// One placed nucleotide: `(index, site nm, a1, a3)`.
pub type Placed = (usize, Vec3, Vec3, Vec3);

/// Where one run's nucleotides go: `(index, site nm, a1, a3)` for each, and the whole-run fit
/// residual, nm. `None` when the run already fits within [`DRAWN_FIT_RMS_NM`].
#[must_use]
pub fn place_run(
    pos: &[Vec3],
    run: &[(usize, usize)],
    p: HelixParams,
) -> Option<(Vec<Placed>, f64)> {
    place_run_min(pos, run, p, DRAWN_FIT_RMS_NM)
}

/// [`place_run`] with the kept-as-drawn bound `min_rms` (nm) in place of [`DRAWN_FIT_RMS_NM`].
fn place_run_min(
    pos: &[Vec3],
    run: &[(usize, usize)],
    p: HelixParams,
    min_rms: f64,
) -> Option<(Vec<Placed>, f64)> {
    let n = run.len();
    let plain = fit_run(pos, run, p, false)?;
    let swapped = fit_run(pos, run, p, true)?;
    let swap = swapped.2 < plain.2;
    let rms = if swap { swapped.2 } else { plain.2 };
    if rms <= min_rms {
        return None;
    }
    let (a0, b0) = {
        let (a, b) = ideal_duplex(1, p).ok()?;
        (a[0], b[0])
    };
    let (sa, sb) = if swap { (b0, a0) } else { (a0, b0) };
    let tw = p.twist_deg.to_radians();
    let windows: Vec<(usize, usize)> = if n <= WINDOW_BP {
        vec![(0, n)]
    } else {
        (0..=n - WINDOW_BP).map(|s| (s, s + WINDOW_BP)).collect()
    };
    let single = windows.len() == 1;
    // Per pair: (weight, quaternion, origin).
    let mut frames: Vec<Vec<(f64, [f64; 4], Vec3)>> = vec![Vec::new(); n];
    for &(lo, hi) in &windows {
        let (r, t, _) = fit_run(pos, &run[lo..hi], p, swap)?;
        let w = hi - lo;
        for m in 0..w {
            let wt = if single {
                1.0
            } else {
                w as f64 / 2.0 + 0.5 - (m as f64 - (w as f64 - 1.0) / 2.0).abs()
            };
            let rm = matmul(&r, &rotz(m as f64 * tw));
            let om = add(mat_vec(&r, [0.0, 0.0, m as f64 * p.rise]), t);
            frames[lo + m].push((wt, quat(&rm), om));
        }
    }
    let unit = |v: Vec3| scale(v, 1.0 / norm(v));
    let mut out = Vec::with_capacity(2 * n);
    for (k, &(i, j)) in run.iter().enumerate() {
        let f = &frames[k];
        let q0 = f[0].1;
        let mut q = [0.0; 4];
        let mut o = [0.0; 3];
        let mut ws = 0.0;
        for &(wt, qk, ok) in f {
            let sgn = if (0..4).map(|c| qk[c] * q0[c]).sum::<f64>() >= 0.0 { 1.0 } else { -1.0 };
            for c in 0..4 {
                q[c] += wt * sgn * qk[c];
            }
            o = add(o, scale(ok, wt));
            ws += wt;
        }
        let r = rot_of(q);
        let o = scale(o, 1.0 / ws);
        let (pi, pj) = (add(o, mat_vec(&r, sa)), add(o, mat_vec(&r, sb)));
        let axis = [r[0][2], r[1][2], r[2][2]];
        // As pyFuRNAce draws a pair: a1 toward the partner; a3 the axis direction opposite the
        // nucleotide's own 5'->3' run along the helix, made perpendicular to a1.
        let a1i = unit(sub(pj, pi));
        let a1j = scale(a1i, -1.0);
        let perp = |d: Vec3, a1: Vec3| unit(sub(d, scale(a1, dot(d, a1))));
        let a3i = perp(scale(axis, -1.0), a1i);
        let a3j = perp(axis, a1j);
        out.push((i, pi, a1i, a3i));
        out.push((j, pj, a1j, a3j));
    }
    Some((out, rms))
}

/// One nucleotide of a placed tail: `(index, site nm, orientations)`; `None` keeps the
/// nucleotide's own `a1` and `a3`.
pub type PlacedTail = (usize, Vec3, Option<(Vec3, Vec3)>);

/// Where connector site `site` (`(first, last)`) goes when it is a single-stranded tail: it
/// follows (or precedes) the end pair of one of `runs` on its own strand and runs out to the
/// strand's end without pairing again (`paired` by nucleotide, `linked[i]` the covalent step
/// `i -> i + 1`). Its nucleotides take the sites and orientations that strand would have were
/// the run to go on: the ideal duplex fitted on the run's last [`TAIL_FIT_BP`] pairs at `pos`
/// (nm) and continued one pair per nucleotide. The strand's remaining nucleotides beyond the
/// site (a flap) move with the site's far end, unturned. `None` for any other site.
#[must_use]
pub fn place_tail(
    pos: &[Vec3],
    runs: &[Vec<(usize, usize)>],
    site: (usize, usize),
    linked: &[bool],
    paired: &[bool],
    p: HelixParams,
) -> Option<Vec<PlacedTail>> {
    let (a, b) = site;
    let n = pos.len();
    if a > b || b >= n || (a..=b).any(|x| paired[x]) {
        return None;
    }
    let step = |i: usize| linked.get(i).copied().unwrap_or(false);
    // The strand's end on the far side of the site, and whether it gets there unpaired.
    let mut end3 = b;
    while end3 + 1 < n && step(end3) {
        end3 += 1;
    }
    let mut end5 = a;
    while end5 > 0 && step(end5 - 1) {
        end5 -= 1;
    }
    let out3 = a > 0 && step(a - 1) && paired[a - 1] && (b + 1..=end3).all(|x| !paired[x]);
    let out5 = b + 1 < n && step(b) && paired[b + 1] && (end5..a).all(|x| !paired[x]);
    if out3 == out5 {
        return None;
    }
    // The run's end pairs, the tail's strand first and ascending, as a run lists its pairs.
    let anchor = if out3 { a - 1 } else { b + 1 };
    let run = runs.iter().find(|r| r.iter().any(|&(i, j)| i == anchor || j == anchor))?;
    let k = TAIL_FIT_BP.min(run.len());
    let flip = |q: &[(usize, usize)]| q.iter().rev().map(|&(i, j)| (j, i)).collect::<Vec<_>>();
    let last = run.len() - 1;
    let ends: Vec<(usize, usize)> = match (out3, anchor) {
        (true, x) if x == run[last].0 => run[last + 1 - k..].to_vec(),
        (true, x) if x == run[0].1 => flip(&run[..k]),
        (false, x) if x == run[0].0 => run[..k].to_vec(),
        (false, x) if x == run[last].1 => flip(&run[last + 1 - k..]),
        _ => return None,
    };
    let plain = fit_run(pos, &ends, p, false)?;
    let swapped = fit_run(pos, &ends, p, true)?;
    let swap = swapped.2 < plain.2;
    let (r, t, _) = if swap { swapped } else { plain };
    let (a0, b0) = {
        let (x, y) = ideal_duplex(1, p).ok()?;
        (x[0], y[0])
    };
    let (own, other) = if swap { (b0, a0) } else { (a0, b0) };
    let tw = p.twist_deg.to_radians();
    let axis = [r[0][2], r[1][2], r[2][2]];
    let unit = |v: Vec3| scale(v, 1.0 / norm(v));
    // Pair `q` of the fitted duplex, counted from the first of `ends`: the tail's strand and
    // the partner it would have.
    let at = |q: f64, s: Vec3| {
        add(mat_vec(&r, add(mat_vec(&rotz(q * tw), s), [0.0, 0.0, q * p.rise])), t)
    };
    let m = b - a + 1;
    let mut out: Vec<PlacedTail> = Vec::with_capacity(m);
    for d in 0..m {
        let (g, q) = if out3 { (a + d, (k + d) as f64) } else { (b - d, -1.0 - d as f64) };
        let (x, y) = (at(q, own), at(q, other));
        let a1 = unit(sub(y, x));
        let down = scale(axis, -1.0);
        let a3 = unit(sub(down, scale(a1, dot(down, a1))));
        out.push((g, x, Some((a1, a3))));
    }
    let (far, flap) = if out3 { (b, b + 1..end3 + 1) } else { (a, end5..a) };
    let moved = out.iter().find(|w| w.0 == far).map(|w| sub(w.1, pos[far]))?;
    out.extend(flap.map(|g| (g, add(pos[g], moved), None)));
    Some(out)
}

/// Nucleotides with imported coordinates: all of them when the design has an import manifest,
/// else those of the blueprint cells that carry an import's tag.
#[must_use]
pub fn imported_nucleotides(n: usize, has_manifest: bool, export: Option<&Export>) -> Vec<bool> {
    let mut v = vec![has_manifest; n];
    if !has_manifest {
        if let Some(e) = export {
            for &g in &e.carried_nt {
                if let Some(x) = v.get_mut(g) {
                    *x = true;
                }
            }
        }
    }
    v
}

/// Put every lock nucleotide of `export` that is in `nts` at its position in `pos`, nm (a
/// measured cell, or a drawn cell the exporter could not infer a pairing for: the cells a
/// motif lock cages). The lock keeps all its sites and pairs, so its cage is measured on the
/// helices as placed. A drawn stem cell is no lock and is left as read. Returns the
/// nucleotides placed, ascending.
pub fn place_lock_sites(export: &mut Export, nts: &BTreeSet<usize>, pos: &[Vec3]) -> Vec<usize> {
    let mut placed: BTreeSet<usize> = BTreeSet::new();
    for cell in export.cells.iter_mut().filter(|c| c.measured || !c.autopairing) {
        for (x, &g) in cell.coords_nm.iter_mut().zip(&cell.sites) {
            if nts.contains(&g) {
                *x = pos[g];
                placed.insert(g);
            }
        }
    }
    placed.into_iter().collect()
}

/// The imported nucleotides of the design's natural junctions
/// ([`crate::solve::natural::unpaired_multiloops`]: three or more stems around unpaired
/// nucleotides): the closing pairs and the unpaired nucleotides. The structure shaped such a
/// junction, so its crossover steps keep their built length whether or not a lock holds it.
/// Kissing-loop pairs (`kl_nt`) are no stems.
#[must_use]
pub fn natural_junction_nts(
    n: usize,
    pairs: &[(usize, usize)],
    kl_nt: &HashSet<usize>,
    imported: &[bool],
) -> BTreeSet<usize> {
    let stems: Vec<(usize, usize)> = pairs
        .iter()
        .map(|&(i, j)| (i.min(j), i.max(j)))
        .filter(|&(i, j)| !kl_nt.contains(&i) && !kl_nt.contains(&j))
        .collect();
    crate::solve::natural::unpaired_multiloops(n, &stems)
        .into_iter()
        .flat_map(|l| l.closing.into_iter().flat_map(|(i, j)| [i, j]).chain(l.unpaired))
        .filter(|&g| g < n && imported.get(g).copied().unwrap_or(false))
        .collect()
}

/// Make every imported paired region a helix and place it on the ideal duplex, in place: the
/// configuration's positions and orientations, the design's pairs (added runs appended), and
/// the export's locks (run nucleotides caged where they are placed). Deterministic. Does
/// nothing to a design with no imported nucleotides.
///
/// `seq` is the design's sequence by nucleotide; when its length does not match the
/// configuration, nothing is annotated (the design's own pairs are still idealized).
#[allow(clippy::too_many_arguments)]
pub fn apply(
    conf: &mut Configuration,
    pairs: &mut Vec<(usize, usize)>,
    export: Option<&mut Export>,
    kl_nt: &HashSet<usize>,
    sites: &[(usize, usize)],
    seq: &[char],
    linked: &[bool],
    imported: &[bool],
) -> IdealizeReport {
    let mut rep = IdealizeReport {
        imported_nt: imported.iter().filter(|&&x| x).count(),
        ..Default::default()
    };
    if rep.imported_nt == 0 {
        return rep;
    }
    let n = conf.n();
    let seq_ok = seq.len() == n;
    // Runs touching a declared kissing loop's halves are its template's, not a helix's.
    let design: Vec<(usize, usize)> = pairs
        .iter()
        .map(|&(i, j)| (i.min(j), i.max(j)))
        .filter(|&(i, j)| !kl_nt.contains(&i) && !kl_nt.contains(&j))
        .collect();
    if seq_ok {
        let ann = annotate(conf, seq, linked, imported);
        rep.added = added_runs(&design, &ann, kl_nt, seq, linked);
    }
    let blank: Vec<char> = vec!['N'; n];
    let s: &[char] = if seq_ok { seq } else { &blank };
    let mut runs: Vec<Vec<(usize, usize)>> = if seq_ok {
        cww_runs(&design, s, linked, MIN_RUN_BP)
    } else {
        crate::io::infer::helices(&design, linked)
            .into_iter()
            .filter(|h| h.len() >= MIN_RUN_BP)
            .collect()
    };
    runs.extend(rep.added.iter().map(|a| a.pairs.clone()));
    runs.retain(|r| r.iter().any(|&(i, j)| imported[i] || imported[j]));
    runs.sort();
    rep.runs = runs.len();
    for a in &rep.added {
        pairs.extend(a.pairs.iter().copied());
    }
    let helix_nt: BTreeSet<usize> =
        runs.iter().flat_map(|r| r.iter().flat_map(|&(i, j)| [i, j])).collect();
    let pos: Vec<Vec3> = conf.pos_nm().rows().collect();
    let p = HelixParams::default();
    let (mut ss, mut nm) = (0.0, 0usize);
    for run in &runs {
        let Some((placed, rms)) = place_run(&pos, run, p) else {
            rep.runs_kept += 1;
            continue;
        };
        rep.runs_idealized += 1;
        rep.worst_fit_rms_nm = rep.worst_fit_rms_nm.max(rms);
        for (g, x, a1, a3) in placed {
            let d = norm(sub(x, pos[g]));
            ss += d * d;
            nm += 1;
            rep.moved_max_nm = rep.moved_max_nm.max(d);
            conf.com.set_row(g, scale(x, 1.0 / OXU_TO_NM));
            conf.a1.set_row(g, a1);
            conf.a3.set_row(g, a3);
        }
    }
    // Connector tails, on the runs as placed. A lock's nucleotides stay where the lock has
    // them, and a nucleotide of a whole kissing loop counts as paired.
    let in_site = |x: usize| sites.iter().any(|&(a, b)| (a..=b).contains(&x));
    let mut paired = vec![false; n];
    for &(i, j) in pairs.iter() {
        paired[i] = true;
        paired[j] = true;
    }
    for &x in kl_nt.iter().filter(|&&x| x < n && !in_site(x)) {
        paired[x] = true;
    }
    let locked: BTreeSet<usize> = export
        .as_deref()
        .map(|e| {
            let cells = e.cells.iter().filter(|c| c.measured || !c.autopairing);
            cells.flat_map(|c| c.sites.iter().copied()).collect()
        })
        .unwrap_or_default();
    for &site in sites {
        let now: Vec<Vec3> = conf.pos_nm().rows().collect();
        let Some(tail) = place_tail(&now, &runs, site, linked, &paired, p) else { continue };
        if tail.iter().any(|&(g, _, _)| !imported[g] || locked.contains(&g)) {
            continue;
        }
        for (g, x, turned) in tail {
            rep.tail_moved_max_nm = rep.tail_moved_max_nm.max(norm(sub(x, now[g])));
            conf.com.set_row(g, scale(x, 1.0 / OXU_TO_NM));
            if let Some((a1, a3)) = turned {
                conf.a1.set_row(g, a1);
                conf.a3.set_row(g, a3);
            }
        }
        rep.tails.push(site);
    }
    if let Some(e) = export {
        let placed: Vec<Vec3> = conf.pos_nm().rows().collect();
        rep.lock_on_helix = place_lock_sites(e, &helix_nt, &placed);
    }
    let mut kept: BTreeSet<usize> =
        locked.iter().copied().filter(|&g| g < n && imported[g]).collect();
    kept.extend(rep.added.iter().flat_map(|a| a.pairs.iter().flat_map(|&(i, j)| [i, j])));
    kept.extend(natural_junction_nts(n, pairs, kl_nt, imported));
    rep.junction_kept = kept.into_iter().collect();
    rep.nt_moved = nm;
    rep.moved_rms_nm = if nm > 0 { (ss / nm as f64).sqrt() } else { 0.0 };
    rep
}

#[cfg(test)]
#[path = "../tests/model_idealize.rs"]
mod tests;
