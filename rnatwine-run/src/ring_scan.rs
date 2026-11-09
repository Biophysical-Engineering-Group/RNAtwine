//! `ring-scan`: one join layout relaxed as a ring and as an open chain at each of several
//! sizes, and the closure strain of each ring, the energy closing its last join costs.
//!
//! Open chains are floppy, so each chain is relaxed from several starts and the lowest kept:
//! its own placement, the relaxed ring opened at each join, and chains cut from the relaxed
//! rings one copy larger and smaller ([`scan`]). The table gives the start kept and the
//! spread. The chains' energies are fitted to `n * mu + b`, and closure against the fit is a
//! second column. Each ring is the best of the ring-start search's starts.
//!
//! Long-form notes: docs/assembly.md

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rnatwine_core::config::Flags;
use rnatwine_core::geom::{dot, sub, Positions, Vec3};
use rnatwine_core::linalg::{add, mat_vec, mean, normalized, scale};
use rnatwine_core::model::assembly::{
    start_overlap, CopyLayout, WALK_CLEAR_MAX_NM, WALK_CLEAR_STEP_NM,
};
use rnatwine_core::model::AssemblySpec;

use crate::assembly_ui::{infer, Layout, Topology};
use crate::runfile::RunFile;
use crate::session::{solve_blocking_assembled, DesignFiles, RingStart, Solved};

/// Thermal energy at 37 °C, pN·nm: the unit closure strain is also given in.
pub const KT_PN_NM: f64 = 4.28;

/// `"3-8"`, `"3,5,7"` or `"4"` as the sizes it names, ascending; every size at least 2.
///
/// # Errors
/// For anything else, or a size below 2.
pub fn parse_sizes(s: &str) -> Result<Vec<usize>> {
    let mut out = Vec::new();
    for part in s.split(',').map(str::trim).filter(|p| !p.is_empty()) {
        if let Some((a, b)) = part.split_once('-') {
            let (a, b): (usize, usize) = (
                a.trim().parse().with_context(|| format!("--sizes {s:?}: {a:?}"))?,
                b.trim().parse().with_context(|| format!("--sizes {s:?}: {b:?}"))?,
            );
            if a > b {
                bail!("--sizes {s:?}: {a}-{b} runs backwards");
            }
            out.extend(a..=b);
        } else {
            out.push(part.parse().with_context(|| format!("--sizes {s:?}: {part:?}"))?);
        }
    }
    out.sort_unstable();
    out.dedup();
    if out.is_empty() {
        bail!("--sizes {s:?} names no size");
    }
    if out[0] < 2 {
        bail!("--sizes {s:?}: a ring has at least two copies");
    }
    Ok(out)
}

/// The ring and the open chain of `n` copies with `spec`'s join layout: which sites join, and
/// each one's partner on the next copy, read off `spec` (a ring or a chain of any size).
///
/// # Errors
/// When `spec` is not a ring or chain the layout controls reproduce (a strip, a lattice,
/// branching or irregular joins), which has no ring of another size to build.
pub fn ring_and_chain(spec: &AssemblySpec, n: usize) -> Result<(AssemblySpec, AssemblySpec)> {
    let Some(l) = infer(spec).filter(|l| l.topology != Topology::Strip) else {
        bail!(
            "ring-scan needs an [assembly] whose joins are a ring or a chain, each copy joining \
             the next through the same sites, each site always the same way round; this one is \
             not (a strip, a lattice, or a join list the ring and chain layouts do not \
             reproduce)"
        );
    };
    let make = |topology| {
        Layout { copies: n, topology, ..l.clone() }
            .to_spec()
            .context("a layout of two or more copies")
    };
    Ok((make(Topology::Ring)?, make(Topology::Chain)?))
}

/// One relaxed start of a size's chain: where it started, and its final energy, pN·nm.
#[derive(Debug, Clone, PartialEq)]
pub struct ChainStart {
    /// `own` (the chain's own placement); `ring` or `ring@k` (the relaxed ring of this size
    /// opened at its closing join, or with copy `k` made the chain's first); `ring+1` or
    /// `ring+1@k` (the chain cut from the relaxed ring one copy larger, from its copy `k`);
    /// `ring-1` or `ring-1@k` (the relaxed ring one copy smaller, opened so, with one copy more
    /// walked on at its end).
    pub from: String,
    pub energy: f64,
}

/// The ring starts whose final energies tie with the lowest
/// ([`crate::session::RING_START_TIE_PN_NM`]), in search order; empty when no two tie.
fn starts_tied(start_energies: &[Option<f64>; 4]) -> Vec<&'static str> {
    let Some(lowest) = start_energies.iter().flatten().copied().min_by(f64::total_cmp) else {
        return Vec::new();
    };
    let tied: Vec<&'static str> = RING_STARTS
        .iter()
        .zip(start_energies)
        .filter(|(_, e)| e.is_some_and(|e| e - lowest <= crate::session::RING_START_TIE_PN_NM))
        .map(|(k, _)| k.as_str())
        .collect();
    if tied.len() > 1 {
        tied
    } else {
        Vec::new()
    }
}

/// One size's ring, its chain from every start, and the closure strain between them.
#[derive(Debug, Clone)]
pub struct ScanRow {
    pub size: usize,
    pub ring_energy: f64,
    pub ring_termination: String,
    pub ring_formed: (usize, usize),
    pub ring_clashes: usize,
    /// The ring start kept (`session::RingStart`), or `"flags"` when the flags name one start
    /// and no search ran.
    pub ring_start: &'static str,
    /// The ring's final energy from each start, in [`RING_STARTS`] order; `None` for a start
    /// not relaxed.
    pub start_energies: [Option<f64>; 4],
    /// The join fit's belt radius and the chord radius at this size, nm, when there was a belt.
    pub radii_nm: Option<(f64, f64)>,
    /// The lowest of [`Self::chain_starts`].
    pub chain_energy: f64,
    pub chain_termination: String,
    pub chain_formed: (usize, usize),
    /// The chain from its own placement.
    pub chain_own_energy: f64,
    /// Which start gave [`Self::chain_energy`] ([`ChainStart::from`]).
    pub chain_from: String,
    /// Every chain start relaxed, own placement first.
    pub chain_starts: Vec<ChainStart>,
    /// `E_ring - E_chain`, pN·nm: what closing the last join costs.
    pub closure_pn_nm: f64,
    /// The fitted chain at this size, `n * mu + b` ([`ChainFit`]); `None` before the fit, or
    /// with fewer than two sizes.
    pub chain_fit_pn_nm: Option<f64>,
    pub wall_s: f64,
}

impl ScanRow {
    /// [`Self::closure_pn_nm`] per copy, pN·nm.
    #[must_use]
    pub fn closure_per_copy(&self) -> f64 {
        self.closure_pn_nm / self.size as f64
    }

    /// [`Self::closure_pn_nm`] in kT ([`KT_PN_NM`]).
    #[must_use]
    pub fn closure_kt(&self) -> f64 {
        self.closure_pn_nm / KT_PN_NM
    }

    /// Highest less lowest final energy among the chain starts, pN·nm: how far one start
    /// alone could have put the chain from its lowest.
    #[must_use]
    pub fn chain_spread(&self) -> f64 {
        let e = self.chain_starts.iter().map(|c| c.energy);
        e.clone().fold(f64::NEG_INFINITY, f64::max) - e.fold(f64::INFINITY, f64::min)
    }

    /// `E_chain - (n * mu + b)`, pN·nm, once fitted.
    #[must_use]
    pub fn chain_fit_residual(&self) -> Option<f64> {
        self.chain_fit_pn_nm.map(|f| self.chain_energy - f)
    }

    /// Why [`Self::closure_pn_nm`] is not a closure strain, as short codes: `negative` (the
    /// ring relaxed below its own chain), `spread` (the chain's starts spread more than the
    /// closure), `fit_negative` (the closure against the fitted chain is negative). Empty when
    /// none applies.
    #[must_use]
    pub fn closure_flags(&self) -> Vec<&'static str> {
        let mut out = Vec::new();
        if self.closure_pn_nm < 0.0 {
            out.push("negative");
        }
        if self.chain_spread() > self.closure_pn_nm.abs() {
            out.push("spread");
        }
        if self.closure_fit_pn_nm().is_some_and(|c| c < 0.0) {
            out.push("fit_negative");
        }
        out
    }

    /// The ring starts tied with the kept one ([`crate::session::RING_START_TIE_PN_NM`]), in
    /// search order, as table words; empty when no two tie.
    #[must_use]
    pub fn ring_starts_tied(&self) -> Vec<&'static str> {
        starts_tied(&self.start_energies)
    }

    /// `E_ring - (n * mu + b)`, pN·nm: closure against the fitted chain, once fitted.
    #[must_use]
    pub fn closure_fit_pn_nm(&self) -> Option<f64> {
        self.chain_fit_pn_nm.map(|f| self.ring_energy - f)
    }
}

/// The straight line `E_chain = n * mu + b` through the chains' energies, least squares.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChainFit {
    /// pN·nm per copy.
    pub mu: f64,
    /// pN·nm.
    pub b: f64,
}

impl ChainFit {
    /// `n * mu + b`.
    #[must_use]
    pub fn at(&self, n: usize) -> f64 {
        n as f64 * self.mu + self.b
    }
}

/// [`ChainFit`] through `(size, E_chain)` points; `None` with fewer than two sizes.
#[must_use]
pub fn fit_chain(points: &[(usize, f64)]) -> Option<ChainFit> {
    if points.len() < 2 {
        return None;
    }
    let m = points.len() as f64;
    let mx = points.iter().map(|p| p.0 as f64).sum::<f64>() / m;
    let my = points.iter().map(|p| p.1).sum::<f64>() / m;
    let sxx: f64 = points.iter().map(|p| (p.0 as f64 - mx).powi(2)).sum();
    let sxy: f64 = points.iter().map(|p| (p.0 as f64 - mx) * (p.1 - my)).sum();
    (sxx > 0.0).then(|| {
        let mu = sxy / sxx;
        ChainFit { mu, b: my - mu * mx }
    })
}

/// The ring-start search's starts, in the order [`ScanRow::start_energies`] lists them.
pub const RING_STARTS: [RingStart; 4] =
    [RingStart::BeltFit, RingStart::BeltChord, RingStart::Ring, RingStart::Bent];

/// Copies `first, first + 1, ...` (`take` of them, around a ring of `m`) of `pos`, whose copies
/// are `copy_nt` rows each, as a chain's copies `0, 1, ...`.
#[must_use]
pub fn chain_from_ring(
    pos: &Positions,
    m: usize,
    copy_nt: usize,
    first: usize,
    take: usize,
) -> Positions {
    let rows: Vec<Vec3> = (0..take)
        .flat_map(|c| {
            let k = (first + c) % m;
            (k * copy_nt..(k + 1) * copy_nt).map(|i| pos.row(i))
        })
        .collect();
    Positions::from_rows(&rows)
}

/// `chain` (copies of `copy_nt` rows) with one copy more on its end, carried by the pose that
/// takes its second-to-last copy onto its last, so its join to the last copy is seated as theirs
/// is. A copy that then overlaps an earlier one (`overlaps`, nucleotide pairs) is moved along
/// that pose's screw axis, away from the copies it overlaps, by the least multiple of
/// [`WALK_CLEAR_STEP_NM`] up to [`WALK_CLEAR_MAX_NM`] that clears it, or the fewest pairs when
/// none does: the placement walk's start clearance. Returns the start and the distance moved,
/// nm.
pub fn walk_one_more(
    chain: &Positions,
    copy_nt: usize,
    overlaps: impl Fn(&Positions) -> usize,
) -> (Positions, f64) {
    let m = chain.len() / copy_nt;
    let block = |c: usize| -> Vec<Vec3> {
        (c * copy_nt..(c + 1) * copy_nt).map(|i| chain.row(i)).collect()
    };
    let (last, before) = (block(m - 1), block(m - 2));
    let (r, t) = rnatwine_core::linalg::rigid_align(&before, &last);
    let carried: Vec<Vec3> = last.iter().map(|&p| add(mat_vec(&r, p), t)).collect();
    let axis = rotation_axis(&r).unwrap_or_else(|| {
        normalized(sub(mean(&carried), mean(&last)), 1e-12).unwrap_or([0.0, 0.0, 1.0])
    });
    // Away from the copies it lands on: the side of the axis its centroid lies on from theirs.
    let earlier: Vec<Vec3> = (0..m * copy_nt).map(|i| chain.row(i)).collect();
    let toward = sub(mean(&carried), mean(&earlier[..copy_nt]));
    let axis = if dot(toward, axis) < 0.0 { scale(axis, -1.0) } else { axis };
    let at = |d: f64| -> Positions {
        let mut rows = earlier.clone();
        rows.extend(carried.iter().map(|&p| add(p, scale(axis, d))));
        Positions::from_rows(&rows)
    };
    let steps = (WALK_CLEAR_MAX_NM / WALK_CLEAR_STEP_NM).round() as usize;
    let mut best = (overlaps(&at(0.0)), 0.0);
    if best.0 > 0 {
        for k in 1..=steps {
            let d = k as f64 * WALK_CLEAR_STEP_NM;
            let n = overlaps(&at(d));
            if n < best.0 {
                best = (n, d);
            }
            if n == 0 {
                break;
            }
        }
    }
    (at(best.1), best.1)
}

/// The unit axis a rotation turns about; `None` for no turn.
fn rotation_axis(r: &[[f64; 3]; 3]) -> Option<Vec3> {
    let skew = [r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1]];
    if let Some(u) = normalized(skew, 1e-9) {
        return Some(u);
    }
    if r[0][0] + r[1][1] + r[2][2] > 3.0 - 1e-9 {
        return None;
    }
    // A half turn: the axis is the longest column of R + I.
    let mut best: Option<Vec3> = None;
    for j in 0..3 {
        let mut c = [r[0][j], r[1][j], r[2][j]];
        c[j] += 1.0;
        if best.is_none_or(|b| dot(c, c) > dot(b, b)) {
            best = Some(c);
        }
    }
    best.and_then(|c| normalized(c, 1e-9))
}

/// The lowest of `starts` (the first of equals), as its index.
#[must_use]
pub fn lowest(starts: &[ChainStart]) -> usize {
    let mut best = 0;
    for (i, c) in starts.iter().enumerate() {
        if c.energy < starts[best].energy {
            best = i;
        }
    }
    best
}

/// Relax the ring of every size in `sizes`, then each size's chain from every start, keeping
/// the lowest, and fit the chains' energies to a line; `on_row` is called as each size ends.
///
/// The chain starts are its own placement, the relaxed ring of its size opened at each join,
/// the chain cut from the relaxed ring one copy larger at each copy, and the relaxed ring one
/// copy smaller opened so with one copy walked on ([`walk_one_more`]). A ring whose copies are
/// alike (`session::copies_alike`) gives one start of each kind, which stands for all; a ring
/// one copy larger or smaller is used where `sizes` holds it.
///
/// # Errors
/// As [`ring_and_chain`] and the relaxes.
pub fn scan(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    sizes: &[usize],
    mut on_row: impl FnMut(&ScanRow),
) -> Result<Vec<ScanRow>> {
    let flags = &scan_flags(flags, spec)?;
    let relax = |s: &AssemblySpec, start: Option<&Positions>| -> Result<Solved> {
        solve_blocking_assembled(files, flags, reference, Some(s), start, None)?
            .context("a relax without wiring cannot be cancelled")
    };
    // Every ring first: a chain also starts from the rings one copy larger and smaller.
    let mut rings: BTreeMap<usize, (Solved, f64)> = BTreeMap::new();
    for &n in sizes {
        let t0 = std::time::Instant::now();
        let (ring, _) = ring_and_chain(spec, n)?;
        let r = relax(&ring, None)?;
        rings.insert(n, (r, t0.elapsed().as_secs_f64()));
    }
    let ring_pos: BTreeMap<usize, &Positions> =
        rings.iter().map(|(n, (r, _))| (*n, &r.pos)).collect();
    let mut out = Vec::new();
    for &n in sizes {
        let t0 = std::time::Instant::now();
        let (_, chain) = ring_and_chain(spec, n)?;
        let (r, ring_s) = &rings[&n];
        let (starts, solved) = relax_chain(&relax, reference, &chain, n, &ring_pos)?;
        let best = lowest(&starts);
        let c = &solved[best];
        let starts_ring = r.ring_starts.as_ref();
        let row = ScanRow {
            size: n,
            ring_energy: r.energy,
            ring_termination: r.report.termination_label(),
            ring_formed: (r.report.kl_formed_n(), r.report.kl_total()),
            ring_clashes: r.report.n_clashes_045,
            ring_start: starts_ring.map_or("flags", |t| t.kept.as_str()),
            start_energies: RING_STARTS.map(|k| {
                starts_ring
                    .and_then(|t| t.tried.iter().find(|(s, _)| *s == k).and_then(|(_, e)| *e))
            }),
            radii_nm: starts_ring.and_then(|t| t.radii_nm),
            chain_energy: c.energy,
            chain_termination: c.report.termination_label(),
            chain_formed: (c.report.kl_formed_n(), c.report.kl_total()),
            chain_own_energy: starts[0].energy,
            chain_from: starts[best].from.clone(),
            closure_pn_nm: r.energy - c.energy,
            chain_starts: starts,
            chain_fit_pn_nm: None,
            wall_s: ring_s + t0.elapsed().as_secs_f64(),
        };
        on_row(&row);
        out.push(row);
    }
    if let Some(fit) = fit_chain(&out.iter().map(|r| (r.size, r.chain_energy)).collect::<Vec<_>>())
    {
        for r in &mut out {
            r.chain_fit_pn_nm = Some(fit.at(r.size));
        }
    }
    Ok(out)
}

/// A size's chain relaxed from every start, own placement first: its own placement; the
/// relaxed ring of its size opened at each join; the chain cut from the relaxed ring one copy
/// larger at each copy; the relaxed ring one copy smaller opened so, with one copy walked on
/// ([`walk_one_more`]); each ring start where `rings` holds that ring. A ring whose copies are
/// alike (`session::copies_alike`) gives one start of each kind, which stands for all.
///
/// With a `save_starts` directory set ([`crate::session::StartSettings`]), each ring start's
/// relaxed chain is saved there as `chain<n>_<from>.rtrun`.
fn relax_chain(
    relax: &dyn Fn(&AssemblySpec, Option<&Positions>) -> Result<Solved>,
    reference: Option<&(PathBuf, PathBuf)>,
    chain: &AssemblySpec,
    n: usize,
    rings: &BTreeMap<usize, &Positions>,
) -> Result<(Vec<ChainStart>, Vec<Solved>)> {
    let own = relax(chain, None)?;
    let l = own.case.assembly.as_ref().and_then(|a| a.layout.uniform_len()).unwrap_or(0);
    let mut starts = vec![ChainStart { from: "own".into(), energy: own.energy }];
    let mut solved = vec![own];
    // Each start a ring gives: its copies taken from `first`, every copy unless alike.
    let firsts = |p: &Positions, m: usize| -> Vec<usize> {
        if crate::session::copies_alike(p, m, l) {
            vec![0]
        } else {
            (0..m).collect()
        }
    };
    let label = |kind: &str, first: usize, alike: bool| {
        if alike {
            kind.to_string()
        } else {
            format!("{kind}@{first}")
        }
    };
    let mut tried: Vec<(String, Positions)> = Vec::new();
    if let Some(r) = rings.get(&n) {
        let f = firsts(r, n);
        let alike = f.len() == 1;
        for &k in &f {
            tried.push((label("ring", k, alike), chain_from_ring(r, n, l, k, n)));
        }
    }
    if let Some(big) = rings.get(&(n + 1)) {
        let f = firsts(big, n + 1);
        let alike = f.len() == 1;
        for &k in &f {
            tried.push((label("ring+1", k, alike), chain_from_ring(big, n + 1, l, k, n)));
        }
    }
    if let Some(small) = rings.get(&(n - 1)).filter(|_| n > 2) {
        let (pairs, halves) = (
            &solved[0].case.pairs,
            solved[0].case.assembly.as_ref().map(|a| a.join_halves.clone()).unwrap_or_default(),
        );
        let overlaps = |p: &Positions| -> usize {
            start_overlap(p, pairs, &CopyLayout::uniform(n, l), &halves)
                .iter()
                .filter(|((a, b), _)| *a == n - 1 || *b == n - 1)
                .map(|o| o.1)
                .sum()
        };
        let f = firsts(small, n - 1);
        let alike = f.len() == 1;
        for &k in &f {
            let opened = chain_from_ring(small, n - 1, l, k, n - 1);
            tried.push((label("ring-1", k, alike), walk_one_more(&opened, l, overlaps).0));
        }
    }
    for (from, start) in tried {
        let c = relax(chain, Some(&start))?;
        crate::session::save_start(&c, reference, &format!("chain{n}_{from}"))?;
        starts.push(ChainStart { from, energy: c.energy });
        solved.push(c);
    }
    Ok((starts, solved))
}

/// The flags every scan relax runs under, and the check that the config's copies are one design.
fn scan_flags(flags: &Flags, spec: &AssemblySpec) -> Result<Flags> {
    if spec.has_copy_designs() {
        bail!(
            "ring-scan relaxes rings of one design at every size, and the config cuts copies \
             from designs of their own ([[assembly.copy]] design)"
        );
    }
    // The scan reports energies, never the per-copy strain, so its relaxes skip the strain's
    // reference solves (`assembly_strain_report`), which place nothing.
    Ok(Flags { assembly_strain_report: false, ..flags.clone() })
}

/// The run file a ring of `n` copies is saved to by [`scan_rings`] and read from by
/// [`scan_chains`], in their directory.
#[must_use]
pub fn ring_run_path(dir: &Path, n: usize) -> PathBuf {
    dir.join(format!("ring{n}.rtrun"))
}

/// One size's ring relaxed alone, the first of a scan in two phases: the ring columns of a
/// [`ScanRow`].
#[derive(Debug, Clone)]
pub struct RingRow {
    pub size: usize,
    pub energy: f64,
    pub termination: String,
    pub formed: (usize, usize),
    pub clashes: usize,
    pub ring_start: &'static str,
    pub start_energies: [Option<f64>; 4],
    pub radii_nm: Option<(f64, f64)>,
    pub wall_s: f64,
    /// Stacked steps whose handedness changed from the build, of the stacked steps: a gate
    /// (any flip is a failure).
    pub flipped: (usize, usize),
}

/// One size's chain relaxed alone, the second phase: the chain columns of a [`ScanRow`].
#[derive(Debug, Clone)]
pub struct ChainRow {
    pub size: usize,
    pub energy: f64,
    pub termination: String,
    pub formed: (usize, usize),
    pub own_energy: f64,
    pub from: String,
    pub starts: Vec<ChainStart>,
    pub wall_s: f64,
}

/// The first phase of a scan in two: each size's ring relaxed as [`scan`] relaxes it and, with
/// `save_dir`, saved there ([`ring_run_path`]) for the second phase's chain starts.
///
/// # Errors
/// As [`ring_and_chain`], the relaxes and writing the run files.
pub fn scan_rings(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    sizes: &[usize],
    save_dir: Option<&Path>,
    mut on_row: impl FnMut(&RingRow),
) -> Result<Vec<RingRow>> {
    let flags = &scan_flags(flags, spec)?;
    let mut out = Vec::new();
    for &n in sizes {
        let t0 = std::time::Instant::now();
        let (ring, _) = ring_and_chain(spec, n)?;
        let r = solve_blocking_assembled(files, flags, reference, Some(&ring), None, None)?
            .context("a relax without wiring cannot be cancelled")?;
        if let Some(d) = save_dir {
            std::fs::create_dir_all(d).with_context(|| format!("creating {}", d.display()))?;
            r.to_runfile(reference.cloned()).save(ring_run_path(d, n))?;
        }
        let starts_ring = r.ring_starts.as_ref();
        let row = RingRow {
            size: n,
            energy: r.energy,
            termination: r.report.termination_label(),
            formed: (r.report.kl_formed_n(), r.report.kl_total()),
            clashes: r.report.n_clashes_045,
            ring_start: starts_ring.map_or("flags", |t| t.kept.as_str()),
            start_energies: RING_STARTS.map(|k| {
                starts_ring
                    .and_then(|t| t.tried.iter().find(|(s, _)| *s == k).and_then(|(_, e)| *e))
            }),
            radii_nm: starts_ring.and_then(|t| t.radii_nm),
            wall_s: t0.elapsed().as_secs_f64(),
            flipped: (r.report.steps.flipped.len(), r.report.steps.n_steps),
        };
        on_row(&row);
        out.push(row);
    }
    Ok(out)
}

/// The second phase: each size's chain relaxed from every start [`scan`] gives it, the ring
/// starts read from the first phase's run files in `ring_dir` ([`ring_run_path`]): its own
/// size's ring, which must be there, and the rings one copy larger and smaller where they are
/// (a size at the scan's edge has none beyond it, as in a scan of all sizes at once).
///
/// # Errors
/// As [`ring_and_chain`] and the relaxes; a missing run file of the chain's own size.
pub fn scan_chains(
    files: &DesignFiles,
    flags: &Flags,
    reference: Option<&(PathBuf, PathBuf)>,
    spec: &AssemblySpec,
    sizes: &[usize],
    ring_dir: &Path,
    mut on_row: impl FnMut(&ChainRow),
) -> Result<Vec<ChainRow>> {
    let flags = &scan_flags(flags, spec)?;
    let relax = |s: &AssemblySpec, start: Option<&Positions>| -> Result<Solved> {
        solve_blocking_assembled(files, flags, reference, Some(s), start, None)?
            .context("a relax without wiring cannot be cancelled")
    };
    let mut out = Vec::new();
    for &n in sizes {
        let t0 = std::time::Instant::now();
        let mut loaded: BTreeMap<usize, Positions> = BTreeMap::new();
        for m in [n - 1, n, n + 1] {
            let p = ring_run_path(ring_dir, m);
            if p.exists() {
                loaded.insert(m, RunFile::load(&p)?.pos);
            } else if m == n {
                bail!("no ring of {n} copies to start the chain from: {} is missing", p.display());
            }
        }
        let rings: BTreeMap<usize, &Positions> = loaded.iter().map(|(m, p)| (*m, p)).collect();
        let (_, chain) = ring_and_chain(spec, n)?;
        let (starts, solved) = relax_chain(&relax, reference, &chain, n, &rings)?;
        let best = lowest(&starts);
        let c = &solved[best];
        let row = ChainRow {
            size: n,
            energy: c.energy,
            termination: c.report.termination_label(),
            formed: (c.report.kl_formed_n(), c.report.kl_total()),
            own_energy: starts[0].energy,
            from: starts[best].from.clone(),
            starts,
            wall_s: t0.elapsed().as_secs_f64(),
        };
        on_row(&row);
        out.push(row);
    }
    Ok(out)
}

/// The first phase's rows as CSV: [`csv`]'s ring columns, by the same names, and the ring's wall.
#[must_use]
pub fn ring_csv(rows: &[RingRow]) -> String {
    let mut s = String::from(
        "size,ring_energy_pn_nm,ring_termination,ring_kl_formed,ring_kl_total,ring_hard_clashes,\
         ring_start,ring_belt_fit_pn_nm,ring_belt_chord_pn_nm,ring_axis_pn_nm,belt_fit_radius_nm,\
         belt_chord_radius_nm,ring_starts_tied,ring_bent_belt_pn_nm,ring_wall_s\n",
    );
    let opt = |v: Option<f64>, d: usize| v.map_or(String::new(), |x| format!("{x:.d$}"));
    for r in rows {
        s.push_str(&format!(
            "{},{:.6},{},{},{},{},{},{},{},{},{},{},{},{},{:.2}\n",
            r.size,
            r.energy,
            r.termination,
            r.formed.0,
            r.formed.1,
            r.clashes,
            r.ring_start,
            opt(r.start_energies[0], 6),
            opt(r.start_energies[1], 6),
            opt(r.start_energies[2], 6),
            opt(r.radii_nm.map(|x| x.0), 4),
            opt(r.radii_nm.map(|x| x.1), 4),
            starts_tied(&r.start_energies).join(";"),
            opt(r.start_energies[3], 6),
            r.wall_s
        ));
    }
    s
}

/// The second phase's rows as CSV: [`csv`]'s chain columns, by the same names, and the chain's
/// wall.
#[must_use]
pub fn chain_csv(rows: &[ChainRow]) -> String {
    let mut s = String::from(
        "size,chain_energy_pn_nm,chain_from,chain_termination,chain_kl_formed,chain_kl_total,\
         chain_own_energy_pn_nm,chain_starts,chain_start_spread_pn_nm,chain_start_energies,\
         chain_wall_s\n",
    );
    for r in rows {
        let e = r.starts.iter().map(|c| c.energy);
        let spread = e.clone().fold(f64::NEG_INFINITY, f64::max) - e.fold(f64::INFINITY, f64::min);
        let energies: Vec<String> =
            r.starts.iter().map(|c| format!("{}={:.6}", c.from, c.energy)).collect();
        s.push_str(&format!(
            "{},{:.6},{},{},{},{},{:.6},{},{:.6},{},{:.2}\n",
            r.size,
            r.energy,
            r.from,
            r.termination,
            r.formed.0,
            r.formed.1,
            r.own_energy,
            r.starts.len(),
            spread,
            energies.join(";"),
            r.wall_s
        ));
    }
    s
}

/// The fit [`scan`] made of `rows`, read back off them; `None` with fewer than two sizes.
#[must_use]
pub fn fit_of(rows: &[ScanRow]) -> Option<ChainFit> {
    fit_chain(&rows.iter().map(|r| (r.size, r.chain_energy)).collect::<Vec<_>>())
}

/// The table's header and one line per row.
#[must_use]
pub fn table(rows: &[ScanRow]) -> Vec<String> {
    let mut out = vec![format!(
        "{:>4}  {:>12} {:<10} {:>7} {:>4} {:<10}  {:>12} {:<8} {:<10} {:>7} {:>12}  {:>10} {:>9} {:>8}  {:>8} {:>3}  {:>7}",
        "size",
        "E ring",
        "term",
        "KL",
        "hc",
        "start",
        "E chain",
        "from",
        "term",
        "KL",
        "E chain own",
        "closure",
        "per copy",
        "kT",
        "spread",
        "n",
        "wall s"
    )];
    for r in rows {
        out.push(format!(
            "{:>4}  {:>12.3} {:<10} {:>7} {:>4} {:<10}  {:>12.3} {:<8} {:<10} {:>7} {:>12.3}  {:>10.2} {:>9.2} {:>8.1}  {:>8.2} {:>3}  {:>7.1}",
            r.size,
            r.ring_energy,
            r.ring_termination,
            format!("{}/{}", r.ring_formed.0, r.ring_formed.1),
            r.ring_clashes,
            r.ring_start,
            r.chain_energy,
            r.chain_from,
            r.chain_termination,
            format!("{}/{}", r.chain_formed.0, r.chain_formed.1),
            r.chain_own_energy,
            r.closure_pn_nm,
            r.closure_per_copy(),
            r.closure_kt(),
            r.chain_spread(),
            r.chain_starts.len(),
            r.wall_s
        ));
    }
    out
}

/// The chain fit and the closure against it beside the closure against each size's own chain:
/// a heading line, the column header, one line per row. Empty with fewer than two sizes.
#[must_use]
pub fn fit_table(rows: &[ScanRow]) -> Vec<String> {
    let Some(fit) = fit_of(rows) else { return Vec::new() };
    let mut out = vec![
        format!(
            "chain fit         E_chain = n * mu + b over {} sizes: mu = {:.3} pN·nm per copy, b = {:.3} pN·nm",
            rows.len(),
            fit.mu,
            fit.b
        ),
        format!(
            "{:>4}  {:>12} {:>12} {:>10}  {:>10} {:>8}  {:>11} {:>8}",
            "size", "E chain", "fit", "residual", "closure", "kT", "closure fit", "kT"
        ),
    ];
    for r in rows {
        let f = fit.at(r.size);
        out.push(format!(
            "{:>4}  {:>12.3} {:>12.3} {:>10.2}  {:>10.2} {:>8.1}  {:>11.2} {:>8.1}",
            r.size,
            r.chain_energy,
            f,
            r.chain_energy - f,
            r.closure_pn_nm,
            r.closure_kt(),
            r.ring_energy - f,
            (r.ring_energy - f) / KT_PN_NM
        ));
    }
    out
}

/// One line per row whose closure is not a closure strain ([`ScanRow::closure_flags`]), and
/// per row whose ring starts tied ([`ScanRow::ring_starts_tied`]); empty when none.
#[must_use]
pub fn warnings(rows: &[ScanRow]) -> Vec<String> {
    let mut out = Vec::new();
    for r in rows {
        let n = r.size;
        for f in r.closure_flags() {
            out.push(match f {
                "negative" => format!(
                    "size {n}: the closure {:.2} pN·nm is negative: the ring relaxed below its own \
                     open chain, so no chain start reached the chain's lowest fold, and the \
                     closure is not a strain",
                    r.closure_pn_nm
                ),
                "spread" => format!(
                    "size {n}: the chain's {} starts spread {:.2} pN·nm, more than the closure's \
                     {:.2}: which start the chain is kept from moves the closure by more than its \
                     size, so the closure is not meaningful",
                    r.chain_starts.len(),
                    r.chain_spread(),
                    r.closure_pn_nm.abs()
                ),
                _ => format!(
                    "size {n}: the closure against the fitted chain, {:.2} pN·nm, is negative",
                    r.closure_fit_pn_nm().unwrap_or(f64::NAN)
                ),
            });
        }
        let tied = r.ring_starts_tied();
        if !tied.is_empty() {
            out.push(format!(
                "size {n}: ring starts {} are tied (final energies within {:.2} pN·nm, 0.1 kT); \
                 the {} was kept as the first in search order",
                tied.join(", "),
                crate::session::RING_START_TIE_PN_NM,
                r.ring_start
            ));
        }
    }
    out
}

/// The rows as CSV, with a header. The columns before `chain_starts` are as they were, and the
/// new ones follow them.
#[must_use]
pub fn csv(rows: &[ScanRow]) -> String {
    let mut s = String::from(
        "size,ring_energy_pn_nm,ring_termination,ring_kl_formed,ring_kl_total,ring_hard_clashes,\
         chain_energy_pn_nm,chain_from,chain_termination,chain_kl_formed,chain_kl_total,\
         chain_own_energy_pn_nm,closure_pn_nm,closure_per_copy_pn_nm,closure_kt,wall_s,\
         ring_start,ring_belt_fit_pn_nm,ring_belt_chord_pn_nm,ring_axis_pn_nm,\
         belt_fit_radius_nm,belt_chord_radius_nm,chain_starts,chain_start_spread_pn_nm,\
         chain_start_energies,chain_fit_mu_pn_nm,chain_fit_b_pn_nm,chain_fit_pn_nm,\
         chain_fit_residual_pn_nm,closure_fit_pn_nm,closure_fit_kt,closure_flags,\
         ring_starts_tied,ring_bent_belt_pn_nm\n",
    );
    let opt = |v: Option<f64>, d: usize| v.map_or(String::new(), |x| format!("{x:.d$}"));
    let fit = fit_of(rows);
    for r in rows {
        let energies: Vec<String> =
            r.chain_starts.iter().map(|c| format!("{}={:.6}", c.from, c.energy)).collect();
        s.push_str(&format!(
            "{},{:.6},{},{},{},{},{:.6},{},{},{},{},{:.6},{:.6},{:.6},{:.4},{:.2},{},{},{},{},{},{},{},{:.6},{},{},{},{},{},{},{},{},{},{}\n",
            r.size,
            r.ring_energy,
            r.ring_termination,
            r.ring_formed.0,
            r.ring_formed.1,
            r.ring_clashes,
            r.chain_energy,
            r.chain_from,
            r.chain_termination,
            r.chain_formed.0,
            r.chain_formed.1,
            r.chain_own_energy,
            r.closure_pn_nm,
            r.closure_per_copy(),
            r.closure_kt(),
            r.wall_s,
            r.ring_start,
            opt(r.start_energies[0], 6),
            opt(r.start_energies[1], 6),
            opt(r.start_energies[2], 6),
            opt(r.radii_nm.map(|x| x.0), 4),
            opt(r.radii_nm.map(|x| x.1), 4),
            r.chain_starts.len(),
            r.chain_spread(),
            energies.join(";"),
            opt(fit.map(|f| f.mu), 6),
            opt(fit.map(|f| f.b), 6),
            opt(r.chain_fit_pn_nm, 6),
            opt(r.chain_fit_residual(), 6),
            opt(r.closure_fit_pn_nm(), 6),
            opt(r.closure_fit_pn_nm().map(|c| c / KT_PN_NM), 4),
            r.closure_flags().join(";"),
            r.ring_starts_tied().join(";"),
            opt(r.start_energies[3], 6)
        ));
    }
    s
}

#[cfg(test)]
#[path = "tests/ring_scan.rs"]
mod tests;
