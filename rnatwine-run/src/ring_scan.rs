//! `ring-scan`: one join layout relaxed as a ring and as an open chain at each of several
//! sizes, and the closure strain of each ring, the energy closing its last join costs.
//!
//! The chain is relaxed twice: from its own placement, and from the relaxed ring with the
//! closing join removed. Opening a join cannot raise the minimum, so the lower of the two is
//! the chain's energy; a chain from its own placement that relaxes above the ring has not
//! found its minimum (an open chain from the walk can wind into itself), and the table says
//! which start gave the chain. Each ring is the best of the ring-start search's starts
//! (`session::RingStart`), and the table says which one.
//!
//! Long-form notes: docs/assembly.md

use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use rnatwine_core::config::Flags;
use rnatwine_core::model::AssemblySpec;

use crate::assembly_ui::{infer, Layout, Topology};
use crate::session::{solve_blocking_assembled, DesignFiles, RingStart};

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

/// One size's two relaxes and the closure strain between them.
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
    pub start_energies: [Option<f64>; 3],
    /// The join fit's belt radius and the chord radius at this size, nm, when there was a belt.
    pub radii_nm: Option<(f64, f64)>,
    pub chain_energy: f64,
    pub chain_termination: String,
    pub chain_formed: (usize, usize),
    /// The chain from its own placement, when the chain from the ring is the lower.
    pub chain_own_energy: f64,
    /// Which start gave [`Self::chain_energy`]: `"own"` or `"ring"`.
    pub chain_from: &'static str,
    /// `E_ring - E_chain`, pN·nm: what closing the last join costs.
    pub closure_pn_nm: f64,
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
}

/// The ring-start search's starts, in the order [`ScanRow::start_energies`] lists them.
pub const RING_STARTS: [RingStart; 3] = [RingStart::BeltFit, RingStart::BeltChord, RingStart::Ring];

/// Relax the ring and the chain of every size in `sizes`, `on_row` called as each size ends.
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
    let mut out = Vec::new();
    for &n in sizes {
        let t0 = std::time::Instant::now();
        let (ring, chain) = ring_and_chain(spec, n)?;
        let r = solve_blocking_assembled(files, flags, reference, Some(&ring), None, None)?
            .context("a ring relax without wiring cannot be cancelled")?;
        let own = solve_blocking_assembled(files, flags, reference, Some(&chain), None, None)?
            .context("a chain relax without wiring cannot be cancelled")?;
        let warm =
            solve_blocking_assembled(files, flags, reference, Some(&chain), Some(&r.pos), None)?
                .context("a chain relax without wiring cannot be cancelled")?;
        let chain_own_energy = own.energy;
        let (c, chain_from) = if warm.energy < own.energy { (warm, "ring") } else { (own, "own") };
        let starts = r.ring_starts.as_ref();
        let row = ScanRow {
            size: n,
            ring_energy: r.energy,
            ring_termination: r.report.termination_label(),
            ring_formed: (r.report.kl_formed_n(), r.report.kl_total()),
            ring_clashes: r.report.n_clashes_045,
            ring_start: starts.map_or("flags", |t| t.kept.as_str()),
            start_energies: RING_STARTS.map(|k| {
                starts.and_then(|t| t.tried.iter().find(|(s, _)| *s == k).and_then(|(_, e)| *e))
            }),
            radii_nm: starts.and_then(|t| t.radii_nm),
            chain_energy: c.energy,
            chain_termination: c.report.termination_label(),
            chain_formed: (c.report.kl_formed_n(), c.report.kl_total()),
            chain_own_energy,
            chain_from,
            closure_pn_nm: r.energy - c.energy,
            wall_s: t0.elapsed().as_secs_f64(),
        };
        on_row(&row);
        out.push(row);
    }
    Ok(out)
}

/// The table's header and one line per row.
#[must_use]
pub fn table(rows: &[ScanRow]) -> Vec<String> {
    let mut out = vec![format!(
        "{:>4}  {:>12} {:<10} {:>7} {:>4} {:<10}  {:>12} {:<4} {:<10} {:>7} {:>12}  {:>10} {:>9} {:>8}  {:>7}",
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
        "wall s"
    )];
    for r in rows {
        out.push(format!(
            "{:>4}  {:>12.3} {:<10} {:>7} {:>4} {:<10}  {:>12.3} {:<4} {:<10} {:>7} {:>12.3}  {:>10.2} {:>9.2} {:>8.1}  {:>7.1}",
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
            r.wall_s
        ));
    }
    out
}

/// The rows as CSV, with a header.
#[must_use]
pub fn csv(rows: &[ScanRow]) -> String {
    let mut s = String::from(
        "size,ring_energy_pn_nm,ring_termination,ring_kl_formed,ring_kl_total,ring_hard_clashes,\
         chain_energy_pn_nm,chain_from,chain_termination,chain_kl_formed,chain_kl_total,\
         chain_own_energy_pn_nm,closure_pn_nm,closure_per_copy_pn_nm,closure_kt,wall_s,\
         ring_start,ring_belt_fit_pn_nm,ring_belt_chord_pn_nm,ring_axis_pn_nm,\
         belt_fit_radius_nm,belt_chord_radius_nm\n",
    );
    let opt = |v: Option<f64>, d: usize| v.map_or(String::new(), |x| format!("{x:.d$}"));
    for r in rows {
        s.push_str(&format!(
            "{},{:.6},{},{},{},{},{:.6},{},{},{},{},{:.6},{:.6},{:.6},{:.4},{:.2},{},{},{},{},{},{}\n",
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
            opt(r.radii_nm.map(|x| x.1), 4)
        ));
    }
    s
}

#[cfg(test)]
#[path = "tests/ring_scan.rs"]
mod tests;
