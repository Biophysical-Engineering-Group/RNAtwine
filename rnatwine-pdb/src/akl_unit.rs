//! Alpha kissing-loop half-units: a four-position inter-unit interface inside a bulge.
//!
//! One unit's side of the interface is placed as a rigid template, fitted on the four
//! flanking nucleotides an earlier pass already placed; only the nine bulge nucleotides
//! are emitted, so no stem nucleotide is overwritten. Sites are matched on TOPOLOGY plus
//! the conserved scaffold, never on the four variable positions.
//!
//! Long-form notes: docs/pdb_export.md

use std::collections::{BTreeMap, BTreeSet};

use rnatwine_core::analysis::helixfit::kabsch;
use rnatwine_core::geom::dist;
use rnatwine_core::io::pyfurnace_pk::{KissingLoop, UnpairedKl};
use rnatwine_core::model::build::RelaxationCase;
use rnatwine_core::model::Strands;

use crate::duplex::build_strand;
use crate::error::{Error, Result};
use crate::la::xform;
use crate::place::Placed;
use crate::residues::{atom_either, is_sugar, monomer_primed, read_pdb_residues, Residue};

/// The half-unit scaffold, heavy atoms in residue-library names and order.
///
/// A MODEL, not a deposit: see the file's own `REMARK 1` block for what may be read off
/// it and what may not. Embedded so a missing asset fails the build, not a lookup.
pub const AKL_UNIT_PDB: &str = include_str!("../assets/akl_unit.pdb");

/// Residues in the template: two on the partner strand, eleven on the loop strand.
pub const AKL_UNIT_NT: usize = 13;
/// Pairing positions the interface presents. The template carries geometry for exactly
/// this many, so a connector declaring a different count is not matched.
pub const AKL_CORE_NT: usize = 4;
/// Bulge length: the opening base, the pairing positions, and the closing tail.
pub const AKL_LOOP_NT: usize = 1 + AKL_CORE_NT + 4;

/// Conserved base immediately 5' of the pairing positions, inside the bulge.
pub const AKL_OPEN_BASE: char = 'G';
/// Conserved four-base tail closing the bulge.
///
/// `AAAU` is the form every present connector takes; `CAAU` is admitted on the author's
/// statement that it occurs and is exercised by no design in the registry.
pub const AKL_CLOSING_TAILS: [&str; 2] = ["AAAU", "CAAU"];

/// Template index of the anchor pair's partner-strand nucleotide.
pub const AKL_IDX_ANCHOR_PARTNER: usize = 0;
/// Template index of the closing wobble's partner-strand nucleotide.
pub const AKL_IDX_WOBBLE_PARTNER: usize = 1;
/// Template index of the closing wobble's loop-strand nucleotide.
pub const AKL_IDX_WOBBLE_LOOP: usize = 2;
/// Template index of the first bulge nucleotide, the conserved opening base.
pub const AKL_IDX_LOOP_FIRST: usize = 3;
/// Template index of the first pairing position.
pub const AKL_IDX_CORE_FIRST: usize = AKL_IDX_LOOP_FIRST + 1;
/// Template index of the anchor pair's loop-strand nucleotide.
pub const AKL_IDX_ANCHOR_LOOP: usize = AKL_UNIT_NT - 1;

/// One matched site, in design nucleotide indices.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AklSite {
    /// The pseudoknot assignment key the declaration carries.
    pub key: String,
    /// The declared pairing positions, inclusive.
    pub core: (usize, usize),
    /// The whole bulge, inclusive: opening base, pairing positions, closing tail.
    pub loop_span: (usize, usize),
    /// Loop-strand nucleotide of the closing wobble, one 5' of the bulge.
    pub close5: usize,
    /// Loop-strand nucleotide of the anchor pair, one 3' of the bulge.
    pub close3: usize,
    /// Partner of [`Self::close5`].
    pub partner5: usize,
    /// Partner of [`Self::close3`].
    pub partner3: usize,
}

impl AklSite {
    /// The nucleotides the unit would emit.
    #[must_use]
    pub fn emitted(&self) -> std::ops::RangeInclusive<usize> {
        self.loop_span.0..=self.loop_span.1
    }
}

/// What one placement achieved.
#[derive(Debug, Clone, PartialEq)]
pub struct AklFit {
    /// The site's key.
    pub key: String,
    /// Residual of the fit onto the four flanking nucleotides, Angstrom. Carries the
    /// wobble-versus-Watson-Crick difference: the flanks are placed A-form by the stack
    /// pass, and the template's closing pair is a wobble.
    pub anchor_rmsd_ang: f64,
    /// O3'-P into the first bulge nucleotide, Angstrom, as placed and before closure.
    pub seam5_ang: f64,
    /// O3'-P out of the last bulge nucleotide, Angstrom, as placed and before closure.
    pub seam3_ang: f64,
    /// Nucleotides emitted.
    pub n_nt: usize,
}

/// What the pass did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AklReport {
    /// Whether the pass ran at all.
    pub ran: bool,
    /// Sites the matcher accepted.
    pub n_candidates: usize,
    /// Sites placed.
    pub n_placed: usize,
    /// Nucleotides emitted.
    pub n_nt: usize,
    /// Placements of the interface-bound template onto a site the design leaves
    /// UNPAIRED. An assumption, not a measurement: the template evidences the bound
    /// state only, and a free connector on a folded tile is not in it.
    pub n_bound_state_on_unpaired: usize,
    /// Candidates skipped for overlapping a loop, branched or declared-motif cage, by
    /// nucleotide span: key, nucleotides shared.
    pub skipped_overlap: Vec<(String, usize)>,
    /// Candidates skipped because an earlier pass had already claimed a bulge
    /// nucleotide: key, nucleotides shared.
    pub skipped_claimed: Vec<(String, usize)>,
    /// Candidates skipped because a flanking nucleotide the fit needs was not placed.
    pub skipped_unplaced_flank: Vec<String>,
    /// Fully-declared kissing loops carrying this scaffold. The bound placement needs
    /// the partner half, which no design in the registry declares, so these are reported
    /// and left to the kissing-loop passes rather than placed here.
    pub bound_declarations: Vec<String>,
    /// Residual of the ideal-duplex core onto the template's own core scaffold,
    /// Angstrom. A template property, identical for every site.
    pub core_fit_rmsd_ang: f64,
    /// Per-placement diagnostics.
    pub fits: Vec<AklFit>,
}

impl AklReport {
    /// Worst anchor residual over the placements, or `NaN` when none were made.
    #[must_use]
    pub fn worst_anchor_rmsd_ang(&self) -> f64 {
        self.fits.iter().map(|f| f.anchor_rmsd_ang).fold(f64::NAN, f64::max)
    }

    /// Worst departure of a seam bond from the ideal O3'-P, Angstrom; `NaN` when no
    /// placement was made.
    #[must_use]
    pub fn worst_seam_err_ang(&self) -> f64 {
        self.fits
            .iter()
            .flat_map(|f| [f.seam5_ang, f.seam3_ang])
            .map(|d| (d - crate::place::O3P_IDEAL_ANG).abs())
            .fold(f64::NAN, f64::max)
    }
}

/// The scaffold, with the four pairing positions rebuilt from an ideal A-form strand.
///
/// Returns the thirteen residues and the residual of that rebuild, Angstrom. The model's
/// own interface is not usable geometry — three of its four pairs are narrower than its
/// own Watson-Crick stem pairs and two carry donor-acceptor contacts below 2.2 A — so
/// only the core's PLACEMENT relative to the scaffold is read off it. The ideal strand's
/// base identity is immaterial: every library monomer shares one C1'-centred sugar frame
/// and only sugar and phosphate atoms are fitted.
pub fn akl_template(lib: &BTreeMap<char, Residue>) -> Result<(Vec<Residue>, f64)> {
    let (mut res, _types) = read_pdb_residues(AKL_UNIT_PDB, "")?;
    if res.len() != AKL_UNIT_NT {
        return Err(Error::Template(format!(
            "the aKL half-unit asset holds {} residues, not {AKL_UNIT_NT}",
            res.len()
        )));
    }
    let ideal = build_strand(lib, &"A".repeat(AKL_CORE_NT));
    let (mut src, mut dst) = (Vec::new(), Vec::new());
    for k in 0..AKL_CORE_NT {
        for (name, v) in &ideal[k] {
            if !is_sugar(name) {
                continue;
            }
            if let Some(w) = atom_either(&res[AKL_IDX_CORE_FIRST + k], name) {
                src.push(*v);
                dst.push(*w);
            }
        }
    }
    if src.len() < 3 {
        return Err(Error::Template(
            "the aKL half-unit asset carries too few core sugar atoms to rebuild the core".into(),
        ));
    }
    let (r, t, rmsd) = kabsch(&src, &dst);
    for k in 0..AKL_CORE_NT {
        res[AKL_IDX_CORE_FIRST + k] =
            ideal[k].iter().map(|(n, v)| (n.clone(), xform(&r, t, *v))).collect();
    }
    Ok((res, rmsd))
}

/// Set a scaffold residue's base from the design's own identity.
///
/// The scaffold supplies sugar and phosphate, the library supplies the base ring, and the
/// two are related by a fit on the shared sugar atoms — so a design nucleotide never
/// inherits the template's chemistry.
///
/// Atom names are PRIMED, as every other placement pass writes them. Emitting the
/// library's own asterisk spelling instead costs nothing visible in the file — the writer
/// normalises — but the relief pass matches its ideal-geometry table by name and would
/// silently give these residues no bonded restraints at all.
#[must_use]
pub fn thread_base(
    scaffold: &Residue,
    base: char,
    lib: &BTreeMap<char, Residue>,
) -> Option<Residue> {
    let mon = &monomer_primed(lib, base).ok()?;
    let (mut src, mut dst) = (Vec::new(), Vec::new());
    for (name, v) in mon {
        if !is_sugar(name) {
            continue;
        }
        if let Some(w) = atom_either(scaffold, name) {
            src.push(*v);
            dst.push(*w);
        }
    }
    if src.len() < 3 {
        return None;
    }
    let (r, t, _) = kabsch(&src, &dst);
    Some(
        mon.iter()
            .map(|(name, v)| {
                let x = if is_sugar(name) { atom_either(scaffold, name).copied() } else { None };
                (name.clone(), x.unwrap_or_else(|| xform(&r, t, *v)))
            })
            .collect(),
    )
}

/// What the pass reads off a design.
///
/// Taken as data rather than as a whole case so the matcher can be exercised on a
/// topology without building one.
#[derive(Debug, Clone)]
pub struct AklContext<'a> {
    /// Every annotated base pair.
    pub pairs: &'a [(usize, usize)],
    /// Half-declared pseudoknot entries: connectors with no partner in the design.
    pub unpaired: &'a [UnpairedKl],
    /// Fully-declared kissing loops, scanned only to report a bound aKL rather than
    /// place one.
    pub declared: &'a [KissingLoop],
    /// Nucleotides a loop, branched or declared-motif cage already governs, by SPAN.
    pub caged: BTreeSet<usize>,
    /// Molecule boundaries: the connector's run and its two closing pairs are one
    /// covalent stretch, so the scan may not walk past the end of a strand.
    pub strands: &'a Strands,
}

impl<'a> AklContext<'a> {
    /// Read the context off a case.
    ///
    /// The cage span is the union of the motif cages' governed sites and every locked
    /// motif's own site list — never a cell's type name, which is a catch-all.
    #[must_use]
    pub fn of(case: &'a RelaxationCase) -> Self {
        let mut caged = case.cage.governed.clone();
        for m in &case.motif_lock.locked {
            caged.extend(m.sites.iter().copied());
        }
        Self {
            pairs: &case.pairs,
            unpaired: &case.unpaired_loops,
            declared: &case.kissing_loops,
            caged,
            strands: &case.strands,
        }
    }
}

/// Pair partners, `usize::MAX` where unpaired.
fn partners(pairs: &[(usize, usize)], n: usize) -> Vec<usize> {
    let mut p = vec![usize::MAX; n];
    for &(a, b) in pairs {
        if a < n && b < n {
            p[a] = b;
            p[b] = a;
        }
    }
    p
}

/// Whether a declared pairing run sits in an aKL bulge, and the site if it does.
///
/// The test is topology plus the conserved scaffold, in this order: the run is unpaired
/// and [`AKL_CORE_NT`] long; the unpaired run containing it extends exactly one
/// nucleotide 5' and four 3'; both flanking nucleotides are paired and their partners are
/// ADJACENT, which is what makes the run a bulge in one duplex rather than a hairpin
/// loop; the 5' nucleotide is [`AKL_OPEN_BASE`]; the 3' four spell a member of
/// [`AKL_CLOSING_TAILS`]. The pairing positions themselves are never read — they are the
/// connector's programmable part, and keying on them would work on today's designs and
/// fall back silently on the next one.
fn site_at(
    key: &str,
    range: (usize, usize),
    seq: &[char],
    part: &[usize],
    strands: &Strands,
) -> Option<AklSite> {
    let n = seq.len();
    let (a, b) = range;
    let paired = |i: usize| i < n && part[i] != usize::MAX;
    if !strands.same_strand(a, b) {
        return None;
    }
    if b < a || b >= n || b - a + 1 != AKL_CORE_NT || (a..=b).any(paired) {
        return None;
    }
    let mut lo = a;
    while let Some(p) = strands.prev(lo).filter(|&p| !paired(p)) {
        lo = p;
    }
    let mut hi = b;
    while let Some(q) = strands.next(hi).filter(|&q| !paired(q)) {
        hi = q;
    }
    if lo + 1 != a || hi != b + 4 {
        return None;
    }
    let (Some(close5), Some(close3)) = (strands.prev(lo), strands.next(hi)) else {
        return None;
    };
    if !paired(close5) || !paired(close3) {
        return None;
    }
    let (partner5, partner3) = (part[close5], part[close3]);
    if partner5.abs_diff(partner3) != 1 {
        return None;
    }
    if seq[lo].to_ascii_uppercase() != AKL_OPEN_BASE {
        return None;
    }
    let tail: String = (hi - 3..=hi).map(|i| seq[i].to_ascii_uppercase()).collect();
    if !AKL_CLOSING_TAILS.contains(&tail.as_str()) {
        return None;
    }
    Some(AklSite {
        key: key.to_string(),
        core: (a, b),
        loop_span: (lo, hi),
        close5,
        close3,
        partner5,
        partner3,
    })
}

/// Every free connector carrying the aKL scaffold, and the keys of any fully-declared
/// loop that carries it too.
///
/// A half-declared entry ([`RelaxationCase::unpaired_loops`]) is a connector with no
/// partner in the design. A fully-declared one would be a bound interface; its placement
/// needs the partner half and is not made here, so its key is returned separately rather
/// than dropped.
#[must_use]
pub fn akl_sites(ctx: &AklContext, seq: &[char]) -> (Vec<AklSite>, Vec<String>) {
    let part = partners(ctx.pairs, seq.len());
    let mut free = Vec::new();
    for u in ctx.unpaired {
        if let Some(r) = u.range {
            if let Some(s) = site_at(&u.key, r, seq, &part, ctx.strands) {
                free.push(s);
            }
        }
    }
    // A bound declaration's own pairs make its range paired, so `site_at` cannot match
    // it; the scaffold is tested directly instead, on the forward half's range.
    let mut bound = Vec::new();
    for kl in ctx.declared {
        let (a, b) = kl.fwd_range;
        if b < a || b >= seq.len() || b - a + 1 != AKL_CORE_NT || a == 0 || b + 5 >= seq.len() {
            continue;
        }
        let tail: String = (b + 1..=b + 4).map(|i| seq[i].to_ascii_uppercase()).collect();
        if seq[a - 1].to_ascii_uppercase() == AKL_OPEN_BASE
            && AKL_CLOSING_TAILS.contains(&tail.as_str())
        {
            bound.push(kl.key.clone());
        }
    }
    (free, bound)
}

/// Place the half-unit at every matched site.
///
/// Fits on the four flanking nucleotides `placed` already holds and emits the bulge only,
/// so no stem nucleotide is overwritten and the unit inherits the parent helix's pose.
/// Every placement here puts the interface-BOUND template on a site the design leaves
/// unpaired; that is an assumption about what a free connector looks like, and the report
/// counts it as one.
pub fn place_akl_units(
    ctx: &AklContext,
    placed: &Placed,
    seq: &[char],
    lib: &BTreeMap<char, Residue>,
) -> Result<(Placed, AklReport)> {
    let (sites, bound) = akl_sites(ctx, seq);
    let mut rep = AklReport { ran: true, bound_declarations: bound, ..Default::default() };
    rep.n_candidates = sites.len();
    if sites.is_empty() {
        return Ok((Placed::new(), rep));
    }
    let (tmpl, core_rmsd) = akl_template(lib)?;
    rep.core_fit_rmsd_ang = core_rmsd;

    let mut out = Placed::new();
    for s in &sites {
        let shared_cage = s.emitted().filter(|i| ctx.caged.contains(i)).count();
        if shared_cage > 0 {
            rep.skipped_overlap.push((s.key.clone(), shared_cage));
            continue;
        }
        let shared_claim = s.emitted().filter(|i| placed.contains_key(i)).count();
        if shared_claim > 0 {
            rep.skipped_claimed.push((s.key.clone(), shared_claim));
            continue;
        }
        // Template index -> design nucleotide, for the four fit anchors.
        let anchors = [
            (AKL_IDX_ANCHOR_PARTNER, s.partner3),
            (AKL_IDX_WOBBLE_PARTNER, s.partner5),
            (AKL_IDX_WOBBLE_LOOP, s.close5),
            (AKL_IDX_ANCHOR_LOOP, s.close3),
        ];
        if anchors.iter().any(|&(_, nt)| !placed.contains_key(&nt)) {
            rep.skipped_unplaced_flank.push(s.key.clone());
            continue;
        }
        let (mut src, mut dst) = (Vec::new(), Vec::new());
        for &(ti, nt) in &anchors {
            let target = &placed[&nt];
            for (name, v) in &tmpl[ti] {
                if !is_sugar(name) {
                    continue;
                }
                if let Some(w) = atom_either(target, name) {
                    src.push(*v);
                    dst.push(*w);
                }
            }
        }
        if src.len() < 3 {
            rep.skipped_unplaced_flank.push(s.key.clone());
            continue;
        }
        let (r, t, rmsd) = kabsch(&src, &dst);

        let mut emitted: Vec<(usize, Residue)> = Vec::with_capacity(AKL_LOOP_NT);
        for (k, nt) in s.emitted().enumerate() {
            let posed: Residue = tmpl[AKL_IDX_LOOP_FIRST + k]
                .iter()
                .map(|(n, v)| (n.clone(), xform(&r, t, *v)))
                .collect();
            let base = seq.get(nt).copied().unwrap_or('N');
            let Some(res) = thread_base(&posed, base, lib) else {
                continue;
            };
            emitted.push((nt, res));
        }
        if emitted.len() != AKL_LOOP_NT {
            rep.skipped_unplaced_flank.push(s.key.clone());
            continue;
        }
        let seam = |a: &Residue, b: &Residue| -> f64 {
            match (atom_either(a, "O3'"), atom_either(b, "P")) {
                (Some(o), Some(p)) => dist(*o, *p),
                _ => f64::NAN,
            }
        };
        rep.fits.push(AklFit {
            key: s.key.clone(),
            anchor_rmsd_ang: rmsd,
            seam5_ang: seam(&placed[&s.close5], &emitted[0].1),
            seam3_ang: seam(&emitted[AKL_LOOP_NT - 1].1, &placed[&s.close3]),
            n_nt: emitted.len(),
        });
        rep.n_placed += 1;
        rep.n_nt += emitted.len();
        // Every site the matcher reaches is a free connector: a bound one is declared in
        // full and never appears in `unpaired_loops`.
        rep.n_bound_state_on_unpaired += 1;
        out.extend(emitted);
    }
    Ok((out, rep))
}

#[cfg(test)]
#[path = "tests/akl_unit.rs"]
mod tests;
