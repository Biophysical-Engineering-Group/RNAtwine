//! The renderable model: a solved case plus its report, reduced to per-nucleotide
//! scalars and a classified bond list.
//!
//! `kl_formed` is a twist-register test, not a distance test: a closed-gap loop
//! can still fail on register, so `KlUnit` carries gap and twist error separately.
//!
//! Long-form notes: docs/term_reference.md

use std::collections::HashMap;

use rnatwine_core::analysis::report::{Clash, KlDetail, RelaxationReport};
use rnatwine_core::geom::Positions;
use rnatwine_core::io::elastic_build::EdgeClass;
use rnatwine_core::model::RelaxationCase;

use crate::camera::{canonical_frame, Bounds};
use crate::colour::{self, palette, Rgb};
use crate::math::{cross, dot, length, Vec3};

/// How a bond is drawn. Ordering matters only in that the renderer draws in
/// declaration order, so thicker alert classes land over the backbone.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BondKind {
    /// Intra-helical covalent step.
    Backbone,
    /// Covalent step that jumps between helices (the `"crossov"` class).
    Crossover,
    /// A base pair.
    Rung,
    /// A kissing-loop pair that passes the twist-register test.
    KlFormed,
    /// A kissing-loop pair that does not. See the module docs: this is a
    /// register failure, which is usually **not** a distance failure.
    KlUnformed,
    /// A bulged kissing loop recovered from the dot-paren rather than declared; undeclared
    /// pseudoknot pairs would otherwise draw as ordinary rungs.
    Bkl,
}

impl BondKind {
    /// Cylinder radius, nm (the HTML viewer's stick radii, converted from Angstrom).
    #[must_use]
    pub fn radius_nm(self) -> f32 {
        match self {
            Self::Backbone => 0.105,
            Self::Crossover => 0.115,
            Self::Rung => 0.030,
            Self::KlFormed | Self::KlUnformed => 0.055,
            // Thicker than a KL bond: a bKL is the rarer, more interesting motif.
            Self::Bkl => 0.070,
        }
    }

    /// The fixed color for classes that do not take the per-nucleotide ramp.
    /// `None` means "inherit the endpoint nucleotides' colors".
    #[must_use]
    pub fn fixed_colour(self) -> Option<Rgb> {
        match self {
            Self::Backbone => None,
            Self::Crossover => Some(colour::srgb_hex(palette::CROSSOVER)),
            Self::Rung => Some(colour::srgb_hex(palette::RUNG)),
            Self::KlFormed => Some(colour::srgb_hex(palette::BLUE)),
            Self::KlUnformed => Some(colour::srgb_hex(palette::RED)),
            Self::Bkl => Some(colour::srgb_hex(palette::BKL)),
        }
    }

    /// Label for the legend.
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Backbone => "backbone",
            Self::Crossover => "crossover",
            Self::Rung => "base pair",
            Self::KlFormed => "KL formed",
            Self::KlUnformed => "KL not formed",
            Self::Bkl => "bKL, not declared",
        }
    }
}

/// One drawn bond.
#[derive(Debug, Clone, Copy)]
pub struct Bond {
    /// Lower-indexed endpoint.
    pub i: u32,
    /// Higher-indexed endpoint.
    pub j: u32,
    pub kind: BondKind,
    /// Index into [`Scene::kl_units`] when this bond belongs to a KL.
    pub kl: Option<u32>,
}

/// How a kissing loop failed to form, when it did. Small twist error means a mis-registered
/// contact; large means it traveled, so the two are never averaged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FailureMode {
    /// Passes the twist-register test.
    Formed,
    /// Gap closed, register off by less than [`TRAVELLED_TWIST_DEG`].
    MisRegistered,
    /// Register off by more than [`TRAVELLED_TWIST_DEG`]: the loop traveled.
    Travelled,
    /// The rung gap itself is still open (the two above have closed gaps).
    GapOpen,
    /// The relax carried no closing restraint for it (its role is open or join, or it was
    /// released): not tested, and outside the formed fraction.
    LeftOpen,
}

impl FailureMode {
    /// Legend label.
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Formed => "formed",
            Self::MisRegistered => "mis-registered",
            Self::Travelled => "traveled",
            Self::GapOpen => "gap open",
            Self::LeftOpen => "left open",
        }
    }
}

/// Twist error above which a failure is classed as [`FailureMode::Travelled`]; a reporting
/// split only, `report::check`'s 5-degree `formed` test is unchanged.
pub const TRAVELLED_TWIST_DEG: f64 = 45.0;

/// A rung gap above this (A) counts as still open; `report::check` closes loops to
/// 10.03 A, so a gap this wide is genuinely open, not mis-registered.
pub const GAP_OPEN_ANG: f64 = 14.0;

/// One kissing loop, as the UI needs it.
#[derive(Debug, Clone)]
pub struct KlUnit {
    /// Assignment key from the pseudoknot dict, e.g. `"0_3"`.
    pub key: String,
    /// Nucleotide indices participating, both halves.
    pub members: Vec<u32>,
    /// Base pairs, antiparallel — `fwd[0]` with `rev[-1]`, as the core builds
    /// them.
    pub pairs: Vec<(u32, u32)>,
    /// Mean rung gap at the relaxed geometry, Angstrom. From `KlDetail`.
    pub gap_ang: f64,
    /// Twist register error, degrees. From `KlDetail`.
    pub twist_error_deg: f64,
    /// `report::check`'s boolean. **Never show this alone** — see module docs.
    pub formed: bool,
    /// Whether the loop was already closed in the export (`dE == 1.0`).
    pub was_closed: bool,
    /// Whether the loop is in the case's *open* list, from the max rung gap. Openness never
    /// comes from `dE`: `dE == 0.0` occurs on closed loops.
    pub declared_open: bool,
    /// The relax carried no closing restraint for this loop, so the report has no gap or
    /// twist for it.
    pub left_open: bool,
}

impl KlUnit {
    /// Which population this loop belongs to.
    #[must_use]
    pub fn failure_mode(&self) -> FailureMode {
        if self.left_open {
            FailureMode::LeftOpen
        } else if self.formed {
            FailureMode::Formed
        } else if self.gap_ang > GAP_OPEN_ANG {
            FailureMode::GapOpen
        } else if self.twist_error_deg > TRAVELLED_TWIST_DEG {
            FailureMode::Travelled
        } else {
            FailureMode::MisRegistered
        }
    }

    /// A one-line description that always states gap **and** twist.
    #[must_use]
    pub fn describe(&self) -> String {
        if self.left_open {
            return format!("{}: left open", self.key);
        }
        format!(
            "{}: gap {:.3} A, twist err {:.3} deg — {}{}",
            self.key,
            self.gap_ang,
            self.twist_error_deg,
            self.failure_mode().label(),
            if self.declared_open { " [geometrically open]" } else { "" }
        )
    }
}

/// Per-population KL statistics, per [`FailureMode`] so failure kinds are never pooled.
#[derive(Debug, Clone, Default)]
pub struct KlStats {
    /// `(mode, count, mean gap A, mean twist error deg)`.
    pub by_mode: Vec<(FailureMode, usize, f64, f64)>,
}

/// One bulged kissing loop recovered from the dot-paren rather than declared. Carries no
/// `KlDetail` and no `formed` boolean: never scored by `report::check`.
#[derive(Debug, Clone)]
pub struct BklUnit {
    /// Its base pairs.
    pub pairs: Vec<(u32, u32)>,
    /// Mean pair distance, Angstrom, at the geometry `detect_bkls` was given.
    /// `None` when the detector was called without coordinates.
    pub mean_pair_ang: Option<f64>,
    /// Strand-rise asymmetry, Angstrom: the geometric marker that tells a bKL from a standard
    /// KL, which a pair-distance window alone cannot.
    pub rise_asymmetry_ang: Option<f64>,
}

impl BklUnit {
    /// Nucleotides involved.
    #[must_use]
    pub fn members(&self) -> Vec<u32> {
        let mut v: Vec<u32> = self.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    /// A one-line description. States what was measured and nothing more.
    #[must_use]
    pub fn describe(&self, idx: usize) -> String {
        let span = self.pairs.first().map_or((0, 0), |&(a, b)| (a, b));
        format!(
            "bKL {idx}: {} bp from nt {}/{}, mean pair {}, rise asymmetry {} - \
             undeclared in the pseudoknot dict, so not scored by check()",
            self.pairs.len(),
            span.0,
            span.1,
            self.mean_pair_ang.map_or("n/a".into(), |v| format!("{v:.3} A")),
            self.rise_asymmetry_ang.map_or("n/a".into(), |v| format!("{v:.3} A")),
        )
    }
}

/// Which per-nucleotide scalar drives the color ramp.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColourMode {
    /// Truss strain from `energy_gradient`'s `per_vertex` split.
    ///
    /// **Not a partition of the total energy** — see [`Scene::strain_caveat`].
    Strain,
    /// Change in local backbone curvature between built and relaxed.
    BendChange,
    /// Harmonic RMSF at 310 K from the model's Hessian at the relaxed geometry.
    Flexibility,
    /// Displacement from the built geometry, percentile-ranked.
    Displacement,
    /// Place along its own strand, 5' to 3'.
    FiveToThree,
    /// KL role: formed / unformed / open / not in a KL.
    KlRole,
    /// Flat.
    Uniform,
    /// Distance from a reference structure or map ([`Scene::set_reference`]).
    Reference,
}

impl ColourMode {
    /// All modes, in menu order.
    #[must_use]
    pub fn all() -> [Self; 8] {
        [
            Self::Strain,
            Self::BendChange,
            Self::Flexibility,
            Self::Displacement,
            Self::FiveToThree,
            Self::KlRole,
            Self::Uniform,
            Self::Reference,
        ]
    }

    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Strain => "strain",
            Self::BendChange => "bend",
            Self::Flexibility => "flexibility",
            Self::Displacement => "displacement",
            Self::FiveToThree => "5' to 3'",
            Self::KlRole => "KL role",
            Self::Uniform => "plain",
            Self::Reference => "vs reference",
        }
    }
}

/// The least low end of the flexibility ramp, nm ([`Scene::rmsf_range`]).
pub const RMSF_FLOOR_NM: f32 = 1e-3;

/// Window half-width for the curvature map, nucleotides; below 3 the map reads as blank.
pub const BEND_W: usize = 3;

/// A consecutive-index step longer than this (nm) is a strand break, not a
/// bond: consecutive indices in an oxDNA file are not necessarily bonded.
pub const BREAK_NM: f64 = 0.9;

/// Everything the renderer and the UI read.
pub struct Scene {
    /// Design name, for titles and filenames.
    pub name: String,
    pub n_nt: usize,
    /// Relaxed coordinates in the canonical viewing frame, nm, `f32`.
    pub pos: Vec<Vec3>,
    /// Built coordinates in the **same** frame, projected with the relaxed structure as the
    /// reference so the overlay compares like for like.
    pub pos_built: Vec<Vec3>,
    /// Classified bonds at the relaxed geometry.
    pub bonds: Vec<Bond>,
    /// Backbone-only bond list, for the built overlay.
    pub backbone_bonds: Vec<Bond>,
    pub kl_units: Vec<KlUnit>,
    /// Undeclared bulged kissing loops, recovered from the dot-paren.
    pub bkl_units: Vec<BklUnit>,
    /// KL index per nucleotide, `None` outside every loop.
    pub kl_of: Vec<Option<u32>>,
    /// Helical stack index per nucleotide, `-1` outside every stack.
    pub stack_of: Vec<i32>,
    /// Truss strain per nucleotide (see [`Scene::strain_caveat`]).
    pub strain: Vec<f32>,
    /// Sum of the per-vertex split.
    pub strain_sum: f64,
    /// Total energy at the relaxed geometry.
    pub energy_total: f64,
    /// Curvature change, degrees, per nucleotide.
    pub bend_change_deg: Vec<f32>,
    /// Nucleotides whose curvature could not be measured (within `BEND_W` of a break or an
    /// end): **not** unbent, so drawn in neutral gray rather than ramp-cold.
    pub bend_unmeasured: Vec<bool>,
    /// Displacement from built, nm, per nucleotide.
    pub displacement_nm: Vec<f32>,
    /// Percentile ranks of `displacement_nm`, and their spread.
    pub displacement_rank: Vec<f32>,
    /// Observed displacement spread, for the flat-color guard.
    pub displacement_spread: f32,
    /// Place along its own strand per nucleotide, 0 at the 5' end to 1 at the 3' end.
    pub strand_frac: Vec<f32>,
    /// Harmonic RMSF at 310 K per nucleotide, nm ([`Scene::set_flexibility`]); empty until it
    /// has been computed for the geometry on screen.
    pub rmsf_nm: Vec<f32>,
    /// Nucleotides the RMSF does not determine: those carrying a mode too soft to measure, the
    /// loosest of all, drawn at the top of the ramp.
    pub rmsf_undetermined: Vec<bool>,
    /// The RMSF the flexibility ramp spans, nm: the 2nd and 98th percentiles of the
    /// determined nucleotides' ([`Scene::set_flexibility`]).
    pub rmsf_range: (f32, f32),
    /// Each nucleotide's distance from the reference compared with, A (NaN where not
    /// compared); empty without one ([`Scene::set_reference`]).
    pub reference_ang: Vec<f32>,
    /// The distance the reference colors reach the top of their ramp at, A.
    pub reference_cap_ang: f32,
    /// An assembly's copies: each copy's first nucleotide, ascending; empty for a lone tile.
    pub copy_starts: Vec<usize>,
    /// The pairs of copies joined to each other.
    pub copy_joins: Vec<(usize, usize)>,
    /// Hard clashes from the report, indices and distances.
    pub clashes: Vec<Clash>,
    /// The canonical frame the coarse coordinates were mapped into, so other points (e.g. PDB
    /// atoms) can be brought into the same frame.
    pub frame: crate::camera::CanonicalFrame,
    /// The report itself, for the metrics panel.
    pub report_summary: ReportSummary,
    /// World-space bounds of the relaxed structure.
    pub bounds: Bounds,
    /// Axis flips the canonical frame applied, surfaced so a run that framed differently says so.
    pub frame_flips: [f64; 3],
    /// Nucleotide that fixed each axis sign.
    pub frame_reference_nt: [Option<usize>; 3],
}

/// The metric block, flattened for display. All four metrics, never energy
/// alone — a low energy with 60 clashes is not a good structure.
#[derive(Debug, Clone)]
pub struct ReportSummary {
    pub energy: f64,
    /// `'converged' | 'iteration_cap' | 'settled' | 'stalled' | 'abnormal'`. Capped is not
    /// converged, and settled is not a minimum.
    pub termination: String,
    /// The label with the stall qualifier, for display.
    pub termination_label: String,
    /// A `converged` that stalled (`RelaxResult::stalled`).
    pub stalled: bool,
    pub n_iter: usize,
    /// KLs formed / total.
    pub kl_formed: (usize, usize),
    /// Kissing loops with no partner declared, restrained by nothing. Never inside
    /// `kl_formed`: an unpaired loop is not a loop that failed to form.
    pub kl_unpaired: usize,
    /// Of those, the ones whose range the dot-bracket pairs to another region — the model
    /// is then leaving out an interaction the design declares.
    pub kl_unpaired_partner_in_structure: usize,
    /// **Hard** clashes, under `CLASH_HARD_NM` = 0.45 nm — `report.n_clashes_045`,
    /// not `clash_pairs.len()`, which counts the wider 0.60 nm reporting cutoff.
    pub n_clashes: usize,
    /// Contacts between 0.45 and 0.60 nm: close, but not hard clashes.
    pub n_contacts_soft: usize,
    /// Kabsch-aligned RMSD from built, nm.
    pub rmsd_nm: f64,
    /// Stacks disturbed / total.
    pub stacks: (usize, usize),
    /// Stems whose net twist moved by more than half a turn.
    pub winding_defects: usize,
    /// Closest non-bonded approach, nm.
    pub closest_nonbonded_nm: f64,
}

impl Scene {
    /// The label that must accompany any strain coloring: `per_vertex` is not a partition of
    /// total energy, only stretch, bending and point-contact terms are split.
    #[must_use]
    pub fn strain_caveat(&self) -> String {
        let pct = if self.energy_total.abs() > 0.0 {
            100.0 * self.strain_sum / self.energy_total
        } else {
            f64::NAN
        };
        format!(
            "Stretch and bend energy of each nucleotide: {:.4} of the {:.4} pN nm total \
             ({:.1}%). The other terms belong to no single nucleotide.",
            self.strain_sum, self.energy_total, pct
        )
    }

    /// What the shift-from-built ramp encodes: the **percentile rank** of the displacement in
    /// nm, not the raw distance, so hue is comparable across designs but not proportional.
    #[must_use]
    pub fn displacement_caveat(&self) -> String {
        let (lo, hi) = self
            .displacement_nm
            .iter()
            .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
        if self.displacement_nm.is_empty() {
            return "Displacement: no coordinates.".to_string();
        }
        let mean = self.displacement_nm.iter().sum::<f32>() / self.displacement_nm.len() as f32;
        if self.displacement_spread <= colour::FLAT_SPREAD_EPS {
            return format!("Displacement from the drawn model: uniform ({lo:.4}-{hi:.4} nm).");
        }
        format!(
            "Displacement from the drawn model: {lo:.3}-{hi:.3} nm, mean {mean:.3} nm. \
             Color by percentile rank."
        )
    }

    /// KL statistics grouped by failure mode.
    #[must_use]
    pub fn kl_stats(&self) -> KlStats {
        let mut groups: HashMap<FailureMode, Vec<&KlUnit>> = HashMap::new();
        for u in &self.kl_units {
            groups.entry(u.failure_mode()).or_default().push(u);
        }
        let order = [
            FailureMode::Formed,
            FailureMode::MisRegistered,
            FailureMode::Travelled,
            FailureMode::GapOpen,
            FailureMode::LeftOpen,
        ];
        let by_mode = order
            .into_iter()
            .filter_map(|m| {
                let g = groups.remove(&m)?;
                let n = g.len() as f64;
                let gap = g.iter().map(|u| u.gap_ang).sum::<f64>() / n;
                let tw = g.iter().map(|u| u.twist_error_deg).sum::<f64>() / n;
                Some((m, g.len(), gap, tw))
            })
            .collect();
        KlStats { by_mode }
    }

    /// Per-nucleotide color under a given mode.
    #[must_use]
    pub fn colours(&self, mode: ColourMode, strain_cap: f32) -> Vec<Rgb> {
        let neutral = colour::srgb_hex(palette::NEUTRAL);
        (0..self.n_nt)
            .map(|i| match mode {
                ColourMode::Strain => colour::thermal_capped(self.strain[i], strain_cap),
                ColourMode::BendChange => {
                    if self.bend_unmeasured[i] {
                        // Not "unbent" — unmeasured. Colouring these ramp-cold
                        // shows a physical finding where there is none.
                        neutral
                    } else {
                        colour::thermal_capped(self.bend_change_deg[i], colour::BEND_CAP_DEG)
                    }
                }
                ColourMode::Displacement => {
                    if self.displacement_spread > colour::FLAT_SPREAD_EPS {
                        colour::diverging(self.displacement_rank[i])
                    } else {
                        colour::diverging(0.0)
                    }
                }
                ColourMode::Flexibility => {
                    let (lo, hi) = self.rmsf_range;
                    match self.rmsf_nm.get(i) {
                        // Too loose to measure: the loosest, at the top of the ramp.
                        Some(_) if self.rmsf_undetermined[i] => colour::flexibility(hi, lo, hi),
                        Some(&r) => colour::flexibility(r, lo, hi),
                        None => neutral,
                    }
                }
                ColourMode::FiveToThree => colour::strand_ramp(self.strand_frac[i]),
                ColourMode::KlRole => match self.kl_of[i].map(|k| &self.kl_units[k as usize]) {
                    None => neutral,
                    Some(u) if u.formed => colour::srgb_hex(palette::BLUE),
                    Some(u) if u.declared_open => colour::srgb_hex(palette::RED),
                    Some(_) => colour::srgb_hex(palette::AMBER),
                },
                ColourMode::Uniform => colour::srgb_hex(palette::STRAND),
                ColourMode::Reference => match self.reference_ang.get(i) {
                    Some(&d) if d.is_finite() => colour::thermal_capped(d, self.reference_cap_ang),
                    _ => neutral,
                },
            })
            .collect()
    }

    /// A strain cap from a high percentile of the observed strain, floored, so designs stay
    /// comparable while a single outlier does not flatten the map.
    #[must_use]
    pub fn strain_cap(&self) -> f32 {
        let mut v: Vec<f32> = self.strain.iter().copied().filter(|x| x.is_finite()).collect();
        if v.is_empty() {
            return 1.0;
        }
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let p95 = v[(v.len() * 95 / 100).min(v.len() - 1)];
        p95.max(1e-6)
    }
}

/// Each nucleotide's place along its own strand, 0 at its 5' end to 1 at its 3' end: nucleotides
/// are numbered 5' to 3' within a strand. `n` nucleotides that are whole copies of `strands`
/// (an assembly) repeat it copy by copy; any other count is read as one strand.
#[must_use]
pub fn strand_fractions(strands: &rnatwine_core::model::strands::Strands, n: usize) -> Vec<f32> {
    let tile = strands.n_nt();
    let one = |len: usize, k: usize| if len > 1 { k as f32 / (len - 1) as f32 } else { 0.0 };
    if tile == 0 || !n.is_multiple_of(tile) {
        return (0..n).map(|i| one(n, i)).collect();
    }
    let mut frac = vec![0.0; n];
    for chain in strands.chains() {
        for (k, &i) in chain.iter().enumerate() {
            for copy in 0..n / tile {
                frac[copy * tile + i] = one(chain.len(), k);
            }
        }
    }
    frac
}

/// The nucleotide `i` pairs with in `bonds`: its base-pair partner, else its kissing-loop
/// partner. `None` for an unpaired nucleotide.
#[must_use]
pub fn pair_partner(bonds: &[Bond], i: usize) -> Option<usize> {
    let i = u32::try_from(i).ok()?;
    let other = |b: &Bond| match (b.i == i, b.j == i) {
        (true, _) => Some(b.j),
        (_, true) => Some(b.i),
        _ => None,
    };
    let kl = |k: BondKind| matches!(k, BondKind::KlFormed | BondKind::KlUnformed);
    bonds
        .iter()
        .filter(|b| b.kind == BondKind::Rung)
        .find_map(other)
        .or_else(|| bonds.iter().filter(|b| kl(b.kind)).find_map(other))
        .map(|p| p as usize)
}

/// Where a view centered on nucleotide `i` looks: midway between it and `partner`, or at `i`
/// alone. `None` when `i` (or the partner) is not in `pos`.
#[must_use]
pub fn pair_centre(pos: &[Vec3], i: usize, partner: Option<usize>) -> Option<Vec3> {
    let a = *pos.get(i)?;
    Some(match partner {
        Some(p) => {
            let b = *pos.get(p)?;
            [(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5, (a[2] + b[2]) * 0.5]
        }
        None => a,
    })
}

/// Build a scene from a solved case. `energy_total` and `per_vertex` must come from the same
/// `energy_gradient_full` call, so the strain map and caption agree.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn build_scene(
    name: &str,
    case: &RelaxationCase,
    pos_relaxed: &Positions,
    report: &RelaxationReport,
    energy_total: f64,
    per_vertex: &[f64],
    bkls: &[BklUnit],
) -> Scene {
    let n = pos_relaxed.len();

    // One canonical frame, derived from the relaxed structure, is applied to
    // both geometries so the overlay shows only structural difference.
    let frame = canonical_frame(pos_relaxed, None);
    let built_framed = {
        let f = canonical_frame(&case.pos_built, Some(pos_relaxed));
        // Force the relaxed structure's flips onto the built cloud so both share
        // one frame exactly.
        let raw =
            rnatwine_core::analysis::report::principal_frame(&case.pos_built, Some(pos_relaxed));
        let _ = f;
        (0..raw.len())
            .map(|i| {
                let r = raw.row(i);
                [
                    (r[0] * frame.flips[0]) as f32,
                    (r[1] * frame.flips[1]) as f32,
                    (r[2] * frame.flips[2]) as f32,
                ]
            })
            .collect::<Vec<Vec3>>()
    };
    let pos: Vec<Vec3> = (0..n)
        .map(|i| {
            let r = frame.pos.row(i);
            [r[0] as f32, r[1] as f32, r[2] as f32]
        })
        .collect();

    // Connectivity comes from the KL list; openness from the geometry-derived open-loop list, not `dE`.
    let detail_by_key: HashMap<&str, &KlDetail> =
        report.kl.iter().map(|d| (d.key.as_str(), d)).collect();
    let open_keys: std::collections::HashSet<&str> =
        case.open_loops.iter().map(|k| k.key.as_str()).collect();
    // A rung that is really an undeclared bKL pair must be drawn as one.
    let mut bkl_pair_of: HashMap<(usize, usize), u32> = HashMap::new();
    for (idx, u) in bkls.iter().enumerate() {
        for &(a, b) in &u.pairs {
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            bkl_pair_of.insert((lo as usize, hi as usize), idx as u32);
        }
    }

    let mut kl_units: Vec<KlUnit> = Vec::with_capacity(case.kissing_loops.len());
    let mut kl_of: Vec<Option<u32>> = vec![None; n];
    for kl in &case.kissing_loops {
        let d = detail_by_key.get(kl.key.as_str());
        let idx = kl_units.len() as u32;
        let mut members: Vec<u32> = Vec::with_capacity(kl.pairs.len() * 2);
        for &(a, b) in &kl.pairs {
            for x in [a, b] {
                if x < n {
                    members.push(x as u32);
                    kl_of[x] = Some(idx);
                }
            }
        }
        members.sort_unstable();
        members.dedup();
        kl_units.push(KlUnit {
            key: kl.key.clone(),
            members,
            pairs: kl.pairs.iter().map(|&(a, b)| (a as u32, b as u32)).collect(),
            gap_ang: d.map_or(f64::NAN, |d| d.gap_ang),
            twist_error_deg: d.map_or(f64::NAN, |d| d.twist_error_deg),
            formed: d.is_some_and(|d| d.formed),
            was_closed: d.is_some_and(|d| d.was_closed),
            declared_open: open_keys.contains(kl.key.as_str()),
            left_open: !case.restrains(&kl.key),
        });
    }

    // Pairs belonging to a KL are drawn as KL bonds rather than rungs, so the
    // solve target is not hidden inside the base-pair layer.
    let mut kl_bond_of: HashMap<(usize, usize), u32> = HashMap::new();
    for (idx, u) in kl_units.iter().enumerate() {
        for &(a, b) in &u.pairs {
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            kl_bond_of.insert((lo as usize, hi as usize), idx as u32);
        }
    }

    let mut bonds: Vec<Bond> = Vec::with_capacity(case.edges.len());
    let mut backbone_bonds: Vec<Bond> = Vec::new();
    for (&(a, b), &cls) in case.edges.iter().zip(case.edge_class.iter()) {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        // Cross-diagonals give torsional rigidity but aren't physical bonds — omitted from drawing.
        let kind = match cls {
            EdgeClass::Backbone => BondKind::Backbone,
            EdgeClass::Crossov => BondKind::Crossover,
            EdgeClass::Rung => BondKind::Rung,
            EdgeClass::DiagonalT | EdgeClass::DiagonalB => continue,
        };
        let bond = Bond { i: lo as u32, j: hi as u32, kind, kl: None };
        if matches!(kind, BondKind::Backbone | BondKind::Crossover) {
            backbone_bonds.push(bond);
        }
        // A rung that is really an undeclared bKL pair becomes a bKL bond.
        if kind == BondKind::Rung && bkl_pair_of.contains_key(&(lo, hi)) {
            bonds.push(Bond { i: lo as u32, j: hi as u32, kind: BondKind::Bkl, kl: None });
            continue;
        }
        // A rung that is also a KL pair becomes a KL bond.
        if kind == BondKind::Rung {
            if let Some(&k) = kl_bond_of.get(&(lo, hi)) {
                let formed = kl_units[k as usize].formed;
                bonds.push(Bond {
                    i: lo as u32,
                    j: hi as u32,
                    kind: if formed { BondKind::KlFormed } else { BondKind::KlUnformed },
                    kl: Some(k),
                });
                continue;
            }
        }
        bonds.push(bond);
    }
    // An open KL carries no stack edges, so its pairs are exactly the ones
    // missing here; they must still be drawn, as a gap spanned by a marker.
    let drawn: std::collections::HashSet<(u32, u32)> = bonds.iter().map(|b| (b.i, b.j)).collect();
    for (idx, u) in kl_units.iter().enumerate().filter(|(_, u)| !u.left_open) {
        for &(a, b) in &u.pairs {
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            if !drawn.contains(&(lo, hi)) {
                bonds.push(Bond {
                    i: lo,
                    j: hi,
                    kind: if u.formed { BondKind::KlFormed } else { BondKind::KlUnformed },
                    kl: Some(idx as u32),
                });
            }
        }
    }

    let stack_of = stack_assignment(n, &case.segments);
    let strain: Vec<f32> = per_vertex.iter().map(|&x| x as f32).collect();
    let strain_sum: f64 = per_vertex.iter().sum();

    let built_rows: Vec<[f64; 3]> = (0..n).map(|i| case.pos_built.row(i)).collect();
    let relaxed_rows: Vec<[f64; 3]> = (0..n).map(|i| pos_relaxed.row(i)).collect();
    let breaks = break_set(&built_rows);
    let (c0, m0) = curvature(&built_rows, &breaks, BEND_W);
    let (c1, _) = curvature(&relaxed_rows, &breaks, BEND_W);
    let bend_change_deg: Vec<f32> = (0..n).map(|i| ((c1[i] - c0[i]).abs()) as f32).collect();
    let bend_unmeasured: Vec<bool> = m0.iter().map(|&m| !m).collect();

    // Displacement uses Kabsch-aligned built geometry, matching `report::check`'s rmsd_nm.
    let aligned = rnatwine_core::geom::Positions::from_rows(&rnatwine_core::linalg::align_onto(
        &relaxed_rows,
        &built_rows,
    ));
    let displacement_nm: Vec<f32> = (0..n)
        .map(|i| {
            let d = sub_f64(aligned.row(i), case.pos_built.row(i));
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() as f32
        })
        .collect();
    let (displacement_rank, displacement_spread) = colour::percentile_ranks(&displacement_nm);

    let bounds = Bounds::of(&pos);
    let (copy_starts, copy_joins) = match case.assembly.as_ref() {
        Some(p) if p.copies > 1 && p.layout.range(p.copies - 1).end == n => (
            (0..p.copies).map(|k| p.layout.range(k).start).collect(),
            p.joins.iter().map(|j| (j.a.copy, j.b.copy)).collect(),
        ),
        _ => (Vec::new(), Vec::new()),
    };

    Scene {
        name: name.to_string(),
        n_nt: n,
        pos,
        pos_built: built_framed,
        bonds,
        backbone_bonds,
        kl_units,
        bkl_units: bkls.to_vec(),
        kl_of,
        stack_of,
        strain,
        strain_sum,
        energy_total,
        bend_change_deg,
        bend_unmeasured,
        displacement_nm,
        displacement_rank,
        displacement_spread,
        strand_frac: strand_fractions(&case.strands, n),
        rmsf_nm: Vec::new(),
        rmsf_undetermined: Vec::new(),
        rmsf_range: (0.0, 0.0),
        reference_ang: Vec::new(),
        reference_cap_ang: 1.0,
        copy_starts,
        copy_joins,
        clashes: report.clash_pairs.clone(),
        frame: frame.clone(),
        report_summary: ReportSummary {
            energy: report.energy_final,
            termination: report.termination.as_str().to_string(),
            termination_label: report.termination_label(),
            stalled: report.stalled,
            n_iter: report.n_iter,
            kl_formed: (report.kl_formed_n(), report.kl_total()),
            kl_unpaired: report.unpaired_kl.len(),
            kl_unpaired_partner_in_structure: report
                .unpaired_kl
                .iter()
                .filter(|u| {
                    u.class == rnatwine_core::io::pyfurnace_pk::UnpairedKlClass::PartnerInStructure
                })
                .count(),
            n_clashes: report.n_clashes_045,
            n_contacts_soft: report.clash_pairs.len() - report.n_clashes_045,
            rmsd_nm: report.rmsd_nm,
            stacks: (report.stacks_disturbed, report.stacks_total),
            winding_defects: report.winding_defects,
            closest_nonbonded_nm: report.closest_nonbonded_nm,
        },
        bounds,
        frame_flips: frame.flips,
        frame_reference_nt: frame.reference_nt,
    }
}

fn sub_f64(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Stack index per nucleotide from the case's helix segments, `-1` outside.
fn stack_assignment(n: usize, segments: &[Vec<(usize, usize)>]) -> Vec<i32> {
    let mut out = vec![-1i32; n];
    for (s, seg) in segments.iter().enumerate() {
        for &(i, j) in seg {
            for x in [i, j] {
                if x < n {
                    out[x] = s as i32;
                }
            }
        }
    }
    out
}

/// Indices `i` where the step `i -> i+1` exceeds [`BREAK_NM`], from the built coordinates.
fn break_set(p: &[[f64; 3]]) -> Vec<bool> {
    let n = p.len();
    let mut b = vec![false; n];
    for i in 0..n.saturating_sub(1) {
        let d = sub_f64(p[i + 1], p[i]);
        if (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() > BREAK_NM {
            b[i] = true;
        }
    }
    b
}

/// Turn angle across a +/-`w` window, degrees, and a per-index measured flag; triples
/// spanning a break or within `w` of an end are unmeasured, never "unbent".
fn curvature(p: &[[f64; 3]], breaks: &[bool], w: usize) -> (Vec<f64>, Vec<bool>) {
    let n = p.len();
    let mut t = vec![0.0f64; n];
    let mut measured = vec![false; n];
    if n < 2 * w + 1 {
        return (t, measured);
    }
    // The window is `[i - w, i + w)`, half-open; `i + w` is in bounds because
    // `i < n - w`.
    'outer: for i in w..n - w {
        if breaks[i - w..i + w].iter().any(|&b| b) {
            continue 'outer;
        }
        let a = to_f32(sub_f64(p[i], p[i - w]));
        let b = to_f32(sub_f64(p[i + w], p[i]));
        let (na, nb) = (length(a), length(b));
        if na < 1e-9 || nb < 1e-9 {
            continue;
        }
        let c = (dot(a, b) / (na * nb)).clamp(-1.0, 1.0);
        t[i] = f64::from(c.acos().to_degrees());
        measured[i] = true;
    }
    (t, measured)
}

fn to_f32(v: [f64; 3]) -> Vec3 {
    [v[0] as f32, v[1] as f32, v[2] as f32]
}

/// Orthonormal basis with `z` along `axis`, for cylinder orientation.
#[must_use]
pub fn basis_from_axis(axis: Vec3) -> (Vec3, Vec3) {
    let z = axis;
    // Reference chosen least aligned with z — a fixed [0,1,0] axis gives NaNs for vertical bonds.
    let r = if z[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let x = crate::math::normalize_or(cross(r, z), [1.0, 0.0, 0.0]);
    let y = cross(z, x);
    (x, y)
}

/// The drawn coordinates for a mid-solve iterate `x`: `x` (nm, three per nucleotide, in
/// order) superposed on `built`, so the view holds still while the structure moves, and each
/// nucleotide's distance from `built` after the fit. `None` when `x` is not `built.len()`
/// nucleotides, as for an assembly drawn against one copy's drawing, or not finite.
#[must_use]
pub fn live_frame(built: &[Vec3], x: &[f64]) -> Option<(Vec<Vec3>, Vec<f32>)> {
    let n = built.len();
    if n == 0 || x.len() != 3 * n || x.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let mobile: Vec<[f64; 3]> = x.as_chunks::<3>().0.to_vec();
    let target: Vec<[f64; 3]> =
        built.iter().map(|p| [f64::from(p[0]), f64::from(p[1]), f64::from(p[2])]).collect();
    let aligned = rnatwine_core::linalg::align_onto(&mobile, &target);
    let mut pos = Vec::with_capacity(n);
    let mut disp = Vec::with_capacity(n);
    for (i, t) in target.iter().enumerate() {
        let a = aligned[i];
        let d = [a[0] - t[0], a[1] - t[1], a[2] - t[2]];
        pos.push([a[0] as f32, a[1] as f32, a[2] as f32]);
        disp.push((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() as f32);
    }
    Some((pos, disp))
}

impl Scene {
    /// Draw the mid-solve iterate `x` in place of the current coordinates ([`live_frame`]).
    /// Displacement is recomputed from it; clashes, which describe the old geometry, are
    /// cleared; strain and bend stay those of the geometry the scene was built at. `false`,
    /// and the scene unchanged, when `x` does not match it.
    pub fn show_iterate(&mut self, x: &[f64]) -> bool {
        let Some((pos, disp)) = live_frame(&self.pos_built, x) else {
            return false;
        };
        let (rank, spread) = colour::percentile_ranks(&disp);
        self.pos = pos;
        self.displacement_nm = disp;
        self.displacement_rank = rank;
        self.displacement_spread = spread;
        self.clashes.clear();
        true
    }

    /// Make the drawn coordinates the reference too: displacement then reads from them, and a
    /// live iterate is superposed on them ([`Self::show_iterate`]).
    pub fn rebase_on_drawn(&mut self) {
        self.pos_built = self.pos.clone();
        self.displacement_nm = vec![0.0; self.pos.len()];
        let (rank, spread) = colour::percentile_ranks(&self.displacement_nm);
        self.displacement_rank = rank;
        self.displacement_spread = spread;
    }

    /// Exchange the drawn and built coordinates: a relaxed scene then draws the geometry its
    /// relax started from, and a second call draws the relaxed one again. Displacement is
    /// symmetric and stays valid; clashes still describe the relaxed geometry.
    /// Adopt a thermal spread computed at this scene's relaxed geometry. One of another size
    /// is dropped: it belongs to another structure.
    pub fn set_flexibility(&mut self, spread: Option<&rnatwine_core::solve::modes::Spread>) {
        match spread.filter(|sp| sp.rmsf_nm.len() == self.n_nt) {
            Some(sp) => {
                self.rmsf_nm = sp.rmsf_nm.iter().map(|&r| r as f32).collect();
                self.rmsf_undetermined = sp.undetermined.clone();
                let mut seen: Vec<f32> = self
                    .rmsf_nm
                    .iter()
                    .zip(&self.rmsf_undetermined)
                    .filter(|(r, u)| !**u && r.is_finite())
                    .map(|(r, _)| *r)
                    .collect();
                seen.sort_by(f32::total_cmp);
                let at = |p: f32| seen[((seen.len() - 1) as f32 * p).round() as usize];
                // A floor under the low end keeps the log scale's range open.
                self.rmsf_range = if seen.is_empty() {
                    (0.0, 0.0)
                } else {
                    (at(0.02).max(RMSF_FLOOR_NM), at(0.98).max(RMSF_FLOOR_NM))
                };
            }
            None => {
                self.rmsf_nm.clear();
                self.rmsf_undetermined.clear();
                self.rmsf_range = (0.0, 0.0);
            }
        }
    }

    /// What the flexibility ramp shows, for the caption under the colour menu.
    #[must_use]
    pub fn flexibility_caveat(&self) -> String {
        if self.rmsf_nm.is_empty() {
            return "Flexibility is computed for the relaxed structure.".to_string();
        }
        let (lo, hi) = self.rmsf_range;
        let n_un = self.rmsf_undetermined.iter().filter(|&&u| u).count();
        let loose = match n_un {
            0 => String::new(),
            n => format!(" {n} undetermined (red)."),
        };
        format!(
            "Harmonic RMSF at 310 K, log scale: teal \u{2264} {lo:.2} nm, red \u{2265} \
             {hi:.2} nm.{loose}"
        )
    }

    /// Carry each nucleotide's distance from a reference, A, and the distance the colors top
    /// out at; `None` clears it. Ignored unless there is one distance per nucleotide.
    pub fn set_reference(&mut self, per_nt: Option<(&[f32], f32)>) {
        match per_nt.filter(|(d, _)| d.len() == self.n_nt) {
            Some((d, cap)) => {
                self.reference_ang = d.to_vec();
                self.reference_cap_ang = cap.max(f32::MIN_POSITIVE);
            }
            None => {
                self.reference_ang.clear();
                self.reference_cap_ang = 1.0;
            }
        }
    }

    pub fn swap_geometry(&mut self) {
        std::mem::swap(&mut self.pos, &mut self.pos_built);
    }
}

#[cfg(test)]
#[path = "tests/scene.rs"]
mod tests;
