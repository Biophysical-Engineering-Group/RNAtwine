//! The renderable model: a solved [`RelaxationCase`] plus its report, reduced to
//! per-nucleotide scalars and a classified bond list.
//!
//! This module owns every decision about what the picture means; the renderer
//! below it knows only about spheres and cylinders.
//!
//! [`BondKind`] has five variants because base-pair rungs and kissing-loop
//! outcomes must be visually distinct from ordinary backbone:
//!
//! | kind | colour | meaning |
//! |---|---|---|
//! | `Backbone` | ramp | the chain itself |
//! | `Crossover` | green | a covalent step that jumps helices |
//! | `Rung` | grey, thin | a base pair — structure, not chain |
//! | `KlFormed` | blue, thick | a KL that passes the twist-register test |
//! | `KlUnformed` | red, thick | a KL whose gap closed but whose register did not |
//!
//! `kl_formed` is a 5-degree twist-register test, not a distance test: a loop
//! whose rung gap has closed can still fail on register. [`KlUnit`] therefore
//! carries gap and twist error alongside `formed`, and [`KlUnit::failure_mode`]
//! distinguishes registration failure from travel failure so the two
//! populations are never collapsed or averaged together.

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
    /// Covalent step that jumps between helices — Python's `"crossov"`.
    Crossover,
    /// A base pair.
    Rung,
    /// A kissing-loop pair that passes the twist-register test.
    KlFormed,
    /// A kissing-loop pair that does not. See the module docs: this is a
    /// register failure, which is usually **not** a distance failure.
    KlUnformed,
    /// A bulged kissing loop recovered from the dot-paren by `detect_bkls`
    /// rather than declared in the pseudoknot dict.
    ///
    /// A design can carry pseudoknot helices that belong to no declared KL. Their
    /// pairs are in `case.pairs` and `case.edges`, so the model restrains them as
    /// ordinary base pairs; without this class they also *draw* as ordinary rungs,
    /// visually identical to the duplex rungs around them.
    Bkl,
}

impl BondKind {
    /// Cylinder radius, nm. Set from the HTML viewer's stick radii, which are in
    /// Angstrom there (1.05 / 0.30 / 0.55) and nm here.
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

    /// The fixed colour for classes that do not take the per-nucleotide ramp.
    /// `None` means "inherit the endpoint nucleotides' colours".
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
            Self::KlUnformed => "KL not registered",
            Self::Bkl => "bKL (undeclared)",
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
    /// Draw class.
    pub kind: BondKind,
    /// Index into [`Scene::kl_units`] when this bond belongs to a KL.
    pub kl: Option<u32>,
}

/// How a kissing loop failed to form, when it did.
///
/// A loop with a small twist error is in contact and merely mis-registered; a
/// loop with a large twist error had to travel across the structure. Averaging
/// the two produces a number that describes neither.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FailureMode {
    /// Passes the twist-register test.
    Formed,
    /// Gap closed, register off by less than [`TRAVELLED_TWIST_DEG`].
    MisRegistered,
    /// Register off by more than [`TRAVELLED_TWIST_DEG`]: the loop travelled.
    Travelled,
    /// The rung gap itself is still open. Distinguished from the two above
    /// because those have *closed* gaps.
    GapOpen,
}

impl FailureMode {
    /// Legend label.
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Formed => "formed",
            Self::MisRegistered => "mis-registered",
            Self::Travelled => "travelled",
            Self::GapOpen => "gap open",
        }
    }
}

/// Twist error above which a failure is classed as [`FailureMode::Travelled`].
///
/// This is a reporting split, not a physics threshold: `formed` remains
/// `report::check`'s 5-degree test, untouched.
pub const TRAVELLED_TWIST_DEG: f64 = 45.0;

/// A rung gap above this (A) counts as still open. `report::check` closes
/// loops to 10.03 A, so a gap near this threshold is a genuinely open loop,
/// not a mis-registered one.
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
    /// Whether the loop is in the case's *open* list — geometry-derived, from
    /// the max rung gap. Openness never comes from `dE`; `dE == 0.0` occurs on
    /// closed loops in the wild.
    pub declared_open: bool,
}

impl KlUnit {
    /// Which population this loop belongs to.
    #[must_use]
    pub fn failure_mode(&self) -> FailureMode {
        if self.formed {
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
        format!(
            "{}: gap {:.3} A, twist err {:.3} deg — {}{}",
            self.key,
            self.gap_ang,
            self.twist_error_deg,
            self.failure_mode().label(),
            if self.declared_open {
                " [geometrically open]"
            } else {
                ""
            }
        )
    }
}

/// Per-population KL statistics. Reported per [`FailureMode`] rather than
/// pooled, so registration failures and travel failures are never averaged together.
#[derive(Debug, Clone, Default)]
pub struct KlStats {
    /// `(mode, count, mean gap A, mean twist error deg)`.
    pub by_mode: Vec<(FailureMode, usize, f64, f64)>,
}

/// One bulged kissing loop recovered from the dot-paren rather than declared in
/// the pseudoknot dict.
///
/// Distinct from [`KlUnit`]: a bKL is not in `case.kissing_loops`, carries no
/// `KlDetail`, and therefore has no `formed` boolean and no twist-register
/// test — `report::check` never scores it.
#[derive(Debug, Clone)]
pub struct BklUnit {
    /// Its base pairs.
    pub pairs: Vec<(u32, u32)>,
    /// Mean pair distance, Angstrom, at the geometry `detect_bkls` was given.
    /// `None` when the detector was called without coordinates.
    pub mean_pair_ang: Option<f64>,
    /// Strand-rise asymmetry, Angstrom. The robust geometric marker
    /// distinguishing a bKL from a standard KL; a pair-distance window alone
    /// is not sufficient to classify them.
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
            self.mean_pair_ang
                .map_or("n/a".into(), |v| format!("{v:.3} A")),
            self.rise_asymmetry_ang
                .map_or("n/a".into(), |v| format!("{v:.3} A")),
        )
    }
}

/// Which per-nucleotide scalar drives the colour ramp.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColourMode {
    /// Truss strain from `energy_gradient`'s `per_vertex` split.
    ///
    /// **Not a partition of the total energy** — see [`Scene::strain_caveat`].
    Strain,
    /// Change in local backbone curvature between built and relaxed.
    BendChange,
    /// Displacement from the built geometry, percentile-ranked.
    Displacement,
    /// One hue per helical stack.
    Stack,
    /// KL role: formed / unformed / open / not in a KL.
    KlRole,
    /// Flat.
    Uniform,
}

impl ColourMode {
    /// All modes, in menu order.
    #[must_use]
    pub fn all() -> [Self; 6] {
        [
            Self::Strain,
            Self::BendChange,
            Self::Displacement,
            Self::Stack,
            Self::KlRole,
            Self::Uniform,
        ]
    }

    /// Menu label.
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Strain => "truss strain",
            Self::BendChange => "bending change",
            Self::Displacement => "shift from built",
            Self::Stack => "helical stack",
            Self::KlRole => "KL role",
            Self::Uniform => "uniform",
        }
    }
}

/// Window half-width for the curvature map, in nucleotides.
///
/// Below `W = 3` the map comes out blank: the model moves whole base-pair
/// steps and adjacent-triple angles are preserved almost exactly, so a
/// narrower window registers almost no change.
pub const BEND_W: usize = 3;

/// A consecutive-index step longer than this (nm) is a strand break, not a
/// bond: consecutive indices in an oxDNA file are not necessarily bonded.
pub const BREAK_NM: f64 = 0.9;

/// Everything the renderer and the UI read.
pub struct Scene {
    /// Design name, for titles and filenames.
    pub name: String,
    /// Nucleotide count.
    pub n_nt: usize,
    /// Relaxed coordinates in the canonical viewing frame, nm, `f32`.
    pub pos: Vec<Vec3>,
    /// Built coordinates in the **same** frame — projected with the relaxed
    /// structure as the reference so the overlay is a like-for-like comparison
    /// rather than two independently-framed structures.
    pub pos_built: Vec<Vec3>,
    /// Classified bonds at the relaxed geometry.
    pub bonds: Vec<Bond>,
    /// Backbone-only bond list, for the built overlay.
    pub backbone_bonds: Vec<Bond>,
    /// Kissing loops.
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
    /// Nucleotides whose curvature could not be measured (within `BEND_W` of a
    /// strand break or an array end). These are **not** unbent, so they are
    /// tracked and drawn in the neutral grey instead of ramp-cold.
    pub bend_unmeasured: Vec<bool>,
    /// Displacement from built, nm, per nucleotide.
    pub displacement_nm: Vec<f32>,
    /// Percentile ranks of `displacement_nm`, and their spread.
    pub displacement_rank: Vec<f32>,
    /// Observed displacement spread, for the flat-colour guard.
    pub displacement_spread: f32,
    /// Hard clashes from the report, indices and distances.
    pub clashes: Vec<Clash>,
    /// The canonical frame the coarse coordinates were mapped into.
    ///
    /// Carried so other points in the design's own coordinates (e.g. PDB atoms)
    /// can be brought into the same frame: [`Self::pos`] is principal-axis
    /// projected, so drawing untransformed coordinates alongside it puts a
    /// correct-looking molecule in the wrong place. The offset is not
    /// proportional to structure size, so a small design looking roughly right
    /// is not evidence the transform was applied.
    pub frame: crate::camera::CanonicalFrame,
    /// The report itself, for the metrics panel.
    pub report_summary: ReportSummary,
    /// World-space bounds of the relaxed structure.
    pub bounds: Bounds,
    /// Axis flips the canonical frame applied, and the nucleotide that decided
    /// each. Surfaced so a run that framed differently says so.
    pub frame_flips: [f64; 3],
    /// Nucleotide that fixed each axis sign.
    pub frame_reference_nt: [Option<usize>; 3],
}

/// The metric block, flattened for display. All four metrics, never energy
/// alone — a low energy with 60 clashes is not a good structure.
#[derive(Debug, Clone)]
pub struct ReportSummary {
    /// Final energy.
    pub energy: f64,
    /// `'converged' | 'iteration_cap' | 'abnormal'`. Capped is not converged.
    pub termination: String,
    /// Iterations taken.
    pub n_iter: usize,
    /// KLs formed / total.
    pub kl_formed: (usize, usize),
    /// **Hard** clashes, under `CLASH_HARD_NM` = 0.45 nm; this is
    /// `report.n_clashes_045`, not `clash_pairs.len()`.
    ///
    /// `clash_pairs.len()` counts every contact within the wider
    /// `CLASH_CUTOFF_NM` = 0.60 nm reporting cutoff, and conflating the two
    /// overstates the problem: a structure can have contacts under 0.60 nm and
    /// zero under 0.45 nm.
    pub n_clashes: usize,
    /// Contacts between 0.45 and 0.60 nm — close, but not hard clashes. Reported
    /// separately rather than pooled, for the reason above.
    pub n_contacts_soft: usize,
    /// Kabsch-aligned RMSD from built, nm.
    pub rmsd_nm: f64,
    /// Stacks disturbed / total.
    pub stacks: (usize, usize),
    /// Closest non-bonded approach, nm.
    pub closest_nonbonded_nm: f64,
}

impl Scene {
    /// The label that must accompany any strain colouring.
    ///
    /// The `per_vertex` split is **not** a partition of the total energy: only
    /// stretch, bending and the point contact term are split per vertex, so
    /// every other term contributes nothing there and `per_vertex.sum() <
    /// energy`. The colouring shows *truss* strain, not total strain, and the
    /// caption must state this rather than implying the colours sum to the energy.
    #[must_use]
    pub fn strain_caveat(&self) -> String {
        let pct = if self.energy_total.abs() > 0.0 {
            100.0 * self.strain_sum / self.energy_total
        } else {
            f64::NAN
        };
        format!(
            "truss strain (stretch + bend) — {:.4} of {:.4} total energy ({:.1}%); \
             object terms are not split per vertex, so this is NOT a partition of E",
            self.strain_sum, self.energy_total, pct
        )
    }

    /// What the shift-from-built ramp encodes, with its units and its cap.
    ///
    /// The underlying quantity is |pos_relaxed - pos_built| per nucleotide in
    /// nm, but the colour is its **percentile rank**, not the distance — this
    /// makes it readable across designs whose absolute shifts differ by orders
    /// of magnitude, but means two nucleotides a hue apart have not
    /// necessarily moved by proportionally different amounts.
    ///
    /// A different quantity from [`Self::strain_caveat`] (truss strain); neither
    /// caption is reusable for the other mode.
    ///
    /// Below `colour::FLAT_SPREAD_EPS` of spread the ramp is deliberately flat
    /// rather than amplifying round-off into a false pattern.
    #[must_use]
    pub fn displacement_caveat(&self) -> String {
        let (lo, hi) = self
            .displacement_nm
            .iter()
            .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &x| {
                (a.min(x), b.max(x))
            });
        if self.displacement_nm.is_empty() {
            return "shift from built — no coordinates".to_string();
        }
        let mean = self.displacement_nm.iter().sum::<f32>() / self.displacement_nm.len() as f32;
        if self.displacement_spread <= colour::FLAT_SPREAD_EPS {
            return format!(
                "shift from built — FLAT: spread {:.2e} nm is below the ramp threshold, so \
                 every nucleotide draws at mid-ramp rather than amplifying round-off into a \
                 pattern (span {lo:.4}-{hi:.4} nm)",
                self.displacement_spread
            );
        }
        format!(
            "shift from built = |relaxed - built| per nucleotide, PERCENTILE-RANKED — \
             span {lo:.3}-{hi:.3} nm, mean {mean:.3} nm. The colour is the rank, not the \
             distance; this is displacement, NOT the truss strain the strain mode shows"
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

    /// Per-nucleotide colour under a given mode.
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
                ColourMode::Stack => {
                    let s = self.stack_of[i];
                    if s < 0 {
                        neutral
                    } else {
                        let idx = (s as usize) % palette::STACKS.len();
                        colour::srgb_hex(palette::STACKS[idx])
                    }
                }
                ColourMode::KlRole => match self.kl_of[i].map(|k| &self.kl_units[k as usize]) {
                    None => neutral,
                    Some(u) if u.formed => colour::srgb_hex(palette::BLUE),
                    Some(u) if u.declared_open => colour::srgb_hex(palette::RED),
                    Some(_) => colour::srgb_hex(palette::AMBER),
                },
                ColourMode::Uniform => colour::srgb_hex(palette::BLUE),
            })
            .collect()
    }

    /// A strain cap that does not renormalise every structure to its own worst
    /// value. Uses a high percentile of the observed strain, floored, so two
    /// designs stay comparable while a single outlier does not flatten the map.
    #[must_use]
    pub fn strain_cap(&self) -> f32 {
        let mut v: Vec<f32> = self
            .strain
            .iter()
            .copied()
            .filter(|x| x.is_finite())
            .collect();
        if v.is_empty() {
            return 1.0;
        }
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let p95 = v[(v.len() * 95 / 100).min(v.len() - 1)];
        p95.max(1e-6)
    }

    /// Nucleotides participating in a hard clash.
    #[must_use]
    pub fn clash_nucleotides(&self) -> Vec<u32> {
        let mut v: Vec<u32> = self
            .clashes
            .iter()
            .flat_map(|c| [c.i as u32, c.j as u32])
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    }
}

/// Build a scene from a solved case.
///
/// `energy_total` and `per_vertex` must come from one `energy_gradient_full`
/// call at the relaxed geometry, so the strain map and its energy caption
/// agree.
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

    // Connectivity comes from the case's KL list, never from geometry. Openness
    // comes from the geometry-derived open-loop list (max rung gap); `dE` is not
    // consulted, since `dE == 0.0` occurs for genuine formed loops.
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
            pairs: kl
                .pairs
                .iter()
                .map(|&(a, b)| (a as u32, b as u32))
                .collect(),
            gap_ang: d.map_or(f64::NAN, |d| d.gap_ang),
            twist_error_deg: d.map_or(f64::NAN, |d| d.twist_error_deg),
            formed: d.is_some_and(|d| d.formed),
            was_closed: d.is_some_and(|d| d.was_closed),
            declared_open: open_keys.contains(kl.key.as_str()),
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
        // Cross-diagonals provide torsional rigidity but are not physical bonds;
        // drawing them would turn every duplex into an opaque ladder. They are
        // omitted here and reported in the stats panel instead.
        let kind = match cls {
            EdgeClass::Backbone => BondKind::Backbone,
            EdgeClass::Crossov => BondKind::Crossover,
            EdgeClass::Rung => BondKind::Rung,
            EdgeClass::DiagonalT | EdgeClass::DiagonalB => continue,
        };
        let bond = Bond {
            i: lo as u32,
            j: hi as u32,
            kind,
            kl: None,
        };
        if matches!(kind, BondKind::Backbone | BondKind::Crossover) {
            backbone_bonds.push(bond);
        }
        // A rung that is really an undeclared bKL pair becomes a bKL bond.
        if kind == BondKind::Rung && bkl_pair_of.contains_key(&(lo, hi)) {
            bonds.push(Bond {
                i: lo as u32,
                j: hi as u32,
                kind: BondKind::Bkl,
                kl: None,
            });
            continue;
        }
        // A rung that is also a KL pair becomes a KL bond.
        if kind == BondKind::Rung {
            if let Some(&k) = kl_bond_of.get(&(lo, hi)) {
                let formed = kl_units[k as usize].formed;
                bonds.push(Bond {
                    i: lo as u32,
                    j: hi as u32,
                    kind: if formed {
                        BondKind::KlFormed
                    } else {
                        BondKind::KlUnformed
                    },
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
    for (idx, u) in kl_units.iter().enumerate() {
        for &(a, b) in &u.pairs {
            let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
            if !drawn.contains(&(lo, hi)) {
                bonds.push(Bond {
                    i: lo,
                    j: hi,
                    kind: if u.formed {
                        BondKind::KlFormed
                    } else {
                        BondKind::KlUnformed
                    },
                    kl: Some(idx as u32),
                });
            }
        }
    }

    // ── per-nucleotide scalars ───────────────────────────────────────────────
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

    // Displacement is measured against the built geometry after Kabsch
    // alignment, matching `report::check`'s rmsd_nm; without alignment a rigid
    // rotation would read as motion everywhere.
    let aligned = rnatwine_core::analysis::report::kabsch_align(pos_relaxed, &case.pos_built);
    let displacement_nm: Vec<f32> = (0..n)
        .map(|i| {
            let d = sub_f64(aligned.row(i), case.pos_built.row(i));
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() as f32
        })
        .collect();
    let (displacement_rank, displacement_spread) = colour::percentile_ranks(&displacement_nm);

    let bounds = Bounds::of(&pos);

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
        clashes: report.clash_pairs.clone(),
        frame: frame.clone(),
        report_summary: ReportSummary {
            energy: report.energy_final,
            termination: report.termination.as_str().to_string(),
            n_iter: report.n_iter,
            kl_formed: (report.kl_formed_n(), report.kl_total()),
            n_clashes: report.n_clashes_045,
            n_contacts_soft: report.clash_pairs.len() - report.n_clashes_045,
            rmsd_nm: report.rmsd_nm,
            stacks: (report.stacks_disturbed, report.stacks_total),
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

/// Indices `i` where the step `i -> i+1` exceeds [`BREAK_NM`].
///
/// Detected from the built coordinates and used for both geometries, since a
/// break is a property of the design's topology, not of one relaxation.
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

/// Turn angle across a +/-`w` window, degrees, and a per-index measured flag.
///
/// Triples spanning a strand break are skipped, and so are indices within `w`
/// of either end. Unmeasured indices must not be painted as "unbent".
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
/// Exported because both the mesh and impostor paths need it.
#[must_use]
pub fn basis_from_axis(axis: Vec3) -> (Vec3, Vec3) {
    let z = axis;
    // Choose the reference least aligned with z, so the cross product is never
    // near-degenerate: a fixed [0,1,0] reference produces NaNs for a
    // perfectly vertical bond.
    let r = if z[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let x = crate::math::normalize_or(cross(r, z), [1.0, 0.0, 0.0]);
    let y = cross(z, x);
    (x, y)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(key: &str, gap: f64, twist: f64, formed: bool) -> KlUnit {
        KlUnit {
            key: key.into(),
            members: vec![],
            pairs: vec![],
            gap_ang: gap,
            twist_error_deg: twist,
            formed,
            was_closed: true,
            declared_open: false,
        }
    }

    #[test]
    fn the_5hta_and_6hbc_body_loops_classify_as_mis_registered_not_open() {
        // Rung gaps closing near 10.03 A with twist errors of 17-18 deg against a
        // 5 deg tolerance must classify as mis-registered, not open or failed.
        for twist in [17.1, 17.2, 17.3] {
            let u = unit("body", 10.031, twist, false);
            assert_eq!(
                u.failure_mode(),
                FailureMode::MisRegistered,
                "twist {twist}"
            );
            assert!(u.describe().contains("gap 10.031"));
            assert!(u.describe().contains("twist err"));
        }
    }

    #[test]
    fn the_6hbc_clasp_loop_is_a_separate_population_from_its_body_loops() {
        // A clasp loop with a small gap but large twist error is a separate
        // population from body loops with small gap and small twist error;
        // pooling them into one mean describes neither.
        let clasp = unit("clasp", 9.780, 80.707, false);
        assert_eq!(clasp.failure_mode(), FailureMode::Travelled);

        let scene_kls: Vec<KlUnit> = vec![
            unit("b1", 10.031, 17.2, false),
            unit("b2", 10.031, 17.3, false),
            unit("b3", 10.031, 17.2, false),
            unit("b4", 10.031, 17.3, false),
            clasp,
        ];
        let mut groups: HashMap<FailureMode, usize> = HashMap::new();
        for u in &scene_kls {
            *groups.entry(u.failure_mode()).or_default() += 1;
        }
        assert_eq!(groups.get(&FailureMode::MisRegistered), Some(&4));
        assert_eq!(groups.get(&FailureMode::Travelled), Some(&1));
        // The pooled mean must never be reported alone: it describes neither
        // population it was averaged from.
        let pooled: f64 =
            scene_kls.iter().map(|u| u.twist_error_deg).sum::<f64>() / scene_kls.len() as f64;
        assert!((29.0..31.0).contains(&pooled));
    }

    #[test]
    fn a_genuinely_open_bkl_loop_is_not_called_mis_registered() {
        // A genuinely open loop's max rung gap can exceed what its mean gap would
        // suggest; either way it must not land in the closed-gap population.
        for gap in [24.18, 24.63, 15.80, 16.06] {
            assert_eq!(
                unit("open", gap, 60.0, false).failure_mode(),
                FailureMode::GapOpen
            );
        }
    }

    #[test]
    fn formed_wins_over_every_other_classification() {
        assert_eq!(
            unit("k", 10.0, 1.0, true).failure_mode(),
            FailureMode::Formed
        );
    }

    #[test]
    fn curvature_skips_triples_that_span_a_strand_break() {
        // A break is not a bend: two straight segments meeting at a break must
        // not register as a sharp bend at the join.
        let mut p: Vec<[f64; 3]> = (0..10).map(|i| [f64::from(i) * 0.34, 0.0, 0.0]).collect();
        p.extend((0..10).map(|i| [50.0, f64::from(i) * 0.34, 0.0]));
        let b = break_set(&p);
        assert!(b[9], "the 50 nm jump should be detected as a break");
        let (t, measured) = curvature(&p, &b, BEND_W);
        for i in 0..p.len() {
            if measured[i] {
                assert!(t[i] < 1e-6, "index {i} registered a bend of {} deg", t[i]);
            }
        }
        assert!(
            !measured[9] && !measured[10],
            "break-spanning indices measured"
        );
    }

    #[test]
    fn unmeasured_curvature_is_flagged_rather_than_reported_as_zero() {
        let p: Vec<[f64; 3]> = (0..20).map(|i| [f64::from(i) * 0.34, 0.0, 0.0]).collect();
        let (_, measured) = curvature(&p, &break_set(&p), BEND_W);
        for i in 0..BEND_W {
            assert!(!measured[i], "leading index {i} claimed to be measured");
            assert!(!measured[p.len() - 1 - i]);
        }
        assert!(measured[BEND_W], "the first measurable index was skipped");
    }

    #[test]
    fn curvature_measures_a_real_bend() {
        // A 90-degree corner in the chain, well away from the ends.
        let mut p: Vec<[f64; 3]> = (0..12).map(|i| [f64::from(i) * 0.34, 0.0, 0.0]).collect();
        let last = p[11];
        p.extend((1..12).map(|i| [last[0], f64::from(i) * 0.34, 0.0]));
        let (t, m) = curvature(&p, &break_set(&p), BEND_W);
        assert!(
            m[11] && (t[11] - 90.0).abs() < 1.0,
            "corner read {} deg",
            t[11]
        );
    }

    #[test]
    fn a_cylinder_basis_is_orthonormal_even_for_a_world_axis_bond() {
        // A duplex axis lying exactly on a world axis must not NaN; a fixed
        // [0,1,0] reference would fail here.
        for axis in [
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            crate::math::normalize_or([0.3, -0.5, 0.81], [0.0, 0.0, 1.0]),
        ] {
            let (x, y) = basis_from_axis(axis);
            assert!(
                (length(x) - 1.0).abs() < 1e-5,
                "axis {axis:?}: |x| = {}",
                length(x)
            );
            assert!((length(y) - 1.0).abs() < 1e-5);
            assert!(dot(x, y).abs() < 1e-5 && dot(x, axis).abs() < 1e-5);
            assert!(
                crate::camera::is_right_handed(x, y, axis),
                "left-handed for {axis:?}"
            );
        }
    }

    #[test]
    fn bond_classes_have_distinct_radii_and_colours() {
        // Rungs and crossovers must be visually separable from backbone.
        let kinds = [
            BondKind::Backbone,
            BondKind::Crossover,
            BondKind::Rung,
            BondKind::KlFormed,
            BondKind::KlUnformed,
        ];
        for (a, b) in kinds.iter().zip(kinds.iter().skip(1)) {
            assert_ne!(a.label(), b.label());
        }
        assert!(BondKind::Rung.radius_nm() < BondKind::Backbone.radius_nm());
        assert!(BondKind::KlFormed.radius_nm() < BondKind::Backbone.radius_nm());
        assert_ne!(
            BondKind::KlFormed.fixed_colour(),
            BondKind::KlUnformed.fixed_colour()
        );
        assert_ne!(
            BondKind::Crossover.fixed_colour(),
            BondKind::Rung.fixed_colour()
        );
        assert!(
            BondKind::Backbone.fixed_colour().is_none(),
            "backbone must take the ramp"
        );
    }
}
