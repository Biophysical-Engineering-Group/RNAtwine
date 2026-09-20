//! Builds `RelaxationCase`s — elastic models plus kissing-loop restraints — from a
//! PyfuRNAce export, and classifies solver termination via `termination()`.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::error::{Error, Result};
use crate::geom::Positions;
use crate::io::elastic_build::{
    self as eb, CrossoverRestSource, DuplexRestSource, EdgeClass, EdgeSet,
};
use crate::io::pyfurnace_pk::{self as pk, KissingLoop};
use crate::model::kissing_loop as klmod;
use crate::model::kl_library as lib;
use crate::model::strands::Strands;
use crate::solve::ElasticModel;
use crate::units::OXU_TO_NM;

/// One entry of a KL template: two `(strand, offset)` sites, a rest length in nm and a
/// stiffness scale.
///
/// Strand is `{'i', 'j'}`, offset from the KL start, so the template is index-free.
/// `k_scale` is 1.0 on every template but the one whose deposit measures a per-distance
/// tolerance; it travels with the entry, so truncation and the phase gate carry it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TemplateEntry {
    /// First site: `(strand, offset)`.
    pub a: (Strand, usize),
    /// Second site.
    pub b: (Strand, usize),
    /// Rest length, nm.
    pub rest_nm: f64,
    /// Multiplier on the closing-restraint stiffness for this edge.
    pub k_scale: f64,
}

impl TemplateEntry {
    /// An entry at the full closing stiffness.
    #[must_use]
    pub fn new(a: (Strand, usize), b: (Strand, usize), rest_nm: f64) -> Self {
        Self { a, b, rest_nm, k_scale: 1.0 }
    }
}

/// Which side of a kissing loop a template site sits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    /// The forward half.
    I,
    /// The reverse half.
    J,
}

/// Where a case's KL template came from.
///
/// Never built from an OPEN KL — its register is undefined.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TemplateSource {
    /// Lifted from a CLOSED KL of this design.
    ThisDesign {
        /// The KL key it came from.
        key: String,
    },
    /// Lifted from a KL of an undeformed sibling design.
    Reference {
        /// The sibling's KL key — which is what Python's string records, not the
        /// sibling's path.
        key: String,
    },
    /// Last resort: a closed 6-bp helix read off the dot-bracket string.
    ///
    /// An export's `Pseudoknots info` block does not necessarily list every kissing loop.
    DotBracket {
        /// Bracket helices that measured closed.
        n_closed: usize,
        /// Bracket helices found in total.
        n_total: usize,
    },
    /// Built from the deposited-structure constants, with no design geometry.
    ///
    Deposited,
    /// Deposited cross-half plus deposited intra-half.
    ///
    DepositedIntra,
    /// Coarse cross-half plus deposited intra-half.
    ///
    CoarseIntra {
        /// The cross-half base was the baked 3HT motif, not a lift.
        baked_base: bool,
    },
    /// The BAKED 3HT motif — the terminal fallback, and never an error.
    /// Reached when nothing better is available. See [`klmod::kl_template_3ht`].
    Baked3ht,
    /// The deposited kissing-loop motif (PDB 7PTQ) on the centre-of-mass footing:
    /// an all-pairs cage over the 12 loop sites. See [`crate::model::kl_motif`].
    Motif,
}

impl TemplateSource {
    /// The exact `template_source` string.
    #[must_use]
    pub fn describe(&self) -> String {
        match self {
            Self::ThisDesign { key } => format!("closed KL {key} in this design"),
            Self::Reference { key } => format!("KL {key} in reference design"),
            Self::DotBracket { n_closed, n_total } => format!(
                "closed 6-bp helix from the dot-bracket ({n_closed} of {n_total} bracket helices measure closed)"
            ),
            Self::Deposited => "deposited structures (kl_template_deposited)".to_string(),
            Self::DepositedIntra => {
                "deposited structures + intra-half (kl_template_intra)".to_string()
            }
            Self::CoarseIntra { baked_base: false } => {
                "coarse cross-half + deposited intra-half".to_string()
            }
            Self::CoarseIntra { baked_base: true } => {
                "baked 3HT cross-half + deposited intra-half (built-in default base)".to_string()
            }
            Self::Baked3ht => {
                "baked 3HT motif (built-in default, no reference design needed)".to_string()
            }
            Self::Motif => "motif".to_string(),
        }
    }

    /// Whether this source is the built-in fallback rather than measured geometry
    /// from the design at hand or a reference.
    #[must_use]
    pub fn is_baked_default(&self) -> bool {
        // `CoarseIntra { baked_base: true }` counts: its cross-half rests ARE the
        // baked motif.
        matches!(self, Self::Baked3ht | Self::CoarseIntra { baked_base: true })
    }
}

/// Which kissing loops the closing cage reached, and why the rest did not.
///
/// Under the motif template every loop that passes the `min_kl_bp` / `skip_kl_keys`
/// gate is caged, closed at build or not, because the formed test scores every loop
/// against the motif. Every other template cages the open loops only.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CageCoverage {
    /// Keys of the caged loops, in `kissing_loops` order.
    pub caged: Vec<String>,
    /// The subset of `caged` that measured closed at the built geometry. Their built
    /// rung and diagonal stack edges are omitted; the cage supplies them at the motif's rests.
    pub closed_at_build: Vec<String>,
    /// Loops the cage did not reach, key -> why.
    pub uncaged: BTreeMap<String, String>,
    /// Caged loops on the branched motif ([`crate::model::bkl_motif`]): classified as a bKL
    /// by the dot-bracket and with every helix role read off the pair list.
    pub bkl_motif: Vec<String>,
    /// Loops the dot-bracket classified as a bKL that stayed on the KL motif, key -> why
    /// the roles could not be assigned. Never silent: the report names each.
    pub bkl_fallback: BTreeMap<String, String>,
    /// Why no bKL classification ran at all under `kl_bkl_motif`, when it did not.
    pub bkl_note: Option<String>,
    /// Nucleotides whose geometry the motif governs: every endpoint of a loop-cage or
    /// weld-cage edge (loop sites, welded stem terminal sites, bKL branch sites). A
    /// built-rest brace touching one of these is not added — one authority per member.
    /// Empty under every template but the motif.
    pub governed: BTreeSet<usize>,
    /// Loop-cage template entries not appended because the pair is already a built
    /// (covalent) edge, which keeps its built rest (until the flank cage rests it on the
    /// motif; see `n_covalent_rested`).
    pub n_covalent_skipped: usize,
    /// Covalent steps between two motif sites whose backbone edge the flank cage rested on
    /// the motif distance (they keep that one edge; no cage edge is laid over it).
    pub n_covalent_rested: usize,
    /// Flank nucleotides the flank cage governs (KL: up to 6 per loop; bKL: up to 3).
    pub n_flank_sites: usize,
    /// Bending triples whose three nucleotides are all sites of one motif cage and whose
    /// rest angle the flank cage set to the motif's.
    pub n_bends_rested: usize,
    /// The covalent steps of `n_covalent_rested`, normalised `(min, max)`: the rest
    /// retargets (`bulge_rest`, `crossover_rest`) leave these alone, the motif being the
    /// one authority on a step between two of its sites.
    pub motif_rested: BTreeSet<(usize, usize)>,
    /// Built-rest brace edges dropped for touching a governed site, by family
    /// (`"kl_half_rigid"`, `"kl_fixture"`, `"kl_stem_braces"`, `"seam_braces"`,
    /// `"bulge_pairs"`). Filled by the pipeline's assembly, not by `build_case`.
    pub legacy_dropped: BTreeMap<&'static str, usize>,
    /// Model stretch-edge indices of each caged loop's cage: its loop-cage entries and,
    /// under `kl_weld_motif`, its weld and branch edges. The assembly only appends and
    /// rescales, so the indices stay valid on the assembled model. Empty under every
    /// template but the motif, so the stiffness ramp has nothing to measure there.
    pub cage_edges: BTreeMap<String, Vec<usize>>,
}

impl CageCoverage {
    /// Whether a nucleotide's geometry belongs to the motif.
    #[must_use]
    pub fn governs(&self, nt: usize) -> bool {
        self.governed.contains(&nt)
    }

    /// Total built-rest brace edges dropped across families.
    #[must_use]
    pub fn n_legacy_dropped(&self) -> usize {
        self.legacy_dropped.values().sum()
    }

    /// Loops caged.
    #[must_use]
    pub fn n_caged(&self) -> usize {
        self.caged.len()
    }

    /// Whether a loop was caged, by key.
    #[must_use]
    pub fn is_caged(&self, key: &str) -> bool {
        self.caged.iter().any(|k| k == key)
    }

    /// Whether a caged loop is on the branched motif, by key.
    #[must_use]
    pub fn is_bkl(&self, key: &str) -> bool {
        self.bkl_motif.iter().any(|k| k == key)
    }

    /// Caged loops on the KL motif: everything caged that is not on the bKL motif.
    #[must_use]
    pub fn n_kl_motif(&self) -> usize {
        self.caged.len() - self.bkl_motif.len()
    }
}

/// Everything needed to relax one design and check the outcome.
#[derive(Debug, Clone)]
pub struct RelaxationCase {
    /// The elastic network.
    pub model: ElasticModel,
    /// The as-built coordinates, nm.
    pub pos_built: Positions,
    /// The edge list.
    pub edges: Vec<(usize, usize)>,
    /// Per-edge class, parallel to `edges`.
    pub edge_class: Vec<EdgeClass>,
    /// Every annotated base pair.
    pub pairs: Vec<(usize, usize)>,
    /// Every declared kissing loop.
    pub kissing_loops: Vec<KissingLoop>,
    /// Half-declared pseudoknot entries: kissing loops with no partner. Restrained by
    /// nothing — no cage, no register template, no formed test, no pull — because there is
    /// nothing to restrain them to. Absent from `kissing_loops` and from every count
    /// derived from it, so they can never read as loops that failed to form. A
    /// [`pk::UnpairedKlClass::PartnerInStructure`] entry is the one to read: the
    /// dot-bracket pairs its range, so this model omits an interaction the design declares.
    pub unpaired_loops: Vec<pk::UnpairedKl>,
    /// The subset judged open at build. Their pairs are kept out of the stack edges and
    /// the segments; under every template but the motif they are the only loops caged.
    ///
    /// Decided by geometry, not by `dE` alone: see [`KissingLoop::is_open`].
    pub open_loops: Vec<KissingLoop>,
    /// Which loops the cage reached; see [`CageCoverage`].
    pub cage: CageCoverage,
    /// The KL template, 16 entries per 6-bp loop.
    pub template: Vec<TemplateEntry>,
    /// Where the template came from.
    pub template_source: Option<TemplateSource>,

    /// A formed KL taken from a sibling reference design, when this design has none of its own.
    /// `None` when the template came from this design. Paired with `reference_pos`.
    pub reference_kl: Option<KissingLoop>,
    /// The coordinates `reference_kl` was measured in, nm.
    pub reference_pos: Option<Positions>,

    /// Helix segments, as lists of base pairs.
    ///
    /// Must **not** include base pairs of an OPEN kissing loop, or both halves fuse into one rigid body.
    pub segments: Vec<Vec<(usize, usize)>>,

    /// Open loops deliberately left WITHOUT a closing restraint (via `skip_kl_keys` / `min_kl_bp`),
    /// key -> `n_bp`. Must be excluded from any success test: open by intent, not by failure.
    pub unrestrained_loops: BTreeMap<String, usize>,

    /// Open loops given RUNGS ONLY by the phase gate, key -> number of diagonals dropped.
    /// Their halves can rotate into register; the diagonals engage once the rungs are satisfied.
    pub phase_free_loops: BTreeMap<String, usize>,

    /// Motif-derived scoring references (twist profile, gap target, register template,
    /// weld cage reports), per loop: the KL motif's, or the bKL motif's for a loop in
    /// `cage.bkl_motif`. `Some` only under `kl_template_source = "motif"`; every other
    /// path scores against the constants.
    pub kl_motif: Option<crate::model::kl_motif::KlMotifRefs>,

    /// Duplex edges rested off their built length by `duplex_rest_source = "aform"`, and
    /// where they came from. Empty under `"built"`, which is what makes that arm
    /// byte-identical. The rest continuation reads it; so does the report.
    pub duplex_retarget: DuplexRetarget,

    /// What `motif_lock` read from the design export and caged. Default — and carrying no
    /// notices — when the flag is off, so the report can tell "off" from "on and nothing
    /// to lock".
    pub motif_lock: crate::model::motif_lock::MotifLockReport,

    /// Where one molecule ends and the next begins. One strand for every design whose
    /// export declares one, which is what makes the boundary machinery inert for it.
    /// No covalent structure — backbone edge, bending triple, exported chain, O3'-P
    /// measurement — crosses a boundary; pairing-derived structure may.
    pub strands: Strands,
    /// What [`Strands::resolve`] read and cross-checked, for the report.
    pub strand_notices: Vec<String>,

    /// What the `[assembly]` block built, when there was one. `None` is one copy of the
    /// design with its pseudoknots exactly as declared.
    pub assembly: Option<crate::model::assembly::AssemblyPlan>,
}

impl RelaxationCase {
    /// `N`, the nucleotide count.
    #[must_use]
    pub fn n_nt(&self) -> usize {
        self.pos_built.len()
    }

    /// Kissing loops that carry a closing restraint: the open ones minus those deliberately
    /// left unrestrained. Denominator of the "KLs formed / total" metric.
    #[must_use]
    pub fn restrained_open_loops(&self) -> Vec<&KissingLoop> {
        self.open_loops.iter().filter(|k| !self.unrestrained_loops.contains_key(&k.key)).collect()
    }

    /// Unpaired loops the dot-bracket pairs to another region — the subset whose absence
    /// from the model is a dropped interaction rather than a loop with nowhere to go.
    #[must_use]
    pub fn unpaired_with_partner(&self) -> Vec<&pk::UnpairedKl> {
        self.unpaired_loops
            .iter()
            .filter(|u| u.class == pk::UnpairedKlClass::PartnerInStructure)
            .collect()
    }
}

/// How a solve ended: `'converged' | 'iteration_cap' | 'abnormal'`. Only the
/// first is a gradient-converged minimum. "Capped" is not "converged", and an
/// abnormal exit is suspect whatever its energy says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Termination {
    /// L-BFGS-B reported normal convergence.
    Converged,
    /// Stopped at the iteration limit. Not automatically a failure, but not a
    /// minimum either.
    IterationCap,
    /// The line search failed, or the run terminated for another reason.
    ///
    /// May be a converged run wearing the wrong label; see [`Termination::classify`].
    Abnormal,
}

/// Gradient below which an `abnormal` L-BFGS-B exit is reclassified as converged.
pub const STATIONARY_GRAD_TOL: f64 = 1.0e-4;

impl Termination {
    /// Classify a solver outcome: iteration cap first, then the abnormal test
    /// with its stationary-point reclassification, then converged.
    #[must_use]
    pub fn classify(
        hit_iteration_cap: bool,
        message: &str,
        ok: bool,
        grad_norm: Option<f64>,
    ) -> Self {
        if hit_iteration_cap {
            return Self::IterationCap;
        }
        let abnormal = message.to_uppercase().contains("ABNORMAL") || !ok;
        if abnormal {
            // An abnormal result with ok=true and a stationary gradient is an
            // L-BFGS-B line-search failure at the minimum, not a solve failure.
            if ok && grad_norm.is_some_and(|g| g <= STATIONARY_GRAD_TOL) {
                return Self::Converged;
            }
            return Self::Abnormal;
        }
        Self::Converged
    }

    /// The termination as its canonical string.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Converged => "converged",
            Self::IterationCap => "iteration_cap",
            Self::Abnormal => "abnormal",
        }
    }

    /// The label with the stall qualifier appended when `stalled`:
    /// `converged (stalled: grad ratio 9.2e-5)`. The three labels themselves are
    /// unchanged; the qualifier says why a `converged` is not to be trusted.
    #[must_use]
    pub fn label_with_stall(self, stalled: bool, grad_ratio: f64) -> String {
        if stalled {
            format!("{} (stalled: grad ratio {grad_ratio:.1e})", self.as_str())
        } else {
            self.as_str().to_string()
        }
    }

    /// What to suspect when a `converged` label carries the stall qualifier.
    pub const STALL_CAVEAT: &'static str = "the function-reduction test fired while the \
         gradient was still well above its converged range: suspect hard clashes that the \
         capped contact term can no longer trade against, a term whose gradient disagrees \
         with its energy, or a loop that never moved. Read clashes and KL formed before \
         the energy.";
}

// ─── constants ──────────────────────────────────────────────────────────────

pub use crate::units::{EI_SSRNA, EI_STRAND, K_BACKBONE, K_STACK};

/// Bend-sensitive stack diagonal stiffness, pN/nm — the DEFAULT softening.
///
/// Half of [`crate::units::K_DIAGONAL_BEND_UNSOFTENED`]; the rescale in `build_solve_model` must match.
pub const K_DIAGONAL_BEND_SOFT: f64 = 459.5;

/// Segment floor for the SOLVER's segmentation, bp.
///
/// A paired run of 1-2 bp becomes a bendable body rather than a free point.
pub const SEGMENT_MIN_BP: usize = 1;

/// Segment floor used by the SEAM BRACE finder, bp — deliberately **not** [`SEGMENT_MIN_BP`].
///
/// The two floors must stay separate, or no seam candidate survives.
pub const SEAM_SEGMENT_MIN_BP: usize = 3;

/// Longest backbone step left alone by [`correct_crossover_rest`], nm.
///
/// Set above the 3HT control's 11.15 A maximum step so nothing in range is retargeted.
pub const CROSSOVER_REST_MAX_NM: f64 = 1.15;

/// Rest length assigned to an over-long crossover step by [`correct_crossover_rest`], nm:
/// the PyfuRNAce built span.
///
/// Not the ordinary backbone length — a long crossover is a sugar rotation, not a stretched
/// chain. Distinct from [`crate::units::CROSSOVER_REST_NM`], the deposit value every
/// crossover-class edge rests on under `crossover_rest_source = "deposit"`.
pub const CROSSOVER_REST_BUILT_NM: f64 = 1.111;

/// What a step [`correct_crossover_rest`] retargets is rested on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CrossoverRestTarget {
    /// [`CROSSOVER_REST_BUILT_NM`], gated at [`CROSSOVER_REST_MAX_NM`]: the design
    /// tool's own crossover span, which no deposit reaches.
    #[default]
    Built,
    /// [`crate::units::CROSSOVER_REST_NM`], gated at
    /// [`crate::units::CROSSOVER_REST_DEPOSIT_MAX_NM`] and restricted to steps whose
    /// two nucleotides pair into non-consecutive partners — the topological
    /// helix-jumping test, so an ordinary long backbone step is left alone.
    Deposit,
}

impl CrossoverRestTarget {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["built", "deposit"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Built => Self::NAMES[0],
            Self::Deposit => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`crate::Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "built" => Ok(Self::Built),
            "deposit" => Ok(Self::Deposit),
            other => Err(crate::Error::Inconsistent(format!(
                "crossover_rest_target = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }

    /// The gate a step's current rest must exceed to be retargeted, nm.
    #[must_use]
    pub fn gate_nm(self) -> f64 {
        match self {
            Self::Built => CROSSOVER_REST_MAX_NM,
            Self::Deposit => crate::units::CROSSOVER_REST_DEPOSIT_MAX_NM,
        }
    }

    /// The rest a retargeted step is given, nm.
    #[must_use]
    pub fn rest_nm(self) -> f64 {
        match self {
            Self::Built => CROSSOVER_REST_BUILT_NM,
            Self::Deposit => crate::units::CROSSOVER_REST_NM,
        }
    }
}

/// How far a declared pair's width must be from the A-form ideal before its rests are
/// retargeted, nm.
///
/// Half the A-form pair width ([`crate::units::KL_TARGET_NM`]). A pair more than 50%
/// wider than A-form is not a base pair in any conformation, so its built length carries
/// no geometry worth preserving. Below that, the width is something the design placed and
/// the model has no standing to overrule — measured consequence: a bKL design's paired
/// short stacks sit 0.03-0.14 nm wide of the ideal, and forcing those to A-form raised its
/// hard clashes from 3 to 37 because the surrounding structure was built around them.
///
/// The threshold sits in an EMPTY gap rather than between populated classes: across the
/// reference designs no declared rung's width falls between 1.158 and 1.613 nm, i.e. no
/// excess falls between 0.135 and 0.591 nm.
///
/// NOT the only guard any more: a nucleotide a declared-motif cage governs is skipped by
/// [`apply_duplex_retarget`] before this threshold is consulted, which is the export
/// answering "is this pair ours" where an export exists. It is still the guard on WIDTH,
/// for every design with an export and without, and replacing it with the export's answer
/// alone was measured and is worse. Dropping it to zero — so every declared pair outside a
/// cage is retargeted, which is what "the export says it is a canonical pair" amounts to
/// — costs a branched-loop design 12 hard clashes to 44 and puts the largest travelling-
/// loop design at 27/27 loops formed to 3/27 (energy 2550 to 120633). Two designs improve
/// (the largest at 141 clashes to 126), which is why the answer is a measurement and not
/// an argument.
pub const DUPLEX_RETARGET_MIN_MOVE_NM: f64 = 0.5 * crate::units::KL_TARGET_NM;

/// Which duplex edges the `aform` retarget WOULD move, and to what.
///
/// [`build_elastic`] plans the retarget but does not apply it: which edges it may reach
/// is not decided until the cages are on the model, and an edge whose rest two
/// authorities write is the failure this split exists to prevent. [`apply_duplex_retarget`]
/// is what writes the rests, and it is the only place the exclusion is decided.
///
/// Empty under `duplex_rest_source = "built"`, and empty under `"aform"` for a design
/// whose pairs are all within [`DUPLEX_RETARGET_MIN_MOVE_NM`] of the ideal — such a
/// design keeps its built rests exactly, so the two arms agree to the last digit.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DuplexRetargetPlan {
    /// `(edge index, built length nm, ideal rest nm)` per candidate edge, in edge order.
    pub moves: Vec<(usize, f64, f64)>,
}

impl DuplexRetargetPlan {
    /// How many edges the plan proposes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.moves.len()
    }
    /// True when the plan proposes nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.moves.is_empty()
    }
}

/// Which duplex edges were actually moved off their built length, and by how far.
///
/// What [`apply_duplex_retarget`] wrote, which is what the rest continuation walks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DuplexRetarget {
    /// `(edge index, built length nm)` per retargeted edge, in edge order. The rest the
    /// edge now carries is the ideal; this is where it came from, which is what the
    /// continuation interpolates out of.
    pub from_built: Vec<(usize, f64)>,
    /// Largest `|built - ideal|` over the retargeted edges, nm; 0.0 when none.
    pub max_move_nm: f64,
    /// Candidate edges left at their built rest because a caged motif owns them: both
    /// endpoints motif-governed.
    pub n_motif_owned: usize,
    /// Candidate edges left at their built rest because they straddle a cage boundary:
    /// exactly one endpoint motif-governed. See [`BoundaryRule`].
    pub n_boundary: usize,
}

impl DuplexRetarget {
    /// How many edges were retargeted.
    #[must_use]
    pub fn len(&self) -> usize {
        self.from_built.len()
    }
    /// True when nothing was retargeted.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.from_built.is_empty()
    }
}

/// Who owns a duplex edge with exactly ONE endpoint inside a caged motif.
///
/// A cage declares distances only between two of its OWN sites, so it has no rest to offer
/// such an edge: "the cage owns it" and "neither owns it" are the same outcome — the edge
/// keeps its built rest ([`Self::Built`]). The choice is therefore binary, and it was
/// measured rather than preferred. On the one panel design that has boundary edges, 4 of
/// 35 candidates straddle the cage carrying a 10.268 nm move, and leaving them at built
/// leaves a declared pair rested 11.3 nm wide: the solve dies after 1 iteration at
/// 1830929 pN.nm with a winding defect and 8 hard clashes, its longest relaxed helical
/// step 3.615 nm. Retargeting them ([`Self::Retarget`], adopted) runs 12 iterations to
/// 2715 pN.nm, no winding defect, longest helical step 1.202 nm, and the covalent steps
/// outside the band after relax fall from 8 to 3.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BoundaryRule {
    /// Leave the edge at its built rest.
    Built,
    /// Retarget it to the ideal, as a wholly uncaged edge would be. The adopted rule.
    #[default]
    Retarget,
}

/// Write the planned retarget onto the model, skipping what a caged motif owns.
///
/// `motif_sites` is the nucleotide set the motif cages govern; `edges` the model's edge
/// list, index-aligned with the plan. An edge with BOTH endpoints motif-governed is the
/// cage's and is never retargeted; one with exactly one endpoint is decided by `boundary`.
/// Nothing is released afterwards: an edge either was retargeted or never was.
pub fn apply_duplex_retarget(
    model: &mut ElasticModel,
    edges: &[(usize, usize)],
    plan: &DuplexRetargetPlan,
    motif_sites: &BTreeSet<usize>,
    boundary: BoundaryRule,
) -> DuplexRetarget {
    let mut out = DuplexRetarget::default();
    for &(k, built, want) in &plan.moves {
        let (a, b) = edges[k];
        let n_in = usize::from(motif_sites.contains(&a)) + usize::from(motif_sites.contains(&b));
        if n_in == 2 {
            out.n_motif_owned += 1;
            continue;
        }
        if n_in == 1 {
            out.n_boundary += 1;
            if boundary == BoundaryRule::Built {
                continue;
            }
        }
        model.stretch.rest_len[k] = want;
        out.from_built.push((k, built));
        out.max_move_nm = out.max_move_nm.max((built - want).abs());
    }
    out
}

/// What [`build_elastic`] returns.
#[derive(Debug, Clone)]
pub struct BuiltElastic {
    /// The network.
    pub model: ElasticModel,
    /// Positions in nm.
    pub pos: Positions,
    /// The edge list.
    pub edges: Vec<(usize, usize)>,
    /// Per-edge class.
    pub edge_class: Vec<EdgeClass>,
    /// Annotated base pairs, as read from the forces file.
    pub pairs: Vec<(usize, usize)>,
    /// Duplex edges the `aform` retarget PROPOSES to move off their built length, not yet
    /// written to the model; empty under `duplex_rest_source = "built"`. Apply with
    /// [`apply_duplex_retarget`] once the caged nucleotides are known.
    pub duplex_retarget_pending: DuplexRetargetPlan,
}

/// Stiffness and rigidity inputs to [`build_elastic`].
#[derive(Debug, Clone, Copy)]
pub struct ElasticParams {
    /// Backbone and crossover stiffness, pN/nm.
    pub k_backbone: f64,
    /// Per-strand bending rigidity, pN*nm^2.
    pub ei_strand: f64,
    /// Base-pair rung stiffness, pN/nm.
    pub k_bp: f64,
    /// Stiffness of the twist-dominant diagonal, pN/nm.
    pub k_diagonal: f64,
    /// Stiffness of the bend-sensitive diagonal, pN/nm. `None` means "same as
    /// `k_diagonal`".
    pub k_diagonal_bend: Option<f64>,
    /// Bending rigidity for triples whose CENTRE nucleotide is unpaired,
    /// pN*nm^2. `None` applies `ei_strand` everywhere — a category error for a
    /// designed single-stranded hinge.
    pub ei_ssrna: Option<f64>,
    /// Crossover rest length, nm. `None` takes it from `crossover_rest_source`:
    /// [`crate::units::CROSSOVER_REST_NM`] under `Deposit`, [`eb::infer_crossover_rest`]
    /// under `Inferred`.
    pub crossover_rest_nm: Option<f64>,
    /// How crossover edges are found and rested when `crossover_rest_nm` is `None`.
    pub crossover_rest_source: CrossoverRestSource,
    /// Where the rung and the two cross-diagonals rest: at their built lengths, or on
    /// the ideal A-form duplex.
    pub duplex_rest_source: DuplexRestSource,
    /// Emit the two cross-diagonals per base-pair step.
    pub with_diagonals: bool,
}

impl Default for ElasticParams {
    /// The calibrated backbone and strand values, `k_bp = k_diagonal = K_STACK`,
    /// the softened bend diagonal, and the ssRNA bending rigidity applied at
    /// unpaired centres.
    fn default() -> Self {
        Self {
            k_backbone: K_BACKBONE,
            ei_strand: EI_STRAND,
            k_bp: K_STACK,
            k_diagonal: K_STACK,
            k_diagonal_bend: Some(K_DIAGONAL_BEND_SOFT),
            ei_ssrna: Some(EI_SSRNA),
            crossover_rest_nm: None,
            crossover_rest_source: CrossoverRestSource::Deposit,
            duplex_rest_source: DuplexRestSource::Built,
            with_diagonals: true,
        }
    }
}

/// Build an `ElasticModel` from a PyfuRNAce export.
///
/// `skip_pairs` must list every OPEN kissing loop's pairs, or a stack edge holds the loop closed against its own spring.
/// `kl_pairs` lists every kissing-loop pair; under `Deposit` a nucleotide in one never bounds a
/// crossover. Ignored under `Inferred`, whose classifier reads spans only.
///
/// Under `duplex_rest_source = "aform"` the returned model still carries its BUILT duplex
/// rests: the retarget comes back as `duplex_retarget_pending` for
/// [`apply_duplex_retarget`] to write, because which edges a cage owns is not known here.
///
/// `strands` cuts both covalent structures: no backbone edge and no bending triple spans
/// a molecule boundary.
pub fn build_elastic(
    dat_path: impl AsRef<std::path::Path>,
    forces_path: impl AsRef<std::path::Path>,
    params: &ElasticParams,
    skip_pairs: Option<&[(usize, usize)]>,
    kl_pairs: &[(usize, usize)],
    strands: &Strands,
) -> Result<BuiltElastic> {
    let conf = eb::read_configuration(dat_path)?;
    let pairs = eb::mutual_traps(forces_path)?;
    build_elastic_from(&conf, &pairs, params, skip_pairs, kl_pairs, strands)
}

/// [`build_elastic`] on inputs already in hand.
///
/// The path form reads the two files and calls this; an assembled multi-copy model has
/// no files to read and calls it directly.
///
/// # Errors
/// As [`build_elastic`], less the read failures.
pub fn build_elastic_from(
    conf: &eb::Configuration,
    pairs: &[(usize, usize)],
    params: &ElasticParams,
    skip_pairs: Option<&[(usize, usize)]>,
    kl_pairs: &[(usize, usize)],
    strands: &Strands,
) -> Result<BuiltElastic> {
    let pairs = pairs.to_vec();
    let pos = conf.pos_nm();
    let es: EdgeSet = match params.crossover_rest_source {
        CrossoverRestSource::Deposit => eb::classify_edges_topological(
            &conf.com,
            &pairs,
            params.with_diagonals,
            skip_pairs,
            kl_pairs,
            strands,
        ),
        CrossoverRestSource::Inferred => eb::classify_edges(
            &conf.com,
            &pairs,
            params.with_diagonals,
            crate::units::CROSSOVER_THRESHOLD_OXU,
            skip_pairs,
            strands,
        ),
    };

    let lengths = eb::edge_lengths(&pos, &es.edges);
    let mut rest = lengths.clone();
    let cx_rest = params.crossover_rest_nm.unwrap_or_else(|| match params.crossover_rest_source {
        CrossoverRestSource::Deposit => crate::units::CROSSOVER_REST_NM,
        CrossoverRestSource::Inferred => {
            let cx: Vec<f64> = (0..es.len())
                .filter(|&k| es.class[k] == EdgeClass::Crossov)
                .map(|k| lengths[k])
                .collect();
            eb::infer_crossover_rest(&cx, eb::INFER_CROSSOVER_TOL_NM)
        }
    });
    for k in 0..es.len() {
        if es.class[k] == EdgeClass::Crossov {
            rest[k] = cx_rest;
        }
    }

    // The three duplex classes rest at their built lengths above. Under `Aform` they are
    // PLANNED to rest on the ideal instead, so a declared pair the exporter drew apart is
    // asked to close rather than held open by its own spring. The plan is not written
    // here: `apply_duplex_retarget` writes it once the cages are known, so no edge gets
    // its rest from two authorities. Backbone and crossover rests are NOT touched by this
    // path at all: both already have their own retarget paths.
    let mut duplex_retarget = DuplexRetargetPlan::default();
    if params.duplex_rest_source == DuplexRestSource::Aform {
        let ideal =
            crate::model::helixfit::duplex_rests(crate::model::helixfit::HelixParams::default());

        // Flagged by the PAIR, not by the edge. A pair's RUNG is what says whether the
        // build placed it as a pair at all, and its diagonals can be far less wrong than
        // its rung: measured on a drifted export, 78 of 83 diagonals inside the drifted
        // stacks sit 0.41-0.45 nm off the ideal while their own rungs are 0.59-4.40 nm
        // off. Testing each edge on its own would therefore pull a rung to the ideal and
        // leave a diagonal of that same step at its built length, and the step would pull
        // against itself.
        let mut flagged: std::collections::HashSet<usize> = std::collections::HashSet::new();
        for k in 0..es.len() {
            if es.class[k] == EdgeClass::Rung
                && (lengths[k] - ideal.rung_nm).abs() > DUPLEX_RETARGET_MIN_MOVE_NM
            {
                let (a, b) = es.edges[k];
                flagged.insert(a);
                flagged.insert(b);
            }
        }

        for k in 0..es.len() {
            let want = match es.class[k] {
                EdgeClass::Rung => ideal.rung_nm,
                EdgeClass::DiagonalT => ideal.diagonal_t_nm,
                EdgeClass::DiagonalB => ideal.diagonal_b_nm,
                EdgeClass::Backbone | EdgeClass::Crossov => continue,
            };
            let (a, b) = es.edges[k];
            // A nucleotide has one partner, so a rung's two ends are flagged together and
            // `all` is the pair's own verdict. A diagonal spans two consecutive pairs and
            // moves when EITHER is flagged, because both of them end at the ideal width.
            let retarget = match es.class[k] {
                EdgeClass::Rung => flagged.contains(&a) && flagged.contains(&b),
                _ => flagged.contains(&a) || flagged.contains(&b),
            };
            if !retarget {
                // Keep the built length. Within the threshold the width is a property the
                // design placed, and overruling it costs more than it repairs.
                continue;
            }
            duplex_retarget.moves.push((k, lengths[k], want));
        }
    }

    // The five listed edge classes are exhaustive, so this match is total.
    let k_diag_b = params.k_diagonal_bend.unwrap_or(params.k_diagonal);
    let k_edge: Vec<f64> = es
        .class
        .iter()
        .map(|c| match c {
            EdgeClass::Backbone | EdgeClass::Crossov => params.k_backbone,
            EdgeClass::Rung => params.k_bp,
            EdgeClass::DiagonalT => params.k_diagonal,
            EdgeClass::DiagonalB => k_diag_b,
        })
        .collect();

    let triples = ElasticModel::chain_triples(&strands.chains());
    let mut k_bend = vec![params.ei_strand; triples.len()];
    if let Some(ei_ss) = params.ei_ssrna {
        if !pairs.is_empty() {
            let mut paired = vec![false; pos.len()];
            for &(i, j) in &pairs {
                paired[i] = true;
                paired[j] = true;
            }
            for (t, &(_, mid, _)) in triples.iter().enumerate() {
                if !paired[mid] {
                    k_bend[t] = ei_ss;
                }
            }
        }
    }

    let model = ElasticModel::new(
        pos.clone(),
        es.edges.clone(),
        &k_edge,
        Some(rest),
        triples,
        &k_bend,
        None, // rest_angle measured from pos0 — Python's `_angles(pos)`
    )?;

    Ok(BuiltElastic {
        model,
        pos,
        edges: es.edges,
        edge_class: es.class,
        pairs,
        duplex_retarget_pending: duplex_retarget,
    })
}

/// Which family of KL template to build.
///
/// `Motif` (default) cages the loop at the deposited motif's distances and needs no reference;
/// `Coarse` lifts a template from a formed loop; the `Deposited*` variants use baked constants.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TemplateChoice {
    /// Lift the template off a formed loop in this design's own layout, or a sibling's.
    /// The legacy setting: the Python references were generated under it.
    Coarse,
    /// Build it from the deposited-structure constants.
    ///
    /// Unlike `Coarse`, not underwound — `Coarse` can request only a fraction of this twist asymmetry.
    Deposited,
    /// Deposited cross-half PLUS deposited intra-half rests.
    DepositedIntra,
    /// Coarse cross-half PLUS deposited intra-half rests.
    ///
    /// Needs a formed loop here or in the reference — unlike the other `Deposited*` variants.
    CoarseIntra,
    /// The deposited kissing-loop motif (PDB 7PTQ) on the centre-of-mass footing: every
    /// pair among the 12 loop sites is caged, and the register template, formed twist
    /// profile and gap target come from the same coordinates. Needs no reference.
    /// **The default and the adopted setting.**
    #[default]
    Motif,
}

impl TemplateChoice {
    /// Parse the CLI/config spelling. Accepts Python's exact strings.
    ///
    /// # Errors: [`Error::Inconsistent`] for an unrecognised name.
    pub fn parse(s: &str) -> Result<Self> {
        match s.trim() {
            "coarse" | "none" | "None" => Ok(Self::Coarse),
            "deposited" => Ok(Self::Deposited),
            "deposited+intra" => Ok(Self::DepositedIntra),
            "coarse+intra" => Ok(Self::CoarseIntra),
            "motif" => Ok(Self::Motif),
            other => Err(Error::Inconsistent(format!(
                "unknown kl_template_source {other:?}; expected one of coarse, deposited, \
                 deposited+intra, coarse+intra, motif"
            ))),
        }
    }

    /// The name [`Self::parse`] accepts, for a config round trip and a run record.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Coarse => "coarse",
            Self::Deposited => "deposited",
            Self::DepositedIntra => "deposited+intra",
            Self::CoarseIntra => "coarse+intra",
            Self::Motif => "motif",
        }
    }

    /// Whether this variant can build with NO formed loop and NO reference design.
    ///
    /// True for the two `Deposited*` variants and `Motif`, whose distances are index-free.
    #[must_use]
    pub fn is_self_contained(self) -> bool {
        matches!(self, Self::Deposited | Self::DepositedIntra | Self::Motif)
    }

    /// Every variant, for a CLI listing and for the branch-coverage test.
    /// `Motif` has no upstream counterpart, so parity tests skip it by name.
    pub const ALL: [Self; 5] =
        [Self::Coarse, Self::Deposited, Self::DepositedIntra, Self::CoarseIntra, Self::Motif];
}

/// Options for [`build_case`]. Python's keyword arguments, with the adopted
/// path's values from [`CaseOptions::new`].
#[derive(Debug, Clone, Default)]
pub struct CaseOptions {
    /// Shortest loop that gets a closing restraint. `None` restrains EVERY
    /// declared loop, which is the default: the PK assignment is authoritative
    /// and a short loop may legitimately stabilise a tile internally.
    pub min_kl_bp: Option<usize>,
    /// Assignment keys to leave unrestrained, for a site that binds a tile absent
    /// from this simulation.
    pub skip_kl_keys: Vec<String>,
    /// KL spring constant. `None` uses [`crate::units::K_KL_PHYSICAL`], resolved at CALL
    /// time as Python does.
    pub k_kl: Option<f64>,
    /// Give a hinged, unconnected loop RUNGS ONLY so its halves can rotate into
    /// register. Python default `true`.
    pub phase_gate: bool,
    /// Tolerance for the phase gate's connectivity test, nm.
    pub phase_lock_tol_nm: f64,
    /// Take the template from this KL key rather than the first closed one.
    pub template_from: Option<String>,
    /// Which template family to build. Python: `kl_template_source`.
    ///
    /// Default [`TemplateChoice::Motif`]; the motif and deposited variants need no reference design.
    pub kl_template_source: TemplateChoice,
    /// Extend the motif cage to the two terminal base pairs of each abutting stem
    /// (`kl_weld_motif`). On under [`CaseOptions::new`]. Legal only with
    /// [`TemplateChoice::Motif`]: `build_case` refuses it with any other template, as the
    /// config reader does, rather than building a case the flag did not reach.
    pub kl_weld_motif: bool,
    /// Score, cage and weld every loop the dot-bracket classifies as a branched kissing
    /// loop against the bKL motif (`kl_bkl_motif`). On under [`CaseOptions::new`]. Legal
    /// only with [`TemplateChoice::Motif`], refused otherwise as `kl_weld_motif` is.
    pub kl_bkl_motif: bool,
    /// Hold each motif the design export could not infer a pairing for at its own exported
    /// geometry (`motif_lock`). Off by default. Needs no new input: the export is read
    /// from beside the `.dat`, and its absence is a notice, not an error.
    pub motif_lock: bool,
    /// Widen `motif_lock` to declared motifs that declare no pairing of their own
    /// (`motif_lock_unpaired`). Off by default, and inert without `motif_lock`, which the
    /// config reader refuses rather than accepting as a no-op.
    pub motif_lock_unpaired: bool,
    /// Refuse a declared motif's cage when its own declared geometry is not physical
    /// (`motif_lock_validate`). Inert without `motif_lock`.
    pub motif_lock_validate: bool,
    /// Extend the weld cage to the unpaired flank nucleotides between loop and stems
    /// (`kl_flank_motif`), and rest every covalent step between two motif sites on the
    /// motif distance. On under [`CaseOptions::new`]. Extends `kl_weld_motif`: without the
    /// weld cage it does nothing, and the case's `kl_motif.flanks` says so.
    pub kl_flank_motif: bool,
    /// An undeformed sibling design's `.dat`, used when this design has no formed loop of its own.
    pub reference_dat: Option<std::path::PathBuf>,
    /// The sibling's `.txt`.
    pub reference_txt: Option<std::path::PathBuf>,
    /// The elastic-network parameters.
    pub elastic: ElasticParams,
}

impl CaseOptions {
    /// The adopted build: `phase_gate=True`, `phase_lock_tol_nm=PHASE_LOCK_TOL_NM`,
    /// the motif template with its weld cage, everything else empty.
    ///
    /// Matches [`crate::config::Flags::default`]; the derived `Default` alone does not
    /// (its `kl_weld_motif` is `false`).
    #[must_use]
    pub fn new() -> Self {
        Self {
            phase_gate: true,
            phase_lock_tol_nm: klmod::PHASE_LOCK_TOL_NM,
            elastic: ElasticParams::default(),
            kl_template_source: TemplateChoice::Motif,
            kl_weld_motif: true,
            kl_bkl_motif: true,
            kl_flank_motif: true,
            motif_lock_validate: true,
            ..Self::default()
        }
    }

    /// The Python `build_case` signature defaults: [`Self::new`] with the coarse
    /// template, no weld cage, no bKL motif, and crossovers classified by span and rested on
    /// the inferred length. The Python references were built under this set, so parity tests
    /// build on it; it is not the adopted build.
    #[must_use]
    pub fn legacy_python() -> Self {
        Self {
            kl_template_source: TemplateChoice::Coarse,
            kl_weld_motif: false,
            kl_bkl_motif: false,
            kl_flank_motif: false,
            elastic: ElasticParams {
                crossover_rest_source: CrossoverRestSource::Inferred,
                ..ElasticParams::default()
            },
            ..Self::new()
        }
    }

    /// Point at an undeformed sibling design, as the small fixtures do.
    #[must_use]
    pub fn with_reference(
        mut self,
        dat: impl Into<std::path::PathBuf>,
        txt: impl Into<std::path::PathBuf>,
    ) -> Self {
        self.reference_dat = Some(dat.into());
        self.reference_txt = Some(txt.into());
        self
    }
}

/// Build the model, running twice: once to find open kissing loops, again to
/// omit their base pairs from the stack edges — and, under the motif template, the
/// pairs of every closed loop the cage takes over (see [`CageCoverage`]).
///
/// Template selection never fails; the chosen source is on `RelaxationCase::template_source`.
///
/// # Errors
/// `kl_weld_motif` or `kl_bkl_motif` with any template but `Motif` is refused
/// ([`Error::Inconsistent`]), as is a loop the dot-bracket classifies as a bKL with a pair
/// count the branched motif cannot describe; read and index failures propagate.
#[allow(clippy::too_many_lines)]
pub fn build_case(
    dat_path: impl AsRef<std::path::Path>,
    forces_path: impl AsRef<std::path::Path>,
    txt_path: impl AsRef<std::path::Path>,
    opts: &CaseOptions,
) -> Result<RelaxationCase> {
    let inputs = CaseInputs::read(dat_path, forces_path, txt_path)?;
    build_case_from(&inputs, opts)
}

/// Everything [`build_case`] reads off disk, in memory.
///
/// One structure so a model that has no files to read — an assembly of several copies
/// of one design — goes through exactly the same build as a design that does.
#[derive(Debug, Clone)]
pub struct CaseInputs {
    /// The oxDNA configuration, oxDNA units.
    pub conf: eb::Configuration,
    /// Every annotated base pair.
    pub pairs: Vec<(usize, usize)>,
    /// The pseudoknot annotation and the dot-bracket beside it.
    pub pkf: pk::PseudoknotFile,
    /// Where one molecule ends and the next begins.
    pub strands: Strands,
    /// What the boundary resolution read and checked.
    pub strand_notices: Vec<String>,
    /// The design export, for `motif_lock`. Absent is normal.
    pub export: Option<crate::io::pyfurnace_json::Export>,
    /// Why the export is absent, or what reading it found.
    pub export_notices: Vec<String>,
}

impl CaseInputs {
    /// Read a design's four sibling files.
    ///
    /// # Errors
    /// Propagates the configuration, pairing and pseudoknot readers, and
    /// [`Strands::resolve`]'s cross-check. A missing export is a notice, not an error.
    pub fn read(
        dat_path: impl AsRef<std::path::Path>,
        forces_path: impl AsRef<std::path::Path>,
        txt_path: impl AsRef<std::path::Path>,
    ) -> Result<Self> {
        let dat_path = dat_path.as_ref();
        let txt_path = txt_path.as_ref();
        let conf = eb::read_configuration(dat_path)?;
        let pairs = eb::mutual_traps(forces_path.as_ref())?;
        let pkf = pk::read_pseudoknots(txt_path)?;
        // Boundaries before anything that walks the chain, and a `.top`/`.txt`
        // disagreement stops the build rather than picking one silently.
        let top_path = dat_path.with_extension("top");
        let (strands, strand_notices) =
            Strands::resolve(Some(&top_path), Some(txt_path), conf.n())?;
        let (export, export_notices) = crate::io::pyfurnace_json::read(dat_path);
        Ok(Self { conf, pairs, pkf, strands, strand_notices, export, export_notices })
    }
}

/// [`build_case`] on inputs already in hand.
///
/// # Errors
/// As [`build_case`], less the read failures.
#[allow(clippy::too_many_lines)]
pub fn build_case_from(inputs: &CaseInputs, opts: &CaseOptions) -> Result<RelaxationCase> {
    // The design export travels with the inputs for `motif_lock`, which reads it from
    // `inputs` further down rather than from a binding here.
    let CaseInputs {
        conf,
        pairs: in_pairs,
        pkf,
        strands,
        strand_notices,
        export: _,
        export_notices: _,
    } = inputs;
    let strands = strands.clone();
    let strand_notices = strand_notices.clone();

    // Resolved at CALL time, not at definition time — Python's `k_kl=None`
    // default exists so `klmod.K_KL_PHYSICAL = x` before a call takes effect.
    let k_kl = opts.k_kl.unwrap_or(crate::units::K_KL_PHYSICAL);

    // Pass one: coordinates only.
    // Coordinates only: the edge classes of this pass are never read.
    let first = build_elastic_from(conf, in_pairs, &opts.elastic, None, &[], &strands)?;
    let pos = first.pos;

    let kls = pkf.kissing_loops.clone();
    // A half-declared entry is a kissing loop with no partner: nothing to pull it
    // towards, so it takes no cage, no register template and no formed test, and never
    // becomes a `KissingLoop`. The class says whether the dot-bracket agrees there is no
    // partner — see [`RelaxationCase::unpaired_loops`].
    let unpaired_loops = pk::classify_unpaired(pkf);

    let open_loops: Vec<KissingLoop> =
        kls.iter().filter(|k| k.open_by_geometry_default(&pos)).cloned().collect();
    let closed: Vec<&KissingLoop> =
        kls.iter().filter(|k| !k.open_by_geometry_default(&pos)).collect();

    let mut unrestrained: BTreeMap<String, usize> = BTreeMap::new();
    // Declared here, not inside the open-loop branch, so a design whose every
    // loop is already closed still reads this unconditionally.
    let mut phase_free: BTreeMap<String, usize> = BTreeMap::new();

    // Which loops the cage reaches. The motif cages every loop that passes the gate,
    // closed at build or not — the formed test scores every loop against the motif, so
    // every loop must be restrained to it. Every other template cages open loops only.
    let motif_on = opts.kl_template_source == TemplateChoice::Motif;
    let min_bp_kl = opts.min_kl_bp.unwrap_or(0);
    let skip_keys: HashSet<&str> = opts.skip_kl_keys.iter().map(String::as_str).collect();
    let gated = |k: &KissingLoop| skip_keys.contains(k.key.as_str()) || k.pairs.len() < min_bp_kl;
    let mut cage = CageCoverage::default();
    let mut caged: Vec<&KissingLoop> = Vec::new();
    for k in &kls {
        if k.open_by_geometry_default(&pos) {
            if gated(k) {
                unrestrained.insert(k.key.clone(), k.pairs.len());
                cage.uncaged
                    .insert(k.key.clone(), "open; in skip_kl_keys or below min_kl_bp".into());
                continue;
            }
        } else if !motif_on {
            cage.uncaged.insert(
                k.key.clone(),
                format!(
                    "closed at build; the {} template cages open loops only",
                    opts.kl_template_source.as_str()
                ),
            );
            continue;
        } else if gated(k) {
            cage.uncaged.insert(
                k.key.clone(),
                "closed at build; in skip_kl_keys or below min_kl_bp".into(),
            );
            continue;
        } else {
            cage.closed_at_build.push(k.key.clone());
        }
        cage.caged.push(k.key.clone());
        caged.push(k);
    }

    // Pass two, now that the open KLs are known. An open loop's pairs carry no stack
    // edges (they would hold it open against its own spring); nor do a caged closed
    // loop's, whose rungs and diagonals the cage supplies at the motif's rests — a
    // built-geometry copy alongside would double the stiffness at the coarse geometry.
    let mut skip_pairs: Vec<(usize, usize)> =
        open_loops.iter().flat_map(|k| k.pairs.iter().copied()).collect();
    skip_pairs.extend(
        caged
            .iter()
            .filter(|k| cage.closed_at_build.contains(&k.key))
            .flat_map(|k| k.pairs.iter().copied()),
    );
    let kl_pairs: Vec<(usize, usize)> = kls.iter().flat_map(|k| k.pairs.iter().copied()).collect();
    let built =
        build_elastic_from(conf, in_pairs, &opts.elastic, Some(&skip_pairs), &kl_pairs, &strands)?;
    let mut model = built.model;
    let pos = built.pos;
    let edges = built.edges;
    let cls = built.edge_class;
    let pairs = built.pairs;
    // From pass two, so the candidate set excludes a caged loop's skipped pairs.
    let retarget_plan = built.duplex_retarget_pending;

    let mut reference_kl: Option<KissingLoop> = None;
    let mut reference_pos: Option<Positions> = None;

    /// A closed loop and the coordinates it was measured in, from the reference
    /// design. Falls back to every reference loop when none measures closed.
    fn reference_closed(
        rdat: &std::path::Path,
        rtxt: &std::path::Path,
    ) -> Result<Option<(Positions, KissingLoop)>> {
        let ref_pos = eb::read_configuration(rdat)?.com.scaled(OXU_TO_NM);
        let ref_pkf = pk::read_pseudoknots(rtxt)?;
        let ref_closed: Vec<&KissingLoop> = ref_pkf
            .kissing_loops
            .iter()
            .filter(|k| !k.open_by_geometry_default(&ref_pos))
            .collect();
        let pool: Vec<&KissingLoop> =
            if ref_closed.is_empty() { ref_pkf.kissing_loops.iter().collect() } else { ref_closed };
        Ok(pool.first().map(|k| (ref_pos, (*k).clone())))
    }

    // Handedness is hoisted above the template chain: a deposited template carries no
    // handedness, so it must be read from the coarse branches instead.
    if matches!(
        opts.kl_template_source,
        TemplateChoice::Deposited | TemplateChoice::DepositedIntra | TemplateChoice::CoarseIntra
    ) {
        if let Some(c) = closed.first() {
            reference_kl = Some((*c).clone());
            reference_pos = Some(pos.clone());
        } else if let (Some(rd), Some(rt)) = (&opts.reference_dat, &opts.reference_txt) {
            if let Some((rp, rk)) = reference_closed(rd, rt)? {
                reference_kl = Some(rk);
                reference_pos = Some(rp);
            }
        }
    }

    // The template chain. Each deposited-family variant is tested ahead of
    // `template_from` and the coarse lift.
    let (template, source) = if opts.kl_template_source == TemplateChoice::Motif {
        (crate::model::kl_motif::loop_template(), TemplateSource::Motif)
    } else if opts.kl_template_source == TemplateChoice::Deposited {
        (klmod::kl_template_deposited(6), TemplateSource::Deposited)
    } else if opts.kl_template_source == TemplateChoice::DepositedIntra {
        (klmod::kl_template_intra(6, None), TemplateSource::DepositedIntra)
    } else if opts.kl_template_source == TemplateChoice::CoarseIntra {
        // Borrows a template the same way the coarse path does, so a design
        // with no formed KL of its own can still take one from the reference.
        let base = if let Some(c) = closed.first() {
            Some(klmod::kl_template(&pos, &c.pairs))
        } else if let (Some(rd), Some(rt)) = (&opts.reference_dat, &opts.reference_txt) {
            reference_closed(rd, rt)?.map(|(rp, rk)| klmod::kl_template(&rp, &rk.pairs))
        } else {
            None
        };
        // No base supplied: falls back to the baked 3HT motif instead of erroring.
        let baked_base = base.is_none();
        let base = base.unwrap_or_else(|| klmod::kl_template_3ht(6));
        (klmod::kl_template_intra(6, Some(&base)), TemplateSource::CoarseIntra { baked_base })
    } else if let Some(key) = &opts.template_from {
        let m = kls
            .iter()
            .find(|k| &k.key == key)
            .ok_or_else(|| Error::Inconsistent(format!("no pseudoknot with key {key:?}")))?;
        if m.open_by_geometry_default(&pos) {
            return Err(Error::Inconsistent(format!(
                "KL {key:?} is open; a template needs a formed KL"
            )));
        }
        (klmod::kl_template(&pos, &m.pairs), TemplateSource::ThisDesign { key: key.clone() })
    } else if let Some(c) = closed.first() {
        (klmod::kl_template(&pos, &c.pairs), TemplateSource::ThisDesign { key: c.key.clone() })
    } else if let (Some(rdat), Some(rtxt)) = (&opts.reference_dat, &opts.reference_txt) {
        // Same lookup the deposited-family handedness hoist uses — one function,
        // not two copies that could disagree about which reference loop is picked.
        let (ref_pos, first_ref) = reference_closed(rdat, rtxt)?.ok_or_else(|| {
            Error::Inconsistent("reference design declares no kissing loops".into())
        })?;
        let t = klmod::kl_template(&ref_pos, &first_ref.pairs);
        // Keeps the reference loop, not just the distances: a design with no
        // formed KL anywhere cannot self-source a register or handedness reference.
        let key = first_ref.key.clone();
        reference_kl = Some(first_ref);
        reference_pos = Some(ref_pos);
        (t, TemplateSource::Reference { key })
    } else {
        // Last resort: dot-bracket string; only helices that measure closed here are kept.
        let helices: Vec<pk::PkHelix> = pkf
            .structure
            .as_deref()
            .map(|s| pk::pk_helices_from_structure(s, 6))
            .unwrap_or_default();
        let mut cand: Vec<(f64, Vec<(usize, usize)>)> = Vec::new();
        for h in &helices {
            let d: Vec<f64> = h.pairs.iter().map(|&(a, b)| pos.dist(a, b)).collect();
            let mean = d.iter().sum::<f64>() / d.len() as f64;
            if (mean - crate::units::KL_TARGET_NM).abs() <= 0.15 {
                let worst =
                    d.iter().map(|x| (x - crate::units::KL_TARGET_NM).abs()).fold(0.0f64, f64::max);
                cand.push((worst, h.pairs.clone()));
            }
        }
        if cand.is_empty() {
            // Terminal fallback: baked 3HT motif. Never an error; no design fails for
            // want of a template.
            (klmod::kl_template_3ht(6), TemplateSource::Baked3ht)
        } else {
            cand.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            let n_closed = cand.len();
            (
                klmod::kl_template(&pos, &cand[0].1),
                TemplateSource::DotBracket { n_closed, n_total: helices.len() },
            )
        }
    };

    if opts.kl_weld_motif && !motif_on {
        return Err(Error::Inconsistent(format!(
            "kl_weld_motif needs kl_template_source = \"motif\" (this build has {:?}); with any \
             other template the weld cage has no motif to take its rests from and the flag \
             would be a silent no-op. Set kl_weld_motif = false to build with this template",
            opts.kl_template_source.as_str()
        )));
    }
    if opts.kl_bkl_motif && !motif_on {
        return Err(Error::Inconsistent(format!(
            "kl_bkl_motif needs kl_template_source = \"motif\" (this build has {:?}); the \
             branched motif replaces the KL motif loop by loop and has nothing to replace \
             under another template. Set kl_bkl_motif = false to build with this template",
            opts.kl_template_source.as_str()
        )));
    }
    let mut kl_motif =
        if motif_on { Some(crate::model::kl_motif::KlMotifRefs::new()) } else { None };

    // Which caged loops are branched kissing loops, and which of their halves is the
    // hairpin. Classified from the dot-bracket, then every helix role read off the pair
    // list; a loop that fails either step stays on the KL motif and says why.
    // Loops the library gives an entry other than the default, by key; empty when every
    // caged loop is the default length or on the branched motif.
    let mut entry_of: BTreeMap<String, &'static lib::MotifEntry> = BTreeMap::new();
    let mut bkl_of: BTreeMap<String, Strand> = BTreeMap::new();
    if let (true, Some(refs)) = (opts.kl_bkl_motif, kl_motif.as_mut()) {
        let cls = crate::model::bkl_motif::classify_loops(
            pkf.structure.as_deref(),
            &kls,
            &caged,
            &pairs,
            klmod::KL_STEM_MAX_GAP,
        )?;
        for loop_ in &caged {
            if let Some(r) = cls.refs(&loop_.key) {
                refs.loops.insert(loop_.key.clone(), r);
                cage.bkl_motif.push(loop_.key.clone());
            }
        }
        bkl_of = cls.hairpin_of;
        cage.bkl_fallback = cls.fallback;
        cage.bkl_note = cls.note;
    }

    // Closing restraints for the caged loops.
    if !caged.is_empty() {
        let n_tpl = klmod::template_span(&template);
        let mut new_edges: Vec<klmod::KlEdge> = Vec::new();
        // Under the motif a covalent step keeps its built edge: the template's
        // offset-1 intra-half entries would otherwise sit alongside the backbone
        // edge at a second stiffness. The other templates append every entry.
        let have = klmod::normalised_edge_set(&model);
        let first_cage_edge = model.stretch.len();
        for loop_ in &caged {
            // Which entry of the library describes this loop. Selection is by family and
            // length: a branched loop takes the branched motif, every other caged loop
            // takes the entry for its own pair count, and a length no entry covers is
            // refused by name rather than part-caged.
            let entry = if motif_on && !bkl_of.contains_key(&loop_.key) {
                lib::check_loop_size(&loop_.key, loop_.pairs.len())?;
                let e = lib::covering(loop_.pairs.len()).expect("checked above");
                if !std::ptr::eq(e, lib::default_entry()) {
                    entry_of.insert(loop_.key.clone(), e);
                }
                Some(e)
            } else {
                None
            };
            let mut tpl = if let Some(&hairpin) = bkl_of.get(&loop_.key) {
                crate::model::bkl_motif::loop_template(hairpin)
            } else if let Some(e) = entry {
                let t = (e.loop_template)();
                if loop_.pairs.len() < e.n_bp {
                    klmod::truncate_template(&t, loop_.pairs.len())?
                } else {
                    t
                }
            } else if loop_.pairs.len() < n_tpl {
                klmod::truncate_template(&template, loop_.pairs.len())?
            } else {
                template.clone()
            };
            // Phase gate: unmet halves get rungs only, so they can rotate into register.
            if opts.phase_gate
                && klmod::is_hinged(&pos, &loop_.pairs)
                && !klmod::template_is_connected(&pos, &loop_.pairs, &tpl, opts.phase_lock_tol_nm)
            {
                let (rungs, dropped) = klmod::split_template(&tpl);
                phase_free.insert(loop_.key.clone(), dropped.len());
                tpl = rungs;
            }
            let mut mine = klmod::apply_template(&loop_.pairs, &tpl, k_kl)?;
            if motif_on {
                let before = mine.len();
                mine.retain(|e| !have.contains(&(e.u.min(e.v), e.u.max(e.v))));
                cage.n_covalent_skipped += before - mine.len();
            }
            if motif_on {
                let start = first_cage_edge + new_edges.len();
                cage.cage_edges.insert(loop_.key.clone(), (start..start + mine.len()).collect());
            }
            new_edges.extend(mine);
        }
        // Each loop the library put on a non-default entry is scored by that entry.
        if let Some(refs) = kl_motif.as_mut() {
            for (key, e) in &entry_of {
                refs.loops.insert(key.clone(), e.refs());
            }
        }
        // Appending in place preserves array order, matching the model's
        // invariant that edge arrays stay index-aligned across extensions.
        klmod::append_edges(&mut model, &new_edges);
        if motif_on {
            cage.governed.extend(new_edges.iter().flat_map(|e| [e.u, e.v]));
        }

        // The weld cage goes on after the loop cage and before the pipeline's stem
        // braces, fixture and half cages, all of which skip edges already present.
        if let (true, Some(refs)) = (opts.kl_weld_motif, kl_motif.as_mut()) {
            let mut have = klmod::normalised_edge_set(&model);
            let mut weld_edges: Vec<klmod::KlEdge> = Vec::new();
            let first_weld_edge = model.stretch.len();
            for loop_ in &caged {
                let (e, rep) = match bkl_of.get(&loop_.key) {
                    Some(&hairpin) => crate::model::bkl_motif::weld_edges(
                        &loop_.key,
                        &loop_.pairs,
                        &pairs,
                        &have,
                        hairpin,
                        k_kl,
                        klmod::KL_STEM_MAX_GAP,
                    ),
                    None => (entry_of
                        .get(&loop_.key)
                        .copied()
                        .unwrap_or_else(lib::default_entry)
                        .weld_edges)(
                        &loop_.key,
                        &loop_.pairs,
                        &pairs,
                        &have,
                        k_kl,
                        klmod::KL_STEM_MAX_GAP,
                    ),
                };
                have.extend(e.iter().map(|x| (x.u.min(x.v), x.u.max(x.v))));
                let start = first_weld_edge + weld_edges.len();
                cage.cage_edges
                    .entry(loop_.key.clone())
                    .or_default()
                    .extend(start..start + e.len());
                weld_edges.extend(e);
                refs.welds.push(rep);
            }
            cage.governed.extend(weld_edges.iter().flat_map(|e| [e.u, e.v]));
            klmod::append_edges(&mut model, &weld_edges);

            // The flank cage extends the weld cage: the six (KL) or three (bKL) unpaired
            // flank nucleotides in the motif's own context, all-pairs against loop, stem
            // and flank sites. Every covalent step between two motif sites has its backbone
            // edge rested on the motif distance (and stays the pair's only edge), and every
            // bending triple over three motif sites rests at the motif's angle: one
            // authority per member, the deposit's.
            if opts.kl_flank_motif {
                let mut have = klmod::normalised_edge_set(&model);
                let covalent: HashSet<(usize, usize)> = edges
                    .iter()
                    .zip(cls.iter())
                    .filter(|(_, c)| **c == EdgeClass::Backbone)
                    .map(|(&(a, b), _)| (a.min(b), a.max(b)))
                    .collect();
                let mut flank_edges: Vec<klmod::KlEdge> = Vec::new();
                let first_flank_edge = model.stretch.len();
                // nucleotide -> triple indices, for the rest-angle retarget below.
                let mut triples_at: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
                for (t, &(a, b, c)) in model.bend.triples.iter().enumerate() {
                    for n in [a, b, c] {
                        triples_at.entry(n).or_default().push(t);
                    }
                }
                for loop_ in &caged {
                    let is_bkl = bkl_of.contains_key(&loop_.key);
                    let (e, mut rep) = match bkl_of.get(&loop_.key) {
                        Some(&hairpin) => crate::model::bkl_motif::flank_edges(
                            &loop_.key,
                            &loop_.pairs,
                            &pairs,
                            &have,
                            &covalent,
                            hairpin,
                            k_kl,
                            klmod::KL_STEM_MAX_GAP,
                        ),
                        None => (entry_of
                            .get(&loop_.key)
                            .copied()
                            .unwrap_or_else(lib::default_entry)
                            .flank_edges)(
                            &loop_.key,
                            &loop_.pairs,
                            &pairs,
                            &have,
                            &covalent,
                            k_kl,
                            klmod::KL_STEM_MAX_GAP,
                        ),
                    };
                    cage.n_covalent_rested += rest_existing_edges(
                        &mut model,
                        &mut cage,
                        rep.covalent_rested.iter().map(|&(u, v, rest)| ((u, v), rest)),
                    );
                    cage.n_flank_sites += rep.n_flank_sites;
                    // A bending triple over three motif sites rests at the motif's angle,
                    // as the covalent step between two rests at the motif's distance: the
                    // built angle would pull against the cage at every flank and loop step.
                    let site_of: BTreeMap<usize, usize> = rep
                        .sites
                        .iter()
                        .enumerate()
                        .filter_map(|(s, n)| n.map(|n| (n, s)))
                        .collect();
                    let mut done: BTreeSet<usize> = BTreeSet::new();
                    for &n in site_of.keys() {
                        for &t in triples_at.get(&n).into_iter().flatten() {
                            if !done.insert(t) {
                                continue;
                            }
                            let (a, b, c) = model.bend.triples[t];
                            let (Some(&sa), Some(&sb), Some(&sc)) =
                                (site_of.get(&a), site_of.get(&b), site_of.get(&c))
                            else {
                                continue;
                            };
                            let site: fn(usize) -> [f64; 3] = if is_bkl {
                                crate::model::bkl_motif::ext_site
                            } else {
                                entry_of
                                    .get(&loop_.key)
                                    .copied()
                                    .unwrap_or_else(lib::default_entry)
                                    .ext_site
                            };
                            model.bend.rest_angle[t] =
                                crate::model::kl_motif::motif_angle(site, sa, sb, sc);
                            rep.bends_rested.push((a, b, c));
                        }
                    }
                    cage.n_bends_rested += rep.bends_rested.len();
                    have.extend(e.iter().map(|x| (x.u.min(x.v), x.u.max(x.v))));
                    let start = first_flank_edge + flank_edges.len();
                    cage.cage_edges
                        .entry(loop_.key.clone())
                        .or_default()
                        .extend(start..start + e.len());
                    flank_edges.extend(e);
                    refs.flanks.push(rep);
                }
                cage.governed.extend(flank_edges.iter().flat_map(|e| [e.u, e.v]));
                klmod::append_edges(&mut model, &flank_edges);
            }
        }
    }

    // Last of the cages, so the deposit-derived ones are already on the model: a declared
    // motif is held at its own exported geometry only where nothing better governs the
    // nucleotides.
    let mut motif_sites: BTreeSet<usize> = BTreeSet::new();
    let motif_lock = if opts.motif_lock {
        lock_declared_motifs(
            inputs,
            &mut model,
            &pairs,
            &mut cage,
            &pos,
            opts.motif_lock_unpaired,
            opts.motif_lock_validate,
            &mut motif_sites,
        )
    } else {
        crate::model::motif_lock::MotifLockReport::default()
    };

    // The A-form retarget goes on AFTER every cage, and skips what a cage owns: one
    // authority per edge, decided once. Nothing is released afterwards.
    let duplex_retarget = apply_duplex_retarget(
        &mut model,
        &edges,
        &retarget_plan,
        &motif_sites,
        BoundaryRule::default(),
    );

    // Must exclude OPEN kissing-loop pairs, or both halves fuse into one rigid body.
    let open_pair_set: BTreeSet<(usize, usize)> = open_loops
        .iter()
        .flat_map(|k| k.pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))))
        .collect();
    let seg_pairs: Vec<(usize, usize)> = pairs
        .iter()
        .copied()
        .filter(|&(a, b)| !open_pair_set.contains(&(a.min(b), a.max(b))))
        .collect();
    let segments = crate::solve::rigid::helix_segments(&seg_pairs, SEGMENT_MIN_BP);

    Ok(RelaxationCase {
        model,
        pos_built: pos,
        edges,
        edge_class: cls,
        pairs,
        kissing_loops: kls,
        unpaired_loops,
        open_loops,
        cage,
        template,
        template_source: Some(source),
        reference_kl,
        reference_pos,
        segments,
        unrestrained_loops: unrestrained,
        phase_free_loops: phase_free,
        kl_motif,
        duplex_retarget,
        motif_lock,
        strands,
        strand_notices,
        assembly: None,
    })
}

/// [`build_case_from`] with the `[assembly]` block applied first.
///
/// The spec's identity — one copy, no joins — goes through the unassembled path, so a
/// run that declares nothing to assemble is the run that would have happened anyway, and
/// `popts` is never read there.
///
/// # Errors
/// As [`build_case_from`], plus [`crate::model::assembly::replicate`]'s checks.
pub fn build_case_assembled(
    inputs: &CaseInputs,
    spec: &crate::model::assembly::AssemblySpec,
    opts: &CaseOptions,
    popts: crate::model::assembly::PlacementOptions<'_>,
) -> Result<RelaxationCase> {
    if spec.is_identity() {
        return build_case_from(inputs, opts);
    }
    let (assembled, plan) = crate::model::assembly::replicate(inputs, spec, popts)?;
    let mut case = build_case_from(&assembled, opts)?;
    case.assembly = Some(plan);
    Ok(case)
}

/// Re-rest edges the model already carries on the distances a motif cage declares.
///
/// One rule, one implementation, for both cages that own existing edges: the deposit's
/// flank cage and the export's declared-motif cage. A key the model carries no edge for is
/// skipped. Every key written is recorded on `cage.motif_rested`, which is what later
/// passes read to leave a motif's own steps alone.
fn rest_existing_edges(
    model: &mut ElasticModel,
    cage: &mut CageCoverage,
    rests: impl IntoIterator<Item = ((usize, usize), f64)>,
) -> usize {
    let edge_index: BTreeMap<(usize, usize), usize> = model
        .stretch
        .edges
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| ((a.min(b), a.max(b)), i))
        .collect();
    let mut n = 0;
    for ((u, v), rest) in rests {
        let key = (u.min(v), u.max(v));
        if let Some(&ei) = edge_index.get(&key) {
            model.stretch.rest_len[ei] = rest;
            cage.motif_rested.insert(key);
            n += 1;
        }
    }
    n
}

/// Read the design export and lay each selected motif's cage on the model.
///
/// Every absence and every rejection is a notice on the returned report; nothing here can
/// fail the build. An edge the model already carries between two sites of a caged motif is
/// re-rested on the motif distance rather than gaining a second edge, and the caged
/// nucleotides are collected into `motif_sites` so the `aform` retarget never reaches
/// them: the motif is the one authority on its own nucleotides, and two authorities on one
/// edge is the failure this rule exists to prevent.
fn lock_declared_motifs(
    inputs: &CaseInputs,
    model: &mut ElasticModel,
    pairs: &[(usize, usize)],
    cage: &mut CageCoverage,
    pos: &Positions,
    include_unpaired: bool,
    validate: bool,
    motif_sites: &mut BTreeSet<usize>,
) -> crate::model::motif_lock::MotifLockReport {
    use crate::model::motif_lock as ml;
    let Some(export) = inputs.export.as_ref() else {
        return ml::MotifLockReport {
            notices: inputs.export_notices.clone(),
            ..Default::default()
        };
    };
    let have = klmod::normalised_edge_set(model);
    let plan = ml::plan(
        export,
        &have,
        pairs,
        &cage.governed,
        pos,
        crate::units::K_KL_PHYSICAL,
        crate::units::K_STACK,
        include_unpaired,
        validate,
    );
    let mut rep = plan.report;
    rep.notices = inputs.export_notices.clone();
    if rep.locked.is_empty() {
        return rep;
    }
    rest_existing_edges(model, cage, plan.rested.iter().map(|(&k, &r)| (k, r)));
    motif_sites.extend(plan.governed.iter().copied());
    cage.governed.extend(plan.governed.iter().copied());
    // NOT registered in `cage.cage_edges`, so the stiffness ramp does not stage these
    // edges. Measured both ways: staging them through the ramp costs the design the flag
    // was built for its whole gain (2715 -> 13427 pN.nm, back to a 1-iteration death),
    // because a softened cage cannot hold the motif while the remaining A-form retargets
    // still pull on its boundary. The cage is the authority on its own nucleotides and
    // carries full stiffness from the first iteration. What that leaves unsolved is a
    // cage whose rests start far from the drawing — see the flag's note.
    klmod::append_edges(model, &plan.edges);
    rep
}

// ─── correct_crossover_rest ─────────────────────────────────────────────────

/// One retargeted crossover step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrossoverRestRecord {
    /// Lower endpoint.
    pub i: usize,
    /// Upper endpoint.
    pub j: usize,
    /// Rest length before, nm.
    pub before_nm: f64,
    /// Rest length after, nm — [`CrossoverRestTarget::rest_nm`].
    pub after_nm: f64,
}

/// Retarget backbone steps at strand crossovers to a physical rest length.
///
/// Retargeted only when index-consecutive, resting longer than
/// [`CrossoverRestTarget::gate_nm`], and both ends paired. Under
/// [`CrossoverRestTarget::Deposit`] the two partners must additionally be
/// non-consecutive, so the rule reaches a helix-jumping step and not a long step inside
/// one helix. `protect` lists steps (normalised) the motif cage has rested; they are
/// skipped.
///
/// A step already classified `EdgeClass::Crossov` rests on
/// [`crate::units::CROSSOVER_REST_NM`], which is below either gate, so this pass never
/// re-rests one: it reaches only the crossovers the edge classifier did not label.
pub fn correct_crossover_rest(
    model: &mut ElasticModel,
    pairs: &[(usize, usize)],
    protect: &BTreeSet<(usize, usize)>,
    target: CrossoverRestTarget,
) -> Vec<CrossoverRestRecord> {
    let paired: HashSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let partner: std::collections::HashMap<usize, usize> =
        pairs.iter().flat_map(|&(a, b)| [(a, b), (b, a)]).collect();
    let (gate, rest) = (target.gate_nm(), target.rest_nm());
    let mut recs = Vec::new();
    for n in 0..model.stretch.len() {
        let (i, j) = model.stretch.edges[n];
        // Backbone steps are index-consecutive; a step the motif rests is its own.
        if i.abs_diff(j) != 1 || protect.contains(&(i.min(j), i.max(j))) {
            continue;
        }
        let before = model.stretch.rest_len[n];
        if before <= gate {
            continue;
        }
        if !paired.contains(&i) || !paired.contains(&j) {
            continue;
        }
        if target == CrossoverRestTarget::Deposit {
            // The helix-jumping test: consecutive partners mean the helix continues.
            let (pi, pj) = (partner[&i], partner[&j]);
            if pi.abs_diff(pj) == 1 {
                continue;
            }
        }
        model.stretch.rest_len[n] = rest;
        recs.push(CrossoverRestRecord { i, j, before_nm: before, after_nm: rest });
    }
    recs
}

#[cfg(test)]
#[path = "../tests/model_build.rs"]
mod tests;
