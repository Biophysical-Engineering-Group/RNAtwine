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
/// stiffness scale. Offsets count from the KL start, so the template is index-free.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TemplateEntry {
    pub a: (Strand, usize),
    pub b: (Strand, usize),
    /// Rest length, nm.
    pub rest_nm: f64,
    /// Multiplier on the closing-restraint stiffness for this edge.
    pub k_scale: f64,
}

impl TemplateEntry {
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

/// Where a case's KL template came from; never an OPEN KL, whose register is undefined.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TemplateSource {
    /// Lifted from a CLOSED KL of this design.
    ThisDesign {
        /// The KL key it came from.
        key: String,
    },
    /// Lifted from a KL of an undeformed sibling design.
    Reference {
        /// The sibling's KL key, not its path.
        key: String,
    },
    /// Last resort: a closed 6-bp helix read off the dot-bracket string.
    DotBracket {
        /// Bracket helices that measured closed.
        n_closed: usize,
        /// Bracket helices found in total.
        n_total: usize,
    },
    /// Built from the deposited-structure constants, with no design geometry.
    Deposited,
    /// Deposited cross-half plus deposited intra-half.
    DepositedIntra,
    /// Coarse cross-half plus deposited intra-half.
    CoarseIntra {
        /// The cross-half base was the baked 3HT motif, not a lift.
        baked_base: bool,
    },
    /// The BAKED 3HT motif — the terminal fallback, and never an error.
    /// Reached when nothing better is available. See [`klmod::kl_template_3ht`].
    Baked3ht,
    /// The deposited kissing-loop motif (PDB 7PTQ) on the center-of-mass footing:
    /// an all-pairs cage over the 12 loop sites. See [`crate::model::kl_motif`].
    Motif,
}

impl TemplateSource {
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

    /// Whether this source is the built-in fallback rather than measured geometry.
    #[must_use]
    pub fn is_baked_default(&self) -> bool {
        // `CoarseIntra { baked_base: true }` counts: its cross-half rests ARE the
        // baked motif.
        matches!(self, Self::Baked3ht | Self::CoarseIntra { baked_base: true })
    }
}

/// Which kissing loops the closing cage reached, and why the rest did not.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CageCoverage {
    /// Keys of the caged loops, in `kissing_loops` order.
    pub caged: Vec<String>,
    /// The subset of `caged` that measured closed at the built geometry. Their built
    /// rung and diagonal stack edges are omitted; the cage supplies them at the motif's rests.
    pub closed_at_build: Vec<String>,
    /// Loops the cage did not reach, key -> why.
    pub uncaged: BTreeMap<String, String>,
    /// Caged loops on the branched motif ([`crate::model::bkl_motif`]).
    pub bkl_motif: Vec<String>,
    /// bKL-classified loops that stayed on the KL motif, key -> why. The report names each.
    pub bkl_fallback: BTreeMap<String, String>,
    /// Why no bKL classification ran at all under `kl_bkl_motif`, when it did not.
    pub bkl_note: Option<String>,
    /// Loops the four-pair entry covers whose family the context or a declaration chose, key
    /// -> family and how (`"aKL by context"`); empty when selection is by length.
    pub four_pair: BTreeMap<String, String>,
    /// Loops declared on the A-form family (`kl_family = "KEY:aform"`), in `kissing_loops`
    /// order.
    pub aform: Vec<String>,
    /// Nucleotides the motif governs: every loop- or weld-cage endpoint. A built-rest brace
    /// touching one is not added. Empty under every template but the motif.
    pub governed: BTreeSet<usize>,
    /// Loop-cage entries not appended because the pair is already a covalent edge, which
    /// keeps its own rest (see `n_covalent_rested`).
    pub n_covalent_skipped: usize,
    /// Covalent steps between two motif sites whose backbone edge the flank cage rested on
    /// the motif distance (they keep that one edge; no cage edge is laid over it).
    pub n_covalent_rested: usize,
    /// Flank nucleotides the flank cage governs (KL: up to 6 per loop; bKL: up to 3).
    pub n_flank_sites: usize,
    /// Bending triples over one motif cage's sites whose rest angle the flank cage set.
    pub n_bends_rested: usize,
    /// The steps of `n_covalent_rested`, normalized `(min, max)`; the rest retargets
    /// (`bulge_rest`, `crossover_rest`) leave them alone.
    pub motif_rested: BTreeSet<(usize, usize)>,
    /// Built-rest brace edges dropped for touching a governed site, by family
    /// (`"kl_half_rigid"`, `"kl_fixture"`, `"kl_stem_braces"`, `"seam_braces"`,
    /// `"bulge_pairs"`). Filled by the pipeline's assembly, not by `build_case`.
    pub legacy_dropped: BTreeMap<&'static str, usize>,
    /// Stretch-edge indices of each caged loop's cage (loop, weld and branch edges). Valid on
    /// the assembled model, which only appends and rescales. Empty unless the template is the motif.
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

    #[must_use]
    pub fn n_caged(&self) -> usize {
        self.caged.len()
    }

    #[must_use]
    pub fn is_caged(&self, key: &str) -> bool {
        self.caged.iter().any(|k| k == key)
    }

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
    pub model: ElasticModel,
    /// The as-built coordinates, nm.
    pub pos_built: Positions,
    /// One copy of the design as built, after its layout repair (and, for an assembly, in
    /// its junction state): the frame its orientation vectors `a1`/`a3` belong to, which a
    /// relaxed `.dat` rotates for every copy ([`crate::io::write_config::render_copies_from_str`]).
    /// For a design relaxed alone, its `com` is `pos_built` in oxDNA units.
    pub copy_frame: crate::io::elastic_build::Configuration,
    pub edges: Vec<(usize, usize)>,
    /// Per-edge class, parallel to `edges`.
    pub edge_class: Vec<EdgeClass>,
    pub pairs: Vec<(usize, usize)>,
    pub kissing_loops: Vec<KissingLoop>,
    /// Half-declared pseudoknot entries: kissing loops with no partner, restrained by nothing
    /// and absent from `kissing_loops` and every count derived from it. A
    /// [`pk::UnpairedKlClass::PartnerInStructure`] entry is an interaction the model omits.
    pub unpaired_loops: Vec<pk::UnpairedKl>,
    /// The subset open at build: by geometry (see [`KissingLoop::is_open`]), or because
    /// the loop's role does not close it. Their pairs carry no stack edges and join no
    /// segment.
    pub open_loops: Vec<KissingLoop>,
    pub cage: CageCoverage,
    /// The KL template, 16 entries per 6-bp loop.
    pub template: Vec<TemplateEntry>,
    pub template_source: Option<TemplateSource>,

    /// A formed KL from a sibling reference design; `None` when the template is this design's.
    pub reference_kl: Option<KissingLoop>,
    /// The coordinates `reference_kl` was measured in, nm.
    pub reference_pos: Option<Positions>,

    /// Helix segments, as lists of base pairs. Must **not** include an OPEN kissing loop's pairs,
    /// or both halves fuse into one rigid body.
    pub segments: Vec<Vec<(usize, usize)>>,

    /// Loops deliberately left WITHOUT a closing restraint (their role, or the legacy loop
    /// floor), key -> `n_bp`. Must be excluded from any success test: open by intent, not by
    /// failure.
    pub unrestrained_loops: BTreeMap<String, usize>,

    /// Loops RELEASED ([`CaseOptions::release_kl_keys`]): built closed, their cross-loop
    /// coupling removed when the model is assembled. Counted in every success test as closed
    /// loops are; the break test reads whether they stayed together.
    pub released_loops: BTreeSet<String>,
    /// Loops the KL braces leave out ([`CaseOptions::unbraced_kl_keys`]): a strain reference's
    /// joined sites, which the assembly's copies carry no braces at.
    pub unbraced_loops: BTreeSet<String>,

    /// Loops given RUNGS ONLY by the phase gate, key -> number of diagonals dropped: unmet
    /// where the solve starts ([`CaseOptions::phase_gate_at`]). Their halves can rotate into
    /// register; a solve started from the registered geometry (the final crossover stage)
    /// reads them met and cages them whole.
    pub phase_free_loops: BTreeMap<String, usize>,

    /// Motif-derived scoring references per loop (KL or bKL motif). `Some` only under
    /// `kl_template_source = "motif"`; every other path scores against the constants.
    pub kl_motif: Option<crate::model::kl_motif::KlMotifRefs>,

    /// Each caged loop's motif footprint, by key ([`MotifFootprint`]): the nucleotides of the
    /// motif in force's extended sites the design has (loop, the abutting helices' terminal
    /// pairs, flanks; a bKL's B, C5, C3 and fI_5a/fI_5b/fI_3/fJ_3), each with its site. Between
    /// copies the capsule term seats a join's own contacts over it. Empty off
    /// `kl_template_source = "motif"`.
    pub motif_footprint: BTreeMap<String, MotifFootprint>,

    /// Duplex edges rested off their built length by `duplex_rest_source = "aform"`, and
    /// where they came from; empty under `"built"`.
    pub duplex_retarget: DuplexRetarget,

    /// What `motif_lock` read and caged. Default, with no notices, when the flag is off.
    pub motif_lock: crate::model::motif_lock::MotifLockReport,

    /// Where one molecule ends and the next begins. No covalent structure (backbone edge,
    /// bending triple, exported chain) crosses a boundary; pairing-derived structure may.
    pub strands: Strands,
    pub strand_notices: Vec<String>,
    /// One line per degenerate step `degenerate_step_repair` respaced or left as drawn.
    pub linker_notices: Vec<String>,

    /// What the `[assembly]` block built; `None` is one copy with its pseudoknots as declared.
    pub assembly: Option<crate::model::assembly::AssemblyPlan>,
}

impl RelaxationCase {
    /// `N`, the nucleotide count.
    #[must_use]
    pub fn n_nt(&self) -> usize {
        self.pos_built.len()
    }

    /// The declared loops that carry a closing restraint: every loop but those its role (or
    /// the legacy loop floor) leaves unrestrained. A term that acts across a loop's two
    /// halves as if they were joined (the bend balance across the motif, the capsule
    /// pseudo-segment and chain link through it) is built from these; a half's own braces,
    /// which hold its motif and its pose on its stem whatever the role, are not.
    #[must_use]
    pub fn closing_loops(&self) -> Vec<KissingLoop> {
        self.kissing_loops.iter().filter(|k| self.restrains(&k.key)).cloned().collect()
    }

    /// Whether the loop `key` carries its closing restraints: neither left unrestrained nor
    /// released.
    #[must_use]
    pub fn restrains(&self, key: &str) -> bool {
        !self.unrestrained_loops.contains_key(key) && !self.released_loops.contains(key)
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

/// How a solve ended: `'converged' | 'iteration_cap' | 'stalled' | 'abnormal'`. `converged`
/// means exactly that the gradient's infinity norm is at or below the gradient stop
/// ([`crate::solve::lbfgs::GRAD_STOP_PN`]) at exit, whatever the exit route; every other label
/// names the exit of a run that did not get there. "Capped" is not "converged", and an
/// abnormal exit is suspect whatever its energy says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Termination {
    Converged,
    /// Stopped at the iteration limit above the gradient stop: not a minimum.
    IterationCap,
    /// The energy stopped falling above the gradient stop and every fresh start was spent.
    Stalled,
    /// The line search failed above the gradient stop, or the energy is not finite.
    Abnormal,
}

impl Termination {
    /// Classify a solver outcome: `converged` when the energy is finite and the gradient is at
    /// or below the gradient stop, whatever the exit; otherwise the exit's own label.
    #[must_use]
    pub fn classify(
        hit_iteration_cap: bool,
        message: &str,
        ok: bool,
        grad_norm: Option<f64>,
    ) -> Self {
        if ok && grad_norm.is_some_and(|g| g <= crate::solve::lbfgs::GRAD_STOP_PN) {
            return Self::Converged;
        }
        if hit_iteration_cap {
            return Self::IterationCap;
        }
        if message.to_uppercase().contains("ABNORMAL") || !ok {
            return Self::Abnormal;
        }
        if message.to_uppercase().contains("CONVERGENCE") && grad_norm.is_some() {
            return Self::Stalled;
        }
        // No gradient to read (a classification from the message alone): the exit's own word.
        Self::Converged
    }

    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Converged => "converged",
            Self::IterationCap => "iteration_cap",
            Self::Stalled => "stalled",
            Self::Abnormal => "abnormal",
        }
    }

    /// The label, with the stall qualifier a `converged` label carried before the gradient
    /// stop defined it (`converged (stalled: grad ratio 9.2e-5)`, read from older run files).
    /// A stall is now its own label, `stalled`, which needs no qualifier.
    #[must_use]
    pub fn label_with_stall(self, stalled: bool, grad_ratio: f64) -> String {
        if stalled && self == Self::Converged {
            format!("{} (stalled: grad ratio {grad_ratio:.1e})", self.as_str())
        } else {
            self.as_str().to_string()
        }
    }

    /// What to suspect at a stall: the function-reduction test fired above the gradient stop.
    pub const STALL_CAVEAT: &'static str = "the function-reduction test fired while the \
         gradient was still above the gradient stop, after every fresh start: suspect hard \
         clashes that the capped contact term can no longer trade against, a term whose \
         gradient disagrees with its energy, or a loop that never moved. Read clashes and KL \
         formed before the energy.";
}

// ─── constants ──────────────────────────────────────────────────────────────

pub use crate::units::{EI_SSRNA, EI_STRAND, K_BACKBONE, K_STACK};

/// Bend-sensitive stack diagonal stiffness, pN/nm, the DEFAULT softening: half of
/// [`crate::units::K_DIAGONAL_BEND_UNSOFTENED`]; the rescale in `build_solve_model` must match.
pub const K_DIAGONAL_BEND_SOFT: f64 = 459.5;

/// Segment floor for the SOLVER's segmentation, bp: a 1-2 bp paired run is a bendable body.
pub const SEGMENT_MIN_BP: usize = 1;

/// Segment floor used by the SEAM BRACE finder, bp; must stay separate from
/// [`SEGMENT_MIN_BP`], or no seam candidate survives.
pub const SEAM_SEGMENT_MIN_BP: usize = 3;

/// Longest backbone step left alone by [`correct_crossover_rest`], nm (above the 3HT
/// maximum of 11.15 A).
pub const CROSSOVER_REST_MAX_NM: f64 = 1.15;

/// Rest length assigned to an over-long crossover step by [`correct_crossover_rest`], nm:
/// the pyFuRNAce built span. Distinct from [`crate::units::CROSSOVER_REST_NM`], the deposit
/// value under `crossover_rest_source = "deposit"`.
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

/// Why a loop declared on the A-form family has no weld or flank cage, as both reports say.
const AFORM_UNWELDED: &str = "the A-form family welds no stem: the loop's stems and unpaired \
                              flanks are held by the elastics and the backbone alone";

/// How far a declared pair's width must be from the A-form ideal before its rests are
/// retargeted, nm: half the A-form pair width ([`crate::units::KL_TARGET_NM`]). It sits in an
/// empty gap (no declared rung in the reference designs is 1.158-1.613 nm wide); caged
/// nucleotides are skipped by [`apply_duplex_retarget`] first.
pub const DUPLEX_RETARGET_MIN_MOVE_NM: f64 = 0.5 * crate::units::KL_TARGET_NM;

/// Which duplex edges the `aform` retarget WOULD move, and to what: planned by
/// [`build_elastic`], written by [`apply_duplex_retarget`] once the cages are on the model.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DuplexRetargetPlan {
    /// `(edge index, built length nm, ideal rest nm)` per candidate edge, in edge order.
    pub moves: Vec<(usize, f64, f64)>,
}

impl DuplexRetargetPlan {
    #[must_use]
    pub fn len(&self) -> usize {
        self.moves.len()
    }
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.moves.is_empty()
    }
}

/// Which duplex edges [`apply_duplex_retarget`] moved off their built length.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DuplexRetarget {
    /// `(edge index, built length nm)` per retargeted edge, in edge order; the rest
    /// continuation interpolates from here to the ideal.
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
    #[must_use]
    pub fn len(&self) -> usize {
        self.from_built.len()
    }
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.from_built.is_empty()
    }
}

/// Who owns a duplex edge with exactly ONE endpoint inside a caged motif: it keeps its built
/// rest or takes the ideal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BoundaryRule {
    /// Leave the edge at its built rest.
    Built,
    /// Retarget it to the ideal, as a wholly uncaged edge would be. The adopted rule.
    #[default]
    Retarget,
}

/// Write the planned retarget onto the model, skipping what a caged motif owns: an edge with
/// BOTH endpoints in `motif_sites` is the cage's; one with exactly one is decided by
/// `boundary`. `edges` is index-aligned with the plan.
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
    pub model: ElasticModel,
    pub pos: Positions,
    pub edges: Vec<(usize, usize)>,
    pub edge_class: Vec<EdgeClass>,
    pub pairs: Vec<(usize, usize)>,
    /// Duplex edges the `aform` retarget PROPOSES to move, not yet written to the model;
    /// apply with [`apply_duplex_retarget`] once the caged nucleotides are known.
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
    /// Stiffness of the bend-sensitive diagonal, pN/nm; `None` means `k_diagonal`.
    pub k_diagonal_bend: Option<f64>,
    /// Bending rigidity for triples whose CENTER nucleotide is unpaired,
    /// pN*nm^2. `None` applies `ei_strand` everywhere — a category error for a
    /// designed single-stranded hinge.
    pub ei_ssrna: Option<f64>,
    /// Crossover rest length, nm. `None` takes it from `crossover_rest_source`:
    /// [`crate::units::CROSSOVER_REST_NM`] under `Deposit`, [`eb::infer_crossover_rest`]
    /// under `Inferred`.
    pub crossover_rest_nm: Option<f64>,
    /// How crossover edges are found and rested when `crossover_rest_nm` is `None`.
    pub crossover_rest_source: CrossoverRestSource,
    /// Rest source for the rung and cross-diagonals: built lengths or the ideal A-form duplex.
    pub duplex_rest_source: DuplexRestSource,
    pub with_diagonals: bool,
}

impl Default for ElasticParams {
    /// The calibrated backbone and strand values, `k_bp = k_diagonal = K_STACK`,
    /// the softened bend diagonal, and the ssRNA bending rigidity applied at
    /// unpaired centers.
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
/// `skip_pairs` must list every OPEN kissing loop's pairs. `kl_pairs` lists every kissing-loop
/// pair; under `Deposit` none bounds a crossover. Under `duplex_rest_source = "aform"` the
/// model keeps its BUILT duplex rests and returns the retarget as `duplex_retarget_pending`
/// for [`apply_duplex_retarget`]. No backbone edge or bending triple spans a molecule
/// boundary in `strands`.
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

/// [`build_elastic`] on inputs already in hand; an assembled model has no files to read.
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

    // Under `Aform` the three duplex classes are PLANNED to rest on the ideal, so a declared
    // pair drawn apart is asked to close; `apply_duplex_retarget` writes the plan once the
    // cages are known. Backbone and crossover rests have their own retarget paths.
    let mut duplex_retarget = DuplexRetargetPlan::default();
    if params.duplex_rest_source == DuplexRestSource::Aform {
        let ideal =
            crate::model::helixfit::duplex_rests(crate::model::helixfit::HelixParams::default());

        // Flagged by the PAIR, not the edge: a pair's rung says whether the build placed it as a
        // pair at all, and a retargeted step's diagonals must move with it.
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
            // A rung's two ends are flagged together; a diagonal spans two consecutive pairs and moves
            // when EITHER is flagged.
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
        None, // rest_angle measured from pos0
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
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TemplateChoice {
    /// Lift the template off a formed loop here or in a sibling. The legacy setting.
    Coarse,
    /// Build it from the deposited-structure constants; unlike `Coarse`, not underwound.
    Deposited,
    /// Deposited cross-half PLUS deposited intra-half rests.
    DepositedIntra,
    /// Coarse cross-half plus deposited intra-half; needs a formed loop or a reference.
    CoarseIntra,
    /// The deposited KL motif (PDB 7PTQ), center-of-mass footing: all 12 loop sites caged and
    /// every scoring reference from the same coordinates. The default and the adopted setting.
    #[default]
    Motif,
}

impl TemplateChoice {
    /// Parse the CLI/config spelling.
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
    #[must_use]
    pub fn is_self_contained(self) -> bool {
        matches!(self, Self::Deposited | Self::DepositedIntra | Self::Motif)
    }

    /// Every variant, for a CLI listing and the branch-coverage test.
    pub const ALL: [Self; 5] =
        [Self::Coarse, Self::Deposited, Self::DepositedIntra, Self::CoarseIntra, Self::Motif];
}

/// Options for [`build_case`]; the adopted values come from [`CaseOptions::new`].
#[derive(Debug, Clone, Default)]
pub struct CaseOptions {
    /// Shortest loop that gets a closing restraint. `None`, the default, restrains EVERY
    /// declared loop: the PK assignment is authoritative.
    pub min_kl_bp: Option<usize>,
    /// Assignment keys to leave unrestrained, for a site that binds a tile absent
    /// from this simulation.
    pub skip_kl_keys: Vec<String>,
    /// Loops to RELEASE: built and caged as their role closes them, the coupling across them
    /// then removed ([`crate::model::kl_release`]). The break test's open state. A key naming
    /// no restrained loop is ignored.
    pub release_kl_keys: Vec<String>,
    /// Loops the KL braces (`kl_fixture`, `kl_stem_braces`, `kl_half_rigid`) leave out: the
    /// joined sites of a per-copy strain reference (`assembly_strain_unbraced`).
    pub unbraced_kl_keys: Vec<String>,
    /// KL spring constant. `None` uses [`crate::units::K_KL_PHYSICAL`].
    pub k_kl: Option<f64>,
    /// Give a loop unconnected where the solve starts RUNGS ONLY so its halves can rotate into
    /// register, a loop within a copy and a join between copies alike.
    pub phase_gate: bool,
    /// Tolerance for the phase gate's connectivity test, nm.
    pub phase_lock_tol_nm: f64,
    /// Where the phase gate reads a loop's halves, nm, in the case's nucleotide order: the
    /// coordinates a solve is given (the session sets them from its start). `None` reads them
    /// on the build's own start: the built geometry, or an assembly's placement
    /// ([`crate::model::assembly::AssemblyPlan::start_nm`]).
    pub phase_gate_at: Option<Positions>,
    /// The coordinates the fold will start from when a solve is given them, nm, in the case's
    /// nucleotide order: an assembly's `start overlap:` line describes them ("the supplied
    /// start") instead of the placement. `None`, or a start of another length, describes the
    /// placement (or the built copies).
    pub start_at: Option<Positions>,
    /// An assembly's copy layout, so the build knows a join between copies (a loop whose halves
    /// lie in different copies): a join is never closed at build, so the placement walk does
    /// not change how it is caged. `None` outside an assembly.
    pub phase_gate_join_layout: Option<crate::model::assembly::CopyLayout>,
    /// Take the template from this KL key rather than the first closed one.
    pub template_from: Option<String>,
    /// Which template family to build; the motif and deposited variants need no reference.
    pub kl_template_source: TemplateChoice,
    /// Extend the motif cage to the two terminal pairs of each abutting stem (`kl_weld_motif`).
    /// Legal only with [`TemplateChoice::Motif`]; `build_case` refuses it otherwise.
    pub kl_weld_motif: bool,
    /// Which geometry the six-pair KL motif entry reads (`kl_template`, [`lib::KlTemplate`]):
    /// the tilted template (the default) or the deposited one (the legacy value). Inert
    /// without [`TemplateChoice::Motif`].
    pub kl_template: lib::KlTemplate,
    /// Score, cage and weld every branched kissing loop against the bKL motif (`kl_bkl_motif`).
    /// Legal only with [`TemplateChoice::Motif`].
    pub kl_bkl_motif: bool,
    /// Choose a loop the four-pair entry covers by its context (`kl_context_select`,
    /// [`lib::select`]). Inert without [`TemplateChoice::Motif`].
    pub kl_context_select: bool,
    /// The hand-in-hand family in the four-pair library (`kl_hih_motif`).
    pub kl_hih_motif: bool,
    /// Kissing-loop families declared per key (`kl_family`, [`lib::parse_declarations`]).
    pub kl_family: String,
    /// Hold each motif the design export could not infer a pairing for at its own exported
    /// geometry (`motif_lock`).
    pub motif_lock: bool,
    /// Widen `motif_lock` to motifs that declare no pairing (`motif_lock_unpaired`).
    pub motif_lock_unpaired: bool,
    /// Refuse a declared motif's cage when its own declared geometry is not physical
    /// (`motif_lock_validate`). Inert without `motif_lock`.
    pub motif_lock_validate: bool,
    /// Hold every library aptamer the design carries at its reference deposit's geometry
    /// (`aptamer_motif`).
    pub aptamer_motif: bool,
    /// Respace unpaired runs holding a covalent step drawn at (near) zero length
    /// (`degenerate_step_repair`).
    pub degenerate_step_repair: bool,
    /// Move a cell pyFuRNAce drew between carried cells onto the carried nucleotides it
    /// joins ([`crate::model::cell_seat`], `seat_drawn_cells`).
    pub seat_drawn_cells: bool,
    /// Build an assembly of identical copies for an exact-ring solve (`assembly_symmetric`):
    /// its start and where the phase gate reads are each moved onto the nearest exact ring
    /// before the gate reads them, so every copy's loops are gated alike
    /// ([`crate::solve::symmetry`]). With neither (the placement is the start), the gate reads
    /// the placement moved onto the ring, where the solve starts. The placed copies the rests
    /// come from are left as placed.
    pub symmetric_ring: bool,
    /// Junctions built in their other stacking state: the drawing is pivoted before any rest
    /// is read ([`crate::model::junction_state`]). Empty for the drawn state.
    pub junction_pivots: Vec<crate::model::junction_state::JunctionPivot>,
    /// Extend the weld cage to the unpaired flank nucleotides and rest every covalent step
    /// between two motif sites on the motif distance (`kl_flank_motif`).
    pub kl_flank_motif: bool,
    /// An undeformed sibling design's `.dat`, used when this design has no formed loop of its own.
    pub reference_dat: Option<std::path::PathBuf>,
    pub reference_txt: Option<std::path::PathBuf>,
    pub elastic: ElasticParams,
}

impl CaseOptions {
    /// The adopted build: the phase gate on, the motif template with its weld cage.
    ///
    /// Matches [`crate::config::Flags::default`]; the derived `Default` does not.
    #[must_use]
    pub fn new() -> Self {
        Self {
            phase_gate: true,
            phase_lock_tol_nm: klmod::PHASE_LOCK_TOL_NM,
            elastic: ElasticParams::default(),
            kl_template_source: TemplateChoice::Motif,
            kl_weld_motif: true,
            kl_template: lib::KlTemplate::Tilted,
            kl_bkl_motif: true,
            kl_context_select: true,
            kl_hih_motif: true,
            kl_flank_motif: true,
            motif_lock_validate: true,
            degenerate_step_repair: true,
            seat_drawn_cells: true,
            ..Self::default()
        }
    }

    /// The legacy build: [`Self::new`] with the coarse template, no weld cage, no bKL motif,
    /// and crossovers classified by span and rested on the inferred length.
    #[must_use]
    pub fn legacy_python() -> Self {
        Self {
            kl_template_source: TemplateChoice::Coarse,
            kl_weld_motif: false,
            kl_template: lib::KlTemplate::Deposit,
            kl_bkl_motif: false,
            kl_flank_motif: false,
            degenerate_step_repair: false,
            seat_drawn_cells: false,
            elastic: ElasticParams {
                crossover_rest_source: CrossoverRestSource::Inferred,
                ..ElasticParams::default()
            },
            ..Self::new()
        }
    }

    /// Whether [`CaseInputs::repair_layout`] has anything to do.
    #[must_use]
    pub fn repairs_layout(&self) -> bool {
        self.seat_drawn_cells || self.degenerate_step_repair || !self.junction_pivots.is_empty()
    }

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

/// Build the model, running twice: once to find open kissing loops, again to omit their
/// pairs from the stack edges (and, under the motif template, every caged closed loop's; see
/// [`CageCoverage`]). The chosen template is on `RelaxationCase::template_source`.
///
/// # Errors
/// `kl_weld_motif`/`kl_bkl_motif` without `Motif`, a bKL with a pair count the branched
/// motif cannot describe ([`Error::Inconsistent`]); read and index failures propagate.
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

/// One loop's motif footprint: each nucleotide the motif in force has a site for, assembled
/// index, with that site in the motif's own frame, nm (the motif's center-of-mass geometry,
/// what its cages rest on); the loop's `n_loop` sites first, in the motif's site order.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MotifFootprint {
    pub sites: Vec<(usize, [f64; 3])>,
    pub n_loop: usize,
    /// Each helix the motif abuts, as the design pairs it: every nucleotide of the stacked run
    /// through its terminal pairs' sites. The motif places the run's end; the run follows it
    /// rigidly.
    pub helices: Vec<Vec<usize>>,
}

/// Everything [`build_case`] reads off disk, in memory, so an assembly takes the same build.
#[derive(Debug, Clone)]
pub struct CaseInputs {
    /// The oxDNA configuration, oxDNA units.
    pub conf: eb::Configuration,
    pub pairs: Vec<(usize, usize)>,
    pub pkf: pk::PseudoknotFile,
    pub strands: Strands,
    pub strand_notices: Vec<String>,
    /// The design export, for `motif_lock`. Absent is normal.
    pub export: Option<crate::io::pyfurnace_json::Export>,
    pub export_notices: Vec<String>,
    /// Assembled joins on the plain duplex register (inverted caps, whose stems do not stack);
    /// the weld and flank cages skip them. Empty for a single design.
    pub unstacked_loops: Vec<String>,
}

impl CaseInputs {
    /// Apply every enabled change to the drawn layout in place - the seating of cells drawn
    /// between carried cells ([`crate::model::cell_seat`]), the respacing of degenerate
    /// covalent steps ([`crate::model::linker_rebuild`]), then the junction pivots
    /// ([`crate::model::junction_state`]) - and return the report lines.
    ///
    /// # Errors
    /// A junction pivot naming steps that are not a terminal four-way junction.
    pub fn repair_layout(&mut self, opts: &CaseOptions) -> Result<Vec<String>> {
        let mut notes = Vec::new();
        if opts.seat_drawn_cells {
            if let Some(e) = &self.export {
                notes.extend(crate::model::cell_seat::seat_drawn_cells(
                    &mut self.conf,
                    &self.strands,
                    &e.seats,
                    crate::units::OXU_TO_NM,
                ));
            }
        }
        if opts.degenerate_step_repair {
            notes.extend(crate::model::linker_rebuild::respace_degenerate_runs(
                &mut self.conf,
                &self.pairs,
                &self.strands,
                crate::units::OXU_TO_NM,
            ));
        }
        if !opts.junction_pivots.is_empty() {
            let js = self.four_way_junctions();
            notes.extend(crate::model::junction_state::apply(
                &mut self.conf.com,
                &mut self.conf.a1,
                &mut self.conf.a3,
                &js,
                &opts.junction_pivots,
            )?);
        }
        Ok(notes)
    }

    /// The design's four-way junctions, found on the stem pairs (kissing-loop pairs left out,
    /// or they would join the pieces a junction separates).
    #[must_use]
    pub fn four_way_junctions(&self) -> Vec<crate::model::junction_state::FourWayJunction> {
        let kl: HashSet<(usize, usize)> = self
            .pkf
            .kissing_loops
            .iter()
            .flat_map(|k| k.pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))))
            .collect();
        let stems: Vec<(usize, usize)> = self
            .pairs
            .iter()
            .copied()
            .filter(|&(i, j)| !kl.contains(&(i.min(j), i.max(j))))
            .collect();
        let strands = &self.strands;
        crate::model::junction_state::four_way_junctions(self.conf.n(), &stems, |i| {
            strands.is_covalent_step(i)
        })
    }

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
        let (mut export, mut export_notices) = crate::io::pyfurnace_json::read(dat_path);
        // An imported design declares its locks beside it; a pyFuRNAce export wins.
        if export.is_none() {
            if let Some((e, notes)) =
                crate::io::locks::read_beside(dat_path, &conf, pkf.sequence.as_deref())
            {
                export = e;
                export_notices = notes;
            }
        }
        Ok(Self {
            conf,
            pairs,
            pkf,
            strands,
            strand_notices,
            export,
            export_notices,
            unstacked_loops: Vec::new(),
        })
    }
}

/// [`build_case`] on inputs already in hand.
///
/// # Errors
/// As [`build_case`], less the read failures.
#[allow(clippy::too_many_lines)]
pub fn build_case_from(inputs: &CaseInputs, opts: &CaseOptions) -> Result<RelaxationCase> {
    if opts.repairs_layout() {
        let mut fixed = inputs.clone();
        let notes = fixed.repair_layout(opts)?;
        let mut case = build_case_from_inner(&fixed, opts)?;
        case.linker_notices = notes;
        return Ok(case);
    }
    build_case_from_inner(inputs, opts)
}

/// Whether `k` joins two copies of an assembly laid out as `layout`: its halves lie in different
/// copies.
#[must_use]
pub fn is_join(k: &KissingLoop, layout: Option<&crate::model::assembly::CopyLayout>) -> bool {
    layout.is_some_and(|l| !l.is_empty() && k.pairs.iter().any(|&(i, j)| !l.same_copy(i, j)))
}

fn build_case_from_inner(inputs: &CaseInputs, opts: &CaseOptions) -> Result<RelaxationCase> {
    let CaseInputs {
        conf,
        pairs: in_pairs,
        pkf,
        strands,
        strand_notices,
        export: _,
        export_notices: _,
        unstacked_loops,
    } = inputs;
    let strands = strands.clone();
    let strand_notices = strand_notices.clone();

    let k_kl = opts.k_kl.unwrap_or(crate::units::K_KL_PHYSICAL);

    // Pass one: coordinates only; its edge classes are never read.
    let first = build_elastic_from(conf, in_pairs, &opts.elastic, None, &[], &strands)?;
    let pos = first.pos;

    // A six-pair loop on the tilted template is read from its lower-numbered half. The template
    // is symmetric under the loop's two-fold, so which half it calls I changes no rest; reading
    // every such loop from one end makes the rest of the build (the loop's capsules, laid from
    // its first pair, and every cage, register and sum in pair order) the same whichever half
    // the design declares first. Joins between copies and the deposited template read as
    // declared.
    let kls: Vec<KissingLoop> = pkf
        .kissing_loops
        .iter()
        .map(|k| {
            let len = |r: (usize, usize)| r.1 + 1 - r.0;
            let six = len(k.fwd_range) == crate::model::kl_motif::N_BP
                && len(k.rev_range) == crate::model::kl_motif::N_BP;
            if opts.kl_template == lib::KlTemplate::Tilted
                && six
                && k.rev_range.0 < k.fwd_range.0
                && !is_join(k, opts.phase_gate_join_layout.as_ref())
            {
                KissingLoop::from_ranges(
                    k.key.clone(),
                    k.rev_range,
                    k.fwd_range,
                    k.energy_kcal,
                    k.d_e,
                )
            } else {
                k.clone()
            }
        })
        .collect();
    // A half-declared entry has no partner: no cage, template or formed test (see
    // [`RelaxationCase::unpaired_loops`]).
    let unpaired_loops = pk::classify_unpaired(pkf);

    // A loop whose role does not close it (`skip_kl_keys`) is open whatever the drawing
    // shows: its pairs are dropped, so a loop drawn closed can be opened, or joined to
    // another copy in its place.
    let skip_keys: HashSet<&str> = opts.skip_kl_keys.iter().map(String::as_str).collect();
    let role_open = |k: &KissingLoop| skip_keys.contains(k.key.as_str());
    // A join between copies is never closed at build: the relax forms it against its cage.
    // The placement walk closes the joins it seats copies by and leaves a ring's last one
    // open, so read on the build a ring's joins through two half-declared sites would differ.
    let join_layout = opts.phase_gate_join_layout.as_ref();
    let built_open = |k: &KissingLoop| is_join(k, join_layout) || k.open_by_geometry_default(&pos);
    let open_loops: Vec<KissingLoop> =
        kls.iter().filter(|k| built_open(k) || role_open(k)).cloned().collect();
    let closed: Vec<&KissingLoop> =
        kls.iter().filter(|k| !built_open(k) && !role_open(k)).collect();

    let mut unrestrained: BTreeMap<String, usize> = BTreeMap::new();
    let mut phase_free: BTreeMap<String, usize> = BTreeMap::new();

    // Which loops the cage reaches: the motif cages every loop that passes the gate, closed
    // or not; every other template cages open loops only.
    let motif_on = opts.kl_template_source == TemplateChoice::Motif;
    let min_bp_kl = opts.min_kl_bp.unwrap_or(0);
    let gated = |k: &KissingLoop| role_open(k) || k.pairs.len() < min_bp_kl;
    let mut cage = CageCoverage::default();
    let mut caged: Vec<&KissingLoop> = Vec::new();
    for k in &kls {
        if role_open(k) && !built_open(k) {
            unrestrained.insert(k.key.clone(), k.pairs.len());
            cage.uncaged.insert(
                k.key.clone(),
                "closed at build; its role opens it, so its pairs are dropped".into(),
            );
            continue;
        }
        if built_open(k) {
            if gated(k) {
                unrestrained.insert(k.key.clone(), k.pairs.len());
                cage.uncaged.insert(
                    k.key.clone(),
                    "open; its role does not close it, or below the legacy loop floor".into(),
                );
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
            cage.uncaged
                .insert(k.key.clone(), "closed at build; below the legacy loop floor".into());
            continue;
        } else {
            cage.closed_at_build.push(k.key.clone());
        }
        cage.caged.push(k.key.clone());
        caged.push(k);
    }

    // Pass two, now that the open KLs are known: an open loop's pairs carry no stack edges,
    // nor do a caged closed loop's, whose rungs and diagonals the cage supplies (a built copy
    // alongside would double the stiffness).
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
        ((lib::kl_entry(opts.kl_template).loop_template)(), TemplateSource::Motif)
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
    // The six-pair KL entry of the template in force: every loop on it is scored on the
    // case's top-level references, its own entry otherwise.
    let kl_default = lib::kl_entry(opts.kl_template);
    let mut kl_motif = if motif_on {
        Some(crate::model::kl_motif::KlMotifRefs::with_default(kl_default.refs()))
    } else {
        None
    };

    // A loop the four-pair entry covers is chosen by its context or a declaration, read on the
    // stems (every loop's pairs left out) and the covalent steps.
    let declared = lib::parse_declarations(&opts.kl_family)?;
    lib::check_declared_keys(
        &declared,
        kls.iter().map(|k| k.key.as_str()).chain(pkf.incomplete.iter().map(|(k, _)| k.as_str())),
    )?;
    if !declared.is_empty() && !motif_on {
        return Err(Error::Inconsistent(format!(
            "kl_family declares families, but kl_template_source = \"{}\" cages no loop on a \
             library family, so the declarations would be dropped",
            opts.kl_template_source.as_str()
        )));
    }
    let select = lib::Selection {
        context: opts.kl_context_select,
        declared: &declared,
        hih: opts.kl_hih_motif,
    };
    let grid = (opts.kl_context_select || !declared.is_empty()).then(|| {
        lib::ContextGrid::new(
            pos.len(),
            &pairs,
            kls.iter().flat_map(|k| k.pairs.iter().copied()),
            &strands,
        )
    });
    let mut refused: Vec<(String, String)> = Vec::new();

    // A four-pair loop the context or a declaration puts on the hand-in-hand motif is a bulge
    // kissing a hairpin, which the bKL classifier would read as a short bKL: it is left out.
    let hih_keys: BTreeSet<String> = if motif_on && opts.kl_hih_motif {
        caged
            .iter()
            .filter(|k| k.pairs.len() == crate::model::hih_motif::N_BP)
            .filter(|k| !unstacked_loops.contains(&k.key))
            .filter(|k| {
                let ctx = grid.as_ref().map_or(lib::LoopContext { fwd: None, rev: None }, |g| {
                    g.halves(k.fwd_range, k.rev_range)
                });
                matches!(
                    lib::select(&k.key, k.pairs.len(), &ctx, select),
                    Ok(Ok(p)) if p.family == Some(lib::Family::Hih)
                )
            })
            .map(|k| k.key.clone())
            .collect()
    } else {
        BTreeSet::new()
    };
    // A loop declared on the A-form family takes no motif of the library and no weld; like a
    // hih loop it is left out of the bKL classifier, which reads a bulge kissing a hairpin.
    let aform_keys: BTreeSet<String> = if motif_on {
        caged
            .iter()
            .filter(|k| !unstacked_loops.contains(&k.key))
            .filter(|k| {
                let ctx = grid.as_ref().map_or(lib::LoopContext { fwd: None, rev: None }, |g| {
                    g.halves(k.fwd_range, k.rev_range)
                });
                matches!(
                    lib::select(&k.key, k.pairs.len(), &ctx, select),
                    Ok(Ok(p)) if p.family == Some(lib::Family::Aform)
                )
            })
            .map(|k| k.key.clone())
            .collect()
    } else {
        BTreeSet::new()
    };

    // Which caged loops are branched kissing loops, and which half is the hairpin; a loop that
    // fails classification stays on the KL motif and says why. `entry_of`: loops the library
    // gives a non-default entry, by key.
    let mut entry_of: BTreeMap<String, &'static lib::MotifEntry> = BTreeMap::new();
    let mut bkl_of: BTreeMap<String, Strand> = BTreeMap::new();
    if let (true, Some(refs)) = (opts.kl_bkl_motif, kl_motif.as_mut()) {
        let bkl_candidates: Vec<&KissingLoop> = caged
            .iter()
            .copied()
            .filter(|k| !hih_keys.contains(&k.key) && !aform_keys.contains(&k.key))
            // A declared loop takes its family or is refused by `select`, never the bKL instead.
            .filter(|k| lib::declared_family(&declared, &k.key).is_none())
            .collect();
        let cls = crate::model::bkl_motif::classify_loops(
            pkf.structure.as_deref(),
            &kls,
            &bkl_candidates,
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

    // Each caged loop's motif footprint (see `RelaxationCase::motif_footprint`).
    let mut motif_footprint: BTreeMap<String, MotifFootprint> = BTreeMap::new();
    if !caged.is_empty() {
        let n_tpl = klmod::template_span(&template);
        let mut new_edges: Vec<klmod::KlEdge> = Vec::new();
        // Under the motif a covalent step keeps its built edge: the template's
        // offset-1 intra-half entries would otherwise sit alongside the backbone
        // edge at a second stiffness. The other templates append every entry.
        let have = klmod::normalised_edge_set(&model);
        let first_cage_edge = model.stretch.len();
        let gate_pos = opts.phase_gate_at.as_ref().filter(|p| p.len() == pos.len()).unwrap_or(&pos);
        for loop_ in &caged {
            // A join on the plain duplex register is not a kissing loop: an ideal A-form duplex
            // of its own length cages, registers and tests it, whatever that length.
            let duplex_join = motif_on && unstacked_loops.contains(&loop_.key);
            if let (true, Some(f @ (lib::Family::Akl | lib::Family::Hih))) =
                (duplex_join, lib::declared_family(&declared, &loop_.key))
            {
                refused.push((
                    loop_.key.clone(),
                    format!(
                        "declared {} in kl_family, but the join is on the plain duplex register (an \
                         inverted cap, or assembly_join_duplex)",
                        f.word()
                    ),
                ));
                continue;
            }
            // A loop declared on the A-form family is caged as a duplex join is, at its own length.
            let aform = aform_keys.contains(&loop_.key);
            // Which library entry describes this loop: the branched motif for a bKL, else the entry
            // for its pair count, a four-pair loop's by its context; a length no entry covers is
            // refused by name, a context no family fits by both halves' shapes.
            let entry = if motif_on && !duplex_join && !aform && !bkl_of.contains_key(&loop_.key) {
                let ctx = grid.as_ref().map_or(lib::LoopContext { fwd: None, rev: None }, |g| {
                    g.halves(loop_.fwd_range, loop_.rev_range)
                });
                let pick = match lib::select(&loop_.key, loop_.pairs.len(), &ctx, select)? {
                    Ok(p) => p,
                    Err(why) => {
                        refused.push((loop_.key.clone(), why));
                        continue;
                    }
                };
                if let (Some(f), lib::Chosen::Context | lib::Chosen::Declared) =
                    (pick.family, pick.chosen)
                {
                    cage.four_pair
                        .insert(loop_.key.clone(), format!("{} {}", f.word(), pick.chosen.word()));
                }
                let e = lib::in_force(
                    pick.entry.expect("an aform loop is caged before the library is read"),
                    opts.kl_template,
                );
                if !std::ptr::eq(e, kl_default) {
                    entry_of.insert(loop_.key.clone(), e);
                }
                Some(e)
            } else {
                None
            };
            let mut tpl = if duplex_join || aform {
                let n = loop_.pairs.len();
                if let Some(refs) = kl_motif.as_mut() {
                    let r = if aform {
                        crate::model::duplex_join::aform_refs(n)?
                    } else {
                        crate::model::duplex_join::refs(n)?
                    };
                    refs.loops.insert(loop_.key.clone(), r);
                }
                if aform {
                    cage.aform.push(loop_.key.clone());
                }
                crate::model::duplex_join::loop_template(n)?
            } else if let Some(&hairpin) = bkl_of.get(&loop_.key) {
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
            // Phase gate: halves unmet where the solve starts get rungs only, so they can
            // rotate into register; a loop within a copy and a join between copies alike. Read
            // at the start, not the build: a build that happens to meet one join of an assembly
            // and not the next would cage the two differently.
            if opts.phase_gate
                && !klmod::template_is_connected(
                    gate_pos,
                    &loop_.pairs,
                    &tpl,
                    opts.phase_lock_tol_nm,
                )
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
        if !refused.is_empty() {
            return Err(lib::refusal(&refused, opts.kl_hih_motif));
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

        // Each caged loop's motif footprint, assembled indices: its loop, the abutting helices'
        // terminal pairs and its flanks as the motif in force reads them (the flank cage's site
        // map, whatever cages are on), so the capsule term seats a join's own contacts
        // (`CapsuleContact::between_copies`). A duplex-register or A-form join has no footprint
        // beyond its halves.
        if motif_on {
            let none: HashSet<(usize, usize)> = HashSet::new();
            let mut partner_of: BTreeMap<usize, usize> = BTreeMap::new();
            for &(a, b) in &pairs {
                partner_of.insert(a, b);
                partner_of.insert(b, a);
            }
            // Every kissing loop's own pairs stop a helix run: a stem ends where a loop begins.
            let loop_nt: HashSet<usize> =
                kls.iter().flat_map(|k| k.pairs.iter().flat_map(|&(a, b)| [a, b])).collect();
            for loop_ in &caged {
                if unstacked_loops.contains(&loop_.key) || aform_keys.contains(&loop_.key) {
                    continue;
                }
                let (_, rep) = match bkl_of.get(&loop_.key) {
                    Some(&hairpin) => crate::model::bkl_motif::flank_edges(
                        &loop_.key,
                        &loop_.pairs,
                        &pairs,
                        &none,
                        &none,
                        hairpin,
                        k_kl,
                        klmod::KL_STEM_MAX_GAP,
                    ),
                    None => (entry_of.get(&loop_.key).copied().unwrap_or(kl_default).flank_edges)(
                        &loop_.key,
                        &loop_.pairs,
                        &pairs,
                        &none,
                        &none,
                        k_kl,
                        klmod::KL_STEM_MAX_GAP,
                    ),
                };
                let is_bkl = bkl_of.contains_key(&loop_.key);
                let site: fn(usize) -> [f64; 3] = if is_bkl {
                    crate::model::bkl_motif::ext_site
                } else {
                    entry_of.get(&loop_.key).copied().unwrap_or(kl_default).ext_site
                };
                let mut at = rep.sites.clone();
                // The bKL's fI_5a is the motif's though no cage site: the nucleotide 5' of fI_5b.
                if is_bkl {
                    let (a, b) =
                        (crate::model::bkl_motif::FLANK_I_5A, crate::model::bkl_motif::FLANK_I_5B);
                    if let Some(&Some(n)) = at.get(b) {
                        at[a] = Some(n - 1);
                    }
                }
                let n_loop = 2 * loop_.pairs.len();
                let sites: Vec<(usize, [f64; 3])> =
                    at.iter().enumerate().filter_map(|(s, n)| n.map(|n| (n, site(s)))).collect();
                // Each abutting helix: the stacked run of design pairs through a terminal site.
                let mut helices: Vec<Vec<usize>> = Vec::new();
                for &(n, _) in sites.iter().skip(n_loop) {
                    let Some(&p) = partner_of.get(&n) else { continue };
                    if helices.iter().any(|h| h.contains(&n)) {
                        continue;
                    }
                    let mut run = vec![n, p];
                    for dir in [-1isize, 1] {
                        let (mut x, mut y) = (n, p);
                        while let (Some(x2), Some(y2)) =
                            (x.checked_add_signed(dir), y.checked_add_signed(-dir))
                        {
                            if partner_of.get(&x2) != Some(&y2)
                                || loop_nt.contains(&x2)
                                || loop_nt.contains(&y2)
                            {
                                break;
                            }
                            run.extend([x2, y2]);
                            (x, y) = (x2, y2);
                        }
                    }
                    run.sort_unstable();
                    run.dedup();
                    helices.push(run);
                }
                if at.iter().take(n_loop).all(Option::is_some) {
                    motif_footprint
                        .insert(loop_.key.clone(), MotifFootprint { sites, n_loop, helices });
                }
            }
        }

        // The weld cage goes on after the loop cage and before the pipeline's stem
        // braces, fixture and half cages, all of which skip edges already present.
        if let (true, Some(refs)) = (opts.kl_weld_motif, kl_motif.as_mut()) {
            let mut have = klmod::normalised_edge_set(&model);
            let mut weld_edges: Vec<klmod::KlEdge> = Vec::new();
            let first_weld_edge = model.stretch.len();
            for loop_ in &caged {
                if unstacked_loops.contains(&loop_.key) {
                    refs.welds.push(crate::model::kl_motif::WeldCageReport {
                        key: loop_.key.clone(),
                        motif: "KL",
                        n_stem_pairs_i: 0,
                        n_stem_pairs_j: 0,
                        n_branch_pairs: 0,
                        n_edges: 0,
                        skipped: Some(
                            "a join on the plain duplex register (a sticky end, or an inverted \
                             cap): no kissing-loop motif describes it, so there is no motif \
                             closing pair to weld"
                                .to_string(),
                        ),
                    });
                    continue;
                }
                if aform_keys.contains(&loop_.key) {
                    refs.welds.push(crate::model::kl_motif::WeldCageReport {
                        key: loop_.key.clone(),
                        motif: "aform",
                        n_stem_pairs_i: 0,
                        n_stem_pairs_j: 0,
                        n_branch_pairs: 0,
                        n_edges: 0,
                        skipped: Some(AFORM_UNWELDED.to_string()),
                    });
                    continue;
                }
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
                    None => (entry_of.get(&loop_.key).copied().unwrap_or(kl_default).weld_edges)(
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

            // The flank cage extends the weld cage over the six (KL) or three (bKL) unpaired flank
            // nucleotides. Covalent steps and bending triples over motif sites rest on the motif's
            // distance and angle: one authority per member, the deposit's.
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
                    if unstacked_loops.contains(&loop_.key) {
                        continue;
                    }
                    if aform_keys.contains(&loop_.key) {
                        refs.flanks.push(crate::model::kl_motif::FlankCageReport {
                            key: loop_.key.clone(),
                            motif: "aform",
                            n_flank_sites: 0,
                            n_edges: 0,
                            covalent_rested: Vec::new(),
                            bends_rested: Vec::new(),
                            sites: Vec::new(),
                            skipped: Some(AFORM_UNWELDED.to_string()),
                        });
                        continue;
                    }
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
                        None => {
                            (entry_of.get(&loop_.key).copied().unwrap_or(kl_default).flank_edges)(
                                &loop_.key,
                                &loop_.pairs,
                                &pairs,
                                &have,
                                &covalent,
                                k_kl,
                                klmod::KL_STEM_MAX_GAP,
                            )
                        }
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
                                entry_of.get(&loop_.key).copied().unwrap_or(kl_default).ext_site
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

    // PROBE (scratch tree only): stretch and bend rests read on each motif's own geometry
    // (`model::motif_rest`), staged by PROBE_MOTIF_REST_STAGE. Off (0) leaves the build as BB.
    {
        use crate::model::motif_rest::{turn, Plan, RestReport};
        let stage = crate::model::motif_rest::stage();
        if stage > 0 && !motif_footprint.is_empty() {
            let plan = Plan::new(&motif_footprint, &cage.governed, &pairs)
                .with_layout(opts.phase_gate_join_layout.as_ref());
            // S3c: run interiors at the drawing's own total twist (PROBE_S3C=0: the P6 rule).
            let plan = if stage >= 3 && crate::model::motif_rest::s3c_on() {
                let p = plan.with_conserved_twist(&model.pos0);
                let (n, skip, worst) = p.s3c_summary();
                eprintln!("PROBE S3c: {n} run(s) relaid at their drawn total twist, {skip} left A-form; largest |tau - A-form| {worst:.2} deg");
                p
            } else {
                plan
            };
            let mut rep =
                RestReport { stage, n_footprints: plan.geoms.len(), ..RestReport::default() };
            for g in &plan.geoms {
                rep.runs += g.n_runs;
                rep.runs_unanchored += g.n_runs_unanchored;
                rep.runs_skipped += g.n_runs_skipped;
                rep.worst_anchor_resid_nm = rep.worst_anchor_resid_nm.max(g.worst_anchor_resid_nm);
            }
            for k in 0..edges.len().min(model.stretch.edges.len()) {
                if !matches!(
                    cls[k],
                    EdgeClass::Backbone
                        | EdgeClass::Rung
                        | EdgeClass::DiagonalT
                        | EdgeClass::DiagonalB
                ) {
                    continue;
                }
                let (i, j) = model.stretch.edges[k];
                if (i.min(j), i.max(j)) != (edges[k].0.min(edges[k].1), edges[k].0.max(edges[k].1))
                {
                    continue;
                }
                let Some((c, f)) = plan.classify(&[i, j]) else { continue };
                if !Plan::in_stage(c, stage) {
                    continue;
                }
                let (Some(p), Some(q)) = (plan.pos(f, i), plan.pos(f, j)) else { continue };
                model.stretch.rest_len[k] =
                    ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
                cage.motif_rested.insert((i.min(j), i.max(j)));
                *rep.stretch.entry(c).or_default() += 1;
            }
            for t in 0..model.bend.triples.len() {
                let (x, y, z) = model.bend.triples[t];
                let Some((c, f)) = plan.classify(&[x, y, z]) else { continue };
                if !Plan::in_stage(c, stage) {
                    continue;
                }
                let (Some(p), Some(q), Some(r)) = (plan.pos(f, x), plan.pos(f, y), plan.pos(f, z))
                else {
                    continue;
                };
                model.bend.rest_angle[t] = turn(p, q, r);
                *rep.bend.entry(c).or_default() += 1;
            }
            eprintln!("{}", rep.line());
        }
        if std::env::var("PROBE_HASH").is_ok() {
            let hs = crate::model::motif_rest::probe_hash(
                model
                    .stretch
                    .edges
                    .iter()
                    .zip(&model.stretch.rest_len)
                    .flat_map(|(&(i, j), r)| [i as u64, j as u64, r.to_bits()]),
            );
            let hb = crate::model::motif_rest::probe_hash(
                model
                    .bend
                    .triples
                    .iter()
                    .zip(&model.bend.rest_angle)
                    .flat_map(|(&(x, y, z), r)| [x as u64, y as u64, z as u64, r.to_bits()]),
            );
            let plan = Plan::new(&motif_footprint, &cage.governed, &pairs)
                .with_layout(opts.phase_gate_join_layout.as_ref());
            let mut cl: Vec<u64> = Vec::new();
            for &(i, j) in &model.stretch.edges {
                if let Some((c, f)) = plan.classify(&[i, j]) {
                    cl.extend([i as u64, j as u64, c as u64, f as u64]);
                }
            }
            for &(x, y, z) in &model.bend.triples {
                if let Some((c, f)) = plan.classify(&[x, y, z]) {
                    cl.extend([x as u64, y as u64, z as u64, c as u64, f as u64]);
                }
            }
            if let Ok(dir) = std::env::var("PROBE_REST_DUMP") {
                let k = crate::model::motif_rest::PROBE_DUMP_SEQ
                    .fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let mut s = String::new();
                for (&(i, j), r) in model.stretch.edges.iter().zip(&model.stretch.rest_len) {
                    s.push_str(&format!("s\t{i}\t{j}\t\t{r:.17e}\n"));
                }
                for (&(x, y, z), r) in model.bend.triples.iter().zip(&model.bend.rest_angle) {
                    s.push_str(&format!("b\t{x}\t{y}\t{z}\t{r:.17e}\n"));
                }
                let fp: Vec<String> = motif_footprint
                    .iter()
                    .map(|(key, f)| {
                        format!("f\t{key}\t{:?}", f.sites.iter().take(4).collect::<Vec<_>>())
                    })
                    .collect();
                s.push_str(&fp.join("\n"));
                let _ = std::fs::write(format!("{dir}/build_{k:03}_{}.tsv", pairs.len()), s);
            }
            eprintln!(
                "PROBE HASH build n_nt {} stretch {:016x} bend {:016x} class+footprint {:016x} ({} edges, {} triples)",
                pairs.len(), hs, hb, crate::model::motif_rest::probe_hash(cl), model.stretch.edges.len(), model.bend.triples.len()
            );
        }
    }

    // Last of the cages: a library aptamer at its reference deposit's geometry, then a
    // declared motif at its own exported geometry only where nothing deposit-derived (a
    // kissing-loop template or an aptamer) governs the nucleotides.
    let mut motif_sites: BTreeSet<usize> = BTreeSet::new();
    let aptamers = if opts.aptamer_motif {
        Some(lock_aptamers(
            pkf.sequence.as_deref(),
            &strands,
            &mut model,
            &pairs,
            &mut cage,
            &pos,
            &mut motif_sites,
        ))
    } else {
        None
    };
    let mut motif_lock = if opts.motif_lock {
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
    if let Some((locked, skipped, notes)) = aptamers {
        motif_lock.n_aptamer = locked.len();
        motif_lock.locked.splice(0..0, locked);
        motif_lock.aptamer_skipped = skipped;
        motif_lock.aptamer_notices = notes;
    }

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

    // Released: restrained loops (drawn closed or caged to close) the break test names.
    let released_loops: BTreeSet<String> = kls
        .iter()
        .filter(|k| opts.release_kl_keys.iter().any(|r| r == &k.key))
        .filter(|k| !unrestrained.contains_key(&k.key))
        .map(|k| k.key.clone())
        .collect();
    Ok(RelaxationCase {
        model,
        pos_built: pos,
        copy_frame: conf.clone(),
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
        released_loops,
        unbraced_loops: opts.unbraced_kl_keys.iter().cloned().collect(),
        phase_free_loops: phase_free,
        kl_motif,
        motif_footprint,
        duplex_retarget,
        motif_lock,
        strands,
        strand_notices,
        linker_notices: Vec::new(),
        assembly: None,
    })
}

/// [`build_case_from`] with the `[assembly]` block applied first. A spec of one copy and
/// no joins takes the unassembled path.
///
/// # Errors
/// As [`build_case_from`], plus [`crate::model::assembly::replicate`]'s checks.
pub fn build_case_assembled(
    inputs: &CaseInputs,
    spec: &crate::model::assembly::AssemblySpec,
    opts: &CaseOptions,
    popts: crate::model::assembly::PlacementOptions<'_>,
) -> Result<RelaxationCase> {
    // The junction states come from the spec, so every caller builds the same state.
    let with_pivots;
    let opts = if spec.pivots.is_empty() || opts.junction_pivots == spec.pivots {
        opts
    } else {
        let mut o = opts.clone();
        o.junction_pivots = spec.pivots.clone();
        with_pivots = o;
        &with_pivots
    };
    if spec.is_identity() {
        return build_case_from(inputs, opts);
    }
    let drawn = inputs;
    // Repaired BEFORE placement, which reads the arm geometry the joins are fitted on.
    let rebuilt;
    let mut notes = Vec::new();
    let inputs = if opts.repairs_layout() {
        let mut fixed = inputs.clone();
        notes = fixed.repair_layout(opts)?;
        rebuilt = fixed;
        &rebuilt
    } else {
        inputs
    };
    // The joins' motifs are chosen as the build chooses its loops'.
    let popts = crate::model::assembly::PlacementOptions {
        kl_context_select: opts.kl_context_select
            && opts.kl_template_source == TemplateChoice::Motif,
        kl_hih_motif: opts.kl_hih_motif,
        kl_family: &opts.kl_family,
        kl_template: opts.kl_template,
        kl_bkl_motif: opts.kl_bkl_motif && opts.kl_template_source == TemplateChoice::Motif,
        ..popts
    };
    let (assembled, mut plan) = crate::model::assembly::replicate(inputs, spec, popts)?;
    // Before the gate below reads the start.
    let ring_opts;
    // Only a ring: an open chain moved onto the nearest ring would start with its free ends
    // drawn together, and the solve declines it anyway (`not_a_ring`).
    let is_ring = crate::model::assembly::not_a_ring(
        plan.copies,
        spec.lattice.is_some() || plan.lattice.is_some(),
        plan.joins.iter().map(|j| (&j.a, &j.b)),
    )
    .is_none();
    let opts = if opts.symmetric_ring && is_ring {
        let mut o = opts.clone();
        let (mut start, mut gate) = (plan.start_nm.clone(), o.phase_gate_at.clone());
        // With no start of its own the solve starts from the placement moved onto the ring
        // (`pipeline`'s cyclic symmetry), so the gate reads it there: every copy gated alike,
        // whichever placement was drawn and whoever calls.
        let from_placement = start.is_none() && gate.is_none();
        if from_placement {
            let mut b = o.clone();
            b.junction_pivots.clear();
            gate = Some(placement_nm(&assembled, &b)?);
        }
        let gate_what = if from_placement {
            "the placement the solve starts from, where the phase gate reads it,"
        } else {
            "the phase gate's geometry"
        };
        let ring = match plan.layout.uniform_len() {
            Some(l) => onto_exact_ring(plan.copies, l, &mut start, &mut gate, gate_what),
            None => Err(Error::Inconsistent("its copies are cut from different designs".into())),
        };
        match ring {
            Ok(note) => {
                (plan.start_nm, o.phase_gate_at) = (start, gate);
                plan.notices.push(note);
                ring_opts = o;
                &ring_opts
            }
            // Copies no turn carries onto each other: built as they are, and the solve then
            // declines the ring for the same reason.
            Err(e) => {
                plan.notices.push(format!("symmetric ring: not moved onto a ring ({e})"));
                opts
            }
        }
    } else {
        opts
    };
    // The copies were cut from the pivoted tile: the build must not pivot them again (the
    // junction's steps would name copy 0's nucleotides and turn that copy a second time).
    let copies_opts;
    let build_opts = if opts.junction_pivots.is_empty() {
        opts
    } else {
        let mut o = opts.clone();
        o.junction_pivots.clear();
        copies_opts = o;
        &copies_opts
    };
    // The copies' fold starts from the plan's placement, so the phase gate reads it there.
    let mut gated_opts = build_opts.clone();
    if let (None, Some(start)) = (&gated_opts.phase_gate_at, &plan.start_nm) {
        gated_opts.phase_gate_at = Some(start.clone());
    }
    gated_opts.phase_gate_join_layout = Some(plan.layout.clone());
    let build_opts = &gated_opts;
    let mut case = build_case_from(&assembled, build_opts)?;
    if opts.repairs_layout() {
        case.linker_notices = notes;
    }
    // A loop the drawing closes within the tile must still be closed where the assembly
    // starts; anything that opened one (a pivot, an isomer turn, the placement) is listed.
    let joined: BTreeSet<&str> =
        spec.joins.iter().flat_map(|j| [j.a.site.as_str(), j.b.site.as_str()]).collect();
    let within: Vec<&KissingLoop> =
        drawn.pkf.kissing_loops.iter().filter(|k| !joined.contains(k.key.as_str())).collect();
    // Each copy of another design reads its own design's loops and drawing.
    for k in 0..plan.copies {
        let own =
            popts.copy_designs.iter().find(|(c, _)| *c == k && plan.copy_designs.contains_key(c));
        let (loops, tile): (Vec<&KissingLoop>, &CaseInputs) = match own {
            Some((_, d)) => (
                d.pkf.kissing_loops.iter().filter(|k| !joined.contains(k.key.as_str())).collect(),
                d,
            ),
            None => (within.clone(), drawn),
        };
        plan.notices.extend(opened_within_copies(
            &loops,
            &scaled(&tile.conf.com, crate::units::OXU_TO_NM),
            k,
            plan.layout.start(k),
            &case.pos_built,
            plan.start_nm.as_ref(),
        ));
    }
    // Copies placed through each other start in a minimum the relax cannot leave. The line
    // describes the start the relax uses: a supplied one, else the placement, else the built
    // copies.
    let supplied = opts.start_at.as_ref().filter(|p| p.len() == case.pos_built.len());
    let start = supplied.or(plan.start_nm.as_ref()).unwrap_or(&case.pos_built);
    let mut line = crate::model::assembly::start_overlap_line(
        start,
        &case.pairs,
        &plan.layout,
        &plan.join_halves,
    );
    if supplied.is_some() {
        line = line.replacen("start overlap:", "start overlap (the supplied start):", 1);
    }
    // Beside it, what no start can clear: hard contacts inside one copy, as the drawing has them
    // (every copy cut from one drawing carries the same), for the run's design and for each
    // copy cut from a design of its own.
    let mut tiles: Vec<(String, std::ops::Range<usize>)> = vec![(
        "drawn tile".to_string(),
        plan.layout.start(0)..plan.layout.start(0) + plan.layout.len(0),
    )];
    for (&k, name) in &plan.copy_designs {
        let r = plan.layout.start(k)..plan.layout.start(k) + plan.layout.len(k);
        tiles.push((format!("drawn tile of copy {k} ({name})"), r));
    }
    for (what, r) in tiles {
        let (n, groups) = crate::analysis::report::hard_contacts_within(
            &case.pos_built,
            &case.pairs,
            &case.segments,
            Some(r),
        );
        let l = crate::analysis::report::hard_contacts_line(&what, n, &groups);
        plan.notices.push(l.clone());
        plan.start_lines.push(l);
    }
    plan.notices.push(line.clone());
    plan.start_lines.push(line);
    // The copies were cut from this one: its frame, not the placed copies', is the one the
    // design's orientation vectors belong to.
    case.copy_frame = inputs.conf.clone();
    case.assembly = Some(plan);
    Ok(case)
}

/// The positions, nm, a build of `inputs` under `opts` starts from: the layout repaired as
/// [`build_case_from`] repairs it.
fn placement_nm(inputs: &CaseInputs, opts: &CaseOptions) -> Result<Positions> {
    if opts.repairs_layout() {
        let mut fixed = inputs.clone();
        fixed.repair_layout(opts)?;
        return Ok(fixed.conf.pos_nm());
    }
    Ok(inputs.conf.pos_nm())
}

/// `start` and `gate_at` (a plan of `n` copies of `l` nucleotides) each moved onto the nearest
/// exact ring, each fitted on its own: the report's notice, which names the gate's geometry
/// `gate_what`. Both are left as they were on an error. The placed copies the rests are read
/// from stay as placed: a placement walk is a helix far from any ring, and the nearest ring
/// would open its joins.
///
/// # Errors
/// As [`crate::solve::symmetry::CyclicSymmetry::fit`]: copies that coincide or a turn that
/// does not visit every copy.
fn onto_exact_ring(
    n: usize,
    l: usize,
    start: &mut Option<Positions>,
    gate_at: &mut Option<Positions>,
    gate_what: &str,
) -> Result<String> {
    use crate::solve::symmetry::CyclicSymmetry;
    let mut note = format!("symmetric ring: moved onto the nearest exact C{n} ring:");
    for (what, p) in [("the start", start.as_mut()), (gate_what, gate_at.as_mut())] {
        if let Some(p) = p {
            let r = CyclicSymmetry::fit(p, n, l)?;
            note.push_str(&format!(" {what} {:.3} nm rms,", r.rms_offset(p)));
            *p = r.symmetrize(p);
        }
    }
    note.pop();
    Ok(note)
}

/// `p` with every coordinate multiplied by `f`.
fn scaled(p: &Positions, f: f64) -> Positions {
    Positions::from_rows(&(0..p.len()).map(|i| p.row(i).map(|x| x * f)).collect::<Vec<_>>())
}

/// A line for each loop in `loops` (one copy's indices) that is formed in the drawing
/// `drawn_nm` but not, on copy `c` (its nucleotides from `offset`), in the assembly's rest
/// geometry `built_nm` or its start `start_nm`; formed is the widest kissing pair within
/// [`crate::solve::coaxstack::UNFORMED_CLASP_NM`].
fn opened_within_copies(
    loops: &[&KissingLoop],
    drawn_nm: &Positions,
    c: usize,
    offset: usize,
    built_nm: &Positions,
    start_nm: Option<&Positions>,
) -> Vec<String> {
    use crate::solve::coaxstack::{clasp_gap_nm, UNFORMED_CLASP_NM};
    let shifted = |k: &KissingLoop, off: usize| KissingLoop {
        pairs: k.pairs.iter().map(|&(i, j)| (i + off, j + off)).collect(),
        fwd_range: (k.fwd_range.0 + off, k.fwd_range.1 + off),
        rev_range: (k.rev_range.0 + off, k.rev_range.1 + off),
        ..k.clone()
    };
    let mut out = Vec::new();
    for k in loops {
        let Some(g0) = clasp_gap_nm(drawn_nm, k).filter(|&g| g <= UNFORMED_CLASP_NM) else {
            continue;
        };
        let kc = shifted(k, offset);
        let gb = clasp_gap_nm(built_nm, &kc).unwrap_or(f64::NAN);
        let gs = start_nm.and_then(|p| clasp_gap_nm(p, &kc));
        if gb > UNFORMED_CLASP_NM || gs.is_some_and(|g| g > UNFORMED_CLASP_NM) {
            let at_start = gs.map_or_else(String::new, |g| format!(", {g:.2} nm at the start"));
            out.push(format!(
                "loop {}#{c} closes within the tile in the drawing (widest kissing pair \
                 {g0:.2} nm) but the assembly opens it: {gb:.2} nm in the rest \
                 geometry{at_start}",
                k.key
            ));
        }
    }
    out
}

/// Re-rest edges the model already carries on the distances a motif cage declares. A key
/// with no edge is skipped; every key written is recorded on `cage.motif_rested`, which
/// later passes read to leave a motif's own steps alone.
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

/// Find every library aptamer the design carries and lay its cage on the model
/// (`aptamer_motif`): the caged motifs, the instances skipped for sharing nucleotides with a
/// kissing-loop cage, and why none was searched for. Nothing here fails the build.
fn lock_aptamers(
    seq: Option<&str>,
    strands: &Strands,
    model: &mut ElasticModel,
    pairs: &[(usize, usize)],
    cage: &mut CageCoverage,
    pos: &Positions,
    motif_sites: &mut BTreeSet<usize>,
) -> (Vec<crate::model::motif_lock::LockedMotif>, Vec<(String, usize)>, Vec<String>) {
    use crate::model::aptamer_motif as am;
    let Some(seq) = seq else {
        return (Vec::new(), Vec::new(), vec!["the design has no sequence to search".into()]);
    };
    let seq: String = seq.chars().filter(|&c| c != '&').map(|c| c.to_ascii_uppercase()).collect();
    if seq.len() != pos.len() {
        return (
            Vec::new(),
            Vec::new(),
            vec![format!(
                "the sequence holds {} letters for {} nucleotides; not searched",
                seq.len(),
                pos.len()
            )],
        );
    }
    let have = klmod::normalised_edge_set(model);
    let p = am::plan(
        &seq,
        pairs,
        strands,
        &have,
        &cage.governed,
        pos,
        crate::units::K_KL_PHYSICAL,
        crate::units::K_STACK,
    );
    rest_existing_edges(model, cage, p.plan.rested.iter().map(|(&k, &r)| (k, r)));
    motif_sites.extend(p.plan.governed.iter().copied());
    cage.governed.extend(p.plan.governed.iter().copied());
    // Unstaged, as a declared motif's cage is (`lock_declared_motifs`).
    klmod::append_edges(model, &p.plan.edges);
    (p.plan.report.locked, p.skipped_overlap, Vec::new())
}

/// Read the design export and lay each selected motif's cage on the model. Nothing here
/// fails the build: every absence and rejection is a notice. Existing edges are re-rested,
/// and caged nucleotides go into `motif_sites` so the `aform` retarget never reaches them.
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
    // NOT in `cage.cage_edges`, so the stiffness ramp does not stage these: a softened cage
    // cannot hold the motif against the A-form retargets on its boundary.
    klmod::append_edges(model, &plan.edges);
    rep
}

// ─── correct_crossover_rest ─────────────────────────────────────────────────

/// One retargeted crossover step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrossoverRestRecord {
    pub i: usize,
    pub j: usize,
    /// Rest length before, nm.
    pub before_nm: f64,
    /// Rest length after, nm — [`CrossoverRestTarget::rest_nm`].
    pub after_nm: f64,
}

/// Retarget backbone steps at strand crossovers to a physical rest length.
///
/// Only index-consecutive steps resting longer than [`CrossoverRestTarget::gate_nm`] with both
/// ends paired; under [`CrossoverRestTarget::Deposit`] the partners must also be non-consecutive
/// (helix-jumping). `protect` steps (motif-rested) are skipped. An `EdgeClass::Crossov` step
/// already rests below either gate, so this reaches only unlabelled crossovers.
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
