//! Port of `rnatwine/model/build.py`: the `RelaxationCase` container,
//! `build_elastic`, `build_case` and `correct_crossover_rest`, plus the
//! `termination()` contract from `rnatwine/analysis/report.py`.
//!
//! Phase 0 landed the container; Phase 2 adds the builders, which needed the KL
//! template machinery and `solve::rigid::helix_segments` to exist first.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::error::{Error, Result};
use crate::geom::Positions;
use crate::io::elastic_build::{self as eb, EdgeClass, EdgeSet};
use crate::io::pyfurnace_pk::{self as pk, KissingLoop};
use crate::model::kissing_loop as klmod;
use crate::solve::ElasticModel;
use crate::units::OXU_TO_NM;

/// One entry of a KL template: two `(strand, offset)` sites and a rest length in
/// nm.
///
/// Python: `model/kissing_loop.py::TemplateEntry`, a
/// `Tuple[Tuple[str, int], Tuple[str, int], float]` with strand in `{'i', 'j'}`
/// and offset counted from the start of the KL, so the template is index-free and
/// maps onto any design.
///
/// A 6-bp KL yields **16** entries: 6 rungs, then the two diagonal sets (5 + 5).
/// The two diagonal sets DIFFER, and that asymmetry is what encodes handedness —
/// a base pair as a single distance edge has exactly zero torsional and bending
/// rigidity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TemplateEntry {
    /// First site: `(strand, offset)`.
    pub a: (Strand, usize),
    /// Second site.
    pub b: (Strand, usize),
    /// Rest length, nm.
    pub rest_nm: f64,
}

/// Which side of a kissing loop a template site sits on. Python uses the string
/// literals `'i'` and `'j'`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    /// Python `'i'` — the forward half.
    I,
    /// Python `'j'` — the reverse half.
    J,
}

/// Where a case's KL template came from.
///
/// Python stores this as the free-form string `template_source`. The preference
/// order in `build_case` is: an explicit `template_from` key, then the first
/// CLOSED KL (`dE == 1.0`) in this design, then a reference sibling design.
/// Python raises if none is available — a template cannot be built from an OPEN
/// KL, because its register is undefined.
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
    /// An export's `Pseudoknots info` block does not necessarily list every
    /// kissing loop, and `dE` does not necessarily mark the formed ones.
    DotBracket {
        /// Bracket helices that measured closed.
        n_closed: usize,
        /// Bracket helices found in total.
        n_total: usize,
    },
    /// Built from the deposited-structure constants, with no design geometry.
    ///
    /// Python's string: `"deposited structures (kl_template_deposited)"`.
    Deposited,
    /// Deposited cross-half plus deposited intra-half.
    ///
    /// Python: `"deposited structures + intra-half (kl_template_intra)"`.
    DepositedIntra,
    /// Coarse cross-half plus deposited intra-half.
    ///
    /// Python: `"coarse cross-half + deposited intra-half"`.
    ///
    /// `baked_base` records whether the coarse cross-half came from the BAKED 3HT
    /// motif rather than from a lift off a real loop. Without it this variant
    /// reported the same provenance in both cases, so a design silently using the
    /// built-in default read identically to one templated off measured geometry —
    /// exactly the inference the phase set out to replace with a report.
    CoarseIntra {
        /// The cross-half base was the baked 3HT motif, not a lift.
        baked_base: bool,
    },
    /// The BAKED 3HT motif — the terminal fallback, and never an error.
    ///
    /// Reached when nothing better is available: no explicit template family, no
    /// reference design, no closed loop in this design, and no closed helix in its
    /// dot-bracket. Before Phase 9 that combination RAISED
    /// ("no formed KL available for a template"), which is what made a reference
    /// design feel mandatory. See [`klmod::kl_template_3ht`].
    ///
    /// **This has no Python counterpart.** Python has no baked default and raises
    /// instead, so a case reaching this variant is a deliberate port divergence
    /// rather than a parity target. It cannot silently displace a Python-comparable
    /// number: every path Python can also build resolves above it.
    Baked3ht,
}

impl TemplateSource {
    /// The exact Python `template_source` string, which the golden references
    /// record verbatim.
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
        }
    }

    /// Whether this source is the built-in fallback rather than measured geometry
    /// from the design at hand or a reference.
    ///
    /// The CLI, the run file and the GUI all report provenance, and this is what
    /// lets them mark the fallback without matching on the variant in three places.
    #[must_use]
    pub fn is_baked_default(&self) -> bool {
        // `CoarseIntra { baked_base: true }` counts: its cross-half rests ARE the
        // baked motif, so a caller asking "is this the built-in default?" must be
        // told yes. Answering no because the variant has another name would make
        // the reported provenance depend on which flag was set rather than on
        // where the numbers came from.
        matches!(
            self,
            Self::Baked3ht | Self::CoarseIntra { baked_base: true }
        )
    }
}

/// Everything needed to relax one design and check the outcome.
///
/// Python: `model/build.py::RelaxationCase`.
#[derive(Debug, Clone)]
pub struct RelaxationCase {
    /// The elastic network.
    pub model: ElasticModel,
    /// The as-built coordinates, nm. Python: `pos_built`.
    pub pos_built: Positions,
    /// The edge list.
    pub edges: Vec<(usize, usize)>,
    /// Per-edge class, parallel to `edges`.
    pub edge_class: Vec<EdgeClass>,
    /// Every annotated base pair.
    pub pairs: Vec<(usize, usize)>,
    /// Every declared kissing loop.
    pub kissing_loops: Vec<KissingLoop>,
    /// The subset judged open, and therefore needing a closing restraint.
    ///
    /// Note this is decided by geometry, not by `dE` alone: see
    /// [`KissingLoop::is_open`] for the export that annotates 5 closed loops as
    /// `dE == 0.0`.
    pub open_loops: Vec<KissingLoop>,
    /// The KL template, 16 entries per 6-bp loop.
    pub template: Vec<TemplateEntry>,
    /// Where the template came from.
    pub template_source: Option<TemplateSource>,

    /// A formed KL taken from a sibling reference design, when this design has
    /// none of its own (an `ss_assembly` export). `None` when the template came
    /// from this design, in which case terms can self-source. Paired with
    /// `reference_pos`, the coordinates that KL was measured in.
    pub reference_kl: Option<KissingLoop>,
    /// The coordinates `reference_kl` was measured in, nm.
    pub reference_pos: Option<Positions>,

    /// Helix segments, as lists of base pairs.
    ///
    /// These must **not** include the base pairs of an OPEN kissing loop.
    /// Otherwise both KL halves fuse into one rigid body, freezing their
    /// separation permanently — and the solver's `converged`/`abnormal` status
    /// does **not** detect that frozen degree of freedom.
    ///
    /// Python builds these with `helix_segments(..., min_bp=SEGMENT_MIN_BP)` at
    /// `SEGMENT_MIN_BP = 1`, so paired runs of 1-2 bp become bendable-model bodies
    /// rather than free points, preserving coaxial continuity with the helix they
    /// abut. Required for correct base stacking in the exported PDB.
    pub segments: Vec<Vec<(usize, usize)>>,

    /// Open loops deliberately left WITHOUT a closing restraint (via
    /// `skip_kl_keys` / `min_kl_bp`), key -> `n_bp`.
    ///
    /// They must be excluded from any success test: they are open **by intent**,
    /// not by failure.
    pub unrestrained_loops: BTreeMap<String, usize>,

    /// Open loops given RUNGS ONLY by the phase gate, key -> number of diagonals
    /// dropped.
    ///
    /// Their halves can rotate into register; the diagonals — and with them phase
    /// locking — engage once the rungs are satisfied.
    pub phase_free_loops: BTreeMap<String, usize>,
}

impl RelaxationCase {
    /// `N`, the nucleotide count. Python: the `n_nt` property.
    #[must_use]
    pub fn n_nt(&self) -> usize {
        self.pos_built.len()
    }

    /// Kissing loops that carry a closing restraint: the open ones minus those
    /// deliberately left unrestrained.
    ///
    /// This is the denominator of the "KLs formed / total" metric. Reporting
    /// against every declared loop would penalise a design for sites that bind a
    /// tile absent from the simulation.
    #[must_use]
    pub fn restrained_open_loops(&self) -> Vec<&KissingLoop> {
        self.open_loops
            .iter()
            .filter(|k| !self.unrestrained_loops.contains_key(&k.key))
            .collect()
    }
}

/// How a solve ended.
///
/// Python: `analysis/report.py::termination`, which returns the strings
/// `'converged' | 'iteration_cap' | 'abnormal'`. Three distinct outcomes, and
/// only the first is a gradient-converged minimum. **"Capped" is not
/// "converged"**, and an abnormal exit is suspect whatever its energy says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Termination {
    /// L-BFGS-B reported normal convergence.
    Converged,
    /// Stopped at the iteration limit. Not automatically a failure — two
    /// development designs plateaued here and 600000 further iterations moved
    /// their energy by under 0.01 — but not a minimum either.
    IterationCap,
    /// The line search failed, or the run terminated for some other reason.
    ///
    /// This is the case an earlier version of the Python function missed: a run
    /// that ends `ABNORMAL:` after 0 iterations contains no ITERATION LIMIT text,
    /// so a cap-only test classified it as converged.
    ///
    /// **Check the gradient before acting on this.** L-BFGS-B reports an abnormal
    /// line search when it is started AT a stationary point and cannot step, which
    /// is a success wearing the wrong label — common in a staged solve, where on
    /// a small design the rigid/ramp stages have nothing to do and the final stage
    /// runs 0-1 iterations. Measured on `origami_plus2` (198 nt): `abnormal` with
    /// `|g|_inf = 2.2e-08` and bit-identical energy, clash count and KL gap across
    /// four seeds, while the bending stage that did the real work converged in
    /// 7227 iterations. `abnormal` + small gradient = converged; `abnormal` +
    /// large gradient = genuinely suspect. [`Termination::classify`] applies that
    /// reclassification.
    Abnormal,
}

/// Gradient below which an `abnormal` L-BFGS-B exit is reclassified as converged.
///
/// Python: `analysis/report.py::STATIONARY_GRAD_TOL`. Derived from 34 recorded
/// solves: CONVERGED spans `|g|` 1.84 to 6.6e+04 while ABNORMAL bottoms at
/// 3.0e-04. An earlier attempt used 1e-5, which was below the fixture's own
/// gradient and so failed to fix the case it was written for.
pub const STATIONARY_GRAD_TOL: f64 = 1.0e-4;

impl Termination {
    /// Classify a solver outcome, reproducing the Python decision order:
    /// iteration cap first, then the abnormal test with its stationary-point
    /// reclassification, then converged.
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

    /// The exact Python string.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Converged => "converged",
            Self::IterationCap => "iteration_cap",
            Self::Abnormal => "abnormal",
        }
    }
}

// ─── constants ──────────────────────────────────────────────────────────────

pub use crate::units::{EI_SSRNA, EI_STRAND, K_BACKBONE, K_STACK};

/// Bend-sensitive stack diagonal stiffness, pN/nm — the DEFAULT softening.
///
/// Python: `model.build.K_DIAGONAL_BEND_SOFT`, `K_DIAGONAL_BEND` halved. The
/// unsoftened 919.0 is [`crate::units::K_DIAGONAL_BEND_UNSOFTENED`]. Note the
/// adopted config ALSO sets `k_diagonal_bend = 459.5`, so the rescale in
/// `build_solve_model` matches the value the builder already emitted — which is
/// exactly why that rescale's selector has to match both values.
pub const K_DIAGONAL_BEND_SOFT: f64 = 459.5;

/// Segment floor for the SOLVER's segmentation, bp.
///
/// Python: `SEGMENT_MIN_BP = 1`, so a paired run of 1-2 bp becomes a bendable
/// body rather than a free point, preserving coaxial continuity with the helix it
/// abuts.
pub const SEGMENT_MIN_BP: usize = 1;

/// Segment floor used by the SEAM BRACE finder, bp — deliberately **not**
/// [`SEGMENT_MIN_BP`].
///
/// `stacking::seam_braces` skips any pair already inside a segment, because its
/// job is to brace pairs that stack geometrically but are not part of a
/// registered helix. At a floor of 1 every paired nucleotide is in a segment, so
/// every seam candidate is skipped and the braces vanish (measured: 96 -> 0 on
/// two rectangle designs, 60 -> 0 on the triangle). The two floors answer
/// different questions and must stay separate.
pub const SEAM_SEGMENT_MIN_BP: usize = 3;

/// Longest backbone step left alone by [`correct_crossover_rest`], nm.
///
/// Python: `CROSSOVER_REST_MAX_NM`. Recalibrated against the 3HT control; the
/// ceiling sits above its 11.15 A maximum step so nothing in range is retargeted.
pub const CROSSOVER_REST_MAX_NM: f64 = 1.15;

/// Rest length assigned to an over-long crossover step, nm.
///
/// Python: `CROSSOVER_REST_NM`. **Not** the ordinary backbone length: in the
/// deposited 6HB the O3'-P bond is 1.61 A across the whole C1'-C1' range, so a
/// long crossover is a rotation of the sugar rather than a stretched chain, and
/// retargeting to the intra-helix 0.509 nm stored ~10700 kT on 20 edges at built
/// geometry. 1.111 nm is the 3HT control's own crossover step.
pub const CROSSOVER_REST_NM: f64 = 1.111;

// ─── build_elastic ──────────────────────────────────────────────────────────

/// What [`build_elastic`] returns: Python's
/// `(model, positions_nm, edges, edge_class, pairs)` tuple.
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
}

/// Stiffness and rigidity inputs to [`build_elastic`], named rather than
/// positional because Python passes them all by keyword and half of them are
/// interchangeable `f64`s.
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
    /// `k_diagonal`", which reproduces the historical single-stiffness behaviour.
    pub k_diagonal_bend: Option<f64>,
    /// Bending rigidity for triples whose CENTRE nucleotide is unpaired,
    /// pN*nm^2. `None` applies `ei_strand` everywhere — a category error for a
    /// designed single-stranded hinge, which is why the adopted path sets it.
    pub ei_ssrna: Option<f64>,
    /// Crossover rest length, nm. `None` infers it with
    /// [`eb::infer_crossover_rest`].
    pub crossover_rest_nm: Option<f64>,
    /// Emit the two cross-diagonals per base-pair step.
    pub with_diagonals: bool,
}

impl Default for ElasticParams {
    /// `build_case`'s defaults: the calibrated backbone and strand values,
    /// `k_bp = k_diagonal = K_STACK`, the softened bend diagonal, and the ssRNA
    /// bending rigidity applied at unpaired centres.
    fn default() -> Self {
        Self {
            k_backbone: K_BACKBONE,
            ei_strand: EI_STRAND,
            k_bp: K_STACK,
            k_diagonal: K_STACK,
            k_diagonal_bend: Some(K_DIAGONAL_BEND_SOFT),
            ei_ssrna: Some(EI_SSRNA),
            crossover_rest_nm: None,
            with_diagonals: true,
        }
    }
}

/// Build an `ElasticModel` from a PyfuRNAce export.
///
/// Python: `io/elastic_build.py::build_elastic`. Phase 0 deliberately left this
/// unported because it needs the case machinery; it lands here with
/// [`build_case`].
///
/// Rest state: base pairs, diagonals, intra-helical bonds and all bending angles
/// are taken from the built configuration, so a design whose crossovers are the
/// correct length starts at zero energy. Crossovers get `crossover_rest_nm`, so
/// an over-stretched crossover is the **only** strain in the model and relaxation
/// redistributes exactly that defect.
///
/// `skip_pairs` — annotated base pairs that must NOT become `rung`/`diagonal`
/// stack edges. Pass the pairs of every OPEN kissing loop: their as-built distance
/// is the splayed one, and a stack edge resting there at `K_STACK` holds the loop
/// open against its own KL spring.
///
/// # Errors
///
/// Propagates a read or parse failure from the `.dat` or `_forces.txt` file, and
/// [`Error::Inconsistent`] from [`ElasticModel::new`] on an out-of-range index.
pub fn build_elastic(
    dat_path: impl AsRef<std::path::Path>,
    forces_path: impl AsRef<std::path::Path>,
    params: &ElasticParams,
    skip_pairs: Option<&[(usize, usize)]>,
) -> Result<BuiltElastic> {
    let conf = eb::read_configuration(dat_path)?;
    let pairs = eb::read_mutual_traps(forces_path)?;
    let pos = conf.pos_nm();
    let es: EdgeSet = eb::classify_edges(
        &conf.com,
        &pairs,
        params.with_diagonals,
        crate::units::CROSSOVER_THRESHOLD_OXU,
        skip_pairs,
    );

    let lengths = eb::edge_lengths(&pos, &es.edges);
    let mut rest = lengths.clone();
    let cx_rest = params.crossover_rest_nm.unwrap_or_else(|| {
        let cx: Vec<f64> = (0..es.len())
            .filter(|&k| es.class[k] == EdgeClass::Crossov)
            .map(|k| lengths[k])
            .collect();
        eb::infer_crossover_rest(&cx, eb::INFER_CROSSOVER_TOL_NM)
    });
    for k in 0..es.len() {
        if es.class[k] == EdgeClass::Crossov {
            rest[k] = cx_rest;
        }
    }

    // Python's `np.select`, whose `default=k_bp` catches nothing here because the
    // five listed classes are exhaustive — the match below is total for the same
    // reason.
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

    let triples = ElasticModel::chain_triples(&[(0..pos.len()).collect()]);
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
    })
}

// ─── build_case ─────────────────────────────────────────────────────────────

/// Which family of KL template to build. Python: `kl_template_source`, a string.
///
/// `Coarse` is `None` in Python and is the **default**, deliberately: the approved
/// 5/5 fold used it, and `scripts/series_revised.py` moved its own default back to
/// it after recording that `deposited` "could not reproduce the structures that
/// were approved" (1/5 there). This is a choice the user makes visibly, never a
/// silent default change.
///
/// # The deposited family needs no design at all — and that is the point
///
/// [`Self::Deposited`] and [`Self::DepositedIntra`] build their distances from
/// three baked constants ([`klmod::KL_DEPOSITED_RUNG_NM`] and the two diagonals),
/// index-free, so they apply to any design **without a formed loop anywhere in
/// it** and therefore without a sibling reference. The designs that most need a
/// template are exactly the ones with no closed loop, so this is the route that
/// removes the reference requirement.
///
/// # Chirality is a SEPARATE concern and is not solved by this
///
/// A deposited template carries distances but no handedness. Python's
/// `ChiralityTerm::for_case` still needs a FORMED loop and raises without one —
/// which is why `build_case` hoists a handedness source above the whole chain for
/// every deposited-family variant (this design's own closed loop, else the
/// reference design's). Two Python bugs are recorded at that hoist: the first
/// version set the template and left the handedness source unset, and the second
/// attached the fix to only the LAST of the three branches. Both are reproduced as
/// tests here.
///
/// In this port `ChiralityTerm` is not attached to `case.model` at all
/// (`pipeline.rs`: it attaches only to the bendable model Python's
/// `build_solve_model` returns, which the adopted path does not relax), so a
/// deposited-family build with no reference SUCCEEDS here where Python raises from
/// its last statement. Measured: forcing that raise in Python leaves `case.model`
/// byte-identical, so the two agree on every number the adopted path uses. The
/// divergence is in what Python refuses, not in what either computes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TemplateChoice {
    /// Lift the template off a formed loop in this design's own layout, or a
    /// sibling's. Python: `None`. **The default and the approved setting.**
    #[default]
    Coarse,
    /// Build it from the deposited-structure constants. Python: `"deposited"`.
    ///
    /// The coarse lift is UNDERWOUND: Python measures 19.1 deg/bp along the
    /// interface at built against 28-30 in the deposits, and the tell is that the
    /// twist-profile deviation is a monotonic RAMP rather than a constant offset —
    /// a rigid phase error would give a constant. Twist rides on the two diagonal
    /// families' asymmetry, and coarse can only ask for 0.164 nm of it against the
    /// deposits' 0.579, so the coarse template cannot request the right twist
    /// however hard it is pulled.
    Deposited,
    /// Deposited cross-half PLUS deposited intra-half rests. Python:
    /// `"deposited+intra"`.
    DepositedIntra,
    /// Coarse cross-half PLUS deposited intra-half rests. Python:
    /// `"coarse+intra"`.
    ///
    /// Separates the two effects: a change is attributable to a half's own length
    /// rather than to retargeted rungs. Needs a formed loop here or in the
    /// reference design, since its cross-half base is a coarse lift — so unlike
    /// the two `Deposited*` variants this one does NOT remove the reference
    /// requirement.
    CoarseIntra,
}

impl TemplateChoice {
    /// Parse the CLI/config spelling. Accepts Python's exact strings.
    ///
    /// # Errors
    ///
    /// [`Error::Inconsistent`] for an unrecognised name, listing the four.
    pub fn parse(s: &str) -> Result<Self> {
        match s.trim() {
            "coarse" | "none" | "None" => Ok(Self::Coarse),
            "deposited" => Ok(Self::Deposited),
            "deposited+intra" => Ok(Self::DepositedIntra),
            "coarse+intra" => Ok(Self::CoarseIntra),
            other => Err(Error::Inconsistent(format!(
                "unknown kl_template_source {other:?}; expected one of coarse, deposited, \
                 deposited+intra, coarse+intra"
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
        }
    }

    /// Whether this variant can build with NO formed loop and NO reference design.
    ///
    /// True for the two `Deposited*` variants, whose distances are index-free.
    /// False for `Coarse` (it lifts off a loop) and for `CoarseIntra` (its
    /// cross-half base is a coarse lift).
    #[must_use]
    pub fn is_self_contained(self) -> bool {
        matches!(self, Self::Deposited | Self::DepositedIntra)
    }

    /// Every variant, for a CLI listing and for the branch-coverage test.
    pub const ALL: [Self; 4] = [
        Self::Coarse,
        Self::Deposited,
        Self::DepositedIntra,
        Self::CoarseIntra,
    ];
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
    /// Default [`TemplateChoice::Coarse`], which is the approved setting. The
    /// deposited variants need no reference design; see [`TemplateChoice`].
    pub kl_template_source: TemplateChoice,
    /// An undeformed sibling design's `.dat`, used when this design has no formed
    /// loop of its own.
    pub reference_dat: Option<std::path::PathBuf>,
    /// The sibling's `.txt`.
    pub reference_txt: Option<std::path::PathBuf>,
    /// The elastic-network parameters.
    pub elastic: ElasticParams,
}

impl CaseOptions {
    /// The Python signature defaults: `phase_gate=True`,
    /// `phase_lock_tol_nm=PHASE_LOCK_TOL_NM`, everything else empty.
    #[must_use]
    pub fn new() -> Self {
        Self {
            phase_gate: true,
            phase_lock_tol_nm: klmod::PHASE_LOCK_TOL_NM,
            elastic: ElasticParams::default(),
            ..Self::default()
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

/// Build a model whose only defect is the open kissing loops.
///
/// Python: `model/build.py::build_case`.
///
/// # The model is built TWICE, on purpose
///
/// Whether a KL is open is decided by GEOMETRY, which needs coordinates — but the
/// open KLs must be known BEFORE the model is built, so their base pairs can be
/// kept out of the stack edge list. The first pass is a throwaway used only to
/// read `pos`; the second is the model that is returned. This one fix took a
/// nanopore case from best energy 645.63 to 0.0136.
///
/// # Openness comes from the maximum rung gap, never from `dE`
///
/// The nanopore export marks 7 of 21 KLs `dE = 0.0` — a third value meaning
/// neither closed (1.0) nor open (0.5). Five of those seven already sit at
/// 10.24 A while two are open and partially zipped. Trusting `dE` there reports
/// every KL closed and builds no constraints at all. And openness must be judged
/// on the WORST rung, not the mean: the nanopore's two open loops read mean gaps
/// of 15.80 / 16.06 A against maxima of 24.18 / 24.63, so a mean-based test calls
/// both closed and lets the KL cage brace them at their splayed as-built lengths.
///
/// # The template chain
///
/// In order of preference: an explicit `kl_template_source` family, then
/// `template_from`, then the first CLOSED KL in this design, then a KL from
/// `reference_dat` + `reference_txt`, then a closed 6-bp helix read off the
/// dot-bracket string, and finally the **baked 3HT motif**. A template cannot be
/// built from an open KL, because its register is undefined.
///
/// # The reference design is an OVERRIDE, not a requirement (Phase 9)
///
/// The chain's last step is [`klmod::kl_template_3ht`] and it cannot fail, so no
/// design errors for want of a template and `reference_dat` is optional
/// everywhere. The ordering is measured, not stylistic: a design's OWN closed loop
/// stays above the baked motif because five registry designs have one whose motif
/// differs from 3HT's by up to 3.4e-03 nm, and letting the baked value displace
/// them would silently change numbers that have goldens. Read the resolved
/// provenance off `RelaxationCase::template_source` — it is reported rather than
/// inferred.
///
/// # Errors
///
/// [`Error::Inconsistent`] when the pseudoknot file half-declares an entry, or when
/// `template_from` names a key that is absent or open. Also propagates read and
/// parse failures. **No longer errors for a missing template source** — that case
/// is the baked motif.
#[allow(clippy::too_many_lines)]
pub fn build_case(
    dat_path: impl AsRef<std::path::Path>,
    forces_path: impl AsRef<std::path::Path>,
    txt_path: impl AsRef<std::path::Path>,
    opts: &CaseOptions,
) -> Result<RelaxationCase> {
    let dat_path = dat_path.as_ref();
    let forces_path = forces_path.as_ref();
    let txt_path = txt_path.as_ref();

    // Resolved at CALL time, not at definition time — Python's `k_kl=None`
    // default exists so `klmod.K_KL_PHYSICAL = x` before a call takes effect.
    let k_kl = opts.k_kl.unwrap_or(crate::units::K_KL_PHYSICAL);

    // Pass one: coordinates only.
    let first = build_elastic(dat_path, forces_path, &opts.elastic, None)?;
    let pos = first.pos;

    let pkf = pk::read_pseudoknots(txt_path)?;
    let kls = pkf.kissing_loops.clone();
    if !pkf.incomplete.is_empty() {
        // `merge_incomplete` is unported: no fixture in the parity set has a
        // half-declared entry (all six report 0), and Python's own merge is a
        // key-arithmetic proposal with a reachability check. Refusing loudly beats
        // a silent partial build.
        let keys: Vec<&str> = pkf.incomplete.iter().map(|(k, _)| k.as_str()).collect();
        return Err(Error::Inconsistent(format!(
            "{} pseudoknot entries declare only one half ({}); pairing them by key \
             arithmetic is not ported — no adopted-path fixture exercises it",
            pkf.incomplete.len(),
            keys.join(", ")
        )));
    }

    let open_loops: Vec<KissingLoop> = kls
        .iter()
        .filter(|k| k.open_by_geometry_default(&pos))
        .cloned()
        .collect();
    let closed: Vec<&KissingLoop> = kls
        .iter()
        .filter(|k| !k.open_by_geometry_default(&pos))
        .collect();

    let mut unrestrained: BTreeMap<String, usize> = BTreeMap::new();
    // Declared here, NOT inside the open-loop branch: a design whose every loop is
    // already closed never enters that branch, and the case reads this
    // unconditionally.
    let mut phase_free: BTreeMap<String, usize> = BTreeMap::new();

    // Pass two, now that the open KLs are known.
    let open_pairs: Vec<(usize, usize)> = open_loops
        .iter()
        .flat_map(|k| k.pairs.iter().copied())
        .collect();
    let built = build_elastic(dat_path, forces_path, &opts.elastic, Some(&open_pairs))?;
    let mut model = built.model;
    let pos = built.pos;
    let edges = built.edges;
    let cls = built.edge_class;
    let pairs = built.pairs;

    let mut reference_kl: Option<KissingLoop> = None;
    let mut reference_pos: Option<Positions> = None;

    /// A closed loop and the coordinates it was measured in, from the reference
    /// design. Factored out because the deposited-family handedness hoist and the
    /// `coarse+intra` base BOTH need it, and Python's two copies of this lookup
    /// are exactly the shape that lets one drift from the other.
    ///
    /// Python: `pool = ref_closed or ref_kls` — falls back to EVERY reference
    /// loop when none measures closed.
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
        let pool: Vec<&KissingLoop> = if ref_closed.is_empty() {
            ref_pkf.kissing_loops.iter().collect()
        } else {
            ref_closed
        };
        Ok(pool.first().map(|k| (ref_pos, (*k).clone())))
    }

    // ── HANDEDNESS, HOISTED ABOVE THE CHAIN ──
    //
    // A deposited template is index-free and carries NO handedness, while the
    // coarse branches happen to supply both from the same loop. Python records two
    // bugs here and both are guarded by tests in this crate: the first version set
    // the template and left the handedness source unset (so `ChiralityTerm` raised
    // "no formed KL to take a chirality reference from"), and the second attached
    // the fix to the LAST of the three deposited-family branches only, so
    // `deposited` and `deposited+intra` still raised while `coarse+intra` worked.
    //
    // Hoisted, so it cannot be attached to one branch. `CoarseIntra` is in the
    // family because Python's `_dep_family` tuple includes it.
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

    // THE TEMPLATE CHAIN.
    //
    // EACH DEPOSITED-FAMILY VARIANT GETS ITS OWN TEST, ahead of `template_from`
    // and the coarse lift, exactly as Python orders them. Python's own defect here
    // was using the family membership test as the HEAD of this chain, which made
    // the three variant arms attach to the handedness block instead and left them
    // unreachable — `deposited+intra` silently got the plain deposited template
    // and all four sources produced byte-identical models. The tell was 230 KL
    // edges and identical built energy for every setting, so
    // `tests/phase8_parity.rs` asserts the four variants DIFFER on a design where
    // the template is actually used.
    let (template, source) = if opts.kl_template_source == TemplateChoice::Deposited {
        (klmod::kl_template_deposited(6), TemplateSource::Deposited)
    } else if opts.kl_template_source == TemplateChoice::DepositedIntra {
        (
            klmod::kl_template_intra(6, None),
            TemplateSource::DepositedIntra,
        )
    } else if opts.kl_template_source == TemplateChoice::CoarseIntra {
        // BORROW LIKE THE COARSE PATH DOES. 6HBC_prog has no formed KL of its own —
        // all five are open — so requiring one here refused a design the plain
        // coarse path handles by taking its template from the reference design.
        let base = if let Some(c) = closed.first() {
            Some(klmod::kl_template(&pos, &c.pairs))
        } else if let (Some(rd), Some(rt)) = (&opts.reference_dat, &opts.reference_txt) {
            reference_closed(rd, rt)?.map(|(rp, rk)| klmod::kl_template(&rp, &rk.pairs))
        } else {
            None
        };
        // Phase 9: and when neither exists, the BAKED 3HT motif is the base rather
        // than an error. `coarse+intra` used to refuse here — its cross-half base is
        // a coarse lift, so with no loop anywhere there was nothing to lift. The
        // baked motif IS a coarse lift (from 3HT), so it is exactly the right base,
        // and this variant now needs no reference either.
        //
        // Which base was used is RECORDED on the source, not left to be inferred.
        let baked_base = base.is_none();
        let base = base.unwrap_or_else(|| klmod::kl_template_3ht(6));
        (
            klmod::kl_template_intra(6, Some(&base)),
            TemplateSource::CoarseIntra { baked_base },
        )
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
        (
            klmod::kl_template(&pos, &m.pairs),
            TemplateSource::ThisDesign { key: key.clone() },
        )
    } else if let Some(c) = closed.first() {
        (
            klmod::kl_template(&pos, &c.pairs),
            TemplateSource::ThisDesign { key: c.key.clone() },
        )
    } else if let (Some(rdat), Some(rtxt)) = (&opts.reference_dat, &opts.reference_txt) {
        // Same lookup the deposited-family handedness hoist uses — one function,
        // not two copies that could disagree about which reference loop is picked.
        let (ref_pos, first_ref) = reference_closed(rdat, rtxt)?.ok_or_else(|| {
            Error::Inconsistent("reference design declares no kissing loops".into())
        })?;
        let t = klmod::kl_template(&ref_pos, &first_ref.pairs);
        // Keep the reference LOOP, not just the distances: a design exported with
        // `ss_assembly` has no formed KL anywhere, so a term needing one for a
        // register or handedness reference cannot self-source either.
        let key = first_ref.key.clone();
        reference_kl = Some(first_ref);
        reference_pos = Some(ref_pos);
        (t, TemplateSource::Reference { key })
    } else {
        // Last resort: the dot-bracket string. The `Pseudoknots info` block does
        // not necessarily list every loop, and `dE` does not necessarily mark the
        // formed ones — the triangle declares 31 entries at dE 0.75/0.0 yet its
        // structure string carries 24 clean 6-bp pseudoknot helices, which ARE the
        // closed loops. Keep only helices that measure closed here, so a
        // designed-but-open interaction cannot be mistaken for a template.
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
                let worst = d
                    .iter()
                    .map(|x| (x - crate::units::KL_TARGET_NM).abs())
                    .fold(0.0f64, f64::max);
                cand.push((worst, h.pairs.clone()));
            }
        }
        if cand.is_empty() {
            // THE TERMINAL FALLBACK, added in Phase 9. This branch used to raise
            // "no formed KL available for a template", which is what made a
            // reference design feel compulsory: 5HTA, 5HTB_3X and 6HBC_prog have no
            // closed loop of their own and no closed bracket helix either, so every
            // run of them needed `--reference 3HT` or a template-family flag.
            //
            // The baked 3HT motif ends that. It is LAST deliberately — an explicit
            // family, an explicit reference, this design's own closed loop and its
            // dot-bracket all rank above, because five registry designs have their
            // own closed loop whose motif differs from 3HT's by up to 3.4e-03 nm and
            // displacing those would silently re-baseline their goldens.
            //
            // Never an error, so no design fails for want of a template.
            (klmod::kl_template_3ht(6), TemplateSource::Baked3ht)
        } else {
            cand.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            let n_closed = cand.len();
            (
                klmod::kl_template(&pos, &cand[0].1),
                TemplateSource::DotBracket {
                    n_closed,
                    n_total: helices.len(),
                },
            )
        }
    };

    // Closing restraints for the open loops.
    if !open_loops.is_empty() {
        let n_tpl = klmod::template_span(&template);
        let min_bp_kl = opts.min_kl_bp.unwrap_or(0);
        let skip_keys: HashSet<&str> = opts.skip_kl_keys.iter().map(String::as_str).collect();
        let mut new_edges: Vec<klmod::KlEdge> = Vec::new();
        for loop_ in &open_loops {
            if skip_keys.contains(loop_.key.as_str()) || loop_.pairs.len() < min_bp_kl {
                unrestrained.insert(loop_.key.clone(), loop_.pairs.len());
                continue;
            }
            let mut tpl = if loop_.pairs.len() < n_tpl {
                klmod::truncate_template(&template, loop_.pairs.len())?
            } else {
                template.clone()
            };
            // PHASE GATE. A loop whose halves have not met yet gets RUNGS ONLY —
            // distance restrained, relative phase free — so the two halves can
            // rotate into register instead of being docked rigidly at a phase
            // dictated from the splayed start.
            if opts.phase_gate
                && klmod::is_hinged(&pos, &loop_.pairs)
                && !klmod::template_is_connected(&pos, &loop_.pairs, &tpl, opts.phase_lock_tol_nm)
            {
                let (rungs, dropped) = klmod::split_template(&tpl);
                phase_free.insert(loop_.key.clone(), dropped.len());
                tpl = rungs;
            }
            new_edges.extend(klmod::apply_template(&loop_.pairs, &tpl, k_kl)?);
        }
        // Python's `_extend` rebuilds the model with concatenated arrays and copies
        // `rest_angle` across; appending in place is the same arrays in the same
        // order, and no `max_dev` exists on this path.
        klmod::append_edges(&mut model, &new_edges);
    }

    // Helix segments must NOT include base pairs of an OPEN kissing loop —
    // otherwise both halves fuse into one rigid body, freezing their separation
    // permanently. The solver's converged/abnormal status does not detect that.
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
        open_loops,
        template,
        template_source: Some(source),
        reference_kl,
        reference_pos,
        segments,
        unrestrained_loops: unrestrained,
        phase_free_loops: phase_free,
    })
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
    /// Rest length after, nm — always [`CROSSOVER_REST_NM`].
    pub after_nm: f64,
}

/// Retarget backbone steps at strand crossovers given an unphysical rest length.
///
/// Python: `model/build.py::correct_crossover_rest`.
///
/// # The defect
///
/// The elastic model takes rest lengths from built geometry. PyfuRNAce places the
/// two helices either side of a crossover about two helix diameters apart, so the
/// backbone step that crosses between them arrives at 1.10-1.15 nm — and the model
/// is then told that is the natural length of a covalent bond. At
/// `K_BACKBONE = 2631 pN/nm` it holds it there through every relaxation. Read back
/// off an exported PDB, such a step gives an O3'-P of 3.65 A against an ideal 1.60;
/// no atomistic method can span it, so it has to be fixed in the MODEL.
///
/// # Bucket by the physical criterion, never by an expected value
///
/// An initial pass bucketed long edges as "at 1.147 nm" versus "other" and found
/// 364 edges on 12 designs. That hid a second crossover population: 1.147 nm holds
/// only on some families, while the multilayers and boxes place theirs at
/// 1.01-1.11 nm — all equally unphysical, all silently filed under "other". The
/// criterion here is instead: index-consecutive, longer than
/// [`CROSSOVER_REST_MAX_NM`], and **both ends PAIRED** (a bulge step touches an
/// unpaired nucleotide; a crossover joins two paired ones).
///
/// Returns the records. On all six adopted fixtures this retargets **zero** steps —
/// their crossovers sit inside the observed range.
pub fn correct_crossover_rest(
    model: &mut ElasticModel,
    pairs: &[(usize, usize)],
) -> Vec<CrossoverRestRecord> {
    let paired: HashSet<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut recs = Vec::new();
    for n in 0..model.stretch.len() {
        let (i, j) = model.stretch.edges[n];
        // Backbone steps are index-consecutive.
        if i.abs_diff(j) != 1 {
            continue;
        }
        let before = model.stretch.rest_len[n];
        if before <= CROSSOVER_REST_MAX_NM {
            continue;
        }
        if !paired.contains(&i) || !paired.contains(&j) {
            continue;
        }
        model.stretch.rest_len[n] = CROSSOVER_REST_NM;
        recs.push(CrossoverRestRecord {
            i,
            j,
            before_nm: before,
            after_nm: CROSSOVER_REST_NM,
        });
    }
    recs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iteration_cap_wins_over_the_message() {
        let t = Termination::classify(true, "ABNORMAL: line search failed", false, None);
        assert_eq!(t, Termination::IterationCap);
    }

    #[test]
    fn abnormal_with_a_stationary_gradient_is_converged() {
        // The measured origami_plus2 case: abnormal label, |g|_inf = 2.2e-08.
        let t = Termination::classify(false, "ABNORMAL: ", true, Some(2.2e-8));
        assert_eq!(t, Termination::Converged);
    }

    #[test]
    fn abnormal_with_a_large_gradient_stays_abnormal() {
        let t = Termination::classify(false, "ABNORMAL: ", true, Some(3.0e-4));
        assert_eq!(t, Termination::Abnormal);
        // ok=false is abnormal regardless of the message.
        assert_eq!(
            Termination::classify(false, "CONVERGENCE", false, None),
            Termination::Abnormal
        );
    }

    #[test]
    fn normal_exit_is_converged() {
        let t = Termination::classify(false, "CONVERGENCE: REL_REDUCTION_OF_F", true, Some(1.0));
        assert_eq!(t, Termination::Converged);
        assert_eq!(t.as_str(), "converged");
    }
}
