//! Unit conversions and the tuned physical constants of the adopted path.
//!
//! Every value here is copied verbatim from the Python source. They are **not**
//! to be "improved": several were fitted against targets the Python repo itself
//! flags as unsourced, and changing one silently changes what the parity tests
//! mean. See `PORT_LOG.md`.

/// oxDNA length unit in Angstrom. From the oxDNA/oxRNA model definition.
///
/// Python: `io/elastic_build.py::OXU_TO_ANG`, `solve/elastic.py::OXU_TO_ANG`.
pub const OXU_TO_ANG: f64 = 8.518;

/// 1 oxDNA unit in nanometres (0.8518 nm).
///
/// Python: `OXU_TO_NM = OXU_TO_ANG / 10.0`. Written as the division rather than
/// the literal `0.8518` so the two sides are bit-identical.
pub const OXU_TO_NM: f64 = OXU_TO_ANG / 10.0;

/// kcal/mol -> pN*nm. Python: `io/pyfurnace_pk.py::KCAL_PER_MOL_TO_PN_NM`.
pub const KCAL_PER_MOL_TO_PN_NM: f64 = 6.9477;

/// A backbone step longer than this (oxDNA units) is a helix-to-helix crossover.
///
/// Python: `io/elastic_build.py::CROSSOVER_THRESHOLD_OXU`.
///
/// # This value misses every crossover on `Nanopore_8H_bKL`
///
/// Measured on the design registry. The step-length histogram is strongly
/// multi-modal and the inter-helical population does **not** sit at the same
/// length in every design:
///
/// ```text
/// design                  crossover step   classified?   n
/// origami_base            1.3464 oU        yes           4
/// 3HT                     1.303  oU        yes           8
/// Box_straight_lids       up to 2.74 oU    yes          62
/// multilayer_interlinked  1.3088 oU        yes          88
/// Nanopore_8H_bKL         1.1872 oU        NO           56
/// ```
///
/// The nanopore's 56 long steps are genuine crossovers: for all 56, the two
/// nucleotides' base-pairing partners are non-adjacent, which is the topological
/// signature of a jump between helices (the same test gives 8/8 on 3HT's
/// classified crossovers and 0/70 on the nanopore's 0.861 nm bulge steps). At
/// 1.1872 oU = 1.0111 nm they fall just under the 1.2 oU threshold and are all
/// labelled [`crate::io::EdgeClass::Backbone`].
///
/// The consequence is silent and it is not small. Crossover rest length is the
/// **only** source of strain `build_elastic` introduces — every other rest state
/// is measured from the built geometry — so with zero crossover edges the
/// nanopore's network starts at exactly zero energy with no defect to
/// redistribute. Downstream, `crossover_rest_from` returns `NaN` on this design
/// (median of an empty slice) and `infer_crossover_rest` returns `0.0`; neither
/// raises.
///
/// Ported as 1.2 regardless, because parity is the job of this phase and the
/// threshold is a caller-supplied parameter in Python too
/// ([`crate::io::classify_edges`] takes it). Pass ~1.15 to pick the nanopore's
/// crossovers up. Flagged for the physics track, not fixed here.
pub const CROSSOVER_THRESHOLD_OXU: f64 = 1.2;

/// A crossover threshold (oxDNA units) that classifies the inter-helical steps of
/// every design in the registry, including `Nanopore_8H_bKL`.
///
/// Not a Python constant and not used by default. Sits between the nanopore's
/// bulge population (1.011 oU) and its crossover population (1.187 oU); see
/// [`CROSSOVER_THRESHOLD_OXU`] for the measurement.
pub const CROSSOVER_THRESHOLD_INCLUSIVE_OXU: f64 = 1.15;

/// Backbone steps shorter than this (nm) in the input are degenerate.
///
/// PyfuRNAce can emit two consecutive nucleotides at the same coordinate. Read
/// literally such a step becomes a `k = 2631 pN/nm` spring with rest length 0,
/// and the steric term then has `1/d` structure at `d = 0`. Downstream this does
/// **not** look like a data problem: the bendable stage terminates after 9
/// iterations with `|grad| ~ 8e6`, 100% of it concentrated in the 10 parameters
/// touching the degenerate site, which reads as a converged solve.
///
/// Python: `io/elastic_build.py::DEGENERATE_STEP_NM`.
pub const DEGENERATE_STEP_NM: f64 = 0.05;

/// Rest length (nm) substituted for a degenerate backbone step: the A-form
/// phosphodiester O3'-P distance. Python: `BACKBONE_REST_NM`.
pub const BACKBONE_REST_NM: f64 = 0.16;

/// Formed kissing-loop base-pair distance, nm. Python: `KL_TARGET_NM`.
pub const KL_TARGET_NM: f64 = 1.0222;

// ── tuned constants of the adopted path ──────────────────────────────────────
// Port exactly. `K_BACKBONE` and `EI_STRAND` are fitted values resting on
// targets the Python repo flags as unsourced; they are ported as-is and
// recorded in PORT_LOG.md rather than corrected here.

/// Kissing-loop spring constant, pN/nm.
///
/// **Read the history before touching this.** The Python source
/// (`model/kissing_loop.py`) sets `K_KL_PHYSICAL = 3.0e4` today, annotated
/// "recalibrated to 3.0e4 against deposited structures (geometric restraint, not
/// energy-derived)", with the warnings that it must not be used to read physical
/// pull forces or for thermodynamics, and that `KL_HALF_K` must not be released
/// when raising it.
///
/// The same module's `stiffness_note()` argues for **30** pN/nm from a different
/// premise: a KL is a handful of hydrogen bonds, so pricing it like a base pair
/// (3e4, more than ten times the backbone's 2.6e3) makes it pull with ~74000 pN
/// at a 2.5 nm gap, which nothing in the network resists — the nearest short stem
/// telescopes instead of the arms bending (measured rise 0.281 -> 0.368 nm/bp,
/// +31%, on the two 7-bp stems flanking the KL). A sweep over 300/100/30/10
/// pN/nm closed the KL to 10.22 A at every value, but only 30 and below left the
/// flanking stems at their A-form rise.
///
/// The live constant is 3.0e4 and that is what is ported here; the port brief's
/// 60 pN/nm matches neither. See `PORT_LOG.md`, "Constants that disagree".
pub const K_KL_PHYSICAL: f64 = 3.0e4;

/// The energy-derived kissing-loop stiffness `stiffness_note()` argues for,
/// pN/nm. Not the live value — recorded so the two readings stay visible.
pub const K_KL_ENERGY_DERIVED: f64 = 30.0;

/// Base-pair rung and cross-diagonal stiffness, pN/nm.
///
/// Deliberately above [`K_BACKBONE`] so stacks bend rather than telescope.
/// Stacks act as rigid bodies (~0 deg bend change built -> relaxed) and these
/// diagonals drive ~66% of the bending resistance. Must not be lowered without
/// separate A/B testing: doing so risks stack shear and telescoping artefacts.
pub const K_STACK: f64 = 3.0e5;
/// Backbone and crossover stiffness, pN/nm. Fitted; see module note.
pub const K_BACKBONE: f64 = 2.631e3;
/// Effective **duplex** bending rigidity, pN*nm^2. Fitted; see module note.
///
/// Not the literal ssRNA value: it was fit so that two strands plus stiff rungs
/// and diagonals reproduce dsRNA `EI ~ 275 pN nm^2`, making it ~15x the ssRNA
/// figure. Applying it to genuinely unpaired nucleotides is a category error.
pub const EI_STRAND: f64 = 126.62;
/// Bending rigidity of UNPAIRED RNA, pN*nm^2 — `EI = Lp*kT` with `Lp ~ 1.5 nm`
/// and `kT = 4.28 pN*nm`.
///
/// Must **not** be replaced by [`EI_STRAND`] (duplex, ~15x stiffer) for ssRNA
/// hinges: they would not bend. The Python source flags the `Lp` value as
/// unverified against primary literature.
pub const EI_SSRNA: f64 = 1.5 * 4.28;

/// Stiffness of the BEND-SENSITIVE stack diagonal (`i+1 -> j`), pN/nm, from
/// requiring a 10 deg bend on a long stack to match the dsRNA bending target
/// `EI = 275 pN*nm^2`.
///
/// **Not** applied to `diagonalT`: twist is a zero-energy mode of this truss, so
/// stiffening it changes nothing — twist needs an explicit term. Any energy drop
/// from re-pricing here is arithmetic, not improvement, and must not be read as
/// validation.
pub const K_DIAGONAL_BEND_UNSOFTENED: f64 = 919.0;

/// Shortest kissing loop that gets a closing restraint, base pairs.
pub const MIN_BP: usize = 6;
/// `curl_scale` from `configs/adopted.toml` ("Curl .5 and bend 50%").
pub const CURL_SCALE: f64 = 0.5;
/// `propeller_scale` from `configs/adopted.toml`: curl must outprice propeller,
/// not silence it.
pub const PROPELLER_SCALE: f64 = 0.25;
/// `k_diagonal_bend` from `configs/adopted.toml` (bending at 50%): the default
/// bending softening, [`K_DIAGONAL_BEND_UNSOFTENED`] halved.
///
/// Rescales the 259 diagonal edges on 6HBC (190 on 5HTA). The Python source calls
/// this a weakly-resolved design choice; closure (KL rung 10.57, body twist 12.8)
/// is unaffected. Python: `model/build.py::K_DIAGONAL_BEND_SOFT`.
pub const K_DIAGONAL_BEND: f64 = 459.5;
/// `kl_bend_balance_k` from `configs/adopted.toml`: the designer's pick from the
/// ladder, the first value that gave smooth backbones.
pub const KL_BEND_BALANCE_K: f64 = 8.0e4;
/// `solve.curl.MIN_AXIS_BP` override from `configs/adopted.toml`: 8 is where the
/// deposited-structure axis error reaches its plateau.
pub const MIN_AXIS_BP: usize = 8;
/// Natural crossover out-of-plane angle, degrees, measured from a full-atom
/// hairpin-ribozyme junction.
pub const NATURAL_CROSSOVER_ANGLE_DEG: f64 = 24.1;

/// Convert a bending rigidity `EI` in pN*nm^2 to the internal `k_bend`.
///
/// Internal bending energy is `1/2 k_bend theta^2 / l` with `l` in oU; the
/// continuum form is `1/2 EI theta^2 / l` with `l` in nm, so dividing by
/// `OXU_TO_NM` puts both on the same pN*nm energy scale.
///
/// Python: `solve/elastic.py::ElasticModel.kappa_from_ei`.
#[must_use]
pub fn kappa_from_ei(ei_pn_nm2: f64) -> f64 {
    ei_pn_nm2 / OXU_TO_NM
}
