//! Unit conversions and tuned physical constants used by the elastic model.
//!
//! These values must not be changed independently: several are fitted
//! together against the same targets, and changing one changes what the
//! model represents.

/// oxDNA length unit in Angstrom. From the oxDNA/oxRNA model definition.
pub const OXU_TO_ANG: f64 = 8.518;

/// 1 oxDNA unit in nanometres (0.8518 nm).
pub const OXU_TO_NM: f64 = OXU_TO_ANG / 10.0;

/// kcal/mol -> pN*nm.
pub const KCAL_PER_MOL_TO_PN_NM: f64 = 6.9477;

/// A backbone step longer than this (oxDNA units) is a helix-to-helix crossover.
///
/// # 1.2 is too high for some designs, and is kept anyway
///
/// The inter-helical step population does not sit at the same length in every
/// design. Where crossover steps land just under 1.2 oU they are all labelled
/// [`crate::io::EdgeClass::Backbone`], and the miss is silent.
///
/// The consequence is not small: crossover rest length is the **only** source of
/// strain `build_elastic` introduces — every other rest state is measured from the
/// built geometry — so a network with no crossover edges starts at exactly zero
/// energy with no defect to redistribute. Downstream, `crossover_rest_from`
/// returns `NaN` (median of an empty slice) and `infer_crossover_rest` returns
/// `0.0`; neither raises.
///
/// Do not "fix" this constant; parity rests on it. The threshold is a
/// caller-supplied parameter ([`crate::io::classify_edges`] takes it), so pass
/// [`CROSSOVER_THRESHOLD_INCLUSIVE_OXU`] to pick those crossovers up.
pub const CROSSOVER_THRESHOLD_OXU: f64 = 1.2;

/// A crossover threshold (oxDNA units) that classifies inter-helical steps more
/// inclusively than [`CROSSOVER_THRESHOLD_OXU`]. Not used by default.
pub const CROSSOVER_THRESHOLD_INCLUSIVE_OXU: f64 = 1.15;

/// Backbone steps shorter than this (nm) in the input are degenerate.
///
/// A degenerate step (two consecutive nucleotides at the same coordinate)
/// otherwise becomes a stiff zero-rest-length spring with a `1/d` steric
/// singularity at `d = 0`; the solver can converge with the resulting large
/// gradient concentrated at the degenerate site without any error.
pub const DEGENERATE_STEP_NM: f64 = 0.05;

/// Rest length (nm) substituted for a degenerate backbone step: the A-form
/// phosphodiester O3'-P distance.
pub const BACKBONE_REST_NM: f64 = 0.16;

/// Formed kissing-loop base-pair distance, nm.
pub const KL_TARGET_NM: f64 = 1.0222;

// `K_BACKBONE` and `EI_STRAND` are fitted values; do not adjust independently.

/// Kissing-loop spring constant, pN/nm.
///
/// A geometric restraint, not energy-derived: must not be used to read
/// physical pull forces or for thermodynamics. Using the energy-derived value
/// instead (see [`K_KL_ENERGY_DERIVED`]) makes flanking stems telescope rather
/// than the arms bending.
pub const K_KL_PHYSICAL: f64 = 3.0e4;

/// The energy-derived kissing-loop stiffness, pN/nm, kept only for reference.
/// Not the value used by the model.
pub const K_KL_ENERGY_DERIVED: f64 = 30.0;

/// Base-pair rung and cross-diagonal stiffness, pN/nm.
///
/// Deliberately above [`K_BACKBONE`] so stacks bend rather than telescope.
/// Must not be lowered without separate validation: doing so risks stack
/// shear and telescoping artefacts.
pub const K_STACK: f64 = 3.0e5;
/// Backbone and crossover stiffness, pN/nm.
pub const K_BACKBONE: f64 = 2.631e3;
/// Effective **duplex** bending rigidity, pN*nm^2.
///
/// Fitted so two strands plus stiff rungs and diagonals reproduce dsRNA
/// `EI ~ 275 pN nm^2`, making it ~15x the ssRNA value. Applying it to
/// genuinely unpaired nucleotides is a category error.
pub const EI_STRAND: f64 = 126.62;
/// Bending rigidity of UNPAIRED RNA, pN*nm^2 — `EI = Lp*kT` with `Lp ~ 1.5 nm`
/// and `kT = 4.28 pN*nm`.
///
/// Must **not** be replaced by [`EI_STRAND`] (duplex, ~15x stiffer) for ssRNA
/// hinges: they would not bend.
pub const EI_SSRNA: f64 = 1.5 * 4.28;

/// Stiffness of the BEND-SENSITIVE stack diagonal (`i+1 -> j`), pN/nm, from
/// requiring a 10 deg bend on a long stack to match the dsRNA bending target
/// `EI = 275 pN*nm^2`.
///
/// **Not** applied to `diagonalT`: twist is a zero-energy mode of this truss,
/// so stiffening it changes nothing — twist needs an explicit term.
pub const K_DIAGONAL_BEND_UNSOFTENED: f64 = 919.0;

/// Shortest kissing loop that gets a closing restraint, base pairs.
pub const MIN_BP: usize = 6;
/// Curl softening scale applied to bending stiffness.
pub const CURL_SCALE: f64 = 0.5;
/// `propeller_scale` from `configs/adopted.toml`: curl must outprice propeller,
/// not silence it.
pub const PROPELLER_SCALE: f64 = 0.25;
/// `k_diagonal_bend` from `configs/adopted.toml` (bending at 50%): the default
/// bending softening, [`K_DIAGONAL_BEND_UNSOFTENED`] halved. Applies to the
/// diagonal edges only; loop closure is insensitive to it.
pub const K_DIAGONAL_BEND: f64 = 459.5;
/// `kl_bend_balance_k` from `configs/adopted.toml`: the lowest value on the ladder
/// that leaves backbones smooth.
pub const KL_BEND_BALANCE_K: f64 = 8.0e4;
/// `solve.curl.MIN_AXIS_BP` override from `configs/adopted.toml`: 8 is where the
/// deposited-structure axis error reaches its plateau.
pub const MIN_AXIS_BP: usize = 8;
/// Natural crossover out-of-plane angle, degrees, measured from a full-atom
/// hairpin-ribozyme junction.
pub const NATURAL_CROSSOVER_ANGLE_DEG: f64 = 24.1;

/// Convert a bending rigidity `EI` in pN*nm^2 to the internal `k_bend`.
///
/// Internal bending energy is `1/2 k_bend theta^2 / l` with `l` in oxDNA
/// units; the continuum form is `1/2 EI theta^2 / l` with `l` in nm, so
/// dividing by `OXU_TO_NM` puts both on the same pN*nm energy scale.
#[must_use]
pub fn kappa_from_ei(ei_pn_nm2: f64) -> f64 {
    ei_pn_nm2 / OXU_TO_NM
}
