//! Unit conversions and tuned physical constants used by the elastic model.
//!
//! Several are fitted together against the same targets: do not change one independently.
//!
//! Long-form notes: docs/physics.md

/// oxDNA length unit in Angstrom. From the oxDNA/oxRNA model definition.
pub const OXU_TO_ANG: f64 = 8.518;

/// 1 oxDNA unit in nanometres (0.8518 nm).
pub const OXU_TO_NM: f64 = OXU_TO_ANG / 10.0;

/// kcal/mol -> pN*nm.
pub const KCAL_PER_MOL_TO_PN_NM: f64 = 6.9477;

/// A backbone step longer than this (oxDNA units) is a helix-to-helix crossover.
///
/// Deliberately too high: some crossovers are missed silently. This reproduces an upstream
/// defect exactly; do not "fix" it (docs/physics.md).
pub const CROSSOVER_THRESHOLD_OXU: f64 = 1.2;

/// A crossover threshold (oxDNA units) that classifies inter-helical steps more
/// inclusively than [`CROSSOVER_THRESHOLD_OXU`]. Not used by default.
pub const CROSSOVER_THRESHOLD_INCLUSIVE_OXU: f64 = 1.15;

/// Rest length of a helix-to-helix crossover step, nm, on the center-of-mass footing:
/// pooled over 88 crossovers in PDB 7PTQ, 7QDU, 7PTS, 7PTL and 7PTK. The pyFuRNAce built
/// span is 1.111 nm, so under `crossover_rest_source = "deposit"` every crossover edge
/// starts 0.19 nm strained.
pub const CROSSOVER_REST_NM: f64 = 0.920;

/// 1-sigma spread of the individual deposit crossovers about [`CROSSOVER_REST_NM`], nm.
pub const CROSSOVER_REST_SD_NM: f64 = 0.066;

/// Longest crossover span in the deposits on file (PDB 7PTQ chain C, 7PTL chain B), nm, on
/// the center-of-mass footing: a floor on the pooled maximum, since the other three deposits
/// [`CROSSOVER_REST_NM`] pools over are not on hand.
pub const CROSSOVER_REST_DEPOSIT_MAX_NM: f64 = 1.044;

/// Coaxial test for a covalent step whose two nucleotides pair into different helical
/// runs: the two base-pair midpoints lie closer than this, nm, and the rung vectors
/// are within [`COAXIAL_STEP_RUNG_DEG`]. A crossover fails it (midpoints ~1.9 nm apart).
pub const COAXIAL_STEP_MID_NM: f64 = 0.6;

/// Rung-vector angle bound of the coaxial step test, degrees.
pub const COAXIAL_STEP_RUNG_DEG: f64 = 45.0;

/// Median covalent (backbone-class) step length on the center-of-mass footing, nm: pooled
/// over the phosphodiester steps of PDB 7PTQ chain C and 7PTL chain B, crossovers
/// excluded (0.508 nm), matching the oxRNA backbone rest (0.509 nm).
pub const COVALENT_STEP_MEDIAN_NM: f64 = 0.51;

/// Lower limit of the deposit covalent-step envelope, nm: the pooled 1st percentile. The
/// wall band below rest is `COVALENT_STEP_LOWER_NM - COVALENT_STEP_MEDIAN_NM`.
pub const COVALENT_STEP_LOWER_NM: f64 = 0.40;

/// Upper limit of the deposit covalent-step envelope, nm: above the pooled 99th percentile
/// (0.699 nm) and the 0.701-0.732 nm flank-to-loop step of every 7PTQ kissing loop
/// (`model::kl_motif`), so no deposited step is walled. The wall band above rest is
/// `COVALENT_STEP_UPPER_NM - COVALENT_STEP_MEDIAN_NM`.
pub const COVALENT_STEP_UPPER_NM: f64 = 0.75;

/// Stiffness of the covalent step wall beyond the envelope, pN/nm: [`K_STACK`] at the
/// adopted [`K_STACK_SCALE`], the effective base-pair rung stiffness, so a step leaving
/// the envelope is at least as stiff as any rung it would otherwise deform. Added to the
/// harmonic [`K_BACKBONE`], not substituted for it.
pub const K_COVALENT_WALL: f64 = 7.5e4;

/// Stretch stiffness of a step between two UNPAIRED nucleotides, as a fraction of the
/// paired-step value: the ratio of pooled C1'-C1' step variances in PDB 7PTQ and 7PTL
/// (`k = kT / var`), about 1.8x softer. See docs/term_reference.md.
pub const SS_LINKER_K_RATIO: f64 = 0.5682;

/// Absolute ceiling on a step between two unpaired nucleotides, nm: the larger deposit 99th
/// percentile. Absolute because a rest taken from the drawing puts an over-long linker step
/// at its own rest, where a rest-relative band cannot see it.
pub const SS_LINKER_STEP_UPPER_NM: f64 = 0.862;

/// Longest step between two PAIRED nucleotides in the deposits, nm (PDB 7PTL). A relaxed
/// helical step beyond this is a stretched base-pair step, and the relaxation report counts
/// it.
pub const DEPOSIT_HELICAL_STEP_MAX_NM: f64 = 1.016;

/// Backbone steps shorter than this (nm) in the input are degenerate: a zero-rest spring
/// with a `1/d` singularity, which the solver can converge on silently.
pub const DEGENERATE_STEP_NM: f64 = 0.05;

/// Rest length (nm) substituted for a degenerate backbone step: the A-form
/// phosphodiester O3'-P distance.
pub const BACKBONE_REST_NM: f64 = 0.16;

/// Formed kissing-loop base-pair distance, nm.
pub const KL_TARGET_NM: f64 = 1.0222;

// `K_BACKBONE` and `EI_STRAND` are fitted values; do not adjust independently.

/// Kissing-loop spring constant, pN/nm: a geometric restraint, not a physical pull force
/// (see [`K_KL_ENERGY_DERIVED`]).
pub const K_KL_PHYSICAL: f64 = 3.0e4;

/// The energy-derived kissing-loop stiffness, pN/nm, kept only for reference.
/// Not the value used by the model.
pub const K_KL_ENERGY_DERIVED: f64 = 30.0;

/// Base-pair rung and cross-diagonal stiffness, pN/nm, above [`K_BACKBONE`] so stacks bend
/// rather than telescope; do not lower without separate validation.
pub const K_STACK: f64 = 3.0e5;
/// Backbone and crossover stiffness, pN/nm.
pub const K_BACKBONE: f64 = 2.631e3;
/// Effective duplex bending rigidity, pN*nm^2 (~15x [`EI_SSRNA`]); never for unpaired nucleotides.
pub const EI_STRAND: f64 = 126.62;
/// Bending rigidity of unpaired RNA, pN*nm^2 (`EI = Lp*kT`, `Lp ~ 1.5 nm`, `kT = 4.28 pN*nm`);
/// not to be replaced by [`EI_STRAND`] for ssRNA hinges.
pub const EI_SSRNA: f64 = 1.5 * 4.28;

/// Stiffness of the bend-sensitive stack diagonal (`i+1 -> j`), pN/nm. Not applied to
/// `diagonalT`: twist is a zero-energy mode of this truss and needs an explicit term.
pub const K_DIAGONAL_BEND_UNSOFTENED: f64 = 919.0;

/// Shortest kissing loop that gets a closing restraint, base pairs.
pub const MIN_BP: usize = 6;
/// `curl_scale` from `configs/adopted.toml`: curl softening applied to bending
/// stiffness, tuned with [`K_DIAGONAL_BEND`] and [`K_STACK_SCALE`] against
/// deposited structures, then halved from 0.1 (2026-09-29) on a screen of curl, propeller
/// and crossover scales scored against 7PTL, 7PTK and EMD-13592, where it was the
/// one scale that moved all three.
pub const CURL_SCALE: f64 = 0.05;
/// `curl_scale` in the legacy set.
pub const CURL_SCALE_LEGACY: f64 = 0.5;
/// `propeller_scale` from `configs/adopted.toml`: curl must outprice propeller,
/// not silence it (`K_CURL * CURL_SCALE` = 70 against `K_PROPELLER * 0.15` = 37 pN nm/rad^2).
/// 0.15 from the same screen as [`CURL_SCALE`]; 0.25 before.
pub const PROPELLER_SCALE: f64 = 0.15;
/// `propeller_scale` in the legacy set.
pub const PROPELLER_SCALE_LEGACY: f64 = 0.25;
/// `k_diagonal_bend` from `configs/adopted.toml`, pN/nm: the bend-sensitive
/// diagonal stiffness, tuned against deposited structures together with
/// [`CURL_SCALE`] and [`K_STACK_SCALE`]. Applies to the diagonal edges only;
/// loop closure is insensitive to it.
pub const K_DIAGONAL_BEND: f64 = 8065.0;
/// `k_diagonal_bend` in the legacy set: the measured/fitted [`K_DIAGONAL_BEND_UNSOFTENED`]
/// halved ("bending at 50%").
pub const K_DIAGONAL_BEND_LEGACY: f64 = 459.5;
/// `k_stack_scale` from `configs/adopted.toml`: the truss rescale applied to
/// edges built at [`K_STACK`]. Tuned at 0.25 against deposited structures together
/// with [`K_DIAGONAL_BEND`] and [`CURL_SCALE`]; raised to 4.0 in P8f (2026-10-27) so the
/// stems that carry joining kissing loops resist bending (ROAD 3H-4DT closes as the
/// observed ring of 5). At 4.0 the 7PTL, 7PTK and EMD-13592 fits are unchanged.
pub const K_STACK_SCALE: f64 = 4.0;
/// `k_stack_scale` in the legacy set.
pub const K_STACK_SCALE_LEGACY: f64 = 1.0 / 30.0;
/// `kl_bend_balance_k` from `configs/adopted.toml`: the lowest value on the ladder
/// that leaves backbones smooth.
pub const KL_BEND_BALANCE_K: f64 = 8.0e4;
/// `solve.curl.MIN_AXIS_BP` override from `configs/adopted.toml`: 8 is where the
/// deposited-structure axis error reaches its plateau.
pub const MIN_AXIS_BP: usize = 8;
/// Natural crossover out-of-plane angle, degrees, measured from a full-atom
/// hairpin-ribozyme junction.
pub const NATURAL_CROSSOVER_ANGLE_DEG: f64 = 24.1;

/// Convert a bending rigidity `EI` (pN*nm^2) to the internal `k_bend`, dividing by
/// `OXU_TO_NM` to match the continuum form (nm) to the internal one (oxDNA units).
#[must_use]
pub fn kappa_from_ei(ei_pn_nm2: f64) -> f64 {
    ei_pn_nm2 / OXU_TO_NM
}
