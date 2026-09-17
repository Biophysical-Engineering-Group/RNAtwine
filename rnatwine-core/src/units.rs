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
/// Deliberately too high for some designs and the miss is silent; must not be "fixed" - parity depends on it. Long-form notes: docs/physics.md.
pub const CROSSOVER_THRESHOLD_OXU: f64 = 1.2;

/// A crossover threshold (oxDNA units) that classifies inter-helical steps more
/// inclusively than [`CROSSOVER_THRESHOLD_OXU`]. Not used by default.
pub const CROSSOVER_THRESHOLD_INCLUSIVE_OXU: f64 = 1.15;

/// Rest length of a helix-to-helix crossover step, nm, on the centre-of-mass footing.
///
/// Measured on 88 crossovers in five deposited RNA-origami structures (PDB 7PTQ, 7QDU, 7PTS,
/// 7PTL, 7PTK): pooled 0.920 +/- 0.066 nm, per-deposit means 0.881-0.964 nm. The PyfuRNAce
/// built span is 1.111 nm, so under `crossover_rest_source = "deposit"` every crossover
/// edge starts 0.19 nm strained. Long-form notes: docs/physics.md.
pub const CROSSOVER_REST_NM: f64 = 0.920;

/// 1-sigma spread of the individual deposit crossovers about [`CROSSOVER_REST_NM`], nm.
pub const CROSSOVER_REST_SD_NM: f64 = 0.066;

/// Longest crossover span any deposit contains, nm, on the centre-of-mass footing.
///
/// Re-measured on the two deposits available as files (PDB 7PTQ chain C, 16 crossovers;
/// PDB 7PTL chain B, 20): 36 steps, mass-weighted heavy-atom centres of mass, pooled
/// mean 0.879 +/- 0.054 nm, median 0.886, range 0.786-1.044. The same pass reproduces
/// the covalent per-deposit medians [`COVALENT_STEP_MEDIAN_NM`] was set from (0.506 /
/// 0.510 nm), which is what establishes the footing. The other three deposits
/// [`CROSSOVER_REST_NM`] pools over are not on hand, so this is a floor on the true
/// pooled maximum, not the pooled maximum itself. A step resting longer than this rests
/// longer than anything deposited. Long-form notes: docs/physics.md.
pub const CROSSOVER_REST_DEPOSIT_MAX_NM: f64 = 1.044;

/// Coaxial test for a covalent step whose two nucleotides pair into different helical
/// runs: the two base-pair midpoints lie closer than this, nm, and the rung vectors
/// are within [`COAXIAL_STEP_RUNG_DEG`]. A crossover fails it (midpoints ~1.9 nm apart).
pub const COAXIAL_STEP_MID_NM: f64 = 0.6;

/// Rung-vector angle bound of the coaxial step test, degrees.
pub const COAXIAL_STEP_RUNG_DEG: f64 = 45.0;

/// Median covalent (backbone-class) step length on the centre-of-mass footing, nm.
///
/// Measured on the phosphodiester-linked consecutive-residue steps of two deposited RNA
/// origami (PDB 7PTQ chain C, 527 steps; PDB 7PTL chain B, 699 steps) as the distance
/// between heavy-atom nucleotide centres of mass, crossover-class steps (36, 0.79-1.04 nm)
/// excluded, every helix, loop, flank and linker step included: pooled median 0.508 nm,
/// per-deposit 0.506 / 0.510 nm. Matches the oxRNA backbone rest (0.509 nm) the lattice is
/// built with. Helix steps alone (936) span 0.381-0.620 nm.
pub const COVALENT_STEP_MEDIAN_NM: f64 = 0.51;

/// Lower limit of the deposit covalent-step envelope, nm: the pooled 1st percentile
/// (0.400 nm; 12 of 1226 steps below, minimum 0.346 nm). The wall band below rest is
/// `COVALENT_STEP_LOWER_NM - COVALENT_STEP_MEDIAN_NM`.
pub const COVALENT_STEP_LOWER_NM: f64 = 0.40;

/// Upper limit of the deposit covalent-step envelope, nm, set above the pooled 99th
/// percentile of ALL covalent steps (0.699 nm; 99.5th 0.742 nm; 6 of 1226 steps above
/// 0.75 nm, maximum 0.910 nm) so that no step the deposits adopt is walled: the 290
/// loop/flank/linker steps reach 0.69 nm at their 95th percentile, and the step from the
/// second 5' flank nucleotide into the first loop nucleotide of every 7PTQ kissing loop is
/// 0.701-0.732 nm (see `model::kl_motif`). The wall band above rest is
/// `COVALENT_STEP_UPPER_NM - COVALENT_STEP_MEDIAN_NM`.
pub const COVALENT_STEP_UPPER_NM: f64 = 0.75;

/// Stiffness of the covalent step wall beyond the envelope, pN/nm: [`K_STACK`] at the
/// adopted [`K_STACK_SCALE`], the effective base-pair rung stiffness, so a step leaving
/// the envelope is at least as stiff as any rung it would otherwise deform. Added to the
/// harmonic [`K_BACKBONE`], not substituted for it.
pub const K_COVALENT_WALL: f64 = 7.5e4;

/// Stretch stiffness of a step between two UNPAIRED nucleotides, as a fraction of the
/// paired-step value.
///
/// Equipartition on the consecutive intra-strand C1'-C1' spread of two deposited RNA
/// origami (PDB 7PTQ, PDB 7PTL), split by whether both nucleotides are paired in the
/// design's dot-bracket: `k = kT / var` gives 925 pN/nm pooled over 1052 paired steps
/// (sd 0.0630 / 0.0716 nm) against 525 pN/nm pooled over 210 unpaired ones (sd 0.0866 /
/// 0.0929 nm). The ratio of the pooled variances is this value.
///
/// A linker step is therefore about 1.8x softer than a helical one, NOT free: the
/// deposits do not support dropping the spring. It is a fraction rather than an absolute
/// stiffness because a coarse backbone edge is a virtual centre-of-mass distance, and the
/// absolute equipartition figures are well BELOW [`K_BACKBONE`] for both classes — see
/// docs/term_reference.md before reading them as a target.
pub const SS_LINKER_K_RATIO: f64 = 0.5682;

/// Absolute ceiling on a step between two unpaired nucleotides, nm.
///
/// The larger of the two deposits' 99th percentiles over their unpaired steps (0.790 and
/// 0.862 nm; maxima 0.814 and 0.891 nm). Absolute, not a deviation from rest: a rest
/// taken from the design's own drawing puts an over-long linker step at its own rest, so
/// a rest-relative band cannot see the population this ceiling exists to bound.
pub const SS_LINKER_STEP_UPPER_NM: f64 = 0.862;

/// Longest step between two PAIRED nucleotides in the deposits, nm.
///
/// PDB 7PTL; PDB 7PTQ reaches 0.908 nm, and the two 99th percentiles are 0.881 and 0.940
/// nm. A relaxed helical step beyond this is longer than any duplex step either deposit
/// adopts — the model stretching a base-pair step rather than bending the helix — and is
/// counted as such in the relaxation report.
pub const DEPOSIT_HELICAL_STEP_MAX_NM: f64 = 1.016;

/// Backbone steps shorter than this (nm) in the input are degenerate.
///
/// A degenerate step becomes a zero-rest-length spring with a `1/d` singularity at `d = 0`; the solver can converge silently with a large local gradient.
pub const DEGENERATE_STEP_NM: f64 = 0.05;

/// Rest length (nm) substituted for a degenerate backbone step: the A-form
/// phosphodiester O3'-P distance.
pub const BACKBONE_REST_NM: f64 = 0.16;

/// Formed kissing-loop base-pair distance, nm.
pub const KL_TARGET_NM: f64 = 1.0222;

// `K_BACKBONE` and `EI_STRAND` are fitted values; do not adjust independently.

/// Kissing-loop spring constant, pN/nm.
///
/// A geometric restraint, not energy-derived - do not read as a physical pull force; see [`K_KL_ENERGY_DERIVED`] for that.
pub const K_KL_PHYSICAL: f64 = 3.0e4;

/// The energy-derived kissing-loop stiffness, pN/nm, kept only for reference.
/// Not the value used by the model.
pub const K_KL_ENERGY_DERIVED: f64 = 30.0;

/// Base-pair rung and cross-diagonal stiffness, pN/nm.
///
/// Deliberately above [`K_BACKBONE`] so stacks bend rather than telescope; do not lower without separate validation.
pub const K_STACK: f64 = 3.0e5;
/// Backbone and crossover stiffness, pN/nm.
pub const K_BACKBONE: f64 = 2.631e3;
/// Effective duplex bending rigidity, pN*nm^2.
///
/// ~15x [`EI_SSRNA`]; must not be applied to unpaired nucleotides - that's a category error.
pub const EI_STRAND: f64 = 126.62;
/// Bending rigidity of unpaired RNA, pN*nm^2 (`EI = Lp*kT`, `Lp ~ 1.5 nm`, `kT = 4.28 pN*nm`).
///
/// Must not be replaced by [`EI_STRAND`] (duplex, ~15x stiffer) for ssRNA hinges.
pub const EI_SSRNA: f64 = 1.5 * 4.28;

/// Stiffness of the bend-sensitive stack diagonal (`i+1 -> j`), pN/nm.
///
/// Not applied to `diagonalT`: twist is a zero-energy mode of this truss, so stiffening it does nothing - twist needs an explicit term.
pub const K_DIAGONAL_BEND_UNSOFTENED: f64 = 919.0;

/// Shortest kissing loop that gets a closing restraint, base pairs.
pub const MIN_BP: usize = 6;
/// `curl_scale` from `configs/adopted.toml`: curl softening applied to bending
/// stiffness, tuned with [`K_DIAGONAL_BEND`] and [`K_STACK_SCALE`] against
/// deposited structures.
pub const CURL_SCALE: f64 = 0.1;
/// `curl_scale` the Python references were generated under.
pub const CURL_SCALE_LEGACY: f64 = 0.5;
/// `propeller_scale` from `configs/adopted.toml`: curl must outprice propeller,
/// not silence it.
pub const PROPELLER_SCALE: f64 = 0.25;
/// `k_diagonal_bend` from `configs/adopted.toml`, pN/nm: the bend-sensitive
/// diagonal stiffness, tuned against deposited structures together with
/// [`CURL_SCALE`] and [`K_STACK_SCALE`]. Applies to the diagonal edges only;
/// loop closure is insensitive to it.
pub const K_DIAGONAL_BEND: f64 = 8065.0;
/// `k_diagonal_bend` the Python references were generated under: the
/// measured/fitted [`K_DIAGONAL_BEND_UNSOFTENED`] halved ("bending at 50%").
pub const K_DIAGONAL_BEND_LEGACY: f64 = 459.5;
/// `k_stack_scale` from `configs/adopted.toml`: the truss rescale applied to
/// edges built at [`K_STACK`], tuned against deposited structures together
/// with [`K_DIAGONAL_BEND`] and [`CURL_SCALE`].
pub const K_STACK_SCALE: f64 = 0.25;
/// `k_stack_scale` the Python references were generated under.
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

/// Convert a bending rigidity `EI` (pN*nm^2) to the internal `k_bend`.
///
/// Divides by `OXU_TO_NM` to match the continuum form (`l` in nm) to the internal energy form (`l` in oxDNA units).
#[must_use]
pub fn kappa_from_ei(ei_pn_nm2: f64) -> f64 {
    ei_pn_nm2 / OXU_TO_NM
}
