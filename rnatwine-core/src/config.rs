//! Run configuration: TOML schema with `[run]`, `[flags]`, `[constants]` sections.
//! Unknown keys anywhere are errors; an unrecognised flag is a hard error, not a silent no-op.
//!
//! A flag is written in three adjacent places and nowhere else: its [`Flags`]
//! field, its [`Default`] line, and its [`FLAGS`] table entry.
//!
//! Long-form notes: docs/config.md

use std::collections::BTreeMap;
use std::path::Path;

use crate::error::{Error, Result};

/// The sections a config may declare. Anything else raises.
pub const SECTIONS: [&str; 5] = ["run", "flags", "constants", "assembly", "loops"];

/// The `[run]` block: what to fold and where to put it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunSection {
    /// Path to the design registry.
    pub designs: Option<String>,
    /// Output directory.
    pub out: Option<String>,
    /// Trials per design. 1 means single-start.
    pub trials: Option<i64>,
    /// Worker processes.
    pub workers: Option<i64>,
}

/// How the PDB exporter closes a crossover linkage.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CrossoverUnit {
    /// Refit the two flanking sugar-phosphates under the deposit backbone prior, with the
    /// phosphate rotation as the fallback (`rnatwine-pdb`, `crossover_unit`).
    #[default]
    Deposit,
    /// The legacy phosphate rotation alone.
    Rotate,
}

impl CrossoverUnit {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["deposit", "rotate"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Deposit => Self::NAMES[0],
            Self::Rotate => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "deposit" => Ok(Self::Deposit),
            "rotate" => Ok(Self::Rotate),
            other => Err(Error::Inconsistent(format!(
                "crossover_unit = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// How the PDB exporter fits a helical stack that is longer than one arc.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StackFitMode {
    /// Split on equal turning and fit the pieces as one chained body, with the
    /// bend continuous and bounded only by arc geometry (`rnatwine-pdb`,
    /// `place::stack_chain`).
    #[default]
    Chained,
    /// The legacy split into equal-length pieces, each fitted independently on
    /// the bend/phase grid (`rnatwine-pdb`, `place::stack_atoms`).
    Grid,
    /// Walk the stack's own smoothed coarse helical axis, placing one base pair
    /// per step from the local tangent and the coarse rung azimuth
    /// (`rnatwine-pdb`, `propagate::stack_propagate`). No pieces, so no joins
    /// and no bend bound. Steps at the ideal A-form rise, so a coarse trace whose
    /// arc length disagrees pays in terminal drift.
    Propagated,
    /// The same walk, but each base pair is placed at its OWN axial position on
    /// the smoothed axis instead of at a multiple of the A-form rise. Drift is
    /// zero by construction and the arc-length mismatch appears as backbone
    /// strain for the closure pass instead.
    PropagatedTrace,
    /// Fit each stack BOTH ways — `PropagatedTrace` and `Chained` — and take the
    /// walk exactly where the chained fit could not represent the stack: it broke
    /// into more than one rigid body, held a piece at the bend bound, or did not
    /// converge (`rnatwine-pdb`, `export::pick_stack_fit`). Elsewhere the chain is
    /// kept, as the closer fit to the coarse sites. Decided per stack from geometry.
    Select,
}

impl StackFitMode {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 5] =
        ["chained", "grid", "propagated", "propagated_trace", "select"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Chained => Self::NAMES[0],
            Self::Grid => Self::NAMES[1],
            Self::Propagated => Self::NAMES[2],
            Self::PropagatedTrace => Self::NAMES[3],
            Self::Select => Self::NAMES[4],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "chained" => Ok(Self::Chained),
            "grid" => Ok(Self::Grid),
            "propagated" => Ok(Self::Propagated),
            "propagated_trace" => Ok(Self::PropagatedTrace),
            "select" => Ok(Self::Select),
            other => Err(Error::Inconsistent(format!(
                "stack_fit = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// The rule for a declared loop's role when neither the run nor the design names one;
/// see [`crate::model::loop_roles`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoopRoleDefault {
    /// Close a loop whose halves are drawn within `CLOSE_LOOP_NM`; make one drawn farther apart
    /// a join when the run's assembly joins it across copies; leave any other undecided, and
    /// refuse to solve until it has a role.
    Ask,
    /// Open a loop whose halves are drawn more than `OPEN_LOOP_NM` apart; close the rest.
    Drawn,
    /// Close every declared loop.
    Close,
}

impl LoopRoleDefault {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 3] = ["ask", "drawn", "close"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ask => Self::NAMES[0],
            Self::Drawn => Self::NAMES[1],
            Self::Close => Self::NAMES[2],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "ask" => Ok(Self::Ask),
            "drawn" => Ok(Self::Drawn),
            "close" => Ok(Self::Close),
            other => Err(Error::Inconsistent(format!(
                "loop_roles_default = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// Which assemblies solve every stacking state of the four-way junctions next to their joined
/// sites (`session::solve_junction_states`); see [`crate::model::junction_state`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JunctionStates {
    /// Never: every junction keeps its drawn stacking.
    Off,
    /// Two-copy assemblies only.
    Dimers,
    /// Every assembly of two or more copies that is not a lattice.
    All,
}

impl JunctionStates {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 3] = ["off", "dimers", "all"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Off => Self::NAMES[0],
            Self::Dimers => Self::NAMES[1],
            Self::All => Self::NAMES[2],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "off" => Ok(Self::Off),
            "dimers" => Ok(Self::Dimers),
            "all" => Ok(Self::All),
            other => Err(Error::Inconsistent(format!(
                "assembly_junction_states = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }

    /// Whether an assembly of `copies` copies solves its junction states.
    #[must_use]
    pub fn applies(self, copies: usize) -> bool {
        match self {
            Self::Off => false,
            Self::Dimers => copies == 2,
            Self::All => copies >= 2,
        }
    }
}

/// The adopted flag set. A field's name doubles as its `[flags]` TOML key.
#[derive(Debug, Clone, PartialEq)]
pub struct Flags {
    /// Rigid-body decomposition floor, bp. Also the capsule term's floor.
    pub min_bp: usize,
    /// Point-repulsion stiffness. Reaches the capsule term and the steric contact rule (`solve::steric`).
    pub k_rep: f64,
    /// Volumetric helix exclusion.
    pub capsules: bool,
    /// Along one coaxial chain or helix, exempt from repelling only capsules within
    /// [`crate::solve::capsule::CHAIN_OVERLAP_STEPS`] stacking steps of each other, so a chain
    /// cannot fold back through itself. Adopted (on); the legacy set exempts a whole chain.
    pub capsule_chain_local: bool,
    /// KL coaxial-alignment restraint.
    pub kl_coaxial: bool,
    /// Per-step twist penalty.
    pub twist_term: bool,
    /// Hold the twist penalty harmonic only inside the deposit twist band, stiffening
    /// smoothly beyond it to the cost of unpairing. Needs `twist_term`.
    pub twist_band: bool,
    /// Axis-curvature harmonic plus wall.
    pub curvature_wall: bool,
    /// The scale the curvature rate is read at: `Coherent` is the window's net axis
    /// turn per step, `PerStep` the turn across a single step.
    pub curvature_scale: crate::solve::curvature::CurvScale,
    /// KL relative-pose restraint (register + pose).
    pub kl_register: bool,
    /// Intra-half rigid cages on every KL half.
    pub kl_half_rigid: bool,
    /// Crossover azimuth restraint.
    pub curl_term: bool,
    /// Crossover propeller restraint.
    pub propeller_term: bool,
    /// Read each propeller record's shaft from the current coordinates, so the term is
    /// invariant under a rigid motion (`solve::propeller::PropellerTerm::live_shaft`).
    pub propeller_live_shaft: bool,
    /// Bend-diagonal stiffness override, pN/nm. `None` leaves the builder's value.
    pub k_diagonal_bend: Option<f64>,
    /// Natural-crossover-angle restraint.
    pub crossover_natural: bool,
    /// Use the zero-energy band rather than a single-valued harmonic.
    pub crossover_band: bool,
    /// Truss rescale factor applied to edges already at `K_STACK`.
    pub k_stack_scale: f64,
    /// Seam cross-braces for pairs that stack geometrically but not in register.
    pub seam_braces: bool,
    /// Stem braces on formed KLs.
    pub kl_stem_braces: bool,
    /// The KL fixture cage.
    pub kl_fixture: bool,
    /// Leave each KL unit's genuinely unpaired flank member out of the cages.
    pub kl_release_flank: bool,
    /// Balance the bend across each rigid KL.
    pub kl_bend_balance: bool,
    /// A:A bulge rungs at the stem/KL boundary.
    pub bulge_pairs: bool,
    /// Retarget bulge-flanking backbone rests to the measured library lengths.
    pub bulge_rest: bool,
    /// Retarget over-long crossover backbone steps.
    pub crossover_rest: bool,
    /// What a retargeted crossover step rests on, and the gate it must pass.
    pub crossover_rest_target: crate::model::build::CrossoverRestTarget,
    /// Split a curvature stack at every design-declared bulge, nick or junction rather
    /// than merging the two runs a coaxial seam joins.
    pub segment_split_declared: bool,
    /// Where crossover edges rest and how they are found; `Deposit` is the adopted one.
    /// `Inferred` is the legacy span classifier and the design's own inferred length.
    pub crossover_rest_source: crate::io::elastic_build::CrossoverRestSource,
    /// Where a base pair's rung and two cross-diagonals rest: `Built` at their built
    /// lengths, `Aform` on the ideal A-form duplex whatever the build drew.
    pub duplex_rest_source: crate::io::elastic_build::DuplexRestSource,
    /// Hold a declared motif with no template at its own exported geometry.
    pub motif_lock: bool,
    /// Widen `motif_lock` to declared motifs that declare no pairing of their own.
    pub motif_lock_unpaired: bool,
    /// Refuse a declared motif's cage when the export's own coordinates for it are not
    /// physical, rather than holding the defect faithfully.
    pub motif_lock_validate: bool,
    /// Hold every library aptamer a design carries at its reference deposit's geometry.
    pub aptamer_motif: bool,
    /// Respace unpaired runs holding a zero-length drawn covalent step. ON by default.
    pub degenerate_step_repair: bool,
    /// Move a cell pyFuRNAce drew between carried cells onto the carried nucleotides it
    /// joins. ON by default; inert for a design with no carried cells.
    pub seat_drawn_cells: bool,
    /// Rest the members of a base-pair step that straddles a caged motif's boundary on
    /// the ideal A-form duplex, which neither the cage nor the stack machinery does.
    pub motif_boundary_brace: bool,
    /// Give each caged motif a steric envelope of its own, at a radius its own declared
    /// geometry sets.
    pub motif_capsule: bool,
    /// How the PDB exporter closes a crossover linkage: `Deposit` refits the two
    /// flanking sugar-phosphates under the deposit backbone prior; `Rotate` is the
    /// legacy phosphate rotation alone.
    pub crossover_unit: CrossoverUnit,
    /// How the PDB exporter fits a stack longer than one arc: `Chained` splits on
    /// equal turning and fits the pieces as one continuous body; `Grid` is the
    /// legacy equal-length split with each piece fitted independently.
    pub stack_fit: StackFitMode,
    /// Second-difference smoothing weight on the coarse helical axis the
    /// `propagated` stack fit walks. Dimensionless; 0 walks the raw recovered
    /// axis. Inert under the other two fits.
    pub stack_axis_smooth: f64,
    /// Let an exporter stack span a design-coaxial seam, so a helical run the
    /// design stacks end to end is placed as ONE stack. Reads the same seam test
    /// the coarse model uses; the coarse segment definition is untouched. OFF by
    /// default — it trades the coaxial-seam defect class for a larger crossover
    /// one; see the flag's note.
    pub export_seam_span: bool,
    /// Open heavy-atom overlaps in the exported structure by minimizing a restrained
    /// atomistic objective after placement and closure. Exporter-only: no coarse term,
    /// constant or rest is touched and `relax` is unaffected. ON by default; see the
    /// flag's note for what the objective holds fixed.
    pub steric_relief: bool,
    /// Place a template half-unit at every declared alpha-kissing-loop connector instead
    /// of leaving its bulge to the generic linker. Exporter-only: no coarse term,
    /// constant or rest is touched and `relax` is unaffected. Adopted (on); see the
    /// flag's note for the template's authority and what its placement assumes.
    pub akl_unit: bool,
    /// Rest the loop-to-stem welds on a FORMED pose, not the compressed layout.
    /// Rest lengths only — no coordinate is moved.
    pub kl_formed_rest: bool,
    /// Multiplier on the KL DIAGONAL edge stiffnesses. `None` or `1.0` is off.
    /// Applied last, after assembly: applying it earlier would collide with
    /// `K_KL_PHYSICAL` and understate the result by an order of magnitude.
    pub kl_diag_scale: Option<f64>,
    /// Coaxial-chain bracing across stack boundaries.
    /// **Accepted only as `false`**: the term is unimplemented, so `true` is refused by name.
    pub coax_chain: bool,

    /// Long-brace scale for the KL stem braces.
    pub brace_long_scale: f64,
    /// Capsule radius, nm. `None` uses `HELIX_RADIUS_NM`.
    pub capsule_radius_nm: Option<f64>,
    /// Point-repulsion mode. Only `"quadratic"` is in scope, and the term it
    /// configures is not on `case.model` at all (docs/term_reference.md).
    pub contact_mode: String,
    /// Crossover-restraint scale.
    pub crossover_scale: f64,
    /// Scale on the crossover, propeller and curl restraints on a clasp's stems during the
    /// fold (`model::clasp`); 1 leaves them as they are.
    pub clasp_scale: f64,
    /// After the fold, restore the clasp stems' full stiffness and relax again from there.
    pub clasp_retighten: bool,
    /// Whether a loop joined to another copy of an `[assembly]` counts as a clasp, its stems
    /// softened by `clasp_scale`. OFF by default: only loops that close within a copy do.
    pub clasp_joins: bool,
    /// Loop keys, comma-separated, whose clasp closes in the other of its two isomers
    /// (`model::clasp`); empty for every clasp as drawn.
    pub clasp_isomer_other: String,
    /// Onset of the axis-bend term's progressive stiffening, degrees per step; 0 keeps it
    /// harmonic.
    pub axis_bend_onset_deg: f64,
    /// After the relax, relax again from its result as a final crossover stage: the crossover
    /// bend on, the propeller rested `xo_propeller_offset_deg` off the drawing at
    /// `xo_propeller_scale`, the domain-bend drive off.
    pub xo_stage: bool,
    /// This relax is the final crossover stage itself (what `xo_stage` runs second; set it on
    /// a relax `--start`ed from a relaxed result to run that stage alone).
    pub xo_final: bool,
    /// Stiffness of the crossover bend (`solve::xobend`) in the final stage, per rad^2.
    pub xo_bend_k: f64,
    /// Natural junctions (`solve::natural`): a crossover junction at a multi-way loop of three
    /// or more stems with an unpaired nucleotide takes no crossover angle, propeller, curl or
    /// crossover-bend record.
    pub natural_junction: bool,
    /// Factor on the bend stiffness of every true nick: the bending triples a coaxial seam adds
    /// on the strand that breaks there (`model::stacking::seam_bend_triples`), where that
    /// strand's backbone is cut (a strand terminus on at least one side), at a design's own
    /// nicks and at the nicks of duplex joins between copies alike. Crossover exits keep the
    /// helix's stiffness. 1 is the helix's own.
    pub nick_bend_scale: f64,
    /// Offset added to every propeller record's drawn rest in the final stage, degrees.
    pub xo_propeller_offset_deg: f64,
    /// `propeller_scale` in the final stage.
    pub xo_propeller_scale: f64,
    /// Relaxes from a perturbed start when the final relax stalls, at most this many.
    pub stall_kicks: usize,
    /// Standard deviation of each site's displacement in a stall kick, nm.
    pub stall_kick_nm: f64,
    /// Continue a stalled final relax with curl's exact gradient, before any stall kick. Acts
    /// only under `curl_frozen_axis`: otherwise the gradient already is the exact one.
    pub curl_polish: bool,
    /// Curl's gradient as the Python computed it: the axis frozen per evaluation and the four
    /// flanking nucleotides differenced, an approximation of the energy's derivative. Opt-in
    /// only, off in every shipped set, the legacy one included: one consistent gradient serves
    /// every flag set (2026-10-17).
    pub curl_frozen_axis: bool,
    /// From a supplied start shape, skip the start-up stages and run the final relax on the
    /// assembled model at once. Inert when the relax starts from the drawing.
    pub quick_start: bool,
    /// Conformers of a junction-state search solved at once; 0 chooses from the model's size
    /// and the machine's cores (`session::conformer_workers`).
    pub junction_state_workers: usize,
    /// A conformer whose energy at the end of the rigid-body drive exceeds this many times the
    /// lowest there (among it and the conformers before it) is abandoned; 0 solves every one.
    pub junction_state_cut: f64,
    /// Curl scale.
    pub curl_scale: f64,
    /// Bend-balance stiffness.
    pub kl_bend_balance_k: f64,
    /// Stems included either side of a KL by the coaxial restraint.
    pub kl_coaxial_n_stem: usize,
    /// KL coaxial scale.
    pub kl_coaxial_scale: f64,
    /// Restrain the KL stems' helix AXES at the deposits' angle instead of the centroid
    /// angle at the design's own. ON by default.
    pub kl_coax_axis: bool,
    /// Fixture stiffness. `None` uses `KL_FIXTURE_K`.
    pub kl_fixture_k: Option<f64>,
    /// Cage every half, not only the open ones.
    pub kl_half_all: bool,
    /// Half-cage stiffness.
    pub kl_half_k: f64,
    /// Register-term scale.
    pub kl_register_scale: f64,
    /// Pose-term scale.
    pub kl_pose_scale: f64,
    /// Stem-brace stiffness. `None` uses `KL_STEM_K`.
    pub kl_stem_k: Option<f64>,
    /// Iteration cap on the plain route.
    pub plain_maxiter: usize,
    /// Propeller scale.
    pub propeller_scale: f64,
    /// Twist scale.
    pub twist_scale: f64,
    /// Undertwist multiplier.
    pub twist_under_penalty: f64,
    /// Which chord the twist observable rotates about; `OneTurn` is the adopted one.
    pub twist_axis: crate::solve::twist::TwistAxis,
    /// Sibling design's `.dat`, for a design with no formed loop of its own.
    pub reference_dat: Option<String>,
    /// The sibling's `.txt`.
    pub reference_txt: Option<String>,
    /// Which KL template family to build; `Motif` is the adopted one.
    /// Every family changes the result, so a departure must be set explicitly.
    pub kl_template_source: crate::model::build::TemplateChoice,
    /// Extend the motif cage to each abutting stem's two terminal base pairs. ON by default.
    /// Legal only with `kl_template_source = "motif"` and without `kl_formed_rest`; a config
    /// that departs from either must also set `kl_weld_motif = false`.
    pub kl_weld_motif: bool,
    /// Which geometry the six-pair KL motif reads (`model::kl_library::KlTemplate`): `tilted`
    /// (the default; the loop and flanks on the import's bead footing, each stem's two welded
    /// pairs the model's A-form unit at 7PTQ's measured tilt, azimuth and roll) or `deposit`
    /// (every site through the C1' -> COM footing map; the legacy value). Inert without
    /// `kl_template_source = "motif"`.
    pub kl_template: crate::model::kl_library::KlTemplate,
    /// Score, cage and weld every loop the dot-bracket classifies as a branched kissing
    /// loop against the deposited bKL motif (PDB 8TVZ) instead of the KL motif. ON by
    /// default; legal only with `kl_template_source = "motif"`.
    pub kl_bkl_motif: bool,
    /// Choose the motif of a loop the four-pair entry covers by where its halves sit, not by
    /// its length (`model::kl_library::select`): a loop no four-pair family fits is refused.
    /// ON by default; off chooses by length.
    pub kl_context_select: bool,
    /// The pRNA hand-in-hand motif (`model::hih_motif`, PDB 7JQQ) in the four-pair family: a
    /// bulge strand kissing a hairpin loop is caged, registered and tested on it, and the
    /// import reads such a crossing as a loop. ON by default; off leaves the family out.
    pub kl_hih_motif: bool,
    /// Kissing-loop families declared per loop or site key, `KEY:FAMILY` comma-separated
    /// (`model::kl_library::parse_declarations`). Empty by default.
    pub kl_family: String,
    /// Stiffness continuation on the motif cage when a caged loop is built farther than
    /// `solve::cageramp::CAGE_RAMP_TRIGGER_NM` from a cage rest. ON by default; a design
    /// with no such loop is untouched by it.
    pub kl_cage_ramp: bool,
    /// For an `[assembly]` of more than one copy, run each stage of that ramp to its solver
    /// termination rather than `solve::cageramp::CAGE_RAMP_STAGE_MAXITER` iterations. ON by
    /// default; a single copy keeps the capped stages either way.
    pub kl_cage_ramp_converge: bool,
    /// Covalent wall on every backbone-class stretch edge: harmonic inside the deposit
    /// step envelope around rest, a steep C1 wall beyond it. ON by default.
    pub backbone_wall: bool,
    /// Two helical segments the design stacks end to end (a design-coaxial seam) get the
    /// stack step across the seam: both diagonals, the bending triples the chain lacks,
    /// and the one-turn twist restraint. ON by default.
    pub coaxial_seam_stack: bool,
    /// Extend the motif weld cage to the unpaired flank nucleotides between loop and
    /// stems, and rest every covalent step between two motif sites on the motif distance.
    /// ON by default; extends `kl_weld_motif` and does nothing without it.
    pub kl_flank_motif: bool,
    /// Two-sided harmonic on per-step helix-axis curvature about the BUILT curvature,
    /// calibrated to dsRNA's bending persistence length. ON by default, together with
    /// `crossover_uncapped`; the two qualify as a pair and not individually. Attaching it
    /// also splits every stack at its register breaks.
    pub axis_bend: bool,
    /// Soften the stretch spring of a backbone step whose BOTH endpoints are unpaired and
    /// give it an absolute length ceiling instead of a rest-relative band. OFF by default.
    pub ss_linker_free: bool,
    /// Drop the crossover angle term's saturation cap, leaving a pure quadratic outside
    /// the flat-bottom band. ON by default, together with `axis_bend`; never reaches the
    /// KL coaxial instance.
    pub crossover_uncapped: bool,

    /// Drive the fold from a STAGED rigid-body solve before every continuation: stacks
    /// grouped into domains, unpaired nucleotides bound to the domain their backbone
    /// reaches, and the cage stiffness walked through a schedule. OFF by default.
    pub rigid_stage: bool,
    /// Iteration budget of ONE stage of that drive. Refused at 0.
    pub rigid_stage_maxiter: usize,
    /// Which cage schedule the drive walks.
    pub rigid_stage_schedule: crate::solve::rigid::StageSchedule,

    /// Drive the fold from a DOMAIN-BEND solve before every continuation: six parameters
    /// per domain, two of stack bend per helix, three per loose unpaired nucleotide, with
    /// the cage stiffness walked through the upstream kissing-loop ramp. ON by default.
    pub dom_bend: bool,
    /// Iteration budget of ONE stage of that drive. Refused at 0.
    pub dom_bend_maxiter: usize,
    /// Which cage schedule the domain-bend drive walks. Defaults to the upstream
    /// kissing-loop ramp, which is the measured choice on this model.
    pub dom_bend_schedule: crate::solve::rigid::StageSchedule,
    /// Solve each reduced stage in per-parameter length scales rather than raw radians and
    /// nm. ON by default.
    pub dom_bend_precondition: bool,
    /// Exit a stage of that drive when its energy drop per iteration falls below this
    /// fraction of the rate the stage opened at. `0` runs every stage to its solver
    /// termination or its cap.
    pub dom_bend_stage_stall: f64,
    /// Give every copy of an `[assembly]` its own rigid domain in that drive, on top of
    /// the per-stack domains. OFF by default; inert for a single copy either way.
    pub dom_bend_copy_domain: bool,

    /// Solve one free copy, its joined sites unrestrained, for an assembly's per-copy strain
    /// figure (`E_N / N` against `E_1`). Nothing is placed from it; off skips the solve.
    pub assembly_strain_report: bool,
    /// Build the strain's one-copy references without the kissing-loop braces of their joined
    /// sites (`kl_fixture`, `kl_stem_braces`, `kl_half_rigid`), which the assembly's copies do
    /// not carry. ON by default; off braces them at the drawn distances, as before.
    pub assembly_strain_unbraced: bool,
    /// After the relax, open each closed kissing loop in a warm re-relax and leave it open when
    /// that releases more elastic energy than the loop's free energy (`kl_break`). OFF by
    /// default.
    pub kl_break_test: bool,
    /// Test each copy's loops on its own rather than a loop in every copy of an exactly
    /// symmetric assembly at once; the re-relaxes then run without the symmetry. OFF by default.
    pub kl_break_per_copy: bool,
    /// The scale on `|dG|` a loop's release must exceed to break
    /// ([`crate::analysis::kl_break::KL_BREAK_DG_SCALE`]).
    pub kl_break_dg_scale: f64,
    /// The role of a declared loop that neither the run's `[loops]` nor the design's saved
    /// roles name: `Ask` closes loops drawn as close as the clasp, joins the loops the run's
    /// assembly joins and asks for the rest; `Drawn` opens loops drawn wide apart; `Close`
    /// closes every loop.
    pub loop_roles_default: LoopRoleDefault,
    /// Start a single ring of three or more copies from the ring construction about the
    /// design's own smallest principal axis instead of the walk's seated poses. ON by
    /// default; inert for a single copy, a dimer, any other join graph and a lattice.
    pub assembly_expand: bool,
    /// Start a single ring of three or more copies joined alike on a flat belt about the join
    /// fit's screw axis (`model::assembly::belt_poses`): copy k is copy 0 turned k * 360 / n
    /// degrees about that axis with no rise. The build and its rests stay the join fit's;
    /// `assembly_expand`'s ring step is then not applied.
    pub assembly_belt: bool,
    /// The belt's radius, nm (copy 0's centroid from the axis); `None` keeps the join fit's,
    /// or the chord radius under `assembly_belt_chord`.
    pub assembly_belt_radius_nm: Option<f64>,
    /// Put the belt at the radius that keeps the join fit's copy-to-copy chord at the ring's
    /// size (`model::assembly::chord_radius_nm`) instead of the fit's own radius, when the
    /// belt starts alone. The ring-start search relaxes this start whatever the flag says.
    pub assembly_belt_chord: bool,
    /// Whether a join may name a half-declared loop whose own sequence is palindromic.
    ///
    /// Such a loop needs no partner declared: its reverse half IS its own sequence, so the
    /// join pairs the complementary core against the same core on another copy. Without it
    /// those joins are refused.
    pub assembly_palindromic_sites: bool,
    /// FORCE the plain A-form duplex register on every synthesised join. Off by default:
    /// the register is then chosen by arm type (an inverted palindromic cap - shorter
    /// flank 5' - takes the duplex; a coaxial 180 cap and a unique couple take the
    /// library entry for their length).
    pub assembly_join_duplex: bool,
    /// Stack each duplex join between copies (on the plain duplex register, or through
    /// palindromic sites declared on the A-form family) across its two nicks, as the same duplex drawn in one design is
    /// ([`crate::pipeline::JointStack`]). Adopted (C.G., 2026-10-16: one model, every inter-copy
    /// duplex join stacks across its nicks); off under the legacy flags.
    pub assembly_join_stack: bool,
    /// Place each copy by EVERY join it has with copies already placed, all of them in one
    /// rigid fit, instead of only the joins to the copy the walk reached it from and only
    /// while they agree within one rung.
    pub assembly_place_all_joins: bool,
    /// Place a dimer joined to itself through one loop both ways FACING
    /// (`model::assembly::facing_site`): the copies on the axis perpendicular to the loop's
    /// halves, each half toward the other copy's complementary half.
    pub assembly_facing: bool,
    /// The facing placement's offset between the copies' loops, nm; `None` relaxes from each
    /// of `model::assembly::FACING_OFFSETS_NM` and keeps the lowest final energy.
    pub assembly_facing_offset_nm: Option<f64>,
    /// Solve an assembly as an exact ring (`solve::symmetry`): copy 0's coordinates are the
    /// variables and copy `k` is copy 0 turned `k * 360 / copies` degrees about one axis,
    /// fitted to the start. Every solve of an assembly's fold. An assembly whose joins do not
    /// map onto themselves under the turn, or a lattice, is solved without it and the report
    /// says why. A single copy, and an assembly's one-copy reference solve, are unaffected.
    pub assembly_symmetric: bool,
    /// Which assemblies solve every stacking state of the four-way junctions next to their
    /// joined sites and keep the lowest energy (`model::junction_state`).
    pub assembly_junction_states: JunctionStates,

    /// Relax over per-stack rigid-plus-bend coordinates between the reduced pre-solves and
    /// every continuation: eight parameters per helical stack, three per unpaired
    /// nucleotide.
    pub bend_polish: bool,
    /// Iteration budget of that stage. Refused at 0.
    pub bend_polish_maxiter: usize,
}

impl Default for Flags {
    /// The adopted-path effective values before any config is applied.
    fn default() -> Self {
        Self {
            min_bp: 6,
            // `fold`'s 6000.0 wins over `build_solve_model`'s None.
            k_rep: 6000.0,
            capsules: true,
            // Adopted 2026-09-29: a whole-chain exemption let a coaxial stack fold back
            // through itself at a one-pair step, where no bending window reaches.
            capsule_chain_local: true,
            kl_coaxial: true,
            twist_term: true,
            // OFF by default: derived, but worsens designs with ladders (clashes, stretched helical
            // steps, a final relax that stalls). See docs/term_reference.md.
            twist_band: false,
            // OFF by default: the wall leaves some designs unconverged at ~1e6 pN*nm.
            // See docs/term_reference.md.
            curvature_wall: false,
            curvature_scale: crate::solve::curvature::CurvScale::Coherent,
            kl_register: true,
            kl_half_rigid: true,
            curl_term: true,
            propeller_term: true,
            propeller_live_shaft: true,
            k_diagonal_bend: None,
            crossover_natural: true,
            crossover_band: true,
            // `fold`'s plain route resolves None -> K_STACK_SCALE_DEFAULT (units::K_STACK_SCALE).
            k_stack_scale: crate::pipeline::K_STACK_SCALE_DEFAULT,
            seam_braces: true,
            kl_stem_braces: true,
            kl_fixture: true,
            kl_release_flank: false,
            kl_bend_balance: true,
            bulge_pairs: true,
            bulge_rest: true,
            crossover_rest: true,
            crossover_rest_target: crate::model::build::CrossoverRestTarget::Built,
            segment_split_declared: false,
            crossover_rest_source: crate::io::elastic_build::CrossoverRestSource::Deposit,
            duplex_rest_source: crate::io::elastic_build::DuplexRestSource::Aform,
            motif_lock: true,
            motif_lock_unpaired: false,
            // ON by default: a cage asserts the export's coordinates are the shape the design
            // means, and that has to be checked before it is acted on.
            motif_lock_validate: true,
            aptamer_motif: false,
            degenerate_step_repair: true,
            seat_drawn_cells: true,
            // OFF by default: it closes the boundary defect it targets but the final relax then
            // stalls. The cage fixes the motif's shape, not its pose, so the brace restrains the
            // boundary against a pose nothing can move; placing a caged motif as a rigid body onto
            // its boundary pairs would change this. See docs/physics.md.
            motif_boundary_brace: false,
            // OFF by default: the envelope prices overlap the clash count cannot see, but the term has
            // no continuation and the solve cannot relieve it from the built geometry (the final relax
            // stalls). A stiffness continuation on k_rep would change this. See docs/term_reference.md.
            motif_capsule: false,
            crossover_unit: CrossoverUnit::Deposit,
            stack_fit: StackFitMode::Chained,
            stack_axis_smooth: 4.0,
            export_seam_span: false,
            steric_relief: true,
            // Adopted 2026-09-29: without it every alpha-kissing-loop arm is a generic linker.
            // The template is a model rather than a deposit, and the report counts each
            // placement on a free arm as assumed; see the flag's note.
            akl_unit: true,
            // Term is OFF unless a config asks for it.
            kl_formed_rest: false,
            kl_diag_scale: None,
            coax_chain: false,

            brace_long_scale: 1.0,
            capsule_radius_nm: None,
            contact_mode: "quadratic".to_string(),
            crossover_scale: 8.0,
            clasp_scale: 0.01,
            clasp_retighten: false,
            clasp_joins: false,
            clasp_isomer_other: String::new(),
            axis_bend_onset_deg: 2.2,
            xo_stage: true,
            xo_final: false,
            xo_bend_k: crate::solve::xobend::XO_BEND_K,
            natural_junction: true,
            nick_bend_scale: 0.1,
            xo_propeller_offset_deg: crate::solve::xobend::XO_PROPELLER_OFFSET_DEG,
            xo_propeller_scale: crate::solve::xobend::XO_PROPELLER_SCALE,
            stall_kicks: 3,
            stall_kick_nm: 0.03,
            curl_polish: true,
            curl_frozen_axis: false,
            quick_start: false,
            junction_state_workers: 0,
            junction_state_cut: 3.0,
            curl_scale: crate::units::CURL_SCALE,
            kl_bend_balance_k: 8.0e4,
            kl_coaxial_n_stem: 6,
            kl_coaxial_scale: 6.0,
            kl_coax_axis: true,
            kl_fixture_k: None,
            kl_half_all: true,
            kl_half_k: 5.0e4,
            kl_register_scale: 8.0,
            kl_pose_scale: 2.0,
            kl_stem_k: None,
            plain_maxiter: 400_000,
            propeller_scale: crate::units::PROPELLER_SCALE,
            twist_scale: 1.0,
            twist_under_penalty: 1.0,
            twist_axis: crate::solve::twist::TwistAxis::OneTurn,
            reference_dat: None,
            reference_txt: None,
            // The deposited motif is the KL geometry authority: loop cage, weld cage,
            // register template and formed test all come from the same coordinates.
            kl_template_source: crate::model::build::TemplateChoice::Motif,
            kl_weld_motif: true,
            kl_template: crate::model::kl_library::KlTemplate::Tilted,
            kl_bkl_motif: true,
            kl_context_select: true,
            kl_hih_motif: true,
            kl_family: String::new(),
            kl_cage_ramp: true,
            kl_cage_ramp_converge: true,
            backbone_wall: true,
            coaxial_seam_stack: true,
            kl_flank_motif: true,
            // `axis_bend` and `crossover_uncapped` are adopted only as a PAIR: each alone worsens
            // the kinking metric; `ss_linker_free` is not adopted.
            axis_bend: true,
            ss_linker_free: false,
            crossover_uncapped: true,
            rigid_stage: false,
            rigid_stage_maxiter: crate::solve::rigid::RIGID_STAGE_MAXITER,
            rigid_stage_schedule: crate::solve::rigid::StageSchedule::Ramp,
            dom_bend: true,
            dom_bend_maxiter: crate::solve::dombend::DOM_BEND_MAXITER,
            dom_bend_schedule: crate::solve::rigid::StageSchedule::Ramp,
            dom_bend_precondition: true,
            dom_bend_stage_stall: crate::solve::dombend::DOM_BEND_STAGE_STALL,
            dom_bend_copy_domain: false,
            assembly_strain_report: true,
            assembly_strain_unbraced: true,
            kl_break_test: false,
            kl_break_per_copy: false,
            kl_break_dg_scale: crate::analysis::kl_break::KL_BREAK_DG_SCALE,
            loop_roles_default: LoopRoleDefault::Ask,
            assembly_expand: true,
            assembly_belt: true,
            assembly_belt_radius_nm: None,
            assembly_belt_chord: false,
            assembly_palindromic_sites: true,
            assembly_join_duplex: false,
            assembly_join_stack: true,
            assembly_place_all_joins: true,
            assembly_facing: true,
            assembly_facing_offset_nm: None,
            assembly_symmetric: true,
            assembly_junction_states: JunctionStates::Dimers,
            bend_polish: false,
            bend_polish_maxiter: crate::solve::dombend::BEND_POLISH_MAXITER,
        }
    }
}

impl Flags {
    /// The **adopted-path** flag set: [`Flags::default`] with `configs/adopted.toml`'s `[flags]` applied.
    /// Prefer [`Config::load`] on a real path; this is for tests that must not depend on a path outside the crate.
    #[must_use]
    pub fn adopted() -> Self {
        Self {
            kl_release_flank: true,
            // The three physics values tuned together against deposited structures.
            k_diagonal_bend: Some(crate::units::K_DIAGONAL_BEND),
            curl_scale: crate::units::CURL_SCALE,
            k_stack_scale: crate::units::K_STACK_SCALE,
            propeller_scale: crate::units::PROPELLER_SCALE,
            kl_bend_balance_k: crate::units::KL_BEND_BALANCE_K,
            ..Self::default()
        }
    }

    /// The flags of the final crossover stage `xo_stage` runs after the relax: these flags with
    /// `xo_final` on, `xo_stage` and the domain-bend drive off, and `propeller_scale` at
    /// `xo_propeller_scale`. `None` when `xo_stage` is off.
    #[must_use]
    pub fn final_stage(&self) -> Option<Self> {
        self.xo_stage.then(|| Self {
            xo_stage: false,
            xo_final: true,
            dom_bend: false,
            propeller_scale: self.xo_propeller_scale,
            ..self.clone()
        })
    }

    /// [`Flags::adopted`] under the legacy KL geometry, twist observable, crossover rest and
    /// physics values: `twist_axis = "midpoint"`, `kl_template_source = "coarse"`,
    /// `kl_weld_motif = false`, `kl_bkl_motif = false`, `kl_cage_ramp = false`,
    /// `crossover_rest_source = "inferred"`, `crossover_unit = "rotate"`,
    /// `stack_fit = "grid"`, `k_stack_scale = 1/30`, `k_diagonal_bend = 459.5`,
    /// `curl_scale = 0.5`, `backbone_wall = false`, `coaxial_seam_stack = false`,
    /// `kl_flank_motif = false`, `kl_coax_axis = false`, with the later terms off.
    ///
    /// Not the shipped default. Every value listed is pinned rather than inherited, so moving
    /// an adopted default cannot move it; a flag not listed takes the adopted default.
    #[must_use]
    pub fn legacy_python() -> Self {
        Self {
            // Pinned rather than inherited, like every value in this set.
            dom_bend: false,
            assembly_expand: false,
            assembly_belt: false,
            assembly_belt_radius_nm: None,
            assembly_belt_chord: false,
            assembly_palindromic_sites: false,
            assembly_join_duplex: false,
            assembly_join_stack: false,
            assembly_place_all_joins: false,
            assembly_facing: false,
            assembly_facing_offset_nm: None,
            assembly_symmetric: false,
            assembly_strain_report: true,
            kl_break_test: false,
            kl_break_per_copy: false,
            kl_break_dg_scale: crate::analysis::kl_break::KL_BREAK_DG_SCALE,
            loop_roles_default: LoopRoleDefault::Close,
            assembly_junction_states: JunctionStates::Off,
            clasp_scale: 1.0,
            clasp_retighten: false,
            clasp_joins: false,
            clasp_isomer_other: String::new(),
            axis_bend_onset_deg: 0.0,
            xo_stage: false,
            xo_final: false,
            xo_bend_k: crate::solve::xobend::XO_BEND_K,
            natural_junction: false,
            nick_bend_scale: 1.0,
            xo_propeller_offset_deg: crate::solve::xobend::XO_PROPELLER_OFFSET_DEG,
            xo_propeller_scale: crate::solve::xobend::XO_PROPELLER_SCALE,
            stall_kicks: 0,
            stall_kick_nm: 0.03,
            curl_polish: false,
            curl_frozen_axis: false,
            quick_start: false,
            twist_axis: crate::solve::twist::TwistAxis::Midpoint,
            kl_template_source: crate::model::build::TemplateChoice::Coarse,
            kl_weld_motif: false,
            kl_template: crate::model::kl_library::KlTemplate::Deposit,
            kl_bkl_motif: false,
            kl_family: String::new(),
            kl_cage_ramp: false,
            kl_cage_ramp_converge: false,
            crossover_rest_source: crate::io::elastic_build::CrossoverRestSource::Inferred,
            duplex_rest_source: crate::io::elastic_build::DuplexRestSource::Built,
            crossover_unit: CrossoverUnit::Rotate,
            stack_fit: StackFitMode::Grid,
            k_stack_scale: crate::units::K_STACK_SCALE_LEGACY,
            k_diagonal_bend: Some(crate::units::K_DIAGONAL_BEND_LEGACY),
            curl_scale: crate::units::CURL_SCALE_LEGACY,
            propeller_scale: crate::units::PROPELLER_SCALE_LEGACY,
            backbone_wall: false,
            coaxial_seam_stack: false,
            kl_flank_motif: false,
            steric_relief: false,
            akl_unit: false,
            capsule_chain_local: false,
            // The legacy KL coaxial restraint is the centroid angle. The axis form came in on
            // 2026-09-26 with its default on and, unpinned here, moved the legacy 3HT from its
            // recorded 96.101070 to 98.849294.
            kl_coax_axis: false,
            // Off: this geometry reads no design export, and the two cage-boundary flags read the
            // export's cages.
            motif_lock: false,
            motif_lock_validate: false,
            motif_boundary_brace: false,
            motif_capsule: false,
            axis_bend: false,
            crossover_uncapped: false,
            propeller_live_shaft: false,
            ..Self::adopted()
        }
    }
}

/// One flag's value, type-tagged. One variant per field shape in [`Flags`]:
/// the variant a flag's [`FlagSpec::get`] returns IS the declaration of its
/// type, and the reader, the writer and the panel all follow it.
#[derive(Debug, Clone, PartialEq)]
pub enum FlagValue {
    /// A boolean flag.
    Bool(bool),
    /// A scalar.
    Float(f64),
    /// A scalar that may defer to a compiled default.
    OptFloat(Option<f64>),
    /// A count.
    Uint(usize),
    /// A mode or family name.
    Text(String),
    /// An optional path. Renders as no key at all when unset.
    OptText(Option<String>),
}

impl std::fmt::Display for FlagValue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Bool(b) => write!(f, "{b}"),
            Self::Float(x) => write!(f, "{x:.6}"),
            Self::OptFloat(None) => write!(f, "default"),
            Self::OptFloat(Some(x)) => write!(f, "{x:.6}"),
            Self::Uint(i) => write!(f, "{i}"),
            Self::Text(s) => write!(f, "{s}"),
            Self::OptText(None) => write!(f, "none"),
            Self::OptText(Some(s)) => write!(f, "{s}"),
        }
    }
}

impl FlagValue {
    /// The variant, named for a type-error message.
    fn word(&self) -> &'static str {
        match self {
            Self::Bool(_) => "a boolean",
            Self::Float(_) | Self::OptFloat(_) => "a number",
            Self::Uint(_) => "an integer",
            Self::Text(_) | Self::OptText(_) => "a string",
        }
    }

    fn wrong(&self, want: &str) -> Error {
        Error::Inconsistent(format!("expected {want} flag value, got {}", self.word()))
    }

    /// # Errors
    /// [`Error::Inconsistent`] if this is not a [`FlagValue::Bool`].
    pub fn boolean(self) -> Result<bool> {
        match self {
            Self::Bool(b) => Ok(b),
            other => Err(other.wrong("a boolean")),
        }
    }

    /// # Errors
    /// [`Error::Inconsistent`] if this is not a [`FlagValue::Float`].
    pub fn float(self) -> Result<f64> {
        match self {
            Self::Float(x) => Ok(x),
            other => Err(other.wrong("a number")),
        }
    }

    /// # Errors
    /// [`Error::Inconsistent`] if this is not a [`FlagValue::OptFloat`].
    pub fn opt_float(self) -> Result<Option<f64>> {
        match self {
            Self::OptFloat(x) => Ok(x),
            other => Err(other.wrong("an optional number")),
        }
    }

    /// # Errors
    /// [`Error::Inconsistent`] if this is not a [`FlagValue::Uint`].
    pub fn uint(self) -> Result<usize> {
        match self {
            Self::Uint(n) => Ok(n),
            other => Err(other.wrong("an integer")),
        }
    }

    /// # Errors
    /// [`Error::Inconsistent`] if this is not a [`FlagValue::Text`].
    pub fn text(self) -> Result<String> {
        match self {
            Self::Text(s) => Ok(s),
            other => Err(other.wrong("a string")),
        }
    }

    /// # Errors
    /// [`Error::Inconsistent`] if this is not a [`FlagValue::OptText`].
    pub fn opt_text(self) -> Result<Option<String>> {
        match self {
            Self::OptText(s) => Ok(s),
            other => Err(other.wrong("an optional string")),
        }
    }

    /// Reads a TOML value as *this* value's variant, so a flag's type is
    /// written once — in its table entry's `get` — and the reader follows it.
    fn coerce(&self, key: &str, v: &toml::Value) -> Result<Self> {
        Ok(match self {
            Self::Bool(_) => Self::Bool(req_bool(key, v)?),
            Self::Float(_) => Self::Float(req_f64(key, v)?),
            Self::OptFloat(_) => Self::OptFloat(opt_f64(key, v)?),
            Self::Uint(_) => Self::Uint(req_usize(key, v)?),
            // An integer given for a text flag is its decimal string (a numeric loop key,
            // `--set clasp_isomer_other=1`); the flag's own setter still validates it.
            Self::Text(_) => match v {
                toml::Value::Integer(i) => Self::Text(i.to_string()),
                _ => Self::Text(req_str(key, v)?),
            },
            Self::OptText(_) => Self::OptText(Some(req_str(key, v)?)),
        })
    }

    /// The TOML rendering, or `None` when the key is omitted from the table
    /// entirely — which is how an unset reference path renders.
    fn to_toml(&self) -> Option<toml::Value> {
        #[allow(clippy::cast_possible_wrap)]
        Some(match self {
            Self::Bool(b) => toml::Value::Boolean(*b),
            Self::Float(x) => toml::Value::Float(*x),
            // `opt_f64` reads the string "none" for a `None`, so that is what
            // a `None` must render as.
            Self::OptFloat(None) => toml::Value::String("none".into()),
            Self::OptFloat(Some(x)) => toml::Value::Float(*x),
            Self::Uint(n) => toml::Value::Integer(*n as i64),
            Self::Text(s) => toml::Value::String(s.clone()),
            Self::OptText(None) => return None,
            Self::OptText(Some(s)) => toml::Value::String(s.clone()),
        })
    }
}

/// One flag, declared once: its TOML key, how to read and write it, and the
/// prose the panel shows.
///
/// [`FLAGS`] is the only place a flag's type and accessors are written. The
/// TOML reader, the TOML writer, the knob panel's getter and its setter all
/// go through these two function pointers, so a flag cannot parse without
/// serialising or be editable without round-tripping.
#[derive(Debug)]
pub struct FlagSpec {
    /// The [`Flags`] field name, which is also the TOML key.
    pub name: &'static str,
    /// Reads the field. The variant returned is the flag's declared type.
    pub get: fn(&Flags) -> FlagValue,
    /// Writes the field, applying whatever the reader would refuse.
    pub set: fn(&mut Flags, FlagValue) -> Result<()>,
    /// The term this flag feeds, named as it appears in the source. This is
    /// the tooltip's first line, and the claim most worth checking.
    pub help: &'static str,
    /// The rest of the tooltip: the hazard, the measurement, or the caveat.
    pub note: Option<&'static str>,
}

impl FlagSpec {
    /// [`FlagSpec::note`], or `""` where there is no caveat to give.
    #[must_use]
    pub fn note(&self) -> &'static str {
        self.note.unwrap_or("")
    }
}

/// Every in-scope flag, in [`Flags`] field order.
///
/// Sits beside the struct and its [`Default`] on purpose: those three lines
/// are all there is to write per flag, and keeping them adjacent is what makes
/// a flag greppable in one place.
pub static FLAGS: &[FlagSpec] = &[
    FlagSpec {
        name: "min_bp",
        get: |f| FlagValue::Uint(f.min_bp),
        set: |f, v| v.uint().map(|x| f.min_bp = x),
        help: "rigid-body decomposition floor; also CapsuleContact's floor",
        note: Some(
            "THE MOST DANGEROUS KNOB HERE. Raising it above a loop's own bp count SILENTLY \
             REMOVES that loop's closing restraint — build_case gates on \
             `loop.pairs.len() < min_bp` and files the loop under unrestrained_loops — while \
             analysis::report::check goes on grading it, because check iterates \
             case.kissing_loops unfiltered and never calls restrained_open_loops(). Past the \
             loop bp count the stretch term collapses and the solved energy drops by an order \
             of magnitude while the report still shows every loop with unchanged gaps: A LOW \
             ENERGY HERE MEANS THE RESTRAINTS ARE GONE, NOT THAT THE STRUCTURE IMPROVED. Also \
             rebuilds the case, so an A/B across it compares two topologies. It does not reach \
             the kissing-loop cage (whether a loop is restrained is decided by its \
             internal/external classification); the stack floor it does reach makes it the \
             widest-blast knob in this table.",
        ),
    },
    FlagSpec {
        name: "k_rep",
        get: |f| FlagValue::Float(f.k_rep),
        set: |f, v| v.float().map(|x| f.k_rep = x),
        help: "CapsuleContact cylinder stiffness — and nothing else on the solved model",
        note: Some(
            "This is NOT a general repulsion strength. It also feeds a point-repulsion term, \
             but that term is not attached to case.model, so the capsule cylinder is the ONLY \
             route by which this value reaches the solved energy. With capsules off it reaches \
             nothing at all. The standing 6000.0 is fold's default winning over \
             build_solve_model's None.",
        ),
    },
    FlagSpec {
        name: "capsules",
        get: |f| FlagValue::Bool(f.capsules),
        set: |f, v| v.boolean().map(|x| f.capsules = x),
        help: "solve::capsule::CapsuleContact — volumetric helix exclusion",
        note: Some(
            "THE ONLY STERIC TERM IN THE ADOPTED SOLVED ENERGY. Turning it off removes \
             exclusion entirely and the clash counts should rise. Uses pseudo-segments so a \
             traveling clasp, whose nucleotides are unpaired in the input, still has an \
             exclusion volume.",
        ),
    },
    FlagSpec {
        name: "capsule_chain_local",
        get: |f| FlagValue::Bool(f.capsule_chain_local),
        set: |f, v| v.boolean().map(|x| f.capsule_chain_local = x),
        help: "solve::capsule::chain_reach — along one coaxial chain, only capsules within \
               seven stacking steps of each other may overlap",
        note: Some(
            "ON in the adopted set since 2026-09-29 (off in the legacy set). Capsules on one \
             helix or one coaxial chain were exempt from repelling each other however far \
             apart along it they sat, so a stack whose seam no bending window reaches (a \
             one-pair step at a kinked junction) could fold back through itself. Now two of \
             its helix capsules are exempt only within seven stacking steps, one helix \
             diameter; strand and motif capsules keep the whole-chain exemption. Pairs \
             overlapping as drawn are floored at their drawn separation like every other, so \
             the built geometry carries no new energy.",
        ),
    },
    FlagSpec {
        name: "kl_coaxial",
        get: |f| FlagValue::Bool(f.kl_coaxial),
        set: |f, v| v.boolean().map(|x| f.kl_coaxial = x),
        help: "solve::coaxstack — KL coaxial-alignment restraint",
        note: Some(
            "The rest angle is MEASURED from the design's own already-formed loops, so it adds \
             about zero energy where the input is already right, and it is skipped entirely on \
             a design with no formed loop to calibrate from.",
        ),
    },
    FlagSpec {
        name: "twist_term",
        get: |f| FlagValue::Bool(f.twist_term),
        set: |f, v| v.boolean().map(|x| f.twist_term = x),
        help: "solve::twist — the per-step base-pair azimuth penalty",
        note: Some(
            "Load-bearing. An isolated n-bp stack truss has n-2 internal zero-energy modes and \
             over/under-twist is one of them, so without this term torsion is a free sink and \
             the duplex re-winds at about zero cost. Steps touching an UNFORMED loop are \
             excluded — welding those at built geometry is the defect that kept a hinged clasp \
             from closing.",
        ),
    },
    FlagSpec {
        name: "twist_band",
        get: |f| FlagValue::Bool(f.twist_band),
        set: |f, v| v.boolean().map(|x| f.twist_band = x),
        help: "solve::twist — keep the twist penalty harmonic only inside the deposit band",
        note: Some(
            "Without it the penalty is an unbounded quadratic, so a full turn of unwinding is \
             merely expensive: the truss lets a step buy it on the bend-sensitive diagonal, \
             which is 9.3x cheaper than the rung that would have to give for the pair to \
             break, and stacks flatten into ladders no duplex can form. Inside the band \
             (solve::twist::TWIST_BAND_UNDER_DEG / _OVER_DEG, the central 98% of per-step \
             twist in two deposited origami) nothing changes; beyond it the stiffness rises \
             linearly in the overshoot to K_TWIST_WALL, the unpairing cost in the twist \
             coordinate, which makes the energy a C2 cubic with no kink and no clamp. \
             Softened through solve::twist::TWIST_BAND_RAMP_STAGES; the final relax runs at \
             the full wall. Needs twist_term.",
        ),
    },
    FlagSpec {
        name: "curvature_wall",
        get: |f| FlagValue::Bool(f.curvature_wall),
        set: |f, v| v.boolean().map(|x| f.curvature_wall = x),
        help: "solve::curvature — the per-step axis-curvature harmonic and its wall (OPT-IN)",
        note: Some(
            "Prices the one deformation the stack truss leaves free: a base-pair step can \
             turn the duplex axis without changing any distance inside the step, so without \
             this term curvature costs nothing and a stack can reach turns the atomistic \
             exporter cannot build. Harmonic stiffness is B/h with B = kT*Lp (Lp ~ 60 nm); \
             above 1.2 deg/step a quartic wall rises to 100 kT at 3.15 deg/step, the \
             inner-fiber compression limit of the atomistic duplex. DEFAULT OFF: on some panel \
             designs it leaves the relax unconverged at ~1e6 pN*nm with more at-bound export \
             pieces and broken joins than without it, so the coarse model cannot satisfy the \
             derived ceiling there. OFF leaves every other energy exactly as it is — the term is \
             appended last, so nothing else changes accumulation order.",
        ),
    },
    FlagSpec {
        name: "curvature_scale",
        get: |f| FlagValue::Text(f.curvature_scale.as_str().to_string()),
        set: |f, v| {
            f.curvature_scale = crate::solve::curvature::CurvScale::parse(&v.text()?)?;
            Ok(())
        },
        help: "solve::curvature — the scale the curvature rate is read at",
        note: Some(
            "coherent (the DEFAULT) reads one window of 11 base pairs, one helical turn, \
             and takes the NET axis turn between its two outermost combs divided by the 6 \
             steps between them. The per-step readings of a window are rotation vectors \
             whose sum telescopes to exactly that endpoint difference, so this is the mean \
             rate of the window's actual turn. per_step reads adjacent combs, one step \
             apart. Both use the same comb estimator and the same derived threshold and \
             ceiling; the reduction is the whole difference. per_step is HIGH-PASS: 0.005 \
             nm of independent per-site scatter on a straight built stack reads as a \
             median 7.5 deg/step, so the wall prices site roughness. Coherent reads the \
             same scatter at 0.9 deg/step, below the threshold. per_step also raises the \
             shortest restrained stack from 11 bp to 6, so it restrains strictly more \
             windows.",
        ),
    },
    FlagSpec {
        name: "kl_register",
        get: |f| FlagValue::Bool(f.kl_register),
        set: |f, v| v.boolean().map(|x| f.kl_register = x),
        help: "attaches KLRegisterTerm AND KLPoseTerm (one flag, two terms)",
        note: Some(
            "Off removes the only restraint that closes an open loop to the reference register. \
             On a design with no formed loop of its own the term is EMPTY unless a reference \
             design supplies the template — set that in the Design tab, not here.",
        ),
    },
    FlagSpec {
        name: "kl_half_rigid",
        get: |f| FlagValue::Bool(f.kl_half_rigid),
        set: |f, v| v.boolean().map(|x| f.kl_half_rigid = x),
        help: "klmod::add_kl_half_rigid — intra-half rigid cages",
        note: Some(
            "Cages each KL half so it moves as a body. Unlike most terms this one is NOT \
             state-guarded — the flag alone gates it. Under kl_template_source = \
             motif an edge touching a governed site (a caged loop's sites, its welded stem \
             sites) is not added — one authority per member — so only pairs among a unit's \
             flank and bulge members remain, at their built distances.",
        ),
    },
    FlagSpec {
        name: "curl_term",
        get: |f| FlagValue::Bool(f.curl_term),
        set: |f, v| v.boolean().map(|x| f.curl_term = x),
        help: "solve::curl::CurlTerm — crossover azimuth",
        note: None,
    },
    FlagSpec {
        name: "propeller_term",
        get: |f| FlagValue::Bool(f.propeller_term),
        set: |f, v| v.boolean().map(|x| f.propeller_term = x),
        help: "solve::propeller::PropellerTerm — crossover propeller",
        note: None,
    },
    FlagSpec {
        name: "propeller_live_shaft",
        get: |f| FlagValue::Bool(f.propeller_live_shaft),
        set: |f, v| v.boolean().map(|x| f.propeller_live_shaft = x),
        help: "solve::propeller::PropellerTerm::live_shaft - read each crossover's propeller \
               shaft from the current coordinates instead of the built ones",
        note: Some(
            "ON by default (adopted 2026-10-09; off in the legacy set). TRUE reads the shaft \
             through the two base-pair midpoints each evaluation, which makes the term invariant \
             under a rigid motion, like every other term, and prices every copy of an assembly \
             alike. FALSE measures each crossover's propeller angle about a shaft fixed when the \
             model is built, so rotating the whole structure rigidly changes the term's energy (a \
             relaxed 6HB-C tile: 9.4 -> 58.8 pN*nm; 5HTA: 1.4 -> 90.0) and every crossover is \
             held to the lab frame. Measured on 7PTL, 7PTK, 7PTQ, 7PTS and the 5HT-B three-tile \
             map against FALSE: C1' rms 7PTK -0.09, 7PTS -0.09, 7PTL 0.00, 7PTQ +0.05 nm; mean \
             distance to the map +0.02 nm.",
        ),
    },
    FlagSpec {
        name: "k_diagonal_bend",
        get: |f| FlagValue::OptFloat(f.k_diagonal_bend),
        set: |f, v| v.opt_float().map(|x| f.k_diagonal_bend = x),
        help: "rescales the bend-sensitive stretch diagonal",
        note: Some(
            "TUNED VALUE — the adopted config sets 8065.0 (units::K_DIAGONAL_BEND), validated \
             against deposited structures together with k_stack_scale = 0.25 (adopted 4.0 since P8f) and curl_scale = \
             0.1. The legacy value is the measured/fitted 459.5, the unsoftened 919.0 halved \
             (\"bending at 50%\"), which the builder emits. Applied to the bend-sensitive \
             diagonal only: twist is a zero-energy mode of this truss, so stiffening the other \
             diagonal changes nothing. The selector matches EITHER build-time value, because a \
             selector keyed only on 919.0 finds nothing and the override silently no-ops.",
        ),
    },
    FlagSpec {
        name: "crossover_natural",
        get: |f| FlagValue::Bool(f.crossover_natural),
        set: |f, v| v.boolean().map(|x| f.crossover_natural = x),
        help: "solve::crossover — the natural-angle restraint",
        note: Some(
            "NOT zero at the built geometry, by design: it injects the stored tension of the \
             forced-parallel lattice. Any check expecting the energy to start near zero fires \
             falsely here.",
        ),
    },
    FlagSpec {
        name: "crossover_band",
        get: |f| FlagValue::Bool(f.crossover_band),
        set: |f, v| v.boolean().map(|x| f.crossover_band = x),
        help: "crossover restraint — zero-energy band instead of a single-valued harmonic",
        note: Some(
            "On, the restraint costs nothing between NATURAL_BEND_LO_DEG and \
             NATURAL_BEND_HI_DEG. Off, it pulls to one angle.",
        ),
    },
    FlagSpec {
        name: "k_stack_scale",
        get: |f| FlagValue::Float(f.k_stack_scale),
        set: |f, v| v.float().map(|x| f.k_stack_scale = x),
        help: "rescales stretch edges already built at units::K_STACK",
        note: Some(
            "The adopted value is 0.25 (units::K_STACK_SCALE, read by \
             pipeline::K_STACK_SCALE_DEFAULT), tuned against deposited structures together \
             with k_diagonal_bend and curl_scale; the legacy value is 1/30 = 0.033333. The staged \
             route's 1.0 is not reachable here. Applied by RESCALING matched edges, never by \
             rebuilding, and the selector matches on the unscaled K_STACK to 5%: a value that \
             leaves an edge within 5% of K_STACK will be applied twice on a second pass.",
        ),
    },
    FlagSpec {
        name: "seam_braces",
        get: |f| FlagValue::Bool(f.seam_braces),
        set: |f, v| v.boolean().map(|x| f.seam_braces = x),
        help: "stk::add_seam_braces",
        note: Some(
            "Cross-braces for pairs that stack geometrically but not in register. Added BEFORE \
             the k_stack_scale rescale, deliberately: braces added after it land at the \
             unscaled stiffness and stay there, a 1/k_stack_scale error (4x at the adopted \
             0.25) on exactly the edges meant to be the compliant ones.",
        ),
    },
    FlagSpec {
        name: "kl_stem_braces",
        get: |f| FlagValue::Bool(f.kl_stem_braces),
        set: |f, v| v.boolean().map(|x| f.kl_stem_braces = x),
        help: "klmod::add_kl_stem_braces",
        note: Some(
            "Braces on the stems flanking a formed loop, at the built stem-to-loop distances \
             (KL_STEM_K). Under kl_template_source = motif a brace touching a governed site \
             (a caged loop's sites, its welded stem sites) is not added — one authority per \
             member; braces reach only loops the cage did not.",
        ),
    },
    FlagSpec {
        name: "kl_fixture",
        get: |f| FlagValue::Bool(f.kl_fixture),
        set: |f, v| v.boolean().map(|x| f.kl_fixture = x),
        help: "klmod::add_kl_fixture — the KL fixture cage (stretch edges)",
        note: Some(
            "The cage that welds each KL unit to the terminal pairs of the stem it caps, at \
             the built distances (KL_FIXTURE_K). Under kl_template_source = motif a weld \
             touching a governed site (a caged loop's sites, its welded stem sites) is not \
             added — one authority per member — which with both stems welded is the whole \
             fixture for that loop; the CLI cage line reports the count dropped.",
        ),
    },
    FlagSpec {
        name: "kl_release_flank",
        get: |f| FlagValue::Bool(f.kl_release_flank),
        set: |f, v| v.boolean().map(|x| f.kl_release_flank = x),
        help: "add_kl_fixture and add_kl_half_rigid — flank release",
        note: Some(
            "ON in the adopted config, and one of only two flags the config changes from the \
             code default. Leaves each KL unit's genuinely unpaired flank member out of the \
             cages; the rungs stay pinned. This is a solver term and is unrelated to the \
             RETRACTED export option kl_relax_ends, which is not exposed anywhere.",
        ),
    },
    FlagSpec {
        name: "kl_bend_balance",
        get: |f| FlagValue::Bool(f.kl_bend_balance),
        set: |f, v| v.boolean().map(|x| f.kl_bend_balance = x),
        help: "solve::bendbalance::BendBalanceTerm",
        note: Some(
            "Splits the bend across each rigid KL. Attached at TOP LEVEL, never inside the \
             chain_term guard (which defaults off): there the flag would be accepted and the term \
             never built, which shows as byte-identical built energy with the flag on and off.",
        ),
    },
    FlagSpec {
        name: "bulge_pairs",
        get: |f| FlagValue::Bool(f.bulge_pairs),
        set: |f, v| v.boolean().map(|x| f.bulge_pairs = x),
        help: "klmod::add_bulge_pairs — A:A rungs at the stem/KL boundary",
        note: Some(
            "Built at the UNSCALED K_STACK, which is load-bearing twice: a bulge rung is a base \
             pair and must not be softer than one, and k_stack_scale's selector matches on that \
             value — a rung built pre-scaled is invisible to it.",
        ),
    },
    FlagSpec {
        name: "bulge_rest",
        get: |f| FlagValue::Bool(f.bulge_rest),
        set: |f, v| v.boolean().map(|x| f.bulge_rest = x),
        help: "klmod::correct_bulge_rest — stretch rest lengths, not a new term",
        note: Some(
            "Retargets bulge-flanking backbone rests to the measured library lengths. Runs from \
             the KL UNITS, not per-bulge windows; the per-bulge fallback over-corrects.",
        ),
    },
    FlagSpec {
        name: "crossover_rest",
        get: |f| FlagValue::Bool(f.crossover_rest),
        set: |f, v| v.boolean().map(|x| f.crossover_rest = x),
        help: "bld::correct_crossover_rest — stretch rest lengths, not a new term",
        note: Some(
            "Retargets over-long crossover backbone steps. Reads the edge list, so it runs \
             after the bulge rungs are added.",
        ),
    },
    FlagSpec {
        name: "crossover_rest_target",
        get: |f| FlagValue::Text(f.crossover_rest_target.as_str().to_string()),
        set: |f, v| {
            f.crossover_rest_target = crate::model::build::CrossoverRestTarget::parse(&v.text()?)?;
            Ok(())
        },
        help: "bld::correct_crossover_rest — what a retargeted step rests on",
        note: Some(
            "built (the DEFAULT) rests a step longer than 1.15 nm on 1.111 nm, the design \
             tool's own crossover span, which is 0.19 nm above units::CROSSOVER_REST_NM and \
             0.07 nm above the longest crossover any deposit contains. deposit rests it on \
             CROSSOVER_REST_NM = 0.920 nm, gates at CROSSOVER_REST_DEPOSIT_MAX_NM = 1.044 nm \
             (the longest deposited crossover), and additionally requires the two partners to \
             be non-consecutive, so the rule reaches a helix-jumping step and not a long step \
             inside one helix. MEASURED INERT on the test panel: every crossover the \
             edge classifier labels already rests on CROSSOVER_REST_NM, and every step it \
             does not label rests at a built span inside the deposited range, so neither \
             gate fires. The flag exists because the 1.111 nm target has no deposit behind \
             it, not because it moves this panel.",
        ),
    },
    FlagSpec {
        name: "segment_split_declared",
        get: |f| FlagValue::Bool(f.segment_split_declared),
        set: |f, v| v.boolean().map(|x| f.segment_split_declared = x),
        help: "solve::curvature — split a curvature stack at every declared bulge or nick",
        note: Some(
            "`case.segments` is register-continuous by construction: a run ends wherever the \
             pairing register jumps, which is exactly where the design declares a bulge, nick, \
             internal loop or junction. The one thing that spans such a boundary is the \
             coaxial-seam merge, which rejoins two runs whose ends are covalently linked and \
             coaxial at the built geometry. ON leaves those runs separate for the curvature \
             term, so no window straddles a declared feature; the twist term keeps its own \
             merge either way. OFF is the adopted setting. A stack whose dot-bracket is \
             continuous carries no seam and is unaffected by this flag.",
        ),
    },
    FlagSpec {
        name: "crossover_rest_source",
        get: |f| FlagValue::Text(f.crossover_rest_source.as_str().to_string()),
        set: |f, v| {
            f.crossover_rest_source =
                crate::io::elastic_build::CrossoverRestSource::parse(&v.text()?)?;
            Ok(())
        },
        help: "bld::build_elastic — where a crossover edge's rest length comes from",
        note: Some(
            "deposit (the DEFAULT and the adopted setting) rests every crossover edge on \
             units::CROSSOVER_REST_NM = 0.920 nm, the center-of-mass crossover span of 88 \
             crossovers in five deposited RNA-origami structures (PDB 7PTQ, 7QDU, 7PTS, 7PTL, \
             7PTK; sd 0.066 nm), and finds crossovers by TOPOLOGY: a covalent step whose two \
             nucleotides pair into different, non-coaxial helices, whatever its built span. \
             inferred (the legacy setting) finds \
             them by span — steps longer than CROSSOVER_THRESHOLD_OXU = 1.2 oU — and rests them \
             on the design's own shortest crossovers, so a design built with a 1.011 nm crossover \
             span (1.187 oU) has NO crossover edges: its crossovers fall into the backbone class \
             and rest at their built length. The choice CHANGES THE ANSWER.",
        ),
    },
    FlagSpec {
        name: "duplex_rest_source",
        get: |f| FlagValue::Text(f.duplex_rest_source.as_str().to_string()),
        set: |f, v| {
            f.duplex_rest_source = crate::io::elastic_build::DuplexRestSource::parse(&v.text()?)?;
            Ok(())
        },
        help: "bld::build_elastic — where a base pair's rung and cross-diagonal rests come from",
        note: Some(
            "built (the DEFAULT) rests each rung and cross-diagonal at its own built length, so \
             the three duplex-defining rests are properties of the input coordinates: a design \
             whose exporter placed a declared pair 5.4 nm apart is rested 5.4 nm apart, and \
             relaxation preserves that separation exactly rather than closing it. aform rests \
             every declared pair on the ideal A-form duplex instead \
             (model::helixfit::duplex_rests, derived from model::helixfit::ideal_duplex at the \
             adopted shape parameters: rung 1.0221 nm, diagonalT 1.2678, diagonalB 0.8327), so \
             the rests become a property of A-form RNA. Only a pair whose width is more than \
             model::build::DUPLEX_RETARGET_MIN_MOVE_NM (half the pair width — beyond that it is \
             not a base pair in any conformation) from the ideal is moved, together with that \
             pair's cross-diagonals so the step cannot pull against itself; every other pair \
             KEEPS ITS BUILT REST, so a design with no grossly misplaced pair gives byte-identical \
             results under either value. A retargeted rest is walked from built to ideal across \
             its own stages (solve::cageramp::DUPLEX_REST_STAGE_FRACTIONS) because a 4 nm rest \
             step at K_STACK is a 3e5 pN gradient the first iteration cannot survive. Those \
             stages are the continuation's own and run whether or not a motif cage shares the \
             boundaries, so this flag stands alone: a design with no caged loop still walks. \
             Backbone and crossover rests are untouched by this flag: both have their own \
             retarget paths (bulge_rest, crossover_rest).",
        ),
    },
    FlagSpec {
        name: "motif_lock",
        get: |f| FlagValue::Bool(f.motif_lock),
        set: |f, v| v.boolean().map(|x| f.motif_lock = x),
        help: "model::motif_lock — stretch edges and rest lengths, not a new term",
        note: Some(
            "Reads the design exporter's `<stem>.json` beside the design and holds each motif \
             the exporter could not infer a pairing for (`autopairing = false`) AND which \
             declares a pairing of its own at ITS OWN exported geometry: an all-pairs internal \
             cage at the motif's own distances, plus any pair the cell declares that the \
             design's pair list does not, at the base-pair stiffness. An edge the model already \
             carries between two sites of a caged motif is re-rested on the motif distance \
             instead of gaining a second edge, and the `aform` duplex retarget never reaches a \
             motif-governed nucleotide in the first place — the motif is the one authority on \
             its own nucleotides, decided once. The declared pairing is what gives the cage \
             standing: such a cell asserts a pairing the dot-bracket cannot express, and that \
             pairing is not reachable from the ideals — an aptamer's own declared pairs measure \
             1.06-2.32 nm with none inside the rung's 1.0222 +- 0.020 nm band, so resting them \
             on the ideal is a different molecule and the stretch energy is that error. A cell \
             declaring NO pairing has no non-canonical geometry to preserve, so the drawing is \
             not a better authority than the ideals there; that population is behind \
             motif_lock_unpaired instead. NOT applied to stems, dovetails or utility cells (the \
             ideals are the better authority there, and caging them would defeat the rest \
             retarget), nor to the kissing-loop family: the adopted template comes from a \
             cryo-EM deposit, which outranks a layout export, and the overlap is detected on \
             the nucleotides a deposit-derived cage already governs rather than on the \
             exporter's type name. A cell covering more than \
             model::motif_lock::MOTIF_LOCK_MAX_SPAN_FRACTION of the design is skipped with a \
             notice: a design imported from coordinates can declare one collapsed catch-all \
             cell, and caging that would pin the whole structure to the drawing. An import's \
             own lock file is measured, not drawn, and is exempt. A missing, \
             unparseable or unknown-version export, or a motif whose index mapping does not \
             read back its own sequence, degrades to the geometry without the lock, with a \
             notice and never an error.",
        ),
    },
    FlagSpec {
        name: "motif_lock_unpaired",
        get: |f| FlagValue::Bool(f.motif_lock_unpaired),
        set: |f, v| v.boolean().map(|x| f.motif_lock_unpaired = x),
        help: "model::motif_lock — widen the selection to cells declaring no pairing",
        note: Some(
            "Widens motif_lock to the `autopairing = false` cells that declare NO pairing of \
             their own. OPEN QUESTION, which is why this is a separate flag and off by default: \
             such a cell asserts no non-canonical pairing, so it is not clear it should be held \
             at all, and the two authorities disagree about its shape — the layout draws the \
             4-nucleotide loop population as a STRAIGHT RUN while the exporter's own library \
             geometry for the same motif is folded, and the cage rests sit 0.57 nm from the run \
             the layout drew. The cost of holding them anyway: the cage carries full stiffness \
             from the first iteration and has no continuation, so loops can stop forming and hard \
             clashes rise. Staging those edges through the stiffness ramp costs motif_lock its \
             whole gain: a softened cage cannot hold a motif while the remaining retargets pull \
             on its boundary. Inert without motif_lock, which a config asking for it is refused \
             for rather than silently given a no-op.",
        ),
    },
    FlagSpec {
        name: "degenerate_step_repair",
        get: |f| FlagValue::Bool(f.degenerate_step_repair),
        set: |f, v| v.boolean().map(|x| f.degenerate_step_repair = x),
        help: "model::linker_rebuild - respace unpaired runs holding a zero-length drawn step",
        note: Some(
            "ON by default: two nucleotides drawn on top of each other are a layout defect, never \
             geometry to keep. A design tool can draw the last nucleotide of a linker exactly ON \
             the first paired nucleotide of the next stem. That step's rest is taken as 0, every \
             bend through it has a zero-length arm, and the energy is discontinuous there, so the \
             relax stalls. With this flag every unpaired run holding a covalent step under 0.05 \
             nm is respaced at equal arc length along the path the design drew between its paired \
             anchors, before any rest is read. Anchors and paired nucleotides do not move.",
        ),
    },
    FlagSpec {
        name: "seat_drawn_cells",
        get: |f| FlagValue::Bool(f.seat_drawn_cells),
        set: |f, v| v.boolean().map(|x| f.seat_drawn_cells = x),
        help: "model::cell_seat - move a cell pyFuRNAce drew between carried cells onto the \
               carried nucleotides it joins",
        note: Some(
            "ON by default; inert unless the design's .json has cells carrying an import's \
             coordinates (a blueprint from `rnatwine pyfurnace-json`) beside cells drawn in \
             pyFuRNAce. pyFuRNAce places a new cell by its join to one neighbour, so a loop \
             swapped into a carried stem can land with its other end nanometres from the \
             nucleotide it bonds to. The cell keeps its own shape and is moved rigidly so the \
             frames pyFuRNAce expects at its ends (its dummy ends) fit the carried nucleotides \
             there, on position and stacking normal. A cell is moved only when it has two or \
             more such ends and one of them misses its nucleotide by more than 0.1 nm, and the \
             move is kept only if it shortens the longest of its join steps.",
        ),
    },
    FlagSpec {
        name: "motif_lock_validate",
        get: |f| FlagValue::Bool(f.motif_lock_validate),
        set: |f, v| v.boolean().map(|x| f.motif_lock_validate = x),
        help: "model::motif_check — a precondition on motif_lock, not a term",
        note: Some(
            "Caging a declared cell asserts that the export's coordinates for it are the \
             shape the design means. Nothing checked that assertion. An export can ship a \
             cell with sites it never placed, backbone steps no bond can span, or declared \
             pairs further apart than two nucleotides of one ladder rung — and the cage \
             would hold all of it faithfully and report a small RMSD for doing so, because \
             RMSD measures fidelity to the input, not the input. Three checks, none of \
             which needs a reference structure or any knowledge of the intended fold: every \
             site the cage would cover has a finite declared coordinate; every covalent \
             step of the declared geometry lies inside the deposit envelope \
             [COVALENT_STEP_LOWER_NM, COVALENT_STEP_UPPER_NM]; and every declared pair lies \
             between the ideal duplex's own closest non-neighbor approach (its \
             bend-sensitive diagonal) and the ideal rung plus one ideal strand step, with \
             no two unbonded, unpaired sites closer than the report's hard-clash cutoff. \
             Every bound is derived from the model's own ideal A-form duplex or from a \
             constant already measured off deposits. On failure the cage is REFUSED for \
             that cell and the report names the failing check with its numbers — the \
             posture the KL library already takes when it will not template a loop length \
             it has no template for. Nothing is repaired: a refusal is the correct outcome \
             for an unphysical input, and a partial cage is not. Inert without motif_lock.",
        ),
    },
    FlagSpec {
        name: "aptamer_motif",
        get: |f| FlagValue::Bool(f.aptamer_motif),
        set: |f, v| v.boolean().map(|x| f.aptamer_motif = x),
        help: "model::aptamer_motif - hold a library aptamer (iSpinach) at its deposit's shape",
        note: Some(
            "Every library aptamer a design carries is caged at its reference deposit's \
             geometry, as the kissing-loop family is held at its templates: iSpinach at the \
             free aptamer of PDB 5OB3 (2.0 A). An instance is found by its two halves' letters, \
             each within one strand, and the two pairs that bound it in the deposit. The \
             nucleotides caged are the lock `import --cage interactions` writes for 5OB3 (34 \
             of the 39), and the rests are 5OB3's site positions as an import reads them, so \
             an imported and a pyFuRNAce-drawn instance are held to the same shape. Laid \
             before the declared motifs, so an import's own lock over the same nucleotides is \
             skipped as overlapping a deposit-derived cage; an instance sharing a nucleotide \
             with a kissing-loop cage is skipped and reported. OFF by default: it replaces an \
             import's measured aptamer by the free one, which is the question the Traptamer \
             (8TVZ, iSpinach bent about 90 degrees by its closed clasps) asks of the model, \
             not yet an answer.",
        ),
    },
    FlagSpec {
        name: "motif_boundary_brace",
        get: |f| FlagValue::Bool(f.motif_boundary_brace),
        set: |f, v| v.boolean().map(|x| f.motif_boundary_brace = x),
        help: "model::motifseam — rest lengths and bend rest angles, not a new term",
        note: Some(
            "A caged motif's cage declares distances between two of its OWN sites only, and \
             the stack machinery rests a base-pair step on the geometry the design drew. A \
             member of the step where the two meet — the two backbone steps, the two \
             cross-diagonals, the bending triples centered on its four nucleotides — therefore \
             has exactly one endpoint inside the cage and a rest from neither authority, so it \
             keeps whatever length the layout happened to draw. Because the covalent wall's band \
             is expressed as a deviation from an edge's OWN rest, a boundary step drawn long is \
             inside its wall at that length. This flag writes the ideal A-form duplex onto the \
             straddling members only: the two rungs are each wholly one authority's and are never \
             touched, a structure wholly inside the cage stays the cage's, and a bending triple \
             is braced only where its three nucleotides are three consecutive base pairs, which \
             is what makes the ideal duplex the authority on its angle. Missing cross-diagonals \
             and missing triples are appended, the same treatment coaxial_seam_stack gives a \
             design-declared seam. A move larger than DUPLEX_RETARGET_MIN_MOVE_NM is handed to \
             the rest continuation rather than applied at once, on the same threshold and for the \
             same reason the duplex retarget stages its own. OFF by default even so: the final \
             relax then exits after 1 iteration, because a declared-motif cage fixes a motif's \
             SHAPE and says nothing about its POSE, so the brace restrains the boundary against a \
             pose the layout fixed and nothing can move. See the Flags::default note. \
             Inert without motif_lock, which a config asking for it is refused for rather \
             than silently given a no-op.",
        ),
    },
    FlagSpec {
        name: "motif_capsule",
        get: |f| FlagValue::Bool(f.motif_capsule),
        set: |f, v| v.boolean().map(|x| f.motif_capsule = x),
        help: "solve::capsule — a steric envelope for each caged motif",
        note: Some(
            "solve::capsule builds its chains along HELIX centerlines, so a caged motif — \
             which is not a helix — is covered only by the free-strand capsules the \
             full-coverage pass lays over whatever no helix reached, and those inherit the \
             COAXIAL CHAIN of the flanking helix they emerge from. Same chain means the pair \
             is dropped, so a caged motif cannot exclude the very helices it is attached to. \
             This flag gives each caged motif its own capsule chain in a group of its own, so it \
             excludes volume against everything except itself — the cage already declares every \
             distance inside it — while the sequence-separation test still lets the immediate \
             covalent flank touch. The radius is not chosen: it is half the closest approach \
             between two of the motif's own DECLARED sites that are not covalent neighbors \
             (solve::capsule::motif_radius_nm), the largest radius at which the motif's declared \
             geometry does not read as overlapping itself. OFF by default: see the \
             Flags::default note for the solve it produces and the continuation that would \
             change it. Inert without capsules and without motif_lock, and a config asking \
             for it without either is refused.",
        ),
    },
    FlagSpec {
        name: "crossover_unit",
        get: |f| FlagValue::Text(f.crossover_unit.as_str().to_string()),
        set: |f, v| {
            f.crossover_unit = CrossoverUnit::parse(&v.text()?)?;
            Ok(())
        },
        help: "rnatwine-pdb crossover_unit::close_crossovers — how the exporter closes a \
               crossover linkage",
        note: Some(
            "deposit (the DEFAULT) refits the sugar-phosphate atoms of the two nucleotides \
             flanking each crossover step with their bases, glycosidic bonds and C1' atoms \
             held, under bond/angle/stereocenter restraints, a repulsion from placed atoms \
             and a soft prior toward the deposit torsion library (88 crossovers in PDB 7PTQ, \
             7QDU, 7PTS, 7PTL, 7PTK); a fit that clashes or does not close falls back to the \
             phosphate rotation. rotate (the legacy setting) runs the phosphate rotation \
             alone. Coarse relaxation is unaffected; only the exported PDB changes.",
        ),
    },
    FlagSpec {
        name: "stack_fit",
        get: |f| FlagValue::Text(f.stack_fit.as_str().to_string()),
        set: |f, v| {
            f.stack_fit = StackFitMode::parse(&v.text()?)?;
            Ok(())
        },
        help: "rnatwine-pdb place::stack_chain — how the exporter fits a helical stack \
               longer than one arc",
        note: Some(
            "chained (the DEFAULT) splits a stack so no piece carries more than \
             place::STACK_PIECE_TURN_BUDGET_DEG = 22.5 deg of coarse-axis turning, then fits \
             the whole stack as ONE body: piece 0 takes a rigid placement and every later \
             piece starts from its predecessor's terminal base-pair frame advanced by one \
             ideal A-form step, so no free rigid transform is available at a join. The \
             per-piece bend and phase are continuous parameters bounded only by arc geometry \
             (place::bend_bound_deg). grid (the legacy setting) cuts the stack into \
             ceil(len / 11) equal-length pieces and fits each one independently on \
             BEND_GRID x PHASE_GRID, whose 45-degree ceiling cannot represent a piece that \
             turns further and whose free per-piece superposition tears the backbone at every \
             join. Coarse relaxation is unaffected; only the exported PDB changes.",
        ),
    },
    FlagSpec {
        name: "stack_axis_smooth",
        get: |f| FlagValue::Float(f.stack_axis_smooth),
        set: |f, v| v.float().map(|x| f.stack_axis_smooth = x),
        help: "rnatwine-pdb propagate::AXIS_SMOOTH_LAMBDA — smoothing on the walked coarse axis",
        note: Some(
            "Read only under stack_fit = \"propagated\". The axis nodes are fitted by \
             minimizing sum |node - raw|^2 + this * sum |second difference|^2, so the weight \
             is dimensionless and 0 walks the raw recovered axis. A straight axis is a fixed \
             point at any weight. Too little lets coarse-site noise into base-pair geometry; \
             too much and the export stops following the model, so the value is set by \
             sweeping it and reading the exported backbone-defect count together with the \
             C1' deviation from the coarse sites.",
        ),
    },
    FlagSpec {
        name: "steric_relief",
        get: |f| FlagValue::Bool(f.steric_relief),
        set: |f, v| v.boolean().map(|x| f.steric_relief = x),
        help: "rnatwine-pdb relief::relieve — open heavy-atom overlaps in the exported \
               structure",
        note: Some(
            "ON by default, and exporter-only: the coarse model cannot see this failure \
             mode at all. Its hard-clash test is 0.45 nm between center-of-mass sites and \
             reports zero clashes on structures whose exported all-atom geometry holds \
             hundreds of heavy-atom pairs closer than 2.6 A — the separation deposited RNA \
             essentially never crosses (7 of 18 367 non-bonded pairs in PDB 7PTQ and 7PTL, \
             closest 2.42 A). The pass minimizes, over every placed atom, a repulsive-only \
             soft core on non-bonded heavy-atom pairs (1-2, 1-3 and 1-4 pairs exempt), \
             harmonic bond lengths and bond angles at the residue library's ideal geometry, \
             and harmonic positional restraints to the placed coordinates. The positional \
             group is what holds the fold: at 1/0.5^2 against the repulsion's 1/0.05^2 it \
             cannot decide whether an overlap opens, and at 625 to 1 under the bond group it \
             cannot buy space by breaking covalent geometry. OFF leaves the export exactly \
             as the closure passes left it.",
        ),
    },
    FlagSpec {
        name: "akl_unit",
        get: |f| FlagValue::Bool(f.akl_unit),
        set: |f, v| v.boolean().map(|x| f.akl_unit = x),
        help: "rnatwine-pdb akl_unit::place_akl_units — a template half-unit at each \
               alpha-kissing-loop connector",
        note: Some(
            "ON in the adopted set since 2026-09-29 (off in the legacy set), so an alpha \
             kissing loop's arms export as such rather than as generic linkers; each arm is \
             placed on its own flanks, a declared loop arm by arm like a half-declared \
             connector. The provenance and the assumption below still hold, and the export \
             report counts every placement on an arm the solve leaves unpaired. \
             PROVENANCE: the template is a hand-built MODEL of an alpha-kissing-loop dimer, \
             reported as validated at AFM resolution — so the assembly is evidenced but the \
             ATOMIC geometry is not experimentally determined. That is weaker than the \
             cryo-EM-derived loop and branched-loop templates (PDB 7PTQ, 8TVZ), which are \
             deposits, and stronger than a layout export's drawing, which stamps one \
             idealized width on every declared pair of a design without spread. The dimer's \
             two halves were aligned BY HAND, so no inter-unit transform is read off it; \
             only half the motif is used, and the partner's placement follows from the \
             A-form core. The four pairing positions are NOT copied: in the source three of \
             the four pairs are narrower than that model's own Watson-Crick stem pairs and \
             two carry donor-acceptor contacts below 2.2 A, so the core is rebuilt from an \
             ideal A-form strand and only its placement relative to the scaffold is read \
             off the model. Bases come from each design's own identity, never from the \
             template. WHAT THE PLACEMENT ASSUMES: on a single folded tile every connector \
             is UNPAIRED, while the template evidences the interface-BOUND state only. The \
             bound half-unit is placed on an unpaired site anyway, because the purpose is a \
             correct-looking full-atom export; the export report counts those placements \
             separately and they are not deposit-grade. MATCHING is on topology plus the \
             conserved scaffold — a declared four-position pairing inside a bulge whose \
             partners are adjacent, opening with G and closing with AAAU, CAAU, GGAU or UGAU — and \
             never on the four variable positions, which are the connector's programmable \
             part. Keying on those would work on the present designs and fall back silently \
             to generic linker placement on the next connector drawn. A site overlapping a \
             loop, branched or declared-motif cage is skipped by nucleotide SPAN, not by \
             name, and counted.",
        ),
    },
    FlagSpec {
        name: "export_seam_span",
        get: |f| FlagValue::Bool(f.export_seam_span),
        set: |f, v| v.boolean().map(|x| f.export_seam_span = x),
        help: "rnatwine-pdb export::seam_spanned_stacks — one exporter stack across a \
               design-coaxial seam",
        note: Some(
            "OFF by default, on the measurement below. The coarse model already stacks \
             across a design-coaxial seam \
             (coaxial_seam_stack), but without this the exporter's stacks stop at one, so a \
             continuous helical run is placed as two independently fitted bodies and the backbone \
             tears at the seam. With this on, segments joined by a seam — the same test, \
             model::stacking::coaxial_seams at units::COAXIAL_STEP_MID_NM and \
             COAXIAL_STEP_RUNG_DEG, read on the RELAXED coordinates the export places from rather \
             than the built ones — are concatenated into one exporter stack, oriented so the \
             strand the seam is continuous on runs 5' to 3' through the whole run. The coarse \
             segment definition, every energy term and the report are untouched: this changes \
             only how the exporter groups pairs before placing them. It does what it is meant to \
             and is still not a win: on the reference set spanning takes the \
             coaxial-seam defect class from 20 to 12 under stack_fit = chained and from 22 to \
             9 under propagated_trace, but the crossover class rises from 30 to 35 and from 31 \
             to 62 respectively, because a merged run's ends move and the crossovers hang off \
             them. Scoreboard: 141 unexplained defects to 140 under chained, 114 to 128 under \
             propagated_trace. Left off until the crossover cost is understood.",
        ),
    },
    FlagSpec {
        name: "kl_formed_rest",
        get: |f| FlagValue::Bool(f.kl_formed_rest),
        set: |f, v| v.boolean().map(|x| f.kl_formed_rest = x),
        help: "solve::klformed::apply_formed_rest — retargets loop-to-stem weld RESTS",
        note: Some(
            "Rests the welds on a FORMED pose instead of the layout's compressed one. REST \
             LENGTHS ONLY: no coordinate moves. ON in coax_off.toml, OFF on the adopted path. \
             Raises built energy substantially, which is expected — the rests now ask for a \
             geometry the layout does not have. REFUSED together with kl_weld_motif (ON by \
             default): both supply loop-to-stem weld rests, from different geometries, and \
             neither may silently win. A config that wants this term sets kl_weld_motif = \
             false as well.",
        ),
    },
    FlagSpec {
        name: "kl_diag_scale",
        get: |f| FlagValue::OptFloat(f.kl_diag_scale),
        set: |f, v| v.opt_float().map(|x| f.kl_diag_scale = x),
        help: "model::kl_diag::boost_kl_diagonals — multiplies the KL DIAGONAL stiffnesses",
        note: Some(
            "Applied at the END of the assembly: the two match-by-value rescales key on \
             stiffness values and K_KL_PHYSICAL collides with one of them, so boosting during \
             construction delivers edges an order of magnitude too soft. Delivered stiffness is \
             read back, not assumed.",
        ),
    },
    FlagSpec {
        name: "coax_chain",
        get: |f| FlagValue::Bool(f.coax_chain),
        // False only — true is refused; false is identical to the flag being absent.
        set: |f, v| {
            if v.boolean()? {
                return Err(Error::Inconsistent(
                    "coax_chain = true is OUT OF SCOPE: the coaxial-chain term is not \
                     implemented. `false` IS accepted — it is byte-identical to omitting the flag \
                     (edge digests, every counter, and the energy at built and both perturbed \
                     geometries) — but accepting `true` would report a term that was never built, \
                     which is the exact defect the adopted-path contract forbids. \
                     configs/coax_off.toml sets it false."
                        .into(),
                ));
            }
            f.coax_chain = false;
            Ok(())
        },
        help: "the coaxial-chain term — NOT IMPLEMENTED",
        note: Some(
            "Accepted only as `false`, which is the only value it can take here. Not a control: \
             a checkbox would offer a `true` the reader refuses.",
        ),
    },
    FlagSpec {
        name: "brace_long_scale",
        get: |f| FlagValue::Float(f.brace_long_scale),
        set: |f, v| v.float().map(|x| f.brace_long_scale = x),
        help: "add_kl_stem_braces — the long-brace scale",
        note: Some("Scales the longer of the two brace families relative to the short one."),
    },
    FlagSpec {
        name: "capsule_radius_nm",
        get: |f| FlagValue::OptFloat(f.capsule_radius_nm),
        set: |f, v| v.opt_float().map(|x| f.capsule_radius_nm = x),
        help: "CapsuleContact — cylinder radius",
        note: Some("Unset uses HELIX_RADIUS_NM = 1.00 nm, the duplex radius."),
    },
    FlagSpec {
        name: "contact_mode",
        get: |f| FlagValue::Text(f.contact_mode.clone()),
        set: |f, v| {
            let s = v.text()?;
            if s != "quadratic" {
                return Err(Error::Inconsistent(format!(
                    "contact_mode = {s:?} is out of scope; only \"quadratic\" is adopted, and \
                     the term it configures is not on the solved model at all \
                     (docs/term_reference.md)"
                )));
            }
            f.contact_mode = s;
            Ok(())
        },
        help: "the point-repulsion term — WHICH IS NOT ON case.model",
        note: Some(
            "Only \"quadratic\" is in scope and the reader refuses anything else by name. Kept \
             as a control so the config round-trips, but changing it cannot change a result: \
             the term it configures is not attached to the solved model \
             (docs/term_reference.md).",
        ),
    },
    FlagSpec {
        name: "crossover_scale",
        get: |f| FlagValue::Float(f.crossover_scale),
        set: |f, v| v.float().map(|x| f.crossover_scale = x),
        help: "CrossoverTerm scale",
        note: Some(
            "This term is EMPTY, whatever the scale, for a design whose crossover steps fall \
             just under CROSSOVER_THRESHOLD_OXU = 1.2: none of them are classified as \
             crossovers. A reproduced upstream defect.",
        ),
    },
    FlagSpec {
        name: "clasp_scale",
        get: |f| FlagValue::Float(f.clasp_scale),
        set: |f, v| v.float().map(|x| f.clasp_scale = x),
        help: "model::clasp - scale on the crossover, propeller and curl restraints on the stems \
               of a clasp (a loop drawn open, which the relax pulls shut, or, under clasp_joins, \
               one joined to another copy); 1 turns the rule off",
        note: Some(
            "In (0, 1]. A loop left open by its role is not a clasp. The stems are the stacks \
             holding the first paired nucleotide within 3 steps outside each loop half. A clasp's \
             hinge is weak: it lets a closing clasp pull the junction it attaches through into \
             the conformer it needs, where fixed stiffness charges for it everywhere. The adopted \
             0.01 keeps the hinges weak through the whole relax (clasp_retighten off): restoring \
             them after the fold, or re-resting them where it left them, fitted the deposits \
             worse. A design with no clasp is unchanged.",
        ),
    },
    FlagSpec {
        name: "clasp_retighten",
        get: |f| FlagValue::Bool(f.clasp_retighten),
        set: |f, v| v.boolean().map(|x| f.clasp_retighten = x),
        help: "model::clasp - after the fold, restore the clasp stems' full stiffness and relax \
               again from the folded structure",
        note: Some(
            "The second stage of a two-stage fold: the conformer is chosen soft and matured \
             stiff, and an assembly's junction-state search ranks its states on the soft stage's \
             energy, where the choice is made. The report's energy is the matured one. Refused \
             with clasp_scale = 1, which softens nothing to restore.",
        ),
    },
    FlagSpec {
        name: "clasp_joins",
        get: |f| FlagValue::Bool(f.clasp_joins),
        set: |f, v| v.boolean().map(|x| f.clasp_joins = x),
        help: "model::clasp - count a loop joined to another copy as a clasp, its stems softened \
               by clasp_scale",
        note: Some(
            "OFF by default (2026-10-09). clasp_scale softens a clasp's hinge so a loop that must \
             pull shut within a copy can drag its junction into the conformer it needs. A loop \
             joined between copies pulls nothing through its own tile, and softening it only \
             frees the arms that set how the copies sit: on, the 6HB-C young (type-2) dimer \
             relaxed lower inside out (walk 563.5 against facing 616.8 pN*nm) and its facing \
             offsets ended within 1.7-4.7 pN*nm of each other, the kept one set by the ramp \
             protocol (axis 29 or 66 deg against 9ZCC's 31). Off, its facing arrangement was \
             the lowest by 130 pN*nm (0.858 nm from 9ZCC, in an earlier scratch build). Inert \
             with clasp_scale = 1 and for a single copy.",
        ),
    },
    FlagSpec {
        name: "clasp_isomer_other",
        get: |f| FlagValue::Text(f.clasp_isomer_other.clone()),
        set: |f, v| {
            f.clasp_isomer_other = v.text()?;
            Ok(())
        },
        help: "model::clasp - loop keys, comma-separated, whose clasp closes in its other isomer",
        note: Some(
            "A clasp closes in one of two isomers, like hands clasped with either thumb on top. \
             Empty (the default) closes every clasp as drawn. A named loop closes the other way: \
             each of its hairpins starts turned 180 degrees about its own stem, and a join through \
             it places the partner copy from the loop interface turned 180 degrees about the loop \
             duplex's axis. Both turns are needed; either alone leaves strain in the loop terms. \
             Samples hold a mix, so which one to model is the user's choice. A key naming no \
             loop of the design is refused when the design is built.",
        ),
    },
    FlagSpec {
        name: "axis_bend_onset_deg",
        get: |f| FlagValue::Float(f.axis_bend_onset_deg),
        set: |f, v| v.float().map(|x| f.axis_bend_onset_deg = x),
        help: "solve::axisbend - onset of progressive helix stiffening, degrees per step; 0 is \
               harmonic",
        note: Some(
            "E = k (d^2/2 + d^4 / (4 ks^2)) for a window d off its rest: bending costs what it \
             did up to about the onset and stiffens beyond it, so a helix bends smoothly but does \
             not kink; linear beyond 3 onsets. Phased in at full stiffness after the axis-bend \
             ramp, the onset from 8x down to its target, so a start built sharply bent is not \
             charged the stiff law at once. The adopted 2.2 is the softest onset that removed \
             the kinks without failing a start; 1.2 was stiffer and fitted no better. Inert \
             without axis_bend, like the other scales of a term that is off.",
        ),
    },
    FlagSpec {
        name: "assembly_facing",
        get: |f| FlagValue::Bool(f.assembly_facing),
        set: |f, v| v.boolean().map(|x| f.assembly_facing = x),
        help: "model::assembly - a dimer joined to itself through one loop both ways starts \
               facing",
        note: Some(
            "Each joined half's hairpin arm turns 45 degrees away from the other half; copy 1 \
             is copy 0 turned 180 degrees about the axis perpendicular to the halves' line and \
             to the loop's outward direction, so each half faces the other copy's complementary \
             half: the loop's isomer. Only the start: the build and its rests are the join \
             fit's. From the join-fit start the 6HB-C type-2 dimer relaxed antiparallel (axis \
             angle 85 deg, 1.25 nm from 9ZCC); from the facing start it relaxes to 30 deg and \
             0.89 nm (deposit 31 deg), and type-1 to 1.53 nm from 9SD9.",
        ),
    },
    FlagSpec {
        name: "assembly_facing_offset_nm",
        get: |f| FlagValue::OptFloat(f.assembly_facing_offset_nm),
        set: |f, v| v.opt_float().map(|x| f.assembly_facing_offset_nm = x),
        help: "model::assembly - the facing placement's offset, nm; none relaxes from 3, 4 and \
               5 nm and keeps the lowest final energy",
        note: Some(
            "The offset is chosen by energy, blind to any deposit: the search keeps 3 nm for the \
             6HB-C type-1 dimer and 4 nm for the type-2. Three relaxes instead of one, each \
             with its junction-state search.",
        ),
    },
    FlagSpec {
        name: "assembly_symmetric",
        get: |f| FlagValue::Bool(f.assembly_symmetric),
        set: |f, v| v.boolean().map(|x| f.assembly_symmetric = x),
        help: "solve::symmetry - solve an assembly as an exact ring, every copy the image of \
               copy 0",
        note: Some(
            "ON by default (adopted 2026-10-09; off in the legacy set). An assembly that is not \
             a ring (a lattice, an open chain, a join with no counterpart one copy on, copies no \
             turn carries onto each other) is solved without it, and the report's symmetry line \
             says why. The variables are copy 0's coordinates; copy k is copy 0 turned k * 360 / copies \
             degrees about an axis fitted once to the start, which is moved onto the nearest \
             exact ring. Only the turn between copies is imposed, so the ring's radius and each \
             copy's tilt and spin relax. The energy is the whole assembly's, so a symmetric \
             minimum is a stationary point of the unconstrained model when every copy is \
             modelled alike; the report gives the gradient asymmetry that checks it. The build \
             moves the start and the phase gate's geometry onto the ring and gives every copy \
             each restraint any copy carries; the reduced pre-solves (rigid_stage, dom_bend, \
             bend_polish), which move each copy on its own, run from the ring and their result \
             is put back on it as the lowest-energy copy's own ring. It cannot break the \
             symmetry, so it cannot find an asymmetric minimum. Measured at the live propeller \
             shaft (2026-10-09): 6HB-C young facing 0.88 nm from 9ZCC (unconstrained 0.90), \
             mature 1.54 nm from 9SD9 (1.53), symmetric and unconstrained energies within 1 \
             pN*nm.",
        ),
    },
    FlagSpec {
        name: "xo_stage",
        get: |f| FlagValue::Bool(f.xo_stage),
        set: |f, v| v.boolean().map(|x| f.xo_stage = x),
        help: "solve::xobend - after the relax, a final crossover stage relaxed from its result",
        note: Some(
            "The final stage turns on the directional crossover bend (xo_bend_k), rests every \
             propeller record xo_propeller_offset_deg off the drawing at xo_propeller_scale, and \
             turns the domain-bend drive off; the model is otherwise the relax's own, rests drawn. \
             At crossovers the deposits' helices bend away from the helix they cross to, and \
             cross at a larger angle than the drawing's parallel helices; started from the \
             drawing these terms pull young 6HB-C out of its conformer, so they act once the fold \
             has found its basin. Measured on 7PTL, 7PTK, 7PTQ, 7PTS, the 5HT-B three-tile map \
             and the 6HB-C dimers.",
        ),
    },
    FlagSpec {
        name: "xo_final",
        get: |f| FlagValue::Bool(f.xo_final),
        set: |f, v| v.boolean().map(|x| f.xo_final = x),
        help: "solve::xobend - this relax is the final crossover stage (run by xo_stage)",
        note: Some(
            "Set by xo_stage on its second relax, with dom_bend off and propeller_scale = \
             xo_propeller_scale (Flags::final_stage). Set those yourself, with xo_stage off, on \
             a relax --start'ed from a relaxed result to run only that stage.",
        ),
    },
    FlagSpec {
        name: "xo_bend_k",
        get: |f| FlagValue::Float(f.xo_bend_k),
        set: |f, v| v.float().map(|x| f.xo_bend_k = x),
        help: "solve::xobend - crossover bend stiffness in the final stage, per rad^2",
        note: Some(
            "Harmonic about a bend of 8.4 degrees away from the partner helix (the deposits' \
             median, a built-in constant). Swept 1000 to 10000; 1000 is the value the \
             experimental-set comparison was judged at.",
        ),
    },
    FlagSpec {
        name: "natural_junction",
        get: |f| FlagValue::Bool(f.natural_junction),
        set: |f, v| v.boolean().map(|x| f.natural_junction = x),
        help: "solve::natural - crossovers at natural junctions leave the crossover family",
        note: Some(
            "By topology alone: a crossover junction whose two stack ends close one multi-way \
             loop of three or more stems with at least one unpaired nucleotide (kissing-loop \
             pairs and pairs between strands left out) takes no crossover angle, propeller, curl \
             or crossover-bend record. Perfect junctions (no unpaired nucleotide: every origami \
             crossover in the set) are unaffected. Adopted 2026-10-22 (H1, batch 5b-1); off in legacy_python.",
        ),
    },
    FlagSpec {
        name: "nick_bend_scale",
        get: |f| FlagValue::Float(f.nick_bend_scale),
        set: |f, v| v.float().map(|x| f.nick_bend_scale = x),
        help: "pipeline - bend stiffness factor at every true nick (seam bend triples)",
        note: Some(
            "One rule by topology: a coaxial seam (the stacked step across a strand break inside \
             a helix) where the broken strand's backbone is cut - a strand terminus on at least \
             one side, in a design or at a duplex join between copies alike - has its bend \
             triples on that strand at this factor of the helix's EI. Crossover exits (the strand \
             runs on, out of the helix, on both sides) keep the helix's EI. The stacking struts \
             themselves are unchanged. Adopted 2026-10-22 (H1, batch 5b-1); off in legacy_python.",
        ),
    },
    FlagSpec {
        name: "xo_propeller_offset_deg",
        get: |f| FlagValue::Float(f.xo_propeller_offset_deg),
        set: |f, v| v.float().map(|x| f.xo_propeller_offset_deg = x),
        help: "solve::propeller - offset on every propeller rest in the final stage, degrees",
        note: Some(
            "The deposits' crossing angle at crossovers exceeds the drawing's by about 16 \
             degrees on average; per-crossover deposit rests were too noisy to use.",
        ),
    },
    FlagSpec {
        name: "xo_propeller_scale",
        get: |f| FlagValue::Float(f.xo_propeller_scale),
        set: |f, v| v.float().map(|x| f.xo_propeller_scale = x),
        help: "solve::propeller - propeller_scale in the final stage",
        note: Some("Tested at 0.5 and 1.5 with the 16-degree offset; 1.5 was taken."),
    },
    FlagSpec {
        name: "stall_kicks",
        get: |f| FlagValue::Uint(f.stall_kicks),
        set: |f, v| v.uint().map(|x| f.stall_kicks = x),
        help: "pipeline - relaxes from a perturbed start when the final relax stalls; 0 is off",
        note: Some(
            "A stalled relax (gradient ratio above the converged range) is restarted from its \
             own end with every site displaced by a seeded Gaussian of stall_kick_nm, up to this \
             many times while it stays stalled. A kick is kept only if it converges where the \
             current result did not, or ends lower at the same status, so a converged result is \
             never touched and the outcome is deterministic. The report lists every kick.",
        ),
    },
    FlagSpec {
        name: "stall_kick_nm",
        get: |f| FlagValue::Float(f.stall_kick_nm),
        set: |f, v| v.float().map(|x| f.stall_kick_nm = x),
        help: "pipeline - standard deviation of a stall kick's per-site displacement, nm",
        note: Some(
            "Small against a base-pair step (0.28 nm): enough to leave a flat stretch of the \
             energy, not to change the fold.",
        ),
    },
    FlagSpec {
        name: "junction_state_workers",
        get: |f| FlagValue::Uint(f.junction_state_workers),
        set: |f, v| v.uint().map(|x| f.junction_state_workers = x),
        help: "session::solve_junction_states - conformers of a junction-state search solved at \
               once; 0 (adopted) chooses from the model's size and the machine's cores",
        note: Some(
            "Each conformer is an independent solve, so the kept result does not depend on this; \
             it sets how many cores the search takes. 0 chooses: one at a time for an assembled \
             model of 4000 nucleotides or more (session::CONFORMERS_ONE_AT_A_TIME_NT), each \
             solve spreading its terms over the standing threads (solve::pool); below that, up \
             to half the cores the machine reports, each solve on one core. A number is used as \
             given; above 1, each solve takes one core. Memory is not the limit: a conformer takes about 15 kB per nucleotide.",
        ),
    },
    FlagSpec {
        name: "junction_state_cut",
        get: |f| FlagValue::Float(f.junction_state_cut),
        set: |f, v| v.float().map(|x| f.junction_state_cut = x),
        help: "session::solve_junction_states - abandon a conformer above this many times the \
               lowest energy at the end of the rigid-body drive; 0 solves every conformer",
        note: Some(
            "Compared with the lowest among the conformer and those before it in the search's \
             order, so which conformers are abandoned depends on neither timing nor \
             junction_state_workers. 3 from two dimer searches (12 conformers): the kept \
             conformer was the lowest at that point in both; under this rule four were \
             abandoned, at 15.5x, and the worst of the rest sat at 2.8x. Earlier checkpoints misrank: at the end of the staged \
             relax the kept conformer sat 2.4x behind. An abandoned conformer is listed with \
             its ratio and never scored. Inert without dom_bend, like the other settings of a \
             stage that is off: no conformer reaches the checkpoint, so every one is solved.",
        ),
    },
    FlagSpec {
        name: "curl_polish",
        get: |f| FlagValue::Bool(f.curl_polish),
        set: |f, v| v.boolean().map(|x| f.curl_polish = x),
        help: "pipeline - continues a stalled final relax with curl's exact gradient",
        note: Some(
            "Under curl_frozen_axis curl descends a frozen-axis gradient, an approximation of its \
             energy; where that approximation is most of the gradient left, the relax stalls. A \
             stalled final relax (gradient ratio above the converged range) is then continued \
             with the exact gradient, before any stall kick, and kept on the same rule as a kick. \
             A relax that converges is never touched, and without curl_frozen_axis (every \
             shipped set) nothing is: the gradient already is the exact one.",
        ),
    },
    FlagSpec {
        name: "curl_frozen_axis",
        get: |f| FlagValue::Bool(f.curl_frozen_axis),
        set: |f, v| v.boolean().map(|x| f.curl_frozen_axis = x),
        help: "curl - the Python's frozen-axis gradient instead of the energy's own (opt-in)",
        note: Some(
            "Curl's gradient is the derivative of its energy: the axis refitted per evaluation \
             and differentiated through the fit. With this on it is the approximation the \
             Python descended, the axis frozen per evaluation and only the four flanking \
             nucleotides differenced; a relax descending it can stall where the approximation is \
             most of what is left (curl_polish then continues it with the exact difference). \
             Off in every shipped set, the legacy one included; kept for comparison with the \
             Python.",
        ),
    },
    FlagSpec {
        name: "quick_start",
        get: |f| FlagValue::Bool(f.quick_start),
        set: |f, v| v.boolean().map(|x| f.quick_start = x),
        help: "pipeline - from a supplied start shape, skip the start-up stages",
        note: Some(
            "For a relax that continues from a shape already relaxed, as Adjust's after an \
             edit: the rigid-body stage, the domain-bend drive, the bending polish and the \
             cage, rest, curvature-wall, axis-bend and twist-band continuations are skipped, \
             and the final relax runs at once on the assembled model. The model is the one the \
             stages hand on, bit for bit, since each writes its assembled values back when it \
             ends; only the start differs. Inert when the relax starts from the drawing: no \
             start shape, nothing skipped.",
        ),
    },
    FlagSpec {
        name: "curl_scale",
        get: |f| FlagValue::Float(f.curl_scale),
        set: |f, v| v.float().map(|x| f.curl_scale = x),
        help: "CurlTerm scale",
        note: Some(
            "Under curl_frozen_axis (opt-in) CurlTerm's frozen-axis finite-difference gradient \
             is NOT conservative, so a line search assuming g.d < 0 implies descent can stall, \
             and raising this makes an abnormal termination more likely; otherwise the gradient \
             is the energy's own. The adopted 0.05 (units::CURL_SCALE) was tuned against deposited \
             structures together with k_stack_scale and k_diagonal_bend, and halved from 0.1 on \
             a screen against 7PTL, 7PTK and EMD-13592; the legacy value is 0.5. Curl \
             must still outprice propeller rather than silence it: K_CURL * curl_scale stays \
             above K_PROPELLER * propeller_scale (70 against 37 adopted).",
        ),
    },
    FlagSpec {
        name: "kl_bend_balance_k",
        get: |f| FlagValue::Float(f.kl_bend_balance_k),
        set: |f, v| v.float().map(|x| f.kl_bend_balance_k = x),
        help: "BendBalanceTerm stiffness",
        note: Some(
            "MEASURED VALUE — the adopted config sets 8.0e4, the designer's pick from a ladder \
             as the first value giving smooth backbones.",
        ),
    },
    FlagSpec {
        name: "kl_coaxial_n_stem",
        get: |f| FlagValue::Uint(f.kl_coaxial_n_stem),
        set: |f, v| v.uint().map(|x| f.kl_coaxial_n_stem = x),
        help: "coaxial restraint — stems included either side of a loop",
        note: Some("How far along the flanking stems the alignment restraint reaches."),
    },
    FlagSpec {
        name: "kl_coax_axis",
        get: |f| FlagValue::Bool(f.kl_coax_axis),
        set: |f, v| v.boolean().map(|x| f.kl_coax_axis = x),
        help: "coaxial restraint on the stem helix axes, rested at the deposits' angle",
        note: Some(
            "ON by default. The centroid restraint measures the angle at the loop's centroid \
             between the two stems' centroids, and a sideways offset of the loop duplex reads \
             as a bend there: every layout-straight loop (stem axes at 180.0) reads 151.3, \
             and that is the rest it takes from the design. This restrains instead the angle \
             between the two hairpin stems' helix axes, each from the cross products of \
             consecutive rung differences over the same stem pairs and pointing away from \
             the loop, at 166.1 deg: the mean over 18 loops in PDB 7PTQ, 7PTS, 7PTL and 7PTK \
             (a helix fit gives 165.9 +/- 6.1 on the same loops). Same stiffness, cap and \
             kl_coaxial_scale as the centroid term, and it needs no formed loop. The loop is \
             rested at the bend it takes in the deposits rather than at the drawn geometry; \
             where the model holds a loop straighter, the origami holds it there. Scored \
             against the deposits by local C1' superposition (each loop with 8 nt either \
             side, each crossover with 4 nt, ties within 0.2 A): on 7PTQ, the \
             highest-resolution deposit, it fits better at 2 of 4 loops (1 tie, 1 worse) and \
             7 of 16 crossovers (7 ties, 2 worse); on 7PTS, 7PTL and 7PTK together it fits \
             worse more often than better (loops 2 better / 4 tie / 8 worse, crossovers \
             3 / 29 / 24). Whole-tile C1' RMSD moves 0.4-0.8 A either way. The centroid term \
             held its loops against 85-103 units of strain per tile, which this removes. \
             Each stem is read only through its stacked pairs (it stops at a bulge, crossover, \
             junction or the stem's end) and a loop with a stem under three stacked pairs is left \
             unrestrained.",
        ),
    },
    FlagSpec {
        name: "kl_coaxial_scale",
        get: |f| FlagValue::Float(f.kl_coaxial_scale),
        set: |f, v| v.float().map(|x| f.kl_coaxial_scale = x),
        help: "coaxial restraint scale",
        note: None,
    },
    FlagSpec {
        name: "kl_fixture_k",
        get: |f| FlagValue::OptFloat(f.kl_fixture_k),
        set: |f, v| v.opt_float().map(|x| f.kl_fixture_k = x),
        help: "fixture-cage stiffness",
        note: Some(
            "Unset uses the compiled KL_FIXTURE_K. Overriding it departs from the value the \
             reference energies are measured at.",
        ),
    },
    FlagSpec {
        name: "kl_half_all",
        get: |f| FlagValue::Bool(f.kl_half_all),
        set: |f, v| v.boolean().map(|x| f.kl_half_all = x),
        help: "add_kl_half_rigid — cage every half, not only the open ones",
        note: Some("Off cages only halves belonging to loops the solver has to close."),
    },
    FlagSpec {
        name: "kl_half_k",
        get: |f| FlagValue::Float(f.kl_half_k),
        set: |f, v| v.float().map(|x| f.kl_half_k = x),
        help: "half-cage stiffness",
        note: None,
    },
    FlagSpec {
        name: "kl_register_scale",
        get: |f| FlagValue::Float(f.kl_register_scale),
        set: |f, v| v.float().map(|x| f.kl_register_scale = x),
        help: "KLRegisterTerm scale",
        note: Some(
            "Lowering this weakens the register restraint, so the twist error the formed test \
             measures should rise. The test is a 5-degree threshold on twist register, not on \
             gap.",
        ),
    },
    FlagSpec {
        name: "kl_pose_scale",
        get: |f| FlagValue::Float(f.kl_pose_scale),
        set: |f, v| v.float().map(|x| f.kl_pose_scale = x),
        help: "KLPoseTerm scale",
        note: Some(
            "The pose term anchors on half A and restrains half B to the template. It is the \
             relative-placement half of the same restraint kl_register_scale drives.",
        ),
    },
    FlagSpec {
        name: "kl_stem_k",
        get: |f| FlagValue::OptFloat(f.kl_stem_k),
        set: |f, v| v.opt_float().map(|x| f.kl_stem_k = x),
        help: "stem-brace stiffness",
        note: Some(
            "Unset uses the compiled KL_STEM_K (5.0e4). configs/coax_off.toml pins 3.0e3 — 17x \
             softer — as a [constants] override, which is read onto this flag.",
        ),
    },
    FlagSpec {
        name: "plain_maxiter",
        get: |f| FlagValue::Uint(f.plain_maxiter),
        set: |f, v| v.uint().map(|x| f.plain_maxiter = x),
        help: "L-BFGS-B iteration cap on the plain route",
        note: Some(
            "Not physics: this cannot move the minimum, only whether the run reaches it. A run \
             that stops here is labeled iteration_cap and is NOT converged. Designs of a few \
             hundred nucleotides can need 20000+, so a low cap silently returns a non-minimum.",
        ),
    },
    FlagSpec {
        name: "propeller_scale",
        get: |f| FlagValue::Float(f.propeller_scale),
        set: |f, v| v.float().map(|x| f.propeller_scale = x),
        help: "PropellerTerm scale",
        note: Some(
            "The adopted 0.15 (0.25 before 2026-09-29, and in the legacy set) keeps the \
             effective propeller stiffness (K_PROPELLER * 0.15) below the effective curl \
             stiffness (K_CURL * curl_scale) on purpose: curl must outprice propeller, not \
             silence it.",
        ),
    },
    FlagSpec {
        name: "twist_scale",
        get: |f| FlagValue::Float(f.twist_scale),
        set: |f, v| v.float().map(|x| f.twist_scale = x),
        help: "TwistTerm scale",
        note: None,
    },
    FlagSpec {
        name: "twist_under_penalty",
        get: |f| FlagValue::Float(f.twist_under_penalty),
        set: |f, v| v.float().map(|x| f.twist_under_penalty = x),
        help: "TwistTerm — the undertwist multiplier",
        note: Some(
            "Prices undertwist differently from overtwist. Relevant to the KL twist register: \
             the coarse KL template is UNDERwound at 19.1 deg/bp against 28-30 in the deposits, \
             which is why a loop can read 0 formed with every gap closed.",
        ),
    },
    FlagSpec {
        name: "twist_axis",
        get: |f| FlagValue::Text(f.twist_axis.as_str().to_string()),
        set: |f, v| {
            f.twist_axis = crate::solve::twist::TwistAxis::parse(&v.text()?)?;
            Ok(())
        },
        help: "solve::twist — which chord the per-step rung rotation is measured about",
        note: Some(
            "one_turn (the DEFAULT and the adopted setting) measures about the chord between \
             rung midpoints eleven steps apart — one A-form turn, so the midpoint spiral \
             cancels — reads true twist at unit gain, uses k = C/h, and restrains only stacks \
             of 8 bp or more. midpoint (the legacy observable) measures about the chord between \
             the step's two rung midpoints, which sit 0.4-0.7 nm off the A-form axis, so it reads \
             37.2 deg/step on a stem whose true twist is 32.3 and is calibrated through \
             TWIST_OBS_GAIN. The choice CHANGES THE ANSWER.",
        ),
    },
    FlagSpec {
        name: "reference_dat",
        get: |f| FlagValue::OptText(f.reference_dat.clone()),
        set: |f, v| v.opt_text().map(|x| f.reference_dat = x),
        help: "the sibling design's `.dat`, supplying the KL template",
        note: Some(
            "A path, owned by the Design tab's reference chooser rather than the parameter \
             panel. Renders as no key at all when unset.",
        ),
    },
    FlagSpec {
        name: "reference_txt",
        get: |f| FlagValue::OptText(f.reference_txt.clone()),
        set: |f, v| v.opt_text().map(|x| f.reference_txt = x),
        help: "the sibling of reference_dat; the pair is set and cleared together",
        note: Some("As reference_dat: a path, not a parameter."),
    },
    FlagSpec {
        name: "kl_template_source",
        get: |f| FlagValue::Text(f.kl_template_source.as_str().to_string()),
        set: |f, v| {
            f.kl_template_source = crate::model::build::TemplateChoice::parse(&v.text()?)?;
            Ok(())
        },
        help: "model::build::build_case — which KL template family is built",
        note: Some(
            "motif (the DEFAULT and the adopted setting) cages EVERY loop — closed at build \
             or open — on every pair among its 12 sites at the deposited kissing-loop \
             motif's center-of-mass distances (model::kl_motif, from PDB 7PTQ); a closed \
             loop's built rung and diagonal stack edges are omitted so the cage is the only \
             restraint on those pairs. The same coordinates are the register/pose Kabsch \
             template and the formed test's twist profile and gap target; it needs no \
             reference and refuses a loop of more than 6 pairs. coarse \
             (the legacy setting) lifts the template off a formed loop in this design or a \
             sibling reference; choosing it also needs kl_weld_motif = false. deposited and \
             deposited+intra build it from three baked constants, index-free, so they need NO \
             reference design. coarse+intra still needs a formed loop. The choice CHANGES THE \
             ANSWER: coarse and deposited give materially different KL twist, so no two are \
             interchangeable. Under every choice but motif, pre-closed loops keep their built \
             geometry and only open loops are caged; RelaxationCase::cage records which loops the \
             cage reached.",
        ),
    },
    FlagSpec {
        name: "kl_weld_motif",
        get: |f| FlagValue::Bool(f.kl_weld_motif),
        set: |f, v| v.boolean().map(|x| f.kl_weld_motif = x),
        help: "model::kl_motif::weld_edges — extends the motif cage to the stem terminal pairs",
        note: Some(
            "ON by default. With kl_template_source = motif, cages each caged loop's 12 \
             sites (every loop, closed at build or open) together with the two terminal base \
             pairs of each abutting stem (20 sites, \
             190 pairs) at the motif's center-of-mass distances, so the loop is locked to the \
             stem ends, weld twist included, without a twist-term weld step. The unpaired \
             flank between loop and stem is not caged (kl_release_flank governs it). A stem \
             with fewer than two pairs is caged as far as it exists and reported. Refused with \
             any other template (it would be a silent no-op) and with kl_formed_rest: a config \
             choosing either must set kl_weld_motif = false explicitly.",
        ),
    },
    FlagSpec {
        name: "kl_template",
        get: |f| FlagValue::Text(f.kl_template.as_str().to_string()),
        set: |f, v| {
            f.kl_template = crate::model::kl_library::KlTemplate::parse(&v.text()?)?;
            Ok(())
        },
        help: "model::kl_motif::Geometry - the six-pair KL motif's geometry: tilted or deposit",
        note: Some(
            "tilted (the DEFAULT) reads the four 7PTQ loops on the bead footing rnatwine import \
             gives them (loop and flank sites, distance-averaged, each then averaged with the \
             loop's two-fold image of its partner) and places each stem's two welded pairs as \
             the model's own ideal A-form unit at one tilt against the kiss axis, the mean of \
             7PTQ's two (15.4 deg), stem J the two-fold image of stem I: the weld holds the \
             stems where the deposit has them, on the model's own helix, and the template is \
             exactly two-fold symmetric, so a six-pair loop (read from its lower-numbered half) \
             builds the same whichever half a design declares first. deposit (the legacy value) \
             reads every site through the C1' -> COM footing map, whose stem sites sit on the \
             loop's frame, and each loop as declared. Every cage, weld, flank, register and \
             formed-test reference of a six-pair loop comes from the one geometry. Inert \
             without kl_template_source = motif. Adopted 2026-10-23 (H2, batch 5b-2; one \
             symmetric tilt, BA); deposit in legacy_python.",
        ),
    },
    FlagSpec {
        name: "kl_bkl_motif",
        get: |f| FlagValue::Bool(f.kl_bkl_motif),
        set: |f, v| v.boolean().map(|x| f.kl_bkl_motif = x),
        help: "model::bkl_motif — the deposited branched-KL motif scores and cages bKLs",
        note: Some(
            "ON by default. With kl_template_source = motif, every loop the dot-bracket \
             classifies as a branched kissing loop (one half a hairpin loop, the other a \
             bulge in a continuous helix whose closing pairs join consecutive nucleotides \
             of the opposite strand) takes its 12-site cage, register/pose template, formed \
             twist profile and gap target from the bKL motif (PDB 8TVZ, model::bkl_motif) \
             instead of the KL motif (PDB 7PTQ). Under kl_weld_motif its weld cage reaches \
             the hairpin stem and the helix 3' of the bulge at the loop stiffness and the \
             helix 5' of the bulge — the branch, at 118 degrees — at K_BKL_BRANCH, 30 times \
             softer. A loop the classifier calls a bKL whose roles cannot be read off the \
             pair list stays on the KL motif and is named in the cage line with the reason. \
             Standard KLs are untouched. Refused with any other template: the bKL motif \
             replaces the KL motif loop by loop and has nothing to replace elsewhere; set \
             kl_bkl_motif = false with such a template.",
        ),
    },
    FlagSpec {
        name: "kl_context_select",
        get: |f| FlagValue::Bool(f.kl_context_select),
        set: |f, v| v.boolean().map(|x| f.kl_context_select = x),
        help: "model::kl_library::select - choose a four-pair loop's motif by where its halves \
               sit, not by its length",
        note: Some(
            "ON by default. Under kl_template_source = motif, a loop of four pairs or fewer is \
             caged on the aKL motif only when both halves lie in an aKL bulge: a 9-nt strand \
             between same-direction runs of 4 or more pairs, one unpaired nucleotide, the four \
             kissing nucleotides and the 4-nt tail that holds the A-minor run. A loop no \
             four-pair family fits is refused with both halves' shapes, so it is never caged on \
             a template its context does not fit; kl_family declares a family for it. Loops of \
             six and seven pairs keep the entry for their length, and a bKL is chosen by its own \
             classification. FALSE chooses by length alone: every loop of four pairs or fewer \
             on the aKL motif. Inert under any other template, which cages every loop on one \
             template.",
        ),
    },
    FlagSpec {
        name: "kl_hih_motif",
        get: |f| FlagValue::Bool(f.kl_hih_motif),
        set: |f, v| v.boolean().map(|x| f.kl_hih_motif = x),
        help: "model::hih_motif - the pRNA hand-in-hand motif (PDB 7JQQ) cages a bulge strand \
               kissing a hairpin loop",
        note: Some(
            "ON by default. A four-pair loop whose one half ends a 6-9 nt bulge strand and whose \
             other half lies in a 5-7 nt hairpin loop (closing stem of 2 or more pairs, at most \
             one nucleotide after the four kissing ones) is chosen as hih by kl_context_select, \
             or by a kl_family declaration. It takes a 16-site cage from the consensus of the \
             five 7JQQ interfaces: the kissing core, the pairs either side of the bulge and the \
             hairpin's two stem pairs. The five other bulge nucleotides stay free, so the kink \
             of the bulge's parent helix comes from the elastics and the assembly. The formed \
             test reads its own twist profile at 7.5 degrees. The import reads such a crossing \
             as a loop instead of releasing and locking it. FALSE leaves the family out: such a \
             loop is refused under kl_context_select, and the import locks it.",
        ),
    },
    FlagSpec {
        name: "kl_family",
        get: |f| FlagValue::Text(f.kl_family.clone()),
        set: |f, v| {
            let t = v.text()?;
            crate::model::kl_library::parse_declarations(&t)?;
            f.kl_family = t;
            Ok(())
        },
        help: "model::kl_library - kissing-loop families declared per loop or site key, \
               KEY:FAMILY comma-separated",
        note: Some(
            "Empty by default. Each entry names a loop key, a site key (a join through the site \
             takes it) or a join's own key, and a family: a four-pair family (aKL or hih), or \
             aform. A declaration of hih needs one hairpin-loop half and one strand half, and \
             either four-pair family is refused when the loop's context fits the other. A \
             declaration decides a loop of four pairs or fewer whatever kl_context_select reads, \
             so a loop whose context fits no family can still be built. A four-pair family \
             declared on a longer loop, or on a join on the plain duplex register, is refused, \
             and so is any declaration under a template other than motif. aform cages the loop as \
             an ideal A-form helix of its own length, registered and tested on it at the default \
             tolerance, with no stem welded: any loop of any length or context may be declared \
             on it, and nothing else chooses it. A key naming no loop or site of the design is \
             refused when the design is built.",
        ),
    },
    FlagSpec {
        name: "kl_cage_ramp",
        get: |f| FlagValue::Bool(f.kl_cage_ramp),
        set: |f, v| v.boolean().map(|x| f.kl_cage_ramp = x),
        help: "solve::cageramp — stiffness continuation for loops built far from the cage",
        note: Some(
            "ON by default. When any caged loop's built geometry is farther than \
             CAGE_RAMP_TRIGGER_NM from one of its cage rests, the motif cage, weld and \
             branch stiffnesses are scaled through CAGE_RAMP_STAGES (1e-3, 1e-2, 1e-1), each \
             stage relaxed from the previous one under a bounded iteration cap, then restored \
             exactly for the final relax, whose options are the plain fold's. Rest lengths \
             never change. A design with no such loop skips the ramp and solves identically \
             to kl_cage_ramp = false. The stages taken are reported beside the four metrics.",
        ),
    },
    FlagSpec {
        name: "kl_cage_ramp_converge",
        get: |f| FlagValue::Bool(f.kl_cage_ramp_converge),
        set: |f, v| v.boolean().map(|x| f.kl_cage_ramp_converge = x),
        help: "solve::cageramp - run each ramp stage of an assembly to its solver termination",
        note: Some(
            "ON by default (adopted 2026-10-09; off in the legacy set). Read only for an \
             [assembly] of more than one copy, and only when kl_cage_ramp runs: each stage of the \
             stiffness ramp relaxes to its solver termination instead of stopping at \
             CAGE_RAMP_STAGE_MAXITER (3000) iterations. Every stage of every assembly stopped at \
             that cap, so where a stage stopped, and the minimum the final relax reached, \
             depended on how far the copies started from closing. Converged, the assemblies of \
             the 2026-10-09 set relax lower: TetGI-T trimer 79.23 -> 79.22 pN*nm and 1.95 -> \
             1.53 nm from the C3 ring rebuilt from 7R6N; type-1 dimer 564.03 -> 563.85 and 1.54 \
             -> 1.50 nm from 9SD9; type-2 dimer 623.11 -> 620.98 but 0.88 -> 1.18 nm from 9ZCC \
             by shape (its facing search kept 3 nm instead of 5; barrel spacing 10.6 -> 8.8 nm, \
             PDB 9.9; axis 29 -> 66 deg, PDB 31), its offsets ending within 1.7-4.7 pN*nm of \
             each other under either protocol (with clasp_joins on). Runs take up to 2.7 times \
             longer (type-1, with its conformer search). A single copy keeps the capped stages.",
        ),
    },
    FlagSpec {
        name: "backbone_wall",
        get: |f| FlagValue::Bool(f.backbone_wall),
        set: |f, v| v.boolean().map(|x| f.backbone_wall = x),
        help: "solve::elastic::WallBand on every backbone-class stretch edge",
        note: Some(
            "ON by default. Each backbone-class edge (every covalent step that is not a \
             crossover: helix, loop, linker, weld and flank steps alike) stays harmonic at \
             K_BACKBONE while its length is within [rest - 0.11, rest + 0.24] nm — the \
             deposit envelope units::COVALENT_STEP_LOWER_NM..UPPER_NM ([0.40, 0.75] nm for a \
             standard 0.51 nm step) — and beyond either limit pays an added quadratic at \
             units::K_COVALENT_WALL, continuous in value and slope at the limit. Crossover \
             edges keep the saturating band; added cage and brace edges are never walled. \
             The report counts covalent steps outside their band before and after the relax \
             whether or not the wall is on.",
        ),
    },
    FlagSpec {
        name: "coaxial_seam_stack",
        get: |f| FlagValue::Bool(f.coaxial_seam_stack),
        set: |f, v| v.boolean().map(|x| f.coaxial_seam_stack = x),
        help: "model::stacking::coaxial_seams — stack steps across design-coaxial seams",
        note: Some(
            "ON by default. Where the last pair of one helical segment and the first pair of \
             another are joined by a covalent step and stacked end to end at build (pair \
             midpoints within units::COAXIAL_STEP_MID_NM, rung vectors within \
             COAXIAL_STEP_RUNG_DEG — the crossover classifier's coaxial test), the seam gets what \
             a within-segment step has: the twist-dominant and bend-sensitive diagonals at built \
             rests and stack stiffness, the two bending triples on the strand the chain does not \
             continue through, and membership of one merged run for the twist term (one-turn \
             chords cross the seam). Segment identity is kept for every other term and for the \
             report. A seam whose four nucleotides lie in a KL coaxial stem run is left to that \
             term; a diagonal already present as a brace or cage edge is not doubled. Without it \
             a seam is one backbone edge and a 300 pN/nm junction strut, and hinges freely.",
        ),
    },
    FlagSpec {
        name: "kl_flank_motif",
        get: |f| FlagValue::Bool(f.kl_flank_motif),
        set: |f, v| v.boolean().map(|x| f.kl_flank_motif = x),
        help: "model::kl_motif::flank_edges / bkl_motif::flank_edges — the flank cage",
        note: Some(
            "ON by default. Extends the weld cage (kl_weld_motif; does nothing without it) to the \
             unpaired nucleotides between a caged loop and its stems, in the motif's own context \
             only: for a KL the two 5' and one 3' flank of each half (six sites, PDB 7PTQ), \
             all-pairs against loop, stem and flank sites at K_KL_PHYSICAL; for a bKL the \
             hairpin's second 5' flank and 3' flank at K_KL_PHYSICAL and the bulge's 3' flank at \
             K_BKL_FLANK_J3 (PDB 8TVZ; its first 5' flank is not reproducible between the two \
             instances and stays uncaged). Every covalent step between two motif sites — loop, \
             stem and flank steps alike — has its backbone edge rested on the motif distance and \
             carries a cage edge at that rest, so the 0.71 nm step from the second 5' flank into \
             the first loop nucleotide is held there, not pulled to 0.51. A caged flank \
             nucleotide is a motif-governed site: no built-rest brace touches it, and \
             kl_release_flank does not decide it; flanks the motif does not reach stay under \
             kl_release_flank.",
        ),
    },
    FlagSpec {
        name: "axis_bend",
        get: |f| FlagValue::Bool(f.axis_bend),
        set: |f, v| v.boolean().map(|x| f.axis_bend = x),
        help: "solve::axisbend — per-step axis curvature as a harmonic about the built value",
        note: Some(
            "ON by default, and adopted only as a pair with crossover_uncapped: alone it \
             worsens the kinking metric. Prices helix-axis bending directly, on the same comb \
             observable the curvature wall reads but with a two-sided quadratic about each \
             window's BUILT curvature instead of a one-sided barrier above a ceiling, so a local \
             kink costs as much as the smooth bend it replaces. Without it the stack truss has \
             an effective bending persistence length of 14-16 nm against dsRNA's 60, and \
             the cheap mode is per-step shear rather than bending. Stiffness is the \
             persistence length the truss does NOT supply \
             (solve::axisbend::AXIS_BEND_LP_NM 38.9 nm), since energy terms add at fixed \
             deformation; the measured total is asserted at two bend amplitudes. Read at \
             the per_step reduction whatever curvature_scale says, because the rod energy \
             is a sum over steps. The relax reaches full stiffness through \
             AXIS_BEND_RAMP_STAGES (1e-3, 1e-2, 1e-1), each stage capped and reported, \
             because a structure that has to reorganize globally cannot do it against the \
             calibrated constant. Attaching the term also splits every stack at its \
             register breaks, so that splitting is part of the default path. Refused \
             together with curvature_wall, whose harmonic prices the same observable about \
             zero.",
        ),
    },
    FlagSpec {
        name: "ss_linker_free",
        get: |f| FlagValue::Bool(f.ss_linker_free),
        set: |f, v| v.boolean().map(|x| f.ss_linker_free = x),
        help: "solve::elastic::ElasticModel::set_ss_linker_edges — softened one-sided ss steps",
        note: Some(
            "OFF by default: on the acceptance panel it costs a genuine minimum on one \
             design and worsens the kinking metric on two, which the other two \
             stiffness-hierarchy flags do not. A backbone step whose BOTH endpoints are \
             unpaired in the \
             dot-bracket has its stretch stiffness multiplied by units::SS_LINKER_K_RATIO \
             (0.568, the ratio of deposited unpaired to paired step variance), its harmonic \
             made one-sided above the ABSOLUTE ceiling units::SS_LINKER_STEP_UPPER_NM \
             (0.862 nm, the deposits' unpaired 99th percentile), and its wall replaced by \
             an absolute floor at units::COVALENT_STEP_LOWER_NM. The defect it addresses is \
             the rest: a linker rests at whatever length the design drew it, up to 1.02 nm, \
             and the rest-relative band moves with that rest, so an over-long linker is \
             both unpriced and unable to shorten. A step with ONE unpaired endpoint is the \
             hinge's anchor and is untouched. Needs backbone_wall: the floor is a wall \
             entry, and without the wall nothing bounds a freed step from below.",
        ),
    },
    FlagSpec {
        name: "crossover_uncapped",
        get: |f| FlagValue::Bool(f.crossover_uncapped),
        set: |f, v| v.boolean().map(|x| f.crossover_uncapped = x),
        help: "solve::crossover — drop the crossover term's saturation cap",
        note: Some(
            "ON by default, and adopted only as a pair with axis_bend: alone it worsens \
             the kinking metric on three panel designs, and the harmonic holding the \
             curvature is what removes that objection. It reaches the crossover instance \
             only — the KL coaxial \
             instance is constructed with its own KL_COAX_CAP_KCAL and does not read this \
             flag. Capped, the angle term is bounded at CROSSOVER_CAP_KCAL (3.4 kcal/mol) \
             and a crossover past saturation exerts almost no restoring torque, while the \
             crossover DISTANCE edge stays an uncapped quadratic; the model therefore \
             cannot twist a crossover in preference to straining it. Uncapped is the pure \
             quadratic the cap is an exponential softening of: the band \
             (NATURAL_BEND_LO_DEG..HI_DEG) and CROSSOVER_K_BAND are unchanged, and inside \
             the band the term is still free.",
        ),
    },
    FlagSpec {
        name: "rigid_stage",
        get: |f| FlagValue::Bool(f.rigid_stage),
        set: |f, v| v.boolean().map(|x| f.rigid_stage = x),
        help: "solve::rigid::stage_positions - a staged rigid-body drive before the fold",
        note: Some(
            "OFF by default. Three things make it a drive rather than a per-helix rigid \
             relax, and the first two are what let it rotate anything. (1) Stacks are grouped \
             into DOMAINS by mechanical connectivity (solve::junction::domain_groups: crossover and inter-stack \
             backbone edges plus coaxial junctions), so a domain turns as one body instead \
             of each helix turning against its neighbors. (2) Every unpaired nucleotide is \
             bound to the domain its backbone reaches, so a cage pull becomes a TORQUE on \
             that domain; unbound, the loop travels along its own tether and the domain \
             never moves - the report prints the reduced gradient either way and the two \
             blocks differ by orders of magnitude. (3) The cage stiffness is walked through \
             rigid_stage_schedule with a bounded relax per stage. It is not physics: the \
             schedule runs on a COPY of the model, the final stage is at the \
             assembled stiffness, and the reported cage drift is the assertion that nothing \
             scaled reaches the relax that follows. A handoff pose above the built energy is \
             refused and the built geometry handed on instead.",
        ),
    },
    FlagSpec {
        name: "rigid_stage_maxiter",
        get: |f| FlagValue::Uint(f.rigid_stage_maxiter),
        set: |f, v| v.uint().map(|x| f.rigid_stage_maxiter = x),
        help: "solve::rigid - iteration budget of ONE stage of the staged drive",
        note: Some(
            "Per STAGE, not for the whole drive, and a cap rather than a target: upstream \
             runs each stage to its own solver termination. Defaults to plain_maxiter's \
             value. A stage that spends its budget is labeled iteration_cap, which is a \
             truncated warm start and not a failure. Refused at 0 together with \
             rigid_stage = true: zero iterations per stage would hand back the built \
             geometry and make the flag a silent no-op, which rigid_stage = false already \
             expresses.",
        ),
    },
    FlagSpec {
        name: "rigid_stage_schedule",
        get: |f| FlagValue::Text(f.rigid_stage_schedule.as_str().to_string()),
        set: |f, v| {
            f.rigid_stage_schedule = crate::solve::rigid::StageSchedule::parse(&v.text()?)?;
            Ok(())
        },
        help: "solve::rigid::StageSchedule - which cage schedule the staged drive walks",
        note: Some(
            "\"ramp\" (the default) walks the cage at 60, 300, 1000 and 3000 pN/nm - the \
             upstream kissing-loop schedule, expressed as multiples of K_KL_PHYSICAL so the \
             weld and branch cages keep their own hierarchy - and then runs a fifth stage at \
             the assembled stiffness. Every scaled stage is BELOW the assembled value: the \
             schedule is a conditioning device, not an elevation, because solving straight \
             at full strength starts the objective eleven decimal digits above a meaningful \
             step. \"full\" is one stage at the assembled stiffness. Upstream measured \"full\" \
             to beat the ramp once the stacks are grouped into domains, on the grounds that \
             the force imbalance is what locates the closed state and weakening it lets the \
             solve settle in a minimum the flexible stage cannot leave; both are offered \
             because that measurement was taken on one design.",
        ),
    },
    FlagSpec {
        name: "dom_bend",
        get: |f| FlagValue::Bool(f.dom_bend),
        set: |f, v| v.boolean().map(|x| f.dom_bend = x),
        help: "solve::dombend::dombend_positions - a domain-bend drive before the fold",
        note: Some(
            "ON by default. The upstream parameterization, which rigid_stage is the \
             bend-free restriction of: six parameters per DOMAIN (three rotation in radians, \
             three translation in nm), TWO per helical stack (a Cartesian bend vector in \
             degrees of total stack bend, driving an isometric bend of that helix), and three \
             per unpaired nucleotide left loose. Domains come from \
             solve::junction::domain_groups over the SAME stack list the bodies are taken \
             from - helix_segments at min_bp - which is what makes a group index name the \
             helix it is applied to. Every unpaired nucleotide reachable along the backbone \
             is bound to its domain, so a cage pull becomes a torque rather than travel along \
             a loop's own tether. The cage stiffness is then walked through the upstream \
             kissing-loop ramp (60, 300, 1000, 3000 pN/nm as multiples of K_KL_PHYSICAL, then \
             the assembled stiffness) with a bounded relax per stage, and each stage reports \
             its stiffness, iterations, energy and DOMAIN POSE. Like rigid_stage it is not \
             physics: the schedule runs on a COPY of the model, the last stage is at the \
             assembled stiffness, the reported cage drift is the assertion that nothing \
             scaled reaches the relax that follows, and a handoff pose above the built energy \
             is refused. Upstream bounds the bend block with a box at MAX_DEG_PER_BP (5 deg/bp); \
             this L-BFGS takes no bounds, so the bend passes through a soft-knee limiter \
             instead (dombend::bounded_bend): exact to 10 deg/bp, saturating at 15, where the \
             bend map stops giving a helix the relax can take on. Every stage reports the \
             largest per-base-pair bend and how many stacks the limiter holds near 15.",
        ),
    },
    FlagSpec {
        name: "dom_bend_schedule",
        get: |f| FlagValue::Text(f.dom_bend_schedule.as_str().to_string()),
        set: |f, v| {
            f.dom_bend_schedule = crate::solve::rigid::StageSchedule::parse(&v.text()?)?;
            Ok(())
        },
        help: "solve::rigid::StageSchedule - which cage schedule the domain-bend drive walks",
        note: Some(
            "\"ramp\" is the DEFAULT here and is the upstream staged schedule. Upstream's own \
             domain-grouping documentation asks for the opposite - that a domain solve not be \
             paired with a fractional kissing-loop ramp, because the unsatisfied clasp is the \
             driving force that locates the fold and a gentle ramp dissipates it before the \
             domains have turned. On THIS model the measurement goes the other way: across the \
             test panel \"full\" costs up to +102.8% energy and more hard clashes where \"ramp\" \
             costs at most +5.6%, so the default follows the measurement. \"full\" runs ONE stage \
             at the assembled stiffness and is kept for comparison. Note what the ramp schedule \
             is: KL_SCHEDULE's 60, 300, 1000 and 3000 pN/nm against K_KL_PHYSICAL = 3.0e4 are \
             FRACTIONS 0.002, 0.01, 0.0333 and 0.1, so upstream's own ramp is the fractional kind \
             and never reaches full strength inside the staged loop. The assembled stiffness is \
             added as a final stage either way, so no handoff is taken from a scaled cage.",
        ),
    },
    FlagSpec {
        name: "dom_bend_precondition",
        get: |f| FlagValue::Bool(f.dom_bend_precondition),
        set: |f, v| v.boolean().map(|x| f.dom_bend_precondition = x),
        help: "solve::dombend::DomainBendModel::domain_scales - per-parameter length \
               scales for the reduced solves",
        note: Some(
            "ON by default, and upstream's own preconditioner. A rotation parameter is in \
             radians and moves a nucleotide by its lever arm in nm; a translation is \
             already in nm, so unscaled the two differ by the body's radius and bodies \
             differ from each other by their size. The reduced gradient at the built \
             geometry spans four decades between the domain, bend and loose blocks on \
             every design in the panel, which no single line-search step length \
             accommodates, and an unpreconditioned L-BFGS spends its iterations searching \
             for one. Solving in z = q / scales puts every parameter on a common nm \
             footing; the objective, the model and the returned iterate are unchanged, so \
             this is conditioning and not physics. The lever arm is measured over a \
             domain's NUCLEOTIDES: per-stack centroid offsets are identically zero for a \
             single-stack domain and send those rotations to the floor, scaling them by \
             1e3 instead of damping them. OFF reproduces the unscaled solve.",
        ),
    },
    FlagSpec {
        name: "dom_bend_stage_stall",
        get: |f| FlagValue::Float(f.dom_bend_stage_stall),
        set: |f, v| v.float().map(|x| f.dom_bend_stage_stall = x),
        help: "solve::dombend - relative-progress exit for one stage of the domain-bend \
               drive",
        note: Some(
            "A stage is stopped once its energy drop per iteration falls below this \
             fraction of the rate it opened at, measured over blocks of \
             DOM_BEND_STAGE_BLOCK iterations by an observer riding the minimizer - so \
             nothing is restarted and the correction-pair memory is never discarded. \
             Relative to the stage's own opening rate rather than absolute: the stages \
             differ by four decades in energy and the designs by two in size, so no \
             absolute rate means the same thing on two of them. The default is the end of \
             the plateau of the panel's worst forgone-work curve, which is measured, not \
             chosen - see DOM_BEND_STAGE_STALL. A stage stopped this way is labeled \
             iteration_cap, since it is a bounded stop short of a minimum, and the drive's \
             own exit column says stalled. 0 runs every stage to its solver termination or \
             its cap.",
        ),
    },
    FlagSpec {
        name: "dom_bend_copy_domain",
        get: |f| FlagValue::Bool(f.dom_bend_copy_domain),
        set: |f, v| v.boolean().map(|x| f.dom_bend_copy_domain = x),
        help: "solve::dombend - one extra rigid domain per assembled copy, on top of the \
               per-stack domains",
        note: Some(
            "Inert unless a config declares more than one copy: with no assembly block there \
             is no copy partition, the parameter vector gains nothing and the drive is unchanged. \
             With copies, the per-stack domains scale linearly with the copy count - five domains \
             per copy on a two-connector tile - so a whole-copy rigid motion, which is exactly \
             the motion a ring needs to resolve a winding mismatch, is reachable only as a \
             coordinated motion of five separate six-parameter blocks. The extra block is a \
             six-parameter handle on each copy applied ON TOP of its domains, not instead of \
             them; both of its halves take the domain lever-arm rule and are then divided by the \
             number of domains the copy carries, since a rigid copy motion is the motion those \
             domains would make together and its gradient is their sum. OFF by default because \
             the improvement it makes is upstream of where the trouble is: measured on a ring \
             panel it cuts the drive's hand-off energy by three orders of magnitude at every \
             size, and the Cartesian continuation then fails its first line search at most sizes, \
             because the poses it reaches carry restraint terms whose analytic gradient is \
             decades above the directional derivative the energy actually has there. Turn it on \
             to measure a drive hand-off, not to get a converged fold.",
        ),
    },
    FlagSpec {
        name: "assembly_join_duplex",
        get: |f| FlagValue::Bool(f.assembly_join_duplex),
        set: |f, v| v.boolean().map(|x| f.assembly_join_duplex = x),
        help: "model::assembly::join_geometry - force the plain A-form duplex register on \
               every synthesized join, overriding the choice by arm type",
        note: Some(
            "FALSE, the default, chooses the register by ARM TYPE from where the paired core \
             sits in the declared loop. A palindromic cap whose shorter flank is 5' is the \
             INVERTED kissing loop: its flanks are swapped relative to the deposit motif, it does \
             not stack coaxially, and it takes linker + ideal duplex + linker. A palindromic cap \
             with the longer flank 5' (the 5'-AA-core-A-3' coaxial 180 loop) and a uniquely \
             partnered couple take the kl_library entry for their length - a 4 bp couple reaches \
             the aKL orphan-helix motif. Choosing by length alone would give the inverted caps \
             the coaxial deposit motif. TRUE forces the straight duplex everywhere; on 4 bp \
             couples that folds each partner back across the other. Joins on the duplex register \
             are also left out of the KL weld and flank cages, which hold the stems in the \
             coaxial deposit geometry: an inverted-cap self-join held by them is strained on the \
             arms whose drawn step follows the cap.",
        ),
    },
    FlagSpec {
        name: "assembly_join_stack",
        get: |f| FlagValue::Bool(f.assembly_join_stack),
        set: |f, v| v.boolean().map(|x| f.assembly_join_stack = x),
        help: "pipeline::joint_stack - stack each duplex join between copies across its two \
               nicks, as the same duplex drawn in one design",
        note: Some(
            "OFF by default. TRUE makes each duplex join between copies (a sticky end, an \
             inverted cap) one more stack segment with a seam at each nick, and every stack \
             record across it rests where the join is seated; a join the phase gate reads open \
             where the solve starts waits for the final crossover stage. It is off because \
             closed tubes regress with it on: they relax to higher energies, and some end far \
             from a minimum. FALSE leaves each join a helix of its own.",
        ),
    },
    FlagSpec {
        name: "assembly_place_all_joins",
        get: |f| FlagValue::Bool(f.assembly_place_all_joins),
        set: |f, v| v.boolean().map(|x| f.assembly_place_all_joins = x),
        help: "model::assembly::place_copies - place each copy by one rigid fit over every join \
               it has with copies already placed, with no agreement limit",
        note: Some(
            "ON by default. FALSE fits a copy only to its joins with the copy the walk reached \
             it from, and admits a second such join only while the fit stays within one rung; \
             a join to any other placed copy, and one past the rung, starts open and is left \
             to the relaxation. TRUE fits it to every join it has with any placed copy, all \
             together, so a copy that closes a 2x2 block of a lattice, or the second loop \
             between two tiles, starts at the best compromise. A ring is unchanged (its placement \
             is the ring's own), and so is every single-copy run (nothing is placed).",
        ),
    },
    FlagSpec {
        name: "assembly_junction_states",
        get: |f| FlagValue::Text(f.assembly_junction_states.as_str().to_string()),
        set: |f, v| {
            f.assembly_junction_states = JunctionStates::parse(&v.text()?)?;
            Ok(())
        },
        help: "session::solve_junction_states - \"dimers\" (adopted) or \"all\" solves an assembly \
               in every stacking state of the four-way junctions next to its joined sites and \
               keeps the lowest energy; \"off\" keeps every junction as drawn",
        note: Some(
            "\"dimers\" by default: two-copy assemblies only, since the search costs one solve \
             per state; \"all\" extends it to larger assemblies, \"off\" (the legacy set) disables \
             it. A four-way junction stacks its four helix ends in two pairings; the \
             drawing fixes one, and a copy joined through a loop on one of the junction's arms \
             can favor the other (the junction pivots, every end staying stacked). TRUE builds \
             each terminal junction whose moving pieces carry a joined site in both states \
             (model::junction_state::pivot - the other state from the drawn junction's own stack \
             and crossover geometry), solves every combination, and keeps the \
             lowest-energy converged solve. A junction whose pivot would open a loop the \
             drawing closes within the copy is kept as drawn, not searched (the notices name \
             the loop): the drawn stacking is the design's, and a state that breaks a closed \
             loop is not one it folds to. Each state runs both stages of the relax; the assembly notices list every state and its \
             energy. A config naming [[assembly.pivot]] solves only the state it names. Single \
             copies and lattices are unchanged.",
        ),
    },
    FlagSpec {
        name: "assembly_palindromic_sites",
        get: |f| FlagValue::Bool(f.assembly_palindromic_sites),
        set: |f, v| v.boolean().map(|x| f.assembly_palindromic_sites = x),
        help: "model::assembly - let a join name a HALF-DECLARED loop whose own sequence is \
               palindromic, pairing its complementary core against the same core on another copy",
        note: Some(
            "A self-complementary loop has no natural partner to name, so the design declares \
             it with one side empty and `join_geometry` has no reverse half to pair. That \
             refusal is what stops a set of identical connectors being assembled at all. The \
             reverse half of a palindrome IS its own sequence, so nothing is inferred beyond \
             the self-complementarity the sequence already shows, and the pairing runs over \
             the complementary CORE only - the flanking nucleotides are linkers, not duplex. \
             Which register such a join is given is assembly_join_duplex's choice, not this \
             flag's. Inert for every design whose joins name fully declared loops.",
        ),
    },
    FlagSpec {
        name: "assembly_expand",
        get: |f| FlagValue::Bool(f.assembly_expand),
        set: |f, v| v.boolean().map(|x| f.assembly_expand = x),
        help: "model::assembly - start a single ring of copies from a ring construction about \
               the design's own smallest principal axis instead of the walk's seated poses",
        note: Some(
            "Read only when the join graph is exactly the ordered cycle 0-1-...-(n-1)-0 with \
             n >= 3 (`AssemblySpec::is_single_ring`); inert for dimers, for any other join graph \
             and for a lattice, which start from the placement walk or their own construction. \
             The ring lays copy k at turn 2*pi*k/n about the copy's smallest principal axis, so \
             closure is exact by construction and no join is fitted; the joins then close in the \
             solve. The ring axis is the copy's, not the joins': when the join's own screw axis \
             lies far from the principal axis the ring starts with the copies turned against \
             their joins, and the seated walk (off) is the start to compare. A ring that \
             starts on the belt (assembly_belt, adopted) does not take this ring step. This flag \
             no longer dilates seated copies to clearance (`assembly_clearance`, retired); a \
             dimer joined to itself both ways takes its start from `assembly_facing`.",
        ),
    },
    FlagSpec {
        name: "assembly_belt",
        get: |f| FlagValue::Bool(f.assembly_belt),
        set: |f, v| v.boolean().map(|x| f.assembly_belt = x),
        help: "model::assembly - start a single ring of copies on a flat belt about the join \
               fit's screw axis",
        note: Some(
            "ON by default (adopted 2026-10-09; off in the legacy set). For the ordered cycle \
             0-1-...-(n-1)-0 with n >= 3, every join mapped onto the next one copy on: the join \
             fit's motion from copy 0 to copy 1 is a screw, and copy k STARTS as copy 0 turned k \
             * 360 / n degrees about that screw's axis with no rise, so each copy keeps the \
             orientation its join gives it and only the turn and the rise change. The build and \
             its rests stay the walk's, which keeps the joins seated; assembly_expand's ring step \
             is not applied to such a ring. With both on and no radius set, the run relaxes from \
             each of three starts and keeps the lowest final energy: the belt at the fit's own \
             radius, the belt at the radius keeping the fit's copy-to-copy chord \
             (assembly_belt_chord; not relaxed when within 1 % of the fit's), and \
             assembly_expand's ring. The fit's own radius suits a ring near the size its joins \
             turn to; above that size it lays the copies through each other, which the chord \
             radius does not; the ring step suits a flat tile drawn for the ring. With \
             assembly_symmetric the ring is then solved exactly symmetric from that start. The \
             screw is read on the copy placed from with its joined loops open, not on a walk's \
             swung arms. A set radius relaxes the belt alone.",
        ),
    },
    FlagSpec {
        name: "assembly_belt_radius_nm",
        get: |f| FlagValue::OptFloat(f.assembly_belt_radius_nm),
        set: |f, v| v.opt_float().map(|x| f.assembly_belt_radius_nm = x),
        help: "model::assembly - the belt's radius, nm (copy 0's centroid from the axis); none \
               keeps the radius the join fit gives, or the chord radius under assembly_belt_chord",
        note: Some(
            "A set radius relaxes the belt alone (no ring-start search) and is used whatever \
             assembly_belt_chord says.",
        ),
    },
    FlagSpec {
        name: "assembly_belt_chord",
        get: |f| FlagValue::Bool(f.assembly_belt_chord),
        set: |f, v| v.boolean().map(|x| f.assembly_belt_chord = x),
        help: "model::assembly - a belt started alone sits at the radius keeping the join fit's \
               copy-to-copy chord, r_fit sin(turn / 2) / sin(pi / n), instead of the fit's own",
        note: Some(
            "Off in both sets: the ring-start search (assembly_belt and assembly_expand on, no \
             radius set) relaxes the chord start as its second start whatever this says, and \
             skips it when the chord radius is within 1 % of the fit's. This flag picks the \
             radius only when the belt starts alone (assembly_expand off); a set \
             assembly_belt_radius_nm wins over it. The fit's rise is not part of the chord kept, \
             as the belt has none.",
        ),
    },
    FlagSpec {
        name: "loop_roles_default",
        get: |f| FlagValue::Text(f.loop_roles_default.as_str().to_string()),
        set: |f, v| {
            f.loop_roles_default = LoopRoleDefault::parse(&v.text()?)?;
            Ok(())
        },
        help: "model::loop_roles - the role of a declared loop the run and the design leave \
               unnamed: \"ask\" closes loops drawn <= 4.15 nm apart, joins those the assembly \
               joins and asks for the rest; \"drawn\" opens loops drawn > 10 nm apart; \
               \"close\" closes all",
        note: Some(
            "pyFuRNAce declares a connector to another copy the same way as a loop inside the \
             tile, and closed on a lone tile a connector folds it. A loop's role is, per loop: \
             the run's [loops] table, else the design's saved <name>.loops.toml, else this rule. \
             \"ask\" (adopted 2026-10-13) closes a loop drawn no farther apart than the \
             deposited barrel tile's clasp (4.148 nm; CLOSE_LOOP_NM = 4.15), makes a loop drawn \
             farther apart a join when the run's assembly joins it across copies, and leaves any \
             other undecided: a relax, score, ring scan or break test then refuses to start and \
             lists those loops, and listing, the viewer and exports of the built coordinates go \
             on with the \"drawn\" rule's role for them. \"drawn\" (the default before \
             2026-10-13) stands in for a reachability test the model does not have: it keeps \
             loops drawn within 10 nm closed and opens connectors drawn farther apart. The \
             legacy set keeps \"close\".",
        ),
    },
    FlagSpec {
        name: "assembly_strain_report",
        get: |f| FlagValue::Bool(f.assembly_strain_report),
        set: |f, v| v.boolean().map(|x| f.assembly_strain_report = x),
        help: "model::assembly - solve one free copy for the per-copy strain figure",
        note: Some(
            "ON by default. The copy is relaxed under the same flags with the joined sites left \
             unrestrained, and so is each copy cut from the relaxed assembly (one, when the \
             copies are alike). The report's per-copy strain is (E_N - N * E_1) / N, with E_1 the \
             lower of the two references; both are reported. Nothing is placed from them: every \
             assembly is cut from the drawn tile. Off skips the solves, so the strain line reads \
             NOT COMPUTED and the run takes only the assembly's own time.",
        ),
    },
    FlagSpec {
        name: "assembly_strain_unbraced",
        get: |f| FlagValue::Bool(f.assembly_strain_unbraced),
        set: |f, v| v.boolean().map(|x| f.assembly_strain_unbraced = x),
        help: "model::assembly - the strain's one-copy references carry no braces at their \
               joined sites",
        note: Some(
            "ON by default. The per-copy strain's references (the lone copy, and each copy cut \
             from the relaxed assembly) leave their joined sites unrestrained. A joined site's \
             loop is uncaged there, so the KL braces would otherwise reach it: kl_fixture, \
             kl_stem_braces and kl_half_rigid at the drawn distances, which hold its halves in \
             the drawn pose. The assembly's copies carry none of them, since their joins are \
             caged. Under this flag the references are built without those braces at the \
             joined sites, so a cut copy loses only the joins' restraints. FALSE braces them, \
             as before. Only the strain's reference copies change: a design run, and a loop \
             opened by its role there, keep every brace. Inert when assembly_strain_report is \
             off; the lattice staged template is unaffected.",
        ),
    },
    FlagSpec {
        name: "kl_break_test",
        get: |f| FlagValue::Bool(f.kl_break_test),
        set: |f, v| v.boolean().map(|x| f.kl_break_test = x),
        help: "analysis::kl_break - after the relax, break each loop whose opening releases more \
               elastic energy than its free energy",
        note: Some(
            "OFF by default. Each closed loop (a loop in every copy at once on an exactly \
             symmetric assembly) is opened in a warm re-relax under the final model; the \
             release is the energy that drops. It breaks when the release exceeds |dG| x 6.9477 \
             pN·nm per kcal/mol, dG from the export's E, else RNAcofold on the two halves with \
             one flanking base each (RNATWINE_RNACOFOLD or the PATH), else -6 kcal/mol, \
             flagged as assumed. The largest margin goes first, a broken loop may re-close, \
             and the test repeats until no loop changes. Elastic energy is compared with a \
             free energy of formation; entropy is ignored. The run ends in the tested state.",
        ),
    },
    FlagSpec {
        name: "kl_break_per_copy",
        get: |f| FlagValue::Bool(f.kl_break_per_copy),
        set: |f, v| v.boolean().map(|x| f.kl_break_per_copy = x),
        help: "analysis::kl_break - test each copy's loops on their own, without the symmetry",
        note: Some(
            "OFF by default: on an exactly symmetric assembly a loop is tested in every copy at \
             once, against n x its dG, and the re-relaxes keep the symmetry. On, each copy's \
             loop is a candidate of its own and the re-relaxes run without the symmetry, so a \
             ring can break in one place. Inert without kl_break_test.",
        ),
    },
    FlagSpec {
        name: "kl_break_dg_scale",
        get: |f| FlagValue::Float(f.kl_break_dg_scale),
        set: |f, v| {
            v.float().and_then(|x| {
                if x > 0.0 && x.is_finite() {
                    f.kl_break_dg_scale = x;
                    Ok(())
                } else {
                    Err(Error::Inconsistent(format!(
                        "kl_break_dg_scale must be positive and finite, got {x}"
                    )))
                }
            })
        },
        help: "analysis::kl_break - a loop breaks when its release exceeds this times |dG|",
        note: Some(
            "6 by default: every loop the deposited tiles show formed holds, the most strained \
             of them (release 5.25 x |dG|, a young isomer's clasp loop that holds for hours \
             before it re-forms) under tension, closest to breaking. 1 is the bare comparison \
             of elastic energy with free energy. Inert without kl_break_test.",
        ),
    },
    FlagSpec {
        name: "dom_bend_maxiter",
        get: |f| FlagValue::Uint(f.dom_bend_maxiter),
        set: |f, v| v.uint().map(|x| f.dom_bend_maxiter = x),
        help: "solve::dombend - iteration budget of ONE stage of the domain-bend drive",
        note: Some(
            "Per STAGE, not for the whole drive, and a cap rather than a target: upstream \
             runs each stage to its own solver termination. A stage that spends its budget is \
             labeled iteration_cap, which is a truncated warm start and not a failure. \
             Refused at 0 together with dom_bend = true: zero iterations per stage would hand \
             back the built geometry and make the flag a silent no-op, which dom_bend = false \
             already expresses.",
        ),
    },
    FlagSpec {
        name: "bend_polish",
        get: |f| FlagValue::Bool(f.bend_polish),
        set: |f, v| v.boolean().map(|x| f.bend_polish = x),
        help: "solve::dombend::polish_positions - a per-stack bending relax before the \
               continuations",
        note: Some(
            "Upstream's bend_after hand-off, which its own signature carries ON by default. \
             EIGHT parameters per helical stack - six rigid plus a two-component Cartesian \
             bend vector in degrees of total stack bend - and three per unpaired nucleotide, \
             with no domain grouping and no attachment pass, so it is the per-stack limit of \
             the dom_bend model and a strict widening of it. It changes no physics: the \
             reduced coordinates are a restriction of the full Cartesian problem, the stage \
             runs on a COPY of the model at the assembled stiffness, and a geometry above the \
             incoming energy is refused. What it changes is the conditioning - one bend \
             parameter moves a whole helix coherently, where the Cartesian relax has to \
             assemble the same motion out of thousands of site displacements and terminates \
             short of it. Independent of dom_bend: upstream runs the hand-off whether or not \
             a reduced pre-solve preceded it.",
        ),
    },
    FlagSpec {
        name: "bend_polish_maxiter",
        get: |f| FlagValue::Uint(f.bend_polish_maxiter),
        set: |f, v| v.uint().map(|x| f.bend_polish_maxiter = x),
        help: "solve::dombend - iteration budget of the bending polish",
        note: Some(
            "Defaults to upstream's own bend_after value. Unlike the drive's per-stage cap \
             this one is a budget rather than a formality: the stage carries eight parameters \
             per stack against the drive's six per domain, so it has more directions to \
             search and a design can genuinely spend the budget. A stage that does is \
             labeled iteration_cap and reported as such. Refused at 0 together with \
             bend_polish = true: zero iterations would hand back the geometry the stage was \
             given and make the flag a silent no-op, which bend_polish = false already \
             expresses.",
        ),
    },
];

impl Flags {
    /// Refuse flag combinations in which one setting would silently defeat another.
    ///
    /// Run after a whole `[flags]` table (or override list) has been applied, never
    /// per flag, so the order keys are written in cannot matter.
    ///
    /// `kl_weld_motif` is ON by default, so a config that departs from the motif
    /// template or turns on `kl_formed_rest` trips these unless it also writes
    /// `kl_weld_motif = false`; the messages say so, since the default is what the
    /// config did not write.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for `kl_weld_motif` or `kl_bkl_motif` without the motif
    /// template, `kl_weld_motif` together with `kl_formed_rest`, `axis_bend` together with
    /// `curvature_wall`, `ss_linker_free` without `backbone_wall`, or a reduced pre-solve
    /// with a zero budget or alongside another, a negative or non-finite axis-bend onset, or
    /// stall kicks of zero size; the final crossover stage asked for inside itself (`xo_stage` with
    /// `xo_final`), a negative or non-finite stage stiffness or offset, or a facing offset that
    /// is not a positive distance.
    pub fn check_combinations(&self) -> Result<()> {
        if !(self.clasp_scale > 0.0 && self.clasp_scale <= 1.0) {
            return Err(Error::Inconsistent(format!(
                "clasp_scale = {} is outside (0, 1]: it scales the clasp stems' restraints down \
                 for the fold, 1 leaving them as they are, and 0 or less would leave those \
                 junctions unrestrained or pushing the wrong way",
                self.clasp_scale
            )));
        }
        if self.clasp_retighten && self.clasp_scale == 1.0 {
            return Err(Error::Inconsistent(
                "clasp_retighten = true with clasp_scale = 1 restores a stiffness nothing \
                 softened, and would report a second relax as the maturation of a fold that \
                 never happened. Set clasp_scale below 1, or clasp_retighten = false"
                    .into(),
            ));
        }
        if !(self.axis_bend_onset_deg >= 0.0 && self.axis_bend_onset_deg.is_finite()) {
            return Err(Error::Inconsistent(format!(
                "axis_bend_onset_deg = {} is not a bend rate: it is where the axis-bend term \
                 starts to stiffen, degrees per step, with 0 keeping it harmonic",
                self.axis_bend_onset_deg
            )));
        }
        if let Some(r) = self.assembly_belt_radius_nm {
            if !(r > 0.0 && r.is_finite()) {
                return Err(Error::Inconsistent(format!(
                    "assembly_belt_radius_nm = {r} is not a radius: it is how far copy 0's \
                     centroid starts from the belt's axis, nm, or none for the join fit's"
                )));
            }
        }
        if let Some(d) = self.assembly_facing_offset_nm {
            if !(d > 0.0 && d.is_finite()) {
                return Err(Error::Inconsistent(format!(
                    "assembly_facing_offset_nm = {d} is not a distance: it is how far each loop \
                     half starts from its partner on the other copy, nm, or none to search"
                )));
            }
        }
        if self.xo_stage && self.xo_final {
            return Err(Error::Inconsistent(
                "xo_stage = true with xo_final = true would run the final crossover stage inside \
                 the relax that is already that stage. Set xo_final only on a relax of its own, \
                 with xo_stage = false"
                    .into(),
            ));
        }
        for (name, v) in [
            ("xo_bend_k", self.xo_bend_k),
            ("xo_propeller_scale", self.xo_propeller_scale),
            ("nick_bend_scale", self.nick_bend_scale),
        ] {
            if !(v >= 0.0 && v.is_finite()) {
                return Err(Error::Inconsistent(format!(
                    "{name} = {v} is not a stiffness: it must be finite and not negative"
                )));
            }
        }
        if !self.xo_propeller_offset_deg.is_finite() {
            return Err(Error::Inconsistent(format!(
                "xo_propeller_offset_deg = {} is not an angle",
                self.xo_propeller_offset_deg
            )));
        }
        if self.stall_kicks > 0 && !(self.stall_kick_nm > 0.0 && self.stall_kick_nm.is_finite()) {
            return Err(Error::Inconsistent(format!(
                "stall_kicks = {} with stall_kick_nm = {} restarts a stalled relax from the \
                 place it stalled, which reproduces the stall. Set stall_kick_nm above 0, or \
                 stall_kicks = 0",
                self.stall_kicks, self.stall_kick_nm
            )));
        }
        if !(self.junction_state_cut == 0.0
            || (self.junction_state_cut >= 1.0 && self.junction_state_cut.is_finite()))
        {
            return Err(Error::Inconsistent(format!(
                "junction_state_cut = {} is not a ratio a conformer can be abandoned at: 0 solves \
                 every conformer, and a cut is at least 1 (below that it would abandon the \
                 lowest)",
                self.junction_state_cut
            )));
        }
        if self.curl_polish && !self.curl_term {
            return Err(Error::Inconsistent(
                "curl_polish = true continues a stalled relax with curl's exact gradient, and \
                 with curl_term = false there is no curl term to polish. Set curl_polish = false \
                 as well"
                    .into(),
            ));
        }
        if self.kl_template_source != crate::model::build::TemplateChoice::Motif
            && (self.kl_weld_motif || self.kl_bkl_motif)
        {
            // Both motif-bound flags are named in one message, so a config leaving the
            // motif needs one round of fixes, not two.
            let on: Vec<&str> =
                [("kl_weld_motif", self.kl_weld_motif), ("kl_bkl_motif", self.kl_bkl_motif)]
                    .into_iter()
                    .filter_map(|(n, v)| v.then_some(n))
                    .collect();
            let fix: Vec<String> = on.iter().map(|n| format!("{n} = false")).collect();
            return Err(Error::Inconsistent(format!(
                "{} = true (the default) needs kl_template_source = \"motif\" (this config has \
                 {:?}); with any other template the weld cage has no motif to take its rests \
                 from, and the branched motif replaces the KL motif loop by loop and has \
                 nothing to replace, so the flag would be a silent no-op. To fold with this \
                 template set {} as well",
                on.join(" and "),
                self.kl_template_source.as_str(),
                fix.join(" and ")
            )));
        }
        if self.motif_lock_unpaired && !self.motif_lock {
            return Err(Error::Inconsistent(
                "motif_lock_unpaired = true with motif_lock = false names a widening of a \
                 selection that is not being made: nothing reads the design export, so no cell \
                 is caged whether it declares a pairing or not, and the run would report a \
                 population it never held. Set motif_lock = true, or motif_lock_unpaired = \
                 false"
                    .into(),
            ));
        }
        if !self.motif_lock
            && (self.motif_lock_validate || self.motif_boundary_brace || self.motif_capsule)
        {
            // Both are named in one message, so a config leaving motif_lock needs one
            // round of fixes rather than two.
            let on: Vec<&str> = [
                ("motif_lock_validate", self.motif_lock_validate),
                ("motif_boundary_brace", self.motif_boundary_brace),
                ("motif_capsule", self.motif_capsule),
            ]
            .into_iter()
            .filter_map(|(n, v)| v.then_some(n))
            .collect();
            let fix: Vec<String> = on.iter().map(|n| format!("{n} = false")).collect();
            return Err(Error::Inconsistent(format!(
                "{} = true (the default) names a check, a boundary or an envelope for cages \
                 that are not laid: with motif_lock = false nothing reads the design export, \
                 so no motif is caged, no declared geometry is validated, no step straddles a \
                 boundary and no motif has a geometry to take a radius from. The run would \
                 report a population it never held. Set motif_lock = true, or {}",
                on.join(" and "),
                fix.join(" and ")
            )));
        }
        if self.capsule_chain_local && !self.capsules {
            return Err(Error::Inconsistent(
                "capsule_chain_local = true (the default) with capsules = false narrows an \
                 exemption of a steric term that is not built. Set capsules = true, or \
                 capsule_chain_local = false as well"
                    .into(),
            ));
        }
        if self.motif_capsule && !self.capsules {
            return Err(Error::Inconsistent(
                "motif_capsule = true (the default) with capsules = false has no steric term \
                 to extend: CapsuleContact is the only volumetric exclusion in the adopted \
                 energy, so with it off a caged motif's envelope would be built and never \
                 evaluated. Set capsules = true, or motif_capsule = false"
                    .into(),
            ));
        }
        if self.axis_bend && self.curvature_wall {
            return Err(Error::Inconsistent(
                "axis_bend (the default) and curvature_wall both price the same per-step \
                 axis-curvature observable, and their harmonics disagree about where it rests: \
                 the wall's rests at zero curvature at K_CURV (the whole 60 nm persistence \
                 length), axis_bend's at each window's BUILT curvature at the part the truss \
                 does not supply. Running both double-counts bending and fights any \
                 design-drawn curve from two directions at once. To use curvature_wall set \
                 axis_bend = false as well"
                    .into(),
            ));
        }
        if self.ss_linker_free && !self.backbone_wall {
            return Err(Error::Inconsistent(
                "ss_linker_free needs backbone_wall = true: it makes an unpaired-to-unpaired \
                 step's spring one-sided above an absolute ceiling and puts that step's only \
                 lower bound in its wall entry, so without the wall the step is unbounded \
                 below and two coarse sites can collapse onto each other at zero cost. Set \
                 backbone_wall = true, or ss_linker_free = false"
                    .into(),
            ));
        }
        if self.twist_band && !self.twist_term {
            return Err(Error::Inconsistent(
                "twist_band = true with twist_term = false has no term to band: the band is the \
                 shape of the per-step twist penalty, not a term of its own, so the flag would \
                 name a restraint that is not attached and the run would report a band it never \
                 applied. Set twist_term = true, or twist_band = false"
                    .into(),
            ));
        }
        if self.rigid_stage && self.rigid_stage_maxiter == 0 {
            return Err(Error::Inconsistent(
                "rigid_stage = true with rigid_stage_maxiter = 0 would run every stage for no \
                 iterations and hand the fold the geometry it already builds, so the flag would \
                 report a drive that did nothing. That run is rigid_stage = false, which says \
                 so. Give each stage a budget, or turn it off"
                    .into(),
            ));
        }
        if self.dom_bend && self.dom_bend_maxiter == 0 {
            return Err(Error::Inconsistent(
                "dom_bend = true with dom_bend_maxiter = 0 would run every stage for no \
                 iterations and hand the fold the geometry it already builds, so the flag \
                 would report a drive that did nothing. That run is dom_bend = false, which \
                 says so. Give each stage a budget, or turn it off"
                    .into(),
            ));
        }
        if self.dom_bend && self.rigid_stage {
            return Err(Error::Inconsistent(
                "dom_bend = true with rigid_stage = true runs two reduced pre-solves over \
                 overlapping coordinates, and only the second's pose reaches the \
                 continuations - the first's iterations would be spent and then discarded, \
                 and the report would carry two handoffs of which one is dead. dom_bend is \
                 the same domain decomposition and the same cage schedule with the per-stack \
                 bend block added, so it subsumes it. Pick one"
                    .into(),
            ));
        }
        if self.bend_polish && self.bend_polish_maxiter == 0 {
            return Err(Error::Inconsistent(
                "bend_polish = true with bend_polish_maxiter = 0 would run the bending polish \
                 for no iterations and hand on the geometry it was given, so the flag would \
                 report a stage that did nothing. That run is bend_polish = false, which says \
                 so. Give the stage a budget, or turn it off"
                    .into(),
            ));
        }
        if self.kl_weld_motif && self.kl_formed_rest {
            return Err(Error::Inconsistent(
                "kl_weld_motif (the default) and kl_formed_rest both supply loop-to-stem weld \
                 rests (the motif's, and a relaxed formed pose's); set one, not both. To use \
                 kl_formed_rest set kl_weld_motif = false as well"
                    .into(),
            ));
        }
        Ok(())
    }
}

/// The table entry for a flag name, or `None` when the name is not a flag.
#[must_use]
pub fn flag_spec(name: &str) -> Option<&'static FlagSpec> {
    FLAGS.iter().find(|s| s.name == name)
}

/// Every flag name, for an error message that has to enumerate them.
#[must_use]
pub fn flag_names() -> Vec<&'static str> {
    FLAGS.iter().map(|s| s.name).collect()
}

/// Retired flags, with why. A config naming one is refused with the reason, so
/// an old config is corrected rather than silently changed; a SAVED RUN's
/// recorded flags drop them instead (`runfile`), since a record is not a
/// request.
pub const RETIRED_FLAGS: [(&str, &str); 11] = [
    (
        "min_kl_bp",
        "retired: whether a kissing loop carries a closing restraint is decided by its \
         internal/external classification, not by a length floor. Every join is restrained \
         whatever its length",
    ),
    (
        "rigid_seed",
        "retired: an off-by-default bounded rigid-body seed before the fold; \
         dom_bend is the adopted reduced pre-solve and rigid_stage the staged one",
    ),
    ("rigid_seed_maxiter", "retired: the iteration budget of the retired rigid_seed"),
    (
        "rigid_seed_merge_stacked",
        "retired: coaxial stack fusion for the retired rigid_seed; the staged \
         drive groups stacks into domains instead",
    ),
    (
        "assembly_clearance",
        "retired: an off-by-default dilation of the seated copies to contact \
         clearance; copies start where the placement seats them",
    ),
    (
        "assembly_stage_shells",
        "retired: off-by-default shell-by-shell growth of a branching assembly, \
         measured worse than placing every copy at once, which is what runs",
    ),
    (
        "assembly_join_parent_frame",
        "retired: an off-by-default parent-helix placement of four-base-pair aKL \
         joins; every join is placed by its own sites",
    ),
    (
        "linker_rebuild",
        "retired: an off-by-default rebuild of glitched kissing-loop caps; \
         degenerate_step_repair still respaces zero-length drawn steps",
    ),
    (
        "backbone_rest_ideal",
        "retired: an off-by-default trial resting over-long drawn backbone steps \
         at the ideal covalent step",
    ),
    (
        "akl_pairing_repair",
        "retired: a temporary correction of an alphaKL loop-out pairing export defect; pairing is \
         read as exported",
    ),
    (
        "assembly_reference",
        "retired: every assembly is cut from the drawn tile and relaxed as one object; no copy is \
         relaxed before placement (a lattice starts from the staged tile); see the CHANGELOG \
         for what the drawn start changed",
    ),
];

/// Why a flag was retired, if it was.
#[must_use]
pub fn retired_flag(name: &str) -> Option<&'static str> {
    RETIRED_FLAGS.iter().find(|(n, _)| *n == name).map(|(_, why)| *why)
}

/// Every flag `build_solve_model` accepts that is out of scope. A config
/// naming one of these is refused by name.
pub const OUT_OF_SCOPE_FLAGS: [&str; 45] = [
    "bulge_steps",
    "bulge_step_scale",
    "coax_chain_scale",
    "coax_skip_unformed",
    "coax_chain_max_dev",
    "chain_term",
    "chain_k",
    "chain_rest",
    "dx_balance",
    "dx_balance_scale",
    "nick_steps",
    "nick_rail_scale",
    "nick_diag_scale",
    "crossover_lateral",
    "stack_joins",
    "stack_joins_k",
    "stack_joins_max_dev",
    "dovetail_braces",
    "dovetail_braces_k",
    "kl_bkl_elbow",
    "kl_bkl_elbow_k",
    "kl_bkl_elbow_skip_coaxial",
    "cx_linker",
    "cx_linker_target_nm",
    "cx_linker_k_scale",
    "junction_twist",
    "bp_per_turn",
    "junction_twist_skip_kl",
    "junction_twist_soft",
    "junction_twist_k",
    "junction_twist_window_deg",
    "smooth_bend",
    "smooth_bend_k",
    "kl_bulge_template",
    "kl_bulge_k",
    "kl_branch_template",
    "kl_branch_k",
    "kl_seam",
    "kl_linker_deposited",
    "kl_linker_k_scale",
    "kl_seam_k",
    "kl_seam_n_stem",
    "kl_capture",
    "kl_capture_nm",
    "bulge_diagonals",
];

/// A parsed run config.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Config {
    /// The `[run]` block.
    pub run: RunSection,
    /// The resolved flag set.
    pub flags: Flags,
    /// The `[constants]` block, as dotted path -> value. Kept verbatim so a
    /// config round-trips.
    pub constants: BTreeMap<String, f64>,
    /// The `[assembly]` block. `None` — no block — is one copy of the design with its
    /// pseudoknots exactly as declared.
    pub assembly: Option<crate::model::assembly::AssemblySpec>,
    /// The `[loops]` block: roles given for this run, per loop key; see
    /// [`crate::model::loop_roles`].
    pub loops: Option<crate::model::loop_roles::Roles>,
}

impl Config {
    /// Parse a TOML config file.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for a bad section/flag/constant; [`Error::Io`] if the file can't be read.
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let p = path.as_ref();
        let text = std::fs::read_to_string(p).map_err(|e| Error::io(p, e))?;
        let mut c = Self::from_toml(&text)?;
        // A copy's own design is named relative to the config, as the config is moved with it.
        if let (Some(a), Some(dir)) = (c.assembly.as_mut(), p.parent()) {
            a.resolve_copy_designs(dir);
        }
        Ok(c)
    }

    /// Parse TOML text already in hand.
    ///
    /// # Errors
    /// As [`Config::load`].
    pub fn from_toml(text: &str) -> Result<Self> {
        let doc: toml::Value = text
            .parse()
            .map_err(|e| Error::Inconsistent(format!("config is not valid TOML: {e}")))?;
        let table = doc
            .as_table()
            .ok_or_else(|| Error::Inconsistent("config root is not a table".into()))?;
        for key in table.keys() {
            if !SECTIONS.contains(&key.as_str()) {
                return Err(Error::Inconsistent(format!(
                    "unknown config section [{key}]; expected one of {}",
                    SECTIONS.join(", ")
                )));
            }
        }

        // Every config starts from the ADOPTED flags, as a run with no config does: a
        // [flags] block names only what it changes.
        let mut out = Self { flags: Flags::adopted(), ..Self::default() };
        if let Some(r) = table.get("run").and_then(toml::Value::as_table) {
            out.run = RunSection {
                designs: r.get("designs").and_then(|v| v.as_str()).map(str::to_string),
                out: r.get("out").and_then(|v| v.as_str()).map(str::to_string),
                trials: r.get("trials").and_then(toml::Value::as_integer),
                workers: r.get("workers").and_then(toml::Value::as_integer),
            };
        }
        if let Some(f) = table.get("flags").and_then(toml::Value::as_table) {
            let mut merged = Flags::adopted().to_toml_table();
            for (k, v) in f {
                merged.insert(k.clone(), v.clone());
            }
            // Retired and out-of-scope names are refused by name: check the config's own
            // keys, since the adopted table carries none of them.
            Flags::from_toml(f)?;
            out.flags = Flags::from_toml(&merged)?;
        }
        if let Some(a) = table.get("assembly") {
            let at = a
                .as_table()
                .ok_or_else(|| Error::Inconsistent("[assembly] is not a table".into()))?;
            out.assembly = Some(crate::model::assembly::AssemblySpec::from_toml(at)?);
        }
        if let Some(l) = table.get("loops") {
            let lt =
                l.as_table().ok_or_else(|| Error::Inconsistent("[loops] is not a table".into()))?;
            out.loops = Some(crate::model::loop_roles::roles_from_toml(lt)?);
        }
        if let Some(c) = table.get("constants").and_then(toml::Value::as_table) {
            for (k, v) in c {
                let n = as_f64(v).ok_or_else(|| {
                    Error::Inconsistent(format!("constant {k:?} is not a number"))
                })?;
                out.constants.insert(k.clone(), n);
            }
        }
        out.apply_constants_to_flags()?;
        out.check_constants()?;
        Ok(out)
    }

    /// Routes a `[constants]` entry exposed as a flag onto that flag.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] if constant and flag values differ.
    fn apply_constants_to_flags(&mut self) -> Result<()> {
        if let Some(&want) = self.constants.get("model.kissing_loop.KL_STEM_K") {
            match self.flags.kl_stem_k {
                Some(have) if (have - want).abs() > 1e-12 * want.abs().max(1.0) => {
                    return Err(Error::Inconsistent(format!(
                        "this config sets kl_stem_k = {have} in [flags] and \
                         \"model.kissing_loop.KL_STEM_K\" = {want} in [constants]; they are two \
                         spellings of one setting and they disagree"
                    )))
                }
                _ => self.flags.kl_stem_k = Some(want),
            }
        }
        Ok(())
    }

    /// Verify every `[constants]` entry against the compiled value.
    ///
    /// # Errors
    /// Unrecognised path or mismatched value.
    pub fn check_constants(&self) -> Result<()> {
        for (path, want) in &self.constants {
            let have = match path.as_str() {
                // Routed onto the `kl_stem_k` flag by `apply_constants_to_flags`,
                // so any value is honourable here.
                "model.kissing_loop.KL_STEM_K" => continue,
                "solve.curl.MIN_AXIS_BP" => crate::units::MIN_AXIS_BP as f64,
                "model.build.K_DIAGONAL_BEND_SOFT" => crate::model::build::K_DIAGONAL_BEND_SOFT,
                "model.kissing_loop.K_KL_PHYSICAL" => crate::units::K_KL_PHYSICAL,
                other => {
                    return Err(Error::Inconsistent(format!(
                        "constant {other:?} cannot be rebound; constants are read at the use \
                         site, so an unrecognized path would be a silent no-op"
                    )))
                }
            };
            if (have - want).abs() > 1e-12 * have.abs().max(1.0) {
                return Err(Error::Inconsistent(format!(
                    "constant {path:?} = {want} disagrees with the compiled {have}; rebinding \
                     at runtime is not supported, so this would silently not take effect"
                )));
            }
        }
        Ok(())
    }
}

fn as_f64(v: &toml::Value) -> Option<f64> {
    match v {
        toml::Value::Float(x) => Some(*x),
        toml::Value::Integer(i) => Some(*i as f64),
        _ => None,
    }
}

impl Flags {
    /// Apply a `[flags]` table on top of the adopted-path defaults.
    ///
    /// Every key is looked up in [`FLAGS`]: the entry's `get` declares the
    /// type the TOML value is read as, and its `set` applies whatever that
    /// flag refuses. Nothing here is written per flag.
    ///
    /// # Errors
    /// Unknown, out-of-scope, or wrong-typed key.
    pub fn from_toml(t: &toml::Table) -> Result<Self> {
        let mut f = Self::default();
        for (key, v) in t {
            if let Some(why) = retired_flag(key) {
                return Err(Error::Inconsistent(format!(
                    "flag {key:?} is {why}. Delete the line; nothing replaces it"
                )));
            }
            if OUT_OF_SCOPE_FLAGS.contains(&key.as_str()) {
                return Err(Error::Inconsistent(format!(
                    "flag {key:?} is OUT OF SCOPE: the term it controls is not \
                     implemented (docs/term_reference.md). Accepting it would be a silent \
                     no-op, which is the exact defect the adopted-path contract forbids"
                )));
            }
            let Some(spec) = flag_spec(key) else {
                return Err(Error::Inconsistent(format!(
                    "unknown flag {key:?}; it is not a parameter of build_solve_model. \
                     An unknown key is a typo, never a hint. Accepted flags: \
                     {}",
                    flag_names().join(", ")
                )));
            };
            let read_as = (spec.get)(&f).coerce(key, v)?;
            (spec.set)(&mut f, read_as)?;
        }
        f.check_combinations()?;
        Ok(f)
    }
}

impl Flags {
    /// Renders as a `[flags]` TOML table, the inverse of [`Flags::from_toml`].
    ///
    /// Emits every [`FLAGS`] entry, including defaults, so a saved run reloads
    /// with the exact config it was solved under. Reading and writing walk the
    /// one table, so a flag cannot parse without also serialising.
    #[must_use]
    pub fn to_toml_table(&self) -> toml::Table {
        let mut t = toml::Table::new();
        for spec in FLAGS {
            if let Some(v) = (spec.get)(self).to_toml() {
                t.insert(spec.name.to_string(), v);
            }
        }
        t
    }
}

fn type_err(key: &str, want: &str) -> Error {
    Error::Inconsistent(format!("flag {key:?} must be {want}"))
}

fn req_bool(key: &str, v: &toml::Value) -> Result<bool> {
    v.as_bool().ok_or_else(|| type_err(key, "a boolean"))
}

fn req_f64(key: &str, v: &toml::Value) -> Result<f64> {
    as_f64(v).ok_or_else(|| type_err(key, "a number"))
}

fn opt_f64(key: &str, v: &toml::Value) -> Result<Option<f64>> {
    if v.as_str() == Some("none") {
        return Ok(None);
    }
    Ok(Some(req_f64(key, v)?))
}

fn req_str(key: &str, v: &toml::Value) -> Result<String> {
    v.as_str().map(str::to_string).ok_or_else(|| type_err(key, "a string"))
}

fn req_usize(key: &str, v: &toml::Value) -> Result<usize> {
    let i = v.as_integer().ok_or_else(|| type_err(key, "an integer"))?;
    usize::try_from(i).map_err(|_| type_err(key, "a non-negative integer"))
}

#[cfg(test)]
#[path = "tests/config.rs"]
mod tests;
