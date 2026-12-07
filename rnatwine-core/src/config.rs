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

/// The order a tile's clasps close in (`session` stages, `kl_close`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KlCloseOrder {
    /// Every clasp closes in the same solves.
    Together,
    /// One clasp first, alone; the others join one stage at a time.
    DriverFirst,
}

impl KlCloseOrder {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["together", "driver_first"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Together => Self::NAMES[0],
            Self::DriverFirst => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "together" => Ok(Self::Together),
            "driver_first" => Ok(Self::DriverFirst),
            other => Err(Error::Inconsistent(format!(
                "kl_close_order = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }
}

/// The adopted flag set. A field's name doubles as its `[flags]` TOML key.
#[derive(Debug, Clone, PartialEq)]
pub struct Flags {
    /// Intra-half rigid cages on every KL half.
    pub kl_half_rigid: bool,
    /// Bend-diagonal stiffness override, pN/nm. `None` leaves the builder's value.
    pub k_diagonal_bend: Option<f64>,
    /// Natural-crossover-angle restraint.
    pub crossover_natural: bool,
    /// Truss rescale factor applied to edges already at `K_STACK`.
    pub k_stack_scale: f64,
    /// The KL fixture cage.
    pub kl_fixture: bool,
    /// Where crossover edges rest and how they are found; `Deposit` is the adopted one.
    /// `Inferred` is the legacy span classifier and the design's own inferred length.
    pub crossover_rest_source: crate::io::elastic_build::CrossoverRestSource,
    /// How the PDB exporter closes a crossover linkage: `Deposit` refits the two
    /// flanking sugar-phosphates under the deposit backbone prior; `Rotate` is the
    /// legacy phosphate rotation alone.
    pub crossover_unit: CrossoverUnit,
    /// Open heavy-atom overlaps in the exported structure by minimizing a restrained
    /// atomistic objective after placement and closure. Exporter-only: no coarse term,
    /// constant or rest is touched and `relax` is unaffected. ON by default; see the
    /// flag's note for what the objective holds fixed.
    pub steric_relief: bool,
    /// Rest the loop-to-stem welds on a FORMED pose, not the compressed layout.
    /// Rest lengths only — no coordinate is moved.
    pub kl_formed_rest: bool,
    /// Multiplier on the KL DIAGONAL edge stiffnesses. `None` or `1.0` is off.
    /// Applied last, after assembly: applying it earlier would collide with
    /// `K_KL_PHYSICAL` and understate the result by an order of magnitude.
    pub kl_diag_scale: Option<f64>,

    /// Scale on the crossover, propeller and curl restraints on a clasp's stems during the
    /// fold (`model::clasp`); 1 leaves them as they are.
    pub clasp_scale: f64,
    /// Loop keys, comma-separated, whose clasp closes in the other of its two isomers
    /// (`model::clasp`); empty for every clasp as drawn.
    pub clasp_isomer_other: String,
    /// The order a tile's clasps (loops with role close that the drawing leaves open) close
    /// in: together, or one first and the rest one stage at a time. The schedule only: the
    /// energy function and `score` are unchanged.
    pub kl_close_order: KlCloseOrder,
    /// Under `driver_first`, the clasps' closing order, comma-separated loop keys; empty: the
    /// clasp whose halves are nearest where the run starts first.
    pub kl_close_keys: String,
    /// After the relax, relax again from its result as a final crossover stage: the crossover
    /// bend on, the propeller rested 16 degrees off the drawing at
    /// `propeller_scale` 1.5, the domain-bend drive off.
    pub xo_stage: bool,
    /// This relax is the final crossover stage itself (what `xo_stage` runs second; set it on
    /// a relax `--start`ed from a relaxed result to run that stage alone).
    pub xo_final: bool,
    /// Relaxes from a perturbed start when the final relax stalls, at most this many.
    pub stall_kicks: usize,
    /// Continue a stalled final relax with a consistent gradient, before any stall kick. No
    /// attached term has an approximate gradient any more, so it has nothing to switch.
    pub curl_polish: bool,
    /// From a supplied start shape, skip the start-up stages and run the final relax on the
    /// assembled model at once. Inert when the relax starts from the drawing.
    pub quick_start: bool,
    /// Curl scale.
    pub curl_scale: f64,
    /// Stem-brace stiffness. `None` uses `KL_STEM_K`.
    pub kl_stem_k: Option<f64>,
    /// Iteration cap on the plain route.
    pub plain_maxiter: usize,
    /// Propeller scale.
    pub propeller_scale: f64,
    /// Twist scale: the twist term's uniform stiffness, `K_TWIST_ONE_TURN * twist_scale`, wherever
    /// the per-step torsional complement (`twist_complement_k`) is off. 0.035 (R14).
    pub twist_scale: f64,
    /// Which chord the twist observable rotates about; `OneTurn` is the adopted one.
    pub twist_axis: crate::solve::twist::TwistAxis,
    /// Rise stiffness of each twist-restrained helix step, pN/nm, on the twist term's own chord
    /// ([`crate::solve::twist::TwistTerm::k_h`]). 850 (R14); 0 turns the rise part off.
    pub helix_rise_k: f64,
    /// Rise-twist coupling of each twist-restrained helix step, pN/rad
    /// ([`crate::solve::twist::TwistTerm::k_hw`]). 45 (R14).
    pub helix_rise_twist_k: f64,
    /// Multiplier on the axis-bend stiffness ([`crate::solve::axisbend::K_AXIS_BEND`]), i.e. on
    /// the persistence length the term adds. 1.13 (R14).
    pub axis_bend_lp_scale: f64,
    /// Per-step torsional complement `K*`, pN*nm/rad^2: each twist step's stiffness becomes
    /// `max(0, K* - K_truss)`, `K_truss` the bonded truss's own stiffness against that step's
    /// twist on the noise-free reference geometry (`pipeline::twist_complement`). 1145 (R14);
    /// 0 turns it off, leaving the uniform `twist_scale`.
    pub twist_complement_k: f64,
    /// Which KL template family to build; `Motif` is the adopted one.
    /// Every family changes the result, so a departure must be set explicitly.
    pub kl_template_source: crate::model::build::TemplateChoice,
    /// Extend the motif cage to each abutting stem's two terminal base pairs. ON by default.
    /// Legal only with `kl_template_source = "motif"` and without `kl_formed_rest`; a config
    /// that departs from either must also set `kl_weld_motif = false`.
    pub kl_weld_motif: bool,
    /// Kissing-loop families declared per loop or site key, `KEY:FAMILY` comma-separated
    /// (`model::kl_library::parse_declarations`). Empty by default.
    pub kl_family: String,
    /// Extend the motif weld cage to the unpaired flank nucleotides between loop and
    /// stems, and rest every covalent step between two motif sites on the motif distance.
    /// ON by default; extends `kl_weld_motif` and does nothing without it.
    pub kl_flank_motif: bool,
    /// Two-sided harmonic on per-step helix-axis curvature about the BUILT curvature,
    /// calibrated to dsRNA's bending persistence length. ON by default, together with
    /// `crossover_uncapped`; the two qualify as a pair and not individually. Attaching it
    /// also splits every stack at its register breaks.
    pub axis_bend: bool,
    /// Drop the crossover angle term's saturation cap, leaving a pure quadratic outside
    /// the flat-bottom band. ON by default, together with `axis_bend`; never reaches the
    /// KL coaxial instance.
    pub crossover_uncapped: bool,

    /// Drive the fold from a DOMAIN-BEND solve before every continuation: six parameters
    /// per domain, two of stack bend per helix, three per loose unpaired nucleotide, with
    /// the cage stiffness walked through the upstream kissing-loop ramp. ON by default.
    pub dom_bend: bool,

    /// Solve one free copy, its joined sites unrestrained, for an assembly's per-copy strain
    /// figure (`E_N / N` against `E_1`). Nothing is placed from it; off skips the solve.
    pub assembly_strain_report: bool,
    /// Build the strain's one-copy references without the kissing-loop braces of their joined
    /// sites (`kl_fixture`, the KL stem braces, `kl_half_rigid`), which the assembly's copies do
    /// not carry. ON by default; off braces them at the drawn distances, as before.
    pub assembly_strain_unbraced: bool,
    /// After the relax, open each closed kissing loop in a warm re-relax and leave it open when
    /// that releases more elastic energy than the loop's free energy (`kl_break`). OFF by
    /// default.
    pub kl_break_test: bool,
    /// Start a single ring of three or more copies from the ring construction about the
    /// design's own smallest principal axis instead of the walk's seated poses. The build and
    /// its rests stay the walk's (a start only, as `assembly_belt`'s). ON by default; inert for
    /// a single copy, a dimer, any other join graph and a lattice.
    pub assembly_expand: bool,
    /// Start a single ring of three or more copies joined alike on a flat belt about the join
    /// fit's screw axis (`model::assembly::belt_poses`): copy k is copy 0 turned k * 360 / n
    /// degrees about that axis with no rise. The build and its rests stay the join fit's;
    /// `assembly_expand`'s ring step is then not applied.
    pub assembly_belt: bool,
    /// Put the belt at the radius that keeps the join fit's copy-to-copy chord at the ring's
    /// size (`model::assembly::chord_radius_nm`) instead of the fit's own radius, when the
    /// belt starts alone. The ring-start search relaxes this start whatever the flag says.
    pub assembly_belt_chord: bool,
    /// Start an assembly whose joins repeat one pattern from a relaxed short chain of the same
    /// joins (`model::bent_start`): an open chain as copies of its bent middle unit along its
    /// screw, a ring on the belt about that screw's axis (a fourth start of the ring-start
    /// search, or the belt itself when it starts alone). ON by default.
    pub assembly_bent_start: bool,
    /// FORCE the plain A-form duplex register on every synthesised join. Off by default:
    /// the register is then chosen by arm type (an inverted palindromic cap - shorter
    /// flank 5' - takes the duplex; a coaxial 180 cap and a unique couple take the
    /// library entry for their length).
    pub assembly_join_duplex: bool,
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
}

impl Default for Flags {
    /// The adopted-path effective values before any config is applied.
    fn default() -> Self {
        Self {
            kl_half_rigid: true,
            k_diagonal_bend: None,
            crossover_natural: true,
            // `fold`'s plain route resolves None -> K_STACK_SCALE_DEFAULT (units::K_STACK_SCALE).
            k_stack_scale: crate::pipeline::K_STACK_SCALE_DEFAULT,
            kl_fixture: true,
            crossover_rest_source: crate::io::elastic_build::CrossoverRestSource::Deposit,
            crossover_unit: CrossoverUnit::Deposit,
            steric_relief: true,
            // Term is OFF unless a config asks for it.
            kl_formed_rest: false,
            kl_diag_scale: None,

            clasp_scale: 0.01,
            clasp_isomer_other: String::new(),
            kl_close_order: KlCloseOrder::Together,
            kl_close_keys: String::new(),
            xo_stage: true,
            xo_final: false,
            stall_kicks: 3,
            curl_polish: true,
            quick_start: false,
            curl_scale: crate::units::CURL_SCALE,
            kl_stem_k: None,
            plain_maxiter: crate::solve::lbfgs::MAXITER,
            propeller_scale: crate::units::PROPELLER_SCALE,
            twist_scale: 0.035,
            twist_axis: crate::solve::twist::TwistAxis::OneTurn,
            helix_rise_k: 850.0,
            helix_rise_twist_k: 45.0,
            axis_bend_lp_scale: 1.13,
            twist_complement_k: 1145.0,
            // The deposited motif is the KL geometry authority: loop cage, weld cage,
            // register template and formed test all come from the same coordinates.
            kl_template_source: crate::model::build::TemplateChoice::Motif,
            kl_weld_motif: true,
            kl_family: String::new(),
            kl_flank_motif: true,
            // `axis_bend` and `crossover_uncapped` are adopted only as a PAIR: each alone worsens
            // the kinking metric.
            axis_bend: true,
            crossover_uncapped: true,
            dom_bend: true,
            assembly_strain_report: true,
            assembly_strain_unbraced: true,
            kl_break_test: false,
            assembly_expand: true,
            assembly_belt: true,
            assembly_belt_chord: false,
            assembly_bent_start: true,
            assembly_join_duplex: false,
            assembly_facing_offset_nm: None,
            assembly_symmetric: true,
            assembly_junction_states: JunctionStates::Dimers,
        }
    }
}

impl Flags {
    /// The **adopted-path** flag set: [`Flags::default`] with `configs/adopted.toml`'s `[flags]` applied.
    /// Prefer [`Config::load`] on a real path; this is for tests that must not depend on a path outside the crate.
    #[must_use]
    pub fn adopted() -> Self {
        Self {
            // The three physics values tuned together against deposited structures.
            k_diagonal_bend: Some(crate::units::K_DIAGONAL_BEND),
            curl_scale: crate::units::CURL_SCALE,
            k_stack_scale: crate::units::K_STACK_SCALE,
            propeller_scale: crate::units::PROPELLER_SCALE,
            ..Self::default()
        }
    }

    /// The flags of the final crossover stage `xo_stage` runs after the relax: these flags with
    /// `xo_final` on, `xo_stage` and the domain-bend drive off, and `propeller_scale` at
    /// [`crate::solve::xobend::XO_PROPELLER_SCALE`]. `None` when `xo_stage` is off.
    #[must_use]
    pub fn final_stage(&self) -> Option<Self> {
        self.xo_stage.then(|| Self {
            xo_stage: false,
            xo_final: true,
            dom_bend: false,
            propeller_scale: crate::solve::xobend::XO_PROPELLER_SCALE,
            ..self.clone()
        })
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
        name: "k_diagonal_bend",
        get: |f| FlagValue::OptFloat(f.k_diagonal_bend),
        set: |f, v| v.opt_float().map(|x| f.k_diagonal_bend = x),
        help: "rescales the bend-sensitive stretch diagonal",
        note: Some(
            "FITTED VALUE — the adopted config sets 8300.0 (units::K_DIAGONAL_BEND), fitted to \
             duplex mechanics alone: the stretch modulus, bending and twist persistence lengths \
             and twist-stretch coupling of a relaxed 40-100 bp duplex, no deposited structure \
             (8065.0 before, from a screen against deposited structures). The legacy value is \
             the measured/fitted 459.5, the unsoftened 919.0 halved (\"bending at 50%\"), \
             which the builder emits. Applied to the bend-sensitive \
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
        name: "k_stack_scale",
        get: |f| FlagValue::Float(f.k_stack_scale),
        set: |f, v| v.float().map(|x| f.k_stack_scale = x),
        help: "rescales stretch edges already built at units::K_STACK",
        note: Some(
            "The adopted value is 4.0 since P8f (units::K_STACK_SCALE, read by \
             pipeline::K_STACK_SCALE_DEFAULT), first tuned at 0.25 against deposited structures \
             together with the earlier bend diagonal and curl scale; the legacy value is 1/30 = 0.033333. The staged \
             route's 1.0 is not reachable here. Applied by RESCALING matched edges, never by \
             rebuilding, and the selector matches on the unscaled K_STACK to 5%: a value that \
             leaves an edge within 5% of K_STACK will be applied twice on a second pass.",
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
        name: "clasp_scale",
        get: |f| FlagValue::Float(f.clasp_scale),
        set: |f, v| v.float().map(|x| f.clasp_scale = x),
        help: "model::clasp - scale on the crossover, propeller and curl restraints on the stems \
               of a clasp (a loop drawn open, which the relax pulls shut, and not joined to \
               another copy); 1 turns the rule off",
        note: Some(
            "In (0, 1]. A loop left open by its role is not a clasp. The stems are the stacks \
             holding the first paired nucleotide within 3 steps outside each loop half. A clasp's \
             hinge is weak: it lets a closing clasp pull the junction it attaches through into \
             the conformer it needs, where fixed stiffness charges for it everywhere. The adopted \
             0.01 keeps the hinges weak through the whole relax: restoring \
             them after the fold, or re-resting them where it left them, fitted the deposits \
             worse. A design with no clasp is unchanged.",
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
        name: "kl_close_order",
        get: |f| FlagValue::Text(f.kl_close_order.as_str().to_string()),
        set: |f, v| {
            f.kl_close_order = KlCloseOrder::parse(&v.text()?)?;
            Ok(())
        },
        help: "session (kl_close) - \"together\" (adopted) closes every clasp in the same solves; \
               \"driver_first\" closes one first, alone, and adds the others one stage at a time",
        note: Some(
            "The schedule only: the energy function and score are unchanged, so the final \
             energy compares with a together run's. A clasp is a loop with role close that the \
             drawing leaves open (its halves more than 2 nm apart) and the run's start has not \
             closed. With two or more, driver_first runs one solve per clasp but the last before \
             the usual solves: the first with only the driver closing (the others given the \
             role open), each next with one more, in the order kl_close_keys gives, else the \
             nearest first. Parallel clasps closed all at once can wind around each other; one \
             at a time, each closes against what the ones before it hold. If the driver is not \
             seated after its stage (register formed, or its mean rung within 1.5 A of its \
             target), the clasps close together from the run's start, and the report says so.",
        ),
    },
    FlagSpec {
        name: "kl_close_keys",
        get: |f| FlagValue::Text(f.kl_close_keys.clone()),
        set: |f, v| {
            f.kl_close_keys = v.text()?;
            Ok(())
        },
        help: "session (kl_close) - under driver_first, the clasps' closing order, \
               comma-separated loop keys",
        note: Some(
            "Empty (the default): the clasp whose halves are nearest where the run starts \
             first, ties in the design's order. Clasps not named close after the named ones, \
             nearest first. A key that is not a clasp of the run is refused when it starts, \
             naming the clasps.",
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
             each restraint any copy carries; the reduced pre-solve (dom_bend), which moves \
             each copy on its own, runs from the ring and its result \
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
            "The final stage turns on the directional crossover bend (xobend::XO_BEND_K), rests \
             every propeller record 12.2 degrees off the drawing at propeller_scale 0.0927, and \
             turns the domain-bend drive off; the model is otherwise the relax's own, rests drawn. \
             At crossovers the deposits' helices bend away from the helix they cross to, and \
             cross at a larger angle than the drawing's parallel helices; started from the \
             drawing these terms pull young 6HB-C out of its conformer, so they act once the fold \
             has found its basin. Measured on 7PTL, 7PTK, 7PTQ, 7PTS, the 5HT-B three-tile map \
             and the 6HB-C dimers; rests and stiffnesses read from five deposits.",
        ),
    },
    FlagSpec {
        name: "xo_final",
        get: |f| FlagValue::Bool(f.xo_final),
        set: |f, v| v.boolean().map(|x| f.xo_final = x),
        help: "solve::xobend - this relax is the final crossover stage (run by xo_stage)",
        note: Some(
            "Set by xo_stage on its second relax, with dom_bend off and propeller_scale = 0.0927 \
             (Flags::final_stage). Set those yourself, with xo_stage off, on \
             a relax --start'ed from a relaxed result to run only that stage.",
        ),
    },
    FlagSpec {
        name: "stall_kicks",
        get: |f| FlagValue::Uint(f.stall_kicks),
        set: |f, v| v.uint().map(|x| f.stall_kicks = x),
        help: "pipeline - relaxes from a perturbed start when the final relax stalls; 0 is off",
        note: Some(
            "A stalled relax (gradient ratio above the converged range) is restarted from its \
             own end with every site displaced by a seeded Gaussian of STALL_KICK_NM, up to this \
             many times while it stays stalled. A kick is kept only if it converges where the \
             current result did not, or ends lower at the same status, so a converged result is \
             never touched and the outcome is deterministic. The report lists every kick.",
        ),
    },
    FlagSpec {
        name: "curl_polish",
        get: |f| FlagValue::Bool(f.curl_polish),
        set: |f, v| v.boolean().map(|x| f.curl_polish = x),
        help: "pipeline - continues a stalled final relax with curl's exact gradient",
        note: Some(
            "For a term whose solve gradient approximates its energy's: where that approximation \
             is most of the gradient left, the relax stalls. A \
             stalled final relax (gradient ratio above the converged range) is then continued \
             with the exact gradient, before any stall kick, and kept on the same rule as a kick. \
             A relax that converges is never touched, and no attached term now has an \
             approximate gradient, so nothing is.",
        ),
    },
    FlagSpec {
        name: "quick_start",
        get: |f| FlagValue::Bool(f.quick_start),
        set: |f, v| v.boolean().map(|x| f.quick_start = x),
        help: "pipeline - from a supplied start shape, skip the start-up stages",
        note: Some(
            "For a relax that continues from a shape already relaxed, as Adjust's after an \
             edit: the domain-bend drive and the cage, rest and axis-bend continuations are \
             skipped, \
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
            "The gradient is the energy's own. The adopted 0.0159 (units::CURL_SCALE) puts \
             K_CURL * curl_scale at 22.3 pN nm/rad^2, kT over the variance of the 46 curl records \
             in five deposits (a lower bound). It was 0.05, from a screen against 7PTL, 7PTK and \
             EMD-13592; the legacy value is 0.5.",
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
             hundred nucleotides can need 20000+, so a low cap silently returns a non-minimum. \
             From 100k iterations on, a run whose shape stops changing ends first, labeled \
             settled (the shape stop, lbfgs::ShapeStop), which is not a minimum either.",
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
        help: "TwistTerm scale (uniform stiffness where twist_complement_k is 0)",
        note: Some(
            "0.035 (R14). With twist_complement_k > 0 (the default) each step's stiffness is the \
             complement's max(0, K* - K_truss) instead, whatever twist_scale is (it must stay \
             positive).",
        ),
    },
    FlagSpec {
        name: "helix_rise_k",
        get: |f| FlagValue::Float(f.helix_rise_k),
        set: |f, v| v.float().map(|x| f.helix_rise_k = x),
        help: "solve::twist::TwistTerm — rise stiffness of each twist-restrained step, pN/nm",
        note: Some(
            "850 (R14); 0 with helix_rise_twist_k = 0 turns the rise part off. Per step E = k_h/2 dh^2 + k_hw dh dw + \
             k_w/2 dw^2, k_w the twist term's own stiffness, the rise rested at the built value. \
             On a stack of RISE_STENCIL_BP (18) bp or more the rise is read on three one-turn \
             chords half a turn apart, weighted so the bp-midpoint offsets cancel and a bend does \
             not read as rise; a shorter stack reads its twist chord's length over the steps it \
             spans. A step whose built rise is more than RISE_HELICAL_TOL (20%) off the ideal \
             duplex's read keeps its twist part alone; the run log counts them.",
        ),
    },
    FlagSpec {
        name: "helix_rise_twist_k",
        get: |f| FlagValue::Float(f.helix_rise_twist_k),
        set: |f, v| v.float().map(|x| f.helix_rise_twist_k = x),
        help: "solve::twist::TwistTerm — rise-twist coupling of each twist-restrained step, pN/rad",
        note: Some(
            "45 (R14). The cross term k_hw dh dw of helix_rise_k's quadratic; positive k_hw makes an \
             overwound step shorter. The step's quadratic is positive definite only while \
             k_hw^2 < helix_rise_k * k_w.",
        ),
    },
    FlagSpec {
        name: "axis_bend_lp_scale",
        get: |f| FlagValue::Float(f.axis_bend_lp_scale),
        set: |f, v| v.float().map(|x| f.axis_bend_lp_scale = x),
        help: "solve::axisbend — multiplier on K_AXIS_BEND (the persistence length the term adds)",
        note: Some(
            "1.13 (R14). Scales the 38.9 nm (AXIS_BEND_LP_NM) the term adds; the ramp stages \
             scale from the scaled value.",
        ),
    },
    FlagSpec {
        name: "twist_complement_k",
        get: |f| FlagValue::Float(f.twist_complement_k),
        set: |f, v| v.float().map(|x| f.twist_complement_k = x),
        help: "solve::twist::TwistTerm — per-step torsional complement K* (pN*nm/rad^2; 0 off)",
        note: Some(
            "1145 (R14), fitted on the duplex set (C 100 nm at 298 K on all seven sources); 0 \
             turns it off. Each twist step's stiffness becomes max(0, K* - K_truss), K_truss = \
             1/(b' H^-1 b): b the step's twist-read gradient, H the material Hessian J'KJ of the \
             bonded truss (every stretch edge and bend triple, topology and stiffness as built) on \
             the reference geometry (each stack's ideal duplex superposed on its built sites, the \
             truss rested there), ridged 1e-4 pN/nm, pivots floored at 1e-4. On a stack under 8 \
             bp the target is K* over the read's gain squared; on a ring solved as one, K_truss \
             is averaged over each step's images in the other copies. Needs twist_axis = \
             \"one_turn\". The run log prints the distribution and the terms the truss leaves \
             out.",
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
             flank between loop and stem is not caged (the flank release governs it). A stem \
             with fewer than two pairs is caged as far as it exists and reported. Refused with \
             any other template (it would be a silent no-op) and with kl_formed_rest: a config \
             choosing either must set kl_weld_motif = false explicitly.",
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
             declaration decides a loop of four pairs or fewer whatever its context reads, \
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
             the flank release does not decide it; flanks the motif does not reach stay under \
             the release.",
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
             observable solve::curvature defines, as a two-sided quadratic about each \
             window's BUILT curvature rather than a one-sided barrier above a ceiling, so a local \
             kink costs as much as the smooth bend it replaces. Without it the stack truss has \
             an effective bending persistence length of 14-16 nm against dsRNA's 60, and \
             the cheap mode is per-step shear rather than bending. Stiffness is the \
             persistence length the truss does NOT supply \
             (solve::axisbend::AXIS_BEND_LP_NM 38.9 nm), since energy terms add at fixed \
             deformation; the measured total is asserted at two bend amplitudes. Read at \
             the per_step reduction, because the rod energy \
             is a sum over steps. The relax reaches full stiffness through \
             AXIS_BEND_RAMP_STAGES (1e-3, 1e-2, 1e-1), each stage capped and reported, \
             because a structure that has to reorganize globally cannot do it against the \
             calibrated constant. Attaching the term also splits every stack at its \
             register breaks, so that splitting is part of the default path.",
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
        name: "dom_bend",
        get: |f| FlagValue::Bool(f.dom_bend),
        set: |f, v| v.boolean().map(|x| f.dom_bend = x),
        help: "solve::dombend::dombend_positions - a domain-bend drive before the fold",
        note: Some(
            "ON by default. The upstream parameterization: six parameters per DOMAIN (three rotation in radians, \
             three translation in nm), TWO per helical stack (a Cartesian bend vector in \
             degrees of total stack bend, driving an isometric bend of that helix), and three \
             per unpaired nucleotide left loose. Domains come from \
             solve::junction::domain_groups over the SAME stack list the bodies are taken \
             from - helix_segments at units::MIN_BP - which is what makes a group index name the \
             helix it is applied to. Every unpaired nucleotide reachable along the backbone \
             is bound to its domain, so a cage pull becomes a torque rather than travel along \
             a loop's own tether. The cage stiffness is then walked through the upstream \
             kissing-loop ramp (60, 300, 1000, 3000 pN/nm as multiples of K_KL_PHYSICAL, then \
             the assembled stiffness) with a bounded relax per stage, and each stage reports \
             its stiffness, iterations, energy and DOMAIN POSE. It is not \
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
        name: "assembly_expand",
        get: |f| FlagValue::Bool(f.assembly_expand),
        set: |f, v| v.boolean().map(|x| f.assembly_expand = x),
        help: "model::assembly - start a single ring of copies from a ring construction about \
               the design's own smallest principal axis instead of the walk's seated poses",
        note: Some(
            "Read only when the join graph is exactly the ordered cycle 0-1-...-(n-1)-0 with \
             n >= 3 (`AssemblySpec::is_single_ring`); inert for dimers, for any other join graph \
             and for a lattice, which start from the placement walk or their own construction. \
             The ring lays copy k's START at turn 2*pi*k/n about the copy's smallest principal \
             axis, so the start closes exactly and no join is fitted; the joins then close in the \
             solve. The build and its rests stay the walk's, as for the belt (since 2026-11-04; \
             before, the ring step was the build, and a ring start relaxed under other \
             inter-copy rests than the other starts and than the score of its result). The ring axis is the copy's, not the joins': when the join's own screw axis \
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
        name: "assembly_belt_chord",
        get: |f| FlagValue::Bool(f.assembly_belt_chord),
        set: |f, v| v.boolean().map(|x| f.assembly_belt_chord = x),
        help: "model::assembly - a belt started alone sits at the radius keeping the join fit's \
               copy-to-copy chord, r_fit sin(turn / 2) / sin(pi / n), instead of the fit's own",
        note: Some(
            "Off in both sets: the ring-start search (assembly_belt and assembly_expand on, no \
             radius set) relaxes the chord start as its second start whatever this says, and \
             skips it when the chord radius is within 1 % of the fit's. This flag picks the \
             radius only when the belt starts alone (assembly_expand off). The fit's rise is not part of the chord kept, \
             as the belt has none.",
        ),
    },
    FlagSpec {
        name: "assembly_bent_start",
        get: |f| FlagValue::Bool(f.assembly_bent_start),
        set: |f, v| v.boolean().map(|x| f.assembly_bent_start = x),
        help: "model::bent_start - start a repeated chain or ring from the bent middle unit of a \
               relaxed short chain of the same joins, placed along its screw or on its belt",
        note: Some(
            "ON by default (2026-11-03). For a join list that repeats every p copies (an open \
             chain longer than 3p + 1 copies, or a ring of three or more units), the open chain \
             of 3p + 1 copies with the same joins is relaxed first; the screw from its middle \
             unit (copies p .. 2p) to the next is the long chain's own. A chain then starts as \
             copies of that bent unit along the screw, at seven turns (its own and -1.5 to +1.5 \
             degrees a unit), each relaxed and the lowest kept; a ring as those copies on the \
             belt about the screw's axis, which the ring-start search relaxes as a fourth start \
             (kept when lowest) and a belt started alone (assembly_expand off) takes in place of \
             the drawn copy's. The model, its rests and every term stay the drawn design's. \
             Measured on the 23-copy LZB13 chain (plain solver): E 5378.996 from the -1.0 degree \
             start against 5378.673 from the drawn start, in 1202 s against 2736 s. A lattice, \
             copies cut from several designs, junction pivots or no repeat start as before, \
             with a notice.",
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
             loop is uncaged there, so the KL braces would otherwise reach it: the fixture, \
             stem braces and half-rigid braces at the drawn distances, which hold its halves in \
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
    /// [`Error::Inconsistent`] for a clasp scale outside (0, 1], a facing offset that is not a
    /// positive distance, the final crossover stage asked for inside itself (`xo_stage` with
    /// `xo_final`), `kl_weld_motif` without the motif template, or `kl_weld_motif` together with
    /// `kl_formed_rest`.
    pub fn check_combinations(&self) -> Result<()> {
        if !(self.clasp_scale > 0.0 && self.clasp_scale <= 1.0) {
            return Err(Error::Inconsistent(format!(
                "clasp_scale = {} is outside (0, 1]: it scales the clasp stems' restraints down \
                 for the fold, 1 leaving them as they are, and 0 or less would leave those \
                 junctions unrestrained or pushing the wrong way",
                self.clasp_scale
            )));
        }
        if !(self.helix_rise_k >= 0.0 && self.helix_rise_k.is_finite()) {
            return Err(Error::Inconsistent(format!(
                "helix_rise_k = {} must be 0 (off) or a finite positive stiffness in pN/nm",
                self.helix_rise_k
            )));
        }
        if !self.helix_rise_twist_k.is_finite()
            || (self.helix_rise_twist_k != 0.0 && self.helix_rise_k <= 0.0)
        {
            return Err(Error::Inconsistent(format!(
                "helix_rise_twist_k = {} needs a finite value and helix_rise_k > 0: a rise-twist \
                 coupling without a rise stiffness is unbounded below (to turn the rise part off, \
                 set helix_rise_twist_k = 0 as well)",
                self.helix_rise_twist_k
            )));
        }
        if !(self.axis_bend_lp_scale > 0.0 && self.axis_bend_lp_scale.is_finite()) {
            return Err(Error::Inconsistent(format!(
                "axis_bend_lp_scale = {} must be a finite positive multiplier (axis_bend = false \
                 turns the term off)",
                self.axis_bend_lp_scale
            )));
        }
        if !(self.twist_complement_k >= 0.0 && self.twist_complement_k.is_finite()) {
            return Err(Error::Inconsistent(format!(
                "twist_complement_k = {} must be 0 (off) or a finite positive K* in pN*nm/rad^2",
                self.twist_complement_k
            )));
        }
        if self.twist_complement_k > 0.0 && self.twist_scale <= 0.0 {
            return Err(Error::Inconsistent(
                "twist_complement_k needs twist_scale > 0: the complement is carried on the twist \
                 term's per-step factors"
                    .into(),
            ));
        }
        if self.twist_complement_k > 0.0
            && self.twist_axis != crate::solve::twist::TwistAxis::OneTurn
        {
            return Err(Error::Inconsistent(
                "twist_complement_k needs twist_axis = \"one_turn\": K* is calibrated on the \
                 one-turn read, and the midpoint read has no per-step factors to carry it"
                    .into(),
            ));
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
        if self.kl_template_source != crate::model::build::TemplateChoice::Motif
            && self.kl_weld_motif
        {
            return Err(Error::Inconsistent(format!(
                "kl_weld_motif = true (the default) needs kl_template_source = \"motif\" (this config \
                 has {:?}); with any other template the weld cage has no motif to take its rests \
                 from, so the flag would be a silent no-op. To fold with this template set \
                 kl_weld_motif = false as well",
                self.kl_template_source.as_str()
            )));
        }
        if self.kl_close_order == KlCloseOrder::Together && !self.kl_close_keys.trim().is_empty() {
            return Err(Error::Inconsistent(format!(
                "kl_close_keys = {:?} orders the clasps under kl_close_order = \"driver_first\"; \
                 with \"together\" every clasp closes at once and the order would do nothing",
                self.kl_close_keys
            )));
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
         dom_bend is the adopted reduced pre-solve",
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

/// The value a removed flag is fixed at: what every run now uses, and the only value a
/// config may still write for it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Fixed {
    /// A boolean.
    Bool(bool),
    /// A number.
    Float(f64),
    /// A non-negative integer.
    Uint(usize),
    /// A name.
    Text(&'static str),
    /// An optional number fixed at none, written `"none"`.
    NoneFloat,
    /// An optional path fixed at none, written by omitting the key.
    Absent,
}

impl Fixed {
    /// Whether a TOML value states this value.
    fn holds(self, v: &toml::Value) -> bool {
        match self {
            Self::Bool(b) => v.as_bool() == Some(b),
            Self::Float(x) => as_f64(v) == Some(x),
            Self::Uint(n) => v.as_integer().and_then(|i| usize::try_from(i).ok()) == Some(n),
            Self::Text(s) => v.as_str() == Some(s),
            Self::NoneFloat => v.as_str() == Some("none"),
            Self::Absent => false,
        }
    }
}

impl std::fmt::Display for Fixed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Bool(b) => write!(f, "{b}"),
            Self::Float(x) => write!(f, "{x:?}"),
            Self::Uint(n) => write!(f, "{n}"),
            Self::Text(s) => write!(f, "{s:?}"),
            Self::NoneFloat => write!(f, "\"none\""),
            Self::Absent => write!(f, "none (the key omitted)"),
        }
    }
}

/// Flags removed from the configurable set, each with the value the code now always runs
/// at. A config or a saved run may still write one at that value, as every run saved
/// before the removal does; any other value is refused by name, since the code that
/// honoured it is gone. Written configs and run headers no longer list them.
pub const REMOVED_FLAGS: [(&str, Fixed); 92] = [
    ("akl_unit", Fixed::Bool(true)),
    ("aptamer_motif", Fixed::Bool(false)),
    ("assembly_belt_radius_nm", Fixed::NoneFloat),
    ("assembly_facing", Fixed::Bool(true)),
    ("assembly_join_stack", Fixed::Bool(true)),
    ("assembly_palindromic_sites", Fixed::Bool(true)),
    ("assembly_place_all_joins", Fixed::Bool(true)),
    ("axis_bend_onset_deg", Fixed::Float(2.2)),
    ("backbone_wall", Fixed::Bool(true)),
    ("bend_polish", Fixed::Bool(false)),
    ("bend_polish_maxiter", Fixed::Uint(60000)),
    ("brace_long_scale", Fixed::Float(1.0)),
    ("bulge_pairs", Fixed::Bool(true)),
    ("bulge_rest", Fixed::Bool(true)),
    ("capsule_chain_local", Fixed::Bool(true)),
    ("capsule_radius_nm", Fixed::NoneFloat),
    ("capsules", Fixed::Bool(true)),
    ("clasp_joins", Fixed::Bool(false)),
    ("clasp_retighten", Fixed::Bool(false)),
    ("coax_chain", Fixed::Bool(false)),
    ("coaxial_seam_stack", Fixed::Bool(true)),
    ("contact_mode", Fixed::Text("quadratic")),
    ("crossover_band", Fixed::Bool(true)),
    ("crossover_rest", Fixed::Bool(true)),
    ("crossover_rest_target", Fixed::Text("built")),
    ("crossover_scale", Fixed::Float(8.0)),
    ("curl_frozen_axis", Fixed::Bool(false)),
    ("curl_term", Fixed::Bool(true)),
    ("curvature_scale", Fixed::Text("coherent")),
    ("curvature_wall", Fixed::Bool(false)),
    ("degenerate_step_repair", Fixed::Bool(true)),
    ("dom_bend_copy_domain", Fixed::Bool(false)),
    ("dom_bend_maxiter", Fixed::Uint(400000)),
    ("dom_bend_precondition", Fixed::Bool(true)),
    ("dom_bend_schedule", Fixed::Text("ramp")),
    ("dom_bend_stage_stall", Fixed::Float(0.0031)),
    ("duplex_rest_source", Fixed::Text("aform")),
    ("export_seam_span", Fixed::Bool(false)),
    ("junction_state_cut", Fixed::Float(3.0)),
    ("junction_state_workers", Fixed::Uint(0)),
    ("k_rep", Fixed::Float(6000.0)),
    ("kl_bend_balance", Fixed::Bool(true)),
    ("kl_bend_balance_k", Fixed::Float(80000.0)),
    ("kl_bkl_motif", Fixed::Bool(true)),
    ("kl_break_dg_scale", Fixed::Float(6.0)),
    ("kl_break_per_copy", Fixed::Bool(false)),
    ("kl_cage_ramp", Fixed::Bool(true)),
    ("kl_cage_ramp_converge", Fixed::Bool(true)),
    ("kl_coax_axis", Fixed::Bool(true)),
    ("kl_coaxial", Fixed::Bool(true)),
    ("kl_coaxial_n_stem", Fixed::Uint(6)),
    ("kl_coaxial_scale", Fixed::Float(6.0)),
    ("kl_context_select", Fixed::Bool(true)),
    ("kl_fixture_k", Fixed::NoneFloat),
    ("kl_half_all", Fixed::Bool(true)),
    ("kl_half_k", Fixed::Float(50000.0)),
    ("kl_hih_motif", Fixed::Bool(true)),
    ("kl_pose_scale", Fixed::Float(2.0)),
    ("kl_register", Fixed::Bool(true)),
    ("kl_register_scale", Fixed::Float(8.0)),
    ("kl_release_flank", Fixed::Bool(true)),
    ("kl_stem_braces", Fixed::Bool(true)),
    ("kl_template", Fixed::Text("tilted")),
    ("loop_roles_default", Fixed::Text("ask")),
    ("min_bp", Fixed::Uint(6)),
    ("motif_boundary_brace", Fixed::Bool(false)),
    ("motif_capsule", Fixed::Bool(false)),
    ("motif_lock", Fixed::Bool(true)),
    ("motif_lock_unpaired", Fixed::Bool(false)),
    ("motif_lock_validate", Fixed::Bool(true)),
    ("natural_junction", Fixed::Bool(true)),
    ("nick_bend_scale", Fixed::Float(0.1)),
    ("propeller_live_shaft", Fixed::Bool(true)),
    ("propeller_term", Fixed::Bool(true)),
    ("reference_dat", Fixed::Absent),
    ("reference_txt", Fixed::Absent),
    ("rigid_stage", Fixed::Bool(false)),
    ("rigid_stage_maxiter", Fixed::Uint(400000)),
    ("rigid_stage_schedule", Fixed::Text("ramp")),
    ("seam_braces", Fixed::Bool(true)),
    ("seat_drawn_cells", Fixed::Bool(true)),
    ("segment_split_declared", Fixed::Bool(false)),
    ("ss_linker_free", Fixed::Bool(false)),
    ("stack_axis_smooth", Fixed::Float(4.0)),
    ("stack_fit", Fixed::Text("chained")),
    ("stall_kick_nm", Fixed::Float(0.03)),
    ("twist_band", Fixed::Bool(false)),
    ("twist_term", Fixed::Bool(true)),
    ("twist_under_penalty", Fixed::Float(1.0)),
    ("xo_bend_k", Fixed::Float(crate::solve::xobend::XO_BEND_K)),
    ("xo_propeller_offset_deg", Fixed::Float(crate::solve::xobend::XO_PROPELLER_OFFSET_DEG)),
    ("xo_propeller_scale", Fixed::Float(crate::solve::xobend::XO_PROPELLER_SCALE)),
];

/// The value a removed flag is fixed at, if it was removed.
#[must_use]
pub fn removed_flag(name: &str) -> Option<Fixed> {
    REMOVED_FLAGS.iter().find(|(n, _)| *n == name).map(|(_, v)| *v)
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
    /// pseudoknots exactly as declared, unless `blocks` gives it.
    pub assembly: Option<crate::model::assembly::AssemblySpec>,
    /// The `[assembly]` block given as blocks (`[[assembly.block]]`, saved runs, and
    /// `[[assembly.block_join]]`); `assembly` is then `None`, as the flat assembly needs the
    /// runs read ([`crate::model::blocks`]).
    pub blocks: Option<crate::model::blocks::BlockConfig>,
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
        // A copy's own design and a block's run are named relative to the config, as the
        // config is moved with them.
        if let (Some(a), Some(dir)) = (c.assembly.as_mut(), p.parent()) {
            a.resolve_copy_designs(dir);
        }
        if let (Some(b), Some(dir)) = (c.blocks.as_mut(), p.parent()) {
            b.resolve_runs(dir);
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
            if crate::model::blocks::is_block_table(at) {
                out.blocks = Some(crate::model::blocks::BlockConfig::from_toml(at)?);
            } else {
                out.assembly = Some(crate::model::assembly::AssemblySpec::from_toml(at)?);
            }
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
    /// A removed flag ([`REMOVED_FLAGS`]) is accepted at its fixed value and ignored.
    ///
    /// # Errors
    /// Unknown, retired, out-of-scope, or wrong-typed key, or a removed flag at any value but
    /// its fixed one.
    pub fn from_toml(t: &toml::Table) -> Result<Self> {
        let mut f = Self::default();
        let mut removed = Vec::new();
        for (key, v) in t {
            if let Some(fixed) = removed_flag(key) {
                removed.push((key, fixed, v));
                continue;
            }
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
        for (key, fixed, v) in removed {
            // `kl_bkl_motif = false` was required beside any template but the motif's, where
            // no branched motif applies, and that is how the build still reads it.
            let bkl_off = key == "kl_bkl_motif"
                && v.as_bool() == Some(false)
                && f.kl_template_source != crate::model::build::TemplateChoice::Motif;
            if !fixed.holds(v) && !bkl_off {
                return Err(Error::Inconsistent(format!(
                    "flag {key:?} was removed: every run now uses {key} = {fixed}, and this \
                     config writes {v}. Delete the line"
                )));
            }
        }
        f.check_combinations()?;
        Ok(f)
    }
}

impl Flags {
    /// Renders as a `[flags]` TOML table, the inverse of [`Flags::from_toml`].
    ///
    /// Emits every [`FLAGS`] entry, including defaults, so a saved run reloads with the exact
    /// config it was solved under. Reading
    /// and writing walk the one table, so a flag cannot parse without also serialising.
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
