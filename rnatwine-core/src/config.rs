//! Run configuration: TOML schema with `[run]`, `[flags]`, `[constants]` sections.
//! Unknown keys anywhere are errors; an unrecognised flag is a hard error, not a silent no-op.
//! `[constants]` entries must match the compiled value; a config cannot rebind a constant at runtime.
//!
//! A flag is written in three adjacent places and nowhere else: its [`Flags`]
//! field, its [`Default`] line, and its [`FLAGS`] table entry. Reading TOML,
//! writing TOML and the app's parameter panel all walk that one table.

use std::collections::BTreeMap;
use std::path::Path;

use crate::error::{Error, Result};

/// The sections a config may declare. Anything else raises.
pub const SECTIONS: [&str; 3] = ["run", "flags", "constants"];

/// The `[run]` block: what to fold and where to put it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunSection {
    /// Path to the design registry.
    pub designs: Option<String>,
    /// Output directory.
    pub out: Option<String>,
    /// Trials per design. **1 is the standing decision** — single-start.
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

/// The adopted flag set. Field names are the Python flag names verbatim, so a
/// `[flags]` key maps to a field by name.
#[derive(Debug, Clone, PartialEq)]
pub struct Flags {
    /// Rigid-body decomposition floor, bp. Also the capsule term's floor.
    pub min_bp: usize,
    /// Point-repulsion stiffness. Reaches only the capsule term.
    pub k_rep: f64,
    /// Volumetric helix exclusion.
    pub capsules: bool,
    /// KL coaxial-alignment restraint.
    pub kl_coaxial: bool,
    /// Per-step twist penalty.
    pub twist_term: bool,
    /// KL relative-pose restraint (register + pose).
    pub kl_register: bool,
    /// Intra-half rigid cages on every KL half.
    pub kl_half_rigid: bool,
    /// Crossover azimuth restraint.
    pub curl_term: bool,
    /// Crossover propeller restraint.
    pub propeller_term: bool,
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
    /// Where crossover edges rest and how they are found; `Deposit` is the adopted one.
    /// `Inferred` is the legacy span classifier and the design's own inferred length.
    pub crossover_rest_source: crate::io::elastic_build::CrossoverRestSource,
    /// How the PDB exporter closes a crossover linkage: `Deposit` refits the two
    /// flanking sugar-phosphates under the deposit backbone prior; `Rotate` is the
    /// legacy phosphate rotation alone.
    pub crossover_unit: CrossoverUnit,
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
    /// Curl scale.
    pub curl_scale: f64,
    /// Bend-balance stiffness.
    pub kl_bend_balance_k: f64,
    /// Stems included either side of a KL by the coaxial restraint.
    pub kl_coaxial_n_stem: usize,
    /// KL coaxial scale.
    pub kl_coaxial_scale: f64,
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
    /// Score, cage and weld every loop the dot-bracket classifies as a branched kissing
    /// loop against the deposited bKL motif (PDB 8TVZ) instead of the KL motif. ON by
    /// default; legal only with `kl_template_source = "motif"`.
    pub kl_bkl_motif: bool,
    /// Stiffness continuation on the motif cage when a caged loop is built farther than
    /// `solve::cageramp::CAGE_RAMP_TRIGGER_NM` from a cage rest. ON by default; a design
    /// with no such loop is untouched by it.
    pub kl_cage_ramp: bool,
}

impl Default for Flags {
    /// The adopted-path effective values before any config is applied.
    fn default() -> Self {
        Self {
            min_bp: 6,
            // `fold`'s 6000.0 wins over `build_solve_model`'s None.
            k_rep: 6000.0,
            capsules: true,
            kl_coaxial: true,
            twist_term: true,
            kl_register: true,
            kl_half_rigid: true,
            curl_term: true,
            propeller_term: true,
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
            crossover_rest_source: crate::io::elastic_build::CrossoverRestSource::Deposit,
            crossover_unit: CrossoverUnit::Deposit,
            // Term is OFF unless a config asks for it.
            kl_formed_rest: false,
            kl_diag_scale: None,
            coax_chain: false,

            brace_long_scale: 1.0,
            capsule_radius_nm: None,
            contact_mode: "quadratic".to_string(),
            crossover_scale: 8.0,
            curl_scale: crate::units::CURL_SCALE,
            kl_bend_balance_k: 8.0e4,
            kl_coaxial_n_stem: 6,
            kl_coaxial_scale: 6.0,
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
            kl_bkl_motif: true,
            kl_cage_ramp: true,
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

    /// [`Flags::adopted`] under the legacy KL geometry, twist observable, crossover rest and
    /// physics values: `twist_axis = "midpoint"`, `kl_template_source = "coarse"`,
    /// `kl_weld_motif = false`, `kl_bkl_motif = false`, `kl_cage_ramp = false`,
    /// `crossover_rest_source = "inferred"`, `crossover_unit = "rotate"`,
    /// `k_stack_scale = 1/30`, `k_diagonal_bend = 459.5`, `curl_scale = 0.5`.
    ///
    /// The Python references were generated under this set, so parity tests build on it.
    /// It is not the shipped default; a run wanting it sets the ten keys explicitly.
    /// The physics values are pinned here rather than inherited, so moving an adopted
    /// default cannot move the parity contract.
    #[must_use]
    pub fn legacy_python() -> Self {
        Self {
            twist_axis: crate::solve::twist::TwistAxis::Midpoint,
            kl_template_source: crate::model::build::TemplateChoice::Coarse,
            kl_weld_motif: false,
            kl_bkl_motif: false,
            kl_cage_ramp: false,
            crossover_rest_source: crate::io::elastic_build::CrossoverRestSource::Inferred,
            crossover_unit: CrossoverUnit::Rotate,
            k_stack_scale: crate::units::K_STACK_SCALE_LEGACY,
            k_diagonal_bend: Some(crate::units::K_DIAGONAL_BEND_LEGACY),
            curl_scale: crate::units::CURL_SCALE_LEGACY,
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
            Self::Text(_) => Self::Text(req_str(key, v)?),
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
    /// The [`Flags`] field name, which is also the TOML key and the Python
    /// flag name. One name, three places — that is what makes a config portable.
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
        help: "rigid-body decomposition floor; also CapsuleContact's floor AND \
               CaseOptions::min_kl_bp",
        note: Some(
            "THE MOST DANGEROUS KNOB HERE. Raising it above a loop's own bp count SILENTLY \
             REMOVES that loop's closing restraint — build_case gates on \
             `loop.pairs.len() < min_bp` and files the loop under unrestrained_loops — while \
             analysis::report::check goes on grading it, because check iterates \
             case.kissing_loops unfiltered and never calls restrained_open_loops(). Past the \
             loop bp count the stretch term collapses and the solved energy drops by an order \
             of magnitude while the report still shows every loop with unchanged gaps: A LOW \
             ENERGY HERE MEANS THE RESTRAINTS ARE GONE, NOT THAT THE STRUCTURE IMPROVED. Also \
             rebuilds the case, so an A/B across it compares two topologies.",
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
             travelling clasp, whose nucleotides are unpaired in the input, still has an \
             exclusion volume.",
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
             state-guarded in Python — the flag alone gates it. Under kl_template_source = \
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
        name: "k_diagonal_bend",
        get: |f| FlagValue::OptFloat(f.k_diagonal_bend),
        set: |f, v| v.opt_float().map(|x| f.k_diagonal_bend = x),
        help: "rescales the bend-sensitive stretch diagonal",
        note: Some(
            "TUNED VALUE — the adopted config sets 8065.0 (units::K_DIAGONAL_BEND), validated \
             against deposited structures together with k_stack_scale = 0.25 and curl_scale = \
             0.1. The legacy value is the measured/fitted 459.5, the unsoftened 919.0 halved \
             (\"bending at 50%\"), which the Python references were generated under and the \
             builder still emits. Applied to the bend-sensitive diagonal only: twist is a \
             zero-energy mode of this truss, so stiffening the other diagonal changes nothing. \
             The selector matches EITHER build-time value, because a selector keyed only on \
             919.0 finds nothing and the override silently no-ops.",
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
             with k_diagonal_bend and curl_scale; the legacy value the Python references were \
             generated under is 1/30 = 0.033333. The staged route's 1.0 is not reachable here \
             — multistart is removed upstream. Applied by RESCALING matched edges, never by \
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
            "Splits the bend across each rigid KL. Attached at TOP LEVEL — an early version sat \
             inside a chain_term guard that defaults off, so the flag was accepted and the term \
             was never built; the tell was byte-identical built energy with the flag on and off.",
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
             units::CROSSOVER_REST_NM = 0.920 nm, the centre-of-mass crossover span of 88 \
             crossovers in five deposited RNA-origami structures (PDB 7PTQ, 7QDU, 7PTS, 7PTL, \
             7PTK; sd 0.066 nm), and finds crossovers by TOPOLOGY: a covalent step whose two \
             nucleotides pair into different, non-coaxial helices, whatever its built span. \
             inferred (the legacy setting the Python references were generated under) finds \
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
             held, under bond/angle/stereocentre restraints, a repulsion from placed atoms \
             and a soft prior toward the deposit torsion library (88 crossovers in PDB 7PTQ, \
             7QDU, 7PTS, 7PTL, 7PTK); a fit that clashes or does not close falls back to the \
             phosphate rotation. rotate (the legacy setting) runs the phosphate rotation \
             alone. Coarse relaxation is unaffected; only the exported PDB changes.",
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
                     implemented in this port. `false` IS accepted — it was measured \
                     byte-identical to omitting the flag (edge digests, every counter, and the \
                     energy at built and both perturbed geometries) — but accepting `true` \
                     would report a term that was never built, which is the exact defect the \
                     adopted-path contract forbids. configs/coax_off.toml sets it false."
                        .into(),
                ));
            }
            f.coax_chain = false;
            Ok(())
        },
        help: "the coaxial-chain term — NOT IMPLEMENTED in this port",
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
        name: "curl_scale",
        get: |f| FlagValue::Float(f.curl_scale),
        set: |f, v| v.float().map(|x| f.curl_scale = x),
        help: "CurlTerm scale",
        note: Some(
            "HAZARD, not a preference: CurlTerm's frozen-axis finite-difference gradient is NOT \
             conservative, so a line search assuming g.d < 0 implies descent can stall. Raising \
             this makes an abnormal termination more likely — check the termination label, not \
             only the energy. The adopted 0.1 (units::CURL_SCALE) was tuned against deposited \
             structures together with k_stack_scale and k_diagonal_bend; the legacy value is \
             0.5. Curl must still outprice propeller rather than silence it: K_CURL * 0.1 \
             stays above K_PROPELLER * propeller_scale.",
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
            "Unset uses the compiled KL_FIXTURE_K. Overriding it is a departure from the value \
             every parity number was measured at.",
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
             softer — because that is what the approved runs used; it spells it as a \
             [constants] override, which this port reads onto this flag. Measured on 3HT: the \
             32 braces sum to 74533663 at 3.0e3 against 76037663 at 5.0e4, so the value does \
             reach the construction.",
        ),
    },
    FlagSpec {
        name: "plain_maxiter",
        get: |f| FlagValue::Uint(f.plain_maxiter),
        set: |f, v| v.uint().map(|x| f.plain_maxiter = x),
        help: "L-BFGS-B iteration cap on the plain route",
        note: Some(
            "Not physics: this cannot move the minimum, only whether the run reaches it. A run \
             that stops here is labelled iteration_cap and is NOT converged. Designs of a few \
             hundred nucleotides can need 20000+, so a low cap silently returns a non-minimum.",
        ),
    },
    FlagSpec {
        name: "propeller_scale",
        get: |f| FlagValue::Float(f.propeller_scale),
        set: |f, v| v.float().map(|x| f.propeller_scale = x),
        help: "PropellerTerm scale",
        note: Some(
            "The adopted 0.25 keeps the effective propeller stiffness (K_PROPELLER * 0.25) \
             below the effective curl stiffness (K_CURL * curl_scale) on purpose: curl must \
             outprice propeller, not silence it.",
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
             of 8 bp or more. midpoint (the legacy observable, the one the Python references \
             were generated under) measures about the chord between the step's two rung \
             midpoints, which sit 0.4-0.7 nm off the A-form axis, so it reads 37.2 deg/step on \
             a stem whose true twist is 32.3 and is calibrated through TWIST_OBS_GAIN. The \
             choice CHANGES THE ANSWER.",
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
             motif's centre-of-mass distances (model::kl_motif, from PDB 7PTQ); a closed \
             loop's built rung and diagonal stack edges are omitted so the cage is the only \
             restraint on those pairs. The same coordinates are the register/pose Kabsch \
             template and the formed test's twist profile and gap target; it needs no \
             reference and refuses a loop of more than 6 pairs. coarse \
             (the legacy setting, the one the Python references were generated under) lifts \
             the template off a formed loop in this design or a sibling reference; choosing it \
             also needs kl_weld_motif = false. deposited and deposited+intra build it from \
             three baked constants, index-free, so they need NO reference design. coarse+intra \
             still needs a formed loop. The choice CHANGES THE ANSWER: coarse and deposited \
             give materially different KL twist, so no two are interchangeable. Under every \
             choice but motif, pre-closed loops keep their built geometry and only open loops \
             are caged; RelaxationCase::cage records which loops the cage reached.",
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
             190 pairs) at the motif's centre-of-mass distances, so the loop is locked to the \
             stem ends, weld twist included, without a twist-term weld step. The unpaired \
             flank between loop and stem is not caged (kl_release_flank governs it). A stem \
             with fewer than two pairs is caged as far as it exists and reported. Refused with \
             any other template (it would be a silent no-op) and with kl_formed_rest: a config \
             choosing either must set kl_weld_motif = false explicitly.",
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
    /// template, or `kl_weld_motif` together with `kl_formed_rest`.
    pub fn check_combinations(&self) -> Result<()> {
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
}

impl Config {
    /// Parse a TOML config file.
    ///
    /// # Errors
    /// [`Error::Inconsistent`] for a bad section/flag/constant; [`Error::Io`] if the file can't be read.
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let p = path.as_ref();
        let text = std::fs::read_to_string(p).map_err(|e| Error::io(p, e))?;
        Self::from_toml(&text)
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

        let mut out = Self::default();
        if let Some(r) = table.get("run").and_then(toml::Value::as_table) {
            out.run = RunSection {
                designs: r.get("designs").and_then(|v| v.as_str()).map(str::to_string),
                out: r.get("out").and_then(|v| v.as_str()).map(str::to_string),
                trials: r.get("trials").and_then(toml::Value::as_integer),
                workers: r.get("workers").and_then(toml::Value::as_integer),
            };
        }
        if let Some(f) = table.get("flags").and_then(toml::Value::as_table) {
            out.flags = Flags::from_toml(f)?;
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
                        "constant {other:?} is not one this port can rebind; Rust reads its \
                         constants at the use site, so an unrecognised path would be a silent \
                         no-op"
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
            if OUT_OF_SCOPE_FLAGS.contains(&key.as_str()) {
                return Err(Error::Inconsistent(format!(
                    "flag {key:?} is OUT OF SCOPE for this port: the term it controls is not \
                     implemented (docs/term_reference.md). Accepting it would be a silent \
                     no-op, which is the exact defect the adopted-path contract forbids"
                )));
            }
            let Some(spec) = flag_spec(key) else {
                return Err(Error::Inconsistent(format!(
                    "unknown flag {key:?}; it is not a parameter of build_solve_model. \
                     Python's config.resolve validates against fold's signature and raises \
                     the same way — an unknown key is a typo, never a hint. This port accepts: \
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
