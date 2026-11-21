//! The editable parameter specification, as data rather than as widget code.
//!
//! Covers every field of `rnatwine_core::config::Flags` except the two reference paths;
//! name, label and tooltip prose come from that field's `FLAGS` entry.
//! [`validate`] round-trips edits through the real TOML reader, since clamps alone
//! cannot guarantee a config the reader would accept.
//!
//! Long-form notes: docs/app.md

use rnatwine_core::config::{self, FlagSpec, Flags};

pub use crate::params::Provenance;
/// A flag's current value. The core enum, so the panel, the config reader and
/// the diff all speak one vocabulary.
pub use rnatwine_core::config::FlagValue as Value;

/// The [`FLAGS`](rnatwine_core::config::FLAGS) entry for a knob.
///
/// Panics on a name that is not a flag, which is what makes the knob table
/// unable to claim a control over something `Flags` does not have.
fn spec(name: &str) -> &'static FlagSpec {
    config::flag_spec(name)
        .unwrap_or_else(|| panic!("knob {name:?} is not a field of Flags: it has no FLAGS entry"))
}

/// What the knob does, for grouping. Ordered as the panel shows them: the
/// kissing loops first, because closure is the primary objective.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Group {
    /// The KL register and pose restraints.
    KlRegisterPose,
    /// KL cages, braces and coaxial alignment — the geometry around a loop.
    KlGeometry,
    /// The stacking truss and the A-form twist penalty.
    StackingAForm,
    /// Crossover angle and rest length.
    Crossovers,
    /// Bending stiffness, curl and propeller.
    BendingCurl,
    /// Junction-local corrections: bulge rungs, seam braces, and holding a declared
    /// motif at its own exported geometry.
    Junctions,
    /// How copies of a tile are placed and joined into an assembly.
    Assembly,
    /// Not physics — the L-BFGS-B driver.
    Solver,
    /// Temporary corrections and off-by-default trials, kept reachable for comparison.
    Experimental,
}

impl Group {
    /// Every group, in panel order.
    pub const ALL: [Self; 9] = [
        Self::KlRegisterPose,
        Self::KlGeometry,
        Self::StackingAForm,
        Self::Crossovers,
        Self::BendingCurl,
        Self::Junctions,
        Self::Assembly,
        Self::Solver,
        Self::Experimental,
    ];

    /// Panel heading.
    #[must_use]
    pub fn title(self) -> &'static str {
        match self {
            Self::KlRegisterPose => "Kissing loops — register and pose",
            Self::KlGeometry => "Kissing loops — cages, braces and coaxial alignment",
            Self::StackingAForm => "Stacking and A-form twist",
            Self::Crossovers => "Crossovers",
            Self::BendingCurl => "Bending, curl and propeller",
            Self::Junctions => "Junctions — bulges and seams",
            Self::Assembly => "Assembly placement",
            Self::Solver => "Solver (not physics)",
            Self::Experimental => "Experimental",
        }
    }

    /// One line under the heading.
    #[must_use]
    pub fn blurb(self) -> &'static str {
        match self {
            Self::KlRegisterPose => {
                "Closure is the primary objective. The register term is a TWIST test, not a \
                 distance test — see the KL table, which always reports gap and twist error \
                 together."
            }
            Self::KlGeometry => {
                "The cages and braces that hold a loop's two halves as bodies, and the \
                 restraint that keeps the flanking stems coaxial."
            }
            Self::StackingAForm => {
                "The truss that gives a duplex its bending and torsional rigidity. Twist is a \
                 zero-energy mode of the truss alone, which is why the explicit twist term \
                 exists."
            }
            Self::Crossovers => {
                "The forced-parallel lattice stores tension; the natural-angle term releases \
                 it. This term is NOT zero at the built geometry, by design."
            }
            Self::BendingCurl => {
                "Curl and the final stage's propeller are set from the deposits' spread. Note \
                 the curl term's gradient is not conservative — see the curl_scale row."
            }
            Self::Junctions => {
                "Local corrections at bulges and seams: A:A rungs, and the two rest-length \
                 retargets that read the edge list after them."
            }
            Self::Assembly => {
                "Where copies start and how their joins are registered. Placement runs inside \
                 the build, so these change the starting structure; a lattice (tube or sheet) \
                 ignores the ring step."
            }
            Self::Solver => {
                "Changing this cannot change the minimum, only whether the run reaches it. A \
                 capped run is NOT converged."
            }
            Self::Experimental => {
                "Trials that are off by default, kept so an earlier result can be \
                 reproduced."
            }
        }
    }
}

/// The widget a knob needs, with its clamp range.
///
/// Ranges bound ergonomics, not validity - see module docs.
#[derive(Debug, Clone, PartialEq)]
pub enum Kind {
    /// A checkbox.
    Bool,
    /// A `DragValue` over an `f64`.
    Num {
        /// Lower clamp.
        min: f64,
        /// Upper clamp.
        max: f64,
        /// `DragValue` speed.
        speed: f64,
    },
    /// An `Option<f64>`: a checkbox for "use the built-in default", plus the
    /// number when it is overridden.
    OptNum {
        /// Lower clamp.
        min: f64,
        /// Upper clamp.
        max: f64,
        /// `DragValue` speed.
        speed: f64,
        /// The compiled constant `None` resolves to, so the panel can show the
        /// value that is actually in force rather than the word "none".
        default_value: f64,
        /// Where that constant lives, named so a reader can find it.
        default_name: &'static str,
    },
    /// A `DragValue` over a `usize`.
    Int {
        /// Lower clamp.
        min: usize,
        /// Upper clamp.
        max: usize,
    },
    /// A combo offering exactly the values [`Flags::from_toml`] accepts, over a
    /// field that reads and writes as text through the flag's own setter.
    Choice(&'static [&'static str]),
    /// A combo over a field that is a Rust enum rather than a `String`.
    ///
    /// Binds through [`set_template_source`], since a `&mut String` binding could hold an invalid value between frames.
    EnumChoice(&'static [&'static str]),
}

/// One editable parameter: which flag, and how the panel should show it.
///
/// The name, label and tooltip prose live in the flag's
/// [`FLAGS`](rnatwine_core::config::FLAGS) entry; what is here is the panel's
/// own business — where the row goes, which widget, what range.
#[derive(Debug, Clone)]
pub struct Knob {
    /// The flag this row edits, with its name and tooltip prose.
    pub spec: &'static FlagSpec,
    /// Where it belongs in the panel.
    pub group: Group,
    /// Widget and range.
    pub kind: Kind,
    /// Unit, or `""`.
    pub unit: &'static str,
    /// Where the standing value came from.
    pub provenance: Provenance,
    /// True when changing this rebuilds the **case**, not just the solve — so an
    /// A/B across it is comparing two topologies, not one topology under two
    /// parameter sets.
    pub changes_the_case: bool,
}

impl Knob {
    /// The flag name, which is also the TOML key.
    #[must_use]
    pub fn name(&self) -> &'static str {
        self.spec.name
    }

    /// The label the panel shows: the flag name.
    #[must_use]
    pub fn label(&self) -> &'static str {
        self.spec.name
    }

    /// The term this knob feeds, named as it appears in the source.
    #[must_use]
    pub fn term(&self) -> &'static str {
        self.spec.help
    }

    /// The rest of the tooltip: the hazard, the measurement, or the caveat.
    #[must_use]
    pub fn note(&self) -> &'static str {
        self.spec.note()
    }

    /// Whether editing this departs from a measured or fitted value, as
    /// opposed to a code default nobody has tuned.
    ///
    /// The panel marks these explicitly.
    #[must_use]
    pub fn departs_from_a_fit(&self) -> bool {
        matches!(
            self.provenance,
            Provenance::Measured | Provenance::FittedUntracedTarget | Provenance::ReproducedDefect
        )
    }
}

/// The two twist observables, in the order the panel offers them; `one_turn` is the adopted default.
pub const TWIST_AXES: &[&str] = &rnatwine_core::solve::twist::TwistAxis::NAMES;

/// The two crossover rest sources, in the order the panel offers them.
pub const CROSSOVER_REST_SOURCES: &[&str] =
    &rnatwine_core::io::elastic_build::CrossoverRestSource::NAMES;

/// The two crossover-linkage closures, in the order the panel offers them.
pub const CROSSOVER_UNITS: &[&str] = &rnatwine_core::config::CrossoverUnit::NAMES;

/// Which assemblies solve their junction states.
pub const JUNCTION_STATES: &[&str] = &rnatwine_core::config::JunctionStates::NAMES;

/// The closing orders of a tile's clasps.
pub const KL_CLOSE_ORDERS: &[&str] = &rnatwine_core::config::KlCloseOrder::NAMES;

/// The five KL template families, in the order the panel offers them.
///
/// `motif` is the default; it and the `deposited*` entries need no reference file. Every
/// other entry needs `kl_weld_motif` off, and the reader says so rather than build a
/// case the weld flag never reached.
pub const TEMPLATE_SOURCES: &[&str] =
    &["coarse", "deposited", "deposited+intra", "coarse+intra", "motif"];

/// Every editable knob, in panel order.
///
/// Every `Flags` field but those in [`NOT_KNOBS`], which gives the reasons.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn knobs() -> Vec<Knob> {
    use Group as G;
    use Provenance as P;
    vec![
        // ── kissing loops: cages, braces, coaxial ───────────────────────────
        Knob {
            spec: spec("kl_fixture"),
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            changes_the_case: false,
        },
        Knob {
            spec: spec("kl_half_rigid"),
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        Knob {
            spec: spec("kl_stem_k"),
            group: G::KlGeometry,
            kind: Kind::OptNum {
                min: 0.0,
                max: 1.0e7,
                speed: 500.0,
                default_value: rnatwine_core::model::kissing_loop::KL_STEM_K,
                default_name: "model::kissing_loop::KL_STEM_K",
            },
            unit: "pN/nm",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        Knob {
            spec: spec("kl_formed_rest"),
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("kl_diag_scale"),
            group: G::KlGeometry,
            kind: Kind::OptNum {
                min: 0.0,
                max: 100.0,
                speed: 0.05,
                default_value: 1.0,
                default_name: "unset = no boost (model::kl_diag::KL_DIAG_SCALE is 4.0)",
            },
            unit: "x",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("kl_template_source"),
            group: G::KlRegisterPose,
            kind: Kind::EnumChoice(TEMPLATE_SOURCES),
            unit: "",
            provenance: P::AdoptedConfig,
            changes_the_case: true,
        },
        Knob {
            spec: spec("kl_weld_motif"),
            group: G::KlRegisterPose,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            changes_the_case: true,
        },
        Knob {
            spec: spec("kl_flank_motif"),
            group: G::KlRegisterPose,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        // ── stacking and A-form ─────────────────────────────────────────────
        Knob {
            spec: spec("k_stack_scale"),
            group: G::StackingAForm,
            kind: Kind::Num { min: 0.0, max: 10.0, speed: 0.005 },
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        Knob {
            spec: spec("axis_bend"),
            group: G::StackingAForm,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("twist_scale"),
            group: G::StackingAForm,
            kind: Kind::Num { min: 0.0, max: 100.0, speed: 0.02 },
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("twist_axis"),
            group: G::StackingAForm,
            kind: Kind::Choice(TWIST_AXES),
            unit: "",
            provenance: P::AdoptedConfig,
            changes_the_case: false,
        },
        // The duplex calibration (refactor step R14), measured against Lipfert et al. 2014.
        Knob {
            spec: spec("twist_complement_k"),
            group: G::StackingAForm,
            kind: Kind::Num { min: 0.0, max: 5000.0, speed: 5.0 },
            unit: "pN*nm/rad^2",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("helix_rise_k"),
            group: G::StackingAForm,
            kind: Kind::Num { min: 0.0, max: 5000.0, speed: 5.0 },
            unit: "pN/nm",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("helix_rise_twist_k"),
            group: G::StackingAForm,
            kind: Kind::Num { min: -500.0, max: 500.0, speed: 1.0 },
            unit: "pN/rad",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("axis_bend_lp_scale"),
            group: G::StackingAForm,
            kind: Kind::Num { min: 0.01, max: 10.0, speed: 0.01 },
            unit: "x",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("steric_relief"),
            group: G::StackingAForm,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        // ── crossovers ──────────────────────────────────────────────────────
        Knob {
            spec: spec("crossover_natural"),
            group: G::Crossovers,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        Knob {
            spec: spec("clasp_scale"),
            group: G::Crossovers,
            kind: Kind::Num { min: 0.01, max: 1.0, speed: 0.01 },
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("stall_kicks"),
            group: G::Solver,
            kind: Kind::Int { min: 0, max: 20 },
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        Knob {
            spec: spec("curl_polish"),
            group: G::Solver,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        Knob {
            spec: spec("crossover_rest_source"),
            group: G::Crossovers,
            kind: Kind::Choice(CROSSOVER_REST_SOURCES),
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("crossover_unit"),
            group: G::Crossovers,
            kind: Kind::Choice(CROSSOVER_UNITS),
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        // ── bending, curl, propeller ────────────────────────────────────────
        Knob {
            spec: spec("k_diagonal_bend"),
            group: G::BendingCurl,
            kind: Kind::OptNum {
                min: 0.0,
                max: 1.0e5,
                speed: 5.0,
                default_value: rnatwine_core::model::build::K_DIAGONAL_BEND_SOFT,
                default_name: "model::build::K_DIAGONAL_BEND_SOFT",
            },
            unit: "pN/nm",
            provenance: P::Measured,
            changes_the_case: false,
        },
        Knob {
            spec: spec("curl_scale"),
            group: G::BendingCurl,
            kind: Kind::Num { min: 0.0, max: 20.0, speed: 0.01 },
            unit: "",
            provenance: P::AdoptedConfig,
            changes_the_case: false,
        },
        Knob {
            spec: spec("propeller_scale"),
            group: G::BendingCurl,
            kind: Kind::Num { min: 0.0, max: 20.0, speed: 0.01 },
            unit: "",
            provenance: P::AdoptedConfig,
            changes_the_case: false,
        },
        Knob {
            spec: spec("xo_stage"),
            group: G::Crossovers,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        // ── junctions ───────────────────────────────────────────────────────
        Knob {
            spec: spec("crossover_uncapped"),
            group: G::Junctions,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        // ── solver ──────────────────────────────────────────────────────────
        Knob {
            spec: spec("plain_maxiter"),
            group: G::Solver,
            kind: Kind::Int { min: 1, max: 5_000_000 },
            unit: "iterations",
            provenance: P::CodeDefault,
            changes_the_case: false,
        },
        // Clamped at 1, not 0: a zero stage budget is refused at config load, so a spinner
        // offering 0 would offer a config that cannot load.
        Knob {
            spec: spec("dom_bend"),
            group: G::Solver,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: false,
        },
        // Clamped at 1 for the same reason as the other two budgets: a zero stage budget
        // is refused at config load, so a spinner must not offer it.
        // The placement runs inside the build, so changing either of these rebuilds the case.
        Knob {
            spec: spec("assembly_join_duplex"),
            group: G::Experimental,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_facing_offset_nm"),
            group: G::Assembly,
            kind: Kind::OptNum {
                min: 0.5,
                max: 20.0,
                speed: 0.1,
                default_value: rnatwine_core::model::assembly::FACING_OFFSET_UNSEARCHED_NM,
                default_name: "model::assembly::FACING_OFFSET_UNSEARCHED_NM",
            },
            unit: "nm",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_symmetric"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            // The build moves the start and the phase gate onto the ring and closes the ring's
            // restraints, so the case is rebuilt.
            changes_the_case: true,
        },
        Knob {
            spec: spec("kl_close_order"),
            group: G::KlRegisterPose,
            kind: Kind::Choice(KL_CLOSE_ORDERS),
            unit: "",
            provenance: P::CodeDefault,
            // The schedule only: the case each solve builds is the run's.
            changes_the_case: false,
        },
        Knob {
            spec: spec("assembly_junction_states"),
            group: G::Assembly,
            kind: Kind::Choice(JUNCTION_STATES),
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_expand"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_belt"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_belt_chord"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_bent_start"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            changes_the_case: true,
        },
        Knob {
            spec: spec("assembly_strain_report"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            // A solve beside the assembly's, for the report only: the case is unchanged.
            changes_the_case: false,
        },
        Knob {
            spec: spec("assembly_strain_unbraced"),
            group: G::Assembly,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            // The strain's reference solves only: the assembly's case is unchanged.
            changes_the_case: false,
        },
        Knob {
            spec: spec("kl_break_test"),
            group: G::KlRegisterPose,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            // A test after the relax, on the case as built: nothing is rebuilt.
            changes_the_case: false,
        },
    ]
}

/// `Flags` fields that are deliberately not knobs, with the reason. Paired with
/// [`knobs`] this accounts for every field, which is what the accounting test
/// checks.
pub const NOT_KNOBS: [(&str, &str); 5] = [
    (
        "kl_close_keys",
        "a per-loop order naming loop keys, which a single text field would let the user \
         misspell; set in a config's [flags] block or with --set",
    ),
    (
        "clasp_isomer_other",
        "a per-loop choice naming loop keys, which a single text field would let the user \
         misspell; set in a config's [flags] block until the loop table offers it per loop",
    ),
    (
        "kl_family",
        "per-loop declarations naming loop and site keys, which a single text field would let \
         the user misspell; set in a config's [flags] block or with --set",
    ),
    (
        "xo_final",
        "set by xo_stage on the relax it runs after the relax; on a Relax from the drawing a \
         checkbox would run the final stage without the fold it follows",
    ),
    (
        "quick_start",
        "read only by a relax from a supplied start shape, which only Adjust makes; the \
         Adjust tab's own checkbox sets it for that relax, and a Parameters checkbox would \
         do nothing for a Relax from the drawing",
    ),
];

/// Read a flag's value off a flag set.
///
/// `None` for a name that is not a [`Flags`] field.
#[must_use]
pub fn get(f: &Flags, name: &str) -> Option<Value> {
    Some((config::flag_spec(name)?.get)(f))
}

/// Write a flag's value, through the very setter the config reader uses — so
/// a value the reader would refuse is refused here too, at the edit.
///
/// # Errors
/// An unknown name, a value of the wrong variant, or a value the flag refuses.
pub fn set(f: &mut Flags, name: &str, v: Value) -> std::result::Result<(), String> {
    let s = config::flag_spec(name).ok_or_else(|| format!("{name:?} is not a field of Flags"))?;
    (s.set)(f, v).map_err(|e| e.to_string())
}

/// The template family in force.
#[must_use]
pub fn template_source(f: &Flags) -> &'static str {
    f.kl_template_source.as_str()
}

/// Set the template family from a combo selection.
///
/// Ignores an unrecognised name; returns whether it changed. The combo needs
/// this rather than a `&mut` binding, since a binding could hold a name the
/// reader refuses between frames.
pub fn set_template_source(f: &mut Flags, name: &str) -> bool {
    let before = f.kl_template_source;
    set(f, "kl_template_source", Value::Text(name.to_string())).is_ok()
        && f.kl_template_source != before
}

/// Every non-finite scalar in a flag set, named.
///
/// Checked before serialisation, since TOML can carry `nan`/`inf` unchecked.
#[must_use]
pub fn non_finite(f: &Flags) -> Vec<String> {
    let mut bad = Vec::new();
    for k in knobs() {
        match get(f, k.name()) {
            Some(Value::Float(x)) if !x.is_finite() => bad.push(format!("{} = {x}", k.name())),
            Some(Value::OptFloat(Some(x))) if !x.is_finite() => {
                bad.push(format!("{} = {x}", k.name()));
            }
            _ => {}
        }
    }
    bad
}

/// Round-trips a flag set through the validated config reader.
///
/// Errors: reader rejection, non-finite value, or round-trip mismatch.
pub fn validate(f: &Flags) -> std::result::Result<(), String> {
    let bad = non_finite(f);
    if !bad.is_empty() {
        return Err(format!(
            "not a finite number: {}. TOML can carry nan and inf and the reader type-checks \
             rather than range-checks, so this would round-trip cleanly and poison the solve \
             silently.",
            bad.join(", ")
        ));
    }
    let table = f.to_toml_table();
    let back = Flags::from_toml(&table).map_err(|e| e.to_string())?;
    if &back != f {
        return Err(format!(
            "a field did not survive the config round trip — to_toml_table and from_toml have \
             drifted apart. Before: {f:?}. After: {back:?}"
        ));
    }
    Ok(())
}

/// One knob the user has moved away from the adopted path.
#[derive(Debug, Clone, PartialEq)]
pub struct Diff {
    /// The flag name.
    pub name: &'static str,
    /// Which panel group it is in.
    pub group: Group,
    /// `Flags::adopted()`'s value.
    pub adopted: Value,
    /// The live value.
    pub current: Value,
    /// True when this change rebuilds the case, so the comparison is across two
    /// topologies.
    pub changes_the_case: bool,
    /// Whether moving this departs from a measured or fitted value.
    pub departs_from_a_fit: bool,
}

impl Diff {
    /// `name: adopted -> current`.
    #[must_use]
    pub fn line(&self) -> String {
        format!("{}: {} -> {}", self.name, self.adopted, self.current)
    }
}

/// Every knob whose live value differs from [`Flags::adopted`], in panel order.
#[must_use]
pub fn diff_from_adopted(f: &Flags) -> Vec<Diff> {
    let a = Flags::adopted();
    knobs()
        .into_iter()
        .filter_map(|k| {
            let (adopted, current) = (get(&a, k.name())?, get(f, k.name())?);
            if adopted == current {
                return None;
            }
            Some(Diff {
                name: k.name(),
                group: k.group,
                adopted,
                current,
                changes_the_case: k.changes_the_case,
                departs_from_a_fit: k.departs_from_a_fit(),
            })
        })
        .collect()
}

/// A short label naming this parameter set, for an A/B row or run entry.
///
/// `"adopted"` when unchanged, otherwise the deviations.
#[must_use]
pub fn arm_label(f: &Flags) -> String {
    let d = diff_from_adopted(f);
    if d.is_empty() {
        return "adopted".to_string();
    }
    if d.len() > 3 {
        return format!(
            "{} +{} more",
            d.iter().take(3).map(Diff::line).collect::<Vec<_>>().join(", "),
            d.len() - 3
        );
    }
    d.iter().map(Diff::line).collect::<Vec<_>>().join(", ")
}

/// True when the flags are the adopted path exactly.
#[must_use]
pub fn is_adopted(f: &Flags) -> bool {
    f == &Flags::adopted()
}

/// The provenance block an exported artefact carries.
///
/// Required on any PDB or relaxed `.dat` written from edited parameters.
#[must_use]
pub fn provenance_lines(f: &Flags) -> Vec<String> {
    let d = diff_from_adopted(f);
    if d.is_empty() {
        return vec![
            "RNAtwine ADOPTED-PATH run: parameters are configs/adopted.toml's [flags] block \
             exactly, with no deviations."
                .to_string(),
        ];
    }
    let mut out = vec![format!(
        "RNAtwine NON-ADOPTED run: {} parameter(s) differ from the adopted path \
         (configs/adopted.toml). This structure is NOT an adopted-path result.",
        d.len()
    )];
    for x in &d {
        let mut line = format!("  {}", x.line());
        if x.changes_the_case {
            line.push_str("   [rebuilds the case, not only the solve]");
        }
        if x.departs_from_a_fit {
            line.push_str("   [departs from a measured/fitted value]");
        }
        out.push(line);
    }
    out
}

/// Renders a flag set as a standalone `[flags]`-only config file.
///
/// Omits `[run]`/`[constants]`, which carry paths or compiled values a differing entry would fail to reader-validate.
#[must_use]
pub fn to_config_toml(f: &Flags) -> String {
    to_config_toml_with(f, None)
}

/// [`to_config_toml`] with an `[assembly]` block beside the flags.
///
/// `None` writes byte-identically to [`to_config_toml`], so a design with no assembly
/// saves exactly the file it always did. With a spec the result is the same schema the
/// CLI's `--config` reads, so a multimer set up in the app runs unchanged headless.
#[must_use]
pub fn to_config_toml_with(
    f: &Flags,
    assembly: Option<&rnatwine_core::model::AssemblySpec>,
) -> String {
    let mut doc = toml::Table::new();
    doc.insert("flags".to_string(), toml::Value::Table(f.to_toml_table()));
    if let Some(a) = assembly {
        doc.insert("assembly".to_string(), toml::Value::Table(a.to_toml_table()));
    }
    let body = toml::to_string_pretty(&doc).unwrap_or_else(|e| format!("# render failed: {e}\n"));
    let mut header = String::new();
    for l in provenance_lines(f) {
        header.push_str(&format!("# {l}\n"));
    }
    header.push_str(
        "#\n# Written by RNAtwine. Same schema as configs/adopted.toml, so this file loads \
         with\n#   rnatwine relax <design> --config <this file>\n# and in the app's Parameters \
         tab. Every field is emitted, including ones equal to\n# the default, so a moved \
         default cannot silently change what this file means.\n\n",
    );
    header + &body
}

#[cfg(test)]
#[path = "tests/knobs.rs"]
mod tests;
