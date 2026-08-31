//! The **editable** parameter specification, as data rather than as widget code.
//!
//! [`crate::params`] describes the compile-time constants, which are not
//! controls. This module describes the knobs that *are*: every in-scope field of
//! [`rnatwine_core::config::Flags`] except the two reference paths, with the
//! widget kind it needs, the clamp range, the term it feeds, and where its
//! standing value came from.
//!
//! Keeping it headless is the same decision Phase 4b took for `params`, for the
//! same reason: the claims — *this knob feeds that term*, *this value is fitted
//! against an untraced target*, *this one changes the case and not just the
//! solve* — are the part that can be wrong, and here they are unit-tested rather
//! than typed into a `ui.label` where nothing checks them.
//!
//! # One source of truth for validity
//!
//! The GUI must not be able to construct a config the TOML reader would reject.
//! It is not enough for the widgets to clamp: a clamp is a *second* statement of
//! what is legal, and a second statement is a second thing to keep in agreement.
//! So [`validate`] round-trips the live flags through
//! [`Flags::to_toml_table`] -> [`Flags::from_toml`] — **the real reader**, the
//! one a config file and a run file go through — and returns the reader's own
//! error text. The clamps exist only so a drag cannot reach an absurd value in
//! one gesture; the round trip is what decides.
//!
//! # What is deliberately not a knob
//!
//! * **Every out-of-scope flag** (`config::OUT_OF_SCOPE_FLAGS`, 48 of them).
//!   Absent, not greyed out: the term does not exist in this port, and a config
//!   naming one is an error rather than a no-op.
//! * **`ExportOptions::kl_relax_ends`** — RETRACTED upstream and measured worse
//!   on both implementations (6HBC_prog: in-tolerance 0.9638 -> 0.9416, defects
//!   26 -> 42).
//! * **`ExportOptions::stack_axis_flip`** — a test hook for the
//!   coordinate-attribution test, not a modelling option.
//! * **`multistart` / `trials`** — removed upstream; the approved route is one
//!   deterministic relax from the built geometry.
//! * **`reference_dat` / `reference_txt`.** These ARE in-scope `Flags` fields and
//!   they do change the physics, but they are paths, and the Design tab already
//!   owns them with a file picker that checks the sibling `.txt` exists and says
//!   which design is supplying the template. A second, free-text way to set them
//!   here would be a second way to get them wrong.
//!
//! # `k_rep` is a knob here, and Phase 4b said it was not
//!
//! Phase 4b's position was that `k_rep` is not a control, enforced by a test that
//! it is absent from `params::tuned_flags()`. That position was about the
//! **label**, not the field: a slider called "repulsion strength" would promise
//! something it does not do, because the point term `k_rep` also feeds is not
//! attached to `case.model` and the only route by which it reaches the solved
//! energy is [`rnatwine_core::solve::capsule::CapsuleContact`]'s cylinder
//! stiffness. Under that name it is a real and useful knob. So it is exposed
//! here as *capsule cylinder stiffness*, `params::tuned_flags()` is unchanged and
//! its test still passes, and
//! `no_knob_calls_k_rep_a_repulsion_strength` pins the label.

use rnatwine_core::config::Flags;

pub use crate::params::Provenance;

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
    /// Volumetric exclusion. `CapsuleContact` is the only steric term in the
    /// adopted solved energy.
    Sterics,
    /// Bending stiffness, curl and propeller.
    BendingCurl,
    /// Junction-local corrections: bulge rungs and seam braces.
    Junctions,
    /// Not physics — the L-BFGS-B driver.
    Solver,
}

impl Group {
    /// Every group, in panel order.
    pub const ALL: [Self; 8] = [
        Self::KlRegisterPose,
        Self::KlGeometry,
        Self::StackingAForm,
        Self::Crossovers,
        Self::Sterics,
        Self::BendingCurl,
        Self::Junctions,
        Self::Solver,
    ];

    /// Panel heading.
    #[must_use]
    pub fn title(self) -> &'static str {
        match self {
            Self::KlRegisterPose => "Kissing loops — register and pose",
            Self::KlGeometry => "Kissing loops — cages, braces and coaxial alignment",
            Self::StackingAForm => "Stacking and A-form twist",
            Self::Crossovers => "Crossovers",
            Self::Sterics => "Sterics (capsules)",
            Self::BendingCurl => "Bending, curl and propeller",
            Self::Junctions => "Junctions — bulges and seams",
            Self::Solver => "Solver (not physics)",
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
            Self::Sterics => {
                "CapsuleContact is the only steric term in the adopted solved energy. Turning \
                 capsules off removes exclusion entirely."
            }
            Self::BendingCurl => {
                "Curl must outprice propeller, not silence it. Note the curl term's gradient \
                 is not conservative — see the curl_scale row."
            }
            Self::Junctions => {
                "Local corrections at bulges and seams: A:A rungs, and the two rest-length \
                 retargets that read the edge list after them."
            }
            Self::Solver => {
                "Changing this cannot change the minimum, only whether the run reaches it. A \
                 capped run is NOT converged."
            }
        }
    }
}

/// The widget a knob needs, with its clamp range.
///
/// Ranges are ergonomics, not validity — see the module docs. They are chosen so
/// one drag cannot reach a value that is absurd for the quantity (a negative
/// stiffness, a capsule bigger than the design), not so that everything inside
/// them is sensible.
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
    /// `String` field.
    Choice(&'static [&'static str]),
    /// A combo over a field that is a Rust ENUM rather than a `String`.
    ///
    /// Separate from [`Self::Choice`] because the accessor differs and the type
    /// check has to stay mechanical: a `String` field binds through
    /// [`text_mut`], while an enum field cannot — binding a combo to
    /// `&mut String` would need a parse every frame and could hold an invalid
    /// value between frames. These write through [`set_template_source`], and
    /// the invalid state is unrepresentable rather than merely rejected.
    EnumChoice(&'static [&'static str]),
}

/// One editable parameter.
#[derive(Debug, Clone)]
pub struct Knob {
    /// The `Flags` field name, which is also the TOML key and the Python flag
    /// name. One name, three places — that is what makes a config portable.
    pub name: &'static str,
    /// The label the panel shows. Usually the name; different where the name
    /// would mislead (`k_rep`).
    pub label: &'static str,
    /// Where it belongs in the panel.
    pub group: Group,
    /// Widget and range.
    pub kind: Kind,
    /// Unit, or `""`.
    pub unit: &'static str,
    /// Where the standing value came from.
    pub provenance: Provenance,
    /// The term this knob feeds, named as it appears in the source. This is the
    /// tooltip's first line, and the claim most worth checking.
    pub term: &'static str,
    /// The rest of the tooltip: the hazard, the measurement, or the caveat.
    pub note: &'static str,
    /// True when changing this rebuilds the **case**, not just the solve — so an
    /// A/B across it is comparing two topologies, not one topology under two
    /// parameter sets.
    pub changes_the_case: bool,
}

impl Knob {
    /// Whether editing this means departing from a value someone measured or
    /// fitted, as opposed to a code default nobody has tuned.
    ///
    /// The panel marks these: a user turning a measured constant should be able
    /// to see that is what they are doing.
    #[must_use]
    pub fn departs_from_a_fit(&self) -> bool {
        matches!(
            self.provenance,
            Provenance::Measured | Provenance::FittedUntracedTarget | Provenance::ReproducedDefect
        )
    }
}

/// A knob's current value, type-tagged so the diff can print it.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// A boolean flag.
    Bool(bool),
    /// A scalar.
    Num(f64),
    /// A scalar that may defer to a compiled default.
    OptNum(Option<f64>),
    /// A count.
    Int(usize),
    /// A mode string.
    Text(String),
}

impl std::fmt::Display for Value {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Bool(b) => write!(f, "{b}"),
            Self::Num(x) => write!(f, "{x:.6}"),
            Self::OptNum(None) => write!(f, "default"),
            Self::OptNum(Some(x)) => write!(f, "{x:.6}"),
            Self::Int(i) => write!(f, "{i}"),
            Self::Text(s) => write!(f, "{s}"),
        }
    }
}

/// The only value `contact_mode` accepts. A one-entry combo rather than a text
/// box, so the reader's rejection is unreachable from the UI.
pub const CONTACT_MODES: [&str; 1] = ["quadratic"];

/// The four KL template families, in the order the panel offers them.
///
/// `coarse` first because it is the default and the approved setting. Written as
/// a combo rather than a text box so the reader's rejection is unreachable from
/// the UI, and the two `deposited*` entries carry the "no reference needed"
/// property the Design tab reads.
pub const TEMPLATE_SOURCES: &[&str] = &["coarse", "deposited", "deposited+intra", "coarse+intra"];

/// Every editable knob, in panel order.
///
/// This is **39 of `Flags`'s 41 fields** — all of them but `reference_dat` and
/// `reference_txt`, which the Design tab owns. `every_in_scope_flag_is_either_a_knob_or_named_as_not_one`
/// asserts the accounting, so a field added to `Flags` cannot quietly go
/// unexposed.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn knobs() -> Vec<Knob> {
    use Group as G;
    use Provenance as P;
    vec![
        // ── kissing loops: register and pose ────────────────────────────────
        Knob {
            name: "kl_register",
            label: "kl_register",
            group: G::KlRegisterPose,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            term: "attaches KLRegisterTerm AND KLPoseTerm (one flag, two terms)",
            note: "Off removes the only restraint that closes an open loop to the reference \
                   register. On a design with no formed loop of its own the term is EMPTY \
                   unless a reference design supplies the template — set that in the Design \
                   tab, not here.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_register_scale",
            label: "kl_register_scale",
            group: G::KlRegisterPose,
            kind: Kind::Num {
                min: 0.0,
                max: 200.0,
                speed: 0.1,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "KLRegisterTerm scale",
            note: "Lowering this weakens the register restraint, so the twist error the \
                   formed test measures should rise. The test is a 5-degree threshold on \
                   twist register, not on gap.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_pose_scale",
            label: "kl_pose_scale",
            group: G::KlRegisterPose,
            kind: Kind::Num {
                min: 0.0,
                max: 200.0,
                speed: 0.05,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "KLPoseTerm scale",
            note: "The pose term anchors on half A and restrains half B to the template. It \
                   is the relative-placement half of the same restraint kl_register_scale \
                   drives.",
            changes_the_case: false,
        },
        // ── kissing loops: cages, braces, coaxial ───────────────────────────
        Knob {
            name: "min_bp",
            label: "min_bp",
            group: G::KlGeometry,
            kind: Kind::Int { min: 2, max: 30 },
            unit: "bp",
            provenance: P::ReproducedDefect,
            term: "rigid-body decomposition floor; also CapsuleContact's floor AND \
                   CaseOptions::min_kl_bp",
            note: "THE MOST DANGEROUS KNOB HERE. Raising it above a loop's own bp count \
                   SILENTLY REMOVES that loop's closing restraint — build_case gates on \
                   `loop.pairs.len() < min_bp` and files the loop under unrestrained_loops \
                   — while analysis::report::check goes on grading it, because check \
                   iterates case.kissing_loops unfiltered and never calls \
                   restrained_open_loops(). MEASURED on 5HTA (4 loops, all 6 bp): at \
                   min_bp 7 all four restraints vanish, the stretch term drops from \
                   31628.69 to 283.22 at the built geometry, the solved energy falls 94% \
                   from 3289.99 to 193.21 — and the report still shows 4 loops with \
                   unchanged gaps. A LOW ENERGY HERE MEANS THE RESTRAINTS ARE GONE, NOT \
                   THAT THE STRUCTURE IMPROVED. Faithful to Python, whose check has the \
                   same gap. Also rebuilds the case, so an A/B across it compares two \
                   topologies. See examples/minbp_unrestrained.",
            changes_the_case: true,
        },
        Knob {
            name: "kl_fixture",
            label: "kl_fixture",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            term: "klmod::add_kl_fixture — the KL fixture cage (stretch edges)",
            note: "The cage that holds each loop's two halves in a fixed relative geometry.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_fixture_k",
            label: "kl_fixture_k",
            group: G::KlGeometry,
            kind: Kind::OptNum {
                min: 0.0,
                max: 1.0e7,
                speed: 500.0,
                default_value: rnatwine_core::model::kissing_loop::KL_FIXTURE_K,
                default_name: "model::kissing_loop::KL_FIXTURE_K",
            },
            unit: "pN/nm",
            provenance: P::CodeDefault,
            term: "fixture-cage stiffness",
            note: "Unset uses the compiled KL_FIXTURE_K. Overriding it is a departure from \
                   the value every parity number in PORT_LOG was measured at.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_half_rigid",
            label: "kl_half_rigid",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "klmod::add_kl_half_rigid — intra-half rigid cages",
            note: "Cages each KL half so it moves as a body. Unlike most terms this one is \
                   NOT state-guarded in Python — the flag alone gates it.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_half_all",
            label: "kl_half_all",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "add_kl_half_rigid — cage every half, not only the open ones",
            note: "Off cages only halves belonging to loops the solver has to close.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_half_k",
            label: "kl_half_k",
            group: G::KlGeometry,
            kind: Kind::Num {
                min: 0.0,
                max: 1.0e7,
                speed: 500.0,
            },
            unit: "pN/nm",
            provenance: P::CodeDefault,
            term: "half-cage stiffness",
            note: "",
            changes_the_case: false,
        },
        Knob {
            name: "kl_release_flank",
            label: "kl_release_flank",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            term: "add_kl_fixture and add_kl_half_rigid — flank release",
            note: "ON in the adopted config, and one of only two flags the config changes \
                   from the code default. Leaves each KL unit's genuinely unpaired flank \
                   member out of the cages; the rungs stay pinned. This is a solver term and \
                   is unrelated to the RETRACTED export option kl_relax_ends, which is not \
                   exposed anywhere.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_stem_braces",
            label: "kl_stem_braces",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "klmod::add_kl_stem_braces",
            note: "Braces on the stems flanking a formed loop.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_stem_k",
            label: "kl_stem_k",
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
            term: "stem-brace stiffness",
            note: "Unset uses the compiled KL_STEM_K (5.0e4). configs/coax_off.toml pins \
                   3.0e3 — 17x softer — because that is what the approved runs used; it \
                   spells it as a [constants] override, which this port reads onto this \
                   flag. Measured on 3HT: the 32 braces sum to 74533663 at 3.0e3 against \
                   76037663 at 5.0e4, so the value does reach the construction.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_formed_rest",
            label: "kl_formed_rest",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::Measured,
            term: "solve::klformed::apply_formed_rest — retargets loop-to-stem weld RESTS",
            note: "Rests the welds on a FORMED pose instead of the layout's compressed \
                   one. REST LENGTHS ONLY: no coordinate moves. Python measures body-loop \
                   twist error 15.6 -> 0.8 deg. ON in coax_off.toml and dovetail.toml, and \
                   the approved 5/5 6HBC_prog fold used it; OFF on the adopted path. \
                   Raises built energy substantially (6HBC_prog 2382062 -> 2465918), which \
                   is expected — the rests now ask for a geometry the layout does not have.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_diag_scale",
            label: "kl_diag_scale",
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
            term: "model::kl_diag::boost_kl_diagonals — multiplies the KL DIAGONAL stiffnesses",
            note: "The x4 boost the approved 6HBC_prog fold (5/5) was produced with. \
                   Applied at the END of the assembly: the two match-by-value rescales key \
                   on stiffness values and K_KL_PHYSICAL collides with one of them, so \
                   boosting during construction delivers edges an order of magnitude too \
                   soft. Delivered stiffness is read back, not assumed — 6HBC_prog reports \
                   120000.0 on 50 edges, which is the approved record's diag_k.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_template_source",
            label: "kl_template_source",
            group: G::KlRegisterPose,
            kind: Kind::EnumChoice(TEMPLATE_SOURCES),
            unit: "",
            provenance: P::AdoptedConfig,
            term: "model::build::build_case — which KL template family is built",
            note: "coarse (the DEFAULT and the approved setting) lifts the template off a \
                   formed loop in this design or a sibling reference. deposited and \
                   deposited+intra build it from three baked constants, index-free, so \
                   they need NO reference design — that is how a design with no closed \
                   loop folds on its own. coarse+intra still needs a formed loop. The \
                   choice CHANGES THE ANSWER: on 6HBC_prog at adopted settings Python \
                   measures twist 80.2/17.3x4 under coarse against 7.0/14.1x4 under \
                   deposited, both 0/5. series_revised.py moved its default back to \
                   coarse because deposited could not reproduce the approved structures.",
            changes_the_case: true,
        },
        Knob {
            name: "brace_long_scale",
            label: "brace_long_scale",
            group: G::KlGeometry,
            kind: Kind::Num {
                min: 0.0,
                max: 20.0,
                speed: 0.02,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "add_kl_stem_braces — the long-brace scale",
            note: "Scales the longer of the two brace families relative to the short one.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_coaxial",
            label: "kl_coaxial",
            group: G::KlGeometry,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "solve::coaxstack — KL coaxial-alignment restraint",
            note: "The rest angle is MEASURED from the design's own already-formed loops, so \
                   it adds about zero energy where the input is already right, and it is \
                   skipped entirely on a design with no formed loop to calibrate from.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_coaxial_scale",
            label: "kl_coaxial_scale",
            group: G::KlGeometry,
            kind: Kind::Num {
                min: 0.0,
                max: 200.0,
                speed: 0.1,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "coaxial restraint scale",
            note: "",
            changes_the_case: false,
        },
        Knob {
            name: "kl_coaxial_n_stem",
            label: "kl_coaxial_n_stem",
            group: G::KlGeometry,
            kind: Kind::Int { min: 0, max: 40 },
            unit: "bp",
            provenance: P::CodeDefault,
            term: "coaxial restraint — stems included either side of a loop",
            note: "How far along the flanking stems the alignment restraint reaches.",
            changes_the_case: false,
        },
        // ── stacking and A-form ─────────────────────────────────────────────
        Knob {
            name: "k_stack_scale",
            label: "k_stack_scale",
            group: G::StackingAForm,
            kind: Kind::Num {
                min: 0.0,
                max: 10.0,
                speed: 0.005,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "rescales stretch edges already built at units::K_STACK",
            note: "The plain route's value is 1/30 = 0.033333 (pipeline::K_STACK_SCALE_DEFAULT). \
                   The staged route's 1.0 is not reachable here — multistart is removed \
                   upstream. Applied by RESCALING matched edges, never by rebuilding, and the \
                   selector matches on the unscaled K_STACK to 5%: a value that leaves an \
                   edge within 5% of K_STACK will be applied twice on a second pass.",
            changes_the_case: false,
        },
        Knob {
            name: "twist_term",
            label: "twist_term",
            group: G::StackingAForm,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "solve::twist — the per-step base-pair azimuth penalty",
            note: "Load-bearing. An isolated n-bp stack truss has n-2 internal zero-energy \
                   modes and over/under-twist is one of them, so without this term torsion \
                   is a free sink and the duplex re-winds at about zero cost. Steps touching \
                   an UNFORMED loop are excluded — welding those at built geometry is the \
                   defect that kept a hinged clasp from closing.",
            changes_the_case: false,
        },
        Knob {
            name: "twist_scale",
            label: "twist_scale",
            group: G::StackingAForm,
            kind: Kind::Num {
                min: 0.0,
                max: 100.0,
                speed: 0.02,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "TwistTerm scale",
            note: "",
            changes_the_case: false,
        },
        Knob {
            name: "twist_under_penalty",
            label: "twist_under_penalty",
            group: G::StackingAForm,
            kind: Kind::Num {
                min: 0.0,
                max: 100.0,
                speed: 0.02,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "TwistTerm — the undertwist multiplier",
            note: "Prices undertwist differently from overtwist. Relevant to the KL twist \
                   register: the coarse KL template is UNDERwound at 19.1 deg/bp against \
                   28-30 in the deposits, which is why 5HTA and 6HBC_prog read 0 formed with \
                   every gap closed.",
            changes_the_case: false,
        },
        // ── crossovers ──────────────────────────────────────────────────────
        Knob {
            name: "crossover_natural",
            label: "crossover_natural",
            group: G::Crossovers,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "solve::crossover — the natural-angle restraint",
            note: "NOT zero at the built geometry, by design: it injects the stored tension \
                   of the forced-parallel lattice. Any check expecting the energy to start \
                   near zero fires falsely here.",
            changes_the_case: false,
        },
        Knob {
            name: "crossover_band",
            label: "crossover_band",
            group: G::Crossovers,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "crossover restraint — zero-energy band instead of a single-valued harmonic",
            note: "On, the restraint costs nothing between NATURAL_BEND_LO_DEG and \
                   NATURAL_BEND_HI_DEG. Off, it pulls to one angle.",
            changes_the_case: false,
        },
        Knob {
            name: "crossover_scale",
            label: "crossover_scale",
            group: G::Crossovers,
            kind: Kind::Num {
                min: 0.0,
                max: 200.0,
                speed: 0.1,
            },
            unit: "",
            provenance: P::CodeDefault,
            term: "CrossoverTerm scale",
            note: "On Nanopore_8H_bKL this term is EMPTY whatever the scale: \
                   CROSSOVER_THRESHOLD_OXU = 1.2 classifies none of its 56 genuine \
                   crossovers, which sit at 1.1872 oU. A reproduced upstream defect.",
            changes_the_case: false,
        },
        Knob {
            name: "crossover_rest",
            label: "crossover_rest",
            group: G::Crossovers,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "bld::correct_crossover_rest — stretch rest lengths, not a new term",
            note: "Retargets over-long crossover backbone steps. Reads the edge list, so it \
                   runs after the bulge rungs are added.",
            changes_the_case: false,
        },
        // ── sterics ─────────────────────────────────────────────────────────
        Knob {
            name: "capsules",
            label: "capsules",
            group: G::Sterics,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "solve::capsule::CapsuleContact — volumetric helix exclusion",
            note: "THE ONLY STERIC TERM IN THE ADOPTED SOLVED ENERGY. Turning it off removes \
                   exclusion entirely and the clash counts should rise. Uses pseudo-segments \
                   so a travelling clasp, whose nucleotides are unpaired in the input, still \
                   has an exclusion volume.",
            changes_the_case: false,
        },
        Knob {
            name: "capsule_radius_nm",
            label: "capsule_radius_nm",
            group: G::Sterics,
            kind: Kind::OptNum {
                min: 0.05,
                max: 10.0,
                speed: 0.01,
                default_value: rnatwine_core::solve::capsule::HELIX_RADIUS_NM,
                default_name: "solve::capsule::HELIX_RADIUS_NM",
            },
            unit: "nm",
            provenance: P::Definitional,
            term: "CapsuleContact — cylinder radius",
            note: "Unset uses HELIX_RADIUS_NM = 1.00 nm, the duplex radius.",
            changes_the_case: false,
        },
        Knob {
            name: "k_rep",
            // NOT \"repulsion strength\". See the module docs.
            label: "k_rep  (capsule cylinder stiffness)",
            group: G::Sterics,
            kind: Kind::Num {
                min: 0.0,
                max: 1.0e6,
                speed: 50.0,
            },
            unit: "pN/nm",
            provenance: P::CodeDefault,
            term: "CapsuleContact cylinder stiffness — and nothing else on the solved model",
            note: "This is NOT a general repulsion strength. It also feeds a point-repulsion \
                   term, but that term is not attached to case.model, so the capsule cylinder \
                   is the ONLY route by which this value reaches the solved energy. With \
                   capsules off it reaches nothing at all. The standing 6000.0 is fold's \
                   default winning over build_solve_model's None.",
            changes_the_case: false,
        },
        Knob {
            name: "contact_mode",
            label: "contact_mode",
            group: G::Sterics,
            kind: Kind::Choice(&CONTACT_MODES),
            unit: "",
            provenance: P::CodeDefault,
            term: "the point-repulsion term — WHICH IS NOT ON case.model",
            note: "Only \"quadratic\" is in scope and the reader refuses anything else by \
                   name. Kept as a control so the config round-trips, but changing it cannot \
                   change a result: the term it configures is not attached to the solved \
                   model (ADOPTED_TERMS sec 1.2).",
            changes_the_case: false,
        },
        // ── bending, curl, propeller ────────────────────────────────────────
        Knob {
            name: "k_diagonal_bend",
            label: "k_diagonal_bend",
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
            term: "rescales the bend-sensitive stretch diagonal",
            note: "MEASURED VALUE — the adopted config sets 459.5, softened from the \
                   unsoftened 919.0 (\"bending at 50%\"). Applied to the bend-sensitive \
                   diagonal only: twist is a zero-energy mode of this truss, so stiffening \
                   the other diagonal changes nothing. The selector matches EITHER build-time \
                   value, because a selector keyed only on 919.0 finds nothing and the \
                   override silently no-ops.",
            changes_the_case: false,
        },
        Knob {
            name: "curl_term",
            label: "curl_term",
            group: G::BendingCurl,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            term: "solve::curl::CurlTerm — crossover azimuth",
            note: "",
            changes_the_case: false,
        },
        Knob {
            name: "curl_scale",
            label: "curl_scale",
            group: G::BendingCurl,
            kind: Kind::Num {
                min: 0.0,
                max: 20.0,
                speed: 0.01,
            },
            unit: "",
            provenance: P::AdoptedConfig,
            term: "CurlTerm scale",
            note: "HAZARD, not a preference: CurlTerm's frozen-axis finite-difference \
                   gradient is NOT conservative, so a line search assuming g.d < 0 implies \
                   descent can stall. Raising this makes an abnormal termination more likely \
                   — check the termination label, not only the energy. The adopted 0.5 is the \
                   designer's compromise, and curl must outprice propeller rather than \
                   silence it.",
            changes_the_case: false,
        },
        Knob {
            name: "propeller_term",
            label: "propeller_term",
            group: G::BendingCurl,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            term: "solve::propeller::PropellerTerm — crossover propeller",
            note: "",
            changes_the_case: false,
        },
        Knob {
            name: "propeller_scale",
            label: "propeller_scale",
            group: G::BendingCurl,
            kind: Kind::Num {
                min: 0.0,
                max: 20.0,
                speed: 0.01,
            },
            unit: "",
            provenance: P::AdoptedConfig,
            term: "PropellerTerm scale",
            note: "The adopted 0.25 sits below curl_scale on purpose: curl must outprice \
                   propeller, not silence it.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_bend_balance",
            label: "kl_bend_balance",
            group: G::BendingCurl,
            kind: Kind::Bool,
            unit: "",
            provenance: P::AdoptedConfig,
            term: "solve::bendbalance::BendBalanceTerm",
            note: "Splits the bend across each rigid KL. Attached at TOP LEVEL — an early \
                   version sat inside a chain_term guard that defaults off, so the flag was \
                   accepted and the term was never built; the tell was byte-identical built \
                   energy with the flag on and off.",
            changes_the_case: false,
        },
        Knob {
            name: "kl_bend_balance_k",
            label: "kl_bend_balance_k",
            group: G::BendingCurl,
            kind: Kind::Num {
                min: 0.0,
                max: 1.0e7,
                speed: 500.0,
            },
            unit: "pN/nm",
            provenance: P::Measured,
            term: "BendBalanceTerm stiffness",
            note: "MEASURED VALUE — the adopted config sets 8.0e4, the designer's pick from \
                   a ladder as the first value giving smooth backbones.",
            changes_the_case: false,
        },
        // ── junctions ───────────────────────────────────────────────────────
        Knob {
            name: "bulge_pairs",
            label: "bulge_pairs",
            group: G::Junctions,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "klmod::add_bulge_pairs — A:A rungs at the stem/KL boundary",
            note: "Built at the UNSCALED K_STACK, which is load-bearing twice: a bulge rung \
                   is a base pair and must not be softer than one, and k_stack_scale's \
                   selector matches on that value — a rung built pre-scaled is invisible to \
                   it.",
            changes_the_case: false,
        },
        Knob {
            name: "bulge_rest",
            label: "bulge_rest",
            group: G::Junctions,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "klmod::correct_bulge_rest — stretch rest lengths, not a new term",
            note: "Retargets bulge-flanking backbone rests to the measured library lengths. \
                   Runs from the KL UNITS, not per-bulge windows: measured on the nanopore, \
                   real runs give 70 corrections and fallback windows give 91.",
            changes_the_case: false,
        },
        Knob {
            name: "seam_braces",
            label: "seam_braces",
            group: G::Junctions,
            kind: Kind::Bool,
            unit: "",
            provenance: P::CodeDefault,
            term: "stk::add_seam_braces",
            note: "Cross-braces for pairs that stack geometrically but not in register. Added \
                   BEFORE the k_stack_scale rescale, deliberately: braces added after it land \
                   at the unscaled stiffness and stay there, a 30x error on exactly the edges \
                   meant to be the compliant ones.",
            changes_the_case: false,
        },
        // ── solver ──────────────────────────────────────────────────────────
        Knob {
            name: "plain_maxiter",
            label: "plain_maxiter",
            group: G::Solver,
            kind: Kind::Int {
                min: 1,
                max: 5_000_000,
            },
            unit: "iterations",
            provenance: P::CodeDefault,
            term: "L-BFGS-B iteration cap on the plain route",
            note: "Not physics: this cannot move the minimum, only whether the run reaches \
                   it. A run that stops here is labelled iteration_cap and is NOT converged. \
                   origami_plus2 needs about 19000 and 5HTA about 23000, so a cap below that \
                   will silently return a non-minimum.",
            changes_the_case: false,
        },
    ]
}

/// `Flags` fields that are deliberately not knobs, with the reason. Paired with
/// [`knobs`] this accounts for every field, which is what the accounting test
/// checks.
pub const NOT_KNOBS: [(&str, &str); 3] = [
    (
        "coax_chain",
        "accepted from a config only as `false`, which is the only value it can take here: \
         the coaxial-chain term is not implemented, and `false` was measured byte-identical \
         to omitting the flag. A checkbox would offer a `true` the reader refuses, so the \
         field exists to let coax_off.toml and dovetail.toml load and is not editable",
    ),
    (
        "reference_dat",
        "a path, owned by the Design tab's reference chooser, which checks the sibling .txt \
         exists and names the design supplying the KL template",
    ),
    (
        "reference_txt",
        "the sibling of reference_dat; the pair is set and cleared together",
    ),
];

/// Read a knob's value off a flag set.
///
/// Returns `None` for a name that is not a knob.
#[must_use]
pub fn get(f: &Flags, name: &str) -> Option<Value> {
    Some(match name {
        "min_bp" => Value::Int(f.min_bp),
        "k_rep" => Value::Num(f.k_rep),
        "capsules" => Value::Bool(f.capsules),
        "kl_coaxial" => Value::Bool(f.kl_coaxial),
        "twist_term" => Value::Bool(f.twist_term),
        "kl_register" => Value::Bool(f.kl_register),
        "kl_half_rigid" => Value::Bool(f.kl_half_rigid),
        "curl_term" => Value::Bool(f.curl_term),
        "propeller_term" => Value::Bool(f.propeller_term),
        "k_diagonal_bend" => Value::OptNum(f.k_diagonal_bend),
        "crossover_natural" => Value::Bool(f.crossover_natural),
        "crossover_band" => Value::Bool(f.crossover_band),
        "k_stack_scale" => Value::Num(f.k_stack_scale),
        "seam_braces" => Value::Bool(f.seam_braces),
        "kl_stem_braces" => Value::Bool(f.kl_stem_braces),
        "kl_fixture" => Value::Bool(f.kl_fixture),
        "kl_release_flank" => Value::Bool(f.kl_release_flank),
        "kl_bend_balance" => Value::Bool(f.kl_bend_balance),
        "bulge_pairs" => Value::Bool(f.bulge_pairs),
        "bulge_rest" => Value::Bool(f.bulge_rest),
        "crossover_rest" => Value::Bool(f.crossover_rest),
        "kl_formed_rest" => Value::Bool(f.kl_formed_rest),
        "kl_diag_scale" => Value::OptNum(f.kl_diag_scale),
        "kl_template_source" => Value::Text(f.kl_template_source.as_str().to_string()),
        "brace_long_scale" => Value::Num(f.brace_long_scale),
        "capsule_radius_nm" => Value::OptNum(f.capsule_radius_nm),
        "contact_mode" => Value::Text(f.contact_mode.clone()),
        "crossover_scale" => Value::Num(f.crossover_scale),
        "curl_scale" => Value::Num(f.curl_scale),
        "kl_bend_balance_k" => Value::Num(f.kl_bend_balance_k),
        "kl_coaxial_n_stem" => Value::Int(f.kl_coaxial_n_stem),
        "kl_coaxial_scale" => Value::Num(f.kl_coaxial_scale),
        "kl_fixture_k" => Value::OptNum(f.kl_fixture_k),
        "kl_half_all" => Value::Bool(f.kl_half_all),
        "kl_half_k" => Value::Num(f.kl_half_k),
        "kl_register_scale" => Value::Num(f.kl_register_scale),
        "kl_pose_scale" => Value::Num(f.kl_pose_scale),
        "kl_stem_k" => Value::OptNum(f.kl_stem_k),
        "plain_maxiter" => Value::Int(f.plain_maxiter),
        "propeller_scale" => Value::Num(f.propeller_scale),
        "twist_scale" => Value::Num(f.twist_scale),
        "twist_under_penalty" => Value::Num(f.twist_under_penalty),
        _ => return None,
    })
}

/// Mutable access to a boolean knob, for the checkbox to bind to.
#[must_use]
pub fn bool_mut<'a>(f: &'a mut Flags, name: &str) -> Option<&'a mut bool> {
    Some(match name {
        "capsules" => &mut f.capsules,
        "kl_coaxial" => &mut f.kl_coaxial,
        "twist_term" => &mut f.twist_term,
        "kl_register" => &mut f.kl_register,
        "kl_half_rigid" => &mut f.kl_half_rigid,
        "curl_term" => &mut f.curl_term,
        "propeller_term" => &mut f.propeller_term,
        "crossover_natural" => &mut f.crossover_natural,
        "crossover_band" => &mut f.crossover_band,
        "seam_braces" => &mut f.seam_braces,
        "kl_stem_braces" => &mut f.kl_stem_braces,
        "kl_fixture" => &mut f.kl_fixture,
        "kl_release_flank" => &mut f.kl_release_flank,
        "kl_bend_balance" => &mut f.kl_bend_balance,
        "bulge_pairs" => &mut f.bulge_pairs,
        "bulge_rest" => &mut f.bulge_rest,
        "crossover_rest" => &mut f.crossover_rest,
        "kl_half_all" => &mut f.kl_half_all,
        "kl_formed_rest" => &mut f.kl_formed_rest,
        _ => return None,
    })
}

/// Mutable access to a scalar knob.
#[must_use]
pub fn num_mut<'a>(f: &'a mut Flags, name: &str) -> Option<&'a mut f64> {
    Some(match name {
        "k_rep" => &mut f.k_rep,
        "k_stack_scale" => &mut f.k_stack_scale,
        "brace_long_scale" => &mut f.brace_long_scale,
        "crossover_scale" => &mut f.crossover_scale,
        "curl_scale" => &mut f.curl_scale,
        "kl_bend_balance_k" => &mut f.kl_bend_balance_k,
        "kl_coaxial_scale" => &mut f.kl_coaxial_scale,
        "kl_half_k" => &mut f.kl_half_k,
        "kl_register_scale" => &mut f.kl_register_scale,
        "kl_pose_scale" => &mut f.kl_pose_scale,
        "propeller_scale" => &mut f.propeller_scale,
        "twist_scale" => &mut f.twist_scale,
        "twist_under_penalty" => &mut f.twist_under_penalty,
        _ => return None,
    })
}

/// Mutable access to an optional-scalar knob.
#[must_use]
pub fn optnum_mut<'a>(f: &'a mut Flags, name: &str) -> Option<&'a mut Option<f64>> {
    Some(match name {
        "k_diagonal_bend" => &mut f.k_diagonal_bend,
        "capsule_radius_nm" => &mut f.capsule_radius_nm,
        "kl_fixture_k" => &mut f.kl_fixture_k,
        "kl_stem_k" => &mut f.kl_stem_k,
        "kl_diag_scale" => &mut f.kl_diag_scale,
        _ => return None,
    })
}

/// Mutable access to the template-family choice.
///
/// A dedicated accessor rather than a `text_mut` entry: the field is a
/// [`TemplateChoice`], not a `String`, so binding a combo to `&mut String` would
/// need a parse on every frame and could hold an invalid value between frames.
/// The combo writes through [`set_template_source`] instead.
#[must_use]
pub fn template_source(f: &Flags) -> &'static str {
    f.kl_template_source.as_str()
}

/// Set the template family from a combo selection.
///
/// Ignores an unrecognised name rather than panicking — the combo only offers
/// [`TEMPLATE_SOURCES`], so an unknown value means the caller is out of step, and
/// leaving the previous valid choice in place is the safe outcome. Returns whether
/// it changed.
pub fn set_template_source(f: &mut Flags, name: &str) -> bool {
    match rnatwine_core::model::build::TemplateChoice::parse(name) {
        Ok(c) if c != f.kl_template_source => {
            f.kl_template_source = c;
            true
        }
        _ => false,
    }
}

/// Mutable access to a count knob.
#[must_use]
pub fn int_mut<'a>(f: &'a mut Flags, name: &str) -> Option<&'a mut usize> {
    Some(match name {
        "min_bp" => &mut f.min_bp,
        "kl_coaxial_n_stem" => &mut f.kl_coaxial_n_stem,
        "plain_maxiter" => &mut f.plain_maxiter,
        _ => return None,
    })
}

/// Mutable access to a mode knob.
#[must_use]
pub fn text_mut<'a>(f: &'a mut Flags, name: &str) -> Option<&'a mut String> {
    Some(match name {
        "contact_mode" => &mut f.contact_mode,
        _ => return None,
    })
}

/// Every non-finite scalar in a flag set, named.
///
/// This is checked BEFORE serialisation and it is not paranoia. TOML has
/// literals for `nan` and `inf`, `toml::Value::Float` will carry either, and
/// [`Flags::from_toml`] type-checks rather than range-checks — so a NaN dragged
/// into a `DragValue` would round-trip cleanly through the "real validated path"
/// and poison every energy in the run with no error anywhere. The round trip
/// cannot catch this; only an explicit test can.
#[must_use]
pub fn non_finite(f: &Flags) -> Vec<String> {
    let mut bad = Vec::new();
    for k in knobs() {
        match get(f, k.name) {
            Some(Value::Num(x)) if !x.is_finite() => bad.push(format!("{} = {x}", k.name)),
            Some(Value::OptNum(Some(x))) if !x.is_finite() => {
                bad.push(format!("{} = {x}", k.name));
            }
            _ => {}
        }
    }
    bad
}

/// Round-trip a flag set through the **real** validated config path.
///
/// `to_toml_table` -> `from_toml` -> compare. This is the one arbiter of whether
/// the GUI's live state is a config the reader would accept; the widget clamps
/// are ergonomics. The returned string is the reader's own message, so the panel
/// shows the same text a bad config file would produce.
///
/// # Errors
///
/// The reader's message for an unknown, out-of-scope or wrongly-typed key; a
/// non-finite-value report; or a mismatch report if a field failed to survive
/// the round trip, which would mean `to_toml_table` and `from_toml` had drifted
/// apart.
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
            let (adopted, current) = (get(&a, k.name)?, get(f, k.name)?);
            if adopted == current {
                return None;
            }
            Some(Diff {
                name: k.name,
                group: k.group,
                adopted,
                current,
                changes_the_case: k.changes_the_case,
                departs_from_a_fit: k.departs_from_a_fit(),
            })
        })
        .collect()
}

/// A short label naming this parameter set, for an A/B row or a run history
/// entry.
///
/// `"adopted"` when nothing has moved, otherwise the deviations. This is the
/// string that ends up in an export's provenance line, so it must never read as
/// "adopted" for a run that was not.
#[must_use]
pub fn arm_label(f: &Flags) -> String {
    let d = diff_from_adopted(f);
    if d.is_empty() {
        return "adopted".to_string();
    }
    if d.len() > 3 {
        return format!(
            "{} +{} more",
            d.iter()
                .take(3)
                .map(Diff::line)
                .collect::<Vec<_>>()
                .join(", "),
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
/// **This is the scientifically load-bearing part of the feature.** A PDB or a
/// relaxed `.dat` written from edited parameters that looks like an adopted-path
/// result is a trap: it will be read months later as if it came from the
/// standing configuration. Every writer that can be reached from the parameter
/// panel emits these lines.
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

/// Render a flag set as a standalone parameter file in `configs/adopted.toml`'s
/// own schema, so a set the user likes is reusable from the CLI and shareable.
///
/// Emits `[flags]` only. A `[run]` block would carry this machine's paths into a
/// file meant to be shared, and `[constants]` can only ever restate a compiled
/// value — the reader refuses a differing one, since Rust reads its constants at
/// the use site.
#[must_use]
pub fn to_config_toml(f: &Flags) -> String {
    let mut doc = toml::Table::new();
    doc.insert("flags".to_string(), toml::Value::Table(f.to_toml_table()));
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
mod tests {
    use super::*;
    use rnatwine_core::config::OUT_OF_SCOPE_FLAGS;

    fn names() -> Vec<&'static str> {
        knobs().iter().map(|k| k.name).collect()
    }

    #[test]
    fn every_in_scope_flag_is_either_a_knob_or_named_as_not_one() {
        // The accounting that stops a field added to `Flags` from quietly going
        // unexposed. `to_toml_table` emits every field, so its key set IS the
        // field set — derived, not a second hand-written list that could drift.
        let emitted: Vec<String> = Flags {
            reference_dat: Some("x".into()),
            reference_txt: Some("y".into()),
            ..Flags::adopted()
        }
        .to_toml_table()
        .keys()
        .cloned()
        .collect();

        let knob_names = names();
        let excused: Vec<&str> = NOT_KNOBS.iter().map(|(n, _)| *n).collect();
        for field in &emitted {
            let f = field.as_str();
            assert!(
                knob_names.contains(&f) || excused.contains(&f),
                "Flags field {f:?} is neither a knob nor listed in NOT_KNOBS with a reason"
            );
        }
        // And nothing is claimed as a knob that is not a field.
        for k in &knob_names {
            assert!(
                emitted.iter().any(|e| e == k),
                "knob {k:?} is not a Flags field"
            );
        }
        assert_eq!(
            knob_names.len() + excused.len(),
            emitted.len(),
            "knobs {} + excused {} != fields {}",
            knob_names.len(),
            excused.len(),
            emitted.len()
        );
    }

    #[test]
    fn the_knob_count_is_the_number_this_track_reports() {
        // Reported in PORT_LOG and in the structured output. If this changes, both
        // must change with it.
        //
        // Phase 8: 39 -> 42. Three new knobs (`kl_formed_rest`, `kl_diag_scale`,
        // `kl_template_source`) and one new excused field (`coax_chain`, which
        // accepts only `false` and so has nothing to offer a checkbox).
        assert_eq!(knobs().len(), 42, "the editable-knob count moved");
        assert_eq!(NOT_KNOBS.len(), 3);
    }

    #[test]
    fn no_knob_names_appear_twice() {
        let mut n = names();
        n.sort_unstable();
        let before = n.len();
        n.dedup();
        assert_eq!(before, n.len(), "a knob name is duplicated");
    }

    #[test]
    fn no_out_of_scope_flag_is_a_knob() {
        // Absent, not greyed out: the term is not implemented, and a config
        // naming one is refused. Offering it would promise what the reader
        // rejects.
        for bad in OUT_OF_SCOPE_FLAGS {
            assert!(
                !names().contains(&bad),
                "out-of-scope flag {bad} is exposed as a knob"
            );
        }
    }

    #[test]
    fn the_retracted_and_test_only_export_options_are_not_knobs() {
        for bad in [
            "kl_relax_ends",
            "stack_axis_flip",
            "multistart",
            "trials",
            "close_bonds",
        ] {
            assert!(!names().contains(&bad), "{bad} must never be a control");
        }
    }

    #[test]
    fn no_knob_calls_k_rep_a_repulsion_strength() {
        // The whole reason k_rep was withheld in phase 4b was the label. It is a
        // knob now, so the label is what this pins.
        let k = knobs()
            .into_iter()
            .find(|k| k.name == "k_rep")
            .expect("k_rep is a knob");
        let lower = k.label.to_lowercase();
        assert!(
            !lower.contains("repulsion"),
            "the k_rep label must not promise repulsion: {:?}",
            k.label
        );
        assert!(
            lower.contains("capsule"),
            "the label must name the real path: {:?}",
            k.label
        );
        assert!(
            k.term.contains("Capsule"),
            "the term must be the capsule contact: {:?}",
            k.term
        );
        assert!(k.note.contains("not attached to case.model") || k.note.contains("not attached"));
    }

    #[test]
    fn every_knob_names_the_term_it_feeds() {
        for k in knobs() {
            assert!(!k.term.is_empty(), "{} has no term", k.name);
            assert!(!k.label.is_empty(), "{} has no label", k.name);
        }
    }

    #[test]
    fn the_kind_of_every_knob_matches_the_type_of_its_field() {
        // A knob whose Kind disagrees with its field type would give the panel a
        // checkbox over a float. The accessors are the ground truth: exactly one
        // must resolve each name, and it must be the one the Kind implies.
        let mut f = Flags::adopted();
        for k in knobs() {
            let hits = [
                bool_mut(&mut f, k.name).is_some(),
                num_mut(&mut f, k.name).is_some(),
                optnum_mut(&mut f, k.name).is_some(),
                int_mut(&mut f, k.name).is_some(),
                text_mut(&mut f, k.name).is_some(),
                // An enum-backed combo has its own writer, since it cannot bind
                // through `text_mut`. Counted here so the "exactly one accessor"
                // accounting still holds mechanically; the writer itself is
                // exercised by `the_template_source_combo_writes_through`.
                matches!(k.kind, Kind::EnumChoice(_)),
            ];
            assert_eq!(
                hits.iter().filter(|x| **x).count(),
                1,
                "{} resolves through {} accessors, must be exactly 1",
                k.name,
                hits.iter().filter(|x| **x).count()
            );
            let want = match k.kind {
                Kind::Bool => 0,
                Kind::Num { .. } => 1,
                Kind::OptNum { .. } => 2,
                Kind::Int { .. } => 3,
                Kind::Choice(_) => 4,
                Kind::EnumChoice(_) => 5,
            };
            assert!(
                hits[want],
                "{}'s Kind disagrees with its field type",
                k.name
            );
            // And `get` must agree with the Kind too.
            let got = get(&f, k.name).unwrap_or_else(|| panic!("{} has no getter", k.name));
            let ok = matches!(
                (&k.kind, &got),
                (Kind::Bool, Value::Bool(_))
                    | (Kind::Num { .. }, Value::Num(_))
                    | (Kind::OptNum { .. }, Value::OptNum(_))
                    | (Kind::Int { .. }, Value::Int(_))
                    | (Kind::Choice(_), Value::Text(_))
                    | (Kind::EnumChoice(_), Value::Text(_))
            );
            assert!(ok, "{}: get returned {got:?} for kind {:?}", k.name, k.kind);
        }
    }

    #[test]
    fn contact_mode_offers_only_what_the_reader_accepts() {
        // One source of truth: every offered value must parse, and the value the
        // reader is documented to refuse must actually be refused.
        let k = knobs()
            .into_iter()
            .find(|k| k.name == "contact_mode")
            .expect("knob");
        let Kind::Choice(opts) = k.kind else {
            panic!("contact_mode must be a Choice")
        };
        assert_eq!(opts, &["quadratic"]);
        for o in opts {
            let mut f = Flags::adopted();
            f.contact_mode = (*o).to_string();
            assert!(
                validate(&f).is_ok(),
                "the combo offers {o:?}, which the reader refuses"
            );
        }
        let mut f = Flags::adopted();
        f.contact_mode = "linear".to_string();
        let e = validate(&f).expect_err("linear must be refused");
        assert!(
            e.contains("contact_mode"),
            "the error must name the key: {e}"
        );
        assert!(e.contains("out of scope"), "the error must say why: {e}");
    }

    #[test]
    fn the_adopted_set_validates_and_shows_no_diff() {
        let a = Flags::adopted();
        validate(&a).expect("the adopted path must be a valid config");
        assert!(diff_from_adopted(&a).is_empty());
        assert_eq!(arm_label(&a), "adopted");
        assert!(is_adopted(&a));
        let lines = provenance_lines(&a);
        assert_eq!(lines.len(), 1);
        assert!(lines[0].contains("ADOPTED-PATH"));
    }

    #[test]
    fn every_scalar_knob_survives_an_edit_and_the_real_round_trip() {
        // The requirement in one test: edit every in-scope field, serialise it,
        // read it back through `Flags::from_toml`, and require the value to come
        // back unchanged. A field `to_toml_table` forgot, or read back into the
        // wrong slot, fails here.
        for k in knobs() {
            let mut f = Flags::adopted();
            let before = get(&f, k.name).expect("getter");
            match &k.kind {
                Kind::Bool => {
                    let p = bool_mut(&mut f, k.name).expect("accessor");
                    *p = !*p;
                }
                Kind::Num { min, max, .. } => {
                    let p = num_mut(&mut f, k.name).expect("accessor");
                    // A value inside the clamp and different from the standing
                    // one, whatever the standing one is.
                    let v = (*p * 1.5 + 0.125).clamp(*min, *max);
                    *p = if (v - *p).abs() < 1e-12 {
                        (*p * 0.5).clamp(*min, *max)
                    } else {
                        v
                    };
                }
                Kind::OptNum {
                    min,
                    max,
                    default_value,
                    ..
                } => {
                    let p = optnum_mut(&mut f, k.name).expect("accessor");
                    // Cover BOTH transitions: None -> Some and Some -> None are
                    // different code paths in `opt_f64`.
                    *p = match *p {
                        None => Some((default_value * 1.5).clamp(*min, *max)),
                        Some(_) => None,
                    };
                }
                Kind::Int { min, max } => {
                    let p = int_mut(&mut f, k.name).expect("accessor");
                    *p = (*p + 1).clamp(*min, *max);
                }
                Kind::Choice(opts) => {
                    let p = text_mut(&mut f, k.name).expect("accessor");
                    *p = opts[0].to_string();
                }
                Kind::EnumChoice(opts) => {
                    // The LAST option, not the first: the first is the standing
                    // default, so selecting it would leave the value unchanged and
                    // the `assert_ne!` below would have nothing to catch.
                    assert!(
                        set_template_source(&mut f, opts[opts.len() - 1]),
                        "{}",
                        k.name
                    );
                }
            }
            let after = get(&f, k.name).expect("getter");
            if k.name != "contact_mode" {
                assert_ne!(
                    before, after,
                    "{}: the edit did not change the value",
                    k.name
                );
            }

            validate(&f)
                .unwrap_or_else(|e| panic!("{} failed to validate after an edit: {e}", k.name));
            let back =
                Flags::from_toml(&f.to_toml_table()).unwrap_or_else(|e| panic!("{}: {e}", k.name));
            assert_eq!(
                get(&back, k.name),
                Some(after),
                "{} did not survive to_toml_table -> from_toml",
                k.name
            );
            assert_eq!(
                back, f,
                "{}: another field moved during the round trip",
                k.name
            );
        }
    }

    #[test]
    fn the_optional_scalars_round_trip_in_both_directions() {
        // `None` renders as the string "none" and `opt_f64` reads it back. That
        // is a string standing in for a number and it is worth its own test.
        for k in knobs()
            .iter()
            .filter(|k| matches!(k.kind, Kind::OptNum { .. }))
        {
            for v in [None, Some(1.5), Some(0.0), Some(1234.5)] {
                let mut f = Flags::adopted();
                *optnum_mut(&mut f, k.name).expect("accessor") = v;
                let back = Flags::from_toml(&f.to_toml_table()).expect("round trip");
                assert_eq!(get(&back, k.name), Some(Value::OptNum(v)), "{}", k.name);
            }
        }
    }

    #[test]
    fn every_out_of_scope_key_is_rejected_by_name() {
        // Not "rejected" — rejected *with the key named*, so the user can see
        // which term the config asked for.
        for bad in OUT_OF_SCOPE_FLAGS {
            let mut t = Flags::adopted().to_toml_table();
            t.insert((*bad).to_string(), toml::Value::Boolean(true));
            let e = Flags::from_toml(&t)
                .expect_err("must be refused")
                .to_string();
            assert!(
                e.contains(bad),
                "the rejection of {bad} does not name it: {e}"
            );
            assert!(
                e.contains("OUT OF SCOPE"),
                "the rejection of {bad} does not say why: {e}"
            );
        }
    }

    #[test]
    fn an_unknown_key_is_rejected_as_a_typo() {
        let mut t = Flags::adopted().to_toml_table();
        t.insert("kl_registr_scale".to_string(), toml::Value::Float(1.0));
        let e = Flags::from_toml(&t)
            .expect_err("must be refused")
            .to_string();
        assert!(e.contains("kl_registr_scale"), "{e}");
        assert!(e.contains("unknown flag"), "{e}");
    }

    #[test]
    fn a_wrongly_typed_value_is_rejected_by_name() {
        let mut t = Flags::adopted().to_toml_table();
        t.insert("capsules".to_string(), toml::Value::Float(1.0));
        let e = Flags::from_toml(&t)
            .expect_err("must be refused")
            .to_string();
        assert!(e.contains("capsules") && e.contains("boolean"), "{e}");
    }

    #[test]
    fn a_non_finite_value_is_caught_before_it_reaches_the_reader() {
        // The round trip CANNOT catch this: TOML carries nan and inf and the
        // reader type-checks rather than range-checks. Demonstrated, not
        // assumed — the second half of this test shows the reader accepting the
        // NaN, which is why the explicit guard exists.
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut f = Flags::adopted();
            f.k_stack_scale = bad;
            let e = validate(&f).expect_err("a non-finite scalar must be refused");
            assert!(
                e.contains("k_stack_scale"),
                "the error must name the field: {e}"
            );

            let table = f.to_toml_table();
            if let Ok(back) = Flags::from_toml(&table) {
                assert!(
                    !back.k_stack_scale.is_finite(),
                    "the reader silently accepted {bad} and returned a finite value"
                );
            }
        }
        // And an optional scalar too, which takes the other code path.
        let mut f = Flags::adopted();
        f.k_diagonal_bend = Some(f64::NAN);
        assert!(validate(&f)
            .expect_err("must be refused")
            .contains("k_diagonal_bend"));
    }

    #[test]
    fn the_diff_names_what_moved_and_from_what() {
        let mut f = Flags::adopted();
        f.k_stack_scale = 0.2;
        f.capsules = false;
        let d = diff_from_adopted(&f);
        assert_eq!(d.len(), 2, "{d:?}");
        let by = |n: &str| {
            d.iter()
                .find(|x| x.name == n)
                .unwrap_or_else(|| panic!("{n}"))
        };
        assert_eq!(by("k_stack_scale").current, Value::Num(0.2));
        assert_eq!(
            by("k_stack_scale").adopted,
            Value::Num(rnatwine_core::pipeline::K_STACK_SCALE_DEFAULT)
        );
        assert_eq!(by("capsules").current, Value::Bool(false));
        assert!(by("k_stack_scale").line().contains("0.033333"));
        assert!(by("k_stack_scale").line().contains("0.200000"));
        assert!(!is_adopted(&f));
    }

    #[test]
    fn min_bp_warns_that_it_can_silently_drop_kl_restraints() {
        // The measured finding (`examples/minbp_unrestrained`): above a loop's
        // own bp count the closing restraint is removed and `check` keeps
        // grading the loop anyway. A user who moved this knob and saw the energy
        // fall 94% would read it as a huge improvement.
        let k = knobs()
            .into_iter()
            .find(|k| k.name == "min_bp")
            .expect("min_bp");
        assert_eq!(k.provenance, Provenance::ReproducedDefect);
        assert!(k.provenance.warns(), "min_bp must warn");
        assert!(k.departs_from_a_fit());
        for token in [
            "SILENTLY REMOVES",
            "unrestrained_loops",
            "3289.99",
            "193.21",
        ] {
            assert!(k.note.contains(token), "the min_bp note omits {token}");
        }
        // And the provenance block an export carries repeats the hazard flag.
        let mut f = Flags::adopted();
        f.min_bp = 8;
        let lines = provenance_lines(&f);
        assert!(
            lines.iter().any(|l| l.contains("rebuilds the case")),
            "{lines:?}"
        );
        assert!(
            lines.iter().any(|l| l.contains("measured/fitted")),
            "{lines:?}"
        );
    }

    #[test]
    fn only_min_bp_and_the_template_source_rebuild_the_case() {
        // Both reach `build_case` — `min_bp` through `CaseOptions::min_kl_bp` and
        // `kl_template_source` through `CaseOptions::kl_template_source` — so an
        // A/B across either is two topologies rather than one under two parameter
        // sets. Every other knob touches only the solve.
        //
        // Phase 8 added the second. That is not a widening of a rule: it is the
        // same rule applied to a second `build_case` argument, and the panel has
        // to warn on it for the same reason.
        let c: Vec<&str> = knobs()
            .iter()
            .filter(|k| k.changes_the_case)
            .map(|k| k.name)
            .collect();
        // In `knobs()` declaration order, which is panel order — not sorted.
        assert_eq!(
            c,
            vec!["min_bp", "kl_template_source"],
            "the case-rebuilding knob set changed"
        );
    }

    #[test]
    fn the_template_source_combo_writes_through() {
        // The enum-backed combo's writer, which `text_mut` cannot provide.
        let mut f = Flags::adopted();
        assert_eq!(
            template_source(&f),
            "coarse",
            "coarse must stay the default"
        );
        for want in TEMPLATE_SOURCES {
            set_template_source(&mut f, want);
            assert_eq!(template_source(&f), *want);
            // And it survives the config round trip, or a saved run would reload
            // as different physics.
            let back = Flags::from_toml(&f.to_toml_table()).expect("round trip");
            assert_eq!(template_source(&back), *want);
        }
        // A name the combo does not offer leaves the standing choice alone rather
        // than panicking or holding an invalid value.
        set_template_source(&mut f, "deposited");
        assert!(!set_template_source(&mut f, "nonsense"));
        assert_eq!(template_source(&f), "deposited");
        // Selecting the value already in force reports "no change".
        assert!(!set_template_source(&mut f, "deposited"));
    }

    #[test]
    fn the_fitted_and_measured_values_the_brief_names_are_marked_as_such() {
        // A user turning a measured constant must be able to see that is what
        // they are doing.
        for n in ["k_diagonal_bend", "kl_bend_balance_k", "min_bp"] {
            let k = knobs().into_iter().find(|k| k.name == n).expect(n);
            assert!(
                k.departs_from_a_fit(),
                "{n} must be marked as a measured/fitted value"
            );
        }
        // And the two the adopted config merely pins are not miscast as fits.
        for n in ["curl_scale", "propeller_scale", "kl_release_flank"] {
            let k = knobs().into_iter().find(|k| k.name == n).expect(n);
            assert_eq!(
                k.provenance,
                Provenance::AdoptedConfig,
                "{n} is set by configs/adopted.toml, not fitted"
            );
        }
    }

    #[test]
    fn the_adopted_values_are_the_ones_the_config_file_names() {
        // Independent of `Flags::adopted()`: these are the literals in
        // configs/adopted.toml. If both drifted together nothing else would
        // notice.
        let a = Flags::adopted();
        assert_eq!(get(&a, "curl_scale"), Some(Value::Num(0.5)));
        assert_eq!(get(&a, "propeller_scale"), Some(Value::Num(0.25)));
        assert_eq!(get(&a, "k_diagonal_bend"), Some(Value::OptNum(Some(459.5))));
        assert_eq!(get(&a, "kl_bend_balance_k"), Some(Value::Num(8.0e4)));
        assert_eq!(get(&a, "kl_release_flank"), Some(Value::Bool(true)));
        assert_eq!(get(&a, "kl_register"), Some(Value::Bool(true)));
        assert_eq!(get(&a, "kl_fixture"), Some(Value::Bool(true)));
        assert_eq!(get(&a, "kl_bend_balance"), Some(Value::Bool(true)));
        assert_eq!(get(&a, "curl_term"), Some(Value::Bool(true)));
        assert_eq!(get(&a, "propeller_term"), Some(Value::Bool(true)));
        assert_eq!(get(&a, "min_bp"), Some(Value::Int(6)));
        assert_eq!(get(&a, "k_rep"), Some(Value::Num(6000.0)));
    }

    #[test]
    fn a_non_adopted_set_says_so_in_its_provenance_block() {
        let mut f = Flags::adopted();
        f.capsules = false;
        let lines = provenance_lines(&f);
        assert!(lines[0].contains("NON-ADOPTED"), "{lines:?}");
        assert!(lines[0].contains("NOT an adopted-path result"), "{lines:?}");
        assert!(
            lines
                .iter()
                .any(|l| l.contains("capsules") && l.contains("false")),
            "{lines:?}"
        );
        // And the case-rebuilding note appears only for min_bp.
        let mut g = Flags::adopted();
        g.min_bp = 8;
        assert!(provenance_lines(&g)
            .iter()
            .any(|l| l.contains("rebuilds the case")));
        assert!(!provenance_lines(&f)
            .iter()
            .any(|l| l.contains("rebuilds the case")));
    }

    #[test]
    fn a_saved_parameter_file_reloads_through_the_real_config_reader() {
        // The interop requirement: what the app writes, the CLI's --config must
        // read, and it must mean the same flags.
        let mut f = Flags::adopted();
        f.k_stack_scale = 0.2;
        f.capsules = false;
        f.k_diagonal_bend = None;
        f.kl_stem_k = Some(1.0e4);

        let text = to_config_toml(&f);
        assert!(text.contains("[flags]"), "{text}");
        assert!(
            text.starts_with("# RNAtwine NON-ADOPTED"),
            "the file must lead with provenance"
        );

        let cfg = rnatwine_core::config::Config::from_toml(&text).expect("must reload");
        assert_eq!(
            cfg.flags, f,
            "a saved parameter set changed meaning on reload"
        );

        // And an adopted set round-trips too, still labelled as adopted.
        let a = Flags::adopted();
        let ta = to_config_toml(&a);
        assert!(ta.starts_with("# RNAtwine ADOPTED-PATH"));
        assert_eq!(
            rnatwine_core::config::Config::from_toml(&ta)
                .expect("reload")
                .flags,
            a
        );
    }

    #[test]
    fn a_saved_parameter_file_carries_no_run_or_constants_section() {
        // `[run]` would carry this machine's paths into a shared file, and
        // `[constants]` can only restate a compiled value — the reader refuses a
        // differing one.
        let text = to_config_toml(&Flags::adopted());
        let doc: toml::Table = text.parse().expect("valid TOML");
        let sections: Vec<&String> = doc.keys().collect();
        assert_eq!(sections, vec!["flags"], "{sections:?}");
    }

    #[test]
    fn every_group_has_at_least_one_knob_and_a_blurb() {
        for g in Group::ALL {
            assert!(
                knobs().iter().any(|k| k.group == g),
                "group {:?} is offered with no knobs in it",
                g
            );
            assert!(!g.title().is_empty() && !g.blurb().is_empty(), "{g:?}");
        }
    }

    #[test]
    fn the_clamp_range_contains_the_adopted_value_for_every_knob() {
        // A range that excludes the standing value would make "reset to adopted"
        // unreachable by dragging, and would silently rewrite the baseline the
        // first time the widget clamped.
        let a = Flags::adopted();
        for k in knobs() {
            match (&k.kind, get(&a, k.name)) {
                (Kind::Num { min, max, .. }, Some(Value::Num(v))) => {
                    assert!(
                        *min <= v && v <= *max,
                        "{}: adopted {v} outside [{min}, {max}]",
                        k.name
                    );
                }
                (
                    Kind::OptNum {
                        min,
                        max,
                        default_value,
                        ..
                    },
                    Some(Value::OptNum(v)),
                ) => {
                    let v = v.unwrap_or(*default_value);
                    assert!(
                        *min <= v && v <= *max,
                        "{}: adopted {v} outside [{min}, {max}]",
                        k.name
                    );
                }
                (Kind::Int { min, max }, Some(Value::Int(v))) => {
                    assert!(
                        *min <= v && v <= *max,
                        "{}: adopted {v} outside [{min}, {max}]",
                        k.name
                    );
                }
                _ => {}
            }
        }
    }
}
