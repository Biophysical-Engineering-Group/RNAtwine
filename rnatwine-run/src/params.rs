//! What the parameter panel shows, as data rather than as widget code.
//!
//! Kept headless so provenance claims are unit-tested against
//! `rnatwine_core::units` rather than typed into a `ui.label`.
//!
//! Out-of-scope flags, `kl_relax_ends`, `stack_axis_flip`, and multistart
//! are deliberately not exposed here.
//!
//! Long-form notes: docs/app.md

/// How much a constant's value can be trusted, and why.
///
/// Distinguishes measured/definitional constants from untuned knob defaults.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Provenance {
    /// Copied from the oxDNA/oxRNA model definition or a unit conversion.
    Definitional,
    /// `build_solve_model`'s or `fold`'s own signature default; no
    /// measurement stands behind the number.
    CodeDefault,
    /// Set by `configs/adopted.toml`'s `[flags]` block — the standing
    /// baseline every parity number is measured at. A designer's decision,
    /// not a fit.
    AdoptedConfig,
    /// Tuned by measurement against a stated target, with the measurement
    /// recorded.
    Measured,
    /// Fitted against a target the repo itself records as not traced to a
    /// primary source. The number is reproducible; what it represents is
    /// not independently established.
    FittedUntracedTarget,
    /// Reproduces an upstream defect on purpose.
    ReproducedDefect,
}

impl Provenance {
    /// Short tag for the panel.
    #[must_use]
    pub fn tag(self) -> &'static str {
        match self {
            Self::Definitional => "definitional",
            Self::CodeDefault => "code default (untuned)",
            Self::AdoptedConfig => "adopted config",
            Self::Measured => "MEASURED — editing departs from a fit",
            Self::FittedUntracedTarget => "FITTED — target not traced",
            Self::ReproducedDefect => "reproduces an upstream defect",
        }
    }

    /// Whether the panel should mark this constant for the user's attention.
    ///
    /// Matters on editable controls, where moving a measured value departs from a fit.
    #[must_use]
    pub fn warns(self) -> bool {
        matches!(self, Self::Measured | Self::FittedUntracedTarget | Self::ReproducedDefect)
    }

    /// Whether editing this means leaving a value somebody established, as
    /// opposed to a default nobody tuned.
    #[must_use]
    pub fn is_a_fit(self) -> bool {
        matches!(self, Self::Measured | Self::FittedUntracedTarget | Self::ReproducedDefect)
    }
}

/// One row of the parameter panel.
#[derive(Debug, Clone)]
pub struct Row {
    /// Name as it appears in the source.
    pub name: &'static str,
    /// The compiled value.
    pub value: f64,
    /// Unit, or `""`.
    pub unit: &'static str,
    /// Where the value came from.
    pub provenance: Provenance,
    /// One line the panel shows under the value.
    pub note: &'static str,
}

/// The tuned constants, with their provenance.
///
/// Compile-time only: `Config::check_constants` refuses a differing value rather than silently ignoring it.
#[must_use]
pub fn constants() -> Vec<Row> {
    use rnatwine_core::units as u;
    vec![
        Row {
            name: "K_KL_PHYSICAL",
            value: u::K_KL_PHYSICAL,
            unit: "pN/nm",
            provenance: Provenance::Measured,
            note: "The LIVE value. Its own docstring argues for 30 pN/nm from an \
                   energy premise and an early brief said 60; a sweep closed the KL to \
                   10.22 A at every value, but only 30 and below left the flanking stems \
                   at A-form rise. Ported as the live 3.0e4 — the disagreement is \
                   upstream and is recorded, not resolved here.",
        },
        Row {
            name: "K_STACK",
            value: u::K_STACK,
            unit: "pN/nm",
            provenance: Provenance::Measured,
            note: "Above K_BACKBONE on purpose, so stacks bend rather than telescope. \
                   These diagonals drive ~66% of the bending resistance.",
        },
        Row {
            name: "K_BACKBONE",
            value: u::K_BACKBONE,
            unit: "pN/nm",
            provenance: Provenance::FittedUntracedTarget,
            note: "Fitted. The repo flags the target it was fitted against as not \
                   traced to a primary source.",
        },
        Row {
            name: "EI_STRAND",
            value: u::EI_STRAND,
            unit: "pN*nm^2",
            provenance: Provenance::FittedUntracedTarget,
            note: "Fitted so two strands plus stiff rungs reproduce dsRNA EI ~ 275 \
                   pN*nm^2 — a target the repo flags as untraced. ~15x the ssRNA value, \
                   and applying it to genuinely unpaired nucleotides is a category error.",
        },
        Row {
            name: "EI_SSRNA",
            value: u::EI_SSRNA,
            unit: "pN*nm^2",
            provenance: Provenance::FittedUntracedTarget,
            note: "Lp * kT with Lp ~ 1.5 nm. The Python source flags that Lp as \
                   unverified against primary literature.",
        },
        Row {
            name: "KL_TARGET_NM",
            value: u::KL_TARGET_NM,
            unit: "nm",
            provenance: Provenance::Measured,
            note: "Formed kissing-loop base-pair distance.",
        },
        Row {
            name: "MIN_BP",
            #[allow(clippy::cast_precision_loss)]
            value: u::MIN_BP as f64,
            unit: "bp",
            provenance: Provenance::Measured,
            note: "Shortest kissing loop that gets a closing restraint.",
        },
        Row {
            name: "CROSSOVER_THRESHOLD_OXU",
            value: u::CROSSOVER_THRESHOLD_OXU,
            unit: "oU",
            provenance: Provenance::ReproducedDefect,
            note: "Misses genuine crossovers whose steps fall just under 1.2 oU. With zero \
                   crossover edges the network starts at exactly zero energy with no defect \
                   to redistribute. Kept for parity; 1.15 classifies them. Read only under \
                   crossover_rest_source = inferred; deposit classifies by topology.",
        },
        Row {
            name: "CROSSOVER_REST_NM",
            value: u::CROSSOVER_REST_NM,
            unit: "nm",
            provenance: Provenance::Measured,
            note: "Centre-of-mass crossover span of 88 crossovers in five deposited \
                   RNA-origami structures (PDB 7PTQ, 7QDU, 7PTS, 7PTL, 7PTK), sd 0.066 nm. \
                   Every crossover edge rests here under crossover_rest_source = deposit; the \
                   builder places them at 1.111 nm.",
        },
        Row {
            name: "OXU_TO_ANG",
            value: u::OXU_TO_ANG,
            unit: "A",
            provenance: Provenance::Definitional,
            note: "From the oxDNA/oxRNA model definition.",
        },
    ]
}

/// The adopted-config flags the panel exposes as editable, with their note.
///
/// A flag missing here is out of scope (refused by the config layer) or not a modelling choice.
#[must_use]
pub fn tuned_flags() -> Vec<Row> {
    let f = rnatwine_core::config::Flags::adopted();
    vec![
        Row {
            name: "curl_scale",
            value: f.curl_scale,
            unit: "",
            provenance: Provenance::Measured,
            note: "CurlTerm's frozen-axis finite-difference gradient is NOT conservative, \
                   so a line search assuming g.d < 0 implies descent can stall. Raising \
                   this makes that more likely.",
        },
        Row {
            name: "propeller_scale",
            value: f.propeller_scale,
            unit: "",
            provenance: Provenance::Measured,
            note: "",
        },
        Row {
            name: "k_diagonal_bend",
            value: f.k_diagonal_bend.unwrap_or(f64::NAN),
            unit: "pN/nm",
            provenance: Provenance::Measured,
            note: "Tuned against deposited structures together with k_stack_scale and \
                   curl_scale; the legacy value is the measured/fitted 459.5 (919.0 \
                   halved). Applied to the bend-sensitive diagonal only — twist is a \
                   zero-energy mode of this truss, so stiffening the other diagonal \
                   changes nothing.",
        },
        Row {
            name: "kl_bend_balance_k",
            value: f.kl_bend_balance_k,
            unit: "pN/nm",
            provenance: Provenance::Measured,
            note: "",
        },
        Row {
            name: "min_bp",
            #[allow(clippy::cast_precision_loss)]
            value: f.min_bp as f64,
            unit: "bp",
            provenance: Provenance::Measured,
            note: "",
        },
        Row {
            name: "k_stack_scale",
            value: f.k_stack_scale,
            unit: "",
            provenance: Provenance::Measured,
            note: "Tuned against deposited structures together with k_diagonal_bend \
                   and curl_scale; the legacy value is 1/30. The staged route's 1.0 is \
                   not reachable here — multistart is removed upstream.",
        },
    ]
}

/// Why `k_rep` is shown as a diagnostic and never as a "repulsion" slider.
///
/// It reaches the solved energy only through the capsule term's cylinder stiffness.
pub const K_REP_CAVEAT: &str =
    "k_rep is NOT a repulsion strength. It reaches the solved energy only through the \
     capsule term's cylinder stiffness; the point term it also feeds is not attached to \
     the solved model. CapsuleContact is the only steric term in the adopted energy.";

/// The note the panel shows above the constants table.
pub const CONSTANTS_ARE_COMPILE_TIME: &str =
    "These are compile-time constants, not controls. Rust reads them at the use site, so \
     a runtime change could not take effect — and a config asking for a different value \
     is REFUSED rather than silently ignored. Changing one needs a rebuild, and \
     invalidates every parity number the port measured.";

#[cfg(test)]
#[path = "tests/params.rs"]
mod tests;
