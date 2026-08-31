//! What the parameter panel shows, as data rather than as widget code.
//!
//! Keeping this headless is the point: the *claims* the panel makes about each
//! constant — that it is measured, that it is fitted against an untraced target,
//! that it is not a repulsion knob — are the part that can be wrong, and here
//! they are unit-tested against `rnatwine_core::units` rather than typed into a
//! `ui.label` where nothing checks them.
//!
//! # What is deliberately absent
//!
//! Absent, not greyed out. A greyed control says "this exists and is off"; these
//! either do not exist in the port or are not modelling choices at all.
//!
//! * **Every out-of-scope flag.** `rnatwine_core::config::OUT_OF_SCOPE_FLAGS`
//!   lists 48 terms Python accepts and this port does not implement. A config
//!   naming one is an **error**, not a no-op, and the panel must not offer what
//!   the config layer refuses.
//! * **`ExportOptions::kl_relax_ends`** — RETRACTED upstream, and measured worse
//!   on both implementations (6HBC_prog: in-tolerance 0.9638 -> 0.9416, defects
//!   26 -> 42).
//! * **`ExportOptions::stack_axis_flip`** — a test hook for the
//!   coordinate-attribution test, not a modelling option.
//! * **Perturbed starts / multistart.** REMOVED upstream; the approved route is
//!   one deterministic relax from the built geometry.

/// How much a constant's value can be trusted, and why.
///
/// Phase 7 added [`Provenance::AdoptedConfig`] and [`Provenance::CodeDefault`].
/// The compiled constants this module describes are all measured or
/// definitional, but the *editable* knobs [`crate::knobs`] describes are mostly
/// neither: they are signature defaults nobody has tuned, or values
/// `configs/adopted.toml` pins. Calling those "measured" would put a claim on
/// them that nothing backs, which is the failure this enum exists to prevent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Provenance {
    /// Copied from the oxDNA/oxRNA model definition or a unit conversion.
    Definitional,
    /// `build_solve_model`'s or `fold`'s own signature default. Reproduced
    /// faithfully; **no measurement stands behind the number**.
    CodeDefault,
    /// Set by `configs/adopted.toml`'s `[flags]` block — the standing baseline
    /// every parity number in PORT_LOG was measured at. A designer's decision,
    /// which is not the same thing as a fit.
    AdoptedConfig,
    /// Tuned by measurement against a stated target, with the measurement
    /// recorded.
    Measured,
    /// Fitted against a target **the repo itself records as not traced to a
    /// primary source**. The number is reproducible; what it represents is not
    /// independently established.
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
    /// `Measured` warns as of Phase 7. On a read-only panel a measured value is
    /// reassuring; on an **editable** one it is the opposite — moving it means
    /// departing from a number somebody fitted, and the brief requires the user
    /// to be able to see that is what they are doing.
    #[must_use]
    pub fn warns(self) -> bool {
        matches!(
            self,
            Self::Measured | Self::FittedUntracedTarget | Self::ReproducedDefect
        )
    }

    /// Whether editing this means leaving a value somebody established, as
    /// opposed to a default nobody tuned.
    #[must_use]
    pub fn is_a_fit(self) -> bool {
        matches!(
            self,
            Self::Measured | Self::FittedUntracedTarget | Self::ReproducedDefect
        )
    }
}

/// One row of the parameter panel.
#[derive(Debug, Clone)]
pub struct Row {
    /// Name as it appears in the source and in `ADOPTED_TERMS.md`.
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
/// These are **compile-time constants, not controls**. Rust reads its constants
/// at the use site, so a runtime edit could not take effect — and
/// `Config::check_constants` refuses a config that asks for a different value
/// rather than accepting it as a silent no-op. The panel shows them so a user
/// can see what the run is using, and says plainly that changing one needs a
/// rebuild.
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
            note: "Misses all 56 of Nanopore_8H_bKL's genuine crossovers, which sit at \
                   1.1872 oU. With zero crossover edges that design's network starts at \
                   exactly zero energy with no defect to redistribute. Ported unchanged \
                   for parity; 1.15 would classify them.",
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
/// A flag not in this list is either out of scope (and refused by the config
/// layer) or not a modelling choice.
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
            note: "Softened from the unsoftened 919.0. Applied to the bend-sensitive \
                   diagonal only — twist is a zero-energy mode of this truss, so \
                   stiffening the other diagonal changes nothing.",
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
            note: "The plain route's value (1/30). The staged route's 1.0 is not \
                   reachable here — multistart is removed upstream.",
        },
    ]
}

/// Why `k_rep` is shown as a diagnostic and never as a "repulsion" slider.
///
/// It reaches the solved energy **only** through the capsule term's cylinder
/// stiffness. The point term it also feeds is not attached to `case.model`, so a
/// user turning a control labelled "repulsion" would be changing something other
/// than what the label promises. `CapsuleContact` is the only steric term in the
/// adopted solved energy.
pub const K_REP_CAVEAT: &str =
    "k_rep is NOT a repulsion strength. It reaches the solved energy only through the \
     capsule term's cylinder stiffness; the point term it also feeds is not attached to \
     the solved model. CapsuleContact is the only steric term in the adopted energy.";

/// The note the panel shows above the constants table.
pub const CONSTANTS_ARE_COMPILE_TIME: &str =
    "These are compile-time constants, not controls. Rust reads them at the use site, so \
     a runtime change could not take effect — and a config asking for a different value \
     is REFUSED rather than silently ignored. Changing one needs a rebuild, and \
     invalidates every parity number in PORT_LOG.md.";

#[cfg(test)]
mod tests {
    use super::*;
    use rnatwine_core::units as u;

    #[test]
    fn every_displayed_constant_is_the_compiled_one() {
        // A panel that displays a hand-typed copy of a constant will eventually
        // display a stale one. This pins each row to its source.
        let rows = constants();
        let get = |n: &str| rows.iter().find(|r| r.name == n).expect(n).value;
        assert!((get("K_KL_PHYSICAL") - u::K_KL_PHYSICAL).abs() < f64::EPSILON);
        assert!((get("K_STACK") - u::K_STACK).abs() < f64::EPSILON);
        assert!((get("K_BACKBONE") - u::K_BACKBONE).abs() < f64::EPSILON);
        assert!((get("EI_STRAND") - u::EI_STRAND).abs() < f64::EPSILON);
        assert!((get("KL_TARGET_NM") - u::KL_TARGET_NM).abs() < f64::EPSILON);
        assert!((get("CROSSOVER_THRESHOLD_OXU") - u::CROSSOVER_THRESHOLD_OXU).abs() < f64::EPSILON);
    }

    #[test]
    fn the_values_are_the_ones_the_brief_names() {
        // Independent of the constants module: if BOTH drifted together, the
        // test above would still pass. These are the numbers in the task brief.
        let rows = constants();
        let get = |n: &str| rows.iter().find(|r| r.name == n).expect(n).value;
        assert!((get("K_KL_PHYSICAL") - 3.0e4).abs() < 1e-9);
        assert!((get("K_STACK") - 3.0e5).abs() < 1e-9);
        assert!((get("K_BACKBONE") - 2.631e3).abs() < 1e-9);
        assert!((get("EI_STRAND") - 126.62).abs() < 1e-9);
        assert!((get("KL_TARGET_NM") - 1.0222).abs() < 1e-9);
        assert!((get("MIN_BP") - 6.0).abs() < 1e-9);

        let f = tuned_flags();
        let g = |n: &str| f.iter().find(|r| r.name == n).expect(n).value;
        assert!((g("curl_scale") - 0.5).abs() < 1e-9);
        assert!((g("propeller_scale") - 0.25).abs() < 1e-9);
        assert!((g("k_diagonal_bend") - 459.5).abs() < 1e-9);
        assert!((g("kl_bend_balance_k") - 8.0e4).abs() < 1e-9);
    }

    #[test]
    fn the_two_untraced_constants_are_flagged_as_such() {
        // The brief is explicit that the user should not discover this in a
        // footnote. Both must carry a warning provenance.
        let rows = constants();
        for n in ["K_BACKBONE", "EI_STRAND"] {
            let r = rows.iter().find(|r| r.name == n).expect(n);
            assert_eq!(
                r.provenance,
                Provenance::FittedUntracedTarget,
                "{n} must be marked as fitted against an untraced target"
            );
            assert!(r.provenance.warns(), "{n} must draw the user's attention");
            assert!(!r.note.is_empty(), "{n} must say why");
        }
    }

    #[test]
    fn the_crossover_threshold_is_marked_as_a_reproduced_defect() {
        let rows = constants();
        let r = rows
            .iter()
            .find(|r| r.name == "CROSSOVER_THRESHOLD_OXU")
            .expect("row");
        assert_eq!(r.provenance, Provenance::ReproducedDefect);
        // The caveat must carry the measurement, not just the word "defect".
        assert!(
            r.note.contains("1.1872"),
            "the note must carry the measured step: {}",
            r.note
        );
        assert!(
            r.note.contains("56"),
            "the note must say how many are missed"
        );
    }

    #[test]
    fn no_out_of_scope_flag_is_offered_as_a_control() {
        // Absent, not greyed out. A config naming one of these is an error, so
        // offering it in the UI would promise something the config layer refuses.
        let names: Vec<&str> = tuned_flags().iter().map(|r| r.name).collect();
        for bad in rnatwine_core::config::OUT_OF_SCOPE_FLAGS {
            assert!(!names.contains(&bad), "out-of-scope flag {bad} is exposed");
        }
    }

    #[test]
    fn the_retracted_and_test_only_export_options_are_not_offered() {
        let names: Vec<&str> = constants()
            .iter()
            .chain(tuned_flags().iter())
            .map(|r| r.name)
            .collect();
        for bad in ["kl_relax_ends", "stack_axis_flip", "multistart", "trials"] {
            assert!(!names.contains(&bad), "{bad} must not be a control");
        }
    }

    #[test]
    fn k_rep_is_not_offered_and_its_caveat_says_what_it_actually_does() {
        let names: Vec<&str> = tuned_flags().iter().map(|r| r.name).collect();
        assert!(!names.contains(&"k_rep"), "k_rep must not be a tunable row");
        assert!(
            K_REP_CAVEAT.contains("capsule"),
            "the caveat must name the real path"
        );
        assert!(
            K_REP_CAVEAT.contains("NOT"),
            "the caveat must be unambiguous"
        );
    }
}
