//! The run configuration: **the same TOML schema as `configs/adopted.toml`**, so
//! a run definition transfers between the two codebases unchanged.
//!
//! Python: `rnatwine/config.py` plus the `configs/*.toml` files it loads.
//!
//! # Why the schema has to match exactly
//!
//! `adopted.toml`'s own header records the failure this prevents: a batch that
//! carried its own literals silently diverged from the adopted values (it was
//! found at `curl_scale 0.25 / k_diagonal_bend 600 / propeller_scale 0.05`
//! against adopted `0.5 / 459.5 / 0.25`). A schema mismatch between the Rust and
//! Python readers would reintroduce exactly that: the same file, two different
//! physics.
//!
//! # Three sections, and unknown keys are errors
//!
//! `[run]`, `[flags]`, `[constants]`. Python's `config.SECTIONS` rejects any other
//! section as a typo, and `config.resolve` validates every `[flags]` key against
//! `fold`'s signature. This port keeps both refusals and adds a third:
//!
//! **A flag outside the adopted set is a hard error, not a silent no-op.** The
//! Python codebase records why in `pipeline._forwarded_terms`: sixteen terms were
//! once accepted as keywords, reported in the run record, and never built, so
//! `fold` and `build_solve_model` returned different folds from identical
//! keywords. Here the out-of-scope terms are not implemented at all, so accepting
//! `dovetail_braces = true` and ignoring it would be that same defect with the
//! same silence. [`Flags::from_toml`] names the flag and says it is out of scope.
//!
//! # `[constants]`
//!
//! Python's `apply_constants` rebinds module attributes **and** the function
//! defaults that captured them, keyed on parameter name — a bare `setattr` would
//! be inert for `solve.curl.MIN_AXIS_BP`, which `curl_pairs` and
//! `CurlTerm.__init__` capture as a default argument. Rust has no such capture:
//! constants are read at their use site. The one constant the adopted config sets
//! is `solve.curl.MIN_AXIS_BP = 8`, which is already the code value
//! ([`crate::units::MIN_AXIS_BP`]), so the rebind is a no-op there — but this
//! reader still parses the section and refuses a value that would change
//! behaviour, rather than dropping it.

use std::collections::BTreeMap;
use std::path::Path;

use crate::error::{Error, Result};

/// The sections a config may declare. Anything else is a typo and raises.
/// Python: `config.SECTIONS`.
pub const SECTIONS: [&str; 3] = ["run", "flags", "constants"];

/// The `[run]` block: what to fold and where to put it.
///
/// Python reads these in the batch runner, not in `fold`. They are carried here
/// so a config round-trips.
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

/// The adopted flag set: the 41 in-scope entries of `build_solve_model`'s 89.
///
/// Field names are the Python flag names verbatim, so a `[flags]` key maps to a
/// field by name. Defaults are the **adopted-path effective values** from
/// `ADOPTED_TERMS.md` §2 — that is, `build_solve_model`'s signature default,
/// overridden by `fold`'s where the two disagree (§1.1: `k_rep` and
/// `k_stack_scale`), before any config is read.
#[derive(Debug, Clone, PartialEq)]
pub struct Flags {
    // ── attaches or defines an ON term ──
    /// Rigid-body decomposition floor, bp. Also the capsule term's floor.
    pub min_bp: usize,
    /// Point-repulsion stiffness. On `case.model` this reaches only the capsule
    /// term; `fold`'s default of 6000.0 wins over `build_solve_model`'s `None`.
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
    /// Rest the loop-to-stem welds on a FORMED pose, not the compressed layout.
    ///
    /// Python default `False`; `configs/coax_off.toml` and `dovetail.toml` turn it
    /// ON, and the approved 5/5 fold was produced with it. Rest lengths only — no
    /// coordinate is moved. Python records body-loop twist error 15.6 -> 0.8 deg
    /// and H-bond 4.53 -> 3.34 A.
    pub kl_formed_rest: bool,
    /// Multiplier on the KL DIAGONAL edge stiffnesses. `None` or `1.0` is off.
    ///
    /// The x4 boost the approved fold used, promoted upstream from `DIAG = 4.0`
    /// inside `scripts/series_revised.py` to a real parameter. **Applied at the
    /// very end of the assembly**, because the two match-by-value rescales key on
    /// stiffness values and one of them collides with `K_KL_PHYSICAL`; boosting
    /// during construction delivers edges an order of magnitude below what was
    /// asked. See [`crate::model::kl_diag`].
    pub kl_diag_scale: Option<f64>,
    /// Coaxial-chain bracing across stack boundaries. Python default `False`.
    ///
    /// **Accepted only as `false`.** The term is not implemented here, and this
    /// port measured that `coax_chain = false` is byte-identical to the flag being
    /// absent — edge digests, every counter, and the energy at built and both
    /// perturbed geometries agree exactly on 6HBC_prog (E 2465917.7670658724) and
    /// origami_plus2 (E 577343.4256971036). So accepting the false-valued form is
    /// faithful rather than a silent no-op, and `true` is refused by name. The
    /// header of `coax_off.toml` is the reason it matters: with the term ON the
    /// clasp is held open (twist error 23.56 against 4.13 off).
    pub coax_chain: bool,

    // ── parameters feeding an ON term ──
    /// Long-brace scale for the KL stem braces.
    pub brace_long_scale: f64,
    /// Capsule radius, nm. `None` uses `HELIX_RADIUS_NM`.
    pub capsule_radius_nm: Option<f64>,
    /// Point-repulsion mode. Only `"quadratic"` is in scope, and the term it
    /// configures is not on `case.model` at all (ADOPTED_TERMS §1.2).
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
    /// Sibling design's `.dat`, for a design with no formed loop of its own.
    pub reference_dat: Option<String>,
    /// The sibling's `.txt`.
    pub reference_txt: Option<String>,
    /// Which KL template family to build. Python: `kl_template_source`.
    ///
    /// **`coarse` stays the default.** The approved 5/5 uses it, and
    /// `series_revised.py` moved its own default back to it after recording that
    /// `deposited` could not reproduce the approved structures. The deposited
    /// variants need no reference design — which is what makes a design with no
    /// closed loop foldable on its own — but they change the answer, so the choice
    /// is made visibly. See [`crate::model::build::TemplateChoice`].
    ///
    /// This is a `build_case` argument in Python, not a `build_solve_model` one,
    /// so it reaches the case rather than the term assembly. It lives on `Flags`
    /// anyway because that is the object the CLI, the app and the run file all
    /// carry, and a template choice that did not round-trip through the run file
    /// would reload as different physics.
    pub kl_template_source: crate::model::build::TemplateChoice,
}

impl Default for Flags {
    /// The adopted-path effective values BEFORE any config is applied — i.e.
    /// column 3 of `ADOPTED_TERMS.md` §2 for the flags whose source is a code
    /// default, and the code default for the rest.
    fn default() -> Self {
        Self {
            min_bp: 6,
            // §1.1: `fold`'s 6000.0 wins over `build_solve_model`'s None.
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
            // §1.1: `fold`'s plain route resolves None -> K_STACK_SCALE_DEFAULT.
            k_stack_scale: crate::pipeline::K_STACK_SCALE_DEFAULT,
            seam_braces: true,
            kl_stem_braces: true,
            kl_fixture: true,
            kl_release_flank: false,
            kl_bend_balance: true,
            bulge_pairs: true,
            bulge_rest: true,
            crossover_rest: true,
            // All three are Python's `build_solve_model` signature defaults: the
            // term is OFF unless a config asks for it.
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
            reference_dat: None,
            reference_txt: None,
            // Python's `build_case(kl_template_source=None)` — the coarse lift.
            kl_template_source: crate::model::build::TemplateChoice::Coarse,
        }
    }
}

impl Flags {
    /// The **adopted-path** flag set: [`Flags::default`] with `configs/adopted.toml`'s
    /// `[flags]` block applied.
    ///
    /// `Default` alone is NOT the adopted physics — it is the two signature
    /// defaults composed, which is only mechanism 1 and 2 of the three in
    /// `ADOPTED_TERMS.md` §1. The config is the third and it changes five values:
    /// `kl_release_flank` false -> true, `k_diagonal_bend` None -> 459.5, and it
    /// pins `curl_scale`, `propeller_scale` and `kl_bend_balance_k` at values that
    /// happen to equal the code defaults (so those three are a no-op today and a
    /// guard against a future drift in either codebase).
    ///
    /// Prefer [`Config::load`] on the real file where a path is available: this is
    /// for tests and probes that must not depend on a path outside the crate.
    #[must_use]
    pub fn adopted() -> Self {
        Self {
            kl_release_flank: true,
            k_diagonal_bend: Some(459.5),
            curl_scale: 0.5,
            propeller_scale: 0.25,
            kl_bend_balance_k: 8.0e4,
            ..Self::default()
        }
    }
}

/// Every flag `build_solve_model` accepts that is **out of scope**, with the
/// reason. A config naming one of these is refused by name.
///
/// Python accepts all 48 and evaluates them to their default-OFF value; here the
/// terms do not exist, so silence would be the defect `_forwarded_terms` was
/// written to prevent.
/// Phase 8 brought three of these into scope — `kl_formed_rest`, `kl_diag_scale`
/// and `coax_chain` (the last as a false-only flag, measured byte-identical to
/// absent) — so the list is 45 where it was 48.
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
    /// config round-trips and so [`Config::check_constants`] can report on it.
    pub constants: BTreeMap<String, f64>,
}

impl Config {
    /// Parse a TOML config file.
    ///
    /// # Errors
    ///
    /// [`Error::Inconsistent`] on an unknown section, an unknown or out-of-scope
    /// flag, a flag of the wrong type, or a constant whose value would change
    /// behaviour. [`Error::Io`] when the file cannot be read.
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let p = path.as_ref();
        let text = std::fs::read_to_string(p).map_err(|e| Error::io(p, e))?;
        Self::from_toml(&text)
    }

    /// Parse TOML text already in hand.
    ///
    /// # Errors
    ///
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
                designs: r
                    .get("designs")
                    .and_then(|v| v.as_str())
                    .map(str::to_string),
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

    /// Route a `[constants]` entry that this port exposes as a FLAG onto that flag.
    ///
    /// Python's `apply_constants` rebinds a module attribute at runtime, so a
    /// config can soften `model.kissing_loop.KL_STEM_K` from the library's 5.0e4
    /// to the 3.0e3 the approved runs used. Rust reads its constants at the use
    /// site and cannot rebind them — but `build_solve_model` already takes
    /// `kl_stem_k`, whose `None` means "use the constant", so the config's intent
    /// is expressible exactly. Measured on 3HT: at 3.0e3 the 32 stem braces sum to
    /// `sum_k` 74533663.0 against 76037663.0 at 5.0e4, a difference of 32 x 47000
    /// — so the flag genuinely reaches the brace construction and this is a
    /// faithful translation rather than a value that is accepted and dropped.
    ///
    /// `KL_STEM_K` is the only such entry today. Anything else still goes through
    /// [`Config::check_constants`], which refuses a value it cannot honour.
    ///
    /// # Errors
    ///
    /// [`Error::Inconsistent`] when the config sets BOTH the constant and the
    /// corresponding flag to different values — two spellings of one setting
    /// disagreeing is a config error, not something to resolve by precedence.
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

    /// Verify every `[constants]` entry against the value compiled in.
    ///
    /// Python rebinds the module attribute and the function defaults that captured
    /// it. Rust reads its constants at the use site, so a config asking for a
    /// DIFFERENT value cannot be honoured without a recompile — and honouring it
    /// silently as a no-op is the failure mode this whole schema exists to
    /// prevent. A matching value passes; a differing one is refused by name.
    ///
    /// # Errors
    ///
    /// [`Error::Inconsistent`] for an unrecognised dotted path or a value that
    /// disagrees with the compiled constant.
    pub fn check_constants(&self) -> Result<()> {
        for (path, want) in &self.constants {
            let have = match path.as_str() {
                // Routed onto the `kl_stem_k` flag by `apply_constants_to_flags`,
                // so ANY value is honourable here — the flag reaches the brace
                // construction directly. Skipped rather than compared against the
                // compiled 5.0e4, which would refuse the approved 3.0e3.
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
    /// # Errors
    ///
    /// [`Error::Inconsistent`] when a key is unknown, out of scope, or of the
    /// wrong type. An out-of-scope key is named together with the reason, because
    /// accepting it silently is the defect `pipeline._forwarded_terms` exists to
    /// prevent.
    #[allow(clippy::too_many_lines)]
    pub fn from_toml(t: &toml::Table) -> Result<Self> {
        let mut f = Self::default();
        for (key, v) in t {
            if OUT_OF_SCOPE_FLAGS.contains(&key.as_str()) {
                return Err(Error::Inconsistent(format!(
                    "flag {key:?} is OUT OF SCOPE for this port: the term it controls is not \
                     implemented (ADOPTED_TERMS.md sec 2). Accepting it would be a silent \
                     no-op, which is the exact defect the adopted-path contract forbids"
                )));
            }
            match key.as_str() {
                "min_bp" => f.min_bp = req_usize(key, v)?,
                "k_rep" => f.k_rep = req_f64(key, v)?,
                "capsules" => f.capsules = req_bool(key, v)?,
                "kl_coaxial" => f.kl_coaxial = req_bool(key, v)?,
                "twist_term" => f.twist_term = req_bool(key, v)?,
                "kl_register" => f.kl_register = req_bool(key, v)?,
                "kl_half_rigid" => f.kl_half_rigid = req_bool(key, v)?,
                "curl_term" => f.curl_term = req_bool(key, v)?,
                "propeller_term" => f.propeller_term = req_bool(key, v)?,
                "k_diagonal_bend" => f.k_diagonal_bend = opt_f64(key, v)?,
                "crossover_natural" => f.crossover_natural = req_bool(key, v)?,
                "crossover_band" => f.crossover_band = req_bool(key, v)?,
                "k_stack_scale" => f.k_stack_scale = req_f64(key, v)?,
                "seam_braces" => f.seam_braces = req_bool(key, v)?,
                "kl_stem_braces" => f.kl_stem_braces = req_bool(key, v)?,
                "kl_fixture" => f.kl_fixture = req_bool(key, v)?,
                "kl_release_flank" => f.kl_release_flank = req_bool(key, v)?,
                "kl_bend_balance" => f.kl_bend_balance = req_bool(key, v)?,
                "bulge_pairs" => f.bulge_pairs = req_bool(key, v)?,
                "bulge_rest" => f.bulge_rest = req_bool(key, v)?,
                "crossover_rest" => f.crossover_rest = req_bool(key, v)?,
                "kl_formed_rest" => f.kl_formed_rest = req_bool(key, v)?,
                "kl_diag_scale" => f.kl_diag_scale = opt_f64(key, v)?,
                "coax_chain" => {
                    // FALSE ONLY, and refused by name at `true`. The term is not
                    // implemented; `false` is accepted because it was MEASURED
                    // byte-identical to the flag being absent (see the field docs),
                    // so accepting it is faithful rather than a silent no-op.
                    // Accepting `true` would be the `_forwarded_terms` defect.
                    if req_bool(key, v)? {
                        return Err(Error::Inconsistent(
                            "coax_chain = true is OUT OF SCOPE: the coaxial-chain term is not \
                             implemented in this port. `false` IS accepted — it was measured \
                             byte-identical to omitting the flag (edge digests, every counter, \
                             and the energy at built and both perturbed geometries) — but \
                             accepting `true` would report a term that was never built, which \
                             is the exact defect the adopted-path contract forbids. \
                             configs/coax_off.toml and dovetail.toml both set it false."
                                .into(),
                        ));
                    }
                    f.coax_chain = false;
                }
                "kl_template_source" => {
                    let s = v.as_str().ok_or_else(|| type_err(key, "a string"))?;
                    f.kl_template_source = crate::model::build::TemplateChoice::parse(s)?;
                }
                "brace_long_scale" => f.brace_long_scale = req_f64(key, v)?,
                "capsule_radius_nm" => f.capsule_radius_nm = opt_f64(key, v)?,
                "contact_mode" => {
                    let s = v.as_str().ok_or_else(|| type_err(key, "a string"))?;
                    if s != "quadratic" {
                        return Err(Error::Inconsistent(format!(
                            "contact_mode = {s:?} is out of scope; only \"quadratic\" is \
                             adopted, and the term it configures is not on the solved model \
                             at all (ADOPTED_TERMS.md sec 1.2)"
                        )));
                    }
                    f.contact_mode = s.to_string();
                }
                "crossover_scale" => f.crossover_scale = req_f64(key, v)?,
                "curl_scale" => f.curl_scale = req_f64(key, v)?,
                "kl_bend_balance_k" => f.kl_bend_balance_k = req_f64(key, v)?,
                "kl_coaxial_n_stem" => f.kl_coaxial_n_stem = req_usize(key, v)?,
                "kl_coaxial_scale" => f.kl_coaxial_scale = req_f64(key, v)?,
                "kl_fixture_k" => f.kl_fixture_k = opt_f64(key, v)?,
                "kl_half_all" => f.kl_half_all = req_bool(key, v)?,
                "kl_half_k" => f.kl_half_k = req_f64(key, v)?,
                "kl_register_scale" => f.kl_register_scale = req_f64(key, v)?,
                "kl_pose_scale" => f.kl_pose_scale = req_f64(key, v)?,
                "kl_stem_k" => f.kl_stem_k = opt_f64(key, v)?,
                "plain_maxiter" => f.plain_maxiter = req_usize(key, v)?,
                "propeller_scale" => f.propeller_scale = req_f64(key, v)?,
                "twist_scale" => f.twist_scale = req_f64(key, v)?,
                "twist_under_penalty" => f.twist_under_penalty = req_f64(key, v)?,
                "reference_dat" => {
                    f.reference_dat = Some(
                        v.as_str()
                            .ok_or_else(|| type_err(key, "a string"))?
                            .to_string(),
                    );
                }
                "reference_txt" => {
                    f.reference_txt = Some(
                        v.as_str()
                            .ok_or_else(|| type_err(key, "a string"))?
                            .to_string(),
                    );
                }
                other => {
                    return Err(Error::Inconsistent(format!(
                        "unknown flag {other:?}; it is not a parameter of build_solve_model. \
                         Python's config.resolve validates against fold's signature and raises \
                         the same way — an unknown key is a typo, never a hint"
                    )))
                }
            }
        }
        Ok(f)
    }
}

impl Flags {
    /// Render as a `[flags]` TOML table, the inverse of [`Flags::from_toml`].
    ///
    /// Added by the app-shell track so a saved run can record **the config it was
    /// solved under** and reload it through the real validated reader rather than
    /// through a second, unvalidated dialect. That matters more than it sounds:
    /// the whole point of `from_toml`'s out-of-scope rejection is that a config
    /// meaning different physics in two codebases is the failure the schema
    /// exists to prevent, and a run file with its own serialisation format would
    /// be exactly that second codebase.
    ///
    /// **Every** field is emitted, including ones equal to the default. A run
    /// file recording only the differences would silently change meaning if a
    /// default ever moved.
    #[must_use]
    #[allow(clippy::too_many_lines)]
    pub fn to_toml_table(&self) -> toml::Table {
        let mut t = toml::Table::new();
        let mut put = |k: &str, v: toml::Value| {
            t.insert(k.to_string(), v);
        };
        // `opt_f64` reads the string "none" for a `None`, so that is what a
        // `None` must render as — round-tripping through the real reader.
        let optnum = |v: Option<f64>| {
            v.map_or_else(|| toml::Value::String("none".into()), toml::Value::Float)
        };
        #[allow(clippy::cast_possible_wrap)]
        let int = |v: usize| toml::Value::Integer(v as i64);

        put("min_bp", int(self.min_bp));
        put("k_rep", toml::Value::Float(self.k_rep));
        put("capsules", toml::Value::Boolean(self.capsules));
        put("kl_coaxial", toml::Value::Boolean(self.kl_coaxial));
        put("twist_term", toml::Value::Boolean(self.twist_term));
        put("kl_register", toml::Value::Boolean(self.kl_register));
        put("kl_half_rigid", toml::Value::Boolean(self.kl_half_rigid));
        put("curl_term", toml::Value::Boolean(self.curl_term));
        put("propeller_term", toml::Value::Boolean(self.propeller_term));
        put("k_diagonal_bend", optnum(self.k_diagonal_bend));
        put(
            "crossover_natural",
            toml::Value::Boolean(self.crossover_natural),
        );
        put("crossover_band", toml::Value::Boolean(self.crossover_band));
        put("k_stack_scale", toml::Value::Float(self.k_stack_scale));
        put("seam_braces", toml::Value::Boolean(self.seam_braces));
        put("kl_stem_braces", toml::Value::Boolean(self.kl_stem_braces));
        put("kl_fixture", toml::Value::Boolean(self.kl_fixture));
        put(
            "kl_release_flank",
            toml::Value::Boolean(self.kl_release_flank),
        );
        put(
            "kl_bend_balance",
            toml::Value::Boolean(self.kl_bend_balance),
        );
        put("bulge_pairs", toml::Value::Boolean(self.bulge_pairs));
        put("bulge_rest", toml::Value::Boolean(self.bulge_rest));
        put("crossover_rest", toml::Value::Boolean(self.crossover_rest));
        put("kl_formed_rest", toml::Value::Boolean(self.kl_formed_rest));
        put("kl_diag_scale", optnum(self.kl_diag_scale));
        put("coax_chain", toml::Value::Boolean(self.coax_chain));
        put(
            "kl_template_source",
            toml::Value::String(self.kl_template_source.as_str().to_string()),
        );
        put(
            "brace_long_scale",
            toml::Value::Float(self.brace_long_scale),
        );
        put("capsule_radius_nm", optnum(self.capsule_radius_nm));
        put(
            "contact_mode",
            toml::Value::String(self.contact_mode.clone()),
        );
        put("crossover_scale", toml::Value::Float(self.crossover_scale));
        put("curl_scale", toml::Value::Float(self.curl_scale));
        put(
            "kl_bend_balance_k",
            toml::Value::Float(self.kl_bend_balance_k),
        );
        put("kl_coaxial_n_stem", int(self.kl_coaxial_n_stem));
        put(
            "kl_coaxial_scale",
            toml::Value::Float(self.kl_coaxial_scale),
        );
        put("kl_fixture_k", optnum(self.kl_fixture_k));
        put("kl_half_all", toml::Value::Boolean(self.kl_half_all));
        put("kl_half_k", toml::Value::Float(self.kl_half_k));
        put(
            "kl_register_scale",
            toml::Value::Float(self.kl_register_scale),
        );
        put("kl_pose_scale", toml::Value::Float(self.kl_pose_scale));
        put("kl_stem_k", optnum(self.kl_stem_k));
        put("plain_maxiter", int(self.plain_maxiter));
        put("propeller_scale", toml::Value::Float(self.propeller_scale));
        put("twist_scale", toml::Value::Float(self.twist_scale));
        put(
            "twist_under_penalty",
            toml::Value::Float(self.twist_under_penalty),
        );
        if let Some(s) = &self.reference_dat {
            put("reference_dat", toml::Value::String(s.clone()));
        }
        if let Some(s) = &self.reference_txt {
            put("reference_txt", toml::Value::String(s.clone()));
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

fn req_usize(key: &str, v: &toml::Value) -> Result<usize> {
    let i = v.as_integer().ok_or_else(|| type_err(key, "an integer"))?;
    usize::try_from(i).map_err(|_| type_err(key, "a non-negative integer"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The shipped `configs/adopted.toml`, byte for byte in the parts that matter.
    const ADOPTED: &str = r#"
[run]
designs = "/somewhere/designs.py"
out     = "runs/adopted"
trials  = 1
workers = 1

[flags]
kl_register       = true
kl_fixture        = true
kl_release_flank  = true
kl_bend_balance   = true
kl_bend_balance_k = 8.0e4

curl_term        = true
curl_scale       = 0.5
propeller_term   = true
propeller_scale  = 0.25
k_diagonal_bend  = 459.5

[constants]
"solve.curl.MIN_AXIS_BP" = 8
"#;

    #[test]
    fn the_adopted_config_parses_to_the_adopted_effective_values() {
        let c = Config::from_toml(ADOPTED).expect("adopted.toml parses");
        // From the file.
        assert!(c.flags.kl_release_flank, "adopted.toml turns this ON");
        assert_eq!(c.flags.curl_scale, 0.5);
        assert_eq!(c.flags.propeller_scale, 0.25);
        assert_eq!(c.flags.k_diagonal_bend, Some(459.5));
        assert_eq!(c.flags.kl_bend_balance_k, 8.0e4);
        // From the defaults, per ADOPTED_TERMS sec 1.1 — `fold` wins on both.
        assert_eq!(c.flags.k_rep, 6000.0);
        assert!((c.flags.k_stack_scale - 1.0 / 30.0).abs() < 1e-15);
        // Code defaults.
        assert_eq!(c.flags.min_bp, 6);
        assert_eq!(c.flags.plain_maxiter, 400_000);
        assert_eq!(c.flags.crossover_scale, 8.0);
        assert_eq!(c.flags.kl_coaxial_scale, 6.0);
        assert_eq!(c.run.trials, Some(1));
    }

    #[test]
    fn an_out_of_scope_flag_is_a_hard_error_and_not_a_silent_no_op() {
        let e = Config::from_toml("[flags]\ndovetail_braces = true\n").unwrap_err();
        let m = e.to_string();
        assert!(m.contains("dovetail_braces"), "{m}");
        assert!(m.contains("OUT OF SCOPE"), "{m}");
        // Turning it OFF is refused too: a config that names the flag at all is
        // written against a codebase that has the term, and accepting the
        // false-valued form would make the schemas quietly asymmetric.
        assert!(Config::from_toml("[flags]\nkl_seam = false\n").is_err());
    }

    #[test]
    fn every_out_of_scope_flag_is_rejected_by_name() {
        for f in OUT_OF_SCOPE_FLAGS {
            let toml = format!("[flags]\n{f} = false\n");
            let e = Config::from_toml(&toml).unwrap_err().to_string();
            assert!(e.contains(f), "flag {f} was not rejected by name: {e}");
        }
        assert_eq!(
            OUT_OF_SCOPE_FLAGS.len(),
            45,
            "the contract counts 45 after Phase 8"
        );
    }

    #[test]
    fn coax_chain_is_accepted_only_as_false() {
        // The asymmetry `kl_seam` does NOT get, and the reason is a measurement
        // rather than a preference. `coax_chain = false` was measured
        // byte-identical to omitting the flag — edge digests, every `_n_*`
        // counter, and the energy at built and both perturbed geometries agreed
        // exactly on 6HBC_prog (E 2465917.7670658724) and origami_plus2
        // (E 577343.4256971036) — so accepting it builds exactly the model the
        // config describes. That makes coax_off.toml and dovetail.toml loadable
        // without implementing a term neither of them switches on.
        let c = Config::from_toml("[flags]\ncoax_chain = false\n").expect("false is accepted");
        assert!(!c.flags.coax_chain);
        // `true` is refused BY NAME, because the term genuinely is not here and
        // reporting a term that was never built is the defect the contract exists
        // to prevent.
        let e = Config::from_toml("[flags]\ncoax_chain = true\n")
            .unwrap_err()
            .to_string();
        assert!(e.contains("coax_chain"), "{e}");
        assert!(e.contains("OUT OF SCOPE"), "{e}");
    }

    #[test]
    fn the_kl_stem_k_constant_is_routed_onto_the_flag() {
        // coax_off.toml and dovetail.toml both soften the stem braces through
        // `[constants]`, which Python implements as a runtime module rebind. Rust
        // reads constants at the use site, so the value is routed onto the
        // `kl_stem_k` flag instead — which `build_solve_model` already honours.
        let c = Config::from_toml("[constants]\n\"model.kissing_loop.KL_STEM_K\" = 3.0e3\n")
            .expect("the approved 3.0e3 must load");
        assert_eq!(c.flags.kl_stem_k, Some(3.0e3));
        // Two spellings of one setting that disagree is a config error, not
        // something to resolve by precedence.
        let e = Config::from_toml(
            "[flags]\nkl_stem_k = 5.0e4\n\
             [constants]\n\"model.kissing_loop.KL_STEM_K\" = 3.0e3\n",
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("disagree"), "{e}");
        // Agreeing spellings are fine.
        assert!(Config::from_toml(
            "[flags]\nkl_stem_k = 3.0e3\n\
             [constants]\n\"model.kissing_loop.KL_STEM_K\" = 3.0e3\n",
        )
        .is_ok());
    }

    #[test]
    fn an_unknown_section_or_key_is_a_typo_and_raises() {
        assert!(Config::from_toml("[flagz]\n").is_err());
        assert!(Config::from_toml("[flags]\nkl_registr = true\n").is_err());
    }

    #[test]
    fn a_constant_that_agrees_passes_and_one_that_would_change_behaviour_raises() {
        assert!(Config::from_toml("[constants]\n\"solve.curl.MIN_AXIS_BP\" = 8\n").is_ok());
        let e = Config::from_toml("[constants]\n\"solve.curl.MIN_AXIS_BP\" = 12\n")
            .unwrap_err()
            .to_string();
        assert!(e.contains("silently not take effect"), "{e}");
        assert!(Config::from_toml("[constants]\n\"solve.curl.NO_SUCH\" = 1\n").is_err());
    }

    #[test]
    fn the_in_scope_flag_count_matches_the_contract() {
        // Phase 8: 41 in scope + 48 out = 89 became 45 in scope + 45 out = 90.
        //
        // The total GREW BY ONE, and that is not an accounting slip:
        // `kl_template_source` is a `build_case` argument, so it was never in the
        // out-of-scope flag list to be moved off — it is a new key in the schema.
        // The other three (`kl_formed_rest`, `kl_diag_scale`, `coax_chain`) moved
        // from out to in, which is net-zero on the total.
        let n_in = 45;
        assert_eq!(n_in + OUT_OF_SCOPE_FLAGS.len(), 90);
    }

    #[test]
    fn flags_round_trip_through_the_real_reader() {
        // The run file records config as TOML and reloads it through
        // `from_toml`, so this is the guarantee that a reloaded run has the
        // physics it was solved under — not a near-copy.
        for f in [Flags::default(), Flags::adopted()] {
            let back = Flags::from_toml(&f.to_toml_table()).expect("re-parses");
            assert_eq!(f, back, "a flag did not survive the round trip");
        }
    }

    #[test]
    fn a_none_valued_flag_round_trips_as_none_not_as_a_number() {
        // `k_diagonal_bend: None` and `Some(459.5)` are different physics: the
        // first leaves the builder's emitted value alone, the second rescales.
        // Rendering `None` as 0.0 would be a silent third behaviour.
        let f = Flags {
            k_diagonal_bend: None,
            kl_stem_k: None,
            ..Flags::adopted()
        };
        let back = Flags::from_toml(&f.to_toml_table()).expect("re-parses");
        assert_eq!(back.k_diagonal_bend, None);
        assert_eq!(back.kl_stem_k, None);
    }

    #[test]
    fn every_in_scope_flag_appears_in_the_rendered_table() {
        // A field added to `Flags` but forgotten in `to_toml_table` would make
        // saved runs silently drop it. The two optional path fields are absent
        // when None, so they are excluded from the count.
        let t = Flags::adopted().to_toml_table();
        assert_eq!(
            t.len(),
            43,
            "rendered {} keys; 43 in-scope flags render unconditionally \
             (45 minus the two reference paths, which are None here)",
            t.len()
        );
        let f = Flags {
            reference_dat: Some("a.dat".into()),
            reference_txt: Some("a.txt".into()),
            ..Flags::adopted()
        };
        assert_eq!(f.to_toml_table().len(), 45);
    }
}
