//! Kissing-loop geometry, templates and cage builders.
//!
//! Ported from Python `model/kissing_loop.py` (1493 lines, the largest single
//! module in scope). Owned by the **KL terms** track.
//!
//! # What a kissing loop is, mechanically
//!
//! Two hairpin loops pair **antiparallel** — `fwd[0]` with `rev[last]` — across an
//! interface. The whole point of the relaxation is closing that interface without
//! tearing the rest of the structure, and the machinery here is what expresses
//! "closed" to the solver.
//!
//! # The 16-constraint template, and why 6 rungs are not enough
//!
//! [`kl_template`] lifts **16** distance constraints off a formed loop: 6 rungs,
//! then 5 + 5 diagonals. A base pair held by a single distance edge has exactly
//! **zero** torsional and bending rigidity, so six rungs alone leave the halves'
//! relative twist a free mode — the loop then closes on distance in an arbitrary
//! phase. Measured on the `plus2` fixture (uniformly open at 2.3-2.7 nm): the full
//! template closes it at 0.1 deg of twist error, rungs-only at 82.5 deg.
//!
//! **The two diagonal families DIFFER, and that asymmetry is what encodes
//! handedness.** On `origami_base` the coarse lift gives diagA ~1.270 nm against
//! diagB ~0.834 nm — an asymmetry of 0.436 nm. Emitting one symmetric family
//! would give a template with no chirality at all.
//!
//! # Two rules that cost the Python repo real time
//!
//! 1. KL connectivity is read from the `.txt` `Pseudoknots info:` block, never
//!    from geometry — and the pairing is antiparallel. A parallel pairing gives a
//!    plausible mean distance on an open loop and surfaces only later as a
//!    scrambled twist profile.
//! 2. **An open KL must not carry stack edges.** Its rungs and diagonals would
//!    rest at the splayed as-built length and cement it open. That is `build_case`'s
//!    `skip_pairs`, and it took one nanopore case from 645.63 to 0.0136.
//!
//! # Underwound by construction — expected, not a defect
//!
//! The coarse template is lifted from a formed loop in the design's own *layout*,
//! and that loop is underwound: 19.1 deg/bp at built, 22-24 after folding, against
//! 28-30 in the deposits. So a design whose rungs all close at 10.03 A can still
//! read 17.1-17.3 deg of twist error against `kl_formed`'s 5 deg tolerance, which
//! is why 5HTA reports 0/4 and 6HBC_prog 0/5 at the adopted settings. Reproducing
//! that is parity. See PORT_LOG.md for the per-loop tables.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use crate::error::{Error, Result};
use crate::geom::{sub, Positions, Vec3};
use crate::io::pyfurnace_pk::KissingLoop;
use crate::model::build::{Strand, TemplateEntry};
use crate::solve::elastic::{ElasticModel, MaxDev};
use crate::units::{KL_TARGET_NM, K_KL_PHYSICAL};

/// Cumulative twist profile of a correctly formed 6-bp KL, degrees.
///
/// Python: `KL_REFERENCE_TWIST_DEG`. Matches the 3HT control construct.
///
/// **Must be measured with [`kl_geometry`]'s fourth return** — the *unsigned*
/// angle of each rung to rung 1, in that same coordinate. The unsigned `arccos`
/// saturates at 180 deg, so it cannot distinguish +170 from -170; any change to
/// this constant has to use the same convention or the comparison is meaningless.
pub const KL_REFERENCE_TWIST_DEG: [f64; 6] = [0.0, 31.5, 62.8, 93.5, 122.5, 145.0];

/// Phase gate tolerance, nm. Python: `PHASE_LOCK_TOL_NM`.
///
/// An open loop gets **rungs only** until they are satisfied within this
/// tolerance; the diagonals lock relative rotation (phase) between the halves and
/// must not engage before the halves have met.
pub const PHASE_LOCK_TOL_NM: f64 = 0.15;

/// Rung-distance spread above which a loop is HINGED. Python: `HINGE_SPREAD_NM`.
///
/// The gate fires on a **hinge, not on openness**. A uniformly open loop still
/// NEEDS its diagonals (see the module docs' plus2 measurement); a hinged loop —
/// closed at one end, splayed at the other — has diagonals encoding the phase of
/// the geometry it is stuck in, so imposing them prevents closure. Spread
/// separates the two cases with a 3.8x margin (0.36 nm uniform vs 1.36 nm hinged);
/// openness does not separate them at all.
pub const HINGE_SPREAD_NM: f64 = 0.70;

/// Unused in the Python source, kept because the source keeps it.
///
/// Python: `KL_FORMED_MAX_NM`. The solver threshold
/// (`CLOSED_FACTOR * KL_TARGET_NM` = 1.636 nm) and the exporter threshold
/// (1.500 nm) answer opposite questions and must stay separate, not be unified on
/// this value.
pub const KL_FORMED_MAX_NM: f64 = 1.15;

/// Stiffness of KL-to-stem interface braces, pN/nm. Python: `KL_STEM_K`.
///
/// The library value, and the one the adopted path uses. Calibrated to match the
/// rigidity of a continuous A-form helix rather than "as stiff as possible": at
/// `K_STACK` (3.0e5) the interface would be ~11x stiffer than the helix interior.
///
/// **`scripts/series_revised.py` applies 3.0e3 as a runner default when no config
/// sets it — a 16.7x difference the script's own comment calls "a hardcoded
/// override that silently beat every config".** The port takes 5.0e4 because that
/// is what `fold(route="plain")` under `adopted.toml` uses; see ADOPTED_TERMS.md
/// sec 4.4 for what the runner default does to 6HBC_prog's formed count.
pub const KL_STEM_K: f64 = 5.0e4;

/// Stem base pairs braced back from the interface. Python: `KL_STEM_DEPTH`.
///
/// Two is enough to fix the relative orientation of the two duplexes; one pair
/// leaves the KL free to pivot about the single braced step.
pub const KL_STEM_DEPTH: usize = 2;

/// Brace length above which `long_scale` applies, nm. Python: `LONG_BRACE_NM`.
pub const LONG_BRACE_NM: f64 = 1.5;

/// Energy an open-loop brace may store in the AS-BUILT geometry, pN·nm.
///
/// Python: `OPEN_BRACE_E_CAP`. 4.28 pN·nm is 1 kT; a brace storing more than a
/// few kT before the solve starts has changed the input structure, which is not
/// what a restraint is for.
pub const OPEN_BRACE_E_CAP: f64 = 12.0;

/// Deviation from `KL_TARGET_NM` above which `add_kl_stem_braces` stops trusting
/// a loop's OWN geometry for brace rest lengths. Python: `_SELF_REST_TOL_NM`.
///
/// Deliberately equal to [`PHASE_LOCK_TOL_NM`] — the same tolerance the phase
/// constraints use for "this pair is formed". This replaced a `2.0 * KL_TARGET_NM`
/// bar that only caught loops far apart; a *modestly* wide loop is the worse case,
/// since it passed the old bar and got braces resting on its own splayed geometry,
/// welding the interface open at zero stored energy.
pub const SELF_REST_TOL_NM: f64 = PHASE_LOCK_TOL_NM;

/// Separation at which two unpaired nucleotides facing each other across a helix
/// are treated as a non-canonical PAIR, nm. Python: `NONCANONICAL_PAIR_TOL_NM`.
pub const NONCANONICAL_PAIR_TOL_NM: f64 = 0.12;

/// Stiffness for the intra-half braces of [`add_kl_half_rigid`], pN/nm.
///
/// Python: `KL_HALF_K`. **Numerically equal to [`KL_STEM_K`]**, and the Python
/// source carries an explicit warning that code identifying brace families by
/// stiffness alone conflates the two — a Python test broke exactly that way. This
/// port selects on the returned edge block, never on `k`.
///
/// 5.0e4 rather than 1e4 because the five-design sweep is **not monotone**:
/// `multilayer_AB_system` gets worse from 1e3 to 1e4 (internal residual 1.02 ->
/// 1.79 A) before recovering at 5e4. A partially-stiff half is the bad case —
/// stiff enough to resist the pose restraint, not stiff enough to hold its shape.
pub const KL_HALF_K: f64 = 5.0e4;

/// Accepted KL half lengths, nt. Python: `HALF_NT_ACCEPTED`.
///
/// 9 nt (branched bKL half, both KL180 halves) or 6 nt (plain bKL half). Solver
/// code must **not** filter out the 6-nt halves — both are valid.
pub const HALF_NT_ACCEPTED: [usize; 2] = [6, 9];

/// Terminal base pairs of the abutting stem that a KL unit is welded to.
///
/// Python: `KL_FIXTURE_TERMINAL_BP`. Two is the minimum that fixes all six
/// relative degrees of freedom with margin — one base pair gives a hinge line
/// through its two nucleotides, so the unit can still rotate about it. Three was
/// measured and adds nothing.
pub const KL_FIXTURE_TERMINAL_BP: usize = 2;

/// Stiffness of the fixture welds, pN/nm. Python: `KL_FIXTURE_K`.
///
/// **The value is deliberately off-round.** The pipeline rescales edge families by
/// *matching stiffness* (`isclose(k, K_STACK, rtol=0.02)` or `K_DIAGONAL_BEND`),
/// so setting this equal to `K_STACK` (3.0e5) caused silent rescaling to 1e4 with
/// no error raised. Any replacement must stay outside the 2% match window of both.
pub const KL_FIXTURE_K: f64 = 4.8e4;

/// Bulge backbone rest length, short step, nm. Python: `BULGE_REST_SHORT_NM`.
pub const BULGE_REST_SHORT_NM: f64 = 0.700;
/// Bulge backbone rest length, long step, nm. Python: `BULGE_REST_LONG_NM`.
pub const BULGE_REST_LONG_NM: f64 = 0.830;
/// Only steps longer than this are corrected, nm. Python: `BULGE_REST_MIN_NM`.
///
/// Above the reference duplex's 0.557 nm stacked step, far below the 0.861 nm the
/// exporter produces at bulges — so a design that spaces its bulge correctly is
/// not perturbed.
pub const BULGE_REST_MIN_NM: f64 = 0.60;

/// KL library rung separation from the 3HT control, nm. Python: `KL_CONTROL_RUNG_NM`.
pub const KL_CONTROL_RUNG_NM: f64 = 1.02216;
/// KL library axial rise from the 3HT control, nm. Python: `KL_CONTROL_RISE_NM`.
pub const KL_CONTROL_RISE_NM: f64 = 0.27999;
/// KL library offset from the stem axis, nm. Python: `KL_CONTROL_OFFSET_NM`.
pub const KL_CONTROL_OFFSET_NM: f64 = 0.58235;

/// Deposited KL rung distance, nm. Python: `KL_DEPOSITED_RUNG_NM`.
pub const KL_DEPOSITED_RUNG_NM: f64 = 1.058;
/// Deposited KL diagonal A, nm. Python: `KL_DEPOSITED_DIAG_A_NM`.
pub const KL_DEPOSITED_DIAG_A_NM: f64 = 1.369;
/// Deposited KL diagonal B, nm. Python: `KL_DEPOSITED_DIAG_B_NM`.
pub const KL_DEPOSITED_DIAG_B_NM: f64 = 0.790;

/// Rung separation of the BAKED 3HT motif, nm. **The built-in default template.**
///
/// # Provenance — measured, at full `f64` precision
///
/// `kl_template` applied to either closed kissing loop of `Pyfurnace_revised/3HT`
/// (keys `0_1` and `0_2`, both of which measure closed by the max-rung-gap test).
/// The two loops agree to **1.33e-15 nm** — about six ULPs at this magnitude —
/// which is round-off in `norm`, not a geometric difference. Neither loop is
/// internally uniform either: within `0_1` the six rungs span three distinct bit
/// patterns over a 4.4e-16 nm range. So the motif is ONE value per family, and the
/// residual spread is recorded rather than implied away. See [`kl_template_3ht`]
/// for what that means for a parity test.
///
/// **Which entry each constant is:** the rung is `0_1` entry 0 (hex
/// `3ff05ac471b4784b`); the two diagonals are `0_1`'s **k=2** occurrence, entries
/// 10 and 11 (hex `3ff448fd606ffc63` and `3feaa5099b17f4d2`), not the k=0 pair.
/// Stated because "one value per family" does not say which, and every entry in a
/// family is a different bit pattern — a reader checking the constants against a
/// dump would otherwise look at the wrong row. Any entry would have served; these
/// are the ones embedded, and they sit inside the sub-1e-15 nm band above.
///
/// # This is NOT `KL_TARGET_NM`
///
/// [`crate::units::KL_TARGET_NM`] is 1.0222 — this constant rounded to five
/// significant figures. They differ by 4.0e-5 nm, which is 1.80e11 ULPs of
/// bit-pattern distance — eleven orders of magnitude more separation than the
/// six-ULP spread within the motif itself. The two are never interchangeable:
/// `KL_TARGET_NM` is the formed-test target, this is a rest length the solver
/// pulls towards.
pub const KL_3HT_RUNG_NM: f64 = 1.022_160_000_000_002;
/// Diagonal A (`(i,k)-(j,k+1)`) of the baked 3HT motif, nm.
///
/// Provenance as [`KL_3HT_RUNG_NM`]. This family is the LONGER of the two; the
/// A/B asymmetry is the handedness, and coarse's 0.435 nm of it against the
/// deposits' 0.579 is what [`KL_TWIST_PER_STEP_MODEL_DEG`] quantifies.
pub const KL_3HT_DIAG_A_NM: f64 = 1.267_819_763_859_528_5;
/// Diagonal B (`(i,k+1)-(j,k)`) of the baked 3HT motif, nm.
///
/// Provenance as [`KL_3HT_RUNG_NM`]. The SHORTER family — see
/// [`KL_3HT_DIAG_A_NM`] on why the difference is not noise.
pub const KL_3HT_DIAG_B_NM: f64 = 0.832_646_181_981_227_2;

/// INTRA-half separations along one loop half, nm, indexed by step `d`.
///
/// Python: `KL_DEPOSITED_INTRA_NM`, a dict `{1: ..., 5: ...}`. Pooled
/// deposited-structure means over 9 loops in 7ptl/7ptk/7ptq. Kept as an array
/// indexed from `d = 1` because Python iterates it in `sorted(...)` order, and
/// that order decides the append order of [`kl_template_intra`]'s entries — which
/// decides float summation.
///
/// **Units are nm, not Angstrom/10.** Python records why: a genuine half-length
/// compression must read NEGATIVE, and the wrong unit inverts that sign.
pub const KL_DEPOSITED_INTRA_NM: [(usize, f64); 5] = [
    (1, 0.5511),
    (2, 1.0628),
    (3, 1.5078),
    (4, 1.8629),
    (5, 2.1019),
];

/// Twist per step in the deposits, degrees. Python: `KL_TWIST_PER_STEP_DEPOSITED_DEG`.
pub const KL_TWIST_PER_STEP_DEPOSITED_DEG: f64 = 29.0;
/// Twist per step in the coarse model, degrees. Python: `KL_TWIST_PER_STEP_MODEL_DEG`.
///
/// The gap against [`KL_TWIST_PER_STEP_DEPOSITED_DEG`] is why the coarse template
/// "cannot ask for the right twist however hard it is pulled".
pub const KL_TWIST_PER_STEP_MODEL_DEG: f64 = 22.5;

/// Why `K_KL_PHYSICAL` is documented as 30 pN/nm while the live constant is 3.0e4.
///
/// Python: `stiffness_note()`, returned verbatim as its own docstring. The two
/// readings are recorded side by side in `units::K_KL_PHYSICAL` /
/// `units::K_KL_ENERGY_DERIVED`; the port takes the live 3.0e4 because that is the
/// parity target. See PORT_LOG.md — this is a flagged upstream inconsistency, not
/// ours to resolve.
#[must_use]
pub fn stiffness_note() -> &'static str {
    "A kissing loop is a handful of hydrogen bonds. Setting its spring constant \
     to the base-pair value (3e4 pN/nm, more than ten times the backbone's \
     2.6e3) makes it pull with force ~ k * gap; at a 2.5 nm gap that is ~74000 \
     pN, stiffer than a covalent bond. Nothing in the network resists it, so \
     instead of the arms bending, the nearest short stem telescopes: measured \
     rise went from 0.281 to 0.368 nm/bp (+31%) on the two 7-bp stems flanking \
     the KL. Deriving k from the annotated free energy (-8.5 kcal/mol over a \
     ~0.3 nm bond range) gives ~1300 pN/nm, which is an upper bound. A sweep \
     over 300 / 100 / 30 / 10 pN/nm closed the KL to 10.22 A at every value, \
     but only 30 and below left the flanking stems at their A-form rise. \
     Hence 30."
}

// ─── templates ──────────────────────────────────────────────────────────────

/// Lift the full intra-KL geometry from a design where the KL is formed.
///
/// Python: `kl_template`. Returns **16** entries for a 6-bp KL: `n` rungs, then
/// the two diagonal families interleaved (`(i,k)-(j,k+1)` then `(i,k+1)-(j,k)`,
/// for each `k`). Order matters — floating-point summation is not associative, so
/// a permuted list will not reproduce a total bit-for-bit.
///
/// Each entry is `(strand, offset)` pairs plus a rest length, so the template is
/// index-free and maps onto any design via [`apply_template`].
///
/// `kl_ref` must be the **antiparallel** pair list (`fwd[0]` with `rev[last]`) —
/// take it from [`KissingLoop::pairs`], never from a distance search.
///
/// A template must not be lifted from an OPEN KL: its register is undefined.
/// That gate lives in the caller (`build_case`), as it does in Python.
#[must_use]
pub fn kl_template(pos_ref: &Positions, kl_ref: &[(usize, usize)]) -> Vec<TemplateEntry> {
    let n = kl_ref.len();
    let mut t = Vec::with_capacity(if n == 0 { 0 } else { n + 2 * (n - 1) });
    for k in 0..n {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k),
            rest_nm: pos_ref.dist(kl_ref[k].0, kl_ref[k].1),
        });
    }
    for k in 0..n.saturating_sub(1) {
        // diagonal family A: (i,k) -> (j,k+1)
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k + 1),
            rest_nm: pos_ref.dist(kl_ref[k].0, kl_ref[k + 1].1),
        });
        // diagonal family B: (i,k+1) -> (j,k). DIFFERENT length from A — that
        // asymmetry is the handedness.
        t.push(TemplateEntry {
            a: (Strand::I, k + 1),
            b: (Strand::J, k),
            rest_nm: pos_ref.dist(kl_ref[k + 1].0, kl_ref[k].1),
        });
    }
    t
}

/// A template from deposited-structure geometry rather than a coarse lift.
///
/// Python: `kl_template_deposited`. Same shape and slot vocabulary as
/// [`kl_template`], so [`apply_template`] maps it unchanged. Selected via
/// [`crate::model::build::TemplateChoice::Deposited`]; the constants it uses are
/// the ones that quantify the coarse template's underwinding — coarse gives
/// diagA/diagB asymmetry 0.164 nm, deposited 0.579 nm.
///
/// # Index-free, which is the point
///
/// Every entry is a `(strand, offset)` slot pair and a rest length, with no
/// design index anywhere — so this template **applies to any design without
/// needing a formed loop anywhere in it**. The designs that most need a template
/// are exactly the ones with no closed loop, which is why this is the route that
/// makes a reference design unnecessary. Handedness is a separate matter: see
/// [`crate::model::build::TemplateChoice`].
#[must_use]
pub fn kl_template_deposited(n_bp: usize) -> Vec<TemplateEntry> {
    let mut t = Vec::new();
    for k in 0..n_bp {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k),
            rest_nm: KL_DEPOSITED_RUNG_NM,
        });
    }
    for k in 0..n_bp.saturating_sub(1) {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k + 1),
            rest_nm: KL_DEPOSITED_DIAG_A_NM,
        });
        t.push(TemplateEntry {
            a: (Strand::I, k + 1),
            b: (Strand::J, k),
            rest_nm: KL_DEPOSITED_DIAG_B_NM,
        });
    }
    t
}

/// The BAKED 3HT motif as a template — the built-in default, needing no design.
///
/// Same shape, slot vocabulary and entry ORDER as [`kl_template`], so
/// [`apply_template`] maps it unchanged and a total summed over it associates the
/// same way: `n_bp` rungs, then the two diagonal families interleaved A,B,A,B per
/// `k`. For `n_bp = 6` that is 16 entries.
///
/// # What this is for
///
/// A design with no closed kissing loop of its own had two options before this
/// existed: borrow a coarse template from a sibling reference design, or switch to
/// the deposited family — and the deposited family measured **0 of 5** on the
/// approved recipe. So the coarse route was the only good one, and it demanded a
/// reference design the user had to supply on every run. This removes that demand:
/// the 3HT motif is baked in as the terminal fallback, so `--reference` becomes an
/// override rather than a requirement. It is the motif until a better one is
/// provided.
///
/// # Precedence — this must stay LAST
///
/// A design's OWN closed loop keeps priority over this, and that is measured, not
/// stylistic: five registry designs have their own closed loop whose motif differs
/// from 3HT's by up to 3.425e-03 nm (`Box_straight_lids`), 3.044e-03 nm
/// (`Nanopore_8H_bKL`, a parity fixture) and 2.242e-03 nm (`origami_base`, which
/// is `origami_plus2`'s recorded reference). If this displaced a design's own
/// loop, all five would silently change their numbers.
/// `model::build::build_case` therefore ranks it below both an explicit reference
/// and a self-sourced loop, and `tests/phase9_baked_motif.rs` pins that ordering.
///
/// # Not bit-identical to `kl_template`, and the reason is arithmetic
///
/// A parity test cannot assert bitwise equality against a live lift. The 16 rest
/// lengths `kl_template` returns on 3HT's `0_1` are not all equal within a family
/// — the six rungs span three bit patterns across 4.4e-16 nm — because each comes
/// from its own `norm` over different coordinates. This builder emits ONE value per
/// family. The right assertion is therefore agreement to a few ULPs (the test uses
/// 4e-15 nm, three times the observed 1.33e-15 worst case), and the entry ORDER
/// and the slot pairs bitwise.
#[must_use]
pub fn kl_template_3ht(n_bp: usize) -> Vec<TemplateEntry> {
    let mut t = Vec::with_capacity(if n_bp == 0 { 0 } else { n_bp + 2 * (n_bp - 1) });
    for k in 0..n_bp {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k),
            rest_nm: KL_3HT_RUNG_NM,
        });
    }
    for k in 0..n_bp.saturating_sub(1) {
        t.push(TemplateEntry {
            a: (Strand::I, k),
            b: (Strand::J, k + 1),
            rest_nm: KL_3HT_DIAG_A_NM,
        });
        t.push(TemplateEntry {
            a: (Strand::I, k + 1),
            b: (Strand::J, k),
            rest_nm: KL_3HT_DIAG_B_NM,
        });
    }
    t
}

/// A template with INTRA-half entries added, so each half's own length is pinned.
///
/// Python: `kl_template_intra`. `base` is the cross-half template the intra-half
/// entries are appended to; `None` means [`kl_template_deposited`], matching
/// Python's default argument. Passing a coarse base adds the intra-half restraints
/// **without** also changing the cross-half targets, which is what separates the
/// two effects — that is `coarse+intra`.
///
/// # Why the intra-half entries are needed at all
///
/// [`kl_template`] and [`kl_template_deposited`] carry only CROSS-half distances.
/// Those pin the two halves relative to each other while leaving each half free to
/// compress along its own axis, and it does: Python measures intra-half distances
/// at 10.93 A against 11.61 deposited, which pushes the two half centroids apart
/// (7.61 against 6.4 A) while every cross-half rest stays satisfied to 0.006 A.
/// **That is why raising `k_kl` cannot close such a loop** — the cross-half
/// restraints are already met.
///
/// # Append order is load-bearing
///
/// Python iterates `for tag in ("i", "j")`, then `sorted(KL_DEPOSITED_INTRA_NM)`,
/// then `range(n_bp - d)`. Float summation is not associative, so a permuted list
/// does not reproduce a total bit for bit. That loop nesting is reproduced exactly.
#[must_use]
pub fn kl_template_intra(n_bp: usize, base: Option<&[TemplateEntry]>) -> Vec<TemplateEntry> {
    let mut t: Vec<TemplateEntry> = match base {
        Some(b) => b.to_vec(),
        None => kl_template_deposited(n_bp),
    };
    for tag in [Strand::I, Strand::J] {
        // `KL_DEPOSITED_INTRA_NM` is already in ascending `d` order, which is
        // Python's `sorted(...)`.
        for &(d, rest) in &KL_DEPOSITED_INTRA_NM {
            for k in 0..n_bp.saturating_sub(d) {
                t.push(TemplateEntry {
                    a: (tag, k),
                    b: (tag, k + d),
                    rest_nm: rest,
                });
            }
        }
    }
    t
}

/// The first `n_bp` base pairs of a template, as a template.
///
/// Python: `truncate_template`. A kissing loop is a short helix, so the leading
/// sub-helix of a longer one is a valid geometry for a shorter loop: keeping only
/// the constraints whose endpoints both fall inside the first `n_bp` steps
/// preserves every rung and every diagonal a loop of that length can carry.
///
/// Needed because a design may declare loops of more than one length while a
/// template can only be lifted from whichever lengths happen to be closed.
///
/// # Errors
///
/// [`Error::Inconsistent`] when no constraint survives, matching Python's
/// `ValueError`.
pub fn truncate_template(template: &[TemplateEntry], n_bp: usize) -> Result<Vec<TemplateEntry>> {
    let out: Vec<TemplateEntry> = template
        .iter()
        .copied()
        .filter(|t| t.a.1.max(t.b.1) < n_bp)
        .collect();
    if out.is_empty() {
        return Err(Error::Inconsistent(format!(
            "no template constraints survive truncation to {n_bp} bp"
        )));
    }
    Ok(out)
}

/// Separate a template into `(rungs, diagonals)`, both in template order.
///
/// Python: `split_template`. A rung joins the SAME base-pair index on the two
/// strands; a diagonal joins different indices.
#[must_use]
pub fn split_template(template: &[TemplateEntry]) -> (Vec<TemplateEntry>, Vec<TemplateEntry>) {
    let rungs = template
        .iter()
        .copied()
        .filter(|t| t.a.1 == t.b.1)
        .collect();
    let diags = template
        .iter()
        .copied()
        .filter(|t| t.a.1 != t.b.1)
        .collect();
    (rungs, diags)
}

/// How many base pairs a template spans. Python: the inline
/// `1 + max(max(ka, kb) ...)`.
#[must_use]
pub fn template_span(template: &[TemplateEntry]) -> usize {
    template
        .iter()
        .map(|t| t.a.1.max(t.b.1))
        .max()
        .map_or(0, |m| m + 1)
}

/// Resolve one template site to a nucleotide index.
#[inline]
fn site(kl: &[(usize, usize)], s: Strand, k: usize) -> usize {
    match s {
        Strand::I => kl[k].0,
        Strand::J => kl[k].1,
    }
}

/// One edge produced by [`apply_template`] or a cage builder.
///
/// A tuple rather than an append onto a model, so the caller controls order —
/// see [`append_edges`], which is what keeps all four per-edge arrays in step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KlEdge {
    /// Lower-index endpoint as emitted (NOT normalised — Python does not sort
    /// `apply_template`'s output, and edge order is part of the contract).
    pub u: usize,
    /// Other endpoint.
    pub v: usize,
    /// Rest length, nm.
    pub rest_nm: f64,
    /// Stiffness, pN/nm.
    pub k: f64,
}

/// Map a template onto one KL's nucleotide indices.
///
/// Python: `apply_template`. Returns edges ready to append to an
/// [`ElasticModel`], in template order.
///
/// # Errors
///
/// [`Error::Inconsistent`] when the KL has fewer pairs than the template spans,
/// matching Python's `ValueError`.
pub fn apply_template(
    kl: &[(usize, usize)],
    template: &[TemplateEntry],
    k_kl: f64,
) -> Result<Vec<KlEdge>> {
    let n_needed = template_span(template);
    if kl.len() < n_needed {
        return Err(Error::Inconsistent(format!(
            "template spans {n_needed} bp but this KL has {}",
            kl.len()
        )));
    }
    Ok(template
        .iter()
        .map(|t| KlEdge {
            u: site(kl, t.a.0, t.a.1),
            v: site(kl, t.b.0, t.b.1),
            rest_nm: t.rest_nm,
            k: k_kl,
        })
        .collect())
}

/// [`apply_template`] at the adopted stiffness [`K_KL_PHYSICAL`].
pub fn apply_template_default(
    kl: &[(usize, usize)],
    template: &[TemplateEntry],
) -> Result<Vec<KlEdge>> {
    apply_template(kl, template, K_KL_PHYSICAL)
}

// ─── diagnostics ────────────────────────────────────────────────────────────

/// A KL's measured geometry. Python: `kl_geometry`'s 4-tuple.
#[derive(Debug, Clone, PartialEq)]
pub struct KlGeometry {
    /// Per-pair distance, nm. A formed 6-bp KL reads ~1.022.
    pub pair_distances: Vec<f64>,
    /// Strand rise along the `i` side, nm. ~0.509 when formed.
    pub rise_i: Vec<f64>,
    /// Strand rise along the `j` side, nm.
    pub rise_j: Vec<f64>,
    /// Cumulative twist: the **unsigned** angle of each rung to rung 1, degrees.
    ///
    /// Compare against [`KL_REFERENCE_TWIST_DEG`] and nothing else — the unsigned
    /// `arccos` saturates at 180 deg, so it cannot distinguish +170 from -170.
    pub twist_deg: Vec<f64>,
}

impl KlGeometry {
    /// Worst rung gap, nm.
    ///
    /// **Openness uses the MAX, never the mean.** The nanopore's two genuinely
    /// open loops are only *partially* zipped — first pairs ~10 A, last reaching
    /// 24 A — so a mean-distance test reports them closed.
    #[must_use]
    pub fn max_gap_nm(&self) -> f64 {
        self.pair_distances.iter().copied().fold(0.0_f64, f64::max)
    }

    /// Mean rung gap, nm. For reporting only; see [`Self::max_gap_nm`].
    #[must_use]
    pub fn mean_gap_nm(&self) -> f64 {
        if self.pair_distances.is_empty() {
            return f64::NAN;
        }
        self.pair_distances.iter().sum::<f64>() / self.pair_distances.len() as f64
    }

    /// Spread of rung gaps, nm — the quantity [`is_hinged`] tests.
    #[must_use]
    pub fn spread_nm(&self) -> f64 {
        if self.pair_distances.is_empty() {
            return 0.0;
        }
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &d in &self.pair_distances {
            lo = lo.min(d);
            hi = hi.max(d);
        }
        hi - lo
    }
}

/// `|v|` with **plain** arithmetic, matching `numpy.linalg.norm`.
///
/// [`crate::geom::norm`] uses `mul_add` — a fused multiply-add, one rounding
/// instead of two. It is the more accurate computation and it is *not* what numpy
/// does, so the two differ by 1 ulp on roughly 15% of inputs (measured: 29818 of
/// 200000 random 3-vectors, worst relative difference 2.9e-16).
///
/// For a rest length 1 ulp is far below any tolerance that matters. For a unit
/// vector feeding `acos` it is not: near an argument of 1.0, `acos` amplifies a
/// 1-ulp input perturbation to `~sqrt(eps)` ≈ 2e-8 in the output. That is why
/// [`kl_geometry`] uses this rather than the crate helper — see the note in its
/// twist branch for the origami_plus2 measurement.
#[inline]
#[must_use]
fn norm_np(v: Vec3) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Distance between two rows with [`norm_np`]'s arithmetic.
#[inline]
#[must_use]
fn dist_np(pos: &Positions, i: usize, j: usize) -> f64 {
    norm_np(sub(pos.row(j), pos.row(i)))
}

/// Diagnose whether a KL is a proper antiparallel duplex.
///
/// Python: `kl_geometry`. **Pair distances alone can look perfect while the twist
/// is flat — check both.** That is precisely the 5HTA/6HBC_prog situation: rungs
/// at 10.03 A and 17 deg of twist error.
#[must_use]
pub fn kl_geometry(pos: &Positions, kl: &[(usize, usize)]) -> KlGeometry {
    let pair_distances: Vec<f64> = kl.iter().map(|&(i, j)| dist_np(pos, i, j)).collect();
    let rise_i: Vec<f64> = kl
        .windows(2)
        .map(|w| dist_np(pos, w[0].0, w[1].0))
        .collect();
    let rise_j: Vec<f64> = kl
        .windows(2)
        .map(|w| dist_np(pos, w[0].1, w[1].1))
        .collect();

    // Rung unit vectors, then the unsigned angle of each to the first.
    let units: Vec<Vec3> = kl
        .iter()
        .map(|&(i, j)| {
            let v = sub(pos.row(j), pos.row(i));
            let n = norm_np(v);
            [v[0] / n, v[1] / n, v[2] / n]
        })
        .collect();
    let twist_deg: Vec<f64> = if units.is_empty() {
        Vec::new()
    } else {
        let v0 = units[0];
        units
            .iter()
            .map(|u| {
                // PLAIN arithmetic, deliberately not `geom::dot`.
                //
                // `geom::dot` uses `mul_add` (a fused multiply-add: one rounding
                // instead of two), which is more accurate but is NOT what
                // `numpy.dot` computes. On rung 0, where the true value is exactly
                // 1.0, the difference decides whether `arccos` returns 0.0 or
                // ~8.5e-7 — measured on origami_plus2, Rust read 0.0 against
                // Python's 8.53773646251593871e-7, and `acos` amplifies a 1-ulp
                // input difference near 1.0 into a `sqrt(eps)`-sized output one.
                // That propagates into `twist_error` at the 1e-10 level, above the
                // parity tolerance. Reproducing Python means reproducing its
                // rounding, so the fma is avoided here.
                let c = (u[0] * v0[0] + u[1] * v0[1] + u[2] * v0[2]).clamp(-1.0, 1.0);
                c.acos().to_degrees()
            })
            .collect()
    };

    KlGeometry {
        pair_distances,
        rise_i,
        rise_j,
        twist_deg,
    }
}

/// RMS deviation of a KL's twist profile from a formed reference, degrees.
///
/// Python: `twist_error`. Below ~5 deg the KL has formed correctly (that 5 deg is
/// the tolerance `kl_formed` uses). Above ~20 deg it has closed to the right
/// distance in the **wrong register** — the structure looks subtly wrong at the
/// loop even though every pair distance checks out.
///
/// The comparison is over `min(len(twist), len(reference))` entries, so a 4-bp
/// loop is scored on its first four against the 6-entry default.
#[must_use]
pub fn twist_error_with(pos: &Positions, kl: &[(usize, usize)], reference: &[f64]) -> f64 {
    let tw = kl_geometry(pos, kl).twist_deg;
    let n = tw.len().min(reference.len());
    if n == 0 {
        return f64::NAN;
    }
    let ss: f64 = (0..n).map(|i| (tw[i] - reference[i]).powi(2)).sum();
    (ss / n as f64).sqrt()
}

/// [`twist_error_with`] against [`KL_REFERENCE_TWIST_DEG`].
#[must_use]
pub fn twist_error(pos: &Positions, kl: &[(usize, usize)]) -> f64 {
    twist_error_with(pos, kl, &KL_REFERENCE_TWIST_DEG)
}

/// True when a loop is HINGED — closed at one end, splayed at the other.
///
/// Python: `is_hinged`. Judged on the **spread** of rung distances, not on how
/// open the loop is; see [`HINGE_SPREAD_NM`]. A loop with fewer than 3 pairs is
/// never hinged, matching Python.
#[must_use]
pub fn is_hinged_with(pos: &Positions, kl_pairs: &[(usize, usize)], spread_nm: f64) -> bool {
    if kl_pairs.len() < 3 {
        return false;
    }
    kl_geometry(pos, kl_pairs).spread_nm() > spread_nm
}

/// [`is_hinged_with`] at [`HINGE_SPREAD_NM`].
#[must_use]
pub fn is_hinged(pos: &Positions, kl_pairs: &[(usize, usize)]) -> bool {
    is_hinged_with(pos, kl_pairs, HINGE_SPREAD_NM)
}

/// True when every RUNG of `template` is satisfied within `tol_nm`.
///
/// Python: `template_is_connected`. "Connected" means the two halves have met at
/// the right distance; phase may still be wrong. Judged on rungs alone,
/// deliberately — asking the diagonals would make the test circular with what it
/// gates.
#[must_use]
pub fn template_is_connected(
    pos: &Positions,
    kl_pairs: &[(usize, usize)],
    template: &[TemplateEntry],
    tol_nm: f64,
) -> bool {
    let (rungs, _) = split_template(template);
    if rungs.is_empty() {
        return false;
    }
    let n_needed = template_span(&rungs);
    if kl_pairs.len() < n_needed {
        return false;
    }
    rungs.iter().all(|t| {
        let u = site(kl_pairs, t.a.0, t.a.1);
        let v = site(kl_pairs, t.b.0, t.b.1);
        (pos.dist(u, v) - t.rest_nm).abs() <= tol_nm
    })
}

// ─── non-canonical (A:A) bulge pairs ────────────────────────────────────────

/// Find unpaired nucleotides that are geometrically base-paired anyway.
///
/// Python: `bulge_pairs`. Returns `(i, j)` with `i < j`, sorted, excluding pairs
/// already in `pairs`.
///
/// # The 180-degree kissing loop
///
/// A 180KL is *not* two hairpins meeting end to end. Reading outward from the 6-bp
/// kissing duplex the architecture is
/// `stem | A-A bulge | 6 bp KL | A-A bulge | stem`, where the two A nucleotides
/// form a trans-Watson-Crick pair and a single additional nucleotide loops out to
/// let the backbone cross the major groove (its flanking bonds stretched to
/// 0.861 nm against a normal 0.509).
///
/// The whole thing is **one continuous coaxial helix** — measured across the 12
/// base pairs spanning stemA -> A-A -> 6bp KL -> A-A -> stemB, every step rises
/// 0.427 nm with a 24.6 deg turn. But the dot-bracket calls the A nucleotides
/// unpaired, so `build_elastic` gives them no rung and no diagonals and the
/// elastic network is **severed exactly where the stem meets the loop**. That is
/// why relaxed models show the KL hinging off its stem; cryo-EM shows no
/// flexibility there at all.
///
/// Detection is geometric rather than by sequence, so any non-canonical pair
/// holding a coaxial stack together is found the same way — not just A-A, and not
/// just in kissing loops.
#[must_use]
pub fn bulge_pairs(pos: &Positions, pairs: &[(usize, usize)], tol_nm: f64) -> Vec<(usize, usize)> {
    bulge_pairs_min_sep(pos, pairs, tol_nm, 4)
}

/// [`bulge_pairs`] with Python's `min_sep` exposed.
#[must_use]
pub fn bulge_pairs_min_sep(
    pos: &Positions,
    pairs: &[(usize, usize)],
    tol_nm: f64,
    min_sep: usize,
) -> Vec<(usize, usize)> {
    let n = pos.len();
    let mut partnered: HashSet<usize> = HashSet::new();
    let mut pmap: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partnered.insert(a);
        partnered.insert(b);
        pmap.insert(a, b);
        pmap.insert(b, a);
    }
    let free: Vec<usize> = (0..n).filter(|i| !partnered.contains(i)).collect();
    if free.len() < 2 {
        return Vec::new();
    }

    let (lo, hi) = (KL_TARGET_NM - tol_nm, KL_TARGET_NM + tol_nm);
    // Neighbours of `x` that are themselves paired — Python's `{x-1, x+1} & partnered`.
    let nb = |x: usize| -> Vec<usize> {
        let mut v = Vec::new();
        if x > 0 && partnered.contains(&(x - 1)) {
            v.push(x - 1);
        }
        if partnered.contains(&(x + 1)) {
            v.push(x + 1);
        }
        v
    };

    let mut cand: Vec<(usize, usize, f64)> = Vec::new();
    for (ii, &i) in free.iter().enumerate() {
        for &j in &free[ii + 1..] {
            let d = pos.dist(i, j);
            // Python's strict `(d > lo) & (d < hi)`.
            if !(d > lo && d < hi) {
                continue;
            }
            // Both must be flanked by real pairs: a genuine bulge pair sits
            // INSIDE a helix. Two unpaired nucleotides that merely drift within
            // 1.02 nm of each other in a loop are not a base pair.
            let nb_i = nb(i);
            let nb_j = nb(j);
            if nb_i.is_empty() || nb_j.is_empty() {
                continue;
            }
            // A hairpin turn puts two unpaired nucleotides a couple of positions
            // apart at roughly base-pair separation; require sequence separation.
            if j - i < min_sep {
                continue;
            }
            // The flanking pairs must themselves be partners, i.e. the candidate
            // continues an existing helix rather than bridging two unrelated
            // strands. This is the test that makes the A:A a STACKED pair.
            if !nb_i
                .iter()
                .any(|a| pmap.get(a).is_some_and(|p| nb_j.contains(p)))
            {
                continue;
            }
            cand.push((i, j, d));
        }
    }

    // One partner each: keep the closest candidate per nucleotide. Python sorts
    // by distance with a stable sort, so ties keep enumeration order.
    cand.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));
    let mut used: HashSet<usize> = HashSet::new();
    let mut keep: Vec<(usize, usize)> = Vec::new();
    for (i, j, _) in cand {
        if used.contains(&i) || used.contains(&j) {
            continue;
        }
        used.insert(i);
        used.insert(j);
        keep.push((i, j));
    }
    keep.sort_unstable();
    keep
}

/// Attach [`bulge_pairs`] to a model as rungs.
///
/// Python: `add_bulge_pairs`. Rest lengths come from `pos`, so the term is zero in
/// the as-built structure. Idempotent — an edge already present is not added
/// twice. Returns `(n_added, all_detected_pairs)`.
pub fn add_bulge_pairs(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    k_rung: f64,
) -> (usize, Vec<(usize, usize)>) {
    let found = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let have = normalised_edge_set(model);
    let new: Vec<KlEdge> = found
        .iter()
        .copied()
        .filter(|&(i, j)| !have.contains(&(i.min(j), i.max(j))))
        .map(|(i, j)| KlEdge {
            u: i,
            v: j,
            rest_nm: pos.dist(i, j),
            k: k_rung,
        })
        .collect();
    let n = new.len();
    append_edges(model, &new);
    (n, found)
}

/// One rest-length retarget performed by [`correct_bulge_rest`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulgeRestRecord {
    /// Lower endpoint of the retargeted edge.
    pub u: usize,
    /// Upper endpoint.
    pub v: usize,
    /// Rest length before, nm.
    pub before_nm: f64,
    /// Rest length after, nm.
    pub after_nm: f64,
}

/// Retarget over-stretched backbone steps at A:A bulges to library geometry.
///
/// Python: `correct_bulge_rest`. Mutates `model.stretch.rest_len`; returns the
/// records.
///
/// # The defect
///
/// PyfuRNAce spaces the two backbone steps leading into a kissing loop — A:A bulge
/// to loop-out, loop-out to first core pair — far wider than a real backbone step,
/// in all 20 designs in the Python project's inventory. The value is **not
/// uniform**: 0.861 nm dominates, but the two nanopore designs carry 35 steps at
/// 0.861 and 14 at 0.722/0.726, which is why this works from a threshold and
/// per-position library targets rather than from one assumed input length. The
/// elastic model takes rest lengths from built geometry, so it is told those
/// distances are the natural length of bonds the library builds at 0.575/0.775 nm,
/// and at `K_BACKBONE` = 2631 pN/nm that pins the bulge there through every
/// relaxation.
///
/// Invisible in coarse metrics (clash, radius of gyration and KL closure all look
/// fine); unmistakable on atomistic rebuild as a row of 10-13 A O3'-P "bonds" on
/// one side of every bKL.
///
/// # Runs are an input, not a detail
///
/// This works on **KL-unit runs**, not on bulge nucleotides in isolation: within a
/// run the two leading steps are distinguishable by position and the library
/// assigns them different lengths. A per-nucleotide scan cannot tell them apart,
/// because each bulge nucleotide borders only ONE of them. Measured on the
/// nanopore: real KL-unit runs give **70** corrections, the fallback windows give
/// **91**. The other five fixtures agree either way.
///
/// Python deliberately does NOT clear `_l_avg` here — it is the bending Voronoi
/// length computed from `pos0`, not from `rest_len`, and the two are independent
/// by construction. This port likewise leaves `bend.l_avg` alone.
pub fn correct_bulge_rest(model: &mut ElasticModel, runs: &[Vec<usize>]) -> Vec<BulgeRestRecord> {
    let mut idx: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (n, &(a, b)) in model.stretch.edges.iter().enumerate() {
        idx.insert((a.min(b), a.max(b)), n);
    }

    let mut recs = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for r in runs {
        if r.len() < 3 {
            continue;
        }
        let l = r.len();
        // Targets assigned outward-in from BOTH ends; on 9-nt runs the two ends'
        // index windows can collide on the same edge, so candidates are
        // deduplicated by edge BEFORE assignment — otherwise one assignment
        // silently overwrites the other.
        let proposals = [
            (r[0], r[1], BULGE_REST_SHORT_NM),
            (r[1], r[2], BULGE_REST_LONG_NM),
            (r[l - 1], r[l - 2], BULGE_REST_SHORT_NM),
            (r[l - 2], r[l - 3], BULGE_REST_LONG_NM),
        ];
        // Keep the FIRST target proposed for each edge, so an edge reachable from
        // both ends takes its leading-end role rather than the later one.
        let mut chosen: BTreeMap<(usize, usize), (usize, f64)> = BTreeMap::new();
        let mut order: Vec<(usize, usize)> = Vec::new();
        for (a, b, tgt) in proposals {
            let key = (a.min(b), a.max(b));
            let Some(&n) = idx.get(&key) else { continue };
            if seen.contains(&key) {
                continue;
            }
            if model.stretch.rest_len[n] <= BULGE_REST_MIN_NM {
                continue;
            }
            if chosen.insert(key, (n, tgt)).is_none() {
                order.push(key);
            }
        }
        for key in order {
            let (n, tgt) = chosen[&key];
            let before = model.stretch.rest_len[n];
            model.stretch.rest_len[n] = tgt;
            seen.insert(key);
            recs.push(BulgeRestRecord {
                u: key.0,
                v: key.1,
                before_nm: before,
                after_nm: tgt,
            });
        }
    }
    recs
}

// ─── stem braces ────────────────────────────────────────────────────────────

/// One braced KL/stem interface. Python: an entry of `kl_stem_pairs`'s list.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StemSite {
    /// Which end of the KL (`0` or `n_kl - 1`).
    pub end_idx: usize,
    /// The KL nucleotide at that end, on one side.
    pub kl_nt: usize,
    /// First nucleotide of the stem's terminal base pair.
    pub stem_a: usize,
    /// Its partner.
    pub stem_b: usize,
}

/// Find the stem base pair each end of a kissing loop is stacked on.
///
/// Python: `kl_stem_pairs`. Returns one entry per braced step, or an empty list
/// when no stem is found within `max_gap` nucleotides (a loop on a free strand
/// end, for instance).
///
/// A kissing loop caps a hairpin, so its terminal base pair continues the stem's
/// helical axis and the interface is a base-pair **step** — but the model has no
/// term for it. Measured on `Origami_6HB`, a 6-bp KL is joined to its stem by 4
/// backbone bonds and 8 bending angles at `k_bend` = 6.4 pN·nm²: that is the
/// **single-strand** bending stiffness (persistence length ~1.5 nm), so the loop
/// hinges almost freely on a helix it should be a rigid continuation of.
///
/// **Matching is by sequence proximity along each strand, never by distance.** A
/// distance search is unreliable here: the two loops of a formed KL are coaxial
/// and adjacent, so the nearest base pair to loop A's terminus is often a pair
/// from loop B's stem, on the other side of the interface.
#[must_use]
pub fn kl_stem_pairs(
    pairs: &[(usize, usize)],
    kl_pairs: &[(usize, usize)],
    max_gap: usize,
) -> Vec<StemSite> {
    let mut partner: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b) in pairs {
        partner.insert(a, b);
        partner.insert(b, a);
    }
    let kl_nt: HashSet<usize> = kl_pairs.iter().flat_map(|&(a, b)| [a, b]).collect();

    let mut out = Vec::new();
    let n_kl = kl_pairs.len();
    if n_kl < 2 {
        return out;
    }
    for end_idx in [0usize, n_kl - 1] {
        for side in 0..2 {
            let seed = if side == 0 {
                kl_pairs[end_idx].0
            } else {
                kl_pairs[end_idx].1
            };
            // Walk outward along the backbone for the first paired nucleotide that
            // is NOT part of this kissing loop: that is the stem terminus.
            // Python tries +1 first, then -1, and keeps the first hit.
            let mut found = None;
            for step in [1i64, -1i64] {
                let mut n = seed as i64 + step;
                for _ in 0..max_gap {
                    if n >= 0 {
                        let nu = n as usize;
                        if let Some(&p) = partner.get(&nu) {
                            if !kl_nt.contains(&nu) {
                                found = Some((nu, p));
                                break;
                            }
                        }
                    }
                    n += step;
                }
                if found.is_some() {
                    break;
                }
            }
            if let Some((a, b)) = found {
                out.push(StemSite {
                    end_idx,
                    kl_nt: seed,
                    stem_a: a,
                    stem_b: b,
                });
            }
        }
    }
    out
}

/// Lift the four KL-stem brace rest lengths from a FORMED loop in this design.
///
/// Python: `kl_stem_template`. Returns the 4-vector
/// `(kl-sa, kl-sb, partner-sa, partner-sb)` of medians, or `None` when the design
/// has no formed loop to learn from.
///
/// An open kissing loop has no meaningful interface geometry of its own, but the
/// interface it will form once closed is the same A-form step as every other
/// loop's. Averaging over the design's formed loops gives rest lengths to brace it
/// toward, so a loop closed *by the solver* ends up as coaxially rigid as one the
/// exporter closed.
///
/// **Sourcing is gated on EVERY rung, not on rung 0.** An earlier Python version
/// tested rung 0 against a `2.0 * KL_TARGET_NM` bar, so a loop that is merely
/// wide — or hinged — was accepted as a template source and its wrong geometry
/// entered the median. Measured on `multilayer_interlinked`: KLs 21 and 22 sit at
/// 15.8 A worst-rung against the 10.2 A target, passed that bar, and produced a
/// template of `[1.6919, 1.6387, 1.9826, 2.3936]` nm. Tightening the *consumer*
/// gate changed nothing, because the target itself carried the defect.
#[must_use]
pub fn kl_stem_template(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Option<[f64; 4]> {
    let mut acc: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for kl in kissing_loops {
        let kp = &kl.pairs;
        if kp.len() < 2 {
            continue;
        }
        let worst = kp
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0_f64, f64::max);
        if worst > KL_TARGET_NM + SELF_REST_TOL_NM {
            continue;
        }
        for s in kl_stem_pairs(pairs, kp, 12) {
            let partner_nt = if kp[s.end_idx].0 == s.kl_nt {
                kp[s.end_idx].1
            } else {
                kp[s.end_idx].0
            };
            let slots = [
                (s.kl_nt, s.stem_a),
                (s.kl_nt, s.stem_b),
                (partner_nt, s.stem_a),
                (partner_nt, s.stem_b),
            ];
            for (slot, (u, v)) in slots.into_iter().enumerate() {
                let d = pos.dist(u, v);
                if d <= 3.0 {
                    acc[slot].push(d);
                }
            }
        }
    }
    if acc.iter().any(Vec::is_empty) {
        return None;
    }
    let mut out = [0.0; 4];
    for (i, v) in acc.iter_mut().enumerate() {
        out[i] = median(v);
    }
    Some(out)
}

/// `np.median` — the mean of the two middle elements on an even count.
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// Brace each kissing loop to the stem it caps, as a rigid A-form step.
///
/// Python: `add_kl_stem_braces` with the adopted arguments
/// (`only_formed=true`, `brace_ends=2`, `long_scale=1.0`,
/// `template_geometry=kl_stem_template(...)`). Returns the number of edges added.
///
/// Four edges per interface — both cross-diagonals and both same-strand rails —
/// fix the relative position AND orientation of the two duplexes. An angle term
/// alone cannot, for the same reason a base pair needs diagonals and not just a
/// rung: it would leave relative twist a zero-energy mode.
///
/// # The soft-stiffness ramp on open loops
///
/// A loop whose worst rung exceeds `KL_TARGET_NM + SELF_REST_TOL_NM` gets its rest
/// lengths from `template_geometry` rather than from its own splayed geometry —
/// but at full stiffness an open loop sitting 2 nm from its template length stores
/// enormous energy and the built structure stops being a valid starting point
/// (measured: built energy rose from 3.2e7 to 1.6e10 on the triangle). So the
/// stiffness is scaled down by `1 / (1 + (dev / 0.02)^2)`, and a brace still
/// storing more than [`OPEN_BRACE_E_CAP`] is **skipped** rather than allowed to
/// deform the input. Once the loop closes the deviation vanishes and the brace is
/// at full strength anyway.
///
/// These braces make the interface rigid but **not coaxial**: rest lengths come
/// from as-built geometry, so any pre-existing KL-to-stem angle is frozen as-is,
/// not corrected toward A-form. Adding a rest-angle term pulling toward an angle
/// would need a validated stem-axis measurement, which the Python source says
/// does not exist.
pub fn add_kl_stem_braces(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    k: f64,
    template_geometry: Option<[f64; 4]>,
    long_scale: f64,
) -> usize {
    let mut have = normalised_edge_set(model);
    // Python's `have` is symmetric and checks the ORDERED tuple, so a normalised
    // set is equivalent — both endpoints' orderings are present.
    let mut new: Vec<KlEdge> = Vec::new();

    for kl in kissing_loops {
        let kp = &kl.pairs;
        if kp.len() < 2 {
            continue;
        }
        let worst = kp
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0_f64, f64::max);

        if worst > KL_TARGET_NM + SELF_REST_TOL_NM {
            // OPEN loop: template rests, softened stiffness, or skip entirely.
            let Some(tmpl) = template_geometry else {
                continue;
            };
            for s in kl_stem_pairs(pairs, kp, 12) {
                let partner_nt = if kp[s.end_idx].0 == s.kl_nt {
                    kp[s.end_idx].1
                } else {
                    kp[s.end_idx].0
                };
                let slots = [
                    (s.kl_nt, s.stem_a),
                    (s.kl_nt, s.stem_b),
                    (partner_nt, s.stem_a),
                    (partner_nt, s.stem_b),
                ];
                for (slot, (u, v)) in slots.into_iter().enumerate() {
                    if have.contains(&(u.min(v), u.max(v))) || slot >= tmpl.len() {
                        continue;
                    }
                    let d0 = pos.dist(u, v);
                    if d0 > 3.0 {
                        continue;
                    }
                    let dev = (d0 - tmpl[slot]).abs();
                    let soft = k / (1.0 + (dev / 0.02).powi(2));
                    if 0.5 * soft * dev * dev > OPEN_BRACE_E_CAP {
                        continue;
                    }
                    let scale = if tmpl[slot] > LONG_BRACE_NM {
                        long_scale
                    } else {
                        1.0
                    };
                    new.push(KlEdge {
                        u,
                        v,
                        rest_nm: tmpl[slot],
                        k: soft * scale,
                    });
                    have.insert((u.min(v), u.max(v)));
                }
            }
            continue;
        }

        // FORMED loop: rests from its own geometry.
        //
        // A formed 6-bp KL caps TWO hairpin stems, one per side, while its own
        // nucleotides live in a third stack. Bracing to both stems chains three
        // stacks into one rigid unit, and that chain — not any single edge — is
        // what froze the clasp pivot (1027 kT to swing a stem 10 deg, against
        // 17 kT unbraced) in the Python development history. The adopted setting
        // is `brace_ends=2`, so both ends are braced; the note is kept because it
        // is the reasoning behind the alternative.
        for s in kl_stem_pairs(pairs, kp, 12) {
            let partner_nt = if kp[s.end_idx].0 == s.kl_nt {
                kp[s.end_idx].1
            } else {
                kp[s.end_idx].0
            };
            for (u, v) in [
                (s.kl_nt, s.stem_a),
                (s.kl_nt, s.stem_b),
                (partner_nt, s.stem_a),
                (partner_nt, s.stem_b),
            ] {
                if have.contains(&(u.min(v), u.max(v))) {
                    continue;
                }
                let d = pos.dist(u, v);
                if d > 3.0 {
                    // Not a real contact; skip rather than pin.
                    continue;
                }
                let scale = if d > LONG_BRACE_NM { long_scale } else { 1.0 };
                new.push(KlEdge {
                    u,
                    v,
                    rest_nm: d,
                    k: k * scale,
                });
                have.insert((u.min(v), u.max(v)));
            }
        }
    }

    let n = new.len();
    append_edges(model, &new);
    n
}

// ─── halves, units, fixtures ────────────────────────────────────────────────

/// KL halves as contiguous nucleotide runs, bracketed by the A:A bulge pair.
///
/// Python: `_half_runs`. A half runs from one member of the flanking A:A pair to
/// the other, on one strand — the topological definition the exporter already
/// uses, and stronger than a fixed window because it cannot drift off the unit.
///
/// Accepts both lengths in [`HALF_NT_ACCEPTED`]: hardcoding 9 loses every plain
/// 6-nt bKL half.
#[must_use]
pub fn half_runs(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Vec<Vec<usize>> {
    half_runs_want(pos, pairs, kissing_loops, &HALF_NT_ACCEPTED)
}

/// [`half_runs`] with the accepted lengths exposed.
#[must_use]
pub fn half_runs_want(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    want: &[usize],
) -> Vec<Vec<usize>> {
    let bp = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let bp_nt: Vec<usize> = bp.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut runs = Vec::new();
    for kl in kissing_loops {
        let kl_nt: Vec<usize> = {
            let s: BTreeSet<usize> = kl.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
            s.into_iter().collect()
        };
        if kl_nt.is_empty() {
            continue;
        }
        // The loop's own rungs PLUS any A:A bulge member within 6, grouped by
        // strand (split on an index jump > 3 = one loop-out plus a bulge step).
        // Keying on the LOOP rather than on bulge_pairs is what reaches the plain
        // half — it has no A:A member at all, so a bulge-driven loop skips it.
        let near: BTreeSet<usize> = bp_nt
            .iter()
            .copied()
            .filter(|&x| {
                kl_nt
                    .iter()
                    .map(|&y| x.abs_diff(y))
                    .min()
                    .is_some_and(|m| m < 6)
            })
            .collect();
        let allnt: Vec<usize> = {
            let mut s: BTreeSet<usize> = kl_nt.iter().copied().collect();
            s.extend(near);
            s.into_iter().collect()
        };
        let mut halves: Vec<Vec<usize>> = Vec::new();
        let mut cur = vec![allnt[0]];
        for w in allnt.windows(2) {
            if w[1] - w[0] <= 3 {
                cur.push(w[1]);
            } else {
                halves.push(std::mem::take(&mut cur));
                cur = vec![w[1]];
            }
        }
        halves.push(cur);
        for h in halves {
            let run: Vec<usize> = (h[0]..=h[h.len() - 1]).collect();
            if want.contains(&run.len()) {
                runs.push(run);
            }
        }
    }
    runs
}

/// The contiguous nucleotide runs making up each kissing loop half, unfiltered by
/// length and clamped to the coordinate count.
///
/// Python: `io/pdb.py::kl_unit_runs`. Differs from [`half_runs`] in two ways that
/// both matter: it keeps a half of ANY length >= 6 (rather than exactly 6 or 9),
/// and it clamps to `len(pos)`.
///
/// **This is the run list the pipeline hands [`correct_bulge_rest`].** Letting
/// that function fall back to per-bulge windows changes the answer on the
/// nanopore: 91 corrections instead of 70, because the fallback cannot tell the
/// short leading step from the long one.
#[must_use]
pub fn kl_unit_runs(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
) -> Vec<Vec<usize>> {
    let n = pos.len();
    let bp = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM);
    let bp_nt: Vec<usize> = bp.iter().flat_map(|&(a, b)| [a, b]).collect();
    let mut out = Vec::new();
    for kl in kissing_loops {
        let kl_nt: Vec<usize> = {
            let s: BTreeSet<usize> = kl.pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
            s.into_iter().collect()
        };
        if kl_nt.is_empty() {
            continue;
        }
        let near: BTreeSet<usize> = bp_nt
            .iter()
            .copied()
            .filter(|&x| {
                kl_nt
                    .iter()
                    .map(|&y| x.abs_diff(y))
                    .min()
                    .is_some_and(|m| m < 6)
            })
            .collect();
        let allnt: Vec<usize> = {
            let mut s: BTreeSet<usize> = kl_nt.iter().copied().collect();
            s.extend(near);
            s.into_iter().collect()
        };
        // Group by STRAND, not by contiguity. A half is contiguous EXCEPT that
        // its outer A:A member can be separated from the KL pairs by the
        // loop-out, which is unpaired and so absent from both sets. An earlier
        // Python version built contiguous runs and kept only those of length >= 6,
        // which DISCARDED the isolated outer flank and padded on the far side.
        let mut halves: Vec<Vec<usize>> = Vec::new();
        let mut cur = vec![allnt[0]];
        for w in allnt.windows(2) {
            if w[1] - w[0] <= 3 {
                cur.push(w[1]);
            } else {
                halves.push(std::mem::take(&mut cur));
                cur = vec![w[1]];
            }
        }
        halves.push(cur);
        for h in halves {
            if h.len() < 6 {
                continue;
            }
            // Fill the interior so unpaired loop-outs between the ends are
            // included, and do NOT extend beyond the outermost A:A members.
            out.push((h[0]..=h[h.len() - 1]).filter(|&i| i < n).collect());
        }
    }
    out
}

/// A KL fixture site: the unit's nucleotides and the terminal base pairs it caps.
///
/// Python: an entry of `kl_fixture_sites`'s list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixtureSite {
    /// The KL unit's nucleotide indices, sorted.
    pub unit: Vec<usize>,
    /// The terminal base pairs' nucleotide indices, sorted.
    pub term: Vec<usize>,
}

/// Locate, per KL half, the unit nucleotides and the terminal base pairs they cap.
///
/// Python: `kl_fixture_sites`.
///
/// # The defect this addresses
///
/// Measured on 6HBC: rotating one KL unit by 2 deg about the helical axis of its
/// own abutting stem, pivoting on that stem's terminal base pair, costs 3098 kT —
/// of which the loop's **own stem carries 0.2**. The rest is all partner-side (the
/// template's 16 cross-half edges 1779, `KLPoseTerm` 1274, `KLRegisterTerm` 47).
/// So a KL is held to its partner *across* the interface about **15,500x** more
/// strongly than to the helix it sits on, and the six backbone edges that do tie a
/// unit to its terminal base pair register almost none of a rotation about the
/// stem axis. The consequence: twisting a KL into register puts no torsion into
/// its helix — the motion is absorbed at the loop-to-stem joint instead of
/// travelling down the arm.
///
/// # What does not fix it, recorded so it is not retried
///
/// Making the KL unit internally rigid (a full intra-unit distance matrix, 325
/// edges on 6HBC) halved unit deformation and the arms still did not move, because
/// the unit was never the compliant element. It also made the clasp's halves
/// floppier (0.22 -> 0.76 A) and split the deposit fit.
///
/// # Two nanopore-only branches that are load-bearing
///
/// A plain 6-nt bKL half is rungs only, and the segmenter **absorbs those rungs
/// into the stem it caps**. So:
/// 1. The unit's own pairs must be EXCLUDED from the terminal-pair search, or it
///    returns a pair made of the loop's own nucleotides and welds the loop to
///    itself. Measured on `Nanopore_8H_bKL` before that filter: 5 of 42 halves,
///    every one a plain bKL half.
/// 2. When the half **is** its own whole segment there is no pair left to anchor
///    to, and the anchor becomes the next stack along the strand — found by
///    walking outward in index to the first pair in a different segment. Without
///    it the plain half of every bKL is left unfixtured, which is exactly the
///    asymmetry the designer identified.
#[must_use]
pub fn kl_fixture_sites(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
    n_terminal: usize,
) -> Vec<FixtureSite> {
    let runs: Vec<Vec<usize>> = half_runs(pos, pairs, kissing_loops)
        .into_iter()
        .map(|mut r| {
            r.sort_unstable();
            r
        })
        .collect();
    let mut owner: BTreeMap<usize, usize> = BTreeMap::new();
    for (si, seg) in segments.iter().enumerate() {
        for &(a, b) in seg {
            owner.insert(a, si);
            owner.insert(b, si);
        }
    }

    let mut out = Vec::new();
    for kl in kissing_loops {
        for side in 0..2 {
            let half: HashSet<usize> = kl
                .pairs
                .iter()
                .map(|&(a, b)| if side == 0 { a } else { b })
                .collect();
            let mine: Vec<&Vec<usize>> = runs
                .iter()
                .filter(|r| r.iter().filter(|x| half.contains(x)).count() >= 3)
                .collect();
            let unit: Vec<usize> = {
                let mut s: BTreeSet<usize> = mine.iter().flat_map(|r| r.iter().copied()).collect();
                s.extend(half.iter().copied());
                s.into_iter().collect()
            };
            if unit.is_empty() {
                continue;
            }
            let (u_min, u_max) = (unit[0], unit[unit.len() - 1]);

            // The stem this unit caps: the segment owning the most nucleotides
            // just outside it. Python's `range(min-4, max+5)`, with negative
            // indices simply absent from `owner`.
            let lo = u_min.saturating_sub(4);
            let near: Vec<usize> = (lo..=u_max + 4)
                .filter_map(|i| owner.get(&i).copied())
                .collect();
            if near.is_empty() {
                continue;
            }
            let si = mode_first_max(&near);

            let uset: HashSet<usize> = unit.iter().copied().collect();
            let mut seg: Vec<(usize, usize)> = segments[si]
                .iter()
                .copied()
                .filter(|&(a, b)| !uset.contains(&a) && !uset.contains(&b))
                .collect();

            if seg.is_empty() {
                // THE HALF IS ITS OWN WHOLE SEGMENT. Walk outward in index for the
                // first pair in a DIFFERENT segment — the helix the loop actually
                // caps. Python collects both directions at each step and takes
                // `cand[0]`, i.e. the inward (`min - step`) side wins a tie.
                let mut cand: Vec<usize> = Vec::new();
                for step in 1..40usize {
                    if let Some(i) = u_min.checked_sub(step) {
                        if let Some(&sj) = owner.get(&i) {
                            if sj != si {
                                cand.push(sj);
                            }
                        }
                    }
                    if let Some(&sj) = owner.get(&(u_max + step)) {
                        if sj != si {
                            cand.push(sj);
                        }
                    }
                    if !cand.is_empty() {
                        break;
                    }
                }
                if cand.is_empty() {
                    continue;
                }
                let sj = cand[0];
                seg = segments[sj]
                    .iter()
                    .copied()
                    .filter(|&(a, b)| !uset.contains(&a) && !uset.contains(&b))
                    .collect();
                if seg.is_empty() {
                    continue;
                }
            }

            // Terminal base pairs = those closest in index to the unit. Python
            // sorts on `min(abs(bp[0] - i) for i in unit)` — the FIRST member of
            // the pair only — with a stable sort.
            seg.sort_by_key(|bp| {
                unit.iter()
                    .map(|&i| bp.0.abs_diff(i))
                    .min()
                    .unwrap_or(usize::MAX)
            });
            let take = n_terminal.max(1).min(seg.len());
            let term: Vec<usize> = {
                let s: BTreeSet<usize> = seg[..take].iter().flat_map(|&(a, b)| [a, b]).collect();
                s.into_iter().collect()
            };
            out.push(FixtureSite { unit, term });
        }
    }
    out
}

/// Python's `max(set(near), key=near.count)`: the most frequent value, and on a
/// tie the one a `set` iteration reaches first.
///
/// CPython iterates a small-int set in hash order, which for non-negative ints is
/// ascending, so a tie goes to the SMALLEST segment index. Reproduced explicitly
/// rather than left to `BTreeSet` iteration order by accident.
fn mode_first_max(near: &[usize]) -> usize {
    let mut counts: BTreeMap<usize, usize> = BTreeMap::new();
    for &x in near {
        *counts.entry(x).or_insert(0) += 1;
    }
    let mut best = usize::MAX;
    let mut best_n = 0usize;
    for (&k, &n) in &counts {
        if n > best_n {
            best_n = n;
            best = k;
        }
    }
    best
}

/// Which members of a KL unit the rigid cage terms may pin, and which to release.
///
/// Python: `kl_unit_pinned_members`. Returns `(pinned, released)`, both sorted.
///
/// A 9-nt unit splits into three classes: **6 KL rungs** (pseudoknot partners,
/// posed by the library template), **2 A:A bulge members** (part of the motif —
/// the fixture docstring is explicit that these belong inside the unit), and **1
/// unpaired flank** between the bulge and the first rung. Only the third is
/// released. Measured across the whole inventory the split is the same everywhere
/// (3HT, 5HTA, 6HBC and the bKL designs all give 6/2/1, and a bKL's plain 6-nt
/// half gives 6/0/0), so this is not a per-design special case.
///
/// # Why it matters
///
/// [`KL_HALF_K`] (5e4) and [`KL_FIXTURE_K`] (4.8e4) both take rests from built
/// geometry and both span that nucleotide, at 19x the backbone stiffness. On 6HBC
/// the step from the bulge member to it has rest 7.00 A-scaled and is *delivered*
/// at 8.57 A: its own backbone spring pulls with 407 pN against 1863 pN from the
/// surrounding welds. Switching the two terms off gives 8.40 and 8.32; off
/// together gives 7.03, i.e. exactly its rest. So the 1-bp register gap at the
/// stem-to-loop junction is frozen in at built geometry by the two terms whose job
/// is keeping the RUNG geometry rigid — and correcting the bulge rest lengths
/// alone provably changes nothing (delivered step moves 8.57 -> 8.54).
///
/// Never releases everything: a half with no detectable bulge stays fully pinned
/// rather than losing its cage.
#[must_use]
pub fn kl_unit_pinned_members(
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    unit: &[usize],
) -> (Vec<usize>, Vec<usize>) {
    let rung: HashSet<usize> = kissing_loops
        .iter()
        .flat_map(|kl| kl.pairs.iter().flat_map(|&(a, b)| [a, b]))
        .collect();
    let bnt: HashSet<usize> = bulge_pairs(pos, pairs, NONCANONICAL_PAIR_TOL_NM)
        .into_iter()
        .flat_map(|(a, b)| [a, b])
        .collect();
    let us: Vec<usize> = {
        let s: BTreeSet<usize> = unit.iter().copied().collect();
        s.into_iter().collect()
    };
    let pinned: Vec<usize> = us
        .iter()
        .copied()
        .filter(|i| rung.contains(i) || bnt.contains(i))
        .collect();
    let released: Vec<usize> = us
        .iter()
        .copied()
        .filter(|i| !rung.contains(i) && !bnt.contains(i))
        .collect();
    if pinned.is_empty() {
        return (us, Vec::new());
    }
    (pinned, released)
}

/// What [`add_kl_fixture`] / [`add_kl_half_rigid`] report back.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CageReport {
    /// Edges appended.
    pub n_edges: usize,
    /// Unpaired flank members left out of the cage (`kl_release_flank`).
    pub n_flank_released: usize,
}

/// Weld every KL unit to the terminal base pairs of the stem it caps.
///
/// Python: `add_kl_fixture`. `release_flank` is **true** on the adopted path — the
/// one boolean `configs/adopted.toml` flips against the code default.
///
/// This is the fixture the designer's model requires: "the KL positions and A:A
/// are all locked in space relative to the last BP of the helix. The KL is like a
/// fixture at the end of the helix; aligning the KLs by twisting should directly
/// put torsion into the helix ends."
///
/// Implemented as every distance between a unit nucleotide and a
/// terminal-base-pair nucleotide, with rest lengths read from `pos`. **Absolute
/// indices rather than template entries**, because a template entry is
/// `((strand, rung_index), ...)` and `apply_template` resolves any tag other than
/// `'i'` as `'j'` — so synthetic tags alias onto rungs, measured as 23.3 / 48.9 /
/// 86.2 A of rest-length error at built on Nanopore_8H_bKL / 6HBC /
/// Box_straight_lids. Absolute-index welds are exact: max deviation 0.000000 A.
///
/// Every weld is satisfied at `pos` by construction, so this stores **no strain**
/// in the built structure; it removes a compliance rather than imposing a geometry.
///
/// A junction-register correction was removed upstream and must not be rebuilt the
/// same way: the stem terminal pair sits 1.79 steps (built) / 2.09 (folded) from
/// the first rung against 1.32 in the deposits, and every attempt to close that by
/// re-resting welds traded the junction fix for stem strain, clashes or overlapped
/// export nucleotides. The gap must be closed where the unit is POSED, not where
/// the stem is welded.
pub fn add_kl_fixture(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    segments: &[Vec<(usize, usize)>],
    k: f64,
    scale: f64,
    n_terminal: usize,
    release_flank: bool,
) -> CageReport {
    let sites = kl_fixture_sites(pos, pairs, kissing_loops, segments, n_terminal);
    let mut have = normalised_edge_set(model);
    let mut new: Vec<KlEdge> = Vec::new();
    let mut n_released = 0usize;

    for s in &sites {
        let pinned = if release_flank {
            let (p, r) = kl_unit_pinned_members(pos, pairs, kissing_loops, &s.unit);
            n_released += r.len();
            p
        } else {
            s.unit.clone()
        };
        for &a in &pinned {
            for &b in &s.term {
                if a == b {
                    continue;
                }
                let (u, v) = (a.min(b), a.max(b));
                if have.contains(&(u, v)) {
                    continue;
                }
                have.insert((u, v));
                new.push(KlEdge {
                    u,
                    v,
                    rest_nm: pos.dist(u, v),
                    k: k * scale,
                });
            }
        }
    }
    let n_edges = new.len();
    append_edges(model, &new);
    CageReport {
        n_edges,
        n_flank_released: n_released,
    }
}

/// Lock each KL half to its own built (motif) conformation.
///
/// Python: `add_kl_half_rigid` with the adopted arguments (`k = KL_HALF_K`,
/// `all_halves = true`, `release_flank = true`).
///
/// # Why this exists, measured rather than assumed
///
/// Superposing each built KL half onto the folded one as a rigid body (residual 0
/// iff the half moved rigidly):
///
/// | design | closed halves | OPEN halves |
/// |---|---|---|
/// | 6HBC_revised | 0.47 A | 3.12 A (max 4.06) |
/// | Origami_6HB_delta | 0.47 | 2.13 |
/// | Origami_6HB | 0.48 | 2.05 |
/// | multilayer_AB_system | 0.49 | 2.12 (max 4.16) |
/// | nanopore | 0.47 | **0.47** |
///
/// On 4 of 5 designs closed halves are rigid while open ones lose the motif
/// conformation by 4-7x. **`nanopore` is the exception and is listed
/// deliberately** — its open halves sit at 0.47 A, identical to its closed ones,
/// so this term does nothing there. The blanket claim "open halves deform" is not
/// supported; the population that needs it is open halves on designs whose loops
/// must TRAVEL.
///
/// The cause is in the model, not the solver: a closed half carries 13 stiff
/// braces from [`add_kl_stem_braces`], an open half gets 2, because that pass uses
/// `only_formed` to avoid welding a travelling loop shut. That skip correctly
/// protects the INTERFACE but leaves each half internally floppy — compliance in
/// the wrong place.
///
/// # What it adds, and what it deliberately does not
///
/// All intra-half distances at their BUILT separation, and **nothing across the
/// interface**, so a half keeps its shape while the two halves stay free to
/// travel, rotate and register. A half is a 9-nt unit, so the complete graph on it
/// is 36 edges; a complete graph is the honest way to hold a rigid shape without
/// choosing which distances matter. Rest lengths come from `pos`, so the term
/// reads exactly zero at built geometry and stores no strain.
///
/// # The honest consequence
///
/// Locking the halves LOWERS the orientation score on 6HBC (rung twist 113.4 ->
/// 105.6 deg against the closed reference's 125.1). That is not a regression:
/// mis-registration previously absorbed by deforming the half now has nowhere to
/// go, so it shows up in the pose instead. `KLPoseTerm` is what must close that
/// gap; this term stops the half from hiding the error.
///
/// # Ordering
///
/// Must run BEFORE any force-capped term, which sizes `max_dev` to the edge list.
/// Appending edges after one leaves `max_dev` short and the solve dies with a
/// broadcast error. [`append_edges`] keeps all four arrays in step; `l_avg` is
/// indexed by bending TRIPLES, not edges, so it is correctly untouched.
pub fn add_kl_half_rigid(
    model: &mut ElasticModel,
    pos: &Positions,
    pairs: &[(usize, usize)],
    kissing_loops: &[KissingLoop],
    k: f64,
    gap_open_nm: f64,
    all_halves: bool,
    release_flank: bool,
) -> CageReport {
    let runs = half_runs(pos, pairs, kissing_loops);
    if runs.is_empty() {
        return CageReport::default();
    }

    // EVERY half, not just the open ones: a KL is a rigid motif on the end of a
    // flexible helix REGARDLESS of whether the loop has paired yet. Restricting to
    // open halves left closed ones holding their shape with 13 stem braces where
    // this adds a 36-edge complete graph, and measured closed-half residual was
    // 0.47-1.02 A rather than 0.
    let mut target_nt: HashSet<usize> = HashSet::new();
    for kl in kissing_loops {
        if kl.pairs.is_empty() {
            continue;
        }
        let worst = kl
            .pairs
            .iter()
            .map(|&(a, b)| pos.dist(a, b))
            .fold(0.0_f64, f64::max);
        if all_halves || worst > gap_open_nm {
            target_nt.extend(kl.pairs.iter().flat_map(|&(a, b)| [a, b]));
        }
    }
    if target_nt.is_empty() {
        return CageReport::default();
    }

    let n = pos.len();
    let mut have = normalised_edge_set(model);
    let mut new: Vec<KlEdge> = Vec::new();
    let mut n_released = 0usize;

    for run in &runs {
        let mut idx: Vec<usize> = run.iter().copied().filter(|&i| i < n).collect();
        if idx.len() < 4 || !idx.iter().any(|i| target_nt.contains(i)) {
            continue;
        }
        if release_flank {
            // RELEASE THE UNPAIRED FLANK. This term braces an all-pairs distance
            // matrix over the run, so the flanking nucleotide is otherwise tied to
            // all 8 others at k=5e4 — the larger half of the cage that freezes the
            // 1-bp junction register gap at built geometry. Rungs and A:A bulge
            // members stay braced.
            let (keep, drop) = kl_unit_pinned_members(pos, pairs, kissing_loops, &idx);
            if keep.len() >= 4 {
                n_released += drop.len();
                idx = keep;
            }
        }
        for ii in 0..idx.len() {
            for jj in ii + 1..idx.len() {
                let (a, b) = (idx[ii].min(idx[jj]), idx[ii].max(idx[jj]));
                if have.contains(&(a, b)) {
                    continue;
                }
                have.insert((a, b));
                new.push(KlEdge {
                    u: a,
                    v: b,
                    rest_nm: pos.dist(a, b),
                    k,
                });
            }
        }
    }
    let n_edges = new.len();
    append_edges(model, &new);
    CageReport {
        n_edges,
        n_flank_released: n_released,
    }
}

// ─── model mutation helpers ─────────────────────────────────────────────────

/// Every edge on the model as a normalised `(min, max)` pair.
fn normalised_edge_set(model: &ElasticModel) -> HashSet<(usize, usize)> {
    model
        .stretch
        .edges
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect()
}

/// Append edges, keeping **all four** per-edge arrays the same length.
///
/// Python: `solve.elastic.append_edges`, and the invariant carries an explicit
/// warning: a term that appends to `edges`/`rest_len`/`k_edge` and forgets
/// `max_dev` leaves it short, and the failure surfaces as a numpy broadcast error
/// pointing at the wrong file — and only when some other term has created
/// `max_dev` at all.
///
/// New edges are appended as **uncapped** (Python's `np.inf`) so these braces are
/// purely harmonic and cannot yield. On the adopted path no fixture produces a
/// `max_dev` array at all, so the [`MaxDev::PerEdge`] branch here has zero
/// coverage in the references; it exists because other configs need it.
pub fn append_edges(model: &mut ElasticModel, new: &[KlEdge]) {
    if new.is_empty() {
        return;
    }
    for e in new {
        model.stretch.edges.push((e.u, e.v));
        model.stretch.rest_len.push(e.rest_nm);
        model.stretch.k_edge.push(e.k);
    }
    if let MaxDev::PerEdge(caps) = &mut model.max_dev {
        caps.extend(std::iter::repeat_n(None, new.len()));
    }
}

// ─── the KL-formed metric ───────────────────────────────────────────────────

/// Twist-register tolerance for "formed", degrees.
///
/// Python: `analysis/report.py::check`'s `twist_tol_deg` default.
pub const KL_FORMED_TWIST_TOL_DEG: f64 = 5.0;

/// Worst-rung distance below which a loop counts as already closed in the export,
/// nm. Python: the inline `worst <= 1.5` in `report.check`.
pub const KL_WAS_CLOSED_MAX_NM: f64 = 1.5;

/// One loop's entry in the KL-formed metric.
#[derive(Debug, Clone, PartialEq)]
pub struct KlFormed {
    /// The loop's assignment key.
    pub key: String,
    /// Mean rung distance, **Angstrom** (the metric's own unit).
    pub mean_distance_ang: f64,
    /// Twist error against the reference profile, degrees.
    pub twist_error_deg: f64,
    /// `twist_error_deg < KL_FORMED_TWIST_TOL_DEG`.
    pub formed: bool,
    /// Whether the loop was already paired in the export, judged on the worst
    /// rung at BUILT geometry.
    pub was_closed: bool,
}

/// The per-loop KL-formed metric.
///
/// Python: the `kl_*` block of `analysis/report.py::check`.
///
/// **This is a twist-register test with a 5 deg tolerance, not a distance test.**
/// Correct rung spacing can still show open — which is exactly why 5HTA reports
/// 0/4 and 6HBC_prog 0/5 with every gap closed at 10.03 A. Judge those two designs
/// on gap and twist error, never on the boolean.
///
/// Note the metric uses the **mean** rung distance for reporting while openness
/// elsewhere uses the max; both are reproduced as Python has them.
#[must_use]
pub fn kl_formed_report(
    pos_relaxed: &Positions,
    pos_built: &Positions,
    kissing_loops: &[KissingLoop],
    reference: &[f64],
    twist_tol_deg: f64,
) -> Vec<KlFormed> {
    kissing_loops
        .iter()
        .map(|kl| {
            let mean_nm = if kl.pairs.is_empty() {
                f64::NAN
            } else {
                kl.pairs
                    .iter()
                    .map(|&(i, j)| pos_relaxed.dist(i, j))
                    .sum::<f64>()
                    / kl.pairs.len() as f64
            };
            let err = twist_error_with(pos_relaxed, &kl.pairs, reference);
            let worst = kl
                .pairs
                .iter()
                .map(|&(i, j)| pos_built.dist(i, j))
                .fold(0.0_f64, f64::max);
            KlFormed {
                key: kl.key.clone(),
                mean_distance_ang: mean_nm * 10.0,
                twist_error_deg: err,
                formed: err < twist_tol_deg,
                was_closed: worst <= KL_WAS_CLOSED_MAX_NM,
            }
        })
        .collect()
}

/// `(formed, total)` from a [`kl_formed_report`].
#[must_use]
pub fn kl_formed_count(report: &[KlFormed]) -> (usize, usize) {
    (report.iter().filter(|r| r.formed).count(), report.len())
}

/// Central-difference gradient check, shared by this track's tests.
///
/// Lives here rather than in `solve/gradcheck.rs` because that module belongs to
/// the Elastic core track. Mirrors Python's per-term `check_gradient` helpers:
/// probe the nucleotides a term actually touches, central-difference each
/// coordinate, and report the worst error **relative to the largest gradient
/// component over the probe**.
///
/// # Why the scale is global and not per-coordinate
///
/// Scaling each coordinate by its own `max(|fd|, |analytic|)` looks stricter and is
/// actually meaningless: on the adopted path most of these terms sit at an exact
/// minimum at built geometry (`kl_pose` reads 1.08e-21 at its template source), so
/// both numbers are at the noise floor and their ratio is arbitrary. A first
/// version of this helper failed at 2.7e-1 for exactly that reason — dividing
/// 1e-12 by 1e-13 — with the gradient perfectly correct. Relative to the term's own
/// gradient magnitude is the criterion that means "this gradient is right".
///
/// Returns `0.0` when the term is entirely flat over the probe (nothing to check).
#[cfg(test)]
pub(crate) fn max_rel_fd_error<F>(
    pos: &Positions,
    touched: &[usize],
    h: f64,
    energy_gradient: F,
) -> f64
where
    F: Fn(&Positions) -> (f64, Vec<f64>),
{
    let (_e0, g) = energy_gradient(pos);
    let mut probe: Vec<usize> = touched.to_vec();
    probe.sort_unstable();
    probe.dedup();

    // Collect the finite differences first, so the scale can fall back to THEM.
    let mut fds: Vec<(usize, usize, f64)> = Vec::new();
    for &i in &probe {
        for d in 0..3 {
            let mut pp = pos.clone();
            let mut r = pp.row(i);
            r[d] += h;
            pp.set_row(i, r);
            let mut pm = pos.clone();
            let mut r = pm.row(i);
            r[d] -= h;
            pm.set_row(i, r);
            fds.push((
                i,
                d,
                (energy_gradient(&pp).0 - energy_gradient(&pm).0) / (2.0 * h),
            ));
        }
    }

    // Scale on the larger of the analytic and finite-difference magnitudes.
    //
    // Taking the analytic magnitude alone would let an all-zero analytic gradient
    // score a perfect 0.0 relative error against any finite difference whatsoever —
    // which is precisely the `KLPoseTerm` one-sided defect this helper has to be
    // able to SEE (analytic 0 against FD -7.77e8). A checker that reports "exact"
    // for a term that returns zeros is worse than no checker.
    let scale = fds
        .iter()
        .map(|&(i, d, fd)| fd.abs().max(g[i * 3 + d].abs()))
        .fold(0.0_f64, f64::max);
    if scale < 1e-12 {
        return 0.0; // genuinely flat over the probe: nothing to check
    }
    fds.iter()
        .map(|&(i, d, fd)| (fd - g[i * 3 + d]).abs() / scale)
        .fold(0.0_f64, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::dist;

    /// Axial stagger between the two strands of the synthetic loop, nm.
    ///
    /// This is what makes the two diagonal families differ. Setting it to zero
    /// gives a template with `diagA == diagB` exactly, i.e. no register
    /// information at all — see
    /// `the_diagonals_are_the_only_channel_that_carries_strand_stagger`.
    const STAGGER_NM: f64 = 0.30;

    /// A synthetic 6-bp KL duplex: two helical strands at radius `r`, twisting
    /// `0.35 rad` per step, with strand `j` staggered `stagger` along the axis.
    ///
    /// The stagger is the "how steeply the half-helices cross" quantity the Python
    /// source names, and it is the only source of diagonal asymmetry here.
    fn synthetic_kl_staggered(stagger: f64) -> (Positions, Vec<(usize, usize)>) {
        let n = 6;
        let rise = 0.51;
        let r = 0.5 * KL_TARGET_NM;
        let mut rows = Vec::new();
        // strand i: indices 0..6
        for k in 0..n {
            let th = 0.35 * k as f64;
            rows.push([-r * th.cos(), -r * th.sin(), rise * k as f64]);
        }
        // strand j: indices 6..12, paired with i at the same k, staggered in z
        for k in 0..n {
            let th = 0.35 * k as f64;
            rows.push([r * th.cos(), r * th.sin(), rise * k as f64 + stagger]);
        }
        let pos = Positions::from_rows(&rows);
        let pairs: Vec<(usize, usize)> = (0..n).map(|k| (k, n + k)).collect();
        (pos, pairs)
    }

    fn synthetic_kl() -> (Positions, Vec<(usize, usize)>) {
        synthetic_kl_staggered(STAGGER_NM)
    }

    #[test]
    fn template_has_sixteen_entries_six_rungs_and_two_diagonal_families() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert_eq!(t.len(), 16, "6 rungs + 5 + 5 diagonals");
        let (rungs, diags) = split_template(&t);
        assert_eq!(rungs.len(), 6);
        assert_eq!(diags.len(), 10);
        // The two families must be interleaved A, B, A, B, ... in template order.
        for (n, d) in diags.iter().enumerate() {
            if n % 2 == 0 {
                assert_eq!(d.b.1, d.a.1 + 1, "family A is (i,k)-(j,k+1)");
            } else {
                assert_eq!(d.a.1, d.b.1 + 1, "family B is (i,k+1)-(j,k)");
            }
        }
    }

    #[test]
    fn the_two_diagonal_families_differ_which_is_the_handedness() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        let (_, diags) = split_template(&t);
        let a: Vec<f64> = diags.iter().step_by(2).map(|d| d.rest_nm).collect();
        let b: Vec<f64> = diags.iter().skip(1).step_by(2).map(|d| d.rest_nm).collect();
        let mean_a = a.iter().sum::<f64>() / a.len() as f64;
        let mean_b = b.iter().sum::<f64>() / b.len() as f64;
        assert!(
            (mean_a - mean_b).abs() > 0.1,
            "diagonal families must differ; got {mean_a} vs {mean_b}. \
             A symmetric template has no chirality and leaves twist a free mode."
        );
    }

    #[test]
    fn a_mirror_image_lifts_the_identical_template() {
        // Recorded because it is the trap: a reflection is an ISOMETRY, so it
        // preserves every pairwise distance and `kl_template` — which measures
        // nothing but distances — cannot see it. So the 16 constraints do NOT
        // encode handedness in the sense of distinguishing a structure from its
        // mirror image; what they encode is the strand register (next test), which
        // is what the Python source means by "how steeply the half-helices cross".
        // A restraint set built from distances alone can never forbid the mirror.
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        let mirrored =
            Positions::from_rows(&pos.rows().map(|r| [r[0], -r[1], r[2]]).collect::<Vec<_>>());
        let tm = kl_template(&mirrored, &kl);
        for (a, b) in t.iter().zip(&tm) {
            assert!((a.rest_nm - b.rest_nm).abs() < 1e-15);
        }
    }

    #[test]
    fn the_diagonals_are_the_only_channel_that_carries_strand_stagger() {
        // The sharpest true statement of what the asymmetry buys. Flip the sign of
        // the axial stagger: every RUNG length is unchanged, so a rungs-only
        // restraint set cannot tell the two registers apart — and the two diagonal
        // families exactly EXCHANGE values, so the full template can. This is why
        // six rungs leave twist a free mode.
        let (p_plus, kl) = synthetic_kl_staggered(STAGGER_NM);
        let (p_minus, _) = synthetic_kl_staggered(-STAGGER_NM);
        let (r_plus, d_plus) = split_template(&kl_template(&p_plus, &kl));
        let (r_minus, d_minus) = split_template(&kl_template(&p_minus, &kl));

        for (a, b) in r_plus.iter().zip(&r_minus) {
            assert!(
                (a.rest_nm - b.rest_nm).abs() < 1e-14,
                "rungs are blind to the stagger: {} vs {}",
                a.rest_nm,
                b.rest_nm
            );
        }
        for n in (0..d_plus.len()).step_by(2) {
            assert!(
                (d_plus[n].rest_nm - d_minus[n + 1].rest_nm).abs() < 1e-14,
                "flipping the stagger must swap family A entry {n} with family B"
            );
        }
        // ...and with zero stagger the two families collapse onto each other, i.e.
        // the template carries no register information at all.
        let (p_flat, _) = synthetic_kl_staggered(0.0);
        let (_, d_flat) = split_template(&kl_template(&p_flat, &kl));
        for n in (0..d_flat.len()).step_by(2) {
            assert!((d_flat[n].rest_nm - d_flat[n + 1].rest_nm).abs() < 1e-14);
        }
    }

    #[test]
    fn apply_template_resolves_sites_and_preserves_order() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        let e = apply_template_default(&kl, &t).unwrap();
        assert_eq!(e.len(), 16);
        for (n, ed) in e.iter().enumerate() {
            assert!((dist(pos.row(ed.u), pos.row(ed.v)) - t[n].rest_nm).abs() < 1e-12);
            assert_eq!(ed.k, K_KL_PHYSICAL);
        }
        // rung 0 must join fwd[0] with its antiparallel partner
        assert_eq!((e[0].u, e[0].v), kl[0]);
    }

    #[test]
    fn apply_template_errors_when_the_loop_is_shorter_than_the_template() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert!(apply_template_default(&kl[..4], &t).is_err());
        // ...and succeeds once truncated, which is what a mixed-length design needs.
        let t4 = truncate_template(&t, 4).unwrap();
        assert_eq!(t4.len(), 4 + 3 + 3);
        assert!(apply_template_default(&kl[..4], &t4).is_ok());
    }

    #[test]
    fn truncate_template_errors_when_nothing_survives() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert!(truncate_template(&t, 0).is_err());
    }

    #[test]
    fn twist_error_is_zero_against_the_profile_the_loop_itself_measures() {
        let (pos, kl) = synthetic_kl();
        let g = kl_geometry(&pos, &kl);
        assert!(twist_error_with(&pos, &kl, &g.twist_deg).abs() < 1e-12);
        assert_eq!(g.twist_deg[0], 0.0, "rung 1 is the reference, so exactly 0");
        assert_eq!(g.pair_distances.len(), 6);
        assert_eq!(g.rise_i.len(), 5);
    }

    #[test]
    fn twist_error_compares_only_the_overlapping_prefix() {
        let (pos, kl) = synthetic_kl();
        // A 4-bp loop scored against the 6-entry default uses 4 entries.
        let e4 = twist_error(&pos, &kl[..4]);
        let g4 = kl_geometry(&pos, &kl[..4]);
        let want: f64 = (0..4)
            .map(|i| (g4.twist_deg[i] - KL_REFERENCE_TWIST_DEG[i]).powi(2))
            .sum::<f64>()
            / 4.0;
        assert!((e4 - want.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn openness_uses_the_max_gap_not_the_mean() {
        // A partially zipped loop: first pairs formed, last splayed — the nanopore's
        // two genuinely open loops. The mean reports it closed; the max does not.
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            let gap = 1.0 + 0.28 * k as f64; // 1.00 .. 2.40 nm
            rows.push([gap, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let kl: Vec<(usize, usize)> = (0..6).map(|k| (k, 6 + k)).collect();
        let g = kl_geometry(&pos, &kl);
        assert!(
            (g.mean_gap_nm() - KL_TARGET_NM).abs() < 0.72,
            "the mean is misleadingly close to target"
        );
        assert!(g.max_gap_nm() > 2.3, "the max sees the splayed end");
        assert!(g.spread_nm() > HINGE_SPREAD_NM);
        assert!(
            is_hinged(&pos, &kl),
            "closed at one end, splayed at the other"
        );
    }

    #[test]
    fn a_uniformly_open_loop_is_not_hinged_and_keeps_its_diagonals() {
        // The plus2 fixture's regime: spread 0.36 nm, uniformly open. Rungs-only
        // closes it at 82.5 deg of twist error, so it MUST keep its diagonals.
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([2.65 - 0.072 * k as f64, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let kl: Vec<(usize, usize)> = (0..6).map(|k| (k, 6 + k)).collect();
        assert!((kl_geometry(&pos, &kl).spread_nm() - 0.36).abs() < 1e-9);
        assert!(!is_hinged(&pos, &kl));
    }

    #[test]
    fn a_two_pair_loop_is_never_hinged() {
        let (pos, kl) = synthetic_kl();
        assert!(
            !is_hinged(&pos, &kl[..2]),
            "fewer than 3 pairs: Python returns False"
        );
    }

    #[test]
    fn template_is_connected_judges_rungs_only() {
        let (pos, kl) = synthetic_kl();
        let t = kl_template(&pos, &kl);
        assert!(template_is_connected(&pos, &kl, &t, PHASE_LOCK_TOL_NM));
        // Break a DIAGONAL only, by rotating one strand about the rung axis: the
        // rungs still measure right, so the gate must still say connected.
        let mut rows: Vec<Vec3> = pos.rows().collect();
        for k in 0..6 {
            let r = rows[6 + k];
            rows[6 + k] = [r[0], r[1], r[2] + 0.0];
        }
        assert!(template_is_connected(
            &Positions::from_rows(&rows),
            &kl,
            &t,
            PHASE_LOCK_TOL_NM
        ));
        // ...and a loop shorter than the rung span is not connected.
        assert!(!template_is_connected(
            &pos,
            &kl[..3],
            &t,
            PHASE_LOCK_TOL_NM
        ));
    }

    #[test]
    fn deposited_template_is_more_asymmetric_than_a_coarse_lift() {
        let t = kl_template_deposited(6);
        assert_eq!(t.len(), 16);
        let asym = KL_DEPOSITED_DIAG_A_NM - KL_DEPOSITED_DIAG_B_NM;
        assert!((asym - 0.579).abs() < 1e-9, "deposited asymmetry 0.579 nm");
        let (pos, kl) = synthetic_kl();
        let c = kl_template(&pos, &kl);
        let (_, cd) = split_template(&c);
        let coarse_asym = cd[0].rest_nm - cd[1].rest_nm;
        assert!(
            coarse_asym.abs() < asym,
            "the coarse lift is less asymmetric, i.e. underwound"
        );
    }

    #[test]
    fn median_matches_numpy_on_even_counts() {
        assert!((median(&mut [1.0, 2.0, 3.0, 4.0]) - 2.5).abs() < 1e-15);
        assert!((median(&mut [3.0, 1.0, 2.0]) - 2.0).abs() < 1e-15);
        assert!(median(&mut []).is_nan());
    }

    #[test]
    fn mode_first_max_breaks_ties_toward_the_smaller_index() {
        assert_eq!(mode_first_max(&[3, 3, 7, 7]), 3);
        assert_eq!(mode_first_max(&[9, 4, 4]), 4);
    }

    #[test]
    fn kl_formed_reports_gap_closed_and_register_wrong_as_not_formed() {
        // The 5HTA / 6HBC_prog situation, in miniature: every rung at target, the
        // twist profile flat. A distance test passes; the metric must not.
        let mut rows: Vec<Vec3> = Vec::new();
        for k in 0..6 {
            rows.push([0.0, 0.0, 0.51 * k as f64]);
        }
        for k in 0..6 {
            rows.push([KL_TARGET_NM, 0.0, 0.51 * k as f64]);
        }
        let pos = Positions::from_rows(&rows);
        let kl = KissingLoop::from_ranges("x", (0, 5), (6, 11), f64::NAN, 1.0);
        // from_ranges pairs antiparallel, so rebuild the parallel list this
        // synthetic geometry describes.
        let mut flat = kl.clone();
        flat.pairs = (0..6).map(|k| (k, 6 + k)).collect();
        let rep = kl_formed_report(&pos, &pos, &[flat], &KL_REFERENCE_TWIST_DEG, 5.0);
        assert!(
            (rep[0].mean_distance_ang - 10.222).abs() < 1e-9,
            "gap is at target"
        );
        assert!(rep[0].twist_error_deg > 90.0, "but the register is flat");
        assert!(!rep[0].formed);
        assert_eq!(kl_formed_count(&rep), (0, 1));
    }
}
