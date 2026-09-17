//! Helix curvature: how far the duplex axis turns per base-pair step.
//!
//! The truss constrains only distances inside a step, and a step can turn without
//! changing any of them, so axis curvature is otherwise unpriced. Stiffness comes from
//! the dsRNA bending persistence length; above [`CURV_THRESHOLD_DEG`] a quartic wall
//! rises to [`CURV_CEILING_DEG`], the largest turn the atomistic exporter can build.
//!
//! [`CurvScale`] chooses the scale the rate is read at, and it is the choice that
//! decides whether the wall prices coherent bending or site roughness.
//!
//! Angles are radians internally and degrees at the reporting surface.
//!
//! Long-form notes: docs/term_reference.md

use crate::geom::{dot, norm, sub, Positions, Vec3};
use crate::linalg::{add, cross, scale};

/// Rise per base pair, nm.
pub const RISE_NM: f64 = crate::solve::twist::RISE_NM;

/// Thermal energy, pN*nm — the value `units::EI_SSRNA` is written against.
pub const KT_PN_NM: f64 = 4.28;

/// dsRNA bending persistence length, nm.
pub const LP_NM: f64 = 60.0;

/// dsRNA bending modulus, pN*nm^2: `B = kT * Lp`.
pub const B_BEND: f64 = KT_PN_NM * LP_NM;

/// Weight of the middle axis estimate in the three-term comb, `-2 cos(2 * twist)`.
///
/// The single-window axis carries a bend-phase error at TWICE the helical frequency
/// (period 5.5 steps), which is what makes a raw rung-cross-product reading swing
/// between 0 and 2x the true curvature. Weights `(1, w, 1)` at one-step spacing sum
/// that harmonic to `w + 2 cos(2 * twist)`, so this value cancels it identically.
/// From `model::aform::TWIST_DEG` = 32.73 deg, which is the twist the rung phase
/// advances by per step. Guarded against that constant by
/// `the_comb_weight_is_the_second_harmonic_of_the_a_form_twist`.
///
/// The measured screw twist of `aform::s_fwd` is 32.7009 deg, which would give
/// -0.832_504; the 0.2% difference moves the gain by 3e-4 and the declared A-form
/// target is the documented value, so it is the one taken.
pub const AXIS_COMB_W: f64 = -0.830_656_828_7;

/// Consecutive base pairs one PER-STEP curvature reading spans.
///
/// Three rungs per axis estimate, three estimates per comb, two combs per reading.
/// A kink at one step therefore reaches readings up to two steps either side of it.
pub const CURV_WINDOW_BP: usize = 6;

/// Consecutive base pairs one COHERENT curvature reading spans — one helical turn.
///
/// A-form advances 32.73 deg of twist per step, so 11 steps is 360 deg and a window
/// this long averages the rung phase over a whole turn. The two combs it reduces to
/// sit 6 steps apart ([`CurvScale::baseline_steps`]), which is the length the net
/// axis turn is divided by.
pub const CURV_COHERENT_WINDOW_BP: usize = 11;

/// Longest window either scale uses, for stack array sizing.
pub const CURV_WINDOW_MAX_BP: usize = CURV_COHERENT_WINDOW_BP;

/// Window axes at [`CURV_WINDOW_MAX_BP`]: one per consecutive pair of rung differences.
const CURV_AXES_MAX: usize = CURV_WINDOW_MAX_BP - 2;

/// Combs at [`CURV_WINDOW_MAX_BP`]: one per three consecutive window axes.
const CURV_COMBS_MAX: usize = CURV_WINDOW_MAX_BP - 4;

/// What the calibrated observable is reduced to before the wall reads it.
///
/// Both scales use the SAME comb axis estimator and the SAME derived threshold and
/// ceiling; they differ only in how far apart the two combs a reading compares are.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CurvScale {
    /// Adjacent combs: the axis turn across ONE base-pair step.
    ///
    /// HIGH-PASS. Independent per-site scatter of 0.005 nm on a straight built stack
    /// reads as a median 7.5 deg/step, and on a bent stack the per-window readings sum
    /// to many times the net axis turn, so the wall prices site roughness rather than
    /// coherent bending. Kept for comparison, not for use.
    PerStep,
    /// The window's NET axis turn divided by the steps between the two combs.
    ///
    /// The per-step readings of a window are rotation vectors whose sum telescopes to
    /// this endpoint difference, so this is the mean rate of the window's actual axis
    /// turn rather than the sum of per-window magnitudes. Incoherent site scatter
    /// cancels in that sum; a coherent bend does not.
    #[default]
    Coherent,
}

impl CurvScale {
    /// Every accepted name, in the order a panel offers them.
    pub const NAMES: [&'static str; 2] = ["coherent", "per_step"];

    /// The config name.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Coherent => Self::NAMES[0],
            Self::PerStep => Self::NAMES[1],
        }
    }

    /// Parse a config name.
    ///
    /// # Errors
    /// [`crate::Error::Inconsistent`] for anything but a name in [`Self::NAMES`].
    pub fn parse(s: &str) -> crate::Result<Self> {
        match s {
            "coherent" => Ok(Self::Coherent),
            "per_step" => Ok(Self::PerStep),
            other => Err(crate::Error::Inconsistent(format!(
                "curvature_scale = {other:?} is not one of {:?}",
                Self::NAMES
            ))),
        }
    }

    /// Base pairs one window spans.
    #[must_use]
    pub fn window_bp(self) -> usize {
        match self {
            Self::PerStep => CURV_WINDOW_BP,
            Self::Coherent => CURV_COHERENT_WINDOW_BP,
        }
    }

    /// Combs one window reduces to: three window axes each, one axis apart.
    #[must_use]
    pub fn n_combs(self) -> usize {
        self.window_bp() - 4
    }

    /// Base-pair steps between the first and last comb — what the net turn divides by.
    #[must_use]
    pub fn baseline_steps(self) -> usize {
        self.n_combs() - 1
    }
}

/// Shortest stack that yields a PER-STEP reading, base pairs — one window's worth.
pub const MIN_CURV_BP: usize = CURV_WINDOW_BP;

/// Gain of the comb observable against true axis curvature.
///
/// Median over bend phase of the reading on a duplex bent at a known uniform rate,
/// 0.5 to 8 deg/bp. Folded into [`K_CURV`] as `1 / gain^2`, as `twist::TWIST_OBS_GAIN` is.
pub const CURV_OBS_GAIN: f64 = 0.995;

/// Per-step curvature stiffness, pN*nm/rad^2: `B / h`, in the observable's coordinate.
pub const K_CURV: f64 = (B_BEND / RISE_NM) / (CURV_OBS_GAIN * CURV_OBS_GAIN);

/// Curvature the harmonic carries alone, degrees per step.
///
/// The thermal scale at the scale that matters for back-mapping: an 11-bp segment
/// (3.09 nm) has rms bend `sqrt(L / Lp)` = 13.0 deg, or 1.18 deg per step spread
/// coherently. Below this a stack is doing nothing a duplex does not do at 300 K.
pub const CURV_THRESHOLD_DEG: f64 = 1.2;

/// Curvature the wall makes prohibitive, degrees per step.
///
/// Inner-fibre compression, which binds well before arc injectivity does. Bending at
/// curvature `k` scales every axial spacing at radial offset `r` on the inside of the
/// bend by `(1 - k*r)`. The one covalent distance here with an established physical
/// floor is the backbone step: `units::COVALENT_STEP_LOWER_NM` 0.40 against
/// `units::COVALENT_STEP_MEDIAN_NM` 0.51 leaves 21.57% of compression available.
/// Requiring no more than that of the extreme fibre of the ATOMISTIC duplex — the
/// criterion is whether a PDB can be built, not whether coarse sites can be placed —
/// at its measured radial extent 1.102 nm (largest heavy-atom offset from the axis
/// over the 11-bp pieces of an exported duplex, the same quantity
/// `rnatwine_pdb::place`'s `radial_extent` takes):
///
/// `k <= 0.215_686 / 1.102 = 0.195_7 rad/nm`, and `h * k = 0.055_0 rad = 3.15 deg`.
///
/// Applying the same allowance at the COARSE backbone radius 0.755 nm instead would
/// give 4.60 deg/step; the atomistic fibre is the back-mappable one and is taken.
/// `rnatwine_pdb::place::bend_bound_deg`'s arc-injectivity limit is 7.8-8.3 deg/step
/// over 4 to 11 bp, so compression binds first by a factor of ~2.5.
pub const CURV_CEILING_DEG: f64 = 3.15;

/// Wall energy at the ceiling, pN*nm — 100 kT, a barrier rather than a constraint.
pub const CURV_WALL_CEIL_PN_NM: f64 = 100.0 * KT_PN_NM;

/// Rung-cross-product norm at which a window's axis is numerically absent, nm^2.
///
/// Below this the cross product is round-off and even its sign is meaningless. It is a
/// floor on the arithmetic, not the criterion for using a window — that is
/// [`AXIS_COND_LO`], which sits at 1.44e-4 nm^2, six decades above it.
pub const CURV_DEGENERATE_NM2: f64 = 1.0e-10;

/// Cross product of two consecutive rung differences on an ideal A-form step, nm^2.
///
/// The unit the axis-estimate conditioning is measured in. Derived from the five duplex
/// parameters: the rung's axial component is common to both rungs and cancels in the
/// difference, so `|g| = 4 r_bb sin(delta/2) sin(tau/2)` = 0.5550 nm and the two
/// differences are separated by the twist `tau`, giving `|g|^2 sin(tau)`. Guarded
/// against `model::helixfit`'s constants by
/// `the_a_form_cross_product_is_the_conditioning_unit`.
pub const AXIS_CROSS_AFORM_NM2: f64 = 0.166_565;

/// Thermal twist fluctuation of one base-pair step, degrees.
///
/// `sqrt(kT h / C)` from the twist term's own torsional modulus
/// [`crate::solve::twist::C_TORSION`] and rise: the angle a duplex step's twist wanders
/// by at 300 K. A-form's 32.73 deg is 10.8 of these.
pub const TWIST_THERMAL_SIGMA_DEG: f64 = 3.037_2;

/// Conditioning at and below which a window carries no axis and is not priced.
///
/// The angle between two consecutive rung differences IS the local helical twist, and
/// the cross product of them is the window axis. At zero twist the two are parallel: the
/// axis has no direction, and the cross product REVERSES as the twist passes through
/// zero, so the reading jumps to 180 deg/step and the energy with it. Measured on a
/// synthetic stack built at 8 deg of twist per step, a 0.02 nm displacement of one site
/// takes the reading from 0 to 180 deg/step and adds 2954 pN*nm per window — a
/// discontinuity the line search cannot cross, and the reason a harmonic on this
/// observable tore two panel designs apart while the wall, whose gradient is zero almost
/// everywhere, never met it.
///
/// Placed at ONE thermal twist fluctuation ([`TWIST_THERMAL_SIGMA_DEG`]): a step whose
/// twist is within one fluctuation of zero is within one fluctuation of reversing, so
/// its axis sign is not determined. Expressed in units of [`AXIS_CROSS_AFORM_NM2`], and
/// guarded by `the_taper_band_is_the_thermal_twist_fluctuation`.
pub const AXIS_COND_LO: f64 = 0.000_866_98;

/// Conditioning at and above which a window is priced at full stiffness.
///
/// Five thermal fluctuations of twist, 15.19 deg per step — a twist that far from zero
/// is not a fluctuation. A-form's own conditioning is 1.0 by construction, 9.4x above
/// this edge, so no window of a duplex the design drew is tapered at all: measured
/// across the ten-design panel, the smallest BUILT conditioning is reported on the
/// `axis bend` line.
pub const AXIS_COND_HI: f64 = 0.106_557;

/// Stages the wall's ceiling energy is raised through before the final relax.
///
/// Same shape and the same three decades as [`crate::solve::cageramp::CAGE_RAMP_STAGES`],
/// for the same reason: the wall is stiff enough that a structure which has to reorganise
/// globally cannot do it with the wall already rigid. The line search collapses at the
/// first step and the run exits near its built coordinates. Softening the wall by three
/// decades lets the reorganisation happen, then the wall is restored to full strength for
/// the final relax, which is the one that is reported.
pub const CURV_RAMP_STAGES: [f64; 3] = [1e-3, 1e-2, 1e-1];

/// Iteration cap per ramp stage, as [`crate::solve::cageramp::CAGE_RAMP_STAGE_MAXITER`].
pub const CURV_RAMP_STAGE_MAXITER: usize = 3000;

/// What one wall-continuation stage did, mirroring `cageramp::RampStage`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurvRampStage {
    /// Multiplier on [`CURV_WALL_CEIL_PN_NM`] this stage ran at.
    pub scale: f64,
    /// Iterations the stage took.
    pub n_iter: usize,
    /// Energy at the end of the stage, pN*nm.
    pub energy: f64,
    /// How the stage terminated.
    pub termination: crate::model::Termination,
}

/// One curvature reading: the pair indices `(a, b)` its window spans.
///
/// Fixed capacity so the energy path allocates nothing; `n_bp` says how much of
/// `pairs` is live and comes from [`CurvScale::window_bp`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CurvWindow {
    /// The window's base pairs, 5' to 3' along the segment.
    pub pairs: [(usize, usize); CURV_WINDOW_MAX_BP],
    /// Live length of [`Self::pairs`], base pairs.
    pub n_bp: usize,
}

impl CurvWindow {
    /// The live base pairs.
    #[must_use]
    pub fn bp(&self) -> &[(usize, usize)] {
        &self.pairs[..self.n_bp]
    }

    /// Combs this window reduces to.
    #[must_use]
    pub fn n_combs(&self) -> usize {
        self.n_bp - 4
    }

    /// Steps between the first and last comb — what the net turn divides by.
    #[must_use]
    pub fn baseline_steps(&self) -> usize {
        self.n_combs() - 1
    }
}

/// Windows to restrain, and the base-pair steps each reading spans.
///
/// The span runs between the two reduced combs' centres, so a reading names interior
/// steps of its stack; the outermost two steps of every stack carry none.
/// `exclude_pairs` drops a window touching any of them.
#[must_use]
pub fn curv_windows(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    min_bp: usize,
    scale: CurvScale,
) -> Vec<(CurvWindow, (usize, usize))> {
    let ex: std::collections::HashSet<(usize, usize)> =
        exclude_pairs.iter().map(|&(i, j)| (i.min(j), i.max(j))).collect();
    let wbp = scale.window_bp();
    let mut out = Vec::new();
    for seg in segments {
        if seg.len() < min_bp.max(wbp) {
            continue;
        }
        for j in 0..=seg.len() - wbp {
            let mut w = CurvWindow { pairs: [(0, 0); CURV_WINDOW_MAX_BP], n_bp: wbp };
            w.pairs[..wbp].copy_from_slice(&seg[j..j + wbp]);
            if w.bp().iter().any(|&(a, b)| ex.contains(&(a.min(b), a.max(b)))) {
                continue;
            }
            // Comb t is centred on pair t+2, so the first and last sit at j+2 and
            // j+2+baseline.
            out.push((w, (j + 2, j + 2 + scale.baseline_steps())));
        }
    }
    out
}

/// Cut each stack where its BUILT reading says the duplex register does not continue.
///
/// The seam merge joins two stacks that stack end to end at the built geometry, but end-
/// to-end stacking does not make the pairing register continue: where it does not, a
/// window spanning the join reads a turn no duplex step makes — 87 to 95 deg/step on the
/// panel's largest designs. Such a window is not a bend to be priced or a bend to be
/// declined; the stack simply ends there. Cutting the run at the step the reading is
/// attributed to leaves each piece a single register, which is what the observable and
/// the rod energy both assume.
///
/// Cuts are found at [`CurvScale::PerStep`], the finest attribution available: a
/// coherent window spans six steps and cannot say which one broke. Returns the split
/// segments and the number of cuts made.
#[must_use]
pub fn split_at_register_breaks(
    segments: &[Vec<(usize, usize)>],
    exclude_pairs: &[(usize, usize)],
    pos_built: &Positions,
    max_deg: f64,
) -> (Vec<Vec<(usize, usize)>>, usize) {
    let mut out = Vec::with_capacity(segments.len());
    let mut n_cut = 0;
    for seg in segments {
        // `curv_windows` names its steps by index within the segment it was given, so
        // offer one segment at a time and the indices are this segment's.
        let ws = curv_windows(
            std::slice::from_ref(seg),
            exclude_pairs,
            CurvScale::PerStep.window_bp(),
            CurvScale::PerStep,
        );
        let mut cuts: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        for (w, (lo, _)) in &ws {
            let broken = match curvature(pos_built, w) {
                Some(phi) => phi.to_degrees() > max_deg,
                None => true,
            };
            if broken {
                // The reading spans the step from pair `lo` to pair `lo + 1`, so the
                // piece boundary falls between them.
                cuts.insert(lo + 1);
            }
        }
        if cuts.is_empty() {
            out.push(seg.clone());
            continue;
        }
        n_cut += cuts.len();
        let mut start = 0;
        for &c in &cuts {
            out.push(seg[start..c].to_vec());
            start = c;
        }
        out.push(seg[start..].to_vec());
    }
    (out, n_cut)
}

/// Unit vector, or `None` when the input is shorter than `eps`.
fn unit(v: Vec3, eps: f64) -> Option<(Vec3, f64)> {
    let n = norm(v);
    if n < eps {
        None
    } else {
        Some((scale(v, 1.0 / n), n))
    }
}

/// `d(u_hat . t)/d(u)` for a unit vector `u_hat = u/|u|` and a fixed `t`.
fn d_unit_dot(u_hat: Vec3, u_len: f64, t: Vec3) -> Vec3 {
    let s = dot(u_hat, t);
    scale(sub(t, scale(u_hat, s)), 1.0 / u_len)
}

/// Smoothstep taper on one axis estimate's conditioning, and its derivative.
///
/// C1 at both edges — value and slope both zero at [`AXIS_COND_LO`] and both flat at
/// [`AXIS_COND_HI`] — so a window entering or leaving the band moves the energy and the
/// gradient continuously. A hard cut would not: it would step the energy by the whole of
/// that window's contribution.
fn cond_taper(r: f64) -> (f64, f64) {
    if r <= AXIS_COND_LO {
        return (0.0, 0.0);
    }
    let span = AXIS_COND_HI - AXIS_COND_LO;
    if r >= AXIS_COND_HI {
        return (1.0, 0.0);
    }
    let x = (r - AXIS_COND_LO) / span;
    (x * x * (3.0 - 2.0 * x), 6.0 * x * (1.0 - x) / span)
}

/// The comb axes of one window and the intermediate vectors its gradient needs.
///
/// Every array is sized for [`CURV_WINDOW_MAX_BP`]; only the leading entries a window
/// of `n_bp` pairs defines are written.
pub(crate) struct WindowAxes {
    /// Rung vectors of the window's pairs.
    rung: [Vec3; CURV_WINDOW_MAX_BP],
    /// Rung differences, one per consecutive pair of rungs.
    g: [Vec3; CURV_WINDOW_MAX_BP - 1],
    /// Unit window axes and their pre-normalisation lengths, one per three rungs.
    ahat: [Vec3; CURV_AXES_MAX],
    alen: [f64; CURV_AXES_MAX],
    /// Each axis estimate's conditioning, in units of [`AXIS_CROSS_AFORM_NM2`].
    cond: [f64; CURV_AXES_MAX],
    /// Taper factor and its derivative in the conditioning, one per axis.
    taper: [f64; CURV_AXES_MAX],
    dtaper: [f64; CURV_AXES_MAX],
    /// The combs, normalised, and their pre-normalisation lengths.
    chat: [Vec3; CURV_COMBS_MAX],
    clen: [f64; CURV_COMBS_MAX],
    /// Product of every axis taper — what the window's energy is multiplied by.
    weight: f64,
}

impl WindowAxes {
    /// The window's energy weight: 1 on a duplex, 0 where no axis is determined.
    pub(crate) fn weight(&self) -> f64 {
        self.weight
    }

    /// Smallest axis conditioning in the window, in units of [`AXIS_CROSS_AFORM_NM2`].
    pub(crate) fn min_cond(&self, w: &CurvWindow) -> f64 {
        self.cond[..w.n_bp - 2].iter().copied().fold(f64::INFINITY, f64::min)
    }

    /// Smallest comb norm in the window, relative to the value three aligned axes give.
    pub(crate) fn min_comb(&self, w: &CurvWindow) -> f64 {
        self.clen[..w.n_combs()].iter().copied().fold(f64::INFINITY, f64::min) / (2.0 + AXIS_COMB_W)
    }
}

/// Axes of one window, or `None` at a degenerate window.
pub(crate) fn window_axes(pos: &Positions, w: &CurvWindow) -> Option<WindowAxes> {
    let (n_bp, n_axes, n_combs) = (w.n_bp, w.n_bp - 2, w.n_combs());
    let mut rung = [[0.0; 3]; CURV_WINDOW_MAX_BP];
    for (t, &(a, b)) in w.bp().iter().enumerate() {
        rung[t] = sub(pos.row(b), pos.row(a));
    }
    // Rung DIFFERENCES are what carry the axis: they cancel the base-pair inclination
    // exactly, and stay transverse under any twist profile, so the observable is blind
    // to twist by construction rather than by calibration.
    let mut g = [[0.0; 3]; CURV_WINDOW_MAX_BP - 1];
    for t in 0..n_bp - 1 {
        g[t] = sub(rung[t + 1], rung[t]);
    }
    let mut ahat = [[0.0; 3]; CURV_AXES_MAX];
    let mut alen = [0.0; CURV_AXES_MAX];
    let mut cond = [0.0; CURV_AXES_MAX];
    let (mut taper, mut dtaper) = ([0.0; CURV_AXES_MAX], [0.0; CURV_AXES_MAX]);
    let mut weight = 1.0;
    for t in 0..n_axes {
        let (u, n) = unit(cross(g[t], g[t + 1]), CURV_DEGENERATE_NM2)?;
        ahat[t] = u;
        alen[t] = n;
        cond[t] = n / AXIS_CROSS_AFORM_NM2;
        let (s, ds) = cond_taper(cond[t]);
        taper[t] = s;
        dtaper[t] = ds;
        weight *= s;
    }
    let mut chat = [[0.0; 3]; CURV_COMBS_MAX];
    let mut clen = [0.0; CURV_COMBS_MAX];
    for t in 0..n_combs {
        let s = add(add(ahat[t], scale(ahat[t + 1], AXIS_COMB_W)), ahat[t + 2]);
        let (u, n) = unit(s, 1.0e-6)?;
        chat[t] = u;
        clen[t] = n;
    }
    Some(WindowAxes { rung, g, ahat, alen, cond, taper, dtaper, chat, clen, weight })
}

/// Curvature of one window, radians PER STEP, or `None` at a degenerate window.
///
/// The angle between the first and last comb divided by the steps between their
/// centres. At [`CurvScale::PerStep`] that divisor is 1 and the reading is the turn
/// across a single step; at [`CurvScale::Coherent`] it is the window's net axis turn
/// spread over its baseline.
#[must_use]
pub fn curvature(pos: &Positions, w: &CurvWindow) -> Option<f64> {
    let a = window_axes(pos, w)?;
    Some(curvature_from_axes(&a, w))
}

/// Curvature of one window, radians per step, from pre-computed axes.
pub(crate) fn curvature_from_axes(a: &WindowAxes, w: &CurvWindow) -> f64 {
    let last = w.n_combs() - 1;
    angle_from_cos(dot(a.chat[0], a.chat[last])) / w.baseline_steps() as f64
}

/// Scatter one window's `dE/d(phi)` into a `3N` gradient buffer.
///
/// The chain runs comb -> window axis -> rung difference -> rung -> site; the two combs
/// share their middle two axes, so those slots accumulate from both. Shared by every
/// energy function wrapped around the observable, so a term supplies only `de_dphi`.
pub(crate) fn scatter_gradient(a: &WindowAxes, w: &CurvWindow, de_dphi: f64, grad: &mut [f64]) {
    let (n_axes, last) = (w.n_bp - 2, w.n_combs() - 1);
    let base = w.baseline_steps() as f64;
    let c = dot(a.chat[0], a.chat[last]);

    // theta = 2 asin(sqrt(2 - 2c)/2); dtheta/dc = -1/sqrt(1 - c^2) with the limit -1 at
    // c -> 1, which is where an undeformed stack sits. phi = theta / base, so the divisor
    // enters the chain once here.
    let s2 = (1.0 - c * c).max(0.0);
    let dphi_dc = if s2 < 1.0e-24 { -1.0 } else { -1.0 / s2.sqrt() } / base;
    let coef = de_dphi * dphi_dc;

    // d(c)/d(comb) for the two combs the reading compares; the combs between them do not
    // enter it.
    let dc = [
        (0, d_unit_dot(a.chat[0], a.clen[0], a.chat[last])),
        (last, d_unit_dot(a.chat[last], a.clen[last], a.chat[0])),
    ];
    // Comb t is (1, w, 1) over window axes t, t+1, t+2.
    let mut zeta = [[0.0; 3]; CURV_AXES_MAX];
    for &(t, d) in &dc {
        for (o, wt) in [(0, 1.0), (1, AXIS_COMB_W), (2, 1.0)] {
            zeta[t + o] = add(zeta[t + o], scale(d, wt));
        }
    }
    // Through the axis normalisation, then the cross product. An axis no comb in `dc`
    // reaches carries zero zeta and contributes nothing.
    let mut dg = [[0.0; 3]; CURV_WINDOW_MAX_BP - 1];
    for t in 0..n_axes {
        if dot(zeta[t], zeta[t]) == 0.0 {
            continue;
        }
        let y = d_unit_dot(a.ahat[t], a.alen[t], zeta[t]); // y = d(c)/d(cross_t)
        let gt = sub(a.rung[t + 1], a.rung[t]);
        let gt1 = sub(a.rung[t + 2], a.rung[t + 1]);
        // cross = g_t x g_t+1: d/d(g_t) = g_t+1 x y, d/d(g_t+1) = y x g_t.
        dg[t] = add(dg[t], cross(gt1, y));
        dg[t + 1] = add(dg[t + 1], cross(y, gt));
    }
    scatter_rung_diff(w, &dg, coef, grad);
}

/// Carry `coef * d(f)/d(g)` from the rung differences down to the sites.
///
/// `g_t = rung_t+1 - rung_t` and `rung_t = pos[b_t] - pos[a_t]`, so a rung difference
/// reaches four sites and an interior rung is reached by two differences.
fn scatter_rung_diff(w: &CurvWindow, dg: &[Vec3], coef: f64, grad: &mut [f64]) {
    let mut dr = [[0.0; 3]; CURV_WINDOW_MAX_BP];
    for t in 0..w.n_bp - 1 {
        dr[t] = sub(dr[t], dg[t]);
        dr[t + 1] = add(dr[t + 1], dg[t]);
    }
    for (t, &(ia, ib)) in w.bp().iter().enumerate() {
        for k in 0..3 {
            grad[ia * 3 + k] -= coef * dr[t][k];
            grad[ib * 3 + k] += coef * dr[t][k];
        }
    }
}

/// Scatter `de_dweight * d(weight)/dx` into a `3N` gradient buffer.
///
/// The window's energy is `weight * E(phi)` and the weight is the product of the axis
/// tapers, so this is the other half of the product rule. Every factor is finite:
/// `d|g x g'|/dg = g' x a_hat` carries no reciprocal, and the taper's own derivative is
/// zero outside the band, so a window fully off contributes exactly nothing here.
pub(crate) fn scatter_weight_gradient(
    a: &WindowAxes,
    w: &CurvWindow,
    de_dweight: f64,
    grad: &mut [f64],
) {
    let n_axes = w.n_bp - 2;
    let mut dg = [[0.0; 3]; CURV_WINDOW_MAX_BP - 1];
    let mut any = false;
    for t in 0..n_axes {
        if a.dtaper[t] == 0.0 {
            continue;
        }
        // d(weight)/d(cond_t) = dtaper_t * product of the OTHER tapers, formed directly
        // rather than as weight / taper_t, which divides by zero at a closed window.
        let mut others = 1.0;
        for (u, &s) in a.taper[..n_axes].iter().enumerate() {
            if u != t {
                others *= s;
            }
        }
        let c = de_dweight * a.dtaper[t] * others / AXIS_CROSS_AFORM_NM2;
        if c == 0.0 {
            continue;
        }
        any = true;
        // d|g_t x g_t+1| / d(g_t) = g_t+1 x a_hat_t, and / d(g_t+1) = a_hat_t x g_t.
        dg[t] = add(dg[t], scale(cross(a.g[t + 1], a.ahat[t]), c));
        dg[t + 1] = add(dg[t + 1], scale(cross(a.ahat[t], a.g[t]), c));
    }
    if any {
        scatter_rung_diff(w, &dg, 1.0, grad);
    }
}

/// Angle between two unit vectors from their dot product, via the half-chord.
///
/// `2 asin(|u - v| / 2)` keeps the derivative finite at zero, which `acos` does not —
/// and zero is exactly where ideal A-form sits.
fn angle_from_cos(c: f64) -> f64 {
    let q = (2.0 - 2.0 * c).max(0.0);
    2.0 * (q.sqrt() / 2.0).min(1.0).asin()
}

/// Wall and harmonic energy at curvature `phi`, and `dE/d(phi)`.
///
/// Three pieces, C1 at both joins:
///
/// - `phi <= thr`: the harmonic alone.
/// - `thr < phi <= ceil`: plus `e_ceil * x^4` with `x` the overshoot in ceiling widths.
///   Quartic so value and slope are both zero at the threshold.
/// - `phi > ceil`: plus `e_ceil` and a LINEAR continuation at the slope the quartic has
///   at the ceiling.
///
/// The linear tail is what makes the wall searchable, and it is not optional. Continuing
/// the quartic past the ceiling puts 2e9 pN*nm at 95 deg/step, and L-BFGS's line search
/// cannot descend from a trial point like that: measured on this panel, an unbounded
/// quartic made the largest design exit after ONE iteration with a grad ratio of 0.975 -
/// no progress at all - even though its BUILT geometry was fully compliant, because the
/// first trial step the search evaluated landed in the tail. With the tail linear the
/// same curvature costs 8.0e4 pN*nm and the gradient is capped at `4 e_ceil / span`
/// (5.0e4 pN*nm/rad), which the search can descend.
///
/// A linear tail still excludes the impossible: 100 kT at the ceiling rising without
/// bound is a barrier no relaxation crosses, and the ceiling itself is unchanged.
fn wall_energy(phi: f64, k: f64, thr: f64, ceil: f64, e_ceil: f64) -> (f64, f64) {
    let mut e = 0.5 * k * phi * phi;
    let mut de = k * phi;
    let span = (ceil - thr).max(1.0e-12);
    if phi > ceil {
        let slope = 4.0 * e_ceil / span;
        e += e_ceil + slope * (phi - ceil);
        de += slope;
    } else if phi > thr {
        let x = (phi - thr) / span;
        e += e_ceil * x * x * x * x;
        de += 4.0 * e_ceil * x * x * x / span;
    }
    (e, de)
}

/// Harmonic-plus-wall restraint on per-step axis curvature, resting at zero.
#[derive(Debug, Clone, PartialEq)]
pub struct CurvatureTerm {
    /// Which reduction the windows carry.
    pub scale: CurvScale,
    /// The restrained windows.
    pub windows: Vec<CurvWindow>,
    /// The base-pair step each window is attributed to, as pair indices in its stack.
    pub steps: Vec<(usize, usize)>,
    /// Harmonic stiffness, pN*nm/rad^2, already multiplied by the caller's scale.
    pub k: f64,
    /// Threshold and ceiling, radians — the derived values, before any exemption.
    pub thr: f64,
    pub ceil: f64,
    /// Per-window onset and ceiling, radians. Equal to `thr`/`ceil` for every window
    /// whose BUILT curvature is compliant; raised to the built value for one that is not
    /// (see [`CurvatureTerm::new`]).
    pub thr_i: Vec<f64>,
    pub ceil_i: Vec<f64>,
    /// Windows whose onset was moved up because the built geometry already exceeded the
    /// ceiling, as `(window index, built curvature in degrees)`. Never silent: the
    /// pipeline reports the count and the CLI lists them.
    pub exempt: Vec<(usize, f64)>,
    /// Wall energy at the ceiling, pN*nm.
    pub e_ceil: f64,
    /// Nucleotide count, for gradient sizing.
    pub n_nt: usize,
}

impl CurvatureTerm {
    /// Build over `segments`, resting at zero curvature.
    ///
    /// `pos_built` is the as-built geometry, and it decides one thing: a window whose
    /// BUILT curvature already exceeds the ceiling gets its onset moved up to that built
    /// value, with the wall keeping its width. The reason is that such a window is not a
    /// deformation the relax produced - the design placed it, almost always because the
    /// design intends a bulge, nick or motif that `case.segments` has merged into a plain
    /// Watson-Crick run. Pricing it would put the whole of iteration 0's gradient into one
    /// step (measured: 100% of |g|_inf on one panel design), the line search would
    /// collapse, and nothing else in the model would ever be exercised. Same pattern as
    /// resting twist at the built value rather than at ideal A-form.
    ///
    /// The onset is NEVER moved below the derived values, so a window that starts
    /// compliant is capped exactly as derived. Exempted windows are recorded in
    /// [`Self::exempt`] and reported, never silently dropped.
    #[must_use]
    pub fn new(
        n_nt: usize,
        segments: &[Vec<(usize, usize)>],
        exclude_pairs: &[(usize, usize)],
        min_bp: usize,
        scale_factor: f64,
        pos_built: &Positions,
        scale: CurvScale,
    ) -> Self {
        let ws = curv_windows(segments, exclude_pairs, min_bp, scale);
        let (thr0, ceil0) = (CURV_THRESHOLD_DEG.to_radians(), CURV_CEILING_DEG.to_radians());
        let width = ceil0 - thr0;
        let mut thr_i = Vec::with_capacity(ws.len());
        let mut ceil_i = Vec::with_capacity(ws.len());
        let mut exempt = Vec::new();
        for (idx, (w, _)) in ws.iter().enumerate() {
            let phi0 = curvature(pos_built, w).unwrap_or(0.0);
            if phi0 > ceil0 {
                exempt.push((idx, phi0.to_degrees()));
                thr_i.push(phi0);
                ceil_i.push(phi0 + width);
            } else {
                thr_i.push(thr0);
                ceil_i.push(ceil0);
            }
        }
        Self {
            scale,
            windows: ws.iter().map(|(w, _)| *w).collect(),
            steps: ws.iter().map(|(_, s)| *s).collect(),
            k: K_CURV * scale_factor,
            thr: thr0,
            ceil: ceil0,
            thr_i,
            ceil_i,
            exempt,
            e_ceil: CURV_WALL_CEIL_PN_NM,
            n_nt,
        }
    }

    /// Windows whose onset was moved up to their built curvature.
    #[must_use]
    pub fn n_exempt(&self) -> usize {
        self.exempt.len()
    }

    /// Number of restrained windows.
    #[must_use]
    pub fn len(&self) -> usize {
        self.windows.len()
    }

    /// Whether the term restrains nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.windows.is_empty()
    }

    /// Per-window curvature in degrees per step; a degenerate window reads zero.
    #[must_use]
    pub fn curvature_deg(&self, pos: &Positions) -> Vec<f64> {
        self.windows.iter().map(|w| curvature(pos, w).unwrap_or(0.0).to_degrees()).collect()
    }

    /// `(above threshold, above ceiling)` window counts at `pos`.
    #[must_use]
    pub fn exceedances(&self, pos: &Positions) -> (usize, usize) {
        let d = self.curvature_deg(pos);
        (
            d.iter().filter(|&&x| x > CURV_THRESHOLD_DEG).count(),
            d.iter().filter(|&&x| x > CURV_CEILING_DEG).count(),
        )
    }

    /// Energy and gradient, allocating the gradient.
    #[must_use]
    pub fn energy_gradient(&self, pos: &Positions) -> (f64, Vec<f64>) {
        let mut g = vec![0.0; self.n_nt * 3];
        let e = self.accumulate(pos, &mut g);
        (e, g)
    }

    /// Energy, writing the gradient into a zeroed `3N` buffer.
    pub fn accumulate(&self, pos: &Positions, grad: &mut [f64]) -> f64 {
        let mut e_tot = 0.0;
        for (idx, w) in self.windows.iter().enumerate() {
            let Some(a) = window_axes(pos, w) else { continue };
            let phi = curvature_from_axes(&a, w);
            let (e, de_dphi) =
                wall_energy(phi, self.k, self.thr_i[idx], self.ceil_i[idx], self.e_ceil);
            // Weighted by the conditioning taper, and the weight carries its own
            // gradient: the window's energy is `weight(x) * E(phi(x))`.
            let wt = a.weight();
            e_tot += wt * e;
            if wt > 0.0 {
                scatter_gradient(&a, w, wt * de_dphi, grad);
            }
            scatter_weight_gradient(&a, w, e, grad);
        }
        e_tot
    }
}

impl crate::solve::Term for CurvatureTerm {
    fn name(&self) -> &'static str {
        "curvature"
    }

    fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64 {
        self.accumulate(pos, grad)
    }

    fn box_clone(&self) -> Box<dyn crate::solve::Term> {
        Box::new(self.clone())
    }
}

#[cfg(test)]
#[path = "../tests/solve_curvature.rs"]
mod tests;
