//! L-BFGS-B unbounded minimizer, following Nocedal and Zhu's `mainlb` control flow (as SciPy's `L-BFGS-B` calls it).
//!
//! Bounds are not implemented: the API takes no bounds argument, so a caller cannot silently pass one.
//!
//! The search direction matches `mainlb`'s cauchy+subsm algebraically but not bit-for-bit, so iterates diverge over many steps even though converged energy agrees.
//!
//! Long-form notes: docs/numerics.md

/// Machine epsilon, `mainlb`'s `epsmch`.
const EPSMCH: f64 = f64::EPSILON;

/// `mainlb`'s unbounded maximum step, `big`.
const STPMAX_UNBOUNDED: f64 = 1.0e10;

/// Default [`Options::grad_stop`], pN: the gradient stop. A solve stops wherever the infinity
/// norm of its gradient is at or below it, tested at the start and after every iteration (a
/// property of the point, so it adds no dependence on the start or the path), and a result is
/// `converged` exactly when its gradient is at or below it at exit, whatever the exit route.
pub const GRAD_STOP_PN: f64 = 1.0e-3;
/// Default [`Options::fresh_restarts`].
pub const FRESH_RESTARTS: usize = 8;

/// Iteration from which a long solve tests whether its shape has stopped changing
/// ([`ShapeStop`]). Most solves adopt their shape within seconds and then only wiggle; a solve
/// below this many iterations is never stopped for its shape.
pub const SETTLE_FROM_ITER: usize = 100_000;

/// Iterations between two shape tests: each superposes the current positions on those of this
/// many iterations earlier ([`crate::linalg::rigid_fit`]).
pub const SETTLE_WINDOW: usize = 20_000;

/// A solve is settled when its shape moved less than this rms, nm, over the last
/// [`SETTLE_WINDOW`] iterations after superposition. One value for every design (docs/numerics.md):
/// the longest chain ends 0.75 nm rms from its converged shape at 38% of the CPU time of the run
/// without the stop (0.01 nm: 0.29 nm at 56%; 0.05 nm: 4.8 nm at 27%).
pub const SETTLE_RMSD_NM: f64 = 0.025;

/// Default [`Options::maxiter`]: the ceiling, reached only by a solve whose shape is still
/// changing at its last test.
pub const MAXITER: usize = 4_000_000;

/// The shape stop: from [`Self::from_iter`] on, every [`Self::window`] iterations, the current
/// positions are superposed on the snapshot taken one window earlier, and the solve stops as
/// [`Exit::Settled`] when they moved less than [`Self::rmsd_nm`] rms. It needs the solve's
/// positions, so only [`minimize_shaped`] reads it. The gradient stop, the function test and the
/// fresh starts are unchanged; a settled solve is NOT a minimum.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShapeStop {
    /// First iteration a test can stop the solve at.
    pub from_iter: usize,
    /// Iterations between tests, and between a test's two shapes.
    pub window: usize,
    /// Settled below this rms change after superposition, nm.
    pub rmsd_nm: f64,
}

impl ShapeStop {
    /// [`SETTLE_FROM_ITER`], [`SETTLE_WINDOW`], [`SETTLE_RMSD_NM`].
    pub const ADOPTED: Self =
        Self { from_iter: SETTLE_FROM_ITER, window: SETTLE_WINDOW, rmsd_nm: SETTLE_RMSD_NM };

    /// The line a settled solve is reported with.
    #[must_use]
    pub fn note(&self) -> String {
        format!(
            "settled — shape moved < {} nm over the last {} iterations; NOT a minimum",
            self.rmsd_nm, self.window
        )
    }
}

/// Iteration of a solve at which its preconditioner is first built ([`Precondition`]): the
/// start-up iterations of plain L-BFGS take the large strain out of a start, where a Hessian
/// would be read far from any minimum and a Newton-like step would not descend.
pub const PRECOND_FROM_ITER: usize = SETTLE_WINDOW;

/// Iterations between two builds of the preconditioner; the L-BFGS memory is cleared at each.
pub const PRECOND_REFRESH: usize = 200;

/// The preconditioner is first built only once the gradient is at or below this, pN: the
/// Hessian's quadratic model holds near a minimum, not across a strained start, where a step
/// from it descends but goes nowhere (on LZB13 from the drawn start, built at 20,000 iterations
/// with |g| at 100 pN, the solve then stopped 136 pN·nm above the minimum).
pub const PRECOND_GRAD_ON_PN: f64 = 1.0;

/// Refreshes over which a preconditioned solve whose energy fell no more than the Newton stop,
/// with the gradient above [`PRECOND_GRAD_ON_PN`], is stalled: the preconditioner is put aside
/// and plain L-BFGS goes on ([`Precondition`]).
pub const PRECOND_STALL_REFRESHES: usize = 10;

/// The Newton-decrement stop, pN·nm: 0.1 kT. With `P` the preconditioner (the Hessian made
/// positive definite), `g' P^-1 g / 2` is the energy a Newton step would still release; a
/// solve below it is converged to well under thermal noise.
pub const NEWTON_STOP_PN_NM: f64 = 0.1 * crate::solve::curvature::KT_PN_NM;

/// The preconditioned schedule ([`minimize_preconditioned`]): from [`Self::from_iter`] on, once
/// the gradient is at or below [`Self::grad_on`], the two-loop recursion starts from `P^-1`
/// instead of a multiple of the identity, `P` rebuilt every [`Self::refresh`] iterations. The
/// solve stops as [`Exit::ConvergedNewton`] when the Newton decrement is at or below
/// [`Self::newton_stop`], the energy fell by no more than that since a build at least
/// [`Self::refresh`] iterations back, and the gradient is at or below [`Self::grad_on`]: the
/// quadratic model's word is taken only where the solve itself confirms it. Where the energy
/// falls no more than that over [`PRECOND_STALL_REFRESHES`] refreshes with the gradient still
/// above [`Self::grad_on`], the iterate is not in the model's reach: the preconditioner is put
/// aside and plain L-BFGS goes on for another [`PRECOND_FROM_ITER`] iterations (at least
/// [`Self::from_iter`]) before it is tried again. The shape stop is not tested.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Precondition {
    pub from_iter: usize,
    pub refresh: usize,
    pub newton_stop: f64,
    /// The gradient, pN, at or below which the first build is made and the Newton stop may end
    /// the solve, and above which a stalled solve puts the preconditioner aside.
    pub grad_on: f64,
}

impl Precondition {
    /// [`PRECOND_FROM_ITER`], [`PRECOND_REFRESH`], [`NEWTON_STOP_PN_NM`], [`PRECOND_GRAD_ON_PN`].
    pub const ADOPTED: Self = Self {
        from_iter: PRECOND_FROM_ITER,
        refresh: PRECOND_REFRESH,
        newton_stop: NEWTON_STOP_PN_NM,
        grad_on: PRECOND_GRAD_ON_PN,
    };
}

/// An approximate Hessian for [`minimize_preconditioned`], applied as its inverse.
pub trait Preconditioner {
    /// Build `P` at `x`, evaluating the solve's own objective `f` as it needs. `Err` says why
    /// it could not; the solve then continues unpreconditioned until the next build.
    fn build(
        &mut self,
        x: &[f64],
        f: &mut dyn FnMut(&[f64], &mut [f64]) -> f64,
    ) -> std::result::Result<(), String>;
    /// `r = P^-1 r`.
    fn apply(&self, r: &mut [f64]);
    /// Gradient evaluations every build so far spent.
    fn n_fev(&self) -> usize;
    /// One line on the builds: sizes, times, regularised pivots.
    fn summary(&self) -> String;
}

/// What the preconditioner did in one solve.
#[derive(Debug, Clone, PartialEq)]
pub struct PrecondStats {
    /// Builds, and of them those that failed.
    pub builds: usize,
    pub failed: usize,
    /// The iteration of the first build; `None` when the solve ended before it.
    pub first_iter: Option<usize>,
    /// Gradient evaluations the builds spent (not in [`Result_::n_fev`]).
    pub n_fev: usize,
    /// The last Newton decrement read, pN·nm.
    pub newton_decrement: Option<f64>,
    /// Whether [`Self::newton_decrement`] was read at the iterate the solve hands back, under
    /// the preconditioner in use there: the decrement the convergence rule reads.
    pub decrement_at_end: bool,
    /// Times it was put aside, the energy not falling with the gradient above its threshold.
    pub parked: usize,
    /// [`Preconditioner::summary`].
    pub summary: String,
}

/// A [`ShapeStop`] through one solve: when the next test is due, the shape one window back,
/// and the last test's change.
#[derive(Debug, Clone)]
pub struct ShapeWatch {
    stop: ShapeStop,
    next: usize,
    snapshot: Option<Vec<crate::geom::Vec3>>,
    /// The last test's rms change over its window, nm; `None` before the first.
    pub last_change_nm: Option<f64>,
}

impl ShapeWatch {
    /// No snapshot yet; the first is taken one window before [`ShapeStop::from_iter`].
    #[must_use]
    pub fn new(stop: ShapeStop) -> Self {
        Self {
            stop,
            next: stop.from_iter.saturating_sub(stop.window),
            snapshot: None,
            last_change_nm: None,
        }
    }

    /// Whether iterate `n_iter` is a test (or the first snapshot).
    #[must_use]
    pub fn due(&self, n_iter: usize) -> bool {
        n_iter >= self.next
    }

    /// Record the positions `now` of iterate `n_iter`, which is [`Self::due`]: superposed on
    /// the snapshot one window back, the change is kept, and `true` returned when the solve is
    /// settled. `now` becomes the snapshot the next test compares against.
    pub fn record(&mut self, n_iter: usize, now: Vec<crate::geom::Vec3>) -> bool {
        let mut settled = false;
        if let Some(before) = &self.snapshot {
            let moved = crate::linalg::rigid_fit(&now, before).2;
            self.last_change_nm = Some(moved);
            settled = n_iter >= self.stop.from_iter && moved < self.stop.rmsd_nm;
        }
        self.snapshot = Some(now);
        self.next = n_iter + self.stop.window;
        settled
    }
}

/// Line-search tolerances, fixed by `mainlb`'s declarations; not tunable options.
const LS_FTOL: f64 = 1.0e-3;
const LS_GTOL: f64 = 0.9;
const LS_XTOL: f64 = 0.1;
const XTRAPL: f64 = 1.1;
const XTRAPU: f64 = 4.0;

/// L-BFGS-B options. `ftol` is SciPy's, not the Fortran's; internally converted to
/// `factr = ftol / eps` to match `setulb`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// Stop when the infinity norm of the projected gradient is `<= gtol`.
    pub gtol: f64,
    /// Stop when `(f_k - f_{k+1}) / max(|f_k|, |f_{k+1}|, 1) <= ftol`.
    pub ftol: f64,
    pub maxcor: usize,
    pub maxiter: usize,
    pub maxfun: usize,
    /// Line-search step cap per iteration; the Fortran's own `iback >= 20` bail-out.
    pub maxls: usize,
    /// Which line search to use; [`LineSearch::MoreThuente`] is the Fortran's default.
    pub line_search: LineSearch,
    /// The gradient stop, pN (inf-norm): the solve stops at or below it, at the start or after
    /// any iteration; a function-reduction or line-search exit above it starts the iteration
    /// afresh from where it stopped (memory discarded, the step sized as a first iteration's), up
    /// to [`Options::fresh_restarts`] times.
    pub grad_stop: f64,
    /// Most fresh starts a solve takes to reach [`Options::grad_stop`].
    pub fresh_restarts: usize,
    /// The shape stop, for a solve whose positions the driver can read ([`minimize_shaped`]);
    /// ignored by [`minimize`] and [`minimize_observed`].
    pub shape_stop: Option<ShapeStop>,
    /// The preconditioned schedule, read only by [`minimize_preconditioned`] given a
    /// preconditioner; with both, the shape stop is not tested.
    pub precondition: Option<Precondition>,
}

/// Which line search the driver uses. [`LineSearch::Backtracking`] enforces no curvature
/// condition and must not be used for production solves.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LineSearch {
    /// `dcsrch`/`dcstep`, the Fortran's own — strong Wolfe, two-stage modified
    /// function, cubic/quadratic safeguarded interpolation.
    #[default]
    MoreThuente,
    /// Armijo backtracking at `rho = 0.5`, `c1 = 1e-4`: accept the first step
    /// that gives sufficient decrease, halving until it does.
    Backtracking,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            gtol: 1.0e-10,
            ftol: 1.0e-16,
            maxcor: 30,
            maxiter: MAXITER,
            maxfun: 2 * MAXITER,
            maxls: 20,
            line_search: LineSearch::MoreThuente,
            grad_stop: GRAD_STOP_PN,
            fresh_restarts: FRESH_RESTARTS,
            shape_stop: Some(ShapeStop::ADOPTED),
            precondition: Some(Precondition::ADOPTED),
        }
    }
}

/// Why the minimizer stopped, as SciPy's `warnflag` plus the message text. Callers classify
/// a solve by grepping the message for `"ABNORMAL"` and for `"ITERATION"` + `"LIMIT"`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Exit {
    /// `sbgnrm <= pgtol`.
    ConvergedGradient,
    /// `fold - f <= factr*epsmch*max(...)`.
    ConvergedFunction,
    IterationLimit,
    EvaluationLimit,
    /// Line search failed with no correction pairs to discard. A reproduced
    /// outcome on real fixtures, not an error.
    AbnormalLineSearch,
    /// The shape stop fired ([`ShapeStop`]): the positions moved less than its threshold over
    /// its window, above the gradient stop. Not a minimum.
    Settled,
    /// The Newton decrement under the preconditioner fell to [`Precondition::newton_stop`].
    ConvergedNewton,
}

impl Exit {
    /// SciPy's message string for this exit, verbatim.
    #[must_use]
    pub fn message(self) -> &'static str {
        match self {
            Self::ConvergedGradient => "CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL",
            Self::ConvergedFunction => "CONVERGENCE: RELATIVE REDUCTION OF F <= FACTR*EPSMCH",
            Self::IterationLimit => "STOP: TOTAL NO. OF ITERATIONS REACHED LIMIT",
            Self::EvaluationLimit => "STOP: TOTAL NO. OF F,G EVALUATIONS EXCEEDS LIMIT",
            Self::AbnormalLineSearch => "ABNORMAL: ",
            Self::Settled => "SETTLED: SHAPE MOVED LESS THAN THE SHAPE STOP OVER ITS WINDOW",
            Self::ConvergedNewton => "CONVERGENCE: NEWTON DECREMENT <= 0.1 KT",
        }
    }

    /// SciPy's `warnflag`: 0 converged, 1 a cap, 2 other; `success` is `warnflag == 0`.
    #[must_use]
    pub fn warnflag(self) -> i32 {
        match self {
            Self::ConvergedGradient | Self::ConvergedFunction | Self::ConvergedNewton => 0,
            Self::IterationLimit | Self::EvaluationLimit | Self::Settled => 1,
            Self::AbnormalLineSearch => 2,
        }
    }

    /// SciPy's `result.success`.
    #[must_use]
    pub fn success(self) -> bool {
        self.warnflag() == 0
    }
}

/// Result of [`minimize`].
#[derive(Debug, Clone)]
pub struct Result_ {
    /// The final parameter vector.
    pub x: Vec<f64>,
    /// Its objective value.
    pub fun: f64,
    /// Its gradient.
    pub jac: Vec<f64>,
    pub n_iter: usize,
    pub n_fev: usize,
    pub exit: Exit,
    /// Correction pairs held at exit — needed to distinguish an `abnormal`
    /// exit from a restart.
    pub n_corrections: usize,
    /// Times the memory was discarded and the iteration restarted.
    pub n_restarts: usize,
    /// Times the curvature test rejected an update. `mainlb`'s `nskip`.
    pub n_skipped_updates: usize,
    /// The preconditioner's record; `None` without one.
    pub precond: Option<PrecondStats>,
}

/// What an observer tells the driver to do after an iterate. The observer is read-only: a
/// [`NoObserver`] solve produces bit-identical output to a solve without an observer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Control {
    Continue,
    /// Stop now and report [`Outcome::Cancelled`].
    Stop,
}

/// One iterate, handed to an [`Observer`].
#[derive(Debug, Clone, Copy)]
pub struct Progress<'a> {
    pub n_iter: usize,
    pub n_fev: usize,
    /// Objective at this iterate.
    pub energy: f64,
    /// Infinity norm of the gradient at this iterate. NOT the L2 norm.
    pub grad_inf: f64,
    pub x: &'a [f64],
    /// The last shape test's rms change, nm, over its window ([`ShapeStop`]); `None` before the
    /// first test, and in a solve without one.
    pub shape_change_nm: Option<f64>,
}

/// Watches a solve in flight.
pub trait Observer {
    /// Called once per accepted iterate, AFTER the convergence tests. [`Control::Stop`] ends
    /// the solve as [`Outcome::Cancelled`]; it cannot cancel an iterate that already converged.
    fn on_iterate(&mut self, p: &Progress<'_>) -> Control;

    /// Whether this observer reads [`Progress::x`] at iterate `n_iter`. A driver that has to
    /// build `x` (a reduced solve mapping its parameters to positions) skips that work, and
    /// passes an empty `x`, when this is false.
    fn wants_x(&self, _n_iter: usize) -> bool {
        true
    }

    /// The fold names the stage it starts next ("final relax"), for a progress display.
    fn on_phase(&mut self, _phase: &str) {}

    /// The fold reached a named checkpoint ("rigid-body drive", at its end); `Stop` abandons
    /// the fold there, which then returns cancelled. The energy is the observer's own last
    /// iterate's.
    fn on_checkpoint(&mut self, _name: &str) -> Control {
        Control::Continue
    }
}

/// A borrowed observer observes as its referent, so one of unknown size can be handed on as
/// `&mut dyn Observer`.
impl<O: Observer + ?Sized> Observer for &mut O {
    fn on_iterate(&mut self, p: &Progress<'_>) -> Control {
        (**self).on_iterate(p)
    }

    fn wants_x(&self, n_iter: usize) -> bool {
        (**self).wants_x(n_iter)
    }

    fn on_phase(&mut self, phase: &str) {
        (**self).on_phase(phase);
    }

    fn on_checkpoint(&mut self, name: &str) -> Control {
        (**self).on_checkpoint(name)
    }
}

/// An observer that watches nothing, for the plain [`minimize`] path.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoObserver;

impl Observer for NoObserver {
    #[inline]
    fn on_iterate(&mut self, _p: &Progress<'_>) -> Control {
        Control::Continue
    }

    #[inline]
    fn wants_x(&self, _n_iter: usize) -> bool {
        false
    }
}

/// What [`minimize_observed`] returns. Cancellation is separate from [`Exit`]: a cancelled
/// run has no partial result to report.
#[derive(Debug, Clone)]
pub enum Outcome {
    /// The solve ran to one of the [`Exit`] conditions.
    Completed(Box<Result_>),
    /// The observer asked to stop. There is no result: the iterate reached is
    /// not a minimum and must not be scored, written or exported.
    Cancelled {
        /// Iterations completed before the stop.
        n_iter: usize,
        /// Objective evaluations before the stop.
        n_fev: usize,
    },
}

/// Minimise `f` from `x0`. Unbounded; see the module docs for bounds.
///
/// `f(x, grad) -> value` writes the gradient into `grad` and returns the objective (`jac=True` convention). Never panics on a finite problem; a non-finite objective at `x0` returns [`Exit::AbnormalLineSearch`] immediately.
pub fn minimize<F>(f: F, x0: &[f64], opt: &Options) -> Result_
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
{
    match minimize_observed(f, x0, opt, &mut NoObserver) {
        Outcome::Completed(r) => *r,
        // Unreachable: `NoObserver` never returns `Stop`.
        Outcome::Cancelled { .. } => {
            unreachable!("NoObserver cannot cancel; see lbfgs::Outcome")
        }
    }
}

/// [`minimize`] with an [`Observer`] that can report progress and cancel. Panics as
/// [`minimize`]. [`Options::shape_stop`] is not read: the driver has no positions to test.
pub fn minimize_observed<F, O>(f: F, x0: &[f64], opt: &Options, obs: &mut O) -> Outcome
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
    O: Observer + ?Sized,
{
    minimize_shaped(f, x0, opt, obs, None)
}

/// The positions of a solve at its iterate `x`, for the shape stop ([`minimize_shaped`]).
pub type ShapeOf<'a> = &'a mut dyn FnMut(&[f64]) -> Vec<crate::geom::Vec3>;

/// [`minimize_observed`] with the [`Options::shape_stop`] tested on `shape(x)`, the solve's
/// positions at iterate `x` (built only at a test).
#[allow(clippy::too_many_lines)]
pub fn minimize_shaped<F, O>(
    f: F,
    x0: &[f64],
    opt: &Options,
    obs: &mut O,
    shape: Option<ShapeOf<'_>>,
) -> Outcome
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
    O: Observer + ?Sized,
{
    minimize_preconditioned(f, x0, opt, obs, shape, None)
}

/// [`minimize_shaped`] with a preconditioner on [`Options::precondition`]'s schedule: from its
/// first build on, the two-loop recursion's initial matrix is `P^-1` (rebuilt every
/// [`Precondition::refresh`] iterations, the memory cleared), the Newton decrement
/// `g' P^-1 g / 2` is a stop ([`Exit::ConvergedNewton`]), and the shape stop is not tested.
/// Without either, exactly [`minimize_shaped`].
#[allow(clippy::too_many_lines)]
pub fn minimize_preconditioned<F, O>(
    mut f: F,
    x0: &[f64],
    opt: &Options,
    obs: &mut O,
    mut shape: Option<ShapeOf<'_>>,
    mut pre: Option<&mut dyn Preconditioner>,
) -> Outcome
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
    O: Observer + ?Sized,
{
    let schedule = opt.precondition.filter(|_| pre.is_some());
    if schedule.is_none() {
        pre = None;
    }
    let mut watch =
        opt.shape_stop.filter(|_| shape.is_some() && schedule.is_none()).map(ShapeWatch::new);
    let mut stats = schedule.map(|_| PrecondStats {
        builds: 0,
        failed: 0,
        first_iter: None,
        n_fev: 0,
        newton_decrement: None,
        decrement_at_end: false,
        parked: 0,
        summary: String::new(),
    });
    // Whether P is in use, the iteration of its last build, and (iteration, energy) at each.
    let (mut active, mut last_build): (bool, Option<usize>) = (false, None);
    let mut built_at: Vec<(usize, f64)> = Vec::new();
    // The iteration from which a put-aside preconditioner may be built again.
    let mut park_until = 0usize;
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut g = vec![0.0; n];
    let mut fx = f(&x, &mut g);
    let mut n_fev = 1;
    let mut n_iter = 0;
    let mut n_restarts = 0;
    let mut n_skipped = 0;
    // Fresh starts taken towards `grad_stop`, and whether the next step is sized as a first one.
    let (mut n_fresh, mut fresh) = (0usize, false);

    // `factr * epsmch` in the Fortran, reached via SciPy's `factr = ftol/eps`.
    let f_tol = opt.ftol;

    if !fx.is_finite() {
        return Outcome::Completed(Box::new(Result_ {
            x,
            fun: fx,
            jac: g,
            n_iter: 0,
            n_fev,
            exit: Exit::AbnormalLineSearch,
            n_corrections: 0,
            n_restarts: 0,
            n_skipped_updates: 0,
            precond: None,
        }));
    }

    // With no bounds the projected gradient is the gradient, and its norm is
    // the INFINITY norm, not the L2 norm.
    let mut sbgnrm = inf_norm(&g);
    // The gradient stop is the convergence test (`GRAD_STOP_PN`), tested here and after every
    // iteration; `gtol` is the Fortran's own, below it.
    let g_conv = opt.gtol.max(opt.grad_stop);
    if sbgnrm <= g_conv {
        return Outcome::Completed(Box::new(Result_ {
            x,
            fun: fx,
            jac: g,
            n_iter: 0,
            n_fev,
            exit: Exit::ConvergedGradient,
            n_corrections: 0,
            n_restarts: 0,
            n_skipped_updates: 0,
            precond: None,
        }));
    }

    let mut mem = Memory::new(opt.maxcor);
    let mut d = vec![0.0; n];
    let mut x_old = vec![0.0; n];
    let mut g_old = vec![0.0; n];

    let exit = loop {
        // The preconditioner's build, on its schedule; the memory starts again from P^-1.
        if let (Some(p), Some(sc), Some(st)) = (pre.as_deref_mut(), schedule, stats.as_mut()) {
            let due = match last_build {
                None => n_iter >= sc.from_iter.max(park_until) && sbgnrm <= sc.grad_on,
                Some(b) => n_iter >= b + sc.refresh,
            };
            if due {
                last_build = Some(n_iter);
                built_at.push((n_iter, fx));
                st.builds += 1;
                st.first_iter.get_or_insert(n_iter);
                match p.build(&x, &mut f) {
                    Ok(()) => {
                        active = true;
                        mem.reset();
                    }
                    Err(_) => {
                        st.failed += 1;
                        active = false;
                    }
                }
                st.n_fev = p.n_fev();
            }
        }
        // `cauchy` + `subsm` on an unbounded problem; see the module docs.
        let h0: Option<&dyn Preconditioner> = if active { pre.as_deref() } else { None };
        mem.two_loop(&g, &mut d, h0);
        // The Newton-decrement stop: the two-loop's own estimate first, then P^-1 itself.
        if let (Some(p), Some(sc), Some(st)) = (h0, schedule, stats.as_mut()) {
            // The energy's own fall since a build at least one refresh back.
            let confirmed = built_at
                .iter()
                .rev()
                .find(|(it, _)| n_iter >= it + sc.refresh)
                .is_some_and(|&(_, e)| e - fx <= sc.newton_stop);
            // Stalled: ten refreshes with the energy falling no more than the stop.
            let stalled = built_at
                .iter()
                .rev()
                .find(|(it, _)| n_iter >= it + PRECOND_STALL_REFRESHES * sc.refresh)
                .is_some_and(|&(_, e)| e - fx <= sc.newton_stop);
            if stalled && sbgnrm > sc.grad_on {
                // Not falling, and not near a minimum: put the preconditioner aside.
                active = false;
                last_build = None;
                built_at.clear();
                park_until = n_iter + sc.from_iter.max(PRECOND_FROM_ITER);
                st.parked += 1;
                mem.reset();
                continue;
            }
            if confirmed && sbgnrm <= sc.grad_on && -0.5 * dot(&g, &d) <= sc.newton_stop {
                let mut r = g.clone();
                p.apply(&mut r);
                let dec = 0.5 * dot(&g, &r);
                st.newton_decrement = Some(dec);
                if dec <= sc.newton_stop {
                    break Exit::ConvergedNewton;
                }
            }
        }

        let dtd = dot(&d, &d);
        let dnorm = dtd.sqrt();

        // `lnsrlb`: first iteration takes a unit-length step, later ones stp = 1.
        let mut stp = if n_iter == 0 || fresh { (1.0 / dnorm).min(STPMAX_UNBOUNDED) } else { 1.0 };
        fresh = false;

        x_old.copy_from_slice(&x);
        g_old.copy_from_slice(&g);
        let f_old = fx;

        let mut gd: f64 = dot(&g, &d);
        // `lnsrlb`'s info = -4: a non-descent direction is treated as a line-search failure rather than continuing uphill.
        let mut ls_failed = gd >= 0.0;
        let gd_old = gd;

        let mut iback = 0usize;
        match opt.line_search {
            LineSearch::MoreThuente => {
                let mut ls = if ls_failed { None } else { Some(Dcsrch::start(fx, gd, stp)) };
                while let Some(search) = ls.as_mut() {
                    match search.step(fx, gd, &mut stp) {
                        DcsrchTask::Fg => {
                            iback += 1;
                            if iback > opt.maxls {
                                // The Fortran's `iback >= 20` bail-out.
                                ls_failed = true;
                                break;
                            }
                            for i in 0..n {
                                x[i] = stp * d[i] + x_old[i];
                            }
                            fx = f(&x, &mut g);
                            n_fev += 1;
                            gd = dot(&g, &d);
                            if !fx.is_finite() {
                                ls_failed = true;
                                break;
                            }
                        }
                        DcsrchTask::Converged => break,
                        DcsrchTask::Warning => {
                            // `dcsrch` returning WARNING is not itself a
                            // failure — the step it leaves behind is accepted.
                            break;
                        }
                    }
                }
            }
            LineSearch::Backtracking => {
                // Armijo only, no curvature condition.
                const C1: f64 = 1e-4;
                let armijo_target = |st: f64| f_old + C1 * st * gd_old;
                loop {
                    if ls_failed {
                        break;
                    }
                    for i in 0..n {
                        x[i] = stp * d[i] + x_old[i];
                    }
                    fx = f(&x, &mut g);
                    n_fev += 1;
                    iback += 1;
                    if fx.is_finite() && fx <= armijo_target(stp) {
                        gd = dot(&g, &d);
                        break;
                    }
                    if iback > opt.maxls {
                        ls_failed = true;
                        break;
                    }
                    stp *= 0.5;
                }
            }
        }

        if ls_failed {
            // `mainlb` label 666: restore the previous iterate, branch on discarding memory.
            x.copy_from_slice(&x_old);
            g.copy_from_slice(&g_old);
            fx = f_old;
            if mem.len() == 0 {
                if n_iter > 0 && inf_norm(&g) > opt.grad_stop && n_fresh < opt.fresh_restarts {
                    // A stall above the gradient stop: start afresh from here.
                    n_fresh += 1;
                    n_restarts += 1;
                    fresh = true;
                    continue;
                }
                // Nothing left to try: the `abnormal` exit; `iter` increments before exit (Fortran order).
                n_iter += 1;
                break Exit::AbnormalLineSearch;
            }
            // Discard the memory and restart; the next direction is therefore steepest descent.
            mem.reset();
            n_restarts += 1;
            continue;
        }

        n_iter += 1;

        sbgnrm = inf_norm(&g);
        if sbgnrm <= g_conv {
            break Exit::ConvergedGradient;
        }
        // `mainlb`: ddum = max(|fold|, |f|, 1).
        let ddum = f_old.abs().max(fx.abs()).max(1.0);
        if f_old - fx <= f_tol * ddum {
            if sbgnrm > opt.grad_stop && n_fresh < opt.fresh_restarts {
                // The energy stopped falling above the gradient stop: start afresh from here.
                n_fresh += 1;
                n_restarts += 1;
                mem.reset();
                fresh = true;
                continue;
            }
            break Exit::ConvergedFunction;
        }
        // Checked AFTER the convergence tests, so a run converging on the last allowed iteration reports convergence, not a cap.
        if n_iter >= opt.maxiter {
            break Exit::IterationLimit;
        }
        if n_fev > opt.maxfun {
            break Exit::EvaluationLimit;
        }
        // The shape stop, AFTER the convergence tests and the caps so it relabels neither.
        if let (Some(w), Some(points)) = (watch.as_mut(), shape.as_mut()) {
            if w.due(n_iter) && w.record(n_iter, points(&x)) {
                break Exit::Settled;
            }
        }

        // Placed AFTER every break test, so a converged or capped iterate cannot be relabelled `Cancelled`.
        if obs.on_iterate(&Progress {
            n_iter,
            n_fev,
            energy: fx,
            grad_inf: sbgnrm,
            x: &x,
            shape_change_nm: watch.as_ref().and_then(|w| w.last_change_nm),
        }) == Control::Stop
        {
            return Outcome::Cancelled { n_iter, n_fev };
        }

        // `matupd`'s curvature test: skip the pair (rather than restart) when `dr <= epsmch*ddum`, `dr = y's`, `ddum = -gdold*stp`.
        let (mut s, mut y) = mem.spare(n);
        let dr = diff_dot(&x, &x_old, &g, &g_old, &mut s, &mut y);
        if dr <= EPSMCH * (-gd_old * stp) {
            n_skipped += 1;
            mem.give_back(s, y);
        } else {
            mem.push(s, y);
        }
    };

    let n_corrections = mem.len();
    if let (Some(p), Some(st)) = (pre.as_deref(), stats.as_mut()) {
        st.summary = p.summary();
        st.n_fev = p.n_fev();
        // The decrement at the iterate handed back, whatever the stop, while P is in use: the
        // convergence rule reads it (a line search failing at the roundoff floor below the Newton
        // stop is a converged solve). An evaluation of P alone: the iterate does not move.
        if active {
            let mut r = g.clone();
            p.apply(&mut r);
            st.newton_decrement = Some(0.5 * dot(&g, &r));
            st.decrement_at_end = true;
        }
    }
    Outcome::Completed(Box::new(Result_ {
        x,
        fun: fx,
        jac: g,
        n_iter,
        n_fev,
        exit,
        n_corrections,
        n_restarts,
        n_skipped_updates: n_skipped,
        precond: stats,
    }))
}

/// Lanes of the partial sums in [`dot`] and the fused kernels below.
const LANES: usize = 8;

/// The eight partial sums of [`dot`] added in a fixed pairwise order, then the tail.
#[inline(always)]
fn lane_total(acc: &[f64; LANES], tail: f64) -> f64 {
    ((acc[0] + acc[4]) + (acc[2] + acc[6])) + ((acc[1] + acc[5]) + (acc[3] + acc[7])) + tail
}

/// `a . b` over the shorter length, as eight independent partial sums (element `j` goes to lane
/// `j % 8` of each full block of eight; the tail is summed in order) added pairwise at the end. The
/// independent sums let the loop vectorise; the order is fixed, so the result is the same on every
/// run and at any thread count. The fused kernels below accumulate in exactly this order, so each
/// returns what [`dot`] would return on the values it writes.
#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut acc = [0.0_f64; LANES];
    let ((ca, ra), (cb, rb)) = (a.as_chunks::<LANES>(), b.as_chunks::<LANES>());
    for (x, y) in ca.iter().zip(cb) {
        for j in 0..LANES {
            acc[j] += x[j] * y[j];
        }
    }
    let mut tail = 0.0;
    for (x, y) in ra.iter().zip(rb) {
        tail += x * y;
    }
    lane_total(&acc, tail)
}

/// `d -= a * y`, then `s . d` on the new `d` (as [`dot`] sums it), in one pass.
#[inline]
fn sub_scaled_dot(d: &mut [f64], a: f64, y: &[f64], s: &[f64]) -> f64 {
    let n = d.len();
    let (y, s) = (&y[..n], &s[..n]);
    let mut acc = [0.0_f64; LANES];
    let m = n - n % LANES;
    for ((dc, yc), sc) in d[..m]
        .as_chunks_mut::<LANES>()
        .0
        .iter_mut()
        .zip(y[..m].as_chunks::<LANES>().0)
        .zip(s[..m].as_chunks::<LANES>().0)
    {
        for j in 0..LANES {
            dc[j] -= a * yc[j];
            acc[j] += sc[j] * dc[j];
        }
    }
    let mut tail = 0.0;
    for i in m..n {
        d[i] -= a * y[i];
        tail += s[i] * d[i];
    }
    lane_total(&acc, tail)
}

/// `d *= gamma`, then `y . d` on the new `d` (as [`dot`] sums it), in one pass.
#[inline]
fn scale_dot(d: &mut [f64], gamma: f64, y: &[f64]) -> f64 {
    let n = d.len();
    let y = &y[..n];
    let mut acc = [0.0_f64; LANES];
    let m = n - n % LANES;
    for (dc, yc) in d[..m].as_chunks_mut::<LANES>().0.iter_mut().zip(y[..m].as_chunks::<LANES>().0)
    {
        for j in 0..LANES {
            dc[j] *= gamma;
            acc[j] += yc[j] * dc[j];
        }
    }
    let mut tail = 0.0;
    for i in m..n {
        d[i] *= gamma;
        tail += y[i] * d[i];
    }
    lane_total(&acc, tail)
}

/// `d += c * s`, then `y . d` on the new `d` (as [`dot`] sums it), in one pass.
#[inline]
fn add_scaled_dot(d: &mut [f64], c: f64, s: &[f64], y: &[f64]) -> f64 {
    let n = d.len();
    let (s, y) = (&s[..n], &y[..n]);
    let mut acc = [0.0_f64; LANES];
    let m = n - n % LANES;
    for ((dc, sc), yc) in d[..m]
        .as_chunks_mut::<LANES>()
        .0
        .iter_mut()
        .zip(s[..m].as_chunks::<LANES>().0)
        .zip(y[..m].as_chunks::<LANES>().0)
    {
        for j in 0..LANES {
            dc[j] += c * sc[j];
            acc[j] += yc[j] * dc[j];
        }
    }
    let mut tail = 0.0;
    for i in m..n {
        d[i] += c * s[i];
        tail += y[i] * d[i];
    }
    lane_total(&acc, tail)
}

/// `s = x - x_old`, `y = g - g_old`, and `y . s` (as [`dot`] sums it), in one pass.
#[inline]
fn diff_dot(
    x: &[f64],
    x_old: &[f64],
    g: &[f64],
    g_old: &[f64],
    s: &mut [f64],
    y: &mut [f64],
) -> f64 {
    let n = s.len();
    let (x, x_old, g, g_old, y) = (&x[..n], &x_old[..n], &g[..n], &g_old[..n], &mut y[..n]);
    let mut acc = [0.0_f64; LANES];
    let m = n - n % LANES;
    for i in (0..m).step_by(LANES) {
        for j in 0..LANES {
            let k = i + j;
            s[k] = x[k] - x_old[k];
            y[k] = g[k] - g_old[k];
            acc[j] += y[k] * s[k];
        }
    }
    let mut tail = 0.0;
    for k in m..n {
        s[k] = x[k] - x_old[k];
        y[k] = g[k] - g_old[k];
        tail += y[k] * s[k];
    }
    lane_total(&acc, tail)
}

fn inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The limited-memory correction pairs, and the two-loop recursion over them.
#[derive(Debug)]
struct Memory {
    maxcor: usize,
    s: std::collections::VecDeque<Vec<f64>>,
    y: std::collections::VecDeque<Vec<f64>>,
    rho: std::collections::VecDeque<f64>,
    /// `matupd`'s `theta = y'y / y's` from the most recent accepted pair. The
    /// initial inverse Hessian is `H0 = (1/theta) I`.
    theta: f64,
    /// The two-loop's `alpha`, kept so a direction allocates nothing.
    alpha: Vec<f64>,
    /// A pair of vectors to fill with the next `s`, `y`: the oldest pair once the memory is
    /// full, else a skipped pair's, else none (then [`Self::spare`] allocates).
    spare: Option<(Vec<f64>, Vec<f64>)>,
}

impl Memory {
    fn new(maxcor: usize) -> Self {
        let maxcor = maxcor.max(1);
        Self {
            maxcor,
            s: std::collections::VecDeque::with_capacity(maxcor),
            y: std::collections::VecDeque::with_capacity(maxcor),
            rho: std::collections::VecDeque::with_capacity(maxcor),
            // `mainlb` initialises theta = 1, so the first direction is -g.
            theta: 1.0,
            alpha: Vec::with_capacity(maxcor),
            spare: None,
        }
    }

    fn len(&self) -> usize {
        self.s.len()
    }

    /// `mainlb`'s memory refresh: `col = 0`, `head = 1`, `theta = 1`,
    /// `iupdat = 0`.
    fn reset(&mut self) {
        self.s.clear();
        self.y.clear();
        self.rho.clear();
        self.theta = 1.0;
    }

    /// Two length-`n` vectors for the next pair; their contents are overwritten by the caller.
    fn spare(&mut self, n: usize) -> (Vec<f64>, Vec<f64>) {
        match self.spare.take() {
            Some((s, y)) if s.len() == n && y.len() == n => (s, y),
            _ => (vec![0.0; n], vec![0.0; n]),
        }
    }

    /// A pair the curvature test skipped: kept for the next [`Self::spare`].
    fn give_back(&mut self, s: Vec<f64>, y: Vec<f64>) {
        self.spare = Some((s, y));
    }

    /// Accept the pair `s`, `y`; a full memory drops its oldest pair, whose vectors become the
    /// next spare.
    fn push(&mut self, s: Vec<f64>, y: Vec<f64>) {
        let sy = dot(&y, &s);
        let yy = dot(&y, &y);
        self.theta = yy / sy;
        if self.s.len() == self.maxcor {
            if let (Some(os), Some(oy)) = (self.s.pop_front(), self.y.pop_front()) {
                self.spare = Some((os, oy));
            }
            self.rho.pop_front();
        }
        self.rho.push_back(1.0 / sy);
        self.s.push_back(s);
        self.y.push_back(y);
    }

    /// `d = -H g` by the standard two-loop recursion, started from `h0`'s `P^-1`, or from
    /// `H0 = (1/theta) I` without one. Each update of `d` is fused with the next dot product
    /// on it ([`sub_scaled_dot`], [`scale_dot`], [`add_scaled_dot`]), which sum exactly as
    /// [`dot`] does, so the direction is that of the plain recursion with [`dot`]'s products.
    fn two_loop(&mut self, g: &[f64], d: &mut [f64], h0: Option<&dyn Preconditioner>) {
        d.copy_from_slice(g);
        let k = self.len();
        self.alpha.clear();
        self.alpha.resize(k, 0.0);
        if k > 0 {
            // First loop, newest pair first: alpha_i = rho_i s_i . d, then d -= alpha_i y_i.
            let mut sd = dot(&self.s[k - 1], d);
            for i in (0..k).rev() {
                let a = self.rho[i] * sd;
                self.alpha[i] = a;
                if i > 0 {
                    sd = sub_scaled_dot(d, a, &self.y[i], &self.s[i - 1]);
                } else {
                    for (dv, yv) in d.iter_mut().zip(self.y[0].iter()) {
                        *dv -= a * yv;
                    }
                }
            }
        }
        let mut yd = match h0 {
            Some(p) => {
                p.apply(d);
                if k > 0 {
                    dot(&self.y[0], d)
                } else {
                    0.0
                }
            }
            None => {
                let gamma = 1.0 / self.theta;
                if k > 0 {
                    scale_dot(d, gamma, &self.y[0])
                } else {
                    for dv in d.iter_mut() {
                        *dv *= gamma;
                    }
                    0.0
                }
            }
        };
        // Second loop, oldest pair first: beta_i = rho_i y_i . d, then d += (alpha_i - beta_i) s_i.
        for i in 0..k {
            let b = self.rho[i] * yd;
            let c = self.alpha[i] - b;
            if i + 1 < k {
                yd = add_scaled_dot(d, c, &self.s[i], &self.y[i + 1]);
            } else {
                for (dv, sv) in d.iter_mut().zip(self.s[i].iter()) {
                    *dv += c * sv;
                }
            }
        }
        for dv in d.iter_mut() {
            *dv = -*dv;
        }
    }
}

/// What `dcsrch` wants next.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DcsrchTask {
    /// Evaluate `f` and `g'd` at the new `stp`.
    Fg,
    /// The strong Wolfe conditions hold.
    Converged,
    /// Rounding errors, the `xtol` test, or a step at a bound. `mainlb` accepts
    /// the step it leaves behind.
    Warning,
}

/// More-Thuente line search, following `dcsrch.f` from Lbfgsb.3.0 exactly. Finds a step
/// satisfying the strong Wolfe conditions; the exact iterate sequence depends on it.
#[derive(Debug)]
struct Dcsrch {
    brackt: bool,
    stage: u8,
    finit: f64,
    ginit: f64,
    gtest: f64,
    width: f64,
    width1: f64,
    stx: f64,
    fx: f64,
    gx: f64,
    sty: f64,
    fy: f64,
    gy: f64,
    stmin: f64,
    stmax: f64,
    first: bool,
}

impl Dcsrch {
    /// `dcsrch` with `task = 'START'`. `stpmin = 0`, `stpmax = big`, as `mainlb`
    /// passes on an unbounded problem.
    fn start(f0: f64, g0: f64, stp: f64) -> Self {
        Self {
            brackt: false,
            stage: 1,
            finit: f0,
            ginit: g0,
            gtest: LS_FTOL * g0,
            width: STPMAX_UNBOUNDED,
            width1: STPMAX_UNBOUNDED / 0.5,
            stx: 0.0,
            fx: f0,
            gx: g0,
            sty: 0.0,
            fy: f0,
            gy: g0,
            stmin: 0.0,
            stmax: stp + XTRAPU * stp,
            first: true,
        }
    }

    /// One `dcsrch` call: `f` and `g` are the objective and directional
    /// derivative at the current `stp`, which is updated in place.
    #[allow(clippy::too_many_lines)]
    fn step(&mut self, f: f64, g: f64, stp: &mut f64) -> DcsrchTask {
        if self.first {
            self.first = false;
            return DcsrchTask::Fg;
        }

        // ── termination tests, in the Fortran's order ───────────────────────
        let ftest = self.finit + *stp * self.gtest;
        if self.brackt && (*stp <= self.stmin || *stp >= self.stmax) {
            return DcsrchTask::Warning; // ROUNDING ERRORS PREVENT PROGRESS
        }
        if self.brackt && self.stmax - self.stmin <= LS_XTOL * self.stmax {
            return DcsrchTask::Warning; // XTOL TEST SATISFIED
        }
        if *stp >= STPMAX_UNBOUNDED && f <= ftest && g <= self.gtest {
            return DcsrchTask::Warning; // STP = STPMAX
        }
        if *stp <= 0.0 && (f > ftest || g >= self.gtest) {
            return DcsrchTask::Warning; // STP = STPMIN
        }

        // Enter stage 2 once the modified function is no longer needed.
        if self.stage == 1 && f <= ftest && g >= 0.0 {
            self.stage = 2;
        }
        // The strong Wolfe conditions.
        if f <= ftest && g.abs() <= LS_GTOL * (-self.ginit) {
            return DcsrchTask::Converged;
        }

        if self.stage == 1 && f <= self.fx && f > ftest {
            // On the MODIFIED function, so a step satisfying sufficient decrease
            // with equality is a stationary point of what dcstep sees.
            let fm = f - *stp * self.gtest;
            let mut fxm = self.fx - self.stx * self.gtest;
            let mut fym = self.fy - self.sty * self.gtest;
            let gm = g - self.gtest;
            let mut gxm = self.gx - self.gtest;
            let mut gym = self.gy - self.gtest;
            dcstep(
                &mut self.stx,
                &mut fxm,
                &mut gxm,
                &mut self.sty,
                &mut fym,
                &mut gym,
                stp,
                fm,
                gm,
                &mut self.brackt,
                self.stmin,
                self.stmax,
            );
            self.fx = fxm + self.stx * self.gtest;
            self.fy = fym + self.sty * self.gtest;
            self.gx = gxm + self.gtest;
            self.gy = gym + self.gtest;
        } else {
            dcstep(
                &mut self.stx,
                &mut self.fx,
                &mut self.gx,
                &mut self.sty,
                &mut self.fy,
                &mut self.gy,
                stp,
                f,
                g,
                &mut self.brackt,
                self.stmin,
                self.stmax,
            );
        }

        // Force a sufficient decrease in the interval size.
        if self.brackt {
            if (self.sty - self.stx).abs() >= 0.66 * self.width1 {
                *stp = self.stx + 0.5 * (self.sty - self.stx);
            }
            self.width1 = self.width;
            self.width = (self.sty - self.stx).abs();
        }

        if self.brackt {
            self.stmin = self.stx.min(self.sty);
            self.stmax = self.stx.max(self.sty);
        } else {
            self.stmin = *stp + XTRAPL * (*stp - self.stx);
            self.stmax = *stp + XTRAPU * (*stp - self.stx);
        }

        *stp = stp.clamp(0.0, STPMAX_UNBOUNDED);

        // If further progress is impossible, take the best step so far.
        if (self.brackt && (*stp <= self.stmin || *stp >= self.stmax))
            || (self.brackt && self.stmax - self.stmin <= LS_XTOL * self.stmax)
        {
            *stp = self.stx;
        }

        DcsrchTask::Fg
    }
}

/// A port of `dcstep.f`: one safeguarded cubic/quadratic step of the More-Thuente search.
/// Computes a trial step in the bracketed interval, or extrapolates beyond `stp` otherwise.
#[allow(clippy::too_many_arguments, clippy::similar_names)]
fn dcstep(
    stx: &mut f64,
    fx: &mut f64,
    dx: &mut f64,
    sty: &mut f64,
    fy: &mut f64,
    dy: &mut f64,
    stp: &mut f64,
    fp: f64,
    dp: f64,
    brackt: &mut bool,
    stpmin: f64,
    stpmax: f64,
) {
    let sgnd = dp * (*dx / dp.abs().max(f64::MIN_POSITIVE)).signum() * dp.abs();
    // Reproduces the Fortran's `sgnd = dp*(dx/abs(dx))` directly; a rearrangement would change rounding.
    let sgnd = if dx.abs() > 0.0 { dp * (*dx / dx.abs()) } else { sgnd };

    let stpf;
    if fp > *fx {
        // Case 1: higher function value; minimum is bracketed.
        let theta = 3.0 * (*fx - fp) / (*stp - *stx) + *dx + dp;
        let s = theta.abs().max(dx.abs()).max(dp.abs());
        let mut gamma = s * (((theta / s) * (theta / s)) - (*dx / s) * (dp / s)).sqrt();
        if *stp < *stx {
            gamma = -gamma;
        }
        let p = (gamma - *dx) + theta;
        let q = ((gamma - *dx) + gamma) + dp;
        let r = p / q;
        let stpc = *stx + r * (*stp - *stx);
        let stpq = *stx + ((*dx / ((*fx - fp) / (*stp - *stx) + *dx)) / 2.0) * (*stp - *stx);
        stpf = if (stpc - *stx).abs() < (stpq - *stx).abs() {
            stpc
        } else {
            stpc + (stpq - stpc) / 2.0
        };
        *brackt = true;
    } else if sgnd < 0.0 {
        // Case 2: lower value, derivatives of opposite sign; minimum is bracketed.
        let theta = 3.0 * (*fx - fp) / (*stp - *stx) + *dx + dp;
        let s = theta.abs().max(dx.abs()).max(dp.abs());
        let mut gamma = s * (((theta / s) * (theta / s)) - (*dx / s) * (dp / s)).sqrt();
        if *stp > *stx {
            gamma = -gamma;
        }
        let p = (gamma - dp) + theta;
        let q = ((gamma - dp) + gamma) + *dx;
        let r = p / q;
        let stpc = *stp + r * (*stx - *stp);
        let stpq = *stp + (dp / (dp - *dx)) * (*stx - *stp);
        stpf = if (stpc - *stp).abs() > (stpq - *stp).abs() { stpc } else { stpq };
        *brackt = true;
    } else if dp.abs() < dx.abs() {
        // Case 3: lower value, derivatives of the same sign, magnitude decreasing.
        let theta = 3.0 * (*fx - fp) / (*stp - *stx) + *dx + dp;
        let s = theta.abs().max(dx.abs()).max(dp.abs());
        // The case gamma = 0 only arises if the cubic does not tend to infinity
        // in the direction of the step.
        let mut gamma = s * (((theta / s) * (theta / s) - (*dx / s) * (dp / s)).max(0.0)).sqrt();
        if *stp > *stx {
            gamma = -gamma;
        }
        let p = (gamma - dp) + theta;
        let q = (gamma + (*dx - dp)) + gamma;
        let r = p / q;
        let stpc = if r < 0.0 && gamma != 0.0 {
            *stp + r * (*stx - *stp)
        } else if *stp > *stx {
            stpmax
        } else {
            stpmin
        };
        let stpq = *stp + (dp / (dp - *dx)) * (*stx - *stp);
        let mut cand = if *brackt {
            // A minimizer has been bracketed. If the cubic step is closer to stp
            // than the secant step, the cubic step is taken, otherwise the secant.
            let c = if (stpc - *stp).abs() < (stpq - *stp).abs() { stpc } else { stpq };
            if *stp > *stx {
                c.min(*stp + 0.66 * (*sty - *stp))
            } else {
                c.max(*stp + 0.66 * (*sty - *stp))
            }
        } else {
            // Not yet bracketed: take whichever of cubic/secant is farther from stp.
            let c = if (stpc - *stp).abs() > (stpq - *stp).abs() { stpc } else { stpq };
            c.clamp(stpmin, stpmax)
        };
        if !cand.is_finite() {
            cand = *stp;
        }
        stpf = cand;
    } else {
        // Case 4: lower value, derivatives of the same sign, magnitude not decreasing.
        if *brackt {
            let theta = 3.0 * (fp - *fy) / (*sty - *stp) + *dy + dp;
            let s = theta.abs().max(dy.abs()).max(dp.abs());
            let mut gamma = s * (((theta / s) * (theta / s)) - (*dy / s) * (dp / s)).sqrt();
            if *stp > *sty {
                gamma = -gamma;
            }
            let p = (gamma - dp) + theta;
            let q = ((gamma - dp) + gamma) + *dy;
            let r = p / q;
            stpf = *stp + r * (*sty - *stp);
        } else if *stp > *stx {
            stpf = stpmax;
        } else {
            stpf = stpmin;
        }
    }

    // Update the interval which contains a minimizer.
    if fp > *fx {
        *sty = *stp;
        *fy = fp;
        *dy = dp;
    } else {
        if sgnd < 0.0 {
            *sty = *stx;
            *fy = *fx;
            *dy = *dx;
        }
        *stx = *stp;
        *fx = fp;
        *dx = dp;
    }

    *stp = stpf;
}

#[cfg(test)]
#[path = "../tests/solve_lbfgs.rs"]
mod tests;
