//! L-BFGS-B — the replacement for `scipy.optimize.minimize(method="L-BFGS-B")`.
//!
//! Owned by the **Elastic core** track.
//!
//! `ADOPTED_TERMS.md` §8 measures this as the **only** solver on the adopted
//! plain route, called once per relax at `gtol = 1e-10`, `ftol = 1e-16`,
//! `maxcor = 30`, `maxiter = 400000`, `maxfun = 2 * maxiter`. Every converged
//! energy in `porting/reference/` is the output of that call, so the port's
//! agreement with the references is a property of this file more than of any
//! other in the crate.
//!
//! # Why hand-rolled, and what "faithful" means here
//!
//! The choice was measured, not assumed; PORT_LOG.md records the comparison.
//! The short version: **the reference numbers are the output of a specific
//! sequence of iterates**, and only the *converged* energy and iteration count
//! are recorded, so the agreement test is end-to-end. A generic L-BFGS with a
//! different line search reaches a different point of the same basin — the energy
//! agrees to a few significant figures, not to 1e-9 — because these problems have
//! very flat minima (`ADOPTED_TERMS.md` §3.9 records a fixture where adding a
//! restraint left the energy bit-identical and moved only the termination label).
//!
//! So this is a port of the **control flow of Nocedal and Zhu's `mainlb`** as
//! SciPy calls it, not a fresh L-BFGS:
//!
//! - the More-Thuente line search `dcsrch`/`dcstep`, at `mainlb`'s own
//!   `ftol = 1e-3`, `gtol = 0.9`, `xtol = 0.1`, `xtrapl = 1.1`, `xtrapu = 4.0`;
//! - `lnsrlb`'s first-iteration step `stp = min(1/||d||, stpmax)` and `stp = 1`
//!   thereafter;
//! - the two convergence tests in `mainlb`'s order — projected-gradient
//!   infinity norm against `pgtol` first, then the relative reduction of `f`
//!   against `factr * epsmch`;
//! - `matupd`'s curvature test `y's > epsmch * (-gdold * stp)`, which SKIPS the
//!   update rather than taking it, and `theta = y'y / y's` as the scaling;
//! - and the failure path that produces the `abnormal` label: line-search failure
//!   with an EMPTY correction memory terminates
//!   `ABNORMAL_TERMINATION_IN_LNSRCH`, while failure with a non-empty memory
//!   *discards the memory and restarts*. Two fixtures terminate `abnormal`
//!   (`origami_plus2`, `Nanopore_8H_bKL`) and reproducing them requires this
//!   distinction, not just an error return.
//!
//! # What is NOT bit-faithful, stated plainly
//!
//! The search direction. `mainlb` computes it as `cauchy` (generalised Cauchy
//! point) followed by `subsm` (subspace minimisation) using the **compact
//! representation** `B = theta*I - W M W'`. With no bounds — and `relax` sets
//! none; it removes fixed vertices from the variable vector instead of bounding
//! them — every breakpoint in `cauchy` is at infinity, the free set is
//! everything, and `subsm` returns exactly `d = -H g` for the same
//! limited-memory matrix. [`two_loop`] computes that same vector by the standard
//! recursion. The two are an **algebraic identity**, so they agree to rounding,
//! but they do not agree bit-for-bit, and over thousands of iterations the
//! iterates diverge. See PORT_LOG.md for the measured consequence.
//!
//! Bounds are therefore **not implemented**: this is the "B" driver's control
//! flow applied to an unbounded problem, which is exactly how the adopted path
//! uses it. Adding real bound handling means porting `cauchy`/`subsm`; the API
//! has no bounds argument so a caller cannot silently get wrong answers by
//! passing some.

/// Machine epsilon, `numpy.finfo(float).eps`. `mainlb`'s `epsmch`.
const EPSMCH: f64 = f64::EPSILON;

/// `mainlb`'s unbounded maximum step, `big`.
const STPMAX_UNBOUNDED: f64 = 1.0e10;

/// Line-search tolerances, from `mainlb`'s own declarations — not tunable
/// options in SciPy, so not options here either.
const LS_FTOL: f64 = 1.0e-3;
const LS_GTOL: f64 = 0.9;
const LS_XTOL: f64 = 0.1;
const XTRAPL: f64 = 1.1;
const XTRAPU: f64 = 4.0;

/// SciPy's `minimize(method="L-BFGS-B", options=...)` surface, with the adopted
/// path's values as the defaults.
///
/// `ftol` is SciPy's, not the Fortran's: SciPy passes `factr = ftol / eps` to
/// `setulb`, and the Fortran tests `fold - f <= factr * epsmch * max(...)`, which
/// is `<= ftol * max(...)`. So the value here is the SciPy one and the conversion
/// happens internally, matching what a caller reading `solve/elastic.py` expects.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// Stop when the infinity norm of the projected gradient is `<= gtol`.
    /// Python: `relax(gtol=1e-10)`.
    pub gtol: f64,
    /// Stop when `(f_k - f_{k+1}) / max(|f_k|, |f_{k+1}|, 1) <= ftol`.
    /// Python: `options={"ftol": 1e-16}`.
    pub ftol: f64,
    /// Correction-pair memory. Python: `options={"maxcor": 30}`.
    pub maxcor: usize,
    /// Iteration cap. Python: `relax(maxiter=20000)`, but the adopted path passes
    /// `plain_maxiter = 400000`.
    pub maxiter: usize,
    /// Function-evaluation cap. Python: `maxfun = maxiter * 2`.
    pub maxfun: usize,
    /// Line-search step cap per iteration. SciPy's `maxls`, default 20; the
    /// Fortran's own `iback >= 20` bail-out.
    pub maxls: usize,
    /// Which line search. [`LineSearch::MoreThuente`] is the Fortran's and the
    /// default; the alternative exists to MEASURE the cost of using a generic one,
    /// not to be used. See [`LineSearch`].
    pub line_search: LineSearch,
}

/// Which line search the driver uses.
///
/// This enum exists because the brief asked for the optimiser choice to be
/// measured rather than argued, and the crates that would have supplied the
/// alternative could not be built here (no `gfortran`, and the binding
/// generator's dependency tree does not unpack in this sandbox — see
/// PORT_LOG.md). The substance of the choice is the **line search**: a generic
/// L-BFGS such as `argmin`'s is the same two-loop recursion with a different
/// step rule, so switching the step rule inside this driver measures the same
/// difference the crate comparison would have, on the real fixtures, with
/// everything else held fixed.
///
/// Results are in PORT_LOG.md. [`LineSearch::Backtracking`] is a measurement
/// instrument; do not ship a solve on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LineSearch {
    /// `dcsrch`/`dcstep`, the Fortran's own — strong Wolfe, two-stage modified
    /// function, cubic/quadratic safeguarded interpolation.
    #[default]
    MoreThuente,
    /// Armijo backtracking at `rho = 0.5`, `c1 = 1e-4`: accept the first step that
    /// gives sufficient decrease, halving until it does.
    ///
    /// Enforces **no curvature condition**, so the correction pairs it feeds the
    /// memory are of much lower quality — which is the measurement's point.
    Backtracking,
}

impl Default for Options {
    /// The adopted path's options: `gtol = 1e-10`, `ftol = 1e-16`,
    /// `maxcor = 30`, `maxiter = 400000`, `maxfun = 800000`, `maxls = 20`.
    fn default() -> Self {
        Self {
            gtol: 1.0e-10,
            ftol: 1.0e-16,
            maxcor: 30,
            maxiter: 400_000,
            maxfun: 800_000,
            maxls: 20,
            line_search: LineSearch::MoreThuente,
        }
    }
}

/// Why the minimiser stopped, as SciPy's `warnflag` plus the message text.
///
/// The **message text matters**: `analysis/report.py::termination` classifies a
/// solve by grepping it for `"ABNORMAL"` and for `"ITERATION"` + `"LIMIT"`, and
/// `model::build::Termination::classify` reproduces that. So these strings are
/// part of the contract, not diagnostics — they are SciPy's
/// `status_messages[task[0]] + ": " + task_messages[task[1]]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Exit {
    /// `sbgnrm <= pgtol`. SciPy: `"CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL"`.
    ConvergedGradient,
    /// `fold - f <= factr*epsmch*max(...)`. SciPy:
    /// `"CONVERGENCE: RELATIVE REDUCTION OF F <= FACTR*EPSMCH"`.
    ConvergedFunction,
    /// Iteration cap. SciPy: `"STOP: TOTAL NO. OF ITERATIONS REACHED LIMIT"`.
    IterationLimit,
    /// Evaluation cap. SciPy:
    /// `"STOP: TOTAL NO. OF F,G EVALUATIONS EXCEEDS LIMIT"`.
    EvaluationLimit,
    /// Line search failed with no correction pairs to discard. SciPy:
    /// `"ABNORMAL: "`. **A reproduced outcome on two fixtures, not an error.**
    AbnormalLineSearch,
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
        }
    }

    /// SciPy's `warnflag`: 0 converged, 1 a cap, 2 anything else. `success` is
    /// `warnflag == 0`.
    #[must_use]
    pub fn warnflag(self) -> i32 {
        match self {
            Self::ConvergedGradient | Self::ConvergedFunction => 0,
            Self::IterationLimit | Self::EvaluationLimit => 1,
            Self::AbnormalLineSearch => 2,
        }
    }

    /// SciPy's `result.success`.
    #[must_use]
    pub fn success(self) -> bool {
        self.warnflag() == 0
    }
}

/// What [`minimize`] returns. SciPy's `OptimizeResult`, narrowed to the fields
/// `solve/elastic.py::relax` reads (`x`, `nit`, `nfev`, `message`).
#[derive(Debug, Clone)]
pub struct Result_ {
    /// The final parameter vector.
    pub x: Vec<f64>,
    /// Its objective value.
    pub fun: f64,
    /// Its gradient.
    pub jac: Vec<f64>,
    /// Iterations. SciPy: `nit`.
    pub n_iter: usize,
    /// Objective evaluations. SciPy: `nfev`.
    pub n_fev: usize,
    /// Why it stopped.
    pub exit: Exit,
    /// Correction pairs held at exit. Not in SciPy's result; recorded because it
    /// is what distinguishes an `abnormal` exit from a restart, and a diagnosis of
    /// `abnormal` is unreadable without it.
    pub n_corrections: usize,
    /// Times the memory was discarded and the iteration restarted
    /// (`RESTART_FROM_LNSRCH`). Also not in SciPy's result, and also the thing you
    /// want when a solve behaves oddly.
    pub n_restarts: usize,
    /// Times the curvature test rejected an update. `mainlb`'s `nskip`.
    pub n_skipped_updates: usize,
}

/// What an observer tells the driver to do after an iterate.
///
/// Added by the app-shell track for the GUI's cancel button. The observer is
/// **read-only with respect to the iteration**: it sees `x`, `f` and `|g|` and
/// returns one of these, and nothing it does can change the sequence of iterates.
/// `minimize` with a [`NoObserver`] therefore produces bit-identical output to
/// [`minimize`], which the whole parity suite pins.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Control {
    /// Keep going.
    Continue,
    /// Stop now and report [`Outcome::Cancelled`].
    Stop,
}

/// One iterate, handed to an [`Observer`].
#[derive(Debug, Clone, Copy)]
pub struct Progress<'a> {
    /// Iterations completed.
    pub n_iter: usize,
    /// Objective evaluations so far.
    pub n_fev: usize,
    /// Objective at this iterate.
    pub energy: f64,
    /// **Infinity** norm of the gradient at this iterate — the same norm
    /// [`crate::solve::elastic::RelaxResult::grad_norm`] reports, so a progress
    /// readout and the final report are on one scale. It is NOT the L2 norm.
    pub grad_inf: f64,
    /// The parameter vector at this iterate.
    pub x: &'a [f64],
}

/// Watches a solve in flight.
pub trait Observer {
    /// Called once per accepted iterate, AFTER the convergence tests.
    ///
    /// Returning [`Control::Stop`] ends the solve as [`Outcome::Cancelled`] —
    /// note it cannot turn a converged run into a cancelled one, because a run
    /// that satisfied a convergence test on this iterate has already broken out.
    fn on_iterate(&mut self, p: &Progress<'_>) -> Control;
}

/// An observer that watches nothing, for the plain [`minimize`] path.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoObserver;

impl Observer for NoObserver {
    #[inline]
    fn on_iterate(&mut self, _p: &Progress<'_>) -> Control {
        Control::Continue
    }
}

/// What [`minimize_observed`] returns.
///
/// Cancellation is a **separate outcome, not an [`Exit`] variant and not a
/// [`crate::model::Termination`]**. That is deliberate and it is the whole point
/// of the type: `Termination` is the three-value contract
/// `converged | iteration_cap | abnormal`, every one of which describes a run
/// that finished, and `Termination::classify` reads a message string — a
/// cancelled run carrying any message that does not say "ABNORMAL" would be
/// classified `converged`. There is no partial result here to misreport.
#[derive(Debug, Clone)]
pub enum Outcome {
    /// The solve ran to one of the five [`Exit`] conditions.
    Completed(Box<Result_>),
    /// The observer asked to stop. There is **no result**: the iterate reached
    /// is not a minimum and must not be scored, written or exported.
    Cancelled {
        /// Iterations completed before the stop.
        n_iter: usize,
        /// Objective evaluations before the stop.
        n_fev: usize,
    },
}

/// Minimise `f` from `x0`.
///
/// `f(x, grad) -> value` writes the gradient into `grad` and returns the
/// objective — the `jac=True` convention of `scipy.optimize.minimize`, which
/// `solve/elastic.py` uses (`return E, g[free].ravel()`). `FnMut` because a
/// stateful term (a Verlet list) mutates as it evaluates.
///
/// Unbounded. See the module docs for why that is the whole of the adopted path's
/// requirement, and what would have to be ported to add bounds.
///
/// # Panics
///
/// Never on a finite problem. A non-finite objective at `x0` returns immediately
/// with [`Exit::AbnormalLineSearch`] rather than looping — the Fortran has no such
/// guard and spins.
pub fn minimize<F>(f: F, x0: &[f64], opt: &Options) -> Result_
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
{
    match minimize_observed(f, x0, opt, &mut NoObserver) {
        Outcome::Completed(r) => *r,
        // Unreachable: `NoObserver` never returns `Stop`. Stated as a panic
        // rather than a silent default so a future observer wired in by mistake
        // cannot make this path return a fabricated result.
        Outcome::Cancelled { .. } => {
            unreachable!("NoObserver cannot cancel; see lbfgs::Outcome")
        }
    }
}

/// [`minimize`] with an [`Observer`] that can report progress and cancel.
///
/// See [`Outcome`] for why cancellation is not a termination label.
///
/// # Panics
///
/// As [`minimize`].
#[allow(clippy::too_many_lines)]
pub fn minimize_observed<F, O>(mut f: F, x0: &[f64], opt: &Options, obs: &mut O) -> Outcome
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
    O: Observer + ?Sized,
{
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut g = vec![0.0; n];
    let mut fx = f(&x, &mut g);
    let mut n_fev = 1;
    let mut n_iter = 0;
    let mut n_restarts = 0;
    let mut n_skipped = 0;

    // `factr * epsmch` in the Fortran, which SciPy reaches by `factr = ftol/eps`.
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
        }));
    }

    // `projgr`: with no bounds the projected gradient is the gradient, and its
    // norm is the INFINITY norm. Not the L2 norm — `RelaxResult.grad_norm`'s own
    // comment is emphatic that elastic.py reports L-inf while the bendable route
    // reports L2 and that the two are not comparable.
    let mut sbgnrm = inf_norm(&g);
    if sbgnrm <= opt.gtol {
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
        }));
    }

    let mut mem = Memory::new(opt.maxcor);
    let mut d = vec![0.0; n];
    let mut x_old = vec![0.0; n];
    let mut g_old = vec![0.0; n];

    let exit = loop {
        // ── search direction ────────────────────────────────────────────────
        // `cauchy` + `subsm` on an unbounded problem; see the module docs.
        mem.two_loop(&g, &mut d);

        let dtd: f64 = d.iter().map(|v| v * v).sum();
        let dnorm = dtd.sqrt();

        // `lnsrlb`: first iteration takes a unit-length step, later ones stp = 1.
        let mut stp = if n_iter == 0 {
            (1.0 / dnorm).min(STPMAX_UNBOUNDED)
        } else {
            1.0
        };

        x_old.copy_from_slice(&x);
        g_old.copy_from_slice(&g);
        let f_old = fx;

        let mut gd: f64 = dot(&g, &d);
        // `lnsrlb`'s info = -4: the direction is not a descent direction. With a
        // positive-definite limited-memory matrix this cannot happen; with a
        // skipped update it can, and the Fortran treats it as a line-search
        // failure rather than continuing uphill.
        let mut ls_failed = gd >= 0.0;
        let gd_old = gd;

        let mut iback = 0usize;
        match opt.line_search {
            LineSearch::MoreThuente => {
                let mut ls = if ls_failed {
                    None
                } else {
                    Some(Dcsrch::start(fx, gd, stp))
                };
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
                            // `dcsrch` returning WARNING is not itself a failure
                            // in `mainlb` — the step it leaves behind is accepted.
                            // Only `info != 0` (never set on this path) and
                            // `iback >= 20` are.
                            break;
                        }
                    }
                }
            }
            LineSearch::Backtracking => {
                // Armijo only, no curvature condition. The measurement arm.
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
            // `mainlb` label 666. Restore the previous iterate, then branch on
            // whether there is a memory to discard.
            x.copy_from_slice(&x_old);
            g.copy_from_slice(&g_old);
            fx = f_old;
            if mem.len() == 0 {
                // Nothing left to try: this is the `abnormal` label the
                // references carry on two fixtures. `iter` is incremented before
                // the exit, as the Fortran does.
                n_iter += 1;
                break Exit::AbnormalLineSearch;
            }
            // Discard the memory and restart from the same point. The next
            // direction is therefore steepest descent.
            mem.reset();
            n_restarts += 1;
            continue;
        }

        // ── a new iterate ───────────────────────────────────────────────────
        n_iter += 1;

        sbgnrm = inf_norm(&g);
        if sbgnrm <= opt.gtol {
            break Exit::ConvergedGradient;
        }
        // `mainlb`: ddum = max(|fold|, |f|, 1).
        let ddum = f_old.abs().max(fx.abs()).max(1.0);
        if f_old - fx <= f_tol * ddum {
            break Exit::ConvergedFunction;
        }
        // SciPy's driver applies these caps in the wrapper, after the Fortran
        // reports a new iterate — so they are checked AFTER the convergence
        // tests, and a run that converges on its last allowed iteration reports
        // convergence rather than a cap.
        if n_iter >= opt.maxiter {
            break Exit::IterationLimit;
        }
        if n_fev > opt.maxfun {
            break Exit::EvaluationLimit;
        }

        // ── the observer ────────────────────────────────────────────────────
        // Placed AFTER every break test, so an iterate that satisfied a
        // convergence test or a cap has already left the loop and cannot be
        // relabelled `Cancelled`. `sbgnrm` is the infinity norm just computed
        // for the gtol test — reused rather than recomputed, so the number the
        // UI shows is the number the driver tested.
        if obs.on_iterate(&Progress {
            n_iter,
            n_fev,
            energy: fx,
            grad_inf: sbgnrm,
            x: &x,
        }) == Control::Stop
        {
            return Outcome::Cancelled { n_iter, n_fev };
        }

        // ── update the memory ───────────────────────────────────────────────
        // `matupd`'s curvature test. Note it SKIPS the pair and keeps going,
        // rather than restarting: `dr = y's`, `ddum = -gdold*stp`, skip when
        // `dr <= epsmch*ddum`.
        let mut s = vec![0.0; n];
        let mut y = vec![0.0; n];
        for i in 0..n {
            s[i] = x[i] - x_old[i];
            y[i] = g[i] - g_old[i];
        }
        let dr = dot(&y, &s);
        if dr <= EPSMCH * (-gd_old * stp) {
            n_skipped += 1;
        } else {
            mem.push(s, y);
        }
    };

    let n_corrections = mem.len();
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
    }))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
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
}

impl Memory {
    fn new(maxcor: usize) -> Self {
        Self {
            maxcor: maxcor.max(1),
            s: std::collections::VecDeque::new(),
            y: std::collections::VecDeque::new(),
            rho: std::collections::VecDeque::new(),
            // `mainlb` initialises theta = 1, so the first direction is -g.
            theta: 1.0,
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

    fn push(&mut self, s: Vec<f64>, y: Vec<f64>) {
        let sy = dot(&y, &s);
        let yy = dot(&y, &y);
        self.theta = yy / sy;
        if self.s.len() == self.maxcor {
            self.s.pop_front();
            self.y.pop_front();
            self.rho.pop_front();
        }
        self.rho.push_back(1.0 / sy);
        self.s.push_back(s);
        self.y.push_back(y);
    }

    /// `d = -H g` by the standard two-loop recursion, with `H0 = (1/theta) I`.
    ///
    /// Algebraically identical to what `cauchy` + `subsm` produce on an unbounded
    /// problem; see the module docs for what that does and does not buy.
    fn two_loop(&self, g: &[f64], d: &mut [f64]) {
        d.copy_from_slice(g);
        let k = self.len();
        let mut alpha = vec![0.0; k];
        for i in (0..k).rev() {
            let a = self.rho[i] * dot(&self.s[i], d);
            alpha[i] = a;
            for (dv, yv) in d.iter_mut().zip(self.y[i].iter()) {
                *dv -= a * yv;
            }
        }
        let gamma = 1.0 / self.theta;
        for dv in d.iter_mut() {
            *dv *= gamma;
        }
        for i in 0..k {
            let b = self.rho[i] * dot(&self.y[i], d);
            let c = alpha[i] - b;
            for (dv, sv) in d.iter_mut().zip(self.s[i].iter()) {
                *dv += c * sv;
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

/// More-Thuente line search — a port of `dcsrch.f` from Lbfgsb.3.0.
///
/// Finds a step satisfying the strong Wolfe conditions
/// `f(stp) <= f(0) + ftol*stp*f'(0)` and `|f'(stp)| <= gtol*|f'(0)|`, by
/// maintaining an interval of uncertainty and a two-stage modified-function
/// trick: while `stage == 1` the search works on `f(stp) - ftol*stp*f'(0)`, which
/// has a zero derivative at a point satisfying the sufficient-decrease condition
/// with equality, so the bracket cannot collapse onto a point that satisfies
/// decrease but not curvature.
///
/// Ported faithfully because it is the largest determinant of which iterate
/// sequence a run takes, and the reference energies are the end of one specific
/// sequence.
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

        // ── update the interval of uncertainty ──────────────────────────────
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

        // Set the minimum and maximum steps allowed for stp.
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

/// A port of `dcstep.f`: one safeguarded cubic/quadratic step of the
/// More-Thuente search.
///
/// Computes a trial step in the interval bracketed by `stx` and `sty`, or
/// extrapolates beyond `stp` when the interval is not yet bracketed. Four cases,
/// which the Fortran's comments name: higher function value, lower function value
/// with derivatives of opposite sign, lower value with same sign and decreasing
/// magnitude, and lower value with same sign and non-decreasing magnitude.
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
    // The Fortran writes `sgnd = dp*(dx/abs(dx))`; reproduce that directly rather
    // than through a rearrangement that changes the rounding.
    let sgnd = if dx.abs() > 0.0 {
        dp * (*dx / dx.abs())
    } else {
        sgnd
    };

    let stpf;
    if fp > *fx {
        // Case 1: a higher function value. The minimum is bracketed. If the cubic
        // step is closer to stx than the quadratic step, the cubic step is taken,
        // otherwise the average of the cubic and quadratic steps.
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
        // Case 2: a lower function value and derivatives of opposite sign. The
        // minimum is bracketed. If the cubic step is farther from stp than the
        // secant step, the cubic step is taken, otherwise the secant step.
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
        stpf = if (stpc - *stp).abs() > (stpq - *stp).abs() {
            stpc
        } else {
            stpq
        };
        *brackt = true;
    } else if dp.abs() < dx.abs() {
        // Case 3: a lower function value, derivatives of the same sign, and the
        // magnitude of the derivative decreases. The cubic step is computed only
        // if the cubic tends to infinity in the direction of the step or if the
        // minimum of the cubic is beyond stp; otherwise the cubic step is defined
        // to be the secant step.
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
            let c = if (stpc - *stp).abs() < (stpq - *stp).abs() {
                stpc
            } else {
                stpq
            };
            if *stp > *stx {
                c.min(*stp + 0.66 * (*sty - *stp))
            } else {
                c.max(*stp + 0.66 * (*sty - *stp))
            }
        } else {
            // A minimizer has not been bracketed. If the cubic step is farther
            // from stp than the secant step, the cubic step is taken, otherwise
            // the secant step.
            let c = if (stpc - *stp).abs() > (stpq - *stp).abs() {
                stpc
            } else {
                stpq
            };
            c.clamp(stpmin, stpmax)
        };
        if !cand.is_finite() {
            cand = *stp;
        }
        stpf = cand;
    } else {
        // Case 4: a lower function value, derivatives of the same sign, and the
        // magnitude of the derivative does not decrease. If the minimum is not
        // bracketed, the step is either stpmin or stpmax, otherwise the cubic step
        // is taken.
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
mod tests {
    use super::*;

    /// A quadratic in n dimensions with a known minimum. The point is that
    /// L-BFGS-B on a quadratic with a good initial scaling should converge in a
    /// handful of iterations; a wrong two-loop recursion takes many more.
    fn quadratic(x: &[f64], g: &mut [f64]) -> f64 {
        // f = sum_i i_scale * (x_i - i)^2
        let mut e = 0.0;
        for i in 0..x.len() {
            #[allow(clippy::cast_precision_loss)]
            let target = i as f64;
            #[allow(clippy::cast_precision_loss)]
            let k = 1.0 + i as f64;
            let d = x[i] - target;
            e += k * d * d;
            g[i] = 2.0 * k * d;
        }
        e
    }

    #[test]
    fn finds_a_quadratic_minimum() {
        let x0 = vec![5.0; 8];
        let r = minimize(quadratic, &x0, &Options::default());
        assert!(r.exit.success(), "{:?} {}", r.exit, r.exit.message());
        for (i, &v) in r.x.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let target = i as f64;
            assert!((v - target).abs() < 1e-7, "x[{i}] = {v}");
        }
        assert!(r.fun < 1e-14, "f = {}", r.fun);
        // A quadratic in 8 variables with maxcor 30 is solved by an exact
        // limited-memory Hessian well before 60 iterations.
        assert!(r.n_iter < 60, "{} iterations on a quadratic", r.n_iter);
    }

    /// Records every iterate it is shown, and optionally stops at one.
    struct Recorder {
        seen: Vec<(usize, f64, f64)>,
        stop_at: Option<usize>,
    }

    impl Observer for Recorder {
        fn on_iterate(&mut self, p: &Progress<'_>) -> Control {
            self.seen.push((p.n_iter, p.energy, p.grad_inf));
            if self.stop_at == Some(p.n_iter) {
                Control::Stop
            } else {
                Control::Continue
            }
        }
    }

    #[test]
    fn an_observer_that_never_stops_changes_nothing_about_the_result() {
        // The whole parity suite rests on this: adding the observer hook must
        // not perturb the iterate sequence by so much as one ulp, or every
        // reference energy in PORT_LOG would have to be re-measured.
        let x0 = vec![5.0; 8];
        let plain = minimize(quadratic, &x0, &Options::default());
        let mut rec = Recorder {
            seen: Vec::new(),
            stop_at: None,
        };
        let Outcome::Completed(obs) =
            minimize_observed(quadratic, &x0, &Options::default(), &mut rec)
        else {
            panic!("an observer that never stops must not cancel");
        };
        assert_eq!(plain.n_iter, obs.n_iter);
        assert_eq!(plain.n_fev, obs.n_fev);
        assert_eq!(plain.exit, obs.exit);
        // Bit-identical, not within a tolerance.
        assert_eq!(plain.fun.to_bits(), obs.fun.to_bits(), "objective moved");
        for (a, b) in plain.x.iter().zip(obs.x.iter()) {
            assert_eq!(a.to_bits(), b.to_bits(), "iterate moved");
        }
    }

    #[test]
    fn the_observer_sees_the_same_infinity_norm_the_gtol_test_used() {
        let x0 = vec![5.0; 8];
        let mut rec = Recorder {
            seen: Vec::new(),
            stop_at: None,
        };
        let Outcome::Completed(r) =
            minimize_observed(quadratic, &x0, &Options::default(), &mut rec)
        else {
            panic!("must complete");
        };
        assert!(!rec.seen.is_empty(), "no iterate was reported");
        // The last iterate the observer saw is the one before the run broke out
        // of the loop, so the observer count is one short of the iteration count
        // whenever the run ended on a convergence test — which is exactly what
        // "the observer is placed after every break test" means.
        assert!(
            rec.seen.len() < r.n_iter || r.n_iter == 0,
            "observer saw {} of {} iterations — it must not fire on the \
             iterate that terminated the loop",
            rec.seen.len(),
            r.n_iter
        );
        // Energy decreases monotonically across reported iterates: the line
        // search accepts only sufficient-decrease steps.
        for w in rec.seen.windows(2) {
            assert!(w[1].1 <= w[0].1, "energy rose: {:?} -> {:?}", w[0], w[1]);
        }
        // The reported norm is the infinity norm, so it is >= 0 and finite.
        assert!(rec.seen.iter().all(|s| s.2.is_finite() && s.2 >= 0.0));
    }

    #[test]
    fn a_cancelled_solve_returns_no_result_at_all() {
        // Cancellation must not produce a `Result_` a caller could mistake for a
        // finished solve. The type is the guarantee; this pins it.
        let x0 = vec![5.0; 8];
        let mut rec = Recorder {
            seen: Vec::new(),
            stop_at: Some(2),
        };
        match minimize_observed(quadratic, &x0, &Options::default(), &mut rec) {
            Outcome::Cancelled { n_iter, n_fev } => {
                assert_eq!(n_iter, 2);
                assert!(n_fev >= 2);
            }
            Outcome::Completed(_) => panic!("Stop must not yield a result"),
        }
    }

    /// Rosenbrock, the standard non-quadratic check. Converges only if the line
    /// search actually enforces the Wolfe conditions.
    fn rosenbrock(x: &[f64], g: &mut [f64]) -> f64 {
        let mut e = 0.0;
        g.iter_mut().for_each(|v| *v = 0.0);
        for i in 0..x.len() - 1 {
            let a = x[i + 1] - x[i] * x[i];
            let b = 1.0 - x[i];
            e += 100.0 * a * a + b * b;
            g[i] += -400.0 * x[i] * a - 2.0 * b;
            g[i + 1] += 200.0 * a;
        }
        e
    }

    #[test]
    fn solves_rosenbrock() {
        let r = minimize(
            rosenbrock,
            &[-1.2, 1.0, -1.2, 1.0, -1.2],
            &Options::default(),
        );
        assert!(r.exit.success(), "{:?}", r.exit);
        assert!(r.fun < 1e-12, "f = {}", r.fun);
        assert!(r.x.iter().all(|v| (v - 1.0).abs() < 1e-5), "{:?}", r.x);
    }

    #[test]
    fn starting_at_the_minimum_converges_on_the_gradient_test() {
        // Zero iterations, and the gradient test rather than the function test:
        // `mainlb` runs `projgr` before entering the loop.
        let r = minimize(quadratic, &[0.0, 1.0, 2.0, 3.0], &Options::default());
        assert_eq!(r.exit, Exit::ConvergedGradient);
        assert_eq!(r.n_iter, 0);
        assert_eq!(r.n_fev, 1);
    }

    #[test]
    fn the_iteration_cap_reports_the_scipy_message() {
        let opt = Options {
            maxiter: 3,
            ..Options::default()
        };
        let r = minimize(rosenbrock, &[-1.2, 1.0, -5.0, 8.0], &opt);
        assert_eq!(r.exit, Exit::IterationLimit);
        assert_eq!(r.n_iter, 3);
        // `analysis/report.py::hit_iteration_cap` greps for these two words.
        let m = r.exit.message().to_uppercase();
        assert!(m.contains("ITERATION") && m.contains("LIMIT"));
        assert!(!r.exit.success(), "a cap is not a convergence");
    }

    #[test]
    fn the_evaluation_cap_is_distinct_from_the_iteration_cap() {
        let opt = Options {
            maxfun: 5,
            maxiter: 100_000,
            ..Options::default()
        };
        let r = minimize(rosenbrock, &[-1.2, 1.0, -5.0, 8.0], &opt);
        assert_eq!(r.exit, Exit::EvaluationLimit);
        // Must NOT read as an iteration cap: `hit_iteration_cap` would then
        // mislabel it, and the two are different diagnoses.
        let m = r.exit.message().to_uppercase();
        assert!(!(m.contains("ITERATION") && m.contains("LIMIT")));
    }

    #[test]
    fn a_loose_ftol_converges_on_the_relative_reduction_test() {
        // `RELATIVE REDUCTION OF F <= FACTR*EPSMCH` is the branch most reference
        // `converged` labels come from, so it needs its own test. Verified against
        // scipy at the same options (`quad_ftol` in the probe set): scipy reports
        // this exit too.
        let opt = Options {
            ftol: 1e-2,
            ..Options::default()
        };
        let r = minimize(quadratic, &[5.0; 8], &opt);
        assert_eq!(r.exit, Exit::ConvergedFunction);
        assert!(r.exit.success());
    }

    #[test]
    fn a_linear_objective_runs_out_of_evaluations_rather_than_converging() {
        // A linear f has no minimum: the curvature condition can never hold, every
        // curvature test skips its update, and the search extrapolates to stpmax
        // forever. Scipy does exactly this (`linear4` in the probe set:
        // `STOP: TOTAL NO. OF F,G EVALUATIONS EXCEEDS LIMIT`), which is why the
        // expectation here is a cap and not an abnormal exit — the line search
        // does not fail, it succeeds at a useless step.
        let opt = Options {
            maxfun: 2000,
            ..Options::default()
        };
        let r = minimize(
            |x: &[f64], g: &mut [f64]| {
                g.iter_mut().for_each(|v| *v = 1e-8);
                1.0 + 1e-8 * x.iter().sum::<f64>()
            },
            &[0.0; 4],
            &opt,
        );
        assert_eq!(r.exit, Exit::EvaluationLimit);
        assert!(r.n_skipped_updates > 0, "every curvature test must skip");
    }

    #[test]
    fn a_non_finite_objective_at_the_start_is_abnormal_not_a_hang() {
        let r = minimize(
            |_x: &[f64], g: &mut [f64]| {
                g.iter_mut().for_each(|v| *v = 1.0);
                f64::NAN
            },
            &[0.0; 3],
            &Options::default(),
        );
        assert_eq!(r.exit, Exit::AbnormalLineSearch);
        assert!(r.exit.message().to_uppercase().contains("ABNORMAL"));
    }

    #[test]
    fn a_line_search_that_cannot_improve_stalls_where_scipy_stalls() {
        // A gradient that lies about the function: `g` says "go left", `f` rises
        // whichever way you step. Verified against scipy (`uphill1` in the probe
        // set): it takes ONE iteration, spends 19 evaluations inside the line
        // search bisecting toward zero, and exits
        // `CONVERGENCE: RELATIVE REDUCTION OF F <= FACTR*EPSMCH` — not abnormal.
        //
        // Worth stating why this test exists at all in this shape: the first
        // version of it asserted `AbnormalLineSearch`, on the reasoning that a
        // search which cannot find a Wolfe point with an empty memory must hit
        // `mainlb`'s label 666. Scipy says otherwise — `dcsrch` returns WARNING on
        // the `xtol` test, `mainlb` ACCEPTS the tiny step it leaves behind, and the
        // relative-reduction test then fires on the next line. The Rust already
        // agreed with scipy; only the expectation was wrong. Reproducing
        // `abnormal` needs a genuine `iback >= 20` or a non-descent direction,
        // which the fixtures reach through their term set and a synthetic scalar
        // objective does not.
        let r = minimize(
            |x: &[f64], g: &mut [f64]| {
                g[0] = -1.0;
                x[0].abs() * 1e3 + 1.0
            },
            &[0.0],
            &Options::default(),
        );
        assert_eq!(r.exit, Exit::ConvergedFunction);
        assert_eq!(r.n_iter, 1);
        assert_eq!(r.n_corrections, 0, "the memory must still be empty");
    }

    #[test]
    fn an_abnormal_exit_is_reachable_and_carries_the_grepped_message() {
        // The `abnormal` label two fixtures (`origami_plus2`, `Nanopore_8H_bKL`)
        // terminate with. Driven here by `maxls = 1`: one line-search evaluation is
        // not enough to satisfy Wolfe on a badly scaled valley, and with an empty
        // memory there is nothing to discard, so `mainlb`'s label 666 exits
        // ABNORMAL. Without a reachable path to this variant the mapping onto
        // `Termination::Abnormal` would be untested.
        let opt = Options {
            maxls: 1,
            ..Options::default()
        };
        let r = minimize(
            |x: &[f64], g: &mut [f64]| {
                g[0] = -1.0;
                x[0].abs() * 1e6 + 1.0
            },
            &[0.0],
            &opt,
        );
        assert_eq!(r.exit, Exit::AbnormalLineSearch);
        assert_eq!(r.exit.warnflag(), 2);
        assert!(!r.exit.success());
        assert!(r.exit.message().to_uppercase().contains("ABNORMAL"));
        assert_eq!(r.n_corrections, 0, "abnormal requires an empty memory");
    }

    #[test]
    fn the_curvature_test_skips_rather_than_restarts() {
        // A linear function has y = 0 for every step, so every update fails the
        // curvature test and is skipped. `matupd` skips; it does not restart.
        let r = minimize(
            |x: &[f64], g: &mut [f64]| {
                g[0] = 1.0;
                g[1] = 1.0;
                x[0] + x[1]
            },
            &[0.0, 0.0],
            &Options {
                maxiter: 20,
                ..Options::default()
            },
        );
        assert!(r.n_skipped_updates > 0, "a linear f must skip every update");
        assert_eq!(r.n_corrections, 0);
    }

    #[test]
    fn agrees_with_a_finite_difference_of_its_own_objective() {
        // Guard against a sign error in the two-loop recursion that a symmetric
        // test objective would hide.
        let f = |x: &[f64], g: &mut [f64]| {
            let e = (x[0] - 3.0).powi(2) + 7.0 * (x[1] + 2.0).powi(4);
            g[0] = 2.0 * (x[0] - 3.0);
            g[1] = 28.0 * (x[1] + 2.0).powi(3);
            e
        };
        let r = minimize(f, &[0.0, 0.0], &Options::default());
        assert!((r.x[0] - 3.0).abs() < 1e-6, "{:?}", r.x);
        assert!((r.x[1] + 2.0).abs() < 1e-2, "quartic valley: {:?}", r.x);
    }

    #[test]
    fn memory_is_capped_at_maxcor() {
        let mut m = Memory::new(3);
        for i in 1..10 {
            #[allow(clippy::cast_precision_loss)]
            let v = i as f64;
            m.push(vec![v, 0.0], vec![v, 0.0]);
        }
        assert_eq!(m.len(), 3);
    }

    #[test]
    fn two_loop_with_an_empty_memory_is_steepest_descent() {
        let m = Memory::new(5);
        let g = vec![2.0, -3.0, 0.5];
        let mut d = vec![0.0; 3];
        m.two_loop(&g, &mut d);
        assert_eq!(d, vec![-2.0, 3.0, -0.5], "theta = 1, so d = -g exactly");
    }

    #[test]
    fn two_loop_reproduces_the_exact_hessian_on_one_pair() {
        // With a single correction pair the L-BFGS matrix is the BFGS update of
        // H0 = gamma*I, which can be formed densely and compared. Catches an
        // alpha/beta transposition that the convergence tests would not.
        let mut m = Memory::new(5);
        let s = vec![1.0, 2.0];
        let y = vec![3.0, 1.0];
        m.push(s.clone(), y.clone());

        let sy = dot(&y, &s);
        let gamma = sy / dot(&y, &y);
        let g = vec![0.7, -1.3];
        // H = (I - rho s y') H0 (I - rho y s') + rho s s'
        let rho = 1.0 / sy;
        let mut h = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                let mut acc = 0.0;
                for a in 0..2 {
                    for b in 0..2 {
                        let li = f64::from(u8::from(i == a)) - rho * s[i] * y[a];
                        let rj = f64::from(u8::from(b == j)) - rho * y[b] * s[j];
                        let h0 = if a == b { gamma } else { 0.0 };
                        acc += li * h0 * rj;
                    }
                }
                h[i][j] = acc + rho * s[i] * s[j];
            }
        }
        let expect: Vec<f64> = (0..2).map(|i| -(h[i][0] * g[0] + h[i][1] * g[1])).collect();
        let mut d = vec![0.0; 2];
        m.two_loop(&g, &mut d);
        for k in 0..2 {
            assert!(
                (d[k] - expect[k]).abs() < 1e-13,
                "d = {d:?}, expected {expect:?}"
            );
        }
    }

    #[test]
    fn a_reset_memory_gives_steepest_descent_again() {
        let mut m = Memory::new(5);
        m.push(vec![1.0, 2.0], vec![3.0, 1.0]);
        m.reset();
        let g = vec![1.0, -1.0];
        let mut d = vec![0.0; 2];
        m.two_loop(&g, &mut d);
        assert_eq!(d, vec![-1.0, 1.0], "theta must go back to 1");
    }
}
