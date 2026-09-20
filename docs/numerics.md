# Numerics

The minimisers and the machinery around them: the L-BFGS-B fidelity specification,
Levenberg-Marquardt, Powell, gradient checking, and the neighbour grid.

---

## `rnatwine-core/src/analysis/lm.rs`

### Levenberg-Marquardt

From `pub fn least_squares<const N: usize, F>(`.

Minimise `sum(f(x)^2)` over `N` parameters by Levenberg-Marquardt.

`f` returns the residual vector, which must have the same length at every `x`.

#### Errors

`Error::Inconsistent` when `f` returns a residual shorter than `N` (the
normal equations are then rank-deficient by construction), a residual whose
length changes between calls, or a non-finite residual at the starting point.
Propagates any error `f` itself returns.

### Module notes

Dense Levenberg-Marquardt solver: solves `(JᵀJ + lambda diag(JᵀJ)) dx = -Jᵀ r`,
accepting the step when the sum of squares falls and scaling `lambda` by 10 either way.
Jacobian is forward-difference with per-parameter step `eps * max(|x_k|, 1)`.

`ftol` bounds the relative reduction in cost; `xtol` bounds the relative step norm.
Both default to 1e-14.

### MaxIter,

From `MaxIter,`.

The iteration budget ran out. SciPy `status = 0` — **not** a converged
fit, and reported distinctly for the same reason
`crate::model::Termination` separates `iteration_cap` from `converged`.

### damped[p][p] += lambda * a[p][p].max(1e-30);

From `damped[p][p] += lambda * a[p][p].max(1e-30);`.

Marquardt scaling: damp by the diagonal, so the trust region is
elliptical in the parameters' own units. A plain `+ lambda*I`
would size the step for the largest parameter and stall on the smallest.

### solve_spd

From `fn solve_spd<const N: usize>(a: &[[f64; N]; N], b: &[f64; N]) -> Option<[f64; N]>`.

Solve `A x = b` for a symmetric positive-definite `A` by Cholesky.

Returns `None` on a non-positive pivot; caller must raise damping rather than treat
this as an error, since `JᵀJ` is only positive semi-definite.

### let xs = [0.0, 1.0, 2.0, 3.0, 4.0];

From `let xs = [0.0, 1.0, 2.0, 3.0, 4.0];`.

Fit y = a x + b to points on an exact line: the answer is (2, -1) and
the residual is zero, so this tests the normal equations rather than the
descent.

---

## `rnatwine-core/src/linalg.rs`

### One-sided Jacobi SVD for (m,3) matrices

From `pub fn svd_right(rows: &[Vec3]) -> ([Vec3; 3], [f64; 3])`.

Right singular vectors of an `(m, 3)` matrix, columns ordered by descending
singular value — i.e. the rows of numpy's `Vt`. Uses one-sided Jacobi rotation
to avoid squaring the condition number of `AᵀA`.

Returns `(vt_rows, sigma)`, both in descending order of `sigma`. Signs of the
singular vectors are arbitrary; callers must resolve the sign explicitly.

### Rotation axis recovery near theta = pi

From `pub fn rotation_axis(r: &Mat3) -> Option<Vec3>`.

Rotation axis of a `3x3` rotation matrix, as a unit vector.

Near `theta = 0` the axis is undefined and `None` is returned; near `theta = pi`
the skew part vanishes and the axis is recovered from the largest column of
`R + I = 2 * axis axis^T` instead. Sign is arbitrary; callers must resolve it.

---

## `rnatwine-core/src/model/kissing_loop.rs`

### Gradient check scaling

From `pub(crate) fn max_rel_fd_error<F>(`.

Central-difference gradient check, shared by the term tests.

Reports the worst error relative to the largest gradient component over the
probe, not per-coordinate: at an exact minimum a per-coordinate ratio is
meaningless since both values sit at the noise floor.

---

## `rnatwine-core/src/solve/cageramp.rs`

### Stiffness continuation for far-open loops

From `pub fn plan` and the `kl_cage_ramp` branch of `pipeline::fold_plain_observed`.

A motif cage on a loop built open by 1-2 nm starts at ~1e6 pN nm (66 edges at 3e4 pN/nm
and ~1 nm of deviation each) and its gradient dominates L-BFGS-B's first steps: the run
either fails its line search or exits on the function-reduction test after a few hundred
iterations with hard clashes left. The ramp measures every caged loop's cage against the
built geometry - the largest |built - rest| over its loop-cage, weld and branch edges -
and when any loop exceeds `CAGE_RAMP_TRIGGER_NM` (0.4 nm) it scales the stiffness of
*all* cage edges through `CAGE_RAMP_STAGES` (1e-3, 1e-2, 1e-1), relaxing from the
previous stage's pose under `CAGE_RAMP_STAGE_MAXITER` (3000) each, then restores the
assembled stiffness by copy - never by dividing back - and runs the final relax with the
plain fold's options from the last stage's pose. Cage rest lengths never change; a
retargeted duplex rest rides the same stages, which the next section covers. The final
record's `energy0` / `grad_norm0` are re-read at the built geometry under the full
stiffness, so `grad_ratio` measures the whole solve rather than the last stage.

The trigger sits in the gap the reference panel shows: a loop pre-closed on the KL motif
measures 0.286-0.292 nm, a coarse-built loop 0.55 nm, a pre-closed bKL 0.82 nm, an open
loop 1.7-11 nm; 0.4 nm is the geometric midpoint of the first gap. A design with no loop
above it skips the ramp and is bit-identical to `kl_cage_ramp = false` (tested). Under
every template but the motif `CageCoverage::cage_edges` is empty and there is nothing
to measure, so the legacy path is untouched.

A stage that hits its cap is a warm start, not a result: stage energies are under a
scaled cage and are not comparable to the final energy. Stages are reported beside the
four metrics (CLI `cage ramp` lines, `Summary::ramp` in the run file).

### The duplex rest continuation

From `pub const DUPLEX_REST_STAGE_FRACTIONS` and the same stage loop.

A duplex rest retargeted by `duplex_rest_source = "aform"` can start 4.4 nm from its new
rest at `K_STACK`, which is a gradient of order 3e5 pN: applied at once, the first
L-BFGS-B step fails its line search. The rest is therefore walked from its built length
to the ideal across its own stages, reaching the ideal only at the final relax.

The two schedules are different quantities and are deliberately not read off one number,
including their LENGTHS. The stiffness scale spans three decades (1e-3, 1e-2, 1e-1)
because what it tames is a cage gradient; the rest schedule is a fraction of a DISTANCE
and is linear in the stage index (0.25, 0.50, 0.75) because the travel has to be spread
evenly. The continuation runs whether or not a cage shares the loop — a design with no
caged loop walks these fractions alone — so the rest schedule declares its own stage count
rather than borrowing the ramp's, and the loop runs over the union of the two, reading
each with `get`: a schedule that has run out of stages simply stops moving, and neither
can index the other off the end. They are the same length today, which is exactly the
coincidence a shared index would hide. `set_rest_fraction` writes the ideal exactly at
fraction 1, never an interpolation of it, so the final relax runs on the assembled value
the way the restored stiffness does.

Only a rest that actually moves is staged: the trigger is the rung band `validate`
already documents (`RUNG_TOL_NM`, 0.020 nm), so no new threshold is introduced and a
healthy stack - already at the ideal to ~1e-4 nm - takes no continuation at all. Because
the continuation needs stages to ride, `duplex_rest_source = "aform"` with
`kl_cage_ramp = false` is refused at config load rather than silently taking the whole
step in one iteration. Retarget count and largest move are reported beside the four
metrics (CLI `duplex rests` line, `AbRow::duplex_rest_retargeted` in an A/B row).

## `rnatwine-core/src/solve/capsule.rs`

### Finite-difference regimes for seg_seg gradient check

From `let (pos, segs) = two_duplexes(11, 1.2);`.

This term's finite-difference residual is non-monotone in h, so a single
tolerance is wrong; each regime needs its own bound.

h = 1e-5 is large enough to move the closest-approach point across a
CLAMP boundary in `seg_seg`, so the central difference straddles two
branches of a piecewise-smooth function; consistent clamping is what
makes the three-step clamp order load-bearing.
h = 1e-7 and 1e-8 are floating-point cancellation: error that grows as h
shrinks there is a cancellation signature, not a gradient fault.
h = 1e-6 is the point where the true residual is nearest zero, so what
remains is last-bit noise whose size depends on summation order.

---

## `rnatwine-core/src/solve/contact.rs`

### Softcore inward extrapolation floor

From `pub const D_FLOOR_NM: f64 = 0.20;`.

Distance below which the softcore is linearly extrapolated inward, nm.

Below this the capped force scales as `1/d_floor^3`; 0.20 keeps the capped
force at the same order as the backbone spring stiffness, so a gradient
step landing on top of another nucleotide gives a large finite force rather
than an `inf` that aborts the line search.

---

## `rnatwine-core/src/solve/dombend.rs`

### Preconditioning the reduced solve

From `pub fn domain_scales`.

A rotation parameter is in radians and moves a nucleotide by its lever arm in
nanometres; a translation parameter is already in nanometres. Unscaled, the two
differ by the body's radius, and bodies differ from each other by their size,
so no single line-search step length suits both and the minimiser spends its
iterations looking for one.

Measured at the built geometry across the twelve-design panel, the reduced
gradient's four blocks — domain rotation, domain translation, stack bend, loose
nucleotide — span 1.3e2 to 8.8e3 on the ten designs with more than one domain,
and 1.6e11 to 2.5e12 on the two smallest. Dividing each rotation by its
domain's lever arm compresses that spread by 1.10x to 4.00x on the seven
designs where the rotation block is the extreme one, leaves it unchanged on
the three where a translation is, and on the two smallest — whose rotation
gradient is already ~1e-8 — makes it 4.5-5.0x wider.

The lever arm must be measured over a domain's **nucleotides**. Per-stack
centroid offsets are identically zero for a single-stack domain: those
rotations then hit the floor and are scaled by `1/floor`, which is the opposite
of the intent. A unit test asserts that a single-stack domain's lever arm comes
from its nucleotides and is a hundred times the floor.

The objective, the model and the returned iterate are unchanged — this is a
change of variables — but the iterate path is not, so the result moves. On the
panel the drive reaches the same or a lower energy in 45-70% of the iterations.

### The stage progress test

From `pub const DOM_BEND_STAGE_STALL`.

The drive's stages are bounded by an iteration cap only, and on most designs
four of the five make no pose change at all: the cap is reached at the rate the
solver happens to crawl at. The test compares each block's energy drop per
iteration against the rate the same stage opened at, and stops the stage when
the ratio falls below the constant.

It rides the minimiser as an `lbfgs::Observer` rather than restarting it every
block. That matters: restarting discards the correction-pair memory, and
measured on nine of the panel's designs a 200-iteration restart loop costs
3-4x the whole solve — 86 s to 340 s on one of them. Watching in flight costs
one `positions` call and one gradient pair per block, under 1.3% end to end,
and leaves every reported energy bit-identical to an unwatched run.

Two alternative statistics were measured on the same 2422 blocks. At the
threshold where each forgoes the same ~3% of a stage's own energy drop, the
reduced `|g|_inf` ratio cuts 60.2% of the drive's iterations and a per-block
RMSD floor — upstream's own `stall_nm` — cuts 42.0%, against the rate test's
65.5%. Smoothing the rate over 2, 3, 4 or 6 blocks only delays the exit at
every threshold, and referring the rate to the whole drive's opening rate
rather than the stage's own forgoes 39% of the work for the same cut. The
single-block, stage-relative rate is the best of the four.

---

## `rnatwine-core/src/solve/elastic.rs`

### Fixed-vertex removal in relax

From `pub fn relax(`.

Minimise the elastic energy under Dirichlet boundary conditions.

`pos_init` defaults to `model.pos0`; `fixed` names vertices held out of the
free variables, and `fixed_targets` (parallel to `fixed`) the positions to
hold them at.

#### Fixed vertices are REMOVED, not bounded

The free variables are `pos[free].ravel()` only, with fixed rows written
back afterward; the minimiser never sees bounds. This is better conditioned
than bounding would be, since a bounded variable at its bound still occupies
a row of the limited-memory matrix.

#### Errors

`Error::Inconsistent` when a fixed index is out of range, or when
`fixed_targets` is present and its length does not match `fixed`.

### The stall reading

From `pub const STALL_GRAD_RATIO` and `RelaxResult::stall_by_ratio`.

`Termination::classify` labels L-BFGS-B's function-reduction exit (`RELATIVE REDUCTION
OF F <= FACTR*EPSMCH`) `converged` whatever the gradient says, as SciPy does. That test
fires whenever one step gains less than ~2e-9 of |F|, which a stiff cage, a capped
contact term holding hard clashes, or a term whose gradient disagrees with its energy
(the curl term's frozen-axis finite difference omits the axis nucleotides) can produce far
from stationarity. `RelaxResult::stalled` is true when the exit is that one and
`grad_ratio()` exceeds `STALL_GRAD_RATIO` (6e-5); every other exit reads false, and the
three labels are unchanged. The values behind the threshold are on the constant. The
qualifier `converged (stalled: grad ratio 9.2e-5)` and `Termination::STALL_CAVEAT` are
printed wherever the label is: the CLI's four-metric block and run report, the run file
(`Summary::stalled`, `Summary::grad_ratio`; older files read `false` / `NaN`), the GUI's
metrics panel and history rows, and the A/B table and caveats. After a stiffness ramp the
ratio is against the built geometry under the full stiffness (see `cageramp.rs`).

### Cancelled solve return contract

From `pub enum RelaxOutcome`.

What `relax_observed` returns.

See `crate::solve::lbfgs::Outcome` for why a cancelled solve carries **no
coordinates**: the iterate reached is not a minimum, `check` would score it
as though it were, and `Termination` has no value that means "the user
stopped it". A caller that wants to show the partial geometry must ask for it
deliberately through the observer, which sees every iterate.

---

## `rnatwine-core/src/solve/gradcheck.rs`

### Gradient checking

Finite-difference gradient verification for elastic model terms.

`check_gradient` displaces the configuration by `scale` before probing, so
no term sits at its rest value; use it to check that a term's gradient is
correct anywhere.

`gradient_probe` probes at the geometry given, adding no displacement, and
reports the worst absolute error scaled by the gradient's own infinity norm.

On the full model, `CurlTerm` uses a deliberate frozen-axis finite-difference
gradient, so the full-model residual does not shrink to the floor at large
perturbations; `Tolerance` encodes the expected range and flags a residual
that is either too large or suspiciously smaller than expected, since the
latter would mean curl's gradient has been replaced by an analytic
axis-tracking one that follows a different descent path.

### Gradient-check tolerance (CurlTerm frozen-axis)

From `pub struct Tolerance`.

Expected scaled residuals on the full adopted model.

These come from `CurlTerm`'s frozen-axis approximation, not slack. A probe
that beats them by orders of magnitude at the perturbed geometries means
curl is missing or has been made analytic, either of which breaks parity —
so `Tolerance::check_full_model` flags a suspiciously *small* residual as
well as a large one.

### check_gradient displacement rationale

From `pub fn check_gradient(`.

Displace the configuration by `scale`, then probe.

The displacement is the point: at the built geometry `bend`, `twist`,
`propeller`, `curl`, `kl_register`, `kl_pose`, `kl_coax` and `capsule` are all
exactly 0.0 by construction (their rests are measured there), so a probe at
the built geometry cannot distinguish a correct term from a missing one; a
`scale` on the order of 0.05 nm moves well past that.

The displacement uses a local RNG, not numpy's, so results here are not
bit-comparable to any numpy-driven reference; compare against a reference by
probing at coordinates read from it instead, via `gradient_probe`.

### check_full_model

From `pub fn check_full_model(&self, label: &str, p: &Probe) -> std::result::Result<(), String>`.

Judge a full-model probe: within an order of magnitude of the expected
curl residual, in **either** direction.

Returns `Err` naming which side failed.

### if label != "built" && e < expect / 100.0

From `if label != "built" && e < expect / 100.0`.

The built geometry sits at 1.4e-10, already near the floor of what a
central difference can resolve, so a smaller value there carries no
information; at the perturbed geometries it does.

### gradient_probe

From `pub fn gradient_probe(`.

Central-difference the model **at** `pos`, adding no displacement, over
`n_probe` coordinates chosen by the deterministic sampler below.

`eps = 1e-6` is a deliberate compromise: central-difference truncation error
falls as `eps^2` while cancellation error grows as `1/eps`, and at these
stiffnesses (`k` up to 3e5) 1e-6 sits near the crossover. Changing it changes
the reported residuals.

### sample_indices

From `fn sample_indices(n: usize, want: usize) -> Vec<usize>`.

Probe coordinates, deterministically and without replacement.

Uses a prime stride over the index space rather than a random permutation, so
the probe set is reproducible without depending on a particular PRNG. The
stride is coprime with `n`, so the walk visits every index before repeating.

### Lcg

From `struct Lcg`.

A small linear-congruential generator with a Box-Muller transform.

Not a high-quality PRNG; used only to displace coordinates reproducibly
without an external dependency.

### let (mut m, _) = chain_model();

From `let (mut m, _) = chain_model();`.

At pos0 the bend term is exactly zero by construction (its rests are
measured there), so a probe AT pos0 cannot see it; displacing makes it
active.

### let knee = Positions::from_rows(&[[0.0; 3], [1.1, 0.0, 0.0]]

From `let knee = Positions::from_rows(&[[0.0; 3], [1.1, 0.0, 0.0]]);`.

The knee itself. A central difference here straddles both branches, and
the energy is C1 but NOT C2 there — the second derivative drops from
`k` to 0 — so the finite difference carries an irreducible
`O(k * eps / 2)` truncation error, so the tolerance here is looser.

---

## `rnatwine-core/src/solve/graph.rs`

### Connected components

From `pub fn connected_components(n: usize, edges: &[(usize, usize)]) -> (usize, Vec<usize>)`.

`(n_components, labels)` for an undirected graph on `n` vertices, matching
`scipy.sparse.csgraph.connected_components(A, directed=False)`.

Labels are ordered by each component's minimum vertex index, not by
discovery order. Self-loops are ignored; duplicate edges are harmless.

#### Panics

If an edge names a vertex `>= n`.

---

## `rnatwine-core/src/solve/klformed.rs`

### Row-sum step size for loop relaxation

From `pub fn relax_units(`.

Relax the given loops' units against their INTRA-UNIT edges only; stems fixed.

Only edges with both endpoints in the unit move, whose rests are already the
control's formed-loop values, so the result is a statement about loop shape
alone and cannot smuggle in a global rearrangement.

#### Step size comes from the stiffest NODE, not the stiffest edge

Explicit gradient descent on a spring network is stable only for
`step < 2 / L`, where `L` is the largest eigenvalue of the stiffness matrix,
bounded by the largest ROW SUM (sum of `k` over edges meeting one node), not
the single largest `k`. A node joined by many welds is far stiffer than any
one of them.

**A softer `k_max` can make an edge-based step rule take a LARGER step and
diverge; row sums bound the step correctly for any term combination.**

---

## `rnatwine-core/src/solve/lbfgs.rs`

### L-BFGS-B mainlb fidelity spec

L-BFGS-B unbounded minimizer, following Nocedal and Zhu's `mainlb` control flow
(as SciPy's `L-BFGS-B` calls it).

#### Fidelity

This ports the control flow of `mainlb`, not a generic L-BFGS:

- the More-Thuente line search `dcsrch`/`dcstep`, at `mainlb`'s own
  `ftol = 1e-3`, `gtol = 0.9`, `xtol = 0.1`, `xtrapl = 1.1`, `xtrapu = 4.0`;
- `lnsrlb`'s first-iteration step `stp = min(1/||d||, stpmax)` and `stp = 1`
  thereafter;
- the two convergence tests in `mainlb`'s order — projected-gradient
  infinity norm against `pgtol` first, then the relative reduction of `f`
  against `factr * epsmch`;
- `matupd`'s curvature test `y's > epsmch * (-gdold * stp)`, which SKIPS the
  update rather than taking it, and `theta = y'y / y's` as the scaling;
- the failure path that produces the `abnormal` label: line-search failure
  with an EMPTY correction memory terminates `ABNORMAL_TERMINATION_IN_LNSRCH`,
  while failure with a non-empty memory discards the memory and restarts.

#### What is NOT bit-faithful

The search direction. `mainlb` computes it as `cauchy` (generalised Cauchy
point) followed by `subsm` (subspace minimisation) using the compact
representation `B = theta*I - W M W'`. With no bounds, every breakpoint in
`cauchy` is at infinity, the free set is everything, and `subsm` reduces to
`d = -H g` for the same limited-memory matrix. `two_loop` computes that
same vector by the standard recursion; the two are algebraically identical
but not bit-identical, so iterates diverge over many steps even though the
converged energy agrees.

Bounds are **not implemented**: this is the "B" driver's control flow
applied to an unbounded problem. The API has no bounds argument so a caller
cannot silently get wrong answers by passing some.

### Options.ftol / factr conversion

From `pub struct Options`.

L-BFGS-B options.

`ftol` is SciPy's, not the Fortran's: SciPy passes `factr = ftol / eps` to
`setulb`, and the Fortran test `fold - f <= factr * epsmch * max(...)`
reduces to `<= ftol * max(...)`. The conversion happens internally.

### More-Thuente line search (dcsrch)

From `struct Dcsrch`.

More-Thuente line search — a port of `dcsrch.f` from Lbfgsb.3.0.

Finds a step satisfying the strong Wolfe conditions
`f(stp) <= f(0) + ftol*stp*f'(0)` and `|f'(stp)| <= gtol*|f'(0)|`, by
maintaining an interval of uncertainty and a two-stage modified-function
trick: while `stage == 1` the search works on `f(stp) - ftol*stp*f'(0)`, which
has a zero derivative at a point satisfying the sufficient-decrease condition
with equality, so the bracket cannot collapse onto a point that satisfies
decrease but not curvature.

Ported faithfully because the exact iterate sequence depends on it.

### dcstep cubic/quadratic step cases

From `fn dcstep(`.

A port of `dcstep.f`: one safeguarded cubic/quadratic step of the
More-Thuente search.

Computes a trial step in the interval bracketed by `stx` and `sty`, or
extrapolates beyond `stp` when the interval is not yet bracketed. Four cases,
which the Fortran's comments name: higher function value, lower function value
with derivatives of opposite sign, lower value with same sign and decreasing
magnitude, and lower value with same sign and non-decreasing magnitude.

### dcstep case 1

From `let theta = 3.0 * (*fx - fp) / (*stp - *stx) + *dx + dp;`.

Case 1: a higher function value. The minimum is bracketed. If the cubic
step is closer to stx than the quadratic step, the cubic step is taken,
otherwise the average of the cubic and quadratic steps.

### dcstep case 2

From `let theta = 3.0 * (*fx - fp) / (*stp - *stx) + *dx + dp;`.

Case 2: a lower function value and derivatives of opposite sign. The
minimum is bracketed. If the cubic step is farther from stp than the
secant step, the cubic step is taken, otherwise the secant step.

### dcstep case 3

From `let theta = 3.0 * (*fx - fp) / (*stp - *stx) + *dx + dp;`.

Case 3: a lower function value, derivatives of the same sign, and the
magnitude of the derivative decreases. The cubic step is computed only
if the cubic tends to infinity in the direction of the step or if the
minimum of the cubic is beyond stp; otherwise the cubic step is defined
to be the secant step.

### dcstep case 3 fallback

From `let c = if (stpc - *stp).abs() > (stpq - *stp).abs()`.

A minimizer has not been bracketed. If the cubic step is farther
from stp than the secant step, the cubic step is taken, otherwise
the secant step.

### dcstep case 4

From `if *brackt`.

Case 4: a lower function value, derivatives of the same sign, and the
magnitude of the derivative does not decrease. If the minimum is not
bracketed, the step is either stpmin or stpmax, otherwise the cubic step
is taken.

### LineSearch

From `pub enum LineSearch`.

Which line search the driver uses.

`LineSearch::Backtracking` enforces no curvature condition, so the
correction pairs it feeds the memory are of much lower quality and the
resulting limited-memory Hessian is worse; it exists to measure that
difference and must not be used for production solves.

### Backtracking,

From `Backtracking,`.

Armijo backtracking at `rho = 0.5`, `c1 = 1e-4`: accept the first step
that gives sufficient decrease, halving until it does. Enforces no
curvature condition.

### Exit

From `pub enum Exit`.

Why the minimiser stopped, as SciPy's `warnflag` plus the message text.

The message text is part of the contract: callers classify a solve by
grepping it for `"ABNORMAL"` and for `"ITERATION"` + `"LIMIT"`. These
strings are SciPy's `status_messages[task[0]] + ": " + task_messages[task[1]]`.

### Control

From `pub enum Control`.

What an observer tells the driver to do after an iterate.

The observer is read-only with respect to the iteration: it sees `x`, `f`
and `|g|` and cannot change the sequence of iterates. A `NoObserver` solve
therefore produces bit-identical output to a solve without an observer.

### on_iterate

From `fn on_iterate(&mut self, p: &Progress<'_>) -> Control;`.

Called once per accepted iterate, AFTER the convergence tests.

Returning `Control::Stop` ends the solve as `Outcome::Cancelled`;
it cannot turn a converged run into a cancelled one, because a run that
satisfied a convergence test on this iterate has already broken out.

### Outcome

From `pub enum Outcome`.

What `minimize_observed` returns.

Cancellation is a separate outcome, not an `Exit` variant: `Exit`
describes only runs that finished, and a cancelled run has no partial
result to report.

### minimize

From `pub fn minimize<F>(f: F, x0: &[f64], opt: &Options) -> Result_`.

Minimise `f` from `x0`.

`f(x, grad) -> value` writes the gradient into `grad` and returns the
objective — the `jac=True` convention. `FnMut` because a stateful term
(e.g. a Verlet list) may mutate as it evaluates.

Unbounded; see the module docs.

#### Panics

Never on a finite problem. A non-finite objective at `x0` returns
immediately with `Exit::AbnormalLineSearch` rather than looping.

### minimize_observed

From `pub fn minimize_observed<F, O>(mut f: F, x0: &[f64], opt: &Options, obs: &mut O) -> Outcome`.

`minimize` with an `Observer` that can report progress and cancel.

See `Outcome` for why cancellation is not a termination label.

#### Panics

As `minimize`.

### let mut ls_failed = gd >= 0.0;

From `let mut ls_failed = gd >= 0.0;`.

`lnsrlb`'s info = -4: the direction is not a descent direction. With a
positive-definite limited-memory matrix this cannot happen; with a
skipped update it can, and it is treated as a line-search failure
rather than continuing uphill.

### if n_iter >= opt.maxiter

From `if n_iter >= opt.maxiter`.

These caps are checked AFTER the convergence tests, so a run that
converges on its last allowed iteration reports convergence rather
than a cap.

### if obs.on_iterate(&Progress

From `if obs.on_iterate(&Progress`.

── the observer ────────────────────────────────────────────────────
Placed AFTER every break test, so an iterate that satisfied a
convergence test or a cap has already left the loop and cannot be
relabelled `Cancelled`. `sbgnrm` is reused from the gtol test above
rather than recomputed.

### let mut s = vec![0.0; n];

From `let mut s = vec![0.0; n];`.

── update the memory ───────────────────────────────────────────────
`matupd`'s curvature test. SKIPS the pair and keeps going, rather
than restarting: `dr = y's`, `ddum = -gdold*stp`, skip when
`dr <= epsmch*ddum`.

### two_loop

From `fn two_loop(&self, g: &[f64], d: &mut [f64])`.

`d = -H g` by the standard two-loop recursion, with `H0 = (1/theta) I`.

Algebraically identical to what `cauchy` + `subsm` produce on an unbounded
problem; see the module docs for what that does and does not buy.

### let opt = Options

From `let opt = Options`.

A linear f has no minimum: the curvature condition can never hold, every
curvature test skips its update, and the search extrapolates to stpmax
forever. The expectation here is a cap and not an abnormal exit — the line
search does not fail, it succeeds at a useless step.

### let r = minimize(

From `let r = minimize(`.

A gradient that lies about the function: `g` says "go left", `f` rises
whichever way you step. This takes one iteration, spends evaluations in
the line search bisecting toward zero, and converges on relative
reduction of f rather than exiting abnormally: `dcsrch` returns WARNING
on the `xtol` test, `mainlb` accepts the tiny step, and the relative-
reduction test fires on the next line.

### let opt = Options (2)

From `let opt = Options`.

Driven by `maxls = 1`: one line-search evaluation is not enough to
satisfy Wolfe on a badly scaled valley, and with an empty memory there
is nothing to discard, so `mainlb`'s label 666 exits ABNORMAL.

---

## `rnatwine-core/src/solve/neighbor.rs`

### Neighbour grid pair search

Fixed-radius pair search — a grid-based replacement for a k-d tree.

A uniform grid of cell size `r` is used instead of a k-d tree: for a
fixed-radius query the extent is known in advance, so a grid reduces the
query to 27 cell visits with no tree descent. The structure is rebuilt on
every call, which is a counting sort — `O(N)` with no allocation per node.

#### Pair-set equality, order divergence

`pairs_within` returns pairs `(i, j)` with `i < j` and `d <= r` (the
bound is closed: a pair exactly at `r` is included), sorted by `(i, j)`.
This is set-equal to `scipy.spatial.cKDTree.query_pairs(r)` but not
order-equal — scipy returns its tree's traversal order, which is not
sorted. Where pair order affects a floating-point sum over pairs, the two
implementations can differ in the last bits.

### Pair-set equality vs scipy cKDTree order

From `pub fn pairs_within(pos: &Positions, r: f64) -> Vec<(usize, usize)>`.

All index pairs `(i, j)`, `i < j`, whose points are within `r`.

Set-equal to `scipy.spatial.cKDTree(pos).query_pairs(r, output_type="ndarray")`
— the bound is **inclusive** (`d <= r`), as scipy's is — but sorted by
`(i, j)`, where scipy returns its tree's traversal order. See the module docs:
the difference is order only, and its reach on the adopted path is measured at
nil.

Returns an empty vector for `r <= 0` or fewer than two points.

### Verlet neighbour list rebuild condition

From `pub struct VerletList`.

A maintained neighbour list with Verlet-style deferred rebuilding.

Pairs are listed out to `gap + skin` and the list is reused until some
point moves more than `skin / 2` since the last rebuild — at which point
no pair can have crossed `gap` without already being on the list, which is
what makes the reuse exact rather than approximate.

The cached state is a pure optimisation: the energy is the same whatever
the cache contains (`VerletList::verify_against_fresh` checks this).

### Grid

From `pub struct Grid`.

A uniform spatial hash with cell size `r`, so a fixed-radius query touches at
most the 27 cells around a point.

Cells are keyed by integer coordinate in a `HashMap` rather than a dense
array, so a sparse or unevenly distributed point set has no worst case.

### build

From `pub fn build(pos: &Positions, r: f64) -> Self`.

Bin every point into cells of side `r`.

#### Panics

Never. A non-finite coordinate lands in whatever cell `as i64`
saturates to and is then rejected by the distance test, so it cannot
silently produce a false pair.

### for_each_candidate

From `pub fn for_each_candidate<F: FnMut(usize)>(&self, p: [f64; 3], mut f: F)`.

Call `f` with every point index in the 27 cells around `p`.

Candidates only — the caller applies the distance test. A cell of side `r`
guarantees every point within `r` of `p` lies in one of these 27.

### pairs

From `pub fn pairs(`.

The current candidate pair list, rebuilt if the skin was breached.

The `exclude` set is applied at rebuild time, so an excluded pair
never enters the list.

### needs_rebuild

From `fn needs_rebuild(&self, pos: &Positions) -> bool`.

True if there is no cache, the vertex count changed, or a per-vertex
displacement since the last rebuild exceeds `skin / 2`.

The displacement is the per-vertex norm's maximum, not the
per-coordinate maximum; a per-coordinate test would under-report by up
to sqrt(3) and could reuse a stale list.

### verify_against_fresh

From `pub fn verify_against_fresh(`.

Does the cached list give the same pairs a fresh one would?

Compares the pairs within `gap` — the list itself legitimately
differs, since it was built at an earlier geometry and holds the skin
margin.

---

## `rnatwine-core/src/solve/propeller.rs`

### Propeller batched gradient semantics

From `pub fn accumulate(&self, pos: &Positions, g: &mut [f64]) -> f64`.

Energy, writing the gradient into a zeroed `3N` buffer.

Central differences, batched per (slot, coordinate) across all records.

Batching across records is observable where a nucleotide appears in two
records' same slot: the batched form differences their sum, accumulating
twice. This matches the unbatched-per-record semantics and must not be
changed.

---

## `rnatwine-core/src/solve/termcheck.rs`

### Gradient checking

Finite-difference gradient checking for individual physics terms.

A per-term check probes only the coordinates that term touches, which is
what makes the residual attributable.

#### Step size

`h = 1e-6`. A per-term check is well conditioned at this step; if one of
these ever reports a large error, sweep `h` before concluding the gradient
is wrong.

### Gradient checking (2)

From `pub fn central_difference_max_rel<F>(`.

Worst relative error between an analytic gradient and a central difference.

`energy_gradient` must return `(energy, gradient)` with the gradient flat in
`(N, 3)` row-major order — the same layout as `Positions`.

`touched` restricts the probe to the nucleotides the term acts on. Pass `None`
to probe every nucleotide: an untouched coordinate has both analytic and
finite-difference gradient equal to zero, which reports a perfect ratio and
dilutes the maximum, hiding a real error elsewhere.

The relative error uses denominator `max(|fd|, |analytic|, 1e-9)`.

### Gradient checking (3)

From `pub fn central_difference_max_abs<F>(`.

Worst **absolute** error between an analytic gradient and a central difference.

The relative form in `central_difference_max_rel` is misleading where a term
is deliberately approximate: a component whose analytic value is 0 and whose
finite difference is 1e-3 scores a relative error of 1.0 regardless of whether
1e-3 matters. `CurlTerm` and `PropellerTerm` are both in that position, so
their parity is asserted on the absolute residual scaled by the gradient's
infinity norm.

Returns `(max_abs, max_scaled)` where `max_scaled` divides by
`max(grad_inf, 1.0)`.

---

## `rnatwine-pdb/src/la.rs`

### rotvec_to_matrix

From `pub fn rotvec_to_matrix(v: Vec3) -> Mat3`.

Rotation matrix of a rotation vector (axis * angle, radians).

Rodrigues' formula; below `|v| = 1e-8` uses the second-order series, which
avoids dividing by the norm twice and is exact to double precision there.

---

## `rnatwine-pdb/src/powell.rs`

### Powell minimisation fidelity

Unbounded Powell minimisation, matching SciPy's `minimize(method="Powell")`.

The objective in practice is non-convex, so the result depends on the exact
descent path; this reproduces SciPy's driver, line search, Brent scalar
minimiser and bracket routine in the same order with the same constants
and tie-breaks so results match.

Bounds are not implemented: callers pass none, so the bounded code paths
are absent rather than dead.

### minimize_powell

From `pub fn minimize_powell<F>(`.

SciPy's `_minimize_powell`, unbounded.

`maxiter` and `maxfev` both default to `N * 1000` when `None`, as SciPy does
when neither is set. `refit_kl_bodies` passes `maxiter=4000` only, which in
SciPy leaves `maxfun = inf` — reproduced by `f64::INFINITY` rather than by
a large integer, since the difference is observable when a body's objective
is flat.

### let mut blown = false;

From `let mut blown = false;`.

Call counter: past `maxfun`, sets `blown` and returns NaN instead of
evaluating, so the driver can stop mid-line-search at the same points
SciPy's call-limit exception would.

### linesearch_powell

From `fn linesearch_powell<F>(`.

SciPy's `_linesearch_powell`, unbounded branch.

Returns `(fval, x, xi)` where `xi` is the *scaled* direction actually taken —
which the driver reads to decide whether to replace a direction vector.

### brent_min

From `fn brent_min<G>(g: &mut G, tol: f64, nfev: &mut usize, blown: &mut bool) -> (f64, f64)`.

SciPy's `Brent.optimize` with `_recover_from_bracket_error`, on a scalar
function of `alpha` starting from the default `bracket(f, xa=0, xb=1)`.

Returns `(x, f(x))`.

### let (xa, xb, xc, fa, fb, fc, valid) = br;

From `let (xa, xb, xc, fa, fb, fc, valid) = br;`.

On an invalid bracket, returns the best of the three probe points with
nit = 0 instead of running Brent on it. Reachable when the objective is
already at a flat optimum.

### bracket

From `fn bracket<G>(g: &mut G, nfev: &mut usize, blown: &mut bool) -> (f64, f64, f64, f64, f64, f64, bool)`.

SciPy's `bracket(func, xa=0.0, xb=1.0)`.

Returns `(xa, xb, xc, fa, fb, fc, valid)`. `valid` is SciPy's three-condition
post-check; when false the caller takes the `_recover_from_bracket_error`
path rather than running Brent on a non-bracket.
