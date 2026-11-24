# Numerics

This file covers the minimizers and the machinery around them: L-BFGS-B, the stiffness and
rest continuations, the reduced pre-solve's scaling and stage test, gradient checking, the
neighbor grid, Levenberg-Marquardt and Powell.

---

## `rnatwine-core/src/solve/lbfgs.rs`

### L-BFGS-B control flow

The minimizer is unbounded and follows Nocedal and Zhu's `mainlb` control flow, as SciPy's
`L-BFGS-B` drives it. The iterate sequence depends on these details, so they are reproduced
exactly:

- the More-Thuente line search `dcsrch`/`dcstep` (from Lbfgsb.3.0) at `mainlb`'s own
  `ftol = 1e-3`, `gtol = 0.9`, `xtol = 0.1`, `xtrapl = 1.1`, `xtrapu = 4.0`
- `lnsrlb`'s first-iteration step `stp = min(1/||d||, stpmax)`, and `stp = 1` thereafter
- the two convergence tests in `mainlb`'s order: the projected-gradient infinity norm
  against `pgtol`, then the relative reduction of `f` against `factr * epsmch`
- `matupd`'s curvature test: the pair is **skipped** (rather than restarting) when
  `y's <= epsmch * (-gdold * stp)`, with scaling `theta = y'y / y's`
- the failure path behind the `abnormal` label: a line-search failure with an empty
  correction memory terminates `ABNORMAL_TERMINATION_IN_LNSRCH`, and with a non-empty memory
  the memory is discarded and the search restarts. A non-descent direction (`g'd >= 0`,
  possible after a skipped update) counts as a line-search failure.

**The search direction is algebraically, rather than bitwise, faithful.** `mainlb` computes
it with `cauchy` then `subsm` over the compact representation `B = theta*I - W M W'`. With no
bounds every breakpoint is at infinity, and `subsm` reduces to `d = -H g`. `two_loop`
computes the same vector by the standard recursion with `H0 = (1/theta) I`. The two are
algebraically identical but not bit-identical, so iterates drift over many steps while the
converged energy agrees.

**Bounds are unimplemented**, and the API has no bounds argument, so a caller cannot pass
some and get silently wrong answers.

`Options::ftol` is SciPy's. SciPy passes `factr = ftol / eps`, and the Fortran test
`fold - f <= factr * epsmch * max(...)` reduces to `<= ftol * max(...)`. The conversion is
internal.

### The More-Thuente search

`Dcsrch` finds a step satisfying the strong Wolfe conditions
`f(stp) <= f(0) + ftol*stp*f'(0)` and `|f'(stp)| <= gtol*|f'(0)|`, keeping an interval of
uncertainty. While `stage == 1` it works on the modified function
`f(stp) - ftol*stp*f'(0)`, whose derivative is zero where sufficient decrease holds with
equality. The bracket therefore stays open around any point that satisfies decrease but
fails curvature.

`dcstep` takes one safeguarded cubic/quadratic step. Its four cases:

1. Higher function value: bracketed. Take the cubic step if it is closer to `stx` than the
   quadratic step, else their average.
2. Lower value, derivatives of opposite sign: bracketed. Take the cubic step if it is
   farther from `stp` than the secant step, else the secant step.
3. Lower value, same sign, derivative magnitude decreasing: the cubic step only if the
   cubic tends to infinity in the step direction or its minimum lies beyond `stp`, and
   otherwise the secant step. Unbracketed, the farther of cubic and secant.
4. Lower value, same sign, magnitude not decreasing: unbracketed, `stpmin` or `stpmax`.
   Bracketed, the cubic step.

`LineSearch::Backtracking` (Armijo, `rho = 0.5`, `c1 = 1e-4`) enforces no curvature
condition, so it feeds the memory poorer correction pairs. It exists to measure that
difference and is reserved for tests rather than production solves.

### Exits, caps and the observer

- `Exit` is SciPy's `warnflag` plus message text, and the text is part of the contract.
  Callers classify a solve by grepping it for `"ABNORMAL"` and for `"ITERATION"` +
  `"LIMIT"`.
- Iteration and evaluation caps are checked after the convergence tests, so a run that
  converges on its last allowed iteration reports convergence.
- An `Observer` is called once per accepted iterate, after every break test, and sees
  `x`, `f` and `|g|` read-only. It leaves the iterate sequence unchanged (a `NoObserver` solve
  is bit-identical to an unobserved one). Returning `Control::Stop` keeps the label of an
  iterate that already converged.
- Cancellation is `Outcome::Cancelled`, a separate outcome from every `Exit` variant, and
  carries no coordinates. The iterate reached is not a minimum, `check` would score it as
  one, and `Termination` has no value meaning "the user stopped it". A caller wanting
  partial geometry takes it through the observer.
- `minimize` takes `f(x, grad) -> value` (the `jac=True` convention), and is `FnMut` because
  a stateful term such as a Verlet list mutates as it evaluates. A non-finite objective at
  `x0` returns `Exit::AbnormalLineSearch` at once.

The tests pin three edge behaviors. A linear `f` has no minimum, every curvature test skips,
and the run ends at the cap rather than abnormally. A gradient that contradicts its function
converges on relative reduction after a tiny accepted step (`dcsrch` warns on `xtol`).
`maxls = 1` on a badly scaled valley with an empty memory exits abnormal.

---

## `rnatwine-core/src/solve/elastic.rs`

### Fixed vertices are removed rather than bounded

`relax` takes `fixed` vertices and optional `fixed_targets`. The free variables are
`pos[free].ravel()` only, and fixed rows are written back afterwards, so the minimizer
sees only free variables. This conditions better than bounding, since a bounded variable at
its bound still occupies a row of the limited-memory matrix. An out-of-range fixed index or
a length mismatch is `Error::Inconsistent`.

### The gradient stop and the labels

Every solve stops wherever the gradient's inf-norm is at or below `Options::grad_stop`
(`GRAD_STOP_PN`, 1e-3 pN), tested at the start and after every iteration. The stop is a
property of the point, so it adds no dependence on the start or the path. SciPy's own
gradient test (`gtol`, 1e-10) sits below it and no longer decides an exit; the
function-reduction test, the iteration cap and the evaluation cap still do.

`Termination::classify` reads the final gradient first: `converged` means exactly that the
energy is finite and |g|_inf is at or below the stop at exit, whatever the exit route (a cap,
a function-reduction exit or a line-search failure that ends there is converged). Above the
stop the label names the exit: `iteration_cap`, `settled` (the shape stop below fired),
`stalled` (the function-reduction test fired and every fresh start was spent) or `abnormal` (a
line-search failure, or a non-finite energy). Every report gives |g|_inf beside a label that is not `converged`: the CLI's
`termination` line (`iteration_cap at |g|inf 6.4e-02 pN (stop 1e-3)`) and its `gradient`
line, and the run file's `Summary::grad_inf_pn` (`NaN` in an older file).

A function-reduction exit, or a line-search failure with an empty correction memory, can come
far from stationarity: on the three-copy fixture ring the relax ended abnormal at 865.57
pN*nm, about 24 above the 841.68 the same model reaches. Above the stop such an exit starts
the iteration afresh from where it stopped: the correction memory is discarded and the next
step is sized as a first iteration's (`stp = min(1/||d||, stpmax)`), at most
`Options::fresh_restarts` (`FRESH_RESTARTS`, 8) times. A fresh start counts in
`Result_::n_restarts`. `fresh_restarts = 0` with `grad_stop = 0` is SciPy's path exactly
(`a_line_search_that_cannot_improve_stalls_where_scipy_stalls`).

`RelaxResult::stalled` is the `stalled` label. A `converged` label carries no qualifier; a run
file written before the stop may carry `converged` with `Summary::stalled`, and reads as
`converged (stalled: grad ratio 9.2e-5)` with `Termination::STALL_CAVEAT`. The gradient ratio
(`grad_ratio()`, final over the built geometry's |g|_inf under full stiffness) is still
reported, and above `STALL_GRAD_RATIO` (6e-5) it triggers the stall remedies (the curl polish,
the stall kicks; [physics.md](physics.md)); it decides no label.

### The shape stop

Most solves adopt their shape within seconds and then only wiggle; a long chain can keep
changing shape for millions of iterations. The iteration cap (`lbfgs::MAXITER`, 4M, and
`plain_maxiter`) is therefore a ceiling reached only by a run whose shape is still changing,
and the shape stop (`lbfgs::ShapeStop`) ends the others. From iteration `SETTLE_FROM_ITER`
(100k) of a solve on, every `SETTLE_WINDOW` (20000) iterations the solve's positions are
superposed (`linalg::rigid_fit`) on its positions one window earlier; when they moved less than
`SETTLE_RMSD_NM` (0.025 nm) rms, the solve stops and is labelled `settled`: "shape moved <
0.025 nm over the last 20000 iterations; NOT a minimum". The test runs after the gradient stop, the
function test and the caps, so it relabels none of them, and a solve that ends below the
gradient stop is `converged` whatever stopped it. The stall test and the fresh starts are
unchanged. The positions tested are every site: a solve with held sites reads them where they
are held, a symmetric solve reads the whole assembly (a copy turning about another axis is a
change of shape), and the domain-bend drive reads the positions its reduced parameters build.
One pair (window, threshold) holds for every design; there is no per-design value. The CLI's
progress line gives the last test's change (`shape moved 0.123 nm / 20000`).

The pair was calibrated on runs that hit the old 400k cap, at 0.01, 0.025 and 0.05 nm, and
0.025 nm was chosen. A long chain's shape keeps creeping by 0.01-0.05 nm per 20000 iterations
for a million iterations or more, so a looser threshold stops it earlier and leaves more of
that creep undone. Against the run without the stop: at 0.05 nm LZB13_chain23 ended 4.8 nm rms
from the shape it converges to and RZB13-24_chain12 2.6 nm; at 0.025 nm 0.75 nm and 1.34 nm; at
0.01 nm 0.29 nm and 1.68 nm. For RZB13-24_chain12 all three are within what a roundoff-level
change alone moves that chain (3.0 nm between the code before and after the superposition
merge, both capped at 400k). The CPU time, as a share of the run without the stop, was 27%, 38%
and 56% for LZB13_chain23 and 28%, 41% and 65% for RZB13-24_chain12. A ring scan's closure is
the same under every threshold and without the stop (3H-4DT size 5: 72.42-72.43 pN nm).

The relax (`elastic::relax_observed`, every solve of the pipeline) runs the preconditioned
schedule below, and the shape stop is not tested there; it stays for the solves without a
preconditioner (the domain-bend drive).

### The exact-Hessian preconditioner and the Newton stop

R2 measured why the long chains are slow: the Hessian's condition number is about 1e11, its
soft modes (4e-5 to 1e-3 pN/nm on LZB13_chain23) are near-rigid motions of whole copies, and
L-BFGS with a multiple of the identity as its initial matrix creeps along them. The solver now
starts its two-loop recursion from `P^-1`, `P` the Hessian made positive definite
(`solve::precond`):

- **Pattern** (`solve::hessian`): every term names the groups of sites its energy reads
  together (`Term::couplings`); with the stretch edges, bend triples and inline contact pairs
  (within the gap and 0.5 nm), they give the 3x3 blocks that can be non-zero. A contact term
  gives its pairs within the cutoff and its list's skin. On LZB13_chain23 (2898 sites) that is
  298,944 blocks; against brute-force columns at 300 random coordinates no entry outside the
  pattern is non-zero, and the entries inside agree to 2e-4 on a scale of 2e6.
- **Hessian**: central differences of the gradient (`FD_STEP_NM`, 1e-5 nm) along the sites of
  one colour of a distance-2 colouring at a time, one Cartesian component at a time:
  `2 * 3 * colours` evaluations (184 colours, 1104 evaluations, 0.3 s on LZB13).
- **Factorisation** (`solve::sparse_ldlt`, the `faer` crate's supernodal LDL^T with AMD
  ordering): `H + 1e-4 I`, factored without pivoting, each pivot then replaced by
  `max(|d|, 1e-4)`, so `P = L |D| L'` (`Ldlt::modified`). Where `H` is positive definite `P`
  is `H`; a negative pivot (a floppy loop not at a minimum) is taken by its size, so every
  step descends. 2.1M entries in the factor on LZB13; under 0.1 s.
- **Schedule** (`lbfgs::Precondition::ADOPTED`): plain L-BFGS until iteration
  `PRECOND_FROM_ITER` (20,000) and the gradient at or below `PRECOND_GRAD_ON_PN` (1 pN): a
  strained start is far from the quadratic model, and a step from it descends but goes
  nowhere. Then `P` is built, the correction memory cleared, and rebuilt every
  `PRECOND_REFRESH` (200) iterations.

Stops: the gradient stop as before; the **Newton stop** (`Exit::ConvergedNewton`, label
`converged_newton`): the Newton decrement `g' P^-1 g / 2` at or below `NEWTON_STOP_PN_NM`
(0.1 kT, 0.428 pN nm), with the energy fallen by no more than that since a build at least one
refresh back and the gradient at or below 1 pN; the 4M ceiling (`iteration_cap`, not
converged). The confirmation matters: the decrement is a local reading, and on its own it fired
at |g| 14 pN from LZB13's drawn start, 136 pN nm above the minimum. Where the energy falls no
more than the stop over ten refreshes with the gradient above 1 pN, the preconditioner is put
aside and plain L-BFGS goes on for another 20,000 iterations before it is tried again. The CLI's
`solver` line names the stop that fired and what the preconditioner did.

The ridge is a compromise. At 1e-8 the decrement reads the soft modes' energy faithfully (at
R2's mid state 1.34 pN nm against 0.12 at 1e-4), but the first steps along them are thousands
of nm and the gradient jumps tenfold; 1e-4 (R4's setting) steps well, and the energy
confirmation covers the decrement's under-reading.

### The negative-curvature check and the thermal spread

After the final crossover stage (`xo_final`), `pipeline::curvature_check` reads the lowest 12
modes of the Hessian at the end by shift-invert Lanczos (`solve::modes::lowest_modes`; the
shift is placed below the lowest eigenvalue by the inertia of `H - sigma I`, full
reorthogonalisation). A mode below `NEGATIVE_CURVATURE_PN_NM` (-1e-3 pN/nm) is a direction of
descent: a step of 0.05 nm (largest site displacement) each way along the most negative one is
relaxed (preconditioned from its first iteration with |g| at or below 1 pN, the gate of its
Newton stop as of every solve's) and the lower end kept when it is more than
0.1 kT below the start, at most three times. The CLI's `curvature` line gives the lowest curvatures and each
escape. The bound sits well above the noise: at a true minimum of LZB13 the six rigid motions
read from -4e-5 to +2e-5 pN/nm (the coloured Hessian's noise and the few fixed axes of the
terms) and the loose end nucleotides down to -1.7e-4.

The thermal spread (`solve::modes::thermal_spread`, the CLI's `thermal spread` line,
`<out>.rmsf.csv` and the B-factor column of `--pdb`) is the harmonic RMSF of each nucleotide at
310 K: `RMSF_i^2 = kT sum_k |u_k,i|^2 / lambda_k`, over the 40 lowest modes exactly and over the
rest through `diag((H + rI)^-1)` less those modes' share. Rigid motions, negative modes and
modes below 1e-4 pN/nm (which the Hessian does not determine) are left out. It is the
estimate a molecular-dynamics run about this minimum would converge to; along the soft modes of
a long chain it is large (several nm), and there the harmonic picture is a guide only. A
nucleotide carrying 1 % or more of a left-out negative or undetermined mode is itself
undetermined (`Spread::undetermined`, the CSV's `undetermined` column): its RMSF misses that
mode. The PDB's B-factor column holds the RMSF in A, not a B-factor (a REMARK says so; as a
B-factor, `8 pi^2 / 3 RMSF^2` would pass the column's 999.99 at 0.36 nm, so it would saturate for
a whole long chain), and 999.99 marks an undetermined nucleotide or an RMSF of 100 nm or more.

### Superposition

Every rigid fit is `linalg::rigid_align` (least squares, determinant corrected so the result
is a proper rotation), applied as `R·p + t`; `linalg::rigid_fit` adds the rms after the fit and
`linalg::align_onto` returns the moved points. The rotation is `V diag(1, 1, d) Uᵀ` from the
cross-covariance `H`, with `U`'s columns `H v_k / sigma_k`. A singular value below
`RIGID_ALIGN_RANK_TOL` (1e-12) of the largest is roundoff, not a direction of the fit: three
points always give one, a plane or a line of points more. Its column is rebuilt perpendicular to
the others, so the fit stays a proper rotation that carries the points onto their targets as
closely as a rigid motion can; the rotation about a line (or, from one point, any rotation) is
then arbitrary, and a call site that needs it determined checks for three points first. A
full-rank fit never takes that branch.

### Parallel term evaluation

A relax's minimization (`relax_observed`) qualifies for pooled evaluation when it has at
least `pool::POOL_MIN_NT` nucleotides, more than one attached term, and four or more
hardware threads. It then evaluates through `ElasticModel::with_evaluator`: its attached
terms move to up to `POOL_WORKERS` threads started once for the minimization and joined at
its end. The minimization's own thread and its workers take at most half the hardware
threads (`pool::workers_for`), the same share a conformer search takes, so one solve leaves
the rest of the machine free. That gives 4 workers from 10 threads up, 3 on 8, 1 on 4, and
none below.

Each evaluation copies the positions to the workers. They claim terms by an index tagged
with the evaluation's number, so a thread late from one evaluation cannot take a term of the
next. Terms are claimed longest first, by each term's time in the previous evaluation, so the
longest term (usually twist) starts at once and does not finish last. Each term fills its own
zeroed buffer, while the calling thread computes stretch and bending and then takes any term
still unclaimed. The buffers are then summed by the calling thread and the workers together,
in chunks of 8192 entries; every entry adds its terms in the fixed serial term order, so the
result is bit-identical to serial evaluation at any thread count. The gradient buffer is
reused from one evaluation to the next (zeroed in place). An idle thread spins for
`POOL_SPIN` (30 µs) and then sleeps until the next evaluation wakes it. The minimizer's own
work between evaluations is longer than that, and spinning through it cost twice the CPU for
no measurable speed. On a dimer a 30.0 s relax took 92 s of CPU at 300 µs, a 30.7 s relax
47 s at 30 µs, and a serial 36.0 s relax 35.6 s. A search solving several conformers at
once marks its threads serial (`pool::set_serial_on_this_thread`), so each core is taken
once.

The domain-bend drive pools the same way, one stage at a time
(`DomainBendModel::with_evaluator`). Its gradient is split into three parts: the geometry
(the layout and copy poses at the reduced parameters), the elastic model's energy at those
positions, and the chain rule back to the parameters. For the stage, the elastic model is
lent to the evaluator, and a model with zero vertices (`ElasticModel::detached`) stands in.
The stage's minimization and its stall watch, which reads the energy mid-run for the descent
fraction, therefore both evaluate through it. The evaluations, their order and every sum are
the serial ones. On a dimer, a ring of 5 copies and a triangle (both loop sets), the drive's
stages took 30-34% less time, and the relaxed positions were byte-identical to the serial
drive's.

Every other evaluation (`energy_gradient_full`: the rigid drive, reports, the drive's
single evaluations before its stages) of a model of at least `PARALLEL_TERMS_MIN_NT` (4000)
nucleotides evaluates its terms on threads started for that one evaluation. Each term goes
into its own buffer, added in the same order, and the per-vertex path stays serial.

**The thread cap** (`pool::thread_cap`). `RNATWINE_THREADS`, or the CLI's `--threads N`
(`pool::set_thread_cap`, which wins over the variable), caps the threads a run uses at once.
The cap covers four things:

- the minimization's own thread with its workers (`workers_for` takes the cap: at most
  `N - 1` workers, and still at most half the hardware threads and `POOL_WORKERS`)
- the single evaluation's term threads (at most `N` at a time, in rounds)
- the conformers a junction-state search solves side by side (`session::conformer_workers`,
  at most `N`, each serial when more than one runs)
- the PDB export's workers (`rnatwine-pdb` `par`, which it pins at `N`)

A cap of 1 makes the run serial throughout. Unset, the defaults above apply. The cap leaves
the arithmetic unchanged: the pool's buffers are added in the serial order whatever the
worker count, so a capped run is bit-identical to an uncapped one
(`a_capped_solve_is_the_uncapped_one_bit_for_bit`).

---

### The relax into a map

`rnatwine relax --map` (`maprelax::relax_into_map`, physics in
[physics.md](physics.md#relaxing-into-a-map-solvedensityrs-rnatwine-runsrcmaprelaxrs)) is one more
`relax_observed` of the run's final model with the density term attached, from the run's result,
whole (a ring solved symmetric is relaxed without the symmetry: a map need not share it), under
the run's iteration cap. Its schedule is `maprelax::MAP_PRECONDITION`: the adopted one with the
first build due as soon as |g|_inf is at or below `PRECOND_GRAD_ON_PN` (1 pN), with no
iteration count before it. The map term lowers the energy by up to millions of pN nm, and at
that magnitude a double holds too few digits for the decreases a 1e-3 pN gradient stop needs
along the stiff modes (about `g^2 / k`, 1e-12 pN nm at 1e6 pN/nm): on 6HB-C in EMD-13630 at the
solvent's weight (`--map-noise solvent`), the adopted schedule ended `abnormal` twice, its line searches failing at |g|_inf
0.55 and 0.10 pN after about 14,000 iterations, before the build at 20,000. Built early, the
Newton stop ends it: `converged_newton` in 12,819 iterations (3.9 s). The term's own sums are
compensated (Neumaier) and start from the start's value, which took the failure from 0.55 to
0.10 pN; neither change touches a solve without a map.

The density term's overlap part couples every two sites within its cutoff, and declares them
(with `OVERLAP_SKIN_NM`, the contact margin) in `Term::couplings`, so the coloured Hessian is
exact (`the_term_couples_each_site_with_itself_alone_and_its_coloured_hessian_is_exact`). On
6HB-C at 4.9 A the pattern grows to 326 colours and 559,224 entries (309 and 538,137 without the
map), 1,956 gradient evaluations a build.

## `rnatwine-core/src/solve/cageramp.rs`

### Stiffness continuation for far-open loops

A motif cage on a loop built 1-2 nm open starts at ~1e6 pN·nm (66 edges at 3e4 pN/nm and
~1 nm deviation each). Its gradient dominates the first L-BFGS-B steps, so the run fails its
line search, or exits on function reduction after a few hundred iterations with hard clashes
left.

`plan` measures each caged loop where the solve starts (the coordinates it is given, else the
built geometry): the largest `|start - rest|` over its loop-cage, weld and branch edges. The
ramp is a schedule, run for a loop that starts far from its cage, so a start already at its
cages runs none. When any loop exceeds `CAGE_RAMP_TRIGGER_NM`
(0.4 nm), the stiffness of all cage edges is scaled through `CAGE_RAMP_STAGES` (1e-3,
1e-2, 1e-1). Each stage relaxes from the previous stage's pose under a cap:
`CAGE_RAMP_STAGE_MAXITER` (3000) for a single copy, `CAGE_RAMP_ASSEMBLY_STAGE_MAXITER` (20,000)
for an assembly. The assembled stiffness is then restored by copy, never by
dividing back, and the final relax runs with the plain fold's options. Cage rest lengths stay
fixed throughout. The final record's `energy0` / `grad_norm0` are re-read at the built
geometry under full stiffness, so `grad_ratio` measures the whole solve.

The trigger sits in a gap between measured populations. A loop pre-closed on the KL motif
reads 0.286-0.292 nm, a coarse-built loop 0.55 nm, a pre-closed bKL 0.82 nm, and an open loop
1.7-11 nm, and 0.4 nm is the midpoint of the first gap. A design whose loops all sit below it
skips the ramp and is bit-identical to a relax without it. Under every template but
`motif`, `CageCoverage::cage_edges` is empty and the ramp has nothing to scale.

A stage that hits its cap is a warm start rather than a result, and stage energies (under a
scaled cage) are incomparable with the final energy. At 3000 every stage of every assembly had
hit the cap, so the final minimum depended on how far apart the copies started. A three-copy
ring started from a 7.5 nm belt ended at 88.83 capped and 102.38 converged. From its join fit's
4.02 nm it ended at 79.23 and 1.95 nm from the C3 ring capped, and at 79.22 and 1.53 nm
converged.

An assembly's stages then ran to their solver termination (R5-R8). That was 57 % of all start
time in the R8 seed study (9 chains, 637 starts). Every stage ran past the 20,000-iteration plain
phase into the preconditioned one, at 3-5 ms an iteration against 0.45. That tail was 79 % of the
staged time. 43-52 % of each stage's time came after its energy was within 1 kT of where the
stage ended, polishing a scaled-cage minimum that the next stage moves anyway.

So an assembly's stage now stops at the end of the plain phase
(`CAGE_RAMP_ASSEMBLY_STAGE_MAXITER` = `PRECOND_FROM_ITER` = 20,000) and never builds the
preconditioner. The median energy left per stage at that point, in the stage's own model, is
5.2, 2.1 and 1.3 kT. On 15 test jobs (the 9 study chains, three deposits and three rings at 4
seeds) the cap took 0.76 of the CPU (0.35-2.42 per job). Deposits ended at the same minimum
(at most 0.06 nm). Chains and rings moved between neighbouring minima of the same structure,
both ways: 4 jobs ended more than 1 kT higher, 4 lower, 7 within 1 kT. Dropping the 1e-3 stage
as well broke LCS16 (+1,115 and +3,736 kT) and was not adopted. Stages are reported beside the
four metrics (CLI `cage ramp` lines, `Summary::ramp` in the run file).

### The duplex rest continuation

A duplex rest retargeted to the A-form ideal can start 4.4 nm from its new
rest at `K_STACK`, a gradient of order 3e5 pN, and applied at once it makes the first line
search fail. The rest is therefore walked from its built length to the ideal through
`DUPLEX_REST_STAGE_FRACTIONS` (0.25, 0.50, 0.75), reaching the ideal only at the final
relax. Only a rest that moves more than the rung band `RUNG_TOL_NM` (0.020 nm) is staged,
so a healthy stack takes no continuation.

The two schedules are different quantities. Stiffness spans three decades because it tames
a cage gradient. The rest schedule is a linear fraction of a distance because the travel
must be spread evenly. The pipeline enters the stage loop when a rest moves **or** a cage
triggers, and runs over the union of the two schedules, reading each with `get`. A schedule
that runs out simply stops moving, and neither indexes the other off the end. The rest
continuation is independent of the cage ramp: a design with no caged loop still rides the
rest fractions. `set_rest_fraction` writes the ideal
exactly at fraction 1, never an interpolation. The retarget count and largest move are
reported (CLI `duplex rests` line, `AbRow::duplex_rest_retargeted`).

---

## `rnatwine-core/src/solve/dombend.rs`

### Preconditioning the reduced solve

A rotation parameter is in radians and moves a nucleotide by its lever arm in nm, while a
translation is already in nm. Unscaled, the two differ by the body's radius, and bodies
differ by size, so a single line-search step suits neither both kinds nor every body.
`domain_scales` divides each rotation by its domain's lever arm. This is a change of
variables. The objective, model and returned iterate are the same kind of object, but the
iterate path, and so the result, moves.

The lever arm is measured over a domain's **nucleotides**. Per-stack centroid offsets are
identically zero for a single-stack domain, whose rotations would then hit the floor and be
scaled by `1/floor`, the opposite of the intent. A unit test asserts that a single-stack
domain's lever arm is a hundred times the floor.

### The stage progress test

Without this test the drive's stages are bounded only by an iteration cap, and most stages
make little pose change: the cap is reached at whatever rate the solver crawls.
`DOM_BEND_STAGE_STALL` compares each block's energy drop per iteration with the rate the
stage opened at, and ends the stage when the ratio falls below it.

The test rides the minimizer as an `lbfgs::Observer` rather than restarting it every block.
A restart discards the correction-pair memory, and a restart loop costs several times the
whole solve. Watching costs one `positions` call and one gradient pair per block (about 1%
end to end) and leaves every energy bit-identical to an unwatched run. The single-block,
stage-relative rate was chosen over four alternatives: a reduced `|g|_inf` ratio, a
per-block RMSD floor, rates smoothed over several blocks, and a rate relative to the whole
drive's opening rate. At equal forgone energy it cuts the most iterations.

---

## Gradient checking

### `solve/gradcheck.rs`: full-model checks

`check_gradient` displaces the configuration by `scale` (order 0.05 nm) before probing.
At the built geometry `bend`, `twist`, `propeller`, `curl`, `kl_register`, `kl_pose`,
`kl_coax` and `capsule` are exactly 0 by construction, since their rests are measured there,
and a probe there cannot tell a correct term from a missing one. The displacement uses a
local LCG with Box-Muller (`Lcg`), so it is reproducible without a dependency. To probe at a
given geometry, use `gradient_probe`.

`gradient_probe` central-differences the model at `pos`, over `n_probe` coordinates chosen
by `sample_indices` (a prime stride coprime with `n`, reproducible without a PRNG). It
reports the worst absolute error scaled by the gradient's infinity norm. `eps = 1e-6` sits
near the crossover of truncation error (`eps^2`) and cancellation error (`1/eps`) at these
stiffnesses (up to 3e5), and changing it changes the reported residuals.

Curl's gradient is its energy's own (`CurlTerm::accumulate_analytic`, 2026-10-17), so every
term reaches the central-difference floor.

### `solve/termcheck.rs`: per-term checks

A per-term check probes only the coordinates the term touches (`touched`), which makes the
residual attributable. Probing untouched coordinates adds zero-versus-zero ratios that
dilute the maximum. `h = 1e-6`. If a per-term check ever reports a large error, sweep `h`
before concluding that the gradient is wrong.

- `central_difference_max_rel`: gradient flat in `(N, 3)` row-major order, denominator
  `max(|fd|, |analytic|, 1e-9)`.
- `central_difference_max_abs`: returns `(max_abs, max_scaled)`, scaled by
  `max(grad_inf, 1.0)`. It is used where a term is deliberately approximate (`CurlTerm`,
  `PropellerTerm`), since a component with analytic 0 and difference 1e-3 scores a relative
  error of 1.0 whether or not 1e-3 matters.

`model::kissing_loop::max_rel_fd_error` reports the worst error relative to the largest
gradient component over the probe, rather than per coordinate, because at an exact minimum
both values sit at the noise floor.

### The per-term check on a design (`gradcheck::term_gradient_probe`, `rnatwine grad-check`)

A dev tool for the model a design's relax minimizes, not a unit check. Each term's own
gradient (`ElasticModel::itemised_gradients`, in the itemisation's order) is compared at every
probed coordinate with a central difference of that term's energy; one itemised evaluation per
displaced geometry serves every term. A coordinate is reported when `|fd - analytic|` is above
`TERM_REL_TOL` (1e-6) times the larger of the two and above `16 eps max(|E|, 1) / h`. The worst
coordinate of each term is swept over `TERM_SWEEP_H` (1e-4 to 1e-7 nm) and classed by
`classify_sweep`: `gradient mismatch` when the differences agree with each other to a tenth of
their distance from the gradient; `energy jump` when each decade of `h` multiplies the
disagreement by 5 to 20; `converges` when the first two decades each at least halve it
(truncation falls as `h^2`, a C1 boundary as `h`); otherwise `kink or noise`. Only the first two
mean the gradient is not the energy's derivative (`TermProbe::inconsistent`). The CLI builds the
case as `score` does, so the check reads the whole-cage model of the final solve, and can
displace the geometry by a seeded Gaussian (`gradcheck::perturbed`).

### Cases that need their own tolerance

- **Capsule `seg_seg`.** The finite-difference residual is non-monotone in `h`. At
  `h = 1e-5` the closest-approach point crosses a clamp boundary and the central difference
  straddles two branches, which makes the three-step clamp order load-bearing. At 1e-7 and
  1e-8 the error grows by cancellation. 1e-6 is nearest zero, leaving summation-order noise.
- **The capped stretch branch's knee** (the edge deviation cap in `elastic.rs`). The
  energy is C1 but not C2 there (the second derivative drops from `k` to 0), so a central
  difference across it carries an `O(k * eps / 2)` truncation error.
- **Propeller batching.** `PropellerTerm::accumulate` central-differences per
  (slot, coordinate) across all records at once. Where a nucleotide appears in the same slot
  of two records, the batched form differences their sum and accumulates twice. That matches
  per-record semantics and must stay as it is.

---

## Smaller routines

### `solve/klformed.rs`: step size from the stiffest node

`relax_units` relaxes loop units against their intra-unit edges only, with the stems fixed,
so the result describes loop shape alone. Explicit gradient descent on a spring network is
stable only for `step < 2 / L`, with `L` the largest stiffness eigenvalue. `L` is bounded by
the largest **row sum** (the sum of `k` over edges meeting one node) rather than the largest
single `k`. An edge-based rule can take a larger step after a softer `k_max` and diverge,
while the row sum bounds it for any combination of terms.

### `solve/contact.rs`: `D_FLOOR_NM`

Below 0.20 nm the softcore is extrapolated linearly inward, keeping the capped force of the
order of the backbone spring stiffness. A step landing on another nucleotide therefore gives
a large finite force rather than an `inf` that aborts the line search.

### `solve/neighbor.rs`: neighbor grid

A uniform grid of cell size `r` (`Grid`, cells keyed by integer coordinate in a `HashMap`,
so sparse point sets have no worst case) reduces a fixed-radius query to the 27 cells
around a point. `for_each_candidate` yields candidates only, and the caller applies the
distance test. A non-finite coordinate saturates into some cell and fails the distance
test, so it can never produce a false pair.

`pairs_within` returns pairs `(i, j)`, `i < j`, with `d <= r` (inclusive), sorted by
`(i, j)`. That is the same set as SciPy's `cKDTree.query_pairs(r)`, which returns tree
traversal order. Where pair order feeds a floating-point sum, results can differ in the last
bits.

`VerletList` lists pairs out to `gap + skin` and reuses the list until some point has moved
more than `skin / 2`. The test uses the per-vertex norm, because the per-coordinate maximum
would under-report by up to sqrt(3). Every pair within `gap` is then listed, so reuse is
exact. The `exclude` set is applied at rebuild. The cache is a pure optimization, and
`verify_against_fresh` compares the pairs within `gap`.

### `solve/graph.rs`: connected components

`connected_components(n, edges)` returns `(n_components, labels)` for an undirected graph,
with labels ordered by each component's minimum vertex index. Self-loops are ignored and
duplicate edges are harmless, and an edge naming a vertex `>= n` panics.

### `linalg.rs`

`svd_right` returns the right singular vectors of an `(m, 3)` matrix, descending by
singular value, by one-sided Jacobi (without squaring the condition number). Signs are
arbitrary, and callers resolve them. `rotation_axis` returns `None` near `theta = 0`. Near
`theta = pi` the skew part vanishes, and the axis is read from the largest column of
`R + I = 2 axis axis^T`.

### `analysis/lm.rs`: Levenberg-Marquardt

`least_squares` minimizes `sum(f(x)^2)` over `N` parameters, solving
`(JᵀJ + lambda diag(JᵀJ)) dx = -Jᵀ r` and scaling `lambda` by 10 either way. Damping by the
diagonal makes the trust region elliptical in the parameters' own units, whereas
`+ lambda*I` would stall on the smallest parameter. The Jacobian is forward-difference with
step `eps * max(|x_k|, 1)`, and `ftol` and `xtol` default to 1e-14. `solve_spd` (Cholesky)
returns `None` on a non-positive pivot and the caller raises damping, since `JᵀJ` is only
semi-definite. `MaxIter` is reported apart from a converged fit. Three inputs are errors: a
residual shorter than `N`, a residual whose length changes between calls, and a non-finite
residual at the start.

### `rnatwine-pdb/src/powell.rs`: Powell

The routine is unbounded Powell, reproducing SciPy's `minimize(method="Powell")` driver,
`_linesearch_powell`, `Brent.optimize` with `_recover_from_bracket_error`, and
`bracket(func, xa=0, xb=1)` in the same order, constants and tie-breaks. The objective is
non-convex, so the result depends on the path. `maxiter` and `maxfev` default to `N * 1000`
when neither is set. `refit_kl_bodies` passes `maxiter = 4000` only, which leaves the
evaluation limit infinite (`f64::INFINITY`, observable when a body's objective is flat).
Past the limit the objective returns NaN and sets `blown`, stopping mid-line-search where
SciPy's call-limit exception would. On an invalid bracket the best of the three probes is
returned without running Brent. `linesearch_powell` returns the scaled direction actually
taken, which the driver reads to decide whether to replace a direction.

### `rnatwine-pdb/src/la.rs`: `rotvec_to_matrix`

`rotvec_to_matrix` is Rodrigues' formula. Below `|v| = 1e-8` it uses the second-order series,
which is exact to double precision there.
