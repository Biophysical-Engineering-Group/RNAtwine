# PORT_NOTES

Parity status of `rnatwine-rs` against **RNAtwine 0.44.0** (Python), and the
divergences that remain.

This is the summary. `PORT_LOG.md` is the full engineering record — every
measurement, every rejected approach, and the reasoning behind each decision. If
you are about to change a constant or a term, read that instead.

**Scope.** This port implements the **adopted path** defined by
`RNAtwine/porting/ADOPTED_TERMS.md`: one deterministic relax from the built
geometry (`route="plain"`). Multistart is removed upstream and perturbed starts
are unreachable here by construction.

---

## Summary

| | |
|---|---|
| Term-by-term energy parity | **exact** on all six fixtures, all three geometries |
| Constructed arrays | **exact** — every builder, in pipeline order |
| Built-geometry energy | agrees to **1e-16** |
| Final solved energy | agrees to **1.3e-3 relative** or better on all six; exact on origami_base, and 1.2e-3 on the worst (Nanopore_8H_bKL) |
| Atomistic export, built geometry | **exact** — atom counts and in-tolerance fractions |
| Termination label | **2 of 6 disagree** (see below) |
| Per-atom coordinates | **not** round-off equal; fully attributed (see below) |
| Tests | **673 passing**, 11 more behind `--ignored`; zero failures |
| Editable parameters | **42 knobs**, validated through the real TOML reader; artefacts stamped with their provenance |
| Named configs loadable | **4 of 5** shipped — `adopted`, `coax_off`, `variant_curl1`, `boxes_nocurl`; `dovetail` blocked on 8 out-of-scope terms |
| `coax_off` 5/5 reproduction | **reached** — E 924.888471 against Python's 924.893496 (5.4 ppm), 5/5 formed |
| KL template without a reference | **yes**, via `deposited` / `deposited+intra` — 4 designs verified |

---

## What is NOT in scope

`build_solve_model` accepts 45 flags this port does not implement. They are
listed in `rnatwine_core::config::OUT_OF_SCOPE_FLAGS`, and a config naming one is
**refused by name** rather than accepted as a no-op — Python evaluates them to
their default-OFF value, which would make a config mean different physics in the
two codebases while appearing to be honoured.

Also absent from the solved energy, matching the adopted contract:
`ContactTerm` (point steric repulsion) and `ChiralityTerm`. `CapsuleContact` is
the only steric term on `case.model`.

**Phase 8 brought three flags into scope** — `kl_formed_rest`, `kl_diag_scale`,
and `coax_chain` as a false-only flag — and added `kl_template_source`, which is a
`build_case` argument rather than a `build_solve_model` one. `coax_chain` is the
one asymmetric case in the contract: `false` is accepted, `true` is refused by
name. That is earned by measurement rather than preference — Python with
`coax_chain=False` was compared against Python with the kwarg absent and agreed on
edge count, rest and stiffness sums, every `_n_*` counter, and the energy at three
geometries with differences of **exactly** 0.0 on both 6HBC_prog and
origami_plus2. So the term is a genuine no-op at `false`, and accepting that value
builds exactly the model the config describes; accepting `true` would report a
term that was never built.

---

## Divergences that remain

**Cross-arm energy deltas are not quality rankings.** When two runs use different
physics flags they minimise different objective functions, so subtracting their
energies measures nothing about the structures. Scoring both relaxed geometries
under one common objective can invert the sign: on 5HTA, `kl_register_scale`
8 -> 0.5 reads **-96.19 raw** and **+0.54 worse** under the baseline objective.
Every comparison the app and the CLI print flags this
(`history::ENERGY_NOT_COMPARABLE`); `plain_maxiter` is exempt because it moves
where the solver stops, not what it minimises. Rank arms by the four metrics.
Measurement: `rnatwine-app/examples/energy_comparability`.

**The config reader accepts `nan` and `inf`.** TOML carries both literals and
`Flags::from_toml` type-checks rather than range-checks, so a non-finite scalar
round-trips cleanly and poisons every energy in the run with no error. Screened
by `knobs::validate` in the GUI and by `apply_overrides` in the CLI, not by the
reader. Measurement: `rnatwine-app/examples/nonfinite_probe`.

**The `.dat` provenance stamp is verified against two readers, not four.** It
sits on the `E =` header line, the only placement the Python reader tolerates
(the other four candidates all raise). Verified round-tripping through this
port's reader and Python's, with stamped vs unstamped giving bit-identical
coordinates. **oxView and the oxDNA C++ binary are untested** — they were before
this change too, but the header line is somewhere they may read more strictly.


### 1. Two termination labels disagree

| design | Rust | Python | energy agreement |
|---|---|---|---|
| origami_plus2 | `converged` @18986 | `abnormal` @18642 | 8.9e-5 relative, RMSD 0.005 nm |
| Nanopore_8H_bKL | `converged` @1544 | `abnormal` @1395 | Rust **higher** by 3.72 (1.2e-3) |

These are **path properties of two L-BFGS-B implementations**, not a physics
disagreement: the built energies agree to 1e-16, every construction counter
matches, and the models are byte-identical in structure. Rust's line search
satisfies `dcsrch`'s `xtol` test where SciPy's fails with empty correction
memory.

On the nanopore Rust's energy is the *higher* one — the unflattering direction,
and reported as such.

A third divergence measured in Phase 1 (5HTA) **resolved** once the full term set
was attached; it was an artefact of the subset model's flatter landscape.

### 2. Two designs settle at different points of one basin

**6HBC_prog** is the widest gap: Rust reaches an energy 1.40 *lower* but sits
0.087 nm *further* from the built structure (0.9162 vs 0.8289 nm) with one fewer
disturbed stack. Lower energy at a larger displacement means the two
implementations stopped at genuinely different points, not the same point by
different routes. This is the fixture whose clasp loop had to travel rather than
re-register, so its basin is the shallowest in the set.

**Nanopore_8H_bKL** shows the same pattern mildly: 8 disturbed stacks against 11.

### 3. Per-atom export coordinates are not round-off equal

Median difference **0.000 A on four of six designs**, worst **3.9 A**. Zero
unexplained atoms — every differing atom is attributed.

The cause is an **upstream bug in Python**: `model::bending::apply_bend` depends
on the arbitrary sign of an SVD axis (measured: a 24.13 A difference on a padded
10-mer). It is not removable without changing Python's output.

Consequence for reading exports: judge them on the four metrics, not on
coordinate diffs. The **built-geometry** exports, where no solver divergence is
involved, reproduce the Python reference exactly on all six designs.

### 4. Three relaxed exports differ from the Python-coordinate reference

`origami_plus2`, `5HTA` and `Nanopore_8H_bKL`, by 0.0004-0.0055 in the
in-tolerance fraction. These are exactly the three designs whose relaxed
*coordinates* differ — a consequence of (1) and (2), not an exporter defect. A
test asserts the correspondence: any design that exported differently from
coordinates that agreed would fail it.

---

## Upstream defects reproduced on purpose

Reproducing these is the point; "fixing" one silently changes what the parity
tests mean.

* **`CROSSOVER_THRESHOLD_OXU = 1.2`** misses all 56 of `Nanopore_8H_bKL`'s
  genuine crossovers, which sit at 1.1872 oU. With zero crossover edges that
  design's network starts at exactly zero strain, since crossover rest length is
  the only strain `build_elastic` introduces. **The tools never print a bare
  "0 crossovers"** — the caveat travels with the number. Passing ~1.15 classifies
  them.
* **`_rotation_between` returns `-I` for antiparallel inputs** — a reflection,
  not a rotation. Reachable from `close_backbone`.
* **`read_sequence`'s legacy branch is unreachable**; the new-format token filter
  returns first. Harmless in the preference order.
* **`close_backbone`'s HO3' branch is the identity** — the hydrogen is not
  carried with its oxygen. Reproduced as a no-op.
* **`ExportOptions::kl_relax_ends` is RETRACTED** and measurably worse on both
  implementations (6HBC_prog: in-tolerance 0.9638 -> 0.9416, defects 26 -> 42).
  Not exposed in the GUI or the CLI.
* **`check` grades kissing loops the model does not restrain.** `build_case`
  drops a loop's closing restraint when `loop.pairs.len() < min_bp` and files it
  under `unrestrained_loops`; `analysis::report::check` iterates
  `case.kissing_loops` unfiltered and never calls
  `RelaxationCase::restrained_open_loops()`, whose own docstring calls itself
  "the denominator of the KLs formed / total metric". Measured on 5HTA (4 loops,
  all 6 bp): at `min_bp` 7 all four restraints vanish, the stretch term falls
  from 31628.69 to 283.22 at the built geometry, the solved energy falls 94%
  from 3289.99 to 193.21 — and the report still shows 4 loops with unchanged
  gaps. **A low energy under a raised `min_bp` means the restraints are gone,
  not that the structure improved.** Faithful to Python, whose `check` has the
  same gap even though `pipeline.py` applies the filter in two other places.
  The GUI marks `min_bp` `ReproducedDefect` and carries the measurement in its
  tooltip. Whether both implementations should filter is the user's to settle.
  Measurements: `rnatwine-app/examples/minbp_{probe,terms,unrestrained}`.

---

## Constants that disagree with their own documentation

* **`K_KL_PHYSICAL`**. The live value is `3.0e4` and that is what is ported. Its
  own docstring argues for **30** pN/nm from an energy premise, and an early port
  brief said **60**. A sweep over 300/100/30/10 closed the KL to 10.22 A at every
  value, but only 30 and below left the flanking stems at A-form rise. The
  disagreement is upstream; it is recorded, not resolved.
* **`K_BACKBONE` (2.631e3) and `EI_STRAND` (126.62)** are fitted against targets
  **the Python repo itself records as not traced to a primary source**. The
  numbers are reproducible; what they represent is not independently established.
  The app's Parameters tab marks both.
* **`EI_SSRNA`** uses `Lp ~ 1.5 nm`, which the Python source flags as unverified
  against primary literature.

---

## Reading the metrics correctly

Four rules, each from a measurement rather than a preference. The CLI and the app
enforce them; if you build another front end, carry them over.

1. **Never a kissing loop's `formed` flag alone.** It is a **5-degree
   twist-register test**, not a distance test. 5HTA reads **0/4 formed** and
   6HBC_prog **0/5** with *every* rung gap closed at 10.03 A — the loops are in
   contact and mis-registered by 17.1-17.3 deg, because the coarse KL template is
   underwound (19.1 deg/bp against 28-30 in the deposits). Show gap **and** twist.
2. **Do not pool the KL populations.** 6HBC_prog's clasp loop fails differently
   from its four body loops (9.780 A / 80.707 deg against 10.031 A /
   17.2-17.3 deg): it had to *travel*, not merely re-register. Their mean
   describes neither. `RelaxationReport::kl_split()` exists for this.
3. **`termination` is a caveat, not a success flag.** It is
   `converged | iteration_cap | abnormal`. Capped is **not** converged, and an
   abnormal exit is suspect whatever the energy says.
4. **Report all four metrics together** — energy, KL, clashes, RMSD (plus
   stacks) — and all four export numbers together: atoms, in-tolerance fraction,
   median O3'-P, defect count. A low energy with 60 clashes is not a good
   structure, and **a torn backbone has the same atom count as a correct one**.

Two further labelling rules:

* **Openness comes from geometry — the MAX rung gap — never from `dE`.**
  `dE == 0.0` occurs in the wild (7 of the nanopore's 21 KLs) and `is_open`
  misreports those.
* **The per-vertex strain map is truss strain** (stretch + bend), *not* a
  partition of the total energy once object terms attach. Label it as such.

---

## Numerical conventions worth knowing

* `f64` throughout the physics; `f32` only in vertex buffers.
* `serde_json`'s `float_roundtrip` feature is **required** wherever reference
  dumps are parsed. Its default parser disagrees with a correctly-rounded one on
  **6854 of 71553** decimal literals in the KL dumps (9.6%), always by 1 ulp —
  and 1 ulp in a coordinate propagates through `acos` near 1.0 to ~sqrt(eps) in a
  twist angle.
* The `.rtrun` run file stores coordinates as **raw IEEE-754**, not decimal, for
  the same reason.
* SciPy's Powell was **ported**, not substituted: identical `nit`, `nfev` and
  status on all five test objectives, worst final-parameter difference
  **2.998e-15**. A different derivative-free optimiser was not used, because the
  deliverable metric is a count of in-tolerance bonds — "reaches a similar
  objective" is not "reaches the same answer".
* numpy's PCG64 was reproduced bit-for-bit. Three of six fixtures resolve their
  sequence through `random_sequence`, so a different RNG would mean comparing
  different molecules.
* `CurlTerm`'s frozen-axis finite-difference gradient is **not conservative**, so
  a line search assuming `g.d < 0` implies descent can stall.

---

## Performance

Release build, 18-core arm64.

| design | n_nt | Rust solve | Rust export | Python `wall_s` |
|---|---|---|---|---|
| origami_base | 194 | 0.12 s | 0.018 s | 0.320 s |
| origami_plus2 | 198 | 0.77 s | 0.009 s | 0.322 s |
| 3HT | 262 | 0.28 s | 0.011 s | 0.388 s |
| 5HTA | 544 | 2.68 s | 0.017 s | 0.719 s |
| 6HBC_prog | 720 | 1.22 s | 0.020 s | 0.979 s |
| Nanopore_8H_bKL | 2573 | 1.56 s | 0.065 s | 3.890 s |
| **all six** | | **6.63 s** (sum) | **0.140 s** | **6.62 s** |

**Read the two right-hand columns carefully — they do not measure the same
thing.**

* *Rust export* is `export_pdb` alone, from **built** coordinates (which agree
  between the implementations to 1e-16, so this times the exporter and not a
  solver difference). `build_case` is outside the timer.
  `examples/export_timing`.
* *Python `wall_s`* is the field in `porting/reference_pdb/*.json`. Reading
  `porting/dump_pdb.py`, its timer brackets `stage_census(...)` **and**
  `PDB.export(...)` — and `stage_census` re-runs the placement passes to
  cross-check them, so the figure is roughly **two** exports plus the comparison,
  not one. It excludes the solve: the relaxed coordinates are loaded from a
  pre-existing `.npz` before the timer starts.

So the Rust column is an export cost and the Python column is an
export-plus-census cost. The port is clearly much faster at this, but **the ratio
of these two columns is not a meaningful speedup figure** and none is claimed.

The Rust solve column is the solver alone. Running all six through the CLI back
to back — six process starts, six `build_case` calls, six solves — measures
**8.61 s** end to end.

**One controlled Python solve timing was taken** (2026-08-31, same machine,
`OMP_NUM_THREADS=1`, `PYTHONPATH=src`, `pipeline.fold(case, route="plain")` on
`tests/data/origami_base`): **7.56 s**, against Rust's **0.15 s** on the same
design and route — a ~50x difference on the smallest fixture in the set. That is
one design on one run, not a benchmark suite: no repeats, no warm cache control,
and the ratio should not be extrapolated to the larger designs, where the two
implementations take different iterate paths and Rust's own times are not
monotone in `n_nt` (the 2573-nt nanopore solves faster than the 544-nt 5HTA).
No other Python solve times are recorded in this repository.

A saved run reloads and re-exports in **0.05 s** against a **1.22 s** re-solve
(6HBC_prog), reproducing all four export numbers exactly.

**Build `--release`.** Debug L-BFGS-B takes tens of minutes on the nanopore.

### The release profile, and which timings it applies to

The timings in the table above were measured under **plain `--release`** — the
workspace carried no `[profile.release]` section at the time, so `lto = false`
and `codegen-units = 16`. A `[profile.release]` with `lto = "fat"`,
`codegen-units = 1`, `opt-level = 3` was added afterwards (Phase 5) and the
shipped binaries are built from it. Re-measured under LTO on the same machine:

| design | n_nt | plain `--release` | LTO |
|---|---|---|---|
| origami_base | 194 | 0.12 s | 0.15 s |
| origami_plus2 | 198 | 0.77 s | 0.83 s |
| 3HT | 262 | 0.28 s | 0.31 s |
| 5HTA | 544 | 2.68 s | 2.90 s |
| 6HBC_prog | 720 | 1.22 s | 1.31 s |
| Nanopore_8H_bKL | 2573 | 1.56 s | 1.72 s |

LTO shrank the CLI binary from 3.89 MB to 3.01 MB and the app from 16.18 MB to
11.91 MB, and **did not make the solver faster** — every design reads slightly
slower here, by 6-12%. On a single un-repeated run per design that is at or near
run-to-run noise, so the honest reading is "no measured speedup", not "a
regression". The reason to keep the profile is binary size; if solve latency
matters more than distribution size, benchmark both profiles properly before
choosing. Solved energies are **bit-identical** across the two profiles
(origami_plus2 48.189811, 5HTA 3289.988723 in both), so the profile does not
perturb the numerics.

`panic` is deliberately left at `unwind`: parity tests assert on panic messages
via `#[should_panic]`, and `panic = "abort"` would break them in the same profile
the release binaries come from.

---

## Which designs have no closed loop of their own — and the baked 3HT motif they use instead

Four. **As of Phase 8 none of them requires a sibling design**, which is the
change: a deposited-family template is built from three baked constants, is
index-free, and applies to any design with no formed loop anywhere in it.

Under the default `coarse` template, `build_case` needs a formed kissing loop to
lift the geometry from. It looks for one in the design's own declared loops, then
in closed 6-bp helices read off the dot-bracket string, and failing both it needs
`reference_dat` + `reference_txt` from an undeformed sibling. These four designs
have neither self-sourcing option, so under `coarse` they still fail with *"no
formed KL available for a template"* — and under a deposited family they build
with nothing supplied at all:

| design | nt | declared KL | closed | route A: a sibling's coarse template | route B: `--kl-template deposited`, no reference |
|---|---:|---:|---:|---|---|
| `origami_plus2` | 198 | 1 | 0 | `origami_base` | converged, **1/1 formed**, E 57.270962, twist 3.65 deg |
| `5HTA` | 544 | 4 | 0 | `3HT` | converged, 0/4, E 8653.790606, twist ~14.0 deg x4 |
| `5HTB_3X` | 1312 | 12 | 0 | `3HT` | converged, 0/12, E 25974.559347, twist ~14.0 deg x12 |
| `6HBC_prog` | 720 | 5 | 0 | `3HT` | **abnormal**, 0/5, E 9237.919763, twist 6.85/14.1 x4 |

**Neither route is a default the app picks for you.** `coarse` (route A) remains
the compiled default because the approved 5-of-5 fold used it and
`series_revised.py` moved its own default back to it after recording that
`deposited` could not reproduce the approved structures. Route B removes the
reference requirement but **changes the answer**: on `6HBC_prog` at adopted
settings the twist errors go from 80.6/17.2 x4 deg under coarse to 6.85/14.1 x4
under deposited, both 0 of 5 formed. And `coax_off` + the x4 boost + `deposited`
gives 0/5 (E 1515.390573) where the same recipe with `coarse` gives 5/5 — so the
deposited template does not substitute for the coarse one in the approved recipe.

Read the `6HBC_prog` row with standing rule 5 in mind: `abnormal` is not a
success, whatever its energy says. The same run terminates abnormal in Python.

**One divergence from Python here, and it favours this port.** On the deposited
family with no reference, Python's `build_case` succeeds and then
`build_solve_model` raises from its very last statement — `ChiralityTerm::for_case`
still wants a formed loop. That term attaches to the bendable model Python
returns, not to `case.model`, which is what the adopted path relaxes; this port
never attached chirality to `case.model` either. Measured on 5HTA: forcing the
raise in Python leaves `case.model` byte-identical (E 115680.210090576031, 1672
edges, sum_k 150425773.0) to the run where it does not raise. So the two agree on
every number the adopted path uses, and the difference is only in what Python
declines to hand back. Matching its refusal would remove the capability without
changing a single computed value, so it is documented rather than reproduced.

**`5HTB_3X` was missed until Phase 6.** It is not a parity fixture, so no phase
had ever passed it to `build_case`; it appears in the Phase 1 record only in the
bKL census, which reads the dot-paren and never builds. It was found by
`rnatwine-app/src/discover.rs`, which computes the template-chain predicate
rather than carrying the three known names, and confirmed by building all nine
registry designs plus both flat fixtures with and without a reference
(`examples/discover_check.rs`, 0 mismatches on 11 designs).

It solves with `3HT`'s template — 1312 nt, converged, 11915 iterations, energy
9880.4587, 0 hard clashes, 34 close contacts, 3/50 stacks disturbed, KL 0/12
formed at 10.032 A gap and 17.10-17.17 deg twist error. **That solve is not
validated against Python**: `5HTB_3X` has no golden reference, so it is a result
this port produces, not a parity-checked one.

To ask the question directly for any folder:

```sh
rnatwine discover <folder>
```

`discover` names the motif each design resolves to, and asks nothing. The naming
has been through three revisions and the sequence is instructive: Phase 6 had it
pick a sibling under a "smallest self-sufficient design in this folder" rule, which
was invented rather than measured; Phase 8 deleted that and presented two routes
with neither preselected, which was honest but still made folding conditional on an
answer; Phase 9 bakes 3HT's measured motif in as the default, so there is nothing
to answer. A template sets the rest lengths every KL restraint pulls towards — too
load-bearing to guess at, and (as it turns out) too load-bearing to leave
unanswered.

**A design's own closed loop still wins.** Five registry designs have one, and
their motifs differ from the baked 3HT values by measurable amounts:

| design | own motif's max deviation from the baked 3HT motif |
|---|---|
| `Box_straight_lids`, `Box_straight_flexible_lids` | 3.425e-03 nm |
| `Nanopore_8H_bKL` | 3.044e-03 nm |
| `origami_base` | 2.242e-03 nm |
| `interlinked_longer_stem_ss_assembly` | 5.441e-04 nm |
| `multilayer_interlinked` | 5.552e-07 nm |
| `3HT` | 8.882e-16 nm (one ULP — it is the source) |

If the baked default displaced those, every one of their recorded numbers would
move. `phase9_baked_motif.rs` asserts both directions: the five keep their own
motif, and the three with no loop take the baked one with no error and no prompt.

---

## Verification status

**Verified by execution:** the entire physics path, the CLI's six subcommands on
all six fixtures, PDB export from both coordinate sources, the run file, the
relaxed `.dat` (which also round-trips through the *Python* reader), the folder
scanner on both real directory layouts (cross-checked against real `build_case`
construction on 11 designs, 0 mismatches), and — added in Phase 7 — the
parameter-override path end to end: `--set` and its five by-name refusals, the
validated round trip, the non-finite screen, thirteen A/B arms across four
designs (3HT, 5HTA, 6HBC_prog, Nanopore_8H_bKL) plus a fifth design
(origami_base) solved under edited flags in the export exercise, the provenance stamps on both export formats (with the annotated `.dat`
re-verified through the **Python** reader, stamped vs unstamped bit-identical),
and TOML parameter sets saved by the app loading in the CLI and reproducing a
run's energy and iteration count exactly.

Added in **Phase 9**: the three baked 3HT motif constants against live
`kl_template` lifts on both of 3HT's closed loops at full `f64` precision (entry
order and slot pairs exact, values within 8.9e-16 nm — bit-identity is not
available and the reason is measured, see PORT_LOG); all **eleven** designs across
both layouts building and folding with no `--reference` and no `--kl-template`;
`origami_plus2` both ways with its Phase 0 goldens intact; `coax_off` +
`kl_diag_scale=4.0` on `6HBC_prog` reproducing 924.888471 / converged / 5 of 5 /
diag_k 120000.0 exactly with the reference, and the 0.16 unreferenced difference
traced by three measurements to the minimiser's one-ULP sensitivity rather than to
the motif; and the CPU-rasterised coarse and full-atom renders at 262 / 720 /
2573 nt, which is also how the atom-frame registration bug was found.

**Verified by compilation and unit test only:** the windowed GUI, including the
Phase 6 Browser tab, `pick_folder()`, and every widget of the Phase 7 Parameters
and Compare tabs — the `DragValue`s, checkboxes, `contact_mode` combo, group
headers, diff grid, Reset/Load/Save buttons, Re-run button, run list and A/B
grids. The modules behind them (`knobs`, `history`, `provenance`) are headless
and fully exercised; it is the widget layer that has never rendered. It was developed on a machine with **no
GPU** — `MTLCreateSystemDefaultDevice()` returns NULL, verified by direct probe —
so the wgpu pipelines, the egui paint callback and the native file dialogs have
never executed. Their shaders are validated and lowered to Metal by naga, and a
CPU rasteriser sharing the shaders' intersection math produced the fixture
renders. Expect ordinary bring-up on real hardware; try the CLI first.

**Partially verified — the macOS bundle.** `target/RNAtwine.app` is verified
structurally by execution (`plutil -lint` OK; `codesign -dv` ad-hoc, thin arm64;
`codesign --verify --strict` valid and satisfying its Designated Requirement;
inner binary Mach-O arm64; icon present) and its *launch* is verified as far as
this machine allows: the binary starts and loads 749 system libraries including
AppKit and Metal before aborting in GPU init. So the bundle resolves and the
executable runs; only the GPU half is untested. Note that `open(1)` cannot be
used to test a bundle here at all — it returns `kLSNoExecutableErr` for
`/System/Applications/Calculator.app` too, so LaunchServices is simply absent
from the sandbox.

**A second absent system service:** `iconutil` fails with `Invalid Iconset.` on
every input on this machine, including a canonical iconset of solid-colour PNGs
at the exact required sizes. `scripts/make_icns.py` writes the ICNS container
directly as a fallback and its output is checked in; the bundle script prefers
`iconutil` and only falls back when it fails.