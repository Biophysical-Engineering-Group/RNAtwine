# RNAtwine Rust port — log

Porting `rnatwine` (Python, v0.44.0) to Rust as a standalone native desktop
application. Scope is the **adopted path only**: the physics terms that
`configs/adopted.toml` plus the defaults-ON settings of
`pipeline.build_solve_model` activate. Terms documented as default-OFF or as
rejected experiments are out of scope by decision.

---

## Phase 0 — scaffold and input parsing

### What was ported

| Rust | from Python | notes |
|---|---|---|
| `units.rs` | `io/elastic_build.py`, `solve/elastic.py`, `model/build.py`, `model/kissing_loop.py`, `solve/curl.py`, `solve/junction.py` | unit conversions + the tuned constants, each with its provenance comment |
| `geom.rs` | (new) | flat `(N,3)` `Positions` replacing `np.ndarray` |
| `error.rs` | (new) | `thiserror` enum; Python raises bare `ValueError` or fails inside numpy |
| `io/elastic_build.rs` | `io/elastic_build.py` | `read_configuration`, `read_mutual_traps`, `classify_edges`, `crossover_rest_from`, `infer_crossover_rest`, `crossover_report`, `degenerate_backbone` |
| `io/pyfurnace_pk.rs` | `io/pyfurnace_pk.py` | `KissingLoop`, `read_pseudoknots`, `read_structure`, `pk_helices_from_structure`, `verify_against_geometry`, `kl_pair_list`, plus new `detect_bkls` |
| `io/top.rs` | `io/pdb.py::read_sequence` | plus a widened `read_sequence_with_placeholders` |
| `solve/elastic.rs` | `solve/elastic.py::ElasticModel` | data + defaulting only; `energy_gradient` belongs to a later track |
| `model/build.rs` | `model/build.py::RelaxationCase`, `analysis/report.py::termination` | container + the three-outcome termination contract |

Not ported in this phase, by design: `build_elastic` and `build_case` (they need
the KL template machinery and `solve/rigid.py::helix_segments`),
`merge_incomplete` / `pair_incomplete_by_key` (no fixture in the parity set has a
half-declared entry — all six report 0), and `energy_gradient`.

### Crate and dependency choices

Four crates as specified: `rnatwine-core` (physics, no GUI deps),
`rnatwine-pdb`, `rnatwine-app`, `rnatwine-cli`. The last two GUI-facing crates
are stubs with no dependencies yet, deliberately, so `cargo build --workspace`
stays fast and `rnatwine-core`'s GUI-free guarantee is visible in the dependency
graph rather than asserted in prose.

| crate | version | why |
|---|---|---|
| `thiserror` | 2.0 | derive for the error enum. Chosen over hand-written `Display`/`Error` impls only; no runtime cost, no transitive deps beyond `syn`/`quote`. |
| `anyhow` | 1.0 | CLI only. Error *reporting* at the top level; the library never returns `anyhow::Error`. |
| `serde` + `serde_json` | 1.0 | `[dev-dependencies]` of `rnatwine-core` only — reading the Python reference JSONs in the parity test. Not linked into any shipped binary. |
| `toml` | 0.8 | declared in `[workspace.dependencies]` for the `adopted.toml` reader a later track needs; not yet used by any crate. |

**No `nalgebra`.** Positions are a flat `Vec<f64>` in row-major `(N,3)` with
accessors (`geom::Positions`). The reasoning: the solver's hot loop is a
gather/scatter over an edge list (`for (i,j) in edges { ... pos[i] ... }`), not a
dense matrix product, so a matrix type buys no kernel here; and an L-BFGS-B
parameter vector wants exactly this flat buffer, so `as_slice()` hands the
minimiser its `x` with no copy or transpose. `nalgebra` would also pull ~10
transitive crates into what is currently a 2-dependency core. Revisit if the
rigid-body track (`solve/rigid.py`, `io/pdb.py`'s `Rotation` use) wants
quaternions — that is the one place a library would earn its keep.

`f64` throughout, as specified. Rust 2021 edition. `rust-toolchain.toml` pins
the **channel** to `stable` with a note recording the verified build (rustc
1.98.0 / cargo 1.98.0), and `rust-version = "1.98"` in the manifest is the hard
floor. Pinning `channel = "1.98.0"` was tried first and rejected: it makes cargo
try to download that exact toolchain, which fails on a machine that has only
`stable` installed.

Two type-level choices that remove a documented Python failure mode:

- **`EdgeClass` is an enum, not a string.** The Python source carries an
  emphatic comment that the numpy dtype must be `<U9`, because `<U8` truncates
  both `"diagonalT"` and `"diagonalB"` to `"diagonal"` *silently*, collapsing
  the two edge sets into one and making any per-diagonal stiffness a no-op. An
  enum cannot do that.
- **`MaxDev` is an enum with `Option<f64>` per edge, not an array with
  infinities.** Python encodes "uncapped" as `np.inf` and the gradient code
  carries a warning about it: `np.where` evaluates *both* branches, so `inf`
  arithmetic on uncapped edges yields `NaN` even where the mask says the branch
  is unused. The Python fix is boolean-mask indexing. Here there is no infinity
  to arithmetic on and the branch is a `match`. `MaxDev::from_maybe_infinite`
  accepts a Python-style array at the boundary.

`OptionalTerms` is an explicit struct of `Option` fields mirroring the Python
field list one-to-one, as specified, rather than `Vec<Box<dyn Term>>`. With trait
objects "is the twist term on?" becomes a search and the term set stops being
greppable against the Python side. Each field carries the Python comment
explaining why the term exists, since that reasoning is the most valuable thing
in `solve/elastic.py`.

### Parity results

References: `RNAtwine/porting/dump_parsers.py` -> `rnatwine-core/tests/refs/*.json`.
Test: `rnatwine-core/tests/parser_parity.rs`. **All six fixtures match.**

| fixture | n_nt | pairs | crossovers | KLs | bKLs | match |
|---|---|---|---|---|---|---|
| origami_base | 194 | 80 | 4 | 1 | 0 | yes |
| origami_plus2 | 198 | 82 | 4 | 1 | 0 | yes |
| 3HT | 262 | 113 | 8 | 2 | 0 | yes |
| 5HTA | 544 | 240 | 16 | 4 | 0 | yes |
| 6HBC_prog | 720 | 315 | 20 | 5 | 0 | yes |
| Nanopore_8H_bKL | 2573 | 1141 | **0** | 21 | 7 | yes |

Compared per fixture: nucleotide count; every `com`/`a1`/`a3` component to 1e-12
relative (in practice bit-identical — both sides parse the same ASCII); the box
line; the full sorted pair list; the sorted crossover list with lengths; edge and
class counts with diagonals both on and off; `infer_crossover_rest`; degenerate
backbone steps; the dot-bracket line; per-KL `key`/`n_bp`/`is_open`/`energy_kcal`/
`dE`/`fwd_range`/`rev_range`/ordered pair list/`open_by_geometry`; half-declared
keys; `pk_helices_from_structure` at `min_bp` 4 and 6; and `read_sequence`.

The nanopore's **0 crossovers** is a faithful reproduction of a Python defect,
not a parser disagreement — see "Findings" below.

### bKL detection

`Nanopore_8H_bKL` carries seven bKLs and all seven are **undeclared** in its
`Pseudoknots info` dict, so they must be recovered from the dot-paren. The
detector (`io::pyfurnace_pk::detect_bkls`) is **structural, not geometric**: for
each pseudoknot helix it asks whether each half is stem-flanked — a nesting
`(`/`)` within `BKL_FLANK_GAP = 2` unpaired positions. A standard KL has both
halves flanked; a bKL binds a bulge, so exactly one is.

Measured over all nine designs in the registry (not just the six parity
fixtures): 7 on the nanopore, 0 on everything else — 3HT, 5HTA, 6HBC_prog,
5HTB_3X, both box designs, `multilayer_interlinked`,
`interlinked_longer_stem_ss_assembly`, and the two small fixtures. The dot-paren
signature is exactly the one in the brief:

```text
bKL       fwd  (....(((((..[[[[[[)))))......    rev  [)))))......]]]]]].....)))))))
standard  fwd  ((((((((((..[[[[[[.)))))))))))   rev  ((((((((((..]]]]]].)))))))))))
```

**Geometry corroborates but is not used as the test.** Each candidate carries its
mean pair distance and its strand-rise asymmetry. The brief's separation (bKL
10.5-11.1 A, standard 10.2 A) holds on the nanopore — all seven read 10.79 A
against 10.22-10.25 A for its closed standard KLs — but it does **not** hold
across designs: 5HTA and 6HBC_prog read their closed *standard* KLs at
8.31-8.36 A, below both windows, so a pair-distance window alone would
misclassify them. The robust geometric marker is the rise asymmetry: 0.00 A on
every standard KL measured anywhere in the registry, 0.51 A on all seven nanopore
bKLs. Both are asserted in the test as corroboration on top of the structural
call.

One caveat worth stating: the two box designs are documented in
`docs/term_reference.md` as having 6-nt (bKL) halves — `Box_straight_lids` `{9:
34, 6: 6}`, `Box_straight_flexible_lids` `{9: 33, 6: 7}`. `detect_bkls` reports 0
for both, and that is correct for what it does: those sites are **declared** in
the pseudoknot dict and carry no pseudoknot brackets in the structure string at
all (their KL pairs sit in a `(((((((((((.........)))))))))))` region). A detector
reading the dot-paren cannot see them. Recovering the box bKLs needs the
half-length census `model/bkl_elbow.py::bkl_loops` does — which requires
`case.segments`, and so belongs to the track that ports `helix_segments`. Since
`bkl_elbow` is a default-OFF term outside the adopted path, this may never be
needed; noting it so the 0 is not later read as a miss.

---

## Findings in the Python source

Five things the shared brief does not cover. Each was verified by running the
Python function, not inferred from reading it.

### 1. The 1.2 oU crossover threshold misses all 56 crossovers on `Nanopore_8H_bKL`

`CROSSOVER_THRESHOLD_OXU = 1.2` classifies a backbone step as a crossover. The
step-length histogram is strongly multi-modal, and the inter-helical population
does not sit at the same length in every design:

```text
design                   crossover step   classified?   n
origami_base             1.3464 oU        yes            4
3HT                      1.303  oU        yes            8
Box_straight_lids        up to 2.74 oU    yes           62
multilayer_interlinked   1.3088 oU        yes           88
Nanopore_8H_bKL          1.1872 oU        NO            56
```

The nanopore's 56 long steps are genuine crossovers: for all 56 the two
nucleotides' base-pairing partners are non-adjacent, the topological signature of
a jump between helices. The same test gives 8/8 on 3HT's classified crossovers
and 0/70 on the nanopore's 0.861 nm bulge steps, so it discriminates. At
1.1872 oU = 1.0111 nm they land just under the threshold.

**Why this matters more than a count.** Crossover rest length is the *only*
strain `build_elastic` introduces — every other rest state is measured from the
built geometry, so a design whose crossovers are correct starts at zero energy
and relaxation redistributes exactly the crossover defect. With zero crossover
edges the nanopore's model has no defect to redistribute. Confirmed downstream:
`crossover_rest_from` returns `NaN` on this design (`np.median` of an empty
slice, with a `RuntimeWarning` and no exception) and `infer_crossover_rest`
returns `0.0`. Neither raises, and `build_elastic` completes normally.

Ported as 1.2 for parity. `classify_edges` takes the threshold as a parameter on
both sides, and `units::CROSSOVER_THRESHOLD_INCLUSIVE_OXU = 1.15` is provided
(unused by default) as the value that classifies every design's crossovers,
sitting between the nanopore's bulge population at 1.011 oU and its crossover
population at 1.187 oU. Pinned by
`the_default_crossover_threshold_misses_the_nanopore_crossovers` so a later change
cannot move it silently. **For the physics track to decide, not this one.**

### 2. `read_sequence` returns `[]` for every placeholder-bearing `.top`

Verified: `read_sequence` returns an empty list for `origami_base` and `3HT`, and
the full strand for `Nanopore_8H_bKL` and `5HTA`. The difference is sequence
design state. A pre-design export reads `NNNKNNNN...UUCG...`; the new-format
branch keeps only tokens that are entirely in `ACGUTacgut`, so the `N`/`K` token
is dropped, `toks` is empty, and control falls to the legacy branch — which finds
no single-character column 2 in a new-format file and returns `[]`.

So a caller that needs bases for a not-yet-sequenced design gets nothing, with no
error. The port keeps `read_sequence` bit-compatible (the parity test asserts the
empty result) and adds `read_sequence_with_placeholders`, which widens the
alphabet to include `N`/`K` and recovers one base per nucleotide on all six
fixtures. Which one to use is a caller decision: the PDB exporter needs real
bases and should keep failing loudly on a placeholder design; a viewer that only
wants "unknown base" should use the widened reader.

### 3. `read_sequence`'s legacy-format branch cannot return a legacy strand

On the legacy file

```text
3 1
0 G -1 1
0 A 0 2
0 U 1 -1
```

Python returns `['G']` — one base. The new-format branch runs first and keeps any
whitespace token that is entirely bases; on line 2 the token `G` passes, so
`toks` is non-empty and the function returns from the new-format branch with the
base column of the *first nucleotide row* mistaken for the whole strand. The
legacy loop below never runs.

The legacy loop is reachable only when line 2 has no all-base token — e.g. a
non-ACGUT base column. It then iterates `lines[1:]`, which still includes line 2;
that row is dropped not by the slice but by the loop's own
`f[1].upper() in "ACGUT"` check. Verified on the `X` variant
(`3 1 / 0 X -1 1 / 0 A 0 2 / 0 U 1 -1`): returns `['A','U']`.

So the first nucleotide is lost either way, by a different mechanism in each
branch — consumed by the new-format branch as a one-character sequence when its
base column is a real base, or filtered by the base check when it is not. A
genuine legacy file never yields a complete strand. The two verified values
(`['G']` for the `0 G` fixture, `['A','U']` for the `0 X` fixture) are not in
conflict; they belong to different inputs, and each is pinned by its own test. No
fixture in this project uses the legacy format, so nothing depends on it.

### 4. `classify_edges` emits zero-length self-diagonals for vertex-adjacent pairs

With base pairs `(0,3)` and `(1,2)`, the diagonal step rooted at `(1,2)`
satisfies `partner[i+1] == j-1` (`partner[2] == 1`), so Python appends `(i, j-1)
= (1,1)` and `(i+1, j) = (2,2)`. Verified by running `classify_edges` directly:
two self-edges, tagged `diagonalT`/`diagonalB`, each at `k_diagonal` with rest
length 0 and undefined direction.

It cannot fire on a real export — it needs base pairs on consecutive indices, and
every hairpin in the registry has an unpaired loop between the strands. Measured
over all six parity fixtures: 0 self-edges, minimum edge length 0.42 nm. This is
the same class of hazard as `DEGENERATE_STEP_NM` (which the Python source
documents at length), so the guard belongs in the same place if anyone adds it.
Reproduced faithfully and pinned by
`vertex_adjacent_pairs_produce_python_s_zero_length_self_diagonals`, so a
divergence would be a decision rather than an accident.

### 5. `K_KL_PHYSICAL` — the brief, the constant, and the docstring all disagree

Three values are in play:

- the live constant, `model/kissing_loop.py::K_KL_PHYSICAL = 3.0e4`, annotated
  "recalibrated to 3.0e4 against deposited structures (geometric restraint, not
  energy-derived)", with warnings that it must not be read as a physical pull
  force and that `KL_HALF_K` must not be released when raising it;
- `stiffness_note()` in the same module, arguing for **30** pN/nm: at 3e4 a KL
  pulls with ~74000 pN at a 2.5 nm gap, nothing resists it, and the nearest short
  stem telescopes (measured rise 0.281 -> 0.368 nm/bp, +31%, on the two 7-bp stems
  flanking the KL). A sweep over 300/100/30/10 pN/nm closed the KL to 10.22 A at
  every value, but only 30 and below left the flanking stems at A-form rise;
- the port brief's tuned-constants table: **60** pN/nm.

The brief's 60 matches neither. `units::K_KL_PHYSICAL` is ported as the live
`3.0e4` — that is what the adopted path runs — and
`units::K_KL_ENERGY_DERIVED = 30.0` records the docstring's value so the two
readings stay visible side by side. **Flagging rather than choosing**: if 60 is a
deliberate later retune not yet in the source, it needs to come from the person
who made it, and the physics track's parity target changes accordingly.

### Also noted, less consequential

- **Only `ind_fwd[0]` / `ind_rev[0]` are used.** An entry declaring more than one
  range per side silently loses the rest. No fixture does; preserved.
- **Unequal-length halves truncate asymmetrically.** Because the reverse side is
  reversed *before* `zip`, an unequal declaration drops the 3' tail of the forward
  side and the 5' tail of the reverse side. No fixture does; preserved and
  documented on `KissingLoop::from_ranges`.
- **`crossover_report` and `build_elastic` disagree on their fallback.** With no
  explicit rest length, `crossover_report` uses a plain median while
  `build_elastic` uses `infer_crossover_rest`. The Python docstring for
  `infer_crossover_rest` is explicit that the median is the wrong answer
  (~1.27 nm on `Origami_2`, "not the length of any actual bond"). So the
  diagnostic report can print strains computed against a rest length the solver
  never uses. Preserved; flagged.
- **`dE == 0.0` appears in the wild.** The nanopore uses it for 7 of 21 KLs, of
  which 5 are closed. `is_open` (`dE == 0.5`) therefore reports every one of them
  as closed. The Python docstring says this; noted because `RelaxationCase`'s
  `open_loops` must come from geometry, and the two open ones are *partially*
  zipped (first pairs ~10 A, last reaching 24 A), so a mean-distance test is not
  enough either — `open_by_geometry` correctly uses the max.
- **`origami_plus2` has no `.top`.** Only `.dat`, `.txt`, `_forces.txt`. Both
  readers return empty; not a parse failure. Worth adding if the atomistic
  exporter is ever tested on it.

---

## Deviations from Python, and why

Everything here is a deliberate, documented departure; nothing changes a computed
number on the parity fixtures.

1. **Errors instead of exceptions or silence.** `read_configuration` errors on a
   row with fewer than nine columns (Python raises `IndexError` from inside a list
   comprehension); `read_mutual_traps` errors on a negative particle index;
   `ElasticModel::new` validates array lengths and index ranges (Python either
   broadcasts or fails later inside numpy).
2. **`Configuration` keeps the box and time.** Python's `read_configuration`
   discards both. The app needs the box for the viewport.
3. **`DesignPaths::from_stem`.** Not in Python, where each path is passed
   separately. Every entry point wants the same four paths and the `_forces.txt`
   suffix is easy to get wrong.
4. **`read_pseudoknots` also returns the structure line.** Python has a separate
   `read_structure` that re-reads the file. Both are exposed; the merged reader
   scans once.
5. **`detect_bkls` is new.** Python has no undeclared-bKL recovery.
6. **The `Pseudoknots info:` dict is parsed, not `literal_eval`'d.** A hand-written
   recursive-descent parse of the one shape PyfuRNAce emits, with insertion order
   preserved (the parity test asserts key order, since Python iterates
   `raw.items()` and a sort would break positional comparison).
7. **`incomplete` is a `Vec<(String, RawPkEntry)>`, not a dict.** Preserves file
   order; the parity test compares the sorted key list, matching Python's
   `sorted(incomplete)`.

## Reproducing

```bash
export RUSTUP_HOME=/Users/cgeary/ClaudeScience/.toolchains/rustup
export CARGO_HOME=/Users/cgeary/ClaudeScience/.toolchains/cargo
export PATH=$CARGO_HOME/bin:$PATH

# regenerate the Python references (writes rnatwine-core/tests/refs/*.json)
cd /Users/cgeary/ClaudeScience/RNAmodeling/RNAtwine
PYTHONPATH=src python porting/dump_parsers.py

# build and test
cd ../rnatwine-rs
cargo build --workspace        # clean, no warnings
cargo test  --workspace        # 51 tests

# eyeball one design
./target/debug/rnatwine parse ../Pyfurnace_revised/Nanopore_8H_bKL/Nanopore_8H_bKL
```

The parity test resolves its `.dat`/`.txt`/`.top` inputs relative to the
RNAmodeling root (two levels above the crate manifest) and fails loudly, naming
the expected registry path, if the design registry is absent — rather than
skipping quietly and reporting green on nothing.

---

## Phase 1 — KL terms track

Owns `model/kissing_loop.rs`, `model/kl_diag.rs`, `solve/klregister.rs`,
`solve/klformed.rs`, `solve/kllinker.rs`, `solve/bendbalance.rs`. No file owned by
another track was edited.

### What was ported

| Rust | from Python | notes |
|---|---|---|
| `model/kissing_loop.rs` | `model/kissing_loop.py` | `kl_geometry`, `kl_template` (16 constraints), `truncate_template`, `apply_template`, `twist_error`, `split_template`, `is_hinged`, `template_is_connected`, `bulge_pairs`, `add_bulge_pairs`, `correct_bulge_rest`, `kl_stem_pairs`, `kl_stem_template`, `add_kl_stem_braces`, `half_runs`, `kl_unit_runs`, `kl_fixture_sites`, `kl_unit_pinned_members`, `add_kl_fixture`, `add_kl_half_rigid`, `kl_formed_report` |
| `solve/klregister.rs` | `solve/klregister.py` | `KLRegisterTerm`, `KLPoseTerm`, `register_templates`, plus a local `kabsch` / `svd3` (no `nalgebra` in core) |
| `solve/bendbalance.rs` | `solve/bendbalance.py` | `bend_sites`, `BendBalanceTerm` with an analytic FD-exact gradient, `imbalances` |
| `solve/klformed.rs` | `solve/klformed.py` | `closed_loops`, `open_loops`, `unit_members`, `relax_units`, `formed_pose`, `retarget_welds`, `apply_formed_rest` |
| `solve/kllinker.rs` | `solve/kllinker.py` | `linker_steps`, `apply_linker` — **off** on the adopted path |
| `model/kl_diag.rs` | `model/kl_diag.py` | `kl_diagonal_edges`, `boost_kl_diagonals` — **off** on the adopted path |

New golden reference: `RNAtwine/porting/dump_kl_terms.py` →
`rnatwine-core/tests/refs/kl/*.json`. It records what the KL machinery
*constructs*, where `dump_reference.py` records what the model *prices*. A term
pricing the right physics on the wrong edge list can still land on a plausible
total, so the constructed arrays are the test and the energies corroborate.

Tests: **213** lib unit tests (51 in this track's modules), **7** KL parity tests
over all six fixtures. `cargo build --workspace` clean.

### Per-term energy parity — all six fixtures, all three geometries

Every residual is at machine epsilon. Full table:
`cargo run -p rnatwine-core --example kl_residuals` (writes `kl_residuals.tsv`).

| term | worst rel. residual over 18 (fixture, geometry) cells | worst grad-inf diff |
|---|---|---|
| `kl_register` | 4.7e-15 (excluding two exact-zero cells, below) | 1.1e-13 |
| `kl_pose` | 2.9e-15 | 0.0 |
| `bend_balance` | 5.8e-14 (excluding one exact-zero cell) | 4.8e-12 |

Three cells are **exact zeros in exact arithmetic** and are reported as relative
residuals of 5.7e-1, 7.3e-2 and 3.7e-2 above. They are not disagreements: the
absolute values are 1.03e-28 vs 4.48e-29 (`kl_register` at `origami_base` built),
1.59e-27 vs 1.47e-27 (`kl_register` at `3HT` built), and 4.04e-26 vs 4.19e-26
(`bend_balance` at `3HT` built). A term sitting at its own template's source
geometry has energy zero; both languages read the rounding noise of the
subtraction, ~1e-27, and their ratio is arbitrary. The parity test uses an
absolute floor there and a relative test everywhere else.

### Constructed-array parity — every builder, in pipeline order

Asserted **edge for edge**, with rest length and stiffness, against the Python
replay. Order is load-bearing: every builder deduplicates against edges already on
the model, so an earlier one suppresses part of a later one's block. Measured on
`origami_base`, `add_kl_fixture` lays 60 edges on a clean model but 52 in the
pipeline, and `add_kl_half_rigid` 44 against 42 — the difference is exactly the
overlap with `add_kl_stem_braces`.

| design | KLs | template source | tmpl | fixture sites | bulge | bulge_rest | kl_stem | kl_fixture | kl_half | flank rel. | reg | pose | bb |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| origami_base | 1 | closed KL 1, this design | 16 | 2 | 2 | 4 | 16 | 52 | 42 | 2/2 | 1 | 1 | 1 |
| origami_plus2 | 1 | KL 1, reference design | 16 | 2 | 2 | 4 | 0 | 60 | 42 | 2/2 | 1 | 1 | 1 |
| 3HT | 2 | closed KL 0_1, this design | 16 | 4 | 4 | 8 | 32 | 104 | 84 | 4/4 | 2 | 2 | 2 |
| 5HTA | 4 | KL 0_1, reference design | 16 | 8 | 8 | 16 | 64 | 208 | 168 | 8/8 | 4 | 4 | 4 |
| 6HBC_prog | 5 | KL 0_1, reference design | 16 | 10 | 10 | 20 | 75 | 260 | 210 | 10/10 | 5 | 5 | 5 |
| Nanopore_8H_bKL | 21 | closed KL 0_2, this design | 16 | 42 | 49 | 70 | 336 | 1078 | 805 | 35/35 | 21 | 21 | 21 |

All values match `dump_reference.py`'s `term_counters` on all six fixtures.
`origami_plus2`'s **0** stem braces is correct and not a porting gap: its single KL
is open, `kl_stem_template` finds no formed loop in the design to learn rest
lengths from, and the builder declines rather than bracing toward the splayed
as-built geometry (domain rule 3).

### 5HTA and 6HBC_prog: 0/4 and 0/5, and why

Reproduced from the Phase-0 relaxed coordinates. Gaps close; the register does
not, because the coarse template is underwound at 19.1 deg/bp against 28-30 in the
deposits.

| design | loop | gap (A) | twist error (deg) | formed (5 deg tol) |
|---|---|---|---|---|
| 5HTA | 0_1 | 10.032 | 17.161 | no |
| 5HTA | 0_2 | 10.031 | 17.158 | no |
| 5HTA | 0_3 | 10.032 | 17.095 | no |
| 5HTA | 0_4 | 10.032 | 17.153 | no |
| 6HBC_prog | 2 | 10.031 | 17.211 | no |
| 6HBC_prog | 3 | 10.031 | 17.315 | no |
| 6HBC_prog | 4 | 10.031 | 17.339 | no |
| 6HBC_prog | 5 | 10.031 | 17.276 | no |
| 6HBC_prog | **1** | **9.780** | **80.707** | no |

**Finding — 6HBC_prog is 4-in-band, not 5.** The brief describes these loops as
sitting at 17.1-17.3 deg, and 5HTA's four do. 6HBC_prog has five and only four are
in that band; loop **1** is the clasp, which starts 41.5 A open at built against
the body loops' 8.3, and it lands at 9.780 A gap / 80.707 deg. So "0/5 because
the template is underwound" is right for four of the five, and the fifth fails for
a different reason — it is the loop the solver had to **travel**, not merely
re-register. The parity test splits the two populations rather than widening the
band to cover both; a widened band would pass even if the four had failed to close.

### Nanopore_8H_bKL: 19/21, and the two that are not

| quantity | value |
|---|---|
| KLs in the model | 21 (7 recovered structurally; `dE == 0.0`) |
| `dE == 0.0` loops | 0_1, 0_4, 0_8, 0_11, 0_14, 0_17, 0_20 |
| open by geometry (max rung > 20 A) | 0_1, 0_4 — matches Phase 0's `open_loops` |
| formed at relaxed | **19/21** |
| not formed | 0_1 (gap 10.229 A, twist 68.806 deg), 0_4 (gap 10.273 A, twist 9.759 deg) |

The two unformed loops are exactly the two that were open at built, and both show
the documented partial-zip signature — first pairs at target, last splayed:

| loop | built rungs, A | max | mean |
|---|---|---|---|
| 0_1 | 14.79 10.66 10.63 14.73 19.82 24.18 | 24.18 | 15.80 |
| 0_4 | 12.09 9.83 12.04 16.62 21.17 24.63 | 24.63 | 16.06 |

Both means (15.80, 16.06) sit **below** the 20 A threshold while both maxima sit
above it. **Mean-based openness classification would call these two closed**, and
the KL cage would then brace them at their splayed as-built lengths. `max`, as the
domain rules require.

### Findings

**1. The 16 constraints encode strand REGISTER, not mirror chirality.** A
reflection is an isometry, so it preserves every pairwise distance and
`kl_template` — which measures nothing but distances — lifts an identical template
from a mirror image. No restraint set built from distances alone can forbid the
mirror. What the asymmetry does encode is the axial stagger between the two
strands: flipping its sign leaves every rung length unchanged (so a rungs-only set
is blind to it) and exactly **exchanges** the two diagonal families (so the full
template can tell the two registers apart). With zero stagger the two families
collapse onto each other and the template carries no register information at all.
Both facts are pinned by tests in `model/kissing_loop.rs`. This sharpens rather
than contradicts the domain rule — six rungs do leave twist a free mode — but the
word "handedness" should be read as "register".

**2. `KLPoseTerm`'s one-sided gradient is wrong on half A, not merely zero.** The
Python docstring records that the one-sided form puts zero force on the anchored
half and reads that as "it cannot pull the halves together". The stronger fact:
half A's coordinates *do* enter the energy, through the Kabsch fit that produces
`target_b`, and that fit is the argmin of the **half-A residual**, not of this
term's energy — so the envelope theorem does not apply and `dtarget_b/d(half A)`
cannot be dropped. Verified in Python on a synthetic loop: analytic **0** against a
central difference of **-7.77e8** on the first half-A coordinate. A minimiser using
the one-sided form descends a different function than the one it reports. The
adopted symmetric form has no Kabsch fit in its energy and is exact to 9.6e-10.
Reproduced as-is, with a test asserting the defect so a later "simplification" back
to the one-sided form is caught.

**3. `serde_json`'s default float parse is not correctly rounded, and it broke KL
parity.** Its fast path disagrees with Rust's own `str::parse` — and with Python —
on **6854 of 71553** decimal literals in the KL dumps, always by 1 ulp. One ulp is
harmless in a rest length and fatal in a unit vector: `acos` has infinite
derivative at an argument of 1, so a 1-ulp input error becomes `~sqrt(eps)` in the
output. It surfaced as a rung-0 twist of 8.5e-7 deg where the true value is exactly
0, propagating `twist_error` to 1e-10 — outside the parity tolerance. Fixed by
enabling the `float_roundtrip` feature, after which the coordinates parse
bit-identically to Python and the disagreement is zero. **Any track reading the
reference dumps needs this feature**; it is enabled in `rnatwine-core`'s
dev-dependencies with the measurement in a comment.

**4. `kl_geometry` uses plain arithmetic, not `geom::norm` / `geom::dot`.** Those
helpers use `mul_add` — a fused multiply-add, one rounding instead of two. More
accurate, and *not* what numpy computes: measured over 200000 random 3-vectors the
two norms differ on 29818 of them, worst relative difference 2.9e-16. Below any
tolerance that matters for a length, above what matters for an `acos` argument near
1. Local `norm_np` / `dist_np` helpers reproduce numpy's rounding in the twist
path only; the rest of the crate keeps the more accurate helpers.

**5. A single spring is critically damped by the row-sum step rule.** For a lone
edge each node's row sum is `k`, so `step = 1/(2k)` and one iteration removes the
entire length error — the pair lands on its rest length in one step from any
starting gap. This makes the one-edge case useless as a convergence test for
`relax_units`, and a capped run on it looks converged. Recorded as its own test;
the capped-run test uses a 20-neighbour hub, which genuinely iterates.

**6. Absolute floors, and where they are and are not used.** Four quantities here
are exact zeros in exact arithmetic — `twist_deg[0]` (a rung's angle to itself),
`kl_register`'s RMSD at its template's own source geometry, `kl_pose`'s deviation
likewise, and a symmetric seam's bend imbalance. Comparing those relatively tests
the noise floor, not the port. Each floor is set at the measured noise scale of its
quantity (1e-5 deg for a twist entry against an observed 1.7e-6; 1e-12 for an RMSD
and for an imbalance against observed ~2e-15 and ~2e-16), never at whatever made a
test pass, and every other quantity stays on a 1e-12 relative test. The reasoning
is in `eq_f_floor`'s doc comment in `tests/kl_parity.rs`.

### Decisions taken

1. **Own `kabsch` / `svd3` rather than a linear-algebra dependency.** Phase 0 ruled
   out `nalgebra` in core; a 3x3 SVD by Jacobi eigendecomposition of `AᵀA` is ~60
   lines. Rank-deficient input is handled by Gram-Schmidt completion of the zero
   columns — a cross product of the other two fails at rank 1, which is reachable
   (three nucleotides on a line) and would silently disable the reflection fix that
   stops the superposition mirroring a template.
2. **Test-only FD helper lives in `model/kissing_loop.rs`, not `solve/gradcheck.rs`.**
   That module belongs to the Elastic core track. The helper scales by the larger of
   the analytic and finite-difference magnitudes: scaling by the analytic magnitude
   alone lets an all-zero gradient score a perfect result, which is precisely
   finding 2's defect.
3. **`relax_units_with` exposes the iteration cap and tolerance.** Python hardcodes
   them at the call site. Parameterising lets the capped branch be tested without
   weakening `POSE_MAX_ITER`, whose 200000 must not drop below the measured 65563
   fixed point. Production callers use `relax_units`.
4. **The dump carries coordinates, the sibling reference, and the starting model
   arrays.** The perturbed geometries come from `numpy.random.default_rng(20260830)`,
   whose bit stream Rust cannot reproduce. The sibling reference is needed because
   `plus2`, `5HTA` and `6HBC_prog` have no formed loop of their own and both pose
   terms come out **empty** without it. The starting model arrays are needed because
   `correct_bulge_rest` retargets backbone steps — a base-pairs-only model gives 0
   corrections instead of 4 on `origami_base`.
5. **`kl_diag_scale` and `apply_linker` are ported but proven inactive.** Both are
   off on the adopted path. `kl_diagonal_edges` and `linker_steps` are ported
   specifically so a parity test can assert the edge populations they *would* touch
   are unmodified, rather than asserting nothing.

### Implications for Phase 2

- The solver will call these terms through the Elastic core track's `Term` trait,
  which writes into a caller-provided zeroed buffer. All four KL terms implement it;
  the accumulation order in `energy_gradient` is the core track's to fix, and it is
  what decides whether the *total* matches to 1e-10 rather than each term
  separately.
- `KLPoseTerm`'s one-sided form must stay unreachable from the adopted path. It is
  constructible (`symmetric: false`) and its gradient is wrong; a config surface
  that exposes it would let a user select a descent that does not match its own
  energy.
- `float_roundtrip` must stay enabled for any crate that parses the reference
  dumps, including the PDB-exporter and GUI tracks if they read fixtures.
- The `kl_formed` metric is a **twist-register** test at 5 deg, not a distance test.
  Reporting it alongside a gap is required (domain rule 8) precisely because
  5HTA/6HBC_prog close every gap and still read 0 formed.

---

## Phase 1 — Elastic core track

Owner of `solve/elastic.rs` (energy + gradient + `relax`), `solve/lbfgs.rs`,
`solve/neighbor.rs`, `solve/graph.rs`, `solve/gradcheck.rs`, `solve/contact.rs`,
and the new `solve/term.rs`.

### The term interface — the boundary the other two tracks build against

`solve/term.rs` defines one trait, `Term`:

```rust
fn name(&self) -> &'static str;                                    // Python slot name
fn energy_gradient(&mut self, pos: &Positions, grad: &mut [f64]) -> f64;
fn per_vertex_energy(&mut self, pos: &Positions, ev: &mut [f64]);  // default: nothing
fn box_clone(&self) -> Box<dyn Term>;
```

Four decisions in it, each forced by something measured rather than chosen for
taste:

1. **A term receives a ZEROED scratch buffer and writes its own gradient; the
   caller adds it in.** Python does `E += E_t; g += g_t` — one whole-array
   addition per term. A term accumulating directly into the shared buffer would
   instead fold its internal contributions into the running total one at a time,
   and floating-point addition is not associative, so the last bits differ. The
   reference dumper's own `TERM_SLOTS` comment makes the same point about
   itemisation order.
2. **Term order is fixed**, as `elastic::TERM_ORDER` — the adopted-path subset of
   Python's slot order, with the out-of-scope slots removed (they are `None` on
   this path, so dropping them removes no addition that happens). Same reason.
3. **`&mut self`**, because `contact` maintains a Verlet list and `capsule`
   caches eligibility groups; Python mutates `self` inside `energy_gradient`.
   The consequence is that the objective closure is `FnMut`, which the minimiser
   accepts. The invariant a stateful term must preserve is written into the
   trait docs: *a cache is an optimisation, never different physics* — which is
   what Python's `verify_cache` tests and what the port's version tests.
4. **`per_vertex_energy` defaults to contributing nothing.** Python splits only
   stretch, bending and the point contact term per vertex; every other term is
   absent from `e_vertex`. A term that added a split Python does not have would
   make the GUI's strain colouring disagree with the reference. Consequence,
   documented on `EnergyGradient::per_vertex`: once object terms attach, the
   split is **not** a partition of the total — it shows truss strain, not total
   strain.

`OptionalTerms` keeps nine **named** slots rather than a `Vec<Box<dyn Term>>`, so
"is the twist term on?" stays greppable against the Python field list.

### `ContactTerm` is unattachable, structurally

Decision 3 of the brief asked that the point contact term not be attachable to
the solved model, and that this be structural rather than a comment. Two things
make it so:

- `ContactTerm` does **not** implement `Term`.
- `OptionalTerms` has **no `contact` slot** — it was removed, not left empty.

So `model.terms.contact = Some(...)` does not exist to be written. The type stays
public and fully functional (`ContactTerm::energy_gradient` works, and the parity
test checks it against Python in both functional forms) for a future
bendable-route port or a clash diagnostic; it simply cannot enter the solved
energy. The inline `contact_gap`/`k_rep` path is a *different* mechanism, lives
inside Python's `energy_gradient`, and **is** ported — dormant on all six
fixtures (`contact_gap = None`), so it has no reference coverage either.

### The optimiser: hand-rolled, and what was measured

**Chosen: a hand-rolled port of `mainlb`'s control flow with a faithful
`dcsrch`/`dcstep` More-Thuente line search.** Unbounded — `relax` removes fixed
vertices from the variable vector rather than bounding them, so the driver needs
no bound handling to reproduce this path.

What was actually available to compare, which is less than the brief assumed:

| candidate | outcome |
|---|---|
| `lbfgsb` 0.1.1 (Fortran binding) | **could not be built.** No `gfortran` on this machine, and its dependency tree fails to unpack in this sandbox: `minimal-lexical-0.2.1/.gitmodules` cannot be written by the registry unpacker. Resolves in the index; that is all. |
| `argmin` 0.11.0 | fetches and builds. Generic L-BFGS + a choice of line searches (`morethuente.rs`, `hagerzhang.rs`, `backtracking.rs`). |
| `lbfgs` 0.3.0 | fetches; 327 lines, no bounds, no SciPy-compatible exit taxonomy. |
| hand-rolled | chosen. |

Since the Fortran-faithful option was unavailable, the comparison was made
**inside** this driver instead, which measures the same thing more cleanly: a
generic L-BFGS is the same two-loop recursion with a different step rule, so
`Options::line_search` switches between the Fortran's More-Thuente and a generic
Armijo backtracking search with everything else held fixed. Subset model, adopted
options, `maxiter` capped at 60000 so the two large fixtures finish:

| fixture | python E | More-Thuente | backtracking | MT rel | BT rel |
|---|---|---|---|---|---|
| origami_base | 48.014550 | 48.014550 | 48.014550 | 1.4e-12 | 4.5e-13 |
| origami_plus2 | 48.014698 | 48.014698 | 48.014698 | 1.6e-13 | 1.0e-12 |
| 3HT | 96.043912 | 96.043912 | 96.043912 | 1.3e-12 | 4.7e-12 |
| 5HTA | 3038.382789 | 3038.383624 | 3038.383607 | 2.8e-7 | 2.7e-7 |
| 6HBC_prog | 3917.623667 | 3917.623778 | 3917.623699 | 2.8e-8 | 8.2e-9 |
| Nanopore_8H_bKL | 1137.135849 | **1137.236822** | 1137.646371 | **8.9e-5** | 4.5e-4 |

On the three small fixtures both reach the reference minimum to 1e-12 and the
choice does not matter. On the nanopore — the one that matters, and the one that
runs to the cap — More-Thuente is **5x closer** in energy and its final gradient
norm is 4.7e-2 against backtracking's 1.3e-1. That is the expected direction:
Armijo enforces no curvature condition, so the correction pairs it feeds the
memory are of lower quality and the limited-memory Hessian is worse. Backtracking
is kept as a measurement instrument only; its enum variant says so.

**What is NOT bit-faithful, stated plainly.** The search direction. `mainlb`
computes it as `cauchy` (generalised Cauchy point) then `subsm` (subspace
minimisation) over the compact representation `B = theta*I - W M W'`. With no
bounds, every breakpoint in `cauchy` is at infinity, the free set is everything,
and `subsm` returns exactly `d = -H g` for the same limited-memory matrix — which
is what the two-loop recursion computes. The two are an **algebraic identity**
but not bit-identical, so over thousands of iterations the iterates diverge.
Porting `cauchy`/`subsm` would not fix that (it would move the difference, not
remove it) without also reproducing the Fortran's exact operation order.

### Measured parity — energy and gradient

Subset model (every optional term detached, so `energy_gradient` is exactly
stretch + bend), against `porting/reference_core/`, at all three geometries.
Reproduce with `cargo run --release -p rnatwine-core --example parity_report`.

| fixture | geometry | python E | E rel | \|g\|inf rel | \|g\|2 rel | grad max |
|---|---|---|---|---|---|---|
| origami_base | built | 7.080480e1 | 2.0e-16 | 1.1e-14 | 2.9e-15 | 8.9e-14 |
| origami_base | 0.020 nm | 2.676319e3 | 1.7e-16 | 1.5e-16 | 1.2e-16 | 1.9e-15 |
| origami_base | 0.100 nm | 8.068748e4 | 7.2e-16 | 2.4e-16 | 4.7e-16 | 4.0e-16 |
| origami_plus2 | built | 5.547389e5 | 2.1e-16 | 0 | 0 | 2.8e-16 |
| origami_plus2 | 0.020 nm | 5.677276e5 | 8.2e-16 | 2.2e-16 | 1.4e-16 | 3.3e-16 |
| origami_plus2 | 0.100 nm | 5.995390e5 | 3.9e-16 | 0 | 0 | 4.2e-16 |
| 3HT | built | 1.416130e2 | 0 | 1.3e-14 | 3.7e-15 | 1.1e-13 |
| 3HT | 0.020 nm | 6.965900e3 | 2.6e-16 | 1.1e-15 | 2.2e-16 | 1.2e-15 |
| 3HT | 0.100 nm | 1.276392e5 | 1.1e-16 | 1.8e-16 | 7.1e-16 | 4.5e-16 |
| 5HTA | built | 3.162869e4 | 1.2e-16 | 4.2e-16 | 5.5e-16 | 2.1e-15 |
| 5HTA | 0.020 nm | 4.442292e4 | 1.2e-15 | 1.6e-16 | 8.0e-16 | 1.4e-15 |
| 5HTA | 0.100 nm | 3.248310e5 | 5.4e-16 | 0 | 1.6e-16 | 3.9e-16 |
| 6HBC_prog | built | 2.361481e6 | 2.0e-16 | 0 | 1.3e-16 | 1.3e-16 |
| 6HBC_prog | 0.020 nm | 2.370983e6 | 1.6e-15 | 1.3e-16 | 6.6e-16 | 3.8e-16 |
| 6HBC_prog | 0.100 nm | 2.623380e6 | 5.3e-16 | 0 | 6.2e-16 | 3.2e-16 |
| Nanopore_8H_bKL | built | 1.061861e5 | 1.4e-16 | 0 | 7.8e-16 | 2.1e-15 |
| Nanopore_8H_bKL | 0.020 nm | 1.635640e5 | 3.6e-16 | 0 | 2.9e-16 | 1.7e-15 |
| Nanopore_8H_bKL | 0.100 nm | 1.641878e6 | 9.9e-16 | 2.4e-16 | 9.2e-16 | 1.5e-15 |

Worst energy residual **1.6e-15**, worst gradient residual **1.1e-13** (scaled by
the gradient's own infinity norm) — six to seven orders inside the 1e-9 the brief
asked for, and at the level where the remaining difference is summation order over
534-7000 edges rather than physics. The per-vertex split and the per-edge-class
stretch decomposition agree to 1e-12 as well.

The port's own finite-difference residual (analytic against a central difference
of the Rust energy, 60 probes, `eps = 1e-6`) spans **9.3e-18 to 2.1e-9** across
the eighteen geometries, largest on the nanopore at 0.10 nm where `|g|inf` reaches
1.2e5 — a central difference cannot resolve better at that magnitude.

### Measured parity — the optimiser

Same subset model, adopted options (`gtol=1e-10`, `ftol=1e-16`, `maxcor=30`,
`maxiter=400000`):

| fixture | python E | rust E | rel | py iter | rs iter | python label | rust label |
|---|---|---|---|---|---|---|---|
| origami_base | 48.014550 | 48.014550 | 1.4e-12 | 7873 | 7874 | converged | converged |
| origami_plus2 | 48.014698 | 48.014698 | 1.6e-13 | 14339 | 14763 | converged | **abnormal** |
| 3HT | 96.043912 | 96.043912 | 1.3e-12 | 14061 | 13760 | converged | converged |
| 5HTA | 3038.382789 | 3038.382794 | 1.8e-9 | 400000 | 339982 | iteration_cap | **converged** |
| 6HBC_prog | 3917.623667 | 3917.623667 | 4.7e-12 | 90650 | 99429 | converged | converged |
| Nanopore_8H_bKL | 1137.135849 | 1137.201389 | 5.8e-5 | 400000 | 400000 | iteration_cap | iteration_cap |

**Energies agree to 1e-12 on four fixtures and 5.8e-5 on the nanopore.** The
nanopore case is the expected consequence of the direction-computation
difference above: both runs hit the 400000 cap, so neither is at a minimum, and
two different walks stopped at two different points of the same basin after
400000 steps. Its gradient ratio is 5.2e-8, so the structure is relaxed by the
measure that survives the comparison — but this is a **capped** run and, per the
repo's own discipline, must not be described as converged.

**Two label divergences, reported as findings rather than smoothed over:**

1. **`origami_plus2`: python `converged`, rust `abnormal`.** The energies agree
   to 1.6e-13 — the same minimum — but the exits differ. Rust's line search fails
   at the minimum with an empty correction memory (`mainlb` label 666); SciPy's
   satisfies `dcsrch`'s `xtol` test one step earlier and reports the
   relative-reduction convergence. `Termination::classify`'s stationary-gradient
   reclassification did **not** rescue it because the final `|g|inf` is 1.066e-4,
   just above `STATIONARY_GRAD_TOL = 1e-4`. Note this is the *subset* model, and
   the FULL-model reference for this fixture is itself `abnormal` — so the
   divergence is on a model configuration that no reference number depends on.
   Left as-is: nudging the tolerance to catch this one case is exactly the
   "loosen a tolerance over an unexplained mismatch" the brief forbids, and 1e-4
   is derived from 34 recorded solves.
2. **`5HTA`: python `iteration_cap` at 400000, rust `converged` at 339982.** Rust
   reached the relative-reduction test 60018 iterations early, at
   3038.382794 against Python's 3038.382789 — **higher** by 1.8e-9 relative, not
   lower. So the divergence runs in the unflattering direction: Rust's `ftol` test
   fired while Python was still making (very small) downhill progress toward the
   cap, and Rust stopped at a marginally worse point while reporting the *stronger*
   label. Both the label and the direction matter here: `converged` asserts a
   gradient-converged minimum, and this run's `|g|inf` is 2.8e-3. Not acted on —
   the `ftol` value is Python's own (1e-16, from the adopted options) and the test
   is `mainlb`'s, so the difference is the iterate path, not a threshold to
   retune.

Both are properties of the iterate path, not of the energy function, and both are
expected to move when the full term set attaches in Phase 2 (the terms change the
landscape and therefore the path). Re-measure then rather than acting on them now.

### Neighbour search: uniform grid, not `kiddo`

A uniform grid of cell size `r`, keyed sparsely. The reasoning is specific to this
workload, not general:

- The query is always `query_pairs(r)` — **fixed radius**, never k-nearest. A
  k-d tree's advantage is pruning a search whose extent is unknown in advance;
  here it is known before the structure is built, which reduces the query to 27
  cell visits with no descent and no backtracking.
- The points are a nucleic-acid backbone: dense, compact, near-uniform. Measured
  occupancy on a 0.7 nm-step chain queried at 0.42 nm is max 2, mean < 1.5 per
  cell (asserted in the module's tests, not assumed).
- The structure is rebuilt every call anyway — `solve/capsule.py` re-trees once
  per energy evaluation, 515 times in a 500-iteration run — so build cost
  dominates and a counting-sort build beats a tree build.
- It avoids pulling a transitive dependency tree into a crate that has one
  dependency.

**A measured divergence, recorded because it could surface later.**
`cKDTree.query_pairs(r, output_type="ndarray")` returns pairs in the tree's own
traversal order, which is **not sorted** — on `origami_base` at 0.62 nm its first
pairs are `(24,25), (21,22), (25,26), ...`. `pairs_within` returns them sorted.
Verified set-equal on that fixture (185 pairs, all `i < j`), so no pair is gained
or lost; only the order differs, which can affect the last bits of a sum over
pairs. Measured reach on the adopted path: **nil** — `ContactTerm` is out of the
solved energy, the inline path is dormant, and `origami_base` has zero
non-excluded pairs within the 0.42 nm onset at built, so both orders sum to
exactly 0. **Phase 2 watch item:** `solve/capsule.py` IS in scope and re-trees per
evaluation. If capsule parity misses at the last-bit level, pair order is the
first thing to suspect. Reproducing scipy's order means reproducing `cKDTree`'s
build heuristics, which was judged a worse trade than recording this.

The Verlet behaviour of `solve/contact.py` is preserved rather than
rebuilt-per-call: `VerletList` lists to `gap + skin` and reuses until the
**per-vertex** displacement norm exceeds `skin/2`. Per-vertex, not
per-coordinate — a per-coordinate test under-reports by up to sqrt(3) and could
reuse a stale list.

### Connected components: SciPy's label numbering, matched

Union-find with union-by-size and path compression, then **a relabelling pass by
minimum vertex** — which is SciPy's convention and not what a union-find gives on
its own (its root is whichever the union heuristic left on top, and numbering by
first-seen root walks the edge list rather than the vertex list). Dumped from
SciPy on five synthetic graphs including one built to separate the two
conventions (`two_blocks_reversed`, whose edges link 3-4 before 0-1); the parity
test asserts the exact label vectors. `solve/junction.py`'s call site is measured
at 0 calls on the adopted path, so there is no design-level number to match —
what is ported is the convention, because downstream code indexes by label.

### The force-capped stretch branch

Harmonic within `±max_dev`, LINEAR beyond, matched in value **and** slope so the
force saturates at `k_edge * max_dev`. The `np.where` hazard Python's own comment
warns about (both branches evaluated, so `inf` arithmetic on an uncapped edge
yields NaN) cannot arise here: `MaxDev::get` returns `Option<f64>` per edge and
the loop is a `match`, so there is no infinity to do arithmetic on. The failure
mode is unreachable rather than avoided.

**Zero reference coverage** — no fixture has a `max_dev` array — so four synthetic
cases were dumped from Python for it (`porting/dump_elastic_core.py::capped_cases`):
uncapped, scalar cap, per-edge caps **with `inf` entries**, and a deviation
exactly at the knee. All four agree to 1e-12 on energy, gradient and per-vertex
split. The C1 property is additionally asserted directly (value and slope across
the knee to 1e-7, and constant force beyond it) rather than only through a finite
difference, since a central difference across a curvature discontinuity carries an
irreducible `O(k*eps/2)` truncation error and would mask a real slope mismatch.

### The supplementary reference dumper

`porting/dump_elastic_core.py` + `porting/export_elastic_refs.py` are new, and
exist because **the existing references cannot verify this track's work**:
`porting/reference/`'s `geom.<label>.grad` is the sum over every attached term, so
comparing a stretch+bend-only port against it would fail by the size of the other
seven terms. The new dumper re-runs the same six fixtures at the same three
geometries with every optional slot detached, and additionally dumps:

- the `per_vertex` split (untested by the main dump);
- an optimiser reference taken on the **term-free** model, so a minimiser
  disagreement cannot be confused with a term disagreement — which the
  full-model fold cannot distinguish;
- the four synthetic force-capped cases;
- `ContactTerm` in both functional forms with its Verlet rebuild counts;
- SciPy's `connected_components` labels on five synthetic graphs;
- nine L-BFGS-B probe objectives run through SciPy at the adopted options.

`export_elastic_refs.py` flattens both dumps to JSON, because `rnatwine-core`
already has `serde_json` as a dev-dependency and adding an `.npz` (zip-of-`.npy`)
reader would be a second parser to keep correct for no scientific gain. Arrays are
written **flat row-major**, matching `geom::Positions`, so the Rust side does no
reshaping — a transposed comparison is the kind of error that produces
plausible-looking near-agreement.

The Python-side subset dump reproduces the full dump's `stretch` and `bend`
itemisation exactly on every fixture, which is what licenses using it as a target.

### Decisions taken

1. **Hand-rolled L-BFGS-B**, with the Fortran-crate option unavailable and the
   generic-crate alternative measured to be worse on the fixture that matters
   (above).
2. **`ContactTerm` made unattachable by removing the slot and not implementing
   the trait**, rather than by documenting the exclusion.
3. **Uniform grid over `kiddo`**, on the workload argument above; occupancy
   asserted in tests rather than claimed.
4. **`connected_components` relabels by minimum vertex** to match SciPy, and the
   divergence a naive union-find would introduce is dumped from SciPy as a test
   rather than reasoned about.
5. **Sorted pair order accepted as a divergence from `cKDTree`**, measured
   set-equal, with the Phase 2 watch item recorded.
6. **A new supplementary reference set was generated** rather than testing against
   the full-model dumps this track cannot yet reproduce.
7. **`gradcheck::Tolerance` encodes the measured curl residuals and flags a
   residual that is 100x too SMALL as well as one too large** — because a
   suspiciously small residual is the signature of curl having been "improved"
   into an analytic axis-tracking gradient, which would change the descent path.
8. **`check_gradient`'s displacement does not reproduce numpy's RNG.** A Rust port
   cannot match `default_rng(seed).normal` bit-for-bit without reimplementing
   PCG64 and the Ziggurat sampler. So `check_gradient` is for *testing a term*,
   and every comparison against a Python number instead reads coordinates from the
   reference `.npz` and probes there. That split is why `gradient_probe` exists
   separately.
9. **Three of my own test expectations were wrong and were corrected against
   SciPy, not by loosening them.** A synthetic uphill objective was expected to
   exit `abnormal`; SciPy shows it exits `converged` at one iteration, and the
   Rust already agreed with SciPy. A linear objective was expected to converge;
   SciPy shows it exhausts its evaluation budget. A contact-gradient sign was
   expected positive; the quantity is `dE/dx`, not the force. All three are now
   asserted against dumped SciPy runs (`lbfgs_probes.json`), and the corrected
   tests say what the earlier expectation was and why it was wrong.

### Phase 2 implications

- **The three `#[ignore]`d full-model tests in `tests/elastic_parity.rs` are
  written and waiting.** Turn them on by replacing the `full_model` stub with a
  builder that routes through `build_case` + `build_solve_model`. Everything else
  in them is already correct, including the tolerance structure. Run
  `cargo test -- --ignored` to see what is outstanding.
- **Re-measure both label divergences** (`origami_plus2` abnormal-vs-converged,
  `5HTA` converged-vs-capped) once the full term set attaches. They are properties
  of the iterate path, and the terms change the landscape.
- **Pair order is a watch item for `capsule` parity** (above).
- `contact_gap`/`k_rep` and the force-capped branch remain **untested by any
  fixture** and will stay that way; they are covered synthetically only.
- The per-vertex split stops being a partition of the total the moment an object
  term attaches. Anything in the GUI that assumes `sum(per_vertex) == energy` must
  be written knowing that.


---

## Phase 1 — Structural terms track

Twelve modules: everything that makes a duplex behave like a duplex, plus the only
steric term in the adopted solved energy.

| Rust | from Python | tests | on the adopted path? |
|---|---|---|---|
| `solve/junction.rs` | `solve/junction.py` | 11 unit + 3 parity | yes — `add_coaxial_restraints` and the crossover enumeration three other terms build on |
| `solve/twist.rs` | `solve/twist.py` | 9 unit + 3 parity | yes |
| `solve/capsule.rs` | `solve/capsule.py` | 13 unit + 4 parity | yes — the ONLY steric term in the solved energy |
| `solve/crossover.rs` | `solve/crossover.py` | 10 unit + 8 parity | yes, two instances (`crossover` and `kl_coax`) |
| `solve/curl.rs` | `solve/curl.py` | 10 unit + 4 parity | yes |
| `solve/propeller.rs` | `solve/propeller.py` | 8 unit + 2 parity | yes |
| `solve/chirality.rs` | `solve/chirality.py` | 8 unit | **no** — attaches to the returned `BendableModel` only (decision 3) |
| `model/stacking.rs` | `model/stacking.py` | 8 unit + 1 parity | partly — `add_seam_braces` only; the struts belong to `stack_constraints` |
| `model/helixfit.rs` | `model/helixfit.py` | 7 unit | **no** — 0 calls; ported for the PDB exporter |
| `model/aform.rs` | `model/aform.py`, `data/aform_params.py` | 8 unit | **no** — 0 calls; ported for the PDB exporter |
| `model/bending.rs` | `model/bending.py` | 9 unit | **no** — 0 calls; ported for the viewer |
| `model/reference.rs` | `model/reference.py` | 6 unit | constants only |
| `linalg.rs` (new) | `numpy.linalg` calls | 7 unit | supporting |
| `solve/termcheck.rs` (new) | the per-term `check_gradient` functions | 3 unit | supporting |

Unit counts are `#[test]` counts in each file (117 across this track's files; the
277-test lib total includes the other tracks'). The parity column attributes each of
`structural_parity.rs`'s 25 tests to the module it exercises — the crossover row covers
both `CrossoverAngle` instances plus the band-accounting test, since they are one type.

`cargo test -p rnatwine-core --lib` — 277 pass. `--test structural_parity` — 25 pass
across all six fixtures.

### The curl gradient reproduction — the headline requirement

`CurlTerm`'s gradient is a **frozen-axis finite difference**: the axis is fitted once
per call, then held fixed while 25 batched energy evaluations (1 + 4 flank slots x 3
coords x 2 signs, `h = 1e-5`) difference the energy. It is therefore the exact
derivative of the frozen energy and only an approximation of the refitting `energy()`.

Reproduced exactly, and measured three ways per geometry
(`dump_structural.py::curl_residual`, then re-measured in Rust in
`curls_gradient_residual_reproduces_pythons_frozen_axis_approximation`):

| geometry | frozen (scaled) | refitting, all touched | refitting, flanks only |
|---|---|---|---|
| built | 6.2e-11 | 6.0e-11 | 6.0e-11 |
| perturbed 0.020 nm | 2.2e-12 | **1.7139e-3** | 5.6e-4 |
| perturbed 0.100 nm | 5.1e-12 | **7.5606e-2** | 2.4e-2 |

(origami_base; the nanopore's all-touched figures are 1.0e-12 / 9.3e-4 / 9.6e-2.)

Two things to note:

1. **The all-touched refitting column reproduces the contract's full-model gradient
   residuals** — 1.7e-3 at 0.02 nm and 7.6e-2 at 0.10 nm, the same numbers
   `ADOPTED_TERMS.md` reports for the whole model. That identity is the evidence that
   curl's approximation is the *entire* residual rather than merely its largest
   contributor. Confirmed, as the brief asked: the residual **matches** Python's and
   is not smaller. A smaller one would mean an analytic axis-tracking gradient had
   been written, which is more correct and follows a different descent path.
2. **The probe must walk every touched coordinate, not just the flanks.** The gradient
   differences only the flank slots, so it assigns *exactly zero* to an axis-only
   nucleotide whose displacement does move the refitted axis and therefore the energy.
   Flanks-only understates by up to 3.2x (0.0239 against 0.0756). The probe is
   deterministic — sorted touched list, fixed stride — so Rust reproduces it without
   numpy's PCG64 stream.

`PropellerTerm` uses the same batched finite difference, and is reproduced the same
way — but with **no frozen-axis subtlety**: its axis is fixed at construction, so the
finite difference and the analytic derivative of its own energy agree to truncation
error. `the_gradient_matches_a_central_difference_of_its_own_energy` asserts that,
which is what distinguishes the two terms' gradient stories.

### The chirality sign decision

`solve/chirality.py` carries a warning that a bad reference silently poisons the term,
with a measured case: on the nanopore export the `dE` annotation marks the open,
partially-zipped loop `0_1` as though it were closed, and taking `V_ref` from its
splayed step gave `+0.2106` while all 95 base-pair steps of that design's 19 genuinely
formed KLs read `-0.197`. The term then fought every correct KL — 2626 of 2630 pN*nm
of chirality energy sat in the **closed** loops, the solve converged after barely
moving (RMSD 0.003 nm), and no `k_rep` mattered because this term dominated.

Two decisions, both reproducing the intent rather than the letter:

1. **Openness is a caller-supplied geometric predicate, not an annotation lookup.**
   `ChiralityTerm::for_loops` takes `is_open: &[bool]`, so the type system cannot be
   handed the `dE`-derived answer. Python calls `loop.open_by_geometry(P)` internally;
   making it a parameter means the domain rule is enforced at the boundary.
2. **The sign check is an `Err`, not a warning.** Python raises `ValueError`, and
   downgrading that is what let the original failure through. `for_loops` fails when
   more than half the built steps sit at the opposite sign to their reference.

`ChiralityTerm` reports its slot name as `chirality_bendable_only`, matching the
reference dumps, so a term accidentally summed into the solved energy shows up in a
per-term breakdown rather than silently.

### Findings — two corrections to the task brief, both from measurement

1. **The nanopore's crossover term is NOT empty.** The brief states its crossover and
   band terms are empty by the reproduced `CROSSOVER_THRESHOLD_OXU` defect (decision
   2). Two independent mechanisms are being conflated. That defect removes every
   `crossov`-class **edge** (0 of 5709 on the nanopore, as decision 2 says), but
   `CrossoverAngle` does not read edge classes — it enumerates geometrically through
   `find_junctions`, and finds **7 accepted records carrying 401.13 kT** at the built
   geometry, plus several rejected by the antiparallel-arms test. Both facts are true
   at once. Pinned in
   `the_nanopore_has_crossover_ANGLE_records_despite_zero_crossover_EDGES` so the
   wording cannot drift back.

2. **`propeller.MIN_STACK_BP` is 6, not 8.** The three crossover-derived terms carry
   three different floors: propeller 6, `curl.MIN_AXIS_BP` 8,
   `crossover.MIN_STACK_BP` 8. Carrying 8 into propeller drops every record on a 7-bp
   stack — 2 records instead of Python's 4 on `origami_base`, because two of its four
   crossovers involve a 7-bp segment. Asserted in
   `this_terms_stack_floor_is_six_not_the_eight_the_other_two_use`.

Two more worth recording:

3. **The nanopore's `kl_coax` built energy is one saturated loop, not fifteen.** It is
   141.733 kT, within 1e-6 relative of the term's own cap
   (3.4 kcal/mol * 6.9477 * `kl_coaxial_scale` 6.0 = 141.73308), which invites reading
   it as "everything is capped". Per-record measurement: **one** record contributes
   141.7 (fully saturated), the other fourteen contribute 0 to 2.4e-5 each. The
   ceiling for 15 records is 15 * cap = 2126 kT. So the design has a single badly
   misaligned loop and fourteen essentially correct ones, and the total lands beside
   the cap by arithmetic coincidence. The consequence matters for Phase 2: a saturated
   restraint exerts almost **no force**, so the loop most needing alignment is the one
   this term pushes least.

5. **The crossover band is stored in RADIANS, and it is what decides which fixtures
   are strained at built.** `CrossoverAngle` is the one term deliberately non-zero at
   the built geometry, yet it is exactly 0 on three of the six fixtures — not because
   the term is inactive but because the flat-bottomed band
   (`NATURAL_BEND_LO/HI_DEG` = 8.2 to 33.6 deg, stored as 0.1431 to 0.5864 **rad**)
   admits their built bends for free. Reading those two numbers as degrees is the
   obvious mistake and makes every fixture look out of band.

   | fixture | built bends (deg) | vs band | E built |
   |---|---|---|---|
   | origami_base | 13.48, 13.48 | both inside | 0.0 |
   | 3HT | 2.11, 2.11 | both **below** lo | 96.6189 |
   | 5HTA | 56.19 | **above** hi | 185.7350 |
   | 6HBC_prog | 22.33 | inside | 0.0 |
   | Nanopore_8H_bKL | 17.11, 69.65, 69.65, 19.92, 34.23, 37.54, 34.23 | **2 in, 5 out** | 401.1291 |

   The nanopore's total is dominated by the two 69.65 deg records at 188.97 kT each;
   the three remaining out-of-band ones (34.23, 37.54, 34.23) sit just past `hi` and
   contribute 0.59, 22.00 and 0.59.

   So 3HT is strained because its crossovers are **too straight** (2.1 deg against a
   natural 8.2-33.6), and 5HTA because one is too kinked. Both are real strain, and
   both would be invisible under a single-angle rest at 24.1 deg — a value no fixture
   sits at. `the_crossover_band_explains_which_fixtures_are_strained_at_built` rebuilds
   each total from the band rule and checks it against the dumped energy, so the band,
   the saturating cap and the record set are all verified against one number.

4. **`reference_angles` is never supplied on the adopted path.** Domain rule 7 says
   junction rest angles must come from an undeformed sibling, never from one design
   (`stack_axis` bias reaches 12 deg against real deviations of 0.7-4.1 deg).
   `pipeline.py` calls `find_junctions` with `reference_angles = None` at **all four
   call sites**, so crossover and linker rests fall back to the built angle and
   coaxial ones to the ideal 0 or pi. That is what the references were produced with
   and what this port reproduces; `junction_reference` is implemented and tested
   because the rule is real, not because the adopted path exercises it.

### Corrections made after review

Recorded because each was a real defect in this track's output, not a difference of
opinion, and the mechanism that caught each one is worth knowing:

1. **`coaxial_struts` was wrong** and was rewritten. The first version connected the
   two facing terminal base pairs with two edges. Python links the last `n_bp` pairs of
   one stack to the first `n_bp` of its partner with **three** edges per step (both
   rails plus one cross-diagonal), then deduplicates and sorts. Caught by a reviewer
   noting the Python body had never actually been read — the two `sed` ranges used
   while porting stopped at its signature and resumed after it. Now verified against
   Python directly (`coaxial_struts_match_python_on_every_fixture`): 30 edges on
   `origami_base` from 5 coaxial junctions, 48 on 3HT from 8, with the leading edge
   list and rest lengths pinned. The function is off the adopted path, which is
   presumably why no dump covers it; that is a reason to test it explicitly, not to
   trust it.

2. **Parity constants must be extracted, not transcribed.** `PY_STACK_AXIS_7/11` were
   first typed from numpy's default 8-digit repr and diverged at the 8th significant
   digit. The 1e-15 assertion caught it immediately; the values were re-extracted with
   `repr` and cross-checked against `float.hex`, and the provenance block in
   `junction.rs` now says so. Same class of error, same fix, in
   `bending::bend_weights`' 1.2449366217018123.

3. **Doc/data drift in five places**, all corrected: a citation to a test name that had
   not been written yet; a `~1e-12` tolerance summary that predated raising `n_ulp` to
   32 (the bound is 5.6e-11 at a coaxial junction); "three orders" for a
   finite-difference gap measured at ~1.6 orders; a truncated measurement range
   (`9.86` for `9.86-9.94 A`); and a mislabelled derivation of the auxiliary 11.28
   curl:propeller ratio. Two quantitative claims about
   `CROSSOVER_SPAN_NM_BY_GAP`'s median and mean were also wrong and are now pinned by
   assertions, so a doc comment quoting them cannot drift from the table again.

4. **`ChiralityTerm`'s diagnostic median** used the upper-middle element on an even
   count where `np.median` averages the two central values. It appears only in an error
   message on a rarely-taken path — but that message's job is telling the next reader
   which loop is at fault, so a wrong number there is worse than no number.

The pattern across all of these: **every one was caught by a tight assertion or by
someone checking a claim against its cited source, and none by inspection of the prose.**
Keeping tolerances at the conditioning limit rather than at a comfortable margin is what
made items 1 and 2 immediate rather than latent.

### Deviations from Python, and why

- **`linalg.rs` is new, and no matrix crate was added.** The structural terms need the
  right singular vectors of an `(m, 3)` matrix, the rotation axis of a `3x3` rotation,
  a reflection-free Kabsch fit and a vector-to-vector rotation. Writing them keeps the
  *sign and ordering conventions* — where parity against `numpy.linalg` actually lives
  — visible and testable. `svd_right` uses one-sided Jacobi rather than forming
  `A^T A`, which avoids squaring the condition number; that matters for `curl`, where
  the answer is the *smallest* singular direction of a set of second differences.
  `rotation_axis` reads the axis from the skew part rather than calling an
  eigensolver, and agrees with numpy's `eig` route to the last couple of bits.

- **`solve/termcheck.rs` is new** rather than reusing `solve/gradcheck.rs` (the
  Elastic core track's file, which checks the *full* model). A per-term probe must be
  restricted to the coordinates that term touches: an untouched coordinate has zero
  analytic gradient and zero finite difference, and `max(|fd|, |analytic|, floor)` in
  the denominator then reports a *perfect* ratio, diluting the maximum and hiding a
  real error elsewhere.

- **`ChiralityTerm::for_loops` errors are `Error::Inconsistent`.** Python raises bare
  `ValueError`. `error.rs` belongs to the Elastic core track, so rather than edit
  another track's file the closest existing variant is reused. If that track adds a
  general `Invalid`, these two cases should move to it — a wrong-handedness reference
  is a *caller* error, not an internal inconsistency.

- **A local `UnionFind` in `junction.rs`,** because `solve/graph.rs` was still a stub
  when this track landed `domain_groups`. It is marked for deletion: two callers, both
  needing only `union`/`find`, so the swap is mechanical.

- **`stack_constraints`, `calibrate`, `bend_batch*`/`bend_vector_jac`, and the
  full-atom residue placement in `aform.py` are deliberately not ported.** Each has
  zero calls on the adopted path and a consumer in another track (viewer, staged
  route, PDB exporter). Named in the module docs rather than stubbed, so the next
  reader knows they were considered rather than missed.

### Parity values that are NOT ideal values — do not "fix" these

Five tests assert numbers that look wrong and are correct. Each reproduces a
documented instrumental bias, and a port that returned the *ideal* value would be more
accurate and still a parity failure, because every rest geometry downstream is set
from these functions' output.

| what | ideal | Python, and this port |
|---|---|---|
| `junction::stack_axis` on an ideal duplex | `+z` exactly | 4.47 deg off at 11 bp, 7.59 deg at 7 bp |
| `stacking::stack_rise` per step | 0.281 nm uniform | 0.256-0.305, mean 0.27803490188353486 |
| `stacking::fraying` on an unfrayed stack | 0.0 | +0.027799511081757 nm |
| `bending::bend_weights` anisotropy at `min_frac = 0.20` | 5:1 | 4.918985947228996 |
| `crossover` at an exactly collinear rest | 0.0 | 1.2349718267623545e-9 |

The first three all trace to the same cause — `stack_axis`'s screw fit is tilted, so
projecting a spiral onto it gives a periodically varying step. The consequence worth
carrying forward: **`fraying` should be read as a relative measure across designs, not
against an absolute threshold**, since ~0.028 nm of it is instrumental. The fourth is
sampling: at 11 bp/turn the 32.727 deg/step grid never lands on the cosine's minimum.
The fifth is the cosine clamp at `1 - 1e-12`, which keeps the `1/sin` gradient factor
finite; a port clamping at exactly 1.0 gives 0 here and NaN in the gradient.

Full-precision constants in these tests were extracted with `repr(float(v))` and
cross-checked against `float.hex(v)`. **Do not copy them from a printed numpy array** —
numpy's default repr shows 8 significant digits, and a constant transcribed from one
diverges at the 8th digit. That mistake was made and caught here by the 1e-15
tolerance, which is the argument for keeping such tolerances tight.

### Tolerance decisions, each set from a measurement

- **Junction angles are compared on `acos` conditioning, not a relative tolerance.**
  `d(acos)/dx = -1/sin(theta)`, and a coaxial junction sits near collinear where
  `sin(theta)` is tiny — so a last-bit difference in the dot product becomes a large
  *relative* difference in the angle while remaining the closest possible agreement.
  On `origami_base` junction (0, 1): `dot = 0.999999999166`, so one ulp of `dot` is
  2.7e-12 of angle, which is exactly what the two codebases differ by. The bound is
  `n_ulp = 32`, from a measurement: the worst axis-component disagreement across all
  six fixtures and every stack is 4.2e-15 (~19 ulps of a unit vector), and the worst
  junction angle is equivalent to 19.9 ulps of `dot`. The axis precision is asserted
  directly (`1e-14`), so the conditioning argument's input is not left implicit.

- **`capsule`'s finite-difference residual is non-monotone in `h`, so the test sweeps
  it.** Measured on identical fixtures, Rust against Python: 9.6233e-1 / 9.6233e-1 at
  `h = 1e-5`, 3.4759e-6 / 3.4759e-6 at 1e-7, 2.7640e-5 / 2.6590e-5 at 1e-8. The two
  ill-conditioned ends agree to 4-5 digits and are the informative ones — `h = 1e-5`
  moves the closest-approach point across a **clamp boundary** in `seg_seg`, and
  `h = 1e-8` is floating-point cancellation (error that *grows* as `h` shrinks). The
  well-conditioned midpoint at 1e-6 is a pure last-bit noise floor whose exact value
  depends on summation order, so it is asserted only as *being* a noise floor.

- **Curl and propeller gradients use a mixed absolute/relative criterion.** At the
  built geometry both terms rest exactly, so their entire gradient is the finite
  difference's own noise floor (Python measures 1.9e-8 to 3.6e-8 inf-norm for curl,
  ~4e-9 for propeller). Dividing one noise floor by another measures rounding and
  reports 1.0 when both are legitimately near zero. Away from rest the relative bound
  (1e-6) is what binds.

### Reference dumps added

`RNAtwine/porting/dump_structural.py` (new, alongside `dump_reference.py`, importing
it for flag resolution, the fixture list and the perturbation parameters — never
restating a literal). Output: `porting/reference_structural/*.json`, copied into
`rnatwine-core/tests/refs/structural/`.

It adds what the main dump does not: **every structural term's own gradient** as a
full `(N, 3)` array per geometry, and **the constructed geometry** each term derives
(junction classification and stack axes, capsule chains/pairs/groups/smoothing
triplets, crossover centroid groups, twist steps, curl and propeller records, the
coaxial-chain enumeration the capsule pair count depends on, and the chirality term
built as `pipeline` builds it and labelled `chirality_bendable_only`). The main dump
records per-term *energies*, which is a weak test: a term can price the right total
from the wrong records, and a wrong gradient shows up in the full-model residual mixed
with every other term's.

Regenerate with:

```bash
cd RNAtwine && OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_structural.py --all
```

### Watch items for Phase 2

- **Saturated restraints exert no force.** Both `CrossoverAngle` instances saturate
  exponentially at `cap_kcal`, and the nanopore's worst KL is fully saturated at
  built. A solver that expects the largest energy contributor to also be the largest
  force will mis-schedule its stages.
- **`CrossoverAngle` is not zero at built** — by design, since an origami forces its
  crossovers parallel. 96.62 of 3HT's 238.23 kT and 401.13 of the nanopore's
  131684.47 come from it. Any "energy should start near zero" sanity check will fire
  falsely.
- **Curl's frozen-axis gradient is not conservative.** It is the exact derivative of a
  *different* function from the one `energy()` returns, so a line search that assumes
  `g . d < 0` implies descent in `energy()` can stall. This is the whole 7.6e-2
  full-model residual at 0.10 nm.
- **`k_diagonal_bend` and `k_stack_scale` are applied by value-matching**, not by
  rebuild (`ADOPTED_TERMS.md` sec 3.13). The Elastic core track owns the edge arrays;
  this track's `seam_braces` takes `k_brace = max(existing k_edge)` by default, so it
  must run **after** any rescale or it will pick up the pre-rescale maximum.
- **Three axis routines, four counting `reference::smoothed_axis`,** all giving
  different answers on the same stack. Each term was calibrated against its own;
  unifying them would silently recalibrate whichever terms lost theirs.
  `the_stack_axis_here_is_a_different_routine_from_the_other_two` pins this.

---

## Phase 2 — Analysis track

Owner of `analysis/report.rs`, `analysis/helixfit.rs`, `analysis/ab.rs`,
`analysis/lm.rs` (new), `io/write_config.rs`, `tests/analysis_parity.rs`, and the
`lm_measure` / `metric_table` / `write_relaxed` / `bent_probe` examples.

### What was ported

| Python | Rust | Notes |
|---|---|---|
| `analysis/report.py::check`, `RelaxationReport` | `analysis::report::{check, RelaxationReport}` | four metrics + per-KL detail |
| `kabsch_align`, `principal_frame` | same names | one shared rotation core |
| `clashes`, `stack_rise_change` | same names, `+ Clash` | per-pair / per-stack detail retained |
| `local_rotations`, `domain_chirality`, `kl_antiparallel` | same names | |
| `hit_iteration_cap`, `termination` | same names | front end onto `Termination::classify` |
| `write_configuration` | `io::write_config::{write_configuration, render_configuration, render_configuration_from_str}` | |
| `analysis/helixfit.py` (whole module) | `analysis::helixfit` | asset embedded |
| `model/helixfit.py::calibrate` | `analysis::helixfit::calibrate` | see §"where calibrate lives" |
| `scipy.optimize.least_squares` | `analysis::lm::least_squares` | see §"the LM choice" |
| `analysis/ab.py::_oop` | `analysis::ab::out_of_plane` | `ab_run` deliberately not ported |

### Measured parity — all six fixtures, both geometries

`cargo run --release -p rnatwine-core --example metric_table`. **Every integer
count is exact; the worst RMSD disagreement over 12 rows is 1.25e-15**, nine
orders inside the brief's 1e-6.

| design | KL rust/py | clash rust/py | RMSD rust | RMSD py | \|Δ\| | stacks rust/py |
|---|---|---|---|---|---|---|
| origami_base | 1/1 = 1/1 | 0 = 0 | 0.006752324 | 0.006752324 | 6.3e-17 | 0/8 = 0/8 |
| origami_plus2 | 1/1 = 1/1 | 0 = 0 | 1.112028944 | 1.112028944 | 2.2e-16 | 0/8 = 0/8 |
| 3HT | 2/2 = 2/2 | 0 = 0 | 0.119471397 | 0.119471397 | 1.1e-15 | 0/16 = 0/16 |
| 5HTA | 0/4 = 0/4 | 0 = 0 | 0.539161673 | 0.539161673 | 8.9e-16 | 1/26 = 1/26 |
| 6HBC_prog | 0/5 = 0/5 | 1 = 1 | 0.828893373 | 0.828893373 | 4.4e-16 | 2/32 = 2/32 |
| Nanopore_8H_bKL | 19/21 = 19/21 | 9 = 9 | 0.424962911 | 0.424962911 | 2.2e-16 | 11/125 = 11/125 |

The built geometry agrees identically (RMSD 0 by construction, worst 1.25e-15;
clash counts 1, 0, 2, 0, 0, 22 all exact). **No integer count disagrees anywhere.**
Beyond the aggregates, the tests also assert the full per-stack rise vector, the
whole clash list pair-for-pair, per-loop gap / twist error / formed / was_closed,
and `kl_antiparallel` per loop — so a count that ever moves by one will name the
stack or the nucleotide pair responsible instead of just incrementing.

### Findings

**1. `apply_bend`'s output depends on the SVD's arbitrary axis sign — 24.13 A.**

`model::bending::apply_bend` with `axis = None` takes the leading right singular
vector of the centred cloud. That vector's sign is arbitrary (LAPACK and this
port's Jacobi SVD resolve it independently), and the bend is **not symmetric under
flipping it**: measured in Python, the same call with `+ax` and `-ax` differs by
**24.131828702484327 A** on the padded 10-mer the reference dump uses. The sign
selects which end the centreline integrates from and which face `phase0_deg`
picks; it changes the structure, it is not a convention.

Python survives this only because it always receives numpy's choice. Measured
across 9 sequences x 4 twist values (36 cases), numpy's leading singular vector is
**always aligned with strand A's 5'->3' direction**, margin 17.5 to 64.8 A — nowhere
near a flip. `analysis::helixfit::oriented_bend_axis` therefore imposes that rule
explicitly and passes the axis in, which reproduces every Python result AND makes
the answer independent of the SVD underneath. Pinned by
`the_bend_axis_is_oriented_explicitly_because_the_bend_is_not_sign_symmetric`,
which asserts the 24.1318 A figure itself.

*This is a latent hazard for the Structural track's callers too.* Every
`apply_bend(.., None, ..)` call site inherits the same sign dependence. It has not
bitten them because their fixtures are checked against Python dumps produced by
numpy — but a different LAPACK build could flip it. Not changed here (their file,
their ownership); flagged for Phase 3.

**2. `u_k = H v_k / sigma_k` is unusable for a small-neighbourhood Kabsch.**

`linalg::rigid_align` recovers `U` from `H v_k / |H v_k|`, which is correct when
`H` is well conditioned. `local_rotations` fits over 3-5 nucleotides, and a short
arc of a helix is nearly planar, so `sigma_3 / sigma_1` hits the noise floor;
normalising that noise leaves `U` non-orthonormal and the "rotation" is not one.
Measured on a 12-nt helical probe: **1.3e-13** worst deviation from the exact
rotation against numpy's 1.4e-15, and on an exactly collinear neighbourhood it
degrades to **0.13** (0.99952 where the true entry is 0.86603).
`report::kabsch_rotation` instead takes `U` from the SVD of `Hᵀ` and pairs the
signs via `u_kᵀ H v_k > 0`; both factors are then orthonormal by construction and
the port matches numpy at ~1e-15. All three Kabsch call sites in this track share
that one core, so the fix cannot be present in one and missing from another.

**3. `principal_frame`'s axis signs do not match numpy, and it does not matter.**

Same singular-vector ambiguity, but here it reaches the output. Unlike the Kabsch
case the signs do not cancel, so the two implementations agree only up to a
per-axis flip — a reflection about a principal plane. `principal_frame` is a
**viewing transform**; no metric in `check` reads it. Documented on the function,
and the parity test resolves each axis' sign from its largest-magnitude entry
before comparing (agreement then < 1e-9). A caller needing a reproducible sign
must fix one itself.

**4. `calibrate`'s `min_bp` default is 11, not 8.** Transcribed wrongly on a first
pass at the dumper; it now reads the value out of the signature with `inspect`
rather than restating it, and the parity test asserts `min_bp == 11`.

### Decisions

**Where `calibrate` lives.** In `analysis::helixfit`, not `model::helixfit`. That
module is the Structural track's and its own docs name `calibrate`'s least-squares
refinement as deliberately not ported. Its five parameters, `ideal_duplex` and
`segment_coords` are used unchanged; only the optimiser wrapper is new, and it
belongs with the track that owns the optimiser.

**The Levenberg-Marquardt choice — hand-rolled, measured.** The brief allowed the
`levenberg-marquardt` crate or an equivalent. The crate (0.15.0) resolves and
builds here and is a faithful MINPACK `lmder` port, but its `LeastSquaresProblem`
trait is stated in `nalgebra` types: `cargo tree` on a probe crate shows
**`nalgebra` 0.34.2 plus 14 transitive crates** against `rnatwine-core`'s current
one runtime dependency. Phase 0 ruled `nalgebra` out of core; adding it back for a
5-parameter fit that runs once per design would reverse that for the crate's
smallest consumer.

The measurement, from `cargo run --release -p rnatwine-core --example lm_measure`
on the real `calibrate(origami_base)` problem (396 residual entries) against
SciPy's `least_squares(xtol=1e-14, ftol=1e-14)`:

| | value |
|---|---|
| worst parameter disagreement | **1.436e-11** relative |
| per-parameter | 9.8e-12 `r_bb`, 9.7e-12 `delta`, 8.5e-12 `rise`, 3.9e-12 `twist_deg`, 1.4e-11 `stagger` |
| pooled RMSD | 4.049329333641e-7 nm vs SciPy's 4.049329332444e-7 nm — **2.957e-10** relative |
| iterations / evaluations | 3 / 18, exit `Gtol` |
| new runtime deps | **0** |

The two solvers take different paths (SciPy `trf` trust region vs Marquardt-damped
Gauss-Newton) and stop at different points of the same basin; the RMSD agreeing to
3e-10 is the statement that it is the same basin. The convergence tests are
SciPy's (`ftol` on relative cost reduction, `xtol` on relative step norm) at
SciPy's tolerances, so "equivalent tolerance" is a property of the code.

**`ab_run` not ported.** It is a multiprocessing batch driver — process pool,
directory layout, an optional viewer import. Its one documented hazard (module
globals set by `setup` not reaching worker processes, which "silently produced
three identical rows in a radius sweep") has no Rust equivalent. Zero fixtures
exercise it. `out_of_plane` and the row shape (`AbRow`) are ported, because the
row shape is what fixes that a comparison reports all four metrics.

**Per-loop detail is a `Vec<KlDetail>`, not four parallel maps.** Python returns
`kl_distance_ang`, `kl_twist_error_deg`, `kl_formed`, `kl_was_closed` as four
`Dict[str, ...]`. Four parallel maps can disagree about which keys exist; one
record per loop cannot. Map accessors (`kl_formed_map()` etc.) give the Python
shape back for callers that want it. Insertion order is preserved — a `BTreeMap`
would sort `"0_10"` between `"0_1"` and `"0_2"`.

### Asset placement — for the Phase 3 PDB track

**`RNA_lib.pdb` is embedded ONCE, at `rnatwine-core/assets/RNA_lib.pdb`**, reached
by `include_str!` from `analysis/helixfit.rs` as `RNA_LIB_PDB` and parsed by
`load_rnalib()`. The Python `pyproject.toml` records why it is embedded rather
than read: a missing `package-data` entry made the wheel install and import
cleanly and then raise `FileNotFoundError` on the first `build_duplex()` call,
invisible from a source checkout. `include_str!` makes that unreproducible — the
asset is in the binary or the build fails.

**Phase 3 should re-export `load_rnalib` rather than embedding a second copy.**
The larger `RNA_lib_full.pdb` (788 KB) is NOT embedded; if the PDB exporter needs
it, put it in the same `assets/` directory so both live in one place.

### Watch items for Phase 3

- **Finding 1 above is not confined to this track.** Any `apply_bend(.., None, ..)`
  is sign-dependent. Prefer an explicitly oriented axis at every call site.
- **`analysis_parity.rs` builds its `RelaxationCase` from the reference dump**, not
  from `build_case`, so it does not block on the Solve-pipeline track. When
  `build_case` lands, re-run the same assertions against a real case: the dump
  carries `pos_built`, `edges`, `edge_class`, `pairs`, `segments` and the KL pair
  lists precisely so both routes can be checked against one target.
- **The `.dat` round trip is verified in BOTH directions.**
  `analysis_parity.rs::a_relaxed_structure_round_trips_through_the_dat_format` is
  the in-crate half; the cross-codebase half is
  `cargo run --release -p rnatwine-core --example write_relaxed -- <dir>` followed
  by `PYTHONPATH=src python porting/check_rust_dat.py <dir>`, which reads the
  Rust-written files with the **Python** reader. All six pass: worst coordinate
  4.26e-7 nm, orientation vectors unit to 8e-13 and perpendicular to 1.2e-12,
  header and box lines byte-identical to the template. That 4.26e-7 nm is exactly
  half the `%.6f` oxDNA-unit step (1e-6 oU x 0.8518 nm/oU = 8.518e-7 nm), i.e. the
  format's own worst rounding error — the writer is exact and the residual is
  quantisation. Note this makes the 1e-6 nm assertion bound only ~2.3x the worst
  possible rounding, not the order of magnitude a first pass of the comment
  claimed; it is a tight bound.
- **`a3` is deliberately re-orthogonalised on write** and therefore does NOT come
  back bit-identical: it moves by however far the template's own frame was off
  perpendicular (measured 3.794e-4 on `origami_base.dat`). A test asserting
  round-trip equality on `a3` is asserting that the re-orthogonalisation does
  nothing. Assert the guarantee instead — unit and perpendicular.

### Reference regeneration

```
cd RNAtwine
OMP_NUM_THREADS=1 PYTHONPATH=src python porting/dump_report.py --all
cp porting/reference_report/*.json ../rnatwine-rs/rnatwine-core/tests/refs/report/
```

`dump_report.py` reads `porting/reference/*.{json,npz}` for the relaxed
coordinates rather than re-folding, asserts its rebuilt `pos_built` against that
npz bit-for-bit, and cross-checks its own aggregate metrics against the existing
dump before writing — so the two reference sets cannot describe different
structures.

---

## Phase 2 — Solve pipeline track

Case construction, the adopted model assembly, the TOML config, the rigid
prestage and the end-to-end fold. **The three formerly `#[ignore]`d full-model
parity tests in `tests/elastic_parity.rs` all pass.** Precisely: two run in the
default suite (`20 passed; 0 failed; 1 ignored`, 210.8 s) and the third —
`full_model_fold_reaches_the_reference_energy_and_metrics`, which performs six
full folds — keeps an `#[ignore]` attribute as a SLOW gate, not as a stub, and
passes under `cargo test --release -- --ignored` (`1 passed`, 7.4 s). Both
figures re-measured 2026-08-31 after a reviewer flagged the original wording as
implying no `#[ignore]` attribute remained anywhere in the file.

### What was ported

| Rust | from Python | notes |
|---|---|---|
| `model/build.rs` (extended) | `io/elastic_build.py::build_elastic`, `model/build.py::build_case`, `correct_crossover_rest` | Phase 0 left the container; the builders land here |
| `pipeline.rs` | `pipeline.py::build_solve_model` (41 in-scope flags), `_seam_segments`, `_unformed_kl_pairs`, `_open_kl_pairs`, `fold(route="plain")` | `AssemblyState` replaces Python's `model._x` attributes |
| `config.rs` | `config.py` + the `configs/adopted.toml` schema | same TOML schema; out-of-scope flags are hard errors |
| `solve/rigid.rs` | `solve/rigid.py` | `helix_segments` is on the adopted path; the rest is the staged route |
| `solve/coaxstack.rs` (new) | `solve/coaxstack.py` | needed for real: `CapsuleContact` groups by coaxial chain |

`examples/case_probe.rs` reports construction parity; `examples/fold_report.rs`
reports the end-to-end table. Both are reporters, not assertions — "passed at
1e-3" hides whether the real agreement is 1e-3 or 1e-16.

### Construction parity — exact on all six fixtures

All **17 term counters** the Python dump records (`_n_seam`, `_n_bulge`,
`_n_bulge_rest`, `_n_crossover_rest`, `_n_kl_stem`, `_n_kl_fixture`,
`_n_kl_flank_released`, `_n_kl_half`, `_n_kl_half_flank_released`,
`_n_k_diag_bend`, `_n_k_stack`, `_n_klreg`, `_n_klpose`, `_n_bend_balance`,
`_n_curl`, `_n_propeller`, `_n_twist`) match exactly, as do the total edge
count, the capsule pair count after same-chain exclusion, the segment and KL
counts, the open-loop key set, and the `template_source` string verbatim.

Pinned by `model_assembly_reproduces_pythons_term_counters_on_every_fixture` and
`build_case_reproduces_pythons_case_level_record`.

### Energy and gradient parity

Built-geometry energy, all six fixtures, full adopted model:

| design | E built rust | E built python | rel |
|---|---|---|---|
| origami_base | 70.818421327 | 70.818421327 | 2.0e-16 |
| origami_plus2 | 577345.966735 | 577345.966735 | 4.0e-16 |
| 3HT | 238.231834761 | 238.231834761 | **0** |
| 5HTA | 31816.478466 | 31816.478466 | 1.1e-16 |
| 6HBC_prog | 2382163.760802 | 2382163.760802 | 2.0e-16 |
| Nanopore_8H_bKL | 131684.465865 | 131684.465865 | **0** |

`full_model_energy_matches_python_at_all_three_geometries` and
`full_model_gradient_matches_python_within_curls_frozen_axis_residual` both pass
at 1e-9 across six fixtures x three geometries, including the itemised per-term
split — a term pricing the right total from the wrong records would fail there.

### End-to-end fold — the headline table

`fold(route="plain")`, `--release`, rust / python:

| design | E conv rust | E conv python | rel | term rust | term python | KL | clash | RMSD nm | stacks | iters |
|---|---|---|---|---|---|---|---|---|---|---|
| origami_base | 48.015943 | 48.015943 | 6.9e-10 | converged | converged | 1/1 | 0/0 | 0.006743 / 0.006752 | 0/0 | 2861 / 3015 |
| origami_plus2 | 48.189811 | 48.185538 | 8.9e-5 | **converged** | **abnormal** | 1/1 | 0/0 | 1.106942 / 1.112029 | 0/0 | 18986 / 18642 |
| 3HT | 96.101070 | 96.099771 | 1.4e-5 | converged | converged | 2/2 | 0/0 | 0.119393 / 0.119471 | 0/0 | 5120 / 6148 |
| 5HTA | 3289.988723 | 3290.327601 | 1.0e-4 | converged | converged | 0/4 | 0/0 | 0.546115 / 0.539162 | 1/1 | 22916 / 10037 |
| 6HBC_prog | 4571.573056 | 4572.977841 | 3.1e-4 | converged | converged | 0/5 | 1/1 | 0.916181 / 0.828893 | **1/2** | 6609 / 5043 |
| Nanopore_8H_bKL | 3055.513644 | 3051.793036 | 1.2e-3 | **converged** | **abnormal** | 19/21 | 9/9 | 0.420067 / 0.424963 | **8/11** | 1544 / 1395 |

**KL-formed and hard-clash counts match exactly on every fixture**, including
the two legitimately-0/N designs and the nanopore's 19/21 and 9 clashes.

### The two label divergences — status: PERSISTED, and BOTH CHANGED DIRECTION

Phase 1 measured these on the SUBSET model. With the full term set attached both
still exist and both have flipped:

* **origami_plus2.** Phase 1 subset: python `converged` @14339, rust `abnormal`
  @14763. Phase 2 full: python `abnormal` @18642, **rust `converged`** @18986.
  The divergence reversed. Same basin either way — energies agree to 8.9e-5 and
  RMSD to 0.005 nm. Rust's line search now satisfies `dcsrch`'s `xtol` test where
  SciPy's fails with empty correction memory; on the subset it was the reverse.
* **Nanopore_8H_bKL.** Phase 1 subset: BOTH hit the 400000 cap at
  1137.201389 / 1137.135849, so neither was at a minimum and per repo discipline
  neither could be reported as converged. Phase 2 full: **neither comes near the
  cap** — 1544 iterations against 1395 — and the labels are rust `converged`
  against python `abnormal`. The capped-run caveat no longer applies to this
  fixture. Rust's energy is HIGHER by 3.72 (1.2e-3 relative), the unflattering
  direction, and this is reported as such.
* **5HTA.** Phase 1 subset: python `iteration_cap` @400000, rust `converged`
  @339982 with rust's energy HIGHER by 1.8e-9. Phase 2 full: **both converge**,
  labels agree, and rust's energy is now 0.34 LOWER (1.0e-4). This divergence is
  RESOLVED — it was an artefact of the subset model's much flatter landscape.

None of the three is a physics disagreement: the built energies agree to 1e-16,
every construction counter matches, and the models are byte-identical in
structure. They are path properties of two L-BFGS-B implementations, which is why
the brief said to judge on energy and metrics rather than coordinates.

### Two designs settle at different points of one basin — a finding

**6HBC_prog** is the widest metric gap in the set: Rust reaches an energy 1.40
LOWER but sits 0.087 nm FURTHER from the built structure (0.9162 against 0.8289)
with one fewer disturbed stack (1 against 2). Lower energy with a larger
displacement means the two implementations stopped at genuinely different points,
not at the same point by different routes. This is the fixture whose clasp loop
had to TRAVEL rather than merely re-register (gap 9.780 A / twist 80.707 deg
against its four body loops' 10.031 A / 17.2-17.3 deg), so its basin is the
shallowest here.

**Nanopore_8H_bKL** shows the same pattern more mildly: 8 disturbed stacks
against 11, energy higher by 3.72. Recorded, not smoothed over.

### Decisions taken, with the measurement behind each

1. **Seam braces run BEFORE both rescales**, matching Python. This port first
   ran them AFTER, reasoning that `k_brace = max(existing k_edge)` wants the
   post-rescale maximum. **That reasoning was wrong and measurement caught it**:
   `_n_k_stack` came out short by exactly `_n_seam` on every fixture with seam
   braces (5HTA 414 vs 426 with `_n_seam` 12; nanopore 2182 vs 2185 with 3; the
   four fixtures with `_n_seam` 0 matched either way). The braces default to
   `K_STACK`, and the `k_stack_scale` block is *meant* to catch them — running
   after left every brace 30x too stiff. The Phase 1 handover note that seam
   braces "MUST run AFTER any rescale" is **incorrect for the adopted path** and
   is corrected here.
2. **Bulge rungs are built at the unscaled `K_STACK`**, which is Python's
   `k_rung` default. Building them at `K_STACK * k_stack_scale` put `_n_k_stack`
   at 152 against 154 on origami_base — exactly the two bulge rungs, invisible to
   the selector. A bulge rung is a base pair and must not be softer than one.
3. **`Flags::default()` is NOT the adopted physics.** It is mechanisms 1 and 2 of
   ADOPTED_TERMS §1 (the two signature defaults composed); the config is the
   third. `Flags::adopted()` applies `adopted.toml`'s `[flags]`, and the
   difference is material: without it `_n_kl_fixture` is 60 against 52 on
   origami_base (`kl_release_flank`) and `_n_k_diag_bend` is 0 against 72
   (`k_diagonal_bend`). Pinned by
   `the_shipped_adopted_toml_parses_to_the_adopted_flags`, which reads the real
   file and asserts it equals the in-crate copy.
4. **An out-of-scope flag in a config is a hard error**, in both directions —
   `dovetail_braces = false` is refused as firmly as `= true`. A config naming the
   flag was written against a codebase that HAS the term; accepting the
   false-valued form would make the two schemas quietly asymmetric. All 48
   out-of-scope names are rejected by name, pinned by
   `every_out_of_scope_flag_is_rejected_by_name`.
5. **`[constants]` entries are verified, not applied.** Python's
   `apply_constants` rebinds module attributes AND the function defaults that
   captured them; Rust reads constants at the use site, so a runtime rebind is
   impossible. A matching value passes; a differing one is refused by name rather
   than silently ignored. `adopted.toml`'s only constant
   (`solve.curl.MIN_AXIS_BP = 8`) already equals the code value, so the section is
   a no-op there — exactly as Python's own report records.
6. **`AssemblyState` is a caller-owned parameter, not a field.** Python hangs
   `model._coaxial_added` / `model._n_seam` on the model with `try/except
   AttributeError` around every write. The elastic model belongs to the Elastic
   core track and this track must not widen its struct; passing the record in also
   means a caller cannot silently re-assemble onto a fresh record and
   double-restrain. Idempotence is pinned by `the_model_assembly_is_idempotent`.
7. **`build_solve_model` returns nothing.** Python returns a `BendableModel` that
   the plain route does not relax. Returning `()` makes the ADOPTED_TERMS §1.2
   finding structural rather than documentary — there is no return value to relax
   by mistake.
8. **`fold_plain` has no `route` parameter.** `multistart` was removed upstream
   and the perturbed-start route is not approved; with no parameter there is
   nothing to get wrong. `cx_ramp` (Python's plain-route staging hook, default
   `None`) is likewise absent.
9. **`merge_incomplete` / `pair_incomplete` is NOT ported, and a half-declared
   pseudoknot entry is a hard error.** No fixture in the parity set has one (all
   six report 0), and Python's merge is a key-arithmetic proposal with a
   reachability check. Refusing loudly beats a silent partial build.
10. **`relax_rigid` derives `ok` from the minimiser's exit**, not from
    `isfinite(E)` as `solve.elastic.relax` does. The two Python entry points
    genuinely differ; the difference is preserved with a comment rather than
    unified.

### Reproduced Python behaviour that looks wrong and is not

* **`helix_segments`' partner map is one-directional.** Python builds
  `dict(pairs)`, i.e. `i -> j` only. The run-start test `partner.get(i-1) == j+1`
  therefore asks "is `(i-1, j+1)` in the pair LIST", not "are those two
  nucleotides paired". A symmetric map would additionally match a pair recorded in
  the other orientation and merge runs Python keeps separate. Pinned by
  `a_run_start_is_decided_by_the_one_directional_partner_map`.
* **`correct_crossover_rest` retargets ZERO steps on all six fixtures.** Their
  crossovers sit inside the observed range; the branch has synthetic coverage
  only, matching `_n_crossover_rest = 0` in every dump.
* **`so3_exp`'s small-angle branch is not orthogonal to machine precision.** It is
  the second-order truncation `I + K + K²/2`, verbatim from Python. Normalising it
  would be a different function.

### Watch items for Phase 3

* **`k_rep` reaches the solved energy only through the capsule term.** ADOPTED_TERMS
  §1.1 records that `fold`'s 6000.0 beats `build_solve_model`'s `None`, and the
  point term it also feeds is not on `case.model`. So the flag that reads like a
  point-repulsion knob is in fact the capsule cylinder stiffness on this path.
* **The rigid prestage has no fixture coverage.** `RigidModel` / `build_rigid` /
  `relax_rigid` are ported with unit tests (including a finite-difference check of
  the reduced gradient) but no adopted fixture exercises them — only
  `helix_segments` is on the path. Treat their numerics as unvalidated against
  Python.
* **`unformed_bridges` and the `coax_steps` boundary enumeration are ported but
  unused.** Their only callers are out-of-scope flags. They have no parity test.
* **The chain enumeration is now computed, not read from the dump.**
  `tests/structural_parity.rs` still takes `coax_chains` from the dump with a
  comment saying to switch when `coaxstack` lands. It has landed; the capsule pair
  count now agrees on all six fixtures with chains computed in Rust, which is
  indirect evidence the enumeration is right. A direct `coax_chains` parity test
  against `structural/*.json`'s `coax` block is the obvious next assertion.
* **Two fixtures still carry `#[allow(clippy::too_many_lines)]`** on `build_case`
  and `build_solve_model`. Both mirror a long Python function block for block, and
  splitting them would break the correspondence a reviewer needs.

---

# Phase 3 — PDB export track (`rnatwine-pdb`)

Ported `io/pdb.py` (2351 lines) plus the `model/aform.py` duplex generator and
the `data/residues.py` tables. The crate is **5296 LOC of source + 1201 LOC of
tests, 50 tests, zero failures**, and the whole workspace builds clean.

## Modules

`residues` (embedded libraries + readers), `duplex` (A-form generator), `la`
(Rodrigues, sphere intersection, the improper `_rotation_between`), `powell`
(SciPy Powell port), `place` (stacks, hairpins, linkers, short runs, base-ring
swap, loop-outs), `kl` (rigid KL units, A:A bulges, whole-body refit), `repair`
(closure, crossover linkage, `backbone_defects`, `rigid_groups`), `seq`
(sequence resolution + numpy PCG64), `write` (the PDB writer), `export` (the
driver, `export` / `export_pdb`).

Dependencies added: **none at runtime**. `serde`/`serde_json` are dev-only, with
`float_roundtrip` on as Phase 1 requires.

## The headline table — all six fixtures, both coordinate sources

`cargo test --release -p rnatwine-pdb --test export_parity`. Every column is
Rust/Python, and **every one of them matches exactly**:

| design | nt | source | atoms | in-tolerance | median | defects |
|---|---|---|---|---|---|---|
| origami_base | 194 | built | 4119/4119 | 0.9793/0.9793 | 1.600/1.600 | 4/4 |
| origami_base | 194 | relaxed | 4119/4119 | 0.9793/0.9793 | 1.600/1.600 | 4/4 |
| origami_plus2 | 198 | built | 4208/4208 | 0.9492/0.9492 | 1.600/1.600 | 10/10 |
| origami_plus2 | 198 | relaxed | 4208/4208 | 0.9797/0.9797 | 1.600/1.600 | 4/4 |
| 3HT | 262 | built | 5585/5585 | 0.9693/0.9693 | 1.600/1.600 | 8/8 |
| 3HT | 262 | relaxed | 5585/5585 | 0.9693/0.9693 | 1.600/1.600 | 8/8 |
| 5HTA | 544 | built | 11587/11587 | 0.9705/0.9705 | 1.600/1.600 | 16/16 |
| 5HTA | 544 | relaxed | 11587/11587 | 0.9558/0.9558 | 1.600/1.600 | 24/24 |
| 6HBC_prog | 720 | built | 15337/15337 | 0.9638/0.9638 | 1.600/1.600 | 26/26 |
| 6HBC_prog | 720 | relaxed | 15337/15337 | 0.9652/0.9652 | 1.600/1.600 | 25/25 |
| Nanopore_8H_bKL | 2573 | built | 54866/54866 | 0.9848/0.9848 | 1.600/1.600 | 39/39 |
| Nanopore_8H_bKL | 2573 | relaxed | 54866/54866 | 0.9821/0.9821 | 1.600/1.600 | 46/46 |

Zero atoms present in one implementation and absent from the other, on any of
the twelve exports. The in-tolerance fraction and the defect count are asserted
**exactly** (`1e-12`), not to a tolerance: they are counts.

### On the brief's "97.1% on 6HBC"

**That number could not be reproduced, and the reason is not a port defect.**
The 97.1/94.7 figure in `io/pdb.py:1368` refers to design **`6HBC`**, whose
files are NOT in this checkout — `Pyfurnace_revised/` contains `6HBC_prog` only.
What was measured instead, on `6HBC_prog`, from BOTH implementations:

* `kl_relax_ends` off: in-tolerance **0.9638**, 26 defects (Rust == Python)
* `kl_relax_ends` on: in-tolerance **0.9416**, 42 defects (Rust == Python)

So the retraction is confirmed in direction and magnitude — the flag costs 2.2
percentage points here against upstream's 2.4 on `6HBC` — on a different design.
`tests/export_parity.rs` asserts the flag still degrades the metric, so a future
change cannot quietly make the retraction look unnecessary.

## Coordinate parity — the divergence, fully attributed

Per-atom coordinates do **not** match to round-off, and the reason was chased to
the end rather than absorbed into a tolerance. Median deviation is **0.000 A on
four of six designs** (0.070 on 3HT, 0.007 on 5HTA); the atoms that differ are
1.3% of origami_base up to 38.7% of 3HT.

`tests/export_parity.rs::coordinate_divergence_is_confined_to_grid_ties_and_the_repair_passes`
exports each fixture under BOTH bend-axis signs and scores every atom against
Python under each, charging each differing atom to exactly ONE mechanism in
priority order. Result: **0 unexplained atoms on all twelve exports**.

**The bend-grid-tie bucket is EMPTY on all twelve.** That is the sharpest part of
the result and it was not obvious before the buckets were split: on a piece where
the grid choice is a near-tie, one of the two signs picks Python's grid point and
reproduces its coordinates exactly, so best-of-two already resolves it. (An
earlier version of this test summed all three buckets into one counter printed as
"grid-tie pieces" — reporting KL-body and repair atoms under a label that did not
describe them. Split, and the per-mechanism counts are now printed separately so
one population cannot grow behind another's label.)

Measured per-mechanism, worst across the twelve exports:

| export | bend-grid tie | KL-refit body | repair-mobile | unexplained |
|---|---|---|---|---|
| origami_base built / relaxed | 0 / 0 | 0 / 0 | 14 / 14 | 0 / 0 |
| origami_plus2 built / relaxed | 0 / 0 | 0 / 0 | 31 / 34 | 0 / 0 |
| 3HT built / relaxed | 0 / 0 | 0 / 0 | 18 / 19 | 0 / 0 |
| 5HTA built / relaxed | 0 / 0 | 388 / 388 | 66 / 62 | 0 / 0 |
| 6HBC_prog built / relaxed | 0 / 0 | **387 / 0** | 158 / 133 | 0 / 0 |
| Nanopore built / relaxed | 0 / 0 | 322 / 322 | 336 / 335 | 0 / 0 |

Worst KL-body deviation across all twelve: **4.6e-2 A** (5HTA/relaxed).

**6HBC_prog is the informative row and the reason this table is printed in full
rather than as a range.** The same design gives 387 KL-body atoms from its built
coordinates and 0 from its relaxed ones — so the count tracks whether an upstream
grid difference happened to land near a body on that particular geometry, not the
design's size or KL count. An earlier draft of this section summarised the column
as "0 on the three small fixtures, 322-388 elsewhere", which 6HBC_prog/relaxed
contradicts.

Three mechanisms are nonetheless documented below, because the axis sign is what
*creates* the grid ties that then propagate into the two sequential passes:

1. **The bend-axis sign.** `stack_atoms` bends about `svd(Y)[2][0]`, whose sign
   numpy picks arbitrarily and which PORT_LOG's Phase 2 measurement shows
   CHANGES THE OUTPUT. This port fixes the sign from the data (5'->3' along
   strand A) instead of inheriting numpy's. Measured on the ideal duplex:
   numpy's axis is anti-parallel to that rule for 3, 7 and 8 bp pieces and
   parallel for 5, 6 and 11 bp — so no global sign convention can match it.
   Flipping globally was tried: 3HT improves (worst 2.944 -> 0.357 A) and
   everything else degrades (nanopore 3.353 -> 8.102 A).
2. **Bend-grid ties.** The sign perturbs the grid-search RMSD landscape by less
   than the gap between near-degenerate grid points, so the argmin moves. E.g.
   3 bp pieces: rust picks 5 deg/135, Python 5 deg/270, **bent RMSD 0.506 vs
   0.506** — equally good fits. 131 of 153 nanopore pieces agree on the grid
   point; the 22 that differ are all 3, 7 or 8 bp.
3. **Sequential-pass amplification — the only mechanism that actually leaves
   differing atoms.** `close_backbone` and `refit_kl_bodies` are order-dependent
   passes over upstream state, so a tie resolved differently anywhere upstream
   moves them even on nucleotides that were themselves identical. Localised
   precisely by `residual_by_atom_name`: the residual lands on `P`, `O1P`,
   `O2P`, `O5'`, `C5'`, `O3'` — exactly `CLOSURE_MOBILE_5P` plus the O3' the
   closure swings, nothing else — and as rigid whole-residue offsets inside
   KL-refit bodies, worst 4.6e-2 A across the twelve. Only **five of the twelve
   exports have any KL-body atoms at all**; their worsts are 1.5e-2 (5HTA built),
   4.6e-2 (5HTA relaxed), 3.9e-2 (6HBC_prog built), 8.1e-3 (nanopore built) and
   5.4e-3 (nanopore relaxed). The remaining **seven** measure exactly 0 atoms and
   0.0 A — the six small-fixture rows plus 6HBC_prog/relaxed. The rigidity is the
   signature: an
   arithmetic error would not move every atom of a residue coherently by the
   same small amount.

**Every atom outside a KL-refit body and outside the repair-mobile set — every
base ring, every sugar atom the repairs never touch — matches Python to
round-off under one of the two signs, on every fixture.** That is the assertion
the test makes, and it is the strongest one that is actually true.

## The writer is byte-identical

`tests/writer_parity.rs` compares formatted output against Python's stored text.
Outside the three coordinate fields, **every line of all 4122/4211/5588-line
files is byte-identical** — record type, serial, atom-name field, residue name,
chain letter, residue number, occupancy, B-factor, element symbol, TER
placement, trailing END. `export_pdb` output also re-parses through this crate's
own `read_pdb_residues` at the right residue and atom counts.

## Decisions taken, with the measurement behind each

1. **`RNALIB` is DERIVED from the embedded `RNA_lib.pdb`, not transcribed.**
   Measured first: `data/residues.py`'s table and the four residues of
   `RNA_lib.pdb` are bit-identical, same values and same per-residue atom order,
   zero differences. So `residues::rnalib()` reads core's already-embedded asset.
   Atom counts A 22, C 20, G 23, U 20 — asserted in a test.
2. **`RNA_lib_full.pdb` added to `rnatwine-core/assets/`** and embedded via
   `include_str!`. One directory, two assets, no filesystem reads anywhere in
   the crate. This is the only core-directory change, and it is additive.
3. **SciPy Powell is PORTED, not substituted.** `tests/optimiser_parity.rs`
   measures it against SciPy on five objectives: **identical `nit`, identical
   `nfev`, identical status on all five**, worst final-parameter difference
   **2.998e-15**. `Rotation.from_rotvec` -> Rodrigues agrees to **2.220e-16**
   worst matrix element. Both dumped by `RNAtwine/porting/dump_optimiser.py`.
   A different derivative-free optimiser was NOT used: the deliverable metric is
   a count of in-tolerance bonds, so "reaches a similar objective" is not
   "reaches the same answer".
4. **numpy's PCG64 is reproduced in `seq.rs`.** Three of six fixtures
   (origami_base, origami_plus2, 3HT) resolve their sequence through
   `random_sequence`, so a different RNG means a different molecule and no
   coordinate comparison means anything. `porting/_pcg_probe.py` verified the
   SeedSequence derivation, the raw 64-bit stream, the double conversion
   (`(x >> 11) * 2^-53`) and `choice`'s cumulative-search mapping against numpy
   2.4.6 for seeds 0, 1, 7, 20260830 and for uniform and non-uniform weights.
   Test vectors are asserted in-crate.
5. **`kl_unit_runs` delegates to `rnatwine-core`** rather than being re-ported —
   the two Python functions are the same code and core's is under fixture
   parity. Note it reads `case.pos_built`, NOT the export coordinates; the
   `pos_ang` parameter only clamps the index range.
6. **`bulge_pairs`' `segments` parameter is not passed.** Verified against the
   source: it appears in the signature and nowhere in the body.

## Upstream defects reproduced, not fixed

* **`_rotation_between` returns `-I` for antiparallel inputs** — determinant -1,
  a reflection, not a rotation. Reachable from `close_backbone` when a phosphate
  must swing through 180 deg. Reproduced; a proper rotation there would silently
  change exported coordinates.
* **`read_sequence`'s legacy branch is unreachable.** Verified against Python on
  the same input: `"3 1\n0 G -1 1\n0 C 0 2\n0 A 1 -1\n"` returns `['G']`, not
  `['G','C','A']` — the new-format token filter matches the bare base in column
  2 and returns before the per-line loop. Harmless in the preference order (the
  length check rejects it and the caller falls through), so reproduced.
* **`close_backbone`'s HO3' branch is `A[h] = A["O3'"] + (A[h] - A["O3'"])`** —
  the identity. The hydrogen is not carried with the oxygen it hangs from.
  Reproduced as a no-op.
* **`repair_crossover_linkage` computes both glycosidic axes and never uses
  them** — left behind when the chi-rotation approach was removed. Kept: the
  guard still rejects a residue with no recognisable base.

## Measurement-provenance convention (added crate-wide)

`io/pdb.py`'s comments carry a large body of measured findings — deposited-
structure surveys, per-design counts, post-mortems on rejected approaches. Those
are quoted in this crate's docs because they are the reasons the algorithm has
its shape, but they are **upstream's measurements, not this port's**, and the
crate docs now say so explicitly: upstream findings are phrased "Python
records", this port's own are phrased "measured here" and are each backed by a
test or a number in this log. This was tightened after a review caught
measurement figures written into docstrings ahead of the measurements.

## Open items for the GUI track

* **`ExportOptions::kl_relax_ends` must never be surfaced as a checkbox** — it
  is RETRACTED and measurably worse (0.9638 -> 0.9416 on 6HBC_prog).
* **`ExportOptions::stack_axis_flip` is a test hook, not a modelling option.**
  It exists solely for the attribution test.
* **Report all four export numbers, never the atom count alone.** A torn
  backbone has the same atom count as a correct structure. The tuple to show is
  (atoms, in-tolerance fraction, median O3'-P, defect count).
* **`6HBC`'s design files are missing from this checkout**, so the brief's 97.1%
  target is unverifiable here. If they are restored, re-run
  `porting/dump_pdb.py --design 6HBC` and the parity test picks it up.

---

## Phase 4a — Renderer (`rnatwine-app`)

The 3D rendering core: instanced impostor pipelines on wgpu, an arcball camera,
picking, the representation layer, and a headless render path. 6,762 lines,
**73 tests passing** (66 unit + 3 shader + 4 fixture-level, the last `#[ignore]`d
because they solve every design), zero build warnings.

### Dependency and crate structure

`eframe 0.36` (wgpu feature) / `egui 0.36` / **`wgpu 30.0.1` taken from
`eframe::wgpu`, never named directly**. Naming `wgpu` in this crate's own
`[dependencies]` risks cargo resolving a semver-incompatible second copy, and the
two would then be *distinct types with identical names* — the error reads
"expected `wgpu::RenderPass`, found `wgpu::RenderPass`" at the egui boundary, far
from the cause. Also `bytemuck`, `png`, `pollster`; `naga 30.0` as a
dev-dependency for shader validation.

**`rnatwine-pdb` is deliberately NOT a dependency.** The atomistic path is defined
here as a trait (`atomistic::AtomSource` + a concrete `AtomicStructure` the
renderer already draws and tests), so this crate builds and tests independently
of the PDB track's state — which mattered: that crate was mid-edit and would not
compile. Wiring the two together is one `impl AtomSource`; nothing in the
renderer, camera, picking or PNG path changes.

**Registry extraction workaround.** `bit-vec-0.9.1`'s tarball carries a
`.vscode/` directory, which the sandbox refuses to write. Cargo then re-attempts
extraction forever. Fixed by extracting manually with `--exclude='*/.vscode*'`
and writing cargo's own `.cargo-ok` completion marker. Recorded because any new
dependency whose tarball ships an editor-config directory hits the same wall.

### THE ENVIRONMENTAL LIMIT: this machine has no GPU

`MTLCreateSystemDefaultDevice()` returns **NULL** — verified with a direct
Objective-C probe, not inferred from wgpu's error. wgpu therefore finds no
adapter and **no wgpu code has ever executed here**. This is a sandbox
restriction, not a wgpu configuration problem, and no backend substitution was
attempted.

What that means for the evidence, stated plainly:

| component | status |
|---|---|
| WGSL shaders | **parsed, validated and lowered to Metal Shading Language** by naga — the same front end wgpu uses. Entry-point names asserted against what `render.rs` requests. |
| `Uniforms` layout | asserted from BOTH sides: Rust `size_of` and the WGSL struct span, both 240 B. |
| wgpu pipelines, device init, buffer upload, GPU picking | **compiled, never executed.** First real run is on the user's machine. |
| scene, bond classification, colour ramps, camera, framing | fully exercised — this is where every topology decision lives. |
| the six headless renders | produced by a **CPU rasteriser** (`raster.rs`) consuming the *same* `DrawData` and using the *same* analytic ray-sphere / ray-capped-cylinder intersections and 0..1 depth convention as the impostor shaders. |

The CPU rasteriser is not a second viewer that happens to draw something similar:
it is fed the identical instance buffers by the identical `build_draw::build`,
so it verifies the scene. It does not verify that the wgpu pipelines execute.

### Instancing: impostors, and the measurement behind it

Both strategies are implemented. `bench-instancing` reports:

| design | n_nt | spheres | bonds | vtx impostor | vtx mesh | ratio | CPU rebuild |
|---|---|---|---|---|---|---|---|
| origami_base | 194 | 210 | 287 | 4,858 | 205,618 | 42x | 0.02 ms |
| 6HBC_prog | 720 | 762 | 1,061 | 17,902 | 746,374 | 42x | 0.03 ms |
| Nanopore_8H_bKL | 2573 | 2,997 | 3,925 | 66,938 | 2,932,070 | 44x | 0.08 ms |
| interlinked_longer_stem_ss_assembly | **2960** | 3,428 | 4,526 | **77,076** | 3,354,244 | **44x** | **0.09 ms** |

Draw calls are 2 on both paths, so vertex count is the discriminator. Impostors
are the default: 44x fewer vertices at the target size, no vertex/index buffer,
and no faceting at close zoom. The mesh path (icosphere sub-2, 320 triangles) is
kept and compiled so the comparison can be re-run on real hardware.

**Per-frame CPU cost at 2960 nt is 0.09 ms against a 16.67 ms 60 Hz budget —
0.5%.** That is the cost of a colour-mode or selection change; a camera move
rebuilds nothing (only the 240-byte uniform block changes). **Wall-clock GPU
frame time is NOT measured and is not reported.**

### Two reporting defects caught by checking renders against this log

**1. `clash_pairs.len()` is not the clash count.** `clash_pairs` holds every
contact within `CLASH_CUTOFF_NM = 0.60`; the parity tables mean
`n_clashes_045` (`CLASH_HARD_NM = 0.45`). origami_base has **8 contacts under
0.60 nm and 0 under 0.45** (closest 0.4594 nm) — the naive length reported 8
clashes on a structure this log records as clean. Fixed: the summary uses the
hard count, a soft-contact count sits beside it, and the markers are split by
severity (red 0.05 nm / amber 0.028 nm) so a clean structure is not painted as
badly clashing.

**2. The nanopore's 7 bKLs were rendering as ordinary grey rungs.** The loader
was computing "case KLs missing from the pseudoknot dict" — which finds **zero**,
because all 21 dict entries on that design *are* declared. The seven are the
opposite case: pseudoknot helices present in the structure string that no dict
entry covers. Their 42 base pairs reach `case.pairs` and `case.edges` as ordinary
base pairs (verified: 42/42 in both) and were drawn as 42 of ~1015 visually
identical 0.03 nm grey sticks. Fixed with a dedicated `BondKind::Bkl`, a violet
palette entry, a `BklUnit` scene record and `loader::detect_bkl_units`. After
rewiring: **7 bKLs, all 6 bp, mean pair 10.788 A, rise asymmetry 0.510 A** —
matching this log's recorded 10.79 / 0.51 — and the ordinary rung count dropped
1015 -> 973, exactly the 42 reclassified pairs.

`BklUnit` carries **no `formed` field**: `check` never scores a bKL, so a
formed/unformed label would be a measurement that was never made.

### The reproducible axis sign (the problem this track was handed)

`principal_frame`'s signs cannot be made to match numpy and the ambiguity reaches
its output, so the same design would frame differently between runs.
`camera::canonical_frame` fixes it structurally:

1. Orient each axis so the **5' terminus** has a non-negative coordinate on it —
   a property of the design, identical in both codebases.
2. A coordinate within `SIGN_DEADBAND` of zero cannot decide a sign (float
   noise), so the rule falls through to the first nucleotide 5'->3' that clears
   it. This is not hypothetical: a nucleotide at the **centroid** projects to
   zero on every axis, since `principal_frame` centres the cloud.
3. **Re-flip the third axis whenever the determinant went negative.** An odd
   number of flips is a reflection, and RNA handedness is physical, not a
   viewpoint choice.

Each render prints its flips and reference nucleotides, so a run that framed
differently says so rather than silently producing an incomparable screenshot.

### Fixture renders — topology against metrics

Four views per design (strain / KL-role / built-overlay / clash), 1400x1000, in
`rnatwine-rs/renders/`. Every number below is `report::check`'s, and
`tests/fixtures.rs` pins them against this log's end-to-end fold table.

| design | n_nt | KL | crossovers | rungs | bKL | clashes | stacks | E | KL populations |
|---|---|---|---|---|---|---|---|---|---|
| origami_base | 194 | 1/1 | 4 | 80 | 0 | 0 | 0/8 | 48.0159 | 1 formed (10.224 A, 0.075 deg) |
| origami_plus2 | 198 | 1/1 | 4 | 82 | 0 | 0 | 0/8 | 48.1898 | 1 formed (10.226 A, 0.118 deg) |
| 3HT | 262 | 2/2 | 8 | 101 | 0 | 0 | 0/16 | 96.1011 | 2 formed (10.222 A, 0.061 deg) |
| 5HTA | 544 | **0/4** | 16 | 216 | 0 | 0 | 1/26 | 3289.9887 | **4 mis-registered (10.032 A, 17.141 deg)** |
| 6HBC_prog | 720 | **0/5** | 20 | 291 | 0 | 1 | 1/32 | 4571.5731 | **4 mis-registered (10.031 A, 17.283 deg) + 1 travelled (9.780 A, 80.612 deg)** |
| Nanopore_8H_bKL | 2573 | 19/21 | **0** | 973 | **7** | 9 | 8/125 | 3055.5136 | 19 formed + 1 mis-registered (9.790 deg) + 1 travelled (68.996 deg) |

Confirmations, one line each:

* **origami_base / origami_plus2 / 3HT** — every KL drawn thick and blue, all 4/4/8
  crossovers green and visually separable from the grey rungs, no clash markers.
* **5HTA** — 0/4 formed with **every gap at 10.03 A**. The renders show four
  closed, red (unformed) KL bonds, which is the point: the boolean is a
  5-degree twist test, so a viewer showing it alone would report four failures on
  loops that are physically in contact.
* **6HBC_prog** — the **clasp loop is a separate population** (80.612 deg vs
  17.283) and is classified `travelled`, never averaged with the body loops.
* **Nanopore_8H_bKL** — **7 undeclared bKLs in violet at the recorded 10.788 A /
  0.510 A**; the two loops open at built (`0_1`, `0_4`) are the design's only two
  unformed loops; **crossovers read 0**, reproducing the `CROSSOVER_THRESHOLD_OXU
  = 1.2` defect this log records as reproduce-never-fix.

**A caveat on the nanopore's two open loops.** Their 24.18 / 24.63 A maxima are a
**built**-geometry property. At relaxed both close to 10.229 / 10.273 A and are
indistinguishable from the 19 that formed *by gap alone*; what separates them is
twist register (68.996 / 9.790 deg). This is the strongest argument for the
gap-AND-twist rule: a viewer flagging openness by relaxed gap would find nothing
to flag. Pinned in `tests/fixtures.rs`.

### Design feedback for the app-shell track

1. **The nanopore frames edge-on.** Its principal axes put the 8-helix bundle
   nearly in-plane, so the default view is a dense slab ~1400x120 px and the
   interior is unreadable. The shell should offer a one-click "rotate 90 deg
   about the long axis" or a slab/section mode. This is framing, not a renderer
   defect — the canonical frame is doing exactly what it should.
2. **Neutral grey competes with the callouts at scale.** In KL-role mode on 2573
   nt the white backbone is ~90% of the ink. Dimming non-highlighted geometry
   when any highlight is active would help; the hook exists (`ViewOptions`).
3. **Crossovers read as 0 on the nanopore** — correct, and reproducing a known
   upstream defect. The UI must not present "0 crossovers" as a structural fact
   for this design without that caveat.
4. **`k_rep` must not be exposed as a "repulsion" knob** — it reaches the solved
   energy only via the capsule term's cylinder stiffness.
5. **Strain colouring is captioned as truss strain**, since `per_vertex` is not a
   partition of the total once object terms attach. `Scene::strain_caveat()` is
   the wording; a test asserts it.

### Requests to `rnatwine-core` (not made — recorded per the working agreement)

* `RelaxationReport` exposes `n_clashes_045` and `clash_pairs` but no soft count;
  the app derives it as `clash_pairs.len() - n_clashes_045`. A named field would
  be clearer, and would have made defect 1 above harder to write.
* `detect_bkls` needs the caller to re-read the `.txt` and re-derive the declared
  set. A `case.bkls` populated during `build_case` would remove that duplication —
  and the "declared difference" trap that produced defect 2.

### Unresolved

* **No GPU frame time.** The vertex counts and CPU costs are exact and
  hardware-independent; wall-clock GPU frame rate is unmeasured. Run
  `bench-instancing` on the target machine.
* **The wgpu paths have never executed.** `offscreen::Headless`, the pipelines,
  the GPU pick buffer and the egui callback compile and their shaders validate to
  MSL, but first execution is on the user's machine. Expect ordinary bring-up.
* **The atomistic path is a seam, not an implementation** — `AtomSource` is
  unimplemented pending `rnatwine-pdb`.

---

# Phase 4b — app shell, CLI, and assembly

Owner of `rnatwine-cli`, `rnatwine-app`'s shell (`session`, `runfile`, `params`,
`pdb_source`, the panels in `app`), and the additive observer hook in
`rnatwine-core`. This is the track that put the four crates together.

## What was verified BY EXECUTION, and what was not

The machine this was built on has no GPU: `MTLCreateSystemDefaultDevice()`
returns NULL (Phase 4a's direct probe). So the split is sharp and it matters.

**Executed, on real fixture data:**

* The whole CLI — all four subcommands, on all six designs.
* `session::solve_blocking`, which is the one solve path the CLI *and* the GUI
  worker call.
* The run file: save, reload, re-export.
* `write_relaxed_dat`, and the written `.dat` re-read through `inventory`.
* `export_pdb` through the wired `AtomSource`, on both coordinate sources.
* The observer hook, including its bit-identity against the plain path.

**Compiled and unit-tested, never executed:**

* Everything in `app.rs` — the four panels, the worker polling loop, the file
  dialogs. The *logic* behind each is in `session`/`runfile`/`params` and is
  tested; the egui glue is not.
* `rfd`'s native dialogs. On macOS these wrap `NSOpenPanel`, which needs a
  windowing session.
* The wgpu paths, unchanged from Phase 4a.

## The CLI's six-fixture run

`rnatwine relax <design> --save --write-dat --pdb`, release, this machine.
Reference columns are this log's Phase 2 fold table and Phase 3 export table.

| design | n_nt | energy | vs ref | termination | KL | clashes | RMSD nm | stacks | solve s |
|---|---|---|---|---|---|---|---|---|---|
| origami_base | 194 | 48.015943 | exact | converged | 1/1 | 0 | 0.006743 | 0/8 | 0.12 |
| origami_plus2 | 198 | 48.189811 | exact | converged | 1/1 | 0 | 1.106942 | 0/8 | 0.77 |
| 3HT | 262 | 96.101070 | exact | converged | 2/2 | 0 | 0.119393 | 0/16 | 0.28 |
| 5HTA | 544 | 3289.988723 | exact | converged | **0/4** | 0 | 0.546115 | 1/26 | 2.68 |
| 6HBC_prog | 720 | 4571.573056 | exact | converged | **0/5** | 1 | 0.916181 | 1/32 | 1.22 |
| Nanopore_8H_bKL | 2573 | 3055.513644 | exact | converged | 19/21 | 9 | 0.420067 | 8/125 | 1.56 |

**Every solve metric reproduces the reference exactly** — energy to all six
recorded decimals, and every integer count identical. `tests/pipeline.rs`
asserts this rather than eyeballing it.

The two 0-formed rows are reproduced Python behaviour, not regressions: every
rung gap is closed (10.031-10.032 A) and the loops fail a 5-degree
twist-register test at 17.1-17.3 deg.

### PDB export, from BUILT coordinates

The built geometry agrees between the two implementations to 1e-16, so this
column has nothing to hide behind and must match exactly. It does, on all six:

| design | atoms | in-tolerance | median O3'-P | defects | matches Phase 3 |
|---|---|---|---|---|---|
| origami_base | 4119 | 0.9793 | 1.600 | 4 | yes |
| origami_plus2 | 4208 | 0.9492 | 1.600 | 10 | yes |
| 3HT | 5585 | 0.9693 | 1.600 | 8 | yes |
| 5HTA | 11587 | 0.9705 | 1.600 | 16 | yes |
| 6HBC_prog | 15337 | 0.9638 | 1.600 | 26 | yes |
| Nanopore_8H_bKL | 54866 | 0.9848 | 1.600 | 39 | yes |

### PDB export, from RELAXED coordinates — three rows differ, and why

Phase 3's relaxed column was produced by exporting **Python's** relaxed
coordinates. The assembled pipeline exports **Rust's**. Where the two solvers
land in different parts of one basin, the exports legitimately differ:

| design | rmsd rust | rmsd python | \|delta\| nm | in-tol rust | in-tol python | defects rs/py |
|---|---|---|---|---|---|---|
| origami_base | 0.006743 | 0.006752 | 0.000009 | 0.9793 | 0.9793 | 4 / 4 |
| origami_plus2 | 1.106942 | 1.112029 | 0.005087 | **0.9848** | 0.9797 | 3 / 4 |
| 3HT | 0.119393 | 0.119471 | 0.000078 | 0.9693 | 0.9693 | 8 / 8 |
| 5HTA | 0.546115 | 0.539162 | 0.006953 | **0.9613** | 0.9558 | 21 / 24 |
| 6HBC_prog | 0.916181 | 0.828893 | 0.087288 | 0.9652 | 0.9652 | 25 / 25 |
| Nanopore_8H_bKL | 0.420067 | 0.424963 | 0.004896 | **0.9825** | 0.9821 | 45 / 46 |

The attribution is asserted, not asserted-about:
`the_relaxed_export_difference_is_the_solve_path_divergence_not_an_export_defect`
requires that **every** design whose export differs also has coordinates that
differ. Three do, and all three are in that set. A row that exported differently
from coordinates that agreed would be an exporter defect and the test would fail.

6HBC_prog is the informative row in the other direction: the largest coordinate
divergence of the six (0.087 nm) and an **identical** export. Atom counts match
on all twelve exports regardless of geometry, as they must — they depend on
topology and sequence, not on where the solver stopped.

All three differing rows are Rust-better on the headline metric. That is not
evidence of anything: the differences are 0.0004-0.0055 in a fraction whose
denominator is the nucleotide count, and no claim is made that either solve is
the better structure.

## The observer hook (additive, in `rnatwine-core`)

A GUI needs progress and a cancel button; the solver had neither. Added:
`lbfgs::{Observer, Progress, Control, Outcome, NoObserver}` and
`minimize_observed`, with `relax_observed` and `fold_plain_observed` above it.
`minimize`, `relax` and `fold_plain` are now thin wrappers.

Three decisions worth recording:

1. **The observer fires AFTER every break test.** An iterate that satisfied a
   convergence test or a cap has already left the loop and cannot be relabelled.
   `grad_inf` is the infinity norm the gtol test just computed — reused, not
   recomputed, so the number on screen is the number the driver tested, and it
   is the same norm `RelaxResult::grad_norm` reports.
2. **Cancellation is not a `Termination`.** `Termination` is
   `converged | iteration_cap | abnormal`, all three of which describe a run that
   finished, and `Termination::classify` reads a message string — a cancelled run
   carrying any message not saying "ABNORMAL" would classify as `converged`. So
   `Outcome::Cancelled` carries **no result at all**: the iterate reached is not
   a minimum, and `check` would happily score it as one.
3. **Bit-identity is a test, not an intention.**
   `an_observer_that_never_stops_changes_nothing_about_the_result` compares
   `to_bits()` on the objective and every coordinate against the plain path. Had
   the hook perturbed the iterate sequence by one ulp, every reference energy in
   this log would have needed re-measuring.

The unreachable branch in each wrapper is an explicit `unreachable!` rather than
a silent default, so a future observer wired in by mistake cannot make the plain
path return a fabricated result.

## The `AtomSource` join (`rnatwine-app/src/pdb_source.rs`)

The seam Phase 4a left is now implemented. `rnatwine-pdb` became a dependency of
`rnatwine-app`; **nothing in the renderer, camera, picking or PNG path changed**,
which is what the seam was for.

* It calls `rnatwine_pdb::export`, not `export_pdb`. `export` returns `Placed`, a
  `BTreeMap<usize, Residue>` keyed by nucleotide index **in the coarse model's
  numbering** — exactly what `Atom::residue` needs. Re-parsing a written file
  would throw that key away and force reconstruction from residue serials, which
  the writer emits as `(i + 1) % 10000`; on any design above 9999 nucleotides the
  reconstruction would silently alias. `residues_within()` is asserted.
* Angstrom to nm converts once, in `ATOMS_ANG_TO_NM`.
* **Bonds are inferred from atom names**, because the writer emits no `CONECT`.
  `BondTable` is exact for the four standard ribonucleotides the library holds,
  and two tests pin it against the real monomer geometry: every table entry
  measures 1.15-1.85 A in the ideal monomer, and no library atom is left
  unbonded. A typo like `C4'` for `C4` would show up as a 4 A "bond".
* **The inter-residue O3'-P link is drawn only under 2.5 A** — deliberately
  looser than the 1.45-1.75 A acceptance band, since a 1.9 A step is a defect but
  is still a bond. Past that the residues are not bonded in any reading, so **a
  torn backbone renders as a visible gap rather than a long stick**, and
  `n_backbone_gaps` reports how many were left undrawn. A viewer that drew every
  step regardless would make a 26-defect structure look identical to a clean one.

## The run file (`.rtrun`)

A TOML header plus two raw little-endian f64 blocks (relaxed, then built).

**The binary block is the load-bearing choice.** Phase 1 measured `serde_json`'s
default float parser disagreeing with a correctly-rounded one on **6854 of 71553**
decimal literals in the KL dumps (9.6%), always by 1 ulp, and 1 ulp in a coordinate propagates through
`acos` near 1.0 to ~sqrt(eps) in a twist angle. A run file that reloaded to a
*nearly* identical structure would report subtly different metrics from the solve
that produced it, and the difference would look like a physics finding.
`coordinates_round_trip_bit_for_bit` asserts `to_bits()` equality.

The header's `[flags]` block is `Flags`'s own schema and reloads through
`Flags::from_toml` — the real validated reader, so a run file carrying an
out-of-scope flag is refused exactly as a config file would be. This required an
additive `Flags::to_toml_table` in core; a hand-rolled second serialisation would
have been precisely the second dialect the config schema exists to prevent. Every
field is emitted, including defaults, so a moved default cannot silently change
what an old run file means.

**What is not stored:** the `RelaxationCase`. It is large, derived, and
`build_case` rebuilds it in under 0.09 s on every fixture. Storing paths and
coordinates instead means a run file cannot go stale against a changed physics
term while claiming otherwise — the case is always current, only the coordinates
are historical. A half-present reference pair is refused rather than dropped: a
design solved with a borrowed KL template and reloaded without one would get a
different template and therefore different physics, silently.

Measured: reloading and re-exporting 6HBC_prog costs **0.051 s** against a
**1.22 s** re-solve, and the re-exported PDB is **byte-identical** to the one the
original solve wrote.

### A timing figure that was corrected under review

An earlier draft of `PORT_NOTES.md` tabled the `wall_s` field of
`porting/reference_pdb/*.json` as "Python export time" beside a Rust export
column. Reading `porting/dump_pdb.py` rather than inferring from the field name:
the timer brackets `stage_census(...)` **and** `PDB.export(...)`, and
`stage_census` re-runs the placement passes to cross-check them (the script then
asserts the two agree to 1e-9 A). So the figure is roughly **two** exports plus
the comparison. It does correctly exclude the solve — the relaxed coordinates are
loaded from a pre-existing `.npz` before `t0` — so the review's suggestion that
it might include relaxation is not what the script does; but the original label
was still wrong, and the two columns were not comparable. Both are now measured
and labelled with what they contain (`examples/export_timing` for the Rust side:
0.140 s for all six, from built coordinates), and no speedup ratio is drawn
between them.

## Why not rayon

Measured, as the brief asked. Per-iteration cost:

```text
origami_base     194 nt    2861 it   0.12 s     42 us/iter
origami_plus2    198 nt   18986 it   0.77 s     41 us/iter
3HT              262 nt    5120 it   0.28 s     55 us/iter
5HTA             544 nt   22916 it   2.68 s    117 us/iter
6HBC_prog        720 nt    6609 it   1.22 s    185 us/iter
Nanopore_8H_bKL 2573 nt    1544 it   1.56 s   1010 us/iter
```

On the five small designs 41-185 us is close enough to a fork-join that the
overhead eats the gain. **On the nanopore, 1010 us is large enough that
intra-iterate parallelism could genuinely pay** — so "too small to be worth it"
would be the wrong reason there, and is not the reason given.

The reason is determinism: parallelising the gradient reduction changes the
summation order, floating-point addition is not associative, and every energy in
this log is the output of one specific iterate sequence. A parallel reduction
would move the last digits and there would be no way to distinguish a regression
from reassociation. Recorded as a candidate for a future physics track, which
would need its own reference table. It is also core's code, and this track's
agreement is additive changes only.

## Design feedback from Phase 4a — what was done

1. **Edge-on framing.** `Camera::view_preset` plus `ViewPreset`, and the View tab
   offers each preset labelled with the aspect ratio it would give.
   **The "~1400x120 px" figure in Phase 4a's note overstates the problem.**
   Measured (`examples/framing_probe`, canonical frame, built geometry) the
   nanopore is 39.4 x 19.3 x 17.2 nm: a 2.04:1 box, rising to 4.29:1 at a 10-90
   percentile trim because two hairpins protrude perpendicular to the bundle and
   inflate it. The ink in `renders/Nanopore_8H_bKL_kl.png` spans roughly
   690x140 px, about 4.9:1. The finding is real; the number was not.
   An automatic "you should reframe this" rule was **written and then removed**:
   across six designs it could not be made to fire on the nanopore without also
   firing on `origami_plus2` (4.37:1), a small rod where the alternative view
   shows less. Six designs cannot fit a threshold, and a recommendation wrong a
   third of the time is worse than a number the user reads themselves. So
   `framing_aspects` reports and the UI offers; nothing auto-switches.
   The measurement does confirm the preset helps where it was asked for: on the
   nanopore `DownLong` gives 1.12:1 against canonical's 2.04:1.
2. **Dimming.** `ViewOptions::dim_unhighlighted`, default on, 0.72 toward the
   background. It fires **only while a highlight is active** — fading everything
   to emphasise nothing would be worse than not fading — and it touches colour
   only: `a_dimmed_nucleotide_is_still_exactly_as_clickable` pins that ids, radii
   and positions are unchanged, since dimming that quietly broke picking over 90%
   of the structure would be a bad trade.
3. **The zero-crossover caveat** is inline in `inventory`, in the CLI's report,
   and in the Results tab, carrying the measurement (56 steps at 1.1872 oU) and
   not just the word "defect".
4. **`k_rep`** is not a control. `params::K_REP_CAVEAT` states where it actually
   reaches the energy, and a test asserts it is absent from the tunable rows.
5. **`kl_relax_ends` and `stack_axis_flip`** are exposed nowhere — asserted by
   `the_retracted_and_test_only_export_options_are_not_offered`.
6. **All four export numbers** travel together: `ExportSummary::line` emits one
   string containing all of them, and a test checks each token is present.
7. **All four solve metrics** likewise, in `print_report` and the Results tab.

## Decisions taken

* **The CLI depends on `rnatwine-app`** and therefore links `eframe`/`wgpu`,
  rather than duplicating the load/solve/export path. A scriptable path that
  reimplemented the pipeline would be a second pipeline to keep in agreement, and
  the parity tables would then describe whichever one was measured. Nothing
  initialises a GPU device. Measured cost: 2.85 s incremental link, 3.7 MB
  binary against the app's 15 MB — the linker drops the unused wgpu code.
* **Parameter-panel content lives in `params.rs`, not in widget code.** The
  claims — measured, fitted-against-an-untraced-target, reproduces-a-defect — are
  the part that can be wrong, and there they are unit-tested against
  `rnatwine_core::units` and against the literal values in the brief. Two tests,
  not one: a check only against the constants module would still pass if both
  drifted together.
* **`K_BACKBONE` and `EI_STRAND` carry a `FittedUntracedTarget` provenance** that
  renders in amber with the reason, per the brief's requirement that the user not
  discover this in a footnote.
* **`loader::load_and_solve` was left in place** but is no longer the app's path;
  it blocks the UI thread for the whole fold. It stays as the headless renderer's
  and the benchmark's entry point, where blocking is what is wanted.
* **The mid-solve preview is never promoted to a result.** `SolveHandle::preview`
  returns the free-variable vector at some iterate, and both its doc comment and
  the panel say it is not a minimum and has not been scored.

## Requests to `rnatwine-core` (made, additively)

Two additive changes were needed and are recorded here rather than assumed:

* `solve::lbfgs::{Observer, Progress, Control, Outcome, NoObserver,
  minimize_observed}`, `solve::elastic::{RelaxOutcome, relax_observed}`,
  `pipeline::{FoldOutcome, fold_plain_observed}` — the progress/cancel hook.
* `config::Flags::to_toml_table` — the inverse of `from_toml`, so a run file
  records config through the validated schema.

Both are strictly additive: the existing signatures are unchanged and are now
wrappers, and the bit-identity test pins that the wrapping cost nothing.

# Phase 6 — folder browser and macOS bundle

The user's own statement of what they want: *"I want it to work like an app,
where I click on it to run it and can point to a folder where I have the input
data."* Two gaps against that, and this phase closes both.

## The finding that changed the design: FOUR designs need a reference, not three

The brief for this phase named three designs that fail `build_case` without a
sibling reference — `origami_plus2`, `5HTA`, `6HBC_prog`, the three known from
the parity fixture set. **There are four.** `5HTB_3X` fails identically:

```text
no formed KL available for a template: this design has no dE=1.0 entry and no
closed pseudoknot helix in its dot-bracket structure, so pass reference_dat and
reference_txt from an undeformed sibling design
```

It had never been caught because it is not a parity fixture. It appears in
PORT_LOG exactly once before now — in the Phase 1 bKL census, which reads the
dot-paren and never calls `build_case`. Nothing in the port had ever built it.

This is precisely the failure the folder browser exists to prevent, and it was
found only because the scanner **computes** the predicate instead of carrying a
list of the three known names. A name-based rule would have shipped `5HTB_3X`
listed as loadable and failing on click — the exact defect the feature was
commissioned to remove, reintroduced by the shortcut.

Confirmed by direct construction. `rnatwine-app/examples/discover_check.rs`
builds every design in a folder twice, once bare and once with the scanner's
offered reference, and compares against the prediction:

```text
design                                  predicted  no-reference  with-ref   verdict
3HT                                         ready        builds  -          ok
5HTA                                    needs ref         FAILS  builds     ok
5HTB_3X                                 needs ref         FAILS  builds     ok
6HBC_prog                               needs ref         FAILS  builds     ok
Box_straight_flexible_lids                  ready        builds  -          ok
Box_straight_lids                           ready        builds  -          ok
Nanopore_8H_bKL                             ready        builds  -          ok
interlinked_longer_stem_ss_assembly         ready        builds  -          ok
multilayer_interlinked                      ready        builds  -          ok

9 design(s), 0 mismatch(es)
```

and on the flat fixture directory, `origami_base` ready / `origami_plus2` needs
a reference, 0 mismatches. **11 designs, 0 mismatches, and every offered
reference actually fixes the build** — that last column is the one that matters,
since an offer pointing at an unusable sibling would just move the failure.

`5HTB_3X` then solves with the offered `3HT` template: 1312 nt, converged in
3.88 s, 11915 iterations, energy 9880.4587, 0 hard clashes, 34 close contacts,
3/50 stacks disturbed, KL 0/12 formed at gap 10.032 A and twist error
17.10-17.17 deg. (0/12 formed with every gap closed at 10.03 A is the usual
5-degree twist-register story, not a failed solve — rule 4.)

## 1. `rnatwine-app/src/discover.rs` — the scanner

Pure path-and-parse logic; no egui, no wgpu types. That is what makes it
testable on a machine that cannot open a window.

**Layouts.** Scans the given directory **and one level of subdirectories**. One
level, not a recursive walk: the registry is exactly one deep
(`Pyfurnace_revised/3HT/3HT.dat`), the fixture directory is flat, and a full
walk of a workspace root would drag in `target/`, `renders/` and `cli_run/`.
`.`-prefixed directories, `__pycache__`, `target` and `node_modules` are
skipped by name.

**Grouping.** Files are grouped by stem, testing the `_forces.txt` suffix
**before** `.txt` — both end in `.txt`, and the other order turns every forces
file into a phantom design named `<stem>_forces`. A lone `.top` never creates a
design (it is optional, so a stray one is not a broken triple). An incomplete
group is reported **with the missing member named**, never dropped.

**How the reference question is answered.** Not by a name list — by reproducing
`build_case`'s template chain. The chain has four steps; the browser never sets
`template_from`, and step 3 *is* the outcome being tested for, so the scanner
reproduces steps 2 and 4:

| step | source | scanner |
|---|---|---|
| 1 | `opts.template_from` | n/a, never set by the browser |
| 2 | first **closed** KL in this design | `TemplateSource::ClosedKl` |
| 3 | a KL from the reference design | *this is "needs a reference"* |
| 4 | closed 6-bp helix off the dot-bracket string | `TemplateSource::DotBracket` |

Same predicates as the builder: a KL is closed when **every** pair is within
0.15 nm of `KL_TARGET_NM` (`open_by_geometry_default`), and a dot-bracket helix
is a candidate when its **mean** pair distance is within 0.15 nm of the same
target, at `min_bp = 6`. Coordinates are `conf.com.scaled(OXU_TO_NM)`, matching
`build_elastic`'s `pos_nm()` — the units every one of those thresholds was
calibrated in.

**Cost.** No `build_case`, no elastic model, no fold: it reads the `.dat` and
the `.txt` only. Nine designs including the 2960-nt
`interlinked_longer_stem_ss_assembly` scan in **0.020 s**; the two flat fixtures
in **0.001 s**. Nucleotide count comes from the parsed configuration, not from
`.dat` line arithmetic — the parse has already happened, and counting lines
would be a second and independently-wrong way to compute the same number.

**Which sibling is offered.** Candidates are designs in the same scan that build
on their own and declare at least one KL — both conditions straight out of
`build_case`'s reference branch, which templates from the reference's first
closed loop and errors with "reference design declares no kissing loops"
otherwise. Among candidates: prefer a closed declared KL over a
bracket-inferred helix, then **smallest**, then name (so the choice is
deterministic across filesystems whose `readdir` order differs). Smallest is not
arbitrary — a reference exists to supply *undeformed* KL geometry and a small
design has less accumulated strain to distort it. The rule reproduces the
hand-assigned mapping already in `loader::paths` on both real layouts:
`origami_base` (194 nt) for the flat fixtures, `3HT` (262 nt) for the registry
cases. It is a **default, shown with its rationale**, not a silent substitution:
changing the reference changes the template and therefore the physics, so the
design panel states which design supplied it and offers to change or clear it.

**Failure is visible, never silent.** An unreadable `.dat`, a half-declared
pseudoknot entry (which `build_case` refuses outright), or a pseudoknot pair
indexing past the configuration each produce a `Loadability::Blocked` row
carrying the reason. `scan()` cannot fail — a browser that returns `Err` for a
folder containing one bad file shows the user nothing.

## 2. Folder-first UI

New **Browser** tab, and it is the default tab at startup. `pick_folder()` is
the front door; each row shows nucleotide count, declared/closed KL counts,
`.top` presence, N/K placeholders, and the loadability verdict **before** the
click. `Load` is disabled outright on a `Blocked` row.

Single-file opening is **kept**, not replaced — `open_dialog()` and all six
original `pick_file()` sites still work; the Design tab now offers both.

The KL template source is now **shown in the Design tab**, which it never was
before: with a reference it names the design, states that this design has no
formed loop of its own, prints the path, and offers *Choose a different
reference* / *Clear the reference*. Without one it says the template is
self-sourced. Which design supplied the template is a physics decision and was
previously invisible in the UI.

**Persistence** — `rnatwine-app/src/prefs.rs`, remembering the last folder and
last design across launches. A small JSON file under
`$XDG_CONFIG_HOME`/`~/.config/rnatwine/prefs.json`, **not** eframe's
`cc.storage`. Two reasons: this crate pins `eframe` with
`default-features = false` and the feature set is load-bearing (the wgpu
re-export), so enabling `persistence` changes the dependency graph for a
two-field struct; and more importantly `cc.storage` only exists inside a live
`CreationContext`, which needs a window, which needs the GPU this machine does
not have — it would have shipped **untestable**. The file path is exercised by
seven unit tests instead. Reads are lenient by design: an unreadable, truncated
or hand-mangled file yields the defaults, because failing to launch over a
corrupt preferences file is far worse than forgetting a folder. A folder that
has since been deleted or unmounted is dropped silently rather than raising a
dialog on every launch. `$HOME` is not writable on this machine, so a failed
save returns `false` and is treated as a non-event.

Standing UI rules from earlier phases are respected: `k_rep` is still not a
"repulsion" knob, `kl_relax_ends` and `stack_axis_flip` are still not exposed,
all four solve metrics and all four export numbers still travel together, KL
rows still show gap **and** twist error, and the nanopore's "0 crossovers"
caveat is untouched.

## 3. `RNAtwine.app` and `scripts/bundle_macos.sh`

`cargo build --release` produces `target/release/rnatwine-app`, a bare Mach-O
executable. Double-clicked in Finder that opens a Terminal window and runs as a
command — no Dock icon, no application menu, no activation policy, because
those come from the **bundle**, not the binary. The script assembles the layout
macOS actually looks for:

```text
RNAtwine.app/Contents/
  Info.plist              identity, version, LSMinimumSystemVersion 11.0,
                          NSHighResolutionCapable, category, copyright
  PkgInfo                 APPL???? — the legacy type/creator record
  MacOS/RNAtwine          the binary, renamed from rnatwine-app
  Resources/RNAtwine.icns the icon
  _CodeSignature/         from the ad-hoc signature
```

The version is read out of `Cargo.toml` by the script rather than duplicated, so
`CFBundleShortVersionString` cannot drift from the crate version.
`NSHighResolutionCapable` is load-bearing for this app in particular: without
it macOS runs the window through the 2x magnifier and the wgpu surface renders
at half resolution on a Retina display — which presents as a blurry viewer, not
as a missing scaling flag.

**Icon.** Cropped from `renders/3HT_kl.png` (a real render from this port),
composited on a dark vertical gradient inside a rounded-rect mask at 1024px.
The crop is a square region centred on the two blue kissing loops rather than
the full molecule: the whole 3HT render is 2.15:1, which at a 32px Dock size
reduces to an illegible smear.

**`iconutil` does not work on this machine.** It rejects *any* input with
`Invalid Iconset.` — including a canonical ten-member iconset of solid-colour
PNGs at exactly the required dimensions, generated two independent ways
(`sips` and Pillow), in both `/tmp` and the repo. So it is the tool, not the
iconset: a second sandbox-service finding of the same kind as the absent Metal
device. Rather than ship an iconless bundle, `scripts/make_icns.py` writes the
ICNS container directly — it is a simple documented format (magic, total
length, then `(OSType, length, PNG payload)` chunks; PNG payloads have been
legal since 10.7) — and its output is **checked in** at
`assets/RNAtwine.icns`. macOS's own ImageIO parses it: `sips -g all` reports
`typeIdentifier: com.apple.icns`, 1024x1024, RGB, alpha. The bundle script
tries `iconutil` first and falls back to the checked-in file, so a normal build
on a healthy machine takes the ordinary path and needs neither Python nor
Pillow.

Ad-hoc signed (`codesign --force --deep -s -`). That is not a Developer ID
signature and does not clear Gatekeeper for a downloaded app; it exists so a
locally built bundle is not killed for an invalid signature, which is what
happens on Apple silicon to a modified unsigned binary.

## 4. Verification, and what could not be verified

Verified by **execution**:

* `rnatwine discover` on both real directories — nine registry designs, two flat
  fixtures, correct sizes, four reference-needed flags, zero incomplete, zero
  blocked. Output pasted in the phase report.
* The scanner's verdict against **real `build_case` construction** on all 11
  designs, with and without the offered reference: 0 mismatches.
* `5HTB_3X` solved end to end with its offered reference (numbers above).
* `cargo test --workspace --release`: **598 passed, 0 failed, 8 ignored**, up
  from 574/0/8. 24 new tests — 17 scanner, 7 preferences.
* Bundle structure: `plutil -lint` → `OK`; `codesign -dv` → `adhoc`,
  `Format=app bundle with Mach-O thin (arm64)`, `Info.plist entries=16`;
  `codesign --verify --strict` → `valid on disk`, `satisfies its Designated
  Requirement`; `file Contents/MacOS/RNAtwine` → `Mach-O 64-bit executable
  arm64`; icon present at 752K.
* **Launch attempt, and it got exactly as far as it should.** The bundled binary
  runs and aborts (`Abort trap: 6`, rc=134) in about a second. Under
  `DYLD_PRINT_LIBRARIES` it loads **749 libraries including AppKit, Metal,
  CoreGraphics and QuartzCore** before dying — so the bundle resolved, the
  executable was found and started, and the failure is in windowing/GPU
  bring-up, which is the expected and correct outcome on a machine where
  `MTLCreateSystemDefaultDevice()` returns NULL. A malformed bundle would have
  failed *before* loading a single framework.
* The bare (unbundled) binary behaves differently in a way that corroborates
  this: it does **not** abort, it hangs, logging
  `Failure on line 688 in function scheduleApplicationNotification`,
  `Connection invalid`, and `Connection Invalid error for service
  com.apple.hiservices-xpcservice` — a process trying to register with a window
  server that is not there.

**`open(1)` cannot be used to test this, and its error is not about our
bundle.** `open target/RNAtwine.app` returns
`kLSNoExecutableErr: The executable is missing`. That looks damning and is not:
`open -a /System/Applications/Calculator.app` returns the **identical error**,
as does a minimal hand-built bundle wrapping a trivial `int main(void){return
0;}` that runs fine when exec'd directly. LaunchServices is non-functional in
this sandbox. The differential test is the evidence; without it the error would
have been easy to misattribute to the bundle.

Verified by **compilation and unit test only** — first execution is on the
user's hardware:

* The Browser tab itself, and every widget in it. No egui code has ever painted.
* `pick_folder()`. `rfd` wraps `NSOpenPanel`, which needs a windowing session.
* The reference chooser and Clear buttons in the Design tab.
* Whether the icon *looks* right in the Dock and Finder, at any size.
* Whether the `.app` launches to a usable window on a machine with a GPU.
  Everything up to GPU init is now known to work; the GPU path remains the
  untested half, exactly as in Phase 4.

## Decisions

* **Scanner in `rnatwine-app`, not `rnatwine-core`.** It reproduces a
  `build_case` predicate but adds no physics, and the CLI already depends on
  the app crate for `session`, so both front ends reach it without moving
  anything. Core stays free of browser concerns.
* **One level of subdirectory recursion**, justified above.
* **Compute the reference predicate; never hard-code names.** This is what found
  `5HTB_3X`.
* **Offer a reference rather than auto-substituting one, and show the
  rationale.** The choice changes the physics.
* **A `Blocked` design is listed, disabled, with its reason** rather than hidden.
* **Own preferences file over eframe persistence** — testable without a GPU,
  and no change to the pinned eframe feature set.
* **Additive throughout.** The renderer is untouched; no existing signature
  changed; single-file loading still works.

## Unresolved

* **`5HTB_3X` is now known to need a reference, and no phase has ever solved it
  as a fixture.** It converges with `3HT` (above), but it is not in the parity
  set and has no Python-side reference numbers, so that solve is unvalidated
  against upstream. Anyone adding it to the fixture set needs to generate the
  Python golden reference first.
* **The offered-sibling rule is a heuristic with a two-case sample.** "Smallest
  self-sufficient design in the folder" reproduces the recorded mapping on both
  real layouts, but the recorded mapping is itself only two assignments. A
  folder whose smallest self-sufficient design is *not* the right template
  would be served a plausible wrong default — visibly, with its rationale, and
  overridable, but wrong. There is no measurement here that ranks candidate
  references by template quality.
* **The GUI has never run.** Everything in `app.rs` and every `rfd` dialog is
  verified by compilation and unit test only. First execution is on the user's
  machine.
* **The live geometry preview is wired but unexercised.** `SolveHandle::preview`
  and the snapshot counter are tested for their contract; no test reconstructs a
  full position array from a mid-solve free-variable vector and draws it, because
  the drawing half needs a GPU.
* **Three relaxed exports differ from the Python-coordinate reference** (rows
  above). Attributed to the solve-path divergence and asserted as such, but the
  underlying divergence — Phase 2's two termination-label rows — is still a path
  property, not a resolved question.
* **The clippy `absurd_extreme_comparisons` error in
  `analysis/helixfit.rs:622,783`** is pre-existing, in Phase 2's code, and is a
  deliberate transcription of a Python bound. Not touched under the additive-only
  agreement; flagged so the next reader knows `cargo clippy --workspace` is not
  clean on a fresh checkout.
* **No batch subcommand.** `relax` takes one design. A `--all` fan-out across
  designs is the parallelism that would actually pay and was left out of scope.


---

# Phase 7 — editable parameters and re-solve

The user's request: *"Can you make it so I can adjust the params in the program
and be able to re-run the sim."* Three things follow from it that the request
does not say — the panel must not be able to build an invalid config, a re-run
must not destroy the previous result, and an artefact written from edited
parameters must say so in the file — and those are most of this track.

## 7.1 The knob specification is data, not widget code (`rnatwine-app/src/knobs.rs`, new)

`params.rs` was display-only: `Row` values rendered as labels, zero `DragValue`,
zero `checkbox`. The naive change is to add widgets to it. That would put the
load-bearing claims — *this knob feeds that term*, *this value is fitted*, *this
one rebuilds the case* — inside `ui.label` calls where nothing checks them, on a
machine that cannot open a window to look.

So the specification is a separate headless module: one `Knob` per editable
field carrying its widget `Kind` and clamp range, the term it feeds, its
`Provenance`, and `changes_the_case`. `params.rs` renders the panel from it.
Twenty-six unit tests hold the claims; the widget glue in `app.rs` is glue.

**39 knobs** *(as of Phase 7; Phase 8 raised this to 42 — see 8.x and the
`the_knob_count_is_the_number_this_track_reports` test, which pins 42. The
figure below is the Phase 7 state and is left as written rather than
back-edited)* — every `Flags` field except `reference_dat` and `reference_txt`,
which the Design tab already owns with a file picker that checks the sibling
`.txt` exists. `every_in_scope_flag_is_either_a_knob_or_named_as_not_one`
derives the field set from `to_toml_table`'s own key output and requires each to
be a knob or listed in `NOT_KNOBS` with a reason, so a field added to `Flags`
cannot quietly go unexposed.

### Decision: `k_rep` is exposed, reversing Phase 4b — the objection was the label

Phase 4b withheld `k_rep` and pinned its absence with a test. Re-reading that
entry, the objection was never to the *field*: it was that a slider called
"repulsion strength" promises something it does not do, because the point term
`k_rep` also feeds is not attached to `case.model` and its only route to the
solved energy is `CapsuleContact`'s cylinder stiffness. Under an honest name it
is a real knob. It is exposed as **capsule cylinder stiffness**,
`params::tuned_flags()` is untouched so the Phase 4b test still passes, and
`no_knob_calls_k_rep_a_repulsion_strength` pins the new label.

### Decision: two new `Provenance` variants, and `Measured` now warns

The compiled constants `params.rs` describes are all measured or definitional.
The *knobs* mostly are not — they are `build_solve_model` signature defaults
nobody tuned, or values `configs/adopted.toml` pins. Calling those "measured"
would attach a claim nothing backs, so `CodeDefault` and `AdoptedConfig` were
added.

`Measured` was also changed to `warns() == true`. On a read-only panel a measured
value is reassuring; on an editable one it is the opposite — moving it means
departing from a number somebody fitted, and the brief requires the user to see
that is what they are doing.

### Finding: the validated reader accepts `nan` and `inf`

The requirement is that the GUI cannot construct a config the TOML reader would
reject, enforced by round-tripping every edit through
`to_toml_table -> Flags::from_toml`. Writing that, I checked whether the round
trip was *sufficient*. It is not:

```text
value  rendered TOML             from_toml (in memory)   Config::from_toml (text)
nan    k_stack_scale = nan       ACCEPTED (NaN)          ACCEPTED (NaN)
inf    k_stack_scale = inf       ACCEPTED (inf)          ACCEPTED (inf)
-inf   k_stack_scale = -inf      ACCEPTED (-inf)         ACCEPTED (-inf)
```

TOML has literals for both and `from_toml` type-checks rather than range-checks.
A NaN dragged into a `DragValue` would pass the "real validated path" and poison
every energy in the run with no error anywhere. `knobs::validate` screens for
non-finite values *before* serialising; the round trip still decides everything
else. `examples/nonfinite_probe` is the measurement, kept so the reasoning is
reproducible rather than asserted.

## 7.2 Re-solving without destroying the previous result (`rnatwine-app/src/history.rs`, new)

A re-run that overwrites makes parameter work guesswork — the user would compare
a number on screen against a number they remember.

**The comparison is `analysis::ab`, not a local one.** `AbRow` already fixes what
a comparison must report and is ported and tested; a second comparison type here
would be a second opinion about what a comparison *is*, and whichever the UI
called would win. What `history` adds is the two things `AbRow` cannot know: the
flags each row was solved under, and the termination pairing.

Loops are paired **by key, not by index**. Two arms of one design give the same
loop set today, but `min_bp` can change which loops are scored, and a positional
pairing would then compare one loop's gap against a different loop's.

**History bound: 10 runs.** Measured, not guessed: an entry holds two `Positions`
plus a report and a `Flags`; at 2960 nt that is 71 KB per coordinate array, and
`a_full_history_of_the_largest_design_stays_inside_a_few_megabytes` asserts a
full ring stays under 4 MB on the largest design in the registry. The
`RelaxationCase` is deliberately not stored — large, derived, and `build_case`
rebuilds it in under 0.09 s. Eviction is oldest-first and **never the run on
screen**: dropping the structure the user is looking at would be worse than
anything the history buys.

The panel emits caveats for comparisons that are not clean parameter A/Bs:
different designs, different nucleotide counts, a case-rebuilding difference,
differing loop sets, a non-converged arm, and identical flags.

### Finding: the cross-arm energy delta is not a quality ranking, and can invert

The obvious reading of an A/B is "B has the lower energy, so B is better". That
reading is wrong, and I measured how wrong. Changing a physics flag changes the
objective function, so the two energies are minima of two different functions.
Scoring both relaxed geometries under **one** objective — the baseline's — gives
the comparison that means something:

```text
design  change                       E(A) own    E(B) own  raw delta   E(A) base   E(B) base  true delta
5HTA    kl_register_scale 8 -> 0.5   3289.9887  3193.8033   -96.1854   3289.9887  3290.5246     +0.5359  SIGN FLIP
5HTA    k_stack_scale 0.0333 -> 0.2  3289.9887  3297.4250    +7.4363   3289.9887  3294.2612     +4.2725
3HT     kl_register_scale 8 -> 0.5     96.1011    96.0899    -0.0111     96.1011    96.0909     -0.0102
```

The raw table says the 5HTA register arm is **96 units better**. Under the
adopted objective it is **0.54 units worse** — the opposite sign. A user reading
the raw delta would have ranked the arms backwards.

This is not just recorded: `Comparison::energy_incomparable` is set whenever the
two arms differ in any physics flag, and `ENERGY_NOT_COMPARABLE` — carrying the
numbers above — appears in the CLI text and in red in the panel. `plain_maxiter`
is the one knob exempt: it moves where the solver stops, not what it minimises,
so its energy delta is two values of one function.
`an_iteration_cap_change_leaves_the_energy_comparable` pins the exemption so the
warning does not cry wolf. Measurement: `examples/energy_comparability`.

## 7.3 Export provenance (`rnatwine-app/src/provenance.rs`, new)

A PDB or relaxed `.dat` written from edited flags that looks like an
adopted-path result is a trap: it will be read months later as if it came from
the standing configuration. Run files already carried their `Flags`; these two
formats did not, because before this track the flags could not change.

### The `.dat` placement was chosen by measurement

An oxDNA `.dat` has no comment syntax. Python's reader is
`[l.split() for l in lines[3:] if l.strip()]` then `float` on every token, and
the header is `lines[:3]` positionally. All five candidate placements were tried
against the **real Python reader**:

```text
unmodified                            OK
comment appended to the E line        OK
comment line before the body          FAIL  could not convert string to float: '#'
comment prepended above the header    FAIL  could not convert string to float: 'E'
comment appended at end of file       FAIL  could not convert string to float: '#'
extra header line                     FAIL  could not convert string to float: 'E'
```

Exactly one survives. Python never reads `lines[:3]` and this port parses only
the `t` and `b` lines, so the `E` line is read by neither. That constrains the
`.dat` stamp to **one line**, which is why it flattens the deviation list while
the PDB gets a full `REMARK 250` block. Both draw from
`knobs::provenance_lines`, so a PDB and a `.dat` from one run cannot disagree.

`REMARK` records are inserted **after** `render_pdb` runs, not inside it:
`writer_parity.rs` asserts that function's output byte-identical against
Python's, and changing it would invalidate that test for a reason unrelated to
the writer.

Verified by execution against the real Python reader: the stamped adopted and
non-adopted files both parse, 194 particles, unit `a1`/`a3`, and stamped vs
unstamped give **bit-identical** coordinates (max |delta| = 0.0).

**Not verified:** oxView and the oxDNA C++ binary. They were not tested before
this change either, but the header line is somewhere they may read more strictly.
Recorded as a limitation rather than glossed.

### Decision: `export_pdb` takes `flags` as a required parameter

Not an `Option`, not an ambient default. A caller can forget to stamp an export;
it cannot forget to say which flags it is exporting under, because the compiler
asks. The re-export path from a saved run passes `run.flags` — the flags the
coordinates were produced under — not whatever is on the command line now,
verified by execution.

## 7.4 CLI overrides (`rnatwine-cli`)

`--set key=value` (repeatable), `--save-config`, and a new `ab` subcommand that
solves both arms and prints the comparison. The GUI cannot run here, so this is
the only executable path and the one the A/B campaign below used.

Overrides are applied by parsing each value as TOML, merging it into the flag
set's own serialised table, and reading the whole table back through
`Flags::from_toml`. Matching on keys in the CLI would be a second answer to
"which flags exist and what type is each", and the two would drift. All five
deliberate misuse cases are refused with the reader's own message:

```text
--set dovetail_braces=true    flag "dovetail_braces" is OUT OF SCOPE for this port ...
--set kl_registr_scale=1.0    unknown flag "kl_registr_scale" ... an unknown key is a typo
--set contact_mode=linear     contact_mode = "linear" is out of scope; only "quadratic" is adopted
--set capsules=1.0            flag "capsules" must be a boolean
--set k_stack_scale=nan       not a finite number: k_stack_scale = NaN ...
```

## 7.5 The A/B campaign — predictions written before the runs

Every prediction below was recorded with `--expect` before its run.

All energies below are each arm's own; see 7.2 on why they are not cross-arm
rankings. Metrics are `A -> B`.

| design | change | expected | measured | matched |
|---|---|---|---|---|
| 3HT | `k_stack_scale` 0.033 -> 0.2 | fewer stacks disturbed | stacks 0/16 -> 0/16 (already at the floor); E 96.1011 -> 96.1483 | **no** — unfalsifiable on this design, my error in picking it |
| 5HTA | `k_stack_scale` 0.033 -> 0.2 | fewer stacks disturbed, smaller worst rise | stacks 1/26 -> 1/26; worst rise 0.02751 -> 0.02830 nm (**worse**); E 3289.99 -> 3297.42 | **no** |
| 6HBC_prog | `k_stack_scale` 0.033 -> 0.2 | fewer stacks disturbed | stacks 1/32 -> **2/32** (worse); E 4571.57 -> 4588.93 | **no** |
| 5HTA | `kl_register_scale` 8 -> 0.5 | larger KL twist error | twist 17.16 -> 17.24 deg (+0.08 on all four loops) | yes, marginally |
| 3HT | `kl_register_scale` 8 -> 0.5 | larger KL twist error | twist 0.06 -> 0.06 deg, both loops pre-closed | **no** — nothing to move |
| Nanopore_8H_bKL | `capsules` on -> off | more hard clashes | hard **9 -> 29**, soft 197 -> 225 | **yes** |
| 6HBC_prog | `capsules` on -> off | more hard clashes | hard **1 -> 4** | **yes** |
| 5HTA | `twist_term` on -> off | torsion becomes a free sink; stacks worsen | stacks 1/26 -> **3/26** | **yes** |
| 5HTA | `plain_maxiter` 400000 -> 2000 | `iteration_cap`, not `converged` | `converged` -> `iteration_cap` at exactly 2000 iterations | **yes** |
| 5HTA | `curl_scale` 0.5 -> 2.0 | abnormal termination more likely | still `converged` (16576 iter) | **no** |
| 6HBC_prog | `curl_scale` 0.5 -> 2.0 | abnormal termination more likely | still `converged` | **no** |
| 6HBC_prog | `kl_bend_balance_k` 8e4 -> 8e3 | larger RMSD from built | RMSD 0.91618 -> 0.91316 nm (slightly **smaller**) | **no** |
| 5HTA | `min_bp` 6 -> 8 | different scored loop set; two-topologies warning | warning fired, but the loop set is UNCHANGED and **E fell 94%**, 3289.99 -> 192.36 — see below | partly, and it exposed a defect |

Six of the thirteen predictions were wrong and are reported as wrong:

* **`k_stack_scale` does not reduce stacks-disturbed on any design tried.** On
  3HT the metric is already 0/16 so the prediction was unfalsifiable there — my
  error in choosing the design. On 5HTA and 6HBC_prog the count is unchanged at
  6x the stiffness, and on 5HTA the worst rise change moves the *wrong* way
  (0.0275 -> 0.0283 nm). The knob is not mislabelled — it does rescale the
  stretch edges, and the energy rises as it should — but "stiffer stacks means
  fewer disturbed stacks" is not what the metric measures at these magnitudes.
* **Raising `curl_scale` did not produce the documented abnormal termination**
  on either 5HTA or 6HBC_prog. It *did* appear on `origami_base` during the
  export exercise (`curl_scale` 1.0, `capsules` off -> `abnormal`), and on 5HTA
  at `min_bp` 10, so the hazard is real but not reliably triggered by the scale
  alone on these designs.
* **Softening `kl_bend_balance_k` tenfold did not increase RMSD from built** on
  6HBC_prog — it fell slightly, 0.91618 -> 0.91316 nm. The term is doing
  something (the energy and the stack count both move) but not what I predicted;
  a weaker bend balance across the rigid KL evidently lets the structure settle
  marginally closer to its built geometry rather than further from it.
* **`kl_register_scale` on 3HT was unfalsifiable**: both its loops are
  pre-closed at 0.06 degrees of twist error, so there was nothing for a weaker
  restraint to worsen. The 5HTA run — where all four loops are genuinely open —
  is the informative one, and there the direction is right but the magnitude is
  small (+0.08 degrees for a 16x weaker restraint).

The `capsules`, `twist_term` and `plain_maxiter` predictions each had an
explicit mechanism behind them and each held. The `k_stack_scale` and
`kl_bend_balance_k` predictions were reasoning from a knob's name to a metric's
direction, and that is what failed — worth stating plainly, because it is the
kind of inference the panel makes easy and the metrics do not always support.

### Finding: `min_bp` silently removes KL restraints while the report keeps grading them

The `min_bp` 6 -> 8 arm on 5HTA reported the energy falling from 3289.99 to
192.36 — 94% — while the KL table still showed **4 loops with unchanged gaps**.
An energy that collapses while the loop count holds is the signature of a
restraint leaving the model while the scorer still measures it, so I chased it:

```text
min_bp   KLs built   KL bp sizes   scored   solved energy        term
     6           4  [6, 6, 6, 6]        4       3289.9887   converged
     7           4  [6, 6, 6, 6]        4        193.2145   converged
     8           4  [6, 6, 6, 6]        4        192.3623   converged
```

The loop set never changes. Itemising the built-geometry energy attributes the
whole difference to one term:

```text
term (built geom)   min_bp=6    min_bp=7
stretch            31628.6934    283.2183
TOTAL              31816.4785    471.0033       (every other term identical)
```

`build_case` gates the closing restraint on `loop_.pairs.len() < min_bp_kl` and
files the loop under `unrestrained_loops` instead. At 7, every 6 bp loop falls
below the floor and all four sets of KL edges are never appended to the model:

```text
min_bp    declared    unrestrained  restrained_open  check grades
     6           4               0               4             4
     7           4               4               0             4   <-- grades loops it does not restrain
     8           4               4               0             4   <-- grades loops it does not restrain
```

`RelaxationCase::restrained_open_loops()` exists for exactly this and its own
docstring calls itself "the denominator of the KLs formed / total metric" —
**and nothing calls it.** `analysis::report::check` iterates
`case.kissing_loops` unfiltered.

This is **faithful to Python**, whose `check` also iterates `case.kissing_loops`
without consulting `unrestrained_loops`, even though `pipeline.py` applies the
filter in two other places. So it is a reproduced upstream inconsistency rather
than a port defect, and changing it would be a parity break outside this track's
scope. But it makes `min_bp` the most dangerous knob on the panel: **a low energy
there means the restraints are gone, not that the structure improved.** It is
marked `ReproducedDefect`, warns in the panel, and its tooltip carries the
measurement. `min_bp_warns_that_it_can_silently_drop_kl_restraints` pins it.
Measurements: `examples/minbp_probe`, `examples/minbp_terms`,
`examples/minbp_unrestrained`.

**Left for the user to settle**, since it is upstream's inconsistency and not
mine to resolve unilaterally: whether `check` should filter by
`restrained_open_loops()` in both implementations.

## 7.6 What is verified by execution, and what is not

**Verified by execution** (CLI, examples, or tests, on real designs): the
override parser and all five refusals; the validated round trip; the non-finite
screen; thirteen A/B arms across four designs (3HT, 5HTA, 6HBC_prog,
Nanopore_8H_bKL), plus origami_base solved under edited flags in the export
exercise — five designs solved under edited flags in total; the A/B comparison and its
caveats; history bounds and non-destructive re-run; `.dat` and PDB provenance
stamps; the **Python** `.dat` round trip; TOML save/load in both directions
including reproduction of energy and iteration count; run-file recording and
reload of edited flags; re-export from a saved run using the run's flags.

**Compile-and-unit-test only — the GUI cannot run here** (`MTLCreateSystemDefaultDevice()`
returns NULL): every widget in the Parameters tab (`DragValue`, checkbox,
`contact_mode` combo, the `OptNum` override checkbox); the collapsing group
headers and the "show only what I have changed" filter; the live diff grid; the
Reset / Load .toml / Save .toml buttons and their file dialogs; the Re-run button
and its disabled states; the Compare tab's run list, `view` and `compare to`
buttons, metric grid, KL grid and Copy button; `show_run`'s scene rebuild; and
history clearing on design change.

**What to poke first on real hardware**, in order: drag one scalar and watch the
diff grid and the validity line; press Reset; Save .toml then Load .toml; Re-run
and check the Compare tab opens with both arms; press `view` on the older run and
confirm the viewer changes; then export a PDB and read its `REMARK 250` block.

# Phase 8 — coax_off parity and the self-contained KL template

Two user reports, one diagnosis, and the port was not at fault.

The user observed that `6HBC_prog` closes **0 of 5** kissing loops in this app but
5 of 5 in their Python repo. The diagnosis, measured before any Rust was written:
current Python at `adopted.toml`'s settings **also** gives 0/5 on `6HBC_prog`
(twist errors 80.2 / 17.3 / 17.4 / 17.4 / 17.2 deg against a 5 deg threshold), so
the port agreed with Python at the settings it was scoped to. The approved 5/5
came from a **different config** — `configs/coax_off.toml` — plus a x4 KL-diagonal
boost that existed upstream only as `DIAG = 4.0` inside
`scripts/series_revised.py`. `docs/term_reference.md` (~line 1120) documents that
as a reproducibility defect in the Python repo: the same config file run through
two runners gave 5/5 and 0/5, because only one runner carried the boost. Python
0.44.0 fixed it by promoting the boost to a real `kl_diag_scale` parameter. This
port had inherited the pre-fix situation by scoping to `adopted.toml`.

So Phase 8 is not a bug fix. It is a scope extension: three flags, the full
template chain, and the two surfaces that make both reachable.

## 8.1 Two terms were already ported — only the wiring was missing

The brief listed `kl_formed_rest` and `kl_diag_scale` as absent from
`config::Flags`. They were, but the TERMS were not: `solve/klformed.rs` (680
lines, carrying `formed_pose`, `retarget_welds` and `apply_formed_rest`) and
`model/kl_diag.rs` were both ported in Phase 1, with unit tests, and referenced
from nowhere but their parent module files and the out-of-scope flag list. So the
work was wiring, not porting — which is what the brief invited by asking that the
question be established rather than assumed.

Both modules' doc comments asserted they were off the adopted path and
contributed to no reference number. Those claims are now stale and were revised;
a comment asserting a term is unreachable, in a tree where it is reachable, is
worse than no comment.

## 8.2 `coax_chain` — the term is UNNECESSARY, and that is a measurement

`coax_off.toml` sets `coax_chain = false`. The brief asked whether "always off" is
already faithful, and required it be measured rather than assumed.

It is faithful. Python was run twice on two designs — once with
`coax_chain=False` passed explicitly, once with the kwarg (and its three
companions) removed entirely — and compared on edge-array identity plus energy at
built and both perturbed geometries:

| design | n_edges | sum_rest | sum_k | E(built) | E(0.02 nm) | E(0.10 nm) |
|---|---|---|---|---|---|---|
| 6HBC_prog | 2184 both | 2247.446912962905 both | 196422486.58537605 both | 2465917.7670658724 both | 2541419.8655651323 both | 4540583.376232915 both |
| origami_plus2 | 552 both | 529.2574207327755 both | 53651831.0 both | 577343.4256971036 both | 609583.595903737 both | 1030745.789273657 both |

Every `_n_*` counter also agreed, and every energy difference was **exactly** 0.0
— not "within tolerance". So the false-valued flag is a genuine no-op and never
implementing the term reproduces what `coax_off.toml` asks for.

**Decision: accept `coax_chain = false`, refuse `coax_chain = true` by name.**
That is an asymmetry the standing rule does not give `kl_seam` (where both values
are refused), and it is earned by the measurement above rather than by preference.
Accepting `false` is what makes `coax_off.toml` loadable without implementing a
term the config does not switch on; accepting `true` would report a term that was
never built, which is the defect the adopted-path contract exists to prevent. The
flag is in `NOT_KNOBS` — a checkbox offering a `true` the reader refuses would be
a control with a trap in it.

Recorded for whoever ports it later: `coax_off.toml`'s header says that with the
term ON the clasp is held open (twist error 23.56 against 4.13 off), so it is not
a term to enable casually.

## 8.3 `kl_diag_scale` — read back what arrived, never what was asked for

Wired into `build_solve_model` at the END of the KL work, matching Python's
position (`pipeline.py:1356`, between the KL register block and bend balance). The
ordering is load-bearing and the upstream warning is specific: the two
match-by-value rescales above key on stiffness VALUES, and `K_KL_PHYSICAL`
(3.0e4) collides with one of those match values, so applying the multiplier during
construction delivers edges an order of magnitude below what was asked for.

Delivered stiffness is **read back off the model** into `DiagReport`, per the
standing rule on this project. Against Python, on all six fixtures:

| fixture | KL diagonals | k before | k DELIVERED | E built before | E built after |
|---|---|---|---|---|---|
| origami_base | 0 | — | — | 142.797573 | 142.797573 |
| origami_plus2 | 10 | 30000.0 | 120000.0 | 577343.425697 | 1640689.571848 |
| 3HT | 0 | — | — | 269.412687 | 269.412687 |
| 5HTA | 40 | 30000.0 | 120000.0 | 115680.210091 | 170812.512173 |
| 6HBC_prog | 50 | 30000.0 | 120000.0 | 2465917.767066 | 6869842.848807 |
| Nanopore_8H_bKL | 0 | — | — | 131704.077966 | 131704.077966 |

`6HBC_prog`'s **120000.0** is the approved run record's `diag_k` exactly. Three
fixtures have no KL diagonals at all (their loops carry rungs only, or the phase
gate stripped the diagonals), and on those the boost is a verified no-op rather
than an error — a case worth having in the table, because a report showing "boost
applied" on a design with nothing to boost would be misleading.

The edge SET is asserted, not just its count: `tests/phase8_parity.rs` compares
the boosted `(u, v)` list against Python's index for index. A term pricing the
right physics on the wrong edges can still land on a plausible total.

## 8.4 `kl_formed_rest` — rests, not coordinates

Wired at Python's position (`pipeline.py:1337`), at TOP LEVEL and after every term
that appends edges. Both constraints are Python's own, and its comments record why:
the fixture, half-rigid and stem-brace terms create the welds this retargets, so
running earlier would miss them; and the bend-balance site records a defect where
a block nested inside another flag's conditional left the term unbuilt, with
byte-identical energy as the only tell. `phase8_parity.rs` asserts against exactly
that failure mode (`the_formed_rest_flag_reaches_the_assembly`).

Against Python on all six fixtures — welds retargeted, median rest before and
after, and the built energy:

| fixture | closed/open loops | welds | median rest A | E built before | E built after | idempotent |
|---|---|---|---|---|---|---|
| origami_base | 1 / 0 | 72 | 16.9035 -> 16.9394 | 70.818421 | 142.797573 | yes |
| origami_plus2 | 0 / 1 | 74 | 17.0066 -> 17.0066 | 577345.966735 | 577343.425697 | yes |
| 3HT | 2 / 0 | 144 | 16.9035 -> 16.9177 | 238.231835 | 269.412687 | yes |
| 5HTA | 4 / 0 | 288 | 16.9035 -> 17.1006 | 31816.478466 | 115680.210091 | yes |
| 6HBC_prog | 4 / 1 | 365 | 17.0066 -> 17.1480 | 2382061.656703 | 2465917.767066 | yes |
| Nanopore_8H_bKL | 19 / 2 | 1508 | 17.2215 -> 17.2488 | 131385.857099 | 131704.077966 | yes |

The built energy RISES substantially, which is correct and not a regression: the
rests now ask for a formed geometry the layout does not have, and closing that gap
is the solve's job. Energy is not comparable across a flag change (standing rule
6), and the incomparability flag Phase 7 added still applies.

The pose relaxation is iterative, so its ITERATION COUNT is deliberately not
asserted — two row-sum solvers need not take the same path, which has been the
standing rule since Phase 0. The converged pose and the resulting rests are what
parity means here, and the AFTER median is compared at 1e-6 relative for the same
reason (stated at the assertion). Idempotence is asserted directly: applying the
retarget twice moves no rest by more than 1e-12, on every fixture, which is why
the assembly needs no state guard for this term — Python has none either.

**A capped pose is reported, not swallowed.** `AssemblyState::kl_formed_rest`
carries the `PoseReport`, and the CLI prints "DID NOT CONVERGE ... treat this
run's KL numbers as suspect" when it did not. Python emits a `RuntimeWarning`
there; the same fact needed a place to live on this side.

## 8.5 `kl_stem_k` — and a dumper bug worth recording

`coax_off.toml` and `dovetail.toml` both soften the stem braces from the library's
5.0e4 to 3.0e3 (17x) through `[constants]`, which Python implements as a runtime
module rebind. Rust reads constants at the use site and cannot rebind them, and
`Config::check_constants` refuses any `[constants]` value disagreeing with the
compiled one — deliberately, since honouring such a value silently as a no-op is
the exact defect the schema exists to prevent.

But `build_solve_model` already takes `kl_stem_k`, whose `None` means "use the
constant", so the config's intent is expressible exactly. `apply_constants_to_flags`
routes the value onto that flag, and `check_constants` skips the entry. A config
that sets BOTH spellings to different values is an error rather than a precedence
question.

**It does reach the construction.** Measured, both arms explicit:

| design | braces | edges at 3.0e3 | edges at 5.0e4 | sum_k at 3.0e3 | sum_k at 5.0e4 |
|---|---|---|---|---|---|
| origami_base | 16 | 16 | 58 | 51617955.0 | 52369955.0 |
| 3HT | 32 | 32 | 116 | 74533663.0 | 76037663.0 |
| 6HBC_prog | 75 | 64 | 274 | 196422486.585 | 199436966.090 |

3HT's difference is 32 x 47000 = 1504000 exactly, which is the 32 braces moving.
(The `edges at 5.0e4` column is larger because `KL_HALF_K` is numerically equal to
`KL_STEM_K` — `kissing_loop.rs` already records that collision, and it is why the
selector is a count rather than an identification.)

**The dumper bug.** The first version of `dump_stem_k` let its "library default"
arm read `KLM.KL_STEM_K` rather than passing a value. `coax_off_flags()` calls
`apply_constants` first, which rebinds that attribute process-globally to 3000.0 —
so both arms recorded 3000.0, both reported identical energies, and the whole
measurement was vacuous while appearing to pass. Fixed by snapshotting the
constant at import (`KL_STEM_K_LIBRARY`) and passing both arms explicitly. Worth
recording because the failure was silent and the output looked like agreement.

## 8.6 The template chain, and the two Python bugs at its head

`build_case` now implements all four `kl_template_source` values. Two pieces were
genuinely missing from the Rust tree — `KL_DEPOSITED_INTRA_NM` and
`kl_template_intra` — while the three deposited constants were already present, as
the brief said.

**Handedness is hoisted above the chain.** A deposited template is index-free and
carries no chirality; the coarse branches happen to supply both from one loop.
Python records two bugs at this exact site: the first version set the template and
left the handedness source unset (so `ChiralityTerm` raised "no formed KL to take
a chirality reference from"), and the second attached the fix to only the LAST of
the three deposited-family branches, so two of them still raised. Hoisting makes
both unrepresentable.

**Python's own unreachable-branch defect is guarded by a test.** An earlier Python
version used the family-membership test as the HEAD of the chain, which made the
three variant arms attach to the handedness block instead and left them
unreachable — every setting produced a byte-identical model, and the tell was
identical built energy for all four. `all_four_template_sources_build_and_they_differ`
asserts the four energies are pairwise distinct on a design whose loops are all
open. Measured built energies on 6HBC_prog: 2465917.767066 / 2454010.499578 /
2454841.453778 / 2461309.695448 — four distinct values, all matching Python to
1e-10 relative.

Three of the six fixtures DO give identical energies across all four sources, and
that is correct rather than the defect: `origami_base` and `3HT` have zero open
loops so the template is never applied, and `Nanopore_8H_bKL`'s phase gate strips
every non-rung entry. The test is therefore run on `6HBC_prog` and `5HTA`, the two
where the template is load-bearing.

**`coarse+intra` borrows a reference like the coarse path does.** A first version
required a formed loop in the design itself, which refused `6HBC_prog` — all five
of its loops are open — where the plain coarse path handles it by lifting from the
reference design. It now falls back the same way, and needs a reference for the
same reason: its cross-half base is a coarse lift.

**One divergence, stated.** On the deposited family with NO reference, Python's
`build_case` succeeds and then `build_solve_model` raises from its very last
statement, because `ChiralityTerm::for_case` still wants a formed loop. That term
attaches to the BENDABLE model Python returns, not to `case.model`, which is what
the adopted path relaxes — and this port never attached chirality to `case.model`
either (`pipeline.rs` has recorded that since Phase 1). Measured on 5HTA: forcing
the raise leaves `case.model` byte-identical (E 115680.210090576031, 1672 edges,
sum_k 150425773.0) to the run where it does not raise. So a deposited-family build
with no reference SUCCEEDS here where Python refuses, and the two agree on every
number the adopted path uses. The divergence is in what Python declines to hand
back, not in what either computes. `PORT_NOTES.md` carries this.

## 8.7 The approved 5/5, reproduced

Through the Rust CLI:

```
rnatwine relax Pyfurnace_revised/6HBC_prog/6HBC_prog.dat \
    --config RNAtwine/configs/coax_off.toml \
    --reference Pyfurnace_revised/3HT/3HT \
    --set kl_diag_scale=4.0
```

| quantity | run record | Python, re-measured | **Rust** |
|---|---|---|---|
| energy | 924.8986 | 924.893496 | **924.888471** |
| iterations | 7881 | 8387 | 9316 |
| grad norm | 0.4896 | 0.3324 | (converged) |
| termination | converged | converged | **converged** |
| KL formed | 5/5 | 5/5 | **5/5** |
| twist errors (deg) | 3.6 / 0.8 / 0.8 / 0.8 / 0.8 | 3.595 / 0.765 / 0.772 / 0.766 / 0.752 | **3.574 / 0.765 / 0.771 / 0.765 / 0.754** |
| delivered diag_k | 120000.0 | 120000.0 | **120000.0** |
| rung closed (median) | 10.21 | 10.206 | 10.203 |
| hard clashes | — | 1 | 1 |
| stacks disturbed | — | — | 0/32 |

Rust against the re-measured Python: **5.4 parts per million** on converged
energy (924.888471 vs 924.893496), and every per-KL twist error within 0.021 deg.
The iterate path differs — 9316 against 8387 — which is expected and has been the
standing rule since Phase 0: two L-BFGS-B implementations are judged on the
converged energy and the metrics, never on the path.

Without the boost the fold also reaches 5/5, at E 917.362726 and twist
4.121 / 0.838 / 0.844 / 0.838 / 0.823. So the boost is not what closes the loops
here — the coax_off flag set is — but it is what reproduces the approved energy,
and the clasp's twist improves from 4.12 to 3.57 deg with it.

## 8.8 Configs shipped

| config | flags | status |
|---|---|---|
| `adopted.toml` | 10 | ships (unchanged) |
| `coax_off.toml` | 14 | **ships** — reproduces the approved 5/5 |
| `variant_curl1.toml` | 10 | **ships** |
| `boxes_nocurl.toml` | 9 | **ships** |
| `dovetail.toml` | 24 | **BLOCKED** |

`dovetail.toml` names eight flags still out of scope: `cx_linker`,
`dovetail_braces`, `junction_twist`, `junction_twist_soft`,
`junction_twist_window_deg`, `kl_bulge_template`, `stack_joins`, `stack_joins_k`.
It is refused by name, as the contract requires — absent, not greyed out. Its
`KL_STEM_K` override would now route correctly, so those eight terms are the whole
remaining gap.

## 8.9 The folder browser's heuristic is deleted

The user asked that the 3HT reference "not need to be referred to all the time".
The browser's `Loadability::NeedsReference { offer }` carried a single sibling
chosen by a **"smallest self-sufficient design in this folder"** rule. That rule
was invented in Phase 6, not measured: nothing upstream says the smallest sibling
is the right template donor, and a template sets the rest lengths every KL
restraint pulls towards. It is gone, not refined.

`Loadability::NoClosedLoop` replaces it and carries a LIST of candidates with no
pick. Both routes are named with their measured consequence, and neither is
preselected. The substantive consequence: a design with no closed loop is now
loadable unconditionally, because the deposited route needs no sibling and no
folder context — under the old rule an empty candidate list meant "not loadable".
`use_offered_reference`, the checkbox governing whether the invented pick was
applied, is deleted: a switch over a choice that no longer happens is a control
with nothing behind it.

`ReferenceOffer` became `ReferenceCandidate`, and its `rationale` field became
`what` — a description (`"262 nt, template from closed KL 0_1"`) rather than a
justification for having been selected. A test asserts no candidate description
contains "smallest" or "best".

## 8.10 The 6HBC_prog table, through the Rust CLI

All rows executed; twist errors in degrees, per KL.

| run | energy | termination | iter | KL | twist errors |
|---|---|---|---|---|---|
| `adopted`, ref 3HT | 4571.573056 | converged | 6609 | **0/5** | 80.61 / 17.21 / 17.32 / 17.34 / 17.27 |
| `coax_off`, ref 3HT | 917.362726 | converged | 9050 | **5/5** | 4.12 / 0.84 / 0.84 / 0.84 / 0.82 |
| `coax_off` + diag x4, ref 3HT | **924.888471** | converged | 9316 | **5/5** | 3.57 / 0.77 / 0.77 / 0.77 / 0.75 |
| adopted, `coarse`, NO ref | — | build FAILS | — | — | no template without a reference |
| adopted, `deposited`, NO ref | 9237.919763 | **abnormal** | 8131 | 0/5 | 6.85 / 14.08 / 14.16 / 14.17 / 14.15 |
| adopted, `deposited+intra`, NO ref | 7087.854551 | **abnormal** | 6481 | 0/5 | 14.21 / 11.21 / 11.28 / 11.30 / 11.28 |
| adopted, `coarse+intra`, NO ref | — | build FAILS | — | — | its base is a coarse lift |
| adopted, `coarse`, ref 3HT | 4571.573056 | converged | 6609 | 0/5 | 80.61 / 17.21 / 17.32 / 17.34 / 17.27 |
| adopted, `deposited`, ref 3HT | 9237.919763 | abnormal | 8131 | 0/5 | 6.85 / 14.08 / 14.16 / 14.17 / 14.15 |
| adopted, `deposited+intra`, ref 3HT | 7087.854551 | abnormal | 6481 | 0/5 | 14.21 / 11.21 / 11.28 / 11.30 / 11.28 |
| adopted, `coarse+intra`, ref 3HT | 3720.459993 | converged | 10191 | 0/5 | 18.55 / 14.65 / 14.74 / 14.76 / 14.75 |

Against Python's measurements of the same four sources at adopted settings
(80.2/17.3x4, 7.0/14.1x4, 14.7/11.5x4, 18.5/14.9x4) every row agrees to within
0.5 deg on the clasp and 0.3 deg on the body loops — two different L-BFGS-B
implementations landing in the same basin. The template rows are identical with
and without the reference for the two deposited families, which is the
index-freeness claim holding: those templates do not read the reference at all.

**Two results reported as found rather than smoothed.** The `deposited` and
`deposited+intra` folds terminate **abnormal**, not converged, and standing rule 5
says a non-converged run is not a success whatever its energy says. And
`coax_off` + boost + `deposited` (no reference) gives **0/5** at E 1515.390573 —
so the deposited template does not substitute for the coarse one in the approved
recipe. Both facts support keeping `coarse` the default.

## 8.11 No-reference folds, through the Rust CLI

The four designs the brief names, with no `--reference` anywhere:

| design | template | built | solved | KL formed | energy | note |
|---|---|---|---|---|---|---|
| 6HBC_prog | deposited | yes | abnormal | 0/5 | 9237.919763 | 4 hard clashes |
| 5HTA | deposited | yes | converged | 0/4 | 8653.790606 | twist ~14.0 x4 |
| 5HTB_3X | deposited | yes | converged | 17039 iter, 0/12 | 25974.559347 | twist ~14.0 x12 |
| origami_plus2 | deposited | yes | converged | **1/1** | 57.270962 | twist 3.65 |

All four **build and fold with no reference**, which is the user's request
satisfied. `origami_plus2` closes its single loop. The other three do not close
theirs at adopted settings under a deposited template — consistent with Python,
which records 0/5 for every template source on 6HBC_prog at those settings, and
with `series_revised.py`'s own note that `deposited` recorded 1/5 where the
approved runs got 5/5.

## Decisions

1. **`coax_chain` accepted as `false` only, and documented rather than ported.**
   Justified by identity across two designs and three geometries, not by
   preference. `true` is refused by name.
2. **`kl_stem_k` routed from `[constants]` onto the flag**, rather than teaching
   the reader to rebind a constant it cannot rebind. Disagreeing spellings are an
   error.
3. **`coarse` remains the default** for `kl_template_source`. The approved 5/5
   used it, `series_revised.py` moved its own default back to it, and this phase
   measured `coax_off` + `deposited` at 0/5.
4. **`kl_template_source` lives on `Flags`** despite being a `build_case`
   argument rather than a `build_solve_model` one, because `Flags` is what the CLI,
   the app and the run file all carry — a template choice that did not round-trip
   through the run file would reload as different physics. It is the second knob
   marked `changes_the_case`.
5. **A new `Kind::EnumChoice`** rather than making the field a `String`. Binding a
   combo to `&mut String` would need a parse every frame and could hold an invalid
   value between frames; as an enum the invalid state is unrepresentable.
6. **The browser's heuristic deleted, not improved.** Both routes presented,
   neither picked, and the candidate descriptions are forbidden from ranking.
7. **`AssemblyState` travels with `Solved`.** The delivered KL-diagonal stiffness
   and the formed-rest pose convergence are facts about the solved model that are
   not recoverable from the coordinates or the flags — a boost that did not arrive
   looks exactly like one that did unless the delivered value is read back.
8. **The x4 boost is NOT written into `coax_off.toml`.** The shipped file is the
   user's, and upstream does not carry the boost there; it is supplied as a
   parameter, and `the_coax_off_config_loads_and_carries_the_recipes_flags`
   asserts the config does not carry it so the recipe is not mistaken for "just
   load the config".

## Unresolved

1. **`dovetail.toml` needs eight out-of-scope terms** (8.8). Nothing in this phase
   moves it.
2. **`deposited` and `deposited+intra` terminate `abnormal` on 6HBC_prog** in both
   languages at adopted settings. Not diagnosed. The termination is reported
   rather than the energy being quoted as if converged.
3. **Python refuses a deposited-family build with no reference** where this port
   succeeds (8.6). The models agree byte for byte; only Python's last statement
   differs. Not "fixed" on either side — the asymmetry is documented, since
   changing Python is out of bounds and matching its refusal would remove the
   capability the user asked for.
4. **The clasp's twist error under `coax_off` + boost is 3.574 deg in Rust against
   3.595 in Python.** Inside the 5 deg threshold on both sides and consistent with
   two optimisers in one basin, but it is a real 0.021 deg difference and not
   asserted as parity.

## 8.12 What is verified by execution, and what is not

**Verified by execution** (all measured this phase, on this machine):

* the three flags' parity against Python on all six fixtures — `kl_formed_rest`
  (welds, medians, idempotence), `kl_diag_scale` (edge set, delivered stiffness,
  energy), `kl_stem_k` (brace counts and stiffness sums both arms);
* `coax_chain = false` identical to the flag being absent, on two designs at three
  geometries, energy differences exactly 0.0;
* all four `kl_template_source` variants, built energy to 1e-10 relative against
  Python, and pairwise distinct on the two designs where the template is used;
* the approved 5/5 through the Rust CLI at E 924.888471 (5.4 ppm against Python),
  and the same result reached again after a `--save-config` round trip;
* four designs building AND folding with **no reference design** (8.11);
* four of five shipped configs loading through the CLI; `dovetail.toml` refused by
  name on eight out-of-scope flags;
* `rnatwine discover` on both real layouts, 0 mismatches on 11 designs, now
  checking every route it presents including the deposited one;
* the run-file and config round trip carrying `kl_template_source`,
  `kl_formed_rest`, `kl_diag_scale`, `coax_chain` and `kl_stem_k`, reproducing
  E 1515.390573 and E 924.888471 bit for bit on reload;
* `cargo test --workspace --release`: **673 passing, 0 failing** (floor was 656),
  plus **11 ignored** all passing — the new one being
  `the_coax_off_recipe_closes_five_of_five_on_6hbc_prog`, which also asserts the
  adopted path still gives 0/5 on the same design;
* zero build warnings on a clean workspace rebuild;
* `scripts/bundle_macos.sh`, and the bundle installed to
  `RNAmodeling/RNAtwine.app` (codesign verifies).

**Compile-and-unit-test only** — this machine has no Metal device, so
`MTLCreateSystemDefaultDevice()` returns NULL and the GUI aborts on launch
(confirmed again this phase: `Abort trap: 6`, exit 134). Nothing below has been
seen running, and no screenshot of it exists:

* the `kl_template_source` **combo** in the Parameters tab, including the
  `Kind::EnumChoice` widget arm and its "no reference needed" / "needs a formed
  loop or a reference" badge;
* the `kl_formed_rest` **checkbox** and the `kl_diag_scale` **OptNum** override
  widget;
* the Browser tab's two-route presentation — the amber banner, the per-row
  "no closed loop of its own — pick a KL template" label, the sibling list, and
  the **"switch to deposited"** button;
* the status line `adopt_from_browser` writes for a design with no closed loop.

Each of those is exercised by a unit test on the data behind it
(`knobs::tests::the_template_source_combo_writes_through`,
`discover::tests::a_design_with_no_closed_loop_gets_both_routes_and_no_pick`,
`..._is_loadable_without_any_sibling`), and the CLI drives the same
`session::solve_blocking` the GUI drives — so the physics is verified by
execution even where the widget is not.

---

# Phase 9 — the baked 3HT motif

## What this phase corrects

Phase 8 built the `kl_template_source` enum and surfaced it as a combo box plus a
two-route chooser in the Browser. The physics was right and stays. The
**interaction** was wrong: the user had asked twice for something simpler.

> "the KL template 3HT it should not need to be referred to all the time, we were
> meant to extract those coordinates to the program"

and, on seeing Phase 8's result:

> "now it's asking for a KL template! No, I supplied one, the 3HT model has it, no
> user supplied one is required, we just use 3HT, it's the template until I
> provide a better one. My intention was to just hard code the values we measure
> from 3HT as the motif."

So 3HT's measured motif is now a built-in constant, `--reference` is an override,
and no surface asks anything to do the ordinary thing. The Phase 8 machinery is
retained as the override path — nothing was deleted for being unused, only for
having no remaining production construction (see the `NoClosedLoop` note below).

## The motif, measured — and a correction to the brief

Three constants in `rnatwine-core/src/model/kissing_loop.rs`:

```rust
pub const KL_3HT_RUNG_NM:   f64 = 1.022_160_000_000_002;
pub const KL_3HT_DIAG_A_NM: f64 = 1.267_819_763_859_528_5;
pub const KL_3HT_DIAG_B_NM: f64 = 0.832_646_181_981_227_2;
```

`kl_template_3ht(6)` returns 16 entries in Python's exact order: six rungs
`('i',k)-('j',k)`, then A,B,A,B... per k for the ten diagonals.

**Which entry each constant is**, since "one value per family" does not say and
every entry in a family is a different bit pattern: the rung is `0_1` entry 0
(`3ff05ac471b4784b`); the two diagonals are `0_1`'s **k=2** occurrence, entries 10
and 11 (`3ff448fd606ffc63`, `3feaa5099b17f4d2`) — not the k=0 pair, which an
initial doc comment implied. Any entry in the family would have served; these are
the ones embedded, and all three sit inside the sub-1e-15 nm band below.

**The brief said the two closed KLs give bit-identical results with a maximum
difference of exactly 0.0. That is not what they give.** Measured at full `f64`
precision on 3HT's `0_1` and `0_2`:

| comparison | max difference | entries bitwise equal |
|---|---|---|
| `0_1` vs `0_2` | 1.332e-15 nm | **0 of 16** |
| within `0_1`, the six rungs | 4.441e-16 nm | 3 distinct bit patterns |
| baked vs `0_1` | 8.882e-16 nm | — |
| baked vs `0_2` | 8.882e-16 nm | — |

The cause is arithmetic, not geometry: `kl_template` computes each rest length
from its own `norm` over different coordinates, so a family is not internally
uniform even within one loop. A builder emitting one value per family therefore
**cannot** be bit-identical to a live lift, and a strict bit-identity test cannot
pass. `phase9_baked_motif.rs` asserts a few-ULP bound (`ULP_TOL_NM = 4e-15`, three
times the observed worst case) plus **exact** equality on entry order and slot
pairs, which are integers. It also asserts the worst difference is `> 0.0`, so a
future change that made bit-identity true would fail the test rather than quietly
invalidate this note.

`KL_TARGET_NM = 1.0222` is the rung rounded to five significant figures. The gap
is 4.0e-5 nm — **1.80e11 ULPs** of bit-pattern distance, eleven orders of magnitude
more separation than the six-ULP spread within the motif itself. (An initial doc
comment said "90 orders of ULP", which is not a derivable metric under any reading;
corrected.) The two are used for different things — one is the formed-test target,
the other a rest length. `the_rung_constant_is_not_kl_target_nm` pins it.

## Resolution order

```
1. an explicit kl_template_source family          (Phase 8's enum)
2. an explicit --reference / reference design
3. a closed KL in the design itself
4. THE BAKED 3HT MOTIF                            <- terminal, never an error
```

**Decision: 3 stays above 2, contrary to the brief's literal (b) then (c).** The
brief put an explicit reference above the design's own loop. Python's chain has
the own-loop branch first, and for all six parity fixtures the point is moot —
`origami_base` references *itself*, and the three registry designs with a
recorded reference have no closed loop of their own, so the two orderings differ
on nothing that exists. Reordering would have diverged from Python with nothing
measured behind it, so the port keeps Python's order. An explicit `--reference`
still overrides the baked default, which is the case the brief was protecting.

**Precedence is load-bearing and is tested.** Five registry designs have their own
closed loop, and their motifs differ from the baked values by:

| design | max deviation from the baked motif |
|---|---|
| `Box_straight_lids`, `Box_straight_flexible_lids` | 3.425e-03 nm |
| `Nanopore_8H_bKL` | 3.044e-03 nm |
| `origami_base` | 2.242e-03 nm |
| `interlinked_longer_stem_ss_assembly` | 5.441e-04 nm |
| `multilayer_interlinked` | 5.552e-07 nm |

`a_designs_own_closed_loop_wins_over_the_baked_default` asserts both that the
provenance says "own loop" **and** that the values genuinely differ by at least
the measured amount — a test checking only the label would pass if the numbers
were silently replaced.

## `origami_plus2`, the exception

Its recorded reference is `origami_base`, whose motif differs from the baked one
by 2.242e-03 nm. Both routes, measured:

| run | energy | termination | KL | RMSD nm | clashes | stacks |
|---|---|---|---|---|---|---|
| `--reference origami_base` | **48.189811** | converged | 1/1 | 1.106942 | 0 | 0/8 |
| no reference (baked motif) | 48.180253 | **abnormal** | 1/1 | 1.101537 | 0 | 0/8 |

**The Phase 0 golden is 48.189811 converged, and it is intact.** An explicit
reference wins over the baked default, so the fixture and its goldens are
untouched. The bare run is recorded for completeness and is *not* a substitute:
its termination is `abnormal`, and by standing rule 5 that is not success.

## The coax_off reproduction, and a difference that is NOT the motif

`coax_off.toml` + `kl_diag_scale=4.0` on `6HBC_prog`:

| run | energy | termination | KL formed | diag_k | twist errors, deg |
|---|---|---|---|---|---|
| `--reference 3HT` | **924.888471** | converged | **5/5** | **120000.0** | 3.574 / 0.765 / 0.771 / 0.765 / 0.754 |
| no `--reference` | 925.048341 | converged | **5/5** | **120000.0** | 3.590 / 0.764 / 0.770 / 0.764 / 0.751 |

The referenced arm reproduces Phase 8 **exactly**, every figure. The unreferenced
arm does not: 925.048341 against 924.888471, a gap of 0.16 (1.7e-4 relative), with
6669 iterations against 9316.

**This was investigated rather than accepted, and it is not the baked motif.**
Three measurements, all in `examples/phase9_probe.rs` and
`examples/phase9_sensitivity.rs`:

1. The register **pose** template — the rigid-body 3D coordinates
   `register_templates` lifts, which rest lengths cannot supply — is identical in
   both arms: `present=true, n_bp=6, open=5, closed=4`. The reference is not
   reaching the pose path differently.
2. The assembled `coax_off` models agree to round-off: 2184 edges both, rest sums
   `2.24744691296290057e3` vs `2.24744691296290102e3`, identical stiffness sums,
   and energy at the built geometry `6.86984284880748857e6` vs
   `6.86984284880748671e6` — **2.7e-16 relative**. They are the same model.
3. The control that settles it: fold the same design under the baked motif
   perturbed by **one ULP** per entry (2.220e-16 nm, smaller than the 0_1/0_2
   difference), changing nothing else.

| arm | template delta vs baked | energy | iters | termination |
|---|---|---|---|---|
| baked | — | 925.048341 | 6669 | converged |
| baked + 1 ULP | 2.220e-16 nm | 924.898934 | 8683 | converged |
| reference 3HT `0_1` | 8.882e-16 nm | 924.888471 | 9316 | converged |

A one-ULP input change moves the converged energy by **0.149** — 93% of the
observed 0.16 gap. The conclusion: this design's L-BFGS-B path is sensitive to
last-bit changes in the KL rest lengths, and 0.16 is that sensitivity, not a
consequence of baking the motif. **All four metrics agree across the arms** —
5/5 formed, delivered diag_k 120000.0, 0 stacks disturbed, twist errors matching
to 0.016 deg — which is what "the physics is unchanged" means here. Energy alone
would have been the wrong thing to read (standing rule 3).

## Fold everything with no reference and no template flag

`examples/phase9_fold_all.rs`, adopted flags, defaults only. Numbers from one
execution, written to `phase9/fold_all_no_reference.tsv`.

| design | n_nt | motif resolved to | energy | termination | KL | clashes | RMSD nm | stacks |
|---|---|---|---|---|---|---|---|---|
| origami_base | 194 | own closed KL 1 | 48.015943 | converged | 1/1 | 0 | 0.006743 | 0/8 |
| origami_plus2 | 198 | baked 3HT (default) | 48.180253 | **abnormal** | 1/1 | 0 | 1.101537 | 0/8 |
| 3HT | 262 | own closed KL 0_1 | 96.101070 | converged | 2/2 | 0 | 0.119393 | 0/16 |
| 5HTA | 544 | baked 3HT (default) | 3289.997832 | converged | 0/4 | 0 | 0.541071 | 1/26 |
| 5HTB_3X | 1312 | baked 3HT (default) | 9880.212848 | **abnormal** | 0/12 | 0 | 1.397641 | 3/50 |
| 6HBC_prog | 720 | baked 3HT (default) | 4573.186833 | converged | 0/5 | 1 | 0.826141 | 2/32 |
| Box_straight_flexible_lids | 2385 | own closed KL 0_1 | 2274.699285 | converged | 18/20 | 8 | 1.939098 | 22/119 |
| Box_straight_lids | 2344 | own closed KL 0_1 | 2161.083577 | converged | 17/20 | 13 | 1.992518 | 18/106 |
| Nanopore_8H_bKL | 2573 | own closed KL 0_2 | 3055.513644 | converged | 19/21 | 9 | 0.420067 | 8/125 |
| interlinked_longer_stem_ss_assembly | 2960 | own closed KL 0_1 | 2629.858611 | **abnormal** | 30/33 | 6 | 0.858947 | 3/164 |
| multilayer_interlinked | 2952 | own closed KL 0_1 | 2497.999782 | converged | 30/33 | 4 | 0.982868 | 4/164 |

**Eleven of eleven build and fold with nothing supplied** — the headline claim of
the phase, and the thing that was impossible before it. Read the table honestly
though: three terminate `abnormal`, and the KL-formed counts at adopted settings
are what they were before (`6HBC_prog` reaches 5/5 only under `coax_off`, as
Phase 7 established). Those are pre-existing results, not Phase 9 outcomes — the
phase changed where the template comes from, not the physics.

## Stopping the asking

* **Browser row.** The `Loadability::NoClosedLoop` arm — amber label, "pick a KL
  template", the two named routes, the sibling list, the "switch to deposited"
  button — is gone. Every readable design is `Ready`, blue, and names the motif it
  resolved to. Siblings still appear as *overrides* on a baked-default row, none
  preselected.
* **`Loadability::NoClosedLoop` and the `NoClosedLoop` struct: DELETED.** Once
  every readable design became `Ready`, **no production path constructed the
  variant** — the only remaining construction was in a unit test that existed to
  assert the variant was loadable, i.e. a test of the type's own presence. (Said
  precisely because "never constructed" was the justification first written down
  and it was not accurate: `grep` showed the test line.) Standing rule 2 says
  out-of-scope terms are absent rather than greyed out, and a variant reachable
  only from a test asserting its own existence is the same defect one level up. Its
  candidate list moved onto `Design::references`, where it is an override list
  rather than a prerequisite.
* **Load path.** The "CHOOSE a KL template" status line is gone. One `Ready` arm
  reports the provenance and, when an override is active, says which.
* **CLI `discover`.** "NEEDS A REFERENCE" is gone, as is the two-route printout.
  A baked-default row now prints the runnable command as-is plus the available
  overrides. The summary counter was **wrong on first attempt** — it counted every
  `Ready` design as "with a motif of their own" and printed "9 with a motif of
  their own, 3 on the baked default" out of nine designs; fixed to exclude
  baked-default rows, now "6 with a motif of their own, 3 on the baked 3HT
  default, 0 will not build".
* **`Scan::needing_template_choice` -> `Scan::on_baked_default`.** Third name for
  this predicate: `needing_reference` (a requirement a heuristic then guessed at),
  `needing_template_choice` (a question put to the user), and now a statement of
  which motif the design uses. Being in the list gates nothing.
* **Retained as an override:** the `kl_template_source` combo in Parameters, and
  `--reference` / `--kl-template` on the CLI. That is the "until I provide a
  better one" case, and it is exactly where a deliberate choice belongs.

## A genuine bug this introduced, caught by an existing test

`Design::can_be_a_reference` tested `n_declared_kl > 0 && Ready(_)`. `Ready` used
to mean "self-sufficient", so that was equivalent to "has a motif of its own".
Once every readable design became `Ready`, **`5HTA` qualified as a donor and was
listed as a candidate for itself**. Caught by
`every_reference_candidate_is_itself_buildable_and_declares_a_loop`, which
asserts `assert_ne!(c.name, d.name)` rather than trusting the filter. Fixed with
a third clause: `!t.is_baked_default()`. A design whose own template is the baked
motif has nothing to lend — borrowing from it would deliver the default the
borrower already has, dressed as a choice.

## Provenance was lossy in `coarse+intra`, and is not now

`TemplateSource::CoarseIntra` reported the same thing whether its cross-half base
was a real lift or the baked fallback. It is now `CoarseIntra { baked_base: bool }`,
and `is_baked_default()` returns true for `baked_base: true` — a caller asking "is
this the built-in default?" must be told yes, since the cross-half rests *are* the
baked motif. Answering by variant name rather than by where the numbers came from
would have made reported provenance depend on which flag was set. Found by the
Phase 8 parity test below.

## Phase 8 parity test: the assertion had to change, deliberately

`a_design_with_no_closed_loop_builds_with_no_reference_under_a_deposited_template`
asserted a two-way equality — Rust builds exactly when Python builds. Phase 9
breaks that on purpose: `5HTA/coarse` with no reference now succeeds where Python
raises "no formed KL available for a template".

Renamed to
`everything_python_builds_with_no_reference_rust_builds_and_extras_are_the_baked_motif`
and made **one-way**: everything Python builds, Rust must build with the same
template; where Rust builds more, the source must be the baked fallback and the
family must be coarse or coarse+intra. Extra successes are constrained rather than
tolerated, so an unrelated future divergence still fails.

## The display-staleness bug (reported separately, fixed here)

Reported as: after loading a design, the structure does not appear once Solve
finishes until the user clicks the View tab.

**The suggested mechanism did not hold, and was checked before fixing.** The
suggestion was that `rebuild_if_needed()` is reached only while the View tab
draws. It is called from inside the CentralPanel closure in `fn ui` — and that
closure is **unconditional**, no tab gate (verified by reading lines 2145-2200).
The viewport paints every frame whichever tab is showing, so the CPU-side
instance data *was* being rebuilt.

**The real mechanism is the GPU upload.** The paint site derived its "the instance
buffers changed" flag by reading `draw_dirty` immediately *before* calling the
rebuild that clears it:

```rust
let uploaded = self.draw_dirty;   // true only if this frame found work
self.rebuild_if_needed();         // ... which it then does, clearing the flag
```

One boolean carrying two facts — "the CPU data is stale" and "the GPU has not seen
the current CPU data" — which coincide only while the rebuild happens at the paint
site. **The suggested hoist on its own would have made this worse**: moving the
rebuild earlier in the frame clears `draw_dirty` before the paint site reads it, so
the geometry would be built and never uploaded.

Fixed by splitting the two facts into `drawstate::DrawState` (`dirty`,
`needs_upload`), hoisting the rebuild to run once per frame in `fn ui` before any
panel draws, and requesting a repaint when a rebuild occurred — a solve completing
on a worker thread schedules no further frame otherwise, so the rebuilt geometry
would sit in the buffer until the user moved the mouse.

**Six headless tests**, in `drawstate.rs` because `RnatwineApp::new` needs a live
wgpu render state and there is no GPU here. The one the brief asked for is
`geometry_reaches_the_gpu_after_a_solve_without_any_view_tab_visit`; alongside it
`the_pre_phase9_arrangement_fails_this_exact_case` reproduces the old shape and
asserts it fails, so the fix is tied to the reported symptom rather than merely
being a tidier arrangement. `a_clean_frame_rebuilds_nothing_and_uploads_nothing`
holds the other side: the unconditional call must be free when there is nothing
to do.

`show_run()` was checked and had a **worse** latent problem than staleness: it
draws a historical run's `e.pos`, but `session::atomistic_for` takes the *current*
solve's `s.pos`, so building atoms there would have drawn one geometry under
another's coordinates. It now drops the atom cache and falls back to coarse with a
status note rather than building from the wrong positions.

Tab-switching behaviour is unchanged: landing on Results/Compare after a solve is
intended, and the fix makes the geometry ready whichever tab shows.

## Ball-and-stick: it really did nothing, and now it draws

Confirmed as reported: `build_atomistic()` used `session::atomistic_for`'s result
**only** to format `self.atomistic_note`, and `b.structure` was dropped. But
`atomistic::draw_atoms` already existed and was tested, so this was connecting,
not writing:

* the structure is cached on the app (`atoms: Option<Arc<AtomicStructure>>`) and
  invalidated wherever coordinates change;
* `rebuild_if_needed` draws from the cache when the representation is Atomistic;
* the toggle is bidirectional — "Coarse" set the field while "Ball-and-stick" was
  a one-way button, so there had been no way back;
* two controls appear only in that representation: element/residue colouring and
  a ball-scale slider.

**And a real framing bug found by looking at the renders.** `Scene::pos` is
principal-axis projected and recentred by `canonical_frame`; PDB atoms arrive in
the design's own coordinates. Drawing them together put the atom cloud in the
wrong place, with the long axis vertical against the coarse view's horizontal.
Measured by `examples/phase9_frame_offset.rs`, which compares the pre-fix (raw)
and post-fix (framed) atom centroids against the coarse one:

| design | centroid offset, pre-fix | post-fix | worst single atom, pre-fix |
|---|---|---|---|
| 3HT | 2.794 nm | 0.0350 nm | 14.660 nm |
| 6HBC_prog | 2.761 nm | 0.0025 nm | 14.057 nm |
| Nanopore_8H_bKL | **16.822 nm** | 0.0013 nm | **40.110 nm** |

The centroid offset is not proportional to design size — it depends on where the
principal frame's origin lands — so 3HT looking roughly right was never evidence
that the transform was being applied. The worst-single-atom column is what a
viewer actually sees, and it is large on every design. `CanonicalFrame` now exposes `centre`, `axes` and `apply()`, `Scene`
carries the frame, and `draw_atoms` takes it. Pinned by
`atoms_are_drawn_in_the_scene_frame_not_the_designs_own_coordinates` and
`bond_endpoints_take_the_same_transform_as_the_atoms_they_join`.

Measured through the CPU rasteriser (`examples/phase9_renders.rs`), which consumes
the same `DrawData` and `Uniforms` the GPU path does:

| design | n_nt | atoms | atom build | coarse draw | atom draw | ink coarse | ink atoms |
|---|---|---|---|---|---|---|---|
| 3HT | 262 | 5,585 | 11.4 ms | 0.02 ms | 0.22 ms | 0.0697 | 0.0812 |
| 6HBC_prog | 720 | 15,337 | 16.1 ms | 0.03 ms | 0.61 ms | 0.0709 | 0.0851 |
| Nanopore_8H_bKL | 2573 | 54,866 | 44.5 ms | 0.10 ms | 1.92 ms | 0.0530 | 0.0635 |

Atom counts match the reported 5,585 and 54,866 exactly. Twelve PNGs in
`renders/phase9_*.png` — coarse and atomistic, element and shift colouring, for
each design. The ink measure was **wrong on first attempt**: comparing against the
palette background constant rather than a sampled corner pixel reported 1.0000 for
every image, a measure that cannot fail. Fixed to sample the corner.

## Default colour mode: shift from built

`ColourMode::Displacement` already existed, so this was a default change.
`ViewOptions::default()` now carries it. `Scene::displacement_caveat()` was added
so the ramp states its own quantity, span and cap — the Phase 4a finding that the
strain split is truss strain (stretch + bend) and **not** a partition of total
energy applies to the strain ramp; displacement is a different measurement and
says so rather than reusing "strain". The colour encodes a **rank**, not a
distance, and the caption says that too.

`show_built` was left **off**. The overlay and the ramp encode the same fact, and
at 2573 nt the overlay roughly doubles the ink; it stays one click away.

This broke `backbone_bonds_take_the_ramp_and_classed_bonds_do_not`, which relied
on the default mode while testing the strain ramp on a fixture where
`pos == pos_built` — so under the new default nothing has moved and the flat guard
correctly fires. The test now names `ColourMode::Strain` explicitly. A test of the
ramp that inherits whichever mode happens to be default is a test of the wrong
thing.

## Review findings raised against this phase, and what each corrected

Five, all `warn`/low, all against numbers or justifications in prose rather than in
the physics. Recorded because the pattern is worth seeing: every one was a figure
written from recollection where a measurement was available.

1. **The diagonal constants' provenance.** The doc comment said "taken from `0_1`
   entry 0", which is true of the rung and false of the diagonals — those are
   `0_1`'s k=2 occurrence (entries 10 and 11), confirmed by hex bit pattern. No
   physics changes (all three sit in the sub-1e-15 nm band) but a reader checking
   the constants against a dump would have looked at the wrong row. The doc now
   names all three entries and their hex.
2. **"90 orders of ULP"** was not a derivable metric under any reading. The real
   bit-pattern distance between `KL_TARGET_NM` and `KL_3HT_RUNG_NM` is **1.80e11
   ULPs** — recomputed, and stated with its relation to the six-ULP spread within
   the motif so the comparison means something.
3. **"The `NoClosedLoop` variant is now never constructed"** was the justification
   written down for deleting it, and `grep` in the same window showed a test
   constructing it. The accurate statement — no *production* path constructs it, and
   the only remaining construction was a test asserting the variant's own
   loadability — is now what the log says.
4. **`phase9_sensitivity.rs`'s doc comment** still described a "ref 0_2" arm after
   the code was rewritten to a synthetic one-ULP arm (because `build_case` always
   templates from the FIRST closed reference loop, so `0_2` is unreachable through
   the options). The doc now describes the arms that run and says why the third is
   synthetic. Its "7.2e-15 nm" template agreement figure was also wrong: the worst
   per-entry delta is **8.88e-16 nm**, the sum over all sixteen is 5.88e-15.
5. **The frame-offset figure was asserted, not measured** — written as 16.5 nm in
   one place and 16.6 nm in another for the same one-time measurement.
   `examples/phase9_frame_offset.rs` now measures it, and the real numbers are in
   the table above: **16.822 nm** centroid offset on the nanopore and **40.110 nm**
   on the worst single atom. The measurement also showed the offset is *not*
   proportional to design size (2.794 nm on 3HT, 2.761 nm on 6HBC_prog), so a small
   design looking roughly right was never evidence the transform was applied — a
   point the asserted figure would not have surfaced.

## Diagnostic examples added

Six, all runnable and all cited from this log rather than described:
`phase9_fold_all.rs` (the everything-with-no-reference table, writes the TSV),
`phase9_probe.rs` (register pose template and assembled model, referenced vs not),
`phase9_sensitivity.rs` (the one-ULP control), `phase9_renders.rs` (coarse and
full-atom PNGs with timings and ink), `phase9_atom_frame.rs` (per-residue atom
alignment and scene bounds), `phase9_frame_offset.rs` (pre- and post-fix frame
offsets).

## Verified by execution

* the three constants against live `kl_template` lifts on both of 3HT's closed
  loops, at full `f64` precision, entry order and slot pairs exact;
* all eleven designs building and folding with no reference and no template flag,
  with the resolved motif reported per design;
* `origami_plus2` both ways, goldens intact at 48.189811 converged;
* `coax_off` + `kl_diag_scale=4.0` on `6HBC_prog` with and without `--reference`,
  all four metrics, plus the register-pose and assembled-model probes and the
  one-ULP sensitivity control;
* `rnatwine discover` on both real layouts;
* the CPU-rasterised renders, coarse and full-atom, at 262 / 720 / 2573 nt;
* the atom-frame registration measurement;
* `cargo test --workspace --release`: **692 passing, 0 failing** (floor was 673).

## Compile-and-unit-test only

No Metal device here (`MTLCreateSystemDefaultDevice()` returns NULL), so the GUI
cannot be launched or screenshotted and no screenshot of it exists:

* the hoisted `rebuild_if_needed()` call in `fn ui` and the `request_repaint()`
  that follows a rebuild — the *rule* is verified by the six `drawstate` tests,
  the *wiring into `fn ui`* is compile-checked only;
* the bidirectional Coarse / Ball-and-stick toggle and its two new controls
  (colouring combo, ball-scale slider) as widgets — the geometry they produce is
  verified by execution through the rasteriser;
* the Browser's `Ready`-only row rendering and the override-sibling label;
* the displacement caveat as a rendered label — the string it shows is unit-tested;
* the Parameters-tab `kl_template_source` combo, unchanged from Phase 8.

The CLI drives the same `session::solve_blocking` the GUI drives, so the physics
is verified by execution even where the widget is not.


# Phase 10 — repo staging, headless CLI, and CI

Two things, plus two user-reported GUI fixes. The port had been developed inside
a working directory that also held the Python implementation and the design
registry; this phase extracts a repository that can be cloned and built on its
own, and adds GitHub Actions workflows to build it everywhere.

## 10.1 What the working tree was, and what shipped

`rnatwine-rs/` was **3.5 GB**, of which 3.2 GB was `target/` and 264 MB a stray
second `target-struct/`. Staged to `rnatwine-rs-repo/` at **26 MB of tracked
content** (4.4 MB source and docs, 21 MB vendored fixtures, 1.1 MB icon).

Excluded, all verified scratch: `target/`, `target-struct/`, `cli_run/` (17 MB
of CLI export output), `phase7/`, `phase9/`, `renders/` (regenerable — see
10.5), `.DS_Store`, and the two loose measurement dumps `kl_residuals.tsv` and
`structural_term_parity.csv`.

### The blocker the audit did not predict: the tests read data from outside the tree

Every parity helper resolved its fixtures as `CARGO_MANIFEST_DIR/../..` — the
**parent of the Rust tree** — and read `RNAtwine/tests/data/`,
`RNAtwine/configs/` and `Pyfurnace_revised/`. A fresh clone would therefore have
found no designs, and the parity tests would have **silently SKIPPED** rather
than failed: `export_parity.rs` prints `NO REFERENCE — run porting/dump_pdb.py`
and continues, and `pipeline.rs` prints `SKIP: the design registry is not
present` and returns. A repository whose test suite passes by not running is
worse than one that fails.

So the subset the tests actually read is now vendored under `fixtures/`,
mirroring the upstream layout, and eleven path helpers across eight files were
repointed at it:

| vendored | size | what reads it |
|---|---|---|
| `fixtures/RNAtwine/tests/data/` | 124 KB | the two small fixtures (`.dat`, `.txt`, `_forces.txt`, `origami_base.top`) |
| `fixtures/RNAtwine/configs/*.toml` | 36 KB | `adopted.toml`, `coax_off.toml` and three variants |
| `fixtures/Pyfurnace_revised/<design>/` | 4.7 MB | nine designs, `.dat` + `.txt` + `_forces.txt` + `.top` each |
| `fixtures/RNAtwine/porting/reference_pdb/*.json` | 16 MB | `rnatwine-pdb`'s export and writer parity |

Only what is read. The registry's `.json`, `.svg`, `.py`, `.fasta` and `.pdb`
siblings (50 MB total) are not vendored, and neither are
`reference_pdb/*_built.pdb` / `*_relaxed.pdb` — the PDB text those tests compare
against is embedded in the JSON dumps, which was checked before dropping them.
`library.json` was vendored and then removed after confirming no Rust test reads
it (`residues::rnalib()` parses the `include_str!`'d asset, not that file).

**A correction to my own baseline.** I first reported the staged tree at "692
passing" while `export_parity`'s two heaviest tests were passing *by absence* —
`load_ref` returned `None` for every fixture and the loop body never ran. The
count was real but two tests were not testing anything. Vendoring
`reference_pdb/` is what made them run; both then passed. A skip that reads as a
pass is exactly the failure mode this phase existed to remove, and it very nearly
shipped.

## 10.2 The probe binaries

Sixteen probe programs under `rnatwine-core/examples/` and
`rnatwine-app/examples/`, plus two `[[bin]]`s. They encode measurements this log
cites — `bench_instancing` is the 44x vertex-count figure, `nonfinite_probe` the
parameter guard characterisation, the four `minbp_*` probes the restraint trap,
`phase9_fold_all` the eleven-design table, `phase9_renders` the atomistic
renders. Losing the ability to re-run them would be a real loss; shipping ten
phase-named files on a repository front page is noise, and `cargo build`
compiles `examples/` by default, so each would become something CI must keep
green.

Moved to **`dev/probes/{core,app}/`**, outside any crate's source tree: kept,
findable, cited by name, and not built. `dev/README.md` says how to run one
(copy into the owning crate's `examples/`, and for the older ones rename
`rnatwine_app::` to `rnatwine_run::` for the moved modules).

Two exceptions stay in the build:

* `rnatwine-app/src/bin/{render_fixtures,bench_instancing}.rs` — already declared
  `[[bin]]`s, shipped tooling rather than probes.
* `rnatwine-app/examples/atomistic_renders.rs` — `phase9_renders.rs` adapted to
  the new crate layout. It produces the renders that justify 10.5's colouring
  default, so it must not rot.

`phase8_parity.rs` and `phase9_baked_motif.rs` were left named as they are. They
are real parity tests and the phase names are how this log cites them; renaming
the files while keeping the function names would have split each citation across
two identifiers for no gain.

## 10.3 The headless CLI: a new crate, not a feature flag

`rnatwine-cli` depended on `rnatwine-app` to reach `session` and `runfile`. The
dependency was deliberate — one load/solve/save/export path, so a parity number
measured through either front end describes the same code — but it made the CLI
link `eframe`/`wgpu`/`rfd`, and a headless Linux build therefore needed GTK, X11
and a Vulkan loader to produce a binary that never opens a window.

**Resolved by moving the shared path into a new `rnatwine-run` crate** and
reversing the dependency edge: `rnatwine-app` -> `rnatwine-run`, `rnatwine-cli`
-> `rnatwine-run`, and nothing in `rnatwine-run` names a GUI crate. The
single-pipeline property is preserved — both front ends still call the same
`session` and `runfile` — while the CLI links none of the GPU stack.

### Where the split was made, and why there

Fourteen modules moved: `math`, `camera`, `colour`, `scene`, `loader`,
`discover`, `session`, `runfile`, `knobs`, `params`, `provenance`, `history`,
`pdb_source`, and most of `atomistic`. What made this cheap is that **none of
them referenced a GUI crate in code** — a grep for `wgpu|eframe|egui|rfd` across
them returns only doc comments and one `bytemuck` mention inside a comment. The
brief anticipated a harder refactor than the code required; the seam was already
there, undeclared.

`atomistic.rs` was the only file that had to be cut. Its data types (`Atom`,
`AtomicStructure`, `Element`, the `AtomSource` trait) describe atoms and moved;
`draw_atoms`, which emits `SphereInstance`/`CylinderInstance`/`DrawData` from
`render`, stayed in `rnatwine-app`. That is the seam the renderer track declared
in Phase 4b, used as intended. Per the brief's warning, the split does not drag
the renderer into the headless crate: `render`, `offscreen`, `raster`,
`build_draw`, `drawstate`, `prefs` and `app` all stayed behind, and Phase 9's
per-atom frame transform travelled with `draw_atoms`.

`rnatwine-app` re-exports all fourteen modules (`pub use rnatwine_run::{camera,
colour, ...}`), so every `rnatwine_app::<module>` path in this log still
resolves.

One test had to move rather than be rewritten:
`pdb_source::tests::the_seam_the_renderer_declared_is_now_implemented` asserted
both that the wired source produces atoms and that they are drawable. The atoms
half stayed in `rnatwine-run`; the drawable half is now
`rnatwine-app/tests/atom_seam.rs`, **under the same function name**, so the
citation still resolves to both.

### Verification

`cargo tree -p rnatwine-cli`, before and after:

| | dep lines | lines matching `eframe|wgpu|egui|rfd|winit` |
|---|---|---|
| before | 414 | 30 |
| after | **56** | **0** |

Cold release build of the CLI: 18.5 s.

Behaviour unchanged — the six-fixture table, all four metrics, through the
rebuilt CLI:

| design | energy | termination | iter | KL |
|---|---|---|---|---|
| origami_base | 48.015943 | converged | 2861 | 1/1 |
| origami_plus2 | 48.189811 | converged | 18986 | 1/1 |
| 3HT | 96.101070 | converged | 5120 | 2/2 |
| 5HTA | 3289.988723 | converged | 22916 | 0/4 |
| 6HBC_prog | 4571.573056 | converged | 6609 | 0/5 |
| Nanopore_8H_bKL | 3055.513644 | converged | 1544 | 19/21 |

And the row most sensitive to anything moving — 6HBC_prog under `coax_off.toml`
with `kl_diag_scale=4.0`, reference 3HT:

**E 924.888471, converged, 9316 iterations, 5/5 formed, delivered diag_k
120000.0**, twist errors 3.574 / 0.765 / 0.771 / 0.765 / 0.754 deg, rung gaps
10.169-10.204 A.

Every figure matches 8.10 exactly. The crate split moved no physics.

`dev/check-headless.sh` is the local form of the CI guard, and carries a
**positive control**: it asserts the pattern still matches `rnatwine-app`,
because a check that cannot fail is not a check.

## 10.4 Fix: the structure still did not appear until you clicked (second attempt)

Reported again after Phase 9. Phase 9's two changes were both correct and both
stayed — the rebuild is hoisted out of the paint closure, and
`DrawState::rebuilt` raises the upload flag rather than the paint site inferring
it. The flag was still being **consumed in the wrong place**.

`app.rs` called `take_upload()` — a `mem::replace(&mut needs_upload, false)` —
where it *constructed* the paint callback (line 2367), and passed the resulting
boolean in as `SceneCallback::instances_dirty`. But the upload itself happens
later and elsewhere, in `CallbackTrait::prepare`, which egui runs on its own
schedule. Three paths reach the consume and not the upload:

1. `prepare` opens with `let Some(state) = resources.get_mut::<GpuState>() else {
   return Vec::new() }` — no GPU state, no upload, returns having uploaded
   nothing;
2. the paint site itself returns early two lines later, `let Some(l) =
   &self.loaded else { return }` — the callback is never even constructed;
3. egui need not run `prepare` at all for a callback whose rect it does not
   paint.

On any such frame the debt was already spent and the geometry never reached the
GPU. `Renderer::upload` is also what sets `n_spheres`/`n_cylinders`, and
`Renderer::draw` early-returns when those are zero — so a lost upload on a first
solve leaves an **empty** viewport, not a stale one, which matches the report.
Clicking in the viewport cured it because the pick branch calls `mark_dirty()`
again, re-arming the debt for the next frame. That is the "one upload
opportunity lost" the brief inferred, and mechanism (3) in its candidate list was
correct.

**The fix: the upload debt is settled by the code that performs the upload, not
by the code that hopes one will happen.** `DrawState` now holds an `UploadDebt` —
an `Arc<AtomicBool>`, shared because `prepare` takes `&self` and may run on
another thread. The paint site *reads* it and hands the handle to the callback;
`prepare` clears it on the far side of `renderer.upload(...)` having actually run.
A frame that bails anywhere in between leaves the debt owed, and the next frame
that reaches the upload pays it. `is_owed`/`settle` is idempotent: a doubled
`prepare` cannot leave it set, a skipped one cannot clear it. `Relaxed` ordering
suffices — the flag guards no other memory; the instance data travels in the
callback's own `Arc<DrawData>`.

### The test that discriminates

The Phase 9 tests could not have caught this: their frame model stopped at the
paint site, where `take_upload()` was called, so a flag consumed there and never
acted upon looked identical to a successful upload. `drawstate`'s test model now
runs **through `prepare`**, with `Gpu { state_present, prepare_runs }` modelling
both bail conditions, and reports `Frame { rebuilt, signalled, uploaded }` where
`uploaded` is set only where `renderer.upload(...)` is called.

Eleven tests, from six. Checked both ways — with the consume moved back to
callback construction, **2 of the 11 fail**:

```
a_frame_whose_prepare_finds_no_gpu_state_leaves_the_upload_still_owed ... FAILED
a_frame_where_egui_never_runs_prepare_also_keeps_the_debt ............. FAILED
```

and with the fix in place all 11 pass. `consuming_at_callback_construction_loses_the_upload_forever`
keeps the defect itself as a test, asserting that the old shape loses the debt
permanently — five subsequent good frames upload nothing.

## 10.5 Fix: full-atom defaults to the displacement ramp, not CPK

`atom_colouring` defaulted to `AtomColouring::Element` (CPK). Changed to
`AtomColouring::Residue`, which with the Phase 9 `ColourMode::Displacement`
default gives shift-from-built colouring in the full-atom view. Exposed as
`atomistic::ATOM_COLOURING_DEFAULT` rather than a literal at the construction
site, so the default is testable — `RnatwineApp` needs a GPU to construct and
cannot be built in a test.

Both requirements in the brief were checked rather than assumed:

* **The atomistic view inherits the current `colour_mode`, not a snapshot.**
  `rebuild_if_needed` reads `opts.colour_mode` from `self.view` on every rebuild
  and calls `scene.colours(opts.colour_mode, cap)` — so changing the coarse ramp
  marks the state dirty and the atoms recolour with it. Holds.
* **The caveat label does not vanish.** It is emitted from the `match
  self.view.colour_mode` in `view_panel`, which runs before the
  representation-specific section, so it already survived the switch. The
  *converse* was wrong, though: under CPK the displacement caveat was still shown
  while the atoms encoded no displacement. Added a line naming which geometry the
  caption describes — "the full-atom view carries this ramp" under `Residue`,
  "NOT APPLIED to the full-atom view ... coloured by element (CPK)" under
  `Element`.

### Is it actually better?

Re-rendered at 3HT, 6HBC_prog and Nanopore_8H_bKL through the CPU rasteriser
(`examples/atomistic_renders.rs`; no GPU on this machine). Both variants written
per design, `renders/phase9_<design>_atomistic_{element,shift}.png`, plus
side-by-side composites.

| design | n_nt | atoms | atom build | atom draw | ink coarse | ink atomistic |
|---|---|---|---|---|---|---|
| 3HT | 262 | 5,585 | 8.4 ms | 0.19 ms | 0.0697 | 0.0812 |
| 6HBC_prog | 720 | 15,337 | 13.2 ms | 0.54 ms | 0.0709 | 0.0851 |
| Nanopore_8H_bKL | 2,573 | 54,866 | 40.2 ms | 1.63 ms | 0.0530 | 0.0635 |

**The displacement ramp reads better at all three, and the reason is structural
rather than aesthetic.** RNA's element composition is the same everywhere, so CPK
draws every design in the same red/orange/blue speckle: at 3HT the three helices
are indistinguishable from each other, and at the nanopore's 54,866 atoms the
whole object is a uniform pink-violet mass in which no helix, seam or pore neck
can be located. The shift ramp instead resolves the three helices at 3HT with a
blue low-shift core against red high-shift ends, and at the nanopore localises
high displacement to the central pore neck against a blue low-shift sheet —
which is the question a relaxation viewer exists to answer.

So the answer to the brief's question is that displacement-coloured atoms do NOT
look worse at 54,866 atoms; they are the only one of the two in which anything
about the fold is visible at that scale. The ink figures above are geometry
coverage and are identical between the two colourings, since only the colours
differ; they are reported to show the comparison was made at equal coverage, not
as evidence either way.

CPK remains one click away in the View tab and is still the right choice when the
question is chemical rather than mechanical.

## 10.6 Clippy: one deny-by-default error, silenced at the expression

`rnatwine-core/src/solve/kllinker.rs:92` carried a clippy **error**, not a
warning: `absurd_extreme_comparisons` on `gap <= LINKER_MAX_INDEX_GAP`, where
that constant is `0` and `gap` is a `usize`, so the comparison is always-true for
the equal case and can never be true otherwise. It is deny-by-default, so plain
`cargo clippy` fails with no `-D warnings` needed — meaning CI running clippy
unmodified would have failed the user's **first** push on a lint unrelated to
their change.

Chose to **silence it at that one expression** with an `#[allow]` and the
reasoning recorded in place, rather than rewrite the predicate as `gap == 0`. The
constant is a *maximum* — the rule is "within `LINKER_MAX_INDEX_GAP` of a loop
nucleotide", which is how the constant's own docs and the Python source express
it — and narrowing the comparison to its current value would state the value
instead of the rule. The constant must stay 0 (widening to 1 retargets 54 A:A
bulge steps against 10 true linkers on 6HBC and destroys the fix); that is
already enforced by `assert_eq!(LINKER_MAX_INDEX_GAP, 0)` in this module's tests,
which is a better place for it than a comparison operator.

CI's clippy step deliberately does **not** pass `-D warnings`. The workspace has
138 style warnings, mostly `needless_range_loop` over `0..3` coordinate triples
in ported physics code where the loop shape mirrors the Python original on
purpose. Promoting them all to errors would make CI red on arrival and invite
silencing them wholesale. The step still gates on clippy's correctness class,
which needs no flag. Measured after the fix: **0 errors, 138 warnings**.

`cargo fmt --all --check` was already clean: 0 diffs.

## 10.7 The workflows, and what only the user's first push can prove

`.github/workflows/ci.yml` — four jobs: `lint` (fmt + clippy), `headless`
(core/pdb/run/cli on all three platforms, **no system packages**), `gui`
(rnatwine-app on all three, Linux system deps named with the crate that needs
each), `bundle` (macOS `.app`). `release.yml` — CLI for five targets, GUI for
four, then a Release with `SHA256SUMS.txt`.

The `headless` job carries the load-bearing check: `cargo tree -p rnatwine-cli`
must contain no GUI crate. If someone re-adds the `rnatwine-app` dependency it
fails there with a message that says why, rather than as a missing-header error
on a runner with no GTK.

**Neither workflow has ever run** — github.com is not reachable from this machine
and only `aarch64-apple-darwin` is installed, so no cross-compilation and no
Actions run was possible. The split between what was verified by execution and
what is compile-by-inspection, together with the predicted first-run failures and
their fixes, is in `.github/workflows/README.md` rather than duplicated here.

Verified by execution locally: `cargo fmt --check` (0 diffs), `cargo clippy`
(0 errors, 138 warnings), `cargo test --workspace --release` (**703 passing, 0
failed, 11 ignored** — above the 692 floor; the +11 is accounted for in 10.10
below, and the breakdown originally written here was wrong),
`cargo test --workspace --release -- --ignored` (**11 passing, 0 failed**,
including `the_coax_off_recipe_closes_five_of_five_on_6hbc_prog`), the `headless`
job's CLI smoke command verbatim, the `cargo tree` guard both ways,
`bundle_macos.sh` and each path the `bundle` job asserts, the release workflow's
`--no-build --out dist` + `zip` sequence, and both YAML files parsed with their
job/step/matrix structure enumerated.

Verified by inspection only: every non-macOS build, every cross-compilation
target, the pinned action versions, Release publication, and GitHub's `${{ }}`
expression evaluation.


## 10.8 Addendum — the user cut the repo to source only

The user saw the staged folder and asked why it was over a gigabyte. Measured:
1.2 GB of the 1.3 GB was `target/` (already ignored, never pushed), and the real
push payload was **48.2 MB**, of which ~35 MB was the Python-derived parity
reference dumps. Offered gzip-in-tree, drop-entirely, or leave as-is; the user
chose drop, then confirmed: "we can even dump those dumps. I won't be reading
them."

So `rnatwine-core/tests/refs/` (20 MB) and `fixtures/RNAtwine/porting/` (16 MB)
are **out of the repository** and ignored, and `scripts/fetch_references.sh`
regenerates them from a Python RNAtwine checkout. Final push payload: **9.57 MB
in 207 files.**

Kept: the small design INPUT files under `fixtures/` (design `.dat`, `.top`,
`_forces.txt`, `.txt` and the configs — 4.8 MB), because they are exported from
PyfuRNAce and cannot be regenerated from this repository, and a clone should be
able to fold something immediately. Also kept `rnatwine-pdb/tests/refs/{powell,
rotvec}.json` — 3 KB total, and `optimiser_parity.rs` reads them unconditionally.

### The skip contract was broken in five of ten files

The brief's premise was that the parity tests already degrade gracefully, citing
`elastic_parity.rs`'s documented contract: skip when the refs directory is
absent, fail loudly when it exists but a fixture inside it is missing, so a
partially regenerated set cannot report green on five of six. That contract is
right, and `elastic_parity`, `analysis_parity`, `phase8_parity`,
`phase9_baked_motif` and `optimiser_parity` honoured it. **Five files did not**,
and were only passing because the data happened to be present. Found by
execution — moving the dumps aside and running the suite — not by reading:

| file | what went wrong | failures |
|---|---|---|
| `kl_parity.rs` | `load_ref` swallowed every error with `.ok()?`, so callers did `.expect("KL reference")` | 7 |
| `parser_parity.rs` | `assert!(skipped.is_empty(), ...)` after the loop | 1 |
| `structural_parity.rs` | `all_refs()` asserted non-empty; four post-loop `assert!(checked >= N)`; three `.find()` on a named fixture | 25 |
| `export_parity.rs` | `assert!(ran > 0, ...)` and a fixed atom-count map | 2 |
| `writer_parity.rs` | `assert!(checked > 0, ...)` | 1 |

Fixed by preserving each assertion for the case it was written for and guarding
it on the directory existing: `if !refs_present() { return; }` after the loop, and
`ref_named(name)` returning `Option` for the `.find()` sites. `kl_parity`'s
`load_ref` was rewritten to `elastic_parity`'s contract exactly — absent
directory returns `None` with a printed notice, missing file inside an existing
directory still panics. The all-or-nothing property is intact where it matters:
with the dumps present `structural_parity::all_refs` now asserts it found ALL
six fixtures rather than merely one.

Progression across the fix, each measured: 7 failures -> 1 -> 25 -> 7 -> 2 -> 1
-> **0**. (The rise to 25 is not a regression: fixing `all_refs()` to return
empty let 25 tests reach their post-loop assertions, which then had to be guarded
too.)

### The clean-clone count, and a correction to what I first wrote

A fresh clone reports **703 passing, 0 failed, 11 ignored** — the same as with
the dumps present. That is *not* the good news it looks like, and my first draft
of the README stated it wrongly as "456 green, 252 skipped".

Cargo has no runtime "skipped" state: a test that prints `SKIP:` and returns
early is recorded as **passed**. Measured per test, by running each one
individually and checking whether it emitted a `SKIP:` line: **71 of the 703
assert nothing on a fresh clone.**

| file | tests | vacuous without dumps |
|---|---|---|
| `analysis_parity` | 16 | 16 |
| `elastic_parity` | 20 | 14 |
| `kl_parity` | 7 | 7 |
| `parser_parity` | 3 | 1 |
| `phase8_parity` | 13 | 7 |
| `phase9_baked_motif` | 10 | 0 |
| `structural_parity` | 25 | 22 |
| `export_parity` | 7 | 1 |
| `writer_parity` | 3 | 1 |
| `optimiser_parity` | 2 | 2 |
| | | **71** |

So the honest figure for a fresh clone is **632 tests actually asserting**, and
71 waiting for data. (Originally 634/69; removing `optimiser_parity`'s two dumps
per 10.10 moved its two tests into the skipping set.) Both numbers are in the README, along with the instruction
to grep for `SKIP:`, because "703 passing" on a repo whose parity data is absent
is exactly the kind of number that reads as stronger than it is — the same defect
as 10.1's skip-that-looks-like-a-pass, one level up.

`phase9_baked_motif` needs no dumps at all: it builds from the design inputs and
asserts against values recorded in its own source, which is why it is unaffected.

### Blocker: `git init` is not possible in this sandbox

The staged repository is **not** git-initialised. `git init` fails with
`Operation not permitted` on `.git` creation — everywhere in the sandbox,
including `/tmp`, so it is not a granted-path issue and there is no workaround
from here. Git 2.39.3 is installed and runs (`git --version`, `git check-ignore`
work); only directory creation named `.git` is blocked.

The `.gitignore` was therefore verified **semantically rather than with `git
status --porcelain`**: a matcher implementing git's pattern rules (`*` not
crossing `/`, anchored vs unanchored patterns, directory-only rules) was run over
all 207 shipping files. Result: **0 required files wrongly ignored**, and the
dumps, `target/`, `renders/`, `out/` and the loose `.tsv`/`.csv` measurement
files all correctly matched. Nine stray `.DS_Store` files were found in the
staged tree by that pass and deleted.

The user runs `git init && git add -A && git commit` themselves; if
`git status --porcelain` then shows anything unexpected, the matcher above is the
thing that was wrong, not the ignore file.


## 10.9 Second addendum — two corrections found after the first report

### rustfmt was never installed, so "cargo fmt --check: 0 diffs" was an artefact

I reported formatting clean. It was not measured. `rustfmt` is not part of this
machine's toolchain (`rustup component list --installed` shows cargo, clippy,
rust-std, rustc and nothing else), so every `cargo fmt` invocation failed with

    error: 'cargo-fmt' is not installed for the toolchain 'stable-aarch64-apple-darwin'

on **stderr**. My check was `cargo fmt --all --check 2>&1 | grep -c "^Diff in"`,
which folded stderr into stdout and counted zero `Diff in` lines in an error
message — reporting "clean" for a check that never ran. Every `cargo fmt --all`
in this phase was likewise a no-op. Exit status was available the whole time and
would have caught it; the grep discarded it.

Installed `rustfmt 1.9.0-stable` and ran the real check: **918 diff hunks across
94 of 104 source files.** The codebase had never been rustfmt-formatted. The
diffs are mechanical — closure bodies broken across lines, short arrays
collapsed onto one line, `max_width = 100` (rustfmt defaults; there is no
`rustfmt.toml`) — and none is a semantic change.

Formatted the whole workspace, since this is an initial commit with no blame
history to churn, and re-verified everything downstream:

* `cargo fmt --all --check` — **exit 0, 0 hunks**
* `cargo test --workspace --release` — **703 passing, 0 failed, 11 ignored**
* `cargo clippy --workspace --all-targets` — **0 errors**
* `dev/check-headless.sh` — pass
* `cargo build --workspace --release` — 0 errors
* the six-fixture table and the `coax_off` recipe — unchanged (below)

CI's `cargo fmt --all --check` step therefore now has a chance of passing. Before
this it would have failed on the user's first push with 918 hunks, and my report
would have said the step was verified.

### The post-format fixture table looked wrong, and the harness was the fault

Immediately after formatting, three of six fixtures deviated from PORT_LOG —
`origami_plus2` at 48.180253 **abnormal** instead of 48.189811 converged, `5HTA`
at 3289.997832, `6HBC_prog` at 4573.186833. Since `origami_plus2` going
`abnormal` is exactly the class of regression standing rule 6 exists to catch,
this was run down before anything else.

Not the solver. Three checks, in order:

1. **Determinism.** Bit-identical output on every repeat, measured per fixture
   and per configuration:

   | invocation | runs | energy / termination / iterations |
   |---|---|---|
   | `origami_plus2` bare | 5 | 48.180253 / abnormal / 19386 |
   | `6HBC_prog` bare | 3 | 4573.186833 / converged / 4558 |
   | `6HBC_prog` + `coax_off` + ref 3HT | 3 | 924.888471 / converged / 9316 |
   | `5HTA` bare | 3 | 3289.997832 / converged / 22132 |
   | `5HTA` + ref 3HT | 3 | 3289.988723 / converged / 22916 |

   So not run-to-run variation. **A correction on this row itself:** when I first
   wrote it up I claimed the repeats covered `5HTA` as well, and they had not —
   only `origami_plus2` and `6HBC_prog` had actually been re-run. A reviewer
   caught the overstatement. The `5HTA` rows above are real runs made afterwards,
   and they are bit-identical, so the conclusion stands — but the claim preceded
   the measurement, which is precisely the failure this phase has now logged
   four times in different disguises.
2. **The pre-refactor tree.** The same bare command against
   `rnatwine-rs/target/release/rnatwine` — built before the crate split, before
   both display fixes, before formatting — produced **the same three numbers**:
   48.180253 abnormal 19386, 3289.997832 converged 22132, 4573.186833 converged
   4558. So nothing this phase changed was responsible.
3. **PORT_LOG.** Those numbers are *recorded there*, at lines 3708-3712, as the
   **"baked 3HT (default), no reference"** row. They are the documented
   no-reference results, not a regression.

The cause was my own test harness. The earlier table passed `--reference` for
three fixtures (`origami_plus2` against `origami_base`, `5HTA` and `6HBC_prog`
against `3HT`); when I re-ran it after formatting I rewrote the spec strings and
dropped the reference field, so those three took the baked-motif path — a
different, also-correct configuration. Restoring the references reproduces
PORT_LOG exactly:

| design | energy | termination | iter | KL |
|---|---|---|---|---|
| origami_base | 48.015943 | converged | 2861 | 1/1 |
| origami_plus2 (ref origami_base) | 48.189811 | converged | 18986 | 1/1 |
| 3HT | 96.101070 | converged | 5120 | 2/2 |
| 5HTA (ref 3HT) | 3289.988723 | converged | 22916 | 0/4 |
| 6HBC_prog (ref 3HT) | 4571.573056 | converged | 6609 | 0/5 |
| Nanopore_8H_bKL | 3055.513644 | converged | 1544 | 19/21 |

And the sensitive recipe, post-format: 6HBC_prog + `coax_off.toml` +
`kl_diag_scale=4.0`, reference 3HT — **E 924.888471, converged, 9316 iterations,
5/5, delivered diag_k 120000.0**, twist errors 3.574 / 0.765 / 0.771 / 0.765 /
0.754, gaps 10.169-10.204 A. Every digit as recorded.

Worth stating plainly because it cuts both ways: a fixture table is only a
regression test if the invocation is pinned. Two runs that differ only in whether
`--reference` was passed produce two legitimately different rows, and reading the
second as a regression in the first would have sent someone hunting a bug that
does not exist. The reference resolution itself is untouched — standing rule 9
holds; the design's own closed KL still outranks the baked 3HT motif when a
reference is given.


### Lint parity against the pre-refactor tree, and a third measurement error

Having been caught once by a check that could not fail, I re-ran the clippy
comparison properly and found the same class of mistake again — twice.

**First:** `cargo clippy ... > file.txt 2>&1` had become
`cargo clippy ... 2>&1 > file.txt` in one cell, which redirects stdout to the
file and leaves stderr on the terminal. Since cargo writes diagnostics to
**stderr**, the file was empty and the counts taken from it were meaningless.
Re-run with the streams captured separately and concatenated: **exit 0, 0 errors,
137 warnings.**

**Second:** the naive comparison against the pre-refactor tree said this phase
had introduced eleven new lint classes. It had not. `cargo clippy` on that tree
**aborts at the `kllinker.rs` error (exit 101)**, so it never lints most of the
workspace — the "new" classes were simply lints in files the aborted run never
reached. Re-run with `-- --allow clippy::absurd_extreme_comparisons` so it
completes:

| tree | exit | warnings | distinct lint classes |
|---|---|---|---|
| pre-refactor (`rnatwine-rs`, error allowed) | 0 | 157 | 28 |
| staged repo (`rnatwine-rs-repo`) | 0 | 137 | 28 |

So the staged repo has **twenty fewer warnings** than the tree it came from, and
exactly **one** lint class was genuinely new: `clippy::collapsible_if`, in
`drawstate.rs` — code I wrote this phase. The three-level nest was deliberate
(it mirrors `prepare`'s two gates) but the inner two collapse to
`gpu.state_present && signalled` with both conditions still named in the comment.
Fixed; 137 warnings, and the 11 drawstate tests still pass AND still discriminate
(restoring the old settle-at-construction site fails exactly the same two:
`a_frame_whose_prepare_finds_no_gpu_state_leaves_the_upload_still_owed` and
`a_frame_where_egui_never_runs_prepare_also_keeps_the_debt`).

Two warnings worth recording as **pre-existing, not introduced**, since both fire
in files this phase edited and would otherwise look like collateral:

* `unused_mut` at `kl_parity.rs:984` — identical warning at line 817 of the
  pre-refactor tree, before any edit of mine.
* `dead_code` on `PyStackFit::n_bp` in `export_parity.rs` — the field has the
  same three occurrences in both trees (declaration plus two reads).

The lesson is now three-for-three in this phase: **a check that reads a stream
it was never given, or a tool that aborted before reaching the code, reports
success indistinguishable from real success.** Gate on exit status; when
comparing two trees, verify BOTH runs completed before believing the diff.


### 10.10 The +11 test accounting, measured rather than asserted

Section 10.7 originally explained the rise from 692 to 703 as "10.4's five new
upload-debt tests, 10.5's two colouring tests, and the relocated seam test."
That sums to eight, not eleven, and a reviewer flagged the arithmetic. Worse, it
was written from memory rather than from a diff. Here is the measured version.

Diffing the test NAMES actually executed by both trees (`cargo test --workspace
--release`, staged with the dumps absent) gives eleven new tests:

**Five upload-debt tests** in `rnatwine-app/src/drawstate.rs` (10.4) —
`a_frame_whose_prepare_finds_no_gpu_state_leaves_the_upload_still_owed`,
`a_frame_where_egui_never_runs_prepare_also_keeps_the_debt`,
`consuming_at_callback_construction_loses_the_upload_forever`,
`settling_is_idempotent_so_a_doubled_prepare_cannot_desynchronise_it`,
`the_debt_handle_and_the_state_are_the_same_flag`. The first two are the ones
that fail on the pre-fix arrangement.

**Two colouring tests** in `rnatwine-run/src/atomistic.rs` (10.5) —
`the_full_atom_view_defaults_to_the_nucleotide_ramp_not_cpk`,
`residue_colouring_uses_the_supplied_ramp_and_element_colouring_ignores_it`.

**Four from the crate split** (10.2), which is what the original note missed:
splitting `atomistic.rs` put its test module in BOTH crates, so
`element_colours_follow_the_cpk_convention`,
`a_residue_index_past_the_coarse_model_is_detectable_before_drawing` and
`the_seam_is_implementable_without_touching_this_crate` now run on the
`rnatwine-run` side as well as the `rnatwine-app` side, and
`the_seam_the_renderer_declared_is_now_implemented` runs as a new integration
test in `rnatwine-app/tests/atom_seam.rs` alongside its retained unit half.
Five source functions are genuinely new (7 counting the two colouring tests);
the remaining four are existing assertions now executed in a second place.

**A false alarm on the way, worth recording so nobody re-raises it.** The same
name diff appeared to show two tests LOST —
`termination_labels_use_the_three_outcome_contract` and
`the_optimiser_reaches_pythons_subset_minimum`. They are not lost. My diff
deduplicated test names (`sort -u`), so a name that runs in several binaries
collapsed to one entry and the counts on either side stopped being comparable.
Both tests run and pass: `cargo test -p rnatwine-core --release --test
elastic_parity -- --list` names them, and the binary reports **20 passed, 0
failed, 1 ignored**. Only `full_model_fold_reaches_the_reference_energy_and_metrics`
carries `#[ignore]` in that file, as it always has.

### `optimiser_parity`'s two dumps are gone too

The user's instruction was categorical — "delete the reference dumps outright...
do NOT keep any second copy anywhere in the staged repo" — and I had kept
`rnatwine-pdb/tests/refs/{powell,rotvec}.json` (3 KB) on the reasoning that they
are tiny and `optimiser_parity.rs` reads them unconditionally. That reasoning
addressed my convenience, not the instruction: they are SciPy output from
`porting/dump_optimiser.py`, which is a generated reference dump, not one of the
design-input exceptions the user carved out. A reviewer was right to flag it.

Removed, and `optimiser_parity.rs` given the same skip contract as every other
parity file — absent directory skips with a printed notice, present-but-partial
still fails loudly. `scripts/fetch_references.sh` already regenerates them.

---

# Phase 11 — de-vendoring the design inputs

The staged repository shipped 4.9 MB of design data in `fixtures/`: nine designs
under `Pyfurnace_revised/` and two small ones under `RNAtwine/tests/data`. That
was wrong, and the Python implementation had already said so —
`scripts/batch_designs.py` states that the registry lives with the data, not in
the repo, because "the .dat/.txt/forces files it points at are not
distributable." The Rust port now adopts the same convention rather than
inventing a second answer.

## What was removed

| item | before | after |
|---|---|---|
| `fixtures/` | 4.9 MB, 49 files, 11 designs | **gone** |
| push payload (excl. `target/`, `.git/`, `renders/`, `.DS_Store`) | 10.07 MB, 216 files | **5.17 MB, 167 files** |
| `loader::FIXTURES` / `loader::LARGE` | two `const [&str; N]` naming every design | **gone** — `loader::names()` reads the registry |
| `loader::repo_root()` | `<crate>/../fixtures` | **gone** |
| `configs/*.toml` `designs = "/Users/cgeary/…"` | five files carrying an absolute home path | `designs = ""` + a pointer to `RNATWINE_DESIGNS` |

The vendored copies were verified byte-identical to the external registry before
deletion (recursive diff plus `cmp` on all 49 files: no file present only in the
vendored copy, no content mismatch), so nothing unique was lost.

**The baked 3HT motif stays.** `KL_3HT_RUNG_NM`, `KL_3HT_DIAG_A_NM` and
`KL_3HT_DIAG_B_NM` in `model/kissing_loop.rs` are three `f64` constants measured
from a design; numbers derived from a design are not the design, and they were
approved directly. The name `3HT` also stays where it identifies those
constants' provenance — including as `MOTIF_SOURCE` in
`tests/phase9_baked_motif.rs`, which is the one place a design name is still
used to look something up. It resolves through the registry like everything
else, so an absent registry skips rather than failing.

## `RNATWINE_DESIGNS`

New module: **`rnatwine-core/src/registry.rs`**. It went in `core` rather than
`run` because the integration tests of four crates need the same resolution and
every crate already depends on `core`.

Accepted values, matching what `batch_designs.py` accepts:

* a **directory**, scanned one level deep, which covers BOTH layouts at once —
  per-design subdirectories (`<root>/<name>/<name>.dat`) and flat
  (`<root>/<name>.dat`). A folder holding some of each resolves all of them.
* a **path list**, joined with the platform separator. An earlier root shadows a
  later one; an entry that does not exist is reported and skipped rather than
  failing the whole resolution.
* a **registry file** (TOML): `roots`, `[references]`, `[goldens]`.
* a file this module cannot parse — the Python side's `designs.py` is the case
  that matters — degrades to using the file's own parent directory as a root.
  That mirrors what `batch_designs.py` does with the same value, so one setting
  serves both implementations.

**Unset or empty is `None`, not an error.** Every consumer prints
`SKIP: … RNATWINE_DESIGNS …` and returns.

### Two decisions inside the resolver

**1. There is no computed reference fallback, and that is deliberate.** The first
implementation had one: a design that cannot source its own kissing-loop
template takes the smallest self-sourcing sibling in the same root. Its unit
test failed, and reading a real annotation file showed why the rule was wrong in
principle rather than in detail — whether a loop is open is decided by the
**maximum rung gap in the built coordinates**, not by the annotation's `dE`
field and not by the dot-bracket (an export annotates closed loops `dE = 0.0`).
Any rule cheap enough to run during path resolution is therefore a guess, and a
guessed reference changes the physics silently instead of failing. So the
mapping is data: `[references]` in the registry file, which is where the Python
side already keeps it (`BREF` in `designs.py`). A design with no entry is built
with no reference, `build_case` runs its own four-step chain, and the report says
which template it used.

**2. The port's golden tables moved into the registry too.** This was not in the
brief and is the one structural change beyond it. `pipeline.rs` carried
`FOLD_REFERENCE` and `EXPORT_BUILT_REFERENCE`, `tests/fixtures.rs` carried
`EXPECTED`, and `params_rerun.rs`/`export_parity.rs` carried more of the same:
per-design nucleotide counts, formed-loop counts, clash counts, solved energies,
atom counts and tolerance fractions. **A measured energy describes a design as
surely as its name does**, so `[goldens.<design>]` now holds them, with typed
accessors (`golden_f64` / `golden_usize` / `golden_str`). The consequence is a
clean split in every affected test: **invariants** are asserted on every design
unconditionally (formed ≤ total, finite energy, scene agrees with report, median
O3'–P at the ideal), and **recorded values** are compared only where the
registry declares them, with the measurement printed otherwise.

## The skip contract, extended — and one bug it exposed

The Phase 10 discipline was preserved: skip cleanly when the data is absent, fail
loudly when it is *partially* present. `tests/common/mod.rs` (copied into all
four crates' test directories) does both:

* the fixture list is **derived from the reference set** — one fixture per
  `<name>.json` — rather than declared, so a `const` list of design names is not
  needed and cannot drift from the data;
* `require_design` **panics** when a registry is configured but does not hold a
  fixture the reference set names, naming the variable and the roots scanned.

Converting the fixture list from a `const` to a derived list surfaced a latent
defect in two `elastic_parity` tests. Their skip guard was
`let Some(r) = load(name) else { return };` — *inside* the loop. With a six-name
`const` and no reference dumps, the first iteration returned and the trailing
`assert_eq!(checked, 6)` was never reached, so the test read as a pass. With a
derived list the loop body never runs at all, the guard never fires, and the
assertion fired on `checked == 0`. **The old form was passing for the wrong
reason.** Fixed by guarding the LIST rather than each iteration; 30 such guards
were added across seven files.

## Scrubbing the names: what was done, and what was not

Rule applied: **shipped code carries no design data, no design paths, no design
name lists, and no name-to-number tables.** Under it:

* `FIXTURES` / `LARGE` consts — gone.
* `discover.rs`'s in-crate test module — its nine-name census and its
  nucleotide-count table are replaced by properties: the folder scan and the
  registry resolver must agree on which designs exist (two independent code
  paths, so agreeing is a real check), and a scanned `n_nt` must equal an
  independent line count of the same `.dat`.
* the baked-default predicate test — was `assert_eq!(flagged, vec![four names])`;
  now asserts the predicate's *definition* (a design is flagged exactly when it
  declares no closed loop of its own) plus its converse, and prints the census.
  On the real registry it reports **4 of 11**, which is the same four.
* the `CROSSOVER_THRESHOLD_OXU` defect pin (standing rule 7) — was a transcribed
  0-and-56 on one named design; now a property over the registry: a lower
  threshold can never find fewer crossovers, and where the default reports zero
  while the inclusive threshold reports a population, **every** edge it finds
  must be inter-helical by the base-pair-partner test. The defect is still
  pinned; the count is no longer transcribed.
* the bKL census — was "seven on one design and none elsewhere"; now the bKL
  *signature* (undeclared, 6 bp, 10.5–11.1 Å, rise asymmetry > 0.25 Å) on every
  detected loop, with the census printed. On the real registry: **7 detected
  across 11 designs, 1 design carrying them** — the same seven.
* `prefs.rs`'s test fixture — `/Users/x/RNAmodeling/Pyfurnace_revised` and a
  design name became `/home/someone/rna/my_designs` and `my_design`.
* CI's smoke test folded a vendored design; it now exercises `--help`, an empty
  folder and a missing folder, all of which need no design data.
* `scripts/fetch_references.sh` wrote PDB and per-case dumps into
  `fixtures/RNAtwine/porting/`; they now go to `rnatwine-pdb/tests/refs/pdb` and
  `rnatwine-core/tests/refs/case`.

**What was NOT done, and why.** After the above, `grep` still finds **236
mentions of the seven private design names across 40 shipped files** — almost
all single-name measurement provenance in physics doc comments ("measured on
`origami_base`: 0.0136", "5HTA reads 0/4 formed with every gap closed"). I did
not mass-edit those, for two reasons.

The first is the brief's own instruction not to make a large, hard-to-reverse
prose edit silently. The second is decisive and worth stating plainly:
**`PORT_LOG.md` and `PORT_NOTES.md` are in this same public repository and
enumerate every design by name with its nucleotide count and its solved energy**
— including the tables above. Scrubbing prose in the `.rs` files while the
engineering record stays would not reduce disclosure at all; it would only make
the physics documentation harder to read, since the names there carry real
information about which structure a number was measured on.

So the choice is upstream of the source files, and it is the user's:

1. **Accept it.** Names in prose are weak disclosure next to the files, which are
   now gone. Nothing further to do.
2. **Move the record out.** Take `PORT_LOG.md` / `PORT_NOTES.md` out of the
   public repo (they are the engineering record, not the software), then scrubbing
   the remaining 236 prose mentions becomes worth doing and I can do it.
3. **Scrub both.** Substitute an opaque label per design consistently across
   source and record. This keeps every number and every argument but makes both
   materially harder to read, and the mapping has to live somewhere.

The count is reported rather than quietly reduced because a partial scrub that
looks complete is worse than a documented one that is not.

## Measured

Both runs use `--test-threads=1 --nocapture` and the Phase 10 attribution
method: cargo counts a test that prints a notice and returns early as a pass, so
the asserting/skipping split is measured from per-test output rather than from
the summary line.

| run | passing | asserting | skipping | failed | ignored |
|---|---|---|---|---|---|
| `RNATWINE_DESIGNS` unset (fresh clone) | 713 | 611 | 102 | **0** | 12 |
| `RNATWINE_DESIGNS` set (real registry) | 713 | 635 | 78 | **0** | 12 |
| `--ignored`, registry set | 12 | 12 | 0 | **0** | — |

Against the Phase 10 baseline of 703 passing / 632 asserting / 71 skipping: the
+10 passing is the 11 new `registry` unit tests less one superseded test removed
(a named-design crossover pin folded into the property version). Asserting rose
by 3 and skipping by 7 with designs present, because several tests that
previously asserted a transcribed number now assert invariants plus a golden and
skip the golden arm where none is declared.

**The six-fixture parity table is unchanged.** Every energy, termination, KL
count, clash count and RMSD reproduces the recorded value to the printed digit:
`origami_base` 48.015943 · `origami_plus2` 48.189811 · `3HT` 96.101070 ·
`5HTA` 3289.988723 · `6HBC_prog` 4571.573056 · `Nanopore_8H_bKL` 3055.513644,
all `converged`. Export figures likewise (`compared 6 of 11 exported design(s)
against a recorded golden`).

**The coax-off recipe reproduces exactly**, through the CLI with the registry
set: **energy 924.888471, converged, KL formed 5/5, delivered diagonal stiffness
120000.0 pN/nm (was 30000.0), 9316 iterations, 1 hard clash.** The split is
reported as 4 pre-closed + 1 travelled, not pooled.

### Two findings from the property rewrites

Restating named-design assertions as properties over the whole registry ran them
on five designs the six-fixture set never touched, and two assertions that had
looked safe were wrong:

1. **A loop open at the built geometry can form after relaxation.** The original
   test asserted that the open-at-built loops are exactly the ones that do not
   form — true on the six, false on `Box_straight_flexible_lids`, where loop 2 is
   open at built and formed after the solve. That is the solver working. The
   property now covers only open loops that did *not* form, and asserts what
   actually separates them from the formed population: twist register, not gap.
2. **A design with zero hard clashes cannot have its clash count made worse.**
   The capsule A/B test asserted a strict increase when the only steric term is
   removed. Picking the first design with a declared reference selected one that
   reads 0 clashes at adopted settings, so `0 -> 0` failed for a reason that is
   not a defect. The test now selects on the property it needs (a design whose
   recorded `clashes` golden is non-zero) and skips with a reason when the
   registry holds none.

Both were found by execution, not by review.

## Verified by execution vs by compilation

**By execution:** the registry resolver (11 unit tests incl. both layouts, path
lists, shadowing, an unparseable registry file, goldens); both full suite runs;
all 12 `--ignored` multi-design tests; the six-fixture fold and export tables;
the coax-off recipe through the release CLI; `rnatwine discover` on an empty
folder and on a missing folder; all five shipped configs through the validated
reader; `prefs` (7/7) including reopening on `last_folder`, a corrupt file, and
a missing file yielding defaults.

**By compilation and unit test only:** the GUI itself. This machine has no
Metal device (`MTLCreateSystemDefaultDevice()` returns NULL), so `rnatwine-app`
cannot be launched or screenshotted. The rewired fixture picker — defaulting to
whatever the registry resolves first, and showing a hint instead of a control
when it resolves nothing — is compile-checked and its scene-level assertions run
headless, but no window was opened. The `prefs` round trip that governs
reopening on the last folder IS executed; what is unverified is the egui widget
drawing it.

**Not run:** the Python-derived parity dumps are still absent from this checkout
(removed in Phase 10), so every reference *comparison* skipped in both runs.
That is why the skipping counts are as high as they are, and it is unchanged by
this phase — but it means "the parity table is unchanged" above rests on the
port's own recorded goldens, not on a fresh Python comparison.

## Also in this phase: the macOS release notes

Unrelated to de-vendoring, corrected on the user's report. The notes told macOS
users to right-click and choose Open — **current macOS offers no Open button for
an unsigned app; the dialog offers only Move to Trash and Done** — and to run
`xattr -d com.apple.quarantine`, which publishes a command for defeating a
security check on a downloaded binary. Both removed. The section now leads with
**building from source** (a locally compiled binary is never quarantined, so
there is no dialog at all), then the prebuilt app with the accurate sequence from
Apple's own help: attempt the launch first, then System Settings → Privacy &
Security, **scroll to the bottom**, Open Anyway, password. Both details that
decide whether it works are stated — the button only exists for about an hour
after a refused launch, and it sits at the bottom of a long pane. The CLI is
covered honestly as also quarantined. Nothing is described as signed without
"ad-hoc", and no notarisation is claimed.
`.github/workflows/README.md` gains a paragraph recording that notarisation is
the only real remedy, naming what would have to be added, and stating that it is
not set up.
