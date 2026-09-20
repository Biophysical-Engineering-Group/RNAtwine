# RNAtwine (Rust)

## Install

```bash
pip install rnatwine
```

That is the whole install. The wheel carries the **compiled CLI**, so there is no
Rust toolchain, no compiler and no system library involved at install time — the
headless crates link nothing but libc. `rnatwine` lands in the environment's
scripts directory and is on `PATH` whenever that environment is active:

```bash
rnatwine --version
rnatwine relax mydesign.dat --pdb mydesign_relaxed.pdb
```

One wheel per platform serves every Python version (the tag is
`py3-none-<platform>`), because what it ships is a binary rather than an
extension module. Linux x86_64/aarch64, macOS arm64/x86_64 and Windows x64 are
built by `.github/workflows/wheels.yml` and published on a `v*` tag.

From a checkout, `pip install .` builds the same wheel. The profile is pinned to
`release` in `pyproject.toml`, and that is load-bearing rather than a
preference: a `dev`-profile build of this solver returns *different numbers* (a
reference design reads 257.288764 under `dev` against 257.290352 under
`release`, from the optimiser's float contraction), so every figure this project
reports would disagree with a wheel built any other way.

The GUI is deliberately not in the wheel. `rnatwine-app` and its
eframe/wgpu/egui/rfd tree are a separate artifact built by `release.yml`; the
wheel names only `rnatwine-cli`, whose dependency graph a CI job asserts is
GUI-free.

### From pyFuRNAce

```bash
pip install "pyfurnace[relax]"
```

pulls this CLI and `oxdna-analysis-tools` together. Both are needed: pyFuRNAce
writes the mutual-trap file RNAtwine reads base pairs from only when OAT
imports, and skips it with a swallowed warning otherwise.


**Elastic relaxation of RNA origami designs.** You export a design from
[PyfuRNAce](https://pyfurnace.de) as an oxDNA `.dat`/`.top` pair plus a forces
file; the ideal helices in that export do not quite meet, so its kissing loops
are left mismatched. RNAtwine treats the structure as an elastic truss and
minimises its energy, so the loops close and the residual distortion is
distributed over the whole object instead of tearing the geometry where the
mismatch happened to be. Out comes a relaxed `.dat`, a report, and optionally an
all-atom PDB.

This is a Rust port of the Python implementation (RNAtwine 0.44.0). It is a port,
not a reimplementation: the physics terms, the solver and the exporter were
matched against the original term by term, and the numbers agree to the
tolerances set out under "Parity references" below.

Two front ends over **one** pipeline:

| | what it is | needs a GPU |
|---|---|---|
| `rnatwine` | headless CLI — solve, report, export, A/B two parameter sets | no |
| `rnatwine-app` | native desktop viewer (egui + wgpu): load, solve, view in 3D, export | yes |

Both call the same `rnatwine-run` crate, so a scripted batch run and a click in
the GUI produce the same numbers by construction rather than by agreement.

---

## Build

Rust stable (1.98 or newer — `rust-toolchain.toml` pins the channel). Then:

```sh
cargo build --release
```

**Always `--release` if you are going to solve anything.** The optimiser is
L-BFGS-B over a few thousand nucleotides; a debug build of the largest design
here takes tens of minutes against about 1.7 seconds for a release build.

Run the test suite:

```sh
cargo test --workspace --release
```

A fresh clone reports **713 passing, 0 failed, 12 ignored**. Note carefully what
that number means: **103 of those 713 assert nothing** on a fresh clone. They are
parity tests whose reference data and design inputs are not in the repository, and
they print a `SKIP:` line and return — which cargo counts as a pass, because cargo
has no "skipped" state a test can enter at runtime. So the honest figure for a
fresh clone is **610 tests actually asserting**, and 103 waiting for data.

Grep the output for `SKIP:` to see which. Point `RNATWINE_DESIGNS` at a design set
(below) and 634 assert with 79 still waiting on the reference dumps; regenerate
those too and all 713 assert. The 12 `ignored` are slow multi-fixture solves behind
`--ignored`, which also pass.

Counts are measured single-threaded (`--test-threads=1`); a parallel run
miscounts the skips because the notices interleave.

### Linux system packages

The **CLI needs none.** The GUI needs development headers:

```sh
sudo apt-get install -y \
  libgtk-3-dev \                              # rfd (native file dialogs)
  libxkbcommon-dev libwayland-dev \           # winit (Wayland, keymaps)
  libxcb-render0-dev libxcb-shape0-dev libxcb-xfixes0-dev \
  libx11-dev libxrandr-dev libxi-dev libxcursor-dev \   # winit (X11)
  libvulkan-dev                               # wgpu (Vulkan loader)
```

macOS and Windows need nothing beyond the platform SDK.

---

## Pointing RNAtwine at your designs

**This repository ships no design data.** A PyfuRNAce export — the `.dat`/`.top`
pair, the `_forces.txt` and the pseudoknot `.txt` — is a research object
belonging to whoever designed it, so there is nothing here to fold until you
supply your own. The CLI and the app both take a path directly, and neither
needs any setup for that.

What `RNATWINE_DESIGNS` adds is a **registry**: a name-to-design mapping so the
tests, the examples and the app's fixture picker can resolve a design by name.
Same variable, same accepted values as the Python implementation's
`scripts/batch_designs.py`, so one setting serves both:

```sh
# A folder of per-design subdirectories — <root>/<name>/<name>.dat and siblings.
export RNATWINE_DESIGNS=/path/to/my_designs

# Or a flat folder — <root>/<name>.dat and siblings. Both layouts are scanned
# one level deep, so a folder holding some of each resolves all of them.
export RNATWINE_DESIGNS=/path/to/flat_designs

# Or several roots, joined the way PATH is (`;` on Windows).
export RNATWINE_DESIGNS=/path/to/my_designs:/path/to/flat_designs

# Or a registry FILE, which can also record the reference mapping.
export RNATWINE_DESIGNS=/path/to/designs.toml
```

A registry file looks like this. Paths are relative to the file unless absolute:

```toml
roots = ["my_designs", "more_designs"]

# Which sibling design supplies the undeformed kissing-loop template for a
# design that has no closed loop of its own. There is deliberately no computed
# fallback: openness is decided by the maximum rung gap in the built
# coordinates, so a rule cheap enough to run during path resolution would be a
# guess, and a guessed reference changes the physics silently rather than
# failing. A design with no entry is built with no reference, and the report
# says which template it ended up using.
[references]
my_variant = "my_base"

# Optional recorded results, so a parity test can compare against a number you
# measured rather than one this repository transcribed. Any subset of keys.
[goldens.my_variant]
energy = 48.189811
termination = "converged"
kl_formed = 1
kl_total = 1
```

**Unset means no designs are available, and that is not an error.** The suite
runs green on a fresh clone; every test that needs a design prints a `SKIP:`
line naming the variable. What is *not* tolerated is a half-populated
registry — if it resolves some of the designs a reference set names but not all
of them, the tests fail loudly rather than quietly folding four of six and
reporting green.

## Run the CLI

Every command takes a path. Pass the `.dat` and the `_forces.txt`, `.txt` and
optional `.top` siblings are located by stem:

```sh
# What is in this design? Topology only, no solve.
rnatwine inventory /path/to/my_design.dat

# Solve it and report.
rnatwine relax /path/to/my_design.dat

# Solve, save a reloadable run file, write the relaxed .dat and an all-atom PDB.
rnatwine relax /path/to/my_design.dat \
    --run out/d.rtrun --write-dat out/d_relaxed.dat --pdb out/d.pdb

# Try a parameter change against a baseline, both arms reported side by side.
rnatwine ab /path/to/my_design.dat \
    --set kl_diag_scale=4.0 --expect "should close the clasp loop"

# Which designs in this folder will build, and which need a reference?
rnatwine discover /path/to/my_designs
```

`rnatwine <command> --help` documents every flag; `--set key=value` overrides one
parameter through the same validated reader a config file uses, so a misspelled
or out-of-scope key is refused by name.

### Reading the output

Four numbers describe a solve and the report always prints all four — **energy
alone is not a result.** `termination` is `converged`, `iteration_cap` or
`abnormal`; hitting the cap is not success.

Kissing loops are reported as a gap **and** a twist error, never as a bare
formed/not-formed count. `kl_formed` is a 5-degree twist-register test, not a
distance test: a design can read 0-of-5 formed with every rung gap closed at
10.03 Å. Both numbers are printed for every loop for that reason.

---

## Run the app

```sh
cargo run --release -p rnatwine-app
```

On macOS, build a double-clickable bundle instead:

```sh
./scripts/bundle_macos.sh          # -> target/RNAtwine.app
```

A bundle you build yourself opens with no dialog: Gatekeeper quarantines
downloads, and nothing downloaded this one.

A bundle from the Releases page is a different matter. It is **ad-hoc signed**,
not Developer-ID signed and not notarised, so macOS refuses the first open and
you allow it once:

1. Double-click the app. macOS refuses it. The dialog offers only **Move to
   Trash** and **Done** — there is no Open button, and right-clicking the app
   does not produce one either on current macOS. Click **Done**.
2. Open **Apple menu → System Settings → Privacy & Security**.
3. **Scroll to the bottom** of that pane, to the **Security** section. The
   notice about the blocked app is the last thing on a long page.
4. Click **Open Anyway**, enter your login password, then **OK**.

Do step 1 first: the Open Anyway button only appears once macOS has refused the
app, and it stays for about an hour.

There is no installer for Linux or Windows; the release workflow ships plain
executables there.

---

## Repository layout

```
rnatwine-core/      geometry, physics terms, solver. Depends only on thiserror + toml.
rnatwine-pdb/       all-atom PDB export from the relaxed coarse model.
rnatwine-run/       the headless pipeline: discover, load, solve, save, export.
rnatwine-app/       the desktop app: renderer, egui shell, GPU instance building.
rnatwine-cli/       the `rnatwine` binary.

docs/               long-form reference: terms, physics, numerics, export, registry.
configs/            parameter files (physics flag sets). No design data.
assets/             application icon.
scripts/            macOS bundling.
```

`rnatwine-run` exists so the CLI links no GUI crate. Everything shared between
the two front ends lives there; `rnatwine-app` adds only the renderer and the
shell. If you are adding a feature that both front ends should have, it belongs
in `rnatwine-run`.

---

## Parity references

Most of the test suite compares this port against **dumps generated from Python
RNAtwine 0.44.0** — per-term energies, gradients, coordinates and report fields
for six fixtures. Those dumps are about 35 MB of generated floating-point arrays
that nobody reads by eye, so **they are not in this repository.** The parity
tests detect their absence, print the regeneration command and skip; the suite
runs green without them.

To turn them on, with a Python RNAtwine checkout to hand:

```sh
./scripts/fetch_references.sh /path/to/RNAtwine     # needs numpy + scipy
cargo test --workspace --release
```

The script runs the `porting/dump_*.py` generators and copies their output into
`rnatwine-core/tests/refs/`.

The **design inputs** are a different thing and are missing for a different
reason. The dumps are absent because they are 35 MB of generated floats nobody
reads; the designs are absent because they are not ours to distribute. The
dumps you can regenerate from a Python checkout, the designs you cannot — see
"Pointing RNAtwine at your designs" above. A parity test needs both, and skips
if either is missing.

### What was measured with them present

So a reader who never regenerates them can still see what the parity work
established, against Python RNAtwine 0.44.0 on six fixtures. Parity is measured
under the legacy flag set the Python references were generated with —
`Flags::legacy_python()`: coarse KL template, no motif weld cage, no branched
(bKL) motif, no cage ramp, midpoint twist observable, span-classified crossovers
rested on the inferred built length, and the legacy physics values
`k_stack_scale = 1/30`, `k_diagonal_bend = 459.5`, `curl_scale = 0.5`.
The shipped defaults (`configs/adopted.toml`) are the motif template, its weld
cage, the branched motif for bKLs, the cage ramp and the one-turn observable,
which have no Python counterpart, at the physics values tuned against deposited
structures (`k_stack_scale = 0.25`, `k_diagonal_bend = 8065.0`,
`curl_scale = 0.1`), with every crossover edge rested on the deposit span
(`crossover_rest_source = "deposit"`; the legacy `inferred` rests it on the
design's own built span), a covalent wall on every backbone step
(`backbone_wall = true`), the stack step across every design-coaxial seam
(`coaxial_seam_stack = true`) and the motif cage extended to the kissing-loop flank
nucleotides (`kl_flank_motif = true`; all three in
[docs/term_reference.md](docs/term_reference.md)). A run wanting the legacy physics
sets all twelve keys explicitly:

```sh
rnatwine relax <design>.dat \
  --set twist_axis=midpoint --set kl_template_source=coarse \
  --set kl_weld_motif=false --set kl_bkl_motif=false --set kl_cage_ramp=false \
  --set k_stack_scale=0.033333333333333333 --set k_diagonal_bend=459.5 \
  --set curl_scale=0.5 --set crossover_rest_source=inferred \
  --set backbone_wall=false --set coaxial_seam_stack=false --set kl_flank_motif=false
```

`curvature_wall` is OPT-IN and off in both sets, so it is not in that recipe. It caps
per-step helix curvature at a ceiling derived from inner-fibre compression; on the two
largest panel designs the coarse model cannot currently satisfy that ceiling, and the
run ends unconverged. `docs/term_reference.md` carries the derivation and the numbers.

Resetting only the five template/ramp flags gives the legacy geometry under the
adopted physics, which is neither the legacy result nor the adopted one.

* **Term energies: exact.** Every physics term reproduces the Python value
  bit-for-bit at the same input coordinates.
* **Built-geometry total energy: agrees to 1e-16** — floating-point round-off.
* **Gradients: agree to 1.1e-13.**
* **Solved energy: within 1.3e-3.** The residual is the optimiser's own path
  through a non-convex landscape, not a term disagreement: every term agrees
  bit-for-bit at the same coordinates, so the spread is accumulated along the
  iterate path rather than present in the energy function.
* **Every integer metric exact** — clash counts, close contacts, stacks
  disturbed, crossover edge populations, KL counts.
* **Every PDB atom count exact**, and coordinates exact except where the bend
  axis's SVD sign differs from numpy's — the one divergence the port cannot
  remove, asserted as such in `rnatwine-pdb/tests/export_parity.rs`. Parity is
  under `ExportOptions::legacy_python()`; the adopted export additionally
  closes each crossover linkage by refitting the two flanking sugar-phosphates
  under the deposit backbone prior (`crossover_unit = "deposit"`,
  [docs/pdb_export.md](docs/pdb_export.md)), and its summary reports how many
  crossover steps closed by the prior, by the phosphate rotation, or not at
  all, beside the seam defect count.
* **Each kissing-loop half is registered against the deposited motif**
  (`kl_flank_motif = true`, the adopted default; `false` is the legacy register
  and is pinned on the parity path). The library unit is a nine-nucleotide
  hairpin loop — two unpaired 5' flank nucleotides, six loop nucleotides, one
  unpaired 3' flank — and the register puts each design nucleotide on the
  library residue the motif's own site order gives it, so a half whose design
  context carries no 5' flank keeps its loop on the library's loop residues
  instead of sliding two positions along the unit. A flank nucleotide is placed
  from the unit only where the coarse motif cages it, which is the deposited
  `((..[[[[[[.))` context and nothing else; a flank outside that context stays
  on the generic linker path, since the library has no geometry to offer it
  there. On the reference set this removes every kl_flank seam defect and
  brings the whole unit within 2.4 A of the coarse trace
  ([docs/pdb_export.md](docs/pdb_export.md)).
* **Helical stacks are fitted as one continuous body** (`stack_fit =
  "chained"`, the adopted default; `"grid"` is the legacy per-piece fit and is
  pinned on the parity path). A stack is split on equal coarse-axis TURNING
  rather than equal length, and each piece after the first starts from its
  predecessor's terminal base-pair frame advanced by one ideal A-form step, so
  a join is continuous by construction instead of by agreement between two
  independent superpositions. Bend and phase are continuous with no
  45-degree ceiling, bounded only by the arc geometry the piece can hold. On
  the reference set this leaves NO in-stack backbone defect at any join the
  chain kept. The joins it does break are those where the coarse trace's
  accumulated arc length outruns `RISE_ANG` per step by up to 11.7 A across a
  stack, which no chain of ideal pieces can cover; the local step rise itself
  is A-form at the median in every design, matching the 7PTQ deposit
  ([docs/pdb_export.md](docs/pdb_export.md)).

And the single most sensitive result — one design under `configs/coax_off.toml`
with `kl_diag_scale=4.0`: **energy 924.888471, converged, 5/5 kissing loops
formed, delivered diagonal stiffness 120000.0 pN/nm.** Reproduced by this port
to every printed digit; it is the row to re-run first after any change. The
config ships; the design does not, and the expected values live in the
registry's `[goldens]` beside it.

On a fresh clone with neither the dumps nor a design registry the suite is
**738 passing / 0 failed / 12 ignored** — of which 633 assert and 105 skip. The
skip count is reported rather than hidden because cargo counts a test that
prints a notice and returns early as a pass, and "738 passing" on its own would
be a flattering way to describe a suite where 105 tests checked nothing. With a
design registry configured the split moves to 660 asserting / 78 skipping; with
the reference dumps as well, the remaining skips clear.

---

## Documentation

Each module carries a short header saying what it does and the facts a caller
needs at that spot. The long form lives in `docs/`:

| file | what is in it |
|---|---|
| [docs/term_reference.md](docs/term_reference.md) | every energy term: geometry, constants, gradient structure; model construction; kissing-loop templates and registers; the report checks |
| [docs/physics.md](docs/physics.md) | unit conventions and where each boundary sits, the tuned constants and what they were fitted against, the upstream behaviours reproduced deliberately |
| [docs/numerics.md](docs/numerics.md) | the L-BFGS-B fidelity specification, Levenberg-Marquardt, Powell, gradient checking, the neighbour grid |
| [docs/pdb_export.md](docs/pdb_export.md) | helix construction, the placement pass ordering and its claim-once invariant, backbone repair, the residue library |
| [docs/registry.md](docs/registry.md) | the `RNATWINE_DESIGNS` format: accepted layouts, the TOML file, the reference mapping, `[goldens]` |
| [docs/app.md](docs/app.md) | the shared run layer — session and history, scene and camera, the knob specification, run files, discovery — and the viewer on top of it |

* **"Parity references" above** — the term-by-term status against the Python
  implementation, the tolerances, and the one known divergence.
* `cargo doc --open` — per-item documentation at the definition sites.

---

## Licence

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 Cody Geary.

### The `_forces.txt` is optional

A PyfuRNAce `_forces.txt` holds one `mutual_trap` per base pair -- every pair, not
just the pseudoknots -- at one `stiff` and `r0` for the whole file, and only the two
particle indices are ever read from it. The `.txt` dot-bracket carries exactly that
pairing: round brackets for the nested secondary structure plus the `PK_BRACKETS`
layers for everything non-nested. So the file is redundant, and
`io::elastic_build::mutual_traps` derives the pair set from the `.txt` when it is
absent. A `.dat` plus a `.txt` is a complete design; `_forces.txt` and `.top` are
both optional.

Measured over every registry design that ships both, the derived set and the file
agree pair for pair (113, 240, 315, 600, 1014, 1106, 1141, 1311, 1315, 1940 and 6953
pairs). A present file is still read verbatim, so no existing design's result moves.

One trap, asserted in `tests/io_elastic_build.rs`: `&` separates strands in the
dot-bracket but is not a particle, since oxDNA numbers particles continuously across
strands. Counting it yields the right pair COUNT with every pair after the separator
shifted -- it was caught on the one three-strand design in the set, whose file and
derivation matched on 6953 pairs while disagreeing on which.
