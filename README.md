# RNAtwine (Rust)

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
tolerances recorded in [PORT_NOTES.md](PORT_NOTES.md).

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
L-BFGS-B over a few thousand nucleotides; a debug build of the 2573-nucleotide
nanopore fixture takes tens of minutes, a release build about 1.7 seconds.

Run the test suite:

```sh
cargo test --workspace --release
```

A fresh clone reports **703 passing, 0 failed, 11 ignored**. Note carefully what
that number means: **71 of those 703 assert nothing** on a fresh clone. They are
parity tests whose reference data is not in the repository, and they print a
`SKIP:` line and return — which cargo counts as a pass, because cargo has no
"skipped" state a test can enter at runtime. So the honest figure for a fresh
clone is **632 tests actually asserting**, and 71 waiting for data.

Grep the output for `SKIP:` to see which. Regenerate the references (below) and
all 703 assert; the 11 `ignored` are slow multi-fixture solves behind
`--ignored`, which also pass.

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

configs/            parameter files (physics flag sets). No design data.
assets/             application icon.
scripts/            macOS bundling.
dev/probes/         measurement probes from the port; see dev/README.md.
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
established, against Python RNAtwine 0.44.0 on six fixtures:

* **Term energies: exact.** Every physics term reproduces the Python value
  bit-for-bit at the same input coordinates.
* **Built-geometry total energy: agrees to 1e-16** — floating-point round-off.
* **Gradients: agree to 1.1e-13.**
* **Solved energy: within 1.3e-3.** The residual is the optimiser's own path
  through a non-convex landscape, not a term disagreement; `PORT_NOTES.md`
  separates the two.
* **Every integer metric exact** — clash counts, close contacts, stacks
  disturbed, crossover edge populations, KL counts.
* **Every PDB atom count exact**, and coordinates to the tolerance recorded in
  `PORT_NOTES.md`.

And the single most sensitive result — one design under `configs/coax_off.toml`
with `kl_diag_scale=4.0`: **energy 924.888471, converged, 5/5 kissing loops
formed, delivered diagonal stiffness 120000.0 pN/nm.** Reproduced by this port
to every printed digit; it is the row to re-run first after any change. The
config ships; the design does not, and the expected values live in the
registry's `[goldens]` beside it.

On a fresh clone with neither the dumps nor a design registry the suite is
**713 passing / 0 failed / 12 ignored** — of which 611 assert and 102 skip. The
skip count is reported rather than hidden because cargo counts a test that
prints a notice and returns early as a pass, and "713 passing" on its own would
be a flattering way to describe a suite where 102 tests checked nothing. With a
design registry configured the split moves to 635 asserting / 78 skipping; with
the reference dumps as well, the remaining skips clear.

---

## Documentation

* **[PORT_NOTES.md](PORT_NOTES.md)** — term-by-term parity status against the
  Python implementation, the tolerances, and the known divergences. Read this
  before trusting a number.
* **[PORT_LOG.md](PORT_LOG.md)** — the full development record, phase by phase:
  what was measured, what was tried and rejected, and why each constant is what
  it is. Long, and the reason most decisions in the code do not need re-deriving.
* `cargo doc --open` — the crate documentation is extensive and carries the
  physics reasoning at the definition sites.

---

## Licence

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 Cody Geary.
