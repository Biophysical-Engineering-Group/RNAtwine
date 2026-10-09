---
name: rnatwine
description: "Run RNAtwine, the elastic relaxation engine for RNA origami, through its `rnatwine` CLI: relax pyFuRNAce designs and read the result; choose kissing-loop roles and clasp isomers; build and relax dimers, rings, tubes and sheets from assembly configs; import PDB, mmCIF or oxRNA structures as designs; compare models with experimental structures (map coordinates, score, relax from a given start); edit stem and linker lengths; grow dendrimers; run parameter A/B tests; export PDB, mmCIF, oxDNA and pyFuRNAce files. Use when a user wants to model, check or compare an RNA origami structure with RNAtwine."
---

# Working with RNAtwine

RNAtwine relaxes an RNA origami design as an elastic truss: ideal helices from a pyFuRNAce
drawing meet badly at their kissing loops and junctions, and the relax spreads that mismatch
over the whole object. Everything here goes through one binary, `rnatwine`; the desktop app
(`rnatwine-app`) runs the same pipeline with a 3D view, for a user who wants to watch.

`rnatwine <command> --help` is the authority on options; this skill says which commands to
chain for which question. The model itself is described in `docs/` (start with
`docs/physics.md` and `docs/assembly.md`); what changed between versions is in `CHANGELOG.md`.

## Before you start

- **Find the binary:** `rnatwine --version`. If it isn't on `PATH`, build it from this repo
  with `cargo build --release -p rnatwine-cli` (binary at `target/release/rnatwine`) or
  install the CLI with `pip install .`. **Release builds only:** a debug build is far slower
  and returns slightly different energies.
- **Designs are given by path.** A pyFuRNAce export is a `.dat` with its `.txt` (dot-bracket)
  beside it, optionally `.top`, `_forces.txt` and `.json`; give any one file and the rest are
  found by stem. The repository ships no designs.
- **Ask before anything long.** A tile relaxes in seconds to a minute; a dimer with its
  conformer search, a tube or a growth run can take tens of minutes to hours. Before a
  batch or a long run, tell the user how many runs, roughly how long, and how many at once.
- **Size parallel runs to the machine.** Check load (`uptime`) and core count first. Large
  relaxes use extra threads themselves, and a dimer's conformer search solves several
  states side by side (`junction_state_workers`), so count those as several jobs.
- **Show structures.** Users judge models by eye: write a PDB (or mmCIF for large
  assemblies, chosen by the file extension) and hand over the file, rather than only a table
  of numbers.

## Reading a result

Every `relax` prints a report. A result is these four lines together, never energy alone:

| report line | meaning |
|---|---|
| `energy` | elastic energy, pN·nm; comparable only between runs of the same design under the same model (flags) |
| `grad ratio` | **the convergence test: below 6e-5 is converged.** The `termination` label (`converged`, `iteration_cap`, `abnormal`) is unreliable on its own: `abnormal` often appears on converged runs, and a run can say `converged` and still stall |
| `hard clashes` | nucleotide contacts closer than 0.45 nm (`close contacts` counts 0.45–0.60 nm) |
| `KL formed` | kissing loops closed / total. A twist-register test, not a distance test: the per-loop lines give each loop's gap and twist error |

Also useful: `term energies` (which terms carry the strain), `final stage` (see below),
`clasps`, `loop roles`, `RMSD from built`, and for assemblies the `assembly` block (placement,
per-join gaps, per-copy strain, the `junction states:` list with `<- kept`, and the
`facing offsets relaxed` / `ring starts relaxed` lines naming the start that was kept).

For an assembly of identical copies, the `symmetry` line says how it was solved: `solved as a
Cn ring` gives the axis and the `gradient asymmetry` at the start (near 0 when every copy is
modelled alike); `[COPIES NOT MODELLED ALIKE ...]` marks a result that is only a constrained
minimum, with the cause where known; `not solved as a ring (why)` means the copies were
solved each on its own (a lattice, an open chain, a join with no counterpart one copy on).

At the default flags **a relax is two solves**: the relax, then a final crossover stage from
its result (`xo_stage`). The four numbers are the final stage's; the `final stage` line gives
the first solve's.

Comparing two models: energies of different flag sets are not comparable. Compare
convergence, clashes, loops formed and the fit to an experimental structure instead.
Results are deterministic and do not depend on thread count.

## Tasks

### First look at a design (no solve)

```bash
rnatwine inventory tile.dat          # strands, stems, kissing loops, junctions
rnatwine loops tile.dat              # every kissing loop, its drawn gap and its role
rnatwine validate tile.dat           # the drawn geometry against covalent limits
rnatwine discover designs/           # which designs in a folder (and one level down) will build
rnatwine export-pdb --built tile.dat drawn.pdb   # the design as drawn, all-atom
```

### Relax one design

```bash
rnatwine relax tile.dat --pdb relaxed.pdb --write-dat relaxed.dat --save run.rtrun
rnatwine report run.rtrun                    # re-print without solving
rnatwine export-pdb run.rtrun relaxed.cif    # re-export (PDB or mmCIF by extension)
```

`--write-dat` also writes a `.top` beside it, so the pair opens in oxView. Name outputs apart
from the design's own files.

### Kissing-loop roles and clasp isomers

Every declared kissing loop has a role: `close` (its halves pair on this tile), `open` (left
free) or `join` (a connector to another copy, free on a lone tile). By default a loop drawn
more than 10 nm open is `open` and the rest `close`. Change one when the drawing's default
is wrong for the question:

```bash
rnatwine loops tile.dat --role 3=open --role 4=join --save   # writes tile.loops.toml beside it
rnatwine relax tile.dat --set clasp_isomer_other=1           # loop "1" closes in its other isomer
```

A clasp's isomer is the user's choice per loop; it is not searched automatically. To compare
isomers, relax each and compare fits and clashes, not energies alone.

### Assemblies: dimers, rings, tubes and sheets

A run config with an `[assembly]` block relaxes several copies (`docs/assembly.md`):

```toml
[assembly]
copies = 2
[[assembly.join]]
a = { copy = 0, site = "5" }     # site = a loop key
b = { copy = 1, site = "5" }
[[assembly.join]]
a = { copy = 1, site = "5" }
b = { copy = 0, site = "5" }
```

```bash
rnatwine export-pdb --built --config dimer.toml tile.dat placed.pdb   # look at the placement first
rnatwine relax --config dimer.toml tile.dat --pdb dimer.pdb --write-dat dimer.dat
```

- **Tubes and sheets:** `[assembly.lattice]` (`rows`, `length`, `closed`, `seam`, `up_site`,
  `down_site`, `face`); a closed tube needs an even row count. Use mmCIF for large ones.
- **Junction stacking states:** for two-copy assemblies (`assembly_junction_states =
  "dimers"`, the default; `"all"` for larger ones, `"off"` to keep the drawing), every
  terminal four-way junction next to a joined site is solved in each stacking state and the
  lowest-energy converged state kept; the report lists them all. A junction whose pivot
  would open a loop the drawing closes is kept as drawn. Name one state yourself with
  `[[assembly.pivot]]` (`steps`, `turn`), which solves only it.
- **A dimer joined to itself through one loop both ways** is placed facing, and relaxed from
  three offsets with the lowest final energy kept. That is three relaxes;
  `--set assembly_facing_offset_nm=4` fixes the offset when you need one run.
- **A ring of three or more copies joined alike** (copy k to copy k + 1 all round) has two
  symmetric starts: a flat belt about the join's own screw axis (`assembly_belt`; each copy
  keeps the orientation its join gives it) and a ring about the copy's smallest principal
  axis (`assembly_expand`; suits a flat tile drawn to lie in the ring). By default both are
  relaxed and the lowest final energy kept: two relaxes. `--set assembly_belt_radius_nm=R`
  runs the belt alone with copy 0's centroid R nm from the axis; `assembly_expand=false` or
  `assembly_belt=false` runs one start. The relaxed ring keeps the arrangement its start
  sets, so when the ring's size matters, compare a few radii by fit, clashes and
  convergence, and say which radius a result came from. A belt far wider than the join fit's
  own radius does not make the copies approach intact: their joined arms stretch across the
  gap and the ring stays strained (TetGI-T from 12-20 nm: E 264-339 against 79).
- **A ring through two half-declared sites** (pyFuRNAce exported the joining loop as two
  unpaired halves, e.g. `0_1` and `0_2`): join copy k's one site to copy k + 1's other, once
  per copy (in the app: tick one site and pick the other under "pairs with"). Ticking both
  joins every neighbour pair twice and claims each half twice. Giving the two cells one
  pseudoknot id pair in pyFuRNAce (`1` and `1'`) declares the loop instead; its arms are then
  swung open before the copies are placed, which can relax a little lower.
- **An assembly's joins are modelled alike from any start.** A join apart at the start gets
  its kissing-loop rungs only until it forms; each stage of the stiffness ramp runs to
  convergence (`kl_cage_ramp_converge`), so where a stage stops no longer depends on how far
  apart the copies started; and a loop joined between copies keeps full hinge stiffness
  (`clasp_joins` off), since softening it only frees the arms that set how the copies sit.
  Assembly relaxes take longer (a dimer with its three facing offsets: 5-9 min).
- **Rings and dimers of identical copies are solved exactly symmetric**
  (`assembly_symmetric`): copy k is copy 0 turned k * 360 / n degrees about one axis, so the
  copies cannot drift into different shapes. Read the `symmetry` line (above). Such a solve
  cannot reach an asymmetric minimum; to check that none is lower, relax again with
  `--set assembly_symmetric=false --start <the symmetric result's .dat>`.
- **Per-copy strain** in the report is what the joins cost, relative to one copy relaxed
  alone in the same run.
- Write only the keys you mean to change in a config's `[flags]`. A config holding a full
  dump of flags pins the defaults of the day it was written; check an old config with
  `scripts/rnatwine_tools.py pinned <config>`.

### Import a structure (PDB, mmCIF, oxRNA)

For a structure with no pyFuRNAce annotation: a deposit, a model from another tool, an oxRNA
configuration (`docs/pdb_import.md`).

```bash
rnatwine import model.cif --out designs/            # -> designs/model/ with .dat/.top/.txt and model.import.toml
rnatwine import conf.top conf.dat --out designs/    # an oxRNA configuration (--frame N for a trajectory)
rnatwine relax designs/model/model.dat --pdb out.pdb --source-numbering   # keep the input's chains and numbers
```

Read the import report before relaxing: `INPUT PATCHED` lines (gaps joined across numbering),
crossings it released, `ambiguous` loops the user must assign (`--site KEY=RANGE`), locks it
made (`--unlock RANGE` declines one), and the input-versus-rebuild quality table. Override
inference with `--sequence` or `--dot-bracket` when the user has the intended ones. Wrong
numbering in the input is the user's to fix: report it rather than working around it.

`rnatwine pyfurnace-json designs/model/model.dat` writes the import as a pyFuRNAce `.json`
(one row per coaxial stack, kissing loops as pyFuRNAce cells), so the user can keep designing
in pyFuRNAce. It needs pyFuRNAce installed (found at run time; `--python` or
`RNATWINE_PYFURNACE_PYTHON`).

### Compare a model with an experimental structure

The model and the experiment as the same design, then three questions:

```bash
# 1. the experimental coordinates in the design's order (both imported; chains per copy)
rnatwine map-coords designs/tile/tile.dat --from designs/dep/dep.dat --chains A,B --out dep_in_tile_order.dat
# 2. the model's energy at the experimental arrangement, per term, without solving
rnatwine score designs/tile/tile.dat --coords dep_in_tile_order.dat --config dimer.toml
# 3. does the model hold that arrangement? relax from it, then compare with a relax from the placement
rnatwine relax designs/tile/tile.dat --config dimer.toml --start dep_in_tile_order.dat --pdb from_dep.pdb
```

An unrelaxed experimental structure scores high from local deviations alone, so compare
arrangements by relaxing both in the same model (`--start`) and scoring the results. For the
fit itself, superpose C1′ atoms: `scripts/rnatwine_tools.py rmsd model.pdb experiment.cif`
(same residues in the same order). For a different design than the deposit (another sequence
or length), compare by shape, not residue by residue.

### Edit lengths and see the effect

```bash
rnatwine adjust tile.dat --edit 407:+1 --out out/adj                   # +1 bp at nucleotide 407 (0-based .top order)
rnatwine adjust tile.dat --edit 407:+2 --edit 120:-1 --relax --pdb out/adj.pdb --out out/adj
rnatwine adjust tile.dat --edit 407:+1 --relax --quick --out out/adj   # fast, approximate relax after each edit
rnatwine adjust tile.dat --edit 407:+1nt --out out/adj                  # an unpaired nucleotide after a paired one: a bulge
```

Stems and dovetails take ±base pairs, linkers ±nucleotides; `NT:+Knt` at a paired nucleotide
inserts K unpaired ones after it (a bulge, native engine only). Each edit's position is in
the numbering the edits before it left. The native engine (default) edits any design,
imports included; `--engine pyfurnace` edits the design's `.json` through the user's
pyFuRNAce. Refused sites (kissing-loop halves, hairpin loops, locked motifs) come back with
the reason. `--relax` relaxes from the shape carried across each edit, which can reach a
different minimum than relaxing the edited design from its drawing. `--quick` relaxes are a
fast, approximate look: they can settle where a full relax cannot go (most often after
several pairs are added in one place) and can keep clashes. Label such numbers "quick", and
for a result to keep, relax the written design with `rnatwine relax`. The app's Adjust tab
does the same interactively, also on assemblies; its top-bar Relax is the full relax.

### Grow a dendrimer or droplet

```bash
rnatwine grow tile.dat --copies 40 --seed 1 --target-mg-ml 50 --snapshot-dir out/grow --pdb out/grown.cif
rnatwine grow tile.dat --copies 80 --resume-joins out/grow/copies_0040.toml --resume-from out/grow/copies_0040.pos
```

Units attach one at a time (or `--chunk` at a time) to free arms, relaxing between. Long:
estimate from a short run and ask before a large one.

### Parameter questions

```bash
rnatwine ab tile.dat --set curl_scale=0.1 --expect "less helix curl at the seams"   # one design, two arms
rnatwine relax tile.dat --set k=v --set k2=v2 --save-config resolved.toml           # any flag; the resolved set saved
```

`configs/adopted.toml` documents every default with its reason; `CHANGELOG.md` says when a
default moved, and energies from before a move are not comparable with energies after it
(for example the propeller shaft read from the current coordinates, `propeller_live_shaft`,
the symmetric ring and belt defaults above, and the converged ramp and stiff joined loops of
2026-10-09). Unknown, retired or contradictory flags are
refused at load with the reason; read it rather than working around it. When testing a change, run it on several designs and judge by the fit to experimental
structures, clashes and convergence.

### Diagnostics

- `export-pdb --built` and `RMSD from built`: how far the relax moved the drawing.
- `term energies`: which terms hold the strain.
- `export-pdb --stack-fit-csv f.csv`: helical fit per piece and per stack.
- `validate --csv f.csv`: drawn geometry against covalent limits, defect by defect.

### Hand off to other tools

- **oxView:** the `--write-dat` `.dat` with its `.top`.
- **ChimeraX, PyMOL, Mol\*:** `--pdb` or `export-pdb`, PDB or mmCIF by extension.
- **pyFuRNAce:** `pyfurnace-json` (an import's drawing), or `pyfurnace-json design.dat --coords relaxed.dat` (a relaxed shape in the design's own `.json`). pyFuRNAce's own Relax page calls this CLI (`rnatwine` on `PATH`, or `RNATWINE_BIN`).

## Scripting

`scripts/rnatwine_tools.py` (standard library; `numpy` for `rmsd`):

```bash
python .claude/skills/rnatwine/scripts/rnatwine_tools.py report out/*.log        # the four metrics per log
python .claude/skills/rnatwine/scripts/rnatwine_tools.py pinned old_config.toml  # flags it pins away from configs/adopted.toml
python .claude/skills/rnatwine/scripts/rnatwine_tools.py rmsd a.pdb b.cif        # superposed C1' RMSD, nm
python .claude/skills/rnatwine/scripts/rnatwine_tools.py batch jobs.tsv out/ -j 4  # one relax per line: tag<TAB>arguments
```

From Python, import it for `parse_report`, `run_relax`, `run_batch` and `c1_rmsd`.

## Pitfalls

- A config key the code no longer knows, or a contradictory pair, is refused at load. Fix
  the config; don't drop the check.
- An assembly's `--write-dat` refuses to replace the design's own `.top`.
- `--set` takes numbers, `true`/`false`, or strings (`clasp_isomer_other=1` is a string key
  list, comma-separated).
- `kl_formed` can read "not formed" for a loop closed in distance; look at its twist error.
- The `termination` label alone says little; the gradient ratio decides.
