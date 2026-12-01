---
name: rnatwine
description: "Run RNAtwine, the elastic relaxation engine for RNA origami, through its `rnatwine` CLI: relax pyFuRNAce designs and read the result; choose kissing-loop roles and clasp isomers; build and relax dimers, rings, tubes and sheets from assembly configs; import PDB, mmCIF or oxRNA structures as designs; compare models with experimental structures (map coordinates, score, relax from a given start); relax a model into a cryo-EM map; edit stem and linker lengths; grow dendrimers; run parameter A/B tests; export PDB, mmCIF, oxDNA and pyFuRNAce files. Use when a user wants to model, check or compare an RNA origami structure with RNAtwine."
---

# Working with RNAtwine

RNAtwine relaxes an RNA origami design as an elastic truss. Ideal helices from a pyFuRNAce
drawing meet badly at their kissing loops and junctions, and the relax spreads that mismatch
over the whole object. Everything here goes through one binary, `rnatwine`. The desktop app,
`rnatwine-app`, runs the same pipeline with a 3D view, for a user who wants to watch.

This file is plain Markdown for any coding agent, whichever tool reads it (the header above
is metadata some tools use to find it). `rnatwine <command> --help` is the authority on
options, and this skill says which commands to chain for which question. A test in the CLI
(`cargo test -p rnatwine-cli skill`) fails when this file names a command, option or flag the
CLI no longer has, so keep it in step with any change to them. The model itself is described in `docs/`, starting with
`docs/physics.md` and `docs/assembly.md`, and what changed between versions is in
`CHANGELOG.md`.

## Before you start

- **Find the binary:** `rnatwine --version`. If it is missing from `PATH`, use this repo's
  `bin/rnatwine` (written by `scripts/bundle_macos.sh`, which prints its full path), build it with
  `cargo build --release -p rnatwine-cli` (binary at `target/release/rnatwine`), or install
  the CLI with `pip install .`. **Release builds only:** a debug build is far slower
  and returns slightly different energies.
- **Designs are given by path.** A pyFuRNAce export is a `.dat` with its `.txt` (dot-bracket)
  beside it, and optionally `.top`, `_forces.txt` and `.json`. Give any one file, and the rest
  are found by stem.
- **The library:** `library/designs/` holds the published designs, each with its saved
  setups in `<design>/<stem>.setups/` (dimers, rings, isomers). `library/figures.csv` lists
  the command behind every figure model of the manuscript, run from `library/`, and
  `library/README.md` says how to rerun them.
- **Ask before anything long.** A tile relaxes in seconds to a minute. A dimer with its
  conformer search, a tube or a growth run can take tens of minutes to hours. Before a batch
  or a long run, tell the user how many runs, roughly how long, and how many at once.
- **Size parallel runs to the machine.** Check load with `uptime`, and the core count, first. Large
  relaxes use extra threads themselves, and a dimer's conformer search solves several states
  side by side, so count those as several jobs. `--threads N` (or `RNATWINE_THREADS`) sets the
  threads one run draws on, half the cores by default; above half, conformer searches and
  bent-copy starts run more at once. Results do not depend on it.
- **Show structures.** Users judge models by eye. Write a PDB (or mmCIF for large assemblies,
  chosen by the file extension) and hand over the file, rather than only a table of numbers.

## Reading a result

Every `relax` prints a report. A result is these four lines together, never energy alone:

| report line | meaning |
|---|---|
| `energy` | elastic energy, pN·nm; comparable only between runs of the same design under the same model (flags) |
| `grad ratio` | **the convergence test: below 6e-5 is converged.** The `termination` label (`converged`, `converged_newton`, `iteration_cap`, `settled`, `abnormal`) is unreliable on its own: `abnormal` often appears on converged runs, a run can say `converged` and still stall, and `settled` (the shape moved < 0.025 nm over the last 20000 iterations, from 100k on) is not a minimum. `converged_newton` (long solves: past 20,000 iterations, with \|g\| at or below 1 pN, the exact-Hessian preconditioner's Newton decrement is at most 0.1 kT) is converged; the `solver` line names the stop |
| `hard clashes` | nucleotide contacts closer than 0.45 nm (`close contacts` counts 0.45–0.60 nm) |
| `KL formed` | kissing loops closed / total. A twist-register test, not a distance test: the per-loop lines give each loop's gap and twist error |

Other useful lines are `term energies` (which terms carry the strain), `final stage` (see
below), `clasps`, `loop roles` and `RMSD from built`. `twist complement` gives each twist
step's stiffness, `K*` less what the bonded truss already holds there (median, extremes, steps
at 0), and `helix rise` how many steps carry the rise part. For assemblies there is also the
`assembly` block: placement, per-join gaps, per-copy strain, the `junction states:` list with
`<- kept`, and the `facing offsets relaxed` / `ring starts relaxed` / `bent-copy start` lines
naming the start that was kept.

After the final stage two more lines: `curvature` (the lowest Hessian modes at the end; along
a negative one the solve steps off and keeps the step only when 0.1 kT lower) and `thermal
spread` (harmonic RMSF per nucleotide at 310 K, written to `<out>.rmsf.csv`). With `--pdb` the
B-factor column holds that RMSF in A, NOT a B-factor (a REMARK says so), and 999.99 marks a
nucleotide the spread does not determine. Along a long chain's soft modes the RMSF is several
nm: read it as a guide to which parts are loose, not as a prediction.

For an assembly of identical copies, the `symmetry` line says how it was solved.
`solved as a Cn ring` gives the axis and the `gradient asymmetry` at the start, which is near
0 when every copy is modeled alike. `[COPIES NOT MODELLED ALIKE ...]` marks a result that is
only a constrained minimum, with the cause where known. `not solved as a ring (why)` means
that the copies were solved each on its own (a lattice, an open chain, a join without a
counterpart one copy on).

At the default flags **a relax is two solves**: the relax, then a final crossover stage from
its result (`xo_stage`). The four numbers are the final stage's, and the `final stage` line
gives the first solve's.

When comparing two models, remember that energies of different flag sets are incomparable.
Compare convergence, clashes, loops formed and the fit to an experimental structure instead.
Results are deterministic and independent of thread count.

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
free) or `join` (a connector to another copy, free on a lone tile). A loop drawn no farther
apart than the barrel tile's clasp (4.15 nm) closes, and a loop drawn farther apart that the
run's assembly joins across copies is a `join`. Any other loop is left without a role. Relax,
score, ring-scan, ab and grow refuse until it gets one, and the refusal lists each such loop
(key, halves, drawn distance). Decide from the design rather than from the distance: a
connector to another copy is `join`, and a loop the designer meant to close inside the tile is
`close`. There are three ways, the first two for one run:

```bash
rnatwine relax tile.dat --role 4=close                       # on any solving command
# or a [loops] table in the --config:  "4" = "close"
rnatwine loops tile.dat --role 3=join --role 4=close --save  # writes tile.loops.toml beside it
rnatwine loops tile.dat --config ring.toml                   # what a run of that config resolves
rnatwine relax tile.dat --set clasp_isomer_other=1           # loop "1" closes in its other isomer
```

`rnatwine loops`, `validate`, `export-pdb --built` and the app's viewer keep working with
undecided loops. They build them with the old 10 nm rule's role and say so.

A clasp's isomer is the user's choice per loop, and the relax leaves it as chosen. To compare
isomers, relax each and compare fits and clashes, not energies alone.

Several clasps sealing one seam (a triangle's corner loops, drawn far open side by side) can
wind around each other when they all close at once. `kl_close_order=driver_first` closes them
one stage at a time: the first alone, the others given the role open, each next stage adding
one, then the usual solves with every loop. It changes the schedule only, so the final energy
compares with a `together` run's:

```bash
rnatwine relax tri.dat --config triangle_closed.toml \
  --set kl_close_order=driver_first --set kl_close_keys=1,2,3   # 1 first, then 2, then 3
```

The `kl close order` lines give the order and, per stage, the energy (of that stage's model,
never comparable to the final one) and the added loop's gap and register. Without
`kl_close_keys` the clasp whose halves are nearest goes first. A driver not seated after its
stage sets the stages aside, the clasps closing together from the start, and the report says so.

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

- **Every assembly starts from the drawn tile.** Each copy is cut from the design as drawn,
  with none relaxed first, and a clasp named in `clasp_isomer_other` is turned on it. The
  notices say what the start was cut from and carry a `start overlap:` line: pairs of
  different copies within 0.60 nm where the relax starts, for which "none" is the expected
  reading.
- **Tubes and sheets:** `[assembly.lattice]` (`rows`, `length`, `closed`, `seam`, `up_site`,
  `down_site`, `face`). A closed tube needs an even row count. Use mmCIF for large ones. A
  lattice starts from the staged tile (`template = "staged"`), the default and the one
  exception to the drawn start, because a large tube stalls from `"drawn"`.
- **Strips:** a tile whose two connectors point different ways folds a head-to-tail chain
  back onto itself. `[assembly.strip] sites = ["1", "8"]` (with `copies`) joins copy k to
  k + 1 through each site in turn, both ways (the app's Strip topology).
- **Assemblies of relaxed runs (blocks):** build in rounds, such as rings relaxed first and then
  joined into an array. Save the first round (`relax --save ring4.rtrun`), then write a config
  of blocks, each a saved run, and the joins between them:

  ```toml
  [assembly]
  [[assembly.block]]
  run = "ring4.rtrun"   # relative to the config; count = 4 makes blocks 0-3 of one run
  count = 2
  [[assembly.block_join]]
  a = { block = 0, copy = 0, site = "1" }
  b = { block = 1, copy = 0, site = "1" }
  ```

  ```bash
  rnatwine export-pdb tile.dat start.pdb --config rings.toml --built --start   # the placed blocks
  rnatwine relax --config rings.toml tile.dat --save rings.rtrun --pdb rings.pdb
  ```

  The blocks expand into one ordinary assembly built from the drawings (every rest drawn, each
  block's joins and kept junction state carried, the junction-state search off); the relaxed
  blocks only place the start. Each block is fitted rigidly so its joining halves sit in the
  motif's slots against the blocks placed before it; a block closing a cycle is fitted to all
  of its joins, and its fit RMS shows how far the cycle is from closing rigidly. Read the
  `blocks` lines (each fit, each join's residual, `start overlap (the blocks' start)`). The
  saved run file is an ordinary assembly run (`report`, `score`, `export-pdb`, the app's Open).
  A block relaxed under another `clasp_isomer_other` or `kl_family` is refused; blocks may be
  runs of different designs (their copies get `[[assembly.copy]] design`).
- **Ring sizes:** `rnatwine ring-scan tile.dat --config ring.toml --sizes 3-8 --csv scan.csv`
  relaxes the config's join layout as a ring and as an open chain of each size. It prints the
  closure strain (`E_ring - E_chain`, also per copy and in kT). Each ring is the best of the
  ring starts below (the `start` column, and the CSV adds each start's energy and both radii).
  Each chain is relaxed from several starts and the lowest kept: its own placement (the
  bent-copy start below, where the joins repeat), the ring opened at each join, and chains cut from the rings one copy larger and smaller (the `from`
  column, and `spread` over the starts). Every ring is relaxed first, and a ring of alike
  copies gives one start of each kind, so a size takes about six to eight relaxes, and more where the chain takes the bent-copy
  start's turns (below). After the
  table it prints the chains' line fit (`mu`, `b`, residuals) and the closure against the
  fitted chain. A scan of many sizes can run in two phases, one job per size each way
  (`--rings-only --save-rings DIR`, then `--chains-from DIR`), with the per-size CSVs merged.
  Several sizes within about 1 kT per copy of the lowest is the expected result,
  since the experiments show a distribution of ring sizes too. Report the set of near-equal
  sizes rather than one predicted size.
- **Junction stacking states:** for two-copy assemblies (`assembly_junction_states = "dimers"`,
  the default; `"all"` for larger ones, `"off"` to keep the drawing), every terminal four-way
  junction next to a joined site is solved in each stacking state. The lowest-energy converged
  state is kept, and the report lists them all. A junction whose pivot would open a loop the
  drawing closes is kept as drawn. Name one state yourself with `[[assembly.pivot]]`
  (`steps`, `turn`), which solves only it.
- **A dimer joined to itself through one loop both ways** is placed facing and relaxed from
  three offsets, and the lowest final energy is kept. That is three relaxes, and
  `--set assembly_facing_offset_nm=4` fixes the offset when you need one run.
- **A chain or ring whose joins repeat** (every `p` copies) starts from a short chain of
  `3p + 1` copies with the same joins, relaxed first (`assembly_bent_start`, on). A chain is
  placed as copies of that chain's bent middle copy along its screw at seven turns (its own
  and -1.5 to +1.5 degrees a copy, 0.5 apart), each relaxed and the lowest kept; the
  `bent-copy start` line lists each start's energy and final turn. The short chain is also
  relaxed from seeds (its middle copy turned +-60 and +-120 degrees a copy; `--short-chain-seeds
  10` or `20` add more), and each distinct short-chain minimum within 10 kT gives the chain its
  own seven turns. With more than three minima, only the three whose first start ends lowest
  get all seven. So a chain takes 7 to 23 relaxes at the default seeds, several at once within
  the thread cap; the line lists the minima and every start. `--short-chains DIR` shares short chains between runs
  of the same design, joins and flags. Lattices, copies cut from several designs and joins
  with no repeat start from the drawing, with a notice. A kept start at either end of the scan
  (-1.5 or +1.5) may mean the best turn lies beyond it: say so. On long chains the best start
  found is a search result: different seeds or solver settings can move it by several kT.
  For a patient run, offer `--short-chain-seeds 10` or `20`. On the R8 study's nine chain jobs
  they cost about 2.2x and 2.9x the CPU of the default (1.1-4.8x by design). They lowered the
  best found by 0.26-1.25 kT a copy on 5 of the 9, by 0.02 on ROAD 3H-2DT, and by nothing on
  LCS16 (two chains) or RZB13-24. No seed set guarantees the lowest minimum.
- **A ring of three or more copies joined alike** (copy k to copy k + 1 all round) has three
  symmetric starts, and a fourth from the bent copy above (a belt of it, kept only when lowest):
  - a flat belt about the join's own screw axis at the join fit's radius (`assembly_belt`),
    each copy keeping the orientation its join gives it
  - the same belt at the radius that keeps the fit's copy-to-copy distance,
    `r_fit sin(turn / 2) / sin(pi / n)` (`assembly_belt_chord`). Above the size the fit's turn
    closes, the fit's radius lays copies through each other.
  - a ring about the copy's smallest principal axis (`assembly_expand`), which suits a flat
    tile drawn to lie in the ring

  By default all three are relaxed and the lowest final energy is kept, so a ring takes up to
  three relaxes. The chord start is skipped when within 1 % of the fit's radius, and the
  `ring starts relaxed` line gives each. `assembly_expand=false` runs the belt alone (at
  the chord radius with `assembly_belt_chord=true`), and `assembly_belt=false` runs the ring.
  The relaxed ring keeps the arrangement its start sets, so say which start a result came
  from. A belt far wider than either radius leaves the copies apart: their joined arms stretch
  across the gap and the ring stays strained.
- **A ring through two half-declared sites** arises when pyFuRNAce exported the joining loop
  as two unpaired halves, such as `0_1` and `0_2`. Join copy k's one site to copy k + 1's
  other, once per copy (in the app, tick one site and pick the other under "pairs with").
  Ticking both joins every neighbor pair twice and claims each half twice. Giving the two
  cells one pseudoknot id pair in pyFuRNAce (`1` and `1'`) declares the loop instead. Its arms
  are then swung open before the copies are placed, which can relax a little lower.
- **An assembly's joins are modeled alike from any start.** A join apart at the start gets its
  kissing-loop rungs only until it forms. Each stage of the stiffness ramp runs to convergence,
  so where a stage stops is independent of how far apart the copies started. A loop joined
  between copies keeps full hinge stiffness, since softening it only frees the arms that set
  how the copies sit. Assembly relaxes take longer (a dimer with its three facing offsets:
  5-9 min).
- **Rings and dimers of identical copies are solved exactly symmetric**
  (`assembly_symmetric`). Copy k is copy 0 turned k * 360 / n degrees about one axis, so the
  copies stay in one shape. Read the `symmetry` line (above). Such a solve cannot reach an
  asymmetric minimum. To check that none is lower, relax again with
  `--set assembly_symmetric=false --start <the symmetric result's .dat>`.
- **Per-copy strain** in the report is what the joins cost, relative to one copy relaxed alone
  in the same run, and `--set assembly_strain_report=false` skips that copy's solve.
- **Loops that can break** (`--set kl_break_test=true`, off by default). After the relax, each
  closed loop is released in a warm re-relax and left open if that frees more than
  6 times its free energy. The free energy is the export's `E`, else
  `RNAcofold` on the halves when it is on the PATH, else -6 kcal/mol, marked assumed. The
  scale is calibrated so that every loop of the deposited structures holds, with the most
  strained (a young clasp isomer that holds for hours) closest to breaking. It ranks strain
  and is no melting test. The report's `KL break test` table gives each loop's release, ratio
  and stem kinks.
- Write only the keys you mean to change in a config's `[flags]`. A config holding a full
  dump of flags pins the defaults of the day it was written. Check an old config with
  `skills/rnatwine/scripts/rnatwine_tools.py pinned <config>`.

### Import a structure (PDB, mmCIF, oxRNA)

Import is for a structure without a pyFuRNAce annotation: a deposit, a model from another
tool, or an oxRNA configuration (`docs/pdb_import.md`).

```bash
rnatwine import model.cif --out designs/            # -> designs/model/ with .dat/.top/.txt and model.import.toml
rnatwine import conf.top conf.dat --out designs/    # an oxRNA configuration (--frame N for a trajectory)
rnatwine relax designs/model/model.dat --pdb out.pdb --source-numbering   # keep the input's chains and numbers
```

Read the import report before relaxing. It gives the `INPUT PATCHED` lines (gaps joined across
numbering), the crossings it released, and the `ambiguous` loops the user must assign
(`--site KEY=RANGE`). It also gives the locks it made, which `--unlock RANGE` declines one by
one. By default (`--cage cores`) every core that H-bonds or stacks hold together is locked, a bulge
or a small junction included; a junction with neither between its helices stays free; `--cage contacts` locks only the large clusters, as imports
before did. A crossing helix of two or more Watson-Crick pairs that no loop takes, such as
Tetrahymena P14, is locked with its two loops, and each crossing helix is listed `locked` or
`free`. Last comes the input-versus-rebuild quality table. Override inference with
`--sequence` or `--dot-bracket` when the user has the intended ones. Wrong numbering in the
input is the user's to fix, so report it rather than working around it.

`rnatwine pyfurnace-json designs/model/model.dat` writes the import as a pyFuRNAce `.json`
(one row per coaxial stack, kissing loops as pyFuRNAce cells), so the user can keep designing
in pyFuRNAce. It needs pyFuRNAce installed, found at run time (`--python` or
`RNATWINE_PYFURNACE_PYTHON`).

### Compare a model with an experimental structure

For a quick measure, `compare` takes any structure or map as it is, no import needed:

```bash
rnatwine compare designs/tile/tile.dat --coords out/tile.rtrun --reference 7ptq.cif --csv dev.csv
rnatwine compare designs/tile/tile.dat --coords out/tile.rtrun --reference emd_13592.map --enclose 2.0
```

A chain whose sequence matches a strand (80% of aligned nucleotides identical, covering a
quarter of the shorter) is compared nucleotide for nucleotide: C1' RMSD after Kabsch
superposition. Otherwise, and for a map (MRC/CCP4, modes 0/1/2/6/12), the model's C1' sites are
fitted rigidly by ICP from four principal-axis starts into the reference's C1' sites or the
map's largest connected piece above a contour enclosing `--enclose` times the model's volume
(0.30 nm^3 a nucleotide); a map's mirror image is tried and kept when clearly better. `--csv`
writes each nucleotide's distance in A. The app's Inspect > Compare does the same.

`--reference` also takes another run file, to compare two runs:

```bash
rnatwine compare designs/tile/tile.dat --coords out/tile_b.rtrun --reference out/tile_a.rtrun --csv dev.csv
```

A run of the same design (as many nucleotides, the same sequence) is matched nucleotide i to
nucleotide i: the RMSD of the nucleotide sites after superposition, and the largest deviation.
An assembly's identical copies can be numbered differently in two runs of one structure, so
every labelling of the copies is tried (up to 4 copies; above, the cyclic shifts and their
reverses) and the lowest RMSD kept; a line `copies matched 1->2, 2->1 (model -> run)` says when
the numbering was not the best, with the RMSD as numbered. A run of another design goes through
the sequence match above, its strands as chains, else the shape fit. The reference run's
sequence comes from the design files its header names, else files of those names beside it,
else (when it names the design given) that design's; the `reference` line says which. The app's
Compare offers this session's runs and run files the same way.

For the energetics of an experimental arrangement, import the model and the experiment as the
same design, then ask three questions:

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
fit itself, superpose C1′ atoms with `skills/rnatwine/scripts/rnatwine_tools.py rmsd model.pdb experiment.cif`
(same residues in the same order). For a design other than the deposit's (another sequence or
length), compare by shape rather than residue by residue.

### Relax a model into a cryo-EM map

```bash
rnatwine relax designs/tile/tile.dat --config tile.toml --map emd_13630.map --map-pdb out/tile_in_map.pdb --map-dat out/tile_in_map.dat
# cross-check: fit one half map, score the other, which the relax never reads
rnatwine relax designs/tile/tile.dat --map emd_13630_half_map_1.map --map-check emd_13630_half_map_2.map
# how much the result depends on the weight
rnatwine relax designs/tile/tile.dat --map emd_13630.map --map-weight-scale 0.1
# the map's hand set (the hand its deposited model sits in)
rnatwine relax designs/tile/tile.dat --map emd_13630.map --map-hand as-read
```

The relax runs as without `--map` (its report and `--save`/`--write-dat`/`--pdb` are the
model's own minimum), then relaxes the result again with the map as a term of the energy. The
map is placed by `compare`'s fit (its mirror image when clearly better); its weight is a
Gaussian likelihood measured on the map (noise, resolution, the model's density scale), nothing
set by hand. The resolution comes from an EMDB header `emd-N.xml` beside the map, else
`--map-resolution A`. Read the `relax into map` block: the placement line (when the best fit in
another orientation is close to the kept one, the registration may be wrong; a near-symmetric
design can be placed end for end), then elastic energy before and after, the map term, the four
result numbers of the fitted structure, `handedness` (stacked steps left-handed where the build
is right-handed: helix steps the map pulled through), and the map fit before and after.

`--map-dat` and `--map-pdb` are written in the map's frame: open the PDB with the map and it
lies in the density. When the map's hand is the mirror of the model's, the frame is the map's
mirror image: run `volume flip #1 axis x` on the map in ChimeraX first (the `MAP FRAME` records
say so, with the plane). `--map-frame model` writes the model's own frame. The PDB's
`REMARK 250 MAP` records give the map, resolution and its source, hand, frame, weight, contour
and the fit; the report's last line gives the C1' atoms' mean distance from the contour as
written. The app's Inspect > Compare has the same relax (Relax into map) for a run on screen.

The weight reads the noise from what the placed model leaves of the map (noise and model
error together; `--map-noise residual`, the default). `--map-noise solvent` reads it from the
solvent alone: a far stronger weight (a site starts thousands of kT deep at 4.9-6.5 A) that
pulled helix steps left-handed on every validation map. Also run 0.1x and 10x with
`--map-weight-scale` and report the spread and the `handedness` line. Prefer a half-map cross-check (`--map-check`) to
claim the fit improved beyond the noise. A map has one hand: when comparing models in one map,
set `--map-hand as-read` or `mirror` (the hand the deposited model sits in), since each model's
own fit can choose differently at low resolution.

### Edit lengths and see the effect

```bash
rnatwine adjust tile.dat --edit 407:+1 --out out/adj                   # +1 bp at nucleotide 407 (0-based .top order)
rnatwine adjust tile.dat --edit 407:+2 --edit 120:-1 --relax --pdb out/adj.pdb --out out/adj
rnatwine adjust tile.dat --edit 407:+1 --relax --quick --out out/adj   # fast, approximate relax after each edit
rnatwine adjust tile.dat --edit 407:+1nt --out out/adj                  # an unpaired nucleotide after a paired one: a bulge
rnatwine adjust tile.dat --edit 520:slide+ --relax --quick --out out/adj # slide the loop or motif at 520 one pair along its helix
```

Stems and dovetails take ±base pairs, and linkers ±nucleotides. `NT:+Knt` at a paired
nucleotide inserts K unpaired ones after it (a bulge, native engine only). Each edit's
position is in the numbering the edits before it left. The native engine (default) edits any
design, imports included, and `--engine pyfurnace` edits the design's `.json` through the
user's pyFuRNAce. Refused sites (kissing-loop halves, hairpin loops, locked motifs) come back
with the reason. A loop or motif between two helices slides instead (native engine):
`NT:slide+` moves one pair into its first helix (a kissing loop's own stem, an internal motif's
outer helix) from the other, `NT:slide-` the reverse; the bases keep their strand lines and the
shrinking helix keeps at least 2 pairs. `--relax` relaxes from the shape carried across each edit, which can reach a
different minimum than relaxing the edited design from its drawing. `--quick` relaxes are a
fast, approximate look. They can settle where a full relax would go elsewhere (most often
after several pairs are added in one place) and can keep clashes. Label such numbers "quick",
and for a result to keep, relax the written design with `rnatwine relax`. The app's Adjust
tab does the same interactively, also on assemblies, and its top-bar Relax is the full relax.

### Grow a dendrimer or droplet

```bash
rnatwine grow tile.dat --copies 40 --seed 1 --target-mg-ml 50 --snapshot-dir out/grow --pdb out/grown.cif
rnatwine grow tile.dat --copies 80 --resume-joins out/grow/copies_0040.toml --resume-from out/grow/copies_0040.pos
```

Units attach one at a time (or `--chunk` at a time) to free arms, relaxing between additions.
Growth is long, so estimate from a short run and ask before a large one.

### Parameter questions

```bash
rnatwine ab tile.dat --set curl_scale=0.1 --expect "less helix curl at the seams"   # one design, two arms
rnatwine relax tile.dat --set axis_bend_lp_scale=1.2 --set curl_scale=0.1 --save-config resolved.toml  # any flags; the resolved set saved
```

`configs/adopted.toml` documents every default with its reason. `CHANGELOG.md` says when a
default moved, and energies from before a move are incomparable with energies after it.
Examples are the propeller shaft read from the current coordinates, the symmetric ring and
belt defaults above, the converged ramp and stiff joined loops, the `"ask"` loop rule, the
third ring start, the bent-copy start with the exact-Hessian solver (2026-11: open chains
relax lower than before, so ring-scan closure energies from before it are underestimates), and
the duplex calibration with the torsional complement (2026-11-09). Unknown, retired or contradictory flags are
refused at load with the reason, so read it rather than working around it. When testing a
change, run it on several designs and judge by the fit to experimental structures, clashes
and convergence.

### Diagnostics

- `export-pdb --built` and `RMSD from built`: how far the relax moved the drawing.
- `term energies`: which terms hold the strain.
- `export-pdb --stack-fit-csv f.csv`: helical fit per piece and per stack.
- `validate --csv f.csv`: drawn geometry against covalent limits, defect by defect.

### Hand off to other tools

- **oxView:** the `--write-dat` `.dat` with its `.top`.
- **ChimeraX, PyMOL, Mol\*:** `--pdb` or `export-pdb`, PDB or mmCIF by extension. A six-pair
  kissing loop is written from the library unit, and a seven-pair (KL120) loop as the
  18-nucleotide core of PDB 2BJ2. The export's `kissing-loop units` line counts each, and any
  loop that fell back to the in-order layout.
- **pyFuRNAce:** `pyfurnace-json` (an import's drawing), or
  `pyfurnace-json design.dat --coords relaxed.dat` (a relaxed shape in the design's own
  `.json`). pyFuRNAce's own Relax page calls this CLI (`rnatwine` on `PATH`, or
  `RNATWINE_BIN`).

## Scripting

`skills/rnatwine/scripts/rnatwine_tools.py` (standard library; `numpy` for `rmsd`):

```bash
python skills/rnatwine/scripts/rnatwine_tools.py report out/*.log        # the four metrics per log
python skills/rnatwine/scripts/rnatwine_tools.py pinned old_config.toml  # flags it pins away from configs/adopted.toml
python skills/rnatwine/scripts/rnatwine_tools.py rmsd a.pdb b.cif        # superposed C1' RMSD, nm
python skills/rnatwine/scripts/rnatwine_tools.py batch jobs.tsv out/ -j 4  # one relax per line: tag<TAB>arguments
```

From Python, import it for `parse_report`, `run_relax`, `run_batch` and `c1_rmsd`.

## Pitfalls

- A config key the code no longer knows, or a contradictory pair, is refused at load. Fix
  the config, and keep the check.
- An assembly's `--write-dat` refuses to replace the design's own `.top`.
- `--set` takes numbers, `true`/`false`, or strings (`clasp_isomer_other=1` is a string key
  list, comma-separated).
- `kl_formed` can read "not formed" for a loop closed in distance, so look at its twist error.
- The `termination` label alone says little, and the gradient ratio decides.
